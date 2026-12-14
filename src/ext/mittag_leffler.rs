use core::f64::consts::{LN_2, PI, TAU};
use core::iter::once;

use num_complex::Complex;

use crate::ext::ln_dd;
use crate::utils::{DENORM_MIN, is_nonpos_int};
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::{
    DoubleDouble as Dd, FRAC_PI_2_DD, LOG2, frexp_f64, two_prod_split, two_sum,
};
use crate::xsf::cephes::{consts::MAXGAM, psi};
use crate::xsf::complex::{Num, cpow_integral};
use crate::xsf::{cexpm1, sinpi_sub};
use crate::{cospi, erfcx, gamma, pow_rising, rgamma, sinpi};

/// Argument type for [`mittag_leffler`].
pub trait MittagLefflerArg: crate::sealed::Sealed + Sized {
    fn mittag_leffler(self, alpha: f64, beta: f64) -> Option<Self>;
}

impl MittagLefflerArg for f64 {
    fn mittag_leffler(self, alpha: f64, beta: f64) -> Option<Self> {
        evaluate(alpha, beta, self.into()).map(|v| v.re)
    }
}

impl MittagLefflerArg for Complex<f64> {
    fn mittag_leffler(self, alpha: f64, beta: f64) -> Option<Self> {
        evaluate(alpha, beta, self.into()).map(Into::into)
    }
}

/// Two-parameter Mittag-Leffler function $E_{\alpha,\beta}(z)$
///
/// # Definition
///
/// $$ E_{\alpha,\beta}(z) = \sum_{k=0}^\infty \frac{z^k}{\Gamma(\alpha k + \beta)}, $$
///
/// for real $\alpha > 0$ and real $\beta$ [^DLMF]. Terms at poles of $\Gamma$ are zero.
///
/// - Returns `Some(NaN)` if $\alpha \le 0$ or any argument is nonfinite. For complex $z$ both
///   components are NaN.
/// - Returns `None` if the evaluation fails numerically.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.46.E3>.
///
/// # Types
/// - `T`: [`f64`] or [`Complex<f64>`](num_complex::Complex).
///
/// # See also
/// - [`rgamma`]: Reciprocal gamma function $1/\Gamma(z)$
/// - [`wright_bessel`](crate::wright_bessel): Wright's generalized Bessel function
#[must_use]
pub fn mittag_leffler<T: MittagLefflerArg>(alpha: f64, beta: f64, z: T) -> Option<T> {
    z.mittag_leffler(alpha, beta)
}

/// Sum small arguments directly and invert the Laplace transform elsewhere, each method falling
/// back on the other.
fn evaluate(a: f64, b: f64, z: C64) -> Option<C64> {
    if a <= 0.0 || !a.is_finite() || !b.is_finite() || !z.is_finite() {
        return Some(C64::NAN);
    }
    // Specializations of the defining series (DLMF 10.46.E3, 7.6.E1).
    if (a, b) == (2.0, 1.0)
        && let Some(v) = cos_sqrt(z)
    {
        return Some(v);
    }
    let r = z.norm();
    let value = match (a, b) {
        // Off the real axis, erfcx has no componentwise error bound.
        (0.5, 1.0) if z.is_real() => erfcx(Complex::from(-z)).into(),
        (1.0, 1.0) => z.exp(),
        _ if !r.is_finite() => return None,
        _ if r == 0.0 => mul_rgamma(C64::ONE, b),
        (1.0, _) if is_nonpos_int(b) => {
            // Apply the phase before the two half-exponentials to retain small components.
            let (e, h) = (C64::cis(z.im), (0.5 * z.re).exp());
            let p = cpow_integral(z, Dd::new(1.0) - b);
            // The power has a relative error of n eps in its modulus, or eps on the axes where |z|
            // is exact, and n θ eps in its angle, where n = |1 - b| and the angle θ to the nearest
            // axis is at most tan θ = min(|x|, |y|) / max(|x|, |y|).
            let n = (1.0 - b).abs();
            let (small, large) = (z.re.abs().min(z.im.abs()), z.re.abs().max(z.im.abs()));
            let modulus = if small == 0.0 { 1.0 } else { n };
            let turned = p.norm() * n * (small / large) * f64::EPSILON;
            let p_error = abs(p) * (modulus * f64::EPSILON) + c64(turned, turned);
            let product = p * e;
            let error = abs_mul(p_error, e) + mul_rounding(p, e, product);
            checked(product, error)
                .map(|v| v * h * h)
                .or_else(|| contour(a, b, z, r))?
        },
        _ if r <= 1.0 => series(a, b, z, r).or_else(|| contour(a, b, z, r))?,
        // Log convexity bounds every ratio by r / Gamma(1 + a) <= sqrt(eps/2). Only the linear
        // correction can matter at binary64 precision.
        _ if a > MAXGAM - 1.0 => {
            (z.is_real() && b >= 1.0 && r <= (0.5 * f64::EPSILON).sqrt() * f64::MAX)
                .then(|| mul_rgamma(C64::ONE, b) + mul_rgamma(z, a + b))?
        },
        _ => contour(a, b, z, r).or_else(|| series(a, b, z, r))?,
    };
    value.is_finite().then_some(value)
}

const TOL: f64 = 1e-13;

// Relative error bounds in units of eps of rgamma and of the reflected coefficient, and of the
// fractional step of pow_rising for x >= 2. Arb measured peaks of 3.9, 3.4 and 1.9 eps on 7700,
// 1300 and 3000 random arguments.
const COEFFICIENT_ERROR: f64 = 6.0;
const RISING_STEP_ERROR: f64 = 3.0;

/// cos(sqrt(-z)) where its error bound allows.
fn cos_sqrt(z: C64) -> Option<C64> {
    let w = (-z).sqrt();
    let v = w.cos();
    // Rounding sqrt(-z) shifts the phase by up to eps |w| = eps |z|^(1/2), which moves each
    // component by up to eps |w| |sin w| <= eps |w| (1 + |cos w|^2)^(1/2), with a second-order
    // relative error up to eps^2 |z| / 2. On the real axis, cos w is real. Each component of cos w
    // rounds twice.
    let shift = f64::EPSILON * w.norm();
    let moved = shift * v.norm().hypot(1.0) + v.norm() * shift * shift / 2.0;
    let error = c64(moved, if z.is_real() { 0.0 } else { moved });
    checked(v, error + abs(v) * (2.0 * f64::EPSILON))
}

/// Reject a value whose componentwise error estimate exceeds the relative error budget.
fn checked(value: C64, error: C64) -> Option<C64> {
    let reliable = |x: f64, err: f64| err.abs() <= TOL * x.abs();
    (error.is_finite() && reliable(value.re, error.re) && reliable(value.im, error.im))
        .then_some(value)
}

/// v / Gamma(x). Above MAXGAM, shift down enough factors of at least two to bring every nonzero
/// subnormal coefficient into the normal range before division.
fn mul_rgamma(v: C64, x: f64) -> C64 {
    let (c, q, _) = rgamma_split(x);
    v * c / q
}

/// 1 / Gamma(x) = c / q, where q = 1 up to MAXGAM, and the relative error bound of c / q.
fn rgamma_split(x: f64) -> (f64, f64, f64) {
    let error = COEFFICIENT_ERROR * f64::EPSILON;
    if x > MAXGAM {
        let n = f64::from(f64::MANTISSA_DIGITS);
        let y = x - n;
        let q = pow_rising(y, n);
        // The division rounds once more.
        (rgamma(y), q, error + rising_error(y, n, q) + 0.5 * f64::EPSILON)
    } else {
        (rgamma(x), 1.0, error)
    }
}

/// Sum in the unit disk, and outside it where the contour fails. For x >= 2, Gamma(x + a) /
/// Gamma(x) >= (x - 1)^a by log convexity.
fn series(a: f64, b: f64, z: C64, r: f64) -> Option<C64> {
    // Limit the first-order rounding budget k eps of the recurrence.
    const MAX_TERMS: u32 = (TOL / f64::EPSILON) as u32;
    // Outside the unit disk, the terms can grow. They shrink once x - 1 > r^(1/a).
    (r <= 1.0 || a.mul_add(f64::from(MAX_TERMS), b) > 1.0 + r.powf(1.0 / a)).then_some(())?;
    // Outside the unit disk, the terms from x >= 2 on follow by recurrence. If this holds for b,
    // they are scaled by Gamma(b).
    let recur = |x: f64| r > 1.0 && x >= 2.0;
    // Scale z up by an exact 2^-e so that its powers cannot underflow, and each product back by
    // 2^(e k).
    let e = frexp_f64(r).1.min(0);
    let unit = z.ldexp(-e);
    let mut power = (C64::ONE, C64::ZERO);
    // Each term carries an error bound, componentwise and of the modulus. The power z^k adds less
    // than 3 (k - 1) eps^2 |t| to each component that does not vanish for a real z, and the
    // compensated sum adds gamma_n^2 |t| < TOL^2 |t| per component (Ogita, Rump and Oishi 2005,
    // Proposition 4.5).
    let bounded = |(term, relative, underflow): (C64, f64, C64), steps: f64| {
        let drift = 3.0 * steps * f64::EPSILON.powi(2) * term.l1_norm();
        let parts = abs(term) * (relative + TOL * TOL)
            + c64(drift, if z.is_real() { 0.0 } else { drift })
            + underflow;
        (term, (parts, parts.l1_norm()))
    };
    let first = coefficient(b, 0.0)?;
    let (mut term, mut error) = if recur(b) {
        (C64::ONE, (C64::ZERO, 0.0))
    } else {
        bounded(power_term(power, first, 0), 0.0)
    };
    let (mut sum, mut sum_lo, mut sum_error) = (term, C64::ZERO, error.0);
    // a k + b = x.hi + x.lo in double-double precision.
    let mut x = Dd::new(b);
    for k in (1..=MAX_TERMS).map(f64::from) {
        let exponent = e * k as i32;
        let Dd { hi: prev, lo: d } = x;
        x = Dd::new(a) * k + b;
        (term, error) = if recur(prev) {
            let (q, product) = (pow_rising(prev, a), term * z);
            let next = product / q;
            // For the residual d of prev, the divisor also errs by d (psi(x) - psi(prev)) <=
            // |d| a psi'(prev) < |d| a / (prev - 1) (DLMF 5.15.1). An overflowed divisor loses the
            // quotient, which is below |term z| / MAX.
            let rounding = if q.is_finite() {
                let divisor = rising_error(prev, a, q) + d.abs() * a / (prev - 1.0);
                mul_rounding(term, z, product) / q + abs(next) * (f64::EPSILON + divisor)
            } else {
                abs_mul(abs(term), z) / f64::MAX
            };
            let divisor = q.min(f64::MAX);
            (next, carry(error, (z / divisor, r / divisor), rounding))
        } else {
            power = mul_dd(power, unit);
            bounded(power_term(power, coefficient(x.hi, x.lo)?, exponent), k - 1.0)
        };
        // Outside the unit disk, the terms can overflow before they shrink.
        term.is_finite().then_some(())?;
        // Compensated summation (ibid., Algorithm 4.4).
        let (re, im) = (two_sum(sum.re, term.re), two_sum(sum.im, term.im));
        (sum, sum_lo) = (c64(re.0, im.0), sum_lo + c64(re.1, im.1));
        sum_error += error.0;
        let last = k == f64::from(MAX_TERMS);
        // Later terms shrink by at least `ratio` per step relative to `bound`.
        let (bound, ratio) = if x.hi >= 2.0 && (last || term.norm() <= f64::EPSILON * sum.norm()) {
            (term.norm() + error.1, r / (x.hi - 1.0).powf(a))
        } else if x.hi <= -3.0 {
            // Reflection bounds all later |rgamma| by Gamma(1 - x) / π.
            ((power.0.norm() * gamma(1.0 - x.hi) / PI).ldexp(exponent), r)
        } else {
            continue;
        };
        let tail = bound * ratio / (1.0 - ratio);
        // |Im z^j| <= j |Im z| r^(j-1), and the sum over j > k of j ratio^(j-k) is
        // (k + 1 / (1 - ratio)) ratio / (1 - ratio).
        let im_tail = tail * (z.im.abs() / r * (k + 1.0 / (1.0 - ratio))).min(1.0);
        let converged =
            tail <= f64::EPSILON * sum.re.abs() && im_tail <= f64::EPSILON * sum.im.abs();
        if ratio < 1.0 && (converged || last) {
            // The compensated sum rounds once more, and the scaling by 1 / Gamma(b) = c / q adds
            // its error and a product. A subnormal c rounds by up to DENORM_MIN / 2. Where Gamma
            // overflows, c vanishes and 1 / Gamma(b) < MIN_POSITIVE / q, so that zero holds only
            // for a sum this scales to zero.
            let (c, _, q, scale) = first;
            let value = sum + sum_lo;
            let relative = f64::EPSILON
                + if !recur(b) {
                    0.0
                } else if c == 0.0 {
                    (value.l1_norm() / q * f64::MIN_POSITIVE == 0.0).then_some(0.0)?
                } else {
                    scale + f64::EPSILON + DENORM_MIN / (2.0 * c.abs())
                };
            return checked(value, sum_error + c64(tail, im_tail) + abs(value) * relative)
                .map(|s| if recur(b) { s * c / q } else { s });
        }
    }
    None
}

/// The relative error bound of q = `pow_rising(x, m)` for x >= 2 and m > 0. Each of the floor(m)
/// steps rounds a sum and a product, unless all are integers below 2^53, and a fractional step adds
/// up to RISING_STEP_ERROR eps.
fn rising_error(x: f64, m: f64, q: f64) -> f64 {
    let exact = x.fract() == 0.0 && m.fract() == 0.0 && q <= 2.0 / f64::EPSILON;
    let steps = if exact { 0.0 } else { m.floor() };
    (steps + RISING_STEP_ERROR * m.fract().ceil()) * f64::EPSILON
}

/// 1 / Gamma(x + d) = c (1 - t) / q to first order in |d| <= ulp(x) / 2 (DLMF 5.2.2), where q = 1
/// up to MAXGAM, and the relative error bound of c / q. Wherever c is nonzero, |x| < 2 MAXGAM and
/// |t| < 1e-13, so that the remainder below t^2 + d^2 |psi'| and the error of psi in t are
/// negligible.
#[inline]
fn coefficient(x: f64, d: f64) -> Option<(f64, f64, f64, f64)> {
    let t = |y: f64| if d == 0.0 { 0.0 } else { d * psi(y) };
    if (-MAXGAM..=-0.5).contains(&x) {
        // Reflection (DLMF 5.5.E3) needs the residual near poles and at large negative x. The
        // product rounds three times, and omits d from -x. Near a pole, where x is an integer and
        // Gamma(-x) >= 1, the sine s and each of the three roundings from it on can lose up to
        // DENORM_MIN / 2 to underflow.
        let s = sinpi_sub(x, -d);
        let f = -x * s / PI;
        let underflow = if s == 0.0 || (s.is_normal() && f.is_normal()) {
            0.0
        } else {
            DENORM_MIN / (2.0 * s.abs()) + 1.5 * (DENORM_MIN / f.abs())
        };
        Some((gamma(-x) * f, t(-x), 1.0, COEFFICIENT_ERROR * f64::EPSILON + underflow))
    } else {
        // Below -MAXGAM, only coefficients next to poles are finite.
        (x > -0.5 || d == 0.0).then(|| {
            let (c, q, error) = rgamma_split(x);
            (c, t(x), q, error)
        })
    }
}

/// The term p 2^exponent c (1 - t) / q for the double-double power p and a coefficient with its
/// relative error bound, and the relative and absolute error bounds of the term per component.
fn power_term(
    (hi, lo): (C64, C64),
    (c, t, q, error): (f64, f64, f64, f64),
    exponent: i32,
) -> (C64, f64, C64) {
    // The coefficient is real, so each component rounds once in the product. Its exponent applies
    // afterwards, so that the exact product cannot overflow. A nonzero one below 2^-968 can lose
    // less than 2^-1074 to underflow in each of its 13 operations.
    let (m, shift) = frexp_f64(c);
    let round = |hi: f64, lo: f64| {
        let (p, e) = two_prod_split(hi, m);
        p + (e + (lo - hi * t) * m)
    };
    let scale = |v: f64| v.ldexp(exponent + shift) / q;
    let term = c64(scale(round(hi.re, lo.re)), scale(round(hi.im, lo.im)));
    let underflow = |v: f64| {
        let tiny = v != 0.0 && m != 0.0 && v.abs() < 4.0 * f64::MIN_POSITIVE / f64::EPSILON;
        if tiny { scale(13.0 * DENORM_MIN) } else { 0.0 }
    };
    // The product adds up to eps/2 to the error of the coefficient.
    (term, error + 0.5 * f64::EPSILON, c64(underflow(hi.re), underflow(hi.im)))
}

/// Garrappa (2015), section 3, in sqrt(s) coordinates: the trapezoid sum along the contour plus the
/// residues of the poles right of it.
fn contour(a: f64, b: f64, z: C64, radius: f64) -> Option<C64> {
    // Remove the vanishing leading inverse power via E(a, 0, z) = z E(a, a, z).
    let shift = b == a && radius > 1.0;
    let b = if shift { 0.0 } else { b };
    // Reserve a second precision for algebraic factors.
    let loss = -2.0 * f64::EPSILON.ln();
    let rho = radius.powf(1.0 / a);
    (a <= MAXGAM && rho.is_finite()).then_some(())?;
    let poles = poles(a, z, rho);
    let (n, c, h) = strip(&poles, loss);
    // |s| ranges from c^2 to c^2 + (nh)^2. Allow the powers one precision of growth.
    let extent = (c * c + (n * h).powi(2)).max(1.0 / (c * c));
    let power = |b: f64| a.max((a - b).abs());
    let fits = |b: f64| power(b) * extent.ln() <= loss / 2.0;
    // E(a, b, z) = 1/Gamma(b) + z E(a, a + b, z) (DLMF 10.46.3) lowers the power a - b for b < 0.
    let raise = b < 0.0 && !fits(b);
    let (b, offset) = if raise { (a + b, rgamma(b)) } else { (b, 0.0) };
    fits(b).then_some(())?;
    let (mut sum, mut scale) = trapezoid(a, b, z, (n, c, h), power(b));
    let log_z = ln_dd_c64(z);
    for (_, t) in poles.into_iter().filter(|p| p.0 > c) {
        let (term, weight) = residue(a, b, rho, log_z, t);
        sum += term;
        scale += weight;
    }
    if z.is_real() {
        sum.im = 0.0;
        scale.im = 0.0;
    }
    // Apply the absolute values of the multiplication matrix of z / radius to both error estimates.
    let unit = z / radius;
    // Undo the step of the recurrence, if any.
    let (sum, scale) = if shift {
        (sum / z, abs_mul(scale, unit) / radius)
    } else if raise {
        // The slack in the estimate covers the rounding of the product. Add that of the offset.
        (sum * z + offset, abs_mul(scale, unit) * radius + c64(offset.abs(), 0.0))
    } else {
        (sum, scale)
    };
    checked(sum, scale * f64::EPSILON)
}

/// The poles s = ρ e^(iπt), |t| < 1, of the integrand, where s^a = z, as (Re sqrt(s), t) in
/// ascending order.
fn poles(a: f64, z: C64, rho: f64) -> Vec<(f64, f64)> {
    let arg = z.im.atan2(z.re) / PI;
    let m = (a / 2.0).ceil() as i32;
    let mut poles: Vec<_> = (-m..=m)
        .map(|j| (arg + 2.0 * f64::from(j)) / a)
        .filter(|t| t.abs() < 1.0)
        .map(|t| (rho.sqrt() * cospi(t / 2.0), t))
        .collect();
    poles.sort_unstable_by(|x, y| x.0.total_cmp(&y.0));
    poles
}

/// The last node index n, abscissa c and step h of the contour w = c + i h k, k = 0, ..., n, with
/// an error of exp(-loss) (Garrappa 2015, section 3). Match the error of each strip edge x = l, r,
/// exp(x^2 - 2π |x - c| / h), to the tail exp(c^2 - (Nh)^2). Limit exp(c^2) to 8.
fn strip(poles: &[(f64, f64)], loss: f64) -> (f64, f64, f64) {
    let cap = (3.0 * LN_2).sqrt();
    let edges = || poles.iter().map(|p| p.0);
    // The strips between consecutive poles, up to the first that reaches cap.
    let lefts = once(0.0).chain(edges().take_while(|&x| x < cap));
    let (n, c, h) = lefts
        .zip(edges().chain([f64::INFINITY]))
        .map(|(left, right)| {
            let right = right.min(2.0 * cap - left);
            let h = TAU * (right - left) / (2.0 * loss + left * left + right * right);
            let c = left + h * (loss + left * left) / TAU;
            ((loss + c * c).sqrt() / h, c, h)
        })
        .fold((f64::INFINITY, 0.0, 0.0), |best, next| if next.0 < best.0 { next } else { best });
    (n.ceil(), c, h)
}

/// The trapezoid sum over the nodes w = c + i h k, k = 0, ..., n, and its error scale, where
/// `power` bounds the exponents of the powers of s.
fn trapezoid(a: f64, b: f64, z: C64, (n, c, h): (f64, f64, f64), power: f64) -> (C64, C64) {
    // Pair conjugate nodes. Factor Im z out of F(z) - F(conj(z)) before subtraction.
    let (mut sum, mut scale) = (C64::ZERO, C64::ZERO);
    // Near z = 1, form s^a - z as (s^a - 1) - (z - 1). For |z - 1| <= 1/2, this at most triples the
    // rounding error bound where s^a is not near 1.
    let near_one = (z - 1.0).norm() <= 0.5;
    let shifted = if near_one { z - 1.0 } else { z };
    for k in 0..=n as i32 {
        let w = c64(c, h * f64::from(k));
        let s = w * w;
        let log_s = s.ln();
        let num = w * (s + log_s * (a - b)).exp();
        let den = if near_one {
            cexpm1(log_s * a)
        } else {
            (log_s * a).exp()
        };
        let f = num / (den - shifted);
        let (g, im) = if z.is_real() {
            (f, C64::ZERO)
        } else {
            let d = den - shifted.conj();
            (num / d, f * z.im / d)
        };
        let weight = if k == 0 { 0.5 } else { 1.0 };
        sum += c64(f.re + g.re, 2.0 * im.re) * weight;
        scale += c64(f.l1_norm() + g.l1_norm(), 2.0 * im.l1_norm()) * weight;
    }
    // A relative perturbation of s enters s^p multiplied by p.
    (sum * (h / PI), scale * ((1.0 + power) * (h / PI)))
}

/// The residue at the pole s = ρ e^(iπt), where `log_z` holds ln |z| and arg z in double-double,
/// and its componentwise error bound in units of eps.
fn residue(a: f64, b: f64, rho: f64, log_z: (Dd, Dd), t: f64) -> (C64, C64) {
    let s = c64(cospi(t), sinpi(t)) * rho;
    // ln s = (ln z + 2πij) / a. Correct the rounded s by its residual ln s - ln(fl(s)).
    let j = (0.5 * (a * t - log_z.1.hi / PI)).round();
    let log = (log_z.0 / a, (log_z.1 + FRAC_PI_2_DD * (4.0 * j)) / a);
    let (ln_abs, arg) = ln_dd_c64(s);
    let residual = c64((log.0 - ln_abs).hi, (log.1 - arg).hi);
    let ds = s * residual;
    // The exponent s + (1 - b) ln s in double-double.
    let c = Dd::ONE - b;
    let (re, im) = (c * log.0 + s.re + ds.re, c * log.1 + s.im + ds.im);
    let (head, tail) = (c64(re.hi, im.hi).exp(), c64(re.lo, im.lo).exp());
    let term = head * tail / a;
    // An error of the exponent moves both components by up to |term| times its size, at most
    // - eps^2 (|c| + 2ρ)(|ln s| + 2) from the double-double logarithms and sums,
    // - 2 eps ρ |Δ| from rounding ds, where Δ is the residual,
    // - and ρ |Δ|^2 omitted from ds.
    let size = residual.norm();
    let shift = f64::EPSILON * (c.hi.abs() + 2.0 * rho) * (log.0.hi.abs() + log.1.hi.abs() + 2.0)
        + rho * size * (size / f64::EPSILON + 2.0);
    // Each component rounds in both exponentials and their phases, their product and the quotient.
    let (rounding, moved) = (abs_mul(abs(head), tail) * (5.0 / a), term.l1_norm() * shift);
    (term, rounding + c64(moved, moved))
}

/// (ln |v|, arg v) in double-double for finite nonzero v.
fn ln_dd_c64(v: C64) -> (Dd, Dd) {
    // Scale before squaring.
    let e = frexp_f64(v.re.abs().max(v.im.abs())).1;
    let (re, im) = (Dd::new(v.re).ldexp(-e), Dd::new(v.im).ldexp(-e));
    (ln_dd(re * re + im * im).mul_pwr2(0.5) + LOG2 * f64::from(e), im.atan2(re))
}

/// The double-double product (hi + lo) w, exact for hi + lo = 1. Each component errs by less than
/// 12 u^2 |hi| |w| = 3 eps^2 |hi| |w|.
fn mul_dd((hi, lo): (C64, C64), w: C64) -> (C64, C64) {
    // a b + c d + lo with exact products and their sum.
    let dot = |a: f64, b: f64, c: f64, d: f64, lo: f64| {
        let (p, e) = two_prod_split(a, b);
        let (q, f) = two_prod_split(c, d);
        let (s, g) = two_sum(p, q);
        two_sum(s, g + e + f + lo)
    };
    let re = dot(hi.re, w.re, -hi.im, w.im, lo.re * w.re - lo.im * w.im);
    let im = dot(hi.re, w.im, hi.im, w.re, lo.re * w.im + lo.im * w.re);
    (c64(re.0, im.0), c64(re.1, im.1))
}

/// Componentwise |v|.
fn abs(v: C64) -> C64 {
    c64(v.re.abs(), v.im.abs())
}

/// The absolute values of the multiplication matrix of w applied to the componentwise bound e.
fn abs_mul(e: C64, w: C64) -> C64 {
    e * w.re.abs() + c64(e.im, e.re) * w.im.abs()
}

/// The componentwise rounding bound of the product p = v w, whose components each round two
/// products and their sum.
fn mul_rounding(v: C64, w: C64, p: C64) -> C64 {
    (abs_mul(abs(v), w) + abs(p)) * (0.5 * f64::EPSILON)
}

/// Carry an error bound, componentwise and of the modulus, through a product with w, given with its
/// modulus, and add the componentwise bound of the rounding. Each bound limits the other.
fn carry((parts, modulus): (C64, f64), (w, w_norm): (C64, f64), rounding: C64) -> (C64, f64) {
    let modulus = modulus * w_norm + rounding.l1_norm();
    let parts = abs_mul(parts, w) + rounding;
    let parts = c64(parts.re.min(modulus), parts.im.min(modulus));
    (parts, modulus.min(parts.l1_norm()))
}
