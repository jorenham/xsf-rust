use core::f64::consts::{LN_2, PI, TAU};
use core::iter::once;

use num_complex::Complex;

use crate::ext::ln_dd;
use crate::utils::is_nonpos_int;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, FRAC_PI_2_DD, LOG2, frexp_f64};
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
    let r = z.norm();
    let value = match (a, b) {
        (0.5, 1.0) => erfcx(Complex::from(-z)).into(),
        (1.0, 1.0) => z.exp(),
        // Rounding sqrt(-z) shifts the phase by up to eps |z|^(1/2), with a second-order relative
        // error up to eps^2 |z| / 2.
        (2.0, 1.0) => (r * f64::EPSILON.powi(2) <= 2.0 * TOL).then(|| (-z).sqrt().cos())?,
        _ if !r.is_finite() => return None,
        _ if r == 0.0 => mul_rgamma(C64::ONE, b),
        (1.0, _) if is_nonpos_int(b) => {
            // Apply the phase before the two half-exponentials to retain small components.
            let (e, h) = (C64::cis(z.im), (0.5 * z.re).exp());
            let p = cpow_integral(z, Dd::new(1.0) - b);
            // Conjugating p exchanges sums and differences in each product component.
            checked(p * e, p.conj() * e * f64::EPSILON)? * h * h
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

/// Reject a value whose componentwise error estimate exceeds the relative error budget.
fn checked(value: C64, error: C64) -> Option<C64> {
    let reliable = |x: f64, err: f64| err.abs() <= TOL * x.abs();
    (error.is_finite() && reliable(value.re, error.re) && reliable(value.im, error.im))
        .then_some(value)
}

/// v / Gamma(x). Above MAXGAM, shift down enough factors of at least two to bring every nonzero
/// subnormal coefficient into the normal range before division.
fn mul_rgamma(v: C64, x: f64) -> C64 {
    if x > MAXGAM {
        let n = f64::from(f64::MANTISSA_DIGITS);
        v * rgamma(x - n) / pow_rising(x - n, n)
    } else {
        v * rgamma(x)
    }
}

/// Sum in the unit disk, and outside it where the contour fails. For x >= 2, Gamma(x + a) /
/// Gamma(x) >= (x - 1)^a by log convexity.
fn series(a: f64, b: f64, z: C64, r: f64) -> Option<C64> {
    // Limit the first-order rounding budget k eps of the recurrence.
    const MAX_TERMS: u32 = (TOL / f64::EPSILON) as u32;
    // Outside the unit disk, the terms shrink only from x - 1 > r^(1/a) on.
    (r <= 1.0 || a.mul_add(f64::from(MAX_TERMS), b) > 1.0 + r.powf(1.0 / a)).then_some(())?;
    let first = if b >= 2.0 { 1.0 } else { rgamma(b) };
    let (mut term, mut power) = (C64::from(first), C64::ONE);
    let magnitude = |t: C64| c64(t.re.abs(), t.im.abs()) * f64::EPSILON;
    // Term k carries up to k + 1 steps of the powers or the recurrence, each rounding a product and
    // a quotient.
    let (mut sum, mut scale, mut rounding) = (term, magnitude(term), magnitude(term) * 2.0);
    // Scale z up by an exact 2^-e so that its powers cannot underflow, and each product back by
    // 2^(e k).
    let e = frexp_f64(r).1.min(0);
    let unit = z.ldexp(-e);
    let mut x = b;
    for k in (1..=MAX_TERMS).map(f64::from) {
        let exponent = e * k as i32;
        let prev = x;
        x = a.mul_add(k, b);
        term = if prev >= 2.0 {
            term * z / pow_rising(prev, a)
        } else {
            power *= unit;
            let term = if x > -0.5 {
                mul_rgamma(power, x)
            } else {
                // Reflection (DLMF 5.5.E3) needs the residual near poles and at large negative x.
                let d = (Dd::new(a) * k + b).lo;
                if x >= -MAXGAM {
                    let g = gamma(-x) * (1.0 - d * psi(-x));
                    power * (g * (-x * sinpi_sub(x, -d) / PI))
                } else {
                    // Below -MAXGAM, only coefficients next to poles are finite.
                    (d == 0.0).then(|| mul_rgamma(power, x))?
                }
            };
            term.ldexp(exponent)
        };
        // Outside the unit disk, the terms can overflow before they shrink.
        term.is_finite().then_some(())?;
        sum += term;
        scale += magnitude(term);
        rounding += magnitude(term) * (2.0 * (k + 1.0));
        let last = k == f64::from(MAX_TERMS);
        // Later terms shrink by at least `ratio` per step relative to `bound`.
        let (bound, ratio) = if x >= 2.0 && (last || term.norm() <= f64::EPSILON * sum.norm()) {
            (term.norm(), r / (x - 1.0).powf(a))
        } else if x <= -3.0 {
            // Reflection bounds all later |rgamma| by Gamma(1 - x) / π.
            ((power.norm() * gamma(1.0 - x) / PI).ldexp(exponent), r)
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
            // At the last term, the tail and the accumulated rounding share the budget. Outside the
            // unit disk, the terms grow before they shrink, so the sum also carries their rounding.
            let error = if converged && r <= 1.0 {
                scale
            } else {
                rounding
            };
            return checked(sum, error + c64(tail, im_tail))
                .map(|s| if b >= 2.0 { mul_rgamma(s, b) } else { s });
        }
    }
    None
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
        let term = residue(a, b, rho, log_z, t);
        sum += term;
        // Each component rounds in the exponential, its phase, the product with the correction and
        // the quotient.
        scale += c64(term.re.abs(), term.im.abs()) * 4.0;
    }
    if z.is_real() {
        sum.im = 0.0;
        scale.im = 0.0;
    }
    // Apply the absolute values of the multiplication matrix of z / radius to both error estimates.
    let unit = z / radius;
    let times_unit = |e: C64| e * unit.re.abs() + c64(e.im, e.re) * unit.im.abs();
    // Undo the step of the recurrence, if any.
    let (sum, scale) = if shift {
        (sum / z, times_unit(scale) / radius)
    } else if raise {
        // The slack in the estimate covers the rounding of the product. Add that of the offset.
        (sum * z + offset, times_unit(scale) * radius + c64(offset.abs(), 0.0))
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

/// The residue at the pole s = ρ e^(iπt), where `log_z` holds ln |z| and arg z in double-double.
fn residue(a: f64, b: f64, rho: f64, log_z: (Dd, Dd), t: f64) -> C64 {
    let s = c64(cospi(t), sinpi(t)) * rho;
    // ln s = (ln z + 2πij) / a. Correct the rounded s by its residual ln s - ln(fl(s)).
    let j = (0.5 * (a * t - log_z.1.hi / PI)).round();
    let log = (log_z.0 / a, (log_z.1 + FRAC_PI_2_DD * (4.0 * j)) / a);
    let (ln_abs, arg) = ln_dd_c64(s);
    let ds = s * c64((log.0 - ln_abs).hi, (log.1 - arg).hi);
    // The exponent s + (1 - b) ln s in double-double.
    let c = Dd::ONE - b;
    let (re, im) = (c * log.0 + s.re + ds.re, c * log.1 + s.im + ds.im);
    c64(re.hi, im.hi).exp() * c64(1.0 + re.lo, im.lo) / a
}

/// (ln |v|, arg v) in double-double for finite nonzero v.
fn ln_dd_c64(v: C64) -> (Dd, Dd) {
    // Scale before squaring.
    let e = frexp_f64(v.re.abs().max(v.im.abs())).1;
    let (re, im) = (Dd::new(v.re).ldexp(-e), Dd::new(v.im).ldexp(-e));
    (ln_dd(re * re + im * im).mul_pwr2(0.5) + LOG2 * f64::from(e), im.atan2_stirling(re))
}
