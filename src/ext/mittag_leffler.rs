use core::f64::consts::{LN_2, PI, TAU};
use core::iter::once;

use num_complex::Complex;

use crate::consts::{DENORM_MIN, EPSILON_SQ, LN_EPSILON};
use crate::ext::{ln_dd, ln_dd_series, scaled_gamma_ratio_dd};
use crate::utils::{is_nonpos_int, pow2};
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::{
    DoubleDouble as Dd, frexp_f64, two_prod, two_prod_split, two_sum,
};
use crate::xsf::cephes::{consts::MAXGAM, gamma, psi, rgamma};
use crate::xsf::complex::{Num, cpow_integral};
use crate::xsf::{ComplexDd, cexpm1, sinpi_sub};
use crate::{cospi, erfcx, gammaln, pow_rising, sinpi};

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
/// - [`rgamma`](crate::rgamma): Reciprocal gamma function $1/\Gamma(z)$
/// - [`wright_bessel`](crate::wright_bessel): Wright's generalized Bessel function
#[must_use]
pub fn mittag_leffler<T: MittagLefflerArg>(alpha: f64, beta: f64, z: T) -> Option<T> {
    z.mittag_leffler(alpha, beta)
}

/// Series for small |z|, else the asymptotic expansion or Laplace inversion, each falling back on
/// the others.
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
    // For a = b the first inverse power vanishes.
    let least = usize::from(r > 1.0 && a == b);
    let split = if r > 1.0 {
        split_terms(a, b, r).max(least)
    } else {
        0
    };
    let quadrature = |n| contour(a, b, z, r, n, Precision::Standard);
    let integrate = || quadrature(split);
    let integrate_unsplit = || (split > least).then(|| quadrature(least))?;
    let sum = || series(a, b, z, r);
    // Last in each chain, so values the other methods return stay unchanged.
    let retry = || {
        let careful = || contour(a, b, z, r, least, Precision::Careful);
        let sum_dd = || series_dd(a, b, z, r);
        // The integral takes about as long as this many terms.
        let terms = 50.0 - 20.0 * b.min(0.0);
        let value = if may_converge(a, b, r, terms) {
            sum_dd().or_else(careful)
        } else {
            careful().or_else(sum_dd)
        };
        value
            .or_else(|| contour(a, b, z, r, least, Precision::Exponents))
            .or_else(|| {
                // Split even and odd powers (DLMF 10.46.3) to isolate a tiny component. Require
                // exact arguments and a normal odd part before scaling.
                (a == 0.5 && z.re == 0.0).then_some(())?;
                let (x, dx) = two_prod(-z.im, z.im);
                let (t, dt) = two_sum(b, 0.5);
                // Keep the residual of the square representable.
                ((pow2(-970)..=f64::MAX).contains(&-x) && dx == 0.0 && dt == 0.0).then_some(())?;
                let re = evaluate(1.0, b, x.into())?.re;
                let im = evaluate(1.0, t, x.into())?.re;
                im.is_normal().then(|| c64(re, z.im * im))
            })
            .or_else(|| contour(a, b, z, r, 0, Precision::Full))
    };
    let value = match (a, b) {
        // Off the real axis, erfcx has no componentwise error bound.
        (0.5, 1.0) if z.is_real() => erfcx(Complex::from(-z)).into(),
        (1.0, 1.0) => z.exp(),
        _ if !r.is_finite() => return None,
        _ if r == 0.0 => mul_rgamma(C64::ONE, b),
        (1.0, _) if is_nonpos_int(b) => {
            // Apply the phase before both half-exponentials to limit underflow.
            let (e, h) = (C64::cis(z.im), (0.5 * z.re).exp());
            let p = cpow_integral(z, Dd::new(1.0) - b);
            // z^n, n = |1 - b|, errs by n eps in modulus (eps on the axes) and n eps tan θ in
            // angle, for the angle θ to the nearest axis.
            let n = (1.0 - b).abs();
            let (small, large) = (z.min_component_abs(), z.linf_norm());
            let modulus = if small == 0.0 { 1.0 } else { n };
            let turned = p.norm() * n * (small / large) * f64::EPSILON;
            let p_error = abs(p) * (modulus * f64::EPSILON) + c64(turned, turned);
            let product = p * e;
            let error = abs_mul(p_error, e) + mul_rounding(p, e, product);
            checked(product, error)
                .map(|v| v * h * h)
                .or_else(integrate)
                .or_else(integrate_unsplit)
                .or_else(|| {
                    // Off the real axis, the residue at s = z rounds componentwise.
                    (!z.is_real()).then_some(())?;
                    let (v, e) = residue(1.0, Dd::new(b), z, r, ln_dd_c64(z));
                    checked_normal(v, e, false)
                })
                .or_else(retry)?
        },
        _ if r <= 1.0 => sum().or_else(integrate).or_else(retry)?,
        // Every term ratio is at most r / Gamma(1 + a) <= sqrt(eps/2) by log convexity.
        _ if a > MAXGAM - 1.0 => {
            (z.is_real() && b >= 1.0 && r <= (0.5 * f64::EPSILON).sqrt() * f64::MAX)
                .then(|| mul_rgamma(C64::ONE, b) + mul_rgamma(z, a + b))?
        },
        _ => asymptotic(a, b, z, r)
            .or_else(|| {
                // The series is faster if its terms, of up to about e^ρ, hardly cancel.
                if r.powf(1.0 / a) <= 2.0 * b {
                    sum().or_else(integrate)
                } else {
                    integrate().or_else(sum)
                }
            })
            .or_else(integrate_unsplit)
            .or_else(retry)?,
    };
    value.is_finite().then_some(value)
}

const TOL: f64 = 1e-13;

// Relative error bounds in eps of rgamma and the reflected coefficient, and of a fractional
// pow_rising step for x >= 2. Arb peaks: 3.9, 3.4 and 1.9 eps on 7700, 1300 and 3000 inputs.
const COEFFICIENT_ERROR: f64 = 6.0;
const RISING_STEP_ERROR: f64 = 3.0;

/// cos(sqrt(-z)), if within the error budget.
fn cos_sqrt(z: C64) -> Option<C64> {
    let w = (-z).sqrt();
    let v = w.cos();
    // Rounding w moves each component by eps |w| (1 + |cos w|^2)^(1/2) plus a second-order term,
    // and cos w rounds twice per component.
    let shift = f64::EPSILON * w.norm();
    let moved = shift * v.norm().hypot(1.0) + v.norm() * shift * shift / 2.0;
    checked(v, componentwise(moved, z) + abs(v) * (2.0 * f64::EPSILON))
}

/// An error bound for both components of a value at z, which is real for real z.
fn componentwise(error: f64, z: C64) -> C64 {
    c64(error, if z.is_real() { 0.0 } else { error })
}

/// The value if its componentwise relative error estimates are within TOL.
fn checked(value: C64, error: C64) -> Option<C64> {
    let reliable = |x: f64, err: f64| err.abs() <= TOL * x.abs();
    (error.is_finite() && reliable(value.re, error.re) && reliable(value.im, error.im))
        .then_some(value)
}

/// v / Gamma(x). Above MAXGAM, split 1 / Gamma(x) into c / q to delay underflow.
fn mul_rgamma(v: C64, x: f64) -> C64 {
    let (c, q, _) = rgamma_split(x);
    v * c / q
}

/// 1 / Gamma(x) = c / q, with q = 1 up to MAXGAM, and the relative error bound of c / q.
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

/// The most terms of the defining series. Keeps the recurrence rounding k eps within TOL.
const MAX_TERMS: u32 = (TOL / f64::EPSILON) as u32;

/// The defining series. For x >= 2, Gamma(x + a) / Gamma(x) >= (x - 1)^a by log convexity.
fn series(a: f64, b: f64, z: C64, r: f64) -> Option<C64> {
    // The terms shrink once x - 1 > r^(1/a).
    (r <= 1.0 || a.mul_add(f64::from(MAX_TERMS), b) > 1.0 + r.powf(1.0 / a)).then_some(())?;
    // For |z| > 1, terms from x >= 2 on follow by recurrence, scaled by Gamma(b) if b >= 2.
    let recur = |x: f64| r > 1.0 && x >= 2.0;
    // Scale z by 2^-e so that its powers cannot underflow.
    let e = frexp_f64(r).1.min(0);
    let unit = z.ldexp(-e);
    let mut power = (C64::ONE, C64::ZERO);
    // Componentwise and modulus error bounds of a term t. z^k adds 3 (k - 1) eps^2 |t|, and the
    // compensated sum gamma_n^2 |t| < TOL^2 |t| (Ogita, Rump and Oishi 2005, Prop. 4.5).
    let bounded = |(term, relative, underflow): (C64, f64, C64), steps: f64| {
        let drift = 3.0 * steps * f64::EPSILON.powi(2) * term.l1_norm();
        let parts = abs(term) * (relative + TOL * TOL) + componentwise(drift, z) + underflow;
        (term, (parts, parts.l1_norm()))
    };
    let first = coefficient(b, 0.0)?;
    let (mut term, mut error) = if recur(b) {
        (C64::ONE, (C64::ZERO, 0.0))
    } else {
        bounded(power_term(power, first, 0), 0.0)
    };
    let (mut sum, mut sum_lo, mut sum_error) = (term, C64::ZERO, error.0);
    let mut x = Dd::new(b);
    for k in (1..=MAX_TERMS).map(f64::from) {
        let exponent = e * k as i32;
        let Dd { hi: prev, lo: d } = x;
        x = Dd::new(a) * k + b;
        (term, error) = if recur(prev) {
            let (q, product) = (pow_rising(prev, a), term * z);
            let next = product / q;
            // The residual d of prev adds |d| a / (prev - 1) to the divisor error (DLMF 5.15.1). An
            // overflowed divisor drops a quotient below |term z| / MAX.
            let rounding = if q.is_finite() {
                let divisor = rising_error(prev, a, q) + d.abs() * a / (prev - 1.0);
                mul_rounding(term, z, product) / q + abs(next) * (f64::EPSILON + divisor)
            } else {
                abs_mul(abs(term), z) / f64::MAX
            };
            let divisor = q.min(f64::MAX);
            (next, mul_error(error, (z / divisor, r / divisor), rounding))
        } else {
            power = mul_dd(power, unit);
            let coeff = coefficient(x.hi, x.lo)?;
            bounded(power_term(power, coeff, exponent), k - 1.0)
        };
        term.is_finite().then_some(())?;
        (sum, sum_lo) = add_term(sum, sum_lo, term);
        sum_error += error.0;
        let last = k == f64::from(MAX_TERMS);
        // The tail is not worth its cost before the terms are small.
        let small = last || term.norm() <= f64::EPSILON * sum.norm();
        if small
            && let Some(tail) =
                tail(a, z, r, (k, x.hi), (term.norm() + error.1, power.0.norm().ldexp(exponent)))
            && (last || negligible(tail, sum))
        {
            // The sum rounds once more. Scaling by 1 / Gamma(b) = c / q adds its error, a product
            // and DENORM_MIN / 2 for a subnormal c. If c = 0, accept only a sum that rounds to zero
            // when scaled by MIN_POSITIVE / q.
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
            let s = checked(value, sum_error + tail + abs(value) * relative)?;
            return Some(if recur(b) { s * c / q } else { s });
        }
    }
    None
}

/// Bounds the components of the sum of the terms after the k-th, `z^k / Gamma(x)`, from the moduli
/// of that term and of `z^k`, if the terms decrease.
fn tail(a: f64, z: C64, r: f64, (k, x): (f64, f64), (term, power): (f64, f64)) -> Option<C64> {
    // Later terms shrink by at least `ratio` per step relative to `bound`.
    let (bound, ratio) = if x >= 2.0 {
        (term, r / (x - 1.0).powf(a))
    } else {
        // Later |rgamma| are at most Gamma(1 - x) / π by reflection, and at most 6 / π for x > -3.
        (power * gamma((1.0 - x).max(4.0)) / PI, r)
    };
    (ratio < 1.0).then(|| {
        let tail = bound * ratio / (1.0 - ratio);
        // |Im z^j| <= j |Im z| r^(j-1), and the sum over j > k of j ratio^(j-k) is
        // (k + 1 / (1 - ratio)) ratio / (1 - ratio).
        c64(tail, tail * (z.im.abs() / r * (k + 1.0 / (1.0 - ratio))).min(1.0))
    })
}

/// Whether adding `tail` to `sum` only changes its rounding.
fn negligible(tail: C64, sum: C64) -> bool {
    tail.re <= f64::EPSILON * sum.re.abs() && tail.im <= f64::EPSILON * sum.im.abs()
}

/// Whether the last of the first `terms` terms can be negligible next to the first. (as in `tail`)
fn may_converge(a: f64, b: f64, r: f64, terms: f64) -> bool {
    let ln_rgamma = |x: f64| {
        if x >= 2.0 {
            -gammaln(x)
        } else {
            gammaln((1.0 - x).max(4.0))
        }
    };
    ln_rgamma(a.mul_add(terms, b)) + terms * r.ln() < ln_rgamma(b) + LN_EPSILON
}

/// The defining series in double-double, where large terms cancel.
fn series_dd(a: f64, b: f64, z: C64, r: f64) -> Option<C64> {
    may_converge(a, b, r, f64::from(MAX_TERMS)).then_some(())?;
    // `parts` bounds the components of the power, also for those of the exact products.
    let (mut power, mut parts) = (ComplexDd(Dd::ONE, Dd::ZERO), C64::ONE);
    let (mut sum, mut error) = (ComplexDd(Dd::ZERO, Dd::ZERO), C64::ZERO);
    let mut rough = false;
    for k in (0..MAX_TERMS).map(f64::from) {
        let x = Dd::new(a) * k + b;
        // Combining the residuals of the product and the sum costs at most eps^2 |x| and eps a k.
        let x_error = (EPSILON_SQ * x.hi.abs()).min(f64::EPSILON * a * k);
        let (c, c_error) = rgamma_dd(x, x_error, rough)?;
        sum = sum + power.scale(c);
        let size = C64::from(power).norm();
        // Each factor z errs by less than 3 eps^2, and each of its products can underflow.
        let relative = c_error + (3.0 * k + 2.0) * EPSILON_SQ;
        let underflow = 8.0 * (k + 1.0) * DENORM_MIN * (1.0 + size) * (1.0 + c.hi.abs());
        let bounds = c64(parts.re.min(size), parts.im.min(size)) * (c.hi.abs() * relative);
        error += bounds + componentwise(underflow, z);
        let value = C64::from(sum);
        if let Some(tail) = tail(a, z, r, (k, x.hi), (size * c.hi.abs(), size)) {
            if k == f64::from(MAX_TERMS - 1) || negligible(tail, value) {
                return checked(value, error + tail + abs(value) * (0.5 * f64::EPSILON));
            }
            // Stop if the error is too large for anything the sum can still become. (false for NaN)
            let most = abs(value) + tail;
            let hopeless = error.re > TOL * most.re || error.im > TOL * most.im;
            (!hopeless).then_some(())?;
            // The rest of the sum may now err by a few eps.
            rough = negligible(tail * (COEFFICIENT_ERROR * f64::EPSILON), value);
        }
        power = power * ComplexDd(z.re.into(), z.im.into());
        parts = abs_mul(parts, z);
    }
    None
}

/// `1 / Gamma(x)`, accurate to a few eps if `rough`, and its relative error bound for an x that
/// errs by up to `x_error`.
fn rgamma_dd(x: Dd, x_error: f64, rough: bool) -> Option<(Dd, f64)> {
    if x.lo == 0.0 && is_nonpos_int(x.hi) {
        Some((Dd::ZERO, 0.0))
    } else {
        (x.hi.abs() <= MAXGAM).then_some(())?;
        let (c, error) = if rough {
            let (c, t, _, error) = coefficient(x.hi, x.lo)?;
            (Dd::new(c - c * t), error + f64::EPSILON)
        } else {
            let g = scaled_gamma_ratio_dd([], [x])?;
            ((g.l.exp() * g.m).ldexp(g.e), g.err)
        };
        // |psi(x)| is below 6 plus the inverse distance to the nearest pole. (DLMF 5.5.4)
        let distance = (x - x.hi.round().min(0.0)).hi.abs();
        let shift = x_error * (6.0 + 1.0 / distance);
        c.hi.is_normal().then_some((c, error + shift))
    }
}

/// The relative error bound of q = `pow_rising(x, m)` for x >= 2 and m > 0: eps per step unless
/// exact, plus RISING_STEP_ERROR eps for a fractional step.
fn rising_error(x: f64, m: f64, q: f64) -> f64 {
    let exact = x.fract() == 0.0 && m.fract() == 0.0 && q <= 2.0 / f64::EPSILON;
    let steps = if exact { 0.0 } else { m.floor() };
    (steps + RISING_STEP_ERROR * m.fract().ceil()) * f64::EPSILON
}

/// 1 / Gamma(x + d) = c (1 - t) / q to first order in d (DLMF 5.2.2; |t| < 1e-13 where c != 0),
/// with q = 1 up to MAXGAM, and the relative error bound of c / q.
#[inline]
fn coefficient(x: f64, d: f64) -> Option<(f64, f64, f64, f64)> {
    let t = |y: f64| if d == 0.0 { 0.0 } else { d * psi(y) };
    if (-MAXGAM..=-0.5).contains(&x) {
        // Reflection (DLMF 5.5.E3), omitting d from -x. Near a pole, s and the three product
        // roundings can each lose DENORM_MIN / 2 to underflow.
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

/// The term p 2^exponent c (1 - t) / q, and its relative and componentwise absolute error bounds.
fn power_term(
    (hi, lo): (C64, C64),
    (c, t, q, error): (f64, f64, f64, f64),
    exponent: i32,
) -> (C64, f64, C64) {
    // The exponent applies last, so the product cannot overflow. A nonzero result below 2^-968
    // loses under 2^-1074 to underflow in each of its 13 operations.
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
    // The real coefficient rounds once per component.
    (term, error + 0.5 * f64::EPSILON, c64(underflow(hi.re), underflow(hi.im)))
}

/// For large |z|, the residues at the [`poles`] minus `sum_k z^-k / Gamma(b - a k)` over
/// `1 <= k <= n`. Infinite, so that [`evaluate`] fails at once, if no finite value can be
/// certified.
fn asymptotic(a: f64, b: f64, z: C64, r: f64) -> Option<C64> {
    let rho = r.powf(1.0 / a);
    let w = minus_inverse(z, r).filter(|_| rho.is_finite())?;
    let poles = poles(a, z, rho);
    // ln |s^(1 - b) e^s / a| at the last pole, the largest residue
    let ln_residue = |&(_, t): &(f64, f64)| (1.0 - b) * rho.ln() + rho * cospi(t) - a.ln();
    let ln_largest = poles.last().map_or(f64::NEG_INFINITY, ln_residue);
    // `checked` rejects a sum of residues that cancel to less than TOL times the largest.
    if ln_largest > f64::MAX.ln() - TOL.ln() {
        return Some(C64::INFINITY);
    }
    let (terms, remainder) = inverse_powers(a, b, z, r, rho, ln_largest.exp())?;
    let start = add_inverse_powers((C64::ZERO, C64::ZERO), &terms, w);
    // All poles count, and a residue with an uncertain phase only as an error.
    let (value, scale) = add_residues(start, a, b.into(), z, rho, &poles, 0.0);
    checked(value, scale * f64::EPSILON + componentwise(remainder, z))
}

/// The most inverse powers of z in a sum. Large ρ rarely needs that many.
const MAX_INVERSE_POWERS: usize = 50;

/// The `1 / Gamma(b - a k)` of [`asymptotic`] for `1 <= k <= n` with their error bounds, and a
/// bound of the remainder that is negligible compared to the largest term or residue.
///
/// The remainder is `z^-n / (2πi)` times the integral of `e^s s^(a (n + 1) - b) / (s^a - z)` along
/// both sides of the negative axis. There, `|s^a - z| >= gap r`, so it is at most
/// `Gamma(x) / (π gap r^(n + 1))` with `x = 1 - b + a (n + 1) > 0`.
fn inverse_powers(
    a: f64,
    b: f64,
    z: C64,
    r: f64,
    rho: f64,
    largest_residue: f64,
) -> Option<(Vec<(f64, f64)>, f64)> {
    let arg = z.im.atan2(z.re) / PI;
    let distance = |t: f64| if cospi(t) > 0.0 { sinpi(t).abs() } else { 1.0 };
    // less the rounding error of a ± arg
    let gap = distance(a - arg).min(distance(a + arg)) - 4.0 * f64::EPSILON * (a + 1.0);
    (gap > 0.0).then_some(())?;
    let bound = |x: f64, power: f64| gamma(x) * power / (PI * gap);
    // The bound is least for x nearest ρ, with r^(n + 1) = ρ^(x + b - 1).
    let (min_x, max_x) =
        (1.0 - b_minus_ak(a, b, 1).hi, 1.0 - b_minus_ak(a, b, MAX_INVERSE_POWERS).hi);
    let best_x = rho.max(min_x).min(max_x).min(MAXGAM);
    let least_bound = if best_x > 0.0 {
        bound(best_x, rho.powf(1.0 - b - best_x))
    } else {
        f64::INFINITY
    };

    let (mut largest, mut power) = (largest_residue, 1.0 / r);
    let mut terms = Vec::new();
    loop {
        // The remainder after n = k - 1 terms is at most bound(x, r^-k).
        let k = terms.len() + 1;
        let x = 1.0 - b_minus_ak(a, b, k).hi;
        let remainder = bound(x, power);
        let negligible = |bound: f64| bound <= 0.25 * f64::EPSILON * largest;
        if x > 0.0 && negligible(remainder) {
            return Some((terms, remainder));
        }
        // Give up if no remainder can be negligible. (one of the first two terms can be 0)
        (k <= 2 || k < MAX_INVERSE_POWERS && negligible(least_bound)).then_some(())?;
        let term = inverse_power(a, b, k)?;
        terms.push(term);
        // The terms past the least bound only grow.
        if x <= best_x {
            largest = largest.max(term.0.abs() * power);
        }
        // an upper bound of r^-(k + 1) that does not underflow
        power = (power / r).max(f64::MIN_POSITIVE);
    }
}

/// -1 / z, unless a component underflows.
fn minus_inverse(z: C64, r: f64) -> Option<C64> {
    let w = -z.conj() / r / r;
    let accurate = |x: f64, inverse: f64| x == 0.0 || inverse.is_normal();
    (accurate(z.re, w.re) && accurate(z.im, w.im)).then_some(w)
}

/// b - a k.
fn b_minus_ak(a: f64, b: f64, k: usize) -> Dd {
    Dd::new(b) - Dd::new(a) * k as f64
}

/// `1 / Gamma(b - a k)` and its error bound.
fn inverse_power(a: f64, b: f64, k: usize) -> Option<(f64, f64)> {
    let y = b_minus_ak(a, b, k);
    let (c, t, q, error) = coefficient(y.hi, y.lo)?;
    let c = c * (1.0 - t) / q;
    // The factor 1 - t rounds twice.
    Some((c, (error + f64::EPSILON) * c.abs()))
}

/// `start z^-n` minus the sum of `c_k z^-k` over 1 <= k <= n by Horner's method, for w = -1 / z and
/// the n terms `c_k` with their error bounds. The error bounds of `start` and of the result are
/// componentwise and in eps.
fn add_inverse_powers((sum, scale): (C64, C64), terms: &[(f64, f64)], w: C64) -> (C64, C64) {
    let error = scale * f64::EPSILON;
    let start = (sum, (error, error.norm()));
    let fold = |(sum, (error, modulus)): (C64, (C64, f64)), &(c, c_error): &(f64, f64)| {
        let inner = c64(c, 0.0) - sum;
        // The components of w err by 2 eps, and the subtraction by 0.5 eps.
        let added = c64(c_error, 0.0) + abs(inner) * (2.5 * f64::EPSILON);
        let product = inner * w;
        let rounding = mul_rounding(inner, w, product);
        let error = (error + added, modulus + c_error + 2.5 * f64::EPSILON * inner.norm());
        (product, mul_error(error, (w, w.norm()), rounding))
    };
    let (sum, (error, _)) = terms.iter().rfold(start, fold);
    (sum, error / f64::EPSILON)
}

/// How many inverse powers to split off before the quadrature for r = |z| > 1. They reduce the
/// integrand on the contour by a factor `(|s| / ρ)^(a n)`, which leaves less cancellation. Its peak
/// is next to `|s| = a (n + 1) - b`, which should not exceed ρ.
fn split_terms(a: f64, b: f64, r: f64) -> usize {
    // (empirical margins, close to the n with the least error bound)
    let peak = (r.powf(1.0 / a) - 3.0).min(-0.5 * LN_EPSILON);
    ((peak + b) / a - 1.0)
        .ceil()
        .clamp(0.0, MAX_INVERSE_POWERS as f64) as usize
}

/// `Standard` is for the first attempts. The others are for retries: `Careful` in f64, `Exponents`
/// with the exponents in double-double, and `Full` with everything in double-double.
#[derive(Clone, Copy)]
enum Precision {
    Standard,
    Careful,
    Exponents,
    Full,
}

/// Garrappa (2015), section 3, in sqrt(s) coordinates: the trapezoid sum plus the residues of the
/// poles right of the contour, after splitting off n inverse powers of z.
fn contour(a: f64, b: f64, z: C64, radius: f64, n: usize, mode: Precision) -> Option<C64> {
    let full = matches!(mode, Precision::Full);
    let retry = !matches!(mode, Precision::Standard);
    // Keep the discretization and tail errors at the working precision after algebraic growth.
    let precision = -LN_EPSILON;
    let reserve = if full { 2.0 * precision } else { precision };
    let mut loss = reserve + precision;
    let rho = radius.powf(1.0 / a);
    (a <= MAXGAM && rho.is_finite()).then_some(())?;
    let poles = poles(a, z, rho);
    // E(a, b, z) = z^-n E(a, b - a n, z) - sum_k z^-k / Gamma(b - a k) over 1 <= k <= n.
    let w = minus_inverse(z, radius);
    let n = w.map_or(0, |_| n);
    // c² where the numerator w^(1 + 2 (a - b)) exp(w²) has stationary phase
    let saddle = b_minus_ak(a, b, n).hi - a - 0.5;
    let (left, cap) = if saddle > if retry { 0.5 } else { 3.0 * LN_2 } {
        // Keep the strip away from the singularity at zero.
        (0.5 * saddle.sqrt(), saddle.sqrt())
    } else if full {
        // Put nearby poles to the left to avoid cancellation with separately rounded residues.
        // Allow one unit of c² beyond the pole, keeping exp(2 c²) below 1 / sqrt(eps).
        let left = poles
            .last()
            .filter(|p| p.0 * p.0 + 1.0 <= precision / 4.0)
            .map_or(0.0, |p| p.0);
        (left, (left * left + 1.0).sqrt())
    } else if retry {
        // Limit phase cancellation with 2 |a - b| c <= 1 when 1/c² <= loss allows it.
        (0.0, (0.5 / (a - b).abs().max(1.0)).max(1.0 / loss.sqrt()))
    } else {
        (0.0, (3.0 * LN_2).sqrt())
    };
    let (layout, order, raise) = loop {
        let layout @ (m, c, h) = strip(&poles, loss, left, cap);
        // c^2 <= |s| <= c^2 + (mh)^2.
        let (low, high) = (c * c, c * c + (m * h).powi(2));
        let extent = high.max(1.0 / low);
        let growth = |b: f64| a.max((a - b).abs()) * extent.ln();
        // E(a, b, z) = 1/Gamma(b) + z E(a, a + b, z) (DLMF 10.46.3) lowers a - b for b < 0. The
        // retry avoids cancellation between the offset and the scaled integral.
        let raise = !retry && n == 0 && b < 0.0 && growth(b) > loss - precision;
        let order = if raise {
            Dd::new(a) + b
        } else {
            b_minus_ak(a, b, n)
        };
        let exponent = if n > 0 {
            // The series is better for a this large.
            (retry || a * extent.ln() <= loss - reserve).then_some(())?;
            // The factor z^-n reduces the integrand.
            let power = a - order.hi;
            (power * high.ln()).max(power * low.ln()) - a * n as f64 * rho.ln()
        } else {
            growth(order.hi)
        };
        (exponent <= f64::MAX.ln()).then_some(())?;
        if exponent <= loss - reserve {
            break (layout, order, raise);
        }
        (retry || n > 0).then_some(())?;
        loss += precision;
    };
    let quadrature = match mode {
        Precision::Standard => trapezoid::<false, false>,
        Precision::Careful => trapezoid::<true, false>,
        Precision::Exponents => trapezoid::<true, true>,
        Precision::Full => trapezoid_dd,
    };
    let start = quadrature(a, a - order, z, layout);
    // z^-n times a residue for b - a n is the one for b, as z = s^a.
    let (start, order) = match w {
        Some(w) if n > 0 => {
            let terms: Option<Vec<_>> = (1..=n).map(|k| inverse_power(a, b, k)).collect();
            (add_inverse_powers(start, &terms?, w), b.into())
        },
        _ => (start, order),
    };
    let (sum, scale) = add_residues(start, a, order, z, rho, &poles, layout.1);
    // Undo the step of the recurrence, if any.
    let (sum, scale) = if raise {
        let offset = rgamma(b);
        let product = sum * z;
        let value = product + offset;
        let rounding = mul_rounding(sum, z, product) / f64::EPSILON + abs(value) * 0.5;
        (value, abs_mul(scale, z) + rounding + c64(offset.abs() * COEFFICIENT_ERROR, 0.0))
    } else {
        (sum, scale)
    };
    checked_normal(sum, scale, z.is_real())
}

/// The relative check can underflow for subnormal components or miss one rounded to zero.
fn checked_normal(value: C64, scale: C64, real: bool) -> Option<C64> {
    (value.re.is_normal() && (real || value.im.is_normal())).then_some(())?;
    checked(value, scale * f64::EPSILON)
}

/// The poles s = ρ e^(iπt), |t| < 1, where s^a = z, as (Re sqrt(s), t) in ascending order.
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

/// The last index n, abscissa c and step h for w = c + i h k, with start < c <= cap. The strip and
/// tail exponential factors are at most exp(-loss) (Garrappa 2015, section 3). The tail also has
/// algebraic factors.
fn strip(poles: &[(f64, f64)], loss: f64, start: f64, cap: f64) -> (f64, f64, f64) {
    let edges = || poles.iter().map(|p| p.0).filter(|&x| x > start);
    // Strips between consecutive poles, up to the first that reaches cap.
    let lefts = once(start).chain(edges().take_while(|&x| x < cap));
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

/// Compensated sum (Ogita, Rump and Oishi 2005, Algorithm 4.4).
#[inline]
fn add_term(sum: C64, lo: C64, term: C64) -> (C64, C64) {
    let (re, im) = (two_sum(sum.re, term.re), two_sum(sum.im, term.im));
    (c64(re.0, im.0), lo + c64(re.1, im.1))
}

/// The trapezoid sum and its componentwise error bound in eps (exponents in double-double if `DD`).
fn trapezoid<const RETRY: bool, const DD: bool>(
    a: f64,
    power: Dd,
    z: C64,
    (n, c, h): (f64, f64, f64),
) -> (C64, C64) {
    let Dd { hi: p, lo: dp } = power;
    // Pair conjugate nodes, factoring Im z out of F(z) - F(conj(z)).
    let (mut sum, mut lo, mut scale) = (C64::ZERO, C64::ZERO, C64::ZERO);
    // Near z = 1, (s^a - 1) - (z - 1) reduces cancellation.
    let near_one = (z - 1.0).norm() <= 0.5;
    let shifted = if near_one { z - 1.0 } else { z };
    for k in 0..=n as i32 {
        let w = c64(c, h * f64::from(k));
        let modulus = w.norm_sqr();
        let (log_s, num) = if DD {
            // L and s + p L in double-double at the exact node c + i h k.
            let (hi, lo) = two_prod_split(h, f64::from(k));
            let (x, y) = (Dd::new(c), Dd { hi, lo });
            let (re, im) = (ln_dd_series::<2>(x * x + y * y), y.atan2_stirling(x).mul_pwr2(2.0));
            let e_re = Dd::dot([(x, x), (-y, y), (power, re)]);
            let e_im = Dd::dot([(x.mul_pwr2(2.0), y), (power, im)]);
            let e = c64(e_re.hi, e_im.hi).exp() * c64(e_re.lo, e_im.lo).exp();
            (c64(re.hi, im.hi), w * e)
        } else {
            let log_s = c64(modulus.ln(), 2.0 * (w.im / c).atan());
            (log_s, w * (w * w + log_s * p).exp())
        };
        let den = if near_one {
            cexpm1(log_s * a)
        } else {
            (log_s * a).exp()
        };
        let d = den - shifted;
        let f = num / d;
        let (g, im) = if z.is_real() {
            (f, C64::ZERO)
        } else {
            let d = den - shifted.conj();
            (num / d, f * z.im / d)
        };
        let weight = if k == 0 { 0.5 } else { 1.0 };
        (sum, lo) = add_term(sum, lo, c64(f.re + g.re, 2.0 * im.re) * weight);
        let l = log_s.norm_sqr().sqrt();
        let (log_error, exponent) = if DD {
            // L errs by under 2^-71 and s + p L by under 2^-71 (|p| (1 + |L|) + |s|), as the f64
            // tails of the log and atan series, below 2^-22, round within 4 eps. In eps, rounding L
            // and scaling it cost |L| / 2 each, and the rounded node, the low exponential and the
            // product 2.5.
            let dd = pow2(-71) / f64::EPSILON;
            (l + dd, 2.5 + dd * (p.abs() * (1.0 + l) + modulus))
        } else {
            // For L = log(s), p L costs |p| (2.5 + 1.5 |L|) eps from w, log, atan and scaling.
            let log_error = 2.5 + 1.5 * l;
            // Propagate the errors in w², p log(s) and the omitted low part of a - b.
            let exponent =
                2.5 * modulus + p.abs() * (log_error + 0.5 * l) + dp.abs() / f64::EPSILON * l;
            (log_error, exponent)
        };
        // Use the nearer denominator for both terms. In eps, exp costs 1 + 1 + 0.5 and cexpm1 costs
        // sqrt(18² + 3²) < 19 for its real and imaginary parts together.
        let distance = d.re.abs().max((den.im.abs() - shifted.im.abs()).abs());
        let size = den.l1_norm();
        let divisor = if near_one {
            ((size + 1.0) * a * log_error + 19.0 * size) / distance
        } else {
            (a * log_error + 2.5) * size / distance
        };
        // The shared numerator and pairing cost 0.5 + 2.5 + 1.5 + 0.5 eps on |f + g|. Each quotient
        // adds 0.5 + 3 eps for subtraction and Smith division.
        let common = exponent + 5.0;
        let quotient = divisor + 3.5;
        let norm = |v: C64| if RETRY { v.norm() } else { v.l1_norm() };
        let re = norm(f + g) * common + (norm(f) + norm(g)) * quotient;
        let parts = c64(re, 2.0 * norm(im) * (common + 2.0 * quotient));
        scale += parts * weight;
    }
    // The sum adds gamma_n^2 <= (n eps)^2 times the absolute sum (Ogita et al., Prop. 4.5).
    let value = sum + lo;
    // Include rounding in the final sum and scaling by h / π.
    let error = scale * (1.0 + n * n * f64::EPSILON) + abs(value) * 2.0;
    (value * (h / PI), error * (h / PI))
}

/// Keep the entire trapezoid sum in double-double when rounding individual quotients to f64 loses a
/// small component to cancellation.
fn trapezoid_dd(a: f64, p: Dd, z: C64, (n, c, h): (f64, f64, f64)) -> (C64, C64) {
    let exp = |u: Dd, v: Dd| (ComplexDd::cis(v.hi) * ComplexDd::cis(v.lo)).scale(u.exp());
    let x = Dd::new(c);
    let x2 = x * x;
    let mut sum = ComplexDd(Dd::ZERO, Dd::ZERO);
    let mut scale = 0.0;
    for k in -(n as i32)..=n as i32 {
        let y = Dd::new(h) * f64::from(k);
        let y2 = y * y;
        let e = frexp_f64(c.max(y.hi.abs())).1;
        let u = ln_dd(x2 + y2);
        let v = y.ldexp(-e).atan2(x.ldexp(-e)).mul_pwr2(2.0);
        let num = ComplexDd(x, y) * exp(x2 - y2 + p * u, x.mul_pwr2(2.0) * y + p * v);
        let sa = exp(u * a, v * a);
        let (re, im) = (sa.0 - z.re, sa.1 - z.im);
        let norm = re * re + im * im;
        let term = (num * ComplexDd(re, -im)).scale(Dd::ONE / norm);
        sum = sum + term;
        // Propagate the log error through both powers, including the sensitivity of the divisor.
        let amplification = C64::from(sa).norm() / norm.hi.sqrt();
        scale += C64::from(term).norm() * (1.0 + p.hi.abs() + (a + 1.0) * amplification);
    }
    let value = C64::from(sum);
    // Allow TOL² for the double-double node arithmetic and (2n eps)² for the sum.
    let error = scale * ((TOL * TOL + (2.0 * n * f64::EPSILON).powi(2)) / f64::EPSILON);
    (value * (h / PI), (c64(error, error) + abs(value) * 2.0) * (h / PI))
}

/// `sum` plus the residues at the poles right of `left`, and its componentwise error bound in eps.
fn add_residues(
    (mut sum, mut scale): (C64, C64),
    a: f64,
    b: Dd,
    z: C64,
    rho: f64,
    poles: &[(f64, f64)],
    left: f64,
) -> (C64, C64) {
    let log_z = ln_dd_c64(z);
    // Conjugate residues add exactly on the real axis. Each addition to sum rounds once.
    let real = z.is_real();
    for &(_, t) in poles.iter().filter(|p| p.0 > left && (!real || p.1 >= 0.0)) {
        let (s, log) = if a == 1.0 {
            (z, log_z)
        } else {
            // ln s = (ln z + 2πij) / a.
            let j = (0.5 * (a * t - log_z.1.hi / PI)).round();
            let log = (log_z.0 / a, (log_z.1 + Dd::FRAC_PI_2 * (4.0 * j)) / a);
            (c64(cospi(t), sinpi(t)) * rho, log)
        };
        let (term, weight) = residue(a, b, s, rho, log);
        let count = if real && t > 0.0 { 2.0 } else { 1.0 };
        sum += term * count;
        scale += weight * count + abs(sum) * 0.5;
    }
    if real {
        sum.im = 0.0;
        scale.im = 0.0;
    }
    (sum, scale)
}

/// The residue at the pole s = ρ e^(iπt) and its componentwise error bound in eps.
fn residue(a: f64, b: Dd, s: C64, rho: f64, log: (Dd, Dd)) -> (C64, C64) {
    // Correct fl(s) by the residual ln s - ln(fl(s)).
    let (ln_abs, arg) = ln_dd_c64(s);
    let residual = c64((log.0 - ln_abs).hi, (log.1 - arg).hi);
    let ds = s * residual;
    let c = Dd::ONE - b;
    let (re, im) = (c * log.0 + s.re + ds.re, c * log.1 + s.im + ds.im);
    // The error eps² (|ln z|₁ + 2) in ln z scales by (s + c) / a. Since |ln z|₁ / a <= |ln s|₁,
    // only the absolute part grows for a < 1. The error in ln(fl(s)) scales by s.
    let l = log.0.hi.abs() + log.1.hi.abs();
    let log_error = f64::EPSILON * l + 2.0 * f64::EPSILON / a.min(1.0);
    // For residual Δ, ds adds 2 eps ρ |Δ| from rounding and omits at most ρ |Δ|².
    let size = residual.norm();
    let shift = (c.hi.abs() + rho) * log_error
        + rho * f64::EPSILON * (l + 2.0)
        + rho * size * (size / f64::EPSILON + 2.0);
    // With an uncertain exponent, count the residue only as error, by its upper bound.
    if !(shift * f64::EPSILON <= TOL) {
        let bound = (re.hi + re.lo + shift * f64::EPSILON - a.ln() - LN_EPSILON).exp();
        return (C64::ZERO, c64(bound, bound));
    }
    let (head, tail) = (c64(re.hi, im.hi).exp(), c64(re.lo, im.lo).exp());
    let term = head * tail / a;
    // Both exponentials, their phases, the product and the quotient round.
    let (rounding, moved) = (abs_mul(abs(head), tail) * (5.0 / a), term.l1_norm() * shift);
    (term, rounding + c64(moved, moved))
}

/// (ln |v|, arg v) in double-double for finite nonzero v.
pub(crate) fn ln_dd_c64(v: C64) -> (Dd, Dd) {
    let e = frexp_f64(v.linf_norm()).1;
    let (re, im) = (Dd::new(v.re).ldexp(-e), Dd::new(v.im).ldexp(-e));
    (ln_dd(re * re + im * im).mul_pwr2(0.5) + Dd::LN_2 * f64::from(e), im.atan2(re))
}

/// The double-double product (hi + lo) w, exact for hi + lo = 1, errs by less than 3 eps^2 |hi| |w|
/// per component.
#[inline]
fn mul_dd((hi, lo): (C64, C64), w: C64) -> (C64, C64) {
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

/// |M| e for the multiplication matrix M of w.
fn abs_mul(e: C64, w: C64) -> C64 {
    e * w.re.abs() + c64(e.im, e.re) * w.im.abs()
}

/// The componentwise rounding bound of the product p = v w.
fn mul_rounding(v: C64, w: C64, p: C64) -> C64 {
    (abs_mul(abs(v), w) + abs(p)) * (0.5 * f64::EPSILON)
}

/// Componentwise and modulus error bounds after a product with w, plus `rounding`.
fn mul_error((parts, modulus): (C64, f64), (w, w_norm): (C64, f64), rounding: C64) -> (C64, f64) {
    let modulus = modulus * w_norm + rounding.l1_norm();
    let parts = abs_mul(parts, w) + rounding;
    let parts = c64(parts.re.min(modulus), parts.im.min(modulus));
    (parts, modulus.min(parts.l1_norm()))
}
