use core::f64::consts::{LN_2, PI, TAU};

use num_complex::Complex;

use crate::utils::is_nonpos_int;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::{consts::MAXGAM, dd_real::DoubleDouble as Dd, psi};
use crate::xsf::complex::cpow_integral;
use crate::xsf::sinpi_sub;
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
/// - Returns `Some(NaN)` if $\alpha \le 0$ or any argument is nonfinite. For complex $z$
///   both components are NaN.
/// - Returns `None` if the evaluation fails numerically.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.46.E3>.
///
/// # Types
/// - `T`: [`f64`] or [`Complex<f64>`](num_complex::Complex).
///
/// # See also
/// - [`rgamma`]: Reciprocal gamma function $1/\Gamma(z)$
#[must_use]
pub fn mittag_leffler<T: MittagLefflerArg>(alpha: f64, beta: f64, z: T) -> Option<T> {
    z.mittag_leffler(alpha, beta)
}

/// Sum small arguments directly and invert the Laplace transform elsewhere.
fn evaluate(a: f64, b: f64, z: C64) -> Option<C64> {
    if a <= 0.0 || !a.is_finite() || !b.is_finite() || !z.is_finite() {
        return Some(C64::NAN);
    }
    // Specializations of the defining series (DLMF 10.46.E3, 7.6.E1).
    let r = z.norm();
    let value = match (a, b) {
        (0.5, 1.0) => erfcx(Complex::from(-z)).into(),
        (1.0, 1.0) => z.exp(),
        (2.0, 1.0) => (-z).sqrt().cos(),
        _ if !r.is_finite() => return None,
        _ if r == 0.0 => mul_rgamma(C64::ONE, b),
        (1.0, _) if is_nonpos_int(b) => {
            // Apply the phase before the two half-exponentials to retain small components.
            let (e, h) = (C64::cis(z.im), (0.5 * z.re).exp());
            let p = cpow_integral(z, (1.0 - b).into());
            // Conjugating p exchanges sums and differences in each product component.
            checked(p * e, p.conj() * e)? * h * h
        },
        _ if r <= 1.0 => series(a, b, z, r)?,
        // Log convexity bounds every ratio by r / Gamma(1 + a) <= sqrt(eps/2).
        // Only the linear correction can matter at binary64 precision.
        _ if a > MAXGAM - 1.0 => {
            (z.is_real() && b >= 1.0 && r <= (0.5 * f64::EPSILON).sqrt() * f64::MAX)
                .then(|| mul_rgamma(C64::ONE, b) + mul_rgamma(z, a + b))?
        },
        _ => contour(a, b, z, r)?,
    };
    value.is_finite().then_some(value)
}

const TOL: f64 = 1e-13;

/// Reject cancellation or phase sensitivity that can consume the relative error budget.
fn checked(value: C64, scale: C64) -> Option<C64> {
    let reliable = |x: f64, norm: f64| norm.abs() <= (TOL / f64::EPSILON) * x.abs();
    (scale.is_finite() && reliable(value.re, scale.re) && reliable(value.im, scale.im))
        .then_some(value)
}

/// v / Gamma(x). Above MAXGAM, shift down enough factors of at least two to
/// bring every nonzero subnormal coefficient into the normal range before division.
fn mul_rgamma(v: C64, x: f64) -> C64 {
    if x > MAXGAM {
        let n = f64::from(f64::MANTISSA_DIGITS);
        v * rgamma(x - n) / pow_rising(x - n, n)
    } else {
        v * rgamma(x)
    }
}

/// Sum in the unit disk. At x >= 2 the ratios decrease by log convexity:
/// Gamma(x + a) / Gamma(x) >= (Gamma(x) / Gamma(x - 1))^a = (x - 1)^a.
fn series(a: f64, b: f64, z: C64, r: f64) -> Option<C64> {
    // Limit the first-order rounding budget k eps of the recurrence.
    const MAX_TERMS: u32 = (TOL / f64::EPSILON) as u32;
    let first = if b >= 2.0 { 1.0 } else { rgamma(b) };
    let (mut term, mut power) = (C64::from(first), C64::ONE);
    let (mut sum, mut scale) = (term, C64::from(first.abs()));
    let mut x = b;
    for k in (1..=MAX_TERMS).map(f64::from) {
        let prev = x;
        x = a.mul_add(k, b);
        term = if prev >= 2.0 {
            term * z / pow_rising(prev, a)
        } else {
            power *= z;
            if (-MAXGAM..=-1.0).contains(&x) {
                // Reflection (DLMF 5.5.E3) needs the residual near poles and at large negative x.
                let d = (Dd::new(a) * k + b).lo;
                let g = gamma(-x) * (1.0 - d * psi(-x));
                power * (g * (-x * sinpi_sub(x, -d) / PI))
            } else {
                mul_rgamma(power, x)
            }
        };
        sum += term;
        scale += c64(term.re.abs(), term.im.abs());
        let target = f64::EPSILON * sum.norm();
        let done = if x >= 2.0 && term.norm() <= target {
            let q = r / (x - 1.0).powf(a);
            term.norm() * q <= (1.0 - q) * target
        } else {
            // Reflection bounds all later |rgamma| by Gamma(1 - x) / π for x <= -3.
            x <= -3.0 && r < 1.0 && power.norm() * gamma(1.0 - x) * r <= PI * (1.0 - r) * target
        };
        if done {
            return checked(sum, scale)
                .map(|s| if b >= 2.0 { mul_rgamma(s, b) } else { s })
                .or_else(|| contour(a, b, z, r));
        }
    }
    None
}

/// Garrappa (2015), section 3, in sqrt(s) coordinates. Match the strip errors
/// exp(x^2 - 2π |x - c| / h) at x = l, r to the tail exp(c^2 - (Nh)^2).
/// Limit exp(c^2) to 8 and reserve a second precision for algebraic factors.
fn contour(a: f64, b: f64, z: C64, radius: f64) -> Option<C64> {
    // Remove the vanishing leading inverse power via E(a, 0, z) = z E(a, a, z).
    let shift = b == a && radius > 1.0;
    let b = if shift { 0.0 } else { b };
    let cap = (3.0 * LN_2).sqrt();
    let loss = -2.0 * f64::EPSILON.ln();
    let rho = radius.powf(1.0 / a);
    (a <= MAXGAM && rho.is_finite()).then_some(())?;
    let arg = z.im.atan2(z.re) / PI;
    let m = (a / 2.0).ceil() as i32;
    let mut poles: Vec<_> = (-m..=m)
        .map(|j| (arg + 2.0 * f64::from(j)) / a)
        .filter(|t| t.abs() < 1.0)
        .map(|t| (rho.sqrt() * cospi(t / 2.0), t))
        .collect();
    poles.sort_unstable_by(|x, y| x.0.total_cmp(&y.0));
    let mut left = 0.0;
    let mut best = (f64::INFINITY, 0.0, 0.0);
    for right in poles.iter().map(|p| p.0).chain([f64::INFINITY]) {
        let right = right.min(2.0 * cap - left);
        let h = TAU * (right - left) / (2.0 * loss + left * left + right * right);
        let c = left + h * (loss + left * left) / TAU;
        let n = (loss + c * c).sqrt() / h;
        if n < best.0 {
            best = (n, c, h);
        }
        if right >= cap {
            break;
        }
        left = right;
    }
    let (n, c, h) = best;
    let n = n.ceil();
    // |s| ranges from c^2 to c^2 + (nh)^2. Allow the powers one precision of growth.
    let extent = (c * c + (n * h).powi(2)).max(1.0 / (c * c));
    let power = a.max((a - b).abs());
    (power * extent.ln() <= loss / 2.0).then_some(())?;
    // Pair conjugate nodes. Factor Im z out of F(z) - F(conj(z)) before subtraction.
    let (mut sum, mut scale) = (C64::ZERO, C64::ZERO);
    for k in 0..=n as i32 {
        let w = c64(c, h * f64::from(k));
        let s = w * w;
        let log_s = s.ln();
        let num = w * (s + log_s * (a - b)).exp();
        let den = (log_s * a).exp();
        let f = num / (den - z);
        let (g, im) = if z.is_real() {
            (f, C64::ZERO)
        } else {
            let d = den - z.conj();
            (num / d, f * z.im / d)
        };
        let weight = if k == 0 { 0.5 } else { 1.0 };
        sum += c64(f.re + g.re, 2.0 * im.re) * weight;
        scale += c64(f.l1_norm() + g.l1_norm(), 2.0 * im.l1_norm()) * weight;
    }
    sum *= h / PI;
    // A relative perturbation of s enters s^p multiplied by p.
    scale *= (1.0 + power) * (h / PI);
    for (_, t) in poles.into_iter().filter(|p| p.0 > c) {
        let s = c64(cospi(t), sinpi(t)) * rho;
        let term = (s + c64(rho.ln(), PI * t) * (1.0 - b)).exp() / a;
        sum += term;
        // The exponent changes by (s + 1 - b) d(log s). Include both the input's
        // relative error divided by a and rounding of the pole angle πt.
        let sensitivity = 1.0 / a + PI * t.abs();
        let weight = term.l1_norm() * (1.0 + (rho + (1.0 - b).abs()) * sensitivity);
        scale += c64(weight, weight);
    }
    if z.is_real() {
        sum.im = 0.0;
        scale.im = 0.0;
    }
    if shift {
        // Apply the absolute values of the division matrix to both error estimates.
        let u = z / radius;
        scale = (scale * u.re.abs() + c64(scale.im, scale.re) * u.im.abs()) / radius;
        sum /= z;
    }
    checked(sum, scale)
}
