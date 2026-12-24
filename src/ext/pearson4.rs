//! Pearson type IV distribution

use core::f64::consts::LN_2;

use super::hyp2f1_recur::ln_dd;
use super::quadpack::quad_unimodal;
use crate::consts::FRAC_1_SQRT_PI;
use crate::utils::mul_exp_dd;
use crate::xsf::STIRLING_COEFFS;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::poch;
use crate::xsf::log::clog1p;

/// sinh(s) = 2^60, where the tail in s is exponential to within rounding
const TAIL_START: f64 = 61.0 * LN_2;
/// Largest m or |ν|, as the rounding error of `log_ratios` is about 2^-104 times that
const MAX_PARAMETER: f64 = 1e20;
/// Relative tolerance of each piece of the integral, with a true error far below it
const QUAD_TOLERANCE: f64 = 1e-13;

/// x = tan(θ), as sqrt(1 + x^2), sin(θ) and cos(θ)
struct Point {
    hypot: Dd,
    sin: Dd,
    cos: Dd,
}

impl Point {
    fn new(x: Dd) -> Self {
        let scale = x.abs().hi.max(1.0);
        let (sin, cos) = (x / scale, 1.0 / Dd::new(scale));
        let norm = (sin * sin + cos * cos).sqrt();
        Self {
            hypot: norm * scale,
            sin: sin / norm,
            cos: cos / norm,
        }
    }
}

pub(super) struct Pearson4 {
    /// 2 m
    two_m: Dd,
    nu: Dd,
    /// 2 m - i ν
    w: C64,
    mode: Point,
    /// The density at the mode, times `mode.hypot`, where the leading terms of Stirling's formula
    /// for |Γ(m + i ν/2) / Γ(m)|^2 cancel
    peak: f64,
}

impl Pearson4 {
    /// `f` of the distribution, `Some(NaN)` where that is undefined, and `None` for parameters that
    /// are too large to support
    fn evaluate(x: f64, m: f64, nu: f64, f: impl FnOnce(Self) -> f64) -> Option<f64> {
        if m <= 0.5 || [x, m, nu].into_iter().any(f64::is_nan) {
            Some(f64::NAN)
        } else {
            (m <= MAX_PARAMETER && nu.abs() <= MAX_PARAMETER)
                .then(|| f(Self::new(m.into(), nu.into())))
        }
    }

    pub(super) fn new(m: Dd, nu: Dd) -> Self {
        let two_m = 2.0 * m;
        let correction =
            stirling_correction(c64(m.hi, 0.5 * nu.hi)) - stirling_correction(m.hi.into());
        Self {
            two_m,
            nu,
            w: c64(two_m.hi, -nu.hi),
            mode: Point::new(-nu / two_m),
            peak: FRAC_1_SQRT_PI * poch(m.hi - 0.5, 0.5) * (2.0 * correction).exp(),
        }
    }

    /// sin(θ - θ0), and the logarithms of sqrt(1 + x^2) and the density, relative to those at the
    /// mode x0 = tan(θ0)
    fn log_ratios(&self, x: &Point) -> (f64, Dd, Dd) {
        let x0 = &self.mode;
        let sin = x.sin * x0.cos - x.cos * x0.sin;
        let cos = x.cos * x0.cos + x.sin * x0.sin;
        let log_hypot = ln_dd(x.hypot * x0.cos);
        let log_density = sin.atan2(cos) * -self.nu - log_hypot * self.two_m;
        (sin.hi, log_hypot, log_density)
    }

    /// The density as c exp(log)
    pub(super) fn density(&self, x: Dd) -> (f64, Dd) {
        let log = if x.hi.is_infinite() {
            Dd::new(f64::NEG_INFINITY)
        } else {
            self.log_ratios(&Point::new(x)).2
        };
        (self.peak * self.mode.cos.hi, log)
    }

    /// Integral of the density from a finite x, over s in y = a + sqrt(1 + a^2) sinh(s)
    ///
    /// With a = tan(α) and h = sinh(s), (1 + i y) / (1 + i a) = 1 + (sin(α) + i cos(α)) h.
    pub(super) fn sf(&self, x: Dd) -> f64 {
        let x = Point::new(x);
        let (sin, log_hypot, log_density) = self.log_ratios(&x);
        // Start from the larger of x and the mode, where the density is largest.
        let (a, start, slope, scale) = if sin > 0.0 {
            let scale = mul_exp_dd(self.peak, log_hypot + log_density);
            (&x, 0.0, self.w.norm() * sin, scale)
        } else {
            (&self.mode, (sin * x.hypot.hi).asinh(), 0.0, self.peak)
        };
        let direction = c64(a.sin.hi, a.cos.hi);
        let integrand = |s: f64| s.cosh() * (-self.decay(direction, slope, s.sinh())).exp();
        let width = 1.0 / (self.w.re.sqrt() + slope);
        let body = quad_unimodal(integrand, start, TAIL_START, 0.0, width, QUAD_TOLERANCE);
        let tail = integrand(TAIL_START) / (self.w.re - 1.0);
        (scale * (body + tail)).clamp(0.0, 1.0)
    }

    /// Re(w ln(1 + z)) for z = `direction` h, where `slope` = Re(w `direction`)
    fn decay(&self, direction: C64, slope: f64, h: f64) -> f64 {
        let z = direction * h;
        if h.abs() < 0.25 {
            // The linear terms cancel near the mode.
            slope * h + (self.w * clog1pmx(z)).re
        } else {
            (self.w * clog1p(z)).re
        }
    }
}

/// ln(1 + z) - z for |z| <= 1/4, from ln(1 + z) = 2 atanh(t) with t = z / (2 + z)
fn clog1pmx(z: C64) -> C64 {
    let t = z / (2.0 + z);
    let t2 = t * t;
    // The powers of t^2 above 2^-53, where |t| <= 1/7
    let tail = (1..=10)
        .rev()
        .fold(c64(0.0, 0.0), |p, i| p * t2 + 1.0 / f64::from(2 * i + 1));
    t * (2.0 * t2 * tail - z)
}

/// Re(ln Γ(z)) minus its leading terms Re((z - 1/2) ln(z) - z) + ln(2 π) / 2 (DLMF 5.11.1)
fn stirling_correction(z: C64) -> f64 {
    if z.norm() < 10.0 {
        ((z + 0.5) * clog1p(1.0 / z)).re - 1.0 + stirling_correction(z + 1.0)
    } else {
        // At |z| >= 10 the first omitted term is below 2e-18.
        let rz = 1.0 / z;
        (rz * (rz * rz).evalpoly(&STIRLING_COEFFS)).re
    }
}

/// Probability density function of the Pearson type IV distribution
///
/// # Definition
///
/// $$
/// f(x; m, \nu) = \frac{1}{\B\left(m - \frac{1}{2}, \frac{1}{2}\right)}
/// \left|\frac{\Gamma(m + i\nu/2)}{\Gamma(m)}\right|^2
/// \left(1 + x^2\right)^{-m} e^{-\nu \arctan x}
/// $$
///
/// where $m > 1/2$ is the shape and $\nu$ the skewness parameter [^Heinrich].
///
/// - A positive $\nu$ moves the mode $-\nu / (2 m)$ and the longer tail to the left, and
///   $f(x; m, \nu) = f(-x; m, -\nu)$
/// - For $\nu = 0$, $\sqrt{2 m - 1} \\, x$ has Student's t distribution with $2 m - 1$ degrees of
///   freedom
/// - With location $\lambda$ and scale $a > 0$, the density is $f((x - \lambda) / a) / a$
/// - Returns `Some(NaN)` if $m \le 1/2$ or any argument is NaN
/// - Returns `None` if $m$ or $|\nu|$ is above $10^{20}$, including infinity
/// - Less accurate if $m$ or $|\nu|$ is above about $10^{17}$
///
/// # See also
///
/// - [`pearson4_logpdf`]: Logarithm of the density
/// - [`pearson4_cdf`]: Cumulative distribution function
/// - [`pearson4_sf`]: Survival function
///
/// [^Heinrich]: Heinrich, [A Guide to the Pearson Type IV
///     Distribution](https://inspirehep.net/files/883c282e98b197af379b605df06cf115),
///     CDF/MEMO/STATISTICS/PUBLIC/6820, 2004.
#[must_use]
pub fn pearson4_pdf(x: f64, m: f64, nu: f64) -> Option<f64> {
    Pearson4::evaluate(x, m, nu, |p| {
        let (c, log) = p.density(x.into());
        mul_exp_dd(c, log)
    })
}

/// Logarithm of the probability density function of the Pearson type IV distribution
///
/// # Definition
///
/// $$ \ln f(x; m, \nu) $$
///
/// where $f$ is [`pearson4_pdf`].
///
/// - Returns `Some(NaN)` and `None` as [`pearson4_pdf`] does
/// - Finite where the density underflows
/// - With location $\lambda$ and scale $a > 0$, it is $\ln f((x - \lambda) / a) - \ln a$
///
/// # See also
///
/// - [`pearson4_pdf`]: Probability density function
#[must_use]
pub fn pearson4_logpdf(x: f64, m: f64, nu: f64) -> Option<f64> {
    Pearson4::evaluate(x, m, nu, |p| {
        let (c, log) = p.density(x.into());
        log.hi + (log.lo + c.ln())
    })
}

/// Cumulative distribution function of the Pearson type IV distribution
///
/// # Definition
///
/// $$ F(x; m, \nu) = \int_{-\infty}^x f(t; m, \nu) \dd t $$
///
/// where $f$ is [`pearson4_pdf`].
///
/// - With location $\lambda$ and scale $a > 0$, it is $F((x - \lambda) / a)$
/// - Returns `Some(NaN)` and `None` as [`pearson4_pdf`] does
///
/// # See also
///
/// - [`pearson4_sf`]: Survival function
/// - [`pearson4_pdf`]: Probability density function
/// - [`stdtr`](crate::stdtr): CDF of the Student t distribution
#[must_use]
pub fn pearson4_cdf(x: f64, m: f64, nu: f64) -> Option<f64> {
    pearson4_sf(-x, m, -nu)
}

/// Survival function of the Pearson type IV distribution
///
/// # Definition
///
/// $$ 1 - F(x; m, \nu) = F(-x; m, -\nu) $$
///
/// where $F$ is [`pearson4_cdf`].
///
/// - Returns `Some(NaN)` and `None` as [`pearson4_pdf`] does
///
/// # See also
///
/// - [`pearson4_cdf`]: Cumulative distribution function
/// - [`pearson4_pdf`]: Probability density function
#[must_use]
pub fn pearson4_sf(x: f64, m: f64, nu: f64) -> Option<f64> {
    Pearson4::evaluate(x, m, nu, |p| {
        if x.is_finite() {
            p.sf(x.into())
        } else {
            0.5 - 0.5 * x.signum()
        }
    })
}
