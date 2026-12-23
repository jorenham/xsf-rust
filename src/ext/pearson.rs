//! Pearson's system of distributions

use core::f64::consts::TAU;

use super::pearson4::Pearson4;
use crate::utils::{mul_exp_dd, pow2};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::{
    IncbetNorm, LGAM_STIRLING_MIN, betainc_xy_lambda, incbet_cf_log, incbet_corr,
    incbet_lnpow_ratio,
};

/// Up to this excess kurtosis k, the square of (1 + 2 ρ) s = s (k + 6) / (3 (k + 2 - s^2)) can't
/// overflow for a skewness s: if s > 2^54 then k + 2 - s^2 >= 2, as k - s^2 is a multiple of
/// ulp(s)^2 >= 4, and otherwise k + 2 - s^2 >= 2^-160.
const MAX_KURTOSIS: f64 = 1e100;
/// Larger |z| count as infinite, as the density and the tail underflow there for any moments
const MAX_POINT: f64 = 1e200;
/// Type III is the limit of type I for ρ = 1 / (a + b) -> 0
const TYPE_3_RHO: f64 = pow2(-500);

/// A point x = 1 - y of the beta distribution with shapes a and b
struct BetaPoint {
    a: f64,
    b: f64,
    x: f64,
    y: f64,
    /// a y - b x, which cancels near the mean
    lambda: f64,
}

impl BetaPoint {
    fn reflect(self) -> Self {
        Self {
            a: self.b,
            b: self.a,
            x: self.y,
            y: self.x,
            lambda: -self.lambda,
        }
    }

    fn sf(&self) -> f64 {
        betainc_xy_lambda(self.b, self.a, self.y, self.x, Some(-self.lambda), true)
    }

    /// x^a y^b / B(a, b) as c exp(log)
    fn power(self) -> (f64, f64) {
        let p = if self.lambda < 0.0 {
            self.reflect()
        } else {
            self
        };
        if p.a.min(p.b) < LGAM_STIRLING_MIN {
            let norm = &mut IncbetNorm::default();
            (1.0, incbet_cf_log(p.a, p.b, p.x, p.y, None, norm).0)
        } else {
            let peak = (p.a / (p.a + p.b) * (p.b / TAU)).sqrt() * incbet_corr(p.a, p.b).exp();
            (peak, incbet_lnpow_ratio(p.a, p.b, p.x, -p.lambda))
        }
    }
}

/// A point z of a distribution with mean 0 and variance 1
enum Pearson {
    /// Types I to III and VI, with the derivative of ln(x / y) to z
    Beta(BetaPoint, f64),
    /// Type IV, with its point x and the derivative of that to z
    Type4(Pearson4, Dd, f64),
}

impl Pearson {
    /// `f` at z, `limit` if z is infinite or outside the support, `Some(NaN)` if undefined, and
    /// `None` if the kurtosis is too large to support
    fn evaluate(
        [z, skewness, kurtosis]: [f64; 3],
        limit: f64,
        f: impl FnOnce(Self) -> f64,
    ) -> Option<f64> {
        let skewness2 = Dd::new(skewness) * skewness;
        let excess = Dd::new(kurtosis) + 2.0 - skewness2;
        if [z, skewness, kurtosis].into_iter().any(f64::is_nan) {
            Some(f64::NAN)
        } else if kurtosis > MAX_KURTOSIS {
            None
        } else if !(excess.hi > 0.0) {
            Some(f64::NAN)
        } else if z.abs() > MAX_POINT {
            Some(limit)
        } else {
            // 1 / (a + b) for the shapes of type I
            let rho = (3.0 * skewness2 - 2.0 * Dd::new(kurtosis)) / (6.0 * excess);
            Some(Self::new(z, skewness, rho).map_or(limit, f))
        }
    }

    /// `None` outside the support
    fn new(z: f64, skewness: f64, rho: Dd) -> Option<Self> {
        let rho = if rho.hi.abs() < TYPE_3_RHO {
            Dd::new(TYPE_3_RHO)
        } else {
            rho
        };
        // The discriminant of A + B z + C z^2 in p'(z) / p(z) = -(D z + B) / (A + B z + C z^2), up
        // to a positive factor. Its roots are the ends of the support, if real.
        let slope = (2.0 * rho + 1.0) * skewness;
        let discriminant = slope * slope + 16.0 * rho * (rho + 1.0);
        let root = discriminant.abs().sqrt();
        if discriminant.hi > 0.0 {
            Self::beta(z, slope, rho, root)
        } else if -rho.hi < pow2(-51) / (1.0 + z * z) {
            // Type III is closer: this changes ln(p) by about ρ z^4 / 4, while the error of
            // `Pearson4` is about 2^-104 / ρ.
            Self::new(z, skewness, Dd::new(0.0))
        } else {
            let m = 1.0 - 0.5 / rho;
            let nu = slope / (rho * root);
            let x = (slope - 4.0 * rho * z) / root;
            Some(Self::Type4(Pearson4::new(m, nu), x, (-4.0 * rho / root).hi))
        }
    }

    fn beta(z: f64, slope: Dd, rho: Dd, root: Dd) -> Option<Self> {
        // For a positive skewness, the nearest end of the support is at -end.
        let mirrored = slope.hi < 0.0;
        let z = if mirrored { -z } else { z };
        let b_rho = 0.5 * slope.abs() / root + 0.5;
        let end = 2.0 * (rho + 1.0) / (b_rho * root);
        let a = 2.0 * end / root;
        // The ends of the support are at 0, up to rounding and the ρ of type III.
        let snap = |t: Dd| {
            if t.hi.abs() < pow2(-96) {
                Dd::new(0.0)
            } else {
                t
            }
        };
        // The distance to the nearest end, relative to that of the mean
        let distance = snap((end + z) / end);
        // This is x for type I, and -x / y for type VI.
        let ratio = rho * a * distance;
        let lambda = -a * (z / end);
        let (b, x, y, lambda, derivative) = if rho.hi > 0.0 {
            let y = snap(1.0 - ratio);
            (b_rho / rho, ratio, y, lambda, 1.0 / (end * distance * y))
        } else {
            let y = 1.0 / (1.0 - ratio);
            (1.0 - 1.0 / rho, -ratio * y, y, (lambda + ratio) * y, 1.0 / (end * distance))
        };
        let point = BetaPoint {
            a: a.hi,
            b: b.hi,
            x: x.hi,
            y: y.hi,
            lambda: lambda.hi,
        };
        let point = if mirrored { point.reflect() } else { point };
        (distance.hi >= 0.0 && y.hi >= 0.0).then_some(Self::Beta(point, derivative.hi))
    }

    fn sf(self) -> f64 {
        match self {
            Self::Beta(point, _) => point.sf(),
            Self::Type4(dist, x, _) => dist.sf(x),
        }
    }

    /// The density as c exp(log)
    fn density(self) -> (f64, Dd) {
        match self {
            Self::Beta(point, derivative) if derivative.is_finite() => {
                let (c, log) = point.power();
                (c * derivative, log.into())
            },
            // The limit at an end of the support, which is 0 or infinite unless the shape is 1
            Self::Beta(BetaPoint { a, b, lambda, .. }, _) => {
                let shape = if lambda > 0.0 { a } else { b };
                (0.0_f64.powf(shape - 1.0), Dd::new(0.0))
            },
            Self::Type4(dist, x, derivative) => {
                let (c, log) = dist.density(x);
                (c * derivative, log)
            },
        }
    }
}

/// Probability density function of the standardized Pearson distribution
///
/// # Definition
///
/// The density with mean 0, variance 1, skewness $\gamma_1$ and excess kurtosis $\gamma_2$ that
/// solves [^Pearson]
///
/// $$
/// \frac{f'(x)}{f(x)} = -\frac{
///     \gamma_1 (\gamma_2 + 6) + (10 \gamma_2 - 12 \gamma_1^2 + 12) x
/// }{
///     4 \gamma_2 - 3 \gamma_1^2 + 12 + \gamma_1 (\gamma_2 + 6) x + (2 \gamma_2 - 3 \gamma_1^2) x^2
/// }
/// $$
///
/// Up to location and scale, it is one of these types:
///
/// | Type | Condition                                      | Distribution                    |
/// | ---- | ---------------------------------------------- | ------------------------------- |
/// | 0    | $\gamma_1 = \gamma_2 = 0$                      | normal                          |
/// | I    | $\gamma_1^2 - 2 < \gamma_2 < 3 \gamma_1^2 / 2$ | beta                            |
/// | II   | $\gamma_1 = 0$, $-2 < \gamma_2 < 0$            | symmetric beta                  |
/// | III  | $\gamma_2 = 3 \gamma_1^2 / 2$                  | gamma                           |
/// | IV   | $\gamma_2 > \gamma_V$                          | [type IV](crate::pearson4_pdf)  |
/// | V    | $\gamma_2 = \gamma_V$                          | inverse gamma                   |
/// | VI   | $3 \gamma_1^2 / 2 < \gamma_2 < \gamma_V$       | beta prime                      |
/// | VII  | $\gamma_1 = 0$, $\gamma_2 > 0$                 | Student's t                     |
///
/// Here $\gamma_V = 6 (\gamma_1^2 - 2 + r) / (6 - r)$ with $r = \sqrt{\gamma_1^2 + 4}$ if $r < 6$,
/// and $\gamma_V = \infty$ otherwise.
///
/// - For type VII, Student's t distribution has $4 + 6 / \gamma_2$ degrees of freedom
/// - Continuous in all arguments across the borders between the types
/// - With mean $\mu$ and standard deviation $\sigma$, it is $f((x - \mu) / \sigma) / \sigma$
/// - For type III, it is [`scipy.stats.pearson3`][scipy] with skewness $\gamma_1$
/// - 0 outside the support, and the limit from inside, which can be $\infty$, at a finite end of it
/// - Returns `Some(NaN)` if $\gamma_2 \le \gamma_1^2 - 2$, where no such density exists, or if any
///   argument is NaN
/// - Returns `None` if $\gamma_2 > 10^{100}$
///
/// # See also
///
/// - [`pearson_logpdf`]: Logarithm of the density
/// - [`pearson_cdf`]: Cumulative distribution function
/// - [`pearson_sf`]: Survival function
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.pearson3.html
///
/// [^Pearson]: Pearson, [Mathematical Contributions to the Theory of Evolution. XIX. Second
///     Supplement to a Memoir on Skew Variation](https://doi.org/10.1098/rsta.1916.0009), 1916.
#[must_use]
pub fn pearson_pdf(x: f64, skewness: f64, excess_kurtosis: f64) -> Option<f64> {
    Pearson::evaluate([x, skewness, excess_kurtosis], 0.0, |p| {
        let (c, log) = p.density();
        mul_exp_dd(c, log)
    })
}

/// Logarithm of the probability density function of the standardized Pearson distribution
///
/// # Definition
///
/// $$ \ln f(x; \gamma_1, \gamma_2) $$
///
/// where $f$ is [`pearson_pdf`].
///
/// - Returns `Some(NaN)` and `None` as [`pearson_pdf`] does
/// - Finite where the density underflows inside the support, for $|x| \le 10^{70}$
/// - With mean $\mu$ and standard deviation $\sigma$, it is
///   $\ln f((x - \mu) / \sigma) - \ln \sigma$
///
/// # See also
///
/// - [`pearson_pdf`]: Probability density function
#[must_use]
pub fn pearson_logpdf(x: f64, skewness: f64, excess_kurtosis: f64) -> Option<f64> {
    Pearson::evaluate([x, skewness, excess_kurtosis], f64::NEG_INFINITY, |p| {
        let (c, log) = p.density();
        log.hi + (log.lo + c.ln())
    })
}

/// Cumulative distribution function of the standardized Pearson distribution
///
/// # Definition
///
/// $$ F(x; \gamma_1, \gamma_2) = \int_{-\infty}^x f(t; \gamma_1, \gamma_2) \dd t $$
///
/// where $f$ is [`pearson_pdf`], with skewness $\gamma_1$ and excess kurtosis $\gamma_2$.
///
/// - With mean $\mu$ and standard deviation $\sigma$, it is $F((x - \mu) / \sigma)$
/// - 0 or 1 outside the support
/// - Returns `Some(NaN)` and `None` as [`pearson_pdf`] does
///
/// # See also
///
/// - [`pearson_sf`]: Survival function
/// - [`pearson_pdf`]: Probability density function
/// - [`pearson4_cdf`](crate::pearson4_cdf): CDF of the type IV distribution from its own parameters
#[must_use]
pub fn pearson_cdf(x: f64, skewness: f64, excess_kurtosis: f64) -> Option<f64> {
    pearson_sf(-x, -skewness, excess_kurtosis)
}

/// Survival function of the standardized Pearson distribution
///
/// # Definition
///
/// $$ 1 - F(x; \gamma_1, \gamma_2) = F(-x; -\gamma_1, \gamma_2) $$
///
/// where $F$ is [`pearson_cdf`].
///
/// - Returns `Some(NaN)` and `None` as [`pearson_pdf`] does
///
/// # See also
///
/// - [`pearson_cdf`]: Cumulative distribution function
/// - [`pearson_pdf`]: Probability density function
#[must_use]
pub fn pearson_sf(x: f64, skewness: f64, excess_kurtosis: f64) -> Option<f64> {
    Pearson::evaluate([x, skewness, excess_kurtosis], 0.5 - 0.5 * x.signum(), Pearson::sf)
}
