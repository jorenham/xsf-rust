//! Positive correlation integrals for Student t probabilities, using the Plackett derivative
//! averaged over the chi scale (Genz, <https://doi.org/10.1023/B:STCO.0000035304.20635.31>).

use std::f64::consts::{LN_2, SQRT_2, TAU};

use crate::ext::quadpack::quad;
use crate::utils::DENORM_MIN;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::{beta, bivariate_normal_cdf, stdtr, trivariate_normal_cdf};

/// Twice the 50-epsilon roundoff floor of the embedded Gauss-Kronrod rule.
const REL_TOL: f64 = 100.0 * f64::EPSILON;

/// The determinant tolerance of the trivariate normal CDF at a singular matrix.
const DET_TOL: f64 = 8.0 * f64::EPSILON;

/// The eighth power maps the first Kronrod node (about 0.002) below f64 epsilon.
const ENDPOINT_POWER: i32 = 8;

/// Use local coordinates for intervals shorter than half the endpoint scale.
const SHORT_INTERVAL: f64 = 0.5;

/// Subtract CDFs directly when the interval contains at least half the larger tail.
const MIN_TAIL_FRACTION: f64 = 0.5;

/// Cluster nodes at both ends to resolve thin boundary layers.
fn endpoint_integral(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    if a == b {
        return 0.0;
    }
    let half = 0.5 * (b - a);
    let integrand = |u: f64| {
        let v = u.powi(ENDPOINT_POWER - 1);
        let x = half * u * v;
        (f64::from(ENDPOINT_POWER) * half * v) * (f(a + x) + f(b - x))
    };
    quad(integrand, 0.0, 1.0, 0.0, REL_TOL).0
}

/// Log of x*y/z for positive factors whose product or quotient can overflow.
fn log_product_ratio(x: f64, y: f64, z: f64) -> f64 {
    x.ln() + y.ln() - z.ln()
}

/// Minus the log of the bivariate radial survival at radius x * scale.
fn radial_exponent(x: f64, scale: f64, nu: f64) -> f64 {
    let r = x * scale;
    let s = nu.sqrt();
    let q = (r / s).powi(2);
    if q < f64::EPSILON {
        (0.5 * r) * r
    } else if q.is_infinite() {
        nu * log_product_ratio(x.abs(), scale, s)
    } else {
        nu * (0.5 * q.ln_1p())
    }
}

/// 1 / (nu B(nu/2, 1/2)), using the beta recurrence at small nu.
fn student_tail_factor(nu: f64) -> f64 {
    1.0 / ((nu + 1.0) * beta(0.5 * nu + 1.0, 0.5))
}

/// Mass of a t interval, given its width even when both endpoints round alike.
fn student_interval(lo: f64, hi: f64, width: f64, nu: f64, norm: f64) -> f64 {
    if width <= 0.0 {
        return 0.0;
    }
    let (a, b) = if lo > -hi { (-hi, -lo) } else { (lo, hi) };
    let p = stdtr(nu, b);
    let d = p - stdtr(nu, a);
    if d >= MIN_TAIL_FRACTION * p {
        return d;
    }
    let s = nu.sqrt();
    let angle = |x: f64| {
        let v = x / s;
        if v.is_infinite() {
            log_product_ratio(2.0, x.abs(), s).copysign(x)
        } else {
            v.asinh()
        }
    };
    // x = sqrt(nu) sinh(t) gives the density sech(t)^nu / B(nu/2,1/2).
    let t = angle(a);
    let dt = if width < SHORT_INTERVAL * a.abs().max(s) {
        // tanh((u-v)/2) = (sinh(u)-sinh(v))/(cosh(u)+cosh(v)).
        2.0 * ((0.5 * width) / a.hypot(s).midpoint(b.hypot(s))).atanh()
    } else {
        angle(b) - t
    };
    let density = |u: f64| {
        // cosh(v) = 1 + 2 sinh(v/2)^2.
        let x = SQRT_2 * (0.5 * dt.mul_add(u, t)).sinh();
        (-2.0 * radial_exponent(x, s, nu)).exp()
    };
    // Split nu between the two factors to preserve subnormal masses.
    (dt * s) * (s * norm) * quad(density, 0.0, 1.0, 0.0, REL_TOL).0
}

/// Scaled half-sum and half-difference for the two principal axes.
fn scaled_axes(h: f64, k: f64) -> (f64, f64, f64) {
    let m = h.abs().max(k.abs()).max(1.0);
    (h.midpoint(k) / m, h.midpoint(-k) / m, m)
}

/// Cumulative distribution function of the standard bivariate Student t distribution.
///
/// # Definition
///
/// $$ F_\nu(h,k;r) = P(X_1 \le h,\ X_2 \le k), \qquad X = Z / \sqrt{V/\nu}, $$
///
/// where $Z$ is a centered normal vector with unit variances and correlation $r$,
/// and $V$ is an independent chi-squared variable with $\nu$ degrees of freedom.
///
/// - The limits may be infinite. The correlation must lie in $[-1,1]$.
/// - Any real $\nu>0$ is supported. At $\nu=+\infty$ this is [`bivariate_normal_cdf`].
/// - NaN inputs and parameters outside the domain return NaN.
///
/// # See also
/// - [`bivariate_normal_cdf`]: standard bivariate normal CDF
/// - [`trivariate_t_cdf`]: standard trivariate Student t CDF
/// - [`stdtr`]: univariate Student t CDF
#[must_use]
pub fn bivariate_t_cdf(h: f64, k: f64, r: f64, nu: f64) -> f64 {
    if !(nu > 0.0 && (-1.0..=1.0).contains(&r)) || h.is_nan() || k.is_nan() {
        return f64::NAN;
    }
    if nu.is_infinite() {
        return bivariate_normal_cdf(h, k, r);
    }
    if r == 1.0 || h.is_infinite() || k.is_infinite() {
        return stdtr(nu, h.min(k));
    }
    let base = student_interval(-h, k, k + h, nu, student_tail_factor(nu));
    let end = (-r).acos();
    // Average the normal correlation derivative over the chi scale.
    // With r = -cos(t), the Jacobian cancels the density's singular factor.
    let (a, b, m) = scaled_axes(h, k);
    let exponent = |t: f64| {
        let (s, c) = (0.5 * t).sin_cos();
        radial_exponent((a / s).hypot(b / c), m, nu)
    };
    // Near the origin the integrand is almost one. Resolve its small deficit separately.
    let integral = if exponent(0.5 * end) < LN_2 {
        end + endpoint_integral(|t| (-exponent(t)).exp_m1(), 0.0, end)
    } else {
        endpoint_integral(|t| (-exponent(t)).exp(), 0.0, end)
    };
    base + integral / TAU
}

/// Probability on the singular plane where the last two conditional residuals are opposite.
fn singular_probability(
    [h, k, l]: [f64; 3],
    [a, sa]: [f64; 2],
    [b, sb]: [f64; 2],
    m: f64,
    nu: f64,
) -> f64 {
    let s = nu.sqrt();
    let sn = (nu + 1.0).sqrt();
    let norm = student_tail_factor(nu);
    let conditional_norm = student_tail_factor(nu + 1.0);
    // Cancel equal residual scales in the plane equation.
    let [wk, wl] = if a.abs() == b.abs() {
        [Dd::ONE; 2]
    } else {
        // sa*sb can be exact even when neither square root is.
        let [va, vb] = [a, b].map(|r| (Dd::ONE - r) * (Dd::ONE + r));
        [(va * vb).sqrt(), va]
    };
    let slope = wk * a + wl * b;
    let mass = |x: f64, scale: f64, width: Option<f64>| {
        let upper = (-a).mul_add(x, k * scale) / sa;
        let lower = b.mul_add(x, -l * scale) / sb;
        let width = width.unwrap_or_else(|| {
            if slope.hi == 0.0 {
                (k.midpoint(l) * scale / sa) * 2.0
            } else {
                upper - lower
            }
        });
        student_interval(lower, upper, width, nu + 1.0, conditional_norm)
    };
    // Compare bounds in the signed radial exponent. A finite crossing can lie beyond MAX.
    let zh = radial_exponent(h, 1.0, nu).copysign(h);
    let (lo, hi) = if slope.hi != 0.0 {
        let q = ((wk * (k / m) + wl * (l / m)) / slope.hi).hi;
        if slope.hi < 0.0 && (q * m - h).abs() <= SHORT_INTERVAL * h.hypot(s) / sn {
            // Cancel the largest terms first to resolve h minus the crossing.
            let mut terms = [slope * h, -(wk * k), -(wl * l)];
            terms.sort_unstable_by(|a, b| b.hi.abs().total_cmp(&a.hi.abs()));
            let span = ((terms[0] + terms[1] + terms[2]) / slope.hi).hi;
            if span <= 0.0 {
                return 0.0;
            }
            // Integrate in fractions of the span if the unscaled terms did not overflow.
            if span.is_finite() {
                let width = (-slope.hi / (sa * wk.hi)) * span;
                return endpoint_integral(
                    |u| {
                        let x = (-span).mul_add(u, h);
                        let radius = x.hypot(s);
                        let scale = sn / radius;
                        let p = mass(x * scale, scale, Some(width * (1.0 - u) * scale));
                        span * (s / radius) * (s * norm) * (-radial_exponent(x, 1.0, nu)).exp() * p
                    },
                    0.0,
                    1.0,
                );
            }
        }
        let z = radial_exponent(q, m, nu).copysign(q);
        if slope.hi > 0.0 {
            (f64::NEG_INFINITY, zh.min(z))
        } else {
            (z, zh)
        }
    } else if k > -l {
        (f64::NEG_INFINITY, zh)
    } else {
        return 0.0;
    };

    // On either half-axis set z = (nu/2) log(1 + x^2/nu) = z0 + t^2.
    // The marginal measure becomes proportional to 2t exp(-z) / sqrt(1-exp(-2z/nu)).
    let piece = |z0: f64, z1: f64, sign: f64| {
        if z0 >= z1 {
            return 0.0;
        }
        // Beyond -log(min subnormal) even the full marginal tail underflows.
        let end = (z1 - z0).min(-DENORM_MIN.ln()).sqrt();
        let integrand = |t: f64| {
            let root = t.hypot(z0.sqrt());
            let y = root / s;
            // Keep the square from underflowing for very large nu.
            let x = if y * y < f64::EPSILON {
                SQRT_2 * (sn / s) * root
            } else {
                sn * (-(-2.0 * y * y).exp_m1()).sqrt()
            };
            let jac = (2.0 * t) * (sn * norm) / x;
            let scale = (-y * y).exp() * (sn / s);
            jac * (-t * t).exp() * mass(sign * x, scale, None)
        };
        // Resolve the change of each conditional limit when |x| passes its scale.
        let split = |v| (radial_exponent(v, 1.0, nu) - z0).max(0.0).sqrt().min(end);
        let (u, v) = (split(k), split(l));
        let points = [0.0, u.min(v), u.max(v), end];
        (-z0).exp()
            * points
                .windows(2)
                .map(|p| endpoint_integral(integrand, p[0], p[1]))
                .sum::<f64>()
    };
    piece((-hi).max(0.0), -lo, -1.0) + piece(lo.max(0.0), hi, 1.0)
}

/// Cumulative distribution function of the standard trivariate Student t distribution.
///
/// # Definition
///
/// $$ F_\nu(h_1,h_2,h_3;R) = P(X_1 \le h_1,\ X_2 \le h_2,\ X_3 \le h_3),
/// \qquad X = Z / \sqrt{V/\nu}, $$
///
/// where $Z$ is a centered normal vector with correlation matrix $R$ and unit
/// variances, and $V$ is an independent chi-squared variable with $\nu$ degrees of freedom.
///
/// - The limits may be infinite. The correlations $r_{12},r_{13},r_{23}$ must
///   form a positive semidefinite correlation matrix.
/// - Any real $\nu>0$ is supported. At $\nu=+\infty$ this is [`trivariate_normal_cdf`].
/// - NaN inputs and parameters outside the domain return NaN.
///
/// # See also
/// - [`trivariate_normal_cdf`]: standard trivariate normal CDF
/// - [`bivariate_t_cdf`]: standard bivariate Student t CDF
/// - [`stdtr`]: univariate Student t CDF
#[must_use]
pub fn trivariate_t_cdf(h1: f64, h2: f64, h3: f64, r12: f64, r13: f64, r23: f64, nu: f64) -> f64 {
    if !(nu > 0.0)
        || [h1, h2, h3].iter().any(|x| x.is_nan())
        || ![r12, r13, r23].iter().all(|x| (-1.0..=1.0).contains(x))
    {
        return f64::NAN;
    }
    // Vary the strongest correlation, leaving the best-conditioned marginal pairs fixed.
    let (h, k, l, a, b, c) = if r12.abs() >= r13.abs().max(r23.abs()) {
        (h3, h1, h2, r13, r23, r12)
    } else if r13.abs() > r23.abs() {
        (h2, h1, h3, r12, r23, r13)
    } else {
        (h1, h2, h3, r12, r13, r23)
    };
    if c.abs() == 1.0 && b != c * a {
        return f64::NAN;
    }
    if nu.is_infinite() {
        // Request the normal CDF's minimum tolerance.
        return trivariate_normal_cdf(h1, h2, h3, r12, r13, r23, 0.0);
    }
    // Use the largest correlation in 1-c^2 to preserve a small determinant.
    let bc = Dd::new(b) - Dd::new(a) * c;
    let det = ((Dd::ONE - c) * (Dd::ONE + c) * (Dd::ONE - a) * (Dd::ONE + a) - bc * bc).hi;
    if det < -DET_TOL {
        return f64::NAN;
    }
    if [h, k, l].contains(&f64::NEG_INFINITY) {
        return 0.0;
    }
    if h.is_infinite() {
        return bivariate_t_cdf(k, l, c, nu);
    }
    if k.is_infinite() {
        return bivariate_t_cdf(h, l, b, nu);
    }
    if l.is_infinite() || c == 1.0 {
        return bivariate_t_cdf(h, k.min(l), a, nu);
    }
    if c == -1.0 && a.abs() == 1.0 {
        let (u, v) = if a > 0.0 { (k, l) } else { (l, k) };
        return bivariate_t_cdf(h.min(u), v, -1.0, nu);
    }
    if c == -1.0 && k > -l {
        let upper = bivariate_t_cdf(h, k, a, nu);
        let mass = upper - bivariate_t_cdf(h, -l, a, nu);
        if mass >= MIN_TAIL_FRACTION * upper {
            return mass;
        }
    }
    let [sa, sb] = [a, b].map(|r| ((1.0 - r) * (1.0 + r)).sqrt());
    let ab = sa * sb;
    let (kp, km, m) = scaled_axes(k, l);
    let base = singular_probability([h, k, l], [a, sa], [b, sb], m, nu);
    // Increase the residual correlation from -1 to (c - a*b)/(sa*sb).
    let end = det.max(0.0).sqrt().atan2(a.mul_add(b, -c));
    let integrand = |t: f64| {
        let (s, co) = (0.5 * t).sin_cos();
        // 1 +/- r as sums of squares, including when a and b nearly coincide.
        let plus = 0.5 * ((a + b).powi(2) + (sa - sb).powi(2)) + 2.0 * ab * s * s;
        let minus = 0.5 * ((a - b).powi(2) + (sa - sb).powi(2)) + 2.0 * ab * co * co;
        let root = (plus * minus).sqrt();
        let jac = (2.0 * ab * s * co) / root;
        let q = (kp / (0.5 * plus).sqrt()).hypot(km / (0.5 * minus).sqrt());
        let w = (-radial_exponent(q, m, nu)).exp();
        let z = h / m - ((a + b) / plus) * kp - ((a - b) / minus) * km;
        let den = (nu.sqrt() / m).hypot(q);
        let t = z * (nu.sqrt() / den) / jac;
        let p = if t.is_infinite() {
            // Beyond MAX the power-law tail can still be representable for nu < 2.
            let tail = (nu * log_product_ratio(jac, den, z.abs())).exp() * student_tail_factor(nu);
            if t < 0.0 { tail } else { 1.0 - tail }
        } else {
            stdtr(nu, t)
        };
        jac * w * p
    };
    (base + endpoint_integral(integrand, 0.0, end) / TAU).clamp(0.0, 1.0)
}
