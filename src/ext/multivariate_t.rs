//! Positive correlation integrals for Student t probabilities, using the Plackett derivative
//! averaged over the chi scale (Genz, <https://doi.org/10.1023/B:STCO.0000035304.20635.31>).

use std::f64::consts::{LN_2, SQRT_2, TAU};

use crate::consts::{DENORM_MIN, SQRT_EPSILON};
use crate::ext::quadpack::{REL_ROUNDOFF_FLOOR, quad};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::{beta, bivariate_normal_cdf, stdtr, trivariate_normal_cdf};

/// Twice the roundoff floor of the Gauss-Kronrod rule.
const REL_TOL: f64 = 2.0 * REL_ROUNDOFF_FLOOR;

/// The determinant tolerance of the trivariate normal CDF at a singular matrix.
const DET_TOL: f64 = 8.0 * f64::EPSILON;

/// The eighth power maps the first Kronrod node (about 0.002) below f64 epsilon.
const ENDPOINT_POWER: i32 = 8;

/// Below half the endpoint scale, use the hyperbolic half-angle for an interval's width.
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
    // x = √ν sinh(t) gives the density sech(t)^ν / B(ν/2,1/2).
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

/// Cumulative distribution function of the standard bivariate Student t distribution
///
/// # Definition
///
/// $$ P(X_1 \le h,\ X_2 \le k), \qquad X = Z / \sqrt{V/\nu} $$
///
/// where $Z$ is a standard bivariate normal vector with correlation $r$, and $V \sim \chi^2_\nu$
/// is independent.
///
/// - Returns `NaN` if $|r| > 1$ or $\nu \le 0$.
/// - At $\nu = \infty$, it equals [`bivariate_normal_cdf`].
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
    let end = (-r).acos();
    // Average the normal correlation derivative over the chi scale.
    // With r = -cos(t), the Jacobian cancels the density's singular factor.
    let (a, b, m) = scaled_axes(h, k);
    let norm = student_tail_factor(nu);
    let interval = |lo, hi| student_interval(lo, hi, hi - lo, nu, norm);
    // For h ≈ -k the integrand has a boundary layer that is too thin for the quadrature. There, use
    // the value at a = 0 and its first derivative, half the marginal density. The next term is
    // quadratic in a min(ν + 1, m²), which bounds the change of that density.
    let (base, a) = if a.abs() * (nu + 1.0).min(m * m) < SQRT_EPSILON * end * b.abs() {
        (0.5 * (interval(-h, k) - interval(k, -h)), 0.0)
    } else {
        (interval(-h, k), a)
    };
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

/// Probability of the strip `lo < X < hi` between the lines `[k, a]` and `[l, b]`, which cross at
/// one of its ends, as a difference of bivariate CDFs. `None` if they cancel too much relative to
/// the result, to which the caller adds `rest >= 0`.
fn strip_probability(
    [lo, hi]: [f64; 2],
    [[k, a], [l, b]]: [[f64; 2]; 2],
    nu: f64,
    rest: f64,
    min_fraction: f64,
) -> Option<f64> {
    if lo >= hi {
        return Some(0.0);
    }
    // Reflect to the smaller tails, by the conditional limits at the most likely `X`.
    let mode = 0.0_f64.clamp(lo, hi);
    let [[y, ry], [z, rz]] = if k - a * mode <= l - b * mode {
        [[k, a], [l, b]]
    } else {
        [[l, b], [k, a]]
    };
    let half_planes = |x| (bivariate_t_cdf(x, y, ry, nu), bivariate_t_cdf(x, -z, -rz, nu));
    let (upper, lower) = half_planes(hi);
    // The result is at most `upper`.
    if upper <= min_fraction * (upper + lower) {
        return None;
    }
    let (upper_lo, lower_lo) = half_planes(lo);
    let p = (upper - lower) - (upper_lo - lower_lo);
    let total = (upper + lower) + (upper_lo + lower_lo);
    // `min_fraction` limits the cancellation in `p`, and MIN_TAIL_FRACTION that in the result.
    (p > min_fraction * total || p + rest > MIN_TAIL_FRACTION * total).then_some(p)
}

/// Probability on the singular plane where the last two conditional residuals are opposite, for a
/// caller that adds `rest` to it.
fn singular_probability(
    [h, k, l]: [f64; 3],
    [a, sa]: [f64; 2],
    [b, sb]: [f64; 2],
    m: f64,
    nu: f64,
    rest: f64,
    min_fraction: f64,
) -> f64 {
    let slope = a * sb + b * sa;
    // Compare bounds in the signed radial exponent. A finite crossing can lie beyond MAX.
    let zh = radial_exponent(h, 1.0, nu).copysign(h);
    let (lo, hi) = if slope != 0.0 {
        let q = (k / m).mul_add(sb, (l / m) * sa) / slope;
        let x = q * m;
        let strip = if slope > 0.0 {
            [f64::NEG_INFINITY, h.min(x)]
        } else {
            [x, h]
        };
        if x.is_finite()
            && let Some(p) = strip_probability(strip, [[k, a], [l, b]], nu, rest, min_fraction)
        {
            return p;
        }
        let z = radial_exponent(q, m, nu).copysign(q);
        if slope > 0.0 {
            (f64::NEG_INFINITY, zh.min(z))
        } else {
            (z, zh)
        }
    } else if k > -l {
        (f64::NEG_INFINITY, zh)
    } else {
        return 0.0;
    };

    // On either half-axis set z = (ν/2) log(1 + x^2/ν) = z0 + t^2.
    // The marginal measure becomes proportional to 2t exp(-z) / √(1-exp(-2z/ν)).
    let s = nu.sqrt();
    let sn = (nu + 1.0).sqrt();
    let norm = student_tail_factor(nu);
    let conditional_norm = student_tail_factor(nu + 1.0);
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
            let x = sign * x;
            let upper = (-a).mul_add(x, k * scale) / sa;
            let lower = b.mul_add(x, -l * scale) / sb;
            let width = if slope == 0.0 {
                (k.midpoint(l) * scale / sa) * 2.0
            } else {
                upper - lower
            };
            jac * (-t * t).exp() * student_interval(lower, upper, width, nu + 1.0, conditional_norm)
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

/// Cumulative distribution function of the standard trivariate Student t distribution
///
/// # Definition
///
/// $$ P(X_1 \le h_1,\ X_2 \le h_2,\ X_3 \le h_3), \qquad X = Z / \sqrt{V/\nu} $$
///
/// where $Z$ is a standard trivariate normal vector with correlations $r_{12}, r_{13}, r_{23}$,
/// and $V \sim \chi^2_\nu$ is independent.
///
/// - Returns `NaN` if the correlation matrix is not positive semidefinite or $\nu \le 0$.
/// - At $\nu = \infty$, it equals [`trivariate_normal_cdf`].
///
/// # See also
/// - [`trivariate_normal_cdf`]: standard trivariate normal CDF
/// - [`bivariate_t_cdf`]: standard bivariate Student t CDF
/// - [`stdtr`]: univariate Student t CDF
#[must_use]
pub fn trivariate_t_cdf(h1: f64, h2: f64, h3: f64, r12: f64, r13: f64, r23: f64, nu: f64) -> f64 {
    trivariate_t_cdf_impl([h1, h2, h3], [r12, r13, r23], nu, MIN_TAIL_FRACTION)
}

pub(super) fn trivariate_t_cdf_impl(
    [h1, h2, h3]: [f64; 3],
    [r12, r13, r23]: [f64; 3],
    nu: f64,
    min_fraction: f64,
) -> f64 {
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
    if c == -1.0 {
        if k <= -l {
            return 0.0;
        }
        if a.abs() == 1.0 {
            let (u, v) = if a > 0.0 { (k, l) } else { (l, k) };
            return bivariate_t_cdf(h.min(u), v, -1.0, nu);
        }
        // Try both orientations for a well-conditioned CDF difference.
        for (u, v, r) in [(k, l, a), (l, k, b)] {
            let upper = bivariate_t_cdf(h, u, r, nu);
            let mass = upper - bivariate_t_cdf(h, -v, r, nu);
            if mass > 0.0 && mass >= MIN_TAIL_FRACTION * upper {
                return mass;
            }
        }
    }
    let [sa, sb] = [a, b].map(|r| ((1.0 - r) * (1.0 + r)).sqrt());
    let ab = sa * sb;
    let (kp, km, m) = scaled_axes(k, l);
    // Increase the residual correlation from -1 to (c - a*b)/(sa*sb).
    let end = det.max(0.0).sqrt().atan2(a.mul_add(b, -c));
    let (a_plus_b, a_minus_b) = (a + b, a - b);
    let scale_gap_sq = (sa - sb).powi(2);
    let [plus0, minus0] = [a_plus_b, a_minus_b].map(|x| 0.5 * (x.powi(2) + scale_gap_sq));
    let s_nu = nu.sqrt();
    let h_scaled = h / m;
    let integrand = |t: f64| {
        let (s, co) = (0.5 * t).sin_cos();
        // 1 +/- r as sums of squares, including when a and b nearly coincide.
        let plus = plus0 + 2.0 * ab * s * s;
        let minus = minus0 + 2.0 * ab * co * co;
        let root = (plus * minus).sqrt();
        let jac = (2.0 * ab * s * co) / root;
        let q = (kp / (0.5 * plus).sqrt()).hypot(km / (0.5 * minus).sqrt());
        let w = (-radial_exponent(q, m, nu)).exp();
        let z = h_scaled - (a_plus_b / plus) * kp - (a_minus_b / minus) * km;
        let den = (s_nu / m).hypot(q);
        let t = z * (s_nu / den) / jac;
        let p = if t.is_infinite() {
            // Beyond MAX the power-law tail can still be representable for nu < 2.
            let tail = (nu * log_product_ratio(jac, den, z.abs())).exp() * student_tail_factor(nu);
            if t < 0.0 { tail } else { 1.0 - tail }
        } else {
            stdtr(nu, t)
        };
        jac * w * p
    };
    let rest = endpoint_integral(integrand, 0.0, end) / TAU;
    let base = singular_probability([h, k, l], [a, sa], [b, sb], m, nu, rest, min_fraction);
    (base + rest).clamp(0.0, 1.0)
}
