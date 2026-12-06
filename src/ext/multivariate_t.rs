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

/// Below this df the marginal mass between zero and any finite f64 is less than
/// half an ulp at 1/2: it is bounded by (nu/2) asinh(MAX/sqrt(nu)).
const ORTHANT_DF: f64 = f64::EPSILON / 4096.0;

fn student_cdf(x: f64, nu: f64) -> f64 {
    if nu < ORTHANT_DF && x.is_finite() {
        0.5
    } else {
        stdtr(nu, x)
    }
}

/// Cluster nodes at both ends to resolve thin boundary layers.
/// The eighth power maps the first Kronrod node (about 0.002) below f64 epsilon.
fn endpoint_integral(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    if a == b {
        return 0.0;
    }
    let half = 0.5 * (b - a);
    let integrand = |u: f64| {
        let v = u.powi(7);
        let x = half * u * v;
        (8.0 * half * v) * (f(a + x) + f(b - x))
    };
    quad(integrand, 0.0, 1.0, 0.0, REL_TOL).0
}

/// Minus the log of the bivariate radial survival at radius x * scale.
fn radial_exponent(x: f64, scale: f64, nu: f64) -> f64 {
    let a = x * scale / nu.sqrt();
    let q = a * a;
    if q < f64::EPSILON {
        let r = x * scale;
        (0.5 * r) * r
    } else if q.is_infinite() {
        nu * (x.abs().ln() + scale.ln() - 0.5 * nu.ln())
    } else {
        nu * (0.5 * q.ln_1p())
    }
}

/// asinh(x/sqrt(nu)), including when the ratio overflows.
fn student_angle(x: f64, s: f64) -> f64 {
    let v = x / s;
    if v.is_infinite() {
        (x.abs().ln() - s.ln() + LN_2).copysign(x)
    } else {
        v.asinh()
    }
}

/// 1 / (nu B(nu/2, 1/2)), using the beta recurrence at small nu.
fn student_tail_factor(nu: f64) -> f64 {
    1.0 / ((nu + 1.0) * beta(0.5 * nu + 1.0, 0.5))
}

/// P(lo < T <= hi), using the smaller tail or integrating the density.
fn student_interval(lo: f64, hi: f64, nu: f64) -> f64 {
    student_interval_with_width(lo, hi, hi - lo, nu)
}

// A conditional interval can be narrower than an ulp of either endpoint.
fn student_interval_with_width(lo: f64, hi: f64, width: f64, nu: f64) -> f64 {
    if width <= 0.0 || lo > hi {
        return 0.0;
    }
    let (a, b) = if lo > -hi { (-hi, -lo) } else { (lo, hi) };
    let p = student_cdf(b, nu);
    let d = p - student_cdf(a, nu);
    if d >= p / 2.0 || !a.is_finite() || !b.is_finite() || p == 0.0 {
        return d;
    }
    let s = nu.sqrt();
    let norm = student_tail_factor(nu);
    // x = sqrt(nu) sinh(t) gives the density sech(t)^nu / B(nu/2,1/2).
    let t = student_angle(a, s);
    let dt = if width < 0.5 * a.abs().max(s) {
        // tanh((u-v)/2) = (sinh(u)-sinh(v))/(cosh(u)+cosh(v)).
        2.0 * ((0.5 * width) / a.hypot(s).midpoint(b.hypot(s))).atanh()
    } else {
        student_angle(b, s) - t
    };
    let density = |u: f64| {
        let v = dt.mul_add(u, t).abs();
        let log_cosh = if v < 1.0 {
            0.5 * v.sinh().powi(2).ln_1p()
        } else {
            v - LN_2 + (-2.0 * v).exp().ln_1p()
        };
        (-nu * log_cosh).exp()
    };
    // Split nu between the two factors to preserve subnormal masses.
    (dt * s) * (s * norm) * quad(density, 0.0, 1.0, 0.0, REL_TOL).0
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
#[must_use]
pub fn bivariate_t_cdf(h: f64, k: f64, r: f64, nu: f64) -> f64 {
    if !(nu > 0.0 && (-1.0..=1.0).contains(&r)) || h.is_nan() || k.is_nan() {
        return f64::NAN;
    }
    if nu.is_infinite() {
        return bivariate_normal_cdf(h, k, r);
    }
    if r == 1.0 || h.is_infinite() || k.is_infinite() {
        return student_cdf(h.min(k), nu);
    }
    let base = student_interval(-h, k, nu);
    if r == -1.0 {
        return base;
    }
    let end = (-r).acos();
    if h == 0.0 && k == 0.0 {
        return end / TAU;
    }
    // Average the normal correlation derivative over the chi scale.
    // With r = -cos(t), the Jacobian cancels the density's singular factor.
    let m = h.abs().max(k.abs()).max(1.0);
    let a = h.midpoint(k) / m;
    let b = h.midpoint(-k) / m;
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
    (base + integral / TAU).clamp(0.0, 1.0)
}

/// Probability on a plane where the last two conditional residuals are opposite.
/// Condition on the first coordinate, splitting where the conditional interval opens.
fn singular_probability(h: f64, k: f64, l: f64, a: f64, b: f64, nu: f64) -> f64 {
    let sa = ((1.0 - a) * (1.0 + a)).sqrt();
    let sb = ((1.0 - b) * (1.0 + b)).sqrt();
    let m = k.abs().max(l.abs()).max(1.0);
    let slope = a * sb + b * sa;
    // Compare bounds in the signed radial exponent. A finite crossing can lie beyond MAX.
    let zh = radial_exponent(h, 1.0, nu).copysign(h);
    let (lo, hi) = if slope != 0.0 {
        let q = (k / m).mul_add(sb, (l / m) * sa) / slope;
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
    if lo >= hi {
        return 0.0;
    }

    // On either half-axis set z = (nu/2) log(1 + x^2/nu) = z0 + t^2.
    // The marginal measure becomes proportional to 2t exp(-z) / sqrt(1-exp(-2z/nu)).
    let s = nu.sqrt();
    let sn = (nu + 1.0).sqrt();
    let norm = student_tail_factor(nu);
    let piece = |z0: f64, z1: f64, sign: f64| {
        if z0 >= z1 {
            return 0.0;
        }
        let weight = (-z0).exp();
        if weight == 0.0 {
            return 0.0;
        }
        // Beyond -log(min subnormal) even the full marginal tail underflows.
        let end = (z1 - z0).min(-DENORM_MIN.ln()).sqrt();
        let integrand = |t: f64| {
            let root = t.hypot(z0.sqrt());
            let y = root / s;
            // Keep the square from underflowing for very large nu.
            let (x, jac) = if y * y < f64::EPSILON {
                (SQRT_2 * (sn / s) * root, SQRT_2 * (s * norm) * (t / root))
            } else {
                let v = (-(-2.0 * y * y).exp_m1()).sqrt();
                (sn * v, 2.0 * t * norm / v)
            };
            let scale = (-y * y).exp() * (sn / s);
            let x = sign * x;
            let upper = (-a).mul_add(x, k * scale) / sa;
            let lower = b.mul_add(x, -l * scale) / sb;
            let width = if slope == 0.0 {
                (k.midpoint(l) * scale / sa) * 2.0
            } else {
                upper - lower
            };
            jac * (-t * t).exp() * student_interval_with_width(lower, upper, width, nu + 1.0)
        };
        // Resolve the change of each conditional limit when |x| passes its scale.
        let split = |v| (radial_exponent(v, 1.0, nu) - z0).max(0.0).sqrt().min(end);
        let (u, v) = (split(k), split(l));
        let points = [0.0, u.min(v), u.max(v), end];
        weight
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
#[must_use]
pub fn trivariate_t_cdf(h1: f64, h2: f64, h3: f64, r12: f64, r13: f64, r23: f64, nu: f64) -> f64 {
    if !(nu > 0.0)
        || [h1, h2, h3].iter().any(|x| x.is_nan())
        || ![r12, r13, r23].iter().all(|x| (-1.0..=1.0).contains(x))
    {
        return f64::NAN;
    }
    if nu.is_infinite() {
        // The normal CDF floors its requested absolute tolerance at 1e-14.
        return trivariate_normal_cdf(h1, h2, h3, r12, r13, r23, 1e-14);
    }
    // Vary the strongest correlation, leaving the best-conditioned marginal pairs fixed.
    let (h, k, l, a, b, c) = if r12.abs() >= r13.abs().max(r23.abs()) {
        (h3, h1, h2, r13, r23, r12)
    } else if r13.abs() > r23.abs() {
        (h2, h1, h3, r12, r23, r13)
    } else {
        (h1, h2, h3, r12, r13, r23)
    };
    let sa = ((1.0 - a) * (1.0 + a)).sqrt();
    let sb = ((1.0 - b) * (1.0 + b)).sqrt();
    let ab = sa * sb;
    let d = (-a).mul_add(b, c);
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
            return if a > 0.0 {
                student_interval(-l, h.min(k), nu)
            } else {
                student_interval((-h).max(-l), k, nu)
            };
        }
        return singular_probability(h, k, l, a, -a, nu);
    }
    let base = singular_probability(h, k, l, a, b, nu);
    // Hold a and b fixed and increase the residual correlation from -1 to d/ab.
    let end = det.max(0.0).sqrt().atan2(-d);
    let m = k.abs().max(l.abs()).max(1.0);
    let kp = k.midpoint(l) / m;
    let km = k.midpoint(-l) / m;
    let integrand = |t: f64| {
        let (s, co) = (0.5 * t).sin_cos();
        // 1 +/- r as sums of squares, including when a and b nearly coincide.
        let plus = 0.5 * ((a + b).powi(2) + (sa - sb).powi(2)) + 2.0 * ab * s * s;
        let minus = 0.5 * ((a - b).powi(2) + (sa - sb).powi(2)) + 2.0 * ab * co * co;
        let root = (plus * minus).sqrt();
        let jac = (2.0 * ab * s * co) / root;
        let q = (kp / (0.5 * plus).sqrt()).hypot(km / (0.5 * minus).sqrt());
        let w = (-radial_exponent(q, m, nu)).exp();
        if w == 0.0 {
            return 0.0;
        }
        let z = h / m - ((a + b) / plus) * kp - ((a - b) / minus) * km;
        let scale = nu.sqrt() / (nu.sqrt() / m).hypot(q);
        let t = (z * scale) / jac;
        let p = if t.is_infinite() && nu < 2.0 {
            // A finite conditional limit beyond MAX can still have a sizeable t tail.
            let log_ratio = jac.ln() + (nu.sqrt() / m).hypot(q).ln() - z.abs().ln();
            let tail = (nu * log_ratio).exp() * student_tail_factor(nu);
            if t < 0.0 { tail } else { 1.0 - tail }
        } else {
            student_cdf(t, nu)
        };
        jac * w * p
    };
    (base + endpoint_integral(integrand, 0.0, end) / TAU).clamp(0.0, 1.0)
}
