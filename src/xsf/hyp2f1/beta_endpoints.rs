use super::Estimate;
use super::power::{ScaledC64, ldexp_sat, one_minus_z_pow};
use crate::ext::{Scaled, fold_exp, mul_gamma_ratio};
use crate::utils::pow2;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;

const U: f64 = f64::EPSILON / 2.0;
const TOL: f64 = 1e-13;
const MAX_TERMS: i32 = 48;

pub(super) enum Endpoint {
    Accepted(C64),
    Bounded(Estimate),
}

#[inline]
pub(super) fn evaluate(
    a: f64,
    b: f64,
    c: f64,
    z: C64,
    radius: f64,
    mut check: impl FnMut() -> bool,
) -> Option<Endpoint> {
    // Skip short Maclaurin sums and angles too small to certify both components.
    // For Re z < 1, p|Im z|/(1-Re z) bounds the phases in the beta integral.
    let p = -a.min(b);
    let imag = z.im.abs();
    if p >= 12.0
        && radius <= pow2(200)
        && imag >= pow2(-100)
        && p * radius >= 6.0
        && p * imag > 0.005 * (1.0 - z.re)
    {
        contour(a.max(b), p, c, z, &mut check)
    } else {
        None
    }
}

// Keep a bounded estimate only for the Lopez-Temme and 1 - z branches below.
#[cold]
#[inline(never)]
pub(super) fn retry(a: f64, b: f64, c: f64, z: C64, radius: f64, value: C64) -> C64 {
    if a.max(b) > 0.0 {
        match evaluate(a, b, c, z, radius, || true) {
            Some(Endpoint::Accepted(endpoint)) => return endpoint,
            Some(Endpoint::Bounded(estimate)) => return estimate.keep_if_close(value),
            None => {},
        }
    }
    value
}

// Unlike in xsf, deform the Euler beta integral from [0, 1] through t = 1/z.
// For Im z > 0 the contour stays below the t cuts and the power 1-zt stays in
// the sector from 1 to 1-z. The arc at its zero vanishes for positive p.
// With q = 1/z and d = c-a, the first contribution is q^a B(a,p+1)/B(a,d)
// times the beta(a,p+1) mean of (1-q*u)^(d-1). Reflecting t about 1/2 gives the
// second contribution with a,d swapped and q replaced by 1-q, times (1-z)^p.
// These are the two terms of DLMF 15.10.33, so by meromorphic continuation they
// hold for all a and c.
#[cold]
#[inline(never)]
fn contour(a: f64, p: f64, c: f64, z: C64, check: &mut dyn FnMut() -> bool) -> Option<Endpoint> {
    if !c.is_finite() {
        return None;
    }
    // The first shape can reject the strict contour before either series is formed.
    if endpoint_roundoff(a).is_none() && !check() {
        return None;
    }
    let a = Dd::new(a);
    let c = Dd::new(c);
    let d = c - a;
    // The dispatch bounds |z| between 2^-100 and 2^200, so its squared norm
    // needs no rescaling. Form (z-1)/z before rounding, especially near z=1.
    let x = Dd::new(z.re);
    let y = Dd::new(z.im);
    let yy = y * y;
    let inverse_norm = Dd::ONE / (x * x + yy);
    let imag = (y * inverse_norm).hi;
    let q = c64((x * inverse_norm).hi, -imag);
    let r = c64((((x - 1.0) * x + yy) * inverse_norm).hi, imag);
    let p1 = Dd::new(p) + 1.0;
    let left = (a, d, q);
    let right = (d, a, r);
    let (left_mean, left_accept) = endpoint_mean(left, p1, check)?;
    let (right_mean, right_accept) = endpoint_mean(right, p1, check)?;
    let accept = left_accept && right_accept;
    let numerator = mul_gamma_ratio([c, p1], [], || Scaled::new(1.0, 0, 0.0))?;
    let shared = (p1, numerator);
    let left = scale_endpoint(left, left_mean, shared, ScaledC64::ONE)?;
    let right = scale_endpoint(right, right_mean, shared, one_minus_z_pow(z, p))?;
    let value = left.value + right.value;
    let error = left.error + right.error + 4.0 * U * (left.value.norm() + right.value.norm());
    let magnitude = value.norm();
    // The modulus estimate alone does not protect a tiny real or imaginary part.
    let component = value.re.abs().min(value.im.abs());
    if !magnitude.is_finite() {
        None
    } else if accept && error <= TOL * magnitude && error <= 1e-12 * component {
        Some(Endpoint::Accepted(value))
    } else if error <= f64::EPSILON.sqrt() * component && check() {
        // Unlike in xsf, keep a bounded endpoint sum to check the continuation near the unit circle.
        Some(Endpoint::Bounded(Estimate { value, error }))
    } else {
        None
    }
}

fn shape_roundoff(shape: f64) -> f64 {
    (128.0 + 20.0 * shape.abs()) * U
}

pub(super) fn endpoint_roundoff(shape: f64) -> Option<f64> {
    let roundoff = shape_roundoff(shape);
    (roundoff < TOL).then_some(roundoff)
}

fn endpoint_mean(
    (a, d, q): (Dd, Dd, C64),
    p1: Dd,
    check: &mut dyn FnMut() -> bool,
) -> Option<(Estimate, bool)> {
    // Taylor expand (1-q*u)^(d-1) against the beta(a,p+1) weight, termwise the
    // series F(1-d,a;a+p+1;q). Argument error can be amplified by the shape in q^a.
    let roundoff = shape_roundoff(a.hi);
    let exceeds_tol = roundoff >= TOL;
    if exceeds_tol && (roundoff >= f64::EPSILON.sqrt() || !check()) {
        return None;
    }
    let radius = q.norm();
    let min_distance = q.im.abs() / radius * (1.0 - 64.0 * U);
    let beta_sum = p1 + a;
    let alpha = Dd::ONE - d;
    let shapes = [(a, alpha), (alpha, a)];
    // Bound the remainder from the term n. It is the term times a mean of
    // (1-q*u)^(-other-n) over u in [0, 1], with a positive weight if shape+n and
    // beta_sum-shape are positive, taking either upper parameter as the shape. So
    // it is at most the term's magnitude times min|1-q*u|^(-other-n). The distance
    // from 1 to the full line through 0 and q is a lower bound. For |q| < 1 and
    // positive parameters, both factors of the term ratio tend monotonically to 1.
    let tail = |n: f64, abs_term: f64| {
        let beta_bounds = shapes.into_iter().filter_map(|(shape, other)| {
            let power = -(other + n).hi;
            ((shape + n).hi > 0.0 && (beta_sum - shape).hi > 0.0 && power <= 0.0)
                .then(|| min_distance.powf(power))
        });
        let [alpha_n, a_n, gamma_n] = [alpha, a, beta_sum].map(|x| (x + n).hi);
        // Pad rho for its roundings before testing rho < 1 and forming 1 - rho.
        let rho =
            radius * (alpha_n / gamma_n).max(1.0) * (a_n / (n + 1.0)).max(1.0) * (1.0 + 16.0 * U);
        let positive = alpha_n > 0.0 && a_n > 0.0 && gamma_n > 0.0;
        let ratio_bound = (positive && rho < 1.0).then(|| 1.0 / (1.0 - rho));
        let bound = beta_bounds.chain(ratio_bound).fold(f64::INFINITY, f64::min);
        abs_term * bound * (1.0 + 4096.0 * U)
    };
    let mut term = C64::ONE;
    let (mut sum, mut abs_term, mut roundoff_sum) = (term, 1.0, roundoff);
    for k in 0..MAX_TERMS {
        let last = k == MAX_TERMS - 1;
        let k = f64::from(k);
        let n = k + 1.0;
        let exponent = (d - n).hi;
        let ratio = -exponent * (a + k).hi / (n * (beta_sum + k).hi);
        term = term * q * ratio;
        abs_term *= ratio.abs() * radius;
        if abs_term == 0.0 {
            // Only a zero factor terminates the series, not an underflow.
            let terminated = exponent == 0.0 || (a + k).hi == 0.0;
            return terminated.then_some((
                Estimate {
                    value: sum,
                    error: roundoff_sum,
                },
                !exceeds_tol,
            ));
        }
        // At the work limit the full tail bound can still resolve a discrepancy.
        let small = abs_term <= 2.0 * U * sum.l1_norm();
        if last || small {
            let small_tail = small.then(|| tail(n, abs_term));
            let converged = small_tail.is_some_and(|tail| tail <= 2.0 * U * sum.norm());
            if converged || (last && check()) {
                // Bound the input and multiplication roundings of each term, all
                // additions, and the rounding of the complex prefactors.
                return Some((
                    Estimate {
                        value: sum,
                        error: roundoff_sum + small_tail.unwrap_or_else(|| tail(n, abs_term)),
                    },
                    converged && !exceeds_tol,
                ));
            }
        }
        sum += term;
        roundoff_sum += (roundoff + 40.0 * U * n) * abs_term;
    }
    None
}

fn scale_endpoint(
    (shape, other_shape, q): (Dd, Dd, C64),
    mean: Estimate,
    (p1, numerator): (Dd, Scaled),
    power: ScaledC64,
) -> Option<Estimate> {
    let beta = fold_exp(mul_gamma_ratio([], [other_shape, p1 + shape], || Some(numerator))?);
    let scale = q.powf(shape.hi) * q.powf(shape.lo) * power.mantissa * beta.m;
    let scale_abs = scale.norm();
    if !scale_abs.is_normal() {
        return None;
    }
    let mantissa = scale * mean.value;
    let error = scale_abs * (mean.error + beta.err * mean.value.norm());
    if !(mantissa.is_finite() && error.is_finite()) {
        return None;
    }
    let exponent = power.exponent + f64::from(beta.e);
    Some(Estimate {
        value: ScaledC64 { mantissa, exponent }.to_c64(),
        error: ldexp_sat(error, exponent).max(f64::MIN_POSITIVE),
    })
}
