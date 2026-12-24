//! Endpoint expansions of the beta integral.

use super::power::{ScaledC64, one_minus_z_pow};
use super::{C64, Estimate, UNIT_ROUNDOFF, c64};
use crate::consts::SQRT_EPSILON;
use crate::ext::{Scaled, fold_exp, mul_gamma_ratio};
use crate::utils::pow2;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::hyp2f1::HYP2F1_ETHRESH;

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
    match evaluate(a, b, c, z, radius, || true) {
        Some(Endpoint::Accepted(endpoint)) => endpoint,
        Some(Endpoint::Bounded(estimate)) => estimate.keep_if_close(value),
        None => value,
    }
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
    if !shape_within_tolerance(a) && !check() {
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
    let (left_mean, left_converged) = endpoint_mean(left, p1, check)?;
    let (right_mean, right_converged) = endpoint_mean(right, p1, check)?;
    let converged = left_converged && right_converged;
    let accept = converged && shape_within_tolerance(a.hi) && shape_within_tolerance(d.hi);
    let numerator = super::gamma_ratio::scaled_gamma_ratio([c, p1], [])?;
    let shared = (p1, numerator);
    let left = scale_endpoint(left, left_mean, shared, ScaledC64::ONE)?;
    let right = scale_endpoint(right, right_mean, shared, one_minus_z_pow(z, p))?;
    let value = left.value + right.value;
    let error =
        left.error + right.error + 4.0 * UNIT_ROUNDOFF * (left.value.norm() + right.value.norm());
    let magnitude = value.norm();
    // The modulus estimate alone does not protect a tiny real or imaginary part.
    let component = value.min_component_abs();
    if !magnitude.is_finite() {
        None
    } else if accept && error <= TOL * magnitude && error <= 1e-12 * component {
        Some(Endpoint::Accepted(value))
    } else if (converged && error <= HYP2F1_ETHRESH * magnitude)
        || (error <= SQRT_EPSILON * component && check())
    {
        // Keep a converged bound, or one that resolves both components, to check the result.
        Some(Endpoint::Bounded(Estimate { value, error }))
    } else {
        None
    }
}

fn shape_roundoff(shape: f64) -> f64 {
    (128.0 + 20.0 * shape.abs()) * UNIT_ROUNDOFF
}

pub(super) fn shape_within_tolerance(shape: f64) -> bool {
    shape_roundoff(shape) < TOL
}

fn endpoint_mean(
    (a, d, q): (Dd, Dd, C64),
    p1: Dd,
    check: &mut dyn FnMut() -> bool,
) -> Option<(Estimate, bool)> {
    // The beta mean is F(1-d, a; a+p+1; q). The power q^a amplifies argument error.
    let roundoff = shape_roundoff(a.hi);
    if roundoff >= HYP2F1_ETHRESH && (roundoff >= SQRT_EPSILON || !check()) {
        return None;
    }
    let estimate = |value, error, converged| (Estimate { value, error }, converged);
    // The tail bounds need n > d - 1, so count the work limit from there if d passes its gate.
    let tail_start = if shape_roundoff(d.hi) < HYP2F1_ETHRESH {
        d.hi.ceil().max(0.0) as i32
    } else {
        0
    };
    let max_terms = tail_start + MAX_TERMS;
    let radius = q.norm();
    let min_distance = q.im.abs() / radius * (1.0 - 64.0 * UNIT_ROUNDOFF);
    let beta_sum = p1 + a;
    let alpha = Dd::ONE - d;
    let shapes = [(a, alpha), (alpha, a)];
    // The tail from term n is that term times a beta mean of (1-q*u)^(-other-n).
    // For positive beta shapes, use the distance from 1 to the line through 0 and q.
    let tail = |n: f64, abs_term: f64| {
        let beta_bounds = shapes.into_iter().filter_map(|(shape, other)| {
            let power = -(other + n).hi;
            ((shape + n).hi > 0.0 && (beta_sum - shape).hi > 0.0 && power <= 0.0)
                .then(|| min_distance.powf(power))
        });
        let [alpha_n, a_n, gamma_n] = [alpha, a, beta_sum].map(|x| (x + n).hi);
        // For positive shifted parameters, both ratio factors tend monotonically to 1.
        // Pad ρ upward for roundoff before testing ρ < 1 and dividing by 1 - ρ.
        let rho = radius
            * (alpha_n / gamma_n).max(1.0)
            * (a_n / (n + 1.0)).max(1.0)
            * (1.0 + 16.0 * UNIT_ROUNDOFF);
        let positive = alpha_n > 0.0 && a_n > 0.0 && gamma_n > 0.0;
        let ratio_bound = (positive && rho < 1.0).then_some(1.0 / (1.0 - rho));
        let bound = beta_bounds.chain(ratio_bound).fold(f64::INFINITY, f64::min);
        abs_term * bound * (1.0 + 4096.0 * UNIT_ROUNDOFF)
    };
    let mut term = C64::ONE;
    let (mut sum, mut abs_term, mut roundoff_sum) = (term, 1.0, roundoff);
    for n in 1..=max_terms {
        let last = n == max_terms;
        let n = f64::from(n);
        let k = n - 1.0;
        let exponent = (d - n).hi;
        let a_k = (a + k).hi;
        let ratio = -exponent * a_k / (n * (beta_sum + k).hi);
        term = term * q * ratio;
        abs_term *= ratio.abs() * radius;
        if abs_term == 0.0 {
            return (exponent == 0.0 || a_k == 0.0).then(|| estimate(sum, roundoff_sum, true));
        }
        // At the work limit the full tail bound can still resolve a discrepancy.
        let small = abs_term <= f64::EPSILON * sum.l1_norm();
        if last || small {
            let small_tail = small.then(|| tail(n, abs_term));
            let converged = small_tail.is_some_and(|tail| tail <= f64::EPSILON * sum.norm());
            if converged || (last && check()) {
                let error = roundoff_sum + small_tail.unwrap_or_else(|| tail(n, abs_term));
                return Some(estimate(sum, error, converged));
            }
        }
        sum += term;
        roundoff_sum += (roundoff + 40.0 * UNIT_ROUNDOFF * n) * abs_term;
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
    let value = scale * mean.value;
    let error = scale_abs * (mean.error + beta.err * mean.value.norm());
    if !(value.is_finite() && error.is_finite()) {
        return None;
    }
    let mut estimate = Estimate { value, error }.ldexp(power.exponent + f64::from(beta.e));
    estimate.error = estimate.error.max(f64::MIN_POSITIVE);
    Some(estimate)
}
