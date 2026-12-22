//! Centered beta-moment series and retries near a lower-parameter pole.

use super::power::pfaff_power;
use super::series::geometric_tail;
use super::{C64, CERT_FLOOR, Estimate, HYP2F1_MAXITER, OUTWARD, UNIT_ROUNDOFF, mod_upper};
use crate::consts::SQRT_EPSILON;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, two_sum};
use crate::xsf::cephes::lgam;

// Leave room to cross the lower pole.
const CENTERED_MAXITER: u64 = 2 * HYP2F1_MAXITER;

fn centered_tail_ratio(r: f64, slope: f64, excess: f64, spread: f64, k: f64, d: f64) -> f64 {
    (r * (slope.abs() + excess / d) + r * r * spread * (k / d)) * OUTWARD
}

/// For beta moments about s, integration by parts gives
/// (c+k) mu_(k+1) = (b-c*s+k*(1-2*s)) mu_k + k*s*(1-s) mu_(k-1).
// Unlike in xsf, sum weighted beta moments with a roundoff and tail estimate.
pub(super) fn centered_series(
    [a, b, c]: [f64; 3],
    z: C64,
    s: f64,
    gauss_min_sum: Option<f64>,
) -> Option<Estimate> {
    let (pz, spread) = (z * s, s * (1.0 - s));
    let w = z / (1.0 - pz);
    let r = w.norm() * OUTWARD;
    if !(r * s.max(1.0 - s) < 1.0 && -c < (CENTERED_MAXITER - 1) as f64) {
        return None;
    }
    let (offset, slope) = (Dd::new(b) - Dd::new(c) * s, 1.0 - Dd::new(s) * 2.0);
    let excess = (offset - slope * c).hi.abs();
    let [mut prev, mut term, mut sum] = [C64::ZERO, C64::ONE, C64::ZERO].map(Estimate::from);
    let mut prev_ratio = C64::ZERO;
    // Unlike in xsf, bound Gauss addition errors on the scale of the imaginary sum.
    let mut im_error = 0.0;
    // Estimate 64u for the w factors, coefficients, complex products and adds.
    let roundoff = 64.0 * UNIT_ROUNDOFF;
    for k in 0..CENTERED_MAXITER {
        let k = k as f64;
        let d = c + k;
        let (mass, prev_mass) = (term.value.norm(), prev.value.norm());
        sum = sum + term;
        let sum_mass = sum.value.norm();
        sum.error = (sum.error + f64::EPSILON * sum_mass) * OUTWARD;
        if gauss_min_sum.is_some() {
            im_error = (im_error + term.error + f64::EPSILON * sum.value.im.abs()) * OUTWARD;
        }
        if !sum.error.is_finite() {
            break;
        }
        // Past the pole, the binomial factors are at most one.
        if d > 0.0 {
            let rho = centered_tail_ratio(r, slope.hi, excess, spread, k, d);
            // Summing the recurrence gives T ≤ ρ*(|t_k| + |t_(k-1)| + T) with term errors.
            let tail = geometric_tail(mass + term.error + prev_mass + prev.error, rho);
            if tail <= f64::EPSILON * sum_mass {
                if gauss_min_sum.is_some()
                    && !z.is_real()
                    && (sum.error + tail >= sum.value.re.abs()
                        || im_error + tail >= sum.value.im.abs())
                {
                    return None;
                }
                let power = pfaff_power(a, pz);
                let (scale, value) = (power.norm(), power * sum.value);
                // Estimate 8u for log, exp, sin_cos and products, scaled by log and phase sizes.
                let rounding =
                    8.0 * UNIT_ROUNDOFF * (1.0 + a.abs() * (1.0 + (1.0 - pz).ln().norm()));
                return (scale.is_normal() && value.linf_norm().is_normal()).then_some(Estimate {
                    value,
                    error: (sum.error + tail) * scale + rounding * value.norm(),
                });
            }
            // Unlike in xsf, reject Gauss tails that cannot meet the series budget.
            if k >= -b
                && gauss_min_sum.is_some_and(|min| {
                    min > sum_mass + sum.error + geometric_tail(mass + term.error, r)
                })
            {
                break;
            }
        }
        let ratio = w * ((a + k) / (k + 1.0));
        let p = ratio * ((offset + slope * k).hi / d);
        let q = (ratio * prev_ratio) * (spread * (k / d));
        let (x, y) = (p * term.value, q * prev.value);
        let error = (1.0 + roundoff) * (p.norm() * term.error + q.norm() * prev.error)
            + roundoff * (x.norm() + y.norm())
            + f64::MIN_POSITIVE * mass.max(prev_mass).max(1.0);
        let next = Estimate {
            value: x + y,
            error,
        };
        (prev, term, prev_ratio) = (term, next, ratio);
    }
    None
}

#[cold]
pub(super) fn retry_centered([a, b, c]: [f64; 3], z: C64, value: C64, lost: &mut bool) -> C64 {
    let (lo, hi) = (a.min(b), a.max(b));
    // Unlike in xsf, retry for negative upper parameters whose means a/c, b/c lie in (0, 1).
    // Then k > -c puts both upper parameters past their zeros for the tail bound.
    if !(c < lo && hi < 0.0) {
        return value;
    }
    let orders = [(lo, hi), (hi, lo)];
    let order_count = if lo == hi { 1 } else { 2 };
    [[0.5; 2], [hi / c, lo / c], [1.0; 2]]
        .into_iter()
        .find_map(|centers| {
            orders
                .into_iter()
                .take(order_count)
                .zip(centers)
                .filter_map(|((a, b), s)| centered_series([a, b, c], z, s, None))
                .filter(Estimate::accurate)
                .min_by(|x, y| x.error.total_cmp(&y.error))
        })
        .map_or(value, |check| {
            *lost = false;
            check.keep_if_close(value)
        })
}

// The pole step divides the subtraction residual by |c + m|, and later terms can amplify it.
pub(super) fn tiny_pole_rounding(upper: f64, c: f64, m: f64) -> bool {
    upper.abs() <= SQRT_EPSILON && two_sum(c, -upper).1.abs() > f64::EPSILON * (c + m).abs()
}

// Unlike in xsf, bound the sum needed to certify the Gauss tail within the series budget.
fn gauss_pole_min_sum(a: f64, b: f64, c: f64, z: C64) -> Option<f64> {
    if !(0.0 < a && a <= 1.0 && b < c && c < 0.0) {
        return None;
    }
    let r = z.norm();
    let k = (CENTERED_MAXITER - 1) as f64;
    let d = c + k;
    let rho = centered_tail_ratio(r * OUTWARD, 1.0, c - b, 0.0, k, d);
    if !(d > 0.0 && rho < 1.0) {
        return None;
    }

    // |t_j| <= w_j = r^j |(b)_j/(c)_j|. The weight ratios increase before -c,
    // cross one at (-c-r*b)/(1+r) after the pole, and stay below r past -b.
    let peak = (-(c + r * b) / (1.0 + r)).ceil().min(k);
    let log_r = r.ln();
    let log_weight = |j| j * log_r + lgam(b + j) - lgam(c + j);
    let log_unit = log_weight(0.0);
    let log_peak = log_unit.max(log_weight(peak));
    let width = (k + 1.0).min((-b).ceil() + 1.0 / (1.0 - r));

    // (a)_n/n! >= a*n^(a-1) by log concavity. Compare in units of the peak weight.
    let n = k - 1.0;
    let log_prev = log_weight(n) + (a - 1.0) * n.ln();
    let ratio = r * ((a + n) / k) * ((b + n) / (c + n)).abs();
    let log_min = log_prev + a.ln() + (geometric_tail(1.0 + ratio, rho) / f64::EPSILON).ln();
    if log_min - log_peak > width.ln() {
        None
    } else {
        Some((log_min - log_unit).exp())
    }
}

pub(super) fn gauss_pole_retry(a: f64, b: f64, c: f64, z: C64, value: C64) -> C64 {
    let Some(min_sum) = gauss_pole_min_sum(a, b, c, z) else {
        return value;
    };
    centered_series([a, b, c], z, 0.0, Some(min_sum))
        .filter(Estimate::accurate)
        .map_or(value, |check| check.keep_if_close(value))
}

#[inline]
pub(super) fn retry_rounded_pole([a, b, c]: [f64; 3], z: C64, value: C64) -> C64 {
    if c < -0.5 && z.re < 0.5 {
        let small = if a.abs() <= b.abs() { a } else { b };
        if tiny_pole_rounding(small, c, -c.round()) {
            return retry_pfaff_pole([a, b, c], z, z / (z - 1.0), value, None, false);
        }
    }
    value
}

#[inline]
pub(super) fn retry_pfaff_pole(
    [a, b, c]: [f64; 3],
    z: C64,
    w: C64,
    value: C64,
    direct_stop: Option<f64>,
    componentwise: bool,
) -> C64 {
    let m = -c.round();
    let (small, other) = if a.abs() <= b.abs() { (a, b) } else { (b, a) };
    // The centered tail bound uses |a + k| <= k + 1.
    if !(small.abs() <= 1.0 && m < CENTERED_MAXITER as f64) {
        return value;
    }

    if pole_tail_negligible([a, b, c], (small, other), m, w, value, direct_stop) {
        return value;
    }
    retry_centered_pole(small, other, c, z, value, componentwise)
}

#[cold]
fn retry_centered_pole(a: f64, b: f64, c: f64, z: C64, mut value: C64, componentwise: bool) -> C64 {
    if let Some(pfaff) = centered_series([a, b, c], z, 1.0, None)
        && pfaff.resolved()
    {
        // Unlike in xsf, check components separately when the smaller one is unresolved.
        let unresolved = pfaff.value.min_component_abs() <= pfaff.error;
        value = if componentwise && unresolved {
            pfaff.keep_close_components(value)
        } else {
            pfaff.keep_if_close(value)
        };
        if pfaff.accurate() {
            return value;
        }
    }
    // Unlike in xsf, check a cancelling tail near the smallest convergent center.
    if c < b && a.abs() < -b {
        // For s <= 1/2, convergence needs 2s (|z|^2 - Re z) > |z|^2 - 1.
        let r2 = z.norm_sqr();
        let center = ((r2 - 1.0) / (2.0 * (r2 - z.re)) + 1.0 / 16.0).max(0.0);
        if let Some(check) = centered_series([a, b, c], z, center, None)
            && (check.accurate()
                || value.is_finite() && (check.value - value).norm() > 2.0 * check.error)
        {
            return check.keep_if_close(value);
        }
    }
    // Unlike in xsf, check a lossy Pfaff transform with the Gauss series past the pole.
    gauss_pole_retry(a, b, c, z, value)
}

// Can both the growth up to the lower pole and the subsequent tail be discarded?
fn pole_tail_negligible(
    [a, b, c]: [f64; 3],
    (small, other): (f64, f64),
    m: f64,
    w: C64,
    value: C64,
    direct_stop: Option<f64>,
) -> bool {
    let r = w.l1_norm().max(CERT_FLOOR) * OUTWARD;
    let d = (c + m).abs();
    let q = r * (1.0 + other.abs() / (1.0 - d)) * OUTWARD;
    // The pole ratio is at most q/d. Since d >= 2^-53, 0.75^128 / d < 1.
    let growth = |q: f64, steps: f64| {
        if steps >= 128.0 && q <= 0.75 {
            1.0
        } else {
            q.powi(steps as i32).max(f64::MIN_POSITIVE) / d
        }
    };
    let (ratio, growth_to_pole) = if q < 1.0 {
        (q, growth(q, m))
    } else {
        // Outside |k-m| <= h, |c+k| >= |other| and the ratio is at most 2r.
        let h = other.abs().ceil();
        let far = 2.0 * r;
        let early = m - h - 1.0;
        let near = 2.0 * h + 1.0;
        if !(far < 1.0 && early > 0.0) {
            return false;
        }
        let peak = far.powi(early as i32).max(f64::MIN_POSITIVE) * growth(q, near);
        // Charge the near block and the following geometric tail to a second far tail.
        if !((near + 1.0) * peak * OUTWARD <= 1.0) {
            return false;
        }
        (far, 1.0)
    };
    let ar = small.abs().max(CERT_FLOOR) * r;
    let first = ar * (1.0 + (other / c).abs()) * OUTWARD;
    let tail = first * (1.0 + growth_to_pole) * OUTWARD / (1.0 - ratio);
    // |a log(1-z)| <= |a| r/(1-r).
    let power = ar / (1.0 - r) * OUTWARD;
    let dist = (value - C64::ONE).l1_norm() * OUTWARD;
    if power < 1.0 && dist + (tail + power) / (1.0 - power) <= f64::EPSILON {
        return true;
    }

    if let Some(last) = direct_stop
        && q < 1.0
        && a.abs() <= 1.0
        && last < m
        && two_sum(c, -b).1 == 0.0
    {
        // Bound the last included term without relying on the computed term's roundoff.
        let head_ratio = mod_upper(w) * (1.0 + (b / (c + last)).abs()) * OUTWARD;
        let term = a.abs().max(CERT_FLOOR) * head_ratio.powi(last as i32).max(CERT_FLOOR);
        let growth = q.powi((m - last) as i32).max(f64::MIN_POSITIVE) / d;
        let tail = geometric_tail(term * (1.0 + growth) * OUTWARD, q).max(f64::MIN_POSITIVE);
        // The Pfaff power has magnitude at most 1/(1-r) for |a| <= 1.
        if tail <= (f64::EPSILON * value.linf_norm() * (1.0 - r)) / OUTWARD {
            return true;
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::xsf::c64::c64;

    #[test]
    fn gauss_pole_converged_at_crossing() {
        let (a, b, c) =
            (1.332_267_636_244_512e-21, -4_000.000_000_000_002_3, -4_000.000_000_000_000_5);
        let z = c64(0.999_999_99, 0.0);
        let min = gauss_pole_min_sum(a, b, c, z).unwrap();
        assert_eq!(centered_series([a, b, c], z, 0.0, Some(min)).unwrap().value, C64::ONE);
    }

    #[test]
    fn gauss_pole_budget() {
        for (a, b, c, z, fits) in [
            (0.5, -52.1, -49.987, c64(0.98, 0.198_997_487_4), false),
            (1.0, -5990.01, -5988.99, c64(0.99, 0.0), false),
            (1.0, -50.01, -48.99, c64(0.95, 0.3), false),
            (1.0, -50.01, -48.99, c64(0.6, 0.79), true),
        ] {
            assert_eq!(gauss_pole_min_sum(a, b, c, z).is_some(), fits);
        }
    }
}
