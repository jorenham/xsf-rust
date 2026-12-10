//! Pfaff transforms in the argument z/(z−1) (DLMF 15.8.1).

use super::centered::{hyp2f1_pfaff_pole_retry, tiny_pole_rounding};
use super::continuation::hyp2f1_continuation;
use super::estimate::Cancelled;
use super::power::pfaff_power;
use super::series::{
    gauss_series_conditioned, hypergeometric_series_generator, series_eval_cancellation_to,
    series_eval_conditioned,
};
use super::{HYP2F1_EPS, LOSS_MARGIN, power};
use crate::utils::SQRT_EPSILON;
use crate::xsf::c64::C64;
use crate::xsf::cephes::dd_real::two_sum;

/// The Pfaff transform (1 - z)^(-b) F(b, c - a; c; z / (z - 1)) (DLMF 15.8.1) for b < 0 < a,
/// c < a and Re z < 1/2, or with a and b swapped, and the estimated cancellation of its series, if
/// that sum is finite
//
// Its upper parameters are then both negative. For 0 < c, and k >= 1, each of its series
// coefficients is smaller in magnitude than that of the transform in a, as |b + k| < c - b + k
// and |c - a + k| < a + k. From k = max(-b, a - c) on, its term ratios are below |w| for the
// argument w, so a term below HYP2F1_EPS (1 - |w|) there leaves an omitted tail below
// HYP2F1_EPS. For c < 0, the sum only stops there, as a denominator c + k near zero can make the
// later terms large after a small one.
fn hyp2f1_pfaff_negative(a: f64, b: f64, c: f64, z: C64) -> Option<Cancelled> {
    let (a, b) = if a < b { (b, a) } else { (a, b) };
    if !(b < 0.0 && 0.0 < a && c < a) {
        return None;
    }
    let w = z / (z - 1.0);
    let w_abs = w.norm();
    if !(w_abs < 1.0) {
        return None;
    }
    let series_generator = hypergeometric_series_generator(b, c - a, c, w);
    let tol = HYP2F1_EPS * (1.0 - w_abs);
    let first = if c < 0.0 { (-b).max(a - c) } else { 0.0 };
    let (series, _) = series_eval_conditioned(series_generator, tol, first);
    // (times the power from z with a separate scale, as rounding 1 - z can lose all digits of the
    // power for a large b, and it can overflow alone)
    series.value.is_finite().then(|| Cancelled {
        value: (power::one_minus_z_pow_sqrt(z, -b) * series.value).to_c64(),
        ..series
    })
}

/// `hyp2f1_pfaff_negative` if `series` loses more than HYP2F1_EPS to cancellation, and it cancels
/// less and is accurate
pub(super) fn hyp2f1_pfaff_negative_retry(
    a: f64,
    b: f64,
    c: f64,
    z: C64,
    series: Cancelled,
) -> Option<Cancelled> {
    if !series.is_lossy() {
        return None;
    }
    hyp2f1_pfaff_negative(a, b, c, z)
        .filter(|p| p.cancellation < series.cancellation && p.is_accurate())
}

/// F(a, b; c; z) by the Pfaff transform (DLMF 15.8.1), and whether it is lossy
pub(super) fn hyp2f1_pfaff(a: f64, b: f64, c: f64, z: C64) -> (C64, bool) {
    let (a, b) = if 0.0 < b && b < a && a < c {
        (b, a)
    } else {
        (a, b)
    };
    let z_pfaff = z / (z - 1.0);
    let series_generator = hypergeometric_series_generator(a, c - b, c, z_pfaff);
    let positive_parameters = a > 0.0 && a.is_finite() && b > 0.0 && b < c && c.is_finite();
    if z.is_real() || !positive_parameters {
        // Unlike in xsf, for b < 0 < a and c < a, or a and b swapped, use the transform in the
        // negative upper parameter if it cancels less or this one is not finite, and try analytic
        // continuation if the selected series cancels.
        let (series, last) = series_eval_conditioned(series_generator, HYP2F1_EPS, 0.0);
        let pfaff = Cancelled {
            value: (1.0 - z).powf(-a) * series.value,
            ..series
        };
        // (as the other sums at least max(-b, a - c) terms for c < 0, there only if this one would
        // be continued, is not finite, or c is near a pole)
        // √EPSILON corresponds to losing half the bits of the pole offset.
        let needs_continuation = pfaff.is_continued();
        let try_negative = 0.0 < c || needs_continuation || !pfaff.value.is_finite();
        let m = if c < -0.5 { -c.round() } else { 0.0 };
        let near_pole = m > 0.0 && (c + m).abs() < -c * SQRT_EPSILON;
        let negative =
            if (try_negative || near_pole) && a.is_sign_negative() != b.is_sign_negative() {
                hyp2f1_pfaff_negative(a, b, c, z)
            } else {
                None
            };
        let negative =
            negative.filter(|n| n.cancellation <= pfaff.cancellation || !pfaff.value.is_finite());
        let best = negative.unwrap_or(pfaff);
        let continued = best.is_continued().then(|| {
            // For c < 0, the direct Pfaff series can stop before large terms past the pole.
            let estimate = if c < 0.0 && negative.is_none() {
                best.value.into()
            } else {
                best.into()
            };
            hyp2f1_continuation(a, b, c, z, estimate)
        });
        let continued = continued.flatten();
        // (else the negative one only if accurate, as both can lose all digits)
        let accurate = best.is_accurate();
        let value = continued.unwrap_or(if accurate { best.value } else { pfaff.value });
        // Unlike in xsf, check a lossy negative-upper Pfaff sum in the other parameter.
        // |b| <= 1 enables the centered tail bound, and |b| < -a makes it sum in b.
        let unresolved = !accurate && continued.is_none();
        let lossy_negative = c < 0.0
            && needs_continuation
            && ((a < c && 0.0 < b && b <= 1.0)
                || (unresolved && c < a && b.abs() < -a && b.abs() <= 1.0));
        let used_negative = negative.is_some() && (accurate || continued.is_some());
        // A direct stop before the pole can warrant checking the alternate transform.
        let before_pole = last <= m;
        // Unlike in xsf, check Pfaff stops before a pole or with a rounded upper parameter.
        let pole_retry = m > 0.0
            && (before_pole || {
                let subtrahend = if used_negative { a.max(b) } else { b };
                c - subtrahend == c
                    || if near_pole {
                        two_sum(c, -subtrahend).1 != 0.0
                    } else {
                        tiny_pole_rounding(subtrahend, c, m)
                    }
            });
        let retried = if pole_retry || lossy_negative {
            let direct_stop =
                (before_pole && !used_negative && continued.is_none()).then_some(last);
            hyp2f1_pfaff_pole_retry((a, b), c, z, z_pfaff, value, direct_stop, !pole_retry)
        } else {
            value
        };
        // Unlike in xsf, for a, b < 0, replace an unresolved a-form result that no retry replaced
        // by an accurate b-form that is far less lossy.
        if unresolved && a < 0.0 && b < 0.0 && (retried == value || retried.is_nan()) {
            let value = pfaff_b_form(a, b, c, z, z_pfaff)
                .filter(|f| {
                    !retried.is_finite() || f.cancellation * LOSS_MARGIN <= pfaff.cancellation
                })
                .map_or(retried, |f| f.value);
            return (value, needs_continuation);
        }
        return (retried, needs_continuation);
    }
    // Unlike in xsf, evaluate the Pfaff prefactor without rounding |1-z| first.
    let power = pfaff_power(a, z);
    // Unlike in xsf, sum this positive-parameter Pfaff series to machine epsilon, and continue it
    // analytically if it cancels.
    let series = series_eval_cancellation_to(series_generator, f64::EPSILON);
    // (only for a normal power, as the continuation's error is then relative to its value)
    let sum = if series.is_continued() && power.norm().is_normal() {
        hyp2f1_continuation(a, c - b, c, z_pfaff, series.value.into()).unwrap_or(series.value)
    } else {
        series.value
    };
    (power * sum, false)
}

/// The b-form of the Pfaff transform, (1 - z)^(-b) F(b, c - a; c; w) for w = z / (z - 1), if its
/// series is accurate
//
// From k >= -b with c + k >= 2 |a w| / (1 - |w|) on, its term ratios are at most (1 + |w|) / 2,
// so the tail after a term is below 2 / (1 - |w|) times it. Before then, a product that underflows
// can regrow with a corrupted magnitude.
fn pfaff_b_form(a: f64, b: f64, c: f64, z: C64, w: C64) -> Option<Cancelled> {
    let w_abs = w.norm();
    let first = (-b).max(-2.0 * a * w_abs / (1.0 - w_abs) - c);
    let series = gauss_series_conditioned(b, c - a, c, w, HYP2F1_EPS * (1.0 - w_abs) / 2.0, first)?;
    series.is_accurate().then(|| Cancelled {
        value: (1.0 - z).powf(-b) * series.value,
        ..series
    })
}
