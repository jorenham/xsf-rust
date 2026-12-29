//! Pfaff transforms in the argument z/(z−1) (DLMF 15.8.1).

use super::centered::tiny_pole_rounding;
use super::estimate::{Recheck, Retry};
use super::negative_c_dd::fixed_sum;
use super::power::{self, pfaff_power};
use super::series::{
    gauss_series_conditioned, growth_bounds, hypergeometric_series_generator, regrows,
    series_eval_cancellation, series_eval_conditioned, series_eval_settled,
};
use super::{C64, Cancelled, HYP2F1_EPS, HYP2F1_MAXITER, LOSS_MARGIN, centered, continuation};
use crate::consts::SQRT_EPSILON;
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
fn hyp2f1_pfaff_negative([a, b, c]: [f64; 3], z: C64) -> Option<Cancelled> {
    let (a, b) = if a < b { (b, a) } else { (a, b) };
    if !(b < 0.0 && 0.0 < a && c < a) {
        return None;
    }
    let w = z / (z - 1.0);
    let w_abs = w.norm();
    if !(w_abs < 1.0) {
        return None;
    }
    let series_generator = hypergeometric_series_generator([b, c - a, c], w);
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
pub(super) fn retry_negative_upper(
    params: [f64; 3],
    z: C64,
    series: Cancelled,
) -> Option<Cancelled> {
    if !series.is_lossy() {
        return None;
    }
    hyp2f1_pfaff_negative(params, z)
        .filter(|p| p.cancellation < series.cancellation && p.is_accurate())
}

/// F(a, b; c; z) from F - 1 = a (1 - z)^(-a) sum_{k>=1} (a + 1)_(k-1) / k! e_k w^k, the Pfaff
/// transform (DLMF 15.8.1) minus its b = 0 case (DLMF 15.4.6), for e_k = (c - b)_k / (c)_k - 1 and
/// w = z / (z - 1), if the roundoff stays below that of F or a fixed-point retry succeeds
fn pfaff_minus_one(a: f64, b: f64, c: f64, z: C64, w: C64) -> Option<C64> {
    let (cb, lo) = two_sum(c, -b);
    // The subtracted b = 0 terms decrease from the start, but the Pfaff terms can regrow past -c.
    let [zero, root] = growth_bounds(([[a, cb, c]], w.norm()));
    let first = zero.max(root) + 1.0;
    let (mut weight, mut e, mut ratio) = (w, -b / c, cb / c);
    let im_tol = (w.im * e).abs() * f64::EPSILON;
    // Times MIN_POSITIVE, bounds the Im lost by terms whose weight has an underflowing Im part.
    let mut lost_im = 0.0;
    let sum = series_eval_settled(HYP2F1_MAXITER, |k| {
        let (term, next) = (weight * e, k + 1.0);
        if weight.im.abs() < f64::MIN_POSITIVE {
            lost_im += e.abs();
        }
        // When e is closer to -1 than to 0, recur from the ratio 1 + e. Keep the low part of c - b
        // so a small numerator factor survives until the pole amplifies it.
        let factor = cb + next + lo;
        ratio *= factor / (c + next);
        e = if e < -0.5 {
            ratio - 1.0
        } else {
            (e * factor - b) / (c + next)
        };
        weight = weight * w * ((a + next) / (next + 1.0));
        // Wait for Im to settle too, as Im(w^k) / Re(w^k) grows like k near real w.
        (term, next >= first && term.im.abs() <= im_tol)
    });
    // Retry in fixed point if the terms past the pole grow and then cancel in F - 1.
    let can_regrow = c < 0.0 && root > (-c).floor() + 1.0;
    if can_regrow
        && sum.value.is_finite()
        && sum.is_continued()
        && let Some(value) = fixed_sum(a, b, c, z)
    {
        return Some(value);
    }
    let minus_one = pfaff_power(a, z) * sum.value * a;
    let value = 1.0 + minus_one;
    (f64::MIN_POSITIVE * lost_im <= im_tol && sum.cancellation * minus_one.norm() <= value.norm())
        .then_some(value)
}

/// F(a, b; c; z) by the Pfaff transform (DLMF 15.8.1), and whether it is lossy
pub(super) fn hyp2f1_pfaff([a, b, c]: [f64; 3], z: C64, recheck: &mut Recheck) -> (C64, bool) {
    let z_pfaff = z / (z - 1.0);
    // Unlike in xsf, sum F - 1 for nonreal z when |p| = min(|a|, |b|) < 1, so the Pfaff weights
    // satisfy |(p)_k / k!| <= |p| for k >= 1 (DLMF 15.8.1).
    let (p, q) = if a.abs() < b.abs() { (a, b) } else { (b, a) };
    if p.abs() < 1.0
        && !z.is_real()
        && let Some(value) = pfaff_minus_one(p, q, c, z, z_pfaff)
    {
        return (value, false);
    }
    let (a, b) = if 0.0 < b && b < a && a < c {
        (b, a)
    } else {
        (a, b)
    };
    let series_generator = hypergeometric_series_generator([a, c - b, c], z_pfaff);
    if !z.is_real() && super::positive_beta_parameters(a, b, c) {
        // Unlike in xsf, evaluate the Pfaff prefactor without rounding |1-z| first.
        let power = pfaff_power(a, z);
        // Unlike in xsf, sum this positive-parameter Pfaff series to machine epsilon, and continue
        // it analytically if it cancels.
        let series = series_eval_cancellation(series_generator, f64::EPSILON).sum;
        // (only for a normal power, as the continuation's error is then relative to its value)
        let sum = if series.is_continued() && power.norm().is_normal() {
            continuation::check([a, c - b, c], z_pfaff, series.value.into())
                .map_or(series.value, |f| f.value)
        } else {
            series.value
        };
        return (power * sum, false);
    }
    // Unlike in xsf, for b < 0 < a and c < a, or a and b swapped, use the transform in the
    // negative upper parameter if it cancels less or this one is not finite, and try analytic
    // continuation if the selected series cancels.
    let (series, last) = series_eval_conditioned(series_generator, HYP2F1_EPS, 0.0);
    let regrown = regrows([a, c - b, c], z_pfaff, last);
    let pfaff = series.times((1.0 - z).powf(-a));
    // (as the other sums at least max(-b, a - c) terms for c < 0, there only if this one would
    // be continued, is not finite, or c is near a pole)
    // √EPSILON corresponds to losing half the bits of the pole offset.
    let needs_continuation = pfaff.is_continued();
    let try_negative = 0.0 < c || needs_continuation || !pfaff.value.is_finite();
    let m = if c < -0.5 { -c.round() } else { 0.0 };
    let near_pole = m > 0.0 && (c + m).abs() < -c * SQRT_EPSILON;
    let negative = if (try_negative || near_pole) && a.is_sign_negative() != b.is_sign_negative() {
        hyp2f1_pfaff_negative([a, b, c], z)
    } else {
        None
    };
    let negative =
        negative.filter(|n| n.cancellation <= pfaff.cancellation || !pfaff.value.is_finite());
    let best = negative.unwrap_or(pfaff);
    let continued = if best.is_continued() {
        // For c < 0, the direct Pfaff series can stop before large terms past the pole.
        let estimate = if c < 0.0 && negative.is_none() {
            best.value.into()
        } else {
            best.into()
        };
        continuation::check([a, b, c], z, estimate).map(|f| f.value)
    } else {
        None
    };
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
    let used_negative = negative.is_some() && !unresolved;
    // A direct stop before the pole can warrant checking the alternate transform.
    let before_pole = last <= m;
    let early = before_pole && !used_negative;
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
        let direct_stop = (early && continued.is_none()).then_some(last);
        centered::retry_pfaff_pole([a, b, c], z, z_pfaff, value, direct_stop, !pole_retry)
    } else {
        value
    };
    // Unlike in xsf, for a, b < 0, replace an unresolved a-form result that no retry replaced
    // by an accurate b-form that is far less lossy.
    let value = if unresolved && a < 0.0 && b < 0.0 && (retried == value || retried.is_nan()) {
        pfaff_b_form(a, b, c, z, z_pfaff)
            .filter(|f| !retried.is_finite() || f.cancellation * LOSS_MARGIN <= pfaff.cancellation)
            .map_or(retried, |f| f.value)
    } else {
        retried
    };
    // Unlike in xsf, also retry if the later terms can grow again.
    recheck.lost = (unresolved || regrown) && (value == pfaff.value || !value.is_finite());
    // Unlike in xsf, retry a lossy sum, or a stop before the lower pole, in double-double.
    if c < 0.0 && value == best.value && (early || best.exceeds_endpoint_tolerance()) {
        // (`best` is the transform in b if it is the negative one for b < 0)
        let in_b = used_negative && b < 0.0;
        recheck.retry = Some(if in_b { Retry::PfaffB } else { Retry::PfaffA });
    }
    (value, needs_continuation)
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
    let tol = HYP2F1_EPS * (1.0 - w_abs) / 2.0;
    let series = gauss_series_conditioned([b, c - a, c], w, tol, first)?;
    series
        .is_accurate()
        .then(|| series.times((1.0 - z).powf(-b)))
}
