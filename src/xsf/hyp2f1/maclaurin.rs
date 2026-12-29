//! Direct and Euler-transformed Gauss series in the Maclaurin region.

use core::f64::consts::TAU;

use super::estimate::{CONTINUED_ROUNDOFF, Estimate, Recheck};
use super::gamma_ratio::pole_rounding;
use super::series::{
    gauss_term_underflows, growth_bounds, hypergeometric_series_generator, regrows,
    series_eval_cancellation, series_eval_settled,
};
use super::{
    C64, Cancelled, HYP2F1_EPS, HYP2F1_MAXITER, centered, continuation, near_one, negative_c, pfaff,
};
use crate::ext::HYP2F1_RECUR_TOL;
use crate::xsf::cephes::hyp2f1::{ln_max_growth, max_term_index};
use crate::xsf::tools::series_eval_fixed_length;

/// Maclaurin series for |z| < 1. `rounding` bounds the relative error of later terms from a and b.
//
// Unlike in xsf, a small term only ends the sum if the later ones can add up to the tolerance,
// e.g. after a tiny first term from a tiny `a`. They are then summed as a series of their own, as
// they can be far below the sum, and kept only if their estimated error (each of the n terms errs
// by about n eps) implies an accurate result, and their sum exceeds that error plus the rounding
// of the earlier terms, so that the result is closer than without them.
//
// Unlike in xsf, also return the estimated cancellation, and leave the error to the caller.
fn hypergeometric_series(
    [a, b, c]: [f64; 3],
    z: C64,
    rounding: f64,
    recheck: &mut Recheck,
) -> Cancelled {
    let mut terms = hypergeometric_series_generator([a, b, c], z);
    let stop = series_eval_cancellation(&mut terms, HYP2F1_EPS);
    let head = stop.sum;
    let x = z.norm();
    // Unlike in xsf, evaluate a sum that loses half its digits as nearly terminating.
    if !head.is_accurate()
        && let Some(value) = near_one::near_terminating(a.min(b), a.max(b), c, z, x)
    {
        return Cancelled { value, ..head };
    }
    // Unlike in xsf, otherwise continue the series analytically if it cancels.
    if head.is_continued()
        && let Some(check) = continuation::check([a, b, c], z, head.into())
    {
        recheck.error = check.relative_error();
        return Cancelled {
            value: check.value,
            ..head
        };
    }
    let n = stop.terms as f64;
    // Unlike in xsf, also retry if the later terms can grow again.
    recheck.error = head.relative_roundoff();
    recheck.lost = !head.is_accurate() || regrows([a, b, c], z, n - 1.0);
    let growth = ln_max_growth(a, b, c, x, n - 1.0);
    // A subnormal term would pass its rounding on to the larger later ones.
    if !(growth > 0.0 && stop.last >= f64::MIN_POSITIVE) {
        return head;
    }
    let peak = (stop.last.ln() + growth).exp();
    // As a heuristic, the later terms have the magnitudes of the real ones at |z|, which grow up to
    // the largest one, at m, and then fall like a Gaussian, from the slope of the logarithm of the
    // term ratio there, but no faster than a geometric series in the limit |z| of that ratio (also
    // if the slope is negative, as `max` drops the NaN).
    let m = max_term_index(a, b, c, x);
    let slope = 1.0 / (c + m) + 1.0 / (m + 1.0) - 1.0 / (a + m) - 1.0 / (b + m);
    let width = (TAU / slope).sqrt().max(1.0 / (1.0 - x));
    let mass = peak * (m - n + 1.0 + width);
    let negligible = head.value.norm() * HYP2F1_EPS;
    if !(mass >= negligible) {
        return head;
    }
    // Their sum, as they turn by the angle of z (the Fourier transform of the Gaussian), unless
    // negligible, and the number of them until one is below `HYP2F1_EPS` times that sum
    let angle = z.im.atan2(z.re);
    let sum = (peak * width * (-angle * angle / (2.0 * slope)).exp()).max(negligible);
    let length = m - n + (2.0 * (peak / (HYP2F1_EPS * sum)).ln() / slope).sqrt();
    // Unlike in xsf, NaN if z is real, as then (with z.re >= 0) the later terms have the same
    // sign, so that `head` is wrong.
    let fallback = if z.is_real() && peak > head.value.norm() {
        Cancelled::FAILED
    } else {
        head
    };
    // Give up if the sum would take too long, or be below the rounding of the terms.
    if !(length <= HYP2F1_MAXITER as f64 && mass * f64::EPSILON <= sum) {
        return fallback;
    }
    let tail = series_eval_cancellation(terms, HYP2F1_EPS);
    let n = (stop.terms + tail.terms) as f64;
    let tail = tail.sum;
    if tail.value.is_nan() {
        return fallback;
    }
    // Add the first term 1 last, so that the rounding of the rest of `head` isn't lost.
    let mut head_terms = hypergeometric_series_generator([a, b, c], z);
    let value = head_terms() + series_eval_fixed_length(head_terms, tail.value, stop.terms - 1);
    let error = (n * f64::EPSILON + rounding) * tail.cancellation * tail.value.norm();
    // The first term 1 is exact.
    let head_abs = head.cancellation * head.value.norm();
    let head_rounding = f64::EPSILON * (head_abs - 1.0);
    if error <= HYP2F1_RECUR_TOL * value.norm() && error + head_rounding <= tail.value.norm() {
        let abs_sum = head_abs + tail.cancellation * tail.value.norm();
        Cancelled::from_sum(value, abs_sum)
    } else {
        head
    }
}

/// F(a, b; c; z) = 1 + T from the sum T of the Gauss series (DLMF 15.2.1) after its first term, if
/// it settles past the growth bounds without underflow and sum(|t_k|) <= |F|
pub(super) fn maclaurin_minus_one(params: [f64; 3], z: C64, z_abs: f64) -> Option<C64> {
    let [zero, root] = growth_bounds(([params], z_abs));
    let first = zero.max(root) + 1.0;
    let mut terms = hypergeometric_series_generator(params, z);
    let unit = terms();
    // Near the real axis Im(t_k) is of order k |t_k| |Im z| / |z|. Guard even the scale
    // |t_k| |Im z| against underflow before regrowth, since |z| < 1.
    let underflows =
        |k, term: C64| gauss_term_underflows(params, k, first, term.norm() * z.im.abs());
    let mut underflow = underflows(0.0, unit);
    let (mut im_sum, mut im_small) = (0.0, false);
    let tail = series_eval_settled(HYP2F1_MAXITER, |k| {
        let term = terms();
        underflow |= underflows(k + 1.0, term);
        im_sum += term.im;
        let small = term.im.abs() <= im_sum.abs() * f64::EPSILON;
        // Require two small imaginary parts since a single power of nonreal z can be real.
        let ready = k + 1.0 >= first && small && im_small;
        im_small = small;
        (term, ready)
    });
    let value = unit + tail.value;
    (!underflow && tail.cancellation * tail.value.norm() <= value.norm()).then_some(value)
}

/// F(a, b; c; z) in the Maclaurin region: the Gauss series (DLMF 15.2.1), after the Euler
/// transformation (DLMF 15.8.1) where it applies.
pub(super) fn hyp2f1_maclaurin(
    params @ [a, b, c]: [f64; 3],
    z: C64,
    z_abs: f64,
    recheck: &mut Recheck,
) -> C64 {
    // Zhang and Jin's Euler heuristic [1] compares signed values, so both magnitudes can grow and
    // cost precision (for example a = 0.375, b = 0.25, c = -0.6875).
    if c - a < a && c - b < b {
        let series = euler_maclaurin(params, z, z_abs, recheck);
        negative_c::check_forms(params, z, series, false, recheck)
    } else {
        direct_maclaurin(params, z, recheck)
    }
}

/// Direct Gauss series with cancellation checks.
fn direct_maclaurin(params @ [.., c]: [f64; 3], z: C64, recheck: &mut Recheck) -> C64 {
    let mut series = hypergeometric_series(params, z, 0.0, recheck);
    // Unlike in xsf, retry a lossy negative-c result with Pfaff in a negative upper parameter.
    if c < 0.0
        && let Some(retried) = pfaff::retry_negative_upper(params, z, series)
    {
        series = retried;
        recheck.lost = false;
        recheck.error = series.relative_roundoff();
    }
    // Unlike in xsf, also try the paired 1 - z series if the Maclaurin series cancels.
    let old = Estimate {
        error: recheck.error * series.value.norm(),
        ..series.value.into()
    };
    let checked = near_one::retry_near_balance(params, 1.0 - z, old, series.cancellation, true);
    if checked.error != old.error {
        recheck.lost = !checked.accurate();
        recheck.with_error(checked);
    }
    let value = checked.value;
    // Unlike in xsf, retry only if the unusable direct sum survives the 1 - z check.
    let unusable_direct = !series.is_usable() && value == series.value;
    negative_c::check_forms(params, z, (value, series.is_continued()), unusable_direct, recheck)
}

fn euler_maclaurin(
    params @ [a, b, c]: [f64; 3],
    z: C64,
    z_abs: f64,
    recheck: &mut Recheck,
) -> (C64, bool) {
    // Unlike in xsf, for a, b < 0 and c < -2, first try a tail-bounded Pfaff series.
    if c < -2.0
        && a < 0.0
        && b < 0.0
        && let Some(value) = negative_c::bounded_pfaff(params, z)
    {
        return (value, false);
    }
    let prefactor = (1.0 - z).powf(c - a - b);
    // Unlike in xsf, check Euler roundoff and try a recurrence and connection if needed.
    if a > 0.0 && b > 0.0 && c < 0.0 {
        let value = negative_c::euler_series(params, z, prefactor, recheck);
        // Unlike in xsf, check the result with the centered Pfaff series.
        return (centered::retry_rounded_pole(params, z, value), false);
    }
    // Unlike in xsf, account for the rounding of `c - a` or `c - b` near a nonpositive
    // integer, as the later terms are proportional to their distance to it.
    let rounding = pole_rounding(c - a).max(pole_rounding(c - b));
    let series = hypergeometric_series([c - a, c - b, c], z, rounding, recheck);
    let mut value = prefactor * series.value;
    // Unlike in xsf, retry a nonfinite Euler result, or one past the continuation threshold.
    let lossy = series.is_continued();
    if lossy || !value.is_finite() {
        if let Some(check) = negative_c::connection_estimate(params, z, z_abs) {
            value = check.keep_if_close(value);
            recheck.lost &= !check.accurate();
            if value == check.value && check.error <= CONTINUED_ROUNDOFF * check.value.linf_norm() {
                return (recheck.with_error(check), false);
            }
        }
        // Unlike in xsf, retry a cancelled Euler series with centered beta moments.
        value = centered::retry_centered(params, z, value, &mut recheck.lost);
    }
    // Unlike in xsf, check the result with the centered Pfaff series.
    (centered::retry_rounded_pole(params, z, value), lossy)
}
