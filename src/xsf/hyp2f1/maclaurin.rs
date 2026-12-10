//! Direct and Euler-transformed Gauss series in the Maclaurin region.

use super::centered::{hyp2f1_centered_retry, hyp2f1_rounded_pole_retry};
use super::continuation::hyp2f1_continuation;
use super::estimate::{CONTINUED_ROUNDOFF, Cancelled, cancellation};
use super::gamma_ratio::pole_rounding;
use super::near_one::hyp2f1_near_balance_retry;
use super::negative_c::{
    hyp2f1_negative_c_estimate, hyp2f1_pfaff_small_negative, maclaurin_euler_negative_c,
};
use super::pfaff::hyp2f1_pfaff_negative_retry;
use super::series::{hypergeometric_series_generator, series_eval_cancellation};
use super::{HYP2F1_EPS, HYP2F1_MAXITER};
use crate::ext::HYP2F1_RECUR_TOL;
use crate::xsf::c64::C64;
use crate::xsf::cephes::hyp2f1::{ln_max_growth, max_term_index};
use crate::xsf::tools::series_eval_fixed_length;
use core::f64::consts::TAU;

/// `series_eval` of the Maclaurin series for |z| < 1, where `rounding` is the relative error of
/// the later terms from rounding `a` and `b`, and its estimated cancellation as in
/// `series_eval_cancellation`
//
// Unlike in xsf, a small term only ends the sum if the later ones can add up to the tolerance,
// e.g. after a tiny first term from a tiny `a`. They are then summed as a series of their own, as
// they can be far below the sum, and kept only if their estimated error (each of the n terms errs
// by about n eps) implies an accurate result, and their sum exceeds that error plus the rounding
// of the earlier terms, so that the result is closer than without them.
//
// Unlike in xsf, also return the estimated cancellation.
fn hypergeometric_series(a: f64, b: f64, c: f64, z: C64, rounding: f64) -> Cancelled {
    let mut series_generator = hypergeometric_series_generator(a, b, c, z);
    let (mut n, mut last) = (0.0, C64::ZERO);
    let head = series_eval_cancellation(|| {
        (n, last) = (n + 1.0, series_generator());
        last
    });
    // Unlike in xsf, continue the series analytically if it cancels.
    if head.is_continued() {
        let estimate = if c < 0.0 {
            head.into()
        } else {
            head.value.into()
        };
        if let Some(value) = hyp2f1_continuation(a, b, c, z, estimate) {
            return Cancelled { value, ..head };
        }
    }
    let x = z.norm();
    let growth = ln_max_growth(a, b, c, x, n - 1.0);
    // A subnormal term would pass its rounding on to the larger later ones.
    if !(growth > 0.0 && last.norm() >= f64::MIN_POSITIVE) {
        return head;
    }
    let peak = (last.norm().ln() + growth).exp();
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
        Cancelled {
            value: C64::NAN,
            cancellation: f64::INFINITY,
        }
    } else {
        head
    };
    // Give up if the sum would take too long, or be below the rounding of the terms.
    if !(length <= HYP2F1_MAXITER as f64 && mass * f64::EPSILON <= sum) {
        return fallback;
    }
    let n_head = n as u64;
    let tail = series_eval_cancellation(|| {
        n += 1.0;
        series_generator()
    });
    if tail.value.is_nan() {
        return fallback;
    }
    // Add the first term 1 last, so that the rounding of the rest of `head` isn't lost.
    let mut head_terms = hypergeometric_series_generator(a, b, c, z);
    let value = head_terms() + series_eval_fixed_length(head_terms, tail.value, n_head - 1);
    let error = (n * f64::EPSILON + rounding) * tail.cancellation * tail.value.norm();
    // The first term 1 is exact.
    let head_abs = head.cancellation * head.value.norm();
    let head_rounding = f64::EPSILON * (head_abs - 1.0);
    if error <= HYP2F1_RECUR_TOL * value.norm() && error + head_rounding <= tail.value.norm() {
        let abs_sum = head_abs + tail.cancellation * tail.value.norm();
        Cancelled {
            value,
            cancellation: cancellation(abs_sum, value),
        }
    } else {
        head
    }
}

/// F(a, b; c; z) in the Maclaurin region: the Gauss series (DLMF 15.2.1), after the Euler
/// transformation (DLMF 15.8.1) where it applies.
/// Also report whether it is lossy.
pub(super) fn hyp2f1_maclaurin(a: f64, b: f64, c: f64, z: C64, z_abs: f64) -> (C64, bool) {
    /* Apply Euler Hypergeometric Transformation (DLMF 15.8.1) to reduce
     * size of a and b if possible. We follow Zhang and Jin's
     * implementation [1] although there is very likely a better heuristic
     * to determine when this transformation should be applied. As it
     * stands, this hurts precision in some cases. */
    // The guard compares signed values, so both magnitudes can grow (a = 0.375, b = 0.25,
    // c = -0.6875 gives c - a = -1.0625, c - b = -0.9375).
    if c - a < a && c - b < b {
        // Unlike in xsf, for a, b < 0 and c < -2, first try a tail-bounded Pfaff series.
        if c < -2.0
            && a < 0.0
            && b < 0.0
            && let Some(value) = hyp2f1_pfaff_small_negative(a, b, c, z)
        {
            return (value, false);
        }
        let prefactor = (1.0 - z).powf(c - a - b);
        // Unlike in xsf, check Euler roundoff and try a recurrence and connection if needed.
        if a > 0.0 && b > 0.0 && c < 0.0 {
            let value = maclaurin_euler_negative_c(a, b, c, z, prefactor);
            // Unlike in xsf, check the result with the centered Pfaff series.
            return (hyp2f1_rounded_pole_retry(a, b, c, z, value), false);
        }
        // Unlike in xsf, account for the rounding of `c - a` or `c - b` near a nonpositive
        // integer, as the later terms are proportional to their distance to it.
        let rounding = pole_rounding(c - a).max(pole_rounding(c - b));
        let series = hypergeometric_series(c - a, c - b, c, z, rounding);
        let mut value = prefactor * series.value;
        // Unlike in xsf, retry a nonfinite Euler result, or one past the continuation threshold.
        if series.is_continued() || !value.is_finite() {
            if let Some(check) = hyp2f1_negative_c_estimate(a, b, c, z, z_abs) {
                value = check.keep_if_close(value);
                if value == check.value
                    && check.error <= CONTINUED_ROUNDOFF * check.value.linf_norm()
                {
                    return (value, false);
                }
            }
            // Unlike in xsf, retry a cancelled Euler series with centered beta moments.
            value = hyp2f1_centered_retry(a, b, c, z, value);
        }
        // Unlike in xsf, check the result with the centered Pfaff series.
        let value = hyp2f1_rounded_pole_retry(a, b, c, z, value);
        return (value, series.is_continued());
    }
    let series = hypergeometric_series(a, b, c, z, 0.0);
    // Unlike in xsf, retry a lossy negative-c result with Pfaff in a negative upper parameter.
    let series = if c < 0.0 {
        hyp2f1_pfaff_negative_retry(a, b, c, z, series).unwrap_or(series)
    } else {
        series
    };
    // Unlike in xsf, also try the paired 1 - z series if the Maclaurin series cancels.
    let value =
        hyp2f1_near_balance_retry(a, b, c, 1.0 - z, series.value.into(), series.cancellation, true)
            .value;
    (value, series.is_continued())
}
