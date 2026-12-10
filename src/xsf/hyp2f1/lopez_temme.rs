//! López-Temme series for evaluating 2F1 near exp(±iπ/3).

use super::continuation::hyp2f1_continuation_estimate;
use super::estimate::{Cancelled, Estimate, USABLE_ERROR, cancellation};
use super::negative_c::{hyp2f1_negative_c_retry, hyp2f1_pfaff_small_negative};
use super::pfaff::hyp2f1_pfaff_negative_retry;
use super::series::{hypergeometric_series_generator, series_eval};
use super::{HYP2F1_EPS, HYP2F1_MAXITER, SERIES_RETRY_MAXITER};
use crate::xsf::c64::C64;

/// `series_eval_cancellation` of a series whose ratio of terms `n + 1` and `n` divides by `c + n`
///
/// A `retry` gives the term magnitudes that make it NaN.
//
// Unlike in xsf, stop only after two successive terms are small relative to the sum and the
// nearest denominator ahead, since the terms of one parity can be small and a small denominator can
// grow them again. A retry can replace a NaN, so it waits until all denominators ahead are positive
// and the last pair plus its geometric tail is small.
fn series_eval_lopez_temme(mut g: impl FnMut() -> C64, c: f64, retry: Option<f64>) -> Cancelled {
    let (mut sum, mut abs_sum) = (C64::ZERO, 0.0);
    // The previous term magnitude, and the magnitudes of the pairs of terms ending 2 and 1 before
    let (mut previous, mut older_pair, mut last_pair) = (0.0, 0.0, 0.0);
    for n in 0..HYP2F1_MAXITER {
        let term = g();
        sum += term;
        let magnitude = term.norm();
        abs_sum += magnitude;
        if retry.is_some_and(|limit| !(abs_sum < limit)) {
            break;
        }
        let ahead = c + n as f64;
        let nearest = match retry {
            _ if ahead > 0.0 => ahead,
            None => (c - c.round()).abs(),
            Some(_) => 0.0,
        };
        let tol = sum.norm() * HYP2F1_EPS * nearest.min(1.0);
        // Skip pairs with the first term, since the terms after it can be tiny and still grow.
        let pair = previous + magnitude;
        let settled = match retry {
            None => previous < tol && magnitude < tol,
            Some(_) => n > 3 && 0.0 < pair && pair < tol * (1.0 - pair / older_pair),
        };
        if settled {
            return Cancelled {
                value: sum,
                cancellation: cancellation(abs_sum, sum),
            };
        }
        (previous, older_pair, last_pair) = (magnitude, last_pair, pair);
    }
    Cancelled {
        value: C64::NAN,
        cancellation: f64::INFINITY,
    }
}

#[allow(non_snake_case)]
pub(super) fn lopez_temme_series_generator(a: f64, b: f64, c: f64, z: C64) -> impl FnMut() -> C64 {
    /* Lopez-Temme Series for Gaussian hypergeometric function [4].
     *
     * Converges for all z with real(z) < 1, including in the regions surrounding
     * the points exp(+- i*pi/3) that are not covered by any of the standard
     * transformations.
     */
    let mut n: u64 = 0;
    let mut phi_previous = 1.0;
    let mut phi = 1.0 - 2.0 * b / c;
    let mut Z = z * a / (z - 2.0);
    move || {
        if n == 0 {
            n += 1;
            return C64::ONE;
        }
        if n > 1 {
            // Update phi and Z for n>=2
            let n1 = (n - 1) as f64;
            let new_phi = (n1 * phi_previous - (2.0 * b - c) * phi) / (c + n1);
            phi_previous = phi;
            phi = new_phi;
            Z = Z * z / (z - 2.0) * ((a + n1) / n as f64);
        }
        n += 1;
        Z * phi
    }
}

/// The series, and its estimated cancellation as in `series_eval_cancellation`
///
/// Unless summed in pairs, a `retry` gives the term magnitudes that make it NaN.
fn lopez_temme_series(a: f64, b: f64, c: f64, z: C64, retry: Option<f64>) -> Cancelled {
    // Unlike in xsf, sum the even series (DLMF 15.8.13) when c = 2b. The odd
    // terms vanish, so the single-term rule would stop at the first one.
    let even = (c.is_finite() && c == 2.0 * b).then(|| {
        let w = z / (2.0 - z);
        let half_a = 0.5 * a;
        let terms = hypergeometric_series_generator(half_a, half_a + 0.5, b + 0.5, w * w);
        series_eval_lopez_temme(terms, b + 0.5, retry)
    });
    // Large negative powers after the Euler transform can still cancel, so
    // prefer the paired sum for a symmetric positive beta weight.
    if let Some(even) = even
        && even.cancellation <= 16.0
    {
        even
    } else {
        // Unlike in xsf, keep the even sum if the paired sum fails, or else restart term by term.
        lopez_temme_paired(a, b, c, z, HYP2F1_MAXITER)
            .or(even)
            .unwrap_or_else(|| {
                series_eval_lopez_temme(lopez_temme_series_generator(a, b, c, z), c, retry)
            })
    }
}

/// `prefactor` times the Lopez-Temme series of `p, q, c, z`, re-summed more accurately when the
/// sum `series` loses precision, or NaN
//
// Unlike in xsf, if the series loses more than HYP2F1_EPS to cancellation, also sum it with the
// upper parameters swapped, and prefer that if it cancels 4 times less. Take the preferred finite
// order with a small estimated error, smaller if swapped since that can replace a NaN, or a swapped
// sum that checks xsf's, or else NaN.
fn lopez_temme_reordered(
    p: f64,
    q: f64,
    c: f64,
    z: C64,
    prefactor: C64,
    series: Cancelled,
) -> Cancelled {
    // A usable sum estimates the swapped one, so stop that at twice the term magnitudes it can
    // have if preferred.
    let limit = if series.is_usable() {
        0.5 * series.cancellation * series.value.norm() * (1.0 - z * 0.5).norm().powf(q - p)
    } else {
        f64::INFINITY
    };
    let swapped_series = lopez_temme_series(q, p, c, z, Some(limit));
    let swapped = Cancelled {
        value: (1.0 - z * 0.5).powf(-q) * swapped_series.value, // Lopez-Temme prefactor.
        ..swapped_series
    };
    let swapped_error = swapped.cancellation * f64::EPSILON;
    let primary = Some(Cancelled {
        value: prefactor * series.value,
        ..series
    })
    .filter(|p| p.is_usable() && p.value.is_finite());
    let certified = (swapped_error <= crate::ext::HYP2F1_RECUR_TOL && swapped.value.is_finite())
        .then_some(swapped);
    // xsf's sum, if the usable swapped one confirms it within its estimated error, or else the
    // swapped one, if within USABLE_ERROR of xsf's. Both are finite if the distance is that small.
    let checked = || {
        let xsf = prefactor * series_eval(lopez_temme_series_generator(p, q, c, z));
        let distance = (xsf - swapped.value).norm() / swapped.value.norm();
        let confirmed = if distance <= swapped_error {
            xsf
        } else {
            swapped.value
        };
        // Both branches carry the swapped series' cancellation estimate.
        (swapped.is_usable() && distance <= USABLE_ERROR).then_some(Cancelled {
            value: confirmed,
            ..swapped
        })
    };
    let preferred = if 4.0 * swapped.cancellation < series.cancellation {
        certified.or_else(checked).or(primary)
    } else {
        primary.or(certified).or_else(checked)
    };
    preferred.unwrap_or(Cancelled {
        value: C64::NAN,
        cancellation: f64::INFINITY,
    })
}

/// The Lopez-Temme series and its estimated cancellation, once a tail bound holds for a pair of
/// terms within `max_terms` terms, or `None` (always unless a, b > 0 and b < c)
fn lopez_temme_paired(a: f64, b: f64, c: f64, z: C64, max_terms: u64) -> Option<Cancelled> {
    if !(a > 0.0 && a.is_finite() && b > 0.0 && b < c && c.is_finite()) {
        return None;
    }
    let mut terms = lopez_temme_series_generator(a, b, c, z);
    // Unlike in xsf, bound both tails using decreasing absolute beta moments.
    // For odd moments, reflection gives a beta-weight difference of fixed sign.
    let w2 = (z / (z - 2.0)).norm_sqr();
    let upper = a.max(1.0);
    let ratio = |n: f64| w2 * ((upper + n) / (n + 1.0)) * ((upper + n + 1.0) / (n + 2.0));
    // The ratio does not increase with n, so no pair can stop if the last one cannot.
    if ratio((max_terms - 2) as f64) >= 1.0 {
        return None;
    }
    let (mut sum, mut abs_sum) = (C64::ZERO, 0.0);
    for n in (0..max_terms - 1).step_by(2) {
        let even = terms();
        let odd = terms();
        sum += even;
        sum += odd;
        // Unlike in xsf, skip Euclidean norms when the pair is too large to stop.
        // Two bounds √2 with rounding room; half-MAX keeps the norms finite.
        let pair_abs = even.l1_norm() + odd.l1_norm();
        abs_sum += pair_abs;
        let sum_abs = sum.l1_norm();
        if pair_abs.max(sum_abs) <= 0.5 * f64::MAX && pair_abs > 2.0 * HYP2F1_EPS * sum_abs {
            continue;
        }
        let last = even.norm() + odd.norm();
        let tol = sum.norm() * HYP2F1_EPS;
        if !last.is_finite() || !tol.is_finite() {
            return None;
        }
        if last < tol {
            let ratio = ratio(n as f64);
            if last * ratio < tol * (1.0 - ratio) {
                return Some(Cancelled {
                    value: sum,
                    cancellation: abs_sum / sum_abs,
                });
            }
        }
    }
    None
}

/// The parameters (p, q) of the Lopez-Temme series F(p, q; c; z) for F(a, b; c; z), its
/// prefactor, and the Euler transform prefactor if that applies
fn lopez_temme_form(a: f64, b: f64, c: f64, z: C64) -> (f64, f64, C64, Option<C64>) {
    /* This condition for applying Euler Transformation (DLMF 15.8.1)
     * was determined empirically to work better for this case than that
     * used in Zhang and Jin's implementation for |z| < 0.9,
     *  real(z) >= 0. */
    if (c - a <= a && c - b < b) || (c - a < a && c - b <= b) {
        let prefactor = (1.0 - z * 0.5).powf(a - c); // Lopez-Temme prefactor
        let euler = (1.0 - z).powf(c - a - b); // Euler transform prefactor.
        return (c - a, c - b, prefactor, Some(euler));
    }
    (a, b, (1.0 - z * 0.5).powf(-a), None) // Lopez-Temme prefactor.
}

/// F(a, b; c; z) in the Lopez-Temme region: the series in powers of z / (z - 2) of
/// Lopez and Temme \[5\].
/// Also report whether the selected value warrants a bounded endpoint check.
pub(super) fn hyp2f1_lopez_temme(a: f64, b: f64, c: f64, z: C64, z_abs: f64) -> (C64, bool) {
    let (p, q, prefactor, euler) = lopez_temme_form(a, b, c, z);
    let series = lopez_temme_series(p, q, c, z, None);
    let can_try_pfaff = || a < 0.0 && b < 0.0 && c < a + b && z_abs < 1.0;
    // Unlike in xsf, for c < 0, where this series is not continued analytically, use the
    // Pfaff transform in a negative upper parameter instead if this one is lossy and the
    // other cancels less and is accurate.
    let mut tried_bounded_pfaff = false;
    if c < 0.0 {
        if let Some(pfaff) = hyp2f1_pfaff_negative_retry(a, b, c, z, series) {
            return (pfaff.value, !pfaff.value.is_finite() || pfaff.exceeds_endpoint_tolerance());
        }
        // Unlike in xsf, try bounded Pfaff before reordering a severely lossy sum.
        // Its two negative upper parameters are outside the beta endpoint retry.
        if !series.is_accurate() && can_try_pfaff() {
            tried_bounded_pfaff = true;
            if let Some(pfaff) = hyp2f1_pfaff_small_negative(a, b, c, z) {
                return (pfaff, false);
            }
        }
    }
    let selected = if series.is_lossy() {
        lopez_temme_reordered(p, q, c, z, prefactor, series)
    } else {
        Cancelled {
            value: prefactor * series.value,
            ..series
        }
    };
    let value = euler.map_or(selected.value, |euler| euler * selected.value);
    // Unlike in xsf, continue the Maclaurin series analytically if this series cancels.
    // The original sum still decides whether to continue after reordering.
    let mut lossy = selected.exceeds_endpoint_tolerance();
    let value = if series.is_continued() {
        hyp2f1_continuation_estimate(a, b, c, z, value.into()).map_or(value, |f| {
            lossy = f.exceeds_endpoint_tolerance();
            f.value
        })
    } else {
        value
    };
    // Unlike in xsf, retry a nonfinite Lopez-Temme result, or one past the continuation threshold.
    if selected.is_continued() || !value.is_finite() {
        let value = hyp2f1_negative_c_retry(a, b, c, z, z_abs, value);
        // Unlike in xsf, try bounded Pfaff once if the connection leaves a nonfinite result.
        if !tried_bounded_pfaff && !value.is_finite() && can_try_pfaff() {
            return (hyp2f1_pfaff_small_negative(a, b, c, z).unwrap_or(value), false);
        }
        return (value, lossy || !value.is_finite());
    }
    (value, lossy)
}

/// F(a, b; c; z) from the Lopez-Temme series, if it cancels less than half as much as the 1/z
/// series lost to `cancellation` (the estimates use different norms) and its estimated summation
/// roundoff is below sqrt(EPSILON)
pub(super) fn hyp2f1_lopez_temme_retry(
    a: f64,
    b: f64,
    c: f64,
    z: C64,
    cancellation: f64,
) -> Option<Estimate> {
    let (p, q, prefactor, euler) = lopez_temme_form(a, b, c, z);
    // (not if a prefactor component is subnormal or zero, as the result would lose it)
    let normal = |f: C64| f.re.is_normal() && (f.im.is_normal() || z.is_real());
    if !normal(prefactor) || !euler.is_none_or(normal) {
        return None;
    }
    let paired = lopez_temme_paired(p, q, c, z, SERIES_RETRY_MAXITER)?;
    let result = prefactor * paired.value;
    let value = euler.map_or(result, |euler| euler * result);
    let accurate = 2.0 * paired.cancellation < cancellation && paired.is_accurate();
    (accurate && value.norm().is_normal()).then(|| Cancelled { value, ..paired }.into())
}
