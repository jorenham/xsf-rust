//! López-Temme series for evaluating 2F1 near exp(±iπ/3).

use super::estimate::{CONFIRM_BAND, CONTINUED_ROUNDOFF, USABLE_ERROR};
use super::gamma_ratio::pole_rounding;
use super::power::pfaff_power;
use super::series::{hypergeometric_series_generator, series_eval};
use super::{
    C64, Cancelled, HYP2F1_EPS, HYP2F1_MAXITER, SERIES_RETRY_MAXITER, c64, continuation, near_one,
    negative_c, pfaff,
};
use crate::xsf::cephes::dd_real::frexp_f64;
use crate::xsf::cephes::hyp2f1::HYP2F1_ETHRESH;
use crate::xsf::complex::Num;

pub(super) fn lopez_temme_series_generator(a: f64, b: f64, c: f64, z: C64) -> impl FnMut() -> C64 {
    lopez_temme_terms([a, b, c], z, a, 1.0 - 2.0 * b / c)
}

fn lopez_temme_terms([a, b, c]: [f64; 3], z: C64, first: f64, mut phi: f64) -> impl FnMut() -> C64 {
    // The López-Temme series [5] converges throughout Re z < 1.
    let mut n: u64 = 0;
    let mut phi_previous = 1.0;
    let denominator = z - 2.0;
    let mut weight = z * first / denominator;
    move || {
        if n == 0 {
            n += 1;
            return C64::ONE;
        }
        if n > 1 {
            let n1 = (n - 1) as f64;
            (phi_previous, phi) = (phi, (n1 * phi_previous - (2.0 * b - c) * phi) / (c + n1));
            weight = weight * z / denominator * ((a + n1) / n as f64);
        }
        n += 1;
        weight * phi
    }
}

/// `series_eval_cancellation` of a series whose ratio of terms `n + 1` and `n` divides by `c + n`
///
/// A `retry` gives the term magnitudes that make it NaN. The `bool` is whether the terms left out
/// by a stop for c < 0 may add more than the retries ignore.
//
// Unlike in xsf, stop only after two successive terms are small relative to the sum and the
// nearest denominator ahead, since the terms of one parity can be small and a small denominator can
// grow them again. A retry can replace a NaN, so it waits until all denominators ahead are positive
// and the last pair plus its geometric tail is small. Without a `retry`, a sum for c < 0 goes on as
// one, to see whether the later terms stay small. The longer sum can cancel or overflow, so the
// value stays that of the first stop.
fn series_eval_lopez_temme(
    mut g: impl FnMut() -> C64,
    c: f64,
    mut retry: Option<f64>,
) -> (Cancelled, bool) {
    let mut early = None;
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
            None => super::integer_distance(c),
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
            if retry.is_some() || c >= 0.0 {
                return (early.unwrap_or(Cancelled::from_sum(sum, abs_sum)), false);
            }
            early = Some(Cancelled::from_sum(sum, abs_sum));
            retry = Some(CONFIRM_BAND * HYP2F1_ETHRESH * sum.norm());
            abs_sum = 0.0;
        }
        (previous, older_pair, last_pair) = (magnitude, last_pair, pair);
    }
    early.map_or((Cancelled::FAILED, false), |series| (series, true))
}

fn lopez_temme_series(a: f64, b: f64, c: f64, z: C64, retry: Option<f64>) -> (Cancelled, bool) {
    // Unlike in xsf, sum the even series (DLMF 15.8.13) when c = 2b. The odd
    // terms vanish, so the single-term rule would stop at the first one.
    let even = (c.is_finite() && c == 2.0 * b).then(|| {
        let w = z / (2.0 - z);
        let half_a = 0.5 * a;
        let terms = hypergeometric_series_generator([half_a, half_a + 0.5, b + 0.5], w * w);
        series_eval_lopez_temme(terms, b + 0.5, retry)
    });
    // Large negative powers after the Euler transform can still cancel, so
    // prefer the paired sum for a symmetric positive beta weight.
    if let Some(even) = even
        && even.0.cancellation <= 16.0
    {
        return even;
    }
    // Unlike in xsf, keep the even sum if the paired sum fails, or else restart term by term.
    lopez_temme_paired(a, b, c, z, HYP2F1_MAXITER)
        .map(|series| (series, false))
        .or(even)
        .unwrap_or_else(|| {
            series_eval_lopez_temme(lopez_temme_series_generator(a, b, c, z), c, retry)
        })
}

/// `prefactor` times the Lopez-Temme series of `p, q, c, z`, re-summed more accurately when the
/// sum `series` loses precision, or NaN
//
// Unlike in xsf, if the series loses more than HYP2F1_EPS to cancellation, also sum it with the
// upper parameters swapped, and prefer that if it cancels 4 times less. Take the preferred finite
// order with a small estimated error, smaller if swapped since that can replace a NaN, or a swapped
// sum that checks xsf's, or else NaN.
fn lopez_temme_reordered(
    [p, q, c]: [f64; 3],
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
    let (swapped_series, _) = lopez_temme_series(q, p, c, z, Some(limit));
    let swapped = swapped_series.times((1.0 - z * 0.5).powf(-q));
    let swapped_error = swapped.relative_roundoff();
    let primary = series.times(prefactor);
    let primary = (primary.is_usable() && primary.value.is_finite()).then_some(primary);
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
    preferred.unwrap_or(Cancelled::FAILED)
}

/// The Lopez-Temme series and its estimated cancellation, once a tail bound holds for a pair of
/// terms within `max_terms` terms, or `None` (always unless a, b > 0 and b < c)
fn lopez_temme_paired(a: f64, b: f64, c: f64, z: C64, max_terms: u64) -> Option<Cancelled> {
    if !super::positive_beta_parameters(a, b, c) {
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

/// F = (1 - z / 2)^(-p) (1 + T), the Lopez-Temme tail T \[5\] summed relative to itself, with Im F
/// continued from the real axis where T loses it
pub(super) fn lopez_temme_minus_one(params @ [a, b, c]: [f64; 3], z: C64) -> Option<C64> {
    let [p, q] = if b.abs() < a.abs() { [b, a] } else { [a, b] };
    // At coincident poles, division by c + n amplifies cancellation in phi [5]. Near c = 2q the odd
    // moments share the factor c - 2q, which we can form before division.
    if pole_rounding(c).min(pole_rounding(q)) > CONTINUED_ROUNDOFF && c.round() != 2.0 * q.round() {
        return None;
    }
    // Scale the first weight to avoid underflow. Skipping the unit term shifts c by one.
    let (first, exponent) = frexp_f64(p);
    let mut terms = lopez_temme_terms([p, q, c], z, first, (c - 2.0 * q) / c);
    let unit = terms();
    let (tail, _) = series_eval_lopez_temme(terms, c + 1.0, Some(f64::INFINITY));
    let t = tail.value.ldexp(exponent);
    let sum = unit + t;
    let prefactor = (1.0 - z * 0.5).powf(-p);
    let value = prefactor * sum;
    // Keep the bounded Pfaff retry (DLMF 15.8.1) and estimate roundoff in Im F after rotation.
    let retry = tail.is_continued() && can_try_pfaff(params, z.norm());
    let mass = tail.cancellation * t.norm();
    let roundoff = mass * prefactor.norm();
    let im = Cancelled::from_sum(value.im.into(), roundoff);
    let usable = mass <= sum.norm() && im.is_accurate() && !retry;
    // Unlike in xsf, continue Im F from the real axis if the tail loses it, and keep Re F from the
    // tail, or else from the full series, unless that is lossy.
    let continued = im
        .is_continued()
        .then(|| continuation::small_upper(params, z));
    let Some(f) = continued.flatten() else {
        return usable.then_some(value);
    };
    let (old, lossy) = if usable {
        (value, Cancelled::from_sum(value.re.into(), roundoff).is_continued())
    } else {
        let (value, error, _) = hyp2f1_lopez_temme(params, z, z.norm());
        (value, error > HYP2F1_ETHRESH)
    };
    let keep = !lossy && old.re.is_finite();
    Some(if keep { c64(old.re, f.im) } else { f })
}

/// Whether `negative_c::bounded_pfaff` applies: two negative upper parameters, outside the beta
/// endpoint retry
fn can_try_pfaff([a, b, c]: [f64; 3], z_abs: f64) -> bool {
    a < 0.0 && b < 0.0 && c < a + b && z_abs < 1.0
}

/// The parameters (p, q) of the Lopez-Temme series F(p, q; c; z) for F(a, b; c; z), its
/// prefactor, and the Euler transform prefactor if that applies
fn lopez_temme_form(a: f64, b: f64, c: f64, z: C64) -> (f64, f64, C64, Option<C64>) {
    // Empirical Euler criterion for this region, including a tie in either upper parameter.
    let (p, q) = (c - a, c - b);
    if p <= a && q <= b && (p < a || q < b) {
        let prefactor = (1.0 - z * 0.5).powf(a - c);
        let euler = (1.0 - z).powf(c - a - b);
        return (p, q, prefactor, Some(euler));
    }
    (a, b, (1.0 - z * 0.5).powf(-a), None)
}

/// Whether `value` agrees with the Pfaff transform of `negative_c::large_c`
//
// (c - b is exact for c <= b <= c / 2)
fn matches_large_c([a, b, c]: [f64; 3], z: C64, value: C64) -> bool {
    c <= b
        && b <= 0.5 * c
        && negative_c::large_c([a, c - b, c], z / (z - 1.0), true).is_some_and(|f| {
            (pfaff_power(a, z) * f.value - value).norm() <= HYP2F1_EPS * value.norm()
        })
}

/// López-Temme's series in z / (z - 2) \[5\] and its estimated relative error.
pub(super) fn hyp2f1_lopez_temme(
    params @ [a, b, c]: [f64; 3],
    z: C64,
    z_abs: f64,
) -> (C64, f64, bool) {
    let loss = |f: C64, error| if f.is_finite() { error } else { f64::INFINITY };
    let (p, q, prefactor, euler) = lopez_temme_form(a, b, c, z);
    let (series, cut) = lopez_temme_series(p, q, c, z, None);
    // Unlike in xsf, for c < 0, where this series is not continued analytically, use the
    // Pfaff transform in a negative upper parameter instead if this one is lossy and the
    // other cancels less and is accurate.
    if c < 0.0
        && let Some(pfaff) = pfaff::retry_negative_upper(params, z, series)
    {
        return (pfaff.value, loss(pfaff.value, pfaff.relative_roundoff()), false);
    }
    // Unlike in xsf, try bounded Pfaff before reordering a severely lossy sum.
    if can_try_pfaff(params, z_abs)
        && !series.is_accurate()
        && let Some(pfaff) = negative_c::bounded_pfaff(params, z)
    {
        return (pfaff, 0.0, false);
    }
    let selected = if series.is_lossy() {
        lopez_temme_reordered([p, q, c], z, prefactor, series)
    } else {
        series.times(prefactor)
    };
    let value = euler.map_or(selected.value, |euler| euler * selected.value);
    // (a selected swapped sum went past all poles)
    let accurate =
        selected.relative_roundoff() * value.norm() < HYP2F1_ETHRESH * value.min_component_abs();
    let whole = selected.cancellation < series.cancellation;
    let cut = cut && !(accurate && (whole || matches_large_c(params, z, value)));
    // Unlike in xsf, continue the Maclaurin series analytically if this series cancels.
    // The original sum still decides whether to continue after reordering.
    let (value, error) = if series.is_continued()
        && let Some(check) = continuation::check(params, z, value.into())
    {
        (check.value, check.error / check.value.linf_norm())
    } else {
        (value, selected.relative_roundoff())
    };
    // Unlike in xsf, retry a nonfinite Lopez-Temme result, or one past the continuation threshold.
    if selected.is_continued() || !value.is_finite() {
        // Unlike in xsf, check exact zero balance outside the Gauss disk.
        if z_abs >= 1.0
            && let Some(check) = near_one::zero_balance_check(params, z, value)
        {
            return (check, 0.0, false);
        }
        let value = negative_c::retry_connection(params, z, z_abs, value);
        return (value, loss(value, error), cut);
    }
    (value, error, cut)
}

/// F(a, b; c; z) from the Lopez-Temme series, if it cancels less than half as much as the 1/z
/// series lost to `cancellation` (the estimates use different norms) and its estimated summation
/// roundoff is below sqrt(EPSILON)
pub(super) fn retry([a, b, c]: [f64; 3], z: C64, cancellation: f64) -> Option<Cancelled> {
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
    (accurate && value.norm().is_normal()).then_some(Cancelled { value, ..paired })
}
