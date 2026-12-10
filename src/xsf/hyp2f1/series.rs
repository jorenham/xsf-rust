//! Gauss series terms, stopping rules, and estimates of the omitted tail.

use super::estimate::{Cancelled, Estimate, cancellation};
use super::power::{self, ScaledC64};
use super::{HYP2F1_EPS, HYP2F1_MAXITER, SERIES_ROUNDOFF};
use crate::utils::{DENORM_MIN, pow2};
use crate::xsf::c64::C64;
use crate::xsf::cephes::hyp2f1::max_term_root;
use crate::xsf::tools::{self, series_eval_fixed_length};
use core::ops::{Add, Div, Mul, Range};

/// `tools::series_eval` with the tolerance and term limit of hyp2f1
pub(super) fn series_eval(g: impl FnMut() -> C64) -> C64 {
    tools::series_eval(g, C64::ZERO, HYP2F1_EPS, HYP2F1_MAXITER)
}

// Unlike in xsf, also accept double-double parameters to retain pole offsets in the term ratios.
pub(super) fn hypergeometric_series_generator<T>(a: T, b: T, c: T, z: C64) -> impl FnMut() -> C64
where
    T: Copy + core::ops::Add<f64, Output: Into<f64>>,
{
    /* Maclaurin series for hyp2f1.
     *
     * Series is convergent for |z| < 1 but is only practical for numerical
     * computation when |z| < 0.9.
     */
    let mut term = C64::ONE;
    let mut k: u64 = 0;
    move || {
        let output = term;
        term = next_term(term, [a, b, c], k as f64, z);
        k += 1;
        output
    }
}

/// The term k + 1 of the Maclaurin series (DLMF 15.2.1) from its term k
fn next_term<T, M>(term: M, [a, b, c]: [T; 3], k: f64, z: C64) -> M
where
    T: Copy + Add<f64, Output: Into<f64>>,
    M: Mul<f64, Output = M> + Div<f64, Output = M> + Mul<C64, Output = M>,
{
    term * (a + k).into() * (b + k).into() / ((k + 1.0) * (c + k).into()) * z
}

/// `series_eval` of the generator, and its estimated cancellation sum(|term|) / |sum|
pub(super) fn series_eval_cancellation(g: impl FnMut() -> C64) -> Cancelled {
    series_eval_cancellation_to(g, HYP2F1_EPS)
}

// Unlike in xsf, bound the sum norm before evaluating it.
#[inline]
pub(super) fn series_term_small(term_norm: f64, sum: C64, tol: f64) -> bool {
    term_norm < series_stop_bound(sum, tol) && term_norm < sum.norm() * tol
}

#[inline]
fn series_stop_bound(sum: C64, tol: f64) -> f64 {
    // |sum| ≤ √2 * linf_norm(sum), so 4 * linf_norm(sum) also covers the factor-of-two
    // hypot allowance.
    (4.0 * sum.linf_norm()) * tol
}

/// `series_eval_cancellation` to the relative tolerance `tol`
pub(super) fn series_eval_cancellation_to(mut g: impl FnMut() -> C64, tol: f64) -> Cancelled {
    let (mut value, mut abs_sum) = (C64::ZERO, 0.0);
    for _ in 0..HYP2F1_MAXITER {
        let term = g();
        let term_norm = term.norm();
        abs_sum += term_norm;
        value += term;
        if series_term_small(term_norm, value, tol) {
            return Cancelled {
                value,
                cancellation: cancellation(abs_sum, value),
            };
        }
    }
    Cancelled {
        value: C64::NAN,
        cancellation: f64::INFINITY,
    }
}

/// Maclaurin comparison for the near-one expansion, with an early rejection bound.
pub(super) fn series_eval_maclaurin_retry(a: f64, b: f64, c: f64, z: C64, limit: f64) -> Cancelled {
    let mut g = hypergeometric_series_generator(a, b, c, z);
    let cap = HYP2F1_MAXITER as f64;
    let radius = z.norm_sqr().sqrt();
    // Assume repeatable hypot results with 0 <= hypot(v) <= 2 * |v| for the vectors bounded here.
    // The growth test also needs hypot(v) >= |v| / 2 when |v| >= floor.
    // The radius check keeps the exact norm strictly between one half and two.
    // The [0.75, 1.25] window leaves rounding slack and ensures upper >= 0.75.
    let can_bound =
        [a, b, c].iter().all(|x| x.abs() <= cap) && c > 0.0 && (0.75..=1.25).contains(&radius);
    if !can_bound {
        return series_eval_cancellation(g);
    }

    let (mut sum, mut abs_sum) = (C64::ZERO, 0.0);
    for n in 1..=HYP2F1_MAXITER {
        let term = g();
        let term_norm = term.norm();
        abs_sum += term_norm;
        sum += term;
        if series_term_small(term_norm, sum, HYP2F1_EPS) {
            return Cancelled {
                value: sum,
                cancellation: cancellation(abs_sum, sum),
            };
        }
        if (n.is_power_of_two() || n % 32 == 0)
            && maclaurin_retry_cannot_win([a, b, c], radius, n, term, sum, abs_sum, limit)
        {
            break;
        }
    }
    Cancelled {
        value: C64::NAN,
        cancellation: f64::INFINITY,
    }
}

/// Whether all remaining Maclaurin terms either lose the cancellation comparison or fail to stop.
fn maclaurin_retry_cannot_win(
    [a, b, c]: [f64; 3],
    radius: f64,
    n: u64,
    term: C64,
    sum: C64,
    abs_sum: f64,
    limit: f64,
) -> bool {
    let k = (n - 1) as f64;
    let (ak, bk) = (a + k, b + k);
    if !(k >= 1.0 && ak > 1.0 && bk > 1.0) {
        return false;
    }
    // Leave room for both upper factors, the complex multiply, and the sum of all terms.
    // Twice the cap bounds each shifted factor. Use a power of two for exact scaling.
    let scale = (2 * HYP2F1_MAXITER).next_power_of_two() as f64;
    // The denominator can shrink a term by scale^2.
    let floor = f64::MIN_POSITIVE * scale * scale;
    // Two products with coordinates below 2 cost a factor of 4. The extra scale covers the
    // sum and roundoff.
    let safe = f64::MAX / (4.0 * scale * scale * scale);
    let (term_upper, sum_upper) = (term.l1_norm().next_up(), sum.l1_norm().next_up());
    if !(term_upper <= safe && sum_upper <= safe) {
        return false;
    }

    // Each positive linear ratio stays between its current value and one. The padding bounds
    // rounding in the ratios and in one generator update, with a floor for underflow.
    let (ra, rb) = (ak / n as f64, bk / (c + k));
    // 64 * EPSILON = 128u covers <16u in the ratios, <40u in the update, and the padding roundoff.
    let pad = 64.0 * f64::EPSILON;
    let upper = radius * ra.max(1.0) * rb.max(1.0) * (1.0 + pad);
    let pending = (HYP2F1_MAXITER - n) as f64;
    if upper < 1.0 {
        // With upper >= 0.75, 1 - upper is exact by Sterbenz's lemma.
        let length = pending.min((upper / (1.0 - upper)).next_up());
        let tail = (term_upper.max(floor) * length).next_up();
        let tail = (tail + pending * floor).next_up();
        // The accumulated mass can only increase, while the rounded sum norm is bounded by
        // twice the magnitude bound, including the rounding of the remaining additions.
        // The factor of two covers hypot.
        let bound = 2.0 * ((sum_upper + tail).next_up() * (1.0 + pending * f64::EPSILON)).next_up();
        return abs_sum / bound >= limit;
    }

    let lower = radius * ra.min(1.0) * rb.min(1.0) * (1.0 - pad);
    let term_lower = term.linf_norm();
    if !(lower >= 1.0 && upper <= 2.0 && term_lower >= floor) {
        return false;
    }
    // All later terms must stay finite and at least as large as their predecessors.
    // Since ln(2) > 1/2, 2^ceil(2 m (upper - 1)) bounds upper^m.
    let exponent = (2.0 * ((upper - 1.0) * pending).next_up()).ceil();
    if exponent >= f64::from(f64::MAX_EXP) || (term_upper * pow2(exponent as i32)).next_up() > safe
    {
        return false;
    }
    // At a later stop test, the current term bounds those added since the check.
    // The factor of eight allows a factor of two each for
    // sum roundoff and for the upper sum and lower term norms in the stopping test.
    let relative_sum = ((sum_upper / term_lower).next_up() + pending).next_up();
    (8.0 * HYP2F1_EPS) * relative_sum < 1.0
}

/// `series_eval_cancellation_to`, but with sum((k + 1) |term k| + |partial sum k|) for the terms
/// k = 0, 1, ... in the cancellation, which also counts the roundings of the term ratios, of the
/// series argument in them, and of the partial sums, and where only a small term k >= `first` ends
/// the sum. Also returns that index.
pub(super) fn series_eval_conditioned(
    mut g: impl FnMut() -> C64,
    tol: f64,
    first: f64,
) -> (Cancelled, f64) {
    let (mut sum, mut bound) = (C64::ZERO, 0.0);
    for n in 1..=HYP2F1_MAXITER {
        let term = g();
        sum += term;
        let (term_norm, sum_norm) = (term.norm(), sum.norm());
        bound += n as f64 * term_norm + sum_norm;
        if term_norm < sum_norm * tol && (n - 1) as f64 >= first {
            return (
                Cancelled {
                    value: sum,
                    cancellation: cancellation(bound, sum),
                },
                (n - 1) as f64,
            );
        }
    }
    (
        Cancelled {
            value: C64::NAN,
            cancellation: f64::INFINITY,
        },
        f64::INFINITY,
    )
}

/// |term|, by its cheaper squared norm where that is accurate
#[inline]
pub(super) fn cancellation_norm(term: C64) -> f64 {
    let square = term.norm_sqr();
    // A subnormal square of the smaller component has negligible error above this floor.
    if (f64::MIN_POSITIVE / f64::EPSILON..=f64::MAX).contains(&square) {
        square.sqrt()
    } else {
        term.norm()
    }
}

/// The parameters `[α, β, γ]` of two Gauss series F(α, β; γ; w) (DLMF 15.2.1), and |w| < 1
type Regrowth = ([[f64; 3]; 2], f64);

/// The bounds `[zero, root]` past which the terms of all series decrease: k > zero and
/// k - 1 >= root, unless root is NaN
pub(super) fn growth_bounds<const N: usize>((params, w_abs): ([[f64; 3]; N], f64)) -> [f64; 2] {
    // f64::max skips the NaN root of a negative discriminant.
    params
        .into_iter()
        .fold([0.0, f64::NAN], |[zero, root], [alpha, beta, gamma]| {
            let zero = zero.max(-alpha).max(-beta).max(-gamma);
            [zero, root.max(max_term_root(alpha, beta, gamma, w_abs))]
        })
}

/// A bound on the sum of the norms of the terms after the terms k of both series
//
// 1 + |x - y| / |k + y| bounds each factor |k + x| / |k + y| of the later term ratios.
fn tail_bound((params, w_abs): Regrowth, k: u64, terms: [C64; 2]) -> f64 {
    term_tail_bound(params[0], w_abs, k, terms[0]) + term_tail_bound(params[1], w_abs, k, terms[1])
}

pub(super) fn term_tail_bound(
    [alpha, beta, gamma]: [f64; 3],
    w_abs: f64,
    k: u64,
    term: C64,
) -> f64 {
    let k = k as f64;
    let factor = |x: f64, y: f64| 1.0 + (x - y).abs() / (k + y).max((y - y.round()).abs());
    let paired = factor(alpha, 1.0) * factor(beta, gamma);
    let ratio = w_abs * paired.min(factor(alpha, gamma) * factor(beta, 1.0));
    // (infinite or NaN unless the ratio is below 1)
    term.norm() * ratio / (1.0 - ratio).max(0.0)
}

/// How `series_eval_pairs` ended: at its last small term, at an earlier one (with its own sum and
/// cancellation), or at the term limit
pub(super) enum SumEnd {
    Converged,
    Early(Cancelled),
    Exhausted,
}

/// `series_eval_cancellation` of the sums of the pairs of terms, with both norms in the
/// cancellation if `pairs`, ended by a small term past the growth in `regrowth` or by a first one
/// that bounds a negligible tail. Keep an earlier small sum if the later terms change it by at
/// most twice their roundoff, else also return the recurrence roundoff (k + 1) eps sum(|term|).
/// On exhaustion, flagged, return the earlier sum or NaN.
#[inline]
pub(super) fn series_eval_pairs(
    mut g: impl FnMut() -> (C64, C64),
    pairs: bool,
    regrowth: Option<Regrowth>,
) -> (Cancelled, f64, SumEnd) {
    let [zero, root] = regrowth.map_or([f64::NEG_INFINITY, f64::NAN], growth_bounds);
    let (mut sum, mut abs_sum, mut early) = (C64::ZERO, 0.0, None::<Cancelled>);
    for k in 0..HYP2F1_MAXITER {
        let (first, second) = g();
        let term = first + second;
        sum += term;
        // Unlike in xsf, estimate cancellation from the term norms.
        let norm_estimate = cancellation_norm(term);
        abs_sum += if pairs {
            cancellation_norm(first) + cancellation_norm(second)
        } else {
            norm_estimate
        };
        // Assume hypot is at least half the estimated norm.
        if 0.5 * norm_estimate < series_stop_bound(sum, HYP2F1_EPS)
            && series_term_small(term.norm(), sum, HYP2F1_EPS)
        {
            let mut result = Cancelled {
                value: sum,
                cancellation: cancellation(abs_sum, sum),
            };
            // Unlike in xsf, sum past a small term while later terms can grow again.
            let bounded = |r| series_term_small(tail_bound(r, k, [first, second]), sum, HYP2F1_EPS);
            let past_growth = k as f64 > zero && (root.is_nan() || k as f64 - 1.0 >= root);
            if past_growth || (early.is_none() && regrowth.is_some_and(bounded)) {
                let Some(early) = early else {
                    return (result, 0.0, SumEnd::Converged);
                };
                let roundoff = f64::EPSILON * abs_sum;
                if (sum - early.value).norm() > 2.0 * roundoff {
                    return (result, (k + 1) as f64 * roundoff, SumEnd::Converged);
                }
                result.value = early.value;
                return (result, 0.0, SumEnd::Early(early));
            }
            early.get_or_insert(result);
        }
    }
    let result = early.unwrap_or(Cancelled {
        value: C64::NAN,
        cancellation: f64::INFINITY,
    });
    (result, 0.0, SumEnd::Exhausted)
}

/// `series_eval_cancellation`, and the estimated relative size of the omitted tail, a geometric
/// series in the ratio of the last two terms
pub(super) fn series_eval_tail(mut g: impl FnMut() -> C64) -> (Cancelled, f64) {
    let (mut previous, mut last) = (0.0, 0.0);
    let series = series_eval_cancellation(|| {
        let term = g();
        (previous, last) = (last, term.norm());
        term
    });
    (series, geometric_tail(last, last / previous) / series.value.norm())
}

// Bound the omitted tail using a bound on every ratio past the last term k.
pub(super) fn series_eval_bounded(
    mut g: impl FnMut() -> C64,
    ratio_bound: impl FnOnce(f64) -> f64,
) -> (Cancelled, f64) {
    let (mut last, mut k) = (0.0, -1.0);
    let mut series = series_eval_cancellation(|| {
        let term = g();
        last = term.norm();
        k += 1.0;
        term
    });
    series.cancellation *= SERIES_ROUNDOFF * (k + 1.0);
    (series, geometric_tail(last, ratio_bound(k)) / series.value.norm())
}

/// The sum of the terms after `last` of a geometric series in `ratio`, or infinity unless that is
/// below one
pub(super) fn geometric_tail(last: f64, ratio: f64) -> f64 {
    if ratio < 1.0 {
        let product = last * ratio;
        if product < f64::MIN_POSITIVE && last > 0.0 && ratio > 0.0 {
            // Round outward before division can magnify a subnormal product's rounding error.
            return (product.next_up() / (1.0 - ratio).next_down()).next_up();
        }
        product / (1.0 - ratio)
    } else {
        f64::INFINITY
    }
}

/// `series_eval_cancellation`, but converged only after three successive small terms
/// and when the generator allows stopping
//
// One term of the limit or paired series can vanish with its logarithmic coefficient.
pub(super) fn series_eval_settled<T: Copy + Default + Into<C64> + Add<Output = T>>(
    limit: u64,
    mut g: impl FnMut(f64) -> (T, bool),
) -> Cancelled {
    let (mut sum, mut abs_sum, mut small) = (T::default(), 0.0, 0);
    for k in 0..limit {
        let (term, can_stop) = g(k as f64);
        sum = sum + term;
        let (sum, term) = (sum.into(), term.into());
        abs_sum += term.norm();
        // (a NaN sum never settles)
        if sum.norm().is_nan() {
            break;
        }
        small = if term.norm() < sum.norm() * HYP2F1_EPS {
            small + 1
        } else {
            0
        };
        if small >= 3 && can_stop {
            return Cancelled {
                value: sum,
                cancellation: cancellation(abs_sum, sum),
            };
        }
    }
    Cancelled {
        value: C64::NAN,
        cancellation: f64::INFINITY,
    }
}

pub(super) const HYP2F1_MAX_FIXED_TERMS: u64 = 1 << 20;

/// `series_eval_fixed_length`, or NaN if that would sum more than `HYP2F1_MAX_FIXED_TERMS` terms
//
// Unlike in xsf (scipy/xsf#388), cap num_terms.
pub(super) fn series_eval_finite(g: impl FnMut() -> C64, num_terms: u64) -> C64 {
    if num_terms > HYP2F1_MAX_FIXED_TERMS {
        return C64::NAN;
    }
    series_eval_fixed_length(g, C64::ZERO, num_terms)
}

/// The generator, adding the norm of its k-th term (from 1) times k to `abs_sum`
pub(super) fn weighted<'s>(
    mut g: impl FnMut() -> C64 + 's,
    abs_sum: &'s mut f64,
) -> impl FnMut() -> C64 + 's {
    let mut k = 0.0;
    move || {
        let term = g();
        k += 1.0;
        *abs_sum += k * term.norm();
        term
    }
}

/// (1 - z)^(-e) F(p, q; c; x) if resolved, with the relative error `rounding` of later terms
pub(super) fn gauss_form(
    [p, q, c]: [f64; 3],
    z: C64,
    x: C64,
    e: f64,
    rounding: f64,
) -> Option<Estimate> {
    let x_abs = x.norm();
    let [zero, root] = growth_bounds(([[p, q, c]], x_abs));
    let first = zero.max(root) + 1.0;
    if !(x_abs < 1.0 && first < HYP2F1_MAXITER as f64) {
        return None;
    }
    let series = gauss_series_conditioned(p, q, c, x, HYP2F1_EPS, first)?;
    let value = power::pow_1mz(z, -e) * series.value;
    // A subnormal power or product has an absolute rounding error up to DENORM_MIN.
    let error = (f64::EPSILON * series.cancellation + rounding) * value.norm()
        + DENORM_MIN * (series.value.norm() + 1.0);
    let estimate = Estimate { value, error };
    estimate.resolved().then_some(estimate)
}

/// `series_eval_conditioned` of the Gauss series F(p, q; c; x), unless a product that gives one
/// of its terms before `first` underflows
pub(super) fn gauss_series_conditioned(
    p: f64,
    q: f64,
    c: f64,
    x: C64,
    tol: f64,
    first: f64,
) -> Option<Cancelled> {
    let mut generator = hypergeometric_series_generator(p, q, c, x);
    let (mut k, mut underflow) = (0.0, false);
    let terms = || {
        let term = generator();
        // (a lower bound of the partial products that give the next term)
        let smallest = term.norm() * (p + k).abs().min(1.0) * (q + k).abs().min(1.0);
        underflow |= k < first && !(smallest >= f64::MIN_POSITIVE);
        k += 1.0;
        term
    };
    let (series, _) = series_eval_conditioned(terms, tol, first);
    (!underflow).then_some(series)
}

/// The magnitudes that leave half the exponent range for another factor
pub(super) const HALF_EXPONENT_RANGE: Range<f64> = pow2(f64::MIN_EXP / 2)..pow2(f64::MAX_EXP / 2);

/// `factor` times the terms of `hypergeometric_series_generator`, but with a separate scale, so
/// that the terms can underflow and grow again, or with `UNDERFLOW_ONLY`, only until a rescaling
/// gives the scale a positive exponent
pub(super) fn scaled_series_generator<const UNDERFLOW_ONLY: bool, T, F>(
    params: [T; 3],
    w: C64,
    factor: F,
) -> impl FnMut() -> C64
where
    T: Copy + Add<f64, Output: Into<f64>>,
    F: Copy + Mul<C64, Output = C64>,
    ScaledC64: Mul<F, Output = ScaledC64>,
{
    let (mut term, mut k) = (ScaledC64::ONE, 0.0);
    move || {
        let output = if term.exponent == 0.0 {
            factor * term.mantissa
        } else {
            (term * factor).to_c64()
        };
        let next = |term: ScaledC64| ScaledC64 {
            mantissa: next_term(term.mantissa, params, k, w),
            ..term
        };
        // Unlike in xsf, rescale past half the exponent range, and redo the update that left it,
        // or with `UNDERFLOW_ONLY`, only below it or while rescaled.
        let plain = next(term);
        let norm = plain.mantissa.linf_norm();
        let Range { start, end } = HALF_EXPONENT_RANGE;
        term = if norm >= start && (norm < end || UNDERFLOW_ONLY && term.exponent == 0.0) {
            plain
        } else {
            let scaled = next_term(term, params, k, w).normalized();
            if UNDERFLOW_ONLY && scaled.exponent > 0.0 {
                scaled.to_c64().into()
            } else {
                scaled
            }
        };
        k += 1.0;
        output
    }
}

#[cfg(test)]
mod tests {
    use super::super::power::ldexp_sat;
    use super::*;
    use crate::utils::DENORM_MIN;
    use crate::xsf::c64::c64;
    use crate::xsf::cephes::dd_real::DoubleDouble as Dd;

    #[test]
    fn scaled_series_generator_range() {
        for ([p, q, r], term) in
            [([300, 300, 99], 999), ([350, 350, 240], 917), ([-1074, 600, 60], 3)]
        {
            let params = [p, q, r].map(|n| Dd::new(ldexp_sat(1.0, n.into())));
            let mut terms = scaled_series_generator::<false, _, _>(params, c64(0.5, 0.0), 1.0);
            let [_, _, last] = [(); 3].map(|()| terms());
            assert_eq!(last, c64(pow2(term), 0.0));
        }
        let params = [300, 300, 80].map(|n| Dd::new(pow2(n)));
        let mut terms = scaled_series_generator::<false, _, _>(params, c64(0.5, DENORM_MIN), 1.0);
        let [_, term] = [(); 2].map(|()| terms());
        assert_eq!(term, c64(pow2(519), pow2(-554)));
    }
}
