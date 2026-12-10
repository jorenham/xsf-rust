//! The connection at 1 − z (DLMF 15.8.4), including its logarithmic limit.

use super::continuation::hyp2f1_continuation_estimate;
use super::estimate::{
    Bounded, CONTINUED_ROUNDOFF, Cancelled, Estimate, USABLE_ERROR, cancellation,
    keep_close_component, separated,
};
use super::gamma_ratio::{four_gammas, four_gammas_estimate, in_direct_gamma_range, pole_rounding};
use super::negative_c::hyp2f1_negative_c_retry;
use super::paired::{TailBound, digamma_integral, hyp2f1_paired, paired_log_ratio};
use super::power::{ScaledC64, inverse_rounding_loss, ldexp_sat};
use super::series::{
    HALF_EXPONENT_RANGE, geometric_tail, growth_bounds, hypergeometric_series_generator,
    scaled_series_generator, series_eval, series_eval_cancellation, series_eval_conditioned,
    series_eval_finite, series_eval_maclaurin_retry, series_eval_pairs, series_eval_settled,
    weighted,
};
use super::{
    HYP2F1_EPS, HYP2F1_MAXITER, OUTWARD, SERIES_RETRY_MAXITER, SERIES_ROUNDOFF, beta_endpoints,
    power,
};
use crate::ext::{Scaled, fold_exp, mul_gamma_ratio};
use crate::utils::{EPSILON_SQ, neg_one_pow, pow2};
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::hyp2f1::HYP2F1_ETHRESH;
use crate::xsf::cephes::{gamma, poch, rgamma};
use crate::xsf::complex::cpow_integral;
use crate::xsf::specfun::ComplexDd;
use crate::xsf::tools::Real;
use crate::{cospi, digamma, sinpi};
use core::f64::consts::PI;
use core::iter;
use core::ops::{Add, Mul};

fn hyp2f1_transform1_generator(a: f64, b: f64, c: f64, z: C64) -> impl FnMut() -> (C64, C64) {
    /* 1 -z transformation of standard series.*/
    let factor1 = c64(four_gammas(c, c - a - b, c - a, c - b), 0.0);
    let factor2 = (1.0 - z).powf(c - a - b) * four_gammas(c, a + b - c, a, b);
    let mut generator1 = hypergeometric_series_generator(a, b, a + b - c + 1.0, 1.0 - z);
    let mut generator2 = hypergeometric_series_generator(c - a, c - b, c - a - b + 1.0, 1.0 - z);
    move || (factor1 * generator1(), factor2 * generator2())
}

// Unlike in xsf, each term comes with its factor and digammas, for the roundoff bound.
fn hyp2f1_transform1_limit_series_generator<T: Real, Z: Copy + Mul<Output = Z>>(
    [a, b, m]: [f64; 3],
    w: C64,
    complex: impl Fn(T, T) -> Z,
) -> (impl FnMut() -> (Z, Z, [f64; 4]), [f64; 2], C64) {
    let psi = [a, b, 1.0 + m, 1.0].map(digamma);
    let [mut d1, mut d2, mut d3, mut d4] = psi.map(T::from_f64);
    let [a, b, one, re, im] = [a, b, 1.0, w.re, w.im].map(T::from_f64);
    let log = w.ln();
    let mut factor = complex(T::from_f64(rgamma(m + 1.0)), T::from_f64(0.0));
    let mut k = 0.0;
    let next = move || {
        let term = complex(d1 + d2 - d3 - d4 + T::from_f64(log.re), T::from_f64(log.im)) * factor;
        let state = (term, factor, [d1, d2, d3, d4].map(Real::to_f64));
        let (p, q) = (a + T::from_f64(k), b + T::from_f64(k));
        // Use digamma(x + 1) = digamma(x) + 1/x.
        d1 = d1 + one / p;
        d2 = d2 + one / q;
        d3 = d3 + one / T::from_f64(1.0 + m + k);
        d4 = d4 + one / T::from_f64(1.0 + k);
        let ratio = p * q / T::from_f64((k + 1.0) * (m + k + 1.0));
        factor = factor * complex(re * ratio, im * ratio);
        k += 1.0;
        state
    };
    (next, [psi[0], psi[1]], log)
}

// Term roundoff and, for the double-double retry, the scaled gamma ratio and its relative error.
type LimitBound = (f64, Option<(f64, f64)>);

// Unlike in xsf, `settled` or a recovered gamma ratio sums the series with `series_eval_settled`.
fn hyp2f1_transform1_limiting_case<
    T: Real,
    Z: Copy + Default + Into<C64> + Add<Output = Z> + Mul<Output = Z>,
>(
    [a, b, c]: [f64; 3],
    z: C64,
    settled: bool,
    bound: Option<LimitBound>,
    complex: impl Fn(T, T) -> Z,
) -> Bounded {
    let (eps, scaled_ratio) = bound.unwrap_or((f64::EPSILON, None));
    /* 1 - z transform in limiting case where c - a - b approaches an integer m. */
    let m = (c - a - b).round();
    // Γ(c) / (Γ(a) Γ(b)) for c near a + b + m and m ≥ 0.
    // Unlike in xsf, cancel it as four gammas if the ratio over- or underflows.
    // (in the order of a and b whose rising factorial is representable, if any)
    let recover = |ratio: f64, a: f64, b: f64, m: f64| {
        if ratio.is_finite() && ratio != 0.0 {
            return (ratio, None);
        }
        [(a, b), (b, a)]
            .into_iter()
            .map(|(a, b)| {
                let gammas = four_gammas_estimate(c, 1.0, a, b + m + 1.0);
                (gammas.value * poch(b, m + 1.0), gammas.error)
            })
            .find(|(value, _)| value.is_finite() && *value != 0.0)
            .map_or((ratio, None), |(value, error)| (value, Some(error)))
    };
    let mut result = C64::ZERO;
    let w = 1.0 - z;
    // Unlike in xsf, a bounded sum takes w^m with `cpow_integral` and bounds the rounding of the
    // finite sum and its gammas, which must be normal.
    let power = if bound.is_some() {
        cpow_integral(w, Dd::new(m))
    } else {
        w.powf(m)
    };
    let finite_sum = |terms, gammas: Estimate<f64>, scale: f64| {
        let n = m.abs();
        if bound.is_none() {
            return (series_eval_finite(terms, n as u64), 0.0);
        }
        let mut weight = 0.0;
        let sum = series_eval_finite(weighted(terms, &mut weight), n as u64);
        let rounding = gammas.error + f64::EPSILON * SERIES_ROUNDOFF * n;
        let error = if gammas.value.is_normal() {
            scale * weight * rounding
        } else {
            f64::INFINITY
        };
        (sum, error)
    };
    let (prefactor, parameters, prefactor_error, finite_error) = if m >= 0.0 {
        let finite_error = if m != 0.0 {
            let series_generator = hypergeometric_series_generator(a, b, 1.0 - m, w);
            let gammas = four_gammas_estimate(m, c, a + m, b + m);
            let (sum, error) = finite_sum(series_generator, gammas, gammas.value.abs());
            result += sum * gammas.value;
            error
        } else {
            0.0
        };
        let direct = || recover(gamma(c) / (gamma(a) * gamma(b)), a, b, m);
        let (gammas, error) = scaled_ratio.map_or_else(direct, |(ratio, err)| (ratio, Some(err)));
        let prefactor = power * (neg_one_pow(m + 1.0) * gammas);
        (prefactor, [a + m, b + m, m], error, finite_error)
    } else {
        let gammas = four_gammas_estimate(-m, c, a, b);
        result = power * gammas.value;
        let series_generator1 = hypergeometric_series_generator(a + m, b + m, 1.0 + m, w);
        let (sum, finite_error) = finite_sum(series_generator1, gammas, result.norm());
        result *= sum;
        let direct = || recover(gamma(c) * (rgamma(a + m) * rgamma(b + m)), a + m, b + m, -m);
        let (gammas, error) = scaled_ratio.map_or_else(direct, |(ratio, err)| (ratio, Some(err)));
        let prefactor = neg_one_pow(m + 1.0) * gammas;
        (c64(prefactor, 0.0), [a, b, -m], error, finite_error)
    };
    let (mut series_generator, psi, log) =
        hyp2f1_transform1_limit_series_generator(parameters, w, complex);
    let mut roundoff_terms = HYP2F1_MAXITER as f64;
    let (series, series_error) = if bound.is_some() {
        let (radius, log_norm) = (w.norm(), log.norm());
        let seed_error = scaled_ratio.map(|_| {
            let psi_scale = psi[0].abs() + psi[1].abs() + 2.0 * (-a.min(b)).ln_1p();
            16.0 * f64::EPSILON * (psi_scale + log_norm + 1.0)
        });
        let with_seed = |error, norm| seed_error.map_or(error, |seed| error + norm * seed);
        let (mut digamma_roundoff, mut error, mut tail) = (0.0, 0.0, f64::INFINITY);
        let mut factors = Z::default();
        let series = series_eval_settled(HYP2F1_MAXITER, |k| {
            let (term, factor, d) = series_generator();
            digamma_roundoff += eps * d.into_iter().map(f64::abs).sum::<f64>();
            let factor_norm = factor.into().norm();
            let roundoff = (digamma_roundoff + eps * log_norm) * factor_norm;
            error += roundoff;
            // The common seed error scales by the unweighted sum.
            if seed_error.is_some() {
                factors = factors + factor;
                roundoff_terms = k + 1.0;
            }
            // Past both upper poles, the factor ratios are bounded by radius.
            if k > (-a).max(-b) {
                let slope = 1.0 / (a + k) + 1.0 / (b + k);
                let head = term.into().norm() + roundoff + factor_norm * slope / (1.0 - radius);
                tail = geometric_tail(with_seed(head, factor_norm), radius);
            }
            (term, tail.is_finite())
        });
        (series, prefactor.norm() * with_seed(error + tail, factors.into().norm()))
    } else if settled || prefactor_error.is_some() {
        (series_eval_settled(HYP2F1_MAXITER, |_| (series_generator().0, true)), 0.0)
    } else {
        (series_eval_cancellation(|| series_generator().0.into()), 0.0)
    };
    let abs_sum = result.norm() + prefactor.norm() * series.value.norm() * series.cancellation;
    result += prefactor * series.value;
    let lost = cancellation(abs_sum, result);
    // Unlike in xsf, a cancelled or scaled ratio gives NaN if the sum loses 2/3 of the digits.
    if prefactor_error.is_some() && eps * lost >= f64::EPSILON.cbrt() {
        result = C64::NAN;
    }
    let series = Cancelled {
        value: result,
        cancellation: lost,
    };
    let error = eps * lost * result.norm() * roundoff_terms
        + prefactor_error.unwrap_or(0.0) * result.norm()
        + series_error
        + finite_error;
    Bounded { series, error }
}

// Unlike in xsf, use the complementary incomplete beta integral (DLMF 8.17.4, 8.17.7)
// when c = a + 1 and d = 1 - b is small. The constant terms of the two series
// then combine as [d B(d,a) - 1] - [w^d - 1], for w = 1 - z.
fn hyp2f1_incomplete_beta(a: f64, b: f64, c: f64, z: C64) -> Option<C64> {
    // c - 1 is exact here, so the numerator comparison tests the identity exactly.
    if !(1.0 < c && c < 2.0) {
        return None;
    }
    let shape = c - 1.0;
    let d = if shape == a {
        1.0 - b
    } else if shape == b {
        1.0 - a
    } else {
        return None;
    };
    if !(d > 0.0 && d <= 1.0 / 64.0) {
        return None;
    }
    // Below the cut, a subnormal d*Im(z) can erase the phase of expm1(d*log(w)).
    // Use z F'(z) = a [(1-z)^(-b) - F(z)] where (Im(z)/(1-Re(z)))^2 underflows.
    let y = z.im;
    let tiny_phase = z.re < 1.0 && y != 0.0 && y.abs() < f64::MIN_POSITIVE.sqrt() * (1.0 - z.re);
    let z = if tiny_phase { c64(z.re, 0.0) } else { z };
    let w = 1.0 - z;
    let log_power = w.ln() * d;
    // log(d B(d,a)) = log Γ(1+d) - integral of ψ from a to a+d.
    let log_beta = crate::lgam1p(d) - digamma_integral(shape, d).value;
    let constant = log_beta.exp_m1() - crate::xsf::cexpm1(log_power);

    // Factor the first nonconstant term out of F(1-a,d;1+d;w) - 1. The normalized
    // series starts at one even for a subnormal w, and its term ratios are at most |w|.
    let mut term = C64::ONE;
    let mut n = 1.0;
    let tail = series_eval(|| {
        let value = term;
        term *= w * ((1.0 - shape + n) * (d + n) / ((n + 1.0) * (d + n + 1.0)));
        n += 1.0;
        value
    });
    let value = z.powf(-shape)
        * shape
        * (constant / d - (log_power.exp() * w) * ((1.0 - shape) / (1.0 + d)) * tail);
    if tiny_phase {
        let derivative = (shape / z.re) * ((1.0 - z.re).powf(d - 1.0) - value.re);
        return Some(c64(value.re, y * derivative));
    }
    Some(value)
}

/// The 1 - z series (DLMF 15.8.4) for a balance c - a - b near zero, uniformly in the balance,
/// and its estimated cancellation as in `series_eval_cancellation`, where it is safe and more
/// accurate than the two separate series
fn hyp2f1_transform1_near_balance(a: f64, b: f64, c: f64, w: C64) -> Option<Cancelled> {
    let d = small_balance(a, b, c)?;
    // Beyond its direct ratio, `four_gammas` reflects x < 1/2 with a relative error near
    // ε |x| / dist(x, Z), worth it only where both the unpaired series, which lose ε / |d|
    // to their cancelling poles, and the limit for an integer balance, which is off by about
    // |d|, lose more.
    let tolerance = d.abs().max(f64::EPSILON / d.abs());
    let reflected = |x: f64| x < 0.5 && (x - x.round()).abs() <= (tolerance * x).abs();
    if !in_direct_gamma_range([c, -d, a, b]) && [a, b, c].into_iter().any(reflected) {
        return None;
    }
    hyp2f1_transform1_paired(a, b, c, d, w).map(|paired| paired.series)
}

/// The balance c - a - b, if the unpaired 1 - z series lose more than HYP2F1_EPS to their
/// cancelling poles in it
pub(super) fn small_balance(a: f64, b: f64, c: f64) -> Option<f64> {
    let d = f64::from(Dd::new(c) - a - b);
    (f64::EPSILON / d.abs() > HYP2F1_EPS).then_some(d)
}

/// The 1 - z series for the balance `d`, as in `hyp2f1_transform1_near_balance`, and an
/// estimated bound of its absolute error
//
// The k-th terms of the two series, whose poles in the balance d cancel, are paired: with
// A_k = Γ(a+k) Γ(b+k) / (Γ(a+d) Γ(b+d) k! Γ(1-d+k)) and
// B_k = (a+d)_k (b+d)_k / (k! Γ(1+d+k)), it is -Γ(c) Γ(-d) / (Γ(a) Γ(b))
// w^d / B_0 times the sum of B_k w^k expm1(log(A_k / B_k) - d log(w)), w = 1 - z.
fn hyp2f1_transform1_paired(a: f64, b: f64, c: f64, d: f64, w: C64) -> Option<Bounded> {
    let log_power = w.ln() * d;
    // log(A_0 / B_0)
    let log_ratio = || {
        let [ln_a, ln_b] = [a, b].map(|x| digamma_integral(x, d));
        let [plus, minus] =
            [d, -d].map(|x| Estimate::from_relative(crate::lgam1p(x), f64::EPSILON));
        plus - minus - ln_a - ln_b
    };
    let gammas = four_gammas_estimate(c, -d, a, b);
    let prefactor = log_power.exp() * -gammas.value;
    // (with the rounding of the exponent of the power)
    let error = gammas.error + f64::EPSILON * (log_power.norm() + 1.0);
    hyp2f1_paired((a, b), 0.0, d, w, log_ratio, log_power, (prefactor, error), None)
}

/// `old`, or, for negative a and b where it loses more than HYP2F1_ETHRESH to its estimated
/// `cancellation`, the 1 - z series, w = 1 - z, for a balance near zero, if their error bound
/// makes them usable and, by the triangle inequality, closer (or accurate, if `old` is not
/// finite)
///
/// Also try the logarithmic limit at exact balance where `try_limit` is set.
/// `hyp2f1_near_one` already evaluates the limit.
pub(super) fn hyp2f1_near_balance_retry(
    a: f64,
    b: f64,
    c: f64,
    w: C64,
    old: Estimate,
    cancellation: f64,
    try_limit: bool,
) -> Estimate {
    let value = old.value;
    let lossy = cancellation * f64::EPSILON > HYP2F1_ETHRESH;
    // The bound also covers `four_gammas` reflecting near a pole, as it includes its error.
    let eligible = a < 0.0 && b < 0.0 && lossy && w.norm() < 1.0;
    let d = eligible.then(|| small_balance(a, b, c)).flatten();
    let estimate = d
        .and_then(|d| {
            if d == 0.0 {
                // Unlike in xsf, retry with the convergent 1 - z logarithmic series at zero balance.
                try_limit.then(|| {
                    let bound = Some((f64::EPSILON, None));
                    hyp2f1_transform1_limiting_case([a, b, c], 1.0 - w, true, bound, c64)
                })
            } else {
                hyp2f1_transform1_paired(a, b, c, d, w)
            }
        })
        .map(|paired| Estimate {
            value: paired.series.value,
            error: paired.error,
        })
        .filter(|paired| {
            if value.is_finite() {
                paired.error <= USABLE_ERROR * paired.value.norm()
            } else {
                paired.accurate()
            }
        })
        .map_or(old, |paired| paired.with_value(paired.keep_if_close(value)));
    // Unlike in xsf, check the zero-balance limit with a double-double sum.
    // With |w| < 1 and Re w < 1/2, 1/2 < Re z < 2, so 1 - z is exact by Sterbenz's lemma.
    if try_limit
        && d == Some(0.0)
        && w.re < 0.5
        && let Some(check) = hyp2f1_transform1_limit_dd([a, b, c], 0.0, 1.0 - w)
    {
        return check.with_value(check.keep_if_close(estimate.value));
    }
    estimate
}

/// The logarithmic 1 - z limit at the exact integer balance `m`, summed in double-double, if
/// accurate
pub(super) fn hyp2f1_transform1_limit_dd([a, b, c]: [f64; 3], m: f64, z: C64) -> Option<Estimate> {
    // Gamma(c) / (Gamma(a) Gamma(b)), with a + m and b + m for m < 0
    let [p, q] = [a, b].map(|x| Dd::new(x) + m.min(0.0));
    let (ratio, error) = mul_gamma_ratio([c.into()], [p, q], || Scaled::new(1.0, 0, 0.0))
        .map(Scaled::to_f64)
        .filter(|(ratio, _)| ratio.is_normal())?;
    let bound = Some((64.0 * EPSILON_SQ, Some((ratio, error + 2.0 * f64::EPSILON))));
    let Bounded { series, error } =
        hyp2f1_transform1_limiting_case([a, b, c], z, true, bound, ComplexDd);
    Some(Estimate {
        value: series.value,
        error,
    })
    .filter(Estimate::accurate)
}

/// The gamma coefficients of the 1 - z connection (DLMF 15.8.4), retaining pole offsets.
fn offset_gammas([a, b, c]: [Dd; 3], d: Dd, roundoff: f64) -> Option<[Scaled; 2]> {
    // Reflect Γ(-d) at its unrounded distance to the pole.
    let reflection = -PI / crate::xsf::trig::sinpi_sub(d.hi, -d.lo);
    let second = mul_gamma_ratio([c], [d + 1.0, a, b], || {
        Scaled::new(reflection, 0, f64::EPSILON * roundoff)
    })?;
    let first = mul_gamma_ratio([c, d], [c - a, c - b], || Scaled::new(1.0, 0, 0.0))?;
    Some([first, second])
}

// Unlike in xsf, sum a cancelled connection series in double-double past both upper zeros.
fn offset_sum_dd(p: Dd, q: Dd, c: Dd, w: C64) -> Option<(Cancelled, f64)> {
    let radius = w.norm() * OUTWARD;
    // Once p+k, q+k and c+k are positive, all later term ratios are at most radius.
    (radius < 1.0 && p <= 1.0 && q <= c).then_some(())?;
    let mut term = ComplexDd(Dd::ONE, Dd::ZERO);
    let crossing = (-p.hi).max(-q.hi).max(-c.hi);
    let mut underflow = false;
    let sum = series_eval_settled(SERIES_RETRY_MAXITER, |k| {
        let current = term;
        let ratio = (p + k) * (q + k) / ((c + k) * (1.0 + k));
        term = term * ComplexDd(ratio * w.re, ratio * w.im);
        underflow |= k <= crossing && !C64::from(current).norm().is_normal();
        (current, k > crossing)
    });
    (!underflow).then_some(())?;
    let tail = C64::from(term).norm().max(f64::MIN_POSITIVE) / (1.0 - radius);
    let error = 64.0 * EPSILON_SQ * SERIES_RETRY_MAXITER as f64 * sum.cancellation
        + tail / sum.value.norm();
    Some((sum, error))
}

/// One series of the offset-preserving connection, including its coefficient and power of w.
pub(super) fn offset_series<const DD: bool>(
    [p, q, d]: [Dd; 3],
    w: C64,
    (g, error): (f64, f64),
    power: impl Mul<C64, Output = C64>,
    bound_tail: bool,
    pfaff: bool,
) -> Option<Estimate> {
    g.is_normal().then_some(())?;
    let k = d.hi.round().max(0.0);
    // Unlike in xsf, `pfaff` sums (1 - w)^(-p) F(p, 1 - d - q; 1 - d; w / (w - 1)) (DLMF 15.8.1).
    let (q, w, log_factor) = if pfaff {
        (1.0 - d - q, w / (w - 1.0), Some((1.0 - w).ln() * -p.hi))
    } else {
        (q, w, None)
    };
    // A ratio <= 1/2 past the pole bounds the tail by the last term.
    let r = ((p + k).hi.abs() / (k + 1.0)).max(1.0);
    let s = ((q + k).hi.abs() / (1.0 - d + k).hi).max(1.0);
    (!bound_tail || w.norm() * OUTWARD * r * s <= 0.5).then_some(())?;
    let (sum, rounding) = if DD {
        offset_sum_dd(p, q, 1.0 - d, w)?
    } else {
        let terms = || scaled_series_generator::<false, _, _>([p, q, 1.0 - d], w, 1.0);
        let mut rest = terms();
        let (sum, stop) = series_eval_conditioned(&mut rest, f64::EPSILON, k);
        // Unlike in xsf, sum past regrowing terms unless negligible or `bound_tail` holds.
        let [zero, root] = growth_bounds(([[p.hi, q.hi, (1.0 - d).hi]], w.norm()));
        let growth = k.max(zero).max(root + 1.0);
        let pending = (growth.ceil() - stop).max(0.0);
        let tol = f64::EPSILON * sum.value.norm();
        let regrows = !bound_tail
            && pending > 0.0
            && (growth.ceil() > HYP2F1_MAXITER as f64
                || iter::repeat_with(rest)
                    .take(pending as usize)
                    .any(|t| t.norm() >= tol));
        let sum = if regrows {
            series_eval_conditioned(terms(), f64::EPSILON, growth).0
        } else {
            sum
        };
        let bound = if bound_tail {
            SERIES_ROUNDOFF * sum.cancellation + 1.0
        } else {
            sum.cancellation
        };
        (sum, f64::EPSILON * bound)
    };
    let scaled = sum.value * g;
    let scaled = log_factor.map_or(scaled, |l| scaled * l.exp());
    (!DD || scaled.norm().is_normal()).then_some(())?;
    let value = power * scaled;
    let norm = value.norm();
    let rounding = rounding + f64::EPSILON * log_factor.map_or(0.0, C64::norm);
    norm.is_normal().then_some(Estimate {
        value,
        error: (error + rounding) * norm,
    })
}

/// `offset_series`, or with `pfaff`, if that fails or is inaccurate, whichever of it, its Pfaff
/// forms in either upper parameter and its Euler form has the smallest estimated relative error
pub(super) fn offset_series_or_pfaff<const DD: bool>(
    [p, q, d]: [Dd; 3],
    w: C64,
    g: (f64, f64),
    power: impl Mul<C64, Output = C64> + Copy,
    pfaff: bool,
) -> Option<Estimate> {
    let plain = offset_series::<DD>([p, q, d], w, g, power, false, false);
    if !pfaff || plain.is_some_and(|e| e.accurate()) {
        return plain;
    }
    let relative = |e: &Estimate| e.error / e.value.norm();
    let forms =
        [[p, q, d], [q, p, d]].map(|form| offset_series::<DD>(form, w, g, power, false, true));
    // Unlike in xsf, also try the Euler form (DLMF 15.8.1), with the rounding of its power:
    // (1 - w)^(1 - d - p - q) F(1 - d - p, 1 - d - q; 1 - d; w)
    let log_factor = (1.0 - w).ln() * (1.0 - d - p - q).hi;
    let factor = log_factor.exp();
    let power = power * factor;
    let subnormal = [factor, power].map(|v| inverse_rounding_loss(v.linf_norm()));
    let g_euler = (g.0, g.1 + f64::EPSILON * log_factor.norm() + subnormal.iter().sum::<f64>());
    let euler = [1.0 - d - p, 1.0 - d - q, d];
    let euler = offset_series::<DD>(euler, w, g_euler, power, false, false);
    iter::once(plain)
        .chain(forms)
        .chain([euler])
        .flatten()
        .min_by(|x, y| relative(x).total_cmp(&relative(y)))
}

/// Whether z = 1 - w is on a lip of the cut x > 1, with w negative to working precision
pub(super) fn on_cut_lip(w: C64) -> bool {
    w.re < 0.0 && w.im.abs() <= f64::EPSILON * -w.re
}

/// The 1 - z connection
pub(super) fn hyp2f1_transform1_offset<const DD: bool>(
    [a, b, c]: [f64; 3],
    w: C64,
    pfaff: bool,
) -> Option<Estimate> {
    hyp2f1_transform1_offset_parts::<DD>([a, b, c], w, pfaff).map(|(sum, _)| sum)
}

/// The 1 - z connection, and the estimated errors of its real and imaginary parts
pub(super) fn hyp2f1_transform1_offset_parts<const DD: bool>(
    [a, b, c]: [f64; 3],
    w: C64,
    pfaff: bool,
) -> Option<(Estimate, [f64; 2])> {
    let [a, b, c] = [a.min(b), a.max(b), c].map(Dd::new);
    let d = c - a - b;
    let m = d.hi.round();
    let Dd { hi: delta, lo } = d - m;
    // Keep the phase of the integer power near the cut.
    let (log_power, integer) = (w.ln() * delta, w.powi(m as i32));
    // Unlike in xsf, split off the half turn of w < 0 so that neither component leaks, with the
    // cosine to first order in the low part of the fraction.
    let times_fraction = |integer: C64| {
        if w.re < 0.0 {
            let sin = sinpi(delta);
            let turn = c64(cospi(delta) - PI * lo * sin, w.im.signum() * sin);
            integer * ((-w).ln() * delta).exp() * turn
        } else {
            integer * log_power.exp()
        }
    };
    let [first, second] = offset_gammas([a, b, c], d, 1.0 + m.abs() + log_power.norm())?;
    let power = times_fraction(integer);
    let unscaled = second.to_f64();
    let lip = on_cut_lip(w);
    // (unscaled where the power is normal and the coefficient times it leaves half the exponent
    // range for the sum)
    let unscaled_range = power.norm().is_normal()
        && HALF_EXPONENT_RANGE.contains(&(power.norm() * unscaled.0.abs()));
    let (second, power, exponent) = if !lip && unscaled_range {
        (unscaled, power, 0.0)
    } else {
        // Unlike in xsf, carry the power's scale through the series product, also if it overflows
        // with the coefficient, or on the cut lips, where w^m can lose its imaginary part.
        let ScaledC64 { mantissa, exponent } = power::scaled_pow(Dd::new(w.re), w.im, m);
        let Scaled { m: g, e, err, .. } = fold_exp(second);
        let power = times_fraction(mantissa);
        power.norm().is_normal().then_some(())?;
        ((g, err), power, exponent + f64::from(e))
    };
    let series = offset_series_or_pfaff::<DD>([c - a, c - b, -d], w, second, power, pfaff)?;
    let second = Estimate {
        value: ScaledC64 {
            mantissa: series.value,
            exponent,
        }
        .to_c64(),
        error: ldexp_sat(series.error, exponent),
    };
    let first = offset_series_or_pfaff::<DD>([a, b, d], w, first.to_f64(), 1.0, pfaff)?;
    let sum = first + second;
    if sum.value.is_finite() && !sum.accurate() {
        return None;
    }
    // Unlike in xsf, keep an overflowing sum whose parts are accurate, summing each one that
    // overflows at a safe scale. On the cut lips, where the series are (nearly) real and the power
    // has the phase of its turn, bound each part by the relative errors of the terms.
    let share = |x: f64, e: Estimate| e.error * if lip { x.abs() / e.value.norm() } else { 1.0 };
    let safe = exponent.max(0.0) + 1.0;
    let part = |s: f64, f: f64, total: f64| {
        let scale = if total.is_finite() { 0.0 } else { safe };
        let scaled_sum = |s: f64, f: f64| ldexp_sat(s, exponent - scale) + ldexp_sat(f, -scale);
        let y = scaled_sum(s, f);
        let error = scaled_sum(share(s, series), share(f, first));
        (sum.value.is_finite() || error <= pow2(-26) * y.abs())
            .then(|| [ldexp_sat(y, scale), ldexp_sat(error, scale)])
    };
    let [re, re_error] = part(series.value.re, first.value.re, sum.value.re)?;
    let [im, im_error] = part(series.value.im, first.value.im, sum.value.im)?;
    let value = c64(re, im);
    Some((Estimate { value, ..sum }, [re_error, im_error]))
}

pub(super) fn near_integer_connection(a: f64, b: f64, c: f64, w: C64, old: C64) -> Option<C64> {
    let [a, b, c] = [a, b, c].map(Dd::new);
    let balance = c - a - b;
    let euler = balance < 0.0;
    let (a, b) = if euler { (c - a, c - b) } else { (a, b) };
    let d = balance.abs();
    let m = d.hi.round();
    let delta = d - m;
    let t = delta.hi;
    (m >= 1.0 && t != 0.0 && t.abs() * HYP2F1_ETHRESH < f64::EPSILON).then_some(())?;
    let (p, q) = (a + m, b + m);
    let radius = OUTWARD * w.norm();
    let cap = (1.0 + radius) / 2.0;
    let s = (cap / radius).sqrt();
    // |k+x| <= s(k+y) iff k >= max((x-sy)/(s-1), (-x-sy)/(s+1)). Pair both series' factors.
    let start = |x: f64, y: f64| ((x - s * y) / (s - 1.0)).max((-x - s * y) / (s + 1.0));
    let (lo, hi) = (p.hi.min(q.hi), p.hi.max(q.hi));
    let k = start(lo, 1.0 - t)
        .max(start(hi, 1.0 + m))
        .max(start(lo + t, 1.0))
        .max(start(hi + t, 1.0 + m + t));
    // Reserve the head and digamma shifts, then allow for decay to the recurrence roundoff.
    let shifts = |x: f64| (1.0 - x).next_up().ceil().max(0.0);
    let limit = (SERIES_RETRY_MAXITER as f64 - m - shifts(lo) - shifts(hi)) as u64;
    let remaining = limit.saturating_sub(k.ceil() as u64);
    (cap.powi(remaining as i32) < f64::EPSILON * limit as f64).then_some(())?;
    let (log_power, integer) = (w.ln() * t, w.powi(m as i32));
    let power = integer * log_power.exp();
    let real_phase = w.is_real()
        || (w.re == 0.0 && m % 2.0 == 0.0)
        || (w.re.abs() == w.im.abs() && m % 4.0 == 0.0);
    (power.norm().is_normal() && (real_phase || integer.im.is_normal())).then_some(())?;
    // Euler moves the power roundoff from the tail coefficient to the head.
    let power_error = 1.0 + m + log_power.norm();
    let reflection = if euler { 1.0 } else { power_error };
    let [(g, head_error), (h, tail_error)] =
        offset_gammas([a, b, c], d, reflection)?.map(Scaled::to_f64);
    let head_factor = if euler { g / power } else { c64(g, 0.0) };
    let prefactor = (if euler { c64(-h, 0.0) } else { -h * power }, tail_error);
    (g.is_normal() && head_factor.norm().is_normal()).then_some(())?;
    let ratio = || paired_log_ratio(m, t, p, q);
    let settle = Some((k, limit));
    let bound = TailBound { cap, settle };
    let tail = hyp2f1_paired((p, q), m, delta, w, ratio, log_power, prefactor, Some(&bound))?;
    let mut weight = 0.0;
    let terms = hypergeometric_series_generator(a, b, 1.0 - d, w);
    let head = head_factor * series_eval_finite(weighted(terms, &mut weight), m as u64);
    let rounding = SERIES_ROUNDOFF * m + if euler { power_error } else { 0.0 };
    let head_error = head_factor.norm() * weight * (head_error + f64::EPSILON * rounding);
    let value = head + tail.series.value;
    let error = head_error + tail.error;
    (Estimate { value, error }).accurate().then_some(())?;
    let keep = |old, new| keep_close_component(old, new, error);
    Some(c64(keep(old.re, value.re), keep(old.im, value.im)))
}

/// The real head adds no imaginary error.
fn paired_with_head(tail: &Bounded, (head, rounding): (f64, f64)) -> Option<(Estimate, f64)> {
    let value = head + tail.series.value;
    let error = tail.error + head.abs() * rounding + 0.5 * f64::EPSILON * value.re.abs();
    let sum = Estimate { value, error };
    sum.accurate().then_some((sum, tail.error))
}

/// On the cut the second series gives the jump even when the real sum cancels.
fn offset_imaginary(
    w: C64,
    second_series: Estimate,
    direct: Option<Estimate>,
) -> Option<Estimate<f64>> {
    let sum = direct.or((w.is_real() && w.re < 0.0).then_some(second_series))?;
    let value = sum.value.im;
    let error = if w.is_real() {
        (second_series.error / second_series.value.norm()) * second_series.value.im.abs()
    } else {
        sum.error
    };
    Some(Estimate { value, error })
}

/// Check the unit-balance connection near a lower pole, including the jump across the cut.
pub(super) fn hyp2f1_lower_pole(a: f64, b: f64, c: f64, w: C64, old: C64) -> Option<C64> {
    (pole_rounding(c) > CONTINUED_ROUNDOFF).then_some(())?;
    let [a, b, c] = [a.min(b), a.max(b), c].map(Dd::new);
    let d = c - a - b;
    // Past the constant term, n ± δ ≥ n/2 bounds the two unpaired ratios.
    let cap = 2.0 * w.norm() * ((1.0 + a.hi.abs()) * (1.0 + b.hi.abs()));
    ((Dd::new(0.5)..Dd::new(1.5)).contains(&d) && (w.is_real() || cap <= 0.5)).then_some(())?;
    let delta = (d - 1.0).hi;
    let log_power = w.ln() * delta;
    let power = w * log_power.exp();
    (power.norm().is_normal() && (w.re > 0.0 || power.im.is_normal())).then_some(())?;
    let [first, second @ (g, error)] =
        offset_gammas([a, b, c], d, 2.0 + log_power.norm())?.map(Scaled::to_f64);
    let paired = if cap <= 0.5 && first.0.is_normal() {
        let (p, q) = (a.hi + 1.0, b.hi + 1.0);
        let ratio = || paired_log_ratio(1.0, delta, p, q);
        let prefactor = (-g * power, error);
        let bound = TailBound { cap, settle: None };
        hyp2f1_paired((p, q), 1.0, delta, w, ratio, log_power, prefactor, Some(&bound))
            .and_then(|tail| paired_with_head(&tail, first))
    } else {
        None
    };
    let second_series = if w.is_real() || paired.is_none() {
        offset_series::<false>([c - a, c - b, -d], w, second, power, true, false)
    } else {
        None
    };
    let direct = second_series
        .and_then(|second| {
            Some(offset_series::<false>([a, b, d], w, first, 1.0, true, false)? + second)
        })
        .filter(Estimate::accurate);
    let direct_im = second_series.and_then(|series| offset_imaginary(w, series, direct));

    // Keep the direct real part unless the paired estimate is provably closer.
    let re = match (direct, paired.map(|(sum, _)| sum)) {
        (Some(d), Some(p)) if separated(d.value.re, p.value.re, p.error) => Some(p),
        (direct, paired) => direct.or(paired),
    };
    let im = direct_im.or_else(|| {
        paired.map(|(sum, error)| Estimate {
            value: sum.value.im,
            error,
        })
    })?;
    let re = re.map_or(old.re, |s| keep_close_component(old.re, s.value.re, s.error));
    Some(c64(re, keep_close_component(old.im, im.value, im.error)))
}

/// The limit of the 1 - z series for an integer balance, if it is closer than `result`.
/// Returns the limit with its estimated relative error.
#[cold]
fn hyp2f1_transform1_near_limit(
    a: f64,
    b: f64,
    c: f64,
    z: C64,
    offset: f64,
    result: C64,
) -> Option<(C64, f64)> {
    // At the integer balance, which its gamma ratios assume.
    let Bounded { series: limit, .. } =
        hyp2f1_transform1_limiting_case([a, b, a + b + (c - a - b).round()], z, true, None, c64);
    // A heuristic for the relative derivative of the terms of the limit in the balance, from
    // their logarithm and digammas (DLMF 15.8.10). The sum amplifies it by its cancellation.
    let sensitivity =
        (1.0 - z).ln().norm() + [a, b, c].map(|x| digamma(x).abs()).iter().sum::<f64>();
    let error = (offset * sensitivity + f64::EPSILON) * limit.cancellation;
    // The margin covers the heuristic estimate.
    let agree = (result - limit.value).norm() <= 32.0 * error * limit.value.norm();
    (error < f64::EPSILON.cbrt() && !agree).then_some((limit.value, error))
}

/// The selected connection value and whether to check it with the Gauss and paired series.
/// Also whether to check it last with `hyp2f1_transform1_offset` in its Pfaff and Euler forms.
pub(super) fn hyp2f1_near_one(
    a: f64,
    b: f64,
    c: f64,
    z: C64,
    z_abs: f64,
) -> (C64, bool, bool, bool) {
    // Unlike in xsf, retry with bounded endpoints when the selected result loses precision.
    let retry = |value: C64, error: f64, scale: f64| {
        let failed = !value.is_finite();
        let pair = failed || error > HYP2F1_EPS * scale;
        if (failed || error > HYP2F1_ETHRESH * scale) && a.max(b) > 0.0 {
            (beta_endpoints::retry(a, b, c, z, z_abs, value), c < 0.0, pair, false)
        } else {
            (value, false, pair, false)
        }
    };
    if let Some(value) = hyp2f1_incomplete_beta(a, b, c, z) {
        return retry(value, 0.0, 1.0);
    }
    let balance = c - a - b;
    let offset = (balance - balance.round()).abs();
    let near_integer = offset.powi(3) < f64::EPSILON;
    let w = 1.0 - z;
    let (mut estimate, poles) = if offset < HYP2F1_EPS {
        // Removable singularity when c - a - b is an integer. Need to use limiting formula.
        // Unlike in xsf (scipy/xsf#388), use Maclaurin when large c makes its terms decay fast.
        if c > HYP2F1_MAXITER as f64 * (1.0 + a.abs()) * (1.0 + b.abs()) {
            let series_generator = hypergeometric_series_generator(a, b, c, z);
            return retry(series_eval(series_generator), 0.0, 1.0);
        }
        (hyp2f1_transform1_limiting_case([a, b, c], z, false, None, c64).series, 0.0)
    } else {
        // Unlike in xsf, pair the series near zero balance and count both unpaired term norms
        // near an integer balance.
        let unpaired =
            || series_eval_pairs(hyp2f1_transform1_generator(a, b, c, z), near_integer, None).0;
        hyp2f1_transform1_near_balance(a, b, c, w)
            .map_or_else(|| (unpaired(), 1.0 / balance.abs()), |paired| (paired, 0.0))
    };
    let initial = estimate.value;
    // Unlike in xsf, retry a lossy sum with Maclaurin, stopping when it cannot win.
    if c > 0.0 && estimate.is_lossy() {
        // Put the smaller positive upper parameter first near a negative integer balance.
        let (a, b) = if near_integer && balance.round() < 0.0 && 0.0 < b && b < a {
            (b, a)
        } else {
            (a, b)
        };
        let maclaurin = series_eval_maclaurin_retry(a, b, c, z, estimate.cancellation);
        if maclaurin.cancellation < estimate.cancellation {
            estimate = maclaurin;
        }
    }
    let mut selected = (estimate.value, f64::EPSILON * estimate.cancellation, 1.0);
    // Unlike in xsf, compare with the integer limit where pole rounding can dominate.
    // Pole roundoff scales as ε / offset^2, while the limit error scales as offset.
    let near = near_integer && balance.abs() <= HYP2F1_MAXITER as f64;
    if near
        && offset >= HYP2F1_EPS
        && let Some((limit, error)) = hyp2f1_transform1_near_limit(a, b, c, z, offset, selected.0)
    {
        selected = (limit, error, 1.0);
    }
    // Unlike in xsf, try continuation if the best series sum before the limit check is lossy.
    let continued = estimate
        .is_lossy()
        .then(|| hyp2f1_continuation_estimate(a, b, c, z, selected.0.into()))
        .flatten();
    if let Some(continued) = continued {
        selected = (continued.value, continued.error, continued.value.linf_norm());
    }
    let (mut result, error, scale) = selected;
    // Unlike in xsf, check with the pole offsets retained near an upper pole.
    let pole = |p| pole_rounding(p) > f64::EPSILON.sqrt();
    if near
        && balance.round() > 0.0
        && [a, b].into_iter().any(pole)
        && let Some(check) = hyp2f1_transform1_offset::<false>([a, b, c], w, false)
    {
        if !result.is_finite() {
            result = hyp2f1_transform1_limiting_case([a, b, c], z, true, None, c64)
                .series
                .value;
        }
        let value = check.keep_if_close(result);
        return if value == result {
            retry(value, error, scale)
        } else {
            retry(value, check.error, check.value.linf_norm())
        };
    }
    // Unlike in xsf, retry with paired 1 - z for cancellation or pole loss.
    let cancellation = estimate.cancellation.max(poles);
    let value = hyp2f1_near_balance_retry(a, b, c, w, result.into(), cancellation, false).value;
    // Unlike in xsf, retry nonfinite results or severe cancellation for negative c.
    let value = if estimate.is_continued() || !value.is_finite() {
        hyp2f1_negative_c_retry(a, b, c, z, z_abs, value)
    } else {
        value
    };
    let (mut value, try_gauss, pair, _) = retry(value, error, scale);
    if offset < HYP2F1_EPS && balance < 0.0 && c > 0.0 && value == initial {
        value = retry_rounded_limit(a, b, c, z, balance.round(), value);
    }
    (value, try_gauss, pair, estimate.is_lossy() && continued.is_none())
}

// Unlike in xsf, check a surviving integer limit if rounding x + m loses its pole distance.
#[cold]
fn retry_rounded_limit(a: f64, b: f64, c: f64, z: C64, m: f64, value: C64) -> C64 {
    let lost = |x: f64| (x + m) - m != x && pole_rounding(x + m) > HYP2F1_ETHRESH;
    if !lost(a) && !lost(b) {
        return value;
    }
    // Even allowing for continuation error, the limit must miss the target tolerance.
    hyp2f1_continuation_estimate(a, b, c, z, value.into())
        .filter(|f| (f.value - value).norm() > f.error + HYP2F1_ETHRESH * value.norm())
        .map_or(value, |f| f.value)
}
