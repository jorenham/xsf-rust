//! The connection at 1 − z (DLMF 15.8.4), including its logarithmic limit.

use core::f64::consts::PI;
use core::iter;
use core::ops::{Add, Mul};

use super::centered::{centered_series, gauss_pole_retry};
use super::estimate::{
    Bounded, CONFIRM_BAND, CONTINUED_ROUNDOFF, Recheck, USABLE_ERROR, keep_close_component,
    separated,
};
use super::gamma_ratio::{
    difference_rounding, four_gammas, four_gammas_estimate, in_direct_gamma_range, pole_rounding,
    scaled_gamma_ratio,
};
use super::paired::{TailBound, digamma_integral, hyp2f1_paired, paired_log_ratio};
use super::power::{self, ScaledC64, ldexp_sat, rounding_loss};
use super::series::{
    HALF_EXPONENT_RANGE, SumEnd, TermMass, connection_terms, gauss_form, geometric_tail,
    growth_bounds, hypergeometric_series_generator, ln_regrown_term, scaled_series_generator,
    series_eval, series_eval_cancellation, series_eval_conditioned, series_eval_finite,
    series_eval_maclaurin_retry, series_eval_pairs, series_eval_settled, weighted,
};
use super::{
    C64, Cancelled, Estimate, HYP2F1_EPS, HYP2F1_MAXITER, OUTWARD, SERIES_RETRY_MAXITER,
    SERIES_ROUNDOFF, beta_endpoints, c64, continuation, fixed_ode, guarded, negative_c,
};
use crate::consts::{EPSILON_SQ, LN_EPSILON, SQRT_EPSILON};
use crate::ext::{Scaled, fold_exp, mul_gamma_ratio, scaled_gamma_ratio_dd};
use crate::utils::neg_one_pow;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::hyp2f1::{HYP2F1_ETHRESH, max_term_index, max_term_root};
use crate::xsf::cephes::{gamma, poch, rgamma};
use crate::xsf::complex::{Num, cpow_integral};
use crate::xsf::digamma_plain;
use crate::xsf::specfun::ComplexDd;
use crate::xsf::tools::Real;
use crate::{cospi, sinpi};

fn hyp2f1_transform1_generator(
    [a, b, c]: [f64; 3],
    z: C64,
    near_integer: bool,
) -> impl FnMut() -> (C64, C64) {
    let w = 1.0 - z;
    // Unlike in xsf, correct the phase on the cut for the rounding of c - a - b. Near an integer
    // the poles of the two solutions cancel only for the same rounded value.
    let balance = Dd::new(c) - a - b;
    let rounding = if near_integer { 0.0 } else { balance.lo };
    let factors = [
        c64(four_gammas(c, c - a - b, c - a, c - b), 0.0),
        w.powf(balance.hi) * (1.0 + w.ln() * rounding) * four_gammas(c, a + b - c, a, b),
    ];
    connection_terms(
        [[a, b, a + b - c + 1.0], [c - a, c - b, c - a - b + 1.0]],
        w,
        factors,
        |_, _| {},
    )
}

// Unlike in xsf, each term comes with its factor and digammas, for the roundoff bound.
fn hyp2f1_transform1_limit_series_generator<T: Real, Z: Copy + Mul<Output = Z>>(
    [a, b, m]: [f64; 3],
    w: C64,
    complex: impl Fn(T, T) -> Z,
) -> (impl FnMut() -> (Z, Z, [f64; 4]), [f64; 2], C64) {
    let psi = [a, b, 1.0 + m, 1.0].map(digamma_plain);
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

// Γ(c) / (Γ(a) Γ(b)), with the upper parameters shifted by m for a negative balance.
fn limit_gamma_ratio(
    [a, b, c]: [f64; 3],
    m: f64,
    scaled: Option<(f64, f64)>,
) -> (f64, Option<f64>) {
    if let Some((ratio, error)) = scaled {
        return (ratio, Some(error));
    }
    let (a, b, m, ratio) = if m >= 0.0 {
        (a, b, m, gamma(c) / (gamma(a) * gamma(b)))
    } else {
        (a + m, b + m, -m, gamma(c) * (rgamma(a + m) * rgamma(b + m)))
    };
    if ratio.is_finite() && ratio != 0.0 {
        return (ratio, None);
    }
    // Unlike in xsf, cancel it as four gammas if the ratio over- or underflows.
    // Try both rising factorials, since only one may be representable.
    for (a, b) in [(a, b), (b, a)] {
        let (ratio, error) = four_gammas_estimate(c, 1.0, a, b + m + 1.0);
        let value = ratio * poch(b, m + 1.0);
        if value.is_finite() && value != 0.0 {
            return (value, Some(error));
        }
    }
    // Unlike in xsf, scale the ratio if both rising factorials over- or underflow.
    scaled_gamma_ratio([c.into()], [a.into(), b.into()])
        .map(Scaled::to_f64)
        .filter(|(ratio, _)| ratio.is_normal())
        .map_or((ratio, None), |(ratio, error)| (ratio, Some(error)))
}

/// The finite sum of the limit for the balance m (DLMF 15.8.10) in double-double
fn finite_sum_dd([a, b, m]: [f64; 3], w: C64) -> C64 {
    let n = m.abs();
    let [p, q] = [a, b].map(|x| Dd::new(x) + m.min(0.0));
    let mut term = ComplexDd(Dd::ONE, Dd::ZERO);
    let sum = (1..n as u64).fold(term, |sum, k| {
        let k = k as f64;
        let ratio = (p + (k - 1.0)) * (q + (k - 1.0)) / (k * (k - n));
        term = term * ComplexDd(ratio * w.re, ratio * w.im);
        sum + term
    });
    sum.into()
}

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
    let m = (c - a - b).round();
    let (ratio, prefactor_error) = limit_gamma_ratio([a, b, c], m, scaled_ratio);
    let coefficient = neg_one_pow(m + 1.0) * ratio;
    let w = 1.0 - z;
    // Unlike in xsf, a bounded sum or real w takes w^m with `cpow_integral`, real for real w. A
    // bounded sum bounds the rounding of the finite sum and its gammas, which must be normal.
    let power = if bound.is_some() || w.is_real() {
        cpow_integral(w, Dd::new(m))
    } else {
        w.powf(m)
    };
    let n = m.abs();
    let ((gamma, rel_error), scale, prefactor, parameters) = if m >= 0.0 {
        let gammas = four_gammas_estimate(m, c, a + m, b + m);
        (gammas, c64(gammas.0, 0.0), power * coefficient, [a + m, b + m, m])
    } else {
        let gammas = four_gammas_estimate(-m, c, a, b);
        (gammas, power * gammas.0, c64(coefficient, 0.0), [a, b, -m])
    };
    let (mut terms, psi, log) = hyp2f1_transform1_limit_series_generator(parameters, w, complex);
    let mut roundoff_terms = HYP2F1_MAXITER as f64;
    let (series, series_error) = if bound.is_some() {
        let (radius, log_norm) = (w.norm(), log.norm());
        // Unlike in xsf, maximize the DLMF 15.8.10 factor ratio over 0 <= t <= 1/(k + 1). Its
        // derivative has the sign of s - pt(2 + nt), so only p > 0 can give an interior maximum.
        let [alpha, beta, _] = parameters;
        let (s, p) = (alpha + beta - n - 2.0, (alpha - 1.0) * (1.0 - beta));
        let peak = if p > 0.0 {
            let u = s.max(0.0) / p;
            u / (1.0 + (1.0 + n * u).sqrt())
        } else {
            1.0
        };
        let seed_error = scaled_ratio.map(|_| {
            let psi_scale = psi[0].abs() + psi[1].abs() + 2.0 * (-a.min(b)).ln_1p();
            16.0 * f64::EPSILON * (psi_scale + log_norm + 1.0)
        });
        let with_seed = |error, norm| seed_error.map_or(error, |seed| error + norm * seed);
        let (mut digamma_roundoff, mut error, mut tail) = (0.0, 0.0, f64::INFINITY);
        let mut factors = Z::default();
        let series = series_eval_settled(HYP2F1_MAXITER, |k| {
            let (term, factor, d) = terms();
            digamma_roundoff += eps * d.into_iter().map(f64::abs).sum::<f64>();
            let factor_norm = factor.into().norm();
            let roundoff = (digamma_roundoff + eps * log_norm) * factor_norm;
            error += roundoff;
            // The common seed error scales by the unweighted sum.
            if seed_error.is_some() {
                factors = factors + factor;
                roundoff_terms = k + 1.0;
            }
            if k > (-a).max(-b) {
                let t = (1.0 / (k + 1.0)).min(peak);
                let ratio = radius * (1.0 + t * (s - p * t).max(0.0) / (1.0 + n * t));
                // The digamma increment is bounded by the larger reciprocal sum.
                let slope = (1.0 / (a + k) + 1.0 / (b + k)).max(2.0 / (k + 1.0));
                let head = term.into().norm() + roundoff + factor_norm * slope / (1.0 - ratio);
                tail = geometric_tail(with_seed(head, factor_norm), ratio);
            }
            (term, tail.is_finite())
        });
        (series, prefactor.norm() * with_seed(error + tail, factors.into().norm()))
    } else if settled || prefactor_error.is_some() {
        (series_eval_settled(HYP2F1_MAXITER, |_| (terms().0, true)), 0.0)
    } else {
        (series_eval_cancellation(|| terms().0.into(), HYP2F1_EPS).sum, 0.0)
    };
    let tail_abs = prefactor.norm() * series.value.norm() * series.cancellation;
    let tail = prefactor * series.value;
    let (finite, finite_abs, finite_error) = if m == 0.0 {
        (C64::ZERO, 0.0, 0.0)
    } else {
        let [p, q] = [a, b].map(|x| x + m.min(0.0));
        let mut mass = TermMass::default();
        let terms = hypergeometric_series_generator([p, q, 1.0 - n], w);
        let finite = scale * series_eval_finite(mass.measure(terms), n as u64);
        let mass = scale.norm() * mass.mass;
        // Unlike in xsf, sum in double-double for a bound, or if the initial limit cancels.
        let cancels = mass * f64::EPSILON > HYP2F1_ETHRESH * (finite.norm() + tail_abs);
        // Screen for a gamma pole and for loss of the tail's imaginary phase.
        let retry =
            cancels && !settled && rel_error < SQRT_EPSILON && (w.im * rgamma(n + 1.0)).is_normal();
        if retry || bound.is_some() {
            let finite = scale * finite_sum_dd([a, b, m], w);
            let error = if gamma.is_normal() {
                rel_error
            } else {
                f64::INFINITY
            };
            // Allow 64 eps^2 per term for the complex recurrence.
            let roundoff = 64.0 * EPSILON_SQ / eps * mass;
            let abs_sum = finite.norm() * (1.0 + error / f64::EPSILON) + roundoff;
            (finite, abs_sum, finite.norm() * (error + f64::EPSILON * SERIES_ROUNDOFF))
        } else {
            (finite, if cancels { mass } else { finite.norm() }, 0.0)
        }
    };
    let mut series = Cancelled::from_sum(finite + tail, finite_abs + tail_abs);
    let between = Cancelled::from_sum(series.value, finite.norm() + tail_abs).cancellation;
    // Unlike in xsf, a cancelled or scaled ratio gives NaN if the sum loses 2/3 of the digits.
    if prefactor_error.is_some() && eps * series.cancellation >= f64::EPSILON.cbrt() {
        series.value = C64::NAN;
    }
    let norm = series.value.norm();
    let error = eps * series.cancellation * norm * roundoff_terms
        + prefactor_error.unwrap_or(0.0) * norm
        + series_error
        + finite_error;
    Bounded {
        series,
        between,
        error,
    }
}

// Unlike in xsf, use the complementary incomplete beta integral (DLMF 8.17.4, 8.17.7)
// when c = a + 1 and d = 1 - b is small. The constant terms of the two series
// then combine as [d B(d,a) - 1] - [w^d - 1], for w = 1 - z.
fn incomplete_beta(a: f64, b: f64, c: f64, z: C64) -> Option<C64> {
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
    let log_beta = crate::lgam1p(d) - digamma_integral(shape, d).0.value;
    let constant = log_beta.exp_m1() - crate::xsf::cexpm1(log_power);

    // Factor the first nonconstant term out of F(1-a,d;1+d;w) - 1. The normalized
    // series starts at one even for a subnormal w, and its term ratios are at most |w|.
    let terms = super::series::recurrence(C64::ONE, 1, |term, n| {
        term * (w * ((1.0 - shape + n) * (d + n) / ((n + 1.0) * (d + n + 1.0))))
    });
    let tail = series_eval(terms);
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
fn near_balance_series(a: f64, b: f64, c: f64, w: C64) -> Option<Cancelled> {
    let d = small_balance(a, b, c)?;
    // Beyond its direct ratio, `four_gammas` reflects x < 1/2 with a relative error near
    // ε |x| / dist(x, Z), worth it only where both the unpaired series, which lose ε / |d|
    // to their cancelling poles, and the limit for an integer balance, which is off by about
    // |d|, lose more.
    let tolerance = d.abs().max(f64::EPSILON / d.abs());
    let reflected = |x: f64| x < 0.5 && super::integer_distance(x) <= (tolerance * x).abs();
    if !in_direct_gamma_range([c, -d, a, b]) && [a, b, c].into_iter().any(reflected) {
        return None;
    }
    paired_connection(a, b, c, d, w).map(|paired| paired.series)
}

/// The balance c - a - b, if the unpaired 1 - z series lose more than HYP2F1_EPS to their
/// cancelling poles in it
pub(super) fn small_balance(a: f64, b: f64, c: f64) -> Option<f64> {
    let d = f64::from(Dd::new(c) - a - b);
    (f64::EPSILON / d.abs() > HYP2F1_EPS).then_some(d)
}

/// The 1 - z series for the balance `d`, as in `near_balance_series`, and an
/// estimated bound of its absolute error
//
// The k-th terms of the two series, whose poles in the balance d cancel, are paired: with
// A_k = Γ(a+k) Γ(b+k) / (Γ(a+d) Γ(b+d) k! Γ(1-d+k)) and
// B_k = (a+d)_k (b+d)_k / (k! Γ(1+d+k)), it is -Γ(c) Γ(-d) / (Γ(a) Γ(b))
// w^d / B_0 times the sum of B_k w^k (s e^x - 1), with x = log |A_k / B_k| - d log(w), s the
// sign of A_k / B_k and w = 1 - z.
fn paired_connection(a: f64, b: f64, c: f64, d: f64, w: C64) -> Option<Bounded> {
    let log_power = w.ln() * d;
    // log |A_0 / B_0|, and the poles crossed by a + d and b + d
    let log_ratio = || {
        let [(ln_a, a_poles), (ln_b, b_poles)] = [a, b].map(|x| digamma_integral(x, d));
        let [plus, minus] =
            [d, -d].map(|x| Estimate::from_relative(crate::lgam1p(x), f64::EPSILON));
        (plus - minus - ln_a - ln_b, a_poles + b_poles)
    };
    let (gamma, gamma_error) = four_gammas_estimate(c, -d, a, b);
    let prefactor = log_power.exp() * -gamma;
    // (with the rounding of the exponent of the power)
    let error = gamma_error + f64::EPSILON * (log_power.norm() + 1.0);
    // Beyond |z| = 1, pair only unsigned across poles so the retry cannot displace the 1 - z check.
    let signed = (1.0 - w).norm() <= 1.0;
    hyp2f1_paired((a, b), 0.0, d, w, log_ratio, log_power, (prefactor, error), None, signed)
}

/// The paired 1 - z series near zero balance, if accurate
pub(super) fn paired_near_balance(a: f64, b: f64, c: f64, w: C64) -> Option<Estimate> {
    let d = small_balance(a, b, c)?;
    paired_connection(a, b, c, d, w)
        .map(Estimate::from)
        .filter(Estimate::accurate)
}

/// Check a lossy negative-upper sum by pairing the series at w = 1 - z near zero balance.
/// At exact balance the near-one caller has already tried the logarithmic limit.
pub(super) fn retry_near_balance(
    params @ [a, b, c]: [f64; 3],
    w: C64,
    old: Estimate,
    cancellation: f64,
    try_limit: bool,
) -> Estimate {
    let value = old.value;
    let lossy = cancellation * f64::EPSILON > HYP2F1_ETHRESH;
    // The bound also covers `four_gammas` reflecting near a pole, as it includes its error.
    if !(a < 0.0 && b < 0.0 && lossy && w.norm() < 1.0) {
        return old;
    }
    let Some(d) = small_balance(a, b, c) else {
        return old;
    };
    let paired = if d == 0.0 {
        // Unlike in xsf, retry with the convergent 1 - z logarithmic series at zero balance.
        if !try_limit {
            return old;
        }
        let bound = Some((f64::EPSILON, None));
        Some(hyp2f1_transform1_limiting_case(params, 1.0 - w, true, bound, c64))
    } else {
        paired_connection(a, b, c, d, w)
    };
    let estimate = paired
        .map(Estimate::from)
        .filter(|paired| {
            if value.is_finite() {
                paired.error <= USABLE_ERROR * paired.value.norm()
            } else {
                paired.accurate()
            }
        })
        .map_or(old, |paired| paired.with_close_value(value));
    // Unlike in xsf, check the zero-balance limit with a double-double sum.
    // With |w| < 1 and Re w < 1/2, 1/2 < Re z < 2, so 1 - z is exact by Sterbenz's lemma.
    if d == 0.0
        && w.re < 0.5
        && let Some(check) = hyp2f1_transform1_limit_dd(params, 0.0, 1.0 - w)
    {
        return check.with_close_value(estimate.value);
    }
    estimate
}

/// The logarithmic 1 - z limit at or near the integer balance `m`, summed in double-double, if
/// accurate
pub(super) fn hyp2f1_transform1_limit_dd([a, b, c]: [f64; 3], m: f64, z: C64) -> Option<Estimate> {
    // Unlike in xsf, screen the logarithmic fallback by its estimated offset error. The limit is
    // Γ(c) times the regularized F(a, b; a + b + m; z), so the sum does not amplify it.
    let offset = f64::from(Dd::new(c) - a - b - m).abs();
    let relative_offset_error = if offset == 0.0 {
        0.0
    } else {
        offset * limit_sensitivity([a, b, c], z)
    };
    (relative_offset_error < SQRT_EPSILON && m.abs() <= SERIES_RETRY_MAXITER as f64)
        .then_some(())?;
    // Gamma(c) / (Gamma(a) Gamma(b)), with a + m and b + m for m < 0
    let [p, q] = [a, b].map(|x| Dd::new(x) + m.min(0.0));
    let (ratio, error) = scaled_gamma_ratio([c.into()], [p, q])
        .map(Scaled::to_f64)
        .filter(|(ratio, _)| ratio.is_normal())?;
    let bound = Some((64.0 * EPSILON_SQ, Some((ratio, error + 2.0 * f64::EPSILON))));
    let limit = hyp2f1_transform1_limiting_case([a, b, c], z, true, bound, ComplexDd);
    let limit = Estimate::from(limit);
    let error = limit.error + relative_offset_error * limit.value.norm();
    Some(Estimate { error, ..limit }).filter(Estimate::accurate)
}

/// The 1 - z connection at or near the integer balance `m`, with paired tails or as its logarithmic
/// limit, if accurate
pub(super) fn near_integer_check(
    params @ [a, b, c]: [f64; 3],
    m: f64,
    z: C64,
    kept: Option<C64>,
) -> Option<Estimate> {
    near_integer_connection(a, b, c, 1.0 - z).or_else(|| {
        // Unlike in xsf, replace a kept sum only if the limit resolves the offset uncertainty.
        hyp2f1_transform1_limit_dd(params, m, z)
            .filter(|limit| kept.is_none_or(|v| limit.keep_if_close(v) != v))
    })
}

// A heuristic for the relative derivative of the terms of the limit in the balance, from their
// logarithm and digammas (DLMF 15.8.10)
fn limit_sensitivity([a, b, c]: [f64; 3], z: C64) -> f64 {
    let psi = [a, b, c].map(digamma_plain);
    (1.0 - z).ln().norm() + psi.map(f64::abs).iter().sum::<f64>()
}

/// The gamma coefficients of the 1 - z connection (DLMF 15.8.4), retaining pole offsets.
fn offset_gammas([a, b, c]: [Dd; 3], d: Dd, roundoff: f64) -> Option<[Scaled; 2]> {
    // Reflect Γ(-d) at its unrounded distance to the pole.
    let reflection = -PI / crate::xsf::trig::sinpi_sub(d.hi, -d.lo);
    let second = mul_gamma_ratio([c], [d + 1.0, a, b], || {
        Scaled::new(reflection, 0, f64::EPSILON * roundoff)
    })?;
    let first = scaled_gamma_ratio([c, d], [c - a, c - b])?;
    Some([first, second])
}

// Unlike in xsf, sum a cancelled connection series in double-double past both upper zeros.
fn offset_sum_dd(p: Dd, q: Dd, c: Dd, w: C64, limit: u64) -> Option<(Cancelled, f64)> {
    let radius = w.norm() * OUTWARD;
    // Once p+k, q+k and c+k are positive, all later term ratios are at most radius.
    (radius < 1.0 && p <= 1.0 && q <= c).then_some(())?;
    let mut term = ComplexDd(Dd::ONE, Dd::ZERO);
    let crossing = (-p.hi).max(-q.hi).max(-c.hi);
    let mut underflow = false;
    let sum = series_eval_settled(limit, |k| {
        let current = term;
        let ratio = (p + k) * (q + k) / ((c + k) * (1.0 + k));
        term = term * ComplexDd(ratio * w.re, ratio * w.im);
        underflow |= k <= crossing && !C64::from(current).norm().is_normal();
        (current, k > crossing)
    });
    (!underflow).then_some(())?;
    let tail = C64::from(term).norm().max(f64::MIN_POSITIVE) / (1.0 - radius);
    let error = 64.0 * EPSILON_SQ * limit as f64 * sum.cancellation + tail / sum.value.norm();
    Some((sum, error))
}

// Twice the centered budget for slow tails near |z| = 1.
const GAUSS_MAXITER: u64 = 4 * HYP2F1_MAXITER;

/// Gauss series past the lower pole (DLMF 15.2.1) for a <= 1 and b <= c.
pub(super) fn gauss_dd(a: f64, b: impl Into<Dd>, c: f64, z: C64) -> Option<Estimate> {
    let (p, q, d) = (a.into(), b.into(), c.into());
    let (sum, relative) = offset_sum_dd(p, q, d, z, GAUSS_MAXITER)?;
    let value = sum.value;
    let error = (relative + f64::EPSILON) * value.norm();
    error.is_finite().then_some(Estimate { value, error })
}

/// Gauss series (DLMF 15.2.1) after the peak or up to the least term.
fn gauss_sum([p, q, t]: [Dd; 3], w: ComplexDd, first: f64, limit: f64) -> Option<C64> {
    let radius = C64::from(w).norm() * OUTWARD;
    if first >= limit || (p < 0.0 && radius >= 1.0) {
        return None;
    }
    let mut term = ComplexDd(Dd::ONE, Dd::ZERO);
    let mut sum = term;
    let mut mass = 1.0;
    for k in 0..limit.ceil() as u64 {
        let k = k as f64;
        let ratio = (p + k) * (q + k) / ((t + k) * (k + 1.0));
        term = term * ComplexDd(w.0 * ratio, w.1 * ratio);
        sum = sum + term;
        let size = C64::from(term).linf_norm();
        mass += size;
        let norm = C64::from(sum).linf_norm();
        if k <= first || size * limit >= f64::EPSILON * norm {
            continue;
        }
        // Only w6 (p > 1) is truncated at or before its least term. The other tails are infinite.
        if p < 0.0 {
            // For j >= k > -p, (p+j)/(1+j) < 1 and (q+j)/(t+j) is monotone (DLMF 15.2.1).
            let rho = radius * ((q + k) / (t + k)).hi.max(1.0);
            if geometric_tail(C64::from(term).norm(), rho) >= f64::EPSILON * norm {
                continue;
            }
        }
        // Estimate the relative roundoff of k + 1 double-double updates as (k + 1) EPSILON_SQ.
        return (mass * (k + 1.0) * EPSILON_SQ < HYP2F1_ETHRESH * norm).then_some(sum.into());
    }
    None
}

/// DLMF 15.10.30 separates the nearly polynomial w3 from w6, proportional to 1/Γ(a).
#[cold]
pub(super) fn near_terminating(a: f64, b: f64, c: f64, z: C64, r: f64) -> Option<C64> {
    // Past -a, regrowth requires |z| b > c (DLMF 15.2.1).
    (a < 0.0 && c > 0.0 && r < 1.0 && b * r > c).then_some(())?;
    let limit = GAUSS_MAXITER as f64;
    let w = 1.0 - z;
    let [x, y] = [z.re, z.im].map(Dd::new);
    let params = [a, b, c].map(Dd::new);
    let direct = || {
        let first = max_term_index(a, b, c, r).max(-a);
        gauss_sum(params, ComplexDd(x, y), first, limit).or_else(|| {
            // Near one the geometric tail can outlast the budget. Expand in 1-z (DLMF 15.8.4).
            if w.norm() * limit >= 1.0 {
                return None;
            }
            let (f, _) = offset_connection::<false>([a, b, c], w, false)?;
            (2.0 * f.error < HYP2F1_ETHRESH * f.value.norm()).then_some(f.value)
        })
    };

    // The w6 ratio at k inverts the Gauss ratio for a+1, b+1 at k-a (DLMF 15.10.16). Require a
    // small term by the last crossing and decreasing w3 terms past -a (DLMF 15.10.13).
    let last = max_term_root(a + 1.0, b + 1.0, c, r) + a;
    if !(last > 0.0 && w.norm() * (b - a) < b - c + 1.0) {
        return direct();
    }
    let [a, b, c] = params;
    let d = a + b - c;
    let norm = x * x + y * y;
    let inv = ComplexDd(x / norm, -y / norm);
    let Some(tail) = gauss_sum([1.0 - a, c - a, b - a + 1.0], inv, 0.0, last.min(limit)) else {
        return direct();
    };
    let head = gauss_sum([a, b, d + 1.0], ComplexDd(Dd::ONE - x, -y), -a.hi, limit)?;
    let scale = |p, q| scaled_gamma_ratio_dd([c, b - c + 1.0], [p, q]).map(fold_exp);
    let g = scale(d + 1.0, c - a)?;
    let h = scale(a, b - a + 1.0)?;
    let phase = c64(cospi(a.hi), z.im.signum() * sinpi(a.hi));
    let head = (phase * head * g.m).ldexp(g.e);
    let p = a - c;
    let power = power::scaled_pow(x, z.im, p.hi) * power::one_minus_z_pow(z, -d.hi);
    let low = z.powf(p.lo) * w.powf(-d.lo);
    let tail = (power.mantissa * low * tail * h.m).ldexp((power.exponent + f64::from(h.e)) as i32);
    let value = head + tail;
    let real = c64(value.re, 0.0);
    (!value.is_nan()).then_some(if z.is_real() { real } else { value })
}

/// Whether a < c < 0 < b <= 1, so that the Gauss series terms pass the lower pole.
pub(super) fn is_past_pole([a, b, c]: [f64; 3]) -> bool {
    // Subnormal factors can lose precision before division in the first term.
    a < c && c <= -f64::MIN_POSITIVE && (f64::MIN_POSITIVE..=1.0).contains(&b)
}

/// The value near |z| = 1 for [`is_past_pole`] parameters, by the 1 - z connection or by Taylor
/// steps from inside the disk, if the upper-recurrence check is missing or disagrees.
pub(super) fn past_pole([a, b, c]: [f64; 3], z: C64, r: f64, gap: Option<f64>) -> Option<Estimate> {
    ((0.9..1.0).contains(&r) && gap.is_none_or(|d| d > HYP2F1_ETHRESH)).then_some(())?;
    let (a, b) = (a.min(b), a.max(b));
    (-a < HYP2F1_MAXITER as f64 && is_past_pole([a, b, c])).then_some(())?;
    let floored = |f: Estimate| {
        let error = f.error.max(0.5 * HYP2F1_ETHRESH * f.value.norm());
        Estimate { error, ..f }
    };
    if (gap.is_some() || z.is_real())
        && (HYP2F1_EPS..1.0).contains(&(1.0 - z).norm())
        && let Some((f, _)) = offset_connection::<true>([a, b, c], 1.0 - z, true)
            .or_else(|| offset_connection::<false>([a, b, c], 1.0 - z, false))
        && 2.0 * f.error < HYP2F1_ETHRESH * f.value.norm()
    {
        return Some(floored(f));
    }
    (!z.is_real()).then_some(())?;
    // Take |p / z|^MAXITER = epsilon, so that the geometric tail drops by epsilon in one budget.
    let p = z * f64::EPSILON.powf(1.0 / HYP2F1_MAXITER as f64);
    let (f, g) = (gauss_dd(b, a, c, p)?, gauss_dd(b, Dd::new(a) - 1.0, c, p)?);
    // p(1-p) F' = (c-a) F(a-1) + (a-c+bp) F(a) (DLMF 15.5.20).
    let (d, h) = (p * (1.0 - p), a - c + b * p);
    let fp = ((c - a) * g.value + h * f.value) / d;
    let mass = (c - a) * g.value.norm() + (c - a + b) * f.value.norm();
    let err = (c - a) * g.error + h.norm() * f.error + SERIES_ROUNDOFF * f64::EPSILON * mass;
    let (x, errors) = ([f.value.into(), fp.into()], [f.error, err / d.norm()]);
    let ([y, _], [error, _]) =
        continuation::hyp2f1_taylor_c64([a, b, c], p.into(), z.into(), x, errors)?;
    let value = C64::from(y);
    (error < SQRT_EPSILON * value.min_component_abs()).then_some(())?;
    Some(floored(Estimate { value, error }))
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum SeriesForm {
    Direct,
    BoundedTail,
    Pfaff,
}

/// One series of the offset-preserving connection, including its coefficient and power of w.
pub(super) fn offset_series<const DD: bool>(
    [p, q, d]: [Dd; 3],
    w: C64,
    (g, error): (f64, f64),
    power: impl Mul<C64, Output = C64>,
    form: SeriesForm,
) -> Option<Estimate> {
    g.is_normal().then_some(())?;
    let k = d.hi.round().max(0.0);
    let bound_tail = form == SeriesForm::BoundedTail;
    // Unlike in xsf, `pfaff` sums (1 - w)^(-p) F(p, 1 - d - q; 1 - d; w / (w - 1)) (DLMF 15.8.1).
    let (q, w, log_factor) = if form == SeriesForm::Pfaff {
        (1.0 - d - q, w / (w - 1.0), Some((1.0 - w).ln() * -p.hi))
    } else {
        (q, w, None)
    };
    // A ratio <= 1/2 past the pole bounds the tail by the last term.
    let r = ((p + k).hi.abs() / (k + 1.0)).max(1.0);
    let s = ((q + k).hi.abs() / (1.0 - d + k).hi).max(1.0);
    (!bound_tail || w.norm() * OUTWARD * r * s <= 0.5).then_some(())?;
    let (sum, rounding) = if DD {
        offset_sum_dd(p, q, 1.0 - d, w, SERIES_RETRY_MAXITER)?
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
    let plain = offset_series::<DD>([p, q, d], w, g, power, SeriesForm::Direct);
    if !pfaff || plain.is_some_and(|e| e.accurate()) {
        return plain;
    }
    let [pfaff_p, pfaff_q] = [[p, q, d], [q, p, d]]
        .map(|form| offset_series::<DD>(form, w, g, power, SeriesForm::Pfaff));
    // Unlike in xsf, also try the Euler form (DLMF 15.8.1), with the rounding of its power:
    // (1 - w)^(1 - d - p - q) F(1 - d - p, 1 - d - q; 1 - d; w)
    let log_factor = (1.0 - w).ln() * (1.0 - d - p - q).hi;
    let factor = log_factor.exp();
    let power = power * factor;
    let subnormal = [factor, power].map(|v| rounding_loss(v.linf_norm()));
    let g_euler = (g.0, g.1 + f64::EPSILON * log_factor.norm() + subnormal.iter().sum::<f64>());
    let euler = [1.0 - d - p, 1.0 - d - q, d];
    let euler = offset_series::<DD>(euler, w, g_euler, power, SeriesForm::Direct);
    [plain, pfaff_p, pfaff_q, euler]
        .into_iter()
        .flatten()
        .min_by(|x, y| x.relative_error().total_cmp(&y.relative_error()))
}

/// Whether z = 1 - w is on a lip of the cut x > 1, with w negative to working precision
pub(super) fn on_cut_lip(w: C64) -> bool {
    w.re < 0.0 && w.im.abs() <= f64::EPSILON * -w.re
}

/// The 1 - z connection, and the estimated errors of its real and imaginary parts
pub(super) fn offset_connection<const DD: bool>(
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
    let second = series.ldexp(exponent);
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
        (sum.value.is_finite() || error <= SQRT_EPSILON * y.abs())
            .then(|| [ldexp_sat(y, scale), ldexp_sat(error, scale)])
    };
    let [re, re_error] = part(series.value.re, first.value.re, sum.value.re)?;
    let [im, im_error] = part(series.value.im, first.value.im, sum.value.im)?;
    let value = c64(re, im);
    Some((Estimate { value, ..sum }, [re_error, im_error]))
}

/// The `offset_connection`, if either part of `old` is not within its error
fn resolved_offset(
    (check, [re_error, im_error]): (Estimate, [f64; 2]),
    old: C64,
) -> Option<Estimate> {
    let C64 { re, im } = check.value;
    (separated(old.re, re, re_error) || separated(old.im, im, im_error)).then_some(check)
}

fn near_integer_connection(a: f64, b: f64, c: f64, w: C64) -> Option<Estimate> {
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
    let bound = TailBound {
        cap,
        settle: Some((k, limit)),
    };
    let tail = hyp2f1_paired((p, q), m, delta, w, ratio, log_power, prefactor, Some(&bound), true)?;
    let mut weight = 0.0;
    let terms = hypergeometric_series_generator([a, b, 1.0 - d], w);
    let head = head_factor * series_eval_finite(weighted(terms, &mut weight), m as u64);
    let rounding = SERIES_ROUNDOFF * m + if euler { power_error } else { 0.0 };
    let error = head_factor.norm() * weight * (head_error + f64::EPSILON * rounding);
    let sum = Estimate { value: head, error } + Estimate::from(tail);
    Some(sum).filter(Estimate::accurate)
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
        second_series.relative_error() * second_series.value.im.abs()
    } else {
        sum.error
    };
    Some(Estimate { value, error })
}

/// Check the unit-balance connection near a lower pole, including the jump across the cut.
fn lower_pole(a: f64, b: f64, c: f64, w: C64, old: C64) -> Option<C64> {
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
        hyp2f1_paired((p, q), 1.0, delta, w, ratio, log_power, prefactor, Some(&bound), true)
            .and_then(|tail| paired_with_head(&tail, first))
    } else {
        None
    };
    let form = SeriesForm::BoundedTail;
    let second_series = if w.is_real() || paired.is_none() {
        offset_series::<false>([c - a, c - b, -d], w, second, power, form)
    } else {
        None
    };
    let direct = second_series
        .and_then(|second| Some(offset_series::<false>([a, b, d], w, first, 1.0, form)? + second))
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
fn near_logarithmic_limit(
    [a, b, c]: [f64; 3],
    z: C64,
    offset: f64,
    result: C64,
) -> Option<(C64, f64)> {
    // At the integer balance, which its gamma ratios assume.
    let limit =
        hyp2f1_transform1_limiting_case([a, b, a + b + (c - a - b).round()], z, true, None, c64);
    // The heuristic holds for each part, so only a cancellation between them amplifies it.
    let offset_error = offset * limit_sensitivity([a, b, c], z) * limit.between;
    let error = offset_error + f64::EPSILON * limit.series.cancellation;
    let limit = limit.series.value;
    // The margin covers the heuristic estimate.
    let agree = (result - limit).norm() <= 32.0 * error * limit.norm();
    (error < f64::EPSILON.cbrt() && !agree).then_some((limit, error))
}

/// The relative error of a sum of the 1 - z series from the offset of c - a - b to the integer next
/// to it, given the number of terms summed and the norm, relative to the sum, of the first term
/// with the factor Γ(-|c - a - b|)
//
// The poles of the two series in c - a - b cancel. Next to a pole of another gamma function too,
// their terms can be small, and so the cancellation does not show this loss.
fn offset_error(params @ [a, b, c]: [f64; 3], z: C64, terms: f64, norm: f64) -> f64 {
    let balance = c - a - b;
    let distance = super::integer_distance(balance);
    if distance < HYP2F1_EPS {
        // The logarithmic limit leaves out the offset.
        let offset = f64::from(Dd::new(c) - a - b - balance.round()).abs();
        offset * limit_sensitivity(params, z)
    } else if terms <= balance.abs() {
        // The other series stopped before its pole.
        norm
    } else {
        // The series take the offset from c - a - b and from a + b - c, both rounded.
        let rounding = f64::EPSILON * a.abs().max(b.abs()).max(c.abs()) / distance;
        let poles: f64 = [a, b, c - a, c - b].map(pole_rounding).iter().sum();
        norm * (rounding + poles)
    }
}

/// Value of the 1 − z connection and the independent checks its error warrants.
struct NearOne {
    value: C64,
    relative_error: f64,
    try_gauss: bool,
    pair: bool,
    check_offset: bool,
}

fn hyp2f1_near_one(params @ [a, b, c]: [f64; 3], z: C64, z_abs: f64, split: bool) -> NearOne {
    // Unlike in xsf, retry with bounded endpoints when the selected result loses precision.
    let retry = |value: C64, error: f64, scale: f64| {
        let failed = !value.is_finite();
        let pair = failed || error > HYP2F1_EPS * scale;
        let endpoints = (failed || error > HYP2F1_ETHRESH * scale) && a.max(b) > 0.0;
        NearOne {
            value: if endpoints {
                beta_endpoints::retry(a, b, c, z, z_abs, value)
            } else {
                value
            },
            relative_error: error / scale,
            try_gauss: endpoints && c < 0.0,
            pair,
            check_offset: false,
        }
    };
    if let Some(value) = incomplete_beta(a, b, c, z) {
        return retry(value, 0.0, 1.0);
    }
    let balance = c - a - b;
    let offset = super::integer_distance(balance);
    let near_integer = offset.powi(3) < f64::EPSILON;
    let w = 1.0 - z;
    // Unlike in xsf, keep the rounding errors that a cancellation of the two solutions magnifies.
    if offset >= HYP2F1_EPS
        && let Some(value) = guarded::offset(params, z)
    {
        return retry(value, 0.0, 1.0);
    }
    // Unlike in xsf, retain the rounding errors of c - a and c - b where the gamma ratios magnify
    // them by ln(c) or w^(c - a - b) by ln|w|. This costs too much where the series need over
    // -ln(ε) = 36 terms to pass their zeros and poles, and up to ε / |p| of Im F for a tiny upper
    // parameter p.
    let [ca, cb] = [a, b].map(|x| Dd::new(c) - x);
    let loss = ca.lo.abs().max(cb.lo.abs()) * c.ln().max(-w.norm().ln());
    let crossings = [-balance.abs(), a, b, ca.hi, cb.hi];
    if loss > HYP2F1_ETHRESH.max(f64::EPSILON / a.abs().min(b.abs()))
        && crossings.iter().all(|x| *x > LN_EPSILON)
        && let Some((check, _)) = offset_connection::<false>(params, w, false)
        && check.relative_error() <= HYP2F1_ETHRESH
        && (z.is_real() || check.error <= loss * check.value.min_component_abs())
    {
        let scale = check.value.norm();
        return NearOne {
            // Pairing the tails takes far longer than this sum.
            pair: check.error > CONTINUED_ROUNDOFF * scale,
            ..retry(check.value, check.error, scale)
        };
    }
    // The series, its pole loss, and the number of terms summed and first pair of terms if direct
    let unvisited = (f64::INFINITY, (C64::ZERO, C64::ZERO));
    let (mut estimate, poles, (terms, first)) = if offset < HYP2F1_EPS {
        // Unlike in xsf (scipy/xsf#388), use Maclaurin when large c makes its terms decay fast.
        if c > HYP2F1_MAXITER as f64 * (1.0 + a.abs()) * (1.0 + b.abs()) {
            return retry(series_eval(hypergeometric_series_generator(params, z)), 0.0, 1.0);
        }
        let limit = hyp2f1_transform1_limiting_case(params, z, false, None, c64);
        (limit.series, 0.0, unvisited)
    } else if let Some(paired) = near_balance_series(a, b, c, w) {
        // Unlike in xsf, pair near zero balance.
        (paired, 0.0, unvisited)
    } else {
        // Unlike in xsf, count both norms near an integer balance; for a small upper parameter,
        // converge relative to the sum after the first pair unless lossy, and then continue from
        // the real axis instead.
        let sum = |minus_first| {
            let mut terms = hyp2f1_transform1_generator(params, z, near_integer);
            let first = terms();
            let mut head = Some(first);
            let terms = || head.take().unwrap_or_else(&mut terms);
            let (sum, end) = series_eval_pairs(terms, near_integer, None, minus_first);
            let terms = match end {
                SumEnd::Converged { terms, .. } => terms,
                _ => HYP2F1_MAXITER,
            };
            (sum, (terms as f64, first))
        };
        let split_sum = split.then(|| sum(true)).filter(|(s, _)| !s.is_lossy());
        if split
            && split_sum.is_none()
            && let Some(value) = continuation::small_upper(params, z)
        {
            return retry(value, 0.0, 1.0);
        }
        let (sum, visited) = split_sum.unwrap_or_else(|| sum(false));
        (sum, 1.0 / balance.abs(), visited)
    };
    let initial = estimate.value;
    // Unlike in xsf, retry a lossy sum with Maclaurin, stopping when it cannot win.
    if c > 0.0 && estimate.is_lossy() {
        // Put the smaller positive upper parameter first near a negative integer balance.
        let ordered = if near_integer && balance.round() < 0.0 && 0.0 < b && b < a {
            [b, a, c]
        } else {
            params
        };
        let maclaurin = series_eval_maclaurin_retry(ordered, z, estimate.cancellation);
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
        && let Some((limit, error)) = near_logarithmic_limit(params, z, offset, selected.0)
    {
        selected = (limit, error, 1.0);
    }
    // Unlike in xsf, try continuation if the best series sum before the limit check is lossy.
    let continued = estimate
        .is_lossy()
        .then(|| continuation::check(params, z, selected.0.into()))
        .flatten();
    if let Some(continued) = continued {
        selected = (continued.value, continued.error, continued.value.linf_norm());
    }
    let (mut result, error, scale) = selected;
    // Unlike in xsf, check with the pole offsets retained near an upper pole.
    let pole = |p| pole_rounding(p) > SQRT_EPSILON;
    if near
        && balance.round() > 0.0
        && [a, b].into_iter().any(pole)
        && let Some(check) = offset_connection::<false>(params, w, false)
    {
        if !result.is_finite() {
            result = hyp2f1_transform1_limiting_case(params, z, true, None, c64)
                .series
                .value;
        }
        return match resolved_offset(check, result) {
            Some(check) => retry(check.value, check.error, check.value.linf_norm()),
            None => retry(result, error, scale),
        };
    }
    // Unlike in xsf, retry with paired 1 - z for cancellation or pole loss.
    let cancellation = estimate.cancellation.max(poles);
    let value = retry_near_balance(params, w, result.into(), cancellation, false).value;
    // Unlike in xsf, retry nonfinite results or severe cancellation for negative c.
    let value = if estimate.is_continued() || !value.is_finite() {
        negative_c::retry_connection(params, z, z_abs, value)
    } else {
        value
    };
    let mut result = retry(value, error, scale);
    if offset < HYP2F1_EPS && balance < 0.0 && c > 0.0 && result.value == initial {
        result.value = retry_rounded_limit(params, z, balance.round(), result.value);
    }
    // Unlike in xsf, unless continued, also check a sum that stops before terms that grow again
    // past a lower pole, or where c - a or c - b loses half the digits of its distance to a pole.
    let regrows = || {
        let (first, p, q) = if balance > 0.0 {
            (first.0, a, b)
        } else {
            (first.1, c - a, c - b)
        };
        let growth = ln_regrown_term([p, q, 1.0 - balance.abs()], w.norm(), terms);
        first.norm().ln() + growth > (HYP2F1_ETHRESH * estimate.value.norm()).ln()
    };
    let unchecked = c < 0.0 && continued.is_none();
    let regrown = unchecked && regrows();
    let incomplete = unchecked
        && (difference_rounding(c, a).max(difference_rounding(c, b)) > SQRT_EPSILON
            || a.max(b) > 0.0 && regrown);
    // For a, b < 0, only report such a sum, as the offset check can be less accurate.
    if incomplete || regrown {
        result.relative_error = f64::INFINITY;
    }
    result.check_offset = incomplete || estimate.is_lossy() && continued.is_none();
    // Unlike in xsf, replace a sum that hides a loss from the offset of c - a - b to an integer.
    let reflected = if balance > 0.0 { first.1 } else { first.0 };
    // (on the cut lips, relative to the smaller part, as only the reflected solution has an Im
    // part)
    let scale = if on_cut_lip(w) {
        result.value.min_component_abs()
    } else {
        result.value.norm()
    };
    if near
        && !result.pair
        && offset_error(params, z, terms, reflected.norm() / scale) > HYP2F1_ETHRESH
        && let Some(check) = offset_connection::<false>(params, w, false)
        && let Some(check) = resolved_offset(check, result.value)
    {
        let check = super::connection_at_one(params.map(Dd::new), w, check.value).unwrap_or(check);
        (result.value, result.relative_error) = (check.value, check.relative_error());
    }
    result
}

/// Whether `c = a + b` exactly with `a, b < 0`.
pub(super) fn negative_zero_balance([a, b, c]: [f64; 3]) -> bool {
    a < 0.0 && b < 0.0 && Dd::new(c) - a == b
}

/// Check a lossy sum at exact zero balance by the logarithmic limit (DLMF 15.8.10).
pub(super) fn zero_balance_check(params: [f64; 3], z: C64, value: C64) -> Option<C64> {
    (negative_zero_balance(params) && (1.0 - z).norm() < 1.0).then_some(())?;
    hyp2f1_transform1_limit_dd(params, 0.0, z).map(|s| s.keep_close_components(value))
}

pub(super) fn hyp2f1_near_one_checked(
    params: [f64; 3],
    z: C64,
    z_abs: f64,
    split: bool,
    recheck: &mut Recheck,
) -> C64 {
    // Unlike in xsf, return infinity just below one when F(n, n, 2n, z) proves overflow.
    // Termwise monotonicity (DLMF 15.2.1) gives this lower bound. Its first log term exceeds
    // 2^7 * 4^n here and the rest are positive (DLMF 15.8.10).
    const N: f64 = (f64::MAX_EXP - 7) as f64 / 2.0;
    let [a, b, c] = params;
    let w = 1.0 - z;
    let below_one = w.is_real() && 0.0 < w.re && w.re < HYP2F1_EPS;
    if below_one && a >= N && b >= N && c > 0.0 && Dd::new(c) - a <= b {
        return C64::INFINITY;
    }
    let selected = hyp2f1_near_one(params, z, z_abs, split);
    let mut value = selected.value;
    // Unlike in xsf, retain lower pole offsets and pair cancelling tails near unit balance.
    if let Some(check) = lower_pole(a, b, c, w, value) {
        return check;
    }
    // Unlike in xsf, retry a NaN with a and b swapped if the Gauss series confirms it.
    let d = c - b - a;
    let limit = d != c - a - b && super::integer_distance(d) < HYP2F1_EPS;
    if value.is_nan() && limit && b.abs() <= 1.0 && z_abs < 1.0 {
        let retry = hyp2f1_near_one([b, a, c], z, z_abs, split).value;
        let tol = HYP2F1_ETHRESH * retry.linf_norm();
        if centered_series([b, a, c], z, 0.0, None)
            .is_some_and(|s| s.error + (s.value - retry).norm() < tol)
        {
            return retry;
        }
    }
    // Unlike in xsf, check a lossy connection against the Gauss series past the pole.
    if selected.try_gauss {
        value = gauss_pole_retry(a.max(b), a.min(b), c, z, value);
    }
    let error = selected.relative_error * value.norm();
    let mut estimate = Estimate { value, error };
    // Unlike in xsf, pair the cancelling connection tails near a nonzero integer balance.
    if selected.pair
        && let Some(s) = near_integer_connection(a, b, c, w)
    {
        estimate = s.with_close(estimate);
    }
    // Unlike in xsf, check a lossy sum with the scaled 1 - z connection or, for exact c = a + b,
    // the double-double zero-balance limit (DLMF 15.8.10).
    if selected.check_offset {
        let check = if negative_zero_balance(params) {
            // Unlike in xsf, try Gauss (DLMF 15.2.1) if the limit fails, checking both parts.
            hyp2f1_transform1_limit_dd(params, 0.0, z).or_else(|| {
                gauss_form(params, z, z, 0.0, 0.0)
                    .filter(|s| s.error <= SQRT_EPSILON * s.value.min_component_abs())
                    // Unlike in xsf, continue from a less cancelled logarithmic limit.
                    .or_else(|| continuation::from_one(params, z).filter(Estimate::accurate))
            })
        } else {
            offset_connection::<false>(params, w, true).map(|(check, _)| check)
        };
        if let Some(s) = check {
            estimate = s.with_close_components(estimate.value);
            // Unlike in xsf, retry an inaccurate check in fixed point.
            if c > 0.0 && estimate.value.is_finite() && estimate.value != selected.value {
                return recheck.with_error(fixed_ode::replace_inaccurate(params, z, estimate));
            }
        } else if (a < 0.0 && b < 0.0) || (c > 0.0 && (c - a - b).round() != 0.0) {
            // The series cancellation can underestimate the loss at or near an integer balance. For
            // c > 0, skip a rounded zero balance, where the logarithmic limit has no finite sum
            // (DLMF 15.8.10).
            estimate.error = f64::INFINITY;
            // Unlike in xsf, check the unresolved connection in fixed point.
            return recheck.with_error(fixed_ode::replace_inaccurate(params, z, estimate));
        }
    }
    // Unlike in xsf, retry a lossy sum in fixed point if continuation declined it or may be
    // inaccurate, and no later check changed it. Up to CONFIRM_BAND HYP2F1_ETHRESH, where the error
    // estimate often overstates the error, retry only if a continuation with half the step size
    // disagrees. Above it, retry them directly.
    let relative_error = selected.relative_error;
    let inaccurate = selected.check_offset || relative_error > HYP2F1_ETHRESH;
    let confirmable = !selected.check_offset && relative_error <= CONFIRM_BAND * HYP2F1_ETHRESH;
    if c > 0.0
        && inaccurate
        && estimate.value == selected.value
        && !(confirmable && continuation::confirms(params, z, estimate.value))
    {
        estimate.error = relative_error * estimate.value.norm();
        return recheck.with_error(fixed_ode::replace_inaccurate(params, z, estimate));
    }
    // A check that keeps the value does not raise its error.
    let kept = (estimate.value == selected.value).then_some(relative_error);
    recheck.error = estimate.relative_error().min(kept.unwrap_or(f64::INFINITY));
    estimate.value
}

// Unlike in xsf, check a surviving integer limit if rounding x + m loses its pole distance.
#[cold]
fn retry_rounded_limit([a, b, c]: [f64; 3], z: C64, m: f64, value: C64) -> C64 {
    let lost = |x: f64| (x + m) - m != x && pole_rounding(x + m) > HYP2F1_ETHRESH;
    if !lost(a) && !lost(b) {
        return value;
    }
    // Even allowing for continuation error, the limit must miss the target tolerance.
    continuation::check([a, b, c], z, value.into())
        .filter(|f| (f.value - value).norm() > f.error + HYP2F1_ETHRESH * value.norm())
        .map_or(value, |f| f.value)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejected_retry_keeps_finite_sum() {
        let params = [-61.5, -60.5, (-2.0_f64).next_down()];
        let z = c64(0.6, 0.68);
        // Near the gamma pole the retry fails its accuracy check. The settled call skips it.
        let limit = |settled| hyp2f1_transform1_limiting_case(params, z, settled, None, c64);
        assert_eq!(limit(false).series.value, limit(true).series.value);
    }
}
