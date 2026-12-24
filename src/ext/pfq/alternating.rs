//! `_{q+1}F_q` for `z < 0` from the accelerated sum of its alternating terms.
//!
//! The terms alternate once all `a_i + n` and `b_j + n` are positive. The result is about the mean
//! of the partial sums of `n` to `n + m` terms, weighted by the sizes of the coefficients of the
//! Chebyshev polynomial `T_m` on `[0, end]`. If the terms from `n` on are moments of a positive
//! measure on `[0, end]`, its error is at most their sum over `T_m(1 + 2 / end)` (Proposition 1 of
//! Cohen, Rodriguez Villegas and Zagier, Experiment. Math. 9 (2000), 3-12, for `end = 1`), so that
//! each term gains `log2(3 + sqrt(8))`, or about 2.5 bits, for `end = 1`.
use core::f64::consts::LOG2_E;
use core::iter::successors;

use num_bigint::BigInt;
use num_traits::FromPrimitive;

use super::fixed_endpoint::{MAX_BIT_STEPS, polynomial_values, polynomials, shift_origin};
use super::series::{pfq_extreme, pfq_ratio, pfq_ratio_bound_log};
use super::{Estimate, PFQ_MAXITER, pfq_settled};
use crate::consts::MIN_SUBNORMAL_EXP;
use crate::ext::fixed::to_f64;

/// Bits of the result that a sum aims at
const BITS: f64 = 64.0;

/// Bits of the result that its error estimate has to leave, for a relative error below an ulp
const MIN_BITS: f64 = f64::MANTISSA_DIGITS as f64 + 1.0;

/// Limit of the sum over all steps of the product of the sizes of a sum and its next factor, in
/// bits, which takes up to about 0.35 s (measured)
const MAX_WORK: f64 = 3e11;

/// `Plan::end` is a multiple of `1 / END_SCALE`, to keep the ratios of the weights short
const END_SCALE: f64 = 256.0;

/// The sizes of a weighted mean of the partial sums of `n` to `n + m` terms
struct Plan {
    n: u32,
    m: u32,
    end: f64,
    /// log2 of the sum of the weights, in units of the rounding errors
    bits: f64,
}

/// `log2 |t_k|` for `k < PFQ_MAXITER`, each with the largest one up to `k`
fn log_terms(a: &[f64], b: &[f64], z: f64) -> Option<Vec<(f64, f64)>> {
    let checked = pfq_extreme(a, b);
    let mut terms = vec![(0.0, 0.0)];
    for k in 1..PFQ_MAXITER {
        let ratio = pfq_ratio::<f64>(a, b, f64::from(k - 1), checked) * z;
        let (log, max) = terms[terms.len() - 1];
        let log = log + ratio.abs().log2();
        terms.push((log, log.max(max)));
    }
    // (infinite or NaN from the first ratio on that is not normal)
    terms.last()?.0.is_finite().then_some(terms)
}

/// `_{q+1}F_q` for descending `a` and `b`
#[cold]
pub(super) fn pfq_alternating(a: &[f64], b: &[f64], z: f64) -> Option<Estimate> {
    (a.len() == b.len() + 1 && z < 0.0).then_some(())?;
    let logs = log_terms(a, b, z)?;
    let mut remaining = MAX_BIT_STEPS;
    let (num, den) = polynomials(a, b, z, &mut remaining)?;
    let width = (num[0].bits() + den[0].bits()) as f64;

    // For a result of about `2^-small`. Terms that grow like `(1 + k / n)^(growth n)` are moments
    // of a distribution at the end of `[0, |z|]`, where a small slope of `T_m` matters more: in an
    // interval wider by a factor of `1 + x`, they cost about `x + growth / sqrt(x)` per term. As
    // `growth` is an upper bound, `gain` counts only `ln(2)` times its bits.
    let plan = |n: f64, small: f64| {
        let growth = (pfq_ratio_bound_log(a, b, z, n) / z.abs()).ln().max(0.0);
        let end = (z.abs() * (1.0 + growth.powi(2).cbrt()) * END_SCALE).ceil() / END_SCALE;
        let gain = (1.0 + 2.0 / end).acosh() * LOG2_E - growth;
        let m = ((logs[n as usize].0 + small + BITS) / gain).ceil().max(1.0);
        let &(_, max) = logs.get((n + m) as usize).filter(|_| gain > 0.0)?;
        let bits = max + small + BITS + (n + m).log2();
        Some(Plan {
            n: n as u32,
            m: m as u32,
            end,
            bits,
        })
    };
    // (the tail takes two sums)
    let work = |plan: &Plan| plan.bits * f64::from(plan.n + 2 * plan.m) * width;

    let (mut small, mut total) = (0.0, 0.0);
    while small < f64::from(-MIN_SUBNORMAL_EXP) {
        let first = pfq_settled(a, b).ceil() + 1.0;
        let plans = successors(Some(first), |n| Some((n * 1.125).ceil()))
            .take_while(|&n| n < f64::from(PFQ_MAXITER))
            .filter_map(|n| plan(n, small));
        let plan = plans.min_by(|x, y| work(x).total_cmp(&work(y)))?;
        total += work(&plan);
        (total <= MAX_WORK).then_some(())?;
        let (sum, diff, weight) = weighted_sum(&num, &den, &plan)?;
        let log = |v: &BigInt| v.bits() as f64 - weight.bits() as f64;
        // log2 of the errors by the truncation and by the rounding of the terms
        let err = (log(&diff) + logs[plan.n as usize].0).max(2.0 - small - BITS);
        let missing = err + MIN_BITS - log(&sum);
        if missing <= 0.0 {
            let shift = (BITS as u64 + weight.bits()).saturating_sub(sum.bits());
            let y = to_f64(&((sum << shift) / weight), i32::try_from(shift).ok()?)?;
            return (y.abs() >= f64::MIN_POSITIVE).then(|| Estimate::new(y, f64::EPSILON));
        }
        // (and 2 for the rounding of the logarithms)
        small += missing + 2.0;
    }
    None
}

/// The weighted sum of the partial sums, its difference to that of the next ones in units of `t_n`,
/// and the sum of the weights
///
/// By Horner's scheme from the last term on, so that the rounding errors do not grow.
fn weighted_sum(num: &[BigInt], den: &[BigInt], plan: &Plan) -> Option<(BigInt, BigInt, BigInt)> {
    let &Plan { n, m, end, bits } = plan;
    let reverse = |c: &[BigInt]| {
        let mut c = shift_origin(c, (n + m - 1).cast_signed());
        c.iter_mut().skip(1).step_by(2).for_each(|c| *c *= -1);
        c
    };
    let (num, den) = (reverse(num), reverse(den));
    let (mut num, mut den) = (polynomial_values(&num), polynomial_values(&den));
    // the last weight, `2^(2m - 1) / end^m`, whose sum with the others is `T_m(1 + 2 / end)`
    let excess = f64::from(m) * ((1.0 + 2.0 / end).acosh() * LOG2_E - 2.0 + end.log2());
    let mut w = BigInt::from(1) << (bits - excess).max(0.0) as u64;
    let (mut sum, mut diff, mut weight) = (BigInt::ZERO, w.clone(), BigInt::ZERO);
    let (scaled, scale) = (BigInt::from_f64(end * END_SCALE)?, 2 * END_SCALE as u64);
    for i in (0..m).rev() {
        let (u, v) = (num(), den());
        weight += &w;
        sum = sum * &u / &v + &weight;
        let [i, m] = [i, m].map(u64::from);
        // the ratio of the sizes of the coefficients of `x^i` and `x^(i + 1)` in T_m(1 - 2 x / end)
        w = w * &scaled * ((2 * i + 1) * (i + 1)) / ((m + i) * (m - i) * scale);
        diff = diff * u / v + &w;
    }
    weight += w;
    for _ in 0..n {
        sum = sum * num() / den() + &weight;
    }
    Some((sum, diff, weight))
}
