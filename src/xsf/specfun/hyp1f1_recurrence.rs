//! Unlike in xsf (scipy/xsf#365): the backward recurrences of Boost.Math for `M(a, b, z)` with
//! non-integer `a < -1`, translated into pure Rust from
//! `boost/math/special_functions/detail/hypergeometric_1F1_recurrence.hpp` and
//! `boost/math/tools/recurrence.hpp` (Boost.Math develop @ cf949b2).
//!
//! Original header comments appear below.
//!
//! Copyright 2014 Anton Bikineev
//! Copyright 2014 Christopher Kormanyos
//! Copyright 2014 John Maddock
//! Copyright 2014 Paul Bristow
//! Distributed under the Boost
//! Software License, Version 1.0. (See accompanying file
//! LICENSE_1_0.txt or copy at <https://www.boost.org/LICENSE_1_0.txt>)
//!
//! (C) Copyright Anton Bikineev 2014
//! Use, modification and distribution are subject to the
//! Boost Software License, Version 1.0. (See accompanying file
//! LICENSE_1_0.txt or copy at <https://www.boost.org/LICENSE_1_0.txt>)

use core::ops::{Add, Div, Mul, Neg, RangeInclusive, Sub};

use super::hyperg::Term;
use crate::consts::SQRT_EPSILON;
use crate::ext::exp_rounded_times;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;

/// `policies::get_max_series_iterations<Policy>()` (the Boost default, also used by SciPy)
pub(crate) const MAX_SERIES_ITERATIONS: f64 = 1e6;

/// `max_scaling` in `hypergeometric_1F1_imp`, i.e. `lltrunc(log_max_value<T>()) - 2`
const MAX_SCALING: i64 = 707;

/// The recurrences for `b < 0` are too slow above this.
const MAX_NEG_B_STEPS: f64 = 1e5;

/// Unlike in xsf, the recurrences also run in double-double.
pub(super) trait RecurrenceReal:
    Term
    + From<f64>
    + From<Dd>
    + Add<f64, Output = Self>
    + Add<Output = Self>
    + Sub<f64, Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
{
    fn exp(self) -> Self;
    /// `self / rhs`, up to a few roundings
    fn quotient(self, rhs: Self) -> Self;
}

impl RecurrenceReal for f64 {
    fn exp(self) -> Self {
        self.exp()
    }
    fn quotient(self, rhs: Self) -> Self {
        self / rhs
    }
}

impl RecurrenceReal for Dd {
    fn exp(self) -> Self {
        self.exp()
    }
    #[inline]
    fn quotient(self, rhs: Self) -> Self {
        self.div_corrected(rhs)
    }
}

/// `hypergeometric_1F1_recurrence_a_coefficients`, i.e. DLMF 13.3.1:
/// `(b - a) M(a - 1, b, z) + (2a - b + z) M(a, b, z) - a M(a + 1, b, z) = 0`
fn recurrence_a_coefficients<T: RecurrenceReal>(a: T, b: T, z: T) -> impl Fn(i32) -> (T, T, T) {
    move |i| {
        let ai = a + f64::from(i);

        let an = b - ai;
        let bn = ai * 2.0 - b + z;
        let cn = -ai;

        (an, bn, cn)
    }
}

/// `hypergeometric_1F1_recurrence_small_b_coefficients`, i.e. DLMF 13.3.2:
/// `b (b - 1) M(a, b - 1, z) + b (1 - b - z) M(a, b, z) + z (b - a) M(a, b + 1, z) = 0`
//
// for use when we're recursing to a small b:
fn recurrence_small_b_coefficients<T: RecurrenceReal>(
    a: T,
    b: T,
    z: T,
    n: i32,
) -> impl Fn(i32) -> (T, T, T) {
    move |i| {
        let bi = b + f64::from(i + n);
        let bi_minus_1 = b + f64::from(i + n - 1);

        let an = bi * bi_minus_1;
        let bn = bi * (-bi_minus_1 - z);
        let cn = z * (bi - a);

        (an, bn, cn)
    }
}

/// `hypergeometric_1F1_recurrence_a_and_b_coefficients`, i.e.
/// `b (b - 1) M(a - 1, b - 1, z) + b (z - b + 1) M(a, b, z) - a z M(a + 1, b + 1, z) = 0`
fn recurrence_a_and_b_coefficients<T: RecurrenceReal>(
    a: T,
    b: T,
    z: T,
    offset: i32,
) -> impl Fn(i32) -> (T, T, T) {
    move |i| {
        let ai = a + f64::from(offset + i);
        let bi = b + f64::from(offset + i);

        let an = bi * (b + f64::from(offset + i - 1));
        let bn = bi * (z - (b + f64::from(offset + i - 1)));
        let cn = -ai * z;

        (an, bn, cn)
    }
}

/// `tools::apply_recurrence_relation_backward`, which solves the recurrence relation
/// `a(n) w(n-1) + b(n) w(n) + c(n) w(n+1) = 0` in the backward direction, starting from
/// `first = w(1)` and `second = w(0)`, and returns `(w(-number_of_steps), w(1-number_of_steps))`.
fn apply_recurrence_relation_backward<T: RecurrenceReal>(
    get_coefs: impl Fn(i32) -> (T, T, T),
    number_of_steps: i32,
    mut first: T,
    mut second: T,
    log_scaling: &mut i64,
) -> (T, T) {
    /// The rescaling margin for the two terms in a backward step.
    const MARGIN: f64 = 2048.0;
    /// A factor of two inside the rescaling limits, to allow for rounding in the tests.
    const SAFE_TERM: RangeInclusive<f64> =
        f64::MIN_POSITIVE * (2.0 * MARGIN)..=f64::MAX / (2.0 * MARGIN);
    for k in 0..number_of_steps {
        let (a, b, c) = get_coefs(-k);
        let rb = b.quotient(-a);
        let rc = c.quotient(-a);
        let mut left = rb * second;
        let mut right = rc * first;

        // Unlike in xsf, skip the scaling tests if both products are safely inside their limits.
        let safe = SAFE_TERM.contains(&left.norm())
            && SAFE_TERM.contains(&right.norm())
            && rb.norm().is_normal()
            && rc.norm().is_normal();
        // NOTE: `MIN_POSITIVE * MARGIN` goes first; a subnormal `MIN_POSITIVE * (a / b)` is slow.
        if !safe
            && (second.norm() != 0.0)
            && ((f64::MAX * (a / b).norm() / MARGIN < second.norm())
                || (f64::MAX * (a / c).norm() / MARGIN < first.norm())
                || (f64::MIN_POSITIVE * MARGIN * (a / b).norm() > second.norm())
                || (f64::MIN_POSITIVE * MARGIN * (a / c).norm() > first.norm()))
        {
            // Rescale everything:
            let log_scale = second.norm().ln() as i32;
            let scale = T::from(f64::from(-log_scale)).exp();
            second = second * scale;
            first = first * scale;
            *log_scaling += i64::from(log_scale);
            left = rb * second;
            right = rc * first;
        }
        // scale each part separately to avoid spurious overflow:
        let next = left + right;

        first = second;
        second = next;
    }

    (second, first)
}

/// `hypergeometric_1F1_backward_recurrence_for_negative_a`: backward recurrence on `a` from
/// `M(frac(a) + 2, b, z)` and `M(frac(a) + 1, b, z)`, for non-integer `a < 0`
fn backward_recurrence_for_negative_a(
    a: f64,
    b: f64,
    z: f64,
    m: impl Fn(f64, f64) -> Option<f64>,
    log_scaling: &mut i64,
) -> Option<f64> {
    let mut integer_part = a.trunc();
    let mut ak = a - integer_part;
    //
    // We need ak-1 positive to avoid infinite recursion below:
    //
    // NOTE: the `ak == 0` (integer `a`) branches are omitted, since `a` is never an integer here.
    ak += 2.0;
    integer_part -= 2.0;
    if ak - 1.0 == b {
        // When ak - 1 == b are recursion coefficients disappear to zero and
        // we end up with a NaN result.  Reduce the recursion steps by 1 to
        // avoid this.  We rely on |b| small and therefore no infinite recursion.
        ak -= 1.0;
        integer_part += 1.0;
    }

    // NOTE: Boost raises an evaluation error here.
    if -integer_part > MAX_SERIES_ITERATIONS {
        return None;
    }

    let first = m(ak, b)?;
    ak -= 1.0;
    let second = m(ak, b)?;
    integer_part += 1.0;

    let s = recurrence_a_coefficients(ak, b, z);

    let (second, _) =
        apply_recurrence_relation_backward(s, -integer_part as i32, first, second, log_scaling);
    Some(second)
}

/// `hypergeometric_1F1_backwards_recursion_on_b_for_negative_a`
fn backwards_recursion_on_b_for_negative_a<T: RecurrenceReal>(
    a: Dd,
    b: f64,
    z: f64,
    m: impl Fn(T, T) -> Option<T>,
    log_scaling: &mut i64,
) -> Option<T> {
    //
    // We compute
    //
    // M[a + a_shift, b + b_shift; z]
    //
    // and recurse backwards on a and b down to
    //
    // M[a, b, z]
    //
    // With a + a_shift > 1 and b + b_shift > z
    //
    // There are 3 distinct regions to ensure stability during the recursions:
    //
    // a > 0         :  stable for backwards on a
    // a < 0, b > 0  :  stable for backwards on a and b
    // a < 0, b < 0  :  stable for backwards on b (as long as |b| is small).
    //
    // We could simplify things by ignoring the middle region, but it's more efficient
    // to recurse on a and b together when we can.
    //

    debug_assert!(a.hi < -1.0); // Not tested nor taken for -1 < a < 0

    let b_shift = (z - b).trunc() + 2.0;

    let mut a_shift = (-a.hi).trunc();
    if a.hi + a_shift != 0.0 {
        a_shift += 2.0;
    }
    //
    // If the shifts are so large that we would throw an evaluation_error, try the series instead,
    // even though this will almost certainly throw as well:
    //
    // NOTE: here `None` is returned instead.
    if b_shift > MAX_SERIES_ITERATIONS || a_shift > MAX_SERIES_ITERATIONS {
        return None;
    }
    let (b_shift, a_shift) = (b_shift as i32, a_shift as i32);

    // The max we can shift on a and b together
    let mut a_b_shift = (b.min(0.0) + f64::from(b_shift)) as i32;
    let mut leading_a_shift = 3.min(a_shift); // Just enough to make a negative
    if a_b_shift > a_shift - 3 {
        a_b_shift = if a_shift < 3 { 0 } else { a_shift - 3 };
    } else {
        // Need to ensure that leading_a_shift is large enough that a will reach it's target
        // after the first 2 phases (-,0) and (-,-) are over:
        leading_a_shift = a_shift - a_b_shift;
    }
    let mut trailing_b_shift = b_shift - a_b_shift;
    if a_b_shift < 5 {
        // Might as well do things in two steps rather than 3:
        if a_b_shift > 0 {
            leading_a_shift += a_b_shift;
            trailing_b_shift += a_b_shift;
        }
        a_b_shift = 0;
        leading_a_shift -= 1;
    }

    debug_assert!(leading_a_shift > 1);
    debug_assert_eq!(a_b_shift + leading_a_shift + i32::from(a_b_shift == 0), a_shift);
    debug_assert_eq!(a_b_shift + trailing_b_shift, b_shift);

    if (trailing_b_shift == 0) && (b.abs() < 0.5) && a_b_shift != 0 {
        // Better to have the final recursion on b alone, otherwise we lose precision when b is very small:
        let diff = a_b_shift.min(3);
        a_b_shift -= diff;
        leading_a_shift += diff;
        trailing_b_shift += diff;
    }

    let (a, b, z) = (T::from(a), T::from(b), T::from(z));
    let mut first = m(a + f64::from(a_shift), b + f64::from(b_shift))?;
    //
    // It would be good to compute "second" from first and the ratio - unfortunately we are right on the cusp
    // recursion on a switching from stable backwards to stable forwards behaviour and so this is not possible here.
    //
    let mut second = m(a + f64::from(a_shift - 1), b + f64::from(b_shift))?;

    //
    // Now we have [a + a_shift, b + b_shift, z] and [a + a_shift - 1, b + b_shift, z]
    // and want to recurse until [a + a_shift - leading_a_shift, b + b_shift, z] and [a + a_shift - leadng_a_shift - 1, b + b_shift, z]
    // which is leading_a_shift -1 steps.
    //
    // NOTE: it is actually `leading_a_shift` steps.
    (second, first) = apply_recurrence_relation_backward(
        recurrence_a_coefficients(a + f64::from(a_shift - 1), b + f64::from(b_shift), z),
        leading_a_shift,
        first,
        second,
        log_scaling,
    );

    if a_b_shift != 0 {
        //
        // Now we need to switch to an a+b shift so that we have:
        // [a + a_shift - leading_a_shift, b + b_shift, z] and [a + a_shift - leadng_a_shift - 1, b + b_shift - 1, z]
        // A&S 13.4.3 gives us what we need:
        //
        {
            // local a's and b's:
            let la = a + f64::from(a_shift - leading_a_shift - 1);
            let lb = b + f64::from(b_shift);
            second = ((la + 1.0 - lb) * second - la * first) / (-lb + 1.0);
        }
        //
        // Now apply a_b_shift - 1 recursions to get down to
        // [a + 1, b + trailing_b_shift + 1, z] and [a, b + trailing_b_shift, z]
        //
        (second, first) = apply_recurrence_relation_backward(
            recurrence_a_and_b_coefficients(
                a,
                b + f64::from(b_shift - a_b_shift),
                z,
                a_b_shift - 1,
            ),
            a_b_shift - 1,
            first,
            second,
            log_scaling,
        );
        //
        // Now we need to switch to a b shift, a different application of A&S 13.4.3
        // will get us there, we leave "second" where it is, and move "first" sideways:
        //
        {
            let lb = b + f64::from(trailing_b_shift + 1);
            first = (second * (lb - 1.0) - a * first) / -(a + 1.0 - lb);
        }
    } else {
        //
        // We have M[a+1, b+b_shift, z] and M[a, b+b_shift, z] and need M[a, b+b_shift-1, z] for
        // recursion on b: A&S 13.4.3 gives us what we need.
        //
        let third = -(second * (a + 1.0 - b - f64::from(b_shift)) - first * a)
            / (b + f64::from(b_shift - 1));
        first = second;
        second = third;
        trailing_b_shift -= 1;
    }
    //
    // Finish off by applying trailing_b_shift recursions:
    //
    if trailing_b_shift != 0 {
        (second, _) = apply_recurrence_relation_backward(
            recurrence_small_b_coefficients(a, b, z, trailing_b_shift),
            trailing_b_shift,
            first,
            second,
            log_scaling,
        );
    }
    Some(second)
}

/// `e^s M(a, b, z)`, from the `b > 0` branch of `hypergeometric_1F1_divergent_fallback`.
///
/// `m(a', b')` computes the initial values `M(a', b', z)`, with `-1 < a' < 2` and `b' > z`.
/// Returns `None` if `m` does, or if more than 10^6 steps are needed.
pub(super) fn hyp1f1_neg_a(
    a: f64,
    b: f64,
    z: f64,
    s: f64,
    m: impl Fn(f64, f64) -> Option<f64>,
) -> Option<f64> {
    let mut log_scaling = 0;
    let mut result = if z < b {
        backward_recurrence_for_negative_a(a, b, z, m, &mut log_scaling)
    } else {
        backwards_recursion_on_b_for_negative_a(Dd::new(a), b, z, m, &mut log_scaling)
    }?;

    // `e^s` is applied like `e^z` for `z < 0` in `hypergeometric_1F1_imp`:
    let scaling = s.trunc();
    result *= (s - scaling).exp();
    Some(apply_log_scaling(result, log_scaling.saturating_add(scaling as i64)))
}

/// `e^s M(a, b, z)` for non-integer `b < 0` and `z > 0` by the recurrences of `hyp1f1_neg_a` in
/// double-double, if `a < -1` and binary64 agrees to half of its digits
///
/// The initial values, at `b' > z`, are accurate and in range, unlike many of `hyp1f1_neg_b`. The
/// run in binary64 detects cancellation.
pub(super) fn hyp1f1_neg_a_dd(
    a: Dd,
    b: f64,
    z: f64,
    s: f64,
    m: impl Fn(Dd, Dd) -> Option<Dd>,
) -> Option<f64> {
    (a.hi < -1.0 && (z - b).max(-a.hi) <= MAX_NEG_B_STEPS).then_some(())?;
    let m_f64 = |a: f64, b: f64| m(a.into(), b.into()).map(f64::from);
    let (mut n, mut n_f64) = (0, 0);
    let w = backwards_recursion_on_b_for_negative_a(a, b, z, &m, &mut n)?;
    let w_f64 = backwards_recursion_on_b_for_negative_a(a, b, z, m_f64, &mut n_f64)?;
    let ratio = scaled_ratio((w_f64, n_f64), (w.hi, n));
    ((ratio - 1.0).abs() <= SQRT_EPSILON).then(|| exp_rounded_times(Dd::new(s) + n as f64, w))
}

/// `w2 e^n2 / (w e^n)`
fn scaled_ratio((w2, n2): (f64, i64), (w, n): (f64, i64)) -> f64 {
    w2 / w * ((n2 - n) as f64).exp()
}

/// `result * e^log_scaling`, from `hypergeometric_1F1_imp`
fn apply_log_scaling(mut result: f64, mut log_scaling: i64) -> f64 {
    //
    // Actual result will be result * e^log_scaling.
    //
    let max_scale_factor = (MAX_SCALING as f64).exp();

    // NOTE: clamped to bound the loops; beyond that the result over- or underflows anyway,
    // since `ln|result|` is in [-745, 710).
    log_scaling = log_scaling.clamp(-3 * MAX_SCALING, 3 * MAX_SCALING);
    while !result.is_infinite() && (log_scaling > MAX_SCALING) {
        result *= max_scale_factor;
        log_scaling -= MAX_SCALING;
    }
    while log_scaling < -MAX_SCALING {
        result /= max_scale_factor;
        log_scaling += MAX_SCALING;
    }
    if log_scaling != 0 {
        result *= (log_scaling as f64).exp();
    }
    result
}

/// Unlike in xsf (scipy/xsf#365): `M(a, b, z)` by DLMF 13.3.2 backward from its values `m0` and
/// `m1` at `b + n` and `b + n + 1`, and the growth of their relative error, NaN if they aren't
/// finite.
///
/// The growth is estimated by a rerun with `m1` and every other step perturbed by `DELTA`, since
/// errors made midway can grow far more, also if that growth alternates in sign (which perturbing
/// each step would cancel). `DELTA = 2^-40` is far above rounding, yet small enough that an O(1)
/// change in the rerun, as for a result lost to rounding, gives a growth of about `1 / DELTA`, i.e.
/// an error of `2^-12` from rounding.
pub(super) fn hyp1f1_b_recurrence(
    a: f64,
    b: f64,
    z: f64,
    n: i32,
    [m0, m1]: [f64; 2],
) -> (f64, f64) {
    const DELTA: f64 = 1.0 / (1_u64 << 40) as f64;

    // `scale` multiplies `a(n)` in every other step, i.e. divides that step's result
    let run = |m1, scale: f64| {
        let mut log_scaling = 0;
        let coefs = recurrence_small_b_coefficients(a, b, z, n);
        let coefs = |i| {
            let (an, bn, cn) = coefs(i);
            (if i % 2 == 0 { an * scale } else { an }, bn, cn)
        };
        let (w, _) = apply_recurrence_relation_backward(coefs, n, m1, m0, &mut log_scaling);
        (w, log_scaling)
    };
    let (w, log_scaling) = run(m1, 1.0);
    let diff = scaled_ratio(run(m1 * (1.0 + DELTA), 1.0 + DELTA), (w, log_scaling)) - 1.0;
    (apply_log_scaling(w, log_scaling), diff.abs() / DELTA)
}

/// Relative correction to the largest term of DLMF 13.3.2 at `b + n + 1`. This estimates the seed
/// errors but misses a common factor in all three values.
fn b_recurrence_residual(a: f64, b: f64, z: f64, n: i32, m: [f64; 3]) -> f64 {
    let (an, bn, cn) = recurrence_small_b_coefficients(a, b, z, n + 1)(0);
    let terms = [an * m[0], bn * m[1], cn * m[2]];
    terms.iter().sum::<f64>().abs() / terms.map(f64::abs).into_iter().fold(0.0, f64::max)
}

/// Unlike in xsf (scipy/xsf#365): `hyp1f1_b_recurrence` for non-integer `b < 0` from `b + n > 0` if
/// its estimated relative error is at most `TOL`, first trying a farther start (with an estimated
/// rounding error up to 1e-12) where the series of `M(a, b + n, z)` hardly cancels if `a z < 0`.
///
/// `None` for `b < -MAX_NEG_B_STEPS`.
pub(super) fn hyp1f1_neg_b(a: f64, b: f64, z: f64, m: impl Fn(f64) -> f64) -> Option<f64> {
    const TOL: f64 = 1e-10;
    let from = |n: f64, max_rounding| {
        // `m` can be slow, so stop at the first non-finite initial value
        let initial = |k| Some(m(b + (n + k))).filter(|m| m.is_finite());
        let (m0, m1) = (initial(0.0)?, initial(1.0)?);
        let (hg, growth) = hyp1f1_b_recurrence(a, b, z, n as i32, [m0, m1]);
        (f64::EPSILON * (growth + n) <= max_rounding).then_some(())?;
        // The initial values can be inaccurate or subnormal.
        let residual = b_recurrence_residual(a, b, z, n as i32, [m0, m1, initial(2.0)?]);
        // By linearity, if m1 contributes a fraction g, m0 contributes 1 - g. Estimate |g| by the
        // perturbed run and use |g| + |1 - g| <= 1 + 2 |g|.
        ((1.0 + 2.0 * growth) * residual + f64::EPSILON * n <= TOL).then_some(hg)
    };
    let n = -b.floor();
    if n > MAX_NEG_B_STEPS {
        return None;
    }
    let b_far = if z > 0.0 { -a * z } else { a * -z / (1.0 - z) };
    let n_far = (b_far - b).ceil();
    if a * z < 0.0
        && n_far > n
        && n_far <= n + 1e3
        && let Some(hg) = from(n_far, 1e-12)
    {
        return Some(hg);
    }
    from(n, TOL)
}
