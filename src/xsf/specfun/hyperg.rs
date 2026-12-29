//! Confluent hypergeometric functions, translated into pure Rust from `xsf/cpu/specfun/specfun.h`
//! (scipy/xsf@da3630b).

use core::cell::{LazyCell, OnceCell};
use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, LN_2, PI};
use core::ops::{Add, ControlFlow, Div, Mul, RangeInclusive, Sub};

use num_bigint::BigInt;

use super::hyp1f1_negative_b::hyp1f1_large_neg_b;
use super::hyp1f1_recurrence::{
    MAX_SERIES_ITERATIONS, hyp1f1_b_recurrence, hyp1f1_neg_a, hyp1f1_neg_a_dd, hyp1f1_neg_b,
};
use super::{SPECFUN_INF, cgama, gamma2, psi_spec};
use crate::consts::{DENORM_MIN, EGAMMA, EPSILON_SQ, LN_EPSILON, MIN_SUBNORMAL_EXP, SQRT_EPSILON};
use crate::ext::{
    Scaled, abs_gamma_ratio_dd, add_exp, cancelling_polynomial, exp_rounded_times, fixed,
    gamma_quot, ln_abs_gamma_ratio_dd, ln_dd, ln_gamma, mul_gamma_ratio, quadpack::quad_unimodal,
};
use crate::numpy::sinc;
use crate::utils::{
    integer_distance, is_neg_int, is_nonpos_int, mul_exp, neg_if_odd, next_down_nonneg, pow2,
};
use crate::xsf::bessel::cyl_bessel_j_f64;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::consts::{MACHEP, MAXGAM, MAXLOG};
use crate::xsf::cephes::dd_real::{
    DoubleDouble as Dd, dd, frexp_f64, ldexp_f64, quick_two_sum, two_prod, two_sum,
};
use crate::xsf::cephes::{LGAM_STIRLING_MIN, gamma, rgamma};
use crate::xsf::cexpm1;
use crate::xsf::complex::Num;
use crate::xsf::digamma_plain;
use crate::xsf::phase::{Quadrant, reduce_radians_dd, sinpi_dd};
use crate::xsf::tools::{int_x86, kahan_step};
use crate::xsf::trig::cephes_sinpi;
use crate::xsf::{Hyp1F1Arg, cospi, sinpi};
use crate::{exprel, gammaln, gammasgn, hyp0f1};

/// The cost bound of `hyp1f1_sum`, of the sum in `chgm` for non-integer `b < 0`, of an overflowing
/// sum in `chgul`, and of `hypu_neg_x`
const MAX_TERMS: i32 = 100_000;

// Allow for DD roundoff per series step and f64 roundoff in the final rotation.
pub(super) const CCHG_DD_ROUNDOFF: f64 = 32.0 * EPSILON_SQ;
pub(super) const CCHG_ROTATION_ROUNDOFF: f64 = 8.0 * f64::EPSILON;
const CCHG_SEED_TERMS: i32 = 500;
/// Below this radius, division by b + n can make the series ratio subnormal.
const CCHG_TINY_Z: f64 = f64::MIN_POSITIVE * MAX_TERMS as f64;
// Cap work on the Taylor and Laguerre trials, and the entry to the double-double series trial.
pub(super) const CCHG_TRIAL_TERMS: i32 = 500;
// Cap the terms of the double-double series in `cchg`; the cap keeps every sampled fix.
const CCHG_DD_SERIES_TERMS: i32 = 4096;
// The overflow test at (591.5, -39.1, 6240 + 4690i) needs about 94 million bit steps. The same cap
// on |Re z| keeps the binary exponent of the Kummer factor in range.
const MAX_BIT_STEPS: i32 = 1 << 27;
const CCHG_CANCELLATION_BITS: i32 = 7;
const CCHG_CANCELLATION_LIMIT: f64 = pow2(CCHG_CANCELLATION_BITS);

/// The largest relative error estimate of `hyp1f1_series` with which `cchg` skips a forward
/// recurrence (for large b and real z > 0, the estimate is about
/// `4 (1 + |a z / b|) eps`)
const SKIP_RECURRENCE_TOL: f64 = CCHG_CANCELLATION_LIMIT * f64::EPSILON;
const CENTERED_MIN_CANCELLATION: f64 = CCHG_CANCELLATION_BITS as f64 * LN_2;
// Cap wider trials by the magnitude of the first series term after reflection.
const CCHG_BAND: RangeInclusive<f64> = 2.0 * CENTERED_MIN_CANCELLATION..=100.0;

/// Above this `|a|`, `hyp1f1_neg_b` is only tried if `chgm` gives NaN, as its initial values can
/// be slow there (e.g. a polynomial of degree `-a`)
const NEG_B_MAX_A: f64 = 1e5;

/// The relative error above which a series is replayed in double-double
pub(super) const REPLAY_TOL: f64 = 1e-13;

/// The largest relative error bound that `chgm_neg_x_asymptotic` (and `cchg_asymptotic`) accepts
/// (its bounds are at least 3x the actual errors, and up to about 100 eps for `|a|, |b| <= 100`)
const HYP1F1_ASYMPTOTIC_TOL: f64 = 128.0 * f64::EPSILON;
const CCHG_ASYMPTOTIC_REMAINDER_TOL: f64 = f64::EPSILON / 8.0;
const CCHG_ASYMPTOTIC_MIN_RADIUS: f64 = (f64::MANTISSA_DIGITS - 1) as f64 * LN_2;
/// The most terms of DLMF 13.7.2 that `chgm_neg_x_asymptotic` (and `cchg_asymptotic` per sum) sums
const HYP1F1_ASYMPTOTIC_MAX_TERMS: u32 = 64;
/// Roundoff allowance for `remainder_bound`. The relative condition numbers of `exp(w)` and `nu^k`
/// are `w <= MAXLOG` and `k <= 2048`. Together they amplify a relative error of `128 u` in each
/// argument to less than `2^19 u` to first order (`u = eps / 2`), within `2^-30`.
const BOUND_SLACK: f64 = 1.0 + 1.0 / pow2(30);
/// Exponent limit for DLMF 13.7.5 in the real and complex `hyp1f1` expansions.
const MAX_BOUND_EXP: f64 = 64.0;

/// The (exact) factor that keeps polynomial recurrences and series terms in range.
pub(super) const LOG2_SCALE: i32 = 512;
pub(super) const SCALE: f64 = pow2(LOG2_SCALE);

/// From this `x0` down, `chgm` applies `e^x0` gradually, as it nears the subnormals (`e^-708.4`)
const GRADUAL_EXP_X0: f64 = -700.0;

/// The term `t_j` of the series DLMF 13.2.2 without its factor `z`, from `t_(j-1)`.
///
/// With `b + (j - 1)`, since `b + j - 1` loses the digits of `b` near 0, -1, -2, ...
fn kummer_term<T: Mul<f64, Output = T> + Div<f64, Output = T>>(t: T, a: f64, b: f64, j: i32) -> T {
    let n = f64::from(j - 1);
    t * (a + n) / (f64::from(j) * (b + n))
}

/// The ratio `q_n = (a + n) |z| / ((n + 1) (b + n))`, with `|q_n| = |t_n+1 / t_n|` for the terms
/// of DLMF 13.2.2, or `None` if the terms can grow again after `t_n`: if `|q_n| >= 1` or
/// `b + n < |z|`, e.g. for tiny `a`. Otherwise they can't, because `(n + 1) (b + n) +- (a + n) |z|`
/// increase for `n >= N`.
fn term_ratio(a: f64, b: f64, abs_z: f64, n: f64) -> Option<f64> {
    let q = (a + n) / (n + 1.0) * (abs_z / (b + n));
    (q.abs() < 1.0 && b + n >= abs_z).then_some(q)
}

/// Past the pole, |(a + n)/(n + 1)| is bounded by its current value or its limit 1.
pub(super) fn term_ratio_bound(a: f64, b: f64, abs_z: f64, n: f64) -> Option<f64> {
    let denom = b + n;
    if denom < abs_z {
        return None;
    }
    let factor = (a + n).abs() / (n + 1.0);
    let z_ratio = abs_z / denom;
    let q = if abs_z < CCHG_TINY_Z && factor > 1.0 {
        (factor * (abs_z * SCALE)) / (denom * SCALE)
    } else {
        factor.max(1.0) * z_ratio
    };
    // If the envelope reaches 1, check the actual next ratio and the envelope one step later.
    let q = if q >= 1.0 && factor < 1.0 {
        (factor * z_ratio).max(abs_z / (b + (n + 1.0)))
    } else {
        q
    };
    (q < 1.0).then_some(q)
}

/// The series term `t / SCALE^k` as `(t, term, |term|)`, where `t` with `norm(t) = |t|` is first
/// scaled by `SCALE` (raising `k`) if it is below `TINY`, and back once it is `TINY SCALE` again.
///
/// Unlike in xsf (scipy/xsf#544), for `b < 0` the terms of DLMF 13.2.2 can underflow before they
/// grow again near `n = -b`, and that part of the sum would be lost, or rebuilt from a few bits.
fn rescale_term<T: Copy + Default + Mul<f64, Output = T>>(
    mut t: T,
    norm: impl Fn(T) -> f64,
    k: &mut u32,
) -> (T, T, f64) {
    // far enough from the subnormals for the double-double products to be exact
    const TINY: f64 = pow2(-900);
    let mut abs_t = norm(t);
    if (f64::MIN_POSITIVE..TINY).contains(&abs_t) {
        (t, abs_t, *k) = (t * SCALE, abs_t * SCALE, *k + 1);
    } else if *k > 0 && abs_t >= TINY * SCALE {
        (t, abs_t, *k) = (t * (1.0 / SCALE), abs_t * (1.0 / SCALE), *k - 1);
    }
    match *k {
        0 => (t, t, abs_t),
        // below 2^-1075 the term rounds to 0, which is slow to get by an underflow
        1 if abs_t >= pow2(LOG2_SCALE - 1075) => {
            let term = t * (1.0 / SCALE);
            (t, term, norm(term))
        },
        _ => (t, T::default(), 0.0),
    }
}

/// Whether the terms `t_m` (`m > n`) of DLMF 13.2.2 are 0, as for `a = 0, -1, ...`, where it is a
/// polynomial of degree `-a`
fn series_ended(a: f64, n: f64) -> bool {
    is_nonpos_int(a) && n >= -a
}

/// Whether the terms `t_m` (`m > n`) of DLMF 13.2.2 after a negligible `t_n` are negligible: if
/// they are 0 (see `series_ended`) or can't grow again (see `term_ratio`), or, for non-integer
/// `b < 0` where they can near `m = -b`, if they sum to at most `2 |t_n|`.
///
/// Since `|a + m| <= |b + m| + d` with `d = |a - b|`, `|t_m+1 / t_m| <= s = 2 |z| / (n + 1)` if
/// `|b + m| >= d`. So if `s <= 1/2`, they only grow for the (at most `2d + 2`) `m` with
/// `|b + m| < d`, by at most `16^d (1 + d / e)^2` in all, with `e` the distance of `b` to the
/// integers. It thus suffices that the `k` terms before shrink by `(2d + 4) 16^d (1 + d / e)^2`.
///
/// Likewise, `|t_m+1 / t_m| <= h / |b + m|` with `h = c |z|`, if `c >= max(|a + j| / (j + 1), 1)`
/// for all `j >= m`. That is at most 1/2 if `|b + m| >= 2h`, and the (at most `4h + 1`) other
/// terms grow by at most `e^(2h) (1 + 2h / e)^2` in all. So it also suffices that the `k` terms
/// before those shrink by `(4h + 4) e^(2h) (1 + 2h / e)^2`, e.g. for `|z|` far below `-b`.
///
/// `a_err` widens `d` and `c` to cover any `a` within `a_err` of the given one; `series_ended` and
/// `term_ratio` still use the given `a`.
fn rest_is_negligible(a: f64, a_err: f64, b: f64, abs_z: f64, n: f64) -> bool {
    let d = (a - b).abs() + a_err;
    let s = 2.0 * abs_z / (n + 1.0);
    let k = (-b - d).ceil() - n;
    let e = integer_distance(b);
    let growth = (2.0 * d + 4.0).ln() + d * 16_f64.ln() + 2.0 * (d / e).ln_1p();
    // c(j) bounds |a + m| / (m + 1) for m >= j; the h from c(n) gives a later j, for a smaller h
    let c = |j: f64| (((a + j).abs() + a_err) / (j + 1.0)).max(1.0);
    let h = c(n.max(-b - 2.0 * c(n) * abs_z)) * abs_z;
    let k_h = (-b - 2.0 * h).ceil() - n;
    let growth_h = (4.0 * h + 4.0).ln() + 2.0 * h + 2.0 * (2.0 * h / e).ln_1p();
    series_ended(a, n)
        || term_ratio(a, b, abs_z, n).is_some()
        || (s <= 0.5 && k > 0.0 && -k * s.ln() >= growth)
        || (k_h > 0.0 && k_h * LN_2 >= growth_h)
}

/// `M(-m, -n, z)` terminates at `m <= n`, before the first zero denominator.
pub(super) fn hyp1f1_pole_poly(a: f64, b: f64, z: C64) -> Option<C64> {
    if !(b.is_finite()
        && is_nonpos_int(b)
        && is_nonpos_int(a)
        && b <= a
        && a >= -MAX_SERIES_ITERATIONS)
    {
        return None;
    }
    Some(if a == 0.0 || z == C64::ZERO {
        C64::ONE
    } else if a == -1.0 {
        // Near the root, z.re and b are within a factor of two, so the subtraction is exact.
        if z.re <= b * 0.5 && z.re * 0.5 >= b {
            (z - b) / (-b)
        } else {
            1.0 - z / b
        }
    } else {
        let (degree, abs_z) = (-a as i32, z.norm());
        let series = hyp1f1_series::<false>(a, b, z, C64::ONE, 0.0, Some(degree))
            .filter(|&(sum, err)| sum.is_finite() && err <= (sum * SQRT_EPSILON).norm());
        // Without cancellation, `err` is about 4ε times the index of the largest terms (<= |z|).
        let peak = abs_z.clamp(1.0, f64::from(degree));
        if series.is_some_and(|(sum, err)| err <= SKIP_RECURRENCE_TOL * peak * sum.norm()) {
            series
        } else {
            pole_poly_terms(a, b, abs_z, degree)
                .and_then(|terms| cchg_pole_poly_dd(a, b, z, terms))
                .or(series)
        }
        .map_or(C64::NAN, |(sum, _)| sum)
    })
}

/// The number of terms of `hyp1f1_pole_poly` after the first until the rest sum to at most 2ε², or
/// `None` if a term overflows
fn pole_poly_terms(a: f64, b: f64, abs_z: f64, degree: i32) -> Option<i32> {
    let mut size = 1.0;
    // For b <= a the ratios |t_(n+1) / t_n| decrease with n.
    let terms = (0..degree).map(f64::from).find(|&n| {
        let ratio = abs_z * ((a + n) / (b + n)) / (n + 1.0);
        size *= ratio;
        !size.is_finite() || (ratio <= 0.5 && size <= EPSILON_SQ)
    });
    size.is_finite()
        .then_some(terms.map_or(degree, |n| n as i32))
}

/// The polynomial `P = M(-m, -n, x)` for `0 < m <= n` (cf. `hyp1f1_pole_poly`): its terms if they
/// lose at most a rounding, which they always do for `x >= 0` (where they have one sign), else
/// `chgm_pole_poly_kummer`.
fn chgm_pole_poly(a: f64, b: f64, x: f64) -> f64 {
    if a == -1.0 {
        // `1 - x / b`, exact near its root `x = b`, where the subtraction is exact
        (x - b) / -b
    } else if x.is_infinite() {
        // the leading term
        x.powf(-a)
    } else if a == b && b < -MAX_SERIES_ITERATIONS {
        // e^x up to degree -a: the rest is negligible for |x| <= -a / 8 and both overflow above,
        // and below, no sum here ends within the cost bound
        if x >= a / 8.0 { x.exp() } else { f64::NAN }
    } else if a < b - a && b < -MAX_SERIES_ITERATIONS && x >= b / 8.0 {
        // `Q` of `chgm_pole_poly_kummer`, as `|R / Q| <= |x|^(1 - b) e^-x / (1 - b)!` is negligible
        terminating_poly_sum(b - a, b, -x, x).map_or(f64::NAN, |(q, _)| q)
    } else {
        match terminating_poly_sum(a, b, x, 0.0) {
            // (for x >= 0 the sum is only NaN if it overflows)
            Some((p, _)) if x >= 0.0 && p.is_nan() => f64::INFINITY,
            Some((p, err)) if x >= 0.0 || err <= f64::EPSILON * p.abs() => p,
            _ => chgm_pole_poly_kummer(a, b, x).unwrap_or(f64::NAN),
        }
    }
}

/// `e^l M(a, b, x)` for `b <= a <= 0` from its terms up to degree `-a`, and its error bound.
fn terminating_poly_sum(a: f64, b: f64, x: f64, l: f64) -> Option<(f64, f64)> {
    if a == 0.0 {
        return Some((l.exp(), 0.0));
    }
    let next_term = |t: Dd, n: f64| t * (Dd::new(a + n) * x / (Dd::new(b + n) * (n + 1.0)));
    // Pad the bound (a+n)/(b+n) <= a/b for four roundings through the tail-ratio division.
    let radius = x.abs() * (a / b) * (1.0 + 4.0 * f64::EPSILON);
    // A sum takes O(radius) terms; one that may overflow (of terms up to e^(radius + l)) is counted
    // as -a, to leave large degrees to `chgm_pole_poly_kummer` at once. For b < -10^6, no more than
    // `MAX_TERMS` of them; else the degrees, -a here and a - b there, are at most 10^6.
    let terms = if radius + l > MAXLOG {
        -a
    } else {
        (-a).min(2.0 * radius)
    };
    if b < -MAX_SERIES_ITERATIONS && terms > f64::from(MAX_TERMS) {
        return None;
    }
    let (p, err) = hyp1f1_sum::<_, false>(a, b, radius, next_term, Dd::ONE, l, Some(-a as i32))?;
    Some((p.hi, err))
}

/// `P = M(-m, -n, x)` of `chgm_pole_poly` as `P = Q + R` with
///
/// - `Q = e^x M(m - n, -n, -x)`,
/// - `R = c (-x)^(n + 1) M(n - m + 1, n + 2, x)`, `c = (-1)^m (n - m)! m! / (n! (n + 1)!)`,
///
/// whose series terms have one sign for `x < 0`: as `b -> -n` in `M(a, b, x) = e^x M(b - a, b, -x)`
/// (DLMF 13.2.39), the terms `k <= n` on the right give `Q`, and the terms `k > n` tend to
/// `e^x c (-x)^(n + 1) M(m + 1, n + 2, -x) = R` (DLMF 13.2.39 again).
fn chgm_pole_poly_kummer(a: f64, b: f64, x: f64) -> Option<f64> {
    // Q, with e^x in the sum where that would overflow, as in `chgm_series`
    let l = if x > GRADUAL_EXP_X0 { 0.0 } else { x };
    let (q, err_q) = terminating_poly_sum(b - a, b, -x, l)?;
    // (none if it underflows)
    let q = Scaled::new(q, 0, err_q / q).map(|q| q.with_l(Dd::new(x - l)));

    // R, with `M(n - m + 1, n + 2, x) = e^x M(alpha, beta, y)` for `(alpha, beta, y) =
    // (m + 1, n + 2, -x)`, as `e^(x - x0)` times the sum `e^x0 M(alpha, beta, y)`, which stays
    // normal: `x0 = x`, unless that puts the largest term below `e^GRADUAL_EXP_X0` (which
    // `t_0 = 1` rules out for `x > GRADUAL_EXP_X0`), then `x0 = -ln_t`
    //
    // (`ln_t` estimates the log of the largest term `t_k` at the `k` where the continuous ratio
    // `t_(k+1) / t_k = (alpha + k) y / ((beta + k) (k + 1))` is 1, the larger root of
    // `k^2 + (beta + 1 - y) k + beta - alpha y`)
    let (alpha, beta, y) = (1.0 - a, 2.0 - b, -x);
    let x0 = if x > GRADUAL_EXP_X0 {
        x
    } else {
        let h = (beta + 1.0 - y) / 2.0;
        let k = ((h * h + alpha * y - beta).sqrt() - h).max(0.0);
        let ln_t = gammaln(alpha + k) - gammaln(alpha) + gammaln(beta) - gammaln(beta + k)
            + k * y.ln()
            - gammaln(k + 1.0);
        if x + ln_t > GRADUAL_EXP_X0 { x } else { -ln_t }
    };
    let (tail, err_tail) = chgm_series(alpha, beta, y, x0).filter(|&(t, _)| t.is_normal())?;
    let r =
        Scaled::new(neg_if_odd(a, tail), 0, err_tail / tail)?.with_l(ln_dd(y) * (1.0 - b) + x - x0);
    // |c| = gamma(a - b + 1) gamma(1 - a) / (gamma(1 - b) gamma(2 - b))
    let [num, den] = [[a - b + 1.0, 1.0 - a], [1.0 - b, 2.0 - b]].map(|g| g.map(Dd::new));
    let r = mul_gamma_ratio(num, den, || Some(r))?;

    let (p, err) = add_exp(q.into_iter().chain([r]))?.to_f64();
    // where `e^x M(alpha, beta, y)` is subnormal or rounds to 0, only if `P` keeps half of its
    // digits
    (err <= SQRT_EPSILON || (tail * (x - x0).exp()).is_normal()).then_some(p)
}

// M(1, 2, z) for Re z > ln(f64::MAX).
#[cold]
#[inline(never)]
fn cchg_exprel_large(z: C64) -> C64 {
    if !z.re.is_finite() {
        return (z.exp() - 1.0) / z;
    }
    // Unlike in xsf, divide before scaling by exp(z.re) so that it does not overflow first.
    (C64::cis(z.im) / z).mul_exp(z.re)
}

// M(1, 2, z) = (exp(z) - 1) / z for nonzero z.
fn cchg_exprel(z: C64) -> C64 {
    // Allow at most four bits of cancellation in either Smith numerator.
    const CANCELLATION_LIMIT: f64 = 16.0;

    if !(z.re.abs() < 1.0 && z.im.is_finite()) {
        if z.re > MAXLOG {
            return cchg_exprel_large(z);
        }
        return (z.exp() - 1.0) / z;
    }
    if z.im.abs() < 1.0 {
        return cexpm1(z) / z;
    }

    let (s, c) = z.im.sin_cos();
    let e = z.re.exp();
    let rounded = c64(e * c - 1.0, e * s);
    if c <= 0.5 || rounded.re.abs() > SQRT_EPSILON {
        return rounded / z;
    }

    // Unlike in xsf, avoid subtracting 1 from a rounded cosine near multiples of 2π.
    let exp_minus_one = z.re.exp_m1();
    let one_minus_cos = s * s / (1.0 + c);
    let re = exp_minus_one.mul_add(c, -one_minus_cos);
    let im = rounded.im;
    let r = z.re / z.im;
    let re_bound = (exp_minus_one * c).abs() + one_minus_cos;
    if re.mul_add(r, im).abs() >= (im.abs() + r.abs() * re_bound) / CANCELLATION_LIMIT
        && im.mul_add(r, -re).abs() >= ((im * r).abs() + re_bound) / CANCELLATION_LIMIT
    {
        let result = c64(re, im) / z;
        if result.re.abs() >= 2.0 * f64::MIN_POSITIVE && result.im.abs() >= 2.0 * f64::MIN_POSITIVE
        {
            return result;
        }
    }
    rounded / z
}

/// `M(a, b, z)` with relative error at most `HYP1F1_ASYMPTOTIC_TOL` by DLMF 13.7.2,
/// after DLMF 13.2.39 for `Re z < 0`. The two terms are scaled in log space.
fn cchg_asymptotic(a: Dd, b: Dd, z: C64, abs_w: f64) -> Option<C64> {
    let reflected = z.re < 0.0;
    let b_a = b - a;
    // `|b - 2q| = |b - 2a|`, rounded up
    let r = (b_a - a).hi.abs() * BOUND_SLACK;
    let (q, p, w) = if reflected { (b_a, a, -z) } else { (a, b_a, z) };
    // `ln |Gamma(q) / Gamma(p) w^(p - q) e^-w|`, the log ratio of the leading prefactors. Each sum
    // needs `eps / 8` relative to the larger prefactor only.
    let ln_ratio = gammaln(q.hi) - gammaln(p.hi) + (p.hi - q.hi) * abs_w.ln() - w.re;
    let [slack_u, slack_e] = [-ln_ratio, ln_ratio].map(|l| l.exp().max(1.0));
    if cchg_asymptotic_rejects(p, q, abs_w, if p.hi < q.hi { slack_u } else { slack_e }) {
        return None;
    }
    let sum = |g, h, v, slack| cchg_partial_sum(g, h, v, abs_w, r, b.hi, slack);
    let (sum_u, sum_e) = (sum(p, q, -w, slack_u)?, sum(q, p, w, slack_e)?);
    let connection = CchgAsymptoticConnection::new(b, w)?;
    let (y, err_y) = connection.evaluate(p, q, reflected, ln_ratio, sum_u, sum_e)?;
    let im = w.im.abs();
    // Unlike in xsf, take Im from Im(z) M′(Re z) (DLMF 13.3.15) if Im(z)/|z| is subnormal, as
    // the power phase then loses bits before its final scaling.
    if im > 0.0 && im < f64::MIN_POSITIVE * abs_w {
        Some(cchg_asymptotic_repair_im(a, b, z, abs_w, y, err_y).unwrap_or(y))
    } else {
        Some(y)
    }
}

/// Lower-bound term ratios (by AM-GM and integration) to reject sums that cannot converge
/// within the term cap to `slack` times their tolerance. The remainder bound is at least twice
/// the first omitted term.
fn cchg_asymptotic_rejects(p: Dd, q: Dd, abs_w: f64, slack: f64) -> bool {
    let h1 = p.hi.max(q.hi) - 1.0;
    let g = p.hi.min(q.hi);
    h1 >= 0.0 && g < 0.0 && !is_nonpos_int(g) && {
        let n = f64::from(HYP1F1_ASYMPTOTIC_MAX_TERMS);
        let min_rel = (n + 1.0) * (CCHG_ASYMPTOTIC_REMAINDER_TOL / 2.0) * slack;
        let c = (h1 - g).min(abs_w);
        (h1.sqrt() + (-g).sqrt()).powi(2) > min_rel.powf(1.0 / n) * abs_w
            || c + c * (abs_w.ln() - c.ln()) - abs_w > min_rel.ln()
    }
}

pub(super) type CchgSum = (C64, f64);
type CchgSeed = OnceCell<Option<(ComplexDd, f64)>>;

/// DLMF 13.7.3 for `U(h, b, -v)` up to the first term `t_n` that is zero or whose remainder
/// bound is below `slack eps / 8`, and the sum's error bound, or zero at a pole of `Gamma(g)`.
/// That `t_n` is added as well, for the smaller of the components. Otherwise, if a remainder bound
/// is available, the sum through the smallest term visited, with its error bound.
fn cchg_partial_sum(
    g: Dd,
    h: Dd,
    v: C64,
    abs_w: f64,
    r: f64,
    b: f64,
    slack: f64,
) -> Option<CchgSum> {
    if is_nonpos_int(g.hi) {
        return (g.lo == 0.0).then_some((C64::ZERO, 0.0));
    }
    let bound = remainder_bound(r, b, g.hi * h.hi, -v, abs_w, MAX_BOUND_EXP);
    let (mut t, mut tail, mut abs_t, mut err) = (C64::ONE, C64::ZERO, 1.0, 0.0);
    let mut smallest = (f64::INFINITY, 0.0, C64::ZERO, 0.0);
    let inv = 1.0 / v;
    for n in 1..=HYP1F1_ASYMPTOTIC_MAX_TERMS {
        let (n, k) = (f64::from(n), f64::from(n - 1));
        let ratio = (h + k).hi * (-g + (k + 1.0)).hi / (k + 1.0);
        t = t * ratio * inv;
        abs_t *= ratio.abs() / abs_w;
        tail += t;
        let s = 1.0 + tail;
        let abs_s = s.norm_sqr().sqrt();
        // (8 roundings per term and step, and 2 per sum)
        err += 8.0 * n * MACHEP * abs_t + 2.0 * MACHEP * tail.norm_sqr().sqrt();
        let tol = CCHG_ASYMPTOTIC_REMAINDER_TOL * slack * abs_s;
        // (the remainder bound is at least `2 |t_n|`)
        let remainder = match &bound {
            _ if ratio == 0.0 => Some(0.0),
            Some(c_n) if 2.0 * abs_t <= tol => Some(c_n(n) * abs_t),
            _ => None,
        };
        if let Some(rem) = remainder.filter(|&rem| rem <= tol) {
            return Some((s, err + rem + abs_t + MACHEP * abs_s));
        }
        if abs_t < smallest.0 {
            smallest = (abs_t, n, s, err);
        }
        if !(err <= HYP1F1_ASYMPTOTIC_TOL * slack * abs_s) {
            break;
        }
    }
    let (abs_t, n, s, err) = smallest;
    let c_n = bound.filter(|_| s != C64::ZERO)?;
    Some((s, err + c_n(n) * abs_t + abs_t + MACHEP * s.norm()))
}

type CchgTerm = (Dd, C64, f64);

/// Logarithmic magnitude, phase and Gamma factor shared by the two connection terms.
struct CchgAsymptoticConnection {
    b: f64,
    ln_gb: Dd,
    w: C64,
    ln_w: Dd,
    axis: f64,
    delta: Dd,
    near_cut: bool,
}

impl CchgAsymptoticConnection {
    fn new(b: Dd, w: C64) -> Option<Self> {
        let k = frexp_f64(w.linf_norm()).1;
        let (x, y) = (Dd::new(ldexp_f64(w.re, -k)), Dd::new(ldexp_f64(w.im, -k)));
        let ln_w = ln_dd(x * x + y * y).mul_pwr2(0.5) + Dd::LN_2 * f64::from(k);
        // Express -arg(w) on the upper lip as a displacement from the nearer coordinate axis.
        let im = w.im.abs();
        let (axis, delta) = if im > w.re {
            (-1.0, x.atan2_stirling(y.abs()))
        } else {
            (0.0, -y.abs().atan2_stirling(x))
        };
        // The Stokes transition has angular width O(1/sqrt(|w|)), or transverse width
        // O(sqrt(Re w)). The unit coefficient in this near-cut heuristic is a choice.
        let near_cut = im <= w.re.sqrt();
        let ln_gb = ln_abs_gamma_ratio_dd([b], [])?;
        Some(Self {
            b: b.hi,
            ln_gb,
            w,
            ln_w,
            axis,
            delta,
            near_cut,
        })
    }

    /// `Gamma(b) / Gamma(g) w^-h e^(e w)` times the sum `s` as `exp(l) m`, with the relative error
    /// bound of `m`
    fn term(&self, g: Dd, h: Dd, e: f64, sum: CchgSum, dd: bool, axis: f64) -> Option<CchgTerm> {
        let (s, err_s) = sum;
        if s == C64::ZERO {
            return Some((Dd::new(f64::NEG_INFINITY), s, 0.0));
        }
        let approx = if dd { None } else { ln_gamma(g) };
        let (ln_rg, err_rg) = match approx {
            Some((v, _, err)) if err.is_finite() => (-v, err),
            _ => (ln_abs_gamma_ratio_dd([], [g])?, MACHEP),
        };
        let h_ln_w = h * self.ln_w;
        let l = self.ln_gb + ln_rg - h_ln_w + e * self.w.re;
        // (with exact zeros on the imaginary axis). Include the lateral connection phase here
        // so that a subnormal exponent multiplies the full angle. Split off exact quarter turns
        // before adding the displacement, which can be much smaller than an ulp of pi/2.
        let steps = axis.abs().max(1.0);
        let anchor = (h.hi * steps).round() / steps;
        let angle = (h - anchor) * (axis * Dd::FRAC_PI_2 + self.delta) + anchor * self.delta;
        // Near the cut combine the small power and exponential phases before rounding.
        let (angle, exponential) = if self.near_cut {
            (angle + e * self.w.im.abs(), C64::ONE)
        } else {
            (angle, C64::cis(e * self.w.im))
        };
        let (sin, cos) = angle.sin_cos();
        let quadrant = Quadrant::from_index(((anchor * axis) % 4.0) as i64 as u64);
        let (cos, sin) = quadrant.rotate(sin, cos);
        let rotation = c64(cos, sin * self.w.im.signum());
        let m = s * rotation * exponential * (gammasgn(self.b) * gammasgn(g.hi));
        // (the roundings of the Gamma ratio, `l`, the angle, `cis` and the products)
        let err_l = MACHEP + err_rg + 8.0 * MACHEP * MACHEP * (h_ln_w.hi.abs() + l.hi.abs());
        // (`angle` errs by `h` times the error of `delta`, below 2^-72: the roundings of the f64
        // tail of `atan_reduced`, weighted by powers of r^2 <= 1/256, total at most 9u 2^-20 / 5,
        // and its remainder and double-double operations fit in the rest)
        let err_phase = pow2(-72) * h.hi.abs() + 16.0 * MACHEP;
        Some((l, m, err_s / s.norm() + err_l + err_phase))
    }

    /// The combined value and its absolute error bound, if the bound meets the tolerance.
    fn evaluate(
        &self,
        p: Dd,
        q: Dd,
        reflected: bool,
        ln_ratio: f64,
        sum_u: CchgSum,
        sum_e: CchgSum,
    ) -> Option<(C64, f64)> {
        let e = if reflected { -1.0 } else { 0.0 };
        let axis = self.axis;
        let algebraic_axis = if self.near_cut { axis } else { axis + 2.0 };
        // (`1 / Gamma(p)` in double-double only where the first term can exceed `eps` times
        // the second)
        let precise = ln_ratio > LN_EPSILON;
        let (l_u, m_u, err_u) = self.term(p, q, e, sum_u, precise, algebraic_axis)?;
        let (l_e, m_e, err_e) = self.term(q, p, e + 1.0, sum_e, true, axis)?;
        let l_max = if l_u.hi >= l_e.hi { l_u } else { l_e };
        // (leaving out `exp(d.lo)` for `d = l - l_max <= 0` errs by at most `u |d| e^d <= u / e`;
        // keep the linear correction for relative accuracy when this term supplies a small
        // component)
        let scaled = |l: Dd, m: C64| {
            if m == C64::ZERO {
                m
            } else {
                let d = l - l_max;
                let scale = d.hi.exp();
                m * d.lo.mul_add(scale, scale)
            }
        };
        let (m_u, m_e) = (scaled(l_u, m_u), scaled(l_e, m_e));
        // (with the roundings of `scaled`, at most `3u`, and of the combination below, at most `5u`
        // for `m_u` and `u` for the sum)
        let err = (err_u + 9.0 * MACHEP) * m_u.norm() + (err_e + 4.0 * MACHEP) * m_e.norm();
        // DLMF 13.2.41 with the lower signs for `Im w > 0` and the upper ones for `Im w < 0`.
        // Near the cut use their average and charge the omitted lateral phase to its error.
        let (m, err) = if self.near_cut {
            let sin = if self.w.im == 0.0 { 0.0 } else { sinpi(q.hi) };
            // (rounding `q` moves the connection phase by at most `pi |q.lo|`)
            let err_q = sin.abs() + PI * q.lo.abs();
            (m_e + cospi(q.hi) * m_u, err + err_q * m_u.norm())
        } else {
            (m_e + m_u, err)
        };
        let y = exp_rounded_times_parts(l_max, m.re, m.im);
        // (with the rounding of `y`, and an absolute one if subnormal)
        let rel_err = err / m.norm() + MACHEP;
        let magnitude = y.norm().clamp(f64::MIN_POSITIVE, f64::MAX);
        let err_y = rel_err * magnitude + DENORM_MIN;
        (err_y <= HYP1F1_ASYMPTOTIC_TOL * magnitude).then_some((y, err_y))
    }
}

/// The value with its imaginary part repaired by DLMF 13.3.15 if its error bound permits.
fn cchg_asymptotic_repair_im(a: Dd, b: Dd, z: C64, abs_w: f64, y: C64, err_y: f64) -> Option<C64> {
    // Preserve b - a through the shifts. The real fallback requires exact f64 inputs.
    let (a1, b1) = (a + 1.0, b + 1.0);
    let m1 = cchg_asymptotic(a1, b1, c64(z.re, 0.0), abs_w)
        .map(|m| m.re)
        .or_else(|| (a1.lo == 0.0 && b1.lo == 0.0).then(|| z.re.hyp1f1(a1.hi, b1.hi)))?;
    let repaired = c64(y.re, z.im * (a.hi / b.hi * m1));
    // (as `|repaired - M| <= |repaired - y| + err_y`)
    let err_repaired = (repaired.im - y.im).abs() + err_y;
    let magnitude = repaired.norm().clamp(f64::MIN_POSITIVE, f64::MAX);
    (err_repaired <= HYP1F1_ASYMPTOTIC_TOL * magnitude).then_some(repaired)
}

/// `m ≈ M(a, b, z)`, with `Im` replaced by `Im z (a / b) F_1` (DLMF 13.3.15) for
/// `F_k = M(a + k, b + k, Re z)` if the estimated relative error of `F_1` is within
/// `HYP1F1_ASYMPTOTIC_TOL`, the omitted odd terms of the Taylor expansion about `Re z < 0` are
/// below `eps / 5` of it, and `m.im` differs from it by more than twice `HYP1F1_ASYMPTOTIC_TOL`
/// and one subnormal.
pub(crate) fn hyp1f1_near_axis_im(a: f64, b: f64, z: C64, m: C64) -> C64 {
    let (x, y) = (z.re, z.im);
    // `cchg` evaluates the closed forms for a = 0, b and -1 directly.
    if !(x < 0.0 && b > -1.0 && y != 0.0 && y.abs() <= SQRT_EPSILON && ![0.0, b, -1.0].contains(&a))
    {
        return m;
    }
    // |a + 1 + i| / (b + 1 + i) <= r for all i >= 0, as b + 1 > 0
    let r = ((a.abs() + 1.0) / (b + 1.0)).max(1.0);
    let ry2 = (r * y) * (r * y);
    // (the bound on |F_k / F_1| below is at least 1, as |F_1| <= e^(x + ρ |x|) termwise)
    if ry2 > f64::EPSILON {
        return m;
    }
    // F_1 = M(a + 1, b + 1, x) = e^x M(c, b + 1, -x) (DLMF 13.2.39), with an error estimate
    let (b1, c) = (Dd::new(b) + 1.0, Dd::new(b) - a);
    let asymptotic = if -x < CCHG_ASYMPTOTIC_MIN_RADIUS {
        None
    } else {
        cchg_asymptotic(Dd::new(a) + 1.0, b1, c64(x, 0.0), -x)
    };
    // (the series takes about -x terms)
    let Some(f1) = asymptotic.map(|m1| m1.re).or_else(|| {
        (x > GRADUAL_EXP_X0)
            .then(|| chgm_series_dd(c, b1, -x, x))
            .flatten()
            .filter(|&(f1, err)| err <= HYP1F1_ASYMPTOTIC_TOL * f1.abs())
            .map(|(f1, _)| f1)
    }) else {
        return m;
    };
    let c = c.hi;
    // Bound |F_k / F_1| for k >= 1: by 1 if c > 0 (M(c, b + k, -x) has positive terms that
    // decrease with k), else termwise by e^(x + ρ |x|) / |F_1| with ρ = max(1, |c| / (b + 1)).
    let ratio = if c > 0.0 {
        1.0
    } else {
        (x * (1.0 - (-c / (b + 1.0)).max(1.0))).exp() / f1.abs()
    };
    let im = y * (a / b * f1);
    if ry2 * ratio <= f64::EPSILON
        && (m.im - im).abs() > (2.0 * HYP1F1_ASYMPTOTIC_TOL * im.abs()).max(DENORM_MIN)
    {
        c64(m.re, im)
    } else {
        m
    }
}

/// Kummer's M with real parameters and a complex argument.
pub(crate) fn cchg(a: f64, b: f64, z: C64) -> C64 {
    let (chg, err) = cchg_impl(a, b, z, None, false);
    // Unlike in xsf, replace a result that may have lost half the digits by DLMF 13.2.42, by DLMF
    // 13.2.39, or for b < 0 by `cchg_neg_b`. Also retry DLMF 13.2.39 if rounding b - a distorts a
    // numerator factor.
    let uncertain = !(err <= SQRT_EPSILON * chg.norm());
    if uncertain && let Some((s, _)) = hyp1f1_large_neg_b(a, b, z) {
        return s;
    }
    match cchg_reflected_retry(a, b, z, chg, uncertain) {
        Some(series) if uncertain || cchg_series_replaces(chg, series) => series.0,
        None if uncertain && b < 0.0 => cchg_neg_b(a, b, z).unwrap_or(chg),
        _ => chg,
    }
}

/// `e^z M(b - a, b, -z)` (DLMF 13.2.39) in double-double with exact `b - a`, and its error bound.
fn cchg_reflected_dd(a: f64, b: f64, z: C64, r: f64) -> Option<CchgSum> {
    // The geometric tail bound needs b + n >= |z|.
    let limit = CCHG_DD_SERIES_TERMS;
    if !(r <= b + f64::from(limit)) {
        return None;
    }
    let ak = Dd::new(b) - a;
    // (Dd * Dd takes one two_prod, Dd * f64 two)
    let w = ComplexDd(Dd::new(-z.re), Dd::new(-z.im));
    let next = |t: ComplexDd, n| t.scale(kummer_ratio_corrected(ak, b, n)) * w;
    let phase = ComplexDd::cis(z.im);
    let (sum, err) =
        hyp1f1_sum_impl::<_, false>(ak.hi, b, r, next, phase, z.re.min(0.0), None, limit)?;
    if !(sum.norm().is_normal() && err.is_finite()) {
        return None;
    }
    if z.re <= 0.0 {
        return Some(round_dd((sum, err)));
    }
    let s = exp_rounded_times_parts(Dd::new(z.re), sum.0, sum.1);
    let err = mul_exp(err, z.re) + MACHEP * s.norm();
    (s.is_finite() && err.is_finite()).then_some((s, err))
}

/// For `b < 0`, by DLMF 13.2.41, or in fixed point if that fails or one component is tiny relative
/// to the other
fn cchg_neg_b(a: f64, b: f64, z: C64) -> Option<C64> {
    cchg_endpoints(a, b, z, z.norm(), C64::NAN)
        .filter(|s| !(s.min_component_abs() < SQRT_EPSILON * s.norm()))
        .or_else(|| cchg_fixed(a, b, z))
}

/// Retry the reflected series with the exact `b - a`, as in `chgm_neg_b`.
fn cchg_reflected_retry(a: f64, b: f64, z: C64, chg: C64, uncertain: bool) -> Option<CchgSum> {
    (z.re < 0.0).then_some(())?;
    let ak = Dd::new(b) - a;
    let r = z.norm();
    // A rounded integer b - a ends the series early. Rounding other b - a = 1 - m + δ, |δ| <= 1/2,
    // with b > 0 moves e^z times the terms k >= m of the reflected series of DLMF 13.2.2 by at most
    // |ak.lo| e^Re z r^m / ((b)_m (1 - q)) if q = r / (b + m) < 1.
    let applies = !is_nonpos_int(b)
        && (rounding_ratio(ak) > REPLAY_TOL || uncertain)
        && (b < 0.0 || is_nonpos_int(ak.hi) || {
            let m = 1.0 - ak.hi.round();
            let ln_shift = ak.lo.abs().ln() + z.re + m * r.ln()
                - (gammaln(b + m) - gammaln(b))
                - (1.0 - r / (b + m)).ln();
            !(ln_shift <= (REPLAY_TOL * chg.norm()).ln())
        });
    applies.then_some(())?;
    let (s, err) = cchg_reflected_dd(a, b, z, r)?;
    let mag = s.norm();
    (err <= SQRT_EPSILON * mag).then_some((s, err + SKIP_RECURRENCE_TOL * mag))
}

/// Complex Kummer series, transformations and recurrences.
// Unlike in xsf, return an absolute error estimate for the final fixed-point retry.
fn cchg_impl(mut a: f64, b: f64, mut z: C64, seed: Option<&CchgSeed>, is_seed: bool) -> CchgSum {
    // ===================================================
    // Purpose: Compute confluent hypergeometric function
    //          M(a,b,z) with real parameters a, b and a
    //          complex argument z
    // Input :  a --- Parameter
    //          b --- Parameter
    //          z --- Complex argument
    // Output:  CHG --- M(a,b,z)
    // Routine called: CGAMA for computing complex ln[Г(x)]
    // ===================================================

    let ci = C64::I;
    let mut a0 = a;
    // NOTE: `a1 = a; z0 = z;` are omitted: they are only used for the dead stores
    // `a = a1; z = z0;` at the end.
    let mut chg = C64::ZERO;
    let rounded = |s: C64| (s, f64::EPSILON * s.l1_norm());
    // Unlike in xsf, check a = 0 and z = 0 before the poles of b (DLMF 13.2.2).
    if a == 0.0 || z == C64::ZERO {
        return (C64::ONE, 0.0);
    }
    // `int_x86` maps |b| >= 2^31 to INT_MIN, which wraps on negation and catches b = -2^31.
    if b == f64::from(int_x86(b.abs()).wrapping_neg()) {
        // Unlike in xsf, return infinity directly at these poles.
        return (C64::INFINITY, f64::INFINITY);
    }
    if a == -1.0 {
        return rounded(1.0 - z / b);
    }
    if a == b {
        return rounded(z.exp());
    }
    // Unlike in xsf, require a - b = 1 exactly, not only after rounding.
    if two_sum(a, -b) == (1.0, 0.0) {
        return rounded((1.0 + z / b) * z.exp());
    }
    if (a == 1.0) && (b == 2.0) {
        return rounded(cchg_exprel(z));
    }
    if (a == f64::from(a as i32)) && (a < 0.0) {
        // NOTE: for a = -2^31, `(int)(-a)` is UB (see `int_x86`), so the loop doesn't run and the
        // result is 1. The C++ `k < (m + 1)` is written as `1..=m`:
        // for m = INT_MAX (a = -(2^31 - 1)) `m + 1` overflows (UB), and g++ -O2 then also runs
        // ~2^31 iterations (i.e. treats it as `k <= m`), giving NaN.
        let m = int_x86(-a);
        // Unlike in xsf, check terminating sums for cancellation when b < 0.
        if b < 0.0 && m >= 2 {
            let well_conditioned = b <= a && {
                let y = z.im.abs();
                // The sector width is at most 8/3, including the same-quadrant quadratics.
                f64::from(m - 1) * (0.5 * y) <= z.re || {
                    let r = z.re.abs() + y;
                    // The last case has three nonnegative real parts and a tail mass below 1.
                    r <= 0.5 || y <= z.re && r * (a / b) <= 1.5
                }
            };
            if !well_conditioned {
                return rounded(cchg_terminating_checked(a, b, z, m));
            }
            if m <= 3 {
                return rounded(cchg_terminating::<false>(a, b, z, m).0);
            }
        }
        // Unlike in xsf, beyond the Laguerre recurrence cap try the real series fallbacks.
        if a < -MAX_SERIES_ITERATIONS
            && b > 0.0
            && z.is_real()
            && z.re > 0.0
            && let Some(hg) = cchg_long_polynomial_retry(a, b, z.re)
        {
            return rounded(c64(hg, 0.0));
        }
        // Unlike in xsf, for b > 0 and m > 3 (up to cubics, the sum is accurate away from the
        // roots) use the Laguerre recurrence of `chgm_poly` where the second term outgrows the
        // first, (m - 1) |z|_inf > 2 (b + 1), unless the terms c_j (-z)^j, c_j > 0, have phases
        // within m |ph(-z)| <= m |Im z| / -Re z <= 1, where their sum doesn't cancel.
        let recurrence = cchg_laguerre_recurrence(f64::from(m), b, z);
        chg = match recurrence.then(|| laguerre_poly(m, b, z)) {
            Some((p, _, e)) if p.is_finite() => p.ldexp(-e),
            _ => cchg_terminating::<false>(a, b, z, m).0,
        };
        // Unlike in xsf, retry an overflowing sum with the recurrence.
        if !recurrence && !chg.is_finite() {
            chg = cchg_laguerre_poly(m, b, z, chg, f64::INFINITY);
        }
        rounded(chg)
    } else {
        let (original_a, original_z) = (a, z);
        let mut neg_b_series = None;
        let mut retry_series = false;
        let mut retry_half_plane = false;
        let r = z.norm();
        let mut reflected = z.re < 0.0;
        if reflected {
            a = b - a;
            a0 = a;
            z = -z;
        }
        // Unlike in xsf, try a centered series after reflection when recurrence may cancel.
        let recurrence_a = a.abs();
        let y = z.im.abs();
        let centered =
            original_a > 0.0 && b > r && recurrence_a * y >= CENTERED_MIN_CANCELLATION * b;
        // The Laguerre bound requires positive parameters.
        let laguerre_params = original_a.min(b) >= 1.0 && original_a.max(b) <= f64::from(MAX_TERMS);
        let laguerre = y > f64::EPSILON * r && laguerre_params;
        let band = (centered || laguerre) && CCHG_BAND.contains(&(recurrence_a * (r / b)));
        // Factor r - |Re z| to avoid subtracting nearly equal radii.
        let try_centered = centered
            && (band || a >= CENTERED_MIN_CANCELLATION)
            && recurrence_a * (y / b) * (y / (r + z.re.abs())) >= CENTERED_MIN_CANCELLATION;
        let centered_sum = || cchg_centered(original_a, b, original_z, band);
        if try_centered && let Some(s) = centered_sum() {
            return rounded(s);
        }
        // Unlike in xsf, try double-double Taylor and Laguerre series in the band.
        let trial = if band && laguerre {
            cchg_taylor_dd::<false>(original_a, b, original_z, r)
                .or_else(|| cchg_laguerre(original_a, b, original_z))
        } else if (CCHG_ASYMPTOTIC_MIN_RADIUS..=f64::MAX).contains(&r) {
            // Unlike in xsf, try a bounded expansion at the original parameters before forming
            // recurrence seeds, with truncation targets weighted by the leading prefactors.
            cchg_asymptotic(Dd::new(original_a), Dd::new(b), original_z, r)
        } else {
            None
        };
        if let Some(s) = trial {
            return (s, HYP1F1_ASYMPTOTIC_TOL * s.l1_norm());
        }
        // Unlike in xsf, away from the negative real axis (|Re z| <= |Im z|), first try the series
        // (DLMF 13.2.2) at the original arguments if its terms are at most those of the reflected
        // one (2a <= b, b > 0).
        let unreflected = (reflected && b > 0.0 && 2.0 * original_a <= b && z.re.abs() <= y)
            .then(|| hyp1f1_series::<false>(original_a, b, original_z, C64::ONE, 0.0, None))
            .flatten()
            .filter(|&(sum, err)| sum.is_finite() && err.is_finite());
        if let Some((s, err)) = unreflected
            && err <= SKIP_RECURRENCE_TOL * s.norm()
        {
            return (s, err);
        }
        let mut nl = 0;
        let mut la = 0;
        if a >= 2.0 {
            nl = 1;
            // NOTE: `(int)a` is UB for a >= 2^31 (see `int_x86`). `la + 1` overflows (and wraps, as
            // with g++) for a in [2^31 - 1, 2^31).
            la = int_x86(a);
            // Unlike in xsf, try the series before a forward recurrence with b < 0.
            if b < 0.0 {
                // Check for a decreasing tail at the estimated work horizon.
                let n = (a + f64::from(2 * CCHG_SEED_TERMS)).min(f64::from(MAX_TERMS));
                neg_b_series = term_ratio_bound(original_a, b, r, n)
                    .and_then(|_| {
                        hyp1f1_series::<true>(original_a, b, original_z, C64::ONE, 0.0, None)
                    })
                    .filter(|&(sum, err)| sum.is_finite() && err.is_finite());
                if let Some((sum, err)) = neg_b_series
                    && err <= SKIP_RECURRENCE_TOL * sum.norm()
                {
                    return (sum, err);
                }
                // Unlike in xsf, try DLMF 13.2.39 in double-double when the direct series cancels.
                if !reflected
                    && neg_b_series.is_none_or(|(s, err)| err > REPLAY_TOL * s.norm())
                    && let Some((s, err)) = cchg_reflected_dd(original_a, b, original_z, r)
                {
                    if err <= f64::EPSILON * s.norm() {
                        return (s, err);
                    }
                    if neg_b_series.is_none_or(|(_, prev)| err < prev) {
                        neg_b_series = Some((s, err));
                    }
                }
                // Unlike in xsf, use the real `hyp1f1` on the real axis, where the recurrence can
                // lose all digits.
                if y == 0.0
                    && let m = original_z.re.hyp1f1(original_a, b)
                    && !m.is_nan()
                {
                    return rounded(c64(m, 0.0));
                }
            }
            a -= f64::from(la.wrapping_add(1));
        }
        let negative = seed.is_none() && original_a < 0.0 && y > 0.0;
        let small = r < CCHG_ASYMPTOTIC_MIN_RADIUS;
        let large = negative && r >= CCHG_ASYMPTOTIC_MIN_RADIUS;
        // Unlike in xsf, for b < 0 < a and Re z < 0, track the errors of the recurrence, as it can
        // lose all digits.
        let mixed_signs = seed.is_none() && reflected && b < 0.0 && original_a > 0.0 && y > 0.0;
        let track = seed.is_some() || large || negative && reflected || mixed_signs;
        let mut estimate = f64::INFINITY;
        // Unlike in xsf, estimate seed errors from weighted terms or the first omitted terms.
        let mut seeds = [(C64::ZERO, 0.0); 2];
        // ns = 0;  (dead store)
        // the sum of |crg|
        let mut rs = 1.0;
        let mut ended = false;
        for initial in &mut seeds[..=nl] {
            if a0 >= 2.0 {
                a += 1.0;
            }
            if r < 20.0 + b.abs() || a < 0.0 {
                // The convergence cutoff of the xsf (Zhang & Jin) series
                const TOL: f64 = 1e-15;
                chg = C64::ONE;
                let mut chw = C64::ZERO;
                let mut crg = C64::ONE;
                // Unlike in xsf (scipy/xsf#454), a negligible term only ends the sum if the terms
                // can't grow again (see `term_ratio`). Otherwise the sum up to the first one is used
                // if the sum doesn't end, or if the later terms are below its rounding error.
                let mut early = None;
                ended = false;
                rs = 1.0;
                let (mut weighted, mut partial) = (0.0, 0.0);
                estimate = f64::INFINITY;
                for j in 1..=CCHG_SEED_TERMS {
                    crg = kummer_term(crg, a, b, j) * z;
                    chg += crg;
                    let magnitude = crg.l1_norm();
                    rs += magnitude;
                    let size = chg.l1_norm();
                    if track {
                        weighted += f64::from(j) * magnitude;
                        partial += size;
                    }
                    // Unlike in xsf, skip the convergence test for large terms. The factor 4 covers
                    // the L1 norm and rounding in the addition and subtraction.
                    let large_term = magnitude > 4.0 * TOL * size && size.is_normal();
                    if !large_term && ((chg - chw) / chg).norm() < TOL {
                        if let Some(q) = term_ratio(a, b, r, f64::from(j)) {
                            ended = true;
                            if !track {
                                break;
                            }
                            // As in hyp1f1_sum, with an extra u per addition. For positive seeds
                            // bound each affected suffix by the final and preceding partial sums.
                            weighted += rs;
                            if a >= 0.0 {
                                weighted = weighted.min(1.0 + partial + f64::from(j - 1) * size);
                            }
                            estimate = f64::EPSILON * (4.0 * weighted + 0.5 * partial)
                                + magnitude * q.abs() / (1.0 - q.abs());
                            break;
                        }
                        early.get_or_insert((chg, j));
                    }
                    chw = chg;
                }
                // Unlike in xsf, replace an unfinished sum at b < 0 unless its tail is negligible
                // even past -b, the real cancellation fallback below applies, or the result
                // underflows (it may seed the recurrence in a).
                if !ended
                    && b < 0.0
                    && (a >= 0.0 || y != 0.0)
                    && !early.is_some_and(|(_, j)| rest_is_negligible(a, 0.0, b, r, f64::from(j)))
                    && let Some(s) = cchg_neg_b(original_a, b, original_z)
                        .filter(|s| s.linf_norm() >= f64::MIN_POSITIVE)
                {
                    return rounded(s);
                }
                if let Some((s, _)) = early
                    && (!ended || (chg - s).l1_norm() <= f64::EPSILON * rs)
                {
                    estimate += (chg - s).l1_norm();
                    chg = s;
                }
            } else {
                const ASYMPTOTIC_TERMS: i32 = 8;
                // y = 0.0;  (dead store)
                let cg1 = cgama(c64(a, 0.0), 0);
                let cg2 = cgama(c64(b, 0.0), 0);
                let cg3 = cgama(c64(b - a, 0.0), 0);
                let mut cs1 = C64::ONE;
                let mut cs2 = C64::ONE;
                let mut cr1 = C64::ONE;
                let mut cr2 = C64::ONE;
                for i in 1..=ASYMPTOTIC_TERMS {
                    cr1 = -cr1 * (a + f64::from(i) - 1.0) * (a - b + f64::from(i))
                        / (z * f64::from(i));
                    cr2 = cr2 * (b - a + f64::from(i) - 1.0) * (f64::from(i) - a)
                        / (z * f64::from(i));
                    cs1 += cr1;
                    cs2 += cr2;
                }
                let y = z.im;
                // DLMF 13.7.2, with the sign of ph z (Re z >= 0 here)
                let ns = if y > 0.0 { 1 } else { -1 };
                let mut cfac = (f64::from(ns) * ci * PI * a).exp();
                if y == 0.0 {
                    cfac = c64((PI * a).cos(), 0.0);
                }
                let p1 = (cg2 - cg3).exp() * z.powf(-a) * cfac;
                let p2 = (cg2 - cg1 + z).exp() * z.powf(a - b);
                chg = p1 * cs1 + p2 * cs2;
                // Unlike in xsf, drop the log-gamma phase roundoff on the real axis.
                if y == 0.0 {
                    chg.im = 0.0;
                }
                let (last, next) = (f64::from(ASYMPTOTIC_TERMS), f64::from(ASYMPTOTIC_TERMS + 1));
                // the first omitted terms, times `next r`
                let omitted = (p1 * cr1).norm() * ((a + last) * (a - b + next)).abs()
                    + (p2 * cr2).norm() * ((b - a + last) * (next - a)).abs();
                // Unlike in xsf, a nonfinite result exceeds every tolerance for b > 0.
                let nonfinite = b > 0.0 && !chg.is_finite();
                let exceeds = |bound: f64| nonfinite || !(omitted <= next * r * bound);
                estimate = omitted / (next * r);
                // Unlike in xsf, account for rounding πb in cgama near a reflection pole.
                let pole = b < 0.0 && integer_distance(b) <= -b * SQRT_EPSILON;
                if pole || large && nl != 0 && exceeds(HYP1F1_ASYMPTOTIC_TOL * chg.norm()) {
                    estimate = f64::INFINITY;
                }
                let dd_series =
                    original_a > 0.0 && original_a < b && b >= f64::MIN_POSITIVE / EPSILON_SQ;
                // (`cchg_series_dd` takes at least 2r terms)
                if dd_series && (small || !reflected && 2.0 * r <= f64::from(CCHG_TRIAL_TERMS)) {
                    // Unlike in xsf, retry the defining series when the first omitted terms
                    // are appreciable.
                    let scale = if y == 0.0 {
                        chg.re.abs()
                    } else {
                        chg.min_component_abs()
                    };
                    retry_series |= exceeds(f64::EPSILON * scale);
                } else if dd_series && reflected && nl == 0 && !(band && laguerre) {
                    // Unlike in xsf, try Taylor expansion about Re z.
                    if let Some(s) = cchg_im_taylor(original_a, b, original_z, estimate, chg) {
                        return rounded(s);
                    }
                } else if nl == 0 || b < 0.0 {
                    // Unlike in xsf, retry the series in Re z >= 0 below (for a >= 2 and b > 0,
                    // the series in a replaces the forward recurrence).
                    retry_half_plane |= exceeds(HYP1F1_ASYMPTOTIC_TOL * chg.norm());
                }
            }
            *initial = (chg, estimate);
        }
        let mut error = f64::EPSILON * rs;
        let recurrence_tight = if a0 >= 2.0 {
            let series = (b > 0.0)
                .then(|| hyp1f1_series::<false>(a0, b, z, C64::ONE, 0.0, None))
                .flatten()
                .filter(|&(_, err)| err.is_finite());
            match series {
                // Unlike in xsf, skip the recurrence if it takes at least as many steps as the
                // series can take terms and the series' error bound is tight.
                Some((s, err)) if la > MAX_TERMS && err <= SKIP_RECURRENCE_TOL * s.norm() => {
                    (chg, estimate) = (s, err);
                },
                _ => {
                    // A retained recurrence differs by at most twice the series bound.
                    let tight =
                        series.is_some_and(|(s, e)| 4.0 * e <= SQRT_EPSILON * s.linf_norm());
                    (chg, estimate) =
                        cchg_forward_a(a, b, z, seeds, la, track && (seed.is_some() || !tight));
                    // Unlike in xsf (scipy/scipy#5349), the series (DLMF 13.2.2) replaces the
                    // forward recurrence in a above if they differ by more than twice the series'
                    // error bound.
                    if let Some((s, err)) = series {
                        // Count a gap between the two, up to the series' bound, as lost digits.
                        let diff = (chg - s).norm();
                        error = error.max(diff.min(err));
                        if !chg.is_finite() || diff > 2.0 * err {
                            (chg, estimate) = (s, err);
                        }
                    }
                },
            }
            // Include any discrepancy with the retained recurrence. The bound doesn't cover
            // rounding b - a or applying the Kummer factor.
            let bound = series.map(|(s, err)| err + (chg - s).norm());
            estimate = estimate.min(bound.unwrap_or(f64::INFINITY));
            !reflected && bound.is_some_and(|e| e <= SKIP_RECURRENCE_TOL * chg.linf_norm())
        } else {
            false
        };
        let mut cancellation = rs / chg.l1_norm();
        if reflected {
            // Unlike in xsf, retry an unsettled or cancelling reflected polynomial with the
            // Laguerre recurrence and apply e^z to the scaled result.
            let m = -a0;
            if !(ended && cancellation <= CCHG_CANCELLATION_LIMIT)
                && is_neg_int(a0)
                && two_sum(b, -original_a).1 == 0.0
                && cchg_laguerre_recurrence(m, b, z)
                && let (p, d, e) = laguerre_poly(m as i32, b, z)
                && p.is_finite()
                // Near zeros of M, cap the roundoff proxy eps |z M'(z) / M(z)| = eps |m d / p| at
                // eps^(2/3).
                && m * d.norm() * f64::EPSILON.cbrt() <= p.norm()
            {
                let l = Dd::LN_2 * f64::from(-e) - z.re;
                let m = p * C64::cis(-z.im);
                return rounded(exp_rounded_times_parts(l, m.re, m.im));
            }
            let scale = (-z).exp();
            let scale_norm = scale.norm();
            error *= scale_norm;
            estimate *= scale_norm;
            chg *= scale;
            // Unlike in xsf, retry failed or subnormally scaled reflections with Laguerre or,
            // when `b - a` rounding is small enough, the scaled Kummer series.
            let lost = b > 0.0
                && !(chg.is_finite() && scale_norm.is_normal() && chg.linf_norm().is_normal());
            if lost
                && laguerre_params
                && !band
                && let Some(s) = cchg_laguerre(original_a, b, original_z)
            {
                return rounded(s);
            }
            if (retry_half_plane || lost && rounding_ratio(Dd::new(b) - original_a) <= SQRT_EPSILON)
                && let Some(pair) = hyp1f1_series::<false>(a0, b, z, C64::cis(-z.im), -z.re, None)
                    .filter(|&series| cchg_series_replaces(chg, series))
            {
                (chg, estimate) = pair;
            }
            // Unlike in xsf, use that series if the result disagrees with it or is nonfinite.
            if let Some((s, err)) = unreflected.filter(|&series| cchg_series_replaces(chg, series))
            {
                (a, z, reflected, chg, error, ended) =
                    (original_a, original_z, false, s, err, true);
                cancellation = err / (f64::EPSILON * s.l1_norm());
                estimate = err;
            }
        } else if retry_half_plane
            && let Some((s, err)) = hyp1f1_series::<false>(a0, b, z, C64::ONE, 0.0, None)
                .filter(|&series| cchg_series_replaces(chg, series))
        {
            (chg, estimate) = (s, err);
        }
        // Unlike in xsf, for Re z < 0, sum DLMF 13.2.39 in double-double if digits were lost, or if
        // the trials above failed for a, b > 0. Use it if both components are accurate (one is O(a)
        // for tiny a). Uncertain seeds are refined with the recurrence instead.
        if !is_seed
            && original_z.re < 0.0
            && y > 0.0
            && (!(error <= REPLAY_TOL * chg.norm()) || original_a.min(b) > 0.0 && !small)
            && let Some((s, err)) = cchg_reflected_dd(original_a, b, original_z, r)
            && err <= REPLAY_TOL * s.min_component_abs()
        {
            return (s, err);
        }
        let cancels = a < 0.0 && !(ended && cancellation <= CCHG_CANCELLATION_LIMIT);
        let real_fallback = cancels && y == 0.0;
        // Unlike in xsf, retry uncertain seeds or the original series in double-double. Keep full
        // division at large radii or when the last measured cancellation (of the series or the
        // recurrence seeds) costs over half the binary64 significand.
        let one_correction = small && cancellation * SQRT_EPSILON <= 1.0;
        let sum_dd = |a: f64| {
            let z = original_z;
            let next = |t: ComplexDd, n: f64| {
                let ratio = if one_correction {
                    kummer_ratio_corrected(Dd::new(a), b, n)
                } else {
                    kummer_ratio_dd(a, b, n)
                };
                t.scale(ratio).mul_components(z.re, z.im)
            };
            let one = ComplexDd(Dd::ONE, Dd::ZERO);
            hyp1f1_sum_impl::<_, false>(a, b, r, next, one, 0.0, None, CCHG_DD_SERIES_TERMS)
                .filter(|series| series.0.to_c64().is_finite())
        };
        let retry = |s: C64, err| !s.is_finite() || !(err <= SQRT_EPSILON * s.linf_norm());
        // Start where the solution of DLMF 13.3.1 ceases to be recessive.
        let step_count = |c: f64| {
            let a_c = (b + r) / 2.0 * ((b + r) / (2.0 * r)).min(1.0);
            let steps = ((c - a_c).ceil() + 1.0).min(c.floor());
            (2.0..=f64::from(MAX_TERMS))
                .contains(&steps)
                .then_some(steps)
        };
        // Unlike in xsf, replay DLMF 13.2.2 if roundoff or a finite error estimate exceeds
        // tolerance. An infinite estimate can mean the seed errors were not tracked. With
        // `mixed_signs`, the estimate only selects the retry by `cchg_neg_b` below.
        let inexact = {
            let tol = REPLAY_TOL * chg.norm();
            !(error <= tol) || !mixed_signs && estimate.is_finite() && estimate > tol
        };
        let mut retry_dd = small && !real_fallback && !retry_series && inexact;
        if a < 0.0 && !real_fallback {
            // Unlike in xsf, if the series cancels by more than `CCHG_CANCELLATION_LIMIT` per
            // step, retry with the forward recurrence in a (DLMF 13.3.1) from just below `a_c`,
            // and use it if it is finite and within twice the series' rounding error estimate,
            // or if the series is NaN.
            // Recur on M(c, b, -z) with c = b - a, the original a if reflected. Otherwise, the
            // seeds M(a + k, b, z) = e^z M(c - k, b, -z) (DLMF 13.2.39) give M(a, b, z).
            let (c, sign) = if reflected {
                (original_a, -1.0)
            } else {
                (b - a, 1.0)
            };
            if let Some(steps) = step_count(c)
                && !(cancellation <= CCHG_CANCELLATION_LIMIT * steps)
            {
                // Unlike in xsf, retry before the recurrence in the oscillatory region, where both
                // reflected seeds can lose all digits.
                let saddle = (z.re + b) * 0.5;
                if reflected
                    && b < 0.0
                    && z.re >= y
                    && saddle >= CCHG_ASYMPTOTIC_MIN_RADIUS
                    && 2.0 * saddle * saddle <= c * z.re
                    && let Some(s) = cchg_neg_b(original_a, b, original_z)
                {
                    return rounded(s);
                }
                let args = [steps, steps - 1.0].map(|k| original_a + sign * k);
                // Unlike in xsf, reuse the seeds' DD series, including their low parts.
                let dd = [CchgSeed::new(), CchgSeed::new()];
                let tracked = large || original_z.re < 0.0;
                let seeds = [0, 1]
                    .map(|i| cchg_impl(args[i], b, original_z, tracked.then_some(&dd[i]), true));
                // Unlike in xsf, track the errors for b < 0 if those of the series are too large.
                let check = b < 0.0 && retry(chg, error);
                let forward = |pair| {
                    cchg_forward_a(c - steps + 1.0, b, -z, pair, steps as i32, track || check)
                };
                let (mut s, mut err) = forward(seeds);
                // Unlike in xsf, the rough estimates of the seeds can dominate that of a
                // `mixed_signs` recurrence, so retry it with seeds from DLMF 13.2.39 in
                // double-double.
                if mixed_signs
                    && retry(s, err)
                    && let [Some(u), Some(v)] = args.map(|a| cchg_reflected_dd(a, b, original_z, r))
                {
                    (s, err) = forward([u, v]);
                }
                // Linear growth from the turning point can warrant refining the seeds. Use the
                // propagated estimate to decide whether the result itself needs a retry.
                if large
                    && (retry(s, err) || seeds.into_iter().any(|(v, e)| retry(v, steps * e)))
                    && let [Some(u), Some(v)] =
                        [0, 1].map(|i| *dd[i].get_or_init(|| sum_dd(args[i])))
                    && let refined = [u, v].map(round_dd)
                    && refined != seeds
                    && let (t, e) = forward(refined)
                    && e < err
                {
                    let diff = (s - t).norm();
                    let agrees = diff <= steps * f64::EPSILON * t.norm();
                    (s, err) = if agrees { (s, e + diff) } else { (t, e) };
                    // Unlike in xsf, keep the low parts through long recurrences where rounding the
                    // seeds alone can exceed the series tolerance.
                    if steps * f64::EPSILON > SKIP_RECURRENCE_TOL
                        && let Some(t) = cchg_forward_dd(original_a, b, z, [u, v], steps)
                        && (retry(s, err) || (s - t).norm() > SKIP_RECURRENCE_TOL * t.norm())
                    {
                        (s, err) = rounded(t);
                    }
                }
                if s.is_finite() && !((s - chg).norm() > 2.0 * error) {
                    (chg, estimate) = (s, err);
                    // Unlike in xsf, cross-check the recurrence if its seeds are tracked, nearly
                    // exact or from recurrences, or if its error is too large. Otherwise gauge
                    // cancellation in the exponential part (DLMF 13.7.2) by exp(|z|) / |exp(z)|.
                    retry_dd &= tracked
                        || check && retry(s, err)
                        || args[0] >= 2.0
                        || seeds.iter().any(|(s, err)| *err < f64::EPSILON * s.norm())
                        || r - z.re > (REPLAY_TOL / f64::EPSILON).ln();
                    // Even after refining the seeds, check against the independent series if the
                    // original seeds were uncertain and the series still has digits.
                    retry_dd |= large
                        && cancellation * f64::EPSILON < 1.0
                        && steps * (seeds[0].1 + seeds[1].1) > SQRT_EPSILON * s.linf_norm();
                }
            } else if !reflected && cancellation.is_finite() {
                retry_dd |= !ended
                    || cancellation * f64::EPSILON.cbrt() > 1.0
                    || large && cancellation * SQRT_EPSILON.sqrt() > 1.0;
            }
        }
        // Unlike in xsf, cross-check large reflected terms with the unscaled DD series. This growth
        // estimate alone cannot invalidate a scaled result.
        let reflected_negative = negative && reflected;
        let cross_check = reflected_negative && r + 2.0 * (-original_a * r).sqrt() >= MAXLOG;
        retry_dd |= cross_check || reflected_negative && retry(chg, estimate);
        let original_dd = || match seed {
            Some(cache) => *cache.get_or_init(|| sum_dd(original_a)),
            None => sum_dd(original_a),
        };
        // Unlike in xsf, retry b < 0 < a if the recurrence lost half the digits or, without one, if
        // the result is inexact.
        let suspect = if mixed_signs {
            retry(chg, estimate)
        } else {
            nl == 0 && !reflected && b < 0.0 && original_a > 0.0 && inexact
        };
        let reflected_dd = suspect
            .then(|| cchg_reflected_dd(original_a, b, original_z, r))
            .flatten();
        if reflected_dd.is_some_and(|(s, err)| !(err <= SQRT_EPSILON * s.norm()))
            && let Some(s) = cchg_neg_b(original_a, b, original_z)
        {
            return rounded(s);
        }
        if let Some((s, err)) = reflected_dd.filter(|&series| cchg_series_replaces(chg, series)) {
            (chg, estimate) = (s, err);
            retry_dd &= err > REPLAY_TOL * s.norm();
        }
        if retry_dd
            && (b < 0.0 || b + f64::from(CCHG_DD_SERIES_TERMS) >= r)
            && let Some((s, err)) = original_dd().map(round_dd)
        {
            // Keep a scaled value within a rounding unit. A cancelling DD sum can only confirm a
            // suspect reflection if the two agree to the series tolerance.
            let diff = (chg - s).norm();
            if cchg_series_replaces(chg, (s, err))
                && !(cross_check && diff <= f64::EPSILON * s.linf_norm())
            {
                (chg, estimate) = (s, err);
            } else if !cross_check || diff <= SKIP_RECURRENCE_TOL * s.linf_norm() {
                estimate = estimate.min(err + diff);
            }
        }
        // Unlike in xsf, use the negative-b series if the recurrence disagrees or is nonfinite.
        match neg_b_series {
            Some(series) if cchg_series_replaces(chg, series) => (chg, estimate) = series,
            // By the triangle inequality the series also bounds the retained recurrence's error.
            Some((s, err)) => estimate = estimate.min(err + (chg - s).norm()),
            None => {},
        }
        // Unlike in xsf, retry a negative-a result that is nonfinite or estimated to have lost half
        // the binary64 significand (sqrt(eps) = 2^-26).
        if (large || reflected_negative) && retry(chg, estimate) {
            // Near b = 0 the reflected seeds can lose precision in the first division by b.
            if reflected
                && b.abs() < 1.0
                && let Some(steps) = step_count(b - original_a)
                && let a = original_a + steps
                && let [Some(u), Some(v)] = [a, a - 1.0].map(sum_dd)
                && let Some(s) = cchg_forward_dd(original_a, b, original_z, [u, v], steps)
            {
                return rounded(s);
            }
            if b > 0.0
                && let Some(s) = cchg_fixed(original_a, b, original_z)
            {
                return rounded(s);
            }
        }
        if real_fallback || y == 0.0 && original_a < 0.0 && !chg.is_finite() {
            // Unlike in xsf, evaluate real z with the real `hyp1f1` if the series cancels or
            // doesn't end, or if the result and the small-b series are nonfinite for a < 0.
            let s = (!cancels)
                .then(|| hyp1f1_small_b(original_a, b, original_z, chg))
                .filter(|m| m.is_finite())
                .unwrap_or_else(|| c64(original_z.re.hyp1f1(original_a, b), 0.0));
            return rounded(s);
        }
        let tight = if retry_series {
            let (sum, error) = cchg_series_dd(original_a, b, original_z, r, chg);
            // Unlike in xsf, return the DD series when its rounded result meets tolerance.
            if error <= f64::EPSILON * sum.linf_norm() {
                return (sum, error);
            }
            (chg, estimate) = (sum, error);
            error <= SKIP_RECURRENCE_TOL * sum.linf_norm()
        } else {
            recurrence_tight
        };
        let uncertain = original_a.min(b) > 0.0 && r >= CCHG_ASYMPTOTIC_MIN_RADIUS && !tight;
        if band && laguerre || uncertain {
            // Unlike in xsf, retry the centered series without the cancellation threshold,
            // then the endpoints or fixed-point Taylor in the band, and for a, b > 0 where the
            // bounded expansion failed and no error estimate of the result is tight.
            let centered = if try_centered { None } else { centered_sum() };
            return centered
                .filter(|s| s.linf_norm().is_normal())
                .or_else(|| cchg_band(original_a, b, original_z, r, chg))
                .map_or((chg, estimate), rounded);
        }
        // Without a tracked estimate, use the roundoff of the sum (for the check in `cchg`).
        if (!is_seed || b < 0.0) && nl == 0 && ended && !track {
            estimate = estimate.min(error);
        }
        // An intermediate overflow gives no information.
        if !chg.is_finite() {
            estimate = f64::NAN;
        }
        (chg, estimate)
    }
}

/// `(re + i im) exp(l)` with each nonzero part rounded once by `exp_rounded_times`
fn exp_rounded_times_parts(l: Dd, re: impl Into<Dd>, im: impl Into<Dd>) -> C64 {
    let part = |c: Dd| {
        if c.hi == 0.0 {
            c.hi
        } else {
            exp_rounded_times(l, c)
        }
    };
    c64(part(re.into()), part(im.into()))
}

/// A double-double sum rounded to binary64, with the dropped low parts added to its error
fn round_dd((s, err): (ComplexDd, f64)) -> CchgSum {
    (s.to_c64(), err + s.0.lo.hypot(s.1.lo))
}

/// Whether `cchg` evaluates `M(-m, b, z)` by `laguerre_poly`
fn cchg_laguerre_recurrence(m: f64, b: f64, z: C64) -> bool {
    b > 0.0
        && m > 3.0
        // keeps the scale exponent of `laguerre_poly`, at most 512 m, in range
        && m <= MAX_SERIES_ITERATIONS
        && z.linf_norm() > (b + 1.0) / (m - 1.0) * 2.0
        && !(m * z.im.abs() <= -z.re)
}

/// Whether a series `(sum, err)` replaces `chg`: if they differ by more than twice its error
/// bound, or if `chg` is nonfinite and the bound is below `|sum|` and its distance to overflow.
fn cchg_series_replaces(chg: C64, (sum, err): (C64, f64)) -> bool {
    if chg.is_finite() {
        (chg - sum).norm() > 2.0 * err
    } else {
        let mag = sum.linf_norm();
        err < mag.min(f64::MAX - mag)
    }
}

/// The ratio `(a + n) / ((b + n) (n + 1))` of the coefficients of `z^(n + 1)` and `z^n` in DLMF
/// 13.2.2
fn kummer_ratio_dd(a: impl Into<Dd>, b: f64, n: f64) -> Dd {
    (a.into() + n) / ((Dd::new(b) + n) * (n + 1.0))
}

/// `kummer_ratio_dd` with a corrected double-double quotient
fn kummer_ratio_corrected(a: Dd, b: f64, n: f64) -> Dd {
    (a + n).quick_div(dd_quotient_product(Dd::new(b) + n, n + 1.0))
}

/// `M(a + n - 1, b, z)` from `y0 = M(a - 1, b, z)` and `y1 = M(a, b, z)` by DLMF 13.3.1
// Unlike in xsf, optionally propagate relative error changes and return an absolute estimate.
fn cchg_forward_a(mut a: f64, b: f64, z: C64, y: [CchgSum; 2], n: i32, err: bool) -> CchgSum {
    let [(mut y0, e0), (mut y1, e1)] = y;
    // Measure relative error at the larger entry to avoid dividing by intermediate zeros. The
    // determinant of the value and error vectors scales by (a - b) / a per step.
    let mut change = e0 + e1;
    let (mut current, mut size, mut rel) = if err {
        let current = y1.l1_norm();
        let size = y0.l1_norm().max(current);
        (current, size, change / size)
    } else {
        (1.0, 1.0, f64::INFINITY)
    };
    for _ in 1..n {
        let p = 2.0 * a - b + z;
        let q = (b - a) * y0;
        (y0, y1) = (y1, (p * y1 + q) / a);
        if err {
            let d = (b - a).abs();
            let p = p.l1_norm();
            let r = 4.0 * f64::EPSILON * ((p + (2.0 * a - b).abs()) * current + q.l1_norm());
            let value = y1.l1_norm();
            let next = current.max(value);
            rel += (a.max(d).max(p) * change + r) / a / next;
            change = (d * change * (size / next) + r * (current / next)) / a;
            (size, current) = (next, value);
        }
        a += 1.0;
    }
    (y1, rel * current + change)
}

/// DLMF 13.3.1 on the original M(a, b, z), stepping down in a without rounding b - a.
fn cchg_forward_dd(
    a: f64,
    b: f64,
    z: C64,
    seeds: [(ComplexDd, f64); 2],
    steps: f64,
) -> Option<C64> {
    let [(mut u, e0), (mut v, e1)] = seeds;
    // Allow a factor of steps for accumulation and another for growth near the turning point.
    let rel = steps * steps * (e0 / u.norm() + e1 / v.norm() + CCHG_DD_ROUNDOFF);
    if a + steps - steps != a || !(rel <= f64::EPSILON) {
        return None;
    }
    for k in (1..steps as i32).rev() {
        let t = a + f64::from(k);
        let p = Dd::new(b) - 2.0 * t - z.re;
        let w = v.mul_components(p, Dd::new(-z.im)) + u.scale(t);
        (u, v) = (v, w.scale(Dd::ONE / (Dd::new(b) - t)));
    }
    let size = v.norm();
    (size.is_normal() && rel * u.norm() <= f64::EPSILON * size).then_some(v.to_c64())
}

#[derive(Clone, Copy, Default)]
pub(crate) struct ComplexDd(pub(crate) Dd, pub(crate) Dd);

impl ComplexDd {
    /// Unit phase for a finite angle in radians.
    pub(crate) fn cis(theta: f64) -> Self {
        let (y, quadrant) = reduce_radians_dd(theta);
        let (cos, sin) = Quadrant::from_index(quadrant as u64).cos_sin_dd(y);
        Self(cos, sin)
    }

    pub(crate) fn ldexp(self, exponent: i32) -> Self {
        Self(self.0.ldexp(exponent), self.1.ldexp(exponent))
    }

    pub(crate) fn scale<T: Copy>(self, x: T) -> Self
    where
        Dd: Mul<T, Output = Dd>,
    {
        Self(self.0 * x, self.1 * x)
    }

    fn mul_components<T: Copy>(self, re: T, im: T) -> Self
    where
        Dd: Mul<T, Output = Dd>,
    {
        Self(self.0 * re - self.1 * im, self.0 * im + self.1 * re)
    }

    fn to_c64(self) -> C64 {
        c64(self.0.hi, self.1.hi)
    }

    pub(super) fn norm(self) -> f64 {
        self.to_c64().norm()
    }
}

impl From<ComplexDd> for C64 {
    fn from(z: ComplexDd) -> Self {
        z.to_c64()
    }
}

impl Add for ComplexDd {
    type Output = Self;

    fn add(self, rhs: Self) -> Self {
        Self(self.0 + rhs.0, self.1 + rhs.1)
    }
}

impl Mul for ComplexDd {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self {
        self.mul_components(rhs.0, rhs.1)
    }
}

#[allow(clippy::inline_always)]
#[inline(always)] // Avoid an extra call on short terminating polynomials.
fn cchg_terminating<const TRACK_MASS: bool>(a: f64, b: f64, z: C64, degree: i32) -> (C64, f64) {
    let (mut term, mut sum, mut mass) = (C64::ONE, C64::ONE, 1.0);
    for k in 1..=degree {
        let n = f64::from(k - 1);
        term = term * (a + n) / f64::from(k) / (b + n) * z;
        sum += term;
        if TRACK_MASS {
            mass += term.l1_norm();
        }
    }
    (sum, mass)
}

/// Double-double or Tricomi retry if the bounded diagnostic sum cancels or fails to converge.
#[cold]
fn cchg_long_polynomial_retry(a: f64, b: f64, x: f64) -> Option<f64> {
    let sum = chgm_sum(a, b, x, x, CCHG_SEED_TERMS).continue_value()?;
    // An overflow alone need not mean cancellation. Keep a usable scaled small-b sum.
    if !sum.hg.is_finite() && hyp1f1_small_b(a, b, c64(x, 0.0), C64::NAN).is_finite() {
        None
    } else {
        chgm_fallback(a, a, a, b, x, x, sum.hg, &sum, Tricomi::CheckProjection, |_, _, _| None)
    }
}

fn cchg_terminating_checked(a: f64, b: f64, z: C64, degree: i32) -> C64 {
    let (sum, mass) = cchg_terminating::<true>(a, b, z, degree);
    // Cancel (8m + 4)u from the mass-based estimate and the budget 2^7 * (8m + 4)u * |sum|_inf.
    // Unlike in xsf, retry sums that exceed the roundoff budget.
    if mass.is_finite() && mass <= CCHG_CANCELLATION_LIMIT * sum.linf_norm() {
        return sum;
    }
    let checked = cchg_pole_poly_dd(a, b, z, degree);
    let accurate =
        checked.is_some_and(|(_, err)| err < (8.0 * f64::from(degree) + 4.0) * MACHEP * mass);
    match checked {
        // A gap above 4 * err exceeds twice the Euclidean error bound.
        Some((checked, err))
            if !sum.is_finite() || accurate && (checked - sum).linf_norm() > 4.0 * err =>
        {
            checked
        },
        // Unlike in xsf, evaluate real z with the real `hyp1f1` unless the double-double sum is
        // accurate.
        _ if z.is_real() && !accurate => c64(z.re.hyp1f1(a, b), 0.0),
        // Unlike in xsf, fall back to the Laguerre recurrence, seeded in double-double inside
        // |z| < -b.
        _ if !accurate => cchg_laguerre_poly(degree, b, z, sum, mass),
        _ => sum,
    }
}

/// `M(-n, b, z)` by `laguerre_poly`, if its scaled value is finite and it likely improves on a
/// `sum` with `mass`
fn cchg_laguerre_poly(n: i32, b: f64, z: C64, sum: C64, mass: f64) -> C64 {
    // As `hyp1f1` would; a nonfinite sum has a nonfinite `mass`.
    let a = -f64::from(n);
    let sum = hyp1f1_small_b(a, b, z, sum);
    // Empirically, the non-real zeros of M(-n, b, z) lie in |z| < -b, where the recurrence from
    // degree 0 can lose all digits. There, start it from double-double sums at a conservative
    // estimate of the degree k at which |z| is the smaller turning point of L_k^(b-1).
    let recurrence = || {
        let r = z.norm();
        if r >= -b {
            return Some(laguerre_poly(n, b, z));
        }
        let k = ((1.0 - b + r).powi(2) / (4.0 * r)).ceil();
        if k >= f64::from(n) {
            return None;
        }
        let seed = |k: f64| cchg_pole_poly_sum(-k, b, z, k as i32).map(|(s, _)| s);
        let (p, p1) = seed(k).zip(seed(k - 1.0))?;
        // (the two sums can be nearly equal)
        let d = c64((p.0 - p1.0).hi, (p.1 - p1.1).hi);
        Some(laguerre_poly_from(k, n - k as i32, b, z, d, p.to_c64()))
    };
    let usable = (mass.is_finite() || !sum.is_finite())
        // keeps the scale exponent of `laguerre_poly`, at most 512 n, in range
        && f64::from(n) <= MAX_SERIES_ITERATIONS;
    usable
        .then(recurrence)
        .flatten()
        .filter(|(p, _, _)| p.is_finite())
        .filter(|&(p, d, e)| {
            // Heuristic: weigh the sensitivity |z M'(z)| = |n d| 2^-e to perturbing z against
            // the term mass of the sum.
            let cond = f64::from(n) * d.norm();
            if mass.is_finite() {
                CCHG_CANCELLATION_LIMIT * cond <= ldexp_f64(mass, e)
            } else {
                // Without a finite sum, reject only |z M'(z) / M(z)| > 1/eps.
                cond * f64::EPSILON <= p.norm()
            }
        })
        .map(|(p, _, e)| p.ldexp(-e))
        // Unlike in xsf, replace a rejected recurrence for b < 0.
        .or_else(|| if b < 0.0 { cchg_neg_b(a, b, z) } else { None })
        .unwrap_or(sum)
}

#[cold]
fn cchg_pole_poly_dd(a: f64, b: f64, z: C64, degree: i32) -> Option<(C64, f64)> {
    cchg_pole_poly_sum(a, b, z, degree).map(|(s, err)| (s.to_c64(), err))
}

#[cold]
fn cchg_pole_poly_sum(a: f64, b: f64, z: C64, degree: i32) -> Option<(ComplexDd, f64)> {
    // Leave room for the low part of the squared radius.
    const MIN_Z: f64 = pow2(MIN_SUBNORMAL_EXP / 2 + f64::MANTISSA_DIGITS.cast_signed() - 1);
    if z.linf_norm() < MIN_Z {
        return None;
    }
    let (re, im) = (Dd::new(z.re), Dd::new(z.im));
    let r2 = re * re + im * im;
    if !r2.hi.is_finite() {
        return None;
    }
    let slack = 1.0 + 8.0 * f64::EPSILON;
    let radius = r2.hi.sqrt() * slack;
    let mut bound = slack;
    let twice_re = Dd::new(2.0 * z.re);
    // Horner with real coefficients u + v*z, reducing z^2 to 2*Re(z)*z - |z|^2.
    let (mut u, mut v) = (Dd::ONE, Dd::ZERO);
    // At these integer poles both denominator factors and their product are exact.
    let exact_den = -b * f64::from(degree) <= 2.0 / f64::EPSILON && is_nonpos_int(b);
    for n in (0..degree).rev().map(f64::from) {
        let den = if exact_den {
            Dd::new((b + n) * (n + 1.0))
        } else {
            dd_quotient_product(Dd::new(b) + n, n + 1.0)
        };
        let ratio = div_dd_one_correction::<false>(Dd::new(a + n), den);
        bound = slack + (radius * ratio.hi.abs()) * bound;
        if !bound.is_finite() {
            return None;
        }
        (u, v) = (1.0 - (r2 * v) * ratio, (u + twice_re * v) * ratio);
    }
    let sum = ComplexDd(u + v * re, v * im);
    // The padded sum bounds absolute terms, with up to k-fold amplification from reducing z^k.
    let size = sum.to_c64().linf_norm();
    let err = CCHG_DD_ROUNDOFF * f64::from(degree).powi(2) * bound + MACHEP * size + DENORM_MIN;
    (sum.to_c64().is_finite() && err <= SQRT_EPSILON * size).then_some((sum, err))
}

/// The coefficients of `n t_n` and `t_(n-1)` in the numerator of `centered_step`
// For m = a/b, F = exp(-m*z) M satisfies z F'' + (b + (2*m-1)*z) F' = m*(1-m)*z F.
pub(super) fn centered_coefficients(a: Dd, b: Dd, z: C64) -> (ComplexDd, ComplexDd) {
    let m = a / b;
    let w = ComplexDd(z.re / b, z.im / b);
    let p = w.scale(1.0 - 2.0 * m);
    // Subtract first to avoid inheriting the absolute rounding error in a/b.
    let q = w * ComplexDd(m * z.re, m * z.im).scale((b - a) / b);
    (p, q)
}

/// The term `t_(n+1)` of the Maclaurin series of `e^(-a z / b) M(a, b, z)`
pub(super) fn centered_step(
    p: ComplexDd,
    q: ComplexDd,
    b: Dd,
    n: f64,
    prev: ComplexDd,
    term: ComplexDd,
) -> ComplexDd {
    let scale = 1.0 / ((n / b + 1.0) * (n + 1.0));
    ((p * term).scale(n) + q * prev).scale(scale)
}

#[cold]
fn cchg_centered(a: f64, b: f64, z: C64, band: bool) -> Option<C64> {
    const MAX_P: f64 = 0.5;
    const TAIL_RATIO: f64 = (1.0 + MAX_P) * 0.5;

    let b = Dd::new(b);
    let m = a / b;
    let (x, y) = (m * z.re, m * z.im);
    let budget = SKIP_RECURRENCE_TOL - (CCHG_DD_ROUNDOFF * y.hi.abs() + CCHG_ROTATION_ROUNDOFF);
    if !(x.hi.abs() < -f64::MIN_POSITIVE.ln() && budget >= 0.0) {
        return None;
    }

    let (p, q) = centered_coefficients(Dd::new(a), b, z);
    let (p_abs, q_abs) = (p.norm(), q.norm());
    let slope = q_abs / (1.0 - p_abs);
    let max_slope = if band { -EPSILON_SQ.ln() } else { -LN_EPSILON };
    if !(p_abs <= MAX_P && slope <= max_slope) {
        return None;
    }

    // Past tail_start, pairs contract by at most TAIL_RATIO in the max norm.
    let tail_start = q_abs / (TAIL_RATIO - p_abs);
    let mut sum = ComplexDd(Dd::ONE, Dd::ZERO);
    let (mut prev, mut term) = (sum, ComplexDd(Dd::ZERO, Dd::ZERO));
    for n in (1..).map(f64::from) {
        if !(n + 1.0 < tail_start || prev.norm().max(term.norm()) > EPSILON_SQ) {
            break;
        }
        (prev, term) = (term, centered_step(p, q, b, n, prev, term));
        sum = sum + term;
    }

    // Estimate coefficient, recurrence and sum roundoff using U'(t) = |q| t U(t) / (1 - |p| t).
    let roundoff = CCHG_DD_ROUNDOFF * (1.0 + slope) * (0.5 * slope).exp();
    let tail = 2.0 * EPSILON_SQ * TAIL_RATIO / (1.0 - TAIL_RATIO);
    if !(roundoff + tail <= budget * sum.norm()) {
        return None;
    }
    cchg_mul_exp(sum, x, y)
}

pub(super) fn cchg_mul_exp(sum: ComplexDd, x: Dd, y: Dd) -> Option<C64> {
    let (sin, cos) = y.sin_cos();
    let result = sum.mul_components(cos, sin).scale(x.exp()).to_c64();
    result.is_finite().then_some(result)
}

// With v = z/(z-b), (1-z/b)^a M = sum (a)_n v^n M(-n,b,b)/n!.
#[cold]
fn cchg_laguerre(a: f64, b: f64, z: C64) -> Option<C64> {
    // Reserve half the budget for the tail and final scaling and rotation.
    const ROUNDOFF_TOL: f64 = SKIP_RECURRENCE_TOL / 2.0;

    // |v| < 1 iff Re z < b/2.
    if !(z.re < 0.5 * b) {
        return None;
    }
    let (x, y) = (Dd::new(z.re) / b, Dd::new(z.im) / b);
    let dx = 1.0 - x;
    let yy = y * y;
    let den = dx * dx + yy;
    let v = ComplexDd((yy - x * dx) / den, -y / den);
    let rho = v.norm();
    let rho_bound = rho * BOUND_SLACK;
    if !(rho > 0.0 && rho_bound < 1.0) {
        return None;
    }
    let rotation = ComplexDd(v.0 / rho, v.1 / rho);
    let mut power = ComplexDd(Dd::ONE, Dd::ZERO);
    let mut sum = power;
    let (mut u, mut d) = (Dd::ONE, Dd::ZERO);
    let (mut bound, mut error) = (1.0, 0.0);
    for k in 0..CCHG_TRIAL_TERMS {
        let n = f64::from(k);
        let an = Dd::new(a) + n;
        let bn = Dd::new(b) + n;
        let scale = rho * an / (bn * (n + 1.0));
        // u and its first difference d carry the weight (a)_n ρ^n/n!.
        (u, d) = ((u + d) * n * scale, (d * n - u * b) * scale);
        power = power * rotation;
        sum = sum + power.scale(u);
        // The unweighted step contracts u^2 + n*d^2/b by n/(n+b).
        // Changing n to n+1 gives |M(-n,b,b)| ≤ √(n!/(b)_n).
        let q = an.hi / ((n + 1.0) * bn.hi).sqrt() * rho_bound;
        bound *= q;
        error += CCHG_DD_ROUNDOFF * (n + 2.0) * bound;
        if !error.is_finite() {
            break;
        }
        // Concavity of √((n+1)(n+b)) bounds later ratios by max(q,ρ).
        let ratio = q.max(rho_bound);
        if ratio < 1.0 {
            let tail = bound * ratio / (1.0 - ratio);
            let size = sum.to_c64().linf_norm();
            if tail <= f64::EPSILON * size && error <= ROUNDOFF_TOL * size {
                let log_amp = -0.5 * a * ln_dd(den);
                if log_amp.hi.abs() >= -f64::MIN_POSITIVE.ln() {
                    break;
                }
                let scale = dx.hi.max(y.hi.abs());
                let phase = a * (y / scale).atan2(dx / scale);
                return cchg_mul_exp(sum, log_amp, phase).filter(|s| s.linf_norm().is_normal());
            }
            if error > ROUNDOFF_TOL * (size + tail) {
                break;
            }
        }
    }
    None
}

fn cchg_taylor_dd<const RETRY: bool>(a: f64, b: f64, z: C64, r: f64) -> Option<C64> {
    // Limit exp(r) in the Taylor majorant to 1/ε before the Pochhammer weights.
    // On retry the weights for b - a < 2 can offset larger radii.
    if !RETRY && r >= -LN_EPSILON {
        return None;
    }
    // Reflection for a > b reduces both the term sizes and the final scale.
    // RETRY forces reflection to use the numerator b - a < 2.
    let (a, z, lift) = if RETRY || z.re < 0.0 && a > b {
        let amp = Dd::new(z.re).exp();
        (b - Dd::new(a), -z, Some((ComplexDd::cis(z.im).scale(amp), amp.hi)))
    } else {
        (Dd::new(a), z, None)
    };
    // In the band b >= 1, so (a+n)/(b+n) tends monotonically to 1. On retry 0 < a < b.
    let rate = BOUND_SLACK * r * (a.hi.abs() / b).max(1.0);
    // Distance from the double-double value to the nearest binary64 rounding midpoint.
    let margin = |part: Dd| {
        let Dd { hi, lo } = part.abs();
        (0.5 * (hi.next_up() - hi) - lo).min(0.5 * (hi - next_down_nonneg(hi)) + lo)
    };
    let mut term = ComplexDd(Dd::ONE, Dd::ZERO);
    let mut sum = term;
    let mut weight = 0.0;
    let b = Dd::new(b);
    // Zero low words let each multiply use a single product residual.
    let (re, im) = (Dd::new(z.re), Dd::new(z.im));
    for k in 0..CCHG_TRIAL_TERMS {
        let n = f64::from(k);
        let size = term.to_c64().l1_norm();
        weight += (n + 1.0) * size;
        let q = rate / (n + 1.0);
        if q < 1.0 {
            let tail = size * (q / (1.0 - q));
            let error = CCHG_DD_ROUNDOFF * weight;
            let bound = error + tail;
            let sum_size = sum.to_c64().l1_norm();
            // Rotation bounds each component by the L1 norm, scaled by the lift amplitude.
            // Half an ulp is at most ε/2 times that bound, leaving room for rounding.
            if bound < f64::EPSILON * sum_size {
                let (rounded, bound) = lift.map_or((sum, bound), |(factor, amp)| {
                    (sum * factor, (bound + CCHG_DD_ROUNDOFF * sum_size) * amp)
                });
                if bound < margin(rounded.0).min(margin(rounded.1)) {
                    return Some(rounded.to_c64());
                }
            }
            if tail <= error {
                break;
            }
        }
        let num = a + n;
        let den = (b + n) * Dd::new(n + 1.0);
        // One quotient correction fits the roundoff bound, with full division at a zero numerator.
        let ratio = div_dd_one_correction::<false>(num, den);
        let ratio = if ratio.hi.is_nan() { num / den } else { ratio };
        term = term.mul_components(re, im).scale(ratio);
        sum = sum + term;
    }
    None
}

/// Retry by the endpoints or in fixed point, where `M(a, b, z)` can overflow to infinities
#[cold]
pub(crate) fn cchg_band(a: f64, b: f64, z: C64, r: f64, previous: C64) -> Option<C64> {
    (r > b)
        .then(|| cchg_endpoints(a, b, z, r, previous))
        .flatten()
        .or_else(|| cchg_fixed(a, b, z))
}

/// Term count and growth exponent for DLMF 13.2.2, with tail and grid errors together bounded by
/// `2^(growth - prec)`, subject to the estimated work budget.
fn cchg_fixed_plan(a: Dd, b: f64, r: f64, prec: i32) -> Option<(i32, i32)> {
    let ends = a.lo == 0.0 && is_nonpos_int(a.hi)
        || term_ratio_bound(a.hi, b, r, f64::from(MAX_TERMS)).is_some();
    ends.then_some(())?;
    let log_r = r.log2();
    let (mut log_term, mut peak, mut prefix_work) = (0.0, 0.0_f64, 0.0);
    for j in 1..=MAX_TERMS {
        let n = f64::from(j);
        // Each step loses < √2 grid units weighted by |t_k| for k < n. Padding by at least 4n
        // leaves over half the budget for the tail.
        let growth = peak.ceil() as i32 + j.ilog2().cast_signed() + 3;
        let num = (a + (n - 1.0)).hi.abs();
        if num == 0.0 {
            return Some((j, growth));
        }
        log_term += num.log2() + log_r - (n * (b + (n - 1.0)).abs()).log2();
        // Each new peak adds to the widths of all n earlier accumulators.
        prefix_work += n * (log_term - peak).max(0.0);
        peak = peak.max(log_term);
        if !(prefix_work + n * f64::from(prec) <= f64::from(MAX_BIT_STEPS)) {
            return None;
        }
        // Allow a bit for log roundoff.
        let negligible = |q: f64| log_term + 1.0 <= f64::from(growth - prec) + (-q).ln_1p() / LN_2;
        if term_ratio_bound(a.hi, b, r, n).is_some_and(negligible) {
            return Some((j, growth));
        }
    }
    None
}

/// Reserve two bits below one subnormal unit for the rotation and residual exponential.
fn cchg_fixed(a: f64, b: f64, z: C64) -> Option<C64> {
    hyp1f1_fixed(Dd::new(a), b, z, MIN_SUBNORMAL_EXP - 2).map(|(m, e)| m.ldexp(e))
}

/// `M(a, b, x)` for finite arguments away from the poles of `b`, from `cchg_fixed`
pub(crate) fn hyp1f1_real_fixed(a: f64, b: f64, x: f64) -> Option<f64> {
    let regular = a.is_finite() && b.is_finite() && x.is_finite() && !is_nonpos_int(b);
    regular.then_some(())?;
    cchg_fixed(a, b, c64(x, 0.0)).map(|m| m.re)
}

/// Direct or reflected series with a magnitude bound on the original scale.
struct KummerForm {
    a: Dd,
    z: C64,
    scale: i32,
    bound: i32,
    reflected: bool,
}

/// Horner sum of n terms on a grid of spacing 2^-prec, with exact parameter ratios.
fn kummer_fixed(a: Dd, b: f64, z: C64, n: i32, prec: i32) -> (BigInt, BigInt) {
    let (hi, lo, a_shift) = fixed::pair(a.hi, a.lo);
    let (den, _, b_shift) = fixed::pair(b, 0.0);
    let shift = a_shift.max(b_shift);
    let num = (hi + lo) << (shift - a_shift);
    let den = den << (shift - b_shift);
    fixed::horner(n, prec, fixed::pair(z.re, z.im), |j| {
        let k = BigInt::from(j - 1) << shift;
        (&num + &k, (&den + k) * j)
    })
}

/// Rotate at unit scale before rounding either component into the subnormal range.
fn kummer_rotate(re: &BigInt, im: &BigInt, bits: i32, z: C64, scale: i32) -> Option<C64> {
    let sum = ComplexDd(fixed::to_dd(re, bits)?, fixed::to_dd(im, bits)?);
    let amplitude = (z.re - Dd::LN_2 * f64::from(scale)).exp();
    Some((sum * ComplexDd::cis(z.im).scale(amplitude)).to_c64())
}

/// Scaled `M(a, b, z) ≈ 2^e m` by DLMF 13.2.2 in Horner order, optionally after DLMF 13.2.39.
/// Before rotation and rounding, aim for error `2^min_exp` on the original scale or relative error
/// 2^-64 in each component of the sum.
pub(crate) fn hyp1f1_fixed(a: Dd, b: f64, z: C64, min_exp: i32) -> Option<(C64, i32)> {
    const DIGITS: i32 = 64;
    let r = z.norm() * BOUND_SLACK;
    let plan = |a: Dd, prec| cchg_fixed_plan(a, b, r, prec);
    let form = |a, z, scale, reflected| {
        Some(KummerForm {
            a,
            z,
            scale,
            bound: plan(a, 0)?.1 + scale,
            reflected,
        })
    };
    // At the poles of b, only the polynomial exists.
    let reflected = if !is_nonpos_int(b) && z.re.abs() < f64::from(MAX_BIT_STEPS) {
        form(Dd::new(b) - a, -z, (z.re / LN_2).round() as i32, true)
    } else {
        None
    };
    let forms = [form(a, z, 0, false), reflected];
    // Both forms bound the same result.
    let bound = forms.iter().flatten().map(|f| f.bound).min()?;
    // Im M is proportional to Im z where that is small.
    let im_exp = frexp_f64(z.im / r).1;
    // Start with eight words to absorb cancellation without repeating the whole sum.
    let mut goal = bound - 8 * DIGITS + im_exp;
    let mut rotated = None;
    loop {
        let Some((f, n, growth, prec)) = forms
            .iter()
            .flatten()
            .filter(|f| rotated.is_none() || !f.reflected)
            .filter_map(|f| {
                let prec = (f.bound - goal).max(0);
                let (n, growth) = plan(f.a, prec)?;
                Some((f, n, growth, prec))
            })
            // Estimate mean width halfway between the grid precision and the peak width.
            .min_by_key(|&(_, n, growth, prec)| i64::from(n) * i64::from(prec + growth / 2))
        else {
            return rotated;
        };
        let (re, im) = kummer_fixed(f.a, b, f.z, n, prec);
        // The error is at most 2^(growth - prec), and a component at least 2^(bits - 1 - prec).
        let [re_bits, im_bits] = [&re, &im].map(|v| v.bits() as i32);
        let bits = re_bits.max(im_bits);
        let min_bits = if z.is_real() {
            re_bits
        } else {
            re_bits.min(im_bits)
        };
        let digits = min_bits - 1 - growth;
        if digits < DIGITS && growth - prec + f.scale > min_exp {
            // An unresolved sum gives no information on its magnitude.
            let step = if digits > 0 {
                DIGITS + 1 - digits
            } else {
                bound - goal
            };
            goal = (goal - step).max(min_exp.saturating_sub(DIGITS));
            continue;
        }
        // Leave a bit each for the rotation and the residual exponential.
        let top = bits - prec + f.scale + 2;
        let e = if top < f64::MIN_EXP {
            top
        } else {
            (top - f64::MAX_EXP).max(0)
        };
        if !f.reflected {
            return Some((c64(fixed::to_f64(&re, prec + e)?, fixed::to_f64(&im, prec + e)?), e));
        }
        let m = kummer_rotate(&re, &im, bits, z, f.scale)?;
        rotated = Some((m.ldexp(bits - prec + f.scale - e), e));
        // Allow for small Im z, but leave two words above underflow for the double-double rotation.
        let small = pow2(im_exp.max(f64::MIN_EXP + 2 * DIGITS)) * SQRT_EPSILON * m.norm();
        if z.is_real() || m.min_component_abs() >= small {
            return rotated;
        }
    }
}

// DLMF 13.2.41, with each U expanded at its own endpoint of the Euler integral.
#[cold]
fn cchg_endpoints(a: f64, b: f64, z: C64, r: f64, previous: C64) -> Option<C64> {
    let (x, y) = (Dd::new(z.re), Dd::new(z.im));
    let den = x * x + y * y;
    if !den.hi.is_normal() {
        return None;
    }
    let log_r = 0.5 * ln_dd(den);
    let (lg, sign_b, lg_err) = ln_gamma(b)?;
    let a = Dd::new(a);
    let d = Dd::new(b) - a;
    let lg_a = ln_gamma(a)?;
    // Scale both endpoints alike to detect overflow before trying the Taylor series.
    let shift = ((lg - lg_a.0 - d * log_r + z.re).hi - 0.5 * MAXLOG).max(0.0);
    let endpoint = |c: Dd, d: Dd, w: C64, offset: C64, (ld, sign, ld_err): (Dd, f64, f64)| {
        let log_amp = lg - ld - c * log_r + offset.re - shift;
        let angle = (-Dd::new(w.im) / r).atan2(-Dd::new(w.re) / r);
        let phase = -c * angle + offset.im;
        let scale =
            1.0 + offset.norm() + c.hi.abs() * (PI + log_r.hi.abs()) + lg.hi.abs() + ld.hi.abs();
        let pref_err = lg_err + ld_err + CCHG_ROTATION_ROUNDOFF + CCHG_DD_ROUNDOFF * scale;
        if !(pref_err < 0.5) {
            return None;
        }
        // Taylor's integral remainder in U's Laplace integral multiplies term N by
        // E[(1+S*T/w)^k], T ~ Gamma(c+N), S ~ Beta(1,N), k=d-1-N (S=1 at N=0).
        // For k>0, log|1+t/w| <= slope*t and E[(S*T)^j]/j! <= (max(c,1))_j/j!.
        // For k<0 use the distance of the ray to zero. Continuation requires c+N>0.
        let slope = if w.re >= w.im.abs() {
            (w.re / r) / r
        } else {
            0.5 / w.im.abs()
        };
        let slope = slope.min(1.0 / r) * BOUND_SLACK;
        let log_dist = if w.re < 0.0 {
            (w.im.abs() / r / BOUND_SLACK).ln()
        } else {
            0.0
        };
        let log_bound = |n: f64| {
            let k = (d - (n + 1.0)).hi;
            let ratio = k * slope;
            if c + n <= 0.0 || ratio >= 1.0 {
                f64::INFINITY
            } else if k > 0.0 {
                -c.hi.max(1.0) * (-ratio).ln_1p() * BOUND_SLACK
            } else {
                k * log_dist * BOUND_SLACK
            }
        };
        let inv = ComplexDd(-Dd::new(w.re) / den, Dd::new(w.im) / den);
        let mut term = ComplexDd(Dd::ONE, Dd::ZERO);
        let mut sum = ComplexDd(Dd::ZERO, Dd::ZERO);
        let mut roundoff = 0.0;
        let mut best = (C64::ZERO, f64::INFINITY);
        for j in 0..MAX_TERMS {
            let n = f64::from(j);
            let magnitude = term.norm();
            if !magnitude.is_finite() {
                break;
            }
            let tail = mul_exp(magnitude.max(f64::MIN_POSITIVE), log_bound(n));
            let size = sum.norm();
            let error = tail + pref_err * size + roundoff;
            if error < best.1 {
                best = (sum.to_c64(), error);
            }
            if tail <= f64::EPSILON * size || !magnitude.is_normal() || roundoff > best.1 {
                break;
            }
            sum = sum + term;
            roundoff += CCHG_DD_ROUNDOFF * ((n + 2.0) * magnitude + sum.norm());
            let scale = (c + n) * ((n + 1.0) - d) / (n + 1.0);
            if scale == 0.0 {
                best = (sum.to_c64(), roundoff + pref_err * sum.norm());
                break;
            }
            term = (term * inv).scale(scale);
        }
        let (partial, error) = best;
        if !error.is_finite() {
            return None;
        }
        let (sin, cos) = phase.sin_cos();
        let sign = sign_b * sign;
        let rotated = partial * c64(sign * cos, sign * sin);
        let scaled = |m| {
            let (m, e) = frexp_f64(m);
            Scaled::new(m, e, 0.0).map_or(0.0, |v| v.with_l(log_amp).to_f64().0)
        };
        let result = c64(scaled(rotated.re), scaled(rotated.im));
        Some((result, scaled(error) * BOUND_SLACK / (1.0 - pref_err) + DENORM_MIN))
    };
    let (u, eu) = if d <= 0.0 && d.is_integer() {
        (C64::ZERO, 0.0)
    } else {
        endpoint(a, d, z, C64::ZERO, ln_gamma(d)?)?
    };
    let (v, ev) = endpoint(d, a, -z, z, lg_a)?;
    let sum = u + v;
    let error = eu + ev;
    let size = sum.linf_norm();
    // Allow for rounding both values on the common scale.
    let rounding = 2.0 * f64::EPSILON * size;
    let budget = SKIP_RECURRENCE_TOL * size - rounding;
    // Resolve each component's overflow threshold on the common scale.
    let near_overflow =
        |v: f64| shift > 0.0 && (v.abs() - mul_exp(f64::MAX, -shift)).abs() <= error;
    if !(sum.is_finite() && size.is_normal() && error <= budget)
        || near_overflow(sum.re)
        || near_overflow(sum.im)
    {
        return None;
    }
    if previous.is_finite() {
        let scaled = c64(mul_exp(previous.re, -shift), mul_exp(previous.im, -shift));
        let difference = (scaled - sum).norm();
        if difference <= error && difference + error <= budget {
            // Resolve disagreement beyond roundoff without a final Kummer rotation.
            let refined = (difference > rounding)
                .then(|| cchg_fixed(a.hi, b, z))
                .flatten();
            return Some(refined.unwrap_or(previous));
        }
    }
    Some(sum.mul_exp(shift))
}

/// The terms of `hyp1f1_sum`: real, complex, or double-double for about twice the precision.
pub(crate) trait Term: Copy + Default + Mul<f64, Output = Self> {
    /// the relative precision `2 u` of the error bound
    const EPS: f64;
    fn norm(self) -> f64;
    /// `norm` within a factor of 2, possibly cheaper
    fn rough_norm(self) -> f64 {
        self.norm()
    }
    /// Whether `term_norm > EPS * self.norm()` surely holds, by a test cheaper than the norm.
    fn surely_unconverged(self, _term_norm: f64) -> bool {
        false
    }
    /// `sum += self`, with the Kahan compensation `comp` for `f64` and `C64`
    fn add_to(self, sum: &mut Self, comp: &mut Self);
    /// Whether terms with absolute values summing to at most `rest`, added starting with
    /// compensation `comp`, leave the returned sum `self` unchanged (the compensation may change);
    /// `false` for `C64`, whose sums seldom need it.
    fn keeps_sum(self, _comp: Self, _rest: f64) -> bool {
        false
    }
}

impl Term for f64 {
    const EPS: f64 = f64::EPSILON;
    fn norm(self) -> f64 {
        self.abs()
    }
    fn add_to(self, sum: &mut Self, comp: &mut Self) {
        kahan_step(sum, comp, self);
    }
    fn keeps_sum(self, comp: Self, rest: f64) -> bool {
        // While the sum stays put, the next addend is `-comp` plus the terms so far, rounded
        // each time by at most the term added. By monotonic rounding, the extremes decide.
        let r = 2.0 * rest;
        self + (-comp - r) == self && self + (r - comp) == self
    }
}

impl Term for C64 {
    const EPS: f64 = f64::EPSILON;
    fn norm(self) -> f64 {
        C64::norm(self)
    }
    fn rough_norm(self) -> f64 {
        self.linf_norm()
    }
    fn surely_unconverged(self, term_norm: f64) -> bool {
        // The Euclidean norm is at most √2 times the largest component.
        term_norm > Self::EPS * (2.0 * self.linf_norm())
    }
    fn add_to(self, sum: &mut Self, comp: &mut Self) {
        kahan_step(sum, comp, self);
    }
}

impl Term for Dd {
    const EPS: f64 = EPSILON_SQ;
    fn norm(self) -> f64 {
        // `inf` on overflow, where the error terms of the products are NaN
        if self.is_finite() {
            self.hi.abs()
        } else {
            f64::INFINITY
        }
    }
    fn add_to(self, sum: &mut Self, _: &mut Self) {
        *sum = *sum + self;
    }
    fn keeps_sum(self, _: Self, rest: f64) -> bool {
        // Each term leaves the sum unchanged, and by monotonic rounding the extremes decide.
        self + Dd::new(rest) == self && self + Dd::new(-rest) == self
    }
}

impl Mul<f64> for ComplexDd {
    type Output = Self;

    fn mul(self, rhs: f64) -> Self {
        self.scale(rhs)
    }
}

impl Term for ComplexDd {
    const EPS: f64 = EPSILON_SQ;
    fn norm(self) -> f64 {
        Term::norm(self.0).hypot(Term::norm(self.1))
    }
    fn surely_unconverged(self, term_norm: f64) -> bool {
        // as for `C64`
        term_norm > Self::EPS * (2.0 * self.to_c64().linf_norm())
    }
    fn add_to(self, sum: &mut Self, _: &mut Self) {
        *sum = *sum + self;
    }
    fn keeps_sum(self, _: Self, rest: f64) -> bool {
        // as for `Dd`, per component
        self.0.keeps_sum(Dd::ZERO, rest) && self.1.keeps_sum(Dd::ZERO, rest)
    }
}

/// `M(a, b, z)` for `0 < a < b` and `Re z < 0` from `asymptotic ≈ M(b - a, b, -z)` with an error
/// estimate, replacing each component of `asymptotic e^z` by the Taylor expansion about `Re z`
/// where the two differ by more than twice its error estimate. Retry at higher precision on
/// excessive cancellation. `None` if the expansion does not apply or no finite result is available.
fn cchg_im_taylor(a: f64, b: f64, z: C64, asymptotic_error: f64, asymptotic: C64) -> Option<C64> {
    // DLMF 13.3.16 and 13.2.39 give e^-x Σ_k (i y)^k (a)_k / (k! (b)_k) F_k,
    // where F_k = M(b - a, b + k, x) is positive and decreases with k.
    let (x, y, c) = (-z.re, z.im, b - a);
    let (min_terms, abs_y) = (2.0 * x, y.abs());
    // Allow 8 roundings per series term, 9 per recurrence step, and 7 for final operations.
    let roundoff = |n: f64, k: f64| (8.0 * n + 9.0 * k + 7.0) * MACHEP;
    // Skip unless the roundoff of the shortest sum can be below `asymptotic_error` for the larger
    // component, of at least `|asymptotic| / sqrt(2)` (both before scaling by `e^z`).
    if !(x <= MAXLOG
        && asymptotic_error >= roundoff(min_terms, 1.0) * asymptotic.norm() * FRAC_1_SQRT_2)
    {
        return None;
    }

    // Use the first odd term to gauge the Taylor order; bound the actual tail below.
    let mut weight = 1.0;
    let order = (1..=CCHG_TRIAL_TERMS).find(|&k| {
        weight *= y * kummer_term(1.0, a, b, k + 1);
        !(weight.abs() > MACHEP)
    })?;
    let last = f64::from(order);
    // The ratios of the omitted terms are below this.
    let tail_ratio = abs_y / (last + 2.0);
    if !(tail_ratio < 1.0) {
        return None;
    }

    // Seed F_{K+1} and F_K - F_{K+1} = Σ n t_n / (b + K) from the terms t_n of F_{K+1}.
    // Beyond 2x both term ratios are below 1/2, bounding the tails by t_n and n t_n.
    let b_next = b + (last + 1.0);
    let (mut t, mut f_next, mut sum_nt, mut n) = (1.0, 1.0, 0.0, 0.0);
    while n < min_terms || n * t > MACHEP * sum_nt {
        t *= (c + n) * x / ((b_next + n) * (n + 1.0));
        n += 1.0;
        f_next += t;
        sum_nt += n * t;
    }
    let mut diff = sum_nt / (b + last);
    let mut f = f_next + diff;
    let mut tail = abs_y * kummer_term(f_next, a, b, order + 1) / (1.0 - tail_ratio);
    // Factor y out of the odd terms so they underflow only with the result.
    let y2 = y * y;
    let mut sum = c64(f, 0.0);
    let mut mass = sum;
    for k in (0..order).rev() {
        let w = kummer_term(1.0, a, b, k + 1);
        let k = f64::from(k);
        // DLMF 13.3.2 gives the recurrence for F_k - F_{k+1}.
        diff = x / (b + k) * (diff + c / (b + (k + 1.0)) * f_next);
        (f, f_next) = (f + diff, f);
        sum = c64(f - w * (y2 * sum.im), w * sum.re);
        mass = c64(f + w * (y2 * mass.im), w * mass.re);
        tail *= abs_y * w;
    }
    sum.im *= y;
    mass.im *= abs_y;
    // Unlike in xsf, retry severe cancellation in double-double, then in fixed point.
    if mass.l1_norm() > CCHG_CANCELLATION_LIMIT * sum.l1_norm() {
        let r = z.norm();
        cchg_taylor_dd::<true>(a, b, z, r).or_else(|| cchg_fixed(a, b, z))
    } else {
        let (scale, old) = (z.re.exp(), asymptotic * z.exp());
        let rel_roundoff = roundoff(n, last);
        let refine = |value: f64, mass: f64, old: f64| {
            let value = value * scale;
            let error = (rel_roundoff * mass + tail) * scale;
            if (value - old).abs() > 2.0 * error {
                value
            } else {
                old
            }
        };
        let result = c64(refine(sum.re, mass.re, old.re), refine(sum.im, mass.im, old.im));
        result.is_finite().then_some(result)
    }
}

/// DLMF 13.2.2 for 0 < a < b. Factor a/b out of the nonconstant terms, and Im z out
/// of their imaginary parts, so even tiny a and nearly real arguments retain both components.
fn cchg_series_dd(a: f64, b: f64, z: C64, r: f64, previous: C64) -> (C64, f64) {
    // Kummer reflection moves the series to the right half-plane with the smaller
    // numerator parameter. Here b-a is exact by Sterbenz's lemma.
    let reflect = z.re < 0.0 && a >= 0.5 * b;
    let (a, z) = if reflect { (b - a, -z) } else { (a, z) };
    let y2 = Dd::new(z.im) * z.im;
    let (mut re, mut im) = (Dd::new(z.re), Dd::ONE);
    let (mut sum_re, mut sum_im) = (re, im);
    // For the nth term with coefficient c_n after factoring out a/b, bound its real part by
    // B_n = c_n r^n and its imaginary part divided by Im z by n B_n/r (differentiate z^n).
    // Accumulate the imaginary error bound multiplied by r.
    let mut majorant = r;
    let (mut err_re, mut err_im) = (r, r);
    let mut n = 1.0;
    while n <= 2.0 * r || majorant > EPSILON_SQ {
        let ratio = kummer_ratio_dd(a, b, n);
        (re, im) = ((re * z.re - im * y2) * ratio, (re + im * z.re) * ratio);
        sum_re = sum_re + re;
        sum_im = sum_im + im;
        n += 1.0;
        majorant *= ratio.hi * r;
        err_re += (n + 1.0) * majorant;
        err_im += (n + 1.0).powi(2) * majorant;
    }
    // Beyond 2r the remaining ratios are below 1/2: the tails are at most B_n
    // and (n+2) B_n/r. Accumulate roundoff estimates before restoring the common factors.
    let re = (sum_re / b) * a + 1.0;
    let im = ((sum_im * z.im) / b) * a;
    let err_re = (CCHG_DD_ROUNDOFF * err_re + majorant) / b * a;
    // B_n also bounds |c_n z^n|, and multiplying by z amplifies a propagated error by r, so err_re
    // also estimates the normwise error, which caps the imaginary one.
    let err_im =
        (((CCHG_DD_ROUNDOFF * err_im + (n + 2.0) * majorant) / r) / b * a * z.im.abs()).min(err_re);
    // In a cancelling component accept the series if its estimated error is less than half
    // the difference from the asymptotic expansion (as in the recurrence check in cchg).
    let best = |value: Dd, err: f64, old: f64| {
        let series = value.hi;
        let bound = err + value.lo.abs();
        if !old.is_finite() || err <= (f64::EPSILON * series.abs()).max(0.5 * (series - old).abs())
        {
            (series, bound)
        } else {
            (old, bound + (series - old).abs())
        }
    };
    let ((re, er), (im, ei)) = if reflect {
        let (sin, cos) = (-z.im).sin_cos();
        let exp = (-z.re).exp();
        let project = |wr: f64, wi: f64, old| {
            let component = (re * wr + im * wi) * exp;
            let err = wr.abs() * err_re + wi.abs() * err_im;
            let err = err + 4.0 * f64::EPSILON * ((wr * re.hi).abs() + (wi * im.hi).abs());
            best(component, err * exp, old)
        };
        (project(cos, -sin, previous.re), project(sin, cos, previous.im))
    } else {
        (best(re, err_re, previous.re), best(im, err_im, previous.im))
    };
    (c64(re, im), er.hypot(ei))
}

/// `hyp1f1_sum` in complex arithmetic.
fn hyp1f1_series<const NEG_B_TRIAL: bool>(
    a: f64,
    b: f64,
    z: C64,
    scale: C64,
    log_scale: f64,
    degree: Option<i32>,
) -> Option<(C64, f64)> {
    let abs_z = z.norm();
    if NEG_B_TRIAL && z.linf_norm() < CCHG_TINY_Z {
        // Scale both sides of the division to avoid amplifying subnormal roundoff.
        let z = z * SCALE;
        let next_term = |t, n| t * (((a + n) / (n + 1.0) * z) / ((b + n) * SCALE));
        return hyp1f1_sum::<_, NEG_B_TRIAL>(a, b, abs_z, next_term, scale, log_scale, degree);
    }
    let next_term = |t, n| t * ((a + n) / (n + 1.0) * (z / (b + n)));
    hyp1f1_sum::<_, NEG_B_TRIAL>(a, b, abs_z, next_term, scale, log_scale, degree)
}

/// `scale * M(a, b, z)` from the series DLMF 13.2.2, with the terms `t_n+1 = next_term(t_n, n)` and
/// `abs_z = |z|`, for `a > -1`, `b < 0`, or large positive real `z` with `a < -1` and `b > 0`.
/// The error is bounded for `a >= 1` and `b > 0` and estimated otherwise. Returns `None` if the
/// series doesn't converge within 100000 terms (a cost bound). A negative-`b` trial can return
/// a partial sum once its error rules out skipping the recurrence and its tail is bounded.
/// For a terminating sum, `degree` gives the last index. The caller must bound `|q_n|` by
/// `abs_z / (n+1)`, as with `abs_z = |z|` when `b <= a`.
///
/// The error estimate (to first order in `u = T::EPS / 2`) is the sum of:
/// - the tail after the last term `t_N`: `|t_N| |q_N| / (1 - |q_N|)`, which bounds the tail when
///   subsequent term ratios are at most `|q_N| < 1` in magnitude (see `term_ratio`);
/// - the rounding error: at most `8 u sum (n + 1) |t_n|` (`8 n u` per term, `2 u |t_n|` per Kahan
///   step of `C64`).
///
/// A negligible `t_N` is skipped if the terms can grow again (see `term_ratio`), unless the sum
/// overflowed, or for real and double-double terms below `T::EPS^2 |sum|` if the rest is
/// negligible (see `rest_is_negligible`, checked once) and can't change the sum. Until then
/// `rescale_term` keeps them from underflowing.
///
/// For `a >= 0`, `b > 0` and `z >= 0` there is no cancellation, and the partial sums only
/// overflow if the result does. For `-1 < a < 0` only the leading 1 cancels.
///
/// The extra factor `e^log_scale` (for `log_scale < 0`) is applied in steps once the terms are
/// large, so that the result is finite even if `e^log_scale` underflows and `M` overflows:
/// - while `err > 1e250`, which leaves room for the next terms below `MAX ~ 1.8e308`;
/// - in steps of at least `e^-600`, which is normal, with an integer exponent so that `log_scale`
///   stays exact (if `|log_scale| < 2^53`);
/// - the rest in 4 steps, so that (since `|sum| <= MAX`) a step only underflows if the result
///   does, and so that the exponent of a step is exact.
fn hyp1f1_sum<T: Term, const NEG_B_TRIAL: bool>(
    a: f64,
    b: f64,
    abs_z: f64,
    next_term: impl Fn(T, f64) -> T,
    scale: T,
    log_scale: f64,
    degree: Option<i32>,
) -> Option<(T, f64)> {
    hyp1f1_sum_impl::<T, NEG_B_TRIAL>(a, b, abs_z, next_term, scale, log_scale, degree, MAX_TERMS)
}

/// `hyp1f1_sum` with a caller-supplied limit for nonterminating series.
fn hyp1f1_sum_impl<T: Term, const NEG_B_TRIAL: bool>(
    a: f64,
    b: f64,
    abs_z: f64,
    next_term: impl Fn(T, f64) -> T,
    scale: T,
    mut log_scale: f64,
    degree: Option<i32>,
    max_terms: i32,
) -> Option<(T, f64)> {
    const SCALE_THRESHOLD: f64 = 1e250;
    // the term `tn` as scaled `k` times by `rescale_term`
    let mut k = 0;
    let mut t = rescale_term(scale, T::norm, &mut k).0;
    let mut sum = scale;
    let mut comp = T::default();
    let roundoff = 4.0 * T::EPS;
    // Include the roundoff factor early for the unscaled pole polynomial to keep err finite.
    let err_scale = if degree.is_some() { roundoff } else { 1.0 };
    let mut err = err_scale * scale.norm();
    let mut check_rest = !is_nonpos_int(a);
    for n in 0..degree.unwrap_or(max_terms) {
        let last = degree == Some(n + 1);
        let n = f64::from(n);
        let (mut tn, mut norm);
        (t, tn, norm) = rescale_term(next_term(t, n), T::norm, &mut k);
        tn.add_to(&mut sum, &mut comp);
        let err_norm = if degree.is_some() && norm.is_infinite() {
            (tn * err_scale).norm()
        } else {
            err_scale * norm
        };
        err += (n + 2.0) * err_norm;
        if log_scale < 0.0 && err > SCALE_THRESHOLD {
            let s = log_scale.max(-600.0);
            log_scale -= s;
            let s = s.exp();
            (t, tn, sum, comp, err) = (t * s, tn * s, sum * s, comp * s, err * s);
            norm = tn.norm();
        }
        // Negative-b trials also need the sum norm to decide when to keep a partial sum.
        if !NEG_B_TRIAL && !last && sum.surely_unconverged(norm) {
            continue;
        }
        let sum_norm = sum.norm();
        let cutoff = T::EPS * sum_norm;
        let converged = last || norm <= cutoff;
        let rounding_error = (roundoff / err_scale) * err;
        if NEG_B_TRIAL && !rounding_error.is_finite() {
            return None;
        }
        if converged || NEG_B_TRIAL && rounding_error > SKIP_RECURRENCE_TOL * sum_norm {
            let geometric = |q: f64| norm * q / (1.0 - q);
            let tail = if last {
                Some(0.0)
            } else if degree.is_some() {
                let q = abs_z / (n + 2.0);
                (q < 1.0).then(|| geometric(q))
            } else if NEG_B_TRIAL {
                term_ratio_bound(a, b, abs_z, n + 1.0).map(geometric)
            } else {
                // or, if the rest is negligible, at most 2 |t_n+1| (`a` may be a rounded `a.hi` of
                // `Dd` terms, which also makes an integer `a <= 0` unreliable)
                term_ratio(a, b, abs_z, n + 1.0).map(geometric).or_else(|| {
                    if check_rest && norm <= T::EPS * cutoff && sum.keeps_sum(comp, 2.0 * norm) {
                        check_rest = false;
                        let a_err = f64::EPSILON / 2.0 * a.abs();
                        rest_is_negligible(a, a_err, b, abs_z, n + 1.0).then_some(2.0 * norm)
                    } else {
                        None
                    }
                })
            };
            if tail.is_none() && sum_norm.is_finite() {
                continue;
            }
            let tail = tail.unwrap_or(f64::INFINITY);
            let bound = rounding_error + tail;
            // Unlike in xsf, keep a rejected partial sum once its tail fits in the roundoff estimate.
            if !(converged
                || tail <= rounding_error
                    && rounding_error > SKIP_RECURRENCE_TOL * (sum_norm + bound))
            {
                continue;
            }
            return if log_scale == 0.0 {
                Some((sum, bound))
            } else if sum_norm.is_finite() {
                let s = (log_scale / 4.0).exp();
                Some((sum * s * s * s * s, bound * s * s * s * s))
            } else {
                None
            };
        }
    }
    None
}

/// Unlike in xsf: `hg` if finite, else `M(a, b, z)` for `0 < |b| < 1` from `hyp1f1_series` with
/// the first term `|b|`, as the next ones are `~ 1/b` and can overflow first. For `Re z < 0` via
/// DLMF 13.2.39, unless rounding `b - a` moves it relatively far (over `sqrt(eps)`) from an
/// integer `<= 0`. Also `hg` if the sum loses over half of its digits or underflows.
pub(crate) fn hyp1f1_small_b(a: f64, b: f64, z: C64, hg: C64) -> C64 {
    if hg.is_finite() || !(a.is_finite() && z.is_finite() && b != 0.0 && b.abs() < 1.0) {
        return hg;
    }
    let (a, z, ln_scale, phase) = if z.re < 0.0 {
        let ak = Dd::new(b) - a;
        if rounding_ratio(ak) > SQRT_EPSILON {
            return hg;
        }
        (ak.hi, -z, z.re, z.im)
    } else {
        (a, z, 0.0, 0.0)
    };
    let b_abs = b.abs();
    let series = if z.im == 0.0 && chgm_bounded_ratios(a, b, z.re) {
        chgm_real_sum(a, b, z.re, b_abs, ln_scale).map(|(m, err)| (c64(m, 0.0), err))
    } else {
        hyp1f1_series::<false>(a, b, z, b_abs * C64::cis(phase), ln_scale, None)
    };
    series
        .filter(|&(m, err)| m.norm().is_normal() && err <= SQRT_EPSILON * m.norm())
        .map_or(hg, |(m, _)| m / b_abs)
}

#[inline]
fn chgm_poly_rescale<T: Term>(p: &mut T, d: &mut T, e: &mut i32) -> f64 {
    let max = p.rough_norm().max(d.rough_norm());
    let (shift, scale) = if max < 1.0 / SCALE {
        (LOG2_SCALE, SCALE)
    } else if max > SCALE {
        (-LOG2_SCALE, 1.0 / SCALE)
    } else {
        return 1.0;
    };
    (*p, *d, *e) = (*p * scale, *d * scale, *e + shift);
    scale
}

/// `[p, d, dp, dd]` for `p = M(-k - 1, b, x)` and `d = p - M(-k, b, x)`, from those for `k`, as in
/// `xsf::detail::eval_genlaguerre_l`: `d = (k d - x p) / (k + b)` and `p += d`
// Unlike in xsf, add with the Kahan compensations `dp` and `dd`, since the rounding errors can have
// the same sign for many `k`. If `large_k` (for `k > b`), use `k d / (k + b) = d - b d / (k + b)`:
// the error of `k + b` then only affects the smaller second term.
#[inline]
pub(crate) fn laguerre_step<T>(
    k: f64,
    large_k: bool,
    b: f64,
    x: T,
    [mut p, d, mut dp, dd]: [T; 4],
) -> [T; 4]
where
    T: Copy + From<f64> + Add<Output = T> + Sub<Output = T> + Mul<Output = T>,
    T: Mul<f64, Output = T> + Div<f64, Output = T>,
{
    let s = k + b;
    let (d, dd) = if large_k {
        let change = (d * (b / s) + dd) + p * (x / s);
        let next = d - change;
        (next, (next - d) + change)
    } else {
        // (`dd` is still zero)
        (d * (k / s) - p * (x / s), T::from(0.0))
    };
    kahan_step(&mut p, &mut dp, d);
    [p, d, dp, dd]
}

/// An argument `x` of `laguerre_poly` for parameters `b` of type `B`
pub(crate) trait LaguerreArg<B>: Term + From<f64> {
    /// `laguerre_step`, or `plain_laguerre_step` where rounding errors don't add up to much
    fn laguerre_step(k: f64, b: B, x: Self, state: [Self; 4]) -> [Self; 4];
}

impl<T> LaguerreArg<f64> for T
where
    T: Term + From<f64> + Add<Output = T> + Sub<Output = T> + Mul<Output = T>,
    T: Div<f64, Output = T>,
{
    #[inline]
    fn laguerre_step(k: f64, b: f64, x: T, state: [T; 4]) -> [T; 4] {
        // The errors of the first `|x|` steps add up to at most about that of rounding `x`. There,
        // `d` can exceed `p`, and the compensations only add noise.
        if k > x.rough_norm() {
            laguerre_step(k, k > b, b, x, state)
        } else {
            plain_laguerre_step(k, b, x, state)
        }
    }
}

impl LaguerreArg<Self> for Dd {
    #[inline]
    fn laguerre_step(k: f64, b: Self, x: Self, state: [Self; 4]) -> [Self; 4] {
        plain_laguerre_step(k, b, x, state)
    }
}

/// `laguerre_step` without the compensations
#[inline]
fn plain_laguerre_step<T, B>(k: f64, b: B, x: T, [p, d, dp, dd]: [T; 4]) -> [T; 4]
where
    B: Add<f64, Output = B>,
    T: Copy + Add<Output = T> + Sub<Output = T> + Mul<Output = T>,
    T: Mul<f64, Output = T> + Div<B, Output = T>,
{
    let d = (d * k - p * x) / (b + k);
    [p + d, d, dp, dd]
}

/// The polynomial `M(-n, b, x)` for `n >= 0` and `b + k != 0` for `0 <= k < n`, using the
/// recurrence of `xsf::detail::eval_genlaguerre_l`, since
/// `M(-n, b, x) = L_n^(b-1)(x) / binom(n+b-1, n)` (DLMF 13.6.19).
///
/// The recurrence is linear in `(d, p)`, so they are scaled up by `2^512` (exactly) whenever both
/// are below `2^-512`, far from the subnormals, where the arithmetic is inexact and slow, and down
/// whenever one is above `2^512` (e.g. `~ 1/b` for tiny `b`). Returns `(p, d, e)`, where
/// `M = p 2^-e` and `n d 2^-e = x M'(x)`.
pub(crate) fn laguerre_poly<B: Copy, T: LaguerreArg<B>>(n: i32, b: B, x: T) -> (T, T, i32) {
    laguerre_poly_from(0.0, n, b, x, T::default(), T::from(1.0))
}

/// `laguerre_poly` continued by `steps` degrees from any real degree `k0`, `p = M(-k0, b, x)` and
/// `d = M(-k0, b, x) - M(1 - k0, b, x)`
pub(crate) fn laguerre_poly_from<B: Copy, T: LaguerreArg<B>>(
    k0: f64,
    steps: i32,
    b: B,
    x: T,
    d: T,
    p: T,
) -> (T, T, i32) {
    // `M = p 2^-e`
    let (mut state, mut e) = ([p, d, T::default(), T::default()], 0_i32);
    for i in 0..steps {
        state = T::laguerre_step(k0 + f64::from(i), b, x, state);
        let [p, d, dp, dd] = &mut state;
        let scale = chgm_poly_rescale(p, d, &mut e);
        (*dp, *dd) = (*dp * scale, *dd * scale);
    }
    (state[0], state[1], e)
}

/// `laguerre_poly`, but accurate next to the zeros in `x`
fn laguerre_poly_checked(n: i32, b: f64, x: f64) -> (f64, f64, i32) {
    let (p, d, e) = laguerre_poly(n, b, x);
    if last_step_is_accurate(p, d, f64::EPSILON) {
        (p, d, e)
    } else if n == 2 && x == 2.0 {
        // (the term in 1 / b, which hides the other terms for tiny b, is 0)
        ((b - 3.0) / (b + 1.0), ldexp_f64(d, -e), 0)
    } else {
        laguerre_poly_near_zero(n, b, x)
    }
}

/// Whether adding `d` in the last step of `laguerre_poly` keeps the relative error of `p` small
fn last_step_is_accurate(p: f64, d: f64, eps: f64) -> bool {
    eps * d.abs() <= REPLAY_TOL * p.abs()
}

/// `laguerre_poly` in double-double, or by the exact sum if that cancels too
#[cold]
fn laguerre_poly_near_zero(n: i32, b: f64, x: f64) -> (f64, f64, i32) {
    let (Dd { hi: p, .. }, Dd { hi: d, .. }, e) = laguerre_poly(n, Dd::new(b), Dd::new(x));
    if !last_step_is_accurate(p, d, EPSILON_SQ)
        && let Some(p) = cancelling_polynomial(&[-f64::from(n)], &[b], x)
    {
        (p, ldexp_f64(d, -e), 0)
    } else {
        (p, d, e)
    }
}

/// `exp(log_scale) M(-n, b, x)`, and `x M'/M = n (M(-n) - M(1-n))/M(-n)`, for `laguerre_poly`
fn chgm_poly(n: i32, (p, d, e): (f64, f64, i32), log_scale: f64) -> (f64, f64) {
    let value = if log_scale > GRADUAL_EXP_X0 {
        ldexp_f64(p * log_scale.exp(), -e)
    } else {
        Scaled::new(p, -e, 0.0).map_or(p, |y| y.with_l(log_scale.into()).to_f64().0)
    };
    (value, f64::from(n) * d / p)
}

/// `M(-n, b, x)`, which can overflow to an infinity, for `x > 0` and `n <= 10^6`, if its recurrence
/// gives the same scaled value in double and in double-double, with an exact `b + k`, to half the
/// digits.
///
/// Where its terms cancel, e.g. near the zeros in `x`, the double recurrence can lose all digits,
/// and with them the sign and the overflow.
pub(crate) fn chgm_poly_checked(a: f64, b: f64, x: f64) -> Option<f64> {
    // NaN is all that the other inputs, the poles above `a`, and a `q` that isn't finite can give
    let pole = is_nonpos_int(b) && b > a;
    (x > 0.0 && x.is_finite() && !b.is_nan() && !pole).then_some(())?;
    (is_neg_int(a) && a >= -MAX_SERIES_ITERATIONS).then_some(())?;
    let n = -a as i32;
    let (q, _, f) = laguerre_poly(n, b, x);
    q.is_finite().then_some(())?;
    let (p, _, e) = laguerre_poly(n, Dd::new(b), Dd::new(x));
    // M = p 2^-e = q 2^-f; false if p isn't finite
    ((ldexp_f64(q, e - f) / p.hi - 1.0).abs() <= SQRT_EPSILON).then(|| ldexp_f64(p.hi, -e))
}

fn chgm_neg_b_poly(a: f64, b: f64, x: f64) -> Option<f64> {
    let radius = -x * (a / b);
    let n = -a as i32;
    // Weighted AM-GM at t = -x bounds the even gamma moment by exp(-radius) + exp(radius-d).
    if radius > 2.0 * MAXLOG && n % 2 == 0 {
        let gap = a - b;
        let d = gap * (-2.0 * a / gap).ln_1p();
        if d - radius > 2.0 * MAXLOG {
            return Some(0.0);
        }
    }
    // For x > 0 and b < a the terms are positive, and the last one is x^n / |(b)_n| >= (x/|b|)^n.
    // The margin of a factor e covers the rounding of this bound.
    if x > 0.0 && b < a && -a * (x / -b).ln() > MAXLOG + 1.0 {
        return Some(f64::INFINITY);
    }
    // The absolute terms are bounded by the series for exp(|a*x/b|).
    if x > b
        && b < a
        && radius.abs() <= MAXLOG / 2.0
        && let Some((p, _)) =
            terminating_poly_sum(a, b, x, 0.0).filter(|&(p, err)| err <= f64::EPSILON * p.abs())
    {
        return Some(p);
    }

    // Evaluate the same Laguerre recurrence in p_k and p_{k-1}, collecting
    // the p_k coefficient before multiplying for accuracy near x = b.
    let delta = Dd::new(b) - x;
    // Leave room for the product with the scaled iterate, at most SCALE.
    let shift = if delta.hi.abs() > SCALE / 2.0 {
        LOG2_SCALE + 1
    } else {
        0
    };
    let unit = pow2(-shift);
    let delta = delta * unit;
    // The coefficient b + 2k - x changes sign only for b < x < b + 2(n - 1), and b + k for b > a.
    let check = b > a || b < x && x < b + 2.0 * f64::from(n - 1);
    let (mut prev_bound, mut bound) = (0.0, 1.0);
    let mut below_cutoff = false;
    let (mut prev, mut p, mut e) = (Dd::ZERO, Dd::ONE, 0);
    for k in (0..n).map(f64::from) {
        let q = k * unit;
        let c = delta + 2.0 * q;
        (prev, p) = (p * unit, (c * p - prev * q) / (Dd::new(b) + k));
        e -= shift;
        let scale = chgm_poly_rescale(&mut p, &mut prev, &mut e);
        if check {
            // Absolute majorant in the same units as p.
            (prev_bound, bound) = (
                bound * unit * scale,
                (c.hi.abs() * bound + q * prev_bound) / (b + k).abs() * scale,
            );
            // Each ratio |p|/bound is bounded by the larger of the preceding two.
            // A factor of two covers the O(n eps) rounding in the majorant.
            let below = p.hi.abs() < (SQRT_EPSILON / 2.0) * bound;
            if below && below_cutoff {
                return None;
            }
            below_cutoff = below;
        }
    }
    // Amplification ≤ 1/√ε leaves room for O(n ε^2) roundoff in double-double.
    if check && !(bound * SQRT_EPSILON <= p.hi.abs()) {
        return None;
    }
    let value = ldexp_f64(p.hi, -e);
    Some(if value.abs() <= f64::MIN_POSITIVE {
        p.ldexp(-e - MIN_SUBNORMAL_EXP).round_subnormal_units()
    } else {
        value
    })
}

/// `hyp1f1_series` for `M(a, b, x) e^min(x0, 0)` (cf. DLMF 13.2.39), where `e^x0` is applied
/// gradually for `x0 <= -700`, to avoid underflow
fn chgm_series(a: f64, b: f64, x: f64, x0: f64) -> Option<(f64, f64)> {
    let s = if x0 > GRADUAL_EXP_X0 {
        x0.min(0.0)
    } else {
        0.0
    };
    let scale = s.exp();
    let log_scale = x0.min(0.0) - s;
    // Unlike in xsf, use real Kahan summation with gradual scaling.
    // Retry in complex for exceptional products and the sign of a zero sum.
    if term_ratio(a, b, x.abs(), f64::from(MAX_TERMS)).is_some()
        && (log_scale == 0.0 || chgm_bounded_ratios(a, b, x))
    {
        let result = chgm_real_sum(a, b, x, scale, log_scale);
        if result.is_some_and(|(hg, _)| hg.is_finite() && hg != 0.0)
            || (result.is_none_or(|(hg, _)| hg.is_infinite()) && chgm_bounded_ratios(a, b, x))
        {
            return result;
        }
    }
    hyp1f1_series::<false>(a, b, c64(x, 0.0), c64(scale, 0.0), log_scale, None)
        .map(|(hg, err)| (hg.re, err))
}

// Keep ratios below the 2^512 rescaling step, so an overflow reaches the sum immediately.
fn chgm_bounded_ratios(a: f64, b: f64, x: f64) -> bool {
    const LIMIT: f64 = pow2(64);
    let nearest = b.round().clamp(-f64::from(MAX_TERMS), 0.0);
    a.abs() <= LIMIT && x.abs() <= LIMIT && (b - nearest).abs() >= 1.0 / LIMIT
}

fn chgm_real_sum(a: f64, b: f64, x: f64, scale: f64, log_scale: f64) -> Option<(f64, f64)> {
    let next_term = |t, n| t * ((a + n) / (n + 1.0) * (x / (b + n)));
    hyp1f1_sum::<_, false>(a, b, x.abs(), next_term, scale, log_scale, None)
}

fn div_dd_one_correction<const RECIPROCAL: bool>(num: Dd, den: Dd) -> Dd {
    // Leave room for the product residuals and the quotient correction.
    const MIN: f64 = pow2(-880);
    const MAX: f64 = f64::EPSILON / f64::MIN_POSITIVE;
    let inv = if RECIPROCAL { den.hi.recip() } else { 0.0 };
    let q = if RECIPROCAL {
        num.hi * inv
    } else {
        num.hi / den.hi
    };
    let range = MIN..MAX;
    if RECIPROCAL && !inv.is_normal()
        || !(range.contains(&num.hi.abs()) && range.contains(&q.abs()))
    {
        return Dd::NAN;
    }
    let r = quotient_residual(num, den, q);
    let correction = if RECIPROCAL { r * inv } else { r / den.hi };
    let (hi, lo) = quick_two_sum(q, correction);
    dd(hi, lo)
}

/// `num - den q`, to first order in the low parts
fn quotient_residual(num: Dd, den: Dd, q: f64) -> f64 {
    let (p, e) = two_prod(den.hi, q);
    (num.hi - p) + (num.lo - (e + den.lo * q))
}

/// `|fl(uv)|` from which the residual of `two_prod(u, v)` is exact, as a multiple of
/// `ulp(u) ulp(v) >= 2^-1074`
const MIN_EXACT_PRODUCT: f64 = 4.0 * f64::MIN_POSITIVE / f64::EPSILON;

/// `(a x, b n)` scaled by `2^106 = MIN_EXACT_PRODUCT / 2^-1074`, which takes nonzero products to
/// at least `MIN_EXACT_PRODUCT`, if both are in `[MIN_EXACT_PRODUCT, MAX]`
#[cold]
fn scaled_ratio_parts(a: Dd, b: Dd, x: f64, n: f64) -> Option<(Dd, Dd)> {
    let s = MIN_EXACT_PRODUCT / DENORM_MIN;
    let (num, den) = (dd_quotient_product(a, x * s), dd_quotient_product(b, n * s));
    let exact = |p: Dd| (MIN_EXACT_PRODUCT..=f64::MAX).contains(&p.hi.abs());
    (exact(num) && exact(den)).then_some((num, den))
}

fn dd_quotient_product(a: Dd, b: f64) -> Dd {
    // The correction uses the low part directly, so the product can stay unnormalized.
    let (hi, e) = two_prod(a.hi, b);
    dd(hi, e + a.lo * b)
}

/// `chgm_series` in double-double, with `log_scale = min(x0, 0)`.
fn chgm_series_dd(a: Dd, b: Dd, x: f64, x0: f64) -> Option<(f64, f64)> {
    chgm_sum_dd(a, b, x, x0).map(|(hg, err)| (hg.hi, err))
}

/// `chgm_series_dd` before rounding
pub(crate) fn chgm_sum_dd(a: Dd, b: Dd, x: f64, x0: f64) -> Option<(Dd, f64)> {
    let next_term = |t, n| series_term_dd(t, a, b, x, n);
    hyp1f1_sum::<_, false>(a.hi, b.hi, x, next_term, Dd::ONE, x0.min(0.0), None)
}

/// The term after `t` of DLMF 13.2.2, `t (a + n) x / ((b + n) (n + 1))`, in double-double
fn series_term_dd(t: Dd, a: Dd, b: Dd, x: f64, n: f64) -> Dd {
    // The term ratio is off the dependency chain of the terms, with one quotient correction that
    // the product can take unnormalized.
    let (mut num, mut den) = (dd_quotient_product(a + n, x), dd_quotient_product(b + n, n + 1.0));
    // The product residual of `den` is exact (`b` for `n = 0`, and at least `2^-52` after for
    // non-integer `b`), and so is that of `den q ~ num` if that of `num` is.
    if num.hi.abs() < MIN_EXACT_PRODUCT && num.hi != 0.0 {
        let Some(parts) = scaled_ratio_parts(a + n, b + n, x, n + 1.0) else {
            return Dd::NAN;
        };
        (num, den) = parts;
    }
    let q = num.hi / den.hi;
    let lo = quotient_residual(num, den, q) / den.hi;
    t * dd(q, lo)
}

/// Horner sum of 2F0(d, 1 - a; ; 1/x) truncated to `terms` terms, with the last times `rest` (DLMF
/// 13.7.2).
fn chgm_asymptotic_sum(d: Dd, a: Dd, x: f64, terms: u32, rest: f64) -> Dd {
    let inv_x = Dd::ONE / x;
    (1..terms).rev().fold(Dd::new(rest), |s, k| {
        let k = f64::from(k);
        let inv_kx = div_dd_one_correction::<true>(inv_x, Dd::new(k));
        Dd::ONE + (d + (k - 1.0)) * (k - a) * inv_kx * s
    })
}

/// Dominant endpoint of M(a, b, x) for 128 <= x <= MAXLOG and regular b.
/// Returns None if the parameter or rounding checks fail.
fn chgm_large_x_asymptotic(a: Dd, b: Dd, x: f64) -> Option<f64> {
    let d = b - a;
    // Unlike in xsf, sum 32 terms at the original a with a truncation bound, instead of
    // nine-term sums at shifted a and a recurrence back.
    // The guard x >= 8 * (|d| + 16) requires x >= 8 * 16 = 128. The factor 8 bounds
    // (|d| + 16)/x by 1/8, and 16 rounds up the mean shift 15.5 of the 32 factors.

    // For 2 <= a < b the terms integrate the binomial series of (1-t/x)_+^(a-1) against Gamma(d, 1)
    // (DLMF 13.4.1). Its absolute coefficients sum to at most 2^ceil(a-1), so on either
    // side of t=x the error is <= 2^16 (t/x)^32, whose integral is <= 2^16 ((d+15.5)/x)^32
    // <= 2^-80 by AM-GM.

    // Otherwise DLMF 13.7.5 bounds the dominant remainder R3 by the first omitted term
    // in magnitude times a factor < 2^23 (sigma < 0.134, rho/x < 2.2). For a < 2,
    // rho/x < 0.319 gives a factor < 2^9. By AM-GM |(d)_32|/x^32 <= 2^-96.
    // Also |(1-a)_32|/32! <= 1/32 for a >= 2, <= 33 otherwise.

    // In DLMF 13.2.41 the other endpoint is suppressed by exp(-x) x^(d-a) |Gamma(a)/Gamma(d)|.
    // With |a| >= eps, |Gamma(a)| < 2^54 and x^d/|Gamma(d)| <= 2 x^(x/8-16).
    // Thus even with the R1 bound (< 2^11 at n = 1 including the leading term), this costs
    // < 2^66 exp(-123) since (x/8 - 15) log(x) - x <= -123. Keep |b| >= eps for scaling.
    if !(a.hi > -1.0
        && a.hi <= 17.0
        && a.hi.abs().min(b.hi.abs()) >= f64::EPSILON
        && d.hi.abs() + 16.0 <= x / 8.0)
    {
        return None;
    }
    let lg = ln_abs_gamma_ratio_dd([b], [a])?;
    let sum = chgm_asymptotic_sum(d, a, x, 32, 1.0);
    // Include 2^-512 in the prefactor before exponentiating near MAXLOG.
    let l = lg - d * ln_dd(x) + x - Dd::LN_2 * f64::from(LOG2_SCALE);
    let value = l.exp() * sum;
    // For 2 <= a < b Jensen gives sum + remainder >= (1-d/x)^(a-1) > 1/10. Else sum >= 1/2
    // since after the initial positive terms the ratios are below 1/3. The truncation is below
    // 2^-76 relative; 2^-74 also covers DD roundoff. Defer to the series at a midpoint.
    let error = value.hi * pow2(-74);
    // Gamma(a) has the sign of a for a > -1 (DLMF 5.5.1).
    ((value - error).hi == (value + error).hi)
        .then_some(value.hi.copysign(a.hi) * SCALE * gammasgn(b.hi))
}

#[cold]
fn chgm_large_x_series(a: f64, b: f64, x: f64) -> Option<f64> {
    let (a, b) = (Dd::new(a), Dd::new(b));
    let next_term = |t, n| series_term_dd(t, a, b, x, n);
    // Scale exactly to leave room for the weighted absolute sum and the term products.
    let (sum, err) =
        hyp1f1_sum::<_, false>(a.hi, b.hi, x, next_term, Dd::new(1.0 / SCALE), 0.0, None)?;
    let value = sum.hi * SCALE;
    (value.is_normal() && err <= f64::EPSILON * sum.hi.abs()).then_some(value)
}

/// Whether the terms `t_m` (`m >= n`) of DLMF 13.2.2 with `z > 0` have one sign: `t_(k+1) / t_k`
/// is negative only for the integers `k` between `-a` and `-b` (and `t_(k+1) = 0` for `k >= -a`
/// if `a = 0, -1, ...`).
fn terms_keep_sign(a: f64, b: f64, n: i32) -> bool {
    let poly = is_nonpos_int(a);
    let end = if poly { -a } else { (-a).max(-b) };
    f64::from(n).max((-a).min(-b).floor() + 1.0) >= end
}

/// Whether the value of `(value, error bound)` is finite and keeps at least half of its digits
fn half_accurate(&(hg, err): &(f64, f64)) -> bool {
    hg.is_finite() && err <= SQRT_EPSILON * hg.abs()
}

/// The largest relative error of `a.hi + k` for `a + k` over the integers `0 <= k < MAX_TERMS`, as
/// in the factors `(a.hi)_n` of the series terms that `hyp1f1_sum` can reach; infinite if one is 0
/// but its `a + k` isn't
fn rounding_ratio(a: Dd) -> f64 {
    if a.lo == 0.0 {
        return 0.0;
    }
    let last = f64::from(MAX_TERMS - 1);
    let dist = if a.hi > 0.0 {
        a.hi
    } else if a.hi < -last {
        -a.hi - last
    } else {
        (a.hi - a.hi.round()).abs()
    };
    a.lo.abs() / dist
}

/// `(a, x)`, or `(b - a, -x)` of DLMF 13.2.39 for `x < 0`, with `b - a` also without rounding, e.g.
/// to the integer -100 for `hyp1f1(99.7, -0.3, -800)`
fn kummer_args(x: f64, a: f64, b: f64) -> (Dd, f64) {
    if x < 0.0 {
        (Dd::new(b) - a, -x)
    } else {
        (Dd::new(a), x)
    }
}

/// `e^min(x0, 0) M(a, b, x)` for `a, x > 0` and non-integer `b < 0` as `K + I` (DLMF 13.2.42), if
/// that loses at most half of its digits, with
/// - `K = Gamma(a - b + 1) / Gamma(1 - b) U(a, b, x)`,
/// - `I = -Gamma(a - b + 1) Gamma(b - 1) / (Gamma(1 - b) Gamma(a)) x^(1 - b) M2`,
/// - `M2 = M(a - b + 1, 2 - b, x)` and `M3 = M(a - b + 2, 3 - b, x)`, whose terms are positive.
///
/// `K` is the minimal solution of DLMF 13.3.1 for increasing `a` (DLMF 13.8.11, 13.8.12), so
/// `r = K(a + 1) / K(a)` is a continued fraction. The Wronskian of `K` and `x^(1 - b) M2` is that
/// of `M`, i.e. `(1 - b) x^-b e^x` (DLMF 13.2.33), so by DLMF 13.3.15 and 13.3.24,
/// `K = (1 - b) e^x / ((1 - b + a (1 - r)) M2 + x (a - b + 1) / (2 - b) M3)`, where `0 < r < 1`.
fn chgm_minimal(a: Dd, b: f64, x: f64, x0: f64) -> Option<f64> {
    // a (1 - r) = a / g, with g = 1 + (a_1 - b) / (x + a_1 / (1 + (a_2 - b) / (x + ...))) and
    // a_n = a + n, by the modified Lentz method. Its terms are positive, so nothing cancels, and
    // successive convergents enclose g.
    let (mut g, mut c, mut d) = (1.0, 1.0, 0.0);
    let n = (1..=MAX_TERMS).find(|&n| {
        let an = a.hi + f64::from(n);
        for (p, q) in [(an - b, x), (an, 1.0)] {
            (c, d) = (q + p / c, 1.0 / (q + p * d));
            g *= c * d;
        }
        (c * d - 1.0).abs() <= f64::EPSILON
    })?;
    // e^-x M2 and e^-x M3, with their absolute errors
    let (a2, b1) = (a - b + 1.0, Dd::ONE - b);
    let (m2, err2) = chgm_series_dd(a2, b1 + 1.0, x, -x).filter(half_accurate)?;
    let (m3, err3) = chgm_series_dd(a2 + 1.0, b1 + 2.0, x, -x).filter(half_accurate)?;
    let ar = a.hi / g;
    let den = (b1.hi + ar) * m2 + x * a2.hi / (b1.hi + 1.0) * m3;
    // The error of g, which only counts for the share of its term in `den`: 1 eps for the
    // truncation, and at most 16 roundings per step, as the products of the c and of the d are
    // ratios of sums of products of the rounded terms, off by up to 5 and 6 roundings per step,
    // and multiplying them into g adds 4.
    let err_g = (1.0 + 8.0 * f64::from(n)) * f64::EPSILON * (ar * m2 / den);
    // (and about 10 roundings for the rest)
    let err_k = err2 / m2 + err3 / m3 + 5.0 * f64::EPSILON + err_g;
    let k = Scaled::new(b1.hi / den, 0, err_k)?;
    let i = Scaled::new(-m2, 0, err2 / m2)?.with_l(ln_dd(x) * b1 + x0.max(0.0));
    let i = mul_gamma_ratio([a2, -b1], [b1, a], || Some(i))?;
    let (hg, err) = add_exp([k.with_l(Dd::new(x0.min(0.0))), i])?.to_f64();
    (err <= SQRT_EPSILON).then_some(hg)
}

/// Whether rounding `a`, or a recurrence, in binary64 can cost `M(a, b, x)` for `b > 0` more than
/// `REPLAY_TOL`: for `a` next to (not at) `-n`, and `x` beyond the largest turning point `x1` of
/// `M(-n, b, x)`.
///
/// From there on, the other solutions of Kummer's equation outgrow that polynomial, by up to `e^g`
/// (Liouville-Green). `M` contains about `dist` of them, and rounding adds about `eps`: a relative
/// error of about `eps / dist` unless both parts cancel. Below `MIN_DIST`, that also holds for
/// double-double.
fn near_minimal_poly(a: Dd, b: f64, x: f64) -> bool {
    const MAX_DIST: f64 = f64::EPSILON / REPLAY_TOL;
    const MIN_DIST: f64 = f64::EPSILON * MAX_DIST;
    let dist = (a - a.hi.round()).hi.abs();
    // an upper bound of int_x1^x sqrt((t - x1) (t - x2)) / t dt, whose integrand increases
    let [x1, x2] = [1.0, -1.0].map(|s| ((b - a.hi).sqrt() + s * (-a.hi).sqrt()).powi(2));
    let g = (x - x1) * ((x - x1) * (x - x2)).sqrt() / x;
    (MIN_DIST..MAX_DIST).contains(&dist) && g > -MAX_DIST.ln()
}

/// Unlike in xsf: `M(a, b, x)` for `b > 0` in double-double with the exact `b - a`, if
/// `near_minimal_poly`
fn hyp1f1_near_poly(a: f64, b: f64, x: f64) -> Option<f64> {
    let (ak, xk) = kummer_args(x, a, b);
    (b > 0.0 && near_minimal_poly(ak, b, xk)).then_some(())?;
    hyp1f1_neg_a_dd(ak, b, xk, x.min(0.0), |a, b| chgm_sum_dd(a, b, xk, 0.0).map(|(m, _)| m))
}

/// Unlike in xsf: `hg` unless it is NaN, or else `M(a, b, x)` for non-integer `b < 0`
/// - from `chgm_minimal`, with `a` and `x` as in `kummer_args` if both are positive, where the
///   series of `M` cancels and DLMF 13.3.2 is unstable in both directions, e.g. for
///   `hyp1f1(316.3, -1000.3, 100)`;
/// - or else for finite `|a| > NEG_B_MAX_A` and `x` from `hyp1f1_neg_b`.
pub(crate) fn hyp1f1_neg_b_fallback(a: f64, b: f64, x: f64, hg: f64) -> f64 {
    if !(hg.is_nan() && b < 0.0 && b != b.trunc()) {
        return hg;
    }
    let (ak, xk) = kummer_args(x, a, b);
    // the sums of M2 and M3 need over x terms
    let minimal = ak > 0.0 && 0.0 < xk && xk < f64::from(MAX_TERMS);
    let huge_a = a.abs() > NEG_B_MAX_A && a.is_finite() && x.is_finite();
    let neg_b = || hyp1f1_neg_b(a, b, x, |b| chgm_with(x, a, b, |_, _, _| None));
    (minimal.then(|| chgm_minimal(ak, b, xk, x)).flatten())
        .or_else(|| huge_a.then(neg_b).flatten())
        .unwrap_or(hg)
}

/// `M(a, b, x)` for `x < 0` from `chgm_neg_x_series`, or else (for `x <= -30 - |b|`) from
/// `chgm_neg_x_asymptotic`
fn chgm_neg_x(x: f64, a: f64, b: f64) -> Option<f64> {
    chgm_neg_x_series(x, a, b).or_else(|| chgm_neg_x_asymptotic(x, a, b))
}

/// `M(a, b, x)` for `x <= -30 - |b|`, or for `x < 0` and `b > 0` if rounding `b - a` errs by more
/// than a rounding (see `rounding_ratio`), from the series of DLMF 13.2.39 in double-double with
/// the exact `b - a`, if that is a non-integer below 0 and the error bound is below `eps`.
///
/// Near a pole of `Gamma(b - a)`, whose reciprocal scales the `e^-x` part, rounding `b - a` and the
/// recurrence in `a` lose all digits, and even the sign. The series needs over `-x` terms.
fn chgm_neg_x_series(x: f64, a: f64, b: f64) -> Option<f64> {
    let ak = Dd::new(b) - a;
    // (for `b < 0` see `chgm_neg_b`, where the series can need over `MAX_TERMS` terms)
    let near = 0.0 < -x && b > 0.0 && rounding_ratio(ak) > f64::EPSILON;
    if !(near || -x >= 30.0 + b.abs()) || -x >= f64::from(MAX_TERMS) {
        return None;
    }
    if ak >= 0.0 || (ak.hi.fract() == 0.0 && ak.lo.fract() == 0.0) {
        return None;
    }
    chgm_neg_x_series_dd(x, ak, b)
}

/// Kummer's transform (DLMF 13.2.39) with exact `ak = b - a` and estimated relative error <= eps.
fn chgm_neg_x_series_dd(x: f64, ak: Dd, b: f64) -> Option<f64> {
    let (hg, err) = chgm_series_dd(ak, Dd::new(b), -x, x)?;
    (hg.is_finite() && err <= f64::EPSILON * hg.abs()).then_some(hg)
}

/// `M(a, b, x)` for `x <= -30 - |b|` and `-x > 2 |b - 2a|`, by the asymptotic expansion of
/// DLMF 13.7.2, if its error bound is at most `HYP1F1_ASYMPTOTIC_TOL`. DLMF 13.2.41, averaged over
/// both signs, gives, with `z = -x` and `q = b - a`,
///
/// ```text
/// M(a, b, -z) = Gamma(b) / Gamma(q) Re[e^(-i pi a) U(a, b, z e^(-i pi))]
///     + Gamma(b) / Gamma(a) cos(pi q) e^-z U(q, b, z)
/// ```
///
/// The first term is `P S_n` plus the remainder of DLMF 13.7.4, with `P = Gamma(b) / Gamma(q) z^-a`
/// and `S_n = sum_(k<n) t_k`, `t_k = (a)_k (1 - q)_k / (k! z^k)`, and the second term is only
/// bounded. Both bounds are those of DLMF 13.7.5, with `sigma = |b - 2a| / z = |b - 2q| / z`: in
/// region R3 (at `ph z = -pi`) for the remainder, and in R1 with `n = 1` for the second term.
pub(crate) fn chgm_neg_x_asymptotic(x: f64, a: f64, b: f64) -> Option<f64> {
    const U: f64 = MACHEP;
    let z = -x;
    // (rounded up, as all bounds increase with it)
    let r = (b - 2.0 * a).abs() * BOUND_SLACK;
    if !(z >= 30.0 + b.abs() && z > 2.0 * r) {
        return None;
    }
    let q = Dd::new(b) - a;
    // Unlike in xsf, take Γ(b) = Γ(1 + b) / b (DLMF 5.5.1) next to b = 0, as the error of ln Γ(b)
    // grows with its size.
    let (ln_gb, sign_b, err_gb) = if 0.0 < b && b < 0.5 {
        let (ln_g, sign, err) = ln_gamma(Dd::ONE + b)?;
        (ln_g - ln_dd(b), sign, err + U)
    } else {
        ln_gamma(b)?
    };
    let (ln_gq, sign_q, err_gq) = ln_gamma(q)?;
    let (ln_ga, _, err_ga) = ln_gamma(a)?;
    let ln_z = ln_dd(z);

    let bound = |v| remainder_bound(r, b, a * q.hi, c64(v, 0.0), z, MAX_BOUND_EXP);
    let remainder = bound(x)?;

    // Unlike in xsf, sum DLMF 13.7.2 at the original parameters. Allow initial growth for long
    // Kummer sums (above sqrt(MAX) before scaling) with both log-gammas in Stirling. For
    // -a <= k < 64 the ratios are below 1/3 and nu sigma <= 1/sqrt(7), favoring rapid decay.
    let growing = a < 0.0
        && -a < f64::from(HYP1F1_ASYMPTOTIC_MAX_TERMS)
        && b >= LGAM_STIRLING_MIN
        && z > MAXLOG / 2.0
        && err_gb <= HYP1F1_ASYMPTOTIC_TOL
        && z >= 3.0 * r
        && a * (-q + 1.0).hi / z > 1.0;

    // The terms, each with at most 7 roundings per step (`fc` is within `u (1 + 3u)`, as the
    // double-double plus binary64 sum errs by at most `2u^2` relative to its result), so that
    // `|t_k| <= |t^_k| / (1 - gamma_7k)`, and the error bound `err_s` of their sum `s`.
    let gamma_7 = |k: u32| 7.0 * f64::from(k) * U / (1.0 - 7.0 * f64::from(k) * U);
    let (mut t, mut tail, mut err_s) = (1.0_f64, 0.0_f64, 0.0);
    let (s, err_r, terms) = 'series: {
        for n in 1..=HYP1F1_ASYMPTOTIC_MAX_TERMS {
            let k = f64::from(n - 1);
            let (fa, fc) = (a + k, (-q + (k + 1.0)).hi);
            let t_n = t * (fa * fc / ((k + 1.0) * z));
            // the series ends at an exact zero, but an underflow loses the relative error bound
            let underflow = t_n.abs() < f64::MIN_POSITIVE && (t_n != 0.0 || fa != 0.0 && fc != 0.0);
            if (underflow && n != 1) || (!growing && t_n.abs() > t.abs()) {
                break 'series None;
            }
            let g = gamma_7(n);
            let s = 1.0 + tail;
            // floor an underflowed first correction at `MIN_POSITIVE` (`1 - g` covers its rounding)
            let omitted = t_n.abs().max(f64::MIN_POSITIVE);
            let err_r = remainder(f64::from(n)) * omitted / (1.0 - g);
            // (leaving most of the tolerance to the roundings)
            if err_r <= HYP1F1_ASYMPTOTIC_TOL * s.abs() / 8.0 {
                break 'series Some((s, err_r, n));
            }
            tail += t_n;
            err_s += g / (1.0 - g) * t_n.abs() + U * tail.abs();
            t = t_n;
        }
        None
    }?;
    let err_s = err_s + U * s.abs();

    // `P S^`, with the errors of `l` (and `fold_exp`'s), and the bound `e_p` of `exp(err) - 1`,
    // where `exp(e) - 1 <= e (1 + e)` holds for small `e`
    let l = ln_gb - ln_gq - ln_z * a;
    let err_l =
        err_gb + err_gq + 4.0 * U * U * (ln_gb.hi.abs() + ln_gq.hi.abs() + l.hi.abs() + 1.0);
    let (hg, err_y) = if growing {
        // Unlike in xsf, replay the sum by Horner in double-double to avoid amplifying
        // roundoff in the first terms. The binary64 roundoff bound covers this replay too.
        let sum = chgm_asymptotic_sum(Dd::new(a), q, z, terms, 1.0);
        (exp_rounded_times(l, sum), err_l + U)
    } else {
        Scaled::new(sign_b * sign_q * s, 0, err_l)?
            .with_l(l)
            .to_f64()
    };
    if !(hg.is_finite() && hg.abs() >= f64::MIN_POSITIVE && err_y <= 1e-10) {
        return None;
    }
    let e_p = err_y * (1.0 + err_y);

    // the bound of the second term relative to `hg`, with `|q (q - b + 1)| = |q (1 - a)|`
    let q1 = q.hi;
    let ln_u1 = (bound(z)?(1.0) * (q1 * (1.0 - a)).abs() / z).ln_1p();
    let ln_e = [ln_gb.hi, -ln_ga.hi, -z, -q1 * ln_z.hi, ln_u1, -hg.abs().ln()];
    let err_ln_e = err_gb
        + err_ga
        + q.lo.abs() * (ln_z.hi.abs() + 1.0)
        + 8.0 * U * (ln_e.iter().map(|v| v.abs()).sum::<f64>() + 1.0);
    let e_rel = (ln_e.iter().sum::<f64>() + err_ln_e).exp();

    let rel = (e_p + (1.0 + e_p) * (err_s + err_r) / s.abs() + e_rel) * BOUND_SLACK;
    (rel < 1.0 && rel / (1.0 - rel) <= HYP1F1_ASYMPTOTIC_TOL).then_some(hg)
}

/// The DLMF 13.7.5 remainder factor for `U(a, b, z)` in Fig. 13.7.1, if the exponential's argument
/// is at most `max_exp`, with `r >= |b - 2a|` and `aq = a (b - a)`.
fn remainder_bound(
    r: f64,
    b: f64,
    aq: f64,
    z: C64,
    abs_z: f64,
    max_exp: f64,
) -> Option<impl Fn(f64) -> f64> {
    let sigma = r / abs_z;
    let r3 = z.re < 0.0 && z.im.abs() < r;
    let sigma3 = if r3 { sigma } else { 0.0 };
    // `nu <= (1 - 2 sigma^2)^(-1/2)` as `sqrt(y) >= y` for `0 <= y <= 1`, and Gautschi's
    // inequality `chi(n) < sqrt(pi (n + 2) / 2)` (DLMF 5.6.4)
    let nu = 1.0 / (1.0 - 2.0 * sigma3 * sigma3).sqrt();
    let s = nu * sigma;
    let c_n = move |n: f64| {
        if z.re >= r {
            1.0
        } else {
            ((PI * (n + 2.0) / 2.0).sqrt() + sigma3 * nu * nu * n) * nu.powf(n)
        }
    };
    let alpha = 1.0 / (1.0 - s);
    // Bound `rho_0` without cancellation (DLMF 13.7.6, 13.7.8 and 13.7.9):
    // `|2a^2 - 2ab + b| = |2q^2 - 2qb + b| = |b - 2aq| <= |b| + 2 |a q|` for `q = b - a`.
    let rho_0 = (b.abs() + 2.0 * aq.abs()) / 2.0;
    let rho = rho_0 + s * (1.0 + s / 4.0) * alpha * alpha;
    let w = 2.0 * alpha * rho * c_n(1.0) / abs_z;
    (sigma <= 1.0 && sigma3 <= 0.5 && w <= max_exp).then(|| {
        let factor = 2.0 * alpha * w.exp();
        move |n| factor * c_n(n)
    })
}

/// `L_n^(b - 1)(x)` for non-integer `n > 0` and `x > 0`, on certain overflow or if DLMF 13.7.5
/// bounds both neglected parts by `eps / 16`. By DLMF 13.2.41, averaged over both signs, and 5.5.3,
///
/// ```text
/// L = -sin(pi n) / pi Gamma(d) e^x x^-d (S_m + R_m) + cos(pi n) / n! U(-n, b, x)
/// ```
///
/// with `d = n + b`, the first `m` terms `S_m` of DLMF 13.7.2, and the remainder `R_m` of `U(d, b,
/// x e^(+-i pi))` in region R3. `U(-n, b, x)` is bounded in R1. Both `U` have `|b - 2a| = 2n + b`
/// and `|a (b - a)| = n d`.
pub(crate) fn laguerre_large_x(n: f64, b: Dd, x: f64) -> Option<f64> {
    const TOL: f64 = f64::EPSILON / 16.0;
    // Budget half a bit of average decay per step across the exponent range below one.
    const MAX_STEPS: u32 = 2 * f64::MAX_EXP as u32;
    let d = b + n;
    let r = (n + d.hi) * BOUND_SLACK;
    let bound = |z| remainder_bound(r, b.hi, n * d.hi, c64(z, 0.0), x, MAXLOG);
    let remainder = bound(-x)?;
    let min_remainder = remainder(0.0);
    let sin = -sinpi_dd(n);
    // |U(-n, b, x)| <= bound(x)(0) x^n and S_m + R_m >= 1 - TOL. Also skip sums near k = x whose
    // terms of about x^(n + d) e^-x / (n! Gamma(d)) stay above TOL / min_remainder.
    let scale = (bound(x)?(0.0) * PI / sin.hi.abs()).max(min_remainder);
    let ln_x = x.ln();
    let ln_scale = (scale / TOL).ln();
    let ln_ratio = ln_scale - gammaln(n + 1.0) - gammaln(d.hi) + (n + d.hi) * ln_x - x;
    if !(ln_ratio <= 0.0) {
        return None;
    }
    // For b > 1, the term at floor(x/4) alone forces overflow with sign -sin(pi n) after bounding
    // the alternating prefix (DLMF 13.2.2, 5.5.3 and 5.12.1).
    if b.hi > 1.0 && x / 16.0 > MAXLOG + ln_scale + 3.0 * (n + 1.0) * ln_x {
        return Some(f64::INFINITY.copysign(sin.hi));
    }
    let mut t = 1.0_f64;
    for terms in 0..MAX_STEPS {
        let k = f64::from(terms);
        // From k = x on the terms grow. Underflow invalidates the relative error estimate.
        if k >= x || !t.is_normal() {
            return None;
        }
        // The remainder factor increases with k.
        let mut err = min_remainder * t;
        if err <= TOL {
            err = remainder(k) * t;
        }
        if !err.is_finite() {
            return None;
        }
        if err <= TOL {
            let l = ln_abs_gamma_ratio_dd([d], [])? - Dd::LN_PI - ln_dd(x) * d + x;
            let sum = chgm_asymptotic_sum(d, Dd::new(-n), x, terms, 1.0);
            return Some(exp_rounded_times(l, sum * sin));
        }
        t *= (d.hi + k) * (n + 1.0 + k) / ((k + 1.0) * x);
    }
    None
}

/// `M(a, b, x)` for non-integer `b < 0` from the series in binary64 or double-double,
/// `hyp1f1_neg_b`, or `hyp1f1_neg_a_dd`, whichever first passes its error test, or `None`. A series
/// may lose at most half of its digits.
///
/// `hyp1f1_neg_b` is skipped for `|a| > NEG_B_MAX_A`, where `chgm` is often accurate (see
/// `hyp1f1_neg_b_fallback`). For `-10^6 <= a = -n` past the Laguerre root bound
/// `x > max(4n + 2b, 0)`, `chgm_neg_b_poly` comes right after the series if that errs by over
/// `REPLAY_TOL`, unless the series overflows with an error of at most `sqrt(eps)`.
fn chgm_neg_b(x: f64, a: f64, b: f64) -> Option<f64> {
    /// The series if it ends and is finite, with its error bound relative to its value
    fn checked(
        x: f64,
        ends: bool,
        ln_max: impl Fn() -> f64,
        series: impl Fn(f64) -> Option<(f64, f64)>,
    ) -> Option<(f64, f64)> {
        let mut hg = if ends { series(x) } else { None };
        // if the partial sums overflow, `e^-s M` with `s = ceil(ln_max)` is summed instead (an
        // integer, as `exp` amplifies the rounding of a large argument), with the rounding error
        // `d` of `x - s` applied after, as it can be over `eps` relative to `x`
        let (mut ln_scale, mut d) = (0.0, 0.0);
        if hg.is_some_and(|(hg, _)| !hg.is_finite()) {
            ln_scale = ln_max().ceil();
            let x0;
            (x0, d) = two_sum(x.min(0.0), -ln_scale);
            hg = ln_scale.is_finite().then(|| series(x0)).flatten();
        }
        // (with the error of an underflow in the last 4 steps of `hyp1f1_sum`, each by up to half
        // the smallest subnormal `MIN_POSITIVE eps`, as `err` underflows too)
        let underflow = 2.0 * f64::MIN_POSITIVE * f64::EPSILON;
        hg.filter(|&(hg, _)| hg.is_finite())
            .map(|(hg, err)| (mul_exp(hg, ln_scale) * d.exp(), (err + underflow) / hg.abs()))
    }
    let (ak, xk) = kummer_args(x, a, b);
    // whether the series can end with a finite sum, i.e. within `MAX_TERMS` (see `term_ratio`)
    let ends = b + f64::from(MAX_TERMS) >= xk;
    let series_dd = |x0| chgm_series_dd(ak, Dd::new(b), xk, x0);
    // with an estimate of the error of rounding `b - a`, which changes the term `t_n` relatively by
    // up to about `n r`, while `err` is at least `4 eps sum (n + 1) |t_n|` (see `hyp1f1_sum`)
    let r = rounding_ratio(ak);
    let series = |x0| {
        chgm_series(ak.hi, b, xk, x0).map(|(hg, err)| (hg, err + r / (4.0 * f64::EPSILON) * err))
    };
    // Estimate the log of the largest term of `e^min(x, 0) M(ak, b, xk)`, tracking the peak `t_max`
    // at the current scale `ln_t`; check once whether the remaining terms can exceed that peak.
    let ln_max = LazyCell::new(|| {
        let (mut ln_t, mut ln_max) = (x.min(0.0), x.min(0.0));
        let (mut t, mut t_max) = (1.0, 1.0_f64);
        let ln_xk = xk.ln();
        let mut check_rest = !is_nonpos_int(ak.hi);
        for n in (0..MAX_TERMS).map(f64::from) {
            let (ak_n, b_n) = ((ak + n).hi.abs(), (b + n).abs());
            let q = ak_n / (n + 1.0) * (xk / b_n);
            if q < 1.0 && b + n >= xk {
                break;
            }
            if check_rest && t * q < EPSILON_SQ * t_max {
                check_rest = false;
                if rest_is_negligible(ak.hi, ak.lo.abs(), b, xk, n + 1.0) {
                    break;
                }
            }
            if (1.0 / SCALE..=SCALE).contains(&(t * q)) {
                t *= q;
                t_max = t_max.max(t);
            } else {
                ln_max = ln_max.max(ln_t + t_max.ln());
                ln_t += t.ln() + ak_n.ln() - (n + 1.0).ln() + ln_xk - b_n.ln();
                (t, t_max) = (1.0, 1.0);
            }
        }
        ln_max.max(ln_t + t_max.ln())
    });
    let neg_b = || hyp1f1_neg_b(a, b, x, |b| chgm_with(x, a, b, |_, _, _| None));
    let neg_a = || {
        hyp1f1_neg_a_dd(ak, b, xk, x.min(0.0), |a, b| chgm_sum_dd(a, b, xk, 0.0).map(|(m, _)| m))
    };
    let sum = checked(x, ends, || *ln_max, series);
    let dd = LazyCell::new(|| checked(x, ends, || *ln_max, series_dd));
    let within = |hg: Option<(f64, f64)>, tol| hg.filter(|&(_, err)| err <= tol).map(|(hg, _)| hg);
    // The largest term is off by `4 eps` and the error of rounding `b - a`.
    let cancels = |hg: f64| (*ln_max - hg.abs().ln()).exp() * (4.0 * f64::EPSILON + r) > REPLAY_TOL;
    // `hyp1f1_neg_b` also rounds `b - a`, so prefer an exact sum in double-double.
    let replay = r > f64::EPSILON || within(sum, 1.0).is_some();
    let half_digits = within(sum, SQRT_EPSILON);
    let poly = is_neg_int(a)
        && a >= -MAX_SERIES_ITERATIONS
        && x > (2.0 * b - 4.0 * a).max(0.0)
        && !half_digits.is_some_and(f64::is_infinite);
    within(sum, REPLAY_TOL)
        // Unlike in xsf, fall back to the Laguerre recurrence where the series cancels.
        .or_else(|| poly.then(|| chgm_neg_b_poly(a, b, x)).flatten())
        .or_else(|| half_digits.filter(|&hg| !cancels(hg)))
        .or_else(|| replay.then(|| within(*dd, f64::EPSILON)).flatten())
        .or(half_digits)
        .or_else(|| (a.abs() <= NEG_B_MAX_A).then(neg_b).flatten())
        // Unlike in xsf, run the recurrences in a and b in double-double.
        .or_else(neg_a)
        .or_else(|| within(*dd, SQRT_EPSILON))
}

// Bessel batch length; fractional Laguerre traces consume terms up to its last slot.
const TRICOMI_BESSEL_BATCH: i32 = 53;

#[cold]
fn tricomi_bessel_batch(b: f64, t: f64) -> Option<[C64; TRICOMI_BESSEL_BATCH as usize]> {
    let mut js = [C64::ZERO; TRICOMI_BESSEL_BATCH as usize];
    let mut ierr = 0;
    let nz = crate::xsf::amos::besj(c64(t, 0.0), b, 1, TRICOMI_BESSEL_BATCH, &mut js, &mut ierr);
    (ierr == 0 && nz == 0).then_some(js)
}

#[derive(Clone, Copy)]
enum Tricomi {
    Standard,
    CorrectPhase,
    CheckProjection,
}

/// `e^(x0/2 - x/2) M(a, b, x)` for `b, x > 0` and `c = b - 2a > 0` from Tricomi's expansion
/// `Gamma(b) e^(x0/2) (t/2)^(1-b) sum_n B_n J_(b-1+n)(t)` (DLMF 13.11.3, 13.11.4), with
/// `t = sqrt(2 c x)`, `B_n = A_n w^n` and `w = sqrt(x / (2c))`. If `b > t` and
/// `Gamma(b) (t/2)^(1-b) > 1`, its terms are `B_n p_n 0F1(; b + n; -t^2/4)` with
/// `p_n = (t/2)^n / (b)_n` (DLMF 10.16.9) instead, which underflow later.
///
/// If `q = ((b + 3) w^2 + c w^3) / 3 <= 1/2`, then for `n >= 2`,
/// `|B_(n+1)| <= q max(|B_n|, |B_(n-1)|, |B_(n-2)|)`, so as `|J_v|, |0F1| <= 1` (DLMF 10.14.1,
/// 10.14.4), the rest after `B_n` is at most `3 p_n` times that maximum, and `sum |B_n| < 5`.
/// `None` if `q > 1/2`, after 500 terms, if underflowing terms aren't negligible, or if the result
/// isn't finite. The complex retry also declines a poorly resolved projection.
fn chgm_tricomi(a: f64, b: f64, x: f64, x0: f64, mode: Tricomi) -> Option<f64> {
    let correct_phase = matches!(mode, Tricomi::CorrectPhase);
    let c = b - 2.0 * a;
    let w2 = x / (2.0 * c);
    let cw3 = c * w2 * w2.sqrt();
    let q = ((b + 3.0) * w2 + cw3) / 3.0;
    if !(q <= 0.5) {
        return None;
    }
    let t = (2.0 * c * x).sqrt();
    let (t, dt) = if correct_phase {
        // Unlike in xsf, retain the Bessel argument residual for long polynomials.
        let arg = ((Dd::new(b) - 2.0 * a) * 2.0 * x).sqrt();
        if arg.hi < b {
            return None;
        }
        (arg.hi, arg.lo)
    } else {
        (t, 0.0)
    };
    let ln_scale = gammaln(b) + (1.0 - b) * (t / 2.0).ln();
    let scaled = b > t && ln_scale > 0.0;
    // Unlike in xsf, use one AMOS Bessel sequence for the small Tricomi terms.
    // Heuristic relative AMOS error from the larger of the argument and highest order.
    let batch_roundoff = f64::EPSILON * t.max(b + f64::from(TRICOMI_BESSEL_BATCH - 1));
    let batch = LazyCell::new(|| tricomi_bessel_batch(b, t));
    let j = |v: f64| {
        let value = cyl_bessel_j_f64(v, t);
        if dt == 0.0 {
            value
        } else {
            // J'_v(t) = (v/t) J_v(t) - J_(v+1)(t). On this retry,
            // t < 2^16 and the second-order error is below 2^-74.
            let derivative = (v / t).mul_add(value, -cyl_bessel_j_f64(v + 1.0, t));
            dt.mul_add(derivative, value)
        }
    };
    let f = |n| hyp0f1(b + n, -t * t / 4.0);
    let (jb, jb1) = if scaled {
        (0.0, 0.0)
    } else {
        (j(b), j(b + 1.0))
    };
    let amplitude = if correct_phase {
        (2.0 / (PI * t)).sqrt()
    } else {
        0.0
    };
    let mut sum = if scaled {
        f(0.0)
    } else {
        // J_(b-1) = (2b/t) J_b - J_(b+1) (DLMF 10.6.1), since `b - 1` can round off a tiny `b`
        2.0 * b / t * jb - jb1
    };
    let mut abs_sum = sum.abs();
    let mut p = 1.0;
    // B_(n-2), B_(n-1) and B_n, with B_0 = 1 and B_1 = 0
    let [mut bn2, mut bn1, mut bn] = [0.0, 1.0, 0.0_f64];
    for n in (1..500).map(f64::from) {
        if scaled {
            p *= t / 2.0 / (b + n - 1.0);
        }
        let largest = bn.abs().max(bn1.abs()).max(bn2.abs());
        // One current coefficient plus three for the remaining tail.
        let tail = 4.0 * largest;
        // Unlike in xsf, reuse the Tricomi seed values at matching rounded Bessel orders.
        let value = if scaled {
            f(n)
        } else {
            let v = b - 1.0 + n;
            if v == b {
                jb
            } else if v == b + 1.0 {
                jb1
            } else if !correct_phase
                && b <= t
                && n <= f64::from(TRICOMI_BESSEL_BATCH)
                // Spend half the unit roundoff of the result on the Bessel sequence.
                && tail * batch_roundoff <= (f64::EPSILON / 4.0) * (sum.abs() - tail)
            {
                batch
                    .as_ref()
                    .map_or_else(|| j(v), |js| js[n as usize - 1].re)
            } else {
                j(v)
            }
        };
        let term = bn * p * value;
        sum += term;
        abs_sum += term.abs();
        // Decline at a small or cancelling projection without waiting for convergence.
        if correct_phase && sum.abs() < abs_sum.max(amplitude) / 8.0 {
            return None;
        }
        if 3.0 * largest * p <= f64::EPSILON * abs_sum {
            // Unlike in xsf, decline the complex retry if rounding t or summing can cost half
            // the digits.
            // Near a zero, t J'_(b-1)(t) is about -t J_b(t) (DLMF 10.6.2).
            if matches!(mode, Tricomi::CheckProjection)
                && sum.abs() < SQRT_EPSILON * abs_sum.max(t * jb.abs())
            {
                return None;
            }
            // the terms that underflow add less than `5 MIN_POSITIVE`, i.e. `5 EPSILON abs_sum`
            if abs_sum < f64::MIN_POSITIVE / f64::EPSILON {
                return None;
            }
            let e = (x0 / 2.0).exp();
            if scaled {
                return Some(e * sum).filter(|hg| hg.is_finite());
            }
            // the product if in range, as `exp` amplifies the rounding of a large logarithm; if
            // only the prefactor overflows, `sum` first, or else in the exponent
            let [g, pw] = [gamma(b), (t / 2.0).powf(1.0 - b)];
            let ln_scale = ln_scale + x0 / 2.0;
            let scale = if [g, pw, e, g * pw, g * pw * e].iter().all(|v| v.is_normal()) {
                g * pw * e
            } else {
                ln_scale.exp()
            };
            let product = g * sum * pw * e;
            let hg = if scale.is_finite() {
                scale * sum
            } else if product.is_finite() {
                product
            } else {
                (ln_scale + sum.abs().ln()).exp().copysign(sum)
            };
            return Some(hg).filter(|hg| hg.is_finite());
        }
        // (n + 1) B_(n+1) = (n + b - 1) w^2 B_(n-1) - c w^3 B_(n-2)
        (bn2, bn1, bn) = (bn1, bn, ((n + b - 1.0) * w2 * bn1 - cw3 * bn2) / (n + 1.0));
    }
    None
}

/// The series DLMF 13.2.2 as summed by `chgm_sum`, with what `chgm` needs to judge it
struct KummerSum {
    /// the sum, without the factor of DLMF 13.2.39
    hg: f64,
    /// its last term
    rg: f64,
    /// the sum of |rg|, to measure the cancellation
    rs: f64,
    /// the number of terms
    terms: i32,
    /// the number of terms of the last finite partial sum
    last_finite: i32,
    /// whether a negligible term ended the sum
    converged: bool,
}

impl KummerSum {
    /// Whether the term `rg` is negligible in the sum `hg`
    fn negligible(rg: f64, hg: f64) -> bool {
        rg == 0.0 || (rg / hg).abs() < 1e-15
    }

    /// Whether the sum converged and loses at most half of its digits
    fn accurate(&self) -> bool {
        self.converged && self.rs * SQRT_EPSILON <= self.hg.abs()
    }

    /// By how much the sum cancels, or `inf` if it didn't converge
    fn cancellation(&self) -> f64 {
        if self.converged {
            self.rs / self.hg.abs()
        } else {
            f64::INFINITY
        }
    }

    /// Whether the sum of a series with a < -1 and b > 0 doesn't converge or is estimated to lose
    /// more than half of its digits (as in Boost's checked series)
    fn lossy(&self, a: f64, b: f64, x: f64) -> bool {
        a < -1.0 && b > 0.0 && !self.accurate() && x > 0.0
    }

    /// A finite sum is wrong if its last term (or after 500 terms, the rest) isn't negligible, or
    /// for b < 0 if it loses over half of its digits (as in `chgm_neg_b`). For b < 0 an overflow is
    /// wrong if the terms can change sign after it, since then so can the sum.
    fn wrong(&self, a: f64, b: f64, x: f64, neg_b: bool) -> bool {
        let (hg, terms) = (self.hg, self.terms);
        if hg.is_finite() {
            let rest_negligible = || rest_is_negligible(a, 0.0, b, x, f64::from(terms));
            let truncated = !Self::negligible(self.rg, hg) || terms > 500 && !rest_negligible();
            truncated || b < 0.0 && self.rs * SQRT_EPSILON > hg.abs()
        } else {
            neg_b && !(hg.is_infinite() && terms_keep_sign(a, b, self.last_finite + 1))
        }
    }
}

// Every term before termination is positive.
fn chgm_positive_pole(a: f64, b: f64, x0: f64) -> bool {
    a < -500.0
        && b < a
        && b.is_finite()
        && x0 > 0.0
        && x0.is_finite()
        && is_nonpos_int(a)
        && is_nonpos_int(b)
}

fn chgm_positive_term(t: f64, a: f64, b: f64, x: f64, n: f64) -> f64 {
    t * ((a + n) / (n + 1.0) * (x / (b + n)))
}

#[cold]
fn chgm_positive_tail(a: f64, b: f64, x: f64, start: i32, head: f64, seed: f64) -> Option<f64> {
    // With at most about 10^6 terms per sum, both products in the retry stay in range
    // at this scale.
    const RATIO_SCALE: f64 = pow2(-20);
    // (a+k)/(b+k) decreases until termination; include rounding in the bound.
    let radius = x * (a / b) * (1.0 + 4.0 * f64::EPSILON);
    // Only if each sum below ends within about 10^6 terms: from n = 2 radius on the term ratio
    // is at most 1/2, so they end within about min(-a, 2 radius + 106) terms.
    if (-a).min(2.0 * radius) > MAX_SERIES_ITERATIONS {
        return None;
    }
    let tail_term = |t, n| chgm_positive_term(t, a, b, x, n + f64::from(start));
    let degree = -a as i32 - start;
    let half_seed = seed * 0.5;
    let (tail, err) =
        hyp1f1_sum::<_, false>(a, b, radius, tail_term, half_seed, 0.0, Some(degree))?;
    // The tail includes its starting term, already present in the head.
    let half = head * 0.5 + (tail - half_seed);
    // Every term is positive. Even the half-scaled sum can overflow.
    if half.is_infinite() {
        return Some(f64::INFINITY);
    }
    // Cover the term products and additions of the at most 500-term prefix.
    let err = err + (4096.0 * f64::EPSILON) * half;
    if err <= SQRT_EPSILON * half {
        // Unlike in xsf, compare the half-scaled sum and its error with the
        // midpoint between MAX and the next power of two.
        let midpoint = Dd::new(pow2(1023)) - pow2(969);
        let distance = (Dd::new(half) - midpoint).hi;
        if distance < -err {
            return Some(2.0 * half);
        }
        if distance > err {
            return Some(f64::INFINITY);
        }
        // Unlike in xsf, restart in double-double when prefix roundoff
        // prevents classifying the result at the overflow boundary.
        let scaled_x = Dd::new(x * RATIO_SCALE);
        let scaled_b = Dd::new(b * RATIO_SCALE);
        let next_term = |t, n| {
            let ratio = (scaled_x * (a + n)) / ((scaled_b + n * RATIO_SCALE) * (n + 1.0));
            t * ratio
        };
        let (sum, err) =
            hyp1f1_sum::<_, false>(a, b, radius, next_term, Dd::new(0.5), 0.0, Some(-a as i32))?;
        let distance = (sum - midpoint).hi;
        // Allow for the additional products in the double-double term ratio.
        let err = 8.0 * err;
        if distance < -err {
            return Some(2.0 * sum.hi);
        }
        if distance > err {
            return Some(f64::INFINITY);
        }
    }
    None
}

/// The series of `chgm`: up to `max_terms` terms of DLMF 13.2.2
fn chgm_sum(a: f64, b: f64, x: f64, x0: f64, max_terms: i32) -> ControlFlow<f64, KummerSum> {
    let mut hg = 1.0;
    let mut rg = 1.0;
    // the term `rg` as scaled `k` times by `rescale_term`
    let (mut t, mut k) = (1.0, 0);
    let mut rs = 1.0;
    let mut converged = false;
    let mut terms = 0;
    let mut last_finite = 0;
    // At these integer poles the loop is capped at 500 terms.
    let split_denominator = b < -f64::MAX / 512.0
        && b.is_finite()
        && (-MAX_SERIES_ITERATIONS..=-1.0).contains(&a)
        && a == a.trunc()
        && x0 > 0.0
        && x0.is_finite();
    for j in 1..=max_terms {
        terms = j;
        let n = f64::from(j - 1);
        // Unlike in xsf, use the split ratio if j * (b+n) overflows.
        let next = if split_denominator && (f64::from(j) * (b + n)).is_infinite() {
            chgm_positive_term(t, a, b, x, n)
        } else {
            kummer_term(t, a, b, j) * x
        };
        let (next, term, _) = rescale_term(next, f64::abs, &mut k);
        let total = hg + term;
        if total.is_finite() {
            last_finite = j;
        } else if hg.is_finite() && chgm_positive_pole(a, b, x0) {
            // Unlike in xsf, retry before the first overflowing term or sum.
            if let Some(value) = chgm_positive_tail(a, b, x, j - 1, hg, rg) {
                return ControlFlow::Break(value);
            }
        }
        (t, rg, hg) = (next, term, total);
        rs += rg.abs();
        let rest_negligible = || rest_is_negligible(a, 0.0, b, x, f64::from(j));
        let ended = || series_ended(a, f64::from(j));
        // Unlike in xsf (scipy/xsf#454), not if the terms can grow again (see `term_ratio`),
        // unless they are 0: all that follow (see `series_ended`), or within 500 terms exactly
        // (`t == 0`) or else with a negligible rest
        if (hg != 0.0)
            && ((rg / hg).abs() < 1e-15)
            && ((rg == 0.0 && (ended() || j <= 500 && (t == 0.0 || rest_negligible())))
                || term_ratio(a, b, x, f64::from(j)).is_some())
        {
            converged = true;
            break;
        }
        // Unlike in xsf (scipy/xsf#365), for non-integer b < 0 (`max_terms > 500`) the sum goes on
        // after 500 terms until the rest is negligible
        if j >= 500 && (!hg.is_finite() || KummerSum::negligible(rg, hg) && rest_negligible()) {
            break;
        }
    }
    ControlFlow::Continue(KummerSum {
        hg,
        rg,
        rs,
        terms,
        last_finite,
        converged,
    })
}

/// `M(a, b, x)`, if available
type Kummer = fn(f64, f64, f64) -> Option<f64>;

/// What `chgm` tries in turn in place of its series `sum`, which gave `hg = e^min(x0, 0) sum.hg`
fn chgm_fallback(
    a: f64,
    a0: f64,
    a1: f64,
    b: f64,
    x: f64,
    x0: f64,
    hg: f64,
    sum: &KummerSum,
    tricomi: Tricomi,
    near_poly: Kummer,
) -> Option<f64> {
    // Term roundoff scale of 4 eps and a 1e-13 relative error target.
    const REPLAY_CANCELLATION: f64 = REPLAY_TOL / (4.0 * f64::EPSILON);
    const RECURRENCE_CANCELLATION: f64 = 1e5;

    // Unlike in xsf, finish a positive terminating series when the first
    // omitted term at the 500-term cap isn't negligible.
    if sum.terms == 500
        && hg.is_finite()
        && chgm_positive_pole(a, b, x0)
        && !KummerSum::negligible(chgm_positive_term(sum.rg, a, b, x, 500.0), hg)
        && let Some(value) = chgm_positive_tail(a, b, x, 500, hg, sum.rg)
    {
        return Some(value);
    }
    // for -1 < a < 2 and b > 0, the series in full if it doesn't converge within 500 terms
    if !sum.converged
        && hg.is_finite()
        && a > -1.0
        && a0 < 2.0
        && b > 0.0
        && let Some((hg, _)) = chgm_series(a, b, x, x0)
    {
        return Some(hg);
    }
    let cancellation = if a < -1.0 && b > 0.0 {
        sum.cancellation()
    } else {
        0.0
    };
    let large_cancellation = cancellation > RECURRENCE_CANCELLATION;
    // Unlike in xsf, replay the cancelling Kummer series below the recurrence cutoff.
    if cancellation > REPLAY_CANCELLATION
        && !large_cancellation
        && x0 < 0.0
        && x < (30.0 + b).min(f64::from(MAX_TERMS))
        && let Some(hg) = chgm_neg_x_series_dd(x0, Dd::new(b) - a1, b).filter(|hg| hg.is_normal())
    {
        return Some(hg);
    }
    // Unlike in xsf, retry the power series in double-double before Tricomi for positive x.
    // Estimate the hyp1f1_sum roundoff with its largest term weight n + 1 = terms + 1.
    if cancellation > REPLAY_CANCELLATION
        && x0 > 0.0
        && sum.converged
        && 4.0 * f64::EPSILON * f64::from(sum.terms + 1) * sum.rs <= sum.hg.abs()
        && let Some((hg, _)) = chgm_series_dd(Dd::new(a), Dd::new(b), x, x0)
            .filter(|&(hg, err)| hg.is_normal() && err <= f64::EPSILON * hg.abs())
    {
        return Some(hg);
    }
    // Tricomi's expansion if the series cancels by over 1e3 or doesn't converge.
    if cancellation > 1e3
        && let Some(hg) = chgm_tricomi(a, b, x, x0, tricomi)
    {
        return Some(hg);
    }
    // then, if the series is `lossy`, the backward recurrences from Boost.Math for non-integer a
    if sum.lossy(a, b, x) && a != a.trunc() {
        // NOTE: here `a` is in (-1, 2); only the (unused) error bound needs `a >= 1`.
        let m = |a, b| chgm_series(a, b, x, 0.0).map(|(s, _)| s);
        let neg_a = || hyp1f1_neg_a(a, b, x, x0.min(0.0), m);
        if let Some(hg) = near_poly(a1, b, x0).or_else(neg_a) {
            return Some(hg);
        }
    }
    // next, if the series cancels by over 1e5, DLMF 13.3.2 backward from b + n >= -a x / 2
    // (n <= 5000) if they differ by over twice its error
    let n = (-a * x / 2.0 - b).ceil();
    if large_cancellation && (1.0..=5e3).contains(&n) && sum.accurate() && a != a.trunc() && x > 0.0
    {
        let m = |b| chgm_series(a, b, x, x0).map_or(f64::NAN, |(hg, _)| hg);
        let (r, growth) = hyp1f1_b_recurrence(a, b, x, n as i32, [m(b + n), m(b + (n + 1.0))]);
        let err = f64::EPSILON * (growth + n);
        if (r - hg).abs() > 2.0 * err * r.abs() {
            return Some(r);
        }
    }
    None
}

#[inline]
pub(crate) fn chgm_terminating(a: f64, b: f64, x: f64) -> Option<f64> {
    const MIN_TRICOMI_DEGREE: f64 = 32_768.0;
    // Unlike in xsf, evaluate the terminating polynomial for nonintegral b < a (#2839).
    if b < a
        && b != b.trunc()
        && x < 0.0
        && x.is_finite()
        && a >= -MAX_SERIES_ITERATIONS
        && is_neg_int(a)
    {
        // Within a factor of two of the linear root, x - b is exact.
        if a == -1.0 && (2.0 * b..=0.5 * b).contains(&x) {
            return Some((x - b) / -b);
        }
        // Prefer a short polynomial only when the Kummer argument reaches its degree.
        let short = x <= a && -a <= f64::from(f64::MANTISSA_DIGITS);
        let hg = LazyCell::new(|| chgm(x, a, b));
        if !short && -a > -x * ((b - a) / b) && !hg.is_nan() {
            return Some(*hg);
        }
        return Some(chgm_neg_b_poly(a, b, x).unwrap_or_else(|| *hg));
    }
    // Unlike in xsf, try the phase-corrected Tricomi expansion before
    // stepping through a long Laguerre recurrence for low positive b.
    if (-MAX_SERIES_ITERATIONS..=-MIN_TRICOMI_DEGREE).contains(&a)
        && a == a.trunc()
        && (0.5..=8.0).contains(&b)
        && -a * x > b
    {
        chgm_tricomi(a, b, x, x, Tricomi::CorrectPhase)
    } else {
        None
    }
}

/// Kummer's function `M(a, b, x)`.
///
/// Unlike in xsf, in code order (`x0` is the argument; from 5 on, `a` and `x` are `b - a` and
/// `-x0` if `x0 < 0`, DLMF 13.2.39):
///
/// 1. NaNs, `a = 0`, and `a = b` for finite non-pole `b` return at once (scipy/xsf#365). At the
///    poles `b = 0, -1, ...`, unless the series terminates before them, so do 1 for `x = 0` and
///    NaN otherwise, and else `chgm_pole_poly` if `x < 0 || a = b` (no issue); for `b < -10^6`,
///    where it can give up, its NaN leaves the methods below.
/// 2. For `-10^6 <= a = -n`, non-integer `b < a` and finite `x0 < 0`, the caller tries the
///    terminating polynomial (#2839), deferring long recurrences until `chgm` fails.
///    For non-integer `b - a < 0`, `30 + |b| < -x0 < 100000`, or `b > 0` and `0 < -x0` if rounding
///    `b - a` errs by more than a rounding: the series of DLMF 13.2.39 in double-double with the
///    exact `b - a`, if its error bound is below `eps` (no issue).
/// 3. For `128 <= x0 <= MAXLOG` try the bounded endpoint expansion. Non-integer `b < 0`:
///    `chgm_neg_b`, if that is accurate (scipy/xsf#365).
/// 4. `a = -n >= -10^6`, `b > 0`, `x0 < -n`: `chgm_poly` (#2251).
/// 5. `a = -n >= -10^6`, `b > 0`, `n x > b`: `chgm_poly`, if finite (scipy/xsf#365). For
///    `x0 <= -700` and rounded `b - a`, require an estimated relative error of at most `sqrt(eps)`
///    within the Laguerre root bound and try `cchg_fixed` beyond it (`4n + 2b < -x0 < inf`). For
///    `-700 <= x0 < 0` and rounded `b - a`, try `hyp1f1_near_poly` first. For exact `b - a` beyond
///    the bound, return a signed zero if a bound on `|e^x0 M|` underflows.
/// 6. For `MAXLOG/2 < x0` and `0 < b < x0`, try the scaled double-double series if
///    `2 <= a <= b` and `x0 <= MAXLOG` or if `a < -1` is
///    non-integer and `x0 > 2(b - 2a)`, past `MAXLOG` only if the log of the leading term of DLMF
///    13.7.2 is at most `MAXLOG`. Accept a normal result with estimated relative error at most
///    `eps`; otherwise try the ordinary series for `a >= 2`, `b > 0`, or `a > -1`, `x > 30 + |b|`
///    (scipy/xsf#365).
/// 7. No recurrence in `a` over 10^6 steps, nor for the series with non-integer `b < 0`, but that
///    series at `a` itself, or the one at `x0 < 0`, if accurate, or else an overflow (see below), 0
///    or NaN (scipy/xsf#365).
/// 8. The terms don't underflow (see `rescale_term`, scipy/xsf#544), and a negligible nonzero term
///    only marks convergence if they can't grow again (scipy/xsf#454).
/// 9. Non-integer `b < 0`: up to 100000 terms, until the rest is negligible (scipy/xsf#365).
/// 10. An unconverged sum is scaled by `e^x0` (DLMF 13.2.39) too, and past 500 terms with
///     `mul_exp` for `x0 <= -700` (scipy/xsf#365).
/// 11. A sum that cancels or doesn't converge: see `chgm_fallback` (scipy/xsf#365), which tries
///     `hyp1f1_near_poly` before the recurrences in binary64.
/// 12. NaN if a sum is wrong or lossy (see `KummerSum`), for finite `a`, `x0` and non-pole `b`
///     (scipy/xsf#365).
pub(crate) fn chgm(x: f64, a: f64, b: f64) -> f64 {
    chgm_with(x, a, b, hyp1f1_near_poly)
}

/// `chgm` with a given `hyp1f1_near_poly`: none for the initial values of `hyp1f1_neg_b`, whose
/// error estimate misses what these share, e.g. if `b + n` is rounded
#[allow(clippy::needless_late_init)]
fn chgm_with(mut x: f64, mut a: f64, b: f64, near_poly: Kummer) -> f64 {
    // ===================================================
    // Purpose: Compute confluent hypergeometric function
    //          M(a,b,x)
    // Input  : a  --- Parameter
    //          b  --- Parameter ( b <> 0,-1,-2,... )
    //          x  --- Argument
    // Output:  HG --- M(a,b,x)
    // Routine called: CGAMA for computing complex ln[Г(x)]
    // ===================================================

    let mut a0 = a;
    let a1 = a;
    let x0 = x;
    let mut hg = 0.0;

    // Unlike in xsf (scipy/xsf#365), NaN at once, and M(0, b, x) = 1 and M(b, b, x) = e^x
    // (DLMF 13.6.3, 13.6.1), without the O(a) recurrence below
    if a.is_nan() || b.is_nan() || x.is_nan() {
        return f64::NAN;
    }
    let neg_b = b < 0.0 && b != b.trunc();
    // b is not a pole 0, -1, ...
    let regular = b > 0.0 || neg_b;
    if b.is_finite() && (a == 0.0 || regular && a == b) {
        return if a == 0.0 { 1.0 } else { x.exp() };
    }
    // Unlike in xsf, at the poles of b also M(0, b, x) = 1 above and the limit M(a, b, 0) = 1, and
    // otherwise NaN unless the series terminates before them
    if b.is_finite() && !regular {
        if !(is_nonpos_int(a) && b <= a) {
            return if x == 0.0 { 1.0 } else { f64::NAN };
        }
        // Unlike in xsf, sum the polynomial itself: for x < 0, xsf sums e^x M(b - a, b, -x), whose
        // series stops at the pole too early, and for a = b, x > 0 its term ratio is 0/0
        if x < 0.0 || a == b {
            let p = chgm_pole_poly(a, b, x);
            // for b < -10^6, where the sum can give up, NaN leaves the methods below
            if !p.is_nan() || b >= -MAX_SERIES_ITERATIONS {
                return p;
            }
        }
    }

    // Unlike in xsf, combine the exact linear Kummer transform with the
    // exponential before rounding to the subnormal range.
    if x <= GRADUAL_EXP_X0 && x.is_finite() && regular && two_sum(b, -a) == (-1.0, 0.0) {
        // For x <= -800, exp(x) * (1 + |x| 2^53) is below half a minsubnormal,
        // since the exact unit difference of a and b implies |b| >= 2^-53.
        if x <= -800.0 {
            return 0.0_f64.copysign((b + x) / b);
        }
        // Shift the exponential so the product is measured in units of 2^-1074.
        let units =
            ((Dd::new(b) + x) / b) * (Dd::new(x) + Dd::LN_2 * -f64::from(MIN_SUBNORMAL_EXP)).exp();
        return units.round_subnormal_units();
    }

    // Unlike in xsf, negative x has its own methods (see `chgm_neg_x`)
    if regular
        && a.is_finite()
        && let Some(hg) = chgm_neg_x(x, a, b)
    {
        return hg;
    }
    // Unlike in xsf, try the bounded dominant expansion once x/8 can reach |b-a| + 16.
    if (128.0..=MAXLOG).contains(&x)
        && let Some(hg) = chgm_large_x_asymptotic(Dd::new(a), Dd::new(b), x)
    {
        return hg;
    }
    // Unlike in xsf (scipy/xsf#365), non-integer b < 0 has its own methods (see `chgm_neg_b`)
    if neg_b && a.is_finite() && x.is_finite() {
        let root = -b;
        // Unlike in xsf, use the exact degree-one Kummer transform exp(x) * (b + x) / b.
        // Away from the root, |(b + x)/b| >= 2^-54, which forces overflow at x >= 750.
        if (x == root || x >= 750.0) && two_sum(b, -a) == (-1.0, 0.0) {
            return if x == root {
                0.0
            } else {
                f64::INFINITY.copysign(root - x)
            };
        }
        if let Some(hg) = chgm_neg_b(x, a, b) {
            return hg;
        }
    }

    // Unlike in xsf, sum the polynomial M(-n, b, x) directly for x < -n, where its terms have one
    // sign and are fewer than those of the series of DLMF 13.2.39 (over -x)
    if x < a && b > 0.0 && is_nonpos_int(a) && a >= -MAX_SERIES_ITERATIONS {
        let n = -a as i32;
        return chgm_poly(n, laguerre_poly(n, b, x), 0.0).0;
    }

    //  DLMF 13.2.39
    if x < 0.0 {
        a = b - a;
        a0 = a;
        x = x.abs();
    }
    // Unlike in xsf (scipy/xsf#365), use a scaled Laguerre recurrence (`chgm_poly`) for the
    // terminating polynomial M(-n, b, x), up to n = 10^6 (the cost bound of `hyp1f1_neg_a`), with
    // the Kummer exponential carried in the scale for `x0 <= -700`.
    if is_neg_int(a) && a >= -MAX_SERIES_ITERATIONS && b > 0.0 && -a * x > b {
        let n = -a as i32;
        // the Laguerre root bound
        let kappa = 2.0 * b - 4.0 * a;
        let rounding = two_sum(b, -a1).1;
        // Unlike in xsf, keep the exact b - a if rounding it to -n drops a dominant tail.
        if (GRADUAL_EXP_X0..0.0).contains(&x0)
            && rounding != 0.0
            && let Some(hg) = near_poly(a1, b, x0)
        {
            return hg;
        }
        if x0 > GRADUAL_EXP_X0 || x <= kappa {
            // Unlike in xsf, sum M(-n, b, x) accurately next to its zeros, unless rounding b - a
            // moves these.
            let poly = if x0 > 0.0 || rounding == 0.0 {
                laguerre_poly_checked(n, b, x)
            } else {
                laguerre_poly(n, b, x)
            };
            let (value, log_derivative) = chgm_poly(n, poly, x0.min(0.0));
            // Unlike in xsf, reject a rounded Kummer transform for x0 <= -700 whose estimated
            // relative error exceeds `SQRT_EPSILON`, as `KummerSum::accurate`. Rounding b - a
            // shifts the roots by about |rounding dx/dn|, and so M by |rounding M'(x) dx/dn|.
            // The Liouville-Green phase int_0^x sqrt((kappa - t)/(4t)) dt gives
            // |dx/dn| = 4 asin(sqrt(x/kappa)) sqrt(x/(kappa - x)).
            let accurate = x0 > GRADUAL_EXP_X0
                || rounding == 0.0
                || (rounding * log_derivative).abs() * 4.0 * (x / kappa).sqrt().asin()
                    / (x * (kappa - x)).sqrt()
                    <= SQRT_EPSILON;
            if value.is_finite() && accurate {
                return value;
            }
        } else if rounding == 0.0 && x.is_finite() {
            // Beyond the last root, |M| <= x^n/(b)_n. Here b >= 2^-52 and n <= 10^6,
            // so log(exp(-x) |M|) <= n (1 + log(x/n)) + 50 - x.
            // The tangent at x/n = 4 bounds this by 1.39*n + 50 - 0.75*x.
            if x.mul_add(-0.75, (-a).mul_add(1.39, 50.0)) <= -750.0 {
                return neg_if_odd(a, 0.0);
            }
            let (value, _) = chgm_poly(n, laguerre_poly(n, b, x), x0);
            if value.is_finite() {
                return value;
            }
        } else if x.is_finite()
            // Unlike in xsf, keep the exact b - a in fixed point. Rounding b - a to -n drops the
            // tail after term n, which can dominate beyond the last root.
            && let Some(value) = cchg_fixed(a1, b, c64(x0, 0.0))
        {
            return value.re;
        }
    }
    // Unlike in xsf, try a scaled double-double series for large positive x.
    if x0 > MAXLOG / 2.0
        && 0.0 < b
        && b < x0
        && ((2.0..=b).contains(&a) && x0 <= MAXLOG
            || a < -1.0
                && x0 > 2.0 * (b - 2.0 * a)
                && !is_neg_int(a)
                && (x0 <= MAXLOG || gammaln(b) - gammaln(a) + (a - b) * x0.ln() + x0 <= MAXLOG))
        && let Some(hg) = chgm_large_x_series(a, b, x0)
    {
        return hg;
    }
    // Unlike in xsf (scipy/xsf#365), all of the series DLMF 13.2.2, also for x <= -700; for b < 0
    // only if finite, since the alternating terms (n < -b) can overflow first
    let series = (a >= 2.0 && b > 0.0) || (a > -1.0 && x > 30.0 + b.abs());
    if series
        && a.is_finite()
        && b.is_finite()
        && x.is_finite()
        && let Some((hg, _)) = chgm_series(a, b, x, x0)
        && (b > 0.0 || hg.is_finite())
    {
        return hg;
    }
    // Unlike in xsf (scipy/xsf#365), NaN if a sum below is wrong, except at the poles of b and for
    // infinite a or x
    let check = a1.is_finite() && x0.is_finite() && regular;
    let mut nl = 0;
    let mut la = 0;
    let mut direct = false;
    if a >= 2.0 {
        // preparing terms for DLMF 13.3.1
        nl = 1;
        // NOTE: `(int)a` is UB for a >= 2^31 (see `int_x86`).
        la = int_x86(a);
        // Unlike in xsf (scipy/xsf#365), not if that takes over 10^6 steps, nor for the series
        // below with b < 0, where it is unstable (see `direct` below)
        if f64::from(la) > MAX_SERIES_ITERATIONS || check && neg_b && x <= 30.0 + b.abs() {
            (direct, nl, la) = (true, 0, 0);
        }
        a -= f64::from(la + 1);
    }
    let mut y0 = 0.0;
    let mut y1 = 0.0;
    let mut accurate = false;
    let mut overflow = false;
    let mut wrong = false;
    for n in 0..=nl {
        if a0 >= 2.0 {
            a += 1.0;
        }
        if (x <= 30.0 + b.abs()) || (a < 0.0) {
            // Unlike in xsf (scipy/xsf#365), with more than 500 terms for non-integer b < 0, and
            // NaN in the end if the sum is wrong or lossy
            let sum = match chgm_sum(a, b, x, x0, if check && neg_b { MAX_TERMS } else { 500 }) {
                ControlFlow::Break(value) => return value,
                ControlFlow::Continue(sum) => sum,
            };
            accurate = sum.accurate();
            wrong |= check && (sum.wrong(a, b, x, neg_b) || sum.lossy(a, b, x));
            // |M| > MAX if the sum overflows where its terms keep their sign (not `wrong`)
            overflow = check && sum.hg.is_infinite() && !wrong;
            hg = sum.hg;
            // DLMF 13.2.39 (cf. above); unlike in xsf (scipy/xsf#365), also if the series doesn't
            // converge within 500 terms, and after 500 terms (finite if not `wrong`) with `mul_exp`
            // for x <= -700, where e^x can be subnormal
            if x0 <= GRADUAL_EXP_X0 && sum.terms > 500 {
                hg = mul_exp(hg, x0);
            } else if x0 < 0.0 {
                hg *= x0.exp();
            }
            // Unlike in xsf (scipy/xsf#365), a sum that cancels or doesn't converge is replaced
            // if another method applies
            if let Some(hg) =
                chgm_fallback(a, a0, a1, b, x, x0, hg, &sum, Tricomi::Standard, near_poly)
            {
                return hg;
            }
        } else {
            // DLMF 13.7.2 & 13.2.4, SUM2 corresponds to first sum
            let cta = cgama(c64(a, 0.0), 0);
            let ctb = cgama(c64(b, 0.0), 0);
            let xg = b - a;
            let ctba = cgama(c64(xg, 0.0), 0);
            let mut sum1 = 1.0;
            let mut sum2 = 1.0;
            let mut r1 = 1.0;
            let mut r2 = 1.0;
            for i in 1..9 {
                r1 = -r1 * (a + f64::from(i) - 1.0) * (a - b + f64::from(i)) / (x * f64::from(i));
                r2 = -r2 * (b - a + f64::from(i) - 1.0) * (a - f64::from(i)) / (x * f64::from(i));
                sum1 += r1;
                sum2 += r2;
            }
            let hg1;
            let hg2;
            if x0 >= 0.0 {
                hg1 = (ctb - ctba).exp().re * x.powf(-a) * (PI * a).cos() * sum1;
                hg2 = (ctb - cta + x).exp().re * x.powf(a - b) * sum2;
            } else {
                // DLMF 13.2.39 (cf. above)
                hg1 = (ctb - ctba + x0).exp().re * x.powf(-a) * (PI * a).cos() * sum1;
                hg2 = (ctb - cta).exp().re * x.powf(a - b) * sum2;
            }
            hg = hg1 + hg2;
        }
        /* 25 */
        if n == 0 {
            y0 = hg;
        }
        if n == 1 {
            y1 = hg;
        }
    }
    // Unlike in xsf (scipy/xsf#365), if `direct`, the series above (at a itself) if accurate, else
    // for x < 0 the one without DLMF 13.2.39, else an overflow
    if direct && !accurate {
        if x0 < 0.0
            && let Some((hg, _)) = chgm_series(a1, b, x0, 0.0).filter(half_accurate)
        {
            return hg;
        }
        // and |e^x0 M| > MAX too if the series with that factor also overflows
        if overflow
            && let Some((hg, _)) = chgm_series(a, b, x, x0)
            && hg.is_infinite()
        {
            return hg;
        }
        // DLMF 13.4.1: 0 < M(a, b, x) <= I_s(a, b - a) + e^(s x) for x < 0 < a < b, s in [0, 1]
        let s = a1 / (2.0 * b);
        let zero =
            x0 < 0.0 && 0.0 < a1 && a1 < b && crate::betainc(a1, b - a1, s) + (s * x0).exp() == 0.0;
        return if zero { 0.0 } else { f64::NAN };
    }
    if wrong {
        return f64::NAN;
    }
    if a0 >= 2.0 {
        // DLMF 13.3.1
        for _i in 1..la {
            hg = ((2.0 * a - b + x) * y1 + (b - a) * y0) / a;
            y0 = y1;
            y1 = hg;
            a += 1.0;
        }
    }
    // a = a1;
    // x = x0;
    hg
}

/// The digits that `chgu` takes as accurate
///
/// Unlike in xsf (scipy/xsf#380), chgus and chgul need 12 digits (instead of 9) to be returned at
/// once (step 1); chgubi needs as many to be kept as is (step 2).
pub(super) const ID_MIN: i32 = 12;

/// The digits below which `chgu` flags its result (NaN in `hypu`)
const ID_ACCEPT: i32 = 6;

/// Tricomi's function `U(a, b, x)`.
///
/// Unlike in xsf (scipy/xsf#380), which returns the first of `chgus` and `chgul` with 9 digits,
/// and else its step 2:
///
/// 1. `chgus` (non-integer `b`, or 1), then `chgul`. The first with `ID_MIN` digits is returned
///    (`chgus` not if `chgus_deferred`, and with just `ID_MIN` not if `chgul` has more, unless that
///    terminates); otherwise the better of the two is kept as `(hu0, id0)`.
/// 2. Try `hypu_miller` for `d == 0`. Below `ID_MIN` digits or on failure, choose by region:
///    - `a >= 1`: `chgubi` (nonzero integer `b < 1001`, any of `bl1` to `bl3`); `chguit`
///      otherwise, or if `chgubi` has fewer than `ID_MIN` digits and both are finite
///      - an overflowing `chguit` is redone without `x^(1-b)` in the integral, unless step 1 has 9
///        digits
///      - then, if neither this nor step 1 has `ID_ACCEPT` digits, the recurrence in `b` (for
///        `LOG_MAP_B <= b < 1000` and `x < 1`)
///    - `a < 1`, `b <= a`: `chguit` for `U(a-b+1, 2-b, x)`, times `x^(1-b)`; for `-1e5 <= b <= 0`
///      with `x^(1-b)` in the integral if that product isn't normal or step 1 overflowed
///    - `a < 1`, `b > a`: `chgubi` (nonzero integer `b`); the recurrence in `a > -1000` otherwise,
///      or if neither `chgubi` (finite) nor step 1 has `ID_MIN` digits, unless a
///      finite `chgubi` (or `chgus_near_1` in step 1) has at least as many estimated digits as
///      the recurrence (by the cancellation of its two starting values)
/// 3. If `hu0` has 9 to 11 digits, or more than step 2 (and isn't NaN), the result of step 2 only
///    replaces it if the two agree within 10 times its error estimate (step 2 can be far off, e.g.
///    for small `x`). A NaN of step 2 doesn't replace a finite `hu0`.
///
/// `ID_MIN` and the factor 10 are empirical.
pub(crate) fn chgu(
    x: f64,
    mut a: f64,
    mut b: f64,
    d: f64,
    md: &mut i32,
    isfer: &mut i32,
    digits: &mut i32,
    digits_rec: &mut i32,
) -> f64 {
    // =======================================================
    // Purpose: Compute the confluent hypergeometric function
    //          U(a,b,x)
    // Input  : a  --- Parameter
    //          b  --- Parameter
    //          x  --- Argument  ( x > 0 )
    //          D  --- Rounding error of a - b + 1 (unlike in xsf)
    // Output:  HU --- U(a,b,x)
    //          MD --- Method code
    //          ISFER --- Error flag
    //          DIGITS --- Estimated number of digits (unlike in xsf)
    //          DIGITS_REC --- Estimated digits of HU by the recurrence in a, else unchanged
    //                         (unlike in xsf)
    // Routines called:
    //      (1) CHGUS for small x, or the x = 0 limit ( MD=1 )
    //      (2) CHGUL for large x ( MD=2 )
    //      (3) CHGUBI for integer b ( MD=3 )
    //      (4) CHGUIT for numerical integration ( MD=4 )
    // =======================================================

    let mut id1: i32 = 0;
    let mut hu = 0.0;
    // the digits of the result of the recurrence in a, while `hu` is that
    let mut id_rec_result = None;

    let aa = a - b + 1.0;
    *isfer = 0;
    // Unlike in xsf, return the x = 0 limit when Γ(1 + a - b) overflows and its
    // relative correction is below roundoff.
    // Integrating 1 - exp(-xt) <= xt in DLMF 13.4.4 gives 0 <= 1 - U(x) / U(0) <= ax / (-b).
    if x <= MACHEP
        && a >= 1.0
        && b < 0.0
        && (MAXGAM..f64::INFINITY).contains(&aa)
        && x < MACHEP * (-b / a)
    {
        let c = 1.0 - Dd::new(b);
        if let Some(u) = abs_gamma_ratio_dd([c], [c + a]) {
            *md = 1;
            *digits = super::subnormal_digits(u, f64::from(ID_MIN)) as i32;
            return u;
        }
    }
    // (as a and b change for b <= a < 1)
    let (a_arg, b_arg) = (a, b);
    // NOTE: `(int)a` (and `(int)aa` below) is UB in C++ if out of `int` range (incl.
    // inf/NaN; GCC/x86 gives INT_MIN); here it saturates. Either way an out-of-range value never
    // compares equal, so the results of these comparisons are the same.
    let il1 = (a == f64::from(a as i32)) && (a <= 0.0);
    let il2 = (aa == f64::from(aa as i32)) && (aa <= 0.0);
    let bl1 = (x <= 5.0) || (x <= 10.0 && a <= 2.0);
    let bl2 = (x > 5.0) && (x <= 12.5) && ((a >= 1.0) && (b >= a + 4.0));
    let bl3 = (x > 12.5) && (a >= 5.0) && (b >= a + 5.0);
    let bn = b.fract() == 0.0 && b != 0.0;

    let mut id = -100;
    // Unlike in xsf (scipy/xsf#380), also not for the integers |b| >= 2^31, but for b = 1 (by
    // `chgus_near_1`, which also holds there)
    if b != b.trunc() || b == 1.0 {
        hu = chgus(x, a, b, d, false, &mut id1);
        *md = 1;
    }
    let hu1 = hu;
    let chgus_accepted = id1 >= ID_MIN && !chgus_deferred(a, b, x, id1);
    // Unlike in xsf, chgul is tried for all a, b and x, as its error estimate is a bound, also if
    // chgus has just `ID_MIN` digits, and then used if it has more (but not its terminating sum,
    // which can cancel)
    let keep_chgus = chgus_accepted && (id1 > ID_MIN || il1 || il2);
    if !keep_chgus {
        hu = chgul(x, a, b, d, &mut id);
        // Unlike in xsf, retry with the exact degree when the alternate
        // terminating parameter is integral only after rounding.
        if il1 && il2 && aa > f64::from(i32::MIN) && d == 0.0 && b.fract() != 0.0 && hu.is_finite()
        {
            // Keep the existing result when it already agrees to 12 digits.
            if let Some(value) = chgul_exact_polynomial(x, a, b, hu.is_normal())
                && (value - hu).abs() > 1e-12 * value.abs()
            {
                (hu, id) = (value, ID_MIN);
            }
        }
        *md = 2;
        if id >= ID_MIN && (id > id1 || !chgus_accepted) {
            *digits = super::subnormal_digits(hu, id.into()) as i32;
            return hu;
        }
        if id1 > id {
            *md = 1;
            id = id1;
            hu = hu1;
        }
    }
    if chgus_accepted {
        *md = 1;
        *digits = super::subnormal_digits(hu1, id1.into()) as i32;
        return hu1;
    }
    // step 1's best
    let (hu0, id0) = (hu, id.max(id1));
    // Unlike in xsf, try Miller's algorithm before the slower regional methods.
    if d == 0.0
        && let Some((miller, digits)) = super::hypu_miller(a, b, x)
        && digits >= f64::from(ID_MIN)
    {
        hu = miller;
        id = digits as i32;
    } else if a >= 1.0 {
        // `chguit` at `(a, b)` and its digits
        let chguit_id = |a: f64, b: f64, kummer: bool| {
            let mut id = 0;
            (chguit(x, a, b, kummer, &mut id), id)
        };
        // Unlike in xsf (scipy/xsf#380), chguit is used for b - 1 >= 1000, where chgubi gives up
        let ubi = bn && (bl1 || bl2 || bl3) && b - 1.0 < 1000.0;
        if ubi {
            hu = chgubi(x, a, b, &mut id);
            *md = 3;
        }
        // Unlike in xsf (scipy/xsf#380), chguit is also used if chgubi has fewer than `ID_MIN`
        // digits, unless chgubi overflows (e.g. for b < -170, where chguit is often wrong too) or
        // chguit does (e.g. U(150, 9, 0.1) = 2.23e-250)
        if !ubi || id < ID_MIN && hu.is_finite() {
            let (mut u, mut id_it) = chguit_id(a, b, false);
            // Unlike in xsf, an overflowing integral is redone without x^(1-b) (DLMF 13.2.40), as
            // Γ(a) U, or t^(a-1) in it, can overflow if U doesn't, e.g. for
            // U(20, 7 - 2e-11, 6e-18) = 2.1e88. Then x^(1-b) is applied in halves, as it can
            // overflow too. Only a finite result replaces the infinite one (e.g. not inf * 0 if
            // U overflows and x^(1-b) underflows).
            //
            // This is skipped if step 1 has 9 digits, since step 3 then keeps it anyway. After
            // chgubi, it is also done for inf / inf, where Γ(a) overflows as well, and then
            // only used if it has more digits than chgubi.
            if (u.is_infinite() || ubi && u.is_nan()) && id0 < 9 {
                let h = x.powf(0.5 * (1.0 - b));
                let (v, id_k) = chguit_id(a, b, true);
                let v = v * h * h;
                if v.is_finite() && (u.is_infinite() || id_k > id) {
                    (u, id_it) = (v, id_k);
                }
            }
            if !ubi || u.is_finite() {
                (hu, id) = (u, id_it);
                *md = 4;
            }
        }
        // Unlike in xsf, the forward recurrence in b if this and step 1 fail (e.g. near an integer
        // b), from b - n near 1 and 2, where chguit integrates over ln(1 + t)
        if (hu.is_nan() || id < ID_ACCEPT)
            && id0 < ID_ACCEPT
            && x < 1.0
            && (LOG_MAP_B..1000.0).contains(&b)
        {
            let (u, id_b) = super::hypu_fwd_b(a, b, x, (b - 1.0).round(), |c| {
                let (u, id) = chguit_id(a, c, false);
                (u, f64::from(id))
            });
            let id_b = id_b as i32;
            if !u.is_nan() && (hu.is_nan() || id_b > id) {
                (hu, id) = (u, id_b);
            }
        }
    } else if b <= a {
        let b00 = b;
        a -= b - 1.0;
        b = 2.0 - b;
        *md = 4;
        let kummer = (-1e5..=0.0).contains(&b00);
        // (not if Γ(a) overflows, as this is then 0 or NaN, and a NaN integral takes all the
        // refinements of chguit; see below)
        if !kummer || a <= MAXGAM {
            hu = chguit(x, a, b, false, &mut id);
            hu *= x.powf(1.0 - b00);
        }
        // Unlike in xsf (scipy/xsf#380), if this or the sum in chgul over- or underflows, or
        // Γ(a) overflows, x^(1-b) is moved into the integral, for -1e5 ≤ b ≤ 0 (where its
        // integrand is bounded at 0; in log space it loses about |b| ln|b| ε)
        if kummer && (a > MAXGAM || !hu.is_normal() || hu0.is_infinite()) {
            hu = chguit(x, a, b, true, &mut id);
            if hu0.is_infinite() {
                *digits = super::subnormal_digits(hu, id.into()) as i32;
                return hu;
            }
        }
    } else {
        // NOTE: xsf checks `bn && ~il1`, where `~il1` (-1 or -2) is always true
        if bn {
            hu = chgubi(x, a, b, &mut id);
            *md = 3;
        }
        // Unlike in xsf (scipy/xsf#380), the recurrence in a is used if no other method applies,
        // or if chgubi and chgul have fewer than `ID_MIN` digits (or chgubi overflows); a finite
        // chgubi is only replaced if the recurrence has more estimated digits, and so is
        // `chgus_near_1`, as its estimate is conservative
        let failed = id < ID_MIN || !hu.is_finite();
        let near_1 = (b - 1.0).abs() < NEAR_1_DD && id0 == id1 && hu0.is_finite();
        if (!bn || failed && id0 < ID_MIN) && a > -1000.0 {
            let (u, id_rec, id_result) = super::hypu_rec(a, d, b, x);
            let id_rec = id_rec as i32;
            if !u.is_nan() && (!bn || !hu.is_finite() || id_rec > id) && (!near_1 || id_rec > id0) {
                // (at most `ID_MIN`, as the estimate of the recurrence in a is not a bound)
                (hu, id, id_rec_result) = (u, id_rec.min(ID_MIN), Some(id_result as i32));
            }
        }
    }
    // NOTE: if none of the branches is taken (e.g. b = 0 and a < 0), `*md` is only set if
    // chgus/chgul was called (`hypu` passes an uninitialized `md`, but never reads it).

    // Unlike in xsf, a NaN here doesn't replace a finite result of step 1, e.g. of chguit for
    // subnormal x, where 1/x overflows
    if hu.is_nan() && hu0.is_finite() {
        (hu, id, id_rec_result) = (hu0, id0, None);
    }
    // Step 3. Unlike in xsf, also if step 1 has more digits than step 2, e.g. if chguit doesn't
    // converge
    if (id0 >= 9 || id0 > id) && !hu0.is_nan() {
        let tol = 10f64.powi(1 - id0) * hu0.abs();
        let agrees = hu == hu0 || hu0.is_finite() && (hu - hu0).abs() <= tol;
        if !agrees {
            (hu, id, id_rec_result) = (hu0, id0, None);
        }
        id = id.max(id0);
    }
    // Unlike in xsf, `chgus` is retried with `chgus_ln_prefactors` for fewer than `ID_MIN` digits
    // (even if at least `ID_ACCEPT`), a finite a, and a finite non-integer b, and kept if it has
    // more
    if id < ID_MIN && a_arg.is_finite() && b_arg.is_finite() && b_arg != b_arg.trunc() {
        let mut id_ln = 0;
        let u = chgus(x, a_arg, b_arg, d, true, &mut id_ln);
        if id_ln > id {
            (hu, id, id_rec_result) = (u, id_ln, None);
            *md = 1;
        }
    }
    // Unlike in xsf, retry DLMF 13.4.4 in y = ln(x t / s0) to resolve the small-x endpoint.
    let retry = a_arg >= MAXGAM.floor() && (2.0..MAXGAM).contains(&b_arg) && x <= 1.0;
    if retry
        && (id < ID_MIN || !hu.is_normal())
        && let Some((lg, _, _)) = ln_gamma(a_arg)
    {
        let s0 = b_arg - 1.0;
        let b1 = b_arg - a_arg - 1.0;
        let f = |y: f64| (s0 * (y - y.exp_m1()) + b1 * (x / (s0 * y.exp())).ln_1p()).exp();
        let tol = 64.0 * f64::EPSILON;
        let v = quad_unimodal(f, f64::NEG_INFINITY, f64::INFINITY, 0.0, s0.sqrt().recip(), tol);
        let ln_scale = ln_dd(s0) * s0 - s0 - ln_dd(x) * s0 - lg;
        if v.is_normal() && ln_scale.is_finite() {
            let u = exp_rounded_times(ln_scale, Dd::new(v));
            if id < ID_ACCEPT || hu.is_nan() || (u - hu).abs() > 8.0 * f64::EPSILON * hu.abs() {
                (hu, id, *md) = (u, ID_MIN, 4);
            }
        }
    }
    if id < ID_ACCEPT {
        *isfer = 6;
    }
    // Unlike in xsf, a subnormal U has fewer digits (also at the returns above), which doesn't
    // flag it (as no method does better), and isn't compared above (where it would favor other
    // methods that cancel to a normal U, e.g. `chgus` near U(167.7, -4, 1.22) = 4.9e-318)
    *digits = super::subnormal_digits(hu, id.into()) as i32;
    if let Some(id_result) = id_rec_result
        && hu.is_finite()
    {
        *digits_rec = super::subnormal_digits(hu, id.max(id_result).into()) as i32;
    }
    hu
}

fn chgubi(x: f64, a: f64, b: f64, id: &mut i32) -> f64 {
    // Unlike in xsf (scipy/xsf#380), for a < 1 with `digamma` and `gamma` instead of `psi_spec` and
    // `gamma2`, which lose digits near the poles (e.g. both are 8% off at -2 + 1e-15), unless Gamma
    // isn't normal or the result isn't finite, e.g. U(-169 - 3e-14, 14, 4) = inf (not inf - inf)
    if a < 1.0 {
        let hu = chgubi_with(x, a, b, id, false);
        if hu.is_finite() {
            return hu;
        }
    }
    chgubi_with(x, a, b, id, true)
}

/// `chgubi` with `psi_spec` and `gamma2` if `xsf`, else with `digamma` and `gamma`
fn chgubi_with(x: f64, a: f64, b: f64, id: &mut i32, xsf: bool) -> f64 {
    // ======================================================
    // Purpose: Compute confluent hypergeometric function
    //          U(a,b,x) with integer b ( b = ±1,±2,... )
    // Input  : a  --- Parameter
    //          b  --- Parameter
    //          x  --- Argument
    // Output:  HU --- U(a,b,x)
    //          ID --- Estimated number of significant digits
    // Routines called:
    //      (1) GAMMA2 for computing gamma function Г(x)
    //      (2) PSI_SPEC for computing psi function
    // ======================================================

    const EL: f64 = EGAMMA;

    /// `y f(1) f(2) ... f(m)`, with `y` and the result as `(p, e)` for `p 2^e`
    fn prod(y: (f64, i32), m: i32, f: impl Fn(f64) -> f64) -> (f64, i32) {
        (1..=m).fold(y, |(p, e), j| {
            let (p, k) = frexp_f64(p * f(f64::from(j)));
            (p, e + k)
        })
    }

    // Unlike in xsf (scipy/xsf#380), NaN for |b - 1| >= 1000, without ~150 n steps
    if (b - 1.0).abs() >= 1000.0 {
        return f64::NAN;
    }
    *id = -100;
    let n = (b - 1.0).abs() as i32;
    let ps = if xsf { psi_spec(a) } else { digamma_plain(a) };
    // Unlike in xsf, the prefactors `ua` and `ub` are products of ratios with their exponents
    // apart (`p 2^e`), as n!, x^n and Γ(a) over- or underflow where U(a, b, x) doesn't (e.g.
    // for U(0.936, 172, 197)), and `a -+ n` rounds.
    //
    // 1 / Γ(a) = rg, by Γ(a) = Γ(a0) (a - 1) ... (a - m) for a > 171, where it
    // overflows, and Γ(a0) = Γ(a) (a0 - 1) ... (a0 + m) for a < -170, where it underflows.
    // Beyond |m| = 1e5, rg is 0 or infinite, like U(a, b, x).
    let m = (a - 171.0).clamp(0.0, 1e5).ceil() + (a + 170.0).clamp(-1e5, 0.0).floor();
    let a0 = a - m;
    let ga = if xsf { gamma2(a0) } else { gamma(a0) };
    // `chgubi` then retries with `psi_spec` and `gamma2`
    if !xsf && !ga.is_normal() {
        return f64::NAN;
    }
    let (pg, eg) = frexp_f64(ga);
    let shift = |j| if m > 0.0 { 1.0 / (a - j) } else { a0 - j };
    let rg = prod((1.0 / pg, -eg), m.abs() as i32, shift);
    // x^n = pn 2^(n ex)
    let (px, ex) = frexp_f64(x);
    let pn = px.powf(f64::from(n));
    let (n0, n2, ua, mut ub);
    if b > 0.0 {
        (n0, n2) = (0, -n);
        // (-1)^(n+1) / (n! Γ(a - n)), by `ln_1p` for |a| < 1, as j - a rounds off a tiny a
        ua = if a.abs() < 1.0 {
            let l: f64 = (1..=n).map(|j| (-a / f64::from(j)).ln_1p()).sum();
            (-rg.0 * l.exp(), rg.1)
        } else {
            prod((-rg.0, rg.1), n, |j| (j - a) / j)
        };
        // (n - 1)! / (x^n Gamma(a))
        ub = prod((rg.0 / pn, rg.1 - n * ex), n - 1, |j| j);
    } else {
        (n0, n2) = (n, 0);
        // (-1)^(n-1) x^n / (n! Gamma(a)) and (n - 1)! / Gamma(a + n)
        ua = prod((-rg.0 * pn, rg.1 + n * ex), n, |j| -1.0 / j);
        ub = prod((rg.0 / a, rg.1), n - 1, |j| j / (a + j));
    }
    // Unlike in xsf, the factors of the series are a + (n0 + k - 1) (xsf has a0 + k - 1 with
    // a0 = a + n0, and likewise for a2 = a + n2), which round once, as a +- n loses the low digits
    // of a for large n, e.g. for U(0.936, 150, 170)
    let mut hm1 = 1.0;
    let mut r = 1.0;
    let mut hmax: f64 = 0.0;
    let mut h0 = 0.0;
    for k in 1..=150 {
        r = r * (a + f64::from(n0 + k - 1)) * x / f64::from((n + k) * k);
        hm1 += r;
        let hu1 = hm1.abs();

        if hu1 > hmax {
            hmax = hu1;
        }
        if (hm1 - h0).abs() < hm1.abs() * 1.0e-15 {
            break;
        }
        h0 = hm1;
    }

    let (hmax1, t1) = (hmax, r);
    hm1 *= x.ln();
    let mut s0 = 0.0;

    for m in 1..=n {
        if b >= 0.0 {
            s0 -= 1.0 / f64::from(m);
        }
        if b < 0.0 {
            s0 += (1.0 - a) / (f64::from(m) * (a + f64::from(m) - 1.0));
        }
    }

    let mut hm2 = ps + 2.0 * EL + s0;
    let mut t2 = 0.0;
    r = 1.0;
    hmax = 0.0;

    for k in 1..=150_i32 {
        let mut s1 = 0.0;
        let mut s2 = 0.0;

        if b > 0.0 {
            for m in 1..=k {
                s1 -= (f64::from(m) + 2.0 * a - 2.0) / (f64::from(m) * (f64::from(m) + a - 1.0));
            }
            for m in 1..=n {
                s2 += 1.0 / f64::from(k + m);
            }
        } else {
            for m in 1..=k + n {
                s1 += (1.0 - a) / (f64::from(m) * (f64::from(m) + a - 1.0));
            }
            for m in 1..=k {
                s2 += 1.0 / f64::from(m);
            }
        }

        let hw = 2.0 * EL + ps + s1 - s2;
        r = r * (a + f64::from(n0 + k - 1)) * x / f64::from((n + k) * k);
        t2 = r * hw;
        hm2 += t2;
        let hu2 = hm2.abs();

        if hu2 > hmax {
            hmax = hu2;
        }

        // NOTE: `h0` is not reset: in the first iteration it still holds the last `hm1` of the
        // first series (before `hm1 *= log(x)`).
        if ((hm2 - h0) / hm2).abs() < 1.0e-15 {
            break;
        }

        h0 = hm2;
    }

    let mut hm3 = 1.0;
    if n == 0 {
        hm3 = 0.0;
    }
    r = 1.0;
    for k in 1..n {
        r = r * (a + f64::from(n2 + k - 1)) / f64::from((k - n) * k) * x;
        hm3 += r;
        // Unlike in xsf, scaled down (exactly) above SCALE, as hm3 overflows where ub underflows
        if hm3.abs() > SCALE {
            (r, hm3, ub.1) = (r / SCALE, hm3 / SCALE, ub.1 + LOG2_SCALE);
        }
    }
    // Unlike in xsf, the terms are added with the larger exponent of the nonzero ones split off
    let (sa, sb) = (ua.0 * (hm1 + hm2), ub.0 * hm3);
    let by_a = sb == 0.0 || sa != 0.0 && ua.1 > ub.1;
    let e = if by_a { ua.1 } else { ub.1 };
    let [ua, sa, sb] = [ua, (sa, ua.1), (sb, ub.1)].map(|(p, k)| ldexp_f64(p, k - e));
    let hu = ldexp_f64(sa + sb, e);
    // (as in xsf, inf - inf is NaN if both overflow)
    let t = ldexp_f64(sa, e) + ldexp_f64(sb, e);
    let hu = if hu.is_infinite() { t } else { hu };
    // Unlike in xsf (scipy/xsf#380), the digits are estimated from the rounding errors (of the
    // largest partial sums) and the truncation errors (the last terms) of the series. If `hu`
    // overflows (inf / inf) or underflows to 0 (0 / 0), `min` turns the NaN into 15 digits.
    //
    // Unlike in xsf, if n! overflows or Γ(a) is shifted, an infinite `hu` has the digits of the
    // sum without its exponent, as its sign can be a rounding error (e.g. for U(-160.5, 400, 300)).
    let unscaled = hu.is_infinite() && (m != 0.0 || f64::from(n) > MAXGAM - 1.0);
    let k = if unscaled { 0 } else { e };
    let lnx = x.ln().abs();
    let round = 1e-15 * (ua.abs() * (hmax1 * lnx + hmax) + sb.abs());
    let trunc = ua.abs() * (t1.abs() * lnx + t2.abs());
    *id = (-(ldexp_f64(round + trunc, k) / ldexp_f64(sa + sb, k).abs()).log10()).min(15.0) as i32;
    hu
}

/// `chguit` integrates over `ln(1 + t)` for `b` below this (and `x < 1`), where the integrand at
/// `t` of order 1 isn't negligible (empirical; above it, it can overflow for tiny `x`)
const LOG_MAP_B: f64 = 2.5;

/// Whether `chgu` goes on to its other methods at `(a, b, x)` even if `chgus` claims `ID_MIN`
/// digits (`id`), for `b` near 1
fn chgus_deferred(a: f64, b: f64, x: f64, id: i32) -> bool {
    (a >= 1.0 || x >= 1.0) && (b - 1.0).abs() < NEAR_1_DD && id < NEAR_1_ID_DEFER
}

#[allow(clippy::let_and_return)]
fn chguit(x: f64, a: f64, b: f64, kummer: bool, id: &mut i32) -> f64 {
    // ======================================================
    // Purpose: Compute hypergeometric function U(a,b,x) by
    //          using Gaussian-Legendre integration (n=60)
    // Input  : a  --- Parameter ( a > 0 )
    //          b  --- Parameter
    //          x  --- Argument ( x > 0 )
    // Output:  HU --- U(a,b,z)
    //          ID --- Estimated number of significant digits
    // Routine called: GAMMA2 for computing Г(x)
    // ======================================================

    const T: [f64; 30] = [
        0.259597723012478e-01,
        0.778093339495366e-01,
        0.129449135396945e+00,
        0.180739964873425e+00,
        0.231543551376029e+00,
        0.281722937423262e+00,
        0.331142848268448e+00,
        0.379670056576798e+00,
        0.427173741583078e+00,
        0.473525841761707e+00,
        0.518601400058570e+00,
        0.562278900753945e+00,
        0.604440597048510e+00,
        0.644972828489477e+00,
        0.683766327381356e+00,
        0.720716513355730e+00,
        0.755723775306586e+00,
        0.788693739932264e+00,
        0.819537526162146e+00,
        0.848171984785930e+00,
        0.874519922646898e+00,
        0.898510310810046e+00,
        0.920078476177628e+00,
        0.939166276116423e+00,
        0.955722255839996e+00,
        0.969701788765053e+00,
        0.981067201752598e+00,
        0.989787895222222e+00,
        0.995840525118838e+00,
        0.999210123227436e+00,
    ];
    const W: [f64; 30] = [
        0.519078776312206e-01,
        0.517679431749102e-01,
        0.514884515009810e-01,
        0.510701560698557e-01,
        0.505141845325094e-01,
        0.498220356905502e-01,
        0.489955754557568e-01,
        0.480370318199712e-01,
        0.469489888489122e-01,
        0.457343797161145e-01,
        0.443964787957872e-01,
        0.429388928359356e-01,
        0.413655512355848e-01,
        0.396806954523808e-01,
        0.378888675692434e-01,
        0.359948980510845e-01,
        0.340038927249464e-01,
        0.319212190192963e-01,
        0.297524915007890e-01,
        0.275035567499248e-01,
        0.251804776215213e-01,
        0.227895169439978e-01,
        0.203371207294572e-01,
        0.178299010142074e-01,
        0.152746185967848e-01,
        0.126781664768159e-01,
        0.100475571822880e-01,
        0.738993116334531e-02,
        0.471272992695363e-02,
        0.202681196887362e-02,
    ];
    /// The composite 60-point Gauss-Legendre rule for `f` over `m` panels of width `2 g` from 0
    fn panels(m: i32, g: f64, f: impl Fn(f64) -> f64) -> f64 {
        let (mut sum, mut d) = (0.0, g);
        for _j in 1..=m {
            let mut s = 0.0;
            for k in 1..=30 {
                let t1 = d + g * T[k - 1];
                let t2 = d - g * T[k - 1];
                s += W[k - 1] * (f(t1) + f(t2));
            }
            sum += s * g;
            d += 2.0 * g;
        }
        sum
    }
    // DLMF 13.4.4, integration up to C (12/X, or as below)
    let a1 = a - 1.0;
    let b1 = b - a - 1.0;
    // Unlike in xsf (scipy/xsf#380), with `kummer` this is x^(b-1) U(a, b, x) = U(a-b+1, 2-b, x)
    // (DLMF 13.2.40), integrated over s = x t in log space, which can be finite where U or
    // x^(b-1) over- or underflows. The integrand peaks at s < b, so up to C = 12 + b.
    //
    // Unlike in xsf, for b < LOG_MAP_B (e.g. near 0, 1 or 2, where chgus cancels) and x < 1, up
    // to C = 1/x and over ln(1 + t): the integrand is then ~ t^(b-2) from t ~ 1 up to t ~ 1/x,
    // which uniform panels in t can't resolve for small x
    let log_map = !kummer && b < LOG_MAP_B && x < 1.0;
    let c = if kummer {
        12.0 + b
    } else if log_map {
        1.0 / x
    } else {
        12.0 / x
    };
    let lg = if kummer { gammaln(a) } else { 0.0 };
    let f = |t: f64| {
        if kummer {
            // s^(a-1) (s + x)^(b-a-1) e^(-s) / Gamma(a)
            (a1 * t.ln() + b1 * (t + x).ln() - t - lg).exp()
        } else if log_map {
            // without overflow of t^(a-1)
            (-x * t).exp() * (t / (1.0 + t)).powf(a1) * (1.0 + t).powf(b - 2.0)
        } else {
            (-x * t).exp() * t.powf(a1) * (1.0 + t).powf(b1)
        }
    };
    // Unlike in xsf (scipy/xsf#380), t = c u^3 for non-integer a < 4, which smooths the endpoint
    // singularity of t^(a-1), where the quadrature converges slowly (or not at all for a near 1)
    let int_a = a == a.trunc();
    let cubic = a < 4.0 && !int_a;
    let lc = c.ln_1p();
    // the integrand, times dt/du = 3 c u^2 if `cubic`; if `log_map`, t = (1 + c)^v - 1 with
    // v = u^3 for any non-integer a (as for `cubic`), else v = u
    let f_head = |u: f64| {
        if log_map {
            let (v, dv) = if int_a {
                (u, 1.0)
            } else {
                (u * u * u, 3.0 * u * u)
            };
            let t = (lc * v).exp_m1();
            dv * lc * (1.0 + t) * f(t)
        } else if cubic {
            let v = c * u * u;
            3.0 * v * f(v * u)
        } else {
            f(u)
        }
    };
    let mut hu0 = 0.0;
    let mut hu1 = 0.0;
    // Unlike in xsf, a refinement m (by dm) of an integral is only final if its last two relative
    // changes (if there are two) are small, as one can be small by chance where the error
    // oscillates. Their max times m / dm, about the error if it is ~ m^-p with p >= 1, gives the
    // id (in xsf it is 9).
    let (mut d_head, mut d_tail, mut d0) = (0.0, 0.0, 0.0);
    for m in (10..=100).step_by(5) {
        let g = if cubic || log_map { 0.5 } else { 0.5 * c } / f64::from(m);
        hu1 = panels(m, g, f_head);
        let d = (1.0 - hu0 / hu1).abs();
        d_head = d.max(d0) * f64::from(m / 5);
        if d < 1.0e-9 && d0 < 1.0e-9 {
            break;
        }
        // (the first "change" is from 0)
        d0 = if m == 10 { 0.0 } else { d };
        hu0 = hu1;
    }
    let ga = if kummer { 1.0 } else { gamma2(a) };
    hu1 /= ga;
    // DLMF 13.4.4 with substitution t=C/(1-u)
    // integration u from 0 to 1, i.e. t from C to infinity
    let mut hu2 = 0.0;
    // Unlike in xsf (scipy/xsf#380), a non-finite integrand (0 * inf) is recomputed in log space,
    // unless b is infinite or Γ(a) overflows (a > 171)
    let log_space = b1.is_finite() && a < 171.0;
    // the integrand times dt/du = t^2 / c
    let f_tail = |t: f64| {
        // t^2 overflows for x < ~1e-150
        if log_map {
            return t / c * (t * f(t));
        }
        let dt = t * t / c;
        if kummer {
            return dt * f(t);
        }
        let ft = dt * (-x * t).exp() * t.powf(a1) * (1.0 + t).powf(b1);
        if log_space && !ft.is_finite() {
            dt * (a1 * t.ln() + b1 * t.ln_1p() - x * t).exp()
        } else {
            ft
        }
    };
    d0 = 0.0;
    for m in (2..=10).step_by(2) {
        hu2 = panels(m, 0.5 / f64::from(m), |u| f_tail(c / (1.0 - u)));
        // NOTE: in the first iteration `hu0` still holds a `hu1` of the first integral (the
        // second-to-last one if that loop converged, else the last one), not divided by `ga`.
        let d = (1.0 - hu0 / hu2).abs();
        d_tail = d.max(d0) * f64::from(m / 2);
        if d < 1.0e-9 && d0 < 1.0e-9 {
            break;
        }
        d0 = if m == 2 { 0.0 } else { d };
        hu0 = hu2;
    }
    hu2 /= ga;
    let hu = hu1 + hu2;
    // An integral that is 0 (e.g. if its integrand underflows) adds no error. If U is 0 or
    // infinite (e.g. if it under- or overflows) it has 9 digits as in xsf, else none if NaN.
    // (relative to U, as d |h| can underflow)
    let err = |d: f64, h: f64| if h == 0.0 { 0.0 } else { d * (h / hu).abs() };
    let rel = err(d_head, hu1) + err(d_tail, hu2);
    // the rounding error, which grows with the exponents in the integrand and ln Γ(a)
    // (empirical)
    let rounding = 2.0 * f64::EPSILON * (1.0 + a.abs() + b.abs() + lg.abs());
    *id = if hu == 0.0 || hu.is_infinite() {
        9
    } else if rel < 1.0 {
        (-rel.max(rounding).log10()) as i32
    } else {
        0
    };
    hu
}

/// Whether `a - b + 1` rounds to an integer `n <= 0` that it isn't, for `b < 1` and `a` not an
/// integer `<= 0`, and the rounding error `d = a - b + 1 - n` (that of `a - b`)
///
/// `U` is then not the polynomial of `n` (DLMF 13.2.8), but differs from it by about
/// `|d (-n)! Gamma(1 - b) M(a, b, x)|` (DLMF 13.2.42), which can be far larger. This is only
/// handled for `b < 1`. For an integer `a <= 0`, `U` is the polynomial of `a` (DLMF 13.2.7).
pub(crate) fn aa_rounding(a: f64, b: f64) -> (bool, f64) {
    let (s, d) = two_sum(a, -b);
    // (the rounding is exact if d is an integer: 0 below 2^53, where s + 1 is exact too)
    let rounded = b < 1.0 && !is_nonpos_int(a) && is_nonpos_int(s + 1.0) && d.fract() != 0.0;
    (rounded, d)
}

/// The polynomial `U(a, b, x)` for an integer `a = -m <= 0` and `x < 0` (DLMF 13.2.7), or NaN if
/// its error bound exceeds `10^-ID_ACCEPT`
///
/// As in `chgul`, `U = x^m (t_0 + ... + t_m)` with `t_0 = 1` and
/// `t_j = t_(j-1) (a + j - 1) (a + j - b) / (j |x|)`, which are 0 from `j = b + m` on for an
/// integer `b` in `[1 - m, 0]`. The terms are kept as `t 2^e` with `t` in `[1/2, 1)`, and the sums
/// relative to `2^e` of the largest term so far, so that nothing over- or underflows before `x^m`.
pub(super) fn hypu_neg_x(x: f64, a: f64, b: f64) -> f64 {
    let m = -a;
    if m == 0.0 {
        return 1.0;
    }
    if !b.is_finite() {
        return f64::NAN;
    }
    let sign = (-1.0_f64).powf(m);
    // |x|^m dominates
    if x == f64::NEG_INFINITY {
        return x.powf(m);
    }
    // the terms after t_0 (a + j is exact up to m = 1/MACHEP = 2^53)
    let n = if b.fract() == 0.0 && m <= 1.0 / MACHEP && (1.0 - m..=0.0).contains(&b) {
        m + b - 1.0
    } else {
        m
    };
    if n > f64::from(MAX_TERMS) {
        // For b > 0, the terms are positive and |U| >= |t_m x^m| = (b)_m >= b (m - 1)!, which
        // overflows.
        return if b > 0.0 {
            sign * f64::INFINITY
        } else {
            f64::NAN
        };
    }
    let (y_m, y_e) = frexp_f64(-x);
    // the term `t 2^e`, and the sum and the sum of |terms|, over `2^e_sum`
    let (mut t, mut e) = (0.5, 1);
    let (mut sum, mut abs_sum, mut e_sum) = (t, t, e);
    for j in 1..=n as i32 {
        let j = f64::from(j);
        let (q_m, q_e) = frexp_f64((a + j) - b);
        let (t_m, t_e) = frexp_f64(t * ((a + (j - 1.0)) / j) * (q_m / y_m));
        (t, e) = (t_m, e + t_e + q_e - y_e);
        if e > e_sum {
            (sum, abs_sum) = (ldexp_f64(sum, e_sum - e), ldexp_f64(abs_sum, e_sum - e));
            e_sum = e;
        }
        let term = ldexp_f64(t, e - e_sum);
        sum += term;
        abs_sum += term.abs();
    }
    // t_j has at most 5 j roundings (3 in its factors, 2 in the products), and the sum n more. The
    // 2 extra cover the underflows (at most 2^-1074 each, while abs_sum >= 1/2) and ln |x|^m.
    let err = (6.0 * n + 2.0) * MACHEP * abs_sum / sum.abs();
    let Some(u) = Scaled::new(sign * sum, e_sum, err) else {
        return f64::NAN;
    };
    let u = u.with_l(ln_dd(-x) * m);
    let (value, err) = u.to_f64();
    // an infinity or zero only if both bounds of |U| (by 2 err, as it is rounded) are one too
    let class = |v: f64| (v.is_infinite(), v == 0.0);
    let bound = |k: f64| u.mul_exp(Dd::new(k * err)).to_f64().0;
    if err <= 10_f64.powi(-ID_ACCEPT)
        && class(bound(-2.0)) == class(value)
        && class(bound(2.0)) == class(value)
    {
        value
    } else {
        f64::NAN
    }
}

fn chgul_exact_polynomial(x: f64, a: f64, b: f64, old_is_normal: bool) -> Option<f64> {
    // Each term uses at most five roundings per iteration. Bound the
    // error with room for the sum and final scaling (1000 ε < 1e-12).
    const ROUNDING_LIMIT: f64 = 1000.0;
    let error_factor = -8.0 * a;
    if !(0.0 < error_factor && error_factor <= ROUNDING_LIMIT) {
        return None;
    }
    let certify = |value: f64, condition| {
        // Keep the retry away from the normal-range endpoints.
        (error_factor * condition <= ROUNDING_LIMIT
            && (2.0 * f64::MIN_POSITIVE..=0.5 * f64::MAX).contains(&value.abs()))
        .then_some(value)
    };
    let degree = -a as i32;
    let numerator = |k: f64| -(a + (k - 1.0)) * ((a + k) - b);
    // Unlike in xsf, evaluate the polynomial by Horner's method for small x.
    // At x = 1/64, the inverse-power terms are bounded by (128n)^n.
    // Below it, for 16 <= -round(b) < n, the absolute nonconstant
    // terms sum to less than 1/5 of the constant term.
    if x < 1.0 / 64.0 && degree <= 75 && (a + 1.0..=-16.0).contains(&b.round()) {
        let (_, value) = (1..=degree).fold((1.0, 1.0_f64), |(coef, value), k| {
            let k = f64::from(k);
            let coef = coef * (numerator(k) / k);
            (coef, value.mul_add(x, coef))
        });
        return certify(value, 1.5);
    }
    if !old_is_normal {
        return None;
    }
    let scale = x.powi(degree);
    let scale = scale.is_normal().then_some(scale)?;
    let (_, sum, absolute_sum) =
        (1..=degree).try_fold((1.0, 1.0, 1.0), |(term, sum, absolute_sum), k| {
            let k = f64::from(k);
            let numerator = numerator(k);
            let denominator = k * x;
            let ratio = numerator / denominator;
            let term = term * ratio;
            (numerator.is_normal()
                && denominator.is_normal()
                && ratio.is_normal()
                && term.is_normal())
            .then(|| (term, sum + term, absolute_sum + term.abs()))
        })?;
    certify(sum * scale, absolute_sum / sum.abs())
}

/// The terms of DLMF 13.7.3 that `chgul` sums, usually enough for `x` up to about 1e6: where `x` is
/// about `b`, they are proportional to `k^(a - 1) exp(-k^2 / (2 x))`. It only goes on (to
/// `MAX_TERMS`) if they are small.
const CHGUL_TERMS: u32 = 10_000;

/// Bound on `|t_k + t_(k+1) + ...| / |t_k|` for the terms of DLMF 13.7.3, with `c = a - b + 1` and
/// `q = |t_(k+1) / t_k|`
fn chgul_rest(a: f64, c: f64, x: f64, k: f64, q: f64) -> f64 {
    let w = -(a + k).min(c + k);
    if w <= 0.0 {
        // The sum is between 0 and t_k, like that of the binomial series of (1 + t / x)^-c in DLMF
        // 13.4.4.
        return 1.0;
    }
    // Until a + k and c + k are both positive, the next ratios are at most q, or where one is
    // positive, (sqrt(1 - a) - sqrt(1 - c))^2 / x, reached at k + 1 = sqrt((1 - a) (1 - c)).
    let (p, s) = (1.0 - a, 1.0 - c);
    let q_max = if (k + 1.0).powi(2) < p * s {
        q.max((p.sqrt() - s.sqrt()).powi(2) / x)
    } else {
        q
    };
    let geometric = 1.0 / (1.0 - q_max).max(0.0);
    // If q <= w / x, the ratio after j more terms is at most (w - j) / x <= exp((w - j) / x - 1).
    let growth = match w - x + 1.0 {
        _ if q > w / x => f64::INFINITY,
        d if d > 0.0 => (d * d / (2.0 * x)).exp(),
        _ => 1.0,
    };
    geometric.min(growth * (1.0 + (2.0 * PI * x).sqrt()))
}

fn chgul(x: f64, a: f64, b: f64, d: f64, id: &mut i32) -> f64 {
    // =======================================================
    // Purpose: Compute the confluent hypergeometric function
    //          U(a,b,x) for large argument x
    // Input  : a  --- Parameter
    //          b  --- Parameter
    //          x  --- Argument
    // Output:  HU --- U(a,b,x)
    //          ID --- Estimated number of significant digits
    // =======================================================

    let mut hu;
    let mut r;

    *id = -100;
    let aa = a - b + 1.0;
    // Unlike in xsf (scipy/xsf#380), a (or aa) = -2^31 is excluded
    let is_nonpos_i32 = |z: f64| z == z.trunc() && f64::from(i32::MIN) < z && z <= 0.0;
    let il1 = is_nonpos_i32(a);
    // Unlike in xsf, not for d != 0, where aa is only rounded to such an integer (see
    // `aa_rounding`)
    let il2 = is_nonpos_i32(aa) && d == 0.0;
    let mut nm = 0;
    if il1 {
        nm = -a as i32;
    }
    if il2 {
        nm = -aa as i32;
    }
    // m 2^e x^p, for finite m and x in log space if x^p, or its product with m, over- or underflows
    let pow_scaled = |m: f64, e: i32, p: f64| {
        let xp = x.powf(p);
        if xp.is_normal() && (m * xp).is_normal() || !(m.is_finite() && x.is_finite()) {
            ldexp_f64(m * xp, e)
        } else {
            let l = ln_dd(x) * p;
            Scaled::new(m, e, 0.0).map_or(0.0, |y| y.with_l(l).to_f64().0)
        }
    };
    // IL1: DLMF 13.2.7 with k=-s-a
    // IL2: DLMF 13.2.8
    if il1 || il2 {
        // Unlike in xsf, scale the seed of the terminating sum for a tiny a
        // to keep the first term from rounding to zero or losing digits.
        let (seed, mut e_sum) = if il2
            && b > 1.0
            // A term before later growth has magnitude at least |a|/k, where k < b.
            && a.abs() < b * f64::MIN_POSITIVE
            && b.fract() == 0.0
            // This discards corrections below 2*b*|a|*exp(600), too small to affect 1.
            && b * ((b - x).max(0.0) / x).powi(2) > 1200.0
        {
            (SCALE, -LOG2_SCALE)
        } else {
            (1.0, 0)
        };
        hu = seed;
        r = seed;
        let mut rmax = seed;
        // (a + k - 1) (a - b + k) < 0 for k between 1 - a and b - a, so the terms keep their sign
        // there, and a sum that is +-inf at k >= k_inf stays +-inf
        let (lo, hi) = ((1.0 - a).min(b - a), (1.0 - a).max(b - a));
        let k_inf = if f64::from(nm) < hi {
            lo.floor()
        } else {
            f64::INFINITY
        };
        // whether the sum stopped early, as a lower bound of |sum|
        let mut partial = false;
        for k in 1..=nm {
            let k = f64::from(k);
            let prev = r;
            r = -r * (a + (k - 1.0)) * (a - b + k) / (k * x);
            hu += r;
            rmax = rmax.max(r.abs());
            // Unlike in xsf, restore early for small x, where the second term doubles.
            // Otherwise the ratios are bounded, and an initial decline can reverse.
            if rmax > SCALE
                || e_sum < 0 && 4.0 * x <= b - 2.0 && r.abs() >= SCALE * f64::MIN_POSITIVE
            {
                (r, hu, rmax) = (r / SCALE, hu / SCALE, rmax / SCALE);
                e_sum = e_sum.saturating_add(LOG2_SCALE);
            }
            // Unlike in xsf (scipy/xsf#380), the loop stops once
            // - the sum is NaN, or +-inf for good (k >= k_inf)
            // - the terms decrease below `MIN_POSITIVE`
            // - the sum overflows (unscaled) and has more than `MAX_TERMS` terms: it is then
            //   `partial` if it has the sign of the terms that are left (k >= k_inf), and else NaN
            if e_sum > LOG2_SCALE && k > f64::from(MAX_TERMS) && k < f64::from(nm) {
                partial = k >= k_inf && hu * r > 0.0;
                hu = if partial { hu } else { f64::NAN };
            }
            if hu.is_nan()
                || partial
                || hu.is_infinite() && k >= k_inf
                || r.abs() < f64::MIN_POSITIVE && r.abs() <= prev.abs()
            {
                break;
            }
        }
        *id = 10;
        // Unlike in xsf (scipy/xsf#380), if the sum cancels or overflows, U(-n, c, x) with
        // c + x >= 0 is computed by the recurrence in a (DLMF 13.3.7, found to be stable then), and
        // otherwise the id reflects the cancellation, so that other methods are tried
        let cancels = rmax > 1e6 * hu.abs();
        // (unscaled, i.e. if its largest term does)
        let overflows = e_sum > LOG2_SCALE || !hu.is_finite();
        // U(a, b, x) = x^(1-b) U(a-b+1, 2-b, x) (DLMF 13.2.40)
        let kummer = !il1 || (il2 && b < 1.0);
        let (n, c) = if kummer { (aa, 2.0 - b) } else { (a, b) };
        // U(n, c, x) = u 2^e, where u is scaled down (exactly) before it overflows, so that an
        // infinite U has its sign
        let (mut u, mut e) = (f64::NAN, 0_i32);
        if (cancels || overflows) && c + x >= 0.0 {
            // from U(0, c, x) = 1 (U(1, c, x) has coefficient 0)
            let mut u1 = 0.0;
            u = 1.0;
            for k in 0..-n as i32 {
                // U(k - 1, c, x) = (2k - c + x) U(k, c, x) - k (k - c + 1) U(k + 1, c, x)
                let k = -f64::from(k);
                (u, u1) = ((2.0 * k - c + x) * u - k * (k - c + 1.0) * u1, u);
                if u.abs() > SCALE {
                    (u, u1, e) = (u / SCALE, u1 / SCALE, e.saturating_add(LOG2_SCALE));
                }
            }
        }
        if u.is_finite() {
            hu = pow_scaled(u, e, if kummer { 1.0 - b } else { 0.0 });
            // the recurrence is stable here, so this has (nearly) all digits
            *id = 15;
        } else {
            let sum = hu;
            hu = pow_scaled(sum, e_sum, -a);
            // a partial sum only shows that U overflows
            if partial && hu.is_finite() {
                hu = f64::NAN;
            } else if sum.is_finite() {
                *id = (15.0 - (rmax / sum.abs()).log10()) as i32;
            }
        }
    } else {
        // DLMF 13.7.3, i.e. 1 + s
        hu = f64::NAN;
        r = 1.0;
        // (each step for r has up to 8 roundings, so that s has an error of 4 epsilon rounding)
        let (mut s, mut rounding) = (0.0, 0.0);
        for n in 1..=MAX_TERMS as u32 {
            let k = f64::from(n);
            // Unlike in xsf, with aa + d (as in `chgus`), as a - b + k can round to 0, which would
            // end the series as if it terminated, and with a + 0 instead of a + 1 - 1
            r = -r * (a + (k - 1.0)) * (a - b + k + d) / (k * x);
            rounding += k * r.abs();
            let q = -(a + k) * (aa + k) / ((k + 1.0) * x);
            // (for a <= 1 or aa <= 1, the ratios only increase; after 5 terms as in xsf)
            let smallest = a + k > 0.0 && q <= -1.0 && (k > 5.0 || a.min(aa) <= 1.0);
            let dd_error = rounding * CCHG_DD_ROUNDOFF;
            // (or fewer than `ID_MIN` digits are left, or NaN)
            let last = smallest || n >= CHGUL_TERMS || !(dd_error < 1e-12);
            let tol = (1e-15 * (1.0 + s).abs().min(1.0)).max(dd_error);
            // Unlike in xsf, the series only ends at a term with a bound on the rest
            let max_rest = chgul_rest(a, aa, x, k, q.abs());
            let bound = r.abs() * max_rest;
            if bound < tol || last && bound < 1e-10 {
                // Unlike in xsf, the rest is estimated by a geometric series, and the sum is in
                // double-double unless the rounding of s is negligible
                let rest = if q < 1.0 {
                    (1.0 / (1.0 - q)).min(max_rest)
                } else {
                    1.0
                };
                hu = 1.0 + (s + r * rest);
                if 4.0 * f64::EPSILON * rounding > 1e-15 * hu.abs() {
                    hu = chgm_asymptotic_sum(Dd::new(a), Dd::new(b) - a, -x, n + 1, rest).hi;
                }
                // Unlike in xsf (scipy/xsf#380), the error estimate is relative to min(|sum|, 1),
                // and includes the rounding, so a last term of 0 needs no special case (unlike the
                // one of scipy/xsf#430); below 10 digits, it is too rough
                //
                // NOTE: the `int` conversion is UB in C++ if the estimate is not finite; here it
                // saturates (0 for NaN).
                let err = bound.max(dd_error) / hu.abs().min(1.0);
                if err < 1e-10 {
                    *id = -err.max(1e-15).log10() as i32;
                }
                break;
            }
            if last && (n < CHGUL_TERMS || !(k * r.abs() < 1.0)) {
                break;
            }
            s += r;
        }
        // Unlike in xsf, infinite if x^-a <= U is (by DLMF 13.4.4 for x^(1 - b) U(aa, 2 - b, x))
        if hu.is_nan() && a < 0.0 && aa > 0.0 && x.powf(-a) == f64::INFINITY {
            (hu, *id) = (1.0, 15);
        }
        hu = pow_scaled(hu, 0, -a);
    }
    hu
}

/// `pi - PI`, the error of the `f64` pi
const PI_LO: f64 = 2.0 * Dd::FRAC_PI_2.lo;

fn chgus(x: f64, a: f64, b: f64, d: f64, ln_prefactors: bool, id: &mut i32) -> f64 {
    // ======================================================
    // Purpose: Compute confluent hypergeometric function
    //          U(a,b,x) for small argument x
    // Input  : a  --- Parameter
    //          b  --- Parameter ( b <> 0,-1,-2,...)
    //          x  --- Argument
    // Output:  HU --- U(a,b,x)
    //          ID --- Estimated number of significant digits
    // Routine called: GAMMA2 for computing gamma function
    // ======================================================

    // DLMF 13.2.42 with prefactors rewritten according to
    // DLMF 5.5.3, M(a, b, x) with DLMF 13.2.2

    if (b - 1.0).abs() < NEAR_1_DD {
        // Unlike in xsf, in divided-difference form near b = 1, where the two series cancel
        if let Some(hu) = chgus_near_1(x, a, b - 1.0, id) {
            return hu;
        } else if b == 1.0 {
            // DLMF 13.2.42 has no limit form here
            *id = 0;
            return f64::NAN;
        }
    }
    *id = 100;
    let ga = gamma2(a);
    // Unlike in xsf, for d != 0 (where a - b + 1 = aa + d is rounded to an integer aa, see
    // `aa_rounding`), with 1 / Γ(aa + d) = (-1)^aa (-aa)! d to first order in d (DLMF 5.5.3), and
    // with aa + d in the terms of r2; else with the rounding error of a - b in aa, as a - b + 1 can
    // cancel
    let (ab, ab_lo) = two_sum(a, -b);
    let rounded = d != 0.0;
    let aa = if rounded { ab + 1.0 } else { ab + 1.0 + ab_lo };
    let gab = if rounded {
        neg_if_odd(aa, 1.0 / (gamma(1.0 - aa) * d))
    } else {
        gamma2(aa)
    };
    // Unlike in xsf, with sinpi, as sin(π b) loses about ε / |b - n| near an integer n, and
    // reflected (DLMF 5.5.3) where gamma2(b) (b < -1) or gamma2(2 - b) (b > 3) loses as much
    let hu0 = PI / cephes_sinpi(b);
    let mut r1 = if b < -1.0 {
        gamma2(1.0 - b) / gab
    } else {
        hu0 / (gab * gamma2(b))
    };
    // r2 without x^(1-b), which it is multiplied by last (as Γ(b - 1) x^(1-b) can overflow)
    let c = if b > 3.0 {
        -gamma2(b - 1.0) / ga
    } else {
        hu0 / (ga * gamma2(2.0 - b))
    };
    let xp = x.powf(1.0 - b);
    let mut r2 = c * xp;
    // Unlike in xsf (scipy/xsf#380), 1/Γ is 0 at the poles (where gamma2 returns 1e300)
    if ga == SPECFUN_INF {
        r2 = 0.0;
    }
    if gab == SPECFUN_INF {
        r1 = 0.0;
    }
    // Unlike in xsf, no digits if r1 or r2 is 0 but not at a pole (or as x^(1-b) underflows, see
    // below), e.g. for U(115.7, -62.2, 4.86) = 5.3e-243, where r1 = Γ(63.2) / inf and
    // hu = 1.5e-226
    let mut lost = r1 == 0.0 && gab != SPECFUN_INF || c == 0.0 && ga != SPECFUN_INF && xp != 0.0;
    // Unlike in xsf (scipy/xsf#380), if r2 overflows, or x^(1-b) or r2 underflows for b > 1, the
    // terms are scaled by 1/|r2| = exp(-lr2) (and hu back), unless r1 then overflows. Its terms
    // grow by up to about e^x, so a tiny r2 isn't negligible, e.g. for U(0.94, 165.43, 139.13) =
    // 1.83, nor is the rounding error of a subnormal x^(1-b), e.g. 1e-9 for U(100.5, 103.5, 1200).
    // For b < 1, x^(1-b) only underflows for tiny x, where they don't grow. lr2 is a
    // double-double, as an ulp of |lr2| > 700 is 1e-13 of exp(lr2).
    let mut lr2 = None;
    // m exp(l), and 0 for m = 0 (e.g. r1 at a pole, where r1 exp(-lr2) can be 0 inf)
    let mul_exp_dd = |m: f64, l| Scaled::new(m, 0, 0.0).map_or(0.0, |y| y.with_l(l).to_f64().0);
    let tiny = b > 1.0 && !(xp.is_normal() && r2.is_normal()) && c != 0.0 && ga != SPECFUN_INF;
    if (r2.is_infinite() || tiny) && c.is_finite() {
        let l = ln_dd(c.abs()) + ln_dd(x) * (1.0 - b);
        let r1s = mul_exp_dd(r1, -l);
        if r1s.is_finite() {
            (r1, r2, lr2) = (r1s, c.signum(), Some(l));
        }
    }
    // Unlike in xsf, `chgu` can retry with both prefactors by `chgus_ln_prefactors`, e.g. where
    // gamma2 loses digits near a pole of Γ(a) or Γ(1 + a - b) (3.6e-4 of Γ(a) for
    // U(-127 - 1.7e-11, 33.5, 0.076) = 1.2e274), or r2 or its next term overflows (for
    // U(-113 + 2.2e-7, 54.6, 0.074) = -2.7e307)
    let mut ln_err = None;
    if ln_prefactors {
        let Some((r1s, r2s, l, err)) = chgus_ln_prefactors(x, a, b) else {
            *id = 0;
            return f64::NAN;
        };
        (r1, r2, lr2, lost, ln_err) = (r1s, r2s, Some(l), false, Some(err));
    }
    let (mut s1, mut s2) = (r1, r2);
    let mut hu = r1 - r2;
    let mut hmax: f64 = 0.0;
    let mut hmin: f64 = SPECFUN_INF;
    // Unlike in xsf, the id also has the rounding errors of the terms, about j eps for term j
    let mut terms = r1.abs() + r2.abs();
    // Unlike in xsf (scipy/xsf#380), the series only converge once the terms of both can't grow
    // again (see `term_ratio`), e.g. the r2 terms of U(123.77, 128.58, 42.47) after j = b - 1, and
    // the id of unconverged series is capped by the remaining terms. These are kept from
    // underflowing before that (see `rescale_term`), e.g. the r2 terms of U(164.9, 168.90001, 55)
    // from j = 64.
    let mut converged = false;
    // the terms r1 and r2 as scaled k1 and k2 times
    let (mut t1, mut t2, mut k1, mut k2) = (r1, r2, 0, 0);
    let r2_next = |r2: f64, j: f64| r2 * (aa + (j - 1.0) + d) / (j * (1.0 - b + j)) * x;
    for j in 1..151 {
        let n = f64::from(j);
        (t1, r1, _) = rescale_term(kummer_term(t1, a, b, j) * x, f64::abs, &mut k1);
        (t2, r2, _) = rescale_term(r2_next(t2, n), f64::abs, &mut k2);
        hu += r1 - r2;
        s1 += r1;
        s2 += r2;
        terms += n * (r1.abs() + r2.abs());
        let hua = hu.abs();
        if hua > hmax {
            hmax = hua;
        }
        if hua < hmin {
            hmin = hua;
        }
        // Unlike in xsf, the terms must be small, not their difference (which is also small if they
        // cancel, e.g. at j = 2 for U(10, 1e-17, 0.5))
        if r1.abs() + r2.abs() < hu.abs() * 1e-15
            && term_ratio(a, b, x, n).is_some()
            && term_ratio(a - b + 1.0, 2.0 - b, x, n).is_some()
        {
            converged = true;
            break;
        }
    }
    let d1 = hmax.log10();
    let mut d2 = 0.0;
    if hmin != 0.0 {
        d2 = hmin.log10();
    }
    // NOTE: `15 - (...)` is evaluated in double and then truncated to int. It is -inf (UB in C++,
    // GCC/x86: INT_MIN, same as the saturated i32::MIN here) if `hmax` is 0 or inf.
    *id = (15.0 - (if d1 - d2 < 0.0 { d2 - d1 } else { d1 - d2 })) as i32;
    if !converged {
        // the last term, and the sum of the next 150 (which can be about √x times their
        // largest, e.g. for r2 terms that peak at j ~ x)
        let mut rest = (r1 - r2).abs();
        for j in 151..=300 {
            (t1, r1, _) = rescale_term(kummer_term(t1, a, b, j) * x, f64::abs, &mut k1);
            (t2, r2, _) = rescale_term(r2_next(t2, f64::from(j)), f64::abs, &mut k2);
            rest += (r1 - r2).abs();
        }
        *id = (*id).min((-(rest / hu.abs()).log10()) as i32);
    }
    // Unlike in xsf (scipy/xsf#380), the id includes the errors of the sums s1 and s2, incl. those
    // of gamma2 and hu0 near their poles (z < 0), amplified if s1 and s2 cancel. For z < -1, gamma2
    // reflects with sin(PI z), which loses the rounding of PI z (up to π/2 ε |z|) and the error
    // of PI (|z| PI_LO), over |sin(π z)|.
    let k = |z: f64| {
        if z < 0.0 && z.fract() != 0.0 {
            let rounding = if z < -1.0 {
                FRAC_PI_2 * f64::EPSILON + PI_LO
            } else {
                f64::EPSILON
            };
            rounding * (z / cephes_sinpi(z)).abs()
        } else {
            0.0
        }
    };
    // Unlike in xsf, e1 and e2 also have the rounding errors d of the arguments z of gamma2, times
    // |digamma(z)|, which is about 1 / |z - n| near a pole n (e.g. for 1 + a - b) and ln(z) for
    // large z (e.g. for 1 - b = 128.1, with d = 1.4e-14), and that of 1 - b times ln(x) for x^(1-b)
    let psi_err = |z: f64, d: f64| {
        if d == 0.0 {
            0.0
        } else {
            (digamma_plain(z) * d).abs()
        }
    };
    let (s, d_s) = two_sum(1.0, a);
    let (aab, d_aab) = two_sum(s, -b);
    let (bm, d_bm) = two_sum(1.0, -b);
    let e_r1 = if b < -1.0 { psi_err(bm, d_bm) } else { 0.0 };
    let e_c = if b > 3.0 {
        psi_err(-bm, d_bm)
    } else {
        let (b2, d_b2) = two_sum(2.0, -b);
        psi_err(b2, d_b2)
    };
    // (that first order of 1 / Γ(aa + d) has a relative error of about d ψ(1 - aa))
    let (z_gab, z_psi, d_psi) = if rounded {
        (aa, 1.0 - aa, d)
    } else {
        (1.0 + a - b, aab, d_s + d_aab)
    };
    let e1 = 1e-15 + k(z_gab) + psi_err(z_psi, d_psi) + e_r1;
    let e2 = 1e-15 + k(a) + k(b) + k(2.0 - b) + e_c + (d_bm * x.ln()).abs();
    let (e1, e2) = ln_err.map_or((e1, e2), |(e1, e2)| (1e-15 + e1, 1e-15 + e2));
    let err = e1 * s1.abs() + e2 * s2.abs() + f64::EPSILON * terms;
    // (none for the retry if the series haven't converged, as their terms can grow again past the
    // ones that bound the rest, e.g. near j = b - 1 for U(-12 + 4e-15, 814 + 4e-7, 503) = 4.7e33)
    *id = if lost || ln_err.is_some() && !converged {
        0
    } else {
        (*id).min((-(err / hu.abs()).log10()) as i32)
    };
    lr2.map_or(hu, |l| mul_exp_dd(hu, l))
}

/// The prefactors `Gamma(1 - b) / Gamma(1 + a - b)` and `-Gamma(b - 1) / Gamma(a) x^(1-b)` of
/// `chgus`, as `exp(l)` times `r1` and `r2`, with `l` the larger of their logarithms, and the error
/// bounds of these logarithms; `None` at a pole, or if the smaller isn't normal (as the terms of
/// either series can grow by about e^x)
///
/// (by `ln_gamma` of the exact arguments, so reflected with sinpi near the poles)
fn chgus_ln_prefactors(x: f64, a: f64, b: f64) -> Option<(f64, f64, Dd, (f64, f64))> {
    let ln_ratio = |num, den| {
        let ((n, n_sign, n_err), (d, d_sign, d_err)) = (ln_gamma(num)?, ln_gamma(den)?);
        Some((n - d, n_sign * d_sign, n_err + d_err))
    };
    let bm = 1.0 - Dd::new(b);
    let (l1, sign1, err1) = ln_ratio(bm, bm + a)?;
    let (l2, sign2, err2) = ln_ratio(-bm, Dd::new(a))?;
    let l2 = l2 + ln_dd(x) * bm;
    let l = if l1.hi > l2.hi { l1 } else { l2 };
    let (r1, r2) = (sign1 * (l1 - l).exp().hi, -sign2 * (l2 - l).exp().hi);
    (r1.is_normal() && r2.is_normal()).then_some((r1, r2, l, (err1, err2)))
}

/// `chgus` uses `chgus_near_1` for `|b - 1|` below this, the largest its `gamma_quot(.., 2e)` allows
const NEAR_1_DD: f64 = 2e-2;

/// `chgu` returns a `chgus_near_1` with fewer digits than this only after its other methods, for
/// `a >= 1` or `x >= 1` (empirical; e.g. it has 12 at `U(16.5, 0.994, 0.1)`, and an error of
/// 5.6e-14, vs 9.2e-16 in `chguit`)
const NEAR_1_ID_DEFER: i32 = 14;

/// The relative error that `chgus_near_1` assumes for each of its terms
const NEAR_1_ROUND: f64 = 8.0 * f64::EPSILON;

/// `U(a, 1 + e, x)` by DLMF 13.2.42 (DLMF 13.2.9 for `e = 0`), as in `chgus`, but with the `k`th
/// terms of its two series, both of order `1 / e`, combined into `e pi / sin(pi e) d_k` without
/// cancellation; `None` if `1 / Gamma(a)` under- or overflows (unless at a pole), at a pole of
/// `Gamma(a - e)`, or if the sum isn't finite
fn chgus_near_1(x: f64, a: f64, e: f64, id: &mut i32) -> Option<f64> {
    if a.abs() > MAXGAM {
        return None;
    }
    let (ra, rp, pole) = (rgamma(a), rgamma(1.0 + e), is_nonpos_int(a));
    if !ra.is_normal() && !pole {
        return None;
    }
    // Γ(1 + e) / Γ(1 - e) = 1 + 2e q_1, and s = (1 / Γ(a) - 1 / Γ(a - e)) / e
    // from Γ(a) / Γ(a - e) = 1 + e q_2, or at a pole a = -n by DLMF 5.5.3 as
    // (-1)^n Γ(1 - a + e) sin(π e) / (π e)
    let (dd_1, dd_e) = (Dd::ONE, Dd::new(e));
    let q_1 = gamma_quot(dd_1 - e, dd_e * 2.0)?.0;
    let rm = rp * (1.0 + 2.0 * e * q_1);
    let s = if pole {
        let q = gamma_quot(dd_1 - a, dd_e)?.0;
        neg_if_odd(a, gamma(1.0 - a) * (1.0 + e * q) * sinc(e))
    } else {
        -ra * gamma_quot(Dd::new(a) - e, dd_e)?.0
    };
    let lx = x.ln();
    // d_k = (p_k - q_k) / e, with p_k = x^(k-e) (a - e)_k / (k! Γ(a) Γ(1 - e + k)) and
    // q_k = x^k (a)_k / (k! Gamma(a - e) Gamma(1 + e + k)), so d_0 is the sum of
    // (x^-e - 1) / (e Γ(a) Γ(1 - e)), (1 / Γ(1 - e) - 1 / Γ(1 + e)) / (e Γ(a))
    // and s / Γ(1 + e)
    let parts = [-lx * exprel(-e * lx) * ra * rm, 2.0 * q_1 * rp * ra, s * rp];
    let mut d = parts[0] + parts[1] + parts[2];
    let mut p = (-e * lx).exp() * ra * rm;
    // `m` bounds the error of d_k, with each rounding error (`NEAR_1_ROUND`) taken as positive
    let mut m = NEAR_1_ROUND * parts.iter().map(|t| t.abs()).sum::<f64>();
    let (mut sum, mut err) = (d, m);
    *id = 0;
    // as many terms as `chgus` sums at most
    for k in 0..300 {
        let k = f64::from(k);
        // p_(k+1) = p_k u x / (k + 1) and q_(k+1) = q_k v x / (k + 1), with
        // u = (a - e + k) / (k + 1 - e), v = (a + k) / (k + 1 + e) and
        // u - v = e (2a + k - 1 - e) / ((k + 1 - e) (k + 1 + e))
        let v = (a + k) / (k + 1.0 + e);
        let w = (2.0 * a + k - 1.0 - e) / ((k + 1.0 - e) * (k + 1.0 + e));
        let t = x / (k + 1.0);
        d = (d * v + p * w) * t;
        m = (m * v.abs() + NEAR_1_ROUND * (p * w).abs()) * t;
        p *= (a - e + k) / (k + 1.0 - e) * t;
        sum += d;
        err += m;
        if k > x && d.abs() + m / NEAR_1_ROUND <= 0.25 * f64::EPSILON * sum.abs() {
            *id = (-(err / sum.abs()).log10()) as i32;
            break;
        }
    }
    sum.is_finite().then_some(sum / sinc(e))
}

#[cfg(test)]
mod tests {
    use super::{
        C64, ComplexDd, Dd, MAXLOG, c64, cchg_fixed, cchg_im_taylor, cchg_series_dd,
        chgm_large_x_asymptotic, chgm_neg_x_asymptotic, chgm_sum_dd, chgu, chguit, chgus,
        hyp1f1_neg_a_dd, hyp1f1_sum, kummer_ratio_dd, laguerre_large_x, pow2,
    };

    #[test]
    fn test_laguerre_large_x_fallback() {
        // A nonfinite remainder factor, a subnormal first correction and too many terms.
        assert_eq!(laguerre_large_x(30.5, Dd::new(4981.0), 10100.0), None);
        assert_eq!(laguerre_large_x(0.5, Dd::ONE, f64::MAX), None);
        assert_eq!(laguerre_large_x(12.5, Dd::new(960.0), 2100.0), None);
    }

    #[test]
    fn test_cchg_fixed_components() {
        // The imaginary part is 250 orders of magnitude below the real one (Arb).
        let m = cchg_fixed(1500.5, -500.5, c64(-1540.0, 1e-250));
        assert_eq!(m, Some(c64(9.049_814_115_226_727e140, 1.625_625_634_419_661_7e-110)));
        // The terms decrease by a factor of about 1 - n / b, which takes too many terms.
        assert_eq!(cchg_fixed(1.0, 1e12, c64(1e12, 0.0)), None);
    }

    #[test]
    fn test_hyp1f1_neg_a_dd() {
        let hg = |a, b| {
            let m = |a, b| chgm_sum_dd(a, b, 500.0, 0.0).map(|(m, _)| m);
            hyp1f1_neg_a_dd(Dd::new(a), b, 500.0, -500.0, m)
        };
        // Next to the pole at b = -1 (Arb).
        let y = hg(-50.5, (-1.0_f64).next_up()).unwrap();
        assert!((y / 4.830_906_836_750_966e-51 - 1.0).abs() < 1e-15);
        // Only for a < -1, and not over too many steps.
        assert_eq!(hg(-0.5, -0.5), None);
        assert_eq!(hg(-2e5, -0.5), None);
    }

    /// Whether the relative error is within the estimated digits
    fn digits_ok(u: f64, expected: f64, id: i32) -> bool {
        (u / expected - 1.0).abs() < 10f64.powi(-id)
    }

    #[test]
    fn test_cchg_im_taylor_guards() {
        // The unscaled Taylor series can overflow.
        assert!(cchg_im_taylor(1.0, 3.0, c64(-MAXLOG.next_up(), 0.0), 1.0, C64::ZERO).is_none());
        // The order estimate can stop before the geometric tail can be bounded.
        assert!(cchg_im_taylor(1.0, 1e18, c64(-42.0, 3.0), 1.0, C64::ZERO).is_none());
        // A NaN component of the reflected result can survive the Taylor comparison.
        assert!(cchg_im_taylor(2.0, 2.5, c64(-42.0, 0.0), f64::INFINITY, C64::INFINITY).is_none());
    }

    #[test]
    fn test_cchg_series_dd_rounding_error() {
        let z = c64(4.8, 24.4);
        let (sum, error) = cchg_series_dd(1.76, 1.91, z, z.norm(), C64::ZERO);
        // Arb at the binary64 inputs gives the rounded pair and its absolute error.
        assert_eq!(sum, c64(46.656_325_171_487_985, -63.180_244_119_473_22));
        assert!(error >= 3.273_943_587_982_61e-15, "{error:e}");
    }

    #[test]
    fn test_hyp1f1_sum_complex_dd_rescaled() {
        // Terms below 2^-900 are scaled up and back.
        let (a, b, z) = (-2.5, 1.5, c64(3.0, 4.0));
        let next_term =
            |t: ComplexDd, n| t.scale(kummer_ratio_dd(a, b, n)).mul_components(z.re, z.im);
        let sum = |scale| {
            let scale = ComplexDd(Dd::new(scale), Dd::ZERO);
            let (s, _) =
                hyp1f1_sum::<_, false>(a, b, z.norm(), next_term, scale, 0.0, None).unwrap();
            s.to_c64()
        };
        let tiny = pow2(-950);
        assert_eq!(sum(tiny), sum(1.0) * tiny);
    }

    #[test]
    fn test_hyp1f1_sum_overflow() {
        // The terms of a negative-b trial overflow.
        let grow = |t: f64, _| t * 1e300;
        assert!(hyp1f1_sum::<_, true>(1.0, -0.5, 1e300, grow, 1.0, 0.0, None).is_none());
        // The sum overflows before the factor `e^-1000` is applied in full.
        let same = |t: f64, _| t;
        assert!(hyp1f1_sum::<_, false>(1.0, 1.0, 1.0, same, f64::MAX, -1000.0, None).is_none());
    }

    #[test]
    fn test_chgm_large_x_asymptotic() {
        // Rounded Arb values, including a terminating expansion near overflow.
        for (a, b, x, expected) in [
            (-0.5, -0.5000000000000001, 128.0, 3.887_708_405_994_597e55),
            (5.5, 14.5, 420.0, 2.494_005_415_645_719_5e167),
            (8.25, 18.5, 490.0, 2.607_859_909_865_259e196),
            (2.0, 2.01, 709.7, 1.556_420_863_055_339e308),
        ] {
            assert_eq!(chgm_large_x_asymptotic(Dd::new(a), Dd::new(b), x), Some(expected));
        }
        assert_eq!(chgm_large_x_asymptotic(Dd::new(5.5), Dd::new(100.0), 420.0), None);
    }

    #[test]
    fn test_hyp1f1_checked_series_bits() {
        let eps = f64::EPSILON;
        let tiny = f64::MIN_POSITIVE;
        for (a, b, x, bits) in [
            // Residual underflow.
            (1.0, 1.25 * tiny, -tiny, 0x3fc9_9999_9999_999a),
            // At n = 1, the scaled numerator is still below the exact-product cutoff.
            (1.0, 4e-162, -1e-162, 0x3fe8_0000_0000_0000),
            // Rounding of the exponential factor.
            (1e-17, -0.5, -51.0, 0x3ff0_0000_0000_0001),
            // Near the convergence cutoff.
            (1.0, 2.0 * eps / 3.0, -2.0 * eps, 0xbfff_ffff_ffff_fffb),
            // Gradual scaling when the unscaled terms are large.
            (1.0, -0.5, -580.0, 0xbf65_4730_641a_772a),
            // Reject the series with substantial cancellation.
            (35.43, 0.4954, -56.74, 0x3d48_85c4_a869_76c9),
        ] {
            assert_eq!(crate::hyp1f1(a, b, x).to_bits(), bits);
        }
        assert!(super::chgm_neg_x_series(-56.74, 35.43, 0.4954).is_none());
    }

    #[test]
    fn test_chgm_neg_x_asymptotic_poles() {
        // `b - a` is -2 (a pole of `Gamma`), and -1 - 8.3e-17 (next to one)
        assert_eq!(chgm_neg_x_asymptotic(-1e5, 2.5, 0.5), None);
        assert!(chgm_neg_x_asymptotic(-1e5, 1.1, 0.1).is_some());
        assert!(chgm_neg_x_asymptotic(-1e5, 1.5, 1.0).is_some());
    }

    #[test]
    fn test_chguit_digits() {
        let mut id = 0;
        // U(2.25, 0, 0.5) (Arb), with 15 digits (9 in xsf)
        let u = chguit(0.5, 2.25, 0.0, false, &mut id);
        assert!(id >= 13 && digits_ok(u, 0.123_369_748_576_127_63, id));
        // x^(b-1) U(a, b, x) (Arb), where the error oscillates over the refinements, so that one
        // change is small by chance (9.548_667_857_677_493e-20 with 9 digits if that is final)
        let (x, a, b) = (6.294_217_108_153_153e-4, 21.564_919_933_139_418, 1.579_409_465_206_605_7);
        let u = chguit(x, a, b, true, &mut id);
        assert!(digits_ok(u, 9.548_667_779_662_119_8e-20, id));
    }

    #[test]
    fn test_chgus_digits() {
        // U(a, b, x) = 6.67e-286 (Arb), where the r2 terms underflow from j = 64 before they grow
        // again after j = b - 1, so that the series can't converge in time
        let mut id = 0;
        chgus(55.0, 164.9, 168.900_01, 0.0, false, &mut id);
        assert!(id <= 0);

        // U(a, b, x) (Arb), where the rounding error 1.4e-14 of 1 - b = 128.1 makes Γ(1 - b)
        // 6.9e-14 off (13.2 digits)
        let (x, a, b) = (1.922_426_784_912_072_6, 16.014_115_853_033_63, -127.117_796_766_930_57);
        let mut id = 0;
        let u = chgus(x, a, b, 0.0, false, &mut id);
        assert!(digits_ok(u, 5.652_129_176_700_298e-35, id));

        // U(a, b, x) (Arb), near b = 1, where 1 / Γ(a) is near the underflow threshold
        let u = chgus(1e-3, 171.3, 1.001, 0.0, false, &mut id);
        assert!(id >= 13 && digits_ok(u, 3.223_069_881_767_204_4e-308, id));
    }

    #[test]
    fn test_chgu_subnormal_digits() {
        // U(170, 1 + 1e-11, 1) (Arb), by `chguit`, is subnormal, with 7.7 digits
        let (mut md, mut isfer, mut digits) = (0, 0, 0);
        let (x, a, b) = (1.0, 170.0, 1.000_000_000_01);
        let u = chgu(x, a, b, 0.0, &mut md, &mut isfer, &mut digits, &mut 0);
        assert_eq!((md, isfer), (4, 0));
        assert!(digits_ok(u, 9.220_520_059_940_690_4e-317, digits));
        // the same for an early return, here of `chgul` (Arb)
        let u = chgu(1500.0, 100.0, 101.0, 0.0, &mut md, &mut isfer, &mut digits, &mut 0);
        assert_eq!(md, 2);
        assert!(digits_ok(u, 2.459_654_426_579_829_3e-318, digits));
    }

    #[test]
    fn test_chgu_recurrence_digits() {
        // U(a, b, x) (Arb) by the recurrence in a, with the digits of the result above `ID_MIN`
        // (as in `xsf_hypu_digits`)
        let check = |(a, b, x): (f64, f64, f64), expected: f64| {
            let (mut md, mut isfer, mut digits, mut digits_rec) = (0, 0, 0, 0);
            let u = chgu(x, a, b, 0.0, &mut md, &mut isfer, &mut digits, &mut digits_rec);
            let id = digits.max(digits_rec);
            digits_ok(u, expected, id).then_some(id)
        };
        let expected = -3.557_016_705_996_316e29;
        assert!(check((-22.41, 14.58, 48.4), expected).is_some_and(|id| id >= 13));
        // and not where it is 1.1e-13 off (Arb)
        let abx = (-66.955_195_369_874_3, 20.368_509_564_101_117, 2.804_235_447_048_866_6);
        assert!(check(abx, -3.583_173_073_665_220_5e107).is_some());
        // or by DLMF 13.3.9, where the recurrence in b rounds (Arb)
        assert!(check((-0.12, 205.35, 182.27), 0.391_020_291_655_937_16).is_some());
        assert!(check((-0.0045, 204.8, 27.5), -4.721_267_467_382_317e97).is_some());
    }
}
