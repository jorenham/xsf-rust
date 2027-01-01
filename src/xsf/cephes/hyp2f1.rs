//! Translated into pure Rust from `xsf/cephes/hyp2f1.h` (scipy/xsf@cd3bbcd).
//!
//! Cephes Math Library Release 2.8:  June, 2000
//! Copyright 1984, 1987, 1992, 2000 by Stephen L. Moshier
//!
//! Unlike in xsf:
//!
//! - The `loss` estimates are returned with the results, instead of written to output references.
//! - `set_error` is a no-op in our build of xsf, so its calls are omitted, `goto hypdon` and
//!   `goto hypdiv` become plain returns, and the never-read assignments to `err` and `q` in
//!   `hyp2f1` are dropped.
//!
//! Our `psi` also reduces a fractional part in `[-0.99, -0.5)`, so the psi function expansion
//! (for `x > 0.9` and integer `c - a - b`) can differ from xsf there.

use core::convert::identity;
use core::mem;
use core::{f64::consts::LN_2, iter};

use num_traits::Float;

use crate::consts::I32_MAX;
use crate::ext::{
    DD_ROUNDING, HYP2F1_RECUR_MAXITER, HYP2F1_RECUR_NEAR_INT, HYP2F1_RECUR_TOL, Scaled, add_exp,
    cancelling_polynomial, chu_vandermonde, exp_rounded, exp_rounded_times, fold_exp,
    hyp2f1_poly_dd, hyp2f1_poly_dd_with_tail, hyp2f1_recip_log, hyp2f1_recur, hyp2f1_recur_impl,
    jacobi_pfaff_dd, jacobi_powers, ln_dd, ln_gamma_stirling, mul_gamma_ratio,
    mul_gamma_ratio_subnormal_den, poly_dd,
};
use crate::utils::{integer_distance, is_nonpos_int, neg_if_odd, neg_one_pow, pow2};
use crate::xsf::cephes::consts::MACHEP;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64, ldexp_f64, two_sum};
use crate::xsf::cephes::{LGAM_STIRLING_MIN, gamma, gammasgn, lgam_ratio, lgam_sgn, psi, rgamma};
use crate::xsf::{hyp2f1_cut_limit, hyp2f1_real_connection};

pub(crate) const HYP2F1_EPS: f64 = 1.0e-13;

pub(crate) const HYP2F1_ETHRESH: f64 = 1.0e-12;
// Require 100 times less estimated loss for a single Pfaff sum or a recurrence cross-check.
const HYP2F1_SERIES_MAX_LOSS: f64 = 0.01 * HYP2F1_ETHRESH;
/// The largest heuristic error estimate with which the 1/x transformation (DLMF 15.8.2) replaces an
/// accurate series of the Pfaff transformations, as that is often more accurate than its own
/// estimate (empirical), and with which the power series replaces the Euler transformation. Twice
/// the estimate has to stay below it for `hyt2f1` to keep a Pfaff series.
const HYP2F1_RECIP_MAX_ERR: f64 = 1.0e-13;
const HYP2F1_SHORT_RECIP_MAX_ERR: f64 = 3.2e-14;
const HYP2F1_SHORT_RETRY_MAX_ERR: f64 = 4.0e-14;
const GAMMA_PEAK_ERR: f64 = 1.1e-15; // Peak relative error on [-33, 33] in gamma.rs.
/// The estimated relative error from which `hyp2f1` and the fixed-arity pFq functions return NaN:
/// if a sum is only rounding error, then its estimate is about 1/2 to 1.
pub(crate) const HYP2F1_LOST: f64 = 0.5;
pub(crate) const HYP2F1_MAXITER: u64 = 10000;
/// The largest distance of `c` to a negative integer for which the Euler transformation retries
/// `hyp2f1_recur` (above 1.1e-7, that of the known failures it fixes)
const HYP2F1_EULER_NEAR_POLE: f64 = 1e-6;
/// About `sqrt(f64::MAX)`, to rescale tiny terms exactly, far from overflow and underflow
const HYP2F1_SCALE: f64 = pow2(512);

/// Whether `t` is a non-positive integer, up to `HYP2F1_EPS` (as in cephes)
fn near_neg_int(t: f64) -> bool {
    t <= 0.0 && integer_distance(t) < HYP2F1_EPS
}

/// Unlike in xsf (scipy/xsf#371), use the power series if it confirms that the recurrence in
/// `a` lost precision despite its small `loss`. Near a non-positive integer it can stop too early.
fn hys2f1_series_checked(
    a: f64,
    b: f64,
    c: f64,
    x: f64,
    (y, loss, err): (f64, f64, f64),
) -> Option<(f64, f64, f64)> {
    if loss < HYP2F1_ETHRESH && err >= HYP2F1_ETHRESH && !(near_neg_int(a) || near_neg_int(b)) {
        check_series(y, hys2f1_series(a, b, c, x), HYP2F1_ETHRESH)
    } else {
        None
    }
}

/// Prefer the direct sum if the discrepancy exceeds twice its estimated error.
fn check_series(y: f64, series: (f64, f64, f64), limit: f64) -> Option<(f64, f64, f64)> {
    let (sum, loss, _) = series;
    (loss < limit && (y - sum).abs() > 2.0 * loss * sum.abs()).then_some(series)
}

/// Check the defining series without changing the choice of Pfaff or connection formula.
fn check_direct(a: f64, b: f64, c: f64, x: f64, y: f64, err: f64) -> Option<(f64, f64, f64)> {
    let upper = if b.abs() > a.abs() { b } else { a };
    // Unlike in xsf, check for amplified seed errors below the usual threshold when the
    // first nonconstant term is at least MACHEP in magnitude and no larger than one.
    if c < 0.0
        && x > 0.0
        && (HYP2F1_SERIES_MAX_LOSS..HYP2F1_ETHRESH).contains(&err)
        && (MACHEP..=1.0).contains(&(a * b * x / c).abs())
        && recurrence_eligible(upper, c, false)
        && !(near_neg_int(a) || near_neg_int(b))
    {
        check_series(y, sum_2f1::<true>(a, b, c, x, true), HYP2F1_SERIES_MAX_LOSS)
    } else {
        None
    }
}

fn hys2f1_checked(a: f64, b: f64, c: f64, x: f64) -> (f64, f64, f64) {
    let original = hys2f1(a, b, c, x);
    hys2f1_series_checked(a, b, c, x, original).unwrap_or(original)
}

/// Whether `y` is less accurate than `alt` with the estimated relative error `err`, by at least
/// `HYP2F1_ETHRESH`: if they differ by more than `2 err`, then the error of `y` exceeds `err`.
fn less_accurate(y: f64, alt: f64, err: f64) -> bool {
    let diff = (y - alt).abs();
    diff > 2.0 * err * alt.abs() && diff > HYP2F1_ETHRESH * alt.abs()
}

/// Whether `t` is `n` up to `HYP2F1_EPS`. Unlike in xsf, relative to `n` if `|n| < 1`, so that a
/// tiny `c`, `c - a` or `c - b` isn't 0.
fn near(t: f64, n: f64) -> bool {
    (t - n).abs() <= HYP2F1_EPS * n.abs().min(1.0)
}

/// `hys2f1` and its error estimate, or if that is large, `hys2f1_series` and its `loss` if
/// smaller (not if `a` or `b` is near a non-positive integer, as in `hys2f1_checked`)
fn hys2f1_min(a: f64, b: f64, c: f64, x: f64) -> (f64, f64) {
    let (y, _, err) = hys2f1(a, b, c, x);
    // Unlike in xsf, skip the duplicate sum when neither upper can trigger the recurrence.
    if err < HYP2F1_ETHRESH
        || !hys2f1_large_upper(a.abs().max(b.abs()), c)
        || near_neg_int(a)
        || near_neg_int(b)
    {
        return (y, err);
    }
    let (series, loss, _) = hys2f1_series(a, b, c, x);
    if loss < err { (series, loss) } else { (y, err) }
}

/// Whether `c` is near, but not at, a negative integer: unlike in xsf, 2F1 has no pole there
pub(crate) fn near_pole(c: f64) -> bool {
    c < 0.0 && c != c.round() && near(c, c.round())
}

/// Whether the potential roundoff in `c` exceeds `HYP2F1_ETHRESH` times its distance to an integer
fn roundoff_near_int(c: f64) -> bool {
    integer_distance(c) * HYP2F1_ETHRESH < c.abs() * f64::EPSILON
}

/// A routing heuristic for the near-pole series: `near_pole`, or a non-integer `c` in
/// [-`HYP2F1_RECUR_MIN`, 0) with `roundoff_near_int`, where `c - a` or `c - b` rounds by more than
/// `HYP2F1_ETHRESH` times its own distance to an integer.
fn near_pole_below_cut(a: f64, b: f64, c: f64) -> bool {
    let rounds = |t: f64| {
        let (d, e) = two_sum(c, -t);
        e.abs() > HYP2F1_ETHRESH * integer_distance(d)
    };
    near_pole(c)
        || (-HYP2F1_RECUR_MIN..0.0).contains(&c)
            && c != c.round()
            && roundoff_near_int(c)
            && (rounds(a) || rounds(b))
}

/// The series of the Pfaff transformations (DLMF 15.8.1) in `x / (x - 1)`, by `hys2f1_min`, with
/// the smaller error estimate, times its power of `1 - x`
fn hys2f1_pfaff(a: f64, b: f64, c: f64, x: f64) -> (f64, f64) {
    let w = x / (x - 1.0);
    let near_pole = near_pole_below_cut(a, b, c);
    let pfaff = |u: f64, v: f64| {
        let d = c - v;
        let e = if near_pole { two_sum(c, -v).1 } else { 0.0 };
        let (y, err) = hys2f1_min(u, d, c, w);
        if e == 0.0 {
            return (y, err);
        }
        // Unlike in xsf, interpolate linearly between the series at the floats around `c - v`,
        // as the pole of `1 / (c)_k` near it amplifies its rounding (e.g. for a tiny `v`).
        let next = if e > 0.0 { d.next_up() } else { d.next_down() };
        let (y_next, err_next) = hys2f1_min(u, next, c, w);
        let t = e / (next - d);
        let yt = (1.0 - t) * y + t * y_next;
        if !yt.is_finite() {
            return (yt, f64::NAN);
        }
        let abs_err = (1.0 - t) * err * y.abs() + t * err_next * y_next.abs();
        (yt, abs_err / yt.abs())
    };
    let (ya, ea) = pfaff(a, b);
    let (yb, eb) = pfaff(b, a);
    // if one of these overflows, its error estimate is NaN, so use the other
    let (y, err, p) = if ea <= eb || eb.is_nan() {
        (ya, ea, a)
    } else {
        (yb, eb, b)
    };
    if !near_pole {
        return ((1.0 - x).powf(-p) * y, err);
    }
    // Unlike in xsf, if `near_pole_below_cut`, take the power factor by `pow_1mx`, as `1 - x` can
    // round, and split it if it isn't normal, as the product can still be (as in `hyp2f1_euler`)
    let f = pow_1mx(x, -p);
    if f.is_normal() {
        (f * y, err)
    } else {
        let h = pow_1mx(x, -p / 2.0);
        (h * y * h, err)
    }
}

/// Defining power series expansion of Gauss hypergeometric function.
/// The `loss` (the second return value) estimates loss of significance. Unlike in xsf, the third
/// is an estimate of the relative error that also includes the error of the recurrence in `a`.
fn hys2f1(a: f64, b: f64, c: f64, x: f64) -> (f64, f64, f64) {
    hys2f1_impl(a, b, c, x, true)
}

// Large upper parameters can cause cancellation in the power series.
fn hys2f1_large_upper(upper: f64, c: f64) -> bool {
    upper.abs() > c.abs() + 1.0
}

/// Whether the ordered upper parameters allow the recurrence in `a`.
fn recurrence_eligible(a: f64, c: f64, prefer_recurrence: bool) -> bool {
    (hys2f1_large_upper(a, c) || prefer_recurrence) && (c - a).abs() > 2.0 && a.abs() > 2.0
}

/// `hys2f1`, where `prefer_series` is whether to prefer the power series to the recurrence in `a`
/// if its first term is below rounding
fn hys2f1_impl(mut a: f64, mut b: f64, c: f64, x: f64, prefer_series: bool) -> (f64, f64, f64) {
    // Put the larger magnitude first, except when b is near a non-positive integer.
    if b.abs() > a.abs() {
        mem::swap(&mut a, &mut b);
    }
    let ib = b.round() as i32;
    let near_nonpositive = (b - f64::from(ib)).abs() < HYP2F1_EPS
        && ib <= 0
        && (b.abs() < a.abs() || (b == -a && a <= HYP2F1_MAXITER as f64));
    if near_nonpositive {
        mem::swap(&mut a, &mut b);
    }
    let prefer_recurrence = near_nonpositive && a.abs() != b.abs();

    if recurrence_eligible(a, c, prefer_recurrence) {
        /* |a| >> |c| implies that large cancellation error is to be expected.
         *
         * We try to reduce it with the recurrence relations
         */
        // Unlike in xsf, first try the power series if its first term is below rounding (e.g. for
        // a tiny x), where the recurrence only accumulates rounding errors
        if prefer_series && (a * b * x / c).abs() < MACHEP {
            let series = hys2f1_series(a, b, c, x);
            if series.1 < HYP2F1_ETHRESH {
                return series;
            }
        }
        return hyp2f1ra(a, b, c, x);
    }
    hys2f1_series(a, b, c, x)
}

/// The power series of `hys2f1`, without the recurrence in `a`
fn hys2f1_series(a: f64, b: f64, c: f64, x: f64) -> (f64, f64, f64) {
    // Unlike in xsf, only if c = 0, since the series is finite for a tiny c != 0
    if c == 0.0 {
        return (f64::INFINITY, 1.0, 1.0);
    }
    // Unlike in xsf, if c < 0 is not an integer (even if near one), don't stop before the terms
    // have passed k = -c and stopped growing, since they can be tiny before and huge after it.
    // If x < 0, continue through the jump only within the iteration limit, and retry the plain
    // series if the loss estimate is too large.
    if c < 0.0 && c.fract() != 0.0 && (x > 0.0 || -c < HYP2F1_MAXITER as f64) {
        let series = sum_2f1::<true>(a, b, c, x, false);
        if x > 0.0 || series.1 <= HYP2F1_ETHRESH {
            return series;
        }
    }
    sum_2f1::<false>(a, b, c, x, false)
}

/// The ratio of term k + 1 to term k.
fn term_ratio(a: f64, b: f64, c: f64, x: f64, k: f64) -> f64 {
    (a + k) * (b + k) * x / ((c + k) * (k + 1.0))
}

/// Whether `magnitude / |sum| > MACHEP`, without dividing: scaling by 2^53 is exact (or overflows
/// past any finite sum), and a quotient above MACHEP cannot round down to it
fn large_term(magnitude: f64, sum: f64) -> bool {
    magnitude * (1.0 / MACHEP) > sum.abs()
}

/// The sum, last term, largest term (without the 1) and index before the first small term or ratio
fn initial_sum(a: f64, b: f64, c: f64, x: f64) -> (f64, f64, f64, f64) {
    let (mut sum, mut term, mut max_term, mut k) = (1.0, 1.0, 0.0, 0.0);
    while k < (2 * HYP2F1_MAXITER) as f64 {
        let ratio = term_ratio(a, b, c, x, k);
        let next = term * ratio;
        let total = sum + next;
        if ratio.abs() < f64::MIN_POSITIVE
            || next.abs() < 1.0 / HYP2F1_SCALE
            || !large_term(next.abs(), total)
        {
            break;
        }
        if next.abs() > max_term {
            max_term = next.abs();
        }
        (sum, term, k) = (total, next, k + 1.0);
    }
    (sum, term, max_term, k)
}

/// Sum the defining series. For a `cross_check`, the loss estimate weighs each term by its index
/// and allows three roundings per term ratio.
fn sum_2f1<const POLE_AHEAD: bool>(
    a: f64,
    b: f64,
    c: f64,
    x: f64,
    cross_check: bool,
) -> (f64, f64, f64) {
    // up to `HYP2F1_MAXITER` terms before and after k = -c
    let maxiter = HYP2F1_MAXITER as i32 * if POLE_AHEAD { 2 } else { 1 };
    // the terms are scaled by `HYP2F1_SCALE^n_scaled` so that they don't underflow, and are only
    // summed (and counted in `loss`) if `n_scaled == 0`, as they are negligible otherwise
    let (mut n_scaled, mut skipped) = (0, 0);
    // Unlike in xsf, near a pole or for a direct cross-check, weigh each term by its index in
    // `loss` instead of counting the largest one once, as its rounding accumulates over the term
    // ratios, and a term after the pole can be the largest (times MACHEP to avoid overflow).
    // Otherwise, for x < 0, it adds the weighted terms past where the plain series stops to the
    // largest one.
    let weigh = cross_check || near_pole(c);
    let (mut weighted, mut continued) = (0.0, false);
    let underflows = |t: f64| t.abs() < f64::MIN_POSITIVE;

    // Unlike in xsf, defer the pole checks while terms are large and unscaled.
    let (mut sum, mut term, mut max_term, mut k) = if POLE_AHEAD && !weigh {
        initial_sum(a, b, c, x)
    } else {
        (1.0, 1.0, 0.0, 0.0)
    };
    for i in k as i32..=maxiter {
        let m = k + 1.0;
        let ratio = term_ratio(a, b, c, x, k);
        term *= ratio;
        // Unlike in xsf, fail if the term ratio underflows, e.g. for tiny a and b or a subnormal
        // c, but not if only by a tiny x, as the later ratios then are tiny too
        let lost = || {
            (underflows((a + k) * (b + k) / ((c + k) * m)) || underflows(c))
                && a + k != 0.0
                && b + k != 0.0
        };
        if POLE_AHEAD && underflows(ratio) && lost() {
            return (sum, 1.0, 1.0);
        }
        let summand = if POLE_AHEAD && (n_scaled > 0 || term.abs() < 1.0 / HYP2F1_SCALE) {
            if term.abs() < 1.0 / HYP2F1_SCALE && term != 0.0 {
                (term, n_scaled) = (term * HYP2F1_SCALE, n_scaled + 1);
            } else if n_scaled > 0 && term.abs() > 1.0 {
                (term, n_scaled) = (term / HYP2F1_SCALE, n_scaled - 1);
            }
            if n_scaled > 0 {
                skipped += 1;
                0.0
            } else {
                term
            }
        } else {
            term
        };
        sum += summand;
        if weigh || continued {
            weighted += MACHEP * m * summand.abs();
        }
        let magnitude = summand.abs();
        if magnitude > max_term {
            max_term = magnitude;
        }
        let large = large_term(magnitude, sum);
        // Unlike in xsf (scipy/xsf#470), a negligible term doesn't end the sum if a later one
        // isn't, e.g. a tiny first term from a tiny `a`, after which the terms can grow again.
        let grows_back = || {
            // Here the relative term is already at most MACHEP.
            let growth = ln_max_growth(a, b, c, x, m);
            growth > 0.0 && (summand / sum).abs() * growth.exp() > MACHEP
        };
        let ahead = || POLE_AHEAD && (m < 1.0 - c || ratio.abs() > 1.0) && term != 0.0;
        if !(large || sum == 0.0 || ahead() || grows_back()) {
            if i == maxiter {
                break;
            }
            // Allow three roundings per ratio, as for the two products and the division of the
            // first one.
            let lost = if cross_check {
                3.0 * weighted
            } else if weigh {
                weighted
            } else {
                weighted + MACHEP * max_term
            };
            let loss = lost / sum.abs() + MACHEP * f64::from(i + 1 - skipped);
            return (sum, loss, loss);
        }
        continued |= x < 0.0 && !large && sum != 0.0 && ahead();
        k = m;
    }
    (sum, 1.0, 1.0)
}

/// The largest `ln(t_m / t_n)` (`m >= n`) of the terms `t_m` of the power series, if their ratios
/// `x (a + m) (b + m) / ((c + m) (m + 1))` are positive, from `0 < x < 1` and
/// `n > max(-a, -b, -c)`, else 0. The largest term is at the larger root of a quadratic in `m`
/// (rounded up). Not for alternating ratios, as summing growing terms then cancels.
pub(crate) fn ln_max_growth(a: f64, b: f64, c: f64, x: f64, n: f64) -> f64 {
    if !(x > 0.0 && x < 1.0 && a + n > 0.0 && b + n > 0.0 && c + n > 0.0) {
        return 0.0;
    }
    let m = max_term_index(a, b, c, x);
    if !(m > n) {
        return 0.0;
    }
    // the sum of `ln((u + j) / (v + j))` for `n <= j < m`, with the smaller of `m - n` and
    // `|u - v|` as the (non-negative) second argument of `lgam_ratio`, to bound the cancellation
    let ln_ratio = |u: f64, v: f64| {
        let (u, v, sign) = if u >= v { (u, v, 1.0) } else { (v, u, -1.0) };
        sign * if m - n < u - v {
            lgam_ratio(u + n, m - n) - lgam_ratio(v + n, m - n)
        } else {
            lgam_ratio(v + m, u - v) - lgam_ratio(v + n, u - v)
        }
    };
    (m - n) * x.ln() + ln_ratio(a, 1.0) + ln_ratio(b, c)
}

/// The index of the largest term in `ln_max_growth`
pub(crate) fn max_term_index(a: f64, b: f64, c: f64, x: f64) -> f64 {
    max_term_root(a, b, c, x).ceil()
}

/// `max_term_index` before rounding up
pub(crate) fn max_term_root(a: f64, b: f64, c: f64, x: f64) -> f64 {
    // x (a + m) (b + m) - (c + m) (m + 1) = p m^2 + q m + r, with p < 0
    let (p, q, r) = (x - 1.0, x * (a + b) - c - 1.0, x * a * b - c);
    (-q - (q * q - 4.0 * p * r).sqrt()) / (2.0 * p)
}

/// Apply transformations for |x| near 1 then call the power series. Unlike in xsf, the third
/// return value is an error estimate as in `hys2f1`.
fn hyt2f1(a: f64, b: f64, c: f64, x: f64) -> (f64, f64, f64) {
    let ia = a.round() as i32;
    let ib = b.round() as i32;
    // a is a negative integer (including zero, up to HYP2F1_EPS, in the i32 range)
    let neg_int_a = a <= 0.0 && (a - f64::from(ia)).abs() < HYP2F1_EPS;
    // b is a negative integer (including zero, up to HYP2F1_EPS, in the i32 range)
    let neg_int_b = b <= 0.0 && (b - f64::from(ib)).abs() < HYP2F1_EPS;

    let s = 1.0 - x;
    if x < -0.5 && !(neg_int_a || neg_int_b) {
        // (the power of xsf, which transforms x < -1 before it gets here)
        let a_first = if x < -1.0 { a.abs() < b.abs() } else { a < b };
        let (u, v) = if a_first { (a, b) } else { (b, a) };
        let single = || {
            let (y, loss, full) = hys2f1(u, c - v, c, -x / s);
            (s.powf(-u) * y, loss, full)
        };
        // Unlike in xsf, sum a Pfaff series in double-double instead of by the recurrence in `a`,
        // which takes longer, or if the sum is estimated to lose digits.
        let upper = if u.abs() > (c - v).abs() { u } else { c - v };
        let first = (!recurrence_eligible(upper, c, false)).then(single);
        // (as in `less_accurate`, the error can be twice its estimate)
        if let Some(sum) = first
            && 2.0 * sum.2 < HYP2F1_RECIP_MAX_ERR
        {
            return sum;
        }
        let double = pfaff_dd(a, b, c, x).filter(|y| y.is_normal());
        let double = double.map(|y| (y, MACHEP, MACHEP));
        return double.or(first).unwrap_or_else(single);
    }

    let d = c - a - b;
    // nearest integer to d
    let id = d.round();
    if x > 0.9 && !(neg_int_a || neg_int_b) {
        // Try the power series first
        // Unlike in xsf, also if c-a-b is an integer, as the psi function expansion below
        // can be inexact or fail.
        let trial @ (_, loss, full) = hys2f1_checked(a, b, c, x);
        if loss < HYP2F1_ETHRESH && full < HYP2F1_ETHRESH {
            return trial;
        }

        // test for integer c-a-b
        // Unlike in xsf (scipy/xsf#461), use the psi function expansion if c-a-b is an
        // integer up to `HYP2F1_EPS`, not `MACHEP`, as AMS55 #15.3.6 cancels near one, and
        // only up to `HYP2F1_MAXITER`, beyond which its finite sum can hang
        return if (d - id).abs() > HYP2F1_EPS || id.abs() > HYP2F1_MAXITER as f64 {
            // If power series fails, then apply AMS55 #15.3.6
            hyt2f1_connection(a, b, c, s, d, id, trial)
        } else {
            hyt2f1_psi(a, b, c, s, d, id)
        };
    }

    // Use defining power series if no special cases
    // Unlike in xsf (scipy/xsf#371), check the recurrence in `a` here too
    let original @ (y, _, err) = hys2f1_checked(a, b, c, x);
    check_direct(a, b, c, x, y, err).unwrap_or(original)
}

/// Two-term connection at 1 - x (DLMF 15.8.4, AMS55 15.3.6).
fn hyt2f1_connection(
    a: f64,
    b: f64,
    c: f64,
    s: f64,
    d: f64,
    id: f64,
    trial @ (trial_value, trial_loss, _): (f64, f64, f64),
) -> (f64, f64, f64) {
    let log_gamma_ratio = |num, den: [f64; 2]| {
        den.into_iter().fold(lgam_sgn(num), |(log, sign), t| {
            let (lg, sg) = lgam_sgn(t);
            (log - lg, sign * sg)
        })
    };

    let (q, q_loss, q_full) = hys2f1_checked(a, b, 1.0 - d, s);
    let (w_q, sign_q) = log_gamma_ratio(d, [c - a, c - b]);
    let (r, r_loss, r_full) = hys2f1_checked(c - a, c - b, d + 1.0, s);
    let (w_r, sign_r) = log_gamma_ratio(-d, [a, b]);

    // Unlike in xsf (scipy/xsf#473), if a factor leaves the normal range, combine `Gamma(c)` and
    // `s^d` with the logarithms of the others, as the terms can still be normal (e.g. for a tiny
    // `b`). Not at a pole of `Gamma(+-d)`, nor if an inner series is inaccurate.
    let (mut exp_q, mut s_d, mut exp_r, mut gamma_c) = (w_q.exp(), s.powf(d), w_r.exp(), gamma(c));
    let in_range = [exp_q, s_d, exp_r, gamma_c].into_iter().all(f64::is_normal);
    let accurate = q_full < HYP2F1_ETHRESH && r_full < HYP2F1_ETHRESH;
    if !in_range && w_q.is_finite() && w_r.is_finite() && accurate {
        // `s^d` and `|Gamma(c)|` are moved into the exponents
        let (lg_c, sign_c) = lgam_sgn(c);
        exp_q = (w_q + lg_c).exp();
        s_d = 1.0;
        exp_r = (w_r + d * s.ln() + lg_c).exp();
        gamma_c = f64::from(sign_c);
    }
    let q = q * (f64::from(sign_q) * exp_q);
    let r = r * s_d * (f64::from(sign_r) * exp_r);
    let sum = q + r;

    // the error of `sum` from `q` and `r` (incl. their recurrences in `a`), their sum, and
    // `Gamma(+-d)`: its poles amplify the rounding of `d` by `|a|+|b|+|c|` to `|d - id|`
    let near_pole = 1.0 + (a.abs() + b.abs() + c.abs()) / (d - id).abs();
    let (abs_q, abs_r) = (q.abs(), r.abs());
    let full =
        (abs_q * q_full + abs_r * r_full + MACHEP * near_pole * abs_q.max(abs_r)) / sum.abs();
    // estimate cancellation error
    let largest = if abs_q > abs_r { abs_q } else { abs_r };
    let loss = q_loss + (r_loss + (MACHEP * largest) / sum);

    let y = sum * gamma_c;
    // Unlike in xsf (scipy/xsf#371), if the series' `loss` is small but its error estimate incl.
    // the recurrence in `a` isn't, it is only replaced by AMS55 #15.3.6 if that shows it
    // to be less accurate.
    if trial_loss < HYP2F1_ETHRESH && !less_accurate(trial_value, y, full) {
        trial
    } else {
        (y, loss, full)
    }
}

/// Psi expansion at 1 - x (Cephes, AMS55 15.3.10-12).
fn hyt2f1_psi(a: f64, b: f64, c: f64, s: f64, d: f64, id: f64) -> (f64, f64, f64) {
    // Although AMS55 does not explicitly state it, this expansion can fail
    // for negative integer a or b, since the psi and Gamma functions
    // involved have poles.
    let (e, d1, d2, aid) = if id >= 0.0 {
        (d, d, 0.0, id as i32)
    } else {
        (-d, 0.0, d, -id as i32)
    };
    let ax = s.ln();
    // sum for t = 0
    let mut y = psi(1.0) + psi(1.0 + e) - psi(a + d1) - psi(b + d1) - ax;
    y *= rgamma(e + 1.0);
    // Unlike in xsf, estimate the errors of both sums and their cancellation (scaled
    // as the sums), as the `t`-th term is a product of about `t` roundings
    let mut y_err = y.abs();
    // the relative error of `y` from the absolute error `abs_err`, but no digit (`HYP2F1_LOST`) if
    // `y` is 0 or either isn't finite, e.g. as the factors below over- or underflow
    let rel_err = |abs_err: f64, y: f64| {
        let err = MACHEP * abs_err / y.abs();
        if err.is_finite() && y.is_finite() && y != 0.0 {
            err
        } else {
            HYP2F1_LOST
        }
    };

    // Poch for t=1
    let mut p = (a + d1) * (b + d1) * s * rgamma(e + 2.0);
    let mut t = 1.0;
    loop {
        let r = psi(1.0 + t) + psi(1.0 + t + e) - psi(a + t + d1) - psi(b + t + d1) - ax;
        let q = p * r;
        y += q;
        y_err += t * q.abs();
        p *= s * (a + t + d1) / (t + 1.0);
        p *= (b + t + d1) / (t + 1.0 + e);
        t += 1.0;
        if t > HYP2F1_MAXITER as f64 {
            // iteration limit reached
            return (f64::NAN, 1.0, 1.0);
        }
        if !(y == 0.0 || (q / y).abs() > HYP2F1_EPS) {
            break;
        }
    }

    if id == 0.0 {
        let f = gamma(c) / (gamma(a) * gamma(b));
        y *= f;
        let err = rel_err(y_err * f.abs(), y);
        return (y, err, err);
    }

    let (mut y1, mut y1_err) = (1.0, 1.0);
    let (mut t, mut p) = (0.0, 1.0);
    for _ in 1..aid {
        let r = 1.0 - e + t;
        p *= s * (a + t + d2) * (b + t + d2) / r;
        t += 1.0;
        p /= t;
        y1 += p;
        y1_err += t * p.abs();
    }

    let gamma_c = gamma(c);
    let f1 = gamma(e) * gamma_c * (rgamma(a + d1) * rgamma(b + d1));
    let f = gamma_c * (rgamma(a + d2) * rgamma(b + d2));
    // s to the id power
    let power = (s.powf(id), id * ax);
    let one = (1.0, 0.0);
    // `y` or `y1` times `s^id`
    let (q, q1) = if id > 0.0 { (power, one) } else { (one, power) };
    let (y1, y1_err) = times_gamma_ratio((y1, y1_err), f1, q1, [e, c], [a + d1, b + d1]);
    let (y, y_err) = times_gamma_ratio((y, y_err), f, q, [1.0, c], [a + d2, b + d2]);
    let y = neg_if_odd(aid, y) + y1;
    let err = rel_err(y_err + y1_err, y);
    (y, err, err)
}

/// `y f q` and its error in `MACHEP`, from `y` and its error, the ratio
/// `f = Gamma(num_0) Gamma(num_1) / (Gamma(den_0) Gamma(den_1))`, and `(q, ln(q))`
fn times_gamma_ratio(
    (y, y_err): (f64, f64),
    f: f64,
    (q, ln_q): (f64, f64),
    num: [f64; 2],
    den: [f64; 2],
) -> (f64, f64) {
    let yf = y * f;
    let fy = yf * q;
    if f.is_normal() && q.is_normal() && (y == 0.0 || (yf.is_normal() && fy.is_normal())) {
        return (fy, y_err * f.abs() * q);
    }
    // Unlike in xsf, by logarithms if a factor or a product leaves the normal range: e.g. `f` can
    // underflow to 0 while `y f` is the larger part of the result.
    let (mut ln_f, mut ln_f_err, mut sign) = (ln_q, ln_q.abs(), y.signum());
    for (x, power) in [(num[0], 1.0), (num[1], 1.0), (den[0], -1.0), (den[1], -1.0)] {
        let (lg, lg_sign) = lgam_sgn(x);
        (ln_f, ln_f_err, sign) =
            (ln_f + power * lg, ln_f_err + lg.abs(), sign * f64::from(lg_sign));
    }
    if ln_f == f64::NEG_INFINITY {
        // a pole of the denominator: exactly 0
        return (0.0, 0.0);
    }
    let ln_y = y.abs().ln();
    let fy = sign * (ln_f + ln_y).exp();
    // the rounding of the exponent, which also covers that of `fy` if subnormal (as it is > 700)
    let rounding = (ln_f_err + ln_y.abs()) * fy.abs().max(f64::MIN_POSITIVE);
    (fy, (ln_f + y_err.ln()).exp() + rounding)
}

/*
  15.4.2 Abramowitz & Stegun.
*/
fn hyp2f1_neg_c_equal_bc(a: f64, b: f64, x: f64) -> f64 {
    let mut collector = 1.0;
    let mut sum = 1.0;
    let mut collector_max = 1.0_f64;

    if !(b.abs() < 1e5) {
        return f64::NAN;
    }

    let mut k = 1.0;
    while k <= -b {
        collector *= (a + k - 1.0) * x / k;
        collector_max = collector.abs().max(collector_max);
        sum += collector;
        k += 1.0;
    }

    if 1e-16 * (1.0 + collector_max / sum.abs()) > 1e-7 {
        return f64::NAN;
    }

    sum
}

/// `ln(1 - x)` in double-double, for x < 1
fn ln_1mx(x: f64) -> Dd {
    // (for a tiny x by its series, as `ln_dd` is accurate only to about 2^-106 absolute)
    if x.abs() < pow2(-27) {
        let x = Dd::new(x);
        -(x + x * x * (x / 3.0 + 0.5))
    } else {
        ln_dd(Dd::ONE - x)
    }
}

/// `(1 - x)^m`, by `ln(1 - x)` in double-double for x < 1, where it's finite, as `1 - x` can round
fn pow_1mx(x: f64, m: f64) -> f64 {
    let l = ln_1mx(x) * m;
    if l.is_finite() {
        exp_rounded(l)
    } else {
        (1.0 - x).powf(m)
    }
}

/// The modulus of `polynomial_is_zero`: the largest prime below 2^63 over the golden ratio. Not a
/// prime near a power of 2, as modulo 2^61 - 1, a parameter can't be told from its multiple by 2^61
const ZERO_PRIME: i128 = 0x4F1B_BCDC_BFA5_3E09;

fn mul_mod(u: i128, v: i128) -> i128 {
    u * v % ZERO_PRIME
}

/// The finite `v` modulo `ZERO_PRIME`
fn residue(v: f64) -> i128 {
    let (m, e, sign) = v.integer_decode();
    // m 2^e, by 2 or its inverse
    let base = if e < 0 { ZERO_PRIME / 2 + 1 } else { 2 };
    iter::repeat_n(base, e.unsigned_abs().into()).fold(i128::from(m) * i128::from(sign), mul_mod)
}

/// Whether `F(-n, b; c; x)` is 0, for finite parameters, from its exact numerator modulo
/// `ZERO_PRIME`. This finds every zero, unless a denominator is 0 modulo the prime. Another value
/// is mistaken for one only if its numerator is a multiple of the prime.
fn polynomial_is_zero(n: f64, b: f64, c: f64, x: f64) -> bool {
    let [b, c, x] = [b, c, x].map(residue);
    let n = n as i128;
    // The last term and the partial sum, times their common denominator
    let (_, sum) = (0..n).fold((1, 1), |(term, sum), k| {
        let term = mul_mod(mul_mod(mul_mod(k - n, b + k), x), term);
        (term, mul_mod(mul_mod(c + k, k + 1), sum) + term)
    });
    // (after a denominator c + k that is 0 modulo the prime, the sum says nothing)
    (-c).rem_euclid(ZERO_PRIME) >= n && sum % ZERO_PRIME == 0
}

/// The polynomial F(-n, b; c; x), if accurate or certain to overflow or underflow, as n! / (c)_n
/// times P_n^(c-1, b-c-n)(1 - 2x) (DLMF 18.5.7)
fn degree_recurrence(n: f64, b: f64, c: f64, x: f64) -> Option<f64> {
    (1.0..=HYP2F1_MAXITER as f64).contains(&n).then_some(())?;
    let [b, c, x] = [b, c, x].map(Dd::new);
    let factor = chu_vandermonde(n, c - 1.0, c, false)?;
    jacobi_powers(n, [c - 1.0, b - c - n, x], factor)
}

/// The sum of (b)_k x^k / k! for k <= n as (1 - x)^-b (DLMF 15.2.5), if the other terms are
/// negligible
fn binomial_prefix(n: f64, b: f64, x: f64) -> Option<f64> {
    let y = pow_1mx(x, -b);
    // For j >= k, `ratio(j)` is at most `ratio(k)` or 1.
    let ratio = |k: f64| ((b + k) / (1.0 + k)).abs();
    let mut terms = (0..=n as u32).map(f64::from).scan(1.0, |next, k| {
        let size: f64 = *next;
        *next = (size * ratio(k) * x.abs()).max(f64::MIN_POSITIVE);
        Some((k, size))
    });
    // (by the geometric series of the bound `r` of the later ratios)
    let negligible_after = |(k, size): (f64, f64)| {
        let r = x.abs() * ratio(k).max(1.0) * (1.0 + 4.0 * MACHEP);
        r < 1.0 && 2.0 * size * r < MACHEP * y.min(f64::MAX) * (1.0 - r)
    };
    terms.any(negligible_after).then_some(y)
}

/// Unlike in xsf, the polynomial F(-n, b; c; x) if its double-double sum `poly` is inaccurate
#[cold]
fn cancelled_polynomial(poly: Option<(f64, f64)>, [n, b, c, x]: [f64; 4]) -> Option<f64> {
    if n > HYP2F1_RECUR_MAXITER || ![b, c, x].into_iter().all(f64::is_finite) {
        None
    } else if c == -n
        && let Some(y) = binomial_prefix(n, b, x)
    {
        Some(y)
    } else if poly.is_none_or(|(_, err)| err >= 1.0) && polynomial_is_zero(n, b, c, x) {
        Some(0.0)
    } else {
        degree_recurrence(n, b, c, x).or_else(|| cancelling_polynomial(&[-n, b], &[c], x))
    }
}

/// Evaluate hypergeometric function by two-term recurrence in `a`.
///
/// This avoids some of the loss of precision in the strongly alternating
/// hypergeometric series, and can be used to reduce the `a` and `b` parameters
/// to smaller values.
///
/// AMS55 #15.2.10
fn hyp2f1ra(a: f64, b: f64, c: f64, x: f64) -> (f64, f64, f64) {
    const INLINE_SWEEP_CAPACITY: usize = 16;

    // the coefficients `(A, B)` of a step `f0 = A f1 + B f2`, and its rounding error in MACHEP
    let step = |t: f64, q: f64, den: f64, f1: f64, f2: f64| {
        let p = 2.0 * t - c - t * x + b * x;
        let p_abs = (2.0 * t).abs() + c.abs() + (t * x).abs() + (b * x).abs();
        let e = (p_abs * f1.abs() + (q * f2).abs()) / den.abs();
        (-p / den, -q / den, e)
    };

    /* Don't cross c or zero */
    let da = if (c < 0.0 && a <= c) || (c >= 0.0 && a >= c) {
        (a - c).round()
    } else {
        a.round()
    };
    let mut t = a - da;

    debug_assert!(da != 0.0);

    if da.abs() > HYP2F1_MAXITER as f64 {
        /* Too expensive to compute this value, so give up */
        return (f64::NAN, 1.0, 1.0);
    }

    // Unlike in xsf (scipy/xsf#371), check the starting values, but only replace both, as their
    // errors correlate
    let t0 = if da < 0.0 { t - 1.0 } else { t + 1.0 };
    // (without preferring the power series, which could replace the recurrence for only one)
    let starts = (hys2f1_impl(t, b, c, x, false), hys2f1_impl(t0, b, c, x, false));
    let starts_checked = || {
        Some((
            hys2f1_series_checked(t, b, c, x, starts.0)?,
            hys2f1_series_checked(t0, b, c, x, starts.1)?,
        ))
    };
    let (start_f1, start_f0) = starts_checked().unwrap_or(starts);
    let ((mut f1, loss1, _), (mut f0, loss0, _)) = (start_f1, start_f0);
    let loss = loss1 + loss0;

    let len = (da.abs() as usize).saturating_sub(1);
    let mut inline = [(0.0, 0.0, 0.0); INLINE_SWEEP_CAPACITY];
    let mut heap;
    let steps = if let Some(steps) = inline.get_mut(..len) {
        steps
    } else {
        heap = vec![(0.0, 0.0, 0.0); len];
        &mut heap
    };
    if da < 0.0 {
        /* Recurse down */
        t -= 1.0;
        for coefficients in steps.iter_mut() {
            let f2 = f1;
            f1 = f0;
            f0 = -(2.0 * t - c - t * x + b * x) / (c - t) * f1 - t * (x - 1.0) / (c - t) * f2;
            *coefficients = step(t, t * (x - 1.0), c - t, f1, f2);
            t -= 1.0;
        }
    } else {
        /* Recurse up */
        t += 1.0;
        for coefficients in steps.iter_mut() {
            let f2 = f1;
            f1 = f0;
            f0 = -((2.0 * t - c - t * x + b * x) * f1 + (c - t) * f2) / (t * (x - 1.0));
            *coefficients = step(t, c - t, t * (x - 1.0), f1, f2);
            t += 1.0;
        }
    }

    // Unlike in xsf, also estimate the error of the result, which is large if the recurrence is
    // unstable: the errors of each starting value and step are weighted by their effect on `f0`,
    // `(g, h) = (d f0 / d f1, d f0 / d f2)`, from the last step backwards
    let (mut g, mut h, mut rounding) = (1.0_f64, 0.0, 0.0);
    for &(a_k, b_k, e) in steps.iter().rev() {
        rounding += e * g.abs();
        (g, h) = (a_k * g + h, b_k * g);
    }
    // `e |w s|` for a weight `w`, but inf (not NaN) if `e` is inf and `s` is 0
    let weigh = |w: f64, (s, _, e): (f64, f64, f64)| {
        if e.is_infinite() {
            e
        } else {
            e * (w * s).abs()
        }
    };
    let start = weigh(g, start_f0) + weigh(h, start_f1);
    (f0, loss, (start + MACHEP * rounding) / f0.abs())
}

/// ```text
///      Gauss hypergeometric function   F
///                                     2 1
/// ```
///
/// ```text
///  hyp2f1( a, b, c, x )  =   F ( a, b; c; x )
///                           2 1
///
///           inf.
///            -   a(a+1)...(a+k) b(b+1)...(b+k)   k+1
///   =  1 +   >   -----------------------------  x   .
///            -         c(c+1)...(c+k) (k+1)!
///          k = 0
/// ```
///
/// ```text
///  Cases addressed are
///      Tests and escapes for negative integer a, b, or c
///      Linear transformation if c - a or c - b negative integer
///      Special case c = a or c = b
///      Linear transformation for  x near +1
///      Transformation for x < -0.5
///      Psi function expansion if x > 0.9 and c - a - b integer
///      Conditionally, a recurrence on c to make c-a-b > 0
///
///      x < -1  AMS 15.3.7 transformation applied (Travis Oliphant)
///         valid for b,a,c,(b-a) != integer and (c-a),(c-b) != negative integer
/// ```
///
/// x >= 1 is rejected (unless special cases are present)
///
/// The parameters a, b, c are considered to be integer
/// valued if they are within 1.0e-14 of the nearest integer
/// (1.0e-13 for IEEE arithmetic).
///
/// ACCURACY:
///
/// ```text
///               Relative error (-1 < x < 1):
/// arithmetic   domain     # trials      peak         rms
///    IEEE      -1,7         20000      1.6e-12     1.6e-14
/// ```
///
/// Several special cases also tested with a, b, c in
/// the range -7 to 7.
///
/// ERROR MESSAGES:
///
/// A "partial loss of precision" message is printed if
/// the internally estimated relative error exceeds 1^-12.
/// A "singularity" message is printed on overflow or
/// in cases not addressed (such as x < -1).
pub(crate) fn hyp2f1(a: f64, b: f64, c: f64, x: f64) -> f64 {
    if x == 1.0 {
        // Unlike in xsf, use the double-double Chu-Vandermonde product to avoid cancellation in the
        // terminating series, also for c = a or c = b, for at most `HYP2F1_MAXITER` factors. Not
        // for a nonfinite parameter, where the product isn't finite.
        let short = |v: f64| is_nonpos_int(v) && (-(HYP2F1_MAXITER as f64)..0.0).contains(&v);
        let finite = [a, b, c].into_iter().all(f64::is_finite);
        let eligible = finite && (short(a) || short(b));
        let poly = eligible.then(|| hyp2f1_poly_dd(a, b, c, x));
        if let Some(y) = poly.flatten() {
            return y.to_f64().0;
        }
        // Unlike in xsf, use compensated parameter differences for Gauss summation.
        let divergent = || f64::INFINITY * gammasgn(a) * gammasgn(b) * gammasgn(c);
        if let Some(y) = hyp2f1_at_1(a, b, c, divergent, identity) {
            return y;
        }
        // Unlike in xsf, go straight to Gauss's sum for a, b, c - a - b > 0, unless c is so large
        // that `hyp2f1_impl` first checks for overflow.
        if a > 0.0 && b > 0.0 && c <= I32_MAX && c - a - b > 0.0 {
            return hyp2f1_gauss(a, b, c);
        }
    }

    // Unlike in xsf, try Horner's rule first for terminating series with little cancellation.
    // Degree one and q = c keep their special values. |q|, c or |x| outside [EPSILON, 1 / EPSILON]
    // keep the existing paths, so that the unit shifts stay resolved and the term ratios normal.
    if c > 0.0 && x < 1.0 && (a <= -2.0 || b <= -2.0) {
        let (n, q) = polynomial_degree(a, b);
        // Per level, two rounded shifts, four operations in the ratio, a product and a sum.
        // Round up to nine to cover higher orders and the rounding of the bound.
        let round = 9.0 * MACHEP * n;
        if n >= 2.0
            && round <= HYP2F1_ETHRESH
            && q != c
            && [q.abs(), c, x.abs()]
                .into_iter()
                .all(|v| (f64::EPSILON..=1.0 / f64::EPSILON).contains(&v))
        {
            let (mut sum, mut mass) = (1.0, 1.0);
            for k in (0..n as u32).rev().map(f64::from) {
                let r = (k - n) * (q + k) * x / ((c + k) * (k + 1.0));
                sum = 1.0 + r * sum;
                mass = 1.0 + r.abs() * mass;
            }
            // Spend at most half the bits between round and the tolerance on cancellation, by
            // squaring mass / |sum| (finite, as mass is at most HYP2F1_SCALE).
            if mass <= HYP2F1_SCALE && round * mass * mass <= HYP2F1_ETHRESH * sum * sum {
                return sum;
            }
        }
    }

    let y = hyp2f1_impl(a, b, c, x, Call::outermost(a, b, c, x));
    // Unlike in xsf, retry a nonfinite result with the scaled recurrence when the Pfaff argument
    // rounds to 1.
    if !y.is_finite() && x < 0.0 && x / (x - 1.0) == 1.0 {
        try_reciprocal_recur(a, b, c, x).unwrap_or(y)
    } else if y.is_nan() {
        // Unlike in xsf, retry high-degree polynomials after a NaN.
        huge_polynomial(a, b, c, x)
            .or_else(|| reversed_polynomial(a, b, c, x))
            .unwrap_or(y)
    } else {
        y
    }
}

/// Degree and other upper parameter, taking the shorter polynomial if both terminate.
fn polynomial_degree(a: f64, b: f64) -> (f64, f64) {
    let degree = |p: f64| if is_nonpos_int(p) { -p } else { f64::INFINITY };
    let (na, nb) = (degree(a), degree(b));
    if na <= nb { (na, b) } else { (nb, a) }
}

/// Whether Jensen's inequality on the Euler integral, `2F1 >= (1 - x b / c)^-a`, shows overflow
fn jensen_overflows(a: f64, b: f64, c: f64, x: f64) -> bool {
    let mean = b / c;
    0.0 < b && b < c && a * x > 0.0 && x <= 1.0 && mean.is_normal()
        // a margin above ln(f64::MAX)
        && -a * (-x * mean).ln_1p() > 710.0
}

#[cold]
fn huge_polynomial(a: f64, b: f64, c: f64, x: f64) -> Option<f64> {
    let (a, b) = if a > b { (b, a) } else { (a, b) };
    if !(a < -I32_MAX && near_neg_int(a) && 0.0 < b && b <= 1.0 && 0.0 < x && x < 1.0) {
        None
    } else if c - 1.0 == b && -a * x >= -2.0 * MACHEP.ln() {
        // For c = b + 1, use b x^-b B(b, 1-a). The relative tail is bounded by
        // exp(a x / 2) for -a x >= 2, using t^(b-1) <= x^(b-1) on [x, 1].
        if b == 1.0 {
            // B(1, 1 - a) = 1 / (1 - a), without the logarithms of `beta` for huge 1 - a.
            Some(1.0 / ((1.0 - a) * x))
        } else {
            Some(b * crate::beta(b, 1.0 - a) / x.powf(b)).filter(|y| y.is_normal())
        }
    } else if a >= -pow2(53) && c.is_finite() && c <= a && x <= 0.99 {
        // For c <= a, ratios are at most x, so x <= 0.99 needs at most about 8,000 DD terms.
        // Keep k + a exact in poly_dd.
        poly_dd(-a, Dd::new(b), Dd::new(c), Dd::new(x), true).map(|y| y.to_f64().0)
    } else {
        None
    }
}

/// `F(-n, b; c; x) = (c - b)_n / (c)_n F(-n, b; d; 1 - x)` with `d = b - c - n + 1` (DLMF 15.8.7),
/// for `d <= -n` (`c >= b + 1`), and `0 < x < 1` if `b > 0` or `0 < x < 2` if `b < 0`.
#[cold]
fn reversed_polynomial(a: f64, b: f64, c: f64, x: f64) -> Option<f64> {
    let (a, b) = if a > b { (b, a) } else { (a, b) };
    let (n, cb) = (-a, Dd::new(c) - b);
    let d = 1.0 - cb - n;
    // For b < 0, the absolute sum of the series is at most gap^b (that of the binomial series of
    // x^-b). Spend at most half the double-double bits on cancellation (gap^(2b) <= 1/MACHEP).
    let gap = x.min(2.0 - x);
    let negative = b < 0.0 && cb.hi >= 1.0 && (gap * gap).powf(-b) >= MACHEP;
    // Past k = 2|b|/gap the absolute ratios are at most 1 - gap/2. Estimate the work to reach
    // DD_ROUNDING relative to the peak. poly_dd checks the tail and rounding against the sum.
    let terms = 2.0 * (b.abs() - (DD_ROUNDING * gap / 2.0).ln()) / gap;
    // `d.hi <= -n` also admits c - b - 1 down to -1/2 (c = fl(b + 1), or d rounded at large n),
    // with a tail at most 2 sqrt(n) larger
    if !(is_nonpos_int(a) && a >= -pow2(53) && d.hi <= -n && gap > 0.0)
        || !(negative || b > 0.0 && x < 1.0)
        || terms > HYP2F1_RECUR_MAXITER
    {
        return None;
    }
    let y = mul_gamma_ratio([cb + n, Dd::new(c)], [cb, Dd::new(c) + n], || {
        if x == 1.0 {
            Scaled::new(1.0, 0, 0.0)
        } else {
            poly_dd(n, Dd::new(b), d, Dd::ONE - x, true)
        }
    })?;
    Some(y.to_f64()).filter(is_accurate).map(|(y, _)| y)
}

/// Unlike in xsf, `hyp2f1_recur` is tried first if `max(|a|, |b|, |c|)` is at least this
pub(crate) const HYP2F1_RECUR_MIN: f64 = 10.0;

/// The `x` from which `hyp2f1_recur` tries the 1 - x transformation first, as `hyt2f1` does
pub(crate) const HYP2F1_RECUR_NEAR1: f64 = 0.9;

fn is_large(a: f64, b: f64, c: f64) -> bool {
    [a, b, c].into_iter().any(|v| v.abs() >= HYP2F1_RECUR_MIN)
}

/// Whether `t` is near an integer: for `b - a` or `c - a - b`, the two terms of the 1/x or the
/// 1 - x transformation (DLMF 15.8.2, 15.8.4) then cancel, and `hyp2f1_recur` combines them
fn near_int(t: f64) -> bool {
    integer_distance(t) <= HYP2F1_RECUR_NEAR_INT
}

/// Whether `b - a` (for x <= -9) or `c - a - b` (for x >= 0.9) is near an integer, and `a` and `b`
/// aren't non-positive integers (the polynomials)
fn near_log(a: f64, b: f64, c: f64, x: f64) -> bool {
    let (t, w) = if x < 0.0 {
        (b - a, x / (x - 1.0))
    } else {
        (c - a - b, x)
    };
    w >= HYP2F1_RECUR_NEAR1 && near_int(t) && !(near_neg_int(a) || near_neg_int(b))
}

/// `a`, `b`, `c - a` and `c - b`: if one is a non-positive integer, 2F1 is a polynomial, or one
/// times a power of `1 - x` (DLMF 15.8.1)
fn poly_params(a: f64, b: f64, c: f64) -> [Dd; 4] {
    [Dd::new(a), Dd::new(b), Dd::new(c) - a, Dd::new(c) - b]
}

/// Whether one of `poly_params` is a negative integer up to `HYP2F1_EPS`, but not exactly
pub(crate) fn near_poly(a: f64, b: f64, c: f64) -> bool {
    let near = |t: Dd| t.hi < -0.5 && near_neg_int(t.hi) && !t.is_integer();
    poly_params(a, b, c).into_iter().any(near)
}

/// One input to whether `recur_first` tries `hyp2f1_recur`, with `Call::regime_recur`
fn in_recur_regime(a: f64, b: f64, c: f64, x: f64) -> bool {
    is_large(a, b, c) || near_log(a, b, c, x) || near_poly(a, b, c)
}

/// How `hyp2f1_impl` is called
#[derive(Clone, Copy)]
struct Call {
    /// Whether this is the outermost call, not that of a transformation
    outer: bool,
    /// Whether the outermost call is `in_recur_regime` (and, in the Pfaff transformation for
    /// x < -1, its argument below `HYP2F1_RECUR_NEAR1`)
    regime_recur: bool,
}

impl Call {
    fn outermost(a: f64, b: f64, c: f64, x: f64) -> Self {
        let regime_recur = in_recur_regime(a, b, c, x);
        Self {
            outer: true,
            regime_recur,
        }
    }

    /// The call of a transformation in this one
    const fn child(self) -> Self {
        Self {
            outer: false,
            ..self
        }
    }
}

/// Whether the error bound of a result of `hyp2f1_recur` or `hyp2f1_poly_dd` is within
/// `HYP2F1_RECUR_TOL`
fn is_accurate(&(_, err): &(f64, f64)) -> bool {
    err <= HYP2F1_RECUR_TOL
}

/// Unlike in xsf, first try the backward recurrence in c of `hyp2f1_recur` where the series and
/// transformations of `hyp2f1_impl` can lose all digits:
///
/// - large parameters (`is_large`)
/// - `near_log`: it combines the two terms of the 1/x or the 1 - x transformation up to their limit
///   at an integer (DLMF 15.8.9, 15.8.10), while the other paths lose about the inverse of the
///   distance to the integer, or about `log10(-x)` digits at an integer `b - a`
/// - `near_poly`: the other paths take 2F1 for the polynomial at that integer, whose series doesn't
///   terminate
/// - a tiny negative normal `a` or `b` (scipy/xsf#470), also in the transformations:
///   `hyp2f1_impl` counts it as the integer 0, and its polynomial paths lose it
///
/// In the transformations, the first three count only if `call.regime_recur`.
///
/// Never try it for a zero or negative subnormal `poly_params`. Nor for c near a nonpositive
/// integer, except:
///
/// - a tiny negative normal `c`, which isn't the integer 0 (see `near`)
/// - in the outermost call, when the Pfaff argument rounds to one and neither `a` nor `b` is a
///   nonpositive integer
/// - in the outermost call, an integer c <= 0 below an integer a or b < 0 (DLMF 15.2.5), as the
///   other paths lose all digits when the terms of that polynomial cancel. Not in the
///   transformations, where c - a can round to one.
fn recur_first(
    a: f64,
    b: f64,
    c: f64,
    x: f64,
    call: Call,
    allow_overflow_exit: bool,
) -> Option<Scaled> {
    let tiny = |t: f64| t < 0.0 && -t < HYP2F1_EPS && t.is_normal();
    // (0 or a negative subnormal)
    let degenerate = |t: Dd| t.hi <= 0.0 && !t.hi.is_normal();
    let rounded_pfaff = || x < 0.0 && x == x - 1.0 && !(is_nonpos_int(a) || is_nonpos_int(b));
    let first = (call.regime_recur && in_recur_regime(a, b, c, x) || tiny(a) || tiny(b))
        && (tiny(c) || !near_neg_int(c) || call.outer && (c == c.round() || rounded_pfaff()))
        && !poly_params(a, b, c).into_iter().any(degenerate);
    first
        .then(|| hyp2f1_recur_impl(a, b, c, x, allow_overflow_exit))
        .flatten()
}

/// Unlike in xsf, the result `y` of a transformation, or the `saved` result of `recur_first` if
/// its error bound is below `HYP2F1_LOST` and shows `y` to be less accurate, or `y` is not finite
fn prefer_recur(y: f64, saved: Option<(f64, f64)>) -> f64 {
    let worse = |&(alt, bound): &(f64, f64)| {
        bound < HYP2F1_LOST && (!y.is_finite() || less_accurate(y, alt, bound))
    };
    saved.filter(worse).map_or(y, |(alt, _)| alt)
}

/// Term `k` of the series of `hyp2f1_series_at_1`, and its partial sums up to it
struct SeriesStep {
    k: f64,
    term: f64,
    sum: f64,
    sum_abs: f64,
}

/// `2F1(a, b; c; 1)` by its series, if a bound of its tail shows that it is accurate
fn hyp2f1_series_at_1(a: f64, b: f64, c: f64) -> Option<f64> {
    // (by magnitude, so that the term update can't over- or underflow first, and then by sign, so
    // that it is symmetric in `a` and `b`)
    let (lo, hi) = if (a.abs(), a) < (b.abs(), b) {
        (a, b)
    } else {
        (b, a)
    };
    let first = SeriesStep {
        k: 0.0,
        term: 1.0,
        sum: 1.0,
        sum_abs: 1.0,
    };
    // (while all intermediates are normal, with `|hi + k| < c + k`)
    let steps = iter::successors(Some(first), |s| {
        let (p, q) = ((hi + s.k) / (c + s.k), (lo + s.k) / (s.k + 1.0));
        let term = s.term * (p * q);
        let normal = [p, q, p * q, term].iter().all(|v| v.is_normal());
        let (sum, sum_abs) = (s.sum + term, s.sum_abs + term.abs());
        normal.then_some(SeriesStep {
            k: s.k + 1.0,
            term,
            sum,
            sum_abs,
        })
    });
    let t = |k| c - a.abs() - b.abs() - k;
    steps
        .take(HYP2F1_MAXITER as usize + 1)
        .take_while(|s| t(s.k) > 0.0 && s.sum.is_finite())
        // For t > 0, the tail from term k is at most `|t_k| e^u`, with `u < A B (1/t + 1/t^2)`,
        // `A = |a| + k` and `B = |b| + k` (from DLMF 15.4.20). Plus the roundings.
        .find(|s| {
            let u = (lo.abs() + s.k) / t(s.k) * ((hi.abs() + s.k) * (1.0 + 1.0 / t(s.k)));
            s.term.abs() * u.exp() + 8.0 * s.k * MACHEP * s.sum_abs <= HYP2F1_ETHRESH * s.sum.abs()
        })
        .map(|s| s.sum)
}

/// The summation at z = 1 (DLMF 15.4.20), with caller conventions for divergence and exact zeros.
/// Leave terminating series, poles of c and nonfinite parameters to the caller.
pub(crate) fn hyp2f1_at_1(
    a: f64,
    b: f64,
    c: f64,
    divergent: impl FnOnce() -> f64,
    exact_zero: impl FnOnce(f64) -> f64,
) -> Option<f64> {
    let (p, q) = (c - a, c - b);
    let (d1, d2) = (p - b, q - a);
    // Bound the effect of rounding the first subtraction in either order on the excess and
    // on the distance to a denominator pole. Leave well-conditioned arguments to the caller.
    let tolerance = MACHEP / HYP2F1_ETHRESH;
    let near_denominator_pole =
        |r: f64| r <= 0.0 && integer_distance(r) <= (tolerance * r.abs()).max(HYP2F1_EPS);
    let sensitive = !d1.is_finite()
        || !d2.is_finite()
        || d1.abs().min(d2.abs()) <= tolerance * p.abs().max(q.abs())
        || near_denominator_pole(p)
        || near_denominator_pole(q)
        || near_neg_int(a)
        || near_neg_int(b)
        || (c.abs() <= MACHEP && p.abs() <= MACHEP && q.abs() <= MACHEP);
    if !sensitive
        || [a, b, c]
            .into_iter()
            .any(|v| !v.is_finite() || is_nonpos_int(v))
    {
        return None;
    }
    let (p, q) = (Dd::new(c) - a, Dd::new(c) - b);
    let d = if a.abs() >= b.abs() { p - b } else { q - a };
    if d.hi <= 0.0 || d1 == f64::NEG_INFINITY || d2 == f64::NEG_INFINITY {
        return Some(divergent());
    }
    if !d.hi.is_finite() {
        return None;
    }
    let pole = |r: Dd| (r.hi <= 0.0 && r.is_integer()).then_some(-r.hi);
    if let Some(m) = [p, q].into_iter().filter_map(pole).reduce(f64::min) {
        // The sign from below is that of the terminating Euler factor (DLMF 15.4.24).
        return Some(exact_zero(0.0 * neg_one_pow(m - (-c).ceil().clamp(0.0, m))));
    }
    let gamma_args = [c, d.hi, p.hi, q.hi];
    if gamma_args.into_iter().all(|r| r.abs() <= MACHEP) {
        // Γ(1+r) = r Γ(r). The linear terms cancel because c+d = p+q.
        let [(cm, ce), (dm, de), (pm, pe), (qm, qe)] = gamma_args.map(frexp_f64);
        return Some(ldexp_f64((pm * qm) / (cm * dm), pe + qe - ce - de));
    }
    let denominators = [p, q].map(|r| {
        let k = r.hi.round();
        if k <= 0.0 && r.lo.abs() > HYP2F1_ETHRESH * (r.hi - k).abs() {
            // Reflection with the compensated distance to the pole (DLMF 5.5.3).
            let delta = (r - k).hi;
            (1.0 - r, Some(neg_one_pow(k) * delta * crate::sinc(delta)))
        } else {
            (r, None)
        }
    });
    let [u, v] =
        denominators.map(|(r, factor)| factor.map_or_else(|| rgamma(r.hi), |s| s * gamma(r.hi)));
    let (num, den) = (gamma(c) * gamma(d.hi), u * v);
    let y = num * den;
    if num.is_normal() && den.is_normal() && y.is_normal() {
        return Some(y);
    }
    hyp2f1_series_at_1(a, b, c).or_else(|| hyp2f1_gauss_dd(c, d, denominators))
}

/// Gauss's sum in double-double including the scaling of any reflected gamma factors,
/// unless its error bound straddles the overflow.
fn hyp2f1_gauss_dd(c: f64, d: Dd, denominators: [(Dd, Option<f64>); 2]) -> Option<f64> {
    let reflected = denominators.into_iter().filter(|(_, s)| s.is_some());
    let num = [Dd::new(c), d]
        .into_iter()
        .chain(reflected.clone().map(|(r, _)| r));
    let den = denominators
        .into_iter()
        .filter(|(_, s)| s.is_none())
        .map(|(r, _)| r);
    let scale = || {
        let err = if reflected.clone().next().is_some() {
            8.0 * MACHEP
        } else {
            0.0
        };
        let (m, e) = reflected
            .filter_map(|(_, s)| s)
            .map(frexp_f64)
            .fold((1.0, 0), |(m, e), (s, k)| (m * s, e + k));
        Scaled::new(m, e, err)
    };
    let g = mul_gamma_ratio(num, den, scale).map(fold_exp)?;
    let [lo, hi] = [1.0 - g.err, 1.0 + g.err].map(|f| ldexp_f64(g.m * f, g.e));
    let ok = g.err <= HYP2F1_RECUR_TOL && lo.is_finite() == hi.is_finite();
    ok.then(|| ldexp_f64(g.m, g.e))
}

// An integral c-a or c-b leaves the other numerator parameter to determine
// whether the Euler exponent is integral. Check the polynomial separately,
// since an exact zero is real even with a nonreal power.
#[cold]
fn rounded_euler_power_is_complex(a: f64, b: f64, c: f64, x: f64) -> bool {
    let is_rounded_power = |e: f64| e <= -1.0 && e.fract() == 0.0;
    // For odd degree the beta integral of (1-xt)^m strictly decreases in x.
    // Pairing t and 1-t gives the sign of 2*opposite-c at x=2.
    let odd_nonzero = |opposite: f64| {
        let twice = 2.0 * opposite;
        if x < 2.0 {
            twice >= c
        } else if x > 2.0 {
            twice <= c
        } else {
            twice != c
        }
    };
    let nonzero = |terminating: f64, opposite: f64| {
        let in_beta_domain = 0.0 < opposite && opposite < c && opposite.fract() != 0.0;
        let (m, tail) = two_sum(terminating, -c);
        let exact_positive_degree = m > 0.0 && m.fract() == 0.0 && tail.fract() == 0.0;
        in_beta_domain && exact_positive_degree && {
            // The integral is positive for even degree.
            let even_degree = (m % 2.0 == 0.0) == (tail % 2.0 == 0.0);
            even_degree || odd_nonzero(opposite)
        }
    };
    let rounded = is_rounded_power(c - a - b) || is_rounded_power(c - b - a);
    rounded && (nonzero(a, b) || nonzero(b, a))
}

/// Whether `c - upper` is exactly a nonpositive integer in double-double
fn euler_ends(c: f64, upper: f64) -> bool {
    let t = c - Dd::new(upper);
    t.is_integer() && t.hi <= 0.0
}

/// Cephes' excess `c - a - b`
fn euler_excess(a: f64, b: f64, c: f64, x: f64) -> f64 {
    // Unlike in xsf, for x > 1 where the two upper orders round differently, take the exact
    // double-double excess if it is an integer and `c - a` or `c - b` is exactly a nonpositive
    // integer. Else prefer a nonintegral rounding, then the one closest to an integer, then the
    // smaller one, to be symmetric in `a` and `b`.
    let (ab, ba) = (c - a - b, c - b - a);
    let key = |t: f64| {
        let i = t.round();
        (t == i, (t - i).abs(), t)
    };
    match (x > 1.0 && ab != ba).then(|| c - (Dd::new(a) + b)) {
        Some(exact) if exact.is_integer() && (euler_ends(c, a) || euler_ends(c, b)) => exact.hi,
        Some(_) if key(ba) < key(ab) => ba,
        _ => ab,
    }
}

/// `F(a, b; c; x)` for an exact nonpositive integer `b` and an exact integer `c - a` with
/// `b < c - a < 0` (or with `a` and `b` swapped), and `c` not a pole, by its Euler transformation
/// (DLMF 15.8.1). Unlike in xsf, this factors the Chu-Vandermonde zero at x = 1 (DLMF 15.4.24)
/// out of the polynomial.
fn terminating_euler(a: f64, b: f64, c: f64, x: f64) -> Option<f64> {
    let (a, b) = if is_nonpos_int(a) { (b, a) } else { (a, b) };
    if !is_nonpos_int(b) || x <= 0.0 || x == 1.0 || is_nonpos_int(c) {
        return None;
    }
    let (ca, tail) = two_sum(c, -a);
    if !(tail == 0.0 && b < ca && ca < 0.0 && is_nonpos_int(ca)) {
        return None;
    }
    let poly = hyp2f1_poly_dd(ca, Dd::new(c) - b, c, x)?;
    let ln_p = (Dd::new(ca) - b) * ln_dd((Dd::ONE - x).abs());
    let (y, _) = Some(poly.mul_exp(ln_p).to_f64()).filter(is_accurate)?;
    let y = if x > 1.0 {
        neg_if_odd(ca, neg_if_odd(b, y))
    } else {
        y
    };
    y.is_finite().then_some(y)
}

/// Early Cephes special values, plus outermost-only exact equalities and terminating sums at
/// x = 1. `None` resumes dispatch.
fn special_value(a: f64, b: f64, c: f64, x: f64, call: Call) -> Option<f64> {
    // Unlike in xsf, also for c = 0 (DLMF 15.2.5 with m = 0).
    if a == 0.0 || b == 0.0 {
        return Some(1.0);
    }

    // Unlike in xsf, return the limit 1 as c -> +inf (DLMF 15.12.2), also at x = 1
    // (DLMF 15.4.20) and on both lips of the cut.
    if c == f64::INFINITY && a.is_finite() && b.is_finite() && x.is_finite() {
        return Some(1.0);
    }

    // Unlike in xsf, also for b = -1, where later paths can give NaN. And evaluate
    // `(c - b x) / c` in double-double, without flushing results below 1e-15 to 0.
    if (a == -1.0 || b == -1.0) && c != 0.0 {
        let b = if a == -1.0 { b } else { a };
        /* hyp2f1(-1, b; c; x) = 1 - (b/c)*x, c != 0 */
        let rounded = 1.0 - (b / c) * x;
        // On the significands, so that the product (and its rounding error) is subnormal only if
        // negligible next to `c'`. If it overflows, fall back to the rounded value.
        let ((b, e_b), (c, e_c)) = (frexp_f64(b), frexp_f64(c));
        let x = ldexp_f64(x, e_b - e_c);
        let exact = f64::from((Dd::new(c) - Dd::new(b) * x) / c);
        return Some(if exact.is_nan() { rounded } else { exact });
    }

    // In the transformations, c - a or c - b can round to c.
    if !call.outer {
        return None;
    }

    // Unlike in xsf, for exact c = a = -m or c = b = -m, first try the degree m polynomial
    // (DLMF 15.2.5) in double-double, also beyond the Cephes region |x| < 1 or x = -1. At
    // this pole of c, it takes the terminating polynomial, not the power of DLMF 15.2.6.
    //
    // Unlike in xsf, at x = 1 also try the Chu-Vandermonde product (DLMF 15.4.24) of
    // `hyp2f1_recur` if an upper is a negative integer above c, as later paths can give NaN.
    let c_eq = a == c || b == c;
    let ends = |t: f64| is_nonpos_int(t) && t > c;
    if c.is_finite() && is_nonpos_int(c) && (c_eq || x == 1.0 && (ends(a) || ends(b))) {
        // Unlike in xsf, which can give NaN, if the recurrence is inaccurate, use (1 - x)^-a for
        // integers 0 >= a >= b = c (or its mirror), or a more accurate sum for c = a or c = b, or
        // else resume dispatch.
        let y = hyp2f1_recur(a, b, c, x).map(Scaled::to_f64);
        if let Some((y, _)) = y.filter(is_accurate) {
            return Some(y);
        }
        if a.min(b) == c && is_nonpos_int(a) && is_nonpos_int(b) {
            return Some(pow_1mx(x, -a.max(b)));
        }
        if c_eq && let Some(y) = cancelled_polynomial(y, [-c, if a == c { b } else { a }, c, x]) {
            return Some(y);
        }
    }

    // Unlike in xsf, for exact c = a or c = b, the power of (1 - x) to minus the other upper
    // (DLMF 15.4.6) before the other cases, also beyond the Cephes region |x| < 1 or x = -1, where
    // later paths can lose digits or diverge. Below the cut by `pow_1mx`, where Cephes and the
    // recurrence for large parameters round 1 - x. Not for a nonpositive integer c (see above), nor
    // for a nonfinite c with -1 <= x < 1. On the cut, the power for an integral exponent, inf at a
    // distance of at least `HYP2F1_EPS` from an integer, and else resume dispatch.
    if (x.abs() > 1.0 || x < 1.0 && c.is_finite()) && c_eq && !is_nonpos_int(c) {
        let e = if a == c { b } else { a };
        if x < 1.0 {
            return Some(pow_1mx(x, -e));
        }
        let ie = e.round();
        if e == ie {
            return Some((1.0 - x).powf(-e));
        }
        if (e - ie).abs() >= HYP2F1_EPS {
            return Some(f64::INFINITY);
        }
    }
    None
}

/// Boundary values on the finite cut in the outermost call, with `id` the rounded
/// `euler_excess`. `Some(NaN)` is final and `None` resumes dispatch.
fn cut_value(
    a: f64,
    b: f64,
    c: f64,
    x: f64,
    d: f64,
    id: f64,
    [neg_int_a, neg_int_b]: [bool; 2],
) -> Option<f64> {
    // Unlike in xsf, use the Euler transformation (DLMF 15.8.1) with its polynomial in
    // double-double when exactly one upper is near (not at) a nonpositive integer and the
    // other's complement `c - other` terminates, as the ordinary series diverges.
    let (perturbed, other) = if neg_int_a { (a, b) } else { (b, a) };
    if neg_int_a != neg_int_b && !is_nonpos_int(perturbed) && euler_ends(c, other) {
        let c_dd = Dd::new(c);
        let ln_p = (c_dd - a - b) * ln_dd(Dd::new(x) - 1.0);
        let poly = if a == c || b == c {
            Scaled::new(1.0, 0, 0.0)
        } else {
            hyp2f1_poly_dd(c_dd - a, c_dd - b, c_dd, x)
        };
        if let Some((y, _)) = poly.map(|y| y.mul_exp(ln_p).to_f64()).filter(is_accurate) {
            // The sign of `cos(pi (c - a - b))` from the parity of `(c - other) - perturbed.round()`
            let (hi, lo) = two_sum(c, -other);
            return Some(neg_if_odd(hi, neg_if_odd(lo, neg_if_odd(perturbed.round(), y))));
        }
    }
    // Unlike in xsf, connect across the cut when an Euler complement rounds to a pole.
    let rounded = |u: f64| {
        let (hi, lo) = two_sum(c, -u);
        lo != 0.0 && is_nonpos_int(hi)
    };
    if (neg_int_a && rounded(b) || neg_int_b && rounded(a))
        && near_pole(c)
        && ![a, b].into_iter().any(is_nonpos_int)
    {
        // The unrounded series diverges here.
        return Some(cut_near_pole(a, b, c, x).unwrap_or(f64::NAN));
    }

    // Unlike in xsf, do not use a rounded Euler exponent as an integer on the cut.
    if !(neg_int_a || neg_int_b) && rounded_euler_power_is_complex(a, b, c, x) {
        return Some(f64::NAN);
    }
    if d == id && (is_nonpos_int(c - a) || is_nonpos_int(c - b)) {
        cut_euler_poly(a, b, c, x, d, neg_int_a || neg_int_b)
    } else {
        None
    }
}

// Combine the regular solution at 1 with the x^-a solution at infinity (DLMF 15.8.2, 15.8.4).
// Gamma reflection removes the pole at a - b, and Pfaff maps 1/x to 1/(1-x).
#[cold]
fn cut_near_pole(a: f64, b: f64, c: f64, x: f64) -> Option<f64> {
    let [a, b, c] = [a.max(b), a.min(b), c].map(Dd::new);
    let (ca, cb) = (c - a, c - b);
    let d = ca - b;
    let q = a - b + 1.0;
    let s = 1.0 - x;
    let log_s = ln_dd(Dd::new(x) - 1.0);
    let phase_b = crate::cospi(b.hi);
    let term = |g: Dd, w, (u, v), z, phase, power| {
        if phase == 0.0 || g.hi <= 0.0 && g.is_integer() {
            return Some(Scaled::ZERO);
        }
        mul_gamma_ratio_subnormal_den([], [g, w], || {
            let mut y = hyp2f1_recur(u, v, w, z)?.mul_exp(power);
            y.m *= phase;
            Some(y)
        })
    };
    let inverse = |g, phase| term(g, q, (a, cb), 1.0 / s, phase, -a * log_s);
    let (common, near_one, inverse) = if d.hi < 0.0 {
        let n = d.hi.round();
        let phase_d = neg_if_odd(n, crate::cospi((d - n).hi));
        (1.0 - ca, term(cb, 1.0 - d, (a, b), s, phase_b, Dd::ZERO)?, inverse(b, phase_d)?)
    } else {
        (1.0 - b, term(a, d + 1.0, (ca, cb), s, phase_b, d * log_s)?, inverse(ca, 1.0)?)
    };
    let (y, err) = mul_gamma_ratio([c, common], [], || add_exp([near_one, inverse]))?.to_f64();
    (err < HYP2F1_LOST && !y.is_nan()).then_some(y)
}

// Unlike in xsf, keep the exactly terminating Euler polynomial and power scaled on the cut.
#[cold]
fn cut_euler_poly(a: f64, b: f64, c: f64, x: f64, d: f64, neg_int: bool) -> Option<f64> {
    // At a pole of c, dispatch preserves the original terminating polynomial.
    if is_nonpos_int(c) {
        return None;
    }
    let (p, q) = (Dd::new(c) - a, Dd::new(c) - b);
    let ends = |p: Dd, b: f64| p.hi <= 0.0 && p.is_integer() && b.fract() == 0.0;
    let power = if ends(p, b) {
        p - b
    } else if ends(q, a) {
        q - a
    } else {
        return None;
    };
    let poly = hyp2f1_poly_dd(p, q, c, x)?;
    let ln_p = power * ln_dd(Dd::new(x) - 1.0);
    let (y, err) = poly.mul_exp(ln_p).to_f64();
    // An overflowed product keeps the original dispatch.
    if y.is_nan() {
        return None;
    }
    let y = neg_if_odd(power.hi, neg_if_odd(power.lo, y));
    if is_accurate(&(y, err)) {
        return Some(y);
    }
    // Compare a weaker bound with the legacy Euler result if dispatch would take it.
    if err < HYP2F1_LOST && d <= -1.0 && !neg_int && !loses_upper(a, b, c) {
        let call = Call::outermost(a, b, c, x);
        return Some(hyp2f1_euler(a, b, c, x, d, call, Some((y, err))));
    }
    None
}

/// `F(a, b; c; x)` by its power series or the series of the Pfaff transformations (DLMF 15.8.1)
fn euler_series(a: f64, b: f64, c: f64, x: f64, call: Call) -> Option<f64> {
    // Unlike in xsf (scipy/xsf#464), if c < 0 is more than `HYP2F1_EPS` from an integer, where this
    // transformation tends to overflow or cancel, and -2 <= x < 0, first try the series of the
    // Pfaff transformations (as for x < -2 in `hyp2f1_impl`)
    let away_from_pole = c < 0.0 && integer_distance(c) > HYP2F1_EPS;
    if away_from_pole && (-2.0..0.0).contains(&x) {
        // Unlike in xsf, try one direct Pfaff sum for modest parameters.
        // An exact complement avoids subtraction error in the terms.
        if !is_large(a, b, c) {
            let (upper, other) = if a >= b { (a, b) } else { (b, a) };
            let (complement, rounding) = two_sum(c, -other);
            // Two positive uppers can give a long, sensitive tail past the pole in c + k.
            let positive_uppers = upper > 0.0 && complement > 0.0;
            if rounding == 0.0
                && !positive_uppers
                && !hys2f1_large_upper(upper, c)
                && !hys2f1_large_upper(complement, c)
                && (is_nonpos_int(complement) || !near_neg_int(complement))
            {
                let (y, loss, _) = hys2f1_series(upper, complement, c, x / (x - 1.0));
                if loss < HYP2F1_SERIES_MAX_LOSS {
                    let y = (1.0 - x).powf(-upper) * y;
                    if y.is_normal() {
                        return Some(y);
                    }
                }
            }
        }
        let (y, err) = if x < -0.5 {
            let (y, _, err) = hyt2f1(a, b, c, x);
            (y, err)
        } else {
            hys2f1_pfaff(a, b, c, x)
        };
        if err < HYP2F1_ETHRESH {
            return Some(y);
        }
    }
    // Unlike in xsf (scipy/xsf#464), if 0 < x < 1, first try the power series (see
    // `hys2f1_min`) for such a c < 0, or for c > 0 if the series of this transformation is
    // estimated to lose precision
    if !(x > 0.0 && x < 1.0) {
        return None;
    }
    let (u, v) = (c - a, c - b);
    // Unlike in xsf, first sum the power series if min(a, b) < 0 < c, as the series of this
    // transformation then alternates for more terms, which cancel. Not if that series (nearly)
    // ends, or near x = 1, where the power series is long.
    let ends = near_neg_int(c - a.max(b));
    if c > 0.0 && a.min(b) < 0.0 && !ends && x <= HYP2F1_RECUR_NEAR1 {
        let (y, loss, _) = sum_2f1::<false>(a, b, c, x, true);
        if loss < HYP2F1_RECIP_MAX_ERR {
            return Some(y);
        }
    }
    let trial = (c > 0.0).then(|| hys2f1(u, v, c, x));
    // Unlike in xsf, keep an accurate trial instead of summing it again in the Euler child, but not
    // for `regime_recur`, where the child may use `hyp2f1_recur`.
    if let Some((y, loss, err)) = trial
        && loss < HYP2F1_ETHRESH
        && err < HYP2F1_ETHRESH
        && !call.regime_recur
    {
        return Some((1.0 - x).powf(c - a - b) * y).filter(|y| y.is_normal());
    }
    if away_from_pole || trial.is_some_and(|(_, loss, _)| loss >= HYP2F1_ETHRESH) {
        let (y, err) = hys2f1_min(a, b, c, x);
        // for c > 0, also keep it if it didn't fail (estimate 1) and its estimate is smaller
        // than that of `hyt2f1` for the Euler child; not compared if c - (c - a) or c - (c - b)
        // is `near_neg_int`
        let euler_worse = || {
            c > 0.0
                && err < 1.0
                && ![c - u, c - v].into_iter().any(near_neg_int)
                && err < hyt2f1(u, v, c, x).1
        };
        if err < HYP2F1_ETHRESH || euler_worse() {
            return Some(check_direct(a, b, c, x, y, err).map_or(y, |series| series.0));
        }
    }
    None
}

/// The Euler transformation `(1 - x)^d F(c - a, c - b; c; x)` with `d = c - a - b` (DLMF 15.8.1)
fn hyp2f1_euler(
    a: f64,
    b: f64,
    c: f64,
    x: f64,
    d: f64,
    call: Call,
    saved: Option<(f64, f64)>,
) -> f64 {
    if let Some(y) = euler_series(a, b, c, x, call) {
        return y;
    }

    let s = 1.0 - x;
    let p = s.powf(d);
    let y = hyp2f1_impl(c - a, c - b, c, x, call.child());
    // Unlike in xsf, for a tiny `c` and a non-finite `y`, multiply its scaled value by `s^d`, as
    // their product can still be finite. Only if `|s^d y|` is at least `1 / HYP2F1_ETHRESH`: the
    // rounding of `c - a` and `c - b` (e.g. to a negative integer, where `y` is a polynomial) loses
    // a part of the result that isn't proportional to `1 / c`.
    let tiny_c = c.abs() < HYP2F1_EPS;
    let c_dd = Dd::new(c);
    // `s^d y` if accurate (in double-double, as a large `d` amplifies the rounding of `d` and `s`)
    let times_p = |y: Scaled| {
        let ln_p = (c_dd - a - b) * ln_dd(Dd::ONE - x);
        Some(y.mul_exp(ln_p).to_f64())
            .filter(is_accurate)
            .map(|(y, _)| y)
    };
    let rescale = |y: Scaled| times_p(y).filter(|y| y.abs() * HYP2F1_ETHRESH >= 1.0);
    if tiny_c
        && y.is_infinite()
        && let Some(y) = recur_first(c - a, c - b, c, x, call, false).and_then(rescale)
    {
        return y;
    }
    // Unlike in xsf, if the saved recurrence was inaccurate, also try `s^d y` by `hyp2f1_recur`
    // with `c - a` and `c - b` in double-double for x < -1 and `c` within `HYP2F1_EULER_NEAR_POLE`
    // of a pole of `1 / (c)_k`, so close that the rounding of `c` over its distance to it exceeds
    // `HYP2F1_ETHRESH`, if the rounding of these can dominate the error of `y`, or if `y` isn't
    // finite. Its steps aren't symmetric under this transformation, so they can be accurate where
    // those for `F(a, b; c; x)` aren't.
    let sensitive =
        c < 0.0 && integer_distance(c) <= HYP2F1_EULER_NEAR_POLE && roundoff_near_int(c);
    let rounds = || [a, b].into_iter().any(|t| two_sum(c, -t).1 != 0.0);
    if saved.is_some()
        && x < -1.0
        && sensitive
        && (rounds() || !y.is_finite())
        && let Some(y) = hyp2f1_recur(c_dd - a, c_dd - b, c_dd, x).and_then(times_p)
    {
        return y;
    }
    let mut euler = p * y;
    if !p.is_normal() {
        // Unlike in xsf (scipy/xsf#471), split `s^d` in two if s > 0 and `y` is normal, as
        // their product can still be normal (e.g. for x << -1, where `y` is huge)
        if s > 0.0 && y.is_normal() {
            let h = s.powf(d / 2.0);
            euler = h * y * h;
        } else if x < 0.0 && x / (x - 1.0) < 1.0 {
            // Unlike in xsf (scipy/xsf#471), else for x < 0 try the Pfaff series (as for x < -2 in
            // `hyp2f1_impl`) and keep a normal result; not if their argument x / (x - 1) rounds to
            // 1, which their error estimate misses
            let (y1, e1) = hys2f1_pfaff(a, b, c, x);
            if e1 < HYP2F1_ETHRESH && y1.is_normal() {
                return y1;
            }
        }
    }
    let euler = prefer_recur(euler, saved);
    // Unlike in xsf, for a tiny `c` if neither `y` nor `euler` is finite, the polynomial (last,
    // as the paths above can be more accurate)
    let rescue = tiny_c && !y.is_finite() && !euler.is_finite();
    if rescue && let Some(value) = hyp2f1_poly_dd(c - a, c - b, c, x).and_then(rescale) {
        value
    } else {
        euler
    }
}

/// Apply the gamma coefficients to the inner values multiplied by their powers of `-x`.
#[inline]
fn weight_reciprocal_terms(
    a: f64,
    b: f64,
    c: f64,
    e: f64,
    p: f64,
    q: f64,
    inv_gamma: impl Fn(f64) -> f64,
) -> (f64, f64) {
    // Both inner series use the same rounded `b - a` as the gamma factors.
    let gamma_c = gamma(c);
    let coeff_a = gamma_c * gamma(e) * (rgamma(b) * inv_gamma(a));
    let coeff_b = gamma_c * gamma(-e) * (rgamma(a) * inv_gamma(b));
    (coeff_a * p, coeff_b * q)
}

#[inline]
fn try_reciprocal_recur(a: f64, b: f64, c: f64, x: f64) -> Option<f64> {
    hyp2f1_recur(a, b, c, x)
        .map(Scaled::to_f64)
        .filter(is_accurate)
        .map(|(y, _)| y)
}

// Sum each short series with a first-order estimate of roundoff and truncation.
fn short_series(a: f64, b: Dd, c: Dd, z: f64) -> Option<(Dd, f64)> {
    let (mut p, mut q, mut r) = (a, b.hi, c.hi);
    let (mut sum, mut term, mut correction, mut error) = (1.0, 1.0, 0.0, 0.0);
    for m in (1..=HYP2F1_MAXITER as u32).map(f64::from) {
        term *= p * q * z / (r * m);
        (sum, correction) = two_sum(sum, term + correction);
        // Eleven roundings per step including 1/x, plus the addition of the correction.
        error += (11.0 * m + 1.0) * MACHEP * term.abs();
        (p, q, r) = (a + m, (b.hi + m) + b.lo, (c.hi + m) + c.lo);
        // Past the sign changes, the two positive ratio factors tend monotonically to 1.
        if term.abs() <= MACHEP * sum.abs()
            && p.min(q).min(r) > 0.0
            && z.abs() * (p / (m + 1.0)).max(1.0) * (q / r).max(1.0) < 0.5
        {
            return Some((Dd::new(sum) + correction, (error + term.abs()) / sum.abs()));
        }
    }
    None
}

#[cold]
fn hyp2f1_short_reciprocal(a: f64, b: f64, c: f64, x: f64) -> Option<f64> {
    let (e, ca, cb) = (Dd::new(b) - a, Dd::new(c) - a, Dd::new(c) - b);
    if near_int(e.hi) {
        return None;
    }
    let z = 1.0 / x;
    let inner = |a, c: Dd, gap: Dd| short_series(a, Dd::ONE - c, Dd::ONE - gap, z);
    let ((p, ep), (q, eq)) = (inner(a, ca, e)?, inner(b, cb, -e)?);
    let px = p.hi * (-x).powf(-a);
    let qx = q.hi * (-x).powf(-b);
    let (u, v) = weight_reciprocal_terms(a, b, c, e.hi, px, qx, |t| rgamma(c - t));
    // For |t| < 20, reflection and recurrence give |ψ(t)| ≤ 4 + 1/distance to a pole.
    let shift = |t: Dd| {
        let lo = t.lo.abs();
        let distance = (t.hi - t.hi.round().min(0.0)).abs() - lo;
        if lo == 0.0 {
            0.0
        } else {
            lo * (4.0 + 1.0 / distance.max(0.0))
        }
    };
    let common = 3.0 * GAMMA_PEAK_ERR + 7.0 * MACHEP;
    let sum = u + v;
    let shift_err = (shift(e) + shift(ca)) * u.abs() + (shift(-e) + shift(cb)) * v.abs();
    let err = (ep + common) * u.abs() + (eq + common) * v.abs() + shift_err;
    if sum.is_normal()
        && shift_err <= GAMMA_PEAK_ERR * sum.abs()
        && err < (HYP2F1_SHORT_RECIP_MAX_ERR - GAMMA_PEAK_ERR) * sum.abs()
    {
        return Some(sum);
    }
    // Retry the coefficients with Stirling's formula and unscaled rising factorials.
    // The rising products shift g to Stirling's range and carry the signs of Gamma.
    let log_x = ln_dd(-x);
    let lifted = |g: Dd| {
        let n = (LGAM_STIRLING_MIN - g.hi).floor() as u32 + 1;
        let product = (0..n).fold(Dd::ONE, |r, k| r * (g + f64::from(k)));
        (ln_gamma_stirling(g + f64::from(n)), product)
    };
    let coefficient = |a: f64, b, g, ch| {
        let (lg, pg) = lifted(g);
        let (lb, pb) = lifted(Dd::new(b));
        let (lh, ph) = lifted(ch);
        (lg - lb - lh - log_x * a).exp() * (pb * ph / pg)
    };
    let (uc, vc) = (coefficient(a, b, e, ca), coefficient(b, a, -e, cb));
    let sum = uc * p + vc * q;
    let err = (ep + MACHEP) * (uc.hi * p.hi).abs() + (eq + MACHEP) * (vc.hi * q.hi).abs();
    let y = f64::from(sum * gamma(c));
    (err < (HYP2F1_SHORT_RETRY_MAX_ERR - GAMMA_PEAK_ERR - MACHEP) * sum.hi.abs() && y.is_normal())
        .then_some(y)
}

/// The two-term 1/x transformation (DLMF 15.8.2).
fn hyp2f1_reciprocal(a: f64, b: f64, c: f64, x: f64, call: Call, saved: Option<(f64, f64)>) -> f64 {
    // Unlike in xsf (scipy/xsf#465), also sum the series of the Pfaff transformations as for
    // x < -1, since the inner functions of the 1/x transformation can be inaccurate
    let (pfaff, pfaff_err) = hys2f1_pfaff(a, b, c, x);
    let pfaff_ok = pfaff_err < HYP2F1_ETHRESH;
    // The rounding of `t` relative to its distance to the nearest pole of `Gamma(t)`. Unlike in
    // xsf, at a pole of `Gamma(c - a)` or `Gamma(c - b)`, keep the series if it is accurate.
    let distance = |t: f64| (t - t.round().min(0.0)).abs();
    let pole = |t: f64| MACHEP * (t / distance(t)).abs();
    let (pa, pb) = (pole(c - a), pole(c - b));

    /* This transform has a pole for b-a integer, and
     * may produce large cancellation errors for |1/x| close 1
     */
    // Unlike in xsf, round `b - a` only once, since the poles of `Gamma(b - a)` and
    // `Gamma(a - b)` only cancel those of `p` and `q` at the same `b - a`
    let e = b - a;
    // Unlike in xsf, keep an accurate Pfaff sum near a = b when the opposite poles of Gamma(±e)
    // suggest a cancellation error above the replacement threshold. Near a zero of a reciprocal
    // gamma factor, estimate this as MACHEP * distance / |e|.
    let far = x <= 1.0 - 1.0 / HYP2F1_RECUR_TOL;
    let threshold = pfaff_err.min(HYP2F1_RECIP_MAX_ERR);
    let cancels = || {
        !far && e.abs() <= HYP2F1_RECUR_NEAR_INT
            && [a, b, c - a, c - b]
                .into_iter()
                .all(|t| threshold * e.abs() <= MACHEP * distance(t))
    };
    if pfaff_ok && (!(pa + pb).is_finite() || cancels()) {
        return pfaff;
    }

    // Unlike in xsf, near an integer `b - a`, where `u` and `v` below can cancel, first
    // try `hyp2f1_recur` (as for `near_log`), unless `recur_first` gave a result or the
    // series is accurate
    if saved.is_none()
        && near_int(e)
        && !pfaff_ok
        && let Some(y) = try_reciprocal_recur(a, b, c, x)
    {
        return y;
    }

    // Unlike in xsf, if the series is accurate, the inner functions are by `hyt2f1`,
    // for its error estimate
    let inner = |a, b, c| {
        if pfaff_ok {
            let (y, _, err) = hyt2f1(a, b, c, 1.0 / x);
            (y, err)
        } else {
            (hyp2f1_impl(a, b, c, 1.0 / x, call.child()), f64::NAN)
        }
    };
    let (p, ep) = inner(a, 1.0 - c + a, 1.0 - e);
    let (q, eq) = inner(b, 1.0 - c + b, 1.0 + e);
    let p = p * (-x).powf(-a);
    let q = q * (-x).powf(-b);
    let (u, v) = weight_reciprocal_terms(a, b, c, e, p, q, |t| rgamma(c - t));

    // Unlike in xsf, keep the series if its error estimate is smaller than the cancellation of
    // `u + v`, or if it is accurate, unless a heuristic error estimate of `u + v` is smaller and
    // below `HYP2F1_RECIP_MAX_ERR`, and `p`, `q` and the sum are normal (the estimate misses the
    // rounding of a subnormal).
    //
    // That adds, for `p` and `q` by their share of the sum, their error estimates and the rounding
    // of `b - a` and of `c - a` or `c - b`, each as in `pole`.
    let sum = u + v;
    let canc = MACHEP * u.abs().max(v.abs()) / sum.abs();
    let weigh = |t: f64, err: f64| (t / sum).abs() * (err + pole(-e.abs()));
    let full = canc + weigh(u, ep + pa) + weigh(v, eq + pb);
    let normal = [p, q, sum].into_iter().all(f64::is_normal);
    if pfaff_err < canc || pfaff_ok && !(normal && full < threshold) {
        // Unlike in xsf, check the selected Pfaff sum by scaled 1/x when a tiny
        // upper can hide the tail near the endpoint.
        let suspect = far
            && a.abs().min(b.abs()) < HYP2F1_EPS
            && (!sum.is_finite() || less_accurate(pfaff, sum, HYP2F1_RECIP_MAX_ERR));
        let scaled = suspect
            .then(|| hyp2f1_recur(a, b, c, x))
            .flatten()
            .map(Scaled::to_f64)
            .filter(is_accurate);
        return match scaled {
            Some((y, _)) if y.is_infinite() => y,
            _ => prefer_recur(pfaff, scaled),
        };
    }
    prefer_recur(sum, saved)
}

/// Confirm the Pfaff distance and Euler excess after the cheap checks in `hyp2f1_impl`.
/// Preserve exact Euler terminations where possible.
/// Returning `None` resumes the normal transformation dispatch.
#[cold]
#[inline(never)]
fn hyp2f1_rounded_pfaff(
    a: f64,
    b: f64,
    c: f64,
    x: f64,
    call: Call,
    saved: Option<(f64, f64)>,
    rounding: f64,
) -> Option<f64> {
    let s = 1.0 - x;
    // Allow rounding in s and the product when checking the endpoint distance.
    let distance_err = ((1.0 - x / (x - 1.0)) * s - 1.0).abs();
    if !(distance_err > f64::EPSILON && ((Dd::new(c) - a - b) + 1.0).hi.abs() <= rounding) {
        return None;
    }
    // Unlike in xsf, factor the degree-one Euler reduction before evaluating it.
    for (u, v) in [(a, b), (b, a)] {
        if two_sum(c, -u) == (-1.0, 0.0) {
            let correction = (v / c) * (x / s);
            // Keep 1 + correction at least half the magnitude of its largest term.
            if correction.abs() <= 0.5 {
                return Some(s.powf(-v) * (1.0 + correction));
            }
        }
    }
    // Keep other exactly terminating Euler reductions when already selected.
    if c - a - b <= -1.0 && !loses_upper(a, b, c) && (euler_ends(c, a) || euler_ends(c, b)) {
        return None;
    }

    // Unlike in xsf, skip the Pfaff series if its distance to the endpoint is rounded.
    let allow_unscaled = s > HYP2F1_ETHRESH / f64::EPSILON && distance_err > HYP2F1_ETHRESH;
    let y = hyp2f1_reciprocal_without_pfaff(a, b, c, x, call, saved, allow_unscaled);
    (!y.is_nan()).then_some(y)
}

#[cold]
#[inline(never)]
fn hyp2f1_reciprocal_without_pfaff(
    a: f64,
    b: f64,
    c: f64,
    x: f64,
    call: Call,
    saved: Option<(f64, f64)>,
    allow_unscaled: bool,
) -> f64 {
    let e = b - a;
    // Unlike in xsf, prefer the scaled 1/x connection with compensated parameters.
    let scaled = saved.or_else(|| hyp2f1_recur(a, b, c, x).map(Scaled::to_f64));
    let accurate = |&(_, err): &(f64, f64)| {
        err <= HYP2F1_RECIP_MAX_ERR || err <= HYP2F1_RECUR_TOL && near_int(e)
    };
    if let Some((y, _)) = scaled.filter(accurate) {
        return y;
    }
    // The unscaled error estimate omits the inner-series error, so resume the normal dispatch
    // unless the Pfaff endpoint distance is lost to rounding.
    if !allow_unscaled {
        return f64::NAN;
    }
    let p = hyp2f1_impl(a, 1.0 - c + a, 1.0 - e, 1.0 / x, call.child());
    let q = hyp2f1_impl(b, 1.0 - c + b, 1.0 + e, 1.0 / x, call.child());
    let p = p * (-x).powf(-a);
    let q = q * (-x).powf(-b);
    let inv_gamma = |t: f64| {
        let (hi, lo) = two_sum(c, -t);
        // Unlike in xsf, preserve the distance to the pole using the gamma recurrence.
        if lo != 0.0 && hi.round() == -1.0 {
            hi * ((hi + 1.0) + lo) * rgamma(hi + 2.0)
        } else {
            rgamma(hi)
        }
    };
    let (u, v) = weight_reciprocal_terms(a, b, c, e, p, q, inv_gamma);
    let sum = u + v;
    // Unlike in xsf, allow the recurrence tolerance if the unscaled sum is out of range.
    if !sum.is_normal() {
        return scaled.filter(is_accurate).map_or(f64::NAN, |(y, _)| y);
    }
    // Unlike in xsf, count errors from the three unshared gamma factors and the products.
    let canc = MACHEP * u.abs().max(v.abs()) / sum.abs();
    let coeff_err = (3.0 * GAMMA_PEAK_ERR + 4.0 * MACHEP) * ((u / sum).abs() + (v / sum).abs());
    if canc + coeff_err >= HYP2F1_RECIP_MAX_ERR {
        return f64::NAN;
    }
    prefer_recur(sum, saved)
}

/// F(a, b; c; x) for x < 0 as (1 - b x / c)^-a G(1), if the terms of the Taylor series of G
/// provably halve, where
///
/// G(t) = (1 - b w t)^-a F(a, b; c; -c w t / (1 - b w t)), w = -x / (c - b x).
///
/// By DLMF 15.10.1, with A = `slope` and B = `spread`,
///
/// t (1 - A t - B t^2) G'' + (c - (a + 1) (A t + 2 B t^2)) G' - a (a + 1) B t G = 0.
fn centered_series(a: f64, b: f64, c: f64, x: f64) -> Option<f64> {
    // 6 (N + 1) 2^-N < MACHEP (see the error bound below); c + k is exact enough for c < 1 / eps.
    const N: i32 = 64;
    let n = f64::from(N);
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    if !(a > 0.0 && b <= 1.0 / f64::EPSILON && (n..=1.0 / f64::EPSILON).contains(&c)) {
        return None;
    }
    let w = -x / (c - b * x);
    let slope = (2.0 * b - c) * w;
    let spread = (c - b) * w * (b * w);
    // bound / c is at least 2 |p| + 4 |q| for each term_(k+1) = p term_k + q term_(k-1), so if it's
    // at most 1, |term_k| <= 2^-k for k <= N + 1.
    let bound = 2.0 * (n + a) * slope.abs() + 4.0 * (n + 2.0 * a + a * a / 2.0) * spread.abs();
    if !(bound <= c) {
        return None;
    }

    // |error| <= max |error'| <= 2 max |residual| / c <= 6 (k + 1) max(|term_k|, |term_(k+1)|) on
    // [0, 1], also where the series diverges.
    let (mut prev, mut term, mut sum) = (1.0, 0.0, Dd::ONE);
    for k in (1..=N).map(f64::from) {
        let next =
            (a + k) * (k * slope * term + (a + (k - 1.0)) * spread * prev) / ((k + 1.0) * (c + k));
        sum = sum + term;
        if term.abs().max(next.abs()) <= pow2(-N) {
            break;
        }
        (prev, term) = (term, next);
    }
    Some(exp_rounded_times(-a * ln_dd(Dd::ONE - Dd::new(b) * x / c), sum))
}

/// `F(a, b; c; x)` for x < 0 by a Pfaff series (DLMF 15.8.1), or `None` if it loses digits
#[cold]
fn pfaff_dd(a: f64, b: f64, c: f64, x: f64) -> Option<f64> {
    // The power parameter u and the other upper v satisfy u >= v > 0, or u <= 0 and u <= v.
    let (low, high) = (a.min(b), a.max(b));
    let (u, v) = if low > 0.0 { (high, low) } else { (low, high) };
    let s = Dd::ONE - x;
    // For k >= start (with k + c >= v), the term ratios are at most `1 - 1 / bound`.
    let (start, bound) = if u > 0.0 {
        let p = if c > u { u * ((c - v) / c) } else { u - v };
        ((-2.0 * x * (p - 1.0)).max(v - c), 2.0 * s.hi)
    } else {
        let floor = if v < 0.0 {
            v * (c - u) / (1.0 + (v - u))
        } else {
            v
        };
        ((-u).max(floor - c), s.hi)
    };
    if start >= HYP2F1_MAXITER as f64 {
        return None;
    }
    let w = Dd::new(-x).quick_div(s);
    let r = Dd::new(c) - v;
    let (mut t, mut sum, mut lost) = (Dd::ONE, Dd::ONE, 0.0);
    let mut indices = (0..HYP2F1_MAXITER as u32).map(f64::from);
    for k in &mut indices {
        let num = w * ((Dd::new(u) + k) * (r + k));
        t = t * num.quick_div((Dd::new(c) + k) * (k + 1.0));
        sum = sum + t;
        if u > 0.0 && !sum.is_finite() {
            return None;
        }
        // (NaN if a term overflows)
        lost += 16.0 * DD_ROUNDING * (k + 1.0) * t.hi.abs();
        // Heuristic margin of 16 roundings per term, weighted by sum j q^j <= 1/(1 - q)^2.
        if k + 1.0 >= start && t.hi.abs() * (16.0 * bound * bound) < sum.hi.abs() {
            break;
        }
    }
    let (mut term, mut tail) = (t.hi, 0.0);
    for k in indices {
        term *= (u + k) * (r.hi + k) * w.hi / ((c + k) * (k + 1.0));
        tail += term;
        if term.abs() * bound <= MACHEP * tail.abs() {
            break;
        }
    }
    let y = sum + tail;
    // At the iteration limit the geometric remainder need only be small relative to y.
    let settled = term.abs() * bound <= MACHEP * y.hi.abs();
    if !(settled && lost <= HYP2F1_SERIES_MAX_LOSS * y.hi.abs()) {
        return None;
    }
    let power = s.hi.powf(-u);
    if y.is_finite() && !power.is_normal() {
        return Some(exp_rounded_times(ln_dd(s) * -u, y));
    }
    // Correct the power for rounding in 1 - x.
    Some(((y - u * (s.lo / s.hi) * y.hi) * power).hi)
}

/// Whether c > 0 and the power series, or for d = c - a - b <= -1 that of the Euler transformation,
/// needs no recurrence and likely ends within 256 terms, as they decay like n^(-|d| - 1) x^n
fn ends_early(a: f64, b: f64, c: f64, x: f64, d: f64) -> bool {
    let (u, v) = if d <= -1.0 { (c - a, c - b) } else { (a, b) };
    let upper = if u.abs() > v.abs() { u } else { v };
    let bits = 8.0 * (d.abs() + 1.0) + 256.0 * (1.0 - x) / LN_2;
    c > 0.0 && !recurrence_eligible(upper, c, false) && bits > f64::from(f64::MANTISSA_DIGITS)
}

/// The 1 - x connection if it is accurate, unless a polynomial or a short series is faster. The
/// latter not for c near a or b, as `hyp2f1_impl` can round these to c.
fn connection_near_one(a: f64, b: f64, c: f64, x: f64, d: f64) -> Option<f64> {
    let polynomial = [a, b, c - a, c - b].into_iter().any(is_nonpos_int);
    let rounds = near(a, c) || near(b, c);
    if polynomial || !rounds && ends_early(a, b, c, x, d) {
        return None;
    }
    let (y, err) = hyp2f1_real_connection(a, b, c, x)?;
    (err <= HYP2F1_EPS).then_some(y)
}

/// `hyp2f1` for the `call`, bypassing its special cases at x = 1 (but not the Gauss sum there)
fn hyp2f1_impl(a: f64, b: f64, c: f64, x: f64, call: Call) -> f64 {
    let Call { outer, .. } = call;

    let ax = x.abs();
    let s = 1.0 - x;
    let ia = a.round(); /* nearest integer to a */
    let ib = b.round();

    if x == 0.0 {
        return 1.0;
    }

    let d = euler_excess(a, b, c, x);
    let id = d.round(); /* nearest integer to d */
    if let Some(y) = special_value(a, b, c, x, call) {
        return y;
    }
    // Unlike in xsf, certify overflow with Jensen's bound when max(|a|, |b|) > i32::MAX, where
    // the general path can return NaN.
    if outer && a.abs().max(b.abs()) > I32_MAX {
        let (p, q) = if a.abs() >= b.abs() { (a, b) } else { (b, a) };
        if jensen_overflows(p, q, c, x) {
            return f64::INFINITY;
        }
    }

    let neg @ [neg_int_a, neg_int_b] = [near_neg_int(a), near_neg_int(b)];

    // Unlike in xsf, the limit at x = -inf of the 1/x transformation (DLMF 15.8.2, 15.8.8), as the
    // paths below can give `0 * inf` there: 0 if a, b > 0, else inf with the sign of the leading
    // asymptotic coefficient, unless `gammasgn` is NaN at a rounded parameter. Not for a
    // polynomial or a pole of c.
    if x == f64::NEG_INFINITY
        && [a, b, c].into_iter().all(f64::is_finite)
        && !(neg_int_a || neg_int_b || is_nonpos_int(c))
    {
        let m = a.min(b);
        if m > 0.0 {
            return 0.0;
        }
        let sign = gammasgn(c) * gammasgn(a.max(b)) * gammasgn(c - m);
        if !sign.is_nan() {
            return f64::INFINITY * sign;
        }
    }

    // Unlike in xsf, try the expansion about b/c before the 1/x transformation.
    if outer
        && (-HYP2F1_SCALE..-1.0).contains(&x)
        && let Some(y) = centered_series(a, b, c, x)
    {
        return y;
    }

    // Unlike in xsf, near integer gaps use one of two series, except for the (faster) polynomials
    // and with room for c and 1/c. The second is Pfaff's in DD, using the larger upper as the power
    // parameter so c - v stays positive (DLMF 15.8.1). Heuristically budget s terms per natural log
    // unit of decay. If x is far from 0, the logarithmic one in 1/(1 - x) is much shorter
    // (DLMF 15.8.9), so that comes first, with a stricter error bound if the other can replace it.
    let (v, u) = (a.min(b), a.max(b));
    let gap = Dd::new(c) - u;
    if outer
        && x < -1.0
        && v > 0.0
        && c > v
        && near_int(b - a)
        && !(gap <= 0.0 && gap.is_integer())
        && (1.0 / HYP2F1_SCALE..=HYP2F1_SCALE).contains(&c)
    {
        let pfaff = call.regime_recur && s * -MACHEP.ln() < HYP2F1_MAXITER as f64;
        let tol = if pfaff {
            HYP2F1_RECIP_MAX_ERR
        } else {
            HYP2F1_ETHRESH
        };
        let y = near_log(a, b, c, x)
            .then(|| hyp2f1_recip_log(v, u, c, x, tol))
            .flatten()
            .or_else(|| pfaff.then(|| pfaff_dd(a, b, c, x)).flatten());
        if let Some(y) = y {
            return y;
        }
    }

    // Unlike in xsf, first try `hyp2f1_recur` (see `recur_first`), and keep an inaccurate result
    // for `prefer_recur`
    let saved = recur_first(a, b, c, x, call, outer).map(Scaled::to_f64);
    if let Some((y, _)) = saved.filter(is_accurate) {
        return y;
    }
    // Unlike in xsf, after rejecting a recurrence result near integral gaps, lower c in
    // double-double on the Pfaff series (DLMF 15.8.1).
    // Leave room for 1/c and skip results too small to resolve the Pfaff tolerance.
    if outer
        && x < -1.0
        && c >= 1.0 / HYP2F1_SCALE
        && saved.is_some_and(|(y, _)| y * HYP2F1_SERIES_MAX_LOSS != 0.0)
        && near_int(b - a)
    {
        let (p, c) = (Dd::new(a.max(b)), Dd::new(c));
        let n = v - c;
        let s = Dd::ONE - x;
        if (Dd::ONE..Dd::new(HYP2F1_MAXITER as f64)).contains(&n)
            && let Some((y, err)) = jacobi_pfaff_dd(n, p, c, p - v, Dd::new(-x) / s)
            && err <= HYP2F1_RECUR_TOL
        {
            return exp_rounded_times(-p * ln_dd(s), y);
        }
    }
    // Unlike in xsf, try the Pfaff series (DLMF 15.8.1) if c minus the upper parameter `u`
    // nearest to c is exact, the other isn't a polynomial degree, and the first 53 term ratios are
    // at most 1/4 (so it is about 1)
    let (u, v) = if (c - a).abs() <= (c - b).abs() {
        (a, b)
    } else {
        (b, a)
    };
    let (p, w) = (c - u, x / (x - 1.0));
    if outer
        && x < 1.0
        // (so that `(c + k) (k + 1)` stays finite)
        && (HYP2F1_RECUR_MIN..=f64::MAX / (2 * (HYP2F1_MAXITER + 1)) as f64).contains(&c)
        && (c / 2.0..=2.0 * c).contains(&u)
        && !near_neg_int(v)
        && 4.0 * v.abs().max(1.0) * (p.abs() + f64::from(f64::MANTISSA_DIGITS)) * w.abs() <= c
    {
        // (in double-double, as rounding the sum costs an ulp of the result; by the term ratios,
        // a term below 2^-106 bounds the rest)
        let w = Dd::new(x) / (Dd::new(x) - 1.0);
        let (mut t, mut sum, mut k) = (Dd::ONE, Dd::ONE, 0.0);
        while t.hi.abs() > MACHEP * MACHEP {
            t = t * w * ((Dd::new(v) + k) * (Dd::new(p) + k)) / ((Dd::new(c) + k) * (k + 1.0));
            sum = sum + t;
            k += 1.0;
        }
        return exp_rounded_times(ln_1mx(x) * -v, sum);
    }
    if outer
        && (neg_int_a || neg_int_b)
        && let Some(y) = terminating_euler(a, b, c, x)
    {
        return y;
    }

    // Unlike in xsf, the divergent 2F1 at x = 1 has the sign of its limit from below, that of
    // `Gamma(c) / (Gamma(a) Gamma(b))` (DLMF 15.4.21, 15.4.23). Also for c - a - b <= -1, where
    // the Euler transformation below is `inf * 0` if its gamma functions overflow.
    if d <= 0.0 && x == 1.0 && !(neg_int_a || neg_int_b) {
        // (+inf at a pole of `Gamma(c)`, as for x < 1)
        let pole = c <= 0.0 && near(c, c.round());
        let sign = gammasgn(a) * gammasgn(b) * gammasgn(c);
        return f64::INFINITY * if pole { 1.0 } else { sign }; // goto hypdiv
    }

    let ic = c.round(); /* nearest integer to c */
    // (whether a or b is an exact nonpositive integer above `ic`)
    let terminates_before_pole = || is_nonpos_int(a) && ia > ic || is_nonpos_int(b) && ib > ic;
    // Unlike in xsf, +inf at a pole of c (as below) for any finite x, where xsf can return -inf,
    // NaN or a finite value. Not for c = a or c = b (see above).
    let pole = c.is_finite() && is_nonpos_int(c) && !terminates_before_pole();
    if pole && a != c && b != c && x.is_finite() {
        return f64::INFINITY; // goto hypdiv
    }
    // Unlike in xsf, first try the 1 - x connection with c - a - b in double-double.
    if outer
        && (HYP2F1_RECUR_NEAR1..1.0).contains(&x)
        && let Some(y) = connection_near_one(a, b, c, x, d)
    {
        return y;
    }
    let c_near_pole = near_pole(c);
    // Unlike in xsf, try the terminating polynomial and recurrence before the series.
    if outer
        && x < -1.0
        && c_near_pole
        && terminates_before_pole()
        && a.abs().min(b.abs()) < HYP2F1_EPS
    {
        let accurate = |y: Option<Scaled>| y.map(Scaled::to_f64).filter(is_accurate);
        let poly = accurate(hyp2f1_poly_dd(a, b, c, x));
        // The polynomial already failed the same accuracy check used by hypok.
        return poly
            .or_else(|| accurate(hyp2f1_recur_impl(a, b, c, x, outer)))
            .map_or_else(|| hypok(a, b, c, x, false, saved, neg), |(y, _)| y);
    }
    // Unlike in xsf, if `near_pole_below_cut`, sum the power series (or for x < 0 that of the
    // Pfaff transformations, as it can stop early), or if inaccurate the retries in this branch,
    // else NaN for c `near_pole`: at c = -n + e its terms can jump by about `1 / e` at the term
    // n + 1, which the paths below miss. Not if a or b is an integer that terminates it before
    // that term, nor if x / (x - 1) rounds to 1 or exceeds it (x >= 1).
    if near_pole_below_cut(a, b, c) && !terminates_before_pole() && x / (x - 1.0) < 1.0 {
        let (y, err) = if x > 0.0 {
            hys2f1_min(a, b, c, x)
        } else {
            hys2f1_pfaff(a, b, c, x)
        };
        if err < HYP2F1_ETHRESH {
            return y;
        }
        let retry = || {
            // Unlike in xsf, also try the power series if `hys2f1_min` skips it, as a or b is near
            // a non-positive integer.
            if x > 0.0 && (neg_int_a || neg_int_b) {
                let (y, loss, _) = hys2f1_series(a, b, c, x);
                if loss < HYP2F1_ETHRESH {
                    return y;
                }
            }
            // Unlike in xsf, retry the connection when a near-pole series fails near d = -1.
            let rounded_upper = neg_int_a && a != ia || neg_int_b && b != ib;
            if outer
                && rounded_upper
                && (x > HYP2F1_RECUR_NEAR1 || x < -2.0)
                && ((Dd::new(c) - a - b) + 1.0).hi.abs() <= HYP2F1_EPS
            {
                return try_reciprocal_recur(a, b, c, x).unwrap_or(f64::NAN);
            }
            // Unlike in xsf, retry the exact terminating polynomial by `hypok_polynomial`. Bound
            // each sum by the power-series term limit.
            let short = |p, ip| p == ip && (-(HYP2F1_MAXITER as f64)..0.0).contains(&p);
            if outer && (short(a, ia) || short(b, ib)) {
                return hypok_polynomial(a, b, c, x, f64::NAN, neg, saved).unwrap_or(f64::NAN);
            }
            // Unlike in xsf, retry a failed near-pole series with the 1 - x or 1/x connection.
            // Their series (DLMF 15.8.4, 15.8.2) don't have the lower parameter c. Only if a, b,
            // c - a and c - b aren't near non-positive integers, and NaN unless the result is
            // normal, as their gamma functions can over- or underflow.
            if [a, b, c - a, c - b].into_iter().any(near_neg_int) {
                return f64::NAN;
            }
            let normal = |y: f64| if y.is_normal() { y } else { f64::NAN };
            if x > HYP2F1_RECUR_NEAR1 {
                let (y, _, err) = hyt2f1(a, b, c, x);
                // (and unless its error estimate leaves at least half of the digits)
                if err <= f64::EPSILON.sqrt() {
                    return normal(y);
                }
            }
            if x < -1.0 {
                let e = b - a;
                if integer_distance(e) > HYP2F1_EPS {
                    return normal(hyp2f1_reciprocal(a, b, c, x, call, saved));
                }
            }
            // Else NaN unless the checked `hyp2f1_recur` solver succeeds.
            try_reciprocal_recur(a, b, c, x).map_or(f64::NAN, normal)
        };
        let y = retry();
        if c_near_pole || !y.is_nan() {
            return y;
        }
    }

    if outer
        && x > 1.0
        && x.is_finite()
        && let Some(y) = cut_value(a, b, c, x, d, id, neg)
    {
        return y;
    }

    // Unlike in xsf (scipy/xsf#470), not if `c - a` or `c - b` rounds to `c`, where the Euler
    // transformation (DLMF 15.8.1) loses `a` or `b` and returns about 1, as its power factor
    // cancels `F(c, c - b; c; x) = (1 - x)^(b - c)` (DLMF 15.4.6). Only if c > 0, as for c < 0
    // the other paths can be less accurate (in the recurrence in `a`).
    let lost = loses_upper(a, b, c);
    // Unlike in xsf, prefer 1/x near d = -1 if rounding makes the Pfaff distance inaccurate.
    if id == -1.0 && x < -2.0 && a != b && !(neg_int_a || neg_int_b) {
        let rounding = f64::EPSILON * (a.abs() + b.abs() + c.abs());
        // Allow one more rounding bound here for the two subtractions in d.
        if (d + 1.0).abs() <= 2.0 * rounding
            && let Some(y) = hyp2f1_rounded_pfaff(a, b, c, x, call, saved, rounding)
        {
            return y;
        }
    }
    // Unlike in xsf, try an error-checked short 1/x connection before Euler for large negative x.
    if -1.0 / MACHEP < x
        && x < -10.0
        && outer
        && a.abs().max(b.abs()).max(c.abs()) < HYP2F1_RECUR_MIN
        && !(neg_int_a || neg_int_b)
        && a.abs().min(b.abs()) >= f64::EPSILON.sqrt()
        && c.abs() >= HYP2F1_EPS
        && (c > 0.0 || (c - ic).abs() > HYP2F1_EULER_NEAR_POLE)
        && (d + 1.0).abs() > HYP2F1_EPS
        && let Some(y) = hyp2f1_short_reciprocal(a, b, c, x)
    {
        return prefer_recur(y, saved);
    }
    if d <= -1.0 && !((d - id).abs() > HYP2F1_EPS && s < 0.0) && !(neg_int_a || neg_int_b || lost) {
        return hyp2f1_euler(a, b, c, x, d, call, saved);
    }
    if ax < 1.0 || x == -1.0 {
        let check_cancellation = |upper: f64, other, y: f64| {
            // Unlike in xsf, check the near-equality result against the terminating polynomial.
            if !outer || upper == c || !is_nonpos_int(other) {
                return y;
            }
            let nx = -other * ax;
            if c > -0.5 {
                // Each (upper+k)/(c+k) lies in (1/2, 3/2), so the small tail is below 2*nx.
                if nx < MACHEP / 4.0 {
                    return 1.0;
                }
                // For x < 0, ln(F) >= -other * ln(1 + ax * (1 - 2*HYP2F1_EPS)), which by concavity
                // is at least -other * (1 - 2*HYP2F1_EPS) * ln(1 + ax). Allow slack for rounding.
                if y.is_infinite()
                    && x < 0.0
                    && -other * (1.0 - 4.0 * HYP2F1_EPS) * ax.ln_1p()
                        > f64::from(f64::MAX_EXP) * LN_2
                {
                    return y;
                }
            }
            let better = |&(alt, err): &(f64, f64)| {
                if y.is_infinite() {
                    alt.abs() * (1.0 + 2.0 * err) < f64::MAX
                } else {
                    y.is_nan() || (y - alt).abs() > 2.0 * err * alt.abs()
                }
            };
            hyp2f1_poly_dd_with_tail::<true>(a, b, c, x)
                .map(Scaled::to_f64)
                .filter(is_accurate)
                .filter(better)
                .map_or(y, |(alt, _)| alt)
        };
        /* 2F1(a,b;b;x) = (1-x)**(-a) */
        if near(b, c) {
            /* b = c */
            // Unlike in xsf, skip the polynomial when b rounds to zero
            // goto hypdon
            let y = if neg_int_b && ib < 0.0 {
                hyp2f1_neg_c_equal_bc(a, b, x)
            } else {
                // Unlike in xsf, without rounding 1 - x first
                pow_1mx(x, -a) /* s to the -a power */
            };
            return check_cancellation(b, a, y);
        }
        if near(a, c) {
            /* a = c */
            // Unlike in xsf, without rounding 1 - x first
            // goto hypdon
            return check_cancellation(a, b, pow_1mx(x, -b)); /* s to the -b power */
        }
    }

    if c <= 0.0 && near(c, ic) {
        /* c is a negative integer */
        /* check if termination before explosion */
        if neg_int_a && ia > ic || neg_int_b && ib > ic {
            return hypok(a, b, c, x, outer, saved, neg);
        }
        // Unlike in xsf, the polynomial in scaled double-double for an integer a or b <= 0
        // (in the outermost call, as the calling transformations have their own fallbacks)
        let poly = outer.then(|| hyp2f1_poly_dd(a, b, c, x)).flatten();
        let poly = poly.map(Scaled::to_f64).filter(is_accurate);
        return poly.map_or(f64::INFINITY, |(y, _)| y); // else goto hypdiv
    }

    if neg_int_a || neg_int_b {
        /* function is a polynomial */
        return hypok(a, b, c, x, outer, saved, neg);
    }

    let abs_diff = (b - a).abs();
    let gap = integer_distance(abs_diff);
    // Unlike in xsf, sum Pfaff's series directly, with the more negative upper as the power
    // parameter, instead of seeding `hyp2f1ra`, whose recurrence amplifies the seed errors here.
    // The lower bound on c leaves room for the factor 1/c.
    //
    // Unlike in xsf, also use this sum where the opposite poles of Gamma(±(b - a)) can amplify
    // coefficient rounding beyond the 1/x budget and the Pfaff series converges quickly.
    let close = x < -2.0
        && x / (x - 1.0) < HYP2F1_RECUR_NEAR1
        && abs_diff * HYP2F1_RECIP_MAX_ERR < GAMMA_PEAK_ERR;
    let pfaff = x < -0.5 && (gap <= HYP2F1_EPS || close) && a < -2.0 && b < -2.0;
    if pfaff
        && outer
        && !call.regime_recur
        && c >= 1.0 / HYP2F1_SCALE
        && let Some(y) = pfaff_dd(a, b, c, x)
    {
        return y;
    } else if x < -2.0 && gap > HYP2F1_EPS {
        return hyp2f1_reciprocal(a, b, c, x, call, saved);
    } else if (-2.0..-1.0).contains(&x) && !call.regime_recur {
        // Unlike in xsf, let `hyt2f1` sum the Pfaff series, and check its error.
        return hypok(a, b, c, x, outer, saved, neg);
    } else if x < -1.0 || lost && near(x, -1.0) {
        // Unlike in xsf (scipy/xsf#470), also near x = -1 if `a` or `b` is lost (see above), as the
        // power series diverges there if c - a - b <= -1. The child call skips `hyp2f1_recur` where
        // x / (x - 1) rounds to >= 0.9, since its 1 - x transformation and combinations there are
        // those that it tried for x.
        let w = x / (x - 1.0);
        let child = Call {
            regime_recur: call.regime_recur && w < HYP2F1_RECUR_NEAR1,
            ..call.child()
        };
        let (u, v) = if a.abs() < b.abs() { (a, b) } else { (b, a) };
        return prefer_recur(s.powf(-u) * hyp2f1_impl(u, c - v, c, w, child), saved);
    }

    // Unlike in xsf, NaN instead of inf for x > 1 (x < -1 returned above), where 2F1 is
    // generally complex, as it jumps across its branch cut (DLMF 15.2.3). But inf as in xsf
    // where a, b, c - a or c - b is near a non-positive integer, where it is a polynomial
    // or one times a power of 1 - x (DLMF 15.8.1), which is real for an integer exponent,
    // and which the paths above can miss when its parameters round, e.g. `c - a - b` for
    // (24, c + 1, c, 1 + 2^-52) with c = -1024 + 2^-43; or where `a` or `b` is `lost`
    // (see above), e.g. for (24, c + 128, c, 1 + 2^-52) with c = 2^59.
    if ax > 1.0 {
        /* series diverges  */
        let inf = lost || [a, b, c - a, c - b].into_iter().any(near_neg_int);
        return if inf { f64::INFINITY } else { f64::NAN };
    }

    let euler_poly = [c - a, c - b].into_iter().any(|t| {
        let i = t.round(); /* nearest integer to c-a or c-b */
        i <= 0.0 && near(t, i)
    });

    /* Thanks to Christian Burger <BURGER@DMRHRZ11.HRZ.Uni-Marburg.DE>
     * for reporting a bug here.  */
    // Unlike in xsf, only at x = 1 itself: up to `HYP2F1_EPS` below it, 2F1 is finite
    // for d <= 0, and differs from its value at 1 by about `(1 - x)^min(d, 1)` (times
    // `ln(1 - x)` if d = 1) for d > 0, while the transformations of `hyt2f1` converge.
    if x == 1.0 {
        return if !euler_poly {
            hyp2f1_gauss(a, b, c) // goto hypdon
        } else if d >= 0.0 {
            hypf(a, b, c, x, d, saved)
        } else {
            f64::INFINITY // goto hypdiv
        };
    }

    if d < 0.0 {
        return hyp2f1_negative_excess(a, b, c, x, d, call, euler_poly);
    }
    if euler_poly {
        return hypf(a, b, c, x, d, saved); /* negative integer c-a or c-b */
    }
    hypok(a, b, c, x, outer, saved, neg)
}

/// Whether the Euler transformation loses an upper parameter for positive c
fn loses_upper(a: f64, b: f64, c: f64) -> bool {
    c > 0.0 && (c - a == c || c - b == c)
}

/// Gauss's sum at x = 1 (DLMF 15.4.20)
fn hyp2f1_gauss(a: f64, b: f64, c: f64) -> f64 {
    let d = c - a - b;
    let y = gamma(c) * gamma(d) * (rgamma(c - a) * rgamma(c - b));
    // Unlike in xsf, retry a non-normal product.
    if !y.is_normal() && d.is_finite() {
        let c_dd = Dd::new(c);
        return hyp2f1_series_at_1(a, b, c)
            .or_else(|| hyp2f1_gauss_dd(c, c_dd - a - b, [(c_dd - a, None), (c_dd - b, None)]))
            .unwrap_or(y);
    }
    y
}

/// `F(a, b; c; x)` with a negative excess `d = c - a - b`
fn hyp2f1_negative_excess(
    a: f64,
    b: f64,
    c: f64,
    x: f64,
    d: f64,
    call: Call,
    euler_poly: bool,
) -> f64 {
    /* Conditionally make d > 0 by recurrence on c
     * AMS55 #15.2.27
     */
    let s = 1.0 - x;
    /* Try the power series first */
    let (y, err, err_full) = hyt2f1(a, b, c, x);
    // Unlike in xsf, a negative integer c - a or c - b uses the polynomial transformation (as for
    // d >= 0) if its error estimate is smaller than that of `y` including the recurrence in `a`,
    // and it shows `y` to be less accurate: `err` misses that error, and the recurrence in `c`
    // below can lose all digits (e.g. across c = 0).
    if euler_poly && !(err_full < HYP2F1_ETHRESH) {
        let (f, _, f_full) = hys2f1(c - a, c - b, c, x);
        let z = s.powf(d) * f;
        if !(err_full <= f_full) && less_accurate(y, z, f_full) {
            return z;
        }
    }
    if err < HYP2F1_ETHRESH {
        return y; // goto hypdon
    }
    /* Apply the recurrence if power series fails */
    let aid = (2.0 - d.round()) as i32;
    let mut e = c + f64::from(aid);
    // Unlike in xsf (scipy/xsf#466, scipy/xsf#470), use Euler (DLMF 15.8.1), or Pfaff for x < 0.5
    // if its error estimate is smaller: for |e| >= 2^53, where the unit shifts can round and
    // recurse forever, or if `a` or `b` is lost in `c - a` or `c - b` (see above), as the
    // recurrence can then amplify the rounding of its starting values
    if e.abs() * MACHEP >= 1.0 || loses_upper(a, b, c) {
        let (z, err, _) = hyt2f1(c - a, c - b, c, x);
        return match (x < 0.5).then(|| hys2f1_pfaff(a, b, c, x)) {
            Some((y, pfaff_err)) if pfaff_err < err => y,
            _ => s.powf(d) * z,
        };
    }
    let mut d2 = hyp2f1_impl(a, b, e, x, call.child());
    let mut d1 = hyp2f1_impl(a, b, e + 1.0, x, call.child());
    let q = a + b + 1.0;
    // Unlike in xsf, propagate an estimate of the seeds' rounding, plus a local roundoff estimate
    // of each step, and return the finite trial if its error estimate is smaller.
    let (mut err2, mut err1) = (MACHEP * d2.abs(), MACHEP * d1.abs());
    // Unlike in xsf, `r` is `c` plus its offset, not `e - 1`, as the rounding of `c + aid` is
    // amplified where `r` is near zero.
    for i in (0..aid).rev() {
        let r = c + f64::from(i);
        let den = e * r * s;
        let k2 = e * (r - (2.0 * e - q) * x);
        let k1 = (e - a) * (e - b) * x;
        let (t2, t1) = (k2 * d2, k1 * d1);
        let next = (t2 + t1) / den;
        let roundoff = MACHEP * t2.abs() + MACHEP * t1.abs();
        let err = (k2.abs() * err2 + k1.abs() * err1 + roundoff) / den.abs();
        e = r;
        d1 = d2;
        d2 = next;
        (err1, err2) = (err2, err);
    }
    if y.is_finite() && err_full < err2 / d2.abs() {
        return y;
    }
    d2 // goto hypdon
}

// hypok:
/// `F(a, b; c; x)` from `hyt2f1`, or a more accurate alternative.
fn hypok(
    a: f64,
    b: f64,
    c: f64,
    x: f64,
    allow_retry: bool,
    saved: Option<(f64, f64)>,
    neg @ [neg_int_a, neg_int_b]: [bool; 2],
) -> f64 {
    let (y, err, err_full) = hyt2f1(a, b, c, x);
    let polynomial = neg_int_a || neg_int_b;

    let retry = allow_retry && saved.is_none();
    if allow_retry && polynomial {
        let (n, other) = polynomial_degree(a, b);
        // Unlike in xsf, retry by `hypok_polynomial` for low degrees or suspected loss, also with a
        // `saved` recurrence.
        if (!(y.is_finite() && err_full <= HYP2F1_ETHRESH)
            || n < HYP2F1_RECUR_MIN
            || x > 1.0 && err != err_full && cut_poly_retry(n, other, c, x, y, err_full))
            && let Some(alt) = hypok_polynomial(a, b, c, x, y, neg, saved)
        {
            return alt;
        }
    }

    // The estimate can be inf if it overflows or `y` is 0.
    let beyond_one = err_full > 1.0 && err_full.is_finite();
    // Near polynomial roots, a large relative error can still be small in absolute terms.
    let compare_absolute = polynomial && beyond_one;
    let abs_err = |(alt, bound): (f64, f64)| bound * alt.abs();
    // Unlike in xsf, consider a saved recurrence.
    if let Some(best @ (alt, bound)) = saved
        && (bound < HYP2F1_LOST || compare_absolute)
        && (if compare_absolute {
            abs_err(best) < abs_err((y, err_full))
        } else {
            !(err_full <= bound)
        } || less_accurate(y, alt, bound))
    {
        return alt;
    }

    // hypdon:
    // Unlike in xsf (scipy/xsf#371), NaN instead of a finite `y` if its error estimates
    // (without and with the recurrences in `a`) say that no digit is correct.
    //
    // Not 1 itself: a series that fails to converge is estimated as 1, while its value can
    // be accurate.
    let no_digit = |e| (HYP2F1_LOST..1.0).contains(&e);
    let wrong = beyond_one && !compare_absolute;
    let y = if y.is_finite() && (no_digit(err) && no_digit(err_full) || wrong) {
        f64::NAN
    } else {
        y
    };

    // Unlike in xsf, cross-check a lossy sum at moderate parameters with the scaled recurrence,
    // which must be accurate to replace a rejected sum.
    if err_full >= HYP2F1_ETHRESH && retry && !polynomial && !is_large(a, b, c) {
        let alt = hyp2f1_recur(a, b, c, x).map(Scaled::to_f64);
        prefer_recur(y, alt.filter(|alt| y.is_finite() || is_accurate(alt)))
    } else {
        y
    }
}

fn cut_poly_retry(n: f64, b: f64, c: f64, x: f64, y: f64, err: f64) -> bool {
    // Use the exact-reference property's direct-sum budget as a retry heuristic.
    // With exact parameter offsets, allow five rounded operations per term, one addition
    // per term, and a final rounding.
    let budget = MACHEP * (6.0 * n + 1.0);
    if err <= budget {
        return false;
    }
    let mass_needed = (err / budget) * y.abs();
    let (mut term, mut mass) = (1.0, 1.0);
    for k in (0..n as u32).map(f64::from) {
        if mass >= mass_needed {
            return false;
        }
        term *= ((k - n) / (k + 1.0)) * ((b + k) / (c + k)) * x;
        if !term.is_normal() {
            return true;
        }
        mass += term.abs();
    }
    mass < mass_needed
}

/// The terminating `F(a, b; c; x)` in scaled double-double, or by `cancelled_polynomial`, if it is
/// more accurate than `y`, else for x > 1 the polynomial with near-negative-integer `a` or `b`
/// rounded, or the real part of the complex principal value.
fn hypok_polynomial(
    a: f64,
    b: f64,
    c: f64,
    x: f64,
    y: f64,
    [neg_int_a, neg_int_b]: [bool; 2],
    saved: Option<(f64, f64)>,
) -> Option<f64> {
    // Not `less_accurate`: the bound is proven, so a larger disagreement means that the
    // error of `y` exceeds that of `alt`
    let better =
        |&(alt, bound): &(f64, f64)| !y.is_finite() || (y - alt).abs() > 2.0 * bound * alt.abs();
    let (n, other) = polynomial_degree(a, b);
    // Unlike in xsf, sum a polynomial in scaled double-double, or if that is inaccurate, by
    // `cancelled_polynomial`. This excludes the rounded retry, even if a filter rejects it.
    if n.is_finite() {
        // For an integer c, the inaccurate `saved` is this polynomial.
        let poly = if saved.is_some() && is_nonpos_int(c) {
            saved
        } else {
            hyp2f1_poly_dd(a, b, c, x).map(Scaled::to_f64)
        };
        let alt = match poly {
            Some(sum) if is_accurate(&sum) => Some(sum),
            _ => cancelled_polynomial(poly, [n, other, c, x]).map(|y| (y, MACHEP)),
        };
        return alt.filter(better).map(|(y, _)| y);
    }
    // Unlike in xsf, retry with near-negative-integer parameters rounded for x > 1, where
    // the unrounded series diverges. Use its disagreement with the complex principal value
    // as a heuristic estimate of the effect of rounding, and keep a finite result near a
    // pole of `c` when both are rounded.
    let round = |t: f64, near: bool| {
        let it = t.round();
        if near && it < 0.0 { it } else { t }
    };
    let (ra, rb) = (round(a, neg_int_a), round(b, neg_int_b));
    let keep = ra != a && rb != b && near_pole(c) && y.is_finite();
    if !(x > 1.0) || (ra, rb) == (a, b) || keep {
        return None;
    }
    let principal = crate::hyp2f1(a, b, c, num_complex::Complex::new(x, 0.0)).re;
    let rounded = hyp2f1_poly_dd(ra, rb, c, x)
        .map(Scaled::to_f64)
        .filter(is_accurate)
        .map(|(alt, bound)| (alt, bound + ((principal - alt) / alt).abs()))
        .filter(|&(_, e)| e < HYP2F1_LOST);
    match rounded {
        Some(alt) if better(&alt) => Some(alt.0),
        // Unlike in xsf, if the rounded polynomial is unavailable or fails its error filters, the
        // real part of a finite principal value that `y` differs from, as `y` sums a diverging
        // series: away from a pole of `c` and where that value takes no limit
        // (`hyp2f1_cut_limit`); for large parameters, where the complex transformations can lose
        // all precision, only if `y` is finite.
        None if !near_pole(c)
            && !hyp2f1_cut_limit(a, b, c, x)
            && principal.is_finite()
            && (y.is_finite() || !is_large(a, b, c))
            && y != principal =>
        {
            Some(principal)
        },
        _ => None,
    }
}

/* The transformation for c-a or c-b negative integer
 * AMS55 #15.3.3
 */
// hypf:
/// `F(a, b; c; x) = (1 - x)^(c - a - b) F(c - a, c - b; c; x)` (DLMF 15.8.1).
fn hypf(a: f64, b: f64, c: f64, x: f64, d: f64, saved: Option<(f64, f64)>) -> f64 {
    let (y, _, _) = hys2f1(c - a, c - b, c, x);
    // Unlike in xsf, checked by `prefer_recur`: for `c - a` or `c - b` near (not at) a negative
    // integer, e.g. for a tiny `c` and an integer `b`, this polynomial misses the tail of the
    // series, which can dominate near x = 1
    prefer_recur((1.0 - x).powf(d) * y, saved) // goto hypdon
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::consts::DENORM_MIN;

    #[test]
    fn test_sum_2f1_small_term_before_pole() {
        // Arb at the exact inputs. The second term is below rounding, the third is not.
        let (y, loss, _) = sum_2f1::<true>(-1.0 - f64::EPSILON, 1.0, -2.000_001, 0.5, false);
        assert!((y / 1.249_999_874_944_551_3 - 1.0).abs() < loss && loss < HYP2F1_ETHRESH);
    }

    /// `times_gamma_ratio` with `q = s^k`
    fn ratio(y: (f64, f64), s: f64, k: f64, num: [f64; 2], den: [f64; 2]) -> (f64, f64) {
        let [n0, n1] = num.map(gamma);
        let f = n0 * n1 * (rgamma(den[0]) * rgamma(den[1]));
        times_gamma_ratio(y, f, (s.powf(k), k * s.ln()), num, den)
    }

    #[test]
    fn test_times_gamma_ratio_out_of_range() {
        // Arb; `s^k` or the gamma factors underflow, but their product with `y` doesn't
        for (s, k, den, desired) in [
            (0.5, 2000.0, [1.0, 1.0], 8.709_809_816_217_217e-303),
            (1.0, 0.0, [150.0, 150.0], 6.892_800_301_195_469e-222),
        ] {
            let (y, err) = ratio((1e300, 0.0), s, k, [1.0, 1.0], den);
            let rel_err = err * MACHEP / desired;
            assert!((y / desired - 1.0).abs() <= rel_err && rel_err < 1e-12, "{y} {err}");
        }
        // normal factors, but `y f` underflows: 2^-1074 / Γ(3) 2^1000 = 2^-75
        let tiny = DENORM_MIN;
        let (y, err) = ratio((tiny, tiny), 0.5, -1000.0, [1.0, 1.0], [3.0, 1.0]);
        let rel_err = err * MACHEP / 2f64.powi(-75);
        assert!((y / 2f64.powi(-75) - 1.0).abs() <= rel_err && rel_err < 1e-12, "{y} {err}");
        // subnormal products (0.1 2^-1022 and 7.9e-324), and a pole of the denominator
        let (y, err) = ratio((0.1, 0.1), 0.5, 1022.0, [1.0, 1.0], [1.0, 1.0]);
        assert!((y - 2.225_073_858_507_201_4e-309).abs() <= err * MACHEP, "{y} {err}");
        let (y, err) = ratio((0.1, 0.0), 0.5, 1070.0, [1.0, 1.0], [1.0, 1.0]);
        assert!((y - 7.905e-324).abs() <= err * MACHEP, "{y} {err}");
        assert_eq!(ratio((1e300, 1.0), 0.5, 2000.0, [1.0, 1.0], [-3.0, 1.0]), (0.0, 0.0));
    }
}
