//! 3F2 for `|z| < 1` by a recurrence in a parameter
//!
//! The series can cancel at a lower parameter `b` and not at `b + m` for a large `m`, e.g. for
//! large `a_i` and `z < 0`. With `u = b - 1`, `d_i = a_i - u` and the other lower parameter `b'`,
//!
//! ```text
//! c_0 F(b) + c_1 F(b - 1) + c_2 F(b - 2) + c_3 F(b - 3) = 0,
//! c_0 = z d_1 d_2 d_3,
//! c_1 = u (z (d_1 d_2 + d_1 d_3 + d_2 d_3 + d_1 + d_2 + d_3 + 1) - (u - 1) (u - b')),
//! c_2 = u (u - 1) (z (d_1 + d_2 + d_3 + 3) + 2 (u - 1) - b'),
//! c_3 = u (u - 1) (u - 2) (z - 1),
//! ```
//!
//! which is the differential equation (DLMF 16.8.3) with `(theta + b - 1) F(b) = (b - 1) F(b - 1)`
//! for `theta = z d/dz` (DLMF 16.3.4 with `n = 1`).
//!
//! It can also cancel at an upper parameter `a < 0` and not at `a + m`, e.g. where its terms
//! alternate up to `n = -a`, as for `z > 0` and positive other parameters. With `w = a + 1`,
//! `e_j = b_j - w`, and `h_i = w - a_i` for the other two upper parameters,
//!
//! ```text
//! c_0 F(a + 3) + c_1 F(a + 2) + c_2 F(a + 1) + c_3 F(a) = 0,
//! c_0 = w (w + 1) (1 - z),
//! c_1 = w (e_1 + e_2 - w - 2 + z (h_1 + h_2 + 1)),
//! c_2 = w (1 - e_1 - e_2) + e_1 e_2 - z h_1 h_2,
//! c_3 = -e_1 e_2,
//! ```
//!
//! by `(theta + a) F(a) = a F(a + 1)` (DLMF 16.3.3 with `n = 1`).
//!
//! `F` follows in `m` steps from the series at that parameter plus `m`, `m + 1` and `m + 2`, in
//! double-double, in which each of those is exact.
//!
//! For `z < 0` it also cancels at large upper parameters `a > 0`, and less at `a - m`. The last
//! relation then gives `F(a)` in `m` steps up from the series at `a - m`, `a - m - 1` and
//! `a - m - 2`. The limiting characteristic roots of a step up, for large `w` and fixed other
//! parameters, are 1, 1 and `1 / (1 - z)`: none is above 1, but the repeated root at 1 leaves
//! room for the errors to grow. For more than one large `a_i`, the starts of the steps in one
//! come from the steps in the next, not from the series.
//!
//! For a large negative `b` and `z < 0`, the steps down from `b + m > 0` can make the errors
//! larger by many orders of magnitude where `b + k` is positive, and much less where it is
//! negative. They then start where `b + m` is about -8, -16, ..., from the steps up in the large
//! upper parameters there. Where the series cancel there too, as for a negative other lower
//! parameter, those starts come from the steps down in that one from where it is positive.
//!
//! The steps can make the errors of the series and their own rounding errors larger by many
//! orders of magnitude, so the error of the result is estimated. An error `e` of the F at `k`
//! steps from the result adds `g_k e` to it, where the `g_k` follow from the adjoint recurrence,
//! upwards from `g_0 = 1`. The estimate is not a bound, as the `g_k` are computed in `f64` from
//! the rounded coefficients.

use core::array::from_fn;
use core::cell::Cell;
use core::iter::{once, zip};

use super::series::{pfq_extreme, pfq_ratio, pfq_sum_terms, pfq_terms_of};
use super::{
    Dd, Estimate, PFQ_DD_MAXITER, PFQ_LONG_MAXITER, PFQ_MAXITER, PFQ_TOL, SeriesReal, descending,
    first_zero,
};

/// The `m` for which the recurrence steps down from the series at `b + m`, in the order in which
/// they are tried; in a negative parameter `v`, it steps down from where `v + m` is about minus
/// these, in reverse
const RECURRENCE_STARTS: [u32; 10] = [8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096];

/// Smallest upper parameter `a` that the recurrence goes up in: in a step from `a - 1`, `a - 2`
/// and `a - 3`, which are not negative, as a step up divides by the `c_0` of the lowest one,
/// which is small near -1 and -2
const RAISED_MIN: f64 = 3.0;

/// Most steps of the recurrences up in the upper parameters plus terms of the series that they
/// start from, of all numbers of steps that are tried together: up in three of them, each try
/// is 13 recurrences from 27 series, which can take much longer than the other methods
///
/// Of 1927 results on 126504 points, 1880 are within it, and twice as much gives 37 more
/// (measured).
const RAISED_WORK: u32 = 2 * PFQ_MAXITER;

/// Most steps and series terms of all tries of `recurrence_balanced` together: the terms of
/// three starts of `PFQ_LONG_MAXITER` each
///
/// Of its 82 results without it on 1059 points where the other methods are not accurate, 80 are
/// within it (measured).
const BALANCED_WORK: u32 = 3 * PFQ_LONG_MAXITER;

/// Most steps and series terms of all tries of `recurrence_nested` together
///
/// Of its 127 results without it on 979 points where the other methods are not accurate, 108 are
/// within it, and half as much again gives 8 more (measured).
const NESTED_WORK: u32 = 4 * PFQ_MAXITER;

/// Bound of the rounding error of a step, relative to the sizes of the terms of its sum:
/// `Dd::EPSILON` for each of its at most 17 inexact operations in a row (`u - 1`, `u - 2`,
/// `z - 1` and the products with `minus` are exact)
const RECURRENCE_EPSILON: f64 = 17.0 * Dd::EPSILON;

/// The coefficients `[c_0, c_1, c_2, c_3]`, for `minus = -1`
///
/// For `minus = 1` and the sizes of the arguments, no terms cancel: each is then the sum of the
/// sizes of its terms, which is the scale of its rounding error.
fn lower_coefficients<T: SeriesReal>(
    u: T,
    [d1, d2, d3]: [T; 3],
    z: T,
    other: T,
    minus: f64,
) -> [T; 4] {
    let (m, sum) = (T::from_f64(minus), d1 + d2 + d3);
    // u - 1 and u - 2
    let (u1, u2) = (u + minus, u + 2.0 * minus);
    [
        d1 * d2 * d3 * z,
        u * ((d1 * d2 + d1 * d3 + d2 * d3 + sum + 1.0) * z + m * u1 * (u + m * other)),
        u * u1 * ((sum + 3.0) * z + u1 + u1 + m * other),
        u * u1 * u2 * (z + minus),
    ]
}

/// As `lower_coefficients`, for the relation in an upper parameter
fn upper_coefficients<T: SeriesReal>(w: T, e: [T; 2], h: [T; 2], z: T, minus: f64) -> [T; 4] {
    let (m, sum) = (T::from_f64(minus), e[0] + e[1]);
    [
        w * (w + 1.0) * (m * z + 1.0),
        w * (sum + m * w + 2.0 * minus + z * (h[0] + h[1] + 1.0)),
        w * (m * sum + 1.0) + e[0] * e[1] + m * z * h[0] * h[1],
        m * e[0] * e[1],
    ]
}

/// The series in double-double for the ratios `ratio(n)` of its terms, which can be those of
/// more exact parameters than `a` and `b`, and an estimate of its absolute error, or `None` if
/// it is not accurate within `maxiter` terms or `work` runs out (each term takes one)
fn recurrence_start(
    a: [f64; 3],
    b: [f64; 2],
    z: f64,
    maxiter: u32,
    work: &Cell<u32>,
    ratio: impl Fn(f64) -> Dd,
) -> Option<(Dd, f64)> {
    let limit = maxiter.min(work.get());
    let terms = pfq_terms_of(first_zero(&a), z, |n, t: Dd| {
        work.set(work.get() - 1);
        t * (ratio(n) * Dd::new(z))
    });
    let (a, b) = (descending(a), descending(b));
    // (summed to the accuracy of double-double, as the steps can make its error larger)
    let sum = pfq_sum_terms(&a, &b, z, limit, terms, Dd::EPSILON);
    let seed = (sum.value, sum.error);
    Estimate::from(sum).is_accurate().then_some(seed)
}

#[derive(Clone, Copy)]
struct RecurrenceEstimate {
    value: Dd,
    // Absolute error from the recurrence steps alone.
    error_step: f64,
    // Includes the propagated absolute errors of the three starting values.
    error_total: f64,
}

impl RecurrenceEstimate {
    fn accurate(self) -> Option<Estimate> {
        accurate(self.value, self.error_total)
    }

    fn steps_within_half_tolerance(self) -> bool {
        2.0 * self.error_step <= PFQ_TOL * self.value.hi.abs()
    }
}

struct Step {
    factors: [f64; 3],
    bound: f64,
    raise: Option<Raise>,
}

struct Raise {
    ratios: [f64; 3],
    bounds: [f64; 3],
}

fn recurrence_step(f: &mut [Dd; 3], [c0, c1, c2, c3]: [Dd; 4], [e0, e1, e2, _]: [f64; 4]) -> Step {
    let sum = c0 * f[2] + c1 * f[1] + c2 * f[0];
    let next = -sum / c3;
    let terms = e0 * f[2].hi.abs() + e1 * f[1].hi.abs() + e2 * f[0].hi.abs();
    // Allow for underflow in the sum, c0, c3 and the quotient.
    let underflows = 1.0 + f[2].hi.abs() + next.hi.abs() + c3.hi.abs();
    let bound = (RECURRENCE_EPSILON * terms + f64::MIN_POSITIVE * underflows) / c3.hi.abs();
    *f = [next, f[0], f[1]];
    let factors = [c2, c1, c0].map(|c| -c.hi / c3.hi);
    Step {
        factors,
        bound,
        raise: None,
    }
}

/// Step back from the three seeds, then propagate the result's sensitivity back to them.
fn recurrence_from(
    m: u32,
    start: impl Fn(f64) -> Option<(Dd, f64)>,
    step: impl Fn(u32, &mut [Dd; 3]) -> Step,
) -> Option<RecurrenceEstimate> {
    let seed = |j| start(f64::from(m + j));
    let starts = [seed(0)?, seed(1)?, seed(2)?];
    let mut f = starts.map(|(y, _)| y);
    let steps: Vec<_> = (0..m).rev().map(|k| step(k, &mut f)).collect();

    let (mut g, mut rounding) = ([1.0_f64, 0.0, 0.0], 0.0);
    for step in steps.into_iter().rev() {
        let [x, y, z] = g;
        let [lower_weight, carry @ ..] = if let Some(raise) = step.raise {
            let [r, s, t] = raise.ratios;
            rounding += zip(g, raise.bounds).map(|(g, e)| g.abs() * e).sum::<f64>();
            [x * (1.0 - r), x * r + y * (1.0 - s), y * s + z * (1.0 - t), z * t]
        } else {
            [x, y, z, 0.0]
        };
        rounding += lower_weight.abs() * step.bound;
        g = from_fn(|j| carry[j] + lower_weight * step.factors[j]);
    }
    let series: f64 = zip(g, starts).map(|(g, (_, err))| g.abs() * err).sum();
    Some(RecurrenceEstimate {
        value: f[0],
        error_step: rounding,
        error_total: rounding + series,
    })
}

/// `recurrence_from` in the lower parameter `bj`, where `other` is the other one, or `None` if a
/// series is not accurate or `work` runs out, of which each step and term takes one
fn lower_recurrence(
    a: [f64; 3],
    bj: f64,
    other: f64,
    z: f64,
    m: u32,
    work: &Cell<u32>,
) -> Option<RecurrenceEstimate> {
    let checked = pfq_extreme(&a, &[bj, other]);
    work.set(work.get().checked_sub(m)?);
    let start = |k: f64| {
        // the terms for `u` itself, which `pfq_terms` would round
        let u = Dd::new(bj) + k;
        let ratio = |n| pfq_ratio::<Dd>(&a, &[other], n, checked) / (u + n);
        recurrence_start(a, [u.hi, other], z, PFQ_DD_MAXITER, work, ratio)
    };
    lower_steps(a, bj, other, z, m, start)
}

/// `recurrence_from` in the lower parameter `bj` from `start(k)`, the F at `bj + k`
fn lower_steps(
    a: [f64; 3],
    bj: f64,
    other: f64,
    z: f64,
    m: u32,
    start: impl Fn(f64) -> Option<(Dd, f64)>,
) -> Option<RecurrenceEstimate> {
    let step = |k: u32, f: &mut [Dd; 3]| {
        // F(b_j + k) from the relation at b = b_j + k + 3
        let u = Dd::new(bj) + (f64::from(k) + 2.0);
        let size = u.hi.abs();
        recurrence_step(
            f,
            lower_coefficients(u, a.map(|ai| ai - u), Dd::new(z), Dd::new(other), -1.0),
            lower_coefficients(size, a.map(|ai| ai.abs() + size), z.abs(), other.abs(), 1.0),
        )
    };
    recurrence_from(m, start, step)
}

/// `upper_coefficients` of the relation in the upper parameter `a[i]` at `a = w - 1`, and the
/// sizes of their terms
fn upper_step(a: [f64; 3], i: usize, b: [f64; 2], z: f64, w: Dd) -> ([Dd; 4], [f64; 4]) {
    let others = [a[(i + 1) % 3], a[(i + 2) % 3]];
    let size = |v: f64| v.abs() + w.hi.abs();
    (
        upper_coefficients(w, b.map(|bj| bj - w), others.map(|ai| w - ai), Dd::new(z), -1.0),
        upper_coefficients(w.hi.abs(), b.map(size), others.map(size), z.abs(), 1.0),
    )
}

/// `recurrence_from` down in the upper parameter `a[i]`, where `b` are the lower ones, from series
/// of at most `maxiter` terms, or `None` if a series is not accurate or `work` runs out, of which
/// each step and term takes one
fn upper_recurrence(
    a: [f64; 3],
    i: usize,
    b: [f64; 2],
    z: f64,
    m: u32,
    maxiter: u32,
    work: &Cell<u32>,
) -> Option<RecurrenceEstimate> {
    let others = [a[(i + 1) % 3], a[(i + 2) % 3]];
    let checked = pfq_extreme(&a, &b);
    work.set(work.get().checked_sub(m)?);
    let start = |k: f64| {
        // the terms for `u` itself, as for a lower parameter
        let u = Dd::new(a[i]) + k;
        let ratio = |n| pfq_ratio::<Dd>(&others, &b, n, checked) * (u + n);
        recurrence_start([u.hi, others[0], others[1]], b, z, maxiter, work, ratio)
    };
    // F(a_i + k) from the relation at a = a_i + k
    recurrence_from(m, start, |k, f| {
        let (c, sizes) = upper_step(a, i, b, z, Dd::new(a[i]) + f64::from(k + 1));
        recurrence_step(f, c, sizes)
    })
}

/// F and an estimate of its absolute error by `recurrence_from` up in each upper parameter from
/// `a[i]` on that is at least `RAISED_MIN`, in at most `m` steps, or by the series if there is
/// none, where `b` are the lower parameters
///
/// It is `None` if a series is not accurate, or if `work` runs out: what is left of
/// `RAISED_WORK`.
fn raised_recurrence(
    a: [f64; 3],
    i: usize,
    b: [f64; 2],
    z: f64,
    m: u32,
    work: &Cell<u32>,
) -> Option<(Dd, f64)> {
    let Some(i) = (i..3).find(|&i| a[i] >= RAISED_MIN) else {
        let checked = pfq_extreme(&a, &b);
        // near z = -1, the series can take more than `PFQ_DD_MAXITER` terms, up to all work left
        let ratio = |n| pfq_ratio::<Dd>(&a, &b, n, checked);
        return recurrence_start(a, b, z, u32::MAX, work, ratio);
    };
    // (so that the lowest start is not negative)
    let m = m.min(a[i] as u32 - 2);
    work.set(work.get().checked_sub(m)?);
    let start = |k: f64| {
        // exact: a_i < 2^53 and the integer k <= a_i are multiples of the spacing of the
        // `f64` at a_i, and so is a_i - k, which is in [0, a_i]
        let lowered = from_fn(|j| if j == i { a[i] - k } else { a[j] });
        raised_recurrence(lowered, i + 1, b, z, m, work)
    };
    let step = |k: u32, f: &mut [Dd; 3]| {
        // F(a_i - k) from the relation at a = a_i - k - 3, whose F are in the reverse order
        let (mut c, mut sizes) = upper_step(a, i, b, z, Dd::new(a[i]) - f64::from(k + 2));
        c.reverse();
        sizes.reverse();
        recurrence_step(f, c, sizes)
    };
    let result = recurrence_from(m, start, step)?;
    Some((result.value, result.error_total))
}

/// `y` as an `Estimate` with the estimate `err` of its absolute error plus its rounding, if that
/// is accurate
fn accurate(y: Dd, err: f64) -> Option<Estimate> {
    let e = Estimate::absolute((y.hi, err + 0.5 * f64::EPSILON * y.hi.abs()));
    e.is_accurate().then_some(e)
}

/// The first accurate result of `run(m)` for the `m` of `starts`, which ascend, and the estimate
/// of its absolute error
fn recurrence_first(
    starts: impl IntoIterator<Item = u32>,
    run: impl Fn(u32) -> Option<RecurrenceEstimate>,
) -> Option<(Dd, f64)> {
    for m in starts {
        // (a series that is not accurate may be for a larger `m`)
        let Some(result) = run(m) else {
            continue;
        };
        if result.accurate().is_some() {
            return Some((result.value, result.error_total));
        }
        // a larger `m` ends with the same steps, after more of them
        if accurate(result.value, result.error_step).is_none() {
            break;
        }
    }
    None
}

/// The `ceil(-v)` steps after which `v` would be in (0, 1), or 0 if `v >= 0` or if they are more
/// than `PFQ_MAXITER`
fn steps_to_zero(v: f64) -> u32 {
    // (the cast saturates at 0 for v >= 0)
    let steps = (-v).ceil() as u32;
    if steps <= PFQ_MAXITER { steps } else { 0 }
}

/// The `m` for which `v + m` is about -4096, ..., -8, the fewest first, if `v` is in reach of
/// `PFQ_MAXITER` steps
fn toward_zero(v: f64) -> impl DoubleEndedIterator<Item = u32> {
    let steps = steps_to_zero(v);
    let offsets = RECURRENCE_STARTS.iter().rev().filter(move |&&p| p < steps);
    offsets.map(move |p| steps - p)
}

/// F by `raised_recurrence` for `z < 0`, first in all steps of the largest upper parameter,
/// `a[0]`, then in fewer, which make the errors less large and the series cancel more, while
/// there is `work` left, and the estimate of its absolute error, if that is accurate
fn raised_first(a: [f64; 3], b: [f64; 2], z: f64, work: &Cell<u32>) -> Option<(Dd, f64)> {
    if z >= 0.0 || !(RAISED_MIN..f64::from(PFQ_MAXITER)).contains(&a[0]) {
        return None;
    }
    let longest = a[0] as u32 - 2;
    let fewer = RECURRENCE_STARTS.into_iter().rev().filter(|&m| m < longest);
    let tries = once(longest).chain(fewer).take_while(|_| work.get() > 0);
    let run = |m| raised_recurrence(a, 0, b, z, m, work);
    let mut results = tries.filter_map(run);
    results.find(|&(y, err)| accurate(y, err).is_some())
}

/// The upper and lower parameters of a 3F2 in descending order, or `None` if it is not 3F2
fn params_3f2(a: &[f64], b: &[f64]) -> Option<([f64; 3], [f64; 2])> {
    Some((a.try_into().ok()?, b.try_into().ok()?))
}

/// 3F2 for `|z| < 1` by the recurrence in a parameter, or `None` if it is not 3F2 or not accurate
pub(super) fn pfq_recurrence(a: &[f64], b: &[f64], z: f64) -> Option<Estimate> {
    let (a, [large, small]) = params_3f2(a, b)?;
    let lower = |(bj, other)| {
        let run = |m| lower_recurrence(a, bj, other, z, m, &Cell::new(u32::MAX));
        recurrence_first(RECURRENCE_STARTS, run)
    };
    let raised = || raised_first(a, [large, small], z, &Cell::new(RAISED_WORK));
    // first in the smaller lower parameter, then the larger, and last up in the large upper ones
    // for z < 0
    let (y, err) = [(small, large), (large, small)]
        .into_iter()
        .find_map(lower)
        .or_else(raised)?;
    accurate(y, err)
}

/// 3F2 for `|z| < 1` by the slower recurrences (lowered, balanced upper, and nested), or `None`
/// if it is not 3F2 or not accurate
pub(super) fn pfq_recurrence_extended(a: &[f64], b: &[f64], z: f64) -> Option<Estimate> {
    let (a, b) = params_3f2(a, b)?;
    recurrence_lowered(a, b, z)
        .or_else(|| recurrence_balanced(a, b, z))
        .or_else(|| recurrence_nested(a, b, z))
}

/// `pfq_real` leaves `a` sorted, with the positive parameter first and the negative last.
#[cold]
pub(super) fn recurrence_paired(a: [f64; 3], b: [f64; 2], z: f64) -> Option<Estimate> {
    if !(0.0 < z && z < 1.0 && 0.0 < a[0] && a[0] <= f64::from(PFQ_MAXITER)) {
        return None;
    }
    // Leave room for the two extra seeds. Shorter starts can amplify their errors less.
    let longest = steps_to_zero(a[2]).checked_sub(2).filter(|&m| m > 0)?;
    let work = Cell::new(BALANCED_WORK);
    let run = |m| paired_steps(a, b, z, m, &work);
    let mut shorter = RECURRENCE_STARTS.into_iter().take_while(|&m| m < longest);
    run(longest).or_else(|| shorter.find_map(run))
}

fn paired_steps(a: [f64; 3], b: [f64; 2], z: f64, m: u32, work: &Cell<u32>) -> Option<Estimate> {
    let [p, c, v] = a;
    work.set(work.get().checked_sub(m)?);
    let raises = m.min((p as u32).saturating_sub(1));
    let seed = |offset| {
        let a = [p - f64::from(raises), c, v + offset];
        let checked = pfq_extreme(&a, &b);
        recurrence_start(a, b, z, PFQ_LONG_MAXITER, work, |n| pfq_ratio(&a, &b, n, checked))
    };
    let advance = |k: u32, f: &mut [Dd; 3]| {
        // Lower v at every step and space the raises of p evenly.
        let shift = (k + 1) * raises / m;
        let (u, w) = (p - f64::from(shift), v + f64::from(k + 1));
        let (coeffs, sizes) = upper_step([u, c, w], 2, b, z, Dd::new(w));
        let tail = f[2];
        let mut step = recurrence_step(f, coeffs, sizes);
        if shift > k * raises / m {
            // u F(u+1,t) = (u-t) F(u,t) + t F(u,t+1).
            let t = [w - 1.0, w, w + 1.0];
            let shifted = [f[1], f[2], tail];
            let raised = from_fn(|j| {
                let left = (Dd::new(u) - t[j]) * f[j];
                let right = t[j] * shifted[j];
                let bound = RECURRENCE_EPSILON * (left.hi.abs() + right.hi.abs()) / u
                    + f64::MIN_POSITIVE * (1.0 + f[j].hi.abs() / u);
                ((left + right) / u, bound)
            });
            *f = raised.map(|(value, _)| value);
            let (ratios, bounds) = (t.map(|t| t / u), raised.map(|(_, bound)| bound));
            step.raise = Some(Raise { ratios, bounds });
        }
        step
    };
    recurrence_from(m, seed, advance)?.accurate()
}

/// Steps down in a negative smaller lower parameter from where `raised_first` gives F
fn recurrence_lowered(a: [f64; 3], [large, small]: [f64; 2], z: f64) -> Option<Estimate> {
    if z >= 0.0 || a[0] < RAISED_MIN {
        return None;
    }
    // one `RAISED_WORK` for each of the three starts, shared by all `m`
    let work = Cell::new(3 * RAISED_WORK);
    // (exact, as `small + k` is in `(small, 0)`)
    let start = |k: f64| raised_first(a, [small + k, large], z, &work);
    let (y, err) =
        recurrence_first(toward_zero(small), |m| lower_steps(a, small, large, z, m, start))?;
    accurate(y, err)
}

/// Steps down in a negative smaller lower parameter from where it is about -8, -16, ..., whose
/// starts are by the steps down in the other one from where that is positive
///
/// It tries the starts nearest to 0 first, where the series that their F come from cancel least.
/// All tries share `NESTED_WORK`.
fn recurrence_nested(a: [f64; 3], [large, small]: [f64; 2], z: f64) -> Option<Estimate> {
    if z >= 0.0 {
        return None;
    }
    let work = Cell::new(NESTED_WORK);
    let start = |k: f64| {
        let positive = RECURRENCE_STARTS
            .into_iter()
            .filter(|&m| f64::from(m) > -large);
        // (exact, as `small + k` is in `(small, 0)`)
        recurrence_first(positive, |m| lower_recurrence(a, large, small + k, z, m, &work))
    };
    let run = |m| {
        work.set(work.get().checked_sub(m)?);
        lower_steps(a, small, large, z, m, start)
    };
    let mut results = toward_zero(small).rev().filter_map(run);
    results.find_map(RecurrenceEstimate::accurate)
}

/// Steps down in a negative upper parameter from about the most steps whose rounding errors are
/// within half of the tolerance
///
/// With fewer steps, the series at their start cancels more, and with more, their rounding errors
/// grow more. The series have up to `PFQ_LONG_MAXITER` terms, as near `z = 1` they can need more
/// than `PFQ_DD_MAXITER` where `a_i + m` is near 0. All of them and the steps share
/// `BALANCED_WORK`.
///
/// The search is a heuristic: it bisects as if the estimate of the rounding errors grew with the
/// steps and only too few steps made a start inaccurate, which the long series near `z = 1` and
/// the rounding of the starts can break, and it returns the first accurate result it finds.
fn recurrence_balanced(a: [f64; 3], b: [f64; 2], z: f64) -> Option<Estimate> {
    let work = Cell::new(BALANCED_WORK);
    let run = |i, m, maxiter| upper_recurrence(a, i, b, z, m, maxiter, &work);
    // probe near 0 (`high - 8`) across all negative `a[i]` first with a short `PFQ_DD_MAXITER`
    // budget so an earlier parameter's bisection cannot starve a later parameter's probe
    let mut bounds = [(0, 0); 3];
    for (i, slot) in bounds.iter_mut().enumerate() {
        let (mut low, mut high) = (0, steps_to_zero(a[i]));
        if high > 2 * RECURRENCE_STARTS[0] {
            let m = high - RECURRENCE_STARTS[0];
            if let Some(result) = run(i, m, PFQ_DD_MAXITER) {
                if let Some(y) = result.accurate() {
                    return Some(y);
                }
                if result.steps_within_half_tolerance() {
                    low = m;
                } else {
                    high = m;
                }
            }
        }
        *slot = (low, high);
    }
    bounds
        .into_iter()
        .enumerate()
        .find_map(|(i, (mut low, mut high))| {
            while low + 1 < high {
                let m = low.midpoint(high);
                let y = run(i, m, PFQ_LONG_MAXITER);
                if let Some(y) = y.and_then(RecurrenceEstimate::accurate) {
                    return Some(y);
                }
                // within half of the tolerance, which leaves the other half to the series
                let within = y.is_none_or(RecurrenceEstimate::steps_within_half_tolerance);
                if within { low = m } else { high = m }
            }
            None
        })
}

#[cfg(test)]
mod tests {
    use super::super::series::pfq_series;
    use super::*;

    /// Asserts that the result is accurate, and that it differs from the series, which is
    /// accurate too, by at most their estimated errors
    fn assert_estimate(result: Option<Estimate>, a: [f64; 3], b: [f64; 2], z: f64) {
        let (y, expected) = (result.unwrap(), pfq_series(&a, &b, z));
        assert!(y.is_accurate(), "({a:?}, {b:?}, {z}): {:?}", y.err);
        let bound = y.err * y.y.abs() + expected.err * expected.y.abs();
        assert!((y.y - expected.y).abs() <= bound, "{} != {} ({bound})", y.y, expected.y);
    }

    #[test]
    fn test_pfq_recurrence_estimate() {
        for (a, b, z) in [
            ([1.5, 2.5, 3.5], [4.25, 0.75], -0.5),
            ([10.5, -7.25, 0.5], [3.5, -2.75], 0.3),
            ([30.5, 20.25, 0.125], [2.5, -0.999_999], -0.9),
            // z > 1/2, where the errors grow in each step
            ([0.5, 1.25, -0.75], [12.5, 2.5], 0.75),
        ] {
            assert_estimate(pfq_recurrence(&a, &b, z), a, b, z);
        }
    }

    #[test]
    fn test_upper_recurrence_estimate() {
        // in `m` steps down in the last upper parameter
        for (a, [b1, b2], z, m) in [
            ([10.5, 0.5, -20.25], [3.5, -2.75], 0.3, 12),
            ([1.25, 0.75, -40.5], [2.5, 1.5], 0.75, 33),
            ([2.5, 1.5, -30.5], [4.25, 0.75], -0.5, 23),
            ([-3.5, -12.25, -24.75], [-1.5, -30.5], 0.9, 17),
        ] {
            let result = recurrence_first([m], |m| {
                upper_recurrence(a, 2, [b1, b2], z, m, PFQ_DD_MAXITER, &Cell::new(u32::MAX))
            });
            let result = result.and_then(|(y, err)| accurate(y, err));
            assert_estimate(result, a, descending([b1, b2]), z);
        }
    }

    #[test]
    fn test_raised_recurrence_estimate() {
        // up in one, two and three upper parameters, in at most `m` steps each; the last one
        // from F = 1 at a_3 = 0
        for (a, [b1, b2], z, m) in [
            ([12.5, 0.75, 0.25], [2.5, 1.5], -0.5, 8),
            ([14.25, 9.5, 0.5], [0.75, -2.25], -0.3, 16),
            ([8.5, 6.25, 4.0], [3.5, 1.25], -0.9, 4),
        ] {
            let result = raised_recurrence(a, 0, [b1, b2], z, m, &Cell::new(RAISED_WORK));
            let result = result.and_then(|(y, err)| accurate(y, err));
            assert_estimate(result, a, descending([b1, b2]), z);
        }
    }

    #[test]
    fn test_raised_recurrence_work() {
        // the work that it takes is enough, and one less is not
        let run = |work| {
            let work = Cell::new(work);
            let result = raised_recurrence([12.5, 0.75, 0.25], 0, [2.5, 1.5], -0.5, 8, &work);
            (result.map(|(y, err)| (y.hi.to_bits(), err.to_bits())), work.get())
        };
        let (expected, left) = run(RAISED_WORK);
        assert!(expected.is_some());
        assert_eq!(run(RAISED_WORK - left), (expected, 0));
        assert_eq!(run(RAISED_WORK - left - 1).0, None);
    }

    #[test]
    fn test_recurrence_balanced_probe_budget() {
        // probe at `high - 8` fails with `PFQ_DD_MAXITER` and must leave enough of `BALANCED_WORK`
        // for the bisection midpoint `m = 18` to succeed
        let a = [16.983_936_871_431_336, -0.114_022_201_911_358_77, -36.194_302_717_639_12];
        let b = [0.871_800_762_335_526_7, 0.001_410_048_592_030_205_8];
        let probe = steps_to_zero(a[2]) - RECURRENCE_STARTS[0];
        assert!(
            upper_recurrence(a, 2, b, 0.996, probe, PFQ_DD_MAXITER, &Cell::new(BALANCED_WORK))
                .is_none()
        );
        let e = recurrence_balanced(a, b, 0.996).unwrap();
        let expected = 194.547_589_493_083_65;
        assert!(
            e.is_accurate() && (e.y - expected).abs() <= 1e-13 * expected.abs(),
            "{e:?} vs {expected}"
        );
        // earlier negative parameter's bisection must not starve a later parameter's short probe
        let e = recurrence_balanced([0.5, -200.5, -9000.5], [2.5, 1.5], -0.02).unwrap();
        let expected = -1.687_481_900_654_389_6e32;
        assert!(
            e.is_accurate() && (e.y - expected).abs() <= 1e-13 * expected.abs(),
            "{e:?} vs {expected}"
        );
    }
}
