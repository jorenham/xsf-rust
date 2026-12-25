//! Power series evaluation, ratio bounds, compensated summation, Weniger acceleration, and
//! overflow detection for `pFq`.

use core::array;
use core::f64::consts::LN_2;
use core::iter::{once, zip};
use core::mem;
use core::ops::RangeInclusive;

use num_traits::Float;

use super::{
    Dd, Estimate, PFQ_DD_MAXITER, PFQ_LONG_MAXITER, PFQ_MAX_UNCHECKED, PFQ_MAXITER, PFQ_MODERATE,
    PFQ_TOL, Scratch, SeriesReal, dd_hi_down, dd_hi_up, first_zero, hyp3f2_endpoint::N, is_normal,
    ldexp_i64, pfq_settled, sort_descending,
};
use crate::utils::pow2;
use crate::xsf::cephes::dd_real::{frexp_f64, ldexp_f64};

/// Most parameters, with the 1 of `n!`, for which the rounding errors of the methods in `f64`
/// are measured
const PFQ_MEASURED_PARAMS: f64 = 6.0;

/// Largest size of terms that add nothing to a sum, even if there are `PFQ_MAXITER` of them
const PFQ_NEGLIGIBLE: f64 = 1e-150;

/// Below the logarithm of the smallest positive normal number
const PFQ_LN_UNDERFLOW: f64 = -709.0;

/// The factor of the measured rounding errors for more than `PFQ_MEASURED_PARAMS` parameters,
/// as each of them adds its own to a term
fn pfq_rounding_scale(a: &[f64], b: &[f64]) -> f64 {
    ((a.len() + b.len() + 1) as f64 / PFQ_MEASURED_PARAMS).max(1.0)
}

/// Maximum order of `pfq_weniger`
const PFQ_WENIGER_MAXITER: usize = 40;

/// Number of the last steps of `pfq_weniger` in its estimate where its noise stopped it
/// (measured)
const PFQ_WENIGER_STEPS: usize = 4;
/// `b` with the `1` of `n!` inserted in descending order (for a descending `b`)
fn with_one(b: &[f64]) -> impl Iterator<Item = f64> + Clone + '_ {
    let k = b.partition_point(|&v| v > 1.0);
    b[..k]
        .iter()
        .copied()
        .chain(once(1.0))
        .chain(b[k..].iter().copied())
}

/// Bound on `|t_{m+1} / t_m|` for all `m >= n`, if all `a_i + n` and `b_j + n` are positive,
/// except that for a longer `a` the unpaired `a_i + m` are taken at `m = n` (and they grow)
///
/// `b` is the complete denominator (including the `1` of `n!`), of length `b_len`. Each `a_i` is
/// paired with `b_i`: `(a_i + m) / (b_i + m)` decreases to 1, or stays below 1. The other
/// `1 / (b_j + m)` decrease. This is tightest if `a` and `b` are sorted alike.
///
/// The factors are multiplied as mantissas and binary exponents so intermediate products cannot
/// overflow to `inf` and divide the bound down to `0`, and any inexact product or quotient is
/// rounded up (including subnormal conversion) so the result never falls below the exact bound
/// for the given `a`, `b`, `z`, and `n`.
fn pfq_ratio_bound_iter(
    a: &[f64],
    b: impl Iterator<Item = f64> + Clone,
    b_len: usize,
    z: f64,
    n: f64,
) -> f64 {
    let az = z.abs();
    let scale = |(m, e, r): (f64, i64, usize), f: f64, divide: bool| {
        let ok = f.is_finite() && if divide { f > 0.0 } else { f >= 0.0 };
        ok.then(|| {
            let (fm, fe) = frexp_f64(f);
            let (m, me) = frexp_f64(if divide { m / fm } else { m * fm });
            let e = if divide {
                e - i64::from(fe)
            } else {
                e + i64::from(fe)
            };
            (m, e + i64::from(me), r + 2)
        })
    };
    let acc = (az > 0.0 && az.is_finite()).then(|| {
        let (zm, ze) = frexp_f64(az);
        let init = (zm, i64::from(ze), 0_usize);
        let acc = zip(a, b.clone()).try_fold(init, |acc, (&ai, bj)| {
            if ai > bj {
                scale(scale(acc, ai + n, false)?, bj + n, true)
            } else {
                (ai + n >= 0.0 && bj + n > 0.0 && (bj + n).is_finite()).then_some(acc)
            }
        })?;
        let acc = a
            .iter()
            .skip(b_len)
            .try_fold(acc, |acc, &ai| scale(acc, ai + n, false))?;
        b.skip(a.len())
            .try_fold(acc, |acc, bj| scale(acc, bj + n, true))
    });
    if az == 0.0 {
        0.0
    } else if let Some((m, e, roundings)) = acc.flatten() {
        if roundings == 0 {
            az
        } else if m == 0.0 {
            0.0
        } else {
            let slack = 1.0 + (roundings as f64 + 2.0) * f64::EPSILON;
            let bound = ldexp_i64(m * slack, e);
            if !bound.is_finite() {
                f64::INFINITY
            } else if bound < f64::MIN_POSITIVE {
                bound.next_up()
            } else {
                bound
            }
        }
    } else {
        f64::INFINITY
    }
}

/// `pfq_ratio_bound` for a complete descending denominator `b` that already includes the `n + 1`
/// factorial factor (e.g. from `Residues` or already-shifted `pfq_alg_series_dd`)
fn pfq_ratio_bound_full(a: &[f64], b: &[f64], z: f64, n: f64) -> f64 {
    pfq_ratio_bound_iter(a, b.iter().copied(), b.len(), z, n)
}

/// Bound on `|t_{m+1} / t_m|` for all `m >= n` (if all `a_i + n` and `b_j + n` are positive,
/// except that for `a.len() > b.len() + 1` the unpaired `a_i + m` are taken at `m = n` and grow),
/// for descending `a` and `b` without the `1` of `n!`, which is inserted in descending order
pub(super) fn pfq_ratio_bound(a: &[f64], b: &[f64], z: f64, n: f64) -> f64 {
    pfq_ratio_bound_iter(a, with_one(b), b.len() + 1, z, n)
}

/// `pfq_ratio_bound` for `p = q + 1`, also from the paired ratios below 1
///
/// With `d_i` the `b_j` and the 1 of `n!`, and `c_i = a_i - d_i`, `ln(1 + x) <= x` bounds the log
/// of the ratio by `ln|z| + sum_i c_i / (d_i + m)`. Each `c_i m / (d_i + m)` is monotone in `m`, so
/// the sum is at most `h / m` for `h` the sum of their largest values at `m = n` or `m -> inf`, and
/// the ratio at most `|z| exp(max(h, 0) / n)` for `n > 0`.
pub(super) fn pfq_ratio_bound_log(a: &[f64], b: &[f64], z: f64, n: f64) -> f64 {
    let sums = zip(a, with_one(b)).try_fold((0.0, 0.0), |(h, size), (&ai, di)| {
        let (c, w) = (ai - di, n / (di + n));
        let v = c * if c > 0.0 { w.max(1.0) } else { w.min(1.0) };
        (di + n > 0.0).then_some((h + v, size + v.abs()))
    });
    let bound = sums.map_or(f64::INFINITY, |(h, size)| {
        // (each term has 4 roundings, and the sum one per term, with a factor 2 to spare)
        let h = h + (a.len() + 4) as f64 * f64::EPSILON * size;
        // (the division, exp and product, each within 1 ulp, with a factor 2 to spare; a NaN `h` of
        // overflowing terms leaves `pfq_ratio_bound`)
        let growth = if h <= 0.0 {
            1.0
        } else {
            (h / n).exp() * (1.0 + 6.0 * f64::EPSILON)
        };
        let bound = z.abs() * growth;
        // (a subnormal product can round below the ratio by more than the relative slack)
        if bound < f64::MIN_POSITIVE {
            bound.next_up()
        } else {
            bound
        }
    });
    pfq_ratio_bound(a, b, z, n).min(bound)
}

/// Certifies that for `up_s.len() > low_s.len()`, term ratios stay at least 1 once they reach it
///
/// The ratios are at most 1 up to `m0 = n + delta`, where `base` bounds `|z|` times the paired
/// ratios and `delta = base^(-1/k) - x_s` for the largest unpaired `x_s = up_s[low_s.len()]`. From
/// `m0` on they grow if the derivative of their log is positive: the `k` unpaired factors add at
/// least `k / (x_s + m - n)`, and each pair with `u > l` subtracts
/// `(u - l) / ((u + m - n) (l + m - n))`. Times `x_s + m - n`, that is at most
/// `(u - l) / (l + delta)` times `max(1, (x_s + delta) / (u + delta))` (for descending `up_s`,
/// `(x_s + m - n) / (u + m - n)` is at most 1 and increases toward 1).
fn regrowth_certified(
    up_s: &[f64],
    low_s: &[f64],
    unpaired: &[f64],
    z: f64,
    bound: f64,
) -> Option<()> {
    bound.is_finite().then_some(())?;
    let (k, x_s) = (unpaired.len() as f64, unpaired[0]);
    // conservative upper bound on `base`, giving a conservative lower bound on `delta`
    let base = pfq_ratio_bound_full(&up_s[..low_s.len()], low_s, z, 0.0);
    base.is_normal().then_some(())?;
    // certify `base * root^k <= 1` via an upward-rounded scaled product
    let fits = |r: f64| {
        (r > 0.0 && r.is_finite()).then(|| {
            let ((bm, be), (rm, re)) = (frexp_f64(base), frexp_f64(r));
            let (m, e) = (0..unpaired.len()).fold((bm, i64::from(be)), |(m, e), _| {
                let (nm, ne) = frexp_f64(m * rm);
                (nm, e + i64::from(re) + i64::from(ne))
            });
            let slack = 1.0 + (2 * unpaired.len() + 2) as f64 * f64::EPSILON;
            ldexp_i64(m * slack, e) <= 1.0
        }) == Some(true)
    };
    let r0 = base.powf(-k.recip()) * (1.0 - 128.0 * f64::EPSILON);
    let root = [r0, r0 * (1.0 - 1024.0 * f64::EPSILON)]
        .into_iter()
        .find(|&r| fits(r))?;
    let delta = root - x_s;
    let delta = if delta > 0.0 {
        delta.next_down()
    } else {
        delta
    };
    let pulls = zip(up_s, low_s).filter(|&(u, l)| u > l);
    let pull = pulls.map(|(&u, &l)| (u - l) / (l + delta) * ((x_s + delta) / (u + delta)).max(1.0));
    let pull_slack = 1.0 + (4.0 * low_s.len() as f64 + 4.0) * f64::EPSILON;
    (delta >= 0.0 && pull.sum::<f64>() * pull_slack <= k).then_some(())
}

/// Reusable scratch buffers for shifted `Dd` ratio/regrowth bounds
pub(super) struct BoundScratch {
    up: Scratch<f64>,
    low: Scratch<f64>,
}

impl BoundScratch {
    pub(super) fn new(up_len: usize, low_len: usize) -> Self {
        Self {
            up: Scratch::new(up_len, 0.0),
            low: Scratch::new(low_len, 0.0),
        }
    }

    fn shift<'a>(&'a mut self, up: &[Dd], low: &[Dd], n: f64) -> (&'a [f64], &'a [f64]) {
        let up_s = self.up.fill(up.len(), up.iter().map(|&x| dd_hi_up(x + n)));
        let low_s = self
            .low
            .fill(low.len(), low.iter().map(|&x| dd_hi_down(x + n)));
        (up_s, low_s)
    }

    /// `pfq_ratio_bound_full` on `up + n` (rounded up) and `low + n` (rounded down) in `Dd`
    pub(super) fn ratio_bound(&mut self, up: &[Dd], low: &[Dd], z: f64, n: f64) -> f64 {
        let (up_s, low_s) = self.shift(up, low, n);
        pfq_ratio_bound_full(up_s, low_s, z, 0.0)
    }

    /// `ratio_bound`, or infinite unless ratios for `up.len() > low.len()` stay at least 1 once
    /// they reach it
    pub(super) fn regrowth_bound(&mut self, up: &[Dd], low: &[Dd], z: f64, n: f64) -> f64 {
        let (up_s, low_s) = self.shift(up, low, n);
        let bound = pfq_ratio_bound_full(up_s, low_s, z, 0.0);
        match up_s.get(low_s.len()..).filter(|v| !v.is_empty()) {
            None => bound,
            Some(unpaired) => regrowth_certified(up_s, low_s, unpaired, z, bound)
                .map_or(f64::INFINITY, |()| bound),
        }
    }
}

/// The products of the `a_i + n` and of `(1 + n)` times the `b_j + n`, whose quotient is
/// `t_{n+1} / (z t_n)`
///
/// They and their quotient are normal for up to `PFQ_MAX_UNCHECKED` factors with sizes in
/// `PFQ_MODERATE`, as each nonzero `|a_i + n|` is then in `[2^-100, 2^101]`.
fn pfq_products<T: SeriesReal>(a: &[f64], b: &[f64], n: f64) -> [T; 2] {
    let one = T::from_f64(1.0);
    [T::shifted_product(one, a, n), T::shifted_product(one + n, b, n)]
}

/// `t_{n+1} / (z t_n)` for any parameters and `n`, as a mantissa and an `i64` exponent, so that
/// no partial product over- or underflows
pub(super) fn pfq_frexp_ratio<T: SeriesReal>(a: &[f64], b: &[f64], n: f64) -> (T, i64) {
    pfq_frexp_ratio_of(a.iter().copied().map(T::from_f64), b.iter().copied().map(T::from_f64), n)
}

fn pfq_frexp_ratio_of<T: SeriesReal>(
    a: impl IntoIterator<Item = T>,
    b: impl IntoIterator<Item = T>,
    n: f64,
) -> (T, i64) {
    let times = |(m, e): (T, i64), v: T| {
        let (vm, ve) = (v + n).frexp();
        let (m, me) = (m * vm).frexp();
        (m, e + i64::from(ve) + i64::from(me))
    };
    let (fm, fe) = (T::from_f64(1.0) + n).frexp();
    let (num, ne) = a.into_iter().fold((T::from_f64(1.0), 0), times);
    let (den, de) = b.into_iter().fold((fm, i64::from(fe)), times);
    (num / den, ne - de)
}

/// `t_{n+1} / (z t_n)` for any parameters and `n`, which is zero if it underflows, and infinite
/// if it overflows or would be inexact, as it is not normal
#[cold]
fn pfq_checked_ratio<T: SeriesReal>(a: &[f64], b: &[f64], n: f64) -> T {
    let (ratio, e) = pfq_frexp_ratio::<T>(a, b, n);
    let ratio = ldexp_i64(ratio, e);
    let ln_abs = |params: &[f64]| params.iter().map(|v| (v + n).abs().ln()).sum::<f64>();
    if is_normal(ratio) {
        ratio
    } else if ln_abs(a) - ln_abs(b) - (1.0 + n).ln() < PFQ_LN_UNDERFLOW {
        T::from_f64(0.0)
    } else {
        T::from_f64(f64::INFINITY)
    }
}

/// Bound on the size of the term after `term` if it underflows, or if its ratio does
#[cold]
#[inline(never)]
fn pfq_underflow_bound<T: SeriesReal>(term: T, z: f64) -> T {
    T::from_f64(T::MIN_POSITIVE * term.to_f64().abs().max(1.0) * z.abs().max(1.0))
}

/// Whether `pfq_products` is not exact enough for these parameters
pub(super) fn pfq_extreme(a: &[f64], b: &[f64]) -> bool {
    let many = a.len().max(b.len() + 1) > PFQ_MAX_UNCHECKED;
    many || a.iter().chain(b).any(|v| !PFQ_MODERATE.contains(&v.abs()))
}

/// `t_{n+1} / (z t_n)`, which is `checked` if the parameters are extreme
#[inline]
pub(super) fn pfq_ratio<T: SeriesReal>(a: &[f64], b: &[f64], n: f64, checked: bool) -> T {
    if checked {
        pfq_checked_ratio(a, b, n)
    } else {
        let [num, den]: [T; 2] = pfq_products(a, b, n);
        num / den
    }
}

/// `t_{n+1} / t_n`, with a quotient that is `checked` if the parameters are extreme
///
/// It is normal only if the products and their quotient are: else they are 0, infinite, or NaN,
/// and so is their product with `z`.
#[inline]
fn pfq_term_ratio<T: SeriesReal>(a: &[f64], b: &[f64], n: f64, z: f64, checked: bool) -> T {
    pfq_ratio::<T>(a, b, n, checked) * T::from_f64(z)
}

/// The term `t_{n+1}` after `term = t_n` for `ratio = pfq_term_ratio(n)`
#[inline]
fn pfq_step<T: SeriesReal>(a: &[f64], b: &[f64], n: f64, z: f64, term: T, ratio: T) -> T {
    if is_normal(ratio) {
        term * ratio
    } else {
        pfq_rescaled_next(a, b, n, z, term).unwrap_or_else(|| term * ratio)
    }
}

/// The term `t_{n+1}` after `term = t_n`, with a ratio that is `checked` if the parameters are
/// extreme
#[inline]
fn pfq_next<T: SeriesReal>(a: &[f64], b: &[f64], n: f64, z: f64, term: T, checked: bool) -> T {
    pfq_step(a, b, n, z, term, pfq_term_ratio(a, b, n, z, checked))
}

/// `pfq_next` without its fallback to the rounded ratio, which can have more rounding errors, so
/// `None` where `t_{n+1}` is not normal
fn pfq_normal_next(a: &[f64], b: &[f64], n: f64, z: f64, term: f64, checked: bool) -> Option<f64> {
    let ratio = pfq_term_ratio::<f64>(a, b, n, z, checked);
    let next = if is_normal(ratio) {
        term * ratio
    } else {
        pfq_rescaled_next(a, b, n, z, term)?
    };
    next.is_normal().then_some(next)
}

/// `pfq_next` from the mantissas and exponents of its factors, as an intermediate product or
/// quotient can over- or underflow where `t_{n+1}` is normal; `None` if `t_{n+1}` is not normal
/// either
#[inline]
fn pfq_rescaled_next<T: SeriesReal>(a: &[f64], b: &[f64], n: f64, z: f64, term: T) -> Option<T> {
    let rescaled = pfq_scaled_term(a, b, n, z, term);
    is_normal(rescaled).then_some(rescaled)
}

/// The rescaled term before testing normality, also used to recognize underflow at unity.
#[cold]
#[inline(never)]
fn pfq_scaled_term<T: SeriesReal>(a: &[f64], b: &[f64], n: f64, z: f64, term: T) -> T {
    let (ratio, e) = pfq_frexp_ratio::<T>(a, b, n);
    let ((zm, ze), (tm, te)) = (frexp_f64(z), term.frexp());
    ldexp_i64(tm * (ratio * T::from_f64(zm)), e + i64::from(ze + te))
}

/// The terms `t_1, t_2, ...` of the series after `t_0 = 1`, in the arithmetic of `T`
///
/// A term that underflows is a bound on it. The terms end before one that overflows or is NaN,
/// or that is such a bound and not negligible.
pub(super) fn pfq_terms<T: SeriesReal>(a: &[f64], b: &[f64], z: f64) -> impl Iterator<Item = T> {
    let checked = pfq_extreme(a, b);
    let ratio_at = move |n| pfq_term_ratio::<T>(a, b, n, z, checked);
    // the ratio for the next term, computed one term early: its division then overlaps the
    // summation of the term before it, which is faster
    let mut ahead = ratio_at(0.0);
    pfq_terms_of(first_zero(a), z, move |n, term| {
        let ratio = mem::replace(&mut ahead, ratio_at(n + 1.0));
        pfq_step(a, b, n, z, term, ratio)
    })
}

/// `pfq_terms` with `next(n, t_n) = t_{n+1}`, for the degree of a polynomial, else infinity
pub(super) fn pfq_terms_of<T: SeriesReal>(
    degree: f64,
    z: f64,
    next: impl FnMut(f64, T) -> T,
) -> impl Iterator<Item = T> {
    Terms {
        next,
        degree,
        z,
        n: 0,
        term: T::from_f64(1.0),
        limit: f64::MAX,
    }
}

/// The iterator of `pfq_terms_of`: unlike an adapter with a closure, its `next` can always be
/// inlined into the loop over the terms, which is faster
struct Terms<T, F> {
    next: F,
    degree: f64,
    z: f64,
    /// The index of `term`
    n: u32,
    term: T,
    /// The largest term, which is small once the terms are only upper bounds
    limit: f64,
}

impl<T: SeriesReal, F: FnMut(f64, T) -> T> Iterator for Terms<T, F> {
    type Item = T;

    #[allow(clippy::inline_always)]
    #[inline(always)]
    fn next(&mut self) -> Option<T> {
        let n = f64::from(self.n);
        self.n += 1;
        let next = (self.next)(n, self.term);
        let size = next.to_f64().abs();
        // (most terms are accurate and not too large; tested first, as that is faster)
        if (T::MIN_POSITIVE..=self.limit).contains(&size) {
            self.term = next;
            return Some(next);
        }
        // (the terms after the last one of a polynomial are zero; tested last, as that is faster)
        self.term = if size < T::MIN_POSITIVE && n < self.degree {
            // the term or its ratio underflows, after which the terms can become large again:
            // follow a bound on them
            self.limit = PFQ_NEGLIGIBLE;
            pfq_underflow_bound(self.term, self.z)
        } else {
            next
        };
        (self.term.to_f64().abs() <= self.limit).then_some(self.term)
    }
}

/// A Horner tail and its absolute error, both in units of 2^-bits.
struct Tail {
    h: i128,
    err: f64,
    bits: i32,
}

impl Tail {
    // The highest bit of 1, with room for a carry and the sign.
    const BITS: i32 = i128::BITS.cast_signed() - 3;

    /// Multiply by p/q. Split h at a multiple of q so the remainder times p fits in two words.
    fn scale(&mut self, p: i64, q: i64) {
        let (p, q) = (i128::from(p), i128::from(q));
        // Make room for h and h p/q. The latter needs at most bits(h) + bits(p) - bits(q) + 1.
        let zeros = |v: i128| v.unsigned_abs().leading_zeros().cast_signed();
        let growth = (1 + zeros(q) - zeros(p)).max(0);
        let shift = (growth + 2 - zeros(self.h)).max(self.bits.saturating_sub(Self::BITS));
        self.bits = self.bits.saturating_sub(shift);
        let h = if shift < 0 {
            self.h << -shift
        } else {
            self.h >> shift
        };
        self.h = h / q * p + h % q * p / q;
        // Charge one unit per truncation and pad the error for two casts and four operations.
        let err = self.err * pow2(-shift) + 1.0;
        self.err = (err * (p as f64 / q as f64).abs() + 1.0) * (1.0 + 8.0 * f64::EPSILON);
    }
}

/// Exact x and y with a common dyadic denominator d, allowing for offsets up to n.
fn word_pair(x: f64, y: f64, n: f64) -> Option<(i64, i64, i64)> {
    let bits = |v: f64| {
        let (m, e, _) = v.integer_decode();
        -(i32::from(e) + m.trailing_zeros().cast_signed())
    };
    let d = 1_i64.checked_shl(bits(x).max(bits(y)).max(0) as u32)?;
    let (p, q) = (x * d as f64, y * d as f64);
    let offset = n * d as f64;
    let fits = |v: f64| v >= -pow2(63) && v + offset < pow2(63);
    (d > 0 && offset < pow2(63) && fits(p) && fits(q)).then_some((p as i64, q as i64, d))
}

/// Horner's rule on a two-word grid, if each ratio factor fits in one word.
fn polynomial(a: &[f64], b: &[f64], z: f64) -> Option<Estimate> {
    let n = first_zero(a);
    (n < f64::from(PFQ_DD_MAXITER) && first_zero(b) >= n && z.is_finite()).then_some(())?;
    let len = a.len().max(b.len());
    let mut factors = Vec::with_capacity(len + 1);
    for i in 0..len {
        let [x, y] = [a, b].map(|v| v.get(i).copied().unwrap_or(1.0));
        let (p, q, d) = word_pair(x, y, n)?;
        factors.push((p, q, d * i64::from(i < a.len()), d * i64::from(i < b.len())));
    }
    let (p, q, _) = word_pair(z, 1.0, 0.0)?;
    factors.push((p, q, 0, 0));
    let bits = Tail::BITS;
    let mut t = Tail {
        h: 1 << bits,
        err: 0.0,
        bits,
    };
    for k in (0..n as i64).rev() {
        let (mut p, mut q) = (1_i64, k + 1);
        for &(u, v, du, dv) in &factors {
            let (x, y) = (u + du * k, v + dv * k);
            (p, q) = if let (Some(p), Some(q)) = (p.checked_mul(x), q.checked_mul(y)) {
                (p, q)
            } else {
                t.scale(p, q);
                (x, y)
            };
        }
        t.scale(p, q);
        if t.bits >= 0 {
            t.h += 1 << t.bits;
        } else {
            t.err += 1.0;
        }
    }
    let y = ldexp_f64(t.h as f64, t.bits.saturating_neg());
    let err = t.err / (t.h as f64).abs() + f64::EPSILON;
    (y.is_normal() && err <= PFQ_TOL).then(|| Estimate::new(y, err))
}

/// The series `sum_n t_n` (DLMF 16.2.1) and an estimate of its relative error
///
/// The estimate is infinite if the series did not converge within `PFQ_MAXITER` terms, or if its
/// terms overflow, or underflow before they become large again. On cancellation, try a polynomial
/// on a two-word grid before using double-double arithmetic.
pub(super) fn pfq_series(a: &[f64], b: &[f64], z: f64) -> Estimate {
    let mut sum = pfq_sum::<f64>(a, b, z, PFQ_MAXITER);
    // (not in double-double, whose `EPSILON` leaves room for many more parameters)
    sum.error *= pfq_rounding_scale(a, b);
    if sum.error <= PFQ_TOL * sum.value.abs() || sum.error == f64::INFINITY {
        sum.into()
    } else if let Some(y) = polynomial(a, b, z) {
        y
    } else {
        pfq_sum::<Dd>(a, b, z, PFQ_DD_MAXITER).into()
    }
}

/// The long series in double-double, if it is accurate
pub(super) fn pfq_series_long(a: &[f64], b: &[f64], z: f64) -> Option<Estimate> {
    // A 3F2 close to 1 can need more than 20,000 terms to bound the remainder.
    let maxiter = if a.len() == 3 && z >= 0.99 {
        PFQ_LONG_MAXITER + PFQ_MAXITER
    } else {
        PFQ_LONG_MAXITER
    };
    let estimate = Estimate::from(pfq_sum::<Dd>(a, b, z, maxiter));
    estimate.is_accurate().then_some(estimate)
}

// Each inverse power at the first prefix supplies about log2(N) bits before its coefficient.
const ENDPOINT_ORDER: usize = f64::MANTISSA_DIGITS.div_ceil(N.ilog2()) as usize;

#[inline]
fn endpoint_coefficients<T: SeriesReal>(a: &[T], b: &[T]) -> (f64, [f64; ENDPOINT_ORDER + 1]) {
    // Build Norlund's coefficients and their total shift.
    let mut s = T::from_f64(0.0);
    let mut c = [s; ENDPOINT_ORDER + 1];
    c[0] = T::from_f64(1.0);
    for (&x, y) in zip(a, b.iter().copied().chain(once(c[0]))) {
        let shift = y - x;
        for i in (0..ENDPOINT_ORDER).rev() {
            let mut v = c[i];
            for (j, u) in c.iter_mut().enumerate().skip(i + 1) {
                let k = (j - i) as f64;
                v = v * ((shift + (k - 1.0)) * (s - x + (j - 1) as f64) / T::from_f64(k));
                *u = *u + v;
            }
        }
        s = s + shift;
    }
    (s.to_f64(), c.map(T::to_f64))
}

#[inline]
fn endpoint_tail(
    n: f64,
    s: f64,
    c: &[f64; ENDPOINT_ORDER + 1],
    term: f64,
    mut kernel: impl FnMut(usize) -> Option<(f64, f64)>,
) -> Option<(f64, f64)> {
    // Sum the inverse-factorial expansion at this prefix.
    let (mut scale, mut factor, mut tail, mut noise) = (1.0, 0.0, 0.0, 0.0);
    let mut last_kernel = 0.0;
    for (j, &coef) in c[..ENDPOINT_ORDER].iter().enumerate() {
        let (g, err) = kernel(j)?;
        let w = scale * coef;
        factor += w;
        let contribution = w * g;
        tail += contribution;
        noise += contribution.abs() * (err + f64::EPSILON * (ENDPOINT_ORDER + 1) as f64);
        scale /= n + s + j as f64;
        last_kernel = g;
    }
    // Raising the lower Gauss parameter decreases the first omitted kernel.
    let omitted = (c[ENDPOINT_ORDER] * scale).abs() * (last_kernel + (tail / factor).abs());
    let weight = term / factor;
    Some((weight * tail, weight.abs() * (omitted + noise)))
}

/// The `z` for `endpoint_tail`: for positive `z` below it, `z^n` falls by a factor of e or more
/// every 16 terms
pub(super) const ENDPOINT_NEAR_ONE: RangeInclusive<f64> = (1.0 - 1.0 / 16.0)..=1.0;

/// The kernels `F(1, n; n + exponent + j; z)` of `endpoint_tail` for `z < 1`, and their errors
fn endpoint_kernels(n: f64, exponent: Dd, z: f64) -> [Option<(f64, f64)>; ENDPOINT_ORDER] {
    // DLMF 15.5.16 with a = 1 gives each kernel F(1, n; c_j; z) from the next one,
    //   c_j (1 - z) F(1, n; c_j; z) = c_j - (c_j - n) z F(1, n; c_j + 1; z),
    // when its error bound does not exceed that of the next kernel; else it is evaluated directly.
    // The first kernel always is: the others have weights O(n^-j) relative to it.
    let mut kernels = [None; ENDPOINT_ORDER];
    for j in (0..ENDPOINT_ORDER).rev() {
        let cj = exponent + n + j as f64;
        let next = kernels.get(j + 1).copied().flatten().filter(|_| j > 0);
        let recurred = next.and_then(|(g, err): (f64, f64)| {
            let u = (exponent + j as f64).hi * z * g;
            let v = cj.hi - u;
            // (rounding c_j - n, both products, c_j, the difference, c_j (1 - z), the quotient)
            let rounding = u.abs() * (err + 3.0 * f64::EPSILON) + cj.hi.abs() * f64::EPSILON;
            let e = rounding / v.abs() + 4.0 * f64::EPSILON;
            (e <= err).then_some((v / (cj.hi * (1.0 - z)), e))
        });
        kernels[j] = recurred.or_else(|| Some(crate::ext::hyp2f1_recur(1.0, n, cj, z)?.to_f64()));
    }
    kernels.map(|kernel| kernel.filter(|&(g, _)| g >= 1.0))
}

/// The tail of `pfq_endpoint` for `z < 1` without its prefix
pub(super) struct EndpointTail {
    s: f64,
    c: [f64; ENDPOINT_ORDER + 1],
    exponent: Dd,
    z: f64,
    /// The least `n` for `multiplier`
    pub(super) start: u32,
    /// The largest `d` for which some `|c_j|` is `d^j / j!`
    d: f64,
}

impl EndpointTail {
    /// `None` if it needs a prefix of more than `UNITY_LAST_PREFIX` terms
    pub(super) fn new(a: &[f64], b: &[f64], z: f64) -> Option<Self> {
        let balanced = a.len() >= 3 && a.len() == b.len() + 1;
        (balanced && z < 1.0 && ENDPOINT_NEAR_ONE.contains(&z)).then_some(())?;
        let [ad, bd] = [a, b].map(|v| v.iter().copied().map(Dd::new).collect::<Vec<_>>());
        let (s, c) = endpoint_coefficients(&ad, &bd);
        let exponent = super::sum_dd(b) - super::sum_dd(a) + 1.0;
        // From here on, no weight in `endpoint_tail` is above half of the first one.
        let start = zip(1.., &c[1..])
            .fold(f64::from(N), |n, (j, w)| n.max((2.0 * w.abs()).powf(1.0 / f64::from(j)) - s));
        let factorial = |j| (1..=j).map(f64::from).product::<f64>();
        let d = zip(1.., &c[1..])
            .map(|(j, w)| (factorial(j) * w.abs()).powf(1.0 / f64::from(j)))
            .fold(0.0, f64::max);
        (start <= f64::from(UNITY_LAST_PREFIX)).then_some(Self {
            s,
            c,
            exponent,
            z,
            // (nearly equal a_i and b_j have small weights, but those only fall beyond n = |a_i|)
            start: a.iter().chain(b).fold(start, |n, v| n.max(v.abs())).ceil() as u32,
            d,
        })
    }

    /// The sum of the terms from `t_n` on over `t_n`, and an estimate of its error
    pub(super) fn multiplier(&self, n: f64) -> Option<(f64, f64)> {
        (n >= f64::from(self.start)).then_some(())?;
        let kernels = endpoint_kernels(n, self.exponent, self.z);
        let (y, err) = endpoint_tail(n, self.s, &self.c, 1.0, |j| kernels[j])?;
        // Any weight can be small by accident, also the first omitted one. Add the next one, which
        // is about (d / (n + s))^j / j!.
        let ratio = |j| self.d / (j as f64 * (n + self.s));
        let err = err + (1..=self.c.len()).map(ratio).product::<f64>() * y;
        (err < y).then_some((y, err))
    }
}

/// Inverse-factorial tail with Norlund's coefficients (Karp and Prilepkina, Eq. 19), after prefixes
/// of at most `last_prefix` terms below unity. See <https://arxiv.org/pdf/1902.04936#page=9>.
#[cold]
#[inline(never)]
pub(super) fn pfq_endpoint(a: &[f64], b: &[f64], z: f64, last_prefix: u32) -> Option<Estimate> {
    let balanced = a.len() >= 3 && a.len() == b.len() + 1;
    // Preserve the unit-upper 3F2 endpoint dispatch at the immediate neighbor below unity.
    let unit_upper = a.len() == 3 && a.contains(&1.0) && pfq_settled(a, b) == 0.0;
    if !balanced || !ENDPOINT_NEAR_ONE.contains(&z) || (unit_upper && z.next_up() == 1.0) {
        return None;
    }

    let (s, c) = endpoint_coefficients(a, b);
    let exponent = super::sum_dd(b) - super::sum_dd(a) + 1.0;
    if z == 1.0 {
        let checked = pfq_extreme(a, b);
        return pfq_endpoint_at_one(a, b, s, &c, (exponent - 1.0).hi, |k, term| {
            let ratio = pfq_ratio::<Dd>(a, b, k, checked);
            // A nonnormal ratio can yield infinity even when the rescaled term underflows.
            Some(if is_normal(ratio) {
                term * ratio
            } else {
                pfq_scaled_term(a, b, k, 1.0, term)
            })
        })
        .or_else(|| super::hyp3f2::thomae_twice_at_one(a, b, z))
        .or_else(|| super::fixed_endpoint::estimate(a, b, z));
    }
    // Two dyadic prefixes must reach the quadratic scale of the gamma-ratio corrections.
    let start = a.iter().chain(b).fold(s * s + 1.0, |v, x| v + x * x);
    (2.0 * start <= f64::from(last_prefix)).then_some(())?;

    let checked = pfq_extreme(a, b);
    let (mut sum, mut term, mut abs_sum) = (Dd::ZERO, Dd::ONE, 0.0);
    let mut previous = f64::INFINITY;
    for n in 1..=last_prefix {
        sum = sum + term;
        abs_sum += term.hi.abs();
        term = pfq_next(a, b, f64::from(n - 1), z, term, checked);
        is_normal(term).then_some(())?;
        if n < N || !n.is_power_of_two() || f64::from(n) < start {
            continue;
        }

        let n = f64::from(n);
        let kernels = endpoint_kernels(n, exponent, z);
        let (correction, tail_error) = endpoint_tail(n, s, &c, term.hi, |j| kernels[j])?;
        let y = (sum + correction).hi;
        let rounding = n * pfq_ratio_roundings(a, b) * Dd::EPSILON * (abs_sum + correction.abs());
        let err = rounding + tail_error + (y - previous).abs();
        let estimate = Estimate::absolute((y, err + f64::EPSILON * y.abs()));

        if estimate.is_accurate() {
            return Some(estimate);
        }
        previous = y;
    }
    None
}

pub(super) fn pfq_endpoint_at_one_dd(a: [Dd; 3], b: [Dd; 2], gap: f64) -> Option<Estimate> {
    let (ah, bh) = (a.map(f64::from), b.map(f64::from));
    let (s, c) = endpoint_coefficients(&a, &b);
    pfq_endpoint_at_one(&ah, &bh, s, &c, gap, |k, term| {
        let (ratio, e) = pfq_frexp_ratio_of(a, b, k);
        let next = ldexp_i64(term * ratio, e);
        // The underflow bound for binary64 parameters uses their exact sorted order.
        is_normal(next).then_some(next)
    })
}

/// The last dyadic prefix of `pfq_endpoint` below unity, before its longer retry
pub(super) const ENDPOINT_LAST_PREFIX: u32 = 1 << PFQ_LONG_MAXITER.ilog2();

// Empirical work cap for the longer dyadic prefixes at and near unity.
pub(super) const UNITY_LAST_PREFIX: u32 = 1 << 16;

#[cold]
#[inline(never)]
fn pfq_endpoint_at_one(
    a: &[f64],
    b: &[f64],
    s: f64,
    c: &[f64; ENDPOINT_ORDER + 1],
    gap: f64,
    next_term: impl Fn(f64, Dd) -> Option<Dd>,
) -> Option<Estimate> {
    // At unity, the exact Gauss kernels and the tail error check allow shorter prefixes.
    let start = a.iter().chain(b).fold(1.0, |v, x| v + x * x);
    let size = a.iter().chain(b).map(|v| v.abs()).sum::<f64>();
    let drift = (a.len() + b.len() + 2) as f64 * Dd::EPSILON * (size + 1.0);
    (2.0 * start <= f64::from(UNITY_LAST_PREFIX) && gap > drift).then_some(())?;

    let ratio_eps = pfq_ratio_roundings(a, b) * Dd::EPSILON;
    let (mut sum, mut term) = (Dd::ZERO, Dd::ONE);
    let mut prefix_rounding = 0.0;
    let mut previous = f64::INFINITY;
    for n in 1..=UNITY_LAST_PREFIX {
        let k = f64::from(n - 1);
        sum = sum + term;
        // The k ratios in t_k add k * roundings * eps |t_k|, and each addition 4 eps |s_k|.
        prefix_rounding += (k * ratio_eps) * term.hi.abs() + (4.0 * Dd::EPSILON) * sum.hi.abs();
        let next = next_term(k, term)?;
        if !is_normal(next) {
            let n = f64::from(n);
            (next.hi.abs() < Dd::MIN_POSITIVE && n > pfq_settled(a, b)).then_some(())?;
            return with_sorted_parameters(a, b, |up, low| {
                zip(up, with_one(low))
                    .all(|(&ai, bj)| ai <= bj)
                    .then_some(())?;
                // With a_i <= b_i (including 1), the inverse ratio at k >= n is at least
                // 1 + (gap + 1) / (k + max(a)). Sum the resulting Gauss majorant from n.
                // Round the denominator down to preserve the lower bound on the excess.
                let gap_lower = (gap - drift).next_down();
                let tail = pfq_underflow_bound(term, 1.0).hi * (1.0 + (n + up[0]) / gap_lower);
                let y = sum.hi;
                let err = prefix_rounding + tail + f64::EPSILON * y.abs();
                let estimate = Estimate::absolute((y, err));
                estimate.is_accurate().then_some(estimate)
            });
        }
        term = next;
        if n < N || !n.is_power_of_two() || f64::from(n) < start {
            continue;
        }

        let n = f64::from(n);
        let (correction, tail_error) = endpoint_tail(n, s, c, term.hi, |j| {
            let gap = gap + j as f64;
            Some((1.0 + n / gap, drift / (gap - drift)))
        })?;
        let y = (sum + correction).hi;
        let rounding = prefix_rounding + (n * ratio_eps) * correction.abs();
        let err = rounding + tail_error + (y - previous).abs();
        let estimate = Estimate::absolute((y, err + f64::EPSILON * y.abs()));
        if estimate.is_accurate() {
            return Some(estimate);
        }
        previous = y;
    }
    None
}

/// Largest partial sum, in units of `unit`, whose square is added to the sums of squares, so that
/// any `u32` count of such squares stays below `2^(MAX_EXP - 2)`
const PFQ_SQUARE_MAX: f64 = pow2((f64::MAX_EXP - u32::BITS.cast_signed() - 2) / 2);

/// The factor 2^-400 by which the units of those sums shrink once it is exceeded
const PFQ_UNIT: f64 = pow2(-400);

/// Maximum number of roundings of a ratio `t_{k+1} / t_k`: each `a_i + k`, `b_j + k`, and
/// `1 + k`, the product, the quotient, and the factors `z` and `t_k`
fn pfq_ratio_roundings(a: &[f64], b: &[f64]) -> f64 {
    2.0 * (a.len() + b.len() + 1) as f64 + 3.0
}

pub(super) struct SeriesSum<T> {
    pub(super) value: T,
    /// Estimated absolute error of the sum, including any unsummed remainder.
    pub(super) error: f64,
    /// Euclidean norm of the differences between the final and preceding partial sums.
    #[cfg(test)]
    tail_norm: f64,
}

impl<T: SeriesReal> From<SeriesSum<T>> for Estimate {
    fn from(sum: SeriesSum<T>) -> Self {
        Self::absolute((sum.value.to_f64(), sum.error))
    }
}

/// `pfq_series` in the arithmetic of `T`, with at most `maxiter` terms
///
/// The rounding error of each ratio `t_{n+1} / t_n` affects the terms after it, which sum to
/// `s - s_n` for the partial sum `s_n` and the sum `s`. These errors are added in quadrature,
/// like those of the partial sums. A part of them adds up instead, as `a + n` rounds alike
/// for all `n` between two powers of 2. The constants are measured.
pub(super) fn pfq_sum<T: SeriesReal>(a: &[f64], b: &[f64], z: f64, maxiter: u32) -> SeriesSum<T> {
    let terms = pfq_terms::<T>(a, b, z);
    pfq_sum_terms(a, b, z, maxiter, terms, f64::EPSILON)
}

/// `pfq_sum` of the given terms `t_1, t_2, ...`, up to a bound on the rest of them of `tol` times
/// the sum. The terms can be those of a more exact `b`.
#[inline]
pub(super) fn pfq_sum_terms<T: SeriesReal>(
    a: &[f64],
    b: &[f64],
    z: f64,
    maxiter: u32,
    mut terms: impl Iterator<Item = T>,
    tol: f64,
) -> SeriesSum<T> {
    // the first term at which a tail bound can end the series, if it converges (p <= q + 1)
    let settled = if a.len() <= b.len() + 1 {
        pfq_settled(a, b)
    } else {
        f64::INFINITY
    };
    // the degree of a polynomial, else infinity
    let degree = first_zero(a);
    let (mut sum, mut comp) = (T::from_f64(1.0), T::from_f64(0.0));
    // the sums of `d_n`, `d_n^2`, and `s_n^2` from `s_0 = 1`, for the compensated partial sum `s_n`
    // and its offset `d_n = s_n - 1`, in units of `unit` so that squares don't overflow;
    // shifting by `t_0 = 1` keeps `s - s_n = d - d_n` accurate near a flat sum
    let (mut dsum1, mut dsum2, mut sum2, mut unit) = (0.0, 0.0_f64, 1.0_f64, 1.0);
    // the sum of |t_k|, in units of `unit`
    let mut abs1 = 1.0;
    let ratio_roundings = pfq_ratio_roundings(a, b);
    // lower bound on `pfq_ratio_bound`: for p = q + 1 each of its paired ratios is at least 1
    let rho_min = if a.len() == b.len() + 1 { z.abs() } else { 0.0 };
    // the rounding error, and the root of the sum of (s - s_n)^2 = (d - d_n)^2
    let estimates = |n: f64, d: f64, dsum1: f64, dsum2: f64, sum2: f64, unit: f64, abs1: f64| {
        // scaled by max(|d * unit|, sqrt(dsum2)) so that neither tiny `d` nor huge sums overflow
        let root2 = sum2.sqrt();
        let (du, droot2) = (d * unit, dsum2.sqrt());
        let scale = du.abs().max(droot2);
        let tails = if scale == 0.0 {
            0.0
        } else {
            let (r, r2) = (du / scale, droot2 / scale);
            ((n + 1.0) * (r * r) - 2.0 * r * (dsum1 / scale) + r2 * r2)
                .max(0.0)
                .sqrt()
                * scale
        };
        let mut rounding = T::EPSILON * ((4.0 + 0.25 * (n + 1.0).sqrt()) * tails + root2);
        if sum2 > f64::MAX * unit * unit {
            // The measured estimate was only accepted where the squares don't overflow. Beyond,
            // t_k has at most k such roundings that all go the same way, so the sum has at most
            // sum_k k |t_k| <= (n + 1) sum_k |t_k| of them.
            rounding += T::EPSILON * (n + 1.0) * ratio_roundings * abs1;
        }
        (rounding / unit, tails / unit)
    };
    for n in (0..maxiter).map(f64::from) {
        if n == degree {
            // the series terminated
            let d = T::sum_and_delta(sum, comp).1;
            let estimate = estimates(n, d, dsum1, dsum2, sum2, unit, abs1);
            return SeriesSum {
                value: sum + comp,
                error: estimate.0,
                #[cfg(test)]
                tail_norm: estimate.1,
            };
        }
        let Some(term) = terms.next() else { break };
        let t = term.to_f64();
        abs1 += t.abs() * unit;
        (sum, comp) = T::add_compensated(sum, comp, term);
        let (s, d) = T::sum_and_delta(sum, comp);
        if !s.is_finite() {
            break;
        }
        // geometric bound on the remaining terms for a bound `rho` on their ratios
        let tail = |rho: f64| t.abs() * rho / (1.0 - rho);
        let small = tol * s.abs();
        // (the cheap lower bound on the tail is tested before its costly upper bound)
        if n >= settled && t.abs() <= small && tail(rho_min) <= small {
            let rho = pfq_ratio_bound(a, b, z, n + 1.0);
            let tail = tail(rho);
            if rho < 1.0 && tail <= small {
                debug_assert!(rho >= rho_min);
                let estimate = estimates(n, d, dsum1, dsum2, sum2, unit, abs1);
                return SeriesSum {
                    value: sum + comp,
                    error: estimate.0 + tail,
                    #[cfg(test)]
                    tail_norm: estimate.1,
                };
            }
        }
        while s.abs() * unit > PFQ_SQUARE_MAX {
            // the squares would overflow, so the sums are rescaled (exactly, by a power of 2)
            let u2 = PFQ_UNIT * PFQ_UNIT;
            (dsum1, dsum2, sum2, unit) = (dsum1 * PFQ_UNIT, dsum2 * u2, sum2 * u2, unit * PFQ_UNIT);
            abs1 *= PFQ_UNIT;
        }
        let (su, du) = (s * unit, d * unit);
        dsum1 += du;
        dsum2 += du * du;
        sum2 += su * su;
    }
    SeriesSum {
        value: sum + comp,
        error: f64::INFINITY,
        #[cfg(test)]
        tail_norm: f64::INFINITY,
    }
}

/// Weniger's delta transformation of the series, and an estimate of its absolute error
///
/// This is a factorial Levin-type sequence transformation \[1\], which is used for
/// pFq in HypergeometricFunctions.jl \[2\]. For `z < 0` it converges much faster than the
/// series, and also for `z < -1`, where the series diverges. With the term `t_{n+1}` as the
/// remainder estimate of the partial sum `s_n`, its order `k` is
///
/// ```text
/// delta_k = (sum_{j=0}^k c_j s_j / t_{j+1}) / (sum_{j=0}^k c_j / t_{j+1}),
/// c_j = (-1)^j binom(k, j) (j + 1)_{k-1},
/// ```
///
/// by the three-term recursion of its numerator and denominator. It is applied from the `n`
/// where the terms start to alternate, so that the weights of the `s_j` are positive. The same
/// recursion for `|s_j|` then gives their weighted mean, which scales the rounding errors.
///
/// It is computed in the arithmetic of `T`. The estimate is infinite if the orders up to
/// `PFQ_WENIGER_MAXITER` did not converge, or if a term overflows, or underflows before the terms
/// become large again. It is `None` if the terms only alternate after more than `PFQ_MAXITER`
/// terms, or if a term before that overflows or underflows.
///
/// 1. E. J. Weniger, "Nonlinear sequence transformations for the acceleration of convergence
///    and the summation of divergent series", Comput. Phys. Rep. 10 (1989), 189-371
/// 2. R. M. Slevinsky, "Fast and stable rational approximation of generalized hypergeometric
///    functions", Numer. Algor. 98 (2025), 587-624, <https://doi.org/10.1007/s11075-024-01808-w>
pub(super) fn pfq_weniger<T: SeriesReal>(a: &[f64], b: &[f64], z: f64) -> Option<(f64, f64)> {
    let settled = pfq_settled(a, b).ceil();
    if settled > f64::from(PFQ_MAXITER) {
        return None;
    }
    // the degree of a polynomial, else infinity
    let degree = first_zero(a);
    // the transformation starts at this n
    let start = settled.min(degree);
    let checked = pfq_extreme(a, b);
    // the rounding errors of the partial sums and of the terms (the factor is measured)
    let eps = 4.0 * T::EPSILON * pfq_rounding_scale(a, b);
    let one = T::from_f64(1.0);
    let (mut term, mut sum) = (one, one);
    // the largest |s_n| before `start`
    let mut scale = 1.0_f64;
    for n in (0..start as u32).map(f64::from) {
        term = pfq_next(a, b, n, z, term, checked);
        if !is_normal(term) {
            // overflow or underflow
            return None;
        }
        sum = sum + term;
        scale = scale.max(sum.to_f64().abs());
    }
    if start == degree {
        // the series terminated
        return Some((sum.to_f64(), eps * scale));
    }
    let mut rows = [[T::from_f64(0.0); 3]; PFQ_WENIGER_MAXITER];
    let mut delta = sum;
    // the last steps, the newest first
    let mut steps = [f64::INFINITY; PFQ_WENIGER_STEPS];
    for k in 0..PFQ_WENIGER_MAXITER {
        let n = start + k as f64;
        term = pfq_next(a, b, n, z, term, checked);
        if !is_normal(term) {
            // overflow, or underflow, after which the terms only matter if they can increase
            let negligible = term.to_f64().abs() < 1.0
                && a.len() <= b.len() + 1
                && pfq_ratio_bound(a, b, z, n) <= 1.0;
            let noise = eps * scale;
            return Some((sum.to_f64(), if negligible { noise } else { f64::INFINITY }));
        }
        // the numerator, the denominator, and the numerator for |s_j|
        rows[k] = [sum / term, one / term, sum.abs() / term];
        for j in (0..k).rev() {
            // the order of `rows[j]`, which starts at s_j
            let (m, i) = (j as f64, (k - j - 1) as f64);
            let c = if i == 0.0 {
                one
            } else {
                let (s, t) = (m + i, m + 2.0 * i);
                T::from_f64((s + 1.0) * s) / T::from_f64((t + 1.0) * t)
            };
            rows[j] = array::from_fn(|l| rows[j + 1][l] - c * rows[j][l]);
        }
        let [num, den, abs] = rows[0];
        let next = num / den;
        let noise = eps * ((abs / den).to_f64().abs() + next.to_f64().abs() + scale);
        // the steps need not be below the rounding of the `f64` result, which only double-double
        // gets under (a NaN noise stays NaN)
        let rounding = f64::EPSILON * next.to_f64().abs();
        let tol = if noise < rounding { rounding } else { noise };
        steps.copy_within(..PFQ_WENIGER_STEPS - 1, 1);
        steps[0] = (next - delta).to_f64().abs();
        delta = next;
        // delta is a weighted mean of the last one and of the one of that order from s_1
        // (NaN for k = 0). For a large |z| the weight of the latter is small, and so are the
        // steps, also while the two still differ, so it has to agree as well.
        let other = (rows[1][0] / rows[1][1] - delta).to_f64().abs();
        if steps[0] <= tol && steps[1] <= tol && other <= tol {
            // The steps also count, as they can be smaller than the error once the noise grows
            // past them (e.g. by 4x per order for z = -16). Then they can also dip far below the
            // error where it changes sign, so the largest of the last few (that it took) counts.
            let counted = if noise < rounding { 2 } else { steps.len() }.min(k + 1);
            let err = noise + steps[..counted].iter().fold(other, |m, &s| m.max(s));
            return Some((delta.to_f64(), err));
        }
        sum = sum + term;
    }
    Some((delta.to_f64(), f64::INFINITY))
}

/// Double-double Weniger estimate including the rounding errors accumulated by the terms
/// up to `settled`, as `a + n` can round alike.
pub(super) fn pfq_weniger_dd(a: &[f64], b: &[f64], z: f64, settled: f64) -> Option<Estimate> {
    let (y, err) = pfq_weniger::<Dd>(a, b, z)?;
    // (each scaled, as their sum can overflow)
    let drift = once(1.0)
        .chain(pfq_terms(a, b, z))
        .zip(0..=settled as u32)
        .map(|(t, n)| 4.0 * Dd::EPSILON * f64::from(n) * t.abs());
    Some(Estimate::absolute((y, err + drift.sum::<f64>())))
}

/// Most terms that `pfq_overflow` follows
///
/// Of its 57 results without it on 1657 points where the other methods are not accurate, 55 are
/// within it, and 54 within half of it (measured).
const PFQ_OVERFLOW_MAXITER: u32 = 4 * PFQ_MAXITER;

/// `+-inf` for `0 < z < 1` where the largest term shows that `_{q+1}F_q` overflows, else `None`
///
/// It is near the maximum of `n^(-s-1) z^n` for the excess `s`. From `pfq_settled` on, all terms
/// have its sign, so that a quarter of it, which overflows, only has to exceed the sum before.
pub(super) fn pfq_peak_overflow(a: &[f64], b: &[f64], z: f64) -> Option<Estimate> {
    let settled = pfq_settled(a, b);
    let n = ((super::sum_dd(a) - super::sum_dd(b) - 1.0).hi / -z.ln()).ceil();
    (n > settled && settled <= f64::from(PFQ_OVERFLOW_MAXITER)).then_some(())?;
    // t_n = z^n (a)_n / ((b)_n n!), where (x)_n = Gamma(x + n) / Gamma(x)
    let shifted = |v: &[f64], n| v.iter().map(|&x| Dd::new(x) + n).collect::<Vec<_>>();
    let num = zip([a, b], [n, 0.0]).flat_map(|(v, n)| shifted(v, n));
    let den = zip([b, a, &[1.0]], [n, 0.0, n]).flat_map(|(v, n)| shifted(v, n));
    let log = n * super::ln_dd(Dd::new(z)) - 2.0 * LN_2;
    let quarter = super::fold_exp(super::scaled_gamma_ratio_dd(num, den)?.mul_exp(log));
    let y = Estimate::scaled_certain(quarter)?;
    (y.is_certain_overflow() && quarter.err <= 0.5).then_some(())?;

    // The log2 of each of the terms before is finite and below this bound.
    let max = f64::from(quarter.e) + quarter.m.abs().log2() - (settled + 2.0).log2();
    let checked = pfq_extreme(a, b);
    (0..settled.ceil() as u32)
        .scan(0.0, |log, k| {
            let ratio = pfq_ratio::<f64>(a, b, f64::from(k), checked);
            *log += (ratio * z).abs().log2();
            Some(*log)
        })
        .all(|log| log.is_finite() && log < max)
        .then_some(y)
}

/// `+-inf` for `0 < z < 1` where the series shows that `_{q+1}F_q` overflows, else `None`
///
/// From the first `n >= pfq_settled` on, the terms have the sign of `t_n`. Once the sum of their
/// sizes is at least `2^1025`, and that of the terms before at most `2^1023`, the result has that
/// sign and a size of at least `2^1024`. Each term has at most `pfq_ratio_roundings` roundings per
/// step before it, and each sum one per term.
pub(super) fn pfq_overflow(a: &[f64], b: &[f64], z: f64) -> Option<Estimate> {
    if z <= 0.0 {
        return None;
    }
    let (settled, checked) = (pfq_settled(a, b), pfq_extreme(a, b));
    let roundings = pfq_ratio_roundings(a, b) + 1.0;
    let next = |n, term| pfq_normal_next(a, b, n, z, term, checked);
    let indices = (0..PFQ_OVERFLOW_MAXITER).map(f64::from);

    // the sum of the sizes of the terms before `settled`, and the first term after them
    let (before, mut t) = indices
        .clone()
        .take_while(|&n| n < settled)
        .try_fold((0.0, 1.0), |(sum, t): (f64, f64), n| Some((sum + t.abs(), next(n, t)?)))?;

    // the sum of the sizes of the terms from `settled` on, and `t`, both in units of `2^e`
    let mut after = 0.0;
    let mut e = 0;
    for n in indices.skip_while(|&n| n < settled) {
        // the sum in [1/2, 1), exactly, and t with it, which is exact unless it underflows
        let (m, k) = frexp_f64(after + t.abs());
        after = m;
        e += k;
        t = ldexp_f64(t, -k);
        if !t.is_normal() {
            return None;
        }
        // (a bound of the relative rounding errors, with a factor 2 to spare)
        let err = (n + 1.0) * roundings * f64::EPSILON;
        // (the lower bound `>= 2^1025` by its exponent, as it can be beyond `f64`)
        if before * (1.0 + err) <= pow2(1023) && frexp_f64(after * (1.0 - err)).1 + e > 1025 {
            return Some(Estimate::exact(f64::INFINITY.copysign(t)));
        }
        let next = next(n, t)?;
        if next.abs() < t.abs() {
            // the rest is at most a geometric series
            let rho = pfq_ratio_bound(a, b, z, n + 1.0);
            if rho < 1.0 && before + ldexp_f64(after + next.abs() / (1.0 - rho), e) < pow2(1023) {
                return None;
            }
        }
        t = next;
    }
    None
}

/// `pfq_series` after sorting the parameters, which tightens `pfq_ratio_bound`
pub(super) fn pfq_series_sorted(a: &[f64], b: &[f64], z: f64) -> Estimate {
    with_sorted_parameters(a, b, |a, b| pfq_series(a, b, z))
}

#[inline]
fn with_sorted_parameters<R>(a: &[f64], b: &[f64], f: impl FnOnce(&[f64], &[f64]) -> R) -> R {
    let (mut a_s, mut b_s) = (Scratch::new(a.len(), 0.0), Scratch::new(b.len(), 0.0));
    let (a, b) = (a_s.fill(a.len(), a.iter().copied()), b_s.fill(b.len(), b.iter().copied()));
    sort_descending(a);
    sort_descending(b);
    f(a, b)
}

#[cfg(test)]
mod tests {
    use core::iter;

    use super::super::recip_up;
    use super::*;
    use crate::consts::DENORM_MIN;

    #[test]
    fn test_pfq_endpoint_underflow_estimate() {
        let a = [-72.5, -74.5, -11.5];
        let b = [4.0, 1.125];
        let Estimate { y, err } = pfq_endpoint(&a, &b, 1.0, ENDPOINT_LAST_PREFIX).unwrap();
        // Arb at the exact inputs, split into a binary64 value and its residual.
        let (hi, lo) = (3.286_446_952_758_461_4e28, -1.292_769_625_118_631_1e12);
        let actual = ((y - hi) - lo).abs() / y.abs();
        // The estimate bounds the error without being more than 1e3 times too loose.
        assert!((actual..=1e3 * actual).contains(&err), "{err} vs {actual}");
    }

    #[test]
    fn test_pfq_sum_rescales_repeatedly() {
        // the partial sum jumps from 1 to 1e300, whose square needs two rescalings
        let sum = pfq_sum_terms::<f64>(&[-1.0], &[], 1.0, 2, [1e300].into_iter(), 1e-13);
        assert_eq!(sum.value, 1e300);
        assert!(sum.error.is_finite() && sum.tail_norm.is_finite());
    }

    #[test]
    fn test_pfq_ratio_bound_safe() {
        // huge denominator factors with huge `z`: exact ratio is 2^-7, not 0 from `inf` division
        let rho = pfq_ratio_bound(&[], &[pow2(520), pow2(510)], pow2(1023), 0.0);
        assert!(rho >= pow2(-7) && rho < 1.0, "{rho}");
        let rho = pfq_ratio_bound_full(&[], &[pow2(520), pow2(510)], pow2(1023), 0.0);
        assert!(rho >= pow2(-7) && rho < 1.0, "{rho}");
        // full bound at n > 0 does not insert an extra (1 + n) factor (exact 1/3, not 1/6)
        let rho = pfq_ratio_bound_full(&[], &[2.0], 1.0, 1.0);
        assert!((1.0 / 3.0..0.34).contains(&rho), "{rho}");
        // exact ratio exceeds 1 by ~4.4e-17 while the unpadded f64 product rounds below 1
        let b = 5.0 * pow2(78);
        let a = b + 3.0 * pow2(28);
        let z = -(1.0 + 7.0 * f64::EPSILON);
        let rho = pfq_ratio_bound(&[a, a, a, 1.0], &[b, b, b], 1.0 / z, 9999.0);
        assert!(rho >= 1.0, "{rho}");
        // exact bound of 1 when every a_i <= b_i (including implicit 1) at |z| = 1
        assert_eq!(pfq_ratio_bound(&[1.0, 1.0, 1.0], &[1e300, 2.0], -1.0, 1.0), 1.0);
        // implicit 1 is inserted in descending order: [0.75] -> [1.0, 0.75] pairs with [1.5, 0.5]
        let rho = pfq_ratio_bound(&[1.5, 0.5], &[0.75], -1.0, 1.0);
        assert!((1.25..1.3).contains(&rho), "{rho}");
        // subnormal scaling rounds upward, never down or to zero
        let u = DENORM_MIN;
        assert!(pfq_ratio_bound(&[], &[4.0], 5.0 * u, 0.0) >= 2.0 * u);
        assert!(pfq_ratio_bound(&[], &[4.0], u, 0.0) >= u);
        // and so does the log bound (exact ratio 12325/10752 u)
        let rho = pfq_ratio_bound_log(&[1.125, 0.8125, 0.5625], &[0.75, 0.5], u, 1.0);
        assert!(rho >= 2.0 * u, "{rho}");
        // reciprocal bound rounds upward even on the exact-z fast path
        assert!(pfq_ratio_bound(&[1.0], &[], recip_up(-3.0), 0.0) > 1.0 / 3.0);
        assert!(pfq_ratio_bound_full(&[1.0], &[2.0], recip_up(-3.0), 0.0) > 1.0 / 3.0);
        // before settled (a_i + n < 0), the bound is infinite
        assert_eq!(pfq_ratio_bound(&[-2.0], &[], 0.5, 0.0), f64::INFINITY);
    }

    #[test]
    fn test_pfq_sum_flat_compensated() {
        // 1000 terms of 1e-17 each: preserved by the compensation, with nonzero tail norm
        let sum = pfq_sum_terms::<f64>(&[-1000.0], &[], 1.0, 1001, iter::repeat(1e-17), 1e-13);
        assert!((sum.value - (1.0 + 1e-14)).abs() <= 2.0 * f64::EPSILON, "{}", sum.value);
        assert!(sum.tail_norm > 1e-13 && sum.error.is_finite(), "{}, {}", sum.tail_norm, sum.error);
        // cancelling partial sums leaving a tiny final offset: tail norm stays finite near 1
        let sum =
            pfq_sum_terms::<f64>(&[-3.0], &[], 1.0, 4, [1.0, -1.0, 1e-200].into_iter(), 1e-13);
        assert_eq!(sum.value, 1.0);
        assert!(
            sum.error.is_finite() && (sum.tail_norm - 1.0).abs() <= 4.0 * f64::EPSILON,
            "{}, {}",
            sum.error,
            sum.tail_norm
        );
        let sum = pfq_sum_terms::<Dd>(
            &[-3.0],
            &[],
            1.0,
            4,
            [1.0, -1.0, 1e-200].into_iter().map(Dd::new),
            1e-13,
        );
        assert_eq!(sum.value.hi, 1.0);
        assert!(
            sum.error.is_finite() && (sum.tail_norm - 1.0).abs() <= 4.0 * f64::EPSILON,
            "{}, {}",
            sum.error,
            sum.tail_norm
        );
        // non-finite partial sum bails out cleanly with infinite error
        let sum =
            pfq_sum_terms::<f64>(&[-2.0], &[], 1.0, 3, [f64::MAX, f64::MAX].into_iter(), 1e-13);
        assert!(
            sum.value.is_infinite() && sum.error == f64::INFINITY && sum.tail_norm == f64::INFINITY
        );
        // a term of size `f64::MAX` is compensated too, although `two_sum` overflows for it
        let terms = [4.205547168771453e307, -f64::MAX, 1.0].into_iter();
        let sum = pfq_sum_terms::<f64>(&[-3.0], &[], 1.0, 4, terms, 1e-13);
        assert!(sum.value == -1.3771384179851705e308 && sum.error < 2e294, "{}", sum.error);
    }

    #[test]
    fn test_pfq_next_rescaled_subnormal_quotient() {
        // extreme parameters whose ratio underflows while `ratio * z` is normal (checked mode)
        let next = pfq_next::<f64>(&[1e-160, 1e-160], &[], 0.0, 1e200, 1.0, true);
        assert!((next / 1e-120 - 1.0).abs() <= 4.0 * f64::EPSILON, "{next}");
        // smallest subnormal term is not double-rounded to zero by the rescaled path
        let a = [f64::from_bits(0x0010_0000_0000_0001)];
        let z = f64::from_bits(0x3c9f_ffff_ffff_ffff);
        assert_eq!(pfq_next::<f64>(&a, &[], 0.0, z, 1.0, true), DENORM_MIN);
    }

    #[test]
    fn test_pfq_series_sorted_boundary() {
        // unsorted `(p, q)` across the 8-element stack/heap boundary of `Scratch<f64>`
        for (p, q) in [(8, 8), (8, 9), (9, 9)] {
            let a: Vec<f64> = (0..p).map(|i| 0.5 + 0.75 * f64::from(i)).collect();
            let b: Vec<f64> = (0..q).map(|j| 1.25 + 0.5 * f64::from(j)).collect();
            let mut a_sorted = a.clone();
            let mut b_sorted = b.clone();
            sort_descending(&mut a_sorted);
            sort_descending(&mut b_sorted);
            let actual = pfq_series_sorted(&a, &b, -2.5);
            let expected = pfq_series(&a_sorted, &b_sorted, -2.5);
            assert!(actual.is_accurate(), "({p}, {q}): {actual:?}");
            assert_eq!(actual.y.to_bits(), expected.y.to_bits(), "({p}, {q})");
            assert_eq!(actual.err.to_bits(), expected.err.to_bits(), "({p}, {q})");
        }
    }
}
