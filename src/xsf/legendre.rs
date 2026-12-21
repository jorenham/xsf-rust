//! Translated into pure Rust from `xsf/cpu/legendre.h` (scipy/xsf@913b320) and `xsf/cpu/recur.h`
//! (scipy/xsf@b1eb270), for `T` either `double` or `std::complex<double>`. The dual numbers of
//! `xsf/cpu/dual.h`, which xsf uses for derivatives, are not translated.
//!
//! Unlike in xsf:
//! - The integer products in the (normalized) recurrence coefficients are computed in `f64`
//!   instead of `int` (scipy/scipy#26574).
//! - Other `int` arithmetic that can overflow wraps (like C++ does in practice), instead of
//!   panicking in debug builds.
//! - `lqmn` keeps the scale of each value of its rescaled backward recurrences apart, instead of
//!   rescaling the stored values, which can become subnormal (scipy/xsf#571).
//! - The complex `lqn` and `lqmn` take the imaginary parts for a tiny `Im z` from a lifted one,
//!   since those of their seeds can be subnormal.
//! - The complex `sin` and `cos` (for complex `theta`) follow glibc only for finite arguments.

use core::array;
use core::cmp::Ordering;
use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, LN_2};
use core::ops::{Index, IndexMut};

use core::ffi::c_int;
use num_complex::Complex64;

use crate::xsf::c64::{C64, c64, real_divisor};
use crate::xsf::cephes::consts::MACHEP;
use crate::xsf::cephes::dd_real::{
    DoubleDouble as Dd, INV_FACT, dd, frexp_f64, ldexp_f64, split, two_prod_split, two_sum,
};
use crate::xsf::complex::Num;
use crate::xsf::phase::{Quadrant, cos_dd, reduce_radians_dd};
use crate::xsf::specfun::{SPECFUN_BIG, SPECFUN_BIG_LOG2, SPECFUN_INF, lpmv_degree_step_ratio};
use crate::xsf::stats::INV_SQRT_TAU;
use crate::{consts, utils};

/// A mutable view of a row-major array, like `std::mdspan` with `R` extents and `int` indices
pub(crate) struct Mdspan<'a, T, const R: usize> {
    data: &'a mut [T],
    extents: [usize; R],
}

impl<'a, T, const R: usize> Mdspan<'a, T, R> {
    pub(crate) fn new(data: &'a mut [T], extents: [usize; R]) -> Self {
        assert_eq!(data.len(), extents.iter().product::<usize>());
        Self { data, extents }
    }

    pub(crate) fn extent(&self, r: usize) -> usize {
        self.extents[r]
    }

    fn size(&self) -> usize {
        self.data.len()
    }
}

impl<T> Index<i32> for Mdspan<'_, T, 1> {
    type Output = T;
    fn index(&self, i: i32) -> &T {
        &self.data[i as usize]
    }
}

impl<T> IndexMut<i32> for Mdspan<'_, T, 1> {
    fn index_mut(&mut self, i: i32) -> &mut T {
        &mut self.data[i as usize]
    }
}

impl<T> Index<(i32, i32)> for Mdspan<'_, T, 2> {
    type Output = T;
    fn index(&self, (i, j): (i32, i32)) -> &T {
        &self.data[i as usize * self.extents[1] + j as usize]
    }
}

impl<T> IndexMut<(i32, i32)> for Mdspan<'_, T, 2> {
    fn index_mut(&mut self, (i, j): (i32, i32)) -> &mut T {
        &mut self.data[i as usize * self.extents[1] + j as usize]
    }
}

#[allow(clippy::cast_possible_wrap)]
pub(crate) const fn int(x: usize) -> i32 {
    x as i32
}

/// The `int` product `static_cast<T>(a * b * ...)`, computed in `i64` (instead of `int`) to avoid
/// overflow, so that, unlike a product of `f64`, a zero product is `+0.0`
fn int_product(factors: &[i32]) -> f64 {
    factors
        .iter()
        .fold(1_i64, |p, &x| p.wrapping_mul(i64::from(x))) as f64
}

// recur.h

fn dot<T: Num, const N: usize>(x: &[T; N], y: &[T; N]) -> T {
    let mut res = T::from(0.0);
    for i in 0..N {
        res = res + mul_recurrence_term(x[i], y[i]);
    }

    res
}

// Unlike in xsf, an exact zero coefficient times an infinite (overflowed) value is 0 instead of
// NaN, since the Legendre recurrences use zero coefficients for terms that vanish.
fn mul_recurrence_term<T: Num>(coef: T, value: T) -> T {
    if coef.real() == 0.0 && coef.imag() == 0.0 && is_infinite(value) {
        T::from(0.0)
    } else {
        coef * value
    }
}

/// Whether a part of `x` is infinite.
fn is_infinite<T: Num>(x: T) -> bool {
    x.real().is_infinite() || x.imag().is_infinite()
}

fn forward_recur_shift_left<T: Copy, const K: usize>(res: &mut [T; K]) {
    for k in 1..K {
        res[k - 1] = res[k];
    }
}

fn forward_recur_rotate_left<T: Copy, const K: usize>(res: &mut [T; K]) {
    let tmp = res[0];
    forward_recur_shift_left(res);
    res[K - 1] = tmp;
}

/// Compute a forward recurrence that depends on K previous values.
///
/// - `first`: begin iterator
/// - `last`: end iterator
/// - `r`: recurrence
/// - `res`: values, initialised to the leading K values
/// - `f`: a function to be called as `f(it, res)`
///
/// Returns the leading term of the last step, or zero if only the seeds were visited.
fn forward_recur<T: Num, const K: usize>(
    first: i32,
    last: i32,
    r: impl Fn(i32, &mut [T; K]),
    res: &mut [T; K],
    mut f: impl FnMut(i32, &[T; K]),
) -> T {
    let mut it = first;
    while it.wrapping_sub(first) != int(K) && it != last {
        forward_recur_rotate_left(res);

        f(it, res);
        it = it.wrapping_add(1);
    }

    if last.wrapping_sub(first) > int(K) {
        let mut coef = [T::from(0.0); K];
        let mut previous = T::from(0.0);
        while it != last {
            coef = [T::from(0.0); K];
            r(it, &mut coef);

            let tmp = dot(&coef, res);
            previous = res[K - 1];
            forward_recur_shift_left(res);
            res[K - 1] = tmp;

            f(it, res);
            it = it.wrapping_add(1);
        }
        if !T::COMPLEX {
            return mul_recurrence_term(coef[K - 1], previous);
        }
    }
    T::from(0.0)
}

fn backward_recur<T: Num, const K: usize>(
    first: i32,
    last: i32,
    r: impl Fn(i32, &mut [T; K]),
    res: &mut [T; K],
    mut f: impl FnMut(i32, &[T; K]),
) {
    let mut it = first;
    while it.wrapping_sub(first).wrapping_abs() != int(K) && it != last {
        forward_recur_rotate_left(res);

        f(it, res);
        it = it.wrapping_sub(1);
    }

    if last.wrapping_sub(first).wrapping_abs() > int(K) {
        while it != last {
            let mut coef = [T::from(0.0); K];
            r(it, &mut coef);

            let tmp = dot(&coef, res);
            forward_recur_shift_left(res);
            res[K - 1] = tmp;

            f(it, res);
            it = it.wrapping_sub(1);
        }
    }
}

// legendre.h
//
// The `_t` suffix of the templates with the same name as a public function avoids a name clash.

fn legendre_p_initializer_n<T: Num>(z: T, res: &mut [T; 2]) {
    res[0] = T::from(1.0);
    res[1] = z;
}

fn legendre_p_recurrence_n<T: Num>(z: T, n: i32, res: &mut [T; 2]) {
    let n = f64::from(n);
    let fac0 = -T::from(n - 1.0) / T::from(n);
    let fac1 = T::from(2.0 * n - 1.0) / T::from(n);

    res[0] = degree_n_minus_2_coefficient(fac0, z);
    res[1] = fac1 * z;
}

// Unlike in xsf, drop the term of degree n - 2 at an infinite z, where it is negligible but would
// give inf - inf.
fn degree_n_minus_2_coefficient<T: Num>(fac0: T, z: T) -> T {
    if is_infinite(z) { T::from(0.0) } else { fac0 }
}

// Unlike in xsf, use a separate loop when no zero coefficient can multiply an infinity.
/// Emits the two seeds in `res` at `first` and `first + 1`; `coefficients` overwrites both slots.
#[inline(never)]
fn legendre_p_finite_recur<T: Num>(
    first: i32,
    last: i32,
    coefficients: impl Fn(i32, &mut [T; 2]),
    res: &mut [T; 2],
    mut f: impl FnMut(i32, &[T; 2]),
) -> T {
    f(first, &[res[1], res[0]]);
    f(first + 1, res);

    let mut lead = T::from(0.0);
    let mut coef = [T::from(0.0); 2];
    for j in first + 2..last {
        coefficients(j, &mut coef);
        lead = coef[1] * res[1];
        // Start at +0 like `dot`, so two negative-zero products give +0.
        *res = [res[1], (T::from(0.0) + coef[0] * res[0]) + lead];
        f(j, res);
    }
    lead
}

/// Compute the Legendre polynomial of degree n.
///
/// - `n`: degree of the polynomial
/// - `z`: argument of the polynomial, either real or complex
/// - `f`: a function to be called as `callback(j, res)` for `0 <= j <= n`
/// - `res`: value and derivatives of the polynomial
fn legendre_p_for_each_n<T: Num>(n: i32, z: T, res: &mut [T; 2], f: impl FnMut(i32, &[T; 2])) -> T {
    legendre_p_initializer_n(z, res);

    let last = n.wrapping_add(1);
    let re_n = |n, res: &mut _| legendre_p_recurrence_n(z, n, res);
    // Only z = 0 can give a zero coefficient, and then the recurrence values stay finite.
    if !T::COMPLEX && last > 2 && z.is_finite() {
        return legendre_p_finite_recur(0, last, re_n, res, f);
    }

    forward_recur(0, last, re_n, res, f)
}

/// Compute the Legendre polynomial of degree n.
///
/// - `n`: degree of the polynomial
/// - `z`: argument of the polynomial, either real or complex
///
/// Returns the value of the polynomial
fn legendre_p_t<T: Num>(n: i32, z: T) -> T {
    let mut res_n = [T::from(0.0); 2];
    let lead = legendre_p_for_each_n(n, z, &mut res_n, |_, _| {});

    // Unlike in xsf, replay a cancelled last degree step for real arguments.
    replay_cancelled_degree_step(n, 0, res_n[1], lead, || Dd::new(z.real()))
}

/// Eight-bit threshold for last-step cancellation and estimated precision loss near a pole.
const DEGREE_STEP_CANCELLATION: f64 = utils::pow2(-8);

/// `value`, or the last real degree step (DLMF 14.10.3) in double-double where it cancels
/// `x` is evaluated only for a replay, and may carry more precision than the recurrence used.
fn replay_cancelled_degree_step<T: Num>(
    n: i32,
    m: i32,
    value: T,
    lead: T,
    x: impl FnOnce() -> Dd,
) -> T {
    if T::COMPLEX {
        return value;
    }
    if value.abs() < lead.abs() * DEGREE_STEP_CANCELLATION {
        lead * T::from(lpmv_degree_step_ratio(x(), m.abs(), n))
    } else {
        value
    }
}

/// Compute all Legendre polynomials of degree j, where 0 <= j <= n.
///
/// - `z`: argument of the polynomials, either real or complex
/// - `res`: a view into a multidimensional array with element type T and size n + 1 to store the
///   value of each polynomial
fn legendre_p_all_t<T: Num>(z: T, mut res: Mdspan<'_, T, 1>) {
    let n = int(res.size()) - 1;

    let mut res_n = [T::from(0.0); 2];
    legendre_p_for_each_n(n, z, &mut res_n, |n, res_n| res[n] = res_n[1]);
}

// `NORM` replaces the `assoc_legendre_unnorm_policy` and `assoc_legendre_norm_policy` types

fn assoc_legendre_p_seed_00<const NORM: bool, T: Num>() -> T {
    if NORM {
        T::from(1.0) / T::from(2.0).sqrt()
    } else {
        T::from(1.0)
    }
}

fn assoc_legendre_p_initializer_m_abs_m<const NORM: bool, T: Num>(
    m_signbit: bool,
    z: T,
    one_minus_z2: T,
    branch_cut: i32,
    res: &mut [T; 2],
) {
    let mut w;
    if branch_cut == 3 {
        w = (z - T::from(1.0)).sqrt() * (z + T::from(1.0)).sqrt(); // form for this branch cut
    } else {
        // Unlike in xsf, the seed uses the factored 1 - z^2 near z = +-1.
        w = -one_minus_z2.sqrt(); // form for this branch cut
        if m_signbit {
            w = -w;
        }
    }

    res[0] = assoc_legendre_p_seed_00::<NORM, T>();
    if NORM {
        res[1] = T::from(3.0).sqrt() * w / T::from(2.0);
    } else {
        res[1] = w;

        if m_signbit {
            res[1] = res[1] / 2.0;
        }
    }
}

// Unlike in xsf, compute diagonal factors in real arithmetic.
fn legendre_normalized_diagonal_factor(m_abs: f64) -> f64 {
    (((2.0 * m_abs + 1.0) * (2.0 * m_abs - 1.0)) / (4.0 * m_abs * (m_abs - 1.0))).sqrt()
}

// other square roots can be avoided if each iteration increments by 2
fn assoc_legendre_p_recurrence_m_abs_m<const NORM: bool, T: Num>(
    one_minus_z2: T,
    branch_cut: i32,
    m: i32,
    res: &mut [T; 2],
) {
    // Unlike in xsf, apply the sign and divide in f64.
    let branch_cut_sign = if branch_cut == 3 { -1.0 } else { 1.0 };
    let m_abs = f64::from(m.wrapping_abs());

    let fac = if NORM {
        branch_cut_sign * legendre_normalized_diagonal_factor(m_abs)
    } else if m < 0 {
        branch_cut_sign / ((2.0 * m_abs) * (2.0 * m_abs - 2.0))
    } else {
        branch_cut_sign * ((2.0 * m_abs - 1.0) * (2.0 * m_abs - 3.0))
    };

    res[0] = T::from(fac) * one_minus_z2;
    res[1] = T::from(0.0);
}

// Downscale a growing pair only where its next step could overflow, so products with subnormal
// coordinates keep their bits. With degrees and orders up to k, a step multiplies the pair by less
// than ((2k + 1)(1 + |z|))^2 <= 2^bits.
fn assoc_legendre_headroom<T: Num>(k: i32, z: T) -> (i32, f64) {
    let bits = 2 * frexp_f64((2.0 * f64::from(k) + 1.0) * (1.0 + z.abs())).1;
    (bits, utils::pow2(f64::MAX_EXP - 1 - bits))
}

fn assoc_legendre_p_for_each_m_abs_m<const NORM: bool, T: Num>(
    m: i32,
    z: T,
    branch_cut: i32,
    scaled: bool,
    mut f: impl FnMut(i32, T, i64),
) {
    let mut diagonal = [T::from(0.0); 2];
    // Unlike in xsf, compute 1 - z^2 once, for the order recurrence and the branch-2 seed.
    let mut one_minus_z2 = z.one_minus_square();
    assoc_legendre_p_initializer_m_abs_m::<NORM, T>(
        m < 0,
        z,
        one_minus_z2,
        branch_cut,
        &mut diagonal,
    );
    let mut shift = 0;
    // Unlike in xsf, pre-shift a tiny complex 1 - z^2 and carry the shift as an exponent.
    if T::COMPLEX && scaled {
        let size = one_minus_z2.real().abs().max(one_minus_z2.imag().abs());
        // Leave headroom for the negative-order divisor and both parities.
        if size > 0.0 && size < const { utils::pow2(-SPECFUN_BIG_LOG2 / 2) } {
            // Keep the scaled factor's magnitude below one.
            shift = frexp_f64(size).1.div_euclid(2) + 1;
            diagonal[1] = diagonal[1].ldexp(-shift);
            one_minus_z2 = one_minus_z2.ldexp(-2 * shift);
        }
    }
    let recurrence = |j, c: &mut _| {
        assoc_legendre_p_recurrence_m_abs_m::<NORM, T>(one_minus_z2, branch_cut, j, c);
    };
    if scaled {
        // Unlike in xsf, lift the pair before normalized or unnormalized diagonal seeds underflow.
        let mut exponent = 0;
        let (bits, limit) = assoc_legendre_headroom(m.wrapping_abs(), z);
        legendre_recur_pair(0, m, diagonal, recurrence, |j, pair| {
            let size = pair[0].abs().max(pair[1].abs());
            if size < 1.0 / SPECFUN_BIG {
                *pair = pair.map(|v| v * SPECFUN_BIG);
                exponent -= i64::from(SPECFUN_BIG_LOG2);
            } else if !NORM && size > limit {
                // Unlike in xsf, downscale growing unnormalized diagonal pairs.
                *pair = pair.map(|v| v.ldexp(-bits));
                exponent += i64::from(bits);
            }
            f(j, pair[1], exponent + i64::from(shift) * i64::from(j.wrapping_abs()));
        });
    } else {
        let emit = |j, p: &[T; 2]| f(j, p[1], 0);
        if m >= 0 {
            forward_recur(0, m.wrapping_add(1), recurrence, &mut diagonal, emit);
        } else {
            backward_recur(0, m.wrapping_sub(1), recurrence, &mut diagonal, emit);
        }
    }
}

// Compute the associated Legendre polynomial of degree n and order n.
//
// We need to be careful with complex arithmetic, in particular the square roots
// should not be modified. This is because the sign bit of a real or imaginary part,
// even if it is equal to zero, can affect the branch cut.

fn assoc_legendre_p_initializer_n<const NORM: bool, T: Num>(
    m: i32,
    z: T,
    res_m_abs_m: T,
    res: &mut [T; 2],
) {
    let m_abs = f64::from(m.wrapping_abs());
    let fac = if NORM {
        T::from(2.0 * m_abs + 3.0).sqrt()
    } else {
        // Unlike in xsf, divide the seed factor in f64.
        T::from((2.0 * (m_abs + 1.0) - 1.0) / (m_abs + 1.0 - f64::from(m)))
    };

    res[0] = res_m_abs_m;
    res[1] = mul_recurrence_term(fac * z, res_m_abs_m);
}

// Unlike in xsf, form the normalized degree ratios in f64.
fn legendre_normalized_degree_ratios(n: f64, m: f64) -> (f64, f64) {
    let den = (2.0 * n - 3.0) * (n * n - m * m);
    let prev = n - 1.0;
    (
        (2.0 * n + 1.0) * (prev * prev - m * m) / den,
        (2.0 * n + 1.0) * (4.0 * prev * prev - 1.0) / den,
    )
}

#[inline]
fn sqrt_ratio<T: Num, const WRAPPED: bool>(r: f64) -> T {
    // Unlike in xsf, take nonnegative roots in f64. A wrapped i32::MIN order can give a
    // negative ratio with an imaginary root.
    if WRAPPED && r < 0.0 {
        T::from(r).sqrt()
    } else {
        T::from(r.sqrt())
    }
}

fn assoc_legendre_p_recurrence_n<const NORM: bool, T: Num, const WRAPPED: bool>(
    m: i32,
    z: T,
    n: i32,
    res: &mut [T; 2],
) {
    let (n, m) = (f64::from(n), f64::from(m));
    let (fac0, fac1);
    if NORM {
        let (r0, r1) = legendre_normalized_degree_ratios(n, m);
        fac0 = -T::from(r0.sqrt());
        fac1 = sqrt_ratio::<T, WRAPPED>(r1);
    } else {
        // Unlike in xsf, divide the unnormalized degree ratios in f64.
        fac0 = T::from(-(n + m - 1.0) / (n - m));
        fac1 = T::from((2.0 * n - 1.0) / (n - m));
    }

    res[0] = degree_n_minus_2_coefficient(fac0, z);
    res[1] = fac1 * z;
}

fn assoc_legendre_p_pm1<const NORM: bool, T: Num>(n: i32, m: i32, z: T, res: &mut T) {
    if m == 0 {
        if z.real() >= 0.0 {
            *res = T::from(1.0);
        } else {
            *res = T::from(utils::neg_one_pow(n));
        }
        // Apply normalization for m=0
        if NORM {
            *res = *res * (T::from(2.0 * f64::from(n) + 1.0) / T::from(2.0)).sqrt();
        }
    } else {
        *res = T::from(0.0);
    }
}

/// Real interior degree recurrences stay below 256^n, so finite up to this degree.
const MAX_FINITE_N: i32 = 64;

// Visit the degree recurrence starting from the diagonal value and its scale.
fn assoc_legendre_p_for_each_n_from<
    const NORM: bool,
    T: Num,
    const ALL: bool,
    const WRAPPED: bool,
>(
    n: i32,
    m: i32,
    z: T,
    diagonal: (T, i64),
    scaled: bool,
    mut f: impl FnMut(i32, T),
) -> T {
    // ldexp applies at most three binary64 factors.
    const MAX_SCALE: i64 = 3 * (f64::MAX_EXP as i64 - 1);
    let m_abs = m.wrapping_abs();
    let mut p = [T::from(0.0); 2];
    // Unlike in xsf, scalar calls skip the zero degrees below |m|.
    if ALL {
        for j in 0..m_abs.min(n.saturating_add(1)) {
            f(j, p[1]);
        }
    }
    if m_abs > n {
        return p[1];
    }
    if z.real().abs() == 1.0 && z.imag() == 0.0 {
        // Unlike in xsf, scalar calls evaluate only the requested degree at z = +/-1.
        if !ALL {
            assoc_legendre_p_pm1::<NORM, T>(n, m, z, &mut p[1]);
            return p[1];
        }
        for j in m_abs..=n {
            assoc_legendre_p_pm1::<NORM, T>(j, m, z, &mut p[1]);
            f(j, p[1]);
        }
        return p[1];
    }

    let (mut diagonal, mut exponent) = diagonal;
    // Unlike in xsf, fold a negative complex exponent back into the diagonal where its parts stay
    // normal.
    if T::COMPLEX && exponent < 0 {
        let value = diagonal.ldexp(exponent.clamp(-MAX_SCALE, MAX_SCALE) as i32);
        let normal = |v: f64, d: f64| v.is_normal() || d == 0.0;
        if normal(value.real(), diagonal.real()) && normal(value.imag(), diagonal.imag()) {
            (diagonal, exponent) = (value, 0);
        }
    }
    assoc_legendre_p_initializer_n::<NORM, T>(m, z, diagonal, &mut p);
    let recurrence = |j, c: &mut _| assoc_legendre_p_recurrence_n::<NORM, T, WRAPPED>(m, z, j, c);
    if exponent == 0 && (NORM || !scaled) {
        let last = n.wrapping_add(1);
        let emit = |j, p: &[T; 2]| f(j, p[1]);
        // Unlike in xsf, specialize the degree loop for small real interior inputs.
        let lead = if !T::COMPLEX
            && m_abs >= 0
            && n <= MAX_FINITE_N
            && n - m_abs >= 2
            && z.real().abs() < 1.0
        {
            legendre_p_finite_recur(m_abs, last, recurrence, &mut p, emit)
        } else {
            forward_recur(m_abs, last, recurrence, &mut p, emit)
        };
        // Unlike in xsf, replay a cancelled last degree step for real arguments.
        if ALL {
            p[1]
        } else {
            replay_cancelled_degree_step(n, m, p[1], lead, || Dd::new(z.real()))
        }
    } else {
        // Unlike in xsf, retain the scale as the degree recurrence grows (DLMF 14.10.3).
        let (bits, limit) = assoc_legendre_headroom(n, z);
        let (p, coefficient) = legendre_recur_pair(m_abs, n, p, recurrence, |j, pair| {
            if (!NORM || exponent < 0) && j != n && pair[0].abs().max(pair[1].abs()) > limit {
                *pair = pair.map(|v| v.ldexp(-bits));
                exponent += i64::from(bits);
            }
            if ALL {
                f(j, pair[1].ldexp(exponent.clamp(-MAX_SCALE, MAX_SCALE) as i32));
            }
        });
        // Check and replay in the common scale before rounding the final value.
        let value = if ALL {
            p[1]
        } else {
            replay_cancelled_degree_step(n, m, p[1], coefficient * p[0], || Dd::new(z.real()))
        };
        value.ldexp(exponent.clamp(-MAX_SCALE, MAX_SCALE) as i32)
    }
}

// The degree-recurrence seed and coefficient sums are at most (n + 1)^2.
const RECURRENCE_OVERFLOW_MARGIN: i32 = 2;

/// Bound the real Ferrers |P_n^m| by (n + 1)^|m|, with two powers for recurrence intermediates.
#[cold]
fn assoc_legendre_may_overflow(n: i32, order: i32) -> bool {
    let bits = (n.unsigned_abs() + 1).ilog2() + 1;
    (i64::from(order) + i64::from(RECURRENCE_OVERFLOW_MARGIN)) * i64::from(bits)
        >= i64::from(f64::MAX_EXP - 1)
}

/// Test the scaling bounds for one order or for both signs.
// Unlike in xsf, scale diagonals that can underflow, or can lead to overflow.
fn assoc_legendre_scale_diagonal<const NORM: bool, T: Num>(
    n: i32,
    m: i32,
    z: T,
    branch_cut: i32,
    check_overflow: bool,
) -> bool {
    #[expect(clippy::cast_possible_wrap, reason = "binary64 precision fits i32")]
    const SMALL_ORDER: i32 = f64::MANTISSA_DIGITS.next_power_of_two() as i32;
    const MIN_NORMAL_EXP: i32 = f64::MIN_EXP - 1;
    // Speed shortcut: allow log2(2 |m|) bits per order for the negative-order divisor.
    #[expect(clippy::cast_possible_wrap, reason = "logarithm fits i32")]
    const FAR_DISTANCE: f64 =
        utils::pow2(2 * (MIN_NORMAL_EXP / SMALL_ORDER + 1 + SMALL_ORDER.ilog2() as i32));
    // Below this degree, the overflow bound is safe for orders up to SMALL_ORDER.
    const SMALL_DEGREE: i32 =
        (1 << ((f64::MAX_EXP - 1) / (SMALL_ORDER + RECURRENCE_OVERFLOW_MARGIN))) - 1;
    let order = m.wrapping_abs();
    if T::COMPLEX {
        let x = z.real().abs();
        if (order <= SMALL_ORDER && (NORM || n < SMALL_DEGREE) && x <= 1.0 - FAR_DISTANCE)
            || order < 2
            || order > n
        {
            return false;
        }
        if !NORM
            && check_overflow
            && x < 1.0
            && z.imag().abs() < 1.0
            && assoc_legendre_may_overflow(n, order)
        {
            return true;
        }
        // Off Re z = +-1, the endpoint distance is at least 2^-53.
        if order < SMALL_ORDER / 2 && x != 1.0 {
            return false;
        }
        // The farther endpoint has distance at least one, so this bounds |1 - z^2| below.
        let distance = (1.0 - x).abs().max(z.imag().abs());
        let divisor = if m < 0 && !NORM {
            2.0 * f64::from(order)
        } else {
            1.0
        };
        // Allow one bit for the normalized seed constant.
        return distance > 0.0
            && f64::from(order) * (distance.log2() - 2.0 * divisor.log2())
                < 2.0 * f64::from(MIN_NORMAL_EXP + i32::from(NORM));
    }
    // Off z = +-1, orders below 32 lose at most 31 * (53 + 12) / 2 bits. i32::MIN wraps.
    if (NORM && branch_cut != 2) || order < SMALL_ORDER / 2 {
        return false;
    }
    if !NORM {
        if order <= SMALL_ORDER && n < SMALL_DEGREE && z.real().abs() <= 1.0 - FAR_DISTANCE {
            return false;
        }
        // Skip scaling for orders above the degree.
        if order > n {
            return false;
        }
        if check_overflow && z.real().abs() < 1.0 && assoc_legendre_may_overflow(n, order) {
            return true;
        }
        // Lower bounds use the nearer endpoint and the largest negative-order divisor.
        let distance = (1.0 - z.real().abs()).abs();
        let order = f64::from(order);
        let divisor = if m < 0 { 2.0 * order } else { 1.0 };
        return distance > 0.0
            && order * (distance / (divisor * divisor)).log2() < 2.0 * f64::from(MIN_NORMAL_EXP);
    }
    if z.abs() >= 1.0 {
        return false;
    }
    // For binary64 |z| < 1, 1 - z² is at least 2^-52, so orders below 32 are safe.
    // Scale before the factor (1 - z²)^(|m|/2) reaches the subnormal range.
    let x = z.real();
    f64::from(order) * (1.0 - x * x).log2() < -2000.0
}

/// Compute the associated Legendre polynomial of degree n and order m.
fn assoc_legendre_p_t<const NORM: bool, T: Num, const WRAPPED: bool>(
    n: i32,
    m: i32,
    z: T,
    branch_cut: i32,
) -> T {
    let scale = assoc_legendre_scale_diagonal::<NORM, T>(n, m, z, branch_cut, m >= 0);
    let mut diagonal = (T::from(0.0), 0);
    // Unlike in xsf, use the order-zero seed directly.
    if m == 0 {
        diagonal.0 = assoc_legendre_p_seed_00::<NORM, T>();
    } else {
        assoc_legendre_p_for_each_m_abs_m::<NORM, T>(m, z, branch_cut, scale, |_, v, e| {
            diagonal = (v, e);
        });
    }
    assoc_legendre_p_for_each_n_from::<NORM, T, false, WRAPPED>(n, m, z, diagonal, scale, |_, _| {})
}

/// Compute all associated Legendre polynomials of degree j and order i, where 0 <= j <= n and
/// -m <= i <= m.
fn assoc_legendre_p_all_t<const NORM: bool, T: Num, U: From<T>>(
    z: T,
    branch_cut: i32,
    mut res: Mdspan<'_, U, 2>,
) {
    let n = int(res.extent(0)) - 1;
    let extent1 = int(res.extent(1));
    let m = (extent1 - 1) / 2;
    let limit = m.min(n);
    // Unlike in xsf, check negative-order underflow and positive-order overflow.
    let limit = if NORM { limit } else { limit.wrapping_neg() };
    let scale = assoc_legendre_scale_diagonal::<NORM, T>(n, limit, z, branch_cut, true);
    // Unlike in xsf, compute the order-zero column once.
    for (order, skip_zero) in [(m, true), (m.wrapping_neg(), false)] {
        assoc_legendre_p_for_each_m_abs_m::<NORM, T>(order, z, branch_cut, scale, |m, v, e| {
            if skip_zero && m == 0 {
                return;
            }
            let column = if m >= 0 { m } else { m + extent1 };
            assoc_legendre_p_for_each_n_from::<NORM, T, true, false>(
                n,
                m,
                z,
                (v, e),
                scale,
                |n, v| {
                    res[(n, column)] = v.into();
                },
            );
        });
    }
}

fn sph_legendre_p_initializer_m_abs_m<T: Num>(m_signbit: bool, theta_sin: T, res: &mut [T; 2]) {
    let fac0 = T::from(1.0) / (T::from(2.0) * T::from(consts::SQRT_PI));
    let mut fac1 = -T::from(3.0).sqrt() / (T::from(2.0) * T::from(consts::SQRT_TAU_DOWN));
    if m_signbit {
        fac1 = -fac1;
    }

    res[0] = fac0;
    res[1] = fac1 * theta_sin.abs();
}

fn sph_legendre_p_recurrence_m_abs_m<T: Num>(theta_sin: T, m: i32, res: &mut [T; 2]) {
    let m_abs = f64::from(m.wrapping_abs());

    let fac = T::from(legendre_normalized_diagonal_factor(m_abs));

    res[0] = fac * theta_sin * theta_sin;
    res[1] = T::from(0.0);
}

fn sph_legendre_p_for_each_m_abs_m<T: Num>(m: i32, theta: T, mut f: impl FnMut(i32, T, i64)) {
    let m_signbit = m < 0;
    let mut theta_sin = theta.sin();
    let mut sine_exponent = None;
    let mut res = [T::from(0.0); 2];

    // Unlike in xsf, keep the scale of small diagonal seeds through the degree recurrence.
    // The normalized diagonal (DLMF 14.7.10 and 14.30.1) has magnitude at least
    // |sin(θ)|^|m| / √(4π).
    if m != i32::MIN && m != 0 {
        // The larger component gives a lower bound on the magnitude.
        let sin = theta_sin.real().abs().max(theta_sin.imag().abs());
        // For a subnormal sine the exponent field is zero, which also takes this path.
        let exponent = i64::from(((sin.to_bits() >> 52) & 0x7ff) as u16) - 1023;
        let order = m.unsigned_abs();
        if exponent * i64::from(order) < -i64::from(SPECFUN_BIG_LOG2) {
            let sin = theta_sin.abs();
            // Limit complex rescaling to powers that lose at least half their bits to underflow.
            let limit = if T::COMPLEX {
                f64::from(f64::MIN_EXP - 1) - f64::from(f64::MANTISSA_DIGITS / 2)
            } else {
                -f64::from(SPECFUN_BIG_LOG2)
            };
            if sin != 0.0 && sin.log2() * f64::from(order) < limit {
                let (_, exponent) = frexp_f64(sin);
                theta_sin = theta_sin.ldexp(-exponent);
                sine_exponent = Some(i64::from(exponent));
            }
        }
    }

    sph_legendre_p_initializer_m_abs_m(m_signbit, theta_sin, &mut res);
    let coefficients = |j, c: &mut _| sph_legendre_p_recurrence_m_abs_m(theta_sin, j, c);
    if let Some(exponent) = sine_exponent {
        let mut scales = [0, exponent];
        legendre_recur_pair(0, m, res, coefficients, |j, p| {
            if j.unsigned_abs() >= 2 {
                let mut scale = scales[0] + 2 * exponent;
                if p[1].abs() < 1.0 / SPECFUN_BIG {
                    p[1] = p[1] * SPECFUN_BIG;
                    scale -= i64::from(SPECFUN_BIG_LOG2);
                }
                scales = [scales[1], scale];
            }
            f(j, p[1], scales[usize::from(j != 0)]);
        });
    } else {
        let emit = |j, p: &[T; 2]| f(j, p[1], 0);
        if m >= 0 {
            forward_recur(0, m.wrapping_add(1), coefficients, &mut res, emit);
        } else {
            backward_recur(0, m.wrapping_sub(1), coefficients, &mut res, emit);
        }
    }
}

// Unlike in xsf, let a Legendre recurrence carry its scale between steps.
// Return the final pair and its leading coefficient, or zero for a seed.
fn legendre_recur_pair<T: Num>(
    first: i32,
    last: i32,
    mut p: [T; 2],
    coefficients: impl Fn(i32, &mut [T; 2]),
    mut emit: impl FnMut(i32, &mut [T; 2]),
) -> ([T; 2], T) {
    let mut c = [T::from(0.0); 2];
    p.swap(0, 1);
    emit(first, &mut p);
    if first != last {
        let step = if first < last { 1 } else { -1 };
        let mut j = first + step;
        p.swap(0, 1);
        emit(j, &mut p);
        while j != last {
            j += step;
            c = [T::from(0.0); 2];
            coefficients(j, &mut c);
            p = [p[1], dot(&c, &p)];
            emit(j, &mut p);
        }
    }
    (p, c[1])
}

fn sph_legendre_p_initializer_n<T: Num>(m: i32, theta_cos: T, res_m_abs_m: T, res: &mut [T; 2]) {
    let fac = T::from(2.0 * f64::from(m.wrapping_abs()) + 3.0).sqrt();

    res[0] = res_m_abs_m;
    res[1] = fac * theta_cos * res_m_abs_m;
}

fn sph_legendre_p_recurrence_n<T: Num>(m: i32, theta_cos: T, n: i32, res: &mut [T; 2]) {
    let (r0, r1) = legendre_normalized_degree_ratios(f64::from(n), f64::from(m));
    let fac1 = sqrt_ratio::<T, true>(r1);

    res[0] = -T::from(r0.sqrt());
    res[1] = fac1 * theta_cos;
}

#[test]
fn test_wrapped_order_imaginary_coefficient() {
    let mut assoc = [C64::ZERO; 2];
    let mut sph = [C64::ZERO; 2];
    assoc_legendre_p_recurrence_n::<true, _, true>(i32::MIN, C64::ONE, -2, &mut assoc);
    sph_legendre_p_recurrence_n(i32::MIN, C64::ONE, -2, &mut sph);
    // The radicand rounds to -15 * 2^-62.
    let expected = 15.0_f64.sqrt() * utils::pow2(-31);
    for coefficient in [assoc[1], sph[1]] {
        assert_eq!(coefficient.re.to_bits(), 0.0_f64.to_bits());
        assert_eq!(coefficient.im.to_bits(), expected.to_bits());
    }
}

/// One bit beyond the exponent range shifts even MAX below half the least subnormal.
fn sph_exponent(scale: i64) -> i32 {
    const LIMIT: i64 = (f64::MAX_EXP - consts::MIN_SUBNORMAL_EXP + 1) as i64;
    scale.clamp(-LIMIT, LIMIT) as i32
}

// Send each mantissa and its scale to the consumer so the harmonic phase can be
// applied before rounding.
fn sph_legendre_p_for_each_n_from<const SCALAR: bool, T: Num>(
    n: i32,
    m: i32,
    theta: T,
    theta_cos: T,
    diagonal: (T, i64),
    mut f: impl FnMut(i32, T, i32),
) {
    let m_abs = m.wrapping_abs();
    for j in 0..m_abs.min(n.saturating_add(1)) {
        f(j, T::from(0.0), 0);
    }
    if m_abs > n {
        return;
    }

    let (mut diagonal, mut scale) = diagonal;
    if scale != 0 {
        let unscaled = diagonal.ldexp(sph_exponent(scale));
        if unscaled.abs() >= 1.0 / SPECFUN_BIG {
            (diagonal, scale) = (unscaled, 0);
        }
    }
    let mut p = [T::from(0.0); 2];
    sph_legendre_p_initializer_n(m, theta_cos, diagonal, &mut p);
    let recurrence = |n, coefficients: &mut _| {
        sph_legendre_p_recurrence_n(m, theta_cos, n, coefficients);
    };
    // Unlike in xsf, rescale the degree recurrence (DLMF 14.10.3) as its mantissas grow.
    let rescale = |pair: &mut [T; 2], scale: &mut i64| {
        *pair = pair.map(|x| x / SPECFUN_BIG);
        *scale += i64::from(SPECFUN_BIG_LOG2);
    };
    // Unlike in xsf, replay the last real degree step using a double-double cosine if it cancels.
    let replay_last = SCALAR && !T::COMPLEX;
    let cosine = || cos_dd(theta.real());
    // At x = |cos θ| = 1 the polynomial part has log derivative (n-|m|)(n+|m|+1)/(2|m|+2) (DLMF
    // 14.3.4). Estimate the loss in units of ε for a mean rounding error of a quarter ulp (ε/8 just
    // below 1).
    let order = f64::from(m.unsigned_abs());
    let degree = f64::from(n);
    let per_step = (degree + order + 1.0) / (2.0 * order + 2.0);
    let loss = (degree - order) * per_step / 8.0;
    // Unlike in xsf, take first differences after dividing out the polynomial part at the nearer
    // pole, restoring its scale and sign at each step (DLMF 14.10.3, 14.30.1, 14.7.17).
    if !T::COMPLEX
        && theta_cos.abs() >= 1.0 - DEGREE_STEP_CANCELLATION
        && loss >= 1.0 / DEGREE_STEP_CANCELLATION
    {
        // Compare both forms when the estimated cosine error per step is within the roundoff of one
        // update. Count potentially inexact operations (4 for factor, 6 for diff and 3 for value).
        const STEP_ROUNDOFF: f64 = (4.0 + 6.0 + 3.0) * MACHEP;
        let gap = theta.real().sin().powi(2) / (1.0 + theta_cos.abs());
        let compare = (gap - (1.0 - theta_cos.abs())).abs() * per_step <= STEP_ROUNDOFF;
        let (mut value, mut diff) = (diagonal.real(), 0.0);
        f(m_abs, diagonal, sph_exponent(scale));
        for j in m_abs + 1..=n {
            let k = f64::from(j);
            let odd = 2.0 * k - 1.0;
            let ratio = (odd + 2.0) / (odd * (k - order) * (k + order));
            let factor = ratio.sqrt().copysign(theta_cos.real());
            diff = (k - order - 1.0) * factor * diff - odd * gap * factor * value;
            value = (k + order) * factor * value + diff;
            if compare && j > m_abs + 1 {
                let mut c = [T::from(0.0); 2];
                recurrence(j, &mut c);
                p = [p[1], dot(&c, &p)];
            }
            if value.abs() > SPECFUN_BIG {
                rescale(&mut p, &mut scale);
                value /= SPECFUN_BIG;
                diff /= SPECFUN_BIG;
            }
            if !SCALAR || j == n {
                // Keep the ordinary result within the first-difference error: a mean rounding per
                // step and one rounding per order from the sines in the diagonal.
                let tolerance = (k + order) * (MACHEP / 2.0) * value.abs();
                let ordinary = p[1].real();
                let close = compare && (ordinary - value).abs() <= tolerance;
                let y = if close { ordinary } else { value };
                let y = if SCALAR {
                    let lead = (value - diff) * odd * theta_cos.abs() / (k + order);
                    replay_cancelled_degree_step(n, m, y, lead, cosine)
                } else {
                    y
                };
                f(j, T::from(y), sph_exponent(scale));
            }
        }
    } else if scale == 0 {
        if replay_last {
            // Keep the last lead coefficient so the replay need not recompute its square roots.
            let lead = forward_recur(m_abs, n.wrapping_add(1), recurrence, &mut p, |_, _| {});
            f(n, replay_cancelled_degree_step(n, m, p[1], lead, cosine), 0);
        } else {
            forward_recur(m_abs, n.wrapping_add(1), recurrence, &mut p, |n, p| f(n, p[1], 0));
        }
    } else {
        let (p, coefficient) = legendre_recur_pair(m_abs, n, p, recurrence, |j, p| {
            if p[0].abs().max(p[1].abs()) > SPECFUN_BIG {
                rescale(p, &mut scale);
            }
            if !replay_last {
                f(j, p[1], sph_exponent(scale));
            }
        });
        if replay_last {
            // Check and replay in the common scale before rounding the final value.
            let value = replay_cancelled_degree_step(n, m, p[1], coefficient * p[0], cosine);
            f(n, value, sph_exponent(scale));
        }
    }
}

/// A 26-bit head and a tail, so that products of heads are exact.
type Pair = [f64; 2];

/// A pair and its rounded reciprocal
type Divisor = (Pair, f64);

const PAIR_ONE: Divisor = ([1.0, 0.0], 1.0);

/// The product as an unevaluated sum
fn pair_mul(x: Pair, y: Pair) -> (f64, f64) {
    (x[0] * y[0], (x[0] + x[1]) * y[1] + x[1] * y[0])
}

/// The quotient of an unevaluated sum
fn pair_div((sum, tail): (f64, f64), (y, inv): Divisor) -> Pair {
    let head = split((sum + tail) * inv).0;
    [head, ((sum - head * y[0]) + (tail - head * y[1])) * inv]
}

/// The square root of an exactly representable value
fn pair_sqrt(square: f64) -> Divisor {
    let root = square.sqrt();
    let (head, tail) = split(root);
    let half_inv = 0.5 / root;
    // Expand (square - head²) / (root + head).
    let tail = (square - head * head) * half_inv * (1.0 + tail * half_inv);
    ([head, tail], 2.0 * half_inv)
}

/// Advance y_n = P_n^(m) / sqrt(n + 1/2) by one degree for consecutive orders (DLMF 14.10.3):
///
/// sqrt(n² - m²) y_n = (2n - 1) cos(θ) y_{n-1} - sqrt((n - 1)² - m²) y_{n-2}
//
// Without inlining, the slices are known not to overlap, so that the loop vectorizes.
#[inline(never)]
fn sph_legendre_degree_step(
    degree: f64,
    slope: Pair,
    y: &mut [f64],
    dy: &mut [f64],
    prev: &mut [f64],
    dprev: &mut [f64],
    root: &mut [f64],
    droot: &mut [f64],
) {
    let state = y
        .iter_mut()
        .zip(dy)
        .zip(prev)
        .zip(dprev)
        .zip(root)
        .zip(droot);
    for (m, (((((y, dy), prev), dprev), root), droot)) in state.enumerate() {
        let order = m as f64;
        let (lead, dlead) = pair_mul(slope, [*y, *dy]);
        let (last, dlast) = pair_mul([*root, *droot], [*prev, *dprev]);
        let (sum, err) = two_sum(lead, -last);
        let divisor = pair_sqrt((degree - order) * (degree + order));
        (*prev, *dprev) = (*y, *dy);
        [*y, *dy] = pair_div((sum, err + (dlead - dlast)), divisor);
        [*root, *droot] = divisor.0;
    }
}

/// `sph_legendre_p_for_each_n_m` for a finite real angle
//
// Unlike in xsf, recur in degree for all orders at once, and carry the rounding errors.
fn sph_legendre_p_for_each_n_m_real<U: Copy>(
    n: i32,
    m: i32,
    theta: f64,
    prepare_order: impl Fn(i32) -> U,
    mut f: impl FnMut(i32, U, f64, i32),
) {
    let pair = |x: Dd| pair_div((x.hi, x.lo), PAIR_ONE);
    let (angle, q) = reduce_radians_dd(theta);
    // sinc(θ) = Σ (-θ²)^k / (2k + 1)! for |θ| ≤ π/4: the terms from k = 5 are below 2^-28, so that
    // f64 suffices for them, and those from k = 11 are below 2^-81.
    let square = -(angle * angle);
    let coeff = |k: usize| INV_FACT[2 * k + 1];
    let tail = (5..11)
        .rev()
        .fold(0.0, |sum, k| coeff(k).hi + sum * square.hi);
    let sinc = (0..5)
        .rev()
        .fold(Dd::new(tail), |sum, k| coeff(k) + sum * square);
    let sin = angle * sinc;
    let (cos, sin) = Quadrant::from_index(q as u64).rotate(sin, (Dd::ONE - sin * sin).sqrt());
    let (cos, neg_sin) = (pair(cos), pair(-sin.abs()));

    let orders: Vec<_> = (0..=m)
        .map(|m| {
            let positive = prepare_order(m);
            (m, positive, if m > 0 { prepare_order(-m) } else { positive })
        })
        .collect();
    let columns = m.min(n) as usize + 1;
    // The pairs for y_{n-1}, y_{n-2} and the root in the last term.
    let mut state = vec![0.0; 6 * columns];
    let mut fields = state.chunks_exact_mut(columns);
    let mut state: [_; 6] = array::from_fn(|_| fields.next().unwrap());
    let mut scales = vec![0_i64; columns];
    let (mut diagonal, mut scale) = (pair(INV_SQRT_TAU), 0);
    for n in 0..=n {
        let degree = f64::from(n);
        let odd = 2.0 * degree - 1.0;
        let slope = pair_div(pair_mul(cos, [odd, 0.0]), PAIR_ONE);
        let len = columns.min(n as usize);
        // Slice each field by itself, because `[_; 6]::map` is not always inlined.
        let [y, dy, prev, dprev, root, droot] = &mut state;
        sph_legendre_degree_step(
            degree,
            slope,
            &mut y[..len],
            &mut dy[..len],
            &mut prev[..len],
            &mut dprev[..len],
            &mut root[..len],
            &mut droot[..len],
        );

        // Append y_n for m = n and advance to m = n + 1 (DLMF 14.7.10), scaled to avoid underflow.
        if len < columns {
            [state[0][len], state[1][len]] = diagonal;
            scales[len] = scale;
            let product = pair_div(pair_mul(diagonal, neg_sin), PAIR_ONE);
            diagonal = pair_div(pair_mul(product, pair_sqrt(odd + 2.0).0), pair_sqrt(odd + 3.0));
            if diagonal[0].abs() < utils::pow2(-SPECFUN_BIG_LOG2 / 2) {
                diagonal = diagonal.map(|x| x * SPECFUN_BIG);
                scale -= i64::from(SPECFUN_BIG_LOG2);
            }
        }

        let (norm, _) = pair_sqrt(degree + 0.5);
        for (i, &(m, positive, negative)) in orders.iter().enumerate() {
            let (mut p, mut scale) = (0.0, 0);
            if m <= n {
                // Without a scale |y_n| < 1.
                if scales[i] != 0 {
                    if state[0][i].abs() > SPECFUN_BIG {
                        for x in &mut state[..4] {
                            x[i] /= SPECFUN_BIG;
                        }
                        scales[i] += i64::from(SPECFUN_BIG_LOG2);
                    }
                    scale = sph_exponent(scales[i]);
                }
                let (head, tail) = pair_mul([state[0][i], state[1][i]], norm);
                p = head + tail;
            }
            f(n, positive, p, scale);
            if m > 0 {
                // Adding 0.0 turns -0.0 into 0.0.
                f(n, negative, utils::neg_if_odd(m, p) + 0.0, scale);
            }
        }
    }
}

pub(crate) fn sph_legendre_p_for_each_n_m<T: Num, U: Copy>(
    n: i32,
    m: i32,
    theta: T,
    prepare_order: impl Fn(i32) -> U,
    mut f: impl FnMut(i32, U, T, i32),
) {
    // Unlike in xsf, compensate the rounding errors for a real angle, if the table has at least two
    // degree steps per unit of angle cost.
    let columns = f64::from(m.min(n)) + 1.0;
    let steps = columns * (f64::from(n) - 0.5 * (columns - 1.0));
    let angle = theta.real();
    // For |θ| ≥ 1 / SPECFUN_BIG, one rescaling per order keeps a nonzero diagonal and tail normal.
    let in_range = angle == 0.0 || (1.0 / SPECFUN_BIG..f64::INFINITY).contains(&angle.abs());
    if !T::COMPLEX && in_range && steps >= 2.0 * ANGLE_COST {
        let emit = |n, order_data, p, scale| f(n, order_data, T::from(p), scale);
        return sph_legendre_p_for_each_n_m_real(n, m, angle, prepare_order, emit);
    }
    // Unlike in xsf, reuse the cosine for every order.
    let theta_cos = theta.cos();
    for order in [m, m.wrapping_neg()] {
        sph_legendre_p_for_each_m_abs_m(order, theta, |m, p, scale| {
            let order_data = prepare_order(m);
            let emit = |n, p, scale| f(n, order_data, p, scale);
            sph_legendre_p_for_each_n_from::<false, _>(n, m, theta, theta_cos, (p, scale), emit);
        });
    }
}

/// Budget for a double-double angle reduction, in degree steps.
const ANGLE_COST: f64 = 64.0;

/// Seeds proportional to P_n and its angle derivative P_n^1, and their normalization.
fn sph_legendre_seeds(nu: f64, angle: Dd, cot: Dd) -> (Dd, Dd, Dd) {
    let phase = angle * nu - Dd::FRAC_PI_2.mul_pwr2(0.5);
    let (r, q) = reduce_radians_dd(phase.hi);
    let (c, s) = Quadrant::from_index(q as u64).cos_sin_dd(r + phase.lo);

    // P_n - 2i Q_n/π is proportional to exp(i phase) F(1/2, 1/2; ν+1; z) / √sin θ (DLMF 14.13.1-2,
    // 15.8.1). Expand the integrand in 15.6.1 through degree 23. For ν sin θ >= 32 the first
    // omitted term is bounded by 24!/64^24 < 2^-64.
    let z = c64(0.5, -0.5 * cot.hi);
    let (mut term, mut sum, mut deriv) = (C64::ONE, C64::ZERO, C64::ZERO);
    for k in 1..24 {
        let j = f64::from(k);
        term *= z * ((j - 0.5).powi(2) / (j * (nu + j)));
        sum += term;
        deriv += term * j;
    }
    let a = Dd::ONE + sum.re;
    let b = sum.im;
    let d = deriv * c64(-cot.hi, 1.0);
    let p = c * a - s * b;
    let dp = -(s * a + c * b) * nu - cot * p * 0.5 + (c * d.re - s * d.im);
    // The Wronskian fixes the common scale without a gamma ratio (DLMF 14.2.4).
    let w = (a * a + b * b) * nu + (a * d.im - b * d.re);
    (p, dp, w)
}

/// Recur in order (DLMF 14.10.1). The squared spherical weights have ratio a_k = (n+k)(n-k+1) from
/// order k-1 to k.
fn sph_legendre_order(n: i32, m: i32, theta: f64, start: Option<i32>) -> (f64, i32) {
    const SHIFT: i32 = SPECFUN_BIG_LOG2 / 2;
    let order = m.abs();
    let degree = f64::from(n);
    let (angle, q) = reduce_radians_dd(theta);
    let (x, s) = Quadrant::from_index(q as u64).cos_sin_dd(angle);
    let cot = x.abs().div_corrected(s.abs());
    // Reflect the angle and restore the order sign (DLMF 14.7.17, 14.9.3).
    let parity = m.max(0) + if x.hi < 0.0 { n - order } else { 0 };
    // Unlike in xsf, carry the rounding errors separately until rescaling or normalization. Split
    // products avoid libm calls without native FMA. Only the leading words need exact residuals.
    // Rescaling regularly folds the accumulated corrections back into those words.
    let mul = |x: Dd, y: Dd| {
        let (p, e) = two_prod_split(x.hi, y.hi);
        dd(p, e + (x.hi * y.lo + x.lo * y.hi))
    };
    let add = |x: Dd, y: Dd| {
        let (s, e) = two_sum(x.hi, y.hi);
        dd(s, e + (x.lo + y.lo))
    };
    let normalize = |x: Dd| {
        let (hi, lo) = two_sum(x.hi, x.lo);
        dd(hi, lo)
    };
    let ratio = |j| Dd::new((degree + j) * (degree - j + 1.0));
    let step = |j, a, p, prev: Dd| {
        let lead = mul(cot.mul_pwr2(2.0), Dd::new(j));
        (add(mul(lead, p), -prev), mul(a, p))
    };
    let mut weight = Dd::ONE;
    let Some(start) = start else {
        let angle = if q % 2 == 0 {
            angle.abs()
        } else {
            Dd::FRAC_PI_2 - angle.abs()
        };
        let nu = degree + 0.5;
        let (mut p, mut prev, w) = sph_legendre_seeds(nu, angle, cot);
        // Advance (-1)^k P_n^k, folding the coefficient of the previous order into prev.
        for k in 1..=order {
            let j = f64::from(k);
            let a = ratio(j);
            (p, prev) = step(j - 1.0, a, p, prev);
            weight = mul(weight, a);
            if weight.hi > SPECFUN_BIG {
                p = normalize(p).mul_pwr2(utils::pow2(-SHIFT));
                prev = normalize(prev).mul_pwr2(utils::pow2(-SHIFT));
                weight = normalize(weight).mul_pwr2(1.0 / SPECFUN_BIG);
            }
        }
        let norm = Dd::new(nu)
            .div_corrected(normalize(weight) * s.abs() * w)
            .sqrt();
        let y = (normalize(p) * norm).div_corrected(Dd::FRAC_PI_2.mul_pwr2(2.0));
        return (utils::neg_if_odd(parity, y.hi), 0);
    };

    // Miller recurrence with addition theorem normalization (DLMF 14.30.9).
    let mut value = Dd::ZERO;
    let mut scale = 0_i64;
    let (mut p, mut next, mut sum) = (Dd::ONE, Dd::ZERO, Dd::ZERO);
    for k in (1..=start).rev() {
        if k == order {
            value = p;
        }
        let j = f64::from(k);
        let a = ratio(j);
        if k <= order {
            weight = weight * a;
            if weight.hi > SPECFUN_BIG {
                weight = weight.mul_pwr2(1.0 / SPECFUN_BIG);
                scale += i64::from(SHIFT);
            }
        }
        // Carry the sum of squares in units of the current squared weight and fold a_k into next.
        sum = mul(add(sum, mul(p, p)), a);
        (p, next) = step(j, a, p, next);
        if p.hi.abs() > utils::pow2(SHIFT) || sum.hi > SPECFUN_BIG {
            p = normalize(p).mul_pwr2(utils::pow2(-SHIFT));
            next = normalize(next).mul_pwr2(utils::pow2(-SHIFT));
            sum = normalize(sum).mul_pwr2(1.0 / SPECFUN_BIG);
            if k <= order {
                scale -= i64::from(SHIFT);
            }
        }
    }
    let (p, sum) = (normalize(p), normalize(sum));
    let value = if m == 0 { p } else { normalize(value) };
    let norm = (p * p + sum.mul_pwr2(2.0)) * Dd::FRAC_PI_2.mul_pwr2(8.0);
    let y = value * (weight * (2.0 * degree + 1.0)).div_corrected(norm).sqrt();
    (utils::neg_if_odd(parity, y.hi), sph_exponent(scale))
}

pub(crate) fn sph_legendre_p_scaled<T: Num>(n: i32, m: i32, theta: T) -> (T, i32) {
    // Unlike in xsf, recur in order to avoid amplifying the rounding of cos θ with degree. Budget
    // two degree steps per compensated order step and ANGLE_COST per angle reduction. Keep a_k
    // exact in f64.
    let degree = f64::from(n);
    let order = f64::from(m.unsigned_abs());
    let budget = (degree - ANGLE_COST) / 2.0;
    if !T::COMPLEX && budget >= order + 8.0 && degree * (degree + 1.0) <= 2.0 / f64::EPSILON {
        let s = theta.real().sin().abs();
        // For k >= t, a_k <= (n+1)² cos² θ, so once 2k >= (r + 1/r)t the normalized order ratio is
        // at most r and the error contracts by r² per step. Each start allows 64 bits of
        // truncation: r^(2 extra) = 2^-64.
        let t = (degree + 1.0) * s;
        let start = |r: f64, extra| (0.5 * (r + r.recip()) * t).ceil().max(order) + extra;
        let start = start(FRAC_1_SQRT_2, 64.0)
            .min(start(0.5, 32.0))
            .min(start(0.25, 16.0))
            .min(start(0.0625, 8.0));
        // Reserve half the rescaling interval for the cotangent.
        if s >= utils::pow2(-SPECFUN_BIG_LOG2 / 4) && start <= budget {
            let (y, scale) = sph_legendre_order(n, m, theta.real(), Some(start as i32));
            return (T::from(y), scale);
        }
        // Unlike in xsf, ascend from asymptotic seeds only on the oscillatory side of the turning
        // point, where the desired solution is not recessive. The seeds reduce the angle a second
        // time.
        if degree >= 2.0 * ANGLE_COST + 2.0 * order && degree * s >= order.max(32.0) {
            let (y, scale) = sph_legendre_order(n, m, theta.real(), None);
            return (T::from(y), scale);
        }
    }
    let mut diagonal = (T::from(0.0), 0);
    sph_legendre_p_for_each_m_abs_m(m, theta, |_, p, scale| diagonal = (p, scale));
    let mut result = (T::from(0.0), 0);
    let emit = |_, p, scale| result = (p, scale);
    sph_legendre_p_for_each_n_from::<true, _>(n, m, theta, theta.cos(), diagonal, emit);
    result
}

fn sph_legendre_p_t<T: Num>(n: i32, m: i32, theta: T) -> T {
    let (p, scale) = sph_legendre_p_scaled(n, m, theta);
    if scale == 0 { p } else { p.ldexp(scale) }
}

fn sph_legendre_p_all_t<T: Num, U: From<T>>(theta: T, mut res: Mdspan<'_, U, 2>) {
    let n_max = int(res.extent(0)) - 1;
    let m_max = (int(res.extent(1)) - 1) / 2;
    let col = |m| if m >= 0 { m } else { m + 2 * m_max + 1 };
    sph_legendre_p_for_each_n_m(n_max, m_max, theta, col, |n, col, p, scale| {
        res[(n, col)] = if scale == 0 { p } else { p.ldexp(scale) }.into();
    });
}

/// `Q_0(x) = ln |(1 + x) / (1 - x)| / 2` without cancellation, for real `x != +-1`
fn lq0(x: f64) -> f64 {
    let ax = x.abs();
    let t = if ax < 1.0 {
        2.0 * ax / (1.0 - ax)
    } else {
        2.0 / (ax - 1.0)
    };
    (t.ln_1p() / 2.0).copysign(x)
}

/// Compares the exact `|z|` with one
// Unlike in xsf, which compares the rounded `|z|` with 1.
#[inline]
fn cmp_unit_circle(z: C64) -> Option<Ordering> {
    // Near the unit circle, `s` is within `2 EPSILON` of `|z|^2`.
    let s = z.norm_sqr();
    if (s - 1.0).abs() > 2.0 * f64::EPSILON {
        s.partial_cmp(&1.0)
    } else {
        cmp_unit_circle_exact(z)
    }
}

#[cold]
fn cmp_unit_circle_exact(z: C64) -> Option<Ordering> {
    let (x, y) = (z.re.abs(), z.im.abs());
    let (a, b) = (x.max(y), x.min(y));
    if z.is_nan() {
        // An infinite part makes `|z|` infinite, also with a NaN part.
        return (a == f64::INFINITY).then_some(Ordering::Greater);
    }
    // For a < 1, b^2 < 1 - a^2 if b^2 < EPSILON / 2 or a^2 < 1/2.
    if a >= 1.0 || a * a < 0.5 || b * b < f64::EPSILON / 2.0 {
        return (a, b).partial_cmp(&(1.0, 0.0));
    }
    // Compare the exact b^2 and 1 - a^2 as double-words.
    let (aa, aa_err) = two_prod_split(a, a);
    let gap = two_sum(1.0 - aa, -aa_err);
    two_prod_split(b, b).partial_cmp(&gap)
}

/// `Q_0(z) = ln(ls (1 + z) / (1 - z)) / 2` for complex `z`, with `ls = -1` for `|z| > 1`, else 1,
/// given `side = cmp_unit_circle(z)`
fn q0_c64(z: C64, side: Option<Ordering>) -> C64 {
    if z.is_nan() {
        return C64::NAN;
    }
    if z.re.is_infinite() || z.im.is_infinite() {
        return C64::ZERO;
    }
    // Unlike in xsf, subtract the logs when the quotient can overflow or underflow.
    // Here |z| > 1 and the argument difference is on the principal branch.
    if z.re.abs() == 1.0 && z.im.is_subnormal() {
        return ((1.0 + z).ln() - (z - 1.0).ln()) * 0.5;
    }
    // the quotient loses digits for `|z| < 1/2` and `|z| > 2`, where `Q_0(z) = atanh(w)`, with
    // `w = z` or `1 / z`, so there `Re atanh(w) = ln_1p(t) / 4` with `t = 4 Re w / |1 - w|^2`, and
    // `Im atanh(w) = atan2(2 Im w, 1 - |w|^2) / 2`
    let a = z.norm();
    let w = if a > 2.0 { 1.0 / z } else { z };
    let t = 4.0 * w.re / (1.0 - w).norm_sqr();
    if (0.5..=2.0).contains(&a) {
        let ls = if side == Some(Ordering::Greater) {
            -1.0
        } else {
            1.0
        };
        let mut q = ((1.0 + z) * ls / (1.0 - z)).ln() / 2.0;
        // in between, only a tiny `Re w` loses digits
        if (-0.5..=1.0).contains(&t) {
            q.re = t.ln_1p() / 4.0;
        }
        return q;
    }
    c64(t.ln_1p() / 4.0, (2.0 * w.im).atan2(1.0 - w.norm_sqr()) / 2.0)
}

fn q0_derivative_near_pole(z: C64) -> Option<C64> {
    let (x, y) = (z.re, z.im);
    let ay = y.abs();
    // Unlike in xsf, keep the real part of 1/(1-z²) on x=±1 by dividing out y first.
    if x.abs() == 1.0 && 0.0 < ay && ay <= 1.0 {
        let d = y.mul_add(y, 4.0);
        Some(c64(1.0 / d, (2.0 * x / d) / y))
    } else {
        None
    }
}

/// Replaces the imaginary parts of `Q` and `Q'` (by `lq`, `lqn_c64` or `lqmn_c64`, up to degree
/// plus order `n`) at `z` with a tiny `y = Im z` by those at `z` with `y` lifted by a power of 2
/// to about `2^-36 d`, scaled back, with `d` the distance of `Re z` to `+-1` over `n + 1`, or
/// `sqrt|Re z|` if smaller and `Re z != 0`
///
/// The imaginary parts of the seeds are about `y Q'(Re z)`, which can be subnormal while those
/// of the results are not. Up to the lifted `y`, the imaginary parts are linear in `y` to about
/// `2^-70 y` times the size of `Q'` near `Re z`, and the real parts do not depend on `y` to double
/// precision, so they are kept. So are the imaginary parts that overflow in the lifted run,
/// unless they are NaN.
fn lq_lift_im<const R: usize>(
    lq: fn(C64, Mdspan<'_, C64, R>, Mdspan<'_, C64, R>),
    z: C64,
    n: i32,
    q: &mut Mdspan<'_, C64, R>,
    dq: &mut Mdspan<'_, C64, R>,
) {
    let x = z.re.abs();
    let mut d = (x - 1.0).abs() / f64::from(n + 1);
    if x != 0.0 {
        // the lifted `y^2` stays far below `|x|`, since the parts linear in `x` cancel to it
        d = d.min(x.sqrt());
    }
    let y = z.im.abs();
    // also not for `d = 0` (where the expansion does not hold), and NaN
    if !(0.0 < y && y < d * const { utils::pow2(-37) } && d.is_finite()) {
        return;
    }
    // at least 1, and the lifted `y` is at least `2^-37 d`, so that it is not lifted again
    let s = frexp_f64(d).1 - 36 - frexp_f64(y).1;
    let len = q.data.len();
    let mut lifted = vec![C64::ZERO; 2 * len];
    let (lq_, ldq) = lifted.split_at_mut(len);
    lq(c64(z.re, ldexp_f64(z.im, s)), Mdspan::new(lq_, q.extents), Mdspan::new(ldq, dq.extents));
    for (c, l) in q.data.iter_mut().chain(dq.data.iter_mut()).zip(lifted) {
        if l.im.is_finite() || c.im.is_nan() {
            c.im = ldexp_f64(l.im, -s);
        }
    }
}

// ====================================================
// Purpose: Compute Legendre functions Qn(x) & Qn'(x)
// Input :  x  --- Argument of Qn(x)
//          n  --- Degree of Qn(x)  ( n = 0,1,2,…)
// Output:  QN(n) --- Qn(x)
//          QD(n) --- Qn'(x)
// ====================================================

fn lqn(x: f64, mut qn: Mdspan<'_, f64, 1>, mut qd: Mdspan<'_, f64, 1>) {
    let n = int(qn.size()) - 1;
    let ax = x.abs();
    if ax == 1.0 {
        for k in 0..=n {
            qn[k] = SPECFUN_INF;
            qd[k] = SPECFUN_INF;
        }
        return;
    }

    qn[0] = lq0(x);
    if ax <= 1.0 {
        // Unlike in xsf, factor 1 - x^2 to avoid cancellation near ±1.
        let denom = (1.0 - x) * (1.0 + x);
        qd[0] = 1.0 / denom;
        let mut q0 = qn[0];
        let mut q1 = x * q0 - 1.0;
        if n >= 1 {
            qn[1] = q1;
            qd[1] = q0 + x * qd[0];
        }
        for k in 2..=n {
            let k_ = f64::from(k);
            let qf = ((2.0 * k_ - 1.0) * x * q1 - (k_ - 1.0) * q0) / k_;
            qn[k] = qf;
            qd[k] = (q1 - x * qf) * k_ / denom;
            q0 = q1;
            q1 = qf;
        }
        return;
    }

    // Unlike in xsf, divide by the factors of 1-x^2 separately.
    let delta = ax - 1.0;
    qd[0] = (-1.0 / (ax + 1.0)) / delta;
    if n == 0 {
        return;
    }

    // acosh(1 + δ) ≤ √(2*δ), so n*acosh(ax) ≤ 1 bounds forward growth.
    if 2.0 * delta * f64::from(n).powi(2) <= 1.0 {
        // Unlike in xsf, recur on k*(Q_k - Q_(k-1)).
        let mut q = qn[0].abs();
        let mut diff = -1.0;
        let side = 1.0_f64.copysign(x);
        let mut sign = 1.0;
        for k in 1..=n {
            let k_ = f64::from(k);
            diff += (2.0 * k_ - 1.0) * delta * q;
            q += diff / k_;
            qn[k] = sign * q;
            sign *= side;
            qd[k] = -sign * (diff + k_ * delta * q) * qd[0];
        }
        return;
    }

    // Unlike in xsf, use Miller ratios r_k = Q_k/Q_(k-1), normalized by Q_0.
    // Carry 1-r_k(|x|)/|x| to evaluate ratios and derivatives without cancellation at 1.
    // Each extra step damps the seed error by about exp(-2*acosh(|x|)).
    let damping = f64::from(f64::MANTISSA_DIGITS) * LN_2 / 2.0;
    let extra = (damping / ax.acosh()).ceil() as i64;
    let t = 1.0 / ax;
    // Up to 2, δ is exact and avoids cancellation in 1 - t^2.
    let base_gap = if ax <= 2.0 {
        delta / ax * (1.0 + t)
    } else {
        1.0 - t * t
    };
    let mut gap = 1.0;
    for k in (1..=i64::from(n) + extra).rev() {
        let k_ = k as f64;
        let w = (k_ + 1.0) * gap;
        let denom = k_ + w;
        if k <= i64::from(n) {
            let k = k as i32;
            qn[k] = (k_ / denom) / x;
            qd[k] = (k_ * w / denom) * qd[0];
        }
        gap = (w + k_ * base_gap) / denom;
    }
    // Unlike in xsf, scale the running product before rounding the subnormal tail.
    let mut q = qn[0] * SPECFUN_BIG;
    for k in 1..=n {
        qd[k] = qd[k] * q / SPECFUN_BIG;
        q *= qn[k];
        qn[k] = q / SPECFUN_BIG;
    }
}

// Leave room for 2*k+3 and the scale in the backward recurrence.
#[expect(clippy::cast_possible_wrap, reason = "the i32 bit width fits i32")]
const LQ_LARGE_X: f64 = utils::pow2(f64::MAX_EXP - (i32::BITS as i32 + 1) - SPECFUN_BIG_LOG2);

/// `z² − 1`
fn lq_square_minus_one(z: C64) -> C64 {
    // Unlike in xsf, factor the real part of z² − 1 to avoid cancellation near ±1.
    let xy = z.re * z.im;
    c64((z.re - 1.0).mul_add(z.re + 1.0, -(z.im * z.im)), xy + xy)
}

/// Whether `z` lies just outside the unit circle, with `radius = |z|`.
fn lq_near_exterior(radius: f64, side: Option<Ordering>) -> bool {
    radius <= 1.1 && side == Some(Ordering::Greater)
}

/// The start degree of the backward recurrence for `Q_n^m(z)`, or `None` for the forward one;
/// `root` gives `√(z² − 1)`, which is needed only just outside the unit circle.
fn lq_recurrence_start(
    z: C64,
    root: impl FnOnce() -> C64,
    radius: f64,
    side: Option<Ordering>,
    n: i32,
    m: i32,
) -> Option<i32> {
    let forward_band = radius < 1.0001;
    if lq_near_exterior(radius, side) {
        // Unlike in xsf, which recurs forward below |z| = 1.0001 and otherwise backward from a
        // logarithmic multiple of 40 + m + n, start backward where the large-degree roots damp
        // the error, and recur forward only below |z| = 1.0001 when that start is too far.
        lq_backward_start(z, root(), n, forward_band)
    } else {
        (!forward_band).then(|| 40_i32.wrapping_add(m).wrapping_add(n))
    }
}

fn lq_backward_start(z: C64, root: C64, n: i32, allow_forward: bool) -> Option<i32> {
    // An extra k steps dampen contamination by about ρ^(-2k), with ρ the larger modulus.
    let log_rho = (z + root).norm().max((z - root).norm()).max(1.0).ln();
    let extra = (18.0 / log_rho).ceil(); // exp(-2 * 18) is about f64::EPSILON
    // If backward iteration would take too long, n * log(ρ) < 1.5 limits forward growth.
    let forward = allow_forward && extra > (18.0 / 1.5) * (f64::from(n) + 1.0);
    (!forward).then(|| n.saturating_add(extra as i32))
}

// ==================================================
// Purpose: Compute the Legendre functions Qn(z) and
//          their derivatives Qn'(z) for a complex
//          argument
// Input :  x --- Real part of z
//          y --- Imaginary part of z
//          n --- Degree of Qn(z), n = 0,1,2,...
// Output:  CQN(n) --- Qn(z)
//          CQD(n) --- Qn'(z)
// ==================================================

fn lqn_c64(z: C64, mut cqn: Mdspan<'_, C64, 1>, mut cqd: Mdspan<'_, C64, 1>) {
    let n = int(cqn.size()) - 1;

    if z.re == 1.0 && z.is_real() {
        for k in 0..=n {
            cqn[k] = c64(SPECFUN_INF, 0.0);
            cqd[k] = c64(SPECFUN_INF, 0.0);
        }
        return;
    }

    // Unlike in xsf, use the leading terms before the backward recurrence can overflow.
    if lq_is_extreme(z) {
        let extents = [1, cqn.extents[0]];
        lqmn_extreme_c64(z, Mdspan::new(cqn.data, extents), Mdspan::new(cqd.data, extents));
        return;
    }

    let side = cmp_unit_circle(z);
    let cq0 = q0_c64(z, side);
    cqn[0] = cq0;

    let radius = z.norm();
    let zz = lq_square_minus_one(z);
    if n == 0 {
        cqd[0] = q0_derivative_near_pole(z).unwrap_or_else(|| {
            // Unlike in xsf, propagate NaNs even when the other coordinate is infinite.
            if cq0.is_nan() {
                cq0
            } else if zz == C64::ZERO {
                // At z = -1, 1 - z*z has a positive real zero.
                1.0 / C64::ZERO
            } else {
                // Preserve the signed zeros of the degree-zero derivative.
                // Unlike in xsf, which computes 1 / (1 - z*z), so the zero signs can differ.
                -1.0 / zz
            }
        });
    } else {
        // The recurrences below assume n >= 1.
        let cq1 = z * cq0 - 1.0;
        cqn[1] = cq1;

        let mut cqf0 = C64::ZERO;
        let (mut cqf1, mut cqf2);
        if let Some(km) = lq_recurrence_start(z, || zz.sqrt(), radius, side, n, 0) {
            cqf2 = C64::ZERO;
            cqf1 = C64::ONE;
            for k in (0..=km).rev() {
                let k_ = f64::from(k);
                cqf0 = (z * (2.0 * k_ + 3.0) * cqf1 - cqf2 * (k_ + 2.0)) / (k_ + 1.0);
                if k <= n {
                    cqn[k] = cqf0;
                }
                // Unlike in xsf, this rescales by a power of 2 (as xsf's `lqmn` does), since `cqf0`
                // grows like `(2 z)^k` and overflowed for large `|z|`
                if cqf0.l1_norm() > SPECFUN_BIG {
                    (cqf0, cqf1) = (cqf0 / SPECFUN_BIG, cqf1 / SPECFUN_BIG);
                    for j in k.min(n)..=n {
                        cqn[j] /= SPECFUN_BIG;
                    }
                }
                cqf2 = cqf1;
                cqf1 = cqf0;
            }
            for k in 1..=n {
                cqn[k] *= cq0 / cqf0;
            }
            cqn[0] = cq0;
        } else {
            cqf0 = cq0;
            cqf1 = cq1;
            for k in 2..=n {
                let k_ = f64::from(k);
                cqf2 = (z * (2.0 * k_ - 1.0) * cqf1 - cqf0 * (k_ - 1.0)) / k_;
                cqn[k] = cqf2;
                cqf0 = cqf1;
                cqf1 = cqf2;
            }
        }
        cqd[0] = q0_derivative_near_pole(z).unwrap_or_else(|| {
            if lq_near_exterior(radius, side) {
                // Unlike in xsf, use the exact numerator -1 for Q_0' here.
                -1.0 / zz
            } else {
                (cqn[1] - z * cqn[0]) / zz
            }
        });

        for k in 1..=n {
            let k_ = f64::from(k);
            cqd[k] = (z * k_ * cqn[k] - cqn[k - 1] * k_) / zz;
        }
    }

    // Unlike in xsf, the imaginary parts for a tiny `Im z` are those at a lifted one, since the
    // imaginary parts of the seeds of the recurrence can be subnormal
    lq_lift_im(lqn_c64, z, n, &mut cqn, &mut cqd);

    // For a tiny real coordinate, use the first-order terms at z = i*y. The dominant parts
    // are even in Re z, so their values from the recurrence already include them to rounding
    // accuracy. The small part of Q is x times Q', and the associated Legendre
    // equation (DLMF 14.2.2) gives x times Q''.
    let (x, y) = (z.re, z.im);
    let d = (y.abs() / f64::from(n + 1)).min(1.0);
    let denom = 1.0 + y * y;
    if x != 0.0 && x.abs() < d * const { utils::pow2(-37) } && y.abs() > 1.1 && denom.is_finite() {
        for k in 0..=n {
            let degree = f64::from(k);
            let (q, dq) = (&mut cqn[k], &mut cqd[k]);
            let (small_q, small_dq, large_q, large_dq, cross) = if k % 2 == 0 {
                (&mut q.re, &mut dq.im, q.im, dq.re, y)
            } else {
                (&mut q.im, &mut dq.re, q.re, dq.im, -y)
            };
            let q_linear = x * large_dq;
            let numerator = 2.0 * cross * large_dq - degree * (degree + 1.0) * large_q;
            let dq_linear = x * (numerator / denom);
            if q_linear.is_finite() && (q_linear != 0.0 || *small_q != 0.0) {
                *small_q = q_linear;
            }
            if dq_linear.is_finite() && (dq_linear != 0.0 || *small_dq != 0.0) {
                *small_dq = dq_linear;
            }
        }
    }
}

/// Exterior `Q_n^m(z)`, using backward recurrences in degree for orders zero and one.
fn lqmn_large<T: Num>(z: T, zq: T, q0: T, mut qm: Mdspan<'_, T, 2>, km: i32) {
    let m = int(qm.extent(0)) - 1;
    let n = int(qm.extent(1)) - 1;
    let l1 = |q: T| q.real().abs() + q.imag().abs();
    let ldexp = |q: T, e: i32| if e == 0 { q } else { q.ldexp(e) };

    let mut cs = [T::from(0.0); 2];
    let mut ex = vec![[0; 2]; n as usize + 1];
    for (i, qi0) in [(0, q0), (1, T::from(-1.0) / zq)] {
        let i_ = f64::from(i);
        let (mut qf0, mut qf1, mut qf2) = (T::from(0.0), T::from(1.0), T::from(0.0));
        let mut sc = 0;
        for k in (0..=km).rev() {
            let k_ = f64::from(k);
            qf0 = (z * (2.0 * k_ + 3.0) * qf1 - qf2 * (k_ + 2.0 - i_)) / (k_ + 1.0 + i_);
            if k <= n {
                qm[(i, k)] = qf0;
                ex[k as usize][i as usize] = sc;
            }
            // rescaled by powers of 2, since the recurrence grows like `(2 z)^k`, which overflows
            // for large `|z|` and `m + n`
            //
            // Unlike in xsf (scipy/xsf#571), `ex` keeps the scale of each stored value, instead of
            // rescaling the stored values, which can become subnormal
            if l1(qf0) > SPECFUN_BIG {
                (qf0, qf1) = (qf0 / SPECFUN_BIG, qf1 / SPECFUN_BIG);
                sc += 1;
            }
            qf2 = qf1;
            qf1 = qf0;
        }

        for e in &mut ex {
            e[i as usize] = SPECFUN_BIG_LOG2 * (e[i as usize] - sc);
        }
        cs[i as usize] = qi0 / qf0;
    }

    // `s c 2^k`, with `s` scaled to [0.5, 1) first, so that neither factor is subnormal
    let seed = |s: T, c: T, k: i32| {
        if k == 0 {
            return s * c;
        }
        let a = -frexp_f64(l1(s)).1;
        ldexp(s, a) * ldexp(c, k - a)
    };
    let order_factor = |i| z * -(2.0 * (f64::from(i) + 1.0)) / zq;
    // Unlike in xsf, reuse the complex order coefficients across degrees.
    let factors = T::COMPLEX.then(|| (0..m - 1).map(order_factor).collect::<Vec<_>>());
    for j in 0..=n {
        // Unlike in xsf, the normalization of the orders 0 and 1 is deferred to here, where it is
        // lifted by `2^e` if they would be subnormal, since the recurrence in the order can raise
        // them back into range
        let o = ex[j as usize];
        let seeds = |e: i32| {
            [0, 1].map(|i| match (i, j) {
                // as is for complex `z`, since the normalization can cost the digits of a part
                (0, 0) if T::COMPLEX => ldexp(q0, e),
                _ => seed(qm[(i, j)], cs[i as usize], e + o[i as usize]),
            })
        };
        let [mut q0, mut q1] = seeds(0);
        let mut e = 0;
        if l1(q0).max(l1(q1)) < f64::MIN_POSITIVE {
            // to about `MIN_POSITIVE / EPSILON` for the larger one, where all its digits are normal
            let k_min = frexp_f64(f64::MIN_POSITIVE / f64::EPSILON).1;
            let k = |i: i32| frexp_f64(l1(qm[(i, j)])).1 + frexp_f64(l1(cs[i as usize])).1;
            e = (0..2)
                .filter(|&i| l1(qm[(i, j)]) != 0.0)
                .map(|i| k(i) + o[i as usize])
                .max()
                .map_or(0, |k| (k_min - k).max(0));
            [q0, q1] = seeds(e);
        }
        qm[(0, j)] = ldexp(q0, -e);
        qm[(1, j)] = ldexp(q1, -e);
        let lifted = e != 0;
        for i in 0..=(m - 2) {
            let (i_, j_) = (f64::from(i), f64::from(j));
            let factor = factors
                .as_ref()
                .map_or_else(|| order_factor(i), |f| f[i as usize]);
            let mut qf = factor * q1 + q0 * ((j_ - i_) * (j_ + i_ + 1.0));
            // the lifted values can overflow before they are scaled back, and their products
            // before they cancel, also once the lift is undone
            if lifted && l1(qf) > SPECFUN_BIG {
                (qf, q1) = (qf / SPECFUN_BIG, q1 / SPECFUN_BIG);
                e -= SPECFUN_BIG_LOG2;
            }
            qm[(i + 2, j)] = ldexp(qf, -e);
            q0 = q1;
            q1 = qf;
        }
    }
}

/// Whether `lqmn` and the complex `lqn` use their leading terms at `z`
fn lq_is_extreme(z: C64) -> bool {
    z.is_finite() && z.linf_norm() >= LQ_LARGE_X
}

// Use the first two terms of the expansion in 1/z (DLMF 14.3.7 and 14.8.15), with the exterior
// branch √(z^2 - 1) ~ sign(Re z) z:
//
//   Q_n^m(z) ~ c_{n,m} z^-(n+1) (1 + k / z^2),
//   c_{n,m} = (-sign(Re z))^m (n+1)_m n! / (2n+1)!!,   k = (m^2 + (n+1)(n+2)) / (2 (2n+3)).
//
// The correction supplies the parts where the leading term vanishes, on the diagonals.
//
// Keep the exponent of each part separate, because raising the order can bring an underflowed
// part back into range, also one far below the other part.
fn lqmn_extreme(z: C64, mut qm: Mdspan<'_, C64, 2>, mut qd: Mdspan<'_, C64, 2>) {
    // `m 2^e` as `(m, e)`, with `m` zero or normalized
    type Part = (Dd, i64);
    let norm = |(m, e): Part| {
        if m.hi == 0.0 {
            (m, e)
        } else {
            let (m, k) = m.frexp();
            (m, e + i64::from(k))
        }
    };
    let real = |v: f64| norm((Dd::new(v), 0));
    // Exact zero parts, as on the axes, stay +0.
    let mul = |a: Part, b: Part| {
        if a.0.hi == 0.0 || b.0.hi == 0.0 {
            real(0.0)
        } else {
            norm((a.0 * b.0, a.1 + b.1))
        }
    };
    let div = |a: Part, b: Part| norm((a.0 / b.0, a.1 - b.1));
    let add = |a: Part, b: Part| {
        if b.0.hi == 0.0 {
            a
        } else if a.0.hi == 0.0 {
            b
        } else {
            let e = a.1.max(b.1);
            // A negligible part stays as a sticky least subnormal, below the precision of the
            // other.
            let align = |(m, k): Part| {
                m.ldexp((k - e).max(i64::from(consts::MIN_SUBNORMAL_EXP + 1)) as i32)
            };
            norm((align(a) + align(b), e))
        }
    };
    let neg = |(m, e): Part| (-m, e);
    let twice = |(m, e): Part| (m, e + 1);
    let cmul = |a: [Part; 2], b: [Part; 2]| {
        [add(mul(a[0], b[0]), neg(mul(a[1], b[1]))), add(mul(a[0], b[1]), mul(a[1], b[0]))]
    };

    let (x, y) = (real(z.re), real(z.im));
    let conj = [x, neg(y)];
    let abs2 = add(mul(x, x), mul(y, y));
    // Even powers step by `conj(z)^2`, which is exactly imaginary on the diagonals.
    let step = cmul(conj, conj);
    // For the larger and smaller magnitudes `a` and `b` of the parts of `z`, the parts of
    // `conj(z)^3` and `conj(z)^4` that can vanish are `(a^2 - 3b^2)` times that of the larger one,
    // and `(a^2 - 2ab - b^2) (a^2 + 2ab - b^2)`. Factored, the cancelling
    // differences `a - b` and `a - 2b` are exact (Sterbenz).
    let major = usize::from(z.im.abs() > z.re.abs());
    let (a, b) = (real(z.linf_norm()), real(z.min_component_abs()));
    let (a_b, a_2b, b2) = (add(a, neg(b)), add(a, neg(twice(b))), mul(b, b));
    let cubic = mul([x, y][major], add(mul(a_b, a_b), mul(twice(b), a_2b)));
    let quartic = mul(add(mul(a, a_2b), neg(b2)), add(mul(a, add(a, twice(b))), neg(b2)));
    // `inv[p]` holds the parts of `z^-p = conj(z)^p / |z|^2p`.
    let (mut even, mut den) = ([real(1.0), real(0.0)], real(1.0));
    let inv: Vec<[Part; 2]> = (0..qm.extent(1) + 4)
        .map(|p| {
            let num = match p {
                0 => even,
                3 => {
                    let mut num = cmul(even, conj);
                    num[major] = cubic;
                    num
                },
                _ if p % 2 == 1 => cmul(even, conj),
                _ => {
                    even = cmul(even, step);
                    if p == 4 {
                        even[0] = quartic;
                    }
                    even
                },
            };
            let inv = num.map(|v| div(v, den));
            den = mul(den, abs2);
            inv
        })
        .collect();

    let order_sign = -z.re.signum();
    let off_axes = z.re != 0.0 && z.im != 0.0 && z.re.abs() != z.im.abs();
    // A normalized part `m 2^e` is normal for `e >= MIN_EXP`, and otherwise rounds in units of the
    // least subnormal.
    let scaled = |(m, e): Part| {
        if e >= i64::from(f64::MIN_EXP) {
            ldexp_f64(m.hi, e.min(i64::from(i32::MAX)) as i32)
        } else {
            m.ldexp((e - i64::from(consts::MIN_SUBNORMAL_EXP)).max(i64::from(i32::MIN)) as i32)
                .round_subnormal_units()
        }
    };
    // `c_{n,0}`
    let mut c0 = real(1.0);
    for (n, u) in (0..int(qm.extent(1))).zip(inv.windows(4).skip(1)) {
        let next = f64::from(n) + 1.0;
        let mut c = c0;
        for m in 0..int(qm.extent(0)) {
            let k = f64::from(m) * f64::from(m) + next * (next + 1.0);
            let k = norm((Dd::new(k) / (4.0 * next + 2.0), 0));
            // The parts of `c (w_0 z^-(n+1+i) + w_1 z^-(n+3+i))`
            let series = |i: usize, w: [Part; 2]| {
                [0, 1].map(|r| {
                    let lead = mul(w[0], u[i][r]);
                    // Off the axes and diagonals, a vanished leading part is a rounded
                    // cancellation. Its true sign is unknown, and it dominates the next term.
                    if off_axes && lead.0.hi == 0.0 {
                        0.0
                    } else {
                        scaled(mul(c, add(lead, mul(w[1], u[i + 2][r]))))
                    }
                })
            };
            let [vr, vi] = series(0, [real(1.0), k]);
            // d/dz z^-p = -p z^-(p+1)
            let [sr, si] = series(1, [real(-next), mul(k, real(-next - 2.0))]);
            (qm[(m, n)], qd[(m, n)]) = (c64(vr, vi), c64(sr, si));
            c = mul(c, real(order_sign * (next + f64::from(m))));
        }
        c0 = norm((c0.0 * next / (2.0 * next + 1.0), c0.1));
    }
}

// On the real axis, use the leading term in 1/x (DLMF 14.3.7 and 14.8.15). Keep its exponent
// separate because raising the order can bring an underflowed value back into range.
fn lqmn_extreme_real<T>(
    x: f64,
    mut qm: Mdspan<'_, T, 2>,
    mut qd: Mdspan<'_, T, 2>,
    output: impl Fn(f64, f64) -> (T, T),
) {
    let (xm, xe) = frexp_f64(x);
    let xe = i64::from(xe);
    let inv = Dd::ONE / xm;
    let (mut seed, e) = inv.frexp();
    let mut seed_e = i64::from(e) - xe;
    let order_sign = -x.signum();
    // A value mantissa is normalized; a derivative multiplies two such mantissas.
    // Their magnitudes lie between 1/4 and 1.
    let scaled = |a: Dd, e: i64| {
        if e > i64::from(f64::MIN_EXP) {
            return ldexp_f64(a.hi, e.min(i64::from(i32::MAX)) as i32);
        }
        if e < i64::from(consts::MIN_SUBNORMAL_EXP - 1) {
            return 0.0_f64.copysign(a.hi);
        }
        // Round in units of the least subnormal. At an exact midpoint
        // the first omitted term increases the magnitude.
        let units = ldexp_f64(a.hi, (e - i64::from(consts::MIN_SUBNORMAL_EXP)) as i32);
        let rounded = if units.fract().abs() == 0.5
            && a.lo != 0.0
            && a.lo.is_sign_negative() != a.hi.is_sign_negative()
        {
            units.trunc()
        } else {
            units.round()
        };
        ldexp_f64(rounded, consts::MIN_SUBNORMAL_EXP)
    };
    for n in 0..int(qm.extent(1)) {
        let next = f64::from(n) + 1.0;
        let (slope, e) = (inv * -next).frexp();
        let slope_e = i64::from(e) - xe;
        let (mut value, mut exp) = (seed, seed_e);
        for m in 0..int(qm.extent(0)) {
            (qm[(m, n)], qd[(m, n)]) =
                output(scaled(value, exp), scaled(value * slope, exp + slope_e));
            let (v, e) = (value * (order_sign * (next + f64::from(m)))).frexp();
            (value, exp) = (v, exp + i64::from(e));
        }
        let (v, e) = (seed * -slope / (2.0 * next + 1.0)).frexp();
        (seed, seed_e) = (v, seed_e + slope_e + i64::from(e));
    }
}

/// `lqmn_extreme` for complex `z`, where on the real axis the imaginary parts are zeros on the
/// side of `Im z`
fn lqmn_extreme_c64(z: C64, mut cqm: Mdspan<'_, C64, 2>, mut cqd: Mdspan<'_, C64, 2>) {
    if z.is_real() {
        // The lateral imaginary signs come from Q' and Q'', respectively.
        // In the leading term, Q'' has the same sign as Q.
        let lateral = |value, slope| c64(value, z.im * 1.0_f64.copysign(slope));
        lqmn_extreme_real(z.re, cqm, cqd, |q, d| (lateral(q, d), lateral(d, q)));
    } else {
        lqmn_extreme(
            z,
            Mdspan::new(&mut *cqm.data, cqm.extents),
            Mdspan::new(&mut *cqd.data, cqd.extents),
        );
        // On the imaginary axis, the series gives exact zero parts as +0. These keep the signs of
        // their limits from the side of `Re z`, as in `Q_0^2(z) = 2z / (z^2 - 1)`, and `Re Q_0`
        // that of `atanh(1 / z)`.
        if z.re == 0.0 {
            let (m, n) = (cqm.extent(0), cqm.extent(1));
            let side = 0.0_f64.copysign(z.re.signum() * z.im.signum());
            (cqm[(0, 0)].re, cqd[(0, 0)].im) = (0.0_f64.copysign(z.im), side);
            if n > 1 {
                cqm[(0, 1)].im = -side;
            }
            if m > 1 && n > 1 {
                cqm[(1, 1)].im = 0.0_f64.copysign(z.im);
            }
            if m > 2 {
                cqm[(2, 0)].re = z.re;
            }
        }
    }
}

// ==========================================================
// Purpose: Compute the associated Legendre functions of the
//          second kind, Qmn(x) and Qmn'(x)
// Input :  x  --- Argument of Qmn(x)
//          m  --- Order of Qmn(x)  ( m = 0,1,2,… )
//          n  --- Degree of Qmn(x) ( n = 0,1,2,… )
//          mm --- Physical dimension of QM and QD
// Output:  QM(m,n) --- Qmn(x)
//          QD(m,n) --- Qmn'(x)
// ==========================================================

fn lqmn(x: f64, mut qm: Mdspan<'_, f64, 2>, mut qd: Mdspan<'_, f64, 2>) {
    let m = int(qm.extent(0)) - 1;
    let n = int(qm.extent(1)) - 1;

    if x.abs() == 1.0 {
        for i in 0..=m {
            for j in 0..=n {
                qm[(i, j)] = SPECFUN_INF;
                qd[(i, j)] = SPECFUN_INF;
            }
        }
        return;
    }
    // Unlike in xsf, use the leading terms before the backward recurrence can overflow.
    if lq_is_extreme(c64(x, 0.0)) {
        lqmn_extreme_real(x, qm, qd, |q, d| (q, d));
        return;
    }

    let mut ls = 1.0;
    if x.abs() > 1.0 {
        ls = -1.0;
    }
    // Unlike in xsf, factor 1 - x^2 to avoid cancellation near ±1.
    let denominator = (1.0 - x) * (1.0 + x);
    let xs = ls * denominator;
    let xq = xs.sqrt();
    let q0 = lq0(x);
    let side = x.abs().partial_cmp(&1.0);
    if let Some(km) = lq_recurrence_start(c64(x, 0.0), || c64(xq, 0.0), x.abs(), side, n, m) {
        lqmn_large(x, xq, q0, Mdspan::new(qm.data, qm.extents), km);
    } else {
        qm[(0, 0)] = q0;
        qm[(0, 1)] = x * q0 - 1.0;
        qm[(1, 0)] = -1.0 / xq;
        qm[(1, 1)] = -ls * xq * (q0 + x / denominator);
        for i in 0..=1 {
            for j in 2..=n {
                let (i_, j_) = (f64::from(i), f64::from(j));
                qm[(i, j)] = ((2.0 * j_ - 1.) * x * qm[(i, j - 1)]
                    - (j_ + i_ - 1.0) * qm[(i, j - 2)])
                    / (j_ - i_);
            }
        }
        /* 15 */
        for i in 2..=m {
            for j in 0..=n {
                let (i_, j_) = (f64::from(i), f64::from(j));
                qm[(i, j)] = -2.0 * (i_ - 1.0) * x / xq * qm[(i - 1, j)]
                    - ls * (j_ + i_ - 1.0) * (j_ - i_ + 2.0) * qm[(i - 2, j)];
            }
        }
    }

    let exterior = ls < 0.0 && x.is_finite();
    let derivative = |value: f64, i, j| {
        // Unlike in xsf, restore the derivative's exterior parity after underflow.
        if value == 0.0 && exterior {
            utils::neg_if_odd(if x < 0.0 { j } else { i }, -0.0)
        } else {
            value
        }
    };
    qd[(0, 0)] = ls / xs;
    for j in 1..=n {
        let value = ls * f64::from(j) * (qm[(0, j - 1)] - x * qm[(0, j)]) / xs;
        qd[(0, j)] = derivative(value, 0, j);
    }

    for i in 1..=m {
        for j in 0..=n {
            let (i_, j_) = (f64::from(i), f64::from(j));
            let value =
                ls * i_ * x / xs * qm[(i, j)] + (i_ + j_) * (j_ - i_ + 1.) / xq * qm[(i - 1, j)];
            qd[(i, j)] = derivative(value, i, j);
        }
    }
}

// On the interior Arb grid, order 8 was the first to lose 1e-13 relative accuracy.
const LQ_INTERIOR_CHECK_ORDER: i32 = 8;

// Check √(1-z^2) Q_j^i using order i-1 at degrees j and j-1 (j+1 at zero).
// Allow 64 eps of the largest term for roundoff in the two forward recurrences.
// Subsequent orders inherit a discrepancy at the same degree.
fn lqmn_interior_needs_repair(z: C64, zq: C64, qm: &Mdspan<'_, C64, 2>, i: i32, j: i32) -> bool {
    let (k, a, b) = if j == 0 {
        (1, -i, 2 - i)
    } else {
        (j - 1, j - i + 1, 1 - j - i)
    };
    let u = z * qm[(i - 1, j)] * f64::from(a);
    let v = qm[(i - 1, k)] * f64::from(b);
    let q = zq * qm[(i, j)];
    let scale = u.l1_norm().max(v.l1_norm()).max(q.l1_norm());
    let residual = (q - (u + v)).l1_norm();
    !residual.is_finite() || residual > 64.0 * f64::EPSILON * scale
}

fn lq_keep_zero(value: C64, forward: C64) -> C64 {
    let keep_zero = |v, f| if v == 0.0 && f == 0.0 { f } else { v };
    c64(keep_zero(value.re, forward.re), keep_zero(value.im, forward.im))
}

// Unlike in xsf, separate the minimal degree solution before raising the order.
// Restore the Ferrers phase and add the P term (DLMF 14.23.2).
fn lqmn_interior(
    z: C64,
    exterior_root: C64,
    cq0: C64,
    km: i32,
    first: &[i32],
    qm: &Mdspan<'_, C64, 2>,
    work: &mut Mdspan<'_, C64, 2>,
) {
    let m = int(qm.extent(0)) - 1;
    // Use the derivative buffer for the minimal solution, up to the last affected degree.
    let extents = [qm.extent(0), first.len()];
    let size = extents[0] * extents[1];
    let mut work = Mdspan::new(&mut work.data[..size], extents);
    let jump = FRAC_PI_2.copysign(z.im);
    lqmn_large(z, exterior_root, cq0 - c64(0.0, jump), Mdspan::new(work.data, extents), km);
    assoc_legendre_p_for_each_m_abs_m::<false, _>(m, z, 2, false, |i, v, e| {
        if let Some(last) = first.iter().rposition(|&start| i >= start - 1) {
            let last = int(last);
            assoc_legendre_p_for_each_n_from::<false, _, true, false>(
                last,
                i,
                z,
                (v, e),
                false,
                |j, p| {
                    let start = first[j as usize];
                    if i >= start - 1 {
                        let q = work[(i, j)];
                        // The odd-order swap and neg_if_odd(i / 2, ...) multiply q by i^m.
                        let q = if i % 2 == 0 { q } else { c64(-q.im, q.re) };
                        let q = utils::neg_if_odd(i / 2, q) + c64(-p.im, p.re) * jump;
                        work[(i, j)] = if i == start - 1 {
                            // Only the first repaired derivative uses this predecessor.
                            q
                        } else {
                            // Keep the forward sign of each component that remains zero.
                            lq_keep_zero(q, qm[(i, j)])
                        };
                    }
                },
            );
        }
    });
}

// =======================================================
// Purpose: Compute the associated Legendre functions of
//          the second kind, Qmn(z) and Qmn'(z), for a
//          complex argument
// Input :  x  --- Real part of z
//          y  --- Imaginary part of z
//          m  --- Order of Qmn(z)  ( m = 0,1,2,… )
//          n  --- Degree of Qmn(z) ( n = 0,1,2,… )
//          mm --- Physical dimension of CQM and CQD
// Output:  CQM(m,n) --- Qmn(z)
//          CQD(m,n) --- Qmn'(z)
// =======================================================

fn lqmn_c64(z: C64, mut cqm: Mdspan<'_, C64, 2>, mut cqd: Mdspan<'_, C64, 2>) {
    let m = int(cqm.extent(0)) - 1;
    let n = int(cqm.extent(1)) - 1;

    if z.re.abs() == 1.0 && z.is_real() {
        for i in 0..=m {
            for j in 0..=n {
                cqm[(i, j)] = c64(SPECFUN_INF, 0.0);
                cqd[(i, j)] = c64(SPECFUN_INF, 0.0);
            }
        }

        return;
    }

    // Unlike in xsf, use the leading terms before the backward recurrence can overflow.
    if lq_is_extreme(z) {
        lqmn_extreme_c64(z, cqm, cqd);
        return;
    }

    let xc = z.norm();
    let side = cmp_unit_circle(z);
    let mut ls = 0;
    if z.is_real() || side.is_some_and(Ordering::is_le) {
        ls = 1;
    }
    if side == Some(Ordering::Greater) {
        ls = -1;
    }
    let denominator = -lq_square_minus_one(z);
    let zs = denominator * f64::from(ls);
    let zq = zs.sqrt();
    let cq0 = q0_c64(z, side);
    let complex_interior = side.is_some_and(Ordering::is_le) && !z.is_real();
    let mut first = Vec::new();
    if let Some(km) = lq_recurrence_start(z, || zq, xc, side, n, m) {
        lqmn_large(z, zq, cq0, Mdspan::new(cqm.data, cqm.extents), km);
    } else {
        cqm[(0, 0)] = cq0;
        cqm[(1, 0)] = -1.0 / zq;
        cqm[(0, 1)] = z * cq0 - 1.0;
        // The derivative relation on x > 1 is DLMF 14.7.12.
        cqm[(1, 1)] = f64::from(-ls) * zq * (cq0 + z / denominator);

        for i in 0..=1 {
            for j in 2..=n {
                let (i_, j_) = (f64::from(i), f64::from(j));
                cqm[(i, j)] = (z * (2.0 * j_ - 1.0) * cqm[(i, j - 1)]
                    - cqm[(i, j - 2)] * (j_ + i_ - 1.0))
                    / (j_ - i_);
            }
        }

        let exterior_root = c64(-zq.im, zq.re);
        let km = (complex_interior && m >= LQ_INTERIOR_CHECK_ORDER)
            .then(|| lq_backward_start(z, exterior_root, n, true))
            .flatten();
        for i in 2..=m {
            let factor = z * (-2.0 * f64::from(i - 1)) / zq;
            for j in 0..=n {
                cqm[(i, j)] = factor * cqm[(i - 1, j)]
                    - cqm[(i - 2, j)] * int_product(&[ls, j + i - 1, j - i + 2]);
            }
            // Unlike in xsf, check the completed row while it is still in cache. The forward
            // recurrence then has no per-degree branch, even on rows that need checking.
            if km.is_none() || i < LQ_INTERIOR_CHECK_ORDER {
                continue;
            }
            for j in 0..=n {
                let degree = j as usize;
                if first.get(degree).is_none_or(|&start| start == i32::MAX)
                    && lqmn_interior_needs_repair(z, zq, &cqm, i, j)
                {
                    if degree >= first.len() {
                        first.resize(degree + 1, i32::MAX);
                    }
                    first[degree] = i;
                }
            }
        }

        if let Some(km) = km
            && !first.is_empty()
        {
            lqmn_interior(z, exterior_root, cq0, km, &first, &cqm, &mut cqd);
        }
    }

    // Unlike in xsf, prepare the division by zq once.
    let divide = &real_divisor(zq);
    let derivative = |i| {
        let factor = z * f64::from(ls * i) / zs;
        move |j, q, prev| factor * q + divide(int_product(&[i + j, j - i + 1])) * prev
    };
    if first.is_empty() {
        for i in 1..=m {
            let derivative = derivative(i);
            for j in 0..=n {
                cqd[(i, j)] = derivative(j, cqm[(i, j)], cqm[(i - 1, j)]);
            }
        }
    } else {
        // Consume the packed repair rows backwards: each derivative lands at or after its
        // source, and both forward orders are still available for the derivative's zero signs.
        // Unlike in xsf, this traversal reverses the ascending derivative write order.
        let width = first.len();
        for i in (1..=m).rev() {
            let derivative = derivative(i);
            for j in (0..=n).rev() {
                let forward = cqm[(i, j)];
                let prev = cqm[(i - 1, j)];
                cqd[(i, j)] = if first.get(j as usize).is_some_and(|&start| i >= start) {
                    let index = i as usize * width + j as usize;
                    let q = cqd.data[index];
                    let d = derivative(j, q, cqd.data[index - width]);
                    cqm[(i, j)] = q;
                    if d.re == 0.0 || d.im == 0.0 {
                        lq_keep_zero(d, derivative(j, forward, prev))
                    } else {
                        d
                    }
                } else {
                    derivative(j, forward, prev)
                };
            }
        }
    }
    cqd[(0, 0)] = q0_derivative_near_pole(z).unwrap_or_else(|| f64::from(ls) / zs);
    for j in 1..=n {
        cqd[(0, j)] = (cqm[(0, j - 1)] - z * cqm[(0, j)]) * (f64::from(ls) * f64::from(j)) / zs;
    }

    // Unlike in xsf, form the interior diagonal from Q_(m-1)^m and the
    // preceding diagonal, then advance one degree at fixed order.
    if complex_interior && n.min(m) >= 2 {
        // Unlike in xsf, lift a subnormal real part before computing its linear contribution.
        // The lifted x is at most 2^-254; the even components are unchanged to working precision.
        let lift = z.re.is_subnormal();
        let (z, cq0) = if lift {
            let z = c64(ldexp_f64(z.re, 768), z.im);
            (z, q0_c64(z, cmp_unit_circle(z)))
        } else {
            (z, cq0)
        };
        // Unlike in xsf, factor the real part near ±1 without cancelling the imaginary part.
        let xy = z.re * z.im;
        let r2 = c64((1.0 - z.re).mul_add(1.0 + z.re, z.im * z.im), -(xy + xy));
        let r = r2.sqrt();
        let inv_r = -1.0 / r;
        let inv_r2 = 1.0 / r2;
        let mut lower = inv_r;
        let mut diagonal = -r * cq0 + z * lower;
        for i in 2..=n.min(m) {
            let order = f64::from(i);
            lower *= 2.0 * (order - 1.0) * inv_r;
            diagonal = -(2.0 * order - 1.0) * r * diagonal + z * lower;
            if !diagonal.is_finite() || !lower.is_finite() {
                break;
            }
            let next = (2.0 * order + 1.0) * z * diagonal - 2.0 * order * lower;
            for (j, q, prev) in [(i, diagonal, lower), (i + 1, next, diagonal)] {
                if j <= n && q.is_finite() {
                    let degree = f64::from(j);
                    let dq = ((degree + order) * prev - degree * z * q) * inv_r2;
                    for (out, mut value, imaginary) in
                        [(&mut cqm[(i, j)], q, i == j), (&mut cqd[(i, j)], dq, i != j)]
                    {
                        if !value.is_finite() {
                            continue;
                        }
                        let (linear, old) = if imaginary {
                            (&mut value.re, out.re)
                        } else {
                            (&mut value.im, out.im)
                        };
                        if lift {
                            *linear = ldexp_f64(*linear, -768);
                        } else if z.re == 0.0 {
                            // Retain the zero signs in the components fixed by parity.
                            *linear = 0.0_f64.copysign(old);
                        }
                        *out = value;
                    }
                }
            }
        }
    }

    // Unlike in xsf, the imaginary parts for a tiny `Im z` are those at a lifted one, since those
    // of the seeds of the order recurrence can be subnormal, while those of the orders it raises
    // back into range are not
    lq_lift_im(lqmn_c64, z, m + n, &mut cqm, &mut cqd);
}

// Rust API

/// An owned table of Legendre functions or spherical harmonics by degree and order.
///
/// Get an entry with `table.get(degree, order)` or `table[(degree, order)]`.
/// Entries are row-major by degree. Each row contains orders `0..=m`, followed by
/// `-m..=-1` in P and spherical harmonic tables. Q tables end at order `m`.
///
/// Borrow the entries with `AsRef<[T]>` or move them with `Vec::from(table)`.
/// With the `ndarray` feature, convert with `ndarray::Array2::from(table)`. For P and
/// spherical harmonics, `a.slice(ndarray::s![n, -k])[()]` is degree `n`, order `-k`.
#[derive(Clone, Debug, PartialEq)]
pub struct LegendreTable<T> {
    values: Vec<T>,
    shape: (usize, usize),
    signed_orders: bool,
}

const TABLE_SIZE_OVERFLOW: &str = "table size overflows usize";

impl<T> LegendreTable<T> {
    pub(crate) fn from_writer(n: usize, m: usize, write: impl FnOnce(Mdspan<'_, T, 2>)) -> Self
    where
        T: Clone + From<f64>,
    {
        let degrees = n.checked_add(1).expect(TABLE_SIZE_OVERFLOW);
        let orders = m.checked_mul(2).expect(TABLE_SIZE_OVERFLOW) + 1;
        let len = degrees.checked_mul(orders).expect(TABLE_SIZE_OVERFLOW);
        let mut values = vec![T::from(f64::NAN); len];
        write(Mdspan::new(&mut values, [degrees, orders]));
        Self {
            values,
            shape: (degrees, orders),
            signed_orders: true,
        }
    }

    /// Returns the number of degrees and the number of orders, respectively.
    #[must_use]
    pub fn shape(&self) -> (usize, usize) {
        self.shape
    }

    /// Returns the entry at `(degree, order)` or `None` for an out-of-range index.
    #[must_use]
    pub fn get(&self, degree: usize, order: isize) -> Option<&T> {
        let (degrees, orders) = self.shape;
        let max_order = if self.signed_orders {
            orders / 2
        } else {
            orders - 1
        };
        let abs_order = order.unsigned_abs();
        if degree < degrees && abs_order <= max_order && (self.signed_orders || order >= 0) {
            let column = if order < 0 {
                orders - abs_order
            } else {
                abs_order
            };
            self.values.get(degree * orders + column)
        } else {
            None
        }
    }
}

impl<T> Index<(usize, isize)> for LegendreTable<T> {
    type Output = T;

    /// Returns the entry for a degree and a signed order.
    ///
    /// # Panics
    /// Panics if the degree or order is out of bounds.
    #[track_caller]
    fn index(&self, (degree, order): (usize, isize)) -> &T {
        self.get(degree, order)
            .expect("degree or order out of bounds")
    }
}

impl<T> AsRef<[T]> for LegendreTable<T> {
    fn as_ref(&self) -> &[T] {
        &self.values
    }
}

impl<T> From<LegendreTable<T>> for Vec<T> {
    fn from(table: LegendreTable<T>) -> Self {
        table.values
    }
}

#[cfg(feature = "ndarray")]
impl<T> From<LegendreTable<T>> for ndarray::Array2<T> {
    fn from(table: LegendreTable<T>) -> Self {
        // The buffer fits in isize bytes and each supported element takes at least one byte.
        Self::from_shape_vec(table.shape, table.values)
            .expect("LegendreTable shape matches its buffer length and fits in isize")
    }
}

pub trait LegendrePArg: crate::sealed::Sealed + Sized {
    fn legendre_p(self, n: c_int) -> Self;
    fn legendre_p_all(self, n: usize) -> Vec<Self>;
    fn sph_legendre_p(self, n: c_int, m: c_int) -> Self;
    fn sph_legendre_p_all(self, n: usize, m: usize) -> LegendreTable<Self>;
    fn assoc_legendre_p(self, n: c_int, m: c_int, bc: c_int, norm: bool) -> Self;
    fn assoc_legendre_p_all(self, n: usize, m: usize, bc: c_int, norm: bool)
    -> LegendreTable<Self>;
}

fn legendre_p_all_vec<T: Num + Into<P>, P>(z: T, n: usize) -> Vec<P> {
    let mut pn = vec![T::from(f64::NAN); n + 1];
    legendre_p_all_t(z, Mdspan::new(&mut pn, [n + 1]));
    pn.into_iter().map(Into::into).collect()
}

fn assoc_legendre_p_dyn<T: Num>(z: T, n: c_int, m: c_int, bc: c_int, norm: bool) -> T {
    if norm {
        if T::COMPLEX && m == i32::MIN {
            assoc_legendre_p_t::<true, T, true>(n, m, z, bc)
        } else {
            assoc_legendre_p_t::<true, T, false>(n, m, z, bc)
        }
    } else {
        assoc_legendre_p_t::<false, T, false>(n, m, z, bc)
    }
}

/// `$T` is the public type, and `$K` the type of the computation
macro_rules! impl_legendre_p_arg {
    ($T:ty, $K:ty) => {
        impl LegendrePArg for $T {
            #[inline]
            fn legendre_p(self, n: c_int) -> Self {
                legendre_p_t(n, <$K>::from(self)).into()
            }

            #[inline]
            fn legendre_p_all(self, n: usize) -> Vec<Self> {
                legendre_p_all_vec(<$K>::from(self), n)
            }

            #[inline]
            fn sph_legendre_p(self, n: c_int, m: c_int) -> Self {
                sph_legendre_p_t(n, m, <$K>::from(self)).into()
            }

            #[inline]
            fn sph_legendre_p_all(self, n: usize, m: usize) -> LegendreTable<Self> {
                LegendreTable::from_writer(n, m, |res| sph_legendre_p_all_t(<$K>::from(self), res))
            }

            #[inline]
            fn assoc_legendre_p(self, n: c_int, m: c_int, bc: c_int, norm: bool) -> Self {
                assoc_legendre_p_dyn(<$K>::from(self), n, m, bc, norm).into()
            }

            #[inline]
            fn assoc_legendre_p_all(
                self,
                n: usize,
                m: usize,
                bc: c_int,
                norm: bool,
            ) -> LegendreTable<Self> {
                let z = <$K>::from(self);
                LegendreTable::from_writer(n, m, |res| {
                    if norm {
                        assoc_legendre_p_all_t::<true, _, _>(z, bc, res);
                    } else {
                        assoc_legendre_p_all_t::<false, _, _>(z, bc, res);
                    }
                })
            }
        }
    };
}

impl_legendre_p_arg!(f64, f64);
impl_legendre_p_arg!(Complex64, C64);

pub trait LegendreQArg: crate::sealed::Sealed + Sized {
    fn legendre_q_all(self, n: usize) -> (Vec<Self>, Vec<Self>);
    fn assoc_legendre_q_all(self, n: usize, m: usize)
    -> (LegendreTable<Self>, LegendreTable<Self>);
}

/// `$T` is the public type, and `$K` the type of the computation
macro_rules! impl_legendre_q_arg {
    ($T:ty, $K:ty, $lqn:ident, $lqmn:ident) => {
        impl LegendreQArg for $T {
            #[inline]
            fn legendre_q_all(self, n: usize) -> (Vec<Self>, Vec<Self>) {
                let extents = [n + 1];
                let mut qn = vec![<$K>::from(f64::NAN); n + 1];
                let mut qd = vec![<$K>::from(f64::NAN); n + 1];

                $lqn(
                    <$K>::from(self),
                    Mdspan::new(&mut qn, extents),
                    Mdspan::new(&mut qd, extents),
                );
                (qn.into_iter().map(Into::into).collect(), qd.into_iter().map(Into::into).collect())
            }

            #[inline]
            fn assoc_legendre_q_all(
                self,
                n: usize,
                m: usize,
            ) -> (LegendreTable<Self>, LegendreTable<Self>) {
                let degrees = n.checked_add(1).expect(TABLE_SIZE_OVERFLOW);
                let orders = m.checked_add(1).expect(TABLE_SIZE_OVERFLOW);
                // The recurrences use seeds through degree and order one.
                let stride = degrees.max(2);
                let extents = [orders.max(2), stride];
                let len = extents[0].checked_mul(stride).expect(TABLE_SIZE_OVERFLOW);
                let mut qm = vec![<$K>::from(f64::NAN); len];
                let mut qd = vec![<$K>::from(f64::NAN); len];

                $lqmn(
                    <$K>::from(self),
                    Mdspan::new(&mut qm, extents),
                    Mdspan::new(&mut qd, extents),
                );

                let by_degree = |q: Vec<$K>| {
                    let mut values = Vec::with_capacity(degrees * orders);
                    for j in 0..degrees {
                        values.extend((0..orders).map(|i| <$T>::from(q[i * stride + j])));
                    }
                    LegendreTable {
                        values,
                        shape: (degrees, orders),
                        signed_orders: false,
                    }
                };
                (by_degree(qm), by_degree(qd))
            }
        }
    };
}

impl_legendre_q_arg!(f64, f64, lqn, lqmn);
impl_legendre_q_arg!(Complex64, C64, lqn_c64, lqmn_c64);

/// Legendre polynomial $P_n(z)$ of degree `n`
///
/// Corresponds to [`scipy.special.legendre_p`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.legendre_p.html
///
/// # Definition
///
/// $$
/// P_n(z) = \frac{1}{2^n n!} \frac{\dd^n}{\dd z^n} (z^2 - 1)^n
/// $$
///
/// for integer degree $n \ge 0$ and real or complex `z` [^DLMF].
///
/// - For $n < 0$, returns $P_{-n-1}(z)$ [^DLMF-neg].
///
/// # See also
/// - [`legendre_p_all`]: all Legendre polynomials up to degree `n`
/// - [`eval_legendre`](crate::eval_legendre): $P_n(z)$, also for non-integer $n$
/// - [`assoc_legendre_p`]: associated Legendre function of the 1st kind, $P_n^m(z)$
/// - [`legendre_q_all`]: Legendre functions of the 2nd kind and their derivatives
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/14.7.E13>.
/// [^DLMF-neg]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/14.9.E5>.
#[doc(alias = "eval_legendre")]
#[inline]
pub fn legendre_p<T: LegendrePArg>(n: i32, z: T) -> T {
    z.legendre_p(nonnegative_degree(n))
}

/// The degree -n - 1 for n < 0, where P_n^m = P_{-n-1}^m (DLMF 14.9.5)
//
// Unlike in xsf, where a negative degree gives z for P_n and 0 for P_n^m.
pub(crate) const fn nonnegative_degree(n: i32) -> c_int {
    if n < 0 { -(n + 1) } else { n }
}

/// All Legendre polynomials of the 1st kind up to degree `n`
///
/// Corresponds to [`scipy.special.legendre_p_all`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.legendre_p_all.html
///
/// # Definition
///
/// Vector of length `n + 1` whose entry at `j` is $P_j(z)$ (see [`legendre_p`]) for degrees $j = 0,
/// \dots, n$ [^DLMF].
///
/// # See also
/// - [`legendre_p`]: Legendre polynomial $P_n(z)$ of degree `n`
/// - [`legendre_q_all`]: Legendre functions of the 2nd kind and their derivatives
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/14.7.E13>.
#[doc(alias = "lpn", alias = "clpn")]
#[inline]
pub fn legendre_p_all<T: LegendrePArg>(n: usize, z: T) -> Vec<T> {
    z.legendre_p_all(n)
}

/// Spherical Legendre polynomial of degree `n` and order `m`
///
/// Corresponds to [`scipy.special.sph_legendre_p`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.sph_legendre_p.html
///
/// # Definition
///
/// $$
/// P_n^{(m)}(z) = \sqrt{\frac{2n + 1}{4\pi} \frac{(n - m)!}{(n + m)!}} \\, \mathsf{P}\_n^m(\cos z)
/// $$
///
/// for integer degree $n \ge 0$ and order $|m| \le n$, where $\mathsf{P}\_n^m$ is the Ferrers
/// function of the 1st kind with the Condon-Shortley phase $(-1)^m$ (see [`assoc_legendre_p`]).
/// This is the $\phi = 0$ factor of the spherical harmonic $Y_n^m(z, \phi)$ [^DLMF].
///
/// - Returns `0` for $n < 0$ or $|m| > n$.
/// - For real `z` outside $[0, \pi]$, the odd-order factor $\sqrt{1 - \cos^2 z}$ is taken as
///   $|\sin z|$.
/// - For complex `z` and odd `m` with $|m| \le n$, one factor of $\sin z$ is taken as its modulus
///   $|\sin z|$, as in xsf, so the result is not analytic in `z`.
///
/// # See also
/// - [`sph_legendre_p_all`]: all spherical Legendre polynomials up to degree `n` and order `m`
/// - [`sph_harm_y`](crate::sph_harm_y): spherical harmonics $Y_n^m(\theta, \phi)$
/// - [`assoc_legendre_p_norm`]: normalized associated Legendre polynomial of the 1st kind
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/14.30.E1>.
#[inline]
pub fn sph_legendre_p<T: LegendrePArg>(n: i32, m: i32, z: T) -> T {
    z.sph_legendre_p(n as c_int, m as c_int)
}

/// All spherical Legendre polynomials of the 1st kind
///
/// Corresponds to the value slice of [`scipy.special.sph_legendre_p_all`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.sph_legendre_p_all.html
///
/// # Definition
///
/// Table of shape `(n + 1, 2 * m + 1)` indexed by degree `0..=n` and order `-m..=m`, holding
/// $P_j^{(k)}(z)$ (see [`sph_legendre_p`]) [^DLMF].
///
/// - For complex `z`, entries of degree `j` and odd order `k` with $|k| \le j$ replace one factor
///   of $\sin z$ with $|\sin z|$ and are nonanalytic in `z`.
///
/// # Panics
/// If the table size overflows `usize`, or its allocation exceeds `isize::MAX` bytes.
///
/// # See also
/// - [`sph_legendre_p`]: spherical Legendre polynomial of degree `n` and order `m`
/// - [`sph_harm_y_all`](crate::sph_harm_y_all): all spherical harmonics up to degree `n` and order
///   `m`
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/14.30.E1>.
#[inline]
pub fn sph_legendre_p_all<T: LegendrePArg>(n: usize, m: usize, z: T) -> LegendreTable<T> {
    z.sph_legendre_p_all(n, m)
}

/// Degree of [`assoc_legendre_p`]: an `i32` for real or complex `z`, or an `f64` for real `z`
pub trait AssocLegendrePDegree<T>: crate::sealed::Sealed {
    fn assoc_legendre_p(self, m: i32, z: T) -> T;
}

impl<T: LegendrePArg> AssocLegendrePDegree<T> for i32 {
    #[inline]
    fn assoc_legendre_p(self, m: i32, z: T) -> T {
        z.assoc_legendre_p(nonnegative_degree(self), m as c_int, 2, false)
    }
}

impl AssocLegendrePDegree<f64> for f64 {
    #[inline]
    fn assoc_legendre_p(self, m: i32, x: f64) -> f64 {
        // Unlike in xsf, the scaled integer-degree path can return a finite 1e300.
        crate::xsf::specfun::lpmv(x, m, self)
    }
}

/// Associated Legendre function of the 1st kind, $P_n^m(z)$
///
/// With an `i32` degree, this corresponds to [`scipy.special.assoc_legendre_p`][scipy], and with an
/// `f64` degree, to [`scipy.special.lpmv`][lpmv].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.assoc_legendre_p.html
/// [lpmv]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.lpmv.html
///
/// # Definition
///
/// For integer degree $n \ge 0$ and integer order $0 \le m \le n$, this is the Ferrers function of
/// the 1st kind with the Condon-Shortley phase $(-1)^m$ [^DLMF-rodrigues]:
///
/// $$
/// P_n^m(z) = (-1)^m (1 - z^2)^{m/2} \frac{\dd^m}{\dd z^m} P_n(z)
/// $$
///
/// extended to complex `z` with type-2 branch cuts along $(-\infty, -1]$ and $[1, \infty)$ (the
/// principal branch of $(1 - z^2)^{1/2}$). Negative orders $-n \le m < 0$ satisfy $P_n^{-|m|}(z) =
/// (-1)^{|m|} \frac{(n - |m|)!}{(n + |m|)!} P_n^{|m|}(z)$ [^DLMF-neg]. For a real (`f64`) degree
/// $\nu$ and $x \in (-1, 1)$, it is the Ferrers function [^DLMF-ferrers]:
///
/// $$
/// \mathsf{P}\_\nu^m(x)
/// = \left(\frac{1 + x}{1 - x}\right)^{m/2}
///   \mathbf{F}\\!\left(\nu + 1, -\nu; 1 - m; \frac{1 - x}{2}\right)
/// $$
///
/// where $\mathbf{F}(a, b; c; u) = {}\_2F_1(a, b; c; u) / \Gamma(c)$ is Olver's regularized
/// hypergeometric function.
///
/// - The degree `n` is an `i32` for real or complex `z`, or an `f64` for real `z`.
/// - For $n \ge 0$, an `i32` degree gives `0` for $|m| > n$, whereas an integer `f64` degree gives
///   the Ferrers function for $m < -n$ and $-1 \le z \le 1$, with limits $+\infty$ at $z = -1$ and
///   `0` at $z = 1$.
/// - A degree $n < 0$ gives the same result as $-n - 1$, $P_{-n-1}^m(z)$ [^DLMF-neg], except at
///   $z = -1$ for an `f64` degree.
/// - For real `z` with $|z| > 1$ and $0 < |m| \le n$ (or any `f64` degree with $m \ne 0$), returns
///   `NaN`.
///
/// # See also
/// - [`assoc_legendre_p_norm`]: normalized associated Legendre polynomial of the 1st kind
/// - [`assoc_legendre_p_all`]: all associated Legendre polynomials up to degree `n` and order `m`
/// - [`legendre_p`]: Legendre polynomial $P_n(z)$ of degree `n`
///
/// [^DLMF-ferrers]: NIST Digital Library of Mathematical Functions,
///   <https://dlmf.nist.gov/14.3.E1>.
/// [^DLMF-rodrigues]: NIST Digital Library of Mathematical Functions,
///   <https://dlmf.nist.gov/14.7.E8>.
/// [^DLMF-neg]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/14.9.E3>
///   and <https://dlmf.nist.gov/14.9.E5>.
#[doc(alias = "lpmv", alias = "pmv")]
#[inline]
pub fn assoc_legendre_p<N: AssocLegendrePDegree<T>, T>(n: N, m: i32, z: T) -> T {
    n.assoc_legendre_p(m, z)
}

/// All associated Legendre polynomials of the 1st kind
///
/// Corresponds to the value slice of [`scipy.special.assoc_legendre_p_all`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.assoc_legendre_p_all.html
///
/// # Definition
///
/// Table of shape `(n + 1, 2 * m + 1)` indexed by degree `0..=n` and order `-m..=m`, holding
/// $P_j^k(z)$ with the Condon-Shortley phase $(-1)^k$ and type-2 branch cuts along $(-\infty, -1]$
/// and $[1, \infty)$ (see [`assoc_legendre_p`]) [^DLMF].
///
/// # Panics
/// If the table size overflows `usize`, or its allocation exceeds `isize::MAX` bytes.
///
/// # See also
/// - [`assoc_legendre_p`]: associated Legendre function of the 1st kind, $P_n^m(z)$
/// - [`assoc_legendre_p_norm_all`]: all normalized associated Legendre polynomials of the 1st kind
/// - [`assoc_legendre_q_all`]: all associated Legendre functions of the 2nd kind and derivatives
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/14.7.E8>.
#[doc(alias = "lpmn")]
#[inline]
pub fn assoc_legendre_p_all<T: LegendrePArg>(n: usize, m: usize, z: T) -> LegendreTable<T> {
    z.assoc_legendre_p_all(n, m, 2, false)
}

/// Normalized associated Legendre polynomial of the 1st kind
///
/// Corresponds to [`scipy.special.assoc_legendre_p`][scipy] with `norm=True`.
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.assoc_legendre_p.html
///
/// # Definition
///
/// $$
/// \bar{P}\_n^m(z) = \sqrt{\frac{2n + 1}{2} \frac{(n - m)!}{(n + m)!}} \\, P_n^m(z)
/// $$
///
/// for integer degree $n \ge 0$ and order $|m| \le n$, where $P_n^m(z)$ is the unnormalized
/// associated Legendre polynomial with the Condon-Shortley phase $(-1)^m$ and type-2 branch cuts
/// along $(-\infty, -1]$ and $[1, \infty)$ (see [`assoc_legendre_p`]). With this normalization,
/// $\int_{-1}^1 \bar{P}\_l^m(x) \bar{P}\_n^m(x) \dd x = \delta_{l,n}$ for fixed $m$ [^DLMF].
///
/// - Returns `0` for $n < 0$ or $|m| > n$.
/// - For real `z` with $|z| > 1$ and $0 < |m| \le n$, returns `NaN`.
///
/// # See also
/// - [`assoc_legendre_p`]: unnormalized associated Legendre function of the 1st kind, $P_n^m(z)$
/// - [`assoc_legendre_p_norm_all`]: all normalized associated Legendre polynomials up to degree
///   `n` and order `m`
/// - [`sph_legendre_p`]: spherical Legendre polynomial (scaled by $1/\sqrt{2\pi}$)
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/14.17.E6>.
#[inline]
pub fn assoc_legendre_p_norm<T: LegendrePArg>(n: i32, m: i32, z: T) -> T {
    z.assoc_legendre_p(n as c_int, m as c_int, 2, true)
}

/// All normalized associated Legendre polynomials of the 1st kind
///
/// Corresponds to the value slice of [`scipy.special.assoc_legendre_p_all`][scipy] with
/// `norm=True`.
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.assoc_legendre_p_all.html
///
/// # Definition
///
/// Table of shape `(n + 1, 2 * m + 1)` indexed by degree `0..=n` and order `-m..=m`, holding
/// $\bar{P}\_j^k(z)$ with the Condon-Shortley phase $(-1)^k$ and type-2 branch cuts along
/// $(-\infty, -1]$ and $[1, \infty)$ (see [`assoc_legendre_p_norm`]) [^DLMF].
///
/// # Panics
/// If the table size overflows `usize`, or its allocation exceeds `isize::MAX` bytes.
///
/// # See also
/// - [`assoc_legendre_p`]: unnormalized associated Legendre function of the 1st kind, $P_n^m(z)$
/// - [`assoc_legendre_p_norm`]: normalized associated Legendre polynomial of the 1st kind
/// - [`assoc_legendre_p_all`]: all unnormalized associated Legendre polynomials of the 1st kind
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/14.17.E6>.
#[inline]
pub fn assoc_legendre_p_norm_all<T: LegendrePArg>(n: usize, m: usize, z: T) -> LegendreTable<T> {
    z.assoc_legendre_p_all(n, m, 2, true)
}

/// All Legendre functions of the 2nd kind and their derivatives
///
/// Corresponds to [`scipy.special.lqn`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.lqn.html
///
/// # Definition
///
/// $$
/// Q_j(z) = \frac{1}{2} P_j(z) \ln\\!\left(\frac{1 + z}{\pm(1 - z)}\right) -
/// \sum_{k=1}^j \frac{1}{k} P_{k-1}(z) P_{j-k}(z)
/// $$
///
/// with the $+$ sign (Ferrers function $\mathsf{Q}\_j$ [^DLMF-in]) for $|z| \le 1$ and the $-$ sign
/// (exterior function $Q_j$ [^DLMF-out]) for $|z| > 1$. Returns two vectors of length `n + 1`
/// holding $Q_j(z)$ and $Q_j\'(z)$ for degrees $j = 0, \dots, n$.
///
/// - At $z = 1$, and at `f64` $z = -1$, returns `1e300` for all entries, matching SciPy.
///
/// # See also
/// - [`assoc_legendre_q_all`]: all associated Legendre functions of the 2nd kind and derivatives
/// - [`legendre_p_all`]: all Legendre polynomials of the 1st kind up to degree `n`
///
/// [^DLMF-in]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/14.7.E2> and
///   <https://dlmf.nist.gov/14.7.E4>.
/// [^DLMF-out]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/14.7.E7>.
#[doc(alias = "lqn")]
#[inline]
pub fn legendre_q_all<T: LegendreQArg>(n: usize, z: T) -> (Vec<T>, Vec<T>) {
    z.legendre_q_all(n)
}

/// All associated Legendre functions of the 2nd kind and their derivatives
///
/// Corresponds to [`scipy.special.lqmn`][scipy] with the degree and order axes swapped.
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.lqmn.html
///
/// # Definition
///
/// $$
/// \mathsf{Q}\_j^k(z) = (-1)^k (1 - z^2)^{k/2} \frac{\dd^k}{\dd z^k} \mathsf{Q}\_j(z)
/// \quad (|z| \le 1),
/// \qquad
/// Q_j^k(z) = (z^2 - 1)^{k/2} \frac{\dd^k}{\dd z^k} Q_j(z)
/// \quad (|z| > 1)
/// $$
///
/// where the interior branch ($|z| \le 1$) is the Ferrers function of the 2nd kind with the
/// Condon-Shortley phase $(-1)^k$ [^DLMF-in] and the exterior branch ($|z| > 1$) is the exterior
/// associated Legendre function of the 2nd kind [^DLMF-out]. Returns the values and their
/// derivatives with respect to `z`, as two tables indexed by degree `0..=n` and order `0..=m`.
///
/// - At $z = \pm 1$, returns `1e300` for all entries, matching SciPy.
///
/// # Panics
/// If the table size overflows `usize`, or an allocation exceeds `isize::MAX` bytes.
///
/// # See also
/// - [`assoc_legendre_p_all`]: all associated Legendre polynomials of the 1st kind
/// - [`legendre_p_all`]: all Legendre polynomials of the 1st kind up to degree `n`
/// - [`legendre_q_all`]: all Legendre functions of the 2nd kind and their derivatives
///
/// [^DLMF-in]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/14.7.E9>.
/// [^DLMF-out]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/14.7.E12>.
#[doc(alias = "lqmn")]
#[inline]
pub fn assoc_legendre_q_all<T: LegendreQArg>(
    n: usize,
    m: usize,
    z: T,
) -> (LegendreTable<T>, LegendreTable<T>) {
    z.assoc_legendre_q_all(n, m)
}
