#![allow(clippy::cast_possible_wrap)]

use core::array;
use core::ffi::c_int;
use core::ops::{Add, Mul};
use core::slice;
use std::sync::LazyLock;

use core::f64::consts::{E, FRAC_1_SQRT_2, FRAC_2_PI, FRAC_PI_2, FRAC_PI_4, LN_2, PI, TAU};

use num_complex::Complex;
use num_traits::ToPrimitive;

use crate::consts::{EGAMMA, EPSILON_SQ, FRAC_PI_SQ_6, I32_MAX, LN_EPSILON, LN_PI, SQRT_FRAC_2_PI};
use crate::ext::{ln_dd, ln_dd_c64, ln_dd_series, ln_gamma_stirling};
use crate::utils::{integer_distance, is_neg_int, mul_exp, neg_if_odd, pow2};
use crate::xsf::airy::{airy, airy_scaled};
use crate::xsf::amos::{self, ierr_to_sferr, set_error_and_nan};
use crate::xsf::c64::{C64, ViaC64, c64};
use crate::xsf::cephes::consts::{MAXLOG, MINLOG};
use crate::xsf::cephes::dd_real::{
    DoubleDouble as Dd, dd, frexp_f64, ldexp_f64, two_prod, two_sum,
};
use crate::xsf::cephes::{
    LGAM_STIRLING_MIN, airy_negative_asymptotic, gamma, gammasgn, ikv_asymptotic_uniform_dd,
    ikv_asymptotic_uniform_sums, ikv_asymptotic_uniform_sums_from, iv_power_series, lgam,
    lgam_stirling_corr, lgam1p,
};
use crate::xsf::complex::Num as _;
use crate::xsf::log_exp::log1mexp;
use crate::xsf::phase::{Quadrant, reduce_radians_dd};
use crate::xsf::specfun;
use crate::xsf::specfun::SPECFUN_BIG;
use crate::xsf::tools::kahan_step;
use crate::xsf::trig::{cephes_cospi, cephes_sinpi};

mod real_axis;
mod sequence;
use real_axis::SMALL_PART;
pub(crate) use real_axis::{
    is_next_to_real_axis, keep_small_part, keep_small_part_h, keep_small_part_i,
};
use real_axis::{keep_small_part_j, keep_small_part_k, keep_small_part_y};
use sequence::Kind;
pub use sequence::{
    bessel_i_seq, bessel_ie_seq, bessel_j_seq, bessel_je_seq, bessel_k_seq, bessel_ke_seq,
    bessel_y_seq, bessel_ye_seq, hankel_1_seq, hankel_1e_seq, hankel_2_seq, hankel_2e_seq,
};

// the arithmetic bounds are needed for `bessel_diff_formula` in `scipy_special::bessel_prime`, and
// `Into` for the Hankel functions, which are complex for real arguments too
pub trait BesselArg:
    crate::sealed::Sealed
    + sequence::SequenceArg
    + Copy
    + From<f64>
    + Into<Complex<f64>>
    + Add<Output = Self>
    + Mul<Output = Self>
{
    fn bessel_j(self, v: f64) -> Self;
    fn bessel_je(self, v: f64) -> Self;
    fn bessel_y(self, v: f64) -> Self;
    fn bessel_ye(self, v: f64) -> Self;
    fn bessel_i(self, v: f64) -> Self;
    /// `bessel_i` as in xsf, where the overflow of a part makes both inf or NaN
    fn bessel_i_xsf(self, v: f64) -> Self;
    fn bessel_ie(self, v: f64) -> Self;
    fn bessel_k(self, v: f64) -> Self;
    fn bessel_ke(self, v: f64) -> Self;
}

// Unlike in xsf, evaluate at +0 and apply the integer-order parity f(-0) = (-1)^v f(+0).
#[inline]
fn bessel_at_negative_zero(v: f64, x: f64, f: impl FnOnce(f64) -> f64) -> f64 {
    if x == 0.0 && x.is_sign_negative() && v.fract() == 0.0 {
        return neg_if_odd(v, f(0.0));
    }
    f(x)
}

/// `(-1)^n` for J and Y and 1 for I and K: `f_-n / f_n` at integer n, and the sign of `f_(n-1)` in
/// the recurrence (DLMF 10.4.1, 10.27.1 and 10.27.3)
#[inline]
fn bessel_parity(kind: Kind) -> f64 {
    if matches!(kind, Kind::J | Kind::Y) {
        -1.0
    } else {
        1.0
    }
}

/// `f_v(x)` for an integer `|v| <= 22` with AMOS's scaling `kode`, or `None` for other orders, tiny
/// or non-finite x, and where `f_0` or `f_v` isn't normal
///
/// Unlike in xsf, use the much faster cephes `f_0` and `f_1`, and recur to the other orders or sum
/// the power series. They lack the limits at 0 and infinity, and digits for subnormal x.
#[inline]
fn bessel_integer_order(
    kind: Kind,
    kode: i32,
    v: f64,
    x: f64,
    [f0, f1]: [fn(f64) -> f64; 2],
) -> Option<f64> {
    match v {
        _ if !x.is_normal() => None,
        0.0 => Some(f0(x)),
        1.0 => Some(f1(x)),
        -1.0 => Some(bessel_parity(kind) * f1(x)),
        // 22! is the last exact factorial. Below ε, f_v is often subnormal, where `powf` is slow.
        _ if v.abs() <= 22.0 && v.fract() == 0.0 && x.abs() > f64::EPSILON => {
            bessel_recurrence(kind, kode, v, x, [f0, f1])
        },
        _ => None,
    }
}

/// `f_v(x)` for an integer `2 <= |v| <= 22` from a recurrence in its stable direction (DLMF
/// 10.74(iv)), or from the power series at small x
fn bessel_recurrence(
    kind: Kind,
    kode: i32,
    v: f64,
    x: f64,
    [f0, f1]: [fn(f64) -> f64; 2],
) -> Option<f64> {
    let parity = bessel_parity(kind);
    let (n, order) = (v.abs(), v.abs() as u32);
    let stable_upward = match kind {
        Kind::J => x.abs() >= n,
        Kind::I => x.abs() >= n * n,
        _ => true,
    };
    let f = if stable_upward {
        // K_0 can be subnormal where K_n is not, and I_0 infinite.
        let start = Some(f0(x)).filter(|f| f.is_normal())?;
        let t = if kind == Kind::I { -x } else { x };
        (1..order).fold([start, f1(x)], |f, k| bessel_step(f, f64::from(k), t, parity))[1]
    } else if x * x <= 2.0 * (n + 1.0) {
        let scale = if kode == 2 { (-x.abs()).exp() } else { 1.0 };
        bessel_power_series(order, x, parity) * scale
    } else {
        let [r0, r1] = bessel_ratios_downward(order, x, parity);
        if r0.abs() <= r1.abs() {
            r0 * f0(x)
        } else {
            r1 * f1(x)
        }
    };
    let sign = if v < 0.0 && order % 2 == 1 {
        parity
    } else {
        1.0
    };
    f.is_normal().then_some(sign * f)
}

/// `[f_k, f_(k+1)]` from `[f_(k-1), f_k]`, with `t = -x` for I and else `t = x`, or
/// `[f_k, f_(k-1)]` from `[f_(k+1), f_k]` for J and I with `t = x` (DLMF 10.6.1 and 10.29.1)
#[inline]
fn bessel_step([a, b]: [f64; 2], k: f64, t: f64, parity: f64) -> [f64; 2] {
    [b, 2.0 * k / t * b + parity * a]
}

/// `J_n(x)` for `parity = -1` or `I_n(x)` for `parity = 1` from the power series (DLMF 10.2.2 and
/// 10.25.2), for `x^2 <= 2 (n + 1)` and `n <= 22`
fn bessel_power_series(n: u32, x: f64, parity: f64) -> f64 {
    let h = 0.5 * x;
    // Term k is at most 1 / (2^k k!), and n! is exact.
    let sum = (1..=15)
        .rev()
        .fold(1.0, |sum, k| 1.0 + parity * h * h / f64::from(k * (n + k)) * sum);
    h.powf(f64::from(n)) / (1..=n).map(f64::from).product::<f64>() * sum
}

/// `[f_n / f_0, f_n / f_1]` for J (`parity = -1`) or I (`parity = 1`) by recurring down
fn bessel_ratios_downward(n: u32, x: f64, parity: f64) -> [f64; 2] {
    let step = |f, k| bessel_step(f, f64::from(k), x, parity);
    // This top is for I at large |x|, where the other solution decays by ~exp((top^2 - n^2) / |x|)
    // from top to n. The 7 is a margin for J next to its turning point x = n.
    let top = (f64::from(n * n) - LN_EPSILON * x.abs()).sqrt() as u32 + 7;
    let at_n = (n + 1..=top).rev().fold([0.0, 1.0], step);
    let [f1, f0] = (1..=n).rev().fold(at_n, step);
    [at_n[1] / f0, at_n[1] / f1]
}

impl BesselArg for f64 {
    #[inline]
    fn bessel_j(self, v: f64) -> Self {
        bessel_integer_order(Kind::J, 1, v, self, [bessel_j0, bessel_j1])
            .unwrap_or_else(|| bessel_at_negative_zero(v, self, |x| cyl_bessel_j_f64(v, x)))
    }
    #[inline]
    fn bessel_je(self, v: f64) -> Self {
        bessel_integer_order(Kind::J, 1, v, self, [bessel_j0, bessel_j1])
            .unwrap_or_else(|| bessel_at_negative_zero(v, self, |x| cyl_bessel_je_f64(v, x)))
    }
    #[inline]
    fn bessel_y(self, v: f64) -> Self {
        bessel_integer_order(Kind::Y, 1, v, self, [bessel_y0, bessel_y1])
            .unwrap_or_else(|| cyl_bessel_y_f64(v, self))
    }
    #[inline]
    fn bessel_ye(self, v: f64) -> Self {
        bessel_integer_order(Kind::Y, 1, v, self, [bessel_y0, bessel_y1])
            .unwrap_or_else(|| cyl_bessel_ye_f64(v, self))
    }
    #[inline]
    fn bessel_i(self, v: f64) -> Self {
        bessel_integer_order(Kind::I, 1, v, self, [bessel_i0, bessel_i1])
            .unwrap_or_else(|| bessel_at_negative_zero(v, self, |x| cyl_bessel_i_f64(v, x)))
    }
    #[inline]
    fn bessel_i_xsf(self, v: f64) -> Self {
        self.bessel_i(v)
    }
    #[inline]
    fn bessel_ie(self, v: f64) -> Self {
        bessel_integer_order(Kind::I, 2, v, self, [bessel_i0e, bessel_i1e])
            .unwrap_or_else(|| bessel_at_negative_zero(v, self, |x| cyl_bessel_ie_f64(v, x)))
    }
    #[inline]
    fn bessel_k(self, v: f64) -> Self {
        cyl_bessel_k_f64(v, self)
    }
    #[inline]
    fn bessel_ke(self, v: f64) -> Self {
        cyl_bessel_ke_f64(v, self)
    }
}

// Unlike in xsf, `keep_small_part_*` recovers what AMOS loses next to the real axis.
impl BesselArg for Complex<f64> {
    #[inline]
    fn bessel_j(self, v: f64) -> Self {
        if let Some(x) = positive_real_axis(v, self) {
            Complex::new(x.bessel_j(v), self.im)
        } else {
            self.via(|z| {
                let j = recover_underflow::<true>(cyl_bessel_j_c64(v, z), v, z, 1);
                keep_small_part_j(recover_overflow(j, v, z, J_FROM_H, C64::ZERO), v, z, 1)
            })
        }
    }
    #[inline]
    fn bessel_je(self, v: f64) -> Self {
        if let Some(x) = positive_real_axis(v, self) {
            Complex::new(x.bessel_je(v), self.im)
        } else {
            self.via(|z| {
                let je = recover_underflow::<true>(cyl_bessel_je_c64(v, z), v, z, 2);
                keep_small_part_j(je, v, z, 2)
            })
        }
    }
    #[inline]
    fn bessel_y(self, v: f64) -> Self {
        if let Some(x) = positive_real_axis(v, self) {
            Complex::new(x.bessel_y(v), self.im)
        } else {
            self.via(|z| {
                let y = cyl_bessel_y_c64(v, z);
                // Unlike in xsf, take the signed overflow at small arguments from one term.
                if y.is_nan()
                    && let Some(k) = bessel_small_argument_overflow(v, z, 1.0)
                {
                    -k
                } else {
                    keep_small_part_y(recover_overflow(y, v, z, Y_FROM_H, C64::ZERO), v, z, 1)
                }
            })
        }
    }
    #[inline]
    fn bessel_ye(self, v: f64) -> Self {
        if let Some(x) = positive_real_axis(v, self) {
            Complex::new(x.bessel_ye(v), self.im)
        } else {
            self.via(|z| {
                let ye = bessel_y_positive_axis_overflow(v, z, cyl_bessel_ye_c64(v, z));
                keep_small_part_y(ye, v, z, 2)
            })
        }
    }
    #[inline]
    fn bessel_i(self, v: f64) -> Self {
        self.via(|z| {
            let i = imaginary_axis_i(v, z).unwrap_or_else(|| cyl_bessel_i_amos(v, z, true));
            keep_small_part_i(recover_underflow::<false>(i, v, z, 1), v, z, 1)
        })
    }
    #[inline]
    fn bessel_i_xsf(self, v: f64) -> Self {
        self.via(|z| keep_small_part_i(cyl_bessel_i_c64(v, z), v, z, 1))
    }
    #[inline]
    fn bessel_ie(self, v: f64) -> Self {
        self.via(|z| {
            let ie = imaginary_axis_i(v, z).unwrap_or_else(|| cyl_bessel_ie_amos(v, z, true));
            keep_small_part_i(recover_underflow::<false>(ie, v, z, 2), v, z, 2)
        })
    }
    #[inline]
    fn bessel_k(self, v: f64) -> Self {
        self.via(|z| keep_small_part_k(cyl_bessel_k_kode::<true>(v, z, 1), v, z, 1))
    }
    #[inline]
    fn bessel_ke(self, v: f64) -> Self {
        self.via(|z| keep_small_part_k(cyl_bessel_ke_c64(v, z), v, z, 2))
    }
}

/// Recover complex I and J underflows using the right half-plane I (DLMF 10.27.6 and 10.34.1).
///
/// Unlike in xsf, keep the result scaled through the phase rotation.
fn recover_underflow<const J: bool>(value: C64, v: f64, z: C64, kode: i32) -> C64 {
    // Two significands lift even the least subnormal above exp(-elim).
    const SHIFT: i32 = 2 * f64::MANTISSA_DIGITS as i32;

    // Negative noninteger orders need Y or K too.
    if value != C64::ZERO
        || z == C64::ZERO
        || v.abs() > AMOS_MAX_ORDER
        || (v < 0.0 && v != v.trunc())
    {
        return value;
    }
    let az = z.norm();
    match amos::i_sequence_method(az, v.abs()) {
        amos::IMethod::Series => {
            return bessel_series_underflow::<J>(v, z, az, kode).unwrap_or(value);
        },
        amos::IMethod::Uniform => {},
        _ => return value,
    }
    let (w, phase) = if J {
        let sign = if z.im < 0.0 { -1.0 } else { 1.0 };
        (c64(z.im.abs(), -sign * z.re), sign * v * 0.5)
    } else if z.re < 0.0 {
        (-z, if z.im < 0.0 { -v } else { v })
    } else {
        (z, 0.0)
    };
    let i = amos::tiny_uniform_i(w, v.abs(), kode, f64::from(SHIFT) * LN_2);
    let y = rotate(i, phase).ldexp(-SHIFT);
    if y == C64::ZERO { value } else { y }
}

// Unlike in xsf, use the real overload on the positive axis within AMOS's range.
fn positive_real_axis(v: f64, z: Complex<f64>) -> Option<f64> {
    let x = z.re;
    let in_range = (f64::MIN_POSITIVE..=AMOS_MAX_ORDER).contains(&x);
    (z.im == 0.0 && in_range && v.abs() <= AMOS_MAX_ORDER).then_some(x)
}

/// Whether the oscillatory or turning-point expansion applies at x to some order `center - n`,
/// `center - n + 2`, ..., `center + n` of an n-th difference (DLMF 10.6.7), as their shared cutoff
// Unlike in xsf, use the real expansions with a double-double phase on the axes.
#[inline]
pub(crate) fn oscillatory_cutoff(x: f64, (center, n): (f64, u32)) -> bool {
    // Approximate binu's uniform dispatch for 2x < v^2 above fnul. Include one turning-point width
    // below the order (DLMF 10.19.8) for adjacent orders.
    let applies = |order: f64| {
        x + x < order * order && order.max(x) > amos::MACH.4 && (order - x).powi(3) <= order
    };
    let nf = f64::from(n);
    (0..=n).any(|k| applies((center - (nf - f64::from(k) * 2.0)).abs()))
        && (center.abs() + nf).max(x) <= AMOS_MAX_ORDER
}

#[inline]
fn cut_jy(v: f64, z: C64) -> Option<(f64, f64)> {
    z.is_real()
        .then(|| bessel_jy_large_order(v, -z.re))
        .flatten()
}

/// J on the upper lip of the cut (DLMF 10.11.1) from the real expansions
#[inline]
pub(crate) fn bessel_j_cut(v: f64, z: C64) -> Option<C64> {
    let (j, _) = cut_jy(v, z)?;
    Some(rotate(c64(j, 0.0), v))
}

/// Y on the upper lip of the cut (DLMF 10.11.2) from the real expansions
#[inline]
pub(crate) fn bessel_y_cut(v: f64, z: C64) -> Option<C64> {
    let (j, y) = cut_jy(v, z)?;
    let c = cephes_cospi(v);
    Some(c64(c * y, 2.0 * c * j - cephes_sinpi(v) * y))
}

/// Unlike in xsf, rotate real J for both scalings of I on the imaginary axis (DLMF 10.27.6).
#[inline]
fn imaginary_axis_i(v: f64, z: C64) -> Option<C64> {
    let x = z.im.abs();
    if z.re == 0.0 && oscillatory_cutoff(x, (v, 0)) {
        let (j, _) = bessel_jy_large_order(v, x)?;
        Some(rotate(c64(j, 0.0), z.im.signum() * v / 2.0))
    } else {
        None
    }
}

// Translated from `xsf/cpu/bessel.h` (scipy/xsf@117df23)

pub(crate) fn rotate(z: C64, v: f64) -> C64 {
    let c = cephes_cospi(v);
    let s = cephes_sinpi(v);

    c64(c * z.re - s * z.im, s * z.re + c * z.im)
}

fn rotate_jy(j: C64, y: C64, v: f64) -> C64 {
    let c = cephes_cospi(v);
    let s = cephes_sinpi(v);

    if c == 0.0 {
        // half-integer v: c * j is 0, but NaN if j overflowed
        return -s * y;
    }
    c * j - s * y
}

fn reflect_jy(jy: &mut C64, v: f64) -> bool {
    /* NB: Y_v may be huge near negative integers -- so handle exact
     *     integers carefully
     */
    if v != v.floor() {
        return false;
    }

    let i = (v - 16384.0 * (v / 16384.0).floor()) as i32;
    *jy = neg_if_odd(i, *jy);
    true
}

fn reflect_i(_ik: &mut C64, v: f64) -> bool {
    v == v.floor() /* I is symmetric for integer v */
}

fn rotate_i(i: C64, k: C64, v: f64) -> C64 {
    // Unlike in xsf (scipy/xsf#383), sinpi(v) instead of the inaccurate sin(π v).
    let s = cephes_sinpi(v) * FRAC_2_PI;

    i + s * k
}

/// The signature of `amos::besi`, `besj`, `besk` and `besy`.
type AmosBessel = fn(C64, f64, i32, i32, &mut [C64], &mut i32) -> i32;

fn amos_hankel<const M: i32>(
    z: C64,
    v: f64,
    kode: i32,
    n: i32,
    cy: &mut [C64],
    ierr: &mut i32,
) -> i32 {
    amos::besh(z, v, kode, M, n, cy, ierr)
}

/// Returns the order `v` result of the AMOS routine `bes` and its `ierr`, with the result set to
/// NaN on the errors of `set_error_and_nan`.
fn amos1(bes: AmosBessel, z: C64, v: f64, kode: i32) -> (C64, i32) {
    let n = 1;
    let mut ierr = 0;
    let mut cy = C64::NAN;
    let nz = bes(z, v, kode, n, slice::from_mut(&mut cy), &mut ierr);
    set_error_and_nan(ierr_to_sferr(nz, ierr), &mut cy);
    (cy, ierr)
}

/// Whether AMOS overflowed (`ierr = 2`) on the real axis `z >= 0`, where the result is `+-inf`.
fn overflowed_real(ierr: i32, z: C64) -> bool {
    ierr == 2 && z.re >= 0.0 && z.is_real()
}

/// AMOS limits both the order and |z| to 2^51.
pub(super) const AMOS_MAX_ORDER: f64 = 0.5 / amos::MACH.0;

/// Whether `J_v(x) = 0` and `Y_v(x) = -inf` in f64, for real `z = x` and a finite order `v` above
/// the AMOS limit of 2^51.
///
/// With `w = sqrt(1 - (x / v)^2)` and `t = v (atanh(w) - w) >= v w^3 / 3`, `|J_v(x)| <= e^-t`
/// (DLMF 10.14.5) and `Y_v(x) ~ -e^t / sqrt(pi v w / 2)` (DLMF 10.19.3), where
/// `e^t > f64::MAX^2` leaves room for the square root.
fn jy_huge_order(v: f64, z: C64) -> bool {
    let s = z.re.abs() / v;
    let w2 = (1.0 - s) * (1.0 + s);
    let huge = v > AMOS_MAX_ORDER && v.is_finite();
    huge && z.is_real() && v * w2 * w2.sqrt() / 3.0 > 2.0 * MAXLOG
}

/// Whether the Airy exponent of `J_v(x)` and `Y_v(x)` exceeds `2 MAXLOG`, for `v >= 1`.
///
/// The exponent is `v (ln((1 + w) v / x) - w)`, with `w` in `[0, 1]`. Dropping `ln(1 + w)` and
/// `ln(v)` and replacing `w` by 1 gives a lower bound without evaluating the Airy parameters.
fn jy_beyond_airy_range(v: f64, x: f64) -> bool {
    0.0 < x && x <= 1.0 && v * (-x.ln() - 1.0) > 2.0 * MAXLOG
}

/// `jy_beyond_airy_range` for the orders where AMOS reaches its overflow check.
///
/// This keeps AMOS's small-order formulas and its order-limit error unchanged: `besh` uses the
/// small-z formulas up to order 2 before its overflow check.
fn jy_beyond_amos_range(v: f64, x: f64) -> bool {
    v > 2.0 && v <= AMOS_MAX_ORDER && jy_beyond_airy_range(v, x)
}

/// `amos1` of `besj`. Unlike in xsf, 0 instead of NaN for a `jy_huge_order`, with the sign of
/// `J_v(-x) = (-1)^v J_v(x)` for an integer `v`.
fn amos_j(z: C64, v: f64, kode: i32) -> (C64, i32) {
    if jy_huge_order(v, z) {
        let sign = if v % 2.0 == 1.0 { z.re } else { 1.0 };
        return (c64(0.0_f64.copysign(sign), 0.0), 0);
    }
    // The scaling e^-|Im z| is 1 here, so this ignores `kode`.
    if j_uses_hankel(v, z) {
        let (h, ierr) = amos1(amos_hankel::<1>, z, v, 1);
        return (c64(h.re, 0.0), ierr);
    }
    // Unlike in xsf, skip the power series when its leading exponent v * ln(x/2) - ln(Γ(v + 1))
    // is already below AMOS's -elim cutoff.
    if z.is_real() && jy_beyond_amos_range(v, z.re.abs()) {
        let ierr = if v > AMOS_MAX_ORDER.sqrt() { 3 } else { 0 };
        return (C64::ZERO, ierr);
    }
    amos1(amos::besj, z, v, kode)
}

/// Unlike in xsf, use `J_v(x) = Re H1_v(x)` (DLMF 10.4.3) where `besj` can lose accuracy
/// recurring down from `fnul`.
fn j_uses_hankel(v: f64, z: C64) -> bool {
    let (.., fnul) = amos::MACH;
    z.is_real() && z.re > fnul && v <= fnul
}

/// `amos1` of `besy`. Unlike in xsf, an overflow (`ierr = 2`) instead of `ierr = 4` for a
/// `jy_huge_order`.
fn amos_y(z: C64, v: f64, kode: i32) -> (C64, i32) {
    if jy_huge_order(v, z) {
        return (C64::NAN, 2);
    }
    // Unlike in xsf, skip both Hankel kernels when the Airy exponent already exceeds their AMOS
    // overflow cutoff, MAXLOG, by a factor of two.
    if z.is_real() && jy_beyond_amos_range(v, z.re) {
        return (C64::NAN, 2);
    }
    amos1(amos::besy, z, v, kode)
}

pub(crate) fn cyl_bessel_ie_c64(v: f64, z: C64) -> C64 {
    cyl_bessel_ie_amos(v, z, false)
}

fn cyl_bessel_ie_amos(mut v: f64, z: C64, recover_reflection: bool) -> C64 {
    let kode = 2;
    let mut sign = 1;

    if v.is_nan() || z.is_nan() {
        return C64::NAN;
    }
    if v < 0.0 {
        v = -v;
        sign = -1;
    }
    let (mut cy, _) = amos1(amos::besi, z, v, kode);

    if sign == -1 && !reflect_i(&mut cy, v) {
        let (mut cy_k, ierr) = amos1(amos::besk, z, v, kode);
        // Unlike in xsf, let each part overflow on its own.
        let s = c64(-z.re.abs(), 0.0);
        if recover_reflection
            && ierr == 2
            && let Some(value) = recover_bessel_ik(I_FROM_H, -v, &[(1.0, 0.0)], z, s)
        {
            return value;
        }
        /* adjust scaling to match zbesi */
        cy_k *= C64::cis(z.im).conj();
        if z.re > 0.0 {
            // Unlike in xsf, apply e^-2x as (e^-x)^2 if it underflows, as the result may not.
            let e2 = (-2.0 * z.re).exp();
            cy_k = if e2 >= f64::MIN_POSITIVE {
                cy_k * e2
            } else {
                let e = (-z.re).exp();
                cy_k * e * e
            };
        }
        // Unlike in xsf (scipy/xsf#383), an AMOS overflow of K_v(x) is inf instead of NaN.
        if overflowed_real(ierr, z) {
            cy_k = C64::INFINITY;
        }
        /* v -> -v */
        cy = rotate_i(cy, cy_k, v);
    }

    cy
}

fn cyl_bessel_i_f64(v: f64, x: f64) -> f64 {
    if v == v.floor() && (v < 0.0 || x < 0.0) {
        let i = cyl_bessel_i_f64(v.abs(), x.abs());
        return if x < 0.0 { neg_if_odd(v, i) } else { i };
    }
    // Unlike in xsf, use the faster real expansions for v > 0 and x > 0, where `real_debye` applies
    // or the terms of the power series don't grow at first.
    let outside = v * v + x * x >= REAL_DEBYE_MIN.powi(2);
    let fast = v > 0.0 && x > 0.0 && (outside || x * x <= 4.0 * (v + 1.0));
    if fast && let Some(i) = real_i_positive(v, x, 0.0) {
        i
    } else {
        crate::xsf::cephes::iv(v, x)
    }
}

/// `e^shift I_v(x)` for `x > 0`, or `None` where AMOS is as accurate or the real expansions don't
/// apply
fn real_i_positive(v: f64, x: f64, shift: f64) -> Option<f64> {
    let order = v.abs();
    // The series halves x, which is inexact for subnormal x. For x <= 2 the terms are
    // nonincreasing, and 1/Γ(v + 1) stays normal through v = 170.
    let small = x <= 2.0 && order <= 170.0;
    let inside = order * order + x * x < REAL_DEBYE_MIN.powi(2);
    let i = if real_i_underflows(order, x) {
        0.0
    } else if x.is_normal()
        && (small || inside && !amos::binu_uses_large_argument(x, order, amos::MACH.3))
    {
        iv_power_series(order, x, shift.exp())
    } else {
        real_debye::<true>(order, x, shift)?
    };
    if v > 0.0 || v == v.floor() {
        return Some(i);
    }
    if i == 0.0 {
        return None; // K overflows
    }
    // DLMF 10.27.2
    let k = FRAC_2_PI * cephes_sinpi(order) * mul_exp(cyl_bessel_k_f64(order, x), shift);
    k.is_finite().then_some(i + k)
}

/// Unlike in xsf, use a strict underflow bound for `I_v(x)` from DLMF 10.25.2 and
/// `Γ(v + 1) > (v / e)^v`.
fn real_i_underflows(v: f64, x: f64) -> bool {
    v > 0.0 && v * (0.5 * E * x / v).ln() + x < MINLOG
}

fn cyl_bessel_ie_f64(v: f64, x: f64) -> f64 {
    if v != v.floor() && x <= 0.0 {
        // Unlike in xsf, take the limit I_v(±0), 0 or ±inf (NaN for x < 0).
        return crate::xsf::cephes::iv(v, x);
    }

    if x < 0.0 {
        return neg_if_odd(v, cyl_bessel_ie_f64(v, -x));
    }
    // Unlike in xsf, use the more accurate real expansions.
    if let Some(ie) = real_i_positive(v, x, -x) {
        return ie;
    }

    let ie = cyl_bessel_ie_c64(v, c64(x, 0.0)).re;
    // the e^-x K_{-v}(x) term of the lower orders is lost if exp(-2x) underflows
    if ie.is_infinite() && (-2.0 * x).exp() >= f64::MIN_POSITIVE {
        return cyl_bessel_ie_overflow(v, x, ie);
    }
    // Unlike in xsf (scipy/xsf#403), use cephes for e^-|x| I_v(x) if AMOS underflowed and e^-|x| is
    // normal.
    if amos_underflow(ie, v, x) {
        let scale = (-x.abs()).exp();
        if scale >= f64::MIN_POSITIVE {
            return crate::xsf::cephes::iv(v, x) * scale;
        }
    }
    ie
}

// DLMF 10.25.2. Sum the terms after 1 separately for ln(I_0(x)) near x = 0.
fn bessel_i_ln_series(v: f64, x: f64) -> f64 {
    let h = Dd::new(0.5 * x);
    let y = h * h;
    let mut term = Dd::ONE;
    let mut tail = Dd::ZERO;
    for k in 1.. {
        let k = f64::from(k);
        let vk = Dd::new(v) + k;
        term = term * y / (vk * k);
        tail = tail + term;
        if vk.hi > 0.0 && term.hi.abs() <= (f64::EPSILON * f64::EPSILON) * tail.hi.abs() {
            break;
        }
    }

    let (lg, gamma_sign) = if v.abs() <= 0.5 {
        (Dd::new(lgam1p(v)), 1.0)
    } else {
        let mut a = Dd::ONE + v;
        let mut product = Dd::ONE;
        while a.hi < LGAM_STIRLING_MIN {
            product = product * a;
            a = a + 1.0;
        }
        let lg = ln_gamma_stirling(a) - ln_dd(product.abs());
        (lg, product.hi.signum())
    };
    let sum = Dd::ONE + tail;
    let signed = sum.hi * gamma_sign;
    if signed <= 0.0 {
        return signed.ln();
    }
    let log_sum = if tail.hi.abs() <= 0.5 {
        tail.log1p()
    } else {
        ln_dd(sum.abs())
    };
    ((ln_dd(x) - Dd::LN_2) * v - lg + log_sum).hi
}

struct DebyeTerms {
    normalized_eta: Dd,
    log_prefactor: Dd,
    t: Dd,
    i_tail: f64,
    k_tail: f64,
}

// DLMF 10.41.3-4. Normalize hypot and eta before rescaling by max(v, x).
fn bessel_debye_terms(v: f64, x: f64, scale: f64) -> DebyeTerms {
    let a = Dd::new(v) / scale;
    let b = Dd::new(x) / scale;
    let w = (a * a + b * b).sqrt();
    let log_scale = ln_dd(scale);
    let log_ratio = if b.hi < f64::MIN_POSITIVE * 4.0 {
        ln_dd(x) - log_scale - ln_dd(a + w)
    } else {
        ln_dd(b / (a + w))
    };
    let normalized_eta = w + a * log_ratio;
    let log_prefactor = Dd::LN_SQRT_TAU + (log_scale + ln_dd(w)) * 0.5;
    let t = a / w;
    let (i_tail, k_tail) = ikv_asymptotic_uniform_sums_from(v, t.hi, 0.0);
    DebyeTerms {
        normalized_eta,
        log_prefactor,
        t,
        i_tail,
        k_tail,
    }
}

fn bessel_i_ln_reflect(v: f64, eta: Dd, terms: &DebyeTerms) -> (Dd, f64) {
    let a = Dd::FRAC_PI_2 * (2.0 * integer_distance(v));
    let a2 = -a * a;
    // The omitted sinc term is bounded by (π/2)^34 / 35! < 2^-110.
    let sinc = (1..=16).rev().fold(Dd::ONE, |s, k| {
        let j = 2 * k;
        s * a2 / f64::from(j * (j + 1)) + 1.0
    });
    let (i, k) = ikv_asymptotic_uniform_dd(v, terms.t);
    // The common prefactor cancels in ln(|reflection term| / I_v).
    (eta - terms.log_prefactor + ln_dd(i), (ln_dd(2.0 * (a * sinc) * k / i) - 2.0 * eta).hi)
}

/// `ln I_v(x)` for positive order and large positive x (DLMF 10.41.3). Unlike in xsf, retain both
/// words to resolve overflow of the spherical functions.
pub(super) fn bessel_i_ln_debye_dd(v: f64, x: f64) -> Dd {
    let scale = v.max(x);
    let terms = bessel_debye_terms(v, x, scale);
    let (i, _) = ikv_asymptotic_uniform_dd(v, terms.t);
    terms.normalized_eta * scale - terms.log_prefactor + ln_dd(i)
}

fn bessel_i_ln_debye(order: f64, x: f64) -> f64 {
    let v = order.abs();
    let scale = v.max(x);
    let terms = bessel_debye_terms(v, x, scale);
    let i_pref = terms.log_prefactor - terms.i_tail.ln_1p();
    if (terms.normalized_eta.hi * scale).abs() > 0.25 * f64::MAX {
        // Carry both words to the overflow boundary. Here I dominates for fractional orders.
        return bessel_debye_log_large(terms.normalized_eta, scale, i_pref);
    }
    let eta = bessel_debye_exponent(v, x, scale, terms.normalized_eta);
    let i = eta - i_pref;
    if order > 0.0 {
        return i.hi;
    }

    // DLMF 10.27.2.
    let sin = cephes_sinpi(v);
    let k = -eta - terms.log_prefactor + Dd::LN_2 + ln_dd(sin.abs()) + terms.k_tail.ln_1p();
    let delta = (k - i).hi;
    if sin > 0.0 {
        let hi = if delta > 0.0 { k } else { i };
        (hi + (-delta.abs()).exp().ln_1p()).hi
    } else if delta.abs() < 1e-8 && v <= 100.0 {
        // Near zeros up to the measured crossover at v = 100, Debye truncation dominates the
        // series roundoff. For x >= v, the reflection term is far below I_v.
        bessel_i_ln_series(order, x)
    } else {
        // At a ratio of 1/2 or less, subtraction does not amplify log-ratio errors.
        let (i, delta) = if delta.abs() < LN_2 {
            bessel_i_ln_reflect(v, eta, &terms)
        } else {
            (i, delta)
        };
        let log_diff = log1mexp(delta);
        if delta < 0.0 {
            (i + log_diff).hi
        } else {
            log_diff
        }
    }
}

fn bessel_debye_log_large(eta: Dd, scale: f64, pref: Dd) -> f64 {
    let half_scale = 0.5 * scale;
    let half_exp = eta.hi * half_scale;
    if half_exp.abs() > 0.75 * f64::MAX {
        f64::INFINITY.copysign(half_exp)
    } else {
        2.0 * (eta * half_scale - pref * 0.5).hi
    }
}

fn bessel_debye_exponent(v: f64, x: f64, scale: f64, eta: Dd) -> Dd {
    bessel_debye_exponent_near_zero(v, x, eta.hi).unwrap_or_else(|| eta * scale)
}

/// Taylor expansion of v η(x/v) at η(z0) = 0, with dx = x - v*z0, slope √(1 + z0^2)/z0 and
/// half-curvature -1/(2*z0^2*√(1 + z0^2)).
pub(crate) fn bessel_debye_exponent_near_zero(v: f64, x: f64, normalized_eta: f64) -> Option<Dd> {
    const Z0: [f64; 3] =
        [0.662_743_419_349_181_6, 8.155_323_790_501_267e-18, -8.296_314_376_226_82e-35];
    const SLOPE: Dd = dd(1.810_170_580_698_977_2, 9.153_657_887_938_339e-17);
    const HALF_CURVATURE: f64 = -0.948_886_416_256_837;
    if normalized_eta.abs() < 1e-12 {
        let dx = Z0.into_iter().fold(Dd::new(x), |dx, z| dx - Dd::new(v) * z);
        Some(dx * (SLOPE + HALF_CURVATURE * (dx / v)))
    } else {
        None
    }
}

fn bessel_k_ln_debye(v: f64, x: f64) -> f64 {
    let scale = v.max(x);
    let terms = bessel_debye_terms(v, x, scale);
    let k_pref = Dd::LN_PI - terms.log_prefactor + terms.k_tail.ln_1p();
    if (terms.normalized_eta.hi * scale).abs() > 0.25 * f64::MAX {
        return bessel_debye_log_large(-terms.normalized_eta, scale, -k_pref);
    }
    (k_pref - bessel_debye_exponent(v, x, scale, terms.normalized_eta)).hi
}

/// `K_v(z) / (sqrt(pi / (2 w)) ((w + v) / z)^v e^-w)` with `w = hypot(v, z)` (DLMF 10.41.4)
///
/// The omitted terms are below `EPSILON` for `w >= 50`.
pub(crate) fn bessel_k_debye_factor(v: f64, w: f64) -> f64 {
    // The factor is even in v, and v = 0 would divide by zero.
    let v = v.abs().max(1e-10);
    1.0 + ikv_asymptotic_uniform_sums_from(v, v / w, 0.0).1
}

// 2*cosh(7/32) and 2*cosh(3/32).
const TWO_COSH_7_32: Dd = dd(2.048_042_681_455_156, -1.110_239_912_618_147_2e-16);
const TWO_COSH_3_32: Dd = dd(2.008_795_501_687_86, 1.684_782_687_146_775_1e-16);

// DLMF 10.32.9. The peak narrows as the order grows.
fn bessel_k_ln_integral(v: f64, x: f64) -> f64 {
    // Step h and 2*cosh(h).
    let (h, two_cosh_h) = if v < 2.0 {
        (7.0 / 32.0, TWO_COSH_7_32)
    } else {
        (3.0 / 32.0, TWO_COSH_3_32)
    };
    let mut prev = Dd::ONE;
    let mut cosh = two_cosh_h * 0.5;
    let mut sum = Dd::new((-x).exp());
    let exp = |s: Dd| {
        let e = s.hi.exp();
        Dd::new(e) + e * s.lo
    };
    for j in 1.. {
        let t = Dd::new(v) * (h * f64::from(j));
        let w = cosh * -x;
        let p = w + t;
        if p.hi < -40.0 - x {
            break;
        }
        sum = sum + exp(p) + exp(w - t);
        (prev, cosh) = (cosh, two_cosh_h * cosh - prev);
    }
    ln_dd(sum * (0.5 * h)).hi
}

fn cyl_bessel_ke_c64(v: f64, z: C64) -> C64 {
    cyl_bessel_k_kode::<true>(v, z, 2)
}

/// `K_v(x)`, or `exp(x) K_v(x)` if `SCALED`, for `x > 0`. Not inlined, to keep its stack frame
/// off the underflow path of `cyl_bessel_k_f64`.
#[inline(never)]
fn real_k_positive<const SCALED: bool>(v: f64, x: f64) -> f64 {
    let order = v.abs();
    let (f, kode, shift): (fn(f64, C64) -> C64, _, _) = if SCALED {
        (cyl_bessel_ke_c64, 2, x)
    } else {
        (cyl_bessel_k_c64, 1, 0.0)
    };
    // Unlike in xsf, try the real expansions before falling back to AMOS.
    real_debye::<false>(order, x, shift)
        .or_else(|| real_k_upward(order, x, kode))
        .unwrap_or_else(|| cyl_bessel_overflow(f, 1.0, order, x, f(v, c64(x, 0.0)).re))
}

/// `K_v(x)` for `v < 50` and `x < 50` with AMOS's scaling `kode`, or `None` where AMOS is as
/// accurate
///
/// Unlike in xsf, recur up from two orders below 2 here (DLMF 10.29.1), as AMOS multiplies by the
/// same rounded 2/x at every step.
fn real_k_upward(v: f64, x: f64, kode: i32) -> Option<f64> {
    if !(v < REAL_DEBYE_MIN && x < REAL_DEBYE_MIN) {
        return None;
    }
    // As in AMOS, which has a closed form at v0 = -1/2, also reached from v = 0.5.next_down()
    let v0 = v - (v + 0.5).floor();
    let (v0, start) = if x >= 1.0 && v0 != -0.5 {
        let scale = if kode == 1 { (-x).exp() } else { 1.0 };
        (v0, bessel_ke_integral(v0, x).map(|k| k * scale))
    } else if v < 2.0 {
        return None;
    } else {
        let (mut k, mut ierr) = ([C64::ZERO; 2], 0);
        amos::besk(c64(x, 0.0), v.fract(), kode, 2, &mut k, &mut ierr);
        if ierr != 0 {
            return None;
        }
        (v.fract(), k.map(|k| k.re))
    };
    let step = |f, j| bessel_step(f, v0 + f64::from(j), x, 1.0);
    let [k, _] = (1..=(v - v0) as u32).fold(start, step);
    k.is_finite().then_some(k)
}

/// `e^x K_v(x)` and `e^x K_(v+1)(x)` for `|v| <= 1/2` and `1 <= x < 50`
///
/// The trapezoidal rule for DLMF 10.32.9. Its error is proportional to exp(x - pi^2/h), which is
/// exp(-40) for the step h here.
// Unlike in xsf, integrate, as the Temme series cancels near x = 2 and Miller's algorithm is
// slower.
fn bessel_ke_integral(v: f64, x: f64) -> [f64; 2] {
    // Round q = e^(h/2), so that q^2 is exact.
    let q = f64::from((0.5 * PI * PI / (40.0 + x)).exp() as f32);
    let h = 2.0 * (q - 1.0).ln_1p();
    let p = (v * h).exp();
    // e^(vt), e^(-vt), e^((v+1)t), and e^(-(v+1)t) at t = h
    let ratios = [p, 1.0 / p, p * (q * q), 1.0 / (p * (q * q))];
    let mut powers = ratios;
    // 2 sinh(t/2) and e^(-t/2)
    let step_sinh = (q - 1.0) * (q + 1.0) / q;
    let (mut sinh_t, mut decay) = (step_sinh, 1.0 / q);
    let mut sums = [1.0; 2];
    loop {
        // cosh(t) - 1 = 2 sinh(t/2)^2
        let weight = (-0.5 * x * sinh_t * sinh_t).exp();
        let terms = [weight * (powers[0] + powers[1]), weight * (powers[2] + powers[3])];
        sums = [sums[0] + terms[0], sums[1] + terms[1]];
        if terms[1] < f64::EPSILON * sums[1] {
            return sums.map(|sum| 0.5 * h * sum);
        }
        sinh_t = sinh_t * q + step_sinh * decay;
        decay /= q;
        for (power, ratio) in powers.iter_mut().zip(ratios) {
            *power *= ratio;
        }
    }
}

/// The least `sqrt(v^2 + x^2)` for `real_debye`, where the omitted terms are below `EPSILON`
const REAL_DEBYE_MIN: f64 = 50.0;

/// `e^shift K_v(x)`, or `e^shift I_v(x)` if `I`, for `v >= 0`, or `None` where it isn't accurate or
/// AMOS is as accurate
///
/// At q = (r + v) / x, rounding q affects v log(q) - x (q + 1/q)/2 only to second order. Use the
/// same q in both terms (DLMF 10.32.9, 10.41.3, 10.41.4, 10.41.7).
// Unlike in xsf, split the Debye exponential.
fn real_debye<const I: bool>(v: f64, x: f64, shift: f64) -> Option<f64> {
    // With q = m * 2^j and |log2(m)| <= 1/2, m^v stays normal for v/2 <= 1022.
    let max_order = 2.0 * f64::from(1 - f64::MIN_EXP);
    // At tiny x, q can overflow.
    let in_domain = v <= max_order && x >= f64::EPSILON && v * v + x * x >= REAL_DEBYE_MIN.powi(2);
    if !in_domain || amos::binu_uses_large_argument(x, v, amos::MACH.3) {
        return None;
    }
    let r2 = Dd::new(v) * v + Dd::new(x) * x;
    let r = r2.hi.sqrt();
    let q = (r + v) / x;
    let ratio = Dd::new(x).quick_div(Dd::new(q));
    let h = (Dd::new(x) * q + ratio).mul_pwr2(0.5);
    let (m, j) = frexp_f64(q);
    let (m, j) = if m < FRAC_1_SQRT_2 {
        (m * 2.0, j - 1)
    } else {
        (m, j)
    };
    let (sign, divisor) = if I { (-1.0, PI) } else { (1.0, 1.0) };
    let exponent = (Dd::LN_2 * f64::from(j) * v - h) * sign + shift;
    let k = (exponent.hi / LN_2).round();
    let (p, e) = frexp_f64(m.powf(sign * v));
    let factor = Dd::new(p) * (exponent - Dd::LN_2 * k).hi.exp();
    let (i_tail, k_tail) = ikv_asymptotic_uniform_sums_from(v, v / r, 0.0);
    let tail = if I { i_tail } else { k_tail };
    // One Newton correction for the prefactor w, with w^4 r^2 = (pi/2)^2.
    let w = (FRAC_PI_2 / r).sqrt();
    let w2 = Dd::new(w) * w;
    let corr = (Dd::FRAC_PI_2 * Dd::FRAC_PI_2 - w2 * w2 * r2).hi / (PI * PI);
    let value = factor * (w / divisor) * (Dd::ONE + (tail + corr));
    Some(value.ldexp_rounded(k as i32 + e))
}

pub(crate) fn cyl_bessel_ke_f64(v: f64, x: f64) -> f64 {
    if x < 0.0 {
        f64::NAN
    } else if x == 0.0 {
        f64::INFINITY
    } else {
        bessel_integer_order(Kind::K, 2, v, x, [bessel_k0e, bessel_k1e])
            .unwrap_or_else(|| real_k_positive::<true>(v, x))
    }
}

/// The most orders below `v` at which an overflow recurrence starts.
const MAX_OVERFLOW_RETRY: u8 = 16;
const OVERFLOW_SEEDS: [u8; 5] = [1, 2, 4, 8, MAX_OVERFLOW_RETRY];

// AMOS overflows above about 1e304; recur from lower orders (DLMF 10.29.1).
// Unlike in xsf, retry on an infinite wrapper result, try starting more than one order lower,
// and share the recurrence with I, J, and Y (DLMF 10.6.1, 10.29.1).
pub(crate) fn cyl_bessel_overflow(f: fn(f64, C64) -> C64, c: f64, v: f64, x: f64, res: f64) -> f64 {
    if !res.is_infinite() {
        return res;
    }
    bessel_from_lower_orders(f, c, v, x, OVERFLOW_SEEDS).unwrap_or(res)
}

/// The finite result of the `cyl_bessel_overflow` recurrence from the first finite seed.
fn bessel_from_lower_orders(
    f: impl Fn(f64, C64) -> C64,
    c: f64,
    v: f64,
    x: f64,
    seeds: impl IntoIterator<Item = u8>,
) -> Option<f64> {
    let (d, z) = (v.signum(), c64(x, 0.0));
    for m in seeds {
        if f64::from(m) >= v.abs() {
            break;
        }
        let mut f1 = f(v - f64::from(m) * d, z).re;
        if !f1.is_finite() {
            continue;
        }
        let mut f0 = f(v - (f64::from(m) + 1.0) * d, z).re;
        for k in (1..=m).rev() {
            (f0, f1) = (f1, 2.0 * (v - f64::from(k) * d) / x * f1 + c * f0);
        }
        return f1.is_finite().then_some(f1);
    }
    None
}

/// `cyl_bessel_overflow` for the reflected `e^-x I_v`. Unlike in xsf, skip the retries if even the
/// lowest seed overflows in AMOS K: for `x <= 1` and order `a > 2`, `w = sqrt(1 + (x / a)^2)`
/// is below `ln(2 a)`, so the K exponent `a (ln((1 + w) a / x) - w) + x` exceeds `-a ln(x)`.
#[cold]
fn cyl_bessel_ie_overflow(v: f64, x: f64, ie: f64) -> f64 {
    let order = -v;
    let seed = order - f64::from(MAX_OVERFLOW_RETRY);
    if seed > 2.0
        && order <= AMOS_MAX_ORDER
        // Keep x/order normal and 2*order/x finite in AMOS.
        && x >= f64::MIN_POSITIVE * order
        && x <= 1.0
        && -seed * x.ln() > MAXLOG
    {
        return ie;
    }
    cyl_bessel_overflow(cyl_bessel_ie_c64, 1.0, v, x, ie)
}

/// `cyl_bessel_overflow` for J and Y. Unlike in xsf, skip the retries if every upper seed would
/// hit the AMOS overflow cutoff. At fixed x, the bound increases with order when it can pass the
/// cutoff. A negative half-integer can reflect Y to a finite J, so it keeps the retries.
#[inline]
fn cyl_bessel_jy_overflow(f: fn(f64, C64) -> C64, v: f64, x: f64, res: f64) -> f64 {
    if !res.is_infinite() {
        return res;
    }
    if v.abs() <= AMOS_MAX_ORDER
        && jy_beyond_amos_range(v.abs() - f64::from(MAX_OVERFLOW_RETRY), x)
        && (v >= 0.0 || v.fract() != -0.5)
    {
        return res;
    }
    cyl_bessel_overflow(f, -1.0, v, x, res)
}

/// Whether a real AMOS J or I result underflowed to 0, which AMOS does early: from about 1e-290
/// for integer v, else 1e-304.
///
/// For negative non-integer v, a 0 is a cancellation in the reflection formula instead.
fn amos_underflow(res: f64, v: f64, x: f64) -> bool {
    res == 0.0 && x != 0.0 && (v >= 0.0 || v == v.floor())
}

/// The smallest component to recover when a rotation of `I_v` has an error relative to the
/// magnitude of the complex result.
const I_ROTATED_PART_MIN: f64 = 1.0 / 16.0;

/// `I_v(z)` for `v >= 0` where AMOS overflowed, off the real axis or for a non-integer `v`.
///
/// xsf multiplies both parts of `e^-|Re z| I_v(z)` by inf, which also loses a part below
/// `f64::MAX`. So this unscales each normal part instead, unless the rotation for `Re z < 0`
/// cancelled it.
fn cyl_bessel_i_overflow(v: f64, z: C64) -> C64 {
    let ie = cyl_bessel_ie_c64(v, z);
    let cy = ie.mul_exp(z.re.abs());
    let min = if z.re < 0.0 {
        I_ROTATED_PART_MIN * ie.norm()
    } else {
        0.0
    };
    // as in xsf for a part that lost its digits to underflow or cancellation
    let part = |p: f64, y: f64| {
        if p.is_normal() && p.abs() >= min {
            y
        } else {
            p * f64::INFINITY
        }
    };
    c64(part(ie.re, cy.re), part(ie.im, cy.im))
}

pub(crate) fn cyl_bessel_i_c64(v: f64, z: C64) -> C64 {
    cyl_bessel_i_amos(v, z, false)
}

/// With `by_part`, unlike in xsf, a part below `f64::MAX` stays finite where the other overflows.
/// Only for the value of `bessel_i`, as a sum of such values (e.g. a derivative) can be inf where
/// xsf is NaN.
fn cyl_bessel_i_amos(mut v: f64, z: C64, by_part: bool) -> C64 {
    let kode = 1;
    let mut sign = 1.0;

    if v.is_nan() || z.is_nan() {
        return C64::NAN;
    }
    if v < 0.0 {
        v = -v;
        sign = -1.0;
    }
    let (mut cy, ierr) = amos1(amos::besi, z, v, kode);
    if ierr == 2 {
        /* overflow */
        if z.is_real() && (z.re >= 0.0 || v == v.floor()) {
            if z.re < 0.0 && v / 2.0 != (v / 2.0).floor() {
                cy.re = f64::NEG_INFINITY;
            } else {
                cy.re = f64::INFINITY;
            }
            cy.im = 0.0;
        } else if by_part {
            cy = cyl_bessel_i_overflow(v, z);
        } else {
            cy = cyl_bessel_ie_c64(v * sign, z);
            cy.re *= f64::INFINITY;
            cy.im *= f64::INFINITY;
        }
    }

    if sign == -1.0 && !reflect_i(&mut cy, v) {
        let (cy_k, ierr_k) = amos1(amos::besk, z, v, kode);
        // Unlike in xsf, let each part overflow on its own.
        let recover = || recover_bessel_ik(I_FROM_H, -v, &[(1.0, 0.0)], z, C64::ZERO);
        if by_part
            && ierr_k == 2
            && let Some(value) =
                bessel_small_argument_overflow(v, z, FRAC_2_PI * cephes_sinpi(v)).or_else(recover)
        {
            return value;
        }
        cy = rotate_i(cy, cy_k, v);
    }

    cy
}

pub(crate) fn cyl_bessel_k_c64(v: f64, z: C64) -> C64 {
    // Spherical K has its own recovery after multiplying by sqrt(pi / (2z)).
    cyl_bessel_k_kode::<false>(v, z, 1)
}

/// Unlike in xsf, `K_v` and `e^z K_v` share this implementation (xsf duplicates it), with
/// `kode = 2` for exponential scaling.
fn cyl_bessel_k_kode<const RECOVER: bool>(mut v: f64, z: C64, kode: i32) -> C64 {
    if v.is_nan() || z.is_nan() {
        return C64::NAN;
    }

    if v < 0.0 {
        /* K_v == K_{-v} even for non-integer v */
        v = -v;
    }

    if cyl_bessel_k_overflows(v, z, kode == 2) {
        return C64::INFINITY;
    }

    let (mut cy, ierr) = amos1(amos::besk, z, v, kode);
    if overflowed_real(ierr, z) {
        /* overflow */
        cy = C64::INFINITY;
    } else if RECOVER && ierr == 2 {
        // Unlike in xsf, let each part overflow on its own.
        let s = if kode == 1 { C64::ZERO } else { z };
        let small = (kode == 1).then(|| bessel_small_argument_overflow(v, z, 1.0));
        let recover = || recover_bessel_ik(K_FROM_H, v, &[(1.0, 0.0)], z, s);
        return small.flatten().or_else(recover).unwrap_or(cy);
    }
    // AMOS flushes K to zero near Re(z) = 700, also where K is normal. Scale K exp(z) by exp(-z) in
    // two steps. Unlike in xsf, check for a zero AMOS result and a finite scaled value in place of
    // the flags. Rotate first, use componentwise mul_exp with its log fallback, and use the uniform
    // expansion for real z if the scaled result overflows.
    if kode == 1 && cy == C64::ZERO {
        let w = cyl_bessel_k_kode::<false>(v, z, 2) * C64::cis(z.im).conj();
        if w.is_finite() {
            cy = c64(mul_exp(w.re, -z.re), mul_exp(w.im, -z.re));
        } else if z.is_real() {
            crate::xsf::cephes::ikv_asymptotic_uniform(v, z.re, None, Some(&mut cy.re));
        }
    }

    cy
}

/// `z e^(iπ t)` for the sum `t` of `turns`
fn rotate_all<const N: usize>(z: C64, turns: [f64; N]) -> C64 {
    // A rotation by 0 would lose a negative zero.
    turns.into_iter().filter(|t| *t != 0.0).fold(z, rotate)
}

/// A coefficient `c e^(iy)` as `(c, y)`
type Coefficient = (C64, Dd);

/// `z e^(iπ t)` with only the quarter turns in `c`, so that the errors of its parts don't mix
fn split_turns(z: C64, t: Dd) -> Coefficient {
    let quarters = 0.5 * (2.0 * t.hi).round();
    (rotate(z, quarters), Dd::FRAC_PI_2 * 2.0 * (t - quarters))
}

/// `f_v = e^(iπ (p v + q)) (a H1_v + b H2_v)`, with the phase apart, as it often cancels
///
/// `q` is only nonzero for spherical Bessel functions.
#[derive(Clone, Copy)]
pub(crate) struct HankelSum {
    a: C64,
    b: C64,
    p: f64,
    q: Dd,
}

const fn hankel_sum(a: C64, b: C64, p: f64) -> HankelSum {
    let q = Dd::ZERO;
    HankelSum { a, b, p, q }
}

/// J and Y (DLMF 10.4.4)
pub(crate) const J_FROM_H: HankelSum = hankel_sum(c64(0.5, 0.0), c64(0.5, 0.0), 0.0);
pub(crate) const Y_FROM_H: HankelSum = hankel_sum(c64(0.0, -0.5), c64(0.0, 0.5), 0.0);
/// `I_v(-iz)` and `K_v(-iz)` for `Re z >= 0` (DLMF 10.27.6, 10.27.8)
pub(crate) const I_FROM_H: HankelSum = hankel_sum(c64(0.5, 0.0), c64(0.5, 0.0), -0.5);
pub(crate) const K_FROM_H: HankelSum = hankel_sum(c64(0.0, FRAC_PI_2), C64::ZERO, 0.5);

/// H1 or H2
pub(crate) const fn hankel(m: i32) -> HankelSum {
    if m == 1 {
        hankel_sum(C64::ONE, C64::ZERO, 0.0)
    } else {
        hankel_sum(C64::ZERO, C64::ONE, 0.0)
    }
}

impl HankelSum {
    /// `m e^(iπ q) f`
    pub(crate) fn times(self, m: f64, q: Dd) -> Self {
        let (a, b, q) = (m * self.a, m * self.b, self.q + q);
        Self { a, b, q, ..self }
    }

    /// `z -> conj(f(conj(z)))` (DLMF 10.11.9)
    fn conj(self) -> Self {
        let (a, b) = (self.b.conj(), self.a.conj());
        let (p, q) = (-self.p, -self.q);
        Self { a, b, p, q }
    }

    /// The coefficients of `f_(v + n)(z)` for `Im z >= 0` in J and Y of order `|v + n|` at `±z` if
    /// `jy`, where `±Re z >= 0`, and otherwise in I and K at `-iz`
    ///
    /// Each phase keeps the bits of `v` that `v + n` rounds away.
    fn coefficients(self, v: f64, n: f64, z: C64, jy: bool) -> [Coefficient; 2] {
        let Self { a, b, p, q } = self;
        if jy && v + n < 0.0 && p == 0.0 {
            // DLMF 10.4.6
            let (a, b) = (rotate_all(a, [-v, -n]), rotate_all(b, [v, n]));
            return Self { a, b, p, q }.coefficients(-v, -n, z, jy);
        }
        let turn = |w: C64, s: f64| {
            let t = q + (p + s) * v;
            rotate_all(w, [t.hi, t.lo, (p + s) * n])
        };
        // cos(π (v + n)) and sin(π (v + n)) if v + n < 0
        let r = if v + n < 0.0 {
            rotate_all(C64::ONE, [v, n])
        } else {
            C64::ONE
        };
        if !jy {
            // DLMF 10.27.6, 10.27.8, and H2 = 2J - H1
            let split = |w: C64, s: f64| split_turns(w, (Dd::new(v) + n) * (p + s) + q);
            // DLMF 10.4.6 and 10.27.2 for v + n < 0, with a and b apart if one of them is zero
            let (k, t) = if v + n >= 0.0 || b == C64::ZERO {
                (a - b, -0.5)
            } else if a == C64::ZERO {
                (-b, 1.5)
            } else {
                (r.re * (a - b) - r.im * C64::I * (a + b), 0.5)
            };
            return [split(2.0 * b, 0.5), split(-FRAC_2_PI * C64::I * k, t)];
        }
        let (j, y) = if z.re > 0.0 {
            (turn(a + b, 0.0), C64::I * turn(a - b, 0.0))
        } else {
            // DLMF 10.11.1, 10.11.2
            let h = turn(a - b, -1.0);
            (2.0 * turn(b, 1.0) - h, C64::I * h)
        };
        // DLMF 10.2.3
        [r.re * j - r.im * y, r.re * y + r.im * j].map(|c| (c, Dd::ZERO))
    }

    /// `c f_(v + n)(z)` for `Im z >= 0`, to multiply by `e^s`
    ///
    /// Without `only_jy`, the terms are in J and Y close to their axis, and in I and K elsewhere.
    fn terms(
        self,
        v: f64,
        (c, n): (f64, f64),
        z: C64,
        s: C64,
        only_jy: bool,
    ) -> Option<BesselTerms> {
        let order = (v + n).abs();
        let jy = only_jy || off_axis(order, z.re, z.im) < f64::EPSILON.sqrt();
        let ab = self.coefficients(v, n, z, jy).map(|(a, y)| (c * a, y));
        if !jy {
            // The phases need the bits of the order that `order` rounds away.
            bessel_from_ik((Dd::new(v) + n).abs(), c64(z.im, -z.re), ab, s)
        } else if z.re > 0.0 {
            bessel_from_jy(order, z.re, z.im, ab)
        } else {
            bessel_from_jy(order, -z.re, -z.im, ab)
        }
    }
}

/// `sum c f_(v + n)(z) e^s` over the `shifts` `(c, n)`, where AMOS overflows
#[cold]
pub(crate) fn recover_bessel(
    f: HankelSum,
    v: f64,
    shifts: &[(f64, f64)],
    z: C64,
    s: C64,
) -> Option<C64> {
    // false for a NaN, unlike with `f64::max`
    let in_range = v.abs() <= AMOS_MAX_ORDER && z.norm() <= AMOS_MAX_ORDER;
    if !in_range || z == C64::ZERO {
        None
    } else if z.im < 0.0 {
        recover_bessel(f.conj(), v, shifts, z.conj(), s.conj()).map(C64::conj)
    } else {
        let sum = |only_jy: bool| {
            let terms = shifts.iter().map(|&shift| f.terms(v, shift, z, s, only_jy));
            sum_scaled_bessel(&terms.collect::<Option<Vec<_>>>()?.concat(), s)
        };
        sum(false).or_else(|| sum(true))
    }
}

/// [`recover_bessel`] for `I_FROM_H` and `K_FROM_H`
pub(crate) fn recover_bessel_ik(
    f: HankelSum,
    v: f64,
    shifts: &[(f64, f64)],
    z: C64,
    s: C64,
) -> Option<C64> {
    let mirror = |w: C64| if z.im < 0.0 { w } else { w.conj() };
    let out = recover_bessel(f, v, shifts, c64(z.im.abs(), z.re), mirror(s)).map(mirror)?;
    // The mirrored zero is -0 on the positive real axis.
    let real = z.is_real() && z.re > 0.0;
    Some(if real { out.re.into() } else { out })
}

/// Unlike in xsf, let each part of J, Y, or H times `e^s` overflow on its own where AMOS gives NaN
/// (`out`).
fn recover_overflow(out: C64, v: f64, z: C64, f: HankelSum, s: C64) -> C64 {
    if out.is_nan() {
        recover_bessel(f, v, &[(1.0, 0.0)], z, s).unwrap_or(out)
    } else {
        out
    }
}

/// Two terms with their coefficients, which add up to a Bessel function
type BesselTerms = [(Coefficient, ScaledTerm); 2];

/// The largest relative error of a part of a recovered value, or relative to the norm if finite
const MAX_PART_ERROR: f64 = 1e-9;

/// `f e^(x + iy) 2^n` for the exponent `(x, y)`, with error bounds `df` of the parts of `f`
#[derive(Clone, Copy)]
struct ScaledTerm {
    f: C64,
    df: C64,
    exponent: (Dd, Dd),
    n: i32,
}

impl ScaledTerm {
    /// A real function at a distance to its axis of `mix` as in [`off_axis`], with the relative
    /// error `error`
    ///
    /// The parts of `f` and their errors mix by no more than `mix`, and underflow off the axis.
    fn new(f: C64, mix: f64, error: f64, exponent: (Dd, Dd), n: i32) -> Self {
        let (x, y, mix) = (f.re.abs(), f.im.abs(), mix.min(1.0));
        let unit = if mix > 0.0 { f64::from_bits(1) } else { 0.0 };
        // The rounding error of the phase
        let turn = EPSILON_SQ * AMOS_ERROR_UNITS * exponent.1.hi.abs();
        let df = error * c64(x + mix * y, y + mix * x) + turn * c64(y, x) + c64(unit, unit);
        Self { f, df, exponent, n }
    }

    /// The term at `x + it` from the one at `x + i 2^k t` of [`lift_subnormal`]
    fn lower(self, k: i32) -> Self {
        if k == 0 {
            self
        } else {
            let (x, y) = self.exponent;
            let down = |f: C64| c64(ldexp_f64(f.re, k), f.im);
            let (f, df) = (down(self.f * C64::cis(y.hi)), down(self.df));
            Self {
                f,
                df,
                exponent: (x, Dd::ZERO),
                n: self.n - k,
            }
        }
    }
}

/// `(x + i 2^k t, k)` for `w = x + it`: `k = 64` if products with `t` would be subnormal, and lose
/// bits, while Bessel functions of order `v` are still linear in `2^k t`, and `k = 0` otherwise
fn lift_subnormal(v: f64, w: C64) -> (C64, i32) {
    let lifted = c64(w.re, ldexp_f64(w.im, 64));
    let subnormal = (w.im * w.re.abs().min(1.0)).abs() < f64::MIN_POSITIVE;
    if subnormal && off_axis(v, lifted.re, lifted.im) < f64::EPSILON.sqrt() {
        (lifted, 64)
    } else {
        (w, 0)
    }
}

/// A bound of `|t f'(x) / f(x)|` for the Bessel functions of order `v`, where they are monotonic
fn off_axis(v: f64, x: f64, t: f64) -> f64 {
    t.abs() + v * (t / x).abs()
}

/// [`off_axis`] for the factors of the Debye expansions (DLMF 10.41.3, 10.41.4) without their
/// exponential functions: about the phase of `(v^2 + w^2)^(-1/4)`
fn debye_mix(v: f64, w: C64) -> f64 {
    (w.re * w.im / (v * v + w * w).norm()).abs()
}

/// `a I_v(w) + b K_v(w)` for `v >= 0` and `Re w > 0`, to multiply by `e^s`
fn bessel_from_ik(order: Dd, w: C64, [a, b]: [Coefficient; 2], s: C64) -> Option<BesselTerms> {
    let v = order.hi;
    let (w, shift) = lift_subnormal(v, w);
    // Allow for the lifted imaginary part where K is checked for overflow.
    let k = scaled_bessel_k(order, w, b.0, s + c64(-f64::from(shift) * LN_2, b.1.hi))?;
    let mix = off_axis(v, w.re, w.im);
    let (x, y) = k.exponent;
    let i = if a.0 == C64::ZERO {
        ScaledTerm::new(a.0, 0.0, 0.0, k.exponent, 0)
    } else if is_small(v, w) {
        small_bessel(-v, w, 1.0 / gamma(v + 1.0), (-x, -y))
    } else if v >= amos::MACH.4
        && !(LN_EPSILON..=0.0).contains(&x.hi)
        && let Some((i, _)) = amos::debye_parts(v, w, 1)
    {
        // I has the negated Debye exponent of K (DLMF 10.41.3), unless K adds to it, which matters
        // where K is smaller than I by less than eps^2.
        ScaledTerm::new(i, debye_mix(v, w), DEBYE_ERROR, (-x, -y), 0)
    } else {
        let z = Complex::from(w);
        // For large orders, I is normal here, but I e^-w can underflow.
        let (i, x) = if v >= amos::MACH.4 {
            (z.bessel_i(v), 0.0)
        } else {
            (z.bessel_ie(v), w.re)
        };
        let error = amos_error(v, w.norm());
        ScaledTerm::new(i.into(), mix, error, (Dd::new(x), Dd::ZERO), 0)
    };
    Some([(a, i.lower(shift)), (b, k.lower(shift))])
}

/// `a J_v(z) + b Y_v(z)` for `z = x + it` with a small `t`, `v >= 0` and `x > 0`
fn bessel_from_jy(v: f64, x: f64, t: f64, [a, b]: [Coefficient; 2]) -> Option<BesselTerms> {
    let mix = off_axis(v, x, t);
    // The next terms in t are smaller by mix^4.
    let truncation = mix.powi(4);
    // For large orders, `scaled_bessel_y` leaves out J, which is only negligible for x < v.
    let negligible_j = v < amos::MACH.4 || x < v - 1.0;
    if !(truncation <= MAX_PART_ERROR && negligible_j) {
        return None;
    }
    let (w, shift) = lift_subnormal(v, c64(x, t));
    let y = scaled_bessel_y(v, x, w.im, truncation)?.lower(shift);
    // J rounds to a multiple of 2^-1074, and surely to zero where 1 / |Y|, which bounds it for a
    // large Y (DLMF 10.19.3), is below half of that.
    let unit = f64::from_bits(1);
    let log_y = y.exponent.0.hi + y.f.re.abs().ln() + f64::from(y.n) * LN_2;
    let (j, rounding) = if log_y > LN_2 - MINLOG {
        (0.0, 0.0)
    } else {
        (x.bessel_j(v), unit)
    };
    // Beside a large Y, J_v(z) - J_v(x) is negligible.
    let df = c64((amos_error(v, x) + mix * mix) * j.abs() + rounding, mix * j.abs());
    let j = ScaledTerm {
        f: j.into(),
        df,
        exponent: (Dd::ZERO, Dd::ZERO),
        n: 0,
    };
    Some([(a, j), (b, y)])
}

/// The sum of terms with their coefficients, times `e^s`
///
/// J, Y, H, I and K are all a sum of I and K, or of J and Y (DLMF 10.4, 10.27, 10.34), which AMOS
/// gives up on as a whole where one of them overflows. Here the exponents stay apart, so that each
/// part of the sum overflows on its own. `None` if the error bound leaves the overflow of a part
/// open, or more than [`MAX_PART_ERROR`].
fn sum_scaled_bessel(terms: &[(Coefficient, ScaledTerm)], s: C64) -> Option<C64> {
    let parts = terms.iter().map(|&((c, phase), term)| {
        let (x, y) = term.exponent;
        // exp(x + s.re) = 2^k exp(r)
        let k = ((x + s.re).hi / LN_2).round();
        let r = x + s.re - Dd::LN_2 * k;
        let (sin, cos) = (y + phase + s.im).sin_cos();
        // Keep the products with subnormal parts normal.
        let (scale, n) = (ldexp_f64(r.hi.exp(), 64), i64::from(term.n) + k as i64 - 64);
        let (f, df) = (scale * term.f, scale * term.df);
        let g = c * (c64(cos, sin) * f);
        // The coefficients and the phase have accurate parts, but their products can cancel.
        let p = (c.re * cos).abs() + (c.im * sin).abs();
        let q = (c.re * sin).abs() + (c.im * cos).abs();
        ((g.re, p * df.re + q * df.im, n), (g.im, p * df.im + q * df.re, n))
    });
    let (re, im): (Vec<_>, Vec<_>) = parts.unzip();
    let ((re, re_error), (im, im_error)) = (scaled_sum(&re)?, scaled_sum(&im)?);
    let value = c64(re, im);
    let resolved = |x: f64, error: f64| {
        let size = if value.is_finite() {
            value.linf_norm()
        } else {
            x.abs()
        };
        error <= MAX_PART_ERROR * size
    };
    (resolved(re, re_error) && resolved(im, im_error)).then_some(value)
}

/// `sum x 2^n` with its error bound for terms `(x, error, n)`, or `None` if that leaves the
/// overflow open
fn scaled_sum(terms: &[(f64, f64, i64)]) -> Option<(f64, f64)> {
    let nonzero = terms.iter().filter(|(_, error, _)| *error > 0.0);
    let e = nonzero
        .map(|(_, error, n)| n + i64::from(frexp_f64(*error).1))
        .max()
        .unwrap_or(0);
    // Past 2^+-5000, any nonzero part over- or underflows.
    let ldexp = |x: f64, n: i64| ldexp_f64(x, n.clamp(-5000, 5000) as i32);
    let sum: f64 = terms.iter().map(|&(x, _, n)| ldexp(x, n - e)).sum();
    let error: f64 = terms.iter().map(|&(_, error, n)| ldexp(error, n - e)).sum();
    let [sum, error, lo, hi] =
        [sum, error, sum.abs() - error, sum.abs() + error].map(|x| ldexp(x, e));
    ((lo > f64::MAX) == (hi > f64::MAX)).then_some((sum, error))
}

/// `K_v(w)` for `v >= 0` and `Re w >= 0`, with an exponent rounded to f64 if `b K_v(w) e^s`
/// overflows in both parts
fn scaled_bessel_k(order: Dd, w: C64, b: C64, s: C64) -> Option<ScaledTerm> {
    let v = order.hi;
    let mix = off_axis(v, w.re, w.im);
    let error = amos_error(v, w.norm());
    if v < amos::MACH.4 {
        if is_small(v, w) {
            let (x, y) = ln_dd_c64(w);
            let exponent = ((Dd::LN_2 - x) * order, -y * order);
            return Some(small_bessel(v, w, 0.5 * gamma(v), exponent));
        }
        let (_, f, n) = recur_up_scaled(v, w, 1.0, |u| amos1(amos::besk, w, u.abs(), 2).0)?;
        return Some(ScaledTerm::new(f, mix, error, (Dd::new(-w.re), Dd::new(-w.im)), n));
    }
    let (f, x) = amos::debye_parts(v, w, 2)?;
    let min = (b * f * C64::cis(x.im + s.im)).min_component_abs() - error * (b * f).norm();
    Some(if x.re + s.re + min.ln() > MAXLOG {
        ScaledTerm::new(f, 1.0, error, (Dd::new(x.re), Dd::new(x.im)), 0)
    } else {
        ScaledTerm::new(f, debye_mix(v, w), DEBYE_ERROR, debye_k_exponent(order, w), 0)
    })
}

/// Whether [`small_bessel`] holds for the order `±v`
fn is_small(v: f64, w: C64) -> bool {
    v > 1.0 && v < amos::MACH.4 && (0.5 * w.norm()).powf(v) < f64::EPSILON
}

/// `K_v(w)` with `c = Γ(v) / 2`, or `I_-v(w)` with `c = 1 / Γ(1 - v)`, by the terms `k < |v|` of
/// the series (DLMF 10.27.4, 10.25.2), for the exponent of `(w / 2)^-v` with an exact phase
fn small_bessel(v: f64, w: C64, c: f64, exponent: (Dd, Dd)) -> ScaledTerm {
    let h2 = 0.25 * w * w;
    // The terms with k > 5 are negligible.
    let terms = (1..=5).rev().map(f64::from).filter(|k| *k < v.abs());
    let sum = terms.fold(C64::ONE, |s, k| 1.0 + s * h2 / (k * (k - v)));
    let mix = h2.im.abs() / (v.abs() - 1.0);
    ScaledTerm::new(c * sum, mix, DEBYE_ERROR, exponent, 0)
}

/// `Y_v(x + it)` to third order in `t` for `v >= 0` and `x > 0` where Y is large, with the relative
/// error `truncation` from the omitted terms
fn scaled_bessel_y(v: f64, x: f64, t: f64, truncation: f64) -> Option<ScaledTerm> {
    let (y, ratio, error, exponent, n) = if v < amos::MACH.4 {
        let (y0, y, n) = recur_up_scaled(v, c64(x, 0.0), -1.0, |u| x.bessel_y(u).into())?;
        (y.re, y0.re / y.re, amos_error(v, x), Dd::ZERO, n)
    } else {
        // |K_v(ix)| = pi/2 |J_v(x) - i Y_v(x)|, where J_v(x) is negligible (DLMF 10.27.8).
        let k = |v| {
            let (f, _) = amos::debye_parts(v, c64(0.0, x), 2)?;
            Some((-FRAC_2_PI * f.re, debye_k_exponent(v, c64(0.0, x)).0))
        };
        let ((y0, e0), (y, e)) = (k(v - 1.0)?, k(v)?);
        (y, y0 / y * (e0 - e).hi.exp(), DEBYE_ERROR, e, 0)
    };
    // q = t Y'/Y (DLMF 10.6.2), and t^2 Y''/Y and t^3 Y'''/Y from Bessel's equation (DLMF 10.2.1)
    let (s, vs, t2) = (t / x, v * (t / x), t * t);
    let q = t * ratio - vs;
    let c2 = -s * q - (t2 - vs * vs);
    let c3 = -3.0 * s * c2 - (s * s + t2 - vs * vs) * q - 2.0 * s * t2;
    let f = c64(y * (1.0 - c2 / 2.0), y * (q - c3 / 6.0));
    Some(ScaledTerm::new(f, off_axis(v, x, t), error + truncation, (exponent, Dd::ZERO), n))
}

/// `(f0, f1, n)` with `f_(v-1)(z) = f0 2^n` and `f_v(z) = f1 2^n` for K (`c = 1`, DLMF 10.29.1) or
/// Y (`c = -1`, DLMF 10.6.1) of order `0 <= v < fnul`, from the orders `u - 1` and `u` in `(0, 1]`
fn recur_up_scaled(v: f64, z: C64, c: f64, seed: impl Fn(f64) -> C64) -> Option<(C64, C64, i32)> {
    let steps = (v.ceil() - 1.0).max(0.0);
    let u = v - steps;
    let (f0, f1) = (seed(u - 1.0), seed(u));
    // For z = 2^e w with |w| >= 1/2, 2^(e k) f_(u+k) grows by at most 4 (u + k) + 1 per step, which
    // is below 2^700 in total.
    let (m, e) = (frexp_f64(f1.linf_norm()).1, frexp_f64(z.linf_norm()).1.min(0));
    let (q, scale) = (2.0 / z.ldexp(-e), ldexp_f64(1.0, e));
    let (mut f0, mut f1) = (f0.ldexp(-m), f1.ldexp(-m));
    for j in 0..steps as i32 {
        (f0, f1) = (scale * f1, (u + f64::from(j)) * q * f1 + c * scale * f0);
    }
    f1.is_finite().then_some((f0, f1, m - e * steps as i32))
}

/* AMOS rejects orders above 0.5 / tol (~2e15). For real z = x > 0, check if K_v(x)
 * (times exp(x) if scaled) overflows, with the lower bound
 * K_v(x) >= sqrt(pi / (2 v)) (2 v / (e x))^v exp(-x^2 / (4 (v - 1))),
 * from Jensen's inequality on https://dlmf.nist.gov/10.32.E10 and
 * https://dlmf.nist.gov/5.6.E1.
 */
fn cyl_bessel_k_overflows(v: f64, z: C64, scaled: bool) -> bool {
    let x = z.re;
    if v <= I32_MAX * 0.5 || !z.is_real() || !(x > 0.0) {
        return false;
    }
    let logk =
        v * ((v / x * 2.0).ln() - 1.0) - x / (v - 1.0) * x / 4.0 - (v / FRAC_PI_2).ln() / 2.0;
    logk + if scaled { x } else { 0.0 } > MAXLOG
}

pub(crate) fn cyl_bessel_k_f64(v: f64, z: f64) -> f64 {
    if z < 0.0 {
        f64::NAN
    } else if z == 0.0 {
        f64::INFINITY
    } else if real_k_underflows(v, z) {
        0.0
    } else {
        bessel_integer_order(Kind::K, 1, v, z, [bessel_k0, bessel_k1])
            .unwrap_or_else(|| real_k_positive::<false>(v, z))
    }
}

/// Unlike in xsf, use a strict underflow bound for `K_v(x)` from `cosh(t) >= 1 + t^2 / 2`
/// in the integral representation (DLMF 10.32.9).
fn real_k_underflows(v: f64, x: f64) -> bool {
    x - v / x * v / 2.0 > -MINLOG
}

fn cyl_bessel_je_c64(v: f64, z: C64) -> C64 {
    cyl_bessel_j_kode(v, z, 2)
}

fn cyl_bessel_je_f64(v: f64, x: f64) -> f64 {
    if let Some(j) = real_bessel_j_override(v, x) {
        return j;
    }

    let je = cyl_bessel_je_c64(v, c64(x, 0.0)).re;
    // Unlike in xsf (scipy/xsf#402), use the cephes fallback of J_v(x) if AMOS underflowed.
    if amos_underflow(je, v, x) {
        // The large-order expansion has already declined. For |x| <= 1, the AMOS power series
        // subtracts zero from its real exponent for kode = 2. Unlike in xsf, skip the second AMOS
        // call there and keep the scaled result if cephes returns NaN.
        if x.abs() <= 1.0 {
            bessel_j_cephes_or(v, x, je)
        } else {
            cyl_bessel_j_amos(v, x)
        }
    } else {
        cyl_bessel_jy_overflow(cyl_bessel_je_c64, v, x, je)
    }
}

fn cyl_bessel_ye_c64(v: f64, z: C64) -> C64 {
    let ye = cyl_bessel_y_kode(v, z, 2);
    recover_overflow(ye, v, z, Y_FROM_H, c64(-z.im.abs(), 0.0))
}

fn cyl_bessel_ye_f64(v: f64, x: f64) -> f64 {
    if let Some(y) = real_bessel_y_override(v, x) {
        y
    } else {
        let ye = cyl_bessel_ye_c64(v, c64(x, 0.0)).re;
        cyl_bessel_y_overflow(cyl_bessel_ye_c64, v, x, ye)
    }
}

/// An empirical estimate of the norm-wise error of AMOS in units of `eps max(10, |v|, |z|)`, its
/// nominal error (see `besh`), with a margin over the measured 7.3
pub(super) const AMOS_ERROR_UNITS: f64 = 16.0;

/// The same for the Debye expansion with a double-double exponent, a few rounding errors
const DEBYE_ERROR: f64 = f64::EPSILON * AMOS_ERROR_UNITS;

fn amos_error(v: f64, z_norm: f64) -> f64 {
    DEBYE_ERROR * v.max(z_norm).max(10.0)
}

fn cyl_hankel_unscaled_c64(v: f64, z: C64, m: i32) -> C64 {
    let h = cyl_hankel_c64(v, z, 1, m, v.abs());
    // Unlike in xsf, recover what AMOS loses next to the real axis.
    keep_small_part_h(recover_overflow(h, v, z, hankel(m), C64::ZERO), v, z, m)
}

fn cyl_hankel_scaled_c64(v: f64, z: C64, m: i32) -> C64 {
    let sign = if m == 1 { 1.0 } else { -1.0 };
    let special = scaled_hankel_half(v, z, m).or_else(|| scaled_hankel_axis(v, z, m));
    // Unlike in xsf, scale the unscaled H for small z, as the scaled AMOS routine loses the smaller
    // part, which is about |z| times the larger one.
    let small = || {
        (z != C64::ZERO && z.linf_norm() < SMALL_PART)
            .then(|| cyl_hankel_unscaled_c64(v, z, m) * c64(sign * z.im, -sign * z.re).exp())
            .filter(|h| h.is_finite())
    };
    special.or_else(small).unwrap_or_else(|| {
        let he = cyl_hankel_c64(v, z, 2, m, v.abs());
        recover_overflow(he, v, z, hankel(m), c64(sign * z.im, -sign * z.re))
    })
}

/// Unlike in xsf, the scaled `H_v(z)` of the kind `m` for `v = +-1/2`, where one part is 0 on the
/// real axis (DLMF 10.4.3, 10.16.1)
pub(crate) fn scaled_hankel_half(v: f64, z: C64, m: i32) -> Option<C64> {
    (v.abs() == 0.5 && z != C64::ZERO).then(|| {
        // `Im z = -0` takes the same side of the cut as `+0`.
        let h = FRAC_2_PI.sqrt() / c64(z.re, z.im + 0.0).sqrt();
        if v < 0.0 {
            h
        } else if m == 1 {
            c64(h.im, -h.re)
        } else {
            c64(-h.im, h.re)
        }
    })
}

/// Unlike in xsf, evaluate both normal imaginary-axis projections separately.
fn scaled_hankel_axis(v: f64, z: C64, m: i32) -> Option<C64> {
    let sign = if m == 1 { 1.0 } else { -1.0 };
    if z.re == 0.0 && sign * z.im < 0.0 && v.fract() == 0.0 {
        damped_hankel_axis_normal(v, z.im)
    } else {
        None
    }
}

// The damped Hankel function on the imaginary axis has orthogonal I and K
// projections for integer order (DLMF 10.4.4 and 10.27.8).
fn damped_hankel_axis_normal(v: f64, y: f64) -> Option<C64> {
    let t = y.abs();
    let decay = (-t).exp();
    if !decay.is_normal() {
        return None;
    }
    let n = v.abs();
    let i = cyl_bessel_i_amos(n, c64(t, 0.0), false).re * decay;
    if !i.is_normal() {
        return None;
    }
    let k = (FRAC_2_PI * cyl_bessel_k_f64(n, t)) * decay;
    if !k.is_normal() {
        return None;
    }
    let quadrant = v.rem_euclid(4.0) as u32;
    let (re, im) =
        Quadrant::from_index(u64::from(quadrant)).rotate(neg_if_odd(quadrant, k), 2.0 * i);
    let value = c64(re, im);
    Some(if y < 0.0 { value.conj() } else { value })
}

/// The parts of the exponent `v log((v + s) / w) - s`, with `s = √(v^2 + w^2)`, of the Debye
/// expansion of `K_v(w)` (DLMF 10.41.4), with their low words
fn debye_k_exponent(v: impl Into<Dd>, w: C64) -> (Dd, Dd) {
    let v = v.into();
    let (x, y) = (Dd::new(w.re), Dd::new(w.im));
    let a = (x - y) * (x + y) + v * v;
    let b = x * y * 2.0;
    // Take the square root that does not cancel first, and the other one from `2 sr si = b`, as the
    // phase is wrong for `|Im w| >> Re w` otherwise.
    let larger = (((a * a + b * b).sqrt() + a.abs()) * 0.5).sqrt();
    let (sr, si) = if a.hi >= 0.0 {
        (larger, x * y / larger)
    } else {
        let si = larger * w.im.signum();
        (x * y / si, si)
    };
    let u = sr + v;
    let r = si / u;
    // |w| = x √(1 + t^2) = |y| √(1 + q^2) with t = y / x = 1 / q. Where the low word of
    // 1 / (1 + t^2) would be subnormal, use |y| and divide the atan2 arguments by |y|.
    let (d, q, arg_ratio) = if w.im.abs() > w.re * (f64::EPSILON / f64::MIN_POSITIVE).sqrt() {
        let q = x / y;
        let sign = w.im.signum();
        (y.abs(), q, ((r * q - 1.0) * sign).atan2((r + q) * sign))
    } else {
        // Normalize y / x by a power of two so its low word does not underflow.
        let e = -frexp_f64(w.re).1;
        let t = y.ldexp(e) / x.ldexp(e);
        // Scale the atan2 arguments by a power of two to magnitude at most 1.
        let (num, den) = (r - t, r * t + 1.0);
        let e = -frexp_f64(num.hi.abs().max(den.hi.abs())).1;
        (x, t, num.ldexp(e).atan2(den.ldexp(e)))
    };
    let log_ratio = ln_dd(u) - ln_dd(d) + 0.5 * ln_dd((r * r + 1.0) / (q * q + 1.0));
    (v * log_ratio - sr, v * arg_ratio - si)
}

fn hankel_corrects_real_part(v: f64, z: C64, kode: i32) -> bool {
    kode == 1 && z.is_real() && z.re.abs() <= v && v == v.trunc()
}

/// Unlike in xsf, recover the small real part from J and Y up to the integer-order turning point.
/// Both imaginary zeros take the upper lip, with real coefficients -1 and 3 times order parity.
fn hankel_axis_coefficients(
    v: f64,
    z: C64,
    kode: i32,
    m: i32,
    reflected: bool,
) -> Option<(f64, f64)> {
    hankel_corrects_real_part(v, z, kode).then(|| {
        let cut = z.re < 0.0;
        let parity = if reflected == cut {
            1.0
        } else {
            cephes_cospi(v)
        };
        let (a, b) = match (cut, m) {
            (false, 1) => (1.0, 1.0),
            (false, _) => (1.0, -1.0),
            (true, 1) => (-1.0, 1.0),
            (true, _) => (3.0, -1.0),
        };
        (parity * a, parity * b)
    })
}

/// Combines J and Y on the real axis, avoiding double rounding of `3 J` when J is subnormal.
fn hankel_from_axis_jy((a, b): (f64, f64), (j, y): (f64, f64)) -> Option<C64> {
    (y.is_finite() && j.is_finite() && (j.is_normal() || a.abs() == 1.0)).then(|| c64(a * j, b * y))
}

/// Unlike in xsf, recover a small real component from J when the norm can exceed `sqrt(5) * |Re|`.
fn hankel_small_real_part(value: C64) -> bool {
    value.is_finite() && value.re.abs() < 0.5 * value.im.abs()
}

/// Empirical break-even component ratio of the AMOS error, a few eps |H|, and J's, a few eps |J|
const HANKEL_SMALL_PART_MAX: f64 = 1.0 / 16.0;

/// H1 or H2 at real z from J and Y at |x|, of order -v if `reflected`, on the upper lip if `cut`
pub(crate) fn hankel_from_jy(
    v: f64,
    m: i32,
    cut: bool,
    reflected: bool,
    (j, y): (f64, f64),
) -> C64 {
    match (m, cut, reflected) {
        // H2_(-v)(x e^(pi i)) = e^(-2 pi i v) H2_v(x) + 2 J_v(x), without cancellation
        (2, true, true) => rotate(c64(j, -y), -2.0 * v) + 2.0 * j,
        (2, true, false) => {
            let (s, c) = (cephes_sinpi(v), cephes_cospi(v));
            c64((3.0 * c) * j - s * y, s * j - c * y)
        },
        (2, false, true) => rotate(c64(j, -y), -v),
        (2, false, false) => c64(j, -y),
        // H1_v(x e^(pi i)) = -e^(-pi i v) H2_v(x) (DLMF 10.11.5)
        (_, true, true) => c64(-j, y),
        (_, true, false) => -rotate(c64(j, -y), -v),
        (_, false, true) => rotate(c64(j, y), v),
        (_, false, false) => c64(j, y),
    }
}

/// Recompute the J part of `value = h(j, y)` from `j`, with Y from the component with the larger
/// Y coefficient.
pub(crate) fn hankel_with_j(value: C64, j: f64, h: impl Fn(f64, f64) -> C64) -> C64 {
    let (a, b) = (h(1.0, 0.0), h(0.0, 1.0));
    let y = if b.re.abs() > b.im.abs() {
        (value.re - j * a.re) / b.re
    } else {
        (value.im - j * a.im) / b.im
    };
    h(j, y)
}

/// Unlike in xsf, recompute a small component from J up to the turning point.
pub(crate) fn hankel_small_part_from_j(
    v: f64,
    z: C64,
    kode: i32,
    value: C64,
    h: impl Fn(f64, f64) -> C64,
    j: impl FnOnce() -> f64,
) -> C64 {
    let x = z.re.abs();
    if kode == 1
        && z.is_real()
        && x <= v
        && value.is_finite()
        && value.min_component_abs() < HANKEL_SMALL_PART_MAX * value.linf_norm()
    {
        return hankel_with_j(value, j(), h);
    }
    value
}

/// Unlike in xsf, the four Hankel functions share this implementation, with `kode = 2` for the
/// exponentially scaled ones, and `m` the kind.
pub(crate) fn cyl_hankel_c64(mut v: f64, z: C64, kode: i32, m: i32, max_order: f64) -> C64 {
    let n = 1;
    let mut ierr = 0;
    let mut sign = 1;
    let mut cy = C64::NAN;

    if v.is_nan() || z.is_nan() {
        return cy;
    }
    if kode == 1 && m == 2 && v == 0.0 && z == C64::ZERO {
        cy.re = f64::NAN;
        cy.im = f64::INFINITY;
        return cy;
    }
    if v < 0.0 {
        v = -v;
        sign = -1;
    }
    let x = z.re.abs();
    let cut = z.re < 0.0;
    // H2 at real z from J and Y at |x| (DLMF 10.4.3, 10.4.6, 10.11.1-2)
    let h2_from_jy = |jy| {
        let mut value = hankel_from_jy(v, 2, cut, false, jy);
        if kode == 2 {
            value *= C64::cis(-x);
        }
        if sign < 0 { rotate(value, -v) } else { value }
    };
    let h = |j, y| hankel_from_jy(v, m, cut, sign < 0, (j, y));
    // Unlike in xsf, continue H2 to the upper lip from J and Y at |x| (DLMF 10.11.1-2).
    if m == 2 && cut && z.is_real() && x <= AMOS_MAX_ORDER && x > 2.0 * max_order.max(1.0) {
        return h2_from_jy(bessel_jy_large_order(v, x).unwrap_or_else(|| {
            let (h, _) = amos1(amos_hankel::<1>, c64(x, 0.0), v, 2);
            let C64 { re, im } = h * C64::cis(x);
            (re, im)
        }));
    }
    let axis = hankel_axis_coefficients(v, z, kode, m, sign < 0);
    // Unlike in xsf, use the large-order J and Y on the real axis within AMOS's range, and up to
    // the turning point at an integer order (DLMF 10.4.3, 10.11.5). Leave an infinite Y, a Y that
    // may overflow off that range, and the real part 3 J of H2 at an integer order on the upper lip
    // for a subnormal J, to AMOS.
    if z.is_real()
        && v >= LARGE_ORDER_MIN_V
        && (axis.is_some() || max_order.max(x) <= AMOS_MAX_ORDER && !bessel_y_may_overflow(v, x))
        && let Some((j, y)) = bessel_jy_large_order(v, x)
        && y.is_finite()
        && (j.is_normal() || !(m == 2 && cut && v.fract() == 0.0))
    {
        let value = h(j, y);
        return if kode == 2 {
            value * C64::cis(f64::from(2 * m - 3) * z.re)
        } else {
            value
        };
    }
    let nz = amos::besh(z, v, kode, m, n, slice::from_mut(&mut cy), &mut ierr);
    // Unlike in xsf, recover a damped H that AMOS flushes to zero for |Im z| > ~665 although it can
    // be normal, by unscaling the exponentially scaled H in two steps, as xsf does for K.
    if kode == 1 && cy == C64::ZERO {
        let mm = f64::from(3 - 2 * m);
        let (mut scaled, mut ierr_e) = (C64::NAN, 0);
        amos::besh(z, v, 2, m, n, slice::from_mut(&mut scaled), &mut ierr_e);
        let w = scaled * C64::cis(mm * z.re);
        if w.is_finite() {
            cy = c64(mul_exp(w.re, -mm * z.im), mul_exp(w.im, -mm * z.im));
        }
    }
    // Unlike in xsf, recover overflowing unscaled Hankel components on the real axis.
    if ierr == 2 && kode == 1 && z.is_real() && x >= f64::MIN_POSITIVE && v >= 1.0 {
        let log_leading = bessel_y_axis_log_leading(v, x);
        // Strong saturation makes J round to zero and each nonzero Y component overflow.
        if log_leading > 2.0 * MAXLOG && x * x < 4.0 * (v + 1.0) {
            return hankel_axis_saturated(v, sign < 0, cut, m);
        }
        if x <= 1.0 && (sign > 0 && !cut || v == v.trunc()) {
            let order = if sign < 0 { -v } else { v };
            let y = cyl_bessel_y_f64(order, x);
            if (y.is_finite() && log_leading + 0.5 * x < MAXLOG - BESSEL_Y_OVERFLOW_LOG_MARGIN)
                || (y.is_infinite() && log_leading > MAXLOG + BESSEL_Y_OVERFLOW_LOG_MARGIN)
            {
                let j = cyl_bessel_j_f64(order, x);
                let re = if cut && m == 2 {
                    hankel_cut_triple_j(v, x, log_leading, j)
                } else {
                    (j.is_finite() && bessel_j_axis_rounding_is_clear(v, x, log_leading, j))
                        .then_some(j)
                };
                if let Some(j) = re {
                    let parity = if cut { cephes_cospi(v) } else { 1.0 };
                    let re = if cut && m == 1 { -j } else { j };
                    let im = if m == 1 { y } else { -y };
                    return c64(parity * re, parity * im);
                }
            }
        }
        // Unlike in xsf, recover H1 and H2 from J and Y after AMOS overflow, scaling Y where it
        // may overflow.
        if x <= 1.0 {
            // The Y bound needs an order of at least 1.
            let y_is_finite = |order: f64| {
                order < 1.0
                    || bessel_y_axis_log_leading(order, x) + 0.5 * x
                        < MAXLOG - BESSEL_Y_OVERFLOW_LOG_MARGIN
            };
            let j = cyl_bessel_j_f64(v, x);
            if y_is_finite(v) {
                return h(j, cyl_bessel_y_f64(v, x));
            }
            // Scale Y by 2^-k below the overflow and keep J where Y drops out.
            let k = ((log_leading + 0.5 * x - MAXLOG) / LN_2).ceil() as i32 + 1;
            let y = |v, z: C64| c64(cyl_bessel_y_f64(v, z.re).ldexp(-k), 0.0);
            // Start from the highest order whose Y bound is finite.
            let seeds = (1..=u8::MAX).skip_while(|&m| !y_is_finite(v - f64::from(m)));
            let resolved = bessel_from_lower_orders(y, -1.0, v, x, seeds).and_then(|y| {
                // Keep about eight digits of a subnormal J, and leave components within the
                // error estimate of the overflow threshold unresolved.
                let (a, big) = (h(1.0, 0.0), h(0.0, y));
                let max = f64::MAX.ldexp(-k);
                let error = f64::EPSILON * AMOS_ERROR_UNITS * v.max(10.0) * max;
                let part = |a: f64, big: f64| {
                    if big != 0.0 {
                        ((big.abs() - max).abs() > error).then(|| big.ldexp(k))
                    } else if j.abs() >= f64::MIN_POSITIVE * f64::EPSILON.sqrt() {
                        Some(a * j)
                    } else if m == 2 && cut && v == v.trunc() {
                        hankel_cut_triple_j(v, x, log_leading, j).map(|j3| a.signum() * j3)
                    } else {
                        bessel_j_axis_rounding_is_clear(v, x, log_leading, j).then_some(a * j)
                    }
                };
                Some(c64(part(a.re, big.re)?, part(a.im, big.im)?))
            });
            if let Some(value) = resolved {
                return value;
            }
        }
    }
    set_error_and_nan(ierr_to_sferr(nz, ierr), &mut cy);
    if sign == -1 {
        cy = rotate(cy, if m == 1 { v } else { -v });
    }
    let Some((a, _)) = axis else {
        return hankel_small_part_from_j(v, z, kode, cy, h, || cyl_bessel_j_f64(v, x));
    };

    if hankel_small_real_part(cy) {
        let j = if v == 1.0 {
            bessel_j1(x)
        } else if let Some((j, _)) = bessel_jy_large_order(v, x)
            && j.is_finite()
        {
            j
        } else if let Some(j) = (v < LARGE_ORDER_MIN_V)
            .then(|| bessel_j_axis_wronskian(v, x, cy.im.abs()))
            // a subnormal J means a tiny x, where the J of AMOS is accurate
            .filter(|j| j.is_normal())
        {
            j
        } else {
            cyl_bessel_j_amos(v, x)
        };
        if j.is_finite() {
            cy.re = a * j;
        }
    }
    cy
}

/// `J_n(x)` for an integer `n >= 1` and `0 < x <= n`, from `|Y_n(x)|`
///
/// By the Wronskian `J_(n+1) Y_n - J_n Y_(n+1) = 2 / (pi x)` (DLMF 10.5.2), with `Y_(n+1) / Y_n`
/// recurred up from `Y_1 / Y_0` (DLMF 10.6.1) and `J_(n+1) / J_n` from its continued fraction
/// (DLMF 10.10.1). Up to the turning point, `Y_n < 0` and `J_(n+1) / J_n < 1 < Y_(n+1) / Y_n`, so
/// their difference does not cancel much.
fn bessel_j_axis_wronskian(n: f64, x: f64, y_abs: f64) -> f64 {
    let t = 2.0 / x;
    let mut s = bessel_y1(x) / bessel_y0(x);
    let mut k = 1.0;
    while k <= n {
        s = k * t - 1.0 / s;
        k += 1.0;
    }
    FRAC_2_PI / (x * (s - bessel_j_ratio(n, t))) / y_abs
}

/// J_(n+1) / J_n for 0 < x <= n and t = 2/x.
fn bessel_j_ratio(n: f64, t: f64) -> f64 {
    // J_n / J_(n+1) = b_1 - 1 / (b_2 - ...) with b_k = (n + k) t, by the modified Lentz method
    let mut f = (n + 1.0) * t;
    let (mut c, mut d) = (f, 0.0);
    let mut k = n + 2.0;
    loop {
        let b = k * t;
        d = 1.0 / (b - d);
        c = b - 1.0 / c;
        f *= c * d;
        // also on NaN, where `t` overflows
        if !((c * d - 1.0).abs() > f64::EPSILON) {
            break;
        }
        k += 1.0;
    }
    1.0 / f
}

// If J rounds to zero and every nonzero multiple of Y overflows, only
// the coefficients from DLMF 10.4.6 and 10.11.5 are needed.
fn hankel_axis_saturated(v: f64, neg_order: bool, cut: bool, m: i32) -> C64 {
    let component = |j, y: f64| {
        if y == 0.0 {
            0.0_f64.copysign(j)
        } else {
            f64::INFINITY.copysign(-y)
        }
    };
    let h = if m == 1 { 1.0 } else { -1.0 };
    match (cut, neg_order, m) {
        (false, false, _) => c64(0.0, f64::INFINITY.copysign(-h)),
        (true, true, 1) => c64(-0.0, f64::NEG_INFINITY),
        (true, true, _) => {
            let sin = cephes_sinpi(2.0 * v);
            let cos = cephes_cospi(2.0 * v);
            // The coefficient 2 + cos(2π v) is positive.
            c64(component(1.0, -sin), component(-sin, -cos))
        },
        (cut, _, _) => {
            let sin = cephes_sinpi(v);
            let cos = cephes_cospi(v);
            if cut {
                c64(component(-h * cos, h * sin), component(sin, h * cos))
            } else {
                c64(component(cos, -sin), component(h * sin, h * cos))
            }
        },
    }
}

// On the upper cut, the real part of H2 at an integer order is ±3J. Round
// the product directly if the scalar J is subnormal.
fn hankel_cut_triple_j(v: f64, x: f64, log_y_leading: f64, j: f64) -> Option<f64> {
    use crate::utils::next_down_nonneg as down;

    const INV_MIN_NORMAL: f64 = 1.0 / f64::MIN_POSITIVE;
    const ROUNDING_MARGIN: f64 = f64::EPSILON * f64::EPSILON * 16_777_216.0;
    let result = 3.0 * j;
    if j.is_normal()
        || (result == 0.0
            && -log_y_leading - LN_PI - v.ln() + 3.0_f64.ln()
                < -1075.0 * LN_2 - BESSEL_Y_OVERFLOW_LOG_MARGIN)
    {
        return Some(result);
    }
    if !result.is_finite() || v >= 200.0 || x < 2.0 * f64::MIN_POSITIVE {
        return None;
    }

    let xh = 0.5 * x;
    let mut leading = Dd::new(3.0 * INV_MIN_NORMAL);
    for k in 1..=v as u32 {
        leading = leading * xh / f64::from(k);
        if leading.hi < 0.25 * f64::EPSILON {
            return None;
        }
    }
    // In units of MIN_POSITIVE, bound the first correction by the alternating
    // series and allow 2^-80 relative error for normal double-double operations.
    let error = leading * ROUNDING_MARGIN;
    let correction = leading * ((xh * xh).next_up() / (v + 1.0)).next_up();
    let lo = leading - error - correction;
    let hi = leading + error;
    let center = (leading - correction * 0.5).hi * f64::MIN_POSITIVE;
    let midpoint =
        |a: f64, b: f64| (Dd::new(a * INV_MIN_NORMAL) + b * INV_MIN_NORMAL).mul_pwr2(0.5);
    [center, down(center), center.next_up()]
        .into_iter()
        .find(|&y| lo > midpoint(down(y), y) && hi < midpoint(y, y.next_up()))
        .map(|y| y.copysign(j))
}

pub(crate) fn cyl_bessel_j_c64(v: f64, z: C64) -> C64 {
    cyl_bessel_j_kode(v, z, 1)
}

/// Unlike in xsf, `J_v` and `e^-|Im z| J_v` share this implementation (xsf duplicates it), with
/// `kode = 2` for exponential scaling.
fn cyl_bessel_j_kode(mut v: f64, z: C64, kode: i32) -> C64 {
    let mut sign = 1;

    // Unlike in xsf, continue real J to the upper lip for either imaginary zero (DLMF 10.11.1).
    if oscillatory_cutoff(-z.re, (v, 0))
        && let Some(j) = bessel_j_cut(v, z)
    {
        return j;
    }
    if v.is_nan() || z.is_nan() {
        return C64::NAN;
    }
    if v < 0.0 {
        v = -v;
        sign = -1;
    }
    let (mut cy_j, ierr) = amos_j(z, v, kode);
    if kode == 1 && ierr == 2 {
        /* overflow */
        cy_j = cyl_bessel_j_kode(v, z, 2);
        cy_j.re *= f64::INFINITY;
        cy_j.im *= f64::INFINITY;
    }

    if sign == -1 && !reflect_jy(&mut cy_j, v) {
        let (mut cy_y, ierr) = amos_y(z, v, kode);
        if overflowed_real(ierr, z) {
            cy_y = C64::NEG_INFINITY;
        }
        cy_j = rotate_jy(cy_j, cy_y, v);
    }
    cy_j
}

/// The `|v|` from which the expansions for large orders are used for `J_v(x)` and `Y_v(x)`; below
/// it AMOS is faster and accurate to a few eps of the amplitude within its argument range
const LARGE_ORDER_MIN_V: f64 = 10.0;

/// Whether Debye's expansion in `bessel_jy_debye` is accurate to a few eps
///
/// Measured: with `w^2 = x^2 - v^2`, its 11 terms are for `1/w + 3 v^2/w^3 < 1/70`.
/// The caller checks the minimum order first.
fn debye_is_accurate(v: f64, x: f64) -> bool {
    let cos2 = (v / x).powi(2);
    let sin2 = 1.0 - cos2;
    x * sin2 * sin2.sqrt() > 70.0 * (1.0 + 2.0 * cos2)
}

/// `(J_v(x), Y_v(x))` by Debye's expansions (DLMF 10.19.6), for `debye_is_accurate(v, x)`
///
/// With `x = |v| sec(beta)`, `w = |v| tan(beta)` and `S = sum_k U_k(i cot(beta)) / |v|^k`, this is
/// `J_v - i Y_v = sqrt(2 / (pi w)) S e^(-i xi)` for `xi = w - |v| beta - pi/4`. For `v < 0`,
/// `beta - pi` replaces `beta` in `xi` (DLMF 10.4.6). The phase is in double-double, as
/// its rounding error is the error of `J` and `Y` relative to their amplitude.
fn bessel_jy_debye(order: f64, x: f64) -> (f64, f64) {
    let v = order.abs();
    // t = tan(β / 2), u = tan(π / 4 - β / 2)
    let sum_xv = Dd::new(x) + v;
    let t = ((Dd::new(x) - v) / sum_xv).sqrt();
    let w = t.hi * sum_xv.hi;
    let cot = v / w;
    let shift_error = EPSILON_SQ * x;
    let direct = shift_error > f64::EPSILON && cot >= 16.0 && {
        // Error model: 3*4 DD roundings forming q and 33 in the series and phase.
        // For q = 1/cot ≤ 1/16, q^26 ≤ ε^2 bounds the tail v*q^29/29.
        let phase_error_times_cot_sq = w * (EPSILON_SQ * (45.0 + 3.0 / 29.0) / 3.0);
        phase_error_times_cot_sq <= f64::EPSILON * (cot * cot)
    };
    let angle = if direct {
        (t * (sum_xv / v)).minus_atan_small()
    } else {
        let u = (1.0 - t) / (t + 1.0);
        let mut beta = Dd::FRAC_PI_2 - u.atan().mul_pwr2(2.0);
        if order < 0.0 {
            beta = beta - Dd::FRAC_PI_2.mul_pwr2(2.0);
        }
        u + beta
    };
    let sum = ikv_asymptotic_uniform_sums(v, c64(0.0, cot)).0;
    let correction = sum.im.atan2(sum.re);
    let (j, y) = if direct {
        let phase = angle * v - Dd::FRAC_PI_2.mul_pwr2(0.5) - correction;
        let (sin, cos) = phase.sin_cos();
        if order < 0.0 {
            let jy = rotate(c64(cos, sin), v);
            (jy.re, jy.im)
        } else {
            (cos, sin)
        }
    } else {
        // ξ - arg(S) = x - shift, as w = x - |v| u
        let shift = angle * v + Dd::FRAC_PI_2.mul_pwr2(0.5) + correction;
        let (hi, lo) = two_sum(x, -shift.hi);
        let (sin, cos) = dd(hi, lo).sin_cos();
        let (sin_lo, cos_lo) = shift.lo.sin_cos();
        (cos * cos_lo + sin * sin_lo, sin * cos_lo - cos * sin_lo)
    };
    let amp = (FRAC_2_PI / w).sqrt() * sum.norm();
    (amp * j, amp * y)
}

/// The `w` up to which `amos::unhj` sums power series (those are for `w^2 <= 1/4`)
const UNHJ_SERIES_MAX_W: f64 = 0.49;

/// The `eta` from which the sums of `amos::unhj` are accurate to a few eps beyond its power
/// series (measured), for `x <= v`; below it their terms cancel
const UNHJ_MIN_ETA: f64 = 4.0;

/// `UNHJ_MIN_ETA` for `x > v`, where fewer terms cancel
const UNHJ_MIN_ETA_OSC: f64 = 3.0;

/// The `w` up to which `eta` is summed by its series in `w`; the closed forms cancel to `~w^3`,
/// and beyond it `v` is small for any `eta < 2 MAXLOG`
const ETA_SERIES_MAX_W: f64 = 1e-3;

/// `(J_v(x), Y_v(x))` by the uniform expansions in Airy functions (DLMF 10.20.4, 10.20.5) with
/// `phi` and the sums of AMOS, or `None` where those are inaccurate
///
/// With `w = sqrt|1 - (x / v)^2|`, the Airy functions are at `+-t` for `eta = 2/3 t^(3/2)`:
/// `v (atanh(w) - w)` for `x <= v`, else `v (w - atan(w))` (DLMF 10.20.2, 10.20.3). `eta` is in
/// double-double, as it is the exponent or the phase of `J` and `Y`.
fn bessel_jy_airy(v: f64, x: f64) -> Option<(f64, f64)> {
    if !(v >= LARGE_ORDER_MIN_V && x > 0.0) {
        return None;
    }
    let order = Dd::new(v);
    let u = (order - x).quick_div(order) * (order + x).quick_div(order);
    let w = if x == v { u } else { u.abs().quick_sqrt() };
    // The logarithm and arctangent sum their series in binary64 from degrees 7 and 5 on.
    let eta = if w.hi <= ETA_SERIES_MAX_W {
        // w^3 sum_k u^k / (2 k + 3), with u = 1 - (x / v)^2 = +-w^2
        let tail = u.hi * (0.2 + u.hi * (1.0 / 7.0 + u.hi / 9.0));
        u.abs() * w * (Dd::ONE / 3.0 + tail)
    } else if x <= v {
        ln_dd_series::<3>(((w + 1.0) * v).quick_div(Dd::new(x))) - w
    } else {
        w - w.atan2_stirling(Dd::ONE)
    } * v;
    let min_eta = if x <= v {
        UNHJ_MIN_ETA
    } else {
        UNHJ_MIN_ETA_OSC
    };
    // from η = 2 MAXLOG on, J = 0 and Y = -inf
    if !(eta.hi < 2.0 * MAXLOG && (w.hi <= UNHJ_SERIES_MAX_W || eta.hi >= min_eta)) {
        return None;
    }
    Some(if x > v && w.hi > UNHJ_SERIES_MAX_W {
        bessel_jy_airy_phase(u.hi, (w * v).hi, eta)
    } else {
        bessel_jy_airy_sums(v, x, u.hi, w, eta)
    })
}

/// `bessel_jy_airy` for `x > v` and `w > UNHJ_SERIES_MAX_W`, given `wv = w v`
///
/// The powers of `t` in the amplitudes of the Airy functions cancel those of `phi` and `bsum`, and
/// `eta` is their phase, so this doesn't round `t`.
// Unlike in xsf, this is in real arithmetic from the known w and η.
#[inline]
fn bessel_jy_airy_phase(u: f64, wv: f64, eta: Dd) -> (f64, f64) {
    let (asum, bsum) = amos::unhj_sums(1.0 / u, 1.0 / wv, -1.0 / (1.5 * eta.hi), -1.0);
    let (sin, cos) = (eta + Dd::FRAC_PI_2.mul_pwr2(0.5)).sin_cos();
    // UNHJ_MIN_ETA_OSC is in the range of this expansion.
    let [ai, aip, bi, bip] = airy_negative_asymptotic(1.0, sin, cos, 1.0 / eta.hi);
    let amp = (2.0 / wv).sqrt();
    let sum = |f: f64, fp: f64| amp * (f * (1.0 + asum) + fp * bsum);
    (sum(ai, aip), -sum(bi, bip))
}

/// `bessel_jy_airy` for `x <= v` or `w <= UNHJ_SERIES_MAX_W`
#[inline]
fn bessel_jy_airy_sums(v: f64, x: f64, u: f64, w: Dd, eta: Dd) -> (f64, f64) {
    let sqrt_t = (1.5 * eta.hi).cbrt();
    let (phi, asum, bsum) = if w.hi <= UNHJ_SERIES_MAX_W {
        let [mut phi, mut arg, mut zeta1, mut zeta2, mut asum, mut bsum] = [C64::ZERO; 6];
        let (z, (tol, ..)) = (c64(x, 0.0), amos::MACH);
        #[rustfmt::skip]
        amos::unhj(z, v, 0, tol, &mut phi, &mut arg, &mut zeta1, &mut zeta2, &mut asum, &mut bsum);
        (phi.re, asum.re, bsum.re)
    } else {
        // Unlike in xsf, the same in real arithmetic from the known w and η.
        let wv = (w * v).hi;
        let (asum, bsum) = amos::unhj_sums(1.0 / u, 1.0 / wv, 1.0 / (1.5 * eta.hi), 1.0);
        ((2.0 * sqrt_t / wv).sqrt(), 1.0 + asum, -bsum / sqrt_t)
    };
    // J (Y) from Ai (-Bi) and its derivative
    let sum = |f: f64, fp: f64| phi * (f * asum + fp * bsum);
    let t = sqrt_t * sqrt_t;
    if x <= v {
        // Ai(t) e^η and Bi(t) e^-η
        let [ai, aip, bi, bip] = airy_scaled(t);
        let j = sum(ai, aip) * (1.0 - eta.lo);
        let y = -sum(bi, bip) * (1.0 + eta.lo);
        return (j * (-eta.hi).exp(), mul_exp(y, eta.hi));
    }
    // The Airy functions at dt - t, to first order in the rounding error dt of -t, as
    // f''(-t) = -t f(-t) for f = Ai, Bi.
    let s = Dd::new(t).quick_sqrt();
    let dt = (s * t - eta * 1.5).hi / (1.5 * s.hi);
    let sum_shifted = |f: f64, fp: f64| sum(f + fp * dt, fp - t * f * dt);
    let [ai, aip, bi, bip] = airy(-t);
    (sum_shifted(ai, aip), -sum_shifted(bi, bip))
}

/// `bessel_jy_airy`, recurred up in the order (DLMF 10.6.1) where its sums cancel
///
/// For `x > v`, `eta < UNHJ_MIN_ETA_OSC` there, and `eta` is convex in `v` with the slope
/// `-atan(w)`, so it is large enough from `m` orders below `v` on.
///
/// For `x < v`, `eta < UNHJ_MIN_ETA` there, and `w <= UNHJ_SERIES_MAX_W` from `m` orders below
/// `v` on. Only `Y` is stable upward, so `J` is `J_(v-m)` times the ratios `J_n / J_(n-1)` up to
/// `v`, by their continued fraction (DLMF 10.10.1).
fn bessel_jy_airy_recur(v: f64, x: f64) -> Option<(f64, f64)> {
    let jy = bessel_jy_airy(v, x);
    if jy.is_some() || !(x > 0.0) {
        return jy;
    }
    // η = v |w - a| (DLMF 10.20.2, 10.20.3)
    let w = (1.0 - (x / v).powi(2)).abs().sqrt();
    let a = if x > v { w.atan() } else { w.atanh() };
    let eta = v * (w - a).abs();
    let m = if x > v {
        ((UNHJ_MIN_ETA_OSC - eta) / a).ceil()
    } else if eta < MAXLOG {
        (v - x / (1.0 - UNHJ_SERIES_MAX_W.powi(2)).sqrt()).ceil()
    } else {
        // η ≥ MAXLOG, where Y ~ e^η is near overflow: left to AMOS
        return None;
    };
    if m < 1.0 {
        return None;
    }
    // one order lower where `m` rounds to the edge of the range of `bessel_jy_airy`
    let seeds = |m: f64| Some((m, bessel_jy_airy(v - m - 1.0, x)?, bessel_jy_airy(v - m, x)?));
    let (m, mut jy0, mut jy1) = seeds(m).or_else(|| seeds(m + 1.0))?;
    // exact, as are the orders up to v
    let mut n = v - m;
    let mut j = jy1.0;
    while n < v {
        let c = 2.0 * n / x;
        (jy0, jy1) = (jy1, (c * jy1.0 - jy0.0, c * jy1.1 - jy0.1));
        n += 1.0;
    }
    if x > v {
        return Some(jy1);
    }
    // r = J_n / J_(n-1) at n = v - m + k; the tail of its continued fraction after k terms
    // decays as ((1 - w) / (1 + w))^k
    let mut k = m + (-LN_EPSILON / (2.0 * a)).ceil();
    let mut r = 0.0;
    while k > 0.0 {
        r = 1.0 / (2.0 * (v - m + k) / x - r);
        if k <= m {
            j *= r;
        }
        k -= 1.0;
    }
    Some((j, jy1.1))
}

/// `(J_v(x), Y_v(x))` for `x > 0` by an expansion for large `|v|`, where one is accurate
fn bessel_jy_large_order(v: f64, x: f64) -> Option<(f64, f64)> {
    let order = v.abs();
    if !(order >= LARGE_ORDER_MIN_V) {
        return None;
    }
    if debye_is_accurate(v, x) {
        return Some(bessel_jy_debye(v, x));
    }
    // Unlike in xsf, our large-order expansion leaves this range to AMOS. Its exponent would reach
    // the cutoff before any Airy evaluation.
    if jy_beyond_airy_range(order, x) {
        return None;
    }
    let (j, y) = bessel_jy_airy_recur(order, x)?;
    if v > 0.0 {
        return Some((j, y));
    }
    // DLMF 10.4.6; AMOS handles an overflow of Y
    let (s, c) = (cephes_sinpi(-v), cephes_cospi(-v));
    y.is_finite().then_some((c * j - s * y, s * j + c * y))
}

/// Hankel (J, Y) for finite x past the AMOS limit and |v| below the large-order range.
// Unlike in xsf, reduce x before applying the signed-order Hankel shift (DLMF 10.17.3-4).
#[cold]
fn bessel_jy_hankel(v: f64, x: f64) -> (f64, f64) {
    let (r, quadrant) = reduce_radians_dd(x);
    // For |v| < 10 and x > 2^51, terms of order ((1 + v^2)/x)^2 are below roundoff.
    let correction = 0.5 * v.mul_add(v, -0.25) / x;
    let turns = ((v + 0.5) - r.hi * FRAC_2_PI).round();
    let phase = r - (Dd::new(v) + (0.5 - turns)) * Dd::FRAC_PI_2 + correction;
    let (sin, cos) = phase.sin_cos();
    let (j, y) = Quadrant::from_index((quadrant - turns as i32) as u64).rotate(sin, cos);
    let amp = SQRT_FRAC_2_PI / x.sqrt();
    (amp * j, amp * y)
}

/// Real (J, Y) where the Hankel or large-order expansion applies.
fn real_bessel_jy(v: f64, x: f64) -> Option<(f64, f64)> {
    if x > AMOS_MAX_ORDER && v.abs() < LARGE_ORDER_MIN_V && x.is_finite() {
        Some(bessel_jy_hankel(v, x))
    } else {
        bessel_jy_large_order(v, x)
    }
}

/// Unlike in xsf, evaluate the small-order series (DLMF 10.2.2) with a direct power. The AMOS
/// prefactor rounds v ln(x/2), which costs up to |v ln(x/2)| times roundoff.
fn bessel_j_small_order(v: f64, h: f64) -> Option<f64> {
    // Reflect integer orders only (DLMF 10.4.1). For negative noninteger orders, bound |v + k| from
    // below by the distance to the nearest integer.
    let reflect = is_neg_int(v);
    let v = if reflect { -v } else { v };
    let d = if v < -0.5 {
        integer_distance(v)
    } else {
        v + 1.0
    };
    let h2 = h * h;
    // At the normal boundary, x/2 can round up where J_1(x) rounds down.
    if !(h > f64::MIN_POSITIVE && h2 <= 0.5 * d) {
        return None;
    }

    // Each term is at most 1/(2k) times the previous one, so the tail after the constant is bounded
    // by exp(1/2) - 1 and the terms decrease to below roundoff.
    let (mut term, mut tail, mut k) = (1.0_f64, 0.0, 1.0);
    while term.abs() > f64::EPSILON / 4.0 {
        term *= -h2 / (k * (v + k));
        tail += term;
        k += 1.0;
    }
    // Keep v exact in 1/Γ(v+1) (DLMF 5.5.1) and split the power to avoid premature overflow.
    let r = if v.abs() <= 0.5 {
        specfun::gamma2_poly(v, None)
    } else {
        crate::rgamma(v) / v
    };
    let factor = r * (1.0 + tail);
    let j = if v < 0.0 {
        let p = h.powf(0.5 * v);
        (factor * p) * p
    } else {
        factor * h.powf(v)
    };
    Some(if reflect { neg_if_odd(v as i32, j) } else { j })
}

/// Unlike in xsf, sum the scalar J series directly at small x (DLMF 10.2.2).
fn bessel_j_small_x(v: f64, x: f64) -> Option<f64> {
    let h = 0.5 * x;
    if v.abs() < LARGE_ORDER_MIN_V {
        return bessel_j_small_order(v, h);
    }
    // For q = h^2/(v+1) <= 2 (up to rounding), the absolute sum is at most exp(q) and the
    // Euler product gives a lower bound exp(-3q) (DLMF 10.21.15; x^2/v^2 < 0.9).
    if !((LARGE_ORDER_MIN_V..=AMOS_MAX_ORDER).contains(&v) && h > 0.0 && h * h <= 2.0 * (v + 1.0)) {
        return None;
    }

    // If h^v is below the normal range, so is J: Γ(v+1) > 1 and the sum ≤ 1.
    if v * f64::from(frexp_f64(h).1) <= f64::from(f64::MIN_EXP - 1) {
        return None;
    }
    // One reciprocal and one residual correction give each quotient an O(ε^2) relative error.
    let quotient = |num: Dd, den: Dd| {
        let inv = 1.0 / den.hi;
        let t = num.hi * inv;
        let (prod, err) = two_prod(t, den.hi);
        Dd::new(t) + (((num.hi - prod) - err) + (num.lo - t * den.lo)) * inv
    };
    // Stirling: (e h / v)^v exp(-corr(v)) / √(2π v). Recover the low part of e h / v.
    let b = quotient(Dd::E * h, Dd::new(v));
    let p = b.hi.powf(v);
    if !p.is_normal() {
        return None;
    }
    let correction = (v * (b.lo / b.hi) - lgam_stirling_corr(v)).exp_m1();
    let prefactor = p / (TAU * v).sqrt();
    let z = Dd::new(-h) * h;
    let (mut term, mut sum) = (Dd::ONE, Dd::ONE);
    // At k = 37, 2^k / k! < ε^2. From k = 1 on, the terms decrease in magnitude.
    for k in 1..=37 {
        let k = f64::from(k);
        term = quotient(term * z, (Dd::new(v) + k) * k);
        if term.hi.abs() <= f64::EPSILON / 16.0 * sum.hi {
            let j = ((sum + sum * correction) * prefactor).hi;
            return j.is_normal().then_some(j);
        }
        sum = sum + term;
    }
    None
}

/// The real J domain check and overrides, with parity from DLMF 10.11.1.
fn real_bessel_j_override(v: f64, x: f64) -> Option<f64> {
    if v != v.floor() && x < 0.0 {
        Some(f64::NAN)
    } else if v != v.floor() && x == 0.0 {
        // Unlike in xsf, the right-hand limit of (x/2)^v / Γ(v + 1) at 0 (DLMF 10.2.2).
        Some(0.0_f64.powf(v) * gammasgn(v + 1.0))
    } else {
        let ax = x.abs();
        let j = bessel_j_small_x(v, ax).or_else(|| {
            // Unlike in xsf, use an asymptotic expansion where AMOS loses phase and exponent
            // accuracy.
            real_bessel_jy(v, ax).map(|(j, _)| j)
        })?;
        Some(if x < 0.0 && v % 2.0 != 0.0 { -j } else { j })
    }
}

pub(crate) fn cyl_bessel_j_f64(v: f64, x: f64) -> f64 {
    real_bessel_j_override(v, x).unwrap_or_else(|| cyl_bessel_j_amos(v, x))
}

/// Bitwise equal to two scalar calls at v and v + 1.
pub(crate) fn cyl_bessel_j_pair_f64(v: f64, x: f64) -> (f64, f64) {
    let w = v + 1.0;
    // Both mlri calls need the same fractional order and start index (no ratio search).
    let miller = |u| {
        amos::i_sequence_method(x, u) == amos::IMethod::MillerSeries
            && real_bessel_j_override(u, x).is_none()
    };
    if v >= 0.0 && w - 1.0 == v && w.floor() < x.floor() && miller(v) && miller(w) {
        let mut pair = [C64::NAN; 2];
        amos::besi(c64(0.0, -x), v, 1, 2, &mut pair, &mut 0);
        // Rotate each order by its own phase, as the scalar calls do (ZBESJ rotates by i).
        let j = |u, i: C64| real_bessel_j_result(u, x, i * amos::besj_phase(u));
        (j(v, pair[0]), j(w, pair[1]))
    } else {
        (cyl_bessel_j_f64(v, x), cyl_bessel_j_f64(w, x))
    }
}

fn cyl_bessel_j_amos(v: f64, x: f64) -> f64 {
    real_bessel_j_result(v, x, cyl_bessel_j_c64(v, c64(x, 0.0)))
}

/// Retry an exceptional real AMOS result with Cephes.
fn real_bessel_j_result(v: f64, x: f64, res: C64) -> f64 {
    // Unlike in xsf (scipy/xsf#402), also if AMOS underflowed.
    if !res.re.is_finite() || amos_underflow(res.re, v, x) {
        /* AMOS returned NaN or inf, possibly due to overflow */
        return bessel_j_cephes_or(v, x, res.re);
    }

    res.re
}

/// cephes `J_v(x)`, or `res` if cephes returns NaN.
fn bessel_j_cephes_or(v: f64, x: f64, res: f64) -> f64 {
    let j = crate::xsf::cephes::jv(v, x);
    if j.is_nan() { res } else { j }
}

pub(crate) fn cyl_bessel_y_c64(v: f64, z: C64) -> C64 {
    bessel_y_positive_axis_overflow(v, z, cyl_bessel_y_kode(v, z, 1))
}

/// Unlike in xsf, retry with the real `bessel_y` on the positive real axis, where `Y_v` and
/// `e^-|Im z| Y_v` equal the real `Y_v`.
fn bessel_y_positive_axis_overflow(v: f64, z: C64, mut y: C64) -> C64 {
    if y.re.is_infinite() && z.is_real() && z.re > 0.0 {
        y.re = cyl_bessel_y_f64(v, z.re);
    }
    y
}

// Both functions have a leading multiple of z^(-v) with opposite signs.
#[cold]
fn bessel_small_argument_overflow(v: f64, z: C64, weight: f64) -> Option<C64> {
    let m = z.linf_norm();
    let fraction = v.fract();
    let supported = matches!(fraction, 0.0 | 0.5)
        || v >= 1.0 && (0.125..=0.875).contains(&fraction)
        // For noninteger v > 1, binary64 spacing bounds the tail by 4m^2/ε ≤ 2m if m ≤ ε/2.
        || v > 1.0 && m <= f64::EPSILON / 2.0;
    if v <= 0.0 || !supported || !z.is_finite() || z.re == 0.0 || z.im == 0.0 || m > 0.125 {
        return None;
    }
    let (im, re) = (-v * z.im.atan2(z.re)).sin_cos();
    // For half-integers, the relative tails are at most exp(2|z|)-1 (K) and exp(|z|²/2)-1 (Y). For
    // integers, the Laurent and logarithmic tails (DLMF 10.8.1 and 10.31.1) are also less than 8m.
    // At fractional parts in [1/8, 7/8], every |k - v| is at least 1/8. This and
    // |sin(π*v)| ≥ sin(π/8) bound the series and connection terms
    // (DLMF 10.2.2-3, 10.25.2 and 10.27.4) by the same relative 8m when v >= 1 and |z|/2 <= 1/8.
    let clearance = re.abs().min(im.abs()) - 8.0 * m - 16.0 * f64::EPSILON * v;
    if clearance <= 0.0 {
        return None;
    }
    // Γ(v) m^(-v) / π is below either leading magnitude since r ≤ 2m.
    let log_component = crate::gammaln(v) - v * m.ln() - LN_PI + clearance.ln() + weight.abs().ln();
    (log_component > MAXLOG + 1.0).then(|| {
        let value = c64(f64::INFINITY.copysign(re), f64::INFINITY.copysign(im));
        if weight < 0.0 { -value } else { value }
    })
}

/// `(z/2)^v / Gamma(v + 1) 0F1(; v + 1; ±z^2/4)` for I and J (DLMF 10.25.2 and 10.16.9) where AMOS
/// uses `seri`, with `J_-n = (-1)^n J_n` (DLMF 10.4.1).
///
/// A subnormal result is rounded once: for an integer order up to the overflow of its
/// `Gamma(v + 1)`, the power is a product of `z 2^(k-1)` with `|z 2^(k-1)|^v <= Gamma(v + 1)`,
/// rescaled by `2^(-k v)`, so the parts that vanish on the axes and diagonals stay exactly 0.
/// Otherwise the power is scaled by `1 / eps` as in `seri`.
#[cold]
fn bessel_series_underflow<const J: bool>(v: f64, z: C64, az: f64, kode: i32) -> Option<C64> {
    const SCALE: f64 = 1.0 / f64::EPSILON;
    let order = v.abs();
    // Unlike in xsf, retry with a scaled result where `seri` falls below `exp(-elim)`.
    let damping = if kode == 1 {
        0.0
    } else if J {
        z.im.abs()
    } else {
        z.re.abs()
    };
    let half_z = 0.5 * z;
    let t = half_z * half_z;
    let sum: C64 = crate::hyp0f1(order + 1.0, Complex::from(if J { -t } else { t })).into();
    let gamma = crate::xsf::cephes::gamma(order + 1.0);
    let mut y = if order >= 1.0 && order == order.trunc() && gamma.is_finite() {
        let n = order as i32;
        let k = (gamma.log2() / order - az.log2() + 1.0).floor() as i32;
        (z.ldexp(k - 1).powi(n) * sum / gamma * (-damping).exp()).ldexp(-k * n)
    } else {
        // Keep the rounding of unscaled J. For I and scaled J, take the angle in half-turns,
        // rounded on the axes to keep them exact for any atan2. Both imaginary zeros take the upper
        // lip.
        let w = c64(z.re, z.im + 0.0);
        let arg = w.im.atan2(w.re);
        let phase = if J && kode == 1 {
            order * arg / PI
        } else if w.re == 0.0 || w.im == 0.0 {
            order * (2.0 * arg / PI).round() * 0.5
        } else {
            order * (arg / PI)
        };
        let ln = (w.ln().re - LN_2) * order - crate::gammaln(order + 1.0);
        rotate(sum, phase) * (ln - damping + SCALE.ln()).exp() / SCALE
    };
    if J && v < 0.0 {
        reflect_jy(&mut y, order);
    }
    (y.is_finite() && y != C64::ZERO).then_some(y)
}

// This margin covers arithmetic rounding and the additive terms in the bounds.
const BESSEL_Y_OVERFLOW_LOG_MARGIN: f64 = 1e-8;

/// The log of the leading factor Gamma(v) (2/x)^v / pi, for v >= 1 and 0 < x <= 1.
/// DLMF 10.9.7 with u = exp(t) bounds |Y_v(x)| by exp(x/2) times the factor plus 1 + 1/(pi v).
fn bessel_y_axis_log_leading(v: f64, x: f64) -> f64 {
    crate::gammaln(v) + v * (LN_2 - x.ln()) - LN_PI
}

/// Whether the bound above lets `Y_v(x)` overflow, for `v >= 1` and `0 < x <= 1`; false for `x > 1`
fn bessel_y_may_overflow(v: f64, x: f64) -> bool {
    x <= 1.0 && bessel_y_axis_log_leading(v, x) + 0.5 * x >= MAXLOG - BESSEL_Y_OVERFLOW_LOG_MARGIN
}

fn bessel_j_axis_rounding_is_clear(v: f64, x: f64, log_y_leading: f64, j: f64) -> bool {
    use crate::utils::next_down_nonneg as down;

    const LOG_HALF_MIN_SUBNORMAL: f64 = -1075.0 * LN_2;
    if j.is_normal() {
        return true;
    }
    // The leading terms of J and |Y| multiply to 1/(π v).
    if j == 0.0 {
        return -log_y_leading - LN_PI - v.ln()
            < LOG_HALF_MIN_SUBNORMAL - BESSEL_Y_OVERFLOW_LOG_MARGIN;
    }
    if v != v.trunc() || v >= 200.0 {
        // Only use the product at integer orders. For v >= 200 and x <= 1
        // the leading term is already below half the smallest subnormal.
        return false;
    }
    // Bound the first term in units of MIN_POSITIVE, then include the first
    // correction as a lower bound for the alternating series (DLMF 10.2.2).
    let xh = 0.5 * x;
    let (x_lo, x_hi) = (xh.next_down(), xh.next_up());
    let (mut lo, mut hi) = (1.0 / f64::MIN_POSITIVE, 1.0 / f64::MIN_POSITIVE);
    for k in 1..=v as u32 {
        let k = f64::from(k);
        lo = down(down(lo * x_lo) / k);
        hi = ((hi * x_hi).next_up() / k).next_up();
    }
    let correction = ((x * x).next_up() / (4.0 * (v + 1.0))).next_up();
    lo = down(lo * (1.0 - correction).next_down());
    let magnitude = j.abs() / f64::MIN_POSITIVE;
    lo > magnitude - 0.5 * f64::EPSILON && hi < magnitude + 0.5 * f64::EPSILON
}

/// `cyl_bessel_jy_overflow` for Y. Unlike in xsf, keep an overflow of `bessel_y_leading` at
/// positive or integer orders.
fn cyl_bessel_y_overflow(f: fn(f64, C64) -> C64, v: f64, x: f64, y: f64) -> f64 {
    if y.is_infinite()
        && (v > 0.0 || v == v.trunc())
        && bessel_y_leading(v.abs(), c64(x, 0.0)).is_some()
    {
        return y;
    }
    cyl_bessel_jy_overflow(f, v, x, y)
}

/// Unlike in xsf, `Y_v` and `e^-|Im z| Y_v` share this implementation (xsf duplicates it), with
/// `kode = 2` for exponential scaling.
fn cyl_bessel_y_kode(mut v: f64, z: C64, kode: i32) -> C64 {
    let mut sign = 1;
    let mut cy_y = C64::NAN;

    // Unlike in xsf, continue real Y to the upper lip for either imaginary zero (DLMF 10.11.2).
    if oscillatory_cutoff(-z.re, (v, 0))
        && let Some(y) = bessel_y_cut(v, z)
    {
        return y;
    }
    if v.is_nan() || z.is_nan() {
        return cy_y;
    }
    if v < 0.0 {
        v = -v;
        sign = -1;
    }

    if kode == 1 && z == C64::ZERO {
        /* overflow */
        cy_y.re = f64::NEG_INFINITY;
        cy_y.im = 0.0;
    } else {
        let ierr;
        (cy_y, ierr) = amos_y(z, v, kode);
        if overflowed_real(ierr, z) {
            /* overflow */
            cy_y.re = f64::NEG_INFINITY;
            cy_y.im = 0.0;
        }
        let failed = !(cy_y.is_finite() || jy_beyond_amos_range(v, z.re));
        if (failed || z.re < f64::MIN_POSITIVE)
            && let Some(y) = bessel_y_leading(v, z)
        {
            cy_y = y;
        }
    }

    if sign == -1 && !reflect_jy(&mut cy_y, v) {
        let (cy_j, _) = amos_j(z, v, kode);
        cy_y = rotate_jy(cy_y, cy_j, -v);
    }
    cy_y
}

/// Unlike in xsf, `Y_v(x) ~ -Γ(v) (2/x)^v / π` (DLMF 10.7.4) for `v >= 1/2` where AMOS runs
/// but is not finite, or loses precision at a subnormal `x`. Its first relative correction is
/// `x^2 / (4 (v - 1))` (DLMF 10.2.2-3), or below `x / 4` if `v < 1 + x`, so about ε/4 here.
fn bessel_y_leading(v: f64, z: C64) -> Option<C64> {
    let x = z.re;
    let small = x <= 1.0 && x * x <= f64::EPSILON * (v - 1.0).max(x);
    if !(z.is_real() && x > 0.0 && small && v >= 0.5 && v.is_finite()) {
        return None;
    }
    // (x/2)^-v = 2^v t^2 with t >= 1: x/2 can round, and x^-v can overflow before the result.
    let t = x.powf(-0.5 * v);
    let y = -(crate::xsf::cephes::gamma(v) * v.exp2() / PI * t) * t;
    Some(c64(y, 0.0))
}

/// The real Y domain check and asymptotic expansion.
fn real_bessel_y_override(v: f64, x: f64) -> Option<f64> {
    if x < 0.0 {
        return Some(f64::NAN);
    }
    // Unlike in xsf, avoid rounding the logarithm in the small-argument Hankel kernels. For h = x/2
    // and a = |v|, the corrections to the leading term (DLMF 10.2.2-3, 10.4.6) scale as h^2 and
    // h^(2a). Keep both below ε²/4 even before division by a small sine or cosine, and leave
    // negative half-integers (zero leading term) to AMOS.
    let a = v.abs();
    let h = 0.5 * x;
    if x <= f64::EPSILON && h > f64::MIN_POSITIVE && a < LARGE_ORDER_MIN_V {
        let t = h.powf(-0.5 * a);
        let c = if v < 0.0 { cephes_cospi(v) } else { 1.0 };
        if t >= (2.0 / f64::EPSILON).sqrt() && c != 0.0 {
            return Some((-c * crate::xsf::cephes::gamma(a) / PI * t) * t);
        }
    }
    // Unlike in xsf, avoid cancellation in Cephes's reflection near integer orders.
    real_bessel_jy(v, x).map(|(_, y)| y)
}

pub(crate) fn cyl_bessel_y_f64(v: f64, x: f64) -> f64 {
    if let Some(y) = real_bessel_y_override(v, x) {
        return y;
    }

    // Unlike in xsf, apply the shared overflow recovery once, to the raw result.
    let res = cyl_bessel_y_kode(v, c64(x, 0.0), 1);
    if res.re.is_nan() {
        crate::xsf::cephes::yv(v, x)
    } else {
        cyl_bessel_y_overflow(|v, z| cyl_bessel_y_kode(v, z, 1), v, x, res.re)
    }
}

// Bessel J

/// Bessel function of the first kind, $J_v(z)$
///
/// Corresponds to [`scipy.special.jv`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.jv.html
///
/// # Definition
///
/// $$
/// J_v(z) = \left(\frac{z}{2}\right)^v \sum_{k=0}^\infty \frac{(-z^2/4)^k}{k! \Gamma(v + k + 1)},
/// $$
///
/// where $v$ is real and $(z/2)^v$ is the principal branch [^DLMF].
///
/// - Returns `NaN` for `f64` $z < 0$ if $v$ is not an integer.
///
/// # See also
/// - [`bessel_j0`]: faster version of $J_0$ for real argument
/// - [`bessel_j1`]: faster version of $J_1$ for real argument
/// - [`bessel_je`]: $J_v$ without the leading exponential factor
/// - [`bessel_j_prime`](crate::bessel_j_prime): derivative $J_v\'(z)$
/// - [`sph_bessel_j`](crate::sph_bessel_j): spherical Bessel function $j_n(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.2.E2>.
#[doc(alias = "jv", alias = "cyl_bessel_j")]
#[must_use]
#[inline]
pub fn bessel_j<T: BesselArg>(v: f64, z: T) -> T {
    z.bessel_j(v)
}

/// Bessel function of the first kind of order 0, $J_0(x)$
///
/// Corresponds to [`scipy.special.j0`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.j0.html
///
/// # Definition
///
/// $J_0(x)$; see [`bessel_j`].
///
/// # See also
/// - [`bessel_j`]: Bessel function $J_v(z)$ of real order and complex argument
/// - [`sph_bessel_j`](crate::sph_bessel_j): spherical Bessel function $j_n(x)$
#[doc(alias = "j0", alias = "cyl_bessel_j0")]
#[must_use]
#[inline]
pub fn bessel_j0(x: f64) -> f64 {
    crate::xsf::cephes::j0(x)
}

/// Bessel function of the first kind of order 1, $J_1(x)$
///
/// Corresponds to [`scipy.special.j1`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.j1.html
///
/// # Definition
///
/// $J_1(x)$; see [`bessel_j`].
///
/// # See also
/// - [`bessel_j`]: Bessel function $J_v(z)$ of real order and complex argument
/// - [`sph_bessel_j`](crate::sph_bessel_j): spherical Bessel function $j_n(x)$
#[doc(alias = "j1", alias = "cyl_bessel_j1")]
#[must_use]
#[inline]
pub fn bessel_j1(x: f64) -> f64 {
    crate::xsf::cephes::j1(x)
}

/// Exponentially scaled Bessel function of the first kind, $e^{-\abs{\mathrm{Im}(z)}} J_v(z)$
///
/// Corresponds to [`scipy.special.jve`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.jve.html
///
/// # Definition
///
/// $$
/// e^{-\abs{\mathrm{Im}(z)}} J_v(z),
/// $$
///
/// where $J_v$ is the Bessel function of the first kind ([`bessel_j`]) [^DLMF].
///
/// - Returns `NaN` for `f64` $z < 0$ if $v$ is not an integer.
///
/// # See also
/// - [`bessel_j`]: Bessel function $J_v(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.2.E2>.
#[doc(alias = "jve", alias = "cyl_bessel_je")]
#[must_use]
#[inline]
pub fn bessel_je<T: BesselArg>(v: f64, z: T) -> T {
    z.bessel_je(v)
}

// Bessel Y (Neumann)

/// Bessel function of the second kind of order 0, $Y_0(x)$
///
/// Corresponds to [`scipy.special.y0`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.y0.html
///
/// # Definition
///
/// $Y_0(x)$; see [`bessel_y`].
///
/// - Returns $-\infty$ for $x = 0$ and `NaN` for $x < 0$.
///
/// # See also
/// - [`bessel_y`]: Bessel function $Y_v(z)$ of real order and complex argument
/// - [`sph_bessel_y`](crate::sph_bessel_y): spherical Bessel function $y_n(x)$
#[doc(alias = "y0", alias = "cyl_bessel_y0", alias = "cyl_neumann_0")]
#[must_use]
#[inline]
pub fn bessel_y0(x: f64) -> f64 {
    crate::xsf::cephes::y0(x)
}

/// Bessel function of the second kind of order 1, $Y_1(x)$
///
/// Corresponds to [`scipy.special.y1`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.y1.html
///
/// # Definition
///
/// $Y_1(x)$; see [`bessel_y`].
///
/// - Returns $-\infty$ for $x = 0$ and `NaN` for $x < 0$.
///
/// # See also
/// - [`bessel_y`]: Bessel function $Y_v(z)$ of real order and complex argument
/// - [`sph_bessel_y`](crate::sph_bessel_y): spherical Bessel function $y_n(x)$
#[doc(alias = "y1", alias = "cyl_bessel_y1", alias = "cyl_neumann_1")]
#[must_use]
#[inline]
pub fn bessel_y1(x: f64) -> f64 {
    crate::xsf::cephes::y1(x)
}

/// Bessel function of the second kind, $Y_v(z)$
///
/// Corresponds to [`scipy.special.yv`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.yv.html
///
/// # Definition
///
/// $$
/// Y_v(z) = \frac{J_v(z) \cos(v \pi) - J_{-v}(z)}{\sin(v \pi)},
/// $$
///
/// where $J_v$ is the Bessel function of the first kind ([`bessel_j`]), with the limit for integer
/// $v$ [^DLMF].
///
/// - Returns `NaN` for `f64` $z < 0$.
///
/// # See also
/// - [`bessel_y0`]: faster version of $Y_0$ for real argument
/// - [`bessel_y1`]: faster version of $Y_1$ for real argument
/// - [`bessel_ye`]: $Y_v$ without the leading exponential factor
/// - [`bessel_y_prime`](crate::bessel_y_prime): derivative $Y_v\'(z)$
/// - [`sph_bessel_y`](crate::sph_bessel_y): spherical Bessel function $y_n(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.2.E3>.
#[doc(alias = "yv", alias = "cyl_neumann", alias = "cyl_bessel_y")]
#[must_use]
#[inline]
pub fn bessel_y<T: BesselArg>(v: f64, z: T) -> T {
    z.bessel_y(v)
}

/// Exponentially scaled Bessel function of the second kind, $e^{-\abs{\mathrm{Im}(z)}} Y_v(z)$
///
/// Corresponds to [`scipy.special.yve`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.yve.html
///
/// # Definition
///
/// $$
/// e^{-\abs{\mathrm{Im}(z)}} Y_v(z),
/// $$
///
/// where $Y_v$ is the Bessel function of the second kind ([`bessel_y`]) [^DLMF].
///
/// - Returns `NaN` for `f64` $z < 0$.
///
/// # See also
/// - [`bessel_y`]: Bessel function $Y_v(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.2.E3>.
#[doc(alias = "yve", alias = "cyl_neumann_e", alias = "cyl_bessel_ye")]
#[must_use]
#[inline]
pub fn bessel_ye<T: BesselArg>(v: f64, z: T) -> T {
    z.bessel_ye(v)
}

// Bessel I

/// Modified Bessel function of the first kind of order 0, $I_0(x)$
///
/// Corresponds to [`scipy.special.i0`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.i0.html
///
/// # Definition
///
/// $I_0(x)$; see [`bessel_i`].
///
/// # See also
/// - [`bessel_i`]: modified Bessel function $I_v(z)$ of real order and complex argument
/// - [`bessel_i0e`]: exponentially scaled $I_0$
/// - [`sph_bessel_i`](crate::sph_bessel_i): spherical modified Bessel function $i_n(x)$
#[doc(alias = "i0", alias = "cyl_bessel_i0")]
#[must_use]
#[inline]
pub fn bessel_i0(x: f64) -> f64 {
    crate::xsf::cephes::i0(x)
}

/// Exponentially scaled modified Bessel function of the first kind of order 0, $e^{-|x|} I_0(x)$
///
/// Corresponds to [`scipy.special.i0e`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.i0e.html
///
/// # Definition
///
/// $e^{-\abs{x}} I_0(x)$; see [`bessel_i`].
///
/// # See also
/// - [`bessel_i0`]: modified Bessel function $I_0(x)$
/// - [`bessel_ie`]: exponentially scaled $I_v(z)$
#[doc(alias = "i0e", alias = "cyl_bessel_i0e")]
#[must_use]
#[inline]
pub fn bessel_i0e(x: f64) -> f64 {
    crate::xsf::cephes::i0e(x)
}

/// Modified Bessel function of the first kind of order 1, $I_1(x)$
///
/// Corresponds to [`scipy.special.i1`][i1].
///
/// [i1]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.i1.html
///
/// # Definition
///
/// $I_1(x)$; see [`bessel_i`].
///
/// # See also
/// - [`bessel_i`]: modified Bessel function $I_v(z)$ of real order and complex argument
/// - [`bessel_i1e`]: exponentially scaled $I_1$
/// - [`sph_bessel_i`](crate::sph_bessel_i): spherical modified Bessel function $i_n(x)$
#[doc(alias = "i1", alias = "cyl_bessel_i1")]
#[must_use]
#[inline]
pub fn bessel_i1(x: f64) -> f64 {
    crate::xsf::cephes::i1(x)
}

/// Exponentially scaled modified Bessel function of the first kind of order 1, $e^{-|x|} I_1(x)$
///
/// Corresponds to [`scipy.special.i1e`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.i1e.html
///
/// # Definition
///
/// $e^{-\abs{x}} I_1(x)$; see [`bessel_i`].
///
/// # See also
/// - [`bessel_i1`]: modified Bessel function $I_1(x)$
/// - [`bessel_ie`]: exponentially scaled $I_v(z)$
#[doc(alias = "i1e", alias = "cyl_bessel_i1e")]
#[must_use]
#[inline]
pub fn bessel_i1e(x: f64) -> f64 {
    crate::xsf::cephes::i1e(x)
}

/// Modified Bessel function of the first kind, $I_v(z)$
///
/// Corresponds to [`scipy.special.iv`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.iv.html
///
/// # Definition
///
/// $$
/// I_v(z) = \left(\frac{z}{2}\right)^v \sum_{k=0}^\infty \frac{(z^2/4)^k}{k! \Gamma(v + k + 1)},
/// $$
///
/// where $v$ is real and $(z/2)^v$ is the principal branch [^DLMF].
///
/// - Returns `NaN` for `f64` $z < 0$ if $v$ is not an integer.
/// - Near overflow, also well below `f64::MAX`, a part of a complex result can be infinite, NaN or
///   0 although it is finite and nonzero. [`scipy.special.iv`][scipy] has the same cases, and
///   more. The scaled [`bessel_ie`] avoids most of them.
///
/// # See also
/// - [`bessel_i0`]: faster version of $I_0$ for real argument
/// - [`bessel_i1`]: faster version of $I_1$ for real argument
/// - [`bessel_ie`]: $I_v$ without the leading exponential factor
/// - [`bessel_i_prime`](crate::bessel_i_prime): derivative $I_v\'(z)$
/// - [`sph_bessel_i`](crate::sph_bessel_i): spherical modified Bessel function $i_n(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.25.E2>.
#[doc(alias = "iv", alias = "cyl_bessel_i")]
#[must_use]
#[inline]
pub fn bessel_i<T: BesselArg>(v: f64, z: T) -> T {
    z.bessel_i(v)
}

/// Logarithm of the modified Bessel function of the first kind, $\ln I_v(x)$
///
/// # Definition
///
/// $$
/// \ln I_v(x),
/// $$
///
/// where $I_v$ is the modified Bessel function of the first kind ([`bessel_i`]) [^DLMF].
///
/// - Returns `NaN` where $I_v(x)$ is negative or not real, and $-\infty$ where it is zero.
/// - Returns `NaN` for infinite $v$.
///
/// # See also
/// - [`bessel_i`]: modified Bessel function of the first kind, $I_v(z)$
/// - [`bessel_ie`]: $I_v$ without the leading exponential factor
/// - [`bessel_k_ln`]: logarithm of $K_v(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.25.E2>.
#[must_use]
pub fn bessel_i_ln(mut v: f64, x: f64) -> f64 {
    if !v.is_finite() || x.is_nan() || (x < 0.0 && v % 2.0 != 0.0) {
        return f64::NAN;
    }
    let x = x.abs();
    if is_neg_int(v) {
        v = -v;
    }
    if x.is_infinite() {
        return x;
    }
    if x == 0.0 {
        return if v == 0.0 {
            0.0
        } else if v > 0.0 {
            f64::NEG_INFINITY
        } else if cephes_sinpi(-v) > 0.0 {
            f64::INFINITY
        } else {
            f64::NAN
        };
    }

    if v.abs() >= 50.0 {
        bessel_i_ln_debye(v, x)
    } else if x < 64.0 && (v < 0.0 || x < (2.0 * v).max(8.0)) {
        bessel_i_ln_series(v, x)
    } else if x <= AMOS_MAX_ORDER {
        cyl_bessel_ie_f64(v, x).ln() + x
    } else {
        // DLMF 10.40.1. The O(v^2/x) correction is below an ulp of the log.
        x - (Dd::LN_SQRT_TAU.hi + 0.5 * x.ln())
    }
}

/// Exponentially scaled modified Bessel function of the first kind,
/// $e^{-\abs{\mathrm{Re}(z)}} I_v(z)$
///
/// Corresponds to [`scipy.special.ive`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ive.html
///
/// # Definition
///
/// $$
/// e^{-\abs{\mathrm{Re}(z)}} I_v(z),
/// $$
///
/// where $I_v$ is the modified Bessel function of the first kind ([`bessel_i`]) [^DLMF].
///
/// - Returns `NaN` for `f64` $z < 0$ if $v$ is not an integer.
///
/// # See also
/// - [`bessel_i`]: modified Bessel function $I_v(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.25.E2>.
#[doc(alias = "ive", alias = "cyl_bessel_ie")]
#[must_use]
#[inline]
pub fn bessel_ie<T: BesselArg>(v: f64, z: T) -> T {
    z.bessel_ie(v)
}

// Bessel K

/// Modified Bessel function of the second kind of order 0, $K_0(x)$
///
/// Corresponds to [`scipy.special.k0`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.k0.html
///
/// # Definition
///
/// $K_0(x)$; see [`bessel_k`].
///
/// - Returns $+\infty$ for $x = 0$ and `NaN` for $x < 0$.
///
/// # See also
/// - [`bessel_k`]: modified Bessel function $K_v(z)$ of real order and complex argument
/// - [`bessel_k0e`]: exponentially scaled $K_0$
/// - [`sph_bessel_k`](crate::sph_bessel_k): spherical modified Bessel function $k_n(x)$
#[doc(alias = "k0", alias = "cyl_bessel_k0")]
#[must_use]
#[inline]
pub fn bessel_k0(x: f64) -> f64 {
    crate::xsf::cephes::k0(x)
}

/// Exponentially scaled modified Bessel function of the second kind of order 0, $e^x K_0(x)$
///
/// Corresponds to [`scipy.special.k0e`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.k0e.html
///
/// # Definition
///
/// $e^x K_0(x)$; see [`bessel_k`].
///
/// - Returns $+\infty$ for $x = 0$ and `NaN` for $x < 0$.
///
/// # See also
/// - [`bessel_k0`]: modified Bessel function $K_0(x)$
/// - [`bessel_ke`]: exponentially scaled $K_v(z)$
#[doc(alias = "k0e", alias = "cyl_bessel_k0e")]
#[must_use]
#[inline]
pub fn bessel_k0e(x: f64) -> f64 {
    crate::xsf::cephes::k0e(x)
}

/// Modified Bessel function of the second kind of order 1, $K_1(x)$
///
/// Corresponds to [`scipy.special.k1`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.k1.html
///
/// # Definition
///
/// $K_1(x)$; see [`bessel_k`].
///
/// - Returns $+\infty$ for $x = 0$ and `NaN` for $x < 0$.
///
/// # See also
/// - [`bessel_k`]: modified Bessel function $K_v(z)$ of real order and complex argument
/// - [`bessel_k1e`]: exponentially scaled $K_1$
/// - [`sph_bessel_k`](crate::sph_bessel_k): spherical modified Bessel function $k_n(x)$
#[doc(alias = "k1", alias = "cyl_bessel_k1")]
#[must_use]
#[inline]
pub fn bessel_k1(x: f64) -> f64 {
    crate::xsf::cephes::k1(x)
}

/// Exponentially scaled modified Bessel function of the second kind of order 1, $e^x K_1(x)$
///
/// Corresponds to [`scipy.special.k1e`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.k1e.html
///
/// # Definition
///
/// $e^x K_1(x)$; see [`bessel_k`].
///
/// - Returns $+\infty$ for $x = 0$ and `NaN` for $x < 0$.
///
/// # See also
/// - [`bessel_k1`]: modified Bessel function $K_1(x)$
/// - [`bessel_ke`]: exponentially scaled $K_v(z)$
#[doc(alias = "k1e", alias = "cyl_bessel_k1e")]
#[must_use]
#[inline]
pub fn bessel_k1e(x: f64) -> f64 {
    crate::xsf::cephes::k1e(x)
}

/// Modified Bessel function of the second kind, $K_v(z)$
///
/// Corresponds to [`scipy.special.kv`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.kv.html
///
/// # Definition
///
/// $$
/// K_v(z) = \frac{\pi}{2} \frac{I_{-v}(z) - I_v(z)}{\sin(v \pi)},
/// $$
///
/// where $I_v$ is the modified Bessel function of the first kind ([`bessel_i`]), with the limit for
/// integer $v$ [^DLMF].
///
/// - Returns $+\infty$ for `f64` $z = 0$ and `NaN` for `f64` $z < 0$.
///
/// # See also
/// - [`bessel_k0`]: faster version of $K_0$ for real argument
/// - [`bessel_k1`]: faster version of $K_1$ for real argument
/// - [`bessel_ke`]: $K_v$ without the leading exponential factor
/// - [`bessel_k_prime`](crate::bessel_k_prime): derivative $K_v\'(z)$
/// - [`sph_bessel_k`](crate::sph_bessel_k): spherical modified Bessel function $k_n(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.27.E4>.
#[doc(alias = "kv", alias = "cyl_bessel_k")]
#[must_use]
#[inline]
pub fn bessel_k<T: BesselArg>(v: f64, z: T) -> T {
    z.bessel_k(v)
}

/// Logarithm of the modified Bessel function of the second kind, $\ln K_v(x)$
///
/// # Definition
///
/// $$
/// \ln K_v(x),
/// $$
///
/// where $K_v$ is the modified Bessel function of the second kind ([`bessel_k`]) [^DLMF].
///
/// - Returns $+\infty$ for $x = 0$, and `NaN` for $x < 0$ or infinite $v$.
///
/// # See also
/// - [`bessel_k`]: modified Bessel function of the second kind, $K_v(z)$
/// - [`bessel_ke`]: $K_v$ with the leading exponential factor removed
/// - [`bessel_i_ln`]: logarithm of $I_v(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.27.E4>.
#[must_use]
pub fn bessel_k_ln(v: f64, x: f64) -> f64 {
    if !v.is_finite() || x.is_nan() || x < 0.0 {
        return f64::NAN;
    }
    if x == 0.0 {
        return f64::INFINITY;
    }
    if x == f64::INFINITY {
        return f64::NEG_INFINITY;
    }

    let v = v.abs();
    if v >= 32.0 {
        return bessel_k_ln_debye(v, x);
    }
    if x > AMOS_MAX_ORDER {
        // DLMF 10.40.2.
        return -x + 0.5 * (LN_PI - LN_2 - x.ln());
    }
    let ke = bessel_ke(v, x);
    if !ke.is_normal() {
        // DLMF 10.30.2.
        return v * (LN_2 - x.ln()) + (lgam(v) - LN_2);
    }
    let log_k = ke.ln() - x;
    // AMOS switches at x = 2 and uses a closed form at v = 0.5.
    // The empirical x floor also bounds the trapezoid iterations.
    if x >= 1e-7 && (-10.0..13.0).contains(&log_k) && v != 0.5 && (v >= 2.0 || x <= 2.0) {
        bessel_k_ln_integral(v, x)
    } else {
        log_k
    }
}

/// Exponentially scaled modified Bessel function of the second kind, $e^z K_v(z)$
///
/// Corresponds to [`scipy.special.kve`][kve].
///
/// [kve]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.kve.html
///
/// # Definition
///
/// $$
/// e^z K_v(z),
/// $$
///
/// where $K_v$ is the modified Bessel function of the second kind ([`bessel_k`]) [^DLMF].
///
/// - Returns $+\infty$ for `f64` $z = 0$ and `NaN` for `f64` $z < 0$.
///
/// # See also
/// - [`bessel_k`]: modified Bessel function $K_v(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.27.E4>.
#[doc(alias = "kve", alias = "cyl_bessel_ke")]
#[must_use]
#[inline]
pub fn bessel_ke<T: BesselArg>(v: f64, z: T) -> T {
    z.bessel_ke(v)
}

// Zeros

/// Above this order, `f64::EPSILON` times the zeros (which exceed `v`) exceeds the absolute Newton
/// tolerance `1e-11` of `jyzo`.
const JYZO_MAX_ORDER: f64 = 1e-11 / f64::EPSILON;

fn bessel_zeros_u32<const N: usize>(v: u32) -> [[f64; N]; 4] {
    // Like in SciPy (where `nt` must be positive), `jyzo` isn't called for `N == 0`, since it
    // writes at least 1 zero.
    //
    // Unlike in SciPy, the same is done for large `v`, where its iterations may not converge.
    if N > 0 && f64::from(v) <= JYZO_MAX_ORDER {
        let mut zeros = [[f64::NAN; N]; 4];
        let [j, jp, y, yp] = &mut zeros;
        specfun::jyzo(v.try_into().unwrap(), N.try_into().unwrap(), j, jp, y, yp);
        if !zeros.as_flattened().iter().any(|z| z.is_nan()) {
            return zeros;
        }
    }
    // Unlike in xsf, fall back to the real-order zeros, e.g. where the backward recurrence in
    // `jynbh` overflows.
    bessel_zeros_f64(f64::from(v))
}

// Keep Newton iterates inside the bracket for this particular zero.
fn polish_bessel_zero(
    (mut lo, mut hi): (f64, f64),
    positive: bool,
    evaluate: impl Fn(f64) -> (f64, f64),
) -> f64 {
    // The geometric midpoint also works for the first J' zero, which scales as √v.
    let mut x = lo.sqrt() * hi.sqrt();
    // Allow a full f64 mantissa's worth of bisections.
    for _ in 0..64 {
        let (f, df) = evaluate(x);
        if !f.is_finite() {
            break;
        }
        if f == 0.0 {
            return x;
        }
        let step = f / df;
        if step.abs() <= f64::EPSILON * x {
            return (x - step).clamp(lo, hi);
        }
        if f.is_sign_positive() == positive {
            lo = x;
        } else {
            hi = x;
        }
        let next = x - step;
        let next = if lo < next && next < hi {
            next
        } else {
            lo.midpoint(hi)
        };
        if next == x {
            return x;
        }
        x = next;
    }
    f64::NAN
}

fn bessel_zeros_f64<const N: usize>(v: f64) -> [[f64; N]; 4] {
    let mut zeros = [[f64::NAN; N]; 4];
    // At 2^53 and above, the recurrence cannot evaluate the adjacent order v + 1.
    if N == 0 || !v.is_finite() || v < 0.0 || v >= 2.0 / f64::EPSILON {
        return zeros;
    }

    let pairs = |f: fn(f64, f64) -> f64, x, derivative| {
        let z = f(v, x);
        let r = v / x;
        // DLMF 10.6.2 and Bessel's equation (10.2.1).
        let dz = r * z - f(v + 1.0, x);
        if derivative {
            (dz, -(1.0 - r) * (1.0 + r) * z - dz / x)
        } else {
            (z, dz)
        }
    };
    // Both first zeros exceed max(v, 1/2), by DLMF 10.21.3 and 10.21(iv).
    let mut prev = v.max(0.5);
    let mut scan = prev;
    let min_stride = PI * FRAC_1_SQRT_2;
    let max_stride = min_stride + v.cbrt();
    let skip = usize::from(v == 0.0); // Exclude the zero of J'_0 at the origin.
    for k in 0..N + skip {
        let positive = k % 2 == 0;
        // For x >= 2v the potential is at least 3/4, so a zero and the next scan point fit in TAU.
        let limit = scan.max(2.0 * v) + TAU;
        let j = loop {
            let lo = scan;
            // The potential of √x J_v(x) is at most 2 and increases for v ≥ 1/2.
            // Its value at the far end of the longest step permits wider steps near x = v.
            let horizon = scan + max_stride;
            let r = v / horizon;
            let q = (1.0 - r) * (1.0 + r) + (0.5 / horizon).powi(2);
            scan += (FRAC_PI_2 / q.sqrt()).clamp(min_stride, max_stride);
            let value = bessel_j(v, scan);
            if scan > limit || !value.is_finite() {
                return zeros;
            }
            if value == 0.0 {
                break scan;
            }
            if value.is_sign_positive() != positive {
                break polish_bessel_zero((lo, scan), positive, |x| pairs(bessel_j, x, false));
            }
        };
        if !j.is_finite() {
            break;
        }

        // DLMF 10.21.3 orders the zeros as j' < y < y' < j in each interval.
        if let Some(i) = k.checked_sub(skip) {
            let lo = if k == 0 { v } else { prev };
            zeros[1][i] = polish_bessel_zero((lo, j), positive, |x| pairs(bessel_j, x, true));
        }
        if k < N {
            let y = polish_bessel_zero((prev, j), !positive, |x| pairs(bessel_y, x, false));
            let yp = polish_bessel_zero((y, j), positive, |x| pairs(bessel_y, x, true));
            zeros[0][k] = j;
            zeros[2][k] = y;
            zeros[3][k] = yp;
        }
        prev = j;
    }
    zeros
}

/// Order type for [`bessel_zeros`].
pub trait BesselZerosOrder: crate::sealed::Sealed {
    /// Evaluates [`bessel_zeros`] for this order.
    fn bessel_zeros<const N: usize>(self) -> [[f64; N]; 4];
}

impl BesselZerosOrder for u32 {
    #[inline]
    fn bessel_zeros<const N: usize>(self) -> [[f64; N]; 4] {
        assert!(N <= 1200, "N must be at most 1200");
        bessel_zeros_u32(self)
    }
}

// Unlike in xsf, `bessel_zeros` also accepts real orders.
impl BesselZerosOrder for f64 {
    #[inline]
    fn bessel_zeros<const N: usize>(self) -> [[f64; N]; 4] {
        assert!(N <= 1200, "N must be at most 1200");
        bessel_zeros_f64(self)
    }
}

/// First `N` positive zeros of $J_v(x)$, $J_v\'(x)$, $Y_v(x)$, and $Y_v\'(x)$
///
/// # Definition
///
/// $$
/// J_v(j_{v,k}) = 0, \quad J_v\'(j\'\_{v,k}) = 0, \quad
/// Y_v(y_{v,k}) = 0, \quad Y_v\'(y\'\_{v,k}) = 0 \qquad (k = 1, \dots, N),
/// $$
///
/// returning one function per row in ascending order [^DLMF].
///
/// - The zero of $J_0\'(x)$ at $x = 0$ is not included.
/// - Zeros that cannot be computed are `NaN`, as are all zeros for negative or non-finite $v$.
///
/// # Types
/// - `v`: either [`u32`] for integer order or [`f64`] for real order
///
/// # Panics
/// - if `N` is greater than 1200
///
/// # See also
/// - [`bessel_j_jprime_zeros`]: first zeros of all $J_n(x)$ and $J_n\'(x)$, merged
/// - [`bessel_j`]: Bessel function $J_v(z)$
/// - [`bessel_y`]: Bessel function $Y_v(z)$
/// - [`scipy.special.jnyn_zeros`][scipy]: Corresponding function in SciPy for integer order
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.jnyn_zeros.html
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.21.i>.
#[doc(alias = "jnyn_zeros")]
#[must_use]
#[inline]
pub fn bessel_zeros<const N: usize>(v: impl BesselZerosOrder) -> [[f64; N]; 4] {
    v.bessel_zeros()
}

/// The first `N` real or complex zeros of `Y0`, `Y1` (`kf = 1`) or `Y1'` (`kf = 2`), and the
/// values of `Y1`, `Y0` or `Y1` there
fn cyzo<const N: usize>(kf: i32, complex: bool) -> [[Complex<f64>; N]; 2] {
    let (mut zo, mut zv) = ([C64::ZERO; N], [C64::ZERO; N]);
    specfun::cyzo(kf, (!complex).into(), &mut zo, &mut zv);
    [zo.map(Into::into), zv.map(Into::into)]
}

/// First `N` zeros $z_k$ of $Y_0(z)$ and corresponding values $Y_1(z_k)$
///
/// Corresponds to [`scipy.special.y0_zeros`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.y0_zeros.html
///
/// # Definition
///
/// $$
/// Y_0(z_k) = 0, \qquad Y_1(z_k) = -Y_0\'(z_k) \qquad (k = 1, \dots, N),
/// $$
///
/// for the real positive zeros (`complex = false`) or the complex zeros in the second quadrant
/// (`complex = true`) [^DLMF].
///
/// # Returns
/// - The real zeros $z_k > 0$ if `complex` is `false`, else the complex zeros with
///   $\mathrm{Re}\\, z_k < 0$ and $\mathrm{Im}\\, z_k > 0$ (their conjugates are zeros as well)
/// - The values $Y_1(z_k) = -Y_0\'(z_k)$ (the SciPy docs call them $Y_0\'(z_k)$)
///
/// # See also
/// - [`bessel_y1_zeros`]: zeros of $Y_1(z)$
/// - [`bessel_y1_prime_zeros`]: zeros of $Y_1\'(z)$
/// - [`bessel_zeros`]: real zeros of $J_v(x)$, $J_v\'(x)$, $Y_v(x)$, and $Y_v\'(x)$
/// - [`bessel_y0`]: Bessel function $Y_0(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.21>.
#[doc(alias = "y0_zeros", alias = "cyzo")]
#[must_use]
#[inline]
pub fn bessel_y0_zeros<const N: usize>(complex: bool) -> [[Complex<f64>; N]; 2] {
    cyzo(0, complex)
}

/// First `N` zeros $z_k$ of $Y_1(z)$ and corresponding values $Y_1\'(z_k)$
///
/// Corresponds to [`scipy.special.y1_zeros`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.y1_zeros.html
///
/// # Definition
///
/// $$
/// Y_1(z_k) = 0, \qquad Y_1\'(z_k) = Y_0(z_k) \qquad (k = 1, \dots, N),
/// $$
///
/// for the real positive zeros (`complex = false`) or the complex zeros in the second quadrant
/// (`complex = true`) [^DLMF].
///
/// # Returns
/// - The real zeros $z_k > 0$ if `complex` is `false`, else the complex zeros with
///   $\mathrm{Re}\\, z_k < 0$ and $\mathrm{Im}\\, z_k > 0$ (their conjugates are zeros as well)
/// - The values $Y_1\'(z_k) = Y_0(z_k)$
///
/// # See also
/// - [`bessel_y0_zeros`]: zeros of $Y_0(z)$
/// - [`bessel_y1_prime_zeros`]: zeros of $Y_1\'(z)$
/// - [`bessel_zeros`]: real zeros of $J_v(x)$, $J_v\'(x)$, $Y_v(x)$, and $Y_v\'(x)$
/// - [`bessel_y1`]: Bessel function $Y_1(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.21>.
#[doc(alias = "y1_zeros", alias = "cyzo")]
#[must_use]
#[inline]
pub fn bessel_y1_zeros<const N: usize>(complex: bool) -> [[Complex<f64>; N]; 2] {
    cyzo(1, complex)
}

/// First `N` zeros $z_k$ of $Y_1\'(z)$ and corresponding values $Y_1(z_k)$
///
/// Corresponds to [`scipy.special.y1p_zeros`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.y1p_zeros.html
///
/// # Definition
///
/// $$
/// Y_1\'(z_k) = 0 \qquad (k = 1, \dots, N),
/// $$
///
/// together with the values $Y_1(z_k)$, for the real positive zeros (`complex = false`) or the
/// complex zeros in the upper half-plane (`complex = true`) [^DLMF].
///
/// # Returns
/// - The real zeros $z_k > 0$ if `complex` is `false`, else the complex zeros with
///   $\mathrm{Im}\\, z_k > 0$, all but the first with $\mathrm{Re}\\, z_k < 0$ (their conjugates
///   are zeros as well)
/// - The values $Y_1(z_k)$
///
/// # See also
/// - [`bessel_y0_zeros`]: zeros of $Y_0(z)$
/// - [`bessel_y1_zeros`]: zeros of $Y_1(z)$
/// - [`bessel_zeros`]: real zeros of $J_v(x)$, $J_v\'(x)$, $Y_v(x)$, and $Y_v\'(x)$
/// - [`bessel_y_prime`](crate::bessel_y_prime): derivatives of $Y_v(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.21>.
#[doc(alias = "y1p_zeros", alias = "cyzo")]
#[must_use]
#[inline]
pub fn bessel_y1_prime_zeros<const N: usize>(complex: bool) -> [[Complex<f64>; N]; 2] {
    cyzo(2, complex)
}

/// First `N` zeros of all $J_n(x)$ and $J_n\'(x)$ with integer $n \ge 0$, in ascending order
///
/// Corresponds to [`scipy.special.jnjnp_zeros`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.jnjnp_zeros.html
///
/// # Definition
///
/// $$
/// J_{n_l}(x_l) = 0 \quad \text{or} \quad J_{n_l}\'(x_l) = 0 \qquad (l = 1, \dots, N),
/// $$
///
/// merged across all integer orders $n \ge 0$ in ascending order $0 = x_1 < x_2 \le \dots \le x_N$
/// [^DLMF].
///
/// # Returns
/// - The zeros $x_l$, starting with $x_1 = 0$ (of $J_0\'(x)$)
/// - The orders $n_l$
/// - The serial numbers $m_l$ of the zeros $x_l$ of $J_{n_l}(x)$ or $J_{n_l}\'(x)$ (from 0 for
///   $J_0\'(x)$, so that $x_1 = 0$ has $m_1 = 0$, and from 1 otherwise)
/// - Whether $x_l$ is a zero of $J_{n_l}\'(x)$ (`true`) or of $J_{n_l}(x)$ (`false`)
///
/// # Panics
/// - if `N` is greater than 1200
///
/// # See also
/// - [`bessel_zeros`]: zeros of $J_v(x)$, $J_v\'(x)$, $Y_v(x)$, and $Y_v\'(x)$ for a given $v$
/// - [`bessel_j`]: Bessel function $J_v(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.21.i>.
#[doc(alias = "jnjnp_zeros", alias = "jdzo")]
#[must_use]
pub fn bessel_j_jprime_zeros<const N: usize>() -> ([f64; N], [u32; N], [u32; N], [bool; N]) {
    assert!(N <= 1200, "N must be at most 1200");

    // `jdzo` computes at most `N + 24` zeros (for `N <= 1200`), into the 1-based `zo`
    let len = N + 25;
    let (mut zo, mut n, mut m, mut p) =
        (vec![0.0; len], vec![0; len], vec![0; len], vec![false; len]);
    specfun::jdzo(N as i32, &mut zo, &mut n, &mut m, &mut p);
    (
        array::from_fn(|l| zo[l + 1]),
        array::from_fn(|l| n[l]),
        array::from_fn(|l| m[l]),
        array::from_fn(|l| p[l]),
    )
}

// Hankel 1

/// Hankel function of the first kind, $H_v^{(1)}(z)$
///
/// Corresponds to [`scipy.special.hankel1`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.hankel1.html
///
/// # Definition
///
/// $$
/// H_v^{(1)}(z) = J_v(z) + i Y_v(z),
/// $$
///
/// where $J_v$ and $Y_v$ are the Bessel functions of the first and second kind ([`bessel_j`],
/// [`bessel_y`]) [^DLMF].
///
/// # See also
/// - [`hankel_1e`]: $H_v^{(1)}$ without the leading exponential factor
/// - [`hankel_1_prime`](crate::hankel_1_prime): $n$th derivative, ${d^n\over dz^n}H_v^{(1)}(z)$
/// - [`hankel_2`]: Hankel function of the second kind $H_v^{(2)}(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.4.E3>.
#[doc(alias = "h1v", alias = "hankel1", alias = "cyl_hankel_1")]
#[must_use]
#[inline]
pub fn hankel_1<T: BesselArg>(v: f64, z: T) -> Complex<f64> {
    let z: Complex<f64> = z.into();
    z.via(|z| cyl_hankel_unscaled_c64(v, z, 1))
}

/// Exponentially scaled Hankel function of the first kind, $e^{-iz} H_v^{(1)}(z)$
///
/// Corresponds to [`scipy.special.hankel1e`][h1ve].
///
/// [h1ve]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.hankel1e.html
///
/// # Definition
///
/// $$
/// e^{-iz} H_v^{(1)}(z),
/// $$
///
/// where $H_v^{(1)}$ is the Hankel function of the first kind ([`hankel_1`]) [^DLMF].
///
/// - For nonreal arguments, each overflowing component may be returned as a signed infinity.
///
/// # See also
/// - [`hankel_1`]: Hankel function $H_v^{(1)}(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.4.E3>.
#[doc(alias = "h1ve", alias = "hankel1e", alias = "cyl_hankel_1e")]
#[must_use]
#[inline]
pub fn hankel_1e<T: BesselArg>(v: f64, z: T) -> Complex<f64> {
    let z: Complex<f64> = z.into();
    z.via(|z| cyl_hankel_scaled_c64(v, z, 1))
}

// Hankel 2

/// Hankel function of the second kind, $H_v^{(2)}(z)$
///
/// Corresponds to [`scipy.special.hankel2`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.hankel2.html
///
/// # Definition
///
/// $$
/// H_v^{(2)}(z) = J_v(z) - i Y_v(z),
/// $$
///
/// where $J_v$ and $Y_v$ are the Bessel functions of the first and second kind ([`bessel_j`],
/// [`bessel_y`]) [^DLMF].
///
/// # See also
/// - [`hankel_2e`]: $H_v^{(2)}$ without the leading exponential factor
/// - [`hankel_2_prime`](crate::hankel_2_prime): $n$th derivative, ${d^n\over dz^n}H_v^{(2)}(z)$
/// - [`hankel_1`]: Hankel function of the first kind $H_v^{(1)}(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.4.E3>.
#[doc(alias = "h2v", alias = "hankel2", alias = "cyl_hankel_2")]
#[must_use]
#[inline]
pub fn hankel_2<T: BesselArg>(v: f64, z: T) -> Complex<f64> {
    let z: Complex<f64> = z.into();
    z.via(|z| cyl_hankel_unscaled_c64(v, z, 2))
}

/// Exponentially scaled Hankel function of the second kind, $e^{iz} H_v^{(2)}(z)$
///
/// Corresponds to [`scipy.special.hankel2e`][h2ve].
///
/// [h2ve]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.hankel2e.html
///
/// # Definition
///
/// $$
/// e^{iz} H_v^{(2)}(z),
/// $$
///
/// where $H_v^{(2)}$ is the Hankel function of the second kind ([`hankel_2`]) [^DLMF].
///
/// - For nonreal arguments, each overflowing component may be returned as a signed infinity.
///
/// # See also
/// - [`hankel_2`]: Hankel function $H_v^{(2)}(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.4.E3>.
#[doc(alias = "h2ve", alias = "hankel2e", alias = "cyl_hankel_2e")]
#[must_use]
#[inline]
pub fn hankel_2e<T: BesselArg>(v: f64, z: T) -> Complex<f64> {
    let z: Complex<f64> = z.into();
    z.via(|z| cyl_hankel_scaled_c64(v, z, 2))
}

// Integrals

/// `int_0^1 t^lambda J_nu(2a t) dt` as the Neumann series DLMF 10.22.10 with `x = 2a`
fn besselpoly_neumann(a: f64, lambda: f64, nu: f64) -> f64 {
    // Unlike in xsf, use `cyl_bessel_j_f64` for `v >= 500` and for non-integer `2x < v < 500` with
    // `x ≥ 3.6 √v`.
    let jv = |v: f64, x: f64| {
        if v >= 500.0 || (v.fract() != 0.0 && v > 2.0 * x && x >= 3.6 * v.sqrt()) {
            cyl_bessel_j_f64(v, x)
        } else {
            crate::xsf::cephes::jv(v, x)
        }
    };

    let b = 2.0 * a;
    let c0 = (lambda + nu + 1.0) / 2.0;
    let c1 = c0 - lambda;
    let (mut f, mut g, mut sum) = (1.0, 0.0, 0.0); // J_mu(b), J_(mu+1)(b) up to a common factor
    // Unlike in xsf, double `msta2`'s digit target for `ν + 1 > e·a` (DLMF 10.19.1).
    let digits = 15;
    let mp = if nu + 1.0 > E * a { 2 * digits } else { digits };
    let k_max = (f64::from(specfun::msta2(b, (nu + 1.0).ceil() as i32, mp)) - nu) / 2.0;
    for k in (0..=k_max as i32).rev() {
        let k = f64::from(k);
        let mu = nu + 1.0 + 2.0 * k;
        for j in [2.0, 1.0] {
            // J_(mu+j-1) = 2(mu+j)/b J_(mu+j) - J_(mu+j+1)
            (f, g) = (2.0 * (mu + j) / b * f - g, f);
        }
        sum = mu * f + (c1 + k) / (c0 + k + 1.0) * sum;
        if f.abs() > 1e150 {
            // rescale by a power of 2: f * f overflows for |f| > sqrt(DBL_MAX) = 1.3e154
            f *= pow2(-500);
            g *= pow2(-500);
            sum *= pow2(-500);
        }
    }
    sum * (jv(nu + 1.0, b) * f + jv(nu + 2.0, b) * g) / (f * f + g * g) / b / c0
}

/// Weighted integral of the Bessel function of the first kind
///
/// Corresponds to [`scipy.special.besselpoly`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.besselpoly.html
///
/// # Definition
///
/// $$
/// \int_0^1 x^\lambda J_v(2ax) \dd x,
/// $$
///
/// where $J_v$ is the Bessel function of the first kind ([`bessel_j`]) [^DLMF].
///
/// - Where the integral diverges, $\lambda + n + 1 \le 0$ with $n = |v|$ for integer $v$ and
///   $n = v$ otherwise, it is continued analytically in $\lambda$. For $a \ne 0$, it returns
///   $\pm\infty$ at the poles $\lambda + n + 1 \in \\{0, -2, -4, \dots\\}$.
/// - Returns `NaN` if $a < 0$ and $v$ is not an integer.
///
/// # See also
/// - [`bessel_j`]: Bessel function of the first kind $J_v(z)$
/// - [`it1j0y0`]: integrals of $J_0(t)$ and $Y_0(t)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.22.E10>.
#[must_use]
#[inline]
pub fn besselpoly(a: f64, lambda: f64, v: f64) -> f64 {
    if a < 0.0 {
        if v.fract() != 0.0 {
            return f64::NAN;
        }
        // J_n(-z) = J_(-n)(z), DLMF 10.11.1, 10.4.1
        let s = besselpoly(-a, lambda, v.abs());
        return if v % 2.0 == 1.0 { -s } else { s };
    }

    let n = if is_neg_int(v) { -v } else { v }; // J_(-n) = (-1)^n J_n
    let negate = n != v && n % 2.0 == 1.0;

    // Unlike in xsf, ±inf at the poles of the series (λ + n + 1 = 0, -2, ...), with the sign
    // of the leading term, instead of a partial sum (only where `pole` is exact, so above -2^53)
    let (s, e0) = two_sum(lambda, n);
    let (pole, e1) = two_sum(s, 1.0);
    if a > 0.0 && e0 == 0.0 && e1 == 0.0 && pole <= 0.0 && pole % 2.0 == 0.0 {
        let s = f64::INFINITY * crate::xsf::cephes::gammasgn(n + 1.0);
        return if negate { -s } else { s };
    }

    // Use the Neumann series where the power series cancels badly, if the former is accurate:
    // - a >= 1.5 and n < a^2 - 1: otherwise the power series terms grow to at most ~e^3, or
    //   decrease from the start.
    // - n > -1: all orders n + 2k + 1 are positive, where Miller's backward recurrence gives J.
    // - lambda >= -1: then c0 > -1/2 and |c1 + k| <= c0 + k + 1, so the coefficients don't grow.
    // - a < 1e4: the orders up to a^2 must fit in an int for msta2, and the cost grows like a.
    // For lambda + n + 1 <= 0 the integral diverges, but the Neumann series (like the power
    // series) still converges, since J_(n+2k+1)(2a) decays rapidly in k, to the same analytic
    // continuation in lambda.
    if (1.5..1e4).contains(&a)
        && n > -1.0
        && n < a * a - 1.0
        && lambda >= -1.0
        && lambda.is_finite()
    {
        let s = besselpoly_neumann(a, lambda, n);
        return if negate { -s } else { s };
    }
    crate::xsf::cephes::besselpoly(a, lambda, v)
}

/* Integrals of bessel functions */

/// Returns `prefactor * exp(x)` without premature overflow.
fn rescale_i0_integral(prefactor: f64, x: f64) -> f64 {
    if x > 725.0 {
        // Both integrals already overflow at x = 725.
        f64::INFINITY
    } else {
        mul_exp(prefactor, x)
    }
}

/// Integrating t^(m-1) I0(t) gives 1 / (4^k k!^2 (2k + m)) for k >= 1 (DLMF 10.25.2).
const fn i0_integral_coefficients(m: usize) -> [f64; 50] {
    let mut a = [0.0; 50];
    let (mut k, mut denom) = (1, 1.0);
    while k <= a.len() {
        denom *= (4 * k * k) as f64;
        a[k - 1] = 1.0 / (denom * (2 * k + m) as f64);
        k += 1;
    }
    a
}

/// For nonzero `x`, the K0 integral is NaN when `compute_k0` is false.
fn itika(x: f64, compute_k0: bool) -> (f64, f64) {
    // =======================================================
    // Purpose: Integrate modified Bessel functions I0(t) and
    //          K0(t) with respect to t from 0 to x
    // Input :  x  --- Upper limit of the integral  ( x ≥ 0 )
    // Output:  TI --- Integration of I0(t) from 0 to x
    //          TK --- Integration of K0(t) from 0 to x
    // =======================================================

    const A: [f64; 28] = [
        0.625,
        1.0078125,
        2.5927734375,
        9.1868591308594,
        4.1567974090576e+1,
        2.2919635891914e+2,
        1.491504060477e+3,
        1.1192354495579e+4,
        9.515939374212e+4,
        9.0412425769041e+5,
        // Unlike in xsf (scipy/xsf#379), also A(11:28), for the asymptotic expansion of `ti`:
        // A(k) = a(k) + (k - 1/2) A(k-1), with a(k) from DLMF 10.40.1
        9.493856041645449e6,
        1.0918238256943358e8,
        1.3647980398733943e9,
        1.842489237671708e10,
        2.6716177232170163e11,
        4.1410137239378687e12,
        6.832677651456437e13,
        1.195719014944093e15,
        2.21208056127209e16,
        4.313557459164584e17,
        8.842793156188478e18,
        1.9012005669158696e20,
        4.277701317750422e21,
        1.0052598145253639e23,
        2.462886551414386e24,
        6.280360713393542e25,
        1.6642955899969174e27,
        4.576812873771245e28,
    ];
    let el = 0.5772156649015329;

    let mut ti;
    let mut tk = 0.0;
    let mut r;

    if x == 0.0 {
        return (0.0, 0.0);
    } else if x < 40.0 {
        // Unlike in xsf (scipy/xsf#379), the series of `ti` is used for x < 40 (instead of 20)
        // Unlike in xsf, tabulate 1 / (4^k k!^2 (2k+1)) and advance x^(2k) without division.
        // The largest power is bounded by 40^100 < 2^533.
        const COEF: [f64; 50] = i0_integral_coefficients(1);
        ti = 1.0;
        let mut power = 1.0;
        for &a in &COEF {
            power = power * x * x;
            r = a * power;
            ti += r;
            // Unlike in xsf (scipy/xsf#379), stop at machine epsilon instead of 1e-12, which loses
            // up to 2e-13. Scaling the positive, normal sum by epsilon is exact.
            if r < ti * f64::EPSILON {
                break;
            }
        }
        ti *= x;
    } else {
        ti = 1.0;
        r = 1.0;
        for k in 1..=28 {
            r /= x;
            ti += A[k - 1] * r;
        }
        let rc1 = 1.0 / (TAU * x).sqrt();
        let ex = x.exp();
        // Unlike in xsf, avoid premature overflow when exp(x) overflows.
        ti = if ex.is_infinite() {
            rescale_i0_integral(ti * rc1, x)
        } else {
            ti * (rc1 * ex)
        };
    }

    // Unlike in xsf, skip the K0 integral for negative arguments, where it is undefined.
    if !compute_k0 {
        return (ti, f64::NAN);
    }

    if x < 0.5 {
        let x2 = x * x;
        let e0 = el + (x / 2.0).ln();
        let mut b1 = 1.0 - e0;
        let mut b2 = 0.0;
        let mut rs = 0.0;
        r = 1.0;
        let mut tw = 0.0;
        for k in 1..=50 {
            r = 0.25 * r * (f64::from(2 * k) - 1.0) / (f64::from(2 * k) + 1.0) / f64::from(k * k)
                * x2;
            b1 += r * (1.0 / f64::from(2 * k + 1) - e0);
            rs += 1.0 / f64::from(k);
            b2 += r * rs;
            tk = b1 + b2;
            if ((tk - tw) / tk).abs() < 1.0e-12 {
                break;
            }
            tw = tk;
        }
        tk *= x;
    } else if x < 40.0 {
        // Unlike in xsf (scipy/xsf#379), use π/2 - int_x^inf K0 for 0.5 ≤ x < 40, with split
        // π/2 and the tail int_x^inf K0 = int_0^inf exp(-x cosh(u)) / cosh(u) du (DLMF 10.32.9)
        // evaluated by quadrature.
        // The xsf series runs up to x = 12, where its asymptotic expansion takes over.
        let h = PI * PI / (x + 45.0);
        let v = (0.5 * h).sinh();
        let twice_cosh_h_m1 = 4.0 * v * v;
        let (mut cosh_m1, mut delta) = (0.0, 0.5 * twice_cosh_h_m1);
        let tail = trapezoid_cosh(h, 1.0, |_| {
            // Advance cosh(j h) - 1 by the addition formula with positive steps.
            cosh_m1 += delta;
            delta += twice_cosh_h_m1 * (1.0 + cosh_m1);
            (-x * cosh_m1).exp() / (1.0 + cosh_m1)
        }) * (-x).exp();
        tk = FRAC_PI_2 + (Dd::FRAC_PI_2.lo - tail);
    } else {
        tk = 1.0;
        r = 1.0;
        for k in 1..=10 {
            r = -r / x;
            tk += A[k - 1] * r;
        }
        let rc2 = (PI / (2.0 * x)).sqrt();
        tk = FRAC_PI_2 - rc2 * tk * (-x).exp();
    }
    (ti, tk)
}

/// `h * (f(0) / 2 + sum_j t_j)` for `j = 1, ..., 40` and `t_j = term(j) = f(j h)`, i.e. the
/// trapezoidal rule for `int_0^inf f(u) du`, stopped once a term drops below `1e-17` of the sum.
///
/// The integrands decay like `exp(-x (cosh(u) - 1))` on the real axis. At their nearest
/// singularities, `u = +-i pi/2`, that factor grows to `exp(x)`, so a step `h <= pi^2 / (x + 45)`
/// sets the relative mesh error scale to `exp(x - pi^2 / h) <= exp(-45)` times an
/// integrand-dependent prefactor.
fn trapezoid_cosh(h: f64, f0: f64, mut term: impl FnMut(usize) -> f64) -> f64 {
    let mut s = 0.5 * f0;
    let mut error = 0.0;
    for j in 1..=40 {
        let t = term(j);
        kahan_step(&mut s, &mut error, t);
        if t < 1e-17 * s {
            break;
        }
    }
    h * s
}

/// Calls `f(n, J_n(x), sum_{even k >= n} J_k(x))` for `n = N, ..., 1` with the unnormalized `J_n`
/// of Miller's backward recurrence from `J_{N+1} = 0`, `J_N = 1`, and returns
/// `J_0 + 2 (J_2 + J_4 + ...)`, i.e. 1 for the exact `J_n` (DLMF 10.12.4). For `0.5 <= x < 40`, the
/// odd `N = 2 floor(x/2) + 51` has `|J_{N+1}(x) / Y_{N+1}(x)| < 1e-43`, so the error from
/// `J_{N+1} = 0` is far below eps.
pub(crate) fn bessel_j_miller(x: f64, mut f: impl FnMut(u32, f64, f64)) -> f64 {
    let (mut jp, mut j, mut je) = (0.0, 1.0, 0.0);
    for k in (1..=2 * (0.5 * x) as u32 + 51).rev() {
        if k % 2 == 0 {
            je += j;
        }
        f(k, j, je);
        (jp, j) = (j, 2.0 * f64::from(k) / x * j - jp);
    }
    j + 2.0 * je
}

/// `[int_0^x J0, int_0^x (1 - J0(t))/t dt, int_0^x Y0, int_x^inf Y0(t)/t dt]` for
/// `0.5 <= x < 40`, by integrating DLMF 10.23.16, `Y0 = 2/pi (L J0 - 2 sum_k (-1)^k J_2k / k)`
/// with `L = ln(x/2) + euler`, term by term:
///
/// - `int_0^x J_n = 2 (J_{n+1} + J_{n+3} + ...)` (DLMF 10.22.8)
/// - `int_0^x f_n(t)/t dt = (2 (f_n + f_{n+2} + ...) - f_n) / n`, for `f_n = J_n` (`w_n`), and
///   also for `f_n = w_n`
/// - `int_0^x (1 - J0(t))/t dt = 2 sum_k w_2k`, since `1 - J0 = 2 (J_2 + J_4 + ...)`
/// - `L J0` by parts, and for `int_x^inf` as `L/t - L (1 - J0(t))/t`, where `L/t` gives
///   `-L^2/pi`, plus the integration constant `pi/6`
fn itj0y0_neumann(x: f64) -> [f64; 4] {
    // the sums of J_n and w_n over the odd n, of w_n and of int_0^x w_n(t)/t dt over the even
    // n, and two alternating sums (`a = t_k - a` for k downwards gives `a = -sum_k (-1)^k t_k`)
    let (mut jo, mut wo, mut we, mut ww) = (0.0, 0.0, 0.0, 0.0);
    let (mut ajo, mut awe) = (0.0, 0.0);
    let norm = bessel_j_miller(x, |k, j, je| {
        let n = f64::from(k);
        if k % 2 == 1 {
            jo += j;
            wo += (2.0 * jo - j) / n;
        } else {
            let w = (2.0 * je - j) / n;
            we += w;
            ww += (2.0 * we - w) / n;
            ajo = jo / n - ajo;
            awe = w / n - awe;
        }
    });
    let l = (0.5 * x).ln() + EGAMMA;
    let (tj, ttj) = (2.0 * jo / norm, 2.0 * we / norm);
    let ty = FRAC_2_PI * (l * tj - 2.0 * (wo - 4.0 * ajo) / norm);
    let tty = PI / 6.0 + FRAC_2_PI * (l * (ttj - 0.5 * l) - 2.0 * (ww + 2.0 * awe) / norm);
    [tj, ttj, ty, tty]
}

/// The coefficients `a_k` of the asymptotic expansions of the integrals of `J0`, `Y0`, `H0` and
/// `L0`, which `ITJYA`, `ITSH0` and `ITSL0` of specfun each compute with this recurrence
pub(crate) const IT0_ASYMP: [f64; 25] = {
    let mut a = [5.0 / 8.0; 25];
    let (mut a0, mut k) = (1.0, 1);
    while k < 25 {
        let (kf, a1) = (k as f64, a[k - 1]);
        a[k] = (1.5 * (kf + 0.5) * (kf + 5.0 / 6.0) * a1
            - 0.5 * (kf + 0.5) * (kf + 0.5) * (kf - 0.5) * a0)
            / (kf + 1.0);
        a0 = a1;
        k += 1;
    }
    a
};

/// `(int_0^x J0(t) dt, int_0^x Y0(t) dt)` by `n + 1` terms of each of the two sums of their
/// asymptotic expansion, as in `ITJYA` (also used by `ITSH0` of specfun)
pub(crate) fn itj0y0_asymp(x: f64, n: usize) -> (f64, f64) {
    let mut bf = 1.0;
    let mut r = 1.0;
    for k in 1..=n {
        r = -r / (x * x);
        bf += IT0_ASYMP[2 * k - 1] * r;
    }
    let mut bg = IT0_ASYMP[0] / x;
    r = 1.0 / x;
    for k in 1..=n {
        r = -r / (x * x);
        bg += IT0_ASYMP[2 * k] * r;
    }
    let xp = x + FRAC_PI_4;
    let rc = (2.0 / (PI * x)).sqrt();
    let tj = 1.0 - rc * (bf * xp.cos() + bg * xp.sin());
    (tj, rc * (bg * xp.cos() - bf * xp.sin()))
}

fn itjya(x: f64) -> (f64, f64) {
    // Unlike in xsf (scipy/xsf#446), use the Neumann series for 0.5 <= x < 40. That leaves the
    // power series below to x < 0.5, and the asymptotic expansion to x >= 40.
    if (0.5..40.0).contains(&x) {
        let [tj, _, ty, _] = itj0y0_neumann(x);
        return (tj, ty);
    }

    let el = 0.5772156649015329;
    let eps = 1.0e-12;

    let tj;
    let ty;
    if x == 0.0 {
        tj = 0.0;
        ty = 0.0;
    } else if x <= 20.0 {
        let x2 = x * x;
        let mut tj_ = x;
        let mut r = x;
        for ki in 1..61 {
            let k = f64::from(ki);
            r = -0.25 * r * (2.0 * k - 1.0) / (2.0 * k + 1.0) / f64::from(ki * ki) * x2;
            tj_ += r;
            if r.abs() < tj_.abs() * eps {
                break;
            }
        }
        tj = tj_;
        let ty1 = (el + (x / 2.0).ln()) * tj;
        let mut rs = 0.0;
        let mut ty2 = 1.0;
        r = 1.0;
        for ki in 1..61 {
            let k = f64::from(ki);
            r = -0.25 * r * (2.0 * k - 1.0) / (2.0 * k + 1.0) / f64::from(ki * ki) * x2;
            rs += 1.0 / k;
            let r2 = r * (rs + 1.0 / (2.0 * k + 1.0));
            ty2 += r2;
            if r2.abs() < ty2.abs() * eps {
                break;
            }
        }
        ty = (ty1 - x * ty2) * 2.0 / PI;
    } else {
        (tj, ty) = itj0y0_asymp(x, 8);
    }
    (tj, ty)
}

/// For nonzero `x`, the K0 integral is NaN when `compute_k0` is false.
fn ittika(x: f64, compute_k0: bool) -> (f64, f64) {
    // =========================================================
    // Purpose: Integrate [I0(t)-1]/t with respect to t from 0
    //          to x, and K0(t)/t with respect to t from x to ∞
    // Input :  x   --- Variable in the limits  ( x ≥ 0 )
    // Output:  TTI --- Integration of [I0(t)-1]/t from 0 to x
    //          TTK --- Integration of K0(t)/t from x to ∞
    // =========================================================

    const C: [f64; 28] = [
        1.625,
        4.1328125,
        1.45380859375e1,
        6.553353881835e1,
        3.6066157150269e2,
        2.3448727161884e3,
        1.7588273098916e4,
        1.4950639538279e5,
        // Unlike in xsf (scipy/xsf#379), also C(9:28), for both asymptotic expansions:
        // C(k) = a(k) + (k + 1/2) C(k-1), with a(k) from DLMF 10.40.1
        1.4203351366661638e6,
        1.491362895213499e7,
        1.715072842854485e8,
        2.143844091658617e9,
        2.8941913495146805e10,
        4.1965786451805493e11,
        6.504697732889155e12,
        1.0732751884562256e14,
        1.8782316298679842e15,
        3.4747285578496924e16,
        6.775720726169453e17,
        1.3890227525115777e19,
        2.986398921548903e20,
        6.719397577318566e21,
        1.5790584310917602e23,
        3.868693156660214e24,
        9.865167550066271e25,
        2.6142694008404304e27,
        7.189240852405946e28,
        2.048933642948492e30,
    ];

    let el = 0.5772156649015329;
    let mut tti;
    let mut r;

    if x == 0.0 {
        // Unlike in xsf, return infinity for the divergent K0 integral.
        return (0.0, f64::INFINITY);
    }
    if x < f64::EPSILON.sqrt() {
        // Unlike in xsf, keep only the first term. The next is x^2 / 32 as large (DLMF 10.25.2).
        tti = 0.125 * x * x;
    } else if x < 40.0 {
        // Unlike in xsf, tabulate the coefficients and sum with compensation starting at x^2 / 8.
        const COEF: [f64; 50] = i0_integral_coefficients(0);
        let mut power = x * x;
        tti = COEF[0] * power;
        let mut error = 0.0;
        for &a in &COEF[1..] {
            power = power * x * x;
            r = a * power;
            kahan_step(&mut tti, &mut error, r);
            // Unlike in xsf (scipy/xsf#379), stop at machine epsilon instead of 1e-12, which loses
            // up to 2e-13. Scaling the positive, normal sum by epsilon is exact.
            if r < tti * f64::EPSILON {
                break;
            }
        }
    } else {
        tti = 1.0;
        r = 1.0;
        for k in 1..=28 {
            r /= x;
            tti += C[k - 1] * r;
        }
        let rc = x * (TAU * x).sqrt();
        let numerator = tti * x.exp();
        // Unlike in xsf, avoid premature overflow when the numerator overflows.
        tti = if numerator.is_infinite() {
            rescale_i0_integral(tti / rc, x)
        } else {
            numerator / rc
        };
    }
    // Unlike in xsf, skip the K0 integral for negative arguments, where it is undefined.
    if !compute_k0 {
        return (tti, f64::NAN);
    }

    let ttk = if x <= 1.0 {
        let ln_half_x = (x / 2.0).ln();
        let e0 = (0.5 * ln_half_x + el) * ln_half_x + PI * PI / 24.0 + 0.5 * el * el;
        let mut b1 = 1.5 - (el + ln_half_x);
        let mut rs = 1.0;
        r = 1.0;
        for k in 2..=50 {
            r = 0.25 * r * (f64::from(k) - 1.0) / f64::from(k * k * k) * x * x;
            rs += 1.0 / f64::from(k);
            let r2 = r * (rs + 1.0 / (2.0 * f64::from(k)) - (el + ln_half_x));
            b1 += r2;
            if (r2 / b1).abs() < 1.0e-12 {
                break;
            }
        }
        e0 - 0.125 * x * x * b1
    } else if x < 40.0 {
        // Unlike in xsf (scipy/xsf#379), apply the trapezoidal rule, with cached nodes and weights,
        // to int_0^inf u tanh(u) exp(-x cosh(u)) du, from int_0^inf E1(x cosh(u)) du by parts
        // (DLMF 10.32.9). Use the smallest dyadic denominator satisfying h <= pi^2 / (40 + 45) and
        // cosh(41 h) - 1 > 40, so j h is exact.
        const H: f64 = 7.0 / 64.0;
        static NODES: LazyLock<[(f64, f64); 40]> = LazyLock::new(|| {
            array::from_fn(|i| {
                let u = (i + 1) as f64 * H;
                let v = (0.5 * u).sinh();
                (2.0 * v * v, u * u.tanh())
            })
        });
        trapezoid_cosh(H, 0.0, |j| {
            let (cosh_m1, weight) = NODES[j - 1];
            weight * (-x * cosh_m1).exp()
        }) * (-x).exp()
    } else {
        let mut ttk_ = 1.0;
        r = 1.0;
        for k in 1..=28 {
            r = -r / x;
            ttk_ += C[k - 1] * r;
        }
        let rc = x * (FRAC_2_PI * x).sqrt();
        ttk_ * (-x).exp() / rc
    };
    (tti, ttk)
}

fn ittjya(x: f64) -> (f64, f64) {
    // =========================================================
    // Purpose: Integrate [1-J0(t)]/t with respect to t from 0
    //          to x, and Y0(t)/t with respect to t from x to ∞
    // Input :  x   --- Variable in the limits  ( x ≥ 0 )
    // Output:  TTJ --- Integration of [1-J0(t)]/t from 0 to x
    //          TTY --- Integration of Y0(t)/t from x to ∞
    // =========================================================

    // Unlike in xsf (scipy/xsf#446), use the Neumann series for 0.5 <= x < 34 (from about 34, the
    // asymptotic expansion below is more accurate). That leaves the power series below to x < 0.5.
    if (0.5..34.0).contains(&x) {
        let [_, ttj, _, tty] = itj0y0_neumann(x);
        return (ttj, tty);
    }

    let el = 0.5772156649015329;
    let mut ttj;
    let tty;
    let mut r;

    if x == 0.0 {
        ttj = 0.0;
        // Unlike in xsf, return negative infinity for the divergent Y0 integral.
        tty = f64::NEG_INFINITY;
    } else if x <= 20.0 {
        ttj = 1.0;
        r = 1.0;
        for k in 2..=100 {
            r = -0.25 * r * (f64::from(k) - 1.0) / f64::from(k * k * k) * x * x;
            ttj += r;
            if r.abs() < ttj.abs() * 1.0e-12 {
                break;
            }
        }
        ttj *= 0.125 * x * x;
        let ln_half_x = (x / 2.0).ln();
        let e0 = 0.5 * (FRAC_PI_SQ_6 - el * el) - (0.5 * ln_half_x + el) * ln_half_x;
        let mut b1 = el + ln_half_x - 1.5;
        let mut rs = 1.0;
        r = -1.0;
        for k in 2..=100 {
            r = -0.25 * r * (f64::from(k) - 1.0) / f64::from(k * k * k) * x * x;
            rs += 1.0 / f64::from(k);
            let r2 = r * (rs + 1.0 / (2.0 * f64::from(k)) - (el + ln_half_x));
            b1 += r2;
            if r2.abs() < b1.abs() * 1.0e-12 {
                break;
            }
        }
        tty = FRAC_2_PI * (e0 + 0.125 * x * x * b1);
    } else {
        let a0 = (2.0 / (PI * x)).sqrt();
        let mut bj0 = 0.0;
        let mut by0 = 0.0;
        let mut bj1 = 0.0;
        let mut by1 = 0.0;
        for l in 0..=1 {
            let l = f64::from(l);
            let vt = 4.0 * l * l;
            let mut px = 1.0;
            r = 1.0;
            // `pow(y, 2)` is written as `y * y`, which is what GCC compiles it to, and what LLVM
            // only does when optimizing
            for k in 1..=14 {
                let k = f64::from(k);
                let (p0, p1) = (4.0 * k - 3.0, 4.0 * k - 1.0);
                r = -0.0078125 * r * (vt - p0 * p0) / (x * k) * (vt - p1 * p1)
                    / ((2.0 * k - 1.0) * x);
                px += r;
                if r.abs() < px.abs() * 1.0e-12 {
                    break;
                }
            }
            let mut qx = 1.0;
            r = 1.0;
            for k in 1..=14 {
                let k = f64::from(k);
                let (q0, q1) = (4.0 * k - 1.0, 4.0 * k + 1.0);
                r = -0.0078125 * r * (vt - q0 * q0) / (x * k) * (vt - q1 * q1)
                    / ((2.0 * k + 1.0) * x);
                qx += r;
                if r.abs() < qx.abs() * 1.0e-12 {
                    break;
                }
            }
            qx *= 0.125 * (vt - 1.0) / x;
            let xk = x - (0.25 + 0.5 * l) * PI;
            bj1 = a0 * (px * xk.cos() - qx * xk.sin());
            by1 = a0 * (px * xk.sin() + qx * xk.cos());
            if l == 0.0 {
                bj0 = bj1;
                by0 = by1;
            }
        }
        let t = 2.0 / x;
        let mut g0 = 1.0;
        let mut r0 = 1.0;
        for k in 1..=10 {
            let k = f64::from(k);
            r0 = -r0 * k * k * t * t;
            g0 += r0;
        }
        let mut g1 = 1.0;
        let mut r1 = 1.0;
        for k in 1..=10 {
            let k = f64::from(k);
            r1 = -r1 * k * (k + 1.0) * t * t;
            g1 += r1;
        }
        ttj = 2.0 * g1 * bj0 / (x * x) - g0 * bj1 / x + el + (x / 2.0).ln();
        tty = 2.0 * g1 * by0 / (x * x) - g0 * by1 / x;
    }
    (ttj, tty)
}

/// Integrals of Bessel functions of order 0
///
/// Corresponds to [`scipy.special.itj0y0`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.itj0y0.html
///
/// # Definition
///
/// $$
/// \left(\int_0^x J_0(t) \dd t, \quad \int_0^x Y_0(t) \dd t\right),
/// $$
///
/// where $J_0$ and $Y_0$ are the Bessel functions of order 0 [^DLMF].
///
/// - For $x < 0$, the first integral is odd in $x$ and the second returns `NaN`.
///
/// # Returns
/// - $\int_0^x J_0(t) \dd t$
/// - $\int_0^x Y_0(t) \dd t$
///
/// # See also
/// - [`it2j0y0`]: integrals of $(1 - J_0(t))/t$ and $Y_0(t)/t$
/// - [`bessel_j0`]: Bessel function of the first kind of order 0, $J_0(x)$
/// - [`bessel_y0`]: Bessel function of the second kind of order 0, $Y_0(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.22.E2>,
/// with $\nu = 0$.
#[doc(alias = "itj0y0")]
#[must_use]
#[inline]
pub fn it1j0y0(mut x: f64) -> (f64, f64) {
    /* int(j0(t),t=0..x) */
    /* int(y0(t),t=0..x) */
    let mut flag = false;

    if x < 0.0 {
        x = -x;
        flag = true;
    }
    let (mut j0int, mut y0int) = itjya(x);
    if flag {
        j0int = -j0int;
        y0int = f64::NAN; /* domain error */
    }
    (j0int, y0int)
}

/// Integrals related to Bessel functions of order 0
///
/// Corresponds to [`scipy.special.it2j0y0`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.it2j0y0.html
///
/// # Definition
///
/// $$
/// \left(\int_0^x \frac{1 - J_0(t)}{t} \dd t, \quad \int_x^\infty \frac{Y_0(t)}{t} \dd t\right),
/// $$
///
/// where $J_0$ and $Y_0$ are the Bessel functions of order 0 [^DLMF].
///
/// - For $x < 0$, the first integral is even in $x$ and the second returns `NaN`.
///
/// # Returns
/// - $\int_0^x \frac{1 - J_0(t)}{t} \dd t$
/// - $\int_x^\infty \frac{Y_0(t)}{t} \dd t$
///
/// # See also
/// - [`it1j0y0`]: integrals of $J_0(t)$ and $Y_0(t)$
/// - [`bessel_j0`]: Bessel function of the first kind of order 0, $J_0(x)$
/// - [`bessel_y0`]: Bessel function of the second kind of order 0, $Y_0(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.22.E39> and
/// <https://dlmf.nist.gov/10.22.E40>.
#[must_use]
#[inline]
pub fn it2j0y0(mut x: f64) -> (f64, f64) {
    /* int((1-j0(t))/t,t=0..x) */
    /* int(y0(t)/t,t=x..inf) */
    let mut flag = false;

    if x < 0.0 {
        x = -x;
        flag = true;
    }
    let (j0int, mut y0int) = ittjya(x);
    if flag {
        y0int = f64::NAN; /* domain error */
    }
    (j0int, y0int)
}

/// Integrals of modified Bessel functions of order 0
///
/// Corresponds to [`scipy.special.iti0k0`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.iti0k0.html
///
/// # Definition
///
/// $$
/// \left(\int_0^x I_0(t) \dd t, \quad \int_0^x K_0(t) \dd t\right),
/// $$
///
/// where $I_0$ and $K_0$ are the modified Bessel functions of order 0 [^DLMF].
///
/// - For $x < 0$, the first integral is odd in $x$ and the second returns `NaN`.
///
/// # Returns
/// - $\int_0^x I_0(t) \dd t$
/// - $\int_0^x K_0(t) \dd t$
///
/// # See also
/// - [`it2i0k0`]: integrals of $(I_0(t) - 1)/t$ and $K_0(t)/t$
/// - [`bessel_i0`]: modified Bessel function of the first kind of order 0, $I_0(x)$
/// - [`bessel_k0`]: modified Bessel function of the second kind of order 0, $K_0(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.43.E2>,
/// with $\nu = 0$.
#[doc(alias = "iti0k0")]
#[must_use]
#[inline]
pub fn it1i0k0(mut x: f64) -> (f64, f64) {
    let negative = x < 0.0;
    if negative {
        x = -x;
    }
    let (mut i0int, k0int) = itika(x, !negative);
    if negative {
        i0int = -i0int;
    }
    (i0int, k0int)
}

/// Integrals related to modified Bessel functions of order 0
///
/// Corresponds to [`scipy.special.it2i0k0`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.it2i0k0.html
///
/// # Definition
///
/// $$
/// \left(\int_0^x \frac{I_0(t) - 1}{t} \dd t, \quad \int_x^\infty \frac{K_0(t)}{t} \dd t\right),
/// $$
///
/// where $I_0$ and $K_0$ are the modified Bessel functions of order 0 [^DLMF].
///
/// - For $x < 0$, the first integral is even in $x$ and the second returns `NaN`.
///
/// # Returns
/// - $\int_0^x \frac{I_0(t) - 1}{t} \dd t$
/// - $\int_x^\infty \frac{K_0(t)}{t} \dd t$
///
/// # See also
/// - [`it1i0k0`]: integrals of $I_0(t)$ and $K_0(t)$
/// - [`bessel_i0`]: modified Bessel function of the first kind of order 0, $I_0(x)$
/// - [`bessel_k0`]: modified Bessel function of the second kind of order 0, $K_0(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.43.E4> and
/// <https://dlmf.nist.gov/10.43.E5>.
#[must_use]
#[inline]
pub fn it2i0k0(mut x: f64) -> (f64, f64) {
    let negative = x < 0.0;
    if negative {
        x = -x;
    }
    ittika(x, !negative)
}

// Riccati-Bessel

fn rctj(x: f64, rj: &mut [f64], dj: &mut [f64]) {
    // ========================================================
    // Purpose: Compute Riccati-Bessel functions of the first
    //          kind and their derivatives
    // Input:   x --- Argument of Riccati-Bessel function
    //          n --- Order of jn(x)  ( n = 0,1,2,... )
    // Output:  RJ(n) --- x·jn(x)
    //          DJ(n) --- [x·jn(x)]'
    // Routines called:
    //          MSTA2 for computing the starting
    //          point for backward recurrence
    // ========================================================

    // NOTE: rj[0] and rj[1] are always written (for |x| >= 1e-100), so buffers of length 1
    // (n == 0) are out of bounds; riccati_j uses length 2 for N == 1.
    //
    // NOTE: for x NaN, +-inf, or |x| >= 2^31 / 1.1, msta2 hits its `(int)` UB (see msta1), and its
    // `+ 5` / `+ 10` can overflow (panic in debug builds) for x +-inf and |x| >= ~2^31.
    let n = rj.len() as i32 - 1;

    if x.abs() < 1.0e-100 {
        // Unlike in xsf, these are the leading terms `x^(k+1) / (2k+1)!!` (DLMF 10.53.1) instead
        // of 0 (except `dj[0] = 1`)
        let mut u = 1.0; // x^k / (2k+1)!!
        for k in 0..=n {
            rj[k as usize] = u * x;
            dj[k as usize] = f64::from(k + 1) * u;
            u *= x / f64::from(2 * k + 3);
            if u == 0.0 && x.is_sign_positive() {
                rj[k as usize + 1..].fill(0.0);
                dj[k as usize + 1..].fill(0.0);
                break;
            }
        }
        return;
    }
    rj[0] = x.sin();
    rj[1] = rj[0] / x - x.cos();
    let rj0 = rj[0];
    let rj1 = rj[1];
    let mut f = 0.0;

    // Unlike in xsf, this also recurs for `n = 1` if `|x| < 1`, where `rj[1]` cancels.
    // Also unlike in xsf, the derivatives are of the unnormalized `f`, since `rj[k]` can
    // underflow where `dj[k]` doesn't.
    if n >= 2 || x.abs() < 1.0 {
        let m = specfun::msta2(x, n, 15);

        let mut f0 = 0.0;
        let mut f1 = 1.0e-100;
        // Unlike in xsf, use a separate loop above the requested orders.
        for k in (n + 1..=m).rev() {
            let f = (2.0 * f64::from(k) + 3.0) * f1 / x - f0;
            (f0, f1) = (f1, f);
            if f.abs() > SPECFUN_BIG {
                (f0, f1) = (f0 / SPECFUN_BIG, f1 / SPECFUN_BIG);
            }
        }

        let mut end = rj.len();
        for k in (0..=m.min(n)).rev() {
            let kf = f64::from(k);
            f = (2.0 * kf + 3.0) * f1 / x - f0;
            rj[k as usize] = f;
            if k < n {
                dj[(k + 1) as usize] = (-kf - 1.0) * f1 / x + f;
            }
            if f.abs() > SPECFUN_BIG {
                (f, f1) = (f / SPECFUN_BIG, f1 / SPECFUN_BIG);
                let k = k as usize;
                for (r, d) in rj[k..end].iter_mut().zip(&mut dj[k..end]) {
                    (*r, *d) = (*r / SPECFUN_BIG, *d / SPECFUN_BIG);
                }
                // Unlike in xsf, remember the suffix where both arrays are zero.
                while end > k && rj[end - 1] == 0.0 && dj[end - 1] == 0.0 {
                    end -= 1;
                }
            }
            f0 = f1;
            f1 = f;
        }
        let cs = if rj0.abs() > rj1.abs() {
            rj0 / f
        } else {
            rj1 / f0
        };
        for (r, d) in rj.iter_mut().zip(&mut *dj) {
            *r *= cs;
            *d *= cs;
        }
    } else {
        dj[1] = -rj1 / x + rj0;
    }
    dj[0] = x.cos();
}

// Unlike in xsf, reorder and halve overflowing products in a * b / x + c instead of using FMA.
// Return the product without c if it still overflows.
#[inline]
fn mul_div_add(a: f64, b: f64, x: f64, c: f64) -> f64 {
    #[cold]
    fn reordered(a: f64, b: f64, x: f64, c: f64) -> f64 {
        // halved, since `a * b / x` can be up to twice `f64::MAX` if `c` cancels it
        let (a, c) = (0.5 * a, 0.5 * c);
        let t = a * (b / x);
        let t = if t.is_finite() { t } else { a / x * b };
        if t.is_infinite() { t } else { 2.0 * (t + c) }
    }
    let t = a * b / x;
    if t.is_finite() {
        t + c
    } else {
        reordered(a, b, x, c)
    }
}

fn rcty(x: f64, ry: &mut [f64], dy: &mut [f64]) {
    // ========================================================
    // Purpose: Compute Riccati-Bessel functions of the second
    //          kind and their derivatives
    // Input:   x --- Argument of Riccati-Bessel function
    //          n --- Order of yn(x)
    // Output:  RY(n) --- x·yn(x)
    //          DY(n) --- [x·yn(x)]'
    // ========================================================

    let n = ry.len() as i32 - 1;

    ry[0] = -x.cos();
    dy[0] = x.sin();
    if n <= 0 {
        return;
    }
    ry[1] = ry[0] / x - dy[0];

    let mut rf0 = ry[0];
    let mut rf1 = ry[1];
    // Unlike in xsf, compute derivatives within the forward recurrence.
    // Pair R_k with D_{k-1} so neither division depends on the other.
    let mut terms = (2..=n).zip(ry[2..].iter_mut().zip(&mut dy[1..]));
    for (k, (r, d)) in terms.by_ref() {
        let k = f64::from(k);
        let rf2 = mul_div_add(2.0 * k - 1.0, rf1, x, -rf0);
        *r = rf2;
        *d = mul_div_add(1.0 - k, rf1, x, rf0);
        (rf0, rf1) = (rf1, rf2);
        if rf2.abs() == f64::INFINITY {
            // Unlike in xsf, fill both overflow tails in one pass using only the sign of x.
            // In the tail D_{k-1} and R_k have opposite signs.
            let sign = 1.0_f64.copysign(x);
            for (_, (r, d)) in terms {
                rf1 *= sign;
                *r = rf1;
                *d = -rf1;
            }
            dy[n as usize] = -rf1 * sign;
            return;
        }
    }

    dy[n as usize] = mul_div_add(-f64::from(n), rf1, x, rf0);
}

/// Riccati-Bessel function of the first kind and its derivative for orders `0..N`
///
/// Corresponds to [`scipy.special.riccati_jn`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.riccati_jn.html
///
/// # Definition
///
/// $$
/// x j_n(x) = \sqrt{\frac{\pi x}{2}} J_{n+1/2}(x), \quad
/// \frac{\dd}{\dd x}\bigl(x j_n(x)\bigr) \qquad (n = 0, \dots, N - 1),
/// $$
///
/// where $j_n$ is the spherical Bessel function of the first kind
/// ([`sph_bessel_j`](crate::sph_bessel_j)) [^DLMF].
///
/// - Returns all `NaN` if `x` is `NaN`, or if $N > 2$ and $|x| > 10^9$.
///
/// # Returns
/// - $\[x j_0(x), \ldots, x j_{N-1}(x)\]$
/// - Their derivatives with respect to $x$
///
/// # See also
/// - [`riccati_y`]: Riccati-Bessel function of the second kind and its derivative
/// - [`bessel_j`]: Bessel function of the first kind $J_v(z)$
/// - [`sph_bessel_j`](crate::sph_bessel_j): spherical Bessel function of the first kind $j_n(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.21.xi>.
#[doc(alias = "rctj", alias = "riccati_jn")]
#[must_use]
#[inline]
pub fn riccati_j<const N: usize>(x: f64) -> ([f64; N], [f64; N]) {
    let (mut rj, mut dj) = ([f64::NAN; N], [f64::NAN; N]);
    if N == 0 {
        return (rj, dj);
    }
    if N == 1 {
        // like in scipy, since `rctj` writes at least 2 terms
        let (rj2, dj2) = riccati_j::<2>(x);
        rj.copy_from_slice(&rj2[..N]);
        dj.copy_from_slice(&dj2[..N]);
        return (rj, dj);
    }

    if N > 2 && (x.is_nan() || x.abs() > 1e9) {
        // Unlike in SciPy, this avoids the `int` casts of `|x|` in `msta2`, which are undefined for
        // NaN and `|x| >= 2**31 / 1.1`.
        return (rj, dj);
    }

    rctj(x, &mut rj, &mut dj);
    (rj, dj)
}

/// Riccati-Bessel function of the second kind and its derivative for orders `0..N`
///
/// Corresponds to [`scipy.special.riccati_yn`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.riccati_yn.html
///
/// # Definition
///
/// $$
/// x y_n(x) = \sqrt{\frac{\pi x}{2}} Y_{n+1/2}(x), \quad
/// \frac{\dd}{\dd x}\bigl(x y_n(x)\bigr) \qquad (n = 0, \dots, N - 1),
/// $$
///
/// where $y_n$ is the spherical Bessel function of the second kind
/// ([`sph_bessel_y`](crate::sph_bessel_y)) [^DLMF].
///
/// - Unlike another common convention that defines $-x y_n(x)$, this function omits the minus sign.
///
/// # Returns
/// - $\[x y_0(x), \ldots, x y_{N-1}(x)\]$
/// - Their derivatives with respect to $x$
///
/// # See also
/// - [`riccati_j`]: Riccati-Bessel function of the first kind and its derivative
/// - [`bessel_y`]: Bessel function of the second kind $Y_v(z)$
/// - [`sph_bessel_y`](crate::sph_bessel_y): spherical Bessel function of the second kind $y_n(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.21.xi>.
#[doc(alias = "rcty", alias = "riccati_yn")]
#[must_use]
#[inline]
pub fn riccati_y<const N: usize>(x: f64) -> ([f64; N], [f64; N]) {
    let (mut ry, mut dy) = ([f64::NAN; N], [f64::NAN; N]);
    if N == 0 {
        return (ry, dy);
    }
    rcty(x, &mut ry, &mut dy);
    (ry, dy)
}

/// Jahnke-Emden Lambda function $\Lambda_v(x)$ and its derivatives
///
/// Corresponds to [`scipy.special.lmbda`][scipy] in SciPy.
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.lmbda.html
///
/// # Definition
///
/// $$
/// \Lambda_v(x) = \Gamma(v + 1) \left(\frac{2}{x}\right)^v J_v(x),
/// $$
///
/// where $\Gamma$ is the gamma function ([`gamma`](crate::gamma)) and $J_v$ is the Bessel function
/// of the first kind ([`bessel_j`]).
///
/// # Arguments
/// - `v`: Order of the Lambda function as a non-negative real number
/// - `x`: Value at which to evaluate the function and derivatives
///
/// # Returns
/// - `vl`: Values of $\Lambda_{v_i}(x)$ for
///   $v_i = v-\lfloor v\rfloor, v-\lfloor v\rfloor+1, \ldots, v$
/// - `dl`: Derivatives $\Lambda_{v_i}\'(x)$ for
///   $v_i = v-\lfloor v\rfloor, v-\lfloor v\rfloor+1, \ldots, v$
///
/// Both vectors have length $\lfloor v\rfloor+1$, i.e. `(v as usize) + 1`. They are all `NaN` if
/// `x` is `NaN` or if $|x| > 10^9$.
///
/// # Panics
/// - Panics if `v` is negative
/// - Panics if `v` is too large to convert to `c_int`
///
/// # See also
/// - [`bessel_j`]: Bessel function of the first kind $J_v(z)$
/// - [`gamma`](crate::gamma): Gamma function $\Gamma(z)$
/// - [`sph_bessel_j`](crate::sph_bessel_j): spherical Bessel function of the first kind $j_n(z)$
#[doc(alias = "lmbda")]
#[must_use]
pub fn jahnke_emden_lambda<V: Into<f64>>(v: V, x: f64) -> (Vec<f64>, Vec<f64>) {
    // based on https://github.com/scipy/scipy/blob/51dfbcc/scipy/special/_basic.py#L2008-L2055
    let v: f64 = v.into();
    assert!(v >= 0.0, "v must be non-negative");

    let n = v.to_usize().unwrap();
    // checked before allocating, since `lamv` casts `v` to `int` as well
    assert!(c_int::try_from(n).is_ok(), "v is too large");
    if x.is_nan() || x.abs() > 1e9 {
        // Unlike in SciPy, this avoids out-of-bounds indexing in `lamn` and `lamv`, where `int`
        // casts of `|x|` (e.g. in `msta1` and `msta2`) are undefined for NaN and
        // `|x| >= 2**31 / 1.1`.
        return (vec![f64::NAN; n + 1], vec![f64::NAN; n + 1]);
    }
    let v0 = v - n.to_f64().unwrap();
    let n1 = if n < 1 { 1 } else { n };
    let v1 = v0 + n1.to_f64().unwrap();

    // one more order, for the derivative of the highest
    let size = v1.to_usize().unwrap() + 2;
    let (mut vl, mut dl) = (vec![f64::NAN; size], vec![f64::NAN; size]);
    if v == n.to_f64().unwrap() {
        let mut nm = 0;
        let n = v1.to_usize().unwrap().try_into().unwrap();
        specfun::lamn(n, x, &mut nm, &mut vl, &mut dl);
    } else {
        let mut vm = 0.0;
        specfun::lamv(v1, x, &mut vm, &mut vl, &mut dl);
    }

    vl.resize(n + 1, f64::NAN);
    dl.resize(n + 1, f64::NAN);
    (vl, dl)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn i0_integral_coefficients_match_formula() {
        assert_eq!(i0_integral_coefficients(0)[..2], [1.0 / 8.0, 1.0 / 256.0]);
        assert_eq!(i0_integral_coefficients(1)[..2], [1.0 / 12.0, 1.0 / 320.0]);
    }

    #[test]
    fn j_pair_matches_scalar() {
        let (.., rl, _) = amos::MACH;
        for v in [-0.5, 0.0, 0.1, 0.25, 0.75, 4.5, 10.0] {
            for x in [3.0, 5.0, 5.906_142_698_842_492, 12.3, rl.next_down(), rl] {
                let (j, next) = cyl_bessel_j_pair_f64(v, x);
                assert_eq!(j.to_bits(), cyl_bessel_j_f64(v, x).to_bits());
                assert_eq!(next.to_bits(), cyl_bessel_j_f64(v + 1.0, x).to_bits());
            }
        }
    }
}
