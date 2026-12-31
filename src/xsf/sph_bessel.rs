//! Translated into pure Rust from `xsf/cpu/sph_bessel.h` (scipy/xsf@316ab68).
//!
//! Unlike in xsf, the order `n` is always 64-bit (C++ `long` is 32-bit on Windows).

use core::f64::consts::{E, FRAC_2_PI, FRAC_PI_2, LN_2, LOG2_E, PI};

use num_complex::Complex64;

use crate::consts::{MIN_SUBNORMAL_EXP, SQRT_EPSILON};
use crate::ext::{ln_dd_c64, split_exp};
use crate::utils::{mul_exp, neg_if_odd, neg_one_pow, pow2};
use crate::xsf::amos;
use crate::xsf::bessel::{
    AMOS_ERROR_UNITS, AMOS_MAX_ORDER, HankelSum, J_FROM_H, K_FROM_H, Kind, Y_FROM_H,
    bessel_i_ln_debye_dd, cyl_bessel_i_c64, cyl_bessel_ie_c64, cyl_bessel_j_c64, cyl_bessel_j_f64,
    cyl_bessel_k_c64, cyl_bessel_k_f64, cyl_bessel_overflow, cyl_bessel_y_c64,
    cyl_hankel_unscaled_c64, is_next_to_real_axis, keep_small_part_i, recover_bessel, rotate,
    turn_to_real_axis,
};
use crate::xsf::c64::{C64, ViaC64, c64};
use crate::xsf::cephes::consts::MAXLOG;
use crate::xsf::cephes::dd_real::{
    DoubleDouble as Dd, dd, frexp_f64, quick_two_sum, two_prod, two_prod_split, two_sum,
};
use crate::xsf::complex::Num;
use crate::xsf::phase::Quadrant;

const N_MAX: i64 = 1 << 20;

// The absolute recurrence with both terms added stays below 2^988 at x = n = 96
// and below 2^997 at x = n = 97 (the derivative's upper limit).
const MILLER_MAX_N: i64 = 96;
// At x = n = 97, 36 extra steps damp the relative truncation error in j_n / j_(n-1) below 2^-61.
const MILLER_EXTRA_STEPS: i64 = 36;
// The final power of x is at least 2^-288. For 1 <= n <= 96, j_n(x) > 2^-1018.
const MILLER_MIN_X: f64 = 1.0 / 8.0;

// AMOS takes about as long as this many steps of the complex upward recurrence of j_n.
const RECUR_MAX_N: i64 = 256;

// A bound on the rounding error per step in the complex overflow fallback.
const OVERFLOW_ROUNDINGS: f64 = 8.0;

// `iv` uses Temme's series for K at x <= 2 and v <= 50, and I from the Wronskian, a few ulp off.
const I_SERIES_MAX_X: f64 = 2.0;

pub trait SphBesselArg: crate::sealed::Sealed {
    fn sph_bessel_j(self, n: i64) -> Self;
    fn sph_bessel_y(self, n: i64) -> Self;
    fn sph_bessel_i(self, n: i64) -> Self;
    fn sph_bessel_k(self, n: i64) -> Self;
    fn sph_bessel_j_prime(self, n: i64) -> Self;
    fn sph_bessel_y_prime(self, n: i64) -> Self;
    fn sph_bessel_i_prime(self, n: i64) -> Self;
    fn sph_bessel_k_prime(self, n: i64) -> Self;
}

impl SphBesselArg for f64 {
    #[inline]
    fn sph_bessel_j(self, n: i64) -> f64 {
        sph_bessel_j_f64(n, self)
    }
    #[inline]
    fn sph_bessel_y(self, n: i64) -> f64 {
        sph_bessel_y_f64(n, self)
    }
    #[inline]
    fn sph_bessel_i(self, n: i64) -> f64 {
        sph_bessel_i_f64(n, self)
    }
    #[inline]
    fn sph_bessel_k(self, n: i64) -> f64 {
        sph_bessel_k_f64::<true>(n, self)
    }
    #[inline]
    fn sph_bessel_j_prime(self, n: i64) -> f64 {
        sph_bessel_j_jac_f64(n, self)
    }
    #[inline]
    fn sph_bessel_y_prime(self, n: i64) -> f64 {
        sph_bessel_y_jac_f64(n, self)
    }
    #[inline]
    fn sph_bessel_i_prime(self, n: i64) -> f64 {
        sph_bessel_i_jac_f64(n, self)
    }
    #[inline]
    fn sph_bessel_k_prime(self, n: i64) -> f64 {
        sph_bessel_k_jac_f64(n, self)
    }
}

impl SphBesselArg for Complex64 {
    #[inline]
    fn sph_bessel_j(self, n: i64) -> Self {
        self.via(|z| sph_turn(Kind::J, 0, n, z).unwrap_or_else(|| sph_bessel_j_c64::<true>(n, z)))
    }
    #[inline]
    fn sph_bessel_y(self, n: i64) -> Self {
        self.via(|z| sph_turn(Kind::Y, 0, n, z).unwrap_or_else(|| sph_bessel_y_c64::<true>(n, z)))
    }
    #[inline]
    fn sph_bessel_i(self, n: i64) -> Self {
        self.via(|z| {
            sph_turn(Kind::I, 0, n, z)
                .unwrap_or_else(|| sph_bessel_i_debye::<false>(n, z, sph_bessel_i_c64(n, z)))
        })
    }
    #[inline]
    fn sph_bessel_k(self, n: i64) -> Self {
        self.via(|z| sph_turn(Kind::K, 0, n, z).unwrap_or_else(|| sph_bessel_k_c64::<true>(n, z)))
    }
    #[inline]
    fn sph_bessel_j_prime(self, n: i64) -> Self {
        self.via(|z| sph_turn(Kind::J, 1, n, z).unwrap_or_else(|| sph_bessel_j_jac_c64(n, z)))
    }
    #[inline]
    fn sph_bessel_y_prime(self, n: i64) -> Self {
        self.via(|z| sph_turn(Kind::Y, 1, n, z).unwrap_or_else(|| sph_bessel_y_jac_c64(n, z)))
    }
    #[inline]
    fn sph_bessel_i_prime(self, n: i64) -> Self {
        self.via(|z| {
            sph_turn(Kind::I, 1, n, z)
                .unwrap_or_else(|| sph_bessel_i_debye::<true>(n, z, sph_bessel_i_jac_c64(n, z)))
        })
    }
    #[inline]
    fn sph_bessel_k_prime(self, n: i64) -> Self {
        self.via(|z| sph_turn(Kind::K, 1, n, z).unwrap_or_else(|| sph_bessel_k_jac_c64(n, z)))
    }
}

// Translated from `xsf/sph_bessel.h`

/// `n + 1 / static_cast<T>(2)`
fn half(n: i64) -> f64 {
    n as f64 + 0.5
}

/// `static_cast<T>(n + 1UL)`
fn np1(n: i64) -> f64 {
    (n as u64).wrapping_add(1) as f64
}

/// `std::pow(-1, n)`
fn pow_m1(n: i64) -> f64 {
    (-1.0_f64).powf(n as f64)
}

/// Leading term `z^n / (2n + 1)!!` of `j_n(z)` and `i_n(z)` as `z -> 0`,
/// <https://dlmf.nist.gov/10.52.E1>
///
/// The extra stop if the product overflows (returning `inf`) is for `sph_bessel_ji_series`.
fn sph_bessel_tiny<T: Num + PartialEq>(n: i64, z: T, scale: T) -> T {
    // Unlike in xsf, accept an initial scale for the derivative series.
    let mut res = scale;
    let mut k: i64 = 1;
    while k <= n && res != T::from(0.0) && res.is_finite() {
        res = res * (z / (2.0 * k as f64 + 1.0));
        k += 1;
    }
    res
}

/// `floor(log2(x))` for positive normal `x`, or -1023 for positive subnormals and `+0.0`.
#[inline]
fn binary_exponent(x: f64) -> i32 {
    ((x.to_bits() >> (f64::MANTISSA_DIGITS - 1)) as i32) - (f64::MAX_EXP - 1)
}

// Unlike in xsf, skip the tiny product if its rounded factors force it to zero.
// Each factor is at most 2^-e, since x <= 2^(1-e) and each divisor is at least 3.
// The rounded product is then bounded by successive halvings of 1.
#[inline]
fn tiny_product_is_zero(n: i64, x: f64) -> bool {
    let e = -i64::from(binary_exponent(x));
    n.saturating_mul(e) >= i64::from(1 - MIN_SUBNORMAL_EXP)
}

/// `j_n'(x)` and `i_n'(x)` for tiny `x > 0`, or `None`
fn sph_bessel_jac_tiny<const J: bool>(n: i64, x: f64) -> Option<f64> {
    // Leading term n x^(n - 1) / (2n + 1)!! of the derivative of https://dlmf.nist.gov/10.52.E1, as
    // DLMF 10.51.2 fails when j_n(x) underflows; the first correction term is below eps / 2 here.
    // x < 1 keeps the product from overflowing for huge n, as in sph_bessel_j.
    let nf = n as f64;
    (x < 1.0 && x * x < (nf + 0.5) * f64::EPSILON).then(|| {
        if J && tiny_product_is_zero(n - 1, x) {
            0.0
        } else {
            sph_bessel_tiny(n - 1, x, 1.0) * (nf / (2.0 * nf + 1.0))
        }
    })
}

/// The series of `j_n(x)` (`J`, DLMF 10.53.1, for `x^2 < 2n + 3`) or `i_n(x)` (DLMF 10.53.3). The
/// derivative of `j_n` uses `n >= 21` and `|x| < 1/8`, with recurrence fallback near rounding ties.
fn sph_bessel_ji_series<const J: bool, const DERIVATIVE: bool>(n: i64, x: f64) -> Option<f64> {
    let nf = n as f64;
    if J && !DERIVATIVE && x * x >= 2.0 * nf + 3.0 {
        return None;
    }
    let order = n - i64::from(DERIVATIVE);
    if x < 1.0 && tiny_product_is_zero(order, x) {
        return Some(0.0);
    }
    let (mut term, mut sum, mut k) = (1.0_f64, 1.0, 1.0);
    while term.abs() > f64::EPSILON * sum {
        term *= if J { -x * x } else { x * x } / (2.0 * k * (2.0 * (nf + k) + 1.0));
        sum += if DERIVATIVE {
            term * ((nf + 2.0 * k) / nf)
        } else {
            term
        };
        k += 1.0;
    }
    if DERIVATIVE {
        const SCALE: f64 = pow2(1 - f64::MIN_EXP);
        let lead = sph_bessel_tiny(order, x, SCALE) * (nf / (2.0 * nf + 1.0));
        let scaled = lead * sum;
        let rounded = scaled * f64::MIN_POSITIVE;
        // The product takes 2n roundings. Allow 4n more for the series and the bound.
        let err = 3.0 * nf * f64::EPSILON * scaled;
        let offset = (scaled - rounded * SCALE).abs();
        (offset + err < f64::EPSILON / 2.0).then_some(rounded)
    } else {
        let lead = sph_bessel_tiny(order, x, 1.0);
        lead.is_finite().then_some(lead * sum)
    }
}

/// Unlike in xsf, the `k`th derivative (0 or 1) of `f_n = j_n` or `y_n` next to the real axis,
/// where AMOS loses the smaller part, from the real `f(n, x) = f_n(x)`
fn sph_bessel_jy_taylor(k: i32, n: i64, z: C64, f: fn(i64, f64) -> f64) -> Option<C64> {
    // For `f_n'`, take the region of `f_(n-1)`, which is wider than that of `f_n`: between the two,
    // DLMF 10.51.2 would combine a corrected and an uncorrected value, whose errors don't cancel.
    let applies = n <= N_MAX && is_next_to_real_axis(half(n) - f64::from(k), z);
    applies
        .then(|| {
            let (nf, x, h) = (n as f64, z.re, z.im / z.re);
            // `d_m = x^m f_n^(m)(x)`, from DLMF 10.51.2 and the derivatives of DLMF 10.47.1
            let q = nf * np1(n) - x * x;
            let d0 = f(n, x);
            let d1 = nf * d0 - x * f(n + 1, x);
            let d2 = q * d0 - 2.0 * d1;
            let d3 = (q - 2.0) * d1 - 4.0 * d2 - 2.0 * x * x * d0;
            let d4 = (q - 6.0) * d2 - 6.0 * d3 - 2.0 * x * x * (2.0 * d1 + d0);
            let [a, b, c, d] = [[d0, d1, d2, d3], [d1, d2, d3, d4]][k as usize];
            c64(a - h * h * c / 2.0, h * (b - h * h * d / 6.0)) / x.powi(k)
        })
        .filter(|w| w.is_finite() && w.linf_norm() >= f64::MIN_POSITIVE)
}

/// `j_n(z)` (`J`) or `i_n(z)`: `f()`, or the series for small `z` and where `f()` underflows
fn sph_bessel_ji_c64<const J: bool>(n: i64, z: C64, f: impl FnOnce() -> C64) -> C64 {
    let (nf, r2) = (n as f64, z.norm_sqr());
    // For |z|^2 < 2n + 3, |f_n(z)| < 2 (e |z| / 2n)^n (DLMF 10.53.1, 10.53.3), as (2n + 1)!! >
    // (2n / e)^n and the sum is below 2; f_n(z) rounds to 0 where this is below 2^-1075.
    let underflows = || nf * (E * z.norm() / (2.0 * nf)).log2() < f64::from(MIN_SUBNORMAL_EXP - 2);
    // Unlike in xsf, use the series for small z, as sqrt(pi / 2z) can overflow, and its product
    // with the cylindrical function loses the small part of f_0(z) = 1 + O(z^2). Next to the real
    // axis, it's also faster than two real `j_n` if its terms at least halve.
    let halves = r2 < 2.0 * nf + 3.0;
    let is_faster = J && halves && n <= MILLER_MAX_N && is_next_to_real_axis(half(n), z);
    if r2 >= ((nf + 1.5) * f64::EPSILON).max(1.0) && !is_faster {
        let out = f();
        // Unlike in xsf, also use the series if the cylindrical function underflows.
        if !(out.l1_norm() < f64::MIN_POSITIVE && halves) || underflows() {
            return out;
        }
    } else if underflows() {
        return C64::ZERO;
    }
    let z2 = if J { -(z * z) } else { z * z };
    let (mut term, mut sum, mut k) = (C64::ONE, C64::ONE, 1.0);
    while term.linf_norm() > f64::EPSILON * sum.linf_norm() {
        term = term * z2 / (2.0 * k * (2.0 * (nf + k) + 1.0));
        sum += term;
        k += 1.0;
    }
    sph_bessel_tiny(n, z, C64::ONE) * sum
}

/// The term `-j_(n+1)(z)` (`J`) or `i_(n+1)(z)` of `f_n' = n f_n / z +- f_(n+1)` (DLMF 10.51.2,
/// 10.51.5)
fn sph_bessel_ji_next<const J: bool>(n: i64, z: C64) -> C64 {
    let n = n.saturating_add(1);
    if J {
        -sph_bessel_j_c64::<false>(n, z)
    } else {
        sph_bessel_i_c64(n, z)
    }
}

/// `f_n'(z)` for `f = j` (`J`) or `f = i` from `f_{n-1}(z)`, without cancellation for small `z`
/// (DLMF 10.51.1, 10.51.4)
fn sph_bessel_ji_jac_small<const J: bool>(n: i64, z: C64, f_m: C64) -> C64 {
    let nf = n as f64;
    (nf * f_m + np1(n) * sph_bessel_ji_next::<J>(n, z)) / (2.0 * nf + 1.0)
}

/// `f_n'(z)` for `f = j` (`J`) or `f = i` if `f_{n-1}(z) = 0` or `f_n(z)` underflows, or `None`
/// otherwise or if `f_n(z)` is 0 or not finite there
fn sph_bessel_ji_jac_underflow<const J: bool>(n: i64, z: C64, f_m: C64, f_n: C64) -> Option<C64> {
    // Unlike in xsf, avoid f_{n-1}(z) where AMOS flushes it to 0, and an f_n(z) that underflows,
    // as (n + 1) f_n(z) / z then loses precision.
    if f_m == C64::ZERO {
        // DLMF 10.51.2, 10.51.5
        (f_n != C64::ZERO && f_n.is_finite())
            .then(|| n as f64 * f_n / z + sph_bessel_ji_next::<J>(n, z))
    } else if f_n.l1_norm() < f64::MIN_POSITIVE {
        Some(sph_bessel_ji_jac_small::<J>(n, z, f_m))
    } else {
        None
    }
}

/// `f_n'(x) = f_{n-1}(x) - (n + 1) f_n(x) / x` (DLMF 10.51.2, 10.51.5) for `f = j` (`c = -1`)
/// or `f = i` (`c = 1`).
fn sph_bessel_ji_jac<const J: bool>(n: i64, x: f64) -> f64 {
    let (f, c) = if J {
        (sph_bessel_j_f64 as fn(i64, f64) -> f64, -1.0)
    } else {
        (sph_bessel_i_f64 as fn(i64, f64) -> f64, 1.0)
    };
    let nf = n as f64;
    let abs_x = x.abs();

    // Unlike in xsf, the sign is from f_n'(-x) = (-1)^(n+1) f_n'(x), so that it's also right if
    // the product underflows or x = -0.
    if let Some(res) = sph_bessel_jac_tiny::<J>(n, abs_x) {
        return if x.is_sign_negative() {
            neg_if_odd(n - 1, res)
        } else {
            res
        };
    }

    // Unlike in xsf, differentiate the series directly near cylindrical underflow.
    if J && abs_x < MILLER_MIN_X
        && cyl_j_underflows(half(n), abs_x)
        && let Some(res) = sph_bessel_ji_series::<true, true>(n, abs_x)
    {
        return if x < 0.0 { neg_if_odd(n - 1, res) } else { res };
    }

    // Unlike in xsf, use one backward recurrence for both orders below the turning point.
    if J && n <= MILLER_MAX_N + 1 && (MILLER_MIN_X..=nf).contains(&abs_x) {
        let res = sph_bessel_j_backward::<true>(n, abs_x);
        return if x < 0.0 { neg_if_odd(n - 1, res) } else { res };
    }

    // Unlike in xsf, use i_n' = i_{n+1} + n i_n / x (DLMF 10.51.5), free of cancellation, where
    // i_n(x) may come from its series.
    if !J && abs_x <= I_SERIES_MAX_X {
        let f_n = f(n, x);
        if f_n.abs() >= f64::MIN_POSITIVE {
            return f(n.saturating_add(1), x) + nf / x * f_n;
        }
    }

    // Unlike in xsf, share the upward recurrence when both orders of j_n use it, and at
    // n = MILLER_MAX_N + 1, where mixing it with the cylindrical kernel of j_n amplifies their
    // rounding mismatch through cancellation in j_{n-1} - (n + 1) j_n / x near x = n.
    let (f_m, f_n) = if J && (1..=MILLER_MAX_N + 1).contains(&n) && abs_x > nf && abs_x.is_finite()
    {
        let (j_m, j_n) = sph_bessel_j_recur(n, abs_x);
        if x < 0.0 {
            (neg_if_odd(n - 1, j_m), neg_if_odd(n, j_n))
        } else {
            (j_m, j_n)
        }
    } else {
        (f(n.wrapping_sub(1), x), f(n, x))
    };

    // Unlike in xsf, use (2n + 1) f_n' = n f_{n-1} + c (n + 1) f_{n+1} (DLMF 10.51.1, 10.51.4)
    // if f_n(x) underflows, since (n + 1) f_n(x) / x then loses precision.
    if f_n.abs() < f64::MIN_POSITIVE {
        let f_p = f(n.saturating_add(1), x);
        return (nf * f_m + c * np1(n) * f_p) / (2.0 * nf + 1.0);
    }

    let out = f_m - np1(n) * f_n / x;
    if J || out.is_finite() {
        return out;
    }
    // Unlike in xsf, use i_n' = i_{n+1} + n i_n / x (DLMF 10.51.5) if this overflows, with
    // ln(I_(n+1/2)(|x|)) for n i_n / x if only i_n(x) overflows. As i_n' / i_n > 1 - 3 / (2|x|)
    // (from Amos 1974), i_n' overflows where the Debye estimate of i_n does.
    if f_n.is_infinite() && sph_bessel_i_overflows(half(n), abs_x) {
        return nf / x * f_n;
    }
    let f_p = f(n.saturating_add(1), x);
    if f_n.is_infinite() && f_p.is_finite() {
        let m = nf / x * f_n.signum() * (FRAC_PI_2 / abs_x).sqrt();
        f_p + mul_exp(m, crate::bessel_i_ln(half(n), abs_x))
    } else {
        f_p + nf / x * f_n
    }
}

/// Unlike in xsf, the `k`th derivative (0 or 1) of `f_n(z)` of this `kind` next to the imaginary
/// axis, from the functions next to the real axis (DLMF 10.47.10-10.47.13), or `None`
fn sph_turn(kind: Kind, k: i64, n: i64, z: C64) -> Option<C64> {
    let v = (0..=N_MAX).contains(&n).then(|| half(n) - k as f64)?;
    turn_to_real_axis(v, z, |u| {
        let at = |f: [fn(Complex64, i64) -> Complex64; 2]| C64::from(f[k as usize](u.into(), n));
        let j_u = || at([Complex64::sph_bessel_j, Complex64::sph_bessel_j_prime]);
        let y_u = || at([Complex64::sph_bessel_y, Complex64::sph_bessel_y_prime]);
        let i_u = || at([Complex64::sph_bessel_i, Complex64::sph_bessel_i_prime]);
        let k_u = || at([Complex64::sph_bessel_k, Complex64::sph_bessel_k_prime]);
        let h_u = || sqrt_pi_2_div(u) * cyl_hankel_unscaled_c64(half(n), u, 2);
        match kind {
            Kind::J => mul_i_pow(n - k, i_u()),
            Kind::Y => mul_i_pow(-3 - n - k, k_u()) * FRAC_2_PI + mul_i_pow(1 + n - k, i_u()),
            Kind::I => mul_i_pow(n - k, j_u()),
            // k_n from H2 is faster than from j and y, but k_n' would be less accurate.
            Kind::K if k == 0 => mul_i_pow(-2 - n, h_u()) * FRAC_PI_2,
            _ => mul_i_pow(-3 - n, j_u() - C64::I * y_u()) * FRAC_PI_2,
        }
    })
}

/// `i^p z`
pub(crate) fn mul_i_pow(p: i64, z: C64) -> C64 {
    // (two's complement keeps `p mod 4` in the low bits)
    let (re, im) = Quadrant::from_index(p as u64).rotate(z.im, z.re);
    c64(re, im)
}

/// `std::sqrt(M_PI_2 / z)` for complex `z`
fn sqrt_pi_2_div(z: C64) -> C64 {
    (FRAC_PI_2 / z).sqrt()
}

/// `out`, or unlike in xsf, `fallback()` (see [`sph_bessel_overflow`]) where `out` is not finite
fn finite_or(out: C64, fallback: impl FnOnce() -> Option<C64>) -> C64 {
    if out.is_finite() {
        out
    } else {
        fallback().unwrap_or(out)
    }
}

/// `out`, or unlike in xsf, `recover()` where a part of `out` for `n >= 0` is NaN
///
/// For `|z| < pi / 2` each part must also be normal, as `sqrt(pi / 2z) > 1` would scale a part of
/// the cylindrical function that has already underflowed.
fn recover_or(out: C64, n: i64, z: C64, recover: impl FnOnce() -> Option<C64>) -> C64 {
    (n >= 0 && out.is_nan())
        .then(recover)
        .flatten()
        .filter(|f| f.min_component_abs() >= f64::MIN_POSITIVE || z.norm() >= FRAC_PI_2)
        .unwrap_or(out)
}

/// `sqrt(pi / 2z) f_(n + 1/2)(z)`, or its `derivative` with this sign of `f_(n - 1)` (DLMF 10.51.2,
/// 10.51.5), where each part overflows on its own
///
/// `None` if `n < 0` or if that is not accurate enough.
fn sph_bessel_scaled(f: HankelSum, n: i64, derivative: Option<f64>, z: C64) -> Option<C64> {
    // Keep the phase of the square root apart, relative to the nearest axis, as rounding it would
    // lose a much smaller part.
    let quarters = (z.im.atan2(z.re) / FRAC_PI_2).round();
    let w = rotate(z, -0.5 * quarters);
    let turns = ln_dd_c64(w).1 / (Dd::FRAC_PI_2 * -4.0);
    // Turns that underflow have lost their digits.
    if n < 0 || w.im != 0.0 && turns.hi.abs() < f64::MIN_POSITIVE {
        return None;
    }
    let f = f.times(FRAC_PI_2.sqrt() / z.norm().sqrt(), turns - 0.25 * quarters);
    let (nf, d) = (n as f64, 2.0 * n as f64 + 1.0);
    let shifts = match derivative {
        Some(sign) => &[(sign * nf / d, -1.0), (-(nf + 1.0) / d, 1.0)][..],
        None => &[(1.0, 0.0)],
    };
    recover_bessel(f, half(n), shifts, z, C64::ZERO)
}

/// Unlike in xsf, `j_n(z)` or `y_n(z)`, or their `derivative`, from [`sph_bessel_scaled`]
fn sph_bessel_jy_scaled(f: HankelSum, n: i64, z: C64, derivative: bool) -> Option<C64> {
    let mirror = |w: C64| if z.im < 0.0 { w.conj() } else { w };
    sph_bessel_scaled(f, n, derivative.then_some(1.0), mirror(z)).map(mirror)
}

/// [`sph_bessel_jy_scaled`] for `k_n(z)`, at `iz`, with the phase of `sqrt(pi / 2z)` apart
fn sph_bessel_k_scaled(n: i64, z: C64, derivative: bool) -> Option<C64> {
    let mirror = |w: C64| if z.im < 0.0 { w } else { w.conj() };
    let f = K_FROM_H.times(1.0, Dd::new(0.25));
    let w = c64(z.im.abs(), z.re);
    sph_bessel_scaled(f, n, derivative.then_some(-1.0), w).map(mirror)
}

// Share the overflow result for order n.
fn sph_bessel_yk_jac(
    n: i64,
    z: C64,
    f: C64,
    previous: impl FnOnce() -> C64,
    overflow: impl FnOnce() -> Option<(C64, C64)>,
) -> C64 {
    let differentiate = |f| previous() - c64(np1(n), 0.0) * f / z;
    if f.is_finite() {
        return finite_or(differentiate(f), || overflow().map(|(_, df)| df));
    }
    match overflow() {
        Some((f, df)) if !f.is_finite() || f == C64::ZERO => df,
        Some((f, df)) => finite_or(differentiate(f), || Some(df)),
        None => differentiate(f),
    }
}

// Signed infinities from the leading Laurent terms near a coordinate axis.
fn sph_bessel_tiny_overflow(n: i64, z: C64, m: i32, s: f64) -> Option<(C64, C64)> {
    let p = n + 1;
    // |z| < 2^(m + 1), and |b/a| >= 2^-1074 for nonzero b below.
    // Reserve two bits for the smaller projection and one for the Laurent tail, whose terms
    // share the angular factor and stay below half the leading one, also for the derivative.
    if -i64::from(m + 1) * p < i64::from(f64::MAX_EXP - MIN_SUBNORMAL_EXP + 3) {
        return None;
    }
    let imaginary = z.im.abs() > z.re.abs();
    let (a, b) = if imaginary {
        (z.im, -z.re)
    } else {
        (z.re, z.im)
    };
    let t = -b / a;
    // For both powers, the smaller projection is at least |b/a| / 4.
    if b == 0.0 || t.abs() * (p + 1) as f64 > 0.25 {
        return None;
    }
    // For an imaginary dominant component, rotate back by (-i)^p.
    let signs = |p, weight| {
        let re = neg_if_odd(if a < 0.0 { p } else { 0 }, f64::INFINITY.copysign(weight));
        mul_i_pow(if imaginary { -p } else { 0 }, c64(re, re * t.signum()))
    };
    Some((signs(p, s), signs(p + 1, -s)))
}

/// `(f_n(z), f_n'(z))` for complex `z` where AMOS overflows or fails, by the upward recurrence
/// `f_(k+1) = (2k + 1) f_k / z + s f_(k-1)` from `g_k = z exp(x) f_k` at `k = -1, 0`, and
/// `f_n' = -s f_(n-1) - (n + 1) f_n / z`, for `j_n` and `y_n` (`s = -1`, `x = -|Im z|`, DLMF
/// 10.51.1 and 10.51.2) and `k_n` (`s = 1`, `x = Re z`, DLMF 10.51.4 and 10.51.5).
///
/// `None` unless `0 <= n <= N_MAX`, `z` is finite and nonzero, and the rounding errors grow by at
/// most `GROWTH_MAX`, about `exp(min(-2x, n (n + 1) / |z|))` (a measured heuristic), as the other
/// solution grows faster for `x < 0`. A part is NaN unless its error interval overflows, or is
/// finite with at least half of its digits correct, as an overflowing part can mask it, e.g.
/// `Re y_0(2^-1074 + 1420 i)` with `Im y_0 = inf`.
fn sph_bessel_overflow(
    n: i64,
    z: C64,
    r: f64,
    s: f64,
    g_m1: C64,
    g_0: C64,
    x: f64,
) -> Option<(C64, C64)> {
    // Past `2^+-E_MAX`, any nonzero part of the result over- or underflows
    const E_MAX: i64 = 1 << 13;
    // The limits on the steps and on the error growth
    const GROWTH_MAX: f64 = 1024.0;

    // The binary exponent of the larger part
    #[inline]
    fn exp2(g: C64) -> i32 {
        let a = g.linf_norm();
        if a >= f64::MIN_POSITIVE {
            binary_exponent(a) + 1
        } else {
            frexp_f64(a).1
        }
    }

    // `(f_0, f_1)` in units of `2^(e - m)`, rescaled so that all parts are below 1, and the new `e`
    #[allow(clippy::inline_always)]
    #[inline(always)] // Avoid two calls per recurrence step.
    fn rescale(f_0: C64, f_1: C64, e: i64, m: i32) -> (C64, C64, i64) {
        let de = exp2(f_0).max(exp2(f_1));
        let (f_0, f_1) = if (f64::MIN_EXP - 1..f64::MAX_EXP).contains(&-de) {
            let factor = pow2(-de);
            (f_0 * factor, f_1 * factor)
        } else {
            (f_0.ldexp(-de), f_1.ldexp(-de))
        };
        (f_0, f_1, e + i64::from(de - m))
    }

    let growth = (-2.0 * x).min(n as f64 * np1(n) / r);
    if !((0..=N_MAX).contains(&n) && r > 0.0 && z.is_finite() && growth <= GROWTH_MAX.ln()) {
        return None;
    }

    // `1 / z = 2^-m / w`, as `1 / z` overflows for tiny `z`
    let m = exp2(z).min(0);
    if r <= SQRT_EPSILON
        && let Some(infs) = sph_bessel_tiny_overflow(n, z, m, s)
    {
        return Some(infs);
    }
    let w = z.ldexp(-m);
    let rw = C64::ONE / w;
    // The partwise bound `|a b|` for `a >= 0`
    let abs_mul = |a: C64, b: C64| {
        let (re, im) = (b.re.abs(), b.im.abs());
        c64(a.re * re + a.im * im, a.re * im + a.im * re)
    };
    // An underflow, in units of `2^de`
    let tiny = |de: i64| {
        let bit = de.min(0) + i64::from(f64::MANTISSA_DIGITS - 1);
        let t = if bit < 0 {
            0.0
        } else {
            f64::from_bits(1 << bit)
        };
        c64(t, t)
    };
    let rescale = |f_0, f_1, e| rescale(f_0, f_1, e, m);

    // Past `|x| = AMOS_MAX_ORDER`, any nonzero part over- or underflows, as `|z| >= |x|` then
    // exceeds `n (n + 1)`
    let x = x.clamp(-AMOS_MAX_ORDER, AMOS_MAX_ORDER);
    // `exp(-x) = 2^q exp(t)` for `|t| <= ln(2) / 2` (reduced in double-double), so that only the
    // final `ldexp` can overflow
    let q = (-x * LOG2_E).round();
    let exp_t = (-f64::from(Dd::LN_2 * q + x)).exp();
    // The error is the smaller of the normwise `tol |f|` and the partwise `tol_a |a / z|`
    let [tol, tol_a] = [GROWTH_MAX, OVERFLOW_ROUNDINGS].map(|c| c * np1(n) * f64::EPSILON);
    // `p 2^e exp(t)` for a part, with its own scale so that a subnormal one rounds only once
    let part = |p: f64, err: f64, e: i64| {
        // Unlike in xsf, preserve the exact axial zeros of `f_n(iy)`.
        let axial = |a: C64, b: C64| a.re == 0.0 && b.im == 0.0;
        if p == 0.0 && z.re == 0.0 && (axial(g_m1, g_0) || axial(g_0, g_m1)) {
            return p;
        }
        let (p, ep) = frexp_f64(p);
        let (err, e) = (err.ldexp(-ep), (e + i64::from(ep)).clamp(-E_MAX, E_MAX) as i32);
        let [lo, hi] = [-err, err].map(|d| ((p.abs() + d) * exp_t).ldexp(e).is_finite());
        if p.abs() >= err && (!lo || hi && err <= SQRT_EPSILON * p.abs()) {
            (p * exp_t).ldexp(e)
        } else {
            f64::NAN
        }
    };
    // Unlike in xsf, use the first two Laurent terms on tiny diagonals.
    // Successive terms lie on perpendicular axes when the leading term is axial.
    if r <= SQRT_EPSILON && z.re.abs() == z.im.abs() {
        let (p, e) = (0..n).fold((g_0.re * rw, q as i64 - i64::from(m)), |(p, e), k| {
            let (_, p, e) = rescale(C64::ZERO, (2 * k + 1) as f64 * p * rw, e);
            (p, e)
        });
        let w2 = w * w;
        let c = -s / (2.0 * (2.0 * n as f64 - 1.0));
        let eval = |p: C64, e: i64, c: f64| {
            let a = c * p * w2;
            let component = |p: f64, a: f64| {
                let (v, e) = if p == 0.0 {
                    (a, e + 2 * i64::from(m))
                } else {
                    (p, e)
                };
                part(v, tol_a * v.abs(), e)
            };
            c64(component(p.re, a.re), component(p.im, a.im))
        };
        let nf = np1(n);
        return Some((eval(p, e, c), eval(-nf * p * rw, e - i64::from(m), c * (nf - 2.0) / nf)));
    }

    // `g_k` in units of `2^e`, so that only the result overflows (all `n` steps, as each one turns
    // the phase), and its partwise bound `a_k >= |g_k|` plus the underflow, in units of `2^e_a` as
    // it can grow much faster
    let [a_m1, a_0] = [g_m1, g_0].map(|g| c64(g.re.abs(), g.im.abs()) + tiny(0));
    let init = ((g_m1, g_0, 0), (a_m1, a_0, 0));
    let ((g_m1, g_0, e), (a_m1, a_0, e_a)) =
        (0..n).fold(init, |((g_m1, g_0, e), (a_m1, a_0, e_a)), k| {
            let (c, t) = ((2 * k + 1) as f64, tiny(e - e_a));
            (
                rescale(g_0.ldexp(m), c * g_0 * rw + s * g_m1.ldexp(m), e),
                rescale(a_0.ldexp(m) + t, c * abs_mul(a_0, rw) + a_m1.ldexp(m) + t, e_a),
            )
        });

    // `1 / z = 2^-m_z r_z` with `|r_z|` near 1, as `g / z` can underflow partwise for huge `z`
    let m_z = exp2(z);
    let r_z = C64::ONE / z.ldexp(-m_z);
    // `f = g 2^e exp(-x) / z`, with the error from `a 2^e_a`
    let d_a = e_a - e;
    let scale = |g: C64, a: C64, e: i64| {
        let de = exp2(g);
        let a =
            (abs_mul(a, r_z) + tiny(-d_a)).ldexp((d_a - i64::from(de)).clamp(-E_MAX, E_MAX) as i32);
        let g = g.ldexp(-de) * r_z;
        let min = tol * g.linf_norm();
        let e = e + i64::from(de - m_z) + q as i64;
        c64(part(g.re, min.min(tol_a * a.re), e), part(g.im, min.min(tol_a * a.im), e))
    };
    let dg = -s * g_m1.ldexp(m) - np1(n) * g_0 * rw;
    let da = a_m1.ldexp(m) + np1(n) * abs_mul(a_0, rw);
    Some((scale(g_0, a_0, e), scale(dg, da, e - i64::from(m))))
}

/// `a b / x`, or unlike in xsf, `(a / x) b` where the product alone may have overflowed
#[inline]
fn mul_div(a: f64, b: f64, x: f64) -> f64 {
    let res = a * b / x;
    if res.is_infinite() { a / x * b } else { res }
}

/// `f_n(x)` for `n >= 0` and `x > 0`, from `f_0 = s0` and `f_1 = s1` by the upward recurrence
/// `f_(k+1) = (2k + 1) f_k / x - f_(k-1)` of `j_n` and `y_n` (DLMF 10.51.1), which stops at the
/// first infinite `f_k`.
///
/// Unlike in xsf, also return the preceding value, or `f_0` for `n = 0`, and share this between
/// `j_n` and `y_n`.
#[inline]
fn sph_bessel_recur(n: i64, x: f64, mut s0: f64, mut s1: f64) -> (f64, f64) {
    if n == 0 {
        return (s0, s0);
    }

    // If s1 overflows (tiny x, only for y_n), so does y_n(x); if s0 does too, the recurrence would
    // give inf - inf.
    if n == 1 || s1.is_infinite() {
        return (s0, s1);
    }

    let mut i: i64 = 0;
    while i < n - 1 {
        let c = (2 * i + 3) as f64;
        let mut sn = c * s1 / x - s0;
        if sn.is_infinite() {
            // Unlike in xsf, divide first, as the product alone can overflow.
            sn = c / x * s1 - s0;
            if sn.is_infinite() {
                // Overflow occurred already: terminate recurrence.
                return (s1, sn);
            }
        }
        (s0, s1) = (s1, sn);
        i += 1;
    }

    (s0, s1)
}

/// `(j_{n-1}(x), j_n(x))` by upward recurrence (stable for `x > n`), or `(j_0(x), j_0(x))` for
/// `n = 0`.
#[inline]
fn sph_bessel_j_recur(n: i64, x: f64) -> (f64, f64) {
    let s0 = x.sin() / x;
    sph_bessel_recur(n, x, s0, (s0 - x.cos()) / x)
}

/// `(j_{n-1}(z), j_n(z))` as in [`sph_bessel_j_recur`], or `(j_0(z), j_0(z))` for `n = 0`, or
/// `None` unless `0 <= n <= RECUR_MAX_N`, `|z| > 2n` (so that the coefficients `(2k + 1) / z` stay
/// below 1), `sin z` is finite, the estimated error amplification `exp(min(2 |Im z|, n (n + 1) /
/// |z|))` of [`sph_bessel_overflow`] is at most `e`, and AMOS would use neither its power series
/// nor its large-argument expansion
fn sph_bessel_j_recur_c64(n: i64, z: C64) -> Option<(C64, C64)> {
    let nf = n as f64;
    // max(|Re z|, |Im z|) <= max(n, 1) implies |z| <= 2n or |z| <= 2, where AMOS uses its power
    // series; test it first, as z.norm() is slower.
    if !(0..=RECUR_MAX_N).contains(&n) || z.re.abs().max(z.im.abs()) <= nf.max(1.0) {
        return None;
    }
    let r = z.norm();
    let growth = (2.0 * z.im.abs()).min(nf * np1(n) / r);
    let stable = r > 2.0 * nf && growth <= 1.0 && z.re.is_finite() && z.im.abs() < MAXLOG;
    (stable && !amos::ji_uses_series_or_large_argument(r, nf + 0.5)).then(|| {
        let j_0 = z.sin() / z;
        let j_1 = if n == 0 { j_0 } else { (j_0 - z.cos()) / z };
        (1..n).fold((j_0, j_1), |(s0, s1), k| (s1, (2 * k + 1) as f64 * s1 / z - s0))
    })
}

/// `j_n'(z) = j_{n-1}(z) - (n + 1) j_n(z) / z` (DLMF 10.51.2) from [`sph_bessel_j_recur_c64`]
fn sph_bessel_j_jac_recur_c64(n: i64, z: C64) -> Option<C64> {
    sph_bessel_j_recur_c64(n, z).map(|(f_m, f_n)| f_m - c64(np1(n), 0.0) * f_n / z)
}

// Unlike in xsf, use Miller's backward recurrence for moderate n and x <= n.
fn sph_bessel_j_backward<const DERIVATIVE: bool>(n: i64, x: f64) -> f64 {
    // Recur on x^(m - k) j_k without divisions.
    let m = n + MILLER_EXTRA_STEPS;
    let (x2, x2_lo) = two_prod(x, x);
    // step(k) returns (u_k, u_(k-1)). It intentionally skips Dd renormalization at each step.
    let step = |k: i64, hi: Dd, lo: Dd, above_target| {
        let c = (2 * k + 1) as f64;
        // For k >= n, u_k >= n * u_(k+1) and u_k >= 1 by induction.
        let prod = if above_target {
            two_prod_split
        } else {
            two_prod
        };
        let (p, dp) = prod(c, lo.hi);
        let (q, dq) = prod(x2, hi.hi);
        let (s, ds) = if above_target {
            quick_two_sum(p, -q)
        } else {
            two_sum(p, -q)
        };
        let next = dd(s, ds + (dp - dq) + (c * lo.lo - x2 * hi.lo - x2_lo * hi.hi));
        (lo, next)
    };
    let (mut hi, mut lo) = (Dd::ZERO, Dd::ONE);
    for k in (n..=m).rev() {
        (hi, lo) = step(k, hi, lo, true);
    }
    let target = if DERIVATIVE { lo - hi * np1(n) } else { hi };
    for k in (1..n).rev() {
        (hi, lo) = step(k, hi, lo, false);
    }
    let (sin, cos) = x.sin_cos();
    let j0 = sin / x;
    let j1 = (j0 - cos) / x;
    // Normalize with the larger seed and undo the power of x.
    let order = n - i64::from(DERIVATIVE);
    let (seed, reference, power) = if j0.abs() >= j1.abs() {
        (lo, j0, order)
    } else {
        (hi, j1, order - 1)
    };
    (target / seed * x.powf(power as f64) * reference).hi
}

// Bound the Airy and ascending-series factors (using Stirling for the series).
// Compare their decay exponents to the half-least-subnormal cutoff.
#[inline]
fn cyl_j_underflows(v: f64, x: f64) -> bool {
    x < 1.0 && v > 21.0 && {
        // Step down one float in case division rounded up.
        let e = binary_exponent((2.0 * v / x).next_down());
        v * (f64::from(e) * LN_2 - 1.0) > f64::from(1 - MIN_SUBNORMAL_EXP) * LN_2
    }
}

fn sph_bessel_j_f64(n: i64, x: f64) -> f64 {
    if x.is_nan() {
        x
    } else if n < 0 {
        f64::NAN
    } else if x.is_sign_negative() {
        // For real negative x, the principal-branch product
        // sqrt(M_PI_2/x) * J_{n+1/2}(x) introduces a spurious sign relative
        // to the (entire) function j_n. Use the reflection identity
        // j_n(-x) = (-1)^n * j_n(x) explicitly (DLMF 10.47.14).
        // Unlike in xsf, also at x = -0.
        neg_if_odd(n, sph_bessel_j_f64(n, -x))
    } else if x.is_infinite() {
        0.0
    } else if x == 0.0 {
        if n == 0 { 1.0 } else { 0.0 }
    } else if x < 1.0 && x * x < (n as f64 + 1.5) * f64::EPSILON {
        // Avoid underflow of J_{n + 1/2}(x) as in sph_bessel_i; the first correction term,
        // -x^2 / (4n + 6) (https://dlmf.nist.gov/10.53.E1), is below eps / 4 here.
        // x < 1 keeps the product from overflowing for huge n.
        if tiny_product_is_zero(n, x) {
            0.0
        } else {
            sph_bessel_tiny(n, x, 1.0)
        }
    } else if n > MILLER_MAX_N || n > 0 && n as f64 >= x {
        // Unlike in xsf, also for x > n > MILLER_MAX_N, where the upward recurrence is less
        // accurate and takes O(n) steps.
        if n <= MILLER_MAX_N && x >= MILLER_MIN_X {
            sph_bessel_j_backward::<false>(n, x)
        } else {
            let v = half(n);
            // Unlike in xsf, skip the cylindrical kernel when its factors underflow.
            let jv = if cyl_j_underflows(v, x) {
                0.0
            } else {
                cyl_bessel_j_f64(v, x)
            };
            // Unlike in xsf, use the power series if J_{n + 1/2}(x) underflows.
            if jv.abs() < f64::MIN_POSITIVE
                && let Some(res) = sph_bessel_ji_series::<true, false>(n, x)
            {
                res
            } else {
                (FRAC_PI_2 / x).sqrt() * jv
            }
        }
    } else {
        sph_bessel_j_recur(n, x).1
    }
}

fn sph_bessel_j_c64<const RECOVER: bool>(n: i64, z: C64) -> C64 {
    if z.is_nan() {
        z
    } else if n < 0 {
        C64::NAN_RE
    } else if z.re.is_infinite() {
        // https://dlmf.nist.gov/10.52.E3
        if z.is_real() {
            C64::ZERO
        } else {
            c64(1.0, 1.0) * f64::INFINITY
        }
    } else if z == C64::ZERO {
        if n == 0 { C64::ONE } else { C64::ZERO }
    } else if z.is_real() && z.re < 0.0 {
        // For real negative z, the principal-branch product introduces a spurious sign.
        // Use j_n(-z) = (-1)^n * j_n(z) (DLMF 10.47.14).
        neg_if_odd(n, sph_bessel_j_c64::<RECOVER>(n, c64(-z.re, 0.0)))
    } else if z.is_real() && n <= N_MAX {
        // Unlike in xsf, use real j on the real axis.
        c64(sph_bessel_j_f64(n, z.re), 0.0)
    } else if !z.is_real() && z.is_finite() && z.norm() > AMOS_MAX_ORDER {
        // Unlike in xsf, recur upward beyond the AMOS argument limit.
        sph_bessel_jy_overflow::<true>(n, z).map_or(C64::NAN, |f| f.0)
    } else if let Some((_, f)) = sph_bessel_j_recur_c64(n, z) {
        // Unlike in xsf, recur upward where AMOS loses accuracy and the recurrence does not.
        f
    } else {
        let out = sph_bessel_ji_c64::<true>(n, z, || {
            sph_bessel_jy_taylor(0, n, z, sph_bessel_j_f64)
                .unwrap_or_else(|| sqrt_pi_2_div(z) * cyl_bessel_j_c64(half(n), z))
        });
        if z.is_real() {
            c64(out.re, 0.0) // Small imaginary part is spurious
        } else if RECOVER {
            // Unlike in xsf, recur upward where the cylindrical J overflows but j_n(z) does not.
            let out = finite_or(out, || {
                let (f, _) = sph_bessel_jy_overflow::<true>(n, z)?;
                f.is_finite().then_some(f)
            });
            recover_or(out, n, z, || sph_bessel_jy_scaled(J_FROM_H, n, z, false))
        } else {
            out
        }
    }
}

fn sph_bessel_j_jac_f64(n: i64, z: f64) -> f64 {
    if n == 0 {
        -sph_bessel_j_f64(1, z)
    } else {
        sph_bessel_ji_jac::<true>(n, z)
    }
}

fn sph_bessel_j_jac_c64(n: i64, z: C64) -> C64 {
    if n == 0 {
        -sph_bessel_j_c64::<true>(1, z)
    } else if (1..=N_MAX).contains(&n) && z.is_real() && z.re.is_finite() {
        // Unlike in xsf, use real j' on the real axis.
        c64(sph_bessel_j_jac_f64(n, z.re), 0.0)
    } else if z.is_finite() && z.norm() > AMOS_MAX_ORDER {
        // Unlike in xsf, recur upward beyond the AMOS argument limit.
        sph_bessel_jy_overflow::<true>(n, z).map_or(C64::NAN, |f| f.1)
    } else if n > 0 && z.norm_sqr() < 1.0 {
        // Unlike in xsf, use DLMF 10.51.1 for |z| < 1, as 10.51.2 cancels there.
        sph_bessel_ji_jac_small::<true>(n, z, sph_bessel_j_c64::<false>(n - 1, z))
    } else if let Some(res) = sph_bessel_j_jac_recur_c64(n, z) {
        // Unlike in xsf, recur upward where AMOS loses accuracy.
        res
    } else if let Some(res) = sph_bessel_jy_taylor(1, n, z, sph_bessel_j_f64) {
        res
    } else {
        let (f_m, f_n) =
            (sph_bessel_j_c64::<false>(n.wrapping_sub(1), z), sph_bessel_j_c64::<false>(n, z));
        // DLMF 10.51.2
        sph_bessel_ji_jac_underflow::<true>(n, z, f_m, f_n).unwrap_or_else(|| {
            // Unlike in xsf, recur upward where this overflows but j_n'(z) does not.
            let out = finite_or(f_m - c64(np1(n), 0.0) * f_n / z, || {
                let (_, df) = sph_bessel_jy_overflow::<true>(n, z)?;
                df.is_finite().then_some(df)
            });
            recover_or(out, n, z, || sph_bessel_jy_scaled(J_FROM_H, n, z, true))
        })
    }
}

fn sph_bessel_y_f64(n: i64, x: f64) -> f64 {
    if x.is_nan() {
        x
    } else if n < 0 {
        f64::NAN
    } else if x < 0.0 {
        -neg_if_odd(n, sph_bessel_y_f64(n, -x))
    } else if x.is_infinite() {
        0.0
    } else if x == 0.0 {
        f64::NEG_INFINITY
    } else {
        let s0 = -x.cos() / x;
        sph_bessel_recur(n, x, s0, (s0 - x.sin()) / x).1
    }
}

fn sph_bessel_y_c64<const RECOVER: bool>(n: i64, z: C64) -> C64 {
    if z.is_nan() {
        z
    } else if n < 0 {
        C64::NAN_RE
    } else if z == C64::ZERO {
        // https://dlmf.nist.gov/10.52.E2
        C64::NAN_RE
    } else if z.re.is_infinite() {
        // https://dlmf.nist.gov/10.52.E3
        if z.is_real() {
            C64::ZERO
        } else {
            c64(1.0, 1.0) * f64::INFINITY
        }
    } else if z.is_real() {
        c64(sph_bessel_y_f64(n, z.re), 0.0)
    } else if let Some(f) = sph_bessel_jy_taylor(0, n, z, sph_bessel_y_f64) {
        f
    } else {
        let out = sqrt_pi_2_div(z) * cyl_bessel_y_c64(half(n), z);
        if RECOVER {
            let out = finite_or(out, || sph_bessel_jy_overflow::<false>(n, z).map(|f| f.0));
            recover_or(out, n, z, || sph_bessel_jy_scaled(Y_FROM_H, n, z, false))
        } else {
            out
        }
    }
}

/// [`sph_bessel_overflow`] of `j_n` from `j_(-1) = -y_0` and `j_0`, or of `y_n` from
/// `y_(-1) = j_0` and `y_0`
fn sph_bessel_jy_overflow<const J: bool>(n: i64, z: C64) -> Option<(C64, C64)> {
    // `sin z` and `cos z` times `exp(-|y|)`, as they overflow for `|y| > 710`
    let (y, (sin_x, cos_x)) = (z.im.abs(), z.re.sin_cos());
    // `cosh(y) exp(-|y|)` and `sinh(y) exp(-|y|)`
    let (ch, sh) = ((1.0 + (-2.0 * y).exp()) / 2.0, (-(-2.0 * y).exp_m1() / 2.0).copysign(z.im));
    let (sin_z, cos_z) = (c64(sin_x * ch, cos_x * sh), c64(cos_x * ch, -sin_x * sh));
    let (g_m1, g_0) = if J { (cos_z, sin_z) } else { (sin_z, -cos_z) };
    sph_bessel_overflow(n, z, z.norm(), -1.0, g_m1, g_0, -y)
}

fn sph_bessel_y_jac_f64(n: i64, x: f64) -> f64 {
    if n == 0 {
        return -sph_bessel_y_f64(1, x);
    }

    // DLMF 10.51.2; y_{n-1}(x) is negligible if the second term overflows, so avoid inf - inf.
    let res = -mul_div(np1(n), sph_bessel_y_f64(n, x), x);
    if res.is_infinite() {
        return res;
    }

    sph_bessel_y_f64(n.wrapping_sub(1), x) + res
}

fn sph_bessel_y_jac_c64(n: i64, x: C64) -> C64 {
    if x.is_real() && x.re != 0.0 {
        // Real z: avoid nan + nan j where y_n(z) overflows; complex 0 still gives nan.
        c64(sph_bessel_y_jac_f64(n, x.re), 0.0)
    } else if n == 0 {
        -sph_bessel_y_c64::<true>(1, x)
    } else if let Some(res) = sph_bessel_jy_taylor(1, n, x, sph_bessel_y_f64) {
        res
    } else {
        let out = sph_bessel_yk_jac(
            n,
            x,
            sph_bessel_y_c64::<false>(n, x),
            || sph_bessel_y_c64::<true>(n.wrapping_sub(1), x),
            || sph_bessel_jy_overflow::<false>(n, x),
        );
        recover_or(out, n, x, || sph_bessel_jy_scaled(Y_FROM_H, n, x, true))
    }
}

fn sph_bessel_i_f64(n: i64, x: f64) -> f64 {
    if x.is_nan() {
        x
    } else if n < 0 {
        f64::NAN
    } else if x.is_sign_negative() {
        // Unlike in xsf, also at x = -0.
        neg_if_odd(n, sph_bessel_i_f64(n, -x))
    } else if x == 0.0 {
        // https://dlmf.nist.gov/10.52.E1
        if n == 0 { 1.0 } else { 0.0 }
    } else if x.is_infinite() {
        // https://dlmf.nist.gov/10.49.E8
        if x == f64::NEG_INFINITY {
            pow_m1(n) * f64::INFINITY
        } else {
            f64::INFINITY
        }
    } else if x * x < (n as f64 + 1.5) * f64::EPSILON {
        // Computing i_n through I_{n + 1/2} can underflow before multiplication
        // by the spherical normalization.  In the tiny-x region, use the leading
        // term of the power series i_n(x) = x^n / (2n + 1)!! * (1 + O(x^2)).
        // The cutoff bounds the omitted first correction by roughly eps / 4.
        sph_bessel_tiny(n, x, 1.0)
    } else if n < 50
        && x <= I_SERIES_MAX_X
        && let Some(res) = sph_bessel_ji_series::<false, false>(n, x)
    {
        // Unlike in xsf, sum the series where `iv` uses Temme's series for K. Above order 50, `iv`
        // uses a uniform expansion, which beats the rounding error accumulated in x^n / (2n + 1)!!.
        res
    } else {
        let (v, c) = (half(n), (FRAC_PI_2 / x).sqrt());
        // Unlike in xsf, skip I for clear overflow. Only test the Debye term early away from
        // cancellation: v η = x - integral_0^v asinh(s/x) ds >= x - v^2/(2x) (DLMF 10.41.7).
        if x * (x - MAXLOG) > 0.5 * v * v && sph_bessel_i_overflows(v, x) {
            return f64::INFINITY;
        }
        let out = c * crate::bessel_i(v, x);
        // Unlike in xsf, use ln(I_(n+1/2)(x)) where AMOS overflows before i_n(x) does.
        // The leading Debye term skips the true overflow of i_n(x).
        if out.is_finite() || sph_bessel_i_overflows(v, x) {
            out
        } else {
            mul_exp(c, crate::bessel_i_ln(v, x))
        }
    }
}

/// Whether the leading Debye term (DLMF 10.41.3) of `ln i_n(x)` for `v = n + 1/2` and `x > 0`
/// exceeds `MAXLOG + 1`, as its corrections (DLMF 10.41.10) stay far below 1
fn sph_bessel_i_overflows(v: f64, x: f64) -> bool {
    let p = v.hypot(x);
    p + v * (x / (v + p)).ln() - 0.5 * (4.0 * p * x).ln() > MAXLOG + 1.0
}

fn sph_bessel_i_c64(n: i64, z: C64) -> C64 {
    if z.is_nan() {
        z
    } else if n < 0 {
        C64::NAN_RE
    } else if z.norm() == 0.0 {
        // https://dlmf.nist.gov/10.52.E1
        if n == 0 { C64::ONE } else { C64::ZERO }
    } else if z.re.is_infinite() || z.im.is_infinite() {
        // https://dlmf.nist.gov/10.52.E5
        if !z.is_real() {
            C64::NAN_RE
        } else if z.re == f64::NEG_INFINITY {
            c64(pow_m1(n) * f64::INFINITY, 0.0)
        } else {
            C64::INFINITY
        }
    } else if z.is_real() && n <= N_MAX && z.re.abs() > AMOS_MAX_ORDER {
        // Unlike in xsf, use real i beyond the AMOS argument limit.
        c64(sph_bessel_i_f64(n, z.re), 0.0)
    } else if z.is_real() && z.re < 0.0 {
        // i_n(-z) = (-1)^n * i_n(z); see sph_bessel_j note above.
        neg_if_odd(n, sph_bessel_i_c64(n, c64(-z.re, 0.0)))
    } else if z.re < 0.0 && is_next_to_real_axis(half(n), z) {
        // Unlike in xsf, also reflect next to the real axis, as the rotation in AMOS loses the
        // smaller part.
        neg_if_odd(n, sph_bessel_i_c64(n, -z))
    } else if n <= N_MAX && z.norm() > AMOS_MAX_ORDER {
        // Unlike in xsf, use i_n(z) = i^-n j_n(iz) (DLMF 10.47.12) beyond the AMOS argument limit.
        mul_i_pow(-(n % 4), sph_bessel_j_c64::<false>(n, mul_i_pow(1, z)))
    } else if let Some((_, f)) = sph_bessel_j_recur_c64(n, mul_i_pow(1, z)) {
        // Unlike in xsf, use i_n(z) = i^-n j_n(iz) where the recurrence of j_n beats AMOS.
        mul_i_pow(-(n % 4), f)
    } else {
        let out = sph_bessel_ji_c64::<false>(n, z, || {
            let v = half(n);
            sqrt_pi_2_div(z) * keep_small_part_i(cyl_bessel_i_c64(v, z), v, z, 1)
        });
        // Unlike in xsf, unscale e^-|Re z| i_n(z) where AMOS overflows.
        finite_or(out, || sph_bessel_i_unscale(z, || sph_bessel_ie(n, z)))
    }
}

/// `e^-|Re z| i_n(z)`, with `i_n(-z) = (-1)^n i_n(z)` for `Re z < 0`, or `None` if it underflowed
fn sph_bessel_ie(n: i64, z: C64) -> Option<C64> {
    if z.re < 0.0 {
        sph_bessel_ie(n, -z).map(|w| neg_if_odd(n, w))
    } else {
        Some(sqrt_pi_2_div(z) * cyl_bessel_ie_c64(half(n), z))
            .filter(|w| w.linf_norm() >= f64::MIN_POSITIVE)
    }
}

/// `e^|Re z| w()`, with NaN for an underflowed part off the real axis, or `None` if `w()` is
/// `None` or `|Re z|` is too large to recover a finite part from a normal one
fn sph_bessel_i_unscale(z: C64, w: impl FnOnce() -> Option<C64>) -> Option<C64> {
    let x = z.re.abs();
    let part = |p: f64| {
        if p.is_normal() || z.im == 0.0 {
            p
        } else {
            f64::NAN
        }
    };
    (x <= MAXLOG - f64::MIN_POSITIVE.ln())
        .then(w)
        .flatten()
        .map(|w| c64(part(w.re), part(w.im)).mul_exp(x))
}

/// Unlike in xsf, recover lost phases and overflowed results with the Debye expansion (DLMF
/// 10.41.3, 10.41.12). Only recover the final result so the real derivative fallback still applies.
fn sph_bessel_i_debye<const DERIVATIVE: bool>(n: i64, z: C64, out: C64) -> C64 {
    // Target ten digits per part unless its lower bound overflows.
    const REL_TOL: f64 = 1e-10;

    let v = half(n);
    let x = z.re.abs();
    let tiny = z.im.abs() < f64::MIN_POSITIVE.sqrt();
    // AMOS can lose a subnormal phase or return a spurious infinity for tiny Im z.
    let lost_phase = z.im.is_subnormal() || tiny && out.im.is_infinite();
    if !out.is_nan() && !lost_phase {
        return out;
    }
    // Both are bounded by exp(x) (DLMF 10.47.12, 10.54.2). Stay away from +-i v and within the AMOS
    // precision limit.
    if n < 0 || !z.is_finite() || x < MAXLOG || z.im.abs() > x || v.max(x) > AMOS_MAX_ORDER.sqrt() {
        return out;
    }
    // Keep each finite part if recovery is uncertain or agrees within tolerance.
    let select = |original: f64, recovered: f64| {
        let agrees = (original - recovered).abs() <= REL_TOL * recovered.abs();
        if original.is_finite() && (recovered.is_nan() || recovered.is_finite() && agrees) {
            original
        } else {
            recovered
        }
    };
    let restore = |y: C64| {
        let parity = n + i64::from(DERIVATIVE);
        let y = if z.re < 0.0 { neg_if_odd(parity, y) } else { y };
        c64(select(out.re, y.re), select(out.im, y.im))
    };
    let w = if z.re < 0.0 { -z } else { z };
    if tiny {
        // f(x + iy) = f(x) + iy f'(x) to working precision. Keep both words until each component
        // has its final exponent, even for subnormal y.
        let log_i = bessel_i_ln_debye_dd(v, x);
        let (r, k) = split_exp(log_i, 0);
        let i = (Dd::FRAC_PI_2 / x).sqrt() * r.exp();
        let nx = Dd::new(n as f64) / x;
        // DLMF 10.51.5 and 10.47.2.
        let di = i * ((bessel_i_ln_debye_dd(v + 1.0, x) - log_i).exp() + nx);
        let (f, df) = if DERIVATIVE {
            (di, (Dd::ONE + nx * np1(n) / x) * i - 2.0 * di / x)
        } else {
            (i, di)
        };
        let (m, e) = frexp_f64(w.im);
        return restore(c64(f.ldexp_rounded(k), (df * m).ldexp_rounded(k + e)));
    }
    let recover = || {
        let (a, e) = amos::debye_parts(v, w, 1)?;
        // Combine i_{n+1} + n i_n / z (DLMF 10.51.5) with a common exponential.
        let factor = if DERIVATIVE {
            let (b, f) = amos::debye_parts(v + 1.0, w, 1)?;
            b * (e - f).exp() + n as f64 * a / w
        } else {
            a
        };
        let p = sqrt_pi_2_div(w) * factor * C64::cis(-e.im);
        // Exponent roundoff scales each part by O(eps max(v, |w|)), but the phase error rotates the
        // whole vector by O(eps |Im e|).
        let size = v.max(w.norm());
        let phase = e.im.abs() * p.norm();
        let part = |t: f64| {
            let a = t.abs();
            let err = AMOS_ERROR_UNITS * f64::EPSILON * (size * a + phase);
            if (a - err).ln() - e.re > MAXLOG
                || err <= REL_TOL * a && (a + err).ln() - e.re < MAXLOG
            {
                t
            } else {
                f64::NAN
            }
        };
        Some(restore(c64(part(p.re), part(p.im)).mul_exp(-e.re)))
    };
    recover().unwrap_or(out)
}

fn sph_bessel_i_jac_f64(n: i64, z: f64) -> f64 {
    if n == 0 {
        sph_bessel_i_f64(1, z)
    } else {
        sph_bessel_ji_jac::<false>(n, z)
    }
}

fn sph_bessel_i_jac_c64(n: i64, z: C64) -> C64 {
    if n < 0 {
        C64::NAN
    } else if n == 0 {
        sph_bessel_i_c64(1, z)
    } else if z.is_finite() && z.norm() > AMOS_MAX_ORDER {
        // Unlike in xsf, use i_n'(z) = i^(1-n) j_n'(iz) beyond the AMOS argument limit.
        mul_i_pow(1 - n % 4, sph_bessel_j_jac_c64(n, mul_i_pow(1, z)))
    } else if z.re < 0.0 && is_next_to_real_axis(half(n) - 1.0, z) {
        // Unlike in xsf, use i_n'(-z) = (-1)^(n+1) i_n'(z) (DLMF 10.47.16) as in sph_bessel_i_c64.
        -neg_if_odd(n, sph_bessel_i_jac_c64(n, -z))
    } else if z.norm_sqr() < 1.0 {
        // Unlike in xsf, use DLMF 10.51.4 for |z| < 1, as 10.51.5 cancels there.
        sph_bessel_ji_jac_small::<false>(n, z, sph_bessel_i_c64(n - 1, z))
    } else if let Some(res) = sph_bessel_j_jac_recur_c64(n, mul_i_pow(1, z)) {
        // Unlike in xsf, use i_n'(z) = i^(1-n) j_n'(iz) where the recurrence of j_n beats AMOS.
        mul_i_pow(1 - n % 4, res)
    } else {
        let m = n - 1;
        let (f_m, f_n) = (sph_bessel_i_c64(m, z), sph_bessel_i_c64(n, z));
        if let Some(res) = sph_bessel_ji_jac_underflow::<false>(n, z, f_m, f_n) {
            return res;
        }
        let out = f_m - c64(np1(n), 0.0) * f_n / z;
        // Unlike in xsf, unscale e^-|Re z| i_n'(z) where this overflows, or else use the real i_n'
        // on the real axis, or else the normal parts of i_{n+1} + n i_n / z (DLMF 10.51.5).
        finite_or(out, || {
            let ie = |k| sph_bessel_ie(k, z);
            let part = |p: f64, q: f64| if p.is_normal() { p } else { q };
            sph_bessel_i_unscale(z, || Some(ie(m)? - ie(n)? / z * c64(np1(n), 0.0)))
                .or_else(|| (z.im == 0.0).then(|| c64(sph_bessel_i_jac_f64(n, z.re), 0.0)))
                .or_else(|| {
                    // Avoid cancellation in i_n(z) for Re z < 0 with i_n'(-z) = (-1)^(n+1) i_n'(z)
                    // from DLMF 10.47.16.
                    let d = if z.re < 0.0 {
                        -neg_if_odd(n, sph_bessel_i_jac_c64(n, -z))
                    } else {
                        // Off the real axis, a non-finite part of i_n spreads to both parts.
                        let f_p = f_n
                            .is_finite()
                            .then(|| sph_bessel_i_c64(n.saturating_add(1), z))?;
                        f_p + f_n / z * c64(n as f64, 0.0)
                    };
                    Some(c64(part(d.re, out.re), part(d.im, out.im)))
                })
        })
    }
}

/// A lower bound of `ln(k_n(x))` for `n, x > 0`, from two terms of DLMF 10.41.4 and the bound `2
/// exp(2 V(U_1) / v) V(U_2) / v^2 < 0.21 / v^2` of the others (Olver 1997, pp. 377-378)
fn sph_bessel_k_ln_lower(n: i64, x: f64) -> f64 {
    let v = half(n);
    let a = v.hypot(x);
    let p = v / a;
    let tail = -(p * (3.0 - 5.0 * p * p) / 24.0 + 0.21 / v) / v;
    v * (v / x).asinh() - a + (FRAC_PI_2 / a.sqrt() / x.sqrt()).ln() + tail.ln_1p()
}

fn sph_bessel_k_f64<const RECOVER: bool>(n: i64, z: f64) -> f64 {
    if z.is_nan() {
        z
    } else if n < 0 {
        f64::NAN
    } else if z == 0.0 {
        f64::INFINITY
    } else if z < 0.0 {
        // https://dlmf.nist.gov/10.47#E17
        // and
        // https://dlmf.nist.gov/10.47.E11
        let sign = neg_one_pow(n);
        -(PI * sph_bessel_i_f64(n, -z) + sign * sph_bessel_k_f64::<RECOVER>(n, -z))
    } else if z.is_infinite() {
        // https://dlmf.nist.gov/10.52.E6
        if z == f64::INFINITY {
            0.0
        } else {
            f64::NEG_INFINITY
        }
    } else {
        let k = |v, z: C64| c64((FRAC_PI_2 / z.re).sqrt() * cyl_bessel_k_f64(v, z.re), 0.0);
        let out = k(half(n), c64(z, 0.0)).re;
        // Unlike in xsf, recur from lower orders where only K_(n+1/2) overflows (for z > pi / 2).
        if !RECOVER || out.is_finite() || z <= FRAC_PI_2 || sph_bessel_k_ln_lower(n, z) > MAXLOG {
            return out;
        }
        cyl_bessel_overflow(k, 1.0, half(n), z, out)
    }
}

fn sph_bessel_k_c64<const RECOVER: bool>(n: i64, z: C64) -> C64 {
    if z.is_nan() {
        z
    } else if n < 0 || z.norm() == 0.0 {
        C64::NAN_RE
    } else if z.re.is_infinite() || z.im.is_infinite() {
        // https://dlmf.nist.gov/10.52.E6
        if !z.is_real() {
            C64::NAN_RE
        } else if z.re == f64::INFINITY {
            C64::ZERO
        } else {
            C64::NEG_INFINITY
        }
    } else if z.is_real() {
        c64(sph_bessel_k_f64::<true>(n, z.re), 0.0)
    } else if z.re < 0.0 && is_next_to_real_axis(half(n), z) {
        // Unlike in xsf, use DLMF 10.47.11 and 10.47.17, as AMOS loses the smaller part.
        -(sph_bessel_i_c64(n, -z) * PI + neg_if_odd(n, sph_bessel_k_c64::<RECOVER>(n, -z)))
    } else {
        let out = sqrt_pi_2_div(z) * cyl_bessel_k_c64(half(n), z);
        if RECOVER {
            let out = finite_or(out, || sph_bessel_k_overflow(n, z).map(|f| f.0));
            recover_or(out, n, z, || sph_bessel_k_scaled(n, z, false))
        } else {
            out
        }
    }
}

/// [`sph_bessel_overflow`] of `k_n`, from `k_(-1) = k_0`
fn sph_bessel_k_overflow(n: i64, z: C64) -> Option<(C64, C64)> {
    // Unlike in xsf, separate k_n's singular and regular terms near the imaginary axis.
    let r = z.norm();
    // Inside the unit disk the regular series converges rapidly.
    if z.re.abs() <= z.im.abs() && r <= 1.0 {
        let (f, df) =
            sph_bessel_overflow(n, z, r, 1.0, -FRAC_PI_2 * z.sinh(), FRAC_PI_2 * z.cosh(), 0.0)?;
        // The regular term is finite off-axis and cannot change signed infinities.
        if [f.re, f.im, df.re, df.im].into_iter().all(f64::is_infinite) {
            return Some((f, df));
        }
        let (i, di) = sph_bessel_k_regular(n, z);
        // An exact axial zero in the singular term must preserve the regular term's sign.
        let add_part = |f: f64, i: f64| if z.re == 0.0 && f == 0.0 { i } else { f + i };
        let add = |f: C64, i: C64| c64(add_part(f.re, i.re), add_part(f.im, i.im));
        return Some((add(f, i), add(df, di)));
    }
    let g = FRAC_PI_2 * C64::cis(-z.im);
    sph_bessel_overflow(n, z, r, 1.0, g, g, z.re)
}

/// The weighted regular term `-(-1)^n (pi/2) i_n(z)` of `k_n` and its derivative for `|z| <= 1`.
fn sph_bessel_k_regular(n: i64, z: C64) -> (C64, C64) {
    // Scale the weighted leading term so subnormals round only at the end.
    const SCALE: i32 = 1 - f64::MIN_EXP;
    const HALF_MIN_SCALED: f64 = f64::EPSILON / 2.0;
    let nf = n as f64;
    let c = (-neg_one_pow(n) * FRAC_PI_2).ldexp(SCALE);
    let mut lead = c64(c / (2.0 * nf + 1.0), 0.0);
    for k in 1..n {
        lead = (lead / (2 * k + 1) as f64) * z;
        if lead == C64::ZERO {
            return (lead, lead);
        }
    }

    // DLMF 10.53.3, factoring out z^n / (2n+1)!! from both i_n and i_(n+1)/z.
    let z2 = z * z;
    let (mut term, mut sum) = (C64::ONE, C64::ONE);
    let mut next = C64::ONE / (2.0 * nf + 3.0);
    let mut k = 1.0;
    while term.linf_norm() > f64::EPSILON {
        let d = 2.0 * (nf + k) + 1.0;
        term = term * z2 / (2.0 * k * d);
        sum += term;
        next += term / (d + 2.0);
        k += 1.0;
    }
    // i_n' = n i_n / z + i_(n+1); keep the last z out of the derivative's leading factor.
    let (i, di) = if n == 0 {
        (lead * sum, (lead * next) * z)
    } else {
        ((lead * sum) * z, lead * (nf * sum + z2 * next))
    };
    // On the axis, reject a regular component whose error straddles the rounding midpoint at zero.
    let err = HALF_MIN_SCALED * OVERFLOW_ROUNDINGS * np1(n) * f64::EPSILON;
    let round = |p: f64| {
        if z.re == 0.0 && (p.abs() - HALF_MIN_SCALED).abs() <= err {
            f64::NAN
        } else {
            p.ldexp(-SCALE)
        }
    };
    (c64(round(i.re), round(i.im)), c64(round(di.re), round(di.im)))
}

fn sph_bessel_k_jac_f64(n: i64, x: f64) -> f64 {
    if n == 0 {
        -sph_bessel_k_f64::<true>(1, x)
    } else {
        let prime = |k: fn(i64, f64) -> f64| {
            let (lower, k_n) = (k(n.wrapping_sub(1), x), k(n, x));
            // (where k_(n-1)(x) is infinite, a finite term would give a false infinity for x < 0)
            let term = if lower.is_finite() {
                mul_div(np1(n), k_n, x)
            } else {
                np1(n) * k_n / x
            };
            -lower - term
        };
        let out = prime(sph_bessel_k_f64::<false>);
        let y = x.abs();
        // Unlike in xsf, retry with recovered terms unless a lower bound of |k_n'(x)| overflows.
        if out.is_infinite() && y > FRAC_PI_2 {
            let [a, b] = [n - 1, n].map(|n| sph_bessel_k_ln_lower(n, y));
            if b + ((a - b).exp() + np1(n) / y).ln() <= MAXLOG {
                return prime(sph_bessel_k_f64::<true>);
            }
        }
        out
    }
}

fn sph_bessel_k_jac_c64(n: i64, x: C64) -> C64 {
    if x.is_real() && x.re != 0.0 {
        // Real z: avoid nan + nan j where k_n(z) overflows; complex 0 still gives nan.
        c64(sph_bessel_k_jac_f64(n, x.re), 0.0)
    } else if n == 0 {
        -sph_bessel_k_c64::<true>(1, x)
    } else if x.re < 0.0 && is_next_to_real_axis(half(n) - 1.0, x) {
        // Unlike in xsf, differentiate the expression in sph_bessel_k_c64.
        sph_bessel_i_jac_c64(n, -x) * PI + neg_if_odd(n, sph_bessel_k_jac_c64(n, -x))
    } else {
        let out = sph_bessel_yk_jac(
            n,
            x,
            sph_bessel_k_c64::<false>(n, x),
            || -sph_bessel_k_c64::<true>(n.wrapping_sub(1), x),
            || sph_bessel_k_overflow(n, x),
        );
        recover_or(out, n, x, || sph_bessel_k_scaled(n, x, true))
    }
}

/// Spherical Bessel function of the first kind, $j_n(z)$
///
/// Corresponds to [`scipy.special.spherical_jn(n, z)`][jn].
///
/// [jn]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.spherical_jn.html
///
/// # Definition
///
/// $$
/// j_n(z) = \sqrt{\frac{\pi}{2z}} J_{n+1/2}(z),
/// $$
///
/// where $n \ge 0$ is an integer and $J$ is the Bessel function of the first kind
/// ([`bessel_j`](crate::bessel_j)) [^DLMF].
///
/// - Returns `NaN` for $n < 0$.
///
/// # See also
/// - [`sph_bessel_j_prime`]: derivative $j_n\'(z)$
/// - [`bessel_j`](crate::bessel_j): Bessel function $J_v(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.47.E3>.
#[doc(alias = "spherical_jn")]
pub fn sph_bessel_j<T: SphBesselArg>(n: i64, z: T) -> T {
    z.sph_bessel_j(n)
}

/// Derivative of [`sph_bessel_j`], $j_n\'(z)$
///
/// Corresponds to [`scipy.special.spherical_jn(n, z, derivative=True)`][jn].
///
/// [jn]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.spherical_jn.html
///
/// # Definition
///
/// $$
/// j_n\'(z) = \frac{\dd}{\dd z} j_n(z) = j_{n-1}(z) - \frac{n + 1}{z} j_n(z),
/// $$
///
/// for integer $n \ge 1$, with $j_0\'(z) = -j_1(z)$ [^DLMF].
///
/// - Returns `NaN` for $n < 0$.
///
/// # See also
/// - [`sph_bessel_j`]: spherical Bessel function $j_n(z)$
/// - [`bessel_j_prime`](crate::bessel_j_prime): derivative of Bessel function $J_v\'(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.51.E2>.
#[doc(alias = "spherical_jnp")]
pub fn sph_bessel_j_prime<T: SphBesselArg>(n: i64, z: T) -> T {
    z.sph_bessel_j_prime(n)
}

/// Spherical Bessel function of the second kind, $y_n(z)$
///
/// Corresponds to [`scipy.special.spherical_yn(n, z)`][yn].
///
/// [yn]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.spherical_yn.html
///
/// # Definition
///
/// $$
/// y_n(z) = \sqrt{\frac{\pi}{2z}} Y_{n+1/2}(z),
/// $$
///
/// where $n \ge 0$ is an integer and $Y$ is the Bessel function of the second kind
/// ([`bessel_y`](crate::bessel_y)) [^DLMF].
///
/// - Returns `NaN` for $n < 0$.
///
/// # See also
/// - [`sph_bessel_y_prime`]: derivative $y_n\'(z)$
/// - [`bessel_y`](crate::bessel_y): Bessel function $Y_v(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.47.E4>.
#[doc(alias = "spherical_yn")]
pub fn sph_bessel_y<T: SphBesselArg>(n: i64, z: T) -> T {
    z.sph_bessel_y(n)
}

/// Derivative of [`sph_bessel_y`], $y_n\'(z)$
///
/// Corresponds to [`scipy.special.spherical_yn(n, z, derivative=True)`][yn].
///
/// [yn]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.spherical_yn.html
///
/// # Definition
///
/// $$
/// y_n\'(z) = \frac{\dd}{\dd z} y_n(z) = y_{n-1}(z) - \frac{n + 1}{z} y_n(z),
/// $$
///
/// for integer $n \ge 1$, with $y_0\'(z) = -y_1(z)$ [^DLMF].
///
/// - Returns `NaN` for $n < 0$.
///
/// # See also
/// - [`sph_bessel_y`]: spherical Bessel function $y_n(z)$
/// - [`bessel_y_prime`](crate::bessel_y_prime): derivative of Bessel function $Y_v\'(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.51.E2>.
#[doc(alias = "spherical_ynp")]
pub fn sph_bessel_y_prime<T: SphBesselArg>(n: i64, z: T) -> T {
    z.sph_bessel_y_prime(n)
}

/// Modified spherical Bessel function of the first kind, $i_n(z)$
///
/// Corresponds to [`scipy.special.spherical_in(n, z)`][in_].
///
/// [in_]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.spherical_in.html
///
/// # Definition
///
/// $$
/// i_n(z) = \sqrt{\frac{\pi}{2z}} I_{n+1/2}(z),
/// $$
///
/// where $n \ge 0$ is an integer and $I$ is the modified Bessel function of the first kind
/// ([`bessel_i`](crate::bessel_i)) [^DLMF].
///
/// - Returns `NaN` for $n < 0$.
///
/// # See also
/// - [`sph_bessel_i_prime`]: derivative $i_n\'(z)$
/// - [`bessel_i`](crate::bessel_i): modified Bessel function $I_v(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.47.E7>.
#[doc(alias = "spherical_in")]
pub fn sph_bessel_i<T: SphBesselArg>(n: i64, z: T) -> T {
    z.sph_bessel_i(n)
}

/// Derivative of [`sph_bessel_i`], $i_n\'(z)$
///
/// Corresponds to [`scipy.special.spherical_in(n, z, derivative=True)`][in_].
///
/// [in_]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.spherical_in.html
///
/// # Definition
///
/// $$
/// i_n\'(z) = \frac{\dd}{\dd z} i_n(z) = i_{n-1}(z) - \frac{n + 1}{z} i_n(z),
/// $$
///
/// for integer $n \ge 1$, with $i_0\'(z) = i_1(z)$ [^DLMF].
///
/// - Returns `NaN` for $n < 0$.
///
/// # See also
/// - [`sph_bessel_i`]: spherical modified Bessel function $i_n(z)$
/// - [`bessel_i_prime`](crate::bessel_i_prime): derivative of modified Bessel function $I_v\'(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.51.E5>.
#[doc(alias = "spherical_inp")]
pub fn sph_bessel_i_prime<T: SphBesselArg>(n: i64, z: T) -> T {
    z.sph_bessel_i_prime(n)
}

/// Modified spherical Bessel function of the second kind, $k_n(z)$
///
/// Corresponds to [`scipy.special.spherical_kn(n, z)`][kn].
///
/// [kn]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.spherical_kn.html
///
/// # Definition
///
/// $$
/// k_n(z) = \sqrt{\frac{\pi}{2z}} K_{n+1/2}(z),
/// $$
///
/// where $n \ge 0$ is an integer and $K$ is the modified Bessel function of the second kind
/// ([`bessel_k`](crate::bessel_k)) [^DLMF].
///
/// - Returns `NaN` for $n < 0$.
///
/// # See also
/// - [`sph_bessel_k_prime`]: derivative $k_n\'(z)$
/// - [`bessel_k`](crate::bessel_k): modified Bessel function $K_v(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.47.E9>.
#[doc(alias = "spherical_kn")]
pub fn sph_bessel_k<T: SphBesselArg>(n: i64, z: T) -> T {
    z.sph_bessel_k(n)
}

/// Derivative of [`sph_bessel_k`], $k_n\'(z)$
///
/// Corresponds to [`scipy.special.spherical_kn(n, z, derivative=True)`][kn].
///
/// [kn]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.spherical_kn.html
///
/// # Definition
///
/// $$
/// k_n\'(z) = \frac{\dd}{\dd z} k_n(z) = -k_{n-1}(z) - \frac{n + 1}{z} k_n(z),
/// $$
///
/// for integer $n \ge 1$, with $k_0\'(z) = -k_1(z)$ [^DLMF].
///
/// - Returns `NaN` for $n < 0$.
///
/// # See also
/// - [`sph_bessel_k`]: spherical modified Bessel function $k_n(z)$
/// - [`bessel_k_prime`](crate::bessel_k_prime): derivative of modified Bessel function $K_v\'(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.51.E5>.
#[doc(alias = "spherical_knp")]
pub fn sph_bessel_k_prime<T: SphBesselArg>(n: i64, z: T) -> T {
    z.sph_bessel_k_prime(n)
}
