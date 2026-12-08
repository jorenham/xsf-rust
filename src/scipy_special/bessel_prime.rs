//! Derivatives of Bessel functions
use crate::utils::{neg_if_odd, neg_one_pow};
use crate::xsf::bessel::{BesselArg, hankel_2_with_max_order};
use crate::xsf::c64::C64;
use crate::xsf::cephes::dd_real::{frexp_f64, ldexp_f64};
use crate::{cospi, sinpi};
use num_complex::Complex;

/// Translated from <https://github.com/scipy/scipy/blob/9531cc5/scipy/special/_basic.py#L803-L814>
#[inline]
fn bessel_diff_formula<T, L>(v: f64, n: u32, bessel_fn: L, phase: f64) -> T
where
    T: BesselArg,
    L: Fn(f64) -> T,
{
    if n == 0 {
        return bessel_fn(v);
    }

    // Unlike in scipy, retry with the exponent of 2^-n kept apart if 2^n or the sum overflows.
    let unscaled = (n < f64::MAX_EXP.cast_unsigned()).then(|| {
        // p = 1.0
        let mut p = 1.0;
        // s = L(v-n, z)
        let mut s = bessel_fn(v - f64::from(n));
        // for i in range(1, n+1):
        for i in 1..=n {
            let (i, n) = (f64::from(i), f64::from(n));
            // p = phase * (p * (n-i+1)) / i   # = choose(k, i)
            p = phase * (p * (n - i + 1.0)) / i;
            // s += p*L(v-n + i*2, z)
            s = s + bessel_fn(v - (n - i * 2.0)) * p.into();
        }
        // return s / (2.**n)
        s * (1.0 / f64::from(n).exp2()).into()
    });
    if let Some(res) = unscaled
        && res.into().is_finite()
    {
        return res;
    }

    // The shifted orders v - n + 2i are exact if v is a multiple of 1/2 and |v| + n < 2^52, and
    // else off by at most (|v| + n) eps / 2. Over the distance d from v to the zeros of sin(vπ) and
    // cos(vπ) in the order reflections (DLMF 10.4.7, 10.4.8, 10.27.2), this estimates the relative
    // error of the reflection coefficients.
    let (nf, d) = (f64::from(n), (v - (2.0 * v).round() / 2.0).abs());
    let max_order = v.abs() + nf;
    let order_err = if d == 0.0 && max_order < 1.0 / f64::EPSILON {
        0.0
    } else {
        max_order * f64::EPSILON / (2.0 * d)
    };
    // p 2^e = phase^i choose(n, i) / 2^n, and a = sum |term| for each part, plus 2^-1075 / eps for
    // each nonzero term that may have underflowed
    let tiny = f64::from_bits(1) / (2.0 * f64::EPSILON);
    let bound = |l: f64, t: f64| if l == 0.0 { 0.0 } else { t.abs() + tiny };
    let (mut p, mut e) = (1.0, -i64::from(n));
    let (mut s, mut a) = (T::from(0.0), Complex::new(0.0, 0.0));
    for i in 0..=n {
        let i = f64::from(i);
        let l = bessel_fn(v - (nf - i * 2.0)) * p.into();
        let term = ldexp(l, e);
        s = s + term;
        let (l, term) = (l.into(), term.into());
        a += Complex::new(bound(l.re, term.re), bound(l.im, term.im));
        let (m, de) = frexp_f64(phase * (p * (nf - i)) / (i + 1.0));
        (p, e) = (m, e + i64::from(de));
    }
    // Keep the sum only if the rounding error bound (n+1) eps a of each part, plus that of the
    // shifted orders, is within single precision of it.
    let tol = (nf + 1.0) * f64::EPSILON + order_err;
    let accurate = |a: f64, s: f64| tol * a <= f64::from(f32::EPSILON) * s.abs();
    let sc = s.into();
    if sc.is_finite() && accurate(a.re, sc.re) && accurate(a.im, sc.im) {
        s
    } else {
        unscaled.unwrap_or(T::from_amos(Complex::new(f64::NAN, f64::NAN)))
    }
}

/// `x 2^e`, for each part if complex
fn ldexp<T: BesselArg>(x: T, e: i64) -> T {
    // e <= 1 since the weights are at most 1
    let e = i32::try_from(e).unwrap_or(i32::MIN);
    let x = x.into();
    T::from_amos(Complex::new(ldexp_f64(x.re, e), ldexp_f64(x.im, e)))
}

/// Compute the $n$th derivative of [`bessel_j(v, z)`](crate::bessel_j) w.r.t. `z`
///
/// Pure rust implementation of [`scipy.special.jvp`][scipy-jvp].
///
/// [scipy-jvp]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.jvp.html
///
/// # See also
/// - [`bessel_j`](crate::bessel_j): Bessel function $J_v(z)$
/// - [`sph_bessel_j_prime`](crate::sph_bessel_j_prime): spherical Bessel derivative $j_n\'(z)$
#[doc(alias = "jvp")]
#[inline]
pub fn bessel_j_prime<T: BesselArg>(v: f64, z: T, n: u32) -> T {
    // Unlike in scipy, check the order before shifting: tiny noninteger orders round to integers.
    let x = z.into().re;
    if T::REAL && x <= 0.0 && v != v.trunc() {
        // Unlike in scipy, take the limit of the leading term at x = ±0.
        return bessel_prime_zero(v, x, n).into();
    }
    let res = bessel_diff_formula(v, n, |v| z.bessel_j(v), -1.0);
    // Unlike in scipy, sign a zero at x = ±0 as the series, since the sum of zeros loses it.
    if T::REAL && x == 0.0 && res.into().re == 0.0 && v.fract() == 0.0 {
        return bessel_j_prime_zero(v, x, n).into();
    }
    res
}

/// The right-hand limit of `J_v^(n)(x)` and `I_v^(n)(x)` at zero, for `x = ±0` and noninteger
/// `v`, from the leading term `x^(v-n) / (2^v Γ(v-n+1))` (DLMF 10.2.2, 10.25.2), and NaN for
/// `x < 0` or NaN `v`
fn bessel_prime_zero(v: f64, x: f64, n: u32) -> f64 {
    let k = v.floor() - f64::from(n);
    if x < 0.0 || v.is_nan() {
        f64::NAN
    } else if k >= 0.0 {
        0.0
    } else {
        neg_if_odd(k + 1.0, f64::INFINITY)
    }
}

/// The zero `J_v^(n)(x)` at `x = ±0` for integer `v`, signed as the first term that survives
/// differentiation, from `(-1)^j (x/2)^(|v|+2j)` with `|v| + 2j > n` of `J_|v|(x)`
/// (DLMF 10.2.2), and `J_-v = (-1)^v J_v` (DLMF 10.4.1)
fn bessel_j_prime_zero(v: f64, x: f64, n: u32) -> f64 {
    let m = v.abs();
    let j = ((f64::from(n) - m) / 2.0).ceil().max(0.0);
    let zero = neg_if_odd(j, 0.0);
    let zero = if v < 0.0 { neg_if_odd(m, zero) } else { zero };
    if x.is_sign_negative() {
        neg_if_odd(n, neg_if_odd(m, zero))
    } else {
        zero
    }
}

/// Compute the $n$th derivative of [`bessel_y(v, z)`](crate::bessel_y) w.r.t. `z`
///
/// Pure rust implementation of [`scipy.special.yvp`][scipy-yvp].
///
/// [scipy-yvp]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.yvp.html
///
/// # See also
/// - [`bessel_y`](crate::bessel_y): Bessel function $Y_v(z)$
/// - [`sph_bessel_y_prime`](crate::sph_bessel_y_prime): spherical Bessel derivative $y_n\'(z)$
#[doc(alias = "yvp")]
#[inline]
pub fn bessel_y_prime<T: BesselArg>(v: f64, z: T, n: u32) -> T {
    let x = z.into().re;
    if T::REAL && x == 0.0 && v != v.trunc() {
        // Unlike in scipy, take the limit of the dominant term of
        // (cos(vπ) J_v - J_-v) / sin(vπ) at x = ±0 (DLMF 10.2.3).
        let (c, s) = (cospi(v), sinpi(v));
        let y = if v < 0.0 && c != 0.0 {
            c / s * bessel_prime_zero(v, x, n)
        } else {
            -bessel_prime_zero(-v, x, n) / s
        };
        return y.into();
    }
    bessel_diff_formula(v, n, |v| z.bessel_y(v), -1.0)
}

/// Compute the $n$th derivative of [`bessel_i(v, z)`](crate::bessel_i) w.r.t. `z`
///
/// Pure rust implementation of [`scipy.special.ivp`][scipy-ivp].
///
/// [scipy-ivp]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ivp.html
///
/// # See also
/// - [`bessel_i`](crate::bessel_i): modified Bessel function $I_v(z)$
/// - [`sph_bessel_i_prime`](crate::sph_bessel_i_prime): spherical modified Bessel derivative $i_n\'(z)$
#[doc(alias = "ivp")]
#[inline]
pub fn bessel_i_prime<T: BesselArg>(v: f64, z: T, n: u32) -> T {
    let x = z.into().re;
    if T::REAL && x <= 0.0 && v != v.trunc() {
        // Unlike in scipy, take the limit of the leading term at x = ±0.
        return bessel_prime_zero(v, x, n).into();
    }
    // as in xsf, as a sum with a finite and an overflowing part can be inf where xsf is NaN
    bessel_diff_formula(v, n, |v| z.bessel_i_xsf(v), 1.0)
}

/// Compute the $n$th derivative of [`bessel_k(v, z)`](crate::bessel_k) w.r.t. `z`
///
/// Pure rust implementation of [`scipy.special.kvp`][scipy-kvp].
///
/// [scipy-kvp]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.kvp.html
///
/// # See also
/// - [`bessel_k`](crate::bessel_k): modified Bessel function $K_v(z)$
/// - [`sph_bessel_k_prime`](crate::sph_bessel_k_prime): spherical modified Bessel derivative $k_n\'(z)$
#[doc(alias = "kvp")]
#[inline]
pub fn bessel_k_prime<T: BesselArg>(v: f64, z: T, n: u32) -> T {
    let sign = neg_one_pow(n);
    bessel_diff_formula(v, n, |v| z.bessel_k(v), 1.0) * sign.into()
}

/// Compute the $n$th derivative of [`hankel_1(v, z)`](crate::hankel_1) w.r.t. `z`
///
/// Pure rust implementation of [`scipy.special.h1vp`][scipy-h1vp].
///
/// [scipy-h1vp]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.h1vp.html
///
/// # See also
/// - [`hankel_1`](crate::hankel_1): Hankel function $H_v^{(1)}(z)$
#[doc(alias = "h1vp")]
#[inline]
pub fn hankel_1_prime<T: BesselArg>(v: f64, z: T, n: u32) -> num_complex::Complex<f64> {
    bessel_diff_formula(v, n, |v| crate::hankel_1(v, z), -1.0)
}

/// Compute the $n$th derivative of [`hankel_2(v, z)`](crate::hankel_2) w.r.t. `z`
///
/// Pure rust implementation of [`scipy.special.h2vp`][scipy-h2vp].
///
/// [scipy-h2vp]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.h2vp.html
///
/// # See also
/// - [`hankel_2`](crate::hankel_2): Hankel function $H_v^{(2)}(z)$
#[doc(alias = "h2vp")]
#[inline]
pub fn hankel_2_prime<T: BesselArg>(v: f64, z: T, n: u32) -> num_complex::Complex<f64> {
    let z = z.into();
    // Continue only if all shifted orders satisfy the cutoff.
    let max_order = v.abs() + f64::from(n);
    let h = |v| hankel_2_with_max_order(v, z, max_order);
    let derivative = bessel_diff_formula(v, n, h, -1.0);
    if n == 1 && !derivative.is_finite() {
        // Unlike in scipy, recur from the neighbour with the smaller absolute order (DLMF 10.6.2).
        let s = v.signum();
        s * (h(v - s) - h(v) * num_complex::Complex::from(v / C64::from(z)))
    } else {
        derivative
    }
}
