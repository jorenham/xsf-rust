//! Derivatives of Bessel functions
use core::f64::consts::LN_2;

use crate::utils::{neg_if_odd, neg_one_pow};
use crate::xsf::bessel::{
    BesselArg, bessel_j_cut, bessel_y_cut, cyl_hankel_c64, cyl_hankel_recovered, hankel_from_jy,
    hankel_with_j, oscillatory_cutoff,
};
use crate::xsf::c64::{C64, ViaC64, c64};
use crate::xsf::cephes::lgam1p;
use crate::{cospi, sinpi};

/// The term of order `u` on the cut of the complex overloads, where `cutoff` holds
fn shifted_cut<T: BesselArg>(
    cutoff: bool,
    z: T,
    u: f64,
    cut: fn(f64, C64) -> Option<C64>,
) -> Option<T> {
    cutoff
        .then(|| cut(u, C64::from(z.into())))
        .flatten()
        .map(|value| T::from_amos(value.into()))
}

/// `prime(None)`, or unlike in scipy, if that is NaN off the real axis, `prime(Some(s)) / s` where
/// finite: from terms recovered from lower orders, times `s` so that their sums do not overflow. J
/// of negative order depends on the distance of `v` to an integer, so rounding the orders `v ± n`
/// may change that by at most 2^-40, relatively. Sums of higher order than 60 can cancel to wrong
/// values.
fn recover_prime<T: BesselArg>(v: f64, z: T, n: u32, prime: impl Fn(Option<f64>) -> T) -> T {
    let out = prime(None);
    let s = 0.5 / f64::from(n).exp2();
    let shift = f64::from(n).copysign(v);
    let rounding = ((v + shift - shift) - v).abs();
    let exact = rounding <= (v - v.round()).abs() * 4096.0 * f64::EPSILON;
    if n > 60 || !out.into().is_nan() || z.into().im == 0.0 || !exact {
        return out;
    }
    let res = prime(Some(s)) * (1.0 / s).into();
    if res.into().is_finite() { res } else { out }
}

/// Derivatives of J and I at small noninteger orders
fn bessel_ji_prime<T: BesselArg>(v: f64, z: T, n: u32, phase: f64, f: impl Fn(f64) -> T) -> T {
    let z = C64::from(z.into());
    // Unlike in scipy, differentiate the series (DLMF 10.2.2, 10.25.2) for |z| <= 1 when the
    // relative error O(eps / |v|) in (v - 1) + 1 can cost a quarter of the bits.
    let small = v != 0.0 && v.abs() < f64::EPSILON.sqrt().sqrt();
    if !(n > 0 && small && z != C64::ZERO && z.norm_sqr() <= 1.0) {
        return bessel_diff_formula(v, z, n, phase, f);
    }
    // Both imaginary zeros give the upper lip of the cut.
    let log = c64(z.re, z.im + 0.0).ln();
    let scale = (v * (log.re - LN_2) - lgam1p(v)).exp();
    // Normalize even subnormal v before complex division.
    let first = (v / f64::EPSILON * scale) / (z / f64::EPSILON);
    let mut sum = C64::ZERO;
    let (mut k, mut c) = (0, 1.0);
    loop {
        // c is the coefficient after 2k derivatives. Differentiate or integrate z^v to get the term
        // of degree v + m, keeping the factor v in the first derivative.
        let m = 2 * k - i64::from(n);
        let term = if m < 0 {
            (1..-m).rev().fold(first, |t, j| t * (v - j as f64) / z)
        } else {
            (1..=m).fold(C64::from(scale), |t, j| t * z / (v + j as f64))
        };
        let next = sum + c * term;
        if !next.is_finite() || m >= 0 && next == sum {
            return T::from_amos((C64::cis(v * log.im) * next).into());
        }
        sum = next;
        k += 1;
        let x = k as f64;
        c *= phase * (v + (2.0 * x - 1.0)) * (v + 2.0 * x) / (4.0 * x * (v + x));
    }
}

/// Difference of orders (DLMF 10.6.7, 10.29.5)
///
/// Translated from <https://github.com/scipy/scipy/blob/9531cc5/scipy/special/_basic.py#L803-L814>
#[inline]
fn bessel_diff_formula<T: BesselArg>(v: f64, z: C64, n: u32, sign: f64, f: impl Fn(f64) -> T) -> T {
    if n == 0 {
        return f(v);
    }
    // Unlike in scipy, also try Bessel's equation if the difference cancels. Keep the central
    // orders v ± 1 for odd n, or v and v ± 2 for even n, to seed the recurrence. Only n = 2 keeps
    // the initial f(v - n).
    let check = sign < 0.0 && n >= 2;
    let (nf, mut w) = (f64::from(n), 1.0);
    let mut diff = f(v - nf);
    let mut near = [C64::ZERO, C64::ZERO, C64::from(diff.into())];
    let mut bound = if check { diff.into().norm() } else { 0.0 };
    for k in (1..=n).map(f64::from) {
        let shift = nf - 2.0 * k;
        let y = f(v - shift);
        w = sign * (w * (nf - k + 1.0)) / k;
        diff = diff + y * w.into();
        if check {
            bound += y.into().norm() * w.abs();
            if shift.abs() <= 2.0 {
                near = [near[1], near[2], C64::from(y.into())];
            }
        }
    }
    let scale = 1.0 / nf.exp2();
    let (diff, bound) = (diff * scale.into(), bound * scale);
    // In units of eps the difference costs the sum of absolute terms, the recurrence at least
    // 2|f^(n)|. Both estimates omit errors in f.
    if !(check && bound.is_finite() && bound > 2.0 * diff.into().norm()) {
        return diff;
    }
    // f at the orders v - 1, v and v + 1, with their absolute terms (DLMF 10.6.1)
    let interpolate_order = |(a, x): (C64, f64), (b, y): (C64, f64), u: f64| {
        let h = z / (2.0 * u);
        ((a + b) * h, (x + y) * h.norm())
    };
    let [p, q, r] = near.map(|w| (w, w.norm()));
    let [f0, lo, hi] = if n % 2 == 1 {
        [interpolate_order(q, r, v), q, r]
    } else {
        [q, interpolate_order(p, q, v - 1.0), interpolate_order(q, r, v + 1.0)]
    };
    let mut sizes = Vec::with_capacity(n as usize + 1);
    sizes.extend([f0.1, (lo.1 + hi.1) * 0.5]);
    let seeds = [f0.0, (lo.0 - hi.0) * 0.5];
    let d = bessel_eq_diff(v, z, n, seeds, |size| sizes.push(size));

    // Weigh the error of each f^(m) by λ_m = ∂f^(n)/∂f^(m), from the adjoint recurrence.
    let mut lambda = [C64::ONE, C64::ZERO, C64::ZERO, C64::ZERO];
    let mut recurrence_error = sizes[n as usize];
    for m in (0..n).rev() {
        let (k, [a, b, c, d]) = (f64::from(m), lambda);
        // The coefficient of f' vanishes at k = 0 because f' is an independent seed.
        let l1 = a * ((2.0 * k - 1.0).max(0.0) / z);
        let l2 = b * bessel_eq_coef(v, z, k);
        let l34 = c * ((2.0 * k + 2.0) / z) + d * ((k + 1.0) / z) * ((k + 2.0) / z);
        let lm = -(l1 + l2 + l34);
        recurrence_error += lm.norm() * sizes[m as usize];
        lambda = [lm, a, b, c];
    }
    // Underflowing seeds give a zero recurrence.
    if d != C64::ZERO && recurrence_error < bound {
        T::from_amos(d.into())
    } else {
        diff
    }
}

/// (z² + k² - v²) / z², with z² - v² = (z - v)(z + v) free of cancellation near z = ±v
#[inline]
fn bessel_eq_coef(v: f64, z: C64, k: f64) -> C64 {
    (z - v) / z * ((z + v) / z) + (k / z) * (k / z)
}

/// Differentiate Bessel's equation (DLMF 10.2.1), recording the sum of absolute terms at each step.
fn bessel_eq_diff(v: f64, z: C64, n: u32, [f, df]: [C64; 2], mut record: impl FnMut(f64)) -> C64 {
    // f^(k-2), f^(k-1), f^(k), f^(k+1)
    let mut d = [C64::ZERO, C64::ZERO, f, df];
    for k in (0..n - 1).map(f64::from) {
        // z² f^(k+2) = -(2k+1) z f^(k+1) - (z² + k² - v²) f^(k) - 2k z f^(k-1) - k(k-1) f^(k-2)
        let [d0, d1, d2, d3] = d;
        let t = [
            d3 * ((2.0 * k + 1.0) / z),
            d2 * bessel_eq_coef(v, z, k),
            d1 * (2.0 * k / z),
            d0 * ((k - 1.0) / z) * (k / z),
        ];
        d = [d1, d2, d3, -(t[0] + t[1] + t[2] + t[3])];
        record(t.into_iter().map(C64::norm).sum());
    }
    d[3]
}

/// $n$th derivative of [`bessel_j(v, z)`](crate::bessel_j) w.r.t. `z`
///
/// Pure rust implementation of [`scipy.special.jvp`][scipy-jvp].
///
/// [scipy-jvp]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.jvp.html
///
/// # Definition
///
/// $$
/// \frac{\dd^n}{\dd z^n} J_v(z) = \frac{1}{2^n} \sum_{k=0}^n (-1)^k \binom{n}{k} J_{v-n+2k}(z),
/// $$
///
/// for nonnegative integer $n$ [^DLMF].
///
/// - For real $z < 0$ and non-integer $v$, returns `NaN`.
///
/// # See also
/// - [`bessel_j`](crate::bessel_j): Bessel function $J_v(z)$
/// - [`sph_bessel_j_prime`](crate::sph_bessel_j_prime): spherical Bessel derivative $j_n\'(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.6.E7>.
#[doc(alias = "jvp")]
#[inline]
pub fn bessel_j_prime<T: BesselArg>(v: f64, z: T, n: u32) -> T {
    // Unlike in scipy, check the order before shifting: tiny noninteger orders round to integers.
    let x = z.into().re;
    if T::REAL && x <= 0.0 && v != v.trunc() {
        // Unlike in scipy, take the limit of the leading term at x = ±0.
        return bessel_prime_zero(v, x, n).into();
    }
    // Unlike in scipy, share the cutoff of the oscillatory expansions between all orders of the
    // difference on the cut.
    let cutoff = !T::REAL && z.into().im == 0.0 && oscillatory_cutoff(-x, (v, n));
    let j = |u| shifted_cut(cutoff, z, u, bessel_j_cut).unwrap_or_else(|| z.bessel_j(u));
    let res = recover_prime(v, z, n, |s| match s {
        None => bessel_ji_prime(v, z, n, -1.0, j),
        Some(s) => bessel_ji_prime(v, z, n, -1.0, |u| crate::bessel_j(u, z) * s.into()),
    });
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

/// $n$th derivative of [`bessel_y(v, z)`](crate::bessel_y) w.r.t. `z`
///
/// Pure rust implementation of [`scipy.special.yvp`][scipy-yvp].
///
/// [scipy-yvp]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.yvp.html
///
/// # Definition
///
/// $$
/// \frac{\dd^n}{\dd z^n} Y_v(z) = \frac{1}{2^n} \sum_{k=0}^n (-1)^k \binom{n}{k} Y_{v-n+2k}(z),
/// $$
///
/// for nonnegative integer $n$ [^DLMF].
///
/// - For real $z < 0$, returns `NaN`.
///
/// # See also
/// - [`bessel_y`](crate::bessel_y): Bessel function $Y_v(z)$
/// - [`sph_bessel_y_prime`](crate::sph_bessel_y_prime): spherical Bessel derivative $y_n\'(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.6.E7>.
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
    // Unlike in scipy, share the cutoff of the oscillatory expansions between all orders of the
    // difference on the cut.
    let cutoff = !T::REAL && z.into().im == 0.0 && oscillatory_cutoff(-x, (v, n));
    let y = |u| shifted_cut(cutoff, z, u, bessel_y_cut).unwrap_or_else(|| z.bessel_y(u));
    let w = C64::from(z.into());
    let res = recover_prime(v, z, n, |s| match s {
        None => bessel_diff_formula(v, w, n, -1.0, y),
        Some(s) => bessel_diff_formula(v, w, n, -1.0, |u| crate::bessel_y(u, z) * s.into()),
    });
    if T::REAL && res.into().re.is_nan() {
        // Unlike in scipy, alternate the sign of an overflowing Y_v for x <= |v|/2 (DLMF 10.9.7).
        let y = z.bessel_y(v).into().re;
        if y.is_infinite() && x <= v.abs() / 2.0 {
            return neg_if_odd(n, y).into();
        }
    }
    res
}

/// $n$th derivative of [`bessel_i(v, z)`](crate::bessel_i) w.r.t. `z`
///
/// Pure rust implementation of [`scipy.special.ivp`][scipy-ivp].
///
/// [scipy-ivp]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ivp.html
///
/// # Definition
///
/// $$
/// \frac{\dd^n}{\dd z^n} I_v(z) = \frac{1}{2^n} \sum_{k=0}^n \binom{n}{k} I_{v-n+2k}(z),
/// $$
///
/// for nonnegative integer $n$ [^DLMF].
///
/// - For real $z < 0$ and non-integer $v$, returns `NaN`.
///
/// # See also
/// - [`bessel_i`](crate::bessel_i): modified Bessel function $I_v(z)$
/// - [`sph_bessel_i_prime`](crate::sph_bessel_i_prime): spherical modified Bessel derivative
///   $i_n\'(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.29.E5>.
#[doc(alias = "ivp")]
#[inline]
pub fn bessel_i_prime<T: BesselArg>(v: f64, z: T, n: u32) -> T {
    let x = z.into().re;
    if T::REAL && x <= 0.0 && v != v.trunc() {
        // Unlike in scipy, take the limit of the leading term at x = ±0.
        return bessel_prime_zero(v, x, n).into();
    }
    // as in xsf, as a sum with a finite and an overflowing part can be inf where xsf is NaN
    bessel_ji_prime(v, z, n, 1.0, |v| z.bessel_i_xsf(v))
}

/// $n$th derivative of [`bessel_k(v, z)`](crate::bessel_k) w.r.t. `z`
///
/// Pure rust implementation of [`scipy.special.kvp`][scipy-kvp].
///
/// [scipy-kvp]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.kvp.html
///
/// # Definition
///
/// $$
/// \frac{\dd^n}{\dd z^n} K_v(z) = \frac{(-1)^n}{2^n} \sum_{k=0}^n \binom{n}{k} K_{v-n+2k}(z),
/// $$
///
/// for nonnegative integer $n$ [^DLMF].
///
/// - For real $z < 0$, returns `NaN`.
///
/// # See also
/// - [`bessel_k`](crate::bessel_k): modified Bessel function $K_v(z)$
/// - [`sph_bessel_k_prime`](crate::sph_bessel_k_prime): spherical modified Bessel derivative
///   $k_n\'(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.29.E5>.
#[doc(alias = "kvp")]
#[inline]
pub fn bessel_k_prime<T: BesselArg>(v: f64, z: T, n: u32) -> T {
    let sign = neg_one_pow(n);
    bessel_diff_formula(v, C64::from(z.into()), n, 1.0, |v| z.bessel_k(v)) * sign.into()
}

/// $n$th derivative of [`hankel_1(v, z)`](crate::hankel_1) w.r.t. `z`
///
/// Pure rust implementation of [`scipy.special.h1vp`][scipy-h1vp].
///
/// [scipy-h1vp]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.h1vp.html
///
/// # Definition
///
/// $$
/// \frac{\dd^n}{\dd z^n} H_v^{(1)}(z)
/// = \frac{1}{2^n} \sum_{k=0}^n (-1)^k \binom{n}{k} H_{v-n+2k}^{(1)}(z),
/// $$
///
/// for nonnegative integer $n$ [^DLMF].
///
/// # See also
/// - [`hankel_1`](crate::hankel_1): Hankel function $H_v^{(1)}(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.6.E7>.
#[doc(alias = "h1vp")]
#[inline]
pub fn hankel_1_prime<T: BesselArg>(v: f64, z: T, n: u32) -> num_complex::Complex<f64> {
    let z = z.into();
    recover_prime(v, z, n, |s| hankel_prime(v, z, n, 1, s))
}

/// $n$th derivative of [`hankel_2(v, z)`](crate::hankel_2) w.r.t. `z`
///
/// Pure rust implementation of [`scipy.special.h2vp`][scipy-h2vp].
///
/// [scipy-h2vp]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.h2vp.html
///
/// # Definition
///
/// $$
/// \frac{\dd^n}{\dd z^n} H_v^{(2)}(z)
/// = \frac{1}{2^n} \sum_{k=0}^n (-1)^k \binom{n}{k} H_{v-n+2k}^{(2)}(z),
/// $$
///
/// for nonnegative integer $n$ [^DLMF].
///
/// # See also
/// - [`hankel_2`](crate::hankel_2): Hankel function $H_v^{(2)}(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.6.E7>.
#[doc(alias = "h2vp")]
#[inline]
pub fn hankel_2_prime<T: BesselArg>(v: f64, z: T, n: u32) -> num_complex::Complex<f64> {
    let z = z.into();
    recover_prime(v, z, n, |s| hankel_prime(v, z, n, 2, s))
}

fn hankel_prime(
    v: f64,
    z: num_complex::Complex<f64>,
    n: u32,
    m: i32,
    s: Option<f64>,
) -> num_complex::Complex<f64> {
    let max_order = v.abs() + f64::from(n);
    let h = |u| {
        z.via(|z| match s {
            None => cyl_hankel_c64(u, z, 1, m, max_order),
            Some(s) => cyl_hankel_recovered(u, z, m, max_order) * s,
        })
    };
    let derivative = bessel_diff_formula(v, C64::from(z), n, -1.0, h);
    // Off the real axis, use this fallback only for the first derivative of H2.
    if n == 0 || derivative.is_finite() || z.im != 0.0 && (m, n) != (2, 1) {
        return derivative;
    }
    // Unlike in scipy, recur from the neighbour with the smaller absolute order (DLMF 10.6.2), and
    // differentiate Bessel's equation (DLMF 10.2.1) for n > 1.
    let (z, h) = (C64::from(z), |v| C64::from(h(v)));
    let s = v.signum();
    let h0 = h(v);
    let dh = s * (h(v - s) - h0 * (v / z));
    let d = bessel_eq_diff(v, z, n, [h0, dh], |_| {});
    if z.im != 0.0 || n == 1 && d.is_finite() {
        return d.into();
    }
    // Unlike in scipy, take the J part on the real axis from the derivative of J at |x|.
    let (cut, x) = (z.re < 0.0, z.re.abs());
    let at_x = |f: fn(f64, f64, u32) -> f64| neg_if_odd(if cut { n } else { 0 }, f(v.abs(), x, n));
    let j = at_x(bessel_j_prime);
    let h = |j, y| hankel_from_jy(v.abs(), m, cut, v < 0.0, (j, y));
    if n > 1 {
        let value = hankel_with_j(d, j, h);
        if value.is_finite() {
            return value.into();
        }
    }
    // Where Y overflows, take the components without Y from J, and the others from d, or from Y^(n)
    // at |x| where d is NaN.
    let y = at_x(bessel_y_prime);
    let (a, b) = (h(j, 0.0), h(0.0, 1.0));
    let part = |a, b, d: f64| {
        if b == 0.0 {
            a
        } else if d.is_nan() {
            a + b * y
        } else {
            d
        }
    };
    c64(part(a.re, b.re, d.re), part(a.im, b.im, d.im)).into()
}
