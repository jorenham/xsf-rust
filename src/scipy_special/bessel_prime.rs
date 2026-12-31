//! Derivatives of Bessel functions
use core::f64::consts::{LN_2, PI};

use num_complex::Complex;

use crate::utils::{integer_distance, neg_if_odd, neg_one_pow};
use crate::xsf::bessel::{
    BesselArg, I_FROM_H, J_FROM_H, K_FROM_H, Kind, Y_FROM_H, bessel_j_cut, bessel_parity,
    bessel_y_cut, cyl_hankel_c64, hankel, hankel_from_jy, hankel_with_j, keep_small_part,
    keep_small_part_h, oscillatory_cutoff, recover_bessel, recover_bessel_ik, rotate, turned_like,
};
use crate::xsf::c64::{C64, ViaC64, c64};
use crate::xsf::cephes::dd_real::two_sum;
use crate::xsf::cephes::lgam1p;
use crate::{cospi, sinpi};

/// `f` at the order `u`, or `cut` on the cut of the complex overloads, where `cutoff` holds
fn shifted_cut<T: BesselArg>(
    cutoff: bool,
    z: T,
    u: f64,
    cut: fn(f64, C64) -> Option<C64>,
    f: fn(T, f64) -> T,
) -> T {
    let on_cut = cutoff.then(|| cut(u, C64::from(z.into()))).flatten();
    on_cut.map_or_else(|| f(z, u), |value| T::from_amos(value.into()))
}

/// `value` of J, Y or I at the order `u = v ± k`, plus unlike in scipy, the rounding error of `u`
/// times `slope`, the derivative in the order next to an integer (for Y, to a half-integer)
///
/// For `u < -|z|`, the function is nearly proportional to the distance `d` of its order to that
/// integer or half-integer, so that a rounding error `e` costs a relative error of about `e / d`.
fn correct_order<T: BesselArg>(
    v: f64,
    u: f64,
    z: T,
    d: f64,
    value: T,
    slope: impl FnOnce() -> Complex<f64>,
) -> T {
    let (_, e) = two_sum(v, (u - v).round());
    // Correct where `e / d` can cost a quarter of the bits, and the order `e^2` term is negligible.
    let matters = e.abs() > d * f64::EPSILON.powf(0.75) && e.abs() < f64::EPSILON.sqrt();
    let r = z.into().norm();
    if !matters || u >= -r || !value.into().is_finite() {
        return value;
    }
    // Skip the costly `slope` if the correction rounds away: |Y_u / J_u| and |K_u / I_u| are at
    // most about (2|u| / |z|)^(2|u|) here (DLMF 10.19.1, 10.41.1), and `e` is 0 for |u| < 1/2.
    if e.abs() * (-2.0 * u / r).powf(-2.0 * u) < f64::EPSILON {
        return value;
    }
    // If `slope` overflows, the sum is not finite and recovers in scaled form.
    T::from_amos(value.into() + slope() * e)
}

/// Derivatives of J and I at small noninteger orders
fn bessel_ji_prime<T: BesselArg>(
    kind: Kind,
    v: f64,
    z: T,
    n: u32,
    f: impl Fn(f64) -> T,
    recover: impl FnOnce(&[(f64, f64)]) -> Option<C64>,
) -> T {
    let (z, phase) = (C64::from(z.into()), bessel_parity(kind));
    // Unlike in scipy, differentiate the series (DLMF 10.2.2, 10.25.2) for |z| <= 1 when the
    // relative error O(eps / |v|) in (v - 1) + 1 can cost a quarter of the bits.
    let small = v != 0.0 && v.abs() < f64::EPSILON.sqrt().sqrt();
    if !(n > 0 && small && z != C64::ZERO && z.norm_sqr() <= 1.0) {
        let out = bessel_diff_formula(kind, v, z, n, &f);
        let out = bessel_prime_overflow(out, v, z, n, phase, f, recover);
        if z.re > 0.0 || v == v.trunc() {
            return out;
        }
        // Unlike in scipy, also shift the order before the rotation to the cut (DLMF 10.11.1,
        // 10.34.1), as `v - n` can round where its phase is almost 0.
        let prime = if kind == Kind::J {
            bessel_j_prime
        } else {
            bessel_i_prime
        };
        let out = keep_small_part(out.into().into(), v, z, || {
            let f = prime(v, Complex::from(-z), n).into();
            rotate(neg_if_odd(n, f), z.im.signum() * v)
        });
        return T::from_amos(out.into());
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

/// `out` from [`bessel_diff_formula`], or unlike in scipy, `recover` if a term overflowed (see
/// [`recover_bessel_prime`])
fn bessel_prime_overflow<T: BesselArg>(
    out: T,
    v: f64,
    z: C64,
    n: u32,
    sign: f64,
    f: impl Fn(f64) -> T,
    recover: impl FnOnce(&[(f64, f64)]) -> Option<C64>,
) -> T {
    let is_nan = out.into().is_nan();
    // The real functions are NaN there, unlike the complex ones.
    let on_cut = T::REAL && is_nan && z.re < 0.0;
    let real_inf = || T::REAL && !is_nan && prime_overflows(v, z.re, n, sign, f(v));
    if n == 0 || out.into().is_finite() || on_cut || real_inf() {
        return out;
    }
    recover_bessel_prime(n, sign, recover).map_or(out, |value| T::from_amos(value.into()))
}

/// Whether the size of `f = f_v(x)` implies that its `n`th derivative overflows
fn prime_overflows<T: BesselArg>(v: f64, x: f64, n: u32, sign: f64, f: T) -> bool {
    let (order, x, f) = (v.abs(), x.abs(), f.into().re);
    // A small f_v can mainly be the solution that does not grow, which is at most 1 here, such as
    // J_|v| in Y_v next to a negative half-integer v.
    let growing = f.abs() >= 2.0;
    // Where it grows, |f^(j+1) / f^(j)| is at least g(j).
    let shrink = if sign < 0.0 { x / order } else { 0.0 };
    let g = |j: u32| ((order + f64::from(j)) / x - shrink).max(1.0);
    let monotonic = sign > 0.0 || x <= order / 2.0;
    monotonic && growing && (f * (0..n).map(g).product::<f64>()).is_infinite()
}

/// The `n`th derivative from `recover`, which takes the shifts of the order with their weights, so
/// that each part of the derivative overflows on its own
fn recover_bessel_prime(
    n: u32,
    sign: f64,
    recover: impl FnOnce(&[(f64, f64)]) -> Option<C64>,
) -> Option<C64> {
    let scale = (-f64::from(n)).exp2();
    let shifts: Vec<_> = diff_terms(n, sign)
        .map(|(w, shift)| (w * scale, -shift))
        .collect();
    recover(&shifts)
}

/// The weights `sign^k C(n, k)` of the orders `v - shift` in [`bessel_diff_formula`], and the
/// shifts `n - 2k`
fn diff_terms(n: u32, sign: f64) -> impl Iterator<Item = (f64, f64)> {
    let nf = f64::from(n);
    (0..=n).map(f64::from).scan(1.0, move |w, k| {
        if k > 0.0 {
            *w = sign * (*w * (nf - k + 1.0)) / k;
        }
        Some((*w, nf - 2.0 * k))
    })
}

/// Difference of orders (DLMF 10.6.7, 10.29.5)
///
/// Translated from <https://github.com/scipy/scipy/blob/9531cc5/scipy/special/_basic.py#L803-L814>
#[inline]
fn bessel_diff_formula<T: BesselArg>(
    kind: Kind,
    v: f64,
    z: C64,
    n: u32,
    f: impl Fn(f64) -> T,
) -> T {
    if n == 0 {
        return f(v);
    }
    let (nf, sign) = (f64::from(n), bessel_parity(kind));
    // Unlike in scipy, also try Bessel's equation if the difference cancels. Keep the central
    // orders v ± 1 for odd n, or v and v ± 2 for even n, to seed the recurrence. Only n = 2 keeps
    // the initial f(v - n).
    let check = sign < 0.0 && n >= 2;
    // Unlike in scipy, turn all orders (except for K) if `turned` applies to the lowest, so that
    // their errors cancel.
    let lowest = (v.abs() - nf).max(0.0);
    let turned = |u| {
        (!T::REAL)
            .then(|| turned_like(lowest, kind, 1, u, z))
            .flatten()
    };
    let f = |u| turned(u).map_or_else(|| f(u), |w| T::from_amos(w.into()));
    let mut diff = f(v - nf);
    let mut near = [C64::ZERO, C64::ZERO, C64::from(diff.into())];
    let mut bound = if check { diff.into().norm() } else { 0.0 };
    for (w, shift) in diff_terms(n, sign).skip(1) {
        let y = f(v - shift);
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
    let j = |u| shifted_cut(cutoff, z, u, bessel_j_cut, T::bessel_j);
    let recover = |shifts: &[_]| recover_bessel(J_FROM_H, v, shifts, z.into().into(), C64::ZERO);
    let y = |u| shifted_cut(cutoff, z, u, bessel_y_cut, T::bessel_y);
    // dJ_u/du ~ pi Y_u for negative orders (DLMF 10.2.3)
    let d = integer_distance(v);
    let term = |u| correct_order(v, u, z, d, j(u), || y(u).into() * PI);
    let res = bessel_ji_prime(Kind::J, v, z, n, term, recover);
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
    let y = |u| shifted_cut(cutoff, z, u, bessel_y_cut, T::bessel_y);
    let z0 = C64::from(z.into());
    let recover = |shifts: &[_]| recover_bessel(Y_FROM_H, v, shifts, z0, C64::ZERO);
    let j = |u| shifted_cut(cutoff, z, u, bessel_j_cut, T::bessel_j);
    // dY_u/du ~ -pi J_u for negative orders (DLMF 10.2.3)
    let d = 0.5 - integer_distance(v);
    let term = |u| correct_order(v, u, z, d, y(u), || j(u).into() * -PI);
    let out = bessel_diff_formula(Kind::Y, v, z0, n, term);
    if T::REAL && out.into().is_nan() && prime_overflows(v, x, n, -1.0, y(v)) {
        // Unlike in scipy, alternate the sign of an overflowing Y_v (DLMF 10.9.7).
        return neg_if_odd(n, f64::INFINITY.copysign(y(v).into().re)).into();
    }
    bessel_prime_overflow(out, v, z0, n, -1.0, term, recover)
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
    let recover = |shifts: &[_]| recover_bessel_ik(I_FROM_H, v, shifts, z.into().into(), C64::ZERO);
    // dI_u/du ~ -2 cos(pi u) K_u for negative orders (DLMF 10.27.2)
    let slope = |u| z.bessel_k(u).into() * (-2.0 * cospi(u));
    let d = integer_distance(v);
    // `bessel_i` itself takes longer where it underflows.
    let term = |u| correct_order(v, u, z, d, z.bessel_i_xsf(u), || slope(u));
    bessel_ji_prime(Kind::I, v, z, n, term, recover)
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
    let (z0, k) = (C64::from(z.into()), |v| z.bessel_k(v));
    let recover = |shifts: &[_]| recover_bessel_ik(K_FROM_H, v, shifts, z0, C64::ZERO);
    let out = bessel_diff_formula(Kind::K, v, z0, n, k);
    let res = bessel_prime_overflow(out, v, z0, n, 1.0, k, recover);
    T::from_amos((neg_one_pow(n) * C64::from(res.into())).into())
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
    hankel_prime(v, z.into(), n, 1)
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
    hankel_prime(v, z.into(), n, 2)
}

fn hankel_prime(v: f64, z: num_complex::Complex<f64>, n: u32, m: i32) -> num_complex::Complex<f64> {
    let (out, z) = (hankel_prime_from_jy(v, z, n, m), C64::from(z));
    // On the real axis, both parts are infinite if Y overflows, but its product with sin(π v) or
    // cos(π v) can be finite.
    let one_inf = !out.is_nan() && (out.re.is_finite() || out.im.is_finite());
    if n == 0 || out.is_finite() || z.im == 0.0 && one_inf {
        return out;
    }
    let recover = |shifts: &[_]| recover_bessel(hankel(m), v, shifts, z, C64::ZERO);
    recover_bessel_prime(n, -1.0, recover).map_or(out, Into::into)
}

fn hankel_prime_from_jy(
    v: f64,
    z: num_complex::Complex<f64>,
    n: u32,
    m: i32,
) -> num_complex::Complex<f64> {
    let max_order = v.abs() + f64::from(n);
    // Unlike in scipy, keep both parts accurate next to the real axis.
    let h = |u| z.via(|z| keep_small_part_h(cyl_hankel_c64(u, z, 1, m, max_order), u, z, m));
    let kind = if m == 1 { Kind::H1 } else { Kind::H2 };
    let derivative = bessel_diff_formula(kind, v, C64::from(z), n, h);
    if n == 0 || derivative.is_finite() || z.im != 0.0 {
        return derivative;
    }
    // Unlike in scipy, recur from the neighbour with the smaller absolute order (DLMF 10.6.2), and
    // differentiate Bessel's equation (DLMF 10.2.1) for n > 1.
    let (z, h) = (C64::from(z), |v| C64::from(h(v)));
    let s = v.signum();
    let h0 = h(v);
    let dh = s * (h(v - s) - h0 * (v / z));
    let d = bessel_eq_diff(v, z, n, [h0, dh], |_| {});
    if n == 1 && d.is_finite() {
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
    // at |x| where d is not finite.
    let y = at_x(bessel_y_prime);
    let (a, b) = (h(j, 0.0), h(0.0, 1.0));
    let part = |a, b, d: f64| {
        if b == 0.0 {
            a
        } else if d.is_finite() {
            d
        } else {
            a + b * y
        }
    };
    c64(part(a.re, b.re, d.re), part(a.im, b.im, d.im)).into()
}
