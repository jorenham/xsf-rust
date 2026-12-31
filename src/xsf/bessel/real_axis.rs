//! Unlike in xsf, the small part of the Bessel functions next to the real axis, which AMOS loses as
//! it rounds relative to the large one, and next to the imaginary axis for integer orders

use core::cell::LazyCell;

use super::sequence::MAX_BATCH_LEN;
use super::{
    AMOS_MAX_ORDER, AmosBessel, C64, EPSILON_SQ, FRAC_2_PI, FRAC_PI_2, Kind, PI, amos, amos_hankel,
    bessel_i, bessel_ie, bessel_j, bessel_j_ratio, bessel_ke, bessel_y, c64, cephes_cospi,
    cyl_bessel_j_c64, cyl_hankel_unscaled_c64, hankel_from_jy, integer_distance, mul_exp, pow2,
    rotate,
};
use crate::xsf::sph_bessel::mul_i_pow;

/// `ε^(1/4)`: a part this much below the other one has lost a quarter of its digits
pub(super) const SMALL_PART: f64 = pow2(-13);

/// Whether `z = x + iy` has `y != 0` and `(y r)^4 <= ε` for `r = 1 + (|v| + 1) / |x|`
///
/// The nth derivative at `x` is at most about `n r` times as large as the previous one (DLMF
/// 10.6.1, 10.29.1), so that `y^5 f^(5)(x)` is negligible, unless `f'(x)` is almost 0.
pub(crate) fn is_next_to_real_axis(v: f64, z: C64) -> bool {
    z.im != 0.0 && z.im.abs() * (1.0 + (v.abs() + 1.0) / z.re.abs()) <= SMALL_PART
}

/// Whether `z` is imaginary or [next to the imaginary axis](is_next_to_real_axis), in AMOS's range
pub(super) fn is_next_to_imaginary_axis(v: f64, z: C64) -> bool {
    (f64::MIN_POSITIVE..=AMOS_MAX_ORDER).contains(&z.im.abs())
        && (z.re == 0.0 || is_next_to_real_axis(v, c64(z.im, z.re)))
        // otherwise the result over- or underflows (DLMF 10.7.3, 10.7.4, 10.52.1, 10.52.2)
        && (z.im.abs() >= 1.0 || z.im.abs().powf(v.abs() - 0.5) > 0.0)
}

/// `f(z)` from `f_at(u)` with `u = -iz` next to the positive real axis for the order `v`, or `None`
///
/// For `Im z < 0`, the result is from the conjugate of `z`. As mostly in xsf, a zero part is +0.
pub(crate) fn turn_to_real_axis(v: f64, z: C64, f_at: impl FnOnce(C64) -> C64) -> Option<C64> {
    is_next_to_imaginary_axis(v, z).then(|| turn(z, f_at))?
}

/// [`turn_to_real_axis`] where `z` is known to be next to the imaginary axis
fn turn(z: C64, f_at: impl FnOnce(C64) -> C64) -> Option<C64> {
    let w = f_at(c64(z.im.abs(), -z.re));
    (w.is_finite() && w.linf_norm() >= f64::MIN_POSITIVE)
        .then(|| C64::ZERO + if z.im < 0.0 { w.conj() } else { w })
}

/// Unlike in xsf, `f_v(z)` of this `kind` for integer `v` next to the imaginary axis, or `None`
///
/// Powers of `i` keep the parts apart (DLMF 10.4.3, 10.27.6, 10.27.8), where AMOS mixes them.
pub(super) fn turned(kind: Kind, kode: i32, v: f64, z: C64) -> Option<C64> {
    turned_like(v, kind, kode, v, z)
}

/// [`turned`] where it applies to `order`, so that all orders of a difference have similar errors
pub(crate) fn turned_like(order: f64, kind: Kind, kode: i32, v: f64, z: C64) -> Option<C64> {
    // K is from H2(u), which is corrected per order, so K turns per order too.
    let order = if kind == Kind::K { v } else { order };
    if v != v.trunc() || !is_next_to_imaginary_axis(order, z) {
        return None;
    }
    let x = z.im.abs();
    let real = |kind, v| match kind {
        Kind::J => bessel_j(v, x),
        Kind::I => i_at(v, x, kode),
        _ => mul_exp(bessel_ke(v, x), if kode == 1 { -x } else { 0.0 }),
    };
    turned_from(kind, kode, v, z, real, |u| cyl_hankel_unscaled_c64(v, u, 2))
}

/// [`turned_like`] from `h2(u) = H2_v(u)`, and from the `real` J, I and K at `x = |Im z|`, with
/// `e^-x I` and `e^x K` for `kode = 2`
fn turned_from(
    kind: Kind,
    kode: i32,
    v: f64,
    z: C64,
    real: impl Fn(Kind, f64) -> f64,
    h2: impl FnOnce(C64) -> C64,
) -> Option<C64> {
    let s = f64::from(kode - 1); // 1 for the scaled functions, and else 0
    turn(z, |u| {
        let (n, x) = (v as i64, u.re);
        let j_u = || taylor(real(Kind::J, v), -real(Kind::J, v + 1.0), -1.0, v, u);
        let j = || {
            let i = |v| real(Kind::I, v);
            mul_i_pow(n, taylor(i(v), i(v + 1.0), 1.0, v, u))
        };
        // `e^(tx) H1_v(iu)`
        let h1 = |t| {
            let k = |v| mul_exp(real(Kind::K, v), (t - s) * x);
            mul_i_pow(-1 - n, taylor(k(v), -k(v + 1.0), 1.0, v, u)) * FRAC_2_PI
        };
        match kind {
            Kind::J => j(),
            Kind::Y => mul_i_pow(-1, h1(-s) - j()),
            Kind::I => mul_i_pow(n, j_u()) * damping(u, kode),
            Kind::K => mul_i_pow(-1 - n, h2(u)) * FRAC_PI_2,
            // H1 grows for `Im z < 0`, and H2 for `Im z > 0`: `2 J` minus the decaying one
            _ if (kind == Kind::H1) != (z.im > 0.0) => (2.0 * j() - h1(-s)) * C64::cis(s * z.re),
            _ => h1(s) * C64::cis(-s * z.re),
        }
    })
}

/// [`turned`] for the `len` orders from `first`, with its real values from AMOS batches
pub(super) fn turned_batch(
    kind: Kind,
    kode: i32,
    first: f64,
    z: C64,
    len: usize,
) -> impl Fn(f64) -> Option<C64> {
    let (x, n) = (z.im.abs(), len + 1); // one order more, as `taylor` needs v + 1
    let batch = move |kernel: AmosBessel, kode| {
        LazyCell::new(move || {
            let mut values = [C64::NAN; MAX_BATCH_LEN + 1];
            kernel(x.into(), first, kode, n as i32, &mut values, &mut 0);
            values
        })
    };
    let (j, h1) = (batch(amos::besj, 1), batch(amos_hankel::<1>, 1));
    let (i, k) = (batch(amos::besi, kode), batch(amos::besk, kode));
    let real = move |kind, v| {
        let at = (v - first) as usize;
        let value = match kind {
            // H1 is faster and more accurate, but AMOS loses its J for `v > x`.
            Kind::J if first + n as f64 <= x => h1[at].re,
            Kind::J => j[at].re,
            Kind::Y => h1[at].im,
            Kind::I => i[at].re,
            _ => k[at].re,
        };
        // NaN sends an order that AMOS under- or overflows on to the scalar function.
        if value.is_normal() { value } else { f64::NAN }
    };
    move |v| {
        let jy = |kind, u| taylor(real(kind, v), -real(kind, v + 1.0), -1.0, v, u);
        let h2 = |u| jy(Kind::J, u) - C64::I * jy(Kind::Y, u);
        turned_from(kind, kode, v, z, &real, h2)
    }
}

/// `w = f_v(z)`, with its small part from `better` where it can lose digits next to the real axis
pub(crate) fn keep_small_part(w: C64, v: f64, z: C64, better: impl FnOnce() -> C64) -> C64 {
    // For `x < 0`, the rotation can leave both parts large, and then neither is lost.
    let can_be_lost = z.re > 0.0 || w.min_component_abs() < SMALL_PART * w.linf_norm();
    if !can_be_lost || !w.is_finite() || !is_next_to_real_axis(v, z) {
        return w;
    }
    match better() {
        u if !u.is_finite() => w,
        u if w.re.abs() < w.im.abs() => c64(u.re, w.im),
        u => c64(w.re, u.im),
    }
}

/// `f_v(x + iy)` up to `y^3`, from `f = f_v(x)` and `next = +-f_(v + 1)(x)`
///
/// - `f_v' = v / x f_v + next` (DLMF 10.6.2, 10.29.2)
/// - `f_v'' = (s + v^2 / x^2) f_v - f_v' / x` (DLMF 10.2.1, 10.25.1), with `s = -1` for J and Y,
///   and `s = 1` for I and K
fn taylor(f: f64, next: f64, s: f64, v: f64, z: C64) -> C64 {
    let (x, y, h) = (z.re, z.im, z.im / z.re);
    let vh_sq = (v * h).powi(2);
    let q = s * y * y + vh_sq;
    // the terms `y^n f^(n)(x)`
    let d1 = y * (v / x * f + next);
    let d2 = q * f - h * d1;
    let d3 = q * d1 - h * (2.0 * vh_sq * f + d2 - h * d1);
    c64(f - d2 / 2.0, d1 - d3 / 6.0)
}

/// J, Y or I at `z` from `w`, whose large part is right, and from `next` as in [`taylor`]
///
/// For `Re z < 0`, J and I are `e^(+-iπv) f_v(-z)` (DLMF 10.11.1, 10.34.1).
fn from_large_part(w: C64, v: f64, z: C64, s: f64, next: f64) -> C64 {
    let u = if z.re > 0.0 { z } else { -z };
    let phase = if z.re > 0.0 { 0.0 } else { z.im.signum() * v };
    let re = rotate(w, -phase).re;
    let f = re + (re - taylor(re, next, s, v, u).re);
    rotate(taylor(f, next, s, v, u), phase)
}

/// The factor `e^-|Im z|` of the scaled J and Y for `kode = 2`
fn damping(z: C64, kode: i32) -> f64 {
    if kode == 1 { 1.0 } else { (-z.im.abs()).exp() }
}

/// `w = J_v(z)`, or `e^-|Im z| J_v(z)` for `kode = 2`, with both parts accurate next to the real
/// axis
pub(super) fn keep_small_part_j(w: C64, v: f64, z: C64, kode: i32) -> C64 {
    keep_small_part(w, v, z, || {
        // For integers, `J_(v - 1)` also works, as `J_v' = -v / x J_v + J_(v - 1)` (DLMF 10.6.2)
        // and J_-v has the same phase. For `v < x`, it is as accurate and can be much faster.
        let is_lower = v == v.trunc() && (0.0..z.re.abs()).contains(&v);
        let step = if is_lower { -1.0 } else { 1.0 };
        let next = -step * cyl_bessel_j_c64(v + step, z.re.abs().into()).re * damping(z, kode);
        from_large_part(w, step * v, z, -1.0, next)
    })
}

/// [`keep_small_part_j`] for `Y_v(z)`
pub(super) fn keep_small_part_y(w: C64, v: f64, z: C64, kode: i32) -> C64 {
    keep_small_part(w, v, z, || {
        if z.re > 0.0 {
            let next = -bessel_y(v + 1.0, z.re) * damping(z, kode);
            return from_large_part(w, v, z, -1.0, next);
        }
        // DLMF 10.11.2
        let (x, s) = (-z.re, z.im.signum());
        let j = taylor(bessel_j(v, x), -bessel_j(v + 1.0, x), -1.0, v, -z);
        let y = taylor(bessel_y(v, x), -bessel_y(v + 1.0, x), -1.0, v, -z);
        (rotate(y, -s * v) + C64::I * (j * (2.0 * s * cephes_cospi(v)))) * damping(z, kode)
    })
}

/// Whether `error * K_v(x)` hides a quarter of the digits of `y (I_v' - I_v)(x)` for `x = |Re z|`
///
/// `I_v' / I_v` and `K_v / (π I_v)` are from the leading terms of DLMF 10.41.3 and 10.41.4.
fn is_hidden_by_k(v: f64, z: C64, error: f64) -> bool {
    let (v, x, r) = (v.abs(), z.re.abs(), v.hypot(z.re));
    let small = z.im * (r / x - 1.0 - x / (2.0 * r * r));
    let exponent = r - v * (v / x).asinh();
    small.abs() * SMALL_PART.powi(3) < error * (-2.0 * exponent).exp()
}

/// Whether AMOS loses the small part of I in its expansion for large arguments, which has a term
/// `+-i cos(πv) K_v / π` that is 0 on the real axis (DLMF 10.40.5)
fn is_lost_in_large_argument(v: f64, z: C64) -> bool {
    amos::i_sequence_method(z.norm(), v.abs()) == amos::IMethod::LargeArgument
        && is_hidden_by_k(v, z, cephes_cospi(v).abs().max(f64::EPSILON))
}

/// Whether AMOS loses the small part of I in Miller's algorithm, which starts next to the underflow
/// threshold
fn is_lost_in_miller(v: f64, z: C64) -> bool {
    z.im.abs() < EPSILON_SQ
        && amos::i_sequence_method(z.norm(), v.abs()) == amos::IMethod::MillerSeries
}

/// Whether AMOS loses the small part of a rotation by `e^(+-iπv)`, as it rounds `π r` for the
/// fractional part `r` of `|v|`, next to the zeros of the cosine and sine at `r = 1/2` and `r = 1`
fn is_lost_in_rotation(v: f64) -> bool {
    v.abs().fract() > SMALL_PART && integer_distance(2.0 * v) < SMALL_PART
}

/// `I_v(x)`, or `e^-x I_v(x)` for `kode = 2`
fn i_at(v: f64, x: f64, kode: i32) -> f64 {
    match bessel_ie(v, x) {
        ie if kode == 2 => ie,
        ie if ie.is_normal() => mul_exp(ie, x),
        _ => bessel_i(v, x),
    }
}

/// [`keep_small_part_j`] for `I_v(z)`, or `e^-|Re z| I_v(z)` for `kode = 2`
pub(crate) fn keep_small_part_i(w: C64, v: f64, z: C64, kode: i32) -> C64 {
    keep_small_part(w, v, z, || {
        let is_lost = is_lost_in_large_argument(v, z)
            || is_lost_in_miller(v, z)
            || z.re < 0.0 && is_lost_in_rotation(v);
        if !is_lost {
            return w;
        }
        from_large_part(w, v, z, 1.0, i_at(v + 1.0, z.re.abs(), kode))
    })
}

/// [`keep_small_part_j`] for `K_v(z)`, or `e^z K_v(z)` for `kode = 2`
pub(super) fn keep_small_part_k(w: C64, v: f64, z: C64, kode: i32) -> C64 {
    keep_small_part(w, v, z, || {
        let is_lost = z.re < 0.0
            && (is_lost_in_large_argument(v, z)
                || is_lost_in_rotation(v) && is_hidden_by_k(v, z, f64::EPSILON));
        if !is_lost {
            return w;
        }
        // DLMF 10.34.2, times `e^z` for `kode = 2`
        let (v, x, s) = (v.abs(), -z.re, z.im.signum());
        let i = taylor(i_at(v, x, kode), i_at(v + 1.0, x, kode), 1.0, v, -z);
        let k = |v| mul_exp(bessel_ke(v, x), if kode == 1 { -x } else { -2.0 * x });
        let k = taylor(k(v), -k(v + 1.0), 1.0, v, -z);
        let k = rotate(k, -s * v) - C64::I * (i * (s * PI));
        if kode == 1 { k } else { k * C64::cis(z.im) }
    })
}

/// `w = H_v(z)` of the kind `m`, with an accurate part from J_|v| next to the much larger one from
/// Y_|v| for `|Re z| < |v|`
///
/// For larger `|Re z|`, a part of H is only small next to a zero of J or Y.
pub(crate) fn keep_small_part_h(w: C64, v: f64, z: C64, m: i32) -> C64 {
    let (n, cut) = (v.abs(), z.re < 0.0);
    if z.re.abs() >= n || w.min_component_abs() >= SMALL_PART * w.linf_norm() {
        return w;
    }
    if cut && z.im < 0.0 {
        // DLMF 10.11.9
        return keep_small_part_h(w.conj(), v, z.conj(), 3 - m).conj();
    }
    keep_small_part(w, v, z, || {
        let u = if cut { -z } else { z };
        let j = bessel_j(n, u.re);
        // AMOS only loses J next to a much larger Y.
        if j.abs() > SMALL_PART * w.linf_norm() {
            return w;
        }
        // `H_v(z) = a J_n(u) + b Y_n(u)` with `|b| = 1`, also for complex J and Y
        let [a, b] = [(1.0, 0.0), (0.0, 1.0)].map(|jy| hankel_from_jy(n, m, cut, v < 0.0, jy));
        // J_n has no zeros up to its order, so that J_(n + 1) / J_n and the Wronskian (DLMF 10.5.2)
        // give both next orders.
        let ratio = bessel_j_ratio(n, 2.0 / u.re);
        let from_j = a * taylor(j, -ratio * j, -1.0, n, u);
        let from_y = |y| taylor(y, FRAC_2_PI / (u.re * j) - ratio * y, -1.0, n, u);
        // Y_n(u.re) from the large part of w
        let y = ((w - from_j) * b.conj()).re;
        from_j + b * from_y(2.0 * y - from_y(y).re)
    })
}
