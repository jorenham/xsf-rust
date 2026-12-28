//! Unlike in xsf, the small part of J, Y, I and K next to the real axis, which AMOS loses as it
//! rounds relative to the large one

use super::{
    C64, EPSILON_SQ, PI, amos, bessel_ie, bessel_j, bessel_ke, bessel_y, c64, cephes_cospi,
    cyl_bessel_j_c64, integer_distance, mul_exp, pow2, rotate,
};

/// `ε^(1/4)`: a part this much below the other one has lost a quarter of its digits
const SMALL_PART: f64 = pow2(-13);

/// Whether `z = x + iy` has `y != 0` and `(y r)^4 <= ε` for `r = 1 + (|v| + 1) / |x|`
///
/// The nth derivative at `x` is at most about `n r` times as large as the previous one (DLMF
/// 10.6.1, 10.29.1), so that `y^5 f^(5)(x)` is negligible, unless `f'(x)` is almost 0.
fn is_next_to_real_axis(v: f64, z: C64) -> bool {
    z.im != 0.0 && z.im.abs() * (1.0 + (v.abs() + 1.0) / z.re.abs()) <= SMALL_PART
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
    let (x, y, t) = (z.re, z.im, z.im / z.re);
    let vt_sq = (v * t).powi(2);
    let q = s * y * y + vt_sq;
    let d1 = v / x * f + next;
    let y2_d2 = q * f - y * t * d1;
    let y2_d3 = (q + 2.0 * t * t) * d1 - (s * y * t + 3.0 * vt_sq / x) * f;
    c64(f - y2_d2 / 2.0, y * (d1 - y2_d3 / 6.0))
}

/// J, Y or I at `z` from `w`, whose large part is right, and from `next(x)` as in [`taylor`]
///
/// For `Re z < 0`, J and I are `e^(+-iπv) f_v(-z)` (DLMF 10.11.1, 10.34.1).
fn from_large_part(w: C64, v: f64, z: C64, s: f64, next: impl FnOnce(f64) -> f64) -> C64 {
    let (phase, u) = if z.re > 0.0 {
        (0.0, z)
    } else {
        (z.im.signum() * v, -z)
    };
    let (re, next) = (rotate(w, -phase).re, next(u.re));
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
    let next = |x: f64| -cyl_bessel_j_c64(v + 1.0, x.into()).re * damping(z, kode);
    keep_small_part(w, v, z, || from_large_part(w, v, z, -1.0, next))
}

/// [`keep_small_part_j`] for `Y_v(z)`
pub(super) fn keep_small_part_y(w: C64, v: f64, z: C64, kode: i32) -> C64 {
    let next = |x: f64| -bessel_y(v + 1.0, x) * damping(z, kode);
    keep_small_part(w, v, z, || {
        if z.re > 0.0 {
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
/// `I_v' / I_v - 1` is about `(v^2 / x - 1) / (2x)` (DLMF 10.40.1, 10.40.3), and `K_v / (π I_v)` is
/// from DLMF 10.41.3 and 10.41.4.
fn is_hidden_by_k(v: f64, z: C64, error: f64) -> bool {
    let (v, x) = (v.abs(), z.re.abs());
    let small = z.im * (v * v / x - 1.0) / (2.0 * x);
    let exponent = v.hypot(x) - v * (v / x).asinh();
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

/// [`keep_small_part_j`] for `I_v(z)`, or `e^-|Re z| I_v(z)` for `kode = 2`
pub(super) fn keep_small_part_i(w: C64, v: f64, z: C64, kode: i32) -> C64 {
    let next = |x: f64| mul_exp(bessel_ie(v + 1.0, x), if kode == 1 { x } else { 0.0 });
    keep_small_part(w, v, z, || {
        let is_lost = is_lost_in_large_argument(v, z)
            || is_lost_in_miller(v, z)
            || z.re < 0.0 && is_lost_in_rotation(v);
        if is_lost {
            from_large_part(w, v, z, 1.0, next)
        } else {
            w
        }
    })
}

/// [`keep_small_part_j`] for `K_v(z)`, or `e^z K_v(z)` for `kode = 2`
pub(super) fn keep_small_part_k(w: C64, v: f64, z: C64, kode: i32) -> C64 {
    if z.re > 0.0 {
        return w;
    }
    keep_small_part(w, v, z, || {
        let is_lost = is_lost_in_large_argument(v, z)
            || is_lost_in_rotation(v) && is_hidden_by_k(v, z, f64::EPSILON);
        if !is_lost {
            return w;
        }
        // DLMF 10.34.2, times `e^-x`
        let (v, x, s) = (v.abs(), -z.re, z.im.signum());
        let i = taylor(bessel_ie(v, x), bessel_ie(v + 1.0, x), 1.0, v, -z);
        let k = taylor(bessel_ke(v, x), -bessel_ke(v + 1.0, x), 1.0, v, -z);
        // `e^-2x` can underflow where the product is normal.
        let k = rotate(k, -s * v) * (-x).exp() * (-x).exp() - C64::I * (i * (s * PI));
        if kode == 1 {
            k.mul_exp(x)
        } else {
            k * C64::cis(z.im)
        }
    })
}
