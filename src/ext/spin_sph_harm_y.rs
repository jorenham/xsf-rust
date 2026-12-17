use core::f64::consts::PI;
use num_complex::Complex64;

use super::hahn::{BIG_EXP, recurrence};
use crate::sph_harm_y;
use crate::utils::neg_one_pow;
use crate::xsf::c64::c64;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::phase::{Quadrant, reduce_radians_dd};
use crate::xsf::sph_harm_y_next;

/// Spin-weighted spherical harmonics
///
/// # Definition
///
/// $$
/// {}\_sY_n^m(\theta, \phi) = (-1)^s \sqrt{\frac{2n+1}{4\pi}} \\, d^n_{m,-s}(\theta)
/// \\, e^{i m \phi}
/// $$
///
/// where $d^n_{m,-s}$ is Wigner's small $d$-matrix element as defined by Wiaux et al. [^WJV].
///
/// - $\theta$ is the polar angle and $\phi$ the azimuthal angle, in radians.
/// - For $s = 0$ this is [`sph_harm_y`].
/// - For $s \ne 0$ the result is `NaN` if an angle is not finite, and otherwise zero for $|s| > n$
///   or $|m| > n$.
///
/// # Panics
/// - if `n`, `|s|` or `|m|` is greater than [`i32::MAX`]
///
/// # See also
/// - [`sph_harm_y`]: spin-0 spherical harmonics $Y_n^m(\theta, \phi)$
/// - [`eval_jacobi`](crate::eval_jacobi): Jacobi polynomial $P_n^{(\alpha, \beta)}(z)$
///
/// [^WJV]: Y. Wiaux, L. Jacques and P. Vandergheynst, *Fast spin ±2 spherical harmonics transforms
///     and application in cosmology*, J. Comput. Phys. 226 (2007), eq. (4),
///     <https://arxiv.org/abs/astro-ph/0508514>.
#[must_use]
pub fn spin_sph_harm_y(s: isize, n: usize, m: isize, theta: f64, phi: f64) -> Complex64 {
    let k = s.unsigned_abs().max(m.unsigned_abs());
    assert!(i32::try_from(n.max(k)).is_ok());
    if s == 0 {
        return sph_harm_y(n, m, theta, phi);
    }
    if !theta.is_finite() || !phi.is_finite() {
        return Complex64::new(f64::NAN, f64::NAN);
    }
    if k > n {
        return Complex64::ZERO;
    }

    // In the Jacobi form of the Wigner sum, fold sqrt((h+a+b)! h! / ((h+a)! (h+b)!)) into the
    // half-angle powers. Keep the binary exponent through the recurrence.
    let (a, b, h) = (m.abs_diff(-s), m.abs_diff(s), n - k);
    // Keep the factor 1/2 in the exponent if halving theta can lose bits.
    let (half, mut scale) = if theta.abs() < 2.0 * f64::MIN_POSITIVE {
        (theta, -i64::from(a as u32))
    } else {
        (0.5 * theta, 0)
    };
    let (angle, q) = reduce_radians_dd(half);
    let (v, u) = Quadrant::from_index(q as u64).cos_sin_dd(angle);
    // The sign is (-1)^(s + max(m+s, 0)) by arXiv:0709.0093, Eqs. II.7-8.
    let mut d = Dd::new(neg_one_pow(m.max(-s).unsigned_abs()));
    for (x, count, offset) in [(u, a, b), (v, b, 0)] {
        let (f, e) = x.frexp();
        for i in 1..=count {
            let ratio = (h + offset + i) as f64 / (h + i) as f64;
            let (p, shift) = (d * f * ratio.sqrt()).frexp();
            d = p;
            scale += i64::from(e + shift);
        }
    }

    // DLMF 18.9.2 with P_{-1} = 0. Near a pole, rounding cos(theta) to +/-1 loses a term of order
    // n^2 sin^2(theta).
    let x = v * v - u * u;
    let (a, b) = (a as f64, b as f64);
    let (sum, diff) = (a + b, a - b);
    let coef = |i: f64| {
        let j = i - 1.0;
        let t = 2.0 * j + sum;
        (
            (x * (t * (t + 2.0)) + diff * sum) * (t + 1.0),
            Dd::new(2.0 * (j + a) * (j + b) * (t + 2.0)),
            Dd::new(2.0 * i * (i + sum) * t),
        )
    };
    let (p, shifts, _) = recurrence::<_, true>((h + 1) as u32, Dd::ZERO, d, coef, 0.0);
    let norm = ((2.0 * n as f64 + 1.0) / (4.0 * PI)).sqrt();
    // Reduce before multiplying so m phi cannot overflow or lose its low bits.
    let (angle, q) = reduce_radians_dd(phi);
    let (sin, cos) = (angle * m as f64).sin_cos();
    let (re, im) = Quadrant::from_index((q as u64).wrapping_mul(m as u64)).rotate(sin, cos);
    let exp = (scale + shifts * i64::from(BIG_EXP)).clamp(i32::MIN.into(), i32::MAX.into()) as i32;
    sph_harm_y_next(c64(re, im), p.hi * norm, exp).into()
}
