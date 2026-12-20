use core::f64::consts::PI;

use num_bigint::BigInt;
use num_complex::{Complex, Complex64};
use num_traits::{Euclid, ToPrimitive};

use super::{fixed, jacobi_theta::cispi};
use crate::consts::MIN_SUBNORMAL_EXP;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;

/// Dedekind eta function $\eta(\tau)$
///
/// # Definition
///
/// $$
/// \eta(\tau) = e^{\pi i\tau/12}\prod_{n=1}^\infty (1-e^{2\pi i n\tau}),
/// $$
///
/// where `tau` lies in the upper half-plane $\Im\tau > 0$ [^DLMF].
///
/// - Returns `NaN` in both components if $\Im\tau\le 0$ or `tau` is not finite.
///
/// # See also
/// - [`jacobi_theta`](crate::jacobi_theta): Jacobi theta functions $\theta_j(z,q)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/27.14.E12>.
#[must_use]
pub fn dedekind_eta(tau: Complex64) -> Complex64 {
    if !tau.is_finite() || tau.im <= 0.0 {
        return C64::NAN.into();
    }

    // DLMF 23.15 and 27.14. Keep τ = a/b in fixed point for exact translations. The area
    // Im(a conj(b)) is invariant. Track η(original) = exp(iπk/12) η(a/b) / √b.
    let (x, y, shift) = fixed::pair(tau.re, tau.im);
    let area = &y << shift;
    let a = Complex::new(x, y);
    let b = Complex::new(BigInt::from(1) << shift, BigInt::ZERO);
    let (tau, mut root, mut k) = reduce(a, b, area, shift);
    let (x, y) = (tau.re, tau.im);
    if root.im > 0.0 {
        // Remove the quarter turn exactly at a rational cusp.
        root = c64(root.im, -root.re);
        k -= 3;
    }
    // DLMF 27.14.2-4. |q| <= exp(-π√3), so the omitted tail starts below 5e-29.
    let q = cispi(Dd::new(2.0 * x)) * (-2.0 * PI * y).exp();
    let q2 = q * q;
    let series = C64::ONE - q - q2 + q2 * q2 * q * (C64::ONE + q2);
    let phase = cispi((Dd::new(f64::from(k % 24)) + x) / 12.0);
    // Split the exponential so the reciprocal root can rescue an underflowing leading term.
    //
    // The leading -y/8 is exact, leaving only (π - 3)y/24 subject to rounding.
    let residual = ((Dd::FRAC_PI_2 - 1.5) / 12.0).hi;
    let h = (-0.125 * y).exp() * (-residual * y).exp();
    (phase * series / root.sqrt() * h * h).into()
}

/// Reduce a/b to the fundamental domain, returning the ratio, denominator and eta phase.
pub(super) fn reduce(
    mut a: Complex<BigInt>,
    mut b: Complex<BigInt>,
    area: BigInt,
    shift: i32,
) -> (C64, C64, i32) {
    let mut k = 0;
    let (x, y) = loop {
        let norm = b.norm_sqr();
        let dot = &a.re * &b.re + &a.im * &b.im;
        let n = (&dot + (&norm >> 1u32)).div_euclid(&norm);
        a -= &b * &n;
        k += (&n % 24i32).to_i32().unwrap();
        if a.norm_sqr() >= norm {
            let ratio = |v: BigInt| {
                let bits = -MIN_SUBNORMAL_EXP;
                fixed::to_f64(&((v << bits) / &norm), bits).unwrap()
            };
            break (ratio(dot - n * &norm), ratio(area));
        }
        // η(-1/τ) = √(-iτ) η(τ). Keep b in the upper half-plane so the principal
        // square roots compose, with a quarter turn in the opposite direction for -a.
        (a, b) = if a.im > BigInt::ZERO {
            k += 3;
            (-b, a)
        } else {
            k -= 3;
            (b, -a)
        };
    };

    let value = |v| fixed::to_f64(v, shift).unwrap();
    (c64(x, y), c64(value(&b.re), value(&b.im)), k)
}
