//! Translated into pure Rust from `xsf/cpu/sph_harm.h` (scipy/xsf@01d7682).

use core::ffi::c_int;
use num_complex::Complex64;

use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::{ldexp_f64, two_prod};
use crate::xsf::complex::Num;
use crate::xsf::legendre::{
    LegendreTable, Mdspan, int, sph_legendre_p_for_each_n_m, sph_legendre_p_scaled,
};

fn sph_harm_y_phase(m: i32, phi: f64) -> C64 {
    // Unlike in xsf, also rotate by the rounding error of m φ, which grows with the product.
    let (angle, err) = two_prod(f64::from(m), phi);
    let phase = (C64::I * angle).exp();
    // Skipping an exact product also keeps the signs of zero.
    if err == 0.0 {
        phase
    } else {
        phase * c64(err.cos(), err.sin())
    }
}

#[allow(clippy::inline_always)]
#[inline(always)] // Avoid a call per table entry.
pub(crate) fn sph_harm_y_next(phase: C64, p: f64, scale: i32) -> C64 {
    match scale {
        0 => phase * p,
        1.. => phase * ldexp_f64(p, scale),
        // Unlike in xsf, apply the phase before rounding a scaled subnormal polynomial.
        _ => (phase * p).ldexp(scale),
    }
}

fn sph_harm_y_t(n: i32, m: i32, theta: f64, phi: f64) -> C64 {
    // Unlike in xsf, the phase is applied once, as only the last degree is kept.
    let (p, scale) = sph_legendre_p_scaled(n, m, theta);
    sph_harm_y_next(sph_harm_y_phase(m, phi), p, scale)
}

fn sph_harm_y_all_t<T: From<C64>>(theta: f64, phi: f64, mut res: Mdspan<'_, T, 2>) {
    let n_max = int(res.extent(0)) - 1;
    let m_max = (int(res.extent(1)) - 1) / 2;

    // Unlike in xsf, reuse each phase across degrees.
    let prepare_order = |m| {
        let col = if m >= 0 { m } else { m + 2 * m_max + 1 };
        (col, sph_harm_y_phase(m, phi))
    };
    sph_legendre_p_for_each_n_m(n_max, m_max, theta, prepare_order, |n, (col, phase), p, scale| {
        res[(n, col)] = sph_harm_y_next(phase, p, scale).into();
    });
}

/// Spherical harmonics $Y_n^m(\theta, \phi)$
///
/// Corresponds to [`scipy.special.sph_harm_y`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.sph_harm_y.html
///
/// # Definition
///
/// $$
/// Y_n^m(\theta, \phi)
/// = \sqrt{\frac{2n + 1}{4\pi} \frac{(n - m)!}{(n + m)!}} \\,
///   \mathsf{P}\_n^m(\cos \theta) \\, e^{i m \phi}
/// $$
///
/// for integer degree $n \ge 0$, integer order $|m| \le n$, polar (colatitudinal) angle $\theta$,
/// and azimuthal angle $\phi$ in radians, where $\mathsf{P}\_n^m$ is the Ferrers function of the
/// 1st kind with the Condon-Shortley phase $(-1)^m$ (see
/// [`assoc_legendre_p`](crate::assoc_legendre_p)) [^DLMF].
///
/// - Returns `0` for $|m| > n$.
/// - For $\theta \notin [0, \pi]$, the odd-order factor $\sqrt{1 - \cos^2 \theta}$ is taken as
///   $|\sin \theta|$.
///
/// With this convention, the first several spherical harmonics are
///
/// $$
/// \begin{align*}
/// Y_0^0(\theta, \phi)    &=  \sqrt{1 \over 4\pi} \\\\
/// Y_1^{-1}(\theta, \phi) &=  \sqrt{3 \over 8\pi} \\, \sin \theta \\, e^{-i \phi} \\\\
/// Y_1^0(\theta, \phi)    &=  \sqrt{3 \over 4\pi} \\, \cos \theta \\\\
/// Y_1^1(\theta, \phi)    &= -\sqrt{3 \over 8\pi} \\, \sin \theta \\, e^{ i \phi}
/// \end{align*}
/// $$
///
/// # Panics
/// - if `n` is greater than [`c_int::MAX`](core::ffi::c_int::MAX)
/// - if `|m|` is greater than [`c_int::MAX`](core::ffi::c_int::MAX)
///
/// # See also
/// - [`sph_harm_y_all`]: all spherical harmonics up to degree `n` and order `m`
/// - [`sph_legendre_p`](crate::sph_legendre_p): spherical Legendre polynomial ($\phi = 0$ factor)
/// - [`assoc_legendre_p`](crate::assoc_legendre_p): associated Legendre function of the 1st kind
/// - [`spin_sph_harm_y`](crate::spin_sph_harm_y): spin-weighted spherical harmonics
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/14.30.E1>.
#[must_use]
#[inline]
pub fn sph_harm_y(n: usize, m: isize, theta: f64, phi: f64) -> Complex64 {
    assert!(n <= c_int::MAX as usize);
    assert!(m.unsigned_abs() <= c_int::MAX as usize);
    sph_harm_y_t(n.try_into().unwrap(), m.try_into().unwrap(), theta, phi).into()
}

/// All spherical harmonics up to degree `n` and order `m`
///
/// Corresponds to [`scipy.special.sph_harm_y_all`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.sph_harm_y_all.html
///
/// # Definition
///
/// Table of shape `(n + 1, 2 * m + 1)` indexed by degree `0..=n` and order `-m..=m`, holding
/// $Y_j^k(\theta, \phi)$ (see [`sph_harm_y`]) [^DLMF].
///
/// # Panics
/// If the table size overflows `usize`, or its allocation exceeds `isize::MAX` bytes.
///
/// # See also
/// - [`sph_harm_y`]: spherical harmonic $Y_n^m(\theta, \phi)$
/// - [`sph_legendre_p_all`](crate::sph_legendre_p_all): all spherical Legendre polynomials up to
///   degree `n` and order `m`
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/14.30.E1>.
#[must_use]
#[inline]
pub fn sph_harm_y_all(n: usize, m: usize, theta: f64, phi: f64) -> LegendreTable<Complex64> {
    LegendreTable::from_writer(n, m, |res| sph_harm_y_all_t(theta, phi, res))
}
