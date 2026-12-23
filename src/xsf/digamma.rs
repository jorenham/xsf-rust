//! Translated into pure Rust from `xsf/digamma.h` (scipy/xsf@9ee9933).

use core::array;
use core::f64::consts::PI;
use std::sync::LazyLock;

use crate::ext::digamma_regular;
use crate::xsf::c64::{C64, ViaC64, c64};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::zeta;
use crate::xsf::complex::Num;
use crate::xsf::reflection_cos_sin;

// All of the following were computed with mpmath
/// Location of the positive root
const DIGAMMA_POSROOT: f64 = 1.461_632_144_968_362_2;
/// Value of the positive root
const DIGAMMA_POSROOTVAL: f64 = -9.241_265_521_729_427e-17;
/// Location of the negative root
const DIGAMMA_NEGROOT: f64 = -0.504_083_008_264_455_4;
/// Value of the negative root
const DIGAMMA_NEGROOTVAL: f64 = 7.289_763_902_976_895e-17;

// Unlike in xsf, cache the zeta coefficients.
static POSROOT_ZETA: LazyLock<[f64; 99]> =
    LazyLock::new(|| array::from_fn(|i| zeta(f64::from(i as u32 + 2), DIGAMMA_POSROOT)));
static NEGROOT_ZETA: LazyLock<[f64; 99]> =
    LazyLock::new(|| array::from_fn(|i| zeta(f64::from(i as u32 + 2), DIGAMMA_NEGROOT)));

/// `xsf::detail::digamma_zeta_series`
fn digamma_zeta_series<T: Num>(z: T, root: f64, rootval: f64, zetas: &[f64; 99]) -> T {
    let mut res = T::from(rootval);
    let mut coeff = T::from(-1.0);

    let z = z - root;
    for &zeta in zetas {
        coeff = coeff * -z;
        let term = coeff * zeta;
        res = res + term;
        if term.abs() < f64::EPSILON * res.abs() {
            break;
        }
    }
    res
}

fn digamma_forward_recurrence(z: C64, psiz: C64, n: i32) -> C64 {
    /* Compute digamma(z + n) using digamma(z) using the recurrence
     * relation
     *
     * digamma(z + 1) = digamma(z) + 1/z.
     *
     * See https://dlmf.nist.gov/5.5#E2 */
    (0..n).fold(psiz, |res, k| res + 1.0 / (z + f64::from(k)))
}

fn digamma_backward_recurrence(z: C64, psiz: C64, n: i32) -> C64 {
    /* Compute digamma(z - n) using digamma(z) and a recurrence relation. */
    (1..=n).fold(psiz, |res, k| res - 1.0 / (z - f64::from(k)))
}

fn digamma_asymptotic_series(z: C64) -> C64 {
    /* Evaluate digamma using an asymptotic series. See
     *
     * https://dlmf.nist.gov/5.11#E2 */
    const BERNOULLI2K: [f64; 16] = [
        1.666_666_666_666_666_6e-1,
        -3.333_333_333_333_333e-2,
        2.380_952_380_952_380_8e-2,
        -3.333_333_333_333_333e-2,
        7.575_757_575_757_576e-2,
        -2.531_135_531_135_531e-1,
        1.166_666_666_666_666_7,
        -7.092_156_862_745_098,
        5.497_117_794_486_215_6e1,
        -5.291_242_424_242_424e2,
        6.192_123_188_405_797e3,
        -8.658_025_311_355_312e4,
        1.425_517_166_666_666_7e6,
        -2.729_823_106_781_609_4e7,
        6.015_808_739_006_424e8,
        -1.511_631_576_709_215_7e10,
    ];
    let rzz = 1.0 / z / z;
    let mut zfac = C64::ONE;

    if !z.is_finite() {
        /* Check for infinity (or nan) and return early.
         * Result of division by complex infinity is implementation dependent.
         * and has been observed to vary between C++ stdlib and CUDA stdlib.
         */
        return z.ln();
    }

    let mut res = z.ln() - 0.5 / z;

    for (k, &b2k) in (1_u32..17).zip(&BERNOULLI2K) {
        zfac *= rzz;
        let term = -b2k * zfac / (2.0 * f64::from(k));
        res += term;
        if term.norm() < f64::EPSILON * res.norm() {
            break;
        }
    }
    res
}

// The real-axis derivatives of gamma and reciprocal gamma depend on this sign.
pub(super) fn negative_real_psi_sign(x: f64) -> Option<bool> {
    let psi = crate::xsf::cephes::psi(x);
    (psi.abs() > reflection_margin((-x).ln_1p())).then(|| psi.is_sign_negative())
}

// Near a zero of ψ its reflection terms (of order log(1 − x)) nearly cancel.
pub(super) fn reflection_margin(log_terms: f64) -> f64 {
    32.0 * f64::EPSILON * (1.0 + log_terms)
}

/// Below this, the real `digamma` uses double-double for `x < -1`, and `gammaln` for `x < -2`. Just
/// above it, their relative error is at most about 1e-13 for `x > -30`, and 5e-13 for a huge `|x|`.
pub(super) const NEAR_ZERO: f64 = 1.0 / 64.0;

/// `xsf::digamma` for real `z`, accurate only absolutely near its zeros below -1
pub(crate) fn digamma_plain(z: f64) -> f64 {
    /* Wrap Cephes' psi to take advantage of the series expansion around
     * the smallest negative zero.
     */
    if (z - DIGAMMA_NEGROOT).abs() < 0.3 {
        return digamma_zeta_series(z, DIGAMMA_NEGROOT, DIGAMMA_NEGROOTVAL, &NEGROOT_ZETA);
    }
    crate::xsf::cephes::psi(z)
}

/// `xsf::digamma` for real `z`
fn digamma_f64(z: f64) -> f64 {
    if z >= -1.0 {
        digamma_plain(z)
    } else {
        let psi = digamma_plain(z);
        if psi.abs() < NEAR_ZERO {
            // Unlike in xsf, use double-double near the zeros below -1, where `psi` cancels.
            digamma_reflected(z).unwrap_or(psi)
        } else {
            psi
        }
    }
}

/// ψ(x) for `x < 0` by reflection in double-double (<https://dlmf.nist.gov/5.5.E4>)
#[cold]
fn digamma_reflected(x: f64) -> Option<f64> {
    let x = Dd::new(x);
    let (cos, sin) = reflection_cos_sin(2.0 * x);
    let (psi, _) = digamma_regular(1.0 - x)?;
    Some((psi - 2.0 * Dd::FRAC_PI_2 * cos / sin).hi)
}

/// `xsf::digamma` for complex `z`
fn digamma_c64(mut z: C64) -> C64 {
    /*
     * Compute the digamma function for complex arguments. The strategy
     * is:
     *
     * - Around the two zeros closest to the origin (posroot and negroot)
     * use a Taylor series with precomputed zero order coefficient.
     * - If close to the origin, use a recurrence relation to step away
     * from the origin.
     * - If close to the negative real axis, use the reflection formula
     * to move to the right halfplane.
     * - If |z| is large (> 16), use the asymptotic series.
     * - If |z| is small, use a recurrence relation to make |z| large
     * enough to use the asymptotic series.
     */
    // Unlike in xsf (scipy/xsf#157), non-finite `z` is not handled separately.
    let mut absz = z.norm();
    let mut res = C64::ZERO;
    /* Use the asymptotic series for z away from the negative real axis
     * with abs(z) > smallabsz. */
    let smallabsz = 16.0;
    /* Use the reflection principle for z with z.real < 0 that are within
     * smallimag of the negative real axis.
     * int smallimag = 6  # unused below except in a comment */

    if z.re <= 0.0 && z == c64(z.re.ceil(), 0.0) {
        // Poles
        return C64::NAN;
    }
    if (z - DIGAMMA_NEGROOT).norm() < 0.3 {
        // First negative root.
        return digamma_zeta_series(z, DIGAMMA_NEGROOT, DIGAMMA_NEGROOTVAL, &NEGROOT_ZETA);
    }

    if z.re < 0.0 && z.im.abs() < smallabsz {
        /* Reflection formula for digamma. See
         *
         *https://dlmf.nist.gov/5.5#E4
         */
        res = -PI * z.cospi() / z.sinpi();
        z = 1.0 - z;
        absz = z.norm();
    }

    if absz < 0.5 {
        /* Use one step of the recurrence relation to step away from
         * the pole. */
        res = -1.0 / z;
        z += 1.0;
        absz = z.norm();
    }

    if (z - DIGAMMA_POSROOT).norm() < 0.5 {
        res += digamma_zeta_series(z, DIGAMMA_POSROOT, DIGAMMA_POSROOTVAL, &POSROOT_ZETA);
    } else if absz > smallabsz {
        res += digamma_asymptotic_series(z);
    } else if z.re >= 0.0 {
        let n = (smallabsz - absz).trunc() + 1.0;
        let init = digamma_asymptotic_series(z + n);
        res += digamma_backward_recurrence(z + n, init, n as i32);
    } else {
        // z.real() < 0, absz < smallabsz, and z.imag() > smallimag
        let n = ((smallabsz - absz).trunc() - 1.0).max(0.0);
        let init = digamma_asymptotic_series(z - n);
        res += digamma_forward_recurrence(z - n, init, n as i32);
    }
    res
}

pub trait DigammaArg: crate::sealed::Sealed {
    fn digamma(self) -> Self;
}

impl DigammaArg for f64 {
    #[inline]
    fn digamma(self) -> Self {
        digamma_f64(self)
    }
}

impl DigammaArg for num_complex::Complex<f64> {
    #[inline]
    fn digamma(self) -> Self {
        self.via(digamma_c64)
    }
}

/// Digamma function $\psi(z)$ for real or complex input
///
/// Corresponds to [`scipy.special.digamma`][digamma].
///
/// [digamma]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.digamma.html
///
/// # Definition
///
/// $$
/// \psi(z) = \frac{\Gamma\'(z)}{\Gamma(z)}
/// $$
///
/// where $z \ne 0, -1, -2, \ldots$, and $\Gamma$ is the [gamma function](crate::gamma) [^DLMF].
///
/// # See also
/// - [`polygamma`](crate::polygamma): polygamma function $\psi^{(n)}(x)$
/// - [`digammainv`](crate::digammainv): inverse of the digamma function
/// - [`ln_sub_digamma`]: difference $\ln x - \psi(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/5.2.E2>.
#[doc(alias = "psi")]
#[must_use]
#[inline]
pub fn digamma<T: DigammaArg>(x: T) -> T {
    x.digamma()
}

/// Difference $\ln x - \psi(x)$ for positive real input
///
/// # Definition
///
/// $$
/// \ln x - \psi(x), \qquad \psi(x) = \frac{\Gamma\'(x)}{\Gamma(x)}
/// $$
///
/// where $x > 0$, and $\Gamma$ is the gamma function [^DLMF].
///
/// - The difference stays accurate for large $x$, where direct subtraction suffers from
///   cancellation.
///
/// # Arguments
/// - `x` - Positive real argument.
///
/// # Returns
/// $\ln x - \psi(x)$. Returns NaN when $x \leq 0$ or the argument is NaN, and $+0$ at $+\infty$.
/// Returns $+\infty$ if the result overflows.
///
/// # See also
/// - [`digamma`]: digamma function $\psi(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/5.2.E2>.
#[must_use]
#[inline]
pub fn ln_sub_digamma(x: f64) -> f64 {
    crate::xsf::cephes::ln_sub_psi(x)
}
