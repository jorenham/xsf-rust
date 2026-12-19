//! Translated into pure Rust from `xsf/ndtri_exp.h` (scipy/xsf@acc2ec6). Original author:
//! Albert Steppi.

use core::f64::consts::{FRAC_1_SQRT_2, SQRT_2};

use crate::consts::SQRT_FRAC_2_PI;
use crate::xsf::cephes::ndtri::ndtri_tail;

/// Return inverse of log CDF of normal distribution for very small y
///
/// For p sufficiently small, the inverse of the CDF of the normal
/// distribution can be approximated to high precision as a rational function
/// in sqrt(-2.0 * log(p)).
#[inline]
fn ndtri_exp_small_y(y: f64) -> f64 {
    // sqrt(-2 * y) is faster and has more precision but overflows when y < -DBL_MAX * 0.5
    let x = if y >= -f64::MAX * 0.5 {
        (-2.0 * y).sqrt()
    } else {
        SQRT_2 * (-y).sqrt()
    };
    let r = -ndtri_tail(x);

    // P2/Q2 are fitted for 8 <= x <= 64 and inaccurate up to x ~ 2^18, so refine with a Newton step
    // (DLMF 3.8.4) on log_ndtr(r) = log(erfcx(t) / 2) - t^2, with t = -r/sqrt(2), whose derivative
    // is sqrt(2/pi) / erfcx(t) (DLMF 7.2.2)
    if x > 64.0 && x < 262_144.0 {
        let t = -r * FRAC_1_SQRT_2;
        let e = crate::erfcx(t);
        r - ((e / 2.0).ln() - t * t - y) * e / SQRT_FRAC_2_PI
    } else {
        r
    }
}

/// Inverse of [`log_ndtr`](crate::log_ndtr), $\Phi^{-1}(e^y)$
///
/// Corresponds to [`scipy.special.ndtri_exp`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ndtri_exp.html
///
/// # Definition
///
/// The $x$ with
///
/// $$
/// \ln \Phi(x) = y, \qquad
/// \Phi(x) = \frac{1}{\sqrt{2\pi}} \int_{-\infty}^x e^{-t^2/2} \dd t
/// = \frac{1}{2} \erfc\left(-\frac{x}{\sqrt{2}}\right),
/// $$
///
/// where $y \le 0$, and $\erfc$ is the complementary error function [^DLMF].
///
/// - Returns $-\infty$ at $y = -\infty$, $\infty$ at $y = 0$, and `NaN` if $y > 0$.
/// - Accurate also for $y$ near 0, where $e^y$ rounds to 1, and for $y$ so negative that $e^y$
///   underflows.
///
/// # See also
/// - [`log_ndtr`](crate::log_ndtr): logarithm of the standard normal distribution function
/// - [`ndtr`](crate::ndtr): standard normal distribution function $\Phi(z)$
/// - [`ndtri`](crate::ndtri): inverse of $\Phi$, the probit function
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/7.2.E2>.
#[must_use]
#[inline]
pub fn ndtri_exp(y: f64) -> f64 {
    if y < -f64::MAX {
        f64::NEG_INFINITY
    } else if y < -2.0 {
        ndtri_exp_small_y(y)
    } else if y > -0.145_413_457_868_859_06 {
        // y > log1p(-exp(-2))
        -crate::ndtri(-y.exp_m1())
    } else {
        crate::ndtri(y.exp())
    }
}
