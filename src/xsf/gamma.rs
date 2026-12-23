use num_complex::Complex;

use crate::ext::ln_abs_gamma_ratio_dd;
use crate::utils::{is_nonpos_int, pow2};
use crate::xsf::c64::{C64, ViaC64, c64};
use crate::xsf::cephes::consts::MAXGAM;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::gamma_quotient_dd;
use crate::xsf::digamma::negative_real_psi_sign;
use crate::xsf::loggamma::{cloggamma, exp_loggamma, gamma_complex, rgamma_large_negative};

pub trait GammaArg: crate::sealed::Sealed {
    fn xsf_gamma(self) -> Self;
}

impl GammaArg for f64 {
    #[inline]
    fn xsf_gamma(self) -> Self {
        crate::xsf::cephes::gamma_interpolated(self)
    }
}

impl GammaArg for Complex<f64> {
    #[inline]
    fn xsf_gamma(self) -> Self {
        self.via(gamma_complex::<false>)
    }
}

/// `xsf::gamma` for complex `z`, translated into pure Rust from `xsf/gamma.h` (scipy/xsf@b910883)
pub(crate) fn cgamma(z: C64) -> C64 {
    // Compute Gamma(z) using loggamma.
    if z.is_real() && is_nonpos_int(z.re) {
        // Poles
        return C64::NAN;
    }
    if z.re <= -pow2(53) && z.is_finite() {
        // For real(z) <= -2**53, every representable real part has even-integer
        // parity, and Gamma(z) underflows to signed zero.
        // Unlike in xsf, take the signs from 1/Γ(z) where its phase resolves them.
        return rgamma_large_negative(z).map_or(c64(0.0, 0.0_f64.copysign(z.im)), |w| {
            c64(0.0_f64.copysign(w.re), 0.0_f64.copysign(-w.im))
        });
    }
    // Unlike in xsf, keep the directional imaginary zero on the negative real axis.
    if z.is_real()
        && z.re < 0.0
        && let Some(psi_negative) = negative_real_psi_sign(z.re)
    {
        let re = crate::xsf::cephes::gamma(z.re);
        let derivative_negative = re.is_sign_negative() ^ psi_negative;
        return c64(re, if derivative_negative { -z.im } else { z.im });
    }
    if -(MAXGAM - 1.0) < z.re && z.re < MAXGAM && z.is_real() {
        // The real Gamma is more accurate, and its reflection formula cannot overflow here.
        return c64(crate::xsf::cephes::gamma(z.re), z.im);
    }
    // Unlike in xsf, keep only the magnitude where the computed Im(log Γ) is non-finite, and
    // exp(log Γ) where Re(log Γ) = -inf, or where it overflows with x, |y| > √max.
    exp_loggamma(cloggamma(z), z)
}

/// Gamma function $\Gamma(z)$ for real or complex argument
///
/// # Definition
///
/// $$
/// \Gamma(z) = \int_0^\infty t^{z-1} e^{-t} \dd t
/// $$
///
/// for $\Re z > 0$, and by analytic continuation elsewhere [^DLMF].
///
/// - For complex `x + i y` with `y = ±0` on the negative real axis away from poles and stationary
///   points, the imaginary zero follows the sign of `y * Γ′(x)`.
/// - For complex `x + i y` with `y = ±0` on the positive real axis where Γ(x) does not overflow,
///   the input imaginary zero is preserved.
///
/// # Types
/// - `T`: either [`f64`] or [`Complex<f64>`](num_complex::Complex)
///
/// # See also
/// - [`gammainc`]: regularized lower incomplete gamma function $P(a,x)$
/// - [`gammaincc`]: regularized upper incomplete gamma function $Q(a,x)$
/// - [`gammaln`]: logarithm of the absolute value of the gamma function, $\ln\abs{\Gamma(x)}$
/// - [`rgamma`](crate::rgamma): reciprocal gamma function $1 / \Gamma(z)$
/// - [`scipy.special.gamma`][scipy]: Corresponding function in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.gamma.html
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/5.2.E1>.
#[must_use]
#[inline]
pub fn gamma<T: GammaArg>(z: T) -> T {
    z.xsf_gamma()
}

/// Regularized lower incomplete gamma function $P(a,x)$
///
/// # Definition
///
/// $$
/// P(a,x) = \frac{1}{\Gamma(a)} \int_0^x t^{a-1} e^{-t} \dd t = 1 - Q(a,x)
/// $$
///
/// where $a > 0$, $x \ge 0$, and $Q(a,x)$ is the regularized upper incomplete gamma function
/// [^DLMF].
///
/// # See also
/// - [`gammaincc`]: regularized upper incomplete gamma function $Q(a,x)$
/// - [`gammaincinv`]: inverse of the regularized lower incomplete gamma function
/// - [`gammainccinv`]: inverse of the regularized upper incomplete gamma function
/// - [`gamma`]: gamma function $\Gamma(z)$
/// - [`scipy.special.gammainc`][scipy]: Corresponding function in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.gammainc.html
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.2.E4>.
#[doc(alias = "gamma_lr", alias = "gamma_p")]
#[must_use]
#[inline]
pub fn gammainc(a: f64, x: f64) -> f64 {
    crate::xsf::cephes::igam(a, x)
}

/// Regularized upper incomplete gamma function $Q(a,x)$
///
/// # Definition
///
/// $$
/// Q(a,x) = \frac{1}{\Gamma(a)} \int_x^\infty t^{a-1} e^{-t} \dd t = 1 - P(a,x)
/// $$
///
/// where $a > 0$, $x \ge 0$, and $P(a,x)$ is the regularized lower incomplete gamma function
/// [^DLMF].
///
/// # See also
/// - [`gammainc`]: regularized lower incomplete gamma function $P(a,x)$
/// - [`gammaincinv`]: inverse of the regularized lower incomplete gamma function
/// - [`gammainccinv`]: inverse of the regularized upper incomplete gamma function
/// - [`gamma`]: gamma function $\Gamma(z)$
/// - [`scipy.special.gammaincc`][scipy]: Corresponding function in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.gammaincc.html
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.2.E4>.
#[doc(alias = "gamma_ur", alias = "gamma_q")]
#[must_use]
#[inline]
pub fn gammaincc(a: f64, x: f64) -> f64 {
    crate::xsf::cephes::igamc(a, x)
}

/// Inverse of [`gammainc`] with respect to $x$
///
/// # Definition
///
/// The $x \ge 0$ with
///
/// $$
/// P(a,x) = \frac{1}{\Gamma(a)} \int_0^x t^{a-1} e^{-t} \dd t = p
/// $$
///
/// where $a > 0$, $0 \le p \le 1$, and $P$ is the regularized lower incomplete gamma function
/// [^DLMF].
///
/// # See also
/// - [`gammainc`]: regularized lower incomplete gamma function $P(a,x)$
/// - [`gammaincc`]: regularized upper incomplete gamma function $Q(a,x)$
/// - [`gammainccinv`]: inverse of the regularized upper incomplete gamma function
/// - [`gamma`]: gamma function $\Gamma(z)$
/// - [`scipy.special.gammaincinv`][scipy]: Corresponding function in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.gammaincinv.html
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.2.E4>.
#[must_use]
#[inline]
pub fn gammaincinv(a: f64, p: f64) -> f64 {
    crate::xsf::cephes::igami(a, p)
}

/// Inverse of [`gammaincc`] with respect to $x$
///
/// # Definition
///
/// The $x \ge 0$ with
///
/// $$
/// Q(a,x) = \frac{1}{\Gamma(a)} \int_x^\infty t^{a-1} e^{-t} \dd t = p
/// $$
///
/// where $a > 0$, $0 \le p \le 1$, and $Q$ is the regularized upper incomplete gamma function
/// [^DLMF].
///
/// # See also
/// - [`gammainc`]: regularized lower incomplete gamma function $P(a,x)$
/// - [`gammaincc`]: regularized upper incomplete gamma function $Q(a,x)$
/// - [`gammaincinv`]: inverse of the regularized lower incomplete gamma function
/// - [`gamma`]: gamma function $\Gamma(z)$
/// - [`scipy.special.gammainccinv`][scipy]: Corresponding function in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.gammainccinv.html
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.2.E4>.
#[must_use]
#[inline]
pub fn gammainccinv(a: f64, p: f64) -> f64 {
    crate::xsf::cephes::igamci(a, p)
}

/// Logarithm of the absolute value of [`gamma`], $\ln{\abs{\Gamma(x)}}$
///
/// # Definition
///
/// $$
/// \ln\abs{\Gamma(x)}, \qquad \Gamma(x) = \int_0^\infty t^{x-1} e^{-t} \dd t
/// $$
///
/// where $x$ is real, and $\Gamma$ extends to $x \le 0$ by analytic continuation [^DLMF].
///
/// - Returns $\infty$ at $x = 0, -1, -2, \ldots$ and at $x = -\infty$.
///
/// # See also
/// - [`gamma`]: gamma function $\Gamma(z)$
/// - [`gammasgn`]: sign of the gamma function, $\sgn \Gamma(x)$
/// - [`scipy.special.gammaln`][scipy]: Corresponding function in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.gammaln.html
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/5.2.E1>.
#[doc(alias = "lgamma")]
#[must_use]
#[inline]
pub fn gammaln(x: f64) -> f64 {
    if x == f64::NEG_INFINITY {
        // Unlike in xsf, return +inf: all finite binary64 inputs <= -2^52 are poles.
        f64::INFINITY
    } else {
        let y = crate::xsf::cephes::lgam(x);
        if x < 0.0 && y.abs() < 0.125 {
            // Unlike in xsf, recompute where the terms of `lgam` cancel by over three bits.
            gammaln_near_zero(x).unwrap_or(y)
        } else {
            y
        }
    }
}

/// `gammaln` near a zero `x < 0`, or `None` for `x < -33`, where it has none
#[cold]
fn gammaln_near_zero(x: f64) -> Option<f64> {
    let x = Dd::new(x);
    // Γ(x) = 1 / q
    let (_, q) = gamma_quotient_dd(x)?;
    let y = -(q.abs() - 1.0).hi.ln_1p();
    // Closer to the zero, the error of q, up to about 2^-54, is too large.
    if y.abs() < pow2(-12) {
        ln_abs_gamma_ratio_dd([x], []).map(f64::from)
    } else {
        Some(y)
    }
}

/// Sign of the gamma function, $\sgn \Gamma(x)$
///
/// # Definition
///
/// $$
/// \sgn \Gamma(x) = \frac{\Gamma(x)}{\abs{\Gamma(x)}}, \qquad
/// \Gamma(x) = \int_0^\infty t^{x-1} e^{-t} \dd t
/// $$
///
/// where $x \ne 0, -1, -2, \ldots$ is real, and $\Gamma$ extends to $x < 0$ by analytic
/// continuation [^DLMF].
///
/// - Returns $\pm 1$ at $x = \pm 0$, and `NaN` at $x = -1, -2, \ldots$ and at $x = -\infty$.
///
/// # See also
/// - [`gamma`]: gamma function $\Gamma(z)$
/// - [`gammaln`]: logarithm of the absolute value of the gamma function, $\ln\abs{\Gamma(x)}$
/// - [`scipy.special.gammasgn`][scipy]: Corresponding function in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.gammasgn.html
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/5.2.E1>.
#[must_use]
#[inline]
pub fn gammasgn(x: f64) -> f64 {
    crate::xsf::cephes::gammasgn(x)
}
