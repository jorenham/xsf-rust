//! Translated into pure Rust from `xsf/log.h` and `xsf/cephes/unity.h` (scipy/xsf@e58388a). The
//! real `log1p` uses `f64::ln_1p` from the Rust standard library instead, which (at least on Linux)
//! is more accurate than the Cephes one in xsf.

use core::f64::consts::LN_2;

use num_complex::Complex;

use crate::utils::pow2;
use crate::xsf::c64::{C64, ViaC64, c64};
use crate::xsf::cephes::consts::MACHEP;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;

// cephes/const.h
const MAXITER: u64 = 500;

/// Natural logarithm of complex `z`
///
/// This replaces `std::log(std::complex<double>)` from C++. Unlike `num_complex::Complex::ln`, it
/// doesn't lose precision near the unit circle (the real part is computed in double-double
/// precision there) or for extreme magnitudes (the input is scaled by a power of two), like
/// glibc's `clog`. For non-finite or zero `z`, the return values are as in C99 Annex G.
pub(crate) fn clog(z: C64) -> C64 {
    let (x, y) = (z.re, z.im);
    let m = x.abs().max(y.abs());

    let re = if m < f64::MIN_POSITIVE {
        // scale up subnormal inputs by 2^54
        let s = const { pow2(54) };
        (x * s).hypot(y * s).ln() - 54.0 * LN_2
    } else if m > f64::MAX / 2.0 {
        // scale down to avoid overflow in hypot
        (x * 0.5).hypot(y * 0.5).ln() + LN_2
    } else {
        let r = x.hypot(y);
        if (0.5..=2.0).contains(&r) {
            // ln(r) = log1p(x^2 + y^2 - 1) / 2, with x^2 + y^2 - 1 in double-double precision
            let (dx, dy) = (Dd::new(x), Dd::new(y));
            0.5 * f64::from(dx * dx + dy * dy + -1.0).ln_1p()
        } else {
            r.ln()
        }
    };
    c64(re, y.atan2(x))
}

fn clog1p_ddouble(zr: f64, zi: f64) -> C64 {
    let r = Dd::new(zr);
    let i = Dd::new(zi);
    let two = Dd::new(2.0);

    let rsqr = r * r;
    let isqr = i * i;
    let rtwo = two * r;
    let mut absm1 = rsqr + isqr;
    absm1 = absm1 + rtwo;

    let x = 0.5 * f64::from(absm1).ln_1p();
    let y = zi.atan2(zr + 1.0);
    c64(x, y)
}

// log(z + 1) = log(x + 1 + 1j*y)
//             = log(sqrt((x+1)**2 + y**2)) + 1j*atan2(y, x+1)
//
// Using atan2(y, x+1) for the imaginary part is always okay.  The real part
// needs to be calculated more carefully.  For |z| large, the naive formula
// log(z + 1) can be used.  When |z| is small, rewrite as
//
// log(sqrt((x+1)**2 + y**2)) = 0.5*log(x**2 + 2*x +1 + y**2)
//       = 0.5 * log1p(x**2 + y**2 + 2*x)
//       = 0.5 * log1p(hypot(x,y) * (hypot(x, y) + 2*x/hypot(x,y)))
//
// This expression suffers from cancellation when x < 0 and
// y = +/-sqrt(2*fabs(x)). To get around this cancellation problem, we use
// double-double precision when necessary.
pub(crate) fn clog1p(mut z: C64) -> C64 {
    if !z.is_finite() {
        z += 1.0;
        return clog(z);
    }

    let zr = z.re;
    let zi = z.im;

    if zi == 0.0 && zr >= -1.0 {
        return c64(zr.ln_1p(), 0.0);
    }

    let az = z.norm();
    if az < 0.707 {
        let azi = zi.abs();
        if zr < 0.0 && (-zr - azi * azi / 2.0).abs() / (-zr) < 0.5 {
            return clog1p_ddouble(zr, zi);
        }
        let x = 0.5 * (az * (az + 2.0 * zr / az)).ln_1p();
        let y = zi.atan2(zr + 1.0);
        return c64(x, y);
    }

    z += 1.0;
    clog(z)
}

pub trait LogArg: crate::sealed::Sealed {
    fn xsf_log1p(self) -> Self;
    fn xsf_xlogy(self, x: Self) -> Self;
    fn xsf_xlog1py(self, x: Self) -> Self;
}

impl LogArg for f64 {
    #[inline]
    fn xsf_log1p(self) -> Self {
        self.ln_1p()
    }

    #[inline]
    fn xsf_xlogy(self, x: Self) -> Self {
        let y = self;
        if x == 0.0 && !y.is_nan() {
            return 0.0;
        }

        x * y.ln()
    }

    #[inline]
    fn xsf_xlog1py(self, x: Self) -> Self {
        let y = self;
        if x == 0.0 && !y.is_nan() {
            return 0.0;
        }

        x * y.ln_1p()
    }
}

// Unlike in xsf, the complex multiplication of num-complex has no C99 Annex G inf/NaN recovery
// (e.g. `__muldc3`): `xlogy(1+1j, inf+NaNj)` is `NaN+NaNj`, not `inf+infj`.
impl LogArg for Complex<f64> {
    #[inline]
    fn xsf_log1p(self) -> Self {
        self.via(clog1p)
    }

    #[inline]
    fn xsf_xlogy(self, x: Self) -> Self {
        let y = self;
        if x == Complex::ZERO && !y.is_nan() {
            return Complex::ZERO;
        }

        x * y.via(clog)
    }

    #[inline]
    fn xsf_xlog1py(self, x: Self) -> Self {
        let y = self;
        if x == Complex::ZERO && !y.is_nan() {
            return Complex::ZERO;
        }

        x * y.via(clog1p)
    }
}

/// Logarithm of one plus the argument, $\ln(1 + z)$, for real or complex $z$
///
/// Corresponds to [`scipy.special.log1p`][log1p].
///
/// [log1p]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.log1p.html
///
/// # Definition
///
/// $$
/// \mathrm{log1p}(z) = \ln(1 + z)
/// $$
///
/// where $\ln$ is the principal branch.
///
/// - Returns `NaN` for `f64` $z < -1$.
///
/// # See also
/// - [`expm1`](crate::expm1): exponential minus one, $e^z - 1$
/// - [`cosm1`](crate::cosm1): cosine minus one, $\cos x - 1$
/// - [`log1pmx`]: $\ln(1 + x) - x$
#[doc(alias = "ln_1p", alias = "log_1p")]
#[must_use]
#[inline]
pub fn log1p<T: LogArg>(z: T) -> T {
    z.xsf_log1p()
}

/// Difference $\ln(1 + x) - x$
///
/// Has no analogue in `scipy.special`.
///
/// # Definition
///
/// $$
/// \mathrm{log1pmx}(x) = \ln(1 + x) - x
/// $$
///
/// # See also
/// - [`log1p`]: logarithm of one plus the argument, $\ln(1 + z)$
#[must_use]
#[inline]
pub fn log1pmx(x: f64) -> f64 {
    if x.abs() < 0.5 {
        // Unlike in xsf, start with the n = 2 term, scaled before squaring, so that a subnormal
        // -x^2/2 rounds once. Adding 0.0 keeps the +0 of xsf where it underflows.
        let mut xfac = -x * x;
        let mut res = 0.0 + x * (-0.5 * x);

        for n in 3..MAXITER {
            xfac *= -x;
            let term = xfac / n as f64;
            res += term;
            // Unlike in xsf, stop even when both the term and tolerance are zero
            if term.abs() <= MACHEP * res.abs() {
                break;
            }
        }
        res
    } else {
        x.ln_1p() - x
    }
}

/// Product $x \ln y$ for real or complex $x$ and $y$
///
/// Corresponds to [`scipy.special.xlogy`][xlogy].
///
/// [xlogy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.xlogy.html
///
/// # Definition
///
/// $$
/// \mathrm{xlogy}(x, y) = x \ln y
/// $$
///
/// where $\ln$ is the principal branch.
///
/// - Returns $0$ if $x = 0$, unless $y$ is `NaN`.
/// - Returns `NaN` for `f64` $x \ne 0$ and $y < 0$.
///
/// # See also
/// - [`xlog1py`]: product $x \ln(1 + y)$
#[doc(alias = "x_ln_y", alias = "x_log_y")]
#[must_use]
#[inline]
pub fn xlogy<T: LogArg>(x: T, y: T) -> T {
    y.xsf_xlogy(x)
}

/// Product $x \ln(1 + y)$ for real or complex $x$ and $y$
///
/// Corresponds to [`scipy.special.xlog1py`][xlog1py].
///
/// [xlog1py]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.xlog1py.html
///
/// # Definition
///
/// $$
/// \mathrm{xlog1py}(x, y) = x \ln(1 + y)
/// $$
///
/// where $\ln$ is the principal branch.
///
/// - Returns $0$ if $x = 0$, unless $y$ is `NaN`.
/// - Returns `NaN` for `f64` $x \ne 0$ and $y < -1$.
///
/// # See also
/// - [`xlogy`]: product $x \ln y$
#[doc(alias = "x_ln_1py", alias = "x_log_1py")]
#[must_use]
#[inline]
pub fn xlog1py<T: LogArg>(x: T, y: T) -> T {
    y.xsf_xlog1py(x)
}

#[cfg(test)]
mod tests {
    use crate::consts::DENORM_MIN;
    use crate::xsf::c64::c64;

    #[test]
    fn test_clog() {
        use super::clog;

        // near the unit circle: |z|^2 = 1 + 2^-40 exactly, so ln|z| = 2^-41 - 2^-82 + ...
        let z = c64(1.0, 2f64.powi(-20));
        xsref::assert_close(clog(z).re, 2f64.powi(-41) - 2f64.powi(-82), 1e-15, z);
        // extreme magnitudes
        let z = c64(f64::MAX, f64::MAX);
        xsref::assert_close(clog(z).re, 710.129_286_483_663_9, 1e-15, z);
        let z = c64(DENORM_MIN, DENORM_MIN);
        xsref::assert_close(clog(z).re, -744.093_498_331_101_4, 1e-15, z);
    }
}
