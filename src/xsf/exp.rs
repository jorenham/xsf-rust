//! `expm1`, `exp2`, and `exp10`: these use the implementations from the Rust standard library,
//! which (at least on Linux) are more accurate than the Cephes ones in xsf. Only the complex
//! `expm1` is translated into pure Rust from `xsf/exp.h` (scipy/xsf@92888e6).

use num_complex::Complex;

use crate::xsf::c64::{C64, ViaC64, c64};
use crate::xsf::cephes::consts::MAXLOG;
use crate::xsf::complex::{cmul_exp, sin_cos_glibc};
use crate::xsf::trig::cosm1;

/// Exponential of complex `z`
///
/// This replaces `std::exp(std::complex<double>)` from C++. For finite `z`, it is computed like
/// glibc's `cexp`, which, unlike `num_complex::Complex::exp`, doesn't overflow prematurely when
/// only `exp(z.re)` overflows (instead of NaN, the imaginary part of `exp(x + 0i)` is `0`). The
/// sign of the zero imaginary part of `exp(-inf + i(+-inf | NaN))` also follows glibc.
pub(crate) fn cexp(z: C64) -> C64 {
    if !z.is_finite() {
        if z.re == f64::NEG_INFINITY && !z.im.is_finite() {
            // like glibc (`num_complex` returns `0 + 0i` here)
            return c64(0.0, 0.0_f64.copysign(z.im));
        }
        // See the note in cexpm1(z) below.
        return Complex::from(z).exp().into();
    }

    let (sinix, cosix) = sin_cos_glibc(z.im);
    cmul_exp(c64(cosix, sinix), z.re)
}

// cexpm1(z) = cexp(z) - 1
//
// The imaginary part of this is easily computed via exp(z.real)*sin(z.imag)
// The real part is difficult to compute when there is cancellation e.g. when
// z.real = -log(cos(z.imag)).  There isn't a way around this problem  that
// doesn't involve computing exp(z.real) and/or cos(z.imag) to higher
// precision.
pub(crate) fn cexpm1(z: C64) -> C64 {
    if !z.is_finite() {
        // Unlike in xsf, the zero imaginary part of exp(-inf + iy) takes the sign of sin(y) for
        // finite y, and NaN +- 0i stays NaN +- 0i, as in C99 `cexp`.
        return (Complex::from(z).exp() - 1.0).into();
    }

    let mut ezr = 0.0;
    let x = if z.re <= -40.0 {
        -1.0
    } else if z.re > MAXLOG {
        // e^zr overflows: the -1 terms are negligible.
        // Unlike in xsf, e^z is scaled like `cexp`, also for Im z = 0, not as four factors
        // e^(z.re / 4).
        return cexp(z);
    } else {
        ezr = z.re.exp_m1();
        ezr * z.im.cos() + cosm1(z.im)
    };

    // don't compute exp(zr) too, unless necessary
    let y = if z.re > -1.0 {
        (ezr + 1.0) * z.im.sin()
    } else {
        z.re.exp() * z.im.sin()
    };

    c64(x, y)
}

pub trait ExpArg: crate::sealed::Sealed {
    fn expm1(self) -> Self;
}

impl ExpArg for f64 {
    #[inline]
    fn expm1(self) -> Self {
        self.exp_m1()
    }
}

impl ExpArg for Complex<f64> {
    #[inline]
    fn expm1(self) -> Self {
        self.via(cexpm1)
    }
}

/// Exponential minus one, $e^z - 1$, for real or complex $z$
///
/// Corresponds to [`scipy.special.expm1`][expm1].
///
/// [expm1]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.expm1.html
///
/// # Definition
///
/// $$
/// \mathrm{expm1}(z) = e^z - 1
/// $$
///
/// # See also
/// - [`exp2`]: base-2 exponential, $2^x$
/// - [`exp10`]: base-10 exponential, $10^x$
#[doc(alias = "exp_m1")]
#[must_use]
#[inline]
pub fn expm1<T: ExpArg>(z: T) -> T {
    z.expm1()
}

/// Base-2 exponential, $2^x$
///
/// Corresponds to [`scipy.special.exp2`][exp2].
///
/// [exp2]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.exp2.html
///
/// # Definition
///
/// $$
/// \mathrm{exp2}(x) = 2^x
/// $$
///
/// # See also
/// - [`expm1`]: exponential minus one, $e^z - 1$
/// - [`exp10`]: base-10 exponential, $10^x$
#[must_use]
#[inline]
pub fn exp2(x: f64) -> f64 {
    x.exp2()
}

/// Base-10 exponential, $10^x$
///
/// Corresponds to [`scipy.special.exp10`][exp10].
///
/// [exp10]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.exp10.html
///
/// # Definition
///
/// $$
/// \mathrm{exp10}(x) = 10^x
/// $$
///
/// # See also
/// - [`expm1`]: exponential minus one, $e^z - 1$
/// - [`exp2`]: base-2 exponential, $2^x$
#[must_use]
#[inline]
pub fn exp10(x: f64) -> f64 {
    10.0_f64.powf(x)
}

#[cfg(test)]
mod tests {
    use super::cexp;
    use crate::xsf::c64::c64;

    #[test]
    fn test_cexp_overflow() {
        // exp(z.re) overflows, but not all of exp(z) does (reference values from mpmath)
        xsref::assert_cases(
            |z| {
                let w = cexp(z);
                [w.re, w.im]
            },
            1e-15,
            &[
                (c64(709.9, 1.5), [1.429_883_248_952_389_1e307, f64::INFINITY]),
                (c64(1450.0, 5e-324), [f64::INFINITY, 2.635_016_970_633_634_3e306]),
            ],
        );

        // real z: inf + 0i instead of inf + NaN i (once or twice scaled, and z.re > 3 * 709)
        for re in [800.0, 1500.0, 3000.0] {
            let w = cexp(c64(re, -0.0));
            assert_eq!(w.re, f64::INFINITY);
            assert_eq!(w.im.to_bits(), (-0.0_f64).to_bits());
        }
    }
}
