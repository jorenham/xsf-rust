use core::f64::consts::{FRAC_PI_2, LN_2};
use core::ops::{Add, Div, Mul, Neg, Sub};

use crate::utils::pow2;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64, ldexp_f64};
use crate::xsf::cephes::polevl::polevl;
use crate::xsf::log::clog;
use crate::xsf::phase::Quadrant;
use crate::xsf::trig::{cephes_cospi, cephes_sinpi};

/// Square root of complex `z`
///
/// This replaces `std::sqrt(std::complex<double>)` in C++. Unlike `num_complex::Complex::sqrt`,
/// which uses the polar form, it avoids the cancellation in `|z| +- Re z`, and it scales `z` to
/// avoid premature overflow and underflow.
///
/// Translated from FreeBSD's `lib/msun/src/s_csqrt.c`:
///
/// > Copyright (c) 2007 David Schultz <das@FreeBSD.ORG>
/// > All rights reserved.
/// >
/// > Redistribution and use in source and binary forms, with or without
/// > modification, are permitted provided that the following conditions
/// > are met:
/// > 1. Redistributions of source code must retain the above copyright
/// >    notice, this list of conditions and the following disclaimer.
/// > 2. Redistributions in binary form must reproduce the above copyright
/// >    notice, this list of conditions and the following disclaimer in the
/// >    documentation and/or other materials provided with the distribution.
/// >
/// > THIS SOFTWARE IS PROVIDED BY THE AUTHOR AND CONTRIBUTORS ``AS IS'' AND
/// > ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
/// > IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
/// > ARE DISCLAIMED.  IN NO EVENT SHALL THE AUTHOR OR CONTRIBUTORS BE LIABLE
/// > FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
/// > DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS
/// > OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
/// > HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
/// > LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY
/// > OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF
/// > SUCH DAMAGE.
#[allow(clippy::eq_op)] // `b - b` is NaN for infinite `b`
pub(crate) fn csqrt(z: C64) -> C64 {
    /* For avoiding overflow for components >= DBL_MAX / (1 + sqrt(2)). */
    const THRESH: f64 = 7.446_288_774_449_766e307; // 0x1.a827999fcef32p+1022
    const TWO_M1020: f64 = pow2(-1020);
    const TWO_54: f64 = pow2(54);
    const TWO_M27: f64 = pow2(-27);

    let mut a = z.re;
    let mut b = z.im;

    /* Handle special cases. */
    if a == 0.0 && b == 0.0 {
        return c64(0.0, b);
    }
    if b.is_infinite() {
        return c64(f64::INFINITY, b);
    }
    if a.is_nan() {
        let t = (b - b) / (b - b); /* raise invalid if b is not a NaN */
        return c64(a + 0.0 + t, a + 0.0 + t); /* NaN + NaN i */
    }
    if a.is_infinite() {
        /*
         * csqrt(inf + NaN i)  = inf +  NaN i
         * csqrt(inf + y i)    = inf +  0 i
         * csqrt(-inf + NaN i) = NaN +- inf i
         * csqrt(-inf + y i)   = 0   +  inf i
         */
        if a.is_sign_negative() {
            return c64((b - b).abs(), a.copysign(b));
        }
        return c64(a, (b - b).copysign(b));
    }
    if b.is_nan() {
        let t = (a - a) / (a - a); /* raise invalid */
        return c64(b + 0.0 + t, b + 0.0 + t); /* NaN + NaN i */
    }

    /* Scale to avoid overflow. */
    let mut scale = if a.abs() >= THRESH || b.abs() >= THRESH {
        /*
         * Don't scale a or b if this might give (spurious)
         * underflow.  Then the unscaled value is an equivalent
         * infinitesmal (or 0).
         */
        if a.abs() >= TWO_M1020 {
            a *= 0.25;
        }
        if b.abs() >= TWO_M1020 {
            b *= 0.25;
        }
        2.0
    } else {
        1.0
    };

    /* Scale to reduce inaccuracies when both components are denormal. */
    if a.abs() < f64::MIN_POSITIVE && b.abs() < f64::MIN_POSITIVE {
        a *= TWO_54;
        b *= TWO_54;
        scale = TWO_M27;
    }

    /* Algorithm 312, CACM vol 10, Oct 1967. */
    let (rx, ry);
    if a >= 0.0 {
        let t = ((a + a.hypot(b)) * 0.5).sqrt();
        rx = scale * t;
        // (unlike in FreeBSD) if `a == 0`, then `b / (2 t) = t sign(b)` in exact arithmetic, and
        // the latter is correctly rounded (unless `0.5 |b|` is subnormal and inexact), whereas the
        // former can be 1 ulp off
        ry = if a == 0.0 {
            (scale * t).copysign(b)
        } else {
            scale * b / (2.0 * t)
        };
    } else {
        let t = ((-a + a.hypot(b)) * 0.5).sqrt();
        rx = scale * b.abs() / (2.0 * t);
        ry = (scale * t).copysign(b);
    }

    c64(rx, ry)
}

/// `std::pow(z, y)` for complex `z` and real `y`, as in libstdc++
///
/// Unlike in xsf, `z^0` is 1 for all `z`, and the modulus is `|z|^y` instead of `exp(y log |z|)`,
/// which amplifies the relative rounding error of `log |z|` by `|y log |z||`. Only for a rounded
/// `|z|` in `[0.5, 2]`, where [`clog`] computes `log |z|` in double-double precision, or outside
/// the normal range, the modulus is as in xsf.
pub(crate) fn cpow(z: C64, y: f64) -> C64 {
    if y == 0.0 {
        C64::ONE
    } else {
        prepare_cpow(z, None)(y)
    }
}

#[inline]
pub(crate) fn prepare_cpow(z: C64, norm: Option<f64>) -> impl Fn(f64) -> C64 {
    let positive = z.is_real() && z.re > 0.0;
    let radius = if positive {
        Some(z.re)
    } else {
        pow_radius(z, norm.unwrap_or_else(|| z.norm()))
    };
    // Unlike in xsf, count the phase from the negative real axis if that is closer, as the
    // multiples of π are then exact.
    let turned = z.re < 0.0 && z.im.abs() < -z.re;
    let w = if turned { -z } else { z };
    let t = if positive {
        C64::ZERO
    } else if radius.is_some() {
        c64(0.0, w.im.atan2(w.re))
    } else {
        clog(w)
    };
    move |y| {
        if y == 0.0 {
            C64::ONE
        } else if positive {
            c64(z.re.powf(y), 0.0)
        } else {
            let rho = pow_magnitude(radius, y, t.re);
            // std::polar(rho, y * t.imag())
            let (sin, cos) = (y * t.im).sin_cos();
            let value = c64(rho * cos, rho * sin);
            if !turned {
                value
            } else if y == y.round() {
                // (keeps the sign of a zero Im z^y)
                value * cephes_cospi(y)
            } else {
                value * c64(cephes_cospi(y), cephes_sinpi(y) * z.im.signum())
            }
        }
    }
}

fn pow_radius(z: C64, r: f64) -> Option<f64> {
    // `r` is exact on the axes.
    (z.re == 0.0 || z.im == 0.0 || !(0.5..=2.0).contains(&r) && r.is_normal()).then_some(r)
}

fn pow_magnitude(radius: Option<f64>, y: f64, ln_abs: f64) -> f64 {
    if let Some(r) = radius {
        r.powf(y)
    } else {
        (y * ln_abs).exp()
    }
}

/// A finite nonzero complex number to an integral power.
pub(crate) fn cpow_integral(z: C64, n: Dd) -> C64 {
    // Rotate to the nearest axis. Integer powers of i carry the rotation exactly.
    let vertical = z.im.abs() > z.re.abs();
    let w = if vertical { c64(z.im, -z.re) } else { z };
    let flip = w.re < 0.0;
    let w = if flip { -w } else { w };
    let turns = i32::from(vertical) + 2 * i32::from(flip);
    // The ordinary power introduces only a few ulps of absolute phase error below 16 radians.
    let v = if n.lo == 0.0 && n.hi.abs() * (1.0 / 16.0) * w.im.abs() <= w.re {
        w.powf(n.hi)
    } else {
        let ln_abs = clog(w).re;
        let rho = if n.lo == 0.0 {
            pow_magnitude(pow_radius(w, w.norm()), n.hi, ln_abs)
        } else {
            (n * ln_abs).hi.exp()
        };
        let (mantissa, e) = frexp_f64(w.re);
        let x = Dd::new(2.0 * mantissa);
        let y = Dd::new(w.im).ldexp(1 - e);
        let (sin, cos) = (y.atan2(x) * n).sin_cos();
        c64(rho * cos, rho * sin)
    };
    let power_mod_four = (n.hi % 4.0 + n.lo % 4.0) as i32;
    let quadrant = Quadrant::from_index((turns * power_mod_four) as u64);
    let (re, im) = quadrant.rotate(v.im, v.re);
    c64(re, im)
}

/// Inverse hyperbolic tangent of real `x`
///
/// This replaces `std::atanh(double)` in C++. Unlike `f64::atanh`, which computes
/// `0.5 * log1p(2x / (1 - x))` for all `x`, it is as accurate as glibc's `atanh`.
///
/// Translated from FreeBSD's `lib/msun/src/e_atanh.c`:
///
/// > Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
/// >
/// > Developed at SunSoft, a Sun Microsystems, Inc. business.
/// > Permission to use, copy, modify, and distribute this
/// > software is freely granted, provided that this notice
/// > is preserved.
#[allow(clippy::eq_op)] // `x - x` is NaN for infinite `x`
pub(crate) fn atanh(x: f64) -> f64 {
    /* atanh(x)
     * Method :
     *    1.Reduced x to positive by atanh(-x) = -atanh(x)
     *    2.For x>=0.5
     *                  1              2x                          x
     *      atanh(x) = --- * log(1 + -------) = 0.5 * log1p(2 * --------)
     *                  2             1 - x                      1 - x
     *
     *      For x<0.5
     *      atanh(x) = 0.5*log1p(2x+2x*x/(1-x))
     *
     * Special cases:
     *      atanh(x) is NaN if |x| > 1 with signal;
     *      atanh(NaN) is that NaN with no signal;
     *      atanh(+-1) is +-INF with signal.
     */
    const TWO_M28: f64 = pow2(-28);

    let xa = x.abs();
    if xa > 1.0 || xa.is_nan() {
        /* |x|>1 */
        return (x - x) / (x - x);
    }
    if xa == 1.0 {
        return x / 0.0;
    }
    if xa < TWO_M28 {
        return x; /* x<2**-28 */
    }
    let t = if xa < 0.5 {
        /* x < 0.5 */
        let t = xa + xa;
        0.5 * (t + t * xa / (1.0 - xa)).ln_1p()
    } else {
        0.5 * ((xa + xa) / (1.0 - xa)).ln_1p()
    };
    if x.is_sign_negative() { -t } else { t }
}

/// Arc tangent of complex `z`
///
/// This replaces `std::atan(std::complex<double>)` in C++. Unlike `num_complex::Complex::atan`,
/// which computes the difference of two logarithms, it doesn't lose precision near zero or near the
/// branch points `z = +-i`.
///
/// Translated from FreeBSD's `lib/msun/src/catrig.c`:
///
/// > Copyright (c) 2012 Stephen Montgomery-Smith <stephen@FreeBSD.ORG>
/// > All rights reserved.
/// >
/// > Redistribution and use in source and binary forms, with or without
/// > modification, are permitted provided that the following conditions
/// > are met:
/// > 1. Redistributions of source code must retain the above copyright
/// >    notice, this list of conditions and the following disclaimer.
/// > 2. Redistributions in binary form must reproduce the above copyright
/// >    notice, this list of conditions and the following disclaimer in the
/// >    documentation and/or other materials provided with the distribution.
/// >
/// > THIS SOFTWARE IS PROVIDED BY THE AUTHOR AND CONTRIBUTORS ``AS IS'' AND
/// > ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
/// > IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
/// > ARE DISCLAIMED.  IN NO EVENT SHALL THE AUTHOR OR CONTRIBUTORS BE LIABLE
/// > FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
/// > DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS
/// > OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
/// > HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
/// > LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY
/// > OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF
/// > SUCH DAMAGE.
pub(crate) fn catan(z: C64) -> C64 {
    /*
     * catan(z) = reverse(catanh(reverse(z)))
     * where reverse(x + I*y) = y + I*x = I*conj(z).
     */
    let w = catanh(c64(z.im, z.re));
    c64(w.im, w.re)
}

/*
 * catanh(z) = log((1+z)/(1-z)) / 2
 *           = log1p(4*x / |z-1|^2) / 4
 *             + I * atan2(2*y, (1-x)*(1+x)-y*y) / 2
 *
 * catanh(z) = z + O(z^3)   as z -> 0
 *
 * catanh(z) = 1/z + sign(y)*I*PI/2 + O(1/z^3)   as z -> infinity
 * The above formula works for the real part as well, because
 * Re(catanh(z)) = x/|z|^2 + O(x/z^4)
 *    as z -> infinity, uniformly in x
 */
fn catanh(z: C64) -> C64 {
    const RECIP_EPSILON: f64 = 1.0 / f64::EPSILON;
    const SQRT_3_EPSILON: f64 = 2.580_956_827_951_785e-8; /*  0x1bb67ae8584caa.0p-78 */

    let x = z.re;
    let y = z.im;
    let ax = x.abs();
    let ay = y.abs();

    /* This helps handle many cases. */
    if y == 0.0 && ax <= 1.0 {
        return c64(atanh(x), y);
    }

    /* To ensure the same accuracy as atan(), and to filter out z = 0. */
    if x == 0.0 {
        return c64(x, y.atan());
    }

    if x.is_nan() || y.is_nan() {
        /* catanh(+-Inf + I*NaN) = +-0 + I*NaN */
        if x.is_infinite() {
            return c64(0.0_f64.copysign(x), y + y);
        }
        /* catanh(NaN + I*+-Inf) = sign(NaN)0 + I*+-PI/2 */
        if y.is_infinite() {
            return c64(0.0_f64.copysign(x), FRAC_PI_2.copysign(y));
        }
        /*
         * All other cases involving NaN return NaN + I*NaN.
         * C99 leaves it optional whether to raise invalid if one of
         * the arguments is not NaN, so we opt not to raise it.
         */
        return c64(x + y, x + y);
    }

    if ax > RECIP_EPSILON || ay > RECIP_EPSILON {
        return c64(real_part_reciprocal(x, y), FRAC_PI_2.copysign(y));
    }

    if ax < SQRT_3_EPSILON / 2.0 && ay < SQRT_3_EPSILON / 2.0 {
        /*
         * z = 0 was filtered out above.  All other cases must raise
         * inexact, but this is the only case that needs to do it
         * explicitly.
         */
        return z;
    }

    let rx = if ax == 1.0 && ay < f64::EPSILON {
        (LN_2 - ay.ln()) / 2.0
    } else {
        (4.0 * ax / sum_squares(ax - 1.0, ay)).ln_1p() / 4.0
    };

    let ry = if ax == 1.0 {
        2.0_f64.atan2(-ay) / 2.0
    } else if ay < f64::EPSILON {
        (2.0 * ay).atan2((1.0 - ax) * (1.0 + ax)) / 2.0
    } else {
        (2.0 * ay).atan2((1.0 - ax) * (1.0 + ax) - ay * ay) / 2.0
    };

    c64(rx.copysign(x), ry.copysign(y))
}

/*
 * sum_squares(x,y) = x*x + y*y (or just x*x if y*y would underflow).
 * Assumes x*x and y*y will not overflow.
 * Assumes x and y are finite.
 * Assumes y is non-negative.
 * Assumes fabs(x) >= DBL_EPSILON.
 */
#[inline]
fn sum_squares(x: f64, y: f64) -> f64 {
    const SQRT_MIN: f64 = pow2(-511); /* >= sqrt(DBL_MIN) */

    /* Avoid underflow when y is small. */
    if y < SQRT_MIN {
        return x * x;
    }

    x * x + y * y
}

/*
 * real_part_reciprocal(x, y) = Re(1/(x+I*y)) = x/(x*x + y*y).
 * Assumes x and y are not NaN, and one of x and y is larger than
 * RECIP_EPSILON.  We avoid unwarranted underflow.  It is important to not use
 * the code creal(1/z), because the imaginary part may produce an unwanted
 * underflow.
 */
#[allow(clippy::cast_possible_wrap)]
fn real_part_reciprocal(mut x: f64, mut y: f64) -> f64 {
    const BIAS: i32 = 1023; /* DBL_MAX_EXP - 1 */
    const CUTOFF: i32 = 53 / 2 + 1; /* DBL_MANT_DIG / 2 + 1, just half or 1 guard digit */

    /*
     * This code is inspired by the C99 document n1124.pdf, Section G.5.1,
     * example 2.
     */
    let ix = ((x.to_bits() >> 32) as u32 & 0x7ff0_0000) as i32;
    let iy = ((y.to_bits() >> 32) as u32 & 0x7ff0_0000) as i32;
    if ix - iy >= CUTOFF << 20 || x.is_infinite() {
        1.0 / x /* +-Inf -> +-0 is special */
    } else if iy - ix >= CUTOFF << 20 {
        x / y / y /* should avoid double div, but hard */
    } else if ix <= (BIAS + 1024 / 2 - CUTOFF) << 20 {
        x / (x * x + y * y)
    } else {
        /* 2**(1-ilogb(x)) */
        let scale = f64::from_bits(u64::from((0x7ff0_0000 - ix) as u32) << 32);
        x *= scale;
        y *= scale;
        x / (x * x + y * y) * scale
    }
}

/// glibc's `t = (int) ((DBL_MAX_EXP - 1) * ln(2))`, so that `e^t` doesn't overflow
const EXP_T: f64 = 709.0;

/// `y.sin_cos()`, or `(y, 1)` for subnormal `y`, as in glibc's complex `exp`, `sin`, and `cos`
pub(crate) fn sin_cos_glibc(y: f64) -> (f64, f64) {
    if y.abs() > f64::MIN_POSITIVE {
        y.sin_cos()
    } else {
        (y, 1.0)
    }
}

/// `f e^(x - t) w` for `x > t = EXP_T`, without overflowing prematurely, as in glibc
///
/// `f` is applied first, then `e^(x - t)` as factors of at most `e^t`. For `x > 3 t`, the result
/// saturates to `MAX f e^t w`.
// Keep the scaled exponentials out of the ordinary-argument path.
#[cold]
#[inline(never)]
fn exp_mul_large(x: f64, f: f64, w: C64) -> C64 {
    let x = x - EXP_T;
    let (x, w) = if x > EXP_T {
        (x - EXP_T, w * f * EXP_T.exp())
    } else {
        (x, w * f)
    };
    // overflow if the original x > 3 t
    (if x > EXP_T { f64::MAX } else { x.exp() }) * w
}

/// `(a cosh(x), b sinh(x))` as in glibc's `ccosh`, which doesn't overflow prematurely when only
/// `cosh(x)` and `sinh(x)` overflow
pub(crate) fn mul_cosh_sinh(x: f64, a: f64, b: f64) -> C64 {
    if x.abs() > EXP_T {
        let b = if x.is_sign_negative() { -b } else { b };
        exp_mul_large(x.abs(), EXP_T.exp() / 2.0, c64(a, b))
    } else {
        c64(x.cosh() * a, x.sinh() * b)
    }
}

/// `w e^x` without overflowing prematurely, as in glibc's complex `exp`
pub(crate) fn cmul_exp(w: C64, x: f64) -> C64 {
    if x > EXP_T {
        exp_mul_large(x, EXP_T.exp(), w)
    } else {
        x.exp() * w
    }
}

/// The arithmetic of `T` in C++, i.e. `double` or `std::complex<double>`
pub(crate) trait Num:
    Copy
    + From<f64>
    + Add<Output = Self>
    + Sub<Output = Self>
    + Neg<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Add<f64, Output = Self>
    + Sub<f64, Output = Self>
    + Mul<f64, Output = Self>
    + Div<f64, Output = Self>
{
    /// Whether `T` is `std::complex<double>`
    const COMPLEX: bool;

    /// `std::sqrt(x)`
    fn sqrt(self) -> Self;
    /// `std::sin(x)`
    fn sin(self) -> Self;
    /// `std::cos(x)`
    fn cos(self) -> Self;
    /// `xsf::sinpi(x)`
    fn sinpi(self) -> Self;
    /// `xsf::evalpoly(coeffs, degree, x)`
    fn evalpoly(self, coeffs: &[f64]) -> Self;
    /// `std::abs(x)`
    fn abs(self) -> f64;
    /// `std::real(x)`
    fn real(self) -> f64;
    /// `std::imag(x)`
    fn imag(self) -> f64;
    /// Whether `x` (each part, if complex) is finite
    fn is_finite(self) -> bool;
    /// `std::ldexp(x, e)`, i.e. `x 2^e` (each part, if complex)
    fn ldexp(self, e: i32) -> Self;
    /// `1 - x^2`, without cancellation near `x = +-1`
    fn one_minus_square(self) -> Self;
}

impl Num for f64 {
    const COMPLEX: bool = false;

    #[inline]
    fn sqrt(self) -> Self {
        f64::sqrt(self)
    }
    #[inline]
    fn sin(self) -> Self {
        f64::sin(self)
    }
    #[inline]
    fn cos(self) -> Self {
        f64::cos(self)
    }
    #[inline]
    fn sinpi(self) -> Self {
        cephes_sinpi(self)
    }
    #[inline]
    fn evalpoly(self, coeffs: &[f64]) -> Self {
        polevl(self, coeffs)
    }
    #[inline]
    fn abs(self) -> f64 {
        f64::abs(self)
    }
    #[inline]
    fn real(self) -> f64 {
        self
    }
    #[inline]
    fn imag(self) -> f64 {
        0.0
    }
    #[inline]
    fn is_finite(self) -> bool {
        f64::is_finite(self)
    }
    #[inline]
    fn ldexp(self, e: i32) -> Self {
        ldexp_f64(self, e)
    }
    #[inline]
    fn one_minus_square(self) -> Self {
        // Sterbenz makes 1 - |x| exact for 1/2 <= |x| <= 2
        if (0.5..=2.0).contains(&self.abs()) {
            (1.0 - self) * (1.0 + self)
        } else {
            1.0 - self * self
        }
    }
}

impl Num for C64 {
    const COMPLEX: bool = true;

    #[inline]
    fn sqrt(self) -> Self {
        C64::sqrt(self)
    }
    #[inline]
    fn sin(self) -> Self {
        C64::sin(self)
    }
    #[inline]
    fn cos(self) -> Self {
        C64::cos(self)
    }
    #[inline]
    fn sinpi(self) -> Self {
        C64::sinpi(self)
    }
    #[inline]
    fn evalpoly(self, coeffs: &[f64]) -> Self {
        C64::evalpoly(self, coeffs)
    }
    #[inline]
    fn abs(self) -> f64 {
        self.norm()
    }
    #[inline]
    fn real(self) -> f64 {
        self.re
    }
    #[inline]
    fn imag(self) -> f64 {
        self.im
    }
    #[inline]
    fn is_finite(self) -> bool {
        C64::is_finite(self)
    }
    #[inline]
    fn ldexp(self, e: i32) -> Self {
        c64(ldexp_f64(self.re, e), ldexp_f64(self.im, e))
    }
    #[inline]
    fn one_minus_square(self) -> Self {
        if (0.5..=2.0).contains(&self.re.abs()) && self.im.is_finite() {
            let xy = self.re * self.im;
            // `0 - ...` keeps the `+0` imaginary part of `1 - z*z` for real `z`
            c64(self.re.one_minus_square() + self.im * self.im, 0.0 - (xy + xy))
        } else {
            Self::from(1.0) - self * self
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::utils::pow2;
    use crate::xsf::c64::{C64, c64};
    use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2};
    use num_complex::Complex;

    #[test]
    fn test_csqrt_imaginary() {
        // correctly rounded, unlike in FreeBSD
        let r = super::csqrt(c64(0.0, -1.0));
        assert_eq!(r, c64(FRAC_1_SQRT_2, -FRAC_1_SQRT_2));
    }

    #[test]
    fn test_cpow() {
        let rel = |w: C64, r: f64| (w.norm() / r - 1.0).abs();
        // `|z|^y` on an axis, where `exp(y log |z|)` loses 3 digits
        let w = super::cpow(c64(-3.0, 0.0), 600.0);
        assert!(rel(w, 3.0_f64.powf(600.0)) < 4.0 * f64::EPSILON);
        // `exp(y log |z|)` where `|z|` rounds to 1
        let w = super::cpow(c64(1.0, pow2(-27)), pow2(52));
        assert!(rel(w, 0.125_f64.exp()) < 4.0 * f64::EPSILON);
        // and where `|z|` overflows
        let w = super::cpow(c64(f64::MAX, f64::MAX), -0.5);
        assert!(rel(w, pow2(-512) / 2.0_f64.powf(0.25)) < 1e-12);

        // `z^0`, and both sides of the branch cut
        assert_eq!(super::cpow(C64::NAN_RE, 0.0), C64::ONE);
        assert_eq!(super::cpow(c64(-4.0, 0.0), 0.5).im, 2.0);
        assert_eq!(super::cpow(c64(-4.0, -0.0), 0.5).im, -2.0);
    }

    #[test]
    fn test_atanh() {
        // mpmath
        xsref::assert_cases(
            super::atanh,
            4e-16,
            &[(0.5, 0.549_306_144_334_054_9), (1e-10, 1e-10), (-0.9, -1.472_219_489_583_220_4)],
        );

        assert_eq!(super::atanh(-0.0).to_bits(), (-0.0_f64).to_bits());
        assert_eq!(super::atanh(-1.0), f64::NEG_INFINITY);
        assert!(super::atanh(1.5).is_nan());
    }

    #[test]
    fn test_catan() {
        // mpmath
        let zs = [c64(0.5, 0.5), c64(1e-5, 1.0), c64(2.0, -3.0), c64(1e300, 1.0)];
        let expected = [
            c64(0.553_574_358_897_045_2, 0.402_359_478_108_525_07),
            c64(0.785_400_663_397_448_3, 6.103_036_322_771_337),
            c64(1.409_921_049_596_575_5, -0.229_072_682_968_538_78),
            c64(FRAC_PI_2, 0.0),
        ]
        .map(Complex::from);
        xsref::assert_close(zs.map(|z| Complex::from(super::catan(z))), expected, 4e-16, zs);

        // signed zeros and the branch points
        let r = super::catan(c64(-0.0, 0.0));
        assert_eq!([r.re.to_bits(), r.im.to_bits()], [(-0.0_f64).to_bits(), 0]);
        assert_eq!(super::catan(C64::I), c64(0.0, f64::INFINITY));
        assert_eq!(super::catan(c64(0.0, -1.0)), c64(0.0, f64::NEG_INFINITY));
    }
}
