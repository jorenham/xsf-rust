//! Translated into pure Rust from `xsf/faddeeva.h` (scipy/xsf@0227088).
//!
//! > Copyright (c) 2012 Massachusetts Institute of Technology
//! >
//! > Permission is hereby granted, free of charge, to any person obtaining
//! > a copy of this software and associated documentation files (the
//! > "Software"), to deal in the Software without restriction, including
//! > without limitation the rights to use, copy, modify, merge, publish,
//! > distribute, sublicense, and/or sell copies of the Software, and to
//! > permit persons to whom the Software is furnished to do so, subject to
//! > the following conditions:
//! >
//! > The above copyright notice and this permission notice shall be
//! > included in all copies or substantial portions of the Software.
//! >
//! > THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
//! > EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
//! > MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
//! > NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE
//! > LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
//! > OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION
//! > WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
//!
//! ```text
//!    Available at: http://ab-initio.mit.edu/Faddeeva
//!
//!    Computes various error functions (erf, erfc, erfi, erfcx),
//!    including the Dawson integral, in the complex plane, based
//!    on algorithms for the computation of the Faddeeva function
//!               w(z) = exp(-z^2) * erfc(-i*z).
//!    Given w(z), the error functions are mostly straightforward
//!    to compute, except for certain regions where we have to
//!    switch to Taylor expansions to avoid cancellation errors
//!    [e.g. near the origin for erf(z)].
//!
//!    To compute the Faddeeva function, we use a combination of two
//!    algorithms:
//!
//!    For sufficiently large |z|, we use a continued-fraction expansion
//!    for w(z) similar to those described in:
//!
//!       Walter Gautschi, "Efficient computation of the complex error
//!       function," SIAM J. Numer. Anal. 7(1), pp. 187-198 (1970)
//!
//!       G. P. M. Poppe and C. M. J. Wijers, "More efficient computation
//!       of the complex error function," ACM Trans. Math. Soft. 16(1),
//!       pp. 38-46 (1990).
//!
//!    Unlike those papers, however, we switch to a completely different
//!    algorithm for smaller |z|:
//!
//!       Mofreh R. Zaghloul and Ahmed N. Ali, "Algorithm 916: Computing the
//!       Faddeyeva and Voigt Functions," ACM Trans. Math. Soft. 38(2), 15
//!       (2011).
//!
//!    (I initially used this algorithm for all z, but it turned out to be
//!     significantly slower than the continued-fraction expansion for
//!     larger |z|.  On the other hand, it is competitive for smaller |z|,
//!     and is significantly more accurate than the Poppe & Wijers code
//!     in some regions, e.g. in the vicinity of z=1+1i.)
//!
//!    Note that this is an INDEPENDENT RE-IMPLEMENTATION of these algorithms,
//!    based on the description in the papers ONLY.  In particular, I did
//!    not refer to the authors' Fortran or Matlab implementations, respectively,
//!    (which are under restrictive ACM copyright terms and therefore unusable
//!     in free/open-source software).
//!
//!    Steven G. Johnson, Massachusetts Institute of Technology
//!    http://math.mit.edu/~stevenj
//!    October 2012.
//!
//!     -- Note that Algorithm 916 assumes that the erfc(x) function,
//!        or rather the scaled function erfcx(x) = exp(x*x)*erfc(x),
//!        is supplied for REAL arguments x.   I originally used an
//!        erfcx routine derived from DERFC in SLATEC, but I have
//!        since replaced it with a much faster routine written by
//!        me which uses a combination of continued-fraction expansions
//!        and a lookup table of Chebyshev polynomials.  For speed,
//!        I implemented a similar algorithm for Im[w(x)] of real x,
//!        since this comes up frequently in the other error functions.
//!
//!    A small test program is included the end, which checks
//!    the w(z) etc. results against several known values.  To compile
//!    the test function, compile with -DTEST_FADDEEVA (that is,
//!    #define TEST_FADDEEVA).
//!
//!    REVISION HISTORY:
//!        4 October 2012: Initial public release (SGJ)
//!        5 October 2012: Revised (SGJ) to fix spelling error,
//!                        start summation for large x at round(x/a) (> 1)
//!                        rather than ceil(x/a) as in the original
//!                        paper, which should slightly improve performance
//!                        (and, apparently, slightly improves accuracy)
//!       19 October 2012: Revised (SGJ) to fix bugs for large x, large -y,
//!                        and 15<x<26. Performance improvements. Prototype
//!                        now supplies default value for relerr.
//!       24 October 2012: Switch to continued-fraction expansion for
//!                        sufficiently large z, for performance reasons.
//!                        Also, avoid spurious overflow for |z| > 1e154.
//!                        Set relerr argument to min(relerr,0.1).
//!       27 October 2012: Enhance accuracy in Re[w(z)] taken by itself,
//!                        by switching to Alg. 916 in a region near
//!                        the real-z axis where continued fractions
//!                        have poor relative accuracy in Re[w(z)].  Thanks
//!                        to M. Zaghloul for the tip.
//!       29 October 2012: Replace SLATEC-derived erfcx routine with
//!                        completely rewritten code by me, using a very
//!                        different algorithm which is much faster.
//!       30 October 2012: Implemented special-case code for real z
//!                        (where real part is exp(-x^2) and imag part is
//!                         Dawson integral), using algorithm similar to erfx.
//!                        Export ImFaddeeva_w function to make Dawson's
//!                        integral directly accessible.
//!       3 November 2012: Provide implementations of erf, erfc, erfcx,
//!                        and Dawson functions in Faddeeva:: namespace,
//!                        in addition to Faddeeva::w.  Provide header
//!                        file Faddeeva.hh.
//!
//!
//! ```
//!
//! The Chebyshev polynomials of `erfcx_y100` and `w_im_y100` are stored as coefficient tables
//! (highest degree first) and evaluated with `polevl`, instead of the unrolled `switch` cases in
//! the C++ code, which evaluates them in the same order.
//!
//! The real `Faddeeva::erf` and `Faddeeva::erfc` are not translated, since xsf uses the Cephes
//! `erf` and `erfc` instead, and neither are the `#if !USE_CONTINUED_FRACTION` code paths.

#![allow(non_snake_case)]

use core::f64::consts::{FRAC_2_SQRT_PI, LN_2};

use crate::consts::{DENORM_MIN, FRAC_1_SQRT_PI, SQRT_FRAC_2_PI};
use crate::utils::{mul_exp, pow2};
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::consts::{MAXLOG, MINLOG};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, two_prod};
use crate::xsf::cephes::polevl::polevl;

use crate::xsf::phase;

const SPI2: f64 = 0.886_226_925_452_758; // sqrt(pi)/2

pub(super) const GAUSSIAN_UNDERFLOW: f64 = 750.0;
pub(super) const NEAR_DIAGONAL_MAX_EXP: f64 = 2.0 * MAXLOG;

// Allow for rounding the sum, difference and product in (y - x)(y + x).
const GROWTH_BOUNDARY: f64 = MAXLOG - 2.0 * f64::EPSILON * MAXLOG;

// At 2^10 the first omitted tail term, 15/(8*|z|^6), is below EPSILON/4.
pub(super) const MIN_NEAR_DIAGONAL_ARG: f64 = pow2(10);

// Above the maximum |2xy| in Johnson's series box, w uses its continued fraction and the phase
// spacing is at least 64 ε radians.
pub(super) const SERIES_MAX_PHASE: f64 = 2.0 * 6.0 * 7.0;

// compute erfcx(z) = exp(z^2) erfz(z)
pub(crate) fn erfcx_c64(z: C64) -> C64 {
    w(c64(-z.im, z.re))
}

/// Real part of -scale*z², with power-of-two scale.
fn gaussian_exponent(x: f64, y: f64, scale: f64) -> Dd {
    ((Dd::new(y) - x) * (Dd::new(y) + x)).mul_pwr2(scale)
}

/// factor * exp(-scale*z²) with both product residuals (DLMF 7.2.3).
fn scaled_gaussian(z: C64, scale: f64, factor: f64) -> C64 {
    let (x, y) = (z.re, z.im);
    let e = gaussian_exponent(x, y, scale);
    let (sin, cos) = (Dd::new(-2.0 * scale * x) * Dd::new(y)).sin_cos();
    // Scaling by 1/√2 can round distinct coordinates together. Check the original exponent before
    // linearizing exp(e.lo), since 1 + e.lo can otherwise be negative.
    let bounded = e.abs() <= NEAR_DIAGONAL_MAX_EXP;
    let lo = if bounded { e.lo } else { 0.0 };
    (c64(cos, sin) * (factor * (1.0 + lo))).mul_exp(e.hi)
}

/// exp(-scale*z²) with mz2 the rounded exponent (DLMF 7.2.3).
fn gaussian(z: C64, scale: f64, mz2: C64) -> C64 {
    // Unlike in xsf, keep both residuals for large finite phases.
    let phase = mz2.im.abs();
    if phase > SERIES_MAX_PHASE && phase.is_finite() && mz2.re.abs() <= NEAR_DIAGONAL_MAX_EXP {
        scaled_gaussian(z, scale, 1.0)
    } else {
        mz2.exp()
    }
}

// compute the error function erf(z)
pub(crate) fn erf_c64(z: C64) -> C64 {
    let (x, y) = (z.re, z.im);

    if x == 0.0 {
        return c64(x, erfi(y)); // preserve the sign of x = 0
    }

    let ax = x.abs();
    // At 2^53 the real tail is smaller than half an ulp below 1.
    if ax >= pow2(53) && x.is_finite() && ax == y.abs() {
        // Unlike in xsf, reduce the exact phase before evaluating the diagonal tail.
        let sine = phase::sin_diagonal_tail_phase(x);
        let im = (0.5 * SQRT_FRAC_2_PI * sine * y.signum()) / ax;
        return c64(x.signum(), im);
    }

    let mRe_z2 = (y - x) * (x + y); // Re(-z^2), being careful of overflow
    if mRe_z2 < -GAUSSIAN_UNDERFLOW {
        // underflow
        return c64(if x >= 0.0 { 1.0 } else { -1.0 }, 0.0);
    }
    // Unlike in xsf, use the exact phase near the diagonal.
    if ax >= MIN_NEAR_DIAGONAL_ARG && mRe_z2 <= NEAR_DIAGONAL_MAX_EXP {
        let tail = erfc_near_diagonal(ax, y);
        return c64(x.signum() * (1.0 - tail.re), -tail.im);
    }

    let mIm_z2 = -2.0 * x * y; // Im(-z^2)
    let rotate = |w: C64| {
        if mRe_z2 < GROWTH_BOUNDARY && mIm_z2.abs() > SERIES_MAX_PHASE {
            return gaussian(z, 1.0, c64(mRe_z2, mIm_z2)) * w;
        }
        /* don't use complex exp function, since that will produce spurious NaN
        values when multiplying w in an overflow situation. */
        let exp = mRe_z2.exp();
        if mRe_z2 >= GROWTH_BOUNDARY {
            // Unlike in xsf, compensate the phase and exponent near overflow.
            if z.is_finite()
                && let Some(scaled) = gaussian_growth(x, y, 1.0, w)
            {
                return scaled;
            }
            let mut a = -2.0 * x;
            let mut hi = mIm_z2;
            let mut doublings = 0;
            if hi.is_infinite() && x.is_finite() && y.is_finite() && mRe_z2 > 3.0 * MAXLOG {
                // Unlike in xsf, reduce an overflowing phase by up to four
                // halvings. Here any resolved nonzero component must overflow.
                a = -x;
                for n in 1..=4 {
                    hi = a * y;
                    doublings = n;
                    if hi.is_finite() {
                        break;
                    }
                    a *= 0.5;
                }
            }
            if hi.is_finite() {
                // Unlike in xsf, split the finite phase into high and low parts when
                // exp(Re(-z^2)) overflows, since rounding can reverse component signs.
                let (hi, lo) = two_prod(a, y);
                let mut phase = C64::cis(hi) * C64::cis(lo);
                for _ in 0..doublings {
                    phase *= phase;
                }
                let rotated = phase * w;
                // Each angle doubling can double the phase error.
                let eps = 16.0 * f64::EPSILON * f64::from(1 << doublings);
                let margin = (eps * w.linf_norm()).max(f64::from_bits(4));
                if rotated.min_component_abs() > margin {
                    return exp * rotated;
                }
            }
        }
        exp * (C64::cis(mIm_z2) * w)
    };

    'taylor_erfi: {
        'taylor: {
            /* Handle positive and negative x via different formulas,
            using the mirror symmetries of w, to avoid overflow/underflow
            problems from multiplying exponentially large and small quantities. */
            if x >= 0.0 {
                if x < 5e-3 {
                    if y.abs() < 5e-3 {
                        break 'taylor;
                    } else if mIm_z2.abs() < 5e-3 {
                        break 'taylor_erfi;
                    }
                }
                return 1.0 - rotate(w(c64(-y, x)));
            }
            // x < 0
            if x > -5e-3 {
                // duplicate from above to avoid fabs(x) call
                if y.abs() < 5e-3 {
                    break 'taylor;
                } else if mIm_z2.abs() < 5e-3 {
                    break 'taylor_erfi;
                }
            } else if x.is_nan() {
                return c64(f64::NAN, if y == 0.0 { 0.0 } else { f64::NAN });
            }
            return rotate(w(c64(y, -x))) - 1.0;
        }
        // taylor:
        // Use Taylor series for small |z|, to avoid cancellation inaccuracy
        //     erf(z) = 2/sqrt(pi) * z * (1 - z^2/3 + z^4/10 - ...)
        let mz2 = c64(mRe_z2, mIm_z2); // -z^2
        return z
            * (FRAC_2_SQRT_PI + mz2 * (0.376_126_389_031_837_54 + mz2 * 0.112_837_916_709_551_26));
    }
    // taylor_erfi:
    /* for small |x| and small |xy|,
       use Taylor series to avoid cancellation inaccuracy:
         erf(x+iy) = erf(iy)
            + 2*exp(y^2)/sqrt(pi) *
              [ x * (1 - x^2 * (1+2y^2)/3 + x^4 * (3+12y^2+4y^4)/30 + ...
                - i * x^2 * y * (1 - x^2 * (3+2y^2)/6 + ...) ]
       where:
          erf(iy) = exp(y^2) * Im[w(y)]
    */
    let (x2, y2) = (x * x, y * y);
    // Here exp(y^2) times any nonzero x overflows.
    if y2 > MAXLOG - MINLOG {
        return c64(f64::INFINITY.copysign(x), f64::INFINITY.copysign(y));
    }
    let re = FRAC_2_SQRT_PI - x2 * (0.376_126_389_031_837_54 + 0.752_252_778_063_675_1 * y2)
        + x2 * x2
            * (0.112_837_916_709_551_26
                + y2 * (0.451_351_666_838_205_05 + 0.150_450_555_612_735_02 * y2));
    let im = w_im(y)
        - x2 * y
            * (FRAC_2_SQRT_PI - x2 * (0.564_189_583_547_756_3 + 0.376_126_389_031_837_54 * y2));
    // Unlike in xsf, apply the Taylor factors before the exponential overflows.
    if y2 > MAXLOG {
        let h = (0.25 * y2).exp();
        // 1 + e ~ exp(e) restores the rounding error e of y^2.
        let correction = 1.0 + y.mul_add(y, -y2);
        let scale = |v, f| v * h * (f * correction) * h * h * h;
        return c64(scale(x, re), scale(im, 1.0));
    }
    let expy2 = y2.exp();
    c64(expy2 * x * re, expy2 * im)
}

#[cold]
pub(super) fn gaussian_growth(x: f64, y: f64, scale: f64, factor: C64) -> Option<C64> {
    let phase_x = -scale * x;
    let (hi, lo) = two_prod(phase_x, y);
    let angle = 2.0 * hi;
    let rotation = if angle.abs() > pow2(53) {
        let (cos, sin) = phase::reduce_product_phase(phase_x, y).cos_sin();
        c64(cos, sin)
    } else {
        C64::cis(angle) * C64::cis(2.0 * lo)
    };
    let rotated = rotation * factor;
    // Allow eight epsilons per product and four subnormal ulps.
    let margin = (16.0 * f64::EPSILON * factor.linf_norm()).max(4.0 * DENORM_MIN);
    let (re, im) = (rotated.re.abs(), rotated.im.abs());
    if !rotated.is_finite() || re.min(im) <= margin {
        return None;
    }
    let (ax, ay) = (x.abs(), y.abs());
    let exponent = scale * (ay - ax) * (ay + ax);
    if exponent > MAXLOG - MINLOG {
        return Some(rotated.mul_exp(exponent));
    }
    let e = gaussian_exponent(ax, ay, scale);
    let lo = e.lo.exp();
    let apply = |w: C64| (w * lo).mul_exp(e.hi);
    let scaled = apply(rotated);
    // Certify the range of each component.
    let bound = |v, s: f64| v + if s.is_infinite() { -margin } else { margin };
    let bounded = apply(c64(bound(re, scaled.re), bound(im, scaled.im)));
    (scaled.re.is_infinite() == bounded.re.is_infinite()
        && scaled.im.is_infinite() == bounded.im.is_infinite())
    .then_some(scaled)
}

#[cold]
pub(super) fn erfc_near_diagonal(x: f64, y: f64) -> C64 {
    let ay = y.abs();
    let diff = ay - x;
    let (phase, scale, divisor) = if diff == 0.0 && x >= phase::MIN_ERF_DIAGONAL_TAIL_ARG {
        (phase::diagonal_tail_phase(x), 0.5 * SQRT_FRAC_2_PI, x)
    } else {
        let sum = x + ay;
        let skew = diff / sum;
        let direction = c64(1.0, skew) / (1.0 + skew * skew);
        let u = direction * direction * c64(0.0, sum.recip().powi(2)); // conj(1/(2*z^2))
        let tail = direction * (1.0 + u * (3.0 * u - 1.0));
        let mut phase = phase::reduce_near_diagonal_phase(x, ay);
        phase.angle += tail.im.atan2(tail.re);
        (phase, SQRT_FRAC_2_PI * tail.norm(), sum)
    };
    let (cos, sin) = phase.cos_sin();
    let tail = c64((scale * cos) / divisor, (-y.signum() * scale * sin) / divisor);
    if diff == 0.0 {
        return tail;
    }
    let exponent = (Dd::new(ay) + x) * diff;
    let tail = tail * (1.0 + exponent.lo);
    c64(mul_exp(tail.re, exponent.hi), mul_exp(tail.im, exponent.hi))
}

// erfi(z) = -i erf(iz)
pub(crate) fn erfi_c64(z: C64) -> C64 {
    let e = erf_c64(c64(-z.im, z.re));
    c64(e.im, -e.re)
}

/// erfc(z √scale) for scale = 1 (erfc) or 1/2 (ndtr).
pub(crate) fn erfc_c64(z: C64, scale: f64) -> C64 {
    // Unlike in xsf, keep the original argument for the Gaussian in ndtr.
    let t = z * scale.sqrt();
    let (x, y) = (t.re, t.im);

    if x == 0.0 {
        return c64(1.0, -erfi(y));
    }
    if y == 0.0 {
        if x * x > GAUSSIAN_UNDERFLOW {
            // underflow
            return c64(if x >= 0.0 { 0.0 } else { 2.0 }, 0.0);
        }
        return c64(
            if x >= 0.0 {
                (-x * x).exp() * erfcx(x)
            } else {
                2. - (-x * x).exp() * erfcx(-x)
            },
            0.0,
        );
    }

    let mRe_z2 = (y - x) * (x + y); // Re(-z^2), being careful of overflow
    if mRe_z2 < -GAUSSIAN_UNDERFLOW {
        // underflow
        return c64(if x >= 0.0 { 0.0 } else { 2.0 }, 0.0);
    }

    // Unlike in xsf, use the exact phase for unscaled near-diagonal arguments.
    if scale == 1.0
        && x.abs() >= MIN_NEAR_DIAGONAL_ARG
        && (mRe_z2 <= NEAR_DIAGONAL_MAX_EXP
            || (mRe_z2.is_nan() && x.is_finite() && x.abs() == y.abs()))
    {
        let tail = erfc_near_diagonal(x.abs(), y);
        return if x < 0.0 {
            c64(2.0 - tail.re, tail.im)
        } else {
            tail
        };
    }
    let g = gaussian(z, scale, c64(mRe_z2, -2.0 * x * y));
    if x >= 0.0 {
        g * w(c64(-y, x))
    } else {
        2.0 - g * w(c64(y, -x))
    }
}

// compute Dawson(z) = sqrt(pi)/2  *  exp(-z^2) * erfi(z)
pub(crate) fn dawson_c64(z: C64) -> C64 {
    let (x, y) = (z.re, z.im);

    // handle axes separately for speed & proper handling of x or y = Inf or NaN
    if y == 0.0 {
        return c64(SPI2 * w_im(x), -y); // preserve sign of 0
    }
    if x == 0.0 {
        let y2 = y * y;
        if y2 < 2.5e-5 {
            // Taylor expansion
            return c64(
                x, // preserve sign of 0
                y * (1. + y2 * (0.666_666_666_666_666_6 + y2 * 0.266_666_666_666_666_66)),
            );
        }
        return c64(
            x, // preserve sign of 0
            SPI2 * if y >= 0.0 {
                y2.exp() - erfcx(y)
            } else {
                erfcx(-y) - y2.exp()
            },
        );
    }

    let mRe_z2 = (y - x) * (x + y); // Re(-z^2), being careful of overflow
    let mIm_z2 = -2.0 * x * y; // Im(-z^2)
    let mz2 = c64(mRe_z2, mIm_z2); // -z^2

    // Unlike in xsf, apply √π/2 before the Gaussian can overflow (DLMF 7.2.5).
    if (GROWTH_BOUNDARY..=NEAR_DIAGONAL_MAX_EXP).contains(&mRe_z2) {
        let s = y.signum();
        let res = scaled_gaussian(z, 1.0, SPI2) - SPI2 * w(s * z);
        return s * c64(-res.im, res.re);
    }

    'taylor_realaxis: {
        'taylor: {
            /* Handle positive and negative x via different formulas,
            using the mirror symmetries of w, to avoid overflow/underflow
            problems from multiplying exponentially large and small quantities. */
            if y >= 0.0 {
                if y < 5e-3 {
                    if x.abs() < 5e-3 {
                        break 'taylor;
                    } else if mIm_z2.abs() < 5e-3 {
                        break 'taylor_realaxis;
                    }
                }
                let res = gaussian(z, 1.0, mz2) - w(z);
                return SPI2 * c64(-res.im, res.re);
            }
            // y < 0
            if y > -5e-3 {
                // duplicate from above to avoid fabs(x) call
                if x.abs() < 5e-3 {
                    break 'taylor;
                } else if mIm_z2.abs() < 5e-3 {
                    break 'taylor_realaxis;
                }
            } else if y.is_nan() {
                return c64(if x == 0.0 { 0.0 } else { f64::NAN }, f64::NAN);
            }
            let res = w(-z) - gaussian(z, 1.0, mz2);
            return SPI2 * c64(-res.im, res.re);
        }
        // taylor:
        // Use Taylor series for small |z|, to avoid cancellation inaccuracy
        //     dawson(z) = z - 2/3 z^3 + 4/15 z^5 + ...
        return z * (1. + mz2 * (0.666_666_666_666_666_6 + mz2 * 0.266_666_666_666_666_66));
    }
    // taylor_realaxis:
    /* for small |y| and small |xy|,
        use Taylor series to avoid cancellation inaccuracy:
          dawson(x + iy)
           = D + y^2 (D + x - 2Dx^2)
               + y^4 (D/2 + 5x/6 - 2Dx^2 - x^3/3 + 2Dx^4/3)
           + iy [ (1-2Dx) + 2/3 y^2 (1 - 3Dx - x^2 + 2Dx^3)
                 + y^4/15 (4 - 15Dx - 9x^2 + 20Dx^3 + 2x^4 - 4Dx^5) ] + ...
        where D = dawson(x)

        However, for large |x|, 2Dx -> 1 which gives cancellation problems in
        this series (many of the leading terms cancel).  So, for large |x|,
        we need to substitute a continued-fraction expansion for D.

           dawson(x) = 0.5 / (x-0.5/(x-1/(x-1.5/(x-2/(x-2.5/(x...))))))

        The 6 terms shown here seems to be the minimum needed to be
        accurate as soon as the simpler Taylor expansion above starts
        breaking down.  Using this 6-term expansion, factoring out the
        denominator, and simplifying with Maple, we obtain:

         Re dawson(x + iy) * (-15 + 90x^2 - 60x^4 + 8x^6) / x
           = 33 - 28x^2 + 4x^4 + y^2 (18 - 4x^2) + 4 y^4
         Im dawson(x + iy) * (-15 + 90x^2 - 60x^4 + 8x^6) / y
           = -15 + 24x^2 - 4x^4 + 2/3 y^2 (6x^2 - 15) - 4 y^4

        Finally, for |x| > 5e7, we can use a simpler 1-term continued-fraction
        expansion for the real part, and a 2-term expansion for the imaginary
        part.  (This avoids overflow problems for huge |x|.)  This yields:

        Re dawson(x + iy) = [1 + y^2 (1 + y^2/2 - (xy)^2/3)] / (2x)
        Im dawson(x + iy) = y [ -1 - 2/3 y^2 + y^4/15 (2x^2 - 4) ] / (2x^2 - 1)

    */
    let x2 = x * x;
    if x2 > 1600.0 {
        // |x| > 40
        let y2 = y * y;
        if x2 > 25e14 {
            // |x| > 5e7
            let xy2 = (x * y) * (x * y);
            return c64(
                (0.5 + y2 * (0.5 + 0.25 * y2 - 0.166_666_666_666_666_66 * xy2)) / x,
                y * (-1.0
                    + y2 * (-0.666_666_666_666_666_6 + 0.133_333_333_333_333_33 * xy2
                        - 0.266_666_666_666_666_66 * y2))
                    / (2.0 * x2 - 1.0),
            );
        }
        return (1. / (-15.0 + x2 * (90.0 + x2 * (-60.0 + 8.0 * x2))))
            * c64(
                x * (33.0 + x2 * (-28.0 + 4.0 * x2) + y2 * (18.0 - 4.0 * x2 + 4.0 * y2)),
                y * (-15.0 + x2 * (24.0 - 4.0 * x2) + y2 * (4.0 * x2 - 10.0 - 4.0 * y2)),
            );
    }
    let D = SPI2 * w_im(x);
    let (x2, y2) = (x * x, y * y);
    c64(
        D + y2 * (D + x - 2.0 * D * x2)
            + y2 * y2
                * (D * (0.5 - x2 * (2.0 - 0.666_666_666_666_666_6 * x2))
                    + x * (0.833_333_333_333_333_4 - 0.333_333_333_333_333_3 * x2)),
        y * (1.0 - 2.0 * D * x
            + y2 * 0.666_666_666_666_666_6 * (1.0 - x2 - D * x * (3.0 - 2.0 * x2))
            + y2 * y2
                * (0.266_666_666_666_666_66
                    - x2 * (0.6 - 0.133_333_333_333_333_33 * x2)
                    - D * x
                        * (1.0 - x2 * (1.333_333_333_333_333_3 - 0.266_666_666_666_666_66 * x2)))),
    )
}

// return sinc(x) = sin(x)/x, given both x and sin(x)
// [since we only use this in cases where sin(x) has already been computed]
#[inline]
fn sinc(x: f64, sinx: f64) -> f64 {
    if x.abs() < 1e-4 {
        1.0 - 0.166_666_666_666_666_66 * x * x
    } else {
        sinx / x
    }
}

// sinh(x) via Taylor series, accurate to machine precision for |x| < 1e-2
#[inline]
fn sinh_taylor(x: f64) -> f64 {
    x * (1.0 + (x * x) * (0.166_666_666_666_666_66 + 0.008_333_333_333_333_333 * (x * x)))
}

#[inline]
fn sqr(x: f64) -> f64 {
    x * x
}

/////////////////////////////////////////////////////////////////////////

// precomputed table of expa2n2[n-1] = exp(-a2*n*n)
// for double-precision a2 = 0.26865... in Faddeeva::w, below.
const EXPA2N2: [f64; 52] = [
    7.644_052_816_712_216e-1,
    3.414_245_271_665_484e-1,
    8.910_726_469_294_125e-2,
    1.358_872_990_554_600_9e-2,
    1.210_854_552_534_374_7e-3,
    6.304_526_139_334_493e-5,
    1.918_051_565_771_146_7e-6,
    3.409_694_477_148_324e-8,
    3.541_750_890_994_694e-10,
    2.149_650_795_832_607e-12,
    7.623_689_118_337_244e-15,
    1.579_827_971_106_811e-17,
    1.912_941_891_035_826_7e-20,
    1.353_446_567_642_053_5e-23,
    5.595_357_124_285_887e-27,
    1.351_642_579_724_017_7e-30,
    1.907_845_828_435_011_7e-34,
    1.573_519_202_914_429_4e-38,
    7.583_124_323_280_329e-43,
    2.135_362_754_386_970_8e-47,
    3.513_520_637_871_958e-52,
    3.378_008_302_663_969e-57,
    1.897_694_394_683_01e-62,
    6.229_299_260_726_688e-68,
    1.194_811_720_069_387_1e-73,
    1.339_081_811_330_059_6e-79,
    8.769_243_034_832_239e-86,
    3.355_555_761_662_55e-92,
    7.502_641_106_881_73e-99,
    9.801_922_007_454_103e-106,
    7.482_654_128_222_689e-113,
    3.337_701_225_668_094e-120,
    8.699_345_981_598_611e-128,
    1.324_869_514_840_888_5e-135,
    1.178_981_442_013_152_5e-143,
    6.130_391_202_361_8e-152,
    1.862_587_859_508_221e-160,
    3.306_684_082_014_327_6e-169,
    3.430_172_808_879_462_5e-178,
    2.079_153_977_758_082_2e-187,
    7.363_845_453_239_85e-197,
    1.523_947_603_940_857_4e-206,
    1.842_819_350_465_321e-216,
    1.302_095_538_029_929_3e-226,
    5.375_889_035_210_805e-237,
    1.296_895_845_997_631_5e-247,
    1.828_130_780_228_665_7e-258,
    1.505_763_553_486_842_3e-269,
    7.246_923_207_992_942e-281,
    2.037_970_513_147_268e-292,
    3.348_802_159_278_738_2e-304,
    0.0, // underflow (also prevents reads past array end, below)
];
/////////////////////////////////////////////////////////////////////////

// Unlike in xsf, also return the continued-fraction degree for error estimates.
#[inline]
pub(super) fn w_continued_fraction(x: f64, y: f64) -> (C64, f64) {
    let (c0, c1, c2, c3, c4) = (3.9, 11.398, 0.08254, 0.1421, 0.2023); // fit
    let degree = (c0 + c1 / (c2 * x.abs() + c3 * y + c4)).floor();
    let (mut wr, mut wi) = (x, y);
    let mut nu = 0.5 * (degree - 1.0);
    while nu > 0.4 {
        // w <- z - nu/w:
        let denom = nu / (wr * wr + wi * wi);
        wr = x - wr * denom;
        wi = y + wi * denom;
        nu -= 0.5;
    }
    // w(z) = i/sqrt(pi) / w:
    let denom = FRAC_1_SQRT_PI / (wr * wr + wi * wi);
    (c64(denom * wi, denom * wr), degree)
}

// compute w(z) = exp(-z^2) erfc(-iz) [ Faddeeva / scaled complex error func ]
//
// Unlike in xsf, this and the complex wrappers above have no `relerr` argument: xsf defaults it
// to 0 and never passes another value, so the convergence tolerance is always machine epsilon.
pub(crate) fn w(z: C64) -> C64 {
    if z.re == 0.0 {
        return c64(erfcx(z.im), z.re); // give correct sign of 0 in imag(w)
    } else if z.is_real() {
        return c64((-sqr(z.re)).exp(), w_im(z.re));
    }

    let relerr = f64::EPSILON;
    let a = 0.518_321_480_430_086; // pi / sqrt(-log(eps*0.5))
    let c = 0.329_973_702_884_629_07; // (2/pi) * a;
    let a2 = 0.268_657_157_075_235_96; // a^2
    let x = z.re.abs();
    let (y, ya) = (z.im, z.im.abs());

    let ret; // return value

    let (mut sum1, mut sum2, mut sum3, mut sum4, mut sum5) = (0.0, 0.0, 0.0, 0.0, 0.0);

    // USE_CONTINUED_FRACTION: 1 to use continued fraction for large |z|
    if ya > 7.0
        || (x > 6.0 // continued fraction is faster
            /* As pointed out by M. Zaghloul, the continued
            fraction seems to give a large relative error in
            Re w(z) for |x| ~ 6 and small |y|, so use
            algorithm 816 in this region: */
            && (ya > 0.1 || (x > 8.0 && ya > 1e-10) || x > 28.0))
    {
        /* Poppe & Wijers suggest using a number of terms
            nu = 3 + 1442 / (26*rho + 77)
        where rho = sqrt((x/x0)^2 + (y/y0)^2) where x0=6.3, y0=4.4.
        (They only use this expansion for rho >= 1, but rho a little less
         than 1 seems okay too.)
        Instead, I did my own fit to a slightly different function
        that avoids the hypotenuse calculation, using NLopt to minimize
        the sum of the squares of the errors in nu with the constraint
        that the estimated nu be >= minimum nu to attain machine precision.
        I also separate the regions where nu == 2 and nu == 1. */
        let xs = if y < 0.0 { -z.re } else { z.re }; // compute for -z if y < 0
        if x + ya > 4000.0 {
            // nu <= 2
            if x + ya > 1e7 {
                // nu == 1, w(z) = i/sqrt(pi) / z
                // scale to avoid overflow
                if x > ya {
                    let yax = ya / xs;
                    let sum = xs + yax * ya;
                    // rescale if xs * (1 + yax^2) overflows
                    let denom = if sum.is_infinite() {
                        FRAC_1_SQRT_PI / (1.0 + yax * yax) / xs
                    } else {
                        FRAC_1_SQRT_PI / sum
                    };
                    ret = c64(denom * yax, denom);
                } else if ya.is_infinite() {
                    return if x.is_nan() || y < 0.0 {
                        C64::NAN
                    } else {
                        C64::ZERO
                    };
                } else {
                    let xya = xs / ya;
                    let sum = xya * xs + ya;
                    let denom = if sum.is_infinite() {
                        FRAC_1_SQRT_PI / (1.0 + xya * xya) / ya
                    } else {
                        FRAC_1_SQRT_PI / sum
                    };
                    ret = c64(denom, denom * xya);
                }
            } else {
                // nu == 2, w(z) = i/sqrt(pi) * z / (z*z - 0.5)
                let (dr, di) = (xs * xs - ya * ya - 0.5, 2.0 * xs * ya);
                let denom = FRAC_1_SQRT_PI / (dr * dr + di * di);
                ret = c64(denom * (xs * di - ya * dr), denom * (xs * dr + ya * di));
            }
        } else {
            ret = w_continued_fraction(xs, ya).0;
        }
        if y < 0.0 {
            // use w(z) = 2.0*exp(-z*z) - w(-z),
            // but be careful of overflow in exp(-z*z)
            //                                = exp(-(xs*xs-ya*ya) -2*i*xs*ya)
            let exponent = (ya - xs) * (xs + ya);
            let reflected = 2.0 * gaussian(z, 1.0, c64(exponent, 2.0 * xs * y)) - ret;
            // Unlike in xsf, compensate the phase and exponent near overflow.
            return if exponent > MAXLOG - LN_2 && z.is_finite() {
                gaussian_growth(z.re, y, 1.0, c64(2.0, 0.0))
                    .map(|scaled| scaled - ret)
                    .filter(|scaled| !reflected.is_finite() || !scaled.is_finite())
                    .unwrap_or(reflected)
            } else {
                reflected
            };
        }
        return ret;
    }
    /* Note: The test that seems to be suggested in the paper is x <
    sqrt(-log(DBL_MIN)), about 26.6, since otherwise exp(-x^2)
    underflows to zero and sum1,sum2,sum4 are zero.  However, long
    before this occurs, the sum1,sum2,sum4 contributions are
    negligible in double precision; I find that this happens for x >
    about 6, for all y.  On the other hand, I find that the case
    where we compute all of the sums is faster (at least with the
    precomputed expa2n2 table) until about x=10.  Furthermore, if we
    try to compute all of the sums for x > 20, I find that we
    sometimes run into numerical problems because underflow/overflow
    problems start to appear in the various coefficients of the sums,
    below.  Therefore, we use x < 10 here. */
    else if x < 10.0 {
        let (mut prod2ax, mut prodm2ax) = (1.0, 1.0);
        let expx2;

        if y.is_nan() {
            return c64(y, y);
        }

        /* Somewhat ugly copy-and-paste duplication here, but I see significant
        speedups from using the special-case code with the precomputed
        exponential, and the x < 5e-4 special case is needed for accuracy. */

        // use precomputed exp(-a2*(n*n)) table
        if x < 5e-4 {
            // compute sum4 and sum5 together as sum5-sum4
            let x2 = x * x;
            expx2 = 1.0 - x2 * (1.0 - 0.5 * x2); // exp(-x*x) via Taylor
            // compute exp(2*a*x) and exp(-2*a*x) via Taylor, to double precision
            let ax2 = 1.036_642_960_860_172 * x; // 2*a*x
            let exp2ax = 1.0 + ax2 * (1.0 + ax2 * (0.5 + 0.166_666_666_666_666_66 * ax2));
            let expm2ax = 1.0 - ax2 * (1.0 - ax2 * (0.5 - 0.166_666_666_666_666_66 * ax2));
            let mut n: u32 = 1;
            loop {
                let coef = EXPA2N2[n as usize - 1] * expx2 / (a2 * f64::from(n * n) + y * y);
                prod2ax *= exp2ax;
                prodm2ax *= expm2ax;
                sum1 += coef;
                sum2 += coef * prodm2ax;
                sum3 += coef * prod2ax;

                // really = sum5 - sum4
                sum5 += coef * (2.0 * a) * f64::from(n) * sinh_taylor((2.0 * a) * f64::from(n) * x);

                // test convergence via sum3
                if coef * prod2ax < relerr * sum3 {
                    break;
                }
                n += 1;
            }
        } else {
            // x > 5e-4, compute sum4 and sum5 separately
            expx2 = (-x * x).exp();
            let exp2ax = ((2.0 * a) * x).exp();
            let expm2ax = 1.0 / exp2ax;
            let mut n: u32 = 1;
            loop {
                let coef = EXPA2N2[n as usize - 1] * expx2 / (a2 * f64::from(n * n) + y * y);
                prod2ax *= exp2ax;
                prodm2ax *= expm2ax;
                sum1 += coef;
                sum2 += coef * prodm2ax;
                sum4 += (coef * prodm2ax) * (a * f64::from(n));
                sum3 += coef * prod2ax;
                sum5 += (coef * prod2ax) * (a * f64::from(n));
                // test convergence via sum5, since this sum has the slowest decay
                if (coef * prod2ax) * (a * f64::from(n)) < relerr * sum5 {
                    break;
                }
                n += 1;
            }
        }
        let expx2erfcxy = // avoid spurious overflow for large negative y
            if y > -6.0 {
                // for y < -6, erfcx(y) = 2*exp(y*y) to double precision
                expx2 * erfcx(y)
            } else {
                2.0 * (y * y - x * x).exp()
            };
        if y > 5.0 {
            // imaginary terms cancel
            let sinxy = (x * y).sin();
            ret = c64(
                (expx2erfcxy - c * y * sum1) * (2.0 * x * y).cos()
                    + (c * x * expx2) * sinxy * sinc(x * y, sinxy),
                0.0,
            );
        } else {
            let xs = z.re;
            let sinxy = (xs * y).sin();
            let (sin2xy, cos2xy) = ((2.0 * xs * y).sin(), (2.0 * xs * y).cos());
            let coef1 = expx2erfcxy - c * y * sum1;
            let coef2 = c * xs * expx2;
            ret = c64(
                coef1 * cos2xy + coef2 * sinxy * sinc(xs * y, sinxy),
                coef2 * sinc(2.0 * xs * y, sin2xy) - coef1 * sin2xy,
            );
        }
    } else {
        // x large: only sum3 & sum5 contribute (see above note)
        if x.is_nan() {
            return c64(x, x);
        }
        if y.is_nan() {
            return c64(y, y);
        }

        // USE_CONTINUED_FRACTION
        ret = c64((-x * x).exp(), 0.0); // |y| < 1e-10, so we only need exp(-x*x) term

        // (round instead of ceil as in original paper; note that x/a > 1 here)
        let n0 = (x / a + 0.5).floor(); // sum in both directions, starting at n0
        let dx = a * n0 - x;
        sum3 = (-dx * dx).exp() / (a2 * (n0 * n0) + y * y);
        sum5 = a * n0 * sum3;
        let exp1 = (4.0 * a * dx).exp();
        let mut exp1dn = 1.0;
        let mut dn = 1;
        'finish: {
            while n0 - f64::from(dn) > 0.0 {
                // loop over n0-dn and n0+dn terms
                let (np, nm) = (n0 + f64::from(dn), n0 - f64::from(dn));
                let mut tp = (-sqr(a * f64::from(dn) + dx)).exp();
                exp1dn *= exp1;
                let mut tm = tp * exp1dn; // trick to get tm from tp
                tp /= a2 * (np * np) + y * y;
                tm /= a2 * (nm * nm) + y * y;
                sum3 += tp + tm;
                sum5 += a * (np * tp + nm * tm);
                if a * (np * tp + nm * tm) < relerr * sum5 {
                    break 'finish;
                }
                dn += 1;
            }
            loop {
                // loop over n0+dn terms only (since n0-dn <= 0)
                let np = n0 + f64::from(dn);
                dn += 1;
                let tp = (-sqr(a * f64::from(dn) + dx)).exp() / (a2 * (np * np) + y * y);
                sum3 += tp;
                sum5 += a * np * tp;
                if a * np * tp < relerr * sum5 {
                    break 'finish;
                }
            }
        }
    }
    // finish:
    ret + c64((0.5 * c) * y * (sum2 + sum3), (0.5 * c) * (sum5 - sum4).copysign(z.re))
}

/////////////////////////////////////////////////////////////////////////

/* erfcx(x) = exp(x^2) erfc(x) function, for real x, written by
Steven G. Johnson, October 2012.

This function combines a few different ideas.

First, for x > 50, it uses a continued-fraction expansion (same as
for the Faddeeva function, but with algebraic simplifications for z=i*x).

Second, for 0 <= x <= 50, it uses Chebyshev polynomial approximations,
but with two twists:

   a) It maps x to y = 4 / (4+x) in [0,1].  This simple transformation,
      inspired by a similar transformation in the octave-forge/specfun
      erfcx by Soren Hauberg, results in much faster Chebyshev convergence
      than other simple transformations I have examined.

   b) Instead of using a single Chebyshev polynomial for the entire
      [0,1] y interval, we break the interval up into 100 equal
      subintervals, with a switch/lookup table, and use much lower
      degree Chebyshev polynomials in each subinterval. This greatly
      improves performance in my tests.

For x < 0, we use the relationship erfcx(-x) = 2 exp(x^2) - erfcx(x),
with the usual checks for overflow etcetera.

Performance-wise, it seems to be substantially faster than either
the SLATEC DERFC function [or an erfcx function derived therefrom]
or Cody's CALERF function (from netlib.org/specfun), while
retaining near machine precision in accuracy.  */

/* Given y100=100*y, where y = 4/(4+x) for x >= 0, compute erfcx(x).

Uses a look-up table of 100 different Chebyshev polynomials
for y intervals [0,0.01], [0.01,0.02], ...., [0.99,1], generated
with the help of Maple and a little shell script.   This allows
the Chebyshev polynomials to be of significantly lower degree (about 1/4)
compared to fitting the whole [0,1] interval with a single polynomial. */
#[rustfmt::skip]
const ERFCX_Y100: [[f64; 7]; 100] = [
    [1.591_703_855_111_111_2e-15, 3.688_502_236_043_496e-13, 8.171_066_004_730_779e-11, 1.740_314_396_258_793_8e-8, 3.577_907_729_759_774_2e-6, 7.123_409_104_702_63e-4, 7.087_803_245_410_644e-4],
    [1.686_847_357_688_888_9e-15, 3.885_203_751_853_429e-13, 8.549_644_929_604_033e-11, 1.807_184_127_214_92e-8, 3.684_317_543_093_899_4e-6, 7.268_640_236_737_999e-4, 2.147_914_320_828_514_3e-3],
    [1.787_206_146_488_889e-15, 4.093_585_851_777_244e-13, 8.948_471_512_241_509e-11, 1.877_162_702_179_308_7e-8, 3.794_831_995_752_824e-6, 7.418_209_232_355_551e-4, 3.616_525_593_563_017_5e-3],
    [1.893_992_643_555_555_6e-15, 4.314_392_595_907_966_5e-13, 9.368_750_306_317_9e-11, 1.950_416_870_430_047e-8, 3.909_642_572_673_57e-6, 7.572_284_073_479_166e-4, 5.115_498_386_003_198e-3],
    [2.007_635_221_333_333e-15, 4.548_420_740_601_775e-13, 9.811_763_132_170_91e-11, 2.027_123_323_828_838_2e-8, 4.028_951_058_939_944e-6, 7.731_040_605_444_745e-4, 6.645_751_317_267_305e-3],
    [2.128_590_741_333_333_5e-15, 4.796_520_139_061_334e-13, 1.027_887_410_858_731_8e-10, 2.107_469_334_454_465_7e-8, 4.152_970_155_262_265e-6, 7.894_662_961_188_171e-4, 8.208_238_997_024_121e-3],
    [2.257_346_268_444_444_6e-15, 5.059_597_262_369_282e-13, 1.077_153_513_656_547_1e-10, 2.191_653_434_690_716_8e-8, 4.281_924_132_973_699e-6, 8.063_344_010_834_284e-4, 9.803_953_727_535_219e-3],
    [2.394_420_954_666_666_6e-15, 5.338_618_936_581_688e-13, 1.129_129_174_587_924e-10, 2.279_886_142_621_198_7e-8, 4.416_049_531_176_544e-6, 8.237_285_838_319_657e-4, 1.143_392_729_829_030_2e-2],
    [2.540_367_964_444_444_6e-15, 5.634_616_306_755_024e-13, 1.183_978_932_660_269_6e-10, 2.372_390_735_721_417_4e-8, 4.555_595_898_845_751e-6, 8.416_700_246_790_696e-4, 1.309_923_287_881_465_4e-2],
    [2.695_776_456_888_889e-15, 5.948_689_037_032_026e-13, 1.241_877_976_875_229_8e-10, 2.469_404_076_019_731_5e-8, 4.700_826_584_881_687e-6, 8.601_809_294_634_594e-4, 1.480_098_701_558_753_6e-2],
    [2.861_273_735_111_111_2e-15, 6.282_009_758_687_478e-13, 1.303_012_853_423_082_1e-10, 2.571_177_490_088_171e-8, 4.852_019_579_300_175e-6, 8.792_845_864_124_146e-4, 1.654_035_173_939_407e-2],
    [3.037_527_388_444_444_3e-15, 6.635_828_774_535_271e-13, 1.367_582_218_630_461_6e-10, 2.677_977_707_421_807e-8, 5.009_468_408_955_337e-6, 8.990_054_264_789_172e-4, 1.831_853_678_984_239_3e-2],
    [3.225_247_6e-15, 7.011_479_031_104_373e-13, 1.435_797_640_280_904e-10, 2.790_087_860_971_043_3e-8, 5.173_483_091_410_427_6e-6, 9.193_690_873_767_368e-4, 2.013_680_196_421_427_7e-2],
    [3.425_189_232e-15, 7.410_381_364_749_92e-13, 1.507_884_450_032_973e-10, 2.907_808_553_804_937_5e-8, 5.344_391_150_804_117e-6, 9.404_024_815_536_678e-4, 2.199_645_959_828_274_2e-2],
    [3.638_155_356_444_444_5e-15, 7.834_050_047_241_445e-13, 1.584_082_649_729_633_4e-10, 3.031_458_996_104_768_7e-8, 5.522_538_699_804_901_5e-6, 9.621_338_683_590_018e-4, 2.389_887_718_722_632e-2],
    [3.864_997_576_888_889e-15, 8.284_098_592_878_54e-13, 1.664_647_874_552_963e-10, 3.161_378_216_916_483e-8, 5.708_291_592_005_185e-6, 9.845_929_306_782_012e-4, 2.584_548_015_529_851_8e-2],
    [4.106_620_648_888_889e-15, 8.762_245_912_484_253e-13, 1.749_852_415_926_845_7e-10, 3.297_926_355_324_652e-8, 5.902_036_649_379_221_6e-6, 1.007_810_856_325_689_2e-3, 2.783_775_478_347_469_8e-2],
    [4.363_984_405_333_333_5e-15, 9.270_322_736_636_504e-13, 1.839_986_307_293_409e-10, 3.441_486_035_954_272e-8, 6.104_182_969_716_206e-6, 1.031_820_424_505_735e-3, 2.987_725_130_489_930_8e-2],
    [4.638_106_081_777_777_6e-15, 9.810_278_385_988_926e-13, 1.935_358_475_878_117_3e-10, 3.592_463_833_952_192e-8, 6.315_163_319_241_458e-6, 1.056_656_097_671_657_4e-3, 3.196_558_717_859_645e-2],
    [4.930_062_526_222_222e-15, 1.038_418_783_303_728_1e-12, 2.036_297_963_581_788_3e-10, 3.751_291_834_853_352_4e-8, 6.535_435_615_955_393e-6, 1.082_354_119_135_053_2e-3, 3.410_445_055_258_834e-2],
    [5.240_994_910_222_222e-15, 1.099_425_910_664_673_2e-12, 2.143_155_220_213_377_5e-10, 3.918_429_294_991_359e-8, 6.765_484_509_551_836e-6, 1.108_952_616_799_526_9e-3, 3.629_560_392_829_242_5e-2],
    [5.572_109_287_111_111e-15, 1.164_284_101_136_199_3e-12, 2.256_303_472_369_288_3e-10, 4.094_364_408_371_858_4e-8, 7.005_823_064_124_631e-6, 1.136_491_713_417_542e-3, 3.854_088_803_884_051e-2],
    [5.924_680_236_444_444e-15, 1.233_243_117_238_155_7e-12, 2.376_140_171_100_502_3e-10, 4.279_616_186_185_504e-8, 7.256_994_550_234_3e-6, 1.165_013_643_794_567_5e-3, 4.084_222_595_478_596e-2],
    [6.300_053_285_333_334e-15, 1.306_568_440_030_047_7e-12, 2.503_088_521_647_295e-10, 4.474_736_455_396_099e-8, 7.519_574_353_284_92e-6, 1.194_562_879_391_727_1e-3, 4.320_162_743_154_022e-2],
    [6.699_647_740_444_444_6e-15, 1.384_542_137_097_712e-12, 2.637_599_098_397_842_6e-10, 4.680_311_983_095_446e-8, 7.794_172_005_555_192e-6, 1.225_186_260_806_753e-3, 4.562_119_351_381_047e-2],
    [7.124_958_935_111_111e-15, 1.467_463_761_160_988_5e-12, 2.780_151_548_190_574_6e-10, 4.896_966_733_568_202e-8, 8.081_433_349_636_768e-6, 1.256_933_138_643_219_5e-3, 4.810_312_141_329_986_5e-2],
    [7.577_560_782_222_223e-15, 1.555_651_278_281_482_7e-12, 2.931_256_384_967_550_7e-10, 5.125_364_265_255_184e-8, 8.382_042_841_456_88e-6, 1.289_855_523_309_905_5e-3, 5.064_970_967_698_334e-2],
    [8.059_107_964_444_444e-15, 1.649_442_024_082_849_4e-12, 3.091_456_878_663_48e-10, 5.366_210_275_039_68e-8, 8.696_726_001_500_767e-6, 1.324_008_244_325_697_5e-3, 5.326_336_366_438_886_4e-2],
    [8.571_338_168_888_888e-15, 1.749_193_686_224_636_8e-12, 3.261_331_041_050_314e-10, 5.620_255_297_505_669_6e-8, 9.026_252_023_301_638e-6, 1.359_449_119_740_819e-3, 5.594_660_135_350_001e-2],
    [9.116_073_671_111_11e-15, 1.855_285_310_975_186e-12, 3.441_493_711_059_175_6e-10, 5.888_297_567_026_528_5e-8, 9.371_436_548_731_279e-6, 1.396_239_136_322_364_7e-3, 5.870_205_949_615_408_4e-2],
    [9.695_223_84e-15, 1.968_118_331_013_451_7e-12, 3.632_598_741_829_53e-10, 6.171_186_050_734_718e-8, 9.733_144_620_101_681e-6, 1.434_442_641_191_201_4e-3, 6.153_250_014_514_477_5e-2],
    [1.031_078_448e-14, 2.088_117_611_438_512e-12, 3.835_341_291_530_366_5e-10, 6.469_823_660_593_325e-8, 1.011_229_381_957_643_8e-5, 1.474_127_545_638_313_2e-3, 6.444_081_757_665_329e-2],
    [1.096_484_211_555_555_5e-14, 2.215_732_511_054_253_6e-12, 4.050_460_219_481_114e-10, 6.785_170_652_936_334e-8, 1.050_985_760_688_832_9e-5, 1.515_365_541_891_654e-3, 6.743_004_563_313_039e-2],
    [1.165_957_175_111_111_1e-14, 2.351_437_952_227_442e-12, 4.278_740_589_015_338_6e-10, 7.118_248_223_961_351e-8, 1.092_686_886_686_523e-5, 1.558_232_333_649_571e-3, 7.050_336_551_333_886e-2],
    [1.239_723_825_777_777_7e-14, 2.495_735_500_408_857e-12, 4.521_016_277_747_649e-10, 7.470_142_309_742_318e-8, 1.136_442_367_877_820_8e-5, 1.602_807_881_243_882e-3, 7.366_411_403_794_46e-2],
    [1.318_019_646_222_222_2e-14, 2.649_154_440_381_572_5e-12, 4.778_172_695_691_648e-10, 7.842_007_599_378_154e-8, 1.182_368_532_004_130_1e-5, 1.649_176_662_344_788_9e-3, 7.691_579_242_081_956e-2],
    [1.401_088_963_555_555_5e-14, 2.812_252_849_762_69e-12, 5.051_149_610_985_711e-10, 8.235_071_769_897_904e-8, 1.230_588_851_730_989_1e-5, 1.697_427_949_170_950_4e-3, 8.026_207_557_809_462e-2],
    [1.489_185_159_111_111e-14, 2.985_618_662_088_755_5e-12, 5.340_944_082_386_946e-10, 8.650_639_951_503_644e-8, 1.281_234_395_854_076_4e-5, 1.747_656_103_221_265_7e-3, 8.370_682_200_898_036e-2],
    [1.582_569_779_555_555_6e-14, 3.169_870_708_003_396e-12, 5.648_613_497_261_646e-10, 9.090_099_431_642_9e-8, 1.334_444_308_008_949_3e-5, 1.799_960_888_600_196_2e-3, 8.725_408_428_446_171e-2],
    [1.681_513_061_333_333_4e-14, 3.365_659_736_609_91e-12, 5.975_278_712_524_205e-10, 9.554_924_606_254_991e-8, 1.390_366_314_342_612e-5, 1.854_447_805_065_77e-3, 9.090_812_018_217_274e-2],
    [1.786_293_159_111_111e-14, 3.573_669_397_558_913e-12, 6.322_127_295_979_1e-10, 1.004_668_218_633_361_4e-7, 1.449_157_261_654_500_5e-5, 1.911_228_441_988_730_4e-3, 9.467_340_450_807_549e-2],
    [1.897_195_904e-14, 3.794_617_185_082_434e-12, 6.690_416_864_001_935e-10, 1.056_703_666_767_598_4e-7, 1.510_983_687_562_544_5e-5, 1.970_420_854_472_562_2e-3, 9.855_464_164_800_445e-2],
    [2.014_514_307_555_555_6e-14, 4.029_255_327_663_256e-12, 7.081_478_511_009_766e-10, 1.111_775_607_135_350_7e-7, 1.576_022_424_296_218e-5, 2.032_149_962_947_285_7e-3, 1.025_567_788_947_009e-1],
    [2.138_547_936e-14, 4.278_371_618_608_592_5e-12, 7.496_720_325_093_842e-10, 1.170_071_796_202_615_3e-7, 1.644_461_237_762_498_2e-5, 2.096_547_977_614_873e-3, 1.066_850_205_986_509_4e-1],
    [2.269_602_565_333_333_3e-14, 4.542_790_176_310_636e-12, 7.937_630_983_149_963e-10, 1.231_791_575_073_593_8e-7, 1.716_499_503_571_965_6e-5, 2.163_754_849_190_817e-3, 1.109_448_431_938_644_4e-1],
    [2.407_989_006_222_222_2e-14, 4.823_372_120_641_802_5e-12, 8.405_783_418_038_907e-10, 1.297_146_528_824_599_7e-7, 1.792_348_921_750_422_6e-5, 2.233_918_747_454_642e-3, 1.153_420_111_526_880_5e-1],
    [2.554_022_711_111_111e-14, 5.121_016_156_922_585e-12, 8.902_838_548_849_328e-10, 1.366_361_175_433_795_8e-7, 1.872_234_271_895_893_7e-5, 2.307_196_569_191_869e-3, 1.198_825_939_268_409_5e-1],
    [2.708_022_592e-14, 5.436_659_058_313_422e-12, 9.430_549_064_645_925e-10, 1.439_673_684_773_947e-7, 1.956_394_210_571_161e-5, 2.383_754_477_180_957_6e-3, 1.245_729_839_350_981_2e-1],
    [2.870_309_955_555_555_5e-14, 5.771_276_031_135_163e-12, 9.990_763_250_638_903e-10, 1.517_336_628_052_390_6e-7, 2.045_082_112_747_588e-5, 2.463_768_471_950_886e-3, 1.294_199_156_614_243_8e-1],
    [3.041_208_014_222_222e-14, 6.125_880_953_678_788e-12, 1.058_542_884_457_513_3e-9, 1.599_617_757_990_044_2e-7, 2.138_566_959_136_291_6e-5, 2.547_424_998_108_082_3e-3, 1.344_304_859_308_869_7e-1],
    [3.221_039_450_666_667e-14, 6.501_526_475_309_089e-12, 1.121_659_691_044_499_7e-9, 1.686_800_819_929_682_3e-7, 2.237_134_271_257_256_8e-5, 2.634_921_587_105_176_2e-3, 1.396_121_754_343_456_2e-1],
    [3.410_126_622_222_222_5e-14, 6.899_303_966_505_428_4e-12, 1.188_642_571_433_095_8e-9, 1.779_186_393_952_637_8e-7, 2.341_087_096_105_095e-5, 2.726_467_538_398_244e-3, 1.449_728_715_767_38e-1],
    [3.608_788_904_888_888_7e-14, 7.320_343_304_922_983e-12, 1.259_718_458_758_337e-9, 1.877_092_767_962_613_7e-7, 2.450_747_042_271_339_8e-5, 2.822_284_641_013_623_7e-3, 1.505_208_927_277_461_9e-1],
    [3.817_342_003_555_556e-14, 7.765_812_489_104_676e-12, 1.335_125_775_981_555_7e-9, 1.980_856_841_565_446_2e-7, 2.566_455_369_376_845e-5, 2.922_607_937_619_662_7e-3, 1.562_650_139_577_461e-1],
    [4.036_095_745_777_778e-14, 8.236_917_066_597_432e-12, 1.415_114_814_424_073e-9, 2.090_835_060_434_638_3e-7, 2.688_574_132_653_456_3e-5, 3.027_686_533_272_647_7e-3, 1.622_144_943_462_073_8e-1],
    [4.265_352_897_777_778e-14, 8.734_899_366_193_081e-12, 1.499_948_105_599_609e-9, 2.207_404_380_704_578_2e-7, 2.817_487_384_491_117_3e-5, 3.137_784_451_079_308_3e-3, 1.683_791_059_541_213e-1],
    [4.505_407_310_222_222_4e-14, 9.261_037_523_542_736e-12, 1.589_900_784_358_244_5e-9, 2.330_963_262_776_707_4e-7, 2.953_602_434_734_436_5e-5, 3.253_181_537_090_306_6e-3, 1.747_691_645_565_937e-1],
    [4.756_541_809_777_778e-14, 9.816_644_294_285_49e-12, 1.685_260_941_226_775_1e-9, 2.461_932_693_759_229e-7, 3.097_351_171_470_95e-5, 3.374_174_416_809_7e-3, 1.813_955_622_364_370_2e-1],
    [5.019_026_583_111_111e-14, 1.040_306_563_834_387_8e-11, 1.786_329_961_738_837_7e-9, 2.600_757_237_588_632e-7, 3.249_191_444_001_427e-5, 3.501_077_505_774_031_6e-3, 1.882_698_019_444_366_5e-1],
    [5.293_117_173_333_333e-14, 1.102_167_907_532_359_9e-11, 1.893_422_850_479_003_3e-9, 2.747_906_111_701_763_6e-7, 3.409_608_509_620_090_6e-5, 3.634_224_076_721_132_6e-3, 1.954_040_341_369_396_9e-1],
    [5.579_052_309_333_333_5e-14, 1.167_389_179_957_838_1e-11, 2.006_868_537_484_9e-9, 2.903_874_288_941_617_4e-7, 3.579_116_545_759_241e-5, 3.773_967_385_932_36e-3, 2.028_110_956_065_188_6e-1],
    [5.877_052_016e-14, 1.236_113_855_106_289_9e-11, 2.127_010_164_576_367_6e-9, 3.069_183_623_188_687_7e-7, 3.758_260_228_968_010_5e-5, 3.920_681_861_392_565e-3, 2.105_045_506_266_933_5e-1],
    [6.187_315_326_222_222e-14, 1.308_487_923_529_085_9e-11, 2.254_205_349_151_868e-9, 3.244_383_997_013_992e-7, 3.947_616_382_098_671e-5, 4.074_764_355_468_959e-3, 2.184_987_345_370_333_3e-1],
    [6.510_018_375_111_112e-14, 1.384_659_629_281_851_4e-11, 2.388_826_422_926_406_7e-9, 3.430_054_489_450_281e-7, 4.147_795_690_965_689_6e-5, 4.236_635_464_862_852e-3, 2.268_087_999_004_323e-1],
    [6.845_312_263_111_111e-14, 1.464_779_181_283_790_2e-11, 2.531_260_643_085_32e-9, 3.626_804_561_776_041_5e-7, 4.359_444_491_622_47e-5, 4.406_740_920_636_517e-3, 2.354_507_653_698_870_4e-1],
    [7.193_320_636_444_444e-14, 1.548_998_439_088_475_8e-11, 2.681_910_373_305_560_2e-9, 3.835_275_259_003_303e-7, 4.583_246_629_268_308_6e-5, 4.585_553_051_160_578e-3, 2.444_415_674_077_743_4e-1],
    [7.554_137_982_222_222e-14, 1.637_470_573_645_832e-11, 2.841_193_232_087_116_4e-9, 4.056_140_424_556_473_3e-7, 4.819_925_389_653_418_5e-5, 4.773_572_320_865_003e-3, 2.537_991_150_063_426_7e-1],
    [7.927_827_336_888_888e-14, 1.730_349_702_534_734e-11, 3.009_542_205_890_048e-9, 4.290_107_925_426_818_5e-7, 5.070_245_503_693_037e-5, 4.971_328_947_708_378_5e-3, 2.635_423_475_639_361_3e-1],
    [8.314_418_236_444_444e-14, 1.827_790_501_024_511e-11, 3.187_405_724_581_438e-9, 4.537_920_884_886_502e-7, 5.335_015_225_832_66e-5, 5.179_384_602_305_264e-3, 2.736_912_960_773_234_5e-1],
    [8.713_904_913_777_777e-14, 1.929_947_788_808_346_8e-11, 3.375_247_696_757_079_8e-9, 4.800_358_919_649_474e-7, 5.615_088_486_525_581e-5, 5.398_334_191_669_514e-3, 2.842_671_478_164_031_7e-1],
    [9.126_244_261_333_333e-14, 2.036_976_093_701_707e-11, 3.573_547_502_585_171_4e-9, 5.078_239_378_174_484e-7, 5.911_367_118_991_331e-5, 5.628_807_730_542_079_5e-3, 2.952_923_146_534_852e-1],
    [9.551_353_918_222_223e-14, 2.149_029_193_044_454e-11, 3.782_799_941_896_024e-9, 5.372_418_576_620_094e-7, 6.224_803_160_219_768e-5, 5.871_472_303_274_54e-3, 3.067_905_052_252_884e-1],
    [9.989_110_976e-14, 2.266_259_634_123_929_5e-11, 4.003_515_135_339_238e-9, 5.683_793_028_783_774e-7, 6.556_401_225_970_764e-5, 6.127_034_119_233_91e-3, 3.187_868_011_117_332e-1],
    [1.043_934_981_155_555_5e-13, 2.388_818_234_707_369_7e-11, 4.236_218_376_588_347e-9, 6.013_300_666_188_594e-7, 6.907_220_959_294_24e-5, 6.396_240_664_679_808e-3, 3.313_077_372_215_262_3e-1],
    [1.090_186_138_311_111_1e-13, 2.516_853_565_128_547_6e-11, 4.481_449_933_651_445e-9, 6.361_922_044_322_88e-7, 7.278_379_551_860_356e-5, 6.679_882_954_041_4e-3, 3.443_813_865_804_133_4e-1],
    [1.137_639_093_333_333_2e-13, 2.650_511_414_114_305e-11, 4.739_764_797_584_523e-9, 6.730_681_530_891_739e-7, 7.671_054_337_145_482e-5, 6.978_797_883_488_269e-3, 3.580_374_497_238_017_5e-1],
    [1.186_263_761_422_222_2e-13, 2.789_934_239_410_007_3e-11, 5.011_732_376_974_588_4e-9, 7.120_648_471_806_269e-7, 8.086_485_454_267_072e-5, 7.293_870_689_646_138e-3, 3.723_073_489_011_972_7e-1],
    [1.236_025_337_066_666_6e-13, 2.935_260_605_416_409e-11, 5.297_936_136_838_812e-9, 7.532_938_330_517_133e-7, 8.525_978_581_000_461e-5, 7.626_037_516_254_98e-3, 3.872_243_273_055_545e-1],
    [1.286_884_194_666_666_8e-13, 3.086_624_610_146_486_6e-11, 5.598_973_180_736_040_5e-9, 7.968_713_796_195_619e-7, 8.990_907_734_243_825e-5, 7.976_288_091_502_973e-3, 4.028_235_535_461_694e-1],
    [1.338_795_794_311_111e-13, 3.244_155_303_434_747e-11, 5.915_453_775_108_349e-9, 8.429_185_856_178_314e-7, 9.482_718_135_925_016e-5, 8.345_668_518_695_046e-3, 4.191_422_315_891_379e-1],
    [1.391_710_717_688_888_8e-13, 3.407_976_098_345_888e-11, 6.248_000_815_078_86e-9, 8.915_614_828_021_988e-7, 1.000_292_914_206_68e-4, 8.735_284_182_828_95e-3, 4.362_197_163_946_378_6e-1],
    [1.445_574_587_2e-13, 3.578_204_179_547_656_4e-11, 6.597_249_231_221_996e-9, 9.429_311_346_463_863e-7, 1.055_313_723_244_616_7e-4, 9.146_302_775_554_824e-3, 4.540_976_354_853_433e-1],
    [1.500_328_071_288_889e-13, 3.754_949_908_816_134_6e-11, 6.963_845_336_995_697e-9, 9.971_637_300_550_903e-7, 1.113_501_905_800_006_7e-4, 9.579_957_440_886_046e-3, 4.728_200_166_851_233e-1],
    [1.555_906_911_822_222_3e-13, 3.938_316_232_643_575e-11, 7.348_446_116_824_222e-9, 1.054_400_671_618_896_7e-6, 1.175_033_454_284_523_5e-4, 1.003_755_004_390_949_7e-2, 4.924_334_222_717_984e-1],
    [1.612_241_968e-13, 4.128_398_093_187_262_5e-11, 7.751_718_455_056_87e-9, 1.114_788_657_937_126_5e-6, 1.240_093_003_749_499_7e-4, 1.052_045_456_461_242_7e-2, 5.129_870_897_920_926e-1],
    [1.669_259_264e-13, 4.325_281_844_951_708_4e-11, 8.174_338_306_304_482e-9, 1.178_479_759_537_451_5e-6, 1.308_874_151_957_227e-4, 1.103_012_061_880_072_7e-2, 5.345_330_797_910_137e-1],
    [1.726_880_108_444_444_3e-13, 4.529_044_681_153_965e-11, 8.616_989_807_896_932e-9, 1.245_631_487_926_090_5e-6, 1.381_579_783_803_665_2e-4, 1.156_807_710_792_973_6e-2, 5.571_264_307_116_93e-1],
    [1.785_021_160_888_889e-13, 4.739_754_071_312_462e-11, 9.080_364_335_510_602e-9, 1.316_406_857_309_571e-6, 1.458_422_399_666_584e-4, 1.213_593_599_950_387_8e-2, 5.808_253_212_251_933e-1],
    [1.843_594_556_444_444_4e-13, 4.957_467_212_766_904e-11, 9.565_159_503_230_623e-9, 1.390_974_438_538_281_7e-6, 1.539_624_447_225_886_4e-4, 1.273_539_623_952_555e-2, 6.056_912_402_529_337e-1],
    [1.902_508_142_222_222_3e-13, 5.182_230_499_568_071e-11, 1.007_207_810_960_415_2e-8, 1.469_508_404_833_405_5e-6, 1.625_418_656_276_207_6e-4, 1.336_824_779_828_703_2e-2, 6.317_891_649_471_572e-1],
    [1.961_665_514_666_666_7e-13, 5.414_079_010_583_752e-11, 1.060_182_703_153_528e-8, 1.552_188_568_872_318_8e-6, 1.716_048_376_025_970_7e-4, 1.403_637_585_060_199_2e-2, 6.591_877_468_972_532e-1],
    [2.020_966_366_222_222_2e-13, 5.653_036_019_492_569e-11, 1.115_511_606_801_804_3e-8, 1.639_200_410_823_058_4e-6, 1.811_767_914_352_043_3e-4, 1.474_176_509_136_586_8e-2, 6.879_595_068_317_443e-1],
    [2.080_306_533_333_333_4e-13, 5.899_112_528_756_384e-11, 1.173_265_673_611_360_8e-8, 1.730_735_096_935_997_5e-6, 1.912_842_878_455_092_4e-4, 1.548_650_418_711_711_2e-2, 7.181_810_380_872_997e-1],
    [2.139_578_343_111_111_2e-13, 6.152_306_831_216_908e-11, 1.233_516_102_163_022_5e-8, 1.826_989_488_320_334_8e-6, 2.019_550_516_337_791_2e-4, 1.627_279_036_404_478_3e-2, 7.499_332_191_172_625e-1],
    [2.198_670_894_222_222_3e-13, 6.412_604_099_806_635e-11, 1.296_334_008_735_434_2e-8, 1.928_166_139_554_391_2e-6, 2.132_180_058_506_332_8e-4, 1.710_293_413_265_243e-2, 7.833_014_353_128_349e-1],
    [2.257_470_126_222_222e-13, 6.679_976_008_397_248e-11, 1.361_790_294_183_995e-8, 2.034_473_286_801_817_5e-6, 2.251_033_059_275_313e-4, 1.797_936_414_904_422_3e-2, 8.183_758_104_102_381e-1],
    [2.315_859_368_888_888_7e-13, 6.954_380_386_469_418e-11, 1.429_955_507_187_052_3e-8, 2.146_124_825_130_639e-6, 2.376_423_737_037_125_5e-4, 1.890_463_221_254_756e-2, 8.552_514_477_568_512e-1],
    [2.373_719_473_777_777_7e-13, 7.235_760_907_504_394e-11, 1.500_899_704_211_653e-8, 2.263_340_274_758_523_3e-6, 2.508_679_312_839_599_4e-4, 1.988_141_839_912_72e-2, 8.940_286_817_084_994e-1],
    [2.430_929_127_111_111_4e-13, 7.524_046_814_172_015e-11, 1.574_692_306_547_218_3e-8, 2.386_344_735_975_492_4e-6, 2.648_140_346_599_848e-4, 2.091_253_632_978_037e-2, 9.348_133_394_287_079e-1],
    [2.487_365_235_555_555_7e-13, 7.819_152_682_936_823e-11, 1.651_401_954_782_282e-8, 2.515_368_832_524_531_6e-6, 2.795_161_070_268_238e-4, 2.200_093_857_283_048e-2, 9.777_170_133_588_503e-1],
];

fn erfcx_y100(y100: f64) -> f64 {
    let k = y100 as i32; // switch ((int)y100)
    if let Some(coef) = ERFCX_Y100.get(k as usize) {
        let t = 2.0 * y100 - f64::from(2 * k + 1);
        return polevl(t, coef);
    }
    // we only get here if y = 1, i.e. |x| < 4*eps, in which case
    // erfcx is within 1e-15 of 1..
    1.0
}

#[inline]
pub(crate) fn erfcx_nonneg(x: f64) -> f64 {
    if x > 50.0 {
        // continued-fraction expansion is faster
        if x > 5e7 {
            // 1-term expansion, important to avoid overflow
            return FRAC_1_SQRT_PI / x;
        }
        /* 5-term expansion (rely on compiler for CSE), simplified from:
        ispi / (x+0.5/(x+1/(x+1.5/(x+2/x))))  */
        return FRAC_1_SQRT_PI * ((x * x) * (x * x + 4.5) + 2.0)
            / (x * ((x * x) * (x * x + 5.0) + 3.75));
    }
    erfcx_y100(400.0 / (4.0 + x))
}

pub(crate) fn erfcx(x: f64) -> f64 {
    // Unlike in xsf, skip the lookup when 4 + |x| rounds to 4.
    const TINY: f64 = 2.0 * f64::EPSILON;
    if x > TINY {
        return erfcx_nonneg(x);
    }
    if x < -26.7 {
        f64::INFINITY
    } else if x >= -TINY {
        1.0
    } else {
        // Unlike in xsf, restore the rounding error in x² using exp(lo) ≈ 1 + lo.
        let (hi, lo) = two_prod(x, x);
        let scale = 2.0 * hi.exp() * (1.0 + lo);
        if x < -6.1 {
            scale
        } else {
            scale - erfcx_y100(400.0 / (4.0 - x))
        }
    }
}

/////////////////////////////////////////////////////////////////////////
/* Compute a scaled Dawson integral
         Faddeeva::w_im(x) = 2*Dawson(x)/sqrt(pi)
equivalent to the imaginary part w(x) for real x.

Uses methods similar to the erfcx calculation above: continued fractions
for large |x|, a lookup table of Chebyshev polynomials for smaller |x|,
and finally a Taylor expansion for |x|<0.01.

Steven G. Johnson, October 2012. */

/* Given y100=100*y, where y = 1/(1+x) for x >= 0, compute w_im(x).

Uses a look-up table of 100 different Chebyshev polynomials
for y intervals [0,0.01], [0.01,0.02], ...., [0.99,1], generated
with the help of Maple and a little shell script.   This allows
the Chebyshev polynomials to be of significantly lower degree (about 1/30)
compared to fitting the whole [0,1] interval with a single polynomial. */
#[rustfmt::skip]
const W_IM_Y100: [[f64; 9]; 99] = pad_w_im_coefficients(&[
    &[9.297_412_193_511_111e-14, 8.912_890_766_645_008e-12, 9.247_430_794_327_504e-10, 1.093_972_308_023_158_8e-7, 1.442_747_056_327_673_4e-5, 2.849_478_322_137_84e-3, 2.835_159_332_882_219e-3],
    &[1.091_747_967_84e-13, 1.012_267_886_307_336e-11, 1.019_738_781_602_104e-9, 1.171_670_997_853_132_8e-7, 1.510_678_370_772_558_1e-5, 2.908_531_294_164_134e-3, 8.592_716_124_394_035e-3],
    &[1.289_453_533_511_111e-13, 1.154_746_230_033_349_6e-11, 1.127_867_215_951_841_5e-9, 1.257_480_338_319_921e-7, 1.583_509_676_017_303e-5, 2.970_397_897_026_383_8e-3, 1.447_115_983_118_770_3e-2],
    &[1.532_659_504_266_666_6e-13, 1.323_568_754_360_338_3e-11, 1.251_509_555_250_717e-9, 1.352_542_971_116_311_5e-7, 1.661_760_938_700_373e-5, 3.035_284_301_289_866_4e-3, 2.047_632_042_032_461e-2],
    &[1.834_474_188_213_333_4e-13, 1.524_943_807_299_893_2e-11, 1.393_595_908_380_974_7e-9, 1.458_213_082_448_571e-7, 1.746_026_810_998_621_4e-5, 3.103_418_927_623_494_7e-3, 2.661_446_195_248_900_3e-2],
    &[3.027_347_417_773_785_5e-15, 2.212_673_268_071_111_2e-13, 1.766_386_846_269_91e-11, 1.557_763_823_048_089_5e-9, 1.576_106_370_208_945_8e-7, 1.836_990_758_230_867_4e-5, 3.175_055_706_797_507e-3, 3.289_233_024_809_358_5e-2],
    &[3.856_212_383_772_571e-15, 2.691_740_194_915_555_6e-13, 2.059_368_730_492_196e-11, 1.748_573_395_932_710_7e-9, 1.708_164_697_132_129e-7, 1.935_442_604_651_34e-5, 3.250_477_970_193_753_8e-3, 3.931_720_768_113_433_6e-2],
    &[4.975_657_428_443_942_4e-15, 3.305_998_279_146_667e-13, 2.417_500_653_678_122e-11, 1.971_803_836_358_659e-9, 1.856_741_247_037_646_8e-7, 2.042_300_539_803_904e-5, 3.330_003_127_311_097_6e-3, 4.589_697_651_136_774e-2],
    &[6.515_161_451_523_836e-15, 4.104_550_211_911_111e-13, 2.859_751_630_195_016_3e-11, 2.234_869_694_819_710_3e-9, 2.024_713_650_156_890_5e-7, 2.158_639_024_060_333_7e-5, 3.413_988_335_884_672_3e-3, 5.264_019_252_484_896_5e-2],
    &[8.677_507_685_390_8e-15, 5.159_318_987_911_111e-13, 3.412_239_089_069_74e-11, 2.547_417_159_089_381_3e-9, 2.215_637_214_652_519e-7, 2.285_724_615_099_856_2e-5, 3.502_837_438_664_891_3e-3, 5.955_617_122_865_677e-2],
    &[1.179_188_574_545_062_3e-14, 6.578_645_071_644_445e-13, 4.111_701_352_796_778e-11, 2.922_199_040_651_841e-9, 2.433_956_152_178_504e-7, 2.425_062_616_431_867e-5, 3.597_009_538_127_128_8e-3, 6.665_508_948_510_822e-2],
    &[1.641_707_992_770_69e-14, 8.531_385_749_688_889e-13, 5.011_154_998_137_698e-11, 3.376_395_886_120_672_8e-9, 2.685_301_200_236_675e-7, 2.578_458_813_731_286_8e-5, 3.697_029_721_656_934e-3, 7.394_810_634_551_917e-2],
    &[2.355_853_221_370_388_5e-14, 1.129_230_321_351_111e-12, 6.189_547_113_203_815e-11, 3.933_681_628_745_765_5e-9, 2.976_920_073_183_233_3e-7, 2.748_102_757_223_185e-5, 3.803_502_660_649_270_4e-3, 8.144_750_806_500_296e-2],
    &[3.518_310_341_591_602_4e-14, 1.533_515_325_884_444_5e-12, 7.769_263_137_816_982e-11, 4.627_600_628_164_733e-9, 3.318_320_439_035_072_5e-7, 2.936_682_726_042_231e-5, 3.917_130_132_243_894e-3, 8.916_688_402_758_272e-2],
    &[5.572_865_143_187_269e-14, 2.155_264_575_822_222e-12, 9.950_917_528_399_033e-11, 5.507_437_317_861_381e-9, 3.722_271_422_712_513_4e-7, 3.147_549_039_595_077_5e-5, 4.038_734_035_320_791e-3, 9.712_134_288_803_233e-2],
    &[9.727_197_418_447_656e-14, 3.189_618_740_977_778e-12, 1.309_410_358_193_180_3e-10, 6.649_457_969_762_243e-9, 4.206_459_619_369_263e-7, 3.384_954_977_488_946e-5, 4.169_287_361_406_538e-3, 1.053_277_821_860_331_1e-1],
    &[7.969_781_317_351_986e-15, 1.885_048_731_819_063_8e-13, 5.095_666_616_618_629_5e-12, 1.793_413_323_954_964_7e-10, 8.181_903_423_846_37e-9, 4.796_504_402_858_186e-7, 3.654_432_434_156_593e-5, 4.309_957_228_787_182_5e-3, 1.138_052_310_742_710_8e-1],
    &[1.020_550_661_570_984_3e-14, 3.442_709_243_023_006_5e-13, 8.774_383_774_910_802e-12, 2.603_383_017_047_036_7e-10, 1.034_361_942_884_852e-8, 5.532_155_376_987_338e-7, 3.963_430_472_129_244e-5, 4.462_167_571_002_699e-3, 1.225_752_970_344_746_7e-1],
    &[4.219_345_730_883_003e-13, 1.443_114_241_184e-11, 3.983_980_085_395_431_6e-10, 1.358_008_279_470_464_3e-8, 6.479_916_402_001_691e-7, 4.322_502_638_049_64e-5, 4.627_697_048_178_3e-3, 1.316_627_695_565_67e-1],
    &[-4.616_068_027_930_482_4e-14, 4.103_384_593_890_105e-14, 1.853_397_839_730_527_7e-11, 6.014_662_325_788_757e-10, 1.853_685_157_079_429_2e-8, 7.750_986_646_872_436e-7, 4.747_450_475_335_215e-5, 4.808_842_441_854_534_5e-3, 1.410_964_786_980_335_7e-1],
    &[-8.615_718_139_503_965e-14, -1.053_177_411_733_227_3e-12, 1.228_252_475_053_435_3e-11, 8.018_319_671_688_86e-10, 2.561_426_133_114_472e-8, 9.503_466_472_204_035e-7, 5.262_248_283_219_223e-5, 5.008_686_467_200_468_5e-3, 1.509_105_794_054_893_5e-1],
    &[-7.515_550_686_357_293e-14, -2.435_511_225_691_447_8e-12, -1.235_767_401_731_285_4e-11, 8.211_154_714_408_039e-10, 3.397_580_144_323_995e-8, 1.188_551_833_391_538_9e-6, 5.900_553_454_590_833e-5, 5.231_466_158_165_537e-3, 1.611_464_811_601_701e-1],
    &[-3.094_058_786_454_334e-12, -5.264_187_343_328e-11, 4.406_087_291_347_377_7e-10, 4.069_028_391_712_615e-8, 1.489_740_067_142_509e-6, 6.701_322_665_873_809e-5, 5.482_900_296_759_942e-3, 1.718_555_127_968_045e-1],
    &[1.000_478_490_810_684e-13, -2.265_738_970_572_175_5e-12, -9.219_541_468_562_88e-11, -4.400_949_996_569_444_4e-10, 4.109_220_834_438_721e-8, 1.822_756_984_229_082_4e-6, 7.694_878_940_173_519e-5, 5.770_155_937_596_695_5e-3, 1.831_019_455_981_525_7e-1],
    &[1.570_332_563_459_033_5e-13, -1.218_079_420_454_451_5e-13, -1.100_812_946_061_282_5e-10, -1.684_132_857_410_589e-9, 3.065_214_555_513_004_6e-8, 2.118_068_674_636_026e-6, 8.881_288_105_634_201e-5, 6.101_085_314_436_472_5e-3, 1.949_652_719_154_663e-1],
    &[1.414_190_865_426_902_3e-13, 2.360_999_040_017_932e-12, -9.408_260_343_431_502e-11, -2.944_270_597_415_011_4e-9, 7.349_522_444_990_757e-9, 2.278_523_339_255_76e-6, 1.020_959_962_752_231_2e-4, 6.482_578_772_492_207_5e-3, 2.075_400_681_396_657_5e-1],
    &[6.915_773_037_611_851e-14, 4.095_370_018_717_213e-12, -4.739_950_386_105_445_7e-11, -3.817_650_615_236_205_5e-9, -2.692_973_067_936_084e-8, 2.206_057_794_632_363e-6, 1.156_872_333_115_633_5e-4, 6.918_287_815_018_797e-3, 2.209_318_555_484_517e-1],
    &[-1.858_334_133_898_377_6e-14, 4.492_160_895_453_605e-12, 1.451_598_413_949_574_5e-11, -4.020_474_097_549_68e-9, -6.674_291_073_795_71e-8, 1.832_726_731_617_105_4e-6, 1.279_633_387_461_579e-4, 7.406_335_076_200_874e-3, 2.352_482_730_405_781_3e-1],
    &[-8.488_213_602_220_071e-14, 3.619_546_019_777_93e-12, 7.265_645_382_950_218e-11, -3.485_036_475_649_937e-9, -1.048_544_244_776_837_8e-7, 1.142_751_173_954_469_7e-6, 1.370_426_865_041_747_8e-4, 7.937_728_515_160_206e-3, 2.505_862_633_181_274_4e-1],
    &[-1.128_466_613_463_505_1e-13, 1.985_050_133_464_956_4e-12, 1.124_584_626_469_593_7e-10, -2.351_245_631_567_768e-9, -1.344_349_210_764_311e-7, 1.780_042_728_859_690_8e-7, 1.411_235_944_393_888_2e-4, 8.495_993_611_962_587e-3, 2.670_172_490_028_069e-1],
    &[-1.051_416_937_518_173_5e-13, 2.015_515_101_828_269_6e-13, 1.276_031_112_563_747_5e-10, -8.857_431_746_457_711e-10, -1.507_710_004_025_418_7e-7, -9.726_230_236_252_289e-7, 1.388_052_033_114_064_6e-4, 9.058_156_389_265_043e-3, 2.845_729_358_625_365_7e-1],
    &[-7.515_181_712_957_461e-14, -1.259_817_983_400_771e-12, 1.195_783_574_279_125e-10, 6.178_835_054_111_633e-10, -1.520_288_858_490_737_4e-7, -2.193_874_170_279_554_3e-6, 1.293_106_777_672_588_4e-4, 9.596_834_679_059_743e-3, 3.032_342_559_561_738_7e-1],
    &[-3.787_521_167_802_492e-14, -2.165_001_835_179_535_4e-12, 9.484_022_237_772_049e-11, 1.917_071_437_304_751e-9, -1.391_052_904_000_400_8e-7, -3.367_089_031_932_788_3e-6, 1.125_758_942_615_496_2e-4, 1.008_295_772_700_119_9e-2, 3.229_252_118_151_738_6e-1],
    &[-2.493_574_922_765_800_4e-12, 6.153_754_279_985_778e-11, 2.859_949_411_712_246_4e-9, -1.148_859_583_045_042_5e-7, -4.389_345_957_648_334_5e-6, 8.920_944_419_724_873e-5, 1.048_857_543_557_274_5e-2, 3.435_123_355_791_175_3e-1],
    &[1.932_808_769_225_287e-14, -2.360_337_939_740_869_5e-12, 2.708_294_818_827_771_7e-11, 3.389_801_117_858_267_3e-9, -8.329_166_408_728_98e-8, -5.185_586_217_413_067e-6, 6.035_799_374_528_307_5e-5, 1.078_930_420_343_186_1e-2, 3.648_094_664_214_367e-1],
    &[3.233_318_986_128_646e-14, -1.933_420_291_519_044_2e-12, -3.238_347_765_251_461_8e-12, 3.526_835_413_247_457e-9, -4.840_477_279_920_791_4e-8, -5.713_277_453_767_095e-6, 2.752_161_204_184_956e-5, 1.096_611_915_828_880_6e-2, 3.865_867_993_569_494e-1],
    &[3.616_936_697_941_739e-14, -1.375_022_927_035_435_2e-12, -2.647_491_597_429_661_4e-11, 3.340_695_297_486_144_8e-9, -1.383_461_003_385_931_2e-8, -5.960_983_548_424_579e-6, -7.639_637_668_521_328e-6, 1.100_637_801_684_846_6e-2, 4.085_827_558_380_870_6e-1],
    &[3.361_891_593_446_199_7e-14, -8.102_333_773_950_805e-13, -4.171_879_121_627_781_5e-11, 2.923_599_168_963_991_8e-9, 1.763_920_019_409_188_7e-8, -5.942_973_954_779_834e-6, -4.347_752_725_678_722e-5, 1.090_410_654_950_081_7e-2, 4.305_171_491_400_668_3e-1],
    &[2.749_443_874_272_162_4e-14, -3.182_727_571_212_628_6e-13, -4.949_262_159_668_544_5e-11, 2.369_430_617_431_269e-9, 4.418_185_046_747_773e-8, -5.691_986_088_621_473e-6, -7.848_863_991_325_698e-5, 1.065_967_075_638_44e-2, 4.521_042_813_555_960_5e-1],
    &[2.005_547_856_082_993_4e-14, 6.267_458_497_414_105e-14, -5.112_948_159_292_610_7e-11, 1.760_362_483_778_733_7e-9, 6.484_689_815_888_948e-8, -5.251_803_524_745_143e-6, -1.114_026_817_183_047_9e-4, 1.027_900_611_974_597_7e-2, 4.730_649_119_500_522_4e-1],
    &[1.283_105_263_414_352_9e-14, 3.247_725_143_174_857e-13, -4.826_960_584_439_718e-11, 1.160_302_718_432_471e-9, 7.942_134_797_931_945e-8, -4.670_725_256_883_495e-6, -1.412_285_426_729_153_4e-4, 9.772_579_911_477_201e-3, 4.931_363_896_571_986e-1],
    &[6.678_434_187_443_748e-15, 4.791_043_717_224_021e-13, -4.251_675_560_313_044_6e-11, 6.134_311_336_494_992e-10, 8.823_225_290_321_317e-8, -3.996_462_175_252_765e-6, -1.672_653_023_022_864_7e-4, 9.154_242_235_400_923e-3, 5.120_805_743_341_6e-1],
    &[5.461_382_988_844_869e-13, -3.523_949_068_764_444e-11, 1.459_398_915_242_012_2e-10, 9.195_619_058_865_209e-8, -3.272_590_546_778_295_4e-6, -1.890_872_978_385_426e-4, 8.440_088_044_511_68e-3, 5.296_894_545_860_749e-1],
    &[5.489_580_600_849_328e-13, -2.751_292_862_524_444_5e-11, -2.306_135_900_529_753e-10, 9.145_536_799_951_069e-8, -2.536_433_914_054_313e-6, -2.065_123_059_080_821_3e-4, 7.647_415_519_588_029e-3, 5.457_885_745_433_008e-1],
    &[5.091_265_490_975_819e-13, -2.006_846_217_404_444_5e-11, -5.154_806_205_036_662e-10, 8.765_033_507_541_684e-8, -1.818_112_767_044_326_6e-6, -2.195_606_661_333_141e-4, 6.793_832_173_999_72e-3, 5.602_385_191_029_849e-1],
    &[4.446_149_833_668_93e-13, -1.337_266_492_8e-11, -7.151_244_724_275_536e-10, 8.143_029_099_232_233e-8, -1.140_460_556_201_344_4e-6, -2.284_114_522_927_657_5e-4, 5.896_532_101_039_405e-3, 5.729_347_805_745_572e-1],
    &[3.691_446_280_797_246_6e-13, -7.670_097_270_222_222e-12, -8.402_091_676_309_157e-10, 7.359_657_781_541_108e-8, -5.195_206_444_860_885e-7, -2.333_600_154_000_964_6e-4, 4.971_746_953_084_283e-3, 5.838_063_544_840_782e-1],
    &[2.923_738_665_374_353_5e-13, -3.042_194_04e-12, -9.032_916_358_762_701e-10, 6.483_280_324_839_581e-8, 3.461_594_498_779_022e-8, -2.347_796_373_865_832_7e-4, 4.034_359_206_937_973e-3, 5.928_134_023_776_949e-1],
    &[2.205_082_929_618_777e-13, 5.398_274_368e-13, -9.171_911_731_324_346e-10, 5.569_459_426_494_826_6e-8, 5.168_168_102_384_693e-7, -2.330_887_576_570_008_3e-4, 3.097_657_978_827_174_4e-3, 5.999_442_874_311_427e-1],
    &[1.570_545_881_608_055e-13, 3.171_855_035_377_778e-12, -8.939_372_251_441_416e-10, 4.661_266_580_653_193e-8, 9.258_895_992_265_341e-7, -2.287_242_896_962_599_8e-4, 2.173_213_801_234_545_5e-3, 6.052_122_447_181_988e-1],
    &[1.035_543_944_104_904_9e-13, 4.984_318_082_844_444_6e-12, -8.441_708_996_810_122e-10, 3.790_403_710_023_294e-8, 1.263_623_603_153_279_3e-6, -2.221_209_011_153_484_9e-4, 1.270_848_084_887_745_3e-3, 6.086_518_996_979_112e-1],
    &[6.021_669_182_945_93e-14, 6.119_245_274_133_333e-12, -7.768_779_291_422_863e-10, 2.978_747_920_664_659_6e-8, 1.533_940_212_902_618_4e-6, -2.136_957_343_957_987e-4, 3.986_743_605_586_104e-4, 6.103_158_010_349_921e-1],
    &[2.641_996_004_257_836e-14, 6.715_275_965_511_111e-12, -6.993_471_932_004_513e-10, 2.240_042_557_217_571_4e-8, 1.742_174_309_088_344e-6, -2.038_378_378_830_389_5e-4, -4.368_090_450_805_988e-4, 6.102_710_904_787_984e-1],
    &[6.898_788_899_911_111e-12, -6.172_685_058_096_488e-10, 1.581_553_039_861_815e-8, 1.894_490_465_447_831e-6, -1.929_015_025_389_468_3e-4, -1.230_592_139_096_293_7e-3, 6.085_963_948_921_743e-1],
    &[-1.705_920_809_574_151e-14, 6.779_455_029_511_111e-12, -5.349_199_791_931_827e-10, 1.005_579_509_429_817_3e-8, 1.997_426_416_231_324e-6, -1.812_027_139_304_706e-4, -1.979_006_224_139_571e-3, 6.053_789_942_648_607e-1],
    &[-2.931_167_757_315_276_4e-14, 6.448_800_551_644_445e-12, -4.553_607_982_805_722e-10, 5.107_716_507_446_175e-9, 2.057_549_832_433_262e-6, -1.690_179_955_362_751e-4, -2.679_567_677_616_635_4e-3, 6.007_122_945_790_411e-1],
    &[-3.688_707_727_895_044e-14, 5.980_679_035_911_111e-12, -3.806_667_374_011_608e-10, 9.322_746_876_061_417e-10, 2.081_211_691_289_541_5e-6, -1.565_850_129_591_240_5e-4, -3.330_820_819_060_099_2e-3, 5.946_936_152_011_272e-1],
    &[-4.086_415_248_497_981e-14, 5.432_842_246_222_222e-12, -3.121_241_651_952_692_7e-10, -2.526_190_381_122_191_2e-9, 2.074_379_001_840_402e-6, -1.441_044_114_145_012_2e-4, -3.932_185_819_605_922_6e-3, 5.874_222_863_177_538e-1],
    &[-4.216_220_693_916_904e-14, 4.849_043_720_533_333e-12, -2.504_128_943_553_982e-10, -5.333_029_602_387_545e-9, 2.042_530_688_829_436e-6, -1.317_424_596_650_143_7e-4, -4.483_815_700_561_891e-3, 5.789_980_420_003_302e-1],
    &[-4.153_944_330_411_56e-14, 4.261_301_192_888_889e-12, -1.957_606_096_191_982e-10, -7.558_014_029_943_649e-9, 1.990_602_178_099_104e-6, -1.196_341_658_347_756_7e-4, -4.986_464_948_807_487e-3, 5.695_196_879_693_124e-1],
    &[-3.960_372_668_841_916e-14, 3.692_087_029_866_666_4e-12, -1.480_703_867_719_739_5e-10, -9.271_473_119_511_814e-9, 1.922_966_332_298_284e-6, -1.078_866_110_251_191_5e-4, -5.441_371_103_682_688e-3, 5.590_840_193_006_392e-1],
    &[-3.682_974_807_911_048e-14, 3.156_317_558_222_222_4e-12, -1.070_230_340_778_894_4e-10, -1.054_158_025_431_708e-8, 1.843_440_523_506_927e-6, -9.658_231_431_785_522e-5, -5.850_149_793_321_34e-3, 5.477_849_615_292_567e-1],
    &[-3.357_866_042_589_316e-14, 2.663_081_160_711_111e-12, -7.215_709_136_904_133e-11, -1.143_254_734_981_554_1e-8, 1.755_311_636_344_347e-6, -8.578_249_791_711_176e-5, -6.214_703_067_076_079e-3, 5.357_129_083_168_283e-1],
    &[-3.011_769_750_106_511e-14, 2.217_089_494_044_444_5e-12, -4.292_975_368_918_111e-11, -1.200_352_129_659_891e-8, 1.661_372_579_718_127_7e-6, -7.553_016_494_147_334e-5, -6.537_140_436_777_632e-3, 5.229_542_296_204_843e-1],
    &[-2.663_835_536_228_52e-14, 1.819_862_892_266_666_6e-12, -1.876_199_753_691_094e-11, -1.230_800_799_105_652_4e-8, 1.563_965_411_390_671_7e-6, -6.585_293_619_895_363e-5, -6.819_711_760_311_859_5e-3, 5.095_909_257_757_789e-1],
    &[-2.327_245_535_126_632_6e-14, 1.470_675_596_017_777_7e-12, 9.290_435_180_116_895e-13, -1.239_368_147_198_405e-8, 1.465_027_444_914_144_8e-6, -5.676_561_772_896_259e-5, -7.064_750_939_761_439_5e-3, 4.957_004_048_182_317e-1],
    &[-2.010_580_142_470_992_3e-14, 1.167_292_832_444_444_3e-12, 1.670_776_002_873_707_4e-11, -1.230_246_444_759_938_3e-8, 1.366_137_730_911_394e-6, -4.827_248_949_573_003e-5, -7.274_629_332_740_236e-3, 4.813_553_625_093_524e-1],
    &[-1.718_950_331_210_298_3e-14, 9.065_331_464_533_333e-13, 2.910_550_789_260_582_4e-11, -1.207_079_146_331_515_6e-8, 1.268_562_111_889_853_5e-6, -4.036_931_874_427_912_5e-5, -7.451_717_764_952_848_5e-3, 4.666_237_467_551_144e-1],
    &[-1.454_913_433_039_675_4e-14, 6.846_876_830_577_777e-13, 3.861_190_570_416_644e-11, -1.172_998_694_715_820_3e-8, 1.173_295_673_203_504e-6, -3.304_511_038_070_514e-5, -7.598_356_065_003_382e-3, 4.515_687_903_016_827e-1],
    &[-1.219_198_396_756_178e-14, 4.978_249_254_933_334e-13, 4.567_044_678_852_960_4e-11, -1.130_670_756_373_985_2e-8, 1.081_101_883_689_355e-6, -2.628_361_232_133_991e-5, -7.716_829_104_030_955e-3, 4.362_490_976_933_09e-1],
    &[-1.011_269_869_835_619_4e-14, 3.420_054_759_466_666_5e-13, 5.067_720_332_690_472e-11, -1.082_341_208_888_474_2e-8, 9.925_480_668_067_19e-7, -2.006_459_689_722_493_5e-5, -7.809_348_401_505_273e-3, 4.207_187_744_354_848_3e-1],
    &[-8.297_590_184_838_773e-15, 2.134_275_138_133_333_3e-13, 5.398_167_122_196_948e-11, -1.029_883_284_701_446_8e-8, 9.080_370_922_826_522e-7, -1.436_494_076_453_285_3e-5, -7.878_038_446_087_294e-3, 4.050_275_880_971_084e-1],
    &[-6.727_855_323_785_345_6e-15, 1.085_198_133_688_889e-13, 5.588_902_904_166_022_3e-11, -9.748_431_105_961_774e-9, 8.278_353_510_221_758e-7, -9.159_525_879_910_696e-6, -7.924_926_970_824_206e-3, 3.892_211_526_973_144_4e-1],
    &[-5.381_947_528_538_934_4e-15, 2.399_589_425_777_777_8e-14, 5.666_326_666_805_143e-11, -9.184_825_145_855_32e-9, 7.520_971_903_824_031e-7, -4.421_983_354_884_047e-6, -7.951_938_510_922_315e-3, 3.733_411_291_546_030_5e-1],
    &[-4.237_260_339_249_682e-15, -4.312_001_224_888_888_6e-14, 5.653_078_420_381_617_6e-11, -8.618_184_409_084_416e-9, 6.808_860_574_490_055e-7, -1.253_007_105_097_578_2e-7, -7.960_890_657_152_796e-3, 3.574_254_358_337_422_6e-1],
    &[-3.271_294_643_298_451e-15, -9.548_686_076_444_444e-14, 5.568_417_524_874_927e-11, -8.056_586_540_994_596e-9, 6.141_926_363_309_052e-7, 3.757_688_561_089_151_4e-6, -7.953_492_496_877_38e-3, 3.415_084_643_197_962e-1],
    &[-1.354_542_429_511_111_1e-13, 5.428_168_674_969_959_6e-11, -7.506_336_533_557_047e-9, 5.519_502_829_741_55e-7, 7.253_915_993_354_53e-6, -7.931_344_806_794_888e-3, 3.256_212_964_913_634_5e-1],
    &[-1.650_786_065_066_666_5e-13, 5.246_925_465_595_139e-11, -6.972_248_822_941_117e-9, 4.940_480_446_319_632e-7, 1.038_977_437_767_721_1e-5, -7.895_941_626_420_733e-3, 3.097_919_197_707_839e-1],
    &[-1.861_447_355_022_222_1e-13, 5.035_430_649_800_693e-11, -6.457_894_256_156_262e-9, 4.403_415_886_138_791e-7, 1.319_088_568_310_699e-5, -7.848_672_899_036_416e-3, 2.940_454_381_121_446e-1],
    &[-2.001_899_517_333_333_5e-13, 4.803_008_642_037_314e-11, -5.965_814_482_066_042e-9, 3.906_622_620_509_981e-7, 1.568_192_879_870_855e-5, -7.790_827_917_625_274_5e-3, 2.784_042_768_625_366e-1],
    &[-2.085_292_495_466_666_7e-13, 4.557_274_937_914_727e-11, -5.497_706_655_195_542e-9, 3.448_245_707_347_25e-7, 1.788_651_679_619_866e-5, -7.723_599_357_611_947e-3, 2.628_883_801_116_38e-1],
    &[-2.122_801_202_844_444_4e-13, 4.304_387_937_421_201e-11, -5.054_581_457_012_013e-9, 3.026_322_861_997_633_4e-7, 1.982_711_483_503_397_7e-5, -7.648_087_716_529_037e-3, 2.475_153_995_418_103e-1],
    &[-2.123_862_781_511_111e-13, 4.049_271_575_820_651_7e-11, -4.636_897_406_967_144_6e-9, 2.638_833_854_253_938e-7, 2.152_499_111_302_001_6e-5, -7.565_306_013_638_405e-3, 2.323_008_741_168_891_6e-1],
    &[-2.096_397_856_888_889e-13, 3.795_810_407_176_592_6e-11, -4.244_674_305_841_754e-9, 2.283_740_013_564_290_6e-7, 2.300_019_440_412_949_6e-5, -7.476_184_630_597_973_4e-3, 2.172_584_002_129_734e-1],
    &[-2.047_013_167_822_222_2e-13, 3.547_019_237_216_29e-11, -3.877_588_464_245_655e-9, 1.959_015_404_339_001_2e-7, 2.427_155_272_763_185_4e-5, -7.381_576_198_049_347e-3, 2.023_997_920_078_819e-1],
    &[-1.981_184_454_4e-13, 3.305_189_621_389_886_5e-11, -3.535_052_146_801_531e-9, 1.662_671_029_774_429e-7, 2.535_668_856_784_129_4e-5, -7.282_260_453_033_983e-3, 1.877_352_321_155_81e-1],
    &[-1.903_419_630_4e-13, 3.072_015_603_610_565e-11, -3.216_279_426_695_686e-9, 1.392_773_237_565_736_3e-7, 2.627_204_682_238_382_2e-5, -7.178_949_008_914_276e-3, 1.732_734_125_847_965e-1],
    &[-1.817_402_906_311_111_2e-13, 2.848_701_026_254_797_2e-11, -2.920_340_409_175_466_6e-9, 1.147_457_334_781_656_9e-7, 2.703_293_231_013_222_7e-5, -7.072_289_993_424_551e-3, 1.590_216_664_832_867_2e-1],
    &[-1.726_121_126_044_444_4e-13, 2.636_050_625_098_994_4e-11, -2.646_205_554_868_358e-9, 9.249_372_716_739_303e-8, 2.765_355_422_916_059_6e-5, -6.962_872_522_004_503e-3, 1.449_860_903_661_028_3e-1],
    &[-1.631_973_696e-13, 2.434_546_965_120_983_5e-11, -2.392_781_620_031_436e-9, 7.235_121_243_797_959e-8, 2.814_707_543_113_386_3e-5, -6.851_230_983_028_108e-3, 1.311_716_579_820_805e-1],
    &[-1.536_867_558_4e-13, 2.244_415_095_172_733_3e-11, -2.158_940_534_012_382_7e-9, 5.415_699_931_004_679e-8, 2.852_566_478_172_290_7e-5, -6.737_849_119_246_339e-3, 1.175_823_256_116_062_7e-1],
    &[-1.442_299_001_244_444_4e-13, 2.065_676_612_542_136e-11, -1.943_542_355_703_893_4e-9, 3.775_898_339_795_215e-8, 2.880_055_121_636_391_7e-5, -6.623_163_895_984_558e-3, 1.042_211_294_536_167_4e-1],
    &[-1.349_423_469_155_555_5e-13, 1.898_194_644_268_009e-11, -1.745_453_291_024_987_6e-9, 2.301_416_580_764_301_3e-8, 2.898_207_838_552_722_4e-5, -6.507_569_151_611_516e-3, 9.109_027_549_354_108e-2],
    &[-1.259_115_176_355_555_6e-13, 1.741_711_074_405_133e-11, -1.563_559_611_613_429_7e-9, 9.788_545_805_941_572e-9, 2.907_975_902_129_968_4e-5, -6.391_419_029_730_398e-3, 7.819_122_228_877_137e-2],
    &[-1.172_017_576_533_333_4e-13, 1.595_877_183_374_705_7e-11, -1.396_778_190_385_536_7e-9, -2.043_083_888_272_795_3e-9, 2.910_232_835_432_345e-5, -6.275_031_195_608_244e-3, 6.552_475_710_614_74e-2],
    &[-1.088_585_911_466_666_7e-13, 1.460_278_712_844_793_3e-11, -1.244_064_260_742_686_3e-9, -1.259_741_462_051_798_7e-8, 2.905_779_607_296_01e-5, -6.158_689_841_707_705e-3, 5.309_106_583_845_361e-2],
    &[-1.009_123_140_284_444_4e-13, 1.334_456_233_243_055_3e-11, -1.104_416_911_755_302_6e-9, -2.198_295_202_182_371_8e-8, 2.895_349_645_019_169_5e-5, -6.042_648_488_941_368e-3, 4.088_979_711_535_274e-2],
    &[-9.338_098_848_177_778e-14, 1.217_921_570_151_259_2e-11, -9.768_827_502_280_234e-10, -3.030_038_259_627_956_6e-8, 2.879_613_637_276_817_7e-5, -5.927_132_591_541_378e-3, 2.892_012_100_959_49e-2],
    &[-8.627_294_749_333_333e-14, 1.110_170_935_676_266_6e-11, -8.605_580_904_736_73e-10, -3.764_296_349_644_367e-8, 2.859_184_109_538_096e-5, -5.812_341_954_316_113e-3, 1.718_078_272_261_787_7e-2],
]);

/// Unlike in xsf, zero-pad the rows, whose leading coefficients are nonzero, for one Horner loop.
const fn pad_w_im_coefficients(rows: &[&[f64]; 99]) -> [[f64; 9]; 99] {
    let mut table = [[0.0; 9]; 99];
    let mut k = 0;
    while k < rows.len() {
        let row = rows[k];
        let mut i = 0;
        while i < row.len() {
            table[k][9 - row.len() + i] = row[i];
            i += 1;
        }
        k += 1;
    }
    table
}

fn w_im_y100(y100: f64, x: f64) -> f64 {
    let k = y100 as i32; // switch ((int)y100)
    if let Some(coef) = W_IM_Y100.get(k as usize) {
        let t = 2.0 * y100 - f64::from(2 * k + 1);
        return polevl(t, coef);
    }
    if k == 99 || k == 100 {
        // use Taylor expansion for small x (|x| <= 0.010101...)
        //  (2/sqrt(pi)) * (x - 2/3 x^3  + 4/15 x^5  - 8/105 x^7)
        let x2 = x * x;
        return x
            * (FRAC_2_SQRT_PI
                - x2 * (0.752_252_778_063_675_1
                    - x2 * (0.300_901_111_225_470_03 - x2 * 0.085_971_746_064_42)));
    }
    /* Since 0 <= y100 < 101, this is only reached if x is NaN,
    in which case we should return NaN. */
    // (in Rust, `NaN as i32` is 0, so that NaN is already returned by the first polynomial)
    f64::NAN
}

fn w_im(x: f64) -> f64 {
    if x >= 0.0 {
        if x > 45.0 {
            // continued-fraction expansion is faster
            if x > 5e7 {
                // 1-term expansion, important to avoid overflow
                return FRAC_1_SQRT_PI / x;
            }
            /* 5-term expansion (rely on compiler for CSE), simplified from:
            ispi / (x-0.5/(x-1/(x-1.5/(x-2/x))))  */
            return FRAC_1_SQRT_PI * ((x * x) * (x * x - 4.5) + 2.0)
                / (x * ((x * x) * (x * x - 5.0) + 3.75));
        }
        return w_im_y100(100.0 / (1.0 + x), x);
    }
    // = -Faddeeva::w_im(-x)
    if x < -45.0 {
        // continued-fraction expansion is faster
        if x < -5e7 {
            // 1-term expansion, important to avoid overflow
            return FRAC_1_SQRT_PI / x;
        }
        /* 5-term expansion (rely on compiler for CSE), simplified from:
        ispi / (x+0.5/(x+1/(x+1.5/(x+2/x))))  */
        return FRAC_1_SQRT_PI * ((x * x) * (x * x - 4.5) + 2.0)
            / (x * ((x * x) * (x * x - 5.0) + 3.75));
    }
    -w_im_y100(100.0 / (1.0 - x), -x)
}

// erfi(x) = -i erf(ix)
pub(crate) fn erfi(x: f64) -> f64 {
    let z = x * x;
    if z > 720.0 {
        if x > 0.0 {
            f64::INFINITY
        } else {
            f64::NEG_INFINITY
        }
    } else if z > MAXLOG {
        // Unlike in xsf, erfi is finite where only e^(x^2) overflows (x^2 < ~713.6)
        // The rounding error in x^2 can move the overflow boundary by one input ulp.
        let dz = x.mul_add(x, -z);
        mul_exp(w_im(x) * dz.exp(), z)
    } else {
        z.exp() * w_im(x)
    }
}

// compute Dawson(x) = sqrt(pi)/2  *  exp(-x^2) * erfi(x)
#[inline]
pub(crate) fn dawson(x: f64) -> f64 {
    SPI2 * w_im(x)
}
