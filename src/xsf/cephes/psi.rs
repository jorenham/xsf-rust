//! Translated into pure Rust from `xsf/cephes/psi.h` (scipy/xsf@a70da4d).
//!
//! Cephes Math Library Release 2.8:  June, 2000
//! Copyright 1984, 1987, 1992, 2000 by Stephen L. Moshier
//!
//! Code for the rational approximation on [1, 2] is:
//!
//! (C) Copyright John Maddock 2006.
//! Use, modification and distribution are subject to the
//! Boost Software License, Version 1.0. (See accompanying file
//! LICENSE_1_0.txt or copy at <https://www.boost.org/LICENSE_1_0.txt>)
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.

use core::f64::consts::PI;

use crate::utils::EGAMMA;
use crate::xsf::cephes::polevl::polevl;
use crate::xsf::log::log1pmx;

const PSI_A: [f64; 7] = [
    8.333_333_333_333_333e-2,
    -2.109_279_609_279_609_4e-2,
    7.575_757_575_757_576e-3,
    -4.166_666_666_666_667e-3,
    3.968_253_968_253_968e-3,
    -8.333_333_333_333_333e-3,
    8.333_333_333_333_333e-2,
];
const PSI_CORR_MAX: f64 = 1.0e17;

// Coefficients 2k/(2k+1), from highest degree to lowest.
const PSI_STEP_COEFFS: [f64; 28] = {
    let mut coefficients = [0.0; 28];
    let mut k = coefficients.len();
    while k > 0 {
        coefficients[coefficients.len() - k] = (2 * k) as f64 / (2 * k + 1) as f64;
        k -= 1;
    }
    coefficients
};

const PSI_Y: f32 = 0.995_581_6;

const PSI_ROOT1: f64 = 1_569_415_565.0 / 1_073_741_824.0;
const PSI_ROOT2: f64 = (381_566_830.0 / 1_073_741_824.0) / 1_073_741_824.0;
const PSI_ROOT3: f64 = 9.016_312_093_258_695e-20;

const PSI_P: [f64; 6] = [
    -2.071_332_116_774_595e-3,
    -4.525_132_144_873_906e-2,
    -2.891_912_644_477_478_4e-1,
    -6.503_185_377_089_651e-1,
    -3.255_503_118_680_449e-1,
    2.547_985_106_113_155_3e-1,
];
const PSI_Q: [f64; 7] = [
    -5.578_984_132_167_551e-7,
    2.128_498_701_782_114_6e-3,
    5.415_179_724_567_422_6e-2,
    4.359_352_969_266_596_7e-1,
    1.460_624_290_976_351_6,
    2.076_711_702_373_047,
    1.0,
];

fn digamma_imp_1_2(x: f64) -> f64 {
    /*
     * Rational approximation on [1, 2] taken from Boost.
     *
     * Now for the approximation, we use the form:
     *
     * digamma(x) = (x - root) * (Y + R(x-1))
     *
     * Where root is the location of the positive root of digamma,
     * Y is a constant, and R is optimised for low absolute error
     * compared to Y.
     *
     * Maximum Deviation Found:               1.466e-18
     * At double precision, max error found:  2.452e-17
     */
    let mut g = x - PSI_ROOT1;
    g -= PSI_ROOT2;
    g -= PSI_ROOT3;
    let r = polevl(x - 1.0, &PSI_P) / polevl(x - 1.0, &PSI_Q);

    g * f64::from(PSI_Y) + g * r
}

fn psi_asy_corr(x: f64) -> f64 {
    // Unlike in xsf, callers handle the cutoff at PSI_CORR_MAX.
    let z = 1.0 / (x * x);
    z * polevl(z, &PSI_A)
}

fn psi_asy(x: f64) -> f64 {
    x.ln() - (0.5 / x) - psi_asy_corr(x)
}

fn psi_corr_step(x: f64) -> f64 {
    // The correction at x minus that at x+1 is the trapezoid error for 1/t:
    // 1/(2x) + 1/(2(x+1)) - ln(1+1/x) = 2r^3 sum_{k>=1} 2k/(2k+1) (r^2)^(k-1).
    let r = 1.0 / (2.0 * x + 1.0);
    let z = r * r;
    // Bound the tail by 2r^(2n+3)/(1-r^2), using r <= 1/2 or r <= 1/3.
    // These orders keep the recurrence truncation below 2^-55 relative to the result.
    let n = if x < 1.0 { PSI_STEP_COEFFS.len() } else { 17 };
    let p = polevl(z, &PSI_STEP_COEFFS[PSI_STEP_COEFFS.len() - n..]);
    (2.0 * r * z) * p
}

// The first omitted term of `psi_asy_corr` bounds the relative truncation error of `ln_sub_psi` by
// (3617/4080)/x^15. 13 is the first integer making it less than 2^-55.
const ASY_MIN: f64 = 13.0;

pub(crate) fn ln_sub_psi(x: f64) -> f64 {
    if x <= 0.0 || x.is_nan() {
        return f64::NAN;
    }
    if x.is_subnormal() {
        // The logarithm and bounded digamma term cannot cross a reciprocal rounding midpoint.
        return 1.0 / x;
    }
    if x < 0.5 {
        let q = 1.0 / x;
        let correction = (-x).mul_add(q, 1.0) / x;
        return q + ((x.ln() - psi(x + 1.0)) + correction);
    }

    let half_inv = 0.5 / x;
    if x >= PSI_CORR_MAX {
        // The correction relative to 1/(2x) is below 1/(6x).
        return half_inv;
    }

    let n = (ASY_MIN - x).ceil().max(0.0) as i32;
    let correction = (0..n)
        .rev()
        .fold(psi_asy_corr(x + f64::from(n)), |sum, k| sum + psi_corr_step(x + f64::from(k)));
    half_inv + (correction + (-x).mul_add(half_inv, 0.5) / x)
}

/// `ln_sub_psi(x) - ln_sub_psi(x + h)` for `x, h > 0`, without cancellation if `h < x`
pub(crate) fn ln_sub_psi_diff(x: f64, h: f64) -> f64 {
    if h >= x {
        // `ln_sub_psi` decreases at least as `1 / x`, so that this loses at most a bit.
        ln_sub_psi(x) - ln_sub_psi(x + h)
    } else {
        // ln_sub_psi(t) - ln_sub_psi(t + 1) = 1/t - ln(1 + 1/t) (DLMF 5.5.2), whose difference at
        // `t` and `t + h` is a sum of two positive terms.
        let mut t = x;
        let mut sum = 0.0;
        while t < ASY_MIN {
            sum += h / (t * (t + h) * (t + h + 1.0)) - log1pmx(h / (t * (t + h + 1.0)));
            t += 1.0;
        }
        // ln_sub_psi(t) = 1/(2t) + psi_asy_corr(t) (DLMF 5.11.2), with the difference of the
        // polynomial `z P(z)` in `z = 1/t²` as `(z_1 - z_2)` times its divided difference.
        let th = t + h;
        let (z1, z2) = ((t * t).recip(), (th * th).recip());
        let (p2, dp) = PSI_A
            .iter()
            .fold((0.0, 0.0), |(p2, dp), &c| (p2 * z2 + c, dp * z1 + p2));
        sum + h / (2.0 * t * th) + h * (t + th) * z1 * z2 * (z1 * dp + p2)
    }
}

/// Psi (digamma) function
///
/// ```text
///              d      -
///   psi(x)  =  -- ln | (x)
///              dx
/// ```
///
/// is the logarithmic derivative of the gamma function.
/// For integer x,
///
/// ```text
///                   n-1
///                    -
/// psi(n) = -EUL  +   >  1/k.
///                    -
///                   k=1
/// ```
///
/// This formula is used for 0 < n <= 10.  If x is negative, it
/// is transformed to a positive argument by the reflection
/// formula  psi(1-x) = psi(x) + pi cot(pi x).
/// For general positive x, the argument is made greater than 10
/// using the recurrence  psi(x+1) = psi(x) + 1/x.
/// Then the following asymptotic expansion is applied:
///
/// ```text
///                           inf.   B
///                            -      2k
/// psi(x) = log(x) - 1/2x -   >   -------
///                            -        2k
///                           k=1   2k x
/// ```
///
/// where the B2k are Bernoulli numbers.
///
/// ACCURACY:
///
/// ```text
///    Relative error (except absolute when |psi| < 1):
/// arithmetic   domain     # trials      peak         rms
///    IEEE      0,30        30000       3.7e-16     7.8e-17
///    IEEE      -30,0       40000       1.3e-15     1.9e-16
/// ```
///
/// ERROR MESSAGES:
///
/// ```text
///     message         condition      value returned
/// psi singularity    x integer <=0      INFINITY
/// ```
#[allow(clippy::if_same_then_else)]
pub(crate) fn psi(mut x: f64) -> f64 {
    let mut y = 0.0;
    let mut w = 0.0;

    if x.is_nan() {
        return x;
    } else if x == f64::INFINITY {
        return x;
    } else if x == f64::NEG_INFINITY {
        return f64::NAN;
    } else if x == 0.0 {
        return f64::INFINITY.copysign(-x);
    } else if x < 0.0 {
        /* argument reduction before evaluating tan(pi * x) */
        let r = x.fract(); // std::modf(x, &q)
        if r == 0.0 {
            return f64::NAN;
        }
        if r < -0.99 {
            // tan has period pi: keep pi * r away from -pi. The cutoff is below the zeros
            // of psi (r > -0.973 for |x| < 2^52), where rounding changes are amplified.
            // w dominates the result, so it is added last.
            w = -PI / (PI * (r + 1.0)).tan();
        } else {
            // Unlike in xsf, also reduce r in [-0.99, -0.5) to [-1/2, 1/2), where tan(π r)
            // doesn't lose precision.
            let r = if r < -0.5 { r + 1.0 } else { r };
            y = -PI / (PI * r).tan();
        }
        x = 1.0 - x;
    }

    // Unlike in xsf, handle large arguments before the integer and recurrence checks.
    if x > 10.0 {
        // Unlike in xsf, omit `0.5 / x` where it rounds away.
        if x >= PSI_CORR_MAX {
            return x.ln();
        }
        return (y + psi_asy(x)) + w;
    }

    /* check for positive integer up to 10 */
    if x == x.floor() {
        let n = x as i32;
        for i in 1..n {
            y += 1.0 / f64::from(i);
        }
        y -= EGAMMA;
        return y + w;
    }

    /* use the recurrence relation to move x into [1, 2] */
    if x < 1.0 {
        y -= 1.0 / x;
        x += 1.0;
        // Unlike in xsf, skip the rational term when 1 + x rounds to 1.
        if x == 1.0 {
            return y;
        }
    } else {
        while x > 2.0 {
            x -= 1.0;
            y += 1.0 / x;
        }
    }
    y += digamma_imp_1_2(x);
    y + w
}
