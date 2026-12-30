//! Translated into pure Rust from `xsf/cephes/j0.h` (scipy/xsf@09c93c7).
//!
//! Cephes Math Library Release 2.8:  June, 2000
//! Copyright 1984, 1987, 1989, 2000 by Stephen L. Moshier
//!
//! Note: all coefficients satisfy the relative error criterion
//! except YP, YQ which are designed for absolute error.

use crate::consts::{EGAMMA, FRAC_1_SQRT_PI, SQRT_EPSILON};
use crate::utils::pow2;
use crate::xsf::cephes::polevl::{p1evl, polevl};
use core::f64::consts::{FRAC_2_PI, LN_2};

const J0_PP: [f64; 7] = [
    7.969_367_292_973_471e-4,
    8.283_523_921_074_408e-2,
    1.239_533_716_464_143,
    5.447_250_030_587_687,
    8.747_165_001_998_17,
    5.303_240_382_353_949,
    1.0,
];

const J0_PQ: [f64; 7] = [
    9.244_088_105_588_637e-4,
    8.562_884_743_544_745e-2,
    1.253_527_439_010_589_5,
    5.470_977_403_304_171,
    8.761_908_832_370_695,
    5.306_052_882_353_947,
    1.0,
];

const J0_QP: [f64; 8] = [
    -1.136_638_388_984_691_6e-2,
    -1.282_527_186_705_093_1,
    -1.955_395_442_577_359_7e1,
    -9.320_601_521_237_683e1,
    -1.776_811_679_804_880_6e2,
    -1.470_775_051_549_511_8e2,
    -5.141_053_267_665_993e1,
    -6.050_143_506_007_285,
];

const J0_QQ: [f64; 7] = [
    /*  1.00000000000000000000E0, */
    6.431_782_561_181_78e1,
    8.564_300_259_769_806e2,
    3.882_401_836_054_016_3e3,
    7.240_467_741_956_525e3,
    5.930_727_011_873_169e3,
    2.062_093_316_603_278_3e3,
    2.420_057_402_402_914e2,
];

// Unlike in xsf, without the two roots below 25 (x = 5), as the terms cancel up to there.
const J0_YP: [f64; 6] = [
    1.559_243_678_552_357_4e4,
    -1.430_789_047_049_626_1e7,
    5.108_406_125_545_521e9,
    -8.653_517_206_063_539e11,
    6.778_165_781_717_967e13,
    -1.910_171_797_320_044_5e15,
];

const J0_YR1: f64 = 0.432_214_556_865_108_35;
const J0_YR2: f64 = 22.401_876_406_482_863;

const J0_YQ: [f64; 7] = [
    /*  1.00000000000000000000E0, */
    1.041_283_536_642_598_4e3,
    6.261_073_301_371_35e5,
    2.689_196_333_938_141_5e8,
    8.640_024_871_039_35e10,
    2.029_796_127_501_055_5e13,
    3.171_577_528_429_750_5e15,
    2.505_962_561_726_530_6e17,
];

/*  5.783185962946784521175995758455807035071 */
const J0_DR1: f64 = 5.783_185_962_946_784;

/* 30.47126234366208639907816317502275584842 */
const J0_DR2: f64 = 30.471_262_343_662_087;

const J0_RP: [f64; 4] = [
    -4.794_432_209_782_018e9,
    1.956_174_919_465_565_7e12,
    -2.492_483_443_609_677_2e14,
    9.708_622_510_473_064e15,
];

const J0_RQ: [f64; 8] = [
    /*  1.00000000000000000000E0, */
    4.995_631_471_526_51e2,
    1.737_854_016_763_747e5,
    4.844_096_583_399_621e7,
    1.118_555_370_453_568_3e10,
    2.112_775_201_154_892e12,
    3.105_182_298_574_225_6e14,
    3.181_219_559_432_049_6e16,
    1.710_862_940_810_431_5e18,
];

/// Bessel function of order zero
///
/// Returns Bessel function of order zero of the argument.
///
/// The domain is divided into the intervals \[0, 5\] and
/// (5, infinity). In the first interval the following rational
/// approximation is used:
///
/// ```text
///        2         2
/// (w - r  ) (w - r  ) P (w) / Q (w)
///       1         2    3       8
///
///            2
/// where w = x  and the two r's are zeros of the function.
/// ```
///
/// In the second interval, the Hankel asymptotic expansion
/// is employed with two rational functions of degree 6/6
/// and 7/7.
///
/// ACCURACY:
///
/// ```text
///                      Absolute error:
/// arithmetic   domain     # trials      peak         rms
///    IEEE      0, 30       20000       3.9e-16     5.2e-17
/// ```
#[inline]
pub(crate) fn j0(x: f64) -> f64 {
    // Unlike in xsf, first check where 1 - x*x/4 rounds to 1.
    if x.abs() <= SQRT_EPSILON {
        1.0
    } else {
        j0_non_tiny(x)
    }
}

#[inline(never)]
fn j0_non_tiny(mut x: f64) -> f64 {
    if x < 0.0 {
        x = -x;
    }

    if x <= 5.0 {
        return if x < 1.0e-5 {
            1.0 - x * x / 4.0
        } else {
            let z = x * x;
            (z - J0_DR1) * (z - J0_DR2) * polevl(z, &J0_RP) / p1evl(z, &J0_RQ)
        };
    }

    hankel_asymptotic(x)[0]
}

/// `[J_0(x), Y_0(x)]` for `x > 5`
fn hankel_asymptotic(x: f64) -> [f64; 2] {
    let z = 25.0 / (x * x);
    let p = polevl(z, &J0_PP) / polevl(z, &J0_PQ);
    let q = 5.0 / x * (polevl(z, &J0_QP) / p1evl(z, &J0_QQ));
    hankel_rotate(x, p, q)
}

/// The real and imaginary part of `sqrt(2 / (πx)) (p + iq) e^(i(x - π/4))` (DLMF 10.17.3-4)
///
/// Unlike in xsf, get the smaller one of `cos(x) ± sin(x)` from their product `cos(2x)`. This keeps
/// its digits next to the zeros of the Bessel functions. Also use this for `x < 10`, where xsf
/// rounds `x - π/4`.
#[inline]
pub(super) fn hankel_rotate(x: f64, p: f64, q: f64) -> [f64; 2] {
    let (sin, cos) = x.sin_cos();
    let (sum, diff, product) = (cos + sin, cos - sin, (2.0 * x).cos());
    let (sum, diff) = if product.is_nan() {
        (sum, diff) // 2x overflowed
    } else if sin * cos < 0.0 {
        (product / diff, diff)
    } else {
        (sum, product / sum)
    };
    let scale = FRAC_1_SQRT_PI / x.sqrt();
    [(p * sum + q * diff) * scale, (q * sum - p * diff) * scale]
}

/* Bessel function of second kind, order zero  */

/* Rational approximation coefficients YP[], YQ[] are used here.
 * The function computed is  y0(x)  -  2 * log(x) * j0(x) / M_PI,
 * whose value at x = 0 is  2 * ( log(0.5) + EUL ) / M_PI
 * = -0.073804295108687225.
 */

/// Bessel function of the second kind, order zero
///
/// Returns Bessel function of the second kind, of order
/// zero, of the argument.
///
/// The domain is divided into the intervals \[0, 5\] and
/// (5, infinity). In the first interval a rational approximation
/// R(x) is employed to compute
///   y0(x)  = R(x)  +   2 * log(x) * j0(x) / M_PI.
/// Thus a call to j0() is required.
///
/// In the second interval, the Hankel asymptotic expansion
/// is employed with two rational functions of degree 6/6
/// and 7/7.
///
/// ACCURACY:
///
/// ```text
///  Absolute error, when |y0(x)| < 1; else relative error:
///
/// arithmetic   domain     # trials      peak         rms
///    IEEE      0, 30       20000       1.3e-15     1.3e-16
/// ```
pub(crate) fn y0(x: f64) -> f64 {
    if x <= 5.0 {
        if x < 0.0 {
            return f64::NAN;
        }
        // Unlike in xsf (x < 3e-8), use the limit only where both rational sums round to their
        // last coefficients and j0 to 1.
        return if x <= pow2(-28) {
            FRAC_2_PI * (EGAMMA - LN_2 + x.ln())
        } else {
            let z = x * x;
            let p = (z - J0_YR1) * (z - J0_YR2) * polevl(z, &J0_YP);
            p / p1evl(z, &J0_YQ) + FRAC_2_PI * x.ln() * j0(x)
        };
    }

    hankel_asymptotic(x)[1]
}
