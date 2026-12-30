//! Translated into pure Rust from `xsf/cephes/i1.h` (scipy/xsf@09c93c7).
//!
//! Cephes Math Library Release 2.8:  June, 2000
//! Copyright 1985, 1987, 2000 by Stephen L. Moshier

use crate::consts::SQRT_EPSILON;
use crate::xsf::cephes::chbevl::chbevl;
use crate::xsf::cephes::consts::MAXLOG;
use crate::xsf::cephes::polevl::polevl;

/// `1 / (k! (k + 1)!)` for `k` from 20 down to 0, as in the power series (DLMF 10.25.2)
const I1_SERIES: [f64; 21] = {
    let mut coef = [1.0; 21];
    let (mut k, mut denominator) = (1, 1.0);
    while k < coef.len() {
        denominator *= (k * (k + 1)) as f64;
        coef[coef.len() - 1 - k] = 1.0 / denominator;
        k += 1;
    }
    coef
};

/// `I_1(x)` for `|x| <= 8`, where the next term of the series is below `ε/4` of the sum
///
/// Unlike in xsf, not from a Chebyshev series for `exp(-x) I_1(x) / x`, whose terms cancel up to
/// `x = 8`.
fn i1_series(x: f64) -> f64 {
    let h = 0.5 * x;
    if x.abs() <= SQRT_EPSILON {
        h
    } else {
        polevl(h * h, &I1_SERIES) * h
    }
}

/* Chebyshev coefficients for exp(-x) sqrt(x) I1(x)
 * in the inverted interval [8,infinity].
 *
 * lim(x->inf){ exp(-x) sqrt(x) I1(x) } = 1/sqrt(2pi).
 */
const I1_B: [f64; 25] = [
    7.517_296_310_842_105e-18,
    4.414_348_323_071_708e-18,
    -4.650_305_368_489_358_6e-17,
    -3.209_525_921_993_424e-17,
    2.962_628_997_645_95e-16,
    3.308_202_310_920_928_5e-16,
    -1.880_354_775_510_782_5e-15,
    -3.814_403_072_437_007_5e-15,
    1.042_027_698_412_880_2e-14,
    4.272_440_016_711_951e-14,
    -2.101_541_842_772_664_3e-14,
    -4.083_551_111_092_197_4e-13,
    -7.198_551_776_245_908e-13,
    2.035_628_544_147_089_6e-12,
    1.412_580_743_661_378_2e-11,
    3.252_603_583_015_488_4e-11,
    -1.897_495_812_350_541_3e-11,
    -5.589_743_462_196_584e-10,
    -3.835_380_385_964_237e-9,
    -2.631_468_846_889_519_6e-8,
    -2.512_236_237_870_209e-7,
    -3.882_564_808_877_691e-6,
    -1.105_889_387_626_237_1e-4,
    -9.761_097_491_361_469e-3,
    7.785_762_350_182_801e-1,
];

/// Modified Bessel function of order one
///
/// Returns modified Bessel function of order one of the
/// argument.
///
/// The function is defined as i1(x) = -i j1( ix ).
///
/// The range is partitioned into the two intervals \[0,8\] and
/// (8, infinity).  Chebyshev polynomial expansions are employed
/// in each interval.
///
/// ACCURACY:
///
/// ```text
///                      Relative error:
/// arithmetic   domain     # trials      peak         rms
///    IEEE      0, 30       20000       1.9e-15     2.1e-16
/// ```
pub(crate) fn i1(x: f64) -> f64 {
    let mut z = x.abs();
    if z <= 8.0 {
        z = i1_series(z);
    } else if z > MAXLOG {
        /* exp(z) overflows here even though i1(z) is still finite up to z ~ 713.99,
         * so evaluate the exponential in two halves. */
        let e = (z / 2.0).exp();
        z = e * chbevl(32.0 / z - 2.0, &I1_B) / z.sqrt() * e;
    } else {
        z = z.exp() * chbevl(32.0 / z - 2.0, &I1_B) / z.sqrt();
    }
    if x < 0.0 {
        z = -z;
    }
    z
}

/// Modified Bessel function of order one,
/// exponentially scaled
///
/// Returns exponentially scaled modified Bessel function
/// of order one of the argument.
///
/// The function is defined as i1(x) = -i exp(-|x|) j1( ix ).
///
/// ACCURACY:
///
/// ```text
///                      Relative error:
/// arithmetic   domain     # trials      peak         rms
///    IEEE      0, 30       20000       1.8e-15     2.0e-16
/// ```
///
/// See i1().
pub(crate) fn i1e(x: f64) -> f64 {
    let mut z = x.abs();
    if z <= 8.0 {
        z = i1_series(z) * (-z).exp();
    } else {
        z = chbevl(32.0 / z - 2.0, &I1_B) / z.sqrt();
    }
    if x < 0.0 {
        z = -z;
    }
    z
}
