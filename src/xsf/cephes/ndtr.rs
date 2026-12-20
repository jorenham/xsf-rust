//! Translated into pure Rust from `xsf/cephes/ndtr.h` (scipy/xsf@b3b55db).
//!
//! Cephes Math Library Release 2.2:  June, 1992
//! Copyright 1984, 1987, 1988, 1992 by Stephen L. Moshier
//! Direct inquiries to 30 Frost Street, Cambridge, MA 02140
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.

use core::f64::consts::FRAC_1_SQRT_2;

use crate::consts::SQRT_FRAC_2_PI;
use crate::utils::{mul_exp, pow2};
use crate::xsf::cephes::consts::MINLOG;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, dd, quick_two_sum, two_prod};
use crate::xsf::cephes::polevl::{p1evl, polevl};
use crate::xsf::faddeeva::erfcx_nonneg;

const NDTR_P: [f64; 9] = [
    2.461_969_814_735_305e-10,
    0.564_189_564_831_068_9,
    7.463_210_564_422_699,
    48.637_197_098_568_14,
    196.520_832_956_077_1,
    526.445_194_995_477_3,
    934.528_527_171_957_6,
    1_027.551_886_895_157_2,
    557.535_335_369_399_4,
];

const NDTR_Q: [f64; 8] = [
    /* 1.00000000000000000000E0, */
    13.228_195_115_474_499,
    86.707_214_088_598_97,
    354.937_778_887_819_9,
    975.708_501_743_205_5,
    1_823.909_166_879_097_3,
    2_246.337_608_187_109_7,
    1_656.663_091_941_613_4,
    557.535_340_817_727_7,
];

const NDTR_R: [f64; 6] = [
    0.564_189_583_547_755_1,
    1.275_366_707_599_781,
    5.019_050_422_511_805,
    6.160_210_979_930_536,
    7.409_742_699_504_489_5,
    2.978_866_653_721_002_2,
];

const NDTR_S: [f64; 6] = [
    /* 1.00000000000000000000E0, */
    2.260_528_632_201_172_6,
    9.396_035_249_380_015,
    12.048_953_980_809_666,
    17.081_445_074_756_59,
    9.608_968_090_632_859,
    3.369_076_451_000_815,
];

const NDTR_T: [f64; 5] = [
    9.604_973_739_870_516,
    90.026_019_720_384_27,
    2_232.005_345_946_843,
    7_003.325_141_128_051,
    55_592.301_301_039_49,
];

const NDTR_U: [f64; 5] = [
    /* 1.00000000000000000000E0, */
    33.561_714_164_750_31,
    521.357_949_780_152_7,
    4_594.323_829_709_801,
    22_629.000_061_389_095,
    49_267.394_260_863_59,
];

/// Complementary error function
///
/// ```text
///  1 - erf(x) =
///
///                           inf.
///                             -
///                  2         | |          2
///   erfc(x)  =  --------     |    exp( - t  ) dt
///               sqrt(pi)   | |
///                           -
///                            x
/// ```
///
/// For small x, erfc(x) = 1 - erf(x); otherwise rational
/// approximations are computed.
///
/// ACCURACY:
///
/// ```text
///                      Relative error:
/// arithmetic   domain     # trials      peak         rms
///    IEEE      0,26.6417    5066       1.2e-15     2.1e-16
/// ```
///
/// Outputs smaller than the IEEE gradual underflow threshold
/// were excluded from these statistics.
pub(crate) fn erfc(a: f64) -> f64 {
    let x = a.abs();

    if x < 1.0 {
        return 1.0 - erf_small(a);
    }

    let z = -a * a;

    // Unlike in xsf, also for -MAXLOG > z >= MINLOG, where erfc is subnormal instead of 0
    if z >= MINLOG {
        let (p, q) = if x < 8.0 {
            (polevl(x, &NDTR_P), p1evl(x, &NDTR_Q))
        } else {
            (polevl(x, &NDTR_R), p1evl(x, &NDTR_S))
        };
        // Unlike in xsf, exp(-x^2) uses the unrounded x: rounding z = -x^2 costs up to ~x^2 ulp.
        let y = mul_exp_sq(p / q, -1.0, x);
        return if a < 0.0 { 2.0 - y } else { y };
    }

    if a < 0.0 {
        2.0
    } else if a.is_nan() {
        f64::NAN
    } else {
        0.0
    }
}

/// Error function
///
/// The integral is
///
/// ```text
///                           x
///                            -
///                 2         | |          2
///   erf(x)  =  --------     |    exp( - t  ) dt.
///              sqrt(pi)   | |
///                          -
///                           0
/// ```
///
/// For 0 <= |x| < 1, erf(x) = x * P4(x**2)/Q5(x**2); otherwise
/// erf(x) = 1 - erfc(x).
///
/// ACCURACY:
///
/// ```text
///                      Relative error:
/// arithmetic   domain     # trials      peak         rms
///    IEEE      0,1         30000       3.6e-16     1.0e-16
/// ```
pub(crate) fn erf(x: f64) -> f64 {
    if x.is_nan() {
        return f64::NAN;
    }

    if x < 0.0 {
        return -erf(-x);
    }

    if x.abs() > 1.0 {
        return 1.0 - erfc(x);
    }
    erf_small(x)
}

fn erf_small(x: f64) -> f64 {
    let z = x * x;

    x * polevl(z, &NDTR_T) / p1evl(z, &NDTR_U)
}

/// Normal distribution function
///
/// Returns the area under the Gaussian probability density
/// function, integrated from minus infinity to x:
///
/// ```text
///                            x
///                             -
///                   1        | |          2
///    ndtr(x)  = ---------    |    exp( - t /2 ) dt
///               sqrt(2pi)  | |
///                           -
///                          -inf.
///
///             =  ( 1 + erf(z) ) / 2
///             =  erfc(z) / 2
/// ```
///
/// where z = x/sqrt(2). Computation is via a Taylor series of the density
/// for |z| < 1 and via the function erfcx otherwise, before the lower tail underflows.
///
/// ACCURACY:
///
/// ```text
///                      Relative error:
/// arithmetic   domain     # trials      peak         rms
///    IEEE     -13,0         2000       1.2e-15     2.1e-16
/// ```
pub(crate) fn ndtr(a: f64) -> f64 {
    if a.is_nan() {
        return f64::NAN;
    }

    let x = a * FRAC_1_SQRT_2;
    let z = x.abs();

    if z < 1.0 {
        // Unlike in xsf, integrate the density at the unscaled argument to preserve monotonicity.
        ndtr_central(a)
    } else {
        // Unlike in xsf, skip the upper tail: at 8.5 its Mills bound density(a) / a < 9.7e-18
        // is below 2^-54, half the spacing below 1.
        if a >= 8.5 {
            return 1.0;
        }
        // Unlike in xsf, erfc(z) / 2 is erfcx(z) exp(-a^2 / 2) / 2 with the exponential of the
        // unrounded a: rounding z = |a| / √2 and z^2 costs up to ~z^2 ulp in exp(-z^2).
        let y = if z * z < -MINLOG {
            mul_exp_sq(0.5 * erfcx_nonneg(z), -0.5, a)
        } else {
            0.0
        };
        if x > 0.0 { 1.0 - y } else { y }
    }
}

// Even at the maximum density, the CDF moves less than half an ulp below 0.5.
pub(crate) const NDTR_HALF_WIDTH: f64 = pow2(-54);

// Integrate the density around 0 or +/-1, so |h| <= 1/2. The Taylor coefficients
// follow from F''(x) = -x F'(x); degree 24 leaves less than 1e-20 in the CDF.
const DEGREE: usize = 24;

struct Center {
    x: f64,
    // High and low parts of the CDF at the center, and of its density (the linear coefficient).
    cdf: Dd,
    density: Dd,
    // coef[n] multiplies h^n in F(x + h).
    coef: [f64; DEGREE + 1],
}

impl Center {
    const fn new(x: f64, cdf: Dd, density: Dd) -> Self {
        let mut coef = [0.0; DEGREE + 1];
        coef[0] = cdf.hi;
        coef[1] = density.hi;
        let mut n = 1;
        while n < DEGREE {
            let k = n as f64;
            coef[n + 1] = -(x * coef[n] + (1.0 - 1.0 / k) * coef[n - 1]) / (k + 1.0);
            n += 1;
        }
        Self {
            x,
            cdf,
            density,
            coef,
        }
    }
}

const LEFT: Center = Center::new(
    -1.0,
    dd(0.158_655_253_931_457_05, 4.946_855_290_178_633_5e-18),
    dd(0.241_970_724_519_143_34, 1.222_588_322_066_023_4e-17),
);
const MIDDLE: Center =
    Center::new(0.0, Dd::new(0.5), dd(0.5 * SQRT_FRAC_2_PI, -2.492_327_202_277_73e-17));
// Phi(1) = 1 - Phi(-1). Carry the roundoff of the subtraction into the low part.
const RIGHT: Center = {
    let hi = 1.0 - LEFT.cdf.hi;
    let lo = ((1.0 - hi) - LEFT.cdf.hi) - LEFT.cdf.lo;
    Center::new(1.0, dd(hi, lo), LEFT.density)
};

fn ndtr_central(a: f64) -> f64 {
    let (center, h, q) = if a.abs() <= 0.5 {
        // Unlike in xsf, skip the central series where the CDF rounds to 0.5.
        if a.abs() <= NDTR_HALF_WIDTH {
            return 0.5;
        }
        // At zero the nonlinear terms are h^3 Q(h^2). Only odd powers contribute.
        // Keep the multiplications around the dominant cubic term in Horner order
        // to preserve their rounding near the joins at +/-0.5.
        let h = a;
        let h2 = h * h;
        let higher = MIDDLE.coef[5..DEGREE - 1]
            .iter()
            .step_by(2)
            .rev()
            .fold(MIDDLE.coef[DEGREE - 1], |acc, c| acc * h2 + c);
        let q = h * (h * (h * higher) + MIDDLE.coef[3]);
        (&MIDDLE, h, q)
    } else {
        let center = if a < 0.0 { &LEFT } else { &RIGHT };
        let h = a - center.x;
        let q = (2..DEGREE)
            .rev()
            .fold(center.coef[DEGREE], |acc, i| acc * h + center.coef[i]);
        (center, h, q)
    };
    // Retain the roundoff of the constant and linear terms until the small correction is added.
    let (linear, err) = two_prod(h, center.density.hi);
    // The constant dominates the linear term in all three intervals.
    let (hi, lo) = quick_two_sum(center.cdf.hi, linear);
    // Group the low parts with the nonlinear terms. The trivariate normal CDF is sensitive
    // to their rounding when nearly equal probabilities are subtracted.
    let correction = center.cdf.lo + h * (center.density.lo + h * q);
    hi + ((lo + err) + correction)
}

/// `c x^2` as an unevaluated sum for a signed power of two c and a finite, nonoverflowing square.
pub(crate) fn scaled_sq(c: f64, x: f64) -> Dd {
    // Veltkamp's split x = h + (x - h), where h has at most 26 bits, so h^2 is exact
    const SPLITTER: f64 = pow2(27) + 1.0;
    let t = SPLITTER * x;
    let h = t - (t - x);
    let u = c * (h * h);
    let v = c * ((x - h) * (x + h));
    // s + e = u + v exactly (Fast2Sum)
    let s = u + v;
    dd(s, (u - s) + v)
}

/// `m exp(c x^2)`, without amplifying the rounding error of `x^2`
///
/// Like `expx2` of Cephes 2.9 (not in xsf), but with one `exp`. Only for a power of two `c < 0` (so
/// that `c h^2` is exact) and `x^2` that doesn't overflow, as in `erfc`, `ndtr` and `stdtr`.
pub(crate) fn mul_exp_sq(m: f64, c: f64, x: f64) -> f64 {
    // exp(u + v) = exp(s) exp(e) ~ exp(s) (1 + e)
    let Dd { hi: s, lo: e } = scaled_sq(c, x);
    // ln(MIN_POSITIVE) ~= -708.4, so exp(s) is subnormal below -709. Skip it before rescaling.
    let g = if s < -709.0 { 0.0 } else { s.exp() };
    if g < f64::MIN_POSITIVE {
        // exp(s) is subnormal: apply m first, so that only the final product rounds there
        mul_exp(m * (1.0 + e), s)
    } else {
        m * (g * (1.0 + e))
    }
}
