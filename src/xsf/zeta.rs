//! The complex `riemann_zeta` is translated into pure Rust from `xsf/zeta.h` (scipy/xsf@3cf1b75).
//!
//! Complex riemann-zeta function implementation based on Python implementation
//! written by Matt Haberland (@mdhaber) in:
//! <https://colab.research.google.com/drive/1zMDSAJlXCLRqMMtJ0e9nDGjQ8iZCnmn5?usp=sharing>

use std::f64::consts::{FRAC_2_PI, FRAC_PI_2, FRAC_PI_4, FRAC_PI_8, LN_2, PI, TAU};

use crate::consts::{DENORM_MIN, EGAMMA, I32_MAX, LN_EPSILON, LN_PI, LN_TAU, MIN_SUBNORMAL_EXP};
use crate::ext::{exp_rounded_times, ln_dd, ln_gamma_stirling};
use crate::utils::{neg_if_odd, neg_one_pow, pow2};
use crate::xsf::c64::{C64, ViaC64, c64};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64, ldexp_f64, two_prod, two_sum};
use crate::xsf::cephes::polevl::polevl;
use crate::xsf::cephes::{LGAM_STIRLING_MIN, gamma};
use crate::xsf::cexpm1;
use crate::xsf::gamma::cgamma;
use crate::xsf::log::clog1p;
use crate::xsf::loggamma::{STIRLING_COEFFS, cloggamma};
use crate::xsf::phase::{Quadrant, trig_series};
use crate::xsf::tools::kahan_step;
use crate::xsf::trig::{cospi, sinpi};

/// `std::pow(x, z)` for real `x > 0` and complex `z`, as in libstdc++
fn rpow(x: f64, z: C64) -> C64 {
    debug_assert!(x > 0.0);
    // std::polar(pow(x, z.real()), z.imag() * log(x))
    let rho = x.powf(z.re);
    let theta = z.im * x.ln();
    rho * C64::cis(theta)
}

/// Log of absolute value of expansion coefficients for Euler-Maclaurin
/// summation formula. log(|B2k / (2k)!|)
///
/// See <https://en.wikipedia.org/wiki/Riemann_zeta_function#Numerical_algorithms>
///
/// Generated with the script
///
/// ```python
/// import numpy as np
/// from mpmath import mp
///
/// mp.dps = 10000
///
/// results = []
/// for k in range(51):
///     results.append(
///         float(
///             mp.log(abs(mp.bernoulli(2*k)/(mp.factorial(2*k))))
///         )
///     )
/// ```
const ZETA_EM_LOG_ABS_COEFF_LOOKUP: [f64; 51] = [
    0.0,
    -2.484_906_649_788_000_4,
    -6.579_251_212_010_101,
    -1.031_692_083_029_347e1,
    -1.400_580_028_440_740_5e1,
    -1.768_462_940_266_784e1,
    -2.136_113_156_007_322_2e1,
    -2.503_707_050_291_142_3e1,
    -2.871_287_059_984_694_8e1,
    -3.238_863_619_752_229_5e1,
    -3.606_439_319_366_539e1,
    -3.974_014_804_199_518_4e1,
    -4.341_590_235_365_616e1,
    -4.709_165_653_118_148_5e1,
    -5.076_741_067_517_639e1,
    -5.444_316_481_078_909e1,
    -5.811_891_894_430_628e1,
    -6.179_467_307_729_959e1,
    -6.547_042_721_016_194e1,
    -6.914_618_134_299_154e1,
    -7.282_193_547_581_296e1,
    -7.649_768_960_863_234e1,
    -8.017_344_374_145_12e1,
    -8.384_919_787_426_993e1,
    -8.752_495_200_708_863e1,
    -9.120_070_613_990_733e1,
    -9.487_646_027_272_602e1,
    -9.855_221_440_554_472e1,
    -1.022_279_685_383_634e2,
    -1.059_037_226_711_821e2,
    -1.095_794_768_040_007_8e2,
    -1.132_552_309_368_194_7e2,
    -1.169_309_850_696_381_7e2,
    -1.206_067_392_024_568_5e2,
    -1.242_824_933_352_755_5e2,
    -1.279_582_474_680_942_4e2,
    -1.316_340_016_009_129_4e2,
    -1.353_097_557_337_316_3e2,
    -1.389_855_098_665_503e2,
    -1.426_612_639_993_69e2,
    -1.463_370_181_321_877e2,
    -1.500_127_722_650_064e2,
    -1.536_885_263_978_251e2,
    -1.573_642_805_306_437_5e2,
    -1.610_400_346_634_624_5e2,
    -1.647_157_887_962_811_5e2,
    -1.683_915_429_290_998_4e2,
    -1.720_672_970_619_185_4e2,
    -1.757_430_511_947_372_3e2,
    -1.794_188_053_275_559e2,
    -1.830_945_594_603_746e2,
];

/// Log of the absolute value of the expansion coefficients for Euler-Maclaurin summation formula.
///
/// Unlike in xsf, the sign of B2n/(2n)! (negative for even n) is not a term pi*i of the log,
/// whose rounding would give the terms a spurious imaginary part (wrong near the real axis).
pub(crate) fn zeta_em_log_abs_coeff(n: usize) -> f64 {
    if n < 50 {
        ZETA_EM_LOG_ABS_COEFF_LOOKUP[n]
    } else {
        /* Asymptotic formula
         * Uses https://dlmf.nist.gov/24.11#E1 to approximate B_{2n} and
         * Stirling's approximation for (2n)!.
         */
        LN_2 - 2.0 * n as f64 * LN_TAU
    }
}

/// Compute riemann_zeta for complex input z using the Euler-Maclaurin formula.
/// Computation of individual terms in expansion are logarithmized to avoid
/// overflow. TODO: only logarithmize when necessary.
fn zeta_euler_maclaurin(z: C64) -> C64 {
    if z == C64::ONE {
        /* Return NaN at pole since value depends on how z approaches 1.0. */
        return C64::NAN;
    }
    let n = (z.im.abs() / 4.0).max(50.0);
    if n >= usize::MAX as f64 {
        // Unlike in xsf, NaN if the number of terms doesn't fit in a `size_t` (UB in C++)
        return C64::NAN;
    }
    let n = n as usize;
    let m = n;
    let mut result = C64::ZERO;
    for i in 1..n {
        let term = rpow(i as f64, -z);
        result += term;
        // When z.real() > 1, series converges and we can consider early termination
        if z.re > 1.0 && term.norm() / result.norm() <= f64::EPSILON {
            return result;
        }
    }
    let big_n = n as f64;
    let b = rpow(big_n, -z);
    // Unlike in xsf, b n is divided by z - 1, as n / (z - 1) overflows near z = 1, and this pole
    // term is added after the tail: near z = 1 it dwarfs the real part, which would then end the
    // tail too early.
    let pole = b * big_n / (z - 1.0);
    result += 0.5 * b;
    /* The terms of the Euler-Maclaurin
     * expansion below are T(k, n) = B2k/(2k)! * n^(1 - z - 2k) * z(z+1)...(z+2k-2).
     * We work with logarithms to avoid overflow in all cases at the expense of
     * some accuracy. At the start of iteration k:
     *     log_poch will equal log(z(z+1)...(z+2k-2))
     *     log_factor will equal log(n^(1 - z - 2k))
     * These are updated one extra time after the loop completes for use in the
     * Euler-Maclaurin error estimate.
     */
    let mut log_poch = z.ln();
    let mut log_factor = -(z + 1.0) * big_n.ln();
    for k in 1..=m {
        let term = neg_if_odd(k + 1, (zeta_em_log_abs_coeff(k) + log_factor + log_poch).exp());
        result += term;
        if term.norm() / result.norm() <= f64::EPSILON {
            return result + pole;
        }
        log_poch += (z + (2 * k - 1) as f64).ln() + (z + (2 * k) as f64).ln();
        log_factor -= 2.0 * big_n.ln();
    }
    result += pole;
    /* Euler-maclaurin absolute error estimate.
     * The error is bounded above by |(z + 2m + 1)/(z.real + 2m + 1) * T(m+1, n)|
     * See https://en.wikipedia.org/wiki/Riemann_zeta_function#Numerical_algorithms
     */
    let mut error = (zeta_em_log_abs_coeff(m + 1) + log_factor + log_poch)
        .exp()
        .norm();
    error *= ((z + 2.0 * m as f64 + 1.0) / (z.re + 2.0 * m as f64 + 1.0)).norm();
    // convert to relative error estimate
    error /= result.norm();
    if error > 1e-1 {
        /* If error estimate predicts we don't even get 1 digit of precision, return NaN
         * and signal no result */
        return C64::NAN;
    }
    result
}

/// Lookup table of coefficients for Algorithm 2 from Borwein 1995
/// Borwein, Peter B.. "An efficient algorithm for the Riemann zeta function." (1995).
///
/// Stores coefficients as dk / dn, where dn is the final coefficient.
///
/// Generated with the Python script:
///
/// ```python
/// import numpy as np
/// import math
/// from mpmath import mp
///
/// mp.dps = 1000
/// n = 50
///
/// coeffs = []
/// S = mp.zero
/// for i in range(n + 1):
///     num = math.factorial(n + i - 1) * 4**i
///     den = math.factorial(n - i) * math.factorial(2*i)
///     S += mp.mpf(num) / mp.mpf(den)
///     coeffs.append(S*n)
///
/// dn = coeffs[-1]
/// coeffs = [float(dk/dn) for dk in coeffs[:-1]]
/// coeffs = np.asarray(coeffs)
/// ```
pub(crate) const ZETA_BORWEIN_COEFF: [f64; 50] = [
    1.055_507_836_138_287_8e-38,
    5.278_594_688_527_578e-35,
    4.401_468_732_204_496_3e-32,
    1.467_453_546_497_519e-29,
    2.617_862_196_688_831e-27,
    2.900_097_799_958_025e-25,
    2.184_440_361_492_933e-23,
    1.189_097_731_291_329_6e-21,
    4.887_139_616_687_227_6e-20,
    1.567_225_369_880_273_4e-18,
    4.022_931_234_264_572e-17,
    8.435_973_533_351_745e-16,
    1.469_296_379_914_116e-14,
    2.154_874_705_457_190_2e-13,
    2.691_953_053_753_512_4e-12,
    2.892_540_916_276_848_4e-11,
    2.695_750_569_369_985_6e-10,
    2.194_772_239_130_839e-9,
    1.570_782_293_700_57e-8,
    9.936_187_220_749_133e-8,
    5.581_721_578_217_702e-7,
    2.796_271_112_037_765e-6,
    1.253_886_254_275_813e-5,
    5.049_261_002_939_051e-5,
    1.831_288_445_970_366_6e-4,
    5.997_690_328_552_426e-4,
    1.778_050_108_246_096_8e-3,
    4.781_802_283_665_968e-3,
    1.169_043_228_713_167_1e-2,
    2.603_430_292_953_596_4e-2,
    5.292_298_247_275_485_6e-2,
    9.842_471_411_648_858e-2,
    1.678_961_079_654_034_4e-1,
    2.635_042_919_476_862_6e-1,
    3.819_442_810_600_665e-1,
    5.137_731_385_068_898e-1,
    6.452_925_385_418_66e-1,
    7.625_449_322_050_362e-1,
    8.556_063_057_019_102e-1,
    9.210_560_628_865_25e-1,
    9.616_100_580_028_147e-1,
    9.835_905_431_606_953e-1,
    9.939_187_229_336_753e-1,
    9.980_782_525_166_648e-1,
    9.994_930_141_459_889e-1,
    9.998_914_788_445_85e-1,
    9.999_819_091_990_203e-1,
    9.999_977_981_288_319e-1,
    9.999_998_260_580_315e-1,
    9.999_999_933_099_243e-1,
];

/// Compute riemann_zeta for complex input z using Algorithm 2 from Borwein 1995.
///
/// `eta_factor` is `1 - 2^(1 - z)`.
fn zeta_borwein(z: C64, eta_factor: C64) -> C64 {
    let mut result = C64::ZERO;
    // Sum in reverse order because smaller terms come later.
    for k in (0..50_i32).rev() {
        let sign = neg_one_pow(k);
        let den = rpow(f64::from(k + 1), z);
        let term = sign * (ZETA_BORWEIN_COEFF[k as usize] - 1.0) / den;
        result += term;
    }
    -result / eta_factor
}

/// Taylor coefficients `c_2k`, up to `k = 29`, of the even entire function
/// `F(p) = (exp(pi i (p^2/2 + 3/8)) - i sqrt(2) cos(pi p/2)) / (2 cos(pi p))` of the
/// Riemann-Siegel correction.
///
/// Generated with the python-flint script
///
/// ```python
/// from flint import acb, acb_series, arb, ctx
///
/// ctx.prec, ctx.cap = 256, 60
/// z, i = acb_series([0, 1]), acb(0, 1)
/// F = ((i * arb.pi() * (z * z / 2 + acb(3) / 8)).exp() - i * arb(2).sqrt() * (z / 2).cos_pi()) / (
///     2 * z.cos_pi()
/// )
/// coeffs = [complex(c) for c in F.coeffs()[::2]]
/// ```
const RS_F_COEFFS: [C64; 30] = [
    c64(0.191_341_716_182_544_9, -0.245_167_014_930_904_15),
    c64(0.218_620_234_038_760_21, -0.036_933_834_884_962_956),
    c64(0.066_188_287_740_171_76, 0.063_534_393_856_146_02),
    c64(-0.006_802_513_023_837_094, 0.027_223_912_663_570_066),
    c64(-0.006_783_810_985_051_790_5, 0.001_385_760_877_106_652),
    c64(-0.000_811_862_661_572_232_7, -0.001_189_449_446_101_378),
    c64(0.000_148_526_768_666_898_45, -0.000_212_698_201_928_933_23),
    c64(3.971_650_439_760_735e-5, 1.117_132_740_199_015_1e-5),
    c64(2.327_806_230_725_225_2e-7, 5.872_858_398_652_07e-6),
    c64(-7.163_625_815_477_553e-7, 2.498_212_552_923_518e-7),
    c64(-5.177_423_556_156_473e-8, -7.308_700_305_101_552e-8),
    c64(6.178_963_541_930_869e-9, -7.536_791_448_164_02e-9),
    c64(8.940_541_928_977_453e-10, 4.104_425_797_331_228_4e-10),
    c64(-1.695_707_194_963_518e-11, 9.106_559_550_294_084e-11),
    c64(-8.163_316_951_282_953e-12, 4.348_099_095_249_618_7e-13),
    c64(-1.892_554_659_270_610_3e-13, -6.520_913_261_540_13e-13),
    c64(4.663_711_629_600_862_5e-14, -2.574_698_839_194_822e-14),
    c64(2.610_921_507_989_068_5e-15, 2.978_335_196_086_287_4e-15),
    c64(-1.675_336_536_372_132e-16, 2.241_756_964_196_517e-16),
    c64(-1.706_213_261_405_863_2e-17, -7.993_661_378_773_457e-18),
    c64(2.875_601_670_716_199_6e-19, -1.176_894_351_646_754_5e-18),
    c64(7.447_650_681_605_753e-20, 3.424_141_569_957_982e-21),
    c64(6.282_686_358_510_708e-22, 4.354_432_465_678_006e-21),
    c64(-2.360_647_625_071_713e-22, 8.042_677_010_875_067e-23),
    c64(-6.634_534_681_519_81e-24, -1.187_404_814_328_495e-23),
    c64(5.526_719_997_560_709e-25, -4.533_873_522_499_421e-25),
    c64(2.749_823_188_763_732_5e-26, 2.362_213_241_963_689_5e-26),
    c64(-9.115_688_251_159_012e-28, 1.524_413_235_942_887e-27),
    c64(-7.844_701_868_860_44e-29, -3.053_767_696_325_618_7e-29),
    c64(7.919_817_544_119_006e-31, -3.781_590_707_554_057_6e-30),
];

/// Number of terms `C_k / a^k` of the Riemann-Siegel correction
const RS_TERMS: usize = 10;

/// Number of derivatives `F^(m)`, `m <= 3 (RS_TERMS - 1)`, in the Riemann-Siegel correction
const RS_DERIVATIVES: usize = 3 * RS_TERMS - 2;

/// Smallest `a = sqrt(|Im z| / (2 pi))` for the Riemann-Siegel formula. The cutoff is empirical:
/// on a grid of `|p| <= 1` and the dispatched `Re z`, the first omitted correction terms, weighted
/// as `a^(-Re z - 10) (|C_10(Re z, p)| + |C_10(1 - Re z, p)|)`, stay below eps.
const RS_MIN_A: f64 = 10.0;

/// Smallest `|Im z|` for the Riemann-Siegel formula
const RS_MIN_IM: f64 = TAU * RS_MIN_A * RS_MIN_A;

/// Largest `|Im z|` with `0 <= Re z < 2.5` for which zeta is computed (NaN above)
const MAX_IM: f64 = 1e9;

/// Cost of a Dirichlet term (a power, a double-double logarithm and a sine and cosine) in steps
/// of `RS_CORRECTION_TERMS`. Calibrated by timing at large `|Im z|`; at small `|Im z|` the
/// Dirichlet sum stays cheaper somewhat beyond the resulting cutoff.
const DIRICHLET_TERM_STEPS: usize = 16;

/// Cost of the Riemann-Siegel correction in Dirichlet terms, counting `2 RS_F_COEFFS.len()` steps
/// for each of its `RS_DERIVATIVES` derivatives of `F`.
const RS_CORRECTION_TERMS: u32 =
    (RS_DERIVATIVES * 2 * RS_F_COEFFS.len() / DIRICHLET_TERM_STEPS) as u32;

/// `sum_k C_k(sigma, p) / a^k` of the Riemann-Siegel formula, with
/// `C_k(sigma, p) = sum_l d_kl(sigma) F^(3k - 2l)(p) / (pi^(2k - l) (2i)^l)`, given the derivatives
/// `fp[m] = F^(m)(p)`.
fn rs_correction(sigma: f64, a: f64, fp: &[C64; RS_DERIVATIVES]) -> C64 {
    // Row k of d_kl(σ) by the recurrence of mpmath's `Rzeta_simul`, with d_kl at d[l + 2] so
    // that d_k,-2 = d_k,-1 = 0
    let mut d = [0.0; 3 * RS_TERMS / 2 + 3];
    d[2] = 1.0;
    let mut sum = fp[0];
    let mut scale = 1.0;
    for k in 1..RS_TERMS {
        let prev = d;
        // 1 / (a^k π^(2k - l) (2i)^l) = (π^2 a)^-k (-i π / 2)^l
        scale /= PI * PI * a;
        let mut g = C64::from(scale);
        for l in 0..=3 * k / 2 {
            let m = 3 * k - 2 * l;
            d[l + 2] = if m == 0 {
                -(0..l)
                    .map(|r| {
                        let j = l - r;
                        neg_if_odd(j, d[r + 2])
                            * ((j + 1)..=2 * j).map(|i| i as f64).product::<f64>()
                    })
                    .sum::<f64>()
            } else {
                let m = m as f64;
                -(m + 1.0) * prev[l]
                    + prev[l + 2] / (4.0 * m)
                    + (1.0 - 2.0 * sigma) / (2.0 * m) * prev[l + 1]
            };
            sum += d[l + 2] * g * fp[m];
            g *= c64(0.0, -FRAC_PI_2);
        }
    }
    sum
}

/// `sum_{n <= n_max} n^-z` and `sum_{n <= n_max} n^(z - 1)`, compensated and from the smallest
/// terms.
fn dirichlet_sums(z: C64, n_max: u32) -> (C64, C64) {
    let (sigma, t) = (z.re, z.im);
    let (mut x, mut y) = (C64::ZERO, C64::ZERO);
    let (mut x_comp, mut y_comp) = (C64::ZERO, C64::ZERO);
    for n in (1..=n_max).rev().map(f64::from) {
        let w = n.powf(-sigma);
        // The f64 phase t ln(n) is off by about eps t ln(n), which this and the smaller terms
        // weigh by at most n^-σ (1 + n / (σ - 1)), so it is computed in double-double
        // where that exceeds ε. For σ ≥ 1/2, the terms of the second sum weigh no more in
        // the Riemann-Siegel formula.
        let (sin, cos) = if sigma <= 1.0 || t * n.ln() * w * (1.0 + n / (sigma - 1.0)) > 1.0 {
            (Dd::new(n).log() * t).sin_cos()
        } else {
            (t * n.ln()).sin_cos()
        };
        kahan_step(&mut x, &mut x_comp, w * c64(cos, -sin));
        kahan_step(&mut y, &mut y_comp, c64(cos, sin) / (n * w));
    }
    (x, y)
}

/// `(a, N, p)` with `a = sqrt(t / (2 pi))`, `N = floor(a)` and `p = 1 - 2 (a - N)`
fn rs_split(t: f64) -> (f64, u32, f64) {
    // a in double-double, as the error eps a of p is not relative
    let a = (Dd::FRAC_2_PI.mul_pwr2(0.25) * t).sqrt();
    let n = a.hi as u32;
    (a.hi, n, (1.0 - (a - f64::from(n)).mul_pwr2(2.0)).hi)
}

/// The derivatives `F^(m)(p)`, where `F(p) = sum_k RS_F_COEFFS[k] p^(2k)`
fn rs_derivatives(p: f64) -> [C64; RS_DERIVATIVES] {
    let q = p * p;
    let mut coeffs = RS_F_COEFFS;
    let mut fp = [C64::ZERO; RS_DERIVATIVES];
    for (m, f) in fp.iter_mut().enumerate() {
        let even = coeffs[m.div_ceil(2)..]
            .iter()
            .rev()
            .fold(C64::ZERO, |acc, &c| acc * q + c);
        *f = if m % 2 == 0 { even } else { p * even };
        for (k, c) in coeffs.iter_mut().enumerate().skip(m.div_ceil(2)) {
            *c *= (2 * k) as f64 - m as f64;
        }
    }
    fp
}

/// `(N, c)` such that `R(1/2 + it) = sum_{n <= N} n^(-1/2 - it) + exp(-i phi) c` in the
/// Riemann-Siegel formula of [`zeta_riemann_siegel`]
pub(crate) fn rs_critical_line(t: f64) -> (u32, C64) {
    let (a, n_max, p) = rs_split(t);
    let sum = rs_correction(0.5, a, &rs_derivatives(p));
    (n_max, neg_one_pow(n_max - 1) / a.sqrt() * sum)
}

/// Compute riemann_zeta for complex z with `|Im z| >= RS_MIN_IM` by the Riemann-Siegel
/// formula of Arias de Reyna (2011, Math. Comp. 80, 995-1009), as in mpmath's `rszeta`, or by
/// the Dirichlet series where that needs fewer terms.
///
/// For `s = sigma + i t`, `a = sqrt(t / (2 pi))`, `N = floor(a)` and `p = 1 - 2 (a - N)`,
/// `zeta(s) = R(s) + chi(s) conj(R(1 - conj(s)))`, with
/// `chi(s) = exp(-2i theta(t + i(1/2 - sigma)))` and
/// `R(s) = sum_{n <= N} n^-s + (-1)^(N-1) U a^-sigma sum_k C_k(sigma, p) / a^k`. Here
/// `U = exp(-i phi)`, and `phi = t ln(a) - t/2 - pi/8` is theta(t) without its O(1/t) terms.
fn zeta_riemann_siegel(z: C64) -> C64 {
    if z.im < 0.0 {
        return zeta_riemann_siegel(z.conj()).conj();
    }
    let (sigma, t) = (z.re, z.im);
    let (a, n_max, p) = rs_split(t);

    // The Dirichlet series is cheaper than the two sums below and the correction where its tail
    // after m terms, below m^(1 - σ) / (σ - 1), is below ε for some m ≤ N + the cost
    // of the correction.
    if sigma > 1.0 {
        let m = ((sigma - 1.0) * f64::EPSILON)
            .powf(-1.0 / (sigma - 1.0))
            .ceil();
        if m <= f64::from(n_max + RS_CORRECTION_TERMS) {
            return dirichlet_sums(z, m as u32).0;
        }
    }

    let (x, y) = dirichlet_sums(z, n_max);
    // phi in double-double, as its f64 rounding error grows like eps t ln(t)
    let phi = (Dd::new(t).log().mul_pwr2(0.5) - Dd::LN_SQRT_TAU - 0.5) * t - FRAC_PI_8;
    let (sin, cos) = (-phi).sin_cos();
    let u = c64(cos, sin);

    let fp = rs_derivatives(p);
    let cx = rs_correction(sigma, a, &fp);
    let cy = rs_correction(1.0 - sigma, a, &fp).conj();

    // χ(s) = u^2 exp(-2i δ), with δ = θ(t + i(1/2 - σ)) - φ from the Stirling
    // series of θ (DLMF 5.11.1), whose next term 31 / (80640 t^5) is below ε / 50.
    let beta = sigma - 0.5;
    let w = c64(t, -beta);
    let delta = 0.5 * (w * clog1p(c64(0.0, -beta / t)) - C64::I * beta * (2.0 * a.ln() - 1.0))
        + (1.0 / 48.0 + 7.0 / (5760.0 * w * w)) / w;
    let e = (-2.0 * C64::I * delta).exp();
    let sign = neg_one_pow(n_max - 1);
    x + sign * u * a.powf(-sigma) * cx + u * e * (u * y + sign * a.powf(sigma - 1.0) * cy)
}

/// Smallest `|1 - 2^(1 - z)|` for the Borwein sum: dividing by it at most doubles the
/// absolute error of the eta sum.
const ETA_FACTOR_MIN: f64 = 0.5;

/// Compute riemann zeta for complex z and real part >= 0
fn zeta_right_halfplane(z: C64) -> C64 {
    if z == C64::ONE {
        return C64::NAN;
    }
    // Unlike in xsf, Euler-Maclaurin is used for |Im z| > 30 instead of 50: the error of the
    // 50-term Borwein sum grows like exp(π |Im z| / 2) / (3 + √8)^50 (2e-7 at 1/2 + 48i).
    if z.re < 50.0 && z.im.abs() > 30.0 {
        if z.re >= 0.0 && z.re < 2.5 && z.im.abs() > MAX_IM {
            /* Euler-MacLaurin summation starts to take an unreasonable amount of time in this
             * region, so just give up and return NaN instead. */
            return C64::NAN;
        }
        // Unlike in xsf, the Riemann-Siegel formula (or a shorter Dirichlet sum) is used up to
        // |Im z| = MAX_IM, as the phase errors of Euler-Maclaurin grow with |Im z|.
        if (RS_MIN_IM..=MAX_IM).contains(&z.im.abs()) {
            return zeta_riemann_siegel(z);
        }
        return zeta_euler_maclaurin(z);
    }
    // Unlike in xsf, Euler-Maclaurin is also used near the zeros 1 + 2π i k / ln(2) of
    // eta_factor: the Borwein sum gives η(z) = eta_factor ζ(z), and the division
    // amplifies its rounding error by 1 / |eta_factor|.
    let eta_factor = 1.0 - rpow(2.0, 1.0 - z);
    if eta_factor.norm() < ETA_FACTOR_MIN {
        return zeta_euler_maclaurin(z);
    }
    zeta_borwein(z, eta_factor)
}

/// exp(pi*z) for complex z.
fn exppi(z: C64) -> C64 {
    let x = z.re;
    let y = z.im;
    let factor1 = c64(crate::cospi(y), crate::sinpi(y));
    let factor2 = (PI * x).exp();
    factor1 * factor2
}

/// log(sinpi(z)) using sin(z) = (exp(i*pi*z) - exp(-i*pi*z)) / 2i
///
/// No attempt is made to choose any particular branch of the logarithm.
/// This is an internal function and the intent is that this that the
/// result of log(sinpi(z)) will be added to other terms, and the sum
/// will then be exponentiated, making the choice of a specific branch
/// unnecessary.
fn logsinpi(z: C64) -> C64 {
    let result = z.sinpi().ln();
    // If it doesn't overflow, just do the regular calculation.
    //
    // NOTE: as in xsf, the condition is `!isfinite(result.imag())`, which only holds for a NaN
    // angle, so in effect the factored form below is always used.
    if result.re.is_finite() && !result.im.is_finite() {
        return result;
    }
    /* Otherwise factor before taking log. This is where we may end up
     * taking a branch other than the principal branch. */
    /* Calculating log((exp(i*pi*z) - exp(-i*pi*z)) / 2i). Factor out term
     * with larger magnitude before taking log. */
    if z.im > 0.0 {
        /* if z.imag() > 0 then, exp(-i*pi*z) has greatest magnitude. Factor it
         * out to get:
         * log(exp(-i*pi*z)*((exp(2*i*pi*z) - 1.0)/(2i)) =
         * log(exp(-i*pi*z)) + log((exp(2*i*pi*z) - 1.0)/(2i)) =
         * -i*pi*z + log((exp(2*i*pi*z) - 1.0)/(2i)) */
        return -C64::I * PI * z + ((exppi(2.0 * z * C64::I) - 1.0) / (2.0 * C64::I)).ln();
    }
    /* if z.imag() < 0 then, exp(i*pi*z) has greatest magnitude. Factor similarly
     * to above */
    C64::I * PI * z + ((1.0 - exppi(-2.0 * z * C64::I)) / (2.0 * C64::I)).ln()
}

/// Logarithm of the leading factor in the zeta reflection formula (DLMF 25.4.2):
/// zeta(z) = 2^z * pi^(z-1) * sin(pi*z/2) * gamma(1 - z) * zeta(1 - z)
/// TODO: Complexify the cephes zeta_reflection implementation, which uses
/// the lanczos approximation for the gamma function.
fn zeta_reflection_log_factor(z: C64) -> C64 {
    let t1 = z * LN_2;
    let t2 = (z - 1.0) * LN_PI;
    let t3 = logsinpi(z / 2.0);
    let t4 = cloggamma(1.0 - z);
    // Unlike in xsf, return the logarithm so the reflected zeta value can be
    // included before exponentiation.
    t1 + t2 + t3 + t4
}

/// Height at which `exp(-pi * |Im z|)` reaches `1/2`.
const REFLECTION_HEIGHT: f64 = LN_2 / PI;

fn zeta_reflection(z: C64) -> C64 {
    let w = 1.0 - z;
    let sine_power = 2.0 * rpow(TAU, z - 1.0) * (z / 2.0).sinpi();
    let mut factor = sine_power * cgamma(w);
    // At small arguments, lifting a normal height can lose the sign of a cancelling phase.
    let underflow = if w.re < LGAM_STIRLING_MIN && z.im.abs() >= f64::MIN_POSITIVE {
        DENORM_MIN
    } else {
        f64::MIN_POSITIVE
    };
    // Unlike in xsf, scale on Gamma overflow with finite sine power, or on sine-power
    // underflow near the real axis.
    let tiny = sine_power.min_component_abs() < underflow;
    if (!factor.is_finite() && sine_power.is_finite()) || (z.im.abs() < REFLECTION_HEIGHT && tiny) {
        return zeta_reflection_scaled(z);
    }
    let result = zeta_right_halfplane(w);
    if !factor.is_finite() {
        let log_factor = zeta_reflection_log_factor(z);
        factor = log_factor.exp();
        if !factor.is_finite() && result != C64::ONE {
            let product = factor * result;
            if product.is_nan() {
                // Unlike in xsf, combine both factors before exponentiating if the
                // overflowing product produces a NaN.
                return (log_factor + result.ln()).exp();
            }
            return product;
        }
    }
    // An exact unit result leaves the factor as is, preserving infinities in its components.
    if result == C64::ONE {
        factor
    } else {
        factor * result
    }
}

/// Cosine and sine of a phase in quarter turns, with exact zeros on the axes.
pub(crate) fn reflection_cos_sin(turns: Dd) -> (Dd, Dd) {
    let n = turns.hi.round();
    Quadrant::from_index((n % 4.0) as i64 as u64).cos_sin_dd((turns - n) * Dd::FRAC_PI_2)
}

/// Real and imaginary parts of `log(2 Gamma(w) / (2 pi)^w)` for `w = 1 - z`.
pub(crate) fn reflection_scale_phase(z: C64) -> (Dd, Dd) {
    let w = 1.0 - z;
    if w.norm() < LGAM_STIRLING_MIN {
        let g = cloggamma(w);
        return (Dd::new(z.re.mul_add(LN_TAU, g.re) - LN_PI), Dd::new(z.im.mul_add(LN_TAU, g.im)));
    }
    let x = 1.0 - Dd::new(z.re);
    let r = w.im / x;
    let norm_sq = r * r + 1.0;
    let log_r_tau = ln_dd(x) + 0.5 * ln_dd(norm_sq) - 2.0 * Dd::LN_SQRT_TAU;
    let arg = r.atan2(Dd::ONE);
    let inv = 1.0 / w;
    let inv_sq = inv * inv;
    let tail = inv * inv_sq * inv_sq.evalpoly(&STIRLING_COEFFS[..STIRLING_COEFFS.len() - 1]);
    // Keep 1/(12w) in double-double for exponent rounding.
    let leading = (1.0 / x) / (norm_sq * 12.0);
    let scale = x * (log_r_tau - 1.0) - w.im * arg - 0.5 * log_r_tau + Dd::LN_2 + leading + tail.re;
    let phase = w.im * log_r_tau + x * (arg - r) - 0.5 * arg - r * leading + tail.im;
    (scale, phase)
}

/// Lift tiny heights before rotating so the quadratic term at a zero stays normal.
pub(crate) fn lift_height(z: C64) -> (C64, i32) {
    let lift = ((f64::MIN_EXP - 1) / 4 - frexp_f64(z.im).1).max(0);
    (c64(z.re, ldexp_f64(z.im, lift)), lift)
}

/// Lift tiny heights before rotating, then restore each component's exponent.
pub(crate) fn zeta_reflection_scaled(z: C64) -> C64 {
    let (z, lift) = lift_height(z);
    let (scale, phase) = reflection_scale_phase(z);
    let (cos, sin) = reflection_cos_sin(Dd::new(z.re));
    let b = Dd::FRAC_PI_2 * z.im;
    let (ch, sh, scale) = if z.im.abs() < REFLECTION_HEIGHT {
        let square = b * b;
        (trig_series(square, 0), b * trig_series(square, 1), scale)
    } else {
        // Factor exp(|b|)/2 out of cosh and sinh beyond the cancellation region.
        let e = (-2.0 * b.abs()).exp();
        (e + 1.0, (1.0 - e) * z.im.signum(), scale + (b.abs() - Dd::LN_2))
    };
    // The rotation can cancel to less than one ulp of either product.
    let (c, s) = reflection_cos_sin(phase * Dd::FRAC_2_PI);
    let (re, im) = (sin * ch, cos * sh);
    let (re, im) = (c * re - s * im, c * im + s * re);
    let w = 1.0 - z;
    // Sum ζ(w) - 1 until the integral bound on the tail is below ε * 2^-Re(w).
    let delta = if w.re >= LGAM_STIRLING_MIN {
        let n = (2.0 * f64::EPSILON.powf(-1.0 / (w.re - 1.0))).ceil() as u32;
        (2..=n)
            .rev()
            .fold(C64::ZERO, |sum, k| sum + rpow(f64::from(k), -w))
    } else {
        zeta_right_halfplane(w) - 1.0
    };
    // Beyond the exponent range of ldexp, every nonzero component overflows even after lifting.
    let (exponent, mantissa) = if scale.hi < I32_MAX * LN_2 {
        let exponent = (scale.hi / LN_2).round();
        (exponent as i32, (scale - Dd::LN_2 * exponent).exp())
    } else {
        (i32::MAX, Dd::ONE)
    };
    let component = |value: Dd, lift| {
        let value = value * mantissa;
        let e = exponent - lift;
        let scaled = ldexp_f64(value.hi, e);
        if value.hi != 0.0 && scaled.abs() <= f64::MIN_POSITIVE {
            value.ldexp(e - MIN_SUBNORMAL_EXP).round_subnormal_units()
        } else {
            scaled
        }
    };
    // At an exact trivial zero the real part is quadratic in the lifted height.
    let real_lift = if sin == 0.0 { 2 * lift } else { 0 };
    c64(
        component(re + (re * delta.re - im * delta.im), real_lift),
        component(im + (im * delta.re + re * delta.im), lift),
    )
}

/// Taylor coefficients of zeta(z) - 1/(z - 1) at z = 0 (DLMF 25.2.4), highest degree first,
/// without the constant term 1/2.
///
/// Generated with mpmath as `[zeta(0, 1, k) / factorial(k) + 1 for k in range(13, 0, -1)]`.
const ZETA_REGULAR_TAYLOR_COEFFS: [f64; 13] = [
    6.539_904_805_891_015e-14,
    -4.092_582_630_415_831e-14,
    -9.406_895_665_666_177e-12,
    1.497_007_594_190_113_8e-10,
    -9.110_164_892_314_166e-10,
    -5.764_675_979_949_394e-9,
    1.686_158_263_892_200_7e-7,
    -1.301_146_013_959_624_2e-6,
    -1.940_896_320_456_038e-6,
    1.207_004_994_288_350_5e-4,
    -7.851_944_770_424_08e-4,
    -3.178_227_954_292_425_5e-3,
    0.081_061_466_795_327_26,
];

fn criemann_zeta(z: C64) -> C64 {
    if z.is_real() {
        c64(crate::xsf::cephes::riemann_zeta(z.re), 0.0)
    } else if z.re >= 0.5 {
        zeta_right_halfplane(z)
    } else if z.norm() < 0.5 {
        // The reflection evaluates zeta(1 - z) next to its pole. Sum the Taylor series instead,
        // with 1/(z - 1) = -1 + z/(z - 1) so that the constant -1/2 is exact.
        -0.5 + z * (1.0 / (z - 1.0) + z.evalpoly(&ZETA_REGULAR_TAYLOR_COEFFS))
    } else {
        zeta_reflection(z)
    }
}

/// x^s with x = u 2^k. The split at 3/4 puts u in [3/4, 3/2), keeping |ln u| below ln 2.
pub(crate) fn hurwitz_power(x: Dd, s: C64) -> C64 {
    let (u, k) = frexp_f64(x.hi);
    let (u, k) = if u < 0.75 { (2.0 * u, k - 1) } else { (u, k) };
    let (h, l) = two_prod(f64::from(k), LN_2);
    let (log, r) = two_sum(h, u.ln());
    let delta = r + l + f64::from(k) * Dd::LN_2.lo + x.lo / x.hi;
    let (a, b) = two_prod(s.im, log);
    let (sin, cos) = a.sin_cos();
    let e = b + s.im * delta;
    c64(cos - e * sin, sin + e * cos).mul_exp(s.re * (log + delta))
}

/// DLMF 25.11.9. The scaled sine is bounded by 1 + exp(-π|Im z|), so the remaining Fourier sum is
/// bounded by that factor times n^Re(z) / -Re(z).
fn hurwitz_fourier(z: C64, q: f64) -> C64 {
    let sh = -(-PI * z.im.abs()).exp_m1();
    let n = (-z.re * f64::EPSILON / (2.0 - sh)).powf(1.0 / z.re).ceil() as u32;
    let (scale, phase) = reflection_scale_phase(z);
    let sum = (1..=n).rev().fold(C64::ZERO, |sum, k| {
        let k = f64::from(k);
        let a = (z.re % 4.0) * 0.5 + 2.0 * (q.fract() * k).fract();
        let sin = c64(sinpi(a) * (2.0 - sh), cospi(a) * sh.copysign(z.im));
        sum + sin * hurwitz_power(Dd::new(k), z - 1.0)
    });
    let (s, c) = phase.sin_cos();
    let l = scale + (Dd::FRAC_PI_2 * z.im.abs() - Dd::LN_2);
    let result = (c64(c, s) * sum).mul_exp(l.hi);
    (1..q.ceil() as u32).fold(result, |a, k| a - hurwitz_power(Dd::new(q) - f64::from(k), -z))
}

/// Taylor-expand the midpoint errors after subtracting the integral and B2 through B8. The weight
/// for even d >= 10 factors from 1/(d+1) + sum over i=1..4 of (2-4^i) B_2i/(2i)! times d falling
/// 2i-1. The leading coefficient is (2-4^4) B8/8! = 127/604800.
fn hurwitz_cells(z: C64, q: f64, j: u32, n: u32, mut sum: C64) -> C64 {
    let tol = f64::EPSILON * z.im.abs().min(1.0) * sum.linf_norm();
    let mut err = C64::ZERO;
    for k in j..n {
        let x = Dd::new(q) + f64::from(k);
        let mut t = hurwitz_power(x, -z);
        let mut previous = 1.0;
        // At degree 160 the envelopes d^4 2^(-d/2) and d^6 2^-d, scaled by the leading weight
        // 127/604800, are both below epsilon.
        for d in (2..=160).step_by(2) {
            let d = f64::from(d);
            t *= (z + (d - 2.0)) * (z + (d - 1.0)) / (4.0 * x.hi * x.hi * d * (d - 1.0));
            if d < 10.0 {
                continue;
            }
            let p = (127.0 * d * d + 538.0) * d * d + 1600.0 * d + 1575.0;
            let w = (d - 2.0) * (d - 4.0) * (d - 6.0) * (d - 8.0) * p / (604800.0 * (d + 1.0));
            // Carry the weight so that an unweighted tiny term cannot underflow first.
            t *= w / previous;
            previous = w;
            kahan_step(&mut sum, &mut err, -t);
            if t.linf_norm() <= tol {
                break;
            }
        }
    }
    sum
}

/// ζ(z,q) - 1/(z-1) for |z-1| <= 1/2 and 0 < q <= 1.
pub(crate) fn hurwitz_regular(z: C64, q: f64) -> C64 {
    hurwitz_zeta::<true>(z, q)
}

fn hurwitz_zeta<const REGULAR: bool>(z: C64, q: f64) -> C64 {
    // Reuse the Riemann work limit |z| <= 1e9 for the linear direct sum.
    if !z.is_finite() || q <= 0.0 || !q.is_finite() || z.norm() > MAX_IM {
        return C64::NAN;
    }
    // Use Fourier when interval errors decay no faster than x^-2.
    if z.re <= -8.0 && q < z.norm() {
        return hurwitz_fourier(z, q);
    }
    // DLMF 2.10.2. Bound the geometric mean of |z+k| by its root mean square even near a zero. Take
    // 2m >= ln(1/eps) so eps^(-1/(2m)) <= e. Add |Im z| up to the 50 tabulated orders. Raise m for
    // Re z < -98 to keep Re z + 2m - 1 >= 1.
    let m = ((-LN_EPSILON + z.im.abs()).min(100.0).max(2.0 - z.re) / 2.0).ceil() as usize;
    let r = (2 * m - 1) as f64;
    let rms = ((z + 0.5 * r).norm_sqr() + r * (r + 2.0) / 12.0).sqrt();
    let log = zeta_em_log_abs_coeff(m) + (r + 1.0) * rms.ln() - ((z.re + r) * f64::EPSILON).ln();
    let strip = z.re > -8.0 && z.re < 0.0 && z.im.abs() < r;
    let start = (log / if strip { r + z.re } else { r }).exp();
    let index = |a: f64| (a + 0.5 - q).ceil() as u32;
    let n = index(start);
    // With center >= sqrt(1/2) the squared Taylor ratio is <= 1/2. For Re z > -2 the Taylor terms
    // decay more slowly, so require center >= 1.
    let center = if z.re <= -2.0 { 0.5_f64.sqrt() } else { 1.0 };
    let first = (z.im.abs() / TAU).max(center - 0.5);
    let y = Dd::new(q) + (f64::from(n) - 0.5);
    let small = !REGULAR && z.norm() * y.hi.ln() < 1.0;
    let j = if strip && !small { index(first) } else { n };
    let x = Dd::new(q) + (f64::from(j) - 0.5);
    // Midpoint Euler-Maclaurin with B_2i(1/2). Evaluate through B8 at x, the rest at y.
    let mut b = C64::ZERO;
    for i in (2..=m).rev() {
        let d = (2 * i) as f64;
        let h = if i <= 4 { x.hi } else { y.hi };
        b += neg_if_odd(i, (1.0 - ldexp_f64(2.0, -(d as i32))) * zeta_em_log_abs_coeff(i).exp());
        b *= ((z + (d - 3.0)) / h) * ((z + (d - 2.0)) / h);
        if i == 5 && j < n {
            b *= hurwitz_power(y / x, -z - 7.0);
        }
    }
    b -= 1.0 / 24.0;
    // While the linear term |z ln y| is smaller than the constant in exp(-z ln y), factor out y^-z
    // and combine the constants at z=0: n - y = 1/2 - q. Only k=0 can overflow the ratio y/(q+k).
    if small {
        let mut sum = z / (z - 1.0) * y.hi + b * z / y.hi;
        let mut err = C64::ZERO;
        for k in (0..n).rev() {
            let log = if k == 0 {
                y.hi.ln() - q.ln()
            } else {
                ((f64::from(n - k) - 0.5) / (q + f64::from(k))).ln_1p()
            };
            kahan_step(&mut sum, &mut err, cexpm1(z * log));
        }
        return hurwitz_power(y, -z) * (sum + (0.5 - q));
    }
    let p = hurwitz_power(x, c64(0.0, -z.im));
    let correction = p * (b * z / x.hi) / x.hi;
    let log = x.hi.ln() + x.lo / x.hi;
    let scale = (1.0 - z.re) * log;
    let sum = if REGULAR {
        // Expand (x^(1-z)-1)/(z-1) at zero. Here m = 19 gives x < 11, so |(1-z) ln x| <= (ln 11)/2
        // and the exprel tail is below epsilon.
        let u = (C64::ONE - z) * log;
        let integral = (2..=22)
            .rev()
            .fold(C64::ONE, |v, j| 1.0 + u * v / f64::from(j));
        correction.mul_exp(scale) - log * integral
    } else {
        (p / (z - 1.0) + correction).mul_exp(scale)
    };
    let sum = hurwitz_cells(z, q, j, n, sum);
    (0..j)
        .rev()
        .fold(sum, |a, k| a + hurwitz_power(Dd::new(q) + f64::from(k), -z))
}

pub trait ZetaArg: crate::sealed::Sealed {
    fn riemann_zeta(self) -> Self;
    fn zeta(self, q: f64) -> Self;
}

impl ZetaArg for f64 {
    #[inline]
    fn riemann_zeta(self) -> Self {
        crate::xsf::cephes::riemann_zeta(self)
    }

    #[inline]
    fn zeta(self, q: f64) -> Self {
        if q == 1.0 {
            return self.riemann_zeta();
        }
        crate::xsf::cephes::zeta(self, q)
    }
}

impl ZetaArg for num_complex::Complex<f64> {
    #[inline]
    fn riemann_zeta(self) -> Self {
        self.via(criemann_zeta)
    }

    #[inline]
    fn zeta(self, q: f64) -> Self {
        if q == 1.0 {
            return self.riemann_zeta();
        }
        if self.im == 0.0 {
            num_complex::Complex::new(self.re.zeta(q), 0.0)
        } else {
            // Unlike in xsf, continue the Hurwitz zeta for positive q.
            self.via(|z| hurwitz_zeta::<false>(z, q))
        }
    }
}

/// Riemann zeta function $\zeta(z)$ for real or complex $z$
///
/// Corresponds to [`scipy.special.zeta(z)`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.zeta.html
///
/// # Definition
///
/// $$
/// \zeta(z) = \sum_{k=1}^\infty k^{-z}
/// $$
///
/// for $\Re z > 1$, and by analytic continuation elsewhere [^DLMF].
///
/// # See also
/// - [`zeta`]: Hurwitz zeta function $\zeta(z, q)$
/// - [`zetac`]: Riemann zeta function minus one, $\zeta(x) - 1$
/// - [`dirichlet_eta`]: Dirichlet eta function $\eta(s)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/25.2.E1>.
#[must_use]
#[inline]
pub fn riemann_zeta<T: ZetaArg>(z: T) -> T {
    z.riemann_zeta()
}

/// Hurwitz zeta function $\zeta(z, q)$ for real or complex $z$
///
/// Corresponds to [`scipy.special.zeta(z, q)`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.zeta.html
///
/// # Definition
///
/// $$
/// \zeta(z, q) = \sum_{k=0}^\infty (k + q)^{-z}
/// $$
///
/// for $\Re z > 1$ and $q \ne 0, -1, -2, \ldots$ [^DLMF], and by analytic continuation for nonreal
/// $z$ with $\Re z \le 1$.
///
/// - At $q = 1$, returns the Riemann zeta function $\zeta(z)$, also for real $z < 1$.
/// - For real $z$ and $q \ne 1$, returns `NaN` if $z < 1$, or if $z$ and $q$ are both nonintegers
///   and $q < 0$.
/// - For nonreal $z$ and $q \ne 1$, returns `NaN` if $q \le 0$ or either argument is nonfinite.
///
/// # See also
/// - [`riemann_zeta`]: Riemann zeta function $\zeta(z)$
/// - [`zetac`]: Riemann zeta function minus one, $\zeta(x) - 1$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/25.11.E1>.
#[doc(alias = "hurwitz_zeta")]
#[must_use]
#[inline]
pub fn zeta<T: ZetaArg>(z: T, q: f64) -> T {
    z.zeta(q)
}

/// Riemann zeta function minus one, $\zeta(x) - 1$
///
/// Corresponds to [`scipy.special.zetac`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.zetac.html
///
/// # Definition
///
/// $$
/// \zeta(x) - 1 = \sum_{k=2}^\infty k^{-x}
/// $$
///
/// for real $x > 1$, and by analytic continuation elsewhere [^DLMF].
///
/// # See also
/// - [`riemann_zeta`]: Riemann zeta function $\zeta(z)$
/// - [`zeta`]: Hurwitz zeta function $\zeta(z, q)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/25.2.E1>.
#[doc(alias = "riemann_zetac")]
#[must_use]
#[inline]
pub fn zetac(x: f64) -> f64 {
    crate::xsf::cephes::zetac(x)
}

/// Dirichlet eta function $\eta(s)$ for real $s$
///
/// # Definition
///
/// $$
/// \eta(s) = \sum_{k=1}^\infty \frac{(-1)^{k-1}}{k^s} = \left(1 - 2^{1-s}\right) \zeta(s)
/// $$
///
/// where $s > 0$ [^DLMF]. The second form extends $\eta$ to all real $s$, with $\eta(1) = \ln 2$.
///
/// # See also
/// - [`riemann_zeta`]: Riemann zeta function $\zeta(z)$
/// - [`polylog`](crate::polylog): polylogarithm, with $\eta(s) = -\Li_s(-1)$
/// - [`fermi_dirac_integral`](crate::fermi_dirac_integral): complete Fermi-Dirac integral, with
///   $F_j(0) = \eta(j + 1)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/25.2.E3>.
#[doc(alias = "alternating_zeta")]
#[must_use]
pub fn dirichlet_eta(s: f64) -> f64 {
    // ζ(1 + d) = 1/d + EGAMMA - gamma_1 d + ...
    const STIELTJES_1: f64 = -0.072_815_845_483_676_73;
    const LINEAR: f64 = LN_2 * (EGAMMA - LN_2 / 2.0);
    const QUADRATIC: f64 = LN_2 * (LN_2 * (LN_2 / 6.0 - EGAMMA / 2.0) - STIELTJES_1);

    if s >= f64::from(f64::MANTISSA_DIGITS + 1) {
        // The alternating tail is smaller than 2^-s, at most half the gap below 1.
        return 1.0;
    }
    let d = s - 1.0;
    if d.abs() <= pow2(-20) {
        // Multiply the zeta Laurent series by -expm1(-d ln 2). On |d| = 1/2,
        // paired terms give |η| ≤ |s| / Re(s) ≤ 3. Thus the tail at 2^-20
        // is bounded by 3 (2|d|)^3 / (1 - 2|d|) < 2^-55.
        return LN_2 + (Dd::LN_2.lo + d * (LINEAR + d * QUADRATIC));
    }
    if s >= 2.0 {
        // Accumulate the correction to 1 without rounding zeta to 1 first.
        let twice_power = 2.0 * (-s).exp2();
        let tail = zetac(s);
        return 1.0 + (tail - twice_power - twice_power * tail);
    }
    if s.abs() < 0.5 {
        // Use the same regular zeta series as criemann_zeta near zero.
        let delta = s * (polevl(s, &ZETA_REGULAR_TAYLOR_COEFFS) + d.recip());
        let e = (-s * LN_2).exp_m1();
        return 0.5 + (e - delta - 2.0 * e * delta);
    }
    let z = riemann_zeta(s);
    // The power of two can overflow at an exact zero.
    if z == 0.0 {
        0.0
    } else {
        z * if s < 0.0 {
            1.0 - 2.0 * (-s).exp2()
        } else {
            -(-d * LN_2).exp_m1()
        }
    }
}

/// Dirichlet beta function $\beta(s)$ for real $s$
///
/// # Definition
///
/// $$
/// \beta(s) = \sum_{n=0}^\infty \frac{(-1)^n}{(2n+1)^s}
/// $$
///
/// where $s > 0$, and $\beta$ is the Dirichlet $L$-function of the nonprincipal character modulo 4
/// [^DLMF].
///
/// - Analytic continuation extends $\beta$ to all real $s$.
/// - $\beta(0) = 1/2$, $\beta(1) = \pi/4$, and $\beta(2)$ is Catalan's constant.
/// - $+\infty$ gives 1. $-\infty$ and NaN give NaN.
///
/// # See also
/// - [`dirichlet_l`](crate::dirichlet_l): Dirichlet $L$-function $L(s, \chi)$
/// - [`dirichlet_eta`]: Dirichlet eta function $\eta(s)$
/// - [`zeta`]: Hurwitz zeta function $\zeta(s, q)$
/// - [`polylog`](crate::polylog): Polylogarithm, with $\beta(s) = \mathrm{Im}\\,\Li_s(i)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/25.15.E1>.
#[must_use]
pub fn dirichlet_beta(s: f64) -> f64 {
    if s.is_nan() || s == f64::NEG_INFINITY {
        f64::NAN
    } else if 1.0 + s == 1.0 {
        // DLMF 25.15.3 with 25.11.13 and 25.11.18
        // beta(0) = 1/2 and beta'(0) = log(Gamma(1/4) / (2 Gamma(3/4))) < 1/2.
        0.5
    } else if s < 0.0 {
        // DLMF 25.15.5 with G(chi) = 2i and t = 1 - s gives
        // beta(s) = cos(pi s/2) (2/pi)^t Gamma(t) beta(t).
        let c = cospi(0.5 * s);
        if c == 0.0 {
            // DLMF 25.15.8
            0.0
        } else if s <= -256.0 {
            // For t >= 257, (2/pi)^t Gamma(t) > 2^1400 and nonzero |c| > 2^-53.
            // DLMF 5.11.1
            f64::INFINITY.copysign(c)
        } else {
            let t = 1.0 - s;
            let factor = c * dirichlet_beta(t);
            if t < LGAM_STIRLING_MIN {
                factor * FRAC_2_PI.powf(t) * gamma(t)
            } else {
                // Include the cosine before rounding to avoid overflow next to a zero.
                let t = Dd::ONE - s;
                exp_rounded_times(
                    ln_gamma_stirling(t) + t * (Dd::LN_2 - Dd::LN_PI),
                    Dd::new(factor),
                )
            }
        }
    } else if s == 1.0 {
        // arctan(1), DLMF 4.24.3
        FRAC_PI_4
    } else if s >= 35.0 {
        // First integer with 3^-s < 2^-54, half the gap below 1. DLMF 25.15.1
        1.0
    } else {
        // Borwein's weights decrease, so the first omitted term bounds the alternating tail.
        // Keep odd bases through about 2^(54/s), at least 3 and 5 to resolve rounding near 1.
        let limit = (f64::from(f64::MANTISSA_DIGITS + 1) / s.max(1.0)).exp2();
        let n = ((limit - 1.0) * 0.5) as usize;
        let terms = ZETA_BORWEIN_COEFF.iter().enumerate().skip(1).take(n.max(2));
        1.0 - terms
            .rev()
            .fold(0.0, |sum, (k, c)| (1.0 - c) * ((2 * k + 1) as f64).powf(-s) - sum)
    }
}
