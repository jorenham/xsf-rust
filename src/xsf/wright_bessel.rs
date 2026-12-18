//! Translated into pure Rust from `xsf/wright_bessel.h` (scipy/xsf@dc7c86f).
//!
//! Implementation of Wright's generalized Bessel function Phi, see
//! <https://dlmf.nist.gov/10.46.E1>
//!
//! Copyright: Christian Lorentzen
//!
//! Distributed under the same license as SciPy
//!
//! Implementation Overview:
//!
//! First, different functions are implemented valid for certain domains of the
//! three arguments.
//! Finally they are put together in wright_bessel. See the docstring of
//! that function for more details.
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.
//!
//! Note that our `lanczos_sum_expg_scaled` uses fused multiply-adds, so `exp_rgamma` (and therefore
//! `wright_bessel` for `a == 0` or tiny `a`) can differ from xsf in the last bits.

#![allow(non_snake_case)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use crate::digamma;
use crate::utils::{SQRT_EPSILON, SQRT_TAU_DOWN, neg_if_odd, neg_one_pow, pow2};
use crate::xsf::cephes::{
    consts::MAXGAM, dd_real::two_sum, lanczos::LANCZOS_G, lanczos_sum_expg_scaled, lgam, rgamma,
    rgamma_for_product, zeta,
};
use crate::xsf::trig::{cephes_cospi, cephes_sinpi};

// rgamma_zero: smallest value x for which rgamma(x) == 0 as x gets large
const RGAMMA_ZERO: f64 = 178.472_411_158_866_38;
const EXP_INF: f64 = 709.782_712_893_384_1;
const PEAK_SERIES_MIN_Z: f64 = 10.0;

fn exp_rgamma(x: f64, y: f64) -> f64 {
    /* Compute exp(x) / gamma(y) = exp(x) * rgamma(y).
     *
     * This helper function avoids overflow by using the lanczos
     * approximation of the gamma function.
     */
    (x + (1.0 - (y + LANCZOS_G - 0.5).ln()) * (y - 0.5)).exp() / lanczos_sum_expg_scaled(y)
}

/// `ln(x + y)` for `x, y >= 0`, without the cancellation of `ln` for a sum near 1.
///
/// `x - 1` is exact for `1/2 <= x <= 2` (Sterbenz), and as accurate as `x` above that.
fn ln_add(x: f64, y: f64) -> f64 {
    if x < 0.5 {
        (x + y).ln()
    } else {
        ((x - 1.0) + y).ln_1p()
    }
}

fn wb_series<const LOG_WB: bool>(a: f64, b: f64, x: f64, mut nstop: u32) -> f64 {
    /* 1. Taylor series expansion in x=0 for x <= 1.
     *
     * Phi(a, b, x) = sum_k x^k / k! / Gamma(a*k + b)
     *
     * Note that every term, and therefore also Phi(a, b, x) is
     * monotone decreasing with increasing a or b.
     */
    // Unlike in xsf, keep terms past Gamma overflow unless forming the log's relative correction
    // with finite Gamma(b). For b > MAXGAM the whole sum would otherwise vanish.
    let nstart = u32::from(LOG_WB);
    let rgamma = if LOG_WB && b <= MAXGAM {
        rgamma_for_product
    } else {
        rgamma
    };
    let mut xk_k = if LOG_WB { x } else { 1.0 }; // x^k/k!
    let mut res = xk_k * rgamma(f64::from(nstart) * a + b);
    // term k=nstart+1, +2, +3, ...
    if nstop > nstart {
        // series expansion until term k such that a*k+b <= rgamma_zero
        let k_max = ((RGAMMA_ZERO - b) / a).floor() as u32;
        if nstop > k_max {
            nstop = k_max;
        }
        for k in nstart + 1..nstop {
            xk_k *= x / f64::from(k);
            res += xk_k * rgamma(a * f64::from(k) + b);
        }
    }
    res
}

fn wb_large_a<const LOG_WB: bool>(a: f64, b: f64, x: f64) -> f64 {
    /* 2. Taylor series expansion in x=0, for large a.
     *
     * Phi(a, b, x) = sum_k x^k / k! / Gamma(a*k + b)
     *
     * Use Stirling's formula to find k=k_max, the maximum term.
     * Then use n terms of Taylor series around k_max.
     */
    // Unlike in xsf, k_max accounts for b, and n (from the caller in xsf) for the spread of the
    // terms: k_max solves ln(k) + a*ln(a*k + b) = ln(x), by Newton's method in ln(k) from xsf's
    // root for b = 0, and n spans k_max ± 10 σ, with 1/σ^2 = 1/k + a^2/(a*k + b).
    let lnx = x.ln();
    let mut ln_k = (lnx - a * a.ln()) / (1.0 + a);
    let mut sigma = 0.0;
    for _ in 0..3 {
        let k = ln_k.exp();
        let y = a * k + b;
        let dh = 1.0 + a * a * k / y;
        ln_k += (lnx - ln_k - a * y.ln()) / dh;
        sigma = (k / dh).sqrt();
    }
    let k = ln_k.exp();
    let ln_term = |k: f64| k * lnx - lgam(k + 1.0) - lgam(a * k + b);
    // Unlike in xsf, where the `int` k_max overflows, Laplace's method for k_max >= 2^31: the sum
    // is exp(ln_term(k_max)) * √(2π) * σ up to a factor 1 + O(1/k_max), which the log
    // cannot resolve, and `wright_bessel` overflows.
    if k >= 2_f64.powi(31) {
        let res = ln_term(k) + (SQRT_TAU_DOWN * sigma).ln();
        return if LOG_WB { res } else { res.exp() };
    }
    let k_max = k as u32;
    let n = (20.0 * sigma + 10.0) as u32;
    let nstart = k_max.saturating_sub(n / 2);

    let mut lead = 0.0;
    let mut res = 0.0;
    // For numerical stability, we factor out the maximum term exp(..) with k=k_max
    // but only if it is larger than 0.
    // Unlike in xsf, the maximum of k_max and k_max + 1, and for the log also if below 0,
    // against subnormal terms.
    let max_exponent = ln_term(f64::from(k_max)).max(ln_term(f64::from(k_max + 1)));
    let max_exponent = if LOG_WB {
        max_exponent
    } else {
        max_exponent.max(0.0)
    };
    for k in nstart..nstart + n {
        let term = (ln_term(f64::from(k)) - max_exponent).exp();
        // Unlike in xsf, keep the first term apart for ln_add regardless of its size.
        if LOG_WB && k == nstart {
            lead = term;
        } else {
            res += term;
        }
    }

    if !LOG_WB {
        res *= max_exponent.exp();
    } else {
        // logarithm of Wright's function
        res = max_exponent + ln_add(lead, res);
    }
    res
}

fn wb_small_a<const LOG_WB: bool>(a: f64, x: f64, u0: f64, delta: f64, t: f64) -> f64 {
    // Unlike in xsf, expand g(b + a K) = 1/Gamma(b + a K) around u0 = b + a x in central moments
    // m_n = a^n E[(K - x)^n] of Poisson(x) to order 8, shifting via g(u) = u g(u + 1) (DLMF 5.5.1)
    // for u0 < 0.5 to avoid pole cancellation near 0.
    if u0 == 0.0 {
        // Unlike in xsf, evaluate the k = 1 leading term in log-space when u0 underflows to 0.
        return if LOG_WB {
            x + a.ln() + x.ln() - lgam(1.0 + a)
        } else {
            0.0
        };
    }
    let shift = u0 < 0.5;
    let v = if shift { u0 + 1.0 } else { u0 };
    let (a2, a4) = (a * a, a.powi(4));
    let m = [
        t,
        a * t,
        t * (3.0 * t + a2),
        a * t * (10.0 * t + a2),
        t * (t * (15.0 * t + 25.0 * a2) + a4),
        a * t * (t * (105.0 * t + 56.0 * a2) + a4),
        t * (t * (t * (105.0 * t + 490.0 * a2) + 119.0 * a4) + a4 * a2),
    ];

    // p[k] = (d/dv)^k ln(g(v)) / (k - 1)! and d[n] = g^(n)(v) / (n! g(v)) satisfy n d[n] =
    // sum_{j=1}^n p[j] d[n - j], with polygamma from Hurwitz zeta (DLMF 25.11.12).
    let (mut p, mut d) = ([0.0; 9], [0.0; 9]);
    p[1] = -digamma(v);
    (d[0], d[1]) = (1.0, p[1]);
    let coeff = |d: &[f64; 9], n: usize| if shift { u0 * d[n] + d[n - 1] } else { d[n] };
    let lead = if shift { u0 } else { 1.0 };
    let mut sum = delta * coeff(&d, 1);
    for n in 2..=8 {
        p[n] = neg_if_odd(n + 1, zeta(n as f64, v));
        d[n] = (1..=n).map(|j| p[j] * d[n - j]).sum::<f64>() / n as f64;
        sum += coeff(&d, n) * m[n - 2];
    }

    if LOG_WB {
        x - lgam(v)
            + if shift {
                u0.ln() + (sum / u0).ln_1p()
            } else {
                sum.ln_1p()
            }
    } else {
        // Unlike in xsf, use exp(x) * rgamma(v) while Gamma(v) is finite (v <= MAXGAM) to avoid
        // exp_rgamma's ln(Gamma(v)) rounding, and recover via log-space if scale overflows.
        let scale = if x < EXP_INF && v <= MAXGAM {
            x.exp() * rgamma(v)
        } else {
            exp_rgamma(x, v)
        };
        if scale.is_finite() {
            (lead + sum) * scale
        } else {
            (x - lgam(v) + (lead + sum).ln()).exp()
        }
    }
}

#[allow(clippy::needless_range_loop)]
fn wb_asymptotic<const LOG_WB: bool>(a: f64, b: f64, x: f64) -> f64 {
    /* 4. Asymptotic expansion for large x up to order 8
     *
     * Phi(a, b, x) ~ Z^(1/2-b) * exp((1+a)/a * Z) * sum_k (-1)^k * C_k / Z^k
     *
     * with Z = (a*x)^(1/(1+a)).
     * Call: python _precompute/wright_bessel.py 3
     */
    const MAX_EXP: f64 = 700.0;

    let mut A = [0.0; 15]; // powers of a
    let mut B = [0.0; 17]; // powers of b
    let mut Ap1 = [0.0; 9]; // powers of (1+a)
    let mut C = [0.0; 9]; // coefficients of asymptotic series a_k

    A[0] = 1.;
    B[0] = 1.;
    Ap1[0] = 1.;
    for k in 1..15 {
        A[k] = A[k - 1] * a;
    }
    for k in 1..17 {
        B[k] = B[k - 1] * b;
    }
    for k in 1..9 {
        Ap1[k] = Ap1[k - 1] * (1.0 + a);
    }

    C[0] = 1. / (TAU * Ap1[1]).sqrt();

    C[1] = C[0] / (24.0 * Ap1[1]);
    C[1] *= (2.0 * a + 1.0) * (2.0 + a) - 12.0 * b * (1.0 + a - b);

    C[2] = C[0] / (1_152.0 * Ap1[2]);
    C[2] *= 144.0 * B[4] - 96.0 * B[3] * (5.0 * a + 1.0)
        + 24.0 * B[2] * (20.0 * A[2] + 5.0 * a - 4.0)
        - 24.0 * b * Ap1[1] * (6.0 * A[2] - 7.0 * a - 2.0)
        + (a + 2.0) * (2.0 * a + 1.0) * (2.0 * A[2] - 19.0 * a + 2.0);

    C[3] = C[0] / (414_720.0 * Ap1[3]);
    C[3] *= 8_640.0 * B[6] - 8_640.0 * B[5] * (7.0 * a - 1.0)
        + 10_800.0 * B[4] * (14.0 * A[2] - 7.0 * a - 2.0)
        - 1_440.0 * B[3] * (112.0 * A[3] - 147.0 * A[2] - 63.0 * a + 8.0)
        + 180.0 * B[2] * (364.0 * A[4] - 1_288.0 * A[3] - 567.0 * A[2] + 392.0 * a + 76.0)
        - 180.0 * b * Ap1[1] * (20.0 * A[4] - 516.0 * A[3] + 417.0 * A[2] + 172.0 * a - 12.0)
        - (a + 2.0)
            * (2.0 * a + 1.0)
            * (556.0 * A[4] + 1_628.0 * A[3] - 9_093.0 * A[2] + 1_628.0 * a + 556.0);

    C[4] = C[0] / (39_813_120.0 * Ap1[4]);
    C[4] *= 103_680.0 * B[8] - 414_720.0 * B[7] * (3.0 * a - 1.0)
        + 725_760.0 * B[6] * a * (8.0 * a - 7.0)
        - 48_384.0 * B[5] * (274.0 * A[3] - 489.0 * A[2] + 39.0 * a + 26.0)
        + 30_240.0 * B[4] * (500.0 * A[4] - 1_740.0 * A[3] + 495.0 * A[2] + 340.0 * a - 12.0)
        - 2_880.0
            * B[3]
            * (2_588.0 * A[5] - 19_780.0 * A[4] + 14_453.0 * A[3] + 9_697.0 * A[2]
                - 1_892.0 * a
                - 404.0)
        + 48.0
            * B[2]
            * (11_488.0 * A[6] - 547_836.0 * A[5] + 1_007_484.0 * A[4] + 593_353.0 * A[3]
                - 411_276.0 * A[2]
                - 114_396.0 * a
                + 4_288.0)
        + 48.0
            * b
            * Ap1[1]
            * (7_784.0 * A[6] + 48_180.0 * A[5] - 491_202.0 * A[4]
                + 336_347.0 * A[3]
                + 163_734.0 * A[2]
                - 28_908.0 * a
                - 5_560.0)
        - (a + 2.0)
            * (2.0 * a + 1.0)
            * (4_568.0 * A[6] - 226_668.0 * A[5] - 465_702.0 * A[4] + 2_013_479.0 * A[3]
                - 465_702.0 * A[2]
                - 226_668.0 * a
                + 4_568.0);

    C[5] = C[0] / (6_688_604_160.0 * Ap1[5]);
    C[5] *= 1_741_824.0 * B[10] - 2_903_040.0 * B[9] * (11.0 * a - 5.0)
        + 2_177_280.0 * B[8] * (110.0 * A[2] - 121.0 * a + 14.0)
        - 580_608.0 * B[7] * (1_628.0 * A[3] - 3_333.0 * A[2] + 1_023.0 * a + 52.0)
        + 169_344.0
            * B[6]
            * (12_364.0 * A[4] - 43_648.0 * A[3] + 26_763.0 * A[2] + 1_232.0 * a - 788.0)
        - 24_192.0
            * B[5]
            * (104_852.0 * A[5] - 646_624.0 * A[4] + 721_391.0 * A[3]
                - 16_841.0 * A[2]
                - 74_096.0 * a
                + 148.0)
        + 2_016.0
            * B[4]
            * (710_248.0 * A[6] - 8_878_716.0 * A[5] + 17_928_834.0 * A[4]
                - 3_333_407.0 * A[3]
                - 4_339_566.0 * A[2]
                + 287_364.0 * a
                + 89_128.0)
        - 1_344.0
            * B[3]
            * (87_824.0 * A[7] - 7_150_220.0 * A[6] + 29_202_756.0 * A[5]
                - 15_113_527.0 * A[4]
                - 14_223_011.0 * A[3]
                + 3_462_492.0 * A[2]
                + 1_137_092.0 * a
                - 18_896.0)
        - 84.0
            * B[2]
            * (1_690_480.0 * A[8] + 14_139_136.0 * A[7] - 232_575_464.0 * A[6]
                + 296_712_592.0 * A[5]
                + 215_856_619.0 * A[4]
                - 152_181_392.0 * A[3]
                - 47_718_440.0 * A[2]
                + 5_813_632.0 * a
                + 943_216.0)
        + 84.0
            * b
            * Ap1[1]
            * (82_224.0 * A[8] - 5_628_896.0 * A[7] - 26_466_520.0 * A[6] + 168_779_208.0 * A[5]
                - 104_808_005.0 * A[4]
                - 56_259_736.0 * A[3]
                + 15_879_912.0 * A[2]
                + 4_020_640.0 * a
                - 63_952.0)
        + (a + 2.0)
            * (2.0 * a + 1.0)
            * (2_622_064.0 * A[8] + 12_598_624.0 * A[7]
                - 167_685_080.0 * A[6]
                - 302_008_904.0 * A[5]
                + 1_115_235_367.0 * A[4]
                - 302_008_904.0 * A[3]
                - 167_685_080.0 * A[2]
                + 12_598_624.0 * a
                + 2_622_064.0);

    C[6] = C[0] / (4_815_794_995_200.0 * Ap1[6]);
    C[6] *= 104_509_440.0 * B[12] - 209_018_880.0 * B[11] * (13.0 * a - 7.0)
        + 574_801_920.0 * B[10] * (52.0 * A[2] - 65.0 * a + 12.0)
        - 63_866_880.0 * B[9] * (2_834.0 * A[3] - 6_279.0 * A[2] + 2_769.0 * a - 134.0)
        + 23_950_080.0
            * B[8]
            * (27_404.0 * A[4] - 98_228.0 * A[3] + 78_663.0 * A[2] - 10_868.0 * a - 1_012.0)
        - 13_685_760.0
            * B[7]
            * (105_612.0 * A[5] - 599_196.0 * A[4] + 791_843.0 * A[3]
                - 224_913.0 * A[2]
                - 27_612.0 * a
                + 4_540.0)
        + 2_661_120.0
            * B[6]
            * (693_680.0 * A[6] - 6_473_532.0 * A[5] + 13_736_424.0 * A[4]
                - 7_047_469.0 * A[3]
                - 723_840.0 * A[2]
                + 471_588.0 * a
                + 7_376.0)
        - 2_661_120.0
            * B[5]
            * (432_536.0 * A[7] - 7_850_804.0 * A[6] + 27_531_114.0 * A[5]
                - 24_234_457.0 * A[4]
                - 703_001.0 * A[3]
                + 3_633_474.0 * A[2]
                - 36_244.0 * a
                - 45_128.0)
        + 166_320.0
            * B[4]
            * (548_912.0 * A[8] - 75_660_832.0 * A[7] + 502_902_712.0 * A[6]
                - 764_807_992.0 * A[5]
                + 91_248_287.0 * A[4]
                + 217_811_464.0 * A[3]
                - 20_365_384.0 * A[2]
                - 9_776_416.0 * a
                + 37_936.0)
        + 10_080.0
            * B[3]
            * (18_759_728.0 * A[9] + 165_932_208.0 * A[8] - 4_710_418_440.0 * A[7]
                + 13_686_052_536.0 * A[6]
                - 5_456_818_809.0 * A[5]
                - 6_834_514_245.0 * A[4]
                + 1_919_299_512.0 * A[3]
                + 752_176_152.0 * A[2]
                - 45_661_200.0 * a
                - 8_616_848.0)
        - 360.0
            * B[2]
            * (32_743_360.0 * A[10] - 3_381_871_792.0 * A[9] - 21_488_827_776.0 * A[8]
                + 200_389_923_864.0 * A[7]
                - 198_708_005_340.0 * A[6]
                - 171_633_799_779.0 * A[5]
                + 123_124_874_028.0 * A[4]
                + 40_072_774_872.0 * A[3]
                - 9_137_993_280.0 * A[2]
                - 1_895_843_248.0 * a
                + 18_929_728.0)
        - 360.0
            * b
            * Ap1[1]
            * (57_685_408.0 * A[10] + 406_929_456.0 * A[9]
                - 6_125_375_760.0 * A[8]
                - 27_094_918_920.0 * A[7]
                + 128_752_249_410.0 * A[6]
                - 74_866_710_561.0 * A[5]
                - 42_917_416_470.0 * A[4]
                + 16_256_951_352.0 * A[3]
                + 4_375_268_400.0 * A[2]
                - 316_500_688.0 * a
                - 47_197_152.0)
        + (a + 2.0)
            * (2.0 * a + 1.0)
            * (167_898_208.0 * A[10] - 22_774_946_512.0 * A[9] - 88_280_004_528.0 * A[8]
                + 611_863_976_472.0 * A[7]
                + 1_041_430_242_126.0 * A[6]
                - 3_446_851_131_657.0 * A[5]
                + 1_041_430_242_126.0 * A[4]
                + 611_863_976_472.0 * A[3]
                - 88_280_004_528.0 * A[2]
                - 22_774_946_512.0 * a
                + 167_898_208.0);

    C[7] = C[0] / (115_579_079_884_800.0 * Ap1[7]);
    C[7] *= 179_159_040.0 * B[14] - 1_254_113_280.0 * B[13] * (5.0 * a - 3.0)
        + 1_358_622_720.0 * B[12] * (70.0 * A[2] - 95.0 * a + 22.0)
        - 905_748_480.0 * B[11] * (904.0 * A[3] - 2_109.0 * A[2] + 1_119.0 * a - 112.0)
        + 1_245_404_160.0
            * B[10]
            * (3_532.0 * A[4] - 12_824.0 * A[3] + 11_829.0 * A[2] - 2_824.0 * a + 44.0)
        - 59_304_960.0
            * B[9]
            * (256_820.0 * A[5] - 1_397_680.0 * A[4] + 2_025_545.0 * A[3] - 869_495.0 * A[2]
                + 52_000.0 * a
                + 8_788.0)
        + 14_826_240.0
            * B[8]
            * (2_274_536.0 * A[6] - 18_601_572.0 * A[5] + 40_698_318.0 * A[4]
                - 28_230_079.0 * A[3]
                + 3_916_398.0 * A[2]
                + 832_668.0 * a
                - 65_176.0)
        - 59_304_960.0
            * B[7]
            * (760_224.0 * A[7] - 9_849_164.0 * A[6] + 32_495_784.0 * A[5] - 34_813_869.0 * A[4]
                + 9_175_207.0 * A[3]
                + 1_898_688.0 * A[2]
                - 469_788.0 * a
                - 13_184.0)
        + 25_945_920.0
            * B[6]
            * (1_167_504.0 * A[8] - 28_779_840.0 * A[7] + 149_752_856.0 * A[6]
                - 246_026_112.0 * A[5]
                + 111_944_073.0 * A[4]
                + 18_341_600.0 * A[3]
                - 12_131_496.0 * A[2]
                - 274_368.0 * a
                + 102_800.0)
        - 157_248.0
            * B[5]
            * (12_341_872.0 * A[9] - 3_122_991_216.0 * A[8] + 29_900_054_232.0 * A[7]
                - 78_024_816_720.0 * A[6]
                + 58_914_656_739.0 * A[5]
                + 4_637_150_811.0 * A[4]
                - 11_523_402_480.0 * A[3]
                + 236_218_968.0 * A[2]
                + 337_923_216.0 * a
                + 1_592_048.0)
        - 28_080.0
            * B[4]
            * (265_154_912.0 * A[10] + 2_276_098_704.0 * A[9] - 105_569_461_008.0 * A[8]
                + 496_560_666_360.0 * A[7]
                - 627_891_462_858.0 * A[6]
                + 41_935_358_025.0 * A[5]
                + 203_913_875_814.0 * A[4]
                - 23_984_801_544.0 * A[3]
                - 13_869_306_000.0 * A[2]
                + 372_786_832.0 * a
                + 103_532_640.0)
        + 1_440.0
            * B[3]
            * (310_292_864.0 * A[11] - 55_169_117_872.0 * A[10] - 358_957_020_112.0 * A[9]
                + 5_714_152_556_088.0 * A[8]
                - 13_241_597_459_352.0 * A[7]
                + 4_220_720_097_141.0 * A[6]
                + 6_845_418_090_249.0 * A[5]
                - 2_129_559_215_808.0 * A[4]
                - 909_225_098_472.0 * A[3]
                + 107_518_582_576.0 * A[2]
                + 25_619_444_368.0 * a
                - 113_832_704.0)
        + 12.0
            * B[2]
            * (135_319_651_136.0 * A[12] + 1_119_107_842_176.0 * A[11]
                - 22_193_518_174_320.0 * A[10]
                - 133_421_793_595_520.0 * A[9]
                + 860_103_051_087_996.0 * A[8]
                - 703_353_374_803_080.0 * A[7]
                - 704_240_127_687_381.0 * A[6]
                + 513_111_704_637_960.0 * A[5]
                + 166_909_061_348_316.0 * A[4]
                - 57_671_564_069_120.0 * A[3]
                - 12_453_426_246_000.0 * A[2]
                + 695_901_207_936.0 * a
                + 93_786_157_376.0)
        - 12.0
            * b
            * Ap1[1]
            * (4_365_353_408.0 * A[12] - 720_248_637_504.0 * A[11] - 4_222_331_152_560.0 * A[10]
                + 29_413_934_270_560.0 * A[9]
                + 132_123_980_710_980.0 * A[8]
                - 511_247_376_962_820.0 * A[7]
                + 283_403_639_131_779.0 * A[6]
                + 170_415_792_320_940.0 * A[5]
                - 79_274_388_426_588.0 * A[4]
                - 21_009_953_050_400.0 * A[3]
                + 3_284_035_340_880.0 * A[2]
                + 589_294_339_776.0 * a
                - 3_693_760_576.0)
        - (a + 2.0)
            * (2.0 * a + 1.0)
            * (34_221_025_984.0 * A[12] + 226_022_948_160.0 * A[11]
                - 5_067_505_612_464.0 * A[10]
                - 18_868_361_443_936.0 * A[9]
                + 86_215_425_028_308.0 * A[8]
                + 143_500_920_544_692.0 * A[7]
                - 437_682_618_704_613.0 * A[6]
                + 143_500_920_544_692.0 * A[5]
                + 86_215_425_028_308.0 * A[4]
                - 18_868_361_443_936.0 * A[3]
                - 5_067_505_612_464.0 * A[2]
                + 226_022_948_160.0 * a
                + 34_221_025_984.0);

    C[8] = C[0] / (22_191_183_337_881_600.0 * Ap1[8]);
    C[8] *= 2_149_908_480.0 * B[16] - 5_733_089_280.0 * B[15] * (17.0 * a - 11.0)
        + 7_166_361_600.0 * B[14] * (272.0 * A[2] - 391.0 * a + 104.0)
        - 3_344_302_080.0 * B[13] * (6_766.0 * A[3] - 16_371.0 * A[2] + 9_741.0 * a - 1_306.0)
        + 1_811_496_960.0
            * B[12]
            * (93_092.0 * A[4] - 341_564.0 * A[3] + 344_199.0 * A[2] - 104_924.0 * a + 6_308.0)
        - 517_570_560.0
            * B[11]
            * (1_626_220.0 * A[5] - 8_641_508.0 * A[4] + 13_274_773.0 * A[3] - 6_952_303.0 * A[2]
                + 1_007_420.0 * a
                + 5_564.0)
        + 284_663_808.0
            * B[10]
            * (9_979_136.0 * A[6] - 75_766_892.0 * A[5] + 169_256_148.0 * A[4]
                - 136_824_959.0 * A[3]
                + 35_714_348.0 * A[2]
                - 463_692.0 * a
                - 293_664.0)
        - 1_423_319_040.0
            * B[9]
            * (4_466_648.0 * A[7] - 49_231_116.0 * A[6] + 157_507_414.0 * A[5]
                - 187_114_257.0 * A[4]
                + 78_372_295.0 * A[3]
                - 4_470_082.0 * A[2]
                - 1_913_996.0 * a
                + 82_424.0)
        + 266_872_320.0
            * B[8]
            * (33_133_136.0 * A[8] - 564_264_544.0 * A[7] + 2_618_606_424.0 * A[6]
                - 4_491_310_104.0 * A[5]
                + 2_853_943_765.0 * A[4]
                - 374_694_552.0 * A[3]
                - 135_365_288.0 * A[2]
                + 17_623_968.0 * a
                + 696_912.0)
        - 2_156_544.0
            * B[7]
            * (2_914_256_144.0 * A[9] - 93_491_712_432.0 * A[8] + 664_876_176_984.0 * A[7]
                - 1_661_362_937_880.0 * A[6]
                + 1_563_719_627_313.0 * A[5]
                - 382_840_842_843.0 * A[4]
                - 115_399_415_640.0 * A[3]
                + 34_565_562_936.0 * A[2]
                + 1_609_337_232.0 * a
                - 217_321_904.0)
        + 179_712.0
            * B[6]
            * (1_266_018_560.0 * A[10] - 789_261_834_512.0 * A[9] + 10_186_841_596_896.0 * A[8]
                - 38_877_799_073_352.0 * A[7]
                + 54_334_425_968_952.0 * A[6]
                - 22_529_574_889_533.0 * A[5]
                - 5_132_942_328_000.0 * A[4]
                + 3_438_377_465_592.0 * A[3]
                + 84_287_641_248.0 * A[2]
                - 72_493_479_440.0 * a
                - 807_415_936.0)
        + 13_824.0
            * B[5]
            * (156_356_794_976.0 * A[11] + 1_180_898_077_328.0 * A[10]
                - 90_615_270_907_936.0 * A[9]
                + 609_258_947_056_248.0 * A[8]
                - 1_312_655_191_366_722.0 * A[7]
                + 885_900_509_321_745.0 * A[6]
                + 112_162_151_855_265.0 * A[5]
                - 212_803_071_513_258.0 * A[4]
                + 6_805_217_831_352.0 * A[3]
                + 10_051_742_651_296.0 * A[2]
                - 55_035_924_848.0 * a
                - 52_946_379_296.0)
        - 576.0
            * B[4]
            * (143_943_926_464.0 * A[12]
                - 60_115_486_481_856.0 * A[11]
                - 376_366_989_757_200.0 * A[10]
                + 9_534_223_075_576_160.0 * A[9]
                - 35_603_777_465_262_396.0 * A[8]
                + 39_375_990_156_664_980.0 * A[7]
                - 868_175_004_137_259.0 * A[6]
                - 14_279_180_718_355_020.0 * A[5]
                + 1_985_747_535_239_364.0 * A[4]
                + 1_264_001_337_603_680.0 * A[3]
                - 75_972_792_514_320.0 * A[2]
                - 23_855_850_572_736.0 * a
                - 4_996_648_256.0)
        - 384.0
            * B[3]
            * (2_038_525_473_856.0 * A[13] + 16_057_322_146_112.0 * A[12]
                - 502_133_360_559_024.0 * A[11]
                - 2_985_686_417_468_080.0 * A[10]
                + 32_418_922_182_093_292.0 * A[9]
                - 63_665_380_623_022_452.0 * A[8]
                + 16_481_208_821_092_575.0 * A[7]
                + 34_161_547_357_596_099.0 * A[6]
                - 11_490_298_497_454_932.0 * A[5]
                - 5_117_272_758_337_156.0 * A[4]
                + 933_703_210_750_480.0 * A[3]
                + 234_855_186_762_000.0 * A[2]
                - 7_860_524_600_000.0 * a
                - 1_226_607_567_040.0)
        + 96.0
            * B[2]
            * (324_439_754_752.0 * A[14]
                - 77_231_415_197_120.0 * A[13]
                - 539_102_931_841_856.0 * A[12]
                + 4_618_258_299_956_336.0 * A[11]
                + 28_588_485_529_469_792.0 * A[10]
                - 141_383_982_651_179_428.0 * A[9]
                + 98_783_147_840_417_772.0 * A[8]
                + 112_831_723_492_305_801.0 * A[7]
                - 83_329_761_150_975_036.0 * A[6]
                - 26_553_582_937_192_900.0 * A[5]
                + 12_469_117_738_765_952.0 * A[4]
                + 2_587_165_396_642_160.0 * A[3]
                - 340_406_368_038_080.0 * A[2]
                - 53_659_641_606_080.0 * a
                + 219_671_272_960.0)
        + 96.0
            * b
            * Ap1[1]
            * (1_026_630_779_520.0 * A[14] + 8_781_958_472_768.0 * A[13]
                - 210_659_786_204_384.0 * A[12]
                - 1_222_283_505_284_208.0 * A[11]
                + 5_064_251_967_491_416.0 * A[10]
                + 24_013_052_207_628_140.0 * A[9]
                - 79_710_880_160_087_370.0 * A[8]
                + 42_596_558_293_213_227.0 * A[7]
                + 26_570_293_386_695_790.0 * A[6]
                - 14_407_831_324_576_884.0 * A[5]
                - 3_617_322_833_922_440.0 * A[4]
                + 950_664_948_554_384.0 * A[3]
                + 172_358_006_894_496.0 * A[2]
                - 7_430_887_938_496.0 * a
                - 889_746_675_584.0)
        - (a + 2.0)
            * (2.0 * a + 1.0)
            * (573_840_801_152.0 * A[14]
                - 156_998_277_198_784.0 * A[13]
                - 898_376_974_770_592.0 * A[12]
                + 8_622_589_006_459_984.0 * A[11]
                + 32_874_204_024_803_560.0 * A[10]
                - 111_492_707_520_083_828.0 * A[9]
                - 184_768_503_480_287_646.0 * A[8]
                + 528_612_016_938_984_183.0 * A[7]
                - 184_768_503_480_287_646.0 * A[6]
                - 111_492_707_520_083_828.0 * A[5]
                + 32_874_204_024_803_560.0 * A[4]
                + 8_622_589_006_459_984.0 * A[3]
                - 898_376_974_770_592.0 * A[2]
                - 156_998_277_198_784.0 * a
                + 573_840_801_152.0);

    let p = 1.0 / Ap1[1];
    let mut Z = (a * x).powf(p);
    if Z.is_infinite() {
        // a * x overflowed, but Z does not
        Z = a.powf(p) * x.powf(p);
    }
    let mut Zp = 1.;
    let mut res = C[0];
    for k in 1..9 {
        Zp /= Z;
        let sign = neg_one_pow(k);
        res += sign * C[k] * Zp;
    }
    if !LOG_WB && Ap1[1] / a * Z <= MAX_EXP {
        res *= Z.powf(0.5 - b) * (Ap1[1] / a * Z).exp();
    } else {
        // logarithm of Wright's function; above MAX_EXP, pow and exp can over/underflow separately
        res = Z.ln() * (0.5 - b) + Ap1[1] / a * Z + res.ln();
        if !LOG_WB {
            res = res.exp();
        }
    }
    res
}

fn wb_Kmod(exp_term: f64, eps: f64, a: f64, b: f64, x: f64, r: f64) -> f64 {
    /* Compute integrand Kmod(eps, a, b, x, r) for Gauss-Laguerre quadrature.
     *
     * K(a, b, x, r+eps) = exp(-r-eps) * Kmod(eps, a, b, x, r)
     *
     * Kmod(eps, a, b, x, r) = exp(x * (r+eps)^(-a) * cos(pi*a)) * (r+eps)^(-b)
     *                       * sin(x * (r+eps)^(-a) * sin(pi*a) + pi * b)
     *
     * Note that we additionally factor out exp(exp_term) which helps with large
     * terms in the exponent of exp(...)
     */
    let x_r_a = x * (r + eps).powf(-a);
    (x_r_a * cephes_cospi(a) + exp_term).exp()
        * (r + eps).powf(-b)
        * (x_r_a * cephes_sinpi(a) + PI * b).sin()
}

fn wb_P(exp_term: f64, eps: f64, a: f64, b: f64, x: f64, phi: f64) -> f64 {
    /* Compute integrand P for Gauss-Legendre quadrature.
     *
     * P(eps, a, b, x, phi) = exp(eps * cos(phi) + x * eps^(-a) * cos(a*phi))
     *                      * cos(eps * sin(phi) - x * eps^(-a) * sin(a*phi)
     *                            + (1-b)*phi)
     *
     * Note that we additionally factor out exp(exp_term) which helps with large
     * terms in the exponent of exp(...)
     */
    let x_eps_a = x * eps.powf(-a);
    (eps * phi.cos() + x_eps_a * (a * phi).cos() + exp_term).exp()
        * (eps * phi.sin() - x_eps_a * (a * phi).sin() + (1.0 - b) * phi).cos()
}

/* roots of laguerre polynomial of order 50
 * scipy.special.roots_laguerre(50)[0] or
 * sympy.integrals.quadrature.import gauss_laguerre(50, 16)[0] */
const WB_X_LAGUERRE: [f64; 50] = [
    2.863_051_833_937_908e-2,
    1.508_829_356_769_337e-1,
    3.709_487_815_348_964e-1,
    6.890_906_998_810_479e-1,
    1.105_625_023_539_913,
    1.620_961_751_102_501,
    2.235_610_375_915_18,
    2.950_183_366_641_835,
    3.765_399_774_405_782,
    4.682_089_387_559_285,
    5.701_197_574_784_89,
    6.823_790_909_794_551,
    8.051_063_669_390_793,
    9.384_345_308_258_407,
    1.082_510_903_154_915e1,
    1.237_498_160_875_746e1,
    1.403_575_459_982_991e1,
    1.580_939_719_784_467e1,
    1.769_807_093_335_025e1,
    1.970_414_653_546_156e1,
    2.183_022_330_657_825e1,
    2.407_915_144_441_15e1,
    2.645_405_784_125_298e1,
    2.895_837_601_193_738e1,
    3.159_588_095_662_286e1,
    3.437_072_996_309_045e1,
    3.728_751_061_055_049e1,
    4.035_129_757_358_607e1,
    4.356_772_026_999_502e1,
    4.694_304_399_160_304e1,
    5.048_426_796_312_992e1,
    5.419_924_488_016_862e1,
    5.809_682_801_724_853e1,
    6.218_705_417_568_891e1,
    6.648_137_387_844_481e1,
    7.099_294_482_661_949e1,
    7.573_701_154_772_73e1,
    8.073_140_480_247_768e1,
    8.599_721_113_646_324e1,
    9.155_969_041_253_388e1,
    9.744_956_561_485_056e1,
    1.037_048_912_366_923e2,
    1.103_738_588_076_403e2,
    1.175_191_982_031_112e2,
    1.252_254_701_334_734e2,
    1.336_120_279_227_287e2,
    1.428_583_254_892_541e2,
    1.532_603_719_726_036e2,
    1.653_856_433_166_825e2,
    1.806_983_437_092_145e2,
];

/* weights for laguerre polynomial of order 50
 * sympy.integrals.quadrature.import gauss_laguerre(50, 16)[1] */
const WB_W_LAGUERRE: [f64; 50] = [
    7.140_472_613_518_987e-2,
    1.471_486_069_645_884e-1,
    1.856_716_275_748_313e-1,
    1.843_853_825_273_539e-1,
    1.542_011_686_063_556e-1,
    1.116_853_699_022_688e-1,
    7.105_288_549_019_587e-2,
    4.002_027_691_150_833e-2,
    2.005_062_308_007_171e-2,
    8.960_851_203_646_281e-3,
    3.578_112_415_315_66e-3,
    1.277_617_156_789_05e-3,
    4.080_302_449_837_189e-4,
    1.165_288_322_309_724e-4,
    2.974_170_493_694_165e-5,
    6.777_842_526_542_028e-6,
    1.377_479_503_171_36e-6,
    2.492_886_181_720_092e-7,
    4.010_354_350_427_827e-8,
    5.723_331_748_141_425e-9,
    7.229_434_249_182_665e-10,
    8.061_710_142_281_779e-11,
    7.913_393_099_943_723e-12,
    6.815_736_617_676_78e-13,
    5.132_426_716_589_49e-14,
    3.365_624_762_437_814e-15,
    1.913_476_326_965_035e-16,
    9.385_589_781_827_253e-18,
    3.950_069_964_503_411e-19,
    1.417_749_517_827_512e-20,
    4.309_970_276_292_175e-22,
    1.101_257_519_845_548e-23,
    2.344_617_755_608_987e-25,
    4.118_544_154_638_23e-27,
    5.902_246_763_596_448e-29,
    6.812_008_916_553_065e-31,
    6.237_449_498_812_101e-33,
    4.452_440_579_683_377e-35,
    2.426_862_352_250_487e-37,
    9.852_971_481_049_687e-40,
    2.891_078_872_318_428e-42,
    5.906_162_708_112_362e-45,
    8.012_874_597_503_97e-48,
    6.789_575_424_396_417e-51,
    3.308_173_010_849_252e-54,
    8.250_964_876_440_456e-58,
    8.848_728_128_298_018e-62,
    3.064_894_889_844_417e-66,
    1.988_708_229_330_752e-71,
    6.049_567_152_238_783e-78,
];

/* roots of legendre polynomial of order 50
 * sympy.integrals.quadrature.import gauss_legendre(50, 16)[0] */
const WB_X_LEGENDRE: [f64; 50] = [
    -9.988_664_044_200_71e-1,
    -9.940_319_694_320_907e-1,
    -9.853_540_840_480_06e-1,
    -9.728_643_851_066_922e-1,
    -9.566_109_552_428_079e-1,
    -9.366_566_189_448_78e-1,
    -9.130_785_566_557_919e-1,
    -8.859_679_795_236_13e-1,
    -8.554_297_694_299_461e-1,
    -8.215_820_708_593_359e-1,
    -7.845_558_329_003_993e-1,
    -7.444_943_022_260_685e-1,
    -7.015_524_687_068_223e-1,
    -6.558_964_656_854_394e-1,
    -6.077_029_271_849_502e-1,
    -5.571_583_045_146_501e-1,
    -5.044_581_449_074_642e-1,
    -4.498_063_349_740_388e-1,
    -3.934_143_118_975_651e-1,
    -3.355_002_454_194_374e-1,
    -2.762_881_937_795_32e-1,
    -2.160_072_368_760_418e-1,
    -1.548_905_899_981_459e-1,
    -9.317_470_156_008_614e-2,
    -3.109_833_832_718_888e-2,
    3.109_833_832_718_888e-2,
    9.317_470_156_008_614e-2,
    1.548_905_899_981_459e-1,
    2.160_072_368_760_418e-1,
    2.762_881_937_795_32e-1,
    3.355_002_454_194_374e-1,
    3.934_143_118_975_651e-1,
    4.498_063_349_740_388e-1,
    5.044_581_449_074_642e-1,
    5.571_583_045_146_501e-1,
    6.077_029_271_849_502e-1,
    6.558_964_656_854_394e-1,
    7.015_524_687_068_223e-1,
    7.444_943_022_260_685e-1,
    7.845_558_329_003_993e-1,
    8.215_820_708_593_359e-1,
    8.554_297_694_299_461e-1,
    8.859_679_795_236_13e-1,
    9.130_785_566_557_919e-1,
    9.366_566_189_448_78e-1,
    9.566_109_552_428_079e-1,
    9.728_643_851_066_922e-1,
    9.853_540_840_480_06e-1,
    9.940_319_694_320_907e-1,
    9.988_664_044_200_71e-1,
];

/* weights for legendre polynomial of order 50
 * sympy.integrals.quadrature.import gauss_legendre(50, 16)[1] */
const WB_W_LEGENDRE: [f64; 50] = [
    2.908_622_553_155_141e-3,
    6.759_799_195_745_401e-3,
    1.059_054_838_365_097e-2,
    1.438_082_276_148_557e-2,
    1.811_556_071_348_939e-2,
    2.178_024_317_012_479e-2,
    2.536_067_357_001_239e-2,
    2.884_299_358_053_52e-2,
    3.221_372_822_357_802e-2,
    3.545_983_561_514_615e-2,
    3.856_875_661_258_768e-2,
    4.152_846_309_014_77e-2,
    4.432_750_433_880_328e-2,
    4.695_505_130_394_843e-2,
    4.940_093_844_946_632e-2,
    5.165_570_306_958_114e-2,
    5.371_062_188_899_625e-2,
    5.555_774_480_621_252e-2,
    5.718_992_564_772_838e-2,
    5.860_084_981_322_245e-2,
    5.978_505_870_426_546e-2,
    6.073_797_084_177_022e-2,
    6.145_589_959_031_666e-2,
    6.193_606_742_068_324e-2,
    6.217_661_665_534_726e-2,
    6.217_661_665_534_726e-2,
    6.193_606_742_068_324e-2,
    6.145_589_959_031_666e-2,
    6.073_797_084_177_022e-2,
    5.978_505_870_426_546e-2,
    5.860_084_981_322_245e-2,
    5.718_992_564_772_838e-2,
    5.555_774_480_621_252e-2,
    5.371_062_188_899_625e-2,
    5.165_570_306_958_114e-2,
    4.940_093_844_946_632e-2,
    4.695_505_130_394_843e-2,
    4.432_750_433_880_328e-2,
    4.152_846_309_014_77e-2,
    3.856_875_661_258_768e-2,
    3.545_983_561_514_615e-2,
    3.221_372_822_357_802e-2,
    2.884_299_358_053_52e-2,
    2.536_067_357_001_239e-2,
    2.178_024_317_012_479e-2,
    1.811_556_071_348_939e-2,
    1.438_082_276_148_557e-2,
    1.059_054_838_365_097e-2,
    6.759_799_195_745_401e-3,
    2.908_622_553_155_141e-3,
];

/* Fitted parameters for optimal choice of eps
 * Call: python _precompute/wright_bessel.py 4 */
const WB_A: [f64; 6] = [0.410_37, 0.308_33, 6.995_2, 18.382, -2.856_6, 2.112_2];

fn wright_bessel_integral<const LOG_WB: bool>(a: f64, b: f64, x: f64, eps_max: f64) -> f64 {
    /* 5. Integral representation
     *
     * K(a, b, x, r) = exp(-r + x * r^(-a) * cos(pi*a)) * r^(-b)
     *               * sin(x * r^(-a) * sin(pi*a) + pi * b)
     * P(eps, a, b, x, phi) = exp(eps * cos(phi) + x * eps^(-a) * cos(a*phi))
     *                      * cos(eps * sin(phi) - x * eps^(-a) * sin(a*phi)
     *                        + (1-b)*phi)
     *
     * Phi(a, b, x) = 1/pi * int_eps^inf K(a, b, x, r) * dr
     *              + eps^(1-b)/pi * int_0^pi P(eps, a, b, x, phi) * dphi
     *
     * for any eps > 0.
     *
     * Note that P has a misprint in Luchko (2008) Eq. 9, the cos(phi(beta-1)) at
     * the end of the first line should be removed and the −sin(phi(beta−1)) at
     * the end of the second line should read +(1-b)*phi.
     * This integral representation introduced the free parameter eps (from the
     * radius of complex contour integration). We try to choose eps such that
     * the integrand behaves smoothly. Note that this is quite diffrent from how
     * Luchko (2008) deals with eps: he is either looking for the limit eps -> 0
     * or he sets (silently) eps=1. But having the freedom to set eps is much more
     * powerful for numerical evaluation.
     *
     * As K has a leading exp(-r), we factor this out and apply Gauss-Laguerre
     * quadrature rule:
     *
     * int_0^inf K(a, b, x, r+eps) dr = exp(-eps) int_0^inf exp(-r) Kmod(.., r) dr
     *
     * Note the shift r -> r+eps to have integation from 0 to infinity.
     * The integral over P is done via a Gauss-Legendre quadrature rule.
     *
     * Note: Hardest argument range is large z, large b and small eps.
     */

    /* We use the free choice of eps to make the integral better behaved.
     * 1. Concern is oscillatory behaviour of P. Therefore, we'd like to
     *    make the change in the argument of cosine small, i.e. make arc length
     *    int_0^phi sqrt(1 + f'(phi)^2) dphi small, with
     *    f(phi) = eps * sin(phi) - x * eps^(-a) * sin(a*phi) + (1-b)*phi
     *    Proxy, make |f'(phi)| small.
     * 2. Concern is int_0 K ~ int_0 (r+eps)^(-b) .. dr
     *    This is difficult as r -> 0  for large b. It behaves better for larger
     *    values of eps.
     */

    // Minimize oscillatory behavoir of P
    let mut eps = WB_A[0] * b * (-0.5 * a).exp()
        + (WB_A[1] + 1.0 / (1.0 + a) * x.ln() - WB_A[2] * (-WB_A[3] * a).exp()
            + WB_A[4] / (1.0 + (WB_A[5] * a).exp()))
        .exp();

    if a >= 4.0 && x >= 100.0 {
        eps += 1.0; // This part is hard to fit
    }

    // Large b
    if b >= 8.0 {
        /* Make P small compared to K by setting eps large enough.
         * int K ~ exp(-eps) and int P ~ eps^(1-b) */
        eps = eps.max(b.powf(-b / (1. - b)) + 0.1 * b);
    }

    // safeguard, higher better for larger a, lower better for tiny a.
    eps = eps.min(150.);
    eps = eps.max(3.); // 3 seems to be a pretty good choice in general.
    // Unlike in xsf, the caller may cap the radius further.
    eps = eps.min(eps_max);

    // We factor out exp(-exp_term) from wb_Kmod and wb_P to avoid overflow of
    // exp(..).
    let mut exp_term = 0.0_f64;
    // From the exponent of K:
    let r = WB_X_LAGUERRE[50 - 1]; // largest value of x used in wb_Kmod
    let x_r_a = x * (r + eps).powf(-a);
    exp_term = exp_term.max(x_r_a * cephes_cospi(a));
    // From the exponent of P:
    let x_eps_a = x * eps.powf(-a);
    // phi = 0  =>  cos(phi) = cos(a * phi) = 1
    exp_term = exp_term.max(eps + x_eps_a);
    // phi = pi  => cos(phi) = -1
    exp_term = exp_term.max(-eps + x_eps_a * cephes_cospi(a));

    let mut res1 = 0.0;
    let mut res2 = 0.0;

    for k in 0..50 {
        res1 += WB_W_LAGUERRE[k] * wb_Kmod(-exp_term, eps, a, b, x, WB_X_LAGUERRE[k]);
        // y = (b-a)*(x+1)/2.0 + a  for integration from a=0 to b=pi
        let y = PI * (WB_X_LEGENDRE[k] + 1.0) / 2.0;
        res2 += WB_W_LEGENDRE[k] * wb_P(-exp_term, eps, a, b, x, y);
    }
    res1 *= (-eps).exp();
    // (b-a)/2.0 * np.sum(w*func(y, *args), axis=-1)
    res2 *= FRAC_PI_2;
    res2 *= eps.powf(1.0 - b);

    let sum = res1 + res2;
    // Unlike in xsf, combine an overflowing scale and positive integral in log space.
    if LOG_WB || (exp_term >= EXP_INF && sum > 0.0) {
        let log_sum = if !LOG_WB && sum < PI * f64::MIN_POSITIVE {
            sum.ln() - PI.ln()
        } else {
            (sum / PI).ln()
        };
        // logarithm of Wright's function
        let log = exp_term + log_sum;
        if LOG_WB { log } else { log.exp() }
    } else {
        // Remember the factored out exp_term from wb_Kmod and wb_P
        exp_term.exp() / PI * sum
    }
}

fn wright_bessel_t<const LOG_WB: bool>(a: f64, b: f64, x: f64) -> f64 {
    /* Compute Wright's generalized Bessel function for scalar arguments.
     *
     * According to [1], it is an entire function defined as
     *
     * .. math:: \Phi(a, b; x) = \sum_{k=0}^\infty \frac{x^k}{k! \Gamma(a k + b)}
     *
     * So far, only non-negative values of rho=a, beta=b and z=x are implemented.
     * There are 5 different approaches depending on the ranges of the arguments:
     *
     * 1. Taylor series expansion in x=0 [1], for x <= 1.
     *    Involves gamma funtions in each term.
     * 2. Taylor series expansion in x=0 [2], for large a.
     * 3. Central-moment expansion around u0 = b + a*x, for small a (unlike in xsf: Taylor in a=0).
     * 4. Asymptotic expansion for large x [3, 4].
     *    Suitable for large x while still small a and b.
     * 5. Integral representation [5], in principle for all arguments.
     *
     * References
     * ----------
     * [1] https://dlmf.nist.gov/10.46.E1
     * [2] P. K. Dunn, G. K. Smyth (2005), Series evaluation of Tweedie exponential
     *     dispersion model densities. Statistics and Computing 15 (2005): 267-280.
     * [3] E. M. Wright (1935), The asymptotic expansion of the generalized Bessel
     *     function. Proc. London Math. Soc. (2) 38, pp. 257-270.
     *     https://doi.org/10.1112/plms/s2-38.1.257
     * [4] R. B. Paris (2017), The asymptotics of the generalised Bessel function,
     *     Mathematica Aeterna, Vol. 7, 2017, no. 4, 381 - 406,
     *     https://arxiv.org/abs/1711.03006
     * [5] Y. F. Luchko (2008), Algorithms for Evaluation of the Wright Function for
     *     the Real Arguments' Values, Fractional Calculus and Applied Analysis 11(1)
     *     http://sci-gems.math.bas.bg/jspui/bitstream/10525/1298/1/fcaa-vol11-num1-2008-57p-75p.pdf
     */
    if a.is_nan() || b.is_nan() || x.is_nan() {
        return f64::NAN;
    }
    if a < 0.0 || b < 0.0 || x < 0.0 {
        return f64::NAN;
    }
    if x.is_infinite() {
        if a.is_infinite() || b.is_infinite() {
            return f64::NAN;
        }
        return f64::INFINITY;
    }
    if a.is_infinite() || b.is_infinite() {
        return f64::NAN; // or 0
    }
    if a >= RGAMMA_ZERO || b >= RGAMMA_ZERO {
        return f64::NAN;
    }
    if x == 0.0 {
        // return rgamma(b)
        if !LOG_WB {
            return rgamma(b);
        }
        // logarithm of Wright's function
        return -lgam(b);
    }
    if a == 0.0 {
        // return exp(x) * rgamma(b)
        if !LOG_WB {
            return exp_rgamma(x, b);
        }
        // logarithm of Wright's function
        return x - lgam(b);
    }

    // Unlike in xsf, gate on eta = (a s)^2 (x + 1). The Gaussian estimate eta^4 / 384 of the n = 8
    // term is eps at eta = (384 eps)^(1/4), the limit for u0 >= 0.5 with s = max(1, ln u0, 1/u0).
    // For shifted u0 < 0.5, s = 1 and the limit is eps^(1/4) = 2^-13. The sampled n >= 9 remainders
    // stay below 0.6 eps.
    let small_a_eta = (384.0 * f64::EPSILON).sqrt().sqrt();
    let ax = a * x;
    let t = ax * a;
    if t + a * a <= small_a_eta {
        // Unlike in xsf, compensate b + ax with two_sum (exact for addition of the rounded ax;
        // product rounding in ax and O((delta s)^2), O(delta t s^3) terms are omitted).
        let (u0, delta) = two_sum(b, ax);
        let (s, eta_max) = if u0 < 0.5 {
            (1.0, pow2(-13))
        } else {
            (u0.ln().max(1.0 / u0).max(1.0), small_a_eta)
        };
        if (t + a * a) * (s * s) <= eta_max && (delta * s).abs() <= SQRT_EPSILON {
            return wb_small_a::<LOG_WB>(a, x, u0, delta, t);
        }
    }

    if x <= 2.0 {
        // 18 term Taylor Series for x <= 1 => error mostly smaller 5e-14
        // 20 term Taylor Series for x <= 2 => error mostly smaller 1e-12 to 1e-13
        let nstop = if x <= 1.0 { 18 } else { 20 };
        if LOG_WB {
            // Split off the k=0 term to keep the accuracy when Phi is close to 1.
            let t0 = rgamma(b);
            let tail = wb_series::<true>(a, b, x, nstop);
            if tail < t0 {
                return -crate::loggamma(b) + (tail / t0).ln_1p();
            }
            // Unlike in xsf, use ln_1p for t0 >= 0.5 to avoid rounding t0 + tail near 1.
            return ln_add(t0, tail);
        }
        return wb_series::<false>(a, b, x, nstop);
    }
    if a >= 5.0 {
        // Taylor series around the approximate maximum term.
        return wb_large_a::<LOG_WB>(a, b, x);
    }
    let a1 = 1.0 + a;
    let Z = (a * x).powf(1.0 / a1);
    // Unlike in xsf, if the series around the maximum term is affordable, the asymptotic expansion
    // only for Z >= 14 (1 + a) + 4 b^2 / (1 + a): its error grows with a and b^2 / Z, up to 3e-4 at
    // xsf's threshold.
    let series = Z / a <= 1e8;
    let b2 = b * b / a1;
    if Z >= 14.0 + 0.5 * b2 && (!series || Z >= 14.0 * a1 + 4.0 * b2) {
        /* Asymptotic expansion in Z = (a*x)^(1/(1+a)) up to 8th term 1/Z^8.
         * For 1/Z^k, the highest term in b is b^(2*k) * a0 / (2^k k! (1+a)^k).
         * As a0 is a common factor to all orders, this explains a bit the
         * domain of good convergence set above.
         * => precision ~ 1e-11 but can go down to ~1e-8 or 1e-7
         * Note: We ensured a <= 5 as this is a bad approximation for large a. */
        return wb_asymptotic::<LOG_WB>(a, b, x);
    }
    // Unlike in xsf, the series around the maximum term where the integral loses accuracy (large
    // b, or large Z and x), with about 20 √k_max ≤ 20 √(Z / a) terms. This includes
    // xsf's NaN domain a in [0.5, 1.8], b >= 100, x >= 1e5.
    if (b >= 80.0 || (Z >= PEAK_SERIES_MIN_Z && x >= 200.0)) && series {
        return wb_large_a::<LOG_WB>(a, b, x);
    }
    // For a ≤ 1, cos(a*φ) decreases on [0, π].
    // At r = 1 + Z + b >= Z, the phase slope r - a*x/r^a + 1 - b is positive.
    // Unlike in xsf, cap the radius at this bound within the series budget.
    let eps_max = if a <= 1.0 && series && Z < PEAK_SERIES_MIN_Z && x >= EXP_INF {
        1.0 + Z + b
    } else {
        f64::INFINITY
    };
    wright_bessel_integral::<LOG_WB>(a, b, x, eps_max)
}

/// Wright's generalized Bessel function $\Phi(a, b; x)$
///
/// This function is defined as [^DLMF]:
///
/// $$
/// \Phi(a, b; x) = \sum_{k=0}^\infty {x^k \over k! \ \Gamma(a k + b)} ,
/// $$
///
/// where $\Gamma$ is the [Gamma function](crate::gamma). Only non-negative `a`, `b`, and `x` are
/// supported.
///
/// Corresponds to [`scipy.special.wright_bessel`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.wright_bessel.html
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.46.E1>.
///
/// # See also
/// - [`log_wright_bessel`]: natural logarithm of this function
#[must_use]
#[inline]
pub fn wright_bessel(a: f64, b: f64, x: f64) -> f64 {
    wright_bessel_t::<false>(a, b, x)
}

/// Natural logarithm of [`wright_bessel`]
///
/// Corresponds to [`scipy.special.log_wright_bessel`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.log_wright_bessel.html
///
/// # Definition
///
/// $$
/// \ln \Phi(a, b; x) = \ln \sum_{k=0}^\infty {x^k \over k! \ \Gamma(a k + b)}
/// $$
///
/// where $\Gamma$ is the [Gamma function](crate::gamma) [^DLMF]. Only non-negative `a`, `b`, and
/// `x` are supported.
///
/// # See also
/// - [`wright_bessel`]: Wright's generalized Bessel function $\Phi(a, b; x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.46.E1>.
#[must_use]
#[inline]
pub fn log_wright_bessel(a: f64, b: f64, x: f64) -> f64 {
    wright_bessel_t::<true>(a, b, x)
}
