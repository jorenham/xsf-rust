use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4};
use core::hint;
use num_complex::{Complex64, c64};

use crate::DENORM_MIN;

fn hypu((a, b, x): (f64, f64, f64)) -> f64 {
    xsf::hypu(a, b, x)
}

fn hyp1f1((a, b, x): (f64, f64, f64)) -> f64 {
    xsf::hyp1f1(a, b, x)
}

fn hyp1f1_complex((a, b, z): (f64, f64, Complex64)) -> Complex64 {
    xsf::hyp1f1(a, b, z)
}

/// The real and imaginary parts of `hyp1f1(a, b, z)`, where the sign of a zero part is ignored
fn hyp1f1_parts(input: (f64, f64, Complex64)) -> [f64; 2] {
    let w = hyp1f1_complex(input);
    // `-0.0 + 0.0` is `+0.0`
    [w.re + 0.0, w.im + 0.0]
}

xsref::tests! {
    // the table is called "hyperu" instead of "hypu"
    test_hypu: "hyperu", "d_d_d-d", |x| xsf::hypu(x[0], x[1], x[2]);
}

#[test]
fn test_hypu_tiny_x_negative_b() {
    // Arb at the binary64 inputs (jorenham/xsf-rust#2252).
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((73.0, -126.0 - 1e-6, 1e-120), 6.015_719_262_688_127e-162),
            ((73.0, -126.5, 1e-229), 4.792_019_767_436_462e-162),
            ((73.25, -126.5, 1e-308), 1.274_069_615_914_216e-162),
        ],
    );
    let (input, expected) = ((137.0, -126.5, 1e-120), 2.387_294_227_2e-313);
    let actual = hypu(input);
    assert!((actual - expected).abs() <= DENORM_MIN, "{input:?}: got {actual:e}");
}

#[test]
fn test_hypu_tiny_a() {
    // mpmath (scipy/xsf#350)
    xsref::assert_cases(
        hypu,
        5e-16,
        &[
            ((1e-17, 0.5, 100.0), 1.0),
            ((-1e-17, 0.5, 100.0), 1.0),
            ((-1.0 + f64::EPSILON / 2.0, 0.5, 200.0), 199.499_999_999_999_9),
        ],
    );

    // Arb (scipy/xsf#436)
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            ((1e-20, 0.5, 50.0), 1.0),
            ((1e-15, 0.5, 50.0), 0.999_999_999_999_996_1),
            ((1e-20, 0.5, 40.0), 1.0),
            ((-1e-20, -0.5, 30.0), 1.0),
        ],
    );

    // Arb (scipy/xsf#459)
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((1e-20, 10.0, 0.01), 408.762_021_103_157_6),
            ((-1e-20, 15.0, 0.1), -6_934.305_358_080_271),
            ((1e-30, 30.0, 1.0), 1.859_511_646_545_143_5),
            ((1e-40, 20.0, 0.002), 1.223_736_600_747_381e27),
        ],
    );

    // Arb; 1.2014, 0.99999999996, and 1.00028382 in xsf
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((7.5e-16, 6.0, 0.0024), 1.226_735_389_035_132),
            ((-2.9e-14, 28.0, 4.55), 0.997_697_971_141_589_2),
            ((2.387e-14, 6.0, 0.01834), 1.000_282_508_087_199),
        ],
    );

    // Arb, near b = 2; 1.1332942, 160.62366, 24.321023, and 0.71354002 in xsf
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            ((2e-14, 2.0 - 2e-12, 1.5e-13), 1.133_333_333_326_205_4),
            ((8e-14, 2.0 - 3e-14, 5e-16), 160.999_999_999_844),
            ((1e-13, 2.0 + 1e-15, 5e-15), 21.000_000_000_005_023),
            ((-3e-13, 2.0 - 1e-14, 1e-12), 0.699_999_999_991_843_7),
        ],
    );

    // Arb, near integer b > 2; 100.97221, -8.7183826e10, 3.1884856e30, -4.2000327e45,
    // 2.4406707e33, and -3.6770736e16 in xsf
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((1e-10, 3.0 - 1e-12, 1e-6), 101.000_200_005_729_76),
            ((-5e-16, 3.0 - 4e-15, 7.5e-14), -88_888_888_887.891_33),
            ((2e-13, 4.0 - 1e-13, 5e-15), 3.199_999_999_989_569_5e30),
            ((-7e-16, 5.0 + 1e-11, 1e-15), -4.200_000_001_503_388_5e45),
            ((0.3, 40.0 + 1e-10, 2.0), 2.440_613_605_416_168_2e33),
            ((-2.3e-7, 3.0 - 4e-13, 2.5e-12), -3.679_999_511_422_975e16),
        ],
    );

    // Arb; U(a + 1, b, x) overflows, or a step of its recurrence in b (NaN and inf in xsf)
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((0.05, 15.5, 2.5e-21), 6.367_508_711_417_84e307),
            ((0.001, 3.0, 1e-155), 1.000_576_559_744_994e307),
        ],
    );

    // Arb: 1.2125e-13, next to a zero, where DLMF 13.3.9 and the recurrence in a both cancel
    let actual = xsf::hypu(-0.49, 1.999, 0.821_185_784_361_567_1);
    assert!(actual.is_nan() || (actual / 1.212_531_236_482_603_3e-13 - 1.0).abs() < 1e-6);
}

#[test]
fn test_hypu_tiny_a_x_below_b() {
    // Arb, for x < b, where the asymptotic series is 1; 1220.1739 in xsf
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            ((1e-15, 35.0 + 1e-14, 4.0), 1_829.955_866_859_770_1),
            ((-1e-16, 54.0 - 1e-3, 9.3), -50_259.716_622_619_83),
            ((1e-12, 51.0 - 1e-5, 19.0), 1.000_020_655_722_755_4),
            ((4e-15, 28.0 + 1.4e-4, 5.9), 1.000_001_176_181_804),
        ],
    );
}

#[test]
fn test_hypu_tiny_a_x_near_b() {
    // Arb, where the asymptotic series has 9 digits; 0.999995306 and 1.00000089 in xsf
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((1e-6, 690.0, 795.0), 0.999_995_308_569_181_3),
            ((-2e-7, 878.0, 957.0), 1.000_000_887_955_178),
        ],
    );
}

#[test]
fn test_hypu_moderate_x() {
    // Arb values for jorenham/xsf-rust#4260.
    xsref::assert_cases(
        hypu,
        4e-16,
        &[
            ((0.1, 0.5, 9.0), 0.797_831_004_821_012_3),
            ((0.25, 1.5, 9.0), 0.581_175_588_665_585_9),
            ((1.0, 0.5, 4.0), 0.189_291_800_075_301_7),
            ((1.0, 1.0, 3.0), 0.262_083_740_255_318_5),
            ((0.3, -171.5, 30.0), 0.203_345_904_740_927_92),
        ],
    );
}

#[test]
fn test_hypu_continued_fraction() {
    // Arb
    xsref::assert_cases(
        hypu,
        3e-15,
        &[
            ((4.75, 1.0, 1.0), 0.001_822_814_036_723_543),
            ((6.25, -12.0, 2.5), 1.163_713_402_814_674_8e-8),
            ((3.0, -8.0, 2.5), 0.000_465_282_355_904_522_94),
            ((10.1, -6.0, 1.0), 6.440_739_666_195_676e-12),
            // recurrences in b
            ((-5.25, -5.0, 15.0), 2_006_239.380_110_565_8),
            ((3.5, 260.5, 11.0), 8.480_907_579_814_196e246),
            // Γ(a + 1) overflows
            ((180.0, 175.5, 20.0), 2.237_494_797_726_174_5e-240),
            // e^(x / 2) is large, and U is small
            ((47.0, -108.0, 1222.0), 3.124_309_363_426_098e-148),
        ],
    );
}

#[test]
fn test_hypu_asymptotic_rest() {
    // Arb
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((-0.5, -0.2, 23.0), 4.867_535_184_365_178),
            ((1.7, 4.1, 24.0), 0.004_960_893_578_866_342),
            ((-1.47, 8.55, 29.7), 85.260_245_956_481_5),
            ((-9.112, -6.114, 35.32), 69_321_500_777_749.29),
            // The terms of the asymptotic series grow again, so that it can't be used.
            ((-34.7, -31.7, 6.5), 2.906_614_935_283_133_3e29),
            // The terms still grow where all of them are negligible.
            ((1e-17, 1095.5, 1000.0), 1.000_000_000_000_000_7),
            // The terms have the same sign, and are only small as a is.
            ((2e-15, 1_000_000.5, 1_000_001.0), 0.999_999_999_999_987_4),
            // x^-a overflows, but not its product with the series.
            ((-133.8, -130.7, 202.3), 3.467_691_476_627_037_5e307),
        ],
    );
}

#[test]
fn test_hypu_x0_b_above_one() {
    let inf = f64::INFINITY;
    for (a, b, expected) in [
        (-3.0, 2.5, -39.375),
        (0.0, 2.0, 1.0),
        (-2.0, 1.5, 3.75),
        (0.5, 2.0, inf),
        (-4.0, 1e306, inf),
        (-3.0, 1e306, -inf),
        (-2_147_483_648.5, 2.0, -inf),
    ] {
        assert_eq!(xsf::hypu(a, b, 0.0), expected, "{a}, {b}");
    }
}

#[test]
fn test_hypu_x0_avoids_spurious_overflow() {
    for (b, expected) in [
        (3.963_977_462_531_003, 1.797_693_134_862_310_1e308),
        (3.963_977_462_531_003_6, 1.797_693_134_862_313_3e308),
    ] {
        let actual = xsf::hypu(-168.0, b, 0.0);
        assert!(actual.is_finite());
        assert_eq!(actual, expected);
    }
    assert_eq!(xsf::hypu(-48.0, 2_642_222.449_665_45, 0.0), f64::INFINITY);
    assert_eq!(xsf::hypu(-57.0, 255_817.313_947_899_88, 0.0), f64::NEG_INFINITY);
}

#[test]
fn test_hypu_x0() {
    // DLMF 13.2.7
    xsref::assert_cases(hypu, 1e-15, &[((0.0, 3.42, 0.0), 1.0)]);
    // (-75 - 1.4e-14)_204 = 1.36e311
    assert_eq!(xsf::hypu(-204.0, -75.000_000_000_000_01, 0.0), f64::INFINITY);
    let actual = [-3.0, -2.0].map(|a| xsf::hypu(a, f64::INFINITY, -0.0));
    assert_eq!(actual, [f64::NEG_INFINITY, f64::INFINITY]);
    // exact; finite, but the product (b + m - 1) ... b over- or underflows (0 for 1e-300 in xsf)
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((-172.0, 0.015_625, 0.0), 2.120_016_193_072_081_3e307),
            ((-200.0, 1e-300, 0.0), 3.943_289_336_823_953e72),
            ((-170.0, 1e-310, 0.0), 4.269_068_009_004_692e-6),
            ((-172.0, 1e-310, 0.0), 0.124_101_807_021_766_4),
        ],
    );

    // mpmath, Gamma(1 - b) / Gamma(a - b + 1) (DLMF 13.2.22); 0 in xsf
    xsref::assert_cases(
        hypu,
        1e-14,
        &[((-1.5, -0.500_000_000_000_000_9, 0.0), 7.871_276_301_443_317e-16)],
    );
}

#[test]
fn test_hypu_huge_a() {
    // NaN without ~2^31 iterations, like in xsf
    assert!(xsf::hypu(-2_147_483_649.0, 1.0, 1.0).is_nan());
    assert!(xsf::hypu(1.0, f64::INFINITY, 1.0).is_nan());
    // 1 in xsf
    assert!(xsf::hypu(-2_147_483_648.0, 1.0, 1.0).is_nan());
}

#[test]
fn test_hypu_huge_b() {
    // Arb; took 5 s and 90 s, or was wrong (2 and -1.3e9), like in xsf (and 16 s for the inf)
    xsref::assert_cases(
        hypu,
        1e-12,
        &[
            ((-2.0, 1e9, 2.0), 9.999_999_97e17),
            ((1.0, 2_147_483_648.0, 2_147_483_648.0), 2.704_487_856_590_993_5e-5),
            ((-1.0, 2_147_483_648.0, 2.0), -2_147_483_646.0),
            ((0.0, 1e10, 2.0), 1.0),
        ],
    );
    assert_eq!(xsf::hypu(1.5, 2_147_483_647.5, 2.0), f64::INFINITY);
    assert_eq!(xsf::hypu(1.0, 1001.0, 2.0), f64::INFINITY);
    // no method is accurate here (Arb: 1e-6), like in xsf
    assert!(xsf::hypu(1.0, -1e6, 0.5).is_nan());
}

#[test]
fn test_hypu_neg_a() {
    // mpmath; NaN in xsf
    xsref::assert_cases(
        hypu,
        1e-11,
        &[
            ((-9.6, 8.22, 29.4), 26_083_742_718.484_07),
            ((-0.5, 0.0, 2.0), 1.568_794_902_417_112),
            ((-95.93, 0.2502, 322.25), -6.372_049_560_642_321e217),
            ((-150.5, 0.3, 50.0), 2.060_433_058_188_866_4e273),
        ],
    );
}

#[test]
fn test_hypu_neg_a_large_b() {
    // mpmath; NaN in xsf, and with the sign wrong if `chgul` ignores that its sum is small
    xsref::assert_cases(
        hypu,
        1e-7,
        &[
            ((-8.5, 99.1, 81.0), -9_737_194_064.088_581),
            ((-8.2, 94.2, 74.6), -4_550_121_582.442_501),
        ],
    );

    // Arb: -2.6e7458, instead of a wrong 1 from `chgul`
    let actual = xsf::hypu(-4.2e-66, 26.000_000_000_000_018, 1e-300);
    assert_eq!(actual, f64::NEG_INFINITY);
}

#[test]
fn test_hypu_large_neg_a_large_b() {
    // mpmath; NaN in xsf
    xsref::assert_cases(
        hypu,
        1e-8,
        &[
            ((-70.1, 45.4, 11.4), -8.440_298_308_670_45e121),
            ((-60.2, 30.6, 10.0), -1.875_196_314_005_285_6e96),
            ((-150.3, 60.1, 30.0), 4.672_086_732_836_285e291),
            ((-2.4, 98.3, 29.8), -3.999_673_741_113_012e20),
        ],
    );
}

#[test]
fn test_hypu_near_neg_int_a_large_b() {
    // Arb; the recurrence in b is unstable past b = x
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            ((-12.0 + 4e-15, 814.0 + 4e-7, 503.0), 4.674_522_817_861_417e33),
            (
                (-35.999_999_999_999_986, 839.121_528_298_220_1, 341.787_507_068_174_76),
                1.639_705_546_420_114e146,
            ),
            (
                (-6.000_000_000_000_011_5, 682.626_481_969_116_4, 257.665_363_374_949_04),
                -1.628_654_466_723_514_6e93,
            ),
        ],
    );

    // Arb; by `chgus` with its prefactors in log scale, where the recurrence in b is unstable too
    // (-8.76e71 and 1.39e56)
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            (
                (-43.999_999_999_999_97, 19.879_646_794_531_492, 0.164_247_209_584_363_92),
                4.055_452_862_354_479_6e71,
            ),
            (
                (-5.000_000_000_000_002, 72.000_168_440_354_41, 2.888_910_315_901_288_8),
                1.147_991_418_568_042_2e56,
            ),
        ],
    );
}

#[test]
fn test_hypu_near_neg_int_a_near_int_b() {
    // Arb; the recurrences cancel
    xsref::assert_cases(
        hypu,
        1e-12,
        &[
            ((-19.000_000_000_8, 53.000_000_000_000_01, 8.135), -3.056_876_399_114_331_6e32),
            ((-28.000_000_000_02, 46.999_999_999_999_99, 6.08), 1.019_360_476_564_849_5e48),
            ((-14.0001, 188.000_000_01, 31.3), -9.205_550_268_883_144e84),
            ((-32.999_999, 175.07, 33.0), -7.608_192_581_627_743e97),
            // and U oscillates in x
            ((-47.000_022_594_2, 9.89, 2.81), -8.112_367_063_864_991e61),
            ((-14.999_961_583_7, 38.62, 19.86), -2.861_855_322_538_491e16),
            ((-22.000_000_1, 9.000_000_1, 2.5), 1.318_838_540_222_160_1e24),
        ],
    );
}

#[test]
fn test_hypu_near_neg_int_a_huge_b() {
    // Arb; by `chgul`, as there is no recurrence in b for b >= 1000
    xsref::assert_cases(hypu, 1e-11, &[((-5.0 + 1e-13, 1200.1, 1050.0), -46_724_726_946.010_12)]);
}

#[test]
fn test_hypu_near_neg_int_a_rec_b_overflow() {
    // Arb; near overflow, the part of U from the first starting value of the recurrence in b can
    // overflow, which must not hide how much the two cancel, so that `chgus` is retried (here the
    // recurrence is 3.4e-9 and 1.1e-9 off)
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            (
                (-58.000_080_848_060_54, 65.259_112_576_234_39, 0.005_429_928_612_241_075),
                -4.057_422_336_633_695_6e307,
            ),
            (
                (-27.000_016_740_254_77, 74.120_011_730_487_78, 0.003_473_108_486_769_075),
                1.247_004_067_344_291_8e307,
            ),
        ],
    );
}

#[test]
fn test_hypu_large_a_rec_b_scaled() {
    // Arb; by the recurrence in b, whose estimate of the cancellation of its starting values must
    // not overflow (for the first) or underflow (for the second, which starts from 1.9e-310)
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((150.0, 71.000_000_000_000_01, 0.0005), 5.300_938_642_354_42e68),
            (
                (171.593_147_790_543_47, 111.000_000_000_229_19, 0.021_056_558_171_103_76),
                2.493_295_096_359_109e52,
            ),
        ],
    );
}

#[test]
fn test_hypu_near_neg_int_a_small_x() {
    // Arb; 9.8e-9 and 6.9e-12 off by the recurrence in a, whose step to a near 0 cancels
    // (-2159.9538 for the first in xsf)
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((-2.000_000_1, 4.999_999_999_9, 0.004_85), -2_159.997_821_507_856),
            ((-2.000_000_1, 2.999_999_999_9, 0.004_85), 11.952_552_198_173_894),
        ],
    );

    // Arb; 3.6e-12 off by the recurrence in a, which underestimated its rounding errors (NaN in
    // xsf)
    xsref::assert_cases(hypu, 1e-13, &[((-169.13, 0.986_37, 0.0116), 7.407_921_790_935_49e302)]);
}

#[test]
fn test_hypu_zero_start_b() {
    // Arb; the starting values of the recurrence in b underflow to 0
    xsref::assert_cases(hypu, 1e-13, &[((180.0, 180.5, 0.5), 8.082_524_508_929_245e52)]);
}

#[test]
fn test_hypu_poly() {
    // mpmath; -6.90e95, 7.04e186, and NaN in xsf
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            ((-60.0, 30.0, 10.0), -6.398_262_182_829_726e95),
            ((-100.0, -5.01, 46.6), -8.235_589_936_550_95e165),
            ((-95.0, 15.0, 0.004), -1.614_746_581_537_901e165),
        ],
    );

    // mpmath; 3.27e96 and 5.35e190 in xsf
    xsref::assert_cases(
        hypu,
        1e-8,
        &[
            ((-60.5, 30.5, 10.0), 8.123_216_159_896_29e95),
            ((-100.5, 40.5, 20.0), -4.104_645_857_033_403e177),
        ],
    );

    // Arb (jorenham/xsf-rust#4352); relative errors of 5e-12, 9e-12, 4e-10, 1e-12, and inf before
    xsref::assert_cases(
        hypu,
        2e-14,
        &[
            ((-12.0, 16.0, 4.878), 17_956_693_287_269.17),
            ((-14.0, 10.0, 2.451), -83_898_502_600_118.61),
            ((-80.0, -12.999_99, 0.1778), -9.467_934_076_595_436e97),
            ((-120.0, 0.0, 0.031_62), 2.822_549_190_125_635_5e195),
            ((-1.0, 2.5, 1e300), 1e300),
            // x^(1-b) is subnormal (exact rational sums)
            ((-120.0, -84.0, 0.000_16), -5.318_157_504_150_2e-253),
            ((-170.0, -160.0, 0.01), -9.555_613_945_576_912e-303),
        ],
    );
}

#[test]
fn test_hypu_poly_rounded() {
    // Arb; a - b + 1 rounds to an integer n <= 0 that it isn't, so U isn't the polynomial of n
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            ((-41.5, -9.499_999_999_999_996, 0.01), 3.457_054_166_467_876_3e25),
            (
                (-91.220_878_184_567_61, -30.220_878_184_567_614, 0.003_424_066_749_045_187),
                1.686_881_284_975_158_9e100,
            ),
            (
                (-57.325_279_439_759_16, -12.325_279_439_759_154, 0.007_836_746_477_758_269),
                -1.071_537_677_821_328_2e49,
            ),
            (
                (-71.410_561_758_249_66, -30.410_561_758_249_66, 0.001_208_869_644_849_045_3),
                3.145_557_125_921_138e66,
            ),
        ],
    );

    // Arb; for an integer a, U is the polynomial of a (DLMF 13.2.7)
    xsref::assert_cases(
        hypu,
        1e-13,
        &[((-91.0, -7.000_000_000_000_001, 1.5), 2.103_429_582_028_915_4e131)],
    );

    // Arb; the representable neighbors of b = -26 must retain the last terms.
    let x = 0.106_487_567_336_884_2;
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            ((-73.0, -26.000_000_000_000_004, x), 1.064_395_514_461_791_3e70),
            ((-73.0, -26.0, x), 1.879_562_635_411_726_4e51),
            ((-73.0, -25.999_999_999_999_996, x), -1.064_395_514_461_795_6e70),
        ],
    );

    // Arb recurrence at the exact inputs. Scaling by x^73 can underflow, or
    // the inverse powers can overflow before the scale is applied.
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            ((-73.0, -26.000_000_000_000_004, DENORM_MIN), 7.884_041_973_434_29e69),
            ((-73.0, -26.0, DENORM_MIN), 0.0),
            ((-73.0, -25.999_999_999_999_996, DENORM_MIN), -7.884_041_973_434_323e69),
            ((-73.0, -26.000_000_000_000_004, 1e-10), 7.884_041_975_647_887e69),
            ((-73.0, -26.0, 1e-10), 4.105_215_404_714_555e-193),
            ((-73.0, -25.999_999_999_999_996, 1e-10), -7.884_041_975_647_919e69),
            ((-73.0, -26.000_000_000_000_004, 2.0_f64.powi(-13)), 7.886_744_592_520_984e69),
            ((-73.0, -26.0, 2.0_f64.powi(-13)), 8.947_884_638_069_326e-29),
            ((-73.0, -25.999_999_999_999_996, 2.0_f64.powi(-13)), -7.886_744_592_521_015e69),
        ],
    );

    // Arb; d is negligible here, and the result with it less accurate than the polynomial of n
    xsref::assert_cases(
        hypu,
        1e-13,
        &[(
            (-172.200_760_242_633_46, -22.200_760_242_633_46, 9.877_946_432_208_7),
            1.121_373_992_140_344_8e298,
        )],
    );

    // Arb; as above, but the result with d is by the recurrence in b, where it cancels
    xsref::assert_cases(
        hypu,
        1e-8,
        &[(
            (-171.983_731_640_276_7, -6.983_731_640_276_682, 0.013_765_992_676_810_33),
            5.402_798_766_765_826e291,
        )],
    );
    xsref::assert_cases(
        hypu,
        1e-11,
        &[(
            (-172.923_920_271_527_18, -8.923_920_271_527_182, 0.060_322_070_225_586_23),
            -2.534_992_095_566_762_6e294,
        )],
    );
}

#[test]
fn test_hypu_poly_overflow() {
    // Beyond 2^53, a and b have no exact unit steps.
    xsref::assert_nan(hypu, &[(-1e20, -1e-20, 1e-50)]);

    // Arb: 1.46e336, -1.38e338, and -2.24e367; -inf, inf, and NaN in xsf
    assert_eq!(xsf::hypu(-181.0, 1.0, 30.2), f64::INFINITY);
    assert_eq!(xsf::hypu(-182.0, 1.0, 30.0), f64::NEG_INFINITY);
    assert_eq!(xsf::hypu(-197.0, 1.0, 0.5), f64::NEG_INFINITY);

    // Arb; NaN and inf in xsf
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            ((-171.0, 1.0, 0.5), -1.277_404_819_038_795_2e308),
            ((-168.0, 2.0, 30.0), 9.572_203_868_570_836e307),
        ],
    );

    // Arb: 2.88e468; -inf in xsf
    assert_eq!(xsf::hypu(-237.0, -107.25, 101.0), f64::INFINITY);

    // Arb; 0, -0, inf, and inf in xsf
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            ((-176.75, -143.75, 0.003), 2.692_507_169_282_326e-295),
            ((-277.625, -199.625, 0.0329), -3.854_488_043_803_876e-115),
            ((-157.8125, 33.1875, 8.75), -3.436_886_227_248_617_6e301),
            ((5.125, 330.125, 14.9), 3.387_267_647_106_950_4e303),
        ],
    );

    // Arb: 3.80e-83005 and 3.59e201603; NaN in xsf
    assert_eq!(xsf::hypu(100_000.0, 200_002.0, 1000.0), 0.0);
    assert_eq!(xsf::hypu(150_000.0, 300_002.0, 100.0), f64::INFINITY);
}

#[test]
fn test_hypu_poly_neg_x() {
    // Arb; NaN in xsf
    xsref::assert_cases(
        hypu,
        1e-15,
        &[
            ((-1.0, 1.0, -2.0), -3.0),
            ((-2.0, 0.5, -2.0), 10.75),
            ((-5.0, -2.5, -0.75), -4.368_164_062_5),
            ((-10.0, 3.0, -12.5), 33_403_670_103_769.36),
            ((-20.0, -7.0, -4.0), 1.994_095_811_191_436_7e20),
            ((-20.0, 15.25, -40.0), 8.460_350_778_395_577e36),
            ((-6.0, -12.0, -30.0), 175_366_080.0),
            ((-12.0, 1.5, -1e-200), 1_930_140_034.332_275_4),
            ((-3.0, -1.0, -1e-100), -3e-200),
            ((-1.0, -1e-17, -1e-20), 9.99e-18),
            ((-1.0, 2_f64.powi(-54), -1e-30), -5.551_115_123_125_883e-17),
            ((-168.0, -0.25, -1e-200), -8.528_457_732_357_997e298),
            ((-1.0, -2.0, -1e-309), 2.0),
            ((-1.0, -2.0, -1e-310), 2.0),
            ((-2_147_483_648.0, -2_147_483_647.0, -1.0), 1.0),
        ],
    );

    // Arb: 2.22e450 and -7.30e452
    assert_eq!(xsf::hypu(-200.0, 1.0, -50.0), f64::INFINITY);
    assert_eq!(xsf::hypu(-201.0, 1.0, -50.0), f64::NEG_INFINITY);
    // Arb: 4.00e614, and the leading term
    assert_eq!(xsf::hypu(-2.0, -8e307, -1e308), f64::INFINITY);
    assert_eq!(xsf::hypu(-2.0, -1e308, f64::NEG_INFINITY), f64::INFINITY);
    // (b)_m = m! overflows
    assert_eq!(xsf::hypu(-2_147_483_647.0, 1.0, -0.5), f64::NEG_INFINITY);

    // Arb: 3.12e122 and 1.92e14 (the terms cancel), and 1.04e456588 (too many terms)
    assert!(xsf::hypu(-100.0, -0.999_999_999_999_999_1, -4.235_917_535_723_103_5e-10).is_nan());
    assert!(xsf::hypu(-40.0, -40.0 * 2_f64.powi(-58), -2_f64.powi(-58)).is_nan());
    assert!(xsf::hypu(-100_002.0, -100_003.0, -1.0).is_nan());
    assert!(xsf::hypu(-2_147_483_647.0, -1.0, -4.0).is_nan());
    // Arb: -inf and 5e-324 after rounding, which the error bound can't decide
    assert!(xsf::hypu(-1.0, 9.979_201_547_673_601e291, -f64::MAX).is_nan());
    assert!(xsf::hypu(-12.0, -11.0, -1.078_275_047_102_112_5e-27).is_nan());

    // the polynomials of degree 0, also for an infinite `b`, and with the terms `j >= 1` zero
    assert_eq!(xsf::hypu(0.0, f64::INFINITY, f64::NEG_INFINITY), 1.0);
    assert_eq!(xsf::hypu(-9_007_199_254_740_992.0, -9_007_199_254_740_991.0, -1.0), 1.0);
    // infinite `b` otherwise
    assert!(xsf::hypu(-100_001.0, f64::INFINITY, -1.0).is_nan());

    // not real
    assert!(xsf::hypu(0.5, 1.0, -2.0).is_nan());
}

#[test]
fn test_hypu_small_a() {
    // mpmath; 0.045763206, 0.067619064, and 7.5410439102e-4 in xsf
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            ((1.1, 0.5, 15.0), 0.045_763_173_934_103_04),
            (
                (1.088_244_511_969_767_5, -2.443_990_400_454_129_7, 7.704_068_190_231_311),
                0.067_618_993_534_387_55,
            ),
            ((2.5, 0.5, 15.0), 0.000_754_104_391_072_057_4),
        ],
    );

    // Arb; 0.0831444376 in xsf
    xsref::assert_cases(hypu, 1e-13, &[((3.5, 0.0, 0.002), 0.083_144_400_245_006_18)]);
}

#[test]
fn test_hypu_digits() {
    // Arb; 0.1098838166, 0.2518536383, and 0.9378950474 in xsf
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            ((0.8, 0.95, 15.0), 0.109_883_867_556_135_05),
            ((0.5, 0.7, 15.0), 0.251_853_637_950_820_1),
            ((0.03, -0.001, 7.5), 0.937_895_047_309_956_8),
        ],
    );

    // Arb; -48.29100258 in xsf
    xsref::assert_cases(hypu, 1e-10, &[((-8.36, 0.9956, 7.86), -48.291_009_037_510_32)]);

    // Arb; still finite if `chgubi` fails (NaN with 15 digits)
    xsref::assert_cases(hypu, 1e-13, &[((0.3, 172.0, 100.0), 122_292_314.484_337_23)]);

    // Arb; `chgul` has all digits here, but claimed only 10
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            ((-36.0, -32.2, 16.2), -1.512_832_103_737_844e44),
            ((-39.0, 23.5, 10.0), 1.358_838_881_564_021_4e54),
        ],
    );
}

#[test]
fn test_hypu_chgus() {
    // mpmath; 3.07e67 and 6.13e-197 (poles of Gamma(a) and Gamma(1 + a - b)) in xsf
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            ((-28.0, 97.6, 0.0055), 1.766_091_302_349_042e57),
            ((-74.2, -71.2, 0.0017), 5.933_445_224_488_155e-197),
        ],
    );

    // mpmath; 501.62007 and 902602731 (near the poles of Gamma(b)) in xsf
    xsref::assert_cases(
        hypu,
        1e-10,
        &[
            ((-2.17, -1.9977, 16.7), 501.620_214_189_965_45),
            ((-7.5, -6.999_996, 15.0), 902_731_434.181_382_9),
        ],
    );

    // Arb; -8.59e8 and 1.1254 (near the poles of Gamma(b)) in xsf
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            ((3.0, 1e-12, 1.5), 0.012_613_223_506_698_312),
            ((-1.9, -0.999_999_999_6, 0.9), 1.081_954_303_595_999_8),
        ],
    );

    // Arb; the terms of the two series in `chgus` cancel here, so that their sum barely changes
    // long before it converges
    xsref::assert_cases(hypu, 1e-13, &[((10.0, 1e-17, 0.5), 1.141_388_465_789_265_9e-8)]);

    // Arb; a - b + 1 is about 0, so that the rounding error of a - b matters
    xsref::assert_cases(hypu, 1e-13, &[((-1.015, -0.015, 37.2), 39.273_633_589_830_38)]);

    // mpmath: -4.41e397 and 3.70e388; NaN in xsf
    assert_eq!(xsf::hypu(-14.2, 95.7, 0.0028), f64::NEG_INFINITY);
    assert_eq!(xsf::hypu(0.41, 93.1, 0.002), f64::INFINITY);

    // mpmath; inf in xsf
    xsref::assert_cases(
        hypu,
        1e-13,
        &[((100.2, 95.7, 0.000_426_150_094_022_470_2), 1.797_665_191_584_464_4e308)],
    );

    // Arb; here r2 is subnormal, but negligible (the terms of r1 overflow if scaled by 1/|r2|)
    xsref::assert_cases(
        hypu,
        1e-15,
        &[
            ((1.0, -0.01, 1e-307), 0.990_099_009_900_990_1),
            ((1.2, -0.01, 1e-307), 0.897_529_488_896_726_7),
            ((2.0, -0.01, 1e-307), 0.492_586_572_090_044_8),
        ],
    );
}

#[test]
fn test_hypu_chgus_sinpi() {
    // Arb; 2.17835e279, 5.0010e199, and 7.52252e149 (sin(pi b) near an integer b) in xsf
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((0.2, 2.0 - 1e-12, 1e-280), 2.178_248_840_713_436_5e279),
            ((3.0, 2.0 + 1e-12, 1e-200), 5.000_000_002_299_904e199),
            ((2.5, 2.0 - 1e-10, 1e-150), 7.522_527_521_252_041e149),
        ],
    );
}

#[test]
fn test_hypu_chgus_gamma_poles() {
    // Arb; 0.850016, 0.729927, 3.86817017062829e-23, 8.2206319e32, and 1.3849818e92 in xsf
    // (Gamma(b) or Gamma(2 - b) near a pole)
    xsref::assert_cases(
        hypu,
        5e-15,
        &[
            ((0.3, -1.0 + 1e-14, 1e-100), 0.857_109_621_959_464_5),
            ((-0.15, -1.0 + 2e-16, 1e-280), 1.057_517_111_631_981_5),
            ((22.0, -1.0 - 3e-15, 1.6e-14), 3.868_170_170_629_289_4e-23),
            ((20.0, 3.0 - 1e-9, 1e-25), 8.220_634_769_930_943e32),
            ((24.4, 6.0 - 7e-10, 1.8e-23), 1.384_981_943_556_528_2e92),
        ],
    );
}

#[test]
fn test_hypu_chgus_rounding() {
    // Arb; 1.381478037678 and 3.443455701978e64 in xsf. Here chgus has fewer digits than it would
    // claim without the rounding of 1 + a - b (first) and of its terms (second).
    xsref::assert_cases(
        hypu,
        5e-14,
        &[
            (
                (0.001_540_284_073_910_872_3, 0.999_999_968_212_571_8, 3.409_133_030_522_77e-108),
                1.381_478_037_771_745_5,
            ),
            ((-50.3, 1.001, 0.999_999_999_999_999_9), 3.443_455_703_062_540_5e64),
        ],
    );
}

#[test]
fn test_hypu_chgus_ln_prefactors() {
    // Arb; by `chgus` with its prefactors in log scale, near a pole of Gamma(a), where gamma2(a) is
    // 3.6e-4 off (first), where U overflows (second, 2.1e364), and where the next term of r2
    // overflows (third)
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            (
                (-127.000_000_000_017_27, 33.542_329_647_346_07, 0.075_731_757_201_253_32),
                1.213_066_519_523_452_2e274,
            ),
            (
                (-165.000_000_035_423_2, 37.311_632_646_547_174, 0.106_767_894_167_570_57),
                f64::INFINITY,
            ),
            (
                (-112.999_999_777_333_51, 54.637_463_742_778_04, 0.074_055_281_066_504_95),
                -2.736_401_559_956_598e307,
            ),
        ],
    );

    // Arb; the same, where the recurrence in b is 1e-3 off, with fewer than `ID_MIN` digits
    xsref::assert_cases(
        hypu,
        1e-14,
        &[(
            (-115.999_999_998_708_15, 32.399_975_307_852_856, 0.001_329_101_958_466_425_9),
            9.622_613_230_757_687e304,
        )],
    );
}

#[test]
fn test_hypu_chguit_unconverged() {
    // Arb; here the quadrature in chguit doesn't converge, so that chgu keeps chgus
    xsref::assert_cases(
        hypu,
        2e-9,
        &[
            ((25.5, -1e-14, 1e-10), 1.270_443_779_292_559_8e-26),
            ((25.5, 1e-10, 1e-6), 1.270_106_821_887_141e-26),
            ((25.5, 2.000_000_000_1, 1e-6), 3.238_802_988_847_028e-19),
        ],
    );
}

#[test]
fn test_hypu_chguit_overflow() {
    // Arb; 2.11429e88, 2.80252e44, 5.5268225094e227, NaN, and NaN in xsf (inf before the
    // integral without x^(1 - b) in `chguit`, as Gamma(a) U, or t^(a-1) in it, overflows)
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((20.0, 7.0 - 2e-11, 6e-18), 2.114_360_915_592_612e88),
            ((21.7, 5.0 + 2e-11, 1.8e-16), 2.802_512_228_456_701_7e44),
            ((13.2, 8.0 - 1.2e-7, 4e-34), 5.526_822_512_984_652e227),
            ((29.4, 85.76, 0.0032), 2.852_274_462_640_627_7e307),
            ((26.8, 16.0 - 4e-14, 3.3e-22), 6.940_743_519_297_277e306),
        ],
    );
}

#[test]
fn test_hypu_b_near_zero() {
    // mpmath (scipy/xsf#533)
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            ((2.5, -1e-12, 15.0), 0.000_707_019_879_343_321_6),
            ((0.75, -1e-13, 3.0), 0.324_157_202_834_937_1),
            ((2.5, 1e-12, 15.0), 0.000_707_019_879_343_501_9),
        ],
    );
}

#[test]
fn test_hypu_b_near_one() {
    // Arb; 45.474459, 258.47514, 231.697, -2.911784, -169.7466186, 124.033632, and 1.0000000005
    // in xsf
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((1.0 - 1e-10, 1.0 - 1e-10, 1e-20), 45.474_486_089_040_32),
            ((1.5, 1.0 + 1e-10, 1e-100), 258.475_097_127_408_1),
            ((0.3, 1.0 + 1e-12, 1e-300), 231.692_340_668_562_74),
            ((-0.5, 1.0 - 1e-12, 1e-5), -2.911_763_413_684_127_5),
            ((-2.8125, 1.000_001, 3.5e-87), -169.746_618_603_492_12),
            ((3.5, 1.0 - 5e-9, 1e-180), 124.033_634_780_699_4),
            ((2.1e-11, 1.000_000_15, 3.2e-25), 1.000_000_001_184_435_9),
        ],
    );
}

#[test]
fn test_hypu_b_near_one_recurrence() {
    // Arb; through the recurrence in a, where the relative condition number of U in a is 6e6
    xsref::assert_cases(
        hypu,
        1e-9,
        &[((-5.1, 0.999_999_999_999, 0.329_999), -0.000_200_046_396_593_785_78)],
    );
}

#[test]
fn test_hypu_b_near_one_cancel() {
    // Arb; 0.00354666023, -0.00410532296, -0.192757095, and 7.119e172 in xsf (the two series of
    // DLMF 13.2.42 cancel, here also near zeros of U)
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            (
                (-0.056_635_517_479_212_36, 1.000_000_039_777_816_4, 1.417_381_804_653_536_6e-8),
                0.003_546_661_069_829_69,
            ),
            (
                (-0.063_925_708_762_279_1, 0.999_999_999_035_314_8, 9.429_167_746_765_604e-8),
                -0.004_105_300_291_470_05,
            ),
            (
                (-4.083_168_773_834_823, 0.999_987_773_001_151_6, 4.969_885_307_388_012e-7),
                -0.192_757_094_020_925_53,
            ),
        ],
    );

    xsref::assert_cases(
        hypu,
        3e-12,
        &[(
            (-108.048_671_397_557_14, 0.999_999_999_949_052_2, 9.822_176_387_052_842e-12),
            7.106_291_122_209_209e172,
        )],
    );

    // Arb; near a pole of Gamma(a)
    xsref::assert_cases(hypu, 5e-15, &[((-168.02, 0.9983, 1e-38), -1.435_814_008_821_082_3e302)]);

    // Arb; at a pole of Gamma(a), where a - (b - 1) rounds to a
    xsref::assert_cases(
        hypu,
        5e-15,
        &[((-168.0, 1.000_000_000_000_015, 1e-38), 2.526_075_744_973_415_8e302)],
    );

    // Arb; at large |a| and |b - 1|
    xsref::assert_cases(hypu, 5e-15, &[((-166.125, 1.0099, 1e-4), 9.921_163_464_098_675e297)]);

    // Arb; 1e-2 <= |b - 1| < 2e-2, where the series cancel too (1.0e-13, 1.9e-13 and 1.5e-12 off
    // in xsf)
    xsref::assert_cases(
        hypu,
        2e-15,
        &[
            ((-9.02, 0.9883, 1e-11), -224_960.382_251_122_97),
            (
                (-19.999_999_999_512_784, 0.982_396_189_761_965_6, 9.401_094_988_206_325e-8),
                2.283_020_666_022_678e18,
            ),
            ((-152.22, 1.0118, 3.75e-4), 1.734_174_831_273_375e267),
        ],
    );

    // Arb; the other methods are more accurate here
    xsref::assert_cases(
        hypu,
        5e-15,
        &[
            ((165.0, 1.0099, 0.01), 3.703_508_884_277_675e-295),
            ((16.5, 0.994, 0.1), 2.397_573_509_052_701_8e-14),
            ((0.3, 0.9955, 6.7), 0.558_249_828_304_120_8),
        ],
    );

    // Arb; the recurrence in a has 10 digits, the sum 13 (but estimates 11)
    xsref::assert_cases(
        hypu,
        1e-13,
        &[(
            (-152.571_517_551_837_93, 0.997_562_922_686_568_3, 0.001_997_420_588_184_022),
            1.190_151_804_933_915_8e266,
        )],
    );

    // Arb; where 1/Gamma(a) underflows, by `chgus` with its prefactors in log scale
    xsref::assert_cases(hypu, 1e-14, &[((171.625, 1.009, 1e-20), 2.790_460_095_786_538_4e-307)]);
}

#[test]
fn test_hypu_b_one_small_a() {
    // Arb; 0.0121547807106452, -0.147635975145256, and -3.5403980739e-5 in xsf (DLMF 13.3.7
    // cancels near the zeros of U)
    xsref::assert_cases(
        hypu,
        3e-14,
        &[
            (
                (-0.040_066_081_206_398_19, 1.0, 1.186_782_123_234_391_8e-11),
                0.012_154_780_710_647_068,
            ),
            (
                (-0.031_365_424_999_681_31, 1.0, 6.961_552_106_224_565e-17),
                -0.147_635_975_145_240_85,
            ),
        ],
    );

    // Arb; the relative condition numbers of U in a are 3e4 and 7e4
    xsref::assert_cases(
        hypu,
        2e-11,
        &[
            (
                (-0.017_884_036_913_673_778, 1.0, 3.002_462_249_449_102e-25),
                -3.540_398_072_921_225e-5,
            ),
            (
                (-0.038_610_143_988_774_756, 1.0, 3.383_438_104_338_344e-12),
                -1.325_756_475_271_633_5e-5,
            ),
        ],
    );
}

#[test]
fn test_hypu_b_near_int() {
    // Arb; 0.084043687, 1.3983195, 0.0034193771, 3.4728082e-7, and 7.3899616e-6 in xsf
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((11.5, 2.0 + 2e-13, 1e-6), 0.084_027_749_274_997_87),
            ((10.3, 2.0 - 1e-14, 1e-6), 1.395_660_734_247_923_6),
            ((5.5, 1e-14, 5e-4), 0.003_419_492_016_194_043_8),
            ((8.9, -1.0 - 3e-12, 4e-6), 3.484_572_598_279_22e-7),
            ((6.9, -2.0 - 3e-15, 6e-6), 6.899_556_502_797_434e-6),
        ],
    );

    // Arb; 59304.064, 1.4934268e262, and 6.8120873e74 in xsf (NaN before the recurrence in b)
    xsref::assert_cases(
        hypu,
        5e-14,
        &[
            ((32.0, 4.0 - 6e-14, 1.6e-13), 59_381.105_544_359_43),
            ((25.0, 4.0 + 5e-13, 6e-96), 1.492_349_603_031_082_9e262),
            ((90.0, 3.0 + 3e-14, 3e-106), 6.730_761_625_464_286e74),
        ],
    );
}

#[test]
fn test_hypu_large_a() {
    // Arb (jorenham/xsf-rust#3215)
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((172.5, 60.5, 1e-5), 3.503_018_183_853_481e66),
            ((171.0, 10.5, 1.0), 1.395_373_811_907_109_8e-307),
            ((173.0, 2.000_000_000_000_000_4, 1e-15), 4.684_825_811_862_038_6e-297),
            ((178.0, 2.0, 3e-15), 9.515_965_500_716_105e-309),
            ((180.0, 11.0, 0.56), 5.7e-323),
        ],
    );

    // mpmath; NaN in xsf
    xsref::assert_cases(hypu, 1e-13, &[((79.2, 8.12, 3.28), 2.837_981_244_377_152_2e-124)]);

    // Arb; by the asymptotic series, where chgus and chguit overflow, or chgus has too few digits
    xsref::assert_cases(
        hypu,
        1e-11,
        &[
            ((172.0, 173.000_000_000_000_03, 50.0), 5.986_310_706_507_632e-293),
            ((171.0, 172.000_000_000_000_03, 50.0), 2.993_155_353_253_815_5e-291),
        ],
    );
}

#[test]
fn test_hypu_large_b() {
    // mpmath; 2.84e-8 and -614.4 in xsf
    xsref::assert_cases(
        hypu,
        1e-11,
        &[
            ((3.69, -87.59, 20.53), 2.845_728_132_149_186_6e-8),
            ((-1.28, 70.68, 126.76), 171.372_404_205_867_78),
        ],
    );

    // Arb; 6.526, -0.04274, and NaN in xsf, where x^(1 - b) underflows in `chgus`
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((0.0013, 148.6, 205.0), 0.994_721_980_416_835_8),
            ((0.94, 165.43, 139.13), 1.829_378_809_443_741_5),
            ((-16.24, 143.86, 191.27), -9.510_439_577_470_078e24),
        ],
    );

    // Arb; 1.0000000026, 1.00000036, 1.000001, and 0.9999999976 in xsf, where the terms of the
    // second series in `chgus` grow until j ~ x
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((-5e-10, 162.4, 94.0), 0.898_935_414_508_470_5),
            ((-1e-7, 167.5, 133.0), 0.999_994_633_555_940_3),
            ((-4e-7, 171.5, 163.6), 1.000_000_405_055_020_2),
            ((-1.24e-13, 143.69, 204.76), 1.000_000_000_000_514),
        ],
    );

    // Arb; 6.52e-237, 2.6069004e-98, 1.58498e-174, 1.466e-196, and -1.207e-253 in xsf, where the
    // terms of the second series in `chgus` grow again after j = b - 1
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((149.6, 146.67, 39.25), 7.905_260_961_079_413e-242),
            ((73.61, 79.99, 23.51), 2.606_902_923_039_754_6e-98),
            ((119.57, 116.57, 26.86), 1.584_879_429_039_851e-174),
            ((123.77, 128.58, 42.47), 5.762_982_455_359_295e-200),
            ((150.8, 157.76, 53.95), 1.954_035_627_593_264e-258),
        ],
    );

    // Arb; 1.0e-282 and NaN in xsf, where the r2 terms of `chgus` underflow before they grow again
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((164.9, 168.900_01, 55.0), 6.671_445_339_859_178e-286),
            ((164.9, 168.91, 57.5), 4.012_537_078_507_572_6e-289),
        ],
    );

    // Arb; 1.029_625_838e-306, 7.489_818_350e-304, 4.094_197_594e-310, 5.499e-312, and 1.77e-314 in
    // xsf, where x^(1 - b) in `chgus` is subnormal (the last three correctly rounded)
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((145.5, 150.5, 129.43), 1.029_625_833_883_920_1e-306),
            ((124.5, 129.5, 275.4), 7.489_818_349_462_037e-304),
        ],
    );
    let actual = [
        xsf::hypu(100.5, 103.5, 1200.0),
        xsf::hypu(136.5, 141.5, 193.68),
        xsf::hypu(165.5, 170.5, 81.07),
    ];
    assert_eq!(actual, [4.094_197_596_010_1e-310, 5.531_686_062_314e-312, 1.054_496_25e-314]);
}

#[test]
fn test_hypu_large_neg_b() {
    // mpmath; 25.65 and 2.203e6 in xsf
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            ((0.2, -138.4, 40.4), 0.354_135_821_455_708_52),
            ((-0.4, -141.6, 43.9), 8.085_089_469_342_279),
        ],
    );
}

#[test]
fn test_hypu_large_neg_b_gamma_overflow() {
    // Arb; 1.498e-226, 3.47e-287, -2.36e-303, -4.65e-207, and -2.96e-314 in xsf, where
    // Gamma(1 + a - b) overflows in `chgus`
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((115.7, -62.2, 4.86), 5.280_753_643_679_679e-243),
            ((142.4, -28.5, 0.39), 3.384_055_764_610_558_4e-280),
            ((115.2, -67.99, 0.51), 3.099_375_276_064_330_5e-241),
            ((96.94, -85.08, 6.1), 8.380_400_275_246_349e-209),
        ],
    );
    // (correctly rounded)
    assert_eq!(xsf::hypu(163.0, -15.99, 0.18), 3.405_301_615e-315);
}

#[test]
fn test_hypu_kummer_overflow() {
    // Arb; NaN or inf in xsf, where U(a - b + 1, 2 - b, x) or x^(1 - b) over- or underflows
    xsref::assert_cases(
        hypu,
        1e-12,
        &[
            ((-7.0, -7.0, 1e-187), 5040.0),
            ((-1.25, -4.0, 1e-219), 5.426_195_543_094_943),
            ((0.5, -100.0, 0.01), 0.099_621_961_951_682_32),
            ((-107.0, -173.0, 0.006), 6.809_106_301_661_743e220),
            ((-0.5, -300.0, 2.0), 17.385_389_278_273_84),
            ((0.25, -250.0, 100.0), 0.231_064_916_158_941_04),
            ((-0.0015, -170.625, 1.5), 1.007_756_643_938_103_8),
        ],
    );

    // Arb; still from `chgus`, as the integral misses the near-singularity at s = x if 0 < b < 1
    xsref::assert_cases(
        hypu,
        1e-8,
        &[((0.999_999_99, 0.999_999_99, 1e-200), 459.938_742_565_798_5)],
    );
}

#[test]
fn test_hypu_kummer_gamma_overflow() {
    // Arb; NaN in xsf, where Gamma(a - b + 1) overflows (the integral in log space loses about
    // |b| ln|b| eps)
    xsref::assert_cases(
        hypu,
        1e-10,
        &[
            ((0.5, -1000.0, 1.0), 0.031_595_130_627_487_096),
            ((-0.5, -1000.0, 0.1), 31.628_310_992_571_297),
            ((-2.5, -10_000.0, 10.0), 10_023_139_114.893_204),
            ((0.25, -100_000.0, 100.0), 0.056_219_994_922_400_35),
        ],
    );
}

#[test]
fn test_hypu_int_b() {
    // Arb; NaN, NaN, NaN, and 4.534890e-44 (from `chgubi`) in xsf
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            ((13.5, 25.0, 0.005), 2.541_392_992_138_2e68),
            ((1.0, -26.0, 0.02), 0.037_008_569_781_592_95),
            ((25.0, 2.0, 5.0), 5.851_475_774_467_137e-33),
            ((30.0, -10.0, 2.0), 4.534_945_524_706_779e-44),
        ],
    );

    // Arb; 20.24, 1.0210079, -2.5019, -11.2, and 4.17144e16 in xsf (`a - n`, `gamma2`, and
    // `psi_spec` lose digits near the poles of Gamma(a))
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((-2.0 + 1e-15, 4.0, 0.157), 18.454_649_000_001_735),
            ((2.1e-10, 6.0, 0.048), 1.021_005_617_856_604_2),
            ((-1.0 + 1e-13, 3.0, 0.5), -2.500_000_000_000_773_5),
            ((-1.0 + 1e-14, 12.0, 2.4), -9.600_000_000_047_481),
            ((-16.0 - 1e-14, -16.0, 7.6), 4.171_421_288_044_156e16),
        ],
    );

    // Arb; 1.00502, 1.00161, and 0.999999997 in xsf (x^-n underflows in `chgubi`)
    xsref::assert_cases(
        hypu,
        2e-14,
        &[
            ((-1e-3, 160.0, 150.0), 1.000_521_817_125_236_8),
            ((-3e-4, 165.0, 212.0), 1.001_171_575_012_627),
            ((-2e-8, 152.0, 139.0), 0.999_999_992_869_047_8),
        ],
    );

    // Arb; 5.9e-4, 0.4382008983836371, and 0.5039275260563122 in xsf (`a - n` loses the low
    // digits of `a` in `chgubi`)
    xsref::assert_cases(
        hypu,
        8e-15,
        &[
            ((0.936, 150.0, 170.0), 0.046_627_861_862_793_184),
            ((0.3, 140.0, 150.0), 0.438_200_898_383_651_9),
            ((0.43, 111.0, 106.9), 0.503_927_526_056_324_3),
        ],
    );

    // Arb; 0, inf, 0, 0, and NaN in xsf (n! overflows in `chgubi` for n > 170)
    xsref::assert_cases(
        hypu,
        5e-14,
        &[
            ((0.936, 172.0, 197.0), 0.039_699_178_704_971_555),
            ((1.5, 173.0, 3.0), 2.401_138_892_408_052_4e228),
            ((5.5, 172.0, 150.0), 3.952_873_928_825_523e-6),
            ((1.5, -170.0, 2.0), 4.384_667_341_835_304_7e-4),
            ((1.5, -175.0, 2.0), 4.201_507_804_107_285_5e-4),
        ],
    );

    // Arb; NaN in xsf, where x^-n and hm3 in `chgubi` under- and overflow
    xsref::assert_cases(
        hypu,
        1e-14,
        &[((15.000_000_000_013_445, 864.0, 721.784_972_617_366_9), 2.869_995_870_011_826_5e-17)],
    );

    // Arb; the over- and underflows aren't NaN
    assert_eq!(xsf::hypu(171.61, 1.0, 2.0), 0.0);
    assert_eq!(xsf::hypu(-3.0 + 1e-15, 999.0, 1e-300), f64::NEG_INFINITY);
    assert_eq!(xsf::hypu(-1e10, 10.0, 1e-300), f64::INFINITY);
    assert_eq!(xsf::hypu(-169.0 - 3e-14, 14.0, 4.0), f64::INFINITY);
    assert_eq!(xsf::hypu(-167.0 - 3e-14, -16.0, 385.0), f64::NEG_INFINITY);

    // Arb; still from `chgubi` (11 digits) if `chguit` overflows
    xsref::assert_cases(hypu, 1e-12, &[((150.0, 9.0, 0.1), 2.229_672_231_677_937e-250)]);

    // mpmath; near a zero of U, where `chgubi` has as many estimated digits as the recurrence in
    // `a` (in `b` for the last)
    xsref::assert_cases(
        hypu,
        1e-12,
        &[
            ((-0.271_543_086_172_344_7, 1.0, 0.023_848_456_913_827_66), -7.824_866_488_540_172e-4),
            ((-0.379_759_519_038_076_14, 1.0, 0.084_368_893_787_575_16), 3.360_727_288_593_018e-4),
            ((-41.1575, 1.0, 2.154_434_690_031_882_3e-5), 3.386_947_244_049_369e47),
            ((-28.6575, 4.0, 0.215_443_469_003_188_67), 1.089_830_835_818_625e30),
        ],
    );
}

#[test]
fn test_hypu_int_b_overflow() {
    // Arb; the sign of the overflowing series is lost to cancellation or truncation.
    assert_eq!(xsf::hypu(-161.5, 58.0, 72.0), f64::NEG_INFINITY);
    assert_eq!(xsf::hypu(-99.5, 115.0, 6392.0), f64::INFINITY);
    assert_eq!(xsf::hypu(-146.0 - 3e-14, 163.0, 28.7), f64::INFINITY);

    // Arb; where x^n, the sum that it multiplies in `chgubi`, or Gamma(a) (for the last four) over-
    // or underflow
    xsref::assert_cases(
        hypu,
        1e-14,
        &[
            ((150.0, 3.0, 1e-200), 2.625_414_310_389_023e139),
            ((170.0, 2.0, 1e-310), 234_243.164_524_601_7),
            ((5.5, 999.0, 355.0), 1.187_305_823_643_144e165),
            ((170.5, 701.0, 350.0), 7.685_813_590_383_2e-294),
            ((172.5, 2.0, 1e-310), 0.614_855_825_106_415_4),
            ((172.5, 701.0, 350.0), 8.708_663_934_780_86e-299),
            ((-172.5, -150.0, 0.03), 4.485_540_746_959_017_7e282),
            ((-175.5, -140.0, 0.01), -7.551_826_164_911_572e279),
        ],
    );

    // Arb (5.559_687_150_9e-319); a subnormal result, of subnormal terms
    assert_eq!(xsf::hypu(170.5, -5.0, 0.1), 5.559_67e-319);

    // Arb; `chgubi` has 11 digits, and the log form of `chguit` 5
    xsref::assert_cases(hypu, 1e-12, &[((179.975, 16.0, 0.2177), 7.264_974_891_266_849e-308)]);
}

#[test]
fn test_hypu_complex_gammas() {
    // Arb
    xsref::assert_cases(
        |(a, b, z)| xsf::hypu(a, b, z),
        5e-15,
        &[
            // a or b next to integers
            (
                (1f64.next_up(), 3f64.next_up(), c64(-1.45, 0.58)),
                c64(-0.297_618_626_825_829_97, 0.044_960_913_696_253_93),
            ),
            (
                (1.0 + 5.0 * f64::EPSILON, 10f64.next_up(), c64(3.0, 4.0)),
                c64(-0.273_199_204_601_691_4, 0.318_532_448_687_228_3),
            ),
            (
                (-3f64.next_up(), -4.5, c64(-1.0, 0.5)),
                c64(18.500_000_000_000_004, 7.000_000_000_000_002),
            ),
            // a and b next to integers
            (
                (-9.000_000_01, (-3f64).next_up(), c64(0.0014, 0.0008)),
                c64(7.279_678_323_343_329e-6, -7.195_087_573_793_74e-8),
            ),
            (
                (-1e-10, 3f64.next_down(), c64(4e-5, -1e-5)),
                c64(0.948_092_178_924_160_2, -0.027_682_837_393_142_104),
            ),
            // 1/Γ(a), 1/Γ(a - b + 1) or Γ(b) out of range
            (
                (172.5, 9.0, c64(0.001, 0.001)),
                c64(1.891_294_793_597_579_6e-284, -4.427_318_752_099_78e-286),
            ),
            (
                (155.5, -17.0, c64(1.1e-9, 1.4e-9)),
                c64(1.267_805_709_457_806_5e-298, -1.623_537_075_037_783e-306),
            ),
            (
                (300.0, 250.3, c64(0.2, 0.3)),
                c64(7.153_079_924_480_86e-14, -1.963_665_243_165_047_3e-15),
            ),
            (
                (-7.324, 173.7, c64(-6.194, 1.505)),
                c64(-2.078_094_387_804_862_7e172, 6.430_584_416_030_993e171),
            ),
            (
                (0.5, 181.0, c64(2.0, 1.0)),
                c64(4.148_906_287_456_307e264, -4.041_906_589_403_868_5e264),
            ),
            // z^-a out of range
            (
                (79.5, 4000.0, c64(9100.0, 50.0)),
                c64(2.334_234_023_442_190_4e-296, -2.212_348_695_403_866e-296),
            ),
            // integers with z^(1-b) next to underflow
            (
                (-200.0, -41.0, c64(-0.01, 0.012)),
                c64(5.182_990_582_518_851e247, 6.027_978_957_624_095e247),
            ),
            // a tiny a, where 1/a² or 1/a overflows
            ((1e-200, 41.0, c64(1.0, 1.0)), c64(1.0, 4.640_714_974_805_67e-160)),
            (
                (1e-300, 40.0, c64(1e-14, 1e-14)),
                c64(4.987_932_371_774_685e284, 4.987_932_371_774_787e284),
            ),
        ],
    );
    // Arb; 1/Γ(a) near or out of range
    xsref::assert_cases(
        |(a, b, z)| xsf::hypu(a, b, z),
        5e-13,
        &[
            (
                (177.0, 176.5, c64(20.0, 1.0)),
                c64(-1.089_577_315_252_741_4e-232, -8.272_321_023_468_614e-233),
            ),
            (
                (193.4, 103.3, c64(0.5, -8.01)),
                c64(-5.909_275_602_385_229e-291, -1.339_796_994_198_617e-290),
            ),
        ],
    );
    // out of range, by the asymptotic series for a large a, and where a - b + 1 = -185 ends it
    let actual = xsf::hypu((-190f64).next_down(), (-15f64).next_down(), c64(-14.0, -12.0));
    assert_eq!(actual, c64(f64::NEG_INFINITY, f64::INFINITY));
    assert_eq!(xsf::hypu(1100.5, 6.5, c64(-1e4, 1.0)).norm(), 0.0);
    let actual = xsf::hypu(-1300.5, 3.5, c64(-1e4, -1.0));
    assert_eq!(actual, c64(f64::INFINITY, f64::NEG_INFINITY));
    let actual = xsf::hypu(-758.5, -572.5, c64(14.5, -13.1));
    assert_eq!(actual, c64(f64::INFINITY, f64::INFINITY));
}

#[test]
fn test_hypu_complex_cancellation() {
    // Arb; where the series at 0 cancel
    xsref::assert_cases(
        |(a, b, z)| xsf::hypu(a, b, z),
        2e-13,
        &[
            (
                (43.44, -0.5395, c64(-3.352, 3.058)),
                c64(-8.437_750_755_424_734e-60, 9.057_872_900_164_207e-59),
            ),
            (
                (15.13, 96.38, c64(-23.95, -8.74)),
                c64(2.042_078_456_731_428_8e-8, 3.090_920_350_820_643e-8),
            ),
            (
                (-32.73, -55.84, c64(-21.6, -4.93)),
                c64(-1.259_447_034_280_738_2e46, 2.235_178_704_254_592_7e45),
            ),
            (
                (118.2, -31.87, c64(-6.18, 9.12)),
                c64(-1.774_683_951_548_018_7e-227, -2.971_258_477_715_414e-228),
            ),
            (
                (60.0, -8.0, c64(-13.37, -7.7)),
                c64(-2.675_853_160_895_555_6e-94, 7.564_113_902_430_961e-94),
            ),
            (
                (153.5, -28.0, c64(-7.0, 10.0)),
                c64(-7.191_281_278_019_969e-305, 1.229_651_035_863_120_4e-304),
            ),
            (
                (-44.1, 38.97, c64(10.0, 4.5)),
                c64(-9.856_332_935_678_15e72, 1.079_373_536_147_135_2e73),
            ),
            // b next to an integer
            (
                (-20.79, 31.000_02, c64(-5.562, -4.219)),
                c64(7.836_317_513_160_827e34, -2.175_642_849_336_517_7e34),
            ),
            // where the second series at 0 starts before the last terms of the first
            (
                (100.3, -0.49, c64(1e-13, 1e-13)),
                c64(2.479_394_446_295_193e-160, -5.075_126_396_586_287e-171),
            ),
            // next to a polynomial
            (
                ((-21f64).next_up(), -297.4, c64(-291.8, 46.6)),
                c64(-8.854_497_814_025_148e36, 1.369_268_877_168_461e36),
            ),
        ],
    );
    // Arb; a large b
    xsref::assert_cases(
        |(a, b, z)| xsf::hypu(a, b, z),
        1e-11,
        &[
            (
                (2.5, 1000.5, c64(300.0, 200.0)),
                c64(3.268_020_727_554_416_5e136, 2.317_044_522_397_661e137),
            ),
            (
                (29.85, 554.0, c64(-276.2, 232.1)),
                c64(-3.822_807_243_606_631e-88, 3.243_224_648_868_083e-88),
            ),
            (
                (55.5, 8411.5, c64(7110.0, 10.0)),
                c64(-2.440_226_351_204_415e-68, -3.485_732_459_944_988e-68),
            ),
            (
                (1.1, 1e11, c64(1.9e11, 1.0)),
                c64(8.919_350_685_868_652e-13, -1.090_142_861_552_469e-23),
            ),
        ],
    );
}

#[test]
fn test_hypu_complex_continued() {
    // Arb
    xsref::assert_cases(
        |(a, b, z)| xsf::hypu(a, b, z),
        5e-14,
        &[
            // the lower side of the cut
            (
                (5.5, -24.25, c64(-12.75, -0.0)),
                c64(4.131_754_512_432_089_5e-07, 1.477_497_946_343_652e-06),
            ),
            // b = 1, for a tiny z and |z| = -4a
            ((0.5, 1.0, c64(1e-20, 1e-20)), c64(26.242_831_057_099_735, -0.443_113_462_726_379)),
            ((-2.5, 1.0, c64(6.0, 8.0)), c64(-230.593_912_761_510_04, 47.502_111_370_080_05)),
            // where e^z underflows
            (
                (-119.1, -981.1, c64(-736.6, 0.5)),
                c64(4.640_520_378_729_863e+294, 6.288_808_288_786_403e+293),
            ),
            // a subnormal imaginary part
            ((22.5, -43.5, c64(152.5, 1e-314)), c64(2.957_794_066_706_863e-53, -0.0)),
        ],
    );
}

#[test]
fn test_hypu_complex() {
    // Arb; U(1, 2, z) = 1 / z, the positive real axis, both sides of the cut, integer b,
    // near-integer b, polynomials (one where z^(1 - b) underflows), cancellation, a tiny a, a tiny
    // z, the asymptotic expansion for Re z < 0, and an integer b with a cancelling series
    xsref::assert_cases(
        |(a, b, z)| xsf::hypu(a, b, z),
        5e-15,
        &[
            ((1.0, 2.0, c64(1.0, 1.0)), c64(0.5, -0.5)),
            ((1.0, 2.0, c64(2.0, 0.0)), c64(0.5, 0.0)),
            ((0.5, 1.5, c64(-2.0, 0.0)), c64(0.0, -FRAC_1_SQRT_2)),
            ((0.5, 1.5, c64(-2.0, -0.0)), c64(0.0, FRAC_1_SQRT_2)),
            (
                (0.5, 1.5, c64(-2.0, 0.001)),
                c64(1.767_766_676_752_836_8e-4, -0.707_106_714_895_298_9),
            ),
            ((1.5, 3.0, c64(0.5, 2.0)), c64(-0.245_143_318_316_163_84, -0.310_129_854_963_098)),
            ((0.25, 1.0, c64(-3.0, 0.5)), c64(0.576_686_315_779_267_1, -0.520_160_080_560_202)),
            ((2.5, -2.0, c64(1.0, -1.0)), c64(0.012_498_820_458_144_577, 0.008_386_828_037_933_46)),
            ((2.3, 1.7, c64(0.3, -0.4)), c64(0.236_401_890_238_423_34, 0.576_705_640_134_997_4)),
            ((-3.7, 4.2, c64(5.0, 5.0)), c64(908.738_536_197_188_6, 327.668_957_825_912_1)),
            (
                (3.5, -2.5, c64(-200.0, 50.0)),
                c64(-6.941_333_565_370_737e-9, 5.646_257_519_099_916e-9),
            ),
            ((1.5, 2.001, c64(1.0, 1.0)), c64(0.236_307_370_918_181_27, -0.383_368_836_070_029_53)),
            ((-3.0, 2.5, c64(-2.0, 1.0)), c64(-176.375, 112.25)),
            (
                (0.75, -1.25, c64(2.0, -3.0)),
                c64(0.245_769_283_744_310_76, 0.118_410_789_803_037_61),
            ),
            (
                (6.5, -4.5, c64(30.0, -12.0)),
                c64(-7.541_334_419_752_749e-12, 2.339_856_200_516_805_8e-11),
            ),
            (
                (-20.0, 20.0, c64(30.0, 1.0)),
                c64(-5.268_605_230_501_358e23, 5.463_568_653_152_172_6e23),
            ),
            ((-19.5, 20.0, c64(118.0, 1.0)), c64(2.304_787_509_138_055e36, 7.107_945_921_671e35)),
            ((1e-16, 10.0, c64(0.01, 0.01)), c64(128_852.199_620_105_78, -125_983.673_622_004_2)),
            ((1e-12, 20.0, c64(3.0, 1.0)), c64(1.000_015_914_723_631_6, 4.611_432_896_410_744e-5)),
            ((1e-12, 19.99, c64(3.0, 1.0)), c64(1.000_015_489_759_512, 4.536_284_463_195_609e-5)),
            ((-1.0, -1e-16, c64(0.0, 1e-17)), c64(1e-16, 1e-17)),
            (
                (1.2, -20.0, c64(1e-16, 1e-16)),
                c64(0.025_756_242_833_413_73, -1.545_374_570_004_823_7e-19),
            ),
            (
                (1.0, 12.5, c64(-30.0, 5.0)),
                c64(-0.024_172_074_291_216_125, -0.002_944_932_710_312_953_2),
            ),
            (
                (0.5, 120.5, c64(1000.0, 1.0)),
                c64(0.033_688_907_018_739_857, -1.911_530_935_269_585_7e-5),
            ),
            (
                (-20.3, 40.0, c64(-1.0, 0.5)),
                c64(2.219_536_702_839_907_5e60, 3.875_932_468_344_375e57),
            ),
        ],
    );
    // a NaN argument, a series with terms that underflow in between, a huge b, and values that
    // underflow or overflow for a huge |a|
    xsref::assert_nan(
        |(a, b, z)| xsf::hypu(a, b, z),
        &[
            (f64::NAN, 1.0, c64(1.0, 1.0)),
            (-50.000_01, 1651.7, c64(-380.0, -120.0)),
            (-12.85, 3e14, c64(4.8e14, 4e3)),
            (1e11, 1.5, c64(2.0, 1.0)),
            (-199_999.75, 0.5, c64(1.0, 1.0)),
        ],
    );
    // Arb; NaN or accurate
    let (a, b, z) = (0.5, -2e5, c64(0.6, 0.8));
    if !xsf::hypu(a, b, z).is_nan() {
        let expected = c64(0.002_236_060_430_781_703, -4.472_107_445_122_56e-9);
        xsref::assert_cases(|(a, b, z)| xsf::hypu(a, b, z), 5e-15, &[((a, b, z), expected)]);
    }
}

xsref::tests! {
    test_hyp1f1: "hyp1f1", "d_d_cd-cd", |x| xsf::hyp1f1(x[0], x[1], c64(x[2], x[3]));
    test_pmv: "pmv", "d_d_d-d", |x| xsref::with_int(x[0], |m| xsf::assoc_legendre_p(x[1], m, x[2]));
}

#[test]
fn test_pmv_noninteger_degree_large_order_near_series_cutoff() {
    // Regression test: the series for x >= -0.35 was capped at 100 terms, too few for m >= 5.
    //
    // If you want to check the expected values below with mpmath, this is the script:
    //
    // import mpmath
    //
    // mpmath.mp.dps = 50
    //
    // for m, v, x in [(10, 0.3, -0.35), (30, -1.3, -0.35), (20, 40.7, -0.3)]:
    //     print(f"lpmv({x!r}, {m}, {v}) = {float(mpmath.legenp(v, m, x, type=2))!r}")
    let cases = [
        ((10, 0.3, -0.35), -3_660_700.225_705_073_7),
        ((30, -1.3, -0.35), -1.319_865_037_460_332_1e35),
        ((20, 40.7, -0.3), 9.981_574_017_765_641e30),
    ];
    xsref::assert_cases(|(m, v, x)| xsf::assoc_legendre_p(v, m, x), 1e-13, &cases);
}

#[test]
fn test_pmv_sign_at_minus_one() {
    // The sign of -sin(πv) ∞ for m >= 0, and of (-1)^(m+1) Γ(v+m+1) sin(πv) / Γ(v-m+1) ∞ for m < 0.
    let positive = [(-2.5, 1), (-0.5, 0), (-0.5, 1), (1.5, 0), (0.5, -1), (2.5, -1), (1.5, -3)];
    let negative = [(-2.5, -1), (-1.5, 0), (0.5, 0), (0.5, 1), (2.5, 2), (1.5, -1), (2.5, -2)];
    for (v, m) in positive {
        assert_eq!(xsf::assoc_legendre_p(v, m, -1.0), f64::INFINITY, "v = {v}, m = {m}");
    }
    for (v, m) in negative {
        assert_eq!(xsf::assoc_legendre_p(v, m, -1.0), f64::NEG_INFINITY, "v = {v}, m = {m}");
    }
    xsref::assert_nan(|v| xsf::assoc_legendre_p(v, 0, -1.0), &[f64::NAN]);
}

#[test]
fn test_pmv_integer_degree_near_parity_zero() {
    // Arb at the exact binary64 arguments.
    let cases = [
        ((0, 1.0, 1e-30), 1e-30),
        ((0, 3.0, 1e-30), -1.5e-30),
        ((5, 10.0, 1e-30), -2.533_781_25e-25),
        ((1, 2.0, 1e-20), -3e-20),
        ((5, -11.0, 1e-6), -0.253_378_124_996_494_9),
        ((-1, 2.0, 1e-20), 5e-21),
        ((-2, 5.0, 1e-8), -6.249_999_999_999_998e-10),
        ((-7, 30.0, -1e-12), 1.884_203_542_161_870_8e-22),
    ];
    xsref::assert_cases(
        |(m, v, x)| [xsf::assoc_legendre_p(v, m, x), xsf::assoc_legendre_p(v, m, -x)],
        1e-14,
        &cases.map(|(input, y)| (input, [y, -y])),
    );

    for x in [0.0_f64, -0.0, DENORM_MIN, -DENORM_MIN] {
        assert_eq!(xsf::assoc_legendre_p(1.0, 0, x).to_bits(), x.to_bits());
    }
    assert_eq!(xsf::assoc_legendre_p(2.0, 1, 0.0).to_bits(), (-0.0_f64).to_bits());
    assert_eq!(xsf::assoc_legendre_p(2.0, 1, -0.0).to_bits(), 0.0_f64.to_bits());

    // At these exact midpoints, the higher powers of x decrease the magnitude.
    for (m, v, input, expected) in [(0, 3.0, 1, 1), (0, 3.0, 3, 4), (2, 5.0, 1, 52)] {
        let x = f64::from_bits(input);
        let value = f64::from_bits(expected);
        assert_eq!(xsf::assoc_legendre_p(v, m, x).to_bits(), (-value).to_bits());
        assert_eq!(xsf::assoc_legendre_p(v, m, -x).to_bits(), value.to_bits());
    }

    // A negative-order subnormal just below a midpoint, and a point beside a nonzero root.
    assert_eq!(xsf::assoc_legendre_p(2.0, -1, f64::from_bits(3)), DENORM_MIN);
    assert!(xsf::assoc_legendre_p(8.0, 0, 0.183_434_642_495_649_8) < 0.0);
}

#[test]
fn test_pmv_integer_degree_near_endpoints() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        |(m, v, x)| [xsf::assoc_legendre_p(v, m, x)],
        1e-15,
        &[
            ((0, 473.0, -0.9999), [-0.284_720_288_230_081_4]),
            ((1, 433.0, 0.9999), [107.962_029_620_179_93]),
            ((10, 500.0, 0.99), [6.557_288_459_507_772e24]),
            ((0, 1e8, 1.0 - f64::EPSILON), [0.162_437_160_973_564_03]),
            ((2, 5346.0, 1.0 - 7.8e-6), [-3.897_004_589_467_587_5]),
            ((2, 125.0, 0.98), [-1_921.912_143_268_160_2]),
            ((12, 5773.0, 1.0 - 9e-6), [-3.570_977_381_726_261e38]),
        ],
    );
}

#[test]
fn test_pmv_integer_degree_near_roots() {
    // Arb at the exact binary64 inputs.
    let cases = [
        ((0, 8.0, 0.1834), 8.275_411_972_913_402e-5),
        ((-2, 10.0, 0.8814), -6.026_729_021_678_244e-7),
        ((3, 20.0, 0.7008), 0.099_113_900_267_416_52),
        ((-5, 25.0, 0.6393), -1.791_213_747_022_152_7e-13),
    ];
    xsref::assert_cases(
        |(m, v, x)| [xsf::assoc_legendre_p(v, m, x), xsf::assoc_legendre_p(-v - 1.0, m, x)],
        1e-15,
        &cases.map(|(input, y)| (input, [y; 2])),
    );
}

#[test]
fn test_pmv_near_quadratic_roots() {
    // Arb at adjacent binary64 arguments straddling the positive roots.
    let cases = [
        ((0, 2.0, 0.577_350_269_189_625_7), -5.793_758_576_800_781e-17),
        ((0, 2.0, 0.577_350_269_189_625_8), 1.343_586_828_703_486e-16),
        ((2, 4.0, 0.377_964_473_009_227_2), -1.007_856_759_034_359_7e-15),
        ((2, 4.0, 0.377_964_473_009_227_25), 8.804_551_128_788_495e-16),
    ];
    xsref::assert_cases(
        |(m, v, x)| [xsf::assoc_legendre_p(v, m, x), xsf::assoc_legendre_p(v, m, -x)],
        4e-15,
        &cases.map(|(input, y)| (input, [y; 2])),
    );
}

#[test]
fn test_pmv_near_cubic_roots() {
    // Arb at adjacent binary64 inputs on either side of a nonzero root.
    let cases = [
        ((0, 3.0, 0.774_596_669_241_483_3), -2.513_407_221_827_648_4e-16),
        ((0, 3.0, 0.774_596_669_241_483_4), 8.172_618_520_478_21e-17),
        ((2, 5.0, 0.577_350_269_189_625_7), -2.341_519_651_754_944e-15),
        ((2, 5.0, 0.577_350_269_189_625_8), 5.430_041_520_621_152e-15),
    ];
    xsref::assert_cases(
        |(m, v, x)| [xsf::assoc_legendre_p(v, m, x), xsf::assoc_legendre_p(-v - 1.0, m, -x)],
        4e-15,
        &cases.map(|(input, y)| (input, [y, -y])),
    );
}

#[test]
fn test_pmv_recovers_large_integer_order() {
    // Arb at the exact binary64 inputs.
    let cases = [
        ((85, 87.0, 0.076_028_592_126_970_55), 6.335_141_162_122_756e137),
        ((85, 87.0, 0.076_028_592_126_970_57), -1.561_331_007_134_133_2e139),
        ((85, 88.0, -0.011_235_955_056_179_775), -1.092_725_758_066_391_4e155),
        ((300, 302.0, 0.999), 4.852_603_868_143_226e303),
    ];
    xsref::assert_cases(
        |(m, n, x)| [xsf::assoc_legendre_p(n, m, x), xsf::assoc_legendre_p(-n - 1.0, m, x)],
        2e-15,
        &cases.map(|(input, y)| (input, [y; 2])),
    );
    assert_eq!(xsf::assoc_legendre_p(151.0, 149, 0.470_356_464_439_710_46), -1e300);
    assert_eq!(xsf::assoc_legendre_p(88.0, 85, -0.0).to_bits(), (-0.0_f64).to_bits());
}

#[test]
fn test_pmv_recovers_large_integer_diagonal() {
    // Arb at the exact binary64 inputs.
    let expected = 1.133_856_296_761_002_7e155;
    assert_eq!(xsf::assoc_legendre_p(86.0, 86, 0.01), expected);
    assert_eq!(xsf::assoc_legendre_p(-87.0, 86, -0.01), expected);
    let x = 1.0_f64.next_down();
    assert_eq!(xsf::assoc_legendre_p(87.0, 87, x).to_bits(), (-0.0_f64).to_bits());
}

#[test]
fn test_pmv_diagonal_with_underflowing_normalization() {
    // Arb at the exact binary64 inputs.
    for (x, expected) in [
        (0.9999, -4.133_152_049_875_893_6e-5),
        (1.0 - 2.0_f64.powi(-30), -6.367_365_808_470_012e-219),
    ] {
        assert_eq!(xsf::assoc_legendre_p(85.0, 85, x), expected);
        assert_eq!(xsf::assoc_legendre_p(-86.0, 85, -x), expected);
    }
}

#[test]
fn test_pmv_below_order_with_overflowing_normalization() {
    // Arb at the exact binary64 inputs.
    let cases = [
        ((-96, 60.5, 0.9), 6.053_255_611_920_822e-213),
        ((-100, 45.5, 0.99), 1.101_105_502_820_337e-273),
        ((1100, 0.5, -0.5), f64::NEG_INFINITY),
        ((1100, 0.5, 1.0 - 2.0_f64.powi(-16)), -3.638_808_738_761_78e51),
        ((40, -1.084e-27, 0.4014), 9.038_707_780_309_357e11),
        ((120, -1e-15, -0.4), 6.680_665_371_007_4e203),
        ((107, 3.426e-27, -0.3998), -1.861_114_895_235_394e163),
        ((153, 1e-240, -0.999), -4.264_741_342_042_66e279),
    ];
    xsref::assert_cases(|(m, v, x)| xsf::assoc_legendre_p(v, m, x), 1e-13, &cases);
    // Exactly zero, with the sign (-1)^(m-1) of the orders that do not overflow.
    for (m, zero) in [(100, -0.0_f64), (101, 0.0)] {
        let value = xsf::assoc_legendre_p(88.0, m, 0.8);
        assert_eq!(value.to_bits(), zero.to_bits());
    }
}

#[test]
fn test_pmv_large_m() {
    // NaN in xsf, which overflows `-m`
    assert!(xsf::assoc_legendre_p(0.5, i32::MIN, 0.5).is_nan());
    // no `int` overflow of `j * j` in `lpmv0`
    let _ = xsf::assoc_legendre_p(0.5, 50_000, 0.5);
}

#[test]
fn test_hyp1f1_huge_a() {
    // `(int)a` is INT_MIN like in xsf, instead of ~2^31 iterations
    let _ = xsf::hyp1f1(3e9, 1.0, 1.0);
    let _ = xsf::hyp1f1(3e9, 1.0, c64(1.0, 0.0));
}

#[test]
fn test_hyp1f1_real_large_degree() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        |(a, b, x)| xsf::hyp1f1(a, b, x),
        1e-13,
        &[
            ((-70000.0, 12.3, 0.001), -3.948_671_982_375_15e-4),
            ((-30000.0, 6.6, 0.001), -6.200_227_835_298_433e-3),
            ((-30000.0, 0.7, 0.01), -4.048_456_729_858_400_7e-1),
            ((-50000.0, 7e-12, 2.3e-16), -0.642_857_142_847_696_5),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_large_degree() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        hyp1f1_complex,
        2e-14,
        &[
            (
                (-120_000.0, -51.9, c64(0.006, 0.001)),
                c64(-2.214_459_518_950_764_6e8, 1.630_811_006_638_513e8),
            ),
            (
                (-70000.0, -51.14, c64(0.023, 0.001)),
                c64(-8.561_923_380_585_543e16, -2.148_712_031_030_594_3e17),
            ),
            (
                (-400_000.0, -127.75, c64(38.993, 0.001)),
                c64(1.115_524_565_014_779_6e254, -1.148_662_991_321_133_3e254),
            ),
        ],
    );
}

#[test]
fn test_hyp1f1_real_small_b() {
    // Arb at the exact f64 inputs
    xsref::assert_cases(
        |(a, b, x)| xsf::hyp1f1(a, b, x),
        1e-14,
        &[
            ((2.000_000_01, 1e-20, -1.5e5), -88.892_434_272_109_94),
            ((0.5, 1e-30, -1.5e5), -7.283_692_622_683_45e26),
        ],
    );
}

#[test]
fn test_hyp1f1_real_cancelling_negative_b() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        |(a, b, x)| xsf::hyp1f1(a, b, x),
        1e-14,
        &[
            // all methods in binary64 or double-double cancel
            ((50.4, -700.3, -400.0), 5.628_204_103_226_995_5e20),
            ((37.6, -669.5, -640.0), -1.966_936_774_459_461e31),
            ((56.0, (-1393.0_f64).next_down(), -1780.0), -1.507_449_841_738_981_6e53),
            ((395.3, -156.9, -1549.0), 1.266_251_240_222_882_7e-152),
            ((395.3, -15.69, -1549.0), 1.846_695_537_149_973_4e-302),
            // the recurrence in b starts from inaccurate values
            ((285.0, (-1730.0_f64).next_down(), -1287.0), 2.394_925_053_527_479_5e175),
            ((306.7, -22.6, -1410.0), -1.150_507_871_882_135_6e-256),
            ((311.0, -1546.1, -1329.0), -1.182_163_797_279_483_6e178),
            // the terms of the series are subnormal at first
            ((-1269.4, (-1269.4_f64).next_down(), -698.7), -4.008_887_081_045_794_5e207),
            ((-1200.4, (-1200.4_f64).next_down(), -698.0), 1.480_657_319_507_671_3e224),
            // one step in a after the second initial value
            ((-2.0, -0.75, 0.75), 0.0),
            // the recurrences cancel too
            ((224.5, (-1508.0_f64).next_down(), -605.3), 2.001_997_459_325_299_3e54),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_exprel() {
    // Arb; (e^z - 1) / z, which cancelled for small |z| (0 for the third), and where `expm1`
    // overflows or cancels
    xsref::assert_cases(
        |z| xsf::hyp1f1(1.0, 2.0, z),
        1e-15,
        &[
            (c64(1e-10, 0.0), c64(1.000_000_000_05, 0.0)),
            (c64(1e-10, 1e-10), c64(1.000_000_000_05, 5.000_000_000_333_333e-11)),
            (c64(8.673_617_379_884_035e-19, 0.0), c64(1.0, 0.0)),
            (c64(0.5, 0.9), c64(1.108_273_351_336_513_3, 0.588_083_443_223_533_8)),
            (c64(0.5, -2.0), c64(0.507_129_634_688_439_5, -0.969_837_479_247_031_4)),
            (c64(710.0, FRAC_PI_4), c64(2.227_349_772_856_809e305, 2.222_427_453_334_304e305)),
            (
                c64(4.999_999_694_295_934_3e-17, 6.283_185_317_179_586),
                c64(1.591_549_379_731_610_2e-9, 1.266_514_814_216_069e-26),
            ),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_exprel_overflow() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        |z| hyp1f1_parts((1.0, 2.0, z)),
        1e-15,
        &[
            (c64(709.8, 0.01), [2.576_710_373_823_006_3e305, 2.573_165_712_942_716_3e303]),
            (c64(711.0, 0.2), [8.371_192_724_717_913e305, 1.694_473_387_843_096_5e305]),
            (c64(716.0, 0.2), [1.233_718_724_022_403_2e308, 2.497_284_118_349_510_5e307]),
            (c64(712.0, 0.0), [2.318_414_698_298_643_6e306, 0.0]),
        ],
    );
    let actual = xsf::hyp1f1(1.0, 2.0, c64(f64::INFINITY, 0.2));
    assert!(actual.re.is_nan() && actual.im.is_nan());
}

#[test]
fn test_hyp1f1_complex_near_integer_parameter_gap() {
    // Arb; a - b is within a few ulp of a positive integer, but differs from its rounding.
    xsref::assert_cases(
        |(a, b, z)| xsf::hyp1f1(a, b, z),
        1e-15,
        &[
            (
                (1.6, 0.6, c64(-100.0, 1.0)),
                c64(1.077_700_587_768_782_7e-19, 1.760_597_275_795_694_2e-21),
            ),
            (
                (1.6, 0.6, c64(-35.0, 1.0)),
                c64(-2.041_521_560_377_444_2e-14, -2.985_080_920_087_692e-14),
            ),
            ((1.6, 0.6, c64(2.0, 1.0)), c64(6.937_277_022_632_229, 33.597_137_434_329_99)),
            (
                (1.600_000_000_000_000_3, 0.6, c64(-35.0, 1.0)),
                c64(-2.041_398_324_980_364_5e-14, -2.985_074_909_524_107_5e-14),
            ),
            (
                (1.300_000_000_000_000_3, 0.3, c64(-35.0, 1.0)),
                c64(-4.116_350_237_822_121_5e-14, -6.023_188_628_166_993e-14),
            ),
            (
                (1.600_000_000_000_000_3, 0.6, c64(-0.5, 0.1)),
                c64(0.090_491_417_453_788_54, 0.110_675_426_807_177_68),
            ),
            (
                (32.1, 0.1, c64(-8.345, 1e-8)),
                c64(-6.601_535_194_307_036e-5, 4.874_533_916_986_113e-9),
            ),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_negative_b_real_axis() {
    // Arb at the binary64 inputs (jorenham/xsf-rust#4702).
    xsref::assert_cases(
        hyp1f1_complex,
        1e-13,
        &[
            ((-209.8, -170.6, c64(-26.84, 0.0)), c64(7.796_230_370_337_985e-15, 0.0)),
            ((-141.6, -126.7, c64(-22.26, -0.0)), c64(1.968_634_588_452_133_4e-11, 0.0)),
            ((288.2, -800.4, c64(62.28, 0.0)), c64(5.438_436_211_722_026e-10, 0.0)),
            ((316.5, -1000.5, c64(100.0, 0.0)), c64(1.200_991_001_374_333_8e-13, 0.0)),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_negative_b_off_axis() {
    // Arb at the binary64 inputs (jorenham/xsf-rust#4705).
    xsref::assert_cases(
        hyp1f1_complex,
        1e-13,
        &[
            (
                (44.5, -116.5, c64(-36.0, 11.0)),
                c64(-55_202_673_580.064_926, -86_122_694_867.650_79),
            ),
            (
                (132.5, -100.5, c64(-20.0, 4.0)),
                c64(2.791_644_528_771_877_7e19, -3.092_497_776_679_279e19),
            ),
            (
                (101.5, -183.5, c64(18.0, 7.0)),
                c64(-8.344_788_628_731_523e-5, 1.984_481_173_610_061e-5),
            ),
            (
                (-47.0, -61.5, c64(-31.0, 7.0)),
                c64(-1.048_563_877_823_571_7e-9, 9.259_506_357_501_898e-11),
            ),
            (
                (-274.0, -147.5, c64(38.0, 10.0)),
                c64(-2.504_843_268_143_740_7e43, -2.682_987_345_372_769_5e43),
            ),
            // no recurrence
            (
                (1.21, -163.9, c64(15.89, 52.71)),
                c64(142.522_159_893_250_38, -57.271_247_893_980_97),
            ),
            // Neither solution for large negative b is certain here.
            (
                (-66.2, -39.9, c64(21.8, 11.5)),
                c64(-1.211_034_475_029_318_1e22, 9.721_971_249_936_651e23),
            ),
            // e^z underflows the partial sum of the reflected series.
            (
                (-236.3, -519.5, c64(-2753.0, 1.0)),
                c64(1.301_817_589_563_513_9e188, -1.237_483_421_754_499_6e187),
            ),
            // A true underflow.
            ((-567.7, -814.7, c64(-1548.0, 835.0)), c64(0.0, 0.0)),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_very_negative_b() {
    // Arb at the binary64 inputs.
    xsref::assert_cases(
        hyp1f1_complex,
        1e-15,
        &[
            (
                (139.4, -9447.1, c64(0.013, 0.035)),
                c64(0.999_808_058_160_799_5, -0.000_516_354_980_582_123_2),
            ),
            (
                (590.5, -7316.5, c64(-1.2, 82.6)),
                c64(0.980_698_310_268_316_2, -0.396_397_077_452_146_8),
            ),
            (
                (-39.4, -4691.1, c64(-2268.0, -1279.0)),
                c64(5.866_602_200_224_868e-10, -9.026_350_868_834_458e-11),
            ),
            // The other solution dominates.
            (
                (1.782, -173.1, c64(97.02, -200.1)),
                c64(9.133_423_716_577_171e139, 3.524_627_435_445_448e139),
            ),
            // The first series would only converge past its pole.
            (
                (2.5, -37.5, c64(18.0, 1.0)),
                c64(-1.822_069_513_851_453_5e15, -3.847_745_325_758_631e13),
            ),
            // 2a < b
            (
                (-2148.5, -2141.7, c64(466.3, -956.6)),
                c64(1.603_837_730_781_772e297, -3.023_594_643_548_408e297),
            ),
            (
                (-4701.1, -6508.3, c64(827.5, -402.8)),
                c64(-9.377_547_752_315_448e255, 5.671_591_919_649_361e255),
            ),
            // Pole of Γ(b - a).
            (
                (-1600.5, -2100.5, c64(-490.0, -920.0)),
                c64(1.074_998_659_854_780_9e-155, 5.757_913_397_140_223_4e-155),
            ),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_uncertain_negative_b() {
    // Arb at the binary64 inputs (jorenham/xsf-rust#4705): the sums cancel beyond double-double.
    xsref::assert_cases(
        hyp1f1_complex,
        1e-15,
        &[
            (
                (-343.9, -700.4, c64(-2689.0, -968.9)),
                c64(1.630_880_660_146_97e236, 1.391_052_344_800_281_4e237),
            ),
            (
                (186.1, -1553.5, c64(-2178.0, 1020.0)),
                c64(-4.369_764_666_253_906e255, -3.611_801_803_177_928_2e255),
            ),
            // subnormal
            ((679.4, -237.3, c64(-2805.0, 0.0004)), c64(-1.177_324_9e-316, -2.517_3e-320)),
            (
                (0.561, -1905.5, c64(-2463.0, 1e-8)),
                c64(-0.381_272_320_785_144_3, -3.885_658_687_366_541e-12),
            ),
            (
                (-997.8, -2715.7, c64(-1390.0, 18.51)),
                c64(-1.136_527_299_761_870_6e-260, 2.958_171_100_475_362_6e-261),
            ),
            (
                (-760.3, -187.5, c64(14.06, 0.2838)),
                c64(1.164_300_971_579_868_2e30, 1.378_150_749_921_370_7e30),
            ),
            // The tiny imaginary part underflows.
            (
                (-15.5, -3930.5, c64(-3930.0, 1e-290)),
                c64(3.993_880_804_182_074e-23, 2.543_777_7e-314),
            ),
            // At this pole of b, only the original series exists.
            (
                (-743.0, -743.0, c64(-84.9, 88.06)),
                c64(1.337_885_517_963_415_7e-37, 1.280_305_949_863_495_6e-38),
            ),
            // Next to a pole of b, Γ(b) loses digits.
            (
                (674.3, -6.000_000_000_000_001, c64(42.24, 217.8)),
                c64(-1.722_670_020_544_144_6e295, -3.972_037_595_297_816e294),
            ),
            // The recurrence in a needs a check in double-double.
            (
                (-1454.5, -32.1, c64(0.26, 0.0041)),
                c64(2_134_365.078_335_576_7, -2_929_691.125_690_107_2),
            ),
        ],
    );
    // Both components overflow.
    for input in [
        (-661.1, -834.7, c64(-2476.0, -82.49)),
        (-433.5, -1933.3, c64(3087.0, 1123.0)),
        (1.378, -1925.5, c64(322.6, -1390.0)),
        // The sum with the smaller terms cancels more.
        (591.5, -39.1, c64(6240.0, 4690.0)),
    ] {
        let m = hyp1f1_complex(input);
        assert!(m.re.is_infinite() && m.im.is_infinite(), "{m}");
    }
}

#[test]
fn test_hyp1f1_complex_lossy_recurrence() {
    // Arb at the binary64 inputs
    xsref::assert_cases(
        hyp1f1_complex,
        3e-15,
        &[
            (
                (180.0, 4.0, c64(0.0, 17.0)),
                c64(-3.502_862_448_278_840_7e27, 4.842_694_326_311_89e27),
            ),
            ((171.0, 57.0, c64(0.0, 35.0)), c64(1_895_601_546.134_963, -182_504_459.036_755_08)),
            (
                (195.6, 12.1, c64(1.7, 31.3)),
                c64(4.425_046_562_488_164_4e33, 4.970_419_938_311_992e33),
            ),
            (
                (8.5, -168.5, c64(13.5, -39.9)),
                c64(-0.105_823_153_539_493_05, 0.409_645_064_893_479_3),
            ),
            (
                (-136.7, 7.4, c64(-6.8, -180.0)),
                c64(6.450_775_612_929_36e80, 1.182_057_725_536_191_4e80),
            ),
            // next to a pole of Γ(b)
            (
                (-111.99999, -75.99999, c64(-86.4, -518.6)),
                c64(2.104_798_030_214_814e159, -4.755_412_506_935_365e158),
            ),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_exprel_near_period() {
    // Arb; check each component so the much smaller imaginary part is tested.
    xsref::assert_cases(
        |z| hyp1f1_parts((1.0, 2.0, z)),
        1e-15,
        &[
            (
                c64(-9.933_270_367_293_171e-17, -31.415_926_536_186_966),
                [9.200_217_255_179_994e-12, -3.163_187_744_791_992_6e-18],
            ),
            (
                c64(-9.933_270_367_293_171e-17, 31.415_926_536_186_966),
                [9.200_217_255_179_994e-12, 3.163_187_744_791_992_6e-18],
            ),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_asymptotic_transition() {
    // Arb; the eight-term asymptotic expansion loses seven digits at |z| = 25.
    xsref::assert_cases(
        hyp1f1_complex,
        2e-15,
        &[((0.1, 1.0, c64(7.0, 24.0)), c64(-3.712_349_651_834_209, -4.554_636_556_672_913))],
    );

    // Separate component checks for tiny a, a nearly real argument and Kummer reflection.
    let tiny_a = (1e-40, 1.0, c64(0.0, 25.0));
    xsref::assert_close(hyp1f1_complex(tiny_a).im, 1.531_482_550_999_961_3e-40, 2e-15, tiny_a);
    let near_axis = (0.1, 1.0, c64(25.0, 1e-20));
    let near_axis_value = hyp1f1_complex(near_axis);
    xsref::assert_close(near_axis_value.im, 4.161_510_006_700_002e-12, 2e-15, near_axis);
    xsref::assert_cases(
        hyp1f1_parts,
        2e-15,
        &[
            (
                (0.9, 1.0, c64(-32.0, -4.0)),
                [0.004_703_532_363_340_295, -0.000_544_940_610_861_540_1],
            ),
            (
                (0.01, 0.021, c64(-34.0, 10.0)),
                [0.502_807_751_912_515_3, 0.001_480_216_582_792_004_2],
            ),
        ],
    );
    assert_eq!(near_axis_value.re, xsf::hyp1f1(0.1, 1.0, 25.0));
    // a <= 0 and tiny b skip the double-double series retry near the cutoff.
    xsref::assert_cases(
        |input| hyp1f1_complex(input).re,
        2e-11,
        &[
            ((-0.5, 1.0, c64(-25.0, 0.0)), 5.698_605_940_785_784),
            ((5e-281, 1e-280, c64(-25.0, 0.0)), 0.500_000_000_006_944),
        ],
    );
    assert_eq!(
        xsf::hyp1f1(1.0, 4.0 + 1e-6, c64(0.2, 31.9)),
        c64(0.005_200_563_837_676_319, 0.094_127_154_061_982_56)
    );
}

#[test]
fn test_hyp1f1_complex_asymptotic_truncated() {
    // Arb, where the eight-term asymptotic expansion loses digits (jorenham/xsf-rust#3593).
    xsref::assert_cases(
        |(a, b, x, y)| hyp1f1_parts((a, b, c64(x, y))),
        2e-15,
        &[
            ((0.003, 10.5, 40.0, 0.0), [16_781.148_846_479_104, 0.0]),
            ((0.003, 10.5, 40.0, 0.04), [16_773.943_790_773_96, 488.375_063_608_789_5]),
            ((-0.09, 0.11, -23.0, 0.0), [2.479_631_192_844_292, 0.0]),
            ((0.003, -10.5, 30.5, 0.0), [-4.019_320_794_608_463e19, 0.0]),
            // NaN in xsf
            ((0.5, 250.0, 300.0, 0.0), [330.400_747_247_404, 0.0]),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_asymptotic_negligible_term() {
    // Arb, where one term of the asymptotic expansion is negligible (jorenham/xsf-rust#3660).
    xsref::assert_cases(
        |(a, b, x, y)| hyp1f1_parts((a, b, c64(x, y))),
        3e-15,
        &[
            ((-12.77, 24.08, -91.24, 59.85), [317_406_295.386_030_7, 199_688_053.336_296_02]),
            ((-3.691, 45.35, 23.83, 127.4), [17.030_278_390_125_396, 40.563_010_023_163_734]),
            (
                (-26.4, 0.0606, 207.8, 297.2),
                [-6.934_843_281_359_493e50, 1.249_102_793_828_471_8e50],
            ),
            (
                (24.98, -0.2496, -182.9, 220.6),
                [-1.979_871_363_490_542_5e-36, 5.244_597_051_170_724_3e-36],
            ),
            ((1.0, -265.8, -253.9, 341.6), [4.718_240_986_987_523e60, 1.766_070_880_325_931_5e61]),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_cancelling_series() {
    // Arb, where the series cancels or does not end (jorenham/xsf-rust#3660).
    xsref::assert_cases(
        |(a, b, x, y)| hyp1f1_parts((a, b, c64(x, y))),
        3e-15,
        &[
            ((-71.18, 1.369, 139.6, 148.1), [2.417_259_849_487_729_5e56, -5.229_608_357_441_85e56]),
            (
                (-46.33, 58.12, 567.2, 0.4365),
                [-4.760_061_939_004_742e97, -1.719_490_170_013_765_4e97],
            ),
            ((-7.429, -450.4, 163.5, -88.36), [3.761_715_643_650_253e74, 8.061_340_098_945_301e73]),
            ((-148.3, 46.31, 173.0, 63.44), [-31_665_913_577_760.33, 27_238_770_303_216.52]),
            ((-1.047, -696.6, 5.109, 7.99), [1.007_677_005_095_403_1, 0.012_013_229_779_500_815]),
            (
                (-113.5, -38.24, 404.3, 217.8),
                [5.784_003_123_688_515_6e141, -8.414_578_357_212_795e141],
            ),
            ((-3.5, -9.75, -5.0, 33.0), [68.697_856_842_117_19, 59.204_447_998_962_88]),
            // Near |z| = 20 + |b| (jorenham/xsf-rust#4365).
            ((0.95, 3.034, -1.016, -18.49), [0.021_616_292_491_145_75, -0.122_792_233_389_481_24]),
            ((0.5, 2.0, 0.0, -19.9), [0.182_577_517_045_063_8, -0.170_483_575_308_884_2]),
            ((-0.42, 2.32, -12.54, 19.71), [2.609_693_383_815_172_6, -1.091_249_978_448_074_7]),
            ((28.38, 7.73, 0.1848, -30.45), [274_321_923.867_525_5, -27_787_687.794_112_93]),
            // One or both recurrence seeds lack an error estimate.
            ((-25.55, 34.5, 24.48, 21.73), [-0.003_755_092_630_146_979, 0.027_946_659_138_547_474]),
            ((-25.14, 1.0, 19.3, -19.9), [91_629_799_831.898_83, -569_386_751.366_219_8]),
            ((-21.7, 25.99, 15.69, 14.29), [0.000_530_258_106_510_900_4, 0.037_303_917_468_252_61]),
            // b < 0 < a near the imaginary axis (jorenham/xsf-rust#4371).
            ((9.477, -4.403, 0.2282, -19.61), [-2_704_958_731_965.571_3, -4_335_071_881_363.422]),
            ((20.81, -27.81, 1.575, 45.51), [9.733_942_489_117_256e37, -7.982_483_860_244_96e37]),
            ((16.4, -11.4, 2.2, -33.5), [-1.808_607_242_280_691e25, 8.768_646_094_674_704e24]),
            ((20.5, -27.3, 0.0, 45.0), [2.656_995_817_328_973_5e36, -3.007_366_775_700_454e36]),
            ((1.1, -46.5, 10.7, -55.2), [-1.256_731_447_491_946e29, 7.905_146_276_904_724e29]),
            ((120.3, -120.8, 1.0, 150.0), [2.840_803_470_827_443e158, 1.222_040_868_294_802_2e158]),
            (
                (102.0, -120.4, 5.0, 10.0),
                [-0.000_687_100_593_504_442_8, -0.013_222_066_053_202_015],
            ),
            (
                (-771.9, 25.63, -40.33, 40.33),
                [7.522_279_854_393_845e125, -4.069_149_181_266_828e126],
            ),
            ((-771.9, 25.63, -0.1, 31.19), [-1.489_076_405_477_176_2e64, 5.274_951_434_009_355e64]),
            (
                (-220.25, 1.0, -0.125, 20.625),
                [-8.277_368_279_312_514e39, -1.713_954_772_139_789_7e38],
            ),
            // The recurrence succeeds with double-double seeds.
            ((-40.25, 1.0, 90.0, 1e-8), [1.125_577_444_354_382_1e18, -7_353_567_264.987_307]),
            // Keep the low parts of the seeds through the long recurrence.
            ((-2000.5, 1.0, 40.0, 1e-6), [9_908_802.671_434_682, 96.151_283_817_519_29]),
            // Near b = 0, retry the reflection with the recurrence or the fixed-point series.
            ((-330.5, 1e-16, -1.0, 46.0), [2.567_556_762_058_209_7e92, -3.105_515_437_784_008e91]),
            ((-150.5, 1e-250, -150.0, 150.0), [f64::INFINITY, f64::INFINITY]),
            // Near a zero of the recurrence.
            (
                (-40.25, 1.0, 72.040_614_277_093_91, 1e-6),
                [-107.954_737_528_694_6, 219_221_514.347_121_63],
            ),
            // Reflection one ulp from a pole of Gamma(b), with one and two seeds.
            (
                ((-131.0_f64).next_up(), (-130.0_f64).next_up(), -5.0, 150.0),
                [6.433_675_442_717_408e78, -2.329_088_973_933_788_7e78],
            ),
            (
                ((-240.0_f64).next_up(), (-130.0_f64).next_up(), -5.0, 150.0),
                [1.575_809_758_288_872_9e168, 9.655_460_089_354_63e167],
            ),
            ((-99.75, 2.5, 400.0, 1.0), [3.183_413_229_723_211e82, 1.824_360_959_228_452_6e82]),
            ((-43.87, 85.11, 0.0, 1625.0), [-1.173_191_234_447_467_6e52, -6.451_170_884_050_42e51]),
            // Both components overflow and neither fallback resolves the result.
            ((-210.5, -6.5, -200.0, 4000.0), [f64::INFINITY, f64::INFINITY]),
            // Beyond the fixed-point work budget, with Gamma(b) < 0.
            (
                (-120.5, -4.5, 0.0, 4000.0),
                [2.264_892_401_326_168_3e244, -1.143_506_870_887_236_2e244],
            ),
            // Re z < 0, where the reflected series cancels (jorenham/xsf-rust#4846).
            ((3.9, 3.3, -13.3, -29.4), [4.364_413_977_899_742e-6, 4.091_892_758_742_685e-6]),
            ((2.7, -3.5, -24.6, 30.2), [0.025_770_811_338_674_978, -0.001_899_801_655_912_233]),
            ((-9.7, 2.79, -31.2, 21.5), [-6_434_629.469_131_038, 215_351_109.927_879_63]),
            ((-13.4, 16.0, -45.2, -34.8), [36_029_515.391_984_32, -3_762_883.692_116_423]),
            // Im M = O(a), where the original series is more accurate.
            ((1e-8, 5.0, -5.0, 35.0), [0.999_999_979_201_382_6, 1.318_406_047_258_702_3e-8]),
            // Im M is small next to the real axis.
            ((0.05, 25.0, -44.0, 0.1), [0.950_097_739_792_111_5, 6.952_528_154_125_01e-5]),
        ],
    );
    // DLMF 13.2.39 is less accurate than the direct series here (condition number about 300).
    xsref::assert_cases(
        |(a, b, x, y)| hyp1f1_parts((a, b, c64(x, y))),
        3e-12,
        &[((10.0, -100.5, 20.0, 10.0), [-1.124_094_910_159_931, -3.670_790_988_020_659_3])],
    );
}

#[test]
fn test_hyp1f1_complex_taylor_about_real_axis() {
    // Arb, where the eight-term asymptotic expansion loses digits (jorenham/xsf-rust#3545).
    xsref::assert_cases(
        |(a, b, x, y)| hyp1f1_parts((a, b, c64(x, y))),
        3e-15,
        &[
            ((2.0, 2.5, -42.0, 0.0), [0.000_435_883_681_548_840_1, 0.0]),
            (
                (2.0, 2.5, -42.0, 1e-300),
                [0.000_435_883_681_548_840_1, 2.102_680_203_830_080_5e-305],
            ),
            ((1.5, 2.0, -36.1, 1e-6), [0.002_658_245_969_623_481, 1.121_280_758_389_993_9e-10]),
            ((0.25, 0.75, -36.1, 3.0), [0.282_744_111_115_111_05, 0.005_946_624_978_053_119]),
            ((5.0, 5.5, -40.0, 10.0), [8.518_609_332_602_433e-8, 2.499_798_728_652_850_6e-7]),
            ((5.0, 5.5, -55.0, 0.0), [6.158_903_822_225_447e-8, 0.0]),
            // The estimated asymptotic error is already smaller than the Taylor estimate.
            ((0.1, 1.1, -20.0, 36.0), [0.652_240_579_672_730_7, 0.069_641_540_545_380_38]),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_near_negative_axis() {
    // Arb, for the imaginary part (jorenham/xsf-rust#3469).
    xsref::assert_cases(
        |(a, b, x, y)| hyp1f1_complex((a, b, c64(x, y))).im,
        1e-14,
        &[
            ((-3.24, 1.3, -58.5, -2e-294), 4.895_182_426_694_897_4e-291),
            ((-0.97, 0.76, -21.2, 1e-20), -1.171_899_196_009_066_7e-20),
            ((-3.9, 1.07, -41.6, 7.7e-41), -8.109_147_616_228_397e-37),
            ((-3.9, -0.5, -41.6, 7.7e-41), 2.076_421_344_445_188_5e-35),
            ((7.83, 2.78, -80.1, 4.5e-292), 1.239_265_248_955_740_8e-306),
            ((9.0, 2.88, -91.5, -7e-283), 6.954_076_312_190_634e-299),
            (
                (3.0, 2.0, -2.999_999_999_999_999_6, 8.673_617_379_884_035e-19),
                9.588_640_581_292_376e-36,
            ),
            ((2.5, 1.500_000_000_000_000_2, -2.500_001, 1e-16), -5.472_327_767_119_775e-24),
            ((2.5, 1.5, -40.0, 1e-20), -1.062_088_563_822_897_1e-36),
            ((26.5, 1.0, -701.0, 1e-20), 1.084_844_823_261_787_4e-71),
            ((-1.0, 2.0, -1.0, 1.5e-323), -1e-323),
            ((3.0, 2.0, -1e-17, 5e-324), 5e-324),
            ((-30.0, 1.0, -5.0, 1e-9), -0.812_734_915_132_667_2),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_next_to_real_axis() {
    // Arb at the binary64 inputs, for both parts (jorenham/xsf-rust#4894).
    xsref::assert_cases(
        |(a, b, x, y)| hyp1f1_parts((a, b, c64(x, y))),
        1e-14,
        &[
            ((-5.9, -4.8, -33.4, -5.5e-16), [-65_200_660.150_362_626, -6.318_170_223_441_037e-9]),
            ((6.4, -2.9, 33.2, 6.9e-16), [-1.046_791_825_979_699e27, -900_901_247_436.264_9]),
            ((0.2, -0.8, 48.5, -1.1e-11), [-6.897_802_642_937_148e22, 774_665_173_128.182_5]),
            ((-3.8e-10, 41.4, -2.1, 8.6e-6), [1.000_000_000_018_813, -7.520_819_656_291_818e-17]),
            ((5e-10, 6.1, 0.01, 6.4e-6), [1.000_000_000_000_820_2, 5.253_299_364_959_561e-16]),
            ((-2.2e-10, 718.5, -7.9e-6, -1.2e-8), [1.0, 3.674_321_462_788_036e-21]),
            ((-0.8, -1e-8, 7e-24, 2e-16), [1.0, 1.6e-8]),
            ((-1.3e-12, -0.68, -9.1e-6, 1.9e-9), [1.0, 3.632_249_646_851_812e-21]),
            ((200.5, -0.1, -200.0, 1e-6), [-3.648_285_979_463_363e-42, -5.721_466_535_030_747e-48]),
            (
                (0.1, -22.9, -500.0, 7e-9),
                [1.064_994_358_977_150_5e-14, 1.566_351_533_659_899_2e-26],
            ),
            ((1e-7, 610.0, 6e-8, 2e-8), [1.0, 3.278_688_524_912_13e-18]),
            ((-0.48, 2.9, 4.1, 1e-5), [-0.000_247_249_292_753_583_4, -3.784_658_517_372_759_4e-6]),
            (
                (0.06, 2.8e-7, 1.5e-6, -1.2e-8),
                [1.321_428_826_947_991_5, -0.002_571_432_660_002_013_3],
            ),
        ],
    );
    // where the derivative cancels, so `cchg` is better
    xsref::assert_cases(
        |(a, b, x, y)| hyp1f1_parts((a, b, c64(x, y))),
        5e-14,
        &[((30.0, -9.5, -60.0, 1e-9), [0.006_500_568_223_982_569, 2.239_041_508_535_227_4e-12])],
    );
}

#[test]
fn test_hyp1f1_complex_taylor_cancellation() {
    // Arb, with cancellation in one component or tiny b - a.
    xsref::assert_cases(
        |(a, b, x, y)| hyp1f1_parts((a, b, c64(x, y))),
        2e-12,
        &[
            (
                (35.499_999, 35.5, -95.0, 20.022_068_793_8),
                [2.707_770_973_729_482_4e-38, 7.256_256_553_552_218e-38],
            ),
            (
                (34.75, 35.5, -55.0, 15.379_038_882_456_37),
                [-1.538_779_468_837_872_6e-22, -2.262_972_275_682_100_4e-23],
            ),
            (
                (40.75, 40.750_000_000_001, -118.0, 7.348_095_676_256_71),
                [-1.435_117_097_885_192_8e-49, 9.332_060_618_135_526e-50],
            ),
            (
                (35.5, 35.500_000_000_001, -114.0, 10.0),
                [-2.113_365_385_606_502_5e-46, -1.121_099_725_731_829_9e-48],
            ),
            // Cancellation makes Taylor worth trying, but the order exceeds the work cap.
            ((0.35, 0.7, -0.001, 192.7), [-0.001_530_283_253_528_825_2, 0.002_762_720_664_362_817]),
        ],
    );
}

#[test]
#[expect(clippy::excessive_precision, reason = "17-digit Arb references")]
fn test_hyp1f1_complex_taylor_retry() {
    // Arb, where neither Taylor nor the eight-term asymptotic expansion is accurate.
    xsref::assert_cases(
        |(a, b, x, y)| hyp1f1_parts((a, b, c64(x, y))),
        2e-15,
        &[
            (
                (130.6, 131.8, -174.0, -102.0),
                [2.011_825_272_424_652_3e-76, 2.637_123_694_647_079_4e-76],
            ),
            (
                (139.8, 140.1, -187.3, -82.96),
                [4.051_352_729_155_743_5e-82, -3.062_662_445_234_812e-82],
            ),
            ((20.0, 21.5, -42.0, 20.0), [-3.435_029_003_993_09e-15, 2.811_555_710_998_721e-15]),
            (
                (74.6, 75.5, -164.0, 65.26),
                [-6.907_502_756_982_276e-60, -2.438_148_553_002_614_6e-62],
            ),
            ((130.6, 131.8, -0.001, 160.0), [-0.163_248_673_421_007_98, 0.556_051_461_756_769_99]),
        ],
    );

    // The tiny real part needs the extra fixed-point precision to match rounded Arb.
    let input = (139.8, 140.1, c64(-187.3, -80.745_241_791_543_92));
    let [re, im] = hyp1f1_parts(input);
    xsref::assert_close(re, 4.584_161_150_233_84e-97, 0.0, input);
    xsref::assert_close(im, 5.100_409_742_853_873_4e-82, 2e-15, input);
}

#[test]
fn test_hyp1f1_complex_negative_b_recurrence() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        hyp1f1_complex,
        5e-16,
        &[(
            (500.5, -30.3, c64(0.01, 0.01)),
            c64(0.836_343_453_316_659_4, -0.138_576_818_729_371_6),
        )],
    );

    let d = 2.0_f64.powi(-35);
    let b = -100_000.0 + d;
    xsref::assert_cases(
        hyp1f1_complex,
        2e-15,
        &[
            (
                (13366.1, -2.674, c64(2.647e-5, -1.3886e-4)),
                c64(0.188_499_719_149_224_75, -0.027_993_684_098_558_434),
            ),
            (
                (
                    1.698_572_732_260_279e308,
                    -8.999_999_999_999_998,
                    c64(2.500_518_176_075_793e-309, 1.816_732_796_925_693e-309),
                ),
                c64(0.246_940_610_357_698_16, -0.052_272_298_546_231_554),
            ),
            ((b - 100_001.0, b, c64(-d, 0.0)), c64(0.999_999_999_941_792, 0.0)),
        ],
    );
    // The series error bound overflows.
    xsref::assert_cases(
        hyp1f1_complex,
        5e-15,
        &[(
            (2.5, -0.5, c64(685.0, 1.0)),
            c64(-1.436_396_991_582_903e306, -2.258_705_509_280_734_5e306),
        )],
    );
}

#[test]
fn test_hyp1f1_complex_unfinished_negative_b() {
    // Arb at the exact binary64 inputs (jorenham/xsf-rust#3973).
    xsref::assert_cases(
        hyp1f1_parts,
        5e-16,
        &[
            ((0.5, -700.5, c64(200.0, 0.0)), [-989_799_726.790_634_2, 0.0]),
            ((350.0, -50.5, c64(-970.0, 1e-300)), [1.556_813_726_380_498_7e-134, 0.0]),
            (
                (350.0, -50.5, c64(-970.0, 1e-3)),
                [1.556_813_650_403_052e-134, 7.528_885_872_012_302e-138],
            ),
        ],
    );
    // (one ulp of b or z changes this by 1.3e-13)
    xsref::assert_cases(
        hyp1f1_parts,
        1e-14,
        &[(
            (0.5, -700.5, c64(200.0, 1e-300)),
            [-989_799_726.790_634_2, -4.460_973_705_035_728e-291],
        )],
    );
}

#[test]
fn test_hyp1f1_complex_large_a_negative_b() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        hyp1f1_complex,
        5e-16,
        &[((1e9, -0.5, c64(0.0, 1e-10)), c64(1.019_995_555_669_590_8, -0.199_555_580_950_803_56))],
    );
    // Arb at the exact binary64 inputs. Both reflected seeds lose digits (jorenham/xsf-rust#3901).
    xsref::assert_cases(
        hyp1f1_parts,
        5e-16,
        &[
            (
                (499.0, -2.5, c64(-520.0, 30.0)),
                [-9.960_720_473_326_645e-96, -4.399_746_080_553_120_4e-95],
            ),
            (
                (400.0, -2.5, c64(-420.0, 25.0)),
                [1.618_681_550_318_499_4e-75, 1.817_833_766_968_63e-76],
            ),
            (
                (200.0, -1.5, c64(-220.0, 10.0)),
                [1.839_903_811_985_125e-40, 1.060_148_876_136_041_5e-41],
            ),
            // The saddle's real part exceeds a in magnitude.
            (
                (248.0, -2.5, c64(-500.0, 10.0)),
                [3.195_100_456_478_703e-100, 4.412_188_969_871_279e-100],
            ),
            // Terminating reflection.
            (
                (100.5, -2.5, c64(-120.5, -10.0)),
                [-5.955_840_853_763_871_6e-18, -5.836_137_242_368_819e-19],
            ),
            // Overflowing first ratio.
            (
                (499.0, -DENORM_MIN, c64(-520.0, DENORM_MIN)),
                [-2.997_281_633_473_650_5e211, -1.001_484_249_042_400_2e-113],
            ),
            // Signed infinities at the inclusive |Re z| = |Im z| boundary.
            ((499.0, -DENORM_MIN, c64(-220.0, 220.0)), [f64::INFINITY, f64::NEG_INFINITY]),
            // Subnormal components and complete underflow.
            ((1000.0, -2.5, c64(-1500.0, 1.0)), [-2.213_756e-317, -2.194_244e-318]),
            ((1000.0, -2.5, c64(-1550.0, 1.0)), [0.0, 0.0]),
            // The capped grid resolves both components.
            (
                (1500.0, -500.5, c64(-1540.0, 1e-10)),
                [6.784_542_615_978_268e140, -2.524_189_701_874_795_3e130],
            ),
            // The grid and tail together leave 53 bits in the imaginary part.
            (
                (1500.0, -500.5, c64(-1540.0, 3e-42)),
                [6.784_542_615_978_268e140, -7.572_569_105_624_386e98],
            ),
        ],
    );
    // Arb gives Im M = 4.9272e-367.
    let tiny = (200.0, -1.5, c64(-220.0, DENORM_MIN));
    xsref::assert_close(hyp1f1_complex(tiny), c64(3.262_789_882_746_353e-44, 0.0), 0.0, tiny);
}

#[test]
fn test_hyp1f1_complex_large_parameters() {
    // Arb
    xsref::assert_cases(
        hyp1f1_complex,
        2e-15,
        &[
            ((2e4, 4e3, c64(1.0, -16.0)), c64(-57.120_023_511_674_67, 273.877_397_270_337_04)),
            (
                (2.34e5, 1.76e5, c64(0.0, 60.7)),
                c64(0.561_249_150_141_469_3, -0.833_195_017_800_477_3),
            ),
            (
                (170.0, 350.0, c64(-15.0, 54.0)),
                c64(2.292_461_068_430_703_7e-4, 1.294_050_714_596_467_7e-4),
            ),
            ((0.5, 1e6, c64(-36.0, 70.0)), c64(0.999_981_998_648_652_1, 3.499_810_997_976_25e-5)),
            ((125.0, 90.0, c64(12.0, 11.0)), c64(-6_929_589.227_544_166, 13_445_752.691_524_465)),
            (
                (100.0, 1000.0, c64(0.0, 500.0)),
                c64(-2.767_312_323_670_017e-5, -1.497_630_603_740_113_4e-6),
            ),
            ((110.0, 75.0, c64(1.0, 5.0)), c64(2.602_478_054_640_646_7, 4.032_568_603_930_122)),
            (
                (5.0, 30.0, c64(1.0, 65.0)),
                c64(0.009_599_161_195_213_566, -0.001_714_767_191_857_256_3),
            ),
            (
                (100.0, 1000.0, c64(-100.0, 1300.0)),
                c64(-9.254_256_098_509_689e-25, 2.683_001_818_372_474e-24),
            ),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_oscillatory() {
    // Arb (jorenham/xsf-rust#3588)
    xsref::assert_cases(
        hyp1f1_complex,
        1e-14,
        &[
            ((60.5, 1.0, c64(-10.0, 0.0)), c64(-5.754_214_705_389_562e-4, 0.0)),
            ((200.5, 1.0, c64(-20.0, 0.0)), c64(2.862_960_767_118_779e-6, 0.0)),
            ((60.5, 1.0, c64(-36.0, 0.0)), c64(-3.259_943_864_400_635_6e-10, 0.0)),
            ((26.5, 1.0, c64(-30.0, 0.0)), c64(-1.449_228_708_746e-8, 0.0)),
            (
                (98.45, 10.0, c64(-49.53, -18.78)),
                c64(8.684_578_627_563_406e-14, -9.790_460_740_211_332e-16),
            ),
            ((182.7, 1.0, c64(-12.75, -4.939)), c64(3_336.998_018_569_686_3, 4_186.223_154_514_1)),
            (
                (160.3, -3.105, c64(-14.81, -6.847)),
                c64(-30_932_603_572.294_388, -1_054_492_497_098.461_7),
            ),
        ],
    );
    xsref::assert_cases(
        hyp1f1_complex,
        1e-11,
        &[
            ((982.1, 45.67, c64(-0.5305, 0.0)), c64(1.291_211_494_635_855_1e-6, 0.0)),
            (
                (133.0, 130.1, c64(-154.5, 25.57)),
                c64(1.523_535_331_586_051_5e-69, 8.533_971_946_201_451e-70),
            ),
        ],
    );
    xsref::assert_cases(
        hyp1f1_complex,
        1e-6,
        &[(
            (508.0, 500.0, c64(-520.0, 30.0)),
            c64(4.394_930_875_422_461_6e-234, 2.137_129_587_542_001_3e-235),
        )],
    );
    // and its Kummer mirror, a < 0 < Re z (Arb, jorenham/xsf-rust#3592)
    xsref::assert_cases(
        hyp1f1_complex,
        1e-13,
        &[
            ((-60.3, 3.0, c64(10.0, 0.0)), c64(0.003_348_978_778_197_573, 0.0)),
            ((-120.7, 0.5, c64(40.0, 0.0)), c64(242_409_592.091_393_86, 0.0)),
            (
                (-50.5, 1.0, c64(20.0, -0.001)),
                c64(1_566.508_900_523_074_8, -3.228_807_818_442_275_5),
            ),
            ((-40.5, -2.5, c64(30.0, 0.0)), c64(34_478_178_656.718_8, 0.0)),
            ((-80.25, 10.0, c64(50.0, 20.0)), c64(501_616_778.983_791_1, -176_382_454.187_434_08)),
        ],
    );
    // and on the real axis at larger |z| (Arb, jorenham/xsf-rust#3660)
    xsref::assert_cases(
        hyp1f1_complex,
        2e-13,
        &[
            ((-150.5, 1.0, c64(200.0, 0.0)), c64(1.242_293_783_852_308_3e42, 0.0)),
            ((-556.5, 4.1, c64(1366.0, 0.0)), c64(-3.695_861_677_917_323_6e286, 0.0)),
            ((151.5, 1.0, c64(-200.0, 0.0)), c64(1.719_206_052_659_848_8e-45, 0.0)),
            ((-30.5, 92.7, c64(778.3, 0.0)), c64(-2.641_586_473_859_674_9e158, 0.0)),
        ],
    );
    // and off the real axis, or on it for b < 0 (Arb, jorenham/xsf-rust#3660)
    xsref::assert_cases(
        hyp1f1_complex,
        1e-14,
        &[
            (
                (-19.9, 93.7, c64(0.0, 1320.0)),
                c64(-3.304_063_680_490_342e21, 1.159_621_038_192_411_8e22),
            ),
            (
                (-1.74, 73.4, c64(660.0, 1590.0)),
                c64(3.906_698_104_042_165_6e147, -1.036_764_389_091_144_1e147),
            ),
            (
                (2.3, 0.3, c64(-58.0, 2.0)),
                c64(9.869_814_962_756_867e-20, 8.815_740_060_242_169e-21),
            ),
            ((-51.1, -12.8, c64(-569.0, 0.0)), c64(-4.888_515_914_321_198_4e89, 0.0)),
            (
                (-1.011, 55.67, c64(67.32, 162.5)),
                c64(-0.264_848_554_955_729_56, -2.949_106_916_737_501_5),
            ),
            (
                (-10.4, 33.16, c64(0.0, 287.7)),
                c64(-1_074_223_948.162_835_4, -1_330_626_457.418_278_2),
            ),
            (
                (-32.78, -9.608, c64(471.4, 0.0005)),
                c64(-6.609_002_486_145_819e173, -3.128_728_654_699_125e170),
            ),
        ],
    );
    // Arb; the asymptotic expansion on the negative real axis
    xsref::assert_cases(
        hyp1f1_complex,
        3e-15,
        &[((-39.6, -0.08, c64(-652.0, 0.0)), c64(-9.556_243_027_723_83e67, 0.0))],
    );
}

#[test]
fn test_hyp1f1_complex_left_of_imaginary_axis() {
    // Arb (jorenham/xsf-rust#3658)
    xsref::assert_cases(
        hyp1f1_complex,
        1e-15,
        &[
            (
                (-6.734, 20.04, c64(-1e-10, 44.22)),
                c64(156.271_083_499_001_15, -196.283_576_446_863_32),
            ),
            (
                (0.1926, 133.9, c64(-8.097e-10, -87.95)),
                c64(0.960_078_540_079_116_3, -0.108_144_888_643_263_2),
            ),
            (
                (0.6735, 85.97, c64(-4.488e-7, -83.8)),
                c64(0.691_676_344_437_191_5, -0.399_320_374_447_293_1),
            ),
            (
                (-23.42, 804.9, c64(-114.5, 821.8)),
                c64(-7_090.744_568_377_149, 20_093.712_309_740_02),
            ),
        ],
    );
    xsref::assert_cases(
        hyp1f1_complex,
        1e-13,
        &[(
            (-62.56, 59.57, c64(-3.224e-8, -83.86)),
            c64(-7_104_914_801_407.48, 215_379_397_819.178_16),
        )],
    );
}

#[test]
fn test_hyp1f1_complex_imaginary_band() {
    // Arb at the binary64 inputs.
    xsref::assert_cases(
        hyp1f1_complex,
        f64::EPSILON,
        &[
            (
                (1.0, 5.2, c64(480.0, 1e-6)),
                c64(5.164_922_579_650_771e198, 5.119_729_507_080_503e192),
            ),
            (
                (1.0, 12.5, c64(480.0, 140.0)),
                c64(2.792_368_327_894_038_6e184, -3.615_166_822_585_689e185),
            ),
        ],
    );
    for (a, z, expected) in [
        (54.0, c64(6900.0, 15800.0), c64(3.355_046_076_263_550_4e-12, -2.041_238_891_664_238e-12)),
        (
            50.0,
            c64(15700.0, 8400.0),
            c64(-2.276_173_581_579_319_5e131, 1.797_919_996_620_449_7e131),
        ),
    ] {
        assert_eq!(xsf::hyp1f1(a, 9900.0, z), expected);
    }
    xsref::assert_cases(
        hyp1f1_complex,
        2e-15,
        &[
            ((1.76, 1.91, c64(4.8, 24.4)), c64(46.656_325_171_487_985, -63.180_244_119_473_22)),
            (
                (27.09, 4.417, c64(-2.125, -14.32)),
                c64(-32_501.547_498_399_992, -242_021.339_188_577_05),
            ),
            (
                (54.0, 8500.0, c64(6200.0, 13700.0)),
                c64(2.250_399_739_135_993_6e-12, 1.651_573_070_389_281_9e-12),
            ),
            (
                (58.0, 9900.0, c64(14700.0, 7200.0)),
                c64(4.850_846_194_631_261e72, 1.442_966_461_048_964_7e73),
            ),
            (
                (55.0, 6000.0, c64(5000.0, 9400.0)),
                c64(8.429_137_875_992_635e-12, -8.902_532_783_908_771e-12),
            ),
            (
                (60.0, 9900.0, c64(14300.0, 7000.0)),
                c64(-1.093_615_327_085_884_9e21, 5.149_933_786_217_836e21),
            ),
            (
                (74.1, 2253.0, c64(2130.0, -2131.0)),
                c64(-2.329_583_351_717_882, -69.569_713_553_195_31),
            ),
            (
                (3818.0, 3763.0, c64(-390.1, 3202.0)),
                c64(4.925_592_030_138_065e-166, 4.590_799_204_615_926e-165),
            ),
            (
                (2.0, 5000.0, c64(2e4, 1.2e5)),
                c64(-0.001_655_781_427_166_333_2, -0.000_420_603_136_810_576_9),
            ),
        ],
    );
    // a failed Laguerre trial
    xsref::assert_cases(
        hyp1f1_parts,
        2e-15,
        &[(
            (1.5, 2.0, c64(-0.001, 200.0)),
            [-0.021_808_093_423_126_257, -0.076_567_239_926_318_92],
        )],
    );
}

#[test]
fn test_hyp1f1_complex_large_imaginary() {
    // Arb at the binary64 inputs.
    xsref::assert_cases(
        hyp1f1_complex,
        2e-15,
        &[
            (
                (65.7, 98.78, c64(13.53, 231.3)),
                c64(-7.910_885_404_568_141e-11, 1.792_483_893_158_406e-10),
            ),
            (
                (52.46, 0.6266, c64(-96.38, 995.4)),
                c64(9.559_979_520_793_876e44, -5.864_543_902_869_403e46),
            ),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_band_range() {
    // The Kummer factor exceeds the fixed-point scale for this terminating reflection.
    hint::black_box(hyp1f1_complex((4.0, 2.0, c64(1e200, 1.0))));
    // The numerator of the first term ratio overflows before division by b.
    hint::black_box(hyp1f1_complex((2.0, 1e308, c64(1.5e308, 1.0))));

    // Arb at the binary64 inputs, rounded componentwise.
    xsref::assert_cases(
        hyp1f1_parts,
        2e-15,
        &[((1.0, 15.0, c64(779.0, 300.0)), [f64::INFINITY, -9.950_087_806_942_736e307])],
    );

    for (a, b, z, re, im) in [
        (110.0, 100.0, c64(-750.0, 350.0), 893_443, -586_440),
        (1030.0, 1000.0, c64(-745.0, 1000.0), -1, 1),
        (5002.0, 5000.0, c64(-746.0, 120_000.0), 105, 60),
        (102.0, 100.0, c64(-748.86, 0.0085), 1, 0),
    ] {
        let expected = c64(f64::from(re), f64::from(im)) * DENORM_MIN;
        assert_eq!(xsf::hyp1f1(a, b, z), expected);
    }
}

#[test]
fn test_hyp1f1_complex_unresolved_phase() {
    let input = (1e100, 3e100, c64(0.0, 1e34));
    let actual = hyp1f1_complex(input);
    if !(actual.re.is_nan() && actual.im.is_nan()) {
        // Arb, from the beta integral.
        let expected = c64(-0.803_324_066_304_443_3, 0.595_542_143_341_757_5);
        xsref::assert_close(actual, expected, 2e-15, input);
    }
}

#[test]
fn test_hyp1f1_complex_large_finite_result() {
    let z = c64(-1e300, 1.0);
    assert_eq!(xsf::hyp1f1(-1.0, 1.0, z), c64(1e300, -1.0));
    for b in [0.0, -1.0, f64::from(i32::MIN)] {
        assert_eq!(xsf::hyp1f1(1.0, b, z), c64(f64::INFINITY, 0.0));
    }
}

#[test]
fn test_hyp1f1_complex_kummer_overflow() {
    // Arb; in xsf these are NaN, inf - inf i, Im -291 and -inf - inf i (jorenham/xsf-rust#3597)
    xsref::assert_cases(
        |(a, b, x, y)| hyp1f1_parts((a, b, c64(x, y))),
        3e-14,
        &[
            ((-100.5, 1.04, -500.0, 0.0), [4.198_506_139_470_732e119, 0.0]),
            (
                (-100.5, 1.04, -500.0, 1.0),
                [4.137_516_390_138_453_6e119, -7.167_184_725_036_299e118],
            ),
            ((-100.5, 1.04, -100.0, 0.0), [2.511_093_039_916_600_6e67, 0.0]),
            ((-34.5, 19.3, -669.7, 0.001), [3.216_059_548_855_696e45, -1.540_707_039_558_968_3e41]),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_overflow() {
    // Arb (jorenham/xsf-rust#3823)
    xsref::assert_cases(
        |(a, b, x, y)| hyp1f1_parts((a, b, c64(x, y))),
        5e-16,
        &[
            ((800.0, -9.5, -211.0, 680.0), [f64::INFINITY, f64::NEG_INFINITY]),
            ((15.3, -357.4, 300.0, 1350.0), [f64::NEG_INFINITY, f64::NEG_INFINITY]),
            ((1116.0, -0.54, 335.0, -0.0013), [f64::NEG_INFINITY, f64::INFINITY]),
            ((-1084.0, -1608.0, 4861.0, 69.0), [f64::INFINITY, f64::INFINITY]),
            ((-10.0, -24.5, 1e235, -2e236), [f64::NEG_INFINITY, f64::NEG_INFINITY]),
            // real z
            ((320.0, -39.02, 2194.0, 0.0), [f64::INFINITY, 0.0]),
            ((-579.1, -0.32, 2658.0, 0.0), [f64::NEG_INFINITY, 0.0]),
            // only the intermediate results overflow
            ((15.75, -235.3, 135.5, 602.9), [5.669_204_539_474_71e291, 2.734_851_171_276_868e291]),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_large_b() {
    // Arb references for jorenham/xsf-rust#3757
    xsref::assert_cases(
        hyp1f1_complex,
        1e-14,
        &[
            ((3e-5, 140.0, c64(187.0, 0.0)), c64(1.017_923_286_920_817_5, 0.0)),
            ((0.5, 140.0, c64(187.0, 0.187)), c64(2_164.404_823_084_709_3, 99.066_419_399_902_06)),
            ((0.0686, 128.5, c64(260.5, 0.0)), c64(3.387_783_097_172_710_4e16, 0.0)),
            ((36.0, 102.0, c64(-866.0, 0.0)), c64(1.424_204_102_134_253_2e-38, 0.0)),
            ((100.0, 140.0, c64(-866.0, 0.0)), c64(7.873_278_155_054_002e-104, 0.0)),
            (
                (0.5, 400.0, c64(-866.0, 0.866)),
                c64(0.561_852_593_275_806_5, 1.923_219_512_961_903_3e-4),
            ),
            ((39.82, 266.8, c64(-744.2, 0.0)), c64(1.558_724_324_882_037_5e-24, 0.0)),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_reflected_polynomial() {
    // Arb at the binary64 inputs. Rounding b - a can make the reflected series terminate.
    let b = (-5.0_f64).next_down();
    xsref::assert_cases(
        hyp1f1_parts,
        1e-14,
        &[
            ((1e-15, b, c64(-3.0, 0.0)), [1.094_483_203_115_470_3, 0.0]),
            ((1e-12, -5.0 - 1e-12, c64(-3.0, 0.0)), [1.083_910_482_341_612, 0.0]),
            // (past the reach of the reflected series)
            ((1e-15, b, c64(-5000.0, 0.0)), [2.125_899_906_842_609_4, 0.0]),
            ((1e-15, b, c64(-3.0, 1e-308)), [1.094_483_203_115_470_3, -1.135_118_926_656_25e-309]),
            (
                (-1e-15, (-5.0_f64).next_up(), c64(-3.0, 1.0)),
                [1.054_478_609_628_131_3, -0.115_878_846_698_048_68],
            ),
            (
                (50.0, -1e-300, c64(-150.0, 1.0)),
                [4.720_096_576_471_31e267, 8.605_779_426_094_256e267],
            ),
        ],
    );
    let linear = (1e-16, (-1.0_f64).next_up(), c64(-50.0, 1.0));
    xsref::assert_close(
        hyp1f1_parts(linear),
        [0.099_280_074_525_900_79, 2.143_530_890_886_624_6e-19],
        1e-13,
        linear,
    );

    // Arb references for jorenham/xsf-rust#3769: a - b = n > 0. In xsf, the first four err by 88,
    // 3.5e7, 0.92 and NaN.
    xsref::assert_cases(
        hyp1f1_complex,
        1e-14,
        &[
            (
                (100.0, 20.0, c64(-400.0, 0.4)),
                c64(3.426_254_333_161_968e-117, 9.702_615_418_292_724e-118),
            ),
            (
                (100.5, 0.5, c64(-400.0, 0.4)),
                c64(2.183_239_784_802_349_5e-87, 4.960_258_699_740_642e-88),
            ),
            (
                (100.0, 20.0, c64(-745.0, 0.4)),
                c64(9.879_921_548_898_367e-239, 3.599_269_191_764_527_7e-239),
            ),
            (
                (300.0, 1.0, c64(-1000.0, 1000.0)),
                c64(-5.820_929_668_292_879e-123, -5.618_976_151_975_713e-122),
            ),
            ((100.0, 20.0, c64(-400.0, 0.0)), c64(3.560_540_584_319_954e-117, 0.0)),
            // both parts round to the smallest subnormal
            ((100.0, 20.0, c64(-965.2, 0.6)), c64(5e-324, 5e-324)),
            // near a zero of M(-4, 1, -z)
            (
                (5.0, 1.0, c64(-9.395_07, 1e-14)),
                c64(-1.065_486_298_642_562_6e-9, -1.167_911_337_891_202_7e-17),
            ),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_pole_polynomial() {
    xsref::assert_cases(
        hyp1f1_complex,
        1e-15,
        &[
            // The limit in b at z = 0.
            ((0.5, -3.0, c64(0.0, 0.0)), c64(1.0, 0.0)),
            ((-6.0, -3.0, c64(0.0, 0.0)), c64(1.0, 0.0)),
            ((0.5, 0.0, c64(-0.0, -0.0)), c64(1.0, 0.0)),
            ((f64::INFINITY, -3.0, c64(0.0, 0.0)), c64(1.0, 0.0)),
            ((-1.0, -10.0, c64(1.0, 1.0)), c64(1.1, 0.1)),
            ((-2.0, -3.0, c64(1.0, 1.0)), c64(5.0 / 3.0, 1.0)),
            ((-3.0, -3.0, c64(0.5, 0.5)), c64(35.0 / 24.0, 19.0 / 24.0)),
            ((0.0, 0.0, c64(1.0, 1.0)), c64(1.0, 0.0)),
            // Arb finite sums.
            (
                (-13.0, -26.0, c64(-16.89, 2.029)),
                c64(2.209_632_416_269_669_5e-5, 6.114_519_998_108_056e-5),
            ),
            (
                (-30.0, -300.0, c64(-500.0, 300.0)),
                c64(-247.912_151_099_285_44, -3_795.510_053_590_474),
            ),
            (
                (-37.0, -48.01, c64(-18.3, -16.82)),
                c64(2.055_755_072_980_642_5e-7, -8.328_650_943_671_313e-7),
            ),
            (
                (-37.0, -48.010_001, c64(-18.3, -16.82)),
                c64(2.055_755_885_814_323e-7, -8.328_646_270_623_514e-7),
            ),
            (
                (-17.0, -25.999_999_7, c64(-9.596, 10.18)),
                c64(6.768_678_159_247_673e-4, 1.679_060_869_214_374_8e-3),
            ),
        ],
    );

    assert_eq!(xsf::hyp1f1(-1.0, -1.0, c64(1e300, 1.0)), c64(1e300, 1.0));
    assert_eq!(xsf::hyp1f1(-3.0, -2.0, c64(1.0, 1.0)).re, f64::INFINITY);

    // The squared radius underflows, but the quadratic term contributes to the real part.
    let z = c64(2.0_f64.powi(-539), 2.0_f64.powi(-565));
    let b = 2.0 * z.re;
    let expected = c64(2.778_448_436_856_346_2e-163, -2.0_f64.powi(-26));
    assert_eq!(xsf::hyp1f1(-2.0, b, z), expected);
    assert_eq!(xsf::hyp1f1(-2.0, -b, -z.conj()), -expected);
    assert_eq!(xsf::hyp1f1(-2.0, -2.0, z), c64(1.0, z.im));

    // The legacy real part is closer to the Arb value 4.06349e-42.
    let near_root = xsf::hyp1f1(-2.0, -0.4375, c64(1.3125, 1e-21));
    assert_eq!(near_root, c64(0.0, -6.095_238_095_238_094e-21));
}

#[test]
fn test_hyp1f1_complex_pole_polynomial_linear() {
    let near_root = xsf::hyp1f1(-1.0, -3.0, c64(-2.999_999_999_999_999_6, f64::EPSILON / 2.0));
    assert_eq!(near_root, c64(2.0 * f64::EPSILON / 3.0, f64::EPSILON / 6.0));
    let at_root = xsf::hyp1f1(-1.0, -3.0, c64(-3.0, 0.0));
    assert_eq!(at_root.re.to_bits(), 0.0_f64.to_bits());
    let near_zero = xsf::hyp1f1(-1.0, -3.0, c64(-f64::EPSILON, 1.0));
    assert_eq!(near_zero, c64(1.0 - f64::EPSILON / 2.0, 1.0 / 3.0));

    let opposite_signs = xsf::hyp1f1(-1.0, -f64::MAX, c64(f64::MAX, 1.0));
    assert_eq!(opposite_signs, c64(2.0, 1.0 / f64::MAX));
}

#[test]
fn test_hyp1f1_complex_pole_polynomial_large() {
    // The quadratic 1 - 2*z/b + z^2/(b*(b+1)), evaluated with exact rational arithmetic.
    xsref::assert_cases(
        hyp1f1_parts,
        1e-15,
        &[
            (
                (-2.0, -1_099_511_627_776.0, c64(1e166, 1.0)),
                [8.271_806_125_537_799e307, 1.654_361_225_107_56e142],
            ),
            (
                (-2.0, -4_294_967_296.0, c64(5e163, 3e163)),
                [8.673_617_381_903_519e307, 1.626_303_259_106_91e308],
            ),
        ],
    );
}

#[test]
fn test_hyp1f1_pole_b_zero() {
    // unlike in xsf: these took ~a steps (or were inf for the last two)
    assert!(xsf::hyp1f1(1.13e9, 0.0, 1.0).is_nan());
    // the limit in b
    assert_eq!(xsf::hyp1f1(1.13e9, -0.0, 0.0), 1.0);
    assert!(xsf::hyp1f1(-1.13e9, 0.0, -1.0).is_nan());
    assert!(xsf::hyp1f1(2.0, 0.0, 31.0).is_nan());
    assert!(xsf::hyp1f1(3e9, 0.0, 1.0).is_nan());
}

#[test]
fn test_hyp1f1_pole_b() {
    // unlike in xsf: the first was 6.58e33, and the others inf, -inf and -inf
    for (a, b, x) in [
        (64.0, -119.0, 2.122_456_688_499_689_8e-8),
        (1.0, 0.0, 1.0),
        (0.5, -1.0, -0.5),
        (-1.5, -1.0, 1.0),
    ] {
        assert!(xsf::hyp1f1(a, b, x).is_nan(), "hyp1f1({a}, {b}, {x})");
    }
    // the limit in b
    assert_eq!(xsf::hyp1f1(64.0, -119.0, 0.0), 1.0);
    // a = 0 at the poles
    for (b, x) in [(0.0, 1.0), (-64.0, -1.0), (-3.0, 34.0)] {
        assert_eq!(xsf::hyp1f1(0.0, b, x), 1.0, "hyp1f1(0, {b}, {x})");
    }
    // the polynomials that terminate before the pole, in exact rational arithmetic
    xsref::assert_cases(
        hyp1f1,
        1e-15,
        &[
            ((-5.0, -119.0, 0.5), 1.021_187_203_162_373_7),
            ((-118.0, -119.0, 1.5), 4.425_197_191_300_19),
        ],
    );
}

#[test]
fn test_hyp1f1_polynomial_near_zero() {
    // near a zero of b M(-n, b, x) at b = 0 (Python `fractions`)
    let cases = [
        ((-2.0, 1e-31, 2.0), -3.0),
        ((-2.0, 1e-300, 2.0), -3.0),
        // the exact sum (Arb)
        ((-2.0, 5.250_000_000_000_004, 8.750_000_000_000_005), 2.404_147_520_673_556e-32),
        (
            (-2.0, 2.011_171_189_491_389_6e154, 2.011_171_189_491_389_3e154),
            2.191_280_292_280_588_2e-32,
        ),
        ((-2.0, 1e-12, 2.0), -2.999_999_999_996),
        ((-4.0, 1e-16, 0.935_822_227_524_087_8), -2.635_941_541_213_837_6),
        ((-5.0, 1e-20, 2.571_635_007_646_278_4), 42_821.494_359_256_98),
        // a zero of L_2^(2)
        ((-2.0, 3.0, 2.0), 0.0),
    ];
    xsref::assert_cases(hyp1f1, 1e-15, &cases);
}

#[test]
fn test_hyp1f1_pole_polynomial() {
    // exact rational sums; unlike in xsf, these were NaN, e^-0.5, 9.28e-40, 3.26e14, 9.09e299
    // and 7.25e-12 (e^x times the polynomial M(b - a, b, -x))
    xsref::assert_cases(
        hyp1f1,
        1e-15,
        &[
            ((-3.0, -3.0, 0.5), 1.645_833_333_333_333_3),
            ((-3.0, -3.0, -0.5), 0.604_166_666_666_666_6),
            ((-50.0, -60.0, -100.0), 4.334_668_462_043_815e22),
            ((-5.0, -5.0, -800.0), -2_713_685_014_132.333_5),
            ((-100.0, -100.0, -1000.0), 9.740_196_310_795_686e141),
            ((-7.0, -10.0, -30.0), -14_783.214_285_714_286),
        ],
    );
    // the leading term
    assert_eq!(xsf::hyp1f1(-3.0, -3.0, f64::NEG_INFINITY), f64::NEG_INFINITY);
    assert_eq!(xsf::hyp1f1(-2.0, -3.0, f64::NEG_INFINITY), f64::INFINITY);
    assert_eq!(xsf::hyp1f1(-3.0, -3.0, 1e200), f64::INFINITY);
    // the root x = b of the linear polynomial, and next to it
    assert_eq!(xsf::hyp1f1(-1.0, -2.0, -2.0), 0.0);
    assert_eq!(xsf::hyp1f1(-1.0, -1.0, -1.0 + f64::EPSILON / 2.0), f64::EPSILON / 2.0);
}

#[test]
fn test_hyp1f1_pole_polynomial_complex() {
    // Arb; the terms cancel, which left errors of 1e-11
    xsref::assert_cases(
        |(a, b, z)| xsf::hyp1f1(a, b, z),
        1e-15,
        &[
            (
                (-16.0, -27.0, c64(-9.19, 14.45)),
                c64(-0.006_099_128_810_652_191, -0.002_289_731_692_233_098),
            ),
            (
                (-11.0, -27.0, c64(-17.7, 3.4)),
                c64(-6.144_958_715_253_898e-5, 0.000_159_333_735_237_168_77),
            ),
            (
                (-510.0, -640.0, c64(50.9, 44.1)),
                c64(-3.852_423_182_140_555e17, 1_662_271_942_892_066.2),
            ),
        ],
    );
}

#[test]
fn test_hyp1f1_pole_polynomial_large_b() {
    // Arb sums at the binary64 inputs
    xsref::assert_cases(
        hyp1f1,
        1e-14,
        &[
            ((-2e6, -3e6, -1000.0), 2.846_175_023_770_834e-290),
            ((-600.0, -2e6, -5000.0), 0.222_711_611_486_138_96),
            ((-1219.0, -1.284e7, -1981.0), 0.828_543_381_910_892),
            ((-3e4, -4e6, -900.0), 0.001_169_997_354_541_642),
            ((-2e6, -2.5e6, -5.0), 0.018_315_624_236_234_79),
            ((-1200.0, -1.5e9, -2e5), 0.852_134_698_680_176_4),
            ((-3.0, -1e20, -1e19), 0.729),
            // a = b, the partial sum of e^x, which is e^x here
            ((-2e6, -2e6, -20.0), 2.061_153_622_438_558e-9),
            ((-2e6, -2e6, 500.0), 1.403_592_217_852_837_4e217),
        ],
    );
    assert_eq!(xsf::hyp1f1(-2e6, -2e6, 710.0), f64::INFINITY);
    // too many terms for this underflow
    xsref::assert_nan(hyp1f1, &[(-2e6, -3e6, -2e5)]);
}

#[test]
fn test_hyp1f1_pole_polynomial_tail_underflow() {
    // exact rational sums at the binary64 inputs
    xsref::assert_cases(
        hyp1f1,
        5e-15,
        &[
            ((-100.0, -760.0, -965.0), 1.551_008_270_220_962_9e-28),
            ((-100.0, -760.0, -1030.0), 2.521_344_158_728_501e-22),
            ((-1032.0, -2762.0, -2465.7), 4.000_499_303_663_996_5e-283),
        ],
    );
}

#[test]
fn test_hyp1f1_huge_b_minus_a() {
    // Arb; these took ~(b - a) steps (up to 21 s), and were 0
    xsref::assert_cases(
        hyp1f1,
        1e-14,
        &[
            ((0.5, 1e9, -1e8), 0.953_462_589_242_637_4),
            ((100.3, 2e8, -2e6), 0.368_609_232_323_196_9),
            ((3.7, 2.1e9, -1e9), 0.236_686_301_386_977_8),
            ((-3.7, 1e7, -5e6), 4.482_678_936_020_103),
        ],
    );

    // Arb: 0.9999999990000010005 and 0.99999999996849996850; these were NaN and 1
    xsref::assert_cases(
        hyp1f1,
        1e-15,
        &[
            ((1_000_001.5, -1_000_002.5, 1e-9), 0.999_999_999_000_001),
            ((1_000_001.0, -4e15 - 0.5, 0.126), 0.999_999_999_968_5),
        ],
    );
    // as before
    assert_eq!(xsf::hyp1f1(1_000_001.0, -4e15 - 0.5, 2e-7), 1.0);
    assert_eq!(xsf::hyp1f1(1_000_001.0, -1.0, 0.0), 1.0);

    // DLMF 13.6.3 and 13.6.1; these took ~1e9 steps, and were NaN
    assert_eq!(xsf::hyp1f1(-0.0, 6.3e8, -4.6e10), 1.0);
    assert_eq!(xsf::hyp1f1(1e9, 1e9, f64::INFINITY), f64::INFINITY);
    // these took ~1e9 steps; mpmath: -3.7e30130, and this was NaN
    assert_eq!(xsf::hyp1f1(-1.2e9, -10.2, -1.0), f64::NEG_INFINITY);
    assert!(xsf::hyp1f1(1e9, 2.5, f64::NAN).is_nan());
}

#[test]
fn test_hyp1f1_real_large_neg_x() {
    // Arb; the asymptotic expansion for x <= -30 - |b|
    xsref::assert_cases(
        hyp1f1,
        2e-15,
        &[
            ((2.5, 12.5, -58.0), 0.010_169_921_837_042_717),
            ((6.0, 12.5, -299.0), 5.955_662_501_150_896e-10),
            ((-1.5, 12.5, -777.5), 488.419_339_502_312_94),
            // b < a
            ((5.5, 3.2, -500.0), -2.486_638_737_669_144_3e-15),
            // where the e^x part matters
            ((10.0, 12.0, -52.0), 2.230_325_390_170_200_7e-10),
            // |x|^-a is subnormal
            ((5.9, -8.8, -9e52), 1.271_323_520_223_766_3e-306),
            // the terms first grow
            ((-18.7, 13.5, -420.0), 4.406_520_444_946_065_3e24),
            ((-120.2, 74.8, -21250.0), 4.398_462_803_887_029e266),
            // Gamma(b) and Gamma(b - a) overflow
            ((1.0, 1e-310, -1e6), -1.000_002_000_006e-6),
            // negative Gamma(b - a) from its logarithm
            ((15.6, -19.3, -23000.0), -8.626_028_207_565_448e-47),
            // the expansion misses the tighter bound, and the series is more accurate
            ((-0.75, -3.9, -96000.0), 2_817.187_447_790_748),
        ],
    );
}

#[test]
fn test_hyp1f1_neg_x_no_convergence() {
    // Arb; the series after DLMF 13.2.39 doesn't converge within 500 terms (b + 500 < 0), and these
    // were e^-x times too large
    xsref::assert_cases(
        hyp1f1,
        1e-14,
        &[
            ((2e7 + 0.3, -2e5 - 0.3, -1.0), 2.756_493_631_860_608e43),
            ((10.3, -1e6 - 0.5, -100.0), 1.001_030_581_673_679_5),
            ((-1000.3, -2e5 - 0.3, -100.0), 0.606_364_673_033_219_6),
        ],
    );
}

#[test]
fn test_hyp1f1_beyond_500_terms() {
    // Arb; the series needs over 500 terms (b < 0), and these were 0.854 and NaN
    xsref::assert_cases(
        hyp1f1,
        1e-13,
        &[
            ((2.61, -2_880_000.5, -477.5), 1.000_432_863_835_773_4),
            ((2.5, -50_000.5, -750.0), 1.038_506_615_033_215_6),
        ],
    );
}

#[test]
fn test_hyp1f1_truncated() {
    // Arb; 500 terms are too few, and this was 1.39e126
    let y = xsf::hyp1f1(-2e6 - 0.3, 2_880_000.5, 477.5);
    xsref::assert_close(y, 9.309_477_117_495_915e-145, 1e-14, ());
    // Arb: 2.7e84592; the terms shrink, but grow again near -b
    assert!(xsf::hyp1f1(-800.3, -100_000.5, 100_000.5).is_nan());
}

#[test]
fn test_hyp1f1_large_a() {
    // mpmath; in xsf these are 1.2e87, 3.3e251, 7.9e303, inf, and NaN
    xsref::assert_cases(
        hyp1f1,
        1e-14,
        &[
            ((300.0, 400.0, 1e-10), 1.000_000_000_075),
            ((952.25, 952.24, 5.94), 379.958_556_784_186_2),
            ((57.05, 1.1e7, 1.86), 1.000_009_646_683_708_2),
            ((5.0, 2000.0, -650.0), 0.244_751_044_949_691_12),
            ((2.5, 3000.0, -600.0), 0.633_912_466_368_326_7),
        ],
    );
}

#[test]
fn test_hyp1f1_neg_int_a() {
    // mpmath; in xsf these are 5.4e29, -1.5e24, -1.3387308e-8, and 4.0e63
    xsref::assert_cases(
        hyp1f1,
        1e-13,
        &[
            ((-1000.0, 0.5, 3.0), -4.108_819_740_932_209),
            ((-100.0, 0.5, 30.0), 288_862.419_837_060_44),
            ((-7.0, 950.0, 850.0), -1.338_730_683_179_536_7e-8),
            ((-200.0, 0.001, 50.0), -297_046_447_677_026.5),
            // `p * x` overflows in the recurrence, but the series is fine
            ((-3.0, 5e307, 1.7e308), -13.824),
            // Arb; in xsf these are -1.3e236, NaN, and -3.5e213
            ((-177.0, -15.69, 1163.0), -1.636_892_082_216_213_9e232),
            ((-214.0, -12.26, 1583.0), -9.093_298_251_799_966e285),
            ((-171.0, -15.93, 872.0), -1.714_837_366_074_168_2e202),
            // Arb; just below `f64::MAX`
            (
                (-11.0, -4_503_599_627_370_495.5, 4.750_241_992_313_201e43),
                1.797_693_134_862_286_4e308,
            ),
        ],
    );
    // Arb: -5.3e1286, 3.1e997, -3.0e999, and -1.3e3064; NaN in xsf
    assert_eq!(xsf::hyp1f1(-942.0, -16.5, 8348.0), f64::NEG_INFINITY);
    assert_eq!(xsf::hyp1f1(-5.0, -5.5, 1e200), f64::INFINITY);
    assert_eq!(xsf::hyp1f1(-5.0, -3.5, 1e200), f64::NEG_INFINITY);
    assert_eq!(xsf::hyp1f1(-20.0, -0.5, 1e154), f64::NEG_INFINITY);
}

#[test]
fn test_hyp1f1_neg_int_a_overflow() {
    // the signs are those of Arb
    xsref::assert_cases(
        |(a, b, x)| xsf::hyp1f1(a, b, x),
        0.0,
        &[
            ((-622.0, 1.443, 2615.0), f64::INFINITY),
            ((-401.0, 2.5, 1800.0), f64::NEG_INFINITY),
            ((-1000.0, -200.5, 1500.0), f64::INFINITY),
            ((-1400.0, -200.5, 3000.0), f64::NEG_INFINITY),
            ((-400.0, -500.0, 2000.0), f64::INFINITY),
        ],
    );
    // Arb; near `f64::MAX`
    xsref::assert_cases(
        |(a, b, x)| xsf::hyp1f1(a, b, x),
        1e-13,
        &[
            ((-362.0, -536.0, 2219.6), 1.686_835_248_771_972_3e308),
            // next to a zero, where the rounding of b + k matters
            ((-462.0, -0.131_953_651_735_925, 1_429.502_557_620_596_2), 7.452_863_387_526_064e307),
            (
                (-1467.0, 3.009_886_244_115_873, 1_517.797_930_414_699_7),
                -1.707_780_814_952_975_2e308,
            ),
            // the last step of the recurrence overflows
            ((-2.0, 1000.0, 1e156), 9.990_009_990_009_99e305),
            ((-2.0, 50.0, 1e155), 3.921_568_627_450_980_4e306),
        ],
    );
}

#[test]
fn test_hyp1f1_neg_int_a_overflow_unsure() {
    // Arb; the recurrence loses the sign or the magnitude (-1.1e743 for the second one)
    let y = xsf::hyp1f1(-1188.0, -387.999_999, 33.8);
    xsref::assert_close(y, -8.421_080_671_104_234e50, 1e-14, ());
    assert_eq!(xsf::hyp1f1(-1920.0, -1799.9, 1500.0), f64::NEG_INFINITY);
    // NaN at a pole above a, and at infinite x
    xsref::assert_nan(
        |(a, b, x)| xsf::hyp1f1(a, b, x),
        &[(-10.0, -3.0, 5.0), (-400.0, 2.5, f64::INFINITY)],
    );
}

#[test]
fn test_hyp1f1_neg_int_a_large_neg_x() {
    // Arb; in xsf these are 0, 0, NaN, NaN, NaN, and 0
    xsref::assert_cases(
        hyp1f1,
        1e-15,
        &[
            ((-20.0, 112.0, -1e5), 2.136_220_915_354_391e58),
            ((-20.0, 112.5, -1e5), 1.967_605_997_530_539_6e58),
            ((-14.0, 178.0, -1e5), 1.945_825_504_001_227e38),
            ((-14.0, 178.0, -30_876_068.237_608_302), 1.355_964_082_479_270_9e73),
            ((-14.0, 178.0, -1e6), 1.899_607_476_553_516e52),
            ((-20.0, 112.0, -7e4), 1.723_751_295_724_496_3e55),
        ],
    );
}

#[test]
fn test_hyp1f1_neg_b_polynomial_large_neg_x() {
    // Arb at the binary64 inputs.
    xsref::assert_cases(
        hyp1f1,
        1e-15,
        &[
            ((-13.0, -140.5, -4e11), -1.430_791_483_878_843_8e123),
            ((-2.0, -3.5, -2e154), 4.571_428_571_428_572e307),
        ],
    );
    assert_eq!(xsf::hyp1f1(-2.0, -3.5, -1e300), f64::INFINITY);
    assert_eq!(xsf::hyp1f1(-3.0, -3.5, -1e300), f64::NEG_INFINITY);
}

#[test]
fn test_hyp1f1_neg_b_polynomial_rounding() {
    // At degree three x is near a root. The degree-four result is well conditioned.
    let b = -1e7 - 0.5;
    assert_eq!(xsf::hyp1f1(-4.0, b, b + 4.0 / 3.0), 3.000_000_633_333_512e-14);
    // The low part puts the result above a subnormal midpoint.
    assert_eq!(xsf::hyp1f1(-1000.0, -9999.5, -12880.0), 1.627_832_851_497_533_4e-308);
    let b = -1.25;
    assert_eq!(xsf::hyp1f1(-1.0, b, -0.2), 0.84);
    assert_eq!(xsf::hyp1f1(-1.0, b, b).to_bits(), 0);
    for (b, dx) in [(b, -f64::EPSILON), (b, f64::EPSILON), (-8.875, 136.0 * f64::EPSILON)] {
        assert_eq!(xsf::hyp1f1(-1.0, b, b + dx), dx / -b);
    }
    for x in [-1e6, -1.999e6] {
        assert_eq!(xsf::hyp1f1(-1e6, -2e6 - 0.5, x).to_bits(), 0);
    }
}

#[test]
fn test_hyp1f1_neg_b_terminating_series() {
    // Arb at the binary64 inputs.
    assert_eq!(xsf::hyp1f1(-1e6, -1e9 - 0.5, -1e3), 0.367_879_257_599_524_7);
    assert_eq!(xsf::hyp1f1(-9.0, -16.25, -10.83), 3.023_880_238_839_397_4e-6);
}

#[test]
fn test_hyp1f1_long_laguerre() {
    // Arb at b = 2.5 and x = 3. The recurrence loses accuracy at these degrees.
    xsref::assert_cases(
        |a| hyp1f1((a, 2.5, 3.0)),
        4e-15,
        &[(-100_000.0, 6.385_968_463_628_578e-6), (-1_000_000.0, 5.349_303_121_651_742e-7)],
    );
}

#[test]
fn test_hyp1f1_complex_long_laguerre() {
    // Arb (jorenham/xsf-rust#3659), beyond the Laguerre recurrence cap
    let x = 2.0_f64.powi(-80);
    xsref::assert_cases(
        hyp1f1_parts,
        2e-14,
        &[
            ((-1_000_001.0, 1_000_001.0 * x, c64(x, 0.0)), [4.135_903_062_765_138_4e-19, 0.0]),
            ((-1e7, 1.5, c64(0.001, 0.0)), [-0.004_368_651_834_651_179, 0.0]),
            ((-1e7, 0.1, c64(1e-5, 0.0)), [-2.968_958_469_437_492_6, 0.0]),
            ((-1e7, 50.0, c64(0.001, -0.0)), [-3.013_612_916_464_516e-37, 0.0]),
            ((-1.001e6, 1e-310, c64(1e-8, 0.0)), [-9.959_983_513_695_61e307, 0.0]),
            ((-1.001e6, 1e-304, c64(0.001, 0.0)), [1.041_381_038_261_569e304, 0.0]),
            ((-1.001e6, 375.0, c64(1.0, 0.0)), [-7.4e-323, 0.0]),
            ((-1.001e6, 400.0, c64(1.0, 0.0)), [0.0, 0.0]),
        ],
    );
    // Rounding the log scale for subnormal b can cost 1.1e-13.
    let tiny = (-1.001e6, 5e-324, c64(5e-324, 0.0));
    xsref::assert_close(hyp1f1_parts(tiny), [-1_000_999.0, 0.0], 2e-13, tiny);
    // Arb, near the 260th zero
    let near_zero = (-1_000_001.0, 1.5, c64(0.166_796_024_803_771, 0.0));
    xsref::assert_close(
        hyp1f1_parts(near_zero),
        [-9.726_417_141_947_63e-17, 0.0],
        5e-16,
        near_zero,
    );
}

#[test]
fn test_hyp1f1_complex_neg_int_a() {
    // Arb (jorenham/xsf-rust#3678); in xsf the first three are -1.1e20, -2.1e124 and NaN
    xsref::assert_cases(
        hyp1f1_complex,
        1e-14,
        &[
            ((-40.0, 1.0, c64(100.0, 0.0)), c64(1.237_326_923_997_350_3e20, 0.0)),
            ((-292.0, 0.2604, c64(122.8, 0.0)), c64(-5.254_866_130_484_032e26, 0.0)),
            ((-854.0, 0.7643, c64(976.1, 0.0)), c64(8.140_674_556_303_983e210, 0.0)),
            (
                (-40.0, 1.0, c64(100.0, 1e-10)),
                c64(1.237_326_923_997_350_3e20, 23_904_106_775.878_597),
            ),
            (
                (-40.0, 1.0, c64(100.0, 100.0)),
                c64(1.208_937_010_124_821e35, -2.520_849_511_272_980_5e35),
            ),
            (
                (-100.0, 2.5, c64(0.0, 50.0)),
                c64(3.589_859_801_890_39e38, -3.246_028_686_896_843_3e38),
            ),
            (
                (-980.0, 14.0, c64(-42.0, 42.0)),
                c64(-2.340_756_380_885_979_4e162, -5.802_946_662_068_494e160),
            ),
            ((-70.0, -3.3, c64(14.6, 0.0)), c64(171_385_681.479_266_7, 0.0)),
            ((-600.0, -20.5, c64(100.0, 0.0)), c64(-9.222_975_056_995_27e52, 0.0)),
            ((-5.0, -10.5, c64(-2.0, 1.0)), c64(0.320_197_930_724_246_5, 0.187_045_290_450_863_2)),
            ((-5.0, -2.5, c64(1.0, 2.0)), c64(2.822_222_222_222_222_4, 104.977_777_777_777_77)),
            ((-1000.0, 1.0, c64(2000.0, 10.0)), c64(f64::NEG_INFINITY, f64::NEG_INFINITY)),
            // the exact rational value
            ((-4.0, 5e307, c64(1.7e308, 1e300)), c64(33.177_599_999_999_98, 1.105_92e-6)),
            ((-100_000.0, 1e-12, c64(0.0, 2e-17)), c64(0.999_999_999_998, -2.0)),
            (
                (-100_000.0, 1e-3, c64(-2e-8, 1e-12)),
                c64(3.001_998_647_771_756, -1.001_998_980_711_604_1e-4),
            ),
            (
                (-1000.0, 1e-8, c64(1.1e-11, 1e-17)),
                c64(-0.099_999_993_956_050_12, -9.999_999_890_110_002e-7),
            ),
            (
                (-100.0, -10.5, c64(20.0, 20.0)),
                c64(1.221_771_180_814_667_9e32, -4.290_463_123_245_719_4e32),
            ),
            (
                (-1000.0, -10.5, c64(100.0, 100.0)),
                c64(-3.502_166_191_466_332e165, 4.720_712_459_278_400_5e165),
            ),
            // Well-conditioned negative-b polynomials on either side of the cubic cutoff.
            ((-3.0, -4.5, c64(10.0, 5.0)), c64(28.301_587_301_587_3, 57.301_587_301_587_304)),
            ((-4.0, -5.5, c64(10.0, 5.0)), c64(17.796_536_796_536_795, 160.634_920_634_920_63)),
            // 1425/1024 is a root of M(-2, -399/1024, x)
            (
                (-2.0, -0.389_648_437_5, c64(1.391_601_562_5, 1e-24)),
                c64(4.204_816_040_100_25e-48, -6.570_025_062_656_641e-24),
            ),
        ],
    );
    // Arb; the sum overflows midway, and the degree-365 recurrence errs by 1.1e-14
    let large = (-365.0, 56.82, c64(-1101.0, 0.0));
    xsref::assert_close(hyp1f1_complex(large), c64(1.248_403_435_172_514e308, 0.0), 2e-14, large);
    // Arb; the sums overflow midway near real zeros, where |z M'(z) / M(z)| is about 1e8
    xsref::assert_cases(
        hyp1f1_complex,
        4e-9,
        &[
            (
                (-600.0, -10.5, c64(401.143_32, 4e-6)),
                c64(3.156_942_249_289_894_8e104, -3.347_120_226_637_283e104),
            ),
            (
                (-1000.0, -10.5, c64(999.074_27, 5e-6)),
                c64(-1.777_707_468_890_667_5e237, 5.903_394_009_271_655_3e237),
            ),
        ],
    );
    // Arb; the sums cancel for |z| < -b
    xsref::assert_cases(
        hyp1f1_complex,
        5e-14,
        &[
            (
                (-1927.0, -12.71, c64(4.364, 0.1805)),
                c64(1.198_578_630_193_477_6e19, 2.173_295_647_419_374_3e18),
            ),
            (
                (-387.0, -48.64, c64(3.305, 0.001_303)),
                c64(58_177_857_849_649.15, 3_912_024_497_565.963_4),
            ),
            (
                (-1354.0, -12.49, c64(0.2496, 0.013_06)),
                c64(42_506_730.012_511_4, 18_338_166.511_366_736),
            ),
        ],
    );
    // b = 2^-20 and z = 2^-22 + 3 * 2^-45, near the first zero
    let near_zero = (-4.0, 9.536_743_164_062_5e-7, c64(2.384_186_643_666_908e-7, 0.0));
    xsref::assert_close(
        hyp1f1_complex(near_zero),
        c64(-1.136_866_999_377_238_2e-13, 0.0),
        2e-12,
        near_zero,
    );
}

#[test]
fn test_hyp1f1_complex_large_a() {
    // mpmath; in xsf these have a relative error of 3.5e3, 1.3e-6, 9.7e72, and 8.6e248
    xsref::assert_cases(
        hyp1f1_complex,
        1e-11,
        &[
            ((30.0, 70.0, c64(0.0, 20.0)), c64(-0.320_661_290_060_071_9, 0.381_802_776_457_525_86)),
            ((10.0, 50.0, c64(5.0, 30.0)), c64(0.602_663_421_239_993_6, -0.092_796_424_643_608_8)),
            (
                (0.5, 400.0, c64(-30.0, -1.0)),
                c64(0.964_479_298_872_970_2, -0.001_121_758_543_499_657_6),
            ),
            ((952.25, 952.24, c64(5.94, 0.0)), c64(379.958_556_784_186_2, 0.0)),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_large_a_cut_off_series() {
    // Arb
    xsref::assert_cases(
        hyp1f1_complex,
        1e-9,
        &[
            (
                (35000.0, 89.1, c64(-4.3, -3.6)),
                c64(8.037_958_943_703_134e28, -1.397_668_828_626_738_8e29),
            ),
            (
                (22000.0, 119.3, c64(-8.2, 8.0)),
                c64(1.345_899_426_677_591_7e35, 7.768_879_862_900_483e34),
            ),
            (
                (28000.0, 154.9, c64(-9.1, 3.9)),
                c64(-2.312_818_303_929_182_2e-61, 2.021_383_487_323_437_5e-61),
            ),
            (
                (-7700.5, 120.0, c64(20.0, -20.0)),
                c64(4.735_573_333_996_561_4e35, -4.223_033_834_936_152e35),
            ),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_huge_a_or_b() {
    // Arb; #2259, a or b - a (for Re z < 0) of 1e8 to 1e9. Check each component so the tiny
    // imaginary part is tested.
    xsref::assert_cases(
        hyp1f1_parts,
        1e-15,
        &[
            ((1e8, 1e20, c64(0.0, 1e10)), [0.999_950_000_416_165_3, 0.009_999_833_334_161_665]),
            ((1e9, 1e20, c64(0.0, 1e10)), [0.995_004_165_273_050_8, 0.099_833_416_646_328_98]),
            ((1_038_646_717.74, 1.78e244, c64(0.0, 8.2e49)), [1.0, 4.784_777_014_307_866e-186]),
            ((1e8, 1e20, c64(1.0, 0.0)), [1.000_000_000_001, 0.0]),
            ((1e6, 1e9, c64(-3.0, 0.0)), [0.997_004_495_507_855, 0.0]),
            ((1.0, 1e9, c64(-3.0, 0.0)), [0.999_999_997, 0.0]),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_large_a_cancelling() {
    // Arb; a or b - a (for Re z < 0) just above 1e5, where the series cancels
    xsref::assert_cases(
        hyp1f1_parts,
        1e-10,
        &[
            (
                (100_001.0, 2.0, c64(0.0, 0.5)),
                [7.613_849_020_162_093e132, 1.661_329_739_503_941_4e133],
            ),
            (
                (2.0 - 100_001.5, 2.0, c64(-1.0 / 512.0, 1.0)),
                [6.954_689_299_823_348e189, 1.092_693_142_829_302_7e190],
            ),
        ],
    );
}

#[test]
fn test_hyp1f1_complex_asymptotic() {
    // mpmath; scipy/xsf#398 (~1e-8 because the asymptotic expansion is truncated)
    let cases = [
        ((0.5, 1.5, c64(5.0, -25.0)), c64(0.242_995_298_734_033_47, 2.780_418_451_436_882)),
        (
            (1.25, 2.5, c64(-11.0, 20.0)),
            c64(0.007_180_913_061_977_942_4, 0.028_317_020_033_024_477),
        ),
        ((0.25, 3.5, c64(-2.0, 30.0)), c64(0.520_732_899_622_106_7, 0.194_475_861_451_502_78)),
    ];
    xsref::assert_cases(hyp1f1_complex, 2e-8, &cases);
    for ((a, b, z), _) in cases {
        assert_eq!(xsf::hyp1f1(a, b, z.conj()).conj(), xsf::hyp1f1(a, b, z), "{a}, {b}, {z}");
    }

    // Arb (jorenham/xsf-rust#3468)
    xsref::assert_cases(
        |(a, b, x, y)| hyp1f1_parts((a, b, c64(x, y))),
        1e-14,
        &[
            ((4.9, 5.5, 4.0, 1e150), [1.847_954_423_650_647_2e-89, 1.370_363_613_560_776_6e-88]),
            ((-2.5, 7.5, 500.0, -5.0), [-5.672_763_974_809_367e192, -2.999_871_777_815_454_7e193]),
            ((1.5, 2.5, -1000.0, 1.0), [4.203_735_530_289_893_7e-5, 6.305_605_922_770_335e-8]),
            ((4.55, 5.5, 4.0, 1e80), [2.069_757_699_534_945_7e-74, 9.831_190_279_151_64e-75]),
            ((1.5, 2.5, 712.0, 1.0), [1.881_747_295_131_460_7e306, 2.921_620_560_652_597e306]),
            ((2.5, 4.2, 100.0, 1e-300), [6.086_216_916_593_465e40, 5.984_321_842_601_805e-260]),
            ((1.0, 3.0, 0.0, 1e150), [3.446_414_470_444_688e-300, 2e-150]),
            ((1.0, 3.0, 1.0, 1e150), [3.931_762_171_430_009e-300, 2e-150]),
            ((1e-20, 2.5, 0.0, 1e10), [1.0, 1.570_796_326_644_896_6e-20]),
            ((f64::from_bits(1), 2.5, 0.0, 1e10), [1.0, 1e-323]),
            ((-0.75, 1.5, -1e308, 1e-8), [7.821_928_539_575_39e230, -5.866_446_404_681_543e-86]),
            ((2.5, 4.2, 40.0, 1e-312), [2.433_414_616_559_200_5e15, 2.333_988_913_756_686e-297]),
            ((1.0, 1.5, -42.0, 1e-307), [0.012_051_876_307_843_943, 2.905_891_210_325_6e-311]),
            ((2.5, 4.2, 2000.0, f64::from_bits(1)), [f64::INFINITY, f64::INFINITY]),
            ((1.0, 35.0, 40.0, 0.0), [19.980_439_942_651_124, 0.0]),
            ((2.0, 0.5, 40.0, 1.0), [5.578_012_688_633_915e19, 9.428_967_629_705_66e19]),
            ((1.0, 0.5, 40.0, 1.0), [1.398_035_654_768_682_2e18, 2.238_352_786_561_154_6e18]),
            ((-1e-18, 1.5, 47.3, 0.001), [0.018_922_218_810_006_605, -0.000_949_253_387_613_619_9]),
            // Arb, where Im(z)/|z| underflows before the final scaling.
            (
                (-2.5, 1.5, -1e100, 1e-250),
                [1.477_044_875_754_596_8e249, -3.692_612_189_386_492e-101],
            ),
            (
                (-0.25, -0.250_000_000_000_000_06, -1e100, 1e-209),
                [2_720_971_675.674_149_5, -6.802_429_189_185_374e-301],
            ),
            // An inexact shift can leave the real-axis expansion without a usable result.
            ((1e-310, -7.5, -42.0, -f64::from_bits(1)), [1.0, 0.0]),
            ((-0.5, 0.5, 0.0, 1e308), [1.253_314_137_315_500_3e154, -1.253_314_137_315_500_3e154]),
        ],
    );
}

#[test]
fn test_hyp1f1_neg_a() {
    // mpmath; in xsf these are 5.5e8, -9.7e28, -2.6, -0.037, -1.5e15, and NaN
    xsref::assert_cases(
        hyp1f1,
        1e-11,
        &[
            ((-1000.5, 1.0, 1.0), 0.155_652_734_227_881_56),
            ((-1000.5, 0.5, 3.0), -4.156_338_175_187_512),
            ((-1000.5, 0.5, 0.4), -0.827_579_317_701_538),
            ((1100.5, 100.0, -5.0), 1.667_059_039_325_649_8e-31),
            ((-100.7, 10_000.0, 11_000.0), 4.939_183_825_283_591e-113),
            ((-20_000.25, 3.0, 50.0), -1_296.785_197_037_247_8),
        ],
    );
}

#[test]
fn test_hyp1f1_neg_a_cancellation() {
    // mpmath; in xsf these have a relative error of 9.6e-10, 1.3e-9, 2.7e-9, and 2.9e-10
    xsref::assert_cases(
        hyp1f1,
        1e-13,
        &[
            ((-14.5636, 15.2965, 12.1738), 4.568_079_699_381_592e-5),
            ((-10.4812, 28.7818, 52.9447), 5.599_261_569_881_319e-4),
            ((-420.49, 2.1344, 0.20916), -0.014_790_768_773_875_595),
            ((38.8876, 25.9916, -17.909), -1.752_305_173_630_152e-13),
        ],
    );
}

#[test]
fn test_hyp1f1_huge_neg_a() {
    // Arb; DLMF 13.2.39 gives a polynomial of degree 10^5 < a - b <= 10^6
    xsref::assert_cases(
        hyp1f1,
        1e-12,
        &[
            ((3e5, 1.0, -0.01), -0.027_636_911_294_932_15),
            ((3e5, 30.0, -1.0), 4.867_432_831_661_024e-51),
            ((1e6, 30.0, -0.1), -6.454_678_759_269_63e-44),
        ],
    );
}

#[test]
fn test_hyp1f1_long_terminating_series_at_pole() {
    // Arb evaluation of the positive terminating polynomial.
    xsref::assert_cases(
        hyp1f1,
        1e-13,
        &[
            ((-600.0, -700.0, 1000.0), 1.084_726_577_449_080_7e303),
            ((-1e6, -1e100, 6.8e96), 1.659_144_858_243_358_7e295),
        ],
    );
}

#[test]
fn test_hyp1f1_terminating_series_at_pole_past_cap() {
    // Arb evaluation of the positive terminating polynomial.
    xsref::assert_cases(
        hyp1f1,
        4e-15,
        &[
            ((-1931.0, -1933.0, 394.0), 8.204_538_065_236_115e170),
            ((-2086.0, -3804.0, 800.0), 2.509_564_864_626_795e181),
            ((-2e6, -3e6, 1000.0), 3.262_634_502_916_207e289),
            ((-1e12, -2e12, 1000.0), 1.403_592_130_128_326_5e217),
        ],
    );
}

#[test]
fn test_hyp1f1_overflowing_terminating_denominator() {
    assert_eq!(xsf::hyp1f1(-2.0, -1e308, 1e308), 4.0);
    assert!((xsf::hyp1f1(-3.0, -1e308, 1e308) - 8.0).abs() <= 2.0 * f64::EPSILON * 8.0);
    // Arb at the exact binary64 inputs, summing the terminating polynomial.
    xsref::assert_cases(
        hyp1f1,
        1e-13,
        &[
            ((-1000.0, -1e308, 1e307), 2.469_932_918_005_820_6e41),
            ((-1000.0, -1e308, 1e308), 1.071_508_607_186_267_3e301),
        ],
    );
}

#[test]
fn test_hyp1f1_long_terminating_pole_near_overflow() {
    // Arb at the exact inputs, summing the positive terminating polynomial.
    xsref::assert_cases(
        hyp1f1,
        1e-14,
        &[
            ((-600.0, -700.0, 1022.0), 5.895_178_797_470_871e307),
            ((-600.0, -700.0, 1024.2), 1.737_627_851_185_089_2e308),
        ],
    );
    assert_eq!(xsf::hyp1f1(-600.0, -700.0, 1024.4), f64::INFINITY);
    assert_eq!(xsf::hyp1f1(-501.0, -502.0, 772.55), f64::INFINITY);
    assert_eq!(xsf::hyp1f1(-550.0, -551.0, 753.310_249_804_173_7), f64::INFINITY);

    for (a, b, x, value) in [
        (-501.0, -502.0, 772.517_306_908_151_7_f64, 1.797_693_134_862_289_2e308),
        (-600.0, -700.0, 1_024.269_218_830_369_7, 1.797_693_134_862_250_2e308),
        (-1000.0, -1e100, 1.033_549_346_583_912_3e100, 1.797_693_134_862_161_2e308),
    ] {
        assert_eq!(xsf::hyp1f1(a, b, x), value);
        let next = x.next_up();
        assert_eq!(xsf::hyp1f1(a, b, next), f64::INFINITY);
    }
}

#[test]
fn test_hyp1f1_poly_underflow() {
    // Arb, rounded to the nearest subnormal
    let abx = [(-1e5, 300.0, 15.0), (-1e5, 300.0, 17.0)];
    let expected = [5.488_687_915_453e-311, 8.469_77e-319];
    assert_eq!(abx.map(|(a, b, x)| xsf::hyp1f1(a, b, x)), expected);
    // Arb: -1.3e-415 and -4.8e-459, which round to -0
    let abx = [(-1e5, 300.0, 100.0), (100_300.0, 300.0, -100.0)];
    let actual = abx.map(|(a, b, x)| xsf::hyp1f1(a, b, x).to_bits());
    assert_eq!(actual, [(-0.0_f64).to_bits(); 2]);
}

#[test]
fn test_hyp1f1_kummer_polynomial_deep_tail() {
    // Arb applied to the terminating Kummer polynomial.
    xsref::assert_cases(
        |(a, x)| hyp1f1((a, 1.0, x)),
        4e-15,
        &[
            ((20.0, -750.0), -4.034_504_366_728_602e-289),
            ((20.0, -745.0), -5.255_218_942_910_365e-287),
            ((10.0, -750.0), -3.527_617_500_936_624e-306),
            ((111.0, -1050.0), 2.998_630_907_862_006_3e-308),
            ((21.0, -800.0), 1.040_938_820_468_023_4e-308),
            // within the Laguerre root bound 4n + 2b
            ((300.0, -1000.0), 1.938_459_348_954_332_4e-219),
        ],
    );
    // Arb, rounded to the nearest subnormal
    assert_eq!(xsf::hyp1f1(400.0, 200.0, -745.0), f64::from_bits(8));
    // -0.519 and -0.473 times the smallest subnormal, on either side of the midpoint
    assert_eq!(xsf::hyp1f1(67.0, 10.0, -929.6), -f64::from_bits(1));
    let below_half_min_subnormal = xsf::hyp1f1(67.0, 10.0, -929.7);
    assert_eq!(below_half_min_subnormal.to_bits(), (-0.0_f64).to_bits());
    assert_eq!(xsf::hyp1f1(100.0, 1.0, -1100.0).to_bits(), (-0.0_f64).to_bits());
    assert_eq!(xsf::hyp1f1(999_998.0, 1.0, -4_000_003.0).to_bits(), (-0.0_f64).to_bits());
    assert_eq!(xsf::hyp1f1(1_000_001.0, 1.0, -4_000_003.0).to_bits(), 0.0_f64.to_bits());
}

#[test]
fn test_hyp1f1_rounded_kummer_beyond_last_root() {
    // Arb at the binary64 inputs, with increasing contributions from the residue of b - a.
    xsref::assert_cases(
        hyp1f1,
        1e-14,
        &[
            ((205.3, 20.3, -800.0), -5.175_941_947_918_266e-209),
            ((199.7, 0.7, -907.0), -4.456_136_565_266_812_4e-204),
            ((160.8, 0.8, -810.0), -3.041_769_614_693_199e-179),
        ],
    );
}

#[test]
fn test_hyp1f1_kummer_linear_subnormal() {
    // Round exp(x) * (b + x) / b at high precision.
    let cases = [
        (2.0, 1.0, -745.0, (-f64::from_bits(425)).to_bits()),
        (1.5, 0.5, -750.0, (-f64::from_bits(6)).to_bits()),
        (0.5, -0.5, -750.0, f64::from_bits(6).to_bits()),
        (1_098.337_123_444_633_3, 1_097.337_123_444_633_3, -744.0, 0),
        (2.0, 1.0, -f64::MAX, (-0.0_f64).to_bits()),
        (0.5, -0.5, -f64::MAX, 0),
    ];
    for (a, b, x, expected) in cases {
        assert_eq!(xsf::hyp1f1(a, b, x).to_bits(), expected, "{a}, {b}, {x}");
    }
}

#[test]
fn test_hyp1f1_tricomi_bessel_tail() {
    // Arb references where Tricomi's expansion uses a Bessel sequence.
    xsref::assert_cases(
        hyp1f1,
        3e-15,
        &[
            ((-77.25, 1.0, 8.5), 7.792_039_960_651_613),
            ((-48.5, 2.5, 8.5), 0.125_724_629_414_054_32),
        ],
    );
}

#[test]
fn test_hyp1f1_double_double_before_tricomi() {
    // Arb. The plain series loses over half its digits and Tricomi errs by about 2e-13. In the
    // others it cancels by 7e2 and 8e4, where Tricomi doesn't apply (in xsf: 115 and 6.7e3 eps).
    xsref::assert_cases(
        hyp1f1,
        f64::EPSILON,
        &[
            ((-38.75, 7.5, 4.5), 1.545_243_543_761_355e-6),
            ((-3.934, 16.45, 11.71), -0.011_656_329_865_903_165),
            ((-10.32, 9.858, 5.121), 6.052_072_737_197_477e-4),
        ],
    );
}

#[test]
fn test_hyp1f1_large_neg_a_oscillating() {
    // Arb; the last value is -5e537
    xsref::assert_cases(
        hyp1f1,
        2e-14,
        &[
            ((-1500.5, 5.0, 900.0), -4.142_425_349_012_904e182),
            ((-2e4, 60.0, 300.0), 2.309_557_708_681_809_2e-57),
            ((-1e6, 2.5, 20.0), 8.159_783_719_889_67e-4),
            // past the 10^6 steps of a recurrence
            ((-1.001e6, 2.5, 500.0), -5.441_389_705_596_444e99),
            ((-3e6, -3.5, 40.0), 8.887_529_725_120_336e23),
            ((-1e8, 30.0, 0.25), 1.797_017_695_935_260_6e-79),
            ((1e9, 0.5, -1.5), 0.400_605_236_278_646_7),
            ((-2e6, 1.5, 2500.0), f64::NEG_INFINITY),
        ],
    );
}

#[test]
fn test_hyp1f1_huge_neg_a_tricomi() {
    // Arb; the series cancels, and the recurrences in a lose digits or take over 10^6 steps
    // (condition numbers 1e3, 1e2, 4e2, 1e2, 2e5, and 3e3)
    xsref::assert_cases(
        hyp1f1,
        1e-10,
        &[
            ((-999_999.8, 0.5, 0.1), -0.572_048_140_852_985_2),
            ((1e6 + 0.3, 1.0, -0.1), -0.029_517_956_327_592_655),
            ((100_000.3, 0.5, -0.1), 0.463_461_893_294_257_1),
            ((-100_000.3, 300.0, 0.1), 3.699_009_173_383_038e-16),
            ((1e6 + 0.3, 300.0, -0.1), -3.953_672_642_019_636_4e-140),
            ((-2.3, 1e-20, 4.343_478_260_869_565e-21), 0.001_000_000_000_000_050_2),
            // integer `a` past the 10^6 steps of the polynomial
            ((-1e7, 1.0, 1.0), -0.016_002_420_737_843_012),
            ((-2_147_483_647.0, 1.0, 1e-6), -0.058_394_171_687_540_5),
        ],
    );
}

#[test]
fn test_hyp1f1_huge_neg_a_tricomi_scaling() {
    // Arb; `b` far above `t = sqrt(2 (b - 2a) x)`, where the `J_v` of Tricomi's expansion underflow
    // (condition numbers 1e2, 45, and 3e2)
    xsref::assert_cases(
        hyp1f1,
        1e-13,
        &[
            ((1e6 + 0.3, 3000.0, -0.1), 2.767_870_543_528_383e-15),
            ((-299_989.44, 801.9, 0.039_59), 3.212_622_595_478_475_4e-7),
            ((-647_118.44, 1839.0, 0.2452), 3.858_006_441_225_035e-39),
        ],
    );

    // Arb; the prefactor `Gamma(b) (t/2)^(1-b)` of Tricomi's expansion for large and tiny `b`
    // (condition numbers 12 and 29)
    xsref::assert_cases(
        hyp1f1,
        1e-14,
        &[
            ((-3000.3, 79.07, 0.1), 0.020_380_553_037_493_01),
            ((-79.5, 1e-300, 2.0), 3.559_294_019_842_940_4e300),
        ],
    );

    // Arb; where only that prefactor (times `e^(x/2)`) overflows, for tiny `b` and large `x`
    // (condition numbers 29, 2e2, and 3e6)
    xsref::assert_cases(
        hyp1f1,
        1e-14,
        &[
            ((-79.5, 1e-307, 2.0), 3.559_294_019_842_941e307),
            ((10_000.3, 5e-308, -0.1), 2.153_758_520_051_220_8e307),
        ],
    );
    xsref::assert_cases(
        hyp1f1,
        1e-9,
        &[((-100_000_000.5, 0.5, 1420.0), -4.922_030_132_579_361e307)],
    );
}

#[test]
fn test_hyp1f1_large_x() {
    // mpmath; in xsf these are -1.0e286, -1.6e194, 1788, NaN, 6.4e214, -2.56741098e157,
    // -1.2e252, accurate, accurate, and 1 (stopping at the negligible first term)
    xsref::assert_cases(
        hyp1f1,
        1e-14,
        &[
            ((-0.5, 0.5, 700.0), -7.260_094_358_424_212e300),
            ((-0.25, 10.0, 500.0), -2.309_342_355_757_666e194),
            ((0.5, 100.0, 140.0), 1_839.818_976_462_603_8),
            ((0.5, 200.0, 545.0), 1.682_375_001_297_950_4e63),
            ((-0.5, -10.5, 450.0), 6.642_084_214_977_351e214),
            ((10.5, -50.25, 200.0), -2.567_411_032_674_188e157),
            ((1.2, 0.7, -600.0), -1.702_996_271_829_136_5e-4),
            ((1e-20, 0.5, 100.0), 4.788_753_000_993_948e22),
            ((1e-20, -0.5, 100.0), -9.481_239_629_384_337e24),
            ((-1e-20, 1000.0, 1500.0), -2.716_385_691_893_235e20),
        ],
    );
}

#[test]
fn test_hyp1f1_large_positive_x_roundoff() {
    // Arb at 1000 bits, summing the defining series at the exact binary64 inputs.
    xsref::assert_cases(
        hyp1f1,
        1e-15,
        &[
            ((479.7, 480.8, 690.0), 1.728_461_361_645_322_8e299),
            ((-7.85, 0.121, 578.0), 3.794_012_921_209_702_5e233),
            ((2.346, 1.481, 483.0), 9.015_999_936_482_423e211),
            ((1.416, 1.915, 139.0), 2.161_014_651_663_332_6e59),
            ((-0.23, 0.47, 709.7), -6.044_819_628_478_500_6e305),
            ((0.113, -2.01, 483.0), -1.708_696_451_446_178_8e216),
            ((-0.23, -0.47, 132.0), 4.669_994_295_892_678e57),
            // where x < 8 (|b - a| + 16) or a > 17
            ((39.8, 39.2, 418.2), 1.833_447_252_080_674_6e182),
            ((21.6, 8.9, 474.4), 3.836_566_833_610_555_4e225),
            ((37.9, 26.2, 605.8), 2.740_288_978_305_329_3e278),
            // where e^x overflows
            ((2.2, 183.8, 969.0), 9.890_199_370_433_562e213),
            ((-0.39, 126.7, 1076.5), -2.658_807_065_474_554e292),
            // rounds to MAX
            ((1.006_380_380_958_234_1, 1.006, 709.78), f64::MAX),
            // Gamma(b) / Gamma(a) is subnormal
            ((7.4e-293, -24.7, 647.0), -1.231_827_673_374_723_4e34),
        ],
    );
    // overflow (Arb: 8.9e334, -1.0e43367)
    assert_eq!(xsf::hyp1f1(-3.5, 1.0, 800.0), f64::INFINITY);
    assert_eq!(xsf::hyp1f1(10.8, -0.054, 99743.0), f64::NEG_INFINITY);
}

#[test]
fn test_hyp1f1_neg_x_cancellation() {
    // Arb at 256 bits.
    xsref::assert_cases(
        hyp1f1,
        1e-15,
        &[
            ((9.2, 1.5, -11.3), -8.666_806_374_880_301e-5),
            // The series error bound lands within 2^-30 of its rescaling threshold.
            ((3.3, 1.5, -650.692_564_955), 1.465_803_332_224_085_5e-10),
        ],
    );
}

#[test]
fn test_hyp1f1_large_neg_x() {
    // Arb; the first six use the asymptotic expansion (DLMF 13.7.2) and were off by 1.5e-12,
    // 2.2e-10, 9.4e-9, NaN, NaN, and 2.9e-9 (`b < 0` with `b - a > 0`).
    xsref::assert_cases(
        hyp1f1,
        1e-15,
        &[
            ((2.0, 0.5, -200_000.0), 1.875_046_876_230_505_5e-11),
            ((5.3, 2.7, -300_000.0), -1.626_960_239_562_368e-29),
            ((3.56, 0.57, -960_000.0), -4.672_030_103_421_194_5e-23),
            ((1.5, 1.0, -100_000.0), -8.920_821_300_999_49e-9),
            ((0.7, 0.2, -500_000.0), -1.327_423_448_749_78e-4),
            ((-0.031_25, -0.015_625, -220_344.75), -1.495_570_968_154_628),
            // Arb at 192 bits. The first correction in DLMF 13.7.2 exceeds 1.
            ((-23.7, 64.9, -795.0), 1.714_841_136_513_239_6e25),
            ((-7.1, 100.0, -750.0), 3_369_178.137_795_031_5),
            ((-5.1, 100.0, -500.0), 8_662.400_726_376_463),
            ((-22.3, 13.0, -500.0), 3.679_177_738_654_851_7e30),
            ((-45.1, 3000.0, -100_000.0), 1.335_970_472_419_741_9e69),
            // Fall back when the asymptotic terms start growing or reach the 64-term limit.
            ((0.5, 1.0, -31.0), 0.102_180_506_523_292_1),
            ((0.5, 100.0, -199.0), 0.577_351_897_250_361_1),
        ],
    );
}

#[test]
fn test_hyp1f1_neg_x_near_pole() {
    // Arb; b - a is within 1e-14 of -31, -14, and -82 (where it rounds to -82), 1e-20 and 6e-17
    // (above) of -1, and -1 - 8.3e-17 (rounding to -1) for the last two, i.e. near a zero of
    // 1/Gamma(b - a), and these were -3.9e-75, -8.0e-118, -1.3e-153, 0, 0, -0.0, and -0.0
    xsref::assert_cases(
        hyp1f1,
        1e-13,
        &[
            ((31.7, 0.699_999_999_999_988_6, -1000.0), 2.580_045_808_721_416_3e-75),
            (
                (48.277_939_327_037_45, 34.277_939_327_037_46, -1_450.237_668_835_392_7),
                5.612_220_190_937_725e-119,
            ),
            (
                (21.553_847_421_355_318, -60.446_152_578_644_686, -646.529_513_537_224),
                5.634_897_230_748_735e-34,
            ),
            ((1.0, -1e-20, -1000.0), -1.002_006_024_120_725_1e-3),
            ((0.3, -0.7, -50_000.0), 9.236_244_627_873_464e-18),
            ((1.1, 0.1, -1e5), 2.505_080_704_702_706_7e-21),
            ((1.1, 0.1, -1e6), 1.989_816_934_354_528_4e-22),
            // b - a rounds to -185
            ((205.3, 20.3, -750.0), -1.448_492_669_192_527_5e-197),
        ],
    );
}

#[test]
fn test_hyp1f1_neg_b() {
    // mpmath; in xsf these are 1.03, -7844.06, -1.5e56, NaN, NaN, and NaN
    xsref::assert_cases(
        hyp1f1,
        1e-12,
        &[
            ((-0.0942, -85.783, 31.993), -830_724_968_298.684),
            ((20.0, -17.75, -36.75), -7_845.064_845_794_902),
            ((536.5, -66.75, -7.75), -1.334_256_059_470_499_8e26),
            ((874.25, -334.75, -138.5), -1.922_004_000_563_705_4e133),
            ((900.0, -830.5, 0.25), 0.762_741_486_096_305),
            ((737.5, -61.75, 518.0), f64::INFINITY),
        ],
    );
    // Arb; the terms up to the pole of b are negligible
    xsref::assert_cases(
        hyp1f1,
        2e-16,
        &[
            ((302.8, -856.6, -0.0141), 1.004_996_714_406_316_8),
            ((4.144, -376.5, 0.1344), 0.998_522_068_372_587),
        ],
    );
    // Arb; the terms after the first negligible one round the Kahan sum down from 1
    assert_eq!(xsf::hyp1f1(3.338_786_541_450_965_6e-16, -500.25, 90.5), 1.0 - f64::EPSILON / 2.0);
}

#[test]
fn test_hyp1f1_positive_linear_kummer_root() {
    for (a, b) in [(0.5, -0.5_f64), (1.0 - f64::EPSILON / 2.0, -f64::EPSILON / 2.0)] {
        let root = -b;
        assert_eq!(xsf::hyp1f1(a, b, root).to_bits(), 0);
        for x in [root.next_down(), root.next_up()] {
            let expected = (b + x) / b * x.exp();
            assert!(expected.is_finite());
            xsref::assert_close(hyp1f1((a, b, x)), expected, 2e-15, (a, b, x));
        }
    }
    // The rounded value of b - a is -1, but its exact value is not.
    let b = -f64::EPSILON / 4.0;
    assert_eq!(xsf::hyp1f1(1.0, b, -b), b);

    let b = -1_125_899_906_842_623.5_f64;
    assert_eq!(xsf::hyp1f1(b + 1.0, b, -b).to_bits(), 0);
}

#[test]
fn test_hyp1f1_positive_linear_kummer_overflow() {
    let b = -1_125_899_906_842_623.5_f64;
    let a = b + 1.0;
    let root = -b;
    let left = root.next_down();
    let right = root.next_up();
    assert_eq!(xsf::hyp1f1(a, b, left), f64::INFINITY);
    assert_eq!(xsf::hyp1f1(a, b, right), f64::NEG_INFINITY);
}

#[test]
fn test_hyp1f1_neg_b_cancellation() {
    // mpmath (Arb for the last four); in xsf these are 4.6e169, -0.0, NaN, and the series errs by
    // 3.8e-14, 1.2e-11, 3.4e-15 and 1.1e-12
    xsref::assert_cases(
        hyp1f1,
        1e-13,
        &[
            ((500.5, -200.25, 5.5), 1.952_103_586_824_771_7e-6),
            ((99.7, -0.3, -800.0), 9.487_619_910_475_397e-140),
            ((340.5, -90.25, 140.5), -6.941_454_309_937_287e307),
            ((-15.32, -6.937, 15.04), -911_218_394.050_303_9),
            ((-47.9, -4.501, 1.166), 123.943_196_991_178_1),
            ((7.1e-161, -5.06e-321, 7.1e-161), 0.003_603_751_052_585_134_7),
            ((1e-160, -1e-320, 1e-160), -1.113_294_125_797_308_6e-5),
        ],
    );
}

#[test]
fn test_hyp1f1_neg_b_rounded_b_minus_a() {
    // Arb; `b - a` rounds to (or near) an integer, which changes the terms of DLMF 13.2.39 a lot
    xsref::assert_cases(
        hyp1f1,
        1e-14,
        &[
            ((0.037, -0.963, -25.2), 3.089_167_835_910_344e-10),
            ((0.037, -1.963, -25.2), 4.123_043_467_765_241e-9),
            ((0.109, -5.891_000_001, -30.0), 1.430_320_106_089_673e-7),
            ((0.759, -0.241_000_000_001, -29.0), 3.044_924_220_068_411_5e-11),
            // (an integer far beyond the terms that are summed)
            ((1e150, -1e-200, -1e-150), 5.767_248_077_568_734e199),
        ],
    );

    // here the series in double-double is only accurate to 1e-11, so it shouldn't precede
    // `hyp1f1_neg_b`
    xsref::assert_cases(
        hyp1f1,
        1e-13,
        &[(
            (44.999_946_731_604_33, -5.326_409_422_435_637_5e-5, -52.614_841_190_696_32),
            -1.332_909_333_817_075_8e-7,
        )],
    );

    // the sum overflows, and is redone with `e^(x - 1400)`, where `x - 1400` rounds
    xsref::assert_cases(hyp1f1, 1e-15, &[((10_000.0, -1e-309, -1e-7), 9.995_000_333_513_848e305)]);

    // and here that redone sum underflows to 0
    xsref::assert_cases(hyp1f1, 1e-14, &[((1200.0, -60.3, -100.0), -6.069_130_008_803_468e50)]);

    // and here it is subnormal, but still accurate
    xsref::assert_cases(
        hyp1f1,
        1e-13,
        &[((200_000.0, -1e-298, -0.001), 1.464_685_090_427_059_9e298)],
    );
}

#[test]
fn test_hyp1f1_rounded_b_minus_a() {
    // Arb; as above, but for `b > 0`
    xsref::assert_cases(
        hyp1f1,
        1e-14,
        &[
            ((1.037, 0.037, -25.2), -7.732_852_991_965_603e-9),
            ((2.3, 0.3, -30.0), 1.973_234_762_445_072_6e-10),
            ((1.963, 0.963, -25.2), -2.861_749_604_034_37e-10),
            ((1.547_000_001, 0.547, -29.0), -3.253_371_482_745_043_5e-12),
        ],
    );
}

#[test]
fn test_hyp1f1_neg_b_large_a() {
    // Arb; DLMF 13.3.1 (forward in a) is unstable here, and these were 6.4e25, 0.99975004419684,
    // NaN, and NaN
    xsref::assert_cases(
        hyp1f1,
        1e-13,
        &[
            ((10.3, -2e5 - 0.3, 1.0), 0.999_948_501_532_098),
            ((2.5, -1e7 - 0.5, 1000.0), 0.999_750_043_755_938_4),
            ((1e6 + 0.5, -1e7 - 0.3, 30.0), 0.049_787_244_613_952_18),
            ((-3e5 - 0.5, -2e5 - 0.3, -1.0), 0.223_130_522_734_272_4),
        ],
    );
    // this was -1.4e41
    assert_eq!(xsf::hyp1f1(10.3, -1e7 - 0.5, 0.0), 1.0);
    // Arb: -5.4e5011; the terms shrink, but grow again near -b, and this was 0.59
    assert_eq!(xsf::hyp1f1(2.0, -1.2e5 - 0.3, 3.6e4), f64::NEG_INFINITY);
    // as before (here DLMF 13.3.1 is still used)
    assert_eq!(xsf::hyp1f1(2.0, -31.4, 1e5), f64::INFINITY);
}

#[test]
fn test_hyp1f1_neg_b_lossy() {
    // Arb; the series cancels, and these were NaN, as DLMF 13.3.2 (backward in b) was only used
    // for |a| <= 1e5 (the last one is 1.02e266 in xsf, with 500 terms; condition numbers up to 5e3)
    xsref::assert_cases(
        hyp1f1,
        1e-12,
        &[
            ((1e5 + 0.3, -0.5, -0.1), -165.627_578_149_163_56),
            ((-1e5 - 0.3, -0.5, 0.1), -183.098_026_013_636_44),
            ((1e6 + 0.3, -0.5, -0.1), -505.313_564_481_349_9),
            ((2e5 + 0.3, -11.5, -0.8), -7.913_097_698_854_361e22),
            ((-5e5 - 0.3, -4.5, 0.7), 3.184_596_604_282_593_5e12),
            ((-999_999.5, -0.5, 1.0), 3_067.154_973_893_279),
            ((-1e9, -0.5, 0.001), 1_860.641_821_443_564),
            ((1e9, -3.5, -0.001), -56_673_709_553.866_39),
            ((-2e6 - 0.3, -600.5, 0.1), -1.636_045_890_210_927_6e183),
        ],
    );
    // Arb: -2.1e715; the series overflows while its terms still change sign, and this was NaN
    assert_eq!(xsf::hyp1f1(-1e5 - 0.3, -600.5, 100.0), f64::NEG_INFINITY);
    // Arb: -7.8e1116 and -6.4e1081; the terms keep their sign after the overflow
    assert_eq!(xsf::hyp1f1(-0.3, -165.5, 2000.0), f64::NEG_INFINITY);
    assert_eq!(xsf::hyp1f1(-1.7, -0.5, 2500.0), f64::NEG_INFINITY);
    // Arb: 2.6e4157; a polynomial with positive terms
    assert_eq!(xsf::hyp1f1(-1e5, -1e6 - 0.5, 1e5), f64::INFINITY);
}

#[test]
fn test_hyp1f1_neg_b_huge_a_sum() {
    // Arb; the series can't end within 100000 terms, but the sum of `chgm` is accurate, unlike
    // DLMF 13.3.2 (backward in b; errors up to 6e-13)
    xsref::assert_cases(
        hyp1f1,
        1e-15,
        &[
            ((-294_222.0, -99_996.25, 4.1), 173_517.686_753_373_8),
            ((354_223.0, -99_993.75, -8.0), 2_041_616_625_311.223_3),
            ((-324_422.5, -99_976.25, 68.5), 4.077_252_565_946_860_4e96),
        ],
    );
}

#[test]
fn test_hyp1f1_neg_b_unstable() {
    // Arb; DLMF 13.3.2 (backward in b from b + n > 0) is unstable here
    xsref::assert_cases(
        hyp1f1,
        1e-14,
        &[
            ((10.3, -99_999.5, 30.0), 0.996_915_215_768_620_1),
            ((100.5, -1000.3, 100.0), 7.233_114_758_583_054e-5),
            ((1.7, -99_999.5, 10.0), 0.999_830_022_097_624_5),
            ((31.7, -99_999.5, 300.0), 0.909_411_072_212_928),
        ],
    );
}

#[test]
fn test_hyp1f1_neg_b_minimal() {
    // Arb; the series cancels (its terms reach 3e13 for the first one), DLMF 13.3.2 is unstable in
    // both directions, and these were NaN
    xsref::assert_cases(
        hyp1f1,
        1e-14,
        &[
            ((316.3, -1000.3, 100.0), 1.216_742_332_127_376e-13),
            ((1188.75, -2499.125, 54.75), 7.373_079_150_971_805e-12),
            ((24_929.625, -2777.75, 32.625), 9.679_705_093_095_042e-104),
            ((-21_502.4, -604.6, -1.25), 2.113_210_012_489_118_2e-19),
        ],
    );

    // Arb; the continued fraction takes 30573 steps here, and K + I amplifies its rounding by 5e6
    let y = xsf::hyp1f1(1e6, -1000.3, 0.110_081_953_697_908_98);
    xsref::assert_close(y, 6.773_662_582_844_622e-53, 1e-14, ());
}

#[test]
fn test_hyp1f1_neg_b_underflow() {
    // Arb; the terms of the series underflow before they grow again near n = -b
    xsref::assert_cases(
        hyp1f1,
        2e-13,
        &[
            ((-0.6875, -2491.75, 832.5), -1.732_239_273_271_290_8e252),
            ((62.75, -3297.25, 960.75), 1.526_278_903_660_539_6e224),
            ((24.9375, -2301.25, 696.5), 2.788_870_728_214_917e168),
        ],
    );
}

#[test]
fn test_hyp1f1_neg_b_underflow_recovered() {
    // Arb; the series cancels, and the terms of the sum that is tried last underflow before they
    // grow again near n = -b too
    xsref::assert_cases(
        hyp1f1,
        1e-14,
        &[
            ((16_989.625, -4777.625, 152.75), 2.438_679_688_403_589e192),
            ((-6787.4, -3640.6, -331.375), -1.353_909_816_060_362_7e-59),
        ],
    );

    // Arb: -1.4e1096; the terms are negligible after 500 terms, long before they grow again near
    // n = -b
    let (a, b, x) = (0.015_625, -1710.125, 1295.75);
    assert_eq!(xsf::hyp1f1(a, b, x), f64::NEG_INFINITY);
    // Arb: -6.1e2002; the terms underflow to 0 from n = 476 on, long before n = -b
    let (a, b, x) = (-300.375, -12_891.875, 5129.625);
    assert_eq!(xsf::hyp1f1(a, b, x), f64::NEG_INFINITY);
    // Arb: 1.4e3136; the alternating terms before n = -b overflow, even times e^-1400, and this
    // was NaN
    let (a, b, x) = (-2147.625, -5933.125, 6410.875);
    assert_eq!(xsf::hyp1f1(a, b, x), f64::INFINITY);
}

#[test]
fn test_hyp1f1_neg_b_overflow() {
    // Arb: -8.8e4542, -6.2e1144, -5.3e2627, -9.6e5488, -2.5e2596, -6.7e3338, -2.1e969, 2.5e980,
    // 4.0e915, and 5.8e968; the series overflows even times e^-1400, and these were NaN
    let abx = [
        (3e5, -2.3, 90.0),
        (6e5, -150.5, 2.0),
        (-5e5, -90.5, -16.0),
        (5e4, -0.5, 750.0),
        (-9000.5, -70.6, -1050.0),
        (17_000.5, -7500.3, 760.0),
        (727.0, -54.5, 808.5),
        (-1767.5, -1.9, -1022.0),
        (-21_445.5, -1.2, -52.5),
        (18_981.5, -3.2, 62.3),
    ];
    let actual = abx.map(|(a, b, x)| xsf::hyp1f1(a, b, x));
    assert_eq!(actual[..7], [f64::NEG_INFINITY; 7]);
    assert_eq!(actual[7..], [f64::INFINITY; 3]);

    // Arb: 2.8e513; `b - a` rounds to the integer -2000, but the exact one has no zero factor
    let (a, b, x) = (-1_000.000_000_000_000_3, -3_000.000_000_000_000_5, -10_000.0);
    assert_eq!(xsf::hyp1f1(a, b, x), f64::INFINITY);
}

#[test]
fn test_hyp1f1_neg_b_poly_beyond_500_terms() {
    // Arb; the polynomials end after 500 terms, long before n = -b
    xsref::assert_cases(
        hyp1f1,
        1e-14,
        &[
            ((-500.0, -200_000.5, 100_000.0), 1.190_070_170_014_810_2e88),
            ((-600.0, -100_000.5, 200_001.0), 4.173_835_946_190_143_6e286),
        ],
    );
}

#[test]
fn test_hyp1f1_large_b_or_neg_x() {
    // mpmath; in xsf these are 0, 0, 14.511, and -1.3e197
    xsref::assert_cases(
        hyp1f1,
        1e-12,
        &[
            ((1.0, 1000.0, -800.0), 0.555_445_795_880_786),
            ((2.0, 3000.0, -3000.0), 0.249_937_491_318_142_4),
            ((0.5, 20_000.0, 20_000.0), 14.512_932_899_154_44),
            ((874.25, 0.25, -138.5), 6.546_132_637_255_607e-30),
        ],
    );
}

#[test]
fn test_hyp1f1_near_poly() {
    const EPS: f64 = f64::EPSILON;
    // Arb, with b - a (or a for x > 0) next to a negative integer
    xsref::assert_cases(
        hyp1f1,
        1e-13,
        &[
            ((140.0, 13_f64.next_down(), -679.3), 1.106_110_230_101_212_4e-174),
            ((111.5, 26.5_f64.next_up(), -504.0), -2.847_067_234_914_047_2e-151),
            ((201.0, 94_f64.next_up(), -746.2), -6.832_712_804_345_151e-259),
            (((-139_f64).next_up(), 3.28, 691.9), -1.046_826_595_567_419_4e139),
            (((-1_f64).next_down(), 1022.0, 1355.0), 5.700_370_763_916_38),
            // where these also amplify the roundoff of double-double
            ((100.0, 1e-90, -680.0), 2.441_350_583_114_135_2e-86),
            // from initial values at b + n > 0, where their errors are hard to estimate
            ((-129.0 + 256.0 * EPS, -22.0 - 32.0 * EPS, 589.5), 5.819_363_835_365_352e170),
            ((150.5, -3.5 + 6.0 * EPS, -767.0), 2.455_096_082_239_867_6e-161),
            // where the double-double recurrences would need too many steps
            (((-44_f64).next_up(), 18.5, 735_920.0), f64::INFINITY),
        ],
    );
}

#[test]
fn test_hyp1f1_near_most_negative_x() {
    // Arb
    xsref::assert_cases(
        hyp1f1,
        1e-14,
        &[
            ((0.25, 2.5, -1e308), 1.173_289_280_936_308_6e-77),
            ((-0.25, 1.5, -f64::MAX), 1.116_551_532_009_215_4e77),
            ((0.25, -0.5, -f64::MAX), 6.332_952_496_282_2e-78),
        ],
    );
}

#[test]
fn test_hyp1f1_tiny_a_or_b() {
    // Arb (scipy/xsf#454)
    xsref::assert_cases(
        hyp1f1,
        1e-15,
        &[
            ((1.0, 1e-17, 1.0), 2.718_281_828_459_045e17),
            ((0.5, 1e-10, 1.0), 10_892_917_406.618_07),
            ((1e-10, 0.5, 10.0), 1.000_001_309_153_013),
            ((0.5, 1e-10, -10.0), -978_427_283.172_141_4),
        ],
    );

    // Arb (scipy/xsf#454)
    xsref::assert_cases(
        hyp1f1_complex,
        1e-15,
        &[
            ((0.5, 1e-17, c64(1.0, 1.0)), c64(-3_278_454_977_900_773.0, 1.504_208_434_788_265e17)),
            ((-2.0, 1e-17, c64(1.0, 1.0)), c64(-2e17, -2.0)),
            ((0.5, 1e-10, c64(2.0, 1.0)), c64(14_042_459_676.442_57, 52_867_238_789.940_98)),
            (
                (1e-10, 0.5, c64(10.0, 1.0)),
                c64(1.000_000_766_147_509_9, 1.056_275_226_895_348_6e-6),
            ),
        ],
    );
}

#[test]
fn test_hyp1f1_tiny_b_overflow() {
    // Arb; in xsf these are inf, inf, NaN, and NaN, since the terms (~ 1/b) or ln Gamma(b) overflow
    xsref::assert_cases(
        hyp1f1,
        2e-15,
        &[
            ((-1.0, 1e-300, -20.0), 1.999_999_999_999_999_9e301),
            ((-1.5, 1e-300, -20.0), 1.046_860_343_479_010_6e302),
            ((20.0, 1e-300, -30.0), -7.920_209_383_780_516e293),
            ((-50.0, 1e-300, 30.0), 7.714_620_828_937_928e306),
        ],
    );

    // Arb at the binary64 inputs. In xsf these are NaN, inf - inf i, NaN and NaN.
    xsref::assert_cases(
        hyp1f1_complex,
        5e-15,
        &[
            (
                (1e-300, -1e-300, c64(20.0, 1.0)),
                c64(-262_135_871.806_876_27, -408_252_434.775_991_8),
            ),
            (
                (-10.5, 1e-300, c64(-5.0, 1.0)),
                c64(7.907_968_079_087_868e304, -1.454_232_915_254_029_6e305),
            ),
            (
                (0.5, 1e-300, c64(-50.0, 1.0)),
                c64(-4.051_003_078_579_772e298, -4.180_074_037_583_19e296),
            ),
            (
                (2.5, 1e-307, c64(-36.0, 2.5)),
                c64(-1.738_536_295_411_503_4e303, -3.426_486_715_973_96e302),
            ),
        ],
    );

    // Arb: 3.6808580837139879e-19; the series with the exact `b - a`, not rounded to -8
    xsref::assert_cases(hyp1f1, 1e-15, &[((8.0, 1e-300, -780.0), 3.680_858_083_713_988e-19)]);
    // Arb: 6.3171821753579785e-49 and 6.3171821753579785e-49 + 5.9841146489999508e-58i
    xsref::assert_cases(
        hyp1f1_complex,
        1e-15,
        &[
            ((50.0, 1e-300, c64(-1000.0, 0.0)), c64(6.317_182_175_357_978_5e-49, 0.0)),
            (
                (50.0, 1e-300, c64(-1000.0, 1e-9)),
                c64(6.317_182_175_357_978_5e-49, 5.984_114_648_999_951e-58),
            ),
        ],
    );
}

#[test]
fn test_hyp1f1_tiny_a_early_stop() {
    // Arb; in xsf the relative errors are 2.0e-9 and 2.3e-6
    xsref::assert_cases(
        hyp1f1,
        1e-15,
        &[
            ((1e-17, 0.5, 20.0), 1.000_000_001_975_100_3),
            ((-1e-17, 1.0, 29.5), 0.999_997_722_693_935_5),
        ],
    );

    // Arb; in xsf the relative errors are 3.6e-11, 8.9e-9, and 2.2e-2; the last doesn't reach the
    // stopping criterion within 500 terms
    xsref::assert_cases(
        hyp1f1_complex,
        1e-15,
        &[
            ((1e-17, 1.0, c64(18.0, 7.0)), c64(1.000_000_000_033_934, 1.138_606_472_512_429_6e-11)),
            (
                (-1e-17, -2.5, c64(14.0, 6.0)),
                c64(1.000_000_006_236_292, 6.308_164_997_372_973_4e-9),
            ),
            ((1e-16, -7.5, c64(19.5, 0.0)), c64(1.022_280_862_276_224_3, 0.0)),
            ((1e-17, -300.25, c64(0.0, 110.0)), c64(1.0, -3.409_453_691_196_780_6e-18)),
        ],
    );

    // Arb; here the later terms (up to 1e9) cancel, and are below their rounding error
    xsref::assert_cases(
        hyp1f1_complex,
        1e-12,
        &[(
            (1e-17, -171.5, c64(12.0, 63.0)),
            c64(1.000_000_000_000_773_4, -3.516_259_387_310_227e-13),
        )],
    );
}

#[test]
fn test_bernoulli_small() {
    // B_4, B_6, B_8 = -1/30, 1/42, -1/30
    let b = xsf::bernoulli::<9>();
    xsref::assert_cases(
        |n: usize| b[n],
        1e-15,
        &[(4, -1.0 / 30.0), (6, 1.0 / 42.0), (8, -1.0 / 30.0)],
    );
}

#[test]
fn test_bernoulli_table_and_overflow() {
    let b = xsf::bernoulli::<263>();
    assert_eq!(b[258], 1.335_278_418_735_463_4e306);
    assert_eq!(b[256], -7.950_212_504_588_525e302);
    assert_eq!(b[259], 0.0);
    assert_eq!(b[260], f64::NEG_INFINITY);
    assert_eq!(b[261], 0.0);
    assert_eq!(b[262], f64::INFINITY);
}

#[test]
fn test_euler() {
    assert_eq!(xsf::euler::<0>(), []);
    assert_eq!(xsf::euler::<1>(), [1.0]);
    assert_eq!(xsf::euler::<2>(), [1.0, 0.0]);
    // E_4, E_10, E_19, E_20 (mpmath `eulernum`)
    let e = xsf::euler::<191>();
    xsref::assert_cases(
        |n: usize| e[n],
        0.0,
        &[
            (4, 5.0),
            (10, -50_521.0),
            (19, 0.0),
            (20, 370_371_188_237_525.0),
            // Arb at the finite limit and beyond.
            (186, -3.245_547_458_389_247e306),
            (188, f64::INFINITY),
            (189, 0.0),
            (190, f64::NEG_INFINITY),
        ],
    );
}

#[test]
fn test_hypu_tiny_a_integer_b() {
    xsref::assert_cases(
        hypu,
        1e-13,
        &[
            ((1e-315, 100.0, 0.01), 9.522_603_953_825_106e36),
            ((5e-324, 100.0, 0.01), 4.704_791_479_680_37e28),
            ((0.75 * f64::MIN_POSITIVE, 10_000.0, 6_666.666_666_666_667), 15_390.988_734_525_35),
            ((-1e-315, 100.0, 0.01), -9.522_603_953_825_106e36),
            ((-5e-324, 100.0, 0.01), -4.704_791_479_680_37e28),
            ((-0.75 * f64::MIN_POSITIVE, 10_000.0, 6_666.666_666_666_667), -15_388.988_734_525_35),
        ],
    );
    assert_eq!(
        xsf::hypu(0.75 * f64::MIN_POSITIVE, 20_000.0, 13_333.333_333_333_334),
        f64::INFINITY
    );
    assert_eq!(xsf::hypu(f64::MIN_POSITIVE, 70_000.0, 56_000.0), f64::INFINITY);
    assert_eq!(xsf::hypu(-f64::MIN_POSITIVE, 70_000.0, 56_000.0), f64::NEG_INFINITY);
}
