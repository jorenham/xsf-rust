// based on scipy.special.tests.test_basic.TestBetaInc

fn betainc((a, b, x): (f64, f64, f64)) -> f64 {
    xsf::betainc(a, b, x)
}

fn betaincc((a, b, x): (f64, f64, f64)) -> f64 {
    xsf::betaincc(a, b, x)
}

fn fdtrc((a, b, x): (f64, f64, f64)) -> f64 {
    xsf::fdtrc(a, b, x)
}

#[test]
fn test_betainc_a1_b1() {
    // betainc(1, 1, x) is x.
    let x = [0.0, 0.25, 1.0];
    assert_eq!(x.map(|xv| xsf::betainc(1.0, 1.0, xv)), x);
}

#[test]
fn test_betainc_nontrivial() {
    xsref::assert_cases(
        betainc,
        1e-15,
        &[
            ((2.0, 4.0, 0.313_810_170_455_697_4), 0.5),
            ((0.0342, 171.0, 1e-10), 0.552_699_169_018_070_9),
            // scipy/scipy#3761:
            ((0.0342, 171.0, 8.423_131_693_547_97e-21), 0.25),
            // scipy/scipy#4244:
            (
                (0.000_274_279_474_979_266_5, 289_206.031_25, 1.639_984_034_231_756e-56),
                0.968_870_878_219_604_5,
            ),
            // scipy/scipy#12796:
            ((4.0, 99997.0, 0.000_194_784_157_889_212_1), 0.999_995),
        ],
    );
}

#[test]
fn test_betainc_gamma_overflow_threshold() {
    // Arb at the exact binary64 shapes. Their sum is the Gamma overflow threshold.
    let (a, b, x) = (170.374_376_956_302_7, 1.25, 0.994_519_889_789_174_7);
    let actual = [
        xsf::beta(a, b),
        xsf::betaln(a, b),
        xsf::betainc(a, b, x),
        xsf::betaincc(a, b, x),
        xsf::betaincinv(a, b, 0.5),
        xsf::betainccinv(a, b, 0.5),
    ];
    let expected = [
        0.001_471_187_499_158_436_8,
        -6.521_685_381_747_758,
        0.499_999_999_999_998_3,
        0.500_000_000_000_001_7,
        x,
        x,
    ];
    xsref::assert_close(actual, expected, 2e-15, (a, b, x));

    // Gamma overflows both when a + b equals MAXGAM and when a itself equals MAXGAM.
    let (a, b) = (171.624_376_956_302_7, -0.5);
    xsref::assert_close(xsf::beta(a, b), -46.338_677_662_334_405, 5e-13, (a, b));
    xsref::assert_close(xsf::betaln(a, b), 3.835_976_983_041_071_3, 2e-13, (a, b));
}

#[test]
fn test_betainc_moderate_shapes_near_mean() {
    // Arb on the exact binary64 arguments.
    let (a, b, x) = (50.887_606_853_228_68, 1.998_018_595_463_802_8, 0.918_299_500_503_928_5);
    let actual = [xsf::betainc(a, b, x), xsf::betaincc(b, a, 1.0 - x)];
    xsref::assert_close(actual, [0.067_256_806_786_383_95; 2], 1e-15, (a, b, x));
}

#[test]
fn test_betainc_concentrated_posterior() {
    // Arb at the exact binary64 arguments.
    xsref::assert_cases(betainc, 1e-15, &[((1350.0, 127.0, 0.9071), 0.170_722_998_063_824_4)]);
}

#[test]
fn test_betainc_slow_continued_fraction() {
    // reference values from mpmath

    // large a + b near the mean (Arb)
    xsref::assert_cases(
        betainc,
        5e-12,
        &[((1e8, 1e8, 0.499_996_464_466_102_9), 0.460_172_162_871_351_6)],
    );

    // x near 1 with small b
    xsref::assert_cases(
        betainc,
        1e-10,
        &[
            ((1e4, 0.002, 0.999_999_6), 0.009_851_010_029_838_827),
            ((116.3, 0.0008, 0.999_98), 0.004_385_278_106_520_217),
            ((1000.0, 1e-6, 0.999_999), 6.332_019_221_868_309e-6),
        ],
    );
}

#[test]
fn test_betainc_large_ab() {
    // reference values from Arb (python-flint)
    xsref::assert_cases(
        betainc,
        1e-14,
        &[
            ((1e8, 2e8, 0.3333), 0.110_334_398_548_114_66),
            ((5e7, 8e7, 0.3846), 0.359_220_529_919_147_1),
            ((3e8, 1e9, 0.2307), 1.562_168_507_010_937_3e-9),
            // tiny x with huge b, where 1 - x is rounded
            ((13.0, 1e15, 1e-14), 0.208_443_523_605_136_1),
        ],
    );
}

#[test]
fn test_betainc_asymptotic_near_mean() {
    // reference values from Arb (python-flint), where `1 - x` is rounded
    xsref::assert_cases(
        betainc,
        1e-15,
        &[
            ((10400.0, 62700.0, 0.1388), 0.003_442_840_703_653_337),
            ((79700.0, 96100.0, 0.4507), 0.012_620_958_518_076_243),
        ],
    );
}

#[test]
fn test_betainc_deep_tails() {
    // Arb at the exact binary64 arguments.
    xsref::assert_cases(
        betainc,
        2e-15,
        &[
            ((344.0, 13.0, 0.12), 2.690_736_515_000_094e-296),
            ((344.0, 31.0, 0.1048), 6.454_373_525_924_508e-295),
            ((365.0, 30.0, 0.125), 3.626_281_949_877_933_6e-288),
            ((365.5, 30.5, 0.125), 4.542_062_734_340_755_4e-288),
            ((75_630.0, 84_230.0, 0.452), 1.318_888_788_374_579_6e-64),
        ],
    );
    xsref::assert_cases(
        betaincc,
        2e-15,
        &[
            ((25.0, 332.0, 0.8955), 1.984_175_621_133_265_8e-290),
            ((47_970.0, 60_000.0, 0.4893), 3.505_263_019_962_934_5e-193),
        ],
    );
}

#[test]
fn test_betainc_deep_tail_dd_log() {
    // Arb at the exact binary64 arguments.
    xsref::assert_cases(
        betainc,
        2e-15,
        &[((2500.0, 120_000.0, 0.011), 2.194_501_718_959_969e-175)],
    );
}

#[test]
fn test_betainc_large_ab_near_mean() {
    // reference values from Arb (python-flint)
    xsref::assert_cases(
        betainc,
        5e-15,
        &[
            ((200.0, 2000.0, 0.091), 0.513_981_623_504_570_9),
            ((730.0, 9560.0, 0.0714), 0.575_863_132_192_416_2),
            ((2000.0, 30000.0, 0.0626), 0.532_119_378_151_077_6),
            ((2600.0, 32000.0, 0.076), 0.728_174_963_532_355_2),
            ((6000.0, 85000.0, 0.066), 0.533_466_639_319_583_9),
        ],
    );
}

#[test]
fn test_betainc_huge_ab_near_mean() {
    // 1/2 by symmetry
    xsref::assert_cases(
        betainc,
        1e-15,
        &[((1e15, 1e15, 0.5), 0.5), ((1e20, 1e20, 0.5), 0.5), ((1e200, 1e200, 0.5), 0.5)],
    );
    let actual = [xsf::fdtr(2e15, 2e15, 1.0), xsf::fdtrc(2e15, 2e15, 1.0)];
    xsref::assert_close(actual, [0.5; 2], 1e-15, (2e15, 2e15, 1.0));

    // reference values from Arb (python-flint), and mpmath quadrature for the last one
    xsref::assert_cases(
        betainc,
        1e-8,
        &[
            ((1e12, 3e12, 0.250_000_1), 0.677_916_442_949_691_3),
            ((4e15, 1e12, 0.999_750_062_48), 0.493_009_849_083_284_6),
            ((1e18, 1e15, 0.999_000_999), 0.487_379_439_441_624_5),
        ],
    );

    // reference value from mpmath, using I_x(a, b) ~ P(a, -(b + (a - 1)/2) ln(1 - x)) for b >> a
    xsref::assert_cases(betainc, 1e-15, &[((101.0, 1e20, 1.01e-18), 0.513_232_791_918_545_2)]);
}

#[test]
fn test_betainc_huge_b() {
    // reference values from mpmath
    xsref::assert_cases(
        betainc,
        1e-13,
        &[
            ((2.0, 1e17, 2e-17), 0.593_994_150_290_162),
            ((5.0, 5e19, 5e-20), 0.108_821_981_085_848_76),
            ((15.0, 5e19, 6e-19), 0.999_079_317_603_851_4),
            ((20.0, 1e12, 3e-11), 0.978_126_531_565_180_6),
        ],
    );
}

#[test]
fn test_betainc_huge_b_far_tail() {
    // where avoiding the cancellation of `lbeta(a, b)` gains little or `b x` is subnormal; from Arb
    xsref::assert_cases(
        betainc,
        5e-14,
        &[
            ((0.5, 1_000_000.5, 5e-324), 2.508_114_979_912_588e-159),
            (
                (2.349_899_924_677_931_3, 6.456_904_856_945_78e123, 8.798_881_745_818_847e-248),
                8.589_904_179_320_48e-291,
            ),
        ],
    );
    xsref::assert_cases(
        |(k, n, p)| xsf::nbdtr(k, n, p),
        5e-14,
        &[((4_999_999, 3, 1e-101), 2.083_334_583_333_500_3e-284)],
    );
    xsref::assert_cases(
        |(df, t)| xsf::stdtr(df, t),
        5e-14,
        &[((1e7, -33.0), 4.183_613_098_402_409e-239)],
    );
    xsref::assert_cases(
        betainc,
        1e-13,
        &[(
            (26.728_246_467_681_846, 69_889_658_245.139_68, 2.215_778_044_098_163_3e-21),
            1.405_590_341_196_625e-290,
        )],
    );
}

#[test]
fn test_betainc_a_or_b_above_1e154() {
    assert_eq!(xsf::betainc(2.1e164, 4.6e5, 0.5), 0.0);
    xsref::assert_cases(betainc, 1e-15, &[((381.0, 9.9e154, 0.5), 1.0)]);
    assert_eq!(xsf::betainc(1e200, 1e100, 1e-99), 0.0);
    // `lbeta(a, b)` is `inf - inf` here
    assert_eq!(xsf::betainc(1e306, 1e306, 1e-307), 0.0);
    xsref::assert_cases(fdtrc, 0.0, &[((1e306, 1e306, 1e-307), 1.0)]);
    // reference values from mpmath, using fdtr(a, inf, x) = P(a/2, a x/2)
    xsref::assert_cases(
        |(a, b, x)| xsf::fdtr(a, b, x),
        1e-14,
        &[((3.0, 1e200, 2.0), 0.888_389_774_905_287_4), ((0.5, 1e300, 10.0), 0.990_786_251_520_46)],
    );
    xsref::assert_cases(
        fdtrc,
        1e-13,
        &[
            ((3.0, 1e200, 2.0), 0.111_610_225_094_712_56),
            ((0.5, 1e300, 10.0), 0.009_213_748_479_540_033),
        ],
    );
}

#[test]
fn test_betainc_rounded_complement() {
    // unlike in xsf, the rounding error of `1 - x` (or of `x` for `betaincc`) is not amplified
    // `b` (or `a`) times by its power (Arb)
    xsref::assert_cases(
        betainc,
        1e-15,
        &[
            ((6.38, 137.3, 0.044), 0.539_843_994_381_909),
            ((9.2, 160.1, 0.05), 0.438_914_464_393_196_15),
        ],
    );
    xsref::assert_cases(
        betaincc,
        2e-15,
        &[
            ((0.2, 148.0, 0.0055), 0.070_177_266_364_094_78),
            ((1.2, 130.5, 0.3), 1.389_422_145_821_411_2e-20),
            ((0.5, 120.25, 0.1), 4.940_166_731_765_825e-7),
        ],
    );
    // `1 - x` is exact here, so `ln(x)` is not replaced by `ln_1p(x - 1)`, whose different rounding
    // the logarithm branch amplifies `a` times
    xsref::assert_cases(
        betainc,
        1e-15,
        &[(
            (1_353.021_564_937_913_4, 1.619_018_962_340_093, 0.591_241_638_948_332_1),
            8.693_700_523_568e-308,
        )],
    );
}

#[test]
fn test_betainc_powers_above_maxgam() {
    // unlike in xsf, `x^a (1 - x)^b / B(a, b)` also for `a + b >= MAXGAM`, without the rounding
    // error of its log, which exp amplifies (Arb)
    xsref::assert_cases(
        betainc,
        1e-15,
        &[
            ((27.75, 347.5, 0.002_175), 4.376_939_103_523_928e-33),
            ((8.375, 166.0, 0.016_375), 0.005_248_296_203_700_165),
        ],
    );
    xsref::assert_cases(
        betaincc,
        1e-15,
        &[
            ((21.5, 384.0, 0.835), 1.235_818_663_325_846_7e-268),
            ((0.017, 578.0, 0.616), 2.947_526_556_664_428e-245),
            ((0.5, 1000.0, 0.1), 9.816_333_152_380_631e-48),
        ],
    );
}

#[test]
fn test_betaincc_powers_huge_b() {
    // `(1 - x)^b` of the rounded `1 - x` underflows, unlike that of the exact one, whose rounding
    // error of `~|b ln(1 - x)| eps` remains (Arb)
    xsref::assert_cases(
        betaincc,
        1e-13,
        &[
            ((1.0, 1e19, 6e-17), 2.650_396_553_004_231e-261),
            ((1.0, 6.7e18, 6e-17), 2.591_900_198_174_34e-175),
        ],
    );
}

#[test]
fn test_betainc_edge_cases() {
    xsref::assert_cases(
        betainc,
        0.0,
        &[
            ((0.0, 0.0, 0.0), f64::NAN),
            ((0.0, 0.0, 0.5), f64::NAN),
            ((0.0, 0.0, 1.0), f64::NAN),
            ((f64::INFINITY, f64::INFINITY, 0.0), f64::NAN),
            ((f64::INFINITY, f64::INFINITY, 0.5), f64::NAN),
            ((f64::INFINITY, f64::INFINITY, 1.0), f64::NAN),
            ((0.0, 1.0, 0.0), 0.0),
            ((0.0, 1.0, 0.5), 1.0),
            ((0.0, 1.0, 1.0), 1.0),
            ((1.0, 0.0, 0.0), 0.0),
            ((1.0, 0.0, 0.5), 0.0),
            ((1.0, 0.0, 1.0), 1.0),
            ((0.0, f64::INFINITY, 0.0), 0.0),
            ((0.0, f64::INFINITY, 0.5), 1.0),
            ((0.0, f64::INFINITY, 1.0), 1.0),
            ((f64::INFINITY, 0.0, 0.0), 0.0),
            ((f64::INFINITY, 0.0, 0.5), 0.0),
            ((f64::INFINITY, 0.0, 1.0), 1.0),
            ((1.0, f64::INFINITY, 0.0), 0.0),
            ((1.0, f64::INFINITY, 0.5), 1.0),
            ((1.0, f64::INFINITY, 1.0), 1.0),
            ((f64::INFINITY, 1.0, 0.0), 0.0),
            ((f64::INFINITY, 1.0, 0.5), 0.0),
            ((f64::INFINITY, 1.0, 1.0), 1.0),
        ],
    );
}

#[test]
fn test_betainc_gh22682() {
    // scipy/scipy#22682: betainc returned incorrect results for tiny
    // single precision inputs. test that this is resolved
    xsref::assert_cases(
        betainc,
        1e-15,
        &[
            ((1e-20, 1e-21, 0.5), 0.090_909_090_909_090_9),
            ((1e-15, 1e-16, 0.5), 0.090_909_090_909_090_91),
        ],
    );
}

#[test]
fn test_betainc_tiny_a() {
    // reference values from mpmath; I_x(a, b) = 1 - O(a)
    xsref::assert_cases(
        betainc,
        1e-15,
        &[
            ((5.5e-15, 25.0, 0.015), 0.999_999_999_999_995_9),
            ((1e-13, 100.0, 1e-4), 0.999_999_999_999_595_8),
            ((1e-13, 170.0, 1e-20), 0.999_999_999_995_965_8),
            ((1.25e-8, 397.0, 0.0025), 0.999_999_997_222_912_8),
            ((5.2e-10, 244.0, 2.5e-4), 0.999_999_998_813_589),
            ((2e-6, 3.0, 1e-3), 0.999_989_180_546_480_7),
        ],
    );
    xsref::assert_cases(betainc, 0.0, &[((3e-308, 0.5, 0.3), 1.0)]);
}

#[test]
fn test_betainc_tiny_b_x_near_1() {
    // reference values from Arb; I_x(a, b) = O(b)
    xsref::assert_cases(
        betainc,
        1e-14,
        &[
            ((7.0625, 4.6e-16, 0.999_999_999_999_93), 1.280_177_414_830_059_2e-14),
            ((2.0, 1e-12, 0.999_999_999_999_9), 2.893_329_531_165_079_5e-11),
            ((0.5, 1e-20, 0.999_999_999_999), 2.901_733_759_901_274_8e-19),
            // b |ln(1 - x)| ~ 3e-9, where `1 - I_(1-x)(b, a)` cancels (Arb, mpmath and Wolfram)
            ((240.5, 1.1e-10, 0.999_999_999_999_989), 2.869_220_790_765_373e-9),
            // the continued fractions are cut off (Arb, mpmath and Wolfram)
            ((434.5, 8e-11, 0.999_999_999_999), 1.678_462_624_045_662_1e-9),
            // slowly converging continued fractions (Arb, mpmath and Wolfram)
            ((69.75, 8.1e-11, 0.999_999_999_966), 1.562_466_699_912_095e-9),
            // b is not tiny, but `1 - I_(1-x)(b, a)` still cancels (mpmath and Wolfram)
            ((3.0, 1e-4, 0.999_999_999_068_677_4), 0.001_927_587_603_671_827_7),
        ],
    );
}

#[test]
fn test_betainc_subnormal_ab() {
    // B(a, b) overflows; I_x(1, b) = 1 - (1 - x)^b, i.e. -b ln(1 - x) for tiny b
    xsref::assert_cases(betainc, 0.0, &[((1e-310, 1.0, 0.5), 1.0)]);
    xsref::assert_cases(betainc, 1e-13, &[((1.0, 1e-310, 0.99), 4.605_170_185_988_06e-310)]);
    // b / (a + b) is subnormal; I_x(2, b) = -b (ln(1 - x) + x) for tiny b and x close to 1
    xsref::assert_cases(betainc, 0.0, &[((2.0, 5e-324, 0.99), 2e-323)]);
}

#[test]
fn test_betaincc_a1_b1() {
    // betaincc(1, 1, x) is 1 - x.
    let x = [0.0, 0.25, 1.0];
    assert_eq!(x.map(|xv| xsf::betaincc(1.0, 1.0, xv)), x.map(|xv| 1.0 - xv));
}

#[test]
fn test_betaincc_nontrivial() {
    xsref::assert_cases(
        betaincc,
        5e-15,
        &[
            ((2.5, 3.0, 0.25), 0.833_251_953_125),
            ((7.5, 13.25, 0.375), 0.432_987_346_455_603_7),
            ((0.125, 7.5, 0.425), 0.000_668_825_785_131_423_7),
            ((0.125, 18.0, 1e-6), 0.729_823_591_450_963_3),
            ((0.125, 18.0, 0.996), 7.274_587_553_838_015e-46),
            ((0.125, 24.0, 0.75), 3.708_534_048_168_62e-17),
            ((16.0, 0.75, 0.999_999_999_75), 5.440_875_927_741_863e-7),
            // scipy/scipy#4677
            ((0.421_195_964_350_340_1, 16_939.046_996_018_118, 0.000_815_296_167_195_521), 1e-7),
        ],
    );
}

#[test]
fn test_betaincc_reflected_fraction() {
    // Arb on the binary64 inputs.
    xsref::assert_cases(
        betaincc,
        5e-16,
        &[
            ((1.5, 9.8, 0.14), 0.387_170_787_336_863),
            ((0.05, 100.0, 0.05), 5.699_267_775_065_398_5e-5),
            ((75.0, 85.0, 0.47), 0.486_065_595_258_055_87),
        ],
    );
}

#[test]
fn test_betaincc_tails() {
    // I_(1-x)(3, 2) = y^3 (4 - 3 y) with y = 1 - x, where `1 - betainc` cancels
    xsref::assert_cases(
        betaincc,
        1e-14,
        &[((2.0, 3.0, 0.999_999_999_999), 3.999_734_545_227_945e-36)],
    );
    // 1 - I_x(0.5, 2) = 1 - 1.5 sqrt(x) + O(x^1.5)
    xsref::assert_cases(betaincc, 1e-15, &[((0.5, 2.0, 1e-20), 1.0 - 1.5e-10)]);
}

#[test]
fn test_beta_cf_deep_tail() {
    let (a, b, x) = (712.514_707_690_089_2, 12.854_948_787_360_092, 0.370_257_755_284_684_85);
    let tail = 3.315_429_294_506_495e-285; // Arb
    let actual = [xsf::betainc(a, b, x), xsf::betaincc(b, a, 1.0 - x)];
    xsref::assert_close(actual, [tail; 2], 1e-13, (a, b, x));
}

#[test]
fn test_betaincc_small_a() {
    // references from mpmath, Wolfram and Arb; 1 - I_x(a, b) = O(a), where `1 - betainc` cancels
    xsref::assert_cases(
        betaincc,
        1e-14,
        &[
            ((2e-12, 1e300, 2.647_370_104_516_100_4e-301), 2e-12),
            ((1e-6, 1.0, 1e-40), 9.209_916_233_148_987e-5),
            ((0.001, 0.5, 1e-10), 0.024_114_975_970_909_96),
            ((0.05, 1e100, 1e-101), 0.088_742_374_762_480_42),
            ((3.5e-12, 3.5e186, 1.7e-188), 8.061_164_342_672_798e-12),
        ],
    );
}

#[test]
fn test_betaincc_edge_cases() {
    let inf = f64::INFINITY;
    xsref::assert_cases(
        betaincc,
        0.0,
        &[
            ((0.0, 0.0, 0.5), f64::NAN),
            ((inf, inf, 0.5), f64::NAN),
            ((0.0, 1.0, 0.0), 1.0),
            ((0.0, 1.0, 0.5), 0.0),
            ((1.0, 0.0, 0.5), 1.0),
            ((1.0, 0.0, 1.0), 0.0),
            ((0.0, inf, 0.0), 1.0),
            ((0.0, inf, 0.5), 0.0),
            ((inf, 0.0, 0.5), 1.0),
            ((inf, 0.0, 1.0), 0.0),
            ((1.0, inf, 0.5), 0.0),
            ((inf, 1.0, 0.5), 1.0),
            ((1.5, 2.0, -1e-300), f64::NAN),
            ((1.5, 2.0, 1.1), f64::NAN),
            ((-1.0, 2.0, 0.5), f64::NAN),
        ],
    );
}
