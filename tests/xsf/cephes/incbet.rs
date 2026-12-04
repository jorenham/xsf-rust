// based on scipy.special.tests.test_basic.TestBetaInc

#[test]
fn test_betainc_a1_b1() {
    // betainc(1, 1, x) is x.
    let x = [0.0, 0.25, 1.0];
    assert_eq!(x.map(|xv| xsf::betainc(1.0, 1.0, xv)), x);
}

#[test]
fn test_betainc_nontrivial() {
    for &(a, b, x, p) in &[
        (2.0, 4.0, 0.313_810_170_455_697_4, 0.5),
        (0.0342, 171.0, 1e-10, 0.552_699_169_018_070_9),
        // scipy/scipy#3761:
        (0.0342, 171.0, 8.423_131_693_547_97e-21, 0.25),
        // scipy/scipy#4244:
        (
            0.000_274_279_474_979_266_5,
            289_206.031_25,
            1.639_984_034_231_756e-56,
            0.968_870_878_219_604_5,
        ),
        // scipy/scipy#12796:
        (4.0, 99997.0, 0.000_194_784_157_889_212_1, 0.999_995),
    ] {
        xsref::np_assert_allclose!(&[xsf::betainc(a, b, x)], &[p], rtol = 1e-15);
    }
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
    xsref::np_assert_allclose!(actual, expected, rtol = 2e-15);

    // Gamma overflows both when a + b equals MAXGAM and when a itself equals MAXGAM.
    let (a, b) = (171.624_376_956_302_7, -0.5);
    let actual = [xsf::beta(a, b)];
    let expected = [-46.338_677_662_334_405];
    xsref::np_assert_allclose!(actual, expected, rtol = 5e-13);

    let actual = [xsf::betaln(a, b)];
    let expected = [3.835_976_983_041_071_3];
    xsref::np_assert_allclose!(actual, expected, rtol = 2e-13);
}

#[test]
fn test_betainc_moderate_shapes_near_mean() {
    // Arb on the exact binary64 arguments.
    let (a, b, x) = (50.887_606_853_228_68, 1.998_018_595_463_802_8, 0.918_299_500_503_928_5);
    let actual = [xsf::betainc(a, b, x), xsf::betaincc(b, a, 1.0 - x)];
    xsref::np_assert_allclose!(&actual, &[0.067_256_806_786_383_95; 2], rtol = 1e-15);
}

#[test]
fn test_betainc_slow_continued_fraction() {
    // reference values from mpmath

    // large a + b near the mean (Arb)
    let p = xsf::betainc(1e8, 1e8, 0.499_996_464_466_102_9);
    xsref::np_assert_allclose!(&[p], &[0.460_172_162_871_351_6], rtol = 5e-12);

    // x near 1 with small b
    for &(a, b, x, p) in &[
        (1e4, 0.002, 0.999_999_6, 0.009_851_010_029_838_827),
        (116.3, 0.0008, 0.999_98, 0.004_385_278_106_520_217),
        (1000.0, 1e-6, 0.999_999, 6.332_019_221_868_309e-6),
    ] {
        xsref::np_assert_allclose!(&[xsf::betainc(a, b, x)], &[p], rtol = 1e-10);
    }
}

#[test]
fn test_betainc_large_ab() {
    // reference values from Arb (python-flint)
    for &(a, b, x, p) in &[
        (1e8, 2e8, 0.3333, 0.110_334_398_548_114_66),
        (5e7, 8e7, 0.3846, 0.359_220_529_919_147_1),
        (3e8, 1e9, 0.2307, 1.562_168_507_010_937_3e-9),
        // tiny x with huge b, where 1 - x is rounded
        (13.0, 1e15, 1e-14, 0.208_443_523_605_136_1),
    ] {
        xsref::np_assert_allclose!(&[xsf::betainc(a, b, x)], &[p], rtol = 1e-14);
    }
}

#[test]
fn test_betainc_asymptotic_near_mean() {
    // reference values from Arb (python-flint), where `1 - x` is rounded
    for &(a, b, x, p) in &[
        (10400.0, 62700.0, 0.1388, 0.003_442_840_703_653_337),
        (79700.0, 96100.0, 0.4507, 0.012_620_958_518_076_243),
    ] {
        xsref::np_assert_allclose!(&[xsf::betainc(a, b, x)], &[p], rtol = 1e-15);
    }
}

#[test]
fn test_betainc_deep_tails() {
    // Arb at the exact binary64 arguments.
    let actual =
        [xsf::betainc(75_630.0, 84_230.0, 0.452), xsf::betaincc(47_970.0, 60_000.0, 0.4893)];
    let expected = [1.318_888_788_374_579_6e-64, 3.505_263_019_962_934_5e-193];
    xsref::np_assert_allclose!(actual, expected, rtol = 2e-15, atol = 0.0);
}

#[test]
fn test_betainc_deep_tail_dd_log() {
    // Arb at the exact binary64 arguments.
    let p = xsf::betainc(2500.0, 120_000.0, 0.011);
    xsref::np_assert_allclose!([p], [2.194_501_718_959_969e-175], rtol = 2e-15, atol = 0.0);
}

#[test]
fn test_betainc_large_ab_near_mean() {
    // reference values from Arb (python-flint)
    for &(a, b, x, p) in &[
        (200.0, 2000.0, 0.091, 0.513_981_623_504_570_9),
        (730.0, 9560.0, 0.0714, 0.575_863_132_192_416_2),
        (2000.0, 30000.0, 0.0626, 0.532_119_378_151_077_6),
        (2600.0, 32000.0, 0.076, 0.728_174_963_532_355_2),
        (6000.0, 85000.0, 0.066, 0.533_466_639_319_583_9),
    ] {
        xsref::np_assert_allclose!(&[xsf::betainc(a, b, x)], &[p], rtol = 5e-15);
    }
}

#[test]
fn test_betainc_huge_ab_near_mean() {
    // 1/2 by symmetry
    for a in [1e15, 1e20, 1e200] {
        xsref::np_assert_allclose!(&[xsf::betainc(a, a, 0.5)], &[0.5], rtol = 1e-15);
    }
    for f in [xsf::fdtr, xsf::fdtrc] {
        xsref::np_assert_allclose!(&[f(2e15, 2e15, 1.0)], &[0.5], rtol = 1e-15);
    }

    // reference values from Arb (python-flint), and mpmath quadrature for the last one
    for &(a, b, x, p) in &[
        (1e12, 3e12, 0.250_000_1, 0.677_916_442_949_691_3),
        (4e15, 1e12, 0.999_750_062_48, 0.493_009_849_083_284_6),
        (1e18, 1e15, 0.999_000_999, 0.487_379_439_441_624_5),
    ] {
        xsref::np_assert_allclose!(&[xsf::betainc(a, b, x)], &[p], rtol = 1e-8);
    }

    // reference value from mpmath, using I_x(a, b) ~ P(a, -(b + (a - 1)/2) ln(1 - x)) for b >> a
    let p = xsf::betainc(101.0, 1e20, 1.01e-18);
    xsref::np_assert_allclose!(&[p], &[0.513_232_791_918_545_2], rtol = 1e-15);
}

#[test]
fn test_betainc_huge_b() {
    // reference values from mpmath
    for &(a, b, x, p) in &[
        (2.0, 1e17, 2e-17, 0.593_994_150_290_162),
        (5.0, 5e19, 5e-20, 0.108_821_981_085_848_76),
        (15.0, 5e19, 6e-19, 0.999_079_317_603_851_4),
        (20.0, 1e12, 3e-11, 0.978_126_531_565_180_6),
    ] {
        xsref::np_assert_allclose!(&[xsf::betainc(a, b, x)], &[p], rtol = 1e-13);
    }
}

#[test]
fn test_betainc_huge_b_far_tail() {
    // where avoiding the cancellation of `lbeta(a, b)` gains little or `b x` is subnormal; from Arb
    let p = [
        xsf::betainc(0.5, 1_000_000.5, 5e-324),
        xsf::nbdtr(4_999_999, 3, 1e-101),
        xsf::stdtr(1e7, -33.0),
        xsf::betainc(2.349_899_924_677_931_3, 6.456_904_856_945_78e123, 8.798_881_745_818_847e-248),
    ];
    let p_ref = [
        2.508_114_979_912_588e-159,
        2.083_334_583_333_500_3e-284,
        4.183_613_098_402_409e-239,
        8.589_904_179_320_48e-291,
    ];
    xsref::np_assert_allclose!(&p, &p_ref, rtol = 5e-14);
    let p =
        xsf::betainc(26.728_246_467_681_846, 69_889_658_245.139_68, 2.215_778_044_098_163_3e-21);
    xsref::np_assert_allclose!(&[p], &[1.405_590_341_196_625e-290], rtol = 1e-13);
}

#[test]
fn test_betainc_a_or_b_above_1e154() {
    assert_eq!(xsf::betainc(2.1e164, 4.6e5, 0.5), 0.0);
    xsref::np_assert_allclose!(&[xsf::betainc(381.0, 9.9e154, 0.5)], &[1.0], rtol = 1e-15);
    assert_eq!(xsf::betainc(1e200, 1e100, 1e-99), 0.0);
    // `lbeta(a, b)` is `inf - inf` here
    assert_eq!(xsf::betainc(1e306, 1e306, 1e-307), 0.0);
    assert_eq!(xsf::fdtrc(1e306, 1e306, 1e-307), 1.0);
    // reference values from mpmath, using fdtr(a, inf, x) = P(a/2, a x/2)
    let p = [xsf::fdtr(3.0, 1e200, 2.0), xsf::fdtr(0.5, 1e300, 10.0)];
    let p_ref = [0.888_389_774_905_287_4, 0.990_786_251_520_46];
    xsref::np_assert_allclose!(&p, &p_ref, rtol = 1e-14);
    let q = [xsf::fdtrc(3.0, 1e200, 2.0), xsf::fdtrc(0.5, 1e300, 10.0)];
    let q_ref = [0.111_610_225_094_712_56, 0.009_213_748_479_540_033];
    xsref::np_assert_allclose!(&q, &q_ref, rtol = 1e-13);
}

#[test]
fn test_betainc_rounded_complement() {
    // unlike in xsf, the rounding error of `1 - x` (or of `x` for `betaincc`) is not amplified
    // `b` (or `a`) times by its power (Arb)
    for &(a, b, x, p) in &[
        (6.38, 137.3, 0.044, 0.539_843_994_381_909),
        (9.2, 160.1, 0.05, 0.438_914_464_393_196_15),
    ] {
        xsref::np_assert_allclose!(&[xsf::betainc(a, b, x)], &[p], rtol = 1e-15);
    }
    for &(a, b, x, q) in &[
        (0.2, 148.0, 0.0055, 0.070_177_266_364_094_78),
        (1.2, 130.5, 0.3, 1.389_422_145_821_411_2e-20),
        (0.5, 120.25, 0.1, 4.940_166_731_765_825e-7),
    ] {
        xsref::np_assert_allclose!(&[xsf::betaincc(a, b, x)], &[q], rtol = 2e-15);
    }
    // `1 - x` is exact here, so `ln(x)` is not replaced by `ln_1p(x - 1)`, whose different rounding
    // the logarithm branch amplifies `a` times
    let p = xsf::betainc(1_353.021_564_937_913_4, 1.619_018_962_340_093, 0.591_241_638_948_332_1);
    xsref::np_assert_allclose!(&[p], &[8.693_700_523_568e-308], rtol = 1e-15);
}

#[test]
fn test_betainc_powers_above_maxgam() {
    // unlike in xsf, `x^a (1 - x)^b / B(a, b)` also for `a + b >= MAXGAM`, without the rounding
    // error of its log, which exp amplifies (Arb)
    for &(a, b, x, p) in &[
        (27.75, 347.5, 0.002_175, 4.376_939_103_523_928e-33),
        (8.375, 166.0, 0.016_375, 0.005_248_296_203_700_165),
    ] {
        xsref::np_assert_allclose!(&[xsf::betainc(a, b, x)], &[p], rtol = 1e-15);
    }
    for &(a, b, x, q) in &[
        (21.5, 384.0, 0.835, 1.235_818_663_325_846_7e-268),
        (0.017, 578.0, 0.616, 2.947_526_556_664_428e-245),
        (0.5, 1000.0, 0.1, 9.816_333_152_380_631e-48),
    ] {
        xsref::np_assert_allclose!(&[xsf::betaincc(a, b, x)], &[q], rtol = 1e-15);
    }
}

#[test]
fn test_betaincc_powers_huge_b() {
    // `(1 - x)^b` of the rounded `1 - x` underflows, unlike that of the exact one, whose rounding
    // error of `~|b ln(1 - x)| eps` remains (Arb)
    for &(b, q) in &[(1e19, 2.650_396_553_004_231e-261), (6.7e18, 2.591_900_198_174_34e-175)] {
        xsref::np_assert_allclose!(&[xsf::betaincc(1.0, b, 6e-17)], &[q], rtol = 1e-13);
    }
}

#[test]
fn test_betainc_edge_cases() {
    for &((a, b, x), expected) in &[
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
    ] {
        let observed = xsf::betainc(a, b, x);
        xsref::np_assert_equal!(&[observed], &[expected]);
    }
}

#[test]
fn test_betainc_gh22682() {
    // scipy/scipy#22682: betainc returned incorrect results for tiny
    // single precision inputs. test that this is resolved
    let rtol = 1e-15;
    for &(a, b, x, reference) in &[
        (1e-20, 1e-21, 0.5, 0.090_909_090_909_090_9),
        (1e-15, 1e-16, 0.5, 0.090_909_090_909_090_91),
    ] {
        let res = xsf::betainc(a, b, x);
        xsref::np_assert_allclose!(&[res], &[reference], rtol = rtol);
    }
}

#[test]
fn test_betainc_tiny_a() {
    // reference values from mpmath; I_x(a, b) = 1 - O(a)
    for &(a, b, x, p) in &[
        (5.5e-15, 25.0, 0.015, 0.999_999_999_999_995_9),
        (1e-13, 100.0, 1e-4, 0.999_999_999_999_595_8),
        (1e-13, 170.0, 1e-20, 0.999_999_999_995_965_8),
        (1.25e-8, 397.0, 0.0025, 0.999_999_997_222_912_8),
        (5.2e-10, 244.0, 2.5e-4, 0.999_999_998_813_589),
        (2e-6, 3.0, 1e-3, 0.999_989_180_546_480_7),
    ] {
        xsref::np_assert_allclose!(&[xsf::betainc(a, b, x)], &[p], rtol = 1e-15);
    }
    assert_eq!(xsf::betainc(3e-308, 0.5, 0.3), 1.0);
}

#[test]
fn test_betainc_tiny_b_x_near_1() {
    // reference values from Arb; I_x(a, b) = O(b)
    for &(a, b, x, p) in &[
        (7.0625, 4.6e-16, 0.999_999_999_999_93, 1.280_177_414_830_059_2e-14),
        (2.0, 1e-12, 0.999_999_999_999_9, 2.893_329_531_165_079_5e-11),
        (0.5, 1e-20, 0.999_999_999_999, 2.901_733_759_901_274_8e-19),
    ] {
        xsref::np_assert_allclose!(&[xsf::betainc(a, b, x)], &[p], rtol = 1e-14);
    }
    // b |ln(1 - x)| ~ 3e-9, where `1 - I_(1-x)(b, a)` cancels (Arb, mpmath and Wolfram)
    let p = xsf::betainc(240.5, 1.1e-10, 0.999_999_999_999_989);
    xsref::np_assert_allclose!(&[p], &[2.869_220_790_765_373e-9], rtol = 1e-14);
    // the continued fractions are cut off (Arb, mpmath and Wolfram)
    let p = xsf::betainc(434.5, 8e-11, 0.999_999_999_999);
    xsref::np_assert_allclose!(&[p], &[1.678_462_624_045_662_1e-9], rtol = 1e-14);
    // slowly converging continued fractions (Arb, mpmath and Wolfram)
    let p = xsf::betainc(69.75, 8.1e-11, 0.999_999_999_966);
    xsref::np_assert_allclose!(&[p], &[1.562_466_699_912_095e-9], rtol = 1e-14);
    // b is not tiny, but `1 - I_(1-x)(b, a)` still cancels (mpmath and Wolfram)
    let p = xsf::betainc(3.0, 1e-4, 0.999_999_999_068_677_4);
    xsref::np_assert_allclose!(&[p], &[0.001_927_587_603_671_827_7], rtol = 1e-14);
}

#[test]
fn test_betainc_subnormal_ab() {
    // B(a, b) overflows; I_x(1, b) = 1 - (1 - x)^b, i.e. -b ln(1 - x) for tiny b
    assert_eq!(xsf::betainc(1e-310, 1.0, 0.5), 1.0);
    let p = xsf::betainc(1.0, 1e-310, 0.99);
    xsref::np_assert_allclose!(&[p], &[4.605_170_185_988_06e-310], rtol = 1e-13);
    // b / (a + b) is subnormal; I_x(2, b) = -b (ln(1 - x) + x) for tiny b and x close to 1
    assert_eq!(xsf::betainc(2.0, 5e-324, 0.99), 2e-323);
}

#[test]
fn test_betaincc_a1_b1() {
    // betaincc(1, 1, x) is 1 - x.
    let x = [0.0, 0.25, 1.0];
    assert_eq!(x.map(|xv| xsf::betaincc(1.0, 1.0, xv)), x.map(|xv| 1.0 - xv));
}

#[test]
fn test_betaincc_nontrivial() {
    for &(a, b, x, p) in &[
        (2.5, 3.0, 0.25, 0.833_251_953_125),
        (7.5, 13.25, 0.375, 0.432_987_346_455_603_7),
        (0.125, 7.5, 0.425, 0.000_668_825_785_131_423_7),
        (0.125, 18.0, 1e-6, 0.729_823_591_450_963_3),
        (0.125, 18.0, 0.996, 7.274_587_553_838_015e-46),
        (0.125, 24.0, 0.75, 3.708_534_048_168_62e-17),
        (16.0, 0.75, 0.999_999_999_75, 5.440_875_927_741_863e-7),
        // scipy/scipy#4677
        (0.421_195_964_350_340_1, 16_939.046_996_018_118, 0.000_815_296_167_195_521, 1e-7),
    ] {
        xsref::np_assert_allclose!(&[xsf::betaincc(a, b, x)], &[p], rtol = 5e-15);
    }
}

#[test]
fn test_betaincc_tails() {
    // I_(1-x)(3, 2) = y^3 (4 - 3 y) with y = 1 - x, where `1 - betainc` cancels
    let q = xsf::betaincc(2.0, 3.0, 0.999_999_999_999);
    xsref::np_assert_allclose!(&[q], &[3.999_734_545_227_945e-36], rtol = 1e-14);
    // 1 - I_x(0.5, 2) = 1 - 1.5 sqrt(x) + O(x^1.5)
    let q = xsf::betaincc(0.5, 2.0, 1e-20);
    xsref::np_assert_allclose!(&[q], &[1.0 - 1.5e-10], rtol = 1e-15);
}

#[test]
fn test_betaincc_small_a() {
    // references from mpmath, Wolfram and Arb; 1 - I_x(a, b) = O(a), where `1 - betainc` cancels
    for &(a, b, x, q) in &[
        (2e-12, 1e300, 2.647_370_104_516_100_4e-301, 2e-12),
        (1e-6, 1.0, 1e-40, 9.209_916_233_148_987e-5),
        (0.001, 0.5, 1e-10, 0.024_114_975_970_909_96),
        (0.05, 1e100, 1e-101, 0.088_742_374_762_480_42),
        (3.5e-12, 3.5e186, 1.7e-188, 8.061_164_342_672_798e-12),
    ] {
        xsref::np_assert_allclose!(&[xsf::betaincc(a, b, x)], &[q], rtol = 1e-14);
    }
}

#[test]
fn test_betaincc_edge_cases() {
    let inf = f64::INFINITY;
    for &((a, b, x), expected) in &[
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
    ] {
        xsref::np_assert_equal!(&[xsf::betaincc(a, b, x)], &[expected]);
    }
}

#[test]
fn test_log_betainc_tails() {
    // Arb at 2048 bits, with exact binary64 inputs.
    for (a, b, x, lower, upper) in [
        (2000.0, 1.0, 0.5, -1_386.294_361_119_890_7_f64, -0.0_f64),
        (1200.0, 900.0, 0.16, -926.468_406_659_336_9, -0.0),
        (2.0, 80.0, 0.75, -4.173_789_371_279_973e-47, -106.792_675_025_417_94),
        (0.001, 7000.0, 0.0001, -0.000_374_133_952_919_678_46, -7.891_083_722_932_034),
        (7.0, 3.0, 1e-20, -318.778_394_080_710_3, -3.599_999_999_999_998_5e-139),
        (1.0, 5e-324, 0.7, -744.254_445_162_518_9, -5e-324),
        (5e-324, 2.0, 0.5, -0.0, -746.084_374_708_510_4),
        (5e-324, 1.0, 5e-324, -3.676e-321, -737.827_439_566_894_1),
        // Arb evaluation of a ln(4 x (1 - x)); the omitted terms are below one ulp.
        (1e306, 1e306, 0.4999, -4.000_000_079_999_121e298, -0.0),
        (1e308, 1e308, 0.4999, -4.000_000_079_999_121e300, -0.0),
        // Arb integration in coordinates centered at the mean.
        (1e38, 1.6e308, 6.25e-271, -56_750.598_917_172_56, -0.0),
        // The swapped call uses the compensated Stirling prefactor.
        (
            34_951_766_806.012_59,
            86_711.007_896_685_91,
            0.999_997_791_965_852_7,
            -1.414_410_553_954_675_5e-248,
            -570.694_390_187_860_7,
        ),
    ] {
        for (got, expected) in
            [(xsf::log_betainc(a, b, x), lower), (xsf::log_betaincc(a, b, x), upper)]
        {
            if expected == 0.0 {
                assert_eq!(got.to_bits(), expected.to_bits(), "a={a}, b={b}, x={x}");
            } else {
                xsref::np_assert_allclose!(&[got], &[expected], rtol = 5e-15, atol = 0.0);
            }
        }
    }
    let tail = -1_386.294_361_119_890_7;
    xsref::np_assert_allclose!(&[xsf::log_betaincc(1.0, 2000.0, 0.5)], &[tail], rtol = 5e-15);
    assert_eq!(xsf::log_betainc(1e306, 1e308, 5e-324), f64::NEG_INFINITY);

    // Arb integration in scaled coordinates.
    for (a, b, x, expected, rtol) in [
        (f64::MIN_POSITIVE, 1e308, 5e-309, -708.976_641_404_308_9, 5e-15),
        (1e36, 1.9e37, 0.05, -2.548_265_104_917_187_4e-29, 5e-14),
        (2.24e37, 4.256e38, 0.05, -5.041_287_266_413_95e-309, 1e-12),
    ] {
        xsref::np_assert_allclose!(
            &[xsf::log_betaincc(a, b, x)],
            &[expected],
            rtol = rtol,
            atol = 0.0
        );
    }

    // Arb integration in coordinates centered at the mean.
    let x = 0.5 - 6.0 * f64::EPSILON;
    xsref::np_assert_allclose!(
        &[xsf::log_betainc(1e32, 1e32, x)],
        &[-714.523_644_585_669_3],
        rtol = 5e-15
    );
}

#[test]
fn test_log_betainc_edge_cases() {
    let inf = f64::INFINITY;
    let nan = f64::NAN;
    for (a, b, x) in [
        (1.0, 2.0, -0.0),
        (1.0, 2.0, 1.0),
        (1.0, 2.0, -5e-324),
        (1.0, 2.0, 1.1),
        (1.0, 2.0, nan),
        (nan, 2.0, 0.5),
        (1.0, nan, 0.5),
        (-1.0, 2.0, 0.5),
        (0.0, 0.0, 0.5),
        (inf, inf, 0.5),
        (0.0, 1.0, 0.0),
        (0.0, 1.0, 0.5),
        (1.0, 0.0, 0.5),
        (1.0, 0.0, 1.0),
        (1.0, inf, 0.5),
        (inf, 1.0, 0.5),
    ] {
        xsref::np_assert_equal!(
            &[xsf::log_betainc(a, b, x), xsf::log_betaincc(a, b, x)],
            &[xsf::betainc(a, b, x).ln(), xsf::betaincc(a, b, x).ln()]
        );
    }
}
