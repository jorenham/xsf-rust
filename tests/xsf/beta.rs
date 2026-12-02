xsref::tests! {
    test_beta: "beta", "d_d-d", |x| xsf::beta(x[0], x[1]);
    test_betaln: "betaln", "d_d-d", |x| xsf::betaln(x[0], x[1]);
}

#[test]
fn test_multibetaln_domain() {
    assert!(xsf::multibetaln([]).is_nan());
    assert_eq!(xsf::multibetaln([0.5]), 0.0);
    for a in [0.0, -0.0, -0.5, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(xsf::multibetaln([a]).is_nan());
        assert!(xsf::multibetaln([a, 1.0]).is_nan());
        assert!(xsf::multibetaln([1.0, 2.0, a]).is_nan());
    }

    for (a, b) in [(1.0, 1.0), (0.25, 2.5), (1e-300, 1e3), (1e16, 0.5)] {
        assert_eq!(xsf::multibetaln([a, b]), xsf::betaln(a, b));
        assert_eq!(xsf::multibetaln([b, a]), xsf::betaln(a, b));
    }
}

#[test]
fn test_multibetaln_arb() {
    // Arb at the exact f64 inputs.
    let cases: [(&[f64], f64); 6] = [
        (&[0.6, 1.0, 1.0], 0.040_821_994_520_255_18),
        (&[1.0, 0.5, 1.5], -0.241_564_475_270_490_44),
        (&[0.001, 2.5, 6.0, 40.0, 1300.0], -230.022_239_797_655_52),
        (&[1e16, 0.5], -17.848_315_801_027_667),
        (&[1e16, 0.5, 0.25], -25.770_633_648_305_772),
        (&[0.25, 0.5, 1e16], -25.770_633_648_305_772),
    ];
    let actual = cases.map(|(alpha, _)| xsf::multibetaln(alpha));
    let expected = cases.map(|(_, y)| y);
    xsref::np_assert_allclose!(&actual, &expected, rtol = 2e-15, atol = 5e-16);
}

#[test]
fn test_beta_lgam_ratio() {
    // unlike in xsf (scipy/scipy#26423): no cancellation in lgam(a + b) - lgam(a) for |b| << a
    for (a, b, expected) in
        [(999_999.0, 0.5, 0.001_772_454_958_690_183_8), (300_000.0, -2.5, -46_598_342_334_957.34)]
    {
        let actual = xsf::beta(a, b);
        assert!((actual / expected - 1.0).abs() < 5e-15, "{actual:e} != {expected:e}");
    }
    for (a, b, expected) in
        [(1e100, 1e94, -1.481_551_105_796_410_7e95), (10_000.0, 0.25, -1.014_553_193_217_846_2)]
    {
        let actual = xsf::betaln(a, b);
        assert!((actual / expected - 1.0).abs() < 5e-15, "{actual:e} != {expected:e}");
    }
}

#[test]
fn test_beta_stirling_ratio() {
    // Arb at the exact f64 inputs.
    let ab = [(-7.594, 217_500.0), (-975.2, 14.34)];
    let actual = ab.map(|(a, b)| xsf::beta(a, b));
    let expected = [6.555_705_890_064_921e36, -1.658_179_843_960_668e-33];
    // One ulp in the input to exp (about 85 and -75 here) gives ~1.4e-14 relative error.
    xsref::np_assert_allclose!(&actual, &expected, rtol = 2e-14);

    let ab = [(49_610.0, 0.1656), (0.1882, 3_534.0)];
    let actual = ab.map(|(a, b)| xsf::betaln(a, b));
    let expected = [-0.066_948_124_734_915_18, 0.050_767_951_396_948_21];
    // Subtracting two terms near 1.5 amplifies one ulp to ~4.4e-15 relative error.
    xsref::np_assert_allclose!(&actual, &expected, rtol = 8e-15);
}

#[test]
fn test_beta_reflected() {
    // unlike in xsf (scipy/xsf#357): no cancellation in lgam(a) + lgam(b) - lgam(a + b) for
    // |b| << -a or 0 <= a + b << a
    for (a, b, expected) in [
        (-1_000_000.25, 0.5, -0.001_772_453_407_792_191_7),
        (5_000.25, -4_999.5, 0.304_878_142_880_374_1),
    ] {
        let actual = xsf::beta(a, b);
        assert!((actual / expected - 1.0).abs() < 5e-15, "{actual:e} != {expected:e}");
    }
    let actual = xsf::betaln(-1_000_000.25, 0.5);
    assert!((actual / -6.335_390_586_057_390_5 - 1.0).abs() < 5e-15);
}

#[test]
fn test_beta_near_171() {
    // unlike in xsf (scipy/xsf#357): no under- or overflow of the Gamma functions for arguments
    // below -170.6
    for (a, b, expected) in [
        (-171.1, 0.5, -0.416_731_771_605_593_1),
        (-171.331_359_822_697_1, 0.004_863_556_345_095_009, 198.157_298_160_572_34),
        (171.5, -171.25, 0.025_871_582_394_479_65),
    ] {
        let actual = xsf::beta(a, b);
        assert!((actual / expected - 1.0).abs() < 5e-14, "{actual:e} != {expected:e}");
        let actual = xsf::betaln(a, b);
        let expected = expected.abs().ln();
        assert!((actual / expected - 1.0).abs() < 5e-14, "{actual:e} != {expected:e}");
    }
}

#[test]
fn test_beta_small_b() {
    // unlike in xsf, the rounding error of a + b isn't amplified by Gamma(a + b) for |b| < 1 < a
    // (mpmath)
    for (a, b, expected) in [
        (1e-10, 171.0, 9_999_999_994.284_047),
        (-0.004, 171.5, -255.788_154_100_805_54),
        (0.3, 150.7, 0.664_917_516_596_133),
        (1e17, 1e-300, 1e300),
    ] {
        let actual = xsf::beta(a, b);
        assert!((actual / expected - 1.0).abs() < 5e-15, "{actual:e} != {expected:e}");
    }
    let actual = xsf::betaln(0.3, 150.7);
    assert!((actual / -0.408_092_281_213_068_6 - 1.0).abs() < 5e-15);
}

#[test]
fn test_beta_negint_int_overflow() {
    // unlike in xsf, 1 - a doesn't overflow the C++ `int` for a = -2^31 and -2^31 + 1
    for a in [-2_147_483_648.0, -2_147_483_647.0] {
        let expected = 1.0 / a; // (-1)^1 B(1 - a - 1, 1)
        assert!((xsf::beta(a, 1.0) / expected - 1.0).abs() < 1e-14);
        assert!((xsf::betaln(a, 1.0) / expected.abs().ln() - 1.0).abs() < 1e-14);
    }
}

#[test]
fn test_beta_negint_huge() {
    // unlike in xsf (scipy/xsf#338), also for integers that don't fit in an `int` (Arb); the
    // beta table covers the other cases
    let n = 2.998_076_996_061_15e154;
    let ab = [(-n, 10.0), (-n, 5.0), (-n, n), (-1_152_921_504_606_846_976.0, 3.0)];
    let actual = [xsf::beta(ab[3].0, ab[3].1)];
    xsref::np_assert_allclose!(&actual, &[-1.305_060_893_599_705e-54], rtol = 5e-14);
    let actual = ab.map(|(a, b)| xsf::betaln(a, b));
    let expected = [
        -3_544.158_926_549_009,
        -1_775.302_323_184_197_1,
        -355.696_075_402_909,
        -124.073_345_320_230_22,
    ];
    xsref::np_assert_allclose!(&actual, &expected, rtol = 1e-15);
    // both are poles
    assert_eq!(xsf::beta(-n, -1.0), f64::NEG_INFINITY);
    assert_eq!(xsf::betaln(-10.0, -n), f64::INFINITY);
}

#[test]
fn test_betaln_both_large() {
    // unlike in xsf, without the cancellation in lgam(a) + lgam(b) - lgam(a + b) (mpmath)
    // (a + b overflows for the last one)
    let ab = [(106.5, 765.0), (9005.8, 1260.8), (1.34e182, 3.03e182), (1e308, 1e308)];
    let expected = [
        -324.929_840_678_593_45,
        -3_826.675_079_633_965_7,
        -2.693_592_329_940_119e182,
        -1.386_294_361_119_890_7e308,
    ];
    let actual = ab.map(|(a, b)| xsf::betaln(a, b));
    xsref::np_assert_allclose!(&actual, &expected, rtol = 1e-15);
}

#[test]
fn test_beta_both_large() {
    // unlike in xsf, without the rounding error of ln(B), which exp amplifies |ln(B)| times
    // (mpmath)
    let ab = [(908.203_561_838_525_2, 316.086_166_185_082_73), (505.0, 387.0)];
    let expected = [3.433_213_801_808_419_6e-305, 1.287_464_042_485_924_4e-266];
    let actual = ab.map(|(a, b)| xsf::beta(a, b));
    xsref::np_assert_allclose!(&actual, &expected, rtol = 2e-15);
    let actual = xsf::binom(890.0, 386.0);
    xsref::np_assert_allclose!(&[actual], &[8.717_404_281_836_937e262], rtol = 2e-15);
    assert_eq!(xsf::beta(1e308, 1e308), 0.0);
    // not -0 and -inf, where the powers underflow
    assert_eq!(xsf::beta(1e20, 2.5e19).to_bits(), 0.0_f64.to_bits());
    assert_eq!(xsf::binom(1.25e20, 2.5e19), f64::INFINITY);
}

#[test]
fn test_beta_large_small_ratio() {
    // unlike in xsf, without the rounding error of ln(B), which exp amplifies |ln(B)| times, also
    // for 1 <= b < a / 8 (Arb)
    let ab = [
        (725.0, 90.0),
        (1_583.0, 197.0),
        (1_133.057_005_166_411_5, 88.603_068_797_195_35),
        (1_570.474_121_143_948, 4.515_318_036_067_215),
        (30_000_000.0, 30.5),
    ];
    let expected = [
        3.028_416_518_333_943_5e-124,
        2.079_903_940_732_550_2e-270,
        2.687_723_599_105_541e-139,
        4.381_351_981_704_815e-14,
        4.276_467_633_531_768e-197,
    ];
    let actual = ab.map(|(a, b)| xsf::beta(a, b));
    xsref::np_assert_allclose!(&actual, &expected, rtol = 2e-15);
    let actual = [xsf::binom(813.0, 89.0), xsf::binom(959.0, 104.0)];
    let expected = [4.056_579_473_344_959_7e120, 3.788_924_554_904_268e141];
    xsref::np_assert_allclose!(&actual, &expected, rtol = 2e-15);
}

#[test]
fn test_beta_asymp() {
    // unlike in xsf, a^-b without the rounding error of b ln(a), which exp amplifies, for
    // a > 1e6 max(|b|, 1) (Arb)
    let ab = [
        (37_618_796_785.225_79, 2.834_015_934_288_365),
        (144_533_436.195_872_87, 36.632_685_299_784_3),
        (142_008_366.748_303_83, 0.951_653_418_112_858),
        (5e299, 0.25),
        (1e8, -2.5),
    ];
    let expected = [
        1.845_268_740_786_281_7e-30,
        1.191_046_123_243_742_1e-258,
        1.798_031_969_081_443e-8,
        4.311_601_099_081_855_6e-75,
        -9.453_086_791_256_859e19,
    ];
    let actual = ab.map(|(a, b)| xsf::beta(a, b));
    xsref::np_assert_allclose!(&actual, &expected, rtol = 5e-16);
}

#[test]
fn test_beta_stirling_small_b() {
    // unlike in xsf, without the cancellation of the Stirling correction of Gamma(b) for
    // 5 <= b < 13 (Arb)
    let ab = [(19_830.289_790_282_997, 11.889_677_178_871_672), (100_000.0, 8.25)];
    let expected = [2.449_509_334_341_311e-44, 4.709_050_581_234_839e-38];
    let actual = ab.map(|(a, b)| xsf::beta(a, b));
    xsref::np_assert_allclose!(&actual, &expected, rtol = 5e-16);
}

#[test]
fn test_beta_negative_large_a() {
    // unlike in xsf, without the rounding error of a + b in sin(pi (a + b)) (mpmath, Wolfram)
    let ab = [
        (-74_061.790_200_612_61, 10.000_418_349_923_688),
        (-235_133.091_586_901_66, 0.077_013_497_544_615_35),
    ];
    let actual = ab.map(|(a, b)| xsf::betaln(a, b));
    let expected = [-99.326_169_615_310_02, -0.253_073_826_200_146_45];
    xsref::np_assert_allclose!(&actual, &expected, rtol = 5e-15);
    let actual = ab.map(|(a, b)| xsf::beta(a, b));
    let expected = [7.297_811_264_583_918e-44, 0.776_410_560_266_429_4];
    xsref::np_assert_allclose!(&actual, &expected, rtol = 5e-14);
}

#[test]
fn test_beta_rounded_sum() {
    // unlike in xsf, without the rounding error of a + b, also near (or onto) a pole of
    // Gamma(a + b) (Arb)
    let ab = [
        (-6.666_666_666_666_667, -0.333_333_333_333_333_3),
        (-30.858_942_823_759_296, 15.858_942_823_759_29),
        (0.183_639_517_359_248_47, -97.990_895_136_226_37),
        (5.000_000_000_000_004, 102.797_422_273_845_83),
    ];
    let actual = ab.map(|(a, b)| xsf::beta(a, b));
    let expected = [
        7.948_413_069_931_127e-15,
        -8.976_745_447_400_22e-24,
        43.051_432_964_084_93,
        1.899_573_016_458_819e-9,
    ];
    xsref::np_assert_allclose!(&actual, &expected, rtol = 2e-15);
    let actual = ab.map(|(a, b)| xsf::betaln(a, b));
    let expected = expected.map(|y: f64| y.abs().ln());
    xsref::np_assert_allclose!(&actual, &expected, rtol = 2e-15);
}

#[test]
fn test_betaln_subnormal() {
    let cases = [
        (5e-309, 1.0, 709.889_355_822_726),
        (5e-309, 2.0, 709.889_355_822_726),
        (5.0, 5e-309, 709.889_355_822_726),
        (4e-309, 3.0, 710.112_499_374_040_2),
        (5e-309, 5e-309, 710.582_503_003_286),
        (1.0, -5e-309, 709.889_355_822_726),
        (-5e-309, 2.0, 709.889_355_822_726),
        (1e-320, 0.5, 736.827_240_890_973_9),
        (3e-310, -2e-310, 712.009_619_358_926_1),
        (5e-309, 1e300, 709.889_355_822_726),
        (6e-309, -5.6e-309, 707.067_976_936_316_8),
    ];
    let actual = cases.map(|(a, b, _)| xsf::betaln(a, b));
    let expected = cases.map(|(_, _, y)| y);
    xsref::np_assert_allclose!(&actual, &expected, rtol = 1e-15);
    let swapped = cases.map(|(a, b, _)| xsf::betaln(b, a));
    xsref::np_assert_allclose!(&swapped, &expected, rtol = 1e-15);
    assert_eq!(xsf::betaln(5e-309, -5e-309), f64::NEG_INFINITY);
}

#[test]
fn test_beta_tiny() {
    // (a + b) / (a b), also for a subnormal a + b (mpmath)
    let actual = [xsf::beta(6e-309, -5.6e-309), xsf::beta(-2e-10, 5e-11)];
    let expected = [-1.190_476_190_476_201_6e307, 1.5e10];
    xsref::np_assert_allclose!(&actual, &expected, rtol = 1e-15);
    // Gamma(a + b) = Gamma(0) is infinite
    assert_eq!(xsf::beta(6e-309, -6e-309), 0.0);
    assert_eq!(xsf::betaln(6e-309, -6e-309), f64::NEG_INFINITY);
    // a + b nearly cancels (mpmath)
    let actual = xsf::betaln(6e-10, -5.999_999_999_999_999e-10);
    xsref::np_assert_allclose!(&[actual], &[-15.063_033_065_050_657], rtol = 1e-15);
}
