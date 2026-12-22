xsref::tests! {
    test_beta: "beta", "d_d-d", |x| xsf::beta(x[0], x[1]);
    test_betaln: "betaln", "d_d-d", |x| xsf::betaln(x[0], x[1]);
}

fn beta((a, b): (f64, f64)) -> f64 {
    xsf::beta(a, b)
}

fn betaln((a, b): (f64, f64)) -> f64 {
    xsf::betaln(a, b)
}

fn binom((n, k): (f64, f64)) -> f64 {
    xsf::binom(n, k)
}

#[test]
fn test_multibetaln_domain() {
    let multibetaln = |alpha: &[f64]| xsf::multibetaln(alpha);
    xsref::assert_nan(multibetaln, &[&[]]);
    xsref::assert_close(multibetaln(&[0.5]), 0.0, 0.0, [0.5]);
    for a in [0.0, -0.0, -0.5, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        xsref::assert_nan(multibetaln, &[&[a], &[a, 1.0], &[1.0, 2.0, a]]);
    }

    for (a, b) in [(1.0, 1.0), (0.25, 2.5), (1e-300, 1e3), (1e16, 0.5)] {
        let expected = betaln((a, b));
        assert!(!expected.is_nan(), "{a:?}, {b:?}");
        xsref::assert_close(multibetaln(&[a, b]), expected, 0.0, (a, b));
        xsref::assert_close(multibetaln(&[b, a]), expected, 0.0, (b, a));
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
    xsref::assert_close_atol(actual, expected, 2e-15, 5e-16, cases.map(|(alpha, _)| alpha));
}

#[test]
fn test_beta_lgam_ratio() {
    // unlike in xsf (scipy/scipy#26423): no cancellation in lgam(a + b) - lgam(a) for |b| << a
    xsref::assert_cases(
        beta,
        5e-15,
        &[
            ((999_999.0, 0.5), 0.001_772_454_958_690_183_8),
            ((300_000.0, -2.5), -46_598_342_334_957.34),
        ],
    );
    xsref::assert_cases(
        betaln,
        5e-15,
        &[
            ((1e100, 1e94), -1.481_551_105_796_410_7e95),
            ((10_000.0, 0.25), -1.014_553_193_217_846_2),
        ],
    );
}

#[test]
fn test_beta_stirling_ratio() {
    // Arb at the exact f64 inputs.
    // One ulp in the input to exp (about 85 and -75 here) gives ~1.4e-14 relative error.
    xsref::assert_cases(
        beta,
        2e-14,
        &[
            ((-7.594, 217_500.0), 6.555_705_890_064_921e36),
            ((-975.2, 14.34), -1.658_179_843_960_668e-33),
        ],
    );
    // Subtracting two terms near 1.5 amplifies one ulp to ~4.4e-15 relative error.
    xsref::assert_cases(
        betaln,
        8e-15,
        &[
            ((49_610.0, 0.1656), -0.066_948_124_734_915_18),
            ((0.1882, 3_534.0), 0.050_767_951_396_948_21),
        ],
    );
}

#[test]
fn test_beta_reflected() {
    // unlike in xsf (scipy/xsf#357): no cancellation in lgam(a) + lgam(b) - lgam(a + b) for
    // |b| << -a or 0 <= a + b << a
    xsref::assert_cases(
        beta,
        5e-15,
        &[
            ((-1_000_000.25, 0.5), -0.001_772_453_407_792_191_7),
            ((5_000.25, -4_999.5), 0.304_878_142_880_374_1),
        ],
    );
    xsref::assert_cases(betaln, 5e-15, &[((-1_000_000.25, 0.5), -6.335_390_586_057_390_5)]);
}

#[test]
fn test_beta_near_171() {
    // unlike in xsf (scipy/xsf#357): no under- or overflow of the Gamma functions for arguments
    // below -170.6
    let cases = [
        ((-171.1, 0.5), -0.416_731_771_605_593_1),
        ((-171.331_359_822_697_1, 0.004_863_556_345_095_009), 198.157_298_160_572_34),
        ((171.5, -171.25), 0.025_871_582_394_479_65),
    ];
    xsref::assert_cases(beta, 5e-14, &cases);
    xsref::assert_cases(betaln, 5e-14, &cases.map(|(ab, y)| (ab, y.abs().ln())));
}

#[test]
fn test_beta_small_b() {
    // unlike in xsf, the rounding error of a + b isn't amplified by Gamma(a + b) for |b| < 1 < a
    // (mpmath)
    xsref::assert_cases(
        beta,
        5e-15,
        &[
            ((1e-10, 171.0), 9_999_999_994.284_047),
            ((-0.004, 171.5), -255.788_154_100_805_54),
            ((0.3, 150.7), 0.664_917_516_596_133),
            ((1e17, 1e-300), 1e300),
        ],
    );
    xsref::assert_cases(betaln, 5e-15, &[((0.3, 150.7), -0.408_092_281_213_068_6)]);
}

#[test]
fn test_beta_interpolated() {
    // unlike in xsf, by Gamma interpolation without the rounding error of a + b (Arb)
    xsref::assert_cases(
        beta,
        8e-16,
        &[
            ((13.6, 12.2), 1.774_617_952_701_136e-8),
            ((-8.9, 6.7), 0.006_575_689_387_830_263),
            ((-14.4, 13.6), 0.004_982_908_856_338_8),
            // next to a pole at a, where 1 / Gamma(a) times b would be subnormal
            ((-1.0 - f64::EPSILON, 2.3e-299), 4.347_826_086_956_521_6e298),
        ],
    );
    assert_eq!([beta((1.0, 1.5)), beta((0.3, 1.0))], [1.0 / 1.5, 1.0 / 0.3]);
}

#[test]
fn test_beta_negint_int_overflow() {
    // unlike in xsf, 1 - a doesn't overflow the C++ `int` for a = -2^31 and -2^31 + 1
    // (-1)^1 B(1 - a - 1, 1)
    let cases = [-2_147_483_648.0, -2_147_483_647.0].map(|a: f64| ((a, 1.0), a.recip()));
    xsref::assert_cases(beta, 1e-14, &cases);
    xsref::assert_cases(betaln, 1e-14, &cases.map(|(ab, y)| (ab, y.abs().ln())));
}

#[test]
fn test_beta_negint_huge() {
    // unlike in xsf (scipy/xsf#338), also for integers that don't fit in an `int` (Arb); the
    // beta table covers the other cases
    let n = 2.998_076_996_061_15e154;
    let m = -1_152_921_504_606_846_976.0;
    xsref::assert_cases(beta, 5e-14, &[((m, 3.0), -1.305_060_893_599_705e-54)]);
    xsref::assert_cases(
        betaln,
        1e-15,
        &[
            ((-n, 10.0), -3_544.158_926_549_009),
            ((-n, 5.0), -1_775.302_323_184_197_1),
            ((-n, n), -355.696_075_402_909),
            ((m, 3.0), -124.073_345_320_230_22),
        ],
    );
    // both are poles
    xsref::assert_cases(beta, 0.0, &[((-n, -1.0), f64::NEG_INFINITY)]);
    xsref::assert_cases(betaln, 0.0, &[((-10.0, -n), f64::INFINITY)]);
}

#[test]
fn test_betaln_lgam_overflow_boundary() {
    // Arb
    xsref::assert_cases(
        betaln,
        3e-16,
        &[
            ((3e306, 2.557e305), -8.959_261_775_594_425e305),
            ((f64::MAX, 2.557e305), -1.932_103_894_953_471_5e306),
        ],
    );
}

#[test]
fn test_betaln_both_large() {
    // unlike in xsf, without the cancellation in lgam(a) + lgam(b) - lgam(a + b) (mpmath)
    xsref::assert_cases(
        betaln,
        1e-15,
        &[
            ((106.5, 765.0), -324.929_840_678_593_45),
            ((9005.8, 1260.8), -3_826.675_079_633_965_7),
            ((1.34e182, 3.03e182), -2.693_592_329_940_119e182),
            // a + b overflows
            ((1e308, 1e308), -1.386_294_361_119_890_7e308),
        ],
    );
}

#[test]
fn test_beta_both_large() {
    // unlike in xsf, without the rounding error of ln(B), which exp amplifies |ln(B)| times
    // (mpmath)
    xsref::assert_cases(
        beta,
        2e-15,
        &[
            ((908.203_561_838_525_2, 316.086_166_185_082_73), 3.433_213_801_808_419_6e-305),
            ((505.0, 387.0), 1.287_464_042_485_924_4e-266),
        ],
    );
    xsref::assert_cases(binom, 2e-15, &[((890.0, 386.0), 8.717_404_281_836_937e262)]);
    xsref::assert_cases(beta, 0.0, &[((1e308, 1e308), 0.0)]);
    // not -0 and -inf, where the powers underflow
    xsref::assert_cases(beta, 0.0, &[((1e20, 2.5e19), 0.0)]);
    // Arb at and around the last nonzero B(n, n) for integer n.
    xsref::assert_cases(beta, 0.0, &[((536.0, 536.0), f64::from_bits(1)), ((538.5, 538.5), 0.0)]);
    xsref::assert_nan(beta, &[(f64::INFINITY, f64::INFINITY)]);
    xsref::assert_cases(binom, 0.0, &[((1.25e20, 2.5e19), f64::INFINITY)]);
}

#[test]
fn test_beta_large_small_ratio() {
    // unlike in xsf, without the rounding error of ln(B), which exp amplifies |ln(B)| times, also
    // for 1 <= b < a / 8 (Arb)
    xsref::assert_cases(
        beta,
        2e-15,
        &[
            ((725.0, 90.0), 3.028_416_518_333_943_5e-124),
            ((1_583.0, 197.0), 2.079_903_940_732_550_2e-270),
            ((1_133.057_005_166_411_5, 88.603_068_797_195_35), 2.687_723_599_105_541e-139),
            ((1_570.474_121_143_948, 4.515_318_036_067_215), 4.381_351_981_704_815e-14),
            ((30_000_000.0, 30.5), 4.276_467_633_531_768e-197),
        ],
    );
    xsref::assert_cases(
        binom,
        2e-15,
        &[
            ((813.0, 89.0), 4.056_579_473_344_959_7e120),
            ((959.0, 104.0), 3.788_924_554_904_268e141),
        ],
    );
}

#[test]
fn test_beta_asymp() {
    // unlike in xsf, a^-b without the rounding error of b ln(a), which exp amplifies, for
    // a > 1e6 max(|b|, 1) (Arb)
    xsref::assert_cases(
        beta,
        5e-16,
        &[
            ((37_618_796_785.225_79, 2.834_015_934_288_365), 1.845_268_740_786_281_7e-30),
            ((144_533_436.195_872_87, 36.632_685_299_784_3), 1.191_046_123_243_742_1e-258),
            ((142_008_366.748_303_83, 0.951_653_418_112_858), 1.798_031_969_081_443e-8),
            ((5e299, 0.25), 4.311_601_099_081_855_6e-75),
            ((1e8, -2.5), -9.453_086_791_256_859e19),
        ],
    );
}

#[test]
fn test_beta_stirling_small_b() {
    // unlike in xsf, without the cancellation of the Stirling correction of Gamma(b) for
    // 5 <= b < 13 (Arb)
    xsref::assert_cases(
        beta,
        5e-16,
        &[
            ((19_830.289_790_282_997, 11.889_677_178_871_672), 2.449_509_334_341_311e-44),
            ((100_000.0, 8.25), 4.709_050_581_234_839e-38),
        ],
    );
}

#[test]
fn test_beta_negative_large_a() {
    // unlike in xsf, without the rounding error of a + b in sin(pi (a + b)) (mpmath, Wolfram)
    let ab = [
        (-74_061.790_200_612_61, 10.000_418_349_923_688),
        (-235_133.091_586_901_66, 0.077_013_497_544_615_35),
    ];
    xsref::assert_cases(
        betaln,
        5e-15,
        &[(ab[0], -99.326_169_615_310_02), (ab[1], -0.253_073_826_200_146_45)],
    );
    xsref::assert_cases(
        beta,
        5e-14,
        &[(ab[0], 7.297_811_264_583_918e-44), (ab[1], 0.776_410_560_266_429_4)],
    );
}

#[test]
fn test_beta_rounded_sum() {
    // unlike in xsf, without the rounding error of a + b, also near (or onto) a pole of
    // Gamma(a + b) (Arb)
    let cases = [
        ((-6.666_666_666_666_667, -0.333_333_333_333_333_3), 7.948_413_069_931_127e-15),
        ((-30.858_942_823_759_296, 15.858_942_823_759_29), -8.976_745_447_400_22e-24),
        ((0.183_639_517_359_248_47, -97.990_895_136_226_37), 43.051_432_964_084_93),
        ((5.000_000_000_000_004, 102.797_422_273_845_83), 1.899_573_016_458_819e-9),
    ];
    xsref::assert_cases(beta, 2e-15, &cases);
    xsref::assert_cases(betaln, 2e-15, &cases.map(|(ab, y)| (ab, y.abs().ln())));
}

#[test]
fn test_betaln_subnormal() {
    let cases = [
        ((5e-309, 1.0), 709.889_355_822_726),
        ((5e-309, 2.0), 709.889_355_822_726),
        ((5.0, 5e-309), 709.889_355_822_726),
        ((4e-309, 3.0), 710.112_499_374_040_2),
        ((5e-309, 5e-309), 710.582_503_003_286),
        ((1.0, -5e-309), 709.889_355_822_726),
        ((-5e-309, 2.0), 709.889_355_822_726),
        ((1e-320, 0.5), 736.827_240_890_973_9),
        ((3e-310, -2e-310), 712.009_619_358_926_1),
        ((5e-309, 1e300), 709.889_355_822_726),
        ((6e-309, -5.6e-309), 707.067_976_936_316_8),
    ];
    xsref::assert_cases(betaln, 1e-15, &cases);
    xsref::assert_cases(|(a, b)| xsf::betaln(b, a), 1e-15, &cases);
    xsref::assert_cases(betaln, 0.0, &[((5e-309, -5e-309), f64::NEG_INFINITY)]);
}

#[test]
fn test_beta_tiny() {
    // (a + b) / (a b), also for a subnormal a + b (mpmath)
    xsref::assert_cases(
        beta,
        1e-15,
        &[((6e-309, -5.6e-309), -1.190_476_190_476_201_6e307), ((-2e-10, 5e-11), 1.5e10)],
    );
    // Gamma(a + b) = Gamma(0) is infinite
    assert_eq!(xsf::beta(6e-309, -6e-309), 0.0);
    xsref::assert_cases(betaln, 0.0, &[((6e-309, -6e-309), f64::NEG_INFINITY)]);
    // a + b nearly cancels (mpmath)
    xsref::assert_cases(
        betaln,
        1e-15,
        &[((6e-10, -5.999_999_999_999_999e-10), -15.063_033_065_050_657)],
    );
}
