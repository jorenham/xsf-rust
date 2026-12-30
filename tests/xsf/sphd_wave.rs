use core::f64::consts::FRAC_1_SQRT_2;

xsref::tests! {
    test_prolate_segv: "prolate_segv", "d_d_d-d", |x| {
        xsref::with_int(x[0], |m| xsref::with_int(x[1], |n| xsf::prolate_segv(m, n, x[2])))
    };

    // https://github.com/scipy/xsref/issues/9
    // test_oblate_segv: "oblate_segv", "d_d_d-d", |x| {
    //     xsf::oblate_segv(x[0] as u64, x[1] as u64, x[2])
    // };

    test_prolate_aswfa_nocv: "prolate_aswfa_nocv", "d_d_d_d-d_d", |x| {
        xsf::prolate_aswfa_nocv(x[0] as u64, x[1] as u64, x[2], x[3])
    };
    test_oblate_aswfa_nocv: "oblate_aswfa_nocv", "d_d_d_d-d_d", |x| {
        xsf::oblate_aswfa_nocv(x[0] as u64, x[1] as u64, x[2], x[3])
    };
    test_prolate_radial1_nocv: "prolate_radial1_nocv", "d_d_d_d-d_d", |x| {
        xsf::prolate_radial1_nocv(x[0] as u64, x[1] as u64, x[2], x[3])
    };
    test_oblate_radial1_nocv: "oblate_radial1_nocv", "d_d_d_d-d_d", |x| {
        xsf::oblate_radial1_nocv(x[0] as u64, x[1] as u64, x[2], x[3])
    };
    test_prolate_radial2_nocv: "prolate_radial2_nocv", "d_d_d_d-d_d", |x| {
        xsf::prolate_radial2_nocv(x[0] as u64, x[1] as u64, x[2], x[3])
    };
    test_oblate_radial2_nocv: "oblate_radial2_nocv", "d_d_d_d-d_d", |x| {
        xsf::oblate_radial2_nocv(x[0] as u64, x[1] as u64, x[2], x[3])
    };
    test_prolate_aswfa: "prolate_aswfa", "d_d_d_d_d-d_d", |x| {
        xsf::prolate_aswfa(x[0] as u64, x[1] as u64, x[2], x[3], x[4])
    };
    test_oblate_aswfa: "oblate_aswfa", "d_d_d_d_d-d_d", |x| {
        xsf::oblate_aswfa(x[0] as u64, x[1] as u64, x[2], x[3], x[4])
    };
    test_prolate_radial1: "prolate_radial1", "d_d_d_d_d-d_d", |x| {
        xsf::prolate_radial1(x[0] as u64, x[1] as u64, x[2], x[3], x[4])
    };
    test_oblate_radial1: "oblate_radial1", "d_d_d_d_d-d_d", |x| {
        xsf::oblate_radial1(x[0] as u64, x[1] as u64, x[2], x[3], x[4])
    };
    test_prolate_radial2: "prolate_radial2", "d_d_d_d_d-d_d", |x| {
        xsf::prolate_radial2(x[0] as u64, x[1] as u64, x[2], x[3], x[4])
    };
    test_oblate_radial2: "oblate_radial2", "d_d_d_d_d-d_d", |x| {
        xsf::oblate_radial2(x[0] as u64, x[1] as u64, x[2], x[3], x[4])
    };
}

#[test]
fn test_aswfa_series() {
    // mpmath at 80 decimal digits, tools/accuracy/specs.py::_sw_ang.
    let pro = xsf::prolate_aswfa_nocv(6, 8, 41.44, -0.9474);
    let expected = (5.328_892_231_970_824e-6, 0.000_659_534_389_599_511);
    xsref::assert_close(pro, expected, 1e-13, -0.9474);

    let obl = xsf::oblate_aswfa(0, 6, 29.77, -496.220_703_948_457, -0.6655);
    let expected = (-179_892.893_145_001_52, 2_927_275.397_256_882_4);
    xsref::assert_close(obl, expected, 1e-13, -0.6655);

    let actual = xsf::prolate_aswfa_nocv(6, 8, 18.0, -0.985);
    let cv = xsf::prolate_segv(6, 8, 18.0);
    assert_eq!(actual, xsf::prolate_aswfa(6, 8, 18.0, cv, -0.985));
    xsref::assert_close(actual, (0.071_744_402_586_714_7, 15.396_048_653_521_955), 2e-14, -0.985);

    for ((m, n, c, x), expected) in [
        ((1, 19, 36.0, -0.02), (-3.598_603_657_323_393_3, 7.487_847_872_199_151_5)),
        ((0, 2, 40.0, 0.0), (-0.5, 0.0)),
        ((0, 19, 40.0, 0.0), (0.0, -3.523_941_040_039_062_5)),
    ] {
        let actual = xsf::oblate_aswfa_nocv(m, n, c, x);
        let cv = xsf::oblate_segv(m, n, c);
        assert_eq!(actual, xsf::oblate_aswfa(m, n, c, cv, x));
        xsref::assert_close(actual, expected, 1e-13, (m, n, c, x));
    }
}

#[test]
fn test_aswfa_ferrers() {
    // mpmath at 50 decimal digits, tools/accuracy/specs.py::_sw_ang.
    let legendre = (0.224_204_605_417_413_33, -1.052_304_935_772_343_7);
    for ((m, n, c, x), expected) in [
        ((1, 19, 36.0, -0.02), (-2.759_283_717_673_489, -73.582_071_053_218_54)),
        ((0, 20, 0.0, 0.8), legendre),
        ((0, 20, 1.0, 0.8), (0.224_062_687_472_401_5, -1.097_539_122_870_739_8)),
        ((0, 2, 40.0, 0.0), (-0.5, 0.0)),
        ((0, 19, 40.0, 0.0), (0.0, -3.523_941_040_039_062_5)),
        // Preserve the power series fallback near the endpoint.
        ((0, 2, 1.0, 0.9999), (1.021_905_767_762_266_3, 2.827_927_084_538_748)),
        // Normalization at zero cancels: match the Ferrers sum (at 1 - 1e-6 for the last case).
        ((6, 11, 50.0, 0.996), (8.777_642_244_783_144e-11, -7.720_351_680_118_353e-8)),
        ((4, 10, 49.0, -0.999), (5.944_610_324_099_797e-12, 1.291_454_834_432_882_1e-8)),
        ((1, 9, 14.1372, 0.999_999_999), (0.000_777_935_908_473_376_2, -388_967.965_432_016_2)),
    ] {
        let actual = xsf::prolate_aswfa_nocv(m, n, c, x);
        let cv = xsf::prolate_segv(m, n, c);
        assert_eq!(actual, xsf::prolate_aswfa(m, n, c, cv, x));
        xsref::assert_close(actual, expected, 1e-13, (m, n, c, x));
    }
    for ((m, n, c, x), expected) in [
        ((0, 20, 0.0, 0.8), legendre),
        ((0, 20, 1.0, 0.8), (0.224_338_560_107_774_53, -1.007_057_893_622_280_3)),
        ((6, 8, 18.0, -0.985), (35_166.405_915_561_365, 6_330_965.568_268_959)),
        // Preserve the power series fallback near the endpoint.
        ((0, 2, 1.0, 0.9999), (0.974_570_310_874_637_6, 3.161_543_446_839_097_3)),
    ] {
        let actual = xsf::oblate_aswfa_nocv(m, n, c, x);
        let cv = xsf::oblate_segv(m, n, c);
        assert_eq!(actual, xsf::oblate_aswfa(m, n, c, cv, x));
        xsref::assert_close(actual, expected, 1e-14, (m, n, c, x));
    }
}

#[test]
fn test_aswfa_normalization() {
    // mpmath at 80 decimal digits, tools/accuracy/specs.py::_sw_ang.
    let pro = xsf::prolate_aswfa(8, 14, 36.0, 524.578_724_027_922_2, 0.956);
    let expected = (102.862_721_783_598_69, -12_914.895_644_410_57);
    xsref::assert_close(pro, expected, 1e-12, 0.956);

    // The prolate series at zero cancels for this higher mode.
    let pro = xsf::prolate_aswfa(0, 12, 40.0, 913.304_718_703_774_6, 0.9);
    let expected = (0.006_364_392_970_970_003, -0.280_527_676_894_422_6);
    xsref::assert_close(pro, expected, 1e-13, 0.9);

    // The Ferrers sum also cancels at the matching point.
    let pro = xsf::prolate_aswfa_nocv(20, 32, 40.0, 0.97);
    let expected = (1.793_522_499_867_439_7e19, -6.073_120_786_994_394e21);
    xsref::assert_close(pro, expected, 2e-12, 0.97);

    // Match outside the interval cv + c^2 x^2 <= 0.
    let obl = xsf::oblate_aswfa(0, 6, 29.77, -496.220_703_948_457, -0.9);
    let expected = (371_075.446_804_731_44, -28_524_734.083_510_73);
    xsref::assert_close(obl, expected, 1e-13, -0.9);
}

#[test]
fn test_prolate_aswfa_overflow() {
    // mpmath at 65 decimal digits, tools/accuracy/specs.py::_sw_ang.
    xsref::assert_cases(
        |(m, n, c, x)| xsf::prolate_aswfa_nocv(m, n, c, x),
        2e-13,
        &[
            // Overflow in sdmn leaves every coefficient zero.
            ((116, 118, 21.1, 0.1), (1.318_193_095_553_016e226, 2.968_486_461_342_082_5e227)),
            // The Ferrers functions overflow.
            ((100, 100, 170.0, 0.97), (2.426_429_484_083_492e102, -4.305_265_656_220_674e105)),
            ((78, 262, 373.6, 0.9), (2.163_479_953_816_255_5e185, -5.626_294_892_112_475e187)),
            // S(0) times (1 - x^2)^(-m/2) overflows.
            ((134, 200, 350.0, 0.7), (1.036_300_621_908_852_6e294, -2.473_074_263_945_98e296)),
            // x^2 underflows.
            ((112, 134, 79.4, 1e-170), (-8.029_326_329_333_738e229, 5.189_851_301_865_509e63)),
            // S is odd, also where the coefficients overflow.
            ((110, 135, 0.7, 0.0), (0.0, 3.345_552_637_222_391e228)),
            ((111, 198, 0.0084, 5.3e-17), (-9.877_692_151_325_45e236, -1.863_715_500_250_085e253)),
        ],
    );
}

#[test]
fn test_prolate_aswfa_rounded_cv() {
    // mpmath at 65 decimal digits, tools/accuracy/specs.py::_sw_ang.
    xsref::assert_cases(
        |(m, n, c, cv)| xsf::prolate_aswfa(m, n, c, cv, 0.9999),
        2e-14,
        &[
            ((10, 10, 0.001, 110.0), (2.094_609_263_588_675_8e-10, -1.047_252_263_945_381_7e-5)),
            ((0, 1, 0.001, 2.0), (0.999_899_900_030_001_7, 0.999_999_700_060_018_3)),
            // A single coefficient
            ((3, 3, 0.0, 12.0), (4.242_322_493_044_559e-5, -0.636_316_554_947_105_6)),
        ],
    );
}

#[test]
fn test_prolate_aswfa_series_overflow() {
    // mpmath at 65 decimal digits, tools/accuracy/specs.py::_sw_ang.
    let actual = xsf::prolate_aswfa_nocv(90, 90, 60.0, 0.5);
    let expected = (2.704_701_410_598_781_5e157, -1.870_547_141_698_428_5e159);
    xsref::assert_close(actual, expected, 5e-13, 0.5);
}

#[test]
fn test_prolate_aswfa_slope() {
    // mpmath at 65 decimal digits, tools/accuracy/specs.py::_sw_ang. The cv and x digits place the
    // difference quotient across a former switch between the Ferrers sum and the series.
    let f = |x| xsf::prolate_aswfa(0, 14, 50.0, 1_334.606_239_496_369, x).0;
    let x = 0.730_645_259_889_193_8;
    let h = 2.0_f64.powi(-26);
    xsref::assert_close((f(x + h) - f(x - h)) / (2.0 * h), -3.580_501_709, 1e-7, x);
}

/// The recurrence for the expansion coefficients grew on past the largest one.
#[test]
fn test_oblate_aswfa_rounded_cv() {
    // mpmath Ferrers series, tools/accuracy/specs.py::_sw_ang.
    let expected = (-0.125_023_437_302_069_32, 1.499_930_356_821_485_3);
    xsref::assert_close(xsf::oblate_aswfa(0, 2, 0.03, 6.0, 0.5), expected, 1e-4, 0.5);
}

#[test]
fn test_prolate_aswfa_endpoint_slope() {
    // mpmath at 60 decimal digits, tools/accuracy/specs.py::_sw_ang. The value doesn't cancel.
    let slope = |(n, c)| xsf::prolate_aswfa_nocv(0, n, c, 1.0_f64.next_down()).1;
    let cases = [((4, 7.0), -0.040_384_120_547_753_43), ((3, 5.39), 0.003_812_009_760_796_261_5)];
    xsref::assert_cases(slope, 1e-13, &cases);
}

#[test]
fn test_aswfa_endpoint_large_n() {
    // mpmath at 50 decimal digits, tools/accuracy/specs.py::_sw_ang.
    xsref::assert_cases(
        |(m, n, c, x)| xsf::prolate_aswfa_nocv(m, n, c, x),
        1e-14,
        &[
            ((1, 147, 0.0005, 0.9999), (84.033_571_129_978_09, 151_563.714_822_728_8)),
            ((0, 115, 0.0008, -0.9999), (-0.436_301_846_414_742_85, 4_679.747_117_069_494)),
        ],
    );
    xsref::assert_cases(
        |(m, n, c, x)| xsf::oblate_aswfa_nocv(m, n, c, x),
        1e-14,
        &[
            ((1, 147, 0.0005, 0.9999), (84.033_571_129_562_58, 151_563.714_830_382_26)),
            ((0, 115, 0.0008, -0.9999), (-0.436_301_846_397_527_7, 4_679.747_117_265_214)),
        ],
    );
}

#[test]
fn test_oblate_aswfa_endpoint_slope() {
    // Reference from tools/accuracy/specs.py::_sw_ang at 75 digits.
    let f = |x| xsf::oblate_aswfa_nocv(0, 150, 20.0, x).0;
    let x = (1.0 - f64::EPSILON / 1e-14).sqrt();
    let h = 2.0_f64.powi(-26);
    xsref::assert_close((f(x + h) - f(x - h)) / (2.0 * h), 25.808_548_169, 1e-7, x);
}

#[test]
fn test_oblate_aswfa_adjacent_inputs() {
    // mpmath at 65 decimal digits, tools/accuracy/specs.py::_sw_ang.
    let x = FRAC_1_SQRT_2;
    for (x, expected) in [(x.next_down(), 23_950.510_509_767_366), (x, 23_950.510_509_768_55)] {
        xsref::assert_close(xsf::oblate_aswfa_nocv(0, 20, 50.0, x).1, expected, 2e-11, x);
    }
}

#[test]
fn test_prolate_aswfa_large_m() {
    // mpmath at 60 decimal digits, tools/accuracy/specs.py::_sw_ang.
    xsref::assert_cases(
        |(m, n, c, x)| xsf::prolate_aswfa_nocv(m, n, c, x),
        1e-13,
        &[
            ((301, 305, 0.0, 0.99998), (8.731_138_254_279_16e53, -6.570_112_323_993_277e60)),
            ((149, 153, 0.0093, -0.99981), (6.612_479_850_107_652e57, 2.592_515_093_880_18e63)),
            (
                (120, 300, 0.0, 0.999_999_999_99),
                (7.614_781_731_637_2e-286, -4.568_868_660_691_139e-273),
            ),
        ],
    );
}

#[test]
fn test_oblate_aswfa_overflow() {
    // mpmath at 65 decimal digits, tools/accuracy/specs.py::_sw_ang.
    xsref::assert_cases(
        |(m, n, c, x)| xsf::oblate_aswfa_nocv(m, n, c, x),
        3e-14,
        &[
            ((108, 109, 29.0, 0.99), (4.514_555_487_036_651e116, -2.423_452_422_203_654_4e120)),
            ((131, 132, 0.0009, 0.9), (1.541_090_056_790_873_4e215, -9.545_746_129_507_007e217)),
            ((141, 217, 0.386, 0.926), (3.451_697_718_679_204_5e300, -2.781_697_576_128_622_6e303)),
            ((134, 179, 20.0, 0.0), (0.0, 2.045_004_797_240_628e296)),
        ],
    );
}

#[test]
fn test_oblate_aswfa_slope() {
    // Straddle cv + c^2 x^2 = 0. Reference from tools/accuracy/specs.py::_sw_ang at 75 digits.
    let h = 2.0_f64.powi(-26);
    for (n, c, expected) in [(0, 50.0, 2.371_830_105e22), (20, 40.0, 43.946_450_999)] {
        let f = |x| xsf::oblate_aswfa_nocv(0, n, c, x).0;
        let x = (-xsf::oblate_segv(0, n, c)).sqrt() / c;
        xsref::assert_close((f(x + h) - f(x - h)) / (2.0 * h), expected, 1e-7, (n, c));
    }

    // mpmath at 65 decimal digits, tools/accuracy/specs.py::_sw_ang.
    let actual = xsf::oblate_aswfa_nocv(0, 0, 50.0, 0.9999);
    let expected = (1.283_159_944_572_369_6e21, 6.351_311_087_473_804_5e22);
    xsref::assert_close(actual, expected, 1e-13, 0.9999);
}

#[test]
fn test_aswfa_nonfinite() {
    // Preserve NaN propagation for nonfinite inputs.
    xsref::assert_nan(|m| xsf::prolate_aswfa(m, m, 1.0, f64::NAN, 0.1), &[0, 199, 200, 600]);
    xsref::assert_nan(|x| xsf::prolate_aswfa(0, 0, 40.0, f64::NEG_INFINITY, x), &[0.99]);
    // The steps from zero must reach x.
    let x = 1.0 - f64::EPSILON / 2.0;
    assert_eq!(xsf::prolate_aswfa(99, 99, 1.25, 1e300, x), (0.0, 0.0));
    xsref::assert_nan(
        |(cv, x)| xsf::oblate_aswfa(0, 0, 40.0, cv, x),
        &[(f64::NEG_INFINITY, 0.1), (-1_521.006_412_129_28, f64::NAN)],
    );
}

fn prolate_radial1_nocv((m, n, c, x): (u64, u64, f64, f64)) -> (f64, f64) {
    xsf::prolate_radial1_nocv(m, n, c, x)
}

fn oblate_radial1_nocv((m, n, c, x): (u64, u64, f64, f64)) -> (f64, f64) {
    xsf::oblate_radial1_nocv(m, n, c, x)
}

fn prolate_radial2_nocv((m, n, c, x): (u64, u64, f64, f64)) -> (f64, f64) {
    xsf::prolate_radial2_nocv(m, n, c, x)
}

fn oblate_radial2_nocv((m, n, c, x): (u64, u64, f64, f64)) -> (f64, f64) {
    xsf::oblate_radial2_nocv(m, n, c, x)
}

/// The recurrence for the expansion coefficients grew on past the largest one.
#[test]
fn test_prolate_radial1_rounded_cv() {
    // mpmath Bessel series, tools/accuracy/specs.py::_sw_rad.
    let expected = (1.149_880_296_904_482_8e-4, 1.799_572_984_773_175_6e-4);
    xsref::assert_close(xsf::prolate_radial1(0, 2, 0.03, 6.0, 1.5), expected, 2e-5, 1.5);
}

#[test]
fn test_prolate_radial1_near_endpoint() {
    // High-precision spherical Bessel expansions with characteristic values
    // computed from the eigenvalues of the angular recurrence.
    for ((m, n, c, x), expected) in [
        ((1, 1, 30.0, 1.1), (0.009_657_872_296_166_724, 3.253_369_651_472_87)),
        ((0, 1, 35.0, 1.0_f64.next_up()), (0.211_848_755_132_692_67, -118.823_660_936_291_19)),
        ((3, 3, 50.0, 1.0001), (0.001_228_111_989_862_462_7, 18.043_563_584_148_306)),
    ] {
        let actual = xsf::prolate_radial1_nocv(m, n, c, x);
        let cv = xsf::prolate_segv(m, n, c);
        assert_eq!(actual, xsf::prolate_radial1(m, n, c, cv, x));
        xsref::assert_close(actual, expected, 1e-12, (m, n, c, x));
    }
}

/// https://github.com/jorenham/xsf-rust/issues/4789
#[test]
fn test_prolate_radial_next_to_one() {
    // mpmath Bessel and Taylor series at the binary64 inputs.
    xsref::assert_cases(
        prolate_radial1_nocv,
        1e-13,
        &[
            ((4, 12, 5.3, 1.000_001), (3.766_516_550_276_624e-17, 7.533_082_289_113_54e-11)),
            ((9, 14, 6.0, 1.00001), (5.103_478_399_234_11e-27, 2.296_600_986_887_455_8e-21)),
            // The Bessel series cancels, but its normalization does not.
            ((0, 20, 0.63, 1.0005), (6.233_620_802_893_279e-35, 1.243_960_771_431_660_3e-32)),
            ((0, 5, 19.7, 1.16), (0.014_587_807_190_101_745, -2.106_215_311_864_721_2)),
        ],
    );
    xsref::assert_cases(
        prolate_radial2_nocv,
        1e-13,
        &[
            ((2, 2, 8.35, 1.000_026_6), (-169.820_913_047_634_03, 6_379_221.823_883_171)),
            ((3, 5, 2.0, 1.00001), (-356_635_678.911_957_9, 53_497_526_560_172.51)),
            ((12, 14, 3.5, 1.000_001_2), (-9.963_413_900_166_204e39, 4.981_713_002_723_902e46)),
        ],
    );
}

/// https://github.com/jorenham/xsf-rust/issues/4789
#[test]
fn test_aswfa_next_to_one() {
    // mpmath Legendre series at the binary64 inputs.
    xsref::assert_cases(
        |(m, n, c, x)| xsf::prolate_aswfa_nocv(m, n, c, x),
        1e-14,
        &[
            ((2, 3, 2.0, 0.999_999), (2.405_960_310_245_46e-5, -24.059_577_846_153_163)),
            ((5, 8, 4.0, 0.999_999_99), (1.119_569_994_624_859_6e-14, -2.798_924_929_434_513e-6)),
        ],
    );
    xsref::assert_cases(
        |(m, n, c, x)| xsf::oblate_aswfa_nocv(m, n, c, x),
        1e-14,
        &[((3, 5, 2.0, 0.999_999), (1.291_106_731_324_202_9e-6, -1.936_655_805_440_365_7))],
    );
}

#[test]
fn test_prolate_radial1_normalization() {
    // 105-digit mpmath Bessel series at the binary64 inputs.
    xsref::assert_cases(
        prolate_radial1_nocv,
        1e-12,
        &[
            ((1, 3, 44.96, 1.533), (-0.013_942_065_950_490_726, 0.562_384_821_740_040_9)),
            ((3, 6, 40.0, 1.01), (0.065_711_250_146_872_93, -10.489_771_081_795_467)),
            ((1, 18, 48.84, 1.49), (-0.001_706_323_005_401_581_6, 0.962_135_591_138_608_8)),
            ((1, 7, 28.0, 3.5), (0.001_347_506_902_685_836_3, -0.299_730_895_138_788_7)),
            // Near the endpoint the equatorial series can lose more digits.
            ((35, 55, 42.0, 1.005), (1.058_313_566_669_028_9e-38, 3.721_355_469_928_16e-35)),
            ((10, 20, 30.0, 1.003), (2.771_291_963_086_156_6e-9, 4.590_002_402_794_004e-6)),
        ],
    );
}

/// The sums ended at a term that is next to zero.
#[test]
fn test_prolate_radial1_vanishing_term() {
    // tools/accuracy/specs.py::_sw_rad
    xsref::assert_cases(
        prolate_radial1_nocv,
        2e-13,
        &[
            // c x is a zero of j_122
            (
                (0, 120, 45.0, 2.931_654_981_281_638_6),
                (0.008_464_464_551_448_642, -0.182_660_111_055_853_86),
            ),
            // the expansion coefficient of j_20 vanishes
            (
                (0, 6, 238.228_398_772_261_56, 1.2),
                (-0.004_099_712_584_978_957, -1.007_079_130_903_861_8),
            ),
            // that of j_3 vanishes, and c x is a zero of j_5
            (
                (0, 3, 10.052_990_960_998_248, 1.289_818_146_965_367_3),
                (0.006_817_142_353_355_526, 1.362_077_721_228_84),
            ),
        ],
    );
}

/// The sums ended at a term that is next to zero.
#[test]
fn test_oblate_radial1_vanishing_term() {
    // tools/accuracy/specs.py::_sw_rad
    xsref::assert_cases(
        oblate_radial1_nocv,
        1e-12,
        &[
            // the expansion coefficient of j_21 vanishes
            (
                (11, 13, 40.287_904_679_048_2, 1.01),
                (-0.009_355_965_232_101_257, 0.564_878_260_005_763_1),
            ),
            // that of j_2 vanishes, and c x is a zero of j_4
            (
                (0, 2, 7.911_534_093_637_72, 1.479_473_767_797_223_8),
                (-0.050_437_628_001_151_466, -0.364_587_082_087_971_8),
            ),
        ],
    );
}

#[test]
fn test_oblate_radial1_overflow() {
    // The normalization of the Bessel sum overflows, but R1 = 1.1e-32 doesn't underflow.
    assert_ne!(xsf::oblate_radial1_nocv(118, 120, 33.9, 1.2).0, 0.0);
}

/// `25 + (n - m) / 2 + c` rounds up to an integer.
#[test]
fn test_prolate_radial2_c_below_integer() {
    // tools/accuracy/specs.py::_sw_rad
    xsref::assert_cases(
        prolate_radial2_nocv,
        1e-13,
        &[(
            (0, 198, 5.0 - f64::exp2(-46.0), 50.0),
            (0.002_560_247_192_670_804_5, -0.013_611_969_637_194_733),
        )],
    );
}

#[test]
fn test_radial1_matching_coefficient_rescale() {
    // Angular eigenvector and spherical Bessel expansions at 90 decimal digits.
    xsref::assert_cases(
        prolate_radial1_nocv,
        1e-13,
        &[((2, 130, 5.0, 30.0), (0.008_643_531_359_915_08, 0.008_964_805_883_160_51))],
    );

    let (m, n, c, cv, x) = (2, 42, 5e-9, 1806.0, 3e10);
    let expected = (0.005_795_475_310_634_448, -1.732_746_487_595_648_8e-11);
    for radial in [xsf::prolate_radial1, xsf::oblate_radial1] {
        xsref::assert_close(radial(m, n, c, cv, x), expected, 1e-13, (m, n, c, cv, x));
    }
}

#[test]
fn test_prolate_radial1_large_argument() {
    xsref::assert_cases(
        prolate_radial1_nocv,
        1e-13,
        &[
            ((0, 0, 7.1, 100_000_000.3), (-5.654_831_079_956_618e-10, 9.158_620_860_289_698e-9)),
            ((0, 1, 7.1, 100_000_000.3), (-1.289_946_604_438_861_8e-9, -4.014_929_969_738_86e-9)),
        ],
    );
}

/// https://github.com/jorenham/xsf-rust/issues/4452
#[test]
fn test_radial_large_phase() {
    // Arb spherical Bessel series at the binary64 inputs.
    xsref::assert_cases(
        prolate_radial1_nocv,
        1e-12,
        &[
            ((0, 0, 9.5, 383.1), (0.000_273_494_523_374_698_4, 0.000_250_241_121_529_876_95)),
            ((1, 3, 24.18, 79.0), (0.000_523_501_258_472_933_8, -0.000_127_497_987_039_921_86)),
        ],
    );
    let expected = (0.000_119_669_682_405_314_1, -4.077_056_756_009_355e-5);
    xsref::assert_cases(oblate_radial1_nocv, 1e-12, &[((4, 8, 2.01, 4099.0), expected)]);
    let expected = (-0.000_136_799_562_372_033_45, -2.188_917_669_961_911_6e-5);
    xsref::assert_cases(prolate_radial2_nocv, 1e-12, &[((3, 4, 2.083, 3499.0), expected)]);

    // Rounding c * x to binary64 moves it across a zero of the derivative (#1951).
    let input = (16, 21, 1e-90, 3.848_390_715_546_261e93);
    let derivative = prolate_radial1_nocv(input).1;
    xsref::assert_close(derivative, -1.727_131_421_602_919e-107, 1e-3, input);
}

/// https://github.com/jorenham/xsf-rust/issues/4418
#[test]
fn test_radial1_bessel_overflow() {
    // 50-digit mpmath Bessel series at the binary64 inputs.
    xsref::assert_cases(
        prolate_radial1_nocv,
        1e-12,
        &[
            ((0, 0, 12.19, 398.9), (-1.175_639_036_049_632_3e-4, 2.057_179_768_375_298e-3)),
            ((2, 15, 15.21, 373.9), (1.289_473_138_748_312_6e-4, -1.818_699_351_872_034_8e-3)),
        ],
    );
    xsref::assert_cases(
        oblate_radial1_nocv,
        1e-12,
        &[
            ((1, 4, 5.0, 2000.0), (-3.072_180_836_025_26e-5, -4.758_041_065_516_989_7e-4)),
            ((3, 8, 12.5, 400.0), (-1.970_532_465_457_864e-4, 4.280_388_371_055_483_4e-4)),
        ],
    );
}

#[test]
fn test_prolate_radial1_near_stationary_point() {
    let (r, dr) = xsf::prolate_radial1_nocv(3, 3, 50.0, 10.038_989_929_290_016);
    assert!((r - -0.001_997_316_996_806_716_4).abs() <= 2e-15, "{r}");
    assert!((dr - 1.162_831_941_014_855e-15).abs() <= 2e-13, "{dr}");
}

/// https://github.com/jorenham/xsf-rust/issues/4793
#[test]
fn test_prolate_aswfa_large_c() {
    // mpmath Legendre series at 60 digits, tools/accuracy/specs.py::_sw_ang.
    xsref::assert_cases(
        |(m, n, c, x)| xsf::prolate_aswfa_nocv(m, n, c, x),
        2e-13,
        &[
            ((2, 7, 200.0, 0.3), (0.258_840_505_635_846_45, -11.094_026_591_200_426)),
            ((3, 20, 300.0, -0.995), (-5.787_079_655_691_839e-94, -1.606_837_165_729_212_6e-90)),
            ((0, 20, 1000.0, 0.3), (4.668_018_976_927_248e-8, -1.098_644_360_896_474_9e-5)),
            // The value underflows.
            ((0, 0, 1000.0, 0.999), (0.0, -0.0)),
        ],
    );
}

/// https://github.com/jorenham/xsf-rust/issues/4793
#[test]
fn test_prolate_radial1_large_c() {
    // mpmath Bessel series at 130 digits, tools/accuracy/specs.py::_sw_rad.
    xsref::assert_cases(
        prolate_radial1_nocv,
        2e-12,
        &[
            ((0, 0, 150.0, 1.7), (-0.003_178_825_712_500_198_6, 0.556_133_569_844_84)),
            ((4, 9, 1000.0, 1.01), (-0.001_196_460_232_773_056_1, -16.719_309_179_525_09)),
            // The normalization loses all digits.
            ((17, 191, 12.4, 1.001), (5.077_445_067_108_149e-264, 4.804_653_958_238_752e-260)),
            // The terms underflow.
            ((0, 118, 0.3, 20.0), (2.987_236_612_049_724e-140, 1.762_416_213_738_715_3e-139)),
        ],
    );
}

/// https://github.com/jorenham/xsf-rust/issues/4793
#[test]
fn test_prolate_radial2_large_c() {
    // mpmath Bessel and Taylor series at 130 digits, tools/accuracy/specs.py::_sw_rad.
    xsref::assert_cases(
        prolate_radial2_nocv,
        2e-12,
        &[
            ((4, 9, 1000.0, 1.01), (0.002_364_908_977_980_143, -8.534_842_293_205_337)),
            // The backward recurrence of the coefficients is unstable.
            ((80, 116, 78.0, 1.001), (-2.995_644_277_696_953e113, 1.199_367_786_443_295e118)),
            // The Legendre sums cancel.
            ((41, 189, 16.9, 2.02), (-2.408_762_085_761_013_5e120, 2.590_763_920_121_721_4e122)),
            // The scale of the coefficients overflows.
            ((100, 190, 200.0, 1.4), (-0.006_170_216_647_914_001, 0.052_615_935_391_003_41)),
        ],
    );
}

#[test]
fn test_prolate_radial2_overflow() {
    // R2 = -4.0e311 (tools/accuracy/specs.py::_sw_rad), not 0.
    xsref::assert_nan(prolate_radial2_nocv, &[(150, 150, 200.0, 1.000_01)]);
}

#[test]
fn test_prolate_c_limit() {
    xsref::assert_nan(|x| xsf::prolate_aswfa_nocv(0, 0, 1100.0, x), &[0.5]);
    xsref::assert_nan(prolate_radial1_nocv, &[(0, 0, 1100.0, 1.5), (1100, 1100, 1.0, 1.5)]);
    xsref::assert_nan(prolate_radial2_nocv, &[(0, 0, 1100.0, 1.5), (1100, 1100, 1.0, 1.5)]);
}

/// https://github.com/jorenham/xsf-rust/issues/4793
#[test]
fn test_oblate_aswfa_large_c() {
    // mpmath Legendre series at 530 digits, tools/accuracy/specs.py::_sw_ang.
    xsref::assert_cases(
        |(m, n, c, x)| xsf::oblate_aswfa_nocv(m, n, c, x),
        2e-13,
        &[
            ((0, 0, 200.0, 0.3), (4.389_782_614_288_522_5e25, 8.745_732_272_062_192e27)),
            // The power series cancels.
            ((2, 116, 700.0, 0.999), (1.726_000_773_549_437_2e185, 5.386_913_684_239_259e189)),
            // The function grows from zero for a positive cv.
            ((106, 106, 163.0, -0.127), (2.702_697_048_141_946_6e203, -1.455_361_181_074_051e205)),
            // The backward recurrence of the coefficients is unstable.
            ((40, 41, 80.8, -0.983), (-4.886_676_162_758_066e51, -5.406_379_095_873_544e54)),
            // The power series of an odd function cancels.
            ((1, 22, 200.0, 0.9), (1.057_841_494_055_117_5e62, 8.740_170_705_660_706e62)),
            // The scale against overflow must not make the even slope or odd value underflow.
            ((0, 0, 200.0, 1e-120), (1.0, 3.960_100_125_629_532_3e-116)),
            ((0, 1, 200.0, 1e-120), (1e-120, 1.0)),
        ],
    );
    // The true values are 7.6e346 and 7.6e349.
    let overflow = xsf::oblate_aswfa_nocv(0, 0, 1000.0, 0.8);
    assert_eq!(overflow, (f64::INFINITY, f64::INFINITY));
}

#[test]
fn test_oblate_aswfa_prefactor_underflow() {
    // (1 - x^2)^(m/2) is about 1e-520; mpmath Legendre series, tools/accuracy/specs.py::_sw_ang.
    let actual = xsf::oblate_aswfa_nocv(85, 253, 17.6, 0.999_999_999_999_7);
    let expected = (6.617_500_569_716_146_5e-267, -9.375_346_830_070_26e-253);
    xsref::assert_close(actual, expected, 1e-13, 253);
    // S is scaled by 2^-699 until it is multiplied by the prefactor.
    let actual = xsf::oblate_aswfa_nocv(75, 75, 800.0, 1.0 - f64::EPSILON / 2.0);
    xsref::assert_close(
        actual,
        (1.051_554_110_272_124_1e-132, -3.551_834_024_386_080_3e-115),
        1e-13,
        800,
    );
}

#[test]
fn test_aswfa_negative_c() {
    // The angular functions only depend on c^2 (DLMF 30.2.1).
    for f in [xsf::prolate_aswfa_nocv, xsf::oblate_aswfa_nocv] {
        assert_eq!(f(2, 5, -20.0, 0.3), f(2, 5, 20.0, 0.3));
    }
    let actual = xsf::oblate_aswfa_nocv(2, 5, -20.0, 0.3);
    xsref::assert_close(actual, (-146.122_295_257_588, -2_119.353_926_367_55), 1e-13, -20.0);
}

#[test]
fn test_oblate_aswfa_c_limit() {
    xsref::assert_nan(|x| xsf::oblate_aswfa_nocv(0, 0, 1100.0, x), &[0.5]);
}

/// https://github.com/jorenham/xsf-rust/issues/4793
#[test]
fn test_oblate_radial1_large_c() {
    // mpmath Bessel series at 530 digits, tools/accuracy/specs.py::_sw_rad.
    xsref::assert_cases(
        oblate_radial1_nocv,
        2e-13,
        &[
            ((0, 0, 300.0, 1.5), (-0.001_800_677_315_668_992, -0.126_271_758_117_578_88)),
            // The weights of the Bessel functions overflow.
            ((125, 200, 900.0, 0.5), (8.705_906_063_256_376e-4, -0.493_939_663_571_592_6)),
            // The Bessel sums cancel.
            ((20, 20, 83.5, 0.0085), (0.011_958_745_158_820_335, -0.436_867_685_921_307_4)),
            ((19, 20, 74.6, 0.111), (-0.003_584_130_341_765_577_3, 0.828_566_056_347_750_9)),
            // The Bessel sequence ends shortly after the leading term.
            ((67, 67, 62.0, 0.002), (0.003_224_952_673_796_899_5, 1.851_224_604_933_435_6e-4)),
            // The limit for x -> 0
            ((0, 0, 300.0, 0.0), (0.003_338_912_176_986_844_4, 0.0)),
            ((0, 1, 300.0, 0.0), (0.0, 0.998_329_143_338_371_5)),
        ],
    );
}

/// https://github.com/jorenham/xsf-rust/issues/4793
#[test]
fn test_oblate_radial2_c_above_100() {
    // mpmath Bessel and Taylor series at 530 digits, tools/accuracy/specs.py::_sw_rad.
    xsref::assert_cases(
        oblate_radial2_nocv,
        2e-13,
        &[
            ((0, 0, 170.0, 0.5), (0.001_497_109_613_062_487_2, -0.856_208_650_636_129_4)),
            ((0, 0, 300.0, 2.0), (0.001_362_345_182_199_639_8, -0.182_343_610_947_839_77)),
            ((125, 200, 900.0, 0.5), (6.701_080_729_212_009e-4, 0.640_824_664_015_391_5)),
            // R2 grows by about e^40 per Taylor step.
            ((162, 350, 100.0, 0.02), (-3.894_556_610_305_270_7e228, 1.185_446_190_552_963_6e231)),
        ],
    );
}

/// R1 almost underflows, at zero or at x.
#[test]
fn test_oblate_radial1_extreme() {
    // mpmath Bessel series, tools/accuracy/specs.py::_sw_rad.
    xsref::assert_cases(
        oblate_radial1_nocv,
        2e-13,
        &[
            ((126, 127, 0.44, 1.01), (1.398_227_928_432_634e-279, 8.946_731_915_020_377e-278)),
            ((80, 99, 0.0133, 4.32), (1.893_144_285_143_173e-309, 4.156_114_387_622_009_4e-308)),
            // R1 underflows at zero, but not at x.
            ((193, 193, 3.0, 1.0), (9.842_697_173_904_784e-298, 9.495_925_272_896_09e-296)),
            ((193, 194, 3.2, 0.99), (7.820_311_526_972_76e-295, 7.623_184_679_707_972e-293)),
            // The factors of its limit at zero underflow.
            ((811, 818, 284.0, 0.0), (0.0, 3.513_851_335_249_731e-289)),
            // It grows by more than the f64 range.
            ((313, 318, 9.36, 2.95), (1.061_552_309_749_207_3e-291, 1.023_915_873_761_030_2e-289)),
            ((697, 707, 397.0, 1.99), (-0.000_525_196_981_654_794, 0.309_417_590_172_093_86)),
        ],
    );
    // The Bessel sum loses all digits, and R1 can't be continued from zero.
    xsref::assert_nan(oblate_radial1_nocv, &[(798, 809, 295.0, 2.8)]);
}

#[test]
fn test_radial_negative_c() {
    // j_n(-z) = (-1)^n j_n(z) and y_n(-z) = (-1)^(n+1) y_n(z) (DLMF 30.11.6).
    let r1 = (-0.006_791_704_779_821_126, -0.027_534_775_250_443_864);
    let r2 = (-4.771_526_422_256_782, 19.918_969_303_585_46);
    xsref::assert_close(xsf::oblate_radial1_nocv(2, 5, -3.0, 0.5), r1, 1e-13, -3.0);
    xsref::assert_close(xsf::oblate_radial2_nocv(2, 5, -3.0, 0.5), r2, 1e-13, -3.0);
    let r1 = (-0.046_514_198_558_392_25, -0.161_593_271_833_797_13);
    let r2 = (-0.803_619_938_966_433_8, 2.941_189_908_850_339_5);
    xsref::assert_close(xsf::prolate_radial1_nocv(2, 5, -3.0, 1.5), r1, 1e-13, -3.0);
    xsref::assert_close(xsf::prolate_radial2_nocv(2, 5, -3.0, 1.5), r2, 1e-13, -3.0);
    assert_eq!(xsf::oblate_radial1_nocv(2, 4, -3.0, 0.5), xsf::oblate_radial1_nocv(2, 4, 3.0, 0.5));
}

#[test]
fn test_oblate_radial_c_limit() {
    xsref::assert_nan(oblate_radial1_nocv, &[(0, 0, 1100.0, 1.5), (1100, 1100, 1.0, 1.5)]);
    xsref::assert_nan(oblate_radial2_nocv, &[(0, 0, 1100.0, 1.5), (1100, 1100, 1.0, 1.5)]);
}

/// The Bessel sums only keep their digits for a more accurate eigenvalue.
#[test]
fn test_oblate_radial1_rounded_cv() {
    // mpmath Bessel series, tools/accuracy/specs.py::_sw_rad.
    xsref::assert_cases(
        |(m, n, c, cv, x)| xsf::oblate_radial1(m, n, c, cv, x),
        1e-13,
        &[
            ((4, 4, 183.9, -31_985.2, 0.1), (0.003_149_154_600_829_073, 0.803_323_867_536_469_7)),
            (
                (24, 28, 187.0, -24_261.6, 1.1),
                (0.002_432_704_284_711_746_6, 0.490_450_791_655_255_7),
            ),
            // A meaningless eigenvalue is replaced.
            ((0, 9, 2.6, 1e300, 47.0), (0.008_179_483_345_235_734, -0.001_450_637_982_205_505_1)),
            ((51, 154, 59.0, 1e300, 0.0), (0.0, 1.363_386_674_601_048e-87)),
        ],
    );
}

#[test]
fn test_prolate_radial1_underflow() {
    // About (c x)^134 / 269!! (DLMF 10.52.1).
    assert_eq!(prolate_radial1_nocv((2, 134, 0.005, 23.5)), (0.0, 0.0));
}

#[test]
fn test_oblate_radial1_infinite_cv() {
    let actual = xsf::oblate_radial1(0, 0, 3.0, f64::INFINITY, 0.5);
    assert!(actual.0.is_nan() && actual.1.is_nan(), "{actual:?}");
}

/// https://github.com/jorenham/xsf-rust/issues/4094
#[test]
fn test_oblate_radial_zero_normalization() {
    // 105-digit mpmath Bessel series and ODE references at the binary64 inputs.
    for ((m, n, c, x), r1, r2) in [
        (
            (1, 1, 47.1, 0.4),
            (0.014_304_661_347_288_76, 0.634_564_135_965_204_1),
            (-0.014_101_832_999_013_105, 0.653_942_986_552_342_4),
        ),
        (
            (0, 0, 48.0, 0.04),
            (-0.006_393_948_960_434_608, -0.941_618_783_691_049_7),
            (0.020_043_903_438_843_064, -0.301_275_046_696_826_4),
        ),
        // Near a zero of y_12(c x), one small term makes the Y series appear to converge.
        (
            (0, 0, 48.0, 1.047_439_177_674_111_7),
            (0.010_049_460_428_400_141, 0.488_914_460_719_000_4),
            (-0.010_394_539_695_568_68, 0.482_829_548_854_440_57),
        ),
        (
            (0, 2, 45.5, 2.0),
            (0.009_426_163_520_559_793, 0.131_124_243_660_124_98),
            (-0.003_004_989_094_036_675, 0.424_518_147_251_944_8),
        ),
    ] {
        let cv = xsf::oblate_segv(m, n, c);
        let first = xsf::oblate_radial1_nocv(m, n, c, x);
        let second = xsf::oblate_radial2_nocv(m, n, c, x);
        assert_eq!(first, xsf::oblate_radial1(m, n, c, cv, x));
        assert_eq!(second, xsf::oblate_radial2(m, n, c, cv, x));
        xsref::assert_close(first, r1, 1e-13, (m, n, c, x));
        xsref::assert_close(second, r2, 1e-13, (m, n, c, x));
    }

    // Near zero the leading Bessel derivative cancels the derivative of the prefactor.
    for (input, r1) in [
        ((1, 1, 47.1, 1e-17), (0.021_702_480_178_202_442, -4.412_183_536_203_919e-16)),
        ((19, 19, 10.0, 1e-10), (9.209_726_093_075_883e-6, 1.511_328_655_785_819e-14)),
        ((8, 8, 6.0, 0.0234), (0.019_220_872_376_825_654, 0.002_658_243_446_500_41)),
    ] {
        xsref::assert_close(oblate_radial1_nocv(input), r1, 1e-13, input);
    }

    // S(0) is exponentially small.
    let expected = (0.018_020_259_804_063_536, 0.0);
    xsref::assert_close(xsf::oblate_radial1_nocv(0, 0, 56.0, 0.0), expected, 1e-13, 56.0);

    // n - m is odd.
    let expected = (0.0, 0.737_008_337_319_577);
    xsref::assert_close(oblate_radial1_nocv((0, 1, 3.0, 0.0)), expected, 1e-13, 3.0);

    // The factors in the normalization overflow after its sum converges.
    let expected = (1.443_573_494_590_001e-117, 0.0);
    xsref::assert_close(oblate_radial1_nocv((117, 133, 17.0, 0.0)), expected, 1e-13, 17.0);

    // R2 can continue to zero.
    let input = (0, 0, 48.0, 0.0);
    let r2 = (-5.105_132_586_215_192e-41, 0.989_414_631_865_916_7);
    xsref::assert_close_atol(oblate_radial2_nocv(input), r2, 1e-13, 1e-16, input);
}

#[test]
fn test_oblate_radial2_wronskian() {
    // `R1 R2' - R1' R2 = 1 / (c (x^2 + 1))`
    for (m, n, c, x) in [
        (0, 0, 1.0, 0.0),
        (0, 0, 1.0, 0.5),
        (1, 1, 1.0, 0.0),
        (0, 1, 1.0, 0.5),
        (1, 1, 1.0, 0.5),
        (1, 2, 1.0, 0.5),
        (2, 3, 2.0, 0.2),
        (3, 6, 0.7, 0.05),
        (5, 8, 3.0, 0.4),
    ] {
        let (r1f, r1d) = xsf::oblate_radial1_nocv(m, n, c, x);
        let (r2f, r2d) = xsf::oblate_radial2_nocv(m, n, c, x);
        let w = (r1f * r2d - r1d * r2f) * c * (x * x + 1.0);
        assert!((w - 1.0).abs() < 1e-13, "{m} {n} {c} {x}: {w}");

        let cv = xsf::oblate_segv(m, n, c);
        assert_eq!(xsf::oblate_radial2(m, n, c, cv, x), (r2f, r2d));
    }
}

#[test]
fn test_prolate_segv_c0_large_n() {
    // `n (n + 1)`, without `int` overflow
    assert_eq!(xsf::prolate_segv(46341, 46341, 0.0), 46341.0 * 46342.0);
}

/// https://github.com/jorenham/xsf-rust/issues/1728
#[test]
fn test_segv_negative_c() {
    // the characteristic values only depend on c^2 (DLMF 30.3)
    assert_eq!(xsf::prolate_segv(1, 1, -10.0), xsf::prolate_segv(1, 1, 10.0));
    let cv = xsf::prolate_segv(1, 10, -10.0);
    xsref::assert_close(cv, 162.366_878_550_363_08, 1e-14, (1, 10, -10.0));
    assert_eq!(xsf::oblate_segv(1, 10, -10.0), xsf::oblate_segv(1, 10, 10.0));
    assert_eq!(xsf::prolate_segv_seq(1, 10, -10.0), xsf::prolate_segv_seq(1, 10, 10.0));
}

/// https://github.com/jorenham/xsf-rust/issues/4799
#[test]
fn test_prolate_segv_rounding() {
    // the recurrence of DLMF 30.8.3 at 250 bits
    for ((m, n, c), expected) in [
        ((0, 0, 1e-11), 3.333_333_333_333_333e-23),
        ((2, 7, 9.0), 94.733_660_208_782_11),
        ((3, 9, 200.0), 2_587.370_634_743_888),
        ((1, 199, 1000.0), 376_175.843_296_127_04),
    ] {
        xsref::assert_close(xsf::prolate_segv(m, n, c), expected, 3e-16, (m, n, c));
    }
}

/// https://github.com/jorenham/xsf-rust/issues/4799
#[test]
fn test_oblate_segv_rounding() {
    // the recurrence of DLMF 30.8.3 at 250 bits
    for ((m, n, c), expected) in [
        ((0, 0, 1e-11), -3.333_333_333_333_333e-23),
        // small next to c^2
        ((0, 1, 1.6), 0.420_184_924_790_914_2),
        ((0, 3, 4.7), 1.464_196_729_080_748_7),
        // next to where the bisection splits
        ((0, 2, 7.0), -13.021_451_097_672_678),
        // a correction leaves the bracket
        ((3, 9, 12.3), 28.201_078_116_694_88),
        // the next eigenvalue is at an end of the bracket
        ((9, 16, 40.196_174_457_096_03), -429.284_730_858_737_93),
        ((3, 9, 26.709_167_702_846_507), -230.998_123_167_715_87),
        ((1, 8, 30.0), -454.604_076_867_583_05),
        ((1, 199, 1000.0), -621_150.629_890_034_6),
    ] {
        xsref::assert_close(xsf::oblate_segv(m, n, c), expected, 3e-16, (m, n, c));
    }
}

/// https://github.com/jorenham/xsf-rust/issues/4799
#[test]
fn test_segv_seq_equals_segv() {
    for (m, n, c) in [(0, 9, 3.0), (2, 40, 77.0)] {
        let each = |f: fn(u64, u64, f64) -> f64| (m..=n).map(|k| f(m, k, c)).collect::<Vec<_>>();
        assert_eq!(xsf::prolate_segv_seq(m, n, c), each(xsf::prolate_segv));
        assert_eq!(xsf::oblate_segv_seq(m, n, c), each(xsf::oblate_segv));
    }
}

/// The sum that normalizes at zero cancels completely, for the exactly rounded cv.
#[test]
fn test_oblate_aswfa_cancelled_norm() {
    // mpmath at 60 decimal digits, tools/accuracy/specs.py::_sw_ang.
    for ((m, n, c, x), expected) in [
        ((0, 0, 43.0, 0.99), (7.681_329_283_111_2e17, 3.264_140_953_560_898_4e19)),
        ((1, 2, 47.9, 0.99), (4.530_806_973_263_306e17, -1.295_454_630_590_313_7e18)),
    ] {
        xsref::assert_close(xsf::oblate_aswfa_nocv(m, n, c, x), expected, 1e-13, (m, n, c, x));
    }
}

type Case = (u64, u64, f64, &'static [f64], &'static [f64]);

/// Compares with `scipy.special.{pro,obl}_cv_seq` (SciPy 1.18.1)
#[test]
fn test_segv_seq_scipy() {
    #[rustfmt::skip]
    let cases: [Case; 4] = [
        (0, 5, 1.0,
            &[0.319_000_055_146_892_84, 2.593_084_579_977_15, 6.533_471_800_523_812,
              12.514_462_145_094_072, 20.508_274_362_570_884, 30.505_404_625_322_107],
            &[-0.348_602_399_470_268_2, 1.393_206_310_448_417, 5.486_800_053_818_691,
              11.492_120_902_297_92, 19.495_276_746_591_117, 29.496_855_283_297_478]),
        (2, 6, 3.5,
            &[7.513_152_060_394_042_5, 15.770_798_673_512_214, 24.854_790_768_938_39,
              35.358_649_669_244_656, 47.612_636_237_010_71],
            &[3.877_796_220_360_97, 7.558_328_003_098_823, 15.107_696_662_176_464,
              24.716_458_501_131_573, 36.490_828_227_858_87]),
        (1, 3, 50.0,
            &[50.256_464_865_030_09, 149.262_155_810_652_98, 247.245_314_587_757_38],
            &[-2_302.020_626_337_337_5, -2_302.020_626_337_342, -2_108.169_051_280_062_4]),
        (0, 3, 0.0, &[0.0, 2.0, 6.0, 12.0], &[0.0, 2.0, 6.0, 12.0]),
    ];
    for (m, n, c, pro, obl) in cases {
        for (name, got, want, last) in [
            ("pro", xsf::prolate_segv_seq(m, n, c), pro, xsf::prolate_segv(m, n, c)),
            ("obl", xsf::oblate_segv_seq(m, n, c), obl, xsf::oblate_segv(m, n, c)),
        ] {
            assert_eq!(got.len(), want.len());
            assert_eq!(got.last(), Some(&last));
            for (i, (g, w)) in got.iter().zip(want).enumerate() {
                let tol = 1e-12 * w.abs().max(1e-3);
                assert!((g - w).abs() <= tol, "{name} {m} {n} {c} [{i}]: {g} vs {w}");
            }
        }
    }
}

#[test]
fn test_segv_seq_longest() {
    // `n - m = 199` is the largest difference accepted by SciPy
    for (kd, seq, want) in [
        (
            1,
            xsf::prolate_segv_seq(0, 199, 1.0),
            [0.319_000_055_146_892_56, 10_100.500_015_471_911, 39_800.500_003_925_874],
        ),
        (
            -1,
            xsf::oblate_segv_seq(0, 199, 1.0),
            [-0.348_602_399_470_269_7, 10_099.499_990_717_593, 39_799.499_997_644_336],
        ),
    ] {
        assert_eq!(seq.len(), 200);
        xsref::assert_close([seq[0], seq[100], seq[199]], want, 1e-12, kd);
    }
}

#[test]
fn test_segv_limits() {
    // m and n round to the same f64
    let seq = xsf::prolate_segv_seq(1 << 53, (1 << 53) + 1, 0.0);
    assert!(seq.len() == 2 && seq.iter().all(|x| x.is_nan()));
    assert!(xsf::oblate_segv_seq(1, 3, 1e20).iter().all(|x| x.is_nan()));

    // Binary128 eigenvalues of the angular tridiagonal matrix.
    for ((m, n, c), expected) in [
        ((0, 30, 300.0), [17_821.565_864_361_286, -71_894.305_367_035_9]),
        ((20, 90, 1000.0), [138_899.914_264_678_34, -822_036.119_794_491]),
    ] {
        let actual = [xsf::prolate_segv(m, n, c), xsf::oblate_segv(m, n, c)];
        xsref::assert_close(actual, expected, 1e-13, (m, n, c));
    }
}

#[test]
#[should_panic(expected = "n - m must be in 0..=199")]
fn test_segv_seq_too_long() {
    let _ = xsf::prolate_segv_seq(0, 200, 1.0);
}

#[test]
#[should_panic(expected = "n - m must be in 0..=199")]
fn test_segv_seq_n_lt_m() {
    let _ = xsf::oblate_segv_seq(3, 1, 1.0);
}

#[test]
fn test_prolate_radial2_even_m() {
    // (m, n, c, x) and the value, from the 50-digit reference of tools/accuracy
    xsref::assert_cases(
        |x| prolate_radial2_nocv(x).0,
        1e-11,
        &[
            ((2, 2, 6.221_945_950_927_403, 1.030_435_083_556_604_3), -0.496_941_465_039_367_9),
            ((4, 4, 7.528_671_585_349_071_5, 1.187_896_200_379_608_5), -0.136_632_067_090_712_2),
        ],
    );
    // The value and derivative below x = 1.0001, from the same reference
    xsref::assert_cases(
        prolate_radial2_nocv,
        1e-12,
        &[
            ((0, 1, 1.0, 1.000_05), (-14.200_352_996_332_608, 31_827.897_989_514_153)),
            ((2, 3, 1.0, 1.000_05), (-267_298.905_853_232_4, 5_347_356_229.206_717)),
        ],
    );
}

#[test]
fn test_prolate_radial2_odd_m() {
    // (m, n, c, x) and the value and derivative, from the 50-digit reference of tools/accuracy
    xsref::assert_cases(
        prolate_radial2_nocv,
        1e-11,
        &[
            (
                (3, 3, 2.401_625_034_635_083_4, 1.506_863_321_817_658_6),
                (-0.543_740_693_117_230_4, 1.385_795_725_321_838_7),
            ),
            (
                (1, 1, 5.009_278_793_547_867, 1.009_342_526_580_865_8),
                (-0.692_220_356_888_025_6, 32.306_419_060_327_784),
            ),
        ],
    );
    // Below x = 1.0001, from the same reference
    xsref::assert_cases(
        prolate_radial2_nocv,
        1e-12,
        &[((1, 2, 1.0, 1.000_05), (-772.180_952_311_928_2, 7_738_014.208_253_196))],
    );
}

#[test]
fn test_prolate_radial2_inward() {
    // mpmath at 50 digits from tools/accuracy, at the exact binary64 inputs.
    for ((m, n, c, x), expected) in [
        ((16, 16, 48.0, 1.004), (-582_399.414_423_882_3, 1_122_499_265.867_732_3)),
        ((0, 3, 50.0, 1.1), (0.028_604_251_211_271_27, -0.648_543_941_799_065_2)),
        ((1, 20, 40.0, 1.03), (0.068_651_214_300_480_55, -2.774_099_108_510_908)),
        ((20, 20, 10.0, 1.39), (-1_669.343_547_627_545_6, 44_606.766_601_482_07)),
        ((19, 20, 8.0, 1.01), (-5.154_117_931_887_218_5e20, 4.923_176_185_208_833_4e23)),
        ((19, 20, 8.0, 2.0), (-3.984_681_237_121_669_6, 38.776_870_701_652_85)),
        ((12, 12, 7.3, 1.8), (-0.208_764_732_906_247_03, 0.857_685_799_263_056_3)),
        ((0, 0, 8.0, 1.1), (0.090_303_664_971_615_97, -3.137_791_826_925_589)),
        ((0, 0, 9.0, 1.4), (0.093_421_908_313_552_86, 0.181_640_925_076_747_37)),
        ((0, 15, 36.0, 1.152), (-0.040_380_565_299_338_3, -0.471_718_616_840_193_2)),
        ((3, 10, 24.0, 1.256), (0.048_306_894_657_299_14, -0.131_012_382_959_394_24)),
        (
            (35, 35, 50.0, 1.0_f64.next_up()),
            (-1.277_134_734_890_078e257, 1.006_548_115_326_752_3e274),
        ),
        (
            (39, 39, 50.0, 1.0_f64.next_up()),
            (-3.033_216_368_251_855e288, 2.663_776_460_629_662_5e305),
        ),
    ] {
        let actual = xsf::prolate_radial2_nocv(m, n, c, x);
        let cv = xsf::prolate_segv(m, n, c);
        assert_eq!(actual, xsf::prolate_radial2(m, n, c, cv, x));
        xsref::assert_close(actual, expected, 1e-12, (m, n, c, x));
    }
}

#[test]
fn test_prolate_radial2_normalization() {
    // 105-digit mpmath Bessel series and ODE references at the binary64 inputs.
    xsref::assert_cases(
        prolate_radial2_nocv,
        1e-13,
        &[
            ((1, 1, 46.0, 10.0), (0.001_744_439_225_659_408_7, -0.060_574_311_776_427_1)),
            ((1, 3, 45.0, 2.0), (-0.007_739_067_049_988_678, -0.466_925_002_720_589_34)),
            ((1, 4, 43.0, 1.9), (0.008_581_984_014_605_963, 0.504_901_704_176_600_5)),
            ((1, 7, 28.0, 3.5), (0.010_431_932_507_144_033, 0.035_495_704_039_904_68)),
            ((1, 5, 22.5, 1.27), (-0.018_560_565_370_227_607, 1.429_317_445_864_791_7)),
            ((37, 77, 39.7, 147.0), (0.000_116_514_660_149_025_76, -0.004_989_021_506_203_978)),
        ],
    );

    // Preserve the converged Y pair after seed rejection. Both Wronskian residuals are NaN.
    xsref::assert_cases(
        prolate_radial2_nocv,
        1e-8,
        &[((1, 1, 22.0, 4e6), (5.647_989_196_786_534e-10, -2.496_910_193_134_667e-7))],
    );
}

#[test]
fn test_prolate_radial2_wronskian() {
    // `R1 R2' - R1' R2 = 1 / (c (x^2 - 1))`
    for (m, n, c, x) in [(1, 1, 1.0, 1.1), (1, 1, 10.0, 1.1), (1, 2, 5.0, 1.5)] {
        let (r1f, r1d) = xsf::prolate_radial1_nocv(m, n, c, x);
        let (r2f, r2d) = xsf::prolate_radial2_nocv(m, n, c, x);
        let w = (r1f * r2d - r1d * r2f) * c * (x * x - 1.0);
        assert!((w - 1.0).abs() < 1e-12, "{m} {n} {c} {x}: {w}");
    }
}

#[test]
fn test_oblate_radial2_odd_n_minus_m() {
    // (m, n, c, x) and the value and derivative, from the 50-digit reference of tools/accuracy
    xsref::assert_cases(
        oblate_radial2_nocv,
        1e-11,
        &[
            (
                (8, 17, 1.545_663_700_838_435_5, 2.760_593_070_143_822_4),
                (-19_665_978.748_180_08, 114_998_621.855_394_93),
            ),
            (
                (9, 20, 8.055_171_388_779_955, 2.112_503_147_792_345),
                (-0.187_611_440_287_595_83, 0.645_979_798_679_98),
            ),
        ],
    );
}

#[test]
fn test_prolate_radial1_tiny_c_derivative() {
    xsref::assert_cases(
        |x| prolate_radial1_nocv(x).1,
        1e-12,
        &[((16, 21, 1e-300, 1.302_378_006_364_801_5e303), 7.169_240_660_491_026e-304)],
    );
}

/// https://github.com/jorenham/xsf-rust/issues/2433
#[test]
fn test_radial1_tiny_c_large_x() {
    // 80-digit mpmath references at the binary64 inputs.
    let input = (0, 1, 9.770_414_260_603_943e-194, 2.839_399_727_332_131_6e79);
    let expected = (9.247_370_529_160_269e-115, 3.256_804_753_534_647_5e-194);
    for radial in [oblate_radial1_nocv, prolate_radial1_nocv] {
        xsref::assert_close(radial(input), expected, 1e-15, input);
    }
}

/// https://github.com/jorenham/xsf-rust/issues/2411
#[test]
fn test_oblate_radial1_small_c_x_lt_1() {
    // 80-digit mpmath references at the binary64 inputs.
    let input = (17, 19, 1.39e-10, 0.00112);
    let (value, derivative) = oblate_radial1_nocv(input);
    xsref::assert_close(value, 4.407_412_811_475_313e-213, 1e-14, input);
    xsref::assert_close(derivative, 4.491_864_553_034_694e-214, 2e-11, input);
}

/// https://github.com/jorenham/xsf-rust/issues/4094
#[test]
fn test_oblate_radial1_small_x_derivative() {
    // 100-digit mpmath Bessel series at the binary64 inputs.
    xsref::assert_cases(
        |x| oblate_radial1_nocv(x).1,
        1e-12,
        &[
            ((1, 1, 1.0, 0.001), 0.000_244_650_521_499_281_2),
            ((3, 5, 8.25, 0.0014), 0.000_109_824_749_680_363_11),
            ((20, 20, 21.7, 0.001), 0.000_329_747_791_782_499_94),
            // x^2 underflows.
            ((38, 38, 59.5, 1e-190), -1.145_924_935_127_871_5e-189),
        ],
    );
}

/// https://github.com/jorenham/xsf-rust/issues/2079
#[test]
fn test_segv_small_c() {
    // within [n (n + 1), n (n + 1) + c^2] (prolate) or [n (n + 1) - c^2, n (n + 1)] (oblate)
    let c = 2.0_f64.powi(-32);
    assert_eq!(xsf::prolate_segv(16, 33, c), 1122.0);
    assert_eq!(xsf::oblate_segv(16, 33, c), 1122.0);

    xsref::assert_cases(
        |x| prolate_radial1_nocv(x).1,
        1e-12,
        &[((16, 33, c, 16_690_387_510_334.95), -1.687_887_547_722_283_4e-15)],
    );

    xsref::assert_cases(
        prolate_radial1_nocv,
        1e-13,
        &[(
            (2, 42, 5.128_591_692_677_307e-9, 29_523_974_979.971_622),
            (-0.002_250_805_395_307_858_3, -3.119_934_534_249_762e-11),
        )],
    );
}

/// https://github.com/jorenham/xsf-rust/issues/2411
#[test]
fn test_oblate_radial2_small_c() {
    // from the 50-digit reference of tools/accuracy
    xsref::assert_cases(
        oblate_radial2_nocv,
        1e-10,
        &[(
            (8, 19, 4.147_344_170_044_534e-7, 5.475_576_946_239_01),
            (-5.076_313_295_172_717e134, 1.818_669_076_558_074_5e135),
        )],
    );
    xsref::assert_cases(
        oblate_radial2_nocv,
        1e-13,
        &[(
            (19, 19, 9.555_140_286_702_855e-8, 0.063_032_648_302_037_8),
            (-1.159_990_116_974_147_6e163, 6.238_767_872_002_473e163),
        )],
    );
}

/// https://github.com/jorenham/xsf-rust/issues/2411
#[test]
fn test_oblate_radial2_inward() {
    // High-precision radial series and ODE references at the binary64 inputs.
    xsref::assert_cases(
        oblate_radial2_nocv,
        2e-13,
        &[
            (
                (17, 19, 1.39e-10, 0.00112),
                (-1.674_939_914_168_243_5e221, 1.615_233_210_976_511e222),
            ),
            (
                (7, 18, 0.001_982_725_087_587_201_7, 0.947_128_007_689_896_9),
                (-1.769_378_916_422_139_4e70, 2.333_294_544_496_267_6e71),
            ),
            ((9, 10, 0.0535, 1.292), (-4.280_015_994_398_62e20, 2.482_117_066_731_609_4e21)),
        ],
    );
}

/// https://github.com/jorenham/xsf-rust/issues/4094
#[test]
fn test_oblate_radial2_oscillatory_seed() {
    // 50-digit mpmath series and ODE references at the binary64 inputs.
    xsref::assert_cases(
        oblate_radial2_nocv,
        5e-13,
        &[
            ((0, 0, 48.34, 0.03638), (0.020_654_483_921_811_53, -0.149_573_891_629_172_78)),
            ((10, 19, 47.25, 0.9775), (-0.011_495_670_268_468_374, -0.461_843_888_895_521_36)),
            ((17, 19, 7.605, 1.267), (-20.287_523_671_186_374, 166.807_566_783_693_32)),
            ((18, 19, 8.107, 1.581), (-0.819_649_762_072_926, 4.625_224_851_958_485)),
        ],
    );
}

/// https://github.com/jorenham/xsf-rust/issues/4794
#[test]
fn test_oblate_radial2_large_c() {
    // 50-digit mpmath references from tools/accuracy/specs.py::_sw_rad at the binary64 inputs.
    xsref::assert_cases(
        oblate_radial2_nocv,
        1e-12,
        &[
            ((1, 15, 75.8, 0.7), (-0.010_662_579_993_370_356, 0.315_606_813_452_019_98)),
            ((5, 12, 79.2, 0.1), (-0.012_600_141_189_432_242, 0.356_109_195_083_134_2)),
            ((8, 20, 78.2, 0.9), (-0.007_922_434_371_572_064, -0.433_681_836_202_701_45)),
            ((385, 464, 674.5, 1.78), (0.000_710_543_978_899_976_3, 0.196_849_201_350_617_87)),
            ((863, 888, 223.5, 3.92), (0.002_173_990_662_534_819, 0.050_615_697_556_512_53)),
        ],
    );
    // The value is tiny next to x = 0, so check only the derivative.
    xsref::assert_cases(
        |case| oblate_radial2_nocv(case).1,
        1e-12,
        &[
            ((20, 20, 69.7, 0.0), 0.834_159_928_793_270_7),
            ((18, 20, 56.2, 1.5e-11), 0.782_866_256_179_525),
        ],
    );
    // Both parts keep their digits at zero, also the one that is exponentially small for large c.
    xsref::assert_cases(
        oblate_radial2_nocv,
        1e-10,
        &[
            ((0, 0, 9.9, 0.0), (-6.343_934_737_260_166e-8, 0.944_805_478_796_339_1)),
            ((0, 1, 9.9, 0.0), (-0.106_911_005_054_761_47, 5.606_339_349_203_465e-7)),
            // The values are close to overflow.
            ((1, 61, 0.001, 0.0), (-2.734_781_704_954_453_4e305, 1.681_724_007_225_637_6e307)),
        ],
    );
}

/// https://github.com/jorenham/xsf-rust/issues/2411
#[test]
fn test_oblate_radial2_small_c_x_gt_1() {
    // 50-digit mpmath references at the binary64 inputs.
    xsref::assert_cases(
        oblate_radial2_nocv,
        1e-13,
        &[
            ((13, 20, 3.38e-10, 1.989), (-2.525_880_908_660_243_6e215, 2.284_672_817_110_203e216)),
            (
                (21, 25, 3.141_108_843_687_833_6e-10, 4.143_798_072_551_242),
                (-3.349_066_787_148_906e262, 2.005_317_396_225_132_4e263),
            ),
            (
                (13, 20, 5.223_632_163_438_338_5e-9, 1.667_552_472_646_350_9),
                (-5.943_210_415_804_699e191, 6.069_862_281_731_984e192),
            ),
            (
                (10, 19, 6.153_972_863_910_705_5e-6, 1.471_626_283_742_47),
                (-5.088_163_275_381_032e121, 5.468_999_302_315_976e122),
            ),
            (
                (4, 20, 0.001_391_850_453_762_978_8, 1.072_646_917_249_842),
                (-1.731_198_293_987_652_8e81, 2.442_789_785_381_132_4e82),
            ),
            (
                (20, 95, 0.000_231_584_055_667_820_03, 3_022.660_597_170_244_3),
                (-1.758_291_066_879_188_7e190, 5.584_198_712_175_4e188),
            ),
        ],
    );
}

/// https://github.com/jorenham/xsf-rust/issues/4419
#[test]
fn test_oblate_radial2_origin() {
    // 50-digit mpmath references from tools/accuracy/specs.py::_sw_rad at the binary64 inputs.
    for ((m, n, c, x), expected) in [
        ((19, 20, 3.428, 0.0), (-86_530_996_834_578.75, 676_806_253_344_118.6)),
        ((20, 20, 2.931, 0.0), (-446_062_014_638_462.1, 2_253_366_973_129_009.0)),
        ((0, 20, 2.365, 0.0), (-6.743_503_975_596_065e21, 1.378_212_936_719_701_6e23)),
        ((19, 20, 3.428, 1e-12), (-86_530_996_833_901.95, 676_806_253_339_084.6)),
        ((20, 20, 2.931, 1e-8), (-446_061_992_104_792.8, 2_253_366_884_811_669.5)),
        // Binary128 continuation from x = 2. The Bessel sequence stops short of order n + 3.
        ((18, 20, 1.5, 1.1e-8), (-1.058_403_776_826_053_8e22, 1.046_612_855_057_54e23)),
        ((14, 14, 3.287, 1e-6), (-30_878_206.914_857_55, 129_806_173.602_838_46)),
        ((10, 10, 2.5, 2e-8), (-184_566.002_546_713_4, 657_112.356_092_765_5)),
        // The square of the joining factor overflows for tiny c.
        ((20, 20, 1e-10, 0.0), (-2.582_380_773_330_894_7e234, 1.311_307_045_768_798e235)),
    ] {
        let actual = xsf::oblate_radial2_nocv(m, n, c, x);
        let cv = xsf::oblate_segv(m, n, c);
        assert_eq!(actual, xsf::oblate_radial2(m, n, c, cv, x));
        xsref::assert_close(actual, expected, 1e-12, (m, n, c, x));
    }
    // The angular normalization cancels completely.
    let (value, _) = xsf::oblate_radial2_nocv(1, 6, 90.0, 0.0);
    xsref::assert_close(value, -0.011_508_341_921_246_492, 1e-13, 90.0);
}

/// The slope at 0 is about 1e840.
#[test]
fn test_oblate_radial2_slope_overflow() {
    assert_eq!(oblate_radial2_nocv((59, 69, 1.1e-12, 0.0)), (f64::NEG_INFINITY, f64::INFINITY));
}

#[test]
fn test_oblate_radial2_nan() {
    xsref::assert_nan(|cv| xsf::oblate_radial2(2, 8, 40.0, cv, 0.1), &[f64::NAN]);
    // The search for a convergent series must end.
    xsref::assert_nan(oblate_radial2_nocv, &[(105, 110, 3e-115, 0.0)]);
}

/// The normalization of the unscaled series overflows.
#[test]
fn test_oblate_radial2_normalization_overflow() {
    xsref::assert_cases(
        oblate_radial2_nocv,
        1e-13,
        &[
            ((105, 107, 0.24, 0.0), (-1.847_224_493_673_820_5e273, 4.297_038_677_675_491e274)),
            ((340, 340, 38.0, 0.0), (-6.492_958_340_928_67e278, 1.347_212_372_065_025_1e280)),
        ],
    );
}

/// Only the value overflows.
#[test]
fn test_oblate_radial2_value_overflow() {
    let (value, slope) = oblate_radial2_nocv((0, 4, 8.6e-64, 60.0));
    assert_eq!(value, f64::NEG_INFINITY);
    // 45-digit mpmath reference from tools/accuracy/specs.py::_sw_rad at the binary64 inputs.
    xsref::assert_close(slope, 2.390_723_027_585_722e307, 1e-13, ());
}

/// A rounded `cv` gives the value for the exact one, without a slow search for a far seed.
#[test]
fn test_oblate_radial2_rounded_cv() {
    for (m, n, c, x) in
        [(2, 8, 40.0, 0.1), (5, 20, 30.0, 1.2), (4, 11, 85.0, 30.0), (4, 7, 84.1, 2.59)]
    {
        let cv = xsf::oblate_segv(m, n, c);
        for error in [1e-9, 1e-6, 1e-3] {
            let rounded = xsf::oblate_radial2(m, n, c, cv * (1.0 + error), x);
            let input = (m, n, c, x, error);
            xsref::assert_close(rounded, xsf::oblate_radial2(m, n, c, cv, x), 1e-12, input);
        }
    }
}

/// https://github.com/jorenham/xsf-rust/issues/4797
#[test]
fn test_oblate_radial2_continued() {
    // 45-digit mpmath references from tools/accuracy/specs.py::_sw_rad at the binary64 inputs.
    xsref::assert_cases(
        oblate_radial2_nocv,
        1e-12,
        &[
            // The power series satisfied the Wronskian by coincidence.
            ((14, 24, 23.2, 1.21), (-0.017_191_161_022_163_322, -0.412_113_856_065_374_6)),
            ((23, 29, 38.8, 1.04), (0.020_781_201_862_285_31, 0.173_398_266_313_294_33)),
            ((3, 43, 62.93, 1e-8), (-0.407_354_441_565_004_4, 5.579_921_085_286_3)),
            ((30, 32, 12.89, 1.378), (-59.690_572_416_343_68, 723.474_734_712_695_9)),
            // The continuation needs many Taylor terms for large n, and short steps for large m.
            ((0, 64, 2.685, 0.0039), (-4.401_537_800_138_503e98, 2.837_910_848_822_337_3e100)),
            ((98, 100, 25.25, 0.000_44), (-1.271_757_127_711_194_8e49, 2.813_598_742_132_394_6e50)),
            // The Bessel series loses digits even at large x.
            ((0, 2, 73.5, 8.9), (7.815_192_425_897_899e-4, -0.095_819_591_583_598_65)),
            // No seed is accurate to 1e-13.
            ((2, 20, 84.44, 0.0014), (0.001_196_382_118_407_016_4, 0.852_422_076_840_669_7)),
            // The power series cancels.
            ((38, 38, 45.1, 0.0), (-0.018_641_236_876_003_8, 0.310_276_898_507_653_64)),
            // R2(-c, x) = (-1)^(n + 1) R2(c, x)
            ((0, 1, -1.0, 0.3), (-2.113_764_897_290_231, 2.712_099_022_046_255_3)),
            ((1, 2, -1.0, 0.3), (7.932_527_395_265_005, -17.774_642_965_284_97)),
        ],
    );
    // One part is exponentially small at zero.
    xsref::assert_cases(
        |case| oblate_radial2_nocv(case).1,
        1e-12,
        &[((0, 3, 40.0, 1e-9), 3.551_645_422_008_537e-8)],
    );
}
