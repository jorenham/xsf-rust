xsref::tests! {
    test_pow_rising: "poch", "d_d-d", |x| xsf::pow_rising(x[0], x[1]);
}

#[test]
fn test_pochln_reference() {
    // Arb references for the exact f64 inputs.
    for (x, d, expected) in [
        (0.125, 0.375, -1.447_053_414_629_096_3),
        (1.462, -0.0005, -5.701_483_565_029_145e-8),
        (0.1, -1.1, 34.771_769_990_394_68),
        (-87.57, -0.468, 0.006_428_143_175_560_735),
        (-128.82, 1e-25, -8.806_545_647_617_932e-27),
        // The extra digits preserve cancellation or proximity to poles.
        (-129.875, 0.127_977_341_186_120_59, 2.250_424_466_275_310_3e-17),
        (-128.57, -0.381_102_449_078_439_43, -1.196_595_845_185_441_4e-16),
        (-127.999_999_999_999_91, -2e-14, 0.267_307_687_845_378_9),
        (-18_933.000_000_000_01, 2.154_660_597_965_313e-11, 0.026_109_248_333_701_814),
        (1.461_632_144_968_294_3, 1.360_822_981_227_198_6e-13, -1.634_062_920_177_774e-42),
        (1e-300, -2e-300, 1.154_431_329_803_065_8e-300),
        (1e-300, -2.0, -core::f64::consts::LN_2),
        (1e16, 0.5, 18.420_680_743_952_367),
        (1e300, -0.5, -345.387_763_949_106_84),
        (1.797e308, 1e305, 7.097_826_054_398_832e307),
        (-1.797e308, -1e305, -7.097_826_054_398_832e307),
        (-1e300, 32.0, 22_104.816_892_742_84),
        (-7.0, -4.0, -8.977_146_484_808_472),
    ] {
        let actual = xsf::pochln(x, d);
        assert!((actual / expected - 1.0).abs() <= 1e-15, "pochln({x}, {d}) = {actual:e}");
    }
}

#[test]
fn test_pochln_domain() {
    use xsf::pochln;

    assert_eq!(pochln(0.0, -0.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(pochln(-1.0, 1.0), 0.0);
    assert_eq!(pochln(1e-300, -1.0), 1e-300);
    assert_eq!(pochln(-5.0, 6.0), f64::NEG_INFINITY);
    assert_eq!(pochln(-1e16, 0.5), f64::NEG_INFINITY);
    assert_eq!(pochln(0.25, -1.25), f64::INFINITY);
    assert_eq!(pochln(3.0 * 2.0_f64.powi(970), -f64::MAX), f64::INFINITY);
    assert_eq!(pochln(f64::INFINITY, 0.0), 0.0);
    assert_eq!(pochln(f64::INFINITY, -0.5), f64::NEG_INFINITY);
    assert_eq!(pochln(f64::INFINITY, 0.5), f64::INFINITY);
    assert_eq!(pochln(f64::NEG_INFINITY, -1.0), f64::NEG_INFINITY);
    assert_eq!(pochln(-0.5, f64::INFINITY), f64::INFINITY);
    assert_eq!(pochln(-1.0, f64::INFINITY), f64::NEG_INFINITY);
    assert_eq!(pochln(0.0, f64::NEG_INFINITY), f64::NEG_INFINITY);
    for (x, d) in [
        (f64::NAN, 0.0),
        (0.0, f64::NAN),
        (f64::NEG_INFINITY, 0.5),
        (1.0, f64::NEG_INFINITY),
        (f64::INFINITY, f64::INFINITY),
    ] {
        assert!(pochln(x, d).is_nan(), "pochln({x}, {d})");
    }
}

#[test]
fn test_pochln_overflow() {
    use xsf::pochln;

    // Arb references for the exact f64 inputs.
    let expected = 1.796_298_403_051_699_2e308;
    assert!((pochln(0.5, 2.558e305) / expected - 1.0).abs() <= 1e-15);
    // The extra digits keep the results near the overflow midpoint.
    assert_eq!(pochln(1.795e308, 2.532_740_109_557_434e305), f64::MAX);
    assert_eq!(pochln(1.795_733_202_847_696_7e308, 2.532_738_653_327_779e305), f64::MAX);
    assert_eq!(pochln(1.722_102_665_381_264_5e308, 2.532_887_951_190_232_6e305), f64::INFINITY);

    let x = f64::MAX - 3.0 * 2.0_f64.powi(971);
    let expected = 4.940_087_681_737_952_5e295;
    assert!((pochln(x, 6.96e292) / expected - 1.0).abs() <= 1e-15);
}

#[test]
fn test_pow_rising_lgam_ratio() {
    // unlike in xsf (scipy/xsf#357): `lgam_ratio` for 10 < a <= 1e4
    for (a, m, expected) in [
        (5_878.861_847_196_475_5, -0.029_080_395_984_806_877, 0.776_941_938_775_515_5),
        (150.5, 0.75, 42.941_972_832_542_55),
        (50.25, -0.5, 0.142_132_904_591_272_65),
    ] {
        let actual = xsf::pow_rising(a, m);
        assert!((actual / expected - 1.0).abs() < 5e-15, "{actual:e} != {expected:e}");
    }
}

#[test]
fn test_pow_rising_reflection() {
    // unlike in xsf (scipy/xsf#357): the reflection formula for a < -10
    for (a, m, expected) in [
        (-96_483_701_341.528_73, -0.001_068_826_099_618_102_1, 0.973_630_092_687_070_2),
        (-10_000.25, 0.5, -100.002_499_984_374_61),
        (-50.75, 2.5, 17_673.802_508_037_614),
    ] {
        let actual = xsf::pow_rising(a, m);
        assert!((actual / expected - 1.0).abs() < 5e-15, "{actual:e} != {expected:e}");
    }
}

#[test]
fn test_pow_rising_poles() {
    // unlike in xsf (scipy/xsf#357), the limit where both a and a + m are poles, which the loops
    // can't reach when they overflow or can't reduce m (Arb); the poch table covers the others
    assert_eq!(xsf::pow_rising(-300.0, 250.0), f64::INFINITY);
    let am = [(-1e17, -10.0), (-1e17, 3.0), (-1_152_921_504_606_846_976.0, 1.0)];
    let actual = am.map(|(a, m)| xsf::pow_rising(a, m));
    let expected = [9.999_999_999_999_994e-171, -1e51, -1_152_921_504_606_846_976.0];
    xsref::np_assert_allclose!(&actual, &expected, rtol = 1e-15);
}

#[test]
fn test_pow_rising_sum_near_pole() {
    // unlike in xsf (scipy/xsf#357), without the rounding error of a + m near (or onto) a pole
    // of Gamma(a + m) (Arb)
    let am = [
        (-0.033_978_567_503_241_18, -0.966_021_432_496_758_9),
        (-0.013_566_220_790_266_651, 0.013_566_220_790_266_646),
    ];
    let actual = am.map(|(a, m)| xsf::pow_rising(a, m));
    let expected = [-685_298_206_918_409.0, 2_586_070_687_183_794.2];
    xsref::np_assert_allclose!(&actual, &expected, rtol = 1e-15);
}

#[test]
fn test_pow_falling_near_pole() {
    for (x, m, expected) in [
        (-59.000_000_000_1, -7.654_166_228_426_843, 0.000_141_662_338_550_097_54),
        (-0.999_999_999_9, 20.5, -3.527_763_913_031_247e28),
        (-1_000.25, -104.5, -9.343_131_111_265e-312), // subnormal
        // x - m + 1 near (or rounded onto) a pole
        (-6.010_755_014_317_816, 1.989_244_985_682_278_7, 3.627_414_616_553_739_6e-10),
        (0.862_338_700_445_937_9, 47.862_338_700_445_94, -5.220_110_314_612_468e42),
        (2.5e-17, 1.0, 2.5e-17),
        // sin(pi x) is subnormal, and the product of the first two factors would be
        (5e-324, 2.5, 0.423_142_187_660_817_2),
        (-999.999_999_999_999_9, -102.0, 2.309_688_563_031_087e-304),
    ] {
        let actual = xsf::pow_falling(x, m);
        assert!((actual / expected - 1.0).abs() < 1e-12, "{actual:e} != {expected:e}");
    }
}
