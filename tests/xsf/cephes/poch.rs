xsref::tests! {
    test_pow_rising: "poch", "d_d-d", |x| xsf::pow_rising(x[0], x[1]);
}

#[test]
fn test_pow_falling_ln_reference() {
    // Arb, evaluated at the exact binary64 inputs.
    for (x, m, expected) in [
        (0.1, 1.1, -37.074_355_083_388_72),
        (2.5, 0.75, 0.725_758_935_432_137_1),
        (-2.75, 0.625, 0.857_881_229_318_908_4),
        (1e-300, -1.0, -1e-300),
    ] {
        let actual = xsf::pow_falling_ln(x, m);
        assert!((actual / expected - 1.0).abs() <= 1e-15, "pow_falling_ln({x}, {m}) = {actual:e}");
    }
}

#[test]
fn test_pow_falling_ln_domain() {
    use xsf::pow_falling_ln;

    assert_eq!(pow_falling_ln(-1.0, 0.5), f64::INFINITY);
    assert_eq!(pow_falling_ln(0.5, 1.5), f64::NEG_INFINITY);
    assert_eq!(pow_falling_ln(-1.0, 0.0), 0.0);
    assert_eq!(pow_falling_ln(1.0, 1.0).to_bits(), 0.0f64.to_bits());
    // The ratio of residues of Gamma at -2 and -4.
    assert!((pow_falling_ln(-3.0, 2.0) / 12.0_f64.ln() - 1.0).abs() <= 1e-15);
}

#[test]
fn test_pow_rising_ln_reference() {
    use core::f64::consts::{LN_2, PI};

    for (x, d, expected) in [
        (0.5, 1.5, -0.5 * PI.ln()),
        (1e-300, -2.0, -LN_2),
        (1e16, 0.5, 0.5 * 1e16_f64.ln()),
        (1e300, -0.5, -0.5 * 1e300_f64.ln()),
        (-1e300, 32.0, 32.0 * 1e300_f64.ln()),
        (-7.0, -4.0, -(8.0_f64 * 9.0 * 10.0 * 11.0).ln()),
    ] {
        let actual = xsf::pow_rising_ln(x, d);
        assert!((actual / expected - 1.0).abs() <= 1e-15, "pow_rising_ln({x}, {d}) = {actual:e}");
    }
}

#[test]
fn test_pow_rising_ln_near_zero() {
    // Rounded Arb references for the exact f64 inputs.
    for (x, d, expected, atol) in [
        (1.462, 1e-8, 3.559e-12, 5e-16),
        (-0.5041, 1e-9, -1.519e-13, 5e-17),
        (-128.8, 1e-25, 5.381e-26, 5e-30),
        (1e-300, -2e-300, 1.154e-300, 5e-304),
    ] {
        let actual = xsf::pow_rising_ln(x, d);
        assert!((actual - expected).abs() <= atol, "pow_rising_ln({x}, {d}) = {actual:e}");
    }
}

#[test]
fn test_pow_rising_ln_reversal() {
    use xsf::pow_rising_ln;

    for (x, d, sign) in [(0.5, 1.5, -1.0), (8.0, 0.5, 1.0), (-1.25, 0.125, 1.0)] {
        let actual = pow_rising_ln(x, d);
        assert_eq!(actual.signum(), sign);
        assert_eq!(actual, -pow_rising_ln(x + d, -d));
    }
}

#[test]
fn test_pow_rising_ln_domain() {
    use xsf::pow_rising_ln;

    assert_eq!(pow_rising_ln(0.0, -0.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(pow_rising_ln(-1.0, 1.0), 0.0);
    assert_eq!(pow_rising_ln(1e-300, -1.0), 1e-300);
    assert_eq!(pow_rising_ln(-5.0, 6.0), f64::NEG_INFINITY);
    assert_eq!(pow_rising_ln(-1e16, 0.5), f64::NEG_INFINITY);
    assert_eq!(pow_rising_ln(0.25, -1.25), f64::INFINITY);
    // The exact endpoint is off the pole, but rounds to -1.
    assert!((pow_rising_ln(0.1, -1.1) - 34.77).abs() <= 0.005);
    let e = 2.0_f64.powi(-46);
    assert!((pow_rising_ln(-128.0 + 2.0 * e, -3.0 * e) - core::f64::consts::LN_2).abs() <= 3e-13);
    assert_eq!(pow_rising_ln(3.0 * 2.0_f64.powi(970), -f64::MAX), f64::INFINITY);
    assert_eq!(pow_rising_ln(f64::INFINITY, 0.0), 0.0);
    assert_eq!(pow_rising_ln(f64::INFINITY, -0.5), f64::NEG_INFINITY);
    assert_eq!(pow_rising_ln(f64::INFINITY, 0.5), f64::INFINITY);
    assert_eq!(pow_rising_ln(f64::NEG_INFINITY, -1.0), f64::NEG_INFINITY);
    assert_eq!(pow_rising_ln(-0.5, f64::INFINITY), f64::INFINITY);
    assert_eq!(pow_rising_ln(-1.0, f64::INFINITY), f64::NEG_INFINITY);
    assert_eq!(pow_rising_ln(0.0, f64::NEG_INFINITY), f64::NEG_INFINITY);
    for (x, d) in [
        (f64::NAN, 0.0),
        (0.0, f64::NAN),
        (f64::NEG_INFINITY, 0.5),
        (1.0, f64::NEG_INFINITY),
        (f64::INFINITY, f64::INFINITY),
    ] {
        assert!(pow_rising_ln(x, d).is_nan(), "pow_rising_ln({x}, {d})");
    }
}

#[test]
fn test_pow_rising_ln_overflow() {
    use xsf::pow_rising_ln;

    // The endpoints can overflow even when the result is finite.
    assert!((pow_rising_ln(1.797e308, 1e305) - 7.098e307).abs() <= 5e303);
    assert!((pow_rising_ln(-1.797e308, -1e305) + 7.098e307).abs() <= 5e303);
    assert!((pow_rising_ln(0.5, 2.558e305) - 1.796e308).abs() <= 5e304);

    // Adjacent steps straddle the overflow midpoint (Arb).
    let d = 2.532_740_109_557_434e305_f64;
    assert_eq!(pow_rising_ln(1.795e308, d), f64::MAX);
    assert_eq!(pow_rising_ln(1.795e308, f64::from_bits(d.to_bits() + 1)), f64::INFINITY);

    let x = f64::MAX - 3.0 * 2.0_f64.powi(971);
    let d = 6.96e292;
    assert!((pow_rising_ln(x, d) / (d * x.ln()) - 1.0).abs() <= 1e-15);
}

#[test]
fn test_pow_rising_small_step() {
    use core::f64::consts::FRAC_2_SQRT_PI;

    // unlike in xsf (scipy/xsf#357): the Lanczos ratio for 1 <= a <= 1e4
    for (a, m, expected) in [
        (1.0, 0.5, 1.0 / FRAC_2_SQRT_PI),
        (1.5, -0.5, FRAC_2_SQRT_PI),
        (5_878.861_847_196_475_5, -0.029_080_395_984_806_877, 0.776_941_938_775_515_5),
        (150.5, 0.75, 42.941_972_832_542_55),
        (50.25, -0.5, 0.142_132_904_591_272_65),
    ] {
        let actual = xsf::pow_rising(a, m);
        assert!((actual / expected - 1.0).abs() < 5e-15, "{actual:e} != {expected:e}");
    }
    assert!((xsf::pow_falling(1.0, 0.5) / FRAC_2_SQRT_PI - 1.0).abs() < 5e-16);
    // Arb: 1.7976931348623031e308, above f64::MAX, and 2.83e-324
    let near_max = xsf::pow_rising(27.948_623_661_084_348, 156.110_835_383_591_62);
    assert!((near_max / 1.797_693_134_862_303_1e308 - 1.0).abs() < 1e-14);
    assert_eq!(xsf::pow_rising(8_274.963_364_085_354, 78.640_477_530_718_36), f64::INFINITY);
    assert_eq!(xsf::pow_rising(5_237.913_157_723_86, -87.080_941_331_128_51), f64::from_bits(1));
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
