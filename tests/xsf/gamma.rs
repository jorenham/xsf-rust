use num_complex::c64;

use crate::{DENORM_MIN, ONE_BELOW, assert_inverse_probability, assert_special_values};

xsref::tests! {
    test_gamma_f64: "gamma", "d-d", |x| xsf::gamma(x[0]);
}

#[test]
fn test_gamma_c64() {
    xsref::test("gamma", "cd-cd", |x| xsf::gamma(c64(x[0], x[1])));
    // Arb
    let (x, y, re, im) = (90.0, 725.0, 7.342_683_274_258_476e-239, 3.537_860_776_953_751e-239);
    let w = xsf::gamma(c64(x, y));
    xsref::np_assert_allclose!([w.re, w.im], [re, im], rtol = 2e-14);
    let w = xsf::gamma(c64(-0.183_890_728_936_351_3, 472.207_091_710_728_4));
    assert_eq!([w.re, w.im], [-DENORM_MIN, 0.0]);
}

#[test]
fn test_gamma_c64_real_axis() {
    let w = xsf::gamma(c64(-2.0, 0.0));
    assert!(w.re.is_nan() && w.im.is_nan());
    // overflow: inf + 0i instead of inf + NaN i
    let w = xsf::gamma(c64(200.0, 0.0));
    assert_eq!(w.re, f64::INFINITY);
    assert_eq!(w.im.to_bits(), 0.0_f64.to_bits());

    for im in [0.0_f64, -0.0] {
        let w = xsf::gamma(c64(-0.5, im));
        assert!((w.re - (-3.544_907_701_811_032)).abs() <= 2.0 * f64::EPSILON);
        assert_eq!(w.im.to_bits(), (-im).to_bits());

        let w = xsf::gamma(c64(-0.9, im));
        assert_eq!(w.im.to_bits(), im.to_bits());

        let w = xsf::gamma(c64(-172.5, im));
        assert!(w.re.is_subnormal() && w.re.is_sign_negative());
        assert_eq!(w.im.to_bits(), (-im).to_bits());

        // The reciprocal of this negative subnormal overflows.
        let w = xsf::gamma(c64(-f64::from_bits(1 << 50), im));
        assert_eq!(w.re, f64::NEG_INFINITY);
        assert_eq!(w.im.to_bits(), (-im).to_bits());

        // Regression test: exp(loggamma(z)) lost accuracy and gave a nonzero imaginary part.
        for (x, expected) in
            [(-150.7, -2.029_162_431_825_101e-264), (-2.5, -0.945_308_720_482_941_9)]
        {
            let w = xsf::gamma(c64(x, im));
            xsref::np_assert_allclose!([w.re], [expected], rtol = 1e-14);
            assert_eq!(w.im, 0.0);
            assert_eq!(w.im.is_sign_negative(), (-im).is_sign_negative());
        }

        let w = xsf::gamma(c64(150.7, im));
        xsref::np_assert_allclose!([w.re], [1.269_878_477_586_582e262], rtol = 1e-14);
        assert_eq!(w.im.to_bits(), im.to_bits());
    }
}

#[test]
fn test_gamma_c64_log_overflow() {
    // Gamma underflows or overflows, and the imaginary part of its logarithm overflows.
    let y = 8.988_465_674_311_05e307;
    for x in [10.0, 1e-30, -6.666_666_666_666_667] {
        for (y, zero) in [(y, 0.0_f64), (-y, -0.0)] {
            let w = xsf::gamma(c64(x, y));
            assert_eq!((w.re.to_bits(), w.im.to_bits()), (0, zero.to_bits()));
        }
    }
    let w = xsf::gamma(c64(y, y));
    assert!(w.re == f64::INFINITY && w.im.is_nan());
    // The sign of the real part of the logarithm is lost to cancellation.
    let w = xsf::gamma(c64(2.229_373_124_571_598e303, 1e306));
    assert!(w.re.is_nan() && w.im.is_nan());
}

#[test]
fn test_gamma_c64_underflow_at_large_even_real_part() {
    // the signs of the underflowed components (Arb)
    for (x, y, re, im) in [
        (-9_007_199_254_740_992.0, DENORM_MIN, 0.0_f64, -0.0_f64),
        (-1e17, 1.0, 0.0, -0.0),
        (-2.998_076_996_061_15e154, 8.333_333_333_333_334, -0.0, -0.0),
        (-8.988_465_674_311_05e307, 10.0, -0.0, 0.0),
        (-8.988_465_674_311_05e307, 1e6, 0.0, 0.0),
    ] {
        for (y, im) in [(y, im), (-y, -im)] {
            let w = xsf::gamma(c64(x, y));
            assert_eq!((w.re.to_bits(), w.im.to_bits()), (re.to_bits(), im.to_bits()), "{x} {y}");
        }
    }
}

xsref::tests! {
    test_gammainc: "gammainc", "d_d-d", |x| xsf::gammainc(x[0], x[1]);
    test_gammaincc: "gammaincc", "d_d-d", |x| xsf::gammaincc(x[0], x[1]);
}

#[test]
fn test_gammainc_large_a() {
    // unlike in xsf (scipy/xsf#339): accurate near x ~ a for large `a`, where the power series
    // needs more terms than its iteration limit (mpmath)
    for (a, x, expected) in [
        (300_000.0, 297_500.0, 2.364_252_205_564_727e-6),
        (1e6, 995_000.0, 2.749_580_359_270_071e-7),
        (1e8, 99_950_000.0, 2.854_642_139_958_626e-7),
        (1e10, 9_999_500_000.0, 2.865_326_545_108_891e-7),
        (1e12, 999_970_000_000.0, 4.862_750_805_536_816e-198),
    ] {
        let actual = xsf::gammainc(a, x);
        assert!((actual / expected - 1.0).abs() < 1e-13, "{actual:e} != {expected:e}");
    }
    let q = xsf::gammaincc(1e8, 99_950_000.0);
    assert!((q / 0.999_999_714_535_786 - 1.0).abs() < 1e-15, "{q}");
    let x = xsf::gammaincinv(1e10, 2.865_326_545_108_891e-7);
    assert!((x / 9_999_500_000.0 - 1.0).abs() < 1e-15, "{x}");
}

#[test]
fn test_gammainc_large_a_tails() {
    // unlike in xsf (scipy/scipy#26535): accurate for |x - a| > 0.4 a, where these were ~2e-11 off
    // (mpmath, Arb)
    for (a, x, expected) in [
        (4_539.614_661_308_867, 2_638.637_810_126_278_5, 1.053_583_186_114_541_3e-246),
        (5_965.501_074_765_158, 3_523.337_672_155_038_5, 2.834_471_063_272_162_8e-306),
        (4_532.911_009_098_821, 2_712.174_570_596_431_7, 6.239_827_729_196_435e-223),
        (4_600.020_859_664_592_5, 2_684.110_636_552_072_3, 1.001_757_841_288_208e-246),
    ] {
        let actual = xsf::gammainc(a, x);
        assert!((actual / expected - 1.0).abs() < 3e-13, "{actual:e} != {expected:e}");
    }
    let q = xsf::gammaincc(4_757.0, 7_144.0);
    let expected = 3.356_618_642_771_360_5e-199; // was 4.5e-12 off
    assert!((q / expected - 1.0).abs() < 3e-13, "{q:e} != {expected:e}");
}

#[test]
fn test_gammainc_subnormal_lower_tail() {
    // Arb, rounded to f64.
    assert_eq!(xsf::pdtrc(1.0, 1e-155), 5e-311);
    assert_eq!(xsf::gammainc(39.0, 1.8e-7), 4.426_317_329_860_23e-310);
    assert_eq!(xsf::gammainc(1e12, 999_961_540_000.0), f64::from_bits(1));
    assert_eq!(xsf::gammainc(1e12, 999_962_019_091.0), 5.854_363_9e-316);

    let expected = 1.538_149_086_145_571e-308_f64;
    let actual = xsf::gammainc(6_480_108.0, 6_385_042.0);
    assert!(actual.to_bits().abs_diff(expected.to_bits()) <= 64, "{actual:e} != {expected:e}");
}

#[test]
fn test_gammainc_huge_a() {
    // Arb: min(P, Q) < 10^(-6e306)
    assert_eq!(xsf::gammainc(f64::MAX, 3.0), 0.0);
    assert_eq!(xsf::gammaincc(4.4e306, 3.7e180), 1.0);
    assert_eq!(xsf::gammaincc(2.532_737_276_080_075_8e305, f64::MAX), 0.0); // MAX / ln(MAX)
    assert_eq!(xsf::chdtr(1e308, 3.0), 0.0);
    assert_eq!(xsf::pdtr(1e307, 1e306), 1.0);
}

#[test]
fn test_gammainc_tiny_a() {
    // unlike in xsf, these are accurate for tiny `a` (Arb)
    assert_eq!(xsf::gammainc(1e-310, 0.5), 1.0); // was 0
    assert_eq!(xsf::gammainc(1e-300, 1.0), 1.0); // was 1.0000000000000238
    for (a, x, expected) in [
        (3e-309, 1e-4, 2.589_967_411_372_412e-308),
        (1e-300, 1.0, 2.193_839_343_955_203e-301),
        (1e-200, 2.0, 4.890_051_070_806_111_5e-202),
    ] {
        let actual = xsf::gammaincc(a, x);
        assert!((actual / expected - 1.0).abs() < 1e-14, "{actual:e} != {expected:e}");
    }
    let x = xsf::gammainccinv(1e-200, 1e-210);
    assert!((x / 19.984_172_765_540_563 - 1.0).abs() < 1e-15, "{x}");
}

#[test]
fn test_gdtrc_rate_product() {
    let expected = 7.326_099_689_830_78e-9; // 256-bit Arb
    let actual = xsf::gdtrc(3.08, 88.2, 49.4);
    assert!((actual / expected - 1.0).abs() <= 1e-15, "{actual:e} != {expected:e}");
}

#[test]
fn test_gdtrc_asymptotic_rate_product() {
    let expected = 0.841_344_746_471_660_8; // 256-bit Arb
    let actual = xsf::gdtrc(1.1, 1e8, 90_900_000.0);
    assert!((actual / expected - 1.0).abs() <= 1e-15, "{actual:e} != {expected:e}");
}

#[test]
fn test_gammainc_tiny_a_near_1() {
    // unlike in xsf, these are not above 1 (mpmath: 1 - 5.2e-17)
    assert_eq!(xsf::gammainc(2e-16, 0.9), 1.0); // was 1 + 4.4e-16
    assert_eq!(xsf::chdtr(4e-16, 1.8), 1.0);
    assert_eq!(xsf::gdtr(2.0, 2e-16, 0.45), 1.0);
    // P = 1 - O(a) (mpmath)
    for (a, x, expected) in [
        (3e-14, 0.5, 0.999_999_999_999_983_2),   // was 1.9e-16 off
        (1e-9, 1e-100, 0.999_999_770_318_732_8), // was 1.9e-16 off
        (1e-6, 0.3, 0.999_999_094_323_186_3),    // was 4.1e-16 off
    ] {
        let actual = xsf::gammainc(a, x);
        assert!((actual / expected - 1.0).abs() < 1e-16, "{actual} != {expected}");
    }
}

#[test]
fn test_gammainc_small_a() {
    // unlike in xsf, these are accurate for a < 1 (mpmath)
    for (a, x, expected) in [
        (1e-10, 1e-50, 0.999_999_988_544_796_2), // was 4e-15 off
        (1e-12, 0.3, 0.999_999_999_999_094_3),   // was 1.9e-15 off
    ] {
        let actual = xsf::gammainc(a, x);
        assert!((actual / expected - 1.0).abs() < 4e-16, "{actual} != {expected}");
    }
    for (a, x, expected) in [
        (1e-10, 1.1, 1.859_909_045_564_036_6e-11), // was 1.7e-14 off
        (1e-6, 1.0, 2.193_841_588_705_092_2e-7),   // was 4.7e-15 off
    ] {
        let actual = xsf::gammaincc(a, x);
        assert!((actual / expected - 1.0).abs() < 2e-15, "{actual:e} != {expected:e}");
    }
}

#[test]
fn test_gammainc_far_from_a() {
    // unlike in xsf, `x^a e^-x / Gamma(a)` isn't `exp(a ln(x) - x - lgam(a))` for |x - a| > 0.4 a,
    // which loses ~eps times its largest term (Arb)
    let actual = [
        xsf::gammainc(120.0, 10.0),
        xsf::gammainc(30.0, 1e-5),
        xsf::gammaincc(100.0, 700.0),
        xsf::gammaincc(160.0, 300.0),
        xsf::gammaincc(0.5, 600.0),
        xsf::gammaincc(0.99, 709.0), // e^-x is subnormal
    ];
    let expected = [
        7.397_669_455_489_574e-84,
        3.769_951_145_241_386e-183,
        5.684_208_283_879_768e-179,
        2.686_206_949_999_588e-19,
        6.099_568_814_808_433_4e-263,
        1.132_809_914_017_541_5e-308,
    ];
    xsref::np_assert_allclose!(&actual, &expected, rtol = 1e-15);
}

#[test]
fn test_gammaincc_continued_fraction() {
    // where the continued fraction converges slowly (Arb)
    let actual = [
        xsf::gammaincc(0.8152, 1.145),
        xsf::gammaincc(0.4907, 1.523),
        xsf::gammaincc(0.06597, 1.336),
        xsf::gammaincc(1e18, 1.000_000_005e18), // where `1 - a` rounds, but `x - a` is exact
    ];
    let expected = [
        0.245_234_450_295_688_4,
        0.078_856_959_512_796_04,
        0.009_146_010_528_532_237,
        2.866_515_837_729_502_4e-7,
    ];
    xsref::np_assert_allclose!(&actual, &expected, rtol = 1e-15);

    let actual = [xsf::gammaincc(1e16, 1.000_000_06e16)];
    let expected = [9.865_883_538_909_2e-10];
    xsref::np_assert_allclose!(&actual, &expected, rtol = 1e-13);
}

xsref::tests! {
    test_gammaincinv: "gammaincinv", "d_d-d", |x| xsf::gammaincinv(x[0], x[1]);
    test_gammainccinv: "gammainccinv", "d_d-d", |x| xsf::gammainccinv(x[0], x[1]);
    test_gammaln: "gammaln", "d-d", |x| xsf::gammaln(x[0]);
    test_gammasgn: "gammasgn", "d-d", |x| xsf::gammasgn(x[0]);
}

#[test]
fn test_gammasgn_large_negative() {
    // unlike in xsf, also for `x < -2^31`: Gamma(x) < 0 if floor(x) is odd, else Gamma(x) > 0
    for (x, s) in [(-2_147_483_648.5, -1.0), (-2_147_483_649.5, 1.0)] {
        assert_eq!(xsf::gammasgn(x), s);
        assert_eq!(xsf::gamma(x).signum(), s);
    }
}

#[test]
fn test_gammaln_near_zeros() {
    // Arb, mpmath
    let x = [
        0.999_999_999_999_999_9,
        0.998_046_875,
        2.0 - 3e-14,
        1.15,
        1.85,
        1.999_999_999_9,
        1.000_000_001,
        0.999_999_999,
    ];
    let expected = [
        6.408_381_213_480_008e-17,
        0.001_130_514_797_538_261_8,
        -1.267_339_238_848_292e-14,
        -0.069_306_208_671_046_85,
        -0.055_923_813_019_657_244,
        -4.227_843_700_475_531_7e-11,
        -5.772_157_118_381_039e-10,
        5.772_156_493_992_26e-10,
    ];
    xsref::np_assert_allclose!(&x.map(xsf::gammaln), &expected, rtol = 1e-15);
    assert_eq!(x.map(xsf::loggamma), x.map(xsf::gammaln));
    // the zeros are +0
    assert_eq!([1.0, 2.0].map(|x| xsf::gammaln(x).to_bits()), [0, 0]);
    assert_eq!([1.0, 2.0].map(|x| xsf::loggamma(x).to_bits()), [0, 0]);
}

#[test]
fn test_gammaln_subnormal() {
    for (x, expected) in [
        (5e-309, 709.889_355_822_726),
        (2e-308, 708.503_061_461_606_1),
        (DENORM_MIN, 744.440_071_921_381_2),
        (f64::MIN_POSITIVE.next_down(), 708.396_418_532_264_1),
        (f64::MIN_POSITIVE, 708.396_418_532_264_1),
        (f64::MIN_POSITIVE.next_up(), 708.396_418_532_264_1),
    ] {
        assert_eq!(xsf::gammaln(x), expected);
        assert_eq!(xsf::gammaln(-x), expected);
    }
}

#[test]
fn test_gamma_special_values() {
    assert_special_values(
        xsf::gamma,
        0.0,
        &[
            // NaN, negative domain limit, and positive overflow limit.
            (f64::NAN, f64::NAN),
            (f64::NEG_INFINITY, f64::NAN),
            (f64::INFINITY, f64::INFINITY),
            // Signed pole from Gamma(x) ~ 1/x.
            (-0.0, f64::NEG_INFINITY),
            (0.0, f64::INFINITY),
        ],
    );
}

#[test]
fn test_gammaln_special_values() {
    assert_special_values(
        xsf::gammaln,
        0.0,
        &[
            // NaN and infinite inputs.
            (f64::NAN, f64::NAN),
            (f64::INFINITY, f64::INFINITY),
            (f64::NEG_INFINITY, f64::INFINITY),
            // Log of the absolute value at the pole.
            (-0.0, f64::INFINITY),
            (0.0, f64::INFINITY),
        ],
    );
}

#[test]
fn test_gammaincinv_special_values() {
    assert_inverse_probability(
        |p| xsf::gammaincinv(1.0, p),
        4.0 * f64::EPSILON,
        &[
            // Lower-tail support endpoints.
            (0.0, 0.0),
            (-0.0, 0.0),
            (1.0, f64::INFINITY),
            // Interior neighbours from -log1p(-p), rounded to f64.
            (DENORM_MIN, DENORM_MIN),
            (ONE_BELOW, -(-ONE_BELOW).ln_1p()),
        ],
    );
}

#[test]
fn test_gammainccinv_special_values() {
    assert_inverse_probability(
        |p| xsf::gammainccinv(1.0, p),
        4.0 * f64::EPSILON,
        &[
            // Upper-tail support endpoints.
            (0.0, f64::INFINITY),
            (-0.0, f64::INFINITY),
            (1.0, 0.0),
            // Interior neighbours from -log(p).
            (DENORM_MIN, -DENORM_MIN.ln()),
            (ONE_BELOW, -ONE_BELOW.ln()),
        ],
    );
}
