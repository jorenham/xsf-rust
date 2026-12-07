use num_complex::c64;

use crate::{DENORM_MIN, assert_special_values};

xsref::tests! {
    test_loggamma_f64: "loggamma", "d-d", |x| xsf::loggamma(x[0]);
    test_loggamma_c64: "loggamma", "cd-cd", |x| xsf::loggamma(c64(x[0], x[1]));
}

#[test]
fn test_complex_gamma_family_at_positive_real_infinity() {
    for im in [0.0_f64, -0.0] {
        let z = c64(f64::INFINITY, im);
        for w in [xsf::gamma(z), xsf::loggamma(z)] {
            assert_eq!(w.re, f64::INFINITY);
            assert_eq!(w.im.to_bits(), im.to_bits());
        }
        let reciprocal = xsf::rgamma(z);
        assert_eq!(reciprocal.re.to_bits(), 0.0_f64.to_bits());
        assert_eq!(reciprocal.im.to_bits(), (-im).to_bits());
    }
}

#[test]
fn test_rgamma_c64_negative_real_infinity() {
    for im in [0.0, -0.0] {
        assert!(xsf::rgamma(c64(f64::NEG_INFINITY, im)).is_nan());
    }
}

#[test]
fn test_loggamma_c64_taylor_cutoff() {
    for (z, expected) in [
        (
            c64(0.919_660_915_069_406_1, 0.183_154_665_331_011_46),
            c64(0.021_089_888_719_317_225, -0.128_428_682_915_316_14),
        ),
        (
            c64(1.937_555_037_215_635_2, 0.190_001_649_000_368_64),
            c64(-0.037_211_529_359_037_95, 0.073_021_395_401_304_9),
        ),
    ] {
        let w = xsf::loggamma(z);
        assert!((w - expected).norm() < 2e-15 * expected.norm());
        assert_eq!(xsf::loggamma(z.conj()), w.conj());
    }
}

#[test]
fn test_loggamma_c64_stirling_overflow() {
    let x = 8.988_465_674_311_05e307;
    for y in [x, -x] {
        assert_eq!(xsf::loggamma(c64(-x, y)), c64(f64::NEG_INFINITY, f64::INFINITY.copysign(y)));
    }
    let z = c64(-6e307, 2.659_791_818_217_255_6e305);
    let w = xsf::loggamma(z);
    assert_eq!(w.re, f64::NEG_INFINITY);
    assert!((w.im / 8.224_587_161_873_372e290 - 1.0).abs() < 1e-13);
    assert_eq!(xsf::loggamma(z.conj()), w.conj());

    let z = c64(3.978_414_405_427_773e305, f64::MAX);
    let w = xsf::loggamma(z);
    assert!((w.re / -2.901_477_737_953_569e292 - 1.0).abs() < 1e-13);
    assert_eq!(w.im, f64::INFINITY);
    assert_eq!(xsf::loggamma(z.conj()), w.conj());
}

#[test]
fn test_loggamma_c64_subnormal_angle() {
    let x = 8.988_465_674_311_05e307;
    let z = c64(x, 1e-30);
    let w = xsf::loggamma(z);
    assert_eq!(w.re, f64::INFINITY);
    xsref::np_assert_allclose!([w.im], [7.090_895_657_128_241e-28], rtol = 4.0 * f64::EPSILON);
    assert_eq!(xsf::loggamma(z.conj()), w.conj());

    // Regression test: the imaginary part lost the (x - 1/2) arg(z) term when arg(z) underflowed.
    for (z, expected) in [
        (c64(1e100, 1e-300), 2.302_585_092_994_046e-298),
        (c64(x, -1e-30), -7.090_895_657_128_241e-28),
    ] {
        let w = xsf::loggamma(z);
        xsref::np_assert_allclose!([w.im], [expected], rtol = 1e-15);
    }

    for y in [DENORM_MIN, -DENORM_MIN] {
        let w = xsf::loggamma(c64(x, y));
        assert_eq!(w.re, f64::INFINITY);
        assert_eq!(w.im.to_bits(), f64::from_bits(709).copysign(y).to_bits());
    }
}

#[test]
fn test_loggamma_c64_negative_axis() {
    // the sign of the zero imaginary part selects the side of the branch cut
    let w = xsf::loggamma(c64(-2.5, 0.0));
    assert_eq!(xsf::loggamma(c64(-2.5, -0.0)), w.conj());
    // mpmath: loggamma(-2.5 + 1e-30j)
    assert!((w.re / -0.056_243_716_497_674_05 - 1.0).abs() < 1e-13);
    assert_eq!(w.im, -3.0 * core::f64::consts::PI);

    // poles of gamma, zeros of rgamma
    let w = xsf::loggamma(c64(-2.0, 0.0));
    assert!(w.re.is_nan() && w.im.is_nan());
    assert_eq!(xsf::rgamma(c64(-2.0, 0.0)), c64(0.0, 0.0));
}

xsref::tests! {
    test_rgamma_f64: "rgamma", "d-d", |x| xsf::rgamma(x[0]);
}

#[test]
fn test_rgamma_f64_subnormal() {
    // 1 / Gamma(x) = x for subnormal x, also for x < 0 (scipy/xsf#417)
    for x in [5e-324, -5e-324, 1e-310, -1e-310, -2e-308] {
        assert_eq!(xsf::rgamma(x), x);
    }
}

#[test]
fn test_rgamma_f64_near_overflow() {
    // no spurious overflow for `-178 < x < -170` (mpmath)
    for (x, expected) in [
        (-170.917_162_917_922_44, -6.637_711_907_120_738e307),
        (-173.999_999_999_999_97, 1.826_215_811_702_844e302),
        (-176.000_000_000_000_03, -5.624_744_700_046_412e306),
    ] {
        let actual = xsf::rgamma(x);
        assert!((actual / expected - 1.0).abs() < 1e-15, "{actual:e} != {expected:e}");
    }
    assert_eq!(xsf::rgamma(-172.5), f64::NEG_INFINITY);
    assert_eq!(xsf::rgamma(-173.5), f64::INFINITY);
}

#[test]
fn test_rgamma_c64() {
    xsref::test("rgamma", "cd-cd", |x| xsf::rgamma(c64(x[0], x[1])));
    // Arb
    let (x, y, re, im) = (90.0, 725.0, 1.105_302_165_019_587_2e238, -5.325_580_622_568_477e237);
    let w = xsf::rgamma(c64(x, y));
    xsref::np_assert_allclose!([w.re, w.im], [re, im], rtol = 2e-14);
    let w = xsf::rgamma(c64(14.865_141_951_886_677, 509.696_014_603_364_86));
    assert!(w.re.is_finite());
    assert_eq!(w.im, f64::NEG_INFINITY);
    xsref::np_assert_allclose!([w.re], [1.797_693_134_862_315_5e308], rtol = 2e-14);
}

#[test]
fn test_rgamma_c64_negative_real_axis() {
    for im in [0.0_f64, -0.0] {
        for (x, expected, im_neg) in [
            (-0.5, -0.282_094_791_773_878_14, false),
            (-0.9, -0.094_602_330_550_059_98, true),
            (-169.1, 7.016_094_122_732_882e303, true),
        ] {
            let z = xsf::rgamma(c64(x, im));
            assert!((z.re / expected - 1.0).abs() <= 4.0 * f64::EPSILON);
            assert_eq!(z.im.to_bits(), if im_neg { -im } else { im }.to_bits());
        }

        let z = xsf::rgamma(c64(-DENORM_MIN, im));
        assert_eq!(z.re, -DENORM_MIN);
        assert_eq!(z.im.to_bits(), im.to_bits());

        // Regression test: exp(-loggamma(z)) lost accuracy and gave a nonzero imaginary part.
        let z = xsf::rgamma(c64(-2.5, im));
        xsref::np_assert_allclose!([z.re], [-1.057_855_469_152_043], rtol = 1e-14);
        assert_eq!(z.im, 0.0);
        assert_eq!(z.im.is_sign_negative(), im.is_sign_negative());
    }
}

#[test]
fn test_rgamma_c64_overflow_at_large_even_real_part() {
    let inf = f64::INFINITY;
    for (x, y, expected) in [
        (-9_007_199_254_740_992.0, DENORM_MIN, c64(inf, inf)),
        (-2.998_076_996_061_15e154, 1.268_434_288_203_711_7e-10, c64(inf, inf)),
        (-2.998_076_996_061_15e154, 8.333_333_333_333_334, c64(-inf, inf)),
        (-8.988_465_674_311_05e307, 10.0, c64(-inf, -inf)),
        (-9_007_199_254_740_992.0, 100.0, c64(-inf, -inf)),
        (-2.998_076_996_061_15e154, 1e3, c64(-inf, inf)),
        (-8.988_465_674_311_05e307, 1e6, c64(inf, -inf)),
        // just beyond and just within the distance to an axis where the phase decides the signs
        (-8.348_929_753_524_114e37, 17.755_558_405_385_173, c64(-inf, inf)),
        (-2.504_746_375_531_188_6e30, 0.044_882_626_305_321_416, c64(inf, -inf)),
    ] {
        assert_eq!(xsf::rgamma(c64(x, y)), expected);
        assert_eq!(xsf::rgamma(c64(x, -y)), expected.conj());
        assert_eq!(xsf::rgamma(c64(x, 0.0)), c64(0.0, 0.0));
    }
}

#[test]
fn test_rgamma_c64_unresolved_phase() {
    for z in [c64(426_364_106_138_368.0, 1e16), c64(0.0, -3e154), c64(10.0, -3e154)] {
        let w = xsf::rgamma(z);
        assert!(w.re == f64::INFINITY && w.im.is_nan(), "{z:?}: {w:?}");
    }

    // Arb at the binary64 input, where the phase spacing is still one radian.
    assert_eq!(xsf::rgamma(c64(10.0, 2.791e14)), c64(f64::INFINITY, f64::NEG_INFINITY));
}

#[test]
fn test_rgamma_c64_log_overflow() {
    // 1/Gamma overflows, and so does the imaginary part of its logarithm.
    let y = 8.988_465_674_311_05e307;
    for x in [10.0, -y] {
        for w in [xsf::rgamma(c64(x, y)), xsf::rgamma(c64(x, -y))] {
            assert!(w.re == f64::INFINITY && w.im.is_nan());
        }
    }
    let w = xsf::rgamma(c64(1e308, 1e307));
    assert_eq!((w.re.to_bits(), w.im.to_bits()), (0.0_f64.to_bits(), (-0.0_f64).to_bits()));
    // The sign of the real part of the logarithm is lost to cancellation.
    let w = xsf::rgamma(c64(2.229_373_124_571_598e303, 1e306));
    assert!(w.re.is_nan() && w.im.is_nan());
}

#[test]
fn test_rgamma_c64_near_nonpositive_integer() {
    for (x, re, im) in [
        (0.0, -5.772_156_649_015_329_4e-61, 1.0e-30),
        (-5.0, -2.047_341_202_118_160_8e-58, -1.2e-28),
        (-10.0, 8.534_039_795_205_319e-54, 3.6288e-24),
    ] {
        let result = xsf::rgamma(c64(x, 1e-30));
        assert!((result.re / re - 1.0).abs() <= 4.0 * f64::EPSILON);
        assert!((result.im / im - 1.0).abs() <= 4.0 * f64::EPSILON);
        assert_eq!(xsf::rgamma(c64(x, -1e-30)), result.conj());
    }
}

#[test]
fn test_loggamma_special_values() {
    assert_special_values(
        xsf::loggamma,
        0.0,
        &[
            // NaN, outside the real domain, and positive overflow limit.
            (f64::NAN, f64::NAN),
            (f64::NEG_INFINITY, f64::NAN),
            (f64::INFINITY, f64::INFINITY),
            // Pole at zero.
            (-0.0, f64::INFINITY),
            (0.0, f64::INFINITY),
        ],
    );
}
