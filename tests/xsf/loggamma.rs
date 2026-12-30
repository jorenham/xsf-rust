use core::f64::consts::PI;

use num_complex::{Complex64, c64};

use crate::DENORM_MIN;

xsref::tests! {
    test_loggamma_f64: "loggamma", "d-d", |x| xsf::loggamma(x[0]);
    test_loggamma_c64: "loggamma", "cd-cd", |x| xsf::loggamma(c64(x[0], x[1]));
}

/// `w` as `[re, im]`, to check each part on its own
fn parts(w: Complex64) -> [f64; 2] {
    [w.re, w.im]
}

#[test]
fn test_complex_gamma_family_at_positive_real_infinity() {
    for im in [0.0_f64, -0.0] {
        let z = c64(f64::INFINITY, im);
        xsref::assert_close(xsf::gamma(z), c64(f64::INFINITY, im), 0.0, z);
        xsref::assert_close(xsf::loggamma(z), c64(f64::INFINITY, im), 0.0, z);
        xsref::assert_close(xsf::rgamma(z), c64(0.0, -im), 0.0, z);
    }
}

#[test]
fn test_rgamma_f64_negative_infinity() {
    // it oscillates between 0 and unbounded values
    xsref::assert_nan(xsf::rgamma, &[f64::NEG_INFINITY]);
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
        xsref::assert_close(w, expected, 2e-15, z);
        assert_eq!(xsf::loggamma(z.conj()), w.conj());
    }
}

#[test]
fn test_loggamma_f64_overflow_boundary() {
    // Arb
    xsref::assert_cases(xsf::loggamma, f64::EPSILON, &[(2.55635e305, 1.795_138_077_913_508_1e308)]);
}

#[test]
fn test_loggamma_c64_stirling_overflow() {
    let x = 8.988_465_674_311_05e307;
    for y in [x, -x] {
        assert_eq!(xsf::loggamma(c64(-x, y)), c64(f64::NEG_INFINITY, f64::INFINITY.copysign(y)));
    }
    let z = c64(-6e307, 2.659_791_818_217_255_6e305);
    let w = xsf::loggamma(z);
    xsref::assert_close(parts(w), [f64::NEG_INFINITY, 8.224_587_161_873_372e290], 1e-13, z);
    assert_eq!(xsf::loggamma(z.conj()), w.conj());

    let z = c64(3.978_414_405_427_773e305, f64::MAX);
    let w = xsf::loggamma(z);
    xsref::assert_close(parts(w), [-2.901_477_737_953_569e292, f64::INFINITY], 1e-13, z);
    assert_eq!(xsf::loggamma(z.conj()), w.conj());
}

#[test]
fn test_loggamma_c64_subnormal_angle() {
    let x = 8.988_465_674_311_05e307;
    let z = c64(x, 1e-30);
    let w = xsf::loggamma(z);
    xsref::assert_close(
        parts(w),
        [f64::INFINITY, 7.090_895_657_128_241e-28],
        4.0 * f64::EPSILON,
        z,
    );
    assert_eq!(xsf::loggamma(z.conj()), w.conj());

    // Regression test: the imaginary part lost the (x - 1/2) arg(z) term when arg(z) underflowed.
    xsref::assert_cases(
        |z| xsf::loggamma(z).im,
        1e-15,
        &[
            (c64(1e100, 1e-300), 2.302_585_092_994_046e-298),
            (c64(x, -1e-30), -7.090_895_657_128_241e-28),
        ],
    );

    xsref::assert_cases(
        xsf::loggamma,
        0.0,
        &[
            (c64(x, DENORM_MIN), c64(f64::INFINITY, 709.0 * DENORM_MIN)),
            (c64(x, -DENORM_MIN), c64(f64::INFINITY, -709.0 * DENORM_MIN)),
        ],
    );
}

#[test]
fn test_loggamma_c64_negative_axis() {
    // the sign of the zero imaginary part selects the side of the branch cut
    let z = c64(-2.5, 0.0);
    let w = xsf::loggamma(z);
    assert_eq!(xsf::loggamma(z.conj()), w.conj());
    // mpmath: loggamma(-2.5 + 1e-30j)
    xsref::assert_close(w.re, -0.056_243_716_497_674_05, 1e-13, z);
    assert_eq!(w.im, -3.0 * PI);

    // a pole of gamma
    xsref::assert_nan(xsf::loggamma, &[c64(-2.0, 0.0)]);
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
fn test_rgamma_f64_reduction() {
    // Arb at the exact binary64 arguments.
    xsref::assert_cases(
        xsf::rgamma,
        3e-16,
        &[
            (-12.100_967_413_669_55, -61_397_578.030_573_376),
            (-29.025_683_099_397_5, 2.474_399_952_119_403_3e29),
            (24.786_880_948_955_485, 3.183_866_375_567_064e-24),
            (-167.875, 1.621_179_972_156_895_3e301),
        ],
    );
}

#[test]
fn test_rgamma_f64_near_overflow() {
    // no spurious overflow for `-178 < x < -170` (mpmath)
    xsref::assert_cases(
        xsf::rgamma,
        1e-15,
        &[
            (-170.917_162_917_922_44, -6.637_711_907_120_738e307),
            (-173.999_999_999_999_97, 1.826_215_811_702_844e302),
            (-176.000_000_000_000_03, -5.624_744_700_046_412e306),
        ],
    );
    xsref::assert_cases(xsf::rgamma, 0.0, &[(-172.5, f64::NEG_INFINITY), (-173.5, f64::INFINITY)]);
}

#[test]
fn test_rgamma_f64_subnormal_past_gamma_overflow() {
    // Arb references past MAXGAM, where Gamma(x) overflows but its reciprocal is representable.
    xsref::assert_cases(
        xsf::rgamma,
        0.0,
        &[(172.5, 6.148_558_251_064e-311), (175.0, 1.556_317_1e-316), (177.5, 3.8e-322)],
    );
}

#[test]
fn test_rgamma_c64() {
    xsref::test("rgamma", "cd-cd", |x| xsf::rgamma(c64(x[0], x[1])));
    let rgamma = |z| parts(xsf::rgamma(z));
    // Arb
    xsref::assert_cases(
        rgamma,
        2e-14,
        &[
            (c64(90.0, 725.0), [1.105_302_165_019_587_2e238, -5.325_580_622_568_477e237]),
            (c64(-150.3, 1e-3), [-6.623_443_672_888_878e262, 4.834_170_090_660_723e260]),
            (c64(150.3, 1e-3), [5.843_447_731_528_133e-262, -2.927_184_467_144_056_5e-264]),
            (c64(-70.0, -500.0), [f64::NEG_INFINITY, f64::NEG_INFINITY]),
            // The first Stirling correction changes the sign of the imaginary part.
            (c64(0.0, 500.161_443_595_661_24), [f64::INFINITY, f64::INFINITY]),
            (
                c64(14.865_141_951_886_677, 509.696_014_603_364_86),
                [1.797_693_134_862_315_5e308, f64::NEG_INFINITY],
            ),
        ],
    );
    xsref::assert_cases(
        rgamma,
        3e-13,
        &[(
            c64(2.967_744_041_764_514e-8, 461.241_152_199_848_84),
            [1.797_693_134_861_897e308, f64::INFINITY],
        )],
    );
    // Arb at the exact binary64 components.
    xsref::assert_cases(
        rgamma,
        1e-15,
        &[
            (
                c64(-18.118_204_053_559_005, 4.271_935_305_785_345),
                [-2.370_338_354_706_495e20, 5.474_789_308_259_097e20],
            ),
            (
                c64(-14.885_482_473_002_218, 14.661_232_750_040_625),
                [3.087_904_860_820_828_4e28, 5.844_093_940_725_061e27],
            ),
            (
                c64(13.922_018_624_706_794, -31.208_459_520_628_29),
                [4.523_115_127_948_797, 0.933_314_002_848_282_6],
            ),
            (
                c64(4.122_839_683_376_981, 29.062_528_042_420_19),
                [63_634_295_682_227.59, 116_012_570_730_113.81],
            ),
            (
                c64(-163.423_714_564_294_2, -12.889_118_032_542_958),
                [f64::NEG_INFINITY, -4.028_188_934_536_547e306],
            ),
        ],
    );
}

#[test]
fn test_rgamma_c64_negative_real_axis() {
    let rgamma = |z| parts(xsf::rgamma(z));
    for im in [0.0_f64, -0.0] {
        xsref::assert_cases(
            rgamma,
            4.0 * f64::EPSILON,
            &[
                (c64(-0.5, im), [-0.282_094_791_773_878_14, im]),
                (c64(-0.9, im), [-0.094_602_330_550_059_98, -im]),
                (c64(-169.1, im), [7.016_094_122_732_882e303, -im]),
            ],
        );
        xsref::assert_cases(rgamma, 0.0, &[(c64(-DENORM_MIN, im), [-DENORM_MIN, im])]);

        // Regression test: exp(-loggamma(z)) lost accuracy and gave a nonzero imaginary part.
        xsref::assert_cases(rgamma, 1e-14, &[(c64(-2.5, im), [-1.057_855_469_152_043, im])]);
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
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    xsref::assert_cases(
        |z| parts(xsf::rgamma(z)),
        0.0,
        &[
            (c64(426_364_106_138_368.0, 1e16), [inf, nan]),
            (c64(0.0, -3e154), [inf, nan]),
            (c64(10.0, -3e154), [inf, nan]),
        ],
    );

    // Arb at the binary64 input, where the phase spacing is still one radian.
    assert_eq!(xsf::rgamma(c64(10.0, 2.791e14)), c64(f64::INFINITY, f64::NEG_INFINITY));
}

#[test]
fn test_rgamma_c64_log_overflow() {
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    let y = 8.988_465_674_311_05e307;
    xsref::assert_cases(
        |z| parts(xsf::rgamma(z)),
        0.0,
        &[
            // 1/Gamma overflows, and so does the imaginary part of its logarithm.
            (c64(10.0, y), [inf, nan]),
            (c64(10.0, -y), [inf, nan]),
            (c64(-y, y), [inf, nan]),
            (c64(-y, -y), [inf, nan]),
            // Signed-zero underflow.
            (c64(1e308, 1e307), [0.0, -0.0]),
        ],
    );
    // The sign of the real part of the logarithm is lost to cancellation.
    xsref::assert_nan(xsf::rgamma, &[c64(2.229_373_124_571_598e303, 1e306)]);
}

#[test]
fn test_rgamma_c64_near_nonpositive_integer() {
    for (z, expected) in [
        (c64(0.0, 1e-30), [-5.772_156_649_015_329_4e-61, 1.0e-30]),
        (c64(-5.0, 1e-30), [-2.047_341_202_118_160_8e-58, -1.2e-28]),
        (c64(-10.0, 1e-30), [8.534_039_795_205_319e-54, 3.6288e-24]),
        (c64(-30.0, 1e-20), [9.065_736_555_460_067e-8, 2_652_528_598_121.910_6]),
    ] {
        let result = xsf::rgamma(z);
        xsref::assert_close(parts(result), expected, 4.0 * f64::EPSILON, z);
        assert_eq!(xsf::rgamma(z.conj()), result.conj());
    }
}

#[test]
fn test_rgamma_c64_near_negative_real_axis() {
    let rgamma = |z| parts(xsf::rgamma(z));
    // Arb
    xsref::assert_cases(
        rgamma,
        4.0 * f64::EPSILON,
        &[
            (c64(-3.3, 1e-300), [2.280_411_262_563_420_7, -8.255_894_805_994_738e-300]),
            (c64(-12.5, -1e-200), [-544_482_451.079_389_2, -1.396_704_015_704_354_3e-191]),
            (c64(-0.5, 0.5), [-0.631_560_257_597_339_8, 0.021_904_314_684_859_195]),
            (c64(-21.75, 1e-30), [1.163_194_907_939_008_2e20, 4.555_828_527_283_258e-12]),
            (c64(-100.3, -1e-100), [-9.586_411_074_454_544e157, -6.610_446_961_764_841e58]),
        ],
    );
    // Near a zero of the digamma function, where the imaginary part cancels
    xsref::assert_cases(
        rgamma,
        1e-14,
        &[(c64(-21.75, 1e-9), [1.163_194_907_939_008_2e20, 4_555_828_527.283_256])],
    );
    // Im/Re is subnormal
    xsref::assert_cases(
        rgamma,
        1e-13,
        &[(
            c64(-21.75, f64::MIN_POSITIVE),
            [1.163_194_907_939_008_2e20, 1.013_705_495_989_933_8e-289],
        )],
    );
}

#[test]
fn test_loggamma_special_values() {
    xsref::assert_cases(
        xsf::loggamma,
        0.0,
        &[
            // NaN, outside the real domain, and positive overflow limit.
            (f64::NAN, f64::NAN),
            (f64::NEG_INFINITY, f64::NAN),
            (f64::INFINITY, f64::INFINITY),
            // Pole at zero.
            (-0.0, f64::INFINITY),
        ],
    );
}
