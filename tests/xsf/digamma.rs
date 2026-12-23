use num_complex::c64;

#[test]
fn test_ln_sub_digamma() {
    // Arb references at 2048 bits, using the exact f64 inputs.
    xsref::assert_cases(
        xsf::ln_sub_digamma,
        f64::EPSILON,
        &[
            (6e-309, 1.666_666_666_666_666_4e308),
            (1e-300, 9.999_999_999_999_999e299),
            (0.125, 6.309_051_121_616_019),
            (0.4999, 1.270_656_389_839_086_8),
            (0.5, 1.270_362_845_461_478_2),
            (1.0, 0.577_215_664_901_532_9),
            (2.25, 0.238_383_749_592_594_17),
            (12.99, 0.038_984_711_317_759_62),
            (13.0, 0.038_954_344_152_391_386),
            (1e15, 5e-16),
            (1e300, 5e-301),
        ],
    );
}

#[test]
fn test_ln_sub_digamma_special_values() {
    xsref::assert_nan(xsf::ln_sub_digamma, &[0.0, -0.0, -1.0, f64::NEG_INFINITY, f64::NAN]);
    xsref::assert_cases(
        xsf::ln_sub_digamma,
        0.0,
        &[
            (f64::INFINITY, 0.0),
            (f64::from_bits(1), f64::INFINITY),
            (f64::MAX, 2.781_342_323_134e-309),
            // Correctly rounded Arb reference.
            (f64::EPSILON / 2.0, 9_007_199_254_740_956.0),
        ],
    );
}

xsref::tests! {
    test_digamma_f64: "digamma", "d-d", |x| xsf::digamma(x[0]);
    test_digamma_c64: "digamma", "cd-cd", |x| xsf::digamma(c64(x[0], x[1]));
}

#[test]
fn test_digamma_near_negative_pole() {
    // just above a negative integer (reference values from mpmath)
    xsref::assert_cases(
        xsf::digamma::<f64>,
        1e-15,
        &[(-0.999_999, -999_999.577_184_264_3), (-2.999_999_9, -9_999_998.760_247_82)],
    );
}

#[test]
fn test_digamma_just_above_negative_integers() {
    // Regression test for scipy/xsf#311: tan(pi * x) lost accuracy for x just above
    // a negative integer. Reference values from mpmath.
    xsref::assert_cases(
        xsf::digamma::<f64>,
        5e-16,
        &[
            (-0.999_999_999_9, -9_999_999_172.173_574),
            (-0.999_999_999_999_999_9, -9_007_199_254_740_992.0),
            (-1.999_999_999_999_999, -900_719_925_474_098.2),
            (-2.999_999_999_999, -999_911_107_319.013_9),
        ],
    );
}

#[test]
fn test_digamma_near_negative_zeros() {
    // Arb
    xsref::assert_cases(
        xsf::digamma::<f64>,
        f64::EPSILON,
        &[
            (-1.573, 0.004_953_643_917_733_909_5),
            (-1.5735, -1.517_909_507_335_986_5e-5),
            (-2.611, -0.003_029_107_034_414_292),
            (-3.635, 0.003_416_538_381_326_136_7),
            (-5.667, 0.002_114_584_319_314_453_4),
            (-146_080.917, 0.118_031_468_222_420_47),
        ],
    );
}

#[test]
fn test_digamma_c64_abs16() {
    // the forward recurrence boundary at |z| = 16 (reference values from mpmath)
    let z = c64(-1e-300, 16.0);
    let expected = c64(2.772_914_370_467_193_5, 1.602_046_326_794_896_6);
    xsref::assert_close(xsf::digamma(z), expected, 1e-15, z);
}
