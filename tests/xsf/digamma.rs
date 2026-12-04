use num_complex::c64;

#[test]
fn test_ln_sub_digamma() {
    // Arb references at 2048 bits, using the exact f64 inputs.
    let x = [6e-309, 1e-300, 0.125, 0.4999, 0.5, 1.0, 2.25, 12.99, 13.0, 1e15, 1e300];
    let expected = [
        1.666_666_666_666_666_4e308,
        9.999_999_999_999_999e299,
        6.309_051_121_616_019,
        1.270_656_389_839_086_8,
        1.270_362_845_461_478_2,
        0.577_215_664_901_532_9,
        0.238_383_749_592_594_17,
        0.038_984_711_317_759_62,
        0.038_954_344_152_391_386,
        5e-16,
        5e-301,
    ];
    xsref::np_assert_allclose!(x.map(xsf::ln_sub_digamma), expected, rtol = f64::EPSILON);
}

#[test]
fn test_ln_sub_digamma_special_values() {
    for x in [0.0, -0.0, -1.0, f64::NEG_INFINITY, f64::NAN] {
        assert!(xsf::ln_sub_digamma(x).is_nan(), "x = {x}");
    }
    assert_eq!(xsf::ln_sub_digamma(f64::INFINITY).to_bits(), 0);
    assert_eq!(xsf::ln_sub_digamma(f64::from_bits(1)), f64::INFINITY);
    assert_eq!(xsf::ln_sub_digamma(f64::MAX), 2.781_342_323_134e-309);
    // Correctly rounded Arb reference.
    assert_eq!(xsf::ln_sub_digamma(f64::EPSILON / 2.0), 9_007_199_254_740_956.0);
}

xsref::tests! {
    test_digamma_f64: "digamma", "d-d", |x| xsf::digamma(x[0]);
    test_digamma_c64: "digamma", "cd-cd", |x| xsf::digamma(c64(x[0], x[1]));
}

#[test]
fn test_digamma_near_negative_pole() {
    // just above a negative integer (reference values from mpmath)
    for (x, expected) in
        [(-0.999_999, -999_999.577_184_264_3), (-2.999_999_9, -9_999_998.760_247_82)]
    {
        let rel = ((xsf::digamma(x) - expected) / expected).abs();
        assert!(rel < 1e-15, "x = {x}: rel = {rel:e}");
    }
}

#[test]
fn test_digamma_just_above_negative_integers() {
    // Regression test for scipy/xsf#311: tan(pi * x) lost accuracy for x just above
    // a negative integer. Reference values from mpmath.
    let x =
        [-0.999_999_999_9, -0.999_999_999_999_999_9, -1.999_999_999_999_999, -2.999_999_999_999];
    let expected = [
        -9_999_999_172.173_574,
        -9_007_199_254_740_992.0,
        -900_719_925_474_098.2,
        -999_911_107_319.013_9,
    ];
    xsref::np_assert_allclose!(x.map(xsf::digamma), expected, rtol = 5e-16);
}

#[test]
fn test_digamma_c64_abs16() {
    // the forward recurrence boundary at |z| = 16 (reference values from mpmath)
    let w = xsf::digamma(c64(-1e-300, 16.0));
    let expected = c64(2.772_914_370_467_193_5, 1.602_046_326_794_896_6);
    let rel = (w - expected).norm() / expected.norm();
    assert!(rel < 1e-15, "rel = {rel:e}");
}
