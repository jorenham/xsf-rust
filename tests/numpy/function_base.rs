#[test]
fn test_sinc() {
    // based on `numpy.lib.tests.test_function_base.TestSinc.test_simple`
    xsref::assert_close_atol(xsf::sinc(-0.01), xsf::sinc(0.01), 0.0, 1e-15, 0.01);
    assert_eq!(xsf::sinc(0.0), 1.0);
}

#[test]
fn test_sinc_large_or_near_int() {
    // mpmath reference values
    xsref::assert_cases(
        xsf::sinc,
        1e-15,
        &[
            (-9_781_324_477.118_902, -1.187_531_271_754_768_9e-11),
            (1.000_000_000_1, -1.000_000_082_640_371e-10),
            (2.999_999_75, 8.333_334_021_540_307e-8),
            (1e15 + 0.5, 3.183_098_861_837_905e-16),
        ],
    );
}
