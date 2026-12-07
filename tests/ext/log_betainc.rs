/// Compare finite log tails and preserve the sign of rounded zeros.
fn assert_log_tail(a: f64, b: f64, x: f64, got: f64, expected: f64, rtol: f64) {
    if expected == 0.0 {
        assert_eq!(got.to_bits(), expected.to_bits(), "a={a}, b={b}, x={x}");
    } else {
        xsref::np_assert_allclose!(&[got], &[expected], rtol = rtol, atol = 0.0);
    }
}

#[test]
fn test_log_betainc_tails() {
    // Arb at 2048 bits, with exact binary64 inputs.
    let deep_tail = -1_386.294_361_119_890_7;
    for (a, b, x, lower, upper) in [
        (2000.0, 1.0, 0.5, deep_tail, -0.0),
        (1.0, 2000.0, 0.5, -0.0, deep_tail),
        (1200.0, 900.0, 0.16, -926.468_406_659_336_9, -0.0),
        (2.0, 80.0, 0.75, -4.173_789_371_279_973e-47, -106.792_675_025_417_94),
        (0.001, 7000.0, 0.0001, -0.000_374_133_952_919_678_46, -7.891_083_722_932_034),
        (7.0, 3.0, 1e-20, -318.778_394_080_710_3, -3.599_999_999_999_998_5e-139),
        (1.0, 5e-324, 0.7, -744.254_445_162_518_9, -5e-324),
        (5e-324, 2.0, 0.5, -0.0, -746.084_374_708_510_4),
        (5e-324, 1.0, 5e-324, -3.676e-321, -737.827_439_566_894_1),
        // Arb evaluation of a ln(4 x (1 - x)); the omitted terms are below one ulp.
        (1e306, 1e306, 0.4999, -4.000_000_079_999_121e298, -0.0),
        (1e308, 1e308, 0.4999, -4.000_000_079_999_121e300, -0.0),
        // Arb integration in coordinates centered at the mean.
        (1e38, 1.6e308, 6.25e-271, -56_750.598_917_172_56, -0.0),
        // The swapped call uses the compensated Stirling prefactor.
        (
            34_951_766_806.012_59,
            86_711.007_896_685_91,
            0.999_997_791_965_852_7,
            -1.414_410_553_954_675_5e-248,
            -570.694_390_187_860_7,
        ),
    ] {
        for (got, expected) in
            [(xsf::log_betainc(a, b, x), lower), (xsf::log_betaincc(a, b, x), upper)]
        {
            assert_log_tail(a, b, x, got, expected, 5e-15);
        }
    }
    assert_eq!(xsf::log_betainc(1e306, 1e308, 5e-324), f64::NEG_INFINITY);

    // Arb integration in scaled coordinates.
    for (a, b, x, expected, rtol) in [
        (f64::MIN_POSITIVE, 1e308, 5e-309, -708.976_641_404_308_9, 5e-15),
        (1e36, 1.9e37, 0.05, -2.548_265_104_917_187_4e-29, 5e-14),
        (2.24e37, 4.256e38, 0.05, -5.041_287_266_413_95e-309, 1e-12),
    ] {
        assert_log_tail(a, b, x, xsf::log_betaincc(a, b, x), expected, rtol);
    }

    // Arb integration in coordinates centered at the mean.
    let x = 0.5 - 6.0 * f64::EPSILON;
    assert_log_tail(1e32, 1e32, x, xsf::log_betainc(1e32, 1e32, x), -714.523_644_585_669_3, 5e-15);
}

#[test]
fn test_log_betainc_edge_cases() {
    let inf = f64::INFINITY;
    let nan = f64::NAN;
    let tiny_negative = -5e-324;
    assert!(xsf::betaincc(1.0, 0.0, tiny_negative).is_nan());
    assert!(xsf::log_betaincc(1.0, 0.0, tiny_negative).is_nan());
    for (a, b, x) in [
        (1.0, 2.0, -0.0),
        (1.0, 2.0, 1.0),
        (1.0, 2.0, tiny_negative),
        (1.0, 2.0, 1.1),
        (1.0, 2.0, nan),
        (nan, 2.0, 0.5),
        (1.0, nan, 0.5),
        (-1.0, 2.0, 0.5),
        (0.0, 0.0, 0.5),
        (inf, inf, 0.5),
        (0.0, 1.0, 0.0),
        (0.0, 1.0, 0.5),
        (1.0, 0.0, 0.5),
        (1.0, 0.0, 1.0),
        (1.0, inf, 0.5),
        (inf, 1.0, 0.5),
    ] {
        xsref::assert_close(
            [xsf::log_betainc(a, b, x), xsf::log_betaincc(a, b, x)],
            [xsf::betainc(a, b, x).ln(), xsf::betaincc(a, b, x).ln()],
            0.0,
            (a, b, x),
        );
    }
}
