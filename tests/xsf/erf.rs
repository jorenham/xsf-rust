use core::f64::consts::LN_2;

use num_complex::{Complex64, c64};

use crate::DENORM_MIN;

/// `f(z)` as `[re, im]`, to check each part on its own
fn parts(f: fn(Complex64) -> Complex64) -> impl Fn(Complex64) -> [f64; 2] {
    move |z| {
        let w = f(z);
        [w.re, w.im]
    }
}

fn erfdiff_and_ln((a, b): (f64, f64)) -> [f64; 2] {
    [xsf::erfdiff(a, b), xsf::erfdiff_ln(a, b)]
}

xsref::tests! {
    // erf
    test_erf_f64: "erf", "d-d", |x| xsf::erf(x[0]);
    test_erf_c64: "erf", "cd-cd", |x| xsf::erf(c64(x[0], x[1]));

    // erfc
    test_erfc_f64: "erfc", "d-d", |x| xsf::erfc(x[0]);
    test_erfc_c64: "erfc", "cd-cd", |x| xsf::erfc(c64(x[0], x[1]));

    // erfcx
    test_erfcx_f64: "erfcx", "d-d", |x| xsf::erfcx(x[0]);
    test_erfcx_c64: "erfcx", "cd-cd", |x| xsf::erfcx(c64(x[0], x[1]));

    // erfi
    test_erfi_f64: "erfi", "d-d", |x| xsf::erfi(x[0]);
    test_erfi_c64: "erfi", "cd-cd", |x| xsf::erfi(c64(x[0], x[1]));
}

#[test]
fn test_erfdiff() {
    // Arb at the exact f64 endpoints.
    let cases = [
        ((0.0, 1e-20), [1.128_379_167_095_512_5e-20, -45.930_919_622_245_67]),
        ((-1e-20, 1e-20), [2.256_758_334_191_025e-20, -45.237_772_441_685_72]),
        ((1.0, 1.001), [4.146_925_283_614_096_7e-4, -7.787_973_207_846_974]),
        ((0.9, 1.4), [0.155_376_907_339_816_66, -1.861_901_453_507_755_8]),
        ((12.34, 12.35), [7.370_524_073_643_755e-69, -156.880_882_603_873_46]),
        ((26.65, 26.66), [3.134_144_112_732e-311, -714.961_607_794_630_3]),
        ((27.0, 27.01), [2.186_6e-319, -733.742_296_272_024_5]),
        ((-0.5, 0.25), [0.796_826_267_981_283_4, -0.227_118_606_411_162_77]),
        ((-1e-12, 5.0), [0.999_999_999_999_590_9, -4.090_806_273_326_06e-13]),
        ((30.0, 31.0), [0.0, -903.974_117_110_643_9]),
        ((1e150, 2e150), [0.0, -9.999_999_999_999_999e299]),
        ((0.0, 20.0), [1.0, -5.395_865_611_607_901e-176]),
        ((-2e-323, 2e-323), [4.4e-323, -742.239_848_142_066_2]),
    ];
    xsref::assert_cases(erfdiff_and_ln, 2e-15, &cases);
    for ((a, b), _) in cases {
        let [difference, log] = erfdiff_and_ln((a, b));
        assert_eq!(xsf::erfdiff(b, a).to_bits(), (-difference).to_bits());
        assert_eq!(xsf::erfdiff(-b, -a).to_bits(), difference.to_bits());
        assert_eq!(xsf::erfdiff_ln(b, a), log);
        assert_eq!(xsf::erfdiff_ln(-b, -a), log);
    }
}

#[test]
fn test_erfdiff_ln_near_one() {
    let (a, b) = (-0.4264, 0.5301);
    assert!((xsf::erfdiff(a, b) - 1.000_054_353_476_659).abs() < 2e-15);
    assert!((xsf::erfdiff_ln(a, b) - 5.435_199_956_24e-5).abs() < 1e-15);
    assert!((xsf::erfdiff_ln(-1e-13, 5.25) + 2.65e-16).abs() < 1e-18);
}

#[test]
fn test_erfdiff_endpoints() {
    let inf = f64::INFINITY;
    xsref::assert_cases(
        erfdiff_and_ln,
        0.0,
        &[
            ((0.0, -0.0), [0.0, -inf]),
            ((1.0, 1.0), [0.0, -inf]),
            ((inf, inf), [0.0, -inf]),
            ((-inf, -inf), [0.0, -inf]),
        ],
    );
    xsref::assert_nan(erfdiff_and_ln, &[(f64::NAN, 1.0), (inf, f64::NAN)]);
    // Arb, using erfc for the infinite endpoints.
    let cases = [
        ((-inf, -8.5), [2.762_324_071_333_771_6e-33, -74.969_235_688_572_65]),
        ((-inf, -30.0), [0.0, -903.974_117_110_643_9]),
        ((-1e-20, inf), [1.0, 1.128_379_167_095_512_5e-20]),
    ];
    xsref::assert_cases(erfdiff_and_ln, 2e-15, &cases);
    for ((a, b), _) in cases {
        assert_eq!(xsf::erfdiff(a, b), xsf::erfdiff(-b, -a));
        assert_eq!(xsf::erfdiff_ln(a, b), xsf::erfdiff_ln(-b, -a));
    }
    assert_eq!(xsf::erfdiff(-inf, inf), 2.0);
    assert_eq!(xsf::erfdiff(inf, -inf), -2.0);
    assert_eq!(xsf::erfdiff_ln(-inf, inf), LN_2);
    assert_eq!(xsf::erfdiff_ln(1e155, 2e155), -inf);
}

#[test]
fn test_erfc_f64_tail() {
    // mpmath and Arb, at the f64 values of x, where rounding x^2 would cost ~x^2 ulp
    xsref::assert_cases(
        xsf::erfc,
        2e-15,
        &[
            (10.5, 7.035_928_090_177_523e-50),
            (15.3, 7.976_560_125_420_7e-104),
            (20.1, 9.735_977_140_428_878e-178),
            (25.7, 3.118_899_933_007_384e-289),
            (26.5, 2.210_907_664_263_734e-307),
        ],
    );
}

#[test]
fn test_erfc_f64_subnormal() {
    // mpmath
    let x = [26.65, 26.7, 27.0, 27.2, 27.3];
    let desired = [7.580_711_477_038_6e-311, 5.253_110_413_596e-312, 5.237_05e-319, 1e-323, 0.0];
    xsref::assert_close_atol(x.map(xsf::erfc), desired, 1e-12, 5e-324, x);
    xsref::assert_close(x.map(|x| xsf::erfc(-x)), [2.0; 5], 0.0, x.map(|x| -x));
}

#[test]
fn test_erfcx_f64_negative() {
    xsref::assert_cases(
        xsf::erfcx,
        3e-16,
        &[
            // Arb at the exact f64 inputs.
            (-6.1, 2.891_529_765_367_185_6e16),
            (-26.6, 3.894_337_719_605_585e307),
            (-26.628_735_713_751_49, 1.797_693_134_862_248_4e308),
            (-26.628_735_713_751_492, f64::INFINITY),
        ],
    );
}

#[test]
fn test_erfi_f64_near_overflow() {
    let inf = f64::INFINITY;
    xsref::assert_cases(
        xsf::erfi,
        1e-13,
        &[
            // mpmath
            (26.65, 5.912_168_581_618_709e306),
            (26.7, 8.499_867_261_268_985e307),
            (26.71, 1.449_459_118_932_731e308),
            (-26.65, -5.912_168_581_618_709e306),
            (-26.7, -8.499_867_261_268_985e307),
            (-26.71, -1.449_459_118_932_731e308),
            (26.72, inf),
            (-26.72, -inf),
            (1e200, inf),
        ],
    );
}

#[test]
fn test_complex_erf_axis_near_overflow() {
    // The exact f64 inputs were evaluated with mpmath and Arb.
    for (y, expected) in [
        (26.672_633_112_078_042, 1.974_735_818_006_546e307),
        (26.675_331_171_194_614, 2.280_213_994_097_188_6e307),
        (26.704_663_756_633_916, 1.090_195_355_963_869_6e308),
        (26.714_033_109_640_933, 1.797_693_134_861_981e308),
    ] {
        for sign in [-1.0, 1.0] {
            let y = sign * y;
            let expected = sign * expected;
            let w = xsf::erf(c64(-0.0, y));
            let wc = xsf::erfc(c64(-0.0, y));
            let wi = xsf::erfi(c64(y, -0.0));
            assert_eq!(w.re.to_bits(), (-0.0f64).to_bits());
            assert_eq!(wc.re, 1.0);
            assert_eq!(wi.im.to_bits(), (-0.0f64).to_bits());
            xsref::assert_close([w.im, -wc.im, wi.re, xsf::erfi(y)], [expected; 4], 2e-15, y);
        }
    }

    for y in [26.714_033_109_640_937, f64::INFINITY] {
        assert_eq!(xsf::erf(c64(0.0, y)), c64(0.0, f64::INFINITY));
        assert_eq!(xsf::erfc(c64(0.0, -y)), c64(1.0, f64::INFINITY));
        assert_eq!(xsf::erfi(c64(-y, 0.0)), c64(f64::NEG_INFINITY, 0.0));
        assert_eq!(xsf::erfi(y), f64::INFINITY);
    }

    let small = 4.535_741_165_306_302e299;
    let large = 8.499_867_261_268_985e307;
    let companion = 4.499_169_622_955_838e306;
    let inf = f64::INFINITY;
    xsref::assert_cases(
        parts(xsf::erf),
        1e-14,
        &[(c64(1e-10, 26.7), [small, large]), (c64(1e-10, 27.0), [companion, inf])],
    );
    xsref::assert_cases(
        parts(xsf::erfi),
        1e-14,
        &[(c64(26.7, 1e-10), [large, small]), (c64(27.0, 1e-10), [inf, companion])],
    );
}

#[test]
fn test_complex_erfc_underflow_signs() {
    for (y, negative_re) in [(0.03125, true), (DENORM_MIN, false)] {
        let z = c64(40.0, y);
        let value = xsf::erfc(z);
        assert_eq!(value, c64(0.0, 0.0));
        assert_eq!(value.re.is_sign_negative(), negative_re);
        assert!(value.im.is_sign_negative());

        let conjugate = xsf::erfc(z.conj());
        assert_eq!(conjugate, c64(0.0, 0.0));
        assert_eq!(conjugate.re.to_bits(), value.re.to_bits());
        assert_eq!(conjugate.im.to_bits(), 0);

        let reflected = xsf::erfc(-z);
        assert_eq!(reflected.re.to_bits(), 2.0_f64.to_bits());
        assert_eq!(reflected.im.to_bits(), 0);
        assert_eq!(xsf::erfc(-z.conj()).im.to_bits(), value.im.to_bits());
    }
}

#[test]
fn test_complex_gaussian_underflow_wide_phase() {
    // Signs from the leading terms at the exact binary64 coordinates.
    for (z, tail, cdf) in [
        (c64(1e8, 9.1e7), c64(0.0, -0.0), c64(-0.0, 0.0)),
        (c64(1e200, 1e190), c64(-0.0, 0.0), c64(-0.0, -0.0)),
    ] {
        let bits = |w: num_complex::Complex64| (w.re.to_bits(), w.im.to_bits());
        assert_eq!(bits(xsf::erfc(z)), bits(tail));
        assert_eq!(bits(xsf::erfc(z.conj())), bits(tail.conj()));
        assert_eq!(bits(xsf::erfc(-z)), bits(c64(2.0, -tail.im)));
        assert_eq!(bits(xsf::ndtr(-z)), bits(cdf));
        assert_eq!(bits(xsf::ndtr(-z.conj())), bits(cdf.conj()));
        assert_eq!(bits(xsf::ndtr(z)), bits(c64(1.0, -cdf.im)));
    }
}

#[test]
fn test_complex_erfc_underflow_recentered_phase() {
    // Signs from the leading terms at the exact binary64 coordinates.
    let bits = |w: num_complex::Complex64| (w.re.to_bits(), w.im.to_bits());
    for (z, expected) in [
        (c64(-11_347_509_302.992_588, 172_748.156_114_021_35), c64(2.0, -0.0)),
        (c64(174_188_969_231_383.62, -6.154_904_348_482_96), c64(-0.0, -0.0)),
        (c64(1252.0, 1251.7), c64(-0.0, 0.0)),
    ] {
        assert_eq!(bits(xsf::erfc(z)), bits(expected));
        assert_eq!(bits(xsf::erfc(z.conj())), bits(expected.conj()));
    }
    let z = c64(1_431.718_482_317_336, 1_431.382_978_331_110_5);
    assert_eq!(bits(xsf::erfc(z)), bits(c64(-0.0, 0.0)));
}

#[test]
fn test_complex_erfc_overflow_signs() {
    for (z, expected) in [
        (
            c64(-0.686_256_021_888_918, 777.639_300_098_700_8),
            c64(f64::NEG_INFINITY, f64::NEG_INFINITY),
        ),
        (
            c64(148.186_901_700_005_93, 21_603_009_296_368.42),
            c64(f64::NEG_INFINITY, f64::INFINITY),
        ),
        (c64(-78_937.031_298_532_31, 56_581_067_547.780_93), c64(f64::INFINITY, f64::INFINITY)),
        (c64(15.953_961_398_340_361, -2_903_588.443_042_992_6), c64(f64::INFINITY, f64::INFINITY)),
        (c64(1278.0, 1278.556), c64(f64::NEG_INFINITY, f64::INFINITY)),
        (c64(1200.0, 1_200.591_375_642_466_1), c64(f64::INFINITY, f64::NEG_INFINITY)),
    ] {
        assert_eq!(xsf::erfc(z), expected);
        assert_eq!(xsf::erfc(z.conj()), expected.conj());
        assert_eq!(xsf::erfc(-z), -expected);
        assert_eq!(xsf::erfc(-z.conj()), -expected.conj());
    }
}

#[test]
fn test_complex_erf_mixed_overflow() {
    // Arb at the exact binary64 input.
    xsref::assert_cases(
        parts(xsf::erf),
        2e-15,
        &[(c64(100.0, 103.52), [7.091_972_038_792_896e307, f64::INFINITY])],
    );
}

#[test]
fn test_wofz_reflection_mixed_overflow() {
    // Arb at the exact binary64 input.
    xsref::assert_cases(
        parts(xsf::wofz),
        2e-15,
        &[(c64(2e7, -20_000_000.000_017_732), [1.224_382_816_843_930_8e308, f64::INFINITY])],
    );
}

#[test]
fn test_erf_overflowing_faddeeva_denominator() {
    // Arb at the exact binary64 inputs.
    let inf = f64::INFINITY;
    assert_eq!(xsf::erf(c64(1e308, 1.000_000_000_000_000_2e308)), c64(-inf, inf));
    assert_eq!(xsf::erf(c64(9e307, 1e308)), c64(inf, inf));
}

#[test]
fn test_wofz_near_overflow_threshold() {
    // Regression test: wofz returned 0 when the denominator of i / (sqrt(pi) z) overflowed.
    // Reference values from mpmath using i / (sqrt(pi) z) * (1 + O(1 / z^2)) for large |z|.
    xsref::assert_cases(
        xsf::wofz,
        1e-14, // the results are subnormal, with ~49 bits of precision
        &[
            (c64(1e308, 9e307), c64(2.805_362_570_126_965e-309, 3.117_069_522_363_293e-309)),
            (c64(9e307, 1e308), c64(3.117_069_522_363_293e-309, 2.805_362_570_126_965e-309)),
        ],
    );
}

#[test]
fn test_complex_error_functions_overflow_cancellation() {
    // Arb at the exact binary64 inputs.
    let inf = f64::INFINITY;
    for (z, expected) in [
        (c64(2.984_057_726_100_644_5, 28.442_925_306_655_76), c64(-inf, inf)),
        (c64(100.000_773_830_366_64, 103.667_738_472_485_78), c64(-inf, inf)),
        (c64(5.010_064_842_476_258, 27.765_079_150_603_84), c64(inf, -inf)),
        (c64(45.002_933_119_174_81, 52.573_757_712_381_51), c64(inf, inf)),
    ] {
        assert_eq!(xsf::erf(z), expected, "erf({z:?})");
        assert_eq!(xsf::erfi(c64(z.im, z.re)), c64(expected.im, expected.re), "erfi at {z:?}");
    }
}

#[test]
fn test_complex_erfc_overflow_exponent_range() {
    for (z, expected) in [
        (c64(-11.443_961_205_562_948, 29.224_816_573_696_327), c64(f64::INFINITY, f64::INFINITY)),
        (
            c64(208.485_367_286_785_53, -412.523_131_637_695_6),
            c64(f64::NEG_INFINITY, f64::INFINITY),
        ),
    ] {
        assert_eq!(xsf::erfc(z), expected);
        assert_eq!(xsf::erfc(z.conj()), expected.conj());
        assert_eq!(xsf::erfc(-z), -expected);
        assert_eq!(xsf::erfc(-z.conj()), -expected.conj());
    }
}

#[test]
fn test_complex_erfc_overflow_phase_signs() {
    for (z, expected) in [
        (
            c64(22_254_854.105_771_724, 108_004_952.648_255_74),
            c64(f64::NEG_INFINITY, f64::NEG_INFINITY),
        ),
        (
            c64(-98_072_459.290_448_9, -179_629_882.932_427_44),
            c64(f64::NEG_INFINITY, f64::INFINITY),
        ),
        (c64(1e-30, -8.988_465_674_311_05e307), c64(f64::NEG_INFINITY, f64::INFINITY)),
    ] {
        assert_eq!(xsf::erfc(z), expected);
        assert_eq!(xsf::erfc(z.conj()), expected.conj());
        assert_eq!(xsf::erfc(-z), -expected);
        assert_eq!(xsf::erfc(-z.conj()), -expected.conj());
    }
}

#[test]
fn test_complex_erfc_near_component_overflow() {
    let actual = xsf::erfc(c64(13.411_601_942_156_58, 29.896_363_007_581_32));
    assert!(!actual.re.is_infinite());
    assert_eq!(actual.im, f64::INFINITY);
}

#[test]
fn test_complex_erfc_rescales_finite_overflow_companion() {
    let x = 63.495_043_197_677_92;
    let y = 68.897_756_302_938_25;
    let y_over = 68.897_756_302_938_65;
    let re = 1.797_693_134_861_679_2e308;
    let inf = f64::INFINITY;
    // Arb at the exact binary64 inputs, including the actual two-component overflow nearby.
    xsref::assert_cases(
        parts(xsf::erfc),
        2e-15,
        &[
            (c64(-x, -y), [re, -inf]),
            (c64(-x, y), [re, inf]),
            (c64(x, -y), [-re, -inf]),
            (c64(x, y), [-re, inf]),
            (c64(-x, -y_over), [inf, -inf]),
            (c64(-x, y_over), [inf, inf]),
            (c64(x, -y_over), [-inf, -inf]),
            (c64(x, y_over), [-inf, inf]),
        ],
    );

    // Arb at the exact binary64 inputs. Use componentwise condition number times epsilon.
    for (z, re, im, rtol) in [
        (
            c64(399.789_557_723_586_7, 400.685_326_346_863_46),
            1.795_685_372_057_100_6e308,
            f64::NEG_INFINITY,
            1.5e-10,
        ),
        (
            c64(400.0, 400.899_613_369_731_24),
            3.556_498_518_822_336_7e307,
            f64::NEG_INFINITY,
            3.3e-8,
        ),
        (
            c64(-400.0, -400.899_613_369_731_24),
            -3.556_498_518_822_336_7e307,
            f64::INFINITY,
            3.3e-8,
        ),
        (c64(-601.0, -601.597), -1.720_345_756_680_622e308, f64::INFINITY, 6e-10),
    ] {
        xsref::assert_close(parts(xsf::erfc)(z), [re, im], rtol, z);
    }
}

#[test]
fn test_complex_erfc_rescales_nan_companion() {
    let x = 13.411_601_942_156_58;
    let inf = f64::INFINITY;
    xsref::assert_cases(
        parts(xsf::erfc),
        2e-15,
        &[
            // Arb at the exact binary64 inputs.
            (c64(x, 29.896_363_007_581_32), [7.349_056_666_811_188e307, inf]),
            (
                c64(x, 29.896_363_007_581_318),
                [7.349_056_666_807_914e307, 1.797_693_134_862_006_4e308],
            ),
            (
                c64(x, 29.896_363_007_581_11),
                [7.349_056_666_618_002e307, 1.797_693_134_843_931_6e308],
            ),
            (
                c64(-36.088_703_318_231_68, 44.909_029_817_434_586),
                [-1.797_693_134_862_158e308, -3.409_022_451_000_588e307],
            ),
            (
                c64(50.149_973_482_398_91, 56.836_113_599_097_594),
                [-inf, -1.587_012_934_191_036_6e308],
            ),
        ],
    );
}

#[test]
fn test_complex_erfc_rescales_infinite_companion() {
    let (x, y) = (63.495_043_197_677_92, 68.897_469_852_466_05);
    let re = 1.794_691_780_639_764_7e308;
    let inf = f64::INFINITY;
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        parts(xsf::erfc),
        2e-15,
        &[
            (c64(-x, -y), [re, -inf]),
            (c64(-x, y), [re, inf]),
            (c64(x, -y), [-re, -inf]),
            (c64(x, y), [-re, inf]),
        ],
    );
}

#[test]
fn test_complex_erfc_overflow_shared_with_ndtr() {
    // Arb at the exact binary64 inputs: a small phase, and both components just above MAX.
    for (z, expected) in [
        (c64(1e-30, 300.0), c64(f64::NEG_INFINITY, f64::NEG_INFINITY)),
        (c64(-250.0, -251.435_876_517_254_4), c64(f64::NEG_INFINITY, f64::NEG_INFINITY)),
    ] {
        assert_eq!(xsf::erfc(z), expected);
        assert_eq!(xsf::erfc(z.conj()), expected.conj());
        assert_eq!(xsf::erfc(-z), -expected);
        assert_eq!(xsf::erfc(-z.conj()), -expected.conj());
    }
}

#[test]
fn test_complex_erfc_phase_product_overflow() {
    let z = c64(5.0, 8.988_465_674_311_05e307);
    let expected = c64(f64::INFINITY, f64::NEG_INFINITY);
    assert_eq!(xsf::erfc(z), expected);
    assert_eq!(xsf::erfc(z.conj()), expected.conj());
    assert_eq!(xsf::erfc(-z), -expected);
    assert_eq!(xsf::erfc(-z.conj()), -expected.conj());
}

#[test]
fn test_complex_erf_overflow_phase() {
    // The signs at the exact f64 inputs agree in mpmath and Arb.
    for (z, expected) in [
        (
            c64(9.569_339_454_174_042e-8, 2.860_739_775_716_457_3e25),
            c64(f64::INFINITY, f64::NEG_INFINITY),
        ),
        (
            c64(-15_587_454_079_821.066, 1.024_736_831_829_340_5e46),
            c64(f64::INFINITY, f64::NEG_INFINITY),
        ),
        (
            c64(165_111.046_468_009_44, -129_479_747_721.267_38),
            c64(f64::NEG_INFINITY, f64::NEG_INFINITY),
        ),
    ] {
        assert_eq!(xsf::erf(z), expected);
        assert_eq!(xsf::erfi(c64(z.im, -z.re)), c64(expected.im, -expected.re));
    }
}

#[test]
fn test_complex_erf_phase_product_overflow() {
    for (z, expected) in [
        (c64(-2.5, -8.988_465_674_311_05e307), c64(f64::INFINITY, f64::NEG_INFINITY)),
        (c64(10.0, -8.988_465_674_311_05e307), c64(f64::NEG_INFINITY, f64::NEG_INFINITY)),
    ] {
        assert_eq!(xsf::erf(z), expected);
        assert_eq!(xsf::erf(z.conj()), expected.conj());
        assert_eq!(xsf::erfi(c64(z.im, -z.re)), c64(expected.im, -expected.re));
    }
}

#[test]
fn test_complex_erf_finite_diagonal_tail() {
    // Arb at the exact f64 inputs.
    for (a, re, im) in [
        (1_000_000_002.0, 1.000_000_000_189_617_2, -3.509_989_022_317_001e-10),
        (8192.1, 1.000_048_622_904_690_5, -2.710_848_962_662_081_5e-6),
    ] {
        for sx in [-1.0, 1.0] {
            for sy in [-1.0, 1.0] {
                let z = c64(sx * a, sy * a);
                let erf = xsf::erf(z);
                let erfi = xsf::erfi(z);
                assert_eq!(erf.re, sx * re);
                assert_eq!(erfi.im, sy * re);
                xsref::assert_close([erf.im, erfi.re], [sy * im, sx * im], 2e-15, z);
            }
        }
    }
}

#[test]
fn test_gaussian_at_maxlog() {
    // Arb at the exact binary64 inputs. The Gaussian overflows before the final scaling.
    let z = c64(2.145_096_507_269_399, 26.727_965_727_284_285);
    let e = c64(3.772_950_554_722_455_4e306, 3.032_269_155_776_999_8e305);
    xsref::assert_close(xsf::erf(z), e, 2e-15, z);
    xsref::assert_close(xsf::erfc(z), -e, 2e-15, z);
    let d = c64(1.593_164_059_816_575_5e308, 9.225_417_782_432_307e293);
    xsref::assert_cases(xsf::dawsn, 2e-15, &[(z, d), (z.conj(), d.conj())]);
    xsref::assert_cases(
        parts(xsf::wofz),
        2e-15,
        &[(z.conj(), [2.081_953_846_689_819_3e294, f64::INFINITY])],
    );
}

#[test]
fn test_complex_gaussian_phase() {
    // Arb at the exact binary64 inputs.
    let z = c64(70.1, 70.3);
    let tail = c64(887_285_429.885_326_5, 8_859_195_868.751_667);
    xsref::assert_cases(
        xsf::erfc,
        2e-15,
        &[
            (z, tail),
            // Exact phase, inexact exponent.
            (c64(64.0, 68.1), c64(-9.523_177_706_901_362e232, -2.979_763_793_298_511_6e232)),
            // Zero exponent, inexact phase.
            (c64(999.9, 999.9), c64(-2.393_356_176_981_356e-4, -3.192_260_029_458_766e-4)),
        ],
    );
    xsref::assert_close(xsf::erf(z), 1.0 - tail, 2e-15, z);
    xsref::assert_close(
        xsf::dawsn(z),
        c64(-1_073_535_836_948.429_2, -880_538_176_905.028_6),
        2e-15,
        z,
    );
    let w = c64(-1_987_161_869_303.790_5, -2_422_710_947_086.109_4);
    xsref::assert_close(xsf::wofz(z.conj()), w, 2e-15, z.conj());
    let rotated = c64(-70.3, 70.1);
    xsref::assert_close(xsf::erfcx(rotated), w.conj(), 2e-15, rotated);
}

#[test]
fn test_complex_erf_near_diagonal() {
    let x = 6.8e7_f64;
    let y = x.next_up();
    let z = c64(x, y);
    let tail = -3.556_140_239_427_404_4e-9;
    xsref::assert_cases(|z| xsf::erf(z).im, 2e-15, &[(z, tail)]);
    xsref::assert_cases(|z| xsf::erfi(z).re, 2e-15, &[(c64(y, -x), tail)]);
    xsref::assert_cases(
        parts(xsf::erfc),
        2e-15,
        &[
            (z, [-4.437_454_906_880_593e-8, -tail]),
            (c64(6.077e9, 6.077e9), [4.702_148_612_136_161e-11, 4.581_076_780_296_498e-11]),
            (c64(1.3e307, 1.3e307), [2.604_809_756_297_391e-308, -1.622_472_923_489_397e-308]),
        ],
    );
}

#[test]
fn test_complex_erf_diagonal_phase() {
    let boundary = f64::from_bits(0x5fe6_a09e_667f_3bcd);
    let boundary_tail = 4.162_221_635_295_825e-155_f64;
    let ulp = boundary_tail.next_up() - boundary_tail;
    // Arb at the exact inputs, including a finite square just before overflow.
    let finite_square = f64::from_bits(0x5fe6_a09e_667f_3bcb);
    for (x, tail, atol) in [
        (2.0_f64.powi(55), -1.101_181_121_889_039_2e-17, 8.0e-33),
        (36_028_797_018_963_976.0, -1.104_582_757_127_772_3e-17, 8.0e-33),
        (2.0_f64.powi(82), 4.273_248_405_561_108e-27, 4.0e-42),
        (4.777_560_510_820_643_5e25, 5.534_338_826_722_963e-27, 4.0e-42),
        (2.0_f64.powi(86), 5.137_282_552_751_807e-27, 4.0e-42),
        (finite_square, 3.462_935_624_014_001_4e-155, 4.0 * ulp),
        (8.988_465_674_311_05e307, -1.427_172_851_852_344e-309, 0.0),
        (boundary, boundary_tail, 4.0 * ulp),
    ] {
        for sx in [-1.0, 1.0] {
            for sy in [-1.0, 1.0] {
                let z = c64(sx * x, sy * x);
                let erf = xsf::erf(z);
                let erfi = xsf::erfi(z);
                assert_eq!(erf.re, sx);
                assert_eq!(erfi.im, sy);
                xsref::assert_close_atol(erf.im, sy * tail, 0.0, atol, z);
                xsref::assert_close_atol(erfi.re, sx * tail, 0.0, atol, z);
            }
        }
    }
}

#[test]
fn test_complex_erfc_overrange_diagonal() {
    let x = 8.988_465_674_311_05e307;
    let r = f64::from_bits(0x0003_05a4_7c24_0ed3);
    let i = f64::from_bits(0x0001_06b8_2891_590f);
    let tol = 2.0 * DENORM_MIN;
    for sy in [-1.0, 1.0] {
        let z = c64(x, sy * x);
        let right = xsf::erfc(z);
        assert!(right.re.is_subnormal() && right.im.is_subnormal());
        xsref::assert_close_atol([right.re, right.im], [r, sy * i], 0.0, tol, z);
        let left = xsf::erfc(c64(-x, sy * x));
        assert_eq!(left, c64(2.0, right.im));
    }

    let x = f64::from_bits(0x5fe6_a09e_667f_3bcd);
    let r = f64::from_bits(0x9fb5_3a53_34fc_2b35);
    let i = f64::from_bits(0x9fe1_dba6_454b_b024);
    xsref::assert_cases(parts(xsf::erfc), 4.0 * f64::EPSILON, &[(c64(x, x), [r, i])]);
}

// erf_zeros (from `scipy.speceial.tests.test_basic.TestErf.test_erf_zeros`)

#[test]
fn test_erf_zeros() {
    let erz = xsf::erf_zeros::<5>();
    let erzr = [
        c64(1.450_616_16, 1.880_943_00),
        c64(2.244_659_28, 2.616_575_14),
        c64(2.839_741_05, 3.175_628_10),
        c64(3.335_460_74, 3.646_174_38),
        c64(3.769_005_57, 4.060_697_23),
    ];
    xsref::assert_close_atol(erz, erzr, 0.0, 1.5e-4, 5);
}

#[test]
fn test_erf_zeros_large() {
    // Zeros from mpmath.findroot of mpmath.erf, starting at the asymptotic estimates.
    let erz = xsf::erf_zeros::<1000>();
    xsref::assert_cases(
        |k: usize| erz[k],
        1e-15,
        &[
            (76, c64(15.481_740_840_635_416, 15.599_573_700_766_374)),
            (99, c64(17.659_970_331_721_766, 17.767_043_069_336_868)),
            (399, c64(35.411_898_828_807_104, 35.475_194_975_359_294)),
            (999, c64(56.024_353_733_827_17, 56.068_470_016_470_09)),
        ],
    );
}

xsref::tests! {
    // dawsn
    test_dawsn_f64: "dawsn", "d-d", |x| xsf::dawsn(x[0]);
    test_dawsn_c64: "dawsn", "cd-cd", |x| xsf::dawsn(c64(x[0], x[1]));

    // wofz
    test_wofz: "wofz", "cd-cd", |x| xsf::wofz(c64(x[0], x[1]));
}

#[test]
fn test_dawsn_c64_near_axes() {
    // near the real axis, and on the imaginary axis (Arb `sqrt(pi) / 2 exp(-z^2) erfi(z)`)
    let parts = |z| {
        let w: num_complex::Complex64 = xsf::dawsn(z);
        [w.re, w.im]
    };
    xsref::assert_cases(
        parts,
        2e-15,
        &[
            (c64(1.0, 1e-4), [0.538_079_511_531_973_3, -7.615_901_741_273_357_5e-6]),
            (c64(50.0, 1e-5), [0.010_002_001_201_201_283, -2.001_201_201_682_950_7e-9]),
            (c64(1e8, 1e-12), [5e-9, -5.000_000_000_000_000_4e-29]),
            (c64(0.0, 1.0), [0.0, 2.030_078_469_278_705]),
            (c64(0.0, -2.0), [0.0, -48.160_012_114_291_23]),
        ],
    );
}

#[test]
fn test_voigt_profile() {
    xsref::test("voigt_profile", "d_d_d-d", |x| xsf::voigt_profile(x[0], x[1], x[2]));

    for (x, sigma, gamma, expected, rtol) in [
        (1.0, 1e-310, 1.0, 0.159_154_943_091_895_35, 1e-14),
        (1e-200, 0.0, 1e-200, 1.591_549_430_918_953_4e199, 1e-14),
        (1e200, 0.0, 1e200, 1.591_549_430_918_953_4e-201, 1e-14),
        (0.01, 0.0, 5.371e-315, 1.709_642_399_458e-311, 1e-14),
        (7.3e-6, 0.0, 5.66401e-318, 3.383_204_672_939_748_8e-308, 1e-14),
        (1e-309, 1e-310, 0.0, 7.694_598_626_702_641e287, 1e-14),
        (2e-322, 5e-324, 0.0, 2.961_691_959_672_261_7e-25, 1e-14),
        (0.0, 2.5e-309, 1e-310, 1.546_089_494_758_336e308, 1e-14),
        (9.4e-155, 1e-164, 7.2e-157, 2.593_590_684_452_479_6e151, 1e-16),
        // Master already has about 4e-14 relative error at this Gaussian input.
        (3.788e-307, 1e-308, 0.0, 1.041_238_094_872_149_5e-4, 4e-14),
    ] {
        xsref::assert_close(xsf::voigt_profile(x, sigma, gamma), expected, rtol, (x, sigma, gamma));
    }
}

#[test]
fn test_erf_special_values() {
    xsref::assert_cases(
        xsf::erf,
        0.0,
        &[
            // Infinite limits.
            (f64::NEG_INFINITY, -1.0),
            (f64::INFINITY, 1.0),
            // Signed zero of the odd function.
            (-0.0, -0.0),
            (0.0, 0.0),
        ],
    );
}

#[test]
fn test_erfc_special_values() {
    xsref::assert_cases(
        xsf::erfc,
        0.0,
        &[
            // Infinite limit of 1 - erf(x).
            (f64::NEG_INFINITY, 2.0),
            // Complement at zero.
            (-0.0, 1.0),
            (0.0, 1.0),
        ],
    );
}
