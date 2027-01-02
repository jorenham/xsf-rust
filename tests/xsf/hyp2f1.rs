use core::f64::consts::{E, FRAC_1_SQRT_2, FRAC_PI_4};
use std::sync::mpsc;
use std::thread;
use std::time::Duration;

use num_complex::{Complex64, c64};

use crate::DENORM_MIN;

fn hyp2f1((a, b, c, x): (f64, f64, f64, f64)) -> f64 {
    xsf::hyp2f1(a, b, c, x)
}

fn hyp2f1_complex((a, b, c, z): (f64, f64, f64, Complex64)) -> Complex64 {
    xsf::hyp2f1(a, b, c, z)
}

/// The real and imaginary parts of `hyp2f1(a, b, c, z)`
///
/// Compares each component, so that a small one is checked too.
fn hyp2f1_parts((a, b, c, z): (f64, f64, f64, Complex64)) -> [f64; 2] {
    let w = xsf::hyp2f1(a, b, c, z);
    [w.re, w.im]
}

/// The real and imaginary parts of `conj(hyp2f1(a, b, c, conj(z)))`
fn hyp2f1_conj_parts((a, b, c, z): (f64, f64, f64, Complex64)) -> [f64; 2] {
    let [re, im] = hyp2f1_parts((a, b, c, z.conj()));
    [re, -im]
}

/// `conj(hyp2f1(a, b, c, conj(z)))`
fn hyp2f1_conj((a, b, c, z): (f64, f64, f64, Complex64)) -> Complex64 {
    hyp2f1_complex((a, b, c, z.conj())).conj()
}

/// `f` at `(a, b, c, z)` and at `(b, a, c, z)`
fn both_orders<Z: Copy, W>(
    f: impl Fn((f64, f64, f64, Z)) -> W,
) -> impl Fn((f64, f64, f64, Z)) -> [W; 2] {
    move |(a, b, c, z)| [f((a, b, c, z)), f((b, a, c, z))]
}

/// `f` at `(b, a, c, z)`
fn swapped<Z, W>(f: impl Fn((f64, f64, f64, Z)) -> W) -> impl Fn((f64, f64, f64, Z)) -> W {
    move |(a, b, c, z)| f((b, a, c, z))
}

/// `f` with each zero part as `+0.0`, for a zero whose sign is not checked
fn unsigned_zeros<I>(f: impl Fn(I) -> [f64; 2]) -> impl Fn(I) -> [f64; 2] {
    move |input| f(input).map(|x| x + 0.0)
}

xsref::tests! {
    test_hyp2f1_f64: "hyp2f1", "d_d_d_d-d", |x| xsf::hyp2f1(x[0], x[1], x[2], x[3]);
    test_hyp2f1_c64: "hyp2f1", "d_d_d_cd-cd", |x| xsf::hyp2f1(x[0], x[1], x[2], c64(x[3], x[4]));
}

#[test]
fn test_hyp2f1_huge_upper_near_negative_pole() {
    let (a, b, c) = (1e-16, 1e308, -0.999_999_999_999_999_9);
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        both_orders(hyp2f1_complex),
        4e-15,
        &[
            (
                (a, b, c, c64(-1e-309, -1e-309)),
                [c64(0.999_443_355_919_183_2, -0.008_407_871_081_847_584); 2],
            ),
            (
                (a, b, c, c64(-1e-309, 1e-309)),
                [c64(0.999_443_355_919_183_2, 0.008_407_871_081_847_584); 2],
            ),
        ],
    );

    let z = c64(0.0, 1e-22);
    xsref::assert_cases(
        hyp2f1_complex,
        4e-15,
        &[
            ((1e20, 0.5, -3000.5, z), c64(0.999_999_999_995_833_3, -1.666_388_935_165_890_6e-6)),
            ((1e20, 0.5, -2999.5, z), c64(0.999_999_999_995_830_6, -1.666_944_490_736_866_8e-6)),
        ],
    );

    xsref::assert_cases(
        both_orders(hyp2f1_complex),
        4e-15,
        &[(
            (1e-300, 1e20, DENORM_MIN, c64(1e-44, 1e-44)),
            [c64(1.202_402_253_307_310_6, 0.202_402_253_307_310_62); 2],
        )],
    );
}

#[test]
fn test_hyp2f1_f64_horner() {
    // Arb at the exact f64 inputs. Horner's rule takes the first two. It must reject the
    // degree-7 sum, which cancels too much, and the exact root.
    xsref::assert_cases(
        both_orders(hyp2f1),
        2e-15,
        &[
            ((-12.0, 2.875, 3.5, -4.0), [95_274_070.135_338_35; 2]),
            ((-6.0, -3.25, 2.5, -6.0), [-322.181_818_181_818_2; 2]),
            (
                (-7.0, -3.202_869_450_320_722_2, 2.5, -9.082_501_140_173_61),
                [133.224_239_529_574_5; 2],
            ),
            ((-2.0, 3.0, 2.0, 0.5), [0.0; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_terminating_near_negative_pole() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        both_orders(hyp2f1),
        2e-15,
        &[
            ((-63.0, 1.0, -3.0 + 8e-15, 1e-5), [-1.978_739_240_763_757_2; 2]),
            ((-20.0, 0.5, -3.0 - 8e-15, -1e-5), [1.006_596_945_837_064_5; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_terminating_above_one() {
    // Arb at the exact f64 inputs (#2258).
    xsref::assert_cases(
        both_orders(hyp2f1),
        2e-15,
        &[((-16.0, -6.875, 10.625, 16.0), [277_029_561.507_707_1; 2])],
    );
}

#[test]
fn test_hyp2f1_huge_upper() {
    // Overflow bounds from the Euler beta integral at the exact f64 inputs.
    for (a, x) in [(3e9, 0.5), (-3e9, -0.7)] {
        xsref::assert_cases(both_orders(hyp2f1), 0.0, &[((a, 0.5, 1.5, x), [f64::INFINITY; 2])]);
    }

    // Euler beta integral and the terminating series, at the exact f64 inputs.
    for (c, x, expected) in [
        (1.5, 0.5, 2.288_228_081_873_394e-5_f64),
        (1.5, 0.95, 1.660_055_128_233_934_5e-5),
        (-3e9 - 0.5, 0.95, 4.472_135_947_918_695),
    ] {
        for (a, b) in [(-3e9, 0.5), (0.5, -3e9)] {
            let y = xsf::hyp2f1(a, b, c, x);
            assert!(
                y.to_bits().abs_diff(expected.to_bits()) <= 3,
                "hyp2f1({a}, {b}, {c}, {x}) = {y:?}, expected {expected:?}",
            );
        }
    }

    // Polynomial degrees from 1e6 with c >= b + 1, Arb at the exact f64 inputs.
    xsref::assert_cases(
        both_orders(hyp2f1),
        1e-15,
        &[
            ((-1.04e6, 0.5, 1.5, 0.5), [0.001_228_975_180_481_789; 2]),
            ((-1e6, 0.5, 1.5, 0.5), [0.001_253_313_667_322_943_5; 2]),
            ((-1e6, -0.5, 0.5, 0.5), [1_253.314_293_979_777_2; 2]),
            ((-1e7, -1.5, 2.5, 1.0), [7_006_241_910.571_2; 2]),
            ((-1e7, -4.5, -2.5, 1.25), [-8.159_593_759_920_353e31; 2]),
            ((-1e8, -10.5, 5.0, 0.5), [4.949_506_088_588_419e70; 2]),
            ((-1e8, 0.9, 1.9, 0.3), [1.793_329_989_336_237_8e-7; 2]),
            ((-1e8, 2.5, 3.7, 0.3), [9.214_637_700_516_201e-19; 2]),
            ((-3e9, 2.5, 3.5, 0.5), [3.813_713_464_704_039e-23; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_huge_upper_bits() {
    // Keep the finite dispatch at c = a. At c = b, compare the fallback with Arb.
    let expected = 9.999_999_999_999_996_f64.to_bits();
    assert_eq!(xsf::hyp2f1(-3e9, 0.5, -3e9, 0.99).to_bits(), expected);
    assert!(
        xsf::hyp2f1(0.5, -3e9, -3e9, 0.99)
            .to_bits()
            .abs_diff(expected)
            <= 1
    );

    for (a, b, c, x, expected) in [
        (-3e9, 0.25, 1.25, 2.666_666_666_666_667e-8, 0.303_073_934_452_946_95_f64),
        (-3e9, 0.5, -6e9, 0.9, 1.348_399_724_870_068),
    ] {
        xsref::assert_cases(both_orders(hyp2f1), 0.0, &[((a, b, c, x), [expected; 2])]);
    }

    // Arb at the exact f64 inputs.
    for (a, x, expected) in [
        (-1e308, 0.5, 2e-308),
        (-1e308, 0.25, 4e-308),
        (-f64::MAX, 4.450_147_717_014_403_6e-307, 0.012_499_999_999_999_999_f64),
    ] {
        for y in [xsf::hyp2f1(a, 1.0, 2.0, x), xsf::hyp2f1(1.0, a, 2.0, x)] {
            assert!(y.to_bits().abs_diff(expected.to_bits()) <= 1, "{a}, {x}: {y:e}");
        }
    }
}

#[test]
fn test_hyp2f1_integer_balance_negative_overflow() {
    // Arb at the exact binary64 inputs: negative, with ln|F| about 2280.
    let c = -3096.75 + 1.0 / 1024.0;
    assert_eq!(xsf::hyp2f1(1000.5, -4096.25, c, 0.999), f64::NEG_INFINITY);
}

#[test]
fn test_hyp2f1_zero_balance_large_negative_upper() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        hyp2f1,
        4e-15,
        &[((0.5, -190_000.25, -189_999.75, 0.9), 3.162_315_110_238_375)],
    );
}

#[test]
fn test_hyp2f1_terminating_near_common_parameter() {
    // Arb at the exact f64 inputs.
    let a = -2.0 - 2.0_f64.powi(-43);
    xsref::assert_cases(
        |(a, b, x): (f64, f64, f64)| both_orders(hyp2f1)((a, b, a.next_up(), x)),
        2e-15,
        &[
            ((0.125, -3.0, 1.0 - 1.0 / 8192.0), [1.819_175_170_604_948e-12; 2]),
            ((-0.01, -8.0, 0.99), [-7.802_211_977_332_991e-17; 2]),
            ((a, -8.0, -1.0), [256.858_823_529_411_83; 2]),
            ((-2.0, (-2.0_f64).next_up().next_up(), 0.99), [9.999_999_999_989_356e-5; 2]),
            ((-10.0, -11.0, 0.99), [0.895_338_254_258_725_7; 2]),
            ((-20.0, -200.0, -5.0), [1.573_568_959_732_664_5e41; 2]),
        ],
    );
    assert_eq!(xsf::hyp2f1(-3.0, -3.0, -2.0, 0.99), f64::INFINITY);
}

#[test]
fn test_hyp2f1_terminating_euler_near_rounding_midpoint() {
    // Arb at the exact f64 inputs.
    for (a, b) in [(9.0, -6.0), (-6.0, 9.0)] {
        assert_eq!(xsf::hyp2f1(a, b, 6.0, 2.0_f64.powi(-55)), 0.999_999_999_999_999_8);
    }
}

#[test]
fn test_hyp2f1_terminating_near_common_overflow() {
    // Arb puts the result just above the binary64 overflow midpoint.
    let a = -2.203_757_496_641_535_5e-308;
    let c = -2.203_757_496_641_637_3e-308;
    let x = -0.993_275_206_913_757_5;
    xsref::assert_cases(both_orders(hyp2f1), 0.0, &[((a, -1029.0, c, x), [f64::INFINITY; 2])]);
}

#[test]
fn test_hyp2f1_terminating_euler_above_one() {
    // Arb at the exact f64 inputs.
    xsref::assert_cases(
        both_orders(hyp2f1),
        2e-15,
        &[
            ((87.0, 200.0, 117.0, 1.451), [2.105_148_817_130_883e48; 2]),
            ((21.0, 39.5, -37.5, 2320.0), [2.008_717_506_057_971e-66; 2]),
        ],
    );
    // Arb exceeds f64::MAX.
    assert_eq!(xsf::hyp2f1(1e308, 1002.5, 1000.5, 1.01), f64::INFINITY);
}

#[test]
fn test_hyp2f1_tiny_upper_near_negative_c_pole() {
    let c = -2.0 + f64::EPSILON * 8.0;
    let z = c64(-0.0625, -0.05);
    let b = 3.875;
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        both_orders(hyp2f1_complex),
        4e-15,
        &[
            ((1e-16, b, c, z), [c64(1.000_082_203_763_817_7, -0.000_379_796_952_881_003_06); 2]),
            ((-2e-15, b, c, z), [c64(0.998_355_924_723_647, 0.007_595_939_057_620_039); 2]),
            (
                (1e-16, b, -2.0 + 3e-8, c64(-0.375, -0.5)),
                [c64(0.999_999_999_026_730_8, -1.880_436_356_280_873_2e-9); 2],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_kummer_near_c_pole() {
    // Arb at the exact binary64 inputs (jorenham/xsf-rust#4282).
    xsref::assert_cases(
        hyp2f1_complex,
        4e-15,
        &[
            ((1.0, 2.0, 1e-16, c64(-1.0, 0.0)), c64(-2.5e15, 0.0)),
            (
                (0.5, 1.5, -3e-16, c64(-1.0, 1e-16)),
                c64(6.955_223_680_617_284e14, -6.448_183_407_888_441_5e-3),
            ),
            (
                (1.0, 4.0, (-2.0_f64).next_down(), c64(-1.0, 0.0)),
                c64(1.055_531_162_664_960_1e15, 0.0),
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_pfaff_near_i() {
    // Arb at the exact binary64 inputs (jorenham/xsf-rust#3165).
    xsref::assert_cases(
        both_orders(hyp2f1_complex),
        5e-15,
        &[
            (
                (-30.3, 0.2501, -0.7, c64(-0.001, 1.01)),
                [c64(-829_115.496_926_920_1, -384_969.885_829_868); 2],
            ),
            (
                (-35.75, 0.250_000_000_01, -1.5, c64(-0.001, 1.099)),
                [c64(255_445_866.014_202_3, 91_926_743.826_501_46); 2],
            ),
            (
                (-35.6, 0.7, -1.5, c64(-0.001, 1.01)),
                [c64(5_085_409.180_108_570_5, 582_240_171.994_873_9); 2],
            ),
            (
                (-36.3, 0.7, -0.7, c64(-0.001, 1.01)),
                [c64(7_505_434.335_041_5, -108_188_089.887_010_84); 2],
            ),
            (
                (-350.2, 1.0, -355.5, c64(-0.001, 1.09)),
                [c64(0.894_315_560_273_070_8, -8.989_073_895_726_303); 2],
            ),
            (
                (-450.2, 1.0, -455.5, c64(-0.125, 1.09)),
                [c64(180_742.684_592_472_4, -68_522.916_074_784_9); 2],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_pfaff_small_upper() {
    // Arb at the exact binary64 inputs (jorenham/xsf-rust#4304).
    let cases = [
        ((1e-17, 40.6, -40.5, c64(-0.6, 1e-16)), [1.0, -3.195_875_792_889_746_4e-33]),
        (
            (0.6, 300.2, 2.5, c64(-0.2, 1.05)),
            [0.029_346_038_592_695_238, 0.031_951_784_860_034_894],
        ),
        ((1e-17, -0.315, -289.1, c64(-0.6, 0.5)), [1.0, 5.455_734_936_921_224e-21]),
        (
            (1e-16, -400.2, 60.25, c64(-0.4, 0.75)),
            [-327.458_849_339_000_2, 451.656_773_389_350_35],
        ),
        (
            (0.5, -200.7, 60.25, c64(-0.4, 0.75)),
            [0.408_651_961_849_228_6, -0.472_930_952_452_214_95],
        ),
        (
            (-0.6, -400.2, -289.1, c64(-0.4, 0.75)),
            [2.460_963_874_537_691_7e101, 5.153_343_058_476_475e99],
        ),
        (
            (-0.1, 40.6, -289.1, c64(-0.2, 1.05)),
            [0.998_206_626_404_070_3, 0.015_033_272_438_284_8],
        ),
    ];
    for f in [hyp2f1_parts, hyp2f1_conj_parts] {
        xsref::assert_cases(f, 1e-15, &cases);
        xsref::assert_cases(swapped(f), 1e-15, &cases);
    }
    // A tiny real z, where the first DD term underflows before the division by c.
    assert_eq!(xsf::hyp2f1(0.5, 40.5, 1e-265, c64(-1e-245, 0.0)).re, -2.025e21);
}

#[test]
#[expect(clippy::too_many_lines, reason = "one row per reference")]
fn test_hyp2f1_c64_small_upper_right() {
    // Arb at the exact binary64 inputs (jorenham/xsf-rust#4410).
    let cases = [
        (
            (1e-9, 2.5, 3.5, c64(0.3, 0.5)),
            [1.000_000_000_137_637_7, 4.294_827_622_450_893e-10],
            1e-14,
        ),
        ((1e-300, 2.5, 3.5, c64(0.3, 0.5)), [1.0, 4.294_827_621_828_941e-301], 1e-14),
        (
            (-0.5, 1e-12, 1.5, c64(0.5, 0.25)),
            [0.999_999_999_999_827, -9.376_250_185_863_692e-14],
            1e-14,
        ),
        (
            (6.919e-7, -0.2724, -6.594, c64(0.01349, -0.6599)),
            [1.000_000_000_608_862_5, -1.877_638_706_730_876e-8],
            1e-14,
        ),
        (
            (0.0102, 7.09, 0.815, c64(0.797, 0.256)),
            [3.112_759_876_320_746_7, -2.856_817_150_263_588_6],
            1e-14,
        ),
        (
            (0.5, 0.9, -1.2, c64(0.899, 1e-15)),
            [1_121.374_558_461_741, 3.161_744_000_175_551_5e-11],
            1e-14,
        ),
        (
            (-0.2, -0.3, -200.5, c64(0.51, 1e-250)),
            [0.952_190_705_306_678, -3.828_152_065_911_389e-249],
            1e-13,
        ),
        (
            (0.25, -2.2, -900.5, c64(0.6, 1e-6)),
            [2.830_775_694_499_163e148, 1.061_228_149_970_556_5e146],
            1e-13,
        ),
        (
            (1e-9, 2.5, 3.7, c64(0.9, 0.3)),
            [1.000_000_000_808_591_9, 5.720_672_255_870_306e-10],
            1e-14,
        ),
        (
            (1e-9, -2.5, 0.7, c64(0.6, 0.7)),
            [0.999_999_997_795_686, -1.248_543_711_098_116_5e-9],
            1e-14,
        ),
        (
            (1e-5, 3.2, 4.7, c64(0.8, 0.5)),
            [1.000_005_310_435_746_7, 6.745_720_833_232_346e-6],
            1e-14,
        ),
        // The Gauss and 1 - z series cancel in Im here.
        (
            (0.144, 1.267e-9, -8.28, c64(0.2895, -0.7746)),
            [0.999_999_999_981_391_6, 9.279_030_602_102_438e-12],
            1e-10,
        ),
        (
            (-3.56e-7, -2.82, 93.25, c64(0.7687, 0.6444)),
            [1.000_000_008_257_186_7, 6.835_086_968_989_284e-9],
            1e-10,
        ),
        // The 1 - z remainder cancels, so use the full sum's stopping criterion.
        ((-1e-25, -2.82, 93.25, c64(0.7687, 0.6444)), [1.0, 1.919_968_239_496_425_7e-27], 1e-2),
        // The Lopez-Temme sums and the Euler product lose Im here.
        (
            (6.485e-9, -0.7957, -3.725, c64(0.1645, -0.9635)),
            [1.000_000_000_411_749_3, -1.312_265_867_698_797_3e-9],
            1e-14,
        ),
        (
            (-2.439, -2.151e-9, -4.94, c64(0.5167, 0.8395)),
            [0.999_999_999_750_056_8, -1.110_475_166_973_366_5e-9],
            1e-14,
        ),
        (
            (2.015e-7, 3.581, 6.064, c64(0.4548, 0.8832)),
            [1.000_000_017_679_782_7, 1.238_350_441_920_950_3e-7],
            1e-14,
        ),
        (
            (3.516e-8, -5.403, 8.661, c64(0.4105, 0.8779)),
            [0.999_999_988_886_476_2, -1.554_102_928_448_018_4e-8],
            1e-14,
        ),
        // Near coincident poles, with and without a small first odd moment.
        (
            (-1.0 + 1e-14, 0.1, -2.0 + 3e-14, c64(0.5, 0.86)),
            [1.024_740_052_863_285_7, 0.049_874_525_102_943_44],
            1e-14,
        ),
        (
            (-0.999, 0.1, -2.997, c64(0.5, 0.86)),
            [1.019_884_189_182_340_7, 0.030_227_121_130_203_42],
            1e-14,
        ),
        // A subnormal weight multiplies a large moment.
        ((4.94e-321, 1e-17, 1e-40, c64(0.0, 0.9)), [1.0, 3.620_587_665_463_692_5e-298], 1e-14),
        // The Lopez-Temme tail regrows past n = -c and cancels.
        (
            (-4e-8, -3.99, -124.5, c64(0.0, 0.9)),
            [1.000_000_000_012_569, -1.153_612_424_228_71e-9],
            1e-14,
        ),
        (
            (-4e-8, -3.99, -136.5, c64(0.0, 0.9)),
            [1.000_000_000_010_448_8, -1.052_214_930_482_242_2e-9],
            1e-14,
        ),
        (
            (-4.378, -2.137e-7, -72.27, c64(0.4594, 0.7918)),
            [0.999_999_994_185_731_6, -1.047_349_171_251_452e-8],
            1e-9,
        ),
        // The 1 - z remainder and the Lopez-Temme tail cancel, so continue from the real axis.
        (
            (1.83, 3.908e-9, 8.806, c64(0.8405, 0.638)),
            [1.000_000_000_691_801_3, 6.767_420_424_403_009e-10],
            1e-14,
        ),
        (
            (-1.212e-8, 0.9532, 4.144, c64(0.6325, 0.7938)),
            [0.999_999_998_569_422_2, -2.746_410_463_258_379_2e-9],
            1e-14,
        ),
        (
            (1.277e-6, 9.857, 0.5089, c64(0.5551, -0.8972)),
            [0.999_993_966_739_107_8, -2.505_772_697_533_101_5e-6],
            1e-14,
        ),
        (
            (-9.014, 1.052e-6, 0.03467, c64(0.5957, -0.827)),
            [0.999_955_988_137_827_8, -6.218_033_754_617_597e-6],
            1e-14,
        ),
        // Both upper parameters negative
        (
            (-0.03272, -2.984e-9, 4.098, c64(0.6173, 0.7649)),
            [1.000_000_000_013_718_4, 2.044_227_475_155_331_8e-11],
            1e-14,
        ),
        (
            (-3.543, -4.102e-6, 9.865, c64(0.672, 0.7974)),
            [1.000_001_007_684_378, 9.987_529_296_426_978e-7],
            1e-14,
        ),
        (
            (-2.598e-6, -5.702, 9.123, c64(0.657, -0.7981)),
            [1.000_001_077_175_688, -9.488_537_894_497_492e-7],
            1e-14,
        ),
    ];
    for ((a, b, c, z), expected, rtol) in cases {
        for f in [hyp2f1_parts, hyp2f1_conj_parts] {
            xsref::assert_cases(f, rtol, &[((a, b, c, z), expected), ((b, a, c, z), expected)]);
        }
    }
}

#[test]
fn test_hyp2f1_c64_pfaff_small_upper_imaginary() {
    // Arb at the exact binary64 inputs (jorenham/xsf-rust#3722, jorenham/xsf-rust#4345).
    let cases = [
        ((-0.11, 3e-17, 17.7, c64(-0.52, 1e-5)), [1.0, -1.820_414_043_055_353e-24]),
        ((1e-15, 0.3, -2.5, c64(-0.6, 0.5)), [1.0, -8.005_097_198_136_812e-17]),
        ((1e-17, -0.3, 20.5, c64(-0.6, 0.5)), [1.0, -7.178_969_738_565_707e-20]),
        ((2e-8, -4.5, 8.25, c64(-0.4, -0.9)), [1.000_000_002_715_034, 1.117_257_441_967_236e-8]),
        (
            (-2e-8, -0.9, -9.4, c64(-0.55, -0.08)),
            [1.000_000_001_056_773_6, 1.542_991_939_256_260_3e-10],
        ),
        (
            (3e-7, 2.8, 9.9, c64(-0.96, 0.08)),
            [0.999_999_929_441_880_8, 5.134_834_637_217_357_5e-9],
        ),
        ((1e-6, -2.6, -15.5, c64(-0.5, 0.5)), [0.999_999_916_199_306_8, 7.931_205_707_775_536e-8]),
        (
            (2e-4, -4.7, -0.17, c64(-0.47, -1e-4)),
            [0.993_134_635_938_935_7, -2.761_159_263_214_45e-6],
        ),
        ((0.6, -2.6, -3.9, c64(-1.0, 0.38)), [0.731_162_626_891_781_7, 0.012_867_417_747_010_529]),
    ];
    let c = (-3.0_f64).next_up();
    let near_poles = [
        (
            (-1e-8, (-1.0_f64).next_down(), (-4.0_f64).next_down(), c64(-1.0, 1e-5)),
            [1.000_000_002_488_076_2, -2.460_937_500_611_539_6e-14],
        ),
        (
            (-1e-8, c.next_up(), c, c64(-0.5, 0.5)),
            [1.000_000_004_996_240_8, -3.101_677_771_581_215_5e-9],
        ),
    ];
    let tiny = 2f64.powi(-128);
    let regrowth = [
        // The terms grow again past the pole, up to k = 134.
        (
            (-1e-8, -64.25, -64.5, c64(-1.09, 1e-5)),
            [1.000_000_003_433_085_8, 2.283_615_310_853_305_6e-12],
        ),
        // The regrowing terms cancel.
        (
            (-1e-8, -64.25, -64.5, c64(-0.1, 1.09)),
            [1.000_000_005_167_952, -3.327_103_424_361_334e-10],
        ),
        // The growth bound rounds past the pole, but no integer term regrows (exact inputs).
        (
            (-tiny, -tiny, -1.0 + 2f64.powi(-12), c64(-4.885_197_850_511_557e-4, 2f64.powi(-50))),
            [1.0, 7.664_842_813_091_381e-93],
        ),
    ];
    // Im of the Pfaff weights underflows before and after the sum settles.
    let underflow = [
        (
            (0.5, -30.5, 1.0, c64(-1.0, 1e-305)),
            [220_384_119.881_201_1, -3.303_781_030_224_972_3e-296],
        ),
        ((-1e-12, -0.125, -85.5, c64(-1e-4, 1e-4)), [1.0, -1.461_989_817_989_047_8e-19]),
    ];
    for f in [hyp2f1_parts, hyp2f1_conj_parts] {
        let groups = [
            (1e-15, cases.as_slice()),
            (2e-15, &near_poles),
            (1e-14, &regrowth),
            (1e-14, &underflow),
        ];
        for (rtol, cases) in groups {
            xsref::assert_cases(f, rtol, cases);
            xsref::assert_cases(swapped(f), rtol, cases);
        }
    }
}

#[test]
fn test_hyp2f1_c64_pfaff_tail_past_pole() {
    // Arb at the exact binary64 inputs (jorenham/xsf-rust#3701).
    xsref::assert_cases(
        hyp2f1_complex,
        3e-15,
        &[
            // A pole beyond 128 terms
            ((0.11, -0.3, -134.1, c64(-0.375, 0.0)), c64(0.999_907_616_766_744_2, 0.0)),
            // Within EPSILON of 1
            ((1e-17, 1.0, -69.001, c64(-0.8, 0.0)), c64(1.0, 0.0)),
            // The direct sum stops before the pole
            ((-0.31, 1.5, -45.1, c64(-0.05, 0.0)), c64(0.999_483_973_654_953_9, 0.0)),
        ],
    );
}

#[test]
fn test_hyp2f1_rounded_complement_near_pole() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        both_orders(hyp2f1),
        5e-15,
        &[
            ((1e-14, 1.0, -6.0 + 2e-12, -6.7), [0.998_111_921_965_765_5; 2]),
            ((3e-15, 1.0, -7.0 + 8e-12, -2.44), [0.999_975_973_420_631_5; 2]),
            ((6.0, 1e-14, -5.0 + 8e-13, -5.32), [0.987_547_831_382_740_5; 2]),
            ((1e-12, -5.69, -5.0 - 3e-12, -0.797), [1.031_209_245_085_156; 2]),
            ((-5.69, 1e-12, -9.0 + 1e-6, -30.0), [0.900_471_987_049_225_6; 2]),
            ((-5.69, 1e-12, -9.0 + 1e-6, 0.9999), [-13_857.555_885_594_198; 2]),
            ((1.001, 1.0011, -4.9989, 0.9999), [-5.529_080_446_460_576e31; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_centered_series() {
    // Arb at the exact binary64 inputs. The last two points lie outside the convergence disk. For
    // the last, bracket the Euler integral with consecutive Taylor sums of its integrand.
    xsref::assert_cases(
        both_orders(hyp2f1),
        5e-16,
        &[
            ((3.3, 400.0, 800.0, -5.0), [0.016_089_558_802_561_51; 2]),
            ((3.7, 1799.0, 800.0, -2.0), [0.001_818_151_673_708_917_5; 2]),
            ((2.25, 320.0, 999.0, -8.0), [0.057_581_215_489_466_03; 2]),
            ((1.0, 1.0, 1e9, -1e6), [0.999_001_994_023_878_7; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_pfaff_nearly_equal_uppers() {
    // Arb at the exact binary64 inputs. Near zero the reciprocal gamma factors suppress
    // cancellation and the 1/x connection can still improve the sum.
    xsref::assert_cases(
        both_orders(hyp2f1),
        2e-15,
        &[
            ((2.1, 2.100_001, 3.4, -8.0), [0.040_940_651_829_530_89; 2]),
            ((-3.2, -3.200_01, -4.1, -6.0), [195.227_733_726_011_08; 2]),
            ((0.0024, 0.0028, -0.15, -8.5), [1.000_081_209_658_900_7; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_pfaff_positive_terms() {
    // Arb at the exact binary64 inputs. The last two cases cover subnormal output and
    // the fallback when the term ratio bound needs more than the iteration budget.
    xsref::assert_cases(
        both_orders(hyp2f1),
        5e-16,
        &[
            ((1.5, 1.5, 60.0, -30.0), [0.512_227_575_743_816_4; 2]),
            ((1.5, 2.5, 35.0, -20.0), [0.325_733_755_023_555_34; 2]),
            ((4.1875, 3.1875, 34.0, -38.0), [0.010_761_329_790_879_666; 2]),
            ((1.5, 1.501, 60.0, -30.0), [0.512_028_462_409_791_9; 2]),
            ((20.0, 21.0, 20.5, -3.0), [4.706_292_050_402_395e-13; 2]),
            ((5e-324, 0.001, 2.0, -20.0), [1.0; 2]),
            ((75.0, 76.0, 10_000.0, -60.0), [1.517_394_065_143_709_6e-11; 2]),
            ((310.0, 311.0, 310.5, -10.0), [5e-324; 2]),
            ((310.0, 311.0, 310.5, -20.0), [0.0; 2]),
        ],
    );
    // The DD numerator overflows, so the recurrence supplies the result.
    let input = (500.0, 500.0, 10_000.0, -9.0);
    xsref::assert_close(hyp2f1(input), 2.167_919_439_982_201_2e-72, 2e-14, input);
}

#[test]
fn test_hyp2f1_pfaff_negative_uppers() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        both_orders(hyp2f1),
        5e-16,
        &[
            ((-7.5, -7.5, 6.5, -8.0), [118.577_729_024_983_33; 2]),
            ((-7.5, -7.5, 7.5, -7.0), [-523.746_806_812_347_8; 2]),
            ((-6.25, -8.25, 7.5, -0.8), [0.089_417_730_877_978_02; 2]),
            ((-4.25, -3.25, 6.9, -5.6), [2.476_106_691_597_542_5; 2]),
            ((-7.5, -7.5, 1e-150, -8.0), [3.380_846_609_228_561e157; 2]),
            ((-9.5, -9.5, 9.5, -8.99), [-28_848.126_683_913_38; 2]),
            // One direct Pfaff sum for c < 0 and -1 < x < 0.
            ((-0.05, -0.75, -1.94, -0.236), [1.004_386_686_642_613_6; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_pfaff_lower_c() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        both_orders(hyp2f1),
        5e-16,
        &[
            ((53.4, 61.4, 15.92, -47.8), [-1.559_975_674_192_471e-112; 2]),
            ((30.8, 44.8, 3.37, -19.0), [-1.493_025_212_978_103_3e-54; 2]),
            ((108.4, 127.4, 78.57, -33.36), [6.180_718_152_344_971e-214; 2]),
            ((123.5, 131.5, 1e-20, -11.67), [5.665_232_371_893_881e-123; 2]),
            ((173.7, 194.7, 159.19, -31.21), [-8.351_079_260_823_07e-310; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_pfaff_inexact_upper_near_pole() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        both_orders(hyp2f1_complex),
        1e-12,
        &[(
            (-8.25, 1e-16, -0.999_999_999_999_999_1, c64(-0.3, 0.0)),
            [c64(0.001_015_710_562_738_392_5, 0.0); 2],
        )],
    );
    xsref::assert_cases(
        both_orders(hyp2f1_complex),
        4e-15,
        &[
            (
                (
                    1e-15,
                    -8.25,
                    -1.000_000_000_000_001_8,
                    c64(-0.053_473_816_694_847_624, 0.295_195_784_062_181_05),
                ),
                [c64(-0.293_650_609_272_944_96, 1.527_961_276_670_375_6); 2],
            ),
            (
                (
                    -0.5,
                    -0.999_999_999_999_999_9,
                    -2.000_000_000_000_114,
                    c64(-1e-16, 1.1_f64.next_down()),
                ),
                [c64(0.999_976_858_135_996_1, -0.274_988_333_481_889_34); 2],
            ),
            (
                (-11.000_000_000_000_005, 0.25, -12.000_000_000_000_009, c64(-1.05, 0.0)),
                [c64(0.844_004_813_565_374_2, 0.0); 2],
            ),
            (
                (-57.25, 3.2e-8, -60.25 + 3.2e-8, c64(-1.0, 0.0)),
                [c64(0.999_999_978_622_732_5, 0.0); 2],
            ),
            (
                (-57.37, 3.178e-8, -60.37 + 3.178e-8, c64(-0.9375, 0.0)),
                [c64(0.999_999_979_751_177_5, 0.0); 2],
            ),
            (
                (-200.25, 0.5, -200.75, c64(-0.25, 0.75)),
                [c64(0.798_700_963_919_903_9, 0.220_850_197_324_524_35); 2],
            ),
            (
                (-200.25, -0.75, -215.375, c64(-0.25, 1.0)),
                [c64(1.225_434_199_033_466_7, -0.645_395_739_775_210_5); 2],
            ),
        ],
    );

    // A finite partial sum can miss the tail. Compare each order with Arb at the binary64 inputs.
    xsref::assert_cases(
        both_orders(hyp2f1_complex),
        2e-14,
        &[(
            (-40.25, 1.0, -40.375, c64(-0.125, 1.0625)),
            [c64(-1.790_782_400_788_433_4, -0.500_223_630_547_662_6); 2],
        )],
    );
    let (a, b, c, z) = (-38.75, 0.5, -40.0 - 2.0_f64.powi(-44), c64(-0.0625, 0.875));
    let expected = c64(8_737_307.639_786_52, -2_245_517.671_261_274_7);
    xsref::assert_cases(hyp2f1_complex, 2e-11, &[((a, b, c, z), expected)]);
    xsref::assert_cases(hyp2f1_complex, 2e-14, &[((b, a, c, z), expected)]);
}

#[test]
fn test_hyp2f1_rounded_pole_at_dispatch_boundaries() {
    let near = -2.0 + 8.0 * f64::EPSILON;
    let (a, b) = (-1e-16, 3.875);
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        both_orders(hyp2f1_complex),
        4e-15,
        &[
            (
                (a, b, near, c64(0.0, 0.08)),
                [c64(0.999_790_732_561_453_4, 0.000_479_532_978_293_923_6); 2],
            ),
            (
                (a, b, near, c64(-1e-16, 1.1)),
                [c64(1.107_272_709_056_372_5, -0.081_626_177_348_415_75); 2],
            ),
            (
                (a, b, -2.0 + 6e-8, c64(0.0, 0.08)),
                [c64(0.999_999_999_993_804_4, 1.419_704_499_509_921_4e-11); 2],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_rounded_pole_amplified_residual() {
    let input = (-1e-22, 23.875, -8.0 + 1e-8, c64(0.45, 0.1));
    // Arb at the exact binary64 inputs.
    let expected = c64(0.996_372_631_785_183_1, -0.012_893_242_612_189_041);
    xsref::assert_cases(both_orders(hyp2f1_complex), 4e-15, &[(input, [expected; 2])]);
}

#[test]
fn test_hyp2f1_pfaff_small_inexact_subtraction() {
    let input = (3.875, 1e-15, -2.0 + 3e-8, c64(-0.0625, -0.05));
    // Arb at the exact binary64 inputs.
    let expected = c64(1.000_000_000_048_674_5, -2.248_848_568_378_080_4e-10);
    xsref::assert_cases(both_orders(hyp2f1_complex), 4e-15, &[(input, [expected; 2])]);
}

#[test]
fn test_hyp2f1_tiny_c_large_negative_x() {
    // Arb at the exact binary64 inputs.
    let c = -2.973_671_715_633_905e-17;
    xsref::assert_cases(
        hyp2f1,
        8e-15,
        &[
            ((4.0, 109.0, 1e-19, -1e5), 1.865_990_289_553_970_7e-27),
            ((61.0, 77.0, c, -1e4), -3.610_303_801_330_043e-260),
        ],
    );
    assert_eq!(xsf::hyp2f1(61.0, 77.0, c, -1e6).to_bits(), (-0.0_f64).to_bits());
}

#[test]
fn test_hyp2f1_tiny_upper_huge_negative_x() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        both_orders(hyp2f1),
        4e-15,
        &[
            ((1e-20, -1.5, 3.0, -1e10), [1.000_001_523_809_525_5; 2]),
            ((1.5e-19, -5.5, 3.0, -1e30), [1.118_881_118_881_119e144; 2]),
            ((1.5e-19, -5.5, 3.0, -1e59), [3.538_212_766_621_962_3e303; 2]),
            ((1e-16, -0.5, -0.25, -1e30), [0.760_371_953_052_875; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_tiny_upper_before_pole() {
    // Arb at exact f64 inputs. Covers early series exit and polynomial cancellation.
    let ulp = 2f64.powi(-45);
    xsref::assert_cases(
        both_orders(hyp2f1),
        5e-15,
        &[
            ((-80.0, 1e-18, -153.0 - ulp, -58.0), [6.570_148_330_975_397e75; 2]),
            ((-198.0, -1e-15, -271.0 + 2.0 * ulp, -3.0), [-2.799_253_013_443_514; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_tiny_upper_balance_minus_one() {
    let (a, b) = (0.527, 3.7e-16);
    let (p, q) = (-0.1, -2e-7);
    let equal_uppers = (1e-16, 1e-16, -0.999_999_999_999_999_9, -2.0_f64.powi(53));
    let near_endpoint =
        (-0.968_926_769_533_066_8, -3.557_101_111_995_986e-7, -1.968_927_125_243_178, -1e12);
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        both_orders(hyp2f1),
        8e-15,
        &[
            ((a, b, (a - 1.0) + b, 1.0 - 8e-6), [0.999_999_999_902_225; 2]),
            ((p, q, (p + q) - 1.0, -2.8e138), [-257.553_559_504_284; 2]),
            ((-0.684, 0.001, -1.683, -1.46e222), [-2.965_803_117_109_016e146; 2]),
            (equal_uppers, [0.999_999_999_999_996_8; 2]),
        ],
    );
    xsref::assert_cases(
        both_orders(hyp2f1),
        1e-12,
        &[(near_endpoint, [0.094_065_111_463_328_15; 2])],
    );
    xsref::assert_cases(
        both_orders(hyp2f1),
        1e-13,
        &[((-0.85, 0.0005, -1.8495, -10_171_660.0), [0.000_420_961_581_976_008_53; 2])],
    );
}

#[test]
fn test_hyp2f1_rounded_pfaff_cancellation() {
    let input = (
        -1.115_058_616_596_956_3,
        -1.110_565_838_504_421_7,
        -3.225_624_455_101_377_7,
        -19_501_739.210_507_188,
    );
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(hyp2f1, 8e-15, &[(input, 6_260_156.503_465_168)]);
}

#[test]
fn test_hyp2f1_f64_short_reciprocal() {
    // Arb at the exact binary64 inputs with a parameter between 5 and 10.
    xsref::assert_cases(
        both_orders(hyp2f1),
        2e-15,
        &[
            ((9.0, -3.4, -8.399_999_999, -20.0), [0.000_265_552_841_061_818_4; 2]),
            ((-3.2, -2.3, -6.3, -500.0), [828_319.318_365_645_4; 2]),
            ((6.4, -1.7, -6.1, -500.0), [156_391.765_176_744_6; 2]),
            ((5.7, 4.5, -0.16, -3749.0), [1.428_045_319_718_617e-16; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_large_negative_x_accuracy_and_range() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        hyp2f1,
        2e-14,
        &[
            ((-3.25, -0.6, -3.249_999_9, -782.836), -0.014_424_148_070_119_488),
            (
                (
                    5.808_036_435_938_952,
                    2.806_764_087_135_377_4,
                    -5.443_080_260_668_081,
                    -10.195_672_898_955_934,
                ),
                0.004_972_168_665_483_029,
            ),
            (
                (
                    6.370_895_652_806_215,
                    7.603_935_012_174_954,
                    -9.629_104_347_124_134,
                    -11.230_789_281_281_163,
                ),
                -0.001_904_008_016_698_337_4,
            ),
            (
                (
                    1.902_792_267_501_354_2,
                    2.008_778_685_703_873_6,
                    -3.374_496_223_405_003_5,
                    -218.795_229_117_451_95,
                ),
                5.684_645_722_776_157e-5,
            ),
        ],
    );
    xsref::assert_cases(
        hyp2f1,
        5e-15,
        &[
            ((2.41, 0.408, 3.8, -20.0), 0.358_757_916_484_587_44),
            ((-2.753, -0.743, -4.6, -28.5), 32.238_585_278_140_67),
            ((1.9, 2.01, -3.4, -218.8), 0.000_223_635_718_046_118_22),
            (
                (
                    -4.694_540_844_920_237,
                    -4.715_848_982_392_262,
                    -3.022_265_258_234_889_5,
                    -826.195_194_437_611_1,
                ),
                -4.807_602_528_325_428e16,
            ),
        ],
    );
    xsref::assert_cases(
        hyp2f1,
        2e-15,
        &[
            ((-1.133, -2.210_986, 4.342, -57.479), 3.541_633_552_827_935_4),
            ((1.82, 1.948, 3.17, -15.0), 0.027_043_037_939_157_872),
        ],
    );
    xsref::assert_cases(
        hyp2f1,
        0.0,
        &[
            // Preserve the legacy dispatch at the overflow and underflow midpoints.
            (
                (
                    -8.110_026_039_943_616,
                    6.472_930_802_997_054_5,
                    -0.075_040_652_030_025_97,
                    -2.183_627_922_578_117e37,
                ),
                -1.797_693_134_862_315_3e308,
            ),
            (
                (
                    1.071_947_038_443_651_4,
                    5.476_165_871_581_452,
                    5.929_543_118_739_547,
                    -8.503_405_674_571_741e301,
                ),
                0.0,
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_rounded_pfaff_terminating_euler() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        |(a, b, x): (f64, f64, f64)| both_orders(hyp2f1)((a, b, a - 1.0, x)),
        2e-15,
        &[
            ((0.25, 1e-16, -1e5), [0.999_999_999_999_999; 2]),
            ((0.5, 2.0_f64.powi(-56), -1e6), [0.999_999_999_999_999_9; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_zero_balance_in_disk() {
    // Arb at the exact binary64 inputs, including c one ulp from a pole.
    let c = (-383.0_f64).next_up();
    xsref::assert_cases(
        both_orders(hyp2f1_complex),
        1e-13,
        &[
            (
                (-190.5, -191.2, -381.7, c64(0.4, 0.8)),
                [c64(2.698_820_619_547_680_7e-5, -1.553_368_669_416_930_6e-5); 2],
            ),
            (
                (-191.1, -191.9, c, c64(0.6, 0.5)),
                [c64(1.645_150_641_501_314e-22, -1.358_519_583_539_954_4e-22); 2],
            ),
            ((-191.1, -191.9, c, c64(0.5, 0.0)), [c64(4.655_503_395_428_199e-27, 0.0); 2]),
            (
                (-90.25, -90.25, -180.4, c64(0.5, DENORM_MIN)),
                [c64(3.850_217_219_218_635e-13, 0.0); 2],
            ),
            (
                (-190.5, -191.2, -381.8, c64(0.2, 0.7)),
                [c64(0.617_158_794_731_302_9, -0.356_193_089_486_164_7); 2],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_near_zero_balance_in_annulus() {
    // Arb at the binary64 inputs.
    xsref::assert_cases(
        both_orders(hyp2f1_complex),
        1e-14,
        &[
            (
                (-80.5, -0.25, -80.75, c64(0.75, -0.7)),
                [c64(0.883_060_343_958_382_6, 0.281_804_069_805_982_6); 2],
            ),
            (
                (-88.5, -0.25, -88.75, c64(0.75, -0.7)),
                [c64(0.882_374_596_510_432_6, 0.281_386_828_628_737_1); 2],
            ),
            // The double-double check rejects a subnormal gamma ratio.
            (
                (-514.6875, -514.6875, -1029.375, c64(1.0, 8e-5)),
                [c64(4.729_817_068_926_829_5e-307, 1.011_303_860_809_965_3e-307); 2],
            ),
            // One ulp above zero balance, use the scaled connection.
            (
                (-2.5, -10.25, (-12.75_f64).next_up(), c64(1.05, 0.01)),
                [c64(0.003_131_604_676_472_328, -0.000_686_857_677_747_255_3); 2],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_zero_balance_cancellation() {
    // Arb at the exact binary64 inputs with c = a + b.
    xsref::assert_cases(
        both_orders(hyp2f1_complex),
        1e-14,
        &[
            (
                (-88.5, -0.25, -88.75, c64(0.58, 0.77)),
                [c64(0.933_125_435_244_199, -0.255_393_034_455_176_8); 2],
            ),
            (
                (-55.5, -0.25, -55.75, c64(0.6, 0.9)),
                [c64(0.949_162_601_028_720_5, -0.320_247_664_042_789_5); 2],
            ),
            (
                (-20.25, -31.5, -51.75, c64(0.77, 0.87)),
                [c64(-0.019_517_709_520_726_068, 0.001_722_364_351_203_485); 2],
            ),
            (
                (-60.25, -90.25, -150.5, c64(1.0, -0.5)),
                [c64(-1.765_187_460_109_837_5e-15, 4.967_913_347_645_219e-16); 2],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_zero_balance_large_negative_parameters() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        |(a, b, z)| both_orders(hyp2f1_complex)((a, b, a + b, z)),
        5e-13,
        &[
            (
                (-180.5, -0.25, c64(0.75, -0.7)),
                [c64(0.875_330_673_756_981_3, 0.286_225_320_712_587_33); 2],
            ),
            (
                (-190.5, -90.25, c64(1.08, -0.02)),
                [c64(5.180_017_033_583_77e-69, 3.562_545_369_353_055_4e-69); 2],
            ),
            (
                (-180.5, -10.25, c64(0.785, -0.88)),
                [c64(0.223_253_107_010_931_62, 0.106_017_564_851_706_55); 2],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_zero_balance_negative_parameters() {
    // Arb at the exact binary64 inputs, using the upper lip for real z > 1.
    let (a, b, c) = (-31.996_093_75, -19.000_000_016_726_645, -50.996_093_766_726_645);
    xsref::assert_cases(
        hyp2f1_parts,
        3e-9,
        &[
            (
                (a, b, c, c64(1.95625, -1.171_068_501_684_656_5e-16)),
                [8.909_902_740_001_373e-8, 4.682_022_754_125_853e-15],
            ),
            ((a, b, c, c64(1.1, 0.0)), [-2.249_716_020_648_990_7e-14, 1.182_192_817_485_151_7e-21]),
            (
                (-10.999_999_999_883_585, -153.804_687_5, -164.804_687_499_883_58, c64(1.95, 0.1)),
                [-0.032_072_422_509_463, -0.101_214_211_758_387_42],
            ),
        ],
    );
    xsref::assert_cases(
        hyp2f1_parts,
        1e-9,
        &[(
            (-32.25, -19.25, -51.5, c64(1.95, 1e-6)),
            [7.626_150_741_736_944e-8, -3.033_742_282_363_948e-8],
        )],
    );
    xsref::assert_cases(
        hyp2f1_parts,
        5e-13,
        &[
            (
                (-158.999_999_999_999_77, -17.125, -176.124_999_999_999_77, c64(0.3, 0.01)),
                [0.004_331_066_283_932_032, -0.000_936_964_960_657_527_6],
            ),
            (
                (-28.875, -13.875, -42.75, c64(1.1, 0.0)),
                [2.319_165_781_495_395_7e-11, 3.959_093_453_336_324e-12],
            ),
            (
                (
                    -16.000_061_035_156_25,
                    -14.999_938_964_843_746,
                    -30.999_999_999_999_996,
                    c64(0.52, 0.001),
                ),
                [0.005_816_113_819_012_468, -0.000_076_234_324_044_207_3],
            ),
        ],
    );
    xsref::assert_cases(
        both_orders(hyp2f1_complex),
        1e-13,
        &[(
            (-32.003_906_25, -133.296_858_790_164_72, -165.300_765_040_164_72, c64(0.84375, 0.0)),
            [c64(5.646_948_386_747_037e-18, 0.0); 2],
        )],
    );
    // Arb at the exact inputs, taking the lip selected by each signed zero.
    let cases = [
        (
            (-13.75, -39.75, -53.5, c64(1.2, 0.0)),
            [9.263_605_256_045_218e-12, 5.531_227_576_318_61e-12],
        ),
        (
            (-13.75, -39.75, -53.5, c64(1.2, -0.0)),
            [9.263_605_256_045_218e-12, -5.531_227_576_318_61e-12],
        ),
        (
            (-19.25, -32.25, -51.5, c64(1.5, -0.0625)),
            [-7.011_709_699_010_411e-11, -1.523_998_672_116_570_8e-10],
        ),
        (
            (-8.25, -32.25, -40.5, c64(0.75, -0.0625)),
            [1.542_300_429_272_862e-4, 3.748_603_323_007_849e-4],
        ),
    ];
    xsref::assert_cases(hyp2f1_parts, 1e-14, &cases);
    xsref::assert_cases(swapped(hyp2f1_parts), 1e-14, &cases);
}

#[test]
fn test_hyp2f1_symmetric_real() {
    // Arb at the two ends of the transformed parameter range.
    let cases = [(0.5, 1.372_880_500_618_350_2), (32.0, 105_012_102.535_169_36)];
    xsref::assert_cases(|h: f64| hyp2f1((h, h, 2.0 * h, 0.75)), 8e-15, &cases);
    for (h, _) in cases {
        let actual = xsf::hyp2f1(h, h, 2.0 * h, 0.75);
        for y in [0.0, -0.0] {
            let complex = xsf::hyp2f1(h, h, 2.0 * h, c64(0.75, y));
            assert_eq!(complex.re, actual);
            assert_eq!(complex.im.to_bits(), 0.0_f64.to_bits());
        }
    }
}

#[test]
fn test_hyp2f1_c64_unit_exponent_reciprocal() {
    let big = 2f64.powi(60);
    xsref::assert_cases(
        hyp2f1_parts,
        4e-15,
        &[
            ((1.0, 1.0, 1.0, c64(10.0, -10.0)), [-9.0 / 181.0, -10.0 / 181.0]),
            ((1.0, 1.0, 1.0, c64(10.0, 10.0)), [-9.0 / 181.0, 10.0 / 181.0]),
            ((big, 1.0, big, c64(10.0, -10.0)), [-9.0 / 181.0, -10.0 / 181.0]),
            ((big, 1.0, big, c64(10.0, 10.0)), [-9.0 / 181.0, 10.0 / 181.0]),
            ((1.0, big, big, c64(10.0, -10.0)), [-9.0 / 181.0, -10.0 / 181.0]),
            ((1.0, big, big, c64(10.0, 10.0)), [-9.0 / 181.0, 10.0 / 181.0]),
        ],
    );
    for (a, b, c) in [(1.0, 1.0, 1.0), (big, 1.0, big), (1.0, big, big)] {
        for sign in [-1.0, 1.0] {
            let actual = xsf::hyp2f1(a, b, c, c64(1.0, sign * f64::MAX));
            assert_eq!(actual.re.to_bits(), 0.0_f64.to_bits());
            assert_eq!(actual.im, sign / f64::MAX);
        }
    }
    let below = 1.0_f64.next_down();
    let above = 1.0_f64.next_up();
    for x in [below, above] {
        let actual = xsf::hyp2f1(1.0, 1.0, 1.0, c64(x, -1.0));
        assert_eq!(actual, c64(1.0 - x, -1.0));
    }
}

#[test]
fn test_hyp2f1_c64_common_parameter_polynomial() {
    for (a, b) in [(500.0, -500.0), (-500.0, 500.0)] {
        for y in [0.0, -0.0] {
            let actual = xsf::hyp2f1(a, b, 500.0, c64(0.75, y));
            assert_eq!(actual.re, 2.0_f64.powi(-1000));
            assert_eq!(actual.im.to_bits(), 0);
        }
    }
    // The rounded subtraction would give 1 before taking the power.
    let actual = xsf::hyp2f1(500.0, -1_048_575.0, 500.0, c64(2.0_f64.powi(-55), 0.0));
    assert_eq!(actual, c64(0.999_999_999_970_896_2, 0.0));
    // The real-axis shortcut must preserve small components off the axis.
    let actual = xsf::hyp2f1(2.0, -2.0, 2.0, c64(2.0_f64.powi(-54), 1.0));
    assert_eq!(actual, c64(-2.0_f64.powi(-53), -2.0));
    let y = DENORM_MIN;
    let actual = xsf::hyp2f1(4.0, -3.0, 4.0, c64(1.5, y));
    assert_eq!(actual, c64(-0.125, -y));
    // With c negative, retain termination at c rather than canceling it.
    assert_eq!(xsf::hyp2f1(-2.0, 3.0, -2.0, c64(0.5, 0.0)), c64(4.0, 0.0));
}

#[test]
fn test_hyp2f1_c64_linear_subnormal_denominator() {
    // For a=b=-1 the exact polynomial is 1 + z/c.
    let c = -f64::from_bits(1_u64 << 50);
    let large = 2.0_f64.powi(1022);
    for zero in [0.0, -0.0] {
        let value = xsf::hyp2f1(-1.0, -1.0, c, c64(0.25, zero));
        assert_eq!(value.re, -large);
        assert_eq!(value.im.to_bits(), 0);
    }
    for sign in [1.0, -1.0] {
        let value = xsf::hyp2f1(-1.0, -1.0, c * 0.5, c64(0.125, sign * 0.125));
        assert_eq!(value, c64(-large, -sign * large));
    }
    let value = xsf::hyp2f1(-1.0, -1.0, c, c64(-c, DENORM_MIN));
    assert_eq!(value, c64(0.0, -2.0_f64.powi(-50)));
    assert!(xsf::hyp2f1(-1.0, -1.0, c, c64(1.0, 0.0)).re.is_infinite());
    assert!(
        xsf::hyp2f1(-1.0, -1.0, 0.0, c64(0.25, 0.0))
            .re
            .is_infinite()
    );
}

#[test]
fn test_hyp2f1_c64_small_negative_upper_parameters() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        hyp2f1_parts,
        4e-15,
        &[(
            (-0.9, -0.9, -159.5, c64(0.3, -0.5)),
            [0.998_476_463_477_104_6, 0.002_539_136_897_072_809],
        )],
    );
}

#[test]
fn test_hyp2f1_c64_negative_c_near_real_axis() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        hyp2f1_parts,
        2e-13,
        &[
            ((633.7, -41.54, -447.8, c64(-2.224, 0.0)), [-4.521_248_084_955_233e16, 0.0]),
            ((-0.0014, 0.02, -360.5, c64(0.84, 0.0)), [9.903_587_124_234_994e252, 0.0]),
            (
                (0.2, 3.5, -722.1, c64(-4.5, 1e-300)),
                [1.004_437_693_182_869_1, -1.003_353_430_295_178_6e-303],
            ),
            (
                (-0.0014, 0.02, -360.5, c64(0.84, 0.001)),
                [-8.822_750_699_594_188e252, 4.349_496_909_011_168e252],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_cancelled_series() {
    // Arb at the binary64 inputs. Gauss, Euler, both Pfaff forms and the two connections.
    xsref::assert_cases(
        hyp2f1_complex,
        2e-14,
        &[
            (
                (-1.442, 2.032, -23.61, c64(0.8332, 0.1839)),
                c64(2_995_753_864_184.163_6, 1_194_460_371_510.398_2),
            ),
            (
                (-2.28, 31.41, -6.383, c64(0.4093, 0.7732)),
                c64(4_374.054_645_983_76, -1_056.224_626_692_751_6),
            ),
            (
                (3.789, -16.89, -29.21, c64(-0.6448, 0.5826)),
                c64(0.157_255_208_890_284_35, 0.213_339_183_024_510_55),
            ),
            (
                (-3.003, 33.59, -29.5, c64(0.02372, 0.5132)),
                c64(-1.669_070_398_489_330_5, -4.075_920_901_903_407),
            ),
            (
                (17.2, 26.41, -23.51, c64(-1.139, 0.1275)),
                c64(-2_545.089_784_116_127_7, 718.902_771_218_642_6),
            ),
            (
                (-6.149, 9.19, -9.181, c64(0.6312, 0.8684)),
                c64(-32.825_426_591_973_034, -15.155_699_294_187_661),
            ),
            (
                (51.6, -10.6, -11.7, c64(-0.0967, 0.997)),
                c64(-5_914_198_536.225_006, 1_657_732_082.063_998_5),
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_negative_c_retries() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        hyp2f1_complex,
        5e-16,
        &[
            (
                (-0.3932, -0.3472, -435.8, c64(0.5021, -0.2831)),
                c64(0.999_787_053_799_284_6, 8.494_333_769_585_359e-5),
            ),
            (
                (-0.4, -0.3, -400.5, c64(0.0, 0.99)),
                c64(0.999_999_845_635_528_5, -0.000_296_628_865_792_090_4),
            ),
            (
                (-0.4, -0.3, -250.5, c64(0.0, 0.99)),
                c64(0.999_999_604_832_118_2, -0.000_474_250_069_701_968_2),
            ),
        ],
    );
    xsref::assert_cases(
        hyp2f1_complex,
        4e-15,
        &[
            (
                (-1.741, -1.994, -319.8, c64(0.2426, -0.9674)),
                c64(0.997_355_484_401_739_6, 0.010_495_618_998_555_919),
            ),
            // Bounded Pfaff guards: -b > 2(2 - d), subnormal tol, and late-check doubling
            // (jorenham/xsf-rust#3701).
            ((-4.5, -4.5, -10.25, c64(0.25, 0.0)), c64(0.582_796_684_976_359_1, 0.0)),
            ((-1e-150, -1e-150, -5.5, c64(0.25, 0.0)), c64(1.0, 0.0)),
            ((-0.5, -0.5, -25.0 + 1e-8, c64(0.1, 0.0)), c64(0.999_000_519_146_488, 0.0)),
        ],
    );
    xsref::assert_cases(
        hyp2f1_complex,
        8e-14,
        &[
            (
                (-0.3847, -0.9426, -308.9, c64(0.6158, 0.6614)),
                c64(2_435_920_105_637_012.5, 2_627_472_522_091_448.0),
            ),
            // Purely imaginary z makes the bounded connection's Lopez-Temme ratio >= 1
            // (jorenham/xsf-rust#3701).
            (
                (-15.25, -15.25, -40.5, c64(0.0, 0.8)),
                c64(-1.151_380_017_175_661_4, 2.346_620_532_995_777),
            ),
        ],
    );
    xsref::assert_cases(
        hyp2f1_complex,
        7e-9,
        &[(
            (-0.2, -0.4, -80.3, c64(0.530_558_13, 1e-9)),
            c64(1.900_613_879_718_902_7e-6, -3.228_617_360_837_406_5e-7),
        )],
    );
    xsref::assert_cases(
        hyp2f1_complex,
        2e-13,
        &[
            ((-0.16, 2.5, -25.6, c64(0.6, 0.0)), c64(-4_907_160.979_221_902, 0.0)),
            (
                (1.2, 72.0, -11.5, c64(-0.6, 0.7)),
                c64(-0.039_641_198_792_140_606, -0.124_726_215_357_959_3),
            ),
        ],
    );
    // Bounded Pfaff declines a lossy Lopez-Temme sum with |z/(z - 1)| > 1
    // (jorenham/xsf-rust#3701).
    let input = (-150.25, -10.25, -170.5, c64(0.58, 0.8));
    let expected = c64(-0.194_241_577_577_807_22, 0.090_887_655_754_770_41);
    xsref::assert_close(hyp2f1_complex(input), expected, 4e-13, input);
}

#[test]
fn test_hyp2f1_c64_regrowing_lopez_temme() {
    // Small terms that grow again near the pole of c (jorenham/xsf-rust#4848), Arb at the exact
    // binary64 inputs.
    xsref::assert_cases(
        hyp2f1_complex,
        1e-14,
        &[
            (
                (12.21, -77.83, -92.97, c64(0.01, 0.97)),
                c64(-0.027_144_261_576_441_727, 0.040_601_037_602_404_76),
            ),
            (
                (-24.25, -85.21, -66.64, c64(0.015, -0.961)),
                c64(-55_367.507_240_334_87, -26_349.737_377_344_245),
            ),
            (
                (-5.71, -70.4, -69.99, c64(0.476, -0.89)),
                c64(1.158_980_019_338_273_5, -0.388_610_161_386_726_4),
            ),
            (
                (-6.5, -185.25, -176.75, c64(0.5, 0.86)),
                c64(-13.700_109_224_995_815, 2.778_525_503_398_25),
            ),
            (
                (9.5, -363.25, -364.75, c64(0.51, 0.859)),
                c64(-3_350_031_773_167.745_6, 10_140_193_506_367.588),
            ),
            (
                (1.5, -87.25, -92.75, c64(0.48, -0.91)),
                c64(0.066_627_276_561_138_63, -0.973_791_025_555_427_6),
            ),
            (
                (-55.56, -173.3, -178.9, c64(0.48, -0.91)),
                c64(6.419_950_712_099_044, 1.302_983_181_073_832_8),
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_large_uppers_negative_c() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        hyp2f1_parts,
        1e-13,
        &[
            // Growth of the Taylor coefficients near zero and loss of precision along the arc.
            (
                (100.1, 300.0, -0.5, c64(0.2, 0.8)),
                [2.747_488_222_739_187_7e66, 3.493_677_156_679_744_6e66],
            ),
            (
                (200.1, 600.0, -0.5, c64(0.2, 0.8)),
                [-1.555_371_789_401_163e131, -7.846_962_670_432_812e130],
            ),
            (
                (1000.0, 5000.0, -8.25, c64(-0.25, 0.15)),
                [4.172_639_895_324_354e-83, -5.098_837_619_589_250_4e-83],
            ),
            (
                (100.0, 100.0, -0.5, c64(0.0, 0.88)),
                [4.471_614_611_650_996e26, -5.428_219_138_912_782e27],
            ),
            (
                (260.0, 260.0, -0.5, c64(0.0, 0.88)),
                [1.023_838_783_289_186_8e69, -1.562_174_155_776_933_2e69],
            ),
            (
                (260.0, 260.0, -1.5, c64(0.0, 0.88)),
                [-2.546_646_272_676_247_3e71, -3.201_101_717_880_273_5e71],
            ),
            (
                (400.0, 400.0, -0.5, c64(0.3, 0.45)),
                [1.412_546_941_030_548_5e247, -4.081_272_227_253_024e247],
            ),
            (
                (100.0, 101.0, -1.001, c64(-0.88, 0.01)),
                [-6.760_843_706_769_146e-23, -8.348_164_406_201_022e-23],
            ),
            (
                (100.0, 101.0, -0.5, c64(-0.75, 1e-6)),
                [-3.643_177_635_294_44e-23, -4.985_467_542_570_277e-27],
            ),
            (
                (1050.0, 1050.0, -0.5, c64(-0.99, 0.01)),
                [-1.126_719_033_657_77e-309, 2.558_360_336_788_56e-309],
            ),
            (
                (260.0, 260.0, -1.5, c64(0.0, 0.95)),
                [-9.118_343_557_938_342e67, 2.135_257_281_613_437_4e67],
            ),
            (
                (100.0, 101.0, -0.5, c64(0.65, 0.7)),
                [-1.470_030_563_732_475_7e81, -9.166_289_622_372_977e80],
            ),
            // Fixed-point retries in the inverse, Pfaff and near-one regions.
            (
                (63.54, 201.5, -77.12, c64(-1.65, 0.2388)),
                [-2.495_576_201_219_724_6e-4, -2.241_603_784_568_386_6e-5],
            ),
            (
                (85.0, 230.0, -117.5, c64(-1.0, 0.08)),
                [3_275_218_532_760_078.0, -4_455_262_559_202_375.5],
            ),
            (
                (-42.25, -119.25, -176.5, c64(0.9, 0.5)),
                [7.261_966_662_237_729e-12, -1.199_796_624_613_827_6e-11],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_cancelled_euler_series() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        both_orders(hyp2f1_complex),
        1e-14,
        &[
            (
                (-70.5, -2.5, -150.2, c64(0.4, 0.1)),
                [c64(0.590_446_737_690_260_1, -0.086_077_900_332_356_45); 2],
            ),
            (
                (-94.36, -129.5, -383.1, c64(0.05525, 0.8148)),
                [c64(25.662_306_888_555_1, -0.197_879_960_075_994_82); 2],
            ),
            (
                (-0.06223, -5.353, -369.1, c64(0.003_404, -0.7933)),
                [c64(1.000_000_077_247_830_6, 0.000_715_975_080_324_823_9); 2],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_negative_c_lowering() {
    // Arb at the exact binary64 inputs (jorenham/xsf-rust#4296).
    let cases = [
        // A small correction in the positive-c seed, and cancellation near a zero.
        (
            (1e-16, 512.2, -8.5, c64(0.3878, 0.7868)),
            [-371.610_956_260_166_86, 327.763_311_150_382_83],
        ),
        ((1e-8, 2000.0, -10.5, c64(0.005, 0.0)), [0.026_182_035_084_276_186, 0.0]),
        // Arc outside |1-z| = 1, radial continuation and a terminating Euler transform.
        (
            (4.125, 928.0, -23.9, c64(0.057, 0.769)),
            [-2.445_371_088_784_306e-7, -1.931_742_144_496_560_3e-7],
        ),
        (
            (1e-8, 3040.0, -400.5, c64(0.031, 0.015)),
            [0.999_999_997_845_195_2, -9.224_355_949_294_022e-10],
        ),
        (
            (0.5, 2682.0, -400.5, c64(0.0, 0.95)),
            [-6.649_971_033_423_199e77, -2.573_891_993_586_501e77],
        ),
        // Growth from both uppers and a tiny ordinate after rotation.
        (
            (1e4, 1e4, -0.5, c64(1e-6, 8e-4)),
            [-1.679_449_560_137_442_4e176, -4.218_201_347_642_915e175],
        ),
        (
            (0.125, 64.0, -0.5, c64(-0.01, 1e-200)),
            [1.072_909_873_336_105_3, -1.012_498_441_064_602_9e-200],
        ),
        // Cancellation in the Euler series and in all four forms after Pfaff.
        ((0.01, 30.0, -0.5, c64(0.5, 0.0)), [-212_259_661.642_130_05, 0.0]),
        ((2.0, 65.0, -0.5, c64(-0.01, 0.5)), [6.176_768_999_703_460_5, 2.394_806_890_604_402]),
        // On and beyond the unit circle, including a lower parameter near a pole.
        ((0.3, 50.0, -20.5, c64(-1.0, 0.0)), [0.551_630_959_635_891_7, 0.0]),
        (
            (0.05, 900.0, -100.5, c64(-0.2, -1.0)),
            [0.882_799_106_564_353_3, -0.065_623_847_915_748_42],
        ),
        ((8.001, 2e-8, -7e-15, c64(1.0, 1.0)), [4.181_115_411_808_624, -4_487.987_929_505_651]),
        // A terminating Euler transform with |arg(1-z)| > pi/2.
        (
            (0.5, 50.5, -20.5, c64(1.5, 0.1)),
            [2.408_830_582_737_659_6e42, 1.682_505_022_300_116_7e43],
        ),
        // Negative upper parameters on either side of -1/2.
        ((-0.05, 200.0, -58.5, c64(-0.2, -0.9)), [9_939_523_967.137_665, -17_974_976_833.208_73]),
        (
            (-0.8, 72.8, -22.25, c64(-0.07, 0.615)),
            [-1_431_193.061_956_714_6, -5_190_208.784_985_376_5],
        ),
        // Seed underflow, an unsafe rescaling near zero and an integral Euler parameter c-b.
        ((1e-200, 2.0, -0.5, c64(1e-40, 0.0)), [1.0, 0.0]),
        ((1.0, 1.0, -0.5, c64(1e-100, 1e-240)), [1.0, -2e-240]),
        ((1.0, 500.5, -0.5, c64(0.001, 0.0)), [-1.420_053_485_559_152_2, 0.0]),
        // Consecutive Taylor centers round to the same point near 1.
        ((0.001, 8.0, -0.5, c64(1.0_f64.next_down(), 0.0)), [-4.221_723_944_103_38e133, 0.0]),
        // Nearly real radial retry, Taylor overflow and a path beyond the step budget.
        (
            (0.125, 64.0, -2.5, c64(-0.01, 1e-200)),
            [1.041_743_432_009_833, -4.988_572_003_685_992_4e-200],
        ),
        ((100.0, 100.0, -0.5, c64(0.999, 0.001)), [f64::NEG_INFINITY; 2]),
        ((300.0, 300.0, -0.5, c64(0.999, 0.001)), [f64::NEG_INFINITY; 2]),
    ];
    xsref::assert_cases(hyp2f1_parts, 1e-14, &cases);
    xsref::assert_cases(swapped(hyp2f1_parts), 1e-14, &cases);

    // Arb takes the lower lip on the cut. The upper lip is its conjugate.
    let (re, im) = (6.556_367_471_479_289e42, 4.763_479_797_260_678_4e42);
    let cut = [
        ((0.3, 50.0, -20.5, c64(1.5, 0.0)), [re, -im]),
        ((0.3, 50.0, -20.5, c64(1.5, -0.0)), [re, im]),
    ];
    xsref::assert_cases(hyp2f1_parts, 2e-14, &cut);
    xsref::assert_cases(swapped(hyp2f1_parts), 2e-14, &cut);
}

#[test]
fn test_hyp2f1_c64_negative_c_large_z() {
    // Arb at the exact binary64 inputs (jorenham/xsf-rust#4310).
    let cases = [
        ((-0.1, 200.0, -100.5, c64(0.0, 2.0)), [1_850_380.539_050_263, 955_180.855_582_704_9]),
        ((0.1, 200.0, -100.5, c64(3.0, -2.0)), [-41.916_936_893_930_014, 58.061_428_973_461_99]),
        (
            (0.0782, 280.6, -125.25, c64(1.82, -2.81)),
            [1.014_730_585_135_477_5, -0.180_457_872_512_015_28],
        ),
        // The scaled 1/z series resolve a sum that loses too much precision on the arc.
        ((27.5, 64.0, -175.1, c64(1.0, -16.0)), [4_638.606_415_024_794, -1_700.804_927_257_611]),
        // At z = 2 the scaled F falls below the normal range of its DD rounding units.
        (
            (110.0, 10_800.0, -0.5, c64(2.0, 0.001)),
            [2.198_358_498_373_210_4e303, 3.099_069_864_017_518_5e302],
        ),
    ];
    for f in [hyp2f1_parts, hyp2f1_conj_parts] {
        xsref::assert_cases(f, 1e-14, &cases);
        xsref::assert_cases(swapped(f), 1e-14, &cases);
    }
}

#[test]
fn test_hyp2f1_c64_negative_c_integer_difference() {
    // The 1/z series cancel for c < 0, but not those of the Euler transform. Arb at the exact
    // binary64 inputs.
    let cases = [
        ((13.8, 17.8, -13.6, c64(1.2, 3.0)), [1_619_554_167.125_105_4, -274_589_713.895_559_6]),
        (
            (17.8, 24.8, -9.4, c64(0.2, 5.3)),
            [-0.034_346_942_106_106_455, 0.036_069_561_426_939_775],
        ),
        ((13.2, 16.2, -13.6, c64(0.7, -4.0)), [247_578.845_850_478_45, -298_380.247_506_308_2]),
        // The series of both forms cancel here.
        ((4.25, 68.25, -10.5, c64(1.7, 1.3)), [-11_256_674_688.521_65, 65_216_034_257.563_16]),
        ((6.0, 69.0, -7.5, c64(1.7, -1.5)), [809_524.958_830_525_2, 898_710.106_673_814_5]),
    ];
    for f in [hyp2f1_parts, hyp2f1_conj_parts] {
        xsref::assert_cases(f, 2e-14, &cases);
        xsref::assert_cases(swapped(f), 2e-14, &cases);
    }
}

#[test]
fn test_hyp2f1_c64_negative_c_rounding() {
    // c - a or c - b rounds next to a pole, two solutions cancel, or Im F is proportional to a tiny
    // a. Arb at the exact binary64 inputs.
    let real = [
        ((5.0, 5.0, -126.0 + 1e-10, c64(-8.8, 0.0)), -50_281_759_185.142_79),
        ((51.0, 1.0, -79.0 + 1e-10, c64(-5.5, 0.0)), -13.400_576_740_114_488),
        ((4.0, 89.0, -377.25, c64(-3.0, 0.0)), 512.847_042_453_260_9),
        ((30.78, 2.0, -15.0 - 1e-10, c64(-7.3, 0.0)), 0.007_169_269_608_045_975),
        ((7.2, 17.0, -116.0 + 1e-10, c64(-6.7, 0.0)), -479_874_109_500.490_4),
    ]
    .map(|(input, expected)| (input, [expected, 0.0]));
    let complex = [
        (
            (1.1, 1.1, -89.9 + 1e-10, c64(6.0, 1.0)),
            [-3_152_031_140.853_984, -932_890_907.991_180_7],
        ),
        ((17.0, 20.0, -19.99, c64(1.0, 3.25)), [-1_386_222_705_859.222_7, 6_835_143_371_092.038]),
        ((1e-20, 4.5, -102.76, c64(-2.0, -0.4)), [1.0, 1.969_350_375_823_488e-22]),
        ((1e-20, 52.0, -4.62, c64(-30.0, 8.0)), [1.0, 2.615_206_679_266_311_5e-21]),
        (
            (1e-5, 21.04, -13.6, c64(-11.0, 2.0)),
            [0.999_962_554_714_750_6, 1.924_174_062_396_807e-6],
        ),
        // (c - a and c - b round to integers)
        (
            (1.3, 116.3, -31.7, c64(-0.8, 2.3)),
            [3.179_348_677_114_124e-17, -1.632_178_058_291_707_8e-16],
        ),
        // (Re F is far smaller than F on the cut, and Im F proportional to a)
        (
            (0.5, 30.5, -5.3, c64(1e3, 0.0)),
            [1.429_784_466_919_124_3e-85, 0.010_363_853_850_911_198],
        ),
        ((1e-16, 18.0, -1e-14, c64(3.0, 100.0)), [1.01, 1.617_388_765_658_606_4e-16]),
        (
            (0.5, 5.5, -17.1, c64(1e3, 1e-8)),
            [-2.181_777_053_275_044_3e-11, 0.188_110_414_743_088_6],
        ),
        (
            (1e-8, 1.0 + 1e-8, -60.0 + 1e-13, c64(-1.0, 2.0)),
            [0.957_378_689_776_622_7, 0.041_930_482_657_316_06],
        ),
    ];
    for cases in [&real[..], &complex] {
        xsref::assert_cases(hyp2f1_parts, 5e-14, cases);
        xsref::assert_cases(swapped(hyp2f1_parts), 5e-14, cases);
    }
}

#[test]
fn test_hyp2f1_c64_pfaff_accuracy() {
    // Arb at the exact binary64 inputs.
    let (a, b, c) = (8.095_813_935_368_371, 4.001_376_844_959_068_5, 4.078_873_014_294_075);
    xsref::assert_cases(
        hyp2f1_complex,
        8.8e-16,
        &[
            (
                (a, b, c, c64(-0.947_368_421_052_631_6, -0.526_315_789_473_684_1)),
                c64(-0.001_809_357_394_137_878_3, -0.003_481_887_377_423_739),
            ),
            (
                (a, b, c, c64(-0.947_368_421_052_631_6, 0.526_315_789_473_684_1)),
                c64(-0.001_809_357_394_137_878_3, 0.003_481_887_377_423_739),
            ),
        ],
    );
    // Arb at the exact binary64 inputs (#3346).
    xsref::assert_cases(
        hyp2f1_complex,
        4e-15,
        &[
            (
                (-154.43, -9.853, -164.8, c64(-0.2219, 0.0597)),
                c64(5.834_227_113_268_229, -2.859_801_274_128_289_4),
            ),
            (
                (-271.1, -1.751, 635.8, c64(-0.082_64, 0.6712)),
                c64(0.885_185_383_186_200_9, 0.489_177_129_748_396_06),
            ),
            (
                (-46.15, -2.328, -196.3, c64(-1.036, -0.2967)),
                c64(1.651_496_634_557_069_6, 0.215_888_756_173_401_6),
            ),
            (
                (-147.6, -1.578, -112.2, c64(-0.6929, 0.2591)),
                c64(9.456_788_045_985_154e22, 8.058_798_075_296_856e23),
            ),
            ((-134.4, -6.638, -112.1, c64(-0.2248, 0.0)), c64(4.880_996_763_419_299, 0.0)),
        ],
    );
    xsref::assert_cases(
        hyp2f1_complex,
        5e-15,
        &[
            (
                (-32.25, -3.743, 48.25, c64(-0.549, 0.401)),
                c64(-0.006_108_646_828_158_663, 0.261_644_423_684_785_3),
            ),
            (
                (-50.75, -0.615, -52.22, c64(-0.574, 0.92)),
                c64(1.360_596_965_097_129_2, -0.451_619_110_530_440_1),
            ),
        ],
    );
    xsref::assert_cases(
        hyp2f1_complex,
        3e-11,
        &[
            (
                (-30.147, -28.852, -62.25, c64(-0.9, 0.449)),
                c64(-18_906.225_615_650_02, 16_129.716_132_315_025),
            ),
            ((-43.25, -1.5e-323, 5e-324, c64(-0.9, 0.0)), c64(-3_413_614_667_597.588, 0.0)),
        ],
    );
    // Arb: -5.152e9 and -1.113e24. A finite result must match.
    for ((a, b, c, x), expected) in [
        ((-46_403.625, -1.25, -1600.125, -0.01), -5_151_669_985.871_384),
        ((-2950.5, -1.125, -1400.25, -0.2), -1.113_123_958_956_824e24),
    ] {
        let y = xsf::hyp2f1(a, b, c, c64(x, 0.0));
        let expected = c64(expected, 0.0);
        let error = (y - expected).norm() / expected.norm();
        assert!(!y.is_finite() || error < 4e-15, "{y}");
    }
}

#[test]
fn test_hyp2f1_c64_lopez_temme_symmetric_beta_weight() {
    let cases = [
        (
            (2.25, 8.25, 16.5, c64(0.113_793_103_448_275_98, 0.948_275_862_068_965_7)),
            [0.446_860_075_021_192_6, 0.731_321_493_403_688_5],
        ),
        (
            (16.25, 2.25, 4.5, c64(0.113_793_103_448_275_98, -1.024_137_931_034_483)),
            [-0.021_965_227_124_574_663, 0.009_908_300_237_809_064],
        ),
    ];
    xsref::assert_cases(hyp2f1_parts, 8e-15, &cases);
    xsref::assert_cases(hyp2f1_conj_parts, 8e-15, &cases);
}

#[test]
fn test_hyp2f1_c64_lopez_temme_small_odd_terms() {
    let b = 16.3125_f64;
    let z = c64(0.5, 0.866_025_403_784_438_6);
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        hyp2f1_parts,
        1e-14,
        &[
            ((15.75, b.next_down(), 32.625, z), [-1.145_189_436_074_619, 2.764_731_868_057_758_6]),
            ((15.75, b, 32.625, z), [-1.145_189_436_074_624_2, 2.764_731_868_057_756_6]),
            ((15.75, b.next_up(), 32.625, z), [-1.145_189_436_074_629_2, 2.764_731_868_057_754_5]),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_lopez_temme_parameter_order() {
    // Arb at the exact binary64 inputs, also at conj(z).
    let cases = [
        (
            (9.854, -14.732, 14.16, c64(0.638, -0.8683)),
            [-0.001_838_354_430_051_382_3, 0.014_966_128_267_305_905],
        ),
        (
            (8.849, -14.946, -1.694, c64(0.5993, -0.8826)),
            [527_042_171.148_339_2, -558_878_784.684_578_3],
        ),
        // The odd terms vanish in one order, where c = 2 (c - a), or are small one ulp away.
        (
            (-7.75, 4.25, -15.5, c64(0.341_379_310_344_827_7, -0.948_275_862_068_965_5)),
            [-1.050_983_485_011_692_1, -1.114_552_232_548_607_5],
        ),
        (
            (
                -7.749_999_999_999_999,
                4.25,
                -15.5,
                c64(0.341_379_310_344_827_7, -0.948_275_862_068_965_5),
            ),
            [-1.050_983_485_011_692, -1.114_552_232_548_608],
        ),
        (
            (
                -7.750_000_000_000_001,
                4.25,
                -15.5,
                c64(0.341_379_310_344_827_7, -0.948_275_862_068_965_5),
            ),
            [-1.050_983_485_011_692_6, -1.114_552_232_548_607_2],
        ),
        // c = 2b, with a term ratio dividing by c/2 + 7/2 = 2^-51 after a small term.
        (
            (
                -3.999_999_999_999_999_6,
                -3.499_999_999_999_999_6,
                -6.999_999_999_999_999,
                c64(0.5, 0.866_025_403_784_438_6),
            ),
            [-0.378_896_182_077_845_76, -0.656_267_438_152_697_5],
        ),
    ];
    xsref::assert_cases(hyp2f1_parts, 1e-13, &cases);
    xsref::assert_cases(swapped(hyp2f1_parts), 1e-13, &cases);
    xsref::assert_cases(hyp2f1_conj_parts, 1e-13, &cases);
    xsref::assert_cases(swapped(hyp2f1_conj_parts), 1e-13, &cases);
}

#[test]
fn test_hyp2f1_c64_lopez_temme_dip() {
    // Arb at the exact binary64 inputs, also at conj(z).
    let cases = [
        // The terms dip, and grow again past c + n = -1/4.
        (
            (0.5, -95.125, -105.25, c64(0.375, 0.906_25)),
            [0.879_448_710_243_232_6, 0.420_597_622_480_321],
        ),
        // c + n stays negative within the term limit.
        (
            (0.5, -3000.5, -3000.25, c64(0.0, 0.9375)),
            [0.794_258_086_626_283_2, 0.314_106_447_021_066],
        ),
    ];
    xsref::assert_cases(hyp2f1_parts, 1e-13, &cases);
    xsref::assert_cases(hyp2f1_conj_parts, 1e-13, &cases);
}

#[test]
fn test_hyp2f1_c64_lopez_temme_growing_terms() {
    // The terms overflow, and those with the upper parameters swapped start tiny but grow.
    let input = (-2250.5, 1e-25, 50.25, c64(0.0, 1.0));
    let actual = hyp2f1_complex(input);
    // Arb at the exact binary64 inputs, or NaN.
    if !actual.is_nan() {
        let expected = [6.450_899_072_505_266_4e215, -1.134_025_706_455_491_9e215];
        xsref::assert_close([actual.re, actual.im], expected, 1e-13, input);
    }
}

#[test]
fn test_hyp2f1_c64_lopez_temme_near_c() {
    // Arb at the exact binary64 inputs, also at conj(z).
    // With c near b, the terms grow far past the sum and almost cancel again.
    let z = c64(0.5625, -0.8125);
    for (c, expected) in [
        (-56.874_999, c64(-0.039_422_469_447_030_41, 0.885_589_629_206_983_8)),
        (-56.874_999_9, c64(-0.039_422_448_799_181_074, 0.885_589_619_897_664_7)),
    ] {
        for (z, expected) in [(z, expected), (z.conj(), expected.conj())] {
            let parts = [expected.re, expected.im];
            for (a, b) in [(-1.5, -56.875), (-56.875, -1.5)] {
                let input = (a, b, c, z);
                xsref::assert_close_atol(hyp2f1_parts(input), parts, 1e-10, 1e-10, input);
            }
        }
    }
}

#[test]
fn test_hyp2f1_c64_lopez_temme_paired_sum_fallback() {
    let b = 5e11_f64.next_down();
    // Lopez-Temme moments evaluated in Arb at the exact binary64 inputs.
    xsref::assert_cases(
        hyp2f1_parts,
        2e-13,
        &[(
            (1000.0, b, 1e12, c64(0.5, 0.866_025_403_784_438_6)),
            [-1.473_459_611_433_148e62, 2.552_106_909_903_471e62],
        )],
    );
}

#[test]
fn test_hyp2f1_c64_transform2_euler() {
    // unlike in xsf: the 1/z transformation of the Euler transform (mpmath references)
    xsref::assert_cases(
        hyp2f1_complex,
        9e-14,
        &[
            // a - b an integer: the limiting case
            (
                (8.5, 6.5, -4.25, c64(-1.0, 0.5)),
                c64(-14.914_154_962_801_387, 2.508_617_290_210_916_7),
            ),
            (
                (4.3, 4.4, -4.2, c64(-0.9, 0.8)),
                c64(-13.468_832_852_470_712, -27.983_525_735_799_486),
            ),
            // the limiting case with b within 1e-15 of an integer
            (
                (8.881_784_197_001_252e-16, 8.881_784_197_001_252e-16, -1.25, c64(-1.0, 0.5)),
                c64(1.0, -4.661_160_101_737_811e-31),
            ),
            // (1 - z)^(c - a - b) is subnormal
            (
                (9.48, 9.48, -7.69, c64(2.97e11, 8.92e11)),
                c64(3.884_057_170_000_241_6e-108, -6.451_235_141_304_403e-108),
            ),
            // c - (c - a) loses a
            (
                (5e-6, -3.125, -9.0625, c64(133.5, -390.75)),
                c64(3.466_873_805_327_974, -0.823_490_927_100_644_6),
            ),
        ],
    );
    // c - b = -a, a tie in the gamma ratio's argument order (Arb, jorenham/xsf-rust#3701)
    let input = (1.5, 4.0, 2.5, c64(-2.4, 0.5));
    let expected = c64(0.068_067_708_802_584_48, 0.019_398_584_563_313_424);
    xsref::assert_close(hyp2f1_complex(input), expected, 1e-15, input);
}

#[test]
fn test_hyp2f1_c64_inverse_lopez_temme() {
    // The 1/z terms cancel, but the Lopez-Temme series does not. Arb at the binary64 inputs.
    let cases = [
        (
            (15.75, 16.5, 32.625, c64(0.75, 1.0)),
            c64(-1.587_295_690_150_468_2, -4.321_281_223_476_627),
        ),
        (
            (27.048, 29.901, 46.704, c64(-1.483_752_897_983_188, 0.369_995_905_609_408_26)),
            c64(-3.999_435_224_208_415e-8, 9.445_129_048_405_783e-9),
        ),
        (
            (4.551, 9.229, 40.233, c64(0.487_808_055_590_822_96, -1.306_392_206_115_161_6)),
            c64(0.109_329_995_590_975_23, -1.193_178_024_137_373_5),
        ),
        // With a < 0 the paired Lopez-Temme sum does not apply, so keep the 1/z sum.
        (
            (-10.5, -32.75, -60.25, c64(0.0, 12.0)),
            c64(-74_172_362.262_856_14, 60_548_017.841_367_66),
        ),
        // Its tail bound fails within the retry's terms (jorenham/xsf-rust#3701).
        (
            (18.0, 31.75, 80.0, c64(-80.0, -60.0)),
            c64(9.306_558_585_441_735e-29, 8.363_117_150_855_194e-28),
        ),
        // The paired Lopez-Temme retry exhausts its term limit without converging
        // (jorenham/xsf-rust#3701).
        ((43.0, 1.5, 96.0, c64(0.8, 1.2)), c64(0.648_866_608_323_537_4, 1.112_865_364_377_821)),
        // The 1/z sum exhausts its term limit.
        (
            (180.25, 0.5, 12.0, c64(-1.1, 0.12)),
            c64(0.231_649_403_096_075_82, 0.011_958_760_755_305_328),
        ),
    ];
    xsref::assert_cases(hyp2f1_complex, 1.9e-14, &cases);
    xsref::assert_cases(hyp2f1_conj, 1.9e-14, &cases);
}

#[test]
fn test_hyp2f1_c64_inverse_right_of_one() {
    // The 1/z terms cancel, but a continuation of the Pfaff transform does not, also on the cut.
    // Arb at the binary64 inputs.
    let cases = [
        (
            (30.0, 30.0, 70.0, c64(3.0, 4.0)),
            c64(-5.028_792_555_838_451e-9, 1.124_381_477_749_243_9e-7),
        ),
        (
            (30.0, 30.5, 70.0, c64(3.0, 4.0)),
            c64(-4.065_511_211_700_63e-8, 7.076_264_168_987_259e-8),
        ),
        (
            (30.0, 30.0, 70.0, c64(1.3, 2.7)),
            c64(-8.591_272_605_371_156e-5, -5.779_824_854_777_998_4e-5),
        ),
        (
            (30.0, 30.0, 70.0, c64(5.0, 0.0)),
            c64(0.087_426_398_082_778_76, -0.134_398_424_163_559_2),
        ),
    ];
    xsref::assert_cases(hyp2f1_complex, 2e-14, &cases);
    xsref::assert_cases(hyp2f1_conj, 2e-14, &cases);
}

#[test]
fn test_hyp2f1_c64_inverse_negative_c_right_of_one() {
    // The 1/z terms cancel for c < 0 right of 1 with |1 - z| >= 1 (#3791). Arb at the binary64
    // inputs.
    let cases = [
        (
            (-36.7, -47.5, -81.3, c64(2.5, 0.5)),
            c64(1.542_351_074_916_841e-5, 1.053_809_851_603_630_3e-5),
        ),
        (
            (-56.7, -47.5, -101.3, c64(2.5, 0.5)),
            c64(-7.729_012_195_652_341e-7, 6.950_899_820_730_592e-8),
        ),
        (
            (-26.7, -37.5, -61.3, c64(2.2, 0.3)),
            c64(1.478_138_114_904_466_3e-6, -4.008_378_391_259_123e-7),
        ),
        (
            (-26.7, -37.5, -61.3, c64(2.0, 0.0)),
            c64(-2.197_574_727_311_46e-9, -6.903_612_211_061_689e-10),
        ),
        (
            (41.3, -63.4, -22.3, c64(1.75, 0.87)),
            c64(3.753_807_432_970_063e60, -9.838_533_291_706_199e60),
        ),
    ];
    xsref::assert_cases(hyp2f1_complex, 2e-14, &cases);
    xsref::assert_cases(hyp2f1_conj, 2e-14, &cases);
}

#[test]
fn test_hyp2f1_c64_cancelled_inverse_solutions() {
    // Arb at the binary64 inputs (#3824), conjugated for the upper lip.
    let cases = [
        (
            (-93.1, -59.1, -153.7, c64(2.5, 0.0)),
            c64(-9.697_153_670_421_5e-15, -5.244_715_583_431_797e-16),
        ),
        (
            (-99.8, -90.3, -193.1, c64(1.4, 0.1)),
            c64(-1.123_237_716_072_297_2e-39, 1.852_908_849_520_948_3e-39),
        ),
        ((-26.2, 58.1, 33.3, c64(2.9, 0.0)), c64(63_366_035_103_057.19, -46_038_119_333_451.39)),
        // Off the cut (#3791)
        (
            (-93.1, -59.1, -153.7, c64(2.5, 0.1)),
            c64(4.341_813_810_902_427e-14, -3.425_707_810_623_406e-14),
        ),
        (
            (-89.5, -45.3, -136.8, c64(2.3, 1.3)),
            c64(0.560_536_461_163_429_6, -1.414_837_364_667_476),
        ),
        (
            (-22.15, -96.2, -115.88, c64(2.1, 0.814)),
            c64(0.054_813_423_603_477_204, -0.380_437_265_592_563_44),
        ),
    ];
    xsref::assert_cases(hyp2f1_complex, 2e-14, &cases);
    xsref::assert_cases(hyp2f1_conj, 2e-14, &cases);

    // The fixed-point series reaches its iteration limit, leaving the 1/z sum: 1.3e-11, but 8.9e-10
    // with the Windows libm.
    let fallback = [(
        (-200.2, -100.7, -800.3, c64(1.406, 0.085)),
        c64(-13_284.369_561_470_112, 36_003.812_310_612_295),
    )];
    xsref::assert_cases(hyp2f1_complex, 1e-9, &fallback);
    xsref::assert_cases(hyp2f1_conj, 1e-9, &fallback);
}

#[test]
fn test_hyp2f1_c64_inverse_tiny_imag() {
    // The imaginary part of the Lopez-Temme prefactor underflows, so keep the 1/z sum.
    // Arb at the binary64 inputs, compared componentwise.
    let cases = [(
        (128.25, 8.75, 100.125, c64(-2.0, 2.0_f64.powi(-970))),
        [1.415_783_188_282_483_4e-5, 4.484_815_861_380_78e-297],
    )];
    xsref::assert_cases(hyp2f1_parts, 1e-13, &cases);
    xsref::assert_cases(hyp2f1_conj_parts, 1e-13, &cases);
}

#[test]
fn test_hyp2f1_c64_inverse_regrowing_terms() {
    // The 1/z terms fall below the sum and grow again, near k = b - a for a < 0 (#3284). Arb at
    // the binary64 inputs, the lip of the cut at Im z = 1e-300.
    let cases = [
        (
            (-2.382, 100.5, 55.53, c64(1.123, -0.0075)),
            c64(-8.228_473_452_980_365, -18.704_849_978_117_142),
        ),
        (
            (-2.382, 100.5, 55.53, c64(1.123, 0.0)),
            c64(6.720_421_943_879_972, -23.332_891_889_588_815),
        ),
        (
            (-13.93, 93.14, 21.06, c64(1.13, -0.0746)),
            c64(67_693_829.248_572_35, 164_585_445.360_985_46),
        ),
        (
            (-10.06, 66.77, 2.821, c64(1.099, -0.11)),
            c64(6.209_578_534_081_448e26, -6.324_450_479_857_801e25),
        ),
        (
            (-6.981, 63.68, 97.39, c64(-1.007, 0.4985)),
            c64(8.104_749_214_426_883, -38.889_268_573_106_23),
        ),
        (
            (147.5, 78.48, 180.1, c64(-1.072, -1.565)),
            c64(6.867_367_376_728_497e-29, -4.090_775_678_969_236e-28),
        ),
        (
            (-5.408, 87.7, 1.65, c64(-0.041_44, 1.206)),
            c64(-18_865_567.490_356_36, -115_111_507.030_978_64),
        ),
        // The terms of the 1 - z check also grow again (#3372).
        (
            (-747.6, 374.7, -796.5, c64(1.194, 1e-8)),
            c64(4.186_973_583_277_293_4e303, 1.288_643_379_527_026_3e304),
        ),
        // The 1/z terms underflow before they grow again (#3372).
        (
            (5.991, 699.6, 333.5, c64(1.22, 0.01401)),
            c64(-1.906_375_276_488_594e18, -4.521_402_514_053_305_3e18),
        ),
        (
            (-9.799, 584.2, 187.8, c64(1.27, -0.001_499)),
            c64(1.078_174_722_907_673_2e19, 5.835_086_244_835_116e18),
        ),
        (
            (-8.567, 966.1, -8.926, c64(1.956, -0.003_701)),
            c64(-2.688_905_330_362_768_6e22, 1.360_733_977_930_066_3e23),
        ),
        (
            (-5.819, 798.1, -22.25, c64(1.978, -0.02394)),
            c64(-2.931_597_719_634_001e41, 2.917_027_546_504_545e41),
        ),
        (
            (4.744, 826.4, -20.61, c64(2.173, -0.05141)),
            c64(-2_359.301_568_447_124_7, 523.000_437_434_914_7),
        ),
    ];
    xsref::assert_cases(hyp2f1_complex, 2e-13, &cases);
    xsref::assert_cases(hyp2f1_conj, 2e-13, &cases);
    // The first 1/z term of a subnormal a must not underflow, compared componentwise (#3372).
    let subnormal = [((DENORM_MIN, 1.0001, 2.0, c64(1.5, 0.5)), [1.0, 4.999e-324])];
    xsref::assert_cases(hyp2f1_parts, 2e-13, &subnormal);
    xsref::assert_cases(hyp2f1_conj_parts, 2e-13, &subnormal);
    // The continuation is more accurate than the sum past the regrowth.
    let continued = [(
        (-18.78, 52.43, 74.64, c64(-0.5701, -1.085)),
        c64(-7_028.796_202_782_664, -1_200.619_785_398_197_8),
    )];
    xsref::assert_cases(hyp2f1_complex, 5e-15, &continued);
    xsref::assert_cases(hyp2f1_conj, 5e-15, &continued);
}

#[test]
fn test_hyp2f1_c64_inverse_near_equal() {
    // a - b is near an integer, so the poles of the 1/z terms nearly cancel (the last two after
    // the Euler transform). Arb at the binary64 inputs, compared componentwise.
    let cases = [
        (
            (1.0 + 2.0_f64.powi(-47), 1.0 + f64::EPSILON, 2.0, c64(2.0, 0.25)),
            [0.163_330_184_812_119_58, 1.427_890_722_129_949_3],
        ),
        (
            (
                0.618_776_231_689_070_1,
                0.618_776_231_689_068_9,
                2.982_633_969_189_627_5,
                c64(-3.459_733_432_750_732, -0.853_452_349_090_242_8),
            ),
            [0.764_767_445_893_113_2, -0.033_055_478_840_512_145],
        ),
        (
            (
                0.997_388_517_972_448_7,
                -1.002_611_482_027_599_8,
                3.150_968_818_948_326_7,
                c64(2.045_922_291_999_997_5, 0.333_194_302_263_917),
            ),
            [0.351_688_010_827_500_9, -0.104_787_053_409_834_48],
        ),
        (
            (
                -6.198_721_292_721_535,
                -3.198_721_292_721_532_3,
                -2.126_916_436_678_337,
                c64(-1.018_479_056_347_564_7, 1.446_640_991_662_744_5),
            ),
            [-2_615.177_010_022_977_4, -2_193.034_090_860_991],
        ),
        (
            (
                2.891_850_628_025_062,
                2.891_850_628_025_058,
                -1.673_453_207_224_207,
                c64(-0.656_577_054_389_945_3, 0.973_480_163_347_360_1),
            ),
            [-0.486_955_198_463_085_9, -6.854_834_441_578_813],
        ),
        (
            (
                3.0,
                2.000_000_000_000_001_3,
                4.0,
                c64(3.514_055_857_750_915, -0.331_333_151_666_662_44),
            ),
            [0.154_015_399_276_666_3, 0.445_105_599_187_927_8],
        ),
    ];
    // (2e-14, as the real part of the fifth is 1/14 of the norm)
    xsref::assert_cases(hyp2f1_parts, 2e-14, &cases);
    xsref::assert_cases(swapped(hyp2f1_parts), 2e-14, &cases);
    xsref::assert_cases(hyp2f1_conj_parts, 2e-14, &cases);
    xsref::assert_cases(swapped(hyp2f1_conj_parts), 2e-14, &cases);
}

#[test]
fn test_hyp2f1_c64_inverse_near_equal_edges() {
    // a - b is near an integer: with large c, with c - b an integer, near 1/8, or with an
    // overflowing (1 + d)_m. Arb at the binary64 inputs, compared componentwise.
    xsref::assert_cases(
        hyp2f1_parts,
        // (the second and third lose about 3e-14 in one component to cancellation)
        5e-14,
        &[
            (
                (2.125, 1.0, 101.0, c64(100.0, 1.0)),
                [-0.382_351_731_216_135_9, 1.089_877_562_791_618],
            ),
            (
                (28.125_000_000_000_227, 3.125, 6.125, c64(2.0, 0.25)),
                [-5.932_929_836_608_319e-4, -3.525_838_182_852_035e-5],
            ),
            (
                (1.125, 1.0, 2.0625, c64(2.0, 0.25)),
                [-0.027_024_445_301_198_41, 1.453_291_172_228_273_7],
            ),
            (
                (3_000.125 + 2.0_f64.powi(-20), 0.125, 1.25, c64(100.0, 1.0)),
                [0.183_905_066_744_820_52, 0.075_906_798_189_663_85],
            ),
        ],
    );
    // On the real axis below -1, the imaginary part stays +0.
    let a = -2.875 + 2.0_f64.powi(-14);
    xsref::assert_cases(
        hyp2f1_parts,
        4e-15,
        &[
            ((a, -2.875, 1.5, c64(-1.125, 0.0)), [-0.697_502_355_699_381_9, 0.0]),
            ((a, -2.875, 1.5, c64(-1.125, -0.0)), [-0.697_502_355_699_381_9, 0.0]),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_inverse_near_two_poles() {
    // a and b are near nonpositive integers, on opposite sides in the first and third, and in the
    // last, `c - b` is also near a nonpositive integer. Arb at the binary64 inputs.
    xsref::assert_cases(
        hyp2f1_complex,
        4e-15,
        &[
            (
                (-2.000_000_000_000_01, -6.999_999_999_999_4, 4.0, c64(0.0, 1.5)),
                c64(-3.724_999_999_999_198_5, 5.249_999_999_999_558),
            ),
            (
                (-13.000_000_000_000_01, -5.000_000_000_000_004, 1.0, c64(2.0, 0.0)),
                c64(124_515.000_000_001_38, 0.0),
            ),
            (
                (-2.000_000_000_000_004, -10.999_999_999_999_998, 5.0, c64(0.5, 3.0)),
                c64(-28.883_333_333_333_617, 24.200_000_000_000_017),
            ),
            (
                (-16.999_999_999_93, -0.999_999_999_2, -17.000_000_000_75, c64(1.14, -0.23)),
                c64(-0.139_999_999_610_685_52, 0.230_000_000_630_268_5),
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_inverse_near_three_poles() {
    // a, b and c are near nonpositive integers, and c - a or c - b is rounded. Arb at the
    // binary64 inputs.
    xsref::assert_cases(
        hyp2f1_complex,
        4e-15,
        &[
            (
                (-11.000_000_000_3, -10.999_999_995, -28.999_999_999_9, c64(10.81, 16.83)),
                c64(23_609_110.345_077_094, 7_393_905.055_926_473),
            ),
            (
                (-12.999_999_7, -12.000_000_000_1, -31.999_999_997, c64(0.81, 1.26)),
                c64(0.138_820_424_156_397_3, -0.469_148_574_907_796_8),
            ),
            (
                (-5.000_000_1, -5.000_000_000_3, -21.000_000_03, c64(2.7, 4.21)),
                c64(0.383_414_176_861_039_6, 2.667_117_888_361_936),
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_inverse_integer_c_minus_a() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        hyp2f1_parts,
        6e-16,
        &[((1.0, 1.0, 10.0, c64(10.0, -1.0)), [0.630_028_722_980_97, -1.115_775_674_015_055_5])],
    );
}

#[test]
fn test_hyp2f1_c64_inverse_integer_rounded_pole() {
    // Rounding a to b + 33 would put c - a on a pole. By Arb.
    let cases = [(
        (46.8, 13.8, 19.8, c64(43.0, -17.8)),
        [5.666_115_545_083_898e-31, -1.273_294_950_264_276_4e-31],
    )];
    for f in [hyp2f1_parts, hyp2f1_conj_parts] {
        xsref::assert_cases(f, 1e-13, &cases);
        xsref::assert_cases(swapped(f), 1e-13, &cases);
    }
}

#[test]
fn test_hyp2f1_c64_inverse_integer_large_a() {
    // a - b is an integer and Gamma(a) overflows (gh-2244); in the last two, (1 - z)^(c - a - b)
    // underflows. Arb at the binary64 inputs, compared componentwise.
    xsref::assert_cases(
        hyp2f1_parts,
        2e-14,
        &[
            (
                (180.0, 100.0, 125.5, c64(-2.0, 0.5)),
                [3.020_509_328_819_671_4e-66, 1.708_047_496_988_71e-65],
            ),
            (
                (187.0, 105.0, 125.5, c64(-2.0, 0.5)),
                [-2.482_296_999_002_554_6e-71, 2.983_532_921_504_48e-72],
            ),
            (
                (187.0, 90.0, 125.5, c64(-2.0, 0.5)),
                [7.206_274_521_205_293e-60, -6.691_889_189_747_599e-60],
            ),
            (
                (
                    197.46,
                    -0.539_999_999_999_992,
                    24.096,
                    c64(4.319_960_734_025_822, 9.391_402_568_842_924),
                ),
                [5.236_383_181_499_285, -9.689_051_624_988_759],
            ),
            (
                (187.0, 105.0, 124.999_999_661_270_98, c64(-22.0, 0.999_999_999_767_169_4)),
                [1.338_564_001_322_857_7e-176, -2.992_835_631_306_290_3e-174],
            ),
            (
                (231.0, 80.0, 6.5, c64(-14.817_493_273_898_183, 23.847_506_713_102_423)),
                [5.414_467_502_777_059e-190, 4.912_107_071_492_364e-190],
            ),
            (
                (218.0, 144.0, 51.5, c64(-21.0, 18.0)),
                [-5.704_597_589_396_346e-307, -2.390_606_909_611_691_7e-307],
            ),
        ],
    );
    // A subnormal result (Arb).
    xsref::assert_cases(
        hyp2f1_parts,
        1e-8,
        &[((125.0, 125.0, 150.5, c64(-550.0, 2.0)), [2.265_408_42e-315, 1.079_529_834e-315])],
    );
    // The 1/z series lose all digits of 7.4e-281, unlike a continuation of the Pfaff transform
    // (Arb).
    xsref::assert_cases(
        hyp2f1_parts,
        5e-13,
        &[(
            (269.209, 269.209, 102.193, c64(-5.116_255_236_708_257, 1.081_168_310_773_071_4)),
            [-2.751_056_993_986_911_6e-281, -6.883_612_334_113_631e-281],
        )],
    );
    // (-z)^(-b) overflows (Arb).
    xsref::assert_cases(
        hyp2f1_parts,
        2e-14,
        &[(
            (-111.6, -182.6, 25.5, c64(-53.532_855_637_485_9, -13.238_624_013_961_552)),
            [-1.605_566_467_870_386_9e236, -2.280_336_531_279_955_7e236],
        )],
    );
    // Both 1/z forms lose all digits of -1.4e-238 to cancellation, and return NaN.
    // The Pfaff retry recovers both components (Arb).
    xsref::assert_cases(
        hyp2f1_parts,
        2e-14,
        &[(
            (316.5, 235.5, 449.5, c64(-15.0, 4.0)),
            [-1.427_707_471_963_563e-238, -5.231_425_044_271_624e-239],
        )],
    );
    // The finite part underflows alone, and the results are subnormal.
    xsref::assert_cases(
        hyp2f1_parts,
        2e-5,
        &[
            // (Arb, rounded to subnormals)
            (
                (169.0, 156.0, 21.39, c64(-64.094_980_736_878_5, 14.159_687_357_613_613)),
                [4.15e-322, -8.4e-323],
            ),
            // (Arb)
            (
                (174.262, 234.262, -27.66, c64(-27.318_795_276_621_16, -46.785_907_089_397_25)),
                [7.728_839_684e-314, -5.336_630_119e-314],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_inverse_integer_fallback() {
    // The 1/z limit is not usable, but the Euler form, which does not reduce a and b, is.
    let (a, b, c) = (11.911_949_601_445_617, 10.911_949_601_445_617, 41.775_963_390_755_535);
    xsref::assert_cases(
        hyp2f1_parts,
        2e-10,
        &[
            // (Arb)
            (
                (a, b, c, c64(2.216_671_797_966_365, 0.113_686_126_346_338_54)),
                [-5_576.909_964_282_516, 1_424.503_175_073_857_4],
            ),
        ],
    );

    // Both 1/z limits lose all precision near the cut (#3225). Arb at the binary64 inputs.
    xsref::assert_cases(
        hyp2f1_parts,
        1e-14,
        &[
            (
                (-24.2, -30.2, -58.3, c64(1.25, -0.05)),
                [1.083_164_416_439_421e-13, 3.208_888_209_251_338e-13],
            ),
            (
                (-28.1, -29.1, -53.7, c64(1.9, -0.09)),
                [2.750_902_923_775_158_3e-9, 4.938_173_956_068_708e-9],
            ),
            (
                (-27.1, -30.1, -66.9, c64(1.85, 0.04)),
                [-4.707_525_863_267_264e-11, -5.220_852_627_030_645e-12],
            ),
            (
                (-50.125, -53.125, -331.75, c64(1.1, 1e-150)),
                [2.631_263_013_485_666e-5, -2.022_313_643_762_813e121],
            ),
            (
                (-24.25, -30.25, -58.5, c64(1.25, -0.05)),
                [1.182_157_243_675_729e-13, 3.036_566_527_296_731e-13],
            ),
        ],
    );
    xsref::assert_cases(
        hyp2f1_parts,
        1e-13,
        &[
            // Exact integer balances on the cut (Arb)
            (
                (-99.125, -100.125, -368.25, c64(1.101, 0.0)),
                [-3_295_903_599_428_017.5, -1.332_812_320_724_369_4e-20],
            ),
            (
                (-90.125, -104.125, -354.25, c64(1.1, 0.0)),
                [-4_239_931_342_023.107, -2.159_255_033_009_941e-20],
            ),
            // On the cut, a resolved Euler fallback, and an exact integer balance whose 1/z limit
            // resolves only the real part (Arb)
            (
                (-28.125, -43.125, -44.2499, c64(1.95, 0.0)),
                [-0.053_001_036_867_167_19, 0.012_656_962_210_785_355],
            ),
            (
                (-4.996_093_75, -94.996_093_75, -169.992_187_5, c64(1.125, 0.0)),
                [171_653_205_451.113_92, 3.781_288_158_078_687e-5],
            ),
        ],
    );
    // A resolved 1/z limit on the cut (Arb)
    xsref::assert_cases(
        hyp2f1_parts,
        1e-12,
        &[(
            (-0.5, -0.5, -1.999_999, c64(1.8, 0.0)),
            [-788.631_445_004_051_8, -253_948.633_625_604_27],
        )],
    );
    // The gamma coefficient of the finite sum underflows.
    xsref::assert_nan(hyp2f1_complex, &[(-443.875, -444.875, -720.75, c64(1.101, 1e-150))]);
}

#[test]
fn test_hyp2f1_c64_inverse_integer_inaccurate() {
    // The 1/z limit loses precision for a negative c (#3416), also right of 1 (#3782, #3791).
    // Arb at the binary64 inputs.
    xsref::assert_cases(
        hyp2f1_parts,
        1e-14,
        &[
            (
                (-22.2, 34.8, -40.1, c64(0.8, 0.9)),
                [-123_403_657.579_619_33, -53_864_670.534_756_504],
            ),
            (
                (-22.2, 34.8, -40.13, c64(0.8, 0.9)),
                [-78_250_890.292_824_94, -34_840_541.301_146_19],
            ),
            (
                (-21.8, -20.8, -24.6, c64(1.228, 0.102)),
                [-1.385_322_133_610_857_2e-7, 1.708_968_727_169_927_8e-7],
            ),
            ((8.6, 5.6, -25.1, c64(-1.078, -0.45)), [309.536_856_316_8, 166.376_540_060_194_12]),
            (
                (1.6, 9.6, -4.86, c64(-1.375, 0.073)),
                [0.495_029_989_743_150_54, -0.266_805_071_763_846_4],
            ),
            (
                (20.8, -32.2, -9.9, c64(1.1, 0.2)),
                [5.174_469_877_869_517e17, 2.026_480_021_894_975_7e17],
            ),
            (
                (-46.7, 29.3, -13.56, c64(1.2, 0.1)),
                [3.642_329_398_381_471e25, 1.173_229_400_948_178_6e25],
            ),
            (
                (-46.9, 43.1, -2.248, c64(1.3, 0.0)),
                [3.434_949_474_606_286_5e24, 1.116_082_739_864_472_8e24],
            ),
            (
                (-26.2, -30.2, -58.47, c64(3.2, 0.2)),
                [-7.838_483_807_609_522e-4, -2.105_529_273_247_395_3e-3],
            ),
            (
                (-41.6, -28.6, -89.71, c64(2.4, 0.5)),
                [1.157_817_282_590_730_1e-7, 4.996_507_749_619_802e-8],
            ),
            (
                (12.3, -84.7, -64.76, c64(2.7, 0.2)),
                [-1.627_044_759_622_321_4e67, 4.318_295_995_631_028e68],
            ),
            ((-48.5, -41.5, -91.1, c64(4.5, 0.0)), [-544.227_168_899_443, -577.326_408_993_607_3]),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_inverse_integer_near_pole_finite() {
    // a - b is an integer and c - a is near, but not at, an integer.
    let z = c64(-1.023_981_775_301_804_3, -1.260_979_692_347_46);
    xsref::assert_cases(
        hyp2f1_parts,
        1e-12,
        &[
            // (Arb)
            (
                (182.117_051_931_292_1, 5.117_051_931_292_097, 186.117_051_956_216_07, z),
                [-0.011_965_009_978_679_648, -0.003_908_985_103_382_528],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_inverse_integer_near_pole() {
    // a - b is an integer and c - a is near, but not at, one; the 1/z limit then returns NaN or
    // the Arb value.
    for (input, expected) in [
        (
            (
                213.248_643_689_586_17,
                50.248_643_689_586_16,
                222.248_643_689_351_44,
                c64(-1.014_210_024_115_557_6, 1.417_701_621_453_768_5),
            ),
            [3.580_075_139_787_867e-20, -8.579_730_464_408_666e-20],
        ),
        (
            (
                210.058_542_894_719_72,
                55.058_542_894_719_71,
                214.058_542_854_443_97,
                c64(1.059_923_483_788_382_9, -1.086_705_256_220_733_8),
            ),
            [0.025_883_630_091_518_207, -0.007_377_722_523_533_524],
        ),
        (
            (
                110.448_769_834_638,
                28.448_769_834_637_993,
                121.448_770_434_331,
                c64(-1.802_743_511_750_525, -1.473_247_426_501_849_4),
            ),
            [3.541_814_800_979_363e-14, -3.033_825_256_149_333e-14],
        ),
        // c - a is near an integer n <= -(a - b), so c - b is near a nonpositive integer
        (
            (
                178.449_300_109_515_06,
                176.449_300_109_515_06,
                175.449_300_192_224_1,
                c64(-1.123_462_620_781_516_8, 0.824_429_874_795_003_3),
            ),
            [-5.978_774_002_353_658e-65, -3.244_285_227_156_398e-65],
        ),
        (
            (
                247.103_984_255_248_35,
                246.103_984_255_248_35,
                246.103_984_381_637_62,
                c64(-2.658_437_583_695_264_3, -1.004_342_886_331_419_2),
            ),
            [-7.883_928_684_646_676e-144, 1.866_159_358_170_052_6e-144],
        ),
        (
            (
                201.725_688_186_419_2,
                199.725_688_186_419_2,
                197.725_599_341_734_78,
                c64(-1.386_221_925_675_614_8, -0.425_968_582_551_380_37),
            ),
            [-5.292_733_815_719_545e-80, 4.313_592_264_275_858_7e-79],
        ),
    ] {
        let actual = hyp2f1_complex(input);
        if !actual.is_nan() {
            xsref::assert_close([actual.re, actual.im], expected, 1e-12, input);
        }
    }
}

#[test]
fn test_hyp2f1_c64_inverse_near_integer_cancelling() {
    // a - b is near an integer, but the paired 1/z series cancel more than the unpaired ones.
    // Arb at the binary64 inputs, compared componentwise.
    xsref::assert_cases(
        hyp2f1_parts,
        4e-15,
        &[(
            (75.25 + 2.0_f64.powi(-14), -4.75, 5.0, c64(-1.25, 0.125)),
            [422_907.130_552_140_6, -197_134.634_126_622_1],
        )],
    );
}

#[test]
fn test_hyp2f1_c64_inverse_near_integer_unpaired() {
    // a - b is near an integer, but pairing the 1/z series gains little, loses a tiny a or b, or
    // crosses a pole in each of its two Gamma ratios.
    // Arb at the binary64 inputs, relative to the norm.
    for (input, expected, rtol) in [
        (
            (
                5.024_997_972_554_356e-7,
                -1.361_721_274_401_763_5e-6,
                -30.717_500_717_391_21,
                c64(-1.201_105_588_470_700_7, -0.669_078_036_954_691_5),
            ),
            c64(0.999_999_999_999_972_9, -1.555_693_488_344_063e-14),
            9e-15,
        ),
        (
            (
                2.889_925_064_146_597e-10,
                5.492_583_293_852_574e-13,
                -108.719_964_352_302_91,
                c64(-0.193_675_008_963_609_06, -3.649_948_169_840_155_5),
            ),
            c64(1.0, 5.377_948_821_171_109_6e-24),
            9e-14,
        ),
        (
            (
                1.333_146_694_014_018_5e-10,
                1.376_623_639_782_201_2e-10,
                -225.100_664_606_829_72,
                c64(-0.930_006_774_382_229_3, -3.541_234_746_238_994_4),
            ),
            c64(1.0, 2.898_743_782_923_748e-22),
            1.9e-11,
        ),
        (
            (
                9.294_168_821_359_962,
                4.294_168_821_359_3,
                11.1875,
                c64(0.667_471_980_816_785, 1.352_831_044_772_488),
            ),
            c64(0.082_811_595_041_503_58, -0.395_157_581_779_192_1),
            9e-14,
        ),
        (
            (
                9.193_099_974_568_938,
                37.193_099_985_524_036,
                44.8125,
                c64(-2.848_635_621_977_817_5, 1.422_743_258_795_358_8),
            ),
            c64(-9.501_738_164_549_64e-6, 7.011_859_829_330_347e-7),
            9e-14,
        ),
        (
            (
                -5.999_999_999_999_815,
                -5.999_999_998_420_666,
                0.163_827_140_645_315_34,
                c64(-4.219_983_348_289_068, 0.0),
            ),
            c64(-2_937.138_296_482_582, 0.0),
            9e-14,
        ),
        (
            (-14.999_999_999, -15.000_000_001, -99.999_999_999_999_99, c64(65_536.0, 1.0)),
            c64(-6.838_913_268_094_377e54, -5.579_585_599_101_494e49),
            9e-10,
        ),
    ] {
        xsref::assert_close(hyp2f1_complex(input), expected, rtol, input);
        xsref::assert_close(hyp2f1_conj(input), expected, rtol, input);
    }
}

#[test]
fn test_hyp2f1_c64_binomial() {
    // F(a, b; a; z) = F(b, a; a; z) = (1 - z)^(-b) (DLMF 15.4.6), Arb references, also at conj(z).
    let cases = [
        // Pearson, Olver and Porter case 13 continued off the real axis.
        (
            (500.0, -500.0, 500.0, c64(0.75, 0.01)),
            [5.814_852_388_330_934e-302, -1.264_531_485_912_276_4e-301],
        ),
        // A large degree with a representable power.
        (
            (2.5, -5e5, 2.5, c64(1e-3, 1e-3)),
            [-3.927_742_331_616_963e-218, 5.946_959_811_064_571e-218],
        ),
        (
            (2.5, 5e5, 2.5, c64(1e-3, 1e-3)),
            [-7.732_767_069_881_334e216, -1.170_811_400_298_151_8e217],
        ),
        // Outside the unit disk, for equal and nonintegral parameters.
        ((2.5, 2.5, 2.5, c64(0.83, -1.11)), [-0.687_674_549_201_301_9, 0.295_186_369_637_935_7]),
        ((0.5, 0.5, 0.5, c64(0.39, 1.12)), [0.761_295_329_201_635_7, 0.452_252_310_326_859_64]),
        (
            (300.0, 299.0, 300.0, c64(-2.18, 2.83)),
            [-6.230_327_053_389_383e-189, -4.947_746_322_762_214e-189],
        ),
        (
            (1.5, 2.25, 1.5, c64(1e10, -1e10)),
            [8.055_272_254_422_263e-24, 1.205_556_687_874_377_5e-23],
        ),
        // Exact rational reference from (2 - i)^(-10).
        ((10.0, 10.0, 10.0, c64(-1.0, 1.0)), [-2.426_88e-5, -3.190_784e-4]),
        // Integer exponents beyond 2^52, for a tiny z and on the unit circle around z = 1.
        ((2.5, 1e17, 2.5, c64(1e-18, 1e-18)), [1.099_649_666_829_409_1, 0.110_332_988_730_203_72]),
        (
            (2.5, 1e300, 2.5, c64(1e-300, 1e-300)),
            [1.468_693_939_915_885_1, 2.287_355_287_178_842_7],
        ),
        (
            (2.5, 1e17, 2.5, c64(0.5, 0.866_025_403_784_438_6)),
            [-8.406_158_824_930_644, 76.657_099_442_722_17],
        ),
        (
            (1.5, -9_007_199_254_740_992.0, 1.5, c64(1.000_000_000_000_1, 1.0)),
            [0.066_246_702_206_136_83, -0.997_803_274_466_835_7],
        ),
        // At a pole of c, where b terminates the series first.
        ((-5.0, -2.0, -5.0, c64(0.3, 0.2)), [0.45, -0.28]),
        // On the cut, and next to it for a tiny ordinate.
        ((1.5, 0.25, 1.5, c64(3.0, 0.0)), [0.594_603_557_501_360_5, 0.594_603_557_501_360_5]),
        ((1.5, 0.25, 1.5, c64(3.0, 1e-300)), [0.594_603_557_501_360_5, 0.594_603_557_501_360_5]),
        // Next to the cut, the real part of a half-integer power.
        (
            (2.5, -1000.5, 2.5, c64(3.0, 2.0_f64.powi(-1000))),
            [707.460_334_577_140_8, -1.515_342_004_482_324_3e301],
        ),
        // The power amplifies the smallest subnormal ordinate to a normal component.
        (
            (1.0, -512.0, 1.0, c64(-0.5, DENORM_MIN)),
            [1.441_201_271_173_911e90, -2.430_457_299_045_594e-231],
        ),
    ];
    xsref::assert_cases(hyp2f1_parts, 3e-15, &cases);
    xsref::assert_cases(swapped(hyp2f1_parts), 3e-15, &cases);
    xsref::assert_cases(hyp2f1_conj_parts, 3e-15, &cases);
    xsref::assert_cases(swapped(hyp2f1_conj_parts), 3e-15, &cases);
    // An even integer power of a negative 1 - z, whose zero imaginary part has either sign.
    let input = (1.5, -9_007_199_254_740_992.0, 1.5, c64(2.000_000_000_000_01, 0.0));
    for value in [
        hyp2f1_complex(input),
        swapped(hyp2f1_complex)(input),
        hyp2f1_conj(input),
        swapped(hyp2f1_conj)(input),
    ] {
        xsref::assert_close(value.re, 9.017_628_405_030_062e39, 3e-15, input);
        assert_eq!(value.im, 0.0, "{input:?}");
    }
}

#[test]
fn test_hyp2f1_c64_binomial_exact() {
    let z = c64(1.0 + f64::EPSILON, 2.0_f64.powi(1023));
    xsref::assert_cases(
        hyp2f1_complex,
        0.0,
        &[
            // Exact powers on and next to the line Re z = 1.
            ((10.0, 10.0, 10.0, c64(1.0, -1.0)), c64(-1.0, 0.0)),
            ((10.0, 10.0, 10.0, c64(1.0, -10.0)), c64(-1e-10, 0.0)),
            ((10.0, 10.0, 10.0, c64(1.0, 1.0)), c64(-1.0, 0.0)),
            ((10.0, 10.0, 10.0, c64(1.0, 10.0)), c64(-1e-10, 0.0)),
            // A half-integer power further from the cut.
            ((2.5, -0.5, 2.5, c64(2.0, -(2.0_f64.powi(-100)))), c64(2.0_f64.powi(-101), 1.0)),
            ((2.5, -0.5, 2.5, c64(2.0, 2.0_f64.powi(-100))), c64(2.0_f64.powi(-101), -1.0)),
            // A component of 1 - z below the rounding of the other one reaches the power.
            ((2.5, -1.0, 2.5, z), c64(-f64::EPSILON, -z.im)),
            ((2.5, -2.0, 2.5, z), c64(f64::NEG_INFINITY, 2.0 * f64::EPSILON * z.im)),
        ],
    );
    // The imaginary part of an exact power next to the line Re z = 1.
    xsref::assert_cases(
        |input| hyp2f1_complex(input).im,
        0.0,
        &[
            ((10.0, 10.0, 10.0, c64(1.0 + f64::EPSILON, -1.0)), 10.0 * f64::EPSILON),
            ((10.0, 10.0, 10.0, c64(1.0 + f64::EPSILON, 1.0)), -10.0 * f64::EPSILON),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_binomial_overflow() {
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    for (b, z, expected) in [
        (-3000.0, c64(3.0, 1.0), c64(-inf, inf)),
        (3000.0, c64(3.0, 1.0), c64(0.0, 0.0)),
        // A power that is linear in an ordinate below its own reciprocal.
        (-(2.0_f64.powi(564)), c64(-(2.0_f64.powi(1000)), 2.0_f64.powi(-1000)), c64(inf, -inf)),
        // Beyond the accepted error, only a real power or an underflow is certain.
        (1e300, c64(0.5, 0.0), c64(inf, 0.0)),
        (-1e300, c64(0.3, 0.2), c64(0.0, 0.0)),
        (1e300, c64(0.3, 0.2), c64(nan, nan)),
        (1e300, c64(0.0, 1e-290), c64(nan, nan)),
        // An infinite parameter does not cancel.
        (inf, c64(3.0, 0.0), c64(nan, nan)),
    ] {
        for (z, expected) in [(z, expected), (z.conj(), expected.conj())] {
            let actual = xsf::hyp2f1(2.5, b, 2.5, z);
            let same = actual == expected || actual.is_nan() && expected.is_nan();
            assert!(same, "b = {b}, z = {z}: {actual}");
        }
    }
}

#[test]
fn test_hyp2f1_c64_infinite_c() {
    // unlike in xsf: these were NaN (the limit 1, DLMF 15.12.2)
    let (a, b) = (1.567_132_625_001_231_5e-16, 1.284_758_354_935_429_4e-168);
    for (a, b, z) in [
        (a, b, c64(277_030_705.063_883_84, 1.0)),
        (0.5, 0.75, c64(0.95, 0.1)),
        (0.5, 0.75, c64(-300.0, 5.0)),
        (0.5, 0.75, c64(2.0, 0.0)),
        (0.5, 0.75, c64(2.0, -0.0)),
    ] {
        assert_eq!(xsf::hyp2f1(a, b, f64::INFINITY, z), c64(1.0, 0.0), "{a}, {b}, {z}");
    }
}

#[test]
fn test_hyp2f1_c64_inverse_near_integer_index() {
    // Arb references at the exact binary64 arguments.
    let cases = [
        (
            (1.0, 2.0, 3.0_f64.next_down(), c64(0.85, 0.71)),
            [0.893_382_297_136_081_9, 1.038_774_367_667_433_7],
        ),
        (
            (1.5, 2.5, 3.5_f64.next_up(), c64(1.25, 0.5)),
            [-1.037_930_983_193_957, 2.216_972_649_752_144_3],
        ),
    ];
    xsref::assert_cases(hyp2f1_parts, 2e-14, &cases);
    xsref::assert_cases(swapped(hyp2f1_parts), 2e-14, &cases);
    xsref::assert_cases(hyp2f1_conj_parts, 2e-14, &cases);
    xsref::assert_cases(swapped(hyp2f1_conj_parts), 2e-14, &cases);

    // No phase may be added on the negative real axis, and the small one just above it is kept.
    let c = 6.5_f64.next_down();
    assert_eq!(xsf::hyp2f1(3.5, 2.5, c, c64(-1.2, 0.0)).im, 0.0);
    xsref::assert_cases(
        hyp2f1_parts,
        1e-11,
        &[(
            (3.5, 2.5, c, c64(-1.2, 1e-30)),
            [0.312_448_405_332_954_3, 2.275_890_463_150_229_3e-31],
        )],
    );
}

#[test]
fn test_hyp2f1_c64_inverse_near_integer_c_minus_a() {
    // a - b at or within an ulp of an integer, and c - a close to an integer.
    // Arb references at the exact binary64 arguments.
    let cases = [
        (
            (0.5, -0.499_999_999_999_999_94, 0.499_999_999_999_999_94, c64(-2.0, 0.0)),
            c64(1.732_050_807_568_877_2, 0.0),
        ),
        (
            (
                2.152_796_829_691_755_4e-10,
                -0.999_999_999_784_720_2,
                2.152_796_829_690_828_4e-10,
                c64(1.321_685_274_458_378_5, -0.023_711_884_501_149_47),
            ),
            c64(-0.321_685_274_521_643_4, 0.023_711_884_719_402_66),
        ),
        (
            (2.75, 0.75, 1.75_f64.next_up(), c64(-2.0, 0.5)),
            c64(0.304_865_472_105_141_5, 0.048_091_901_933_671),
        ),
        (
            (3.75, -0.25, 4.75_f64.next_up(), c64(-2.0, 0.5)),
            c64(1.267_677_530_937_559_2, -0.047_682_872_820_897_51),
        ),
        (
            (0.75, -31.25, 3.75_f64.next_up(), c64(1.3, -1e-20)),
            c64(0.130_000_381_251_430_4, 6.759_950_303_208_839e-22),
        ),
        (
            (-0.75, -1.75, (-0.75_f64).next_up(), c64(1.3, -1e-20)),
            c64(0.085_989_851_298_392_26, -0.085_989_851_298_392_98),
        ),
    ];
    xsref::assert_cases(hyp2f1_complex, 1e-14, &cases);
    xsref::assert_cases(swapped(hyp2f1_complex), 1e-14, &cases);
}

#[test]
fn test_hyp2f1_c64_inverse_near_integer_c_minus_b() {
    // a - b a few ulps off an integer, and c - b an integer or close to one (#2408).
    // Arb at the binary64 inputs, relative to the norm.
    let cases = [
        (
            (
                2.647_768_371_308_627_5,
                5.647_768_371_308_625,
                6.647_768_371_308_625,
                c64(0.906_413_185_721_517_1, 0.639_373_329_776_489_1),
            ),
            c64(-3.177_249_389_437_122_3, 0.147_230_242_990_553_62),
        ),
        (
            (
                4.999_999_995_243_706,
                -4.756_295_372_180_719_5e-9,
                7.999_999_995_243_705,
                c64(-1.106_803_320_725_049, 0.808_325_165_937_730_6),
            ),
            c64(1.000_000_002_674_220_6, -1.355_099_589_656_194_8e-9),
        ),
        (
            (
                4.450_121_311_954_057,
                1.450_121_311_954_054_8,
                6.450_121_311_954_056,
                c64(1.376_522_893_313_343_8, 1.283_799_978_708_977),
            ),
            c64(-0.456_295_124_945_590_8, 0.954_520_511_153_198_4),
        ),
    ];
    xsref::assert_cases(hyp2f1_complex, 9e-15, &cases);
    xsref::assert_cases(hyp2f1_conj, 9e-15, &cases);
}

#[test]
fn test_hyp2f1_c64_triangle_map() {
    // Schwarz–Christoffel maps for thin triangles. Arb references at the binary64 inputs.
    let cases = [
        (
            (0.5, 1.0 - 0.01 / 180.0, 1.5, c64(1.001, 0.001)),
            [3.972_049_553_641_628, 1.175_344_862_076_758_1],
        ),
        (
            (0.375, 1.0 - 0.1 / 180.0, 1.375, c64(1.05, 0.0)),
            [1.915_689_474_120_120_7, 1.154_794_618_703_662],
        ),
        (
            (0.375, 1.0 - 0.1 / 180.0, 1.375, c64(1.05, DENORM_MIN)),
            [1.915_689_474_120_120_7, 1.154_794_618_703_662],
        ),
        (
            (0.5, 1.0 - 1e-7, 1.5, c64(0.875, 0.484_122_918_275_927_2)),
            [1.195_306_715_757_189_3, 0.502_528_800_257_228_6],
        ),
        (
            (0.125, 1.0 - 1.0 / 64.0, 1.125, c64(0.9001, 0.001)),
            [1.262_194_663_684_517_4, 0.001_165_653_720_072_697_2],
        ),
        // c = a + 1 with 1 - b > 1/64 falls back to the general 1 - z series
        // (jorenham/xsf-rust#3701).
        ((0.5, 0.5, 1.5, c64(0.95, 0.1)), [1.324_992_232_205_948_4, 0.117_021_816_529_269_98]),
    ];
    xsref::assert_cases(hyp2f1_parts, 3e-15, &cases);
    xsref::assert_cases(swapped(hyp2f1_parts), 3e-15, &cases);
    xsref::assert_cases(hyp2f1_conj_parts, 3e-15, &cases);
    xsref::assert_cases(swapped(hyp2f1_conj_parts), 3e-15, &cases);

    // A subnormal phase below the cut survives through the beta derivative.
    for y in [-8.3695e-320, 8.3695e-320] {
        let input =
            (0.964_843_75, 1.0 - f64::EPSILON, 1.964_843_75, c64(0.999_999_971_191_316_1, y));
        let expected = 2.803_053_809_78e-312_f64.copysign(y);
        xsref::assert_close_atol(hyp2f1_complex(input).im, expected, 0.0, 2.0 * DENORM_MIN, input);
    }
}

#[test]
fn test_hyp2f1_c64_near_negative_integer_upper_and_integer_balance() {
    // Arb at the exact binary64 inputs, with 2000 bits.
    let c = 1.0 - 3.6e-15;
    let h = 2e-12;
    let (cut_a, cut_c) = (-7.0 - 1.4e-14, 0.3 + 5.6e-15);
    let (cut_re, cut_im) = (-3.725_280_998_440_896e-9, 1.663_145_302_359_262e-22);
    let cases = [
        (
            (-4.0 - 2e-15, 2.0, c, c64(0.7, 0.6)),
            [0.904_500_000_000_011_2, 0.756_000_000_000_000_3],
        ),
        (
            (-3.0 + 1e-15, 1.0, 1.0 + 3e-14, c64(0.9, 0.4)),
            [-0.046_999_999_999_990_515, 0.051_999_999_999_988_75],
        ),
        // Subtracting the upper parameters in reverse order rounds the balance to 1.
        (
            (-18.0 - h, 0.1, -16.9 - h, c64(1.04, 0.2)),
            [5.464_124_202_688_048, 2.171_701_175_684_294],
        ),
        ((cut_a, 0.3, cut_c, c64(1.0625, -1e-25)), [cut_re, -cut_im]),
        ((cut_a, 0.3, cut_c, c64(1.0625, 1e-25)), [cut_re, cut_im]),
        // Nearby controls, including the terminating polynomial.
        ((-4.0, 2.0, c, c64(0.7, 0.6)), [0.904_500_000_000_009_9, 0.756_000_000_000_002_3]),
    ];
    xsref::assert_cases(hyp2f1_parts, 3e-15, &cases);
    for (input, _) in cases {
        assert_eq!(hyp2f1_complex(input), swapped(hyp2f1_complex)(input), "{input:?}");
    }
}

#[test]
fn test_hyp2f1_c64_upper_pole_and_integer_balance() {
    // Arb at the binary64 inputs. The negative balance loses the upper pole offset;
    // the positive balance selects the integer limit in only one subtraction order.
    let a = -18.0 - 1e-9;
    let cases = [
        (
            (1e-12, 3.0, 1.0 + 1e-12, c64(0.94, 0.01)),
            [1.000_000_000_145_346_4, 4.669_546_277_529_453e-11],
        ),
        (
            (a, 0.1, (a + 1.0) + 0.1, c64(0.95, 0.2)),
            [1.870_975_192_561_493, 0.892_347_506_734_104],
        ),
    ];
    xsref::assert_cases(hyp2f1_parts, 1e-14, &cases);
    xsref::assert_cases(swapped(hyp2f1_parts), 1e-14, &cases);

    // The swapped limit loses all digits near -120. Only accept a resolved value.
    let a = -120.0 + 1e-10;
    let value = xsf::hyp2f1(a, 0.1, a + 1.1, c64(0.63, 0.77));
    let expected = c64(-0.363_664_704_591_868_3, 0.850_344_211_755_653_3);
    assert!(value.is_nan() || (value - expected).norm() < 1e-10 * expected.norm());

    // The Gauss check of the swapped retry overflows (Arb, jorenham/xsf-rust#3701).
    let input = (700.0, 0.68, 100.68, c64(0.9, 0.2));
    let expected = c64(3.110_599_388_698_017_4e268, 6.749_879_700_139_924e269);
    xsref::assert_close(hyp2f1_complex(input), expected, 4e-15, input);
}

#[test]
fn test_hyp2f1_c64_rounded_integer_balance() {
    let cases = [
        // Arb at binary64 inputs. Cancellation in the finite sum for either sign of the balance.
        ((40.5, -45.25, -84.75, c64(0.7, 0.6)), [1_133_273_626_654.579_3, -1_196_144_191_659.402]),
        (
            (37.5, -28.25, -54.75, c64(0.71, 0.63)),
            [4_043_497_238_676.156_7, 3_725_747_503_100.822_3],
        ),
        ((31.0, -23.3, -47.3, c64(0.7, 0.6)), [-60_146_015_933.240_91, -147_008_939_958.665_2]),
        (
            (2.75, 3.15, -74.1, c64(0.7, 0.6)),
            [7.124_681_001_135_017e20, 3.414_843_734_398_796_4e20],
        ),
        (
            (-60.25, -51.5, 8.25, c64(0.7, 0.6)),
            [4.162_097_120_149_462e23, -4.288_949_245_933_305e23],
        ),
        (
            (-32.7, -138.7, -294.4, c64(0.94, 1e-20)),
            [-8.250_777_124_860_556e17, -19.795_695_278_214_57],
        ),
        (
            (8.000_000_000_000_002, 8.0, 16.0, c64(1.0001, 1e-6)),
            [205_297.257_891_107_5, 160_165.783_236_770_77],
        ),
        (
            (32.0, 31.999_999_999_999_996, 64.0, c64(1.0, DENORM_MIN)),
            [2.159_228_790_004_916_6e22, 4.605_886_830_369_123e19],
        ),
        // Upper parameters of opposite signs, where both sums can cancel.
        ((21.6, -42.7, -117.1, c64(0.7, -0.6)), [476.075_264_260_383_1, 469.189_463_446_310_1]),
        ((-32.1, 59.2, -63.9, c64(0.6, -0.7)), [-188_362_139_556_608.84, 834_144_895_655_341.8]),
        ((-26.9, 51.6, -41.3, c64(0.6, -0.7)), [51_423_639_623.659_89, 19_126_097_380.253_66]),
        ((37.4, -29.3, -44.9, c64(0.7, 0.7)), [-4_702_933_140.112_8, 1_726_603_221.510_319_5]),
        // Inside the unit disk, and with a rounded balance of -2.
        (
            (23.9, 13.35, 37.25, c64(0.99949, 0.0011)),
            [20_550_478_649.543_236, 24_851_828_396.636_16],
        ),
        (
            (23.9, 13.35, 35.25, c64(0.99949, 0.0011)),
            [-15_283_485_606_553.012, 11_862_031_344_500.123],
        ),
        // Outside it, two ulps from a balance of 5.
        (
            (-4.3, 3.44, 4.140_000_000_000_001, c64(1.02, 0.05)),
            [0.009_737_815_581_243_74, -0.001_776_337_350_623_636],
        ),
        // A balance of 1e-13, beyond the rounding of a + b.
        (
            (1.3, 2.1, 3.400_000_000_000_1, c64(0.95, 0.1)),
            [3.785_068_120_859_939_3, 2.306_708_495_240_381_6],
        ),
        // Gamma functions that overflow or underflow, also for an exact balance.
        (
            (100.3, 80.4, 180.7, c64(0.999_999, 1e-7)),
            [8.216_080_747_133_156e54, 2.119_177_392_195_293_8e53],
        ),
        (
            (150.5, 60.25, 210.75, c64(0.9999, 1e-5)),
            [4.019_727_082_272_486e54, 4.690_374_590_829_056e53],
        ),
        (
            (181.719, -17.3476, 162.3714, c64(0.998, 0.004)),
            [3.770_952_191_815_918e-22, -9.784_596_732_535_692e-23],
        ),
        // A rising factorial that overflows in one order of a and b.
        (
            (-169.25, 173.5, 170.25, c64(1.0001, 1e-40)),
            [1.879_389_312_714_306e-110, -3.344_377_011_037_522e-148],
        ),
        // The Maclaurin series is closer than the limit.
        (
            (
                -0.515_978_988_132_843_6,
                13.328_394_588_502_42,
                11.812_415_600_390_873,
                c64(0.952_516_937_091_452_1, 0.197_088_629_712_879_52),
            ),
            [0.251_208_055_225_539_1, -0.388_357_387_394_512_25],
        ),
    ];
    xsref::assert_cases(hyp2f1_parts, 3e-12, &cases);
    xsref::assert_cases(swapped(hyp2f1_parts), 3e-12, &cases);
    xsref::assert_cases(hyp2f1_conj_parts, 3e-12, &cases);
    xsref::assert_cases(swapped(hyp2f1_conj_parts), 3e-12, &cases);
    xsref::assert_cases(
        |input| hyp2f1_complex(input).re,
        3e-12,
        &[
            // The limit cancels eight digits, more than a balance of 1e-7 leaves.
            ((40.0, 60.0, 112.000_000_1, c64(0.97, 0.0)), 3.906_774_039_774_269e17),
            // A term of the limit series vanishes before the series has converged.
            ((8.0, 8.0, 16.000_000_1, c64(0.967_797_599_699_437_9, 0.0)), 6_343.004_188_994_46),
            // The same, at an exact balance where the gamma ratio overflows.
            ((2.0, 170.0, 172.0, c64(0.989_486_905_267_847_8, 0.0)), 2_842.713_082_597_145_3),
        ],
    );
    // A pole in the denominator of a limit gamma ratio (Arb, jorenham/xsf-rust#3701).
    let input = (4.0, -15.1, -19.1, c64(1.08, -0.2));
    let expected = c64(3_568.434_653_275_777_2, 7_171.286_110_607_168);
    xsref::assert_close(hyp2f1_complex(input), expected, 3e-15, input);
}

#[test]
fn test_hyp2f1_c64_near_zero_balance() {
    // Balances from 1e-15 to 1e-3, where the two 1 - z series cancel, also near negative
    // integers a and b.
    let cases = [
        (
            (
                35.906_427_470_934_794,
                35.918_109_483_734_87,
                71.824_536_954_569_67,
                c64(0.977_438_975_071_172, -0.005_209_794_246_290_756),
            ),
            [1.083_548_523_330_061_6e17, -2.213_056_030_691_095e17],
        ),
        (
            (
                13.979_526_584_792_934,
                31.593_534_152_054_417,
                45.573_060_736_847_346,
                c64(0.947_394_922_390_871_2, -0.185_303_445_597_178_76),
            ),
            [-394_690.911_800_178_9, -2_700_337.709_037_638_7],
        ),
        (
            (
                19.751_104_662_473_47,
                32.354_129_416_194_446,
                52.105_244_078_667_92,
                c64(0.999_809_355_316_824_6, -8.586_293_610_241_832e-5),
            ),
            [1.848_063_021_882_126_2e15, -4.442_273_256_723_710_6e14],
        ),
        (
            (
                1.849_560_119_568_044,
                2.709_219_916_618_709_4,
                4.558_680_036_186_754,
                c64(1.009_122_957_134_769_3, 0.434_559_770_297_138_1),
            ),
            [0.366_264_253_368_914_9, 3.030_751_344_512_619_7],
        ),
        (
            (
                -19.273_999_226_725_604,
                -13.346_483_832_781_338,
                -32.619_483_059_506_94,
                c64(0.998_137_980_533_285_1, 0.000_140_539_004_778_811_05),
            ),
            [2.629_387_207_616_451_7e-9, -9.556_512_838_089_924e-11],
        ),
        (
            (8.000_000_000_001, 8.0, 16.0, c64(1.0001, 1e-6)),
            [205_297.257_891_800_95, 160_165.783_237_828_03],
        ),
        (
            (
                -31.999_999_978_277_355,
                -30.264_032_172_974_95,
                -62.264_032_151_236_54,
                c64(0.952_624_109_802_563, 0.127_226_516_469_02),
            ),
            [-5.802_408_139_152_598_5e-12, 2.360_913_625_077_687_5e-12],
        ),
        (
            (
                -32.999_999_998_376_8,
                -25.836_224_093_355_025,
                -58.836_224_091_731_815,
                c64(1.042_184_402_821_436_2, 0.293_670_970_687_779_53),
            ),
            [-5.307_870_591_538_909e-10, 1.983_824_573_521_540_5e-9],
        ),
    ];
    xsref::assert_cases(hyp2f1_parts, 3e-12, &cases);
    xsref::assert_cases(swapped(hyp2f1_parts), 3e-12, &cases);
    xsref::assert_cases(hyp2f1_conj_parts, 3e-12, &cases);
    xsref::assert_cases(swapped(hyp2f1_conj_parts), 3e-12, &cases);
}

#[test]
fn test_hyp2f1_c64_near_zero_balance_negative_c() {
    // Negative a and b, with c near a negative integer, where the 1 - z series cancel less than
    // the Maclaurin and 1/z series, but still lose some digits.
    for (input, expected, rtol) in [
        (
            (
                -31.75,
                -34.25,
                -65.999_999_693_934_81,
                c64(1.111_527_917_750_359_4, -0.071_614_529_258_482_75),
            ),
            [-8.218_492_782_914_247e-16, 5.182_703_601_267_862e-16],
            3e-6,
        ),
        (
            (
                -79.883_757_861_129_3,
                -25.116_340_954_345_39,
                -105.000_098_815_500_5,
                c64(0.975_999_044_618_518_4, -0.050_499_958_477_150_91),
            ),
            [-1.407_582_488_324_221_5e-18, 7.984_825_915_304_145e-19],
            2e-12,
        ),
        (
            (
                -71.227_971_733_996_21,
                -91.772_634_571_667_96,
                -163.000_606_296_790_98,
                c64(0.850_523_800_721_516_7, -0.046_410_898_515_068),
            ),
            [4.813_639_943_325_936e-26, 2.979_389_289_495_024e-26],
            5e-11,
        ),
        (
            (
                -74.25,
                -13.75,
                -88.000_000_000_001_14,
                c64(1.151_487_500_192_246, -0.011_937_689_339_899_776),
            ),
            [0.001_257_727_832_269_475, 0.000_216_018_873_573_971_47],
            1.5e-9,
        ),
    ] {
        // The rtols are the measured error with a margin for platform libm differences.
        // Also F(a, b; c; z) = F(b, a; c; z) and F(conj z) = conj F(z) for real parameters.
        xsref::assert_close(hyp2f1_parts(input), expected, rtol, input);
        xsref::assert_close(swapped(hyp2f1_parts)(input), expected, rtol, input);
        xsref::assert_close(hyp2f1_conj_parts(input), expected, rtol, input);
    }
    // The Maclaurin series, which is closer than the 1 - z series here.
    let input = (
        -12.004_498_129_149_503,
        -47.991_834_156_029_31,
        -59.999_999_621_167_88,
        c64(0.498_707_522_594_598_5, -7.473_799_592_329_046e-11),
    );
    let expected = [0.001_971_747_020_860_578_7, 2.469_384_030_490_331_8e-12];
    xsref::assert_close(hyp2f1_parts(input), expected, 2e-13, input);
    // NaN or the Arb value, not the 1 - z series, which are off by 1e31 (a known limitation).
    let actual = xsf::hyp2f1(369.125, -629.125_09, -259.999_999_999_9, c64(0.98, 0.08));
    let expected = c64(-1.233_741_701_722_953_4e269, -1.291_405_834_001_087_4e268);
    assert!(actual.is_nan() || (actual - expected).norm() <= 1e-9 * expected.norm());
}

#[test]
fn test_hyp2f1_c64_near_zero_balance_edges() {
    for (input, expected, rtol) in [
        // A vanishing term at a balance of 1/8.
        ((4.375, 4.375, 8.875, c64(0.904_973_484_375_869_2, 0.0)), 43.253_829_995_862_97, 1e-13),
        // Near a negative integer a, beyond the direct gamma ratio, at a balance of 1e-14.
        (
            (-98.999_999_99, -1.5, -100.499_999_989_999_99, c64(0.95, 0.0)),
            0.016_051_788_054_881_427,
            1e-14,
        ),
        // The Maclaurin series replaces the paired sum, at a balance of 2^-49.
        ((6.0, 6.0, 12_f64.next_up(), c64(0.95, 0.0)), 459.334_127_269_937_5, 3e-14),
    ] {
        xsref::assert_close(hyp2f1_complex(input).re, expected, rtol, input);
    }
    // Near a negative integer a, beyond the direct gamma ratio, at a balance of 1/8.
    let input = (-100.999_999_999_999_99, -0.5, -101.374_999_999_999_99, c64(1.0, 1e-6));
    let actual = hyp2f1_complex(input);
    xsref::assert_close(actual.re, 0.080_922_750_731_539_07, 1e-13, input);
    xsref::assert_close(actual.im, -4.670_398_751_111_399e-6, 1e-10, input);
    for (input, expected, rtol) in [
        // An overflowing gamma ratio, at a balance of 2^-43.
        (
            (500.0, 500.0, 1000_f64.next_up(), c64(1.0, 1e-8)),
            [3.272_480_137_841_555e302, 1.049_871_344_510_691_8e302],
            3e-12,
        ),
        // A subnormal imaginary part of z.
        (
            (20.0, 20.0, 40.000_000_000_000_01, c64(0.999, 1e-313)),
            [855_282_174_438.874_3, 6.987_929_090_888_118e-299],
            1e-13,
        ),
        // A small imaginary part, which the rotation of the paired sum cancels.
        (
            (1.5, 2.5, 4.125, c64(1.0, 1e-100)),
            [40.577_947_190_182_54, 3.211_635_692_333_511_7e-12],
            1e-14,
        ),
        // A log ratio of NaN, at a balance of 1/8.
        (
            (-0.0625, 1.5, 1.5625, c64(0.99, 0.001)),
            [0.778_651_057_800_017_5, -0.003_664_795_346_346_866_8],
            1e-14,
        ),
        // An exact zero balance, without the logarithmic retry (jorenham/xsf-rust#3701).
        (
            (-72.5, -72.25, -144.75, c64(0.9375, 0.375)),
            [6.560_731_682_670_571e-18, -3.799_943_834_168_397e-18],
            2e-13,
        ),
    ] {
        xsref::assert_close(hyp2f1_parts(input), expected, rtol, input);
    }
    // No hang: a far below the term limit returns, but as NaN (a known limitation).
    let actual = xsf::hyp2f1(-16_777_216.5, 16_777_217.5, 1.0 + 2_f64.powi(-26), c64(0.95, 0.0));
    assert!(actual.is_nan());
    // An underflowing gamma ratio of -5.1e-257 - 7.2e-257i returns NaN (a known limitation).
    let actual = xsf::hyp2f1(-600.25, -600.25, -1_200.499_999, c64(0.95, 0.001));
    assert!(actual.is_nan());
}

#[test]
fn test_hyp2f1_c64_large_near_zero_balance() {
    // Large a and b at a distance from 1, where the 1 - z and Maclaurin series cancel, at an
    // exact balance
    let cases = [
        (
            (
                39.358_066_203_017_785,
                37.510_684_884_703_18,
                76.868_751_087_720_97,
                c64(0.989_591_664_228_343_8, -0.268_876_794_115_152_03),
            ),
            [152_914_339_631.575_23, -213_148_183_992.845_9],
        ),
        (
            (
                26.812_186_340_530_424,
                35.466_637_734_956_11,
                62.278_824_075_486_53,
                c64(0.952_293_724_093_895_6, 0.280_160_557_509_086_25),
            ),
            [-231_308_370.703_926_53, 282_156_881.884_880_07],
        ),
    ];
    xsref::assert_cases(hyp2f1_parts, 1e-14, &cases);
    xsref::assert_cases(hyp2f1_conj_parts, 1e-14, &cases);
    // Both lips of the cut, at an exact balance.
    let (a, b, c) = (32.442_996_112_826_41, 39.907_764_779_431_275, 72.350_760_892_257_68);
    for y in [0.0, -0.0] {
        let input = (a, b, c, c64(1.055_851_490_374_344_6, y));
        let [re, im] = hyp2f1_parts(input);
        xsref::assert_close(re, -2.088_749_453_446_372e19, 1e-13, input);
        xsref::assert_close(im, 6.059_741_666_724_565e20_f64.copysign(-y), 1e-14, input);
    }
    // Small a with large b and c, where a continuation from z = 1/2 loses too much.
    let cases = [(
        (0.5, 96.25, 35.625, c64(0.925, 0.3125)),
        [1_161.620_547_299_975_7, 1_680.282_191_320_187_6],
    )];
    xsref::assert_cases(hyp2f1_parts, 1e-12, &cases);
    xsref::assert_cases(hyp2f1_conj_parts, 1e-12, &cases);
    // An integer balance close to 1, where the Maclaurin sums at 1/2 lose about 40 eps
    let (a, c) = (123.415_688_700_992_7, 245.832_377_401_985_4);
    let input = (a, a, c, c64(0.997_013_321_126_109_9, 0.000_193_262_214_104_612));
    let expected = [7.879_161_399_246_598e69, 3.898_993_388_042_795e69];
    xsref::assert_close(hyp2f1_parts(input), expected, 1e-13, input);
    // A continuation near 1 that does not beat the limit for a nearly integer balance
    let input = (
        62.377_025_825_687_795,
        13.886_599_054_008_652,
        47.263_624_879_696_45,
        c64(0.901_941_236_573_627_1, 0.278_212_790_916_568_1),
    );
    let expected = [4_795_717_777.401_794, -4_480_686_255.456_943_5];
    xsref::assert_close(hyp2f1_parts(input), expected, 5e-14, input);
}

#[test]
fn test_hyp2f1_c64_large_near_zero_balance_inverse() {
    // Large a and b outside the unit circle, where the 1/z and Maclaurin series cancel: an exact
    // balance and an integer a - b.
    let cases = [
        (
            (
                35.672_428_368_194_73,
                39.25,
                74.922_428_320_253_62,
                c64(1.122_345_052_724_406_5, -0.217_285_801_179_134_7),
            ),
            [22_818_029_254_577.574, 3_152_305_726_487.289],
        ),
        (
            (34.25, 33.25, 67.5, c64(1.120_760_142_922_645_3, 0.225_001_041_654_064_87)),
            [-646_162_001_297.730_7, -415_616_178_762.879_1],
        ),
    ];
    xsref::assert_cases(hyp2f1_parts, 1e-14, &cases);
    xsref::assert_cases(hyp2f1_conj_parts, 1e-14, &cases);
    // An integer a - b with a tiny a, and an imaginary part below the error bound
    let input = (1e-20, 150.0, 112.5, c64(1.156_055_063_705_178_3, 0.340_986_535_059_630_6));
    xsref::assert_close(hyp2f1_parts(input), [1.0, 2.447_334_736_479_153_5e-20], 1e-14, input);
    // If finite, then accurate (these give NaN, as on master, so this guards against wrong values).
    let tiny = 2.0_f64.powi(-538);
    for (input, expected) in [
        (
            (1.25, 331.25, 128.125, c64(1.0625, 0.3125)),
            [-7.248_754_802_291_216_5, -184.468_986_796_544_4],
        ),
        (
            (1e-20, 700.0, 240.125, c64(1.125, 0.125)),
            [1.887_566_949_173_823_6e116, 8.835_528_861_246_3e116],
        ),
        (
            (0.5, 0.5, 10_000.5, c64(1.125, 0.125)),
            [1.000_028_127_109_545_5, 3.125_634_892_208_265e-6],
        ),
        ((0.5, 0.5, 1e100, c64(1.125, 0.125)), [1.0, 3.125e-102]),
        // (a b underflows)
        (
            (tiny, tiny, 5e-324, c64(1.125, 0.125)),
            [1.433_216_987_849_965_9, 0.589_048_622_548_086_2],
        ),
        (
            (2.0 * tiny, 3.0 * tiny, 5e-324, c64(1.125, 0.125)),
            [3.599_301_927_099_795, 3.534_291_735_288_517_3],
        ),
        ((tiny, tiny, 5e-324, c64(1.125, 0.0)), [1.519_860_385_419_959, FRAC_PI_4]),
        ((tiny, tiny, 5e-324, c64(1.125, -0.0)), [1.519_860_385_419_959, -FRAC_PI_4]),
    ] {
        let actual = hyp2f1_parts(input);
        if actual.iter().all(|x| x.is_finite()) {
            xsref::assert_close(actual, expected, 1e-13, input);
        }
    }
    // A weak imaginary part on both lips of the cut, and just off it, keeps its sign.
    for y in [0.0_f64, -0.0, 1e-100, -1e-100] {
        let input = (0.5, 0.5, 20.5, c64(1.125, y));
        let [re, im] = hyp2f1_parts(input);
        xsref::assert_close(re, 1.014_626_580_089_177_6, 1e-11, input);
        assert_eq!(im.is_sign_negative(), y.is_sign_negative(), "{input:?}: {im}");
    }
}

#[test]
fn test_hyp2f1_c64_integer_balance_right_of_one() {
    // Arb at the exact binary64 inputs (#3782), where the 1/z series cancel: c - a - b is 3, and
    // -3.6e-15 on the cut, whose `+0.0` takes the conjugate of Arb on the real axis.
    let cases = [
        (
            (-36.7, -47.5, -81.2, c64(1.2, 0.1)),
            [-1.086_758_441_757_971e-19, 1.417_385_575_902_758_7e-19],
        ),
        (
            (-36.7, -47.5, -81.2, c64(1.5, 0.5)),
            [-1.919_637_285_406_853e-10, -2.965_879_954_558_488_6e-10],
        ),
        (
            (46.5, -75.3, -28.8, c64(1.17, 0.0)),
            [1.878_255_977_003_032_7e43, -2.585_197_568_763_845_7e43],
        ),
    ];
    // Arb at the exact binary64 inputs, with c - a - b within 6e-15 of 3, -2, 3 and 2, and an
    // integer a - b in the last two
    let near = [
        (
            (-21.8, -23.9, -42.7, c64(1.8, 0.4)),
            [6.918_698_652_570_899e-6, -2.015_713_226_034_007_5e-6],
        ),
        (
            (70.8, -71.7, -2.9, c64(1.2, 0.1)),
            [1.908_097_222_083_459e34, -4.018_812_090_679_638_4e34],
        ),
        (
            (-21.8, -86.8, -105.6, c64(1.3, 0.0)),
            [4.983_346_811_701_606e-19, 1.318_100_486_979_357_4e-18],
        ),
        ((56.1, -63.9, -5.8, c64(1.2, 0.1)), [5.080_902_838_523_197e31, 1.035_441_738_270_277e31]),
    ];
    // Arb at the exact binary64 inputs, with c - a - b within 2e-14 of 5 and -4
    let offset = [
        (
            (12.9, -32.3, -14.4, c64(1.6, 0.1)),
            [2.799_105_593_427_491_4e22, -4.486_835_515_958_652_6e22],
        ),
        (
            (18.7, -93.6, -78.9, c64(1.5, 0.0)),
            [-1.156_322_759_871_186_7e50, -3.558_795_521_716_821e50],
        ),
    ];
    for f in [hyp2f1_parts, hyp2f1_conj_parts] {
        xsref::assert_cases(f, 2e-15, &cases);
        xsref::assert_cases(swapped(f), 2e-15, &cases);
        xsref::assert_cases(f, 5e-14, &near);
        xsref::assert_cases(swapped(f), 5e-14, &near);
        xsref::assert_cases(f, 5e-15, &offset);
        xsref::assert_cases(swapped(f), 5e-15, &offset);
    }
    // Arb at the exact binary64 inputs. The logarithmic limit misses the offset from +/-1.
    let input = (-39.3, 16.5, -21.8 + 3e-12, c64(1.5, 0.8));
    let expected = c64(-2.232_536_547_291_685_6e31, 1.292_525_922_012_624e32);
    xsref::assert_close(hyp2f1_complex(input), expected, 1e-11, input);
    let input = (-47.8, 12.4, -36.4 - 1e-13, c64(1.96, -0.0));
    let expected = c64(-1.811_433_291_821_416_8e35, 1.316_083_323_153_029_4e35);
    xsref::assert_close(hyp2f1_complex(input), expected, 2e-13, input);
}

#[test]
fn test_hyp2f1_c64_large_integer_balance() {
    // Arb at the exact binary64 inputs, with a large c - a - b at or next to an integer, where the
    // logarithmic limit at z = 1 overflows or cancels, and in the last case, the 1/z series cancel
    xsref::assert_cases(
        hyp2f1_complex,
        1e-14,
        &[
            (
                (-19.5, 214.0, 24.5, c64(1.05, 0.17)),
                c64(2.339_792_796_519_799_6e66, -1.213_567_936_060_414_8e65),
            ),
            (
                (154.6, -218.2, -203.6, c64(0.5, 0.84)),
                c64(4.837_048_063_177_594e128, 1.160_145_819_870_788_9e129),
            ),
            (
                (237.1, -247.5, -107.4, c64(0.88, -0.07)),
                c64(3.341_867_190_688_072e139, -1.019_963_510_411_376_7e139),
            ),
            (
                (-22.3, -16.7, 356.0, c64(1.34, -0.65)),
                c64(3.123_641_864_556_540_7, -2.112_331_191_226_401),
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_inverse_terminating_second_upper() {
    // Arb at the exact binary64 inputs, where the 1/z series with the integer a - c + 1 terminates
    xsref::assert_cases(
        hyp2f1_complex,
        1e-14,
        &[
            (
                (-10.5, 250.0, 16.5, c64(-0.9, -0.9)),
                c64(800_767_989_203.928_8, 5_263_730_228_425.674),
            ),
            (
                (-38.5, 261.0, 12.5, c64(1.8, 0.94)),
                c64(2.500_131_623_649_533e48, -5.609_990_966_003_741_4e47),
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_large_balanced_disk() {
    // Arb at the exact binary64 inputs. Large a and b with c near a + b, inside the unit circle,
    // where the Maclaurin, Pfaff and Lopez-Temme series cancel
    let (a, b, c) = (150.25, 200.5, 350.75);
    xsref::assert_cases(
        hyp2f1_complex,
        9e-15,
        &[
            // |1 - z| < 1/2
            (
                (
                    173.181_018_908_421_66,
                    194.75,
                    367.931_018_908_421_66,
                    c64(0.834_163_223_445_199_3, -0.234_629_166_630_303_34),
                ),
                c64(-7.412_245_444_771_716e45, 1.460_333_771_293_824_5e46),
            ),
            // 1/2 < |1 - z| < 1
            ((a, b, c, c64(0.5, 0.6)), c64(67_829_572_343.769_91, 2_944_109_183_172.078)),
            ((a, b, 351.5, c64(0.5, -0.6)), c64(552_838_982_571.165_9, -2_809_216_319_572.802_2)),
            // |1 - z| > 1
            ((a, b, c, c64(0.25, 0.75)), c64(3.286_580_089_028_89, -2.452_723_090_915_516)),
            (
                (a, b, c, c64(-0.125, 0.875)),
                c64(6.820_060_640_621_524e-13, -1.359_299_351_188_647_3e-12),
            ),
            // |z| > 0.9 and |1 - z| > 0.9
            ((a, b, c, c64(0.5, 0.8)), c64(-4_653_720.084_001_497, -6_087_089.980_483_296)),
            // z / (z - 1) rounds near 1
            (
                (2.0, 1.0, 2.5, c64(-1e15, 9.99e14)),
                c64(7.507_503_749_998_12e-16, 7.499_996_246_247_988e-16),
            ),
        ],
    );
    // large a + b and |1 - z| near 1, so the continuation starts near 0
    let input = (
        2.293_017_702_656_493,
        19_300.623_616_428_114,
        5.174_393_649_592_053,
        c64(0.000_243_474_571_997_206_93, 0.000_535_538_300_541_918_2),
    );
    let expected = c64(1.099_993_544_550_123_7, 2.066_579_583_230_746_3);
    xsref::assert_close(hyp2f1_complex(input), expected, 9e-14, input);
    // (1 - z)^(-a) is subnormal or zero
    for (input, expected) in [
        (
            (1060.0, 1060.0, 2120.0, c64(-0.75, 1.0)),
            c64(-1.259_118_513_108_502_5e-168, 6.434_381_829_782_831e-169),
        ),
        (
            (1164.25, 10.0, 11.5, c64(-0.8, 0.6)),
            c64(3.032_046_757_850_353_6e-24, 4.557_849_294_707_913e-25),
        ),
        (
            (1163.25, 17.0, 20.5, c64(-0.8, 0.6)),
            c64(-1.081_784_204_781_903_6e-36, -1.374_113_847_294_581_3e-35),
        ),
    ] {
        let actual = hyp2f1_complex(input);
        // (the continuation is skipped for such a power, so the NaN of the cancelling series
        // is accepted, but not a wrong value)
        if !actual.is_nan() {
            xsref::assert_close(actual, expected, 9e-13, input);
        }
    }
}

#[test]
fn test_hyp2f1_c64_continued_mixed_signs() {
    // Arb at the exact binary64 inputs. Large a > 0 > b with c near a + b and |1 - z| < 1, where
    // the 1 - z, Maclaurin and 1/z series cancel (#2092)
    for (input, expected, rtol) in [
        (
            (630.125, -368.125_09, 262.0, c64(0.98, 0.08)),
            c64(-3.878_394_050_789_260_5e-110, -4.296_157_749_840_228_6e-110),
            4.5e-13,
        ),
        (
            (
                565.142_067_668_103_7,
                -286.142_067_667_834_57,
                279.0,
                c64(0.739_197_583_574_562_3, 0.039_036_958_265_022_39),
            ),
            c64(2.116_418_362_513_058_4e-137, -3.025_690_067_707_499_7e-138),
            // 1.8e-13 or 9.7e-13 from Arb, depending on the machine
            1.8e-12,
        ),
        (
            (
                355.320_770_280_946_53,
                -25.320_770_778_802_114,
                330.0,
                c64(1.408_039_141_118_843, 0.253_651_243_105_164_96),
            ),
            c64(-4.533_028_131_348_748e-7, 7.260_072_759_464_002e-7),
            4.5e-13,
        ),
    ] {
        xsref::assert_close(hyp2f1_complex(input), expected, rtol, input);
    }
}

#[test]
fn test_hyp2f1_c64_pfaff_mixed_signs() {
    // Arb at the exact binary64 inputs. Large a > 0 > b (or swapped) with c near a + b and
    // |1 - z| > 1, where the Pfaff transform in a > 0 and the 1/z series cancel (#2317)
    for (input, expected, rtol) in [
        (
            (
                407.565_196_789_949_2,
                -310.536_929_160_868_97,
                97.758_527_031_854_07,
                c64(-0.253_944_714_104_187_73, -0.832_135_011_981_671_8),
            ),
            c64(3.361_063_362_798_691e137, 1.316_669_825_157_503e137),
            1.8e-12,
        ),
        (
            (
                529.010_979_802_016_7,
                -361.415_381_435_589_6,
                164.942_494_546_729_28,
                c64(-0.336_051_582_086_966_95, 1.319_506_892_923_354_4),
            ),
            c64(1.295_063_807_090_659_4e195, -1.543_098_689_613_814e195),
            9e-13,
        ),
        (
            (
                452.463_144_765_343_54,
                -292.669_418_511_348_5,
                163.864_431_018_908_65,
                c64(-0.028_371_382_145_540_913, -0.272_867_467_428_270_95),
            ),
            c64(-1.756_265_071_135_583e33, 5.717_467_144_135_037e33),
            4.5e-13,
        ),
        (
            (
                -329.424_071_399_983_8,
                395.992_378_895_122,
                69.681_289_154_487_39,
                c64(0.105_837_393_061_825_94, -0.788_157_688_173_956_9),
            ),
            c64(7.727_711_094_928_119e127, 2.149_710_740_576_679_6e128),
            1.8e-12,
        ),
        // The fallback from the Pfaff transform in b < 0, directly and from 1/z, and its power,
        // which loses all digits if 1 - z is rounded first
        (
            (5.5, -375.5, 1e-200, c64(-0.75, 0.125)),
            c64(-8.050_255_862_815_602e301, -1.242_575_604_409_368_8e302),
            4.5e-14,
        ),
        (
            (100.5, -0.05, 0.05, c64(-1e-5, -1.5)),
            c64(2.621_120_087_617_857_8, 0.207_080_483_587_323_64),
            1.8e-12,
        ),
        (
            (1.5, -1_000_000_000_000_000.5, 1.25, c64(-1e-16, 1e-25)),
            c64(1.126_912_452_812_723_2, -1.340_772_991_133_420_9e-10),
            9e-16,
        ),
    ] {
        xsref::assert_close(hyp2f1_complex(input), expected, rtol, input);
    }
}

#[test]
fn test_hyp2f1_c64_pfaff_mixed_signs_rest() {
    // Arb at the exact binary64 inputs
    for (input, expected, rtol) in [
        // Large a > 0 > b with c near a + b, |1 - z| > 1 and Re z < 1/2, for c < 0 and from the
        // 1/z series for Re z >= 0 (#2317)
        //
        // Re z < 0
        (
            (
                145.019_088_695_703_1,
                -177.427_224_753_940_78,
                -31.750_821_544_008_47,
                c64(-0.194_080_865_964_905_6, 1.025_706_002_414_224_4),
            ),
            c64(-5.483_621_773_916_699e148, 6.105_633_301_476_397e148),
            4.5e-14,
        ),
        // |z| < 0.9
        (
            (
                125.049_411_698_877_99,
                -270.057_757_683_524_2,
                -143.210_027_659_894,
                c64(0.331_026_637_919_422_66, 0.828_694_175_244_582_4),
            ),
            c64(-2.777_469_851_377_522_6e176, 4.793_537_142_652_733_4e176),
            1.8e-12,
        ),
        // 0.9 <= |z| < 1.1
        (
            (
                82.800_156_155_008_47,
                -218.831_918_515_919_4,
                -131.421_830_662_111_55,
                c64(0.209_512_122_849_239_37, 0.907_236_834_579_714_8),
            ),
            c64(-1.601_515_657_613_955_5e138, 1.911_706_688_119_944_8e138),
            1.8e-14,
        ),
        // |z| >= 1.1
        (
            (
                63.317_873_404_431_07,
                -196.846_626_021_613_7,
                -131.263_274_282_925_83,
                c64(0.461_161_144_438_494_9, -1.213_727_993_402_266_2),
            ),
            c64(-1.163_291_336_270_928_2e138, 4.999_850_369_147_982e137),
            9e-14,
        ),
        (
            (
                370.075_578_537_315_95,
                -191.617_381_259_379_7,
                177.202_023_887_124_5,
                c64(0.435_788_028_299_380_24, 3.299_619_255_895_900_8),
            ),
            c64(2.611_636_095_619_959e145, 2.337_048_500_948_891_5e145),
            9e-15,
        ),
        // A tiny or near-integer b < 0, and c < 0 just above a pole
        (
            (0.625, -f64::EPSILON, f64::EPSILON / 2.0 - 1.0, c64(-0.5, 0.25)),
            c64(1.122_250_863_186_607_7, -0.089_961_918_593_940_52),
            1.8e-15,
        ),
        (
            (2.25, -8.0 * f64::EPSILON, f64::EPSILON - 1.0, c64(-0.1, 0.1)),
            c64(1.111_008_025_089_721_6, -0.427_293_507_086_700_33),
            1.8e-15,
        ),
        (
            (2.25, f64::EPSILON / 2.0 - 1.0, f64::EPSILON - 2.0, c64(0.125, 0.75)),
            c64(0.789_211_086_725_216_9, 0.929_998_433_363_018_9),
            1.8e-15,
        ),
        // Re z < 0, with c within a few ulps of a pole
        (
            (
                3.887_919_203_364_256_7,
                -1.222_974_857_472_808_3e-16,
                -1.999_999_999_999_997,
                c64(-0.068_270_234_032_309_2, -0.052_433_069_528_597_98),
            ),
            c64(0.999_952_784_435_381, 0.000_327_519_503_803_414_05),
            1.8e-15,
        ),
    ] {
        xsref::assert_close(hyp2f1_complex(input), expected, rtol, input);
    }
}

#[test]
fn test_hyp2f1_c64_continued_overflow() {
    // Arb at the exact binary64 inputs (#2317)
    for (input, expected, rtol) in [
        // For a > 0 > b and Re z > 1/2, the continued Pfaff transform overflows on the way to z,
        (
            (
                546.529_405_935_349_2,
                -392.537_959_556_220_1,
                158.285_331_549_692_6,
                c64(0.830_682_123_307_093_8, -1.524_510_546_471_417_7),
            ),
            c64(-9.638_761_507_193_255e210, -1.290_666_613_726_215_8e211),
            1.8e-12,
        ),
        // and its Maclaurin sums at 1 - |1 - w| for w = z / (z - 1) overflow
        (
            (
                590.796_455_369_661_2,
                -358.053_583_879_815,
                230.080_078_480_964_3,
                c64(0.536_731_513_560_681_6, 1.849_317_918_687_468_9),
            ),
            c64(9.819_703_627_549_192e199, -4.565_271_777_536_275_3e198),
            1.8e-12,
        ),
        // For Re z < 0, the Pfaff transform cancels, and none in a negative upper parameter
        // applies
        (
            (
                203.845_898_380_427_17,
                522.892_951_554_695_1,
                81.641_136_355_275_72,
                c64(-0.251_714_058_350_738_23, 0.416_357_289_318_802_8),
            ),
            c64(6.190_160_214_443_562e-51, -8.912_390_094_437_145e-51),
            1.8e-12,
        ),
        (
            (
                -227.673_421_349_906_25,
                14.368_043_500_994_77,
                51.401_087_730_175_06,
                c64(-0.348_213_442_582_391_95, 0.292_302_070_167_259_84),
            ),
            c64(-38_039_042_057_091.81, -23_039_642_408_117.945),
            4.5e-14,
        ),
        // For a > 0 > b and Re z < 0, the Pfaff transform in b is kept, as the continuation of
        // the transform in a recovers from overflow and agrees with it
        (
            (
                384.713_658_287_211_96,
                -384.032_782_080_174_4,
                3.948_307_973_443_121_5,
                c64(-0.455_316_871_513_820_94, 0.916_123_168_792_220_4),
            ),
            c64(7.556_223_313_985_868e268, 7.472_128_681_962_508e269),
            9e-14,
        ),
    ] {
        xsref::assert_close(hyp2f1_complex(input), expected, rtol, input);
    }
}

#[test]
fn test_hyp2f1_c64_euler_tiny_cut_lips() {
    let a = 32.000_000_000_000_01;
    let expected = [0.000_370_569_924_328_136, 8.271_994_658_390_709e-18];
    let cases = [
        ((a, 106.0, 97.0, c64(2.0, 0.0)), expected),
        ((a, 106.0, 97.0, c64(2.0, DENORM_MIN)), expected),
        ((a, 106.0, 97.0, c64(2.0, 1e-40)), expected),
    ];
    xsref::assert_cases(hyp2f1_parts, 5e-15, &cases);
    xsref::assert_cases(swapped(hyp2f1_parts), 5e-15, &cases);
    xsref::assert_cases(hyp2f1_conj_parts, 5e-15, &cases);
    xsref::assert_cases(swapped(hyp2f1_conj_parts), 5e-15, &cases);
}

#[test]
fn test_hyp2f1_c64_integral_euler_power() {
    // (1 - 3z/5) / (1 - z)^2.
    xsref::assert_cases(
        unsigned_zeros(hyp2f1_parts),
        5e-15,
        &[
            ((3.5, 1.0, 2.5, c64(2.0, 0.0)), [-0.2, 0.0]),
            ((3.5, 1.0, 2.5, c64(2.0, -0.0)), [-0.2, 0.0]),
            ((3.5, 1.0, 2.5, c64(2.0, 1e-30)), [-0.2, -2e-31]),
            ((3.5, 1.0, 2.5, c64(2.0, -1e-30)), [-0.2, 2e-31]),
        ],
    );

    xsref::assert_cases(
        unsigned_zeros(hyp2f1_parts),
        0.0,
        &[
            ((4097.0, 1024.0, 4096.0, c64(2.0, 0.0)), [0.5, 0.0]),
            ((4097.0, 1024.0, 4096.0, c64(1.0, 1.0)), [0.75, 0.25]),
        ],
    );

    let input =
        (8_589_934_593.0, 2_147_483_648.0, 8_589_934_592.0, c64(1.5, 0.866_025_403_784_438_6));
    let expected = [-0.124_999_976_671_243_7, -0.649_519_120_182_641_7];
    xsref::assert_close(hyp2f1_parts(input), expected, 5e-15, input);
}

#[test]
fn test_hyp2f1_c64_euler_power_overflow() {
    // Arb at the binary64 inputs, where a half power near the cut overflows.
    xsref::assert_cases(
        hyp2f1_complex,
        0.0,
        &[
            (
                (
                    -3.019_339_683_446_933_3,
                    -27.5,
                    -12.019_339_683_446_933,
                    c64(6.804_317_682_837_257e29, 8.095e-320),
                ),
                c64(f64::INFINITY, f64::NEG_INFINITY),
            ),
            (
                (-97.5, -289.5, -301.5, c64(5.886_203_089_524_244e19, 2.4e-181)),
                c64(f64::NEG_INFINITY, f64::INFINITY),
            ),
            (
                (
                    -206.522_940_928_326_3,
                    825.5,
                    -440.522_940_928_326_3,
                    c64(1.656_692_523_841_373_4, -1e-40),
                ),
                c64(f64::NEG_INFINITY, f64::INFINITY),
            ),
        ],
    );

    // Arb, where only the real part overflows.
    let (a, b, c) = (-60.282_220_454_807_145, 697.0, -304.282_220_454_807_15);
    xsref::assert_cases(
        hyp2f1_parts,
        1e-5,
        &[
            ((a, b, c, c64(1.5, -5e-324)), [f64::NEG_INFINITY, -1.754_357_958_579_083_2e176]),
            ((a, b, c, c64(1.5, 5e-324)), [f64::NEG_INFINITY, 1.754_357_958_579_083_2e176]),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_euler_power_underflow() {
    // (1 - 15z/16) / (1 - z)^2, where (1 - z)^-2 underflows.
    let input = (1.0, 17.0, 16.0, c64(-2.0_f64.powi(1021), 0.0));
    let expected = [4.172_013_484_701_002_6e-308, 0.0];
    xsref::assert_close(unsigned_zeros(hyp2f1_parts)(input), expected, 0.0, input);
    xsref::assert_close(unsigned_zeros(swapped(hyp2f1_parts))(input), expected, 0.0, input);

    // (1 - z)^(-A - 1) (1 + (A/16 - 1) z) with A = 720 2^52 (Arb), where -A - 1 rounds.
    let input = (720.0 * 2.0_f64.powi(52), 17.0, 16.0, c64(1.0, 1.0 + f64::EPSILON));
    let expected = [-4.118_559_248_038_33e-296, 4.118_559_248_038_329e-296];
    xsref::assert_close(hyp2f1_parts(input), expected, 1e-12, input);
    xsref::assert_close(swapped(hyp2f1_parts)(input), expected, 1e-12, input);

    assert!(xsf::hyp2f1(f64::INFINITY, 17.0, 16.0, c64(0.5, 0.0)).is_nan());
}

#[test]
fn test_hyp2f1_c64_euler_exponent_order() {
    // Arb at the binary64 inputs, where one of c - a and c - b is -n exactly, but the other rounds
    // (in the last case to another nonpositive integer).
    let k = 2.0_f64.powi(60);
    xsref::assert_cases(
        both_orders(hyp2f1_complex),
        2e-14,
        &[
            (
                (0.5, k + 256.0, k, c64(2.0, 1e-10)),
                [c64(4.999_999_999_999_998e-11, 0.999_999_999_999_999_8); 2],
            ),
            (
                (0.3, 10_000_003.0, 1e7, c64(-2.0, 1.0)),
                [c64(0.704_650_295_665_447_9, 0.068_228_522_600_780_84); 2],
            ),
            (
                (0.3, -99_997.5, -100_000.5, c64(3.0, 0.5)),
                [c64(0.519_652_759_663_710_4, 0.614_688_028_799_124_4); 2],
            ),
            (
                (4.5, 8e15, 0.5, c64(2.000_000_000_000_1, 1e-14)),
                [c64(-7.663_753_809_955_068e-285, 6.900_179_488_790_213e-284); 2],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_euler_reversed() {
    // Arb at the exact binary64 inputs.
    let cases = [
        ((6.0, 1.0, 2.0, c64(1e155, 0.0)), [-2e-156, 0.0]),
        ((12.0, 1.0, 2.0, c64(0.0, 1e62)), [0.0, 9.090_909_090_909_091e-64]),
        ((3800.0, 1e-300, 2000.0, c64(0.875, 0.0)), [8.029_521_561_431_375e298, 0.0]),
        ((5.5, 1.5 + f64::EPSILON, 0.5, c64(-1e100, 0.0)), [4.511_382_449_270_245_5e-167, 0.0]),
        (
            (1250.5, -500.25, -3749.5, c64(5.0, 0.0)),
            [-2.116_111_908_578_977_8e255, 2.116_111_908_578_977_8e255],
        ),
        (
            (1.5, 0.5, -5.5, c64(-1e100, 1e100)),
            [7.060_788_139_632_133e-150, 1.704_625_048_774_299e-149],
        ),
    ];
    xsref::assert_cases(unsigned_zeros(hyp2f1_parts), 2e-14, &cases);
    xsref::assert_cases(unsigned_zeros(swapped(hyp2f1_parts)), 2e-14, &cases);
    xsref::assert_cases(unsigned_zeros(hyp2f1_conj_parts), 2e-14, &cases);
    xsref::assert_cases(unsigned_zeros(swapped(hyp2f1_conj_parts)), 2e-14, &cases);
    // The power error bound may leave these cases unresolved.
    for (input, expected) in [
        (
            (3.0, 1e48, 2.0, c64(2.0, 1e-24)),
            c64(-6.177_864_808_259_936e46, -6.033_762_009_000_096e47),
        ),
        (
            (4.0, 1e200, 2.0, c64(2.0, 2.5e-99)),
            c64(-1.814_412_770_625_521_2e263, 1.266_102_285_933_302_1e264),
        ),
    ] {
        for value in [
            hyp2f1_complex(input),
            swapped(hyp2f1_complex)(input),
            hyp2f1_conj(input),
            swapped(hyp2f1_conj)(input),
        ] {
            if !value.is_nan() {
                xsref::assert_close(value, expected, 1e-10, input);
            }
        }
    }
}

#[test]
fn test_hyp2f1_c64_euler_polynomial_cancellation() {
    // Arb at the exact binary64 inputs. The first is ((1 - z)^-37 - 1) / (37 z).
    xsref::assert_cases(
        hyp2f1_complex,
        1.8e-14,
        &[
            (
                (38.0, 1.0, 2.0, c64(2.0, 0.25)),
                c64(-0.009_058_578_399_532_28, 0.002_685_488_481_771_803_6),
            ),
            (
                (35.0, 0.5, 2.0, c64(1.875, 0.125)),
                c64(0.073_108_585_745_817_23, 0.131_363_053_533_884_8),
            ),
            (
                (144.0, 2.500_000_000_000_000_4, 5.0, c64(0.53, 0.8875)),
                c64(7.398_391_777_232_239e-5, -6.000_132_525_033_908e-5),
            ),
            // (here c - a or c - b is a negative integer after rounding)
            (
                (22.1, 28.2, -13.9, c64(-0.66, -0.03)),
                c64(1_545.448_054_882_907_9, 366.155_510_088_256_56),
            ),
            (
                (-5.6, 26.9, -44.6, c64(0.06, -0.68)),
                c64(-5.950_980_127_640_168, -3.334_751_293_994_761_7),
            ),
            (
                (-6.38, 19.86, -38.38, c64(0.32, -0.26)),
                c64(2.339_199_309_507_127, -2.462_890_469_896_333),
            ),
            // (the polynomial cancels in double-double at z or z / (z - 1), or at both)
            (
                (94.03, 61.32, 17.32, c64(-0.675, -0.149)),
                c64(1.639_752_160_055_397_6e-29, 5.004_782_833_086_935_6e-30),
            ),
            (
                (156.4, 98.4, 58.4, c64(-1.3, 0.001)),
                c64(-1.213_769_868_698_925_9e-76, -1.847_422_367_951_159e-77),
            ),
            (
                (158.0, 323.0, 196.0, c64(2.43, 1.92)),
                c64(1.663_733_966_396_382_2e-129, 3.384_643_755_899_92e-128),
            ),
            (
                (162.0, 104.4, 66.0, c64(-1.64, 0.1)),
                c64(7.371_016_243_021_068e-88, 3.824_385_641_577_934e-88),
            ),
            // (only the double-double sum at z resolves it)
            (
                (133.0, 77.41, 48.0, c64(-0.2, 0.05)),
                c64(-5.806_759_904_826_977_5e-19, -1.386_749_843_924_099_6e-19),
            ),
            // (only the fixed-point sum resolves it)
            (
                (177.0, 43.0, 82.0, c64(1.92, 1e-6)),
                c64(3.175_912_484_397_649_7e-20, -5.302_842_926_346_042e-24),
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_euler_polynomial_tiny_a() {
    // Arb at the exact binary64 inputs. Here c - b is a negative integer, and c - a rounds to c
    // (#2247).
    for (input, expected, rtol) in [
        ((1e-20, 300.5, 20.5, c64(0.5, 0.0)), [5.702_567_468_803_259e37, 0.0], 2e-16),
        ((-1e-20, 300.5, 20.5, c64(0.5, 0.0)), [-5.702_567_468_803_259e37, 0.0], 2e-16),
        ((300.5, 1e-20, 20.5, c64(0.5, 0.0)), [5.702_567_468_803_259e37, 0.0], 2e-16),
        ((1e-20, 300.5, 20.5, c64(0.9, 0.0)), [1.602_722_697_015_226_8e228, 0.0], 2e-16),
        // (here the exponent c - a - b of the Euler factor rounds)
        ((1e-10, 300.5, 20.5, c64(0.5, 0.0)), [5.702_567_472_298_491_4e47, 0.0], 2e-14),
    ] {
        xsref::assert_close(unsigned_zeros(hyp2f1_parts)(input), expected, rtol, input);
    }
    for (input, expected, rtol) in [
        (
            (1e-20, 300.5, 20.5, c64(0.5, 0.1)),
            [9.366_954_165_364_594e34, 1.251_049_345_038_304_3e35],
            2e-14,
        ),
        (
            (1e-10, 300.5, 20.5, c64(0.5, 0.1)),
            [9.366_954_170_578_047e44, 1.251_049_345_846_006_5e45],
            1e-13,
        ),
    ] {
        xsref::assert_close(hyp2f1_parts(input), expected, rtol, input);
    }
}

#[test]
fn test_hyp2f1_c64_high_terminating_upper() {
    // Arb at the exact binary64 inputs.
    let cases = [
        ((-120.0, 120.0, 1.01, c64(0.1, 0.0)), [0.044_835_161_428_756_01, 0.0]),
        (
            (-25.0, 25.0, 1.01, c64(0.09, 0.01)),
            [-0.088_982_919_287_220_66, -0.181_484_496_924_510_6],
        ),
        (
            (-300.0, 300.0, 1.01, c64(1.01, 0.25)),
            [-1.230_838_607_040_569e95, -3.377_119_090_566_383e94],
        ),
        (
            (-35.75, 1e-15, -19.75, c64(0.99, 0.01)),
            [0.999_999_999_999_997_1, -2.443_513_936_491_022_8e-17],
        ),
        (
            (1.0, -25.01, -24.01, c64(0.6, 0.793)),
            [-1_055.853_373_748_731, -1_899.274_332_954_189_2],
        ),
        (
            (1e-14, -2400.01, -2399.75, c64(0.9, 0.35)),
            [1.000_000_000_000_010_2, 1.292_782_823_929_566_6e-14],
        ),
        ((-150.01, 0.5, -0.25, c64(-1.0, 0.0)), [-1.008_530_665_332_603_5e47, 0.0]),
        ((-50.01, 1.0, -48.99, c64(-1.0, 0.0)), [-5_544.654_797_841_166, 0.0]),
        (
            (-50.01, 1.0, -48.99, c64(-0.2, -0.8)),
            [0.909_756_084_959_160_9, -0.274_273_946_073_959_1],
        ),
        (
            (-50.01, 1.0, -48.99, c64(0.6, 0.79)),
            [1_782.754_984_922_207_3, -3_189.660_632_906_747_7],
        ),
    ];
    xsref::assert_cases(unsigned_zeros(hyp2f1_parts), 4e-14, &cases);
    xsref::assert_cases(unsigned_zeros(swapped(hyp2f1_parts)), 4e-14, &cases);
}

#[test]
fn test_hyp2f1_c64_near_terminating_tail() {
    // Arb at the exact binary64 inputs (jorenham/xsf-rust#4299).
    let cases = [
        (
            ((-1.0_f64).next_down(), 800.0, 200.5, c64(0.5, 0.2)),
            c64(2.065_222_737_924_969_5, -1.865_250_740_284_326_6),
        ),
        (
            ((-1.0_f64).next_up(), 400.0, 60.5, c64(0.5, -0.3)),
            c64(-3.572_555_798_463_255_4, -8.427_120_100_706_096),
        ),
        (
            ((-5.0_f64).next_up(), 1200.0, 300.5, c64(0.5, 0.15)),
            c64(-5.093_626_976_352_164e17, -2.504_624_121_175_06e17),
        ),
        (
            ((-4.0_f64).next_up(), 2000.0, 1131.0, c64(0.602, 0.037)),
            c64(-6.752_401_660_804_32e-5, -2.336_790_597_577_79e-5),
        ),
        (
            (-1.0 + 1e-8, 400.0, 60.5, c64(0.5, 0.3)),
            c64(-114_100_579.552_560_05, 937_702_741.956_803_7),
        ),
        (
            ((-1.0_f64).next_up(), 8001.9, 8000.0, c64(0.999_999_9, 0.0)),
            c64(-0.000_237_399_976_250_016_6, 0.0),
        ),
        (
            (-0.999_999_99, 1.999_999_990_000_1, 1.0, c64((1.0_f64).next_down(), 0.0)),
            c64(-1.000_000_347_368_107, 0.0),
        ),
    ];
    xsref::assert_cases(hyp2f1_complex, 1e-14, &cases);
    xsref::assert_cases(swapped(hyp2f1_complex), 1e-14, &cases);
}

#[test]
fn test_hyp2f1_c64_near_terminating_cancelled_sum() {
    // Arb at the exact binary64 inputs (jorenham/xsf-rust#4441, jorenham/xsf-rust#4445,
    // jorenham/xsf-rust#4448).
    let cases = [
        (
            (-1.000_000_1, 50.0, 0.25, c64(0.78, 0.39)),
            c64(268_635_435.938_029_7, 211_128_225.715_811_6),
        ),
        (
            (-2.000_000_1, 43.0, 0.4, c64(0.86, -0.22)),
            c64(29_702_962_560_752.84, 26_483_235_582_872.68),
        ),
        (
            (-0.999_999_9, 80.0, 1.5, c64(0.8, 0.3)),
            c64(-5.208_134_130_034_644e22, 8.173_997_400_820_08e21),
        ),
        (
            (-3.000_000_1, 80.0, 0.25, c64(0.6, -0.4)),
            c64(-5_068_254.018_046_79, -44_220_080.830_750_58),
        ),
        (
            (-2.5, 381.5, 190.0, c64(0.85, 0.19)),
            c64(74_743.329_039_003_23, -10_322_810.545_684_729),
        ),
        (
            (-0.581, 237.6, 119.0, c64(0.7607, -0.1687)),
            c64(46.202_304_950_633_206, 192.130_093_005_313_7),
        ),
        (
            (-25.81, 425.07, 0.0773, c64(0.419, -0.416)),
            c64(-2.862_600_494_156_570_4e37, 2.564_103_142_702_259_6e37),
        ),
        (
            (-18.3, 640.0, 3.5, c64(0.2, 0.25)),
            c64(-2.564_570_960_785_738e22, -1.021_664_506_363_134_7e23),
        ),
        (
            (-28.6, 900.0, 3.5, c64(0.35, -0.45)),
            c64(4.806_037_417_484_595e43, -2.150_672_461_496_44e43),
        ),
    ];
    xsref::assert_cases(hyp2f1_complex, 1e-14, &cases);
    xsref::assert_cases(swapped(hyp2f1_complex), 1e-14, &cases);
}

#[test]
fn test_hyp2f1_c64_slow_gauss_tail() {
    // Arb at the exact binary64 inputs (jorenham/xsf-rust#3716).
    let cases = [
        (
            (0.5, -166.5, -166.1, c64(-0.28, 0.9599)),
            c64(0.167_099_092_445_121_8, 1.241_590_152_239_910_6),
        ),
        (
            (0.5, -110.5, -110.2, c64(0.51, 0.86)),
            c64(0.652_125_464_463_182_1, 0.829_365_821_817_927_8),
        ),
        (
            (0.98, -99.66, -86.74, c64(0.9669, 0.1014)),
            c64(-15_462.723_474_961_596, -61_915.027_760_532_43),
        ),
        ((0.5, -135.4, -120.8, c64(0.9356, 0.0)), c64(-6.749_170_785_566_863, 0.0)),
    ];
    xsref::assert_cases(hyp2f1_complex, 5e-14, &cases);
    xsref::assert_cases(swapped(hyp2f1_complex), 5e-14, &cases);
}

#[test]
fn test_hyp2f1_c64_gauss_series_past_pole() {
    // Arb at the exact binary64 inputs (jorenham/xsf-rust#3701).
    for (input, expected, rtol) in [
        // An unresolved component
        (
            (0.08, -82.8, -28.5, c64(0.57, -0.76)),
            c64(-4.778_470_348_797_818e16, -5.566_488_056_913_417_6e17),
            3e-15,
        ),
        // A tail that cannot meet the series budget
        (
            (0.74, -76.6, -72.5, c64(0.97, -0.24)),
            c64(50_122.929_634_554_304, 46_669.459_290_372_2),
            1e-13,
        ),
        // Arb at the exact binary64 inputs (jorenham/xsf-rust#3716).
        (
            (0.44, -86.5, -82.1, c64(-0.24, -0.97)),
            c64(-49_474_963.932_582_39, 25_252_292.242_066_65),
            3e-15,
        ),
        (
            (1.0, -95.5, -95.25, c64(0.86, -0.5)),
            c64(3.615_759_497_624_599, -4.027_006_145_094_303),
            4e-15,
        ),
        (
            (0.25, -160.5, -150.5, c64(0.8, -0.55)),
            c64(-40_951_712_473.155_35, 8_613_307_599.956_095),
            4e-15,
        ),
        (
            (-234.2, 0.043, -193.4, c64(0.736, 0.527)),
            c64(7.029_881_777_645_593e26, 2.872_651_351_667_108_4e26),
            1e-14,
        ),
        (
            (-199.9, 0.967, -156.2, c64(0.966, 0.0827)),
            c64(-2.294_377_808_795_116, 1.417_356_863_127_260_4),
            3e-12,
        ),
        (
            (-10.5, 5e-324, -1e-323, c64(0.5, 0.75)),
            c64(1.605_201_856_639_851_6, -0.131_098_908_730_679_5),
            3e-15,
        ),
        (
            (-100.5, 0.5, -0.5, c64(0.95, 0.01)),
            c64(3.368_530_644_118_777e-127, -3.337_904_146_218_647_5e-127),
            3e-14,
        ),
        // c - b rounds to -1, but the series does not terminate.
        (
            (-10.5, 0.5_f64.next_up(), -0.5, c64(0.95, 0.01)),
            c64(-3.054_419_937_243_383_7e-12, -1.007_089_727_381_244_6e-11),
            1e-13,
        ),
    ] {
        xsref::assert_close(hyp2f1_complex(input), expected, rtol, input);
    }
}

#[test]
fn test_hyp2f1_c64_pfaff_pole_tiny_imaginary() {
    xsref::assert_cases(
        |input| hyp2f1_complex(input).im,
        4e-15,
        &[
            ((1e-20, 1.0, -0.999_999_999_999_99, c64(-0.1, 1e-8)), 1.503_831_581_056_935_8e-15),
            ((1.0, 1e-20, -0.999_999_999_999_99, c64(-0.1, 1e-8)), 1.503_831_581_056_935_8e-15),
            ((0.5, -34.5, -32.75, c64(-0.8, 1e-14)), 8.169_987_701_002_747e-14),
        ],
    );
    for input in
        [(-20.25, 1e-102, -1e-96, c64(-0.2, 1e-228)), (1e-102, -20.25, -1e-96, c64(-0.2, 1e-228))]
    {
        let [re, im] = hyp2f1_parts(input);
        xsref::assert_close(re, 0.999_960_874_520_759_1, 4e-15, input);
        xsref::assert_close(im, 6.771_174_621_903_8e-232, 1e-9, input);
    }
}

#[test]
fn test_hyp2f1_c64_terminating_degree_recurrence() {
    // Arb at the exact binary64 inputs of #2368.
    let cases = [(
        (-236.0, -216.097, 244.755, c64(-0.6305, 0.2058)),
        [-5.851_348_010_217_263e-26, 6.227_041_026_613_784e-26],
    )];
    xsref::assert_cases(hyp2f1_parts, 5e-14, &cases);
    xsref::assert_cases(swapped(hyp2f1_parts), 5e-14, &cases);
    // Arb at the exact inputs, with a near-zero seed or cancellation late in the recurrence.
    xsref::assert_cases(
        hyp2f1_parts,
        4e-15,
        &[
            (
                (-100.0, -100.5, 100.5, c64(-1.0, 1e-8)),
                [-7.345_231_466_472_935e-16, 8.969_860_988_676_501e-22],
            ),
            (
                (-350.0, -393.75, 89.0, c64(-1.8866, 1e-6)),
                [6.186_007_911_393_417e81, -9.764_231_892_551_742e77],
            ),
            (
                (-600.0, -600.5, 200.0, c64(-5.0, 1.0)),
                [-6.448_865_097_309_917e304, 1.323_704_770_936_329e305],
            ),
        ],
    );
    // Arb at the exact inputs, for c < 0 (#3594).
    let cases = [
        ((-80.0, 80.4, -0.3, c64(0.75, 0.0)), [-152.469_000_351_586_83, 0.0]),
        (
            (-150.0, 151.5, -2.25, c64(0.8, 0.1)),
            [-5.928_642_595_994_595e22, 4.771_334_014_281_492e22],
        ),
        (
            (-200.0, 201.5, -12.5, c64(0.625, 0.001)),
            [5.517_982_722_897_125e22, 3.202_994_820_782_151_4e21],
        ),
    ];
    xsref::assert_cases(hyp2f1_parts, 1e-14, &cases);
    xsref::assert_cases(swapped(hyp2f1_parts), 1e-14, &cases);
    // Arb. The error bound rejects the recurrence where it grows past c + k = 0.
    xsref::assert_cases(
        hyp2f1_complex,
        2e-12,
        &[(
            (-70.0, 2.13, -19.4, c64(0.0394, 0.26)),
            c64(76_139_126.890_455_56, 678_535_008.127_915_4),
        )],
    );
}

#[test]
fn test_hyp2f1_c64_polynomial_zero_part() {
    // Arb. Im F = 0, as F(-n, b; c; 1 - z) = (-1)^n F(-n, b; c; z) for 2 c = 1 - n + b.
    let cases = [
        ((-90.0, -350.0, -219.5, c64(0.5, 0.01)), c64(-5.284_858_844_025_41e-49, 0.0)),
        // The iteration limit is reached before the precision limit.
        ((-2992.0, -300.25, -1645.625, c64(0.5, 0.1)), c64(-6.855_100_270_570_241e-205, 0.0)),
    ];
    xsref::assert_cases(hyp2f1_complex, 1e-15, &cases);
}

#[test]
fn test_hyp2f1_c64_polynomial_small_part() {
    // Arb. Both b/c and Im z exceed epsilon, but their product is much smaller.
    let input = (-150.0, 9e-15, -25.5, c64(0.65, 1e-10));
    xsref::assert_close(hyp2f1_complex(input).im, -1.904_996_027_741_876_5e-24, 1e-13, input);
}

#[test]
fn test_hyp2f1_c64_cancelling_polynomial() {
    // Arb at the exact inputs, where neither the sums nor the recurrence resolve the polynomial.
    let cases = [
        (
            (-163.0, 131.0, -599.8, c64(-2.445, 0.4664)),
            [4.258_193_409_749_836e-33, -1.419_964_300_874_023e-32],
        ),
        (
            (-156.0, -156.0, -794.0, c64(64.11, 9.568)),
            [9.836_427_994_184_477e115, -3.424_313_013_712_096e115],
        ),
        (
            (45.0, -349.0, 176.3, c64(1.535, -1.673)),
            [3.279_673_183_872_205e-13, 2.774_117_455_987_125_4e-13],
        ),
        (
            (28.1, -16.0, 57.4, c64(0.81, -1.35)),
            [-0.019_583_462_129_182_5, 0.037_660_285_556_275_715],
        ),
        (
            (-46.0, 0.01, -6.1, c64(0.99, 0.1)),
            [1.076_837_405_316_629, -0.001_282_837_680_641_995_5],
        ),
        (
            (-68.0, 18.0, 95.0, c64(3.6, 0.01)),
            [8.508_226_307_566_428e-11, 2.576_605_981_016_402e-11],
        ),
        ((-127.0, 7.34e-34, -2.827, c64(0.73, 0.28)), [1.0, -2.793_568_645_347_484e-34]),
        (
            (-100.0, 1.1e-307, 2e-307, c64(-0.3, 0.3)),
            [-1_409_315_211_774.928_7, 1_160_167_581_316.459],
        ),
    ];
    xsref::assert_cases(hyp2f1_parts, 4e-15, &cases);
    xsref::assert_cases(swapped(hyp2f1_parts), 4e-15, &cases);
}

#[test]
fn test_hyp2f1_c64_upper_recurrence() {
    // Arb at the exact inputs (#3594), with the Gauss series in z, then in z / (z - 1).
    let cases = [
        ((-190.3, -0.3, 0.1, c64(0.5, 0.0)), [16.799_094_653_956_335, 0.0]),
        ((137.6, 0.1372, 0.06711, c64(0.6353, 0.0)), [5.855_975_408_530_695_6e60, 0.0]),
        (
            (195.3, 0.3186, -13.94, c64(0.7683, -0.001)),
            [9.989_201_873_496_104e153, -1.320_234_783_511_809_2e154],
        ),
        (
            (-123.9, 67.17, -19.23, c64(0.2367, -0.1)),
            [-3.742_630_947_965_947_5e22, 5.558_240_758_900_592e22],
        ),
    ];
    xsref::assert_cases(hyp2f1_parts, 5e-14, &cases);
    xsref::assert_cases(swapped(hyp2f1_parts), 5e-14, &cases);
    let cases = [
        ((131.9, -4.542, -6.633, c64(-1.17, 0.1)), [2_201_785.015_524_478, -917_305.856_006_691]),
        (
            (132.0, -4.542, -6.633, c64(-1.17, 0.1)),
            [2_209_424.848_322_367_8, -920_474.511_196_529_6],
        ),
        ((337.0, 235.0, 335.0, c64(-8.0, 0.0)), [8.052_556_812_929_941e-226, 0.0]),
        (
            (-121.1, -41.18, -12.27, c64(-0.7697, -0.1)),
            [2.952_513_560_642_103_4e33, 1.602_598_500_207_563_3e33],
        ),
    ];
    xsref::assert_cases(hyp2f1_parts, 1e-12, &cases);
}

#[test]
fn test_hyp2f1_c64_pfaff_polynomial_arb() {
    // Arb at the exact binary64 inputs, for both orders of (a, b): ((a, b, c, z), expected, rtols).
    for ((a, b, c, z), expected, rtol) in [
        // The terms in z cancel.
        ((-26.0, 29.5, 27.75, c64(0.781_25, 0.0)), [3.890_826_082_506_454e-16, 0.0], [1e-14; 2]),
        (
            (-19.0, -35.5, -36.75, c64(0.95, 0.25)),
            [1.236_696_750_629_711_3e-11, 6.406_230_812_945_963e-12],
            [1e-14; 2],
        ),
        (
            (-40.0, 33.0, 9.5, c64(0.95, 0.125)),
            [-1.030_992_516_789_373_6e-11, -7.086_575_071_894_045e-13],
            [1e-14, 1e-13],
        ),
        ((-40.0, 33.0, 9.5, c64(0.95, 0.0)), [6.340_337_088_462_662e-20, 0.0], [1e-14; 2]),
        // Only the real part of the Pfaff polynomial is resolved.
        (
            (-18.0, 0.75, 0.5, c64(1.0 - f64::EPSILON, 2.0_f64.powi(-450))),
            [-0.042_035_401_442_955_29, 1.165_295_602_809_008_4e-137],
            [5e-16, 1e-8],
        ),
        // 1 - 6.4x + 9.6x^2 near x = 1/4, resolved to a quarter of its value, 0.8 * 2^-53.
        (
            (-2.0, 32.0, 10.0, c64(0.25 - f64::EPSILON / 4.0, 0.0)),
            [8.881_784_197_001_255e-17, 0.0],
            [0.3, 1e-14],
        ),
        // c - a rounds.
        (
            (38.5, -160.0, -21.999_999_999, c64(0.728_030_478_673_954_3, 0.867_436_485_373_291_8)),
            [-1.031_291_498_685_774_2e75, -1.378_021_763_441_624_9e75],
            [2e-14; 2],
        ),
        // The origin sum keeps the imaginary part.
        (
            (
                -17.0,
                11.25,
                -3.078_209_853_523_439_2,
                c64(1.000_000_000_000_005_8, 2.780_885_689_443_515e-15),
            ),
            [-33.311_434_158_034_42, 1.059_732_248_933_062e-11],
            [1e-14, 1e-4],
        ),
        (
            (-21.5, -16.0, -18.5, c64(1.000_000_000_718_648_3, -4.301_370_674_414_646e-9)),
            [0.383_730_473_252_956_1, -3.154_416_939_670_981e-8],
            [1e-10; 2],
        ),
    ] {
        for input in [(a, b, c, z), (b, a, c, z)] {
            let [re, im] = unsigned_zeros(hyp2f1_parts)(input);
            xsref::assert_close(re, expected[0], rtol[0], input);
            xsref::assert_close(im, expected[1], rtol[1], input);
        }
    }

    // (1 - z)^(-1/2) F(-256, 1/2; c; z/(z - 1)) (DLMF 15.8.1), Arb at the binary64 inputs, in this
    // order only (#2268).
    let c = 2.0_f64.powi(60);
    let input = (c + 256.0, 0.5, c, c64(2.0, 1e-10));
    let [re, im] = hyp2f1_parts(input);
    xsref::assert_close(re, 4.999_999_999_999_998e-11, 1e-4, input);
    xsref::assert_close(im, 0.999_999_999_999_999_8, 1e-15, input);
}

#[test]
fn test_hyp2f1_c64_centered_polynomial_arb() {
    // Both the origin and Pfaff sums cancel (#2310). Arb at the exact binary64 inputs, for both
    // orders of (a, b), also at conj(z).
    let cases = [
        (
            (-482.0, -4.56, -16.91, c64(0.3973, -0.9202)),
            [2.248_612_467_390_046_5e40, -2.915_717_315_212_302e39],
        ),
        (
            (-405.0, 8.445, -5.303, c64(0.0136, 1.0314)),
            [-7.981_009_357_816_551e89, 4.581_579_155_703_376e90],
        ),
        (
            (7.73, -394.0, -3.092, c64(0.0272, -1.0566)),
            [1.495_937_704_424_21e85, 1.729_828_692_801_060_7e85],
        ),
        // Underflow near z = 1, and tiny or huge parameters.
        (
            (-3.0, 1.0, DENORM_MIN, c64(1.0, 1.6e-162)),
            [1.054_449_305_400_145_4, 4.887_118_888_640_232_5e-162],
        ),
        (
            (-3.0, 1.0, -DENORM_MIN, c64(1.0, 1.6e-162)),
            [-2.054_449_305_400_145, -8.711_888_864_023_25e-164],
        ),
        (
            (-2.0, -2.0, -0.25 * f64::MIN_POSITIVE, c64(0.125, 0.125)),
            [-8.988_465_674_311_58e307, -1.011_202_388_360_052_7e308],
        ),
        (
            (-2.0, -(2.0_f64.powi(389)), -0.75 * 2.0_f64.powi(389), c64(0.75, 1e-4)),
            [-1.777_777_777_777_778e-8, 7.049_838_436_987_915e-122],
        ),
        // Subnormal ordinates at z = 1, with zero lower coefficients or a far smaller imaginary
        // part.
        ((-3.0, 1.75, -0.25, c64(1.0, DENORM_MIN)), [0.0, 32.0 * DENORM_MIN]),
        (
            (-3.0, f64::EPSILON, -2.0 + f64::EPSILON, c64(1.0, DENORM_MIN)),
            [0.0, -3.0 * DENORM_MIN],
        ),
        ((-2.0, 0.75, -0.25, c64(1.0, DENORM_MIN)), [0.0, -8.0 * DENORM_MIN]),
        ((-87.0, 10.5, -75.5, c64(1.0, DENORM_MIN)), [0.0, -1.336_947_332_458_579_7e-307]),
        (
            (-80.0, 1.25, -0.5, c64(1.0, 2.072_261_5e-317)),
            [-0.005_503_047_963_615_845, 1.4762e-319],
        ),
    ];
    xsref::assert_cases(unsigned_zeros(hyp2f1_parts), 1e-15, &cases);
    xsref::assert_cases(unsigned_zeros(swapped(hyp2f1_parts)), 1e-15, &cases);
    xsref::assert_cases(unsigned_zeros(hyp2f1_conj_parts), 1e-15, &cases);
    xsref::assert_cases(unsigned_zeros(swapped(hyp2f1_conj_parts)), 1e-15, &cases);
}

#[test]
fn test_hyp2f1_c64_centered_polynomial_norm_arb() {
    // As above, relative to |F| where the origin or Pfaff sum alone is accurate in norm, and to
    // |Im(F)|.
    for ((a, b, c, z), expected, rtol, im_rtol) in [
        (
            (
                -101.0,
                0.139_325_521_556_259,
                -67.000_000_000_000_01,
                c64(0.558_364_520_223_908_3, -1.882_749_894_611_628_2e-183),
            ),
            c64(205_788_035_551.881_9, -1.989_333_011_292_264e-170),
            9e-15,
            1e-4,
        ),
        (
            (-80.0, 4.5, -25.125, c64(0.225, 1e-12)),
            c64(380.553_117_365_774, -1.681_891_388_276_287_7e-8),
            9e-15,
            1e-4,
        ),
        (
            (
                -88.0,
                10.739_726_023_974_2,
                -23.002_331_462_361_965,
                c64(0.367_730_860_530_162_24, 1e-12),
            ),
            c64(1_124_530.910_297_318_4, 0.001_077_911_196_136_953_2),
            9e-10,
            1e-6,
        ),
    ] {
        for (z, expected) in [(z, expected), (z.conj(), expected.conj())] {
            for input in [(a, b, c, z), (b, a, c, z)] {
                let actual = hyp2f1_complex(input);
                xsref::assert_close(actual, expected, rtol, input);
                xsref::assert_close(actual.im, expected.im, im_rtol, input);
            }
        }
    }
}

#[test]
fn test_hyp2f1_c64_pfaff_polynomial_exact() {
    // Positive zeros: 1 + (-32/3)(3/32), and 1 - 6x + 8x^2 at x = 1/4.
    xsref::assert_cases(
        hyp2f1_parts,
        0.0,
        &[
            ((-1.0, 32.0, 3.0, c64(0.093_75, 0.0)), [0.0, 0.0]),
            ((-2.0, 15.0, 5.0, c64(0.25, 0.0)), [0.0, 0.0]),
            ((15.0, -2.0, 5.0, c64(0.25, 0.0)), [0.0, 0.0]),
        ],
    );

    // A positive zero imaginary part on both lips of the cut.
    for input in [
        (-19.0, -4.5, -7.5, c64(2.0, 0.0)),
        (-19.0, -4.5, -7.5, c64(2.0, -0.0)),
        (-4.5, -19.0, -7.5, c64(2.0, 0.0)),
        (-4.5, -19.0, -7.5, c64(2.0, -0.0)),
    ] {
        let [re, im] = hyp2f1_parts(input);
        xsref::assert_close(re, 103.486_713_286_713_28, 5e-16, input);
        xsref::assert_close(im, 0.0, 0.0, input);
    }

    // (1 - z)(1 - 3z), where (1 - z)^2 underflows in the imaginary part.
    let tiny = 2.0_f64.powi(-600);
    let input = (-2.0, 2.0, 1.0, c64(1.0, tiny));
    xsref::assert_close(unsigned_zeros(hyp2f1_parts)(input), [0.0, 2.0 * tiny], 0.0, input);

    // The same, with 1 - z the double just above zero in the real part and the subnormal 2^-1074
    // in the imaginary part, so that the imaginary part is the subnormal 2^-1073.
    let input = (-2.0, 2.0, 1.0, c64(1.0 - f64::EPSILON / 2.0, DENORM_MIN));
    let [re, im] = hyp2f1_parts(input);
    xsref::assert_close(re, -f64::EPSILON, 5e-16, input);
    xsref::assert_close(im, f64::from_bits(2), 0.0, input);
}

#[test]
fn test_hyp2f1_c64_pfaff_polynomial_limits() {
    // 2(c + 1) overflows in the origin and Pfaff sums, but not in the centered one (Arb at the
    // binary64 inputs).
    let input = (-2.0, 1.2e308, 1e308, c64(0.9, 0.1));
    let expected = [-0.008_000_000_000_000_007, 0.019_199_999_999_999_988];
    xsref::assert_close(hyp2f1_parts(input), expected, 1e-15, input);

    // Both components overflow.
    let z = c64(9.324_507_004_751_248e30, -1.997_223_793_753_443_4e31);
    let input = (-20.5, 21_895.476_365_024_74, 21_885.476_365_024_74, z);
    let expected = c64(f64::NEG_INFINITY, f64::NEG_INFINITY);
    xsref::assert_close(hyp2f1_complex(input), expected, 0.0, input);
}

#[test]
fn test_hyp2f1_c64_transform1_maclaurin() {
    // unlike in xsf: the Maclaurin series if the 1 - z transformation cancels (mpmath references)
    xsref::assert_cases(
        hyp2f1_complex,
        9e-15,
        &[
            // c - a - b = 50 (the limiting case) and 50.5
            (
                (4.5, 2.5, 57.0, c64(0.64, 0.65)),
                c64(1.122_209_544_812_728_6, 0.158_257_844_232_734_11),
            ),
            (
                (4.5, 2.5, 57.5, c64(0.64, 0.65)),
                c64(1.121_218_275_094_999_2, 0.156_607_234_073_543_14),
            ),
            // |z| > 1
            ((3.5, 2.5, 40.0, c64(0.9, 0.6)), c64(1.211_419_901_187_38, 0.188_557_093_819_745_4)),
            // c - a - b just misses an integer, so the 1 - z transformation is NaN
            (
                (0.1, 0.2, 50.3, c64(0.64, 0.65)),
                c64(1.000_254_319_428_871_4, 2.627_839_705_956_765e-4),
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_huge_num_terms() {
    // unlike in xsf: these summed up to 2^64 terms (mpmath references)
    let (tx, rx) = mpsc::channel();
    thread::spawn(move || {
        xsref::assert_cases(
            hyp2f1_complex,
            9e-16,
            &[
                ((4.39, 2.14, 1e17, c64(0.64, 0.65)), c64(1.0, 6.106_49e-17)),
                ((4.39, 2.14, 1e300, c64(0.64, 0.65)), c64(1.0, 6.106_49e-300)),
                (
                    (0.5, 0.25, 1e6 + 0.75, c64(0.64, 0.65)),
                    c64(1.000_000_079_999_938_5, 8.125_003_656_241_712e-8),
                ),
                // the most terms that are still summed: 2^20
                ((-1_048_575.0, 1.0, 2.0, c64(1e-7, 0.0)), c64(0.949_356_716_098_484_6, 0.0)),
            ],
        );
        // these exceed the cap on the number of terms
        xsref::assert_nan(
            |input| hyp2f1_complex(input).re,
            &[
                (-1_048_576.0, 1e-30, 1.0, c64(-1e-4, 0.0)),
                (-1e15, 1.0, 2.0, c64(0.5, 0.0)),
                (1e17, 2.0, 4.39, c64(3.0, 0.65)),
                (1e9, 2.0, 4.39, c64(3.0, 0.65)),
                (2_251_799_813_685_248.5, 0.25, 0.75, c64(0.95, 0.1)),
            ],
        );
        tx.send(()).unwrap();
    });
    rx.recv_timeout(Duration::from_secs(10)).unwrap();
}

#[test]
fn test_hyp2f1_f64_c_minus_a_minus_b_le_minus_1() {
    xsref::assert_cases(
        hyp2f1,
        1e-13,
        &[
            // the Euler transformation cancels here (mpmath)
            ((-0.5, 125.0, 62.5, 0.4), 0.453_216_679_866_897_07),
            ((-0.8, 19.7, 9.4, 0.9), -487.198_231_355_781_05),
            // also for a small or tiny negative a (Arb)
            ((-1.6, 7.8, 3.4, 0.89), 1.218_413_147_147_316),
            ((-1e-5, 8.2, 1.9, 0.88), 0.781_742_862_832_515_3),
            // but the recurrence of the power series is inaccurate here (mpmath)
            ((-1.000_000_000_000_11, 2.000_002, 1e-6, 0.999_999_7), -2_000_000.033_618_169_8),
            ((-49.5, 61.5, 6.5, 0.96), -8.458_289_503_668_05e-5),
            // and here the power series without that recurrence is more accurate than both
            // (mpmath)
            ((-3.1, 17.4, 12.3, 0.97), -0.010_434_102_923_645_322),
            ((18.2, -0.9, 12.3, 0.98), -141.307_919_251_094_5),
            ((-6.2, 7.7, -2.5, 0.99), 45_908_976.313_493_14),
            ((-0.0076, 19.42, 9.7355, 0.8761), -30.905_387_588_773_838),
            // (but not past the special cases of the Euler transformation, where c - (c - a)
            // rounds to -5 or -12) (mpmath)
            (
                (-5.000_000_000_000_101, 106.100_000_000_000_2, 100.1, 0.95),
                2.580_226_780_133_956_7e-8,
            ),
            (
                (-11.999_999_999_999_899, 122.100_000_000_000_2, 100.1, 0.9),
                3.231_061_401_736_383e-14,
            ),
        ],
    );

    // (nor if the series doesn't converge: this is -6.33e35, not its partial sum 0.856)
    let input = (-1e-13, 3.100_000_000_000_1, 0.1, 0.999_999_999_999_999_9);
    xsref::assert_close(hyp2f1(input), -6.326_846_914_851_421e35, 1e-4, input);
}

#[test]
fn test_hyp2f1_f64_series_cancellation() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        both_orders(hyp2f1),
        5e-14,
        &[
            ((-9.4, 9.5, 7.7, 0.82), [2.454_606_808_699_79e-6; 2]),
            ((-8.2, -9.6, -9.9, 0.88), [-0.000_314_486_984_891_118_8; 2]),
            ((-7.82, -7.83, 7.92, -0.994), [-0.001_586_452_336_881_853_5; 2]),
            ((9.5, -6.1, -9.7, -1.0), [5.784_818_930_980_967; 2]),
            ((-9.8, -9.3, 9.2, -2.0), [-0.098_261_927_305_599_11; 2]),
            ((8.5, 6.6, -4.2, -1.09), [0.064_185_465_997_412_12; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_recurrence_in_a() {
    // Amplified seed errors for negative c (Arb).
    xsref::assert_cases(
        both_orders(hyp2f1),
        5e-16,
        &[
            ((9.25, -3.5, -3.25, 0.04), [1.509_869_543_605_962_6; 2]),
            ((6.25, -4.5, -2.25, 0.005), [1.066_097_951_828_049_8; 2]),
            ((6.131, -4.065, -5.001, 0.005_665), [1.028_673_044_749_412_6; 2]),
            ((-6.7, -1.7, -3.2, 0.0066), [0.976_649_101_595_213_1; 2]),
            // Equality at the strict near-integer cutoff for b.
            ((9.25, -1e-13, -3.25, 0.04), [1.000_000_000_000_01; 2]),
        ],
    );
    xsref::assert_cases(
        both_orders(hyp2f1),
        4e-15,
        &[
            // Cancellation in the defining sum favors the recurrence (Arb).
            ((2.4, 0.1129, -0.21, 0.31), [0.015_907_795_071_090_736; 2]),
            ((2.271, 0.881, -0.000_566_3, 0.000_276), [0.024_056_727_241_801_423; 2]),
            // The first term is below rounding, but later terms grow (Arb).
            ((9.0, 5e-17, -5.25, 0.9), [35.923_860_560_295_246; 2]),
        ],
    );
    xsref::assert_cases(
        hyp2f1,
        1e-13,
        &[
            // the recurrence in `a` can be unstable, while its error estimate `loss` is small
            // (mpmath)
            ((29.0, -14.5, 0.1, 0.99), -5.131_087_011_432_369e21),
            ((14.0, -14.5, 0.7, 0.98), -0.093_683_512_477_367_49),
            ((-15.8, 25.0, 0.5, 0.98), 268_344_349.251_342_5),
            // but its error estimate shouldn't be too large if a starting value is tiny, so that
            // the less accurate alternatives aren't used instead (Arb)
            ((-9.5, 10.5, 0.5, 0.95), -0.897_769_973_095_626_9),
            ((10.000_000_001, 9.999_999_999_999_99, 1.5, -3.0), 4.289_686_233_768_906e-8),
            ((9.999_999_999, 20.0, -10.5, -3.0), 0.001_570_408_561_128_409_7),
            // and its starting values, by the power series with c = 1 - (c - a - b) = -8 - 1e-14
            // in AMS55 #15.3.6, shouldn't stop before the near pole of c (Arb)
            ((-12.5, 8.999_999_999_999_99, 5.5, 0.998), 2.259_678_955_985_816e-8),
            ((-11.5, 8.999_999_999_999_99, 6.5, 0.998), -3.542_896_384_613_633e-8),
            // and the power series replaces it even where they differ by less than 1e-12 (Arb)
            ((6.954, -7.28, 2.239, 0.9745), -0.000_671_413_008_830_197_7),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_x_lt_minus_2() {
    xsref::assert_cases(
        hyp2f1,
        1e-12,
        &[
            // the 1/x transformation is inaccurate here, but the Pfaff transformations are not
            // (mpmath)
            ((12.0, 3.1, 99.3, -2.8), 0.416_874_471_029_815_73),
            ((81.0, 6.2, -95.1, -8.4), 6.875_723_600_176_229e-5),
            ((-58.5, 0.07, 50.9, -4.3), 8_488_942_027_952.015),
            // but here the starting values of their recurrence need a recurrence as well (mpmath)
            ((-20.000_000_000_2, -14.47, 2.93, -5.48), 64_520_380_601.436_584),
        ],
    );

    // or need the series without that recurrence (mpmath)
    xsref::assert_cases(
        hyp2f1,
        1e-13,
        &[
            ((-19.6, -4.1, 16.7, -9.9), -1_046_594.825_411_287_6),
            ((-4.2, -19.6, 14.6, -9.6), -4_908_149.039_599_091),
        ],
    );

    xsref::assert_cases(
        hyp2f1,
        1e-14,
        &[
            // but the 1/x transformation if its error estimate is smaller than that of the Pfaff
            // series, e.g. where it cancels, as xsf does. These were 1.37682208856282,
            // -5.197163034404184e15, 7.081003593530957e-7, -183294.3855496918 and
            // 4100386506.2481966 (Arb).
            ((-1.8, -2.5, 5.0, -10.0), 1.376_822_088_562_981_8),
            ((9.5, -4.9, -8.7, -1000.0), -5_197_163_034_410_069.0),
            ((9.8, 7.4, 0.3, -5.0), 7.081_003_593_523_789e-7),
            ((-2.6, -6.1, 7.1, -50.0), -183_294.385_549_550_82),
            ((-7.8, -5.6, 9.0, -100.0), 4_100_386_506.245_826_7),
            // unlike in xsf, the Pfaff series is kept where both error estimates are too large, or
            // `c - b` is near a pole of its gamma function (Arb)
            (
                (
                    0.076_598_182_228_762_47,
                    7.362_007_163_390_169,
                    -3.923_401_672_797_962_4,
                    -153.095_573_546_133_72,
                ),
                1.258_875_876_921_877e-6,
            ),
            ((-3.2, 1e-12, -3.000_000_04, -10.0), 1.003_134_633_107_021_5),
        ],
    );

    // or the terms of the 1/x transformation are subnormal: this is 9.37e-324 (Arb)
    assert_eq!(xsf::hyp2f1(1.375, 6.875, 7.875, -1e235).to_bits(), 2);
}

#[test]
fn test_hyp2f1_f64_neg_inf() {
    // unlike in xsf, the limit (DLMF 15.8.2) in both orders of a and b, where xsf gives NaN in
    // one or both of them
    let x = f64::NEG_INFINITY;
    xsref::assert_cases(
        unsigned_zeros(both_orders(hyp2f1)),
        0.0,
        &[
            (
                (18.871_871_023_738_12, 1.235_125_312_516_039_9e-9, 17.871_871_024_973_245, x),
                [0.0; 2],
            ),
            ((-0.5, 0.5, 2.0, x), [f64::INFINITY; 2]),
            ((-2.5, -0.5, 0.5, x), [f64::NEG_INFINITY; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_negative_max_parameter_order() {
    // Unlike in xsf, not NaN in the first order. Arb: about 2.17e770.
    assert_eq!(xsf::hyp2f1(-2.5, 2.5, 3.5, -f64::MAX), f64::INFINITY);
    assert_eq!(xsf::hyp2f1(2.5, -2.5, 3.5, -f64::MAX), f64::INFINITY);
}

#[test]
fn test_hyp2f1_f64_x_lt_minus_2_b_minus_a_near_int() {
    // unlike in xsf: these were -1.26e5, -2.06e69 and -5.53e3, the last of which is the second
    // function of the 1/x transformation of the one before it (Arb)
    xsref::assert_cases(
        hyp2f1,
        5e-13,
        &[
            ((-13.2, -29.200_000_000_001, 5.5, -2.5), -602_275.348_686_216_6),
            ((-13.2, -33.21, 50.7, -1000.0), 4.298_609_352_869_04e65),
            ((-33.21, -82.91, -19.01, -0.001), 1.155_996_198_053_486_3),
        ],
    );

    // and this was -2.74e6 (Arb)
    let input = (-4.6, -20.600_000_000_1, 50.7, -10.0);
    xsref::assert_close(hyp2f1(input), -65.931_816_188_886_59, 1e-11, input);
}

#[test]
fn test_hyp2f1_f64_x_le_minus_9_b_minus_a_int() {
    // unlike in xsf: these lost about log10(-x) digits in the Pfaff transformation, as
    // 1.48876236e-33, 1.32938105e-33, -6.54168264e11, inf, -1297.62704740, 8.4284e-7 and
    // 14742952.50335 (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-14,
        &[
            ((3.0, 3.0, 4.0, -3.7e11), 1.488_762_887_248_107_1e-33),
            ((3.0, 3.0, 6.0, -8.2e11), 1.329_379_117_616_510_5e-33),
            ((-0.5, -1.5, 4.0, -742_448_874.85), -654_168_241_771.272_2),
            ((-1.97, -1.97, 5.84, -2.34e13), 2.019_700_022_161_330_8e25),
            ((1.25, -0.75, -3.45, -58_000.0), -1_297.627_047_387_899),
            ((0.375, 3.375, -1.5, -1e15), 8.408_236_071_439_006e-7),
            ((-2.25, 0.75, 7.5, -1e4), 14_742_952.503_354_19),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_x_lt_minus_2_pfaff_overflow() {
    // unlike in xsf: these were NaN for a < b, as one of the Pfaff series overflows there, and
    // the 1/x transformation is NaN (Arb)
    // also with a and b swapped, which was already accurate
    xsref::assert_cases(
        both_orders(hyp2f1),
        1e-14,
        &[
            ((1e-20, 3000.5, 1e7, -100.0), [1.0; 2]),
            ((3.1e-111, 344_352.06, 1.77e10, -621.8), [1.0; 2]),
            ((0.1, 3000.5, 3600.6, -100.0), [0.641_802_447_619_336_4; 2]),
            ((1.5, 344_352.06, 413_222.472, -3.0), [0.152_720_780_375_729_64; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_tiny_first_term() {
    // unlike in xsf: these were 1, as the series stopped after a tiny first term (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-12,
        &[
            ((1e-20, -300.5, 300.5, -10.0), 6.528_217_172_881_034e123),
            ((1e-300, -500.5, 0.7, -10.0), 2.950_367_578_022_261_5e219),
            ((1e-20, 150.5, 100.7, 0.9), 1.000_000_046_617_229),
            ((-1e-20, 50.5, 0.7, 0.8), -63_717_533_596_884.64),
        ],
    );
    // Arb: 1.88e1141
    assert_eq!(xsf::hyp2f1(1e-300, -3000.5, 3000.5, -10.0), f64::INFINITY);
    // the terms grow again here, but stay negligible
    assert_eq!(xsf::hyp2f1(1e-300, 4.000_000_000_000_008e30, 1e30, 0.25), 1.0);
}

#[test]
fn test_hyp2f1_f64_euler_tiny_a() {
    // unlike in xsf: these were 1, 1, inf, 1 and -1.24e43, as `a` or `b` was lost in `c - a` or
    // `c - b` (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-12,
        &[
            ((1e-20, 300.5, 0.7, 0.5), 6.921_479_145_123_81e68),
            ((300.5, 1e-20, 0.7, 0.5), 6.921_479_145_123_81e68),
            ((1e-20, -800.5, 0.1, -1.5), 1.824_849_365_063_929_7e299),
            ((1e-20, 40.5, 20.5, 0.99), 63_529_516.407_577_99),
            ((1e-20, -370.5, 53.5, -1.0), 2.948_782_385_828_795e37),
        ],
    );
    // and these are 1 to rounding
    xsref::assert_cases(
        hyp2f1,
        1e-14,
        &[((1e-20, 3.0, 0.7, -1.0), 1.0), ((1e-20, 300.5, 0.7, -0.999_999_999_999_99), 1.0)],
    );
}

#[test]
fn test_hyp2f1_f64_tiny_negative_a_or_b() {
    // unlike in xsf, where a tiny negative `a` or `b` counts as the integer 0: these were inf, 1,
    // 1, 1, 1, 1, 1, -4.27e6, 1, 1 and -inf (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-13,
        &[
            ((26.5, -3e-21, 0.001, -2e4), 1.0),
            ((-120.5, -2.5e-28, -9.94, -0.5005), -10_864.775_782_791_036),
            ((-1e-20, -30.5, 2.5, -100.0), -3.386_320_822_599_271e37),
            ((-1e-20, -50.5, 3.5, -1.5), 0.999_973_883_705_280_6),
            ((-1e-20, 150.5, 0.7, 0.99), -1.562_482_690_977_387e278),
            // also for small parameters, and if the other is a negative integer
            ((-4e-23, -9.75, -5.5, -5800.0), -5.396_467_458_796_281e16),
            ((-7.0, -1e-27, 9.5, -48000.0), -8.719_200_573_711_808),
            ((8.25, -3e-17, 1.25, 0.999_99), -2.337_318_708_006_997_3e17),
            ((-3e-23, 7.0, 1.625, 0.999_98), -27.935_689_206_440_796),
            ((-0.25, -1e-25, -9.25, 0.9985), 1.146_412_218_027_53),
            ((-9.9e-14, 5.25, -0.0112, -3.75), 0.999_999_999_991_500_6),
        ],
    );
    // and these are 1 to rounding, also if the 1/x transformation would lose `a` in `c - (c - a)`
    xsref::assert_cases(
        hyp2f1,
        1e-15,
        &[
            ((-5e-324, -9.75, -5.5, -5800.0), 1.0),
            ((-1e-300, -120.5, -9.94, -0.5005), 1.0),
            ((-4.8e-28, -1.1, 117.5, -1.63), 1.0),
        ],
    );
    // also where the error estimates of the paths for polynomials say that no digit is correct
    // (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-13,
        &[
            ((-3.53e-26, -1592.2, -17.239, 0.04516), 1.0),
            ((-3.25e-18, 491.04, -0.010_315, -0.328), 1.0),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_c_lt_0_x_lt_0() {
    // the Euler transformation cancels here, but the Pfaff ones don't (mpmath)
    xsref::assert_cases(
        hyp2f1,
        1e-13,
        &[
            ((6.5, 8.9, -9.8, -0.08), 1.707_641_797_398_377),
            ((9.9, 4.5, -9.9, -0.01), 1.046_566_861_351_764),
            ((16.5, -19.2, -19.7, -0.3), 1.874_594_164_146_283_7e-4),
            ((14.5, -15.5, -19.6, -0.63), -0.143_812_194_757_134_78),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_a_eq_minus_b_neg_int() {
    // Arb
    // also with a and b swapped, which was already accurate
    xsref::assert_cases(
        both_orders(hyp2f1),
        2e-14,
        &[
            ((13.0, -13.0, 0.5, 0.9), [0.489_514_398_515_199_2; 2]),
            ((16.0, -16.0, 0.5, 0.95), [0.595_230_641_982_666_2; 2]),
            ((19.0, -19.0, 0.5, 0.99), [0.787_059_088_545_409; 2]),
            ((22.0, -22.0, -3.5, 0.95), [-6_540_705.712_015_875; 2]),
            ((195.0, -195.0, 1.0, 0.9), [-0.019_154_323_187_421_253; 2]),
            ((195.0, -195.0, -200.5, 0.01), [6.722_964_015_601_578; 2]),
        ],
    );

    // and beyond the recurrence limit of the power series, in both orders by `hyp2f1_recur`
    xsref::assert_cases(
        both_orders(hyp2f1),
        1e-12,
        &[((10_001.0, -10_001.0, 9_999.5, 1e-12), [0.999_999_989_997_499_8; 2])],
    );
}

#[test]
fn test_hyp2f1_f64_c_lt_0() {
    // the terms of the power series are tiny before k = -c, and huge after it (mpmath)
    xsref::assert_cases(
        hyp2f1,
        1e-13,
        &[
            ((0.01, 0.3, -181.2, 0.6), 3.196_698_793_921_328_4e28),
            ((0.1, 0.2, -1000.5, 0.55), -6.233_446_442_910_298e83),
            ((0.1, 0.2, -12_000.5, 0.02), 0.999_999_966_668_092_2),
            ((-7001.5, 12.2, -7000.5, 0.5), 4_713.283_633_348_583),
        ],
    );

    // the ratio of its terms underflows here, but not for the backward recurrence in c (the direct
    // sum of the power series in high precision)
    xsref::assert_cases(
        hyp2f1,
        1e-12,
        &[
            ((1e-200, 1e-200, -1000.5, 0.8), -5.767_096_442_064_845e199),
            ((1e-160, 1e-160, -1000.5, 0.8), -5.767_096_442_064_845e279),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_c_lt_0_tiny_x() {
    // about 1 + a b x / c (Arb: 1), in both orders of a and b (#2255, #2332)
    xsref::assert_cases(
        both_orders(hyp2f1),
        2.0 * f64::EPSILON,
        &[
            (
                (
                    -4.840_033_253_147_713,
                    7.522_992_461_129_07e-11,
                    -4.840_033_253_072_483,
                    3.529_933_820_119_773e-309,
                ),
                [1.0; 2],
            ),
            (
                (5.245_601_649_158_839, -9.957_878_932_977_787, -7.712_277_283_818_947, 3.5e-309),
                [1.0; 2],
            ),
            (
                (
                    -3.454_796_386_207_556_6,
                    3.602_249_062_567_441_3e-13,
                    -3.454_796_386_207_196_4,
                    1e-300,
                ),
                [1.0; 2],
            ),
            (
                (
                    13.000_000_318_206_865,
                    1.111_648_643_223_413_3e-11,
                    -103.001_400_729_642_4,
                    -3.04e-310,
                ),
                [1.0; 2],
            ),
            ((6.0, -65.5, -38.000_000_027_003_33, 2.041_595_318_758_473e-309), [1.0; 2]),
            ((6.0, -65.999_999_999_999_99, -38.000_000_027_003_33, 5e-324), [1.0; 2]),
            (
                (
                    4.064_866_736_707_209,
                    -9.993_054_714_042_055,
                    -2.247_457_491_141_552,
                    -1.234_289_351_669_373_2e-32,
                ),
                [1.0; 2],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_neg_int_c_minus_a_or_c_minus_b() {
    xsref::assert_cases(
        hyp2f1,
        1e-12,
        &[
            // unlike in xsf: by `hyp2f1_recur` if c - a or c - b is only near a negative integer
            // and -1 < c - a - b < 0, where the recurrence in `a` is estimated as accurate, but
            // isn't. These are 1.18e11, 24.58, 1.86e7, 61.73 and -1.73e13 in xsf (mpmath, Wolfram)
            ((-40.5, 40.9, -0.1, 0.8), 116.439_612_499_602_16),
            ((-25.25, 25.7, -0.3, 0.75), 24.543_627_215_364_04),
            ((-30.5, 31.2, 0.2, 0.85), -15.110_473_882_473_225),
            ((35.6, -35.1, -0.4, 0.7), 74.102_598_993_798_93),
            ((-45.5, 45.99, -0.01, 0.8), -4.645_596_140_460_149),
            // also for x near 1 (mpmath, Wolfram)
            ((-59.25, 70.1, 10.1, 0.999), -1.622_052_617_419_225_7e-11),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_large_parameters() {
    xsref::assert_cases(
        hyp2f1,
        1e-12,
        &[
            // unlike in xsf: the backward recurrence in c for large parameters (references: the
            // direct sum of the power series of the Pfaff transformation in high precision)
            ((35.17, 102.3, 0.0054, -9.74), 1.955_342_940_723_380_9e-60),
            ((658.99, 0.0047, 51.38, -2.72), 0.983_273_621_397_356_7),
            ((-0.5, 692.8, 83.35, -3.98), 5.845_197_863_408_547),
            ((-21.2, -10.2, -1e-8, -0.46), -53_404_320_641.112_48),
            // x << -1: the 1/x transformation (references: its two series summed in high
            // precision)
            ((1.35, 87.4, -32.1, -8478.0), -4.397_527_737_978_469e-6),
            ((-41.6, -16.3, 720.1, -204.7), -1.151_698_277_128_985_8e17),
            ((387.2, -2.01, 1.7, -6264.9), 1_471_625_105_699.610_7),
            ((849.1, -1.54, 55.0, -236.7), 304_675.781_003_058_8),
            // also for a tiny c, whose `ln Gamma(c)` has no second-order error term (Arb)
            ((20.5, 10.25, 1e-200, -1e6), -5.514_252_855_663_787e132),
            // long recurrences, whose solutions oscillate in c (references: Arb), e.g. 1.6e617
            // overflows
            ((-522.3, -123.4, 533.9, -0.9), 5.957_219_702_847_165e-52),
            ((-552.3, -953.1, -55.5, -4.13), f64::INFINITY),
            ((-679.9, -678.6, -28.7, -4.79), f64::NEG_INFINITY),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_large_parameters_symmetric() {
    // unlike in xsf: the backward recurrence in c, for b near a negative integer. With a and b
    // swapped, these were 7.3575092e-14, NaN and -6.95925e-24 (Arb)
    for (input, expected) in [
        ((36.0, -104.0 - 9e-7, 0.0074, 0.66), 7.357_509_219_073_461e-14),
        ((61.0, -193.0 - 2.8e-7, 0.000_107, 0.64), -1.626_123_558_941_129_7e-26),
        ((59.0, -173.0 - 7.6e-9, 0.0274, 0.64), -6.960_243_881_349_578e-24),
    ] {
        let actual = both_orders(hyp2f1)(input);
        xsref::assert_close(actual, [expected; 2], 1e-12, input);
        assert_eq!(actual[0].to_bits(), actual[1].to_bits(), "{input:?}");
    }

    // and in both orders, but less accurate, where xsf gives -3.75e-33 and 2.99e12 (Arb)
    for (input, expected) in [
        ((-206.0 + 5.2e-7, 47.0, 3.6e-7, 0.72), -6.514_961_820_519_327e-38),
        ((142.0, -372.0 + 9.1e-5, 2.1e-6, 0.86), 7.812_813_451_522_689e-90),
    ] {
        let actual = both_orders(hyp2f1)(input);
        xsref::assert_close(actual, [expected; 2], 1e-10, input);
        assert_eq!(actual[0].to_bits(), actual[1].to_bits(), "{input:?}");
    }
}

#[test]
fn test_hyp2f1_f64_large_integer_a_near_integer_b() {
    // unlike in xsf: the 1 - x transformation, for an integer a > 0, where one of its terms is a
    // polynomial. These were 1.7143275e-23, NaN, -1.87323e-22, NaN and NaN, where xsf gives
    // 3.28e21, 7.58e22, 8.07e91, -2.43e20 and 1.04e33 (Arb).
    for (input, expected) in [
        ((94.0, -172.000_005_2, 0.000_69, 0.796), 1.714_327_734_183_920_2e-23),
        ((144.0, -307.0 - 3.2e-8, 1.07, 0.83), -2.798_543_910_807_295e-65),
        ((107.0, -144.0 - 7.3e-6, 0.145, 0.945), -1.871_761_033_753_452_6e-22),
        ((85.0, -171.999_998, 0.0369, 0.8847), -4.884_956_947_532_335e-39),
        ((100.0, -185.000_000_01, 0.0018, 0.866), 1.330_815_061_015_127_8e-34),
    ] {
        let actual = both_orders(hyp2f1)(input);
        xsref::assert_close(actual, [expected; 2], 1e-13, input);
        assert_eq!(actual[0].to_bits(), actual[1].to_bits(), "{input:?}");
    }

    // but not at the cost of the other forms, whose bounds can be smaller where the two terms of
    // the transformation cancel, e.g. for x < -1 (Arb; xsf gives NaN)
    let input = (194.001, 350.0, 55.065, -5.0);
    xsref::assert_close(both_orders(hyp2f1)(input), [-9.278_721_967_709_765e-268; 2], 1e-12, input);
}

#[test]
fn test_hyp2f1_f64_large_parameters_near_log_case() {
    // unlike in xsf: the 1/x and 1 - x transformations for b - a or c - a - b within 1e-3 of an
    // integer, where their two terms cancel. These were NaN, NaN, NaN, 4688.54, 2.89638e-42,
    // -2.16715878e-48, -1.88005587e-30 and NaN, where xsf gives NaN, NaN, NaN, 4.84e3, 1.03e-31,
    // 5.88e-38, -1.88005587e-30 and NaN (Arb).
    for (input, expected) in [
        ((1.07, 3.07 + 2.5e-13, 251.94, -524_766.9), 0.000_131_036_002_073_166_09),
        ((79.25, 85.25 + 4e-12, -27.19, -411.2), 3.918_853_590_964_261e-188),
        ((-312.005, 9.5, -302.505 - 6e-14, 0.999_97), -1.038_538_785_178_233_9e19),
        ((47.25, 1.5, 48.75 - 2.5e-11, 0.999_999_98), 4_688.172_838_647_12),
        ((53.75, 27.75 - 3.5e-11, 0.22, -10.4), 2.896_395_178_110_93e-42),
        ((-68.75, 107.26, 50.51 + 3.6e-11, 0.9976), -2.167_158_642_601_661_3e-48),
        ((115.25, -73.5, 40.75 + 1.8e-6, 0.9998), -1.880_055_697_263_691_3e-30),
        ((46.25, 76.25 + 5e-5, -300.6, -145.7), 5.591_540_566_735_008e-62),
    ] {
        let actual = both_orders(hyp2f1)(input);
        xsref::assert_close(actual, [expected; 2], 1e-13, input);
        assert_eq!(actual[0].to_bits(), actual[1].to_bits(), "{input:?}");
    }
}

#[test]
fn test_hyp2f1_f64_small_parameters_near_log_case() {
    // unlike in xsf: also for small parameters, with c - a - b (for x >= 0.9) or b - a (for
    // x < -2) within 1e-3 of an integer. The first four were NaN, where xsf gives 2.27784513,
    // 4247.41591, -1673017043.2 and 12.27095. The others were -9.186935e-4, 1.31533e19, -883812,
    // 1.3971776e-3 and -64173143.8372, as in xsf except for its 1.31530e19 and -64179200 (Arb).
    xsref::assert_cases(
        both_orders(hyp2f1),
        1e-14,
        &[
            ((0.5, 0.25, 0.750_000_001, 0.999), [2.277_844_918_975_149_3; 2]),
            ((0.5, 2.5, 1.999_999_999_99, 0.9999), [4_247.415_771_798_882; 2]),
            ((0.5, -1.5, -0.999_999_999, 0.999), [-1_673_017_343.073_581; 2]),
            ((0.5, 7.5, 7.999_999_999_99, 0.9999), [12.271_558_655_659_248; 2]),
            ((-8.75, 8.875, 2.125_000_01, 0.985), [-9.192_870_681_661_742e-4; 2]),
            ((-7.5, -7.500_000_000_01, 5.5, -1000.0), [1.314_998_615_206_617_7e19; 2]),
            ((-2.5, -2.500_000_000_01, 5.5, -1000.0), [-883_900.539_293_860_8; 2]),
            ((1.5, 1.499_999_999_99, 5.5, -1000.0), [1.397_157_529_639_970_1e-3; 2]),
            ((-9.25, -9.249_999_999_99, 0.75, -6.5), [-64_173_143.838_225_69; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_near_log_case_subnormal() {
    // b - a or c - a - b within a subnormal of an integer, where that distance underflows in the
    // combined form of `hyp2f1_recur`. Unlike in xsf, the first two aren't NaN (Arb).
    xsref::assert_cases(
        both_orders(hyp2f1),
        1e-12,
        &[
            ((5.4e-323, 7.0, -210.3, -12_265.5), [1.0; 2]),
            ((2.0, 3.5e-323, 275.9, -114_255.8), [1.0; 2]),
            ((4.535e-320, 155.75, 158.75, 0.999_987_6), [1.0; 2]),
            ((1.859_931_117e-315, -79.875, -78.875, 0.999_998_1), [1.0; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_euler_less_accurate() {
    // unlike in xsf: the Euler transformation for c - a - b <= -1, where the error bound of
    // `hyp2f1_recur` shows its result to be less accurate, or it is NaN. These were -1.74008243e44,
    // 9.2789205253e35, 1.41743332e52, 1.02457247e39, NaN and NaN, where xsf gives 2.11e75,
    // 9.27905840e35, 1.60e95, -3.41e97, NaN and NaN (Arb; the last is -2.8e-380).
    xsref::assert_cases(
        hyp2f1,
        1e-12,
        &[
            ((149.0, -58.0 - 1.1e-7, 7.3e-7, 0.87), -1.740_082_505_618_863_8e44),
            ((189.0, -34.0 - 1.1e-8, 1.4e-7, 0.603), 9.278_920_509_129_896e35),
            ((185.0, -72.0 - 1.8e-9, 7.1e-7, 0.862), 1.417_433_100_506_847_6e52),
            ((136.0, -67.0 - 4.1e-7, 9.55e-5, 0.925), 1.024_572_396_591_105_2e39),
            ((9.25, 18.25 - 7.5e-8, -200.97, -90.43), -3.130_221_533_372_943e-5),
            ((241.75, 220.75 + 2.65e-9, -3.67, -46.87), -0.0),
        ],
    );
    // with its power factor split in two, and for a subnormal `a`. These were -1.7311832e-211 and
    // NaN, where xsf gives 0.0 and NaN (Arb).
    xsref::assert_cases(
        hyp2f1,
        1e-11,
        &[
            ((98.0, 124.0 - 1.1e-13, 3.06, -71.03), -1.725_017_797_892_166_1e-211),
            ((1e-323, 1.0, -159.8, -104_073.0), 1.0),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_pfaff_recip_less_accurate() {
    // unlike in xsf: the Pfaff transformation for x < -1 and the 1/x one for x < -2, with large a
    // and b of the same sign, where the error bound of `hyp2f1_recur` shows their result to be
    // less accurate, or it is not finite. These were -9.13e168, 1.16e146 and -inf, as in xsf
    // (Arb).
    xsref::assert_cases(
        hyp2f1,
        1e-9,
        &[
            ((-129.666, -113.666, 56.25, -52.03), 4.791_283_530_597_28e162),
            ((-122.125, -86.125 + 6.9e-5, 78.26, -76.27), -1.531_524_570_886_761_4e144),
            ((-176.9375, -130.9375 + 3.3e-6, -21.0 + 5.2e-8, -35.47), 2.979_197_152_672_975e274),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_psi_expansion_error() {
    // unlike in xsf: the psi function expansion for x > 0.9 and an integer c - a - b has an error
    // estimate, so this is replaced by the result of `hyp2f1_recur`. These were 1.36200088831e-8
    // and 4.8456802331e-31, as in xsf (Arb).
    xsref::assert_cases(
        hyp2f1,
        1e-11,
        &[
            (
                (
                    -61.245_538_520_640_43,
                    52.213_688_621_304_07,
                    0.968_150_100_663_642_4,
                    0.957_677_717_016_758_5,
                ),
                1.362_000_886_533_284_2e-8,
            ),
            (
                (
                    -29.096_463_013_348_03,
                    81.222_637_166_243_06,
                    71.126_174_152_895_03,
                    0.912_150_259_055_036_1,
                ),
                4.845_680_233_889_792e-31,
            ),
        ],
    );
    // and for the Pfaff transformation for x < -1, where these were -1.94e102, -1.95e210 and 0 (as
    // its factors underflow), while xsf gives -1.96e102, inf and 0 (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-9,
        &[
            ((-138.75, -85.75, 31.625, -13.86), 1.476_521_363_124_945_4e100),
            ((-127.75, -164.75 - 2.8e-14, 1.0 + 8.9e-9, -25.89), 3.311_772_741_737_614_5e207),
            ((-161.75, -108.75, 63.125, -14.8), 5.121_708_481_485_257e107),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_huge_c() {
    // unlike in xsf: these were NaN or inf (Arb, or the limit 1)
    let inputs = [
        (1.3, 6.5, f64::INFINITY, 0.999),
        (1.3, 6.5, f64::INFINITY, 1.0),
        (1.3, 6.5, f64::INFINITY, -3.0),
        (1.3, 6.5, f64::INFINITY, 2.0),
        (1.3, 6.5, 1e300, 0.999),
        (100_000_000.5, 1_000_000_000.5, 1e17, 0.95),
    ];
    let (tx, rx) = mpsc::channel();
    thread::spawn(move || tx.send(inputs.map(hyp2f1)).unwrap());
    let actual = rx.recv_timeout(Duration::from_secs(10)).unwrap();
    let expected = [1.0, 1.0, 1.0, 1.0, 1.0, 2.585_709_685_660_995_7];
    xsref::assert_close(actual, expected, 1e-15, inputs);

    // Arb Pfaff sums with Euler-integral remainder bounds, at the exact f64 inputs (#2513); the
    // last overflows (9.999_999_998_651_816e361).
    xsref::assert_cases(
        hyp2f1,
        2e-15,
        &[
            ((1e17 - 16.0, 16.5, 1e17, 0.9999), 9.999_999_999_754_198e65),
            ((1e15 - 30.0, 2.5, 1e15, 0.99999), 3_162_277_636_487.513),
            ((1e12 - 24.0, 30.0, 1e12, 0.99999), 9.999_280_036_463_874e149),
            ((1e10 - 16.0, 16.5, 1e10, 0.9999), 9.997_360_656_596_058e65),
            ((25.07, 1e17 - 16.0, 1e17, -0.75), 8.073_021_692_215_634e-7),
            ((1e17 - 16.0, 0.5, 1e17, 0.9999), 99.999_999_999_925_52),
            ((1e17 - 16.0, 90.5, 1e17, 0.9999), f64::INFINITY),
        ],
    );

    // Arb at the exact f64 inputs: 2F1, or the defining series for the second (with a geometric
    // tail bound) and the third (a quadratic).
    xsref::assert_cases(
        hyp2f1,
        2e-15,
        &[
            ((1.5e16, 5e15, 2e16, -1e-16), 0.687_289_278_790_972_2),
            ((1e17 - 16.0, -1e17, 1e17, -1e-17), E),
            ((1.000_01e308, -2.0, 1e308, 0.9999), 8.100_180_001_006_076e-9),
            ((2.0 * DENORM_MIN, 10.0, DENORM_MIN, -0.1), -0.228_913_421_140_936_54),
        ],
    );
    // correctly rounded (Arb, the degree-one Pfaff reduction)
    let c = 2.0_f64.powi(50);
    assert_eq!(xsf::hyp2f1(c + 1.0, -2.5, c, -0.5), 2.755_675_960_631_077_4);
}

#[test]
fn test_hyp2f1_f64_huge_c_at_1() {
    // unlike in xsf: these are NaN in xsf, as `Gamma(c)` overflows in `F(a, b; c; 1)`
    // (DLMF 15.4.20; Arb)
    let inputs = [
        (1.3, 6.5, 1e17, 1.0),
        (1.3, 6.5, 1e300, 1.0),
        (200.0, 0.5, 300.0, 1.0),
        (17.5, 250.5, 312.0, 1.0),
        (6.9e16, -469.5, 1.65e17, 1.0),
        // a term with an overflowing denominator, and a slowly decaying series (d = 2.7e-14,
        // 0 in xsf)
        (6e153, 6e153, 1e308, 1.0),
        (1e-15, 179.999_999_999_999_97, 180.0, 1.0),
        // a sum close to `f64::MAX`, an overflowing `a b`, and an underflowing `a / c`
        (1_946.607_092_231_488_2, 5_848_583_033.383_596, 19_141_581_561.342_18, 1.0),
        (2e154, 2e154, 1e308, 1.0),
        (1e-16, 2e307, 1e308, 1.0),
    ];
    let expected = [
        1.0,
        1.0,
        1.736_405_723_697_015_8,
        24_384_542_401_255.008,
        3.695_150_263_060_27e-111,
        1.433_329_414_560_340_4,
        1.036_467_456_652_845,
        1.797_693_134_862_289e308,
        54.598_150_033_144_25,
        1.0,
    ];
    xsref::assert_close(inputs.map(hyp2f1), expected, 1e-13, inputs);
    // overflows (+inf for both in xsf)
    let c = 5.967_056_889_428_375e-309;
    assert_eq!(xsf::hyp2f1(-1.25, 1.125, c, 1.0), f64::INFINITY);
    assert_eq!(xsf::hyp2f1(-1.25, 1.125, -c, 1.0), f64::NEG_INFINITY);
    // symmetric in a and b, also for equal |a| and |b|
    let (a, c) = (190.513_976_388_490_14, 19_977.707_966_310_958);
    assert_eq!(xsf::hyp2f1(a, -a, c, 1.0), xsf::hyp2f1(-a, a, c, 1.0));
}

#[test]
fn test_hyp2f1_f64_psi_expansion_overflow() {
    // unlike in xsf: these were NaN, as the Gamma functions in the psi function expansion for
    // x > 0.9 and integer c - a - b over- or underflow (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-15,
        &[
            ((1.3, 6.5, 107.8, 0.95), 1.080_572_289_607_784_4),
            ((-1.5, -1.5, 110.0, 0.99), 1.020_272_592_726_024_6),
            ((0.25, 20.5, 283.75, 0.95), 1.017_973_915_497_389_6),
            ((20.5, 30.5, 10_051.0, 0.95), 1.061_033_031_294_106_8),
        ],
    );

    // but a correct overflow (to 3.96e320) is kept
    assert_eq!(xsf::hyp2f1(6.5, 6.5, 1e-300, 0.95), f64::INFINITY);
}

#[test]
fn test_hyp2f1_f64_ams55_15_3_6_gamma_range() {
    // unlike in xsf: these were 1, NaN, NaN and NaN, as a factor of AMS55 #15.3.6 left the normal
    // range, e.g. `Gamma(-d) / (Gamma(a) Gamma(b))` for a tiny `b`, or `Gamma(c)` (Arb)
    xsref::assert_cases(
        hyp2f1,
        5e-13,
        &[
            ((211.205, 4.1e-92, 141.983, 0.9992), 3.803_424_824_536_675e64),
            ((90.5, 1e-180, 1.25, 0.99999), 5.865_541_318_634_591e263),
            ((26.5, -508.5, 590.5, 0.999_999), 5.295_559_383_862_064_7e-8),
            ((-1.5, -693.5, -176.25, 0.999_999_97), 5.041_937_663_630_442),
        ],
    );

    // but not at a pole of `Gamma(c - a - b)` (this gave -inf), where `hyp2f1_recur` overflows
    // to inf, as the true value does (Arb)
    assert_eq!(xsf::hyp2f1(1e5, 7.5, 21.5, 0.95), f64::INFINITY);
    // and here an inner series fails (this gave -3.96e59), but `hyp2f1_recur` does not (Arb)
    let input = (862.559, -310.305, 906.676, 0.999_993_238);
    xsref::assert_close(hyp2f1(input), 2.416_601_765_882_886e-243, 1e-14, input);
}

#[test]
fn test_hyp2f1_f64_psi_expansion_near_int() {
    // unlike in xsf: c - a - b (or b - a for x < -1) within 1e-13 of an integer cancelled in
    // AMS55 #15.3.6, which gave 573, -1.03, -1.33e14, 5.23345 and 3.49e-4 (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-12,
        &[
            ((7.5, 2.5 - 1e-14, 10.0, 0.999), 465.329_511_494_182_9),
            ((-12.5, 23.0 - 1e-14, 5.5, 0.95), 0.066_364_450_275_830_67),
            ((-2.5, 2.5, 1e-14, 0.99), -113_060_171_546_044.02),
            ((1.5, 4.5 - 1e-14, 8.0, 0.999), 5.233_384_708_085_254),
            ((3.0, 3.0 - 1e-14, 50.7, -1000.0), 7.920_150_150_695_394e-5),
        ],
    );

    // but the power series is tried first (the psi function expansion gives 6.746770e-4)
    let input = (7.5, 10.5 - 1e-13, 50.7, -10.0);
    xsref::assert_close(hyp2f1(input), 6.746_767_352_078_354e-4, 1e-14, input);
}

#[test]
fn test_hyp2f1_f64_psi_expansion_int() {
    // unlike in xsf: the power series is also tried first if c - a - b is an integer, here after
    // Pfaff, where the psi function expansion gave 6.7467671e-4, 2.0396740e-3, 0.1223477772 and
    // 0.358811271431 (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-14,
        &[
            ((7.5, 10.5, 50.7, -10.0), 6.746_767_352_078e-4),
            ((7.5, 8.5, 50.7, -10.0), 2.039_673_789_485_802e-3),
            ((3.0, 6.0, 50.7, -10.0), 0.122_347_777_162_347_68),
            ((1.5, 5.5, 50.7, -10.0), 0.358_811_271_434_322),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_huge_c_minus_1_lt_c_minus_a_minus_b_lt_0() {
    // unlike in xsf: the recurrence on c overflowed the stack for |c| >= 2^53, or was wrong
    // (6.78e137 for the last) (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-13,
        &[
            ((1e17 + 16.0, -15.5, 1e17, 0.5), 2.157_918_643_757_769e-5),
            ((1e17 + 16.0, -15.5, 1e17, 0.95), 6.823_937_919_615_83e-21),
            ((1e17 - 96.0, 96.5, 1e17, -0.1), 1.012_991_688_969_088_8e-4),
            ((1e17 - 96.0, 96.5, 1e17, 0.7), 2.869_451_704_379_998e50),
            ((1e16 - 1000.0, 1000.9, 1e16, -0.3), 8.997_019_796_944_917e-115),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_large_c() {
    // The recurrence on c recursed forever when c + (2 - round(c - a - b)) rounded to c.
    assert!(xsf::hyp2f1(1e17, 0.5, 1e17, f64::NAN).is_nan());
    assert_eq!(xsf::hyp2f1(1e17 - 1e7, 1e7 + 0.5, 1e17, 0.5), f64::INFINITY);
}

#[test]
fn test_hyp2f1_f64_tiny_c_or_c_minus_a() {
    // unlike in xsf: tiny c and c - a were treated as 0, which gave 2, inf, NaN, 1.0 and
    // 1.0000000000000023e-5 (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-14,
        &[
            ((-1e-30, 1.0, 1e-17, 0.5), 0.999_999_999_999_9),
            ((5.2, 12.5, -1e-17, 0.6), -5.650_224_541_964_126e27),
            ((12.5, 0.3, 1e-15, 0.2), 6.795_217_861_653_541e15),
            ((1e-14, -1.5, 1e-17, -1.5), 2_953.847_075_210_480_4),
            ((-0.4, -2.5, -0.400_000_000_000_09, 0.99), 1.000_000_042_269_799_7e-5),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_tiny_negative_c_large_parameters() {
    // unlike in xsf, where a tiny negative c counts as the integer 0 (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-13,
        &[
            ((28.5, 32.25, -6.5e-267, -1.85), -4.619_620_997_681_311e252),
            ((-44.5, 46.25, -3.5e-103, 0.6), -2.351_118_090_908_530_3e103),
            ((41.25, 47.5, -9e-292, -8.75), 7.447_544_914_471_166e247),
            ((-17.5, 37.25, -6e-271, -9.75), -6.278_839_855_668_874e302),
            ((44.75, -32.5, -3e-234, 0.83), -6.149_027_963_048_359e238),
            ((-33.5, 23.25, -8e-16, 0.79), 302_521_514_418.673_6),
            ((-40.5, -47.25, -4.5e-193, -1.8), -3.702_964_233_045_192e212),
            // and where the inner function of the Euler transformation overflows
            ((60.0, 2.5e-6, -2e-266, -7.7e4), 1.249_950_267_344_792e260),
            ((43.0, 9.25, -2.5e-285, -600.0), -2.981_261_708_812_470_7e249),
            ((-15.5, 38.0, -3.5e-257, -23.5), -7.762_342_418_664_52e291),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_euler_pow_underflow() {
    // unlike in xsf: (1 - x)^(c - a - b) under- or overflowed in the Euler transformation, which
    // gave 0, 0, 0, 0 and inf (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-12,
        &[
            ((9.7, 23.71, -20.7, -1e6), 2.339_902_740_854_614e-57),
            ((0.5, 3.7, 0.7, -1e100), 1.643_323_996_265_172_4e-51),
            ((0.5, 9.7, -5.5, -1e30), 2.444_777_663_146_785_3e-287),
            ((2.5, 50.7, 20.37, -1e10), 8.912_118_823_854_448e-27),
            (
                (3.0, 20.37, 4.000_000_000_000_001, 0.999_999_999_999_999_9),
                1.699_790_832_401_936_6e308,
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_euler_both_out_of_range() {
    // Arb; both factors of the Euler transformation leave the normal range here
    xsref::assert_cases(
        hyp2f1,
        1e-13,
        &[
            ((14.5, 1e-290, -368.7, -135.0), 1.0),
            ((97.0, 1e-240, -16.1, -7.7e5), 1.0),
            ((4.1, -6.5e-8, -68.9, -1.25e7), 1.000_001_498_528_907_5),
            ((-1.5e-9, 932.0, 8.5, -56.8), 1.000_000_013_194_575_4),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_huge_negative_x_overflow() {
    // Arb at the exact f64 inputs.
    xsref::assert_cases(
        both_orders(hyp2f1),
        2e-15,
        &[
            ((3e-13, 1.5, -2.51, -1e100), [0.999_999_999_931_213_8; 2]),
            ((-0.54, 2.2, -3.6, -1e150), [1.379_932_740_447_489e80; 2]),
            ((0.77, 6.6, -5.3, -1e100), [-2.865_417_975_949_095_4e-78; 2]),
            ((-1.67, -0.375, -3.74, -1e100), [9.178_951_487_926_84e164; 2]),
            ((1e-20, -0.1, -2.5, -1e300), [81_163_887_439.346_82; 2]),
        ],
    );
    // Arb exceeds f64::MAX.
    assert_eq!(both_orders(hyp2f1)((-4.9, -2.7, -4.3, -1e150)), [f64::INFINITY; 2]);
}

#[test]
fn test_hyp2f1_f64_euler_inner_overflow() {
    // Arb; the inner function of the Euler transformation overflows here, but its product with
    // (1 - x)^(c - a - b) doesn't
    xsref::assert_cases(
        hyp2f1,
        1e-13,
        &[
            ((21.0, 43.0, 1e-276, -24.0), -3.248_055_641_674_947_7e228),
            ((0.5, 20.0, 1e-233, -7.5e4), -2.347_637_291_530_230_8e229),
            ((-15.5, 48.0, 5e-261, -78.0), 1.281_349_226_923_448_9e305),
            ((34.0, -1.25, 2e-278, -1.7e4), 8.831_616_558_293_24e284),
            // also where (1 - x)^(c - a - b) underflows
            ((47.0, 43.0, 2e-237, -3000.0), -1.238_995_047_182_927e80),
            // also where the rounding of 1 - x matters
            ((1e14, 10.0, 1e-300, -1e-12), 3.787_960_193_849_875e270),
            // also where that product is small, and the polynomial that the inner function is
            // rounded to lacks the dominant part of the result
            ((22.0, 4098.5, 1e-189, -8e4), 5.393_827_268_558_922e-167),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_nan_if_lost() {
    // unlike in xsf: NaN if both error estimates say that no digit is correct (no input is known to
    // reach this, as `hyp2f1_recur` bounds the errors of those below), where xsf gives 6.75e10 and
    // -2.81e238 (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-13,
        &[
            (
                (-7.000_000_000_000_021, -208.513_348_904_413_08, 0.5, 0.471_817_095_982_536_96),
                119_399_279_643.698_67,
            ),
            (
                (-17.000_000_000_000_007, 738.317_738_730_952_2, -128.5, -0.362_556_171_941_935_9),
                -210.050_825_314_093_3,
            ),
        ],
    );
    // and these, which were 7.7e149, 2.4e7, -5.6e85 and 7.5e-4 (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-13,
        &[
            ((6.08e-26, -908.762, -19.967, 0.5), 1.0),
            ((-50.7, 0.1, 344.3, -1.0), 1.016_019_727_590_008),
            ((1e-14, -1500.5, 0.7, 0.2), 0.999_999_999_999_930_7),
            ((90.0, -90.0, 180.7, 0.8), 3.771_813_135_532_291e-17),
        ],
    );
    // a series that doesn't converge is estimated as 1, but this is accurate (Arb)
    let input = (-8.999_999_999_999_99, 4.0, 2.5, -1.0);
    xsref::assert_close(hyp2f1(input), 2_246.910_399_198_305_6, 1e-13, input);
}

#[test]
fn test_hyp2f1_f64_nan_if_err_above_1() {
    // NaN if the error estimate with the recurrences in `a` is above 1 (no input is known to reach
    // this, as `hyp2f1_recur` bounds the errors of those below), but not for a polynomial, here
    // T_10 near a root, which is accurate in absolute terms (Arb)
    let actual = xsf::eval_chebyshev_t(10.0, -FRAC_1_SQRT_2);
    assert!((actual - 6.835_808_657_661_923e-16).abs() < 1e-15);
    // and `hyp2f1_recur` bounds its error for these (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-14,
        &[
            ((29.0, -29.1, 0.18, 0.86), 9.595_688_178_599_744),
            ((-38.9, 34.5, -0.07, 0.885), 0.802_925_766_046_597_9),
            ((-0.15, -45.9, 51.0, -0.94), 0.783_576_573_101_434_1),
        ],
    );
    // and these, which were NaN in one order of a and b, where xsf gives -2.29e82 and 1.03e-13
    // (Arb)
    for (input, expected) in [
        ((640.0, -128.04, -9.5, 0.4248), 1.621_532_650_837_629_3e79),
        ((-688.5, 147.62, -28.5, 0.3898), -1.825_420_437_271_943_6e-18),
    ] {
        let actual = both_orders(hyp2f1)(input);
        xsref::assert_close(actual, [expected; 2], 1e-12, input);
        assert_eq!(actual[0].to_bits(), actual[1].to_bits(), "{input:?}");
    }
}

#[test]
fn test_hyp2f1_f64_large_opposite_signs() {
    // unlike in xsf: the 1 - x transformation if 0 < x < 1, and the 1/(1 - x) transformation if
    // x < 0 (with a and b of the same sign then), where the Pfaff and Euler forms cancel
    // (references: Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-12,
        &[
            ((-975.2, 241.4, 0.00135, 0.39), -1.469_500_580_590_125_3e-75),
            ((-880.55, -75.65, 0.091, -0.472), 8.556_925_324_233_141e83),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_large_c_lt_0() {
    // unlike in xsf: the backward recurrence in c from start values by other forms, if those of
    // its own form lose precision (references: Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-12,
        &[
            ((758.1, 7.7, -151.2, -0.3), -8_553.508_491_012_49),
            ((16.1, 428.5, -230.7, -0.91), -1_050_587.466_964_691_6),
            ((-559.7, 42.4, -136.1, 0.27), -2.046_272_877_671_090_4e24),
        ],
    );

    // from the start values at c + 1 and c + 2, which only help since the other forms nearly
    // succeeded (reference: Arb)
    let input = (130.25, 125.25, 1.96, -145.46);
    xsref::assert_close(hyp2f1(input), -3.043_786_288_636_934_7e-280, 1e-12, input);
}

#[test]
fn test_hyp2f1_f64_large_c_lt_0_second_solution() {
    // unlike in xsf: for c < 0, from the second solution at 0 and one term of the 1/x
    // transformation (or of the 1 - x transformation if 0 < x < 1), since the other term loses
    // precision; xsf gives 8.29e102, 6.42e201, NaN and NaN (references: Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-12,
        &[
            ((-404.0, -124.75, -561.75, -8.25), -3.962_625_779_100_878e105),
            ((-390.0, -183.25, -671.25, -22.5), 2.525_038_208_734_701_5e202),
            ((-342.5, -186.25, -639.75, -36.25), -1.322_092_032_643_801_3e232),
            ((761.5, 211.5, -483.25, 0.04), 3.140_497_898_387_16e-6),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_large_near_1() {
    // unlike in xsf: the 1 - x transformation of `hyp2f1_recur` for x >= 0.9, e.g. these were
    // -1.83e6, inf and NaN (references: Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-12,
        &[
            ((40.1, -133.3, -38.6, 0.901), 43.700_421_521_573_67),
            ((-18.5, 75.0, 172.4, 0.901), 1.614_794_417_233_753e-4),
            ((-2.9, -667.5, 1.8, 1.0 - 1e-14), 9_480_012.959_767_725),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_large_integer_b_minus_a() {
    // unlike in xsf: the log case of the 1/x transformation of `hyp2f1_recur` if b - a is an
    // integer, e.g. the first was NaN (references: Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-12,
        &[
            ((12.5, 812.5, 300.25, -25_000.0), 3.490_725_745_476_049e-61),
            ((25.0, 25.0, -0.5, -1e6), -8.873_628_661_650_908e-148),
            ((1.5, -50.5, 2.25, -100.0), 1.101_295_428_271_828_5e100),
            ((-40.5, -20.5, 2.25, -100.0), -2.154_549_921_333_831e66),
            ((25.5, 26.5, 27.25, -100.0), 7.125_787_400_134_933e-51),
            // and of the 1 - x transformation near x = 1 if c - a - b is an integer (Arb)
            ((-151.265_625, -167.078_125, -314.343_75, 0.996), 1.867_105_850_532_836e-91),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_large_polynomials() {
    // unlike in xsf: the recurrence in the degree, since the series cancel (references: Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-12,
        &[
            ((-522.0, -123.5, 533.5, -0.9), 6.485_127_939_853_472_5e-52),
            ((-522.0, -123.5, 533.5, -0.5), -4.200_865_766_102_724e-45),
            ((-3.75, 10_675.75, -0.25, -5600.0), -2.143_761_498_506_179_6e29),
        ],
    );

    // but their sums first, which are more accurate if their terms have one sign, e.g. this was
    // inf (Arb)
    let input = (-193.25, -361.875, -784.25, -8.5);
    xsref::assert_close(hyp2f1(input), 5.602_051_816_485_101e124, 1e-14, input);

    // and in double-double if those and the recurrences are inaccurate, e.g. near a root, where
    // these were -3.5662163414410e-9, -3.4478745961026 and -388.081847556425 (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-15,
        &[
            (
                (-8.0, 18.016_500_331_508_873, 10.805_295_997_850_628, 0.908_756_475_07),
                -3.566_216_341_442_087e-9,
            ),
            (
                (
                    15.695_195_439_032_172,
                    -283.0,
                    -1.239_002_148_045_167_6,
                    0.022_551_819_176_619_81,
                ),
                -3.447_874_596_102_943_6,
            ),
            (
                (
                    -4.999_999_999_790_708,
                    -270.0,
                    -0.418_468_928_086_676_85,
                    -0.026_109_555_998_151_627,
                ),
                -388.081_847_556_405_76,
            ),
        ],
    );
    // but not where the low word of `1 / (1 - x)` is subnormal and so inexact, where that gave
    // 1.3e-4 and 1.3e-8 (exact)
    let input = (-7.692_307_692_292_307e-308, -1.0, 10.0, -1.3e308);
    xsref::assert_close(hyp2f1(input), 1.999_956_492_953_669_5e-12, 1e-6, input);
    let input = (-6.666_666_653_333_333e-306, -1.0, 100.0, -1.5e307);
    xsref::assert_close(hyp2f1(input), 2.000_000_054_253_873e-9, 1e-9, input);
}

#[test]
fn test_hyp2f1_f64_large_polynomials_in_1_over_x() {
    // unlike in xsf: the polynomial in 1/x, i.e. the term of the 1/x transformation that is left
    // for an integer a <= 0, e.g. these were 1.717382430e38, 6.50e50 and 7.6598e35 (references:
    // Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-12,
        &[
            ((-390.0, -60.3187, -547.357, -4.72131), 1.717_382_032_883_699_5e38),
            ((-315.0, -71.5, -426.5, -5.75), 6.196_191_652_916_035_5e50),
            ((-253.0, -50.75, -446.5, -7.5), 7.661_996_786_019_798e35),
            // and for an integer c - b <= 0, also with 0 < x < 1 (in 1 - 1/x), e.g. these were NaN
            // and 1.057e-11 (Arb)
            ((-177.375, -108.5, -208.5, -18.25), 6.812_936_622_801_884e131),
            ((-9.75, -958.25, -1022.25, 0.987), 6.764_515_364_329_936e-12),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_large_polynomials_fallback() {
    // unlike in xsf: the result of `hyp2f1_recur` above its tolerance if the other methods are
    // worse, e.g. these were -3.97e161, 1.30e11, -4.37e70 and 1.3003887417e7 (references: Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-12,
        &[
            ((-578.0, 43.03, -211.37, -0.07), 5.727_126_898_619_048e-4),
            ((-155.0, -13.11, -268.18, -5.78), -6_321_179_103.061_271),
            ((-405.0, 284.75, -356.78, -0.16), 3.088_344_341_495_295_5e-21),
            ((-102.0, -11.3, -173.19, -5.63), 13_003_890.426_056_918),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_recur_fallback() {
    // unlike in xsf: also for non-polynomials, e.g. these were NaN, NaN and -5.62543958e-4, as the
    // recurrence in `a` loses most digits (references: Arb, Wolfram)
    xsref::assert_cases(
        hyp2f1,
        1e-11,
        &[
            ((-43.53, 28.38, 0.850_66, 0.8976), -7.920_164_213_871_762e-10),
            ((-58.8, 58.95, 29.1511, 0.883), 1.473_319_142_367_457_4e-34),
            ((-39.4122, 29.003_22, -0.466_54, 0.506_55), -5.625_453_919_713_718e-4),
        ],
    );

    // and these were 9.47e-62 and 3.62e16 in xsf, and NaN before (Arb, Wolfram)
    xsref::assert_cases(
        hyp2f1,
        1e-9,
        &[
            ((702.2, 161.2, 0.1188, -0.4165), 1.176_016_677_157_160_2e-64),
            ((198.4, 38.54, -105.4, -0.5366), -7_416_153_466.305_625),
        ],
    );
}

#[test]
fn test_hyp2f1_just_below_one() {
    let x = 1.0_f64.next_down();
    // Arb at the exact binary64 inputs.
    for (a, b, c, expected) in [
        (1.0, 1.0, 1.5, 149_078_412.432_395_1),
        (0.5, 0.5, 1.0, 12.576_229_208_701_141),
        (10.0, 12.0, 0.25, f64::INFINITY),
    ] {
        xsref::assert_close(xsf::hyp2f1(a, b, c, x), expected, 6e-15, (a, b, c));
        let parts = hyp2f1_parts((a, b, c, c64(x, 0.0)));
        xsref::assert_close(parts, [expected, 0.0], 6e-15, (a, b, c));
    }
}

#[test]
fn test_hyp2f1_c64_real_neighbors_of_one() {
    // Arb at the exact binary64 inputs, conjugated for the upper lip.
    let below = c64(1.0_f64.next_down(), 0.0);
    let above = 1.0_f64.next_up();
    xsref::assert_cases(
        hyp2f1_parts,
        6e-15,
        &[
            ((-1.313, 2.313, 1.0, below), [8.551_340_315_428_199, 0.0]),
            ((0.5, 0.5, below.re, below), [12.576_229_208_701_164, 0.0]),
            ((0.25, 0.5, 0.625, below), [165.295_244_317_223_25, 0.0]),
            ((0.5, 0.5, 1.0, c64(above, 0.0)), [12.355_593_608_548_489, 1.0]),
            ((0.5, 0.5, 1.0, c64(above, -0.0)), [12.355_593_608_548_489, -1.0]),
            (
                (1.5, 1.5, 1.0, c64(above, 0.0)),
                [2.582_436_596_988_554_6e31, 0.124_999_999_999_999_99],
            ),
            (
                (1.5, 1.5, 1.0, c64(above, -0.0)),
                [2.582_436_596_988_554_6e31, -0.124_999_999_999_999_99],
            ),
            ((1e-310, 1e-310, 2e-310, below), [1.0, 0.0]),
            ((508.5, 508.5, 1017.0, below), [f64::INFINITY, 0.0]),
            ((510.0, 510.0, 1020.0, below), [f64::INFINITY, 0.0]),
        ],
    );
    // Arb near the two ends of the binary64 exponent range.
    xsref::assert_cases(
        |a| hyp2f1_parts((a, a, 2.0 * a, below)),
        2e-12,
        &[
            (-515.4, [-2.071_613_625_956_502_7e-308, 0.0]),
            (508.4, [1.797_679_583_786_922_3e308, 0.0]),
        ],
    );
}

#[test]
fn test_hyp2f1_gauss_sum_at_1() {
    // The excess c - a - b is positive in every case. The fourth c - a rounds to -1.
    // References: Arb on the exact binary64 arguments.
    let tiny = f64::from_bits(1 << 44); // 2^-1030
    for ((a, b, c), expected) in [
        ((0.1, 1.0, 1.1), 1.200_959_900_632_133_2e15),
        ((0.1, 1.0, 1.100_000_000_000_000_3), 3.275_345_183_542_189_4e14),
        ((-1.0 + f64::EPSILON / 2.0, 1.0 + f64::EPSILON, 1.0), -2.220_446_049_250_313_6e-16),
        ((1.75, -1.25, 0.75 - f64::EPSILON / 2.0), 4.932_590_933_657_687e-16),
        ((1.750_000_000_002, -1.25, 0.75 - f64::EPSILON / 2.0), 8.886_062_567_066_966e-12),
        ((171.125, -170.999_999_999_999_97, 0.125_000_000_000_031_97), -6_099.234_743_153_951),
        ((2.0_f64.powi(-600), -2.0_f64.powi(-600), 2.0_f64.powi(-1000)), -2.0_f64.powi(800)),
        ((tiny, tiny, 3.0 * tiny), 4.0 / 3.0),
    ] {
        for (a, b) in [(a, b), (b, a)] {
            let real = xsf::hyp2f1(a, b, c, 1.0);
            xsref::assert_close(real, expected, 5e-15, (a, b, c));
            for im in [0.0, -0.0] {
                let complex = xsf::hyp2f1(a, b, c, c64(1.0, im));
                assert_eq!(complex.re, real);
                assert_eq!(complex.im.to_bits(), 0);
            }
            assert_eq!(xsf::hyppfq([a, b], [c], 1.0), Some(real));
        }
    }

    // A denominator Gamma overflows, but its subnormal reciprocal gives a normal product (Arb).
    for (a, b) in [(-77.875, 99.5), (99.5, -77.875)] {
        let y = xsf::hyp2f1(a, b, 100.5, 1.0);
        xsref::assert_close(y, 2.503_849_398_065_287e-52, 5e-15, (a, b));
    }

    // A true pole of a denominator gamma function gives zero.
    assert_eq!(xsf::hyp2f1(1.75, -1.25, 0.75, 1.0).to_bits(), (-0.0_f64).to_bits());
    for im in [0.0_f64, -0.0] {
        let y = xsf::hyp2f1(1.75, -1.25, 0.75, c64(1.0, im));
        assert_eq!(y.re.to_bits(), im.to_bits());
        assert_eq!(y.im.to_bits(), 0);
    }

    // A nonzero negative result can also round to -0.
    let y = xsf::hyp2f1(1_200.000_01, -401.25, 800.0, c64(1.0, 0.0));
    assert_eq!(y.re.to_bits(), (-0.0_f64).to_bits());
}

#[test]
fn test_hyp2f1_f64_divergent_at_1() {
    // unlike in xsf: the sign of the limit x -> 1- for c - a - b <= 0 (DLMF 15.4.21, 15.4.23; Arb
    // at x = 1 - 2^-3000), where xsf has +inf for the first two and NaN for the last two
    let inf = f64::INFINITY;
    let inputs = [
        (-2.109, 0.891, -1.723, 1.0),
        (1.5, -0.5, 1.0, 1.0),
        (2.5, -1.5, 1.0, 1.0),
        (-2.5, 7.5, 3.5, 1.0),
        (202.75, 102.25, 303.0, 1.0),
        (-99.25, -44.5, -231.875, 1.0),
    ];
    xsref::assert_close(inputs.map(hyp2f1), [-inf, -inf, inf, -inf, inf, -inf], 0.0, inputs);
    // The excess is tiny and negative for the first case, and overflows for the second.
    for (a, b, c) in [(-1.0 + f64::EPSILON / 2.0, 2.0, 1.0), (1e308, 1e308, -0.5)] {
        for (a, b) in [(a, b), (b, a)] {
            assert_eq!(xsf::hyp2f1(a, b, c, 1.0), -inf);
            assert_eq!(xsf::hyp2f1(a, b, c, c64(1.0, 0.0)), c64(inf, 0.0));
        }
    }
    // +inf at a non-positive integer c, as for x < 1
    assert_eq!(xsf::hyp2f1(0.5, 0.5, -3.0, 1.0), inf);
    assert_eq!(xsf::hyp2f1(0.5, 0.5, -3.0, 0.5), inf);
}

#[test]
fn test_hyp2f1_f64_near_polynomial() {
    // unlike in xsf: not the polynomial if a, b, c - a or c - b is only near a negative integer,
    // e.g. c - a = -58 - 5e-15 for the first. These are 3.35e11, NaN, NaN, 4.6e49, -inf and
    // -3.95e-6 in xsf (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-13,
        &[
            ((65.9, -57.6, 7.9, 0.861), -5.460_690_518_245_093e-10),
            ((8.8, 5.6, 2.8, -233.9), -7.659_905_486_275_666e-18),
            ((-3.000_000_000_000_001, 9.8, 7.0, -1.45), 26.565_667_750_000_028),
            ((97.7, -11.000_000_000_000_002, -27.3, -0.649), -11_568.209_528_386_858),
            ((-6.2, 3.4, -8.2, -4.4), 0.005_964_933_841_297_133),
            ((-49.6, -83.999_999_999_999_94, -91.2, 0.773), 1.981_179_670_464_318_1e-29),
        ],
    );
    // Arb at the original f64 inputs near polynomial roots.
    // xsf gives -4975, 1.67e-26, 6.23e-26 and -5.01e-17.
    let delta = 9.95e-14;
    xsref::assert_cases(
        hyp2f1,
        1e-13,
        &[
            ((-67.0 - delta, -34.8, -50.4, 0.5), -8.141_015_972_674_797e-28),
            ((-45.0 + delta, -107.2, -75.6, 0.5), 1.416_755_282_367_372e-33),
            ((-41.0 - delta, -101.2, -70.6, 0.5), -5.475_834_168_385_59e-32),
            ((-83.0 + delta, -113.0, -97.5, 0.5), 1.803_009_388_924_146_4e-42),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_tiny_c_integer_b() {
    // unlike in xsf: c - b = -n + c is only near a negative integer, where the polynomial misses
    // the tail of the series. These are inf in xsf (Arb).
    xsref::assert_cases(
        hyp2f1,
        1e-12,
        &[
            ((41.5, 4.0, -1.6e-154, -35_557.0), 6.500_894_648_275_649_5e-24),
            ((-42.25, 9.0, -1.5e-14, 0.9998), -2.692_035_181_549_083_2e-9),
            ((15.0, -34.25, -1e-15, 0.97), 7.064_137_056_127_026e-5),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_just_below_1() {
    // unlike in xsf: x within 1e-13 below 1 is not x = 1, where xsf gives inf for c - a - b <= 0
    // (the first three and the last) and the value at 1 else, here 32.27, 440.5 and -7.106 (Arb)
    let x = 0.999_999_999_999_99;
    xsref::assert_cases(
        hyp2f1,
        1e-13,
        &[
            ((0.5, 0.7, 1.0, x), 1_258.099_570_916_464),
            ((0.5, 0.7, 1.0, 0.999_999_999_999_999_9), 3_095.910_120_747_267_7),
            ((-2.109, 0.891, -1.723, x), -11_864_866.701_448_103),
            ((0.5, 0.49, 1.0, x), 9.532_032_686_970_835),
            ((1.5, 2.25, 3.76, x), 115.683_428_221_038_92),
            ((0.81, -0.04, 0.775, 0.999_999_999_999_997_6), -0.256_813_810_821_179_77),
            ((-3.5, 1.25, -2.5, x), -44_263.439_899_139_13),
        ],
    );
    // but x = 1 is: Gauss's sum (DLMF 15.4.20) for c - a - b > 0, and the limit else
    let input = (0.5, 0.2, 1.0, 1.0);
    xsref::assert_close(hyp2f1(input), 1.449_724_260_959_791_1, 1e-15, input);
    assert_eq!(xsf::hyp2f1(0.5, 0.7, 1.0, 1.0), f64::INFINITY);
}

#[test]
fn test_hyp2f1_f64_psi_expansion_underflow() {
    // unlike in xsf: a gamma factor of the larger sum of the psi function expansion (AMS55
    // 15.3.10-12) underflows to 0, where xsf returns the other sum alone, here 0 (Arb)
    let input = (-57.593_75, 251.375, 134.781_25, 0.962);
    xsref::assert_close(hyp2f1(input), 1.447_158_991_775_232_9e-19, 1e-8, input);
}

#[test]
fn test_hyp2f1_f64_log_case_cancels() {
    // unlike in xsf: an integer b - a for x < 0, or c - a - b for 0 < x < 1 (the last two), where
    // the limit of the 1/x or 1 - x transformation cancels: xsf gives 0, NaN, NaN, 1.732e114,
    // 3.148e12 and -6.611e-36 (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-11,
        &[
            ((-130.25, -106.25, 88.5, -56.5), -9.451_533_499_353_577e147),
            ((105.25, 137.25, -182.8, -19.875), -8.900_607_975_593_249e-76),
            // (b - a is 8.5e-14 from an integer)
            ((239.1, 215.1 - 8.5e-14, -205.6, -74.1), -2.530_210_061_769_191_5e-297),
            ((-90.75, -126.75, 74.95, -27.75), 1.678_815_006_969_739_4e106),
            ((-96.25, 186.5, 31.25, 0.93), 26.381_995_650_576_812),
            // (a polynomial of degree 446, and c - a - b is 4.3e-14 from an integer)
            ((-446.0, 51.25, -35.75 + 4e-14, 0.565), -7.385_094_653_794_124e-36),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_excess_near_minus_one() {
    // Arb at the exact binary64 inputs. Only the normal dispatch allows asymmetric rounding.
    let ulp = 4.0 * f64::EPSILON;
    for (input, expected, asymmetric_rtol) in [
        ((-1.0 + 1e-10, -0.084, -2.084 + 1e-10, 1.0 - 1e-6), 0.959_648_673_614_837_9, None),
        ((-4.0 - ulp, 2.0, -3.0 - ulp, 1.0 - 1e-9), 2.251_799_404_678_001_2e16, None),
        (
            (-6.000_000_000_000_001, 0.999_999_999_999_899_2, -6.000_000_000_000_002, 0.999_999),
            500_003.499_974_430_9,
            None,
        ),
        (
            (
                -1.000_000_000_000_000_2,
                1.000_000_000_000_099_7,
                -1.000_000_000_000_000_4,
                0.999_999_999,
            ),
            500_000_015.142_001_33,
            None,
        ),
        ((-2.0 - 1e-10, 0.003, -2.997 - 1e-10, -2e3), 2_008.020_609_079_703_3, None),
        ((-7.0 - ulp, 5.0, -3.0 - ulp, -1e15), 5.201_657_569_613_098e124, None),
        // A rejected scaled connection at a rounded Pfaff endpoint resumes normal dispatch.
        ((-5.7828, -2.6724, -9.4552, -21.375), 95.317_917_676_028_56, Some(2e-13)),
    ] {
        let actual = both_orders(hyp2f1)(input);
        if asymmetric_rtol.is_none() {
            assert_eq!(actual[0], actual[1], "{input:?}");
        }
        xsref::assert_close(actual, [expected; 2], asymmetric_rtol.unwrap_or(1e-14), input);
    }
}

#[test]
fn test_hyp2f1_f64_near_pole_rounded_pfaff_endpoint() {
    let delta = 4.0 * f64::EPSILON;
    let input = (-7.0 - delta, 5.0, -3.0 - delta, -1e16);
    // Arb at the binary64 inputs.
    xsref::assert_close(both_orders(hyp2f1)(input), [5.201_657_569_613_1e131; 2], 1e-14, input);
}

#[test]
#[expect(clippy::too_many_lines, reason = "one row per reference")]
fn test_hyp2f1_f64_c_near_pole() {
    // unlike in xsf: c near (not at) a non-positive integer -n, where 2F1 is finite, and its power
    // series can jump by about 1 / (c + n) at the term n + 1; xsf gives inf (Arb)
    let inputs = [
        (1.25, 2.0, -45.0 - 4e-14, -0.4),
        (1.25, 2.0, -45.0 - 4e-14, -0.99),
        (1.25, 2.0, -45.0 - 4e-14, 0.4),
        (1.25, 2.0, -45.0 - 4e-14, 0.9),
        // (where the Pfaff transformation rounds c - b near -n)
        (7.25, 1e-13, -2.0 + f64::EPSILON, -0.7),
        (-2.75, 1e-13, -1.0 - f64::EPSILON, -0.3),
        // (where the power series is inaccurate)
        (2.25, -6.5, -2.0 - 4.0 * f64::EPSILON, 0.99),
        (10.5, 8.25, -1.0 - 4.0 * f64::EPSILON, -25.0),
        (10.5, 8.25, -1.0 - 4.0 * f64::EPSILON, -0.9),
        (10.5, 8.5, -1.0 - 4.0 * f64::EPSILON, -25.0),
        (-68.75, -63.875, -170.0 + 128.0 * f64::EPSILON, -0.9),
    ];
    let expected = [
        1.022_933_013_832_101_3,
        349.569_306_386_504_9,
        3_671_424_765.509_292_6,
        2.052_009_450_569_774_3e63,
        -362.316_350_911_936_1,
        112.785_458_910_322_3,
        486_736_559_672_239.5,
        -2_051.977_809_012_604,
        1_713_376_070_747.565_7,
        -754.416_714_625_207_2,
        117_280_753.270_641_95,
    ];
    xsref::assert_close(inputs.map(hyp2f1), expected, 1e-13, inputs);
    // within 1e-9 of -n for x < 0, where c - a is not exact in f64
    let inputs = [
        (94.0, 153.0, -162.000_000_000_001_8, -131.0),
        (94.0, 153.0, -162.000_000_000_000_14, -1000.0),
        (94.0, 153.0, -162.000_000_000_010_03, -110.0),
        (40.0, 70.5, -100.000_000_000_001_01, -131.0),
        (118.0, 194.0, -184.999_999_999_962_97, -126.176_335_579_892_01),
        (11.0, 20.345_253_156_127_8, -122.000_000_000_578_17, -35_050.635_343_690_09),
    ];
    let expected = [
        3.426_270_112_061_66e-169,
        1.901_884_677_189_884_6e-253,
        9.285_994_902_771_67e-162,
        -4.538_998_533_016_471_5e-69,
        4.891_017_187_931_332e-215,
        -3.855_317_161_553_812e-40,
    ];
    xsref::assert_close(inputs.map(hyp2f1), expected, 1e-14, inputs);
    // within 2e-7 of -n for x < -1, where c - a rounds in f64 or the inner value of its Euler
    // transformation overflows
    let inputs = [
        (53.0, 100.0, -85.999_999_973_862_9, -34.218_450_427_661_224),
        (94.0, 153.0, -162.000_000_000_010_03, -80.0),
        (141.0, 76.0, -17.999_999_999_995_52, -19.635_009_106_856_785),
        (36.0, 169.0, -178.999_999_999_999_9, -8.041_696_905_017_71),
        (196.0, 14.0, -250.000_000_108_347_34, -4.612_970_704_621_195),
    ];
    let expected = [
        -1.546_486_110_681_982_4e-66,
        -5.597_410_506_524_096e-147,
        4.303_649_573_665_783_5e-113,
        3.616_623_065_214_236e-22,
        1.063_885_666_340_481_9e-5,
    ];
    xsref::assert_close(inputs.map(hyp2f1), expected, 2e-14, inputs);
    // where the Pfaff power factor underflows, or a is near (not at) an integer that would
    // terminate the series
    let c = -1.0 + 2f64.powi(-45);
    let inputs = [
        (c + 61.0, c + 31.0, c, -300_000.0),
        (-1.0 + f64::EPSILON, 2.0, -2.0 + f64::EPSILON, -0.4),
    ];
    let expected = [1.795_587_581_895_763e-295, 0.655_976_676_384_839_7];
    xsref::assert_close(inputs.map(hyp2f1), expected, 1e-13, inputs);
    // where the terms are near overflow: 2F1(c, b; c; x) = (1 - x)^-b
    let c = -300.0 + 2f64.powi(-44);
    let input = (c, 300.0, c, 0.904);
    xsref::assert_close(hyp2f1(input), 2.082_716_166_487_401_1e305, 1e-13, input);
    // where the series cancels more than its rounding estimate allows (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-11,
        &[(
            (0.1234, 7.1, -8.000_000_000_000_002, 0.010_557_580_327_416_858),
            2.032_579_875_472_198_4e-4,
        )],
    );
    // where the series reaches a negligible term before the jump, for x < 0 (Arb)
    xsref::assert_cases(
        hyp2f1,
        1e-15,
        &[
            ((-4.1, -4.85, -8.000_000_000_5, -0.05), 1.129_667_258_511_786_8),
            ((-3.75, -1.1, -5.000_000_000_2, -0.002), 1.001_650_113_430_967_7),
            ((-3.75, -1.1, -4.999_999_999_8, -0.002), 1.001_650_113_364_654_5),
            ((-3.5, -2.000_000_000_01, -5.9998, -0.41), 1.527_382_040_649_630_6),
            ((3.000_000_000_4, -3.52, -0.999_999_999_999_7, -2e-7), -6.096_745_333_551_82),
            // where a caller relies on the loss estimate of the series
            ((3.2, -3.72, -0.999_999_999_999_88, -8.987_629_16e-7), -456.653_361_147_505_87),
            // where a starting value of the recurrence in a is near zero only in a narrow interval
            // of x, so its loss estimate trips the gate for the less accurate recurrence in c
            (
                (2.999_999_999_999_998_7, -3.72, -0.999_999_999_999_88, -3.113_232_394e-7),
                -48.028_733_004_788_63,
            ),
            (
                (3.000_000_000_01, -3.2, -0.999_999_999_999_88, -2.132_022_299e-7),
                -14.998_221_738_981_226,
            ),
            // the fallback where the trial overflows or loses precision
            ((1.126e15, -1e-30, -300.000_000_000_1, -8e-13), 1.0),
            ((1.126e15, -1e-30, -300.000_000_000_1, -1e-13), 1.0),
            ((1.126e15, -1e-30, -300.000_000_000_1, -8.7265e-14), 1.0),
            // where the series checks the recurrence in `a` (Arb)
            ((-5.1, -9.9, -1.999_999_999_999_6, -1.7e-9), 1.000_000_042_870_308),
        ],
    );
    // where the terms keep growing after the jump (Arb)
    xsref::assert_cases(
        hyp2f1,
        2e-14,
        &[((-1.126e15, -4e-33, -4.000_000_000_1, -4.4e-14), 30_490.586_323_045_63)],
    );
    // at c = -n it is a pole, unless the series terminates before the term n + 1
    assert_eq!(xsf::hyp2f1(1.25, 2.0, -45.0, -0.4), f64::INFINITY);
    let input = (-3.0, 2.0, -45.0 - 4e-14, 0.5);
    xsref::assert_close(hyp2f1(input), 1.068_974_630_021_141_6, 1e-15, input);
    // where c - a or c - b is near a non-positive integer too (Arb)
    let (c3, c5) = ((-3.0_f64).next_up(), (-5.0_f64).next_down());
    xsref::assert_cases(
        both_orders(hyp2f1),
        4e-15,
        &[
            ((3.0, 4.0, c5, -0.5), [1.144_642_977_994_149e15; 2]),
            ((3.0, 3.0, c5, -0.5), [6.919_110_538_621_359e14; 2]),
            ((1e-14, 3.0, c5, -0.5), [1.221_370_352_054_113; 2]),
            ((c3, 4.0, c5, 0.9), [-337_989.428_000_001_5; 2]),
            ((3.0, 4.0, c3, -25.0), [-1.256_165_500_231_941e12; 2]),
            ((10.0, 15.0, -0.999_999_999_999_914_2, -2.0), [-45_358_758.869_181_804; 2]),
            ((10.0, 15.0, -2.000_000_000_000_1, -2.0), [982_005_529.406_747_8; 2]),
            ((10.0, 15.0, -5.000_000_000_000_097, -2.0), [51_574_354_920.761_73; 2]),
            ((10.0, 15.0, -10.000_000_000_000_098, -2.0), [-2.179_219_317_963_063_5e12; 2]),
        ],
    );
    xsref::assert_cases(
        both_orders(hyp2f1),
        3e-14,
        &[((10.0, 15.0, -1.000_000_000_000_1, -2.0), [38_958_134.006_412_27; 2])],
    );
    // where `1 - x` rounds (Arb)
    xsref::assert_cases(
        both_orders(hyp2f1),
        1e-14,
        &[
            ((1e6, 2.0, c3, -1e-8), [-18_541_236.377_213_56; 2]),
            ((1e10, 2.0, c3, -1e-8), [0.002_268_232_095_249_558_5; 2]),
            ((1e10, 1.0, c5, -1e-8), [-0.064_569_642_610_000_21; 2]),
        ],
    );
    // NaN where the power series loses precision too
    xsref::assert_nan(both_orders(hyp2f1), &[(c3, 4.0, c5, 0.9999)]);
}

#[test]
fn test_hyp2f1_f64_polynomial_neg_int_c() {
    // unlike in xsf: the polynomial for a negative integer c below the integer a (or b), whose
    // terms can cancel completely; xsf gives NaN or no correct digit (Arb, Wolfram)
    xsref::assert_cases(
        hyp2f1,
        1e-15,
        &[
            ((-186.0, -26.75, -333.0, -9.0), -5.330_688_234_478_712e36),
            ((-2.5, -123.0, -618.0, -12.181_556_567_107_146), 21.568_509_940_337_676),
            (
                (-282.0, 497.137_097_191_493_7, -301.0, -0.029_204_871_958_424_083),
                1.457_505_009_443_554_2e-6,
            ),
            // (by its Pfaff transformation)
            (
                (-192.346_044_530_068_72, -303.0, -310.0, 0.290_678_693_500_093),
                9.959_364_424_242_371e-29,
            ),
            // (b is an integer below c, so the polynomial is that of a)
            ((-359.0, -401.0, -400.0, 0.012_918_049_583_765_393), 0.009_283_916_262_782_09),
            // (by its reversal about 1, for x > 1)
            ((-43.0, -22.5, -47.0, 1.023_180_005_600_207_6), 4.883_556_412_840_876e-19),
            (
                (-45.0, -35.157_074_913_997_75, -53.0, 1.000_000_000_003_527),
                -3.889_513_609_716_145e-24,
            ),
        ],
    );
    // the sign of an overflow, also for x > 1 (about 1.8e623 and -3.1e379)
    assert_eq!(
        xsf::hyp2f1(-150.0, 39.883_200_484_784_936, -155.0, -8_782.652_226_040_95),
        f64::INFINITY
    );
    assert_eq!(xsf::hyp2f1(-227.0, -223.0, -400.0, 163.795_069_436_680_82), f64::NEG_INFINITY);
    // a subnormal b, both a and b polynomial (of degree 2, not 1e6), a degree of 1e6 whose terms
    // vanish after about 60, and x = 1 (DLMF 15.4.24)
    xsref::assert_cases(
        hyp2f1,
        1e-15,
        &[
            ((-1100.0, DENORM_MIN, -1101.0, 2.0), 223.050_453_452_347_38),
            ((-1e6, -2.0, -1_000_001.0, 0.25), 0.562_500_374_999_625),
            ((-1e6, 2.0, -1_000_001.0, 0.25), 1.777_776_592_593_777_8),
            ((-29.0, -27.0, -57.0, 1.0), 1.995_525_599_273_078_8e-15),
        ],
    );
    assert_eq!(xsf::hyp2f1(-20.0, -20.0, -30.0, 1.0), 0.0);
    // its terms cancel by 1e80, so NaN (or the exact sum), not that of the terms up to where the
    // rest is negligible
    let y = xsf::hyp2f1(-2048.0, 512.0, -2049.0, -0.25);
    assert!(y.is_nan() || (y / 2.530_769_231_467_989e-50 - 1.0).abs() < 1e-13);
    // a pole if a is not an integer, also if c - a rounds to one (in the Euler transformation)
    assert_eq!(xsf::hyp2f1(-1.000_000_000_000_2, 0.25, -8192.0, 0.5), f64::INFINITY);
}

#[test]
fn test_hyp2f1_f64_polynomial_neg_int_c_overflow() {
    // unlike in xsf: the sign of an overflowing polynomial for a negative integer c below the
    // integer a or b, e.g. of 1 - 4x + 38/9 x^2 and 1 + 4/3 x + x^2 for the first two, where the
    // power series stops at its first infinite term, or the recurrence in a gives NaN; xsf
    // gives -inf for the first two (references: exact)
    let inf = f64::INFINITY;
    for ((a, b, c, x), desired) in [
        ((-2.0, -20.0, -10.0, 1e308), inf),
        ((-2.0, 2.0, -3.0, -1e308), inf),
        ((5.0, -5.0, -7.0, -1.271_610_395_627_417_3e231), -inf),
        ((-4.0, -5.0, -7.0, 4.334_366_077_440_268e137), inf),
        // (by `hyp2f1_recur`, whose first term overflows at the scale of its sums)
        ((-11.0, 24.0, -20.0, 1.146_319_809_459_681_3e308), inf),
        ((-32.0, -136.199_875_679_093_6, -34.0, 8.858_494_428_306_513e307), inf),
        // (just above the cutoff, by 3.5e-16 and 2.5e-16, which the double-double sum of
        // `hyp2f1_recur` resolves)
        ((-3.0, 2.0_f64.powi(-960), -4.0, 2.759_926_699_133_471_5e199), inf),
        ((-2.0, 35.0, -40.0, -1.491_883_142_149_389e154), inf),
    ] {
        xsref::assert_cases(both_orders(hyp2f1), 0.0, &[((a, b, c, x), [desired; 2])]);
    }
}

#[test]
fn test_hyp2f1_f64_polynomial_overflow() {
    // unlike in xsf: polynomials for c > 0 or a non-integer c whose power series is not finite,
    // e.g. of 1 - 4x/3 + x^2/2 and 1 - 8x + 8x^2 for the first two, where it stops at its first
    // infinite term, or the recurrence in a gives NaN; xsf gives -inf for the first two
    // (references: exact)
    let (inf, max) = (f64::INFINITY, f64::MAX);
    // (next to the pole c = -1, which the degree 2 passes)
    let c_1 = -1.0 + f64::EPSILON / 2.0;
    for ((a, b, c, x), desired) in [
        ((-2.0, 2.0, 3.0, 1e308), inf),
        ((-2.0, 2.0, 0.5, 1e308), inf),
        ((-22.0, 18.049_542_264_449_997, 24.0, 6.296_222_190_809_398e148), inf),
        ((-13.0, 2.362_904_706_447_58, 27.076_332_302_285_26, 1.248_008_371_891_642_5e96), -inf),
        ((-3.0, -3.0, -28.791_853_612_315_794, 3.675_816_243_990_002e122), -inf),
        ((-25.0, 36.527_592_225_483_26, -4.159_605_496_329_195_5, 4.708_584_498_582_971e71), inf),
        (
            (-6.0, -8.269_095_529_373_416, 2.511_868_208_292_315_6, -1.188_302_376_460_491_2e151),
            inf,
        ),
        (
            (-8.0, -4.555_226_504_260_197, -2.488_187_984_357_836, -2.120_778_378_045_006_4e159),
            inf,
        ),
        // (just below the cutoff, which the double-double sum resolves)
        ((-7.0, -6.219_584_855_883_66, 20.955_424_871_235_71, 1.171_551_334_021_426_5e45), max),
        (
            (-2.0, -0.976_556_258_795_454_8, -5.143_678_704_031_934_5, -4.090_963_831_756_783e155),
            -max,
        ),
        // (where a term ratio over- or underflows, but the terms don't, and one with a finite
        // value, which was -inf)
        ((-2.0, -2.0, 1e-310, 1.0), inf),
        ((-2.0, 1.0, 1e-310, 2.0), inf),
        ((-2.0, -2.0, 1e-310, -3.0), inf),
        ((-2.0, 2e200, 1e308, 1e300), inf),
        ((-2.0, 1e308, 1e307, 2.0), 361.0),
        ((-2.0, 1.0, c_1, 1e200), -inf),
        ((-2.0, 1.0, c_1, -1e200), -inf),
        // (Euler transformations whose c - a rounds to a negative integer, where the polynomial
        // overflows, but not its product with (1 - x)^(c - a - b); xsf gives NaN and inf;
        // references: Arb)
        (
            (20.0, 19.578_718_423_577_527, 3.761_908_130_024e-312, -1_240.829_428_855_755_4),
            1.302_688_042_625_831_2e251,
        ),
        (
            (44.0, 70.443_210_106_362_3, -3.5e-323, -1.226_182_118_621_034_2),
            -6.120_084_936_549_461_6e302,
        ),
        // (finite by the other paths, e.g. the Pfaff series where (1 - x)^(c - a - b)
        // underflows, which this leaves correctly rounded)
        ((60.0, 1e-12, -1e-315, -300_000.0), 1.000_000_001_501_041_5e303),
        ((2.0, 1.25, 2e-309, -8.000_976_562_5), 9.665_443_073_997_591e302),
        (
            (
                -43.0,
                -103.894_138_368_212_03,
                4.176_330_477_074_113e-309,
                -1.639_378_690_091_260_6e-18,
            ),
            -1.753_654_077_006_681_6e294,
        ),
    ] {
        xsref::assert_cases(both_orders(hyp2f1), 0.0, &[((a, b, c, x), [desired; 2])]);
    }
}

#[test]
fn test_hyp2f1_f64_polynomial_cancellation() {
    // unlike in xsf: polynomials whose recurrence in a or power series loses digits, where xsf has
    // relative errors of 2e-15 to 8e-10, and 8e6 for n = 35 (references: Arb, and the exact sum
    // for n = 10^6). The last row is where xsf is already accurate.
    xsref::assert_cases(
        hyp2f1,
        1e-15,
        &[
            // tiny x, n = 9
            ((-9.0, 2.875, -4.5, 1.110_223_024_625_156_5e-16), 1.000_000_000_000_000_6),
            // negative c, n = 9
            ((-9.0, 2.875, -4.5, -0.1), 0.412_513_971_131_882_4),
            // tiny x, n = 3
            ((-3.0, 8.75, -0.5, 8.037_062_314_695_019e-16), 1.000_000_000_000_042_2),
            // small x, n = 9
            ((-9.0, 7.625, 0.125, 1e-4), 0.945_268_182_157_308_7),
            // x near 1, n = 9
            ((-9.0, 7.25, 6.25, 0.967_752_084_398_092_9), -1.592_105_510_684_856_5e-12),
            // negative b and c, n = 7
            (
                (-7.0, -6.285_307_557_516_495, -8.25, 0.669_881_340_187_126_6),
                0.003_026_232_355_947_998_8,
            ),
            // x just above 1, n = 35
            ((-35.0, -34.375, -40.75, 1.010_183_901_888_319_4), 2.007_357_123_532_648_7e-15),
            // a few ulps from 1 and c, n = 6
            (
                (-6.0, 0.750_000_000_000_000_3, 0.75, 1.000_000_000_000_000_4),
                -1.081_155_103_299_268_5e-16,
            ),
            // x > 1, n = 16
            ((-16.0, 19.75, -0.75, 2.5), -2.233_655_766_298_936e17),
            // n = 10^6, c = 10^12
            ((-1e6, 1.0, 1e12, 1.0001), 0.999_998_999_901_000_2),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_cancelling_polynomial() {
    // b + 521 and c + 633 are 0 modulo the prime of the zero check, but the sum is not (Arb).
    let p = (
        -1025.0,
        5.700_357_409_661_599e18,
        -0.133_195_520_107_675_66,
        3.508_551_931_516_044_6e-18,
    );
    xsref::assert_close(hyp2f1(p), 803_619.132_305_633_7, 1e-12, p);

    // Arb at the exact inputs, where the sum cancels beyond double-double.
    let cases = [
        ((-80.0, -73.6, -134.5, 1.73), [7.285_334_080_335_603e-26; 2]),
        ((-65.0, 42.8, 121.0, 2.45), [3.647_466_745_993_26e-20; 2]),
        ((-75.0, 121.0, -147.0, -0.663), [1.739_120_016_171_726e-17; 2]),
        ((-164.0, 240.4, -164.0, -0.1014), [8.249_063_681_031_355e-11; 2]),
        ((-3223.0, -535.4, -33180.0, 2.483), [9.631_660_622_672_863e-67; 2]),
        // The expansion about 1 gives 1.37e-430.
        ((-995.0, 445.0, 83.86, 1.067), [0.0; 2]),
        // The exact numerator is a multiple of 2^61 - 1, but not 0.
        ((-31.0, 65.0 * 2f64.powi(61), 130.0, 2f64.powi(-60)), [-1.034_495_240_564_373_8e-21; 2]),
        // The products with x underflow before the division by c.
        ((-2.0, 2.5, -2.59e-318, -1.04e-318), [-1.007_718_104_161_977_2; 2]),
        // Only their size is certain: -6.4e1887 and -1.2e347.
        ((-3295.0, -15.42, 89.95, 5.4), [f64::NEG_INFINITY; 2]),
        ((-1140.0, -71.1, -6.1, 3.51), [f64::NEG_INFINITY; 2]),
    ];
    xsref::assert_cases(both_orders(hyp2f1), 1e-15, &cases);
}

#[test]
fn test_hyp2f1_f64_polynomial_exact_zero() {
    // The exact rational sums are 0.
    let cases = [
        ((-3.0, -16.0, 14.0, -1.0), [0.0; 2]),
        ((-7.0, 232.0, 113.0, 0.5), [0.0; 2]),
        ((-3.0, 1.25, 2.5, 2.0), [0.0; 2]),
    ];
    xsref::assert_cases(both_orders(hyp2f1), 0.0, &cases);
}

#[test]
fn test_hyp2f1_f64_polynomial_nan_parameters() {
    xsref::assert_nan(both_orders(hyp2f1), &[(-3.0, f64::NAN, f64::NAN, 1.0)]);
    // not (1 - x)^3
    assert!(!hyp2f1((f64::NAN, -3.0, -3.0, 2.0)).is_finite());
}

#[test]
fn test_hyp2f1_f64_degree_1() {
    // unlike in xsf: not rounded to 0 below 1e-15; xsf gives 0 (in this order of a and b), 0 and
    // 2.2e-16 (references: exact)
    let input = (-1.0, 1.0, 1.0, 1.0 - f64::EPSILON / 2.0);
    xsref::assert_close(both_orders(hyp2f1)(input), [f64::EPSILON / 2.0; 2], 0.0, input);
    // (where `b x` is subnormal)
    let t = DENORM_MIN;
    xsref::assert_cases(both_orders(hyp2f1), 0.0, &[((-1.0, t, t, 0.5), [0.5; 2])]);
    xsref::assert_cases(
        hyp2f1,
        1e-15,
        &[
            (
                (-1.0, -18.0, -6.361_004_257_813_726, 0.353_389_125_434_095_84),
                1.745_358_090_684_158e-16,
            ),
            ((-8.0, -1.0, 7.0, -0.874_999_999_999_999_8), 2.537_652_627_714_643_4e-16),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_c_eq_a_or_b_neg_int() {
    // unlike in xsf: for c = a = -m or c = b = -m, the polynomial of degree m of DLMF 15.2.5, also
    // for x > 1 and m = 0; xsf gives inf, (1 - x)^20 and inf (references: exact)
    xsref::assert_cases(
        hyp2f1,
        1e-15,
        &[
            ((2.5, -3.0, -3.0, 3.0), 225.0625),
            ((-10.0, -20.0, -10.0, 1.0 / 3.0), 44_458.0 / 59_049.0),
            ((0.0, 2.5, 0.0, 3.0), 1.0),
        ],
    );
    // (whose terms cancel by 1e18 and 3e20; xsf gives inf and NaN)
    xsref::assert_cases(
        hyp2f1,
        1e-14,
        &[
            (
                (-50.0, -17.704_152_726_819_963, -50.0, 1.124_144_544_693_068),
                -4.974_610_285_018_047e-13,
            ),
            ((-51.0, -50.0, -50.0, 0.656_800_541_976_558_8), 4.887_745_972_669_103e-10),
        ],
    );
    // (exactly 0; xsf gives 0.5, 2^-10 and NaN)
    let inputs = [(-9.0, 1.0, -9.0, -1.0), (-9.0, -10.0, -9.0, 0.5), (-10.0, -3.0, -10.0, 1.0)];
    xsref::assert_close(inputs.map(hyp2f1), [0.0; 3], 0.0, inputs);
    // (1 - x)^400 for a = b = c = -400, which overflows
    assert_eq!(xsf::hyp2f1(-400.0, -400.0, -400.0, 6.984_779_578_287_557), f64::INFINITY);
    // (the sum of (-1)^k for k <= 10001)
    assert_eq!(xsf::hyp2f1(-10_001.0, 1.0, -10_001.0, -1.0), 0.0);
    // ((1 - x)^2)
    let input = (-2.0, -3.0, -3.0, 1.0 + 2f64.powi(-45));
    xsref::assert_close(both_orders(hyp2f1)(input), [2f64.powi(-90); 2], 1e-15, input);
    // ((1 - x)^m, where 1 - x rounds to 1; reference: Arb)
    let input = (-1e20, -1e20, -1e20, 1e-20);
    xsref::assert_close(hyp2f1(input), 0.367_879_441_171_442_33, 1e-15, input);
    // (3^m and 2^-m, which overflow and underflow)
    let actual = [-2.0, 0.5].map(|x| xsf::hyp2f1(-1e20, -1e20, -1e20, x));
    assert_eq!(actual, [f64::INFINITY, 0.0]);
    // (a subnormal (1 - x)^m; reference: mpmath)
    let input = (-1_000_001.0, -1_000_001.0, -1_000_001.0, 0.000_708_5);
    xsref::assert_close(hyp2f1(input), 1.559_546_624_838_864e-308, 1e-15, input);
    // (the smallest subnormal, which exp(ln((1 - x)^m)) rounds up to)
    let actual = xsf::hyp2f1(-1e7, -1e7, -1e7, 7.451_054_586_157_437e-5);
    assert_eq!(actual, DENORM_MIN);
    // (a tiny x and a huge m, where `ln(1 - x)` must be accurate relative to x; reference: mpmath)
    let a = -12_772_208_543_222_726_656.0;
    let input = (a, a, a, 2.0_f64.powi(-54));
    xsref::assert_close(hyp2f1(input), 1.216_780_750_623_399e-308, 1e-15, input);
    // (NaN for c = -inf)
    assert!(xsf::hyp2f1(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY, 0.5).is_nan());
}

#[test]
fn test_hyp2f1_f64_c_pole() {
    // unlike in xsf: +inf at a pole of c (where no a or b ends the series before it) for any
    // finite x != 0; xsf gives NaN
    let inputs = [
        (750.274_991_146_857_7, 22.0, -670.0, -7_048.169_400_335_604),
        (-22.992_639_872_801_874, 54.0, -752.0, -6_207.512_565_903_636),
        (-4.673_419_326_051_837, 289.810_719_716_530_9, -995.0, -0.855_413_125_222_624_2),
    ];
    xsref::assert_close(inputs.map(hyp2f1), [f64::INFINITY; 3], 0.0, inputs);
    // (also for a non-integer a next to the integer above c, and for c = 0, where xsf gives 1.25
    // and -inf; but NaN for c = -inf)
    let inputs = [(-1.0 - f64::EPSILON, 1.0, -2.0, 0.5), (10.0, 1.0, 0.0, 10.0)];
    xsref::assert_close(inputs.map(hyp2f1), [f64::INFINITY; 2], 0.0, inputs);
    assert!(xsf::hyp2f1(1.0, 1.0, f64::NEG_INFINITY, 0.5).is_nan());
}

#[test]
fn test_hyp2f1_f64_neg_int_c_x_1() {
    // unlike in xsf: the Chu-Vandermonde product at x = 1 for a negative integer c below the
    // integer a or b, also for small parameters; xsf gives NaN (references: exact)
    xsref::assert_cases(both_orders(hyp2f1), 0.0, &[((-2.0, -3.0, -4.0, 1.0), [0.0; 2])]);
    // (a nonzero product, where xsf is an ulp below)
    xsref::assert_cases(both_orders(hyp2f1), 0.0, &[((-4.0, 2.0, -6.0, 1.0), [14.0 / 3.0; 2])]);
}

#[test]
fn test_hyp2f1_f64_polynomial_zero_near_1() {
    // Arb at the exact f64 inputs. In the last row c - a only rounds to -2.
    xsref::assert_cases(
        both_orders(hyp2f1),
        1e-15,
        &[
            (
                (0.886_787_948_638_072_8, -5.0, -0.113_212_051_361_927_25, 1.000_000_541_629_928),
                [3.800_915_270_384_028_5e-24; 2],
            ),
            ((0.75, -11.0, -1.25, 1.000_001), [-3.520_006_861_397_141e-52; 2]),
            ((0.749_999_999_999_999_9, -11.0, -1.25, 1.000_001), [1.693_058_728_342_312_8e-16; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_polynomial_x_1() {
    // unlike in xsf: the Chu-Vandermonde product (DLMF 15.4.24) at x = 1 for a non-integer c,
    // where xsf loses most digits, and gives 1.3365133773992304e17 for the fifth (references:
    // Arb)
    let cases = [
        ((-35.0, -30.83, -37.75, 1.0), [1.015_046_708_249_615_6e-13; 2]),
        ((-35.0, -30.5, -37.75, 1.0), [-1.889_066_610_240_864e-13; 2]),
        ((-35.0, -28.3, -37.75, 1.0), [-2.423_744_082_535_354_7e-14; 2]),
        ((-34.0, -30.83, -36.25, 1.0), [1.605_183_033_836_263_2e-11; 2]),
        ((-151.0, 102.4, 163.4, 1.0), [3.857_040_397_885_821e-40; 2]),
        ((-64.0, 44.8, 145.4, 1.0), [5.748_680_614_749_967e-9; 2]),
        ((-141.0, -48.1, -194.9, 1.0), [1.296_718_313_473_943e-39; 2]),
    ];
    xsref::assert_cases(both_orders(hyp2f1), 1e-15, &cases);
    // (also after a common parameter cancels)
    let (a, b, x) = ([-62.0, -35.0, -30.83], [-37.75, -62.0], 1.0);
    xsref::assert_close(xsf::hyppfq(a, b, x).unwrap(), cases[0].1[0], 1e-15, (a, b, x));
    // (correctly rounded to a subnormal; reference: exact rational)
    let actual = xsf::hyp2f1(-20.0, 29_389_293_564_442_344.0, 29_389_293_564_442_348.0, 1.0);
    assert_eq!(actual, 1.864_490_772_489_121e-308);
}

#[test]
fn test_hyp2f1_f64_x_gt_1() {
    // unlike in xsf: NaN where 2F1 is complex, in either order of a and b; xsf gives inf
    let inputs = [(32.000_000_000_000_01, 75.0, 97.0, 2.0), (32.0, 75.0, 97.0, 2.0)];
    xsref::assert_nan(both_orders(hyp2f1), &inputs);
    // (but real for a polynomial, and for (1 - x)^-2 (1 - x / 2) by DLMF 15.8.1; exact)
    assert_eq!(xsf::hyp2f1(-2.0, 1.0, 3.0, 3.0), 0.5);
    assert_eq!(xsf::hyp2f1(3.0, 1.0, 2.0, 3.0), -0.125);
    // and for c = b, (1 - x)^-a (DLMF 15.4.6), here 2^1040, even where c - a rounds to c
    let c = 2.0_f64.powi(60);
    assert_eq!(xsf::hyp2f1(20.0, c, c, 1.0 + f64::EPSILON), f64::INFINITY);
    assert_eq!(xsf::hyp2f1(c, 20.0, c, 1.0 + f64::EPSILON), f64::INFINITY);
    assert_eq!(xsf::hyp2f1(-3.0, 2.5, 2.5, 3.0), -8.0);
    // (and inf otherwise, as for the other complex powers, also where c - a - b rounds to an
    // integer, and for x = inf)
    let c = 2.0_f64.powi(52);
    for (a, b, c, x) in [(0.5, 2.5, 2.5, 3.0), (1.25, c, c, 3.0), (0.5, 2.5, 2.5, f64::INFINITY)] {
        xsref::assert_cases(both_orders(hyp2f1), 0.0, &[((a, b, c, x), [f64::INFINITY; 2])]);
    }
    // inf for (1 - x)^(c - a - b) times a polynomial (DLMF 15.8.1) where c - a - b rounds, here
    // to -25.000000000000114, as it overflows (about 2^1294.6)
    let c = -1024.0 + 2.0_f64.powi(-43);
    assert_eq!(xsf::hyp2f1(c + 1.0, 24.0, c, 1.0 + f64::EPSILON), f64::INFINITY);
    assert_eq!(xsf::hyp2f1(24.0, c + 1.0, c, 1.0 + f64::EPSILON), f64::INFINITY);
    // (but an exponent within `HYP2F1_EPS` of an integer counts as one: (-1/4)^2 and 1)
    let input = (2.5, -1.999_999_999_999_999_8, 2.5, 1.25);
    xsref::assert_close(hyp2f1(input), 0.0625, 1e-14, input);
    assert_eq!(xsf::hyp2f1(-2.0_f64.powi(-55), 2.5, 2.5, 1.25), 1.0);
    // inf as in xsf where c - a rounds to c, as the skipped Euler transformation overflows (its
    // polynomial of degree 128 is about 2^1223)
    let c = 2.0_f64.powi(59);
    assert_eq!(xsf::hyp2f1(24.0, c + 128.0, c, 1.0 + f64::EPSILON), f64::INFINITY);
    assert_eq!(xsf::hyp2f1(c + 128.0, 24.0, c, 1.0 + f64::EPSILON), f64::INFINITY);
}

#[test]
fn test_hyp2f1_f64_x_gt_1_near_neg_int() {
    // unlike in xsf: the polynomial for b within `HYP2F1_EPS` of -1, in either order of a and b;
    // xsf gives -inf, -1.7e23 and inf (#2404). The last case guards against excessive error from
    // rounding. References: Re(Arb)
    for (input, expected, rtol) in [
        ((0.5, -0.999_999_999_999_99, 1.5, 1.5), 0.500_000_000_000_001, 1e-13),
        ((1.0, -0.999_999_999_999_99, 1.0, 1.01), -0.010_000_000_000_000_469, 1e-13),
        (
            (
                2.664_535_205_830_433e-14,
                -0.999_999_999_999_973_4,
                2.664_535_259_100_375_7e-14,
                1.037_289_193_389_011_8,
            ),
            -0.037_289_172_651_313_957,
            1e-13,
        ),
        (
            (
                -1.999_999_999_999_98,
                -0.999_999_999_999_99,
                -2.000_000_000_000_02,
                1.000_000_000_000_02,
            ),
            9.992_007_221_633_106e-15,
            1e-4,
        ),
    ] {
        xsref::assert_close(both_orders(hyp2f1)(input), [expected; 2], rtol, input);
    }
}

#[test]
fn test_hyp2f1_f64_x_gt_1_near_neg_int_euler() {
    // unlike in xsf: for x > 1 with b near a negative integer and c - a a non-positive integer,
    // (1 - x)^(c - a - b) times the polynomial 2F1(c - a, c - b; c; x) (DLMF 15.8.1), in either
    // order of a and b; references: Re(Arb)
    xsref::assert_cases(
        both_orders(hyp2f1),
        1e-14,
        &[
            ((5.5, -0.999_999_999_999_98, 0.5, 1.000_159_5), [-16.272_746_765_329_217; 2]),
            ((2.5, -2.000_000_000_000_01, 0.5, 1.001), [2.680_011_666_666_517; 2]),
            ((-0.75, -3.000_000_000_000_02, -0.75, 1.000_01), [-1.000_000_000_019_423_6e-15; 2]),
            ((3.75, -0.999_999_999_999_99, -2.25, 1.01), [2.682_370_649_614_782_6; 2]),
            ((1.5, -1.999_999_999_999_97, -0.5, 25.0), [-9_223.999_999_998_825; 2]),
            ((0.3, -4.999_999_999_999_99, 0.3, 1.000_001), [-9.999_999_995_888_018e-31; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_x_gt_1_near_neg_int_principal() {
    // unlike in xsf: for x > 1 with b near a negative integer, where the rounded polynomial differs
    // from 2F1, the real part of the complex principal value, in either order of a and b; xsf gives
    // a partial sum of the diverging series (-5.2e45 for the first, #2419). References: Re(Arb)
    xsref::assert_cases(
        both_orders(hyp2f1),
        1e-13,
        &[
            (
                (
                    7.842_304_986_253_621,
                    -0.999_999_999_999_999_6,
                    -1.639_915_185_018_953,
                    1.007_450_945_706_36,
                ),
                [-235.985_550_604_958_7; 2],
            ),
            (
                (
                    -8.058_433_294_790_19,
                    -3.000_000_000_000_022,
                    -8.927_402_261_485_85,
                    331_474.542_274_269_2,
                ),
                [5.746_788_154_918_454e27; 2],
            ),
            (
                (
                    4.596_629_420_347_643,
                    -10.999_999_999_999_973,
                    -14.286_225_097_570_325,
                    1.001_000_574_002_516,
                ),
                [2_834_398_890.943_625; 2],
            ),
            (
                (
                    -1.999_999_999_999_998,
                    -8.999_999_999_999_975,
                    7.445_597_991_396_426,
                    124_439.194_534_226_47,
                ),
                [-7.764_468_032_721_78e24; 2],
            ),
            (
                (
                    10.210_970_698_475_201,
                    -0.999_999_999_999_999_2,
                    2.779_366_158_836_762,
                    1.000_006_709_290_152,
                ),
                [-222_869_112_499_984.06; 2],
            ),
        ],
    );

    // near x = 1, where the complex `hyp2f1` returns inf, the series
    let input = (3.25, -0.999_999_999_999_91, 1.75, 1.000_000_000_000_000_4);
    xsref::assert_close(both_orders(hyp2f1)(input), [-0.857_142_857_142_918_4; 2], 1e-10, input);

    // near a pole of c, the series, as the rounding of c - b makes the principal value inaccurate
    let input = (
        -14.123_838_229_358_9,
        -3.000_000_000_000_017_3,
        -11.000_000_000_000_009,
        1.000_000_000_000_001_6,
    );
    xsref::assert_close(both_orders(hyp2f1)(input), [0.063_339_404_539_645_7; 2], 5e-13, input);
}

#[test]
fn test_hyp2f1_f64_connection_near_one() {
    // Arb at the exact binary64 inputs: a large cancelling sum, a slowly converging series, a or b
    // near zero, c near a pole, and c near a or b, also with a short series.
    xsref::assert_cases(
        both_orders(hyp2f1),
        5e-15,
        &[
            ((5.988, -6.6, 1.0, 0.905), [-0.037_624_261_295_891_66; 2]),
            ((6.0, -5e-5, 3.3, 0.95), [0.992_487_066_355_751_8; 2]),
            ((5.7e-14, -2.5, -7.3, 0.998), [0.996_016_503_875_465_4; 2]),
            ((-3.1e-13, 8.0, 0.786, 0.991), [-44.239_157_743_804_7; 2]),
            ((4.0, 6.0, -5.000_000_000_000_05, 0.996), [1.836_536_501_118_228_5e55; 2]),
            ((-7.1, -8.4, -7.100_000_000_000_05, 0.99), [-9.777_069_662_250_439e-13; 2]),
            ((5.0, -8.8, 5.0_f64.next_up().next_up(), 0.91), [6.270_960_762_924_228e-10; 2]),
            ((-5.8, 4.999_999_999_999_99, 5.0, 0.98), [1.399_503_554_572_979_3e-10; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_integer_difference_large_neg_x() {
    // Arb at the exact binary64 inputs: the logarithmic series is accurate (3), or only in
    // double-double (4), or not at all, as b - a is off an integer or too many digits cancel (2).
    xsref::assert_cases(
        both_orders(hyp2f1),
        1.5e-15,
        &[
            ((1.0, 2.0, 3.5, -50.0), [0.044_958_405_754_650_17; 2]),
            ((2.5, 3.5, 4.0, -30.0), [0.000_344_150_525_121_247_3; 2]),
            ((5.0, 12.0, 8.5, -99.0), [7.842_717_244_598_028e-12; 2]),
            ((8.0, 8.0, 20.0, -50.0), [1.731_313_955_682_050_6e-09; 2]),
            ((8.1, 10.1, 30.0, -50.0), [1.690_093_020_406_412e-09; 2]),
            ((2.5, 3.5, 90.0, -50.0), [0.108_030_060_759_629_7; 2]),
            ((72.0, 74.0, 85.0, -260.0), [3.406_222_207_673_738e-163; 2]),
            ((8.0, 8.000_000_000_1, 20.0, -50.0), [1.731_313_955_372_538_6e-09; 2]),
            ((60.0, 60.0, 90.0, -20.0), [2.655_396_249_200_643_7e-62; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_cut_excess_sign() {
    let a = -1.0 + f64::EPSILON / 2.0;
    let c = 2.0 / f64::EPSILON;
    let input = (a, c + 2.0, c, 3.0);
    // Re(Arb)
    let expected = [-2.000_000_000_000_000_4; 2];
    xsref::assert_close(both_orders(hyp2f1)(input), expected, f64::EPSILON, input);
}

#[test]
fn test_hyp2f1_f64_x_gt_1_rounded_euler_near_pole() {
    // c - a rounds to an integer. References: Re(Arb).
    let c = -2.0 - 2.0 * f64::EPSILON;
    xsref::assert_cases(
        both_orders(hyp2f1),
        5e-14,
        &[
            ((8.0, -1.0 - 2.0_f64.powi(-45), c, 1.001), [2.563_200_000_001_921e29; 2]),
            (
                (2.0, -1.0 - 4.0 * f64::EPSILON, c, 1.0 + 8.0 * f64::EPSILON),
                [3.568_119_231_764_857e44; 2],
            ),
            ((2.0, -6.0 + 2.0_f64.powi(-47), c, 2.0), [-1.080_863_910_568_913e19; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_cut_near_pole_subnormal_upper() {
    let b = -DENORM_MIN;
    let c = -1.0 - f64::EPSILON;
    for (a, c, x) in [(1.0, c, 1.5), (2.0, -2.0 - 2.0 * f64::EPSILON, 2.0), (2.0, c, 5e307)] {
        xsref::assert_cases(both_orders(hyp2f1), 0.0, &[((a, b, c, x), [1.0; 2])]);
    }
}

#[test]
fn test_hyp2f1_f64_cut_near_pole_huge_x() {
    let b = -1.0 - f64::EPSILON;
    let c = -1.0 + f64::EPSILON / 2.0;
    xsref::assert_cases(
        both_orders(hyp2f1),
        5e-14,
        &[
            // Re(Arb)
            ((1.0, b, c, 5e307), [1.500_000_000_000_236_5e308; 2]),
            ((1.0, b, c, 1e308), [f64::INFINITY; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_c_eq_b_large_exponent() {
    // for c = b and -1 <= x < 1, (1 - x)^-a (DLMF 15.4.6) without rounding 1 - x first, in
    // either order of a and b; references: Arb
    let args = [
        (-700.0, 0.5, -0.1, 9.437_992_127_672_448e28),
        (1e10, 0.3, 1e-12, 1.010_050_167_084_173),
        (-1e10, 0.3, -1e-9, 22_026.465_684_674_4),
        (-300.0, 0.5, -0.3, 1.524_072_728_821_744_3e34),
        (500.0, 2.5, 0.3, 2.824_749_841_015_858e77),
        (-150.5, -3.5, 0.7, 2.026_510_392_709_061_4e-79),
        // (not inf just below the overflow threshold)
        (-1024.0, 0.5, -0.999_999_999_999_999_9, 1.797_693_134_862_213_7e308),
    ];
    for (a, b, x, expected) in args {
        xsref::assert_cases(both_orders(hyp2f1), 0.0, &[((a, b, b, x), [expected; 2])]);
    }
}

#[test]
fn test_hyp2f1_f64_c_eq_b_x_lt_minus_1() {
    // for c = b, (1 - x)^-a (DLMF 15.4.6), in either order of a and b; references: Arb
    let c_eq_b = |(a, b, x): (f64, f64, f64)| both_orders(hyp2f1)((a, b, b, x));
    xsref::assert_cases(
        c_eq_b,
        1e-15,
        &[
            ((-20.0, -15.5, -2.0), [3_486_784_401.0; 2]),
            ((-20.0, -11.5, -1.796_264_745_767_867), [854_212_153.609_603_8; 2]),
            ((-40.0, -0.5, -3.5), [1.344_313_472_276_061_7e26; 2]),
            // (not inf for a tiny `a`)
            ((-1e-15, 5.0, -1.5), [1.000_000_000_000_000_9; 2]),
            ((-1e-14, 5.0, -10.0), [1.000_000_000_000_024; 2]),
            ((-1e-15, 2.5, -1e5), [1.000_000_000_000_011_5; 2]),
        ],
    );
    xsref::assert_cases(
        c_eq_b,
        0.0,
        &[
            // correctly rounded, also if `1 - x` rounds, or near a halfway point (Arb:
            // 2.068_550_481_565_191_884_6e-17, 3.162_277_660_168_390_719_0e-25 and
            // 1.216_544_397_990_848_077_5e26, 0.4986 ulp from the result)
            ((34.968_75, 5.0, -2.0), [2.068_550_481_565_192e-17; 2]),
            ((0.7, 5.0, -1e35), [3.162_277_660_168_390_6e-25; 2]),
            (
                (-4.997_835_996_417_962, -15.960_328_640_065_548, -165_684.5),
                [1.216_544_397_990_848_2e26; 2],
            ),
            // the smallest subnormal (Arb: 2.470_328_229_206_232_833_8e-324, just above half of
            // it)
            ((302.149_535_879_118_96, 5.0, -10.776_516_745_244_6), [DENORM_MIN; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_c_eq_b_tiny() {
    // for a tiny c = b < 0, (1 - x)^-a (DLMF 15.4.6), in either order of a and b; references: Arb
    xsref::assert_cases(
        |(a, b, x): (f64, f64, f64)| both_orders(hyp2f1)((a, b, b, x)),
        1e-15,
        &[
            (
                (2.0, -3.730_349_362_740_526e-14, 0.999_999_999_999_545_3),
                [4.835_703_278_458_517e24; 2],
            ),
            (
                (-3.0, -1.243_449_787_580_175_3e-14, -0.499_999_999_999_944_43),
                [3.374_999_999_999_624_7; 2],
            ),
            ((0.5, -1e-310, -1.0), [FRAC_1_SQRT_2; 2]),
            ((2.5, -5e-324, 0.5), [5.656_854_249_492_381; 2]),
        ],
    );
}

#[test]
fn test_hyp2f1_f64_underflow_rounding() {
    // Arb: 2_435_967_307_718_350.148 times the smallest subnormal
    let y = xsf::hyp2f1(
        48.693_394_922_270_65,
        95.590_479_273_532_74,
        -8.060_438_561_183_474,
        -918_661.856_710_704_3,
    );
    assert_eq!(y, 1.203_527_761_136_029e-308);
    // Arb: -3.223e-477121254709
    assert_eq!(xsf::hyp2f1(1e12, 5.5, 4.5, -2.0).to_bits(), (-0.0_f64).to_bits());
}

#[test]
fn test_hyp2f1_f64_rounded_euler_exponent_on_cut() {
    xsref::assert_nan(both_orders(hyp2f1), &[(32.000_000_000_000_01, 106.0, 97.0, 2.0)]);
    let input = (32.0, 106.0, 97.0, 2.0);
    xsref::assert_close(both_orders(hyp2f1)(input), [3.705_699_243_281_37e-4; 2], 1e-13, input);

    // The Euler polynomial is exactly 1 - x/2, so a nonintegral power still gives zero at x=2.
    let a = f64::EPSILON / 2.0;
    let b = 1.0 + f64::EPSILON;
    let c = f64::EPSILON;
    let input = (a, b, c, 2.0);
    xsref::assert_close(both_orders(hyp2f1)(input), [-0.0; 2], 0.0, input);
    xsref::assert_nan(
        both_orders(hyp2f1),
        &[(a, b, c, 2.0 - f64::EPSILON), (a, b, c, 2.0 + 2.0 * f64::EPSILON)],
    );
}

#[test]
fn test_hyp2f1_f64_x_gt_1_near_integer_exponent_symmetric() {
    // NaN in both orders of a and b, where c - a - b is near an integer, but not one, so that
    // 2F1 is complex, also where it is at or near one in only one order (#1687, #2341); xsf
    // gives NaN in one order, and inf or a value in the other. Arb (principal branch):
    // -0.21644 + 1.6e-14i, -0.019047 + 4.0e-16i, -12.738 - 4.5e-12i, 2.7e-1980 + 4.5e-1994i,
    // 1.6559 - 2.1e-13i, 1.0000 - 6.3e-15i, 0.99999999999994 - 6.8e-15i, 0.0092578 + 1.4e-15i;
    // and where c - a - b is exactly an integer but the Euler transformation doesn't terminate:
    // 57.290 - 3.8e-14i, -0.056206 - 2923.0i
    let args = [
        (32.0, 2.381_415_082_656_166_5e-14, 1.957_691_271_250_615_3e-14, 149.664_072_955_019_1),
        (1.000_000_000_000_006_7, 136.0, 136.0, 53.501_842_110_012_255),
        (65.0, -1.210_262_194_225_493_4e-13, -1.761_923_088_622_502e-14, 2.0),
        (
            112.999_999_999_999_99,
            14.999_999_999_999_995,
            -1.189_586_909_929_237_5e-13,
            5.711_058_107_196_326e130,
        ),
        (
            128.0,
            4.130_226_448_299_168e-14,
            -6.297_507_024_813_356e-14,
            2.136_283_112_770_334_5e151,
        ),
        (20.0, 1.993_321_724_492_374e-15, 16.000_000_000_000_004, 2.0),
        (
            -144.999_999_355_938_23,
            2.173_289_950_240_383e-15,
            -147.999_999_355_938_23,
            620_584_238_963.234_5,
        ),
        (2.0, -0.055_804_321_741_268_32, -1.055_804_321_741_268_7, 19.0),
        (-2.875_000_000_000_002, 2.000_000_000_000_001_8, -3.875_000_000_000_000_4, 1.25),
        (-14.499_999_999_999_998, 1.000_000_000_000_001_8, -15.499_999_999_999_996, 20.0),
    ];
    xsref::assert_nan(both_orders(hyp2f1), &args);
}

#[test]
fn test_hyp2f1_f64_x_gt_1_integer_exponent_symmetric() {
    // c - a - b is exactly -4 and -2, but rounds to a non-integer in one order of a and b, and
    // c - a or c - b is a negative integer, so that the Euler transformation is real (Arb)
    xsref::assert_cases(
        both_orders(hyp2f1),
        1e-13,
        &[
            (
                (-5.125_000_000_000_001, 2.0, -7.125_000_000_000_001, 2.0),
                [2.672_753_311_851_056; 2],
            ),
            (
                (1.0, -14.499_999_999_999_998, -15.499_999_999_999_998, 2.0),
                [-1.129_032_258_064_516_2; 2],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_centered_underflow() {
    // Arb at the binary64 inputs: both components round to zero, positive in the first case.
    xsref::assert_cases(hyp2f1_parts, 0.0, &[((-1.04e6, 3.0, 1.0, c64(0.5, 0.0)), [0.0; 2])]);
    for (a, b, c, z) in [
        (-150.0, 3.0, 1.0, c64(0.999, 0.001)),
        (-1094.0, 3.0, 1.0, c64(0.5, -0.001)),
        (-0.5, -2000.0, -2.5, c64(1.25, 0.125)),
        (-2000.0, -2000.0, -2002.0, c64(0.5, 0.1)),
        (-1100.0, 1100.0, 1101.0, c64(1.0, DENORM_MIN)),
        (-1100.0, 1100.0, 1102.0, c64(1.25, -0.0)),
    ] {
        assert_eq!(xsf::hyp2f1(a, b, c, z), c64(0.0, 0.0), "{a}, {b}, {c}, {z}");
    }
}

#[test]
fn test_hyp2f1_c64_centered_population_polynomial() {
    // Pearson, Olver and Porter, Table A.2 case 16, with an off-axis ordinate.
    let z = c64(FRAC_1_SQRT_2, 0.01);
    let cases = [(
        (-100.0, -200.0, -299.999_999_999, z),
        [-1.832_446_212_804_294_4e-32, -2.699_124_054_158_986e-31],
    )];
    xsref::assert_cases(hyp2f1_parts, 1e-13, &cases);
    xsref::assert_cases(swapped(hyp2f1_parts), 1e-13, &cases);

    // Arb at both binary64 inputs around a near-integer population root.
    for (x, expected) in [
        (0.955_144_145_039_975_6, 4.465_417_203_032_561e-124),
        (0.955_144_145_039_975_7, -1.856_100_292_981_34e-123),
    ] {
        let y = xsf::hyp2f1(-100.0, -200.0, -224.999_999_999_999_97, c64(x, -0.0));
        assert!((y.re - expected).abs() < 1e-131);
        assert_eq!(y.im.to_bits(), 0.0_f64.to_bits());
    }
}

#[test]
fn test_hyp2f1_c64_unresolved_population_polynomial() {
    let z = c64(1.0, 1.0);
    let y = xsf::hyp2f1(-1200.0, -2000.0, -3200.0, z);
    // Arb finite sum. A future solution can return a finite result at this scale.
    let expected = c64(-1.982_714_984_309_758e-98, 2.089_452_355_842_588e-98);
    assert!(y.is_nan() || (y - expected).norm() <= expected.norm());
}

#[test]
fn test_hyp2f1_c64_nonnegative_population_polynomial() {
    // Pearson, Olver and Porter, Table A.2 case 16.
    let x = FRAC_1_SQRT_2;
    let expected = [2.653_635_302_903_685_6e-31, 0.0];
    xsref::assert_cases(
        hyp2f1_parts,
        1e-13,
        &[
            ((-100.0, -200.0, -299.999_999_999, c64(x, 0.0)), expected),
            ((-100.0, -200.0, -299.999_999_999, c64(x, -0.0)), expected),
        ],
    );
    for imag in [0.0, -0.0] {
        // N = K + n - 1 gives a zero constant coefficient in 1 - z.
        let y = xsf::hyp2f1(-100.0, -200.0, -299.0, c64(1.0, imag));
        assert_eq!(y.re, 0.0);
        assert_eq!(y.im.to_bits(), 0.0_f64.to_bits());
    }
}

#[test]
fn test_hyp2f1_c64_real_polynomial_near_one() {
    // Arb; the terms of the series cancel near z = 1 (jorenham/xsf-rust#2211).
    let cases = [
        ((-44.0, 1.06, -1.856_984_912_833_326, 1.0), [-0.035_524_249_588_294_71, 0.0]),
        ((-30.0, 20.25, -9.75, 1.0), [2_276_618_356.587_293_6, 0.0]),
        (
            (-70.0, 34.547_259_441_692_82, -23.998_630_037_442_19, 1.000_000_000_011_891_6),
            [-716_883_681.526_757_1, 0.0],
        ),
        (
            (0.914_864_001_003_731_6, -75.0, -24.971_086_673_375_95, 0.999_999_999_013_385),
            [-2.156_742_200_728_316_6, 0.0],
        ),
    ];
    for imag in [0.0, -0.0] {
        xsref::assert_cases(|(a, b, c, x)| hyp2f1_parts((a, b, c, c64(x, imag))), 4e-16, &cases);
    }

    // Arb: 0.5000000000000000001 and -0.5000000000000000004 times the smallest subnormal, just
    // past the ties that the rounded products sit on.
    let (p80, p81) = (2.0_f64.powi(80), 2.0_f64.powi(81));
    for imag in [0.0, -0.0] {
        let y = xsf::hyp2f1(-1075.0, p80, p81, c64(1.0, imag));
        assert_eq!(y.re.to_bits(), DENORM_MIN.to_bits());
        let y = xsf::hyp2f1(-1075.0, -3.0 * p80, -p81, c64(1.0, imag));
        assert_eq!(y.re.to_bits(), (-DENORM_MIN).to_bits());
    }

    // Exact rationals (Chu-Vandermonde); the rounding of 2^-1022 and below is open to the
    // double-double bound, and the series is far off.
    for (a, bits) in [
        (-1022.0, 0x0010_0000_0000_0000),
        (-1023.0, 0x0008_0000_0000_0000),
        (-1024.0, 0x0004_0000_0000_0000),
    ] {
        for imag in [0.0, -0.0] {
            let y = xsf::hyp2f1(a, -p80, -p81, c64(1.0, imag));
            assert_eq!(y.re.to_bits(), bits);
        }
    }

    // Arb; the real overload keeps its rounding near the subnormal range.
    for (a, b, bits) in [
        (-1022.0, -549_755_813_888.5, 0x000f_ffff_805f_f1fb),
        (-1023.0, -549_755_813_888.5, 0x0007_ffff_c010_00ff),
        (-1024.0, -549_755_813_888.5, 0x0003_ffff_dff8_0080),
        (-1025.0, -549_755_813_888.75, 0x0001_ffff_efef_fd40),
    ] {
        let y = xsf::hyp2f1(a, b, -1_099_511_627_776.0, 1.0);
        assert_eq!(y.to_bits(), bits);
    }

    // Arb: 70368752623712.5049 times the smallest subnormal, which rounds up.
    for imag in [0.0, -0.0] {
        let y = xsf::hyp2f1(-1028.0, 2.0_f64.powi(41), 2.0_f64.powi(42), c64(1.0, imag));
        assert_eq!(y.re.to_bits(), 0x0000_4000_0080_e061);
    }

    // Arb; the series lies outside the open subnormal rounding (jorenham/xsf-rust#3701).
    let input = (-604.0, 67.5, 31.5, c64(0.75, 0.0));
    xsref::assert_close(hyp2f1_parts(input), [1.196_399_179_411_951e-308, 0.0], 1e-15, input);
}

#[test]
fn test_hyp2f1_c64_beta_binomial_polynomial() {
    // Pearson, Olver and Porter, Table A.2 case 18, and its off-axis continuation.
    let on_axis = 1.661_006_238_211_309e-7;
    let cases = [
        ((-300.0, 5.0, 10.0, c64(0.5, 0.0)), [on_axis, 0.0]),
        ((-300.0, 5.0, 10.0, c64(0.5, -0.0)), [on_axis, 0.0]),
        ((-300.0, 5.0, 10.0, c64(0.5, DENORM_MIN)), [on_axis, -0.0]),
        (
            (-300.0, 5.0, 10.0, c64(0.5, 0.01)),
            [1.651_579_371_189_262_2e-7, -1.612_740_700_807_058e-8],
        ),
        // Degrees above the 1e6 limit of the double-double polynomial, with Arb references from
        // F(-n, b; b + 1; x) = b x^-b B_x(b, n + 1) (DLMF 8.17.7).
        ((-1.04e6, 0.5, 1.5, c64(0.5, 0.0)), [0.001_228_975_180_481_789, 0.0]),
        ((-1.04e6, 2.0, 3.0, c64(0.9, 0.0)), [2.282_848_261_813_972_7e-12, 0.0]),
        ((-1.04e6, 68.0, 69.0, c64(1.0, 0.0)), [1.718_743_964e-313, 0.0]),
    ];
    xsref::assert_cases(hyp2f1_parts, 1e-14, &cases);
    xsref::assert_cases(swapped(hyp2f1_parts), 1e-14, &cases);

    let y = DENORM_MIN;
    let value = xsf::hyp2f1(-3.0, 0.125, 0.25, c64(2.0, y));
    assert_eq!(value, c64(0.0, -y));

    // The interior probabilities are subnormal, while both endpoint probabilities are normal.
    let value = xsf::hyp2f1(-32.0, y, 16.0 * y, c64(2.0, y));
    assert_eq!(value.re, 1.0);
}

#[test]
fn test_hyp2f1_c64_uniform_beta_binomial_polynomial() {
    // The 1000 equally weighted powers of -i sum to zero.
    for (a, b) in [(-999.0, 1.0), (1.0, -999.0)] {
        assert_eq!(xsf::hyp2f1(a, b, 2.0, c64(1.0, 1.0)), c64(0.0, 0.0));
    }
    let value = xsf::hyp2f1(-1000.0, 1.0, 2.0, c64(1.0, 1.0));
    assert_eq!(value, c64(1.0 / 1001.0, 0.0));

    // At x=-1 the derivative is -sum(k*2^(k-1), k=1..10)/11.
    let y = DENORM_MIN;
    let value = xsf::hyp2f1(-10.0, 1.0, 2.0, c64(-1.0, y));
    assert_eq!(value.im, -f64::from_bits(838));
}

#[test]
fn test_hyp2f1_c64_nonterminating_beta_endpoints() {
    // Neighbors of the degree-300 beta-binomial polynomial, checked with Arb.
    let degree = -300.0_f64;
    let cases = [
        (
            (5.0, degree.next_down(), 10.0, c64(0.5, 0.875)),
            [-4.379_935_823_703_022e-8, -3.095_636_837_235_489e-8],
        ),
        (
            (5.0, degree.next_up(), 10.0, c64(0.5, 0.875)),
            [-4.379_935_823_702_598e-8, -3.095_636_837_236_046e-8],
        ),
        (
            (4.96, -300.01, 10.26, c64(0.5, 0.875)),
            [-8.234_050_476_240_338e-9, -9.331_698_463_661_137e-9],
        ),
        (
            (5.0, -300.01, 10.0, c64(0.3, 0.35)),
            [-1.266_497_033_807_951_7e-7, 2.263_173_931_583_558_2e-7],
        ),
        (
            (5.0, -300.01, 10.0, c64(0.1, 0.1)),
            [-6.794_542_122_765_471e-5, 3.268_748_884_411_728_4e-5],
        ),
    ];
    for f in [hyp2f1_parts, hyp2f1_conj_parts] {
        for (input, expected) in cases {
            let [value, reversed] = both_orders(f)(input);
            xsref::assert_close(value, expected, 1e-13, input);
            assert_eq!(value, reversed, "{input:?}");
        }
    }
}

#[test]
fn test_hyp2f1_c64_continued_beta_endpoints() {
    // Upper parameters outside (0, c), Arb at the exact binary64 inputs, also at conj(z).
    let cases = [
        (
            (-1.111, -186.000_000_01, 6.684, c64(0.3024, -0.9576)),
            [8.200_280_364_814_066, -39.759_998_653_624_79],
        ),
        (
            (9.376, -220.01, 4.227, c64(0.641, 0.8724)),
            [345.211_447_704_520_9, -468.688_508_593_692_35],
        ),
        (
            (-8.919, -290.1, -14.603, c64(0.5083, -0.8412)),
            [4_977_639_494_430.354, 394_482_200_962.892_1],
        ),
        // Beta weights that become positive only after some terms (#2196).
        (
            (15.721, -195.000_000_01, 10.485, c64(0.4629, -0.82)),
            [-26_174.548_093_036_19, -21_145.469_873_452_86],
        ),
        (
            (-10.942, -237.7, 2.665, c64(0.191, -0.9311)),
            [-7_999_836_103_064_486.0, -3.448_356_132_091_734_4e16],
        ),
        (
            (6.947, -112.1, -6.673, c64(0.0614, -1.0782)),
            [-3.957_013_494_587_168_3e37, 8.340_986_540_764_63e37],
        ),
    ];
    xsref::assert_cases(hyp2f1_parts, 1e-13, &cases);
    xsref::assert_cases(swapped(hyp2f1_parts), 1e-13, &cases);
    xsref::assert_cases(hyp2f1_conj_parts, 1e-13, &cases);
    xsref::assert_cases(swapped(hyp2f1_conj_parts), 1e-13, &cases);
}

#[test]
fn test_hyp2f1_c64_bounded_beta_endpoints() {
    // Arb at the exact binary64 inputs, for the Maclaurin, 1-z and Lopez-Temme branches.
    xsref::assert_cases(
        hyp2f1_parts,
        1e-13,
        &[
            (
                (0.01, -511.25, 18.5, c64(0.6, 0.65)),
                [0.967_979_874_654_141_3, -0.007_721_775_925_775_515],
            ),
            (
                (0.1, -511.25, 60.25, c64(0.6, 0.65)),
                [0.807_197_391_822_483, -0.059_627_255_560_974_76],
            ),
            (
                (
                    17.436_526_379_426_883,
                    -262.607_783_337_137_56,
                    -4.107_616_462_053_837,
                    c64(0.692_319_341_845_220_6, 0.771_824_920_500_580_2),
                ),
                [3.788_486_882_792_124_4e18, 1.294_448_414_931_332_6e18],
            ),
            (
                (17.5, -112.25, -4.25, c64(0.69, 0.77)),
                [1.033_660_244_712_832e22, -3.088_906_435_499_98e22],
            ),
            (
                (17.5, -160.25, -8.25, c64(0.5, 0.875)),
                [2.423_205_835_774_955_5e38, -1.034_238_544_106_626_8e39],
            ),
            (
                (19.75, -140.5, -19.75, c64(0.5, 0.875)),
                [-7.256_005_258_380_462e49, -1.742_596_665_142_389_3e50],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_keeps_continuation() {
    for (input, expected, rtol, overlap) in [
        // Arb at the exact binary64 inputs. The bounded endpoint is 6.8e-12 away in relative norm.
        (
            (19.75, -33.13, -20.75, c64(0.1, -0.9)),
            c64(6.356_880_644_111_257e22, 3.537_475_363_802_102_5e23),
            9e-14,
            None,
        ),
        // The second solution agrees with Arb to 7.8e-15 and differs from the endpoint by 7e-15.
        (
            (22.625, -51.1875, -16.3125, c64(0.75, 0.625)),
            c64(5.418_190_619_225_868e27, 1.191_138_096_612_474_5e27),
            9e-15,
            Some((
                c64(5.418_190_619_225_911e27, 1.191_138_096_612_468e27),
                c64(5.418_190_619_225_872e27, 1.191_138_096_612_481_8e27),
            )),
        ),
    ] {
        let actual = hyp2f1_complex(input);
        xsref::assert_close(actual, expected, rtol, input);
        if let Some((continuation, endpoint)) = overlap {
            assert!((actual - continuation).norm() < (actual - endpoint).norm(), "{actual}");
        }
    }
}

#[test]
fn test_hyp2f1_c64_beta_endpoints_tiny_imaginary_part() {
    // The series retains a small imaginary part that is poorly resolved by the contour.
    let input = (1.0, -48.125, 2.0, c64(0.01, 1e-24));
    let expected = [0.793_180_702_499_857_2, -1.766_655_712_908_216_4e-23];
    xsref::assert_close(hyp2f1_parts(input), expected, 1e-13, input);
}

#[test]
fn test_hyp2f1_c64_real_beta_binomial_projection() {
    // This endpoint is exactly halfway between two normal floats.
    let midpoint = xsf::hyp2f1(-30.0, 1.5, 3.0, c64(1.0, 0.0));
    assert_eq!(midpoint.re, 0.012_615_460_793_392_621);

    // At z = 1 the polynomial equals the ratio (c-b)_n / (c)_n.
    let input = (-1000.0, 49.99, 50.0, c64(1.0, 0.0));
    xsref::assert_close(hyp2f1_parts(input), [1.963_950_023_010_045e-90, 0.0], 1e-14, input);

    // Adjacent lower parameters straddle 1.5 times the smallest subnormal.
    let c = 1_188.019_841_343_689_2_f64;
    let next_c = c.next_up();
    for (c, units) in [(c, 2), (next_c, 1)] {
        let value = xsf::hyp2f1(-300.0, c - 1.0, c, c64(1.0, 0.0));
        assert_eq!(value.re.to_bits(), units);
        assert_eq!(value.im.to_bits(), 0);
    }
}

#[test]
fn test_hyp2f1_c64_ferrers_half_integer_order() {
    // Hypergeometric factors of the half-integer order Ferrers modes at degree -1/2.
    // Arb references at the exact binary64 inputs.
    let cases = [
        ((0.5, 0.5, 0.5 - 64.0, c64(0.5, 0.0)), [1.996_097_839_737_260_4, 0.0]),
        (
            (0.5, 0.5, 0.5 - 63.0, c64(0.5, 1e-9)),
            [3.219_506_205_712_21e-14, -2.535_044_256_466_293_4e-7],
        ),
        (
            (0.5, 0.5, 0.5 - 63.0, c64(0.5, 2.0_f64.powi(-515))),
            [2.798_296_521_731_244e-306, -2.363_402_979_174_737_7e-153],
        ),
        (
            (0.5, 0.5, 0.5 - 256.0, c64(0.1, 0.001)),
            [0.999_902_195_854_822_2, -9.776_095_906_174_828e-7],
        ),
        ((0.5, 0.5, 0.5 - 32.0, c64(1.25, 0.0)), [0.0, 5.216_678_312_147_949e22]),
        // Tiny ordinate above the cut whose unscaled derivative overflows (jorenham/xsf-rust#3701).
        (
            (0.5, 0.5, 0.5 - 1015.0, c64(2.0, 1e-200)),
            [2.521_839_514_034_386_6e108, 4.966_697_666_932_327e305],
        ),
    ];
    xsref::assert_cases(unsigned_zeros(hyp2f1_parts), 2e-13, &cases);
    xsref::assert_cases(unsigned_zeros(hyp2f1_conj_parts), 2e-13, &cases);
    assert_eq!(xsf::hyp2f1(0.5, 0.5, -62.5, c64(0.5, 0.0)), c64(0.0, 0.0));
    // The large-order differences are individually smaller than an ulp of the sum.
    assert_eq!(
        xsf::hyp2f1(0.5, 0.5, -299_999.5, c64(-2.0_f64.powi(-20), 0.0)).re,
        1.000_000_000_000_794_7
    );
    // The linear term rounds to exactly 64 subnormal units.
    for sign in [-1.0, 1.0] {
        let z = c64(0.0, sign * f64::from_bits(1 << 20));
        assert_eq!(xsf::hyp2f1(0.5, 0.5, -4095.5, z).im, -sign * f64::from_bits(64));
    }
}

#[test]
fn test_hyp2f1_c64_negative_lower_parameter() {
    // Pearson et al., Table A.2, case 19, and nearby complex arguments (Arb).
    let expected_re = -3.852_027_081_523_918_5e32;
    let im = 2.348_714_413_894_915_6e-288;
    xsref::assert_cases(
        hyp2f1_parts,
        4e-14,
        &[
            ((10.0, 5.0, -300.5, c64(0.5, 0.0)), [expected_re, 0.0]),
            ((10.0, 5.0, -300.5, c64(0.5, -0.0)), [expected_re, 0.0]),
            ((10.0, 5.0, -300.5, c64(0.5, DENORM_MIN)), [expected_re, -im]),
            ((10.0, 5.0, -300.5, c64(0.5, -DENORM_MIN)), [expected_re, im]),
            (
                (10.0, 5.0, -300.5, c64(0.5, 0.125)),
                [-2.349_497_872_024_921e32, -9.112_118_651_455_808e31],
            ),
            (
                (10.0, 5.0, -300.5, c64(0.8, 0.380_580_885_090_989_36)),
                [-1.208_133_589_671_797_6e128, 9.531_361_570_497_277e127],
            ),
            (
                (10.0, 5.0, -300.5, c64(0.8, 0.380_580_885_090_989_4)),
                [-1.208_133_589_671_798_1e128, 9.531_361_570_496_575e127],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_negative_lower_parameter_legacy_accurate() {
    // Arb at the exact binary64 inputs. The c-down value is less accurate.
    let input = (
        19.714_877_719_930_925,
        1.135_255_778_495_805_7,
        -20.875,
        c64(0.01, 0.250_827_529_860_137_1),
    );
    let expected = [-0.708_328_569_167_549_8, -0.060_416_415_146_359_134];
    xsref::assert_close(hyp2f1_parts(input), expected, 5e-13, input);
}

#[test]
fn test_hyp2f1_c64_negative_lower_parameter_c_down() {
    // Arb at the exact binary64 inputs. The connection cancels completely, or its gamma ratios
    // overflow.
    let input = (0.125, 250.0, -2.75, c64(0.8125, DENORM_MIN));
    let expected = [-4.010_669_060_041_866e189, -2.679_470_116_244_821e-131];
    xsref::assert_close(hyp2f1_parts(input), expected, 5e-14, input);
    let input = (10.0, 400.0, -600.5, c64(0.351_562_5, 0.0));
    xsref::assert_close(hyp2f1_complex(input).re, -1.718_794_060_874_630_4e231, 1e-14, input);
}

#[test]
fn test_hyp2f1_c64_negative_lower_parameter_upper_recurrence() {
    // Arb at the exact binary64 inputs, via DLMF 15.10.17.
    let cases = [
        (
            (-42.1, -97.7, -914.8, c64(0.15, -0.87)),
            [-0.441_895_885_437_036_56, -0.484_701_579_278_650_43],
        ),
        (
            (-40.25, -5.25, -3000.5, c64(0.5, -0.8)),
            [0.964_045_883_079_810_9, 0.054_776_461_617_222_21],
        ),
        (
            (-40.25, -5.25, -700.5, c64(0.55, 0.75)),
            [0.826_321_474_465_085_9, -0.197_149_293_562_562_56],
        ),
        (
            (-40.25, -5.25, -900.25, c64(0.5, -0.7)),
            [0.878_014_201_220_577_8, 0.149_259_318_233_232_57],
        ),
        (
            (-5.25, -40.5, -900.25, c64(0.5, -0.7)),
            [0.877_230_817_622_153_3, 0.150_091_258_093_192_38],
        ),
        (
            (-1.32, -147.3, -373.5, c64(0.531, 0.763)),
            [0.711_251_285_731_370_4, -0.370_413_534_712_968_45],
        ),
        ((-40.25, -5.25, -900.5, c64(0.5, 0.0)), [0.887_985_120_145_898_4, 0.0]),
    ];
    xsref::assert_cases(unsigned_zeros(hyp2f1_parts), 5e-14, &cases);
    xsref::assert_cases(unsigned_zeros(swapped(hyp2f1_parts)), 5e-14, &cases);
}

#[test]
fn test_hyp2f1_c64_negative_lower_parameter_connection() {
    // Arb at the exact binary64 inputs. The power z^(1-c) amplifies rounding for large -c.
    for (input, expected, rtol) in [
        (
            (
                48.182_200_865_203_15,
                36.346_344_282_079_976,
                -462.5,
                c64(0.367_892_340_752_568_55, 0.0),
            ),
            [-5.961_484_280_097_055_4e32, 0.0],
            1e-13,
        ),
        (
            (
                0.218_038_636_317_081_54,
                17.265_619_719_555_445,
                -499.003_703_751_683_4,
                c64(0.212_418_840_135_297_27, 0.737_066_445_331_071_8),
            ),
            [0.998_315_176_639_864_1, -0.005_506_388_833_780_157],
            1e-15,
        ),
        (
            (
                37.017_066_355_571_25,
                18.820_456_630_672_53,
                -455.5,
                c64(0.066_319_771_490_485_67, 0.696_745_444_703_667_1),
            ),
            [0.426_933_370_197_611_1, -0.749_970_908_904_107_3],
            1e-15,
        ),
        (
            (
                35.814_904_418_297_68,
                5.870_706_585_831_542,
                -13_409.206_097_240_702,
                c64(0.321_249_329_126_809, 0.030_792_978_506_227_82),
            ),
            [0.994_977_840_225_617, -0.000_479_923_719_001_871_2],
            1e-15,
        ),
        // The gamma ratios overflow or underflow.
        ((1e-310, 1.0, -600.5, c64(0.82, 0.0)), [-4.071_648_340_424_102_6e86, 0.0], 2e-13),
        ((10.0, 400.0, -3000.5, c64(0.351_562_5, 0.0)), [0.632_731_795_534_758_4, 0.0], 1e-15),
        (
            (10.0, 250.0, -3200.25, c64(0.25, 0.125)),
            [0.820_048_634_846_336_2, -0.078_710_402_110_502_63],
            1e-15,
        ),
        (
            (
                1_625.795_720_232_304_8,
                1_464.348_873_264_744_5,
                -1_804.840_375_426_593_3,
                c64(0.043_341_339_953_302_65, 0.000_380_527_842_563_327_6),
            ),
            [2.103_216_361_252_056_2e-24, -1.030_477_013_920_713_7e-24],
            2e-13,
        ),
        // Certified c-down guards: subnormal seed term, exhausted seed series, exponent > 1023,
        // overflowing enclosure bound, and inexact +1 shift (jorenham/xsf-rust#3701).
        ((20.0, 1e-307, -10.5, c64(0.5, 0.0)), [1.0, 0.0], 1e-15),
        (
            (255.0, 255.0, -0.5, c64(0.7, 0.53)),
            [9.053_874_370_755_002e255, 3.545_788_871_757_223_8e255],
            3e-13,
        ),
        (
            (257.0, 257.0, -0.5, c64(0.7, 0.53)),
            [4.649_277_472_805_171_3e257, -8.300_656_869_595_853e257],
            5e-13,
        ),
        (
            (200.0, 200.0, -50.5, c64(0.5, 0.5)),
            [5.098_424_766_807_127e232, 1.991_207_127_995_326e232],
            6e-13,
        ),
        (
            (0.1, 30.0, -30.5, c64(0.5, 1e-200)),
            [-3.026_738_500_317_729_3e25, -5.557_988_214_703_144e-173],
            1e-13,
        ),
    ] {
        xsref::assert_close(unsigned_zeros(hyp2f1_parts)(input), expected, rtol, input);
    }
}

#[test]
fn test_hyp2f1_c64_negative_lower_parameter_componentwise() {
    // Arb at the exact binary64 inputs, componentwise.
    let input = (2.0_f64.powi(-46), 16.0, -300.25, c64(0.078_125, 2.0_f64.powi(-540)));
    let expected = [0.999_999_999_999_999_9, -2.094_772_308_230_493_7e-178];
    for f in [hyp2f1_parts, hyp2f1_conj_parts] {
        xsref::assert_close(f(input), expected, 1e-14, input);
    }
    let input = (4.0, 1.125, -300.5, c64(0.078_125, 0.0));
    let expected = [0.998_831_693_479_051_2, 0.0];
    xsref::assert_close(unsigned_zeros(hyp2f1_parts)(input), expected, f64::EPSILON, input);
}

#[test]
fn test_hyp2f1_c64_negative_lower_parameter_slow_tail() {
    // Arb at the exact binary64 inputs, componentwise. The 1 - z series of the connection
    // converges slowly.
    let (a, b, c) = (73.680_102_833_806_94, 117.940_314_118_962_05, -40.141_963_360_724_26);
    let (x, y) = (0.008_982_543_883_583_44, 0.006_264_459_310_953_478);
    let (re, im) = (0.048_352_207_278_304_735, 0.142_312_799_167_885_72);
    for (input, expected, rtol) in [
        (
            (
                73.741_988_378_154_32,
                77.312_817_555_681_2,
                -27.195_599_170_424_025,
                c64(0.010_675_248_312_002_528, 0.0),
            ),
            [0.160_856_938_961_155_2, 0.0],
            [1e-14, 0.0],
        ),
        (
            (
                158.287_121_924_868_96,
                144.693_188_697_127_54,
                -39.322_275_314_486_54,
                c64(0.004_380_685_242_286_605, 0.0),
            ),
            [0.087_574_706_153_352_65, 0.0],
            [5e-14, 0.0],
        ),
        ((a, b, c, c64(x, -y)), [re, im], [2e-13, 1e-14]),
        ((a, b, c, c64(x, y)), [re, -im], [2e-13, 1e-14]),
    ] {
        let actual = unsigned_zeros(hyp2f1_parts)(input);
        xsref::assert_close(actual[0], expected[0], rtol[0], input);
        xsref::assert_close(actual[1], expected[1], rtol[1], input);
    }
}

#[test]
fn test_hyp2f1_c64_maclaurin_tiny_a_growth() {
    // Arb at the exact binary64 inputs, componentwise. An early term is negligible, but later
    // ones grow back.
    for (input, expected, rtol) in [
        ((1e-20, 700.0, 240.125, c64(0.5, 0.0)), [1.000_007_275_456_677, 0.0], 2e-16),
        ((1e-20, 700.0, 240.125, c64(0.45, 0.0)), [1.000_000_000_000_087_5, 0.0], 2e-16),
        ((-1e-20, 700.0, 240.125, c64(0.5, 0.0)), [0.999_992_724_543_323_1, 0.0], 2e-16),
        ((6e-29, 700.0, 240.125, c64(0.5, 0.0)), [1.000_000_000_000_043_7, 0.0], 2e-16),
        ((1e-300, 1600.0, 10.125, c64(0.5, 0.0)), [8.067_451_349_912_805e154, 0.0], 1e-14),
        (
            (-1.000_000_000_000_003_8, 0.0534, -1.63, c64(0.8914, 0.0)),
            [1.029_202_920_245_400_3, 0.0],
            2e-16,
        ),
        // Growing tail with negligible mass, and one that exhausts the tail sum
        // (jorenham/xsf-rust#3701).
        ((1e-22, 15.0, 1.5, c64(0.5, 0.0)), [1.0, 0.0], 2e-16),
        ((1e-234, 230.0, 0.5, c64(0.89, 0.0)), [1.000_000_000_000_001_3, 0.0], 4e-15),
    ] {
        xsref::assert_close(hyp2f1_parts(input), expected, rtol, input);
    }
    // For a complex z, the terms cancel strongly.
    for (input, expected, rtol) in [
        (
            (1e-20, 700.0, 240.125, c64(0.5, 0.1)),
            [1.000_000_000_003_764_8, -5.632_690_310_646_517e-12],
            [2e-16, 1e-8],
        ),
        ((1e-16, 100.0, 50.125, c64(0.5, 0.5)), [1.0, 1.578_452_919_583_920_6e-16], [0.0, 1e-12]),
    ] {
        let actual = hyp2f1_parts(input);
        xsref::assert_close(actual[0], expected[0], rtol[0], input);
        xsref::assert_close(actual[1], expected[1], rtol[1], input);
    }
    // Here the later terms take too many steps to sum.
    let cases = [
        ((1e-20, 700.0, 240.125, c64(0.84, 0.0)), c64(1.119_560_506_102_335e168, 0.0)),
        ((1e-20, 700.0, 240.125, c64(0.875, 0.0)), c64(1.211_266_093_686_638_2e213, 0.0)),
    ];
    xsref::assert_cases(hyp2f1_complex, 1e-15, &cases);
    // Here the later terms cancel to below their rounding errors.
    let (a, b, c) = (6.077_191_929_165_988e-17, 1_109.068_702_298_363_9, 50.284_871_626_278_594);
    let input = (a, b, c, c64(0.332_873_860_275_033_1, -0.666_992_080_834_871_5));
    let expected = c64(0.999_999_999_999_999_8, -1.202_633_650_545_082_3e-16);
    xsref::assert_close_atol(hyp2f1_complex(input), expected, 0.0, 2e-15, input);
}

#[test]
fn test_hyp2f1_c64_maclaurin_tail_below_head_rounding() {
    // Arb at the exact binary64 inputs, componentwise. The later terms after a small one are
    // below the rounding of the earlier ones.
    let input = (
        -1.000_001_899_260_690_3,
        -1.001_935_782_943_842_2,
        -16.999_997_374_621_41,
        c64(0.122_588_934_300_364_26, 0.301_389_961_311_846_87),
    );
    let [re, im] = hyp2f1_parts(input);
    xsref::assert_close(re, 0.992_774_912_227_954_1, 2e-16, input);
    xsref::assert_close(im, -0.017_763_176_883_007_648, 2e-13, input);
}

#[test]
#[expect(
    clippy::excessive_precision,
    reason = "keep 17 digits of the Arb references"
)]
fn test_hyp2f1_c64_near_integer_balance() {
    // Arb at the exact binary64 inputs. Swapping a and b changes whether c - a - b rounds to -1.
    for (input, expected, rtol) in [
        (
            (
                87.0,
                14.128_213_467_658_496,
                100.128_213_467_658_5,
                c64(0.900_000_000_000_522_8, -1.102_182_119_233_258_1e-16),
            ),
            [15_177_735_042.591_150, -0.000_129_792_268_759_835_37],
            1e-13,
        ),
        (
            (
                98.892_847_372_234_46,
                11.083_148_115_601_771,
                108.975_995_487_836_23,
                c64(0.908_519_192_611_298_7, 0.0),
            ),
            [812_270_098.874_600_64, 0.0],
            1e-13,
        ),
        (
            (
                106.084_570_371_679_9,
                15.460_410_628_027_416,
                120.544_980_999_707_32,
                c64(0.920_908_283_034_062_1, 5.757e-8),
            ),
            [1_735_826_476_396.611_8, 10_326_804.787_820_954],
            1e-13,
        ),
        // Just above the cut, with balance close to -2 (#3145).
        (
            (-0.7428, -1.364, -4.1068 - 1.42e-10, c64(1.031, 8.21e-11)),
            [35.695_857_876_208_414, 1.482_750_478_379_100_3],
            5e-16,
        ),
    ] {
        let [actual, reversed] = both_orders(unsigned_zeros(hyp2f1_parts))(input);
        assert_eq!(actual, reversed, "{input:?}");
        xsref::assert_close(actual, expected, rtol, input);
    }

    // Arb at the exact binary64 inputs on both sides of the real axis.
    for (input, expected, rtol) in [
        (
            (1.3e-7, -21.0 - 1.01e-7, -25.0 - 1e-9, c64(1.03, 0.0)),
            [1.000_917_305_866_375_2, 4.124_920_507_328_567e-5],
            5e-14,
        ),
        // Closer to the lower pole, the absolute bound still masks the imaginary correction.
        (
            (1.27e-7, -21.0 - 2.27e-7, -25.0 - 7e-15, c64(1.07, 0.0)),
            [35.588_906_572_117_985, 12.746_442_544_526_214],
            1.5e-10,
        ),
        (
            (74.7, -7.3e-11, -9.3 - 6.3e-11, c64(0.61, -0.755)),
            [-113_470_814.611_124_84, -29_535_805.901_896_32],
            7e-15,
        ),
        // (1-z)^2 has exactly zero imaginary part.
        (
            (-0.7, -1.4, -4.1 - 1e-10, c64(1.0, 0.125)),
            [-0.316_418_952_999_688_8, -1.564_156_395_795_625],
            1e-15,
        ),
    ] {
        for f in [hyp2f1_parts, hyp2f1_conj_parts] {
            xsref::assert_close(f(input), expected, rtol, input);
        }
    }
}

#[test]
fn test_hyp2f1_c64_near_integer_balance_mixed_sign_maclaurin() {
    // Arb at the binary64 inputs. Swapping the mixed-sign upper parameters before
    // summing the Maclaurin series raises the relative error to 1.2e-14.
    let input = (10.63, -4.1, 3.53, c64(0.901, 0.00013));
    let expected = c64(0.360_029_764_022_936_8, 0.000_583_110_770_898_608_3);
    xsref::assert_close(hyp2f1_complex(input), expected, 5.4e-15, input);
}

#[test]
fn test_hyp2f1_c64_mixed_sign_negative_c_near_balance() {
    // Arb at the exact binary64 inputs, in the inverse and Maclaurin regions.
    // The last case exercises the direct Pfaff series.
    xsref::assert_cases(
        hyp2f1_parts,
        5e-12,
        &[
            (
                (
                    313.366_245_277_410_5,
                    -327.431_794_056_947_35,
                    -18.985_446_493_584_558,
                    c64(0.908_288_730_951_033_2, 1.225_971_957_839_730_6),
                ),
                [-1.052_632_788_595_928_2e266, 1.290_959_035_331_306_5e267],
            ),
            (
                (242.25, -343.5, -103.375, c64(0.8, 0.85)),
                [-5.197_294_548_512_191e261, 1.216_954_673_312_898_1e262],
            ),
            (
                (266.5, -350.25, -82.25, c64(0.46, -0.58)),
                [-1.412_834_571_430_058e208, 3.565_913_795_130_545_6e207],
            ),
            (
                (27.875, -187.875, -157.5, c64(-0.78, 0.63)),
                [1.833_319_250_314_022_3e78, 2.619_641_169_801_212_7e78],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_negative_c_fixed_point() {
    // Arb at the exact binary64 inputs, for c < 0 and |1 - z| < 1 outside the unit disk.
    xsref::assert_cases(
        hyp2f1_parts,
        1e-13,
        &[
            (
                (-26.8, 25.2, -1.6, c64(1.48, 0.01)),
                [-2.564_830_850_928_665_6e17, -3.499_900_942_532_833e17],
            ),
            (
                (67.2, -67.6, -43.7, c64(1.21, -0.62)),
                [-6.164_438_967_266_492e63, -2.887_962_216_714_734_4e64],
            ),
            (
                (5.2, -56.7, -168.6, c64(1.32, -0.91)),
                [-9.183_089_320_202_665, -6.869_935_003_220_387],
            ),
            (
                (-95.8, -96.6, -177.9, c64(1.37, 0.01)),
                [1.250_597_227_096_371e-44, -8.828_324_072_241_488e-45],
            ),
            (
                (-90.2, -8.0, -100.2, c64(1.55, 0.32)),
                [0.001_499_294_275_990_242_1, -0.002_308_141_855_768_639],
            ),
            (
                (-202.375, -337.375, -709.75, c64(1.101, 0.01)),
                [-1.349_895_587_745_04e-97, 4.667_634_754_745_168_6e-98],
            ),
            ((1e-60, -2.25, -100.5, c64(1.09, 0.2)), [846.927_266_146_126, 675.057_212_980_606_3]),
            (
                (-1200.0, 1e-100, -1200.5, c64(1.6, 0.1)),
                [6.631_676_845_203_922e141, -5.042_332_244_453_252_4e141],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_positive_c_fixed_point() {
    // Arb at the exact binary64 inputs, for c > 0 and |1 - z| < 1 (jorenham/xsf-rust#4433).
    xsref::assert_cases(
        hyp2f1_parts,
        1e-13,
        &[
            // The 1/z sums: integer a - b, exhausted, and kept before regrowth
            (
                (-0.5, 201.5, 101.0, c64(1.1, 0.1)),
                [-6.933_198_726_432_343e17, -7.588_221_775_133_584e16],
            ),
            (
                (-0.25, 241.25, 121.0, c64(1.1, 0.1)),
                [-1.931_306_537_884_221_2e21, -2.108_716_424_576_536e22],
            ),
            (
                (1.8, 119.2, 61.3, c64(1.073, 0.368)),
                [-0.046_193_878_967_082_9, -0.589_690_905_733_796],
            ),
            // The 1 - z connection at large balances of either sign
            (
                (-1.75, 342.75, 171.0, c64(1.0, -0.25)),
                [-0.033_108_628_830_462_4, -1.216_378_866_685_492_4],
            ),
            (
                (-0.82, 341.82, 171.0, c64(1.011, 0.381)),
                [-0.563_494_116_099_861_2, -1.082_154_234_752_967_3],
            ),
            (
                (0.68, 340.32, 171.0, c64(1.091, -0.066)),
                [-1.046_356_814_325_283_3e53, -9.580_760_053_496_819e52],
            ),
            (
                (-0.8, 341.8, 171.0, c64(1.064, -0.255)),
                [-0.672_521_661_117_438_8, 0.976_940_855_567_666_4],
            ),
            (
                (0.09, 160.91, 81.3, c64(1.057, -0.261)),
                [0.953_328_786_300_852_5, -0.236_678_430_800_897_37],
            ),
            (
                (-171.75, 172.75, 171.0, c64(1.0, -0.25)),
                [1.478_232_238_119_661_7e-104, 5.430_881_670_483_364e-103],
            ),
            // Terminating series
            (
                (-21.0, 229.44, 48.74, c64(0.962, -0.155)),
                [-375_417_161.293_955_1, -3_260_189_828.834_239_5],
            ),
            ((-30.0, 31.0, 1.0, c64(0.8, -0.1)), [-132.455_536_878_396_86, -5.000_702_755_953_815]),
            (
                (-1.0, 5.0, 3.0, c64(0.600_000_6, 1e-10)),
                [-9.999_999_999_917_482e-7, -1.666_666_666_666_666_6e-10],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_near_one_paired_lower_pole() {
    let z = c64(0.9999, -0.0001);
    let h = 2.0_f64.powi(-16);
    let (a, b, c) = (-1.0 + h - h * h, -1.0 - h - h * h - 0.5 * h * h * h, -1.0 - 1.5 * h * h);
    for (input, expected, rtol) in [
        // Arb at the binary64 inputs, for cancelling tails and a rounded gamma argument.
        ((-15.99, 0.01, -14.98, c64(0.9999, 0.0)), [0.517_960_039_256_273_3, 0.0], 1e-14),
        ((-10.01, -1e-14, -9.001, z), [0.999_999_999_989_981_1, 9.392_223_713_546_635e-15], 1e-14),
        // The numerator of y cancels in the first paired-series step.
        ((a, b, c, c64(0.96, 0.0)), [-0.514_163_310_976_401_6, 0.0], 1e-12),
        // The excess rounds to 1.5, with a negative low word.
        (
            (-101.625, 0.25 * (1.0 + f64::EPSILON), -99.875, z),
            [-3.065_312_116_795_370_3, -0.007_301_524_373_866_052],
            1e-14,
        ),
        // Unpaired fallbacks: non-real w where pairing fails, and real w with cap > 0.5
        // (jorenham/xsf-rust#3701).
        (
            (-5.15, -1.1, -5.0 + 1e-6, c64(0.995, 0.005)),
            [-2_274.988_594_198_652_7, -152.033_058_505_495_4],
            1e-14,
        ),
        ((-5.25, -5.5, -10.0 + 1e-6, c64(0.95, 0.0)), [9.897_498_169_573_74, 0.0], 2e-14),
    ] {
        for actual in both_orders(unsigned_zeros(hyp2f1_parts))(input) {
            xsref::assert_close(actual, expected, rtol, input);
        }
    }
}

#[test]
fn test_hyp2f1_c64_gamma_near_pole() {
    // 1/Γ(c - a) and 1/Γ(c - b) next to their zeros, by Arb. The upper parameters of the first two
    // differ by an integer up to rounding, so their solutions cancel.
    let cases = [
        ((17.9, 8.9, -136.5, c64(-2.2, -11.3)), [7_604_770_803.399_165, 5_705_213_505.217_607]),
        ((15.1, 19.1, -148.2, c64(-4.1, -27.4)), [13_643.719_969_445_424, -8_168.141_176_609_729]),
        (
            (-48.6, -10.8, -107.6, c64(47.3, -106.7)),
            [-1.844_084_799_273_552_4e43, 2.689_387_929_568_276e42],
        ),
        ((-119.6, 14.3, 7.3, c64(0.995, 0.0)), [1.255_859_946_765_520_6e-38, 0.0]),
    ];
    xsref::assert_cases(hyp2f1_parts, 1e-13, &cases);
}

#[test]
fn test_hyp2f1_c64_cut_phase() {
    // The smaller component on the upper lip comes from the phase of a power, by Arb.
    let cases = [
        (
            (-36.5, -26.4, -122.9, c64(1.06, 0.0)),
            [-5.112_532_691_189_787e21, -114_123_786.999_322_86],
        ),
        (
            (3.0, 8.25, 2.1, c64(1e4, 0.0)),
            [4.161_018_313_428_974e-16, -1.228_549_946_798_337_8e-33],
        ),
        ((9.3, 8.1, 1.9, c64(1.06, 0.0)), [9_885_673.380_569_855, -7.085_755_516_739_161e21]),
        (
            (-225.000_000_000_01, -2.6e-10, -217.000_000_000_7, c64(1.07, 0.0)),
            [27_106_064_172.711_1, -0.851_940_360_715_368_8],
        ),
    ];
    for f in [hyp2f1_parts, hyp2f1_conj_parts] {
        xsref::assert_cases(f, 5e-13, &cases);
    }
}

#[test]
fn test_hyp2f1_c64_inverse_small_real_part() {
    // On the cut, Re F is from the smaller of the two 1/z solutions, which converges later. By Arb.
    let cases = [
        ((31.1, -11.5, 12.5, c64(2.7, 0.0)), [-3.095_953_559_226_878_2e-31, 26_932_334.803_164_7]),
        ((24.4, -17.5, 6.9, c64(1.9, 0.0)), [8.983_082_674_122_412e-23, 140_475_168.615_067_12]),
    ];
    for f in [hyp2f1_parts, hyp2f1_conj_parts] {
        xsref::assert_cases(f, 1e-13, &cases);
    }
}

#[test]
fn test_hyp2f1_c64_near_one_paired_lower_pole_cut() {
    let h = 2.0_f64.powi(-44);
    // Arb on the upper lip where the real terms of the two series cancel.
    let cases = [
        (
            (-25.624_999_046_325_68, -0.375, -24.999_999_046_325_684, c64(1.00001, 0.0)),
            [64_055.163_243_818_21, 19.318_720_215_569_698],
        ),
        (
            (-257.0 + 2.0 * h, -h + 2.0_f64.powi(-66), -256.0 + h, c64(1.0008, 0.0)),
            [2.228_160_553_923_215, 8.148_939_162_540_813e-14],
        ),
    ];
    for f in [hyp2f1_parts, hyp2f1_conj_parts] {
        xsref::assert_cases(f, 2e-14, &cases);
        xsref::assert_cases(swapped(f), 2e-14, &cases);
    }
}

#[test]
fn test_hyp2f1_c64_near_one_negative_lower_pole() {
    let (a, b, c) = (-129.0 + 3e-6, 6e-11, -128.0 + 6e-7);
    let z = c64(1.0 + 7e-8, 0.0);
    // Arb at the exact binary64 inputs, on the upper lip.
    let expected = [0.999_899_999_424_088_6, -8.510_858_277_574_423e-15];
    xsref::assert_cases(hyp2f1_parts, 1e-13, &[((a, b, c, z), expected), ((b, a, c, z), expected)]);

    let input = (-0.003, -1.997, -1.0 + 1e-16, c64(1.0, 1e-14));
    xsref::assert_close(hyp2f1_complex(input).im, 0.590_018_335_860_303_1, 1e-13, input);

    let input = (-25.0 + 3e-6, 1e-11 - 3e-6, -24.0 + 1e-11, c64(1.0 + 1e-12, 0.0));
    let expected = [299_969.934_256_169_55, 7.068_478_988_199_449e-11];
    xsref::assert_close(hyp2f1_parts(input), expected, 1e-13, input);
}

#[test]
fn test_hyp2f1_c64_near_one_paired_negative_ratio() {
    // a and b are near nonpositive integers, and c - a - b near zero. Arb at the binary64 inputs.
    xsref::assert_cases(
        hyp2f1_complex,
        4e-15,
        &[
            (
                (
                    -12.999_999_999_999_99,
                    -2.000_000_000_000_001,
                    -14.999_999_999_999_94,
                    c64(0.9, -0.2),
                ),
                c64(0.011_999_999_999_998_711, 0.079_238_095_238_094_5),
            ),
            (
                (
                    -13.000_000_000_000_01,
                    -2.000_000_000_000_01,
                    -14.999_999_999_999_99,
                    c64(0.88, 0.21),
                ),
                c64(0.017_175_238_095_236_59, -0.089_439_999_999_998_73),
            ),
            (
                (
                    -12.999_999_999_999_9,
                    -1.999_999_999_999_999,
                    -15.000_000_000_000_1,
                    c64(0.9, -0.2),
                ),
                c64(0.012_000_000_000_005_38, 0.079_238_095_238_098_31),
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_near_balance_right_of_one() {
    // Negative a and b, c - a - b near zero, and 1 < Re z. Arb at the binary64 inputs.
    xsref::assert_cases(
        hyp2f1_complex,
        4e-15,
        &[
            (
                (-77.1, -47.3, -124.35, c64(1.47, 0.18)),
                c64(-1.215_424_991_562_373e-21, 3.274_359_649_204_895_7e-22),
            ),
            (
                (-64.3, -64.9, -129.15, c64(1.61, 0.36)),
                c64(3.042_639_915_504_593e-18, -1.113_762_872_621_384_3e-18),
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_inverse_series_early_partial_sum() {
    // Arb at 1024 bits.
    xsref::assert_cases(
        hyp2f1_parts,
        1e-13,
        &[(
            (300.0, 1e-6, 1.25, c64(0.996, 0.649)),
            [-1.318_035_123_034_588_6e46, 7.089_171_119_752_201e46],
        )],
    );
}

#[test]
fn test_hyp2f1_c64_inverse_early_sum_over_euler() {
    // Arb at 1024 bits.
    xsref::assert_cases(
        hyp2f1_parts,
        1e-13,
        &[
            (
                (0.0782, 280.6, -125.25, c64(1.82, -2.81)),
                [1.014_730_585_135_477_5, -0.180_457_872_512_015_28],
            ),
            (
                (292.5, 13.56, -0.4162, c64(1.106, -1.906)),
                [6.202_838_641_431_998e-29, -2.882_430_277_003_079e-29],
            ),
            (
                (562.4, 23.28, -3.069, c64(1.25, 1.653)),
                [9.425_632_764_670_34e-46, -3.734_532_457_454_374e-45],
            ),
            (
                (0.494, 282.4, -78.25, c64(-0.2557, 2.924)),
                [0.227_284_586_138_301_24, 0.225_173_839_981_038],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_one_minus_z_power_overflow() {
    // Arb at the binary64 inputs, where (1 - z)^(c - a - b) overflows.
    xsref::assert_cases(
        hyp2f1_complex,
        1e-13,
        &[
            (
                (-2.382, 401.5, 21.06, c64(1.123, 0.0075)),
                c64(9.630_923_474_941_15e299, -1.527_487_169_010_439_8e300),
            ),
            (
                (-2.4, 401.6004, 21.06, c64(1.123, 0.0075)),
                c64(1.449_397_883_396_112e300, -1.362_555_500_220_765e300),
            ),
            (
                (-2.4, 401.6004, 21.06, c64(1.1175, 0.0075)),
                c64(-1.745_879_684_001_336_6e307, -6.573_382_813_780_075e307),
            ),
            (
                (-2.4, 410.2, 21.06, c64(1.123, 0.0075)),
                c64(6.468_384_421_473_746e307, 4.477_535_979_880_269e307),
            ),
            (
                (-2.4, 410.61, 21.06, c64(1.123, 0.0075)),
                c64(-5.315_910_569_281_501e307, 1.732_141_635_836_112_2e308),
            ),
            (
                (4e-288, 401.6, 21.06, c64(1.123, 0.0075)),
                c64(-2.589_152_790_343_572e21, -1.009_207_454_045_026_5e21),
            ),
            // Just outside |z| = 1, where the 1 - z series cancel or the value overflows (#3413)
            (
                (-4.8, 492.5, 163.8, c64(1.003, 0.2625)),
                c64(6.477_676_936_532_822e37, 3.700_544_785_446_456e37),
            ),
            ((-3.353, 327.1, -196.6, c64(1.006, 0.4137)), c64(f64::INFINITY, f64::NEG_INFINITY)),
            // A subnormal 1 - z power
            (
                (-640.1, 320.2, 0.3, c64(1.1, 0.001)),
                c64(-4.372_787_649_717_332e-103, -1.106_610_364_728_315_4e-103),
            ),
        ],
    );
    // Arb at the binary64 inputs, where (1 - z)^(c - a - b) underflows.
    xsref::assert_cases(
        hyp2f1_parts,
        1e-13,
        &[(
            (-2.4, -21.06, 800.7, c64(1.4, 0.0075)),
            [1.090_551_239_496_159_4, 0.000_496_807_759_642_805_4],
        )],
    );
}

#[test]
fn test_hyp2f1_c64_inverse_exhausted_sum() {
    // Arb at the binary64 inputs, where the 1/z sum runs out of terms (#3372).
    xsref::assert_cases(
        hyp2f1_parts,
        1e-13,
        &[
            (
                (-1.79, 325.5, 51.88, c64(1.146, 0.07556)),
                [-1.593_066_065_573_82e142, -3.764_518_200_322_666e142],
            ),
            (
                (5.771, 352.5, 88.61, c64(1.115, 0.0331)),
                [-9.133_592_314_720_716e169, 5.210_221_377_780_005e169],
            ),
            (
                (14.15, 878.2, 54.05, c64(1.514, -0.5254)),
                [1.633_415_985_315_630_2e46, 5.226_068_588_303_101e46],
            ),
            (
                (-1.75, 325.625, 51.375, c64(1.146, 1e-300)),
                [17.285_604_673_646_953, 5.830_020_122_397_756e157],
            ),
            (
                (-3.81, 2700.5, 42.66, c64(1.29, 0.92)),
                [-35_704_963.184_496_19, 5_785_248.903_124_458],
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_inverse_exhausted_overflow() {
    // Arb at the binary64 inputs, where the 1/z sum runs out of terms (#3372).
    xsref::assert_cases(
        hyp2f1_parts,
        1e-13,
        &[
            (
                (-7.319, 112.0, -37.56, c64(1.102, 0.1218)),
                [2.736_518_837_377_557e138, -1.959_578_339_475_359e138],
            ),
            ((0.5162, 816.7, 84.93, c64(1.236, -0.08868)), [f64::NEG_INFINITY, f64::NEG_INFINITY]),
            ((0.1418, 963.2, 29.79, c64(1.251, 0.08716)), [f64::INFINITY, f64::NEG_INFINITY]),
            (
                (-280.25, 645.2, -80.9, c64(1.156, 1e-4)),
                [-1.525_234_311_257_859_8e308, 1.430_076_221_520_412_7e308],
            ),
            ((15.65, 478.4, -24.9, c64(1.343, -0.0)), [f64::INFINITY, f64::INFINITY]),
            ((1.0, 600.25, 0.75, c64(1.125, 0.0)), [3.701_474_697_341_784e-4, f64::INFINITY]),
            ((0.25, 500.5, 5.25, c64(1.125, 0.0)), [0.213_418_127_275_538_7, f64::NEG_INFINITY]),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_inverse_continuation_budget() {
    // Both inverse forms lose precision (#3520). Arb at the binary64 inputs.
    let cases = [
        (
            (594.7, 792.6, 798.8, c64(1.708, -0.7288)),
            [-0.001_204_210_119_934_849_6, 0.001_768_856_059_414_476_7],
        ),
        (
            (833.7, 892.1, 875.3, c64(1.553, 0.9818)),
            [2.016_904_995_997_853_5e-45, -9.605_738_259_418_815e-46],
        ),
    ];
    for f in [hyp2f1_parts, hyp2f1_conj_parts] {
        xsref::assert_cases(f, 2e-12, &cases);
        xsref::assert_cases(swapped(f), 2e-12, &cases);
        xsref::assert_cases(
            f,
            2e-10,
            &[(
                (594.7, 792.6, 798.8, c64(1.32, -0.955_353_638_868_115)),
                [-9.522_400_256_599_917e-6, 0.103_831_201_742_672_9],
            )],
        );
    }
}

#[test]
fn test_hyp2f1_c64_inverse_cancelled_near_cut() {
    // Arb at the binary64 inputs. Both 1/z series cancel for negative parameters (#3225).
    xsref::assert_cases(
        hyp2f1_parts,
        2e-14,
        &[
            (
                (-29.5, -25.1, -51.4, c64(1.9, 0.05)),
                [7.287_658_530_369_631e-9, 5.769_658_514_592_239e-9],
            ),
            (
                (-30.2, -26.4, -59.1, c64(1.3, -0.05)),
                [1.096_779_818_629_894_4e-13, -5.336_816_591_216_71e-14],
            ),
            (
                (-30.2, -26.4, -59.1, c64(1.3, 0.0)),
                [-2.400_809_873_531_722e-14, -1.643_749_675_944_618e-14],
            ),
            (
                (-26.4, -30.2, -59.1, c64(1.3, -0.0)),
                [-2.400_809_873_531_722e-14, 1.643_749_675_944_618e-14],
            ),
            (
                (-29.4, -4.25, -40.3, c64(1.6, 0.12)),
                [-1.404_308_238_475_725_9e-3, -2.711_682_381_591_101e-4],
            ),
            (
                (-39.1, -0.514, 18.0, c64(1.58, 0.0061)),
                [2.162_721_222_298_326_8, 3.346_455_050_980_961e-3],
            ),
            (
                (-112.7, 151.7, 89.7, c64(2.0, 0.0)),
                [-1.036_755_228_744_965_4e27, -1.426_971_152_798_499_5e27],
            ),
            // An early partial sum of the 1/z series, closer than the 1 - z check.
            (
                (0.351, 125.0, 24.8, c64(0.81, -0.92)),
                [0.393_154_628_203_040_3, -0.373_533_013_456_407_3],
            ),
        ],
    );
    // A paired 1/z sum, closer than the 1 - z check (normwise, as the real part cancels).
    xsref::assert_cases(
        hyp2f1_complex,
        2e-14,
        &[
            (
                (
                    -25.832_242_565_228_565,
                    -160.831_898_410_628_8,
                    78.133_192_802_538_9,
                    c64(0.9, 0.952_227_126_176_455_1),
                ),
                c64(-5_425_047.935_900_665, 4_560_358_483_378.755),
            ),
            (
                (
                    -25.832_242_565_228_565,
                    -160.831_898_410_628_8,
                    78.133_192_802_538_9,
                    c64(0.802_947_901_375_608, -0.923_544_488_044_989_1),
                ),
                c64(-462_059_760_024.941_2, -1_041_003_683_228.666_5),
            ),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_inverse_scaled_pfaff() {
    // Arb at the binary64 inputs, including the integer-difference limit. Both 1/z forms lose
    // precision, and the Pfaff power is subnormal or no finite value is left (#3520).
    xsref::assert_cases(
        hyp2f1_parts,
        1e-13,
        &[
            (
                (752.5, 814.7, 812.4, c64(-0.9277, -1.738)),
                [2.164_447_574e-313, -1.471_847_731_3e-313],
            ),
            (
                (752.5, 814.5, 812.4, c64(-0.928, 1.738)),
                [2.676_341_655_9e-313, 1.182_413_127_96e-313],
            ),
            ((729.8, 790.3, 793.4, c64(-1.7, -0.0)), [2.272_613_875e-314, 0.0]),
            ((752.5, 814.7, 812.4, c64(-1.6, DENORM_MIN)), [7.755_668_93e-314, 0.0]),
            ((752.5, 814.7, 812.4, c64(-1.6, -DENORM_MIN)), [7.755_668_93e-314, -0.0]),
            (
                (729.8, 790.3, 793.4, c64(-1.668_089_048_014_687_7, 1e-10)),
                [1.293_647_592_155_4e-310, 3.526_29e-318],
            ),
            (
                (729.8, 790.3, 793.4, c64(-1.668_089_048_014_688, 1e-10)),
                [1.293_647_592_155_35e-310, 3.526_29e-318],
            ),
            // A normal power with nonzero error, accepted by the relative check.
            (
                (752.5, 814.5, 812.4, c64(-0.9, 1.7)),
                [-1.636_218_633_441_804_4e-307, -1.547_567_108_298_551_8e-307],
            ),
            ((809.6, 843.7, 853.4, c64(-1.767, -0.5156)), [-0.0, -0.0]),
            ((752.5, 814.7, 812.4, c64(0.5_f64.next_down(), 3.0)), [0.0, -0.0]),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_inverse_large_c() {
    // Arb at the binary64 inputs. Check both components, including near the cut.
    xsref::assert_cases(
        hyp2f1_parts,
        3e-15,
        &[
            (
                (46.2, 0.985, 9000.0, c64(-66.0, -7.0)),
                [0.750_691_882_700_117_4, -0.019_686_983_686_187_865],
            ),
            (
                (25.0, 10.0, 9000.0, c64(40.0, 10.0)),
                [3.153_800_686_643_623, 1.090_663_297_291_442_3],
            ),
            (
                (25.0, 1.5, 9000.0, c64(20.0, 1e-12)),
                [1.089_804_061_198_501_2, 4.838_090_796_983_612e-15],
            ),
            ((25.0, 1.5, 9000.0, c64(-20.0, 0.0)), [0.922_290_883_874_250_6, 0.0]),
            (
                (1.5, 1.5, 9000.0, c64(20.0, 5.0)),
                [1.005_032_806_624_119, 0.001_267_593_860_044_870_6],
            ),
            // The expansion is accepted, but the closer inverse result is kept.
            ((1.0, 3000.0, 7000.0, c64(-2.0, 0.0)), [0.538_483_385_013_542_9, 0.0]),
            // The terms start growing before the expansion resolves the result.
            ((2.0, 1.0, 10.0, c64(2.0, 1.0)), [1.297_220_037_924_460_5, 0.646_970_020_142_383_4]),
        ],
    );
}

#[test]
fn test_hyp2f1_c64_inverse_lossy() {
    // Arb at the binary64 inputs, where the kept 1/z sum cancels (#3372), on the cut in one part.
    xsref::assert_cases(
        hyp2f1_parts,
        5e-13,
        &[
            (
                (9.847, 394.6, -5.461, c64(1.324, 0.4956)),
                [9.014_336_017_413_228e127, 7.478_019_035_315_885e127],
            ),
            (
                (-7.59, 305.9, -38.54, c64(1.474, -0.3824)),
                [1.105_909_746_380_363e114, 3.204_017_339_997_915e114],
            ),
            (
                (-3.295, 301.7, -8.536, c64(1.151, -0.4929)),
                [3.216_918_224_875_170_5e97, -2.292_302_681_485_173_8e97],
            ),
            (
                (-11.67, 53.99, -37.08, c64(1.099, 0.4972)),
                [-1.176_076_448_883_957_5e37, 5.041_898_884_460_921e37],
            ),
            (
                (-22.2, 34.8001, -40.1, c64(0.8, 0.9)),
                [-1.234_068_188_479_420_5e8, -5.387_376_848_265_437e7],
            ),
            (
                (-6.114, -5.101, -3.499, c64(1.869, 0.0)),
                [11_205.648_650_948_826, -0.012_954_600_516_104_416],
            ),
            (
                (10.125, 20.375, 1e-20, c64(1.125, 0.0)),
                [6.823_648_045_703_071e36, 2.172_034_632_785_990_5e56],
            ),
            (
                (1.0, 200.25, 0.75, c64(1.125, 1e-170)),
                [893_199_013_728_882.4, 5.569_343_995_815_395e181],
            ),
            (
                (0.022_26, -14.9, 2.292, c64(1.937, 0.0)),
                [0.938_571_786_066_741_9, -1.079_360_981_259_599_5e-6],
            ),
        ],
    );
}

#[test]
#[expect(clippy::too_many_lines, reason = "one row per reference")]
fn test_hyp2f1_c64_inverse_large_upper() {
    // Arb at the binary64 inputs (#3525). Euler removes cancellation past the lower pole.
    let retries = [
        (
            (-4.835, 978.1, 1188.0, c64(1.51, 0.1746)),
            [0.002_261_360_433_047_071_7, -0.000_149_572_590_509_992],
        ),
        (
            (-4.835, 978.1, 1188.0, c64(1.51, 0.174_828_893_737_284_44)),
            [0.002_265_405_278_895_821, -0.000_143_534_136_674_295_05],
        ),
        // The unscaled coefficient overflows while its power rounds to zero.
        (
            (9.431, 965.1, -282.3, c64(2.24, 0.1)),
            [2.023_533_340_942_828_2e295, -1.827_713_609_820_46e295],
        ),
        (
            (0.5, 1000.0, -340.25, c64(2.4, 0.1)),
            [1.807_121_740_385_371e262, -1.027_925_998_999_610_1e262],
        ),
        // A gamma coefficient is out of range.
        (
            (1157.0, 1.59, -722.2, c64(-3.412, 0.1)),
            [-0.096_970_029_439_365_72, -0.005_543_136_724_438_274],
        ),
        (
            (-27.23, 748.5, -983.7, c64(-4.845, 0.5)),
            [2_979_304_341_198.759_3, -1_960_063_815_908.404_3],
        ),
        // A power or seed is out of range.
        (
            (9.431, -965.1, -9.52, c64(2.0, -0.0)),
            [-4.128_448_073_540_280_5e51, -1.341_414_093_968_361_3e51],
        ),
        (
            (4.945, -983.8, -8.428, c64(2.0, -0.0)),
            [-1.226_856_111_754_650_4e38, 8.913_631_409_333_19e37],
        ),
        (
            (307.8, 799.0, -0.3, c64(2.87, -0.37)),
            [7.988_152_365_267_588e88, -5.129_519_343_235_168e87],
        ),
        // Both solutions at a common scale, also where the sum overflows.
        ((9.431, 1000.0, -9.52, c64(2.05, 0.4)), [6.070_255_025_705, 1.060_515_340_093_077]),
        ((9.431, -965.1, -9.52, c64(3.0, -0.0)), [f64::NEG_INFINITY, f64::NEG_INFINITY]),
        // The recurrence leaves the exponent range.
        (
            (9.431, -751.2, -9.52, c64(2.0, -0.0)),
            [-2.963_134_814_372_075_6e49, -2.152_843_458_855_230_2e49],
        ),
        (
            (9.431, -500.5, -9.52, c64(1.6, -0.0)),
            [-6.461_850_315_558_832e-18, 3.238_635_976_249_028_7e-63],
        ),
        (
            (9.431, 965.1, -9.52, c64(1.7, 0.8)),
            [1.048_656_022_621_409_5e25, -6.279_251_316_725_485e24],
        ),
        // A subnormal Euler power in the scaled check.
        (
            (-4.835, 978.1, 1188.0, c64(1.8, 0.4)),
            [0.072_030_663_287_082_64, 0.019_722_747_600_668_653],
        ),
    ];
    // The power in the other solution rounds to a subnormal or zero before scaling.
    let cases = [
        (
            (9.431, 965.1, -9.52, c64(2.169, 0.000_547_3)),
            [4.279_126_036_100_925e-15, -1.303_680_180_377_784_8e-15],
        ),
        (
            (4.945, 983.8, -8.428, c64(2.136, 0.000_390_6)),
            [5.510_901_685_322_825_5e-12, -9.668_980_722_744_572e-13],
        ),
        (
            (6.205, 996.6, -6.877, c64(2.105, 0.0366)),
            [3.294_122_506_470_003e-6, 1.220_126_409_975_371_5e-6],
        ),
        (
            (4.49, 984.8, -7.937, c64(2.12, 0.025_63)),
            [-2.030_765_594_014_894_3e-11, -2.428_980_654_333_130_6e-10],
        ),
        (
            (9.431, 965.1, -9.52, c64(2.169, 0.0)),
            [4.416_489_650_399_263e-15, 7.137_338_306_459_543e-16],
        ),
        // A lost power whose whole contribution already fits the error estimate.
        (
            (9.431, 965.1, -9.52, c64(3.0, 0.01)),
            [7.423_248_731_045_261e-24, 2.931_752_944_301_911e-23],
        ),
        // The double-double 1/z series.
        (
            (-4.835, -978.1, 1188.0, c64(2.0, 0.1)),
            [108.874_299_678_286_92, 16.466_608_858_147_836],
        ),
        (
            (821.2, -213.5, -0.4875, c64(1.572, -1.43)),
            [-1.681_707_923_188_665_4e294, -2.221_856_469_549_381e294],
        ),
        // Euler's transformation of a 1/z series.
        (
            (-4.835, 978.1, 1188.0, c64(1.5, 0.3)),
            [0.001_623_948_469_667_560_3, 0.005_299_710_642_214_379],
        ),
        ((-4.835, -978.1, 1188.0, c64(2.5, 0.1)), [219.269_508_409_699_3, 28.650_208_612_900_332]),
        // Pfaff's transformations of a 1/z series.
        (
            (9.431, 965.1, -9.52, c64(1.9, 0.8)),
            [-7.278_436_196_941_284e-22, -7.110_538_679_103_445e-22],
        ),
        (
            (-4.835, -978.1, 1188.0, c64(2.5, -0.8)),
            [128.033_918_730_761_46, -210.353_075_265_197_36],
        ),
        // A Gamma ratio in double-double.
        (
            (4.49, -749.8, -7.937, c64(1.85, -0.0004)),
            [-1.597_006_792_510_876_8e-9, -1.565_497_185_517_160_4e-12],
        ),
        // A double-double 1/z series truncated at its own precision.
        (
            (-4.835, -978.1, 1188.0, c64(1.0, -0.8)),
            [-2.493_355_157_236_266, -24.323_083_110_877_707],
        ),
        ((1201.0, -279.6, -999.5, c64(2.35, -0.27)), [f64::INFINITY, f64::NEG_INFINITY]),
    ];
    // Normwise, where one part is small next to the other
    let normwise = [
        // A power is out of range.
        (
            (9.431, -995.5, 25.5, c64(2.1, 0.3)),
            c64(3.085_679_312_552_843e21, -3.936_238_049_422_98e23),
        ),
    ];
    // The cancellation retry also recovers the small imaginary part near a zero.
    let near_zero = (-4.922, 978.9, 1199.0, c64(1.519, 0.1986));
    let expected = [0.002_296_281_326_847_903, -1.345_056_867_768_382_2e-11];
    for f in [hyp2f1_parts, hyp2f1_conj_parts] {
        for (tolerance, cases) in [(2e-12, retries.as_slice()), (2e-13, cases.as_slice())] {
            xsref::assert_cases(f, tolerance, cases);
            xsref::assert_cases(swapped(f), tolerance, cases);
        }
        for parts in [f(near_zero), swapped(f)(near_zero)] {
            xsref::assert_close_atol(parts, expected, 2e-12, 2e-15, near_zero);
        }
    }
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, 2e-12, &normwise);
        xsref::assert_cases(swapped(f), 2e-12, &normwise);
    }
    // The imaginary part underflows to zeros of opposite signs on the lips of the cut.
    let lips = [
        ((-710.6, -535.5, 262.9, c64(2.885, 0.0)), [f64::INFINITY, -0.0]),
        ((-710.6, -535.5, 262.9, c64(2.885, -0.0)), [f64::INFINITY, 0.0]),
    ];
    for f in [hyp2f1_parts, hyp2f1_conj_parts] {
        xsref::assert_cases(f, 0.0, &lips);
        xsref::assert_cases(swapped(f), 0.0, &lips);
    }
}

#[test]
fn test_hyp2f1_c64_maclaurin_arc_cancellation() {
    // Arb at the exact binary64 inputs (jorenham/xsf-rust#4416).
    let cases = [
        (
            (-1.2, 24.46, 3.018, c64(0.687, 0.29)),
            c64(82.775_482_898_509_76, 62.018_221_198_537_37),
        ),
        (
            (-2.8, 27.4, 0.5, c64(0.65, 0.31)),
            c64(11_860.821_489_027_392, -2_650.047_965_732_078_4),
        ),
        (
            (-1.95, 29.1, 2.6, c64(0.64, -0.31)),
            c64(-5.257_888_416_338_019_5, -43.268_286_343_169_05),
        ),
        (
            (-1.55, 23.9, 4.0, c64(0.67, 0.32)),
            c64(-4.150_248_734_074_322, 3.418_967_282_992_986_2),
        ),
        (
            (-2.5, 60.0, 1.5, c64(0.65, 0.3)),
            c64(-2_360_206_926_246.101_6, -234_841_858_736.173_13),
        ),
        // The continuation arc starts near a real zero of F, where |F'| >= 2 |κ| |F|.
        (
            (-1.2, 24.46, 3.018, c64(0.49, 0.399)),
            c64(-5.292_562_537_165_417, -2.117_161_039_528_149_7),
        ),
    ];
    // The shorter steps exhaust the terms (Arb via DLMF 15.10.21)
    let exhausted = [(
        (-0.5, 1500.0, 0.1, c64(0.65, 0.59)),
        c64(-9.318_342_479_605_153e243, -5.082_722_683_580_745e242),
    )];
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, 4e-14, &cases);
        xsref::assert_cases(swapped(f), 4e-14, &cases);
        xsref::assert_cases(f, 1e-11, &exhausted);
    }
}

#[test]
fn test_hyp2f1_c64_inverse_regrowth_proof() {
    // On the cut, the mixed sum is deferred to the fallback where its regrowth is proven.
    let proven = [(
        (-45.2, -0.9, 1.9, c64(1.2, 0.0)),
        c64(21.514_631_722_741_68, -1.903_500_488_976_603e-40),
    )];
    // Off the cut, a sum whose late peak turns off the real axis is deferred where those terms
    // regrow past the roundoff of the whole sum. This covers a speed-only deferral, so it also
    // passes before it; expected value from Arb.
    let turning = [(
        (-3.29, -172.6, 7.54, c64(1.223, -0.00339)),
        c64(41_952.555_133_751_535, -365.531_798_849_458_94),
    )];
    // The proof gives up outside its parameter range, where it cannot bound the term ratios by one,
    // or where an unweighted term leaves the binary64 range.
    let unproven = [
        (
            (-169.2, -20.48, 3.7, c64(1.754, 0.0)),
            c64(6.137_806_297_828_795e28, -1.554_175_511_473_012_8e-65),
        ),
        (
            (-100.7, -0.1, 0.1, c64(1.287, 0.0)),
            c64(3.370_042_233_689_985, 5.431_584_519_734_658e-56),
        ),
        (
            (-148.2, -1.714, 14.77, c64(1.8, 0.0)),
            c64(150.272_502_004_776_6, -5.346_933_059_323_064e-47),
        ),
    ];
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, 2.0 * f64::EPSILON, &proven);
        xsref::assert_cases(swapped(f), 2.0 * f64::EPSILON, &proven);
        xsref::assert_cases(f, 2.0 * f64::EPSILON, &turning);
        xsref::assert_cases(swapped(f), 2.0 * f64::EPSILON, &turning);
        xsref::assert_cases(f, f64::EPSILON, &unproven);
        xsref::assert_cases(swapped(f), f64::EPSILON, &unproven);
    }
}

#[test]
fn test_hyp2f1_c64_inverse_late_first_small_term() {
    // The first small term in 1/z at k = 696 carries no regrowth charge. The shorter Pfaff series
    // at 1 - z also resolves the small imaginary part (Arb at the exact binary64 inputs).
    let value = xsf::hyp2f1(-0.1, -15.6, 0.1, c64(1.1, 0.0));
    assert_eq!(value, c64(2.748_744_364_847_232_7, -7.551_712_799_023_255e-17));
}

#[test]
fn test_hyp2f1_c64_inverse_pfaff_regrowth() {
    // Near balance 22, terms of the first Pfaff series shrink below 4e-14 then regrow past 0.02.
    // Arb at the exact binary64 inputs.
    let expected = c64(7.595_142_597_674_788, -9.157_901_515_800_796e-5);
    for (a, b) in [(-0.28, -21.55), (-21.55, -0.28)] {
        assert_eq!(xsf::hyp2f1(a, b, 0.17001, c64(1.7, 0.0)), expected);
        assert_eq!(xsf::hyp2f1(a, b, 0.17001, c64(1.7, -0.0)), expected.conj());
    }
}

#[test]
fn test_hyp2f1_c64_gauss_and_pfaff_regrowth() {
    // Terms before the lower pole are negligible, but not those after it. Arb at the exact binary64
    // inputs, two from the Gauss series and four from its Pfaff transform
    let cases = [
        (
            (-33.35, 14.07, -57.42, c64(0.7832, -0.1827)),
            c64(10_761_866_474.362_135, -3_925_569_186.734_644),
        ),
        (
            (75.76, -65.37, -95.57, c64(0.6826, -0.0069)),
            c64(-1.782_314_498_671_473_6e45, -4.359_289_959_503_847e44),
        ),
        (
            (93.19, -98.73, -88.92, c64(-0.1538, 0.0764)),
            c64(-0.580_564_444_991_636_7, -8.558_339_845_826_13),
        ),
        (
            (-14.5, -144.2, -86.9, c64(-0.73, 0.3)),
            c64(9.285_821_851_247_413e27, 1.070_720_798_121_514_6e28),
        ),
        (
            (42.7, -38.9, -54.6, c64(-0.7, -0.7)),
            c64(15_198_209.220_044_307, 6_327_110.811_773_073),
        ),
        (
            (51.6, -156.5, -170.8, c64(-0.03, -1.03)),
            c64(1.111_872_569_980_791e29, -5.596_622_013_510_302e28),
        ),
    ];
    xsref::assert_cases(hyp2f1_complex, 2.0 * f64::EPSILON, &cases);
    xsref::assert_cases(hyp2f1_conj, 2.0 * f64::EPSILON, &cases);
}

#[test]
fn test_hyp2f1_c64_inverse_mixed_compensated() {
    // Arb at the exact binary64 inputs. Near an integer balance on the cut, most terms of the mixed
    // 1/z sum are small against it.
    let cases = [
        (
            (-13.83, -0.0028, 0.1671, c64(1.99, 0.0)),
            c64(1.020_605_889_643_734_7, -0.003_902_543_041_452_981_7),
        ),
        (
            (-0.003, -9.85, 0.1468, c64(1.99, -0.0)),
            c64(1.020_896_056_057_451_2, 0.005_002_994_850_399_001),
        ),
        (
            (-0.000_177, -22.9, 0.099_82, c64(1.999, 0.0)),
            c64(1.003_596_452_404_484_3, 0.000_347_459_457_900_385_15),
        ),
    ];
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, f64::EPSILON, &cases);
        xsref::assert_cases(swapped(f), f64::EPSILON, &cases);
    }
}

#[test]
fn test_hyp2f1_c64_inverse_negative_uppers() {
    // Arb at the exact binary64 inputs (jorenham/xsf-rust#4466).
    let cases = [
        (
            (-2.96, -143.9, 8.907, c64(5.517, -0.7781)),
            c64(-1.964_738_947_560_248_2e72, 1.944_290_643_548_469_8e71),
        ),
        (
            (-5.098, -188.2, 26.76, c64(2.994, -0.8038)),
            c64(371_225_835_962.246_1, -8_840_514_534.747_162),
        ),
        (
            (-2.158, -199.5, 15.22, c64(4.029, -0.2157)),
            c64(3.879_073_548_685_925_5e64, -1.438_733_424_508_892e64),
        ),
        (
            (-3.261, -189.2, 31.14, c64(3.814, 1.177)),
            c64(8.997_892_752_170_493e40, -9.828_297_112_807_136e40),
        ),
    ];
    // The Euler series is suppressed before its lower pole. Check the regrowing tail and the power
    // of 1 - z even when the tail is negligible.
    let refined = [
        // The mixed sum needs refinement before the decision to continue analytically.
        (
            (-4.523, -54.78, 19.85, c64(3.102, 1.506)),
            c64(-6_359.889_929_096_854, 25_434.230_982_366_716),
        ),
        (
            (-7.63, -74.8, 40.3, c64(-3.65, -4.83)),
            c64(-1.388_616_701_712_888_2e21, -1.915_687_108_406_174_4e20),
        ),
        (
            (-5.55, -94.1, 38.3, c64(2.69, -0.117)),
            c64(54_702.834_843_357_086, -11_405.650_455_872_94),
        ),
        (
            (-0.22, -141.66, 0.64, c64(4.57, 0.171)),
            c64(2.344_218_472_121_439_3e73, -6.832_778_066_030_175e75),
        ),
    ];
    // The beta contour has a smaller error estimate than the mixed sum here.
    let contour = [(
        (-4.7, -92.3, 9.69, c64(3.02, 0.0077)),
        c64(3_721_022.951_680_160_6, 45_034.686_589_121_55),
    )];
    let exhausted = [
        // The mixed sum is exhausted here.
        (
            (-0.95, -210.2, 100.5, c64(0.5, 1.0)),
            c64(2.016_354_198_871_735_3, 1.904_079_605_978_439),
        ),
        // The Pfaff series at 1 - z exhausts its budget and falls back to the mixed sum.
        ((-99.2, -4.3, 0.2, c64(1.01, 0.94)), c64(-612_275_064.974_230_9, -4_099_048.268_563_726)),
    ];
    // The mixed sum would continue here, so it is deferred to the fallback.
    let deferred = [(
        (-0.22, -141.7, 0.64, c64(1.2, 0.0)),
        c64(3.941_738_645_655_330_5, -5.725_491_787_389_027e-103),
    )];
    // On the cut, the double-double Pfaff series improve on the plain 1 - z check.
    let lip = [(
        (-0.95, -21.2, 2.4, c64(1.57, 0.0)),
        c64(13.108_275_113_295_582, -2.291_624_052_400_010_4e-13),
    )];
    // The rounding of the term recurrences makes the mixed sum lossy here.
    let recurrence = [
        (
            (-0.9, -20.8, 0.637, c64(1.7, 0.0)),
            c64(39.931_209_764_520_37, 1.091_606_447_064_390_2e-7),
        ),
        (
            (-1.7, -20.8, 0.637, c64(1.9, 0.0)),
            c64(630.339_858_584_472_8, -5.090_119_232_010_690_5e-6),
        ),
        ((-0.9, -20.8, 1.9, c64(1.8, 0.0)), c64(15.628_164_649_268_884, 9.420_221_591_693_51e-9)),
        (
            (-0.4, -19.5, 2.1, c64(1.84, 0.0)),
            c64(3.370_295_794_921_287, -6.834_741_979_018_418e-7),
        ),
        (
            (-2.4, -21.3, 0.5, c64(2.0, 1e-10)),
            c64(8_124.534_124_436_915, -2.242_267_300_156_501e-5),
        ),
        (
            (-1.7, -20.6, 0.7, c64(1.78, 1e-8)),
            c64(494.255_936_472_645_2, 4.276_982_722_680_665e-6),
        ),
    ];
    // Near z = 2 on the cut, where the 1 - z series converge slowly.
    let unconverged = [(
        (-0.27, -20.7, 1.93, c64(1.99, 0.0)),
        c64(2.438_304_980_202_017_4, 3.406_278_826_345_399e-5),
    )];
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, 1e-14, &cases);
        xsref::assert_cases(swapped(f), 1e-14, &cases);
        xsref::assert_cases(f, f64::EPSILON, &refined);
        xsref::assert_cases(swapped(f), f64::EPSILON, &refined);
        xsref::assert_cases(f, 1e-15, &contour);
        xsref::assert_cases(swapped(f), 1e-15, &contour);
        xsref::assert_cases(f, 1e-13, &exhausted);
        xsref::assert_cases(swapped(f), 1e-13, &exhausted);
        xsref::assert_cases(f, 2.0 * f64::EPSILON, &deferred);
        xsref::assert_cases(swapped(f), 2.0 * f64::EPSILON, &deferred);
        xsref::assert_cases(f, f64::EPSILON, &lip);
        xsref::assert_cases(swapped(f), f64::EPSILON, &lip);
        xsref::assert_cases(f, f64::EPSILON, &recurrence);
        xsref::assert_cases(swapped(f), f64::EPSILON, &recurrence);
        xsref::assert_cases(f, 2.0 * f64::EPSILON, &unconverged);
        xsref::assert_cases(swapped(f), 2.0 * f64::EPSILON, &unconverged);
    }
}

#[test]
fn test_hyp2f1_c64_inverse_level_continuation() {
    // Arb at the exact binary64 inputs (jorenham/xsf-rust#4466).
    let cases = [
        (
            (-5.55, -194.3, 44.0, c64(1.24, -1.73)),
            c64(14_030.089_644_041_267, 265_999.988_547_284_9),
        ),
        (
            (-2.232, -267.2, 38.06, c64(-0.028_19, 1.54)),
            c64(-5.878_195_364_618_431e18, 2.193_712_978_256_659_7e18),
        ),
        (
            (-6.81, -219.1, 25.86, c64(0.6838, 1.76)),
            c64(14_245_925.248_647_083, 86_564_290.638_604_27),
        ),
    ];
    // The upper recurrence corrects the cancelled sum within the continuation's error.
    let recurrence = [(
        (
            -49.649_291_218_481_2,
            -8.848_245_349_810_695,
            35.188_674_762_233_33,
            c64(-1.629_378_680_291_195_1, -0.299_503_733_659_546_5),
        ),
        c64(-0.071_068_233_076_924_46, -0.380_619_282_751_192_6),
    )];
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, 1e-13, &cases);
        xsref::assert_cases(swapped(f), 1e-13, &cases);
        xsref::assert_cases(f, 1e-14, &recurrence);
    }
    // The level continuation also overflows. Arb gives about 2.03e361 + 1.10e362i.
    assert_eq!(hyp2f1_parts((-2.25, -250.5, 1.0, c64(0.0, 30.0))), [f64::INFINITY; 2]);
    // No hang where 2ab overflows in the Pfaff transform, but NaN instead of F = 1 + 3.8e-307i (a
    // known limitation).
    let value = xsf::hyp2f1(-2.25, -8.5, 1e308, c64(0.0, 2.0));
    assert!(value.is_nan() || (value - 1.0).norm() < 1e-15);
}

#[test]
fn test_hyp2f1_c64_near_one_inaccurate_check() {
    // Arb at the exact binary64 inputs (jorenham/xsf-rust#4461).
    let cases = [
        (
            (-2.648, 159.4, 78.87, c64(1.044, 0.1993)),
            c64(0.684_330_661_758_141_4, -1.315_931_163_865_175),
        ),
        (
            (-2.672, 182.3, 90.31, c64(1.03, -0.1937)),
            c64(3.178_669_741_445_978, -3.052_595_195_927_593_4),
        ),
        (
            (-0.4891, 182.3, 91.42, c64(1.024, 0.2188)),
            c64(-4.720_719_576_313_337, -2.492_464_228_880_067),
        ),
        (
            (-3.59, 253.0, 10.3, c64(1.01, 0.0495)),
            c64(-3.427_806_071_244_715e281, 1.776_833_373_178_234_7e283),
        ),
    ];
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, 1e-14, &cases);
        xsref::assert_cases(swapped(f), 1e-14, &cases);
    }
}

#[test]
fn test_hyp2f1_c64_unresolved_continuation() {
    // Arb at the exact binary64 inputs
    let cases = [
        // 1 - z connection
        (
            (-13.7, -2160.7, -2175.4, c64(0.943, 0.023)),
            c64(5.245_509_541_329_722e-18, 8.555_626_259_732_15e-17),
        ),
        (
            (-19.6, 3609.6, 3582.1, c64(0.879, -0.33)),
            c64(8.559_627_090_360_062e-10, -9.393_661_775_868_809e-10),
        ),
        // 1 / z connection
        (
            (-2107.4, -93.1, -2196.5, c64(1.26, 0.38)),
            c64(1.215_651_306_743_06e-35, 6.205_124_894_386_645e-36),
        ),
    ];
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, 1e-14, &cases);
        xsref::assert_cases(swapped(f), 1e-14, &cases);
    }
}

#[test]
fn test_hyp2f1_c64_fixed_point_series() {
    // Arb at the exact binary64 inputs (jorenham/xsf-rust#4450, #4462)
    let cases = [
        // 1 - z connection
        (
            (-398.6, 3.8, -196.9, c64(1.05, 0.25)),
            c64(9.835_579_685_053_018e16, 6_479_981_895_320_570.0),
        ),
        // its terms grow again past a lower pole
        (
            (-320.8, 131.7, -94.03, c64(1.08, 0.003)),
            c64(3.580_112_857_834_368e63, -4.607_904_949_641_471e63),
        ),
        // c - b rounds near a pole
        (
            (-34.8, -2.6, -16.6, c64(1.015, -0.12)),
            c64(-4.779_722_693_898_094e-13, 3.901_832_180_347_703e-13),
        ),
        // Lopez-Temme series
        (
            (-56.3, 73.9, -94.2, c64(0.47, -0.89)),
            c64(-25_390_347_899_245.332, -36_671_488_395_083.98),
        ),
        // zero balance next to that series
        (
            (-1.5, -38.6, -40.1, c64(0.6, 0.89)),
            c64(-0.091_222_398_993_171_91, -0.929_309_452_102_472_6),
        ),
        // Pfaff transforms
        (
            (-1.6, 360.5, -123.4, c64(-0.2, 0.97)),
            c64(-9.761_563_690_051_72e21, -4.412_827_098_164_364e22),
        ),
        (
            (-132.3, 1.7, -475.2, c64(-0.24, -0.42)),
            c64(0.871_617_884_337_189_7, -0.163_818_851_344_592_84),
        ),
        // Gauss series
        (
            (-76.8, 3.8, -333.6, c64(0.53, -0.55)),
            c64(1.353_216_263_936_453_8, -0.812_722_453_139_380_5),
        ),
        (
            (-200.9, 96.5, -15.4, c64(0.74, 0.04)),
            c64(-0.092_296_485_060_884_24, -0.467_537_151_473_009_1),
        ),
        (
            (-38.3, 835.6, 3.3, c64(0.3, -0.3)),
            c64(7.909_001_561_656_463e47, -1.873_022_950_427_475_5e48),
        ),
        (
            (-35.3, 914.4, 2.2, c64(0.25, 0.18)),
            c64(-1.734_750_603_447_317_6e48, -1.399_725_478_878_460_9e48),
        ),
        // 1 / z connection, which has a limited number of grid bits
        (
            (-10.1, -390.6, -465.4, c64(1.4, -1.1)),
            c64(5.532_121_036_469_473, -3.975_853_137_055_375_4),
        ),
    ];
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, 2e-14, &cases);
        xsref::assert_cases(swapped(f), 2e-14, &cases);
    }
}

#[test]
fn test_hyp2f1_f64_close_negative_uppers() {
    // Arb at the binary64 inputs, where the 1/x connection coefficients have opposite poles.
    let input = (-4.181, -4.179, 4.693, -3.667);
    xsref::assert_close(hyp2f1(input), -0.393_422_668_017_331_6, 1e-15, input);
}

#[test]
fn test_hyp2f1_c64_cancelling_connections() {
    // Arb at the exact binary64 inputs, where the solutions of the connection cancel
    let cases = [
        // the quadratic argument, where the 1 / z connection does not resolve F to an epsilon
        (
            (-4.43, 26.72, -13.42, c64(0.4275, -1.327)),
            c64(16.664_668_798_017_694, -4.538_224_150_394_924_5),
        ),
        // the quadratic argument or, without it, the 1 / z connection
        (
            (3.472, -17.01, -26.39, c64(-0.3058, 1.073)),
            c64(-0.093_211_520_714_079_51, 0.309_810_751_897_512_84),
        ),
        // the quadratic argument or, without it, the 1 - z connection
        (
            (-2.494, 9.178, -21.31, c64(0.5596, -0.7375)),
            c64(7_832.549_944_196_287_5, -105_631.836_239_326_27),
        ),
        // 1 - z connection
        (
            (16.4, -53.8, -31.8, c64(0.931, 0.0113)),
            c64(259_712_047_460.024_63, 186_229_022_902.161_77),
        ),
        // 1 / z connection
        (
            (26.2, -68.1, -44.9, c64(2.35, 0.821)),
            c64(-6.184_191_373_882_269e66, -3.476_816_887_078_965e66),
        ),
        // 1 / z connection after an inaccurate continuation from one
        (
            (-43.4, -14.7, -29.6, c64(2.08, 0.493)),
            c64(81_840_852.095_862_78, 101_208_369.647_453_07),
        ),
        // 1 / z connection with c near a pole of its gamma ratios
        (
            (-42.1, -130.8, -7.000_000_01, c64(-0.4487, -1.285)),
            c64(1.671_750_807_250_298_6e57, 3.761_551_503_790_503_4e56),
        ),
        // 1 / z connection that confirms a cancelled Euler series
        (
            (-12.25, -12.25, -44.5, c64(0.55, 0.45)),
            c64(-0.065_354_855_585_448_94, -0.143_987_595_972_401_85),
        ),
        // 1 / z connection that cancels beyond double-double
        (
            (97.0, -17.7, -55.6, c64(1.48, 1.25)),
            c64(217_549_619_026_331.75, 251_909_297_373_986.28),
        ),
        // the quadratic argument in fixed point, where the solutions cancel by up to 1e100
        (
            (-43.61, 109.7, -68.91, c64(0.595, 0.9643)),
            c64(3.026_013_834_894_28e23, -1.124_563_687_775_150_3e24),
        ),
        (
            (-24.63, 94.23, -52.9, c64(0.526, -1.078)),
            c64(-19_745_631_197_334.758, -35_667_927_511_353.16),
        ),
        (
            (66.1, -38.28, -69.66, c64(0.572, -1.024)),
            c64(8_180_701_543_371.186, 28_947_903_988_906.934),
        ),
        // the quadratic argument, where the recurrence cancels beyond its first fixed precision
        (
            (-26.49, -10.37, -191.9, c64(-0.5013, -1.108)),
            c64(0.296_781_748_413_873_3, 2.238_253_389_933_147_4),
        ),
        // 1 / z connection whose Euler-transformed solution does not converge
        (
            (-20.12, -276.4, -10.05, c64(-0.018_58, -1.123)),
            c64(-2.275_520_134_995_96e39, 7.114_374_258_588_013e38),
        ),
        // 1 / z connection that is NaN
        (
            (-4.5, 85.5, -16.46, c64(0.2473, -1.553)),
            c64(1_047.383_200_705_39, -3_033.690_317_717_904_2),
        ),
        // the quadratic argument, where the retried Lopez-Temme series is lossy
        (
            (18.8, 11.0, 41.1, c64(0.67, -1.5)),
            c64(-0.083_062_363_637_967_97, -0.601_672_427_239_903_4),
        ),
        (
            (15.5, 9.4, 31.8, c64(0.64, -1.37)),
            c64(0.660_651_682_337_366, -0.362_803_974_417_121_1),
        ),
        // the quadratic argument, where the Lopez-Temme series is lossy for c > 0
        (
            (-67.4, -4.4, 32.7, c64(0.59, -0.91)),
            c64(-91.802_078_190_038_59, -14.729_669_911_979_657),
        ),
        // the connection at one, where the continued Gauss series is lossy
        (
            (36.61, -99.02, 34.53, c64(0.792, 0.331)),
            c64(9.457_193_574_896_81e-37, 7.617_044_776_684_14e-37),
        ),
        // the quadratic argument, where the Gauss series grows again past the pole
        (
            (-16.6, 19.0, -31.3, c64(0.3, -0.08)),
            c64(14.791_368_027_632_616, -16.452_610_381_719_12),
        ),
        // the quadratic argument in fixed point, where double-double fails for a smaller error
        (
            (-90.8, -96.8, -34.6, c64(-0.56, 2.15)),
            c64(-3.095_123_676_780_864e+85, 2.454_349_935_820_481e+85),
        ),
        (
            (-8.4, 13.6, -41.1, c64(1.13, -1.41)),
            c64(1_838_408.583_461_676_3, -2_847_052.232_859_297_7),
        ),
        // the quadratic argument, where the Gauss series is lossy
        (
            (31.0, -38.2, 48.6, c64(0.2, -0.6)),
            c64(-0.028_843_442_070_005_842, -0.018_835_563_150_934_907),
        ),
        // a form of the negative-c check that is lossy
        ((6.2, -9.9, -3.3, c64(0.6, 0.0)), c64(-75.888_093_171_230_07, 0.0)),
    ];
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, 1e-15, &cases);
        xsref::assert_cases(swapped(f), 1e-15, &cases);
    }
}

#[test]
fn test_hyp2f1_c64_lossy_lopez_temme_retry() {
    // Arb at the exact binary64 inputs
    let cases = [(
        (16.78, 90.75, 99.66, c64(0.15, 1.36)),
        c64(-0.000_948_581_812_357_285_8, -0.000_322_410_305_285_974),
    )];
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, 1e-13, &cases);
        xsref::assert_cases(swapped(f), 1e-13, &cases);
    }
}

#[test]
fn test_hyp2f1_c64_inverse_keeps_rounding_errors() {
    // Arb at the exact binary64 inputs
    let cases = [
        ((5.7, 2.74, -8.4, c64(-2.9, 1.6)), c64(3.156_128_607_628_676, -1.283_131_828_924_665_6)),
        ((-4.3, -3.32, 4.1, c64(-2.6, 3.0)), c64(7.382_166_896_786_017, -15.182_028_181_530_189)),
        (
            (2.1, -4.4, -7.7, c64(-1.2, 0.7)),
            c64(0.183_292_980_001_121_5, 0.151_861_273_740_922_81),
        ),
    ];
    xsref::assert_cases(hyp2f1_complex, 2e-15, &cases);
    xsref::assert_cases(hyp2f1_conj, 2e-15, &cases);
}

#[test]
fn test_hyp2f1_c64_near_one_keeps_rounding_errors() {
    // Arb at the exact binary64 inputs
    let cases = [
        ((3.5, 4.48, 4.7, c64(1.1, 0.7)), c64(2.737_278_223_477_865, -1.866_285_733_241_560_6)),
        ((-2.9, -5.92, 3.4, c64(1.2, 0.3)), c64(15.923_906_811_997_933, 6.835_217_085_792_260_5)),
        ((-2.9, 4.21, -3.7, c64(0.9, 0.7)), c64(-1.899_565_595_387_955_6, 9.907_674_962_605_4)),
    ];
    xsref::assert_cases(hyp2f1_complex, 2e-15, &cases);
    xsref::assert_cases(hyp2f1_conj, 2e-15, &cases);
}

#[test]
fn test_hyp2f1_c64_inverse_keeps_small_parts() {
    // The imaginary parts of both 1/z solutions cancel. mpmath by both connections, the last two
    // Arb at the exact binary64 inputs
    let cases = [
        ((-2.47e-121, -8.5, 2.0, c64(1.267, 2.4e-164)), 1.524_259_956_110_670_3e-129),
        ((-4.737, -3.715, 0.329, c64(1.238, 1.3e-231)), -5.753_813_657_703_511_5e-9),
        ((1e-9, 3.00001, 1.7, c64(2.5, 0.5)), 2.915_693_993_300_947_4e-9),
        ((1e-10, 17.125, 40.75, c64(1.0, 1.0)), 6.304_705_103_909_906e-11),
    ];
    xsref::assert_cases(|input| hyp2f1_complex(input).im, 5e-14, &cases);
}

#[test]
fn test_hyp2f1_c64_near_one_out_of_range() {
    let inf = f64::INFINITY;
    // Arb at the exact binary64 inputs: overflows, also at an integer balance, and an underflow
    let cases = [
        ((-139.4, 544.9, 42.97, c64(0.9965, -0.0083)), c64(-inf, -inf)),
        ((-78.85, 645.7, 237.0, c64(0.9853, -0.0042)), c64(inf, inf)),
        ((-265.5, 656.0, 113.5, c64(1.004, 0.0013)), c64(-inf, inf)),
        ((633.2, -620.2, 278.0, c64(0.9826, 0.01516)), c64(0.0, 0.0)),
    ];
    xsref::assert_cases(hyp2f1_complex, 0.0, &cases);
    xsref::assert_cases(hyp2f1_conj, 0.0, &cases);
    xsref::assert_cases(swapped(hyp2f1_complex), 0.0, &cases);
    // A few ulps from the divergence at 1, on the upper lip of the cut
    let x = 1.0_f64.next_up().next_up();
    let cases = [((-124.7, 370.4, 109.6, c64(x, 0.0)), c64(-inf, -inf))];
    xsref::assert_cases(hyp2f1_complex, 0.0, &cases);
    xsref::assert_cases(hyp2f1_conj, 0.0, &cases);
    // A result in range
    let cases = [(
        (470.3, -556.7, -36.38, c64(1.091, 0.2356)),
        c64(4.287_819_184_160_555e228, -4.581_066_699_410_673e228),
    )];
    xsref::assert_cases(hyp2f1_complex, 1e-15, &cases);
}

#[test]
fn test_hyp2f1_c64_gauss_before_far_lower_pole() {
    // Arb at the exact binary64 inputs
    let cases = [
        (
            (2.528, -1.272, -4160.5, c64(0.0175, 0.0769)),
            c64(1.000_013_525_105_179_4, 5.943_561_321_775_497e-5),
        ),
        // an upper parameter below one, so that F - 1 is summed
        (
            (0.3, -1.2, -4000.4, c64(0.1, 0.2)),
            c64(1.000_008_999_012_340_6, 1.799_831_718_673_105_3e-5),
        ),
        // an Euler polynomial that overflows
        (
            (3.5, 4.2, -3000.5, c64(0.3, 0.2)),
            c64(0.998_531_201_107_819_1, -9.775_468_227_558_874e-4),
        ),
        (
            (3.5, 0.2, -3000.5, c64(-0.3, 0.2)),
            c64(1.000_069_998_832_729_7, -4.668_410_318_538_141e-5),
        ),
    ];
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, 1e-15, &cases);
        xsref::assert_cases(swapped(f), 1e-15, &cases);
    }
}

#[test]
fn test_hyp2f1_c64_large_negative_lower() {
    // Arb at the exact binary64 inputs
    let cases = [
        // the terms at 1 - z grow again past the pole
        (
            (-79.8, -14.9, -451.4, c64(0.76, 0.6)),
            c64(-0.036_956_423_497_991_58, -0.124_975_390_342_745_46),
        ),
        // the Gauss series overflows
        (
            (-24.3, 1.4, -361.4, c64(0.84, -0.01)),
            c64(-1.153_184_608_424_296_2e205, 3.691_572_933_025_879e204),
        ),
        // the solutions at 1/z cancel, also for an integer a - b
        (
            (-47.3, 13.7, -461.1, c64(0.85, 1.25)),
            c64(-0.590_541_046_460_264_2, 3.174_419_489_330_146),
        ),
        (
            (-43.5, 15.5, -375.7, c64(2.0, 2.0)),
            c64(7_136_506_603_880_818.0, 1_180_576_530_108_476.8),
        ),
    ];
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, 1e-15, &cases);
        xsref::assert_cases(swapped(f), 1e-15, &cases);
    }
}

#[test]
fn test_hyp2f1_c64_large_negative_lower_asymptotic() {
    // Arb at the exact binary64 inputs
    let cases = [
        // only the Gauss series matters
        (
            (3.476, -1.728, -22165.6, c64(-1.843, -2.036)),
            c64(0.999_500_561_148_129_8, -5.515_743_935_259_631e-4),
        ),
        (
            (-7.6, -2.677, -891.2, c64(0.5329, -1.801)),
            c64(0.987_415_412_150_917_9, 0.040_841_731_661_601_35),
        ),
        // the solution z^(1 - c) (1 - z)^(c - a - b) F(1 - a, 1 - b; 2 - c; z) dominates
        (
            (-1.207, -4.502, -871.1, c64(0.6333, 1.255)),
            c64(7_193_612_852.919_742, -9_202_798_438.088_661),
        ),
        (
            (3.3, -2.3, -1_000_000.3, c64(0.5001, 0.4)),
            c64(8.422_676_341_646_043e105, -2.371_963_882_572_182_5e104),
        ),
        // both matter
        (
            (-30.2, 1.4, -1500.6, c64(0.55, 0.8)),
            c64(1.015_261_598_695_138_3, 0.023_122_501_145_767_704),
        ),
        // a and c next to integers
        (
            (-3.000_000_1, 8.3, -4000.4, c64(0.5, 1.2)),
            c64(110_537.691_498_762_36, 183_803.331_526_787_57),
        ),
        (
            (2.5, -1.3, -5_000.000_001, c64(0.49, 0.9)),
            c64(1.000_318_461_111_869, 5.850_602_095_726_713e-4),
        ),
        // the terms grow first
        (
            (-1229.7, -20.8, -4465.8, c64(-0.4, 0.22)),
            c64(3.841_416_813_925_208_7, -8.199_980_184_481_442),
        ),
        (
            (-319.8, -10.3, -3283.8, c64(-1.3, 3.0)),
            c64(-4.109_327_759_496_391_5, -2.451_337_599_403_294_7),
        ),
        (
            (32.6, 44.1, -595.8, c64(0.62, 1.03)),
            c64(-1.246_213_207_055_411_8e145, 1.262_764_878_079_795_3e145),
        ),
        (
            (41.4, 22.5, -975.9, c64(0.94, -1.85)),
            c64(4.591_451_000_236_984e152, 1.083_394_714_314_933_6e152),
        ),
        // the terms cancel beyond f64
        (
            (-304.5, 303.7, -885.2, c64(0.654, 1.48)),
            c64(3.102_031_002_131_764e36, -3.523_635_738_631_227e36),
        ),
        (
            (106.1, -181.8, -991.7, c64(1.42, 1.39)),
            c64(-2.795_411_912_919_811e80, 3.744_731_459_853_667_5e80),
        ),
        (
            (-19.99, 260.1, -622.3, c64(0.806, -1.04)),
            c64(3.937_136_796_037_887_4e241, -4.533_162_784_129_926e241),
        ),
        (
            (-280.9, 377.7, -1821.4, c64(2.62, 1.25)),
            c64(2.167_292_679_525_065_7e280, -8.367_108_757_066_473e280),
        ),
        // the first series alone does not resolve
        (
            (24.0, 348.0, -2408.4, c64(-1.94, 1.77)),
            c64(-1.726_727_178_522_947_8e29, -2.766_926_064_803_774_2e29),
        ),
        (
            (1478.0, -24.12, -2020.9, c64(-0.773, 1.44)),
            c64(-6.262_597_897_782_724e160, 1.322_139_014_505_585_7e160),
        ),
        // next to the cut
        (
            (2.5, 1.5, -300.3, c64(1.5, 0.0)),
            c64(-2.447_935_751_274_358_3e152, -3.369_294_510_529_299_7e152),
        ),
    ];
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, 2e-15, &cases);
        xsref::assert_cases(swapped(f), 2e-15, &cases);
        // beyond f64, also where a b underflows or by more than 2^(1e12)
        let infinity = c64(f64::INFINITY, f64::INFINITY);
        assert_eq!(f((-1.703, -4.168, -80227.3, c64(0.7964, 0.522))), infinity);
        assert_eq!(f((-1e-200, 3e-200, -9000.3, c64(1.2, 0.1))), infinity);
        assert_eq!(f((5.3, 3.7, -5e12 - 0.3, c64(1.1, 3.0))), infinity);
        assert_eq!(f((2272.4, 11.5, -2566.2, c64(0.2, -0.13))), -infinity.conj());
        // (where the second series cancels)
        assert_eq!(f((253.98, -41.42, -185.98, c64(0.98, -0.14))), infinity.conj());
        assert_eq!(f((-117.9, 565.7, -894.5, c64(1.35, -1.08))), infinity);
        // (where f64 cancels to a finite value, next to an integer c)
        assert_eq!(f((95.79, 1468.0, -3_029.000_000_01, c64(-0.0184, -0.549))), infinity);
    }
}

#[test]
fn test_hyp2f1_c64_cancelling_euler_polynomial() {
    // Arb at the exact binary64 inputs
    let cases = [
        (
            (-9.5, 10.0, -241.5, c64(0.4993, 0.0364)),
            c64(1.145_821_813_650_94, -0.035_090_071_569_801_07),
        ),
        // the polynomial overflows
        (
            (-10.5, -7.981, -903.5, c64(0.5555, -0.3438)),
            c64(5_086_173.652_279_725, -573_096.873_997_167_6),
        ),
        // negative integers c - a and c - b
        (
            (-16.5, 16.5, -400.5, c64(0.3289, 0.3392)),
            c64(1.217_510_520_740_128_4, 0.285_703_324_352_058_25),
        ),
        // Pfaff terms that cancel to 1e-16 of the largest
        (
            (-10.5, 9.5, -926.5, c64(0.5111, 0.3866)),
            c64(4_652_476.232_208_412, 5_770_940.418_919_053),
        ),
    ];
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, 1e-15, &cases);
        xsref::assert_cases(swapped(f), 1e-15, &cases);
        // beyond f64, where a subnormal b leaves the first Pfaff ratio without precision
        assert!(f((-603.5, 5e-324, -903.5, c64(1.001, 1e-5))).is_infinite());
    }
}

#[test]
fn test_hyp2f1_c64_far_next_to_cut() {
    // No series resolves these, but the fixed-point sum must not divide by zero.
    let unresolved = [
        (30.25, 236.5, 105.25, c64(1.4e143, 1.6e-7)),
        (148.0, -0.18, 1.8e48, c64(7.4e58, 7.6e-98)),
    ];
    xsref::assert_nan(hyp2f1_complex, &unresolved);
}

#[test]
fn test_hyp2f1_c64_large_c_far() {
    // Arb at the binary64 inputs, including the two lips of the cut.
    let cases = [
        ((0.5, 0.25, 1e16, c64(-1e17, 0.0)), c64(0.744_825_078_404_409_1, 0.0)),
        ((0.5, 1.5, 1e16, c64(1e17, 1e17)), c64(0.147_268_855_443_544_5, 0.265_961_627_810_630_2)),
        ((2.5, -0.3, 8e15, c64(3e19, 1e15)), c64(8.753_459_183_393_64, -12.047_849_564_739_756)),
        (
            (0.5, 0.25, 1e300, c64(1e300, 0.0)),
            c64(1.098_101_422_171_166_7, 0.144_790_917_723_567_53),
        ),
        (
            (-2.2, -4.1, 1e200, c64(1e198, 1e193)),
            c64(1.091_880_063_642_322, 9.356_246_576_383_81e-7),
        ),
    ];
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, 1e-14, &cases);
        xsref::assert_cases(swapped(f), 1e-14, &cases);
    }
    // The finite part has a subnormal prefactor, and Im F underflows (Arb).
    let input = (357.0, 1638.0, 7.5e29, c64(4.1e27, 0.0));
    let [re, im] = hyp2f1_parts(input);
    xsref::assert_close(re, -1.033_228_826_306_214e-297, 1e-14, input);
    assert_eq!(im, 0.0);
}

#[test]
fn test_hyp2f1_c64_large_c_cancellation() {
    // Arb at the binary64 inputs, including both lips of the cut.
    let cases = [
        (
            (2.5, 3.5, 1e70, c64(4e69, 0.0)),
            c64(-2.080_224_379_945_361_7, -1.527_404_647_851_215_5),
        ),
        (
            (2.0, 3.0_f64.next_up(), 1.6e17, c64(-3.5e17, 7.9e16)),
            c64(0.035_272_909_716_013_684, 0.011_530_437_173_956_309),
        ),
        ((3.6, 2.1, 1e8, c64(3e6, -1e6)), c64(1.278_025_923_543_2, -0.123_435_972_744_268_87)),
        (
            (-4.1, (-3.0_f64).next_down(), 4e8, c64(5e5, 3e5)),
            c64(1.015_413_125_829_435_9, 0.009_296_576_325_101_898),
        ),
        // c - a and c - b are rounded, and a and b are not small next to sqrt(eps) c.
        (
            (-3.9, 2.1, 9.7e7, c64(-1.4e7, 3.1e6)),
            c64(3.189_788_210_993_224_7, -0.828_547_035_037_093_7),
        ),
        // moderate c (Im F = -5.2e-40 in the first case)
        ((4.8, 0.81, 4.3e5, c64(3900.0, 0.0)), c64(1.037_046_101_493_582, 0.0)),
        ((3.4, 2.4, 3e7, c64(1.2e6, 4e5)), c64(1.434_732_434_972_594, 0.224_779_288_463_379_22)),
        // next to a zero
        (
            (-0.999_999_999_999_999_9, -5.999_999_999_999_998, 6e11, c64(-1e11, 6e3)),
            c64(3.474_015_770_986_639e-16, 5.999_999_999_999_998e-8),
        ),
        // z near 1 for b close to c, also on the cut
        (
            (4.9, 35000.0, 35004.0, c64(0.989, 0.013)),
            c64(-210_723_084.581_446_3, -403_395_019.287_862_6),
        ),
        (
            (2.7, 20000.0, 20004.2, c64(1.06, 0.0)),
            c64(-1_181.884_365_248_479_5, 1_626.724_272_415_554_4),
        ),
        (
            (0.5, 90000.0, 89997.5, c64(0.9993, -0.0015)),
            c64(20.702_972_607_421_223, -13.407_936_889_369_335),
        ),
        // also for a small c |1 - z|, where that series has no small term
        (
            (4.6, 10000.0, 10008.0, c64(0.995, 0.005)),
            c64(-5_385_166_904.798_861, -800_525_272.085_146_2),
        ),
        (
            (0.5, 30000.0, 30007.5, c64(1.0005, 0.0005)),
            c64(22.339_609_447_108_327, 35.576_272_818_690_46),
        ),
        (
            (-0.3, 20000.0, 20009.4, c64(0.9988, 0.0006)),
            c64(0.148_612_328_976_200_9, -0.015_505_600_448_903_896),
        ),
        // b + 1 is rounded
        (
            (-7.3, 524_287.8, 524_288.4, c64(1.0, 3e-5)),
            c64(1.830_099_565_010_009_4e-34, 8.963_886_701_339_99e-34),
        ),
    ];
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, 1e-13, &cases);
        xsref::assert_cases(swapped(f), 1e-13, &cases);
    }
}

#[test]
fn test_hyp2f1_c64_large_c_tiny_imag() {
    // Im F is proportional to a b. Arb at the binary64 inputs, compared componentwise.
    let input = (-0.000_24, -7.4e-5, 200.0, c64(2.71, 0.1));
    let expected = [1.000_000_000_242_297_3, 9.003_032_952_868_141e-12];
    xsref::assert_close(hyp2f1_parts(input), expected, 1e-13, input);
    // Next to the cut, Im F is that of a small solution at 1 - z.
    let input = (-5.5, 2980.4, 2981.9, c64(1.006, 1e-20));
    let expected = [2.234_259_259_567_823e-24, 3.939_057_141_019_418e-13];
    xsref::assert_close(hyp2f1_parts(input), expected, 1e-13, input);
}

#[test]
fn test_hyp2f1_c64_very_large_c() {
    // Arb
    let cases = [
        ((-89.6, -71.8, 1.1e78, c64(2.4e50, -1.2e-165)), c64(1.0, -7.018_123_636_363_636e-240)),
        (
            (-0.24, 56.0, 1.1e83, c64(5.2e77, 2.6e-160)),
            c64(0.999_936_458_948_023_5, -3.177_377_977_270_182_3e-242),
        ),
    ];
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, 1e-15, &cases);
        xsref::assert_cases(swapped(f), 1e-15, &cases);
    }
}

#[test]
fn test_hyp2f1_c64_vanishing_series_sum() {
    // Arb. A fixed-point sum without resolved bits could overflow an integer in debug builds.
    let cases = [(
        (42.000_000_000_000_014, 1e-218, -5e-322, c64(0.99, -0.4)),
        c64(5.089_751_927_307_159_3e119, 8.868_548_737_561_76e119),
    )];
    xsref::assert_cases(hyp2f1_complex, 1e-15, &cases);
}

#[test]
fn test_hyp2f1_c64_near_one_rounded_balance() {
    // Arb. c - a - b is next to an integer, and in all but the last case, so is c - a or c - b.
    let cases = [
        (
            (1e-16, -2.1, -4.1, c64(0.97, 0.11)),
            c64(0.999_999_999_999_999_6, -1.081_872_791_336_797e-16),
        ),
        (
            (-3e-10, -0.4, -1.4, c64(0.91, -0.07)),
            c64(1.000_000_000_617_809_8, -9.555_332_023_167_89e-10),
        ),
        // a + b - c rounds differently from c - a - b.
        (
            (-24.97, 3e-14, -24.970_000_000_000_2, c64(1.001, 0.001)),
            c64(1.000_000_000_000_196_7, 7.068_583_470_629_145e-14),
        ),
        // The series stop before the pole of the first one.
        ((2.0, 5.9, 18.900_000_001, c64(0.99, 0.0)), c64(2.265_006_822_077_076_3, 0.0)),
    ];
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, 1e-15, &cases);
        xsref::assert_cases(swapped(f), 1e-15, &cases);
    }
}

#[test]
fn test_hyp2f1_c64_near_one_rounded_differences() {
    // Arb. The rounding errors of c - a and c - b are magnified by about ln(c).
    let cases = [
        (
            (-0.2, 1e4, 9_997.6, c64(1.0, 1e-5)),
            c64(4.817_994_678_906_023_5, 0.459_110_085_168_688_45),
        ),
        (
            (0.1, 1e5, 99_998.7, c64(1.000_009, 5e-6)),
            c64(2.682_995_290_557_899, 0.851_347_767_719_491_7),
        ),
        (
            (0.61, 1e4, 9_998.65, c64(0.999_97, -4e-5)),
            c64(269.313_779_708_361_84, -1_123.416_131_582_936_7),
        ),
        // c - b is exact, and |ln(1 - z)| = 69 magnifies the error of c - a.
        (
            (0.1, 3_001.2, 3_000.0, c64(1.0, 1e-30)),
            c64(-2.878_481_827_119_480_8e33, 5.649_338_673_814_344e33),
        ),
    ];
    for f in [hyp2f1_complex, hyp2f1_conj] {
        xsref::assert_cases(f, 3e-15, &cases);
        xsref::assert_cases(swapped(f), 3e-15, &cases);
    }
}

#[test]
fn test_hyp2f1_c64_near_one_tiny_upper() {
    // Arb at the binary64 inputs. Im F is proportional to a.
    let input = (-1.5e-5, 51_390.8, 51_397.0, c64(0.999_857, 1.05e-5));
    let expected = [0.999_876_163_604_693_7, -6.161_892_364_910_337e-7];
    xsref::assert_close(hyp2f1_parts(input), expected, 1e-13, input);
}
