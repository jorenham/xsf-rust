// there are no xsref tables, so we use smoke tests instead

use core::f64::consts;
use core::hint;
use num_complex::{Complex64, c64};
use std::panic;

use crate::DENORM_MIN;
const I: num_complex::Complex<f64> = num_complex::Complex::new(0.0, 1.0);
const LN_3: f64 = 1.098_612_288_668_109_8_f64;

// Same sign and within one least subnormal, for results Arb rounds just off a midpoint of the
// leading term
fn assert_near_subnormal(actual: f64, expected: f64) {
    assert_eq!(actual.is_sign_negative(), expected.is_sign_negative(), "{actual:e}");
    assert!((actual - expected).abs() <= DENORM_MIN, "{actual:e} != {expected:e}");
}

fn assoc_legendre_p((n, m, x): (i32, i32, f64)) -> f64 {
    xsf::assoc_legendre_p(n, m, x)
}

fn assoc_legendre_p_real_degree((n, m, x): (f64, i32, f64)) -> f64 {
    xsf::assoc_legendre_p(n, m, x)
}

fn assoc_legendre_p_norm((n, m, x): (i32, i32, f64)) -> f64 {
    xsf::assoc_legendre_p_norm(n, m, x)
}

/// `assoc_legendre_p(n, m, x)` and its entry in `assoc_legendre_p_all(n, m, x)`
fn assoc_legendre_p_and_all((n, m, x): (usize, usize, f64)) -> [f64; 2] {
    let p = xsf::assoc_legendre_p(i32::try_from(n).unwrap(), i32::try_from(m).unwrap(), x);
    [p, xsf::assoc_legendre_p_all(n, m, x)[(n, isize::try_from(m).unwrap())]]
}

/// `Q_n^m(z)` and its derivative, from `assoc_legendre_q_all(n, m, z)`
fn assoc_legendre_q((n, m, z): (usize, usize, Complex64)) -> [Complex64; 2] {
    let (q, d) = xsf::assoc_legendre_q_all(n, m, z);
    let m = isize::try_from(m).unwrap();
    [q[(n, m)], d[(n, m)]]
}

/// `Q_n^m(x)` and its derivative, from `assoc_legendre_q_all(n, m, x)`
fn assoc_legendre_q_real((n, m, x): (usize, usize, f64)) -> [f64; 2] {
    let (q, d) = xsf::assoc_legendre_q_all(n, m, x);
    let m = isize::try_from(m).unwrap();
    [q[(n, m)], d[(n, m)]]
}

/// The real and imaginary parts of `values`, to compare them separately (`M` is `2 * N`)
fn parts<const N: usize, const M: usize>(values: [Complex64; N]) -> [f64; M] {
    values
        .map(|c| [c.re, c.im])
        .as_flattened()
        .try_into()
        .unwrap()
}

// legendre_p

#[test]
fn test_legendre_p_f64() {
    xsref::assert_cases(|n| xsf::legendre_p(n, 0.0), 0.0, &[(0, 1.0), (1, 0.0), (2, -0.5)]);
}

#[test]
fn test_legendre_p_c64() {
    assert_eq!(
        [xsf::legendre_p(0, I), xsf::legendre_p(1, I), xsf::legendre_p(2, I),],
        [c64(1.0, 0.0), I, c64(-2.0, 0.0)],
    );
}

// legendre_p_all

#[test]
fn test_legendre_p_all_f64() {
    assert_eq!(xsf::legendre_p_all(2, 0.0), vec![1.0, 0.0, -0.5]);
}

#[test]
fn test_legendre_p_finite_recurrence() {
    let p = xsf::legendre_p_all(5, -0.0_f64);
    xsref::assert_close(p[5], 0.0, 0.0, (5, -0.0));
    xsref::assert_close(xsf::legendre_p(3, f64::MAX), f64::INFINITY, 0.0, (3, f64::MAX));
}

#[test]
fn test_legendre_p_all_c64() {
    assert_eq!(xsf::legendre_p_all(2, I), vec![c64(1.0, 0.0), I, c64(-2.0, 0.0)],);
}

// sph_legendre_p

#[test]
fn test_sph_legendre_p_f64() {
    assert_eq!(
        [
            xsf::sph_legendre_p(0, 0, 0.0),
            xsf::sph_legendre_p(1, 0, 0.0),
            xsf::sph_legendre_p(1, 1, 0.0),
        ],
        [0.282_094_791_773_878_14, 0.488_602_511_902_919_87, 0.0],
    );
}

#[test]
fn test_sph_legendre_p_near_root() {
    // Arb at the exact binary64 theta and phi.
    let (theta, phi) = (1.698, 0.25);
    let expected = 3.915_705_706_415_522e-6;
    xsref::assert_close(xsf::sph_legendre_p(12, 2, theta), expected, 5e-14, (12, 2, theta));
    let expected = c64(3.436_355_045_444_885e-6, 1.877_289_317_313_812_7e-6);
    let actual = xsf::sph_harm_y(12, 2, theta, phi);
    xsref::assert_close(actual, expected, 5e-14, (12, 2, theta, phi));
}

#[test]
fn test_sph_legendre_p_near_poles() {
    // Arb at the exact binary64 angles.
    let actual = [
        xsf::sph_legendre_p(1000, 0, 1e-4),
        xsf::sph_legendre_p_all(270, 0, 3.139)[(270, 0)],
        xsf::sph_harm_y(246, 1, 1.25e-8, 0.0).re,
        xsf::sph_harm_y_all(840, 3, 3.139, 0.0)[(840, -3)].re,
        xsf::sph_legendre_p(2000, 200, 0.01),
    ];
    let expected = [
        12.587_257_295_091_11,
        5.779_040_221_037_606,
        -9.649_716_962_229_656e-6,
        -1.835_646_229_856_997,
        1.036_235_984_506_590_4e-174,
    ];
    xsref::assert_close(actual, expected, 5e-14, ());
}

#[test]
fn test_sph_legendre_p_high_degree() {
    // Arb at the exact binary64 angles.
    let actual = [
        xsf::sph_legendre_p(737, -39, 3.031),
        xsf::sph_legendre_p(737, 39, 0.111),
        xsf::sph_legendre_p(1000, 100, 0.001),
        xsf::sph_legendre_p(1000, 80, 0.145),
        xsf::sph_legendre_p(985, -24, 2.863),
        xsf::sph_legendre_p(955, -88, 2.81),
        xsf::sph_legendre_p(857, 21, 0.484),
        xsf::sph_legendre_p(1000, 100, 1.5),
        xsf::sph_harm_y(140, 4, 0.03, 0.0).re,
    ];
    let expected = [
        -0.768_359_590_862_618_1,
        0.564_419_885_342_027,
        9.465_122_155_077_891e-188,
        -0.868_647_443_494_274_5,
        0.060_522_510_891_658_87,
        -0.210_498_150_316_137_94,
        -0.020_256_142_635_829_606,
        0.066_414_899_184_214_3,
        1.475_633_480_203_702_6,
    ];
    xsref::assert_close(actual, expected, f64::EPSILON, ());
}

#[test]
fn test_sph_legendre_p_scaled_diagonal() {
    // Arb applied to the spherical normalization of P_n^m(cos(theta)).
    let expected = -5.828_985_299_854_025e-252;
    let scalar = xsf::sph_legendre_p(600, 475, 0.2);
    let all = xsf::sph_legendre_p_all(600, 475, 0.2);
    let actual = [scalar, all[(600, 475)], -all[(600, -475)]];
    xsref::assert_close(actual, [expected; 3], 1e-12, (600, 475, 0.2));
}

#[test]
fn test_sph_legendre_p_complex_diagonal_underflow() {
    // Arb at the exact binary64 angles, with one |sin(theta)| factor for odd orders.
    xsref::assert_cases(
        |(n, m, z)| parts([xsf::sph_legendre_p(n, m, z)]),
        1e-13,
        &[
            ((2, 1, c64(0.0, DENORM_MIN)), [-DENORM_MIN, 0.0]),
            ((193, -82, c64(-1.047e-4, 0.0)), [2.497_292_865_450_273_2e-287, 0.0]),
            ((193, 82, c64(0.0, 1e-4)), [-5.778_864_922_950_085e-289, 0.0]),
            (
                (200, 82, c64(1e-4, 1e-20)),
                [1.308_945_117_952_000_7e-287, 1.073_334_966_810_981_3e-301],
            ),
            ((200, 91, c64(1e-4, 0.0)), [-4.0 * DENORM_MIN, 0.0]),
        ],
    );
}

#[test]
fn test_sph_legendre_p_c64() {
    let indices = [(0, 0), (1, 0), (1, 1)];
    xsref::assert_close_atol(
        indices.map(|(n, m)| xsf::sph_legendre_p(n, m, I)),
        [
            c64(0.282_094_791_773_878_2, 0.0),
            c64(0.753_953_074_239_480_4, 0.0),
            c64(-0.406_025_136_855_663_4, 0.0),
        ],
        0.0,
        f64::EPSILON,
        (indices, I),
    );
}

// sph_legendre_p_all

fn degree_one_grid<T: Copy>(table: &xsf::LegendreTable<T>) -> [[T; 3]; 2] {
    assert_eq!(table.shape(), (2, 3));
    [0, 1].map(|n| [0, 1, -1].map(|m| table[(n, m)]))
}

#[test]
fn test_sph_legendre_p_all_f64() {
    assert_eq!(
        degree_one_grid(&xsf::sph_legendre_p_all(1, 1, 0.0)),
        [[0.282_094_791_773_878_14, 0.0, 0.0], [0.488_602_511_902_919_87, 0.0, 0.0]]
    );
}

#[test]
fn test_sph_legendre_p_all_high_degree() {
    // Arb at the exact binary64 angles.
    let actual = [
        xsf::sph_legendre_p_all(200, 2, 0.1)[(200, 2)],
        xsf::sph_legendre_p_all(300, 4, 0.1)[(300, 4)],
        xsf::sph_legendre_p_all(400, 1, 3.0)[(400, -1)],
        xsf::sph_legendre_p_all(300, 100, 0.1)[(300, 100)],
        xsf::sph_legendre_p_all(2000, 600, 0.2)[(2000, 600)],
        xsf::sph_harm_y_all(200, 2, 0.1, 0.0)[(200, -2)].re,
    ];
    let expected = [
        -0.882_167_263_910_922_2,
        -0.317_433_702_000_502_86,
        0.492_113_105_952_036_9,
        5.983_508_119_350_521e-42,
        9.810_964_227_428_321e-61,
        -0.882_167_263_910_922_2,
    ];
    xsref::assert_close(actual, expected, f64::EPSILON, ());
}

#[test]
fn test_sph_legendre_p_all_subnormal_angle() {
    // Arb: 17847.9 times the least subnormal
    let theta = f64::from_bits(1);
    assert_eq!(xsf::sph_legendre_p_all(2000, 1, theta)[(2000, -1)], 17_848.0 * theta);
}

#[test]
fn test_sph_legendre_p_all_positive_zeros() {
    // The degree is below |m| at 0.3, and P is 0 at the pole.
    for (theta, n) in [(0.3, 0), (0.0, 200)] {
        let p = xsf::sph_legendre_p_all(200, 1, theta)[(n, -1)];
        assert_eq!(p.to_bits(), 0.0_f64.to_bits(), "{theta}");
    }
}

#[test]
fn test_sph_legendre_p_all_complex_diagonal_underflow() {
    // Arb with one |sin(theta)| factor.
    let z = c64(1e-4, 1e-5);
    let expected = c64(2.886_596_306_947_901_5e-293, -8.744_320_109_530_668e-293);
    let all = xsf::sph_legendre_p_all(193, 83, z);
    xsref::assert_close([all[(193, 83)], all[(193, -83)]], [expected, -expected], 1e-13, z);
}

#[test]
fn test_sph_legendre_p_all_c64() {
    let grid = degree_one_grid(&xsf::sph_legendre_p_all(1, 1, I));
    xsref::assert_close_atol(
        grid.as_flattened().try_into().unwrap(),
        [
            c64(0.282_094_791_773_878_2, 0.0),
            c64(0.0, 0.0),
            c64(0.0, 0.0),
            c64(0.753_953_074_239_480_4, 0.0),
            c64(-0.406_025_136_855_663_4, 0.0),
            c64(0.406_025_136_855_663_4, 0.0),
        ],
        0.0,
        f64::EPSILON,
        (1, 1, I),
    );
}

// assoc_legendre_p

#[test]
fn test_assoc_legendre_p_f64() {
    xsref::assert_cases(
        assoc_legendre_p,
        0.0,
        &[
            ((0, 0, 0.0), 1.0),
            ((1, 0, 0.0), 0.0),
            ((0, 1, 0.0), 0.0),
            ((1, 1, 0.0), -1.0),
            // P_n(+-1) = (+-1)^n, and P_n^m(+-1) = 0 for m != 0
            ((3, 0, 1.0), 1.0),
            ((3, 0, -1.0), -1.0),
            ((2, 0, -1.0), 1.0),
            ((3, 1, 1.0), 0.0),
            ((2, -1, -1.0), 0.0),
        ],
    );
}

#[test]
fn test_assoc_legendre_p_c64() {
    assert_eq!(
        [
            xsf::assoc_legendre_p(0, 0, I),
            xsf::assoc_legendre_p(1, 0, I),
            xsf::assoc_legendre_p(0, 1, I),
            xsf::assoc_legendre_p(1, 1, I),
        ],
        [c64(1.0, 0.0), I, c64(0.0, 0.0), c64(-consts::SQRT_2, 0.0)],
    );
}

#[test]
fn test_assoc_legendre_p_negative_degree() {
    // P_n^m = P_{-n-1}^m (DLMF 14.9.5); mpmath `legenp(n, m, z, type=2)`
    xsref::assert_cases(
        assoc_legendre_p,
        f64::EPSILON,
        &[
            ((-2, 0, 0.5), 0.5),
            ((-3, 1, 0.5), -1.299_038_105_676_658),
            ((-3, -1, 0.5), 0.216_506_350_946_109_65),
            ((-4, 2, -0.3), -4.095_000_000_000_001),
        ],
    );
    let z = c64(0.5, 0.2);
    let expected = c64(-1.410_682_430_103_991, -0.370_033_672_257_135_8);
    xsref::assert_close(xsf::assoc_legendre_p(-3, 1, z), expected, f64::EPSILON, (-3, 1, z));
    xsref::assert_close(xsf::legendre_p(-1, 0.5), 1.0, f64::EPSILON, (-1, 0.5));
    xsref::assert_close(xsf::legendre_p(-3, 0.5), -0.125, f64::EPSILON, (-3, 0.5));
}

#[test]
fn test_assoc_legendre_p_fractional_near_minus_one() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        assoc_legendre_p_real_degree,
        1e-14,
        &[
            ((44.03, 10, -1.0 + 1e-14), -3.492_427_763_084_251e75),
            ((80.3, -20, -1.0 + 1e-6), -2_457.264_734_667_892),
            ((9.161, 0, -1.0 + 5.062e-3), -0.712_662_300_089_691_9),
            ((13.18, 1, -1.0 + 5.001e-3), -2.517_165_023_074_915_6),
            ((15.000_000_000_000_853, 1, -0.999_999_999_999_992_9), 3.415_900_376_735_552_5e-16),
        ],
    );
}

#[test]
fn test_assoc_legendre_p_fractional_below_order() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        assoc_legendre_p_real_degree,
        f64::EPSILON,
        &[
            ((0.3, 10, -0.35), -3_660_700.225_705_066),
            ((8.25, 10, -0.35), -70_948_734.898_699_25),
            ((-1.3, 30, -0.35), -1.319_865_037_460_323_8e35),
            ((-0.25, 30, 0.0), 1.983_783_263_368_503_2e30),
            ((15.33, -39, 0.01106), 1.270_118_814_081_991e-48),
            ((-2.5, -60, 0.05), 5.795_245_028_887_463e-84),
            ((-0.5, -45, 0.02), 3.407_530_961_614_27e-57),
            ((0.5, -60, 0.0), 1.194_354_732_027_712e-82),
            ((-0.5, -171, 0.01), 1.458_367_367_528_55e-310),
            ((-4.54, 9, 0.9999), 3.578_804_137_439_676e-15),
            ((-1e-16, 86, 0.99), 39_730_187_285_583.66),
            // Underflows with a negative sign.
            ((0.5, 85, 1.0 - f64::EPSILON / 2.0), -0.0),
        ],
    );
}

#[test]
fn test_assoc_legendre_p_fractional_degree_large_order() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        assoc_legendre_p_real_degree,
        f64::EPSILON,
        &[
            ((1.0 - f64::EPSILON / 2.0, 20, -0.9), -83_237_806_456_705.02),
            ((33.0 + f64::EPSILON.sqrt(), 32, 1e-12), -1.683_307_608_336_1e37),
            ((80.5, 50, -0.85), -3.537_052_927_500_756e94),
            ((200.5, 80, -0.99), -3.451_624_746_616_401e209),
            ((100.5, 100, 0.5), 4.275_741_014_516_39e181),
            ((400.5, 120, 1.0 - 1e-10), 1.854_131_341_173_931_3e-194),
            ((100.5, 110, 0.99), -8.474_581_278_104_99e98),
            // DLMF 14.3.4 vanishes at x = 1 for m > 0, where Arb is indeterminate.
            ((100.5, 100, 1.0), 0.0),
        ],
    );
}

#[test]
fn test_assoc_legendre_p_large_fractional_degree() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        assoc_legendre_p_real_degree,
        f64::EPSILON,
        &[
            ((995.3, 1, -0.9999), 38.945_864_686_644_4),
            ((999.3, 10, -0.99), -2.191_905_706_797_887_7e28),
            ((540.3, 12, -0.999), 1.018_949_471_447_725_7e32),
            ((990.5, -1, -0.999), 0.000_109_615_762_001_759_37),
            ((141.3, -10, -0.95), 3.439_624_019_371_513e-23),
            ((999.5, -3, -0.9999), 9.728_491_237_647_556e-11),
            ((311.5, -3, 0.88), -5.923_507_244_288_399e-10),
            ((9999.5, -3, -0.9999), -5.116_654_313_796_771e-14),
            ((99_999.5, -12, 1.0 - 4e-9), 2.598_947_157_250_244e-62),
            ((99_999.5, -12, -1.0 + 7e-9), 3.625_071_838_960_114e-61),
        ],
    );
}

#[test]
fn test_assoc_legendre_p_fractional_degree_negative_x() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        assoc_legendre_p_real_degree,
        f64::EPSILON,
        &[
            ((47.3, 10, -0.8673), 9.883_302_772_075_988e15),
            ((-48.42, 11, -0.8293), 2.339_723_040_020_629_2e16),
            ((-47.4, 11, -0.3238), -1.633_233_785_267_691_6e16),
            ((-36.63, 7, -0.1924), -29_582_163.277_406_525),
            ((-29.93, -10, -0.8673), 3.575_169_292_489_753e-16),
            ((-69.6, -38, -0.8706), -9.342_195_995_415_247e-70),
            ((-1.808, -1, -0.5225), 0.689_188_531_594_108_3),
            ((20.3, -150, -0.9), 9.051_324_291_298_858e-169),
            ((3.198e-11, -6, -0.8673), 3.869_875_796_680_268),
        ],
    );
}

#[test]
fn test_assoc_legendre_p_fractional_left_endpoint_series() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        assoc_legendre_p_real_degree,
        5e-12,
        &[
            ((84.9, -20, -0.9717), -7.062_867_763_595_388e-40),
            ((95.5, 7, -0.978), 2_336_175_972_334.611_3),
            ((44.03, 10, -0.96), 7_996_923_035_198_274.0),
        ],
    );
}

#[test]
fn test_assoc_legendre_p_ferrers_negative_order() {
    // Arb at the exact binary64 inputs, including the neighbor of -1.
    let near = -1.0 + 0.5 * f64::EPSILON;
    let with_reflected_degree = |(n, m, x)| {
        [assoc_legendre_p_real_degree((n, m, x)), assoc_legendre_p_real_degree((-1.0 - n, m, x))]
    };
    xsref::assert_cases(
        with_reflected_degree,
        f64::EPSILON,
        &[
            ((0.0, -10, -0.5), [6.696_428_571_428_572e-5; 2]),
            ((-1.0, -1, 0.001), [0.999_000_499_500_374_6; 2]),
            ((91_210_395.0, -91_210_396, near), [1_232.054_081_147_147_6; 2]),
            ((47.0, -48, near), [3.415_407_392_770_131_6e301; 2]),
        ],
    );
}

#[test]
fn test_assoc_legendre_p_large_negative_order_ratio() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        assoc_legendre_p_real_degree,
        5e-14,
        &[
            ((132.0, -101, -0.55), 8.779_944_244_395_376e-211),
            ((132.5, -101, -0.55), 5.201_198_245_428_782e-211),
            ((167.7, -3, 0.5), 7.392_532_985_669_58e-9),
            ((172.000_000_000_000_03, -1, -0.999_999_999_999_999_7), -1.283_076_826_079_605e-8),
            ((200.5, -3, -1.0 + 0.5 * f64::EPSILON), 23_346_806_942.068_13),
            ((200.5, -3, 1.0), 0.0),
        ],
    );
    xsref::assert_cases(
        assoc_legendre_p_real_degree,
        1e-11,
        &[((5371.0, -3, 0.999_999_694_031_632_8), 2.802_835_013_009_883e-12)],
    );
}

#[test]
fn test_assoc_legendre_p_zero_and_infinity() {
    // P_n^m(0) = 0 for odd n + m (DLMF 14.5.1), also where the diagonal (-1)^m (2m-1)!! overflows;
    // and P_n has a positive leading coefficient (DLMF 18.5.16)
    let inf = f64::INFINITY;
    assert_eq!(
        [
            xsf::assoc_legendre_p(201, 200, 0.0),
            xsf::assoc_legendre_p(153, 152, 0.0),
            xsf::assoc_legendre_p(200, 200, 0.0),
            xsf::assoc_legendre_p(201, 201, 0.0),
            xsf::assoc_legendre_p(3, 0, -inf),
            xsf::legendre_p(3, inf),
            xsf::legendre_p(3, -inf),
            xsf::legendre_p(4, -inf),
        ],
        [0.0, 0.0, inf, -inf, -inf, inf, -inf, inf],
    );
}

#[test]
fn test_assoc_legendre_p_near_one() {
    // Arb at the exact binary64 inputs, on and above the diagonal.
    xsref::assert_cases(
        assoc_legendre_p,
        4e-15,
        &[
            ((37, 37, -0.999_999_9), -2.050_020_772_757_035_8e-71),
            ((40, 20, 0.999_999_9), 1.372_853_445_569_146_4e-28),
            ((50, -30, -0.9999), 1.146_646_079_117_185_7e-97),
        ],
    );
    xsref::assert_cases(
        assoc_legendre_p_real_degree,
        1e-14,
        &[
            ((-134.0, 80, -1.0 + 7e-6), -0.019_071_141_116_821_52),
            ((73.0, -60, 1.0 - 1e-6), 1.119_212_534_864_863_4e-271),
            ((60.0, 10, 0.9999), 33_365_343.515_278_96),
            ((133.6, 32, 0.9999), 4.354_589_436_349_169e31),
            ((450.0, 39, 0.9936), -2.760_607_431_080_893_4e99),
        ],
    );
    let expected = -2.182_723_203_681_194_5e-124;
    let actual = xsf::assoc_legendre_p_norm(37, 37, -0.999_999_9);
    xsref::assert_close(actual, expected, 4e-15, (37, 37, -0.999_999_9));
    let z = c64(0.999_999_9, 1e-9);
    let expected = c64(1.366_678_492_430_162e-28, -1.371_205_902_775_487_2e-29);
    xsref::assert_close(xsf::assoc_legendre_p(40, 20, z), expected, 4e-15, (40, 20, z));
}

#[test]
fn test_assoc_legendre_p_large_order() {
    // Regression test: (2m)! overflowed and 1/m! underflowed for large m, e.g. lpmv(0.1, 86,
    // 86) was inf.
    xsref::assert_cases(
        |(x, m, v): (f64, i32, f64)| xsf::assoc_legendre_p(v, m, x),
        5e-14,
        &[
            ((0.1, 86, 86.0), 7.391_608_284_726_503e154),
            ((0.1, 150, 150.0), 1.766_240_659_114_997_6e306),
            ((0.999_999_880_790_710_4, 150, 150.0), 7.497_483_112_769_64e-191),
            ((-0.011_235_955_056_179_775, 85, 88.0), -1.092_725_758_066_391_4e155),
        ],
    );
}

#[test]
fn test_assoc_legendre_p_large_negative_order() {
    // Regression test: Gamma(v + |m| + 1) overflowed, giving 0, and |P_v^|m|| >= 1e300 skipped DLMF
    // 14.9.3.
    xsref::assert_cases(
        |(x, m, v): (f64, i32, f64)| xsf::assoc_legendre_p(v, m, x),
        1e-13,
        &[
            ((0.1, -100, 100.0), 5.113_950_367_707_648e-189),
            ((0.1, -101, 101.0), 2.518_968_499_928_658e-191),
            ((-0.3, -160, 20.5), 1.137_045_835_246_654e-264),
        ],
    );
}

#[test]
fn test_assoc_legendre_p_diagonal_underflow() {
    // Arb at the exact binary64 inputs.
    let x = 1.0 - 1e-15;
    xsref::assert_cases(
        assoc_legendre_p_and_all,
        3e-14,
        &[((100, 60, -x), [6.314_204_314_769_359e-305; 2])],
    );

    let values = xsf::assoc_legendre_p_all(74, 60, x);
    for (n, expected) in [(73, 0.0), (74, DENORM_MIN)] {
        assert_eq!(xsf::assoc_legendre_p(n, 60, x), expected);
        assert_eq!(values[(n as usize, 60)], expected);
    }

    // The cancelled last step rounds to negative zero.
    xsref::assert_cases(assoc_legendre_p, 0.0, &[((161, -153, 0.0863), -0.0)]);

    xsref::assert_cases(
        assoc_legendre_p_and_all,
        3e-13,
        &[
            ((2143, 340, 1.0 - 1e-7), [1.079_206_871_310_483_3e308; 2]),
            ((2160, 1990, 1.0 - 2.34e-7), [1.776_512_992_595_543e308; 2]),
        ],
    );
}

#[test]
fn test_assoc_legendre_p_complex_diagonal_underflow() {
    // Arb type 2 at the exact binary64 inputs.
    let z = c64(1.0, 1e-15);
    let expected = c64(-1.013_272_645_025_414_8e-287, 1.013_272_645_025_263_7e-287);
    let values = xsf::assoc_legendre_p_all(101, 60, z);
    let actual = [xsf::assoc_legendre_p(101, 57, z), values[(101, 57)]];
    xsref::assert_close(actual, [expected; 2], 3e-14, (101, 57, z));
    for (n, expected) in [(73, -0.0), (74, -DENORM_MIN)] {
        let actual = [xsf::assoc_legendre_p(n, 60, z), values[(n as usize, 60)]];
        xsref::assert_close(actual, [c64(expected, -0.0); 2], 0.0, (n, 60, z));
    }

    let z = c64(-1.0, 1e-218);
    let expected = c64(-2.706_328_34e-315, 2.706_328_34e-315);
    xsref::assert_close(xsf::assoc_legendre_p(200, 3, z), expected, 0.0, (200, 3, z));
    xsref::assert_close(xsf::assoc_legendre_p_all(200, 3, z)[(200, 3)], expected, 0.0, (200, 3, z));
}

#[test]
fn test_assoc_legendre_p_norm_complex_diagonal_underflow() {
    // Arb type 2 with the associated Legendre normalization.
    let z = c64(1.0, 5e-12);
    let expected = c64(-6.532_747_506_559_559e-298, -6.406_911_796_392_223e-307);
    let actual = [
        xsf::assoc_legendre_p_norm(160, 60, z),
        xsf::assoc_legendre_p_norm_all(160, 60, z)[(160, 60)],
    ];
    xsref::assert_close(actual, [expected; 2], 3e-14, (160, 60, z));
}

#[test]
fn test_assoc_legendre_p_overflow() {
    // Arb at the exact binary64 inputs.
    let x = 0.05723;
    let values = xsf::assoc_legendre_p_all(154, 151, x);
    let actual = [xsf::assoc_legendre_p(153, 151, x), values[(153, 151)]];
    xsref::assert_close(actual, [1.391_840_399_815_264_4e308; 2], 3e-13, (153, 151, x));
    xsref::assert_close(xsf::assoc_legendre_p(151, 151, x), f64::NEG_INFINITY, 0.0, (151, 151, x));
    xsref::assert_close(values[(151, 151)], f64::NEG_INFINITY, 0.0, (154, 151, x));
    xsref::assert_close(xsf::assoc_legendre_p(154, 151, x), f64::INFINITY, 0.0, (154, 151, x));
    xsref::assert_close(values[(154, 151)], f64::INFINITY, 0.0, (154, 151, x));

    // The last step cancels before either the previous value or its leading term can overflow.
    xsref::assert_cases(
        assoc_legendre_p,
        3e-13,
        &[
            ((153, 151, 0.057_259_8), 1.559_701_215_522_987_8e305),
            ((152, 150, 0.05745), 2.303_633_366_290_928_4e304),
        ],
    );

    xsref::assert_cases(
        assoc_legendre_p_and_all,
        3e-13,
        &[((387, 120, 0.5), [5.524_443_182_710_142e307; 2])],
    );
}

#[test]
fn test_assoc_legendre_p_complex_overflow() {
    // Arb type 2 at the exact binary64 inputs.
    xsref::assert_cases(
        |(n, m, z)| xsf::assoc_legendre_p(n, m, z),
        1e-13,
        &[
            ((193, 142, c64(6e-310, 0.0)), c64(-4_739_020_723.221_899, 0.0)),
            ((179, 164, c64(1e-66, 0.0)), c64(-8.514_722_917_333_269e289, 0.0)),
            (
                (193, 142, c64(6e-310, 1e-300)),
                c64(-4_739_020_723.221_899, -7.898_367_872_036_522e18),
            ),
            ((152, 151, c64(0.0, 5e-4)), c64(0.0, -1.711_581_599_782_242_6e308)),
            ((400, 390, c64(1e-180, 1e-300)), c64(f64::NEG_INFINITY, f64::INFINITY)),
            ((75_001, 64, c64(1e-100, 0.0)), c64(2.207_742_065_196_235_6e214, 0.0)),
        ],
    );

    let z = c64(0.05723, 1e-5);
    let expected = c64(1.391_840_715_593_478_6e308, -4.665_362_588_904_255e307);
    let actual =
        [xsf::assoc_legendre_p(153, 151, z), xsf::assoc_legendre_p_all(153, 151, z)[(153, 151)]];
    xsref::assert_close(actual, [expected; 2], 3e-13, (153, 151, z));

    // Subnormal imaginary part stays normal in the rescaled recurrence (checked componentwise).
    let z = c64(1e-310, DENORM_MIN);
    let actual = xsf::assoc_legendre_p(152, 151, z);
    let expected = c64(-34.230_985_879_769_335, -1.691_235_414_647_087_8e-12);
    xsref::assert_close([actual.re, actual.im], [expected.re, expected.im], 1e-14, (152, 151, z));

    // Im(1 - z^2) underflows, so the subnormal imaginary part keeps only its leading bits.
    let z = c64(1e-314, 1e-314);
    let actual = xsf::assoc_legendre_p(150, 148, z).im;
    xsref::assert_close(actual, 4.68e-322, 0.25, (150, 148, z));
}

#[test]
fn test_assoc_legendre_p_complex_diagonal() {
    let value = xsf::assoc_legendre_p(1, 1, c64(f64::INFINITY, f64::NAN));
    assert!(value.re.is_nan());
    assert!(value.im.is_infinite());

    let x = f64::from(1 << 27);
    assert_eq!(xsf::assoc_legendre_p(2, 2, c64(x, x)).re, 3.0);
}

#[test]
fn test_assoc_legendre_p_near_roots() {
    // Arb at the exact binary64 inputs, where the last degree step cancels
    let expected = -1.481_184_002_178_101_2e-5;
    xsref::assert_close(xsf::legendre_p(12, 0.7699), expected, 1e-15, (12, 0.7699));
    xsref::assert_cases(
        assoc_legendre_p,
        1e-15,
        &[
            ((11, 2, 0.5271), 1.036_416_110_628_803_7e-3),
            ((12, -3, 0.7048), -5.293_188_317_061_332e-9),
        ],
    );
    // fractional degrees, from the degree recurrence and each series
    xsref::assert_cases(
        assoc_legendre_p_real_degree,
        1e-15,
        &[
            ((3.25, 0, -0.6636), -6.114_307_715_356_771e-5),
            ((1.5, 0, 0.3723), -5.500_111_442_274_877e-5),
            ((19.5, 0, -0.999), -8.948_291_133_577_088e-4),
            ((2.51, 1, 0.274), 1.183_302_752_804_488_8e-5),
            ((8.23, -2, 0.563), -2.718_317_095_487_612_4e-8),
        ],
    );
    // 1.27e-331, where the recurrence in order is unstable
    xsref::assert_cases(assoc_legendre_p_real_degree, 0.0, &[((80.5, -80, 0.99999), 0.0)]);
    // next to an integer degree
    xsref::assert_cases(
        assoc_legendre_p_real_degree,
        1e-14,
        &[((12.9999, 0, -0.7), 0.222_993_117_344_213_23)],
    );
    // from the endpoint series in double-double
    xsref::assert_cases(
        assoc_legendre_p_real_degree,
        1e-14,
        &[((3.4, 0, -0.9), -0.567_129_492_997_242_1), ((8.9, 6, -0.9), -240_436.827_679_683_08)],
    );
    xsref::assert_cases(
        assoc_legendre_p_norm,
        1e-15,
        &[
            ((7, 1, 0.5917), -1.492_404_838_159_055e-6),
            ((11, -2, 0.5271), 2.683_023_235_125_780_8e-5),
        ],
    );
}

#[test]
fn test_assoc_legendre_p_next_to_integer_degree() {
    // Arb at the exact binary64 inputs
    xsref::assert_cases(
        assoc_legendre_p_real_degree,
        1e-14,
        &[
            ((2.000_000_1, 3, 0.5), -2.549_964_175_717_044_3e-7),
            ((1.000_000_1, 1, -0.9), -0.435_889_415_061_183_6),
            ((3.000_000_1, 5, -0.6), 1.413_120_052_534_412_3e-4),
            ((0.999_999_999_999_999_9, -3, 0.5), 0.028_065_638_085_606_81),
            ((-1e-10, 0, -0.5), 1.000_000_000_138_629_3),
            ((-1e-15, 2, -0.5), 3e-15),
            ((-1e-15, -2, 0.4), 0.214_285_714_285_714_3),
        ],
    );
}

// assoc_legendre_p_all

#[test]
fn test_assoc_legendre_p_all_f64() {
    assert_eq!(
        degree_one_grid(&xsf::assoc_legendre_p_all(1, 1, 0.0)),
        [[1.0, 0.0, 0.0], [0.0, -1.0, 0.5]],
    );
}

#[test]
fn test_assoc_legendre_p_all_c64() {
    assert_eq!(
        degree_one_grid(&xsf::assoc_legendre_p_all(1, 1, I)),
        [
            [c64(1.0, 0.0), c64(0.0, 0.0), c64(0.0, 0.0)],
            [c64(0.0, 1.0), c64(-consts::SQRT_2, 0.0), c64(consts::FRAC_1_SQRT_2, 0.0)],
        ]
    );
}

#[test]
fn test_legendre_table_get() {
    let table = xsf::assoc_legendre_p_all(1, 3, 0.0);
    assert_eq!(table.shape(), (2, 7));
    assert_eq!(table.get(1, -1), Some(&0.5));
    assert_eq!(table.get(1, 1), Some(&-1.0));
    assert_eq!(table.get(0, -3), Some(&0.0));
    for (degree, order) in [(2, 0), (0, 4), (0, -4), (0, isize::MIN), (usize::MAX, 0)] {
        assert_eq!(table.get(degree, order), None);
    }
}

#[test]
#[should_panic(expected = "degree or order out of bounds")]
fn test_legendre_table_index_out_of_bounds() {
    let table = xsf::assoc_legendre_p_all(1, 0, 0.0);
    let _ = table[(0, 1)];
}

#[test]
fn test_legendre_table_flat_conversions() {
    let table = xsf::assoc_legendre_p_all(1, 1, 0.25);
    let grid = degree_one_grid(&table);
    let expected = grid.as_flattened();
    let slice = table.as_ref();
    assert_eq!(slice, expected);

    let ptr = slice.as_ptr();
    let values = Vec::from(table);
    assert_eq!(values, expected);
    assert_eq!(values.as_ptr(), ptr);
}

#[cfg(feature = "ndarray")]
#[test]
fn test_legendre_table_ndarray_conversion() {
    let table = xsf::assoc_legendre_p_all(2, 2, 0.25_f64);
    let owned = table.clone();
    let ptr = owned.as_ref().as_ptr();
    let array = ndarray::Array2::from(owned);

    assert_eq!(array.dim(), table.shape());
    assert_eq!(array.as_ptr(), ptr);
    for ((n, column), value) in array.indexed_iter() {
        let m = [0, 1, 2, -2, -1][column];
        assert_eq!(value.to_bits(), table[(n, m)].to_bits());
    }
}

// assoc_legendre_p_norm

#[test]
fn test_assoc_legendre_p_norm_small_diagonal() {
    // Arb references at the exact binary64 arguments.
    xsref::assert_cases(
        assoc_legendre_p_norm,
        4e-13,
        &[
            ((2100, 790, 0.925), 3.345_564_164_239_196),
            ((2000, 750, 0.925), 2.961_386_133_824_163_4),
            ((600, 475, 0.98), -3.169_217_138_093_830_4e-251),
        ],
    );
    let table = xsf::assoc_legendre_p_norm_all(600, 475, 0.98);
    let value = xsf::assoc_legendre_p_norm(600, 475, 0.98);
    assert_eq!(table[(600, 475)], value);
    assert_eq!(table[(600, -475)], -value);
}

#[test]
fn test_assoc_legendre_p_norm_f64() {
    let indices = [(0, 0), (1, 0), (0, 1), (1, 1)];
    xsref::assert_close_atol(
        indices.map(|(n, m)| xsf::assoc_legendre_p_norm(n, m, 0.0)),
        [
            consts::FRAC_1_SQRT_2,
            0.0,
            0.0,
            -0.866_025_403_784_438_6_f64, // -sqrt(3) / 2
        ],
        0.0,
        f64::EPSILON,
        (indices, 0.0),
    );
}

#[test]
fn test_assoc_legendre_p_norm_c64() {
    let indices = [(0, 0), (1, 0), (0, 1), (1, 1)];
    xsref::assert_close_atol(
        indices.map(|(n, m)| xsf::assoc_legendre_p_norm(n, m, I)),
        [
            c64(consts::FRAC_1_SQRT_2, 0.0),
            c64(0.0, 1.224_744_871_391_589),
            c64(0.0, 0.0),
            c64(-1.224_744_871_391_589_2, 0.0),
        ],
        0.0,
        f64::EPSILON,
        (indices, I),
    );
}

// legendre_q_all

#[test]
fn test_legendre_q_all_f64() {
    let (qn, qd) = xsf::legendre_q_all(4, 0.5);

    assert_eq!(qn.len(), 5);
    assert_eq!(qd.len(), 5);

    let expected = [LN_3 * 0.5, LN_3 * 0.25 - 1.0];
    xsref::assert_close([qn[0], qn[1]], expected, f64::EPSILON, (4, 0.5));
    let expected = [4.0 / 3.0, 2.0 / 3.0 + 0.5 * LN_3];
    xsref::assert_close([qd[0], qd[1]], expected, f64::EPSILON, (4, 0.5));

    // Arb at the exact binary64 input
    let (qn, qd) = xsf::legendre_q_all(1, 0.999_999_9);
    let expected = [7.405_620_550_460_171_5, 5_000_008.158_253_157_5];
    xsref::assert_close([qn[1], qd[1]], expected, 2e-15, (1, 0.999_999_9));
}

#[test]
fn test_legendre_q_all_real_near_exterior() {
    // Arb at the exact binary64 inputs.
    let (q, d) = xsf::legendre_q_all(30, 1.02);
    let expected = [0.001_124_872_278_150_315_5, -0.184_400_226_710_556_1];
    xsref::assert_close([q[30], d[30]], expected, 8e-15, (30, 1.02));

    let (_, d) = xsf::legendre_q_all(20, 1.001);
    let expected = [-499.750_124_937_586_3, -318.744_061_148_147_26];
    xsref::assert_close([d[0], d[20]], expected, 8e-15, (20, 1.001));
}

#[test]
fn test_legendre_q_all_c64() {
    let (qn, qd) = xsf::legendre_q_all(4, c64(0.0, 1.0));

    assert_eq!(qn.len(), 5);
    assert_eq!(qd.len(), 5);

    assert_eq!(qn[..2], [c64(0.0, consts::FRAC_PI_4), c64(-1.0 - consts::FRAC_PI_4, 0.0),]);

    // Arb at the exact binary64 inputs, near z = ±1
    let q1 = |z| {
        let (q, d) = xsf::legendre_q_all(1, z);
        [q[1], d[1]]
    };
    xsref::assert_cases(
        q1,
        2e-15,
        &[
            (
                c64(-1.0002, 0.0),
                [c64(3.606_141_227_525_010_4, 0.0), c64(2_495.644_754_819_287, 0.0)],
            ),
            (
                c64(0.999_999_9, 0.0),
                [c64(7.405_620_550_460_171_5, 0.0), c64(5_000_008.158_253_157_5, 0.0)],
            ),
            (
                c64(0.999_999_9, 1e-8),
                [
                    c64(7.403_132_967_494_688, 0.049_834_407_819_543_57),
                    c64(4_950_503.205_192_869_5, 495_049.555_300_809_6),
                ],
            ),
        ],
    );
}

#[test]
fn test_legendre_q_all_c64_pole_at_one() {
    for sign in [-1.0, 1.0] {
        let z = c64(1.0, sign * 0.25);
        let (q, d) = xsf::legendre_q_all(0, z);
        // Q_0(z) = log(1 - 8i) / 2 on the upper side and Q_0'(z) = 1 / (1 - z^2).
        let expected = c64(65.0_f64.ln() / 4.0, -sign * 8.0_f64.atan() / 2.0);
        let expected_derivative = c64(16.0 / 65.0, sign * (128.0 / 65.0));
        xsref::assert_close([q[0], d[0]], [expected, expected_derivative], 1e-15, z);

        let z = c64(1.0, sign * DENORM_MIN);
        let (q, _) = xsf::legendre_q_all(0, z);
        let expected = c64(1075.0 * consts::LN_2 / 2.0, -sign * consts::FRAC_PI_4);
        xsref::assert_close(q[0], expected, f64::EPSILON, z);

        let (q, d) = xsf::legendre_q_all(0, c64(1.0, sign * 0.0));
        xsref::assert_close([q[0], d[0]], [c64(1e300, 0.0); 2], 0.0, c64(1.0, sign * 0.0));
    }

    // The backward recurrence needs a positive start degree at z = 1 + 0.4i.
    let z = c64(1.0, 0.4);
    let (_, d) = xsf::legendre_q_all(1, z);
    let expected = [0.240_384_615_384_615_4, 1.201_923_076_923_076_9];
    xsref::assert_close([d[0].re, d[0].im], expected, 1e-15, z);
}

#[test]
fn test_legendre_q_c64_degree_zero_derivative_near_poles() {
    let overflow_ordinate = f64::from_bits(1 << 49);
    let first_finite = f64::from_bits(0x7fef_ffff_ffff_fff0);
    for x in [-1.0, 1.0] {
        for side in [-1.0, 1.0] {
            for (y, magnitude) in [
                (DENORM_MIN, f64::INFINITY),
                (overflow_ordinate.next_down(), f64::INFINITY),
                (overflow_ordinate, f64::INFINITY),
                (overflow_ordinate.next_up(), first_finite),
                (1e-10, 5e9),
            ] {
                let z = c64(x, side * y);
                let (_, qd) = xsf::legendre_q_all(0, z);
                let (_, qmd) = xsf::assoc_legendre_q_all(0, 0, z);
                let expected = c64(0.25, x * side * magnitude);
                xsref::assert_close([qd[0], qmd[(0, 0)]], [expected; 2], 0.0, z);
            }
        }
    }
}

#[test]
fn test_legendre_q_all_backward_seeds() {
    // mpmath legenq with type=3, reflected by Q_k(-x) = (-1)^(k+1) Q_k(x).
    let (negative, _) = xsf::legendre_q_all(100, -1.02101);
    let (positive, _) = xsf::legendre_q_all(200, 1.02101);
    let expected = [-2.283_177_075_289_996_7, 2.283_177_075_289_996_7, -3.205_778_187_395_51e-10];
    let actual = [negative[0], positive[0], negative[100]];
    xsref::assert_close(actual, expected, 1e-13, (-1.02101, 1.02101));
    xsref::assert_close(xsf::legendre_q_all(3000, 1.2).0[3000], 0.0, 0.0, (3000, 1.2));
}

#[test]
fn test_legendre_q_all_c64_q0_subnormal_near_pole() {
    // At y = minsub, the real magnitude rounds to log(2 / y) / 2.
    let re = 1075.0 * consts::LN_2 / 2.0;
    for lip in [-1.0, 1.0] {
        let y = lip * DENORM_MIN;
        let im = -lip * consts::FRAC_PI_4;
        let (q, _) = xsf::legendre_q_all(0, c64(-1.0, y));
        xsref::assert_close(q[0], c64(-re, im), f64::EPSILON, c64(-1.0, y));
        for sign in [-1.0, 1.0] {
            let (q, _) = xsf::assoc_legendre_q_all(0, 0, c64(sign, y));
            xsref::assert_close(q[(0, 0)], c64(sign * re, im), f64::EPSILON, c64(sign, y));
        }
    }
}

#[test]
fn test_legendre_q_all_f64_reflection() {
    // Q_n(-x) = (-1)^(n+1) Q_n(x) and Q_n'(-x) = (-1)^n Q_n'(x), see DLMF 14.24.2
    for x in [1.5, 951.41] {
        let (qn, qd) = xsf::legendre_q_all(30, x);
        let (qn_neg, qd_neg) = xsf::legendre_q_all(30, -x);
        for n in 0..=30 {
            let sign = if n % 2 == 0 { -1.0 } else { 1.0 };
            assert_eq!(qn_neg[n], sign * qn[n], "n = {n}, x = -{x}");
            assert_eq!(qd_neg[n], -sign * qd[n], "n = {n}, x = -{x}");
        }
    }
}

#[test]
fn test_legendre_q_all_n0() {
    let q0 = |x| {
        let (q, d) = xsf::legendre_q_all(0, x);
        assert_eq!((q.len(), d.len()), (1, 1));
        [q[0], d[0]]
    };
    let (qn, qd) = xsf::legendre_q_all(1, 1.5);
    assert!(qn[0].is_finite() && qd[0].is_finite());
    xsref::assert_close(q0(1.5), [qn[0], qd[0]], 5e-16, 1.5);

    let z = c64(1.5, 0.0);
    let (qn, qd) = xsf::legendre_q_all(1, z);
    let (q, d) = xsf::legendre_q_all(0, z);
    assert_eq!((q.len(), d.len()), (1, 1));
    assert!(qn[0].is_finite() && qd[0].is_finite());
    xsref::assert_close([q[0], d[0]], [qn[0], qd[0]], 5e-16, z);

    // mpmath legenq with type=2 for x = 0.5 and type=3 for the exterior cases.
    xsref::assert_cases(
        q0,
        5e-16,
        &[
            (0.5, [0.549_306_144_334_054_9, 1.333_333_333_333_333_3]),
            (3.0, [0.346_573_590_279_972_64, -0.125]),
        ],
    );

    let z = c64(2.0, 1.0);
    let (q, d) = xsf::legendre_q_all(0, z);
    assert_eq!((q.len(), d.len()), (1, 1));
    let expected = [c64(0.402_359_478_108_525_07, -0.231_823_804_500_403_05), c64(-0.1, 0.2)];
    xsref::assert_close([q[0], d[0]], expected, 5e-16, z);

    let (_, d) = xsf::legendre_q_all(0, I);
    xsref::assert_close(d[0].im, -0.0, 0.0, I);
    xsref::assert_nan(|z| xsf::legendre_q_all(0, z).1[0], &[c64(f64::INFINITY, f64::NAN)]);
}

// assoc_legendre_q_all

#[test]
fn test_assoc_legendre_q_all_rectangular() {
    let (q, dq) = xsf::assoc_legendre_q_all(1, 2, 0.0);
    let (cq, cdq) = xsf::assoc_legendre_q_all(1, 2, c64(0.0, 0.0));
    for (real, complex, expected) in [
        (q, cq, [[0.0, -1.0, 0.0], [-1.0, 0.0, 2.0]]),
        (dq, cdq, [[1.0, 0.0, 2.0], [0.0, -2.0, 0.0]]),
    ] {
        assert_eq!(real.shape(), (2, 3));
        assert_eq!(complex.shape(), real.shape());
        for (degree, row) in expected.into_iter().enumerate() {
            assert_eq!([0, 1, 2].map(|m| real[(degree, m)]), row);
            assert_eq!([0, 1, 2].map(|m| complex[(degree, m)]), row.map(|x| c64(x, 0.0)));
        }
        assert_eq!(real.get(0, -1), None);
        assert_eq!(real.get(0, 3), None);
        assert_eq!(real.as_ref(), expected.as_flattened());
    }
}

#[test]
fn test_assoc_legendre_q_all_real_below_minus_one() {
    // Regression test: the backward recurrence depth took log(x - 1) of a negative number
    for x in [-1.05, -1.00012] {
        // Q_1^2(x) for abs(x) > 1
        let d = (x - 1.0) * (x + 1.0);
        let expected = 2.0 / d;
        // its derivative, odd in x
        let expected_d = -4.0 * x / (d * d);
        let [q, dq] = assoc_legendre_q_real((1, 2, x));
        xsref::assert_close([q, dq], [expected, expected_d], 1e-11, (1, 2, x));
    }
}

#[test]
#[should_panic(expected = "degree or order out of bounds")]
fn test_assoc_legendre_q_all_negative_order() {
    let (q, _) = xsf::assoc_legendre_q_all(1, 2, 0.0);
    let _ = q[(0, -1)];
}

#[test]
fn test_assoc_legendre_q_all_zero_bounds() {
    type Tables<T> = (xsf::LegendreTable<T>, xsf::LegendreTable<T>);
    fn check<T: PartialEq>(q_all: impl Fn(usize, usize) -> Tables<T>) {
        let (qm, qd) = q_all(1, 1);
        for (n, m) in [(0, 0), (0, 1), (1, 0)] {
            let (q, dq) = q_all(n, m);
            for (table, full) in [(q, &qm), (dq, &qd)] {
                assert_eq!(table.shape(), (n + 1, m + 1));
                let full_rows = full.as_ref().chunks_exact(full.shape().1);
                let expected = full_rows.take(n + 1).flat_map(|row| &row[..=m]);
                assert!(table.as_ref().iter().eq(expected), "n = {n}, m = {m}");
            }
        }
    }
    check(|n, m| xsf::assoc_legendre_q_all(n, m, 1.5));
    check(|n, m| xsf::assoc_legendre_q_all(n, m, 0.5));
    check(|n, m| xsf::assoc_legendre_q_all(n, m, c64(1.5, 0.0)));
    check(|n, m| xsf::assoc_legendre_q_all(n, m, c64(0.3, 0.4)));
}

#[test]
fn test_assoc_legendre_q_all_q0_tiny_and_large_x() {
    // mpmath: legenq(0, 0, x, type=2), and type=3 for |x| > 1
    let q0 = |x| xsf::legendre_q_all(1, x).0[0];
    xsref::assert_cases(q0, 5e-16, &[(1e-10, 1e-10), (-1e-6, -1.000_000_000_000_333_3e-6)]);
    let (qm, _) = xsf::assoc_legendre_q_all(1, 1, 1e6);
    xsref::assert_close(qm[(0, 0)], 1.000_000_000_000_333_3e-6, 5e-16, 1e6);
}

#[test]
fn test_legendre_q_all_extreme_complex() {
    for sx in [-1.0, 1.0] {
        for sy in [-1.0, 1.0] {
            // Arb at exact binary64 arguments.
            let z = c64(sx * 1e160, sy * 1e159);
            let q1 = c64(f64::from_bits(0x28f), -sx * sy * f64::from_bits(0x84));
            let dq0 = c64(-f64::from_bits(0x7ac), sx * sy * f64::from_bits(0x18d));
            let (q, dq) = xsf::legendre_q_all(1, z);
            xsref::assert_close((q[1], dq[0]), (q1, dq0), 0.0, z);
            let (q, dq) = xsf::assoc_legendre_q_all(1, 0, z);
            xsref::assert_close((q[(1, 0)], dq[(0, 0)]), (q1, dq0), 0.0, z);

            let z = c64(sx * 1e160, sy * 0.0);
            let (q, dq) = xsf::legendre_q_all(1, z);
            let expected = [
                c64(f64::from_bits(0x2a3), -sx * sy * 0.0),
                c64(f64::from_bits(0x8000_0000_0000_07e8), sx * sy * 0.0),
            ];
            xsref::assert_close([q[1], dq[0]], expected, 0.0, z);

            let z = c64(sx * 2.0_f64.powi(511), sy * 0.0);
            let (q, dq) = xsf::assoc_legendre_q_all(1, 0, z);
            let expected = [
                c64(f64::from_bits(0x0005_5555_5555_5555), -sx * sy * 0.0),
                c64(-f64::MIN_POSITIVE, sx * sy * 0.0),
            ];
            xsref::assert_close([q[(1, 0)], dq[(0, 0)]], expected, 0.0, z);

            let z = c64(sx * 0.0, sy * 1e160);
            let (q, dq) = xsf::legendre_q_all(1, z);
            let (qm, dqm) = xsf::assoc_legendre_q_all(1, 0, z);
            let expected = [
                c64(sy * 0.0, -sy * 1e-160),
                c64(1e-320, sx * sy * 0.0),
                c64(-f64::from_bits(0x2a3), -sx * sy * 0.0),
            ];
            xsref::assert_close([q[0], dq[0], q[1]], expected, 0.0, z);
            xsref::assert_close([qm[(0, 0)], dqm[(0, 0)], qm[(1, 0)]], expected, 0.0, z);
        }
    }

    // The small imaginary-coordinate correction rounds the derivative down to max subnormal.
    let z = c64(2.0_f64.powi(511), 5.048_054_719_547_867e145);
    let (_, dq) = xsf::legendre_q_all(0, z);
    xsref::assert_close(dq[0].re, f64::from_bits(0x800f_ffff_ffff_ffff), 0.0, z);

    let z = c64(2.0_f64.powi(537), 2.0_f64.powi(537));
    let (q, dq) = xsf::legendre_q_all(1, z);
    // Here the leading imaginary derivative is the half-minsub midpoint.
    xsref::assert_close([dq[0], q[1]], [c64(0.0, 0.0), c64(-0.0, -0.0)], 0.0, z);

    // Arb: the real part cancels to about 2^-51 of the imaginary one.
    let x = 1.25 * 2.0_f64.powi(479);
    // Two ulps above x.
    let (_, dq) = xsf::legendre_q_all(0, c64(x, x.next_up().next_up()));
    assert_eq!(dq[0].re, 4.666_318_092_516_091e-305);
}

#[test]
fn test_legendre_q_all_extreme_degree_two() {
    let check = |z: num_complex::Complex64, expected: [f64; 4], order_one: [f64; 4]| {
        let (q, d) = xsf::legendre_q_all(2, z);
        xsref::assert_close(parts([q[2], d[2]]), expected, 0.0, z);
        let m = 73_isize;
        let (q, d) = xsf::assoc_legendre_q_all(2, m.unsigned_abs(), z);
        for order in 0..=m {
            let (q, d) = (q[(2, order)], d[(2, order)]);
            let expected = if order % 2 == 0 { expected } else { order_one };
            xsref::assert_close(parts([q, d]), expected, 0.0, (z, order));
        }
    };
    let scale = 2.0_f64.powi(479);
    for sx in [-1.0, 1.0] {
        for sy in [-1.0, 1.0] {
            // Arb at the exact binary64 arguments. The last pair has x^2 - 2xy - y^2 = -1
            // before scaling, so the order-zero derivative's real projection is positive.
            for (x, y, q_re, q_im, d_re, d_im) in [
                (1.0, 0.1, 0.0, -0.0, -0.0, 0.0),
                (1.0, 1.0, -0.0, -0.0, 0.0, -0.0),
                (4_217_293_152_016_490.0, 1_746_860_020_068_409.0, 0.0, -0.0, 0.0, 0.0),
            ] {
                check(
                    c64(sx * x * scale, sy * y * scale),
                    [sx * q_re, sy * q_im, d_re, sx * sy * d_im],
                    [-q_re, -sx * sy * q_im, -sx * d_re, -sy * d_im],
                );
            }
            check(
                c64(sx * 0.0, sy * scale),
                [0.0, sy * 0.0, -0.0, 0.0],
                [0.0, -sx * sy * 0.0, sx * 0.0, 0.0],
            );
        }
    }
}

#[test]
fn test_assoc_legendre_q_all_extreme_order_one() {
    for sx in [-1.0, 1.0] {
        for sy in [-1.0, 1.0] {
            // Arb at the exact binary64 arguments.
            let (q, dq) = xsf::assoc_legendre_q_all(0, 1, c64(sx * 1e160, sy * 1e159));
            let value = c64(-9.900_990_099_009_902e-161, sx * sy * 9.900_990_099_009_9e-162);
            let slope = c64(sx * f64::from_bits(0x7ac), -sy * f64::from_bits(0x18d));
            assert_eq!((q[(0, 1)], dq[(0, 1)]), (value, slope));

            let z = c64(sx * 0.0, sy * 1e160);
            let (q, dq) = xsf::assoc_legendre_q_all(0, 1, z);
            let expected = [c64(0.0, sx * sy * 1e-160), c64(-sx * f64::from_bits(0x7e8), 0.0)];
            xsref::assert_close([q[(0, 1)], dq[(0, 1)]], expected, 0.0, z);
        }
    }

    let projection = |z: Complex64| {
        let q = xsf::assoc_legendre_q_all(0, 1, z).0[(0, 1)];
        if z.re < z.im { q.re } else { q.im }
    };
    // Round tiny projections, including ties where the first tail correction matters.
    xsref::assert_cases(
        projection,
        0.0,
        &[
            (c64(1.207_381_461_363_012_6e208, 2.0_f64.powi(308)), DENORM_MIN),
            (c64(3.375, 3.0 * 2.0_f64.powi(536)), -DENORM_MIN),
            (
                c64(1.0 - f64::EPSILON / 2.0, 2.0_f64.powi(511)),
                f64::from_bits(0x800f_ffff_ffff_ffff),
            ),
        ],
    );
    let (q, _) = xsf::assoc_legendre_q_all(0, 1, c64(3.0 * 2.0_f64.powi(536), 1.125));
    assert_near_subnormal(q[(0, 1)].im, DENORM_MIN);
}

#[test]
fn test_legendre_q_extreme_derivative_subnormal_midpoint() {
    // Arb at the exact binary64 inputs: the imaginary magnitude is just below
    // the leading value of 3.5 times the smallest subnormal.
    let a = 5991.0_f64;
    let major = a * 2.0_f64.powi(467);
    let minor = 7.0 * a.powi(3) * 2.0_f64.powi(325);
    for (x, y) in [(major, minor), (minor, major)] {
        for (sx, sy) in [(1.0, 1.0), (-1.0, 1.0), (1.0, -1.0), (-1.0, -1.0)] {
            let z = c64(sx * x, sy * y);
            let (_, derivative) = xsf::legendre_q_all(0, z);
            let (_, associated_derivative) = xsf::assoc_legendre_q_all(0, 1, z);
            let magnitude = f64::from_bits(3);
            assert_near_subnormal(derivative[0].im, sx * sy * magnitude);
            assert_near_subnormal(associated_derivative[(0, 1)].im, -sy * magnitude);
        }
    }
}

#[test]
fn test_assoc_legendre_q_all_extreme_order_two() {
    for sx in [-1.0, 1.0] {
        for sy in [-1.0, 1.0] {
            // Exact rational order-two values and derivatives at binary64 inputs.
            let z = c64(sx * 1e160, sy * 1e159);
            let (q, dq) = xsf::assoc_legendre_q_all(1, 2, z);
            let value = c64(sx * 1.980_198_019_801_980_3e-160, -sy * 1.980_198_019_801_98e-161);
            let slope = c64(-f64::from_bits(0xf59), sx * sy * f64::from_bits(0x31a));
            xsref::assert_close(
                [q[(0, 2)], dq[(0, 2)], q[(1, 2)], dq[(1, 2)]],
                [value, slope, -slope, c64(-sx * 0.0, sy * 0.0)],
                0.0,
                z,
            );

            let z = c64(sx * 0.0, sy * 1e160);
            let (q, dq) = xsf::assoc_legendre_q_all(1, 2, z);
            xsref::assert_close(
                [q[(0, 2)], dq[(0, 2)], q[(1, 2)], dq[(1, 2)]],
                [
                    c64(sx * 0.0, -sy * 2e-160),
                    c64(f64::from_bits(0xfd0), 0.0),
                    c64(-f64::from_bits(0xfd0), 0.0),
                    c64(0.0, -sy * 0.0),
                ],
                0.0,
                z,
            );
        }
    }

    // The omitted terms resolve the half-minsubnormal derivative in opposite directions.
    let x = 2.0_f64.powi(538);
    let (_, dq) = xsf::assoc_legendre_q_all(0, 2, c64(x, 0.5));
    xsref::assert_close(dq[(0, 2)].re, -DENORM_MIN, 0.0, c64(x, 0.5));
    let (q, dq) = xsf::assoc_legendre_q_all(0, 2, c64(x, 1.0));
    assert_near_subnormal(dq[(0, 2)].re, -0.0);
    xsref::assert_close(q[(0, 2)].im, -DENORM_MIN, 0.0, c64(x, 1.0));

    // The real Q_1^2 midpoint changes direction at 1/sqrt(3).
    let cases = [(0.577_350_269_189_625_7, DENORM_MIN), (0.577_350_269_189_625_8, 0.0)];
    for (y, expected) in cases {
        let (q, _) = xsf::assoc_legendre_q_all(1, 2, c64(x, y));
        assert_near_subnormal(q[(1, 2)].re, expected);
    }

    // The leading imaginary derivative at this input is 3.5 minsubnormals.
    let a = 5991.0_f64;
    let (_, dq) = xsf::assoc_legendre_q_all(
        0,
        2,
        c64(a * 2.0_f64.powi(467), 7.0 * a.powi(3) * 2.0_f64.powi(324)),
    );
    assert_near_subnormal(dq[(0, 2)].im, f64::from_bits(3));
}

#[test]
fn test_assoc_legendre_q_all_extreme_degree_one_order_one() {
    for sx in [-1.0, 1.0] {
        for sy in [-1.0, 1.0] {
            // Arb at the exact binary64 arguments and at both imaginary-axis lips.
            let z = c64(sx * 1e160, sy * 1e159);
            let (q, dq) = xsf::assoc_legendre_q_all(1, 1, z);
            let value = c64(-sx * f64::from_bits(0x51e), sy * f64::from_bits(0x109));
            let slope = c64(0.0, -sx * sy * 0.0);
            xsref::assert_close([q[(1, 1)], dq[(1, 1)]], [value, slope], 0.0, z);

            let z = c64(sx * 0.0, sy * 1e160);
            let (q, dq) = xsf::assoc_legendre_q_all(1, 1, z);
            let value = c64(sx * f64::from_bits(0x545), sy * 0.0);
            let slope = c64(0.0, sx * sy * 0.0);
            xsref::assert_close([q[(1, 1)], dq[(1, 1)]], [value, slope], 0.0, z);
        }
    }

    // The axis approximation is a 3.5-minsubnormal imaginary projection.
    let a = 5991.0_f64;
    let z = c64(a * 2.0_f64.powi(467), 21.0 * a.powi(3) * 2.0_f64.powi(324));
    let (q, _) = xsf::assoc_legendre_q_all(1, 1, z);
    assert_near_subnormal(q[(1, 1)].im, f64::from_bits(3));
}

// Arb at the exact binary64 inputs, with `Q_n^m(z) = sqrt(z^2 - 1)^m d^m Q_n(z) / dz^m`.

#[test]
fn test_assoc_legendre_q_all_extreme_imaginary_axis() {
    let z = c64(0.0, 1e155);
    let (q, _) = xsf::assoc_legendre_q_all(1, 74, z);
    xsref::assert_close(
        [q[(0, 3)].im, q[(0, 40)].im, q[(1, 3)].re, q[(1, 40)].re, q[(1, 74)].re],
        [
            6e-155,
            -8.159_152_832_478_977e-108,
            8e-310,
            -1.115_084_220_438_793_6e-261,
            -8.269_713_603_798_466e-202,
        ],
        1e-15,
        z,
    );

    // The real part is about 1e-355 relative to the imaginary one.
    let z = c64(1e-200, 1e155);
    let (q, _) = xsf::assoc_legendre_q_all(0, 170, z);
    let expected = [-8.094_298_525_273_46e-310, 7.257_415_615_307_999e-204];
    xsref::assert_close([q[(0, 121)].re, q[(0, 170)].re], expected, 1e-15, z);
}

#[test]
fn test_assoc_legendre_q_all_extreme_dispatch_boundary_and_diagonal() {
    // The next order need not underflow at the dispatch boundary (6.69 least subnormals).
    let x = 2.0_f64.powi(479);
    let (q, _) = xsf::assoc_legendre_q_all(2, 74, c64(x, 1.0));
    xsref::assert_close(q[(2, 74)].re, f64::from_bits(7), 0.0, c64(x, 1.0));

    // On the diagonal the leading real parts vanish, and the next terms in 1/z^2 give them.
    let (q, dq) = xsf::assoc_legendre_q_all(1, 200, c64(x, x));
    xsref::assert_close(q[(1, 200)].re, -8.903_420_595_702_894e-198, 0.0, c64(x, x));
    xsref::assert_close(dq[(0, 180)].re, 1.370_823_570_613_042_2e-244, 0.0, c64(x, x));
}

#[test]
fn test_assoc_legendre_q_all_extreme_double_double_resolution() {
    // Re z^-4 is 7e-32 of its modulus, near the double-double resolution.
    let x = 2.0_f64.powi(479);
    let z = c64(4_217_293_152_016_490.0 * x, 1_746_860_020_068_409.0 * x);
    let (q, dq) = xsf::assoc_legendre_q_all(3, 333, z);
    xsref::assert_close(
        [dq[(2, 200)].re, dq[(2, 333)].re, q[(3, 200)].re],
        [1.686_547_975_285_891e-292, -6.090_345_402_686_098e30, -1.630_329_709_443_028e-291],
        1e-15,
        z,
    );
}

#[test]
fn test_assoc_legendre_q_all_extreme_pell_point() {
    // x^2 - 3y^2 = 1 before scaling, so Re z^-3 cancels to about 2^-105.
    let x = 2.0_f64.powi(479);
    let z = c64(5_170_128_475_599_457.0 * x, 2_984_975_067_132_296.0 * x);
    let (q, dq) = xsf::assoc_legendre_q_all(2, 200, z);
    xsref::assert_close(
        [q[(2, 200)].re, q[(2, 200)].im, dq[(1, 200)].re, dq[(1, 200)].im],
        [
            6.410_887_451_325_874e-134,
            -2.638_328_859_165_686_3e-102,
            -3.173_706_659_072_214_6e-135,
            1.306_103_395_626_577_4e-103,
        ],
        1e-15,
        z,
    );

    // The same point at scale 2^427.
    let x = 2.0_f64.powi(427);
    let z = c64(5_170_128_475_599_457.0 * x, 2_984_975_067_132_296.0 * x);
    let (_, dq) = xsf::assoc_legendre_q_all(1, 100, z);
    xsref::assert_close(dq[(1, 100)].re, -1.723_798_258_841_282_8e-305, 0.0, z);
}

#[test]
fn test_assoc_legendre_q_all_extreme_cancelled_leading_part() {
    // Re z^-28 cancels beyond double-double precision. Arb: +3.5e-4090, which underflows to +0.
    let z = c64(4.271_237_208_723_019e144, 7.257_123_905_997_274e143);
    let (q, _) = xsf::assoc_legendre_q_all(27, 1, z);
    xsref::assert_close(q[(27, 1)].re, 0.0, 0.0, z);
}

#[test]
fn test_assoc_legendre_q_all_extreme_z_squared_overflow() {
    let z = c64(-6e199, 8e199);
    let (q, dq) = xsf::assoc_legendre_q_all(1, 100, z);
    xsref::assert_close(
        [
            q[(0, 5)].re,
            q[(0, 5)].im,
            q[(1, 100)].re,
            q[(1, 100)].im,
            dq[(0, 100)].re,
            dq[(0, 100)].im,
        ],
        [
            -7.2e-199,
            -9.6e-199,
            -8.797_551_242_515_803e-242,
            3.016_303_283_148_274_5e-241,
            2.613_134_032_430_436_5e-243,
            -8.959_316_682_618_637e-243,
        ],
        1e-15,
        z,
    );
}

#[test]
fn test_assoc_legendre_q_all_large_x_and_z() {
    // where the backward recurrences are rescaled; mpmath: legenq(n, m, x, type=3), and Arb for
    // complex z
    let real = |(n, m, x): (usize, usize, f64)| {
        xsf::assoc_legendre_q_all(n, m, x).0[(n, isize::try_from(m).unwrap())]
    };
    xsref::assert_cases(
        real,
        5e-15,
        &[
            ((0, 0, 1e7), 1.000_000_000_000_003_4e-7),
            ((0, 0, 1e8), 1e-8),
            ((30, 26, 907.57), 8.065_789_716_549_577e-60),
        ],
    );
    let z = c64(1e8, 3e7);
    let (qm, _) = xsf::assoc_legendre_q_all(3, 2, z);
    let expected = c64(3.789_872_471_995_64e-33, -8.841_146_634_093_655e-33);
    xsref::assert_close(qm[(3, 2)], expected, 5e-15, z);
}

#[test]
fn test_assoc_legendre_q_all_exterior_forward_seed() {
    // Arb at the exact binary64 inputs, with the principal sqrt(z² - 1).
    xsref::assert_cases(
        assoc_legendre_q,
        2e-14,
        &[
            (
                (3, 1, c64(-0.6, 0.800_000_001)),
                [
                    c64(-0.025_564_854_500_179_927, -0.132_252_482_592_822_88),
                    c64(0.364_058_770_999_769_7, -0.185_370_137_953_699_2),
                ],
            ),
            (
                (3, 1, c64(0.6, 0.800_000_001)),
                [
                    c64(0.025_564_854_500_179_927, -0.132_252_482_592_822_88),
                    c64(0.364_058_770_999_769_7, 0.185_370_137_953_699_2),
                ],
            ),
        ],
    );

    let q = |input| assoc_legendre_q(input)[0];
    xsref::assert_cases(
        q,
        2e-14,
        &[
            ((3, 1, c64(1.00005, 0.0)), c64(-99.760_811_143_703_26, 0.0)),
            (
                (3, 2, c64(0.6, 0.800_000_001)),
                c64(-0.062_931_177_480_390_97, 0.616_599_156_297_062_4),
            ),
        ],
    );
}

#[test]
fn test_assoc_legendre_q_all_unit_circle_derivative() {
    for z in [I, -I] {
        let (q, dq) = xsf::assoc_legendre_q_all(0, 1, z);
        xsref::assert_close(dq[(0, 0)], c64(0.5, 0.0), 0.0, z);
        // Both branch conventions give the same magnitude for Q_0^1.
        xsref::assert_close(q[(0, 1)].norm(), consts::FRAC_1_SQRT_2, 1e-15, z);
    }

    // The norm rounds to one on both sides of the exact unit circle.
    for (x, y) in [(0.6, 0.8), (0.28, 0.96)] {
        for re in [-x, x] {
            for im in [-y, y] {
                let z = hint::black_box(c64(re, im));
                let (_, dq) = xsf::assoc_legendre_q_all(0, 0, z);
                let expected = 1.0 / (1.0 - z * z);
                assert!(expected.is_finite());
                xsref::assert_close(dq[(0, 0)], expected, 1e-15, z);
            }
        }
    }

    // mpmath legenq with type=2 on and inside the unit circle, and type=3 just outside it.
    let q31_and_d00 = |z| {
        let (q, dq) = xsf::assoc_legendre_q_all(3, 1, hint::black_box(z));
        [q[(3, 1)], dq[(0, 0)]]
    };
    xsref::assert_cases(
        q31_and_d00,
        1e-15,
        &[
            (I, [c64(0.0, 19.895_981_547_467_99), c64(0.5, 0.0)]),
            (
                c64(0.28, 0.96),
                [
                    c64(11.167_540_892_337_268, 15.542_883_693_804_391),
                    c64(0.5, 0.145_833_333_333_333_34),
                ],
            ),
            (
                c64(0.6, 0.8),
                [c64(0.025_564_854_685_550_06, -0.132_252_482_956_881_65), c64(0.5, 0.375)],
            ),
        ],
    );
}

#[test]
fn test_assoc_legendre_q_all_q0_tiny_and_large_z() {
    // Arb: atanh(z), and acoth(z) for |z| > 1
    let q0 = |z| xsf::assoc_legendre_q_all(0, 0, z).0[(0, 0)];
    xsref::assert_cases(
        q0,
        1e-15,
        &[
            (c64(1e-9, 2e-9), c64(1e-9, 2e-9)),
            (c64(-3e-7, 1e-7), c64(-3.000_000_000_000_059_7e-7, 1.000_000_000_000_086_6e-7)),
            (c64(1e8, 3e7), c64(9.174_311_926_605_505e-9, -2.752_293_577_981_651_6e-9)),
            (c64(0.0, 1e-10), c64(0.0, 1e-10)),
        ],
    );
}

#[test]
fn test_legendre_q_all_c64_inf() {
    // `Q_0(z) -> 0` as `|z| -> inf`
    let inf = f64::INFINITY;
    for z in [c64(inf, 0.0), c64(-inf, 1.0), c64(0.5, inf), c64(inf, -inf)] {
        assert_eq!(xsf::legendre_q_all(1, z).0[0], c64(0.0, 0.0), "{z}");
        assert_eq!(xsf::assoc_legendre_q_all(1, 1, z).0[(0, 0)], c64(0.0, 0.0), "{z}");
    }
    // NaN wins over infinity
    let z = c64(inf, f64::NAN);
    assert!(xsf::legendre_q_all(1, z).0[0].is_nan());
    assert!(xsf::assoc_legendre_q_all(1, 1, z).0[(0, 0)].is_nan());
}

#[test]
fn test_complex_legendre_q_exterior_near_unit_circle() {
    // Arb values, derivatives, and the oblate radial ratio Q_n^m(i u/E) / Q_n^m(i b/E).
    let z = c64(0.154_255_747_404_549_34, -0.988_032_379_898_993_6);
    let (q, d) = xsf::legendre_q_all(30, z);
    let expected = [
        c64(1.096_037_748_414_413_7e-13, 4.462_716_575_483_255e-13),
        c64(9.583_271_348_237_42e-12, -3.148_034_361_847_163_4e-12),
    ];
    xsref::assert_close([q[30], d[30]], expected, 1e-13, (30, z));
    xsref::assert_cases(
        assoc_legendre_q,
        1e-13,
        &[(
            (13, 7, c64(0.702_729_738_621_847_4, 0.711_585_757_122_401_1)),
            [
                c64(1_425.676_174_740_597_4, 2_272.285_117_041_535_6),
                c64(-28_530.805_247_220_02, 7_356.536_755_705_318),
            ],
        )],
    );
    let (inner, _) = xsf::assoc_legendre_q_all(32, 32, c64(0.0, 1.00005));
    let (outer, _) = xsf::assoc_legendre_q_all(32, 32, c64(0.0, 1.02));
    let ratio = outer[(32, 32)] / inner[(32, 32)];
    xsref::assert_close(ratio, c64(0.712_916_713_273_161_5, 0.0), 1e-13, (1.02, 1.00005));
}

#[test]
#[expect(clippy::excessive_precision, reason = "17-digit Arb references")]
fn test_assoc_legendre_q_all_interior_high_order() {
    // Arb type 2 values and derivatives at the exact binary64 arguments.
    xsref::assert_cases(
        assoc_legendre_q,
        2e-14,
        &[
            (
                (48, 44, c64(0.792_269_086_272_488_2, 0.506_809_197_579_404_5)),
                [
                    c64(-2.083_843_661_547_236_7e73, 6.797_782_098_725_933_1e72),
                    c64(2.976_490_379_266_638_3e74, 8.902_406_008_814_751_5e74),
                ],
            ),
            (
                (60, 58, c64(0.0, 0.95)),
                [c64(0.0, -6.286_323_723_192_018_7e106), c64(-1.951_761_049_736_325_8e108, 0.0)],
            ),
            (
                (32, 25, c64(-0.55, -0.61)),
                [
                    c64(-1.131_167_909_982_625_8e41, -1.412_986_801_915_826_3e41),
                    c64(3.429_614_892_087_653_3e42, -2.314_877_261_365_591_0e42),
                ],
            ),
            (
                (45, 48, c64(0.625, -0.5)),
                [
                    c64(-4.066_058_487_967_119_5e72, 3.539_790_616_845_663_5e72),
                    c64(7.121_689_212_596_618_7e73, 1.763_636_709_655_573_0e74),
                ],
            ),
        ],
    );
}

#[test]
#[expect(clippy::excessive_precision, reason = "17-digit Arb references")]
fn test_assoc_legendre_q_all_interior_near_cut_low_orders() {
    // Arb type 2 at the exact binary64 argument.
    let z = c64(0.995, 6.5e-5);
    let (q, d) = xsf::assoc_legendre_q_all(3000, 2, z);
    xsref::assert_close(
        [q[(8, 0)], q[(8, 1)], d[(8, 0)], d[(8, 1)]],
        [
            c64(0.060_469_654_575_613_790, 0.008_028_590_737_497_465_5),
            c64(-12.336_273_041_345_604, -0.077_146_350_853_238_656),
            c64(123.504_401_970_826_85, 1.573_145_888_572_411_9),
            c64(-1_186.674_388_769_712_8, -17.658_471_624_620_875),
        ],
        4e-14,
        z,
    );
}

#[test]
#[expect(clippy::excessive_precision, reason = "17-digit Arb reference")]
fn test_assoc_legendre_q_all_interior_imaginary_axis_zero() {
    // Arb type 2. The real part of Q_0^2 = 2z / (1 - z^2) approaches zero from above.
    for (n, m) in [(0, 2), (60, 58)] {
        let (q, _) = xsf::assoc_legendre_q_all(n, m, c64(0.0, 0.95));
        xsref::assert_close(q[(0, 2)].re, 0.0, 0.0, (n, m));
        xsref::assert_close(q[(0, 2)].im, 0.998_685_939_553_219_45, 5e-16, (n, m));
    }
}

#[test]
#[expect(clippy::excessive_precision, reason = "17-digit Arb reference")]
fn test_assoc_legendre_q_all_first_repaired_derivative() {
    // Arb type 2 at the exact binary64 argument.
    let z = c64(0.99995, 2.2e-5);
    let (_, d) = xsf::assoc_legendre_q_all(800, 8, z);
    let expected = c64(2.167_277_622_038_701_7e27, -1.267_218_627_317_067_9e27);
    // Arb error 1.6e-12 (8.3e-13 with an unfactored 1 - z²); half an ulp in `Re z` moves the
    // Arb value by 1.1e-11.
    xsref::assert_close(d[(800, 8)], expected, 2e-12, z);
}

#[test]
fn test_assoc_legendre_q_all_repaired_imaginary_axis_zero() {
    // Arb type 2 gives a negative real part at Re z = 2^-80 on approach to the axis.
    let z = c64(0.0, -0.95);
    let (q, _) = xsf::assoc_legendre_q_all(18, 12, z);
    xsref::assert_close(q[(18, 12)].re, -0.0, 0.0, z);
    xsref::assert_close(q[(18, 12)].im, 2.567_494_919_832_237_5e19, 2e-14, z);
}

#[test]
fn test_assoc_legendre_q_all_repaired_derivative_imaginary_axis_zero() {
    // Arb type 2 gives a positive real derivative at Re z = 2^-80 on approach to the axis.
    let z = c64(0.0, 0.95);
    let (_, d) = xsf::assoc_legendre_q_all(48, 49, z);
    xsref::assert_close(d[(48, 49)].re, 0.0, 0.0, z);
    xsref::assert_close(d[(48, 49)].im, -1.225_996_686_761_601e70, 2e-14, z);
}

#[test]
fn test_assoc_legendre_q_all_interior_diagonals() {
    // Arb type 2 at the exact binary64 argument.
    let z = c64(0.0, 0.95);
    let (q, d) = xsf::assoc_legendre_q_all(41, 40, z);
    xsref::assert_close(
        [q[(40, 40)], d[(40, 40)], q[(41, 40)], d[(41, 40)]],
        [
            c64(0.0, 4.836_108_252_798_383e64),
            c64(9.659_506_628_466_28e65, 0.0),
            c64(-3.721_385_300_530_679_5e66, 0.0),
            c64(0.0, 7.824_715_119_076_829e67),
        ],
        2e-14,
        (41, 40, z),
    );

    let (prefix_q, prefix_d) = xsf::assoc_legendre_q_all(40, 40, z);
    assert_eq!((prefix_q[(40, 40)], prefix_d[(40, 40)]), (q[(40, 40)], d[(40, 40)]));
    let (q_conj, d_conj) = xsf::assoc_legendre_q_all(41, 40, z.conj());
    for n in [40, 41] {
        assert_eq!((q_conj[(n, 40)], d_conj[(n, 40)]), (q[(n, 40)].conj(), d[(n, 40)].conj()));
    }

    // The unscaled order recurrence overflows before this finite diagonal.
    xsref::assert_cases(
        assoc_legendre_q,
        3e-14,
        &[(
            (133, 133, z),
            [c64(0.0, -4.673_913_265_621_371e283), c64(-3.104_068_021_609_778e285, 0.0)],
        )],
    );

    // Arb, with the real part of z subnormal.
    let x = 1e-321;
    let (_, d) = xsf::assoc_legendre_q_all(2, 2, c64(x, 0.1));
    xsref::assert_close(d[(2, 2)].im, -3e-323, 0.0, c64(x, 0.1));
}

#[test]
fn test_legendre_q_all_c64_off_axis() {
    // NaN in xsf: `km` is not positive for `z = -0.389 - 1.0005i`, and the backward recurrence
    // overflows for `z = 1e8 + 3e7i`; Arb references
    let z = c64(-0.389, -1.0005);
    let (q, d) = xsf::legendre_q_all(2, z);
    xsref::assert_close(
        [q[0], q[1], q[2], d[0]],
        [
            c64(-0.189_288_021_445_159_6, 0.747_410_144_189_767_6),
            c64(-0.178_583_110_395_970_47, -0.101_359_880_633_937_43),
            c64(0.046_731_414_777_246_995, -0.046_552_978_818_228_626),
            c64(0.459_296_280_510_478_77, 0.193_282_793_484_476_33),
        ],
        1e-13,
        z,
    );
    let z = c64(1e8, 3e7);
    let (q, d) = xsf::legendre_q_all(2, z);
    xsref::assert_close(
        [q[0], q[1], q[2], d[0]],
        [
            c64(9.174_311_926_605_505e-9, -2.752_293_577_981_651_6e-9),
            c64(2.553_095_979_575_232e-17, -1.683_359_986_533_12e-17),
            c64(7.515_919_205_927_693e-26, -8.988_215_707_910_789e-26),
            c64(-7.659_287_938_725_697e-17, 5.050_079_959_599_361e-17),
        ],
        1e-14,
        z,
    );
    // finite before, but 4.7e-14 off in `Q_0`, as the recurrence overflowed; mpmath references
    let z = c64(1e6, 3e5);
    let (q, d) = xsf::legendre_q_all(7, z);
    xsref::assert_close(
        [q[0], q[7], d[0], d[7]],
        [
            c64(9.174_311_926_607_384e-7, -2.752_293_577_983_898_4e-7),
            c64(-1.214_582_083_191_448e-51, -1.275_706_366_917_626_5e-51),
            c64(-7.659_287_938_729_013e-13, 5.050_079_959_607_096e-13),
            c64(1.172_325_866_618_442e-56, 6.688_673_335_487_226e-57),
        ],
        1e-14,
        z,
    );
}

#[test]
fn test_legendre_q_all_c64_tiny_im() {
    // the imaginary parts of the seeds were subnormal, so these are compared by component; Arb
    // references
    let z = c64(10000.0, 1e-304);
    let (cqm, cqd) = xsf::assoc_legendre_q_all(1, 140, z);
    xsref::assert_close(
        parts([cqm[(1, 140)], cqd[(1, 140)]]),
        [
            6.327_269_914_478_720_4e234,
            -1.265_478_793_247_977_9e-73,
            -1.265_478_793_247_978e231,
            3.796_535_621_848_62e-77,
        ],
        1e-12,
        z,
    );
    let z = c64(10000.0, 1e-100);
    let (cqm, cqd) = xsf::assoc_legendre_q_all(60, 120, z);
    xsref::assert_close(
        parts([cqm[(60, 120)], cqd[(60, 120)]]),
        [
            2.381_042_336_285_591_4e-16,
            -1.452_435_860_331_049_8e-118,
            -1.452_435_860_331_049_7e-18,
            9.005_102_555_792_6e-121,
        ],
        1e-13,
        z,
    );
    let z = c64(3.0, 1e-280);
    let (cqm, cqd) = xsf::assoc_legendre_q_all(40, 40, z);
    xsref::assert_close(
        parts([cqm[(40, 40)], cqd[(40, 40)]]),
        [
            3.206_432_995_060_525e39,
            -4.916_818_632_369_847e-240,
            -4.916_818_632_369_847e40,
            7.743_557_286_066_945e-239,
        ],
        1e-14,
        z,
    );
    let z = c64(10.0, 1e-280);
    let (cqn, cqd) = xsf::legendre_q_all(1, z);
    xsref::assert_close(
        parts([cqn[1], cqd[1]]),
        [
            0.003_353_477_310_755_806,
            -6.747_532_790_254_294e-284,
            -0.000_674_753_279_025_429_4,
            2.040_608_101_214_161_7e-284,
        ],
        1e-14,
        z,
    );
}

#[test]
fn test_legendre_q_all_c64_tiny_im_real_parts() {
    // the real parts are those at `z` itself, which keep `Re z = 1e-40` and their values near the
    // zeros of `Re Q_1` and `Re Q_2'`; Arb references (Ferrers), by part
    let z = c64(1e-40, 1e-100);
    let expected = [
        [1e-40, 1e-100, 1.0, 2e-140],
        [-1.0, 2e-140, 2e-40, 2e-100],
        [-2e-40, -2e-100, -2.0, 8e-140],
    ];
    let (cqn, cqd) = xsf::legendre_q_all(2, z);
    let (cqm, cqmd) = xsf::assoc_legendre_q_all(2, 0, z);
    for (j, e) in expected.iter().enumerate() {
        let (q, d) = (cqn[j], cqd[j]);
        xsref::assert_close(parts([q, d]), *e, 1e-15, (j, z));
        assert_eq!((cqm[(j, 0)], cqmd[(j, 0)]), (q, d));
    }

    // these cancel in the recurrence (as do `Im Q_2` and `Im Q_2'` near 0.6232), so all parts
    // are only accurate relative to the largest real or imaginary part
    for (x, re, im) in [
        (
            0.833_556_559_600_964_8,
            [
                1.199_678_640_257_734,
                2.131_319_626_955_773_2e-16,
                -0.599_839_320_128_866_8,
                3.276_717_531_228_073_6,
                3.931_008_032_372_374,
                3.276_717_531_228_074,
            ],
            [
                3.276_717_531_228_073_7e-100,
                3.931_008_032_372_374e-100,
                3.276_717_531_228_074e-100,
                1.789_958_980_540_111_4e-99,
                2.147_375_555_891_480_2e-99,
                2.969_261_390_251_824e-99,
            ],
        ),
        (
            0.623_174_709_782_724_5,
            [
                0.730_178_774_530_167_4,
                -0.544_971_054_092_657_4,
                -0.874_507_654_976_349_6,
                1.634_913_162_277_973,
                1.749_015_309_952_699_5,
                4.725_715_661_779_876e-16,
            ],
            [
                1.634_913_162_277_973_1e-100,
                1.749_015_309_952_699_6e-100,
                4.725_715_661_779_876e-116,
                3.331_418_523_943_972e-100,
                5.345_882_096_379_523e-100,
                8.578_464_453_802_071e-100,
            ],
        ),
    ] {
        let z = c64(x, 1e-100);
        let (cqn, cqd) = xsf::legendre_q_all(2, z);
        let q: [Complex64; 6] = [cqn, cqd].concat().try_into().unwrap();
        xsref::assert_close_atol(q.map(|q| q.re), re, 1e-15, 4.0 * f64::EPSILON, z);
        xsref::assert_close_atol(q.map(|q| q.im), im, 1e-15, 1e-99 * f64::EPSILON, z);
    }
}

#[test]
fn test_legendre_q_all_c64_tiny_re() {
    // the quotient in `Q_0` loses the digits of `Re z`, so these are compared by component; Arb
    // references (mpmath's `legenq` type 2 for `|z| < 1`, else 3)
    let z = c64(1e-10, 1.5);
    let (q, d) = xsf::legendre_q_all(2, z);
    assert_eq!((q.len(), d.len()), (3, 3));
    let (qm, _) = xsf::assoc_legendre_q_all(2, 0, z);
    let expected = [
        3.076_923_076_923_077e-11,
        -0.588_002_603_547_567_5,
        -0.117_996_094_678_648_67,
        -1.264_641_420_091_060_2e-11,
        -4.629_597_634_363_833e-12,
        0.028_510_088_746_824_26,
    ];
    xsref::assert_close(parts([q[0], q[1], q[2]]), expected, 1e-14, z);
    let actual = parts([qm[(0, 0)], qm[(1, 0)], qm[(2, 0)]]);
    xsref::assert_close(actual, expected, 1e-14, z);
    xsref::assert_close(
        parts([d[0], d[1], d[2]]),
        [
            0.307_692_307_692_307_7,
            2.840_236_686_390_532_7e-11,
            1.893_491_124_260_355e-11,
            -0.126_464_142_009_106_02,
            -0.046_295_976_343_638_33,
            -9.536_875_738_826_48e-12,
        ],
        1e-14,
        z,
    );

    let z = c64(1e-12, -0.3);
    let (q, _) = xsf::legendre_q_all(3, z);
    xsref::assert_close(
        parts([q[0], q[3]]),
        [
            9.174_311_926_605_504e-13,
            -0.291_456_794_477_867_1,
            1.042_495_557_808_963,
            2.608_689_170_191_196e-12,
        ],
        1e-14,
        z,
    );
    let z = c64(-3e-9, 50.0);
    let (q, _) = xsf::legendre_q_all(3, z);
    xsref::assert_close(
        parts([q[0], q[2], q[3]]),
        [
            -1.199_520_191_923_230_7e-12,
            -0.019_997_333_973_150_53,
            1.918_903_368_919_533_4e-16,
            1.066_301_074_244_355e-6,
            9.138_795_201_736_145e-9,
            -2.192_823_601_526_560_7e-18,
        ],
        1e-14,
        z,
    );
}

#[test]
fn test_legendre_q_all_c64_tiny_re_backward_rescaling() {
    // Compare the small parts separately against Arb on both sides of the imaginary axis.
    let values = [
        9.999_000_099_990_002e-255,
        -6.665_866_752_372_065e-257,
        -3.999_428_638_087_966e-259,
        2.285_333_381_812_588_3e-261,
    ];
    let derivatives = [
        1.999_600_059_992_001e-256,
        1.999_600_059_992_001e-258,
        -1.599_657_196_183_204_4e-260,
        -1.142_590_519_820_686_9e-262,
    ];
    for sx in [-1.0, 1.0] {
        for sy in [-1.0, 1.0] {
            let z = c64(sx * 1e-250, sy * 100.0);
            let (q, dq) = xsf::legendre_q_all(3, z);
            xsref::assert_close(
                [q[0].re, q[1].im, q[2].re, q[3].im],
                [sx * values[0], sx * sy * values[1], sx * values[2], sx * sy * values[3]],
                1e-14,
                z,
            );
            xsref::assert_close(
                [dq[0].im, dq[1].re, dq[2].im, dq[3].re],
                [
                    sx * sy * derivatives[0],
                    sx * derivatives[1],
                    sx * sy * derivatives[2],
                    sx * derivatives[3],
                ],
                1e-14,
                z,
            );
        }
    }
}

#[test]
fn test_legendre_q_all_c64_tiny_re_subnormal() {
    // The first-order terms preserve subnormal parts at higher degrees (Arb).
    let z = c64(1e-280, 1.125);
    let (q, dq) = xsf::legendre_q_all(95, z);
    xsref::assert_close_atol(
        [q[94].re, q[95].im, dq[94].im, dq[95].re],
        [-1.3544e-319, 5.1763e-320, -8.603_877e-318, -3.32274e-318],
        0.0,
        DENORM_MIN,
        (95, z),
    );

    // At this degree, rounding the small parts of Q before differentiating loses digits.
    let z = c64(5.9e-15, 1.125);
    let (q, dq) = xsf::legendre_q_all(750, z);
    let expected = [DENORM_MIN, -f64::from_bits(284)];
    xsref::assert_close([q[739].im, dq[739].re], expected, 0.0, z);
}

#[test]
fn test_legendre_q_all_c64_tiny_relative_re() {
    let z = c64(2.0_f64.powi(-100), 2.0_f64.powi(38));
    let (q, _) = xsf::legendre_q_all(3, z);
    xsref::assert_close(q[0].re, 1.044_048_714_879_764e-53, 1e-15, z);

    let z = c64(-1e-250, 1e155);
    let (_, dq) = xsf::legendre_q_all(1, z);
    xsref::assert_close(dq[0].im, -0.0, 0.0, z);
}

#[test]
fn test_assoc_legendre_q_all_c64_tiny_im_axis() {
    // on and near the imaginary axis; Arb references (Ferrers), with
    // `Q_20^20(z) = 2^20 20! z + O(z^3)`
    let im_q_and_re_d = |input| {
        let [q, d] = assoc_legendre_q(input);
        [q.im, d.re]
    };
    xsref::assert_cases(
        im_q_and_re_d,
        1e-15,
        &[
            ((20, 20, c64(0.0, 1e-320)), [2.551_054_255_388_657e-296, 2.551_082_656_125_828_5e24]),
            (
                (20, 20, c64(1e-300, 1e-320)),
                [2.551_054_255_388_657e-296, 2.551_082_656_125_828_5e24],
            ),
            (
                (20, 20, c64(0.0, 1e-200)),
                [2.551_082_656_125_828_5e-176, 2.551_082_656_125_828_5e24],
            ),
        ],
    );
    let (cqm, cqd) = xsf::assoc_legendre_q_all(3, 2, c64(0.0, 1e-320));
    assert_eq!((cqm[(3, 2)], cqd[(3, 2)]), (c64(-8.0, 0.0), c64(0.0, 6.399_93e-319)));
}

#[test]
fn test_assoc_legendre_q_all_c64_tiny_im_lift_overflow() {
    // the lifted run overflows here, so this imaginary part is kept; Arb reference (Ferrers)
    let z = c64(0.999_999_999_999_999_9, 1e-320);
    let d = xsf::assoc_legendre_q_all(0, 33, z).1[(0, 33)].im;
    xsref::assert_close(d, -5.088_204_835_535_055e17, 1e-14, z);
    // NaN without the lift, but about -5.6e650 (Arb)
    let q = xsf::assoc_legendre_q_all(0, 100, c64(1.000_000_000_000_000_2, 1e-320)).0[(0, 100)].im;
    assert_eq!(q, f64::NEG_INFINITY);
}

#[test]
fn test_assoc_legendre_q_all_derivative_underflow_sign() {
    let x = 1.560_874_275_157_996e144_f64;
    let (_, positive) = xsf::assoc_legendre_q_all(11, 1, x);
    let (_, negative) = xsf::assoc_legendre_q_all(11, 1, -x);
    for n in [4, 5, 6, 10, 11] {
        let expected = if n % 2 == 0 { -0.0 } else { 0.0 };
        let actual = [negative[(n, 0)], negative[(n, 1)], positive[(n, 0)], positive[(n, 1)]];
        xsref::assert_close(actual, [expected, expected, -0.0, 0.0], 0.0, (n, x));
    }
}

#[test]
fn test_assoc_legendre_q_all_int_zero() {
    // `static_cast<T>(ls * (j + i - 1) * (j - i + 2))` with `ls = -1, i = 2, j = 0` is `+0.0`
    let z = c64(1.00005, 0.0);
    xsref::assert_close(xsf::assoc_legendre_q_all(2, 2, z).0[(0, 2)].im, 0.0, 0.0, z);
}

// deviations from xsf

#[test]
fn test_large_n_normalized() {
    // NaN in xsf because of `int` overflow, for `n >= 646`
    let p = xsf::sph_legendre_p(700, 0, 0.5);
    let expected = -0.337_154_106_114_745_7; // mpmath
    xsref::assert_close(p, expected, 1e-13, (700, 0, 0.5));

    let p = xsf::assoc_legendre_p_norm(700, 0, 0.3);
    let expected = 0.802_058_211_710_411_2; // mpmath
    xsref::assert_close(p, expected, 1e-13, (700, 0, 0.3));
}

#[test]
fn test_assoc_legendre_q_all_near_minus_one() {
    // garbage in xsf, since `(int)log(x - 1)` is used for `-1.1 <= x < -1`
    for x in [-1.0001, -1.05, -1.1] {
        let (qm, qd) = xsf::assoc_legendre_q_all(3, 2, x);
        let (cqm, cqd) = xsf::assoc_legendre_q_all(3, 2, c64(x, 0.0));
        for (&q, cq) in qm
            .as_ref()
            .iter()
            .chain(qd.as_ref())
            .zip(cqm.as_ref().iter().chain(cqd.as_ref()))
        {
            // not bit-identical, since only the real `Q_0` uses `ln_1p`
            assert!(q.is_finite(), "{x}: {q}");
            xsref::assert_close(cq.re, q, 9e-16, x);
        }
    }
    // Arb at the exact binary64 inputs
    xsref::assert_cases(
        assoc_legendre_q_real,
        2e-15,
        &[
            ((1, 1, -0.999_999_9), [2_236.071_569_491_241_5, -11_180_324_175.380_363]),
            ((30, 1, -1.0005), [-19.511_736_301_335_817, -32_543.791_457_975_97]),
        ],
    );
    let expected = [3.952_263_952_520_704_4, 4_995.298_218_725_533];
    xsref::assert_close(assoc_legendre_q_real((1, 0, -1.0001)), expected, 2e-14, -1.0001);
    // mpmath: legenq(2, 1, -1.05, type=3) = 2.211389887900321167... (with the opposite sign)
    let q = xsf::assoc_legendre_q_all(2, 1, -1.05).0[(2, 1)];
    assert!((q + 2.211_389_887_900_321_2).abs() < 1e-15, "{q}");
}

#[test]
fn test_assoc_legendre_q_all_extreme_real_x() {
    for x in [1.0e160_f64, -1.0e160] {
        let (q, dq) = xsf::assoc_legendre_q_all(1, 1, x);
        assert_eq!(q[(0, 0)], x.recip());
        let inv = x.abs().recip();
        assert_eq!(q[(0, 1)], -inv);
        assert_eq!(q[(1, 0)], inv / (3.0 * x.abs()));
        assert_eq!(dq[(0, 0)], -inv / x.abs());
        assert_eq!(dq[(0, 1)], inv / x);
    }
    // At x = 2^538 the leading derivative magnitude 2/x² is 2^-1075,
    // halfway to the least subnormal. The exact derivative has greater magnitude.
    let x = 2.0_f64.powi(538);
    let (_, dq) = xsf::assoc_legendre_q_all(0, 2, x);
    xsref::assert_close(dq[(0, 2)], -DENORM_MIN, 0.0, (0, 2, x));
}

#[test]
fn test_assoc_legendre_q_all_extreme_complex_axis() {
    let square_overflow = 2.0_f64.powi(512);
    let below = square_overflow.next_down();
    let above = square_overflow.next_up();
    for sign in [-1.0, 1.0] {
        for lip in [0.0_f64, -0.0] {
            let z = c64(sign * below, lip);
            let (q, _) = xsf::assoc_legendre_q_all(1, 0, z);
            // Q_1 is finite just before the square overflows.
            let expected = (1.0 / below) / (3.0 * below);
            xsref::assert_close_atol(q[(1, 0)].re, expected, 0.0, DENORM_MIN, (1, 0, z));
            for x in [square_overflow, above, 1e160] {
                let z = c64(sign * x, lip);
                let (q, d) = xsf::assoc_legendre_q_all(2, 0, z);
                let inverse = 1.0 / x;
                let expected =
                    [c64(inverse / (3.0 * x), -sign * lip), c64(-inverse / x, sign * lip)];
                assert!(expected.iter().all(|e| e.is_finite()));
                xsref::assert_close([q[(1, 0)], d[(0, 0)]], expected, 0.0, z);
                // The leading Q_2 and Q_1' terms scale as x^-3.
                let expected = [sign * 0.0, -sign * 0.0, lip];
                xsref::assert_close([q[(2, 0)].re, d[(1, 0)].re, d[(1, 0)].im], expected, 0.0, z);
            }
        }
    }
}

#[test]
fn test_assoc_legendre_q_all_large_x() {
    // NaN in xsf, since the backward recurrences in `lqmn` overflow; Arb references
    xsref::assert_cases(
        assoc_legendre_q_real,
        1e-14,
        &[((30, 26, 907.57), [8.065_789_716_549_577e-60, -2.755_046_337_773_331_8e-61])],
    );
    xsref::assert_cases(
        assoc_legendre_q,
        1e-13,
        &[(
            (30, 26, c64(600.0, 400.0)),
            [
                c64(8.184_368_733_381_842e-57, 5.860_850_039_088_338e-57),
                c64(-4.325_076_007_856_238e-58, -1.447_173_501_838_919e-59),
            ],
        )],
    );
    // the orders 0 and 1 underflow, but the order recurrence raises them back into range
    xsref::assert_cases(
        assoc_legendre_q_real,
        1e-14,
        &[((31, 26, 1e10), [3.609_593_573_829_175e-288, -1.155_069_943_625_335_8e-296])],
    );
    xsref::assert_cases(
        assoc_legendre_q,
        1e-13,
        &[(
            (110, 80, c64(1000.0, 500.0)),
            [
                c64(6.002_372_596_505_569e-200, -1.541_295_560_633_932_2e-199),
                c64(1.513_253_937_967_822_2e-201, 1.635_176_324_583_510_4e-200),
            ],
        )],
    );
    // the lifted orders grow past the overflow threshold before they are scaled back
    xsref::assert_cases(
        assoc_legendre_q_real,
        1e-13,
        &[((400, 250, 10.0), [8.776_894_642_465_389e156, -3.544_215_960_415_300_4e158])],
    );
    xsref::assert_cases(
        assoc_legendre_q,
        1e-13,
        &[(
            (400, 250, c64(10.0, 1.0)),
            [
                c64(-9.462_528_891_795_308e155, -6.445_726_315_936_386e155),
                c64(4.043_140_341_411_489e157, 2.192_738_476_456_626_5e157),
            ],
        )],
    );
    // the products overflow before they cancel, after the lift is undone; mpmath references
    xsref::assert_cases(
        assoc_legendre_q_real,
        1e-13,
        &[((111, 315, 4960.0), [-1.591_573_603_547_800_6e308, 3.593_876_527_546_9e306])],
    );
    xsref::assert_cases(
        assoc_legendre_q,
        1e-13,
        &[(
            (111, 315, c64(4960.0, 1.0)),
            [
                c64(-1.591_164_238_540_185e308, 3.593_562_895_647_709_5e306),
                c64(3.592_935_648_855_753_2e306, -8.186_936_570_392_784e304),
            ],
        )],
    );
}

#[test]
fn test_assoc_legendre_p_all_size_overflow() {
    for (n, m) in [(usize::MAX, 0), (0, usize::MAX / 2 + 1), (usize::MAX / 2, 1)] {
        assert_size_overflow(n, m, xsf::assoc_legendre_p_all);
    }
}

fn assert_size_overflow<R>(n: usize, m: usize, f: fn(usize, usize, f64) -> R) {
    let panic = panic::catch_unwind(|| f(n, m, 0.4))
        .map(|_| ())
        .unwrap_err();
    let message = panic.downcast_ref::<&str>().copied();
    let message = message.or_else(|| panic.downcast_ref::<String>().map(String::as_str));
    assert_eq!(message, Some("table size overflows usize"), "n = {n}, m = {m}");
}

#[test]
fn test_assoc_legendre_q_all_size_overflow() {
    for (n, m) in [(usize::MAX, 0), (0, usize::MAX), (0, usize::MAX / 2)] {
        assert_size_overflow(n, m, xsf::assoc_legendre_q_all);
    }
}
