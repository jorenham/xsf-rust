use core::array;
use core::f64::consts::FRAC_1_SQRT_2;
use core::fmt::Debug;

use num_complex::c64;
use num_traits::ToPrimitive;
use xsf::{
    eval_chebyshev_c, eval_chebyshev_s, eval_chebyshev_t, eval_chebyshev_u, eval_gegenbauer,
    eval_gengegenbauer, eval_genlaguerre, eval_hermite_h, eval_hermite_he, eval_jacobi,
    eval_laguerre, eval_legendre, eval_sh_chebyshev_t, eval_sh_chebyshev_u, eval_sh_jacobi,
    eval_sh_legendre, eval_zernike_radial,
};
use xsref::{assert_close, assert_close_atol, assert_nan};

use crate::{DENORM_MIN, ONE_BELOW};

#[test]
fn test_eval_zernike_radial_closed_forms() {
    let rho = 0.25_f64;
    let t = rho * rho;
    assert_eq!(eval_zernike_radial(2, 0, rho), 2.0 * t - 1.0);
    assert_eq!(eval_zernike_radial(4, 0, rho), 6.0 * t * t - 6.0 * t + 1.0);
    assert_eq!(eval_zernike_radial(3, 1, rho), rho * (3.0 * t - 2.0));
    assert_eq!(eval_zernike_radial(3, -1, rho), rho * (3.0 * t - 2.0));
    assert_eq!(eval_zernike_radial(3, 1, -1.5), -1.5 * (3.0 * 2.25 - 2.0));
    assert_eq!(eval_zernike_radial(7, 7, rho), rho.powi(7));
}

#[test]
fn test_eval_zernike_radial_edge_cases() {
    for (n, m) in [(0, 0), (12, 4), (15, -3), (1000, 400)] {
        assert_close(eval_zernike_radial(n, m, 1.0), 1.0, 0.0, (n, m, 1.0));
    }
    assert_eq!(eval_zernike_radial(3, 1, 0.0), 0.0);
    assert_close(eval_zernike_radial(6, 0, 0.0), -1.0, 0.0, (6, 0, 0.0));
    assert_eq!(eval_zernike_radial(3, 0, 0.5), 0.0);
    assert_eq!(eval_zernike_radial(2, -4, 0.5), 0.0);
    assert_eq!(eval_zernike_radial(2, i32::MIN, 0.5), 0.0);
    assert_eq!(eval_zernike_radial(-2, 0, 0.5), 0.0);
    assert_nan(|(n, m, x)| eval_zernike_radial(n, m, x), &[(0, 0, f64::NAN), (2, 1, f64::NAN)]);
}

#[test]
fn test_eval_zernike_radial_seed_underflow() {
    let actual = eval_zernike_radial(2100, 788, 0.375);
    // Exact binomial sum at rho = 3/8, rounded to binary64.
    let expected = 0.050_273_166_457_898_36;
    assert!((actual - expected).abs() < 2e-14, "got {actual:e}");
}

// Arb gives a nonzero imaginary part on the cut, even where the shift rounds to the endpoint.
#[test]
fn test_eval_legendre_real_cut() {
    assert_nan(
        |(n, x)| eval_legendre(n, x),
        &[
            (2.2e-14, -1.008),
            (0.001, -1.0 - f64::EPSILON),
            (1.0_f64.next_down(), -2.0),
            (DENORM_MIN, -2.0),
        ],
    );
}

#[test]
fn test_eval_sh_legendre_real_cut() {
    assert_nan(|(n, x)| eval_sh_legendre(n, x), &[(1e-14, -0.005), (0.001, -1e-20)]);
}

#[test]
fn test_eval_chebyshev_t_real_cut() {
    assert_nan(|(n, x)| eval_chebyshev_t(n, x), &[(-1e-15, -1.5)]);
}

#[test]
fn test_eval_chebyshev_u_real_cut() {
    assert_nan(|(n, x)| eval_chebyshev_u(n, x), &[(3e-15, -1.15)]);
}

#[test]
fn test_eval_chebyshev_c_real_cut() {
    assert_nan(|(n, x)| eval_chebyshev_c(n, x), &[(-1e-15, -3.0)]);
}

#[test]
fn test_eval_chebyshev_s_real_cut() {
    assert_nan(|(n, x)| eval_chebyshev_s(n, x), &[(3e-15, -2.3)]);
}

#[test]
fn test_eval_sh_chebyshev_t_real_cut() {
    assert_nan(|(n, x)| eval_sh_chebyshev_t(n, x), &[(0.3, -1e-20)]);
}

#[test]
fn test_eval_sh_chebyshev_u_real_cut() {
    assert_nan(|(n, x)| eval_sh_chebyshev_u(n, x), &[(3e-15, -0.07), (0.3, -1e-20)]);
}

// Arb, with alpha = -1 + e and beta = -n - e, so the second upper parameter is zero.
const JACOBI_CUT_CONSTANTS: [(f64, f64); 3] = [
    (0.0, 0.0),
    (f64::EPSILON, 1.480_297_366_166_875_6e-16),
    (2.0 * f64::EPSILON, 2.960_594_732_333_751_6e-16),
];

#[test]
fn test_eval_jacobi_real_cut() {
    assert_nan(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        &[(0.5, 0.0, -0.5, -1.0 - f64::EPSILON), (0.5, 1e-20, -1.5, -2.0)],
    );
    xsref::assert_cases(
        |e| eval_jacobi(1.5, -1.0 + e, -1.5 - e, -1.0 - f64::EPSILON),
        f64::EPSILON,
        &JACOBI_CUT_CONSTANTS,
    );
    assert_close(eval_jacobi(0.5, 0.0, -1.5, -2.0), 1.0, 0.0, "terminating Jacobi");
}

#[test]
fn test_eval_jacobi_constant_on_cut() {
    // Arb, with a zero second upper parameter.
    assert_close(eval_jacobi(1.5, -1.0, -1.5, -2.0), 0.0, 0.0, "zero at alpha = -1");
    assert_close(eval_sh_jacobi(1.5, -1.0, -1.5, -0.5), 0.0, 0.0, "shifted zero at alpha = -1");
}

#[test]
fn test_eval_sh_jacobi_real_cut() {
    assert_nan(
        |(n, a, b, x)| eval_sh_jacobi(n, a, b, x),
        &[(0.5, 0.0, -0.5, -1e-20), (1e-20, 1.0, -1e16, -1e-20)],
    );
    xsref::assert_cases(
        |e| eval_sh_jacobi(1.5, -1.0 + e, -1.5 - e, -0.5 * f64::EPSILON),
        f64::EPSILON,
        &JACOBI_CUT_CONSTANTS,
    );
    assert_close(eval_sh_jacobi(0.5, 0.0, -1.5, -2.0), 1.0, 0.0, "terminating Jacobi");
    assert_close(eval_sh_jacobi(1.5, -1.0, -2.5, -0.5), 1.5, 0.0, "linear Jacobi");
}

#[test]
fn test_eval_gegenbauer_real_cut() {
    assert_nan(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        &[(0.5, 0.25, -1.0 - f64::EPSILON), (1e-20, -0.5, -1.5)],
    );
    // Arb, with a vanishing prefactor.
    let inputs = [(0.5, 0.0, -1.5), (1e-15, -1.0, -1.5)];
    assert_close(inputs.map(|(n, a, x)| eval_gegenbauer(n, a, x)), [0.0; 2], 0.0, inputs);
}

#[test]
fn test_eval_gengegenbauer_real_cut() {
    assert_nan(
        |(n, p, q, x)| eval_gengegenbauer(n, p, q, x),
        &[
            (0.5, 1.5, 0.75, -1e-20),
            (0.25, (-1.25_f64).next_up(), 1.5, -0.5),
            (-0.5, 0.5, 0.25, -0.5),
        ],
    );
}

#[test]
fn test_fractional_degree_right_of_one() {
    // Arb at the exact binary64 inputs.
    let actual = [
        eval_jacobi(49.9, 0.25, 1.75, 3.7),
        eval_gegenbauer(49.9, 1.75, 3.7),
        eval_legendre(-49.9, 3.9),
        eval_chebyshev_u(-49.9, 3.9),
    ];
    let expected = [
        2.409_867_681_252_452e42,
        1.985_342_665_948_184_4e44,
        1.495_721_911_178_099_5e42,
        -2.444_000_233_795_093_5e42,
    ];
    assert_close(actual, expected, 5e-15, (49.9, 3.7, 3.9));
}

#[test]
fn test_eval_legendre_fractional_real() {
    // Arb at the exact binary64 inputs.
    let inputs = [(7.915, -0.5436), (8.118, -0.7768)];
    let expected = [-3.502_291_805_796_471e-5, -0.005_216_649_363_260_183_5];
    assert_close(inputs.map(|(n, x)| eval_legendre(n, x)), expected, 2e-12, inputs);
}

#[test]
fn test_eval_legendre_fractional_real_near_roots() {
    // Arb at the exact binary64 inputs, including a replay from logarithmic seeds.
    let actual = [
        eval_legendre(20.25, 0.9933),
        eval_legendre(2.5, -0.255_432_082_287_526_6),
        eval_legendre(7.914, -0.5436),
        eval_legendre(3.25, -0.663_574_577_730_707_4),
        xsf::eval_sh_legendre(999.999_999_046_325_7, 0.999_998_555_880_416_1),
        eval_legendre(1.5, 0.372_342_908_791_565_8),
        eval_legendre(0.58, -0.532),
        eval_sh_legendre(1.93, 0.187),
        eval_sh_legendre(ONE_BELOW, ONE_BELOW / 2.0),
        eval_sh_legendre(20.1, 4.7e-8),
        eval_legendre(4.999_999_999_999_999, -2.526_374_171_591_468e-16),
        eval_legendre(13.911_206_162_037_828, -0.118_327_223_323_109_35),
        eval_sh_legendre(999.5, 3.915_799_180_188_569e-6),
        eval_legendre(0.7, -0.358_314_457_470_139_2),
        eval_legendre(0.45, -0.726_280_043_493_411_5),
    ];
    let expected = [
        0.000_656_882_681_330_271_5,
        -4.999_952_904_494_385e-5,
        -0.000_678_069_452_669_641_8,
        -1.169_631_270_057_86e-16,
        0.000_100_007_982_269_643_24,
        3.782_714_741_463_235e-17,
        6.679_499_084_929_312e-6,
        9.020_662_556_732_82e-6,
        7.564_506_028_534_414e-33,
        9.437_203_969_707_176e-5,
        -1.614_648_681_955_500_6e-32,
        -3.968_577_014_293_435e-19,
        -2.425_731_149_841_034e-17,
        -2.474_677_180_453_374_6e-17,
        2.240_214_193_615_657e-16,
    ];
    assert_close(actual, expected, 1e-14, "Legendre and shifted Legendre near roots");
}

#[test]
fn test_eval_legendre_fractional_real_endpoints() {
    // Arb at the floats adjacent to -1 and 1.
    let half_eps = f64::EPSILON / 2.0;
    let inputs = [(100.5, -1.0 + half_eps), (999.5, 1.0 - half_eps)];
    let expected = [-8.608_775_929_889_472, 0.999_999_999_944_488_8];
    assert_close(inputs.map(|(n, x)| eval_legendre(n, x)), expected, 1e-13, inputs);
}

#[test]
fn test_eval_jacobi_fractional_near_roots() {
    // Arb at the exact binary64 inputs.
    let actual = [
        eval_jacobi(200.5, 0.5, 1.5, 0.9),
        eval_jacobi(466.5, 1.5, 1.0, 0.0176),
        eval_sh_jacobi(200.5, 0.0, 1.0, 0.5),
        eval_gegenbauer(200.5, 1.0, 0.136),
        eval_jacobi(1.9, 2.0, 0.0, -0.8),
        eval_sh_jacobi(1.9, 2.0, 0.0, 0.1),
        eval_gegenbauer(1.7, 0.25, -0.85),
        eval_jacobi(-2.5, 0.1, -0.25, -0.9),
        eval_sh_jacobi(-2.5, 0.25, 1.0, 0.2173),
    ];
    let expected = [
        -0.000_123_324_048_391_165_87,
        -0.000_505_680_279_817_921_5,
        9.862_359_312_789_602e-5,
        -0.000_255_009_860_231_484_57,
        -0.000_421_222_267_425_431_37,
        -0.000_421_222_267_425_624_4,
        0.000_175_332_301_856_908,
        -0.001_167_453_360_322_36,
        6.339_889_455_548_44e-5,
    ];
    assert_close(actual, expected, 2e-15, "fractional degree near roots");
}

#[test]
fn test_eval_jacobi_fractional_next_to_roots() {
    // Arb at the exact binary64 inputs, next to the roots cos(π/3) and cos(2π/3) at first.
    let actual = [
        eval_jacobi(92.5, 0.5, -0.5, 0.5_f64.next_up()),
        eval_sh_jacobi(92.5, 0.5, -0.5, 0.75_f64.next_up()),
        // 2x - 1 rounds to the root
        eval_sh_jacobi(93.5, 0.5, 0.5, 0.25_f64.next_down()),
        eval_gegenbauer(93.5, 1.0, (-0.5_f64).next_down()),
        // the values at a middle c underflow
        eval_gegenbauer(1500.5, 1.0, (-0.5_f64).next_down()),
        // α + 2 rounds to 1
        eval_jacobi(10.0_f64.next_up(), (-1.0_f64).next_up(), 1.0, 0.0),
    ];
    let expected = [
        1.396_882_440_332_202_4e-15,
        2.793_764_880_664_405e-15,
        -8.108_032_361_229_25e-16,
        -1.398_881_011_027_697_4e-14,
        -2.222_666_495_299_563_6e-13,
        6.978_981_848_995_922e-16,
    ];
    assert_close(actual, expected, 1e-15, "fractional degree next to roots");

    let actual = [
        eval_jacobi(-2.3, 0.5, -0.5, -0.173_648_177_666_930_53),
        eval_jacobi(-3.5, 0.1, 0.0, 0.650_385_491_590_917_7),
        // x is an ulp below cos(π/4), and Γ(1/2 + α + n) is next to a pole
        eval_jacobi(-4.5, 0.5_f64.next_down(), -0.5, 0.707_106_781_186_547_6),
        eval_gegenbauer(1.9, -0.3, -0.9358),
        eval_gegenbauer(1.000_000_001, 0.7, 1e-9),
        // the terms decay slowly
        eval_jacobi(0.5, 0.5, -0.5, -0.999_999_999_9),
    ];
    let expected = [
        9.026_240_204_843_392e-18,
        9.532_081_466_917_63e-17,
        0.706_571_346_560_081_4,
        -2.864_834_485_389_957e-6,
        1.462_692_722_027_536_9e-10,
        9.003_163_534_033_583e-6,
    ];
    assert_close(actual, expected, 1e-13, "low or negative degree next to roots");
    assert_eq!(eval_jacobi(0.75, -0.25, 0.25, 0.0), 0.0);
}

#[test]
fn test_eval_jacobi_fractional_real_near_minus_one() {
    // Arb at the exact binary64 inputs, where (1 - x) / 2 rounds.
    let (x, y) = (-1.0 + f64::EPSILON / 2.0, -1.0 + 1e-9);
    let actual = [
        eval_jacobi(10.5, 0.5, 0.3, x),
        eval_jacobi(10.5, 0.5, -0.3, x),
        eval_jacobi(10.5, 2.5, 1.0, x),
        eval_gegenbauer(10.5, 0.7, x),
        eval_jacobi(0.5, 2.0, 1.5, y),
        eval_jacobi(46.5, 3.7, 8.5, y),
        eval_jacobi(3.25, -0.5, -0.75, x),
        eval_jacobi(3.125, 0.25, -0.9, x),
    ];
    let expected = [
        -34_314.669_885_653_78,
        -0.273_676_078_286_248_4,
        -409_582_938_516_022.06,
        -2_692.024_253_898_030_6,
        -3_493_856_387_519.923_3,
        -8.369_696_414_641_317e67,
        -0.156_463_541_232_688_32,
        -0.078_045_593_896_339_22,
    ];
    assert_close(actual, expected, 1e-13, (x, y));
}

#[test]
fn test_eval_fractional_complex_near_minus_one() {
    // Arb at the exact binary64 inputs, where (1 - z) / 2 rounds (#3620).
    let (x, y) = (-1.0 + 1e-12, -1.0 - 1e-7);
    xsref::assert_cases(
        |(n, z)| eval_legendre(n, z),
        1e-14,
        &[
            ((0.5, c64(x, 0.0)), c64(-8.625_172_684_217_697, 0.0)),
            ((0.5, c64(x, 1e-12)), c64(-8.514_851_363_282_325, 0.250_003_520_823_547_4)),
            ((0.5, c64(y, -0.0)), c64(-4.960_487_873_805_258, -1.000_000_037_499_999_3)),
        ],
    );
    xsref::assert_cases(
        |(n, a, b, z)| eval_jacobi(n, a, b, z),
        1e-14,
        &[
            ((0.5, 0.3, 0.7, c64(x, 0.0)), c64(-118_130_903.426_160_62, 0.0)),
            ((0.5, 0.3, 0.7, c64(x, 1e-12)), c64(-79_024_797.562_692_15, 48_427_299.258_766_524)),
        ],
    );
    // not zero where `t^n` underflows, though the rounded (1 - z) / 2 costs digits
    let z = c64(-0.999, 1e-6);
    let expected = c64(3.263_012_679_411_650_7e-286, 2.960_931_416_717_357e-287);
    assert_close(eval_jacobi(100.5, 0.0, -90.5, z), expected, 1e-10, z);
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        1e-14,
        &[((0.5, 1.5, c64(x, 1e-12)), c64(-159_154_943_068.877_17, 159_158_463_912.414))],
    );
    xsref::assert_cases(
        |(n, z)| eval_chebyshev_u(n, z),
        1e-14,
        &[
            ((0.5, c64(x, 0.0)), c64(-707_114.602_524_054_4, 0.0)),
            ((0.5, c64(x, 1e-12)), c64(-549_343.836_387_963_6, 227_549.226_851_286_7)),
        ],
    );
    // and near z = 0 for the shifted Legendre function, where 2z - 1 rounds
    xsref::assert_cases(
        |(n, z)| eval_sh_legendre(n, z),
        1e-14,
        &[
            ((0.5, c64(1e-12, 0.0)), c64(-8.404_530_042_421_477, 0.0)),
            ((-1.000_000_4, c64(7e-17, 0.0)), c64(0.999_985_120_785_163_7, 0.0)),
        ],
    );
}

#[test]
fn test_eval_legendre_complex_ulps_from_minus_one() {
    // Arb at the exact binary64 inputs, where (1 - z) / 2 is within 1e-15 of 1 (#3754).
    let expected = c64(-10.403_292_973_287_927, 1.000_000_000_000_002);
    let z = c64(-1.000_000_000_000_000_4, 0.0);
    assert_close(eval_legendre(2.5, z), expected, 1e-15, z);

    // Arb where the shift rounds and the Pfaff power underflows.
    let z = c64(-1.0 - 3.0 * f64::EPSILON, 0.0);
    let expected = c64(-1.498_067_516_528_347, 0.309_016_994_376_427_4);
    assert_close(eval_legendre(120.1, z), expected, 2e-13, z);

    // Arb where the rounded shift costs more than 1e-12.
    let z = c64(-1.0001, 2e-5);
    let expected = c64(5.710_033_145_127_618, 14.357_104_026_310_576);
    assert_close(eval_legendre(306.5, z), expected, 1e-13, z);
}

#[test]
fn test_eval_jacobi_complex_ulps_from_minus_one() {
    // Arb at the exact binary64 inputs, where (1 - z) / 2 is within 1e-15 of 1 (#3754).
    xsref::assert_cases(
        |(n, a, b, z)| eval_jacobi(n, a, b, z),
        1e-15,
        &[
            (
                (2.5, 0.5, 0.25, c64(-0.999_999_999_999_999_6, 0.0)),
                c64(-6_845.139_014_943_534, 0.0),
            ),
            (
                (2.5, 0.5, 0.25, c64(-1.000_000_000_000_000_4, 0.0)),
                c64(-4_839.814_156_843_755, 4_841.282_469_388_496),
            ),
        ],
    );
    // Arb where the Pfaff power underflows, with a rounded shift and an exact shift.
    // The last case has no degree recurrence.
    let rounded = c64(-1.0 - 3.0 * f64::EPSILON, 0.0);
    let exact = c64(-1.0 - 8.0 * f64::EPSILON, 0.0);
    xsref::assert_cases(
        |(n, a, b, z)| eval_jacobi(n, a, b, z),
        7e-14,
        &[
            ((50.75, 0.25, 0.125, rounded), c64(-80.603_352_447_576_53, 34.106_568_022_105_606)),
            ((60.2, 6.0, 0.1, exact), c64(-31.439_924_608_456_188, 11.563_686_254_813_225)),
            ((50.75, -1.5, 0.0, exact), c64(-6.482_448_890_776_023, 0.707_106_781_188_149_2)),
        ],
    );
    // Pfaff fails only at the residual check.
    let expected = c64(1.912_759_452_706_384e281, 0.0);
    assert_close(eval_jacobi(2.25, 0.25, 19.0, exact), expected, 4e-13, exact);

    // Arb where the rounded shift costs more than 1e-12.
    let z = c64(-0.99988, -3e-5);
    let expected = c64(0.030_092_314_808_760_37, 0.144_361_287_130_095_9);
    assert_close(eval_jacobi(129.9, -0.7, 0.0, z), expected, 1e-13, z);
}

#[test]
fn test_eval_gegenbauer_complex_ulps_from_minus_one() {
    // Arb at the exact binary64 inputs, where (1 - z) / 2 is within 1e-15 of 1 (#3754).
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        1e-15,
        &[
            ((0.5, 1.5, c64(-0.999_999_999_999_999_6, 0.0)), c64(-716_770_142_402_853.1, 0.0)),
            ((0.5, 1.5, c64(-1.000_000_000_000_000_4, 0.0)), c64(716_770_142_402_811.6, 1.875)),
        ],
    );

    // Arb where the rounded shift costs more than 1e-12.
    let z = c64(-1.00016, -2e-5);
    let expected = c64(-14.997_109_367_418_76, 12.333_779_495_876_09);
    assert_close(eval_gegenbauer(257.3, 0.5, z), expected, 1e-13, z);
}

#[test]
fn test_eval_complex_large_shape_past_minus_one() {
    // Arb at the exact binary64 inputs (#4461)
    xsref::assert_cases(
        |(n, a, b, z)| eval_jacobi(n, a, b, z),
        2e-13,
        &[
            (
                (2.96, 7.907, 140.9, c64(-1.43, -0.07407)),
                c64(2.893_131_455_139_541_2e72, 1.270_388_746_006_054e72),
            ),
            (
                (3.03, 196.5, 141.0, c64(-1.26, 0.3275)),
                c64(-998_403.137_547_402_3, 1_002_349.857_847_449_4),
            ),
            // An integer alpha + n, and so an integer balance of the 2F1 (#4848)
            (
                (19.5, 23.5, 170.0, c64(-1.1, -0.34)),
                c64(2.075_344_731_950_058e78, -1.076_408_059_171_992_6e77),
            ),
            (
                (10.5, 15.5, 223.0, c64(2.8, 1.8)),
                c64(5.229_168_015_290_46e18, 3.437_316_441_553_148_3e19),
            ),
        ],
    );
    xsref::assert_cases(
        |(n, a, b, z)| eval_sh_jacobi(n, a, b, z),
        2e-13,
        &[
            (
                (2.96, 7.907, 140.9, c64(-0.215, -0.03704)),
                c64(2.895_630_136_757_841_4e72, 1.260_337_848_026_648_5e72),
            ),
            (
                (3.03, 196.5, 141.0, c64(-0.13, 0.1638)),
                c64(-998_224.733_459_199_1, 1_002_680.119_457_783_4),
            ),
        ],
    );
    let z = c64(-1.03, -0.3968);
    let expected = c64(3_356_251.560_816_343_4, -3_367_864.550_978_423);
    assert_close(eval_gegenbauer(1.387, 95.69, z), expected, 2e-13, z);
    let z = c64(-1.373, -0.05);
    let expected = c64(12_058.890_853_784_75, -44_885.463_631_587_634);
    assert_close(eval_gegenbauer(2.445, 46.52, z), expected, 1e-16, z);
    // The complex left connection replaces the degree recurrence, which amplifies the errors of its
    // starting values.
    let z = c64(-1.45, 0.07);
    let expected = c64(3.525_871_810_428_574_5e49, -5.882_219_030_570_86e48);
    assert_close(eval_jacobi(48.7, 80.0, 110.4, z), expected, 5e-16, z);
    // The recurrence amplifies by about 110 here too.
    let z = c64(-1.01, 0.126);
    let expected = c64(3.476_638_639_972_941e18, 1.014_839_247_988_773_6e18);
    assert_close(eval_gegenbauer(55.07, 7.82, z), expected, 5e-16, z);

    // Rounding n + β in the connection, the recurrence steps or the binomial costs up to hundreds
    // of ulps.
    let z = c64(-1.086, -0.1188);
    let expected = c64(-1.247_799_389_273_034_4e49, 5.541_494_425_105_433e48);
    assert_close(eval_gegenbauer(1.513, 98.77, z), expected, 5e-16, z);
    let z = c64(-1.265, -0.0281);
    let expected = c64(2.010_735_127_829_628e36, -1.531_081_124_080_921e36);
    assert_close(eval_jacobi(42.64, 125.0, 61.11, z), expected, 5e-16, z);
    let z = c64(-0.1436, 0.1635);
    let expected = c64(-4_385_084_550_347_514.5, -356_004_971_269_978.2);
    assert_close(eval_sh_jacobi(16.3, 26.08, 38.81, z), expected, 5e-16, z);
    let z = c64(-1.074, -0.2066);
    let expected = c64(4.624_399_966_864_186e26, 3.405_097_913_662_002e26);
    assert_close(eval_gegenbauer(64.65, 9.508, z), expected, 5e-16, z);
    let z = c64(-1.205, -0.2503);
    let expected = c64(3_547_482_776_915.786, 269_813_114_260.859_65);
    assert_close(eval_jacobi(32.85, -0.1761, 6.473, z), expected, 5e-16, z);
    let z = c64(-1.077, 0.2484);
    let expected = c64(3.578_929_869_345_398e33, -1.309_764_461_951_290_5e34);
    assert_close(eval_jacobi(85.8, 116.8, 7.993, z), expected, 5e-16, z);
    let z = c64(-0.1592, -0.1792);
    let expected = c64(1.202_353_047_780_567_9e32, 5.041_141_228_700_687e31);
    assert_close(eval_sh_jacobi(62.53, 64.4, 4.031, z), expected, 5e-16, z);

    // Negative degrees recur from the reflected degree -n - α - β - 1, but keep the binomial of n.
    let z = c64(-1.2, 0.125);
    let expected = c64(1_631_906.200_533_855, -662_359.170_567_619);
    assert_close(eval_jacobi(-26.5, 1.0, 0.25, z), expected, 5e-16, z);
    let z = c64(-1.205, -0.2503);
    let expected = c64(-4_690_091_479_103.72, -2_393_550_366_924.097_7);
    assert_close(eval_jacobi(-41.25, 1.0, 6.5, z), expected, 5e-16, z);
    let z = c64(-1.01, 0.126);
    let expected = c64(1.259_302_571_102_931_1e19, 3.675_934_736_370_184e18);
    assert_close(eval_gegenbauer(-70.71, 7.82, z), expected, 1e-15, z);

    // Pfaff terminates at t^q (1 + q - q/t), where rounding w costs 9.3e-10 (Arb).
    let q = 2f64.powi(-20);
    let z = c64(-1.0 + 2.0 * q - 2.0 * q * q + f64::EPSILON / 2.0, q / 8.0);
    let expected = c64(0.003_891_006_602_750_905_4, 0.062_256_104_885_372_32);
    assert_close(eval_jacobi(q, 0.0, 1.0 - q, z), expected, 1e-14, z);

    // The direct 2F1 is 1 - (1 - q) w here, which cancels at the rounded w.
    let q = 2f64.powi(-28);
    let z = c64(-1.0 - 2.0 * q - f64::EPSILON, 2f64.powi(-33));
    let expected = c64(-1.660_115_418_096_793e-8, 0.009_947_183_917_558_094);
    assert_close(eval_jacobi((1.0 - q) / 2.0, -1.5, q / 2.0 - 1.0, z), expected, 1e-14, z);

    // Here the direct 2F1 is 1 + nw/(alpha + 1), next to its zero.
    let n = 0.75 * (1.0 - q);
    let z = c64((1.0 - 1.5 / n).next_down(), f64::EPSILON);
    let expected = c64(-7.825_859_140_343_324e-9, 8.943_839_022_294_998e-9);
    assert_close(eval_jacobi(n, -1.75, -0.25 - n, z), expected, 1e-14, z);

    // Rounding c - a to -1 gives an Euler polynomial whose linear factor cancels.
    let q = 2f64.powi(-26);
    let p = 2.0 * q;
    let n = p.next_up();
    let z = c64(-1.0 - 9.0 * q / 4.0 - f64::EPSILON, q / 4.0);
    let expected = c64(-549_219_314_929_275.56, 439_375_438_761_163.3);
    assert_close(eval_jacobi(n, -2.0 - p, 1.0 - q * (1.0 + p), z), expected, 1e-14, z);
}

#[test]
fn test_eval_complex_negative_integer_degree_past_minus_one() {
    // Arb: zero, as the normalization 1/Γ(n + 1) vanishes.
    let z = c64(-1.2, -0.1);
    assert_eq!(eval_jacobi(-40.0, 0.5, 3.3, z), c64(0.0, 0.0));
    assert_eq!(eval_gegenbauer(-40.0, 0.3, z), c64(0.0, 0.0));
}

#[test]
fn test_eval_chebyshev_u_complex_ulps_from_minus_one() {
    // Arb at the exact binary64 input, where (1 - z) / 2 is within 1e-15 of 1 (#3754).
    let expected = c64(0.883_883_476_483_184_4, 23_726_566.406_062_9);
    let z = c64(-1.000_000_000_000_000_4, 0.0);
    assert_close(eval_chebyshev_u(0.25, z), expected, 1e-15, z);
}

#[test]
fn test_eval_chebyshev_s_complex_ulps_from_minus_two() {
    // Arb at the exact binary64 input, where (1 - z / 2) / 2 is within 1e-15 of 1 (#3754).
    let expected = c64(0.883_883_476_483_184_4, 23_726_566.406_062_9);
    let z = c64(-2.000_000_000_000_001, 0.0);
    assert_close(eval_chebyshev_s(0.25, z), expected, 1e-15, z);
}

#[test]
fn test_eval_jacobi_left_connection() {
    // Arb at the exact binary64 inputs. The first pair straddles the cancellation guard.
    let inputs = [
        (38.79, 4.74, 2.885, -0.9922),
        (6.074, 6.118, 3.004, -0.9265),
        // The geometric tail starts within the series budget even though n + a + b + 1 > 53.
        (78.5, 0.5, 6.25, -0.975),
        // Here (n + a + b + 1) / 2 just exceeds the series budget.
        (71.7, 25.0, 8.4, -0.929),
        // The unscaled singular power overflows.
        (15.9, -0.75, 26.45, -1.0 + 1.5e-12),
    ];
    let expected = [
        -92.899_803_982_354_04,
        26.904_111_485_619_9,
        82_318.895_183_981_19,
        -67_897.893_692_735_28,
        2.093_353_501_844_203_2e307,
    ];
    assert_close(inputs.map(|(n, a, b, x)| eval_jacobi(n, a, b, x)), expected, 5e-15, inputs);
}

#[test]
fn test_eval_sh_jacobi_left_connection() {
    // Arb at the original shifted arguments.
    let inputs = [
        (34.15, 6.77, 0.8436, 4.492e-5),
        // Here 2x - 1 rounds to -1.
        (2.5, -1.0 + f64::EPSILON, 0.5, 1e-20),
    ];
    let expected = [-18.152_970_039_719_613, -3.75e9];
    assert_close(inputs.map(|(n, p, q, x)| eval_sh_jacobi(n, p, q, x)), expected, 1e-15, inputs);
}

#[test]
fn test_eval_jacobi_alpha_shift_overflow() {
    // Arb at the exact binary64 inputs.
    let input @ (n, a, b, x) = (23.75, -1.0, 22.920_776_618_947_32, -0.999_999_999_999_981_6);
    assert_close(eval_jacobi(n, a, b, x), 7.569_234_252_051_891e306, 1e-14, input);
}

#[test]
fn test_eval_jacobi_alpha_shift_complex_overflow() {
    // Arb gives -1.95e308 - 1.5i.
    let z = c64(1.3e308, 1.0);
    assert_close(eval_jacobi(1.0, -1.0, -4.0, z), c64(f64::NEG_INFINITY, -1.5), 0.0, z);
}

#[test]
fn test_eval_sh_jacobi_left_connection_overflow() {
    // Arb gives 2.723e308 at the unrounded complement.
    let p = -1.0 + f64::EPSILON;
    assert_close(
        eval_sh_jacobi(7.093, p, 19.76, 1e-16),
        f64::INFINITY,
        0.0,
        (7.093, p, 19.76, 1e-16),
    );
}

#[test]
fn test_eval_sh_jacobi_near_zero() {
    // Arb at the exact binary64 inputs, where 2x - 1 rounds to or near -1 (#3755).
    xsref::assert_cases(
        |(n, a, b, x)| eval_sh_jacobi(n, a, b, x),
        5e-15,
        &[
            ((0.5, 0.0, 0.0, 1e-17), -12.069_208_036_825_716),
            ((0.5, 0.5, 0.5, 1e-20), -4_244_131_815.783_876),
            ((1.5, 1.5, 0.25, 1e-100), 8.357_674_960_312_863e24),
            ((9.9, 1.5, -0.0023, 1e-100), 18.063_710_921_452_515),
            // (where the constant term of the endpoint expansion vanishes, as -n - b = -9)
            ((9.25, 0.1, -0.25, 1e-100), -1.948_480_584_042_65e-25),
        ],
    );
    xsref::assert_cases(
        |(n, a, b, x)| eval_sh_jacobi(n, a, b, x),
        2e-15,
        &[
            ((0.5, 0.0, 0.0, c64(1e-17, 0.0)), c64(-12.069_208_036_825_716, 0.0)),
            ((2.5, 0.5, 0.5, c64(1e-12, 0.0)), c64(-291_026.181_646_766_84, 0.0)),
            // (an integer degree, which keeps the complex path)
            ((1.0, -2.0, 0.0, c64(1e-17, 0.0)), c64(-1.0, 0.0)),
        ],
    );
}

#[test]
fn test_eval_sh_chebyshev_t_complex_near_zero() {
    // Arb at the exact binary64 inputs, where 2z - 1 rounds to -1 (#3755).
    xsref::assert_cases(
        |(n, z)| eval_sh_chebyshev_t(n, z),
        1e-15,
        &[((0.5, c64(1e-17, 0.0)), c64(3.162_277_660_168_379_5e-9, 0.0))],
    );
}

#[test]
fn test_eval_sh_chebyshev_u_complex_near_zero() {
    // Arb at the exact binary64 inputs, where 2z - 1 rounds to or near -1 (#3755).
    xsref::assert_cases(
        |(n, z)| eval_sh_chebyshev_u(n, z),
        1e-15,
        &[
            ((0.5, c64(1e-16, 0.0)), c64(-49_999_999.999_999_98, 0.0)),
            ((0.5, c64(1e-17, 0.0)), c64(-158_113_883.008_418_95, 0.0)),
        ],
    );
}

#[test]
fn test_eval_jacobi_large_fractional_degree() {
    // Arb at the exact binary64 inputs.
    let inputs = [
        (500.5, 0.5, 30.0, -0.95),
        (200.5, 10.0, 30.0, -0.9),
        (100.5, 30.0, 0.25, -0.6),
        (125.75, -0.9, 3.8, -0.81),
        (74.3, 28.0, 4.7, -0.894),
        (71.7, 26.0, 9.6, -0.964),
        (106.6, 11.01, 41.01, -0.8798),
        (51.54, 32.77, 33.99, -0.809),
    ];
    let expected = [
        -3.922_928_670_070_875e22,
        -5.808_125_437_390_03e17,
        -2.685_357_285_453_618,
        2.398_350_824_858_791_7,
        0.545_297_060_553_452_1,
        -253_184.191_228_354_7,
        2.311_647_849_295_677_5e23,
        3_682_136_959_679.708,
    ];
    assert_close(
        inputs.map(|(n, a, b, x)| eval_jacobi(n, a, b, x)),
        expected,
        f64::EPSILON,
        inputs,
    );
}

#[test]
fn test_fractional_degree_large_parameters() {
    // Arb at the exact binary64 inputs (#4628).
    let actual = [
        eval_jacobi(30.5, 300.0, 250.0, -0.49),
        eval_jacobi(50.5, 700.0, 700.0, -0.4),
        eval_jacobi(83.9, 592.6, 988.8, -0.03),
        eval_jacobi(199.7, 1757.0, 851.5, -0.7),
        eval_gegenbauer(50.5, 700.5, -0.4),
        eval_gegenbauer(128.2, 836.1, -0.49),
    ];
    let expected = [
        -2.874_216_025_980_188_5e26,
        -9.449_249_612_951_4e59,
        7.218_500_826_166_705e58,
        9.599_900_501_370_833e147,
        -6.139_324_884_562_521e74,
        1.232_803_522_178_896_8e149,
    ];
    assert_close(actual, expected, 1e-12, "fractional degree with large parameters");
}

#[test]
fn test_large_fractional_degree_near_minus_one() {
    // Arb at the exact binary64 inputs, including the logarithmic limits at integer beta.
    let actual = [
        eval_jacobi(290.5, 10.0, 10.0, -0.999),
        eval_jacobi(950.5, 1.0, 5.0, -0.999_999_999),
        // Both near-root cases pass on master. Without the spread and cancellation checks, the left
        // connection regresses to relative errors of 1.04e-10 and 2.39e-15.
        eval_jacobi(90.000_000_000_000_01, 1.0, 5.0, -0.979_461_676_613_506),
        eval_jacobi(120.25, 1.0, 3.000_000_000_058_207_7, -0.981_922_535_643_885_5),
        eval_gegenbauer(289.7, 0.5, -0.9964),
        eval_gegenbauer(199.8, -0.0715, -0.9872),
        eval_sh_jacobi(121.6, 8.56, 9.03, 0.0098),
        eval_gengegenbauer(329.4, 17.24, 11.0, 0.000_288_75),
    ];
    let expected = [
        5_390_308_657_445_935.0,
        -3.085_911_995_615_839e32,
        1.533_185_266_930_527_4e-6,
        0.024_692_348_466_460_845,
        0.151_146_820_650_557_12,
        -0.000_108_529_180_807_575_96,
        47_767_502.441_720_44,
        1.793_884_329_717_341_6e-186,
    ];
    assert_close(actual, expected, f64::EPSILON, "large fractional degree near -1");
}

#[test]
fn test_eval_jacobi_fractional_real_interior() {
    // Arb at the exact binary64 inputs.
    let actual = [
        eval_jacobi(45.78, 7.48, 0.0, 0.838),
        eval_jacobi(3.5, -0.44, 1.18, -0.853),
        eval_jacobi(3.4, 4.15, 0.57, -0.724),
        eval_gegenbauer(6.15, 0.72, -0.946),
        eval_gegenbauer(8.37, -0.48, -0.726),
        eval_gegenbauer(44.89, 3.5, -0.683),
        eval_jacobi(1.6, 2.4, 2.8, -0.78),
        eval_sh_jacobi(4e-5, 0.14, 6.82, 0.2775),
        eval_gegenbauer(1.95, 3.26, -0.43),
    ];
    let expected = [
        2.008_108_903_164_181_7,
        0.052_766_512_104_258_04,
        -0.010_591_772_955_283_104,
        1.010_041_128_933_082_2,
        -0.024_522_479_506_912_83,
        2_601.267_891_269_378_7,
        6.861_068_722_382_966,
        0.958_866_592_406_462_2,
        1.392_038_214_728_164_5,
    ];
    assert_close(actual, expected, 1e-13, "Jacobi and Gegenbauer interior points");
}

#[test]
fn test_eval_sh_legendre_fractional_real() {
    // Arb with the exact shifted arguments.
    let inputs = [(100.5, 1e-20), (100.5, DENORM_MIN), (8.118, 0.1116)];
    let expected = [-11.353_165_499_240_074, -233.657_088_085_599_33, -0.005_216_649_363_259_922];
    assert_close(inputs.map(|(n, x)| eval_sh_legendre(n, x)), expected, 1e-13, inputs);
}

#[test]
fn test_hyp2f1_inverse_near_integer_difference() {
    // Arb. The 2F1 have b - a within 2^-42 of an integer, and |z| = 2 and |3 + 1.5i|.
    let input @ (n, a, b, z) = (-50.25, 129.625, -15.124_999_999_999_773, c64(5.0, 0.0));
    let p = eval_jacobi(n, a, b, z);
    assert_close_atol([p.re, p.im], [1.775_279_186_045_572_3e-53, 0.0], 1e-14, 0.0, input);
    let input @ (n, a, z) = (-27.772_528_979_698_194, 53.272_528_979_698_31, c64(-5.0, -3.0));
    let p = eval_gegenbauer(n, a, z);
    let expected = [2.870_025_555_962_445e-47, 5.562_995_179_391_358e-48];
    assert_close([p.re, p.im], expected, 3e-14, input);
    // Arb, through 2F1(-4.75, 75.25 + 2^-14; 5; -1.25 + 0.125i).
    let input @ (n, a, b, z) = (4.75, 4.0, 65.5 + 2.0_f64.powi(-14), c64(3.5, -0.25));
    let p = eval_jacobi(n, a, b, z);
    assert_close([p.re, p.im], [46_378_333.489_432_625, -21_618_873.609_213_23], 1e-14, input);
    // Arb, through 2F1(9.193..., 37.193...; 44.8125; -2.85 + 1.42i), relative to the norm.
    let input @ (n, a, b, z) = (
        -9.193_099_974_568_938,
        43.8125,
        1.573_699_960_092_971_5,
        c64(6.697_271_243_955_635, -2.845_486_517_590_717_6),
    );
    let expected = c64(2.147_802_865_792_594_8e-16, -1.584_982_913_143_189e-17);
    assert_close_atol(eval_jacobi(n, a, b, z), expected, 0.0, 1e-13 * expected.norm(), input);
}

#[test]
fn test_hyp2f1_inverse_regrowing_terms() {
    // Arb, through 2F1(-2.382, 100.522; 55.53; 1.1225 - 0.0075i) (#3284).
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        2e-13,
        &[(
            (2.382, 54.53, 42.61, c64(-1.245, 0.015)),
            c64(-59_544.162_683_223_5, -116_189.463_960_894_41),
        )],
    );
}

#[test]
fn test_jacobi_negative_hyp2f1_lower_parameter() {
    // Arb, through 2F1(0.125, 250; -2.75; 0.8125).
    let input @ (n, a, b, z) = (-0.125, -3.75, 252.875, c64(-0.625, 0.0));
    let p = eval_jacobi(n, a, b, z);
    assert_close_atol([p.re, p.im], [-5.852_681_235_149_044e189, 0.0], 1e-14, 0.0, input);
}

#[test]
fn test_jacobi_real_polynomial_negative_alpha() {
    // Arb, through binom(n + alpha, n) 2F1(-n, n + alpha + beta + 1; alpha + 1; 1/2). The error is
    // that of `eval_jacobi`, not of `hyp2f1`: the binomial factor and `n + alpha + beta + 1`.
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-14,
        &[((6.0, -1.015_333_058_407_334_6, -2.25, 0.0), -0.036_192_835_872_582_27)],
    );
}

#[test]
fn test_jacobi_complex_integer_degree_negative_parameters() {
    // Arb at the exact binary64 inputs (#3980). Check the small components separately.
    let p = eval_jacobi(83.0, -765.7, -122.9, c64(-0.809, -0.0));
    let q = eval_sh_jacobi(79.0, -39.99, 2.0, c64(0.68, 0.01));
    let s = eval_sh_jacobi(15.0, 0.0, -1.0 - 1e-14, c64(1e-14, 1e-15));
    let c = eval_gegenbauer(63.0, -88.1, c64(-0.064, -4e-7));
    let near_zero = eval_gegenbauer(2.0, -1.2, c64(0.0, 2.5_f64.sqrt()));
    assert_close_atol(
        [p.re, p.im, q.re, q.im, s.re, s.im, c.re, c.im, near_zero.re, near_zero.im],
        [
            -667_416_034_393_165.0,
            0.0,
            6.580_801_897_974_128e-11,
            -2.111_498_264_390_604_2e-11,
            1.506_661_338_146_037_8e-13,
            1.499_999_999_996_590_5e-14,
            7.546_701_177_694_913e25,
            2.404_179_568_046_55e21,
            1.216_554_858_565_853e-16,
            0.0,
        ],
        1e-14,
        0.0,
        "Jacobi and Gegenbauer with negative parameters",
    );
}

#[test]
fn test_jacobi_fractional_degree_near_negative_integer_alpha() {
    // Arb at the exact binary64 inputs, including a pole offset lost entirely in n + alpha.
    assert_close(
        [
            eval_jacobi(20.5, -4.0 + 1e-15, 0.0, 0.0),
            eval_jacobi(6.1, -54.0 + 4e-12, 0.25, -0.97),
            eval_sh_jacobi(42.5, -4.0 - 1e-12, 0.625, 0.1),
            eval_gengegenbauer(42.5, -3.0 - 1e-12, 1.0, 0.1),
            // Gamma(n) overflows. The last two also have integral n + beta.
            eval_jacobi(200.5, -3.0 + 1e-12, 0.0, 0.0),
            eval_sh_jacobi(172.5, -4.0 + 1e-14, 5.0, 0.05),
            eval_jacobi(200.5, -4.0 + 1e-12, 1.5, 0.75),
            eval_sh_jacobi(200.5, -3.0 + 1e-14, 0.5, 0.5),
            // Both alpha and n + alpha lose a pole offset. Keep the endpoint retry.
            eval_jacobi(1.0_f64.next_up(), (-4.0_f64).next_up(), 0.25, 1.0),
            // The normalization also loses a pole offset in 2n + p - 1.
            eval_gengegenbauer(1.500_000_000_000_000_4, -13.999_999_999_999_998, 1.0, 0.875),
        ],
        [
            -0.024_993_592_626_953_616,
            -0.003_570_617_956_237_847,
            -0.092_854_057_634_008_46,
            2.796_816_888_484_225_7e-25,
            -0.019_971_357_709_546_216,
            94.941_616_067_155_56,
            0.000_774_360_995_795_413_7,
            -0.021_911_214_504_602_576,
            -2.0,
            -4.651_374_844_385_547e-29,
        ],
        5e-14,
        "fractional degree near a pole of Gamma(alpha + 1)",
    );

    // B(alpha + 1, n) and the unscaled 2F1 overflow, respectively.
    assert_close(
        [
            eval_jacobi(5000.5, -160.999, 0.0, 0.999),
            eval_jacobi(100_000.5, -50.0 + 1e-12, 37.0, -0.999_999_99),
        ],
        [1.188_584_972_626_994_7e-267, -6.795_021_469_030_22e163],
        1e-12,
        "scaled Jacobi product",
    );

    // The upper parameter exceeds the recurrence range, so the fallback keeps the NaN from 2F1.
    assert_nan(|(n, a, b, x)| eval_jacobi(n, a, b, x), &[(24.5, -3.0 + 1e-12, 1e15, 0.0)]);

    // Rounding the second upper parameter to zero would give 1.18e-18 instead of 1.75e-187.
    let a = -2.999_999_999_999_999;
    assert!(eval_jacobi(12.5, a, -10.5, (-1.0_f64).next_up()).abs() < 1e-100);
    // Arb, one step lower in beta, where the parameter doubles
    let y = eval_jacobi(12.5, a, (-10.5_f64).next_down(), 2.0);
    assert_close(y, -8.989_491_521_573_67e-16, 1e-14, "tiny upper parameter");
    // Rounding the upper parameter to one perturbs c - upper away from its exact value -3.
    assert!(eval_jacobi(12.5, a, -9.5, (-1.0_f64).next_up()).abs() < 1e-100);
    // Arb, where c - upper rounds back to -9, but Pfaff would retain the spurious offset
    let y = eval_jacobi(12.5, a, -3.5, (-1.0_f64).next_up());
    assert_close(y, -1.724_609_116_014_768_3e-55, 1e-14, "integral n + beta");
}

#[test]
fn test_eval_jacobi_fractional_degree_at_negative_integer_alpha() {
    // Arb at the exact inputs, with the limit at an integer alpha
    let near = (-2.0_f64).next_up();
    assert_close(
        [
            eval_jacobi(1.7, -4.0, 4.58, 0.4),
            eval_jacobi(-1.3, near, 0.3, 0.2),
            // n + β <= -1, and at the left endpoint
            eval_jacobi(1.7, -4.0, -4.58, 0.4),
            eval_jacobi(1.7, -4.0, -0.5, -1.0),
        ],
        [
            0.541_980_496_769_884_8,
            0.159_999_999_999_999_96,
            0.082_195_365_022_406_66,
            0.236_541_491_954_446_76,
        ],
        1e-14,
        "real",
    );
    assert_close(
        [
            eval_jacobi(1.7, -4.0, 4.58, c64(0.4, 0.5)),
            eval_jacobi(-1.3, near, 0.3, c64(0.2, -0.7)),
            // both α and β at integers
            eval_jacobi(1.1, -4.0, 2.0, c64(-0.99, -0.03)),
        ],
        [
            c64(-0.789_458_580_789_371_9, 0.911_328_442_406_959_8),
            c64(0.037_499_999_999_999_86, 0.280_000_000_000_000_1),
            c64(-189.322_873_400_873_6, 118.124_485_263_825_4),
        ],
        1e-14,
        "complex",
    );
}

#[test]
fn test_eval_sh_jacobi_fractional_degree_at_negative_integer_alpha() {
    // Arb at the exact inputs, with the limit at an integer alpha
    assert_close(
        [
            eval_sh_jacobi(2.7, -3.0, 1.2, 0.4),
            eval_sh_jacobi(-2.2, (-2.0_f64).next_down(), 1.4, 0.7),
            // 2t - 1 rounds to -1.
            eval_sh_jacobi(3.3, (-2.0_f64).next_up(), -1.5, 1e-20),
            // Rounding 1 - t would lose five digits.
            eval_sh_jacobi(300.5, -3.0, 0.0, 1e-6),
        ],
        [
            -1.119_773_301_176_778_3,
            0.072_006_635_334_212_95,
            0.031_391_315_748_307_724,
            -0.309_779_802_084_482,
        ],
        1e-14,
        "x in [0, 1]",
    );
    // on the cut, next to its end
    let y = eval_sh_jacobi(-8.7, -3.0, 5.72, c64(-2e-20, 0.0));
    let expected = c64(2.740_903_512_144_290_6e107, 3.313_183_198_690_855e107);
    assert_close(y, expected, 1e-13, "cut");
}

#[test]
fn test_eval_gengegenbauer_fractional_degree_at_negative_integer_alpha() {
    // Arb at the exact inputs
    assert_close(
        [
            eval_gengegenbauer(4.31, 0.8, 2.8, 0.02),
            eval_gengegenbauer(-2.7, 1.1, 4.1, 0.1),
            eval_gengegenbauer(2.5, 1.0, 4.0, 0.2),
        ],
        [-0.371_054_780_338_997_25, 845.033_374_549_748_5, -5.533_536_168_271_353],
        1e-14,
        "real",
    );
    // The rounded parameters lose the distance to a pole, in the third one two of them.
    assert_close(
        [
            eval_gengegenbauer(1.2, 0.7, 19.7, c64(0.4, 1.3)),
            eval_gengegenbauer(-2.1, 0.1, 7.1_f64.next_down(), c64(0.001, 0.001)),
            eval_gengegenbauer(0.2, -5.2, 9.8, c64(0.001, 0.001)),
            eval_gengegenbauer(-8.3, -3.999_999_999_999_998, 3.0, c64(0.0, 0.01)),
        ],
        [
            c64(-5.442_525_153_249_189, 19.763_466_139_185_17),
            c64(1.544_463_120_815_772e15, 1.814_780_160_380_814_8e16),
            c64(7.093_631_399_673_502e19, -5.328_588_483_716_927_5e19),
            c64(-203_008_501.511_481_8, -142_571_830.963_723_1),
        ],
        5e-14,
        "complex",
    );
}

#[test]
fn test_gengegenbauer_inexact_alpha_near_pole() {
    // Arb at the exact inputs. Both p - q and 2t - 1 round.
    assert_close(
        eval_gengegenbauer(42.5, -3.0 - 1e-12, 1.000_000_000_000_000_2, 0.1),
        2.796_816_888_484_224_3e-25,
        5e-14,
        "inexact p - q",
    );
}

#[test]
fn test_gengegenbauer_near_pole_high_degree() {
    // Arb, past the overflow of the unnormalized recurrence
    assert_close(
        eval_gengegenbauer(536.0, -296.999_999_999_999, -38.88, -0.907),
        6.289_810_708_238_738e92,
        1e-13,
        "p next to -297",
    );
}

#[test]
fn test_jacobi_integer_degree_near_negative_integer_alpha() {
    let ulp = 2.0_f64.powi(-50);
    let (n, b, x) = (20, 1.0, 0.9585);
    // Arb, using the exact binary64 inputs.
    xsref::assert_cases(
        |a| [eval_jacobi(n, a, b, x), eval_jacobi(f64::from(n), a, b, x)],
        1e-14,
        &[
            (-8.0 + 2.0 * ulp, [3.700_810_803_933_901e-9; 2]),
            (-8.0 + 11.0 * ulp, [3.700_810_803_914_124_4e-9; 2]),
            (-8.0 + 113.0 * ulp, [3.700_810_803_689_987_8e-9; 2]),
            (-7.0 + 2.0 * ulp, [-8.778_265_934_137_324e-8; 2]),
            (-6.0 + 2.0 * ulp, [1.614_830_260_535_902_6e-6; 2]),
        ],
    );
    // Arb, through DLMF 18.5.8.
    let jacobi = |(n, a, b, x)| [eval_jacobi(n, a, b, x), eval_jacobi(f64::from(n), a, b, x)];
    xsref::assert_cases(
        jacobi,
        1e-14,
        &[
            ((40, (-9.0_f64).next_down(), -33.0, 0.87), [-4.873_278_164_586_904e-25; 2]),
            (
                (20, (-7.0_f64).next_up(), (-15.0_f64).next_down(), -0.34),
                [-4.037_419_839_933_155e-21; 2],
            ),
            ((90, -30.000_002, -81.0, -0.15), [1.871_619_989_823_579_3e-58; 2]),
            ((10, -3.000_000_1, -8.0, 0.13), [-3.257_314_520_253_844_6e-11; 2]),
            // arb.jacobi_p with a subnormal binomial for both degree types
            ((1040, -519.999_999_9, -950.1, 1.5), [-1.853_048_804_280_907_2e-240; 2]),
        ],
    );
    xsref::assert_cases(
        jacobi,
        1e-12,
        &[
            ((132, (-69.0_f64).next_up(), 20.0519, -0.2544), [2.873_422_192_566_884_4e-3; 2]),
            (
                (132, (-69.0_f64).next_up(), 20.0_f64.next_up(), -0.2544),
                [-2.114_013_345_725_363e-3; 2],
            ),
        ],
    );
}

#[test]
fn test_jacobi_integer_degree_negative_alpha() {
    // Arb, through DLMF 18.5.8.
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-13,
        &[
            ((11, -5.0, -7.999_999_999, -0.9144), 7.066_234_347_764_425e-13),
            ((50, -20.0, -30.5, 0.3), 4.225_092_107_956_511e-16),
            ((25, (-20.0_f64).next_up(), -1.1087, 0.0), 7.826_166_076_126_141e-5),
            ((143, -139.4, 39.5, -0.1), -12_164_260.661_558_023),
            ((11, -11.32, 2.2, 0.6), -0.138_761_298_471_415_16),
            ((0, -3.0, 5.0, 0.3), 1.0),
            ((200, -201.0, 3.0, 0.5), 2.370_370_370_370_370_2),
            ((150, -170.0, -20.5, 0.75), 5.850_264_252_315_372e22),
            // where the recurrence underflows
            ((1500, -1501.75, 0.5, -0.99), 71.526_848_863_883_67),
        ],
    );
    // arb.jacobi_p at the binary64 inputs
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-15,
        &[
            ((45, -19.59, -2.5, 0.442), -1.410_385_674_743_830_4e-7),
            ((35, -17.15, 4.128, 0.5181), -3.662_753_583_868_113e-6),
            ((21, -17.66, 1.804, 1.111), -4.546_234_913_134_021_5e-6),
            ((48, 4.237, -18.06, -0.4738), 3.763_594_679_063_364_5e-6),
            // Near x = -1 with β just below a negative integer
            ((50, -8.25, -6.000_01, -0.999_99), 1.050_738_996_182_918_7e-13),
            ((51, -8.25, -6.000_01, -0.999_99), -9.272_038_349_955_518e-14),
            ((120, -4.23, -4.000_01, -0.999_99), 3.156_884_454_132_997_6e-13),
            (
                (50, -19.56, (-2.0_f64).next_down(), (-1.0_f64).next_up()),
                1.812_609_019_810_126_7e-19,
            ),
            // Keep the repeat when the scaled 2F1 cannot bound cancellation tightly enough.
            ((110, (-18.0_f64).next_down(), 2.5, 0.44), 6.342_339_805_803_061e-7),
            // The reflected binomial is subnormal but the product is normal.
            ((1050, -950.1, -525.2, -2.0), -2.098_985_655_984_692e-176),
        ],
    );
    // above the degree limit of the real-degree recurrence
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-12,
        &[
            ((100_001, -2.0, 0.0, 1.000_000_000_001), 1.252_319_997_266_373_1e-15),
            ((100_003, -2.0, 0.0, -0.999_999_999_999), -0.995_006_107_488_180_5),
        ],
    );
    // Arb at the binary64 inputs for x < -1 with -n <= n + α + β + 1 < 0, also for real degrees.
    xsref::assert_cases(
        |(n, a, b, x)| [eval_jacobi(n, a, b, x), eval_jacobi(f64::from(n), a, b, x)],
        1e-14,
        &[
            ((80, -152.7, 0.0, -1.5), [1_621_457.462_914_411; 2]),
            ((100, -189.7, -2.5, -1.2), [-1.435_360_933_715_000_6; 2]),
            ((200, -379.7, 2.5, -1.5), [2.278_304_483_898_417e17; 2]),
            ((740, -932.8, -188.9, -1.25), [2.592_314_971_001_754e-98; 2]),
            ((821, -1047.5, -261.6, -6.03), [-5.517_949_269_677_359e297; 2]),
            ((943, -1037.5, -314.5, -1.6), [-9.791_302_402_123_619e-108; 2]),
            ((971, -983.3, -37.58, -1.026), [1.217_116_587_886_898_7e-62; 2]),
            ((990, -1093.0, -317.5, -1.5), [3.450_139_267_669_990_5e-129; 2]),
        ],
    );
    // Both recurrences underflow, and agree on a wrong value.
    let case = ((1800.0, -1945.5, -800.0, -2.3), -2.947_478_558_495_76e-46);
    xsref::assert_cases(|(n, a, b, x)| eval_jacobi(n, a, b, x), 1e-14, &[case]);
}

#[test]
fn test_jacobi_factor_out_of_range() {
    // 2t - 1 rounds, near -1 (Arb)
    for (p, want) in [
        ((30.0, 3e25, -1.0, 3e-17), 1.598_139_877_818_077_9e236),
        ((7.0, -7.5, -7.0, 3e-17), -4.581_166_992_187_501e-117),
    ] {
        assert_close(eval_sh_jacobi(p.0, p.1, p.2, p.3), want, 1e-14, p);
    }

    // A binomial, 2F1 or power overflows, underflows or fails, but not the product (Arb).
    let cases = [
        ((13, -14.0, -12.0, -1.0042), -7.355_827_511_386_253e-33),
        ((16, -21.0, -11.0, -1.0002), -1.364_772_510_498_196_7e-41),
        ((203, -116.1, 85.0, 12.5), 3.113_369_638_510_293_8e268),
        ((219, -173.0, -21.0, 1.024), 3.233_062_044_357_281_3e-301),
        ((853, -98.0, -21.0, 1.512), 1.637_499_242_841_690_1e302),
        // or a factor overflows and the product underflows
        ((1057, -508.0, -12.0, 1.01), 0.0),
        // or a few steps of the recurrence overflow
        ((203, -162.25, -44.75, -7e102), -1.061_511_685_694_226_7e262),
    ];
    xsref::assert_cases(|(n, a, b, x)| eval_jacobi(n, a, b, x), 1e-14, &cases);
    xsref::assert_cases(|(n, a, b, x)| eval_jacobi(f64::from(n), a, b, x), 1e-14, &cases);
    let case = ((509.0, -303.5, 6.0, -0.7), -4.890_729_163_354_178e254);
    xsref::assert_cases(|(n, a, b, x)| eval_sh_jacobi(n, a, b, x), 1e-14, &[case]);
    let cases = [
        ((1205, -1769.5, -882.0, 1.0), 5.217_969_963_567_755e59),
        ((544, -423.0, -222.0, 3.258), 7.725_043_258_451_025e237),
        ((1207, -1236.87, -533.0, 1.0), -2.882_801_376_924_434e-295),
        ((179, -135.0, -135.0, -1.5e145), f64::NEG_INFINITY),
        ((16, -15.0, -3.0, 1.0), 0.0),
    ];
    xsref::assert_cases(|(n, p, q, x)| eval_gengegenbauer(n, p, q, x), 1e-14, &cases);
}

#[test]
fn test_jacobi_integer_degree_negative_beta() {
    // Arb, through DLMF 18.5.8.
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-13,
        &[
            ((187, 33.0, -141.000_000_001, 0.0782), -9.767_407_661_511_454e-7),
            ((148, 4.389, -42.0, 0.6114), -0.042_615_624_813_393_6),
            ((40, 2.5, -30.0, -0.5), 2.035_980_458_666_361_7e-10),
            ((45, 2.834, -34.29, 0.6211), -0.262_292_162_620_441_3),
            ((124, 37.0, -63.000_000_001, -0.9908), -2.657_440_652_565_834_7e-47),
            ((50, -0.5, -2.5, 0.999_99), 0.077_686_727_220_717_37),
            ((56, -0.9, -1.1, 0.36), -0.009_263_006_511_735_13),
            ((50, -0.378, -1.622, 0.5), 0.014_628_230_200_091_649),
            ((52, 3.626, -5.626, -0.996), -2.018_506_493_641_089e-8),
            (
                (3, -0.999_999_999_999_989_3, -1.999_999_999_999_989_3, 0.125),
                -0.138_427_734_375_001_76,
            ),
            (
                (1001, -0.999_999_999_999_829_5, -1_001.000_000_000_000_2, 0.9996),
                1.806_637_951_256_616e-16,
            ),
        ],
    );
    // near x = -1, where the recurrence amplifies its rounding errors for β < -1
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-12,
        &[((17, -0.0678, -1.9322, -0.9672), -0.006_304_172_809_431_780_5)],
    );
    // leading coefficient (n + α + β + 1)_n / (2^n n!) > 0 times x^3 (DLMF 18.3)
    let input @ (n, a, b, x) = (3, 0.5, -1.75, f64::NEG_INFINITY);
    assert_close(eval_jacobi(n, a, b, x), f64::NEG_INFINITY, 0.0, input);
}

#[test]
fn test_sh_jacobi_integer_degree_negative_alpha() {
    // Arb, through DLMF 18.5.8.
    xsref::assert_cases(
        |(n, a, b, x)| eval_sh_jacobi(n, a, b, x),
        1e-13,
        &[
            ((143, -139.4, 39.5, 0.45), -12_164_260.661_558_004),
            ((50, -20.0, -30.5, 0.65), 4.225_092_107_956_509_6e-16),
            ((30, -40.0, 2.0, 0.3), 757_650.941_139_999_9),
            ((200, -241.0, 39.0, -0.2), -5.848_762_430_451_228e28),
        ],
    );
    // Arb at t < 0, with an exact and a rounded 2t - 1, and -n <= n + α + β + 1 < 0, also for
    // real degrees
    xsref::assert_cases(
        |(n, a, b, t)| [eval_sh_jacobi(n, a, b, t), eval_sh_jacobi(f64::from(n), a, b, t)],
        1e-13,
        &[
            ((80, -152.7, 0.0, -0.25), [1_621_457.462_914_411; 2]),
            ((100, -189.7, -2.5, -0.1), [-1.435_360_933_714_675_8; 2]),
        ],
    );
}

#[test]
fn test_eval_jacobi_binom_overflow() {
    // Arb at the exact f64 inputs, where binom(n + alpha, n) or the 2F1 overflows.
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-12,
        &[
            // The 2F1 underflows.
            ((604.9, 813.7, 8.01, -0.795), -4.634_155_974_506_986e19),
            ((4.5, -0.5, 80.0, -0.9999), f64::NEG_INFINITY),
        ],
    );
}

#[test]
fn test_eval_sh_jacobi_binom_overflow() {
    // Arb at the exact f64 inputs.
    xsref::assert_cases(
        |(n, a, b, x)| eval_sh_jacobi(n, a, b, x),
        1e-12,
        &[
            // The 2F1 underflows.
            ((604.9, 813.7, 8.01, 0.1), -4.708_559_322_819_547e19),
            ((500.5, 700.0, 8.0, 0.2), 2.853_271_599_191_506_3e33),
            ((60.5, 900.0, 800.0, 0.1), f64::NEG_INFINITY),
        ],
    );
}

#[test]
fn test_eval_jacobi_factor_overflow() {
    // Arb at the exact f64 inputs, where a factor or a term of a recurrence overflows.
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-12,
        &[
            ((-2777.5, 545.8, 4.274, -0.2348), 3.473_632_696_873_307e56),
            ((2320.0, -613.3, 4.268, 19.2), f64::INFINITY),
            ((1131.0, -425.8, 5.881, 7.3e6), f64::INFINITY),
        ],
    );
    assert_eq!(eval_jacobi(1131, -425.8, 5.881, 7.3e6), f64::INFINITY);
    xsref::assert_cases(
        |(n, a, b, z)| {
            let y = eval_jacobi(n, a, b, z);
            [y.re, y.im]
        },
        1e-12,
        &[
            ((400.0, 1.5, 0.5, c64(3.0, 2.0)), [f64::NEG_INFINITY; 2]),
            (
                (1127.0, 3.34, 907.9, c64(-0.2052, 0.1586)),
                [3.727_278_380_174_632e274, 8.870_395_849_379_857e274],
            ),
            ((3.0, 10.0, -1.0, c64(-0.9753, 7.872e268)), [f64::INFINITY, f64::NEG_INFINITY]),
            ((3.0, 0.5, 0.5, c64(1e-10, 1e300)), [f64::NEG_INFINITY; 2]),
            // y^2 underflows, its product with the large alpha doesn't.
            ((8.0, 1e250, 1.5, c64(-1.0, 1e-200)), [f64::INFINITY; 2]),
        ],
    );
    // x + 1 loses this x even in double-double, so the recurrence must not form it first.
    let y = eval_jacobi(19.0, 5e38, 5e38, c64(6e-76, 8e-83));
    let arb = c64(-6.159_540_837_403_955e300, -8.212_721_116_538_607e293);
    assert!((y - arb).norm() < 1e-12 * arb.norm(), "{y}");
    // x - 1 loses the 1 here, which the large a - b then needs.
    let y = eval_jacobi(2.0, 1e300, -1e300, c64(1e300, 0.0));
    assert_eq!(y, c64(f64::INFINITY, 0.0));
}

#[test]
fn test_eval_sh_jacobi_factor_overflow() {
    // Arb at the exact f64 inputs.
    assert_eq!(eval_sh_jacobi(1131.0, -425.8, 5.881, 3.65e6), f64::INFINITY);
    assert_eq!(eval_sh_jacobi(1131, -425.8, 5.881, 3.65e6), f64::INFINITY);
    // 2x - 1 rounds to -1.
    assert_eq!(eval_sh_jacobi(1001, 0.5, 2000.5, 1e-20), f64::NEG_INFINITY);
}

#[test]
fn test_eval_gengegenbauer_factor_overflow() {
    // Arb at the exact f64 inputs, where the Jacobi polynomial and its normalization overflow.
    xsref::assert_cases(
        |(n, p, q, x)| eval_gengegenbauer(n, p, q, x),
        1e-12,
        &[
            ((1000.0, 5.0, 100.5, 1.5), 2.745_825_942_689_417_6e-54),
            ((1160.0, -11.27, -2691.0, 0.5), 2.690_258_891_604_667_7e215),
            ((-423.4, 1809.0, -0.01644, 0.05353), 1.782_832_415_385_934_2e234),
            ((1050.0, 0.31, -260.8, 1.4e264), f64::INFINITY),
        ],
    );
    assert_close(
        eval_gengegenbauer(1000, 5.0, 100.5, 1.5),
        2.745_825_942_689_417_6e-54,
        1e-12,
        1000,
    );
    let y = eval_gengegenbauer(1069.0, -116.3, 2.956, c64(0.3591, 0.501));
    let arb = c64(1.400_000_642_750_341_7e-220, 4.188_191_887_831_208e-220);
    assert!((y - arb).norm() < 1e-12 * arb.norm(), "{y}");
    // G = 0 / 0 at a negative integer degree.
    assert_nan(|(n, p, q, x)| eval_gengegenbauer(n, p, q, x), &[(-5.0, 0.5, -4.0, 0.5)]);
}

#[test]
fn test_eval_gegenbauer_binom_overflow() {
    // Arb at the exact f64 inputs.
    let (n, a) = (700.5, 300.0);
    assert_close(eval_gegenbauer(n, a, 0.1), 4.370_579_535_445_892_6e193, 1e-12, (n, a));
}

#[test]
fn test_eval_gegenbauer_factor_overflow() {
    // Arb at the exact f64 inputs, where a factor or a term of a recurrence overflows.
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        1e-12,
        &[
            ((2519.7, -450.6, 1.121), -6.395_104_943_020_357e-102),
            ((571.0, -2629.0, 1e-270), -7.714_312_359_033_801e123),
            ((10.0, 8.475e180, 0.844), f64::INFINITY),
            ((78.0, -3.188e60, 0.9347), f64::INFINITY),
        ],
    );
    assert_close(eval_gegenbauer(571, -2629.0, 1e-270), -7.714_312_359_033_801e123, 1e-12, 571);
    let y = eval_gegenbauer(1885.0, -363.1, c64(-0.2978, 0.1922));
    let arb = c64(-6.823_221_915_456_041e-152, 2.954_769_526_071_954_6e-152);
    assert!((y - arb).norm() < 1e-12 * arb.norm(), "{y}");
    let y = eval_gegenbauer(787.0, 480.9, c64(180_500.0, -436_400.0));
    assert_eq!(y, c64(f64::NEG_INFINITY, f64::INFINITY));
}

#[test]
fn test_eval_genlaguerre_factor_overflow() {
    // Arb at the exact f64 inputs, where a factor or a term overflows.
    assert_eq!(eval_genlaguerre(321.6, 10.2, -185_800.0), f64::INFINITY);
    assert_eq!(eval_laguerre(130.9, -673_100.0), f64::INFINITY);
    // (the imaginary part of an infinite L at a real argument is 0, not 0 * inf)
    let y = eval_genlaguerre(2006.0, 1.095e30, c64(-0.9, 0.0));
    assert_eq!(y, c64(f64::INFINITY, 0.0));
}

#[test]
fn test_gengegenbauer_complex_overflow() {
    let eps = f64::EPSILON;
    // Arb at the binary64 inputs. The Jacobi polynomial, the binomial, or both overflow.
    xsref::assert_cases(
        |(n, p, q, z)| {
            let y = eval_gengegenbauer(n, p, q, z);
            [y.re, y.im]
        },
        1e-14,
        &[
            ((510.0, 2.0, 1.0, c64(1.6, 0.03)), [-814_885_641.724_975_2, 90_648_222.913_351_37]),
            (
                (520.0, 1.0, 1.0, c64(1.25, -0.01)),
                [-2.265_041_667_200_013e-96, -2.914_557_579_805_939_3e-97],
            ),
            (
                (550.0, 1.0, 1.0, c64(1.75, 0.125)),
                [-4.601_476_094_479_536_4e44, -5.605_695_203_511_454e42],
            ),
            (
                (520.0, 1.0, 1.0, c64(1.75, DENORM_MIN)),
                [5.938_298_545_002_745_5e40, 1.331_564_763_571_401e-280],
            ),
            ((521.0, 1.0, 1.0, c64(0.5, 1.0)), [0.0, 9_175_699_463_560.758]),
            ((520.0, -1.0 + 2.0 * eps, eps, c64(0.5, 1.0)), [9_148_133_525_708.682, 0.0]),
        ],
    );
    assert_nan(|z| eval_gengegenbauer(1.0, 1.0, 1.0, z), &[c64(f64::NAN, 1.0)]);
    // Near p = -1 even Dd loses the cancellation, so the retry must not return a wrong value.
    let y = eval_gengegenbauer(520.0, -1.0 + eps, 1.0, c64(1.75, 0.02));
    let arb = c64(-3.819_011_873_623_784_5e40, 1.349_493_620_141_131_5e40);
    assert!(y.is_nan() || (y - arb).norm() < 1e-14 * arb.norm(), "{y}");
    // Arb rounds just below overflow. Dropping the low word before multiplying by y overflows.
    let q = 1.250_000_000_021_077_1;
    let z = c64(0.5, 3.889_367_251_184_694_4);
    assert_eq!(eval_gengegenbauer(521.0, 2.0 * q - 1.0, q, z), c64(0.0, f64::MAX));
}

#[test]
fn test_gengegenbauer_complex_inexact_shapes() {
    // At n = 1 and p = 0 the polynomial is z - q, even when q - 1 rounds (#3980).
    let q = -1.0 - f64::EPSILON;
    let z = c64(-1.0 - 5.0 * f64::EPSILON, 2.0_f64.powi(-42));
    assert_eq!(eval_gengegenbauer(1.0, 0.0, q, z), z - q);
    // Arb at n = 2, where p - q rounds.
    let y = eval_gengegenbauer(2.0, -2.0 - 2.0 * f64::EPSILON, 0.1, c64(1e8, 1e7));
    assert_close_atol(
        [y.re, y.im],
        [9_652_301_800_494_622.6, 1_999_999_978_000_000.0],
        1e-14,
        0.0,
        "generalized Gegenbauer with an inexact p - q",
    );
}

#[test]
fn test_gengegenbauer_integer_degree_negative_alpha() {
    // Arb, through DLMF 18.5.8, at α = p - q.
    xsref::assert_cases(
        |(n, p, q, x)| eval_gengegenbauer(n, p, q, x),
        1e-13,
        &[
            ((143, -98.9, 40.5, 0.45), -3.193_971_837_557_195e-36),
            ((50, -50.5, -29.5, 0.65), -1.622_419_940_810_979_4e-14),
            ((2, -6.0, 1.5, 0.3), 0.9025),
            ((150, -320.0, 7.5, 0.3), 1.627_056_160_230_485_2e36),
        ],
    );
    // Arb at t < 0 with -n <= n + α + β + 1 = n + p < 0, also for real degrees
    xsref::assert_cases(
        |(n, p, q, t)| [eval_gengegenbauer(n, p, q, t), eval_gengegenbauer(f64::from(n), p, q, t)],
        1e-13,
        &[
            ((80, -151.7, 1.0, -0.25), [2.864_501_104_021_070_3e18; 2]),
            ((200, -379.7, 1.0, -0.25), [3.509_019_926_210_542_7e46; 2]),
            ((934, -1020.75, 1.5, -0.3), [-8.355_610_063_820_335e184; 2]),
            ((1166, -1223.25, 0.5, -0.05), [-5.807_594_323_376_463e112; 2]),
        ],
    );
}

#[test]
fn test_jacobi_negative_integer_alpha() {
    // Arb, through DLMF 18.5.8.
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-13,
        &[
            ((110.0, -4.0, -3.916, 0.5), -0.001_765_388_449_655_787),
            ((7.0, -3.0, 0.5, 0.25), 0.098_305_674_036_964_77),
            ((12.0, -5.0, 2.5, -1.5), 56_466.300_363_268_61),
            ((600.0, -400.0, 0.0, 0.75), 5.188_214_730_716_603e-216),
            ((670.0, -670.0, -670.5, -3.0), 1.067_588_119_324_261_2e200),
            ((260.0, -259.0, -2.0, 33.0), 0.0),
            ((520.0, -520.0, -1.0, -7.0), 0.0),
            // α <= -(n + 1)
            ((0.0, -3.0, 5.0, 0.3), 1.0),
            ((0.0, -1.0, 5.0, 0.3), 1.0),
            ((2.0, -3.0, 5.0, 0.3), 4.5875),
            ((1024.0, -1025.0, 3.0, 0.5), 2.370_370_370_370_370_2),
            ((40.0, -60.0, 12.5, -1.5), 1_689_060_292.956_010_8),
            ((150.0, -170.0, -20.5, 0.75), 5.850_264_252_315_372e22),
            ((512.0, -1280.0, 0.0, -0.75), 4.242_391_192_711_924e162),
            // where (1 - x)/2 is rounded
            ((200.0, -281.0, 79.0, -1.8), -4.712_896_195_662_092_6e54),
            ((512.0, -641.0, 127.0, -1.499_999_999_999_999_3), 1.279_887_783_465_415_7e122),
            ((512.0, -513.0, -1.0, -0.999_999_999_999_999_9), 5.551_115_123_125_783e-17),
            ((300.0, -301.0, -150.0, -0.9), 7.006_492_321_623_852e-196),
        ],
    );
    assert_nan(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        &[(260.0, -259.0, -2.0, f64::NAN), (5.0, -6.0, 2.0, f64::NAN)],
    );
    xsref::assert_cases(
        |(n, a, b, z)| eval_jacobi(n, a, b, z),
        1e-13,
        &[
            (
                (110.0, -4.0, -3.916, c64(0.5, 0.1)),
                c64(-148.083_583_196_119_2, -254.613_424_617_611_6),
            ),
            (
                (9.0, -2.0, -6.5, c64(0.75, -0.25)),
                c64(0.020_681_851_628_978_62, 0.007_463_897_518_391_604_5),
            ),
            // α <= -(n + 1)
            ((1.0, -3.0, 0.0, c64(0.5, 0.0)), c64(-1.75, 0.0)),
            ((2.0, -5.0, 1.0, c64(0.5, 0.0)), c64(5.25, 0.0)),
            ((2.0, -5.0, 1.0, c64(0.5, 0.3)), c64(5.25, 0.45)),
            (
                (40.0, -60.0, 12.5, c64(-1.5, 0.25)),
                c64(29_813_054_186.559_415, -10_869_356_987.069_525),
            ),
            ((2.0, -3.0, -1.0, c64(-0.999_999_999, 1e-10)), c64(4.999_999_858_590_343e-10, 5e-11)),
            ((1024.0, -1025.0, -1.0, c64(0.5, 0.25)), c64(0.75, 0.125)),
            ((3.0, -5.0, 1e-17, c64(0.5, 0.25)), c64(-3.25, -0.375)),
        ],
    );
}

#[test]
fn test_sh_jacobi_negative_integer_alpha() {
    // Arb, through DLMF 18.5.8.
    xsref::assert_cases(
        |(n, a, b, x)| eval_sh_jacobi(n, a, b, x),
        1e-14,
        &[
            ((9.0, -4.0, 1.5, 0.3), -0.521_302_132_488_632_2),
            ((12.0, -5.0, 2.5, 0.8), 0.011_454_720_308_452_139),
            ((2.0, -3.0, 5.0, 0.65), 4.587_499_999_999_999_5),
            // where 2x - 1 is rounded
            ((200.0, -241.0, 39.0, -0.2), -5.848_762_430_451_228e28),
            ((512.0, -641.0, 127.0, -0.249_999_999_999_999_92), 3.199_719_458_663_539_4e121),
            // 2^-1100, which underflows
            ((20.0, -21.0, -20.0, 2.775_557_561_562_891_4e-17), 0.0),
        ],
    );
    xsref::assert_cases(
        |(n, a, b, z)| eval_sh_jacobi(n, a, b, z),
        1e-14,
        &[
            ((2.0, -5.0, 1.0, c64(0.5, 0.0)), c64(4.5, 0.0)),
            ((2.0, -5.0, 1.0, c64(0.75, 0.25)), c64(5.25, 0.75)),
            ((1.0, -2.0, -1.0, c64(1e-17, 0.0)), c64(-1e-17, 0.0)),
            ((2.0, -3.0, -1.0, c64(1e-9, 1e-9)), c64(1e-9, 1e-9)),
            ((1_000_001.0, -1_000_002.0, 0.0, c64(2f64.powi(-56), -0.0)), c64(-1.0, 0.0)),
        ],
    );
}

#[test]
fn test_gengegenbauer_negative_integer_alpha() {
    // Arb, through DLMF 18.5.8, at α = p - q.
    xsref::assert_cases(
        |(n, p, q, x)| eval_gengegenbauer(n, p, q, x),
        1e-14,
        &[
            ((8.0, 1.5, 4.5, 0.3), -6.836_001_831_440_1e-5),
            ((10.0, -0.5, 3.5, 0.7), 5.120_277_157_529_751_4e-8),
            ((2.0, -1.0, 2.0, 0.65), 1.4725),
            ((40.0, -50.5, 9.5, 0.3), -1.529_098_634_584_944e23),
        ],
    );
    xsref::assert_cases(
        |(n, p, q, z)| eval_gengegenbauer(n, p, q, z),
        1e-14,
        &[((1.0, -2.0, 0.0, c64(1e-17, 0.0)), c64(1e-17, 0.0))],
    );
}

#[test]
fn test_gengegenbauer() {
    // Arb at the exact binary64 inputs, including the monic normalization.
    let (p, q, x) = (5.850_376_523_254_343, 0.721_109_647_377_170_5, 0.633_205_138_776_585_8);
    let expected = 3.022_849_925_184_875e-23;
    assert_close(eval_gengegenbauer(37, p, q, x), expected, 1e-15, x);
    assert_close(eval_gengegenbauer(37.0, p, q, x), expected, 1e-15, x);
    let z = c64(0.185_485_388_172_111_02, -0.164_125_627_738_026_75);
    let expected = c64(1.817_744_236_997_572_7e-18, 2.077_636_712_359_047e-18);
    let actual = eval_gengegenbauer(38.0, 7.419_059_646_845_238_6, 0.608_269_807_946_235_2, z);
    assert_close(actual, expected, 1e-15, z);

    // Arb, through DLMF 18.5.8, at a negative integer 2n + p - 1, and where a factor overflows or
    // underflows.
    xsref::assert_cases(
        |(n, p, q, x)| eval_gengegenbauer(n, p, q, x),
        1e-14,
        &[
            ((0.0, -3.0, 1.5, 0.3), 1.0),
            ((2.0, -6.0, 1.5, 0.3), 0.9025),
            ((150.0, -320.0, 7.5, 0.8), 2.498_687_133_734_175_2e63),
            // where the binomial overflows
            ((350.0, -1750.0, 50.0, 0.0), 1.072_435_809_384_656_6e-277),
            ((100.0, 1e5, 50.0, 0.0), 5.392_877_400_261_969_5e-303),
            // where the binomial underflows
            ((1100.0, -1648.5, -809.5, 0.1), -1.820_608_641_759_072_2e21),
            // where 2n + p - 1 rounds to an integer that makes the binomial 0
            ((2.0, -2.0 + f64::EPSILON, -0.25, 0.5), -8.444_249_301_319_683e14),
            ((1.0, -1.0 + f64::EPSILON / 2.0, 1.0, 0.0), -9.007_199_254_740_992e15),
            // where P_n^{(p-q, q-1)} overflows
            ((500.0, -1200.5, 1.0, 1.0), 5.981_977_514_718_75e171),
            ((2.0, 0.0, 0.5, 1e154), 1e308),
            ((300.0, 1.0, 1.0, 1e3), f64::INFINITY),
            // where both overflow
            ((100.0, 9e4, 1.0, 0.7), 2.760_017_509_797_780_4e-16),
            // Near p = -1 the first monic step cancels terms of order 1/(p + 1)^2 even in Dd.
            ((520.0, -1.0 - f64::EPSILON, 0.5, 2.1), 2.183_986_757_860_676e100),
            // Here the normalized coefficients disagree and the monic retry runs.
            ((12.0, -11.001, 0.5, 2.1), 4.330_508_020_021_434),
            // just above half the smallest subnormal
            ((5.0, -(2.0_f64.powi(500)), 0.0, 2.0_f64.powi(-215)), 5e-324),
        ],
    );
    xsref::assert_cases(
        |(n, p, q, x)| eval_gengegenbauer(n, p, q, x),
        1e-14,
        &[
            ((500, -1200.5, 1.0, 0.9), 3.964_076_715_906_439_7e158),
            ((200, 5e4, 1.0, 0.5), 1.256_351_573_549_650_6e-61),
        ],
    );
    // Arb where the binomial overflows for a fractional degree
    xsref::assert_cases(
        |(n, p, q, x)| eval_gengegenbauer(n, p, q, x),
        2e-13,
        &[
            ((510.1, 12.0, 1.3, 0.97), 7.922_204_215_662_031e-303),
            ((515.5, 3.0, 1.0, 1.0), 5.861_656_924_240_108e-305),
            ((520.5, 3.0, 1.0, 0.3), 2.066_230_283e-314),
        ],
    );
    // Arb references for the normalization and its fallback
    xsref::assert_cases(
        |(n, p, q, t)| [eval_gengegenbauer(n, p, q, t), eval_gengegenbauer(f64::from(n), p, q, t)],
        1e-13,
        &[
            ((2, -2.0 + f64::EPSILON, 0.5, 0.5), [3_377_699_720_527_870.0; 2]),
            ((4, -4.0 + 2.0 * f64::EPSILON, 0.5, 1.0), [2_462_906_046_218_234.5; 2]),
            ((64, -64.0 + 32.0 * f64::EPSILON, 0.75, 0.5), [2_594_929_963_395_785.0; 2]),
            ((1, -1.0 + 1e-12, 0.5, 0.0), [-500_011_061_104.751_4; 2]),
            ((3, -5.0 - 1e-9, 0.5, 0.25), [4_218_749_646.735_964; 2]),
            // where the binomial underflows and G overflows
            ((2000, -3000.3, 1.5, 0.3), [f64::NEG_INFINITY; 2]),
            // where a partial product overflows
            ((1100, -2199.5, 1.0, 0.0), [58.792_324_382_879_02; 2]),
            // where the recurrence of the integer degrees underflows
            ((1500, -1500.25, 1.5, 0.005), [-3_272_515.457_421_011; 2]),
            // Equal shapes where the monic recurrence divides by zero and the binomial overflows.
            ((521, -8.0, -3.5, -0.125), [-4.549_909_125_700_465e-158; 2]),
            ((600, -1.0, 0.0, 1.5), [8.247_325_954_855_483e-19; 2]),
            ((600, -1.0, 0.0, 9.0), [f64::INFINITY; 2]),
            ((521, -8.0, -3.5, -1e200), [f64::NEG_INFINITY; 2]),
            // where the binomial overflows and G underflows (Arb: 1.9e-362, 7.7e-1659, 2.4e-1295)
            ((600, 3.0, 1.0, 0.3), [0.0; 2]),
            ((5000, 3.0, 1.0, 1.1), [0.0; 2]),
            ((2541, 3.0, 50.0, 1.016), [0.0; 2]),
            // the same for non-classical shapes (Arb: 3.1e-584)
            ((1000, -80.25, 1.0, 0.3), [0.0; 2]),
        ],
    );
    xsref::assert_cases(
        |(n, p, q, z)| eval_gengegenbauer(n, p, q, z),
        1e-13,
        &[
            ((1200.0, -2400.0, 1.0, c64(0.0, 0.0)), c64(1.0, 0.0)),
            // Arb (DLMF 18.5.8), where the Jacobi polynomial or the binomial overflows.
            ((500.0, -1201.0, 1.0, c64(1.0, 0.0)), c64(4.194_272_968_738_666e171, 0.0)),
            ((164.0, -0.00894, 185.0, c64(44.0, -0.0)), c64(6.067_094_013_661_09e267, 0.0)),
            ((140.0, 146.0, -154.0, c64(-134.0, 0.0)), c64(6.007_247_804_846_75e297, 0.0)),
            ((100.0, 1e5, 50.0, c64(0.0, 0.0)), c64(5.392_877_400_261_969_5e-303, 0.0)),
        ],
    );
    assert_nan(|(n, p, q, x)| eval_gengegenbauer(n, p, q, x), &[(500.0, -1200.5, 1.0, f64::NAN)]);
}

#[test]
fn test_jacobi_left_endpoint_zero() {
    let x = -1.0 - f64::EPSILON;
    // Arb, using the exact binary64 inputs.
    let actual = eval_jacobi(284.0, 43.9, -2.0, x);
    xsref::assert_close(actual, 6.606_125_214_843_137_5e-28, 2e-14, x);
    let z = c64(x, f64::EPSILON / 8.0);
    let actual = eval_jacobi(284.0, 43.9, -2.0, z);
    let expected = [6.502_904_508_360_504e-28, -1.651_531_303_713_574_4e-28];
    xsref::assert_close([actual.re, actual.im], expected, 2e-14, z);
    assert_eq!(eval_jacobi(284.0, 43.9, -2.0, -1.0), 0.0);
}

#[test]
fn test_jacobi_degree_one() {
    // The term 2(α + 1) overflows before the final halving.
    assert_eq!(eval_jacobi(1, 1e308, 0.0, 0.25), 6.25e307);

    let a = f64::MAX;
    let x = 2f64.powi(-20);
    let actual = [eval_jacobi(1, a, a, x), eval_jacobi(1.0, a, a, x)];
    assert_close(actual, [1.714_413_771_498_027_5e302; 2], 0.0, (1, a, a, x));

    let a = f64::MAX / 2.0;
    let z = c64(2f64.powi(-100), -2f64.powi(-21));
    assert_close(
        eval_jacobi(1.0, a, a, z),
        c64(7.090_649_168_385_424e277, -4.286_034_428_745_069e301),
        0.0,
        (1.0, a, a, z),
    );

    // The coefficient 1 + a would round to 1 if formed separately.
    let a = f64::EPSILON / 2.0;
    let expected = 1.5 + f64::EPSILON;
    let z = c64(1.5, -1.5);
    assert_close(eval_jacobi(1, a, a, 1.5), expected, 0.0, (1, a, a, 1.5));
    assert_close(eval_jacobi(1.0, a, a, z), c64(expected, -expected), 0.0, (1.0, a, a, z));

    let a = -1.0 + f64::EPSILON / 2.0;
    let w = eval_jacobi(1.0, a, a, c64(-0.0, 0.0));
    assert_eq!(w.re.to_bits(), (-0.0_f64).to_bits());
    assert_eq!(w.im.to_bits(), 0.0_f64.to_bits());
    let w = eval_jacobi(1.0, a, a, c64(0.0, -0.0));
    assert_eq!(w.re.to_bits(), 0.0_f64.to_bits());
    assert_eq!(w.im.to_bits(), (-0.0_f64).to_bits());
    let (a, z) = (f64::MAX, c64(1.0, -2.0));
    assert_close(eval_jacobi(1.0, a, a, z), c64(a, f64::NEG_INFINITY), 0.0, (1.0, a, a, z));
}

#[test]
fn test_eval_jacobi_tiny_x() {
    // the roots at or near the origin don't lose x (Arb)
    let cases = [
        ((5, 1.0, 1.0, 1e-20), 3.75e-20),
        ((3, 0.5, 0.5, 1e-30), -2.187_500_000_000_000_2e-30),
        ((135, 189.0, 189.0, 1e-280), -3.359_555_796_132_309_4e-248),
        ((2, 4.0, 1.0, 1e-14), 6.000_000_000_000_09e-14),
        ((2, 4.0, 1.0, 1e-150), 6e-150),
        ((3, 9.0, 2.000_000_000_000_000_4, 1e-296), -1.100_971_166_086_613_5e-15),
        ((4, 1e105, 1e105, 0.0), 3.125e208),
        ((2, 4.0, 1.0, 2f64.powi(-50)), 5.329_070_518_200_758_5e-15),
        ((100_000, -0.5, 0.5, -7.854e-6), -1.454_239_234_557_132e-8),
    ];
    xsref::assert_cases(|(n, a, b, x)| eval_jacobi(n, a, b, x), 1e-14, &cases);
    xsref::assert_cases(|(n, a, b, x)| eval_jacobi(f64::from(n), a, b, x), 1e-14, &cases);
    // nor do complex z, also for nearly equal parameters (Arb)
    xsref::assert_cases(
        |(n, a, b, z)| eval_jacobi(n, a, b, z),
        1e-14,
        &[
            // adding 1 loses the real part that decides the value of an odd polynomial
            ((3.0, -26.1, -26.1, c64(1e-20, 1e-22)), c64(-1.391_775e-18, -1.391_775e-20)),
            (
                (9.0, -40.3, -40.3, c64(1e-20, 2e-25)),
                c64(-6.634_507_842_436_52e-17, -1.326_901_568_487_304e-21),
            ),
            ((5.0, 1.0, 1.0, c64(1e-20, 1e-20)), c64(3.75e-20, 3.75e-20)),
            ((135.0, 189.0, 189.0, c64(0.0, 1e-280)), c64(0.0, -3.359_555_796_132_309_4e-248)),
            (
                (5.0, 1.0, 1.001, c64(1e-15, 1e-15)),
                c64(-4.125_807_070_248_495e-4, 3.751_155_700_378_909e-15),
            ),
        ],
    );
}

#[test]
fn test_jacobi_degree_two_large_parameters() {
    let a = 2f64.powi(400);
    let b = a.next_up();
    let expected = 4.109_481_173_084_667e208;
    let actual = [eval_jacobi(2, a, b, 0.0), eval_jacobi(2.0, a, b, 0.0)];
    assert_close(actual, [expected; 2], 0.0, (2, a, b, 0.0));

    let a = 2f64.powi(399);
    let x = 2f64.powi(-200);
    let actual = [eval_jacobi(2, a, a, x), eval_jacobi(2.0, a, a, x)];
    assert_close(actual, [0.375; 2], 0.0, (2, a, a, x));

    // Adjacent inputs straddle the overflow midpoint (exact rational evaluation).
    let a = 1.643_117_961_816_774e103;
    let xs = [1.153_995_285_600_363_4e51, 1.153_995_285_600_363_6e51];
    assert_close(
        xs.map(|x| eval_jacobi(2.0, a, a, x)),
        [f64::MAX, f64::INFINITY],
        0.0,
        (2.0, a, xs),
    );
}

#[test]
fn test_eval_real_degree_large() {
    // the hypergeometric series cancels catastrophically for large non-integer degrees (mpmath)
    xsref::assert_cases(
        |(n, x)| eval_legendre(n, x),
        2e-12,
        &[((100.5, 0.3), 0.011_650_211_398_786_529)],
    );
    xsref::assert_cases(
        |(n, x)| eval_chebyshev_t(n, x),
        2e-12,
        &[((-90.7, -0.88), 0.276_268_747_018_169_5)],
    );
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        2e-12,
        &[((40.5, 2.5, -0.3), 21.990_470_696_631_68)],
    );
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        2e-12,
        &[((49.5, -0.16, -0.98, -0.97), -0.010_204_813_296_612_693)],
    );
    // also for complex z (Arb)
    let z = c64(0.3, 0.2);
    xsref::assert_cases(
        |(n, z)| eval_legendre(n, z),
        1e-13,
        &[((50.5, z), c64(550.051_775_457_943_8, 2_186.084_077_764_542_6))],
    );
    xsref::assert_cases(
        |(n, z)| eval_chebyshev_t(n, z),
        1e-13,
        &[((50.5, z), c64(2_298.274_313_068_606, 17_832.861_537_143_56))],
    );
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        1e-13,
        &[((50.5, 0.3, z), c64(132.530_922_975_592_74, 656.007_814_100_209_7))],
    );
    xsref::assert_cases(
        |(n, a, b, z)| eval_jacobi(n, a, b, z),
        1e-13,
        &[((50.5, 0.25, 1.5, z), c64(-1_564.599_837_723_061, 3_835.876_170_509_127))],
    );

    // but not if the starting values change `c - a - b = 0`, or the recurrence is unstable (Arb,
    // mpmath)
    xsref::assert_cases(
        |(n, x)| eval_legendre(n, x),
        1e-11,
        &[((7.345, -0.9965), -0.207_297_681_643_331_4)],
    );
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-11,
        &[
            ((10.3, 0.0, 30.0, -0.9), -1.648_343_464_373_981_2e28),
            ((10.000_001, 0.0, 30.0, -0.5), 13_912_033.739_818_575),
            ((10.000_000_01, -0.99, 40.0, -0.3), 34_691_102.898_867_61),
        ],
    );

    // or near x = -1, where `hyp2f1` was inaccurate (mpmath)
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-12,
        &[((15.8, -0.5, 8.7, -0.96), 37_787_979.694_627_58)],
    );
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        1e-12,
        &[((40.7, 9.3, -0.99), -1.002_223_611_030_761_3e15)],
    );

    // and where `hyp2f1` was inaccurate for c - a - b <= -1 (mpmath)
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-12,
        &[
            ((26.39, 1.9, 3.0, -0.99), 64.703_859_369_457_89),
            ((32.06, 3.2, 3.0, -0.88), 11.922_922_622_177_607),
            ((17.32, 0.1, 3.0, -0.99), 1_132.803_574_409_967_7),
        ],
    );
}

#[test]
fn test_eval_real_degree_complex_recurrence() {
    // Arb. The recurrence in the degree is more accurate than `hyp2f1`, also where they agree to
    // about 1e-12.
    xsref::assert_cases(
        |(n, z)| eval_chebyshev_t(n, z),
        9e-16,
        &[(
            (31.720_084_492_569_413, c64(0.917_289_702_568_674_4, 0.009_920_414_125_759_391)),
            c64(1.196_592_962_926_711_8, 0.378_239_870_700_044_55),
        )],
    );
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        2.7e-13,
        &[(
            (
                48.667_347_090_349_05,
                8.732_038_334_824_946,
                c64(-0.923_689_350_508_349_7, 0.099_545_953_948_538_82),
            ),
            c64(-299_902_782_426_589.1, -406_539_069_152_327.44),
        )],
    );
    // (where the analytic continuation of `hyp2f1` is estimated to be less accurate)
    xsref::assert_cases(
        |(n, z)| eval_jacobi(n, 1.0, 4.0, z),
        9e-14,
        &[
            ((49.75, c64(-0.88, 1e-5)), c64(13.104_388_245_584_778, -0.048_773_730_146_430_13)),
            ((49.75, c64(-0.877, 1e-6)), c64(-1.113_842_157_112_287_4, -0.004_523_610_141_019_966)),
        ],
    );
    xsref::assert_cases(
        |(n, z)| eval_jacobi(n, 1.0, 4.0, z),
        2e-13,
        &[((85.25, c64(-0.88, 1e-12)), c64(4.422_461_265_284_219, -6.428_446_324_290_854e-9))],
    );
}

#[test]
fn test_eval_jacobi_complex_fractional_replay() {
    // Arb at the binary64 inputs. The fourth case has v + c = 0 at the first seed, and the fifth
    // keeps the recurrence result.
    let z = c64(-0.95, 0.001);
    let w = c64(-0.997, 0.0001);
    let actual = [
        eval_gegenbauer(300.5, 50.0, z),
        eval_jacobi(200.5, -2.2, 50.0, z),
        eval_sh_jacobi(300.5, -2.2, 50.0, c64(0.15, 0.001)),
        eval_jacobi(100.5, -2.5, 50.0, c64(-0.8, 0.001)),
        eval_jacobi(30.5, -2.2, 5.0, c64(-0.8, 0.001)),
        eval_gegenbauer(300.5, 50.0, c64(-0.95, 0.0)),
        eval_jacobi(200.5, -2.5, 50.0, c64(-0.9, -0.0)),
        eval_jacobi(999.5, -2.5, 50.5_f64.next_down(), w),
        eval_jacobi(999.5, -2.5, 50.5_f64.next_up(), w),
        eval_jacobi(200.5, -2.5, 5.0, c64(-0.999, 0.0)),
    ];
    let expected = [
        c64(1.223_501_819_171_366_4e71, 2.943_605_050_821_128_3e72),
        c64(-1.481_133_288_088_075_7e39, 2.380_753_292_182_266e38),
        c64(2.933_691_744_228_328_2e19, -3.203_080_065_915_719_7e18),
        c64(-1.271_475_982_944_594_5e24, 1.977_635_877_511_571e22),
        c64(12.720_901_389_879_518, 2.963_024_300_763_048),
        c64(-8.366_569_159_061_853e71, 0.0),
        c64(3.560_642_466_821_022_7e30, 0.0),
        c64(2.372_046_996_471_866e70, 1.139_450_928_114_402_2e70),
        c64(2.372_046_996_471_954_6e70, 1.139_450_928_114_488_4e70),
        c64(51_973_869.615_215_53, 0.0),
    ];
    assert_close(actual, expected, 1e-12, "large positive beta");

    // Arb near the real axis, from the two solutions at -1 and from the direct Pfaff recurrence.
    let actual = [
        eval_jacobi(823.5, 13.4, 3.367, c64(-0.9978, 4.475e-7)),
        eval_jacobi(43.04, 11.0, 18.64, c64(-0.6093, 3.366e-8)),
        eval_gegenbauer(300.5, 12.5, c64(-0.8, -1e-8)),
    ];
    let expected = [
        c64(8_577.808_900_388_547, -33.109_090_568_251_226),
        c64(-165_022.363_404_057_45, 0.627_883_266_129_424_2),
        c64(-9.315_248_718_007_5e18, -388_125_218_679_898.25),
    ];
    assert_close(actual, expected, 1e-15, "near the real axis");

    // Arb where the singular coefficient underflows before scaling.
    assert_close(
        eval_jacobi(100.25, 3500.0, 200.3, c64(-0.92, 1e-8)),
        c64(1.054_166_530_298_208_2e41, -1.183_197_074_132_919_4e36),
        1e-12,
        "underflow in the left connection",
    );
}

#[test]
fn test_eval_jacobi_complex_shared_seeds() {
    // Arb. Shared seeds, negative c and fallback near -1 (#2515).
    let eval = |(n, a, b, z)| eval_jacobi(n, a, b, z);
    xsref::assert_cases(
        eval,
        4e-15,
        &[
            (
                (20.5, 1.5, 2.5, c64(-0.75, 0.5)),
                c64(-421_605.153_592_935_64, -37_002.104_429_648_63),
            ),
            ((20.25, -1.5, 0.5, c64(0.25, 0.5)), c64(-1_103.237_126_016_303, -116.560_376_565_429)),
            (
                (20.5, 1.5, 2.5, c64(-0.999, 0.001)),
                c64(2_572.332_096_685_791_4, 13_876.935_450_183_555),
            ),
            (
                (18.5, 3.25, 8.5, c64(-0.625, -0.2)),
                c64(-7_800.138_342_089_225, -13_892.888_995_811_75),
            ),
        ],
    );
    // Arb. Near x = 1 the series is more accurate.
    let input = (48.98, 3.1, 4.2, c64(0.9934, 1e-20));
    let expected = c64(747.398_603_112_885_9, 1.031_589_013_684_882e-14);
    assert_close(eval(input), expected, 1e-14, input);
}

#[test]
fn test_eval_complex_reduced_beta() {
    // Arb. Large beta near z = -1 and cancellation in h_2 near c = -1.
    let z = c64(-0.95, 0.05);
    xsref::assert_cases(
        |(n, a, b, z)| eval_jacobi(n, a, b, z),
        8e-15,
        &[
            ((48.25, 5.0, 9.0, z), c64(-328_525_325.482_036_2, -93_866_423.780_291_42)),
            // Outside the mapped series radius, |t| > 3/4.
            ((10.5, 1.0, 2.0, c64(-1.0, 0.05)), c64(81.094_032_757_755_84, 32.434_791_420_385_544)),
            (
                (31.5, -1.75, 4.5, c64(-0.75, 0.125)),
                c64(1_128.721_360_220_351, -2_709.080_588_077_104_5),
            ),
            (
                (7.001, -1.997, -0.9999, c64(-1.0, 0.1)),
                c64(0.216_049_672_293_681_6, 0.185_697_576_533_883_39),
            ),
        ],
    );
    let x = c64(0.02, 0.08);
    assert_close(
        eval_sh_jacobi(5.999, -1.999, -0.9999, x),
        c64(-0.297_085_353_838_433_7, -0.089_807_804_868_966_75),
        8e-15,
        x,
    );
    assert_close(
        eval_gegenbauer(48.25, 7.75, z),
        c64(-1_682_652_271_557.586_4, 4_073_855_088_353.366_7),
        8e-15,
        z,
    );
}

#[test]
fn test_eval_complex_high_degree_negative_alpha() {
    // Arb, for alpha < -1 (alpha < -1/2 for Gegenbauer) (#3594)
    xsref::assert_cases(
        |(n, a, b, z)| eval_jacobi(n, a, b, z),
        2e-14,
        &[
            ((80.0, -1.3, 0.7, c64(-0.5, 0.0)), c64(0.118_591_824_621_992_53, 0.0)),
            (
                (120.0, -3.5, 1.25, c64(0.25, 0.125)),
                c64(9_380.175_306_910_714, -42_182.849_897_962_28),
            ),
        ],
    );
    xsref::assert_cases(
        |(n, a, b, z)| eval_sh_jacobi(n, a, b, z),
        2e-14,
        &[
            ((80.0, -1.3, 0.7, c64(0.25, 0.0)), c64(0.118_591_824_621_992_53, 0.0)),
            (
                (120.0, -3.5, 1.25, c64(0.625, 0.0625)),
                c64(9_380.175_306_910_714, -42_182.849_897_962_28),
            ),
        ],
    );
    xsref::assert_cases(
        |(n, p, q, z)| eval_gengegenbauer(n, p, q, z),
        2e-15,
        &[
            ((100.0, -1.25, 1.5, c64(0.375, 0.0)), c64(-2.399_268_463_259_831_2e-60, 0.0)),
            (
                (100.0, -1.25, 1.5, c64(0.375, 0.0625)),
                c64(-2.780_544_508_282_287_5e-55, 4.360_075_657_495_353e-55),
            ),
        ],
    );
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        5e-14,
        &[
            ((80.0, -0.7, c64(0.25, 0.0)), c64(-1.647_476_003_576_735_1e-4, 0.0)),
            ((120.0, -5.3, c64(0.5, 0.0)), c64(-1.948_890_087_121_150_7e-10, 0.0)),
            ((150.0, -2.75, c64(-0.5, 0.125)), c64(25.917_380_671_409_415, 44.157_185_955_065_96)),
            // Arb; fractional degrees (#3662)
            (
                (150.75, -1.49, c64(-0.2, 0.01)),
                c64(-2.088_218_403_445_059e-5, 3.531_190_003_010_752_7e-6),
            ),
            ((75.25, -3.3, c64(0.4, 0.0)), c64(2.734_130_713_330_891e-7, 0.0)),
            ((20.5, -2.7, c64(3.0, 1.0)), c64(-243_527_284_711.835_5, -202_898_600_075.836_67)),
            (
                (150.25, -1.625, c64(-0.2, 0.01)),
                c64(-5.529_106_133_172_498_5e-6, 9.809_560_670_551_14e-6),
            ),
            (
                (178.25, -88.25, c64(0.75, 0.01)),
                c64(-5.644_704_897_623_349e-5, 1.355_076_721_668_047_2e-6),
            ),
            (
                (200.25, -88.25, c64(0.75, 0.01)),
                c64(-1.257_835_837_556_878_9e-29, 5.693_485_668_370_349e-30),
            ),
            (
                (265.25, -83.49, c64(-2.0, -2.75)),
                c64(-5.002_033_169_780_154e148, 4.768_076_722_481_104e148),
            ),
            // Arb; large integer degrees on the real axis (#3730)
            ((120.0, -31.4, c64(0.65, 0.0)), c64(9.323_355_219_592_33e-24, 0.0)),
            ((1756.0, -0.7, c64(-0.4, 0.0)), c64(-2.125_030_187_259_633_3e-6, 0.0)),
            ((2000.0, -19.1, c64(-0.2, 0.0)), c64(-6.574_298_346_321_741e-45, 0.0)),
        ],
    );
    // Arb; on the real axis (#3621)
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        2e-14,
        &[
            ((-36.08, -2.125, c64(-0.7255, 0.0)), c64(3.568_381_738_698_35e-6, 0.0)),
            ((-24.01, -4.717, c64(-0.798, 0.0)), c64(1.370_467_288_827_004_7e-8, 0.0)),
            ((-28.24, -14.83, c64(-0.694, 0.0)), c64(7.613_638_828_191_752e-13, 0.0)),
            ((47.0, -15.15, c64(1e-16, 0.0)), c64(-6.463_309_547_662_988e-23, 0.0)),
            // C_2^(alpha)(0) = -alpha
            ((2.0, -1e200, c64(0.0, 0.0)), c64(1e200, 0.0)),
            ((1024.0, -1024.0, c64(0.0, 0.0)), c64(4.481_254_552_098_971e306, 0.0)),
            (
                (41.000_000_000_000_1, -71.099_080_734_767_03, c64(0.0, 0.0)),
                c64(18_410.868_328_340_428, 0.0),
            ),
            (
                (63.000_000_000_000_1, -48.925_061_152_488_06, c64(1e-300, 0.0)),
                c64(-0.304_352_449_878_639_5, 0.0),
            ),
            (
                (35.000_000_000_005_74, -100.000_961_188_247_3, c64(0.0, 0.0)),
                c64(392_250.761_758_142_8, 0.0),
            ),
        ],
    );
    // Arb; near a zero, with relative condition number 4e-2
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        1e-2,
        &[(
            (58.999_999_999_999_9, -28.120_297_035_803_958, c64(0.289_000_193_066_371_8, 0.0)),
            c64(-2.567_425_419_684_133_4e-17, 0.0),
        )],
    );
}

#[test]
fn test_eval_gegenbauer_large_negative_order_past_minus_one() {
    // Arb at the exact binary64 inputs (#4462)
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        1e-14,
        &[((398.6, -197.4, c64(-1.1, -0.5)), c64(-11_486_791.102_224_953, -756_785.067_695_108))],
    );
    // the seeds of the degree recurrence share an error
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        3e-13,
        &[((233.8, -78.1, c64(-1.067, -0.4057)), c64(9.582_741_425_511_62, 2.487_968_797_256_77))],
    );
}

#[test]
fn test_eval_gegenbauer_underflowing_prefactor() {
    // Arb at the exact binary64 inputs, with Gamma(2 alpha) subnormal or zero (#4462)
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        5e-14,
        &[
            ((169.3, -88.7, c64(-1.5, -0.3)), c64(892_885_359_879.207_7, -1_279_390_730_178_510.4)),
            (
                (101.2, -174.6, c64(-1.1, 0.3)),
                c64(1.313_400_761_434_415e106, -7.245_247_079_693_325e106),
            ),
            ((0.5, -95.3, c64(-0.4, 0.3)), c64(44.263_179_520_180_3, -14.870_084_745_310_166)),
            (
                (-0.7, -88.6, c64(0.4, 0.2)),
                c64(0.028_165_857_877_988_26, -0.009_924_306_571_368_054),
            ),
            // n + 2 alpha rounds to a pole
            (
                (111.4, -232.2, c64(0.8525, 0.5739)),
                c64(1.095_862_522_856_811_2e121, 2.418_222_150_885_263e121),
            ),
        ],
    );
}

#[test]
fn test_eval_gegenbauer_integer_degree_off_axis() {
    // Arb; large integer degrees off the real axis (#3773)
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        5e-14,
        &[
            (
                (1756.0, -0.7, c64(-0.4, 1e-10)),
                c64(-2.125_030_187_259_672_3e-6, 9.562_455_525_146_655e-14),
            ),
            ((1756.0, -0.7, c64(-0.4, 0.01)), c64(-218.239_133_676_104_16, 61.151_953_103_107_02)),
            (
                (2000.0, -19.1, c64(-0.2, 0.01)),
                c64(-1.986_143_796_146_894_4e-36, 2.262_195_327_487_031e-37),
            ),
            (
                (348.0, -47.04, c64(-6e-18, 8e-22)),
                c64(3.662_881_592_626_029e-47, 1.553_603_784_536_934e-80),
            ),
        ],
    );
    // Arb, where the 2F1 and the odd seeds of the degree recurrence lose all digits (the second
    // value, 1.45e-364i, underflows)
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        5e-14,
        &[
            ((585.0, -29.42, c64(0.0, -3e-157)), c64(0.0, -8.792_859_084_568_366e-198)),
            ((585.0, -29.42, c64(0.0, 5e-324)), c64(0.0, 0.0)),
        ],
    );
}

#[test]
fn test_eval_real_degree_recurrence_rounding() {
    // Arb. `hyp2f1` is kept where the rounding in the steps of the recurrence can exceed their
    // difference, near x = -1, or where errors of the starting values that their residual
    // doesn't show can: shared ones near integer degrees, or ones the recurrence amplifies by 2e4.
    xsref::assert_cases(
        |(n, z)| eval_chebyshev_u(n, z),
        1.8e-15,
        &[(
            (35.000_000_01, c64(-0.9961, 1e-10)),
            c64(0.440_496_638_670_150_8, 4.564_544_621_096_426_7e-7),
        )],
    );
    // Arb gives |Im P| = 3.26e-14 on the cut. Check the real part via the complex overload.
    let input = (119.999_999_999_999_99, -0.99, -0.01, -1.000_000_000_000_000_2);
    assert_nan(|(n, a, b, x)| eval_jacobi(n, a, b, x), &[input]);
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, c64(x, 0.0)).re,
        1e-13,
        &[(input, 0.947_649_170_967_141)],
    );
    let jacobi = |(n, a, b, z)| eval_jacobi(n, a, b, z);
    xsref::assert_cases(
        jacobi,
        3.6e-15,
        &[(
            (9.999_999_999_999_998, 9.5, 9.5, c64(-0.95, 0.55)),
            c64(1_098_810.208_151_795_2, 60_928.450_498_109_64),
        )],
    );
    xsref::assert_cases(
        jacobi,
        2.7e-14,
        &[(
            (37.999_999_999_999_99, 9.99, 9.99, c64(-1.1, 0.4)),
            c64(1.977_056_492_742_335_6e16, 1.250_121_959_495_729_4e16),
        )],
    );
    xsref::assert_cases(
        jacobi,
        3.15e-16,
        &[(
            (8.999_999_999_999_979, 9.5, 9.5, c64(-1.0, 0.6)),
            c64(-571_675.373_155_559_3, -475_247.527_280_716_9),
        )],
    );
    xsref::assert_cases(
        jacobi,
        4.23e-14,
        &[(
            (
                5.364_764_422_583_145,
                48.351_394_010_299_245,
                25.0,
                c64(-0.948_812_747_375_217_9, 0.047_480_210_807_144_36),
            ),
            c64(-249_015_323_724_302.7, 773_690_601_962_958.2),
        )],
    );
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        jacobi,
        4.5e-14,
        &[(
            (10.24, 57.0, 20.0, c64(-0.9958, 0.0061)),
            c64(-2.266_580_739_418_609_6e27, 3.955_023_101_961_653_5e26),
        )],
    );
}

#[test]
fn test_eval_integer_degree_reflection() {
    // the integer degrees use the symmetry for x < 0 (Arb)
    xsref::assert_cases(|(n, x)| eval_legendre(n, x), 1e-14, &[((742, -1.0), 1.0)]);
    let jacobi = |(n, a, b, x)| eval_jacobi(n, a, b, x);
    xsref::assert_cases(
        jacobi,
        1e-14,
        &[((3, 1.0, -0.999_999_999_999_999_8, -0.999_999_999_999_99), 1.990_999_957_494_398_3e-14)],
    );

    // only for alpha, beta > -1: the recurrence cancels near their negative integers (Arb)
    xsref::assert_cases(
        jacobi,
        1e-14,
        &[((3, 1.0, -1.999_999_999_999_999_8, -0.5), -0.218_749_999_999_999_97)],
    );

    // and unless the reflected recurrence is nonfinite (Arb)
    xsref::assert_cases(jacobi, 1e-14, &[((2, 1e100, 0.5, -0.5), 3.125e198)]);
}

#[test]
fn test_eval_jacobi_near_roots() {
    // At the rounded nodes, including a root that rounds to the endpoint.
    let a = -1.0 + f64::EPSILON;
    let (nodes, _) = xsf::roots_jacobi(7, a, 0.0);
    for x in nodes {
        assert_close_atol(eval_jacobi(7, a, 0.0, x), 0.0, 0.0, f64::EPSILON, x);
    }

    // Arb at the exact binary64 inputs.
    let t = 0.336_889_853_392_220_05;
    let x = 1.0_f64.next_down();
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-15,
        &[
            ((4, -1.0 + 4.0 * f64::EPSILON, 0.0, x), 4.314_083_075_427_41e-32),
            ((32, -0.5, -0.5, t), 1.418_149_510_273_698_1e-18),
            ((63, 0.5, 0.5, t), 4.268_492_607_525_370_5e-18),
            ((170_000, -0.5, -0.5, 9.239_978_392_779_675e-6), 1.845_770_082_932_375_4e-19),
        ],
    );
    let x = -4.457_713_659_479_794e-16;
    let actual = eval_jacobi(3, 19.000_000_000_000_014, 8.999_999_999_999_998, x);
    assert_close(actual, 1.346_890_352_380_199_7e-30, 1e-2, x);

    let z = c64(0.5, 1e-20);
    let expected = c64(-6.853_597_589_870_332e-40, 6.853_597_589_870_333e-20);
    assert_close(eval_jacobi(20.0, 0.5, 0.5, z), expected, 1e-15, z);
    assert_eq!(eval_jacobi(20.0, 0.5, 0.5, c64(0.5, 0.0)), c64(0.0, 0.0));

    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-14,
        &[
            ((37, -0.3, 6.1, -0.115), -1.025_892_776_798_645_4e-8),
            ((2, 9.0, 20.0, 0.5), 0.0),
            ((5, 3.5, 22.5, 0.75), 0.0),
            ((10_000, 0.5, 0.5, 0.999_999_950_661_846_5), 2.736_528_650_064_378_6e-8),
            ((20, 0.5, 0.5, 0.5), 0.0),
            (
                (2, -1.0_f64.next_down(), -1.0_f64.next_down(), 1.0_f64.next_down()),
                -9.244_463_733_058_732e-33,
            ),
        ],
    );
    xsref::assert_cases(
        |(n, a, b, x)| eval_sh_jacobi(n, a, b, x),
        1e-14,
        &[((29, 0.0, 6.5, 0.4286), 2.077_363_800_083_366e-8)],
    );
}

#[test]
fn test_eval_jacobi_high_integer_degree() {
    // Arb at the exact binary64 inputs
    let x = 1.0_f64.next_down();
    assert_close(eval_jacobi(20, 0.0, 1e24, x), 3.173_050_153_133_582_3e136, 1e-15, x);
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-14,
        &[
            ((960, 0.287, 4.919, -0.7758), -2.701_056_527_242_802_7),
            ((991, 4.222, 4.449, -0.49), 0.969_607_775_419_973),
            ((3, 1e60, 1e60, 0.25), 2.604_166_666_666_666_4e177),
        ],
    );
    // overflow
    assert_eq!(eval_jacobi(995, 2.5, 4.3, 1.32), f64::INFINITY);
    assert_eq!(eval_jacobi(999, 2.0, 2.0, -1.5), f64::NEG_INFINITY);
    assert_eq!(eval_jacobi(4, 0.0, 0.0, 1e307), f64::INFINITY);
}

#[test]
fn test_eval_gegenbauer_high_integer_degree() {
    // Arb at the exact binary64 inputs
    let z = c64(-0.359_785_733_744_502_07, 0.618_916_088_715_195_7);
    let expected = c64(-103_511_737_477.904_39, -595_708_512_666.235);
    assert_close(eval_gegenbauer(22.0, 8.690_827_403_217_554, z), expected, f64::EPSILON, z);
    xsref::assert_close(
        eval_gegenbauer(100_000, 1.2, 1.0),
        8_050_567.376_010_887,
        f64::EPSILON,
        (),
    );
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        1e-14,
        &[
            ((514, 2.369, -0.3832), 832.438_891_451_253_9),
            ((949, 0.6171, 0.5224), 0.032_209_517_046_412_936),
            ((10_000, 0.5, 0.999_999_987_662_994_5), 0.471_956_695_878_456_23),
            ((3, 1e-200, 0.25), -4.583_333_333_333_333_5e-201),
            ((4, 1e-200, 0.25), 2.656_25e-201),
        ],
    );
    // overflow
    assert_eq!(eval_gegenbauer(1000, 2.0, 1.5), f64::INFINITY);
    assert_eq!(eval_gegenbauer(999, 2.0, -1.5), f64::NEG_INFINITY);
    assert_eq!(eval_gegenbauer(5, -0.3, f64::NEG_INFINITY), f64::INFINITY);
}

#[test]
fn test_eval_legendre_complex_integer_degree() {
    // Arb at the exact binary64 input.
    let z = c64(0.125, 0.375);
    let expected = c64(163_128_090_889.418_5, 40_691_879_163.900_69);
    assert_close(eval_legendre(78.0, z), expected, f64::EPSILON, z);
}

#[test]
fn test_eval_integer_degree_below_minus_one() {
    // the recurrence lost all digits or was NaN for alpha or beta below -1 (Arb, or exact)
    xsref::assert_cases(
        // the sign of a zero is ignored: `-0.0 + 0.0` is `+0.0`
        |(n, a, b, x)| eval_jacobi(n, a, b, x) + 0.0,
        1e-12,
        &[
            // beta < -1 near x = -1
            (
                (85, 0.923_528_596_985_787_5, -20.066_479_948_825_68, -0.999_999_549_074_469_4),
                -2.169_024_416_715_375e-22,
            ),
            // beta < -1 at x = -1
            ((91, 14.9, -13.004_252_634_573_632, -1.0), 1.692_867_567_181_582e-19),
            // alpha < -1 near x = 1
            ((50, -7.6, 3.3, 0.95), -2.415_984_839_942_639_5e-7),
            // alpha + beta = -2, where the recurrence divides by 2k + alpha + beta = 0 at k = 1
            ((40, -0.3, -1.7, -1.0), -4.489_754_303_000_653e-4),
            // alpha + beta = -3, where it divides by k + alpha + beta + 1 = 0 at k = 2
            ((200, 0.5, -3.5, 0.3), 0.020_564_176_834_305_885),
            // integer beta = -7, where the 2F1 cancels: 16467 / 2^55
            ((8, -2.5, -7.0, -0.9375), 16_467.0 * 2.0_f64.powi(-55)),
            // integer beta = -2, at the root x = 0
            ((3, 2.0, -2.0, 0.0), 0.0),
            // integer alpha = -3, where both were NaN: -45 / 256
            ((4, -3.0, 2.0, 0.5), -45.0 / 256.0),
            // the recurrence away from an endpoint whose exponent is below -1 (exact)
            ((7, 2.0, -2.0, 2.0_f64.powi(-53)), 3.122_502_256_758_253_3e-16),
            ((5, -1.0, -1.0, 2.0_f64.powi(-50)), 6.661_338_147_750_939e-16),
            ((2, 2.5, -1.5, -0.5), 0.0),
            ((1, 2.0_f64.powi(53), -2.5, -1.0 + 2.0_f64.powi(-53)), 2.0),
        ],
    );

    // near an endpoint whose exponent is below -1, where the recurrence was already accurate
    // (exact fmpq)
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-14,
        &[
            (
                (10, -2.999_999_988_749_566_5, -7.0, 0.999_999_993_232_022_6),
                3.125_120_500_667_126e-11,
            ),
            (
                (18, -15.961_638_268_161_28, -10.0, 0.999_999_997_573_687_2),
                -1.458_441_313_669_469e-5,
            ),
            (
                (69, -1.000_973_909_359_745_4, -64.0, 0.999_999_999_999_978_7),
                -1.404_873_347_783_695_6e-5,
            ),
            (
                (8, -10.725_628_301_220_318, -5.131_978_098_266_71, -0.999_999_999_999_696_9),
                -4.754_161_641_195_356e-4,
            ),
            ((26, -24.632_818_425_881_993, -18.0, 2.852_865_821_119_017_7), 11.578_077_486_328_505),
            (
                (10, -1.0, -10.168_444_857_822_982, -0.005_812_199_767_006_993),
                0.023_268_633_162_342_966,
            ),
        ],
    );

    // -2 <= beta < -1, where the recurrence lost digits (Arb)
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-15,
        &[
            ((9, 1.0, -1.95, -0.995), 6.067_642_797_243_454e-4),
            ((12, -0.6, -1.97, -0.995), 4.896_913_365_711_239_4e-5),
            ((50, 2.9, -1.7, -0.999), 3.382_370_428_394_741_4e-6),
            ((40, 1.2, -1.15, -0.16), -0.005_143_334_452_577_006_5),
            ((30, 0.0, -1.67, 0.12), -0.017_023_549_547_745_608),
            // beta close to -2 near the left endpoint, and x close to an interior root
            (
                (50, 0.0, -2.0 + 2.0_f64.powi(-51), -1.0 + 2.0_f64.powi(-52)),
                -1.812_609_019_645_676_8e-19,
            ),
            ((2, -0.04, -1.46, 0.104), -2.020_161_815_607_935e-17),
            // a recurrence zero at a root, and a running binomial close to overflow
            ((3, 0.8, -2.0, 0.25), 1.922_651_852_540_961_3e-17),
            ((1025, 302.0, -1.6, 0.99), 2.194_373_211_601_040_4e297),
        ],
    );

    // roots of P_2 there, where the 2F1 was NaN or noise (exact fmpq: 0)
    let roots: [(i32, f64, f64, f64); 5] = [
        (2, -1.000_213_611_871_004, 4.998_992_953_449_488, 0.5),
        (2, -1.000_427_201_390_266_4, -2.000_549_182_295_799_3, 0.5),
        (2, 4.999_496_468_342_841, -1.000_106_808_729_469_8, -0.5),
        (2, -2.000_068_662_455_305_5, -1.000_053_405_063_226_8, -0.5),
        (2, -1.000_366_181_135_177_6, -4.999_023_497_104_645, 3.0),
    ];
    let actual = roots.map(|(n, a, b, x)| xsf::eval_jacobi(n, a, b, x));
    // the recurrence is exactly zero at the first three
    assert!(actual[..3].iter().all(|&p| p == 0.0), "{actual:?}");
    assert_close_atol(actual, [0.0; 5], 0.0, 1e-30, roots);

    // overflows there, where the 2F1 was NaN (exact fmpq: above f64::MAX)
    let input @ (n, a, b, x) =
        (78, -2.000_000_000_000_050_6, -1.004_978_025_239_240_4, 1.034_940_720_309_175_8e15);
    assert_close(eval_jacobi(n, a, b, x), f64::INFINITY, 0.0, input);
}

#[test]
fn test_eval_integer_degree_f64() {
    // integer degrees use the integer-degree recurrence, where `hyp2f1` was NaN or cancelled (Arb)
    let x = 1.0 - f64::EPSILON / 2.0; // the largest f64 below 1
    xsref::assert_cases(
        |(n, x)| eval_legendre(n, x),
        1e-12,
        &[((1843.0, -0.93), 0.010_688_711_712_761_17), ((10_000.0, x), 0.999_999_994_448_329_8)],
    );
    let jacobi = |(n, a, b, x)| eval_jacobi(n, a, b, x);
    xsref::assert_cases(
        jacobi,
        1e-12,
        &[
            ((3569.0, 2.6, 7.6, -0.86), 303.059_497_866_840_5),
            ((4.0, 1.0, -0.999_999_999_999_999_1, -1.0), 2.220_446_049_250_316_5e-16),
            (
                (3.0, 1.0, -0.999_999_999_999_999_8, -0.999_999_999_999_99),
                1.990_999_957_494_398_3e-14,
            ),
            ((3.0, 1.0, 1e30, 1.0), 4.0),
            ((3.0, 1.0, 1e15, x), 3.673_067_558_944_249_6),
        ],
    );

    // also for complex z (Arb)
    let jacobi_complex = |(n, a, b, z)| eval_jacobi(n, a, b, z);
    xsref::assert_cases(
        jacobi_complex,
        1e-12,
        &[(
            (296.0, 7.0, 6.9, c64(0.23, 0.11)),
            c64(1_666_010_717_672_526.0, -1_439_182_896_291_838.2),
        )],
    );

    // only for alpha, beta > -1: the recurrence cancels near their negative integers (Arb)
    xsref::assert_cases(
        jacobi,
        1e-14,
        &[
            ((2.0, 1.0, -2.999_999_999_999_999_6, 0.25), 2.015_624_999_999_999_6),
            ((3.0, -1.0, -1.999_999_999_999_999_8, -0.5), -0.046_874_999_999_999_965),
        ],
    );

    // the series is used where the reflected recurrence is nonfinite (Arb)
    xsref::assert_cases(
        jacobi,
        1e-14,
        &[((2.0, 1e100, 0.5, -0.999_999_999_999_973_4), 8.874_685_183_736_382e171)],
    );

    // complex z with Re z < 0 is reflected too (Arb)
    xsref::assert_cases(
        jacobi_complex,
        1e-14,
        &[(
            (1.0, 1e100, 0.0, c64(-0.999_999_999_999_999_1, 1e-20)),
            c64(4.440_892_098_500_626e84, 5e79),
        )],
    );
}

#[test]
#[expect(clippy::too_many_lines, reason = "one row per reference")]
fn test_eval_integer_degree_complex() {
    // complex z with an integer degree uses the recurrence, where the series cancels (mpmath, Arb)
    xsref::assert_cases(
        |(n, z)| eval_chebyshev_t(n, z),
        1e-13,
        &[(
            (97.0, c64(-0.160_374_780_437_770_65, -0.156_540_295_830_070_12)),
            c64(-615_681.779_834_917_3, 2_153_058.832_413_583_4),
        )],
    );
    xsref::assert_cases(
        |(n, z)| eval_chebyshev_u(n, z),
        1e-13,
        &[((-60.0, c64(0.5, -0.75)), c64(-1.436_822_892_208_527e18, -4.290_823_921_740_318_5e18))],
    );
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        1e-13,
        &[(
            (45.0, 3.75, c64(-0.625, 0.375)),
            c64(214_374_579_713.687_27, -1_922_101_990_974.212_2),
        )],
    );
    xsref::assert_cases(
        |(n, z)| eval_laguerre(n, z),
        1e-13,
        &[(
            (50.0, c64(44.296_328_520_227_21, -0.751_454_817_007_129_3)),
            c64(-194_943_212.130_009_5, 306_564_745.405_629_2),
        )],
    );
    xsref::assert_cases(
        |(n, a, z)| eval_genlaguerre(n, a, z),
        1e-13,
        &[((40.0, 2.5, c64(30.0, 10.0)), c64(-6_132_582_197.759_089, 5_746_717_837.856_203))],
    );

    // also for alpha near -1/2 and -1, where `alpha + 1/2` and `alpha + 1` are small (Arb, exact)
    let gegenbauer = |(n, a, z)| eval_gegenbauer(n, a, z);
    xsref::assert_cases(
        gegenbauer,
        1e-14,
        &[(
            (2.0, -0.499_999_999_999_999_83, c64(0.75, 0.125)),
            c64(0.226_562_499_999_999_83, -0.093_75),
        )],
    );
    let e = f64::EPSILON / 4.0;
    xsref::assert_cases(
        |(n, a, z)| eval_genlaguerre(n, a, z),
        1e-14,
        &[((1.0, -1.0 + 2.0 * e, c64(e, e)), c64(e, -e))],
    );

    // and for large degrees, where the binomial prefactor rounded to 0 (Arb)
    xsref::assert_cases(
        gegenbauer,
        1e-14,
        &[(
            (1000.0, -0.499_999_999_999_999_9, c64(0.75, 0.125)),
            c64(-7.606_673_349_914_896e74, -2.979_424_348_047_212e74),
        )],
    );

    // and where `alpha + 1/2 - 1` rounds to -1, the prefactor overflows for tiny alpha, or the
    // product overflows before it is scaled down (mpmath)
    xsref::assert_cases(
        gegenbauer,
        1e-14,
        &[
            (
                (171.0, -0.499_999_999_999_999_94, c64(0.0, 0.01)),
                c64(0.0, 9.532_255_825_720_248e-4),
            ),
            (
                (1000.0, 1e-310, c64(0.75, 0.125)),
                c64(8.465_527_655_970_144e-234, 4.776_235_568_205_383_5e-235),
            ),
            ((200.0, 0.2, c64(0.0, 17.43)), c64(1.081_191_070_283_941_4e306, 0.0)),
        ],
    );
    // as the Gegenbauer recurrence, where the Jacobi one overflows (mpmath, via U_n)
    xsref::assert_cases(
        |(n, a, b, z)| eval_jacobi(n, a, b, z),
        3e-14,
        &[((100_000.0, 0.5, 0.5, c64(0.0, 0.0069)), c64(8.226_656_351_555_531e296, 0.0))],
    );

    // and a fractional degree with a tiny or subnormal prefactor (Arb)
    xsref::assert_cases(
        gegenbauer,
        1e-11,
        &[
            (
                (200.5, 1e-20, c64(0.0, 0.01)),
                c64(2.666_378_194_870_680_3e-22, 2.571_393_267_128_632_5e-22),
            ),
            ((200.5, 1e-310, c64(0.0, 0.01)), c64(2.666_378_194_87e-312, 2.571_393_267_13e-312)),
        ],
    );
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        1e-11,
        &[((200.5, 1e-310, 0.3), -8.146_108_069_7e-313)],
    );

    // but not with a wrong finite value where `alpha + 1/2` is a negative integer, the
    // overflowed parameters look symmetric, or the degree is negative (mpmath, exact)
    let cases = [
        (xsf::eval_gegenbauer(172.0, -86.5, c64(0.0, 0.01)), 10.419_197_521_792_457),
        (xsf::eval_jacobi(1.0, 1.3e308, 6e307, c64(0.0, 0.0)), 3.5e307),
        (xsf::eval_gegenbauer(-2.0, 2f64.powi(-60), c64(1e100, 0.0)), 0.0),
    ];
    for (actual, desired) in cases {
        if actual.is_finite() {
            assert_close_atol(actual, c64(desired, 0.0), 0.0, 1e-13 * desired, "integer degree");
        }
    }
    // and where the series and the recurrence overflow (mpmath)
    let y = c64(12.881_371_905_539_124, 0.0);
    xsref::assert_cases(gegenbauer, 1e-13, &[((171.0, 1e-310, c64(34.0, 0.0)), y)]);
    // and nearly equal parameters aren't symmetric: like the real x, not `-(a + 2) / 4` (exact:
    // 4.109481173084667e208)
    let a = 2f64.powi(400);
    let b = a.next_up();
    let actual = xsf::eval_jacobi(2.0, a, b, c64(0.0, 0.0));
    assert_eq!(actual, c64(xsf::eval_jacobi(2.0, a, b, 0.0), 0.0));

    // the odd degrees are zero at the origin, and imaginary on the imaginary axis (exact)
    let zero = c64(0.0, 0.0);
    assert_eq!(xsf::eval_legendre(9.0, zero), zero);
    let z = c64(0.0, 1e-25);
    let p = xsf::eval_legendre(9.0, z);
    assert_eq!(p.re, 0.0);
    xsref::assert_close(p.im, 2.460_937_5e-25, 1e-15, z);
    assert_eq!(xsf::eval_legendre(51.0, zero), zero);
    // and the even degrees real
    let z = c64(-0.0, 0.01);
    let p = eval_legendre(2.0, z);
    assert_close(p.re, -0.500_15, 0.0, (2.0, z));
    assert_eq!(p.im, 0.0);
    assert_eq!(xsf::eval_chebyshev_u(3.0, zero), zero);
    assert_eq!(xsf::eval_gegenbauer(7.0, 3.75, zero), zero);

    // and near the origin, the small part doesn't drown in rounding errors of order 1 (exact)
    let z = c64(1e-30, 1e-20);
    let u = xsf::eval_chebyshev_u(3.0, z);
    xsref::assert_close([u.re, u.im], [-4e-30, -4e-20], 1e-14, z);
    let p = xsf::eval_legendre(3.0, z);
    xsref::assert_close([p.re, p.im], [-1.5e-30, -1.5e-20], 1e-14, z);
    // and the odd degrees don't underflow to 0 for large alpha, nor a tiny alpha to 0 (Arb)
    xsref::assert_cases(
        gegenbauer,
        1e-14,
        &[
            ((51.0, 50.0, c64(1e-308, 0.0)), c64(-5.258_854_714_114_888e-287, 0.0)),
            ((135.0, 189.0, c64(1e-280, 0.0)), c64(-1.745_024_849_980_607_3e-215, 0.0)),
            ((135.0, 189.0, c64(0.0, 1e-280)), c64(0.0, -1.745_024_849_980_607_3e-215)),
            (
                (135.0, 189.0, c64(7e-281, 7e-281)),
                c64(-1.221_517_394_986_425_2e-215, -1.221_517_394_986_425_2e-215),
            ),
            ((2.0, 1e-300, c64(1e-200, 0.0)), c64(-1e-300, 0.0)),
        ],
    );
    // but n = alpha = 0 stays 0 there, as for real x
    assert_eq!(gegenbauer((0.0, 0.0, c64(1e-6, 0.0))), zero);
    assert_eq!(gegenbauer((0.0, 0.0, c64(0.0, 1e-6))), zero);
}

#[test]
fn test_eval_legendre_odd_degree_origin() {
    // the small values near the zero x = 0 of odd degrees keep their digits (Arb)
    xsref::assert_cases(
        |(n, x)| eval_legendre(n, x),
        1e-15,
        &[((5, 1e-3), 0.001_874_991_250_007_875), ((101, 2e-4), 0.001_607_592_201_914_724_7)],
    );
    xsref::assert_cases(
        |(n, x)| eval_legendre(n, x),
        1e-15,
        &[((-6.0, 1e-5), 1.874_999_999_125_000_2e-5)],
    );
    xsref::assert_cases(
        |(n, z)| eval_legendre(n, z),
        1e-15,
        &[((5.0, c64(1e-3, 1e-3)), c64(0.001_875_017_499_968_5, 0.001_874_982_499_968_5))],
    );
}

#[test]
fn test_eval_chebyshev_t_odd_degree_origin() {
    // the small values near the zero x = 0 of odd degrees keep their digits (Arb)
    xsref::assert_cases(|(n, x)| eval_chebyshev_t(n, x), 1e-15, &[((5.0, 1e-5), 4.999_999_998e-5)]);
    xsref::assert_cases(
        |(n, z)| eval_chebyshev_t(n, z),
        1e-15,
        &[((5.0, c64(1e-3, 1e-3)), c64(0.005_000_039_999_936, 0.004_999_959_999_936))],
    );
}

#[test]
fn test_eval_chebyshev_u_odd_degree_origin() {
    // the small values near the zero x = 0 of odd degrees keep their digits (Arb)
    xsref::assert_cases(
        |(n, x)| eval_chebyshev_u(n, x),
        1e-15,
        &[((5.0, 1e-5), 5.999_999_996_800_000_5e-5)],
    );
}

#[test]
fn test_eval_chebyshev_integer_valued_degree() {
    // Arb, and U_{-1} = 0 (#4253)
    xsref::assert_cases(
        |(n, x)| eval_chebyshev_t(n, x),
        1e-15,
        &[
            ((700.0, -0.028), 0.729_636_526_493_738_2),
            ((1e5, 1.0 - f64::EPSILON / 2.0), 0.999_998_889_777_180_8),
            ((1e5, -1.0 + f64::EPSILON / 2.0), 0.999_998_889_777_180_8),
        ],
    );
    xsref::assert_cases(
        |(n, x)| eval_chebyshev_u(n, x),
        1e-15,
        &[
            ((998.0, -0.108), -0.280_007_109_615_240_06),
            ((998.0, 0.5), 0.0),
            ((-1.0, -1.0), 0.0),
            ((-1.0, -2.0), 0.0),
        ],
    );
    // the small phase near z = 0
    xsref::assert_cases(|(n, x)| eval_sh_chebyshev_u(n, x), 1e-15, &[((998.0, 1e-80), 999.0)]);
    // i32 degrees near the ends
    xsref::assert_cases(
        |(n, x)| eval_chebyshev_t(n, x),
        1e-15,
        &[((10_000, 0.9999), -0.998_706_636_288_400_8)],
    );
    xsref::assert_cases(
        |(n, x)| eval_chebyshev_u(n, x),
        1e-15,
        &[((-1_000, -0.9999), -70.709_546_548_854_74)],
    );
    xsref::assert_cases(
        |(n, x)| eval_sh_chebyshev_u(n, x),
        1e-15,
        &[((1_000, 1e-5), 7.540_018_814_130_418)],
    );
    // just left of the shifted interval, where 2x - 1 rounds to -1
    xsref::assert_cases(|(n, x)| eval_sh_chebyshev_t(n, x), 1e-15, &[((100, -1e-20), 1.0)]);
}

#[test]
fn test_eval_gegenbauer_fractional_degree_off_axis() {
    // Arb at the exact binary64 inputs, where the degree recurrence amplifies seed errors.
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        1e-14,
        &[
            (
                (104.9, -34.63, c64(-0.8, 0.002)),
                c64(9.235_006_628_208_976e-24, 1.298_197_781_607_745_7e-24),
            ),
            (
                (90.3, -29.4, c64(-0.78, -0.04)),
                c64(2.846_553_681_313_378_7e-19, 2.202_991_063_495_403_8e-20),
            ),
            (
                (240.3, -80.2, c64(-0.8, 0.001)),
                c64(-2.835_378_337_927_392_5e-53, 6.286_326_389_222_258e-54),
            ),
            (
                (240.3, -80.2, c64(-0.8, 0.4051)),
                c64(9.312_716_332_453_453e-9, -8.373_379_093_142_653e-9),
            ),
            (
                (240.3, -80.2, c64(0.8, 0.001)),
                c64(4.445_643_814_611_142e-53, -1.771_042_922_846_266_8e-53),
            ),
            // Just inside the seed disk, although |1 - z| rounds to 2.
            (
                (520.9, -185.7, c64(-0.995_999_999_999_999_9, 0.126_427_845_034_232_93)),
                c64(2.782_573_084_931_767e-112, 2.210_197_962_561_273e-113),
            ),
        ],
    );
}

#[test]
fn test_eval_gegenbauer_fractional_degree_fallback() {
    // Arb where the Gamma ratio is subnormal, or the seed series or the seeds cannot be used.
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        1e-12,
        &[
            (
                (1018.5, -251.2, c64(0.99, 0.01)),
                c64(-1.457_596_938_731_618_4e-305, -2.220_657_356_553_918_4e-304),
            ),
            (
                (600.5, -0.75, c64(-1.0, 0.06)),
                c64(-2.186_397_557_267_252_4e58, 1.776_205_299_152_071_2e58),
            ),
            (
                (600.5, -0.75, c64(-0.8125, 0.84375)),
                c64(-1.307_871_757_350_080_9e228, 7.180_828_658_160_306e228),
            ),
            (
                (340.5, -140.2, c64(0.99, 0.01)),
                c64(-1.642_232_872_120_474_4e-70, 1.511_036_424_829_014_7e-70),
            ),
            (
                (155.5, 130.5, c64(-0.67, -0.61)),
                c64(-5.042_986_168_571_47e125, 6.318_815_736_667_809e125),
            ),
            (
                (415.5, -129.5, c64(-0.67, -0.61)),
                c64(-2.133_337_860_753_316_9e18, 2.473_183_322_982_397e18),
            ),
        ],
    );
}

#[test]
fn test_eval_gegenbauer_odd_degree_origin() {
    // the small values near the zero x = 0 of odd degrees keep their digits (Arb)
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        1e-15,
        &[
            ((5, 1.5, 1e-3), 0.013_124_921_250_086_625),
            ((5, 1e-12, 1e-3), 1.999_992_000_009_4e-15),
            ((5, 1e-8, 1e-3), 1.999_992_030_006_253_4e-11),
            ((125, 1e4, 1e-3), 4.883_049_488_698_197e163),
        ],
    );
    // also near alpha = -1/2
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        5e-14,
        &[((1911, -0.49, 5e-5), 9.752_667_748_557_404e-7)],
    );
    // C_3 overflows for huge alpha
    assert_eq!(eval_gegenbauer(3, 1e200, 3e-3), f64::INFINITY);
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        1e-15,
        &[((5.0, 1.5, c64(1e-3, 1e-3)), c64(0.013_125_157_499_653_5, 0.013_124_842_499_653_5))],
    );
}

#[test]
fn test_eval_sh_legendre_rounded_shift() {
    // the rounding of 2t - 1 near -1 doesn't cost digits, also at negative degrees (Arb)
    let p = -0.761_328_554_456_509_6;
    xsref::assert_cases(|(n, t)| eval_sh_legendre(n, t), 1e-15, &[((159, 1e-5), p)]);
    xsref::assert_cases(|(n, t)| eval_sh_legendre(n, t), 1e-15, &[((-160.0, 1e-5), p)]);
    xsref::assert_cases(
        |(n, t)| eval_sh_legendre(n, t),
        1e-15,
        &[((-160.0, c64(1e-5, 0.0)), c64(p, 0.0))],
    );
}

#[test]
fn test_eval_real_degree_origin() {
    // the small values near the origin don't drown in rounding errors of order 1 (exact:
    // T_3 = 4x^3 - 3x, U_3 = 8x^3 - 4x, U_{-n-2} = -U_n)
    xsref::assert_cases(
        |(n, x)| eval_chebyshev_t(n, x),
        1e-15,
        &[((3.0, 1e-10), -3e-10), ((-3.0, 1e-30), -3e-30)],
    );
    xsref::assert_cases(
        |(n, x)| eval_chebyshev_u(n, x),
        1e-15,
        &[((3.0, 1e-10), -4e-10), ((-5.0, -1e-30), -4e-30)],
    );

    // but not by a reflected degree `-n - lam` that is an integer only after rounding (mpmath:
    // 0.2500000000000000577 and -1.7763568394002503e-16, to which the rounded `n + 2a + 1`
    // itself costs a few percent), or with infinite parameters
    let u = f64::EPSILON / 2.0;
    let jacobi = |(n, a, b, x)| eval_jacobi(n, a, b, x);
    xsref::assert_cases(
        jacobi,
        0.05,
        &[
            ((-3.0 * u, -1.0 + u, -1.0 + u, 0.0), 0.25),
            ((-2.0 - 8.0 * u, -1.0 + 3.0 * u, -1.0 + 3.0 * u, 0.0), -1.776_356_839_400_250_3e-16),
        ],
    );
    // also for complex z, on and off the origin (mpmath)
    for (x, desired) in [(0.0, 0.250_000_000_000_000_06), (0.25, 0.062_500_000_000_000_05)] {
        let p = xsf::eval_jacobi(-3.0 * u, -1.0 + u, -1.0 + u, c64(x, 0.0));
        assert_eq!(p.im, 0.0, "{x}");
        xsref::assert_close(p.re, desired, 1e-15, x);
    }
    // nor by one from a `lam = 2a + 1` that rounds to an exact `n + lam` (mpmath), where the
    // series keeps none of the digits
    let a = 0.250_000_000_000_000_06;
    let input @ (n, a, b, x) = (-2.5, a, a, -1e-16);
    assert_close_atol(eval_jacobi(n, a, b, x), -5.426_659_300_410_11e-18, 0.0, 1e-17, input);
    xsref::assert_nan(jacobi, &[(1.0, f64::INFINITY, f64::INFINITY, 1e-8)]);

    // and the complex recurrence still uses such a degree away from the origin (mpmath:
    // 0.093683301849704395857, 0.032611483202643810132)
    let a = -0.25 + u;
    let jacobi_re = |(n, a, b, x)| eval_jacobi(n, a, b, c64(x, 0.0)).re;
    xsref::assert_cases(
        jacobi_re,
        5e-14,
        &[
            ((-100.5, a, a, 0.25), 0.093_683_301_849_704_4),
            ((-63.500_000_000_000_01, a, a, 0.25), 0.032_611_483_202_643_81),
        ],
    );
    // also where the roundings of `b` add up to more than an ulp of `n` (Arb)
    let a = -0.500_000_000_000_021_3;
    xsref::assert_cases(
        jacobi_re,
        5e-14,
        &[((-63.999_999_999_999_94, a, a, 0.25), 1.128_689_650_405_340_6e-14)],
    );
}

#[test]
fn test_eval_jacobi_complex_infinite_parameters() {
    xsref::assert_nan(
        |y| xsf::eval_jacobi(1.0, f64::INFINITY, f64::INFINITY, c64(1e-8, y)),
        &[0.0, -0.0, 1e-4, -1e-4],
    );

    let a = 0.75 * f64::MAX;
    let z = c64(-1.0, 0.0);
    let p = eval_jacobi(1.0, a, a, z);
    assert_close(p.re, -a, 0.0, (1.0, a, a, z));
    assert_eq!(p.im, 0.0);
}

#[test]
fn test_eval_jacobi_alpha_near_minus_one() {
    // `binom(n + alpha, n)` lost the digits of `alpha + 1`, and `hyp2f1` treated it as 0 (Arb)
    let jacobi_int = |(n, a, b, x)| eval_jacobi(n, a, b, x);
    xsref::assert_cases(
        jacobi_int,
        1e-12,
        &[((7, -1.0 + 1e-15, 2.0, -0.6), 1.370_879_999_999_999_2)],
    );
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-12,
        &[
            ((7.5, -1.0 + 1e-15, 2.0, -0.6), 1.337_487_196_225_991_4),
            ((7.5, -1.0 + 1e-15, 2.0, 1.0), 1.332_267_629_550_191_2e-16),
            ((46.5, -1.0 + 1e-14, -0.4, -0.57), 0.040_543_716_001_115_56),
        ],
    );
    xsref::assert_cases(
        |(n, a, b, z)| eval_jacobi(n, a, b, z),
        1e-12,
        &[(
            (7.5, -1.0 + 1e-15, 2.0, c64(-0.6, 0.25)),
            c64(6.901_490_182_319_64, -3.299_333_682_536_697),
        )],
    );

    // and at alpha = -1 with an integer degree, for any beta (Arb)
    xsref::assert_cases(
        jacobi_int,
        1e-12,
        &[
            ((5, -1.0, -0.9, -0.99), -5.342_672_184_935_159e-4),
            ((30, -1.0, 0.5, 0.3), 0.017_321_739_003_478_2),
            ((64, -1.0, 9.5, -0.75), -2_235.655_409_379_344_7),
        ],
    );
    xsref::assert_cases(
        |(n, a, b, x)| eval_sh_jacobi(n, a, b, x),
        1e-12,
        &[((10, -1.0, 2.5, 0.3), -0.655_967_500_183_011_9)],
    );

    // and with beta also near -1, where `alpha + beta + 2` cancelled (Arb)
    xsref::assert_cases(
        jacobi_int,
        1e-12,
        &[
            ((2, -0.999_999_999_999_98, -0.999_999_999_999_999_7, -0.5), -0.187_500_000_000_003_08),
            ((16, -0.999_999_999_999_996, -0.999_999_999_999_993, 0.58), -0.087_684_044_487_768_09),
        ],
    );

    // near alpha = -8 the recurrence cancels, but the result stays small (Arb: 3.7e-9)
    assert!(xsf::eval_jacobi(20_i32, -7.999_999_999_999_998, 1.0, 0.9585).abs() < 1e-8);
}

#[test]
fn test_eval_genlaguerre_noninteger_degree() {
    // Arb at the exact f64 inputs.
    xsref::assert_cases(
        |(n, a, x)| eval_genlaguerre(n, a, x),
        1e-15,
        &[
            ((98.6, 0.1, 0.0), 1.664_519_089_126_392_3),
            ((22.3, 12.0, 1.0), 90_705_301.586_398_7),
            ((38.75, -0.25, 20.5), 22.652_445_014_219_616),
            ((35.75, 8.25, 41.0), 41_073.229_335_293_785),
            ((0.125, 0.1, 64.0), -4.340_406_240_529_846_4e24),
            ((5.5, 0.0, 600.0), 3.248_787_352_853_416_5e244),
            ((100.5, 0.0, 1000.0), -1.993_696_305_123_465_4e293),
            ((5.5, 2.5, 600.0), 5.304_427_480_417_857e239),
            ((5.2, 0.0, 300.0), 3.077_026_591_314_662_7e116),
            ((4.2, 1.0, 300.0), -3.012_058_153_563_827_5e116),
            ((5.5, 0.0, 70.0), 4.610_523_910_265_021e20),
            ((68.9, 6.5, 556.0), -6.034_337_032_643_019e145),
            ((30.5, 4_999_999_900.0, 1e10), f64::NEG_INFINITY),
            ((42.5, 489_900.0, 1e6), f64::NEG_INFINITY),
            ((5.5, 0.0, -100.0), 463_517_416.701_492_1),
        ],
    );
}

#[test]
fn test_eval_genlaguerre_near_poles() {
    // Next to the poles at n + alpha = -1, -2, ... (Arb at the exact f64 inputs)
    xsref::assert_cases(
        |(n, a, x)| eval_genlaguerre(n, a, x),
        1e-14,
        &[
            ((-2.2, 1.2, -80.0), 1.379_263_404_880_339_2e-5),
            ((-3.7, 1.7, 2.5), -7.346_950_178_780_131e16),
            ((-1_021.000_000_001, 490.0, 0.0), 1.281_600_324_279_098_3e305),
        ],
    );
    xsref::assert_cases(
        |(n, a, z)| eval_genlaguerre(n, a, z),
        1e-14,
        &[((-2.2, 1.2, c64(-80.0, 30.0)), c64(8.294_614_231_832_663e-6, 8.519_623_609_107_437e-6))],
    );
}

#[test]
fn test_eval_laguerre_noninteger_degree() {
    // Arb near zeros on both sides of the origin.
    xsref::assert_cases(
        |(n, x)| eval_laguerre(n, x),
        1e-15,
        &[
            ((1.25, 0.8485), 5.206_124_303_626_296e-6),
            ((37.125, 14.75), 1.179_973_284_783_235_4),
            ((-19.75, -6.0), -1.193_152_645_330_291_6e-5),
        ],
    );
}

#[test]
fn test_eval_genlaguerre_large_degree() {
    // Arb at the exact f64 inputs; the last value is -1e345
    let cases = [
        ((1500, 20.0, 400.0), -8.151_077_775_869_464e90),
        ((5000, 0.5, 30.0), 336_280.120_917_786_2),
        ((200_000, -0.5, 7.0), -0.028_785_080_858_548_744),
        ((3_000_000, 2.5, 12.0), 12_683_301.129_970_197),
        ((100_000_000, 0.0, 0.5), -0.004_348_345_886_785_008),
        ((100_000, 0.0, 1600.0), f64::NEG_INFINITY),
    ];
    xsref::assert_cases(|(n, a, x)| eval_genlaguerre(n, a, x), 1e-14, &cases);
    let cases = cases.map(|((n, a, x), y)| ((f64::from(n), a, x), y));
    xsref::assert_cases(|(n, a, x)| eval_genlaguerre(n, a, x), 1e-14, &cases);
    let cases = [
        ((2_000_000.5, 1.5, 100.0), 3.695_581_733_360_646_7e22),
        // next to a zero
        ((900.0, 1.0, 1241.0), -2.026_267_729_026_248e264),
    ];
    xsref::assert_cases(|(n, a, x)| eval_genlaguerre(n, a, x), 1e-14, &cases);

    // batches that need the recurrence for some or none of the points
    let x = [-1.0, 0.5, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 90.0, 2e4];
    assert_eq!(eval_genlaguerre(3000, 0.5, x), x.map(|x| eval_genlaguerre(3000, 0.5, x)));
}

#[test]
fn test_eval_genlaguerre_large_degree_alpha_digits() {
    // Arb at the exact f64 inputs, where rounding errors add up over the degrees
    xsref::assert_cases(
        |(n, a, x)| eval_genlaguerre(n, a, x),
        1e-13,
        &[
            ((72_900, 8.54, 0.312), 4.597_052_200_836_083e20),
            ((46_000, -0.13, 0.96), 0.009_319_199_777_663_644),
            ((500_000, -0.9, 2e-7), 3.493_575_334_949_57e-8),
        ],
    );
    xsref::assert_cases(
        |(n, a, x)| eval_genlaguerre(n, a, x),
        1e-13,
        &[((20_000.5, -0.3, 1.0), 0.017_319_656_035_727_094)],
    );
}

#[test]
fn test_eval_genlaguerre_overflow() {
    // Arb at the exact f64 inputs, near and past the overflow threshold.
    let cases =
        [((336, -0.125, 1443.0), 9.732_611_761_913_405e307), ((622, 0.5, 2615.0), f64::INFINITY)];
    xsref::assert_cases(|(n, a, x)| eval_genlaguerre(n, a, x), 1e-13, &cases);
    let cases = cases.map(|((n, a, x), y)| ((f64::from(n), a, x), y));
    xsref::assert_cases(|(n, a, x)| eval_genlaguerre(n, a, x), 1e-13, &cases);
    xsref::assert_cases(
        |(n, a, z)| eval_genlaguerre(n, a, z),
        1e-13,
        &[
            (
                (336.0, -0.125, c64(1443.0, 1.0)),
                c64(9.085_090_217_460_177e307, 3.498_797_172_556_984e307),
            ),
            (
                (563.0, -0.9925, c64(1431.0, -0.1671)),
                c64(f64::NEG_INFINITY, -8.089_965_667_014_965e307),
            ),
            (
                (654.0, -0.5, c64(1002.7, 339.4)),
                c64(1.447_184_699_360_709_8e307, 4.789_357_070_569_154e307),
            ),
        ],
    );
    assert_close(
        eval_genlaguerre(336, -0.125, [1443.0, 1444.0, 1443.5, 10.0, 100.0]),
        [
            9.732_611_761_913_405e307,
            1.405_238_909_047_88e308,
            1.169_559_133_621_093_3e308,
            -5.025_062_514_067_619,
            -1.897_869_261_500_503e20,
        ],
        1e-13,
        336,
    );
}

#[test]
fn test_eval_genlaguerre_binom_overflow() {
    // binom(n + alpha, n) overflows (Arb).
    let points = [100.0, 200.0, 300.0, 400.0, 600.0];
    let values = [
        5.454_526_890_486_421e303,
        -2.583_805_561_475_634_3e235,
        -1.989_308_336_145_551_1e204,
        -2.565_419_564_434_08e188,
        -1.029_513_589_887_295_2e179,
    ];
    assert_close(eval_genlaguerre(600, 600.0, points), values, 1e-15, 600);
    let cases = [
        ((600.0, 600.0, 600.0), -1.029_513_589_887_295_2e179),
        ((600.5, 600.0, 600.0), -1.349_485_125_400_733e179),
        // The ratio to the binomial underflows.
        ((1115.0, 5.184e4, 7.469e4), f64::NEG_INFINITY),
        // Next to a zero, the sign needs more digits.
        ((1068.0, 307.557_820_942_649_3, 1_804.183_394_823_709_5), f64::INFINITY),
        ((600.0, 1e40, 1.0), f64::INFINITY),
    ];
    xsref::assert_cases(|(n, a, x)| eval_genlaguerre(n, a, x), 1e-13, &cases);
    assert_close(
        eval_genlaguerre(600.0, 600.0, c64(600.0, 1.0)),
        c64(-1.589_007_959_935_861_6e179, -5.641_215_539_692_812e178),
        1e-13,
        (600, 600, "600 + i"),
    );
}

#[test]
fn test_eval_laguerre_overflow() {
    // Arb at the exact f64 inputs, near and past the overflow threshold.
    let cases = [((526, 1425.0), 4.139_205_582_658_940_3e307), ((804, 2666.0), f64::NEG_INFINITY)];
    xsref::assert_cases(|(n, x)| eval_laguerre(n, x), 1e-13, &cases);
    // Arb at the exact f64 inputs. The complex fallback retains more digits at degree 526.
    xsref::assert_cases(
        |(n, z)| eval_laguerre(n, z),
        3e-15,
        &[
            ((526.0, c64(1425.0, 0.0)), c64(4.139_205_582_658_940_3e307, 0.0)),
            (
                (526.0, c64(1425.0, 1e-8)),
                c64(4.139_205_582_658_941e307, 1.541_752_566_691_619_2e298),
            ),
        ],
    );
    // Downscaling the real part can underflow the imaginary part. Check it separately (Arb).
    let z = c64(1e120, 1e-220);
    let y = eval_laguerre(3.0, z);
    assert_eq!(y.re, f64::NEG_INFINITY);
    assert_close(y.im, -5e19, f64::EPSILON, z);
    assert_close(
        eval_laguerre(804, [2666.0, 1425.0, 2615.0, 0.5, 100.0]),
        [
            f64::NEG_INFINITY,
            -5.360_001_222_397_883e307,
            f64::NEG_INFINITY,
            -0.008_550_453_870_679_153,
            -6.480_022_288_589_034e19,
        ],
        1e-13,
        804,
    );
}

#[test]
fn test_eval_genlaguerre_alpha_near_minus_one() {
    // `binom(n + alpha, n)` lost the digits of `alpha + 1` (mpmath)
    xsref::assert_cases(
        |(n, a, x)| eval_genlaguerre(n, a, x),
        1e-13,
        &[
            ((30, -1.0 + 1e-14, 10.0), -10.969_942_483_703_025),
            ((20, -1.0 + 1e-12, 3.0), -0.312_622_172_273_621_26),
            ((7, -1.0 + 1e-15, 2.5), -0.554_044_208_829_365),
            ((2, -0.999_999_999_999_99, 0.5), -0.375),
        ],
    );
    let genlaguerre = |(n, a, x)| eval_genlaguerre(n, a, x);
    xsref::assert_cases(
        genlaguerre,
        1e-13,
        &[
            ((25.0, -1.0 + 1e-13, 4.0), -0.131_747_458_557_938_53),
            ((40.0, -1.0 + 1e-6, 25.0), 19_671.412_951_251_726),
            ((3.0, -0.999_999_999_999_999_8, 2.0), 0.666_666_666_666_666_5),
        ],
    );

    // also for 0 < n < 1 (Arb)
    let jacobi = |(n, a, b, x)| eval_jacobi(n, a, b, x);
    xsref::assert_cases(
        genlaguerre,
        1e-13,
        &[((0.1, -0.999_999_999_999_999_8, 0.334_97), -0.391_281_618_882_654_9)],
    );
    xsref::assert_cases(
        jacobi,
        1e-13,
        &[((0.2, -0.999_999_999_999_999_7, -0.95, -0.5), 0.625_966_941_316_431)],
    );

    // and for -1 < n < 0, where `n + alpha` rounds and `n + alpha + 1` is small (Arb)
    let (n, a) = (-6.661_338_147_750_937e-16, -0.999_999_999_999_999_7);
    xsref::assert_cases(
        jacobi,
        1e-14,
        &[((n, a, a, 1.951_979_606_814_802), -1.951_979_606_814_803)],
    );
    xsref::assert_cases(genlaguerre, 1e-14, &[((n, a, 2.5), -23.364_987_921_406_963)]);
    xsref::assert_nan(jacobi, &[(-0.25, f64::NEG_INFINITY, 0.5, 1.0)]);

    // and for subnormal n, where `1 / (n B(alpha + 1, n))` overflows (Arb: 1)
    xsref::assert_cases(genlaguerre, 1e-15, &[((1e-310, -0.75, 0.0), 1.0)]);
    xsref::assert_cases(jacobi, 1e-15, &[((1e-310, -0.75, 0.0, 1.0), 1.0)]);

    // alpha >= -0.5 keeps `binom(n + alpha, n)`, also for n > 2^53 (mpmath: 0.999999999999998)
    xsref::assert_cases(
        genlaguerre,
        1e-14,
        &[((2.0_f64.powi(54), -2.0_f64.powi(-54), 0.0), 0.999_999_999_999_997_9)],
    );
}

#[test]
fn test_eval_jacobi_eq_legendre() {
    // manual test cases
    let xs = [-5.0, -2.0, -1.0, -0.5, -0.2, 0.0, 0.2, 0.5, 1.0, 2.0, 5.0];
    let ns = [0, 1, 2, 3, 4, 8, 15];
    for n in ns {
        let p0 = xs.map(|x| xsf::legendre_p(n, x));
        assert!(p0.iter().all(|p| p.is_finite()), "{p0:?}");

        // the sign of a zero is ignored: `-0.0 + 0.0` is `+0.0`
        let pi = xs.map(|x| eval_jacobi(n, 0.0, 0.0, x) + 0.0);
        xsref::assert_close(pi, p0.map(|p| p + 0.0), 1e-13, n);

        let pf = xs.map(|x| eval_jacobi(f64::from(n), 0.0, 0.0, x));
        assert_close_atol(pf, p0, 1e-12, f64::EPSILON, (n, xs));

        let pc = xs.map(|x| eval_jacobi(f64::from(n), 0.0, 0.0, c64(x, 0.0)).re);
        // the xsf hyp2f1 implementation for complex numbers isn't very accurate
        assert_close_atol(pc, p0, 1e-7, 1e-8, (n, xs));
    }
}

#[test]
fn test_eval_jacobi_scipy() {
    // test data obtained from `scipy.special.eval_jacobi`
    let xs = [-5.0, -1.0, -0.1, 0.0, 0.1, 1.0, 5.0];
    let ns = [0, 1, 2, 3];

    let expect_1_0 = [
        [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        [-7.0, -1.0, 0.35, 0.5, 0.65, 2.0, 8.0],
        [57.0, 1.0, -0.575, -0.5, -0.375, 3.0, 67.0],
        [-491.0, -1.0, -0.173_125, -0.375, -0.539_375, 4.0, 584.0],
    ];
    let expect_0_1 = [
        [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        [-8.0, -2.0, -0.65, -0.5, -0.35, 1.0, 7.0],
        [67.0, 3.0, -0.375, -0.5, -0.575, 1.0, 57.0],
        [-584.0, -4.0, 0.539_375, 0.375, 0.173_125, 1.0, 491.0],
    ];
    let expect_1_1 = [
        [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        [-10.0, -2.0, -0.2, 0.0, 0.2, 2.0, 10.0],
        [93.0, 3.0, -0.7125, -0.75, -0.7125, 3.0, 93.0],
        [-860.0, -4.0, 0.293, 0.0, -0.293, 4.0, 860.0],
    ];
    let expect_h_h = [
        [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        [-7.5, -1.5, -0.15, 0.0, 0.15, 1.5, 7.5],
        [61.875, 1.875, -0.6, -0.625, -0.6, 1.875, 61.875],
        [-535.9375, -2.1875, 0.214_375, 0.0, -0.214_375, 2.1875, 535.9375],
    ];
    let expect_h_nh = [
        [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        [-4.5, -0.5, 0.4, 0.5, 0.6, 1.5, 5.5],
        [33.375, 0.375, -0.435, -0.375, -0.285, 1.875, 40.875],
        [-275.3125, -0.3125, -0.1775, -0.3125, -0.4225, 2.1875, 337.1875],
    ];
    let expect_nh_nh = [
        [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        [-2.5, -0.5, -0.05, 0.0, 0.05, 0.5, 2.5],
        [18.375, 0.375, -0.3675, -0.375, -0.3675, 0.375, 18.375],
        [-151.5625, -0.3125, 0.0925, 0.0, -0.0925, 0.3125, 151.5625],
    ];
    let expect = [
        (1.0, 0.0, expect_1_0),
        (0.0, 1.0, expect_0_1),
        (1.0, 1.0, expect_1_1),
        (0.5, 0.5, expect_h_h),
        (0.5, -0.5, expect_h_nh),
        (-0.5, -0.5, expect_nh_nh),
    ];

    for (alpha, beta, expected) in expect {
        for (i, &n) in ns.iter().enumerate() {
            let p_i32 = xs.map(|x| eval_jacobi(n, alpha, beta, x));
            assert_close_atol(p_i32, expected[i], 1e-14, f64::EPSILON, (n, alpha, beta));

            let p_f64 = xs.map(|x| eval_jacobi(f64::from(n), alpha, beta, x));
            assert_close_atol(p_f64, expected[i], 1e-14, f64::EPSILON, (n, alpha, beta));
        }
    }
}

#[test]
fn test_eval_legendre_eq_legendre_f64() {
    // manual test cases
    let xs = [-5.0, -2.0, -1.0, -0.5, -0.2, 0.0, 0.2, 0.5, 1.0, 2.0, 5.0];
    let ns = [0, 1, 2, 3, 4, 8, 15];
    for n in ns {
        let p0 = xs.map(|x| xsf::legendre_p(n, x));
        assert!(p0.iter().all(|p| p.is_finite()), "{p0:?}");

        // the sign of a zero is ignored: `-0.0 + 0.0` is `+0.0`
        let pi = xs.map(|x| eval_legendre(n, x) + 0.0);
        xsref::assert_close(pi, p0.map(|p| p + 0.0), 1e-13, n);

        let pf = xs.map(|x| eval_legendre(f64::from(n), x));
        assert_close_atol(pf, p0, 1e-12, f64::EPSILON, (n, xs));
    }
}

/// The bits of `x`, or `None` for NaN: the sign and payload of arithmetic NaNs are unspecified.
fn bits(x: f64) -> Option<u64> {
    (!x.is_nan()).then_some(x.to_bits())
}

macro_rules! batch_case {
    ($name:literal, $eval:ident) => {
        ($name, $eval, |n, x| $eval(n, x), $eval)
    };
    ($name:literal, $eval:ident, ($n:ident, $($param:ident),+)) => {
        (
            $name,
            |($n, $($param),+), x| $eval($n, $($param),+, x),
            |($n, $($param),+), x| $eval($n, $($param),+, x),
            |($n, $($param),+), x| $eval($n, $($param),+, x),
        )
    };
}

macro_rules! check_batch_lengths {
    ($check:ident, $last:literal $(, $arg:expr)* $(,)?) => {
        $check::<0>($($arg),*);
        $check::<1>($($arg),*);
        $check::<3>($($arg),*);
        $check::<4>($($arg),*);
        $check::<5>($($arg),*);
        $check::<$last>($($arg),*);
    };
}

#[test]
fn test_eval_legendre_batch_matches_scalar_bits() {
    fn check<const L: usize>(n: i32, points: &[f64]) {
        check_batch_bits::<_, L>(n, points, &[batch_case!("Legendre", eval_legendre)]);
    }

    let cutoff = 1e-5_f64;
    let below_cutoff = cutoff.next_down();
    let points = [
        -1.0,
        -1.0 + f64::EPSILON,
        -0.75,
        -0.25,
        -cutoff,
        cutoff,
        0.25,
        0.75,
        1.0 - f64::EPSILON,
        1.0,
        1.0 + f64::EPSILON,
        2.0,
        -2.0,
        f64::MAX,
        -f64::MAX,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NAN,
        f64::from_bits(0xfff8_0000_0000_0035),
        -below_cutoff,
        -DENORM_MIN,
        -0.0,
        0.0,
        DENORM_MIN,
        below_cutoff,
    ];
    for n in [-301, -50, -3, -2, -1, 0, 1, 2, 49, 50, 300] {
        check_batch_lengths!(check, 7, n, &points);
    }
}

#[test]
fn test_eval_orthogonal_wrappers_batch_matches_scalar_bits() {
    fn check<const L: usize>(n: i32, points: &[f64]) {
        check_batch_bits::<_, L>(
            (n, 0.25, 0.5),
            points,
            &[batch_case!("shifted Jacobi", eval_sh_jacobi, (n, a, b))],
        );
        check_batch_bits::<_, L>(
            (n, 1.75, 1.5),
            points,
            &[batch_case!("generalized Gegenbauer", eval_gengegenbauer, (n, p, q))],
        );
        check_batch_bits::<_, L>(n, points, &[batch_case!("shifted Legendre", eval_sh_legendre)]);
    }

    let adjacent_to_half = 0.5_f64.next_up();
    let points = [2.0_f64.powi(-55), 0.25, 0.75, 1.0, adjacent_to_half];
    for n in [0, 1, 2, 11, 50] {
        check::<0>(n, &points);
        check::<5>(n, &points);
    }
}

#[test]
fn test_eval_gegenbauer_eq_self() {
    // manual test cases
    let xs = [0.0, 1.0, -1.0, 1e-6, -1e-6, 2.0, f64::INFINITY, f64::NEG_INFINITY, f64::NAN];
    let zs = [c64(0.5, 0.0), c64(-0.5, 0.0), c64(1.0, 0.0), c64(-1.0, 0.0)];
    let ns = [0, 1, 2, 3, 4, 11];
    let alphas = [0.0, 0.5, 1.0, 2.0];
    for &n in &ns {
        for &alpha in &alphas {
            let c_i32 = xs.map(|x| eval_gegenbauer(n, alpha, x));
            let c_f64 = xs.map(|x| eval_gegenbauer(f64::from(n), alpha, x));
            assert_close_atol(c_i32, c_f64, 1.5e-14, 1.5e-14, (n, alpha));

            let c_f64 = zs.map(|z| eval_gegenbauer(f64::from(n), alpha, z.re));
            let c_c64 = zs.map(|z| eval_gegenbauer(f64::from(n), alpha, z).re);
            assert_close_atol(c_c64, c_f64, 1e-8, 1e-12, (n, alpha));
        }
    }
}

#[test]
fn test_eval_genlaguerre_scipy() {
    // test data obtained from `scipy.special.eval_genlaguerre`
    let xs = [-5.0, -1.0, -0.1, 0.0, 0.1, 1.0, 5.0];
    let ns = [0, 1, 2, 3];

    let expect_0 = [
        [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        [6.0, 2.0, 1.1, 1.0, 0.9, 0.0, -4.0],
        [23.5, 3.5, 1.205, 1.0, 0.805, -0.5, 3.5],
        [
            74.333_333_333_333_33,
            5.666_666_666_666_667,
            1.315_166_666_666_666_7,
            1.0,
            0.714_833_333_333_333_3,
            -0.666_666_666_666_666_7,
            2.666_666_666_666_666_7,
        ],
    ];
    let expect_1 = [
        [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        [7.0, 3.0, 2.1, 2.0, 1.9, 1.0, -3.0],
        [30.5, 6.5, 3.305, 3.0, 2.705, 0.5, 0.5],
        [
            104.833_333_333_333_33,
            12.166_666_666_666_667,
            4.620_166_666_666_667,
            4.0,
            3.419_833_333_333_333_3,
            -0.166_666_666_666_666_7,
            3.166_666_666_666_666_7,
        ],
    ];
    let expect_h = [
        [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        [6.5, 2.5, 1.6, 1.5, 1.4, 0.5, -3.5],
        [26.875, 4.875, 2.13, 1.875, 1.63, -0.125, 1.875],
        [
            88.645_833_333_333_33,
            8.479_166_666_666_667,
            2.642_666_666_666_666_7,
            2.1875,
            1.767_333_333_333_333_3,
            -0.604_166_666_666_666_7,
            3.229_166_666_666_666_7,
        ],
    ];
    let expect_nh = [
        [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        [5.5, 1.5, 0.6, 0.5, 0.4, -0.5, -4.5],
        [20.375, 2.375, 0.53, 0.375, 0.23, -0.625, 5.375],
        [
            61.770_833_333_333_333,
            3.604_166_666_666_666_7,
            0.512_666_666_666_666_7,
            0.3125,
            0.137_333_333_333_333_33,
            -0.479_166_666_666_666_7,
            1.354_166_666_666_666_7,
        ],
    ];
    let expect = [(0.0, expect_0), (1.0, expect_1), (0.5, expect_h), (-0.5, expect_nh)];

    for (alpha, expected) in expect {
        for (i, &n) in ns.iter().enumerate() {
            let p_i32 = xs.map(|x| eval_genlaguerre(n, alpha, x));
            assert_close_atol(p_i32, expected[i], 1e-15, f64::EPSILON, (n, alpha));

            let p_f64 = xs.map(|x| eval_genlaguerre(f64::from(n), alpha, x));
            assert_close_atol(p_f64, expected[i], 1e-14, f64::EPSILON, (n, alpha));
        }
    }
}

#[test]
fn test_eval_laguerre_scipy() {
    // test data obtained from `scipy.special.eval_laguerre`
    let xs = [-5.0, -1.0, -0.1, 0.0, 0.1, 1.0, 5.0];
    let ns = [0, 1, 2, 3, 4, 5, 6, 7, 8];

    let expect = [
        [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        [6.0, 2.0, 1.1, 1.0, 0.9, 0.0, -4.0],
        [23.5, 3.5, 1.205, 1.0, 0.805, -0.5, 3.5],
        [
            74.333_333_333_333_33,
            5.666_666_666_666_667,
            1.315_166_666_666_666_7,
            1.0,
            0.714_833_333_333_333_3,
            -0.666_666_666_666_666_7,
            2.666_666_666_666_666_7,
        ],
        [
            205.375,
            8.708_333_333_333_333,
            1.430_670_833_333_333_3,
            1.0,
            0.629_337_5,
            -0.625,
            -1.291_666_666_666_666_7,
        ],
        [
            515.583_333_333_333_3,
            12.883_333_333_333_333,
            1.551_687_583_333_333_3,
            1.0,
            0.548_354_083_333_333_3,
            -0.466_666_666_666_666_7,
            -3.166_666_666_666_666_7,
        ],
        [
            1_203.743_055_555_555_6,
            18.509_722_222_222_222,
            1.678_396_334_722_222_2,
            1.0,
            0.471_728_668_055_555_6,
            -0.256_944_444_444_444_4,
            -2.090_277_777_777_777_8,
        ],
        [
            2_653.410_714_285_714_7,
            25.976_587_301_587_3,
            1.810_980_926_408_730_7,
            1.0,
            0.399_310_759_702_381_06,
            -0.040_476_190_476_190_44,
            0.325_396_825_396_825_6,
        ],
        [
            5_580.251_612_103_175,
            35.757_167_658_730_154,
            1.949_629_705_714_534_2,
            1.0,
            0.330_953_705_397_073_47,
            0.153_993_055_555_555_56,
            2.235_739_087_301_587,
        ],
    ];

    for (i, &n) in ns.iter().enumerate() {
        let p_i32 = xs.map(|x| eval_laguerre(n, x));
        assert_close_atol(p_i32, expect[i], 1e-15, f64::EPSILON, (n, xs));

        let p_f64 = xs.map(|x| eval_laguerre(f64::from(n), x));
        assert_close_atol(p_f64, expect[i], 2e-14, f64::EPSILON, (n, xs));
    }

    // also next to integer degrees, for x past ln(f64::MAX) (Arb)
    xsref::assert_cases(
        |(n, x)| eval_laguerre(n, x),
        1e-14,
        &[
            ((3.999, 731.5), 5.790_448_774_634_848e301),
            ((4.001, 731.5), -5.731_971_187_185_913e301),
            ((1.001, 720.0), 9.486_615_237_278_928e303),
        ],
    );
}

fn test_orthogonal_poly<N, F, G>(eval_int: F, eval_f64: G, expected: &[&dyn Fn(f64) -> f64])
where
    N: num_traits::FromPrimitive,
    F: Fn(N, f64) -> f64,
    G: Fn(f64, f64) -> f64,
{
    let xs = [-5.0, -1.0, -0.1, 0.0, 0.1, 1.0, 5.0];
    for (n, &expect_fn) in expected.iter().enumerate() {
        let y_expect = xs.map(expect_fn);
        let y_actual_int = xs.map(|x| eval_int(N::from_usize(n).unwrap(), x));
        let n_f64 = n.to_f64().unwrap();
        let y_actual_f64 = xs.map(|x| eval_f64(n_f64, x));
        assert_close_atol(y_actual_int, y_expect, 1e-15, f64::EPSILON, (n, xs));
        assert_close_atol(y_actual_f64, y_expect, 1e-15, f64::EPSILON, (n, xs));
    }
}

#[test]
fn test_eval_hermite_he() {
    test_orthogonal_poly::<u32, _, _>(
        eval_hermite_he,
        eval_hermite_he,
        &[&|_| 1.0, &|x| x, &|x| x * x - 1.0, &|x| x * x * x - 3.0 * x],
    );
}

#[test]
fn test_eval_hermite_h() {
    test_orthogonal_poly::<u32, _, _>(
        eval_hermite_h,
        eval_hermite_h,
        &[&|_| 1.0, &|x| 2.0 * x, &|x| 4.0 * x * x - 2.0, &|x| 8.0 * x * x * x - 12.0 * x],
    );
}

#[test]
fn test_eval_hermite_real_degree_neg_x() {
    // the first from Arb and mpmath, the rest from mpmath; these were NaN (the tolerance is
    // limited by the accuracy of `hyp1f1`)
    let h = |(n, x)| eval_hermite_h(n, x);
    let he = |(n, x)| eval_hermite_he(n, x);
    xsref::assert_cases(
        h,
        1e-10,
        &[
            ((2.625, -5.375), -18_568_893_765.171_894),
            ((3.3, -0.7), 5.292_284_105_801_645),
            ((-15.3, -8.0), 9.165_934_848_962_248e29),
            ((40.5, -3.0), -6.302_852_583_554_227e31),
        ],
    );
    xsref::assert_cases(
        he,
        1e-10,
        &[
            ((2.5, -1.5), 2.234_925_546_810_356),
            ((17.25, -6.0), 110_811_784_506.491_07),
            ((-0.5, -9.5), 1.824_056_114_304_247_2e19),
        ],
    );

    // Arb, including the cancellation case from #3131.
    xsref::assert_cases(
        he,
        1e-13,
        &[((26.84, -9.288), 9.431_099_218_065_105e20), ((0.5, -0.0), 0.581_368_317_019_118_6)],
    );
    xsref::assert_cases(h, 1e-13, &[((0.5, -0.0), 0.691_367_339_036_293_3)]);
}

#[test]
fn test_eval_hermite_negative_integer_degree_neg_x() {
    // mpmath; H_n has no parity for n < 0, e.g. H_{-1}(x) = sqrt(pi)/2 e^(x^2) erfc(x)
    xsref::assert_cases(
        |(n, x)| eval_hermite_h(n, x),
        1e-14,
        &[
            ((-1.0, -1.999), 96.160_046_802_329_64),
            ((-3.0, -0.5), 0.773_837_912_638_887_6),
            ((-50.0, -10.0), 1.007_433_655_655_245e32),
        ],
    );
    xsref::assert_cases(
        |(n, x)| eval_hermite_he(n, x),
        1e-14,
        &[
            ((-2.0, -2.5), 142.740_828_644_349_21),
            ((-10.0, -5.0), 11_323_616.674_348_935),
            ((-5.0, -0.1), 0.194_271_792_571_189_13),
        ],
    );
}

#[test]
fn test_eval_hermite_negative_degree_large_neg_x() {
    // Arb; H was inf or NaN here, since the Kummer M terms overflow (or 1 / Gamma underflows)
    // before their sum comes back into range; the last two use logarithms (hence the tolerance)
    let h = |(n, x)| eval_hermite_h(n, x);
    let he = |(n, x)| eval_hermite_he(n, x);
    xsref::assert_cases(
        h,
        1e-12,
        &[
            ((-300.0, -26.0), 7.292_328_481_376_246e116),
            ((-300.0, -27.0), 1.080_723_992_709_821_7e144),
            ((-452.0, -31.5), 3.202_471_036_263_673e122),
            ((-400.5, -28.25), 5.967_529_707_942_022e76),
        ],
    );
    xsref::assert_cases(
        he,
        1e-12,
        &[
            ((-300.0, -20.0), 1.353_906_919_218_835e-105),
            ((-452.5, -25.5), 5.300_736_091_746_186e-184),
        ],
    );

    // n is too small for 1 - (1 - n) / 2 to keep it
    xsref::assert_cases(h, 1e-14, &[((-1e-20, -10.0), 4.788_753_000_993_948e22)]);
    xsref::assert_cases(he, 1e-14, &[((-1e-20, -10.0), 14.130_199_579_030_07)]);
}

#[test]
fn test_eval_hermite_negative_degree_near_underflow() {
    // Arb at the exact binary64 arguments.
    xsref::assert_cases(
        |(n, x)| eval_hermite_h(n, x),
        1e-14,
        &[
            ((-342.0, -7.87), 2.605_547_441_335_245e-307),
            ((-338.2, -7.5), 5.221_773_884_611_021e-308),
        ],
    );
}

#[test]
fn test_eval_hermite_negative_integer_kummer_overflow() {
    // Arb at the exact binary64 arguments.
    xsref::assert_cases(
        |(n, x)| eval_hermite_h(n, x),
        5e-14,
        &[((-600.0, -31.0), 3.404_066_397_481_739_5e-63)],
    );
    xsref::assert_cases(
        |(n, x)| eval_hermite_he(n, x),
        5e-14,
        &[((-600.0, -45.0), 4.639_117_125_357_654e55)],
    );
    assert_close(eval_hermite_h(-5.0, -1e100), f64::INFINITY, 0.0, (-5.0, -1e100));
    assert_close(eval_hermite_he(-5.0, -1e100), f64::INFINITY, 0.0, (-5.0, -1e100));
}

#[test]
fn test_eval_hermite_negative_degree_kummer_overflow() {
    // Arb at the exact binary64 arguments.
    xsref::assert_cases(
        |(n, x)| eval_hermite_h(n, x),
        5e-14,
        &[
            ((-600.2, -31.0), 1.968_045_812_158_294_2e-63),
            ((-1025.0, -50.0), 2.720_722_326_816_707_3e224),
        ],
    );
    xsref::assert_cases(
        |(n, x)| eval_hermite_he(n, x),
        5e-14,
        &[((-600.2, -45.0), 2.884_689_470_192_723e55)],
    );
    assert_close(eval_hermite_h(-5.25, -1e100), f64::INFINITY, 0.0, (-5.25, -1e100));
}

#[test]
fn test_eval_hermite_negative_fractional_kummer_overflow() {
    // Arb at the exact binary64 arguments.
    let tiny_degree = -DENORM_MIN;
    xsref::assert_cases(
        |(n, x)| eval_hermite_h(n, x),
        5e-14,
        &[
            ((-1e-20, -27.0), 2.619_309_765_806_416_7e295),
            ((tiny_degree, -27.0), 1.000_000_012_941_109_7),
        ],
    );
    xsref::assert_cases(
        |(n, x)| eval_hermite_he(n, x),
        5e-14,
        &[((-1e-20, -38.183_766_184_073_56), 2.619_309_765_805_989_6e295)],
    );
    assert_close(eval_hermite_h(tiny_degree, -40.0), f64::INFINITY, 0.0, (tiny_degree, -40.0));
}

#[test]
fn test_eval_hermite_neg_x_overflow() {
    // mpmath; x^2 overflows, and H_n(x) -> inf / Gamma(-n) for x -> -inf
    let h = [
        eval_hermite_h(-1.5, -1e155),
        eval_hermite_h(0.5, -1e200),
        eval_hermite_h(-300.0, f64::NEG_INFINITY),
        eval_hermite_he(1.5, -2e154),
        eval_hermite_he(170.5, f64::NEG_INFINITY),
    ];
    let h_expected =
        [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY];
    assert_close(h, h_expected, 0.0, "negative x overflow");
}

#[test]
fn test_eval_hermite_real_degree_pos_x() {
    // Arb, mpmath; with `hypu` these were NaN or had relative errors of up to 7e-7
    xsref::assert_cases(
        |(n, x)| eval_hermite_h(n, x),
        1e-12,
        &[
            ((41.75, 7.375), 1.268_756_886_333_502_9e43),
            ((41.375, 6.0), -9.263_448_559_927_809e37),
            ((46.8125, 3.65625), 4.828_573_730_463_694e38),
        ],
    );
    xsref::assert_cases(
        |(n, x)| eval_hermite_he(n, x),
        1e-12,
        &[
            ((38.5625, 8.6875), 1.533_866_777_770_011_2e29),
            ((24.5, 3.0), 1_012_043_943_914.947),
            ((44.8125, 5.9375), 1.760_567_875_576_497e31),
        ],
    );
    // large x^2, and a degree above the gamma overflow (Arb)
    xsref::assert_cases(
        |(n, x)| eval_hermite_h(n, x),
        5e-15,
        &[((2.5, 20.0), 10_095.569_578_634_513), ((200.5, 1.5), -6.425_966_913_427_323e217)],
    );
    xsref::assert_cases(
        |(n, x)| eval_hermite_he(n, x),
        5e-15,
        &[((2.5, 30.0), 4_919.232_506_907_045)],
    );
}

#[test]
fn test_eval_chebyshev_t() {
    test_orthogonal_poly::<i32, _, _>(
        eval_chebyshev_t,
        eval_chebyshev_t,
        &[&|_| 1.0, &|x| x, &|x| 2.0 * x * x - 1.0, &|x| 4.0 * x * x * x - 3.0 * x],
    );
}

#[test]
fn test_eval_chebyshev_u() {
    test_orthogonal_poly::<i32, _, _>(
        eval_chebyshev_u,
        eval_chebyshev_u,
        &[&|_| 1.0, &|x| 2.0 * x, &|x| 4.0 * x * x - 1.0, &|x| 8.0 * x * x * x - 4.0 * x],
    );
}

type BatchCase<N, const L: usize> =
    (&'static str, fn(N, [f64; L]) -> [f64; L], fn(N, &[f64]) -> Vec<f64>, fn(N, f64) -> f64);

fn check_batch_bits<N: Copy + Debug, const L: usize>(
    params: N,
    points: &[f64],
    cases: &[BatchCase<N, L>],
) {
    let starts = if L == 0 { 1 } else { points.len() };
    for start in 0..starts {
        let x = array::from_fn(|i| points[(start + i) % points.len()]);
        for &(name, batch, slice, scalar) in cases {
            let from_slice = slice(params, &x);
            assert_eq!(from_slice.len(), L, "{name}, {params:?}");
            for ((x, y), z) in x.into_iter().zip(batch(params, x)).zip(from_slice) {
                let expected = bits(scalar(params, x));
                assert_eq!(bits(y), expected, "{name}, array L={L}, {params:?}, x={x:?}");
                assert_eq!(bits(z), expected, "{name}, slice L={L}, {params:?}, x={x:?}");
            }
        }
    }
}

const BATCH_NANS: [f64; 3] =
    [f64::NAN, f64::from_bits(0xfff8_0000_0000_0035), f64::from_bits(0x7ff0_0000_0000_0035)];

const BATCH_POINTS: [f64; 21] = [
    -1.0,
    -0.75,
    -0.5,
    -DENORM_MIN,
    -0.0,
    0.0,
    DENORM_MIN,
    0.25,
    0.5,
    0.75,
    1.0,
    1.0 + f64::EPSILON,
    2.0,
    -2.0,
    f64::MAX,
    -f64::MAX,
    f64::INFINITY,
    f64::NEG_INFINITY,
    BATCH_NANS[0],
    BATCH_NANS[1],
    BATCH_NANS[2],
];

#[test]
fn test_eval_jacobi_batch_matches_scalar_bits() {
    fn check<const L: usize>() {
        let cases: [BatchCase<(i32, f64, f64), L>; 1] =
            [batch_case!("Jacobi", eval_jacobi, (n, a, b))];
        let near_minus_one = -1.0 + f64::EPSILON / 2.0;
        let large = 2.0_f64.powi(342);
        for n in [-3, 0, 1, 2, 3, 50, 300] {
            for (a, b) in [
                (0.5, 0.5),
                (2.5, -0.5),
                (-1.0, 0.5),
                (0.0, -0.0),
                (near_minus_one, 0.5),
                (0.5, near_minus_one),
                (large, large),
                (0.5, large),
                (0.5, f64::INFINITY),
                (f64::NAN, 0.5),
            ] {
                check_batch_bits((n, a, b), &BATCH_POINTS, &cases);
            }
        }

        let root = FRAC_1_SQRT_2;
        let below_root = root.next_down();
        let above_root = root.next_up();
        let points = [below_root, -root, root, -0.5, above_root, -0.25, 0.0, -0.125, -0.0];
        check_batch_bits((3, 0.5, 0.5), &points, &cases);
        check_batch_bits((3, 2.5, -0.5), &points, &cases);
        let points = [-0.75, -0.5, -0.25, -DENORM_MIN, 0.25, 0.5, 0.75, f64::MAX, f64::NAN];
        check_batch_bits((300, 2.5, -0.5), &points, &cases);
        check_batch_bits((37, -0.3, 6.1), &[-0.115, 0.25, -0.5, 0.75], &cases);
        check_batch_bits((37, -0.3, 6.1), &[-0.115, 1e305, -0.5, 0.75], &cases);
        check_batch_bits((37, 6.1, -0.3), &[0.115, -0.25, 0.5, -0.75], &cases);
        check_batch_bits((3, 1e90, 0.5), &[near_minus_one, 0.25, -0.5, 0.75], &cases);
    }

    check_batch_lengths!(check, 9);
}

#[test]
fn test_eval_chebyshev_batch_matches_scalar_bits() {
    fn check<const L: usize>(n: i32, points: &[f64]) {
        let cases: [BatchCase<i32, L>; 6] = [
            batch_case!("T", eval_chebyshev_t),
            batch_case!("U", eval_chebyshev_u),
            batch_case!("C", eval_chebyshev_c),
            batch_case!("S", eval_chebyshev_s),
            batch_case!("shifted T", eval_sh_chebyshev_t),
            batch_case!("shifted U", eval_sh_chebyshev_u),
        ];
        check_batch_bits(n, points, &cases);
    }

    for n in [-51, -3, -2, -1, 0, 1, 2, 3, 50, 300] {
        check_batch_lengths!(check, 8, n, &BATCH_POINTS);
    }
    // Non-NaN calls at this degree take billions of recurrence steps.
    check::<0>(i32::MIN, &BATCH_NANS);
    check::<5>(i32::MIN, &BATCH_NANS);
}

#[test]
fn test_eval_hermite_batch_matches_scalar_bits() {
    fn check<const L: usize>() {
        let cases: [BatchCase<u32, L>; 2] =
            [batch_case!("H", eval_hermite_h), batch_case!("He", eval_hermite_he)];
        for n in [u32::MIN, 1, 2, 3, 50, 300] {
            check_batch_bits(n, &BATCH_POINTS, &cases);
        }
        // NaN inputs bypass the recurrence.
        check_batch_bits(u32::MAX, &BATCH_NANS, &cases);
    }
    check_batch_lengths!(check, 8);
}

#[test]
fn test_eval_laguerre_batch_matches_scalar_bits() {
    fn check<const L: usize>() {
        let ordinary: [BatchCase<i32, L>; 1] = [batch_case!("L", eval_laguerre)];
        let generalized: [BatchCase<(i32, f64), L>; 1] =
            [batch_case!("generalized L", eval_genlaguerre, (n, alpha))];
        for n in [i32::MIN, -1, 0, 1, 2, 50, 300] {
            check_batch_bits(n, &BATCH_POINTS, &ordinary);
            for alpha in [
                f64::NEG_INFINITY,
                -1.0,
                -1.0 + f64::EPSILON / 2.0,
                -0.75,
                -0.0,
                0.0,
                0.45,
                f64::MAX,
                f64::INFINITY,
                f64::NAN,
            ] {
                check_batch_bits((n, alpha), &BATCH_POINTS, &generalized);
            }
        }
        check_batch_bits(i32::MAX, &BATCH_NANS, &ordinary);
        check_batch_bits((i32::MAX, 0.45), &BATCH_NANS, &generalized);
        check_batch_bits((i32::MAX, -1.0), &BATCH_POINTS, &generalized);
    }
    check_batch_lengths!(check, 8);
}

#[test]
fn test_chebyshev_fractional_real() {
    // Arb, using the exact binary64 inputs.
    xsref::assert_cases(
        |(n, x)| eval_chebyshev_t(n, x),
        1e-15,
        &[((87.73, 0.5827), 0.018_431_099_785_475_4), ((3.75, -0.5), 0.0)],
    );
    xsref::assert_cases(
        |(n, x)| eval_chebyshev_u(n, x),
        1e-15,
        &[((70.99, -0.3424), 0.010_541_421_842_499_258), ((3.5, -0.5), 0.0), ((-2.5, -0.5), -0.0)],
    );
    xsref::assert_cases(|(n, x)| eval_sh_chebyshev_t(n, x), 1e-15, &[((0.5, 1e-30), 1e-15)]);
    xsref::assert_cases(|(n, x)| eval_sh_chebyshev_u(n, x), 1e-15, &[((0.5, 1e-30), -5e14)]);
}

#[test]
fn test_chebyshev_fractional_complex() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        |(n, z)| eval_chebyshev_t(n, z),
        2e-15,
        &[((11.61, c64(0.777, 0.01)), c64(-0.054_075_339_807_410_89, 0.185_173_072_203_338_84))],
    );
    xsref::assert_cases(
        |(n, z)| eval_sh_chebyshev_u(n, z),
        2e-15,
        &[((26.52, c64(0.9575, -0.3795)), c64(-8_861_797_734.192_387, 9_190_962_983.413_105))],
    );
}

#[test]
fn test_eval_gegenbauer_batch_matches_scalar_bits() {
    fn check<const L: usize>(points: &[f64]) {
        let cases: [BatchCase<(i32, f64), L>; 1] =
            [batch_case!("Gegenbauer", eval_gegenbauer, (n, alpha))];
        for n in [i32::MIN, -3, 0, 1, 2, 3, 50, 300] {
            for alpha in [
                f64::NEG_INFINITY,
                -1.0,
                -0.5 - f64::EPSILON / 2.0,
                -0.5,
                -0.5 + f64::EPSILON / 4.0,
                -0.25,
                -0.0,
                0.0,
                DENORM_MIN,
                1e-8,
                2e-8,
                0.5,
                0.75,
                100.0,
                f64::MAX,
                f64::INFINITY,
                f64::NAN,
            ] {
                check_batch_bits((n, alpha), points, &cases);
            }
        }
        // The NaN and zero-alpha exits avoid billions of recurrence steps.
        check_batch_bits((i32::MAX, 100.0), &BATCH_NANS, &cases);
        check_batch_bits((i32::MAX, 0.0), points, &cases);
        check_batch_bits((37, 0.75), &[-0.75, -0.25, 0.25, 0.75], &cases);
        let alpha = f64::MIN_POSITIVE.next_up();
        check_batch_bits((2, alpha), &[0.25, 2.0_f64.powi(341), 0.5, 0.75], &cases);
        check_batch_bits((4, 0.1), &[0.25, 1e307, -0.5, 0.75], &cases);
        check_batch_bits((2, 1e308), &[2.0, 3.0, 4.0, 5.0], &cases);
    }

    let cutoff = 1e-5_f64;
    let below = cutoff.next_down();
    let points = [BATCH_POINTS.as_slice(), &[-below, below, -cutoff, cutoff]].concat();
    check_batch_lengths!(check, 9, &points);
}

#[test]
#[expect(clippy::too_many_lines, reason = "one row per reference")]
fn test_eval_gegenbauer_negative_alpha() {
    // Arb at exact binary64 inputs, including the upper degree of the short recurrence.
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        f64::EPSILON,
        &[
            ((9, -1.25, 0.375), 0.002_647_883_574_695_697_5),
            ((50, -3.125, 0.75), 1.701_047_345_303_422_7e-7),
            ((64, -1.25, 0.125), -8.149_690_301_059_86e-7),
        ],
    );
    // mpmath: gegenbauer(n, alpha, x)
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        1e-14,
        &[((3, -0.3, 0.5), 0.1505), ((4, -0.25, 2.0), -7.093_75)],
    );
    // Arb, also below alpha = -1/2
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        2e-14,
        &[
            ((87, -14.6, 0.9675), 1.260_224_868_526_758_4e-22),
            ((87, -14.6, -0.9675), -1.260_224_868_526_758_4e-22),
            ((50, -17.12, 1.753), 325_704_806.705_173_2),
            ((80, -14.6, -0.999), 7.306_368_417_955_701e-25),
            ((120, -50.7, 0.25), -1.366_880_798_905_315_4e-13),
            ((50, (-0.5_f64).next_down(), 1.5), -5.869_305_332_220_072e17),
            ((2, -88.75, 1.0), 15_664.375),
        ],
    );
    // Arb, at a fractional degree where n + 2 alpha - 1 rounds to a negative integer
    let args = (43.75_f64.next_up().next_up(), -85.875, 1.0);
    let actual = eval_gegenbauer(args.0, args.1, args.2);
    assert_close(actual, 2.349_254_534_905_225_4e54, 5e-14, args);
    // mpmath recurrence at 30 and 45 digits, beyond the degrees of the 2F1
    let args = (1_048_576, -0.75, 0.5);
    assert_close(eval_gegenbauer(args.0, args.1, args.2), 2.372_891_205_036_283e-12, 1e-12, args);
    // C_n^(-m)(x) = 0 for integer m and n > 2m (exact)
    assert_eq!(eval_gegenbauer(6, -2.0, 0.3), 0.0);
    // exact (DLMF 18.5.10), at alpha = -h for integers h >= 1
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        1e-14,
        &[
            ((2, -2.0, 0.3), 2.36),
            ((4, -2.0, 0.3), 1.0),
            ((3, -2.0, -2.3), 9.2),
            ((40, -20.0, 1e-6), 1.0),
            ((520, -520.0, 0.0), 1.200_403_739_424_084_7e155),
            ((i32::MAX, -1_073_741_824.0, 0.0), 0.0),
        ],
    );
    xsref::assert_cases(|(n, a, x)| eval_gegenbauer(n, a, x), 1e-14, &[((2.0, -2.0, 0.3), 2.36)]);
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        1e-14,
        &[
            ((-3.0, -2.0, c64(0.3, 0.1)), c64(0.0, 0.0)),
            ((1.0, -4.0, c64(0.5, 0.0)), c64(-4.0, 0.0)),
            ((0.0, -2.0, c64(0.3, 0.1)), c64(1.0, 0.0)),
            ((2.0, -2.0, c64(0.3, 0.1)), c64(2.32, 0.24)),
            ((5.0, -3.0, c64(-0.4, 0.7)), c64(2.400_000_000_000_000_4, -4.199_999_999_999_999)),
            ((3.0, -5.0, c64(2e-6, 1e-6)), c64(-8.000_000_000_016e-5, -4.000_000_000_087_999_6e-5)),
            (
                (300.0, -200.0, c64(0.5, 0.5)),
                c64(1.234_437_908_862_232_4e81, 2.031_088_351_038_406_5e81),
            ),
            ((600.0, -600.0, c64(0.0, 1.125)), c64(-2.609_703_568_234_762e285, 0.0)),
            ((519.0, -520.0, c64(0.0, 0.0)), c64(0.0, 0.0)),
        ],
    );
    // C_1^alpha(x) = 2 alpha x, also where binom(2 alpha, 1) = 0
    assert_close(eval_gegenbauer(1_i32, -0.5, -0.3), 0.3, 0.0, (1_i32, -0.5, -0.3));

    // Arb, at alpha = 1/2 - h for integers h >= 1
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        1e-14,
        &[
            ((2, -1.5, 0.3), 1.635),
            ((3, -1.5, 0.3), -0.4365),
            ((7, -2.5, -0.6), -0.049_152),
            ((4, -0.5, -1.5), -1.601_562_5),
            ((160, -79.5, 1.0002), 9.278_440_302_240_961e-274),
            ((1040, -519.5, 1.0), 0.0),
            ((694, -1.5, 1.6004), 1.234_135_435_508_653_7e308),
        ],
    );
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        1e-14,
        &[
            ((2.0, -1.5, 0.3), 1.635),
            ((4.0, -1.5, 0.3), 0.310_537_5),
            ((5.0, -1.5, 0.3), 0.093_161_25),
            ((4.0, -0.5, 1.5), -1.601_562_5),
            ((2.5, -0.5, -1.0), -0.169_765_272_631_355_02),
            ((2.5, -1.5, -1.0), 4.074_366_543_152_521),
            ((3.5, -2.5, 0.7), 0.065_564_308_249_551_76),
            ((13.15, -5.5, -0.1364), -0.030_346_376_760_835_823),
            ((7.79, -0.5, -0.778), -0.031_980_441_845_038_544),
            ((7.5, -0.5, 1e70), f64::NEG_INFINITY),
            ((42.5, -20.5, -0.999_999_999_999_999_8), -0.002_054_489_854_560_767_3),
            ((50.5, -24.5, -0.999_999_999_999_999_8), -0.001_583_924_226_433_348_2),
        ],
    );
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        1e-14,
        &[
            ((-2.0, -1.5, c64(0.3, 0.2)), c64(0.0, 0.0)),
            ((0.0, -1.5, c64(0.3, 0.2)), c64(1.0, 0.0)),
            ((1.0, -1.5, c64(-0.4, 0.1)), c64(1.2, -0.3)),
            ((1.0, -0.5, c64(1.5, 0.2)), c64(-1.5, -0.2)),
            ((2.0, -1.5, c64(-0.3, 0.2)), c64(1.575, -0.18)),
            ((2.0, -1.5, c64(0.3, 0.2)), c64(1.575, 0.18)),
            ((3.0, -1.5, c64(0.3, 0.2)), c64(-0.4545, -0.277)),
            ((3.0, -1.5, c64(5e-17, 5e-17)), c64(-7.5e-17, -7.5e-17)),
            ((7.0, -2.5, c64(0.5, 0.5)), c64(0.253_906_25, -0.175_781_25)),
            ((3.5, -2.5, c64(0.2, 0.3)), c64(0.725_185_804_241_898_6, -1.241_461_271_282_277_7)),
            ((2.5, -0.5, c64(-1.0, 0.0)), c64(-0.169_765_272_631_355_02, 0.0)),
            (
                (28.38, -1.5, c64(-0.761, -0.518)),
                c64(4_735.176_439_748_503, -4_519.188_536_662_048),
            ),
            (
                (39.75, -18.5, c64((-1.0_f64).next_up(), f64::EPSILON)),
                c64(3.078_724_111_877_06e-5, 2.075_765_667_251_731_5e-20),
            ),
            (
                (42.5, -20.5, c64(-1.0, 1e-16)),
                c64(-0.002_054_489_854_560_767, -3.274_343_205_706_222e-19),
            ),
            ((100_001.0, -50_000.5, c64(0.0, 0.0)), c64(0.0, 0.0)),
            ((832.0, -500.5, c64(-1.862, 0.0)), c64(3.609_119_718_239_147e236, 0.0)),
            (
                (779.0, -515.5, c64(-0.6275, 1.594)),
                c64(3.971_844_045_901_591e282, 3.561_160_341_505_892e281),
            ),
        ],
    );
    xsref::assert_nan(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        &[
            (0.0, -1.5, c64(f64::NAN, 0.0)),
            (200_000.0, -100_001.5, c64(1e-6, 1e-7)),
            (150_000.0, -150_000.0, c64(0.3, 0.1)),
        ],
    );
}

#[test]
fn test_eval_gegenbauer_large_degree_prefactor() {
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        1e-11,
        &[
            (
                (500.0, 0.75, c64(1.5, 0.2)),
                c64(4.570_588_854_908_153e212, -2.686_746_914_026_384_5e212),
            ),
            (
                (200.0, -0.25, c64(1.5, 0.2)),
                c64(5.630_275_347_012_046e81, 2.693_588_249_802_822e81),
            ),
            ((300.5, 1e-20, c64(1.0, 0.0)), c64(6.655_574_043_261_23e-23, 0.0)),
            (
                (300.5, 1e-20, c64(0.999_999_999_999_999_9, 0.0)),
                c64(6.655_574_043_194_507e-23, 0.0),
            ),
            ((300.5, 1e-20, c64(1.0, 1e-30)), c64(6.655_574_043_261_23e-23, 6.01e-48)),
            (
                (200.5, 1e-20, c64(1.5, 0.2)),
                c64(-1.685_123_473_219_177_2e63, -9.643_855_446_004_103e62),
            ),
            (
                (171.5, 1e-15, c64(0.5, 0.5)),
                c64(-1.908_277_711_514_167_5e22, -3.643_575_503_507_152e21),
            ),
            (
                (200.5, -0.499_999_999_999_999_94, c64(0.0, 0.01)),
                c64(-7.504_364_091_482_06e-4, -7.234_386_341_065_666e-4),
            ),
        ],
    );
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        1e-11,
        &[
            ((300.5, 2.5, 1.5), 2.331_901_081_932_635_2e129),
            ((169.5, -84.749_999_999_999_99, 1.0), 11_199_533_475_042.438),
            ((1028.5, -255.125, 0.98), -1.866_722_552_602_418e-302),
        ],
    );

    let (n, a, x) = (45.124_999_999_999_964, -150.0625, 1.0);
    let near_pole = eval_gegenbauer(n, a, x);
    if !near_pole.is_nan() {
        xsref::assert_close(near_pole, -3.314_213_978_469_249e66, 9e-12, (n, a, x));
    }
}

#[test]
fn test_eval_gegenbauer_half_integer_degree_tiny_alpha() {
    // Arb at the exact binary64 inputs
    let gegenbauer = |(n, a, z)| eval_gegenbauer(n, a, z);
    xsref::assert_cases(
        gegenbauer,
        1e-13,
        &[
            (
                (
                    28.5,
                    3.953_574_776_672_447e-15,
                    c64(1.844_541_722_177_252_9, 3.290_867_804_413_006_4),
                ),
                c64(1_311_443_533.492_234_7, -1_330_749_354.686_459_8),
            ),
            (
                (6.5, 2.152_107_484_123_784_7e-14, c64(4.567_469_368_404_611, -0.0)),
                c64(5.371_352_596_079_037e-9, 0.0),
            ),
            (
                (3.5, 3.228_128_641_071_311_5e-15, c64(-2.652_613_532_567_407, 0.0)),
                c64(6.204_188_651_495_294e-32, -2.781_035_336_194_326_3e-13),
            ),
        ],
    );
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        1e-13,
        &[((6.5, 2.152_107_484_123_784_7e-14, 4.567_469_368_404_611), 5.371_352_596_079_037e-9)],
    );

    // `hyp2f1` with `b - a` near an integer is off by about 1e-7, depending on the platform
    let z = c64(-1.163_354_742_242_470_2, -0.421_997_928_241_190_87);
    xsref::assert_cases(
        gegenbauer,
        1e-6,
        &[(
            (20.5, 3.737_515_729_697_872e-15, z),
            c64(-1.532_492_659_017_981e-9, 1.214_073_328_126_497_4e-9),
        )],
    );
}

#[test]
fn test_eval_real_degree_complex_far() {
    // Arb at the exact binary64 inputs: (near-)integer degrees and values near overflow
    xsref::assert_cases(
        |(n, z)| eval_chebyshev_u(n, z),
        1e-12,
        &[
            (
                (110.000_000_000_000_01, c64(110.395_851_246_461_49, -93.619_263_249_809_53)),
                c64(-2.353_258_116_766_187e270, -5.552_992_349_497_835e270),
            ),
            (
                (
                    133.999_999_999_999_86,
                    c64(-29.514_775_527_348_483, -2.093_091_029_918_290_3e-15),
                ),
                c64(2.026_406_586_740_218_3e237, 9.239_510_791_962_757e224),
            ),
        ],
    );
    xsref::assert_cases(
        |(n, z)| eval_chebyshev_t(n, z),
        1e-12,
        &[(
            (49.999_999_999_057_36, c64(-127.583_556_352_952_04, -59.242_895_885_893_88)),
            c64(-1.398_646_826_352_088_6e122, 3.641_160_306_552_269e121),
        )],
    );
    xsref::assert_cases(
        |(n, z)| eval_legendre(n, z),
        1e-12,
        &[(
            (337.954_089_363_107_47, c64(3.777_241_426_537_581_8, 1.195_857_734_146_253_7)),
            c64(2.304_404_353_982_515_4e300, 5.685_152_419_318_602e298),
        )],
    );
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z),
        1e-12,
        &[(
            (126.781_197_186_081_44, 0.5, c64(-92.269_847_891_519_03, 80.139_289_837_013_59)),
            c64(2.868_615_133_767_861_6e301, -7.369_867_401_616_242e300),
        )],
    );
    xsref::assert_cases(
        |(n, a, b, z)| eval_jacobi(n, a, b, z),
        1e-12,
        &[(
            (164.812_827_677_618_5, 0.0, 0.0, c64(-26.326_820_233_234_177, 23.961_913_639_808_216)),
            c64(8.756_513_500_020_92e303, 1.802_444_071_507_219e303),
        )],
    );
}

#[test]
fn test_eval_real_degree_edge_cases() {
    // Arb at the exact binary64 inputs, at endpoints and near degenerate parameters, for real x
    // and the same x as complex
    let gegenbauer = |(n, a, x)| eval_gegenbauer(n, a, x);
    let gegenbauer_z = |(n, a, z)| eval_gegenbauer(n, a, z);
    let jacobi_z = |(n, a, b, z)| eval_jacobi(n, a, b, z);
    let (g, j) = (0.014_866_840_119_749_19, 0.051_003_083_013_708_025);
    xsref::assert_cases(gegenbauer, 1e-12, &[((1020.5, -235.625, 1.213), g)]);
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-12,
        &[((65535.5, 0.5, -0.25, -1.0), j)],
    );
    xsref::assert_cases(gegenbauer_z, 1e-12, &[((1020.5, -235.625, c64(1.213, 0.0)), c64(g, 0.0))]);
    xsref::assert_cases(jacobi_z, 1e-12, &[((65535.5, 0.5, -0.25, c64(-1.0, 0.0)), c64(j, 0.0))]);

    let y = -1.997_449_814_066_256e-25;
    xsref::assert_cases(gegenbauer, 1e-11, &[((100_000.5, 1e-20, 0.999_999), y)]);
    xsref::assert_cases(
        gegenbauer_z,
        1e-11,
        &[
            ((100_000.5, 1e-20, c64(0.999_999, 0.0)), c64(y, 0.0)),
            (
                (100_000.5, 1e-20, c64(0.999_999, 1e-12)),
                c64(-1.997_449_819_058_151_7e-25, -7.125_428_839_815_872e-31),
            ),
        ],
    );
    xsref::assert_cases(
        |(n, z)| eval_chebyshev_t(n, z),
        1e-11,
        &[((99_999.125, c64(-0.999_999_999_999_999_8, 0.0)), c64(-0.924_683_918_502_596_3, 0.0))],
    );

    xsref::assert_cases(
        |alpha| eval_gegenbauer(200.5, alpha, c64(0.0, 0.01)),
        1e-14,
        &[
            (
                -0.500_000_000_000_000_1,
                c64(-0.000_750_436_409_148_205_5, -0.000_723_438_634_106_565_9),
            ),
            (
                -0.500_000_000_000_000_2,
                c64(-0.000_750_436_409_148_205_1, -0.000_723_438_634_106_565_6),
            ),
            (
                -0.500_000_000_000_000_3,
                c64(-0.000_750_436_409_148_204_7, -0.000_723_438_634_106_565_3),
            ),
            (
                -0.500_000_000_000_000_4,
                c64(-0.000_750_436_409_148_204_3, -0.000_723_438_634_106_564_9),
            ),
            (
                -0.500_000_000_000_000_6,
                c64(-0.000_750_436_409_148_204, -0.000_723_438_634_106_564_5),
            ),
        ],
    );
    xsref::assert_cases(
        jacobi_z,
        1e-13,
        &[((80.25, 160.0, -50.5, c64(-0.99, 0.0)), c64(2.427_175_418_570_017_2e-24, 0.0))],
    );
    xsref::assert_cases(
        gegenbauer_z,
        1e-13,
        &[
            (
                (100.5, -0.500_000_000_000_000_1, c64(1.0, 0.0)),
                c64(2.220_501_561_789_355_7e-20, 0.0),
            ),
            ((2.5, -0.500_000_000_000_000_1, c64(-1.0, 0.0)), c64(-0.169_765_272_631_355_05, 0.0)),
            (
                (2.5, -0.999_999_999_999_999_9, c64(-1.25, 0.005)),
                c64(-1.831_787_617_468_887e-18, -5.755_828_128_849_5e-17),
            ),
        ],
    );
    // `cos(pi n) = 0` for half-integer `n`
    let actual = [
        eval_chebyshev_t(100_000.5, c64(-1.0, 0.0)),
        eval_chebyshev_t(2.0_f64.powi(50) + 0.5, c64(-1.0, 0.0)),
    ];
    assert_eq!(actual, [c64(0.0, 0.0); 2]);
    // The series converges near `x = 1`, where `n acos(x)` loses digits.
    let z = c64(1.000_000_000_000_000_2, 0.0);
    let p = eval_chebyshev_t(1_000_000.5, z);
    assert_close(p.re, 1.000_222_053_044_408_8, 0.0, (1_000_000.5, z));
    assert_eq!(p.im, 0.0);
}

#[test]
fn test_eval_gegenbauer_near_minus_half() {
    // Arb at the exact binary64 inputs.
    let a = -0.5_f64.next_down();
    let z = c64(1.0, 1e-30);
    let expected = c64(-1.111_334_358_984_141_5e-22, -1.000_000_000_000_000_8e-30);
    assert_close(eval_gegenbauer(1000.0, a, z), expected, 2e-14, z);
    let cases = [
        (a, 1.0, expected.re),
        (-0.499_999_999_999_999_9, 0.75, -1.703_659_157_684_927_5e-5),
        (-0.5, 0.75, -1.703_659_157_684_926_2e-5),
        (-0.500_000_000_000_000_1, 0.75, -1.703_659_157_684_925e-5),
    ];
    for (alpha, x, expected) in cases {
        let integer = eval_gegenbauer(1000, alpha, x);
        let real = eval_gegenbauer(1000.0, alpha, x);
        assert_eq!(integer, real);
        xsref::assert_close(real, expected, 2e-13, (alpha, x));
    }

    xsref::assert_cases(
        |alpha| eval_gegenbauer(100_000, alpha, 1.0),
        2e-14,
        &[(a, -1.110_234_126_966_427_6e-26), (-0.500_000_000_000_000_1, 2.220_468_253_932_847e-26)],
    );
    assert_eq!(eval_gegenbauer(1000, -0.5, 1.0), 0.0);

    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        1e-14,
        &[(
            (964.596_671_315_672_9, -0.499_999_999_999_999_94, 0.999_997_086_812_469_2),
            1.339_167_976_758_087_8e-6,
        )],
    );
}

#[test]
fn test_eval_gegenbauer_small_alpha() {
    // Arb at the exact binary64 inputs (#4250)
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        5e-15,
        &[
            ((618, 1.048e-4, -0.1119), -3.336_347_747_927_062e-7),
            ((69, -0.4999, 0.2479), 1.375_823_109_822_403_5e-3),
            ((4, 2.447e-4, -0.7013), -1.223_250_757_301_132e-4),
            ((500, 4e-6, 0.5), -8.000_170_645_365_467e-9),
        ],
    );
}

#[test]
fn test_eval_gegenbauer_near_minus_one() {
    // Arb at the exact binary64 inputs, including the endpoint.
    let a = -1.0_f64.next_down();
    assert_close(eval_gegenbauer(100, a, 0.7), -6.890_946_615_388_73e-21, 2e-15, a);
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        1e-14,
        &[
            ((300, -0.8, 0.95), 3.705_123_927_015_039_5e-6),
            ((999, -0.999, -0.999), -1.131_181_564_654_617_6e-10),
            ((3000, -0.9, 0.999_999_9), 1.003_776_152_082_385_4e-10),
            ((1_000_000_000, -0.75, 1.0), 1.338_093_089_623_503e-23),
        ],
    );
}

#[test]
fn test_eval_gegenbauer_large_alpha() {
    // mpmath: gegenbauer(n, alpha, x)
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        1e-12,
        &[
            ((0.5, 100.0, 1.0), 15.947_720_785_517_17),
            ((2.5, 90.0, -0.7), -3.247_107_273_325_162e25),
            ((171.5, 0.01, 1.0), 1.307_068_781_116_506e-4),
            ((170.624_376_956_302_7, 0.01, 1.0), 1.313_641_618_259_32e-4),
        ],
    );
    xsref::assert_cases(
        |(n, a, z)| eval_gegenbauer(n, a, z).re,
        1e-12,
        &[((0.5, 100.0, c64(1.0, 0.0)), 15.947_720_785_517_17)],
    );
    // Arb, near x = 0 (#3731)
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        1e-14,
        &[((1024.0, -1024.0, 0.0), 4.481_254_552_098_971e306), ((2.0, -1e200, 0.0), 1e200)],
    );
    xsref::assert_cases(
        |(n, a, x)| eval_gegenbauer(n, a, x),
        1e-14,
        &[
            ((2, 1e200, 0.0), -1e200),
            ((4, -1.5e154, 0.0), 1.125_000_000_000_000_2e308),
            ((3, -1e250, 1e-215), -1.999_999_999_999_999_7e285),
            ((3, 1e200, -1e-250), 2e150),
        ],
    );
}

#[test]
fn test_eval_jacobi_alpha_m1() {
    // mpmath: jacobi(n, -1 + 1e-35, beta, x)
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-14,
        &[((3, -1.0, 1.0, 0.3), 0.1925)],
    );
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-14,
        &[((3.0, -1.0, 1.0, 0.3), 0.1925), ((2.5, -1.0, -1.0, 0.3), -0.218_362_414_580_039_7)],
    );
}

#[test]
fn test_eval_jacobi_complex_alpha_lt_minus_one() {
    // Arb at the binary64 inputs.
    xsref::assert_cases(
        |(n, a, b, z)| eval_jacobi(n, a, b, z),
        1e-13,
        &[
            (
                (11.75, -1.62, 3.1, c64(-0.77, 0.0004)),
                c64(-0.957_150_123_609_609, 0.071_451_518_739_668_58),
            ),
            ((40.5, -1.5, 0.25, c64(-0.5, 0.0)), c64(-0.032_478_187_562_859_57, 0.0)),
            (
                (45.5, -1.5, 1.25, c64(-0.25, 0.25)),
                c64(-8_547.812_858_245_035, 3_170.608_022_530_809),
            ),
            (
                (45.5, -1.5, 8.25, c64(-0.75, 0.01)),
                c64(804.137_626_704_058_1, 255.821_830_714_871_45),
            ),
            (
                (40.5, -3.25, -1.25, c64(-0.5, 0.1)),
                c64(-1.295_413_592_808_135, -0.731_412_217_367_126_1),
            ),
        ],
    );
}

#[test]
fn test_eval_jacobi_complex_alpha_lt_minus_one_overflow() {
    // |P| ~ |(1 + z) / 2|^(-50) overflows next to z = -1 (in an argument that rounding decides)
    let y = eval_jacobi(2.5, -1.5, 50.0, c64(-1.0, 1e-8));
    assert_eq!(y.norm(), f64::INFINITY);
}

#[test]
fn test_eval_jacobi_alpha_lt_minus_one_int_n_plus_beta() {
    // for a non-integer degree with an integer `n + beta`, alpha < -1 and 0 < beta < 1, these were
    // -2.77e8, -3.43e-3, 1.25e6 and 59.7 (Arb, Wolfram)
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-12,
        &[
            ((40.5, -1.1, 0.5, -0.6), -0.186_065_602_211_981_8),
            ((35.5, -3.3, 0.5, -0.5), 0.007_921_956_643_473_752),
            ((43.3, -3.2, 0.7, -0.6), -0.078_826_187_314_334_7),
            ((30.5, -1.01, 0.5, -0.6), 0.210_905_458_121_855_35),
        ],
    );
}

#[test]
fn test_eval_jacobi_alpha_lt_minus_one() {
    // Arb at the binary64 inputs.
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-11,
        &[
            (
                (
                    24.445_335_888_413_27,
                    -1.161_162_694_355_080_6,
                    2.285_495_589_620_469,
                    -0.295_343_040_857_555_7,
                ),
                1.326_943_780_835_686_8e-4,
            ),
            (
                (
                    47.743_147_644_039_865,
                    -1.792_148_792_742_589_4,
                    3.642_566_215_580_538,
                    -0.752_167_001_210_858_3,
                ),
                -0.003_454_508_238_536_124_4,
            ),
            (
                (
                    27.237_831_793_384_256,
                    -2.588_791_137_572_238,
                    1.204_770_221_612_834_6,
                    -0.541_727_570_598_916_4,
                ),
                -2.685_625_233_703_272_5e-4,
            ),
            ((8.27, -1.68, -0.48, -0.74), 0.008_570_686_669_363_586),
            ((100.25, -1.75, 100.0, -0.85), -8.262_710_445_207_507e58),
            ((46.25, -1.25, 275.0, -0.5), -1.630_673_474_942_489e114),
            ((199.25, -2.0 + f64::EPSILON, 50.0, -0.9), 1.004_323_627_289_928_4e31),
        ],
    );
    let cases = [
        ((1342, -1431.8, 42.33, -1.033), -1.935_035_964_229_109e69),
        ((1101, -1650.0, -2.5, -1.033), -75.645_476_676_034_05),
        ((1100, -1650.5, -0.5, -2.0), 3.602_810_576_699_827_6e143),
        ((1100, -1101.5, DENORM_MIN, -1.001), 0.704_222_270_931_818_8),
        ((1140, -1140.25, -399.5, -2.101), -2.032_703_023_500_565_2e-105),
        ((600, -944.5, -37.5, -1.001), -3.968_485_123_154_607e-61),
        ((600, -944.5, -256.5, -1.001), 1.031_549_904_543_841_2e-179),
        ((963, -998.5, -292.3, -1.001), -1.035_887_413_479_281_2e-258),
        ((532, -682.4, -317.2, -2.0), -8.208_988_310_762_361e-5),
        ((700, -999.5, -150.0, -1.1), 8.078_362_423_602_283_5e-106),
        ((520, -999.5, -41.5, -1.033), -1.566_662_359_979_629_3e-35),
        // Keep alpha nonintegral at these degrees for prefactor overflow and a reflected beta pole.
        ((500, -1200.5, 250.5, -1.1), 2.853_786_347_409_382_3e178),
        ((1500, -1750.5, -752.5, -2.0), -7.571_214_496_890_339e-66),
        ((800, -1200.5, 300.0, -1.125), 1.160_362_301_341_493_7e270),
        ((1100, -1101.5, -2.0, -1.001), 4.243_035_957_294_176_3e-7),
    ];
    xsref::assert_cases(|(n, a, b, x)| eval_jacobi(n, a, b, x), 1e-14, &cases);
    xsref::assert_cases(|(n, a, b, x)| eval_jacobi(f64::from(n), a, b, x), 1e-14, &cases);
    // A subnormal endpoint factor in the unreflected recurrence keeps enough digits here.
    let case = ((1066, -399.5, -1_064.999_999_999_999_8, 2.194), -3.945_833_885_533_055e-97);
    xsref::assert_cases(|(n, a, b, x)| eval_jacobi(n, a, b, x), 1e-14, &[case]);
}

#[test]
fn test_eval_jacobi_endpoints() {
    // Exact rational products at the binary64 shapes, rounded once.
    for (n, a, b, x, expected) in [
        (4, -2.0, 0.5, -1.0, 2.460_937_5),
        (1, -2.0, -1.0, 1.0, -1.0),
        // Arb at the exact negative noninteger top -1.5.
        (1_000_001, -1_000_002.5, 0.25, 1.0, -1_128.380_154_426_869_5),
        (1_000_001, -70.125, 0.25, 1.0, DENORM_MIN),
        (1_000_000, 0.5, -0.375, 1.0, 1_128.379_590_237_638_5),
        (3800, 43.922_855_937_376_54, -0.625_163_280_702_138_3, 1.0, 1.119_873_613_282_594_2e103),
        (100_000, 0.690_457_853_341_308_2, 2.310_016_985_576_601, 1.0, 3_124.273_731_491_070_5),
        (
            99_999,
            -0.678_543_013_068_764_4,
            -0.844_570_322_817_249_2,
            -1.0,
            -9.991_068_881_291_102e-6,
        ),
    ] {
        let p = eval_jacobi(f64::from(n), a, b, c64(x, 0.0));
        let actual = [eval_jacobi(n, a, b, x), eval_jacobi(f64::from(n), a, b, x), p.re];
        assert_close(actual, [expected; 3], 0.0, (n, a, b, x));
        assert_eq!(p.im, 0.0);
    }
    // The reciprocal of a subnormal shape overflows, while the exact value rounds to 1.
    let a = 5.562_684_646_268_003e-309;
    assert_close(eval_jacobi(1e15, a, 0.25, 1.0), 1.0, 0.0, (1e15, a, 0.25, 1.0));
    // The rounded top is an integer. The exact product underflows to positive zero at -1.
    let z = eval_jacobi(1_000_001.0, 0.25, -499.999_999_999_999_94, c64(-1.0, 0.0));
    assert_eq!(z.re.to_bits(), 0);
}

#[test]
fn test_eval_jacobi_fractional_endpoint() {
    // Arb gamma ratios at the exact binary64 parameters.
    xsref::assert_cases(
        |(n, a)| eval_jacobi(n, a, -0.375, 1.0),
        1e-15,
        &[
            ((-4.25, -3.0 + 4e-16), -6.369_010_516_617_156e-18),
            ((16.25, -6.0 + 9e-16), -1.652_870_772_205_075e-20),
            ((-4.25, -0.75 + 1e-16), 193_032_110_366_782.47),
            ((-4.25, 0.25 + 5e-17), -6_177_027_531_737_036.0),
            ((-3.25, 1.25 + 7e-16), 760_249_542_367_635.0),
            ((5.25, -2.0 + 7e-16), -2.985_473_679_664_288e-17),
            ((5.25, -2.0 + 1.3e-15), -5.970_947_359_328_58e-17),
            ((3.25, -2.0 + 7e-16), -9.109_522_253_334_619e-17),
        ],
    );
    assert_eq!(eval_jacobi(1.2, -4.0, -0.375, 1.0).to_bits(), (-0.0_f64).to_bits());
}

#[test]
fn test_eval_jacobi_minus_one() {
    // P_n(-1) = (-1)^n (beta + 1)_n / n! (Arb)
    xsref::assert_cases(
        |(n, a, b, x)| eval_jacobi(n, a, b, x),
        1e-15,
        &[
            ((91.0, 14.9, -13.004_252_634_573_632, -1.0), 1.692_867_567_181_582e-19),
            ((35.0, -46.922, -1.7, -1.0), 5.646_143_852_553_384e-4),
            ((20.0, 19.9, -21.2, -1.0), 1.994_615_199_834_204_5),
            ((38.0, -39.4, -19.653_415_738_132_338, -1.0), -4.150_153_191_184_249e-13),
        ],
    );
    xsref::assert_cases(
        |(n, a, b, x)| eval_sh_jacobi(n, a, b, x),
        1e-15,
        &[((17.0, -3.0, 37.86, 0.0), -6.483_688_927_341_96e13)],
    );
    // a zero factor `beta + 1 + k` for some `k < n`
    assert_eq!(eval_jacobi(284.0, 43.971_282_060_204_07, -2.0, -1.0), 0.0);
    assert_eq!(eval_jacobi(5.0, -3.0, -2.0, -1.0).to_bits(), 0.0_f64.to_bits());
    assert_eq!(eval_jacobi(3.0, 1.0, -2.0, -1.0).to_bits(), 0.0_f64.to_bits());
    assert_eq!(eval_jacobi(1_000_001.0, -2.5, -2.0, -1.0).to_bits(), 0.0_f64.to_bits());
    assert_eq!(eval_jacobi(2.0, -1.0, -1.0, -1.0).to_bits(), (-0.0_f64).to_bits());
    // binom(-beta - 1, n) for an integer beta < -n
    let bs = [-1_000_001.0, -1_000_002.0];
    let actual = bs.map(|b| eval_jacobi(1_000_000.0, 0.0, b, -1.0));
    assert_close(actual, [1.0, 1_000_001.0], 0.0, (1_000_000.0, 0.0, bs, -1.0));
    // NaN for these degrees above 2^53, where `n - 1` is inexact
    assert_nan(|n| eval_jacobi(n, -1.0, 1.0, -1.0), &[9_007_199_254_740_994.0, 1e308]);
}

#[test]
fn test_eval_jacobi_minus_one_underflow_sign() {
    // -1.77e-324 (Arb) rounds to -0.0
    let neg_zero = (-0.0_f64).to_bits();
    assert_eq!(eval_jacobi(1074.0, -0.5, -499.5, -1.0).to_bits(), neg_zero);
    assert_eq!(xsf::eval_sh_jacobi(1074.0, -0.5, -499.5, 0.0).to_bits(), neg_zero);
    assert_eq!(xsf::eval_sh_jacobi(1074.0, -0.5, -499.5, -0.0).to_bits(), neg_zero);
}

#[test]
fn test_shifted_and_scaled() {
    // reference values from scipy.special
    xsref::assert_cases(
        |(n, a, b, x)| eval_gengegenbauer(n, a, b, x),
        1e-13,
        &[((3, 2.5, 1.5, 0.3), 0.013_587_412_587_412_59)],
    );
    xsref::assert_cases(
        |(n, a, b, x)| eval_gengegenbauer(n, a, b, x),
        1e-13,
        &[((2.5, 2.5, 1.5, 0.3), 0.010_779_963_000_470_787)],
    );
    xsref::assert_cases(|(n, x)| eval_sh_legendre(n, x), 1e-13, &[((4, 0.3), -0.113)]);
    xsref::assert_cases(
        |(n, x)| eval_sh_legendre(n, x),
        1e-13,
        &[((2.5, 0.7), -0.426_559_547_478_622_85)],
    );
    xsref::assert_cases(|(n, x)| eval_chebyshev_c(n, x), 1e-13, &[((5, 1.3), -0.772_07)]);
    xsref::assert_cases(|(n, x)| eval_chebyshev_s(n, x), 1e-13, &[((5, 1.3), -1.175_07)]);
    xsref::assert_cases(
        |(n, x)| eval_chebyshev_c(n, x),
        1e-13,
        &[((2.5, 1.3), -1.108_120_029_599_681_6)],
    );
    xsref::assert_cases(
        |(n, x)| eval_chebyshev_s(n, x),
        1e-13,
        &[((2.5, 1.3), 0.157_988_300_295_633_32)],
    );
    xsref::assert_cases(|(n, x)| eval_sh_chebyshev_t(n, x), 1e-13, &[((4, 0.3), -0.0752)]);
    xsref::assert_cases(|(n, x)| eval_sh_chebyshev_u(n, x), 1e-13, &[((4, 0.3), -0.5104)]);
    xsref::assert_cases(
        |(n, x)| eval_sh_chebyshev_t(n, x),
        1e-13,
        &[((1.5, 0.3), -0.985_900_603_509_299_1)],
    );

    xsref::assert_cases(
        |(n, z)| eval_sh_legendre(n, z),
        1e-13,
        &[((3.0, c64(0.2, 0.1)), c64(0.54, 0.22))],
    );
    xsref::assert_cases(
        |(n, z)| eval_sh_chebyshev_u(n, z),
        1e-13,
        &[((1.5, c64(0.3, 0.2)), c64(-1.550_356_818_307_985, 0.051_799_489_871_846_57))],
    );
}

#[test]
fn test_eval_sh_jacobi() {
    let sh_jacobi = |(n, a, b, x)| eval_sh_jacobi(n, a, b, x);
    // P_n^(alpha, beta)(2x - 1), see scipy/scipy#18988
    xsref::assert_cases(
        |(n, a, b, x)| eval_sh_jacobi(n, a, b, x),
        1e-14,
        &[
            ((4, 1.0, 2.0, 0.25), -1.210_937_5),
            ((4, 1.0, 2.0, 0.5), 0.625),
            ((4, 1.0, 2.0, 0.75), -0.585_937_5),
        ],
    );
    xsref::assert_cases(sh_jacobi, 1e-14, &[((2.5, 1.0, 2.0, 0.3), 1.303_920_745_846_762_5)]);

    // Arb at the binary64 inputs.
    xsref::assert_cases(
        sh_jacobi,
        1e-13,
        &[
            ((8.27, -1.68, -0.48, 0.13), 0.008_570_686_669_363_586),
            ((50.25, -1.8, 200.0, 0.25), -4.555_914_547_465_947e73),
        ],
    );
    // Arb, through DLMF 18.5.8.
    xsref::assert_cases(
        sh_jacobi,
        1e-14,
        &[
            ((10.0, -3.000_000_1, -8.0, 0.1), -1.037_777_509_540_114_6e-16),
            ((20.0, (-7.0_f64).next_up(), (-15.0_f64).next_down(), 0.2), -5.455_909_555_481_37e-21),
        ],
    );
    // Arb at the exact 2x - 1 for the scaled retry.
    let cases = [((600, -944.5, -37.5, -0.0005), -3.968_485_123_156_1e-61)];
    xsref::assert_cases(|(n, a, b, x)| eval_sh_jacobi(n, a, b, x), 1e-14, &cases);
    xsref::assert_cases(|(n, a, b, x)| sh_jacobi((f64::from(n), a, b, x)), 1e-14, &cases);
    // Above the degree cap of the checked product, and 2x - 1 rounds to -1.
    assert_nan(sh_jacobi, &[(1_000_001.0, -1_000_002.0, -1.0, 1e-17)]);
}

#[test]
fn test_eval_sh_jacobi_near_root_small_x() {
    // Arb with the exact shifted arguments, near the smallest roots.
    let (p, g) = (3.896_807_322_900_173e-5, -4.985_151_401_190_752e-9);
    xsref::assert_cases(
        |(n, a, b, x)| eval_sh_jacobi(n, a, b, x),
        1e-13,
        &[((7, 2.4, 2.8, 0.09123), p)],
    );
    xsref::assert_cases(
        |(n, a, b, x)| eval_sh_jacobi(n, a, b, x),
        1e-13,
        &[((7.0, 2.4, 2.8, 0.09123), p)],
    );
    xsref::assert_cases(
        |(n, a, b, x)| eval_gengegenbauer(n, a, b, x),
        1e-13,
        &[((7, 3.5, 0.75, 0.0134), g)],
    );
    xsref::assert_cases(
        |(n, a, b, x)| eval_gengegenbauer(n, a, b, x),
        1e-13,
        &[((7.0, 3.5, 0.75, 0.0134), g)],
    );
}

#[test]
fn test_eval_fractional_degree_overflow_near_minus_one() {
    // Arb: 6.8e866 and -1.5e814
    assert_eq!(eval_gegenbauer(3.5, 90.0, -0.999_999_999_9), f64::INFINITY);
    assert_eq!(eval_jacobi(4.5, 0.5, 80.0, -0.999_999_999_9), f64::NEG_INFINITY);
    // not infinite, as the binomial is tiny (Arb)
    let y = eval_jacobi(-188.000_000_001, 1.5, 80.0, -0.99995);
    assert_close(y, 2.604_265_081_170_784e303, 1e-13, -0.99995);
}

#[test]
fn test_eval_gengegenbauer_fractional_degree_jacobi_overflow() {
    // Arb: -2.0e341 and 2.9e122, where the Jacobi polynomial overflows
    assert_eq!(eval_gengegenbauer(600.5, 46.5, 46.0, 1e-290), f64::NEG_INFINITY);
    let y = eval_gengegenbauer(280.5, 68.0, 1.1, 3.2);
    assert_close(y, 2.935_240_678_590_943_5e122, 1e-12, 3.2);
    // Arb: -inf, where the retry loses the degree next to the shapes
    assert_eq!(eval_gengegenbauer(1e-32, -10.9, 402.2, 0.006), f64::NEG_INFINITY);
}

#[test]
fn test_eval_jacobi_fractional_degree_rounded_argument() {
    // Arb, where rounding (1 - x) / 2 changes ln(1 + x)
    for (a, x, expected) in [
        (1000.0, -0.999_999_999_999, -4.263_052_019_886_566),
        (4000.0, -0.999_999_9, -0.143_783_578_575_240_27),
    ] {
        assert_close(eval_jacobi(600.5, a, 0.0, x), expected, 1e-12, x);
        let y = eval_jacobi(600.5, a, 0.0, c64(x, 0.0));
        assert_close(y.re, expected, 1e-12, x);
    }
}

#[test]
fn test_eval_sh_jacobi_left_argument_rounds_to_minus_one() {
    // Arb, where 2x - 1 rounds to -1
    let y = eval_sh_jacobi(500.5, 1000.0, -0.5, 1e-200);
    assert_close(y, 4.371_286_164_590_305e-99, 1e-12, 1e-200);
}

#[test]
fn test_eval_jacobi_complex_overflow_on_real_axis() {
    // Arb
    let z = c64(-0.999, 0.0);
    let y = eval_jacobi(0.5, 0.5, 7000.0, z);
    assert_eq!(y, c64(f64::NEG_INFINITY, 0.0), "{z}");
}

#[test]
fn test_nan_and_domain() {
    let nan = f64::NAN;
    assert_nan(|(n, x)| eval_legendre(n, x), &[(0_i32, nan)]);
    assert_nan(|(n, x)| eval_legendre(n, x), &[(0.0, nan)]);
    assert_nan(|(n, x)| eval_chebyshev_t(n, x), &[(0_i32, nan)]);
    assert_nan(|(n, x)| eval_chebyshev_u(n, x), &[(-1_i32, nan)]);
    assert_nan(|(n, x)| eval_laguerre(n, x), &[(0_i32, nan)]);
    assert_nan(|(n, a, x)| eval_genlaguerre(n, a, x), &[(2_i32, nan, 1.0)]);
    // alpha <= -1
    assert_nan(|(n, a, x)| eval_genlaguerre(n, a, x), &[(2_i32, -1.5, 0.3)]);
    assert_nan(|(n, a, x)| eval_genlaguerre(n, a, x), &[(2.0, -1.5, 0.3)]);
}

#[test]
fn test_eval_chebyshev_integer_degree_overflow() {
    assert_eq!(eval_chebyshev_t(500, 3.0), f64::INFINITY);
    assert_eq!(eval_chebyshev_t(501, -3.0), f64::NEG_INFINITY);
    assert_eq!(eval_chebyshev_u(500, -3.0), f64::INFINITY);
    assert_eq!(eval_chebyshev_u(-50_000, 1.0001), f64::NEG_INFINITY);
    assert_eq!(eval_chebyshev_t(3, -1e200), f64::NEG_INFINITY);
    // the recurrence overflows before the value does (Arb)
    let y = eval_chebyshev_t(50_000, -1.0001);
    assert_close(y, 6.151_544_114_540_933e306, 1e-15, -1.0001);
    assert_eq!(eval_chebyshev_t(1, 1e308), 1e308);
    assert_eq!(eval_chebyshev_t(0, 1e308), 1.0);
    assert_eq!(eval_chebyshev_u(3, f64::NEG_INFINITY), f64::NEG_INFINITY);
    assert_eq!(eval_chebyshev_t(1, f64::INFINITY), f64::INFINITY);
    assert_eq!(eval_chebyshev_u(-1, f64::INFINITY), 0.0);
    assert_eq!(eval_sh_chebyshev_t(3, -1e308), f64::NEG_INFINITY);
}

#[test]
fn test_eval_hermite_integer_degree_overflow() {
    assert_eq!(eval_hermite_h(300u32, 20.0), f64::INFINITY);
    assert_eq!(eval_hermite_he(320u32, 5.0), f64::INFINITY);
    assert_eq!(eval_hermite_h(3001u32, 0.0), 0.0);
    // not 0 (Arb: 1e113)
    assert_nan(|x| eval_hermite_he(401u32, x), &[5e-324]);
    // next to a root (Arb: 3e341)
    assert_eq!(eval_hermite_he(308u32, 19.150_845_072_934_89), f64::INFINITY);
    // blocks and tail of the batch evaluation
    let x = [-20.0; 9];
    assert_eq!(eval_hermite_h(301u32, x), [f64::NEG_INFINITY; 9]);
    assert_eq!(eval_hermite_he(320u32, x), [f64::INFINITY; 9]);
}
