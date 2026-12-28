use num_complex::{Complex64, c64};

use crate::DENORM_MIN;

const ATOL: f64 = 1.5e-10;

/// Translated from `scipy.special.tests.test_basic.TestBessel.test_jvp`
#[test]
fn test_bessel_j_prime() {
    let jv0 = (xsf::bessel_j(1.0, 2.0) - xsf::bessel_j(3.0, 2.0)) * 0.5;
    xsref::assert_close_atol(xsf::bessel_j_prime(2.0, 2.0, 1), jv0, 0.0, ATOL, (2.0, 2.0, 1));
    assert!(xsf::bessel_j_prime(1e-20, -2.0, 1).is_nan());
    // Arb at small noninteger orders
    xsref::assert_close(xsf::bessel_j_prime(-1e-18, 1e-9, 1), -1.5e-9, 1e-14, -1e-18);
    xsref::assert_cases(
        |(v, z)| xsf::bessel_j_prime(v, z, 3),
        1e-14,
        &[
            ((1e-16, c64(1e-6, -2e-6)), c64(-17.599_999_625_009_98, -3.200_000_750_019_994)),
            (
                (DENORM_MIN, c64(1e-100, 2e-100)),
                c64(-8.695_555_366_805_94e-25, 1.581_010_066_691_988_7e-25),
            ),
        ],
    );
    // zeros and infinities at x = ±0 have the sign of the leading term (DLMF 10.2.2)
    xsref::assert_cases(
        |(v, x, n)| xsf::bessel_j_prime(v, x, n),
        0.0,
        &[
            ((0.0, -0.0, 1), 0.0),
            ((2.0, -0.0, 1), -0.0),
            ((1.0, -0.0, 2), 0.0),
            ((1.0, 0.0, 2), -0.0),
            ((-3.0, 0.0, 1), -0.0),
            ((2.25, 0.0, 1), 0.0),
            ((-0.5, 0.0, 2), f64::INFINITY),
            ((-1.25, 0.0, 1), f64::INFINITY),
            ((-1.5, -0.0, 2), f64::NEG_INFINITY),
            ((1e-20, 0.0, 1), f64::INFINITY),
            ((-1e-20, 0.0, 1), f64::NEG_INFINITY),
        ],
    );
}

/// Translated from `scipy.special.tests.test_basic.TestBessel.test_yvp`
#[test]
fn test_bessel_y_prime() {
    let yvpr = (xsf::bessel_y(1.0, 0.2) - xsf::bessel_y(3.0, 0.2)) * 0.5;
    xsref::assert_close_atol(xsf::bessel_y_prime(2.0, 0.2, 1), yvpr, 0.0, ATOL, (2.0, 0.2, 1));
    // zeros and infinities at x = 0 have the sign of the dominant term (DLMF 10.2.3)
    xsref::assert_cases(
        |(v, x, n)| xsf::bessel_y_prime(v, x, n),
        0.0,
        &[
            ((0.5, 0.0, 2), f64::NEG_INFINITY),
            ((-1.25, 0.0, 1), f64::NEG_INFINITY),
            ((-0.5, 0.0, 3), f64::INFINITY),
            ((-1.5, 0.0, 1), -0.0),
            ((2.0, 0.0, 2), f64::NEG_INFINITY),
        ],
    );
    // Arb, where Y overflows
    let inf = f64::INFINITY;
    xsref::assert_cases(
        |(v, x, n)| xsf::bessel_y_prime(v, x, n),
        0.0,
        &[((150.0, 0.5, 1), inf), ((150.0, 0.5, 2), -inf), ((-150.3, 0.5, 1), inf)],
    );
}

/// Translated from `scipy.special.tests.test_basic.TestBessel.test_ivp0`
#[test]
fn test_bessel_i_prime_0() {
    let i1 = xsf::bessel_i(1.0, 2.0);
    xsref::assert_close_atol(xsf::bessel_i_prime(0.0, 2.0, 1), i1, 0.0, ATOL, (0.0, 2.0, 1));
}

/// Translated from `scipy.special.tests.test_basic.TestBessel.test_ivp`
#[test]
fn test_bessel_i_prime() {
    let y = f64::midpoint(xsf::bessel_i(0.0, 2.0), xsf::bessel_i(2.0, 2.0));
    xsref::assert_close_atol(xsf::bessel_i_prime(1.0, 2.0, 1), y, 0.0, ATOL, (1.0, 2.0, 1));
    assert!(xsf::bessel_i_prime(1e-20, -2.0, 1).is_nan());
    // Arb at small noninteger orders
    xsref::assert_close(
        xsf::bessel_i_prime(1e-16, 1e-8, 2),
        -0.499_999_999_999_998_9,
        1e-14,
        1e-16,
    );
    xsref::assert_close(
        xsf::bessel_i_prime(-1e-8, c64(-1e-4, 2e-4), 2),
        c64(0.380_000_026_312_012, 0.160_000_000_003_597_24),
        1e-14,
        -1e-8,
    );
    // infinities at x = 0 have the sign of the leading term (DLMF 10.25.2)
    xsref::assert_cases(
        |(v, x, n)| xsf::bessel_i_prime(v, x, n),
        0.0,
        &[
            ((-0.5, 0.0, 1), f64::NEG_INFINITY),
            ((-1.25, 0.0, 2), f64::NEG_INFINITY),
            ((1.0_f64.next_down(), 0.0, 2), f64::NEG_INFINITY),
            ((0.5, 0.0, 1024), f64::NEG_INFINITY),
        ],
    );
}

/// Arb, where terms of the difference overflow
#[test]
fn test_bessel_prime_overflow() {
    let near = |f: fn(f64, f64, u32) -> f64, case: (f64, f64, u32), expected: f64| {
        xsref::assert_cases(|(v, x, n)| f(v, x, n), 1e-13, &[(case, expected)]);
    };
    near(xsf::bessel_j_prime, (-148.5, 0.97, 2), 7.342_069_151_024_731e307);
    near(xsf::bessel_y_prime, (88.5, 0.03, 4), -1.326_083_061_241_549_7e308);
    // where Y_v and J_v are small beside their derivatives
    near(xsf::bessel_y_prime, (-0.5, 1e-300, 4), -f64::INFINITY);
    near(xsf::bessel_j_prime, (1.0 + 4e-16, 1.4e-293, 14), f64::INFINITY);
    near(xsf::bessel_i_prime, (15.5, 710.0, 6), 2.816_437_864_463_676_5e306);
    near(xsf::bessel_k_prime, (18.0, 5.2e-15, 2), 7.630_230_801_195_653e307);
}

/// Arb, where terms of the difference overflow in one or both parts
#[test]
fn test_bessel_prime_c64_overflow() {
    type Prime = fn(f64, Complex64, u32) -> Complex64;
    let inf = f64::INFINITY;
    let near = |f: Prime, case: (f64, Complex64, u32), expected: [f64; 2]| {
        let parts = |(v, z, n)| {
            let y = f(v, z, n);
            [y.re, y.im]
        };
        xsref::assert_cases(parts, 1e-12, &[(case, expected)]);
    };
    let j = [5.953_598_156_586_971e306, -1.362_848_526_189_297e307];
    near(xsf::bessel_j_prime, (111.0, c64(-2.7, -720.0), 4), j);
    // v - 3 and v - 1 round.
    let j = [2.854_993_201_959_578e305, -inf];
    near(xsf::bessel_j_prime, (-0.001, c64(0.0, -714.0), 3), j);
    let y = [-6.043_944_720_793_434e296, -inf];
    near(xsf::bessel_y_prime, (0.0, c64(8.3e-15, 720.0), 6), y);
    // from the sign of the leading term (DLMF 10.7.4)
    near(xsf::bessel_y_prime, (1e8 + 0.25, c64(0.0, 1e-3), 3), [inf, inf]);
    let i = [1.595_831_411_119_064_1e308, 1.679_905_189_062_740_9e305];
    near(xsf::bessel_i_prime, (250.0, c64(754.9, 0.001), 1), i);
    let i = [inf, -3.797_042_092_841_488_6e307];
    near(xsf::bessel_i_prime, (0.0, c64(-720.0, 5.2e-4), 2), i);
    let i = [3.924_679_133_964_822_6e305, -2.993_555_998_122_067_4e306];
    near(xsf::bessel_i_prime, (-99.5, c64(-0.071, -0.02), 3), i);
    // next to the imaginary axis
    let i = [-1.349_249_329_523_368_5e307, 5.588_773_735_878_778e306];
    near(xsf::bessel_i_prime, (-99.25, c64(-1e-12, 0.071), 3), i);
    // v + 5 rounds.
    let z = c64(1e-35, 6.0168e-36);
    near(xsf::bessel_i_prime, (-3.7, z, 5), [-1.378_818_202_126_277e302, inf]);
    near(xsf::bessel_k_prime, (3.7, z, 5), [2.677_128_641_643_982e302, -inf]);
    let k = [4.559_206_435_650_398e307, 1.833_134_729_592_412_4e306];
    near(xsf::bessel_k_prime, (130.5, c64(0.25, -0.4), 3), k);
    let k = [2.427_724_909_520_763_3e306, -1.003_335_852_133_437_8e307];
    near(xsf::bessel_k_prime, (-1.0, c64(-710.0, -170.0), 5), k);
    let h = [-3.376_514_386_096_238e300, inf];
    near(xsf::hankel_1_prime, (166.0, c64(1.7, -3.9e-11), 1), h);
    // on the real axis, where sin(π v) times an overflowing Y is finite
    let h = [-2.027_150_900_872_106_3e302, inf];
    near(xsf::hankel_1_prime, (-253.000_000_01, c64(13.85, 0.0), 20), h);
    let h = [3.519_773_926_959_026_5e305, inf];
    near(xsf::hankel_2_prime, (-39.3, c64(-5.32e-7, -5e-14), 1), h);
    let h = [-2.311_986_075_762_965e306, -6.187_928_387_308_732e306];
    near(xsf::hankel_2_prime, (3.5, c64(-2.0, 710.0), 6), h);
}

/// Translated from `scipy.special.tests.test_basic.TestBessel.test_kvp_v0n1`
#[test]
fn test_bessel_k_prime_v0n1() {
    let z = 2.2;
    let k1 = xsf::bessel_k(1.0, z);
    xsref::assert_close_atol(xsf::bessel_k_prime(0.0, z, 1), -k1, 0.0, ATOL, (0.0, z, 1));
}

/// Translated from `scipy.special.tests.test_basic.TestBessel.test_kvp_n1`
#[test]
fn test_bessel_k_prime_n1() {
    let (v, z) = (3.0, 2.2);
    let xc = -xsf::bessel_k(v + 1.0, z) + v / z * xsf::bessel_k(v, z);
    xsref::assert_close_atol(xsf::bessel_k_prime(v, z, 1), xc, 0.0, ATOL, (v, z, 1));
}

/// Translated from `scipy.special.tests.test_basic.TestBessel.test_kvp_n2`
#[test]
fn test_bessel_k_prime_n2() {
    let (v, z) = (3.0, 2.2);
    let xc = (z * z + v * v - v) / (z * z) * xsf::bessel_k(v, z) + xsf::bessel_k(v + 1.0, z) / z;
    xsref::assert_close_atol(xsf::bessel_k_prime(v, z, 2), xc, 0.0, ATOL, (v, z, 2));
}

#[test]
fn test_bessel_prime_large_n() {
    // `1 << n` overflowed for n >= 31 (and panicked in debug builds for n >= 32)
    xsref::assert_cases(
        |(v, x, n)| xsf::bessel_i_prime(v, x, n),
        1e-13,
        &[
            ((0.0, 50.0, 31), 2.297_645_414_977_523_4e20),
            ((0.0, 50.0, 32), 2.283_520_782_378_117_5e20),
        ],
    );
    xsref::assert_close(xsf::bessel_j_prime(0.0, 10.0, 31), -0.057_250_936_023_276_89, 1e-13, 31);
}

#[test]
fn test_bessel_prime_turning_point() {
    // Arb, even and odd derivatives near x = v
    let (j, y) = (4.484_829_321_852_227_6e-11, 4.607_661_798_707_402_5e-10);
    xsref::assert_close(xsf::bessel_j_prime(200.0, 210.0, 30), j, 1e-13, 30);
    xsref::assert_close(xsf::bessel_y_prime(150.0, 152.0, 31), y, 1e-13, 31);
    let h1 = c64(1.966_053_107_497_302_4e-15, -3.412_109_532_984_578_4e-12);
    xsref::assert_close(xsf::hankel_1_prime(200.0, 200.0, 50), h1, 1e-13, 50);
    let h2 = c64(4.123_013_626_334_048e-7, 2.520_140_967_576_431_5e-7);
    xsref::assert_close(xsf::hankel_2_prime(100.0, c64(100.0, 1.0), 30), h2, 1e-13, 30);
    // Arb, second derivatives near x = ±v
    xsref::assert_close(xsf::bessel_j_prime(25.0, 25.0, 2), -0.001_873_204_103_701_397_6, 4e-15, 2);
    xsref::assert_close(xsf::bessel_y_prime(20.5, 20.49, 2), -0.005_051_257_690_216_522, 4e-15, 2);
    let h1 = c64(-0.002_441_391_134_606_734_4, -0.005_051_257_690_216_522);
    xsref::assert_close(xsf::hankel_1_prime(20.5, 20.49, 2), h1, 1e-14, 2);
    let h2 = c64(-0.008_604_379_418_560_5, 0.004_682_655_926_599_138_5);
    xsref::assert_close(xsf::hankel_2_prime(20.0, -20.01, 2), h2, 4e-15, 2);
    let h2 = c64(0.002_608_227_027_406_458_5, -0.001_256_367_856_859_751_3);
    xsref::assert_close(xsf::hankel_2_prime(30.5, -30.49, 2), h2, 4e-15, 2);
    // Arb, where the difference of orders is more accurate
    let y = 1.304_285_460_498_947e-26;
    xsref::assert_close(xsf::bessel_y_prime(-120.5, 50.0, 50), y, 1e-9, 50);
    let y = c64(-0.173_793_699_947_185_05, 701_770_557_269_180.4);
    xsref::assert_close(xsf::bessel_y_prime(50.0, c64(0.0, 50.0), 50), y, 1e-13, 50);
    let h2 = c64(1_403_541_114_538_360.8, 0.173_793_699_947_185_05);
    xsref::assert_close(xsf::hankel_2_prime(50.0, c64(0.0, 50.0), 50), h2, 1e-13, 50);
    let j = c64(-3.157_875_790_551_61e27, 0.0);
    xsref::assert_close(xsf::bessel_j_prime(100.0, c64(0.0, 100.0), 50), j, 1e-13, 50);
    let j = 1.538_974_680_710_955_7e-291;
    xsref::assert_close(xsf::bessel_j_prime(1000.0, 350.0, 120), j, 1e-11, 120);
    let j = c64(2.591_236_355_989_371_5e97, -2.665_741_521_515_680_4e97);
    xsref::assert_close(xsf::bessel_j_prime(0.0, c64(0.8, 229.0), 700), j, 1e-13, 700);
}

/// Arb, where Y overflows on the real axis
#[test]
fn test_hankel_prime_overflow() {
    let inf = f64::INFINITY;
    xsref::assert_cases(
        |(v, x, n)| xsf::hankel_1_prime(v, x, n),
        0.0,
        &[
            ((137.0, 0.5, 1), c64(1.799_882_363e-315, inf)),
            ((150.0, -0.5, 1), c64(0.0, -inf)),
            ((150.3, -0.5, 1), c64(-inf, -inf)),
            ((-150.3, 0.5, 2), c64(inf, -inf)),
        ],
    );
    xsref::assert_cases(
        |(v, x, n)| xsf::hankel_2_prime(v, x, n),
        0.0,
        &[
            ((150.0, 0.5, 1), c64(0.0, -inf)),
            ((150.0, 0.5, 2), c64(0.0, inf)),
            ((150.3, -0.5, 2), c64(inf, inf)),
            ((-150.3, -0.5, 1), c64(inf, -inf)),
        ],
    );
}

#[test]
fn test_bessel_jy_prime_c64_cut() {
    // Arb
    let cases = [
        (
            (87.0, -82.5, 1),
            [
                c64(0.010_087_365_400_843_122, 0.0),
                c64(0.119_777_349_195_156_22, 0.020_174_730_801_686_244),
            ],
        ),
        (
            (125.0, -119.5, 1),
            [
                c64(0.007_073_002_678_964_715, 0.0),
                c64(0.108_543_237_977_368_88, 0.014_146_005_357_929_43),
            ],
        ),
        (
            (1000.0, -990.0, 1),
            [
                c64(-0.001_994_307_868_209_702_3, 0.0),
                c64(-0.021_416_628_780_182_2, -0.003_988_615_736_419_405),
            ],
        ),
        (
            (1728.0, -1716.0, 1),
            [
                c64(-0.001_383_651_130_147_995, 0.0),
                c64(-0.014_803_346_753_167_355, -0.002_767_302_260_295_99),
            ],
        ),
        (
            (125.0, -120.0, 2),
            [
                c64(-0.002_017_590_728_602_675_7, 0.0),
                c64(0.033_560_325_329_538_04, -0.004_035_181_457_205_351),
            ],
        ),
    ];
    for im in [0.0, -0.0] {
        xsref::assert_cases(
            |(v, x, n)| {
                [xsf::bessel_j_prime(v, c64(x, im), n), xsf::bessel_y_prime(v, c64(x, im), n)]
            },
            4e-15,
            &cases,
        );
    }
}

/// Arb, where rounding the orders `v ± k` changes their distance to an integer, or for Y to a
/// half-integer
#[test]
fn test_bessel_prime_near_integer_order() {
    let v = (-9.0_f64).next_up();
    let close = |actual: f64, expected: f64| xsref::assert_close(actual, expected, 1e-13, v);
    close(xsf::bessel_j_prime(v, 0.5, 12), 4.645_737_214_718_703e12);
    close(xsf::bessel_i_prime(v, 0.02, 12), 1.055_101_113_474_235_5e42);
    close(xsf::bessel_y_prime((-9.5_f64).next_up(), 0.5, 12), 4.232_711_742_691_859e13);
    close(xsf::bessel_y_prime((-3.5_f64).next_up(), 1e-9, 1), -1.848_074_432_369_57e27);
    close(xsf::bessel_j_prime(3.0_f64.next_up(), 0.5, 17), -0.136_370_480_820_414_2);

    let z = c64(0.5, 0.5);
    let close = |actual: Complex64, expected: Complex64| {
        xsref::assert_close(actual, expected, 1e-13, v);
    };
    let j = c64(-2_271_029_334.229_777, 2_260_594_655.856_094);
    close(xsf::bessel_j_prime(v, z, 12), j);
    let i = c64(-2_260_594_655.856_1, 2_271_029_334.229_770_7);
    close(xsf::bessel_i_prime(v, z, 12), i);
    let y = c64(-9_447_736_031.125_31, 22_658_406_672.402_798);
    close(xsf::bessel_y_prime((-9.5_f64).next_up(), z, 12), y);

    // K overflows at the order -48.
    let i = xsf::bessel_i_prime((-29.0_f64).next_down(), c64(0.0, 1e-5), 19);
    xsref::assert_close(i.re, 4.932_846_861_100_438e293, 1e-12, -29.0);

    // where the correction is negligible, and where the term is already infinite
    let j = xsf::bessel_j_prime(1e-100, 2.5, 3);
    xsref::assert_close(j, 0.318_670_479_088_427_16, 1e-13, 1e-100);
    assert_eq!(xsf::bessel_i_prime(v, 1e-90, 19), -f64::INFINITY);
    // too large an order for a first-order correction
    assert_eq!(xsf::bessel_j_prime(-4_503_599_627_370_495.5, 1.0, 1), -f64::INFINITY);

    // The real part comes from `bessel_j_prime`.
    let h = xsf::hankel_1_prime(3.0_f64.next_up(), c64(4e-27, 0.0), 17);
    assert_eq!([h.re, h.im], [-f64::INFINITY, f64::INFINITY]);
}

/// Arb
#[test]
fn test_bessel_prime_next_to_real_axis() {
    let check = |actual: Complex64, arb: Complex64| {
        xsref::assert_close([actual.re, actual.im], [arb.re, arb.im], 1e-14, arb);
    };
    check(
        xsf::bessel_j_prime(1.0, c64(2.0, 1e-20), 1),
        c64(-0.064_471_624_737_201_03, -4.003_077_934_490_545e-21),
    );
    check(
        xsf::bessel_j_prime(2.5, c64(-3.0, 1e-20), 1),
        c64(1.707_035_725_904_116e-21, -0.133_793_188_245_661_78),
    );
    // `v - 1` rounds.
    check(
        xsf::bessel_j_prime(1e-10, c64(-3.0, 1e-20), 1),
        c64(0.339_058_958_576_936_2, 1.065_185_133_436_416e-10),
    );
    check(
        xsf::bessel_y_prime(1.0, c64(2.0, 1e-20), 1),
        c64(0.563_891_888_420_213_9, -2.016_716_205_544_037_6e-21),
    );
    check(
        xsf::bessel_y_prime(2.5, c64(-3.0, 1e-20), 1),
        c64(-1.875_156_551_600_626_3e-22, 0.394_542_032_449_000_2),
    );
    check(
        xsf::bessel_i_prime(1.5, c64(5.0, 1e-100), 1),
        c64(20.122_214_818_120_824, 1.906_659_910_500_144_4e-99),
    );
    check(
        xsf::bessel_i_prime(2.5, c64(-3.0, 1e-20), 1),
        c64(-1.955_424_978_714_219e-20, -1.836_700_584_490_664_8),
    );
    check(
        xsf::bessel_k_prime(2.5, c64(-3.0, 1e-20), 1),
        c64(6.324_946_543_115_418e-20, 5.652_079_889_592_501_5),
    );
    check(
        xsf::hankel_1_prime(3.0, c64(0.1, 1e-20), 1),
        c64(0.000_624_349_186_218_359_3, 152_852.326_575_144_43),
    );
    check(
        xsf::hankel_1_prime(2.5, c64(-0.01, 1e-20), 1),
        c64(-59_841_541.516_395_345, -0.000_132_979_259_833_037_14),
    );
    check(
        xsf::hankel_2_prime(3.0, c64(0.1, 1e-20), 1),
        c64(0.000_624_349_186_096_102_9, -152_852.326_575_144_43),
    );
}
