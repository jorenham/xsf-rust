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

/// As in xsf where `I` overflows in a part (`ierr = 2`): the exact `Re I_250'` is 1.5958e308, but
/// the sum would mix the finite part of `I_249` with the overflowing one
#[test]
fn test_bessel_i_prime_overflow() {
    xsref::assert_nan(|z| xsf::bessel_i_prime(250.0, z, 1), &[num_complex::c64(754.9, 0.001)]);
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

#[test]
fn test_bessel_prime_c64_near_overflow() {
    // Arb. AMOS rejects a term, or only the sum of the terms overflows.
    type F = fn(f64, Complex64, u32) -> Complex64;
    xsref::assert_cases(
        |(f, v, z, n): (F, f64, Complex64, u32)| {
            let w = f(v, z, n);
            [w.re, w.im]
        },
        1e-12,
        &[
            (
                (xsf::bessel_j_prime as F, 44.0, c64(41.8, 715.0), 1),
                [1.085_958_851_932_744_6e308, 6.838_303_851_012_59e307],
            ),
            (
                (xsf::bessel_y_prime as F, 26.0, c64(9.32, 712.0), 4),
                [-1.610_794_885_810_238e306, 1.526_426_887_302_460_7e307],
            ),
            // The terms cancel, which leaves Bessel's equation.
            (
                (xsf::bessel_y_prime as F, 563.1, c64(538.2, -822.0), 40),
                [1.386_856_616_155_826_7e297, 4.086_864_182_304_945e297],
            ),
            (
                (xsf::hankel_1_prime as F, 216.0, c64(3.51, -4.94), 1),
                [2.878_176_446_970_61e306, 4.438_858_019_508_106e306],
            ),
            (
                (xsf::hankel_2_prime as F, 36.4, c64(20.4, 713.0), 3),
                [4.266_522_778_767_444e307, 3.153_843_224_419_277e307],
            ),
        ],
    );
    // The true value overflows, while the shifted orders round to integers.
    let v = -1.0 + f64::EPSILON;
    let z = c64(f64::MIN_POSITIVE, f64::MIN_POSITIVE);
    xsref::assert_nan(|n| xsf::bessel_j_prime(v, z, n), &[60]);
}
