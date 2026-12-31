use std::f64::consts::FRAC_PI_2;

use num_complex::{Complex64, c64};

/// From `scipy.special.tests.test_spherical_bessel.TestSphericalJn.test_spherical_jn_exact`
#[test]
fn test_sph_bessel_j_exact() {
    // x = np.array([0.12, 1.23, 12.34, 123.45, 1234.5])
    let x: [f64; 5] = [0.12, 1.23, 12.34, 123.45, 1234.5];
    // assert_allclose(spherical_jn(2, x),
    //                 (-1/x + 3/x**3)*sin(x) - 3/x**2*cos(x))
    for x in x {
        let expected = ((-1.0 + 3.0 / (x * x)) * x.sin() - 3.0 / x * x.cos()) / x;
        assert!(expected.is_finite());
        xsref::assert_close(xsf::sph_bessel_j(2, x), expected, 1e-7, x);
    }
    let z = num_complex::c64(1e17, 0.0);
    let expected = num_complex::c64(-4.645_301_048_353_727e-18, 0.0);
    xsref::assert_close(xsf::sph_bessel_j(0, z), expected, 1e-13, z);

    // Arb, past the AMOS argument limit, where `sin z` and `cos z` overflow
    let c = num_complex::c64;
    let z = c(1e20, 740.0);
    let expected = [
        c(-9.119_334_529_230_361e300, -7.702_212_404_490_24e300),
        c(-7.702_212_404_490_24e300, 9.119_334_529_230_361e300),
    ];
    let j = [xsf::sph_bessel_j(1, z), xsf::sph_bessel_j_prime(1, z)];
    xsref::assert_close(j, expected, 1e-14, z);
    // The exact zero parts on the imaginary axis, on the real axis past the order limit, and at
    // infinity
    let (z, inf) = (c(0.0, 2.0_f64.powi(52)), f64::INFINITY);
    let j = [xsf::sph_bessel_j(0, z), xsf::sph_bessel_j_prime(0, z)];
    assert_eq!(j, [c(inf, 0.0), c(0.0, -inf)]);
    let j = xsf::sph_bessel_j((1 << 20) + 1, c(1e17, 0.0));
    assert!(j.re.is_nan() && j.im == 0.0);
    assert_eq!(xsf::sph_bessel_j_prime(1, c(inf, 0.0)), c(0.0, 0.0));
}

#[test]
fn test_sph_bessel_j_tiny_x() {
    // mpmath: sqrt(pi / (2 x)) * besselj(n + 1/2, x)
    xsref::assert_cases(
        |(n, x)| xsf::sph_bessel_j(n, x),
        1e-15,
        &[
            ((1, 1.166e-222), 3.886_666_666_666_666e-223),
            ((2, 1e-150), 6.666_666_666_666_667e-302),
            ((5, 1e-60), 9.620_009_620_009_619e-305),
        ],
    );
    assert_eq!(xsf::sph_bessel_j(3, -1e-150).to_bits(), (-0.0_f64).to_bits());
    // f_n(-x) = (-1)^n f_n(x) (DLMF 10.47.14, 10.47.16)
    xsref::assert_cases(
        |(n, x)| [xsf::sph_bessel_j(n, x), xsf::sph_bessel_i(n, x)],
        0.0,
        &[((1, -0.0), [-0.0; 2])],
    );

    // Arb: complex j_n and i_n at tiny |z| (#3622)
    let c = num_complex::c64;
    xsref::assert_cases(
        |(n, z)| [xsf::sph_bessel_j(n, z), xsf::sph_bessel_i(n, z)],
        1e-15,
        &[
            ((0, c(1e-309, 0.0)), [c(1.0, 0.0); 2]),
            ((1, c(1e-220, 0.0)), [c(3.333_333_333_333_333_5e-221, 0.0); 2]),
            (
                (1, c(1e-220, -2e-220)),
                [c(3.333_333_333_333_333_5e-221, -6.666_666_666_666_667e-221); 2],
            ),
            ((2, c(-1e-150, 2e-150)), [c(-2e-301, -2.666_666_666_666_666_6e-301); 2]),
            ((10, c(1e-220, 0.0)), [c(0.0, 0.0); 2]),
        ],
    );
}

#[test]
fn test_sph_bessel_j_backward() {
    // Arb references at the argument and order limits.
    xsref::assert_close(
        xsf::sph_bessel_j(96, 0.125),
        2.305_750_673_464_298e-267,
        1e-14,
        (96, 0.125),
    );
    xsref::assert_close(
        xsf::sph_bessel_j_prime(64, -64.0),
        -0.003_794_309_166_598_366_4,
        1e-14,
        (64, -64.0),
    );
    xsref::assert_close(
        xsf::sph_bessel_j_prime(97, 97.0),
        0.002_367_988_130_350_178_4,
        1e-15,
        (97, 97.0),
    );
}

#[test]
fn test_sph_bessel_j_large_order() {
    // Arb, x > n > 96
    xsref::assert_cases(
        |(n, x)| xsf::sph_bessel_j(n, x),
        1e-15,
        &[((300, 480.7), 1.637_783_039_374_674_8e-4), ((400, 559.2), -4.058_147_453_805_72e-6)],
    );
    // (libm rounding differs by about 12 ulp here, #3269)
    xsref::assert_cases(
        |(n, x)| xsf::sph_bessel_j_prime(n, x),
        4e-15,
        &[((500, 800.5), 1.134_423_816_465_471_6e-4), ((3000, 7095.0), 2.082_130_776_641_701_6e-5)],
    );
    // next to a zero (#3626)
    let j = xsf::sph_bessel_j(144, 185.0);
    xsref::assert_close(j, 3.205_311_830_450_040_4e-6, 1e-13, (144, 185.0));
}

#[test]
fn test_sph_bessel_prime_tiny_x() {
    // mpmath: (n f_{n-1}(x) -/+ (n + 1) f_{n+1}(x)) / (2n + 1), DLMF 10.51.2 and 10.51.4
    xsref::assert_cases(
        |(n, x)| xsf::sph_bessel_j_prime(n, x),
        1e-15,
        &[((2, 7.5e-179), 1e-179), ((3, -1e-100), 2.857_142_857_142_857e-202)],
    );
    xsref::assert_cases(
        |(n, x)| xsf::sph_bessel_i_prime(n, x),
        1e-15,
        &[((2, 7.5e-179), 1e-179), ((5, 1e-60), 4.810_004_810_004_809_4e-244)],
    );

    // the same leading term n z^(n - 1) / (2n + 1)!! for complex z
    let z = num_complex::c64(0.0, 1e-300);
    let expected = num_complex::c64(0.0, 1.333_333_333_333_333_3e-301);
    xsref::assert_close(
        [xsf::sph_bessel_j_prime(2, z), xsf::sph_bessel_i_prime(2, z)],
        [expected; 2],
        1e-15,
        z,
    );
    // Arb: complex j_0' = -j_1 and i_0' = i_1 at tiny |z| (#3622)
    let c = num_complex::c64;
    let w = c(3.333_333_333_333_333_5e-221, 6.666_666_666_666_667e-221);
    xsref::assert_cases(
        |(n, z)| [xsf::sph_bessel_j_prime(n, z), xsf::sph_bessel_i_prime(n, z)],
        1e-15,
        &[
            ((0, c(1e-220, 2e-220)), [-w, w]),
            (
                (0, c(1e-309, 0.0)),
                [c(-3.333_333_333_333_36e-310, 0.0), c(3.333_333_333_333_36e-310, 0.0)],
            ),
        ],
    );

    // underflow to +0, since j_7' and i_7' are even
    assert_eq!(xsf::sph_bessel_j_prime(7, -1e-80).to_bits(), 0);
    assert_eq!(xsf::sph_bessel_i_prime(7, -1e-80).to_bits(), 0);
    xsref::assert_cases(
        |(n, x)| [xsf::sph_bessel_j_prime(n, x), xsf::sph_bessel_i_prime(n, x)],
        0.0,
        &[((0, -0.0), [0.0, -0.0]), ((2, -0.0), [-0.0; 2])],
    );

    // y_n(x) and y_{n-1}(x) both overflow, y_n'(x) = y_{n-1}(x) - (n + 1) y_n(x) / x
    xsref::assert_close(xsf::sph_bessel_y_prime(8, 7e-46), f64::INFINITY, 0.0, (8, 7e-46));
    xsref::assert_close(xsf::sph_bessel_y_prime(7, -7e-46), f64::NEG_INFINITY, 0.0, (7, -7e-46));
    xsref::assert_close(xsf::sph_bessel_y_prime(3, 0.0), f64::INFINITY, 0.0, (3, 0.0));
}

#[test]
fn test_sph_bessel_complex_real_overflow() {
    // mpmath: y_1(1e-300) = -1e600, y_2(-1e-300) = 3e900, y_50(1e-10) = -2.7e588, and (DLMF
    // 10.51.2, 10.51.5) y_1'(1e-300) = 2e900 and k_1'(1e-300) = -3.1e900
    let c = num_complex::c64;
    let inf = f64::INFINITY;
    assert_eq!(xsf::sph_bessel_y(1, c(1e-300, 0.0)), c(-inf, 0.0));
    assert_eq!(xsf::sph_bessel_y(2, c(-1e-300, 0.0)), c(inf, 0.0));
    assert_eq!(xsf::sph_bessel_y(50, c(1e-10, 0.0)), c(-inf, 0.0));
    assert_eq!(xsf::sph_bessel_y_prime(1, c(1e-300, 0.0)), c(inf, 0.0));
    assert_eq!(xsf::sph_bessel_k_prime(1, c(1e-300, 0.0)), c(-inf, 0.0));
}

#[test]
fn test_sph_bessel_complex_real_axis() {
    // Arb: j_n and j_n' near the turning point (#3626)
    let c = |re| num_complex::c64(re, 0.0);
    xsref::assert_cases(
        |(n, x)| [xsf::sph_bessel_j(n, c(x)), xsf::sph_bessel_j_prime(n, c(x))],
        1e-15,
        &[
            ((300, 350.6), [c(-0.000_324_802_692_975_710_2), c(0.002_042_741_588_531_655_5)]),
            ((500, 473.0), [c(3.490_551_333_565_646_5e-6), c(1.232_714_576_018_711_4e-6)]),
        ],
    );
}

#[test]
fn test_sph_bessel_complex_large_z() {
    // Arb: |z| > 2n, where AMOS loses digits
    let c = num_complex::c64;
    let z = c(3000.0, 0.5);
    let expected = c(-0.000_373_733_158_020_369_15, -1.870_457_771_544_109e-5);
    xsref::assert_close(xsf::sph_bessel_j(100, z), expected, 1e-15, z);
    let z = c(1119.0, 0.001);
    let expected = c(-0.000_546_739_749_095_384_3, -7.045_441_137_388_272e-7);
    xsref::assert_close(xsf::sph_bessel_j_prime(60, z), expected, 1e-15, z);
    let z = c(0.5, -3350.0);
    let expected = c(0.000_114_698_804_378_195_27, -0.000_227_273_012_240_057_28);
    xsref::assert_close(xsf::sph_bessel_i(91, z), expected, 1e-15, z);
    let z = c(1e-80, -1275.0);
    let expected = c(7.780_954_957_240_231e-84, 8.378_390_584_955_358e-5);
    xsref::assert_close(xsf::sph_bessel_i_prime(70, z), expected, 1e-15, z);
}

/// The real and imaginary parts, where the sign of a zero part is ignored
fn parts([a, b, c, d]: [num_complex::Complex64; 4]) -> [f64; 8] {
    // `-0.0 + 0.0` is `+0.0`
    [a.re, a.im, b.re, b.im, c.re, c.im, d.re, d.im].map(|x| x + 0.0)
}

/// Where AMOS overflows (#1652): each part is infinite with the sign of the exact one, or close to
/// it (exact: the upward recurrence in mpmath), or NaN as from AMOS where that doesn't apply
#[test]
fn test_sph_bessel_complex_overflow() {
    let c = num_complex::c64;
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    let cases = [
        // `y_3(z) ~ -15 / z^4`
        (
            3,
            c(7.786_555_624_829_038e-143, 5.533_972_046_040_827e-144),
            [c(-inf, inf), c(inf, -inf), c(inf, -inf), c(-inf, inf)],
        ),
        (
            16,
            c(1.792_190_853_037_550_6e-24, 8.774_374_231_597_158e-154),
            [
                c(-inf, 7.867_208_883_950_437e+292),
                c(inf, -inf),
                c(inf, -1.235_778_281_703_752_5e+293),
                c(-inf, inf),
            ],
        ),
        (
            47,
            c(-6.303_641_341_263_501e-08, 4.350_847_073_631_233e-248),
            [
                c(-inf, -4.122_211_410_107_205e+179),
                c(-inf, -3.204_312_367_409_637e+188),
                c(inf, 6.475_154_541_268_409e+179),
                c(inf, 5.033_322_096_630_516e+188),
            ],
        ),
        // `sin z` and `cos z` overflow
        (
            69,
            c(1.711_550_130_702_050_8e-165, 856.830_233_793_455_2),
            [
                c(-inf, 7.814_716_409_066_995_5e+202),
                c(7.831_240_838_920_502e+202, inf),
                c(0.001_673_147_087_091_012_4, -0.000_756_668_577_395_661_5),
                c(-0.001_666_748_202_095_432_4, 0.000_756_134_610_297_511),
            ],
        ),
        // `exp(-x)` underflows and `2^e` overflows
        (16500, c(10000.0, 1.0), [c(-inf, inf), c(inf, -inf), c(-inf, -inf), c(inf, inf)]),
        // the leading Laurent term, by a subnormal real part off the imaginary axis
        (84, c(5e-324, 7.5e-9), [c(-inf, inf), c(-inf, -inf), c(inf, -inf), c(inf, inf)]),
        // `1 / z` overflows, and the zero parts of `y_n(iy)` are exact
        (
            0,
            c(0.0, 1e-310),
            [c(0.0, inf), c(-inf, 0.0), c(-FRAC_PI_2, -inf), c(inf, -5.235_987_755_983e-311)],
        ),
        (
            2,
            c(0.0, 1e-120),
            [
                c(0.0, -inf),
                c(inf, 0.0),
                c(1.047_197_551_196_597_6e-241, inf),
                c(-inf, -2.094_395_102_393_195_5e-121),
            ],
        ),
        // `k_1(-1) = 0`, so the first step cancels
        (
            200,
            c(-1.0, 1e-310),
            [
                c(inf, 1.016_860_265_749_292_2e126),
                c(inf, 2.054_032_505_023_626_1e128),
                c(-inf, -1.593_321_907_432_099e126),
                c(-inf, -3.218_549_788_308_514_4e128),
            ],
        ),
    ];
    for (n, z, expected) in cases {
        let actual = [
            xsf::sph_bessel_y(n, z),
            xsf::sph_bessel_y_prime(n, z),
            xsf::sph_bessel_k(n, z),
            xsf::sph_bessel_k_prime(n, z),
        ];
        xsref::assert_close(parts(actual), parts(expected), 1e-13, (n, z));
    }

    // `exp(-x)` overflows, and `Re y_0` (`8.6761e289`, `3.4704e294` and `1.7493e308`, just below
    // `f64::MAX`) underflows before the final scaling, so that only a few digits are left
    let cases = [(1, 1420.0), (40_000, 1420.0), (28_000, 1451.93)];
    for z in cases.map(|(re, im)| c(f64::from_bits(re), im)) {
        let (y, dy) = (xsf::sph_bessel_y(0, z), xsf::sph_bessel_y_prime(0, z));
        xsref::assert_close([y.re, y.im, dy.re, dy.im], [nan, inf, inf, nan], 0.0, z);
    }

    // NaN where the error interval of the nonzero part of `y_n(iy)` crosses `f64::MAX`, as for `Im
    // y_65' = 1.7977e308` (overflows), unlike for `Im y_190 = -1.7977e308` (Arb)
    let y = xsf::sph_bessel_y(190, c(0.0, 3.319_797_795_277_489_5));
    let dy = xsf::sph_bessel_y_prime(65, c(0.0, 720.031_463_373_729_7));
    assert_eq!([y.re, dy.re], [0.0; 2]);
    xsref::assert_close(y.im, -1.797_693_134_862_259e308, 1e-13, 190);
    xsref::assert_nan(|x| x, &[dy.im]);

    // Within the cutoff on the error growth `exp(n (n + 1) / |z|) = 1024` of the recurrence
    let z = c(-717.02, 1e-8);
    let (k, dk) = (xsf::sph_bessel_k(70, z), xsf::sph_bessel_k_prime(70, z));
    let expected = [
        -1.711_718_179_477_103e307,
        1.717_596_095_670_766e299,
        1.717_596_095_670_765_9e307,
        -1.723_474_510_911_305e299,
    ];
    xsref::assert_close([k.re, k.im, dk.re, dk.im], expected, 1e-12, z);
}

/// Past the cutoff of the recurrence, where the scaled cylindrical functions still give the value
#[test]
fn test_sph_bessel_k_complex_overflow_past_cutoff() {
    let c = num_complex::c64;
    let inf = f64::INFINITY;
    // Arb
    let z = c(-717.01, 1e-8);
    let (k, dk) = (xsf::sph_bessel_k(70, z), xsf::sph_bessel_k_prime(70, z));
    let expected = [-1.694_628_104_741_958_4e307, 1.700_447_529_749_160_5e307];
    xsref::assert_close([k.re, dk.re], expected, 1e-12, z);
    let z = c(-800.0, 1.0);
    assert_eq!(xsf::sph_bessel_k(300, z), c(-inf, inf));
    assert_eq!(xsf::sph_bessel_k_prime(300, z), c(inf, -inf));

    // NaN for an infinite `z`
    xsref::assert_nan(
        |(n, z)| [xsf::sph_bessel_k(n, z).re, xsf::sph_bessel_k_prime(n, z).re],
        &[(1, c(inf, 1.0))],
    );
}

/// Arb: each part overflows on its own where the cylindrical functions overflow (#3991)
#[test]
fn test_sph_bessel_complex_overflow_scaled() {
    type F = fn(i64, Complex64) -> Complex64;
    let inf = f64::INFINITY;
    xsref::assert_cases(
        |(f, n, z): (F, i64, Complex64)| {
            let w = f(n, z);
            [w.re, w.im]
        },
        1e-12,
        &[
            ((xsf::sph_bessel_j as F, 2, c64(300.0, 718.0)), [1.724_542_559_148_032e308, -inf]),
            (
                (xsf::sph_bessel_j_prime as F, 10, c64(3.0, 718.0)),
                [6.217_262_431_421_139e307, -inf],
            ),
            (
                (xsf::sph_bessel_y as F, 80, c64(12.0, -718.0)),
                [-2.480_639_130_351_08e306, -4.457_611_397_303_285e306],
            ),
            ((xsf::sph_bessel_y as F, 139, c64(0.431, -0.431)), [inf, -2.711_662_786_380_416e306]),
            (
                (xsf::sph_bessel_y_prime as F, 83, c64(-7.5, 720.0)),
                [2.585_590_075_320_207e307, -8.402_049_905_852_308e306],
            ),
            (
                (xsf::sph_bessel_k as F, 194, c64(-3.68, -0.101)),
                [-5.279_276_011_160_017e307, -7.103_506_801_875_051e307],
            ),
            (
                (xsf::sph_bessel_k_prime as F, 144, c64(0.558, 0.558)),
                [1.470_827_632_029_075_5e306, inf],
            ),
        ],
    );
}

#[test]
fn test_sph_bessel_complex_overflow_small_part() {
    let c = num_complex::c64;
    let inf = f64::INFINITY;
    let z = c(1e-155, 1e-155);
    xsref::assert_close(xsf::sph_bessel_y(1, z), c(-0.5, inf), 0.0, (1, z));
    xsref::assert_close(xsf::sph_bessel_y(3, z), c(inf, inf), 0.0, (3, z));
    xsref::assert_close(xsf::sph_bessel_y_prime(2, z), c(-inf, -inf), 0.0, (2, z));
    xsref::assert_close(xsf::sph_bessel_k(1, z), c(-FRAC_PI_2 / 2.0, -inf), 0.0, (1, z));
    assert_eq!(xsf::sph_bessel_k_prime(2, c(1e-280, -1e-128)), c(-inf, inf));
    let z = c(-1e-240, 1e-105);
    let k = xsf::sph_bessel_k(3, z);
    xsref::assert_close([k.re, k.im], [inf, -9.424_777_960_769_381e286], 1e-15, z);
    // Next to a diagonal, the rounded phase of sqrt(π / (2z)) would lose the smaller part.
    let z = c(0.003, 0.003_f64.next_up());
    let y = xsf::sph_bessel_y(75, z);
    xsref::assert_close([y.re, y.im], [inf, 7.340_624_682_251_924e303], 1e-13, (75, z));
    // π / (2z) overflows, but its square root does not.
    let z = c(1e-310, 1e-309);
    let y = xsf::sph_bessel_y(3_000_000, z);
    assert_eq!([y.re, y.im], [-inf, -inf]);
}

#[test]
fn test_sph_bessel_k_complex_overflow_regular_term() {
    let c = num_complex::c64;
    let inf = f64::INFINITY;
    let z = c(0.0, 1.5e-8);
    let k = xsf::sph_bessel_k(33, z);
    xsref::assert_close([k.re, k.im], [-inf, 2.079_016_698_259_102e-306], 1e-13, (33, z));
    let z = c(0.0, 1.0);
    let dk = xsf::sph_bessel_k_prime(150, z);
    xsref::assert_close([dk.re, dk.im], [-inf, -2.082_131_431_103_169e-307], 1e-13, (150, z));
}

#[test]
fn test_sph_bessel_k_complex_overflow_subnormal_term() {
    let c = num_complex::c64;
    let inf = f64::INFINITY;
    let tiny = f64::from_bits(1);
    let z = c(0.0, tiny);
    xsref::assert_close(xsf::sph_bessel_k(1, z), c(-inf, tiny), 0.0, (1, z));
    xsref::assert_close(xsf::sph_bessel_k_prime(0, z), c(inf, -tiny), 0.0, (0, z));

    let k = xsf::sph_bessel_k(5, c(-0.0, -1e-100));
    let dk = xsf::sph_bessel_k_prime(2, z);
    assert_eq!(k.im.to_bits(), (-0.0_f64).to_bits());
    assert_eq!(dk.im.to_bits(), (-0.0_f64).to_bits());

    // Arb puts the imaginary part just above half the smallest subnormal.
    let k = xsf::sph_bessel_k(9, c(0.0, 1.003_253_566_725_987_9e-35));
    assert_eq!(k.re, -inf);
    assert!(k.im.to_bits() == tiny.to_bits() || k.im.is_nan());
}

/// Unlike in xsf where the cylindrical `I` overflows in a part (`ierr = 2`): the exact `Im i_0` and
/// `Im i_0'` are about 6.27e306, but `sqrt(pi / (2 z))` would mix the finite part of `I` with the
/// overflowing one
#[test]
#[expect(clippy::too_many_lines, reason = "one row per reference")]
fn test_sph_bessel_i_complex_overflow() {
    // Arb
    let z = num_complex::c64(716.0, 0.1);
    let (i, di) = (xsf::sph_bessel_i(0, z), xsf::sph_bessel_i_prime(0, z));
    let exact = [
        6.262_345_160_919_616e307,
        6.274_469_264_410_606e306,
        6.253_598_746_574_623e307,
        6.265_718_254_843_475e306,
    ];
    xsref::assert_close([i.re, i.im, di.re, di.im], exact, 1e-15, z);
    // Arb, where i_{n-1}(z) overflows, and where AMOS flushes e^-z i_n(z) to zero
    let c = num_complex::c64;
    let inf = f64::INFINITY;
    xsref::assert_cases(
        |(n, z)| xsf::sph_bessel_i_prime(n, z),
        1e-12,
        &[
            ((600, c(909.0, 0.1)), c(1.567_478_533_065_784_2e308, 1.885_662_930_713_225_3e307)),
            ((1452, c(1410.0, 0.0)), c(2.829_994_860_912_357e306, 0.0)),
            ((1452, c(1_410.938_034_595_939_1, 0.0)), c(1.086_917_413_018_195_5e307, 0.0)),
            ((1452, c(1_410.938_034_595_939_3, 0.0)), c(1.086_917_413_018_55e307, 0.0)),
            ((1455, c(1_417.166_554_834_418_8, 0.0)), c(inf, 0.0)),
            ((1455, c(1_417.166_554_834_419, 0.0)), c(inf, 0.0)),
            (
                (1452, c(1_410.146_579_274_941_1, 1e-300)),
                c(3.492_368_896_169_999e306, 5_010_560.476_793_483),
            ),
            (
                (1452, c(1_410.146_579_274_941_4, 1e-300)),
                c(3.492_368_896_171_138_7e306, 5_010_560.476_795_117),
            ),
            (
                (1452, c(-1_410.146_579_274_941_1, 1e-300)),
                c(-3.492_368_896_169_999e306, 5_010_560.476_793_483),
            ),
            (
                (1452, c(-1_410.146_579_274_941_4, 1e-300)),
                c(-3.492_368_896_171_138_7e306, 5_010_560.476_795_117),
            ),
        ],
    );

    // Arb, past the AMOS argument limit
    xsref::assert_cases(
        |(n, z)| [xsf::sph_bessel_i(n, z), xsf::sph_bessel_i_prime(n, z)],
        1e-14,
        &[
            (
                (2, c(1.0, 1e17)),
                [
                    c(-7.168_074_090_601_587e-18, 1.040_708_029_255_391_4e-17),
                    c(-5.459_163_336_860_103e-18, 1.366_486_364_314_799_1e-17),
                ],
            ),
            ((3, c(1e300, -1e-300)), [c(inf, -inf), c(inf, -inf)]),
        ],
    );
    // The exact zero parts on the imaginary and real axes
    let z = c(0.0, 2.0_f64.powi(52));
    assert_eq!([xsf::sph_bessel_i(0, z).im, xsf::sph_bessel_i_prime(0, z).re], [0.0; 2]);
    assert_eq!(xsf::sph_bessel_i_prime(1, c(1e17, 0.0)), c(inf, 0.0));
    // past the largest order, both parts stay NaN as in xsf
    xsref::assert_nan(|z| xsf::sph_bessel_i((1 << 20) + 1, z), &[c(0.0, 1e17)]);
    // Arb, where the real derivative recovers more digits than the complex recurrence.
    let z = c(26_904.310_197_852_858, 0.0);
    let di = xsf::sph_bessel_i_prime(40_000, z);
    xsref::assert_close(di, c(5.557_337_892_420_241e303, 0.0), 1e-15, z);
    // Arb, including lost phases and scaled I underflow. Check each component separately.
    xsref::assert_cases(
        |(n, z)| {
            let (i, di) = (xsf::sph_bessel_i(n, z), xsf::sph_bessel_i_prime(n, z));
            [i.re, i.im, di.re, di.im]
        },
        1e-12,
        &[
            (
                (1000, c(1000.0, -f64::from_bits(1))),
                [
                    6.945_434_117_599_361e227,
                    -4.851_514_796_391_885e-96,
                    9.819_575_267_434_758e227,
                    -6.856_729_256_719_289e-96,
                ],
            ),
            (
                (1345, c(1_345.904_259_362_98, 1e-300)),
                [1.271_853_169_204_459_4e308, 179_769_313.486_254_72, inf, 254_027_088.959_997_53],
            ),
            (
                (1350, c(1_349.267_295_658_294_4, 1e-300)),
                [1.797_693_134_858_570_1e308, 254_248_473.199_529_95, inf, 359_490_361.538_615_64],
            ),
            (
                (1452, c(1_434.305_720_777_162_4, -1e-300)),
                [inf, -3.396_497_490_881_622_4e21, inf, -4.830_967_130_765_385e21],
            ),
            (
                (1500, c(1443.0, 0.1)),
                [
                    1.047_992_540_315_484_2e308,
                    1.521_930_516_934_753e307,
                    1.511_372_703_961_158_3e308,
                    2.194_311_435_692_207e307,
                ],
            ),
            (
                (1500, c(1450.0, f64::from_bits(1))),
                [inf, 1.800_217_322_818_693_7e-11, inf, 2.589_042_347_330_793e-11],
            ),
            // Arb gives Re i_n = -1.941515526819248e296, lost to phase cancellation.
            ((1500, c(1450.0, 1.091_938_160_636_662_7)), [f64::NAN, inf, inf, inf]),
            (
                (1500, c(1900.0, 3.515_534_544_340_743e-268)),
                [inf, 1.797_693_134_862_145_5e308, inf, inf],
            ),
            (
                (1501, c(-1450.0, 1e-40)),
                [-inf, 1.472_762_536_125_201e272, inf, -2.118_832_708_739_776_3e272],
            ),
            ((7923, c(7_965.851_505_503_468, -0.285_932_161_969_900_9)), [inf, -inf, inf, -inf]),
        ],
    );
}

fn re_im(z: Complex64) -> [f64; 2] {
    [z.re, z.im]
}

#[test]
fn test_sph_bessel_small_part() {
    xsref::assert_cases(
        |(n, z)| re_im(xsf::sph_bessel_j(n, z)),
        1e-14,
        &[
            ((0, c64(0.01, -1e-12)), [0.999_983_333_416_666_5, 3.333_300_000_119_047_3e-15]),
            ((0, c64(3e-10, 2e-10)), [1.0, -2.000_000_000_000_000_2e-20]),
            ((1, c64(2.0, 1e-20)), [0.435_397_774_979_991_6, 1.925_093_843_284_923e-22]),
        ],
    );
    xsref::assert_cases(
        |(n, z)| re_im(xsf::sph_bessel_y(n, z)),
        1e-14,
        &[
            ((1, c64(2.0, 1e-20)), [-0.350_612_004_276_055_27, 5.586_854_225_496_264_4e-21]),
            ((2, c64(-5.0, 1e-15)), [-0.164_995_457_601_104_43, 8.144_109_295_343_599e-17]),
        ],
    );
    xsref::assert_cases(
        |(n, z)| re_im(xsf::sph_bessel_i(n, z)),
        1e-14,
        &[((1, c64(-3.0, 1e-15)), [-2.242_790_117_769_266, 1.844_098_230_623_79e-15])],
    );
    xsref::assert_cases(
        |(n, z)| re_im(xsf::sph_bessel_k(n, z)),
        1e-14,
        &[
            ((1, c64(-3.0, 1e-15)), [-7.011_175_026_810_324, 5.842_645_855_675_271e-15]),
            ((2, c64(-0.1, 1e-20)), [-4_704.555_714_389_118, -1.412_929_112_893_469_8e-15]),
        ],
    );
}

#[test]
fn test_sph_bessel_prime_small_part() {
    xsref::assert_cases(
        |(n, z)| re_im(xsf::sph_bessel_j_prime(n, z)),
        1e-14,
        &[
            ((1, c64(0.001, 1e-12)), [0.333_333_233_333_339_3, -1.999_999_761_904_771_2e-16]),
            ((2, c64(2.0, 1e-20)), [0.137_725_851_394_271_74, -3.850_187_686_569_846e-22]),
            ((1, c64(3e-8, 2e-8)), [0.333_333_333_333_333_26, -1.199_999_999_999_999_8e-16]),
            // j_174(z) underflows
            ((174, c64(2.0, 1.0)), [2.062_102_556_440_371e-308, -2.171_919_180_814_853e-307]),
            ((80, c64(-105.8, 1e-5)), [-0.007_609_568_410_625_976_5, -2.553_771_549_959_989e-9]),
        ],
    );
    xsref::assert_cases(
        |(n, z)| re_im(xsf::sph_bessel_y_prime(n, z)),
        1e-14,
        &[
            ((1, c64(2.0, 1e-20)), [0.558_685_422_549_626_5, -3.833_794_204_115_988e-21]),
            // inside the region of y_63, but outside that of y_64
            ((64, c64(73.0, 6.46e-5)), [-0.004_093_901_610_983_564, -2.561_244_893_604_001e-7]),
        ],
    );
    xsref::assert_cases(
        |(n, z)| re_im(xsf::sph_bessel_i_prime(n, z)),
        1e-14,
        &[
            ((1, c64(0.001, 1e-12)), [0.333_333_433_333_339_3, 2.000_000_238_095_247_2e-16]),
            ((2, c64(-3.0, 1e-15)), [-1.146_288_593_068_565_1, 1.063_310_145_788_792e-15]),
            // inside the region of i_0, but outside that of i_1
            ((1, c64(-1.5, 5.92e-5)), [0.590_284_099_597_785_7, -2.295_212_866_609_927e-5]),
        ],
    );
    xsref::assert_cases(
        |(n, z)| re_im(xsf::sph_bessel_k_prime(n, z)),
        1e-14,
        &[
            ((1, c64(-3.0, 1e-15)), [5.842_645_855_675_27, -4.674_116_684_540_216_5e-15]),
            ((1, c64(-1.5, 5.92e-5)), [2.607_341_000_274_008_7, 3.087_091_703_051_391e-5]),
        ],
    );
}

#[test]
fn test_sph_bessel_next_to_imaginary_axis() {
    xsref::assert_cases(
        |(n, z)| re_im(xsf::sph_bessel_j(n, z)),
        1e-14,
        &[
            ((1, c64(-1e-16, 3.0)), [-1.844_098_230_623_789_7e-16, 2.242_790_117_769_266]),
            ((4, c64(1e-12, -8.0)), [50.989_525_279_322, 5.291_713_713_532_267_5e-11]),
        ],
    );
    xsref::assert_cases(
        |(n, z)| re_im(xsf::sph_bessel_y(n, z)),
        1e-14,
        &[
            ((3, c64(6e-17, -1.0)), [-13.601_474_232_819_296, 3.423_156_953_376_405_5e-15]),
            ((0, c64(-1e-16, 5.0)), [-1.187_224_417_456_623_7e-15, 14.841_989_704_957_57]),
        ],
    );
    xsref::assert_cases(
        |(n, z)| re_im(xsf::sph_bessel_i(n, z)),
        1e-14,
        &[
            ((1, c64(1e-16, 3.0)), [-1.834_116_638_216_149e-17, 0.345_677_499_762_355_96]),
            ((4, c64(-1e-12, -8.0)), [0.020_880_191_012_225_997, 1.161_041_248_164_802e-13]),
        ],
    );
    xsref::assert_cases(
        |(n, z)| re_im(xsf::sph_bessel_k(n, z)),
        1e-14,
        &[
            ((4, c64(1e-14, 0.65)), [-0.000_291_064_029_547_355_4, -1_465.312_339_437_285_6]),
            ((10, c64(-3e-17, -2.8)), [2.850_278_792_570_301_6e-6, -15_281.810_268_183_444]),
        ],
    );
    xsref::assert_nan(|(n, z)| xsf::sph_bessel_k(n, z).re, &[(-1, c64(0.0, 2.0))]);
}

#[test]
fn test_sph_bessel_prime_next_to_imaginary_axis() {
    xsref::assert_cases(
        |(n, z)| re_im(xsf::sph_bessel_j_prime(n, z)),
        1e-14,
        &[((2, c64(1e-14, 3.0)), [1.063_310_145_788_791_8e-14, 1.146_288_593_068_565_1])],
    );
    xsref::assert_cases(
        |(n, z)| re_im(xsf::sph_bessel_y_prime(n, z)),
        1e-14,
        &[((1, c64(1e-16, -2.0)), [3.011_053_573_396_881e-17, -1.008_216_564_389_214_3])],
    );
    xsref::assert_cases(
        |(n, z)| re_im(xsf::sph_bessel_i_prime(n, z)),
        1e-14,
        &[
            ((2, c64(-1e-16, 3.0)), [1.309_058_341_496_594_5e-17, 0.047_040_002_686_622_41]),
            // next to the edge for the order n - 1/2
            ((4, c64(2e-5, 1.0)), [-2.261_259_241_826_974_2e-7, -0.003_951_502_071_058_089]),
        ],
    );
    xsref::assert_cases(
        |(n, z)| re_im(xsf::sph_bessel_k_prime(n, z)),
        1e-14,
        &[
            ((3, c64(1e-16, 2.0)), [-0.120_957_213_510_697_92, 3.510_324_038_299_231_6]),
            ((6, c64(1e-6, 1.0)), [-118_072.328_363_430_88, -0.936_973_080_981_957_3]),
        ],
    );
}

#[test]
fn test_sph_bessel_small_x_underflow() {
    // mpmath: sqrt(pi / (2 x)) * besselj(n + 1/2, x) etc.
    xsref::assert_close(
        xsf::sph_bessel_j(256, 12.0),
        9.023_631_246_020_03e-310,
        1e-13,
        (256, 12.0),
    );
    xsref::assert_cases(
        |(n, x)| [xsf::sph_bessel_j_prime(n, x), xsf::sph_bessel_i_prime(n, x)],
        1e-13,
        &[
            ((256, 12.0), [1.922_937_600_412_866e-308, 2.548_870_172_169_520_4e-308]),
            ((38, 1.6e-7), [1.342_663_609_784_847e-307, 1.342_663_609_784_847_7e-307]),
        ],
    );

    // Arb puts j_58' just below half the smallest subnormal.
    assert_eq!(xsf::sph_bessel_j_prime(58, 9.759_432_018_350_135e-5).to_bits(), 0);

    // the product for x^n / (2n + 1)!! overflows, but the result underflows
    assert_eq!(xsf::sph_bessel_j(1_200_000, 1500.0), 0.0);
    let c = num_complex::c64;
    assert_eq!(xsf::sph_bessel_j(1_200_000, c(1500.0, 1.0)), c(0.0, 0.0));

    // Arb: complex j_n, i_n and derivatives where AMOS underflows the cylindrical kernel (#3622)
    xsref::assert_cases(
        |(n, z)| [xsf::sph_bessel_j(n, z), xsf::sph_bessel_i(n, z)],
        1e-15,
        &[(
            (41, c(1e-6, 1e-6)),
            [
                c(1.955_032_467_765_258_5e-303, 1.955_032_467_765_212_5e-303),
                c(1.955_032_467_765_212_5e-303, 1.955_032_467_765_258_5e-303),
            ],
        )],
    );
    xsref::assert_cases(
        |(n, z)| [xsf::sph_bessel_j_prime(n, z), xsf::sph_bessel_i_prime(n, z)],
        1e-15,
        &[(
            (42, c(1e-6, 1e-6)),
            [
                c(9.660_160_428_957_75e-304, 9.660_160_428_957_517e-304),
                c(9.660_160_428_957_517e-304, 9.660_160_428_957_75e-304),
            ],
        )],
    );
    // Arb: f_n' where AMOS flushes f_(n-1) to 0 (#3622); the series takes about n roundings
    let rtol = 5e-15;
    xsref::assert_cases(
        |(n, z)| [xsf::sph_bessel_j_prime(n, z), xsf::sph_bessel_i_prime(n, z)],
        rtol,
        &[
            (
                (315, c(25.14, 0.0)),
                [c(1.134_084_786_916_067_2e-306, 0.0), c(3.097_570_989_381_328e-306, 0.0)],
            ),
            (
                (316, c(-25.19, 0.0)),
                [c(-8.445_417_032_707_478e-308, 0.0), c(-2.308_584_335_734_537e-307, 0.0)],
            ),
        ],
    );
    let z = c(1e-12, 25.14);
    let expected = c(-3.097_570_989_381_328e-306, 3.881_244e-317);
    xsref::assert_close(xsf::sph_bessel_j_prime(315, z), expected, rtol, z);
}

/// From `scipy.special.tests.test_spherical_bessel.TestSphericalYn.test_spherical_yn_exact`
#[test]
fn test_sph_bessel_y_exact() {
    // x = np.array([0.12, 1.23, 12.34, 123.45, 1234.5])
    let x: [f64; 5] = [0.12, 1.23, 12.34, 123.45, 1234.5];
    // assert_allclose(spherical_yn(2, x),
    //                 (1/x - 3/x**3)*cos(x) - 3/x**2*sin(x))
    for x in x {
        let expected = ((1.0 - 3.0 / (x * x)) * x.cos() - 3.0 / x * x.sin()) / x;
        assert!(expected.is_finite());
        xsref::assert_close(xsf::sph_bessel_y(2, x), expected, 1e-7, x);
    }

    // Arb, past the AMOS argument limit, with subnormal imaginary parts
    let c = num_complex::c64;
    let z = c(1e17, 1e-300);
    let expected = [
        c(-8.855_573_282_976_306e-18, 4.645_3e-318),
        c(4.645_301_048_353_727e-18, 8.855_573e-318),
    ];
    let y = [xsf::sph_bessel_y(2, z), xsf::sph_bessel_y_prime(2, z)];
    xsref::assert_close(y, expected, 1e-14, z);
    // The subnormal parts, to an ulp
    xsref::assert_close_atol(y.map(|y| y.im), expected.map(|y| y.im), 0.0, f64::from_bits(1), z);
    // The exact zero parts on the imaginary axis
    let (z, inf) = (c(0.0, 2.0_f64.powi(52)), f64::INFINITY);
    let y = [xsf::sph_bessel_y(0, z), xsf::sph_bessel_y_prime(0, z)];
    assert_eq!(y, [c(0.0, inf), c(inf, 0.0)]);
}

#[test]
fn test_sph_bessel_y_tiny_x() {
    // y_n(x) ~ -(2n - 1)!! / x^(n + 1) (DLMF 10.52.2) overflows, also for x < 1 / f64::MAX
    for x in [5e-324, 1e-310] {
        xsref::assert_close(xsf::sph_bessel_y(2, x), f64::NEG_INFINITY, 0.0, (2, x));
        xsref::assert_close(xsf::sph_bessel_y(2, -x), f64::INFINITY, 0.0, (2, -x));
        xsref::assert_close(xsf::sph_bessel_y_prime(2, x), f64::INFINITY, 0.0, (2, x));
        // returns right away instead of running the recurrence n times
        xsref::assert_close(xsf::sph_bessel_y(i64::MAX, x), f64::NEG_INFINITY, 0.0, (i64::MAX, x));
    }
}

/// From `scipy.special.tests.test_spherical_bessel.TestSphericalIn.test_spherical_in_exact`
#[test]
fn test_sph_bessel_i_exact() {
    // x = np.array([0.12, 1.23, 12.34, 123.45])
    let x: [f64; 4] = [0.12, 1.23, 12.34, 123.45];
    // assert_allclose(spherical_in(2, x),
    //                 (1/x + 3/x**3)*sinh(x) - 3/x**2*cosh(x))
    for x in x {
        let expected = ((1.0 + 3.0 / (x * x)) * x.sinh() - 3.0 / x * x.cosh()) / x;
        assert!(expected.is_finite());
        xsref::assert_close(xsf::sph_bessel_i(2, x), expected, 1e-7, x);
    }

    // Arb, small x (#4248)
    xsref::assert_cases(
        |(n, x)| xsf::sph_bessel_i(n, x),
        1e-15,
        &[
            ((1, 9.32e-8), 3.106_666_666_666_669_3e-8),
            ((2, 3.13e-8), 6.531_266_666_666_667e-17),
            ((10, 5.99e-8), 4.325_011_850_818_703_4e-83),
            ((40, 6.76e-7), 2.440_619_017_477_384e-308),
        ],
    );

    // Arb, near x = n
    let i = xsf::sph_bessel_i(1273, 1300.0);
    xsref::assert_close(i, 2.538_725_097_693_781_4e307, 1e-13, 1300.0);
    assert_eq!(xsf::sph_bessel_i(2001, -2001.0), f64::NEG_INFINITY);

    // At huge orders cancellation in the leading Debye term can suggest spurious overflow:
    // the term is about -170 at 60 digits, but +980 in f64.
    let i = xsf::sph_bessel_i(7_521_876_959_479_731_200, 4_985_074_456_049_422_336.0_f64);
    assert!(i.is_finite());
}

/// From `scipy.special.tests.test_spherical_bessel.TestSphericalKn.test_spherical_kn_exact`
#[test]
fn test_sph_bessel_k_exact() {
    // x = np.array([0.12, 1.23, 12.34, 123.45])
    let x: [f64; 4] = [0.12, 1.23, 12.34, 123.45];
    // assert_allclose(spherical_kn(2, x),
    //                 pi/2*exp(-x)*(1/x + 3/x**2 + 3/x**3))
    for x in x {
        let expected = FRAC_PI_2 * (-x).exp() * (1.0 + 3.0 / x + 3.0 / (x * x)) / x;
        assert!(expected.is_finite());
        xsref::assert_close(xsf::sph_bessel_k(2, x), expected, 1e-7, x);
    }

    // Arb, past the AMOS argument limit
    let (c, inf) = (num_complex::c64, f64::INFINITY);
    xsref::assert_cases(
        |(n, z)| [xsf::sph_bessel_k(n, z), xsf::sph_bessel_k_prime(n, z)],
        1e-14,
        &[
            ((2, c(-1e300, 1.0)), [c(-inf, inf), c(inf, -inf)]),
            (
                (0, c(0.0, 2.0_f64.powi(52))),
                [
                    c(-3.049_154_990_235_055_7e-16, 1.693_481_769_882_878_6e-16),
                    c(3.049_154_990_235_055_3e-16, -1.693_481_769_882_879_3e-16),
                ],
            ),
        ],
    );
    // Arb: `k_1'(750 - 1e17 i) = -1.3876e-343 + 2.6453e-343 i` underflows
    let z = c(750.0, -1e17);
    xsref::assert_close(xsf::sph_bessel_k_prime(1, z), c(-0.0, 0.0), 0.0, z);
}

/// From `scipy.special.tests.test_spherical_bessel.TestSphericalOld.test_sph_jn`
#[test]
fn test_sph_bessel_jn_prime() {
    // s1 = np.empty((2,3))
    let mut s1 = [[0.0_f64; 3]; 2];
    // x = 0.2
    let x = 0.2_f64;

    // s1[0][0] = spherical_jn(0, x)
    s1[0][0] = xsf::sph_bessel_j(0, x);
    // s1[0][1] = spherical_jn(1, x)
    s1[0][1] = xsf::sph_bessel_j(1, x);
    // s1[0][2] = spherical_jn(2, x)
    s1[0][2] = xsf::sph_bessel_j(2, x);
    // s1[1][0] = spherical_jn(0, x, derivative=True)
    s1[1][0] = xsf::sph_bessel_j_prime(0, x);
    // s1[1][1] = spherical_jn(1, x, derivative=True)
    s1[1][1] = xsf::sph_bessel_j_prime(1, x);
    // s1[1][2] = spherical_jn(2, x, derivative=True)
    s1[1][2] = xsf::sph_bessel_j_prime(2, x);

    // s10 = -s1[0][1]
    let s10 = -s1[0][1];
    // s11 = s1[0][0]-2.0/0.2*s1[0][1]
    let s11 = s1[0][0] - 2.0 / 0.2 * s1[0][1];
    // s12 = s1[0][1]-3.0/0.2*s1[0][2]
    let s12 = s1[0][1] - 3.0 / 0.2 * s1[0][2];
    // assert_allclose(s1[0], [0.99334665397530607731,
    //                         0.066400380670322230863,
    //                         0.0026590560795273856680],
    //                 atol=1.5e-12, rtol=0)
    let expected = [0.993_346_653_975_306_1, 0.066_400_380_670_322_24, 0.002_659_056_079_527_385_5];
    xsref::assert_close_atol(s1[0], expected, 0.0, 1.5e-12, (x, [0, 1, 2]));
    // assert_allclose(s1[1], [s10, s11, s12], atol=1.5e-12, rtol=0)
    xsref::assert_close_atol(s1[1], [s10, s11, s12], 0.0, 1.5e-12, (x, [0, 1, 2]));
}

/// From `scipy.special.tests.test_spherical_bessel.TestSphericalOld.test_sph_yn`
#[test]
fn test_sph_bessel_yn_prime() {
    // sy1 = spherical_yn(2, 0.2)
    let sy1 = xsf::sph_bessel_y(2, 0.2);
    // sy2 = spherical_yn(0, 0.2)
    let sy2 = xsf::sph_bessel_y(0, 0.2);

    // # previous values in the system
    // assert_allclose(sy1, -377.52483, atol=1.5e-5, rtol=0)
    xsref::assert_close_atol(sy1, -377.52483, 0.0, 1.5e-5, (2, 0.2));
    // assert_allclose(sy2, -4.9003329, atol=1.5e-5, rtol=0)
    xsref::assert_close_atol(sy2, -4.900_332_9, 0.0, 1.5e-5, (0, 0.2));

    // sphpy = (spherical_yn(0, 0.2) - 2*spherical_yn(2, 0.2))/3
    let sphpy = (sy2 - 2.0 * sy1) / 3.0;
    // sy3 = spherical_yn(1, 0.2, derivative=True)
    let sy3 = xsf::sph_bessel_y_prime(1, 0.2);

    // # compare correct derivative val. (correct =-system val).
    // assert_allclose(sy3, sphpy, atol=1.5e-4, rtol=0)
    xsref::assert_close_atol(sy3, sphpy, 0.0, 1.5e-4, (1, 0.2));
}

/// From `scipy.special.tests.test_spherical_bessel.TestSphericalOld.test_sph_in`
#[test]
fn test_sph_bessel_in_prime() {
    // i1n = np.empty((2,2))
    let mut i1n = [[0.0_f64; 2]; 2];
    // x = 0.2
    let x = 0.2_f64;

    // i1n[0][0] = spherical_in(0, x)
    i1n[0][0] = xsf::sph_bessel_i(0, x);
    // i1n[0][1] = spherical_in(1, x)
    i1n[0][1] = xsf::sph_bessel_i(1, x);
    // i1n[1][0] = spherical_in(0, x, derivative=True)
    i1n[1][0] = xsf::sph_bessel_i_prime(0, x);
    // i1n[1][1] = spherical_in(1, x, derivative=True)
    i1n[1][1] = xsf::sph_bessel_i_prime(1, x);

    // inp0 = (i1n[0][1])
    let inp0 = i1n[0][1];
    // inp1 = (i1n[0][0] - 2.0/0.2 * i1n[0][1])
    let inp1 = i1n[0][0] - 2.0 / 0.2 * i1n[0][1];
    // assert_allclose(i1n[0], np.array([1.0066800127054699381,
    //                                   0.066933714568029540839]),
    //                 atol=1.5e-12, rtol=0.0)
    let expected = [1.006_680_012_705_47, 0.066_933_714_568_029_54];
    xsref::assert_close_atol(i1n[0], expected, 0.0, 1.5e-12, (x, [0, 1]));
    // assert_allclose(i1n[1], [inp0, inp1], atol=1.5e-12, rtol=0)
    xsref::assert_close_atol(i1n[1], [inp0, inp1], 0.0, 1.5e-12, (x, [0, 1]));

    // Arb, near x = n, and where i_n(x) overflows but i_n'(x) does not
    xsref::assert_cases(
        |(n, x)| xsf::sph_bessel_i_prime(n, x),
        1e-13,
        &[((1254, 1285.0), 3.861_787_908_442_586e305), ((3, 717.06), 1.796_297_273_648_350_3e308)],
    );
}

/// From `scipy.special.tests.test_spherical_bessel.TestSphericalOld.test_sph_kn`
#[test]
fn test_sph_bessel_kn_prime() {
    // kn = np.empty((2,3))
    let mut kn = [[0.0_f64; 3]; 2];
    // x = 0.2
    let x = 0.2_f64;

    // kn[0][0] = spherical_kn(0, x)
    kn[0][0] = xsf::sph_bessel_k(0, x);
    // kn[0][1] = spherical_kn(1, x)
    kn[0][1] = xsf::sph_bessel_k(1, x);
    // kn[0][2] = spherical_kn(2, x)
    kn[0][2] = xsf::sph_bessel_k(2, x);
    // kn[1][0] = spherical_kn(0, x, derivative=True)
    kn[1][0] = xsf::sph_bessel_k_prime(0, x);
    // kn[1][1] = spherical_kn(1, x, derivative=True)
    kn[1][1] = xsf::sph_bessel_k_prime(1, x);
    // kn[1][2] = spherical_kn(2, x, derivative=True)
    kn[1][2] = xsf::sph_bessel_k_prime(2, x);

    // kn0 = -kn[0][1]
    let kn0 = -kn[0][1];
    // kn1 = -kn[0][0]-2.0/0.2*kn[0][1]
    let kn1 = -kn[0][0] - 2.0 / 0.2 * kn[0][1];
    // kn2 = -kn[0][1]-3.0/0.2*kn[0][2]
    let kn2 = -kn[0][1] - 3.0 / 0.2 * kn[0][2];
    // assert_allclose(kn[0], [6.4302962978445670140,
    //                         38.581777787067402086,
    //                         585.15696310385559829],
    //                 atol=1.5e-12, rtol=0)
    let expected = [6.430_296_297_844_567, 38.581_777_787_067_4, 585.156_963_103_855_6];
    xsref::assert_close_atol(kn[0], expected, 0.0, 1.5e-12, (x, [0, 1, 2]));
    // assert_allclose(kn[1], [kn0, kn1, kn2], atol=1.5e-9, rtol=0)
    xsref::assert_close_atol(kn[1], [kn0, kn1, kn2], 0.0, 1.5e-9, (x, [0, 1, 2]));
}

#[test]
fn test_sph_bessel_prime_n_max() {
    let n = i64::MAX;
    // y_n(1) overflows to -inf for huge n (DLMF 10.19.2); n is odd, so y_n'(-x) = -y_n'(x)
    xsref::assert_close(xsf::sph_bessel_y_prime(n, 1.0), f64::INFINITY, 0.0, (n, 1.0));
    xsref::assert_close(xsf::sph_bessel_y_prime(n, -1.0), f64::NEG_INFINITY, 0.0, (n, -1.0));
    // k_n'(x) < 0 for x > 0, so k_n'(inf) = -0, as for small n
    let k_prime = xsf::sph_bessel_k_prime(n, f64::INFINITY);
    assert_eq!(k_prime.to_bits(), (-0.0_f64).to_bits());
}

#[test]
fn test_sph_bessel_prime_n_min() {
    // `n - 1` overflowed (and panicked in debug builds), and `1 - n` past the AMOS argument limit
    let n = i64::MIN;
    let (c, nan) = (num_complex::c64, f64::NAN);
    for (n, z) in [(n, c(1.0, 1.0)), (n, c(1e17, 1.0)), (-1, c(1.0, 1.0))] {
        let derivatives = [
            xsf::sph_bessel_j_prime(n, z),
            xsf::sph_bessel_y_prime(n, z),
            xsf::sph_bessel_i_prime(n, z),
            xsf::sph_bessel_k_prime(n, z),
        ];
        xsref::assert_close(derivatives, [c(nan, nan); 4], 0.0, (n, z));
    }
    let derivatives = [
        xsf::sph_bessel_j_prime(n, 1.0),
        xsf::sph_bessel_y_prime(n, 1.0),
        xsf::sph_bessel_i_prime(n, 1.0),
        xsf::sph_bessel_k_prime(n, 1.0),
    ];
    xsref::assert_close(derivatives, [nan; 4], 0.0, (n, 1.0));
}

#[test]
fn test_sph_bessel_near_overflow() {
    // Arb
    type F = fn(i64, Complex64) -> Complex64;
    xsref::assert_cases(
        |(f, n, x): (fn(i64, f64) -> f64, i64, f64)| f(n, x),
        1e-12,
        &[
            ((xsf::sph_bessel_y as fn(i64, f64) -> f64, 165, 1.644), -1.616_958_186_001_976e308),
            (
                (xsf::sph_bessel_y_prime as fn(i64, f64) -> f64, 281, 16.58),
                1.596_354_732_289_646e308,
            ),
            ((xsf::sph_bessel_k as fn(i64, f64) -> f64, 241, 9.273), 1.548_141_865_619_793e308),
            ((xsf::sph_bessel_k as fn(i64, f64) -> f64, 997, 347.8), 8.861_608_978_777_132e307),
            ((xsf::sph_bessel_k as fn(i64, f64) -> f64, 997, -347.8), 8.861_608_978_777_132e307),
            (
                (xsf::sph_bessel_k_prime as fn(i64, f64) -> f64, 174, 2.226),
                -1.229_204_243_430_657_6e308,
            ),
            (
                (xsf::sph_bessel_k_prime as fn(i64, f64) -> f64, 997, 348.0),
                -1.465_958_903_592_759e308,
            ),
            (
                (xsf::sph_bessel_k_prime as fn(i64, f64) -> f64, 997, -348.0),
                1.465_958_903_592_759e308,
            ),
        ],
    );
    // The true value overflows, as does k_(n-1).
    assert!(!xsf::sph_bessel_k_prime(123, -726.39).is_finite());
    xsref::assert_cases(
        |(f, n, z): (F, i64, Complex64)| {
            let w = f(n, z);
            [w.re, w.im]
        },
        1e-12,
        &[
            (
                (xsf::sph_bessel_j as F, 28, c64(-56.8, -717.55)),
                [1.641_095_077_568_681_3e308, -3.616_306_842_100_856e307],
            ),
            (
                (xsf::sph_bessel_j_prime as F, 13, c64(20.4, 716.0)),
                [2.499_448_422_349_612e306, -5.528_002_394_619_951e307],
            ),
            ((xsf::sph_bessel_k as F, 997, c64(347.8, 0.0)), [8.861_608_978_777_132e307, 0.0]),
        ],
    );
}
