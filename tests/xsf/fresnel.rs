use num_complex::{Complex64, c64};

xsref::tests! {
    test_fresnel_f64: "fresnel", "d-d_d", |x| xsf::fresnel(x[0]);
}

#[test]
fn test_fresnel_square_phase() {
    // Arb at the exact f64 inputs.
    xsref::assert_cases(
        xsf::fresnel,
        3e-16,
        &[
            (999.9, (0.499_681_697_551_08, 0.500_005_000_193_053_4)),
            (1e8 + 0.5, (0.499_999_997_059_200_1, 0.500_000_001_218_119_2)),
        ],
    );
}

#[test]
fn test_modified_fresnel_square_phase() {
    // Arb at the exact f64 inputs, including a square that overflows.
    let f = [
        (123.4, c64(0.001_043_124_542_863_883, -0.003_915_289_493_545_616_5)),
        (1e23, c64(-4.719_742_816_973_382e-24, -1.650_462_887_079_915_7e-24)),
        (1e200, c64(1.514_187_146_296_594_4e-201, -4.765_211_148_101_433e-201)),
    ];
    xsref::assert_cases(|x| xsf::modified_fresnel_plus(x).0, 1e-15, &f);
    xsref::assert_cases(|x| xsf::modified_fresnel_minus(x).0.conj(), 1e-15, &f);
}

#[test]
fn test_fresnel_f64_huge() {
    // x * x overflows; S(x) and C(x) round to +-1/2 (mpmath)
    xsref::assert_cases(
        |x: f64| xsf::fresnel(x),
        0.0,
        &[
            (2.0_f64.powi(512), (0.5, 0.5)),
            (1e155, (0.5, 0.5)),
            (-1e200, (-0.5, -0.5)),
            (f64::MAX, (0.5, 0.5)),
        ],
    );
}

#[test]
fn test_fresnel_subnormal() {
    // Arb: S(1.5e-108) ≈ 1.8e-324, which rounds to zero
    assert_eq!(xsf::fresnel(1.5e-108).0, 0.0);
}

/// `fresnel(z)` as `[S.re, S.im, C.re, C.im]`, to check each part on its own
fn fresnel_parts(z: Complex64) -> [f64; 4] {
    let (s, c) = xsf::fresnel(z);
    [s.re, s.im, c.re, c.im]
}

#[test]
fn test_fresnel_c64() {
    xsref::test("fresnel", "cd-cd_cd", |x| xsf::fresnel(c64(x[0], x[1])));
    // [S.re, S.im, C.re, C.im] from Arb
    let inf = f64::INFINITY;
    let s1 = 1.774_971_695_783_961_5e306;
    let s2 = -8.031_298_411_169_519e306;
    let s3 = -6.787_861_811_478_059e307;
    xsref::assert_cases(
        fresnel_parts,
        1e-13,
        &[
            (c64(100.0, 2.27), [s1, s2, s2, -s1]),
            (c64(1000.0, 0.2292), [-inf, s3, s3, inf]),
            (c64(1.0, 237.0), [-inf, inf, inf, inf]),
            (c64(1e120, 1e-117), [-inf, -inf, -inf, inf]),
        ],
    );
    // (S, C) from Arb, at and near the zeros of sin(π z^2 / 2) with 2.5 < |z| < 4.5
    let s4 = 0.420_515_754_246_928_44;
    let c4 = 0.498_426_033_038_177_6;
    xsref::assert_cases(
        xsf::fresnel,
        2e-15,
        &[
            (c64(4.0, 0.0), (c64(s4, 0.0), c64(c4, 0.0))),
            (c64(-4.0, 0.0), (c64(-s4, 0.0), c64(-c4, 0.0))),
            (c64(0.0, 4.0), (c64(0.0, -s4), c64(0.0, c4))),
            (c64(4.0, 1e-9), (c64(s4, -5.235_987_755_982_99e-28), c64(c4, 1e-9))),
            (c64(3.464, 0.0), (c64(0.408_301_388_117_339, 0.0), c64(0.497_485_659_171_829_7, 0.0))),
        ],
    );
    // (S, C) from Arb, on and near the axes for large |z|
    let s5 = 0.499_996_816_901_138_2;
    let s8 = 0.499_999_996_816_901_16;
    let c5 = 0.499_999_999_999_999_9;
    xsref::assert_cases(
        xsf::fresnel,
        2e-15,
        &[
            (c64(1e5, 0.0), (c64(s5, 0.0), c64(c5, 0.0))),
            (c64(-1e8, 0.0), (c64(-s8, 0.0), c64(-0.5, 0.0))),
            (c64(0.0, 1e8), (c64(0.0, -s8), c64(0.0, 0.5))),
            (c64(1e200, 0.0), (c64(0.5, 0.0), c64(0.5, 0.0))),
            (
                c64(1e8, 1e-9),
                (
                    c64(0.499_999_996_658_525_3, -5.391_932_246_092_677e-28),
                    c64(0.5, 1.016_530_705_924_548e-9),
                ),
            ),
        ],
    );
}

xsref::tests! {
    test_modified_fresnel_plus_c64: "modified_fresnel_plus", "d-cd_cd", |x| {
        xsf::modified_fresnel_plus(x[0])
    };
    test_modified_fresnel_minus_c64: "modified_fresnel_minus", "d-cd_cd", |x| {
        xsf::modified_fresnel_minus(x[0])
    };
}

#[test]
fn test_modified_fresnel_negative_x() {
    // `ffk` in xsf computes the imaginary part of F±(x) from its real part if x < 0;
    // the reference values are from mpmath
    let fp = xsf::modified_fresnel_plus(-1.0).0;
    let fm = xsf::modified_fresnel_minus(-1.0).0;
    xsref::assert_close(fp.im, 0.936_925_370_381_131_2, 1e-15, -1.0);
    xsref::assert_close(fm.im, -0.936_925_370_381_131_2, 1e-15, -1.0);
}

#[test]
fn test_modified_fresnel_plus_mid_x() {
    // F+(x) = sqrt(pi)/2 e^(i pi/4) erfc(w) and K+(x) = e^(-i x^2) erfc(w) / 2, w = e^(-i pi/4) x
    // (Arb)
    xsref::assert_cases(
        xsf::modified_fresnel_plus,
        1e-15,
        &[
            (
                2.49,
                (
                    c64(0.031_331_290_327_991_17, 0.195_558_193_136_069_06),
                    c64(0.084_766_320_784_133_94, 0.072_802_931_648_210_42),
                ),
            ),
            (
                3.0,
                (
                    c64(-0.076_206_489_072_518_6, -0.146_905_458_236_018_9),
                    c64(0.069_474_878_530_462_93, 0.062_380_421_395_377_48),
                ),
            ),
            (
                5.75,
                (
                    c64(-0.086_747_174_581_326_79, -0.005_271_707_463_485_174),
                    c64(0.035_189_865_537_398_335, 0.034_144_170_632_679_32),
                ),
            ),
        ],
    );
}

#[test]
fn test_modified_fresnel_minus_mid_x() {
    // F-(x) and K-(x) are the conjugates of F+(x) and K+(x) (Arb)
    xsref::assert_cases(
        xsf::modified_fresnel_minus,
        1e-15,
        &[(
            4.0,
            (
                c64(0.032_196_741_159_927_14, 0.120_476_775_990_364_53),
                c64(0.051_263_055_449_277_86, -0.048_189_485_251_092_19),
            ),
        )],
    );
}

#[test]
fn test_modified_fresnel_k_large_x() {
    // K+(x) = erfcx(e^(-i pi/4) x) / 2 (Arb), and K-(x) its conjugate
    let k = [
        (1e2, c64(1.994_811_122_613_189_5e-3, 1.994_611_651_480_469e-3)),
        (1e3, c64(1.994_712_399_361_368_2e-4, 1.994_710_404_649_966_4e-4)),
        (1e4, c64(1.994_711_411_980_720_2e-5, 1.994_711_392_033_606_3e-5)),
        (1e200, c64(1.994_711_402_007_163_6e-201, 1.994_711_402_007_163_6e-201)),
        (f64::MAX, c64(1.109_595_048_968_1e-309, 1.109_595_048_968_1e-309)),
        (f64::INFINITY, c64(0.0, 0.0)),
        (-1e23, c64(-0.330_092_577_415_983_13, -0.943_948_563_394_676_3)),
    ];
    xsref::assert_cases(|x| xsf::modified_fresnel_plus(x).1, 1e-15, &k);
    xsref::assert_cases(|x| xsf::modified_fresnel_minus(x).1.conj(), 1e-15, &k);
}

#[test]
fn test_fresnel_zeros_large() {
    // The deflation product prod(z - zo[i]) overflowed, so zeros 332 and up were NaN.
    let (szo, czo) = xsf::fresnel_zeros(1000);
    xsref::assert_cases(
        |n: usize| szo[n - 1],
        1e-15,
        &[
            (332, c64(36.441_750_007_295_24, 0.041_405_977_801_770_87)),
            (400, c64(40.000_012_423_593_72, 0.038_464_128_942_121_15)),
            (1000, c64(63.245_557_091_972_1, 0.026_632_855_870_228_636)),
        ],
    );
    xsref::assert_cases(
        |n: usize| czo[n - 1],
        1e-15,
        &[
            (332, c64(36.428_026_905_677_456, 0.041_418_284_525_964_73)),
            (400, c64(39.987_510_479_614_684, 0.038_473_665_945_137_306)),
            (1000, c64(63.237_650_904_897_71, 0.026_635_556_296_725_618)),
        ],
    );
}

#[test]
fn test_fresnel_zeros_by_kind() {
    let (szo, czo) = xsf::fresnel_zeros(5);
    assert_eq!(xsf::fresnel_s_zeros(5), szo);
    assert_eq!(xsf::fresnel_c_zeros(5), czo);
    let empty: [Complex64; 0] = [];
    assert_eq!(xsf::fresnel_s_zeros(0), empty);
    assert_eq!(xsf::fresnel_c_zeros(0), empty);
}

/// Ported from `scipy.special.tests.test_basic.TestFresnel.test_fresnel_zeros`
#[test]
fn test_fresnel_zeros() {
    // szo, czo = special.fresnel_zeros(5)
    let (szo, czo) = xsf::fresnel_zeros(5);
    let szo: [_; 5] = szo.try_into().unwrap();
    let czo: [_; 5] = czo.try_into().unwrap();
    xsref::assert_close_atol(
        szo,
        [
            c64(2.0093, 0.2885),
            c64(2.8335, 0.2443),
            c64(3.4675, 0.2185),
            c64(4.0026, 0.2009),
            c64(4.4742, 0.1877),
        ],
        0.0,
        1.5e-3,
        ("S", 5),
    );
    xsref::assert_close_atol(
        czo,
        [
            c64(1.7437, 0.3057),
            c64(2.6515, 0.2529),
            c64(3.3204, 0.2240),
            c64(3.8757, 0.2047),
            c64(4.3611, 0.1907),
        ],
        0.0,
        1.5e-3,
        ("C", 5),
    );

    // vals1 = special.fresnel(szo)[0]
    let vals1 = szo.iter().map(|&z| xsf::fresnel(z).0);
    // vals2 = special.fresnel(czo)[1]
    let vals2 = czo.iter().map(|&z| xsf::fresnel(z).1);
    // assert_allclose(vals1, 0, atol=1.5e-14, rtol=0)
    for val1 in vals1 {
        assert!(val1.norm() < 1.5e-14);
    }
    // assert_allclose(vals2, 0, atol=1.5e-14, rtol=0)
    for val2 in vals2 {
        assert!(val2.norm() < 1.5e-14);
    }
}
