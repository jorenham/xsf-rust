use num_complex::{Complex64, c64};

xsref::tests! {
    test_fresnel_f64: "fresnel", "d-d_d", |x| xsf::fresnel(x[0]);
}

#[test]
fn test_fresnel_f64_huge() {
    // x * x overflows; S(x) and C(x) round to +-1/2 (mpmath)
    for x in [2.0_f64.powi(512), 1e155, -1e200, f64::MAX] {
        let half = 0.5_f64.copysign(x);
        assert_eq!(xsf::fresnel(x), (half, half));
    }
}

#[test]
fn test_fresnel_c64() {
    xsref::test("fresnel", "cd-cd_cd", |x| xsf::fresnel(c64(x[0], x[1])));
    // [S.re, S.im, C.re, C.im] from Arb
    let inf = f64::INFINITY;
    let s1 = 1.774_971_695_783_961_5e306;
    let s2 = -8.031_298_411_169_519e306;
    let s3 = -6.787_861_811_478_059e307;
    for (z, expected) in [
        (c64(100.0, 2.27), [s1, s2, s2, -s1]),
        (c64(1000.0, 0.2292), [-inf, s3, s3, inf]),
        (c64(1.0, 237.0), [-inf, inf, inf, inf]),
        (c64(1e120, 1e-117), [-inf, -inf, -inf, inf]),
    ] {
        let (s, c) = xsf::fresnel(z);
        for (a, e) in [s.re, s.im, c.re, c.im].into_iter().zip(expected) {
            let close = e.is_finite() && xsref::extended_relative_error(a, e) <= 1e-13;
            assert!(close || a.to_bits() == e.to_bits(), "{z}: {a:e} vs {e:e}");
        }
    }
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
    let (fp, _) = xsf::modified_fresnel_plus(-1.0);
    let (fm, _) = xsf::modified_fresnel_minus(-1.0);
    xsref::np_assert_allclose!(&[fp.im], &[0.936_925_370_381_131_2], rtol = 1e-15);
    xsref::np_assert_allclose!(&[fm.im], &[-0.936_925_370_381_131_2], rtol = 1e-15);
}

#[test]
fn test_modified_fresnel_k_large_x() {
    // K+(x) = erfcx(e^(-i pi/4) x) / 2 (Arb), and K-(x) its conjugate
    let xs = [1e2, 1e3, 1e4, 1e200, f64::MAX];
    let k = [
        c64(1.994_811_122_613_189_5e-3, 1.994_611_651_480_469e-3),
        c64(1.994_712_399_361_368_2e-4, 1.994_710_404_649_966_4e-4),
        c64(1.994_711_411_980_720_2e-5, 1.994_711_392_033_606_3e-5),
        c64(1.994_711_402_007_163_6e-201, 1.994_711_402_007_163_6e-201),
        c64(1.109_595_048_968_1e-309, 1.109_595_048_968_1e-309),
    ];
    let kp = xs.map(|x| xsf::modified_fresnel_plus(x).1);
    let km = xs.map(|x| xsf::modified_fresnel_minus(x).1);
    xsref::np_assert_allclose!(&kp, &k, rtol = 1e-15);
    xsref::np_assert_allclose!(&km, &k.map(|k| k.conj()), rtol = 1e-15);
}

#[test]
fn test_fresnel_zeros_large() {
    // The deflation product prod(z - zo[i]) overflowed, so zeros 332 and up were NaN.
    let (szo, czo) = xsf::fresnel_zeros(1000);
    for (n, s, c) in [
        (
            332,
            c64(36.441_750_007_295_24, 0.041_405_977_801_770_87),
            c64(36.428_026_905_677_456, 0.041_418_284_525_964_73),
        ),
        (
            400,
            c64(40.000_012_423_593_72, 0.038_464_128_942_121_15),
            c64(39.987_510_479_614_684, 0.038_473_665_945_137_306),
        ),
        (
            1000,
            c64(63.245_557_091_972_1, 0.026_632_855_870_228_636),
            c64(63.237_650_904_897_71, 0.026_635_556_296_725_618),
        ),
    ] {
        xsref::np_assert_allclose!(&[szo[n - 1]], &[s], rtol = 1e-15);
        xsref::np_assert_allclose!(&[czo[n - 1]], &[c], rtol = 1e-15);
    }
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
    xsref::np_assert_allclose!(
        &szo,
        &[
            c64(2.0093, 0.2885),
            c64(2.8335, 0.2443),
            c64(3.4675, 0.2185),
            c64(4.0026, 0.2009),
            c64(4.4742, 0.1877),
        ],
        atol = 1.5e-3
    );
    xsref::np_assert_allclose!(
        &czo,
        &[
            c64(1.7437, 0.3057),
            c64(2.6515, 0.2529),
            c64(3.3204, 0.2240),
            c64(3.8757, 0.2047),
            c64(4.3611, 0.1907),
        ],
        atol = 1.5e-3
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
