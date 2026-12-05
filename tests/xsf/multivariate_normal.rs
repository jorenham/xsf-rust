use core::f64::consts::PI;

#[test]
fn test_bivariate_normal_cdf() {
    // mpmath: the integral of npdf(x) * ncdf((k - r*x) / sqrt(1 - r^2)) over x <= h
    let hkr = [
        (1.0, 2.0, 0.2),
        (-0.5, 0.3, -0.6),
        (2.0, -1.0, 0.8),
        (0.4, 0.7, -0.95),
        (-1.5, -2.0, 0.99),
        (3.0, 3.0, -0.999),
    ];
    let expected = [
        0.825_336_189_341_017_8,
        0.101_592_099_747_496_54,
        0.158_655_206_571_701_87,
        0.413_466_121_994_546_5,
        0.022_749_515_662_487_264,
        0.997_300_203_936_739_8,
    ];
    let actual = hkr.map(|(h, k, r)| xsf::bivariate_normal_cdf(h, k, r));
    xsref::np_assert_allclose!(actual, expected, rtol = 1e-14);

    // tails, with the same mpmath reference
    let hkr = [
        (-9.7, -5.1, -0.91),
        (-7.1, -9.9, -0.85),
        (-2.0, -3.0, -0.5),
        (-9.7, -8.9, 0.29),
        (-2.74e-7, -2.74e-7, -0.999_999_999_999_999_9),
        (-9.96, -1.37, 0.277),
        (-9.5, -5.7, 0.92),
        (-2.3, -9.6, 0.87),
        (-9.9, -3.0, 0.83),
        (-35.0, -14.0, 0.78),
    ];
    let expected = [
        2.024_467_204_119_687e-270,
        2.122_919_138_611_580_3e-214,
        2.070_170_677_124_85e-8,
        1.891_416_212_000_242_4e-32,
        3.650_845_087_604_527e-306,
        1.060_108_852_508_866_8e-23,
        1.049_451_507_536_259_1e-21,
        3.997_221_205_726_240_6e-22,
        2.081_375_219_493_206e-23,
        1.124_910_706_472_406_2e-268,
    ];
    let actual = hkr.map(|(h, k, r)| xsf::bivariate_normal_cdf(h, k, r));
    xsref::np_assert_allclose!(actual, expected, rtol = 1e-13);

    // `phid(-38)` underflows to 0, but `P` doesn't (mpmath: 2.0e-316)
    for (h, k) in [(-38.0, -34.0), (-34.0, -38.0)] {
        assert!(xsf::bivariate_normal_cdf(h, k, 0.9) > 0.0);
    }

    // orthant probability
    for r in [-1.0, -0.8, -0.5, 0.0, 0.5, 0.95, 1.0] {
        let p = xsf::bivariate_normal_cdf(0.0, 0.0, r);
        xsref::np_assert_allclose!([p], [0.25 + r.asin() / (2.0 * PI)], atol = 1e-15);
    }

    let inf = f64::INFINITY;
    assert_eq!(xsf::bivariate_normal_cdf(-inf, 0.0, 0.5), 0.0);
    assert_eq!(xsf::bivariate_normal_cdf(inf, inf, 0.5), 1.0);
    assert_eq!(xsf::bivariate_normal_cdf(inf, 1.0, 0.5), xsf::ndtr(1.0));
    assert!(xsf::bivariate_normal_cdf(f64::NAN, 0.0, 0.5).is_nan());
    assert!(xsf::bivariate_normal_cdf(1.0, -1.0, f64::NAN).is_nan());
    assert!(xsf::bivariate_normal_cdf(f64::NAN, -41.0, 0.5).is_nan());
    // huge |dh| and |dk| (were NaN)
    assert_eq!(xsf::bivariate_normal_cdf(1e70, 38.0, 0.97), 1.0);
    assert_eq!(xsf::bivariate_normal_cdf(-1e200, -1e200, 0.5), 0.0);
}

#[test]
fn test_trivariate_normal_cdf() {
    // P(X < 0, Y < 0, Z < 0) = 1 / 4 for the equicorrelation matrix with rho = 1/2
    let p = xsf::trivariate_normal_cdf(0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1e-7);
    xsref::np_assert_allclose!([p], [0.25], atol = 1e-15);

    // mpmath: the integral of npdf(x) * bivariate_normal_cdf(...) over x <= h1
    let args = [
        [0.5, -0.3, 1.2, 0.3, -0.2, 0.5],
        [-1.0, 0.0, 1.0, 0.9, 0.8, 0.7],
        [1.0, 2.0, -0.5, -0.4, 0.6, -0.1],
    ];
    let expected = [0.292_929_637_622_110_7, 0.157_894_486_614_603_12, 0.292_319_806_202_785_64];
    let actual = args.map(|[h1, h2, h3, r12, r13, r23]| {
        xsf::trivariate_normal_cdf(h1, h2, h3, r12, r13, r23, 1e-14)
    });
    xsref::np_assert_allclose!(actual, expected, rtol = 1e-14);
    // permuting the variables describes the same event
    let [h1, h2, h3, r12, r13, r23] = args[0];
    let p = xsf::trivariate_normal_cdf(h3, h1, h2, r13, r23, r12, 1e-14);
    xsref::np_assert_allclose!([p], [expected[0]], rtol = 1e-14);

    // independent variables
    let p = xsf::trivariate_normal_cdf(1.0, -0.5, 0.25, 0.0, 0.0, 0.0, 1e-7);
    let p_ref = xsf::ndtr(1.0) * xsf::ndtr(-0.5) * xsf::ndtr(0.25);
    xsref::np_assert_allclose!([p], [p_ref], rtol = 1e-15);

    let inf = f64::INFINITY;
    assert_eq!(xsf::trivariate_normal_cdf(-inf, 0.0, 0.0, 0.2, -0.3, 0.4, 1e-7), 0.0);
    assert_eq!(xsf::trivariate_normal_cdf(inf, inf, inf, 0.2, -0.3, 0.4, 1e-7), 1.0);
    assert_eq!(
        xsf::trivariate_normal_cdf(1.0, inf, 2.0, 0.2, -0.3, 0.4, 1e-7),
        xsf::bivariate_normal_cdf(1.0, 2.0, -0.3)
    );
    // invalid correlations
    assert!(xsf::trivariate_normal_cdf(0.0, 0.0, 0.0, 1.1, 0.0, 0.0, 1e-7).is_nan());
    assert!(xsf::trivariate_normal_cdf(0.0, 0.0, 0.0, 0.9, 0.9, -0.9, 1e-7).is_nan());
    assert!(xsf::trivariate_normal_cdf(f64::NAN, 0.0, 0.0, 0.0, 0.0, 0.0, 1e-7).is_nan());
}

#[test]
fn test_multivariate_normal_cdf_specialized() {
    let inf = f64::INFINITY;
    let cdf =
        |lo: &[f64], hi: &[f64], cov: &[f64]| xsf::multivariate_normal_cdf(lo, hi, cov, 1e-8, 1024);
    assert_eq!(cdf(&[-inf], &[2.0], &[4.0]), (xsf::ndtr(1.0), 0.0));
    let (p, error) = cdf(&[-1e-20], &[1e-20], &[1.0]);
    assert!((p - 7.978_845_608_028_654e-21).abs() < 2e-36);
    assert_eq!(error, 0.0);
    let adjacent = f64::from_bits(2.0_f64.to_bits() + 1);
    let (p, error) = cdf(&[2.0], &[adjacent], &[4.0]);
    assert!((p - 5.372_829_392_927_677e-17).abs() < 2e-32);
    assert_eq!(error, 0.0);

    let cov2 = [4.0, 1.0, 1.0, 1.0];
    assert_eq!(
        cdf(&[0.0, -inf], &[inf, 1.0], &cov2),
        (xsf::bivariate_normal_cdf(0.0, 1.0, -0.5), 0.0)
    );
    let cov3 = [1.0, 0.5, 0.5, 0.5, 1.0, 0.5, 0.5, 0.5, 1.0];
    assert_eq!(
        cdf(&[-inf; 3], &[0.0, 1.0, inf], &cov3),
        (xsf::bivariate_normal_cdf(0.0, 1.0, 0.5), 0.0)
    );
    let expected = xsf::trivariate_normal_cdf(-0.75, 0.0, 0.75, 0.5, 0.5, 0.5, 1e-14);
    assert_eq!(cdf(&[-inf; 3], &[-0.75, 0.0, 0.75], &cov3), (expected, 0.0));

    // Arb: integrate the conditional probability given the common normal factor.
    let cov3 = [1.0, 0.75, 0.75, 0.75, 1.0, 0.75, 0.75, 0.75, 1.0];
    let (p, error) = cdf(&[-1.25; 3], &[-0.75, 0.0, 0.75], &cov3);
    assert!((p - 0.062_483_776_591_222_68).abs() < 1e-13);
    assert_eq!(error, 0.0);
}

#[test]
fn test_multivariate_normal_cdf_qmc() {
    let inf = f64::INFINITY;
    let mut cov = [0.5; 25];
    for i in 0..5 {
        cov[i * 6] = 1.0;
    }
    let cdf = |tol, max_points| {
        xsf::multivariate_normal_cdf(&[-inf; 5], &[0.0; 5], &cov, tol, max_points)
    };
    let (p, error) = cdf(1e-6, 65_536);
    assert_eq!(cdf(1e-6, 65_536), (p, error));
    // Conditioning on the common factor gives integral_0^1 u^5 du.
    assert!((p - 1.0 / 6.0).abs() < 1e-5, "p={p}, estimate={error}");
    assert!(cdf(1e-14, 1024).1 > 1e-14);

    let mut cov = [0.5; 34 * 34];
    for i in 0..34 {
        cov[i * 35] = 1.0;
    }
    let (p, error) = xsf::multivariate_normal_cdf(&[-inf; 34], &[0.0; 34], &cov, 1e-4, 4096);
    assert!((p - 1.0 / 35.0).abs() < 0.002, "p={p}, estimate={error}");

    let mut diagonal = [0.0; 25];
    for i in 0..5 {
        diagonal[i * 6] = 1.0;
    }
    assert_eq!(
        xsf::multivariate_normal_cdf(&[-inf; 5], &[0.0; 5], &diagonal, 1e-8, 1024),
        (0.5_f64.powi(5), 0.0)
    );
}

#[test]
fn test_multivariate_normal_cdf_domain() {
    let inf = f64::INFINITY;
    let cdf =
        |lo: &[f64], hi: &[f64], cov: &[f64]| xsf::multivariate_normal_cdf(lo, hi, cov, 1e-8, 1024);
    let valid = [1.0, 0.5, 0.5, 1.0];
    assert_eq!(cdf(&[-inf; 2], &[inf; 2], &valid), (1.0, 0.0));
    assert_eq!(cdf(&[-inf; 2], &[-inf, 0.0], &valid), (0.0, 0.0));
    assert_eq!(cdf(&[-inf, 2.0], &[inf, 2.0], &valid), (0.0, 0.0));
    for (p, e) in [
        cdf(&[], &[], &[]),
        cdf(&[-inf], &[inf; 2], &valid),
        cdf(&[-inf; 2], &[inf; 2], &valid[..3]),
        cdf(&[-inf, f64::NAN], &[inf; 2], &valid),
        cdf(&[-inf, 1.0], &[inf, 0.0], &valid),
        cdf(&[-inf; 2], &[inf; 2], &[1.0, 0.5, 0.0, 1.0]),
        cdf(&[-inf; 2], &[inf; 2], &[1.0; 4]),
        cdf(&[-inf; 3], &[inf; 3], &[1.0, -0.75, -0.75, -0.75, 1.0, -0.75, -0.75, -0.75, 1.0]),
        xsf::multivariate_normal_cdf(&[-inf; 2], &[inf; 2], &valid, 0.0, 1024),
        xsf::multivariate_normal_cdf(&[-inf; 2], &[inf; 2], &valid, 1e-8, 7),
    ] {
        assert!(p.is_nan() && e.is_nan());
    }
}
