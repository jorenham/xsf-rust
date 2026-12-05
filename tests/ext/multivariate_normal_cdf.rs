use xsf::multivariate_normal_cdf;

#[test]
fn test_multivariate_normal_cdf_specialized() {
    let inf = f64::INFINITY;
    assert_eq!(multivariate_normal_cdf(&[-inf], &[2.0], &[4.0]), xsf::ndtr(1.0));
    let p = multivariate_normal_cdf(&[-1e-20], &[1e-20], &[1.0]);
    assert!((p - 7.978_845_608_028_654e-21).abs() < 2e-36);
    let adjacent = f64::from_bits(2.0_f64.to_bits() + 1);
    let p = multivariate_normal_cdf(&[2.0], &[adjacent], &[4.0]);
    assert!((p - 5.372_829_392_927_677e-17).abs() < 2e-32);

    let cov2 = [4.0, 1.0, 1.0, 1.0];
    assert_eq!(
        multivariate_normal_cdf(&[0.0, -inf], &[inf, 1.0], &cov2),
        xsf::bivariate_normal_cdf(0.0, 1.0, -0.5)
    );
    let cov3 = [1.0, 0.5, 0.5, 0.5, 1.0, 0.5, 0.5, 0.5, 1.0];
    assert_eq!(
        multivariate_normal_cdf(&[-inf; 3], &[0.0, 1.0, inf], &cov3),
        xsf::bivariate_normal_cdf(0.0, 1.0, 0.5)
    );
    let expected = xsf::trivariate_normal_cdf(-0.75, 0.0, 0.75, 0.5, 0.5, 0.5, 1e-14);
    assert_eq!(multivariate_normal_cdf(&[-inf; 3], &[-0.75, 0.0, 0.75], &cov3), expected);

    // Arb: integrate the conditional probability given the common normal factor.
    let cov3 = [1.0, 0.75, 0.75, 0.75, 1.0, 0.75, 0.75, 0.75, 1.0];
    let p = multivariate_normal_cdf(&[-1.25; 3], &[-0.75, 0.0, 0.75], &cov3);
    assert!((p - 0.062_483_776_591_222_68).abs() < 1e-13);
}

#[test]
fn test_multivariate_normal_cdf_qmc() {
    let inf = f64::INFINITY;
    let mut cov = [0.5; 25];
    for i in 0..5 {
        cov[i * 6] = 1.0;
    }
    let p = multivariate_normal_cdf(&[-inf; 5], &[0.0; 5], &cov);
    assert_eq!(multivariate_normal_cdf(&[-inf; 5], &[0.0; 5], &cov), p);
    // Conditioning on the common factor gives integral_0^1 u^5 du.
    assert!((p - 1.0 / 6.0).abs() < 1e-5, "p={p}");

    let mut cov = [0.0; 34 * 34];
    for i in 0..34 {
        cov[i * 35] = 1.0;
    }
    cov[1] = 0.5;
    cov[34] = 0.5;
    // One correlated pair with orthant probability 1/3 and 32 independent coordinates.
    let expected = 0.5_f64.powi(32) / 3.0;
    let p = multivariate_normal_cdf(&[-inf; 34], &[0.0; 34], &cov);
    xsref::np_assert_allclose!([p], [expected], rtol = 1e-3);

    let mut diagonal = [0.0; 25];
    for i in 0..5 {
        diagonal[i * 6] = 1.0;
    }
    assert_eq!(multivariate_normal_cdf(&[-inf; 5], &[0.0; 5], &diagonal), 0.5_f64.powi(5));
}

#[test]
fn test_multivariate_normal_cdf_domain() {
    let inf = f64::INFINITY;
    let valid = [1.0, 0.5, 0.5, 1.0];
    assert_eq!(multivariate_normal_cdf(&[-inf; 2], &[inf; 2], &valid), 1.0);
    assert_eq!(multivariate_normal_cdf(&[-inf; 2], &[-inf, 0.0], &valid), 0.0);
    assert_eq!(multivariate_normal_cdf(&[-inf, 2.0], &[inf, 2.0], &valid), 0.0);
    for p in [
        multivariate_normal_cdf(&[], &[], &[]),
        multivariate_normal_cdf(&[-inf], &[inf; 2], &valid),
        multivariate_normal_cdf(&[-inf; 2], &[inf; 2], &valid[..3]),
        multivariate_normal_cdf(&[-inf, f64::NAN], &[inf; 2], &valid),
        multivariate_normal_cdf(&[-inf, 1.0], &[inf, 0.0], &valid),
        multivariate_normal_cdf(&[-inf; 2], &[inf; 2], &[1.0, 0.5, 0.0, 1.0]),
        multivariate_normal_cdf(&[-inf; 2], &[inf; 2], &[1.0; 4]),
        multivariate_normal_cdf(
            &[-inf; 3],
            &[inf; 3],
            &[1.0, -0.75, -0.75, -0.75, 1.0, -0.75, -0.75, -0.75, 1.0],
        ),
    ] {
        assert!(p.is_nan());
    }
}
