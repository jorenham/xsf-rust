use std::f64::consts::FRAC_1_PI;

use xsf::{bivariate_normal_cdf, bivariate_t_cdf, stdtr, trivariate_normal_cdf, trivariate_t_cdf};
use xsref::np_assert_allclose;

#[test]
fn multivariate_t_values() {
    np_assert_allclose!([bivariate_t_cdf(0.0, 0.0, 0.5, 2.5)], [1.0 / 3.0], rtol = 2e-15);
    np_assert_allclose!(
        [trivariate_t_cdf(0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 2.5)],
        [0.25],
        rtol = 2e-15
    );

    // Independent Arb integrals, including interchange of the first two coordinates.
    let p = 0.234_485_077_198_292_43;
    np_assert_allclose!(
        [bivariate_t_cdf(-0.625, 1.25, 0.0, 0.5), bivariate_t_cdf(1.25, -0.625, 0.0, 0.5)],
        [p; 2],
        rtol = 2e-15
    );
    np_assert_allclose!(
        [trivariate_t_cdf(-0.75, 1.25, 0.375, 0.0, 0.0, 0.0, 2.5)],
        [0.128_516_442_306_571_93],
        rtol = 2e-15
    );
    let p = 0.021_990_266_123_838_482;
    np_assert_allclose!(
        [
            trivariate_t_cdf(-1.0, -0.75, -0.375, -0.25, -0.375, 0.5, 2.0),
            trivariate_t_cdf(-0.75, -1.0, -0.375, -0.25, 0.5, -0.375, 2.0)
        ],
        [p; 2],
        rtol = 2e-15
    );
}

#[test]
fn multivariate_t_limits() {
    let (h, k, nu, inf) = (0.25, -1.5, 2.75, f64::INFINITY);
    assert_eq!(bivariate_t_cdf(h, k, 0.5, inf), bivariate_normal_cdf(h, k, 0.5));
    assert_eq!(
        trivariate_t_cdf(h, k, 0.0, 0.5, 0.25, 0.0, inf),
        trivariate_normal_cdf(h, k, 0.0, 0.5, 0.25, 0.0, 0.0)
    );
    assert_eq!(bivariate_t_cdf(inf, k, 0.5, nu), stdtr(nu, k));
    assert_eq!(bivariate_t_cdf(h, k, 1.0, nu), stdtr(nu, k));
    assert_eq!(bivariate_t_cdf(h, k, -1.0, nu), 0.0);
    let p = bivariate_t_cdf(h, k, 0.5, nu);
    assert_eq!(trivariate_t_cdf(h, k, inf, 0.5, 0.0, 0.0, nu), p);
    assert_eq!(trivariate_t_cdf(h, k, -inf, 0.5, 0.0, 0.0, nu), 0.0);
    assert_eq!(trivariate_t_cdf(h, k, 0.0, 0.5, 0.5, 1.0, nu), p);

    // Solid angles of thin triangles at the binary64 limits.
    for (h, k, l, a, b, c, p) in [
        (0.1, 0.2, -0.3, -0.5, -0.5, -0.5, 6.192_002_139_799_993e-35),
        (-1.0, 1.0, 1e-20, -0.5, -0.5, -0.5, 2.578_067_751_108_932_7e-42),
        (-1.5, 1.0, 1e-80, 0.25, -0.6875, -0.875, 1.813_299_249_065_937_2e-162),
    ] {
        np_assert_allclose!(
            [trivariate_t_cdf(h, k, l, a, b, c, 1.0), trivariate_t_cdf(h, l, k, b, a, c, 1.0)],
            [p; 2],
            rtol = 3e-15
        );
    }

    // Reflection puts half this Cauchy strip below X = 0.
    let d = 1e-20_f64;
    np_assert_allclose!(
        [trivariate_t_cdf(0.0, d, d, 0.5, -0.5, -1.0, 1.0)],
        [d.atan() * FRAC_1_PI],
        rtol = 3e-15
    );
}

#[test]
fn multivariate_t_antipair() {
    np_assert_allclose!(
        [trivariate_t_cdf(-10.0, 10.0, 10.01, -0.999_999_999_99, 0.999_999_999_99, -1.0, 1.0)],
        [7.082_294_352_210_705e-8],
        rtol = 3e-15
    );
}

#[test]
fn multivariate_t_domain() {
    for nu in [0.0, f64::NAN] {
        assert!(bivariate_t_cdf(0.0, 0.0, 0.0, nu).is_nan());
        assert!(trivariate_t_cdf(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, nu).is_nan());
    }
    assert!(trivariate_t_cdf(0.0, 0.0, 0.0, 1.0, 1.0, 0.999_999_97, 2.0).is_nan());
    assert!(bivariate_t_cdf(f64::INFINITY, 0.0, 1.1, 2.0).is_nan());
    assert!(trivariate_t_cdf(f64::NEG_INFINITY, 0.0, 0.0, 0.9, 0.9, -0.9, 2.0).is_nan());
    assert!(bivariate_t_cdf(f64::NAN, 0.0, 1.0, 2.0).is_nan());
    assert!(trivariate_t_cdf(0.0, 0.0, 0.0, f64::NAN, 0.0, 0.0, 2.0).is_nan());
}
