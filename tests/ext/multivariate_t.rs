use std::f64::consts::{FRAC_1_PI, TAU};

use xsf::{bivariate_normal_cdf, bivariate_t_cdf, stdtr, trivariate_normal_cdf, trivariate_t_cdf};
use xsref::np_assert_allclose;

#[test]
fn multivariate_t_values() {
    for nu in [0.25, 1.0, 7.5, 30.0, f64::MAX] {
        for r in [-1.0_f64, -0.75, 0.0, 0.875, 1.0] {
            np_assert_allclose!(
                [bivariate_t_cdf(0.0, 0.0, r, nu)],
                [(-r).acos() / TAU],
                atol = 2e-16
            );
        }
        np_assert_allclose!(
            [trivariate_t_cdf(0.0, 0.0, 0.0, 0.5, 0.5, 0.5, nu)],
            [0.25],
            rtol = 2e-15
        );
        // The signs of two independent normal components are independent of the chi scale.
        np_assert_allclose!(
            [trivariate_t_cdf(0.5, 0.0, 0.0, 0.0, 0.0, 0.0, nu)],
            [stdtr(nu, 0.5) / 4.0],
            rtol = 3e-15
        );
    }
    np_assert_allclose!(
        [bivariate_t_cdf(1e-8, 0.0, 0.0, 1e-6)],
        [0.5 * stdtr(1e-6, 1e-8)],
        atol = 2e-16
    );
    // The Cauchy tail for equal limits is (1 - cos(acos(-r)/2)) / (pi |h|).
    let h = -1e308;
    np_assert_allclose!(
        [bivariate_t_cdf(h, h, -0.5, 1.0)],
        [(1.0 - 0.5 * 3.0_f64.sqrt()) * FRAC_1_PI / -h],
        rtol = 5e-14
    );
    // Reflection puts half of this symmetric Cauchy strip below X = 0.
    let d = 1e-20_f64;
    np_assert_allclose!(
        [trivariate_t_cdf(0.0, d, d, 0.5, -0.5, -1.0, 1.0)],
        [d.atan() * FRAC_1_PI],
        rtol = 3e-15
    );
    // Independent high-precision Arb integrals.
    np_assert_allclose!(
        [bivariate_t_cdf(-0.625, 1.25, 0.0, 0.5)],
        [0.234_485_077_198_292_43],
        rtol = 2e-15
    );
    np_assert_allclose!(
        [trivariate_t_cdf(-1.0, -0.75, -0.375, -0.25, -0.375, 0.5, 2.0)],
        [0.021_990_266_123_838_482],
        rtol = 2e-15
    );
}

#[test]
fn multivariate_t_reductions() {
    let (h, k, l, a, b, c) = (0.25, -1.5, -0.75, 0.2, -0.4, 0.3);
    let nu = 2.75;
    let p = trivariate_t_cdf(h, k, l, a, b, c, nu);
    np_assert_allclose!([trivariate_t_cdf(l, h, k, b, c, a, nu)], [p], rtol = 3e-15);
    np_assert_allclose!(
        [bivariate_t_cdf(h, k, a, nu)],
        [bivariate_t_cdf(k, h, a, nu)],
        rtol = 2e-15
    );
    let inf = f64::INFINITY;
    assert_eq!(bivariate_t_cdf(h, k, a, inf), bivariate_normal_cdf(h, k, a));
    assert_eq!(
        trivariate_t_cdf(h, k, l, a, b, c, inf),
        trivariate_normal_cdf(h, k, l, a, b, c, 1e-14)
    );
    assert_eq!(trivariate_t_cdf(h, inf, l, a, b, c, nu), bivariate_t_cdf(h, l, b, nu));
    assert_eq!(trivariate_t_cdf(h, -inf, l, a, b, c, nu), 0.0);
    assert_eq!(bivariate_t_cdf(inf, k, a, nu), stdtr(nu, k));
    assert_eq!(bivariate_t_cdf(h, k, 1.0, nu), stdtr(nu, k));
    assert_eq!(bivariate_t_cdf(h, k, -1.0, nu), 0.0);
    assert_eq!(trivariate_t_cdf(h, k, l, a, a, 1.0, nu), bivariate_t_cdf(h, k, a, nu));
    assert_eq!(trivariate_t_cdf(h, k, l, a, -a, -1.0, nu), 0.0);
    // X + Y + Z = 0 on this rank-two plane.
    assert_eq!(trivariate_t_cdf(-1.0, -1.0, -1.0, -0.5, -0.5, -0.5, nu), 0.0);
    np_assert_allclose!(
        [trivariate_t_cdf(0.0, 1.0, 0.0, 0.0, 0.0, -1.0, 1.0)],
        [0.125],
        rtol = 2e-15
    );
}

#[test]
fn multivariate_t_domain() {
    for nu in [-1.0, 0.0, f64::NAN] {
        assert!(bivariate_t_cdf(0.0, 0.0, 0.0, nu).is_nan());
        assert!(trivariate_t_cdf(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, nu).is_nan());
    }
    for r in [1.01, -1.01, f64::NAN] {
        assert!(bivariate_t_cdf(f64::INFINITY, 0.0, r, 2.0).is_nan());
        assert!(trivariate_t_cdf(0.0, 0.0, 0.0, r, 0.0, 0.0, 2.0).is_nan());
    }
    assert!(bivariate_t_cdf(f64::NAN, 1.0, 1.0, 2.0).is_nan());
    assert!(trivariate_t_cdf(0.0, f64::NAN, 0.0, 0.0, 0.0, 0.0, 2.0).is_nan());
    assert!(trivariate_t_cdf(f64::NEG_INFINITY, 0.0, 0.0, 0.9, 0.9, -0.9, 2.0).is_nan());
}
