use std::f64::consts::FRAC_1_PI;
use std::hint::black_box;

use xsf::{bivariate_normal_cdf, bivariate_t_cdf, stdtr, trivariate_normal_cdf, trivariate_t_cdf};

fn bivariate((h, k, rho, nu): (f64, f64, f64, f64)) -> f64 {
    bivariate_t_cdf(h, k, rho, nu)
}

fn trivariate((h, k, l, r12, r13, r23, nu): (f64, f64, f64, f64, f64, f64, f64)) -> f64 {
    trivariate_t_cdf(h, k, l, r12, r13, r23, nu)
}

#[test]
fn multivariate_t_values() {
    xsref::assert_cases(
        bivariate,
        2e-15,
        &[
            ((0.0, 0.0, 0.5, 2.5), 1.0 / 3.0),
            // Independent Arb integrals, including interchange of the first two coordinates.
            ((-0.625, 1.25, 0.0, 0.5), 0.234_485_077_198_292_43),
            ((1.25, -0.625, 0.0, 0.5), 0.234_485_077_198_292_43),
            // A thin boundary layer (Arb).
            ((1.5, 3e-12 - 1.5, 0.5, 4.0), 0.099_948_894_001_590_24),
        ],
    );
    xsref::assert_cases(
        trivariate,
        2e-15,
        &[
            ((0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 2.5), 0.25),
            // Independent Arb integrals, including interchange of the first two coordinates.
            ((-0.75, 1.25, 0.375, 0.0, 0.0, 0.0, 2.5), 0.128_516_442_306_571_93),
            ((-1.0, -0.75, -0.375, -0.25, -0.375, 0.5, 2.0), 0.021_990_266_123_838_482),
            ((-0.75, -1.0, -0.375, -0.25, 0.5, -0.375, 2.0), 0.021_990_266_123_838_482),
        ],
    );
}

#[test]
fn multivariate_t_limits() {
    // (hidden from the compiler, so that both sides of a comparison call libm at run time)
    let (h, k, nu, inf) = black_box((0.25, -1.5, 2.75, f64::INFINITY));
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

    // Reflection puts half this Cauchy strip below X = 0.
    let d = 1e-20_f64;
    xsref::assert_cases(
        trivariate,
        3e-15,
        &[((0.0, d, d, 0.5, -0.5, -1.0, 1.0), d.atan() * FRAC_1_PI)],
    );
}

#[test]
fn multivariate_t_antipair() {
    let p = 7.082_294_352_210_705e-8;
    xsref::assert_cases(
        trivariate,
        3e-15,
        &[
            ((-10.0, 10.0, 10.01, -0.999_999_999_99, 0.999_999_999_99, -1.0, 1.0), p),
            ((-10.0, 10.01, 10.0, 0.999_999_999_99, -0.999_999_999_99, -1.0, 1.0), p),
        ],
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
