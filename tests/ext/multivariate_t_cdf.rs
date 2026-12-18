use core::f64::consts::FRAC_2_PI;

use xsf::{multivariate_normal_cdf, multivariate_t_cdf, stdtr};

#[test]
fn test_multivariate_t_cdf_ar1() {
    let inf = f64::INFINITY;
    let lag = [1.0, -0.5, 0.25, -0.125];
    let cov: [f64; 16] = std::array::from_fn(|i| lag[(i / 4).abs_diff(i % 4)]);
    let (lower, upper) = ([-inf, -1.25, -1.25, 0.25], [-0.25, 0.75, 0.75, inf]);
    let p = multivariate_t_cdf(&lower, &upper, &cov, 3.5);
    xsref::assert_close(p, 0.061_866_513_408_973_48, 2e-12, (lower, upper));
}

#[test]
fn test_multivariate_t_cdf_equicorrelated() {
    // Arb values of the common-factor integral for upper limits h and correlation rho.
    let cases = [
        (8, 0.5, 0.5, 3.0, 0.261_570_377_593_394_1),
        (12, -0.5, 0.25, 1.0, 0.006_012_401_677_692_437_4),
        (16, 1.0, 0.75, 10.0, 0.539_944_810_487_982_9),
        (6, -1.0, 0.5, 2.0, 0.028_557_200_800_933_654),
        (8, 0.5, 0.5, 1e16, 0.271_874_518_550_154_54),
        (18, 0.17, 0.94, 5.0, 0.385_993_021_018_327_7),
        (20, 0.96, 0.92, 10.0, 0.659_372_746_254_264_3),
        (19, -0.2, 0.92, 1.0, 0.243_164_962_880_787_4),
    ];
    for (n, h, rho, df, expected) in cases {
        let mut shape = vec![rho; n * n];
        for d in shape.iter_mut().step_by(n + 1) {
            *d = 1.0;
        }
        let p = multivariate_t_cdf(&vec![f64::NEG_INFINITY; n], &vec![h; n], &shape, df);
        xsref::assert_close(p, expected, 1e-14, (n, h, rho, df));
    }
}

#[test]
fn test_multivariate_t_cdf_reductions() {
    let inf = f64::INFINITY;
    for (lo, hi) in [(-inf, -1.0), (-1.0, 0.5), (10.0, 11.0)] {
        let (a, b) = if lo > -hi { (-hi, -lo) } else { (lo, hi) };
        let expected = stdtr(5.0, b / 2.0) - stdtr(5.0, a / 2.0);
        assert_eq!(multivariate_t_cdf(&[lo], &[hi], &[4.0], 5.0), expected);
        assert_eq!(
            multivariate_t_cdf(&[lo, -inf], &[hi, inf], &[4.0, 1.0, 1.0, 1.0], 5.0),
            expected
        );
    }
    let h = 1e-17_f64;
    xsref::assert_cases(
        |(lo, hi, df)| multivariate_t_cdf(&[lo], &[hi], &[1.0], df),
        1e-8,
        &[
            // A one-ulp interval at 1 has mass equal to its width times the local density.
            ((1.0, 1.0 + f64::EPSILON, 30.0), 5.284_513_767e-17),
            ((0.0, h, 1.0), h.atan() / core::f64::consts::PI),
        ],
    );
    for (df, lo, hi) in
        [(3.0, 0.5, 0.500_000_015_497_961_4_f64), (1e-14, 1.0, 1.001_000_500_250_125)]
    {
        let mass = |x| multivariate_t_cdf(&[lo], &[x], &[1.0], df);
        assert!(mass(hi.next_up()) >= mass(hi) && mass(hi) > 0.0);
    }
    let mut shape = [0.5; 16];
    for d in shape.iter_mut().step_by(5) {
        *d = 1.0;
    }
    let upper = [-0.5, 0.0, 0.5, 1.0];
    assert_eq!(
        multivariate_t_cdf(&[-inf; 4], &upper, &shape, inf),
        multivariate_normal_cdf(&[-inf; 4], &upper, &shape),
    );
    // The common normal factor gives the orthant probability integral_0^1 u^4 du.
    let p = multivariate_t_cdf(&[-inf; 4], &[0.0; 4], &shape, 3.0);
    assert!((p - 0.2).abs() < 1e-5);
    // At vanishing df the finite limits collapse to the same orthant.
    let p = multivariate_t_cdf(&[-inf; 4], &[1.0; 4], &shape, f64::from_bits(1));
    assert!((p - 0.2).abs() < 1e-5);
}

#[test]
fn test_multivariate_t_cdf_box() {
    // The bivariate Cauchy rectangle is the solid angle of the rectangle at unit height.
    let (a, b) = (0.5_f64, 2.0_f64);
    let expected = FRAC_2_PI * (a * b / (1.0 + a * a + b * b).sqrt()).atan();
    let p = multivariate_t_cdf(&[-a, -b], &[a, b], &[1.0, 0.0, 0.0, 1.0], 1.0);
    xsref::assert_close(p, expected, 1e-14, (a, b));

    let (lower, upper) = ([-0.8, -0.6, -1.0], [1.2, 0.7, 0.3]);
    let shape = [1.0, 0.25, -0.3, 0.25, 1.0, 0.4, -0.3, 0.4, 1.0];
    let p = multivariate_t_cdf(&lower, &upper, &shape, 0.75);
    xsref::assert_close(p, 0.139_528_839_150_528_17, 1e-14, (lower, upper));

    // The sign of an uncorrelated coordinate is independent of the shared radius.
    let h = 1e200;
    let p = multivariate_t_cdf(
        &[h, f64::NEG_INFINITY],
        &[f64::INFINITY, 0.0],
        &[1.0, 0.0, 0.0, 1.0],
        1.0,
    );
    let expected = 0.5 * stdtr(1.0, -h);
    assert!(expected.is_finite() && expected > 0.0);
    xsref::assert_close(p, expected, 5e-4, h);
}

#[test]
fn test_multivariate_t_cdf_near_anticorrelation_is_monotone() {
    let c = -21.0 + 2.5e-13;
    let shape = [9.0, c, c, 49.0];
    let cdf = |x| multivariate_t_cdf(&[f64::NEG_INFINITY; 2], &[x, 0.0], &shape, 1.0);
    assert!(cdf(1e-12) >= cdf(0.0));
}

#[test]
fn test_multivariate_t_cdf_near_anticorrelation_tail() {
    let c = -1.999_999_999_609_201_5;
    let p = multivariate_t_cdf(&[-0.000_500_5; 2], &[-0.000_5; 2], &[2.0, c, c, 2.0], 1000.0);
    xsref::assert_close(p, 4.096_103_474_375_73e-189, 9e-7, c);
}

#[test]
fn test_multivariate_t_cdf_near_singular_box() {
    let mut shape = [-1.0 + f64::EPSILON / 2.0; 9];
    shape.iter_mut().step_by(4).for_each(|d| *d = 2.0);
    let p = multivariate_t_cdf(&[-2.0; 3], &[-1.0; 3], &shape, 10.0);
    // Integrate the trivariate t density over the box.
    xsref::assert_close(p, 1.183e-94, 1e-3, shape[1]);
}

#[test]
fn test_multivariate_t_cdf_domain() {
    let inf = f64::INFINITY;
    for df in [-inf, -1.0, 0.0, f64::NAN] {
        assert!(multivariate_t_cdf(&[-inf], &[inf], &[1.0], df).is_nan());
    }
    assert!(multivariate_t_cdf(&[1.0], &[0.0], &[1.0], 3.0).is_nan());
    assert!(multivariate_t_cdf(&[-inf], &[f64::NAN], &[1.0], 3.0).is_nan());
    assert!(multivariate_t_cdf(&[-inf; 2], &[1.0; 2], &[1.0; 3], 3.0).is_nan());
    assert!(multivariate_t_cdf(&[1.0; 2], &[1.0; 2], &[1.0; 4], 3.0).is_nan());
    assert_eq!(multivariate_t_cdf(&[1.0], &[1.0], &[1.0], 3.0), 0.0);
    assert_eq!(multivariate_t_cdf(&[-inf], &[inf], &[1.0], 3.0), 1.0);
}

#[test]
fn test_multivariate_t_cdf_independent_signs() {
    // Signs of independent normal blocks are independent of the shared chi scale.
    let mut shape = [0.0; 25];
    shape.iter_mut().step_by(6).for_each(|d| *d = 1.0);
    shape[7] = 0.5;
    shape[11] = 0.5;
    let upper = [1.0, 0.0, 0.0, 0.0, 0.0];
    let marginal = stdtr(5.0, 1.0);
    assert!(!marginal.is_nan());
    for (r, orthant) in [(0.0, 1.0 / 12.0), (-0.5, 1.0 / 18.0)] {
        shape[19] = r;
        shape[23] = r;
        let p = multivariate_t_cdf(&[f64::NEG_INFINITY; 5], &upper, &shape, 5.0);
        xsref::assert_close(p, orthant * marginal, 1e-3, r);
    }
}

#[test]
fn test_multivariate_t_cdf_remote_pairs() {
    // Integrate the conditional t_4 interval against the first t_3 marginal.
    xsref::assert_cases(
        |r| multivariate_t_cdf(&[-1.0, 0.01], &[0.0, 1.0], &[1.0, r, r, 1.0], 3.0),
        1e-3,
        &[(0.99999, 5.098e-5), (0.999_969_483_818_787_8, 2.544_229e-4)],
    );

    // Polar integral for the first block times the second block's orthant probability, 1/3.
    #[rustfmt::skip]
    let shape = [
        1.0, -0.99, 0.0, 0.0,
        -0.99, 1.0, 0.0, 0.0,
        0.0, 0.0, 1.0, 0.5,
        0.0, 0.0, 0.5, 1.0,
    ];
    let p = multivariate_t_cdf(&[2.0, 2.0, 0.0, 0.0], &[f64::INFINITY; 4], &shape, 10.0);
    xsref::assert_close(p, 1.979e-13, 5e-3, 10.0);

    // Direct t-density integration over the positive simplex above the three lower bounds.
    xsref::assert_cases(
        |(lo, r, df): ([f64; 3], f64, f64)| {
            let mut shape = [r; 9];
            shape.iter_mut().step_by(4).for_each(|d| *d = 1.0);
            multivariate_t_cdf(&lo, &[f64::INFINITY; 3], &shape, df)
        },
        5e-3,
        &[
            (([0.75; 3], -0.499, 3.0), 9.89260e-9),
            (([2.0, 0.0, 0.0], -0.499, 5.0), 1.281_191_1e-10),
            (([-0.25, 1.0, 1.5], -0.4999, 10.0), 2.630_497_6e-21),
            (([-0.25, 1.0, 1.5], -0.499, 2.0), 1.630_588_8e-7),
        ],
    );
}

#[test]
fn test_multivariate_t_cdf_diagonal_tails() {
    let n = 100;
    let mut shape = vec![0.0; n * n];
    shape.iter_mut().step_by(n + 1).for_each(|d| *d = 1.0);
    // Integrate erf(0.7*r/sqrt(10))^100 against the chi_5 density.
    let p = multivariate_t_cdf(&[-0.7; 100], &[0.7; 100], &shape, 5.0);
    xsref::assert_close(p, 1.358e-8, 1e-3, 5.0);

    // Two correlated squares and 96 independent intervals conditional on the chi radius.
    for (i, j) in [(0, 1), (2, 3)] {
        shape[i * n + j] = 0.5;
        shape[j * n + i] = 0.5;
    }
    let cdf = |df| multivariate_t_cdf(&[-0.5; 100], &[0.5; 100], &shape, df);
    let p = cdf(2.0);
    xsref::assert_close(p, 9.256_673e-9, 5e-3, 2.0);
    xsref::assert_cases(cdf, 1e-12, &[(2.0_f64.next_down(), p), (2.0_f64.next_up(), p)]);

    let id_cdf = |(lo, hi, df): ([f64; 2], [f64; 2], f64)| {
        multivariate_t_cdf(&lo, &hi, &[1.0, 0.0, 0.0, 1.0], df)
    };
    let inf = f64::INFINITY;
    let expected = 0.5 * stdtr(10.0, -20.0);
    assert!(!expected.is_nan());
    xsref::assert_cases(
        id_cdf,
        1e-11,
        &[(([33.0, 0.0], [inf; 2], 5e18), 2.030_592_810_458_048e-239)],
    );
    xsref::assert_cases(
        id_cdf,
        1e-3,
        &[
            (([20.0, 0.0], [inf; 2], 10.0), expected),
            // Polar integration for the square, and half the central t mass for the half-strip.
            (([-1.0; 2], [1.0; 2], 1e-8), 9.320e-8),
            (([-1.0, 0.0], [1.0, inf], 1e-8), 4.952e-8),
        ],
    );
}
