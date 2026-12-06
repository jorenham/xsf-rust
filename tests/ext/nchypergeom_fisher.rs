use xsf::{
    nchypergeom_fisher_cdf as cdf, nchypergeom_fisher_pmf as pmf, nchypergeom_fisher_sf as sf,
};

/// Check a probability to within one ULP.
fn within_ulp(actual: f64, expected: f64) {
    assert!(actual.to_bits().abs_diff(expected.to_bits()) <= 1, "{actual} != {expected}");
}

/// Compare each probability with a three-point urn law.
#[test]
fn enumeration() {
    // The tilted weights 6, 24, 12 reduce to 1, 4, 2.
    for (x, mass, lower) in [(2.0, 1.0, 1.0), (3.0, 4.0, 5.0), (4.0, 2.0, 7.0)] {
        within_ulp(pmf(x, 7.0, 4.0, 5.0, 2.0), mass / 7.0);
        within_ulp(cdf(x, 7.0, 4.0, 5.0, 2.0), lower / 7.0);
        within_ulp(sf(x, 7.0, 4.0, 5.0, 2.0), (7.0 - lower) / 7.0);
    }
}

/// Check the point masses and extreme finite odds.
#[test]
fn limiting_odds() {
    for (odds, point) in [(0.0, 2.0), (f64::INFINITY, 4.0)] {
        assert_eq!(pmf(point, 7.0, 4.0, 5.0, odds), 1.0);
        assert_eq!(cdf(point - 1.0, 7.0, 4.0, 5.0, odds), 0.0);
        assert_eq!(pmf(3.0, 7.0, 4.0, 5.0, odds), 0.0);
        assert_eq!(sf(point, 7.0, 4.0, 5.0, odds), 0.0);
    }
    assert_eq!(pmf(0.0, 0.0, 0.0, 0.0, 3.0), 1.0);
    assert_eq!(cdf(0.0, 2.0, 1.0, 1.0, 1e300), 1e-300);
    assert_eq!(sf(0.0, 2.0, 1.0, 1.0, 1e-300), 1e-300);
    assert_eq!(sf(0.0, 3.0, 2.0, 1.0, f64::from_bits(1)), f64::from_bits(2));
    assert_eq!(sf(1.0, 4.0, 2.0, 2.0, 1e-160), 1e-320);
}

/// Check invalid parameters and fractional or infinite cuts.
#[test]
fn domain() {
    for f in [pmf, cdf, sf] {
        for i in 0..5 {
            let mut args = [1.0, 4.0, 2.0, 2.0, 1.0];
            args[i] = f64::NAN;
            let [x, m, n, draws, odds] = args;
            assert!(f(x, m, n, draws, odds).is_nan());
        }
        for (m, n, draws, odds) in [
            (-1.0, 0.0, 0.0, 1.0),
            (f64::INFINITY, 1.0, 2.0, 1.0),
            (4.0, 1.5, 2.0, 1.0),
            (4.0, 5.0, 2.0, 1.0),
            (4.0, 1.0, -1.0, 1.0),
            (4.0, 1.0, 2.0, -1.0),
        ] {
            assert!(f(1.0, m, n, draws, odds).is_nan());
        }
    }
    assert_eq!(pmf(1.5, 4.0, 2.0, 2.0, 1.0), 0.0);
    assert_eq!(cdf(1.5, 4.0, 2.0, 2.0, 1.0), cdf(1.0, 4.0, 2.0, 2.0, 1.0));
    assert_eq!(sf(1.5, 4.0, 2.0, 2.0, 1.0), sf(1.0, 4.0, 2.0, 2.0, 1.0));
    for (x, p, q) in [(f64::NEG_INFINITY, 0.0, 1.0), (f64::INFINITY, 1.0, 0.0)] {
        assert_eq!(pmf(x, 4.0, 2.0, 2.0, 1.0), 0.0);
        assert_eq!(cdf(x, 4.0, 2.0, 2.0, 1.0), p);
        assert_eq!(sf(x, 4.0, 2.0, 2.0, 1.0), q);
    }
}

/// Check monotonicity and complementarity across the support.
#[test]
fn monotone_tails() {
    for odds in [0.02, 2.0, 80.0] {
        let (mut prev_p, mut prev_q) = (0.0, 1.0);
        for x in 0..=170 {
            let x = f64::from(x);
            let p = cdf(x, 700.0, 170.0, 440.0, odds);
            let q = sf(x, 700.0, 170.0, 440.0, odds);
            assert!(prev_p <= p && prev_q >= q);
            assert_eq!(p + q, 1.0);
            (prev_p, prev_q) = (p, q);
        }
    }
}

/// Check symmetry where the exact ratio factors exceed 53 bits.
#[test]
fn large_symmetric_urn() {
    let (x, m, n, draws, odds) = (5e8 - 1.0, 2e9, 1e9, 1e9 - 1.0, 1.0);
    assert_eq!([cdf(x, m, n, draws, odds), sf(x, m, n, draws, odds)], [0.5; 2]);
}
