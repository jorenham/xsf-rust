use xsf::{
    nchypergeom_fisher_cdf as cdf, nchypergeom_fisher_pmf as pmf, nchypergeom_fisher_sf as sf,
};

/// Check a probability against the rounded exact result.
fn within_ulp(actual: f64, expected: f64) {
    assert!(actual.to_bits().abs_diff(expected.to_bits()) <= 1, "{actual} != {expected}");
}

#[test]
fn enumeration() {
    // At x = 2, 3, 4 the unnormalized weights are 6, 12, 3 before tilting.
    for (odds, weights, total) in [(1.0, [6, 12, 3], 21), (2.0, [6, 24, 12], 42)] {
        let mut sum = 0;
        for (x, w) in [2.0, 3.0, 4.0].into_iter().zip(weights) {
            sum += w;
            let p = cdf(x, 7.0, 4.0, 5.0, odds);
            let q = sf(x, 7.0, 4.0, 5.0, odds);
            within_ulp(pmf(x, 7.0, 4.0, 5.0, odds), f64::from(w) / f64::from(total));
            within_ulp(p, f64::from(sum) / f64::from(total));
            within_ulp(q, f64::from(total - sum) / f64::from(total));
            assert_eq!(p + q, 1.0);
        }
    }
}

#[test]
fn endpoints_and_small_tails() {
    for (odds, point) in [(0.0, 2.0), (f64::INFINITY, 4.0)] {
        assert_eq!(pmf(point, 7.0, 4.0, 5.0, odds), 1.0);
        assert_eq!(pmf(3.0, 7.0, 4.0, 5.0, odds), 0.0);
        assert_eq!(cdf(point - 1.0, 7.0, 4.0, 5.0, odds), 0.0);
        assert_eq!(sf(point, 7.0, 4.0, 5.0, odds), 0.0);
    }
    assert_eq!(pmf(0.0, 0.0, 0.0, 0.0, 3.0), 1.0);
    assert_eq!(cdf(2.0, 5.0, 5.0, 2.0, 3.0), 1.0);
    assert_eq!(sf(1.0, 5.0, 5.0, 2.0, 3.0), 1.0);
    assert_eq!(cdf(0.0, 2.0, 1.0, 1.0, 1e300), 1e-300);
    assert_eq!(sf(0.0, 2.0, 1.0, 1.0, 1e-300), 1e-300);
    assert_eq!(sf(0.0, 3.0, 2.0, 1.0, f64::from_bits(1)), f64::from_bits(2));
    assert_eq!(sf(1.0, 4.0, 2.0, 2.0, 1e-160), 1e-320);
    assert_eq!(sf(1.0, 11.0, 6.0, 2.0, 2.0_f64.powi(-537)), f64::from_bits(1));
}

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
            (4.5, 1.0, 2.0, 1.0),
            (4.0, 1.5, 2.0, 1.0),
            (4.0, 1.0, 2.5, 1.0),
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

#[test]
fn monotone_tails() {
    for odds in [0.02, 1.0, 2.0, 80.0] {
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

#[test]
fn large_symmetric_urn() {
    let (x, m, n, draws, odds) = (5e8 - 1.0, 2e9, 1e9, 1e9 - 1.0, 1.0);
    assert_eq!([cdf(x, m, n, draws, odds), sf(x, m, n, draws, odds)], [0.5; 2]);
}
