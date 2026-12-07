use xsf::{
    nchypergeom_wallenius_cdf as cdf, nchypergeom_wallenius_pmf as pmf,
    nchypergeom_wallenius_sf as sf,
};

#[test]
fn enumeration() {
    // Two red and two white, two draws, red weight two.
    for (x, p, left) in
        [(0.0, 1.0 / 15.0, 1.0 / 15.0), (1.0, 3.0 / 5.0, 2.0 / 3.0), (2.0, 1.0 / 3.0, 1.0)]
    {
        assert!((pmf(x, 4.0, 2.0, 2.0, 2.0) - p).abs() <= f64::EPSILON);
        assert!((cdf(x, 4.0, 2.0, 2.0, 2.0) - left).abs() <= f64::EPSILON);
        assert_eq!(cdf(x, 4.0, 2.0, 2.0, 2.0) + sf(x, 4.0, 2.0, 2.0, 2.0), 1.0);
    }
}

#[test]
fn central_and_boundaries() {
    let nan = f64::NAN;
    let central =
        [xsf::nchypergeom_fisher_pmf, xsf::nchypergeom_fisher_cdf, xsf::nchypergeom_fisher_sf];
    for (f, central) in [pmf, cdf, sf].into_iter().zip(central) {
        for x in [2.0, 3.0, 3.5, 4.0] {
            assert_eq!(f(x, 7.0, 4.0, 5.0, 1.0), central(x, 7.0, 4.0, 5.0, 1.0));
        }
        xsref::assert_nan(
            |(x, m, n, draws, odds)| f(x, m, n, draws, odds),
            &[
                (nan, 4.0, 2.0, 2.0, 2.0),
                (1.0, nan, 2.0, 2.0, 2.0),
                (1.0, 4.0, nan, 2.0, 2.0),
                (1.0, 4.0, 2.0, nan, 2.0),
                (1.0, 4.0, 2.0, 2.0, nan),
                (1.0, 4.0, 5.0, 2.0, 2.0),
                (1.0, 4.0, 2.0, 1.5, 2.0),
                (1.0, 4.0, 2.0, 1.0, -0.5),
            ],
        );
    }
    for (odds, point) in [(0.0, 2.0), (f64::INFINITY, 4.0)] {
        assert_eq!(pmf(point, 7.0, 4.0, 5.0, odds), 1.0);
        assert_eq!(cdf(point - 1.0, 7.0, 4.0, 5.0, odds), 0.0);
        assert_eq!(sf(point, 7.0, 4.0, 5.0, odds), 0.0);
    }
    assert_eq!(pmf(3.0, 7.0, 3.0, 7.0, 2.0), 1.0);
    assert_eq!(pmf(3.5, 7.0, 4.0, 5.0, 2.0), 0.0);
    assert_eq!(cdf(3.5, 7.0, 4.0, 5.0, 2.0), cdf(3.0, 7.0, 4.0, 5.0, 2.0));
}

#[test]
fn integral_and_small_tail() {
    // All 190 draws are red. The white item's relative weight is 16.
    let exact = (1..=16).fold(1.0, |p, j| p * f64::from(10 + j) / f64::from(200 + j));
    assert!(exact.is_finite());
    xsref::assert_close(
        [pmf(190.0, 201.0, 200.0, 190.0, 0.0625), sf(189.0, 201.0, 200.0, 190.0, 0.0625)],
        [exact; 2],
        8.0 * f64::EPSILON,
        (201.0, 200.0, 190.0, 0.0625),
    );
    assert_eq!(cdf(189.0, 201.0, 200.0, 190.0, 0.0625), 1.0);
    // With one very slow red, its inclusion probability rounds to odds times H_199.
    assert_eq!(sf(0.0, 200.0, 1.0, 199.0, f64::from_bits(1)), f64::from_bits(6));
}

#[test]
fn subnormal_rounding() {
    // Two red draws have probability 2*w*w/((1+2*w)*(1+w)).
    let halfway = 2_f64.powi(-538);
    for (w, expected) in [(halfway, 0), (halfway.next_up(), 1)] {
        assert_eq!(pmf(2.0, 3.0, 2.0, 2.0, w).to_bits(), expected);
        assert_eq!(sf(1.0, 3.0, 2.0, 2.0, w).to_bits(), expected);
    }
}

#[test]
fn monotone_tails() {
    for odds in [0.02, 2.0, 80.0] {
        let (mut prev_p, mut prev_q) = (0.0, 1.0);
        for x in 0..=45 {
            let x = f64::from(x);
            let p = cdf(x, 250.0, 45.0, 175.0, odds);
            let q = sf(x, 250.0, 45.0, 175.0, odds);
            assert!(prev_p <= p && prev_q >= q);
            assert_eq!(p + q, 1.0);
            assert!((p - prev_p - pmf(x, 250.0, 45.0, 175.0, odds)).abs() <= 8.0 * f64::EPSILON);
            (prev_p, prev_q) = (p, q);
        }
    }
}
