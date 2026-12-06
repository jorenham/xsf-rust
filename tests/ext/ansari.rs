use xsf::{ansari, ansaric};

/// Evaluate the CDF and its strict complement.
fn tails(m: i32, n: i32, w: f64) -> [f64; 2] {
    [ansari(m, n, w), ansaric(m, n, w)]
}

#[test]
fn test_ansari_exact() {
    // Enumerated frequencies for allocations of the pooled ranks.
    for (m, n, lo, pmf) in [
        (1, 2, 1, &[2, 1][..]),
        (2, 3, 2, &[1, 4, 3, 2][..]),
        (3, 3, 4, &[2, 4, 8, 4, 2][..]),
        (4, 3, 6, &[1, 4, 7, 8, 9, 4, 2][..]),
    ] {
        let total = f64::from(pmf.iter().sum::<i32>());
        let mut count = 0.0;
        assert_eq!(tails(m, n, f64::from(lo) - 0.5), [0.0, 1.0]);
        for (i, &mass) in pmf.iter().enumerate() {
            count += f64::from(mass);
            let p = [count / total, (total - count) / total];
            let w = f64::from(lo) + i as f64;
            assert_eq!(tails(m, n, w), p);
            assert_eq!(tails(m, n, w + 0.5), p);
        }
    }
}

#[test]
fn test_ansari_domain() {
    for f in [ansari, ansaric] {
        assert!(f(0, 4, 3.0).is_nan());
        assert!(f(4, -1, 3.0).is_nan());
        assert!(f(3, 4, f64::NAN).is_nan());
    }
    assert_eq!(tails(3, 4, f64::NEG_INFINITY), [0.0, 1.0]);
    assert_eq!(tails(3, 4, f64::INFINITY), [1.0, 0.0]);
}

#[test]
fn test_ansari_maximum_mass() {
    // The unique maximum-score subset has probability 1 / C(128, 64).
    assert_eq!(ansaric(64, 64, 3103.0), 4.175_165_556_793_955e-38);
}

#[test]
fn test_ansari_approximation() {
    let [p, q] = tails(100, 100, 4850.0);
    assert!((p - 0.1652).abs() < 0.002);
    assert_eq!(p + q, 1.0);
}
