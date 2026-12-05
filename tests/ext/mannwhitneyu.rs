use xsf::{mannwhitneyu, mannwhitneyuc};

#[test]
fn test_mannwhitneyu_exact() {
    // Enumerate the ten choices of two ranks among five.
    let cumulative = [1, 2, 4, 6, 8, 9, 10];
    for (u, count) in cumulative.into_iter().enumerate() {
        let u = u as f64;
        let p = f64::from(count) / 10.0;
        assert_eq!(mannwhitneyu(2, 3, u), p);
        assert_eq!(mannwhitneyuc(3, 2, 6.0 - u), p);
    }
    assert_eq!(mannwhitneyu(2, 3, 2.5), 0.4);
    assert_eq!(mannwhitneyuc(2, 3, 2.5), 0.6);
    assert_eq!(mannwhitneyu(1, 4, 1.0), 0.4);
    assert_eq!(mannwhitneyuc(3, 5, 8.0), 0.5);
    assert_eq!(mannwhitneyu(2, i32::MAX, 2_147_483_646.0), 0.499_999_999_767_169_36);
    // Enumerate the 220 choices of three ranks among twelve.
    assert_eq!(mannwhitneyu(3, 9, 12.0), 95.0 / 220.0);
    assert_eq!(mannwhitneyu(3, i32::MAX, 199_999.0), 1.346_373_097_299_137_8e-13);
    let p = 0.008_789_062_569_576_345;
    assert_eq!(mannwhitneyu(3, i32::MAX, 805_306_367.0), p);
    assert_eq!(mannwhitneyuc(i32::MAX, 3, 5_637_144_574.0), p);
}

#[test]
fn test_mannwhitneyu_domain() {
    for f in [mannwhitneyu, mannwhitneyuc] {
        assert!(f(0, 3, 1.0).is_nan());
        assert!(f(3, -1, 1.0).is_nan());
        assert!(f(2, 3, f64::NAN).is_nan());
    }
    assert_eq!(mannwhitneyu(2, 3, f64::NEG_INFINITY), 0.0);
    assert_eq!(mannwhitneyu(2, 3, f64::INFINITY), 1.0);
    assert_eq!(mannwhitneyuc(2, 3, f64::NEG_INFINITY), 1.0);
    assert_eq!(mannwhitneyuc(2, 3, f64::INFINITY), 0.0);
}

#[test]
fn test_mannwhitneyu_rounding() {
    let p = 0.031_302_451_901_235_85;
    assert_eq!(mannwhitneyu(64, 64, 1657.0), p);
    assert_eq!(mannwhitneyuc(64, 64, 2439.0), p);
    assert_eq!(mannwhitneyu(25, 32, 0.0), 1.007_102_866_544_004e-16);

    let p = 5.022_631_099_971_960_4e-113;
    assert_eq!(mannwhitneyu(199, 199, 50.0), p);
    assert_eq!(mannwhitneyuc(199, 199, 39_551.0), p);

    // P(U <= 2) = 4 / binom(1080, 540).
    let p = 1.5e-323;
    assert_eq!(mannwhitneyu(540, 540, 2.0), p);
    assert_eq!(mannwhitneyuc(540, 540, 291_598.0), p);
}

#[test]
fn test_mannwhitneyu_large_samples() {
    // Exact integer reference in the approximation region.
    let p = 0.004_687_461_007_550_849;
    xsref::np_assert_allclose!(
        &[mannwhitneyu(200, 200, 17_000.0), mannwhitneyuc(200, 200, 23_000.0)],
        &[p, p],
        rtol = 5e-6,
        atol = 0.0
    );
    let p = 5.897_086_517_195_015e-87;
    xsref::np_assert_allclose!(
        &[mannwhitneyu(200, 200, 1000.0), mannwhitneyuc(200, 200, 39_000.0)],
        &[p, p],
        rtol = 3e-3,
        atol = 0.0
    );
    assert!(mannwhitneyu(4, 100_000, 149_998.0) <= mannwhitneyu(4, 100_000, 149_999.0));
    assert!(mannwhitneyu(4, 100_000, 250_000.0) <= mannwhitneyu(4, 100_000, 250_001.0));
    // A center call at the largest sizes must finish without a large allocation.
    let p = mannwhitneyu(i32::MAX, i32::MAX, 2_305_843_007_066_210_048.0);
    assert!((0.499_999_99..0.5).contains(&p));
}
