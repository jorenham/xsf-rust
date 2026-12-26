use xsf::{mannwhitneyu, mannwhitneyuc};

/// The CDF and the reflected inclusive survival probability, with sample order swapped.
fn tails(m: i32, n: i32, u: f64) -> [f64; 2] {
    [mannwhitneyu(m, n, u), mannwhitneyuc(n, m, f64::from(m) * f64::from(n) - u)]
}

#[test]
fn test_mannwhitneyu_exact() {
    // All ten ways to choose two ranks among five.
    for (u, count) in [1, 2, 4, 6, 8, 9, 10].into_iter().enumerate() {
        assert_eq!(tails(2, 3, u as f64), [f64::from(count) / 10.0; 2]);
    }
    assert_eq!(mannwhitneyu(2, 3, 2.5), 0.4);
    assert_eq!(mannwhitneyuc(2, 3, 2.5), 0.6);
    assert_eq!(mannwhitneyu(1, 4, 1.0), 0.4);
    assert_eq!(mannwhitneyuc(3, 5, 8.0), 0.5);
    assert_eq!(mannwhitneyu(2, i32::MAX, 2_147_483_646.0), 0.499_999_999_767_169_36);
    assert_eq!(mannwhitneyu(3, 9, 12.0), 95.0 / 220.0);
    assert_eq!(mannwhitneyu(3, i32::MAX, 199_999.0), 1.346_373_097_299_137_8e-13);
    assert_eq!(tails(3, i32::MAX, 805_306_367.0), [0.008_789_062_569_576_345; 2]);
}

#[test]
fn test_mannwhitneyu_domain() {
    for f in [mannwhitneyu, mannwhitneyuc] {
        xsref::assert_nan(|(m, n, u)| f(m, n, u), &[(0, 3, 1.0), (3, -1, 1.0), (2, 3, f64::NAN)]);
    }
    assert_eq!(tails(2, 3, f64::NEG_INFINITY), [0.0; 2]);
    assert_eq!(tails(2, 3, f64::INFINITY), [1.0; 2]);
}

#[test]
fn test_mannwhitneyu_rounding() {
    xsref::assert_cases(
        |(m, n, u)| tails(m, n, u),
        0.0,
        &[
            ((25, 32, 0.0), [1.007_102_866_544_004e-16; 2]),
            ((199, 199, 50.0), [5.022_631_099_971_960_4e-113; 2]),
            ((540, 540, 2.0), [1.5e-323; 2]),
        ],
    );
}

#[test]
fn test_mannwhitneyu_large_samples() {
    // Exact counts, or Cauchy's integral with 144 bits where those take too long.
    for (m, n, u, p) in [
        (64, 64, 1657.0, 0.031_302_451_901_235_85),
        (100, 100, 3772.0, 0.001_292_848_241_316_903_8),
        (100, 100, 1725.0, 1.386_069_897_346_797_9e-17),
        (60, 150, 3107.0, 0.000_206_267_096_183_982_92),
        (200, 200, 17_000.0, 0.004_687_461_007_550_849),
        (200, 200, 1000.0, 5.897_086_517_195_015e-87),
        (4, 3000, 4000.0, 0.129_896_995_246_054_28),
        (12, 1339, 3997.0, 0.001_006_836_207_416_266_2),
        (6, 20_000, 10_000.0, 2.182_206_473_022_602_4e-5),
        (94, 180, 4537.0, 5.244_732_628_559_93e-11),
        (111, 437, 11_740.0, 1.536_837_813_041_730_1e-18),
        (274, 4823, 416_794.0, 4.071_333_069_049_793_6e-26),
        (4, 1_000_000_000, 1_999_999_999.0, 0.499_999_999_666_666_7),
        (10, 1_000_000_000, 4_999_999_999.0, 0.499_999_999_784_791_1),
        (23, 400_000_000, 7000.0, 2.356_722_269_926_595_7e-132),
        (3000, 2_000_000_000, 2.8e12, 1.238_096_845_053_028e-10),
    ] {
        xsref::assert_close(tails(m, n, u), [p; 2], 1e-14, (m, n, u));
    }
    for u in [149_998.0, 250_000.0] {
        assert!(mannwhitneyu(4, 100_000, u) <= mannwhitneyu(4, 100_000, u + 1.0));
    }
    let p = mannwhitneyu(i32::MAX, i32::MAX, 2_305_843_007_066_210_048.0);
    assert!((0.499_999_99..0.5).contains(&p));
}
