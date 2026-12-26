use xsf::{kendalltau, kendalltauc};

fn tails(n: i32, d: f64) -> [f64; 2] {
    let n_f = f64::from(n);
    [kendalltau(n, d), kendalltauc(n, n_f * (n_f - 1.0) / 2.0 - d)]
}

#[test]
fn test_kendalltau_exact() {
    // All 24 permutations of four elements.
    for (d, count) in [1, 4, 9, 15, 20, 23, 24].into_iter().enumerate() {
        assert_eq!(tails(4, d as f64), [f64::from(count) / 24.0; 2]);
    }
    assert_eq!(tails(4, 2.5), [9.0 / 24.0; 2]);
    assert_eq!(kendalltauc(4, 2.5), 15.0 / 24.0);
    assert_eq!(tails(3, 1.0), [0.5; 2]);
}

#[test]
fn test_kendalltau_domain() {
    for f in [kendalltau, kendalltauc] {
        xsref::assert_nan(|(n, d)| f(n, d), &[(0, 0.0), (-1, 0.0), (2, f64::NAN)]);
        assert_eq!(f(1, 0.0), 1.0);
    }
    assert_eq!(tails(2, f64::NEG_INFINITY), [0.0; 2]);
    assert_eq!(tails(2, f64::INFINITY), [1.0; 2]);
    assert_eq!(tails(2, -0.5), [0.0; 2]);
    assert_eq!(tails(2, 0.0), [0.5; 2]);
    assert_eq!(tails(2, 1.0), [1.0; 2]);
    assert_eq!(tails(2, 1.5), [1.0; 2]);
    assert_eq!(tails(1, -0.5), [0.0; 2]);
    assert_eq!(tails(1, 0.5), [1.0; 2]);
}

#[test]
fn test_kendalltau_rounding() {
    // Exact integer counts divided by n!.
    for (n, d, p, q) in [
        (34, 227.0, 0.058_298_575_106_300_356, 0.941_701_424_893_699_7),
        (70, 53.0, 7.938_196_551_146_617e-66, 1.0),
        (175, 0.0, 8.893_23e-319, 1.0),
        (178, 0.0, 0.0, 1.0),
        (210, 85.0, f64::from_bits(5), 1.0),
    ] {
        assert_eq!(tails(n, d), [p; 2], "n={n}, d={d}");
        assert_eq!(tails(n, f64::from(n) * f64::from(n - 1) / 2.0 - d - 1.0), [q; 2]);
    }
}

#[test]
fn test_kendalltau_large_samples() {
    for (n, d, p, rtol) in [
        (55, 500.0, 0.000_177_754_500_103_339_9, 3e-15),
        (68, 1120.0, 0.422_661_894_672_213_3, 3e-15),
        (75, 987.0, 0.000_104_656_445_415_669_2, 3e-15),
        (88, 681.0, 5.091_327_449_390_421_6e-23, 3e-15),
        (100, 964.0, 4.849_236_316_801_461e-23, 1e-14),
        (140, 3754.0, 2.721_231_162_697_535_3e-5, 1e-14),
        (300, 1200.0, 2.566_757_566_054_378e-293, 2e-14),
        (600, 60_000.0, 6.583_189_628_358_116e-36, 1e-14),
        (1000, 233_927.0, 0.001_343_323_487_228_671_4, 1e-14),
        (100_000, 2_484_163_493.0, 0.001_349_826_558_375_027, 1e-14),
    ] {
        xsref::assert_close(tails(n, d), [p; 2], rtol, (n, d));
    }
    assert_eq!(tails(300, 700.0), [0.0; 2]);
    assert_eq!(tails(275, 585.0), [f64::from_bits(38); 2]);
    assert!(kendalltau(100, 544.0) < kendalltau(100, 545.0));
    assert!(kendalltau(120, 2082.0) < kendalltau(120, 2083.0));
    let n = i32::MAX;
    let degree = i64::from(n) * i64::from(n - 1) / 2;
    assert!((0.499_999_99..=0.5).contains(&kendalltau(n, (degree / 2) as f64)));
}
