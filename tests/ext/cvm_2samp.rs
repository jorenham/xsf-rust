use xsf::{cdf_cvm_2samp, cdf_cvm_inf, sf_cvm_2samp};

#[test]
fn pooled_rank_enumeration() {
    for m in 1..=5 {
        for n in 1..=6 {
            let mut freq = vec![0; (m * n * m * n + 1) as usize];
            for mask in (0u32..1 << (m + n)).filter(|mask| mask.count_ones() == m as u32) {
                let (mut i, mut j, mut u) = (0, 0, 0);
                for k in 0..m + n {
                    if mask & (1 << k) == 0 {
                        u += n * i * i;
                        j += 1;
                    } else {
                        u += m * j * j;
                        i += 1;
                    }
                }
                freq[u as usize] += 1;
            }
            let total = freq.iter().sum::<i32>();
            let mut below = 0;
            for (u, count) in freq.into_iter().enumerate() {
                below += count;
                for x in [u as f64, u as f64 + 0.75] {
                    assert_eq!(cdf_cvm_2samp(m, n, x), f64::from(below) / f64::from(total));
                    assert_eq!(sf_cvm_2samp(n, m, x), f64::from(total - below) / f64::from(total));
                }
            }
        }
    }
}

#[test]
fn domain_and_atoms() {
    for (m, n, u) in [(0, 3, 0.0), (3, -1, 0.0), (2, 2, f64::NAN)] {
        assert!(cdf_cvm_2samp(m, n, u).is_nan());
        assert!(sf_cvm_2samp(m, n, u).is_nan());
    }
    // Equal samples have 2^n minimizing paths and two maximizing paths.
    for n in [32, 64] {
        let a = f64::from(n);
        let lo = a * a * (2.0 * a * a + 1.0) / 3.0;
        let hi = a.powi(4);
        let total = xsf::comb(2 * n as u128, n as u128) as f64;
        assert_eq!(cdf_cvm_2samp(n, n, lo - 0.5), 0.0);
        assert_eq!(sf_cvm_2samp(n, n, hi), 0.0);
        let actual = [cdf_cvm_2samp(n, n, lo), sf_cvm_2samp(n, n, hi - 0.5)];
        xsref::assert_close(actual, [2_f64.powi(n) / total, 2.0 / total], 2e-14, (n, lo, hi));
    }
    // At the second maximum only the two completely separated orders exceed the cutoff.
    for (m, n) in [(2, 300), (3, 300), (3, 2000), (3, 2043)] {
        let p = m * n;
        let u = f64::from(p * p - (2 * p - m - n));
        let q = 2.0 / xsf::comb((m + n) as u128, m as u128) as f64;
        xsref::assert_close(
            [sf_cvm_2samp(m, n, u), sf_cvm_2samp(m, n, u + 1.0)],
            [q; 2],
            2e-14,
            (m, n, u),
        );
    }
}

#[test]
fn unbalanced_samples() {
    assert_eq!(sf_cvm_2samp(3, 244, 434_323.0), 136_460.0 / 2_481_115.0);
    // Exact pooled-order counts near the 5% and 0.1% cutoffs.
    for (m, n, u, q) in [
        (4, 147, 269_849.0, 1_040_566.0 / 20_811_575.0),
        (12, 53, 315_203.0, 4_027_984_706.0 / 4_027_810_484_880.0),
    ] {
        let sf = sf_cvm_2samp(m, n, u);
        assert!((sf - q).abs() < 0.005 * q);
        assert_eq!(sf + cdf_cvm_2samp(n, m, u), 1.0);
    }
}

#[test]
fn extreme_unbalanced_tails() {
    // At the first step above the minimum, one of three tied ranks can move outwards.
    let total = xsf::comb(1026_u128, 3) as f64;
    assert_eq!(cdf_cvm_2samp(3, 1023, 6_366_393.0), 32.0 / total);
    // Fourteen orders near complete separation and their reflections exceed this cutoff.
    assert_eq!(sf_cvm_2samp(3, 1023, 9_398_000.0), 28.0 / total);

    for u in [1_097_727_827_440.0, 1_097_727_827_441.0] {
        assert_eq!(sf_cvm_2samp(2, 524_289, u), 973_822.0 / xsf::comb(524_291_u128, 2) as f64);
    }
    assert_eq!(sf_cvm_2samp(12, 300, 12_725_616.0), 524_558.0 / xsf::comb(312_u128, 12) as f64);
    assert_eq!(cdf_cvm_2samp(4, 512, 2_824_420.0), 12_529_017.0 / xsf::comb(516_u128, 4) as f64);

    // Independent theta-series and pooled-rank polynomial counts beyond the exact budgets.
    xsref::assert_cases(
        |(m, n, u)| cdf_cvm_2samp(m, n, u),
        1e-4,
        &[
            ((6, 383, 3_538_872.0), 5_463_636_283.0 / xsf::comb(389_u128, 6) as f64),
            ((12, 99_984, 960_566_765_352.0), 1.000_000_456_679_556_8e-12),
        ],
    );
    xsref::assert_cases(
        |(m, n, u)| sf_cvm_2samp(m, n, u),
        0.02,
        &[((10, 310, 9_351_040.0), 2_691_964.0 / 2_691_848_512_864_098_016.0)],
    );
}

#[test]
fn large_unbalanced_histograms() {
    // Exact pooled-rank counts, rounded once after division.
    assert_eq!(cdf_cvm_2samp(12, 312, 9.762e6), 0.898_700_333_905_180_3);
    assert_eq!(sf_cvm_2samp(12, 312, 1.063e7), 0.001_263_955_348_911_835_2);
}

#[test]
fn small_sample_match() {
    // Exact counts
    xsref::assert_cases(
        |(m, n, u)| sf_cvm_2samp(m, n, u),
        5e-3,
        &[
            ((12, 600, 3.632e7), 0.071_008_355_619_163_65),
            ((8, 1000, 4.589e7), 0.069_984_612_162_337_34),
        ],
    );
}

#[test]
fn equal_sample_histograms() {
    // Exact pooled-rank counts, rounded once after division.
    assert_eq!(cdf_cvm_2samp(64, 64, 1.119e7), 6.357_121_749_825_924e-6);
    assert_eq!(sf_cvm_2samp(64, 64, 1.216e7), 2.016_319_056_892_391_2e-5);
    assert_eq!(cdf_cvm_2samp(96, 96, 5.671e7), 0.118_659_515_693_639_01);
}

#[test]
fn wide_histogram_join() {
    // One lattice step above the minimum at (32,32) includes 33 * 2^31 orders.
    let cdf = (33_u64 << 31) as f64 / xsf::comb(64_u128, 32) as f64;
    assert_eq!(cdf_cvm_2samp(32, 32, 699_456.0), cdf);
}

#[test]
fn large_sample_cdf() {
    // Exact counts, and numerical inversion of the characteristic function
    xsref::assert_cases(
        |(m, n, u)| cdf_cvm_2samp(m, n, u),
        1e-7,
        &[
            ((130, 130, 1.906e8), 0.088_659_488_881_293_38),
            ((300, 40, 9.62e7), 0.116_262_247_988_023_73),
            ((300, 400, 9.604e9), 0.109_526_682_167_947_13),
            ((1_000_000, 1_000_000, 6.666_667_7e23), 0.133_907_216_157_528_63),
        ],
    );
}

#[test]
fn large_sample_sf() {
    // Exact counts, and numerical inversion of the characteristic function
    xsref::assert_cases(
        |(m, n, u)| sf_cvm_2samp(m, n, u),
        1e-6,
        &[
            ((130, 130, 1.957e8), 7.872_249_292_289_927e-4),
            ((300, 40, 9.8e7), 0.041_788_526_978_765_125),
            ((300, 400, 9.701e9), 8.185_868_536_387_04e-4),
            ((20_000, 20_000, 1.066_83e17), 0.002_198_605_656_179_126_4),
        ],
    );
}

#[test]
fn large_sample_extremes() {
    let n = 20_000;
    let a = f64::from(n);
    for t in [0.2, 8.0] {
        let u = a * a * ((4.0 * a * a - 1.0) / 6.0 + 2.0 * a * t);
        let p = cdf_cvm_2samp(n, n, u);
        let q = sf_cvm_2samp(n, n, u);
        assert_eq!(p + q, 1.0);
        assert!((p - cdf_cvm_inf(t)).abs() < 1e-4);
        if t > 1.0 {
            // Powers of a transfer operator in 192-bit arithmetic
            xsref::assert_close(q, 8.8556e-19, 1e-4, (n, n, u));
        }
    }
    // Subnormal, then below the smallest subnormal
    assert!((f64::from_bits(1)..f64::MIN_POSITIVE).contains(&sf_cvm_2samp(n, n, 1.09e17)));
    assert_eq!(sf_cvm_2samp(n, n, 1.091e17), 0.0);
}
