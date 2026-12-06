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
        xsref::np_assert_allclose!(
            [cdf_cvm_2samp(n, n, lo), sf_cvm_2samp(n, n, hi - 0.5)],
            [2_f64.powi(n) / total, 2.0 / total],
            rtol = 2e-14,
            atol = 0.0
        );
    }
    // At the second maximum only the two completely separated orders exceed the cutoff.
    for (m, n) in [(2, 300), (3, 300), (3, 2000)] {
        let p = m * n;
        let u = f64::from(p * p - (2 * p - m - n));
        let q = 2.0 / xsf::comb((m + n) as u128, m as u128) as f64;
        xsref::np_assert_allclose!(
            [sf_cvm_2samp(m, n, u), sf_cvm_2samp(m, n, u + 1.0)],
            [q, q],
            rtol = 2e-14,
            atol = 0.0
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
    xsref::np_assert_allclose!(
        [cdf_cvm_2samp(6, 383, 3_538_872.0), cdf_cvm_2samp(12, 99_984, 960_566_765_352.0)],
        [5_463_636_283.0 / xsf::comb(389_u128, 6) as f64, 1.000_000_456_679_556_8e-12],
        rtol = 1e-4,
        atol = 0.0
    );
    xsref::np_assert_allclose!(
        [sf_cvm_2samp(10, 310, 9_351_040.0)],
        [2_691_964.0 / 2_691_848_512_864_098_016.0],
        rtol = 0.02,
        atol = 0.0
    );
}

#[test]
fn wide_histogram_join() {
    // One lattice step above the minimum at (32,32) includes 33 * 2^31 orders.
    let cdf = (33_u64 << 31) as f64 / xsf::comb(64_u128, 32) as f64;
    assert_eq!(cdf_cvm_2samp(32, 32, 699_456.0), cdf);
}

#[test]
fn limiting_tails() {
    let n = 20_000;
    let a = f64::from(n);
    for t in [0.2, 8.0] {
        let u = a * a * ((4.0 * a * a - 1.0) / 6.0 + 2.0 * a * t);
        let p = cdf_cvm_2samp(n, n, u);
        let q = sf_cvm_2samp(n, n, u);
        assert_eq!(p + q, 1.0);
        assert!((p - cdf_cvm_inf(t)).abs() < 1e-4);
        if t > 1.0 {
            // High-precision limiting SF at the finite-sample corrected argument.
            xsref::np_assert_allclose!([q], [9.016e-19], rtol = 1e-4, atol = 0.0);
        }
    }
    for u in [109_071_048_003_149_248.0, 109_071_052_643_111_248.0] {
        assert_eq!(sf_cvm_2samp(n, n, u), f64::from_bits(1));
    }
}
