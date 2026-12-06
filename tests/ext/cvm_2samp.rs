use xsf::{cdf_cvm_2samp, cdf_cvm_inf, sf_cvm_2samp};

#[test]
fn pooled_rank_enumeration() {
    for m in 1..=5 {
        for n in 1..=6 {
            let mut freq = vec![0; (m * n * m * n + 1) as usize];
            for mask in 0u32..1 << (m + n) {
                if mask.count_ones() != m as u32 {
                    continue;
                }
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
fn domain_and_support() {
    for (m, n, u) in [(0, 3, 0.0), (3, -1, 0.0), (2, 2, f64::NAN)] {
        assert!(cdf_cvm_2samp(m, n, u).is_nan());
        assert!(sf_cvm_2samp(m, n, u).is_nan());
    }
    for (m, n) in [(1, 1), (2, 37), (100, 100), (i32::MAX, i32::MAX)] {
        for (u, cdf) in [(f64::NEG_INFINITY, 0.0), (-0.5, 0.0), (f64::INFINITY, 1.0), (1e300, 1.0)]
        {
            assert_eq!(cdf_cvm_2samp(m, n, u), cdf);
            assert_eq!(sf_cvm_2samp(m, n, u), 1.0 - cdf);
        }
    }
    // Only the two separated samples attain the maximum.
    let u = f64::from(32_u32.pow(4) - 1);
    assert_eq!(cdf_cvm_2samp(32, 32, u), 1.0);
    let denom = 1_832_624_140_942_590_534_u64 as f64;
    assert_eq!(sf_cvm_2samp(32, 32, u), 2.0 / denom);
    assert_eq!(sf_cvm_2samp(32, 32, 1_046_591.5), 4.0 / denom);
    // For equal samples, exactly 2^n paths attain the minimum and two attain the maximum.
    let n = 64_u128;
    let lo = (n * n * (2 * n * n + 1) / 3) as f64;
    let denom = xsf::comb(2 * n, n) as f64;
    assert_eq!(cdf_cvm_2samp(64, 64, lo - 0.25), 0.0);
    xsref::np_assert_allclose!(
        [cdf_cvm_2samp(64, 64, lo)],
        [2_f64.powi(64) / denom],
        rtol = 2e-14,
        atol = 0.0
    );
    xsref::np_assert_allclose!(
        [sf_cvm_2samp(64, 64, (n.pow(4) - 1) as f64)],
        [2.0 / denom],
        rtol = 2e-14,
        atol = 0.0
    );
}

#[test]
fn limit_and_dispatch() {
    for n in [24, 50, 100, 1_000_000, i32::MAX] {
        let a = f64::from(n);
        let mut prev = (0.0, 1.0);
        for t in [0.0, 0.005, 0.02, 0.08, 0.2, 0.8, 0.99, 1.0, 1.01, 2.0, 8.0, 15.0, 150.0] {
            let u = a * a * ((4.0 * a * a - 1.0) / 6.0 + 2.0 * a * t);
            let p = cdf_cvm_2samp(n, n, u);
            let q = sf_cvm_2samp(n, n, u);
            assert!(p >= prev.0 && q <= prev.1, "n={n} t={t}");
            assert_eq!(p + q, 1.0);
            if n >= 1_000_000 {
                assert!((p - cdf_cvm_inf(t)).abs() < 1e-6);
            }
            prev = (p, q);
        }
    }
}

#[test]
fn corrected_limiting_survival() {
    // Independent 90-decimal Bessel series at Anderson's normalized argument.
    for (u, sf) in [
        (106_682_666_600_000_000.0, 0.002_460_369_158_543_501),
        (106_794_666_600_000_000.0, 9.015_531_937_360_81e-19),
        (106_906_666_600_000_000.0, 6.572_231_079_075_577e-34),
    ] {
        xsref::np_assert_allclose!(
            [sf_cvm_2samp(20_000, 20_000, u)],
            [sf],
            rtol = 2e-14,
            atol = 0.0
        );
    }
}

#[test]
fn adjacent_thresholds_at_the_limiting_series_switch() {
    // Includes successive f64 arguments for a highly unbalanced pair and adjacent
    // U lattice points for a balanced pair just beyond the exact work budget.
    for (m, n) in [(3, i32::MAX), (64, 64)] {
        let (a, b) = (f64::from(m), f64::from(n));
        let (p, s) = (a * b, a + b);
        let mean = 1.0 + 1.0 / s;
        let scale = (mean * (mean - 0.75 * s / p)).sqrt();
        let u = p * ((4.0 * p - 1.0) / 6.0 + s * (mean + 5.0 * scale) / 6.0);
        let step = (f64::from_bits(u.to_bits() + 1) - u).max(if m == n { 2.0 * a } else { 1.0 });
        let mut prev = (0.0, 1.0);
        for i in -64..=64 {
            let k = u + f64::from(i) * step;
            let (f, q) = (cdf_cvm_2samp(m, n, k), sf_cvm_2samp(m, n, k));
            assert!(f >= prev.0 && q <= prev.1);
            assert_eq!(f + q, 1.0);
            prev = (f, q);
        }
    }
}
