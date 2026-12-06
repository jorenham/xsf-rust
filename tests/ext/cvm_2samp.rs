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
}
