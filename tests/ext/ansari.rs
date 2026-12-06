use xsf::{ansari, ansaric};

fn tails(m: i32, n: i32, w: f64) -> [f64; 2] {
    [ansari(m, n, w), ansaric(m, n, w)]
}

#[test]
fn test_ansari_exact() {
    // Enumerate allocations of distinct pooled ranks.
    for size in 2_i32..=12 {
        for m in 1..size {
            let mut pmf = [0; 43];
            for mask in (0_u32..1 << size).filter(|mask| mask.count_ones() == m as u32) {
                let w: i32 = (1..=size)
                    .filter(|r| mask & (1 << (r - 1)) != 0)
                    .map(|r| r.min(size + 1 - r))
                    .sum();
                pmf[w as usize] += 1;
            }
            let total = pmf.iter().sum::<i32>();
            let mut count = 0;
            for (w, mass) in pmf.into_iter().enumerate() {
                count += mass;
                let p = f64::from(count) / f64::from(total);
                let q = f64::from(total - count) / f64::from(total);
                for dx in [0.0, 0.5] {
                    assert_eq!(tails(m, size - m, w as f64 + dx), [p, q], "{m}, {size}, {w}");
                }
            }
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
    assert_eq!(tails(3, 4, 3.5), [0.0, 1.0]);
    assert_eq!(tails(3, 4, 4.0), [2.0 / 35.0, 33.0 / 35.0]);
    assert_eq!(tails(3, 4, 9.5), [34.0 / 35.0, 1.0 / 35.0]);
    assert_eq!(tails(3, 4, 10.0), [1.0, 0.0]);
}

#[test]
fn test_ansari_large_samples() {
    // At the two nearest cuts to the mean, the even distribution straddles 1/2.
    let m = i32::MAX;
    let mean = m as u64 * (m as u64 + 1) / 2;
    let below = f64::from_bits((mean as f64).to_bits() - 1);
    assert!((0.499_999_99..0.5).contains(&ansari(m, m, below)));
    assert!((0.5..0.500_000_01).contains(&ansari(m, m, mean as f64)));
    let sigma = f64::from(m).powf(1.5) / 24.0_f64.sqrt();
    let p = ansari(m, m, mean as f64 - sigma);
    assert!((p - 0.158_655_253_931_457_05).abs() < 1e-8);

    // Keep the small tail when the larger tail rounds to one.
    assert_eq!(tails(85, 85, 1849.0), [2.187_025_247_533_112e-50, 1.0]);

    // Check both sides of the work budget and the odd support's reflection point.
    for (m, n) in [(56, 55), (92, 93), (93, 94), (512, 513)] {
        let min = |k: i32| (k + 1).pow(2) / 4;
        let mid = (min(m) + min(m + n) - min(n)) / 2;
        let mut last = [0.0, 1.0];
        for i in -3..=3 {
            let [p, q] = tails(m, n, f64::from(mid + i));
            assert_eq!(p + q, 1.0);
            assert!(last[0] <= p && last[1] >= q);
            last = [p, q];
        }
    }
}
