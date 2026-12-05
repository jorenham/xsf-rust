use xsf::{kolmogn2, kolmogn2c};

#[test]
fn lattice_probabilities() {
    // Counts at each successive support point from enumerating the rank assignments.
    for (m, n, lcm, distribution) in [
        (2, 2, 2, &[(1, 4), (2, 2)][..]),
        (2, 3, 6, &[(2, 1), (3, 3), (4, 4), (6, 2)][..]),
        (2, 4, 4, &[(1, 1), (2, 8), (3, 4), (4, 2)][..]),
    ] {
        let total: i32 = distribution.iter().map(|&(_, count)| count).sum();
        let mut inside = 0;
        for &(k, count) in distribution {
            let x = f64::from(k) / f64::from(lcm);
            let below = f64::from_bits(x.to_bits() - 1);
            assert!((kolmogn2(m, n, below) - f64::from(inside) / f64::from(total)).abs() < 1e-15);
            inside += count;
            let cdf = f64::from(inside) / f64::from(total);
            let sf = f64::from(total - inside) / f64::from(total);
            assert!((kolmogn2(m, n, x) - cdf).abs() < 1e-15);
            assert!((kolmogn2c(m, n, x) - sf).abs() < 1e-15);
            assert_eq!(kolmogn2(n, m, x), kolmogn2(m, n, x));
        }
    }
}

#[test]
fn small_tails() {
    // At x = 1/100, 2^100 out of choose(200, 100) paths stay within the band.
    let cdf = 1.399_968_409_247_435e-29;
    assert!((kolmogn2(100, 100, 0.01) / cdf - 1.0).abs() < 1e-14);

    // At the last threshold below one, two paths leave the band.
    let sf = 1.109_874_776_184_824_7e-59;
    assert!((kolmogn2c(100, 101, 100.0 / 101.0) / sf - 1.0).abs() < 1e-14);

    assert_eq!(kolmogn2(1050, 1050, 1.0 / 1050.0), 4.761_303_223e-315);
    assert_eq!(kolmogn2c(540, 540, 539.0 / 540.0), f64::from_bits(1));
}

#[test]
fn limits_and_invalid_inputs() {
    assert_eq!(kolmogn2(1, i32::MAX, 0.5), 0.0);
    assert_eq!(kolmogn2c(1, i32::MAX, 0.75), 0.5);
    assert_eq!(kolmogn2(i32::MAX, i32::MAX - 1, 0.5), 1.0);
    assert_eq!(kolmogn2c(i32::MAX, i32::MAX - 1, 0.5), 0.0);
    assert_eq!(kolmogn2(1, 1, f64::NEG_INFINITY), 0.0);
    assert_eq!(kolmogn2c(1, 1, f64::INFINITY), 0.0);
    assert!(kolmogn2(0, 1, 1.0).is_nan());
    assert!(kolmogn2c(1, 1, f64::NAN).is_nan());
}

#[test]
fn exact_large_samples() {
    // Integer path counts at the upper end of the exact size range.
    let cdf = 0.306_538_357_014_654_2;
    assert!((kolmogn2(10_000, 9_999, 0.01) - cdf).abs() < 5e-14);
    assert!((kolmogn2c(9_999, 10_000, 0.01) - (1.0 - cdf)).abs() < 5e-14);

    let cdf = 0.312_451_266_487_847_7;
    let sf = 0.035_188_769_577_956_86;
    assert!((kolmogn2(10_000, 10_000, 0.01) - cdf).abs() < 5e-14);
    assert!((kolmogn2c(10_000, 10_000, 0.02) - sf).abs() < 5e-14);
}
