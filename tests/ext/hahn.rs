use xsf::eval_hahn;

use crate::DENORM_MIN;

/// `(a)_k`
fn poch(a: f64, k: u32) -> f64 {
    (0..k).map(|j| a + f64::from(j)).product()
}

fn hahn((n, big_n, alpha, beta, x): (u32, u32, f64, f64, f64)) -> f64 {
    eval_hahn(n, big_n, alpha, beta, x)
}

#[test]
fn test_eval_hahn_exact() {
    // exact rational 3F2 sums
    xsref::assert_cases(
        hahn,
        1e-13,
        &[
            ((2, 7, 0.5, 1.25, 2.0), -0.462_698_412_698_412_7),
            ((3, 7, 0.5, 1.25, 2.5), -0.539_445_153_061_224_5),
            ((4, 6, -0.5, -0.5, 9.0), 337.0),
            ((3, 6, -0.5, -0.5, -1.5), 15.0),
            ((40, 50, 3.0, 0.25, -2.0), 334_235_228_600_388.3),
            ((500, 1000, 0.5, 2.0, 300.5), 3.922_564_427_998_434e53),
            // the recurrence in n is unstable here
            ((900, 1000, 0.5, 2.0, 50.0), 1.860_391_435_583_974_5e79),
            ((900, 1000, 0.5, 2.0, 950.0), 1.228_530_893_036_386_2e81),
            // and the difference equation in x from x = 0
            ((54, 54, 100.0, -0.875, 27.0), -3.584_514_762_843_715_7e-13),
        ],
    );
}

#[test]
fn test_eval_hahn_degree_recurrence() {
    // Terminating 3F2 sum evaluated by Arb at the binary64 inputs.
    xsref::assert_cases(
        hahn,
        3e-14,
        &[((208, 957, 90.3, 26.6, 513.0), -5.008_058_769_066_839e-52)],
    );
}

#[test]
fn test_eval_hahn_near_roots() {
    // Terminating 3F2 sums evaluated by Arb at the binary64 inputs.
    xsref::assert_cases(
        hahn,
        1e-14,
        &[
            ((49, 196, 8.0, 71.9, 66.15), 0.002_137_810_360_382_785_7),
            ((302, 359, 77.1, 81.4, 144.0), -2.648_634_988_512_016e17),
            ((2, 8, 2.0, 2.0_f64.next_down(), 2.0), 2.709_472_857_716_155_8e-17),
        ],
    );
    xsref::assert_cases(hahn, 0.0, &[((2, 18, 7.0, 7.0, 6.0), 0.0), ((2, 13, 5.0, 5.0, 4.0), 0.0)]);

    // Arb: +5.8e-319.
    let tiny = eval_hahn(1331, 2218, 1450.17, 75.85, 800.330_008_289_485_9);
    assert!(tiny.is_subnormal() && tiny > 0.0, "{tiny:e}");
}

#[test]
fn test_eval_hahn_degree_recurrence_near_endpoint() {
    let x = 1.0_f64.next_up();
    // Terminating 3F2 sums evaluated by Arb at the binary64 inputs.
    xsref::assert_cases(
        hahn,
        6e-14,
        &[
            ((2, 5, 0.0, 1e30, x), 5.551_115_123_125_384e42),
            ((9, 1024, 0.0, 1e39, x), 2.580_588_194_518_360_3e306),
            ((15, u32::MAX, 0.0, 1_048_576.0, 1.125), 0.995_880_504_287_495_8),
            ((11_000, 110_000_000, 0.0, 0.0, 6.5), -0.002_469_060_715_497_665_4),
            ((11_000, 110_000_000, 0.25, 11.5, 7.125), -0.038_447_757_458_215_22),
            ((9000, 100_000_000, -0.5, -0.25, 2.5), -1.501_062_288_390_340_6),
        ],
    );
}

#[test]
fn test_eval_hahn_edges() {
    // exact rational 3F2 sums; the recurrence in n is unstable for x near 0 (and N)
    xsref::assert_cases(
        hahn,
        1e-13,
        &[
            ((100, 100, 0.0, 0.0, 1e-10), -1.820_210_918_965_873_8e47),
            ((100, 100, 0.0, 0.0, 1e-100), 1.0),
            ((100, 100, 0.0, 0.0, 100.0 - 1e-10), -1.820_243_403_011_934_2e47),
            ((100, 100, 0.5, 2.0, 1e-300), 1.0),
            // no premature underflow for subnormal x
            ((1000, 1000, 0.0, 0.0, -DENORM_MIN), 2.024_856_663_013_668e274),
            ((1000, 1000, 0.3, 1.7, -1e-310), 1.847_782_799_881_995_5e287),
        ],
    );
}

#[test]
fn test_eval_hahn_domain() {
    xsref::assert_cases(hahn, 0.0, &[((0, 3, 0.5, 0.5, 1.5), 1.0), ((5, 5, 1.0, 2.0, 0.0), 1.0)]);
    xsref::assert_nan(
        hahn,
        &[
            (4, 3, 0.5, 0.5, 1.0),
            (1, 3, -1.0, 0.5, 1.0),
            (1, 3, 0.5, f64::NAN, 1.0),
            (1, 3, 0.5, 0.5, f64::NAN),
        ],
    );
}

#[test]
fn test_eval_hahn_orthogonality() {
    // DLMF Table 18.19.1
    let (alpha, beta, big_n) = (0.5, 1.5, 6);
    let w = |x: u32| {
        poch(alpha + 1.0, x) * poch(beta + 1.0, big_n - x) / (poch(1.0, x) * poch(1.0, big_n - x))
    };
    for n in 0..=big_n {
        // with (-1)^n / (-N)_n = (N - n)! / N!
        let fact = |k: u32| poch(1.0, k);
        let h = poch(f64::from(n) + alpha + beta + 1.0, big_n + 1)
            * poch(beta + 1.0, n)
            * fact(n)
            * fact(big_n - n)
            / ((2.0 * f64::from(n) + alpha + beta + 1.0)
                * poch(alpha + 1.0, n)
                * fact(big_n).powi(2));
        for m in 0..=big_n {
            let dot = (0..=big_n)
                .map(|x| {
                    let x_f = f64::from(x);
                    w(x) * eval_hahn(n, big_n, alpha, beta, x_f)
                        * eval_hahn(m, big_n, alpha, beta, x_f)
                })
                .sum::<f64>()
                / h;
            xsref::assert_close_atol(dot, f64::from(u8::from(m == n)), 0.0, 1e-13, (n, m));
        }
    }
}

#[test]
fn test_eval_hahn_jacobi_limit() {
    // DLMF 18.21.5
    let (alpha, beta, x, big_n) = (0.5, 1.5, 0.3, 1_000_000);
    for n in 1..5 {
        let q = eval_hahn(n, big_n, alpha, beta, x * f64::from(big_n));
        let nf = f64::from(n);
        let p = xsf::eval_jacobi(nf, alpha, beta, 1.0 - 2.0 * x)
            / xsf::eval_jacobi(nf, alpha, beta, 1.0);
        assert!(!p.is_nan());
        xsref::assert_close(q, p, 1e-4, n);
    }
}

#[test]
fn test_eval_hahn_tl_moments() {
    // The weights of the sample TL-moments (Elamir & Seheult, 2003) are proportional to
    // binom(i - 1, s) binom(n - i, t) Q_{r-1}(i - s - 1; s, t, n - s - t - 1) (Hosking &
    // Balakrishnan, 2015).
    for (r, s, t, n) in [(2, 0, 0, 8), (3, 1, 1, 9), (4, 1, 2, 12)] {
        let binom = |a: u32, b: u32| xsf::binom(f64::from(a), f64::from(b));
        let ratios: Vec<f64> = (s + 1..=n - t)
            .map(|i| {
                let w: f64 = (0..r)
                    .map(|k| {
                        let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
                        sign * binom(r - 1, k) * binom(i - 1, r + s - 1 - k) * binom(n - i, t + k)
                    })
                    .sum();
                let q = eval_hahn(r - 1, n - s - t - 1, s.into(), t.into(), f64::from(i - s - 1));
                w / (binom(i - 1, s) * binom(n - i, t) * q)
            })
            .collect();
        for &ratio in &ratios {
            xsref::assert_close(ratio, ratios[0], 1e-14, (r, s, t, n));
        }
    }
}

#[test]
fn test_eval_hahn_integer_cancellation() {
    let alpha = -0.5_f64;
    let below = alpha.next_down();
    let above = alpha.next_up();
    assert!(eval_hahn(30, 32, alpha, alpha, 18.0).abs() < 1e-22);
    assert_eq!(eval_hahn(31, 32, alpha, alpha, 16.0).to_bits(), (-0.0_f64).to_bits());

    // Exact rational terminating 3F2 sums evaluated at the binary64 inputs.
    xsref::assert_cases(
        hahn,
        1e-14,
        &[
            ((30, 32, below, alpha, 18.0), -9.951_973_626_777_816e-10),
            ((30, 32, above, alpha, 18.0), 4.975_986_813_388_904e-10),
            ((30, 32, alpha, above, 14.0), 4.975_986_813_388_905e-10),
            ((30, 32, alpha + 1.0 / 4096.0, alpha, 18.0), 2_185.915_897_956_367_6),
        ],
    );
}

#[test]
fn test_eval_hahn_huge_shapes() {
    // Terminating 3F2 sums evaluated by Arb at the binary64 inputs.
    xsref::assert_cases(
        hahn,
        1e-14,
        &[
            ((316, 3800, 1.797e308, 0.0, 38.0), 0.036_295_694_384_192_13),
            ((772, 2200, 8.526e228, 90.0, 1.0), 0.649_090_909_090_909),
            ((605, 9000, 1.175e295, 0.0, 57.0), 0.018_697_454_969_244_527),
            ((20, 1000, 1e205, 1e205, 10.0), 0.662_260_598_775_095_8),
            ((21, 1000, 1e308, 1e308, 990.0), -0.648_458_012_262_198_8),
            ((5, 20, 1e200, 1e180, 16.0), -1.031_991_744_066_047_5e-23),
            ((11, 22, 3e160, 3e144, 12.0), -1.701_085_292_416_552_4e-21),
            ((4, 7, 1e154, -0.99, 4.0), -3.44e-155),
            ((3, 3, 1.53e200, 1e110, 1.0), -6.535_947_712_418_301e-91),
            ((1028, 2054, 1e153, 1.01e153, 1027.0), 6.449_883_601_668_728e-308),
        ],
    );
}

#[test]
fn test_eval_hahn_reflected_seed() {
    // Exact rational 3F2 sums with a tiny or huge reflection factor, including lattice zeros.
    xsref::assert_cases(
        hahn,
        1e-14,
        &[
            ((212, 277, 7598.0, 124.4, 186.0), -1.500_704_532_081_544_6e-189),
            ((534, 759, 210.2, 1933.0, 499.0), 2.045_667_626_021_603_3e210),
            ((473, 491, 4233.0, 733.7, 173.0), -9.285_054_656_810_51e-106),
            ((150, 200, 7598.0, 124.4, 199.0), -2.754_296_948_429_924e-238),
            ((89, 90, 0.0, 3870.0_f64.next_up(), 88.0), 2.054_900_759_468_575_6e164),
            ((89, 90, 0.0, 3870.0, 88.0), -0.0),
            ((499, 500, 500.0, 3500.0, 400.0), -0.0),
            ((78, 81, 35.0, 7005.0, 79.0), -0.0),
        ],
    );
}

#[test]
fn test_eval_hahn_cancelling_shapes() {
    // Terminating 3F2 sums evaluated by Arb at the binary64 inputs.
    xsref::assert_cases(
        hahn,
        1e-14,
        &[
            ((2, 7, 1e20, -0.9, 6.0), -3.142_857_142_857_143e-21),
            ((2, 20, 1e100, 0.3, 19.0), -2.3e-101),
            ((5, 41, 1e20, 0.3, 37.0), -2.616_767_058_358_842_7e-24),
            ((2, 4, 1e20, 1e20, 1.0), -5e-21),
            ((10, 20, 1e20, 1e20, 9.0), -7.501_786_139_557_038e-23),
            ((2, 7, 2e20, 5e20, 1.0), 7.142_857_142_857_142e-22),
        ],
    );
}

#[test]
fn test_eval_hahn_beyond_n() {
    // Q_n(N) underflows here.
    // Terminating 3F2 sums evaluated by Arb at the binary64 inputs.
    xsref::assert_cases(
        hahn,
        1e-14,
        &[
            ((500, 1000, 1e6, 0.0, 1500.5), 1.029_019_008_421_615),
            ((500, 1000, 1e6, 0.0, 1100.0), 1.084_256_613_955_041_9e-184),
            ((33, 100, 1e20, -0.9, 101.0), -3.393_368_503_234_426e-27),
            ((5, 20, 1e200, -0.9, 21.0), -6.449_948_400_412_796e-5),
        ],
    );
}

#[test]
fn test_eval_hahn_points() {
    fn check(n: u32, big_n: u32, alpha: f64, beta: f64, points: &[f64], values: &[f64]) {
        assert_eq!(values.len(), points.len());
        for (&x, &actual) in points.iter().zip(values) {
            let scalar = eval_hahn(n, big_n, alpha, beta, x);
            assert_eq!(
                actual.to_bits(),
                scalar.to_bits(),
                "n={n}, N={big_n}, alpha={alpha}, beta={beta}, x={x}: {actual:?} != {scalar:?}",
            );
        }
    }

    fn check_length<const L: usize>(points: &[f64]) {
        let points = *points.first_chunk::<L>().unwrap();
        let (n, big_n, alpha, beta) = (4, 24, 0.5, 2.0);
        check(n, big_n, alpha, beta, &points, &eval_hahn(n, big_n, alpha, beta, points));
        check(n, big_n, alpha, beta, &points, &eval_hahn(n, big_n, alpha, beta, points.as_slice()));
    }

    for (n, big_n, alpha, beta, points) in [
        (4, 23, 0.5, 2.0, 0..=25),
        (4, 28, 1.0, 2.5, 0..=28), // Retry at x = 2; retain the state for x = 3.
        (4, 28, 2.5, 1.0, 0..=28), // Reflected retry.
        (9, 24, 0.0, 0.0, 2..=24), // Degree boundaries, a scalar tail and a midpoint zero.
        (2, 8, 2.0, 2.0_f64.next_down(), 2..=6), // Double-double retry.
        (600, 4000, 0.0, 3800.0, 1200..=1207), // Rescaling keeps x = 1200 finite.
        (600, 2400, (-1.0_f64).next_up(), 2398.0, 1000..=1007), // Overflow fallback.
        (0, 0, 0.5, 0.5, 0..=1),
        (1, 20, 0.5, 0.5, 0..=21),
        (5, 4, 0.5, 0.5, 0..=5),
        (4, 20, f64::NAN, 0.5, 0..=20),
        (4, 20, 30.0, 0.5, 0..=20),
        (3, u32::MAX, 0.5, 0.5, u32::MAX - 4..=u32::MAX),
    ] {
        let points: Vec<_> = points.map(f64::from).collect();
        let values = eval_hahn(n, big_n, alpha, beta, points.as_slice());
        check(n, big_n, alpha, beta, &points, &values);
    }

    for big_n in [23, u32::MAX] {
        let quarter = 0.25 * f64::from(big_n);
        let points = [3.0 * quarter, 2.0 * quarter, quarter, 1.5 * quarter];
        let values = eval_hahn(4, big_n, 0.5, 2.0, points.as_slice());
        check(4, big_n, 0.5, 2.0, &points, &values);
    }

    let points = [15.5, 6.25, f64::NAN, 12.0, 18.0, 6.5, 11.25, 12.5];
    let values: [f64; 8] = eval_hahn(4, 24, 0.5, 2.0, points);
    check(4, 24, 0.5, 2.0, &points, &values);
    let empty: &[f64] = &[];
    assert_eq!(eval_hahn(2, 10, 0.5, 0.5, empty), []);
    let empty: [f64; 0] = [];
    assert_eq!(eval_hahn(2, 10, 0.5, 0.5, empty), []);

    // Four points in [N/4, 3N/4] for N = 24, then a reflected tail.
    let points = [6.25, 12.0, 15.5, 18.0, 24.5];
    check_length::<1>(&points);
    check_length::<3>(&points);
    check_length::<4>(&points);
    check_length::<5>(&points);
}
