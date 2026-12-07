use xsf::eval_hahn;
use xsref::np_assert_allclose;

use crate::DENORM_MIN;

/// `(a)_k`
fn poch(a: f64, k: u32) -> f64 {
    (0..k).map(|j| a + f64::from(j)).product()
}

#[test]
fn test_eval_hahn_exact() {
    // exact rational 3F2 sums
    let actual = [
        eval_hahn(2, 7, 0.5, 1.25, 2.0),
        eval_hahn(3, 7, 0.5, 1.25, 2.5),
        eval_hahn(4, 6, -0.5, -0.5, 9.0),
        eval_hahn(3, 6, -0.5, -0.5, -1.5),
        eval_hahn(40, 50, 3.0, 0.25, -2.0),
        eval_hahn(500, 1000, 0.5, 2.0, 300.5),
        // the recurrence in n is unstable here
        eval_hahn(900, 1000, 0.5, 2.0, 50.0),
        eval_hahn(900, 1000, 0.5, 2.0, 950.0),
        // and the difference equation in x from x = 0
        eval_hahn(54, 54, 100.0, -0.875, 27.0),
    ];
    let desired = [
        -0.462_698_412_698_412_7,
        -0.539_445_153_061_224_5,
        337.0,
        15.0,
        334_235_228_600_388.3,
        3.922_564_427_998_434e53,
        1.860_391_435_583_974_5e79,
        1.228_530_893_036_386_2e81,
        -3.584_514_762_843_715_7e-13,
    ];
    np_assert_allclose!(actual, desired, rtol = 1e-13);
}

#[test]
fn test_eval_hahn_degree_recurrence() {
    let actual = eval_hahn(208, 957, 90.3, 26.6, 513.0);
    // Terminating 3F2 sum evaluated by Arb at the binary64 inputs.
    let desired = -5.008_058_769_066_839e-52;
    np_assert_allclose!([actual], [desired], rtol = 3e-14, atol = 0.0);
}

#[test]
fn test_eval_hahn_near_roots() {
    let actual = [
        eval_hahn(49, 196, 8.0, 71.9, 66.15),
        eval_hahn(302, 359, 77.1, 81.4, 144.0),
        eval_hahn(2, 8, 2.0, 2.0_f64.next_down(), 2.0),
        eval_hahn(2, 18, 7.0, 7.0, 6.0),
        eval_hahn(2, 13, 5.0, 5.0, 4.0),
    ];
    // Terminating 3F2 sums evaluated by Arb at the binary64 inputs.
    let desired = [
        0.002_137_810_360_382_785_7,
        -2.648_634_988_512_016e17,
        2.709_472_857_716_155_8e-17,
        0.0,
        0.0,
    ];
    np_assert_allclose!(actual, desired, rtol = 1e-14, atol = 0.0);

    // Arb: +5.8e-319.
    let tiny = eval_hahn(1331, 2218, 1450.17, 75.85, 800.330_008_289_485_9);
    assert!(tiny.is_subnormal() && tiny > 0.0, "{tiny:e}");
}

#[test]
fn test_eval_hahn_degree_recurrence_near_endpoint() {
    let x = 1.0_f64.next_up();
    let actual = [
        eval_hahn(2, 5, 0.0, 1e30, x),
        eval_hahn(9, 1024, 0.0, 1e39, x),
        eval_hahn(15, u32::MAX, 0.0, 1_048_576.0, 1.125),
    ];
    assert!(actual[1].is_finite());
    // Terminating 3F2 sums evaluated by Arb at the binary64 inputs.
    let desired = [5.551_115_123_125_384e42, 2.580_588_194_518_360_3e306, 0.995_880_504_287_495_8];
    np_assert_allclose!(actual, desired, rtol = 6e-14, atol = 0.0);
}

#[test]
fn test_eval_hahn_edges() {
    // exact rational 3F2 sums; the recurrence in n is unstable for x near 0 (and N)
    let actual = [
        eval_hahn(100, 100, 0.0, 0.0, 1e-10),
        eval_hahn(100, 100, 0.0, 0.0, 1e-100),
        eval_hahn(100, 100, 0.0, 0.0, 100.0 - 1e-10),
        eval_hahn(100, 100, 0.5, 2.0, 1e-300),
        // no premature underflow for subnormal x
        eval_hahn(1000, 1000, 0.0, 0.0, -DENORM_MIN),
        eval_hahn(1000, 1000, 0.3, 1.7, -1e-310),
    ];
    let desired = [
        -1.820_210_918_965_873_8e47,
        1.0,
        -1.820_243_403_011_934_2e47,
        1.0,
        2.024_856_663_013_668e274,
        1.847_782_799_881_995_5e287,
    ];
    np_assert_allclose!(actual, desired, rtol = 1e-13);
}

#[test]
fn test_eval_hahn_domain() {
    assert_eq!(eval_hahn(0, 3, 0.5, 0.5, 1.5), 1.0);
    assert_eq!(eval_hahn(5, 5, 1.0, 2.0, 0.0), 1.0);
    for q in [
        eval_hahn(4, 3, 0.5, 0.5, 1.0),
        eval_hahn(1, 3, -1.0, 0.5, 1.0),
        eval_hahn(1, 3, 0.5, f64::NAN, 1.0),
        eval_hahn(1, 3, 0.5, 0.5, f64::NAN),
    ] {
        assert!(q.is_nan());
    }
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
        let dots: Vec<f64> = (0..=big_n)
            .map(|m| {
                (0..=big_n)
                    .map(|x| {
                        let x_f = f64::from(x);
                        w(x) * eval_hahn(n, big_n, alpha, beta, x_f)
                            * eval_hahn(m, big_n, alpha, beta, x_f)
                    })
                    .sum::<f64>()
                    / h
            })
            .collect();
        let delta: Vec<f64> = (0..=big_n).map(|m| f64::from(u8::from(m == n))).collect();
        np_assert_allclose!(&dots, &delta, atol = 1e-13);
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
        np_assert_allclose!([q], [p], rtol = 1e-4);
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
        np_assert_allclose!(&ratios, &vec![ratios[0]; ratios.len()], rtol = 1e-14);
    }
}

#[test]
fn test_eval_hahn_integer_cancellation() {
    let alpha = -0.5_f64;
    let below = alpha.next_down();
    let above = alpha.next_up();
    assert!(eval_hahn(30, 32, alpha, alpha, 18.0).abs() < 1e-22);
    assert_eq!(eval_hahn(31, 32, alpha, alpha, 16.0).to_bits(), (-0.0_f64).to_bits());

    let actual = [
        eval_hahn(30, 32, below, alpha, 18.0),
        eval_hahn(30, 32, above, alpha, 18.0),
        eval_hahn(30, 32, alpha, above, 14.0),
        eval_hahn(30, 32, alpha + 1.0 / 4096.0, alpha, 18.0),
    ];
    // Exact rational terminating 3F2 sums evaluated at the binary64 inputs.
    let desired = [
        -9.951_973_626_777_816e-10,
        4.975_986_813_388_904e-10,
        4.975_986_813_388_905e-10,
        2_185.915_897_956_367_6,
    ];
    np_assert_allclose!(actual, desired, rtol = 1e-14, atol = 0.0);
}

#[test]
fn test_eval_hahn_huge_shapes() {
    let actual = [
        eval_hahn(316, 3800, 1.797e308, 0.0, 38.0),
        eval_hahn(772, 2200, 8.526e228, 90.0, 1.0),
        eval_hahn(605, 9000, 1.175e295, 0.0, 57.0),
        eval_hahn(20, 1000, 1e205, 1e205, 10.0),
        eval_hahn(21, 1000, 1e308, 1e308, 990.0),
        eval_hahn(5, 20, 1e200, 1e180, 16.0),
        eval_hahn(11, 22, 3e160, 3e144, 12.0),
        eval_hahn(4, 7, 1e154, -0.99, 4.0),
        eval_hahn(3, 3, 1.53e200, 1e110, 1.0),
        eval_hahn(1028, 2054, 1e153, 1.01e153, 1027.0),
    ];
    // Terminating 3F2 sums evaluated by Arb at the binary64 inputs.
    let desired = [
        0.036_295_694_384_192_13,
        0.649_090_909_090_909,
        0.018_697_454_969_244_527,
        0.662_260_598_775_095_8,
        -0.648_458_012_262_198_8,
        -1.031_991_744_066_047_5e-23,
        -1.701_085_292_416_552_4e-21,
        -3.44e-155,
        -6.535_947_712_418_301e-91,
        6.449_883_601_668_728e-308,
    ];
    np_assert_allclose!(actual, desired, rtol = 1e-14, atol = 0.0);
}

#[test]
fn test_eval_hahn_cancelling_shapes() {
    let actual = [
        eval_hahn(2, 7, 1e20, -0.9, 6.0),
        eval_hahn(2, 20, 1e100, 0.3, 19.0),
        eval_hahn(5, 41, 1e20, 0.3, 37.0),
        eval_hahn(2, 4, 1e20, 1e20, 1.0),
        eval_hahn(10, 20, 1e20, 1e20, 9.0),
        eval_hahn(2, 7, 2e20, 5e20, 1.0),
    ];
    // Terminating 3F2 sums evaluated by Arb at the binary64 inputs.
    let desired = [
        -3.142_857_142_857_143e-21,
        -2.3e-101,
        -2.616_767_058_358_842_7e-24,
        -5e-21,
        -7.501_786_139_557_038e-23,
        7.142_857_142_857_142e-22,
    ];
    np_assert_allclose!(actual, desired, rtol = 1e-14, atol = 0.0);
}

#[test]
fn test_eval_hahn_beyond_n() {
    // Q_n(N) underflows here.
    let actual = [
        eval_hahn(500, 1000, 1e6, 0.0, 1500.5),
        eval_hahn(500, 1000, 1e6, 0.0, 1100.0),
        eval_hahn(33, 100, 1e20, -0.9, 101.0),
        eval_hahn(5, 20, 1e200, -0.9, 21.0),
    ];
    // Terminating 3F2 sums evaluated by Arb at the binary64 inputs.
    let desired = [
        1.029_019_008_421_615,
        1.084_256_613_955_041_9e-184,
        -3.393_368_503_234_426e-27,
        -6.449_948_400_412_796e-5,
    ];
    np_assert_allclose!(actual, desired, rtol = 1e-14, atol = 0.0);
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
}

#[test]
fn test_eval_hahn_batch_lengths() {
    fn check<const L: usize>(points: &[f64]) {
        let points = *points.first_chunk::<L>().unwrap();
        let (n, big_n, alpha, beta) = (4, 24, 0.5, 2.0);
        let expected = points.map(|x| eval_hahn(n, big_n, alpha, beta, x).to_bits());
        assert_eq!(eval_hahn(n, big_n, alpha, beta, points).map(f64::to_bits), expected);
        let values = eval_hahn(n, big_n, alpha, beta, points.as_slice());
        assert!(values.into_iter().map(f64::to_bits).eq(expected), "slice length {L}");
    }

    // Four points in [N/4, 3N/4] for N = 24, then a reflected tail.
    let points = [6.25, 12.0, 15.5, 18.0, 24.5];
    check::<1>(&points);
    check::<3>(&points);
    check::<4>(&points);
    check::<5>(&points);
}
