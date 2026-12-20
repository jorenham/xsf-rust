use core::array;
use core::f64::consts::PI;
use xsf::multivariate_normal_cdf;

#[test]
fn test_multivariate_normal_cdf_near_unit_correlation() {
    let c = -21.0 + 2.5e-13;
    let cov = [9.0, c, c, 49.0];
    let cdf = |h| multivariate_normal_cdf(&[f64::NEG_INFINITY; 2], &[h, 0.0], &cov);
    let larger = cdf(1e-12);
    assert!(cdf(0.0) < larger);
    xsref::assert_close(
        [larger, cdf(-1.5e-6)],
        [2.449_377_844_127_61e-8, 9.476_947_873_796_11e-12],
        5e-9,
        [1e-12, -1.5e-6],
    );

    let inf = f64::INFINITY;
    let cov3 = [9.0, c, 0.0, c, 49.0, 0.0, 0.0, 0.0, 1.0];
    assert_eq!(multivariate_normal_cdf(&[-inf; 3], &[1e-12, 0.0, inf], &cov3), larger);
}

#[test]
fn test_multivariate_normal_cdf_near_unit_tail() {
    let r = -1.0 + 1e-15;
    let lower = [f64::NEG_INFINITY; 2];
    let cdf = |upper: [f64; 2], r| multivariate_normal_cdf(&lower, &upper, &[1.0, r, r, 1.0]);
    assert!(cdf([1e-16, 0.0], r) < cdf([2e-16, 0.0], r));
    let ys = [15.0, 15.001];
    let pair = ys.map(|y| cdf([-15.0, y], -0.925));
    assert!(pair[0] < pair[1]);
    xsref::assert_close(pair, [3.66016e-51, 3.66025e-51], 1e-4, ys);
    let ys = [12.488_541_2, 12.488_541_23];
    let pair = ys.map(|y| cdf([-12.5, y], -0.99999));
    assert!(pair[0] < pair[1]);
    xsref::assert_close(pair, [3.72002e-40, 3.72009e-40], 1e-4, ys);
    let p = cdf([-32.0, 32.0], -0.925);
    assert!(p <= xsf::ndtr(-32.0));
    xsref::assert_close(p, 5.45208e-225, 1e-4, -32.0);

    for (upper, r, expected, rtol) in [
        ([-15.0, 15.0], r, 9.863_528e-58, 1e-6),
        ([-15.0, 15.0 + 1e-8], r, 1.287_464e-57, 1e-6),
        ([-15.0, 15.0], -1.0 + 2e-14, 4.411_104e-57, 1e-6),
        ([-0.3; 2], -0.999, 3.188_337_604_511_335e-44, 1e-12),
        ([-35.0, 32.375], -0.925, 5.314e-269, 1e-4),
    ] {
        xsref::assert_close(cdf(upper, r), expected, rtol, (upper, r));
    }
}

#[test]
fn test_multivariate_normal_cdf_ar1() {
    let inf = f64::INFINITY;
    let lag = [1.0, 0.5, 0.25, 0.125];
    let cov: [f64; 16] = array::from_fn(|i| lag[(i / 4).abs_diff(i % 4)]);
    let (lower, upper) = ([-inf, -0.75, -0.75, -0.25], [0.25, 1.25, 1.25, inf]);
    let p = multivariate_normal_cdf(&lower, &upper, &cov);
    xsref::assert_close(p, 0.176_311_722_045_205_62, 2e-12, (lower, upper));
}

#[test]
fn test_multivariate_normal_cdf_chain_innovation() {
    let inf = f64::INFINITY;
    let (v, c) = (1.908, 1.907);
    let cov = [v, c, 0.0, 0.0, c, v, 0.0, 0.0, 0.0, 0.0, 1.0, 0.5, 0.0, 0.0, 0.5, 1.0];
    let (lower, upper) = ([-inf, 0.11, -inf, -inf], [-0.11, inf, 0.0, 0.0]);
    let p = multivariate_normal_cdf(&lower, &upper, &cov);
    xsref::assert_close(p, 3.536_604_241_763_753e-10, 2e-12, (lower, upper));
}

#[test]
fn test_multivariate_normal_cdf_specialized() {
    let inf = f64::INFINITY;
    assert_eq!(multivariate_normal_cdf(&[-inf], &[2.0], &[4.0]), xsf::ndtr(1.0));
    let p = multivariate_normal_cdf(&[-1e-20], &[1e-20], &[1.0]);
    assert!((p - 7.978_845_608_028_654e-21).abs() < 2e-36);
    let adjacent = 2.0_f64.next_up();
    let p = multivariate_normal_cdf(&[2.0], &[adjacent], &[4.0]);
    assert!((p - 5.372_829_392_927_677e-17).abs() < 2e-32);

    let cov2 = [4.0, 1.0, 1.0, 1.0];
    assert_eq!(
        multivariate_normal_cdf(&[0.0, -inf], &[inf, 1.0], &cov2),
        xsf::bivariate_normal_cdf(0.0, 1.0, -0.5)
    );
    let cov3 = [1.0, 0.5, 0.5, 0.5, 1.0, 0.5, 0.5, 0.5, 1.0];
    assert_eq!(
        multivariate_normal_cdf(&[-inf; 3], &[0.0, 1.0, inf], &cov3),
        xsf::bivariate_normal_cdf(0.0, 1.0, 0.5)
    );
    let expected = xsf::trivariate_normal_cdf(-0.75, 0.0, 0.75, 0.5, 0.5, 0.5, 1e-14);
    assert_eq!(multivariate_normal_cdf(&[-inf; 3], &[-0.75, 0.0, 0.75], &cov3), expected);

    // Arb: integrate the conditional probability given the common normal factor.
    let cov3 = [1.0, 0.75, 0.75, 0.75, 1.0, 0.75, 0.75, 0.75, 1.0];
    let p = multivariate_normal_cdf(&[-1.25; 3], &[-0.75, 0.0, 0.75], &cov3);
    assert!((p - 0.062_483_776_591_222_68).abs() < 1e-13);
}

#[test]
fn test_multivariate_normal_cdf_qmc() {
    let inf = f64::INFINITY;
    let mut cov = [0.5; 25];
    for i in 0..5 {
        cov[i * 6] = 1.0;
    }
    let p = multivariate_normal_cdf(&[-inf; 5], &[0.0; 5], &cov);
    assert_eq!(multivariate_normal_cdf(&[-inf; 5], &[0.0; 5], &cov), p);
    // Conditioning on the common factor gives integral_0^1 u^5 du.
    assert!((p - 1.0 / 6.0).abs() < 1e-5, "p={p}");

    let mut cov = [0.5; 34 * 34];
    for i in 0..34 {
        cov[i * 35] = 1.0;
    }
    // As above, integral_0^1 u^34 du, using the higher-dimensional sequence.
    let p = multivariate_normal_cdf(&[-inf; 34], &[0.0; 34], &cov);
    xsref::assert_close(p, 1.0 / 35.0, 5e-3, 34);

    let mut diagonal = [0.0; 25];
    for i in 0..5 {
        diagonal[i * 6] = 1.0;
    }
    assert_eq!(multivariate_normal_cdf(&[-inf; 5], &[0.0; 5], &diagonal), 0.5_f64.powi(5));
}

#[test]
fn test_multivariate_normal_cdf_one_factor() {
    let loadings = [0.2, -0.3, 0.5, -0.7, 0.1];
    let cov: [f64; 25] = array::from_fn(|k| {
        let (i, j) = (k / 5, k % 5);
        if i == j {
            1.0
        } else {
            loadings[i] * loadings[j]
        }
    });
    let p = multivariate_normal_cdf(
        &[-1.25, -0.75, -0.25, -0.5, -0.625],
        &[0.5, 0.75, 0.625, 0.125, 1.25],
        &cov,
    );
    assert!((p - 0.017_676_416_743_117_65).abs() < 1e-13, "p={p}");
}

#[test]
fn test_multivariate_normal_cdf_equicorrelated() {
    // mpmath values of the common-factor integral for upper limits h and correlation rho.
    let cases = [
        (15, -0.95, 0.34, 0.000_401_575_134_393_833_7),
        (12, -1.0, 0.2, 4.003_676_071_510_689_5e-5),
    ];
    for (n, h, rho, expected) in cases {
        let mut cov = vec![rho; n * n];
        for d in cov.iter_mut().step_by(n + 1) {
            *d = 1.0;
        }
        let p = multivariate_normal_cdf(&vec![f64::NEG_INFINITY; n], &vec![h; n], &cov);
        xsref::assert_close(p, expected, 1e-13, (n, h, rho));
    }
}

#[test]
fn test_multivariate_normal_cdf_rare_box() {
    let lag = [1.0, 0.25, 0.0, 0.0, 0.0];
    let cov: [f64; 25] = array::from_fn(|k| lag[(k / 5).abs_diff(k % 5)]);
    let p = multivariate_normal_cdf(&[0.1; 5], &[0.2; 5], &cov);
    // Tensor Gauss-Legendre quadrature of the first four marginals and the final conditional mass.
    xsref::assert_close(p, 1.109_143_139_340_455e-7, 1e-10, ([0.1; 5], [0.2; 5]));
}

#[test]
fn test_multivariate_normal_cdf_wide_tail_box() {
    let mut cov = [0.0; 25];
    for i in 0..5 {
        cov[i * 6] = 1.0;
    }
    for (i, j, r) in [(0, 1, 0.75), (2, 3, 0.25), (3, 4, 0.25)] {
        cov[i * 5 + j] = r;
        cov[j * 5 + i] = r;
    }
    let (lower, upper) = ([-10.0, -10.0, -12.0, -12.0, -12.0], [-2.0, -2.0, 12.0, 12.0, 12.0]);
    let p = multivariate_normal_cdf(&lower, &upper, &cov);
    // Arb: integrate the bivariate tail. The other three coordinates omit at most 6 * Phi(-12).
    xsref::assert_close(p, 0.008_499_946_510_199_067, 1e-4, (lower, upper));
}

#[test]
fn test_multivariate_normal_cdf_ep_refinement() {
    let mut cov = [0.0; 25];
    for i in 0..5 {
        cov[i * 6] = 1.0;
    }
    for (i, j, r) in [(0, 1, 0.97), (2, 3, 0.25), (3, 4, 0.25)] {
        cov[i * 5 + j] = r;
        cov[j * 5 + i] = r;
    }
    let lower = [-2.49, -0.45, -12.0, -12.0, -12.0];
    let upper = [-0.5, 10.0, 12.0, 12.0, 12.0];
    let p = multivariate_normal_cdf(&lower, &upper, &cov);
    // Quadrature of the correlated pair; the remaining block omits at most 6 * Phi(-12).
    xsref::assert_close_atol(p, 0.026_703_540_478_567_5, 0.0, 1e-6, (lower, upper));
}

#[test]
fn test_multivariate_normal_cdf_nearly_singular_box() {
    let inf = f64::INFINITY;
    let mut cov = [0.0; 16];
    for i in 0..4 {
        cov[i * 5] = 1.0;
    }
    cov[6] = -0.999_999_999;
    cov[9] = cov[6];
    let p = multivariate_normal_cdf(&[-inf; 4], &[-0.5, 0.0, 0.0, 0.0], &cov);
    // Product of the bivariate orthant and the two independent marginals.
    xsref::assert_close(p, 1.098_027_301_080_756_5e-6, 1e-13, cov[6]);

    let r = -1.0 + 1.0 / (1_u64 << 30) as f64;
    let c = 1.0 / f64::from(1 << 17);
    let cov = [1.0, c, c, 0.125, c, 1.0, r, c, c, r, 1.0, c, 0.125, c, c, 1.0];
    let p = multivariate_normal_cdf(&[-inf; 4], &[-0.5, 0.0, 0.0, 0.0], &cov);
    // Arb: condition on the standardized sum of the anticorrelated pair.
    xsref::assert_close(p, 2.267_162_320_465_515e-6, 1e-3, (r, c));
}

#[test]
fn test_multivariate_normal_cdf_trivariate_tails() {
    let inf = f64::INFINITY;
    xsref::assert_cases(
        |(h, r)| multivariate_normal_cdf(&[-inf; 3], &[h; 3], &[1.0, r, r, r, 1.0, r, r, r, 1.0]),
        1e-3,
        &[
            ((-30.0, 0.5), 1.864_174_990_479_260_7e-298),
            ((-10.0, 0.5), 1.727_954_651_838_026e-36),
            ((-8.0, -0.25), 7.102_419_481_058_687e-89),
        ],
    );
}

#[test]
fn test_multivariate_normal_cdf_definiteness() {
    let inf = f64::INFINITY;
    let x = 3.0_f64.next_down();
    for (cov, expected) in [
        ([3.0, x, x, 3.0], 0.499_999_997_261_519_7),
        ([1.0, 1.0, 1.0, 1.0 + f64::EPSILON], 0.499_999_997_628_406_5),
    ] {
        let p = multivariate_normal_cdf(&[-inf; 2], &[0.0; 2], &cov);
        xsref::assert_close_atol(p, expected, 0.0, f64::EPSILON, cov);
    }
    assert!(multivariate_normal_cdf(&[-inf; 2], &[0.0; 2], &[2.0; 4]).is_nan());

    let x = -2.0_f64.next_down();
    let p = multivariate_normal_cdf(&[-inf; 2], &[1.0, -1.0], &[2.0, x, x, 2.0]);
    xsref::assert_close(p, 1.846_998_845_184_639e-9, 1e-6, x);

    // The Gram matrix of (1, 2), (1, 3), and (1, 5) has rank two.
    let mut cov = [5.0, 7.0, 11.0, 7.0, 10.0, 16.0, 11.0, 16.0, 26.0];
    assert!(multivariate_normal_cdf(&[-inf; 3], &[0.0; 3], &cov).is_nan());
    cov[0] = 5.0_f64.next_up();
    let p = multivariate_normal_cdf(&[-inf; 3], &[0.0; 3], &cov);
    let expected = 0.125
        + ((7.0 / 50.0_f64.sqrt()).asin()
            + (11.0 / 130.0_f64.sqrt()).asin()
            + (16.0 / 260.0_f64.sqrt()).asin())
            / (4.0 * PI);
    assert!((p - expected).abs() < 1e-14);

    let lo = [0.0, -inf, -inf, -inf];
    #[rustfmt::skip]
    let cov = [
        4.0 + 4.0 * f64::EPSILON, 0.0, 0.0, 2.0,
        0.0, 13.0, 8.0, 6.0,
        0.0, 8.0, 16.0, 0.0,
        2.0, 6.0, 0.0, 5.0,
    ];
    assert_eq!(multivariate_normal_cdf(&lo, &[0.0; 4], &cov), 0.0);

    let a = 2.0 + 2.0 * f64::EPSILON;
    #[rustfmt::skip]
    let cov = [
        a, 1.0, 1.0, 1.0,
        1.0, 1.0, 1.0, 0.0,
        1.0, 1.0, 2.0, 1.0,
        1.0, 0.0, 1.0, 2.0,
    ];
    assert_eq!(multivariate_normal_cdf(&lo, &[0.0; 4], &cov), 0.0);
    assert_eq!(multivariate_normal_cdf(&[-inf; 4], &[100.0; 4], &cov), 1.0);

    let r = 1.0 - f64::EPSILON / 2.0;
    let q = 2.0_f64.powi(-28);
    #[rustfmt::skip]
    let cov = [
        1.0, r, q, q,
        r, 1.0, -q, -q,
        q, -q, 1.0, r,
        q, -q, r, 1.0,
    ];
    assert_eq!(multivariate_normal_cdf(&[-inf; 4], &[100.0; 4], &cov), 1.0);
    assert_eq!(multivariate_normal_cdf(&lo, &[0.0; 4], &cov), 0.0);

    // The last Schur pivot is of order EPSILON^2.
    let t = 2.0_f64.powi(-26);
    let mut cov = [1.0 + f64::EPSILON, 0.0, t, 0.0, 1.0, r, t, r, 1.0];
    let lo = [0.0, -inf, -inf];
    assert_eq!(multivariate_normal_cdf(&lo, &[0.0; 3], &cov), 0.0);
    cov[0] = 1.0;
    assert!(multivariate_normal_cdf(&lo, &[0.0; 3], &cov).is_nan());

    // Both chains have final Schur pivot -2^-53. Rounding can make it positive in either precision.
    for (a, b, c, d, e, f, h) in
        [(10.0, 8.0, 8.0, 14.0, 16.0, 34.0, -8), (10.0, -1.0, 1.0, 23.0, -5.0, 61.0, -12)]
    {
        let q = 2.0_f64.powi(h);
        let v = 1.0 + q * q;
        #[rustfmt::skip]
        let cov = [
            a, b, d, 0.0, 0.0, 0.0,
            b, c, e, 0.0, 0.0, 0.0,
            d, e, f + q * q, q, 0.0, 0.0,
            0.0, 0.0, q, v, q, 0.0,
            0.0, 0.0, 0.0, q, v, q,
            0.0, 0.0, 0.0, 0.0, q, r,
        ];
        assert!(multivariate_normal_cdf(&[-inf; 6], &[100.0; 6], &cov).is_nan());
    }

    let n = 100_usize;
    let cov: Vec<_> = (0..n * n)
        .map(|k| 0.5_f64.powi(i32::try_from((k / n).abs_diff(k % n)).unwrap()))
        .collect();
    let mut lo = vec![-inf; n];
    let hi = vec![100.0; n];
    assert_eq!(multivariate_normal_cdf(&lo, &hi, &cov), 1.0);
    lo[0] = hi[0];
    assert_eq!(multivariate_normal_cdf(&lo, &hi, &cov), 0.0);

    let n = 96_usize;
    let cov: Vec<_> = (0..n * n)
        .map(|k| match (k / n).abs_diff(k % n) {
            0 => 1.0,
            1 => 0.375,
            _ => 0.0,
        })
        .collect();
    assert_eq!(multivariate_normal_cdf(&vec![-inf; n], &vec![100.0; n], &cov), 1.0);
}

#[test]
fn test_multivariate_normal_cdf_unbounded_dimensions() {
    let inf = f64::INFINITY;
    let n = 1024;
    let mut cov = vec![0.5; n * n];
    for i in 0..n {
        cov[i * n + i] = 1.0;
    }
    let lower = vec![-inf; n];
    let mut upper = vec![inf; n];
    assert_eq!(multivariate_normal_cdf(&lower, &upper, &cov), 1.0);
    upper[..2].fill(0.0);
    let p = multivariate_normal_cdf(&lower, &upper, &cov);
    xsref::assert_close_atol(p, 1.0 / 3.0, 0.0, f64::EPSILON, (n, &upper[..2]));
    upper[..210].fill(0.0);
    assert!(multivariate_normal_cdf(&lower, &upper, &cov).is_nan());
}

#[test]
fn test_multivariate_normal_cdf_domain() {
    let inf = f64::INFINITY;
    let valid = [1.0, 0.5, 0.5, 1.0];
    assert_eq!(multivariate_normal_cdf(&[-inf; 2], &[inf; 2], &valid), 1.0);
    assert_eq!(multivariate_normal_cdf(&[-inf; 2], &[-inf, 0.0], &valid), 0.0);
    assert_eq!(multivariate_normal_cdf(&[-inf, 2.0], &[inf, 2.0], &valid), 0.0);
    for p in [
        multivariate_normal_cdf(&[], &[], &[]),
        multivariate_normal_cdf(&[-inf], &[inf; 2], &valid),
        multivariate_normal_cdf(&[-inf; 2], &[inf; 2], &valid[..3]),
        multivariate_normal_cdf(&[-inf, f64::NAN], &[inf; 2], &valid),
        multivariate_normal_cdf(&[-inf, 1.0], &[inf, 0.0], &valid),
        multivariate_normal_cdf(&[-inf; 2], &[inf; 2], &[1.0, 0.5, 0.0, 1.0]),
        multivariate_normal_cdf(&[-inf; 2], &[inf; 2], &[1.0; 4]),
        multivariate_normal_cdf(
            &[-inf; 3],
            &[0.0; 3],
            &[1.0, -0.75, -0.75, -0.75, 1.0, -0.75, -0.75, -0.75, 1.0],
        ),
    ] {
        assert!(p.is_nan());
    }
}
