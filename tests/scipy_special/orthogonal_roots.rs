//! Partly translated from `scipy/special/tests/test_orthogonal.py` (scipy/scipy@7d279ba)

use core::f64::consts::{PI, SQRT_2};
use core::fmt::Debug;

type Rule = (Vec<f64>, Vec<f64>);

/// Like SciPy's `verify_gauss_quad`: the weights sum to `mu0`, and the rule integrates the
/// polynomials `p(k, x)` of degree `0 < k < 2n` that are orthogonal to 1 to (almost) 0, except
/// `p(n, x)`, which vanishes at the nodes
fn assert_gauss((x, w): Rule, p: impl Fn(i32, f64) -> f64, mu0: f64, rtol: f64) {
    assert!(mu0.is_finite());
    xsref::assert_close(w.iter().sum::<f64>(), mu0, rtol, "sum of the weights");
    let n = i32::try_from(x.len()).unwrap();
    for k in (1..2 * n).filter(|&k| k != n) {
        let terms = x.iter().zip(&w).map(|(&xi, wi)| wi * p(k, xi));
        let (sum, abs) = terms.fold((0.0, 0.0), |(s, a), t| (s + t, a + t.abs()));
        assert!(sum.abs() <= rtol * abs, "k = {k}: {sum:e} (sum of |terms| = {abs:e})");
    }
}

#[test]
fn test_roots_legendre() {
    // A&S Table 25.4
    let (x, w) = xsf::roots_legendre(3);
    let r = (3.0_f64 / 5.0).sqrt();
    xsref::assert_close(x.try_into().unwrap(), [-r, 0.0, r], 1e-15, 3);
    assert_rule_close(w, [5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0], 1e-15, 3);

    for n in [5, 50, 150] {
        assert_gauss(xsf::roots_legendre(n), xsf::eval_legendre, 2.0, 1e-13);
    }

    // Sturm bisection and Legendre derivatives (mpmath), near the endpoint and the center.
    for (n, i, xi, wi) in [
        (41, 2, -0.978_338_673_561_083_4, 0.015_644_938_407_818_59),
        (1000, 499, -0.001_570_010_480_083_193_8, 0.003_140_018_380_182_868),
    ] {
        let (x, w) = xsf::roots_legendre(n);
        xsref::assert_close([x[i], w[i]], [xi, wi], f64::EPSILON, (n, i));
    }
}

#[test]
fn test_roots_sh_legendre() {
    let p = |k, x| xsf::eval_sh_legendre(k, x);
    assert_gauss(xsf::roots_sh_legendre(25), p, 1.0, 1e-13);

    // Shift the Sturm root and halve the Legendre weight before rounding (mpmath).
    let (x, w) = xsf::roots_sh_legendre(1000);
    xsref::assert_close(
        [x[0], w[0]],
        [1.444_350_962_244_715_1e-6, 3.706_669_208_216_036e-6],
        f64::EPSILON,
        1000,
    );
    // (x + 1) / 2 would cancel near 0 (Arb).
    let (x, _) = xsf::roots_sh_legendre(2000);
    xsref::assert_close(x[0], 3.612_684_148_443_298e-7, 5e-15, 2000);
}

/// Asserts that the `N`-point rules agree, where `expected` is computed and must be finite
#[track_caller]
fn assert_same_rule<const N: usize>((x, w): Rule, (y, v): Rule, rtol: f64, input: impl Debug) {
    for (actual, expected) in [(x, y), (w, v)] {
        let expected: [f64; N] = expected.try_into().unwrap();
        assert!(expected.iter().all(|e| e.is_finite()));
        assert_rule_close(actual, expected, rtol, &input);
    }
}

/// Asserts that the `N` nodes or weights of a rule are `expected`, like [`xsref::assert_close`]
#[track_caller]
fn assert_rule_close<const N: usize>(
    actual: Vec<f64>,
    expected: [f64; N],
    rtol: f64,
    input: impl Debug,
) {
    xsref::assert_close(actual.try_into().unwrap(), expected, rtol, input);
}

fn assert_legendre_moments((x, w): &Rule, degree: i32) {
    assert_eq!(x.len(), w.len());
    assert!(x.windows(2).all(|pair| pair[0] < pair[1]));
    assert!(w.iter().all(|&wi| wi > 0.0));
    for k in 0..=degree {
        let expected = if k % 2 == 0 {
            2.0 / f64::from(k + 1)
        } else {
            0.0
        };
        let sum: f64 = x.iter().zip(w).map(|(xi, wi)| wi * xi.powi(k)).sum();
        assert!((sum - expected).abs() <= 2e-14, "k = {k}: {sum:e}, expected {expected:e}");
    }
}

#[test]
fn test_roots_legendre_lobatto() {
    let (x, w) = xsf::roots_legendre_lobatto(3);
    assert_eq!(x, [-1.0, 0.0, 1.0]);
    assert_rule_close(w, [1.0 / 3.0, 4.0 / 3.0, 1.0 / 3.0], 1e-15, 3);

    for n in [2, 3, 5, 16, 50] {
        let rule = xsf::roots_legendre_lobatto(n);
        let (x, w) = &rule;
        assert_eq!(x.len(), n);
        assert_eq!((x[0], x[n - 1]), (-1.0, 1.0));
        assert!(x.iter().copied().eq(x.iter().rev().map(|&xi| -xi)));
        assert!(w.iter().eq(w.iter().rev()));
        assert_legendre_moments(&rule, 2 * i32::try_from(n).expect("small n") - 3);
    }
}

#[test]
fn test_roots_legendre_radau() {
    let (x, w) = xsf::roots_legendre_radau(2);
    assert_rule_close(x, [-1.0, 1.0 / 3.0], 1e-15, 2);
    assert_rule_close(w, [0.5, 1.5], 1e-15, 2);

    for n in [1, 2, 5, 16, 50] {
        let rule = xsf::roots_legendre_radau(n);
        let x = &rule.0;
        assert_eq!(x.len(), n);
        assert_eq!(x[0], -1.0);
        assert!(x[n - 1] < 1.0);
        assert_legendre_moments(&rule, 2 * i32::try_from(n).expect("small n") - 2);
    }
}

#[test]
fn test_roots_legendre_endpoint_weights() {
    // At n = 1000, rounding the interior nodes loses bits in the endpoint factors (mpmath).
    let (_, lobatto) = xsf::roots_legendre_lobatto(1000);
    let (_, radau) = xsf::roots_legendre_radau(1000);
    xsref::assert_close(
        [lobatto[1], radau[1], radau[999]],
        [1.234_161_750_516_769_4e-5, 1.232_927_591_785_488e-5, 7.420_755_455_606_334e-6],
        f64::EPSILON,
        1000,
    );
}

#[test]
fn test_roots_jacobi() {
    // the example in the SciPy docs
    let (x, w) = xsf::roots_jacobi(3, 0.5, 0.5);
    let r = 0.5_f64.sqrt();
    xsref::assert_close_atol(x.try_into().unwrap(), [-r, 0.0, r], 0.0, 1e-15, (3, 0.5, 0.5));
    assert_rule_close(w, [PI / 8.0, PI / 4.0, PI / 8.0], 1e-15, (3, 0.5, 0.5));

    for (a, b) in [(-0.5, -0.75), (0.9, 2.0), (18.24, 27.3), (1.0, 658.0)] {
        let p = |k, x| xsf::eval_jacobi(k, a, b, x);
        let mu0 = (a + b + 1.0).exp2() * xsf::beta(a + 1.0, b + 1.0);
        assert_gauss(xsf::roots_jacobi(25, a, b), p, mu0, 1e-12);
    }

    // P_n^(0, 0) = P_n, and P_n^(a, a) is proportional to C_n^(a + 1/2)
    assert_eq!(xsf::roots_jacobi(6, 0.0, 0.0), xsf::roots_legendre(6));
    assert_eq!(xsf::roots_jacobi(6, 4.0, 4.0), xsf::roots_gegenbauer(6, 4.5));
}

#[test]
fn test_roots_jacobi_near_symmetry() {
    // Arb at 1024 bits with the exact binary64 parameters.
    let (x, w) = xsf::roots_jacobi(7, 0.0, 1e-60);
    assert_eq!(x[3], 1.044_897_959_183_673_5e-61);
    assert_eq!(w[3], 0.417_959_183_673_469_4);

    // Adjacent exponents outside the Legendre limit (Arb).
    let a = 1e-30_f64;
    let (x, _) = xsf::roots_jacobi(7, a, a.next_up());
    assert_eq!(x[3], 1.830_267_381_975_271_3e-47);

    // Arb at 2048 bits. The squared exponents underflow.
    let (x, w) = xsf::roots_jacobi(7, 1e-300, 0.0);
    assert_eq!(x[3], -1.044_897_959_183_673_6e-301);
    assert_eq!(w[3], 0.417_959_183_673_469_4);

    // Arb at 1280 bits. The square is normal but the middle node still needs the linear term.
    let (x, _) = xsf::roots_jacobi(5, 0.0, f64::MIN_POSITIVE.sqrt());
    assert_eq!(x[2], 2.121_483_585_763_614_4e-155);
}

#[test]
fn test_roots_jacobi_weights() {
    // Weights on both sides of 0 (mpmath)
    let (_, w) = xsf::roots_jacobi(100, 0.1, 2.2);
    xsref::assert_close(
        [w[0], w[24], w[74]],
        [1.009_261_311_657_879_8e-9, 0.001_680_372_439_717_426, 0.062_922_235_602_756_22],
        5e-15,
        (100, 0.1, 2.2),
    );

    // Arb at the exact binary64 parameters. The derivative and the total mass both matter.
    let (a, b) = (6.843, 2.304);
    let (_, w) = xsf::roots_jacobi(21, a, b);
    xsref::assert_close(
        [w[1], w[5]],
        [0.005_563_150_412_340_997, 0.235_079_595_305_655_75],
        f64::EPSILON,
        (21, a, b),
    );

    // The corresponding Gegenbauer parameter rounds to 2.
    let a = 1.5 + f64::EPSILON;
    let (_, w) = xsf::roots_jacobi(25, a, a);
    xsref::assert_close(w[0], 9.217_037_536_206_171e-5, f64::EPSILON, (25, a, a));
}

#[test]
fn test_roots_sh_jacobi() {
    let (a, b) = (0.5, -0.5);
    let p = |k, x| xsf::eval_sh_jacobi(k, a, b, x);
    assert_gauss(xsf::roots_sh_jacobi(25, a, b), p, PI / 2.0, 1e-13);

    // The total mass underflows.
    let (_, w) = xsf::roots_sh_jacobi(7, 1500.0, 1500.0);
    assert_eq!(w, [0.0; 7]);
}

#[test]
fn test_roots_gengegenbauer() {
    // Arb at the exact binary64 inputs. Rounding p - q shifts the last weight by 17 ulps.
    let (p, q) = (14.55, 5.803);
    let (_, w) = xsf::roots_gengegenbauer(56, p, q);
    xsref::assert_close(w[55], 3.623_739_953_755_158_3e-20, f64::EPSILON, (56, p, q));

    // G_n^(p, q) is proportional to P_n^*(p - q, q - 1)
    let (p, q) = (47.125, 0.25);
    let expected = xsf::roots_sh_jacobi(25, p - q, q - 1.0);
    assert_eq!(xsf::roots_gengegenbauer(25, p, q), expected);

    let (x, w) = xsf::roots_gengegenbauer(1, f64::INFINITY, 1.0);
    assert!(x[0].is_nan() && w[0].is_nan());
}

/// Both p - q and q - 1 round, so use Arb at the exact binary64 inputs for the full rule.
#[test]
#[rustfmt::skip]
fn test_roots_gengegenbauer_unrounded() {
    let (x, w) = xsf::roots_gengegenbauer(25, 47.1, 0.2);
    assert_eq!(x, [
        0.000_121_397_546_681_481_12, 0.002_433_885_541_406_183_6, 0.007_473_180_932_751_401,
        0.015_214_160_895_679_606, 0.025_627_205_181_704_443, 0.038_673_040_287_879_94,
        0.054_302_796_277_322_755, 0.072_458_361_800_444_08, 0.093_072_869_465_468_4,
        0.116_071_307_585_099_95, 0.141_371_280_048_155_6, 0.168_883_951_963_722_94,
        0.198_515_239_565_054_6, 0.230_167_335_513_898_15, 0.263_740_714_834_270_36,
        0.299_136_859_991_911_2, 0.336_262_111_611_660_75, 0.375_033_369_358_680_7,
        0.415_387_007_037_754_6, 0.457_293_750_680_651_4, 0.500_785_559_692_930_4,
        0.546_009_389_393_078_4, 0.593_350_798_121_607_8, 0.643_785_305_468_230_5,
        0.700_354_615_480_749_2,
    ]);
    assert_eq!(w, [
        1.249_319_390_128_499_6, 0.404_822_685_645_582, 0.226_047_493_769_016_4,
        0.125_935_723_304_864_38, 0.065_132_540_046_960_27, 0.030_442_599_632_125_898,
        0.012_673_079_729_279_458, 0.004_651_556_186_868_313, 0.001_492_567_363_509_286_9,
        0.000_415_286_930_149_639_9, 9.934_456_132_823_196e-5, 2.024_164_175_614_551_4e-5,
        3.475_360_576_053_849e-6, 4.965_483_246_839_477e-7, 5.816_113_329_956_686e-8,
        5.484_251_795_679_453e-9, 4.070_376_434_484_267e-10, 2.311_024_036_831_110_6e-11,
        9.672_516_870_298_554e-13, 2.839_409_422_893_281_2e-14, 5.451_800_456_762_152e-16,
        6.169_712_025_562_440_5e-18, 3.473_535_427_608_696e-20, 7.073_167_093_541_054e-23,
        2.352_826_713_127_675e-26,
    ]);
}

/// Arb
#[test]
fn test_roots_jacobi_accuracy() {
    // the two outer nodes have nearly all of the weight
    let (x, w) = xsf::roots_gegenbauer(1000, -0.499);
    let expected = [0.555_814_937_329_122_9, 0.003_779_596_634_525_793];
    xsref::assert_close([x[687], w[687]], expected, f64::EPSILON, (1000, -0.499));

    let (_, w) = xsf::roots_jacobi(5, 1e4, 1e4);
    xsref::assert_close(w[4], 1.996_678_484_379_311e-4, f64::EPSILON, (5, 1e4, 1e4));

    // about 1.8e300295
    let (_, w) = xsf::roots_jacobi(500, 1e6, -0.999);
    assert_eq!(w[486], f64::INFINITY);

    // q - 1 rounds
    let (x, w) = xsf::roots_gengegenbauer(3, 0.5, 1e-10);
    let expected = [9.523_809_524_217_687e-12, 9_999_999_997.914_865];
    xsref::assert_close([x[0], w[0]], expected, 4.0 * f64::EPSILON, (3, 0.5, 1e-10));
}

/// Parameters near the ends of their domains (Arb)
#[test]
fn test_roots_jacobi_extreme() {
    // Only one exponent is subnormal.
    let (x, w) = xsf::roots_jacobi(7, f64::from_bits(1), 0.5);
    assert_eq!(x[3], 0.049_562_099_018_031);
    assert_eq!(w[3], 0.414_330_897_632_554);

    // The last root is close enough to 1 to need iterated refinement.
    let a = -1.0 + f64::EPSILON.sqrt();
    let (x, w) = xsf::roots_jacobi(7, a, 0.5);
    assert_eq!(x[6], 0.999_999_999_432_336_8);
    xsref::assert_close(w[6], 94_906_261.469_336_32, 2.0 * f64::EPSILON, (7, a, 0.5));

    // The last root rounds to 1 but its weight is finite.
    let a = -1.0 + f64::EPSILON;
    let (x, w) = xsf::roots_jacobi(7, a, 0.5);
    assert_eq!(x[6], 1.0);
    xsref::assert_close(w[6], 6_369_051_672_525_768.0, f64::EPSILON, (7, a, 0.5));

    // The reciprocal of the squared slope overflows before normalization. The weight is about
    // e^592, so libm rounding in its logarithm is amplified 592 times (1.2e-14 on macOS).
    let (_, w) = xsf::roots_jacobi(600, 1000.0, 10.0);
    xsref::assert_close(w[0], 1.374_776_024_881_721e257, 1e-13, (600, 1000.0, 10.0));

    // the recurrence coefficients would cancel
    let (n, a, b) = (3, -0.999_999_999_999, -0.999_999_999_9);
    let (x, w) = xsf::roots_jacobi(n, a, b);
    let desired = [-0.999_999_999_966_666_7, 4.125_001_266_302_403e-11, 0.999_999_999_999_666_7];
    xsref::assert_close_atol(x.try_into().unwrap(), desired, 0.0, 1e-15, (n, a, b));
    let desired = [4_999_999_585.981_552, 1.333_333_333_292_010_5, 500_011_061_139.089_5];
    assert_rule_close(w, desired, 1e-14, (n, a, b));

    // the largest node rounds to 1
    let (n, a, b) = (2, -0.999_999_999_999_999_9, 0.0);
    let (_, w) = xsf::roots_jacobi(n, a, b);
    assert_rule_close(w, [1.125, 9_007_199_254_740_992.0], 1e-15, (n, a, b));

    // 2^(alpha + beta + 1) would overflow
    let (n, a, b) = (1, 1024.0, 0.0);
    let (x, w) = xsf::roots_sh_jacobi(n, a, b);
    assert_rule_close(x, [1.0 / 1026.0], 1e-13, (n, a, b));
    assert_rule_close(w, [1.0 / 1025.0], 1e-15, (n, a, b));
    // the largest weight overflows, but mu0 = 2^1035 / 1035 would overflow for all
    let (n, a, b) = (2, 1034.0, 0.0);
    let (_, w) = xsf::roots_jacobi(n, a, b);
    assert_rule_close(w, [f64::INFINITY, 5.227_583_763_348_631e307], 1e-15, (n, a, b));
    // mu0 = 2^(1000 - 2e-8) B(1001, 2e-8) overflows, since B(1001, 2e-8) ~ 5e7
    let (n, a, b) = (2, 1000.0, -0.999_999_98);
    let (_, w) = xsf::roots_jacobi(n, a, b);
    xsref::assert_close(w[1], 2.686_802_069_732_627e300, 1e-13, (n, a, b));
    let (n, a, b) = (3, 1500.0, 0.0);
    let (_, w) = xsf::roots_sh_jacobi(n, a, b);
    let desired = [4.732_855_623_184_923e-4, 1.859_542_816_943_685e-4, 6.982_674_308_258_493e-6];
    assert_rule_close(w, desired, 1e-14, (n, a, b));

    // ln(mu0) = 19001 ln(2) + betaln(10001, 9001) would cancel
    let (n, a, b) = (1, 10_000.0, 9_000.0);
    let (_, w) = xsf::roots_jacobi(n, a, b);
    assert_rule_close(w, [4_933_761_225.304_621], 1e-14, (n, a, b));

    // a root within 2e-14 of -1 needs more Newton steps; 2e-12 covers eigenvalues and f/df off
    // by 8 ulps
    let (n, a, b) = (2000, -0.999_999_98, -0.999_999_97);
    let (_, w) = xsf::roots_jacobi(n, a, b);
    xsref::assert_close(w[0], 16_666_659.794_355_836, 2e-12, (n, a, b));

    // C_n^(alpha + 1/2) would cancel
    let (n, a) = (3, -0.999_999_999_999_999_9);
    let (x, w) = xsf::roots_jacobi(n, a, a);
    assert_eq!(x, [-1.0, 0.0, 1.0]);
    let desired = [4_503_599_627_370_496.0, 4.0 / 3.0, 4_503_599_627_370_496.0];
    assert_rule_close(w, desired, 1e-15, (n, a, a));

    // the smallest node of `roots_jacobi` rounds to -1
    let (n, a, b) = (1, 10.0, -0.999_999_999_999_999_9);
    let (x, w) = xsf::roots_sh_jacobi(n, a, b);
    assert_rule_close(x, [1.009_293_658_750_142_3e-17], 1e-15, (n, a, b));
    assert_rule_close(w, [9_007_199_254_740_989.0], 1e-15, (n, a, b));
    let (n, a, b) = (4, 10.0, -0.999_999_999_999_999_9);
    let (x, _) = xsf::roots_sh_jacobi(n, a, b);
    xsref::assert_close(x[0], 1.982_541_115_402_065e-18, 1e-15, (n, a, b));
}

#[test]
fn test_roots_gegenbauer() {
    for alpha in [-0.25, 0.1, 10.0, 170.5, 512.5] {
        let p = |k, x| xsf::eval_gegenbauer(k, alpha, x);
        let mu0 = xsf::beta(0.5, alpha + 0.5);
        assert_gauss(xsf::roots_gegenbauer(25, alpha), p, mu0, 1e-12);
    }

    // Arb at the exact binary64 parameter. Rounding in `hypot` can shift w[0] by several ulp.
    let (_, w) = xsf::roots_gegenbauer(4, 3.551_408_077_227_513_6);
    xsref::assert_close(w[0], 0.075_398_172_252_082_97, 6.0 * f64::EPSILON, 4);
    let (_, w) = xsf::roots_gegenbauer(100, 0.501);
    xsref::assert_close(
        [w[1], w[25]],
        [0.001_699_951_108_706_856_1, 0.022_516_412_865_988_388],
        f64::EPSILON,
        (100, 0.501),
    );

    // The Gegenbauer nodes remain finite even when the weights are NaN. Arb; the node is off by
    // about 6 ulp with the glibc and macOS libm on CI.
    let (x, _) = xsf::roots_gegenbauer(200, 1e4);
    xsref::assert_close(x[0], -0.190_670_104_038_691_97, 1e-14, (200, 1e4));

    // the limit alpha -> 0
    assert_eq!(xsf::roots_gegenbauer(5, 0.0), xsf::roots_chebyshev_t(5));
    let (rule, expected) = (xsf::roots_gegenbauer(2, 1e-16), xsf::roots_chebyshev_t(2));
    assert_same_rule::<2>(rule, expected, 1e-15, (2, 1e-16));
    // The unscaled Gegenbauer slope would underflow when squared.
    let rule = xsf::roots_gegenbauer(65, 1e-160);
    assert_same_rule::<65>(rule, xsf::roots_chebyshev_t(65), 1e-15, (65, 1e-160));
    let (x, w) = xsf::roots_gegenbauer(1, 1e-20);
    assert_eq!(x, [0.0]);
    assert_rule_close(w, [PI], 1e-15, (1, 1e-20));
    // `C_n` would underflow
    assert_eq!(xsf::roots_gegenbauer(3, 1e-310), xsf::roots_chebyshev_t(3));

    // The two outer roots round to the endpoints. These weights follow from
    // the exact second moment and the zeros of C_3 at this alpha.
    let alpha = -0.499_999_999_999_999_94;
    let (x, w) = xsf::roots_gegenbauer(3, alpha);
    xsref::assert_close_atol(x.try_into().unwrap(), [-1.0, 0.0, 1.0], 0.0, 1e-15, (3, alpha));
    assert_rule_close(w, [2f64.powi(53), 4.0 / 3.0, 2f64.powi(53)], 1e-15, (3, alpha));
}

#[test]
fn test_roots_gegenbauer_weights_near_minus_half() {
    // Eigenvalues and first eigenvector components of the exact Jacobi matrix.
    let alpha = -0.499_999_999_999_999_83;
    let (x, w) = xsf::roots_gegenbauer(2, alpha);
    assert_rule_close(x, [-0.999_999_999_999_999_9, 0.999_999_999_999_999_9], 1e-15, (2, alpha));
    assert_rule_close(w, [3.002_399_751_580_331_5e15; 2], 1e-14, (2, alpha));

    let (x, w) = xsf::roots_gegenbauer(4, alpha);
    let inner = 0.447_213_595_499_957_9;
    assert_rule_close(x, [-1.0, -inner, inner, 1.0], 1e-15, (4, alpha));
    let outer_weight = 3.002_399_751_580_330_5e15;
    let inner_weight = 1.041_666_666_666_666_5;
    let desired = [outer_weight, inner_weight, inner_weight, outer_weight];
    assert_rule_close(w, desired, 1e-14, (4, alpha));
}

#[test]
fn test_roots_chebyshev_t() {
    assert_gauss(xsf::roots_chebyshev_t(25), xsf::eval_chebyshev_t, PI, 1e-14);

    // test_chebyt_symmetry
    let (x, _) = xsf::roots_chebyshev_t(21);
    let neg: Vec<f64> = x[..10].iter().rev().map(|x| -x).collect();
    assert_eq!(x[11..], neg);
    assert_eq!(x[10], 0.0);
}

#[test]
#[should_panic(expected = "n must be a positive integer")]
fn test_roots_legendre_n_zero() {
    let _ = xsf::roots_legendre(0);
}

#[test]
#[should_panic(expected = "n must be at least two")]
fn test_roots_legendre_lobatto_n_zero() {
    let _ = xsf::roots_legendre_lobatto(0);
}

#[test]
#[should_panic(expected = "n must be at least two")]
fn test_roots_legendre_lobatto_n_one() {
    let _ = xsf::roots_legendre_lobatto(1);
}

#[test]
#[should_panic(expected = "n must be a positive integer")]
fn test_roots_legendre_radau_n_zero() {
    let _ = xsf::roots_legendre_radau(0);
}

#[test]
#[should_panic(expected = "alpha and beta must be greater than -1")]
fn test_roots_jacobi_beta_invalid() {
    let _ = xsf::roots_jacobi(3, 1.0, -2.0);
}

#[test]
#[should_panic(expected = "(p - q) must be greater than -1, and q must be greater than 0")]
fn test_roots_gengegenbauer_q_invalid() {
    let _ = xsf::roots_gengegenbauer(3, 2.0, -1.0);
}

#[test]
#[should_panic(expected = "alpha and beta must be greater than -1")]
fn test_roots_gengegenbauer_q_tiny() {
    // q - 1 rounds to -1
    let _ = xsf::roots_gengegenbauer(1, 0.0, 1e-20);
}

#[test]
#[should_panic(expected = "alpha must be greater than -0.5")]
fn test_roots_gegenbauer_alpha_invalid() {
    let _ = xsf::roots_gegenbauer(3, -0.75);
}

#[test]
fn test_roots_chebyshev() {
    let p = |k, x| xsf::eval_chebyshev_u(k, x);
    assert_gauss(xsf::roots_chebyshev_u(25), p, PI / 2.0, 1e-14);
    let p = |k, x| xsf::eval_chebyshev_c(k, x);
    assert_gauss(xsf::roots_chebyshev_c(25), p, 2.0 * PI, 1e-14);
    let p = |k, x| xsf::eval_chebyshev_s(k, x);
    assert_gauss(xsf::roots_chebyshev_s(25), p, PI, 1e-14);
    let p = |k, x| xsf::eval_sh_chebyshev_t(k, x);
    assert_gauss(xsf::roots_sh_chebyshev_t(25), p, PI, 1e-14);
    let p = |k, x| xsf::eval_sh_chebyshev_u(k, x);
    assert_gauss(xsf::roots_sh_chebyshev_u(25), p, PI / 8.0, 1e-14);

    // (1 + x) / 2 would cancel near 0 (Arb)
    let (x, _) = xsf::roots_sh_chebyshev_t(2000);
    xsref::assert_close(x[0], 1.542_125_608_398_492_6e-7, 1e-15, 2000);
    let (x, _) = xsf::roots_sh_chebyshev_u(2000);
    xsref::assert_close(x[0], 6.162_337_605_410_999e-7, 1e-15, 2000);

    // U_3 = 8x^3 - 4x has the roots 0 and +-1/sqrt(2)
    let (x, w) = xsf::roots_chebyshev_u(3);
    let r = 0.5_f64.sqrt();
    xsref::assert_close(x.try_into().unwrap(), [-r, 0.0, r], 1e-15, 3);
    assert_rule_close(w, [PI / 8.0, PI / 4.0, PI / 8.0], 1e-15, 3);
}

#[test]
fn test_roots_laguerre() {
    for alpha in [-0.5, 0.1, 10.0, 50.0] {
        let p = |k, x| xsf::eval_genlaguerre(k, alpha, x);
        let mu0 = xsf::gamma(alpha + 1.0);
        assert_gauss(xsf::roots_genlaguerre(25, alpha), p, mu0, 1e-12);
    }
    assert_eq!(xsf::roots_laguerre(5), xsf::roots_genlaguerre(5, 0.0));
    assert_eq!(xsf::roots_genlaguerre(1, 2.0), (vec![3.0], vec![2.0]));

    // the derivative would cancel (Arb)
    let alpha = -0.999_999_999_999_999_9;
    let (_, w) = xsf::roots_genlaguerre(2, alpha);
    assert_rule_close(w, [9_007_199_254_740_991.0, 0.25], 1e-15, (2, alpha));
    let weights = |alpha| <[f64; 2]>::try_from(xsf::roots_genlaguerre(2, alpha).1).unwrap();
    xsref::assert_cases(
        weights,
        1e-14,
        &[
            // mu0 / sum(w) would overflow (Arb)
            (170.0, [3.905_394_184_064_997e306, 3.352_021_431_243_001_6e306]),
            // mu0 = gamma(alpha + 1) would overflow (Arb)
            (170.7, [1.427_030_187_170_566_4e308, 1.225_209_102_672_075_3e308]),
        ],
    );
    // mu0 / 2^alpha would also overflow (Arb)
    let (_, w) = xsf::roots_genlaguerre(200, 220.0);
    xsref::assert_close(w[199], 1.603_580_611_056_378_5e171, 1e-13, (200, 220.0));
}

#[test]
fn test_roots_genlaguerre_large_alpha() {
    // The polynomials overflow at these nodes (Arb).
    let (_, w) = xsf::roots_genlaguerre(500, 300.0);
    let expected = [f64::INFINITY, 2.499_902_455_673_32e293, 1.376_816_517_618_23e-71];
    xsref::assert_close([w[0], w[419], w[499]], expected, 1e-13, (500, 300.0));
}

#[test]
fn test_roots_genlaguerre_weights() {
    // weights that are sensitive to the rounding of the nodes, and first weights (Arb)
    for (n, alpha, i, xi, wi) in [
        (60, 0.0, 48, 116.327_878_897_531_33, 1.823_139_638_581_436_7e-50),
        (200, 0.0, 185, 568.608_694_109_180_3, 1.116_635_763_613_012_1e-246),
        (1000, 0.0, 0, 0.001_445_074_067_541_512_3, 0.003_703_171_934_719_189),
        (1000, 0.0, 135, 45.620_238_445_815_26, 1.038_703_344_425_194_8e-20),
        (1000, 50.0, 91, 32.270_382_265_800_116, 1.504_279_828_400_419_2e61),
        (1000, 300.0, 781, 2_221.080_825_394_815_3, 1.422_262_008_856_599_4e40),
        // the derivatives at the zeros grow beyond 1e308
        (10_000, 0.0, 0, 0.000_144_572_420_566_582_33, 0.000_370_965_883_021_778_1),
    ] {
        let (x, w) = xsf::roots_genlaguerre(n, alpha);
        xsref::assert_close([x[i], w[i]], [xi, wi], 2.0 * f64::EPSILON, (n, alpha, i));
    }
}

#[test]
fn test_roots_hermite() {
    let sqrt_pi = PI.sqrt();
    let p = |k, x| xsf::eval_hermite_h(k as u32, x);
    assert_gauss(xsf::roots_hermite_h(25), p, sqrt_pi, 1e-12);
    let p = |k, x| xsf::eval_hermite_he(k as u32, x);
    assert_gauss(xsf::roots_hermite_he(25), p, (2.0 * PI).sqrt(), 1e-12);
}

#[test]
fn test_roots_hermite_weights() {
    // the outermost weight and one next to 0 (Arb)
    let (x, w) = xsf::roots_hermite_h(200);
    xsref::assert_close(
        [x[99], w[99], w[0]],
        [-0.078_441_903_917_420_8, 0.155_922_242_330_101_55, 2.229_093_496_280_628e-163],
        4.0 * f64::EPSILON,
        200,
    );
}

#[test]
fn test_roots_hermite_asy() {
    for n in [151, 300, 301, 2000] {
        let (x, w) = xsf::roots_hermite_h(n);
        xsref::assert_close(w.iter().sum::<f64>(), PI.sqrt(), 1e-15, n);

        // the normalized Hermite functions `psi_k(x) = H_k(x) e^(-x^2 / 2) / sqrt(2^k k! sqrt(pi))`
        // of degree `n` vanish at the nodes
        for xi in x {
            let (mut p0, mut p1) = (0.0, PI.powf(-0.25) * (-xi * xi / 2.0).exp());
            for k in 1..=n {
                let k = k as f64;
                (p0, p1) = (p1, (2.0 / k).sqrt() * xi * p1 - ((k - 1.0) / k).sqrt() * p0);
            }
            xsref::assert_close_atol(p1, 0.0, 0.0, 1e-12, (n, xi));
        }
    }

    // He_n(x) = 2^(-n/2) H_n(x / sqrt(2))
    let (y, v) = xsf::roots_hermite_h(200);
    let scaled = |t: Vec<f64>| t.into_iter().map(|t| t * SQRT_2).collect();
    assert_same_rule::<200>(xsf::roots_hermite_he(200), (scaled(y), scaled(v)), 1e-15, 200);
}

#[test]
#[should_panic(expected = "alpha must be greater than -1")]
fn test_roots_genlaguerre_alpha_invalid() {
    let _ = xsf::roots_genlaguerre(3, -1.1);
}

#[test]
fn test_roots_genlaguerre_alpha_infinite() {
    // Must not overflow the stack.
    let (x, w) = xsf::roots_genlaguerre(3, f64::INFINITY);
    assert!(x.iter().chain(&w).all(|v| v.is_nan()));
}

#[test]
fn test_roots_overflowing_polynomials() {
    // Arb (Christoffel function). The monic polynomials under- or overflow at the roots.
    let (_, w) = xsf::roots_gegenbauer(500, 1500.0);
    xsref::assert_close(w[250], 0.002_368_794_604_411_319, 1e-15, 500);
    // the sum of the weights overflows
    let (_, w) = xsf::roots_jacobi(500, 1500.0, 200.0);
    xsref::assert_close(w[499], 4.975_502_126_603_465e-269, 1e-15, 500);
    // the roots need a second Newton step
    let (_, w) = xsf::roots_jacobi(500, 1300.0, 0.5);
    xsref::assert_close(w[499], 1.027_259_152_824_580_5e-240, 1e-15, 500);
    // all weights underflow
    let (_, w) = xsf::roots_sh_jacobi(500, 1500.0, 1500.0);
    assert!(w.iter().all(|&w| w == 0.0));
}

/// Arb
#[test]
fn test_roots_jacobi_branches() {
    // nearly equal exponents: the middle node is next to 0
    let (x, _) = xsf::roots_jacobi(47, 0.0, 1e-9);
    xsref::assert_close(x[23], 1.653_378_240_562_906_6e-11, 4.0 * f64::EPSILON, (47, 0.0, 1e-9));

    // p_2 cancels in the recurrence
    let (x, w) = xsf::roots_jacobi(6, 1e15, 1e15);
    let expected = [-4.224_325_684_110_121e-8, 4.966_904_781_994_819e-9];
    xsref::assert_close([x[1], w[1]], expected, 8.0 * f64::EPSILON, (6, 1e15, 1e15));

    // p_2 cancels next to the end with the smaller exponent
    let (x, w) = xsf::roots_sh_jacobi(3, 1e14, 0.0);
    let expected = [6.289_945_082_937_062e-14, 1.038_925_650_158_740_6e-16];
    xsref::assert_close([x[2], w[2]], expected, 8.0 * f64::EPSILON, (3, 1e14, 0.0));

    // alpha + 1/2 rounds in the mass
    let (_, w) = xsf::roots_gegenbauer(1, 255.9);
    xsref::assert_close(w[0], 0.110_745_898_964_683_3, 2.0 * f64::EPSILON, (1, 255.9));

    // the mass is about 2^(10^15)
    let (_, w) = xsf::roots_jacobi(1, -0.999, 1e15);
    assert_eq!(w[0], f64::INFINITY);
}
