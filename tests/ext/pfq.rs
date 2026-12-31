use core::f64::consts::PI;
use xsf::{hyp0f0, hyp0f1, hyp0f2, hyp1f0, hyp1f1, hyp1f2, hyp2f0, hyp2f1, hyp2f2, hyp3f2, hyppfq};

use crate::DENORM_MIN;

fn hyp3f2_at(([a1, a2, a3], [b1, b2], z): ([f64; 3], [f64; 2], f64)) -> f64 {
    hyp3f2(a1, a2, a3, b1, b2, z)
}

/// `hyp3f2_at(input)`, after asserting that it is not NaN and that `hyppfq` has the same bits
fn hyp3f2_and_hyppfq(input @ (a, b, z): ([f64; 3], [f64; 2], f64)) -> f64 {
    let y = hyp3f2_at(input);
    assert!(!y.is_nan(), "{input:?}");
    xsref::assert_close(hyppfq(a, b, z).unwrap(), y, 0.0, input);
    y
}

#[test]
fn test_hyp3f2_series() {
    // mpmath references, cross-checked with Arb
    xsref::assert_cases(
        hyp3f2_at,
        1e-13,
        &[
            (([1.0, 1.0, 1.0], [2.0, 2.0], 0.5), 1.164_481_052_930_025),
            (([0.5, 1.5, 2.5], [3.25, 4.75], -0.75), 0.923_404_451_082_218),
            (([-0.3, 2.2, 12.5], [0.7, -3.4], 0.6), -11_935_539_783.064_94),
            (([30.5, 0.25, -1.75], [20.25, 8.5], 0.95), 0.931_616_739_208_828_7),
            (([1.5, 2.5, 3.5], [-0.5, 6.0], -0.125), 1.256_376_554_812_066),
        ],
    );
    // the parts of the error estimate would overflow (Arb)
    let y = hyp3f2(2.0, 1.0, 900.2, 4.5, 350.2, 0.8);
    assert!(y.is_nan() || (y / 3.717_681_528_889_451e152 - 1.0).abs() < 1e-13);
}

#[test]
fn test_hyp3f2_slow_series_near_one() {
    // Arb references for the slow-convergence cases in #1469.
    xsref::assert_cases(
        hyp3f2_at,
        1e-13,
        &[
            (
                (
                    [
                        -0.328_352_539_395_186_16,
                        -26.625_768_395_152_62,
                        -0.001_354_555_310_257_986_3,
                    ],
                    [-38.757_165_091_415_82, -0.018_619_538_701_791_42],
                    0.996_910_993_942_903_7,
                ),
                -9.574_487_125_974_66e16,
            ),
            (
                (
                    [94.732_756_142_667_71, 0.012_403_187_554_002_115, 33.331_549_762_475_966],
                    [-0.001_477_817_023_524_852, -0.026_592_509_218_007_1],
                    0.991_391_382_662_632_4,
                ),
                1.697_607_668_440_891e299,
            ),
        ],
    );
}

#[test]
fn test_hyp3f2_clausen_near_one() {
    // Arb complete elliptic K at (1 - sqrt(1 - z)) / 2.
    for (z, expected) in [(0.999_999_99, 1.393_140_271_918_224_9), (1.0, 1.393_203_929_685_676_9)] {
        let (a, b) = ([0.5; 3], [1.0; 2]);
        xsref::assert_cases(hyp3f2_at, 1e-13, &[((a, b, z), expected)]);
        assert!((hyppfq(a, b, z).unwrap() - expected).abs() < 1e-14);
    }
    // Two lowered upper parameters in the rank-one Gaussian distance covariance
    // (Dueck et al., Corollary 3.2). References from the positive defining series.
    for (z, expected) in [(0.999_999, 1.132_953_662_005_263_2), (1.0, 1.132_953_807_455_845)] {
        for a in [[0.5, -0.5, -0.5], [-0.5, 0.5, -0.5], [-0.5, -0.5, 0.5]] {
            let y = hyp3f2_and_hyppfq((a, [1.0; 2], z));
            assert!((y - expected).abs() <= 2e-15);
        }
    }
    // Arb on the Clausen square at the original argument.
    let (a, b) = ([2.5, 3.25, 2.875], [5.75, 3.375]);
    let expected = 27.908_323_339_537_848;
    xsref::assert_cases(hyp3f2_at, 1e-13, &[((a, b, 0.999_999_99), expected)]);
    xsref::assert_close(hyppfq(a, b, 0.999_999_99).unwrap(), expected, 9e-15, (a, b));
}

#[test]
fn test_hyp3f2_polynomial() {
    // mpmath references, cross-checked with Arb
    xsref::assert_cases(
        hyp3f2_at,
        1e-13,
        &[
            (([-4.0, 2.5, 3.25], [0.75, -6.5], 12.5), 355_339.477_100_550_95),
            (([-25.0, 10.5, 0.1], [30.25, 1.5], -3.0), 5_267_612.739_117_058),
            // terminates before the zero of (b_1)_n
            (([-3.0, -7.0, 1.5], [-5.0, 2.5], -40.0), 79_088.466_666_666_66),
        ],
    );
    xsref::assert_cases(hyp3f2_at, 0.0, &[(([0.0, 2.5, 3.5], [-1.0, 2.0], 0.75), 1.0)]);
}

#[test]
fn test_hyp3f2_legendre_square() {
    // Exact binary64 arguments evaluated with high-precision Legendre polynomials.
    let cases = [
        (([-64.0, 65.0, 0.5], [1.0; 2], 0.8), 4.115_612_815_518_15e-5),
        (([-64.0, 65.0, 0.5], [1.0; 2], 0.760_484_561_072_041_1), 6.462_907_492_322_526e-19),
        (([-64.0, 65.0, 0.5], [1.0; 2], 1.0), 0.009_869_777_480_259_175),
        (([-65.0, 66.0, 0.5], [1.0; 2], 1.0 - f64::EPSILON / 2.0), 4.629_608_902_249_992e-15),
    ];
    xsref::assert_cases(hyp3f2_at, 9e-14, &cases);
    xsref::assert_cases(|(a, b, z)| hyppfq(a, b, z).unwrap(), 9e-14, &cases);
    let (a, b) = ([-65.0, 66.0, 0.5], [1.0; 2]);
    assert_eq!(hyp3f2_at((a, b, 1.0)), 0.0);
    assert_eq!(hyppfq(a, b, 1.0), Some(0.0));
}

#[test]
fn test_hyp3f2_cancels_to_1f0() {
    // 1F0(a;;2) = (1 - 2)^-a, also past the radius of convergence
    xsref::assert_cases(
        hyp3f2_at,
        0.0,
        &[(([2.0, 2.0, 3.0], [2.0, 3.0], 2.0), 1.0), (([3.0, 2.0, 3.0], [2.0, 3.0], 2.0), -1.0)],
    );
}

#[test]
fn test_hyp3f2_cancels_to_2f1() {
    // 2F1(2, 2; 1; z) = (1 + z) / (1 - z)^3, also past the radius of convergence
    xsref::assert_cases(hyp3f2_and_hyppfq, 0.0, &[(([2.0, 2.0, 3.0], [1.0, 3.0], 2.0), -3.0)]);
    xsref::assert_cases(hyppfq_at, 0.0, &[((&[2.0, 2.0], &[1.0], 2.0), -3.0)]);
    xsref::assert_cases(
        hyp3f2_at,
        1e-13,
        &[
            // 2F1(5/2, 1; 3/2; z) = (1 - z/3) / (1 - z)^2
            (([1.0, 2.5, 1.0], [1.0, 1.5], 10.0), -7.0 / 243.0),
            // Full-rank Gaussian distance covariance in two dimensions (Dueck et al.,
            // Corollary 3.2). Arb reference for the reduced Gauss function.
            (([-0.5, -0.5, 1.0], [1.0, 1.0], 0.999_999), 1.273_239_226_425_837),
            // Euler's transformation leaves a degree-six polynomial.
            (([16.5, -40.25, 7.0], [10.5, 7.0], 0.75), 9.914_080_408_384_09e-20),
            // The series cancels for these large parameters (Arb).
            (([14.7, 29.8, 9.0], [-15.2, 9.0], -0.4), -1_455.804_753_995_914),
            (([-42.3, 33.9, 9.0], [1.36, 9.0], 0.8), 1.432_556_314_799_242_2e-5),
        ],
    );
    // F(1,1;2;z) = -log(1-z)/z.
    let z = 1.0 - 2.0_f64.powi(-40);
    let expected = -(-z).ln_1p() / z;
    assert!(expected.is_finite());
    xsref::assert_cases(hyp3f2_at, 1e-13, &[(([1.0, 7.0, 1.0], [7.0, 2.0], z), expected)]);
    xsref::assert_cases(
        hyp3f2_at,
        1e-13,
        &[
            // Terminating Hahn polynomial, from the exact rational sum.
            (([-32.0, 36.25, -32.0], [4.0, -32.0], 1.0), 0.000_402_866_243_889_239_3),
            (
                ([-32.0, 36.25, -32.0], [4.0, -32.0], 1.0f64.next_down()),
                0.000_402_866_243_889_197_8,
            ),
            (([-32.0, 36.25, -32.0], [4.0, -32.0], 1.0f64.next_up()), 0.000_402_866_243_889_322_3),
            // Other terminating reductions, from the exact rational sums.
            (([-5.0, -60.0, 48.5], [-16.75, -5.0], 1.0), -9.020_867_640_595_778e23),
            (
                ([-62.0, 51.25, -62.0], [-62.0, 33.75], 0.546_393_812_610_010_3),
                -1.368_298_352_557_203e-25,
            ),
            (
                ([20.75, -44.0, -44.0], [-44.0, 13.25], 1.000_000_000_000_073_5),
                1.277_819_349_241_632_3e-22,
            ),
        ],
    );
    // complex, where `hyp2f1` is +inf
    assert!(hyp3f2(1.75, 3.0, 4.0, 2.0, 4.0, 2.0).is_nan());
    assert!(hyppfq([1.75, 3.0], [2.0], 2.0).is_some_and(f64::is_nan));
    // complex, with c - a = -5 + 2^-51 (Arb: imaginary part -1.7e-13), which `hyp2f1` rounds
    let (a, c, z) = (-3.645_644_290_993_088_6, -8.645_644_290_993_088, 5.231_771_887_127_298);
    assert!(hyppfq([a, 3.0], [c], z).is_some_and(f64::is_nan));
    assert!(hyp3f2(a, 3.0, 4.0, c, 4.0, z).is_nan());
}

#[test]
fn test_hyp3f2_special() {
    xsref::assert_cases(hyp3f2_at, 0.0, &[(([1.5, 2.5, 3.5], [0.5, 4.5], 0.0), 1.0)]);
    assert!(hyp3f2(f64::NAN, 2.5, 3.5, 0.5, 4.5, 0.25).is_nan());
    assert!(hyp3f2(1.5, 2.5, 3.5, 0.5, 4.5, f64::NAN).is_nan());
    // the limits of `hyppfq` for an infinite argument
    xsref::assert_cases(hyp3f2_at, 0.0, &[(([1.5, 2.5, 3.5], [0.5, f64::INFINITY], 0.25), 1.0)]);
    assert_eq!(hyp3f2(1.5, 2.5, 3.5, 0.5, 4.5, f64::NEG_INFINITY), 0.0);
    assert!(hyp3f2(f64::INFINITY, 2.5, 3.5, 0.5, 4.5, 0.25).is_nan());

    // a zero of (b_2)_n, also if the polynomial terminates after it
    xsref::assert_cases(
        hyp3f2_at,
        0.0,
        &[
            (([1.5, 2.5, 3.5], [0.5, -2.0], 0.25), f64::INFINITY),
            (([1.5, -3.0, 3.5], [0.5, -2.0], 0.25), f64::INFINITY),
        ],
    );

    // complex for z > 1
    assert!(hyp3f2(1.5, 2.5, 3.5, 0.5, 4.5, 1.5).is_nan());
    xsref::assert_cases(
        hyp3f2_at,
        0.0,
        &[
            // where the series diverges
            (([1.5, 2.5, 3.5], [0.5, 4.5], 1.0), f64::INFINITY),
            (([1.0, 1.0, 1.0], [1.5, 1.5], 1.0), f64::INFINITY),
            // with the sign of the late terms (gh-1645)
            (([-0.5, 2.5, 3.5], [0.5, 3.25], 1.0), f64::NEG_INFINITY),
            (([1.5, 2.5, 3.5], [-0.5, 3.25], 1.0), f64::NEG_INFINITY),
            (([-0.5, 2.5, 3.5], [-0.25, 3.25], 1.0), f64::INFINITY),
        ],
    );
    // the 2F1 left by a cancellation, with a zero excess
    xsref::assert_cases(
        hyp3f2_at,
        0.0,
        &[
            (([-2.0, -0.5, 1.25], [-2.0, 0.75], 1.0), f64::NEG_INFINITY),
            (
                (
                    [1.256_488_541_180_713_6, -0.452_965_067_141_963_83, 0.175_520_285_123_398_8],
                    [0.968_097_853_412_922_8, -1.366_013_156_809_728_5],
                    1.0,
                ),
                f64::NEG_INFINITY,
            ),
        ],
    );
    let input = (&[0.5, 1.5, 2.5, 3.5][..], &[-0.5, 1.25, 2.25][..], 1.0);
    xsref::assert_cases(hyppfq_at, 0.0, &[(input, f64::NEG_INFINITY)]);
    // b_1 + b_2 - a_1 - a_2 - a_3 = 2.8e-17 rounds to 0; the result is 2.5e15 (Arb)
    let y = hyp3f2(5.0, 0.1, 0.2, 5.0, 0.300_000_000_000_000_04, 1.0);
    assert!(y.is_nan() || (y / 2.467_832_059_538_944e15 - 1.0).abs() < 1e-13);
    // the excess 1e-300 is below the rounding of the double-double sums
    let y = hyp3f2(0.750_000_000_000_000_2, 2.5, -1e-300, 1.750_000_000_000_000_2, 1.5, 1.0);
    assert!(y.is_nan() || (y / 0.499_999_999_999_999_85 - 1.0).abs() < 1e-13);

    // a common parameter cancels, also a non-positive integer
    for z in [-30.0, 0.25, 0.95] {
        let cases = [
            (([1.5, 2.5, 3.25], [2.5, 6.5], z), hyp2f1(1.5, 3.25, 6.5, z)),
            (([-2.0, 1.5, -3.0], [4.5, -2.0], z), hyp2f1(1.5, -3.0, 4.5, z)),
            // two of them
            (([1.5, 2.5, -3.0], [2.5, -3.0], z), (1.0 - z).powf(-1.5)),
        ];
        assert!(cases.iter().all(|(_, expected)| expected.is_finite()), "{cases:?}");
        xsref::assert_cases(hyp3f2_at, 1e-13, &cases);
    }
    let half_eps = f64::EPSILON / 2.0;
    // z = 1 with Gauss's sum (Arb reference), also for a tiny excess c - a - b (exact
    // reference), and near a polynomial, where it cancels (exact and Arb references)
    xsref::assert_cases(
        hyp3f2_at,
        1e-13,
        &[
            (([1.5, 2.5, 3.25], [2.5, 6.5], 1.0), 4.324_537_409_748_778),
            (([0.1, 1.0, 5.0], [5.0, 1.100_000_000_000_000_3], 1.0), 3.275_345_183_542_189_4e14),
            (([1.0, 0.1, 5.0], [5.0, 1.100_000_000_000_000_3], 1.0), 3.275_345_183_542_189_4e14),
            (([-1.0, 1.0 - half_eps, 5.0], [1.0, 5.0], 1.0), half_eps),
            (([1.0 - half_eps, -1.0, 5.0], [1.0, 5.0], 1.0), half_eps),
            (([-1.0 + half_eps, 1.0 + 2.0 * half_eps, 5.0], [1.0, 5.0], 1.0), -2.0 * half_eps),
        ],
    );
    // just below f64::MAX (exact reference)
    let y = hyp3f2(-536.0, -537.0, 5.0, 7.875_869_841_387_024, 5.0, 1.0);
    assert!(y.is_nan() || (y / 1.797_693_134_862_315_3e308 - 1.0).abs() < 1e-13);
    assert!(hyp3f2(1.5, 2.5, 3.25, 2.5, 6.5, 1.5).is_nan());
    assert!(hyp3f2(1.5, 2.5, 3.25, 2.5, 1.5, 1.5).is_nan());

    // z < -1 with a common parameter; Arb references
    xsref::assert_cases(
        hyp3f2_at,
        1e-13,
        &[
            // the factors of a coefficient of the continuation underflow, unlike their product
            (([80.25, 90.5, 3.5], [50.125, 3.5], -1000.0), -4.705_675_953_632_075e-278),
            // a_1 - a_2 is nearly an integer
            (
                ([0.999_999_999_999_999_9, -20.000_000_000_000_004, 3.5], [-60.75, 3.5], -2.0),
                0.599_745_273_229_746_2,
            ),
        ],
    );
}

#[test]
fn test_hyp3f2_dilogarithm_near_one() {
    // Arb Li₂(z) / z at the exact inputs.
    for (z, expected) in [(0.999_999_99, 1.644_933_889_090_756), (1.0, 1.644_934_066_848_226_4)] {
        let (a, b) = ([1.0; 3], [2.0; 2]);
        xsref::assert_cases(hyp3f2_at, 1e-13, &[((a, b, z), expected)]);
        assert!((hyppfq(a, b, z).unwrap() - expected).abs() < 1e-14);
    }
}

#[test]
fn test_hyp3f2_negative_retry() {
    // Arb inside the unit disk, mpmath at 60 and 90 digits outside (#4188).
    xsref::assert_cases(
        hyp3f2_at,
        1e-13,
        &[
            (([92.8, -0.00452, 0.174], [0.0729, -0.0381], -0.991), 0.854_875_185_118_034_5),
            (([46.62, 2.021, -0.002_067], [0.03249, 0.01036], -1.256), 1.290_575_451_207_221_2),
            (([0.845, 21.4, -0.029], [-73.9, 0.00417], -1.64), -4.335_656_830_187_512),
            (([13.6, 0.125, 15.1], [-0.0951, -57.3], -5.85), -52.834_051_356_091_564),
            (([-0.00271, 0.00695, -0.459], [-37.1, -35.8], -1.21), 0.999_999_992_126_246_6),
        ],
    );
}

#[test]
fn test_hyp3f2_untrusted_estimate() {
    // Arb inside the unit disk, mpmath at 60 and 90 digits outside.
    xsref::assert_cases(
        hyp3f2_at,
        1e-13,
        &[
            (([6.35, -8.16, 5.83], [1.14, 0.584], 0.998_75), -3_605_389.718_482_825_4),
            (([-9.6, -1.22, 3.29], [-0.699, -5.83], 0.999_98), 104.998_873_419_903_66),
            (([11.6, 13.6, 29.5], [-0.657, 0.271], -1.98), -6.469_107_949_044_412e-4),
            (([86.1, 72.0, -0.00369], [0.0363, -0.0246], -2.7), 0.974_635_087_728_083_7),
            // More than 512 terms in the inverse series just beyond -2 (Arb).
            (
                (
                    [-0.112_656_163_445_690_3, -0.170_884_179_533_063_23, 70.502_087_034_730_62],
                    [-0.216_744_993_397_958_2, -95.505_841_189_882_5],
                    -2.015_652_949_921_787,
                ),
                0.904_264_421_635_588_7,
            ),
            // the integral of arcsin(s)/s from 0 to x, divided by x, at z = x^2 (mpmath)
            (([0.5; 3], [1.5; 2], 1.0 - 1e-8), 1.088_793_042_742_118),
        ],
    );
}

#[test]
fn test_hyp3f2_continuation() {
    // mpmath references at 50 and 120 digits, cross-checked with Mathematica
    xsref::assert_cases(
        hyp3f2_at,
        1e-13,
        &[
            (([0.5, 1.25, 2.75], [3.25, 4.75], -100.0), 0.267_996_937_273_824_95),
            (([10.5, 20.25, 0.125], [5.75, 30.5], -50.0), 0.594_745_542_710_990_4),
            (([0.25, 1.375, 2.875], [1.75, 3.875], -1e6), 0.038_052_289_002_429_94),
            // b_1 - a_1 = -1, so that the term of a_1 vanishes
            (([2.5, 0.25, 1.125], [1.5, 4.25], -3.0), 0.822_861_429_867_887_1),
            // the factors of each coefficient underflow or overflow, unlike their product
            (([80.25, 120.5, 160.75], [150.125, 140.5], -1000.0), 1.689_865_300_058_061_6e-236),
            // Cancellation within the inverse series (Arb).
            (([59.6, 34.7, 47.2], [0.375, -74.5], -3.55), -1.935_427_718_239_657e17),
        ],
    );
    // integer a_i - a_j, where it is a limit; Arb references, as the sum of the residues of the
    // integrand of DLMF 16.5.1
    xsref::assert_cases(
        hyp3f2_at,
        1e-13,
        &[
            // Li_2(z) / z
            (([1.0, 1.0, 1.0], [2.0, 2.0], -50.0), 0.185_539_903_706_652_44),
            (([0.5, 1.5, 2.25], [3.25, 4.75], -100.0), 0.263_996_241_269_326_5),
            (([2.5, 0.5, 1.5], [1.25, 4.75], -1e6), 0.001_256_920_615_740_740_4),
            // b_1 - a_1 and b_1 - a_2 are integers too
            (([1.0, 3.0, 2.5], [2.0, 5.5], -30.0), 0.048_293_858_423_504_636),
            // a huge |z|, where the sequence transformation does not converge
            (([2e-15, 1.0, 1.0], [2.0, 2.0], -1e150), 0.999_999_999_999_313_2),
            // a_1 - a_2 is so close to an integer that its distance to it is lost in an `f64`
            (([1e-10, 1.0, 1.0], [2.0, 2.0], -1e10), 0.999_999_997_897_414_9),
            // residues 1 and 2 nearly vanish at this z, unlike those after them (mpmath reference)
            (
                ([0.125, 0.125, 0.375], [-1.5, -0.333_950_201_884_253], -13.364_862_417_958_138),
                1.037_547_848_133_466,
            ),
        ],
    );
}

#[test]
fn test_hyp3f2_weniger() {
    // mpmath references at 50 and 120 digits, cross-checked with Mathematica
    xsref::assert_cases(
        hyp3f2_at,
        1e-13,
        &[
            // -Li_2(-1) = pi^2 / 12
            (([1.0, 1.0, 1.0], [2.0, 2.0], -1.0), PI * PI / 12.0),
            (([0.5, 1.5, 2.5], [3.25, 4.75], -1.0), 0.902_702_134_732_558_7),
            (([0.5, 1.25, 2.75], [3.25, 4.75], -0.99), 0.910_875_206_300_700_3),
            // z < -1, where the terms of the continuation cancel
            (([0.5, 1.25, 2.75], [3.25, 4.75], -2.5), 0.820_925_159_215_043_4),
            // z < -1 with integer a_i - a_j
            (([1.0, 1.0, 1.0], [2.0, 2.0], -2.0), 0.718_373_183_441_840_4),
        ],
    );
}

#[test]
fn test_hyp3f2_double_double() {
    // the terms cancel in `f64`; mpmath references at 50 and 120 digits, cross-checked with Arb
    xsref::assert_cases(
        hyp3f2_at,
        1e-13,
        &[
            (([3.0, 0.5, -19.5], [0.25, 0.125], 0.25), -1.187_310_231_031_717_4),
            (([10.5, 12.5, 9.25], [1.5, 2.5], -0.25), -0.037_909_280_209_963_286),
            (([20.5, 0.75, 3.25], [1.5, 2.5], -0.5), 0.099_410_623_211_045_2),
            // near a zero of the polynomial
            (([-2.0, 1.0, 1.0], [0.5, 0.5], 0.143_237_254_218_789_44), -4.403_648_831_270_954e-17),
        ],
    );
}

#[test]
fn test_hyp3f2_positive_at_one() {
    // Olkin–Liu covariance, equation (29) in DOI 10.1007/s40300-023-00247-2.
    // The first two references use Arb beta-integral enclosures. The third uses
    // exact partial fractions of the rational terms.
    xsref::assert_cases(
        hyp3f2_and_hyppfq,
        1e-13,
        &[
            (([8.99, 5.99, 18.99], [19.99; 2], 1.0), 81.483_515_180_762_43),
            (([1.55, 1.85, 1.95], [2.95; 2], 1.0), 5.450_521_949_524_635),
            (([4.0, 4.0, 9.0], [10.0; 2], 1.0), 13.491_924_519_086_487),
        ],
    );

    // Cancel (1.5)_k/(0.5)_k = 1 + 2k and apply Gauss's sum to both parts.
    xsref::assert_cases(
        hyp3f2_at,
        1e-13,
        &[(([1.5, 2.5, 3.5], [0.5, 8.5], 1.0), 855_855.0 * PI / 32_768.0)],
    );
    // A tiny positive excess makes the tail bound too wide to certify.
    // Thomae increases the excess for hyp3f2.
    let a = [3.224_388_537_437_811, 10.385_285_271_587_83, 6.986_213_275_602_182];
    let b = [2.652_215_882_748_146, 17.943_671_203_742_323];
    xsref::assert_cases(hyp3f2_at, 1e-13, &[((a, b, 1.0), 159_337_211_800_435.78)]);
    xsref::assert_cases(hyppfq_at, 1e-13, &[((&a, &b, 1.0), 159_337_211_800_435.78)]);
}

#[test]
fn test_hyp3f2_inverse_factorial_at_one() {
    // Arb references
    xsref::assert_cases(
        hyp3f2_and_hyppfq,
        1e-13,
        &[
            (([0.17, 0.17, 0.63], [5.27, 5.46], 1.0), 1.000_651_724_852_893_7),
            (([0.57, 0.48, 0.52], [4.87, 3.91], 1.0), 1.008_006_793_356_075_5),
            (([-0.4, -5.8, -3.1], [4.9, 6.8], 1.0), 0.769_448_325_490_114_4),
            (([-9.2, 4.2, 1.4], [-3.8, 5.8], 1.0), -2.808_941_448_810_885_4),
        ],
    );
}

#[test]
fn test_hyppfq_alternating() {
    // Arb references where the terms cancel past double-double, or grow before they decrease
    xsref::assert_cases(
        hyp3f2_and_hyppfq,
        1e-14,
        &[
            (([3.0, 2.0, 900.5], [1.5, -950.5], -1.0), -23_404.708_456_478_64),
            // a result far below the first terms, and one that overflows
            (([899.0, 66.0, 64.0], [9.5, 230.0], -0.825), 1.941_260_787_339_347e-53),
            (([2.5, 900.0, -800.5], [1.5, -700.5], -1.0), f64::NEG_INFINITY),
        ],
    );
    xsref::assert_cases(
        hyppfq_at,
        1e-14,
        &[
            ((&[1.47, 13.5, 797.0], &[12.6, 123.0], -1.02), 0.045_531_938_273_545_13),
            ((&[2.5, -1.5, -11.5], &[5.5, 692.0], -3280.0), 136_811_943_602.415_7),
            ((&[364.0, 994.0, 15.0, 3.0], &[301.0, 1.5, 38.0], -0.633), 1.879_112_331_054_923_7e-8),
            (
                (&[142.0, -0.5, 828.0, 2.0, 229.0], &[511.0, 20.5, -19.5, 18.0], -1.0),
                0.004_015_888_635_649_043,
            ),
        ],
    );
    // An exact zero can't be told from an inaccurate result.
    assert!(hyppfq([2.0, 4.0, 2.25], [3.0, 1.25], -1.0).is_none());
}

#[test]
fn test_hyppfq_positive_cancellation() {
    // Arb references where the terms for 0 < z <= 1 cancel to far below their size, or overflow
    xsref::assert_cases(
        hyp3f2_and_hyppfq,
        1e-14,
        &[
            (([0.1185, -988.4, 752.6], [12.29, -22.28], 1.0), 0.481_669_399_567_755_56),
            (([-455.6, 265.2, 14.1], [-21.8, -6.061], 1.0), 6.743_602_730_764_404e-36),
            (([-2.388, -835.8, -721.6], [-0.4976, 0.175], 1.0), f64::INFINITY),
        ],
    );
    xsref::assert_cases(
        hyppfq_at,
        1e-14,
        &[
            // no cancellation, but a term ratio that is bounded below 1 late
            ((&[60.8, 4.11, 921.0], &[639.0, 380.0], 0.999), 2.971_270_683_592_093_2),
            ((&[194.7, 18.18, -514.5], &[2.31, -3.197], 0.8142), 6.142_020_845_266_517e-58),
            ((&[880.6, -262.9, 666.8], &[0.1181, -18.98], 0.8412), f64::INFINITY),
        ],
    );
    // An exact zero can't be told from an inaccurate result.
    assert!(hyppfq([2.5, 2.5, -2.75], [1.5, -3.75], 0.5).is_none());
}

#[test]
fn test_hyppfq_vanishing_at_one() {
    // Karlsson and Minton: each b_j has its own a_i = b_j + m_j, and sum(b) > sum(a)
    xsref::assert_cases(
        hyp3f2_and_hyppfq,
        0.0,
        &[
            (([6.0, -9.0, 4.0], [1.0, 5.0], 1.0), 0.0),
            (([1.5, -8.5, 6.5], [5.5, -4.5], 1.0), 0.0),
            (([-8.5, 10.0, 5.0], [4.0, 4.0], 1.0), 0.0),
        ],
    );
    // The -1 pair cancels to 2F1(3, -1.5; 2; 1).
    xsref::assert_cases(hyp3f2_at, 0.0, &[(([-1.0, 3.0, -1.5], [-1.0, 2.0], 1.0), 0.0)]);
    xsref::assert_cases(
        hyppfq_at,
        0.0,
        &[
            ((&[9.5, -7.5, 2.5, -7.5], &[0.5, -9.5, 8.5], 1.0), 0.0),
            ((&[5.0, -8.5, 3.5, 5.0], &[2.0, 2.0, 2.5], 1.0), 0.0),
        ],
    );
    // Near misses (Arb): a shift that isn't an integer, one a_i for two b_j, sum(b) = sum(a), and a
    // series that ends before the pole of a b_j
    xsref::assert_cases(
        hyp3f2_at,
        1e-13,
        &[
            (([1.5_f64.next_up(), -8.5, 6.5], [5.5, -4.5], 1.0), -1.159_603_033_104_169_8e-15),
            (([-4.5, 3.0, 1.0], [2.0, 2.0], 1.0), 1.0 / 11.0),
            (([-3.0, 3.5, 4.0], [1.5, 3.0], 1.0), -8.0 / 15.0),
            (([-4.5, -1.0, 2.0], [-2.0, 1.0], 1.0), -3.5),
        ],
    );
    // The sums of the parameters overflow, and the series diverges.
    let y = hyppfq([9.1e307, 9.1e307, 5.0], [9e307, 9e307], 1.0);
    assert!([None, Some(f64::INFINITY)].contains(&y), "{y:?}");
}

#[test]
fn test_hyp3f2_thomae_at_one() {
    // Independent beta-negative-binomial mass and survival evaluated in Arb.
    for a in [[1.0, 2.25, 2.75], [2.75, 1.0, 2.25], [2.25, 2.75, 1.0]] {
        for b in [[2.0, 6.5], [6.5, 2.0]] {
            xsref::assert_cases(hyp3f2_and_hyppfq, 1e-13, &[((a, b, 1.0), 2.259_850_619_351_811)]);
        }
    }
    // Adjacent to the finite positive integer shift.
    let v = 14.0_f64.next_up();
    xsref::assert_cases(
        hyp3f2_at,
        1e-13,
        &[(([1.0, v, v], [12.0, 20.0], 1.0), 6.869_230_769_230_779)],
    );

    let u = 2.0 + 2.0 * f64::EPSILON;
    // Adjacent denominators give exact excesses -2^-50, 0, and +2^-50.
    let v = 3.25_f64.next_up();
    xsref::assert_cases(
        hyp3f2_and_hyppfq,
        0.0,
        &[
            (([1.0, u, v], [2.0, 4.25], 1.0), f64::INFINITY),
            (([1.0, u, v], [2.0, 4.25_f64.next_up()], 1.0), f64::INFINITY),
        ],
    );
    let w = 4.25_f64.next_up().next_up();
    xsref::assert_cases(
        hyp3f2_and_hyppfq,
        1e-13,
        &[(([1.0, u, v], [2.0, w], 1.0), 3_659_174_697_238_531.0)],
    );

    // One large lower parameter still allows an exact two-word expansion.
    let large = 2.0_f64.powi(95);
    xsref::assert_cases(hyppfq_at, 0.0, &[((&[1.0, u, 3.25], &[2.0, large], 1.0), 1.0)]);
    let u_large = 5.0_f64.next_up();
    let v_large = 2.75_f64.next_down();
    let b = [2.0, 2.0_f64.powi(56)];
    // The large lower parameter makes an unsorted expansion order-dependent.
    let cases = [
        (([1.0, u_large, v_large], b, 1.0), 1.0 + f64::EPSILON),
        (([1.0, v_large, u_large], b, 1.0), 1.0 + f64::EPSILON),
    ];
    xsref::assert_cases(hyp3f2_at, 1e-13, &cases);
    xsref::assert_cases(|(a, b, z)| hyppfq(a, b, z).unwrap(), 0.0, &cases);
    for (a, b, expected) in [
        // This excess requires more than two words.
        ([1.0, u, 6.25], [2.0, large], Some(1.0)),
        ([1.0, 401.25, 402.25], [2.0, 1000.25], Some(1.814_085_481_913_264e125)),
        ([1.0, 1001.5, 1002.5], [2.0, 2100.25], Some(f64::INFINITY)),
    ] {
        assert_eq!(hyppfq(a, b, 1.0), expected);
        let y = hyp3f2(a[0], a[1], a[2], b[0], b[1], 1.0);
        assert_eq!(Some(y).filter(|y| !y.is_nan()), expected);
    }
    let (a, b) = ([1.0, 2.25, 2.75], [2.0, 6.5]);
    let above = 1.0_f64.next_up();
    let below = 1.0_f64.next_down();
    assert!(hyp3f2(a[0], a[1], a[2], b[0], b[1], above).is_nan());
    assert!(hyppfq(a, b, above).is_some_and(f64::is_nan));
    xsref::assert_cases(hyppfq_at, 1e-13, &[((&a, &b, below), 2.259_850_619_351_810_5)]);

    xsref::assert_cases(
        hyp3f2_and_hyppfq,
        1e-13,
        &[
            // Nonpositive new excess and a transformed Gamma pole (Arb references).
            (([-0.125, -3.125, -5.875], [0.375, -0.75], 1.0), 218.554_598_431_169_9),
            (([3.5, 0.125, -11.25], [-1.25, 4.875], 1.0), 1.139_151_259_376_898_5),
        ],
    );
    // A subnormal denominator, after which all terms are negative and the first one overflows.
    let input = ([1.25, 1.125, -0.75], [1.625, DENORM_MIN], 1.0);
    xsref::assert_cases(hyp3f2_and_hyppfq, 0.0, &[(input, f64::NEG_INFINITY)]);
}

#[test]
fn test_hyp3f2_conformal() {
    // Wolfram references
    xsref::assert_cases(
        hyp3f2_at,
        1e-13,
        &[
            // more than 10^4 terms
            (([1.5, 2.5, 3.5], [0.5, 4.5], 0.999), 2.209_183_333_563_127e8),
            (([0.5, 0.5, 0.5], [1.5, 1.5], 0.999_999), 1.088_792_804_483_117),
            // the terms cancel too much
            (([1.5, 2.5, 3.5], [0.5, 4.5], -1.0), -0.263_538_393_682_344_94),
        ],
    );
}

#[test]
fn test_hyp3f2_positive_integer_shift_at_one() {
    // The beta-negative-binomial tail with n=10 and r=alpha=beta=3 gives 893/130.
    for (a, b, expected) in [
        ([1.0, 14.0, 14.0], [12.0, 20.0], 893.0 / 130.0),
        ([1.0, 13.25, 14.25], [12.25, 20.0], 1284.0 / 245.0),
        ([1.0, 14.0, 14.0], [12.0, 17.0_f64.next_up()], 6_062_537_959_921_817.0),
        // Positive excess that rounds to zero in w-u-1-d.
        ([1.0, 2.0_f64.next_down(), 6.0], [4.0, 5.0], 5_404_319_552_844_596.0),
        ([1.0, 3.25, 57.0], [2.0, 100.0], 4.605_543_910_743_371),
        ([1.0, 2.0_f64.powi(1000), 3.0], [2.0, 2.0_f64.powi(1001)], 3.0),
        // 2F1(1, 5; 4; 1/2)
        ([1.0, 2.0_f64.powi(1022), 5.0], [4.0, 2.0_f64.powi(1023)], 2.5),
    ] {
        for [i, j, k] in [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] {
            let a = [a[i], a[j], a[k]];
            for b in [b, [b[1], b[0]]] {
                xsref::assert_cases(hyp3f2_and_hyppfq, 1e-13, &[((a, b, 1.0), expected)]);
            }
        }
    }
    // The integer-shift identity does not apply here. Arb beta-integral reference.
    let a = [1.0, 11.5, 14.0_f64.next_up()];
    let b = [12.0, 20.0];
    xsref::assert_cases(hyp3f2_and_hyppfq, 1e-13, &[((a, b, 1.0), 3.410_937_780_168_550_5)]);
    // A difference that rounds to 4 but is not integral.
    let (a, b) = ([1.0, 0.75, 4.0], [2.0_f64.powi(-55), 10.0]);
    xsref::assert_cases(hyp3f2_at, 1e-13, &[((a, b, 1.0), 3.918_615_005_147_226e16)]);
    xsref::assert_cases(hyppfq_at, 1e-13, &[((&a, &b, 1.0), 3.918_615_005_147_226e16)]);
    let (a, b) = ([1.0, 3.25, 58.0], [2.0, 100.0]);
    xsref::assert_cases(hyp3f2_and_hyppfq, 1e-13, &[((a, b, 1.0), 4.824_556_671_331_086)]);
    let (a, b, z) = ([1.0, 14.0, 14.0], [12.0, 20.0], 1.0_f64);
    xsref::assert_nan(hyp3f2_at, &[(a, b, z.next_down()), (a, b, z.next_up())]);
    assert!(hyppfq([1.0, 14.0, 14.0], [12.0, 20.0], 1.0_f64.next_up()).is_some_and(f64::is_nan));
    xsref::assert_cases(
        hyp3f2_and_hyppfq,
        0.0,
        &[
            (([1.0, 14.0, 14.0], [12.0, 17.0], 1.0), f64::INFINITY),
            (([1.0, 14.0, 14.0], [-2.0, 20.0], 1.0), f64::INFINITY),
        ],
    );
}

#[test]
fn test_hyp3f2_long_series() {
    // near z = 1, the terms cancel in `f64`, and the series in double-double takes more than
    // 2500 terms; Arb references
    xsref::assert_cases(
        hyp3f2_and_hyppfq,
        1e-13,
        &[
            (([30.0, -0.015_625, -23.125], [-1.75, 0.359_375], 0.98), -167_348_338.199_215),
            (([12.5, 0.6875, -10.125], [-0.015_625, 0.171_875], 0.995), 13_118_233.367_026_178),
            // more than 10^4 terms
            (([0.468_75, -0.031_25, -0.8125], [-24.25, -17.5], 0.99), -2.407_886_558_460_386e90),
            // terms below half an ulp of the sum, which `f64` drops
            (([6e-30, 12.0, 13.0], [7.0, 11.0], 0.999), 1.000_000_000_000_594_9),
            (([2.4e-26, 12.0, 13.0], [7.0, 11.0], 0.996), 1.000_000_000_000_148_7),
        ],
    );
    // the terms cancel too much, also in double-double (Arb reference)
    let (y, expected) =
        (hyp3f2(-84.75, 59.5, 5.75, 17.25, 39.25, 0.996), 1.206_571_594_222_440_5e-6);
    assert!(y.is_nan() || (y - expected).abs() <= 1e-13 * expected, "{y}");
}

#[test]
fn test_hyp3f2_paired_upper_recurrence() {
    // Arb references, including a terminating series.
    for (v, expected) in [(-95.25, 125.837_171_555_470_62), (-95.0, 125.960_296_539_557_26)] {
        let (a, b, z) = ([45.5, v, 0.375], [-0.015, -0.0017], 0.875);
        xsref::assert_cases(hyp3f2_at, 1e-13, &[((a, b, z), expected)]);
        xsref::assert_close(hyppfq(a, b, z).unwrap(), expected, 1e-13, (a, b, z));
    }
}

#[test]
fn test_hyp3f2_recurrence() {
    // the terms cancel too much, also in double-double; Arb references
    xsref::assert_cases(
        hyp3f2_at,
        1e-13,
        &[
            // from the smaller lower parameter
            (([50.5, 60.5, 70.5], [1.5, 2.5], -0.75), -0.001_405_626_005_107_606_3),
            // from the larger one, as the steps to the smaller one cancel
            (
                (
                    [20.0, 19.0, -191.883_718_479_187_68],
                    [-0.550_007_120_797_645_4, 47.286_239_465_585_32],
                    0.164_230_372_686_943_13,
                ),
                -0.003_420_261_981_933_175_4,
            ),
            // from the second start, as the errors of the series of the first grow too much; the
            // b_1 + m + k of the starts are not floats
            (
                (
                    [94.378_191_005_498_73, 173.300_865_140_052, 147.500_025_613_686_18],
                    [-13.643_774_007_711_395, 17.503_608_568_778_155],
                    -0.008_800_179_444_837_896,
                ),
                17_600_470_648.833_354,
            ),
            // b_1 is close to a pole
            (
                (
                    [55.702_960_750_015_784, 104.952_956_865_680_7, 26.757_585_999_689_19],
                    [-16.000_000_359_538_15, -0.049_520_245_084_025_07],
                    -0.363_135_541_088_158_7,
                ),
                -5.398_186_830_203_316e27,
            ),
            // z is tiny, so that the low part of c_0 underflows, which adds little to the error
            (
                (
                    [2.427_499_880_600_77, -14.741_567_093_881_988, 25.381_848_363_326_903],
                    [-1.143_065_210_718_003_2e-299, -2.751_195_480_316_527_5e-250],
                    1.097_287_567_318_436_7e-307,
                ),
                -3.169_232_623_501_818e244,
            ),
            // down in a_1, as the steps in a lower parameter are unstable for z > 1/2
            (([-150.5, 20.25, 0.5], [2.5, 1.5], 0.75), 0.025_047_672_505_746_516),
            // z < 0, from the third start, as the series of the first two cancel too much
            (([-220.25, -250.5, 30.5], [2.5, 1.5], -0.6), -2.331_472_191_451_277e74),
            // in 8993 steps
            (([-9000.5, 2.25, 0.75], [2.5, 1.5], 0.5), 0.001_489_134_401_576_868_4),
            // two negative upper parameters: probe all before bisecting so the large one still
            // succeeds
            (([0.5, -200.5, -9000.5], [2.5, 1.5], -0.02), -1.687_481_900_654_389_6e32),
        ],
    );
}

#[test]
fn test_hyp3f2_recurrence_large_parameters() {
    // the terms cancel too much, also in double-double; Arb references
    xsref::assert_cases(
        hyp3f2_at,
        1e-13,
        &[
            // z < 0 and large a_i > 0, where the steps down in b_j make the rounding errors too
            // large: up in a_1
            (
                (
                    [97.956_824_227_648_03, -0.616_795_639_499_172_6, -0.616_794_877_033_292_7],
                    [0.063_737_300_150_794_8, -5.409_944_020_397_493],
                    -0.942_430_082_997_230_7,
                ),
                86.828_604_252_284_17,
            ),
            // up in a_2 for each a_1 of the starts of the steps up in a_1
            (
                (
                    [86.669_015_218_836_36, 86.669_015_214_123_63, -0.342_161_258_796_916_06],
                    [0.006_099_327_489_741_903, -24.871_773_151_539_312],
                    -0.536_003_254_536_937_3,
                ),
                -227_601.611_548_551_53,
            ),
            // down in a large negative b_2 from where it is about -8, ..., with the starts up in
            // the large a_i, as the steps from b_2 + m > 0 make the errors too large
            (
                (
                    [-0.172_201_469_004_036_18, 96.137_189_053_415_8, -0.172_816_733_809_348_1],
                    [0.002_365_014_890_838_624_6, -36.366_935_171_618_344],
                    -0.388_254_698_398_966_54,
                ),
                29.149_920_307_359_714,
            ),
            (
                (
                    [49.967_682_358_836_456, 49.967_682_358_834_17, -0.003_228_150_097_381_314_3],
                    [0.031_508_936_960_521_56, -85.215_606_245_586_29],
                    -0.345_785_155_904_633_43,
                ),
                821_447.247_158_456_2,
            ),
            // down in a large negative a_1 from where the rounding errors of the steps are within
            // half of the tolerance, as from where it is about -8, ..., the series cancels too much
            // or the errors grow too much
            (
                (
                    [-42.218_236_520_288_855, 82.937_075_502_875_77, -0.010_699_330_775_812_416],
                    [-0.007_539_046_179_480_939, 2.163_311_561_090_144_8],
                    0.756_325_475_197_407_3,
                ),
                622_095_232.427_604,
            ),
            // the same from series of more than 2500 terms
            (
                (
                    [-0.114_022_201_911_358_77, 16.983_936_871_431_336, -36.194_302_717_639_12],
                    [0.871_800_762_335_526_7, 0.001_410_048_592_030_205_8],
                    0.977_528_259_874_388,
                ),
                194.132_778_948_619_8,
            ),
            // down in b_2 from where it is about -8, ..., with the starts from the steps down in
            // b_1 from where it is positive, as the series cancel where both are negative
            (([0.5, 0.25, -0.125], [-50.75, -80.25], -0.75), 1.000_002_876_951_059_2),
            // the same with a large a_1
            (([80.5, 0.5, 0.25], [-30.75, -60.25], -0.5), -223_263.106_822_880_22),
            // up in all three a_i
            (([300.5, 200.25, 100.75], [0.5, 1.25], -0.25), -6.193_192_091_840_847e24),
            // from F = 1 at a_1 = 0
            (([90.0, 80.5, 0.5], [0.75, -1.25], -0.7), 0.006_795_836_258_444_880_5),
            // in 256 steps, as the errors of the first ones of all 280 grow too much
            (([280.0, 282.0, 247.5], [-0.25, 6.5], -0.2), 1.539_240_808_399_805e39),
            // in 8998 steps
            (([9000.5, 0.25, 0.75], [0.5, 1.25], -0.5), 0.078_582_730_877_915_69),
            // in 64 steps, as a series that all 70 start from is not accurate
            (
                (
                    [72.0, 0.029_710_275_578_575_418, 1.162_868_243_060_262],
                    [-0.970_289_724_421_424_6, 0.162_868_243_060_261_93],
                    -0.5,
                ),
                -7.683_075_807_302_188e-10,
            ),
            // near z = -1, from series of more than 2500 terms
            (([80.5, 0.125, 0.5], [-0.25, 0.25], -0.98), 0.523_156_315_386_979_5),
        ],
    );
    // b_1 is subnormal, so that the last step divides by a product that underflows (Arb)
    let y = hyp3f2(0.25, 1.2, 0.3, 1e-316, 2.0, 7e-9);
    assert!(y.is_nan() || (y / 3.150_000_064_610_025e306 - 1.0).abs() < 1e-13);
    // the steps up make the errors too large where b_2 - a_3 = -2, as F is then tiny (Arb)
    let y = hyppfq([90.0, 80.0, 0.5], [0.75, -1.5], -0.7);
    assert!(y.is_none_or(|y| (y / -2.343_795_263_623_968e-17 - 1.0).abs() < 1e-13));
}

#[test]
fn test_hyp3f2_nan() {
    // a huge negative parameter
    assert!(hyp3f2(0.5 - 1e12, 1.0, 1.5, 2.0, 2.5, -0.9).is_nan());
    // large parameters and z, where the Taylor continuation cannot succeed
    xsref::assert_nan(hyp3f2_at, &[([200.0, 95.0, 100.0], [-5.3, 1.3], -1800.0)]);
    // a method with a NaN error estimate is not trusted, but another one is (Arb reference)
    let input = ([28.5, 1.25, 80.625], [20.125, 5.5], -1.125);
    xsref::assert_cases(hyp3f2_at, 1e-13, &[(input, 0.014_103_262_754_441)]);
}

#[test]
fn test_hyp3f2_underflow() {
    // the product of the a_i underflows, but not the terms; Arb reference
    let (a, b) = ([1e-170, 1e-170, 100.0], [1e-150, 2e-150]);
    xsref::assert_cases(hyp3f2_at, 1e-13, &[((a, b, 0.75), 8.034_690_221_294_95e19)]);
    // the terms underflow, and stay negligible
    xsref::assert_cases(
        hyp3f2_at,
        0.0,
        &[
            (([-30.0, 1.0, 1.0], [2.0, 2.0], 1e-20), 1.0),
            (([1.0, 1.0, 1.0], [1e200, 1e200], 0.5), 1.0),
            (([1e-320, 1.0, 1.0], [2.0, 2.0], 0.5), 1.0),
        ],
    );
    // the first term underflows, and later ones are large
    assert!(hyp3f2(1e-200, 1e-200, 500.0, 1.0, 1.0, 0.9).is_nan());
    // the first terms are negligible, and later ones overflow, as does the sum (Arb: 5.0e432)
    xsref::assert_cases(
        hyp3f2_at,
        0.0,
        &[
            (([1e-30, 1e-30, 500.0], [1.0, 1.0], 0.9), f64::INFINITY),
            // the same at z = -1, where the series is summed by the sequence transformation
            (([1.0, 1.0, 1.0], [2.0, 1e300], -1.0), 1.0),
        ],
    );
    assert!(hyp3f2(1e-200, 1e-200, -1500.5, 1.0, 1.0, -1.0).is_nan());
}

#[test]
fn test_hyp3f2_overflow() {
    // the sum overflows near z = 1, with the sign of the terms from where b_2 + n > 0 on (Arb:
    // 2.8e361 and -3.5e358; the others are above partial sums of 1e331 in Arb)
    xsref::assert_cases(
        hyp3f2_at,
        0.0,
        &[
            (([90.5, 90.5, 0.25], [13.5, -47.75], 0.95), f64::INFINITY),
            (([90.5, 90.5, 0.25], [13.5, -46.25], 0.95), f64::NEG_INFINITY),
            (([50.0, 50.0, 50.0], [1.0, 1.0], 0.999_999), f64::INFINITY),
        ],
    );
    let input = (&[30.5, 20.25, 10.75, 5.5, 1.25][..], &[-40.5, -30.25, 2.5, 3.5][..], 0.9999);
    xsref::assert_cases(hyppfq_at, 0.0, &[(input, f64::INFINITY)]);
    // the terms shrink fast after a large t_1, but the sum is about 1 (Arb: |F - 1| < 5e-250)
    for a2 in [1e-150, -1e-150] {
        let y = hyppfq([1e300, a2, 1.0], [1e100, 1e100], 2e-200);
        assert!(y.is_none_or(|y| (y - 1.0).abs() < 1e-13), "{y:?}");
    }
}

fn hyp2f2_at(([a1, a2], [b1, b2], z): ([f64; 2], [f64; 2], f64)) -> f64 {
    hyp2f2(a1, a2, b1, b2, z)
}

#[test]
fn test_hyp2f2_series() {
    // Arb references
    xsref::assert_cases(
        hyp2f2_at,
        1e-13,
        &[
            (([1.0, 1.0], [2.0, 2.0], 0.5), 1.140_302_841_043_172_1),
            (([0.5, 1.5], [2.5, 3.25], -0.75), 0.936_756_382_954_840_9),
            (([-0.3, 2.2], [0.7, -3.4], 6.0), -176_725.747_541_789_55),
            (([2.5, -1.5], [3.25, 0.75], 40.0), 4_335_768_632_723.463),
            // in double-double
            (([1.5, 2.25], [3.5, 4.75], -20.0), 0.135_925_339_819_463_36),
            (([-2.5, 0.5], [1.25, 3.5], -15.0), 14.521_375_665_855_382),
        ],
    );
}

#[test]
fn test_hyppfq_2f2_fixed() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        |input @ (a, b, z)| {
            let y = hyp2f2_at(input);
            assert_eq!(hyppfq(a, b, z), Some(y));
            y
        },
        0.0,
        &[
            (([-68.1, 24.2], [41.7, 44.4], 173.0), -1.263_065_528_403_967_8e-12),
            (([-43.3125, -41.3125], [-51.4, 51.2], 85.8), 7.643_021_568_707_03e-12),
            (([-68.1, 24.2], [41.7, -0.999], 173.0), -2.111_388_785_620_807_6e32),
            (([-68.1, 0.1], [1e-308, 44.4], 10.0), -7.160_184_695_019_155e306),
            (([-910.5, 24.2], [250.0, 700.0], 1024.0), 9.371_080_953_734_735e-21),
            (([-78.5, -79.5], [2.25, 81.3], -1610.0), 1.882_570_125_405_950_2e90),
            (([76.8, 73.8], [-3.94, -64.5], -454.0), -1.479_209_701_796_039_8e33),
            (([2.0, 3.0], [1.0, 1.0], -100.0), -1.731_691_646_761_723_2e-38),
            (([-13.5, 1e-4], [-39.5, -26.999_999_999_999_9], -74.5), -503_991_821.928_347_05),
            (([2.5, 3.25], [-0.5, 1.75], -40.0), 2.190_480_405_532_719e-4),
            (([0.51, -0.0288], [-64.67, -0.00408], -86.28), -13.334_210_715_508_998),
            (([8.1, 6.2], [-7.1, -5.7], -22.0), -49_479_392_356.169_68),
        ],
    );
    // The subnormal denominator gives an overflowing result (Arb 3.766e335).
    assert_eq!(hyppfq([-68.1, 24.2], [1e-310, 44.4], 173.0), Some(f64::INFINITY));
    // The exact sum is about 1e353.
    assert_eq!(hyppfq([-100.5], [1e-200, 1e-150], 1.0), Some(f64::INFINITY));
}

#[test]
fn test_hyp2f2_asymptotic_errors() {
    // two one-term algebraic series, whose phases make them add (Arb reference)
    let (a, c) = (-2.0 + 49.0 * 2f64.powi(-52), -1.0 - 2f64.powi(-51));
    xsref::assert_cases(
        hyp2f2_at,
        1e-13,
        &[(([a, c], [a + 1.0, c + 1.0], 49.0), 2.252_357_221_940_723_2e18)],
    );
    // and where they do cancel (Arb reference)
    let (a, c) = (-159.875, -159.875 + 2f64.powi(-45));
    xsref::assert_cases(
        hyp2f2_at,
        1e-13,
        &[(([a, c], [a + 1.0, c + 1.0], 355.0), 1.032_653_437_407_810_2e154)],
    );
    // the estimate is just too large, so this falls back to the series (Arb reference)
    let (a, c) = (-199.5, -199.4375);
    xsref::assert_cases(
        hyp2f2_at,
        1e-13,
        &[(([a, c], [a + 1.0, c + 1.0], 352.0), 1.334_619_473_051_105_3e153)],
    );
}

#[test]
fn test_hyp2f2_polynomial() {
    // Arb references
    xsref::assert_cases(
        hyp2f2_at,
        1e-13,
        &[
            (([-4.0, 2.5], [0.75, -6.5], 12.5), 1_424.990_151_262_878_5),
            (([-25.0, 10.5], [30.25, 1.5], -3.0), 1_431.131_238_039_312_8),
            // terminates before the zero of (b_1)_n
            (([-3.0, 1.5], [-5.0, 2.5], -40.0), -266.098_412_698_412_7),
            // cancelled terminating polynomial longer than hyp1f1's 500-term cap (mpmath 50-dps)
            (([-600.0, 1.25], [-700.0, 1.25], 1000.0), 1.084_726_577_449_080_7e303),
        ],
    );
}

#[test]
fn test_hyp2f2_special() {
    xsref::assert_cases(hyp2f2_at, 0.0, &[(([1.5, 2.5], [3.5, 4.5], 0.0), 1.0)]);
    assert!(hyp2f2(f64::NAN, 2.5, 3.5, 4.5, 0.25).is_nan());
    assert!(hyp2f2(1.5, 2.5, 3.5, 4.5, f64::NAN).is_nan());
    // the limits of `hyppfq` for an infinite argument
    xsref::assert_cases(hyp2f2_at, 0.0, &[(([1.5, 2.5], [f64::INFINITY, 4.5], 0.25), 1.0)]);
    assert_eq!(hyp2f2(1.5, 2.5, 3.5, 4.5, f64::NEG_INFINITY), 0.0);
    let input = ([1.5, -2.5], [3.5, 4.5], f64::INFINITY);
    xsref::assert_cases(hyp2f2_at, 0.0, &[(input, f64::NEG_INFINITY)]);
    // a finite argument that overflows (Arb)
    let input = ([34.44, 892.6], [94.5, 0.121], 526.4);
    xsref::assert_cases(hyp2f2_at, 0.0, &[(input, f64::INFINITY)]);
    assert!(hyp2f2(f64::INFINITY, 2.5, 3.5, 4.5, 0.25).is_nan());

    // a zero of (b_2)_n, also if the polynomial terminates after it
    xsref::assert_cases(
        hyp2f2_at,
        0.0,
        &[
            (([1.5, 2.5], [3.5, -2.0], 0.25), f64::INFINITY),
            (([1.5, -3.0], [3.5, -2.0], 0.25), f64::INFINITY),
        ],
    );

    // a common parameter cancels, also at a pole (Arb references of 1F1)
    xsref::assert_cases(
        hyp2f2_at,
        1e-13,
        &[
            (([1.5, 2.5], [3.5, 2.5], -2.5), 0.401_651_681_832_597_7),
            (([1.5, 2.5], [3.5, 2.5], 3.0), 4.636_813_090_326_332),
            (([-3.0, 2.5], [4.0, -3.0], -12.5), 0.010_921_207_435_195_95),
        ],
    );
    xsref::assert_cases(hyp2f2_at, 0.0, &[(([1.5, 2.5], [2.5, 1.5], -3.0), (-3.0_f64).exp())]);
    // cancelled 1F1(20; 1; -750) = -4.0345e-289 must not underflow to a false zero
    let y = hyp2f2(20.0, 6.25, 1.0, 6.25, -750.0);
    assert!(y.is_nan() || (y / -4.034_504_366_728_602e-289 - 1.0).abs() <= 1e-13, "{y}");
}

#[test]
fn test_hyp2f2_cancelled_large_parameters() {
    // the series of the 1F1 that is left cancels past double-double (Arb references)
    xsref::assert_cases(
        hyp2f2_at,
        1e-13,
        &[
            (([-140.9, 97.3], [97.3, -6.286], 16.35), -211_502_086_710.597_87),
            (([-160.86, 17.4], [17.4, -46.9], 14.65), -6.402_918_780_440_932e22),
            (([5.0, -109.8], [7.1, 5.0], 12.6), -6.765_009_582_457_807e-6),
            (([-101.1, 184.0], [184.0, 74.1], 40.7), 4.514_377_340_500_905e-24),
        ],
    );
}

#[test]
fn test_hyp2f2_asymptotic_gamma_factors() {
    // Arb references
    xsref::assert_cases(
        hyp2f2_at,
        1e-13,
        &[
            // a_1 - a_2 is small, so that the terms of the algebraic part cancel
            (([0.125, -0.046_875], [0.0625, -0.0625], -500.0), 0.091_856_794_837_619_5),
            (([-0.046_875, 0.1875], [-0.0625, 0.015_625], -5000.0), -0.305_131_497_954_354),
            (([-0.0625, -0.031_25], [0.125, 0.0625], -1e4), -0.375_850_505_307_578_44),
            (([-0.008, -0.005], [0.01, 0.0125], -16_000.0), 0.554_541_814_716_236_9),
            (
                (
                    [-0.008_629_729_408_648_11, -0.005_077_050_360_388_232],
                    [0.010_536_830_963_144_745, 0.013_783_784_427_297_33],
                    -16_634.047_727_591_347,
                ),
                0.570_530_374_389_448_6,
            ),
            // the Gamma factors of the algebraic part are large
            (
                (
                    [2.280_379_798_760_627_4, 2.394_547_702_434_450_4],
                    [-1.949_645_532_661_522_3, -1.018_504_185_809_934_8],
                    -2_369.596_792_449_503_5,
                ),
                1.501_206_621_894_914_6e-4,
            ),
            (([1.5, 1.75], [4.75, -8.75], -200.0), -0.077_679_580_102_834_04),
            (([-5.5, -4.25], [2.75, 7.75], -1000.0), -73_846_233.289_640_3),
            // Gamma(b_1) is near the overflow threshold
            (([-0.5, 0.25], [171.0, 10.5], 700.0), -1.502_346_983_364_605_8e100),
            (([2.5, 3.75], [171.6, 0.25], -1e4), -1.548_924_264_912_872_6e-5),
            (([0.25, 0.75], [1e-290, 1.5], -1e4), -2.870_495_954_723_938_5e288),
            (([0.25, 0.75], [-1e-290, 1.5], -1e4), 2.870_495_954_723_938_5e288),
        ],
    );
}

#[test]
fn test_hyp2f2_asymptotic() {
    // Arb references
    xsref::assert_cases(
        hyp2f2_at,
        1e-13,
        &[
            (([1.5, 2.25], [3.5, 4.75], 500.0), 5.523_108_556_223_365e206),
            (([-10.5, 0.25], [20.0, 3.5], 300.0), -1.057_385_809_228_637_7e71),
            (([1.5, 2.25], [3.5, 4.75], -500.0), 0.001_936_926_332_203_224_2),
            (([0.5, -1.25], [2.0, 3.0], -100.0), 17.512_557_901_365_43),
            (([3.0, 5.5], [3.5, -4.25], -1000.0), -1.124_031_587_749_003_6e-8),
            (([2.5, 3.25], [-0.5, 1.75], -60.0), 4.645_783_675_124_214e-5),
            // a common parameter cancels, also at a pole
            (([3.0, 5.5], [3.0, 7.0], -200.0), 1.770_351_282_323_549_3e-10),
            (([-3.0, 2.5], [-3.0, 4.0], -300.0), 4.324_983_868_207_274_5e-6),
            // a_1 - a_2 is close to an integer
            (([0.6, 2.600_000_1], [1.25, 2.75], -1000.0), 0.010_879_355_879_731_946),
            (([0.3, 2.300_000_01], [1.25, 2.75], -1200.0), 0.112_436_870_589_296_16),
            (([3.600_000_01, 0.6], [1.25, 2.75], -1000.0), 0.008_367_721_726_240_012),
            // so are 1 + a_1 - a_2 and 1 + a_1 - b_1
            (
                ([-4.875_000_000_000_001, 0.125], [0.124_999_999_999_999_97, 15.5], -300.0),
                1_452_433.832_806_379,
            ),
            // 1 + a_1 - a_2 is not 0, but rounds to it
            (([0.1, 1.1], [-0.2, 0.3], 500.0), -2.514_071_867_080_611e220),
            // c_3 of the exponentially large part vanishes, but not c_4
            (([-1.5, -1.5], [-2.5, 1.5], 60.0), -4.921_886_930_234_788e21),
            (([-1.5, -1.5], [-2.5, 1.5], 100.0), -4.114_326_732_425_412e38),
            // a_1 - a_2 is an integer, where the algebraic part is a limit
            (([1.0, 2.0], [3.5, 4.75], -200.0), 0.043_106_214_672_287_14),
            (([1.0, 1.0], [2.0, 2.0], -50.0), 0.089_784_773_406_593_58),
            (([0.5, 2.5], [1.25, 3.0], -1e4), 0.008_371_495_152_126_434),
            (([1.0, 3.0], [2.5, 4.75], 300.0), 1.900_125_531_576_091_6e123),
            // so is b_1 - a_1
            (([2.0, 3.0], [1.0, 4.5], -100.0), -2.565_124_215_174_344_6e-5),
            // b_1 - a_1 is so close to an integer that its distance to it is lost in an `f64`
            (([1.0, 1.0], [1e-10, 2.0], -1e10), -1.000_000_002_160_306_6),
            // the terms of the algebraic part are below eps after a few, long before the smallest
            (([0.25, 0.5], [1.75, -0.5], -1e5), 0.087_476_240_625_041_52),
            (([2.5, 0.5], [0.25, -0.25], -1e5), -0.001_784_104_610_406_174_4),
            // the terms of the series of a_2 grow again after a small one, from where
            // 1 + a_2 - a_1 + n is small and positive, and then shrink to smaller ones
            (
                (
                    [80.649_718_544_819_85, -1.079_334_838_212_048_5],
                    [-462.060_008_081_445_2, -466.754_127_058_247],
                    -7_953.603_219_495_746,
                ),
                -4.858_950_728_706_407e16,
            ),
        ],
    );
    // residues 3 and 4 of the algebraic part nearly vanish at this z, unlike those after them:
    // accurate or NaN (Arb reference)
    let (b, z) = ([-1.5, -8.886_363_636_363_637], -110.305_786_588_507_15);
    let y = hyp2f2(0.75, 0.75, b[0], b[1], z);
    let expected = -0.205_817_644_249_452_2_f64;
    assert!(y.is_nan() || (y - expected).abs() <= 1e-13 * expected.abs());
    // equal a_i within sqrt(eps) of b_2, where the algebraic part changes much with a_1
    let t = -(2.0_f64.powi(-40));
    let b = [t - 1.0, t + f64::EPSILON.sqrt()];
    xsref::assert_cases(hyp2f2_at, 1e-13, &[(([t, t], b, 30.0), 18_916_422_175.581_42)]);
    xsref::assert_cases(
        hyp2f2_at,
        0.0,
        &[
            // overflow
            (([1.5, 2.25], [3.5, 4.75], 800.0), f64::INFINITY),
            (([2.0, 4.0], [4.0, 7.5], 900.0), f64::INFINITY),
            (([0.25, -0.5], [1.5, 3.5], 1e5), f64::NEG_INFINITY),
            // also for a huge z, with the sign of Gamma(b_1)
            (([1.5, 2.0], [2.5, 3.5], 1e300), f64::INFINITY),
            (([1.5, 2.0], [-2.5, 3.5], 1e300), f64::NEG_INFINITY),
        ],
    );
}

#[test]
fn test_hyp2f2_asymptotic_smaller_part() {
    // the smaller part of the expansion is above the rounding, with its correction or, where
    // a_1 - a_2 is an integer and z > 0, without it (Arb references)
    xsref::assert_cases(
        hyp2f2_at,
        1e-14,
        &[
            (([-0.1692, 0.1072], [-0.09063, 0.01877], 30.69), 229_982_047_872_624.3),
            (([0.02473, 0.01624], [0.01582, -0.01937], 30.61), -30_748_022_896_366.69),
            (([0.896, 0.01405], [0.02098, 0.01279], -39.21), -0.263_549_168_910_028_44),
            (([0.4965, -0.06828], [-3.336, -0.09605], -44.62), 0.399_557_894_621_118_57),
            // a_1 - a_2 is an integer
            (([0.25, 1.25], [0.5, 0.75], 31.0), 45_582_434_474_806.56),
            // a common parameter cancels
            (([-0.04857, 0.05626], [0.2181, 0.05626], 33.25), -21_561_457_812_232.77),
            (([-0.0453, -2.383], [-4.163, -2.383], -42.22), 0.810_253_621_716_812),
            // the larger part overflows
            (([-0.2, 0.125], [1e-307, 0.001], 34.0), f64::NEG_INFINITY),
        ],
    );
}

#[test]
fn test_hyp2f2_asymptotic_double_double() {
    // Arb references
    xsref::assert_cases(
        hyp2f2_at,
        1e-13,
        &[
            // the terms of a series of the algebraic part cancel
            (([-32.5, -29.75], [8.0, -3.75], -1500.0), 3.955_046_741_892_129e63),
            (([-43.25, -62.125], [47.5, 30.75], -1640.0), -3.765_474_203_422_35e50),
            // a_1 - a_2 is small, so that the terms of the algebraic part cancel
            (([-0.0075, -0.0065], [0.01, 0.00625], -2800.0), 0.007_365_834_079_958_2),
            (([0.0425, 0.0475], [-0.04, 0.0055], -3e5), 0.577_434_031_258_155_7),
            (([2.5, 2.500_000_001], [-0.75, 1.25], -1e5), -7.313_762_124_125_236e-13),
            // both, with Gamma functions far below zero
            (([-18.25, -19.234_375], [1.25, 18.25], -2700.0), 1.319_031_511_167_807_6e36),
        ],
    );
}

#[test]
fn test_hyp2f2_inaccurate() {
    // the result underflows to the smallest subnormal
    assert!(hyp2f2(1.0, 2.0, 1.0, 2.0, -745.0).is_nan());
    xsref::assert_cases(
        hyp2f2_at,
        0.0,
        &[
            // subnormal results, accurate to their spacing (mpmath references)
            (([1.0, 2.0], [1.0, 2.0], -709.0), 1.216_780_750_623_423e-308),
            (([80.0, 80.5], [100.0, 100.0], -1e6), 9.244e-321),
            // overflows that it detects (Arb: 6.730_996_089e594 and 1.306_688_482e355)
            (([100.0, 100.5], [1.0, 2.0], 750.0), f64::INFINITY),
            (([-160.5, 0.25], [1.0, 1.0], -1e4), f64::INFINITY),
        ],
    );
}

fn hyp1f2_at((a, [b1, b2], z): (f64, [f64; 2], f64)) -> f64 {
    hyp1f2(a, b1, b2, z)
}

/// `hyp1f2_at(input)`, after asserting that it is not NaN and that `hyppfq` has the same bits
fn hyp1f2_and_hyppfq(input @ (a, b, z): (f64, [f64; 2], f64)) -> f64 {
    let y = hyp1f2_at(input);
    assert!(!y.is_nan(), "{input:?}");
    xsref::assert_close(hyppfq([a], b, z).unwrap(), y, 0.0, input);
    y
}

#[test]
fn test_hyp1f2_series() {
    // Arb references
    xsref::assert_cases(
        hyp1f2_at,
        1e-13,
        &[
            // Si(4) / 4
            ((0.5, [1.5, 1.5], -4.0), 0.439_550_784_737_263_3),
            ((-0.3, [0.7, -3.4], 6.0), -1.790_186_724_968_910_7),
            ((2.5, [3.25, 0.75], 400.0), 7_318_534_180_885_220.0),
            // in double-double
            ((1.0, [1.5, 2.5], -30.0), 0.031_954_931_160_083_2),
            ((1.5, [2.25, 3.5], -200.0), 0.000_984_924_460_046_181_6),
            ((0.25, [-2.5, 4.75], -60.0), 0.588_049_559_007_606_4),
        ],
    );
    // the second term is -f64::MAX; the result is that of the compensated sum, 1 ulp from Arb's
    let input = (-1.999_999_999_999_999_8, [9.271_141_077_113_336e-308, -0.6], 2.0);
    xsref::assert_cases(hyp1f2_at, 0.0, &[(input, -1.078_615_880_917_389_3e308)]);
}

#[test]
fn test_hyp1f2_fixed() {
    // Arb at the exact binary64 inputs, including a terminating series.
    xsref::assert_cases(
        hyp1f2_and_hyppfq,
        0.0,
        &[
            ((-95.74, [1.25, 2.5], 3000.0), 5.731_138_627_507_299e41),
            ((-100.3, [1.25, 2.5], 3000.0), -5.980_463_659_746_56e41),
            ((-200.0, [-9.5, 40.0], 10000.0), -3.481_432_252_982_772_7e67),
            ((95.0, [2.89, 3.548], -493.5), 1.539_757_198_566_167_2e13),
            ((150.0, [1.5, 2.5], -400.0), -4.328_444_721_001_249_3e18),
            ((100.0, [1.5, 2.5], -600.0), -8.215_345_454_841_531e17),
            ((160.5, [-2.751, -196.4], 837.0), -328.762_314_987_844_95),
            ((25.5, [-80.25, 80.05], -4000.0), -211_609_823_546.497_38),
        ],
    );
    // Stop before the denominator vanishes (Arb).
    let input = (-200.0, [-201.0, -202.0], 4500.0);
    xsref::assert_cases(hyp1f2_at, 1e-13, &[(input, 6.866_219_795_321_46e-10)]);
}

#[test]
fn test_hyp1f2_polynomial() {
    // Arb references
    xsref::assert_cases(
        hyp1f2_at,
        1e-13,
        &[
            ((-4.0, [0.75, -6.5], 12.5), 47.894_455_552_464_21),
            ((-25.0, [30.25, 1.5], -300.0), 2_757_805_550.158_651_4),
            // terminates before the zero of (b_1)_n
            ((-3.0, [-5.0, 2.5], -40.0), -8.261_375_661_375_661),
        ],
    );
    // a regression case for the tolerance boundary (#1680)
    let input = (-2.0, [6.160_584_865_114_734, 7.458_449_265_939_545], 30.228_957_868_979_32);
    xsref::assert_cases(hyp1f2_at, 0.0, &[(input, 0.012_571_498_510_638_435)]);
}

#[test]
fn test_hyp1f2_special() {
    xsref::assert_cases(hyp1f2_at, 0.0, &[((1.5, [3.5, 4.5], 0.0), 1.0)]);
    assert!(hyp1f2(f64::NAN, 3.5, 4.5, 0.25).is_nan());
    assert!(hyp1f2(1.5, 3.5, 4.5, f64::NAN).is_nan());
    // the limits of `hyppfq` for an infinite argument
    xsref::assert_cases(
        hyp1f2_at,
        0.0,
        &[
            ((1.5, [f64::INFINITY, 4.5], 0.25), 1.0),
            ((1.5, [-2.5, 3.5], f64::INFINITY), f64::NEG_INFINITY),
            ((-3.0, [2.5, 3.5], f64::NEG_INFINITY), f64::INFINITY),
            // a finite argument that overflows (Arb)
            ((-502.8, [53.72, 1.662], 285_000.0), f64::INFINITY),
        ],
    );
    assert!(hyp1f2(1.5, 0.25, 0.5, f64::NEG_INFINITY).is_nan());

    // a zero of (b_2)_n, also if the polynomial terminates after it
    xsref::assert_cases(
        hyp1f2_at,
        0.0,
        &[((1.5, [3.5, -2.0], 0.25), f64::INFINITY), ((-3.0, [3.5, -2.0], 0.25), f64::INFINITY)],
    );

    // a common parameter cancels, also at a pole (Arb reference of 0F1)
    xsref::assert_cases(
        hyp1f2_at,
        1e-13,
        &[
            ((3.5, [3.5, 4.0], -12.5), -0.024_903_987_549_189_11),
            ((-3.0, [4.0, -3.0], -12.5), -0.024_903_987_549_189_11),
        ],
    );
}

#[test]
fn test_hyp1f2_asymptotic() {
    // Arb references
    xsref::assert_cases(
        hyp1f2_at,
        1e-13,
        &[
            ((1.5, [2.25, 3.5], -2000.0), 3.386_681_684_937_679e-5),
            ((1.0, [1.5, 2.5], -900.0), 0.000_953_821_660_161_545),
            ((12.5, [20.25, 30.5], -5000.0), 4.908_658_768_179_874e-16),
            // a terminating algebraic part
            ((2.5, [0.25, 4.5], -400.0), 0.092_109_577_006_595_11),
            // no algebraic part
            ((2.5, [1.5, 4.0], -500.0), -0.000_951_630_992_123_725_2),
            ((3.5, [3.5, 4.0], -1000.0), 5.674_432_067_916_389e-6),
            // mpmath and Wolfram reference
            ((0.7, [1.3, 2.9], -1e6), 6.306_440_261_147_195e-5),
            // the Gamma factors of the algebraic part are large
            ((2.25, [-1.5, 9.5], -5000.0), 1.100_224_978_096_844_3e-6),
            ((3.5, [9.75, -8.75], -500.0), 6_638.401_626_292_566),
            // (and for small parameters)
            ((0.03125, [-0.0625, 0.1875], -1e5), -0.116_965_526_511_898_26),
            // algebraic part has zero sum with negligible error next to the exponential part
            // (mpmath)
            ((25.5, [1.25, 0.05], -4000.0), 5.803_456_048_071_923e18),
            ((25.5, [-50.25, 50.05], -4000.0), 3.392_814_746_432_337_4e18),
        ],
    );
    xsref::assert_cases(
        hyp1f2_at,
        0.0,
        &[
            // overflow
            ((1.5, [0.5, 3.5], 2e5), f64::INFINITY),
            ((1.5, [-0.5, 3.5], 2e5), f64::NEG_INFINITY),
            ((1.5, [2.25, 3.5], 2e5), f64::INFINITY),
            ((-0.5, [2.25, 3.5], 2e5), f64::NEG_INFINITY),
            // also for a huge z
            ((1.5, [2.5, 3.5], 1e100), f64::INFINITY),
            ((1.5, [-2.5, 3.5], 1e100), f64::NEG_INFINITY),
        ],
    );
}

#[test]
fn test_hyp1f2_double_double_algebraic() {
    // Arb at the exact binary64 inputs.
    for (a, b, z, expected) in [
        (
            50.312_122_552_398_18,
            [67.617_385_311_927_52, 78.921_225_873_730_28],
            -2_905.292_190_604_559_4,
            6.009_573_714_108_757e-14,
        ),
        (38.5, [40.0, 77.0], -1_577.272_481_893_131_3, 8.250_156_041_970_268e-11),
    ] {
        for b in [b, [b[1], b[0]]] {
            xsref::assert_cases(hyp1f2_and_hyppfq, 1e-13, &[((a, b, z), expected)]);
        }
    }
}

#[test]
fn test_hyp1f2_oscillatory_cancellation() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        hyp1f2_and_hyppfq,
        1e-15,
        &[
            ((-0.4123, [-0.7266, -0.02171], -1288.0), 3.691_685_224_744_978_7),
            ((-0.2, [-0.12, -0.001], -1124.0), 2.760_537_331_877_911_6),
            ((-0.2, [-0.116, 1e-310], -3994.0), -1.344_952_526_153_958_5e308),
            ((-0.1, [-0.002, 0.2], -1213.0), 1.432_257_852_316_454_2),
            ((0.4, [0.7, 0.9], -3886.0), -0.000_127_623_708_245_066_1),
        ],
    );
}

#[test]
fn test_hyp1f2_exact_square() {
    // Square reduction at exact parameters (Arb).
    xsref::assert_cases(
        hyp1f2_and_hyppfq,
        1e-13,
        &[
            ((50.5, [51.0, 101.0], -2500.0), 2.191_042_483_314_600_2e-13),
            ((50.5, [101.0, 51.0], -2500.0), 2.191_042_483_314_600_2e-13),
        ],
    );
}

#[test]
fn test_hyp1f2_inaccurate() {
    // the series cancels, and |z| is too small for the asymptotic expansion
    xsref::assert_nan(hyp1f2_at, &[(25.5, [-1000.25, 1000.05], -9e6)]);
    // the phase 2 sqrt(-z) of the oscillating part is large: about 11 digits (mpmath:
    // `gamma(1/4) x^(3/8) besselj(-3/4, 2 sqrt(x))` for x = -z)
    xsref::assert_cases(hyp1f2_at, 9e-12, &[((0.5, [0.5, 0.25], -1e40), -98_243.753_444_667_18)]);
    // overflows that it detects (Arb: 2.617_687_386e341 and 1.026_573_294e324)
    xsref::assert_cases(
        hyp1f2_at,
        0.0,
        &[
            ((100.0, [200.0, 200.0], 5e5), f64::INFINITY),
            ((-120.5, [1.0, 1.0], -1e6), f64::INFINITY),
        ],
    );
}

fn hyp0f2_at(([b1, b2], z): ([f64; 2], f64)) -> f64 {
    hyp0f2(b1, b2, z)
}

#[test]
fn test_hyp0f2() {
    // the series, its cancellation for z < 0, and the asymptotic expansion (Arb)
    xsref::assert_cases(
        hyp0f2_at,
        1e-13,
        &[
            (([1.5, 2.5], 0.5), 1.137_183_373_732_688_9),
            (([0.25, -1.75], 3.0), 28.452_593_016_473_912),
            (([1.5, 2.5], -50.0), 0.986_667_956_983_830_3),
            (([-0.5, 3.25], -12.5), -4.132_555_224_551_472),
            (([-3.5, 1.25], 200.0), 75_161_504.300_073_98),
            (([1.5, 2.5], 1e4), 1.243_554_196_262_664_3e23),
            (([2.5, 3.5], -1e6), -1.115_800_988_799_774_4e55),
            // the two exponentials cancel (Arb)
            (([-43.11, -1.507], -285_048.0), 1.211_297_986_642_446e71),
        ],
    );
    // Fixed-point enclosure (Arb).
    xsref::assert_cases(
        hyp0f2_at,
        0.0,
        &[
            (([0.0044, 85.0], -2.7e5), 1_356_243_908.774_015_2),
            (([-38.3, 53.1], -3.95e5), -1.924_812_933_186_497e38),
            (([1.0, -500.5], 1e6), 0.010_487_292_793_289_329),
        ],
    );
    xsref::assert_cases(hyp0f2_at, 0.0, &[(([1.5, 2.5], 0.0), 1.0)]);
    assert!(hyp0f2(f64::NAN, 2.5, 0.5).is_nan());
    assert!(hyp0f2(1.5, 2.5, f64::NAN).is_nan());
    xsref::assert_cases(
        hyp0f2_at,
        0.0,
        &[
            // a pole
            (([-2.0, 1.5], 0.5), f64::INFINITY),
            // they overflow (Arb: -2.448e647 and 1.093e552)
            (([1.0, 1.0], -1e9), f64::NEG_INFINITY),
            (([200.0, 200.0], 4e8), f64::INFINITY),
        ],
    );
    let expected = hyp0f2(1.5, 2.5, -0.75);
    assert!(expected.is_finite());
    xsref::assert_cases(hyppfq_at, 0.0, &[((&[], &[1.5, 2.5], -0.75), expected)]);
}

/// A case `(([a1, a2], z), expected)` of 2F0
type Case2F0 = (([f64; 2], f64), f64);

fn hyp2f0_at(([a1, a2], z): ([f64; 2], f64)) -> f64 {
    hyp2f0(a1, a2, z)
}

/// `hyppfq(a, [], z)`, or NaN for `None`
fn hyppfq_2f0((a, z): ([f64; 2], f64)) -> f64 {
    hyppfq(a, [], z).unwrap_or(f64::NAN)
}

/// `hyp2f0_at(input)`, after asserting that it is not NaN and that `hyppfq` has the same bits
fn hyp2f0_and_hyppfq(input: ([f64; 2], f64)) -> f64 {
    let y = hyp2f0_at(input);
    assert!(!y.is_nan(), "{input:?}");
    xsref::assert_close(hyppfq_2f0(input), y, 0.0, input);
    y
}

/// Each case, and the case with `a1` and `a2` swapped
fn both_orders(cases: &[Case2F0]) -> Vec<Case2F0> {
    cases
        .iter()
        .flat_map(|&(([a1, a2], z), y)| [(([a1, a2], z), y), (([a2, a1], z), y)])
        .collect()
}

/// Asserts that `hyppfq(a, [], z)` is `None` or `expected` for each `((a, z), expected)`
#[track_caller]
fn assert_2f0_none_or(rtol: f64, cases: &[Case2F0]) {
    for &((a, z), expected) in cases {
        if let Some(actual) = hyppfq(a, [], z) {
            xsref::assert_close(actual, expected, rtol, (a, z));
        }
    }
}

#[test]
fn test_hyp2f0() {
    // the Borel sum for z < 0 (Arb: `(-1/z)^a1 U(a1, a1 - a2 + 1, -1/z)`, and mpmath)
    xsref::assert_cases(
        hyp2f0_at,
        1e-13,
        &[
            (([1.5, 2.5], -0.01), 0.964_059_468_995_989_7),
            (([0.5, 1.25], -2.0), 0.606_215_898_670_491_7),
            (([2.5, -1.5], -50.0), 1_611.766_578_245_452_8),
            (([-0.75, 3.25], -0.5), 2.041_085_184_015_574),
            (([4.5, 0.25], -1e4), 0.071_227_775_698_633),
            (([-0.5, -0.5], -5.120_232_719_552_502), 1.177_550_013_891_272_7e-17),
            // a polynomial
            (([-3.0, 2.5], 0.5), -1.109_375),
            (([-3.0, 2.5], -4.0), 2971.0),
        ],
    );
    xsref::assert_cases(hyp2f0_at, 0.0, &[(([1.5, 2.5], 0.0), 1.0)]);
    xsref::assert_nan(
        hyp2f0_at,
        &[
            // the series diverges
            ([1.5, 2.5], 0.5),
            ([f64::NAN, 2.5], -0.5),
            ([1.5, 2.5], f64::NAN),
            // The paired residues lose all but three digits (Arb: 3.124_617_678_948_732e-297).
            ([170.0, 170.0], -0.75),
        ],
    );
    let expected = hyp2f0(1.5, 2.5, -0.75);
    assert!(expected.is_finite());
    xsref::assert_cases(hyppfq_2f0, 0.0, &[(([1.5, 2.5], -0.75), expected)]);
    // a1 is a spacing from -31, past which a1 - (a1 - a2 + 1) + 1 rounds (Arb: 3.457_054_166e108)
    let (a, z, expected) = ([-31.000_000_000_000_004, -41.5], -100.0, 3.457_054_166_467_876e108);
    xsref::assert_cases(hyp2f0_at, 1e-6, &[((a, z), expected)]);
    xsref::assert_cases(hyppfq_2f0, 1e-14, &both_orders(&[((a, z), expected)]));
    // an a_i a few spacings from a non-positive integer, which chgu's rounded a1 - b + 1 moves
    // by a spacing, and in the last an a2 at 2.4e-9 from -7 that it moves by one: U has no
    // digits, or 8 to 11, where the residues are accurate (Arb)
    let cases = [
        (([-5.999_999_999_999_998, -22.999_999_999_999_996], -1e10), 2.675_976_546_400_021e231),
        (
            ([1.776_356_839_400_250_5e-15, -20.000_000_000_000_004], -1e13),
            2.160_851_060_908_083e262,
        ),
        (([-15.000_000_000_000_012, -30.999_999_999_999_993], -1e7), 2.126_314_811_847_468_7e227),
        (([-3.000_000_000_000_001_3, -5.875], -336_536.0), 63_343_197_259_831.39),
        (
            ([-7.999_999_999_999_998, -7.000_000_002_437_216], -118_035_487.239_557_88),
            -1.240_805_934_615_225_3e61,
        ),
    ];
    xsref::assert_cases(hyp2f0_and_hyppfq, 1e-14, &cases);
    // Arb at integer upper gaps.
    xsref::assert_cases(
        hyp2f0_and_hyppfq,
        1e-15,
        &[
            (([8.75, 8.75], -4.0), 2.064_831_236_761_556_5e-11),
            (([30.5, 33.5], -7.0), 4.951_922_803_869_434e-63),
        ],
    );
    // the result is subnormal (Arb: 2.792_686_307e-324), or underflows (Arb: 2.002_611_525e-334)
    assert!(hyp2f0(20.5, 200.5, -3.2e13).is_nan());
    assert_eq!(hyppfq([20.5, 200.5], [], -3.2e13), None);
    assert!(hyp2f0(20.5, 200.5, -1e14).is_nan());
    // the polynomial 1 + 2 z overflows (Arb: -2.000_000_000_000_000_02e308)
    xsref::assert_cases(hyp2f0_at, 0.0, &[(([-1.0, -2.0], -1e308), f64::NEG_INFINITY)]);
    // The paired residues recover the Borel sum across a large integer gap (Arb).
    let cases = [(([0.5, 90.5], -1e4), 0.001_055_556_987_423_832_8)];
    xsref::assert_cases(hyp2f0_and_hyppfq, f64::EPSILON, &cases);
    // chgu estimates 12 digits of the Borel sum, which has 11.8, where the residues of a_i that
    // differ by an integer are accurate (Arb)
    let (a, z) = ([-33.469_052_875_157_17, -30.469_052_875_157_17], -36.589_122_667_683_775);
    xsref::assert_cases(hyppfq_2f0, 1e-14, &[((a, z), -2.953_959_436_326_337e85)]);
    // the Weniger sum, with 3.7 digits, where hyppfq has U (Arb: 2.968_695_239_976_95e209)
    let (a, z) = ([-62.084_104_456_978_59, -49.999_999_999_996_75], -249.109_088_375_704_2);
    xsref::assert_cases(hyp2f0_at, 3e-4, &[((a, z), 2.968_695_239_976_95e209)]);
    xsref::assert_cases(hyppfq_2f0, 1e-14, &[((a, z), 2.968_695_239_976_95e209)]);
    // the zero 1 - 0.5 * 2 of a polynomial
    xsref::assert_cases(hyp2f0_at, 0.0, &[(([-1.0, 0.5], 2.0), 0.0)]);
}

#[test]
fn test_pfq_extreme_products() {
    // exact, where a partial product of the parameters is about 10^-320
    let (tiny, huge) = (1e-160, 1e160);
    xsref::assert_cases(hyppfq_at, 0.0, &[((&[-1.0, tiny, tiny, huge, huge], &[], 2.0), -1.0)]);
    // exact, where a partial product of the lower parameters is 2^-1023
    let (tiny, huge) = (f64::MIN_POSITIVE / 2.0, 2.0_f64.powi(1023));
    xsref::assert_cases(hyp1f2_at, 0.0, &[((-1.0, [tiny, -huge], 1.0), 2.0)]);
    xsref::assert_cases(hyp2f2_at, 0.0, &[(([-1.0, 2.0], [tiny, -huge], 1.0), 3.0)]);
    xsref::assert_cases(hyp3f2_at, 0.0, &[(([-1.0, 1.0, 2.0], [tiny, -huge], 1.0), 3.0)]);
    xsref::assert_cases(
        hyppfq_at,
        0.0,
        &[
            // a term ratio that over- or underflows before it is multiplied by z (the exact sums
            // of the terms, from Python `fractions`, rounded)
            ((&[-1.0, 2.0_f64.powi(600)], &[2.0, 2.0_f64.powi(-425)], f64::MIN_POSITIVE), -3.0),
            ((&[-3.0, -DENORM_MIN], &[1.5], 2.0_f64.powi(500)), 2.640_637_803_924_586e127),
        ],
    );
    // the power of 2 of a product exceeds `i32`, and the second term overflows
    let mut a = vec![huge; 4_198_404];
    a.extend([-1.0, 16.0]);
    assert_eq!(hyppfq(&a, [], 2.0), None);
    // subnormal parameters (Arb)
    let input = (1.5e-309, [1.5e-319, -2.102], -4.284);
    xsref::assert_cases(hyp1f2_at, 9e-16, &[(input, 188_562_247_355.745_18)]);
    let input = ([-3.0, -1.3e-315], [-1.5e-45, 8e-317], 0.829);
    xsref::assert_cases(hyp2f2_at, 9e-16, &[(input, -7.693_166_057_368_33e45)]);
    let input = ([-2.534, -1.4e-312, -3.0], [-1.1e-249, -5e-147], 0.019);
    xsref::assert_cases(hyp3f2_at, 9e-16, &[(input, -3.783_943_130_613_643e82)]);
}

#[test]
fn test_hyppfq_routing() {
    let z = -0.75;
    let cases: &[CasePfq] = &[
        ((&[], &[], z), hyp0f0(z)),
        ((&[2.5], &[], z), hyp1f0(2.5, z)),
        ((&[], &[1.5], z), hyp0f1(1.5, z)),
        ((&[0.5], &[1.5], z), hyp1f1(0.5, 1.5, z)),
        ((&[0.3, 0.7], &[1.5], z), hyp2f1(0.3, 0.7, 1.5, z)),
        ((&[0.5], &[1.5, 2.5], z), hyp1f2(0.5, 1.5, 2.5, z)),
        ((&[0.5, -1.5], &[1.5, 2.5], z), hyp2f2(0.5, -1.5, 1.5, 2.5, z)),
        ((&[0.5, 1.5, 3.5], &[2.25, 4.5], z), hyp3f2(0.5, 1.5, 3.5, 2.25, 4.5, z)),
    ];
    assert!(cases.iter().all(|(_, expected)| expected.is_finite()), "{cases:?}");
    xsref::assert_cases(hyppfq_at, 0.0, cases);
}

#[test]
fn test_hyppfq_2f0() {
    // the Borel sum for z < 0 (Arb, as x^a1 U(a1, a1 - a2 + 1, x) with x = -1/z), symmetric in
    // a1 and a2, also where x^a1 overflows (series)
    let cases = both_orders(&[
        (([0.3, 1.7], -0.5), 0.848_525_611_949_669_8),
        (([-2.5, 0.75], -4.0), 88.108_287_408_568_78),
        (([40.0, 2.5], -1e-3), 0.906_748_253_693_675_3),
        (([1.5, 2.5], -1e-300), 1.0),
        (([1.5, 2.5], -1e-308), 1.0),
        (([1.5, 2.5], -1e-320), 1.0),
        // where `chguit` has more than 9 digits
        (([2.25, 3.25], -2.0), 0.025_935_294_832_104_445),
        (([1.25, 2.25], -1e3), 1.557_385_299_869_812_4e-4),
        (([2.5, 3.25], -2.0), 0.018_699_308_601_436_784),
        (([3.5, 7.5], -0.5), 0.008_273_723_913_148_375),
    ]);
    xsref::assert_cases(hyppfq_2f0, 1e-14, &cases);
    // with a1 and a2 swapped, as `chgu` estimates 12 digits for U(a1, a1 - a2 + 1, x), by `chgus`
    // and `chguit` (Arb)
    xsref::assert_cases(
        hyppfq_2f0,
        1e-14,
        &[
            (([7.3, -7.69], -2.7), 169_644_321_290.509_92),
            (([4.3, 7.0], -0.97), 5.585_769_788_936_731e-4),
        ],
    );
    // for a1, a2 << 0, where U is by the recurrence in a, with more than 12 digits (Arb)
    let cases = both_orders(&[
        (([-36.96, -50.1], -0.009_96), 2.252_440_982_724_057e-13),
        (([-37.14, -63.61], -0.0107), 4.832_372_813_708_457e-15),
        (([-68.36, -79.5], -0.009_69), 4.287_653_719_473_163_5e-21),
        (([-77.66, -116.73], -0.004_77), -4.990_584_018_414_777_5e-29),
    ]);
    xsref::assert_cases(hyppfq_2f0, 1e-14, &cases);
    // but not the Borel sum where U by the recurrence is 1.1e-13 off (Arb)
    xsref::assert_cases(
        hyppfq_2f0,
        1e-14,
        &[(
            ([-66.955_195_369_874_3, -86.323_704_933_975_42], -0.356_603_437_508_210_8),
            -3.721_878_069_495_089e77,
        )],
    );
    // nor where it is 2.2e-13 off by the rounding of the coefficients of the recurrence (Arb)
    assert_2f0_none_or(
        1e-13,
        &[(
            ([-121.661_194_083_177_43, -125.496_107_001_270_77], -0.011_817_257_637_100_627),
            6.013_041_362_636_676e-17,
        )],
    );
    // nor where the rounding of x = -1/z or a1 - a2 + 1 changes it by more than 1e-13 (Arb)
    assert_2f0_none_or(
        1e-13,
        &[
            (
                ([-1.968_075_690_757_376e-12, -6.000_000_000_001_97], -734.029_490_840_056_6),
                -3.700_105_420_631_436e7,
            ),
            (
                ([-129.715_870_814_732_23, -147.715_870_814_734_2], -0.009_864_846_651_846_624),
                1.152_931_589_568_623_8e-21,
            ),
            (
                ([-12.000_000_000_000_002, -41.429_461_690_122_9], -9.964_632_067_709_93),
                -2.947_780_833_978_018_3e65,
            ),
            (([-1e-48, -20.5], -30.0), -0.069_303_167_698_671_19),
        ],
    );
    // the Weniger fallback (Arb)
    let cases = both_orders(&[
        (([0.05, -0.06], -0.1), 1.000_286_818_712_551_8),
        (([0.25, 0.25], -0.1), 0.994_172_149_016_540_8),
        (([-0.25, 0.5], -0.075), 1.009_016_452_746_753),
        (([0.75, -0.5], -0.08), 1.029_048_187_106_747_8),
        (([-2.4, 2.75], -0.1875), 2.910_254_702_412_351),
    ]);
    xsref::assert_cases(hyppfq_2f0, 1e-14, &cases);
    // the Weniger fallback in double-double, for z < -1 and where the terms cancel (Arb)
    let cases = both_orders(&[
        (([1.1, 1.15], -1.09), 0.513_551_761_026_235_1),
        (([-1.47, -2.49], -1.76), -0.976_714_154_400_257_8),
        (([-17.57, -20.06], -1.04), 5.336_115_439_600_885_6e16),
        (([0.7, 0.8], -0.46), 0.835_046_888_976_750_3),
        (([-3.29, -13.69], -0.178), -1.070_282_071_194_967_9),
        (([-8.27, -33.08], -0.067), -0.114_157_126_503_264_89),
        (([-14.93, -14.85], -0.32), -31_736.919_105_697_503),
    ]);
    xsref::assert_cases(hyppfq_2f0, 1e-14, &cases);
    // where it stops with steps below its noise, but 1.2e-13 off by truncation (Arb)
    assert_2f0_none_or(1e-13, &[(([-28.697, -30.146], -16.155), -4.139_259_483_009_185e66)]);
    // and where only its last two steps are below its noise, 1.4e-13 off (Arb)
    assert_2f0_none_or(1e-13, &[(([-13.0541, -13.0541], -8.2586), -3.712_522_542_395_385e19)]);
    // a terminating sum whose drift bound would overflow unscaled (Arb)
    xsref::assert_cases(
        hyppfq_2f0,
        1e-14,
        &[(([-125.0, -1000.0], -0.3), -8.284_573_243_742_23e305)],
    );
    // the Weniger fallback, after 1549 terms (Arb)
    assert_2f0_none_or(
        1e-13,
        &[(
            ([-1548.5, 1.000_000_000_000_028_4], -0.001_953_124_999_999_999_8),
            1.320_723_958_873_985_9e296,
        )],
    );
    // `chgu` estimates too few digits, and `(-1/z)^a1 U` gives 5.9e-19 (Arb:
    // -1.000_327_845_432_870_3e-19)
    assert_eq!(hyppfq([-10.5, -9.5], [], -0.033_448_280_861_346_91), None);
}

#[test]
fn test_hyppfq_2f0_borel_digits() {
    // where chgu claims the digits of `PFQ_TOL`, but the Borel sum is 1.5e-13 off (Arb)
    assert_2f0_none_or(
        1e-13,
        &[(
            ([-6.004_858_572_925_059, -21.079_297_738_677_543], -151_588_853.883_445_23),
            -1.040_990_391_775_226_8e184,
        )],
    );
}

#[test]
fn test_hyppfq_2f0_weniger_f64() {
    // where the noise that stops Weniger in f64 is below its error of 2.0e-13 and 1.4e-13 (Arb)
    let (a2, z) = (-2.999_999_999_999_947, -59_302.810_486_050_94);
    assert_2f0_none_or(
        1e-13,
        &[
            (([-1.368_297_746_698_496_2e-15, a2], z), 0.429_248_028_314_945_7),
            (([-1.137_055_427_506_450_3e-15, a2], z), 0.525_705_111_529_719_7),
        ],
    );
}

#[test]
fn test_hyppfq_2f0_hard_cases() {
    // where `chgu` lacks the extra digit margin: Weniger, the residues, or Miller's algorithm (Arb)
    let cases = both_orders(&[
        (([2.2, 2.0], -1.5), 0.111_476_049_921_291_88),
        (([2.0, 3.2], -1.6), 0.051_620_474_992_384_33),
        (([-44.04, -60.33], -0.0903), 1.535_642_058_980_361_2e15),
        (([4.0, 4.5], -2.3), 5.149_428_916_838_061e-4),
        (([2.9, 2.8], -2.8), 0.009_916_196_734_627_417),
        (([7.6, 6.8], -3.3), 1.827_708_981_196_445e-8),
        (([-25.76, -92.98], -0.0111), 3.688_195_274_697_654_4e-13),
        (([-51.8, -36.5], -0.026), -6.120_387_741_382_293e-9),
        (([-81.6, -89.2], -0.002_72), 4.957_519_047_755_375e-13),
        (([-74.73, -90.73], -0.018_23), -1.280_977_214_916_313_9e-9),
        (([-111.52, -110.52], -0.0137), -2.235_055_638_338_494e-13),
        (([-122.89, -56.73], -0.0238), 519.670_814_874_989_4),
        (([-238.57, -244.72], -0.0065), 5.655_119_399_242_013e-25),
        (([-1606.98, 114.09], -6.78e-8), 1.012_508_691_661_776_5),
        (([445.47, -1302.36], -4.21e-5), 63_016_049_258.297_64),
        (([-100.0, -39.22], -0.0268), 0.312_116_603_209_507_8),
        (([5.5, 7.5], -1.0), 6.067_555_507_251_268_4e-5),
        (([7.0, 9.0], -1.8), 6.911_864_984_250_697e-8),
    ]);
    xsref::assert_cases(hyp2f0_and_hyppfq, 1e-14, &cases);
    // where the recurrence amplifies its rounding errors past the tolerance, or where its terms
    // only decay as 1 / k for the first ~ -z of them (Arb)
    let cases = [
        (
            ([-50.999_999_999_699_924, -104.536_535_990_336_39], -0.056_613_881_920_597_09),
            2.794_502_416_895_517_4e22,
        ),
        (([2.2e-16, 300.0], -1e304), 0.999_999_999_999_844_7),
    ];
    assert_2f0_none_or(1e-13, &cases);
    xsref::assert_cases(hyp2f0_at, 1e-13, &cases);
    // or where a1 a2 and -1 / z are near `f64::MAX`: exp(a1 a2 z), as (a)_k is a^k (mpmath)
    assert_2f0_none_or(
        1e-13,
        &[
            (([1.3e154; 2], -2e-307), 2.093_372_485_519_397_8e-15),
            (([1e153; 2], -2.2e-305), 2.789_468_092_868_925_7e-10),
        ],
    );
    // a subnormal result: a polynomial is rounded correctly (Python `fractions`), but the other,
    // ~6.8e-324 (Arb), is not that accurate
    assert_eq!(hyppfq([-2000.0, -2000.0], [], -0.000_122_549_019_607_843_14), Some(8.65e-322));
    assert_eq!(hyppfq([600.0, 4600.0], [], -0.000_56), None);
    // but one near `f64::MIN_POSITIVE` can be (Arb)
    xsref::assert_cases(
        hyp2f0_and_hyppfq,
        1e-13,
        &[(([600.0, 4600.0], -0.000_514_2), 1.639_445_051_441_121_7e-308)],
    );
    // underflowing (zero) or nonzero subnormal t_1 in the asymptotic series still yields exact 1.0
    let cases = [
        (([1e-300, 1e-300], -1e160), 1.0),
        (([1.5e-308, -0.999_999_999_999_999_9], -1e-300), 1.0),
        (([1.5e-308, -0.999_999_999_999_999_9], -0.125), 1.0),
    ];
    xsref::assert_cases(hyppfq_2f0, 0.0, &cases);
    xsref::assert_cases(hyp2f0_at, 0.0, &cases);
}

#[test]
fn test_hyppfq_2f0_chgu() {
    // where U has the digits of the tolerance, but not those beyond (Arb)
    let cases = both_orders(&[
        (
            ([0.426_888_586_508_577_86, 0.520_572_398_653_129_9], -4.231_846_256_386_015),
            0.723_332_978_613_73,
        ),
        (
            ([-1.551_522_628_340_824, -1.383_752_833_722_752], -4.665_207_575_026_064),
            -4.942_797_210_602_93,
        ),
        (
            ([0.791_211_332_690_890_1, 0.991_733_912_074_225_5], -4.008_904_464_785_383),
            0.407_420_222_646_740_3,
        ),
    ]);
    xsref::assert_cases(hyppfq_2f0, 1e-14, &cases);
    // where chgus would claim 13 digits without the rounding of pi z in gamma2 (Arb)
    let cases = both_orders(&[
        (
            ([-52.086_010_359_946_73, -21.984_045_607_822_907], -13.677_918_500_493_34),
            3.597_641_568_386_878e109,
        ),
        (
            ([-22.983_102_797_885_714, -35.543_635_003_749_316], -43.587_828_860_606_53),
            -1.313_003_920_498_504_4e87,
        ),
    ]);
    assert_2f0_none_or(1e-13, &cases);
    // U with 13 digits, but not 14, where the rounding of x adds to its error (Arb)
    let a = [-41.063_445_135_539_524, -85.142_031_763_609_13];
    let cases = both_orders(&[((a, -244.069_262_850_980_4), 4.147_636_829_929_707_7e304)]);
    xsref::assert_cases(hyppfq_2f0, 1.5e-13, &cases);
    // where x^a1 U with 13 digits, but not 14, rounds to infinity, but the result is finite (Arb)
    let a = [-41.529_323_181_743_06, -152.000_000_000_000_7];
    let cases = both_orders(&[((a, -3.414_969_771_369_697), 1.797_693_134_862_228_7e308)]);
    assert_2f0_none_or(1e-13, &cases);
    // and where the result overflows by 1.3e-9 (Arb: 1.797_693_137_280_425e308)
    let cases = both_orders(&[((a, -3.414_969_771_4), f64::INFINITY)]);
    xsref::assert_cases(hyppfq_2f0, 0.0, &cases);
}

#[test]
fn test_hyppfq_2f0_residues() {
    // the residues in double-double, where U lacks a digit by the estimate of chgu and the other
    // methods fail: the two terms cancel, an a_i is near a negative integer, or the a_i are large
    // (Arb)
    let cases = both_orders(&[
        (
            ([-0.630_819_077_138_073, -0.275_665_062_986_481_63], -7.558_864_736_580_486),
            0.040_883_462_433_760_266,
        ),
        (
            ([-2.119_115_473_067_204, -2.859_944_142_412_956_6], -36.660_124_137_565_52),
            -329.568_040_645_147_56,
        ),
        (
            ([-0.094_507_904_192_269_51, -0.325_624_596_942_675_3], -258.944_637_515_321_4),
            0.000_730_242_530_534_494_1,
        ),
        (
            ([14.268_010_365_162_187, 5.147_607_270_817_833], -0.810_709_749_254_161_2),
            6.120_460_595_313_305e-6,
        ),
        (
            ([-61.036_263_054_217_294, -59.649_519_065_312_376], -23.359_289_672_927_265),
            -2.744_638_996_882_791e163,
        ),
        (
            ([-6.004_858_572_925_059, -21.079_297_738_677_543], -151_588_853.883_445_23),
            -1.040_990_391_775_226_8e184,
        ),
        (([0.5, 190.0], -100.0), 0.007_268_927_663_459_597),
    ]);
    xsref::assert_cases(hyppfq_2f0, 1e-14, &cases);
    // where the result overflows (Arb: 2.119_933_336_826_352e381)
    let (a, z) = ([-66.319_864_448_545_77, -31.004_863_381_873_136], -48_506.922_888_667_235);
    xsref::assert_cases(hyppfq_2f0, 0.0, &[((a, z), f64::INFINITY)]);
    // but not within its error of the threshold, where it rounds to -f64::MAX or to -inf (Arb)
    let (a, z) = ([-7.000_000_000_000_008, -2.999_999_999_999_999_6], -1.016_898_363_184_092_2e46);
    assert_2f0_none_or(1e-13, &[((a, z), -f64::MAX)]);
    let (a, z) = ([-31.054_392_382_065_505, -30.054_392_339_243_95], -832_485_448.947_283_6);
    assert!([None, Some(f64::NEG_INFINITY)].contains(&hyppfq(a, [], z)));
    // nor where it underflows (Arb: 3.169e-395), as for a subnormal one
    let (a, z) = ([82.468_601_872_360_3, 58.426_626_520_618_98], -113_336.361_826_738_76);
    assert_eq!(hyppfq(a, [], z), None);
}

#[test]
fn test_hyppfq_borel() {
    // the Borel sum for p > q + 1 and z < 0, by the series up to its smallest term, the residues
    // of the Meijer G function, or its Weniger transformation (in f64 or double-double), also for
    // a_i that differ by integers or lie near a negative one (mpmath meijerg at 40 digits;
    // Wolfram agrees for a_i = 3/4, 7/4, 11/4 and for the a_i that differ by 2)
    for (a, b, z, expected) in [
        (&[1.0, 2.0, 3.0][..], &[][..], -0.01, 0.946_071_933_519_652_4),
        // Three cascaded Nakagami variables, 16-QAM at 20 dB and phi = pi/2.
        // Independent Mellin–Barnes references for the binary64 arguments.
        (&[4.5; 3], &[], -0.109_739_368_998_628_25, 0.033_217_978_788_527_204),
        (&[9.5; 3], &[], -0.011_663_507_799_970_841, 0.007_625_171_720_296_611),
        // Arb at the binary64 inputs, including double and triple poles of the integrand.
        (&[33.1, 43.0, 31.2], &[], -0.055, 1.076_759_374_097_060_1e-44),
        (&[33.0, 35.0, 39.1], &[], -0.04, 6.604_172_402_762_85e-42),
        (&[43.5, 45.5, 60.7], &[], -0.0017, 7.159_257_146_338_268e-24),
        (&[40.0; 3], &[], -1.0, 1.065_646_782_380_263e-97),
        (&[3.5, 4.5, 5.5], &[], -0.1, 0.045_307_283_322_987_085),
        (&[1.5, -2.25, 0.75], &[], -0.05, 1.144_479_810_161_067_8),
        (&[0.3, 1.7, 0.6], &[], -2.5, 0.790_728_400_803_319_9),
        (&[0.5, 1.25, 2.5], &[], -1e4, 0.010_153_563_989_012_29),
        (&[0.75, 1.75, 2.75], &[], -30.0, 0.049_226_365_267_863_18),
        (&[1.5, 2.25, 0.75], &[3.5], -0.1, 0.936_956_810_640_734_1),
        (&[2.5, -3.5, 1.5], &[0.5], -1e-300, 1.0),
        (&[0.25, -1.75, 0.6, 1.1], &[], -40.0, 265.971_225_821_188_4),
        (&[-12.5, 3.25, -7.75, 1.5], &[2.5], -0.002, 0.698_147_990_588_820_4),
        (&[0.3, 1.7, 0.6, 2.2], &[1.5], -2.5, 0.743_181_240_510_237_2),
        (&[0.25, 2.25, 0.6, 1.1], &[1.5], -5.0, 0.763_430_979_979_843_5),
        (&[0.5, 1.25, -2.75, 3.5], &[1.5, 0.25], -1e6, 3.247_409_892_494_204_4e18),
        (&[1.2, 0.5, 1.75], &[], -0.06, 0.948_555_763_846_379_5),
        (&[1.3, 0.8, 0.7], &[0.3], -0.3, 0.574_543_997_541_148_2),
        (
            &[-3.0 + 2f64.powi(-33), 2.375, 0.9375, -1.8125, -4.998_046_875],
            &[],
            -0.8125,
            -761.523_562_944_142_1,
        ),
    ] {
        let actual = hyppfq(a, b, z).unwrap_or(f64::NAN);
        xsref::assert_close(actual, expected, 1e-14, (a, b, z));
    }
    // The Gauss and Kronrod rules can agree while missing the peak (Arb).
    let (a, z) = ([43.0, 33.1, 31.2], -0.046_030_303_535_567_14);
    if let Some(actual) = hyppfq(a, [], z) {
        xsref::assert_close(actual, 1.140_014_064_215_115_9e-42, 1e-13, (a, z));
    }
    // complex for z > 0, as for 2F0
    assert_eq!(hyppfq([1.0, 2.0, 3.0], [], 0.01), None);
    // a polynomial whose terms cancel, with a_i that differ by an integer, has no residues (Arb)
    for (a, b, z, expected) in [
        (
            &[-200.0, -200.0, 0.5],
            &[][..],
            -0.001_225_490_196_078_431_4,
            1.184_410_924_689_460_4e165,
        ),
        (
            &[-2000.0, -2000.0, 0.5],
            &[0.3],
            -0.000_122_549_019_607_843_14,
            -0.023_231_370_699_859_81,
        ),
    ] {
        let actual = hyppfq(a, b, z);
        assert!(actual.is_none_or(|y| (y / expected - 1.0).abs() <= 1e-13), "{actual:?}");
    }
    // but the residues of other a_i that differ by an integer vanish (exact: 2.02e326, 5.64e324)
    let a = [-100.0, 1.5, 1.5, 2.25, 2.75];
    xsref::assert_cases(
        hyppfq_at,
        0.0,
        &[((&a, &[0.5, 0.5], -1.0), f64::INFINITY), ((&a, &[0.7, 0.9], -1.0), f64::INFINITY)],
    );
}

#[test]
fn test_hyppfq_3f1_laplace() {
    // the Borel sum of 3F1 for small |z| and large a_i or a large negative b (Arb)
    for (a, b, z, expected) in [
        ([26.25, 23.25, 36.5], 33.9, -0.0484, 4.598_518_740_825_475_6e-8),
        ([6.447, 8.078, 8.091], -4.064, -0.051_49, -21.392_901_962_067_34),
        ([5.128, 8.13, 8.271], -8.381, -0.596, -0.128_511_169_724_300_82),
        ([3.397, 8.526, 7.252], -8.799, -0.165, -0.572_336_347_392_115_6),
        ([7.67, 9.14, 2.41], -3.49, -0.19, 0.004_437_773_638_186_444_6),
        // The two smaller upper parameters differ by 1 + 2^-38.
        (
            [5.337_493_672_300_287, 6.337_493_672_303_925, 14.573_785_630_720_696],
            -5.626_088_424_861_27,
            -1.428_048_461_676_196_4,
            0.000_110_245_362_504_869_74,
        ),
        ([-0.0031, 6.0, -0.3716], -75.62, -0.2132, 1.000_019_612_055_43),
        ([13.46, 39.07, 3.59], 0.009_227, -0.1395, 0.000_349_933_417_705_605_5),
        ([0.0025, 0.003, 0.0014], -74.85, -0.05, 1.000_000_000_007_016_4),
        // all upper parameters below 1
        ([0.57, -0.79, -0.43], -3.75, -14.65, 1.575_643_214_646_058_9),
    ] {
        let actual = hyppfq(a, [b], z).unwrap_or(f64::NAN);
        xsref::assert_close(actual, expected, 1e-14, (a, b, z));
    }
}

#[test]
fn test_hyppfq_mellin_barnes() {
    // 4F0, 4F1 and 4F2 for small |z| and large a_i or a large negative b_j, and where the line
    // after the best one passes through a pole of Γ(b + s) (Arb Mellin-Barnes integrals), then for
    // larger a_i, where these integrals cancel in binary64 (Arb residues), and with more poles left
    // of the line than the steps that double-double can take on it (exact terms)
    let cases: [(&[f64], &[f64], f64, f64); 12] = [
        (&[7.274, 6.577, 9.065, 5.796], &[], -0.01014, 0.002_556_619_615_753_691),
        (&[7.19, 9.361, 3.993, 3.656], &[0.8835], -0.04358, 0.003_001_526_959_448_633_4),
        (&[40.42, -0.006_018, 37.16, 17.37], &[0.2956], -0.007_499, 1.053_988_575_799_749_4),
        (&[7.79, 4.734, 9.055, 3.189], &[-1.308, -9.319], -0.04476, 3_468.603_800_891_087_8),
        (
            &[-0.004_917, -0.07368, -6.788, -0.2625],
            &[0.001_522, -85.34],
            -0.09659,
            1.000_478_975_954_382_2,
        ),
        (&[-0.5, -1.5, -2.5, 3.2], &[-3.5], -0.3, 0.442_709_550_728_408_3),
        (&[17.0, 27.2, 38.9], &[], -0.00991, 3.789_665_773_985_148e-15),
        (&[34.2, 31.1, 39.4], &[4.31], -0.23, -6.435_399_635_373_196e-34),
        (&[31.5, 30.9, 32.9, 30.3], &[], -0.015, 3.985_024_895_626_504e-54),
        (&[35.8, 31.1, 12.3, 17.0], &[13.2], -0.00726, 7.329_297_668_765_804e-13),
        (&[43.2, 36.6, 32.9, 37.2], &[18.7, 34.6], -0.00714, 5.031_732_203_690_039e-9),
        (&[-37.9, -7292.5], &[], -0.000_218_8, 1.670_013_485_640_888_8e210),
    ];
    for (a, b, z, expected) in cases {
        let actual = hyppfq(a, b, z).unwrap_or(f64::NAN);
        xsref::assert_close(actual, expected, 1e-14, (a, b, z));
    }
    // the integrand underflows (e^-1154) at τ = 0 but peaks at e^-187 near τ = 422
    assert!(hyppfq([1254.5, 372.5, 805.7, 366.1], [-497.4, 60.1], -0.0125).is_none());
    // it cancels past double-double on every line
    assert!(hyppfq([-287.9, -376.2, 332.4], [], -8.71e-7).is_none());
}

#[test]
fn test_hyppfq_near_coincident_3f0() {
    let delta = 2f64.powi(-38);
    let (a, b, c) = (1.0 - delta, 1.0, 1.0 + delta);
    // Meijer G at 100 and 150 digits.
    let expected = 0.305_687_697_410_890_3;
    for upper in [[a, b, c], [b, c, a], [c, a, b], [c, b, a], [b, a, c], [a, c, b]] {
        let actual = hyppfq(upper, [], -10.0).unwrap_or(f64::NAN);
        xsref::assert_close(actual, expected, 1e-14, upper);
    }
}

#[test]
fn test_hyppfq_borel_residues() {
    // the residues in double-double, where they cancel, e.g. for nearly equal a_i (mpmath
    // meijerg at 60 and 90 digits)
    for (a, b, z, expected) in [
        (
            &[1.0, 1.0 + 2f64.powi(-10), 1.0 - 2f64.powi(-10)][..],
            &[][..],
            -10.0,
            0.305_688_032_951_964_06,
        ),
        (
            &[-0.129_485_044_004_643_95, -0.205_791_231_073_163_58, -0.139_400_601_750_289_84],
            &[],
            -1.366_646_600_797_494_7,
            1.004_192_741_663_797_7,
        ),
        (
            &[7.386_572_466_708_953, 4.279_189_223_877_347_5, 5.834_117_507_796_039],
            &[],
            -1.276_126_675_055_175_9,
            1.989_747_179_487_340_7e-6,
        ),
        (
            &[8.314_471_273_616_888, 7.121_784_537_610_146_5, 11.597_238_385_168_016],
            &[5.099_214_049_145_988_5],
            -0.505_004_091_197_126_9,
            -6.420_708_860_397_208e-8,
        ),
        (
            &[-0.391_026_626_255_645_1, -0.296_214_915_415_556_1, -0.167_097_330_487_964_32],
            &[-0.088_446_353_843_811_5],
            -13.477_086_789_248_288,
            -0.651_536_282_336_249_4,
        ),
        (
            &[
                10.523_985_021_186_846,
                15.119_243_058_928_173,
                18.040_699_529_609_864,
                3.707_160_461_795_112_4,
            ],
            &[],
            -0.006_190_173_344_422_203,
            0.000_108_004_063_237_030_19,
        ),
        (
            &[
                0.891_919_465_010_852_6,
                0.751_648_993_887_893_2,
                2.016_692_712_135_52,
                1.018_510_355_057_419_5,
            ],
            &[-1.870_954_877_964_515_3],
            -35.210_729_664_195_696,
            -0.782_284_272_649_868_6,
        ),
    ] {
        let actual = hyppfq(a, b, z).unwrap_or(f64::NAN);
        xsref::assert_close(actual, expected, 1e-14, (a, b, z));
    }
    // but not within its error of the overflow threshold, where it rounds to f64::MAX (mpmath)
    let a = [-2.553_111_606_766_203, -2.553_111_499_272_675_6, -2.553_111_780_257_576_7];
    let actual = hyppfq(a, [], -8.199_439_242_455_9e118);
    assert!(actual.is_none_or(|y| (y / f64::MAX - 1.0).abs() <= 1e-13), "{actual:?}");
    // far above it (the logarithm of its largest residue is about 2.5e12)
    let (a, b) = ([-10_000_000_000.25, 0.25, 0.625], [-9_999_999_999.25]);
    xsref::assert_cases(hyppfq_at, 0.0, &[((&a, &b, -1e100), f64::INFINITY)]);
}

#[test]
fn test_hyppfq_cancel() {
    let z = 0.25;
    let f1f1 = hyp1f1(0.5, 1.5, z);
    let cases: &[CasePfq] = &[
        ((&[0.5, 2.5], &[2.5, 1.5], z), f1f1),
        // also a non-positive integer, which would make it a polynomial
        ((&[-3.0, 0.5], &[1.5, -3.0], z), f1f1),
        // each b_j cancels one a_i
        ((&[2.5, 2.5], &[2.5], z), hyp1f0(2.5, z)),
        ((&[1.0, 2.0], &[2.0, 1.0], z), hyp0f0(z)),
        ((&[1.0, 2.0, 3.0, 4.0, 5.0], &[5.0, 4.0, 3.0, 2.0], z), hyp1f0(1.0, z)),
    ];
    assert!(cases.iter().all(|(_, expected)| expected.is_finite()), "{cases:?}");
    xsref::assert_cases(hyppfq_at, 0.0, cases);
}

#[test]
fn test_hyppfq_1f1_subnormal() {
    let (a, b, z) = (103.625, 270.125, -202_500.0);
    // Arb at the exact binary64 inputs.
    let expected = 8.649_129_932_114_355e-309;
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[((&[a], &[b], z), expected), ((&[a, -2.0], &[-2.0, b], z), expected)],
    );
    // A neighboring upper parameter does not cancel the lower pole.
    let input = (&[a, -1.999_999_999_999_999_8][..], &[-2.0, b][..], z);
    xsref::assert_cases(hyppfq_at, 0.0, &[(input, f64::INFINITY)]);
}

#[test]
fn test_hyppfq_special() {
    xsref::assert_cases(
        hyppfq_at,
        0.0,
        &[
            ((&[0.5], &[-2.0], 0.0), 1.0),
            // a pole, unless it is a polynomial of a lower degree
            ((&[], &[-2.0], 0.5), f64::INFINITY),
            ((&[-3.0], &[-2.0], 0.5), f64::INFINITY),
            ((&[-1.0], &[-2.0], 0.5), 1.25),
        ],
    );
    // complex for p = q + 1 and z > 1, unless it is a polynomial or (1 - z)^-a
    assert!(hyppfq([0.3, 0.7], [1.5], 2.0).is_some_and(f64::is_nan));
    let (a, b) = ([0.5, 1.5, 2.5, 3.5], [1.25, 2.25, 3.25]);
    assert!(hyppfq(a, b, 2.0).is_some_and(f64::is_nan));
    xsref::assert_cases(hyppfq_at, 0.0, &[((&[2.0], &[], 3.0), 0.25)]);
    assert!(hyppfq([2.5], [], 3.0).is_some_and(f64::is_nan));
    xsref::assert_cases(hyppfq_at, 0.0, &[((&[2.5], &[], 1.0), f64::INFINITY)]);
    assert_eq!(hyppfq([-2.5], [], 1.0), Some(0.0));
    assert!(hyppfq([0.5], [f64::NAN], 0.5).is_some_and(f64::is_nan));
}

#[test]
fn test_hyppfq_infinite() {
    let inf = f64::INFINITY;
    // equal infinities cancel, and z = 0 wins
    let f1f1 = hyp1f1(0.5, 1.5, 0.25);
    assert!(f1f1.is_finite());
    xsref::assert_cases(
        hyppfq_at,
        0.0,
        &[
            ((&[0.5, inf], &[inf, 1.5], 0.25), f1f1),
            ((&[inf], &[-inf], 0.0), 1.0),
            // a polynomial, with the sign of its last term
            ((&[-2.0], &[2.5], -inf), inf),
            ((&[-3.0], &[2.5], inf), -inf),
            ((&[-3.0], &[-4.5], -inf), -inf),
            ((&[-3.0, 2.5], &[-3.5, 4.5], inf), inf),
            ((&[-3.0], &[], inf), -inf),
            ((&[0.0, 2.5], &[1.5], -inf), 1.0),
            // for p <= q at z = +inf, with the sign of prod Gamma(b_j) / prod Gamma(a_i)
            ((&[], &[], inf), inf),
            ((&[0.5], &[1.5], inf), inf),
            ((&[], &[-2.5], inf), -inf),
            ((&[-2.5], &[1.5], inf), -inf),
            ((&[-1.5, 2.5], &[-0.5, -1.75, 2.25], inf), -inf),
        ],
    );
    // for q <= p <= q + 1 at z = -inf if all a_i > 0
    assert_eq!(hyppfq([], [], -inf), Some(0.0));
    assert_eq!(hyppfq([1.5], [-2.5], -inf), Some(0.0));
    assert_eq!(hyppfq([1.5, 2.5, 3.5], [-0.5, -2.25], -inf), Some(0.0));
    // the functions of p <= 2 and q <= 1, which have no limit for 0F1(0.25; z)
    xsref::assert_cases(
        hyppfq_at,
        0.0,
        &[((&[-2.5], &[], -inf), inf), ((&[-1.5], &[-0.5], -inf), -inf)],
    );
    assert_eq!(hyppfq([2.0], [], inf), Some(0.0));
    assert_eq!(hyppfq([], [0.25], -inf), None);
    // complex for p = q + 1
    assert!(hyppfq([2.5], [], inf).is_some_and(f64::is_nan));
    assert!(hyppfq([1.5, 2.5, 3.5], [0.5, 4.5], inf).is_some_and(f64::is_nan));
    // the terms n >= 1 vanish for a b_j = +inf, unless it is complex
    xsref::assert_cases(
        hyppfq_at,
        0.0,
        &[
            ((&[1.5, 2.5, 3.5], &[0.5, inf], -10.0), 1.0),
            ((&[1.5, 2.5, 3.5], &[0.5, inf], 1.0), 1.0),
            ((&[-2.0, 2.5, 3.5], &[0.5, inf], 2.0), 1.0),
        ],
    );
    assert_eq!(hyppfq([1.5, 2.5, 3.5], [0.5, inf], 2.0), None);
    // p > q + 1 diverges, unless it is a polynomial
    assert_eq!(hyppfq([0.5, 1.5, 2.5], [inf], 0.5), None);
    xsref::assert_cases(hyppfq_at, 0.0, &[((&[-2.0, 1.5, 2.5], &[inf], 0.5), 1.0)]);
    // a pole wins
    xsref::assert_cases(hyppfq_at, 0.0, &[((&[1.5], &[-2.0, inf], 0.25), inf)]);
    // no limit
    assert_eq!(hyppfq([1.5], [-inf], 0.25), None);
    assert_eq!(hyppfq([1.5], [inf], inf), None);
    assert_eq!(hyppfq([inf], [2.5], 0.25), None);
}

#[test]
fn test_hyppfq_overflow() {
    // the true values overflow (Arb: 3.018e419 and -9.178e42567; mpmath: -6.371e361 and 9.316e371)
    xsref::assert_cases(
        hyppfq_at,
        0.0,
        &[
            ((&[-69.18, 70.86, 63.83], &[38.14, 56.45], -7.176e5), f64::INFINITY),
            ((&[5.088], &[-12.07], 9.784e4), f64::NEG_INFINITY),
            ((&[-44.5, -43.5, -32.42], &[], -9.238e5), f64::NEG_INFINITY),
            ((&[-78.5, -81.5, 29.09, -50.62], &[39.95, 40.18, 29.32], -5.251e5), f64::INFINITY),
        ],
    );
}

#[test]
fn test_hyppfq_polynomial() {
    // the exact sums of the terms (Python `fractions`), rounded
    xsref::assert_cases(
        hyppfq_at,
        f64::EPSILON,
        &[
            ((&[-5.0, 2.5], &[], -0.3), 35.447_635_937_499_996),
            ((&[-10.0], &[2.5], 7.5), -0.230_642_806_801_874_54),
            ((&[-3.0, 0.7], &[1.5], 2.0), 0.049_600_000_000_000_05),
            ((&[-6.0, 1.5, 2.25, -0.5], &[3.5, 0.75, -8.0], 2.5), -2.188_432_770_889_141_6),
            ((&[-20.0, 1.25, 1.5, 0.5], &[1.75, 1.5, 3.5], 5.0), 20_470_378.725_082_297),
            ((&[-80.0, 2.5, 0.5, 0.5], &[1.5, 1.5, 3.5], 20.0), 1.998_050_134_345_888_1e96),
            (
                (&[-7.0, 0.5, 1.5, 2.5, 3.5], &[0.25, 1.25, 2.25, -9.5], -1.75),
                -132.181_417_408_943_6,
            ),
        ],
    );
    // the sum cancels too much, but (1 - z)^70 does not
    xsref::assert_cases(hyppfq_at, 0.0, &[((&[-70.0], &[], 3.0), 2.0_f64.powi(70))]);
}

#[test]
fn test_hyppfq_exact_polynomial() {
    // the sums cancel beyond double-double (Python `fractions`)
    xsref::assert_cases(
        hyppfq_at,
        f64::EPSILON,
        &[
            ((&[-15.0, 25.0, 12.5], &[16.5, 13.0], 1.0), 1.247_184_304_195_426_7e-12),
            ((&[-40.0, 4.0], &[1.0, 7.0], 50.0), 7_301_426.608_321_141),
            ((&[-60.0, 0.5, 0.5], &[1.5, 1.5, 1.5], 200.0), 3.721_627_905_584_875_4e36),
        ],
    );
    assert_eq!(hyp3f2(-34.0, 14.0, 16.0, 0.5, 4.0, 1.0), 6.867_799_309_679_528e-4);
    // just above a tie in the subnormals
    let b = -26_869_315_403_774.875 - 1.0;
    let y = hyppfq([-520.0, b + 1.0, 3121.0], [b, 3120.0], 0.75);
    assert_eq!(y, Some(f64::from_bits(8_589_934_593)));
    // 1F1(-2; b; 2) = 1 - 4 / (1 + b), after a pair cancels
    let (a, b) = ([0.0118, -2.0], [0.0118, 2.0_f64.powi(-83)]);
    assert_eq!([hyppfq(a, b, 2.0), Some(hyp2f2(a[0], a[1], b[0], b[1], 2.0))], [Some(-3.0); 2]);
    assert_eq!(hyp2f2(1.0, -2.0, 1.0, 1e-32, 2.0), -3.0);
    // a zero
    assert_eq!(hyp3f2(-2.0, 2.0, 6.0, 3.0, 2.5, 0.5), 0.0);
    // At 1 the zero has order 47. At the next float the exact fraction rounds to 0.
    let z = 1.0 + f64::EPSILON;
    assert_eq!(hyp3f2(20.5, 27.5, -84.0, 0.5, 10.5, z), 0.0);
    assert_eq!(hyppfq([20.5, 27.5, -84.0], [0.5, 10.5], z), Some(0.0));
}

/// A case `((a, b, z), expected)` of `hyppfq`
type CasePfq<'a> = ((&'a [f64], &'a [f64], f64), f64);

/// `hyppfq(a, b, z).unwrap()`
fn hyppfq_at((a, b, z): (&[f64], &[f64], f64)) -> f64 {
    hyppfq(a, b, z).unwrap()
}

#[test]
fn test_hyppfq_series() {
    // Arb references (the series with a bound on its rest)
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            ((&[0.5, 1.5, 2.5, 3.5], &[1.25, 2.25, 3.25], 0.5), 1.701_434_243_680_788_3),
            ((&[-0.5, 1.25, 2.75, -1.5], &[3.25, -2.75, 0.75], 0.3), 0.882_694_919_188_910_9),
            (
                (&[0.5, 1.25, 2.75, 3.5, 0.75, 1.75], &[1.5, 2.25, 3.25, 4.75, 5.5], 0.99),
                1.030_868_874_524_536_5,
            ),
            // p <= q
            ((&[0.5, 1.5], &[1.25, 2.25, 3.25], 12.5), 3.369_349_110_002_69),
            ((&[0.5, 1.25, 2.75], &[1.5, 2.25, 3.25], 25.0), 24_248_376.494_787_9),
            ((&[-0.5], &[0.75, -2.75, 3.25], -28.0), -0.952_401_233_591_807_8),
            ((&[], &[0.25, 1.75], -29.5), 12.856_431_709_673_524),
            ((&[1.5, 2.5, -0.75], &[0.5, 3.25, 4.5, -1.25], 9.0), -3.884_219_564_556_629_3),
            // in double-double, as the terms cancel
            ((&[6.5, 5.25, 4.75, 3.5], &[1.5, 1.25, 0.75], -0.55), -0.326_402_725_424_534),
            (
                (&[3.5, 5.25, 4.75, 6.5, 2.25], &[1.5, 1.25, 0.75, 0.5], -0.3),
                -12.406_169_497_317_718,
            ),
            ((&[1.5, 2.25, 0.75], &[3.5, 4.75, 1.25], -28.0), 0.252_024_878_533_297_47),
            // Arb for negative z, with and without integer upper differences.
            ((&[12.5, 12.5], &[0.5, 20.0], -40.0), -2.919_112_000_828_301_7e-7),
            ((&[0.625, 3.625, 0.028], &[0.76, 0.74, 0.39], -35.0), 0.795_224_794_100_631),
            ((&[0.11, 1.2, 0.54], &[-1.7, -1.4, 1.9], -34.0), 0.978_693_352_917_356),
            ((&[12.5, 12.5], &[1e-314, 20.0], -40.0), -1.024_060_342_443_558_9e308),
            ((&[12.5, 12.5], &[1.79e308, 20.0], -40.0), 1.0),
            // Arb for positive z, including a subnormal lower parameter.
            ((&[0.25, 0.5, -80.5], &[0.1, 1.0, 2.0], 50.0), -16_493_265.330_850_773),
            ((&[0.25, 0.5, -80.5], &[1e-309, 1.0, 2.0], 1.0), -9.946_247_469_618_368e307),
            ((&[0.25, 0.5, -80.5], &[1e308, 1.0, 2.0], 50.0), 1.0),
            // terms below half an ulp of the sum, whose roundings add up
            ((&[2.17e-24, 2.0, 5.0, 12.0], &[1.0, 3.0, 10.0], 0.9978), 1.000_000_000_000_773_6),
            ((&[3.35e-17, 2.5, 2.5], &[0.5, 3.5], 0.999), 1.000_000_000_000_111_3),
            // and where double-double underflows
            ((&[2.3e-296, 45.0, 45.0, 45.0], &[1.0; 3], 0.98), 1.000_000_000_000_079_6),
            ((&[2.89e-296, 45.0, 45.0, 45.0], &[1.0; 3], 0.98), 1.000_000_000_000_1),
            ((&[2.8909e-296, 45.0, 45.0, 45.0], &[1.0; 3], 0.98), 1.000_000_000_000_1),
        ],
    );
    // the roundings of the `a_i + n` and `b_j + n`, which can repeat across many successive terms
    // (#3440)
    xsref::assert_cases(
        hyppfq_at,
        2e-15,
        &[
            ((&[-1.51, 1.43, -0.45], &[-1.61, 2.78, -0.59], 181.0), 2.350_064_630_394_881e76),
            ((&[-0.4694], &[0.5647, -0.7889], 2.725e4), 6.068_383_420_395_214e143),
        ],
    );
}

#[test]
fn test_hyppfq_bring_radical() {
    // The real root of x^5 + x + a = 0 is -a 4F3(1/5, 2/5, 3/5, 4/5; 1/2, 3/4, 5/4; -3125 a^4/256)
    // (Glasser), here with the rounded parameters. Past a = 4 / 5^(5/4) the argument is below -1.
    let bring = |a: f64| {
        let z = -3125.0 / 256.0 * a.powi(4);
        -a * hyppfq([0.2, 0.4, 0.6, 0.8], [0.5, 0.75, 1.25], z).unwrap()
    };
    xsref::assert_cases(
        bring,
        1e-15,
        &[
            (0.5, -0.475_652_743_539_604_8),
            (1.0, -0.754_877_666_246_692_7),
            (2.0, -1.0),
            (5.0, -1.299_152_792_190_219_3),
            (100.0, -2.499_203_570_440_938_5),
        ],
    );
}

#[test]
fn test_hyppfq_bessel_product() {
    // Arb at z = -(48 * 0.9)^2 and the exact binary64 parameters.
    let z = -1_866.240_000_000_000_2;
    let expected = 2.238_751_067_328_882e-10;
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            ((&[47.5, 48.0], &[47.0, 49.0, 95.0], z), expected),
            ((&[48.0, 47.5], &[95.0, 47.0, 49.0], z), expected),
        ],
    );

    // One ulp off the product identity, the fixed-point series rounds to the Arb reference.
    xsref::assert_cases(
        hyppfq_at,
        0.0,
        &[((&[47.5, 48.0], &[47.0, 49.0, 95.0_f64.next_up()], z), 2.238_751_067_328_892_2e-10)],
    );
}

#[test]
fn test_hyppfq_2f3_fixed() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        hyppfq_at,
        0.0,
        &[
            ((&[-91.7, 61.7], &[15.2, 11.9, 60.5], 46900.0), 1.576_859_023_792_787_2e99),
            ((&[12.0, 9.0], &[-49.3, 32.6, 33.7], -2725.0), -28_399.717_261_866_29),
            ((&[0.1, 1.75], &[1e-308, 3.5, 5.25], -50.0), -7.919_634_841_598_858e306),
            ((&[500.0, 500.5], &[501.0, 503.0, 502.0], -1e5), -3.282_613_935_723_769e-117),
            ((&[-0.28, -0.277], &[-0.106, 0.149, 0.119], -2.37e5), 2_778.640_782_293_719),
            // Arb at the exact binary64 inputs
            ((&[], &[947.5, 1146.0], -5.25e9), -2.088_873_900_190_099_8e-278),
        ],
    );
}

#[test]
fn test_hyppfq_series_flat() {
    // the sum of the |t_k| is just above 2^-20 (Arb reference)
    let input = (&[-1.59065e-7, -1.000_000_001_4, 2.0, 3.0][..], &[1.0; 3][..], 0.999_25);
    xsref::assert_cases(hyppfq_at, 1e-15, &[(input, 1.000_000_953_674_056)]);
    // the series actually grows past `f64::MAX`, while an unpadded ratio bound rounds below 1
    // (#1784): must reject rather than accept the partial sum near 1
    let (a, b) = (f64::from_bits(0x44f4_0000_0000_0003), f64::from_bits(0x44f4_0000_0000_0000));
    let c = -2_000.000_000_000_000_2;
    let y =
        hyppfq([5e-19, 1.0, a, a, c, c], [0.01, b, b, -1_999.95, -1_999.95], 0.999_999_999_999_999);
    assert_eq!(y, None);
}

#[test]
fn test_hyppfq_negative_1f2_cancellation() {
    // Arb reference for the exact f64 inputs.
    let expected = -3.042_672_904_586_454_7e18;
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            ((&[48.34], &[4.908, -19.62], -288.1), expected),
            ((&[48.34, 1.0], &[4.908, -19.62, 1.0], -288.1), expected),
        ],
    );
}

#[test]
fn test_hyppfq_asymptotic() {
    // Arb references, where the series has too many terms
    let (a, a_neg, b) = ([0.5, 1.25, 2.75], [-0.5, 1.25, 2.75], [1.5, 2.25, 3.25]);
    let (a4, b4) = ([0.5, 1.25, 2.75, -3.375], [1.5, 2.25, 3.25, -4.125]);
    let c = 1.0 + 2.0_f64.powi(-10);
    let (a_half, b_half) = ([0.5, 1.5, 2.5], [1.25, 2.25, 3.25, 0.75]);
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            ((&a, &b, 500.0), 2.494_168_748_039_884e210),
            ((&a_neg, &b, 400.0), -2.048_065_752_931_792_7e164),
            // p < q
            ((&[0.5, 1.25], &b, 1e5), 2.827_653_514_543_852_6e262),
            ((&[], &[0.25, 1.75], 1e7), 7.070_838_755_413_847_6e277),
            ((&[0.5], &b4, 1e8), -1.021_654_858_110_642_5e170),
            // z < 0, where the series cancels
            ((&a, &b, -200.0), 0.115_205_192_301_031_53),
            ((&a, &b, -1e4), 0.016_481_346_737_557_533),
            ((&a4, &b4, -80.0), 3_084.118_291_519_921_5),
            // (small a_i - a_j, so that the terms of the algebraic part cancel)
            (
                (&[0.03125, 0.125, 0.015_625], &[-0.03125, 0.1875, -0.0625], -3e4),
                1.004_849_422_125_088_7,
            ),
            ((&[-0.03, 0.08, -0.06], &[0.015, -0.11, 0.03], -6e4), 1.719_455_843_480_630_1),
            // (large Gamma factors)
            ((&[1.5, 1.25, -0.5], &[-9.25, -11.25, 4.5], -500.0), 2.827_497_437_819_951),
            ((&[], &[-8.5, 7.5], -1e5), 3.091_767_325_440_432_3e30),
            // (below eps after a few terms)
            ((&[0.5, 3.25, 0.25], &[-1.25, -0.25, 0.75], -1e5), 0.141_836_995_072_879_2),
            ((&[-0.5, 2.75, 3.25], &[-1.5, -1.25, 1.75], -3e4), 4.996_596_806_437_423e-13),
            // p = q - 1, where it oscillates
            ((&[0.5, 1.25], &b, -1e5), 0.007_402_197_567_641_71),
            ((&[0.5, 1.25], &b, -1e8), 0.000_234_112_089_078_822_63),
            ((&[0.5, 1.25, -2.625], &b4, -3e4), -91_536_564.254_330_46),
            // p <= q - 2, where it oscillates and grows
            ((&[], &[0.25, 1.75], -1e7), 5.532_241_318_399_256e137),
            ((&[0.5], &b4, -1e8), -2.517_853_121_265_854e119),
            // (the algebraic part is more than half of these)
            ((&[-1.4], &[3.25, 4.125, 5.5], -4e4), 10_094.591_796_559_325),
            ((&[-0.375, 1.875], &[3.25, 4.125, 5.5, 6.25], -4e4), 9.716_270_976_402_212),
            // 1 + a_m - a_i and 1 + a_m - b_j are close to the same integer
            (
                (
                    &[0.125, -4.875_000_000_000_001, 0.375],
                    &[0.124_999_999_999_999_97, 15.5, -8.25],
                    -30.0,
                ),
                0.739_525_258_049_542_4,
            ),
            (
                (
                    &[-0.125, -5.125_000_000_000_001],
                    &[-0.125_000_000_000_000_06, 15.5, -8.25],
                    -1000.0,
                ),
                -36_610.554_660_278_02,
            ),
            (
                (
                    &[-0.125, -5.124_999_999_999_999],
                    &[-0.125_000_000_000_000_06, 15.5, -8.25, 1.5],
                    -1e4,
                ),
                -14_340_142.864_468_437,
            ),
        ],
    );
    // the terms of the series of a tiny a_1 grow after its second one, and then shrink to
    // smaller ones: accurate or None
    let a_tiny = [
        -1.177_387_855_629_240_8e-18,
        -15.152_718_139_177_594,
        -6.428_157_404_437_108,
        -7.171_717_841_041_328,
    ];
    let b_tiny = [
        0.523_592_411_670_334_3,
        -203.347_306_012_400_4,
        -241.850_859_418_556_47,
        -191.562_668_472_961_35,
    ];
    let y = hyppfq(a_tiny, b_tiny, -3_439.845_313_014_641);
    assert!(y.is_none_or(|y| (y / 2.050_874_042_107_11 - 1.0).abs() <= 1e-13));
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            // (and here they are below eps of the sum after the second one, while their ratio is
            // below 1, before they grow)
            (
                (
                    &[2.0_f64.powi(-65), -22.5, -27.375, -20.625],
                    &[0.25, -475.5, -346.375, -392.625],
                    -7000.0,
                ),
                2.755_031_164_893_358,
            ),
            // integer a_i - a_j, where the expansion has a limit only
            ((&[1.0, 1.0, 10.5], &[c, c, 11.25], 21.25), 739_410_485.211_035_5),
            // large |z| with integer a_i - a_j, where the algebraic part is the limit of DLMF
            // 16.11.2, of which only a bound is used for z > 0
            ((&a_half, &b_half[..3], 500.0), 1.490_249_682_266_956_5e211),
            ((&a_half, &b_half[..3], -200.0), 0.086_921_283_327_525_05),
            ((&a_half[..2], &[1.75, 2.25, 3.25], 1e5), 2.998_583_212_151_733e262),
            ((&a_half[..2], &[1.75, 2.25, 3.25], -1e5), 0.007_069_421_929_959_013),
            ((&a_half[..2], &b_half, -1e6), -4.192_062_553_632_357e55),
            // (a pole of order 3)
            ((&[1.0; 3], &[2.0; 3], -1e3), 0.028_834_862_048_815_51),
            // (an a_i and a b_j also differ by integers)
            ((&[1.5, 2.5], &[0.5, 4.5, 2.25], -2e4), -6.818_735_291_796_145e-6),
            ((&[1.5, 2.5], &[0.5, 4.5, 2.25], 2e4), 4.540_531_903_354_946e117),
            // overflow, with the sign of the Gamma functions
            ((&a, &b, 800.0), f64::INFINITY),
            ((&a_neg, &b, 800.0), f64::NEG_INFINITY),
            ((&[], &[0.25, 1.75], 1e9), f64::INFINITY),
            ((&[-0.5, 1.25], &b, 1e7), f64::NEG_INFINITY),
        ],
    );
}

#[test]
fn test_hyppfq_borel_paired_underflow() {
    // Arb at integer upper gaps where the paired weights underflow before settlement.
    xsref::assert_cases(
        hyppfq_at,
        f64::EPSILON,
        &[
            ((&[-5.5, -5.5, 90.0], &[], -1.0), 8_167_751_715_426.549),
            ((&[-0.5, 0.5, 80.0, 1.25], &[], -1.0), 5.331_275_827_970_513),
            ((&[-10.5, -9.5, 90.0, 1.25], &[3.0], -1.0), 6.959_094_117_659_906e24),
        ],
    );
}

#[test]
fn test_hyppfq_paired_residues() {
    // Arb at integer upper gaps, including a reciprocal Gamma zero at the last pair.
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            // Arb: even the scaled paired weights underflow before the tail settles.
            ((&[-35.25, -32.25, 33.5], &[34.7, 28.0], -39000.0), -1.036_485_608_021_686_9e139),
            ((&[-35.25, -32.25, 33.5], &[-36.25, 28.0], -39000.0), 6.930_903_213_126_453e148),
            // Arb residues with a bound on the shifted contour.
            ((&[-53.5, -51.5], &[16.0, 30.0], -1e5), -2.971_929_850_454_238_3e155),
            ((&[-53.5, -51.5], &[-54.5, 30.0], -1e5), 2.528_769_717_209_479_6e167),
            ((&[-35.5, -35.5, -7.2], &[26.0, -76.4, 54.0], -2e5), 1.548_856_761_793_591_3e75),
            (
                (&[-27.25, -27.25, 8.58, 38.85], &[-21.47, 16.43, 6.1], -80000.0),
                5.308_172_447_329_775e148,
            ),
            ((&[0.25, 2.25, 0.4, 0.2], &[-0.09, 0.09, -0.1], -1e300), -7.157_179_810_267_379e-59),
            ((&[26.0, 24.0, 42.4], &[], -0.58), 6.467_230_752_485_562e-56),
            ((&[27.0, 28.0, 16.4], &[18.3], -0.4), 9.104_015_148_847_484e-21),
            ((&[-1.625, 1.375], &[60.7, -48.2], -399.0), 0.728_874_609_714_975),
            ((&[-5.25, -5.25, 6.68], &[5.73, 7.07, 4.58], -172.0), 24_040.007_224_455_13),
            ((&[4.0, 7.0], &[25.0, 0.28, 20.0], -2600.0), 6.817_403_113_238_901e-5),
            ((&[22.0, 21.0], &[20.0, 50.0, 60.0], -2e4), -1.941_085_548_823_617_4e-25),
        ],
    );
}

#[test]
fn test_hyppfq_cancelling_cosines() {
    // Arb references at 1200 bits.
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            ((&[], &[30.0, 7.0], -5e4), 0.154_322_006_938_332_28),
            ((&[30.0], &[50.0, 50.0, 20.0], -1e5), 5.855_051_640_297_277_6e-12),
            // A nonzero algebraic term at 20.5.
            ((&[30.0], &[50.0, 50.0, 20.5], -1e5), 4.728_779_679_383_94e-12),
            // Signed overflow at the smallest subnormal lower parameter.
            ((&[], &[30.0, DENORM_MIN], -5e4), f64::NEG_INFINITY),
        ],
    );
}

#[test]
fn test_hyppfq_fixed_1f1_1f2() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        hyppfq_at,
        0.0,
        &[
            ((&[59.08], &[-79.88], -339.4), 9.306_086_612_568_523e-11),
            ((&[27.5], &[-18.5, 48.3], -1920.0), 39_149_576_097.677_43),
            ((&[-49.2], &[65.8, 16.7], 4760.0), 69.514_524_961_288_94),
        ],
    );
}

#[test]
fn test_hyppfq_fixed_0f2_0f3_1f3() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        hyppfq_at,
        0.0,
        &[
            ((&[], &[-38.3, 53.1], -3.95e5), -1.924_812_933_186_497e38),
            ((&[], &[6.063, -6.855, -6.261], -6.293e6), -1.387_213_373_310_998e70),
            ((&[], &[0.9724, -87.49, -0.003_297], -2.822e7), -7.571_028_920_078_581e109),
            ((&[], &[-0.2072, -0.2321, -90.4], 1.424e6), 9.719_849_987_773_691e17),
            ((&[30.0], &[50.0, 50.0, 20.0], -5e4), 1.495_906_223_522_429e-10),
            ((&[-18.5], &[25.1, 6.52, -38.3], -2.85e5), -3.413_788_567_145_538e23),
            ((&[-80.8], &[43.1, -0.00195, -0.3], 3.55e5), -6.314_406_094_053_425e65),
            ((&[30.0], &[200.0, 200.0, DENORM_MIN], -1e7), -1.735_394_203_811_235_6e300),
        ],
    );
}

#[test]
fn test_hyppfq_asymptotic_double_double() {
    // Arb references, for p = q and z < 0
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            // (the terms of a series of the algebraic part cancel)
            (
                (
                    &[-19.313_050_582_041_633, -13.850_622_854_249_043, -2.763_519_547_786_056],
                    &[-31.346_275_528_683_137, -31.480_497_899_162_355, 17.040_681_912_798_888],
                    -1_340.224_629_533_191,
                ),
                -5_982_750.795_680_105,
            ),
            // (the terms of the series of a_3 grow again after its 1 + a_3 - a_i + n are positive)
            (
                (&[55.24, 55.240_001, -0.87, 51.03], &[17.79, -39.49, -50.97, -46.83], -3000.0),
                100.085_095_585_652_68,
            ),
            // (small a_i - a_j, so that the terms of the algebraic part cancel)
            ((&[0.5, 0.501, 0.502], &[1.25, -0.75, 2.5], -2e5), -0.032_631_251_264_031_06),
            (
                (&[0.02, 0.03, 0.01, 0.04], &[-0.01, 0.05, 0.06, -0.02], -2e4),
                0.711_858_233_663_966_2,
            ),
        ],
    );
    // (the terms of the series of a tiny a_1 grow after the second one, to 1e41 times its size:
    // no bound shows that one of them bounds the rest)
    let (a, b) = ([2.0_f64.powi(-60), 0.125, 0.25], [-79.5, -144.25, -239.5]);
    assert_eq!(hyppfq(a, b, -1732.0), None);
    // (and here they grow from the fourth one on, long before n = |z|)
    // Fixed-point series, Arb references.
    let (a, b) = ([2.0_f64.powi(-70), -19.75, -29.625], [1.0, -219.75, -229.625]);
    xsref::assert_close(hyppfq(a, b, -100.0).unwrap(), 1.0, 0.0, (a, b));
    // (the parameters of the series are positive from n = 2^60 on)
    let (a, b) = ([0.5, 2.0_f64.powi(60)], [2.0_f64.powi(54), 1.25]);
    xsref::assert_close(hyppfq(a, b, -1.75).unwrap(), 0.069_970_798_907_626_03, 0.0, (a, b));
}

#[test]
fn test_hyppfq_continuation() {
    // mpmath references at 50 and 120 digits
    let (a, b) = ([0.5, 1.25, 2.75, 3.375], [3.25, 4.75, 1.75]);
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            ((&a[..], &b[..], -10.0), 0.475_228_739_431_369_9),
            ((&a, &b, -1e3), 0.059_103_932_783_523_536),
            ((&a, &b, -1e6), 0.001_886_952_243_591_441_8),
            (
                (&[0.5, 1.25, 2.75, 3.375, 0.125], &[3.25, 4.75, 1.75, 2.5], -50.0),
                0.865_198_007_619_403_1,
            ),
            (
                (&[0.5, 1.25, 2.75, 3.375, 0.125, 1.0625], &[3.25, 4.75, 1.75, 2.5, 0.375], -7.5),
                0.888_755_695_438_054,
            ),
            // Cancellation within the inverse series (Arb).
            ((&[-0.00628, 20.5, 21.4], &[5.81, -67.3], -6.0), 0.996_629_464_547_377_8),
            ((&[1.36, 83.9, -0.121, 82.5], &[-30.1, -53.1, 0.741], -9.9), 0.085_813_921_782_724_35),
            // Euler reexpansion at z = -1 (#3528, #3529), r_hyppfq and Arb references.
            ((&[8.219, 8.2, 8.834], &[-6.442, -6.885], -1.0), 435_581_576.744_077),
            (
                (&[6.052, 4.905, -2.527, 8.543], &[-7.088, -6.357, -2.035], -1.0),
                -130_106_290.405_198_3,
            ),
            (
                (&[4.14, 5.513, -3.419, -0.4904, 3.711], &[-8.818, -7.912, 1.816, -8.763], -1.0),
                7_832.002_772_132_371,
            ),
            ((&[8.187, 9.187, 1.74], &[-7.453, 0.3946], -1.0), -46.570_554_545_225_02),
            (
                (&[0.9028, 3.911, 3.101, 8.233], &[-6.279, -1.681, -4.717], -1.0),
                10_352_174.103_335_371,
            ),
            // The geometric tail needs more terms than the first omitted state alone (Arb).
            ((&[31.04, 7.25, 4.0, 3.0], &[4.25, 2.0, -1e-13], -0.8368), 311_371_588.714_895_07),
            // by `pfq_weniger`
            ((&[0.5, 1.25, 2.75, 3.5], &[3.25, 4.75, 1.75], -1.0), 0.839_958_420_055_184_8),
            (
                (&[0.5, 1.25, 2.75, 3.5, 0.125], &[3.25, 4.75, 1.75, 2.5], -1.25),
                0.987_921_427_741_094,
            ),
        ],
    );
    // integer a_i - a_j, where it is a limit; Arb references, as the sum of the residues of the
    // integrand of DLMF 16.5.1
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            // Li_3(z) / z and Li_4(z) / z
            ((&[1.0; 4], &[2.0; 3], -40.0), 0.361_479_025_355_404_44),
            ((&[1.0; 4], &[2.0; 3], -1e12), 3.561_375_815_418_521_6e-9),
            ((&[1.0; 5], &[2.0; 4], -1e4), 0.037_150_546_634_823_31),
            // (1 + 11 z + 11 z^2 + z^3) / (1 - z)^5
            ((&[2.0; 4], &[1.0; 3], -3.0), 0.039_062_5),
            // the b_j - a_i are integers too
            ((&[5.0, 5.0, 3.0, 3.0], &[1.0, 4.0, 2.0], -8.5), -4.548_075_461_510_543e-6),
            ((&[5.0, 2.0, 5.0, 5.0], &[1.0, 4.0, 4.0], -6e10), -3.215_020_574_792_095_3e-55),
            // mixed singleton and integer-gap classes
            ((&[0.25, 1.25, 3.25, 0.75], &[2.0, 1.5, 0.375], -1e3), 0.077_230_437_610_217_39),
            ((&[0.25, 2.25, 0.4, 0.2], &[-0.09, 0.09, -0.1], -1e5), -0.200_407_818_366_898_08),
            (
                (&[0.25, 2.25, 1.25, 0.4, 0.2], &[-0.09, 0.09, -0.1, 1.3], -1e5),
                -0.183_407_232_353_761_9,
            ),
            // Simple and double poles, including zeros of reciprocal Gamma factors (Arb).
            ((&[12.125, 13.125, 13.0], &[6.6, 7.3], -130.0), -7.698_948_366_791_585e-35),
            ((&[12.25, 12.25, 13.0], &[14.25, 16.25], -130.0), 5.679_222_706_193_135e-22),
            ((&[12.25, 13.25, 29.9], &[10.25, 7.3], -10.0), 5.535_985_944_972_213e-28),
            // The terms fall below the normal double-double range before the tail settles.
            (
                (&[-38.25, -38.25, -2.875, -7.125], &[27.4, -13.85, 26.1], -21500.0),
                -2.136_150_464_951_355_5e126,
            ),
            // boundary around z = -1, near/exact integer diffs, and genuine b_j = 1 with tiny a_j
            // (mpmath 60-dps)
            ((&[0.5, 1.25, 2.75], &[2.25, 3.5], -1.0 - f64::EPSILON), 0.843_791_691_785_246_3),
            ((&[0.5, 1.25, 2.75], &[2.25, 3.5], -1.0), 0.843_791_691_785_246_4),
            (
                (&[0.5, 1.25, 2.75], &[2.25, 3.5], -1.0 + f64::EPSILON / 2.0),
                0.843_791_691_785_246_4,
            ),
            ((&[0.5, 1.25, 2.75], &[2.25, 3.5], -1.01), 0.842_648_061_384_124_5),
            ((&[0.5, 1.5 + 1e-8, 2.75], &[2.25, 3.5], -2.0), 0.716_075_583_409_688_4),
            ((&[0.5, 1.5, 2.75], &[2.25, 3.5], -2.0), 0.716_075_584_737_973_7),
            ((&[2.0_f64.powi(-60), 0.5, 1.25], &[1.0, 2.5], -2.0), 1.0),
            // zero inner polynomial term and mixed exact-integer class + cancelling singletons
            (
                (&[0.5, 1.5 - 2.0_f64.powi(-40), 1.75], &[2.5, 1.0], -2.0_f64.powi(40)),
                7.959_621_827_055_401e-7,
            ),
            (
                (&[0.5, 0.5 + 2.0_f64.powi(-32), 2.75, 3.75], &[2.25, 3.5, 4.125], -1000.0),
                0.191_031_737_123_466_5,
            ),
            // near-pole `b_j` resolved by double-double continuation (Arb references)
            ((&[-1.5, 0.75, -0.125, -77.75], &[-3.75, -78.875, 21.5], -2.0), 1.441_597_903_532_934),
            (
                (
                    &[0.17549, -33.943, -0.1108, 0.011_587, 0.041_28],
                    &[-48.912, 0.001_225_3, 29.137, 0.009_330_8],
                    -6.5618,
                ),
                1.118_370_664_887_746,
            ),
        ],
    );
    // At the Euler work limit, the final error check accepts the tail (Arb).
    let a = [2.9, 0.0013, 0.0527, 97.8, -0.452, -2.35];
    let b = [-0.284, -0.0504, -0.049, -6.23, 2.06];
    xsref::assert_cases(hyppfq_at, 1e-13, &[((&a[..], &b[..], -1.0), -32.128_086_374_212_98)]);
    // At the inverse series work limit the terms are still growing or the prefix overflows.
    let (a, b) = ([200.0, 200.1, 200.2], [-190.5, -190.2]);
    assert_eq!(hyppfq(a, b, -3.0), None);
    assert_eq!(hyppfq(a, b, -5.0), None);
}

#[test]
fn test_hyppfq_taylor() {
    // Arb at the binary64 inputs. The 4F3 loses over 900 bits in the series at -3/4.
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            // The tiny lower parameter is outside the Euler recurrence's safe range.
            ((&[8.219, 8.2, 8.834], &[1e-150, -6.885], -1.0), -3.328_489_261_087_344e154),
            ((&[62.7, 60.7, 72.1], &[0.266, 47.4], -1.0), 5.014_164_060_753_089e-22),
            ((&[86.0, 12.8, 98.3], &[-0.00331, 0.00389], -0.984), 3.749_142_277_190_315e-8),
            ((&[77.5, 75.5, 32.3, 11.7], &[-20.3, -26.4, -25.1], -1.0), 2.427_894_157_713_717_4e76),
            (
                (&[5.92, 7.19, 8.55, 5.94, 5.84], &[3.37, -0.152, -6.63, -6.75], -1.07),
                75_794_004_820_866.86,
            ),
            // Several steps in 1/z, with coincident, integer-spaced and distinct upper parameters.
            ((&[1.0; 3], &[-10.5; 2], -100.0), 0.622_071_953_287_257_6),
            ((&[76.5, 77.5, 67.2], &[71.5, -28.2], -26.8), -3.163_562_856_210_033_4e-82),
            ((&[1.07, 47.8, 45.3, 10.2], &[-54.01, -31.96, 46.7], -5.49), -555_975_006_033_659.9),
            // At -1 the series at -3/4 still has large terms after 10,000 steps.
            ((&[100.0; 3], &[-120.5; 2], -1.0), -1.941_895_074_113_389e123),
            ((&[99.0; 4], &[-99.5; 3], -1.0), -2.278_421_796_258_510_4e250),
            ((&[99.0; 5], &[-10.5; 4], -1.0), 4.022_187_416_510_740_6e172),
            ((&[80.0; 8], &[0.5; 7], -1.0), 8.826_427_344_170_425e257),
        ],
    );
}

#[test]
fn test_hyppfq_fixed_inverse_series() {
    // Arb references for cancellation within the inverse series of DLMF 16.8.8.
    let a = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8];
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            ((&a[..5], &[-10.5; 4], -2.0), 1_309.302_931_099_139),
            ((&a, &[-10.5; 7], -2.0), 1.310_453_201_241_394e25),
            // Cancellation also between the terms of the connection formula.
            ((&[0.125, 0.25, 0.375, 10.8, 10.4], &[-10.5; 4], -3.0), 30_561_768_949_727.33),
        ],
    );
}

#[test]
fn test_hyppfq_closed_forms() {
    // The formulas `section/number` of
    // https://functions.wolfram.com/HypergeometricFunctions/HypergeometricPFQ/03/01/, whose
    // special functions are evaluated with Arb
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            // 04/0004: Li_q(z) / z, also for z < -1 with integer a_i - a_j
            ((&[1.0; 4], &[2.0; 3], 0.5), 1.074_426_387_216_080_4),
            ((&[1.0; 4], &[2.0; 3], -0.75), 0.922_271_471_587_279_3),
            ((&[1.0; 4], &[2.0; 3], -2.0), 0.834_141_681_983_285_6),
            ((&[1.0; 5], &[2.0; 4], 0.9375), 1.075_162_383_357_896_7),
            // 06/0008: 3 zeta(3) / 4, and 06/0007 for q = 4 and 6
            ((&[1.0; 4], &[2.0; 3], -1.0), 0.901_542_677_369_695_7),
            ((&[1.0; 5], &[2.0; 4], -1.0), 7.0 * PI.powi(4) / 720.0),
            ((&[1.0; 7], &[2.0; 6], -1.0), 31.0 * PI.powi(6) / 30240.0),
            // 04/0003: a^q Phi(z, q, a) with the Lerch transcendent
            ((&[1.0, 0.25, 0.25, 0.25], &[1.25; 3], -1.0), 0.993_051_520_249_976_6),
            ((&[1.0, 0.25, 0.25, 0.25], &[1.25; 3], 0.875), 1.008_602_569_162_220_2),
            ((&[1.0, 0.375, 0.375, 0.375, 0.375], &[1.375; 4], -0.5), 0.997_372_909_080_830_9),
            // 04/0002: a sum of 2F1(a, a_k; a_k + 1; z), also for z < -1
            ((&[0.375, 0.25, 0.625, 0.875], &[1.25, 1.625, 1.875], 0.75), 1.011_649_399_153_953_5),
            ((&[0.375, 0.25, 0.625, 0.875], &[1.25, 1.625, 1.875], -1.25), 0.985_603_765_207_305_6),
            ((&[0.375, 0.25, 0.625, 0.875], &[1.25, 1.625, 1.875], -3.0), 0.970_328_335_697_056_8),
            (
                (&[2.375, 0.25, 0.625, 0.875, 1.5], &[1.25, 1.625, 1.875, 2.5], -0.9),
                0.962_230_307_834_818_8,
            ),
            (
                (&[2.375, 0.25, 0.625, 0.875, 1.5], &[1.25, 1.625, 1.875, 2.5], -30.0),
                0.701_332_543_330_772_8,
            ),
            // 04/0010: a rational function of z
            ((&[2.0; 4], &[1.0; 3], -0.5), -20.0 / 81.0),
            ((&[2.0; 4], &[1.0; 3], 0.5), 300.0),
            ((&[2.0; 6], &[1.0; 5], -0.25), 0.236_544),
            // 06/0001: digamma functions of the a_k
            ((&[1.0, 0.25, 0.5, 0.75], &[1.25, 1.5, 1.75], -1.0), 0.975_967_713_426_429_7),
            (
                (&[1.0, 0.25, 0.5, 0.75, 2.375], &[1.25, 1.5, 1.75, 3.375], -1.0),
                0.982_477_625_546_169_4,
            ),
            // 06/0009: zeta(3) and ln 2
            ((&[1.0; 4], &[3.0; 3], -1.0), 0.966_812_171_669_881_1),
            ((&[1.0; 5], &[3.0; 4], -1.0), 0.988_341_738_313_950_6),
            // 06/0010: pi^3 / 32, and Hurwitz zeta functions for q = 4
            ((&[1.0, 0.5, 0.5, 0.5], &[1.5; 3], -1.0), PI.powi(3) / 32.0),
            ((&[1.0, 0.5, 0.5, 0.5, 0.5], &[1.5; 4], -1.0), 0.988_944_551_741_105_3),
            // 30/0012 and 30/0013 for d = 1/4
            (
                (
                    &[1.0, 1.0, 1.0, 0.25, 0.25, 1.75, 1.75],
                    &[2.0, 2.0, 1.25, 1.25, 2.75, 2.75],
                    -1.0,
                ),
                0.996_208_699_633_151_4,
            ),
            (
                (
                    &[1.0, 1.5, 1.5, 0.25, 0.25, 0.75, 0.75],
                    &[0.5, 0.5, 1.25, 1.25, 1.75, 1.75],
                    -1.0,
                ),
                0.949_477_168_790_850_3,
            ),
        ],
    );
}

#[test]
fn test_hyppfq_fourth_factorial_near_zeros() {
    // Arb at the exact binary64 inputs, including both sides of a phase zero
    // whose unprojected cosh exceeds the binary64 range.
    let b = [0.75, 0.25, 0.5];
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            ((&[], &b, -228.397_683_176_406_08), -1.043_089_477_112_341_7e-11),
            ((&[], &b, -4_077_041_393.250_833_5), -3.932_410_847_757_101e296),
            ((&[], &b, -4_077_041_393.250_834_5), 1.264_158_791_805_205_9e296),
        ],
    );
    xsref::assert_cases(hyppfq_at, 0.0, &[((&[], &b, -5_993_085_003.607_709), f64::INFINITY)]);
}

#[test]
fn test_hyppfq_at_one() {
    // +inf where the series diverges, for sum(b) <= sum(a)
    let a = [0.5, 1.5, 2.5, 3.5];
    xsref::assert_cases(
        hyppfq_at,
        0.0,
        &[
            ((&a, &[1.25, 2.25, 3.25], 1.0), f64::INFINITY),
            ((&a, &[1.25, 2.25, 4.5], 1.0), f64::INFINITY),
        ],
    );
    // Arb values where it converges, as to zeta(6) (30/0011 of the formulas above).
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            ((&a, &[1.25, 2.25, 4.75], 1.0), 8.237_992_263_495_638),
            ((&[1.0; 7], &[2.0; 6], 1.0), 1.017_343_061_984_449_2),
            ((&[1.0, 0.25, 0.25], &[1.25; 2], 1.0), 1.074_833_072_156_694_4),
            ((&a, &[1.25, 2.25, 4.501], 1.0), 1_722.752_462_321_898_4),
            ((&[1.0, 3.5, 6.5, 0.75], &[2.5, 5.5, 3.751], 1.0), 264.251_066_774_334_07),
            // Large excess (#3526) and cancellation (#3527), from r_hyppfq's Arb tail.
            ((&[-30.05, -28.05, 0.5708], &[2.681, 23.77], 1.0), 162_418.025_673_686_5),
            (
                (&[-14.87, -13.87, -9.102, -12.61], &[22.14, 24.35, -9.744], 1.0),
                0.007_448_935_299_077_74,
            ),
            (
                (&[-32.51, -30.51, -5.211, 11.61, 14.44], &[12.4, 6.88, 3.474, 24.13], 1.0),
                -33_282.204_436_795_7,
            ),
            ((&[-34.89, -1.276, 0.6528], &[0.006_919, -10.48], 1.0), -281.936_843_829_949),
            // The terms underflow after settlement, with a_i <= b_i for the sorted pairs.
            ((&[-72.5, -74.5, -11.5], &[4.0, 1.125], 1.0), 3.286_446_952_758_461_4e28),
            // Each partial sum is finite, but summing their unscaled magnitudes overflows.
            ((&[0.375, -2.14, -3.15, -7.12], &[2.0, 2.1, 1e-306], 1.0), 3.715_054_504_387_745e305),
        ],
    );
    // Arb references at the exact binary64 inputs for the two 3F2 cancellation cases in #3527.
    xsref::assert_cases(
        hyp3f2_and_hyppfq,
        1e-13,
        &[
            (([-37.61, 23.01, -1.464], [0.06525, -9.23], 1.0), 13_518.023_231_573_253),
            (([2.524, 0.6235, -41.79], [-0.06596, 2.65], 1.0), 0.391_807_082_610_467_2),
        ],
    );
    // Rescaled ratios can underflow on the first step, too. The paired bound includes n!.
    let tiny = DENORM_MIN;
    let b = [2.0, 4.0];
    let a = [tiny, 0.25, 1.0_f64.next_down()];
    xsref::assert_cases(hyppfq_at, 0.0, &[((&a, &b, 1.0), 1.0)]);
    let a = [tiny, 1.0_f64.next_up(), 1.25];
    let b = [0.125, 5.0];
    assert_eq!(hyppfq(a, b, 1.0), Some(1.0));
    let a = [tiny, 0.25, (-1.0_f64).next_down()];
    assert_eq!(hyppfq(a, [2.0, 4.0], 1.0), Some(1.0));
    // A rescaled term can also overflow.
    let a = [0.375, -2.14, -3.15, -7.12];
    assert_eq!(hyppfq(a, [2.0, 2.1, 3.125e-309], 1.0), Some(1.188_817_441_404_078e308));
    // Cancellation still prevents an accurate estimate at the last dyadic prefix.
    // The fixed-point retry resolves it, as well as the nonnormal terms above.
    let a = [1.514, 0.066, 0.319, -53.28, 0.496, 16.216, -0.967, -13.875];
    let b = [-1.099, 0.664, -0.003, -15.843, -0.037, -24.889, -0.015];
    assert_eq!(hyppfq(a, b, 1.0), Some(-10_369_438_568_842_918.0));
    // sum(b) - sum(a) = 2^-99 - 254 2^-200 > 0 is within the rounding errors of the sums
    let pow2 = |n| 2.0_f64.powi(n);
    let mut a = vec![0.5, 0.5, pow2(-54), pow2(-54), pow2(-99)];
    a.extend([pow2(-200); 254]);
    let mut b = vec![1.0, pow2(-53)];
    b.extend([pow2(-106); 256]);
    assert_eq!(hyppfq(&a, &b, 1.0), None);
}

#[test]
fn test_hyppfq_trilogarithm() {
    // Arb Li_3(z)/z at the exact binary64 arguments (DLMF 25.12.10).
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            ((&[1.0; 4], &[2.0; 3], 1.0), 1.202_056_903_159_594_3),
            ((&[1.0; 4], &[2.0; 3], 1.0 - 2.0_f64.powi(-30)), 1.202_056_902_747_132_8),
        ],
    );
}

#[test]
fn test_hyppfq_none() {
    // the sum cancels too much, and is too long to be exact
    assert_eq!(hyppfq([-20_000.0, 0.5, 0.5], [1.5, 1.5, 1.5], 2e4), None);
    assert_eq!(hyppfq([0.5, 1.5], [], 0.5), None);
    // The residue recurrence and its initial weight can each exhaust the tolerance (Arb).
    let a = [
        1.25,
        2.25,
        3.690_000_000_000_002_6,
        3.560_000_000_000_001_4,
        3.430_000_000_000_006,
        3.310_000_000_000_002,
        3.180_000_000_000_001,
        2.249_500_000_000_006,
    ];
    let b = [
        0.25,
        3.25,
        -0.449_999_999_999_999_07,
        -0.514_999_999_999_999_5,
        -0.574_999_999_999_999_1,
        -0.599_999_999_999_998_5,
        -0.639_999_999_999_999_5,
    ];
    let repeated = [1.0, 1.0, 1.00085, 1.53, 1.625, 1.7, 1.8, 1.9];
    for (a, b, z, expected) in [
        (a, b, -999_999.999_999_999_3, -5.406_464_514_231_134e-12),
        (repeated, [0.555_555_555_555_577_8; 7], -1e46, -8.934_753_042_447_736e-45),
    ] {
        if let Some(actual) = hyppfq(a, b, z) {
            xsref::assert_close(actual, expected, 1e-13, (a, b, z));
        }
    }
}

#[test]
fn test_hyppfq_conformal() {
    // the sum cancels too much; Wolfram reference
    let (a, b) = ([10.5, 8.25, 9.75, 7.5], [0.5, 1.25, 0.75]);
    xsref::assert_cases(hyppfq_at, 1e-13, &[((&a, &b, -0.5), 891.432_204_916_963_3)]);
}

#[test]
fn test_hyp_macro() {
    use xsf::hyp;

    assert_eq!(hyp![1.0, 2.0; 3.0; -0.5], hyppfq([1.0, 2.0], [3.0], -0.5));
    assert_eq!(hyp![1.0, 2.0, 3.0; 4.0, 5.0; 0.25,], hyppfq([1.0, 2.0, 3.0], [4.0, 5.0], 0.25));
    assert_eq!(hyp![0.5; 1.5,; 0.3], hyppfq([0.5], [1.5], 0.3));
    // empty lists
    assert_eq!(hyp![; ; 0.7], hyppfq([], [], 0.7));
    assert_eq!(hyp![0.5; ; -0.3], hyppfq([0.5], [], -0.3));
    assert_eq!(hyp![; 1.5; 0.3], hyppfq([], [1.5], 0.3));
    // each argument is evaluated once, in order
    let mut n = 0.0;
    let mut next = || {
        n += 1.0;
        n
    };
    assert_eq!(hyp![next(), next(); next(); 0.1 * next()], hyppfq([1.0, 2.0], [3.0], 0.4));
    assert_eq!(n, 4.0);
}

#[test]
fn test_hyp2f2_series_sum_above_1e154() {
    // the squared partial sums of the error estimate overflow
    let input = ([76.5, 4.25], [-0.25, -18.75], 200.0);
    xsref::assert_cases(hyp2f2_at, 1e-13, &[(input, 7.879_700_512_996_357e201)]);
}

#[test]
fn test_hyppfq_series_sum_above_1e154_rounding() {
    // the rounding of a + n adds up, so the estimate of the f64 series was too small
    let a = 255.999_999_999_999_97;
    let input = (&[a; 3][..], &[256.0; 3][..], 700.0);
    xsref::assert_cases(hyppfq_at, 5e-14, &[(input, 1.014_232_054_734_890_5e304)]);
}

#[test]
fn test_hyp1f2_series_sum_near_max() {
    // the error estimate of the series sum 1.2e308 overflowed
    xsref::assert_cases(hyp1f2_at, 1e-13, &[((-2.0, [5e-308, 1.0], -2.0), 1.2e308)]);
}

#[test]
fn test_hyppfq_series_sum_above_1e154_rounding_below() {
    // the roundings of a + n and b + n go the other way
    let (a, b) = (255.000_000_000_000_03, 254.999_999_999_999_97);
    let input = (&[a; 3][..], &[b; 3][..], 355.0);
    xsref::assert_cases(hyppfq_at, 5e-14, &[(input, 1.494_655_400_472_756_6e154)]);
}

#[test]
fn terminating_balanced_at_one() {
    let a = [-15.0, 16.75, 17.75];
    let b = [19.25, 1.25];
    // Exact rational terminating sum, rounded to binary64.
    let expected = -8.365_822_909_815_323e-8;
    xsref::assert_cases(
        hyppfq_at,
        0.0,
        &[
            ((&a, &b, 1.0), expected),
            ((&[-16.0, a[0], a[1], a[2]], &[-16.0, b[0], b[1]], 1.0), expected),
        ],
    );
    xsref::assert_cases(hyp3f2_at, 0.0, &[(([a[2], a[0], a[1]], [b[1], b[0]], 1.0), expected)]);
    assert_eq!(xsf::hyppfq([-3.0, 3.0, 4.5], [2.0, 3.5], 1.0), Some(0.0));
    let input = (&[-3.0, 3.0, 4.5][..], &[-1.0, 6.5][..], 1.0);
    xsref::assert_cases(hyppfq_at, 0.0, &[(input, f64::INFINITY)]);
}

#[test]
fn test_hyppfq_hyper_bcc() {
    let a = [0.5; 4];
    let b = [1.0; 3];
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            // Guttmann, J. Phys. A 43 (2010) 305205, section 2.1 at z = 1.
            ((&a, &b, 1.0), 1.118_636_387_164_187_1),
            // Arb integration at the exact binary64 argument, with the near-one endpoint layer.
            ((&a, &b, 0.999_999_999_995_261_2), 1.118_636_387_151_514),
        ],
    );
}

#[test]
fn test_hyppfq_exact_euler_prefix() {
    // Arb at the binary64 inputs, including integer upper gaps and a subnormal lower.
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            ((&[14.5, 13.3, 36.3], &[-14.6, 21.5], -1.92), 0.179_898_312_633_945_46),
            ((&[14.5, 13.3, 36.3], &[1e-310, 21.5], -1.92), 1.563_434_133_049_705_2e301),
            ((&[-61.5, -60.5, -54.9], &[-60.03, 48.34], -1.47), 0.000_507_346_118_236_955),
            ((&[37.5, 39.5, 2.4, 18.0], &[2.38, 0.31, 15.5], -2.54), 2.953_175_923_390_772e-11),
            (
                (&[13.86, 16.61, -0.485, 2.636], &[0.3412, -11.05, 3.587], -2.436),
                -80.265_586_964_032_05,
            ),
            (
                (&[-0.00125, 86.5, -0.504, 0.0244], &[0.0059, -6.93, -11.5], -2.07),
                1.074_387_876_102_394,
            ),
        ],
    );

    // Arb gives -2^1024 to 53 bits. The error interval straddles overflow through the last term.
    assert_eq!(hyppfq([24.0, 19.0, 1.0], [18.0, DENORM_MIN], -3.0), None);
}

#[test]
fn test_hyppfq_euler_tail() {
    // Arb at the binary64 inputs, including an integer upper gap and a subnormal lower.
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            ((&[82.0, 85.0, 41.5], &[44.2, -21.1], -2.37), -8.131_563_473_679_056e-23),
            ((&[-42.8, -22.6, -61.6], &[61.9, -88.1], -3.36), 2.240_339_954_330_293e-5),
            (
                (&[56.7, 0.00156, 22.6, 0.0471], &[56.9, -57.6, -3.77], -1.5),
                0.998_762_974_119_125_3,
            ),
            (
                (&[-0.0256, -0.00808, -0.307, -0.0558], &[1e-310, -86.2, -0.0759], -2.62),
                -1.434_468_503_142_470_6e304,
            ),
            // Both bounds contract, but only the tighter one suffices at the term limit.
            (
                (&[0.0221, -0.276, 0.00503, 99.2], &[-35.4, -8.94, -0.00515], -1.879),
                1.383_106_166_414_112_9,
            ),
            // Correlated Euler errors in the backward sum and geometric tail (Arb).
            ((&[41.1, 5.45, 11.9], &[0.393, -15.8], -1.0), -778_084.655_244_766_6),
            ((&[-1.5; 9], &[-4.5; 8], -1.0), 1.000_012_598_303_711_4),
        ],
    );
}

#[test]
fn test_hyppfq_euler_correction() {
    // Arb at the binary64 inputs. The tail contracts but exceeds tolerance at the exact prefix.
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            ((&[14.5, 13.3, 36.3], &[-14.6, 21.5], -8.0), -4.550_893_616_445_482e-9),
            ((&[197.5, 4.673, 0.624], &[-0.01, -34.15], -2.48), 3.059_576_109_111_260_3),
            (
                (&[0.0221, -0.276, 0.00503, 99.2], &[-35.4, -8.94, -0.00515], -2.23),
                1.353_713_621_507_119_3,
            ),
            ((&[12.4, 13.4, 51.5, 0.7], &[-2.92, -0.0988, 0.00257], -3.41), 1.366_385_155_161_353),
            (
                (&[-0.0502, -0.115, 61.4, 0.00466], &[1e-310, -34.8, -8.23], -3.47),
                3.418_941_905_639_661_5e306,
            ),
        ],
    );
}

#[test]
fn test_hyppfq_disk_fixed() {
    // Arb at the exact binary64 inputs. The largest term exceeds the sum by up to 6e90.
    xsref::assert_cases(
        hyppfq_at,
        0.0,
        &[
            ((&[36.6, -29.5, 61.4], &[-76.7, -52.3], -0.398), -126_262.179_682_892_72),
            ((&[28.8, 13.6, 20.4, 32.1], &[1.19, -24.3, 23.4], -0.211), -22_573_755_390.252_52),
            (
                (&[34.25, 36.25, -57.8, 83.6], &[12.7, 63.9, 59.2], 0.216),
                1.917_977_062_919_285_4e-10,
            ),
            (
                (&[34.25, 36.25, -57.8, 83.6], &[12.7, 63.9, 59.2], 0.968),
                -1.758_509_993_322_405_4e-25,
            ),
            (
                (&[34.25, 36.25, -57.8, 83.6], &[2e-310, 63.9, 59.2], 0.216),
                1.029_479_201_199_461_7e308,
            ),
            (
                (&[9.375, 10.375, -3.1, -2.9, 6.7, 7.5], &[-6.9, -6.6, -7.8, 7.7, -7.9], -0.77),
                -829_432_404_002.849_2,
            ),
            (
                (&[9.0, 4.25, 12.0], &[3.25, 11.0], (-0.5_f64).next_down()),
                -2.773_504_163_444_308_5e-18,
            ),
        ],
    );

    // The fixed-point retry requires a normal or infinite result. Arb gives zero, a subnormal, a
    // value below half a subnormal unit and an overflow, respectively.
    assert_eq!(hyppfq([9.0, 4.25, 12.0], [3.25, 11.0], -0.5), None);
    for a in [1800.0, 1900.0] {
        assert_eq!(hyppfq([a, 4.25, 0.5], [3.25, -0.5], -0.5), None);
    }
    let y = hyppfq([34.25, 36.25, -57.8, 83.6], [1e-310, 63.9, 59.2], 0.216);
    assert_eq!(y, Some(f64::INFINITY));
}

#[test]
fn test_hyppfq_fixed_near_one() {
    // Arb at the exact binary64 inputs. The largest term exceeds the sum by 6e31 to 4.5e45.
    xsref::assert_cases(
        hyppfq_at,
        0.0,
        &[
            (
                (&[-85.5, 61.3, -0.189, -1.16], &[0.706, 0.00648, 2.07], 0.9655),
                -307_167.131_311_519_6,
            ),
            (
                (&[0.831, -0.402, -64.7, 0.473], &[-14.3, -0.809, -0.095], 0.9996),
                -3.622_555_114_798_023_3,
            ),
            (
                (&[2.92, -65.7, 27.3, -0.00104, 0.023], &[1.64, -2.08, -0.517, 2.8], 0.9931),
                0.998_595_470_403_434_3,
            ),
            (
                (&[41.5, -49.1, 5.37, 36.9, 7.07, 33.7], &[16.8, 1.36, 56.3, 24.1, -9.41], 0.9694),
                5_469.313_478_883_346,
            ),
        ],
    );
}

#[test]
fn test_hyppfq_endpoint_near_one() {
    // Arb at the exact binary64 inputs. The series needs 2.5e4 to 7.7e4 terms.
    xsref::assert_cases(
        hyppfq_at,
        0.0,
        &[
            (
                (&[-21.4, 21.9, 26.9, 18.1], &[9.01, -9.45, 20.5], 0.9989),
                3.433_716_742_651_011_7e75,
            ),
            (
                (&[11.8, -0.618, 0.00431, 0.115, 0.2], &[60.3, -48.5, -0.00174, 0.304], 0.9991),
                -22_158_741.908_834_584,
            ),
            (
                (
                    &[0.589, -1.41, -50.1, 52.2, 53.8, 69.8],
                    &[16.9, -16.9, -21.1, -13.5, 56.7],
                    0.992,
                ),
                6.207_738_144_726_129e251,
            ),
        ],
    );
}

#[test]
fn test_hyppfq_below_one() {
    // Arb: the solutions of the differential equation about z = 1, matched at z = 1/2
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            // sum(b) - sum(a) is -1, so that a Gauss kernel of the tail is 1 / (1 - z)
            ((&[18.0, 5.5, 5.5], &[17.0, 11.0], 0.999_999_9), 779_099_530.466_435_4),
            ((&[2.5, 4.0, 7.5, 3.5], &[5.0, 5.5, 6.0], 0.999_999_9), 30_391_505.472_077_37),
            // a unit upper parameter next to z = 1
            ((&[1.0, 14.0, 14.0], &[12.0, 20.0], 1.0_f64.next_down()), 6.869_230_769_230_763),
            // the terms cancel
            ((&[-28.7, 10.7, 6.61], &[0.815, -10.7], 0.999_999), -22_010_160_702.182_28),
            ((&[62.8, -16.1, 132.0], &[88.4, 89.5], 0.9999), 6.388_586_029_461_752e-16),
            (
                (&[-16.5, 25.9, 21.5, 10.8], &[-1.53, 19.0, 28.7], 0.99999),
                -0.289_023_670_933_283_56,
            ),
            (
                (&[16.2, 27.4, 6.77, -27.3, 0.307], &[9.74, -10.1, 11.1, 14.8], 0.999_999_999_9),
                2.043_343_139_117_012,
            ),
            // the last two coefficients of the tail nearly vanish
            ((&[-62.075, -15.5, -27.5], &[-44.289, -57.5], 0.9999), -3.809_481_803_581_555e-14),
            // the estimated error of the tail is too small at the first prefix
            ((&[-26.68, -48.35, -14.93], &[-37.41, -45.33], 0.9999), 2.391_449_278_536_144e-14),
            // (1 - z)^-26 overflows
            ((&[19.0, 14.5, 6.0], &[9.0, 4.5], 1.0 - 1e-12), f64::INFINITY),
        ],
    );
}

#[test]
fn test_hyppfq_unity_large_parameters() {
    // The terms decay slowly, and only beyond n of about the squared parameters. Arb references.
    xsref::assert_cases(
        hyppfq_at,
        1e-13,
        &[
            ((&[-1.3, -27.8, 8.9], &[613.5, -633.6], 1.0), 0.999_172_622_041_786_1),
            ((&[1.1, -140.2, 6.5], &[-821.2, 688.7], 1.0), 1.001_775_896_294_681),
            ((&[-264.1, 1.6, 2.9, 3.1], &[-700.8, -1.5, 445.9], 1.0), 0.992_193_542_565_143_4),
            (
                (&[33.02, 29690.0, 45.83, 45810.0], &[34.02, 32340.0, 43210.0], 1.0),
                2.029_800_699_424_425_6e71,
            ),
            ((&[511.5, 42.0, 135.4, -804.8], &[-120.2, -385.7, 390.2], 1.0), f64::INFINITY),
            // a prefix overflows, and the rest has its sign
            ((&[1781.0, 443.7, 3869.0], &[1.09, 6100.0], 1.0), f64::INFINITY),
            // one of the terms overflows
            ((&[-793.1, 289.1, 652.4], &[-55.16, 1.439], 0.9999), f64::INFINITY),
            ((&[326.9, -7.04, 95.01], &[-763.6, -4.947], 1.0_f64.next_down()), f64::NEG_INFINITY),
        ],
    );
}

#[test]
fn test_hyppfq_unity_fixed() {
    // The absolute term mass exceeds the result by a factor of 2.5e18.
    let y = xsf::hyppfq([-48.4, -0.00408, -0.597], [0.0197, -4.88], 1.0);
    assert_eq!(y, Some(-0.356_737_034_180_966_75)); // Arb at the exact binary64 inputs

    // A term underflows before the sorted Gauss majorant applies.
    let y = xsf::hyppfq([-0.004, 0.24, 0.005, -65.1], [-0.02, -2.16, 84.5], 1.0);
    assert_eq!(y, Some(1.000_163_564_862_016_6));

    // The terms decay slowly, like n^-1.4.
    let y = xsf::hyppfq([0.003, -0.18, -0.03, -2.2], [-59.4, -19.7, 77.1], 1.0);
    assert_eq!(y, Some(-23_062_046.535_407_256));
    // At huge excess it is 2F1(-100.5, 70.5; 2; 1/2), whose terms cancel.
    let y = xsf::hyppfq([-100.5, 70.5, 5e40], [2.0, 1e41], 1.0);
    assert_eq!(y, Some(-2.242_811_614_705_025_5e-8));

    // The quadratic correction to the term ratio is still large at the last prefix.
    let y = xsf::hyppfq([2.0, 200.0, 200.0], [402.0, 0.125], 1.0);
    assert_eq!(y, Some(2.488_015_561_613_4e127)); // Arb with a bounded rising-factorial tail

    // The terms shrink below the initial grid, then grow again. Arb with a telescoping tail.
    let e = 1.0_f64 / 512.0;
    let a = [0.25, -0.25, 0.25, -0.25, e, e];
    let b = [99.5, -99.5, 99.5, -99.5, (2.0 * e).next_up()];
    assert_eq!(xsf::hyppfq(a, b, 1.0), Some(3_553_909_472.027_824_4));
}
