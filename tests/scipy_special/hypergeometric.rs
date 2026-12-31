use core::f64::consts::{E, PI};
use num_complex::{Complex64, c64};
use xsf::hyp0f1;
use xsref::{assert_close, assert_close_atol, assert_nan};

use crate::DENORM_MIN;

fn hyp0f1_f64((b, z): (f64, f64)) -> f64 {
    hyp0f1(b, z)
}

fn hyp0f1_c64((b, z): (f64, Complex64)) -> Complex64 {
    hyp0f1(b, z)
}

fn hyp0f1_both((b, z): (f64, f64)) -> [Complex64; 2] {
    [c64(hyp0f1(b, z), 0.0), hyp0f1(b, c64(z, 0.0))]
}

fn hyp0f1_parts((b, z): (f64, Complex64)) -> (f64, f64) {
    let y = hyp0f1(b, z);
    (y.re, y.im)
}

#[test]
fn test_hyp0f0_f64() {
    for (z, expected) in [(0.0, 1.0), (1.0, E), (-1.0, 1.0 / E)] {
        assert_close_atol(xsf::hyp0f0(z), expected, 0.0, 1e-15, z);
    }
}

#[test]
fn test_hyp0f0_c64() {
    for (z, expected) in [(c64(0.0, 0.0), 1.0), (c64(1.0, 0.0), E), (c64(0.0, PI), -1.0)] {
        assert_close_atol(xsf::hyp0f0(z), c64(expected, 0.0), 0.0, 1e-15, z);
    }
}

#[test]
fn test_hyp1f0_f64() {
    let hyp1f0 = |(a, z)| xsf::hyp1f0(a, z);
    xsref::assert_cases(
        hyp1f0,
        0.0,
        &[
            ((-1.0, -1.0), 2.0),
            ((0.0, -1.0), 1.0),
            ((1.0, -1.0), 0.5),
            ((2.0, -1.0), 0.25),
            ((-1.0, 0.0), 1.0),
            ((0.0, 0.0), 1.0),
            ((1.0, 0.0), 1.0),
            ((2.0, 0.0), 1.0),
            ((0.0, 1.0), 1.0),
            ((-1.0, 2.0), -1.0),
            ((0.0, 2.0), 1.0),
            ((1.0, 2.0), -1.0),
            ((2.0, 2.0), 1.0),
            // correctly rounded, where `1 - z` rounds up
            ((-1.0, -0.1), 1.1),
            // mpmath: (1 - z)^-a, near `f64::MAX`
            (
                (-3.040_181_842_519_321_2e16, -2.334_671_903_392_507e-14),
                f64::from_bits(0x7fef_ffff_ffff_fffe),
            ),
            ((1.311_547_269_609_478_6e16, 5.411_796_656_819_75e-14), f64::MAX),
            (
                (-4.230_104_975_855_333e16, 1.218_017_089_888_251_6e-16),
                f64::from_bits(0x3f77_b2e7_0ac3_9ce7),
            ),
        ],
    );
    assert_eq!(xsf::hyp1f0(-1.0, 1.0), 0.0);
    assert_nan(hyp1f0, &[(1.0, 1.0), (2.0, 1.0)]);
}

#[test]
fn test_hyp1f0_f64_inexact_1mz() {
    // `1 - z` rounds to 1 (gh-1613)
    let hyp1f0 = |(a, z)| xsf::hyp1f0(a, z);
    let (a, z) = (2f64.powi(60), 2f64.powi(-60));
    xsref::assert_cases(hyp1f0, 1e-15, &[((a, z), E), ((-a, z), 1.0 / E), ((a, -z), 1.0 / E)]);

    // mpmath: (1 - z)^-a
    xsref::assert_cases(
        hyp1f0,
        1e-14,
        &[
            ((-4.694_146_575_744_287_4e17, -1.114_329_277_760_014e-16), 5.214_157_846_371_395e22),
            ((2.161_946_778_091_621e17, -1.949_623_411_343_651_5e-15), 8.823_793_205_924_179e-184),
        ],
    );

    // `w^-a` overflows, but `(1 - z)^-a` does not
    let (a, z) = (-3.624_940_246_312_303_4e17, -1.949_623_411_343_651_5e-15);
    xsref::assert_cases(hyp1f0, 1e-12, &[((a, z), 8.463_801_622_536_752e306)]);

    // where both `w^-a` and `(1 - z)^-a` over- or underflow
    assert_eq!(xsf::hyp1f0(-16.0, -2f64.powi(64)), f64::INFINITY);
    let z = -3.0 * 2f64.powi(-54);
    assert_eq!(xsf::hyp1f0(-2f64.powi(67), z), f64::INFINITY);
    assert_eq!(xsf::hyp1f0(2f64.powi(67), z), 0.0);
    assert_eq!(xsf::hyp1f0(-2f64.powi(150), z), f64::INFINITY);
    assert_eq!(xsf::hyp1f0(2f64.powi(150), z), 0.0);
    assert_eq!(xsf::hyp1f0(-f64::MAX, -2f64.powi(64)), f64::INFINITY);
    assert_eq!(xsf::hyp1f0(f64::MAX, -2f64.powi(64)), 0.0);
    // a subnormal result, where `w^-a` underflows and `(1 + r/w)^-a` overflows
    let (a, z) = (720.0 * 2f64.powi(53), -2f64.powi(-53).next_up());
    xsref::assert_cases(hyp1f0, 1e-9, &[((a, z), 2.032_230_802_4e-313)]);

    // a subnormal result with an exact `w^-a`, which needs the low word of its logarithm
    assert_eq!(xsf::hyp1f0(2.0, -2f64.powi(512)), f64::MIN_POSITIVE / 4.0);
    let y = xsf::hyp1f0(10.323_232_323_232_324, -2f64.powi(99));
    assert_eq!(y, f64::from_bits(4_503_599_627_370_402));
}

#[test]
fn test_hyp1f0_c64() {
    assert_eq!(xsf::hyp1f0(-1.0, c64(-1.0, 0.0)), c64(2.0, 0.0));
    assert_eq!(xsf::hyp1f0(0.0, c64(-1.0, 0.0)), c64(1.0, 0.0));
    assert_eq!(xsf::hyp1f0(1.0, c64(-1.0, 0.0)), c64(0.5, 0.0));
    assert_eq!(xsf::hyp1f0(2.0, c64(-1.0, 0.0)), c64(0.25, 0.0));

    assert_eq!(xsf::hyp1f0(-1.0, c64(0.0, 0.0)), c64(1.0, 0.0));
    assert_eq!(xsf::hyp1f0(0.0, c64(0.0, 0.0)), c64(1.0, 0.0));
    assert_eq!(xsf::hyp1f0(1.0, c64(0.0, 0.0)), c64(1.0, 0.0));
    assert_eq!(xsf::hyp1f0(2.0, c64(0.0, 0.0)), c64(1.0, 0.0));

    assert_eq!(xsf::hyp1f0(-1.0, c64(1.0, 0.0)), c64(0.0, 0.0));
    assert_eq!(xsf::hyp1f0(0.0, c64(1.0, 0.0)), c64(1.0, 0.0));
    assert!(xsf::hyp1f0(1.0, c64(1.0, 0.0)).is_nan());
    assert!(xsf::hyp1f0(2.0, c64(1.0, 0.0)).is_nan());

    let z = c64(2.0, 0.0);
    for (a, expected) in [(-1.0, -1.0), (0.0, 1.0), (1.0, -1.0), (2.0, 1.0)] {
        assert_close_atol(xsf::hyp1f0(a, z), c64(expected, 0.0), 0.0, 1e-15, (a, z));
    }
}

#[test]
fn test_hyp1f0_c64_inexact_1mz() {
    // `1 - z` rounds to 1 for these `z`, and `a` amplifies that rounding (DLMF 15.4.6)
    let (a, t) = (2f64.powi(60), 2f64.powi(-60));
    let e_1pi = c64(E * 1f64.cos(), E * 1f64.sin());
    xsref::assert_cases(
        |z| xsf::hyp1f0(a, z),
        1e-15,
        &[(c64(t, 0.0), c64(E, 0.0)), (c64(-t, 0.0), c64(1.0 / E, 0.0)), (c64(t, t), e_1pi)],
    );

    // near the unit circle, e.g. `|1 - z|^2 = 1 + 2^-110` for the second
    let z = c64(2f64.powi(-54), 2f64.powi(-27));
    xsref::assert_cases(
        |a| xsf::hyp1f0(a, z).norm(),
        1e-4,
        &[(2f64.powi(64), 2.2844e222), (-2f64.powi(64), 4.3775e-223)],
    );
    let z = c64(2f64.powi(-55), 2f64.powi(-27));
    xsref::assert_cases(
        |a| xsf::hyp1f0(a, z).norm(),
        1e-12,
        &[(2f64.powi(120), 4.377_491_037_053_05e-223), (-2f64.powi(120), 2.284_413_586_539_76e222)],
    );

    // a tiny imaginary part
    let (a, z) = (5.0 * 2f64.powi(59), c64(-3.0 * 2f64.powi(-54), 2f64.powi(-220)));
    xsref::assert_close(xsf::hyp1f0(a, z).im, 5.912_748_258_875_43e-257, 1e-12, (a, z));

    // special values and signed zeros as for `(1 - z)^-a`
    let t = 2f64.powi(-60);
    let hyp1f0 = |(a, z)| xsf::hyp1f0(a, z);
    assert_eq!(xsf::hyp1f0(0.0, c64(f64::NAN, 0.0)), c64(1.0, 0.0));
    xsref::assert_nan(
        hyp1f0,
        &[(f64::MAX, c64(t, f64::INFINITY)), (f64::INFINITY, c64(0.125, 0.125))],
    );
    xsref::assert_cases(
        hyp1f0,
        0.0,
        &[
            ((0.0, c64(0.125, -0.125)), c64(1.0, 0.0)),
            ((-0.25, c64(-t, DENORM_MIN)), c64(1.0, -0.0)),
        ],
    );
}

/// Corresponds to `scipy.special.tests.test_basic.TestHyper.test_hyp0f1`
/// <https://github.com/scipy/scipy/blob/55053f8/scipy/special/tests/test_basic.py#L3144-L3168>
#[test]
fn test_hyp0f1() {
    // scalar input
    xsref::assert_cases(hyp0f1_f64, 1e-12, &[((2.5, 0.5), 1.214_827_026_899_997)]);
    xsref::assert_cases(hyp0f1_f64, 1e-15, &[((2.5, 0.0), 1.0)]);

    // float and complex input, expected values match mpmath
    xsref::assert_cases(
        |z| [c64(hyp0f1(3.0, z), 0.0), hyp0f1(3.0, c64(z, 0.0))],
        1e-12,
        &[
            (-1.5, [c64(0.584_936_592_291_43, 0.0); 2]),
            (-1.0, [c64(0.705_668_057_231_27, 0.0); 2]),
            (0.0, [c64(1.0, 0.0); 2]),
            (1.0, [c64(1.377_896_895_397_47, 0.0); 2]),
            (1.5, [c64(1.603_736_852_884_80, 0.0); 2]),
        ],
    );
}

/// Corresponds to `scipy.special.tests.test_basic.TestHyper.test_hyp0f1_gh5764`
/// <https://github.com/scipy/scipy/blob/55053f8/scipy/special/tests/test_basic.py#L3170-L3176>
/// which looks like a regression test for scipy/scipy#5764
#[test]
fn test_hyp0f1_gh5764() {
    // Just checks the point that failed; there's a more systematic test in test_mpmath
    // The expected value was generated using mpmath
    let input = (0.8, c64(0.5, 0.5));
    let expected = c64(1.613_971_977_644_111_5, 0.808_930_540_617_906_7);
    assert_close_atol(hyp0f1_c64(input), expected, 0.0, 1.5e-7, input);
}

#[test]
fn test_hyp0f1_b_one() {
    // hyp0f1(1, z) = I_0(2 sqrt(z)), which overflows for z above about 1.2744e5
    xsref::assert_cases(hyp0f1_f64, 1e-13, &[((1.0, 1.2e5), 1.171_443_671_889_55e299)]);
    assert_close(hyp0f1(1.0, 2e5), f64::INFINITY, 0.0, (1.0, 2e5));
    assert_close(hyp0f1(1.0, 1e300), f64::INFINITY, 0.0, (1.0, 1e300));
}

#[test]
fn test_hyp0f1_integer_b() {
    // Arb
    xsref::assert_cases(
        |(b, z)| xsf::hyp0f1(b, z),
        5e-16,
        &[
            ((1.0, 80.0), 5_580_118.452_192_597),
            ((3.0, 500.0), 6_046_981_551_458_777.0),
            ((4.0, 150.0), 9_533_911.364_759_227),
        ],
    );
}

#[test]
fn test_hyp0f1_b_below_one_large_positive_z() {
    assert_close(hyp0f1(-0.5, 1.3e5), f64::NEG_INFINITY, 0.0, (-0.5, 1.3e5));
    assert_close(hyp0f1(0.5, 1.28e5), f64::INFINITY, 0.0, (0.5, 1.28e5));
    assert_close(hyp0f1(-2.5, 1.3e5), f64::NEG_INFINITY, 0.0, (-2.5, 1.3e5));
}

#[test]
fn test_hyp0f1_large_negative_z() {
    // where `sqrt(-z)` is not exact, which shifts the phase of `J`; Arb references
    xsref::assert_cases(
        hyp0f1_f64,
        1e-14,
        &[
            ((2.5, -123_456.789), -3.348_689_981_141_865_5e-6),
            ((0.25, -1e30), -923.938_185_812_732),
        ],
    );
}

#[test]
fn test_hyp0f1_large_positive_z() {
    // where `sqrt(z)` is not exact, which shifts the argument of `I`; Arb references
    xsref::assert_cases(
        hyp0f1_f64,
        2e-15,
        &[
            ((1.5, 1.2e5), 5.576_897_043_451_142e297),
            ((0.2, 127_444.467_813_730_24), f64::INFINITY),
        ],
    );
    // The reflected Bessel I terms cancel with condition number 68 here (22 eps against Arb).
    xsref::assert_cases(hyp0f1_f64, 5e-15, &[((-20.5, 52.2), -2.688_688_593_930_493e-3)]);
}

#[test]
fn test_hyp0f1_large_order_prefactor() {
    // Arb references for the power and Gamma prefactor of the real Bessel I branch.
    xsref::assert_cases(
        hyp0f1_f64,
        2e-15,
        &[
            ((-28.34, 7222.0), -2.408_813_122_165_884_7e98),
            ((-25.39, 141.3), 2_733_837.913_844_515_6),
            ((28.34, 7222.0), 1.331_939_537_601_194_2e47),
        ],
    );
}

#[test]
fn test_hyp0f1_complex_large_z() {
    // where `sqrt(-z)` is not exact, which shifts the argument of `J`; Arb references
    xsref::assert_cases(
        hyp0f1_c64,
        1e-14,
        &[
            ((0.5, c64(-1e8, 10.0)), c64(0.813_200_097_194_249_9, 0.000_581_984_859_012_089_5)),
            ((2.3, c64(-1e6, 0.5)), c64(1.669_670_181_234_794_6e-6, -1.009_120_641_436_902_8e-9)),
        ],
    );
    // Arb; on the axis, for large `b`
    xsref::assert_cases(
        hyp0f1_both,
        2e-15,
        &[
            ((120.0, -1e6), [c64(9.954_127_356_827_383e-163, 0.0); 2]),
            ((120.0, -1.138e7), [c64(6.686_724_356_476_736e-226, 0.0); 2]),
            ((184.9, -5e6), [c64(-1.527_832_818_896_444_9e-281, 0.0); 2]),
        ],
    );
    assert_eq!(hyp0f1(120.0, c64(-1.138e7, 0.0)).im, 0.0);
}

#[test]
fn test_hyp0f1_asymptotic_exponent() {
    // Debye's expansion, whose exponent `~ln(F)` amplifies the rounding of `sqrt(z)` or of `b - 1`;
    // Arb references
    xsref::assert_cases(
        hyp0f1_f64,
        5e-16,
        &[
            ((939.25, 20_339.5), 1_993_204_536.773_062),
            ((-63.1, 69_347.25), 9.211_594_514_131_52e293),
        ],
    );
    // where `v1 (z / v1)` overflows in the double-double division
    xsref::assert_cases(hyp0f1_f64, 1e-15, &[((4.2e307, f64::MAX), 72.256_461_077_483_01)]);
    // ... without changing the rounding where it doesn't (Arb: 7.7303732707275472)
    assert_close(hyp0f1(8.79e307, f64::MAX), 7.730_373_270_727_547, 0.0, (8.79e307, f64::MAX));
}

#[test]
fn test_hyp0f1_near_poles() {
    // where `b - 1` is not exact, which is amplified near the poles of Gamma(b); Arb references
    xsref::assert_cases(
        hyp0f1_f64,
        1e-14,
        &[
            ((-31.999_996, -48.41), 4.723_178_622_128_975),
            ((-31.000_01, 84.5), 0.098_158_316_709_055_02),
        ],
    );
    xsref::assert_cases(
        hyp0f1_c64,
        1e-14,
        &[
            ((-15.0035, c64(0.83, 18.03)), c64(0.335_082_562_694_837, -0.835_865_956_742_366_4)),
            (
                (-31.999_988_7, c64(25.36, -33.03)),
                c64(0.240_757_212_662_643_36, 0.380_338_960_913_804_4),
            ),
        ],
    );

    // where the recurrence from the orders `b` and `b + 1` would be less accurate: `b + 1` rounds
    // to 1, its two terms cancel, `2 sqrt(|z|)` is past the turning point `1 - b`, or the `sin(pi b)`
    // term of `I_{b-1}` is negligible, or the gain is too small to be reliable; Arb references
    // (here 2 sqrt(-z) is about the first zero of J_1, so rounding `b - 1` to -1 costs ~14%)
    let (b, z) = (1e-16, -12.304_614_080_423_65);
    let actual = [hyp0f1(b, z), hyp0f1(b, c64(z, 0.0)).re];
    xsref::assert_close(actual, [2.197_705_466_158_317_3; 2], 0.2, (b, z));
    xsref::assert_cases(
        hyp0f1_c64,
        1e-13,
        &[(
            (-127.086, c64(1179.69, -1589.74)),
            c64(0.004_509_268_583_556_574, 0.007_071_343_041_396_766),
        )],
    );
    let (b, z) = (-255.878_361_452_585_15, -700_206.011_134_528_7);
    let expected = -1.786_070_161_422_895_2e243;
    xsref::assert_close(hyp0f1(b, z), expected, 1e-13, (b, z));
    xsref::assert_close(hyp0f1(b, c64(z, 0.0)), c64(expected, 0.0), 5e-13, (b, z));
    xsref::assert_cases(
        hyp0f1_c64,
        1e-12,
        &[((-511.999_956_9, c64(35_623.46, 0.0)), c64(9.544_129_436_495_515e31, 0.0))],
    );
    xsref::assert_cases(
        hyp0f1_c64,
        1e-13,
        &[(
            (-127.000_000_000_005_58, c64(1958.24, -383.32)),
            c64(-47_958_952_193.679_64, -54_017_848_410.105_41),
        )],
    );
    xsref::assert_cases(
        hyp0f1_c64,
        2e-13,
        &[((-511.896, c64(7597.31, 0.0)), c64(4.411_526_498_988_145e-7, 0.0))],
    );
    let (b, z) = (-511.026, -65_088.5);
    let expected = 5.445_990_179_103_475e68;
    // (rounding `b - 1` costs ~4e-13 here)
    xsref::assert_close(hyp0f1(b, z), expected, 5e-13, (b, z));
    xsref::assert_close(hyp0f1(b, c64(z, 0.0)), c64(expected, 0.0), 2e-13, (b, z));
}

#[test]
fn test_hyp0f1_complex_prefactor_overflow() {
    // where Gamma(b) or |z|^((1-b)/2) over- or underflows; Arb references
    xsref::assert_cases(
        hyp0f1_c64,
        1e-11,
        &[
            ((200.0, c64(-1e6, 0.0)), c64(7.033_286_824_840_678e-227, 0.0)),
            ((60.5, c64(-1.2e12, 0.0)), c64(2.542_862_730_728_592_6e-282, 0.0)),
            ((-200.5, c64(-1e6, 10.0)), c64(-7.063_051_849_311_629e226, -1.346_609_895_131_63e225)),
            // the prefactor underflows, but not the result
            (
                (100.0, c64(-1e12, 6e8)),
                c64(9.749_203_779_137_917e-182, 1.900_960_397_697_128_3e-182),
            ),
            // the prefactor overflows, but not the result (J_-201.5 itself has 2.7e-12 here)
            (
                (-200.5, c64(-6_419_513.86, 1013.47)),
                c64(1.791_082_883_940_286_4e308, -6.562_886_115_800_78e307),
            ),
        ],
    );
}

#[test]
fn test_hyp0f1_prefactor_overflow() {
    // `Gamma(b) (-z)^((1-b)/2)` overflows, but not the result; Arb references
    xsref::assert_cases(hyp0f1_f64, 1e-14, &[((-421.55, -688_130.7), 4.798_975_451_790_942_5e306)]);
    xsref::assert_cases(hyp0f1_f64, 1e-12, &[((-49.35, -5.77e14), -2.612_137_718_883_196e304)]);
}

#[test]
fn test_hyp0f1_complex_huge_b() {
    // past the turning point `4 |z| = (b-1)^2`, where AMOS fails and the result underflows, as
    // `Gamma(b) (-z)^((1-b)/2)` does and `|J_{b-1}| <= 1` (DLMF 10.14.1)
    for (b, z) in [(1e18, -5e35), (3e10, -1e21)] {
        for im in [0.0, -0.0] {
            assert_eq!(hyp0f1(b, c64(z, im)), c64(0.0, 0.0));
        }
    }
    // below it, where `4 z` and `(b-1)^2` overflow and the result, about `e^(z/b)`, underflows
    let (b, z) = (1.8e163, -5.4e307);
    assert_eq!(hyp0f1(b, z), 0.0);
    assert_eq!(hyp0f1(b, c64(z, 0.0)), c64(0.0, 0.0));
    // off the axis, where AMOS fails too, but the result need not underflow (mpmath contour
    // quadrature: 1.45 + 0.198i, 1.18e26 + 1.02e26i, about -5.2e-318 + 3.1e-317i), no wrong 0
    for (b, z) in [
        (3.334_286_344_827_101_4e17, c64(-1.000_514_555_786_581_5e33, 1.501_255_051_533_844_6e34)),
        (3.876_701_454_231_036e19, c64(-1.352_515_771_166_857_8e37, 2.029_426_880_398_685_5e38)),
        (3e15, c64(-8.099_535_869_576_17e28, 1.215_321_563_150_820_3e30)),
    ] {
        let f = hyp0f1(b, z);
        assert!(f.re != 0.0 || f.im != 0.0, "{f}");
    }
}

#[test]
fn test_hyp0f1_huge_negative_axis() {
    // Arb at the exact binary64 arguments.
    for (b, z, expected) in [
        (0.5, -1e32, 0.313_690_983_565_321_6),
        (-30.25, -1.2e16, 2.991_776_343_609_68e214),
        (0.25, -1e40, -98_243.753_444_667_18),
        (1.5, -1e40, 4.970_717_090_880_181e-21),
        (1.0, -1e64, -5.349_204_741_298_222e-17),
        (2.65, -1e300, -f64::from_bits(3)),
        (0.5, -f64::MAX, -0.260_739_384_453_030_5),
    ] {
        let f = hyp0f1(b, z);
        xsref::assert_close(f, expected, 2e-15, (b, z));
        for im in [0.0, -0.0] {
            assert_eq!(hyp0f1(b, c64(z, im)), c64(f, 0.0));
        }
    }
}

#[test]
fn test_hyp0f1_large_b() {
    // computed with mpmath
    xsref::assert_cases(
        hyp0f1_f64,
        1e-12,
        &[
            // large-v asymptotic expansion
            ((300.0, 1.0), 1.003_338_876_548_527_4),
            ((-661.1, 0.0624), 0.999_905_616_320_190_9),
            // b near a non-positive integer
            ((-9.000_000_000_000_306, -0.0195), 1.002_169_309_745_669_4),
            // over- or underflow of Gamma(b), |z|^((1-b)/2), or J_{b-1}(2 sqrt(-z))
            ((200.0, -1.0), 0.995_012_417_311_756_4),
            ((233.06, -511.59), 0.110_192_808_171_306_21),
            ((873.98, -1963.18), 0.105_489_276_506_703_78),
            ((-628.01, -2515.8), 55.639_583_267_914_766),
            ((1.3e14, 2.3e8), 1.000_001_769_232_334_4),
            ((-127.999_999_999_999_96, -0.023), 1.000_179_703_771_905_4),
        ],
    );

    // b < 0 and large z > 0, where I_{b-1}(2 sqrt(z)) or Gamma(b) z^((1-b)/2) over- or underflows
    // computed with mpmath via DLMF 10.27.2, with K_{1-b} from its integral (DLMF 10.32.9)
    xsref::assert_cases(
        hyp0f1_f64,
        1e-10,
        &[
            ((-8_691.5, 8.6e6), 1.830_168_255_735_138e-246),
            ((-22_268.5, 6.1e7), -4.861_992_754_365_575e201),
            ((-30_123.5, 1.1e8), 2.616_354_312_299_041e60),
        ],
    );
    assert_close(hyp0f1(-85.5, 5.5e5), f64::INFINITY, 0.0, (-85.5, 5.5e5));
    assert_close(hyp0f1(-300.5, 2e5), f64::NEG_INFINITY, 0.0, (-300.5, 2e5));

    // |z| > |b| >> 1, where the asymptotic expansion lost ~eps |b| ln|b| in its exponent
    // computed with mpmath from the Maclaurin series
    xsref::assert_cases(
        hyp0f1_f64,
        1e-14,
        &[
            ((1e12, 2e12), 7.389_056_098_915_872),
            ((1e12, -2e12), 0.135_335_283_236_342_03),
            ((-1e12 - 0.5, 2e12), 0.135_335_283_237_018_7),
            ((-1e12 - 0.5, -2e12), 7.389_056_098_938_039),
            ((100_000.5, 1e7), 2.555_911_194_624_412_4e43),
        ],
    );
    // close to overflow (computed with Arb), and with Gamma(b) = inf
    xsref::assert_cases(
        hyp0f1_f64,
        1e-11,
        &[((-10_001.5, 12_872_883.657_095_07), 1.116_996_244_411_357_3e308)],
    );
    assert_close(hyp0f1(1e-20, 2e5), f64::INFINITY, 0.0, (1e-20, 2e5));

    // near zeros of J_{b-1}(2 sqrt(-z)), where it rounds to 0 (instead of 5.2e-17 and 6.1e-15)
    assert!(hyp0f1(1.674_445_551_227_833_6, -2.866_969_344_179_029).abs() < 1e-14);
    assert!(hyp0f1(-3.854_390_408_608_444_4, -5.550_754_014_064_338).abs() < 1e-14);

    // where the Bessel functions lost digits, through their prefactor or near poles
    // computed with Arb
    xsref::assert_cases(
        hyp0f1_f64,
        1e-14,
        &[
            ((-7.000_001, 0.1), 0.985_832_546_664_187_5),
            ((200.0, 100.0), 1.647_699_631_540_315_4),
            ((300.0, 1000.0), 27.526_315_983_675_59),
            ((300.0, -1000.0), 0.035_011_885_022_349_28),
            ((-300.5, -1000.0), 28.404_724_822_364_255),
        ],
    );
    // Debye's expansion with b near an integer (with the J term), and with u_1(p) = 0
    xsref::assert_cases(
        hyp0f1_f64,
        1e-11,
        &[((-999.999_999_999_999_9, -216_000.0), 3.099_721_235_145_35e109)],
    );
    xsref::assert_cases(hyp0f1_f64, 1e-12, &[((3001.0, 1_500_000.0), 1.242_442_611_337_837e202)]);
}

#[test]
fn test_hyp0f1_turning_point() {
    // below the turning point `z = -(b-1)^2/4`, where the Bessel functions lost ~eps |b| ln|b|
    // through their prefactor
    // computed with Arb
    xsref::assert_cases(
        hyp0f1_f64,
        1e-13,
        &[
            ((1501.0, -512_293.0), 4.951_925_098_315_959e-176),
            ((-1499.5, -521_411.0), 7.295_375_461_642_578e179),
        ],
    );

    // just above `|b-1| p^3 = 50`, with `p = sqrt(1 + 4z/(b-1)^2)`, where the 11 terms of Debye's
    // expansion lost up to ~1e-11
    // computed with Arb
    xsref::assert_cases(
        hyp0f1_f64,
        1e-13,
        &[
            ((1001.0, -215_619.0), 1.039_046_359_128_989_3e-109),
            ((-999.5, -215_846.0), 2.992_759_281_182_759_5e109),
            ((-1999.5, -913_836.0), 1.978_895_938_068_044_4e235),
        ],
    );

    // past the turning point, where the Bessel functions lost ~eps |b| ln|b| through their prefactor
    // computed with Arb
    xsref::assert_cases(
        hyp0f1_f64,
        1e-13,
        &[
            ((732.0, -163_204.0), -1.775_972_146_185_652_8e-129),
            ((1508.0, -683_246.0), -1.014_882_538_628_246e-261),
            ((-520.5, -149_822.0), 5.006_641_664_901_066_5e158),
            ((-696.5, -307_912.0), -3.421_118_017_417_493_8e233),
        ],
    );

    // further past it, where AMOS `J` lost ~eps sqrt(-z) through its phase
    // computed with Arb
    xsref::assert_cases(
        hyp0f1_f64,
        2e-15,
        &[
            ((862.6, -268_538.7), -1.497_621_087_257_290_3e-185),
            ((120.25, -1e7), 3.570_732_130_117_078e-223),
        ],
    );
}

#[test]
fn test_hyp0f1_c64_large_b() {
    // Arb; the Bessel functions over- or underflow here
    xsref::assert_cases(
        hyp0f1_c64,
        1e-15,
        &[
            ((1000.0, c64(30.0, 40.0)), c64(1.029_630_689_563_530_5, 0.041_205_970_834_947_474)),
            ((-500.5, c64(-20.0, 10.0)), c64(1.040_562_667_171_689, -0.020_794_893_995_743_39)),
            ((150.25, c64(-60.0, -45.0)), c64(0.640_602_115_953_318_3, -0.198_368_510_709_189_82)),
        ],
    );

    // Arb; |z| > b, where the Bessel function underflows (Debye's expansion, scipy/xsf#557)
    xsref::assert_cases(
        hyp0f1_c64,
        1e-14,
        &[
            ((1000.0, c64(2000.0, 100.0)), c64(7.337_688_264_623_645, 0.734_749_622_069_595)),
            ((1000.0, c64(-2000.0, 100.0)), c64(0.134_387_641_620_190_2, 0.013_510_970_206_071_45)),
            ((1e12, c64(2e12, 1e11)), c64(7.352_141_595_894_477, 0.737_674_716_148_388_2)),
            ((1e14, c64(2e14, 1e13)), c64(7.352_141_595_908_852, 0.737_674_716_151_300_9)),
        ],
    );

    // Arb; where 4 terms of Debye's expansion (DLMF 10.41.10) lose 1.7e-13
    xsref::assert_cases(
        hyp0f1_c64,
        1e-15,
        &[(
            (488.06, c64(-1393.07, 630.22)),
            c64(0.015_365_699_816_803_597, 0.055_112_429_428_133_845),
        )],
    );

    // Arb; b < 0 and |b| < |z| < 6 |b|, where the `K` (or `Y`) term of `I_{b-1}` (or `J_{b-1}`)
    // overflows and Gamma(b) underflows
    xsref::assert_cases(
        hyp0f1_c64,
        1e-14,
        &[
            (
                (-438.28, c64(561.95, 38.63)),
                c64(0.276_879_120_063_980_63, -0.024_395_825_299_763_675),
            ),
            ((-454.8, c64(-1117.57, 158.38)), c64(11.036_922_053_149_937, -4.030_633_238_805_921)),
            ((-969.22, c64(-6471.05, 0.0)), c64(812.234_227_253_51, 0.0)),
        ],
    );

    // Arb; on the branch cut, where `J_{b-1}` rounds to 0 near a zero
    let input = (1.400_800_854_970_417_8, c64(-2.25, 0.0));
    assert_close_atol(hyp0f1_c64(input), c64(5.471_961_797_816_518e-17, 0.0), 0.0, 1e-16, input);

    // Arb; the norm of the partial sums overflows, or the partial sums themselves
    xsref::assert_cases(
        hyp0f1_c64,
        1e-14,
        &[
            ((6e-309, c64(0.0, 1.0)), c64(-8.217_785_411_823_984e307, 1.528_356_022_306_726_8e308)),
            ((6e-309, c64(0.2, 0.9)), c64(-3.690_208_731_438_365e307, 1.707_521_906_170_721_5e308)),
        ],
    );
}

#[test]
fn test_hyp0f1_nan() {
    // NaN input and pole at v = -inf
    assert_nan(hyp0f1_f64, &[(f64::NAN, 0.0), (f64::NEG_INFINITY, 0.0)]);
    assert!(hyp0f1(1.0, c64(f64::NAN, 0.0)).is_nan());
    assert!(hyp0f1(f64::NEG_INFINITY, c64(0.0, 0.0)).is_nan());
}

#[test]
fn test_hyp0f1_small_z() {
    xsref::assert_cases(
        hyp0f1_both,
        1e-14,
        &[
            // the terms after a near-zero `v + n` matter
            ((-1.999_999_999_999_999_8, 2f64.powi(-19)), [c64(1.002_603_214_235_023_4, 0.0); 2]),
            // `z * z` underflows
            ((2f64.powi(-600), -2f64.powi(-600)), [c64(1.204_959_932_551_442e-181, 0.0); 2]),
        ],
    );
}

#[test]
fn test_hyp0f1_tiny_v_overflow() {
    let v = DENORM_MIN;

    // only the real part overflows
    let z = c64(-1e-8, 1e-100);
    xsref::assert_close(
        hyp0f1_parts((v, z)),
        (f64::NEG_INFINITY, 2.024_022_512_832_881e223),
        1e-14,
        (v, z),
    );

    // `1 / v` overflows
    assert_close(hyp0f1(v, 1e-8), f64::INFINITY, 0.0, (v, 1e-8));
    assert_close(hyp0f1(v, -1e-8), f64::NEG_INFINITY, 0.0, (v, -1e-8));
}

#[test]
fn test_hyp0f1_tiny_v_cancelling_real_part() {
    // Arb at the exact binary64 inputs.
    let v = DENORM_MIN;
    let z = c64(0.004_999_306_433_889_944, 0.1);
    let (expected, inf) = (1.259_823_081_651_658e304, f64::INFINITY);
    xsref::assert_cases(
        hyp0f1_parts,
        1e-14,
        &[
            ((-v, z), (-expected, -inf)),
            ((-v, z.conj()), (-expected, inf)),
            ((v, z), (expected, inf)),
            ((v, z.conj()), (expected, -inf)),
        ],
    );

    let both = hyp0f1(v, c64(0.400_861_737_122_235_2, 0.9));
    assert_eq!(both, c64(f64::INFINITY, f64::INFINITY));
}

#[test]
fn test_hyp0f1_near_imaginary_axis_overflow() {
    // Arb at the exact binary64 inputs, near both component overflow midpoints.
    for x in [-DENORM_MIN, 0.0, DENORM_MIN] {
        for sign_v in [-1.0, 1.0] {
            for sign_y in [-1.0, 1.0] {
                let signed = |v, y| (sign_v * v, c64(x, sign_y * y));
                let input = signed(4.323_145_233_125_194e-309, 0.823_590_971_967_126_9);
                assert_close(hyp0f1_c64(input).im, sign_v * sign_y * f64::INFINITY, 0.0, input);
                let input = signed(2.545_804_768_984_307e-309, 0.962_931_959_008_188_4);
                assert_close(hyp0f1_c64(input).re, -sign_v * f64::INFINITY, 0.0, input);
                let input = signed(2.334_621_786_009_635e-309, 0.921_625_154_151_644_8);
                assert_close(hyp0f1_c64(input).re, -sign_v * f64::MAX.next_down(), 0.0, input);
            }
        }
    }
}

#[test]
fn test_hyp0f1_tiny_v_unscaled() {
    // `z / v` is exact, unlike `1 / v * z`
    let v = 49.0 * 2f64.powi(-600);
    xsref::assert_cases(
        hyp0f1_both,
        1e-14,
        &[((v, -v), [c64(5.904_303_669_502_066e-180, 0.0); 2])],
    );

    // `1 / v` overflows
    // (`2^-1024` and `2^-1025` are subnormal)
    let (v, expected) = (f64::from_bits(1 << 51), f64::from_bits(1 << 50));
    assert_close(hyp0f1(v, -v), expected, 0.0, (v, -v));
    assert_eq!(hyp0f1(v, c64(-v, 0.0)), c64(expected, 0.0));

    // the first three terms cancel, to about 1e-9 of their size (Arb)
    let (v, z) = (2.828_005_925_933_391_5e-8, -2.828_005_965_921_478_8e-8);
    xsref::assert_cases(hyp0f1_f64, 1e-7, &[((v, z), 3.842_043_098_418_636e-17)]);
}

#[test]
fn test_hyp0f1_scaled_retry() {
    // `v + z` overflows
    xsref::assert_cases(hyp0f1_f64, 1e-14, &[((1e308, 1e308), E)]);
    assert_eq!(hyp0f1(f64::INFINITY, 1.0), 1.0);

    // the scaled `z.im` underflows
    let v = DENORM_MIN;
    let z = c64(-1e-8, v);
    xsref::assert_close(hyp0f1(v, z).im, 0.999_999_99, 1e-14, (v, z));

    // overflows, although the Bessel result is 2.4e-14 below the maximum
    assert_eq!(hyp0f1(v, c64(2f64.powi(-50), 0.0)).re, f64::INFINITY);
}
