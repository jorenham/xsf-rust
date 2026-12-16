//! based on scipy.special.tests.test_basic.TestBetaInc

fn betaincinv((a, b, y): (f64, f64, f64)) -> f64 {
    xsf::betaincinv(a, b, y)
}

fn betainccinv((a, b, y): (f64, f64, f64)) -> f64 {
    xsf::betainccinv(a, b, y)
}

#[test]
fn test_betaincinv_a1_b1() {
    // betaincinv(1, 1, x) is x.
    let x = [0.0, 0.25, 1.0];
    assert_eq!(x.map(|xv| xsf::betaincinv(1.0, 1.0, xv)), x);
}

#[test]
fn test_betaincinv_nontrivial() {
    xsref::assert_cases(
        betaincinv,
        5e-13,
        &[
            ((2.0, 4.0, 0.5), 0.313_810_170_455_697_4),
            ((0.0342, 171.0, 0.552_699_169_018_070_9), 1e-10),
            // scipy/scipy#3761:
            ((0.0342, 171.0, 0.25), 8.423_131_693_547_97e-21),
            // scipy/scipy#12796:
            ((4.0, 99997.0, 0.999_995), 0.000_194_784_157_889_212_1),
        ],
    );

    // scipy/scipy#4244, at a looser rtol than SciPy's 5e-13: I_x(a, b) ~ x^a, so the relative
    // error in x is about eps / a
    xsref::assert_cases(
        betaincinv,
        1e-12,
        &[(
            (0.000_274_279_474_979_266_5, 289_206.031_25, 0.968_870_878_219_604_5),
            1.639_984_034_231_756e-56,
        )],
    );
}

#[test]
fn test_betaincinv_tiny_y() {
    // Test with extremely small y values.  This test includes
    // a regression test for an issue in the boost code;
    // see https://github.com/boostorg/math/issues/961
    //
    // The reference values were computed with mpmath. For example,
    //
    //   from mpmath import mp
    //   mp.dps = 1000
    //   a = 14.208308325339239
    //   p = 7.703145458496392e-307
    //   x = mp.findroot(lambda t: mp.betainc(a, a, 0, t,
    //                                        regularized=True) - p,
    //                   x0=8.566e-23)
    //   print(float(x))

    xsref::assert_cases(
        betaincinv,
        1e-14,
        &[
            (
                (14.208_308_325_339_239, 14.208_308_325_339_239, 7.703_145_458_496_392e-307),
                8.566_004_561_846_704e-023,
            ),
            ((14.0, 14.5, 1e-280), 2.934_391_500_664_242_4e-21),
            ((3.5, 15.0, 4e-95), 1.329_075_142_928_922_7e-28),
            ((10.0, 1.25, 2e-234), 3.982_659_092_143_654e-24),
            ((4.0, 99997.0, 5e-88), 3.309_800_566_862_242e-27),
        ],
    );
}

#[test]
fn test_betaincinv_small_y_near_1() {
    // small y with a root in (0.75, 1 - y); reference values from mpmath
    xsref::assert_cases(
        betaincinv,
        1e-14,
        &[
            ((509.0, 0.041, 1.3e-48), 0.817_229_092_544_038_5),
            ((5_818.0, 0.006, 7.65e-17), 0.995_090_852_864_442_7),
            ((100.0, 0.5, 1e-12), 0.775_037_837_698_101_4),
            ((10.0, 0.0026, 0.001_05), 0.932_881_143_861_390_6),
        ],
    );
}

#[test]
fn test_betaincinv_small_a_y_near_1() {
    // a <= 1 and y near 1, with the root far below where I_x(a, b) rounds to 1; reference values
    // from Arb (for a = 1, the root is 1 - (1 - y)^(1/b))
    xsref::assert_cases(
        betaincinv,
        1e-15,
        &[
            ((0.15, 2.7e6, 0.999_999_7), 4.103_212_725_816_707e-6),
            ((0.5, 1e8, 0.999_999_9), 1.418_699_271_051_264e-7),
            ((0.25, 1e10, 0.999_999_9), 1.286_131_058_351_140_3e-9),
            ((1.0, 1e6, 0.999_999_9), 1.611_796_575_567_885_2e-5),
        ],
    );
}

#[test]
fn test_betaincinv_y_near_1() {
    // 1 - y = 1e-12 or 1e-13, of which I_x(a, b) near the root keeps only a few digits; reference
    // values from Arb
    xsref::assert_cases(
        betaincinv,
        1e-14,
        &[
            ((0.001, 100.0, 0.999_999_999_999_9), 0.181_972_188_908_984_5),
            ((0.01, 1e3, 0.999_999_999_999), 0.019_829_317_529_540_336),
            ((0.9, 1e3, 0.999_999_999_999_9), 0.029_094_942_107_102_114),
            ((3.0, 1e3, 0.999_999_999_999), 0.033_446_364_134_901_65),
        ],
    );
}

#[test]
fn test_betaincinv_huge_a_x_near_1() {
    // huge a, b <= 1 and small y, with the root within ~1e-7 of 1; reference values from Arb
    xsref::assert_cases(
        betaincinv,
        1e-15,
        &[
            ((4e8, 0.4, 1e-12), 0.999_999_937_792_828_8),
            ((4e9, 0.1, 1e-100), 0.999_999_944_216_303_9),
            ((1e10, 0.5, 1e-20), 0.999_999_995_641_913_3),
        ],
    );
}

#[test]
fn test_betaincinv_tiny_a_or_b() {
    // reference values from Arb; the first root is below eps (1 - x rounds to 1), with a condition
    // number of ~2e15
    xsref::assert_cases(
        betaincinv,
        5e-2,
        &[((4.6e-16, 7.0625, 0.999_999_999_999_982), 8.938_851_980_122_498e-19)],
    );
    xsref::assert_cases(betaincinv, 1e-14, &[((7.07, 1e-10, 1e-10), 0.960_553_238_494_944_4)]);
}

#[test]
fn test_betaincinv_y_max() {
    // y = 1 - 2^-53, the largest f64 below 1; reference values from Arb, or for b = 1e300 from the
    // limit Q(a, b x) = 1 - y
    let y = 1.0 - f64::EPSILON / 2.0;
    xsref::assert_cases(
        betaincinv,
        1e-15,
        &[
            ((0.01, 1e3, y), 0.028_382_173_017_582_47),
            ((0.001, 1e10, y), 2.651_928_480_581_199_2e-9),
            ((100.0, 1e5, y), 0.002_051_315_441_176_488_3),
            ((0.5, 1e300, y), 3.438_162_610_583_420_4e-299),
            ((0.1, 3.0, y), 0.999_985_766_388_452_3),
            ((1.0, 10.0, y), 0.974_617_112_613_867_6),
        ],
    );
}

#[test]
fn test_betaincinv_root_within_eps_of_1() {
    // roots in (1 - 2^-53, 1), where the result is 1 or 1 - 2^-53, whichever has I_x(a, b) closer
    // to y (by Arb)
    xsref::assert_cases(
        betaincinv,
        0.0,
        &[
            ((1.0, 0.1, 0.999), 1.0),
            ((3.0, 0.03, 0.99), 1.0),
            ((1e9, 1.0, 1.0 - 1e-8), 1.0),
            ((1.0, 0.5, 1.0 - 5.8e-9), 1.0 - f64::EPSILON / 2.0),
            ((2.0, 0.05, 0.9), 1.0 - f64::EPSILON / 2.0),
        ],
    );
}

#[test]
fn test_betaincinv_subnormal_root() {
    // the root y^(1/a) for b = 1, correctly rounded, of 1.48e-323, 4.94e-324 (just above the
    // smallest subnormal) and 1.4999 times that
    for &(a, y, ref_) in &[
        (0.000_387_012_010_057_834_45, 0.75, 1.5e-323),
        (1.491_353_120_956_665_7e-19, 1.0 - f64::EPSILON / 2.0, 5e-324),
        (0.000_686_561_583_716_619, 0.6, 5e-324),
        // Arb rounding of y^4 on both sides of underflow.
        (0.25, 1e-82, 0.0),
        (0.25, 2e-81, 1.5e-323),
    ] {
        assert_eq!(xsf::betaincinv(a, 1.0, y), ref_);
    }
}

#[test]
fn test_betaincinv_flat_residual() {
    // the root y^(1/a) for b = 1; for tiny a, an eps in I_x(a, b) moves the root by ~eps / a, so
    // that the accurate root from `incbi` is kept
    xsref::assert_cases(
        betaincinv,
        1e-13,
        &[(
            (0.000_441_052_350_938_560_4, 1.0, 0.747_477_399_007_544_7),
            2.560_470_962_127_161_4e-287,
        )],
    );
}

#[test]
fn test_betaincinv_a1_huge_b() {
    // for a = 1, the root is 1 - (1 - y)^(1/b)
    xsref::assert_cases(betaincinv, 1e-14, &[((1.0, 5e15, 0.781_25), 3.039_651_507_488_826e-16)]);
}

#[test]
fn test_betaincinv_huge_a_b1() {
    // the root is y^(1/a), which rounds to 1; lgam(a + b) overflows
    xsref::assert_cases(betaincinv, 1e-15, &[((1e306, 1.0, 0.9), 1.0)]);
}

#[test]
fn test_betaincinv_gh21426() {
    // Test for scipy/scipy#21426: betaincinv must not return NaN
    xsref::assert_cases(betaincinv, 10.0 * f64::EPSILON, &[((5.0, 5.0, 0.5), 0.5)]);
}

#[test]
fn test_betaincinv_tiny_ab() {
    // I_x(a, a) = 1/2 at x = 1/2, and is 1/2 up to ~745 a for all 0 < x < 1
    xsref::assert_cases(
        betaincinv,
        0.0,
        &[((1e-300, 1e-300, 0.5), 0.5), ((1e-308, 1e-308, 0.5), 0.5)],
    );
}

#[test]
fn test_betaincinv_zero_ab() {
    xsref::assert_nan(
        betaincinv,
        &[(0.0, 0.5, 0.3), (0.5, 0.0, 0.3), (0.0, 0.5, 0.7), (0.5, 0.0, 0.7)],
    );
}

#[test]
fn test_betainccinv_a1_b1() {
    // betainccinv(1, 1, x) is 1 - x.
    let x = [0.0, 0.25, 1.0];
    assert_eq!(x.map(|xv| xsf::betainccinv(1.0, 1.0, xv)), x.map(|xv| 1.0 - xv));
}

#[test]
fn test_betainccinv_nontrivial() {
    xsref::assert_cases(
        betainccinv,
        8e-15,
        &[
            ((2.5, 3.0, 0.833_251_953_125), 0.25),
            ((7.5, 13.25, 0.432_987_346_455_603_7), 0.375),
            ((0.125, 7.5, 0.000_668_825_785_131_423_7), 0.425),
            ((0.125, 18.0, 0.729_823_591_450_963_3), 1e-6),
            ((0.125, 18.0, 7.274_587_553_838_015e-46), 0.996),
            ((0.125, 24.0, 3.708_534_048_168_62e-17), 0.75),
            ((16.0, 0.75, 5.440_875_927_741_863e-7), 0.999_999_999_75),
            // scipy/scipy#4677
            ((0.421_195_964_350_340_1, 16_939.046_996_018_118, 1e-7), 0.000_815_296_167_195_521),
        ],
    );
}

#[test]
fn test_betainccinv_tails() {
    // roots far below eps, from 1 - I_x(1, 2) = (1 - x)^2 and I_x(1/2, 1/2) = 2 asin(sqrt(x)) / pi
    let y = 1.0 - f64::EPSILON / 2.0;
    xsref::assert_cases(betainccinv, 0.0, &[((1.0, 2.0, y), f64::EPSILON / 4.0)]);
    xsref::assert_cases(betainccinv, 1e-15, &[((0.5, 0.5, y), 3.041_306_664_850_247e-32)]);
    // roots near 0 from the complement of a root near 1; for a = 1 the root is
    // 1 - y^(1/b), and for a = 2.5 the reference value is from mpmath
    xsref::assert_cases(
        betainccinv,
        1e-14,
        &[
            ((1.0, 1e5, 1e-100), 0.002_299_936_177_446_682_6),
            ((1.0, 1e5, 1e-10), 0.000_230_232_001_843_413_66),
            ((2.5, 1e5, 0.3), 3.032_146_280_274_775_4e-5),
        ],
    );
}

#[test]
fn test_betainccinv_far_from_incbi() {
    // the roots (1 - y)^(1/a) for b = 1 and 1 - y^(1/b) for a = 1, where the root from `incbi` is
    // off by orders of magnitude, or 0
    xsref::assert_cases(
        betainccinv,
        5e-14,
        &[
            ((1e-18, 1.0, 1e-16), 3.720_075_976_020_851_6e-44),
            ((1.0, 1e306, 0.1), 2.302_585_092_994_045_5e-306),
            // `incbi` is NaN, as `lgam(a + b)` overflows; the root rounds to 1
            ((1e306, 1.0, 0.9), 1.0),
        ],
    );
}

#[test]
fn test_betainccinv_small_a() {
    xsref::assert_cases(
        betainccinv,
        1e-14,
        &[
            // reference value from mpmath
            ((2e-12, 1e300, 2e-12), 2.647_370_104_516_100_4e-301),
            // the root (1 - y)^(1/a) for b = 1
            ((1e-6, 1.0, 1e-4), 3.701_520_785_752_582e-44),
        ],
    );
}

#[test]
fn test_betainccinv_huge_ab() {
    // the root is 0.5 + 4.5e-151; the log of the derivative cancelled for huge `a` and `b`
    xsref::assert_cases(betainccinv, 1e-15, &[((1e300, 1e300, 0.1), 0.5)]);
}

#[test]
fn test_betainccinv_extreme() {
    // the root (1 - y)^(1/a) = 1e-1000 underflows
    assert_eq!(xsf::betainccinv(0.001, 1.0, 0.9), 0.0);
    // 1 - I_x(a, 1) = -a ln(x) rounds to y over a range of x around the root 1/e, where any x is
    // accepted
    let x = xsf::betainccinv(5e-324, 1.0, 5e-324);
    assert_eq!(xsf::betaincc(5e-324, 1.0, x), 5e-324);
}

#[test]
fn test_betainccinv_rounds_to_one() {
    // For a = 1 and b = 2, the upper tail is (1 - x)^2.
    let gap = f64::EPSILON / 2.0;
    xsref::assert_cases(
        betainccinv,
        0.0,
        &[((1.0, 2.0, (gap / 4.0).powi(2)), 1.0), ((1.0, 2.0, gap.powi(2)), 1.0 - gap)],
    );
}

#[test]
fn test_betainccinv_subnormal_root() {
    // the root (1 - y)^(1/a) for b = 1, correctly rounded, of 1.48e-323, 4.94e-324 (just above the
    // smallest subnormal), and 3.0e-324, 7.0e-324 and 2.0e-324 (around the rounding midpoints)
    for &(a, y, ref_) in &[
        (0.000_387_012_010_057_834_45, 0.25, 1.5e-323),
        (1.491_353_120_956_665_7e-19, f64::EPSILON / 2.0, 5e-324),
        (1.490_354_361_171_057e-19, f64::EPSILON / 2.0, 5e-324),
        (1.492_051_429_058_461e-19, f64::EPSILON / 2.0, 5e-324),
        (1.489_543_612_913_519_3e-19, f64::EPSILON / 2.0, 0.0),
        // 1.4999 and 0.4999 times the smallest subnormal, where a Newton step crosses the
        // midpoint
        (0.000_686_561_583_716_619, 0.4, 5e-324),
        (1e-19, 7.451_334_191_219_438e-17, 0.0),
    ] {
        assert_eq!(xsf::betainccinv(a, 1.0, y), ref_);
    }
    // the root 3.54e-324, from the leading term x^a / (a B(a, b)) of I_x(a, b) (mpmath)
    xsref::assert_cases(betainccinv, 0.0, &[((0.0011, 0.25, 0.561), 5e-324)]);
}

#[test]
fn test_betainccinv_edge_cases() {
    let inf = f64::INFINITY;
    xsref::assert_cases(
        betainccinv,
        0.0,
        &[
            ((2.0, 3.0, 0.0), 1.0),
            ((2.0, 3.0, -0.0), 1.0),
            ((2.0, 3.0, 1.0), 0.0),
            ((0.0, 3.0, 0.0), f64::NAN),
            ((2.0, 0.0, 1.0), f64::NAN),
            ((inf, 2.0, 0.0), 1.0),
            ((2.0, inf, 1.0), 0.0),
            ((1.0, inf, 0.5), 0.0),
            ((inf, 1.0, 0.5), 1.0),
            ((2.0, inf, 0.5), f64::NAN),
            ((inf, inf, 0.5), f64::NAN),
            ((2.0, 3.0, -1e-300), f64::NAN),
            ((2.0, 3.0, 1.1), f64::NAN),
            ((2.0, 3.0, f64::NAN), f64::NAN),
        ],
    );
}
