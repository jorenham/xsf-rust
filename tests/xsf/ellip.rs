use core::f64::consts::{FRAC_PI_2, PI, TAU};

use num_complex::{Complex64, c64};

use crate::DENORM_MIN;

fn ellipcel([kc, p, a, b]: [f64; 4]) -> f64 {
    xsf::ellipcel(kc, p, a, b)
}

fn ellipkinc((phi, m): (f64, f64)) -> f64 {
    xsf::ellipkinc(phi, m)
}

fn ellipeinc((phi, m): (f64, f64)) -> f64 {
    xsf::ellipeinc(phi, m)
}

fn ellippi((n, m): (f64, f64)) -> f64 {
    xsf::ellippi(n, m)
}

fn ellippiinc((n, phi, m): (f64, f64, f64)) -> f64 {
    xsf::ellippiinc(n, phi, m)
}

fn ellipj((u, m): (f64, f64)) -> [f64; 4] {
    let (sn, cn, dn, am) = xsf::ellipj(u, m);
    [sn, cn, dn, am]
}

fn ellipj_complex((z, m): (Complex64, f64)) -> [Complex64; 4] {
    let (sn, cn, dn, am) = xsf::ellipj(z, m);
    [sn, cn, dn, am]
}

#[test]
fn test_cel_legendre() {
    for kc in [0.125, 0.5, 0.9, 1.0, 2.0] {
        let kc2 = kc * kc;
        let m = 1.0 - kc2;
        assert_cel([kc, 1.0, 1.0, 1.0], xsf::ellipk(m));
        assert_cel([-kc, 1.0, 1.0, kc2], xsf::ellipe(m));
        assert_cel([kc, 1.0, 0.0, 1.0], xsf::elliprd(0.0, kc2, 1.0) / 3.0);
    }
}

#[test]
fn test_cel_carlson() {
    for (kc, p, a, b) in [
        (0.25, 4.0, -0.5, 0.25),
        (0.5, 0.2501, 0.0, 1.0),
        (0.5, 0.25, 1.0, 0.0),
        (0.5, -0.4, 0.3, 0.7),
        (2.0, -3.0, -0.25, 0.75),
    ] {
        let kc2 = kc * kc;
        let expected =
            a * xsf::elliprf(0.0, kc2, 1.0) + (b - p * a) / 3.0 * xsf::elliprj(0.0, kc2, 1.0, p);
        assert_cel([kc, p, a, b], expected);
    }
    assert_cel([1.0, -3.0, 0.5, 1.5], -FRAC_PI_2 / 4.0);
    assert_cel([1.0, -3.0, 1.0, 1.0], 0.0);
}

#[test]
fn test_cel_endpoints() {
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    xsref::assert_cases(
        ellipcel,
        0.0,
        &[
            ([0.0, 2.0, 1.0, 1.0], inf),
            ([-0.0, -2.0, 1.0, 1.0], -inf),
            ([0.5, -0.0, 1.0, -1.0], -inf),
            ([0.0, 0.0, -1.0, 0.0], -inf),
            ([0.0, 0.0, 0.0, 0.0], 0.0),
        ],
    );
    assert_cel([0.0, 1.0, 1.0, 0.0], 1.0);
    assert_cel([0.0, -2.0, 1.0, 0.0], xsf::elliprc(1.0, -2.0));
    assert_cel([0.5, 0.0, -1.0, 0.0], -xsf::ellipk(0.75));
    xsref::assert_cases(
        ellipcel,
        0.0,
        &[
            ([0.5, 2.0, inf, 1.0], inf),
            ([0.5, 2.0, 0.0, -inf], -inf),
            ([0.5, -2.0, 0.0, inf], -inf),
            ([0.0, 2.0, inf, 0.0], inf),
            ([0.0, 2.0, inf, -1.0], -inf),
            ([0.5, 0.0, inf, -1.0], -inf),
            ([0.5, 1.0, inf, -f64::MAX], inf),
            ([0.5, -2.0, inf, -inf], inf),
        ],
    );
    xsref::assert_nan(
        ellipcel,
        &[
            [0.5, -2.0, inf, inf],
            [0.5, 2.0, inf, -inf],
            [nan, 0.0, 0.0, 0.0],
            [0.0, nan, 0.0, 0.0],
            [0.0, 0.0, nan, 0.0],
            [0.0, 0.0, 0.0, nan],
            [inf, 1.0, 1.0, 1.0],
            [0.5, inf, inf, 1.0],
        ],
    );
}

#[test]
fn test_cel_extreme() {
    let log_k = 4.0_f64.ln() - DENORM_MIN.ln();
    assert_cel([DENORM_MIN, 1.0, 1.0, 1.0], log_k);
    assert_cel([DENORM_MIN, 1.0, 1.0, 0.0], 1.0);
    assert_cel([DENORM_MIN, 1.0, 0.0, 1.0], log_k - 1.0);

    // Arb references at the measured limits for kc, p, and the coefficients.
    assert_cel([1e3, 1e-6, 1e-100, 1e100], 1.569_797_107_630_740_6e100);
    assert_cel([1e3, -1e6, 1e100, -1e-100], 6.232_288_255_511_247e96);
    assert!(xsf::ellipcel(1e300, 1.0, 1.0, 1.0).is_nan());
    assert_eq!(xsf::ellipcel(1e300, 1.0, f64::INFINITY, 1.0), f64::INFINITY);
}

fn assert_cel(args: [f64; 4], expected: f64) {
    assert!(expected.is_finite(), "{args:?}: {expected}");
    xsref::assert_close(ellipcel(args), expected, 3e-15, args);
}

xsref::tests! {
    test_ellipk: "ellipk", "d-d", |x| xsf::ellipk(x[0]);
    test_ellipkm1: "ellipkm1", "d-d", |x| xsf::ellipkm1(x[0]);
    test_ellipkinc: "ellipkinc", "d_d-d", |x| xsf::ellipkinc(x[0], x[1]);
}

#[test]
fn test_ellipkinc_ellipeinc_huge_phi() {
    // the large-phi limit (reference values from mpmath)
    let (phi, m) = (-1.788_575_894_471_164_1e19, -1.244_349_504_000_301_7e35);
    let (phi2, m2) = (3.560_108_682_609_496e16, -1.24e35);
    xsref::assert_cases(
        ellipkinc,
        1e-15,
        &[((phi, m), -1_348.954_827_564_235_2), ((phi2, m2), 2.689_647_972_067_577)],
    );
    xsref::assert_cases(
        ellipeinc,
        1e-15,
        &[((phi, m), -4.016_600_941_581_635_3e36), ((phi2, m2), 7.980_943_234_086_402e33)],
    );
    // overflows (was NaN)
    let (phi, m) = (-7.497_579_196_689_92e261, -2.657_819_711_198_385_3e169);
    xsref::assert_cases(
        ellipeinc,
        0.0,
        &[((phi, m), f64::NEG_INFINITY), ((-phi, m), f64::INFINITY)],
    );
}

#[test]
fn test_ellipeinc_infinite_m() {
    // odd in phi, like for finite m
    let inf = f64::INFINITY;
    for (phi, expected) in [(1.0, inf), (-1.0, -inf), (0.0, 0.0), (-0.0, -0.0)] {
        assert_eq!(xsf::ellipeinc(phi, -inf).to_bits(), expected.to_bits(), "phi={phi}");
    }
}

#[test]
fn test_ellipkinc_ellipeinc_agm_phase() {
    // Regression test for scipy/scipy#19498: the AGM loop chose the wrong multiple of pi.
    // Reference values from mpmath.ellipf(phi, m) and mpmath.ellipe(phi, m) at 50 digits.
    let (phi, m) = (0.554_999_034_829_781_9, 0.127_060_253_286_362_56);
    xsref::assert_cases(ellipkinc, 1e-15, &[((phi, m), 0.558_458_912_179_125_1)]);
    xsref::assert_cases(ellipeinc, 1e-15, &[((phi, m), 0.551_576_816_785_566)]);
}

#[test]
fn test_ellipkinc_m1_pi2() {
    // fl(pi/2) < pi/2, so F(fl(pi/2) | 1) is finite (reference value from mpmath and Arb)
    let expected = 38.025_003_373_828_866;
    xsref::assert_cases(
        ellipkinc,
        1e-15,
        &[((FRAC_PI_2, 1.0), expected), ((-FRAC_PI_2, 1.0), -expected)],
    );
    // but infinite just above
    let above = FRAC_PI_2.next_up();
    xsref::assert_cases(
        ellipkinc,
        0.0,
        &[((above, 1.0), f64::INFINITY), ((-above, 1.0), f64::NEG_INFINITY)],
    );
}

#[test]
fn test_ellipkinc_near_pi() {
    // Arb at the exact f64 inputs.
    xsref::assert_cases(
        ellipkinc,
        3e-15,
        &[((11.0 * PI, -1e6), 0.182_469_051_964_988_75), ((PI, -9e29), 7.550_344_855_427_38e-14)],
    );
}

#[test]
fn test_ellipkinc_near_pi2_m_near_1() {
    // Arb at the exact f64 inputs.
    let m = 1.0 - f64::EPSILON / 2.0;
    xsref::assert_cases(
        ellipkinc,
        3e-15,
        &[((FRAC_PI_2, m), 19.754_694_640_147_109), ((3.0 * FRAC_PI_2, m), 59.264_083_920_441_33)],
    );
}

xsref::tests! {
    test_ellipe: "ellipe", "d-d", |x| xsf::ellipe(x[0]);
    test_ellipeinc: "ellipeinc", "d_d-d", |x| xsf::ellipeinc(x[0], x[1]);
    test_ellipj: "ellipj", "d_d-d_d_d_d", |x| xsf::ellipj(x[0], x[1]);
}

#[test]
fn test_ellippi_arb() {
    let below = 1.0 - f64::EPSILON / 2.0;
    let above = 1.0 + f64::EPSILON;
    xsref::assert_cases(
        ellippi,
        3e-15,
        &[
            ((0.5, 0.2), 2.369_674_499_839_966_6),
            ((2.0, 0.5), -0.313_544_683_465_184_05),
            ((1e20, 0.5), -5.034_307_962_536_964e-21),
            ((2.0, -2.0), 0.303_283_723_335_666_06),
            ((-1e-10, 0.875), 2.473_596_173_597_175),
            ((0.7501, 0.75), 4.845_348_173_107_209),
            ((below, below), 9.007_199_254_741_002e15),
            ((above, below), -4.214_834_719_445_440_5e15),
        ],
    );
}

#[test]
fn test_ellippiinc_arb() {
    let below = 1.0 - f64::EPSILON / 2.0;
    let above = 1.0 + f64::EPSILON;
    xsref::assert_cases(
        ellippiinc,
        3e-15,
        &[
            ((0.0, -2.0, -2.0), -1.424_385_437_641_423_6),
            ((0.0, 1.25, 0.75), 1.543_544_340_727_297_3),
            ((0.0, 1.25, 1.0), 1.821_468_319_699_330_7),
            ((0.0, PI, -9e29), 7.550_344_855_427_378e-14),
            ((0.5, 1.2, 0.2), 1.579_054_926_250_550_9),
            ((5.0, 0.3, 0.2), 0.362_664_730_610_888_6),
            ((5.0, 1.2, 0.2), 0.074_247_959_689_255_5),
            ((5.0, 1.2, -1.0), 0.175_237_118_953_504_27),
            ((-3.0, 1.25, -3.0), 0.563_821_532_580_997_7),
            ((5.0, 2.5, 0.2), -0.469_987_306_138_522_8),
            ((5.0, -4.5, -2.0), -0.507_003_876_503_481_9),
            ((0.3, 1e5, -0.8), 101_312.147_101_792_7),
            ((2.0, 1e5, 0.0), -0.035_786_932_626_347_29),
            ((3.0, 1.3, 1.0), -0.397_517_158_326_907_9),
            ((1.0, 1.4, 1.0), 18.284_893_471_699_224),
            ((0.5, FRAC_PI_2, 1.0), 74.803_556_267_377_27),
            ((below, FRAC_PI_2, below), 9.007_199_202_397_17e15),
            ((above, FRAC_PI_2, below), -4.214_834_693_273_524_5e15),
            ((1e20, 2e-10, 0.5), 5.493_061_443_340_548e-11),
            ((-1e20, 1e-10, 0.5), 7.853_981_633_974_483e-11),
            ((0.1, 1e-310, 0.5), 1e-310),
        ],
    );
}

#[test]
fn test_ellippi_special_values() {
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    for m in [-2.0, 0.0, 0.75, 1.0] {
        assert_eq!(xsf::ellippi(0.0, m), xsf::ellipk(m));
    }
    xsref::assert_close(xsf::ellippi(2.0, 0.0), 0.0, 0.0, (2.0, 0.0));
    xsref::assert_cases(ellippi, 0.0, &[((1.0, 0.5), inf), ((0.5, 1.0), inf), ((2.0, 1.0), -inf)]);
    xsref::assert_cases(
        ellippiinc,
        0.0,
        &[
            ((0.0, -2.0, 1.0), -inf),
            ((2.0, inf, 0.5), -inf),
            ((1.0, 2.0, 0.5), inf),
            ((1.0, -2.0, 0.5), -inf),
            ((2.0, 2.0, 1.0), -inf),
            ((2.0, -2.0, 1.0), inf),
            ((3.0, -0.0, 0.5), -0.0),
        ],
    );
    xsref::assert_nan(ellippi, &[(0.5, 1.5), (nan, 1.0), (1.0, nan)]);
    xsref::assert_nan(
        ellippiinc,
        &[(2.0, inf, 0.0), (0.5, 0.1, 1.5), (nan, 0.0, 0.5), (0.0, nan, 0.5), (1.0, 0.0, nan)],
    );
}

#[test]
fn test_ellipj_near_1() {
    // m close to 1 with large |u| (reference values from mpmath)
    xsref::assert_cases(
        ellipj,
        1e-12,
        &[(
            (-607.281_543_046_733_3, 0.999_999_999_999_475_6),
            [
                0.999_999_999_997_620_9,
                2.181_313_477_196_956_8e-6,
                2.298_366_119_731_372e-6,
                -61.261_058_926_314_45,
            ],
        )],
    );
    xsref::assert_cases(
        ellipj,
        1e-14,
        &[
            (
                (30.0, 0.999_999_999_999_9),
                [
                    0.991_112_190_818_886_4,
                    -0.133_028_663_115_087_02,
                    0.133_028_663_115_456_34,
                    1.704_220_507_506_328_7,
                ],
            ),
            (
                // between K and 2K
                (21.5988, 0.999_999_999_999),
                [
                    0.999_999_954_996_353_5,
                    -3.000_121_513_706_456e-4,
                    3.000_138_179_281_605_5e-4,
                    1.571_096_338_950_767_8,
                ],
            ),
            (
                (-400.0, 1.0),
                [-1.0, 3.830_339_193_428_011_4e-174, 3.830_339_193_428_011_4e-174, -FRAC_PI_2],
            ),
        ],
    );
    xsref::assert_cases(
        ellipj,
        1e-11,
        &[(
            // near -21 K
            (-407.508_951_116_008_1, 0.999_999_999_999_999_8),
            [-1.0, 9.183_585_813_193_36e-10, 1.492_943_359_303_742e-8, -32.986_722_861_774_47],
        )],
    );
    xsref::assert_cases(
        ellipj,
        1e-10,
        &[((720.0, 1.0), [1.0, 4.064_461_604_84e-313, 4.064_461_604_84e-313, FRAC_PI_2])],
    );
    // the smallest subnormal sech(u)
    let (_, cn, dn, _) = xsf::ellipj(-745.5, 1.0);
    xsref::assert_close([cn, dn], [DENORM_MIN; 2], 0.0, (-745.5, 1.0));

    // dn near the quarter period, where 1 - m sn^2 cancels (reference value from mpmath)
    let input = (12.706_487_231_104_472, 0.999_999_999_85);
    xsref::assert_close(ellipj(input)[2], 1.224_806_159_815_916_4e-5, 1e-13, input);

    // The periodic outputs stay bounded at large |u|.
    for u in [-1e18, 1e17, 1e18] {
        let (sn, cn, dn, _) = xsf::ellipj(u, 0.999_999_999_9);
        assert!(sn.abs() <= 1.0 && cn.abs() <= 1.0 && dn.abs() <= 1.0, "ellipj({u})");
    }
}

#[test]
fn test_ellipj_large_u() {
    // Arb references at the exact binary64 inputs.
    xsref::assert_cases(
        ellipj,
        4e-15,
        &[
            (
                (1e30, 0.5),
                [
                    -0.479_680_397_618_716_9,
                    0.877_443_283_717_158_4,
                    0.940_719_595_878_694_8,
                    8.472_130_847_939_79e29,
                ],
            ),
            (
                (-1e16, -2.0),
                [
                    -0.639_536_388_032_607_8,
                    -0.768_760_826_513_816,
                    1.348_337_340_295_665_3,
                    -1.340_933_408_990_525_8e16,
                ],
            ),
        ],
    );
}

#[test]
fn test_ellipj_max_u_amplitude() {
    let am = |input| ellipj(input)[3];
    let (max, inf) = (f64::MAX, f64::INFINITY);
    // Arb references at the exact binary64 inputs.
    let (m, want) = (1e-15, 1.797_693_134_862_315_3e308);
    let (m2, want2) = (2.0_f64.powi(-37), 1.797_693_134_859_045_7e308);
    xsref::assert_cases(
        am,
        f64::EPSILON,
        &[((-max, m), -want), ((max, m), want), ((-max, m2), -want2), ((max, m2), want2)],
    );
    xsref::assert_cases(
        am,
        0.0,
        &[
            ((5e294, -1e30), inf),
            ((-5e294, -1e30), -inf),
            ((1e295, -1e30), inf),
            ((-1e295, -1e30), -inf),
            ((max, -1e30), inf),
            ((-max, -1e30), -inf),
        ],
    );
}

#[test]
fn test_ellipj_reduced_components() {
    const SN: usize = 0;
    const CN: usize = 1;
    const AM: usize = 3;
    // Arb references for individual components near zeros and reduction boundaries.
    for (u, m, component, want, rtol) in [
        (5.114e17, 0.5, CN, -2.316_795_958_035_672_7e-5, 4e-15),
        (9.497e15, 1e-17, SN, 1.153_144_476_208_473_7e-4, 1e-12),
        (1.567e11, -1e-17, SN, 5.168_968_989_198_215e-6, 4e-15),
        (4.365e11, -1e6, SN, 3.927_475_431_902_274_5e-7, 2e-14),
        (1.7e-13, -1e28, AM, 1.207_747_637_678_762e-7, 2e-15),
        (12.44, 1.0 - 1e-6, CN, -0.031_572_948_466_286_464, 4e-15),
        (1e50, -1e30, AM, 4.372_423_752_376_923e63, 4e-15),
        (1e155, -1e308, AM, 4.412_542_607_512_386_6e306, 4e-15),
        (3e298, -1e22, AM, 1.763_966_513_095_502_3e308, 4e-15),
        (1.504_204_081_631_388_7e32, 0.5, SN, -0.130_431_474_649_702_7, 4e-15),
    ] {
        xsref::assert_close(ellipj((u, m))[component], want, rtol, (u, m, component));
    }
}

#[test]
fn test_ellipj_am_small_u() {
    // m = 1 or close to 1, where 2 atan(e^u) - pi/2 cancels (reference values from mpmath)
    xsref::assert_cases(
        |input| ellipj(input)[3],
        1e-15,
        &[
            ((1e-30, 1.0), 1e-30),
            ((1.29e-15, 1.0), 1.29e-15),
            ((-1.27e-10, 1.0), -1.27e-10),
            ((1e-30, 0.999_999_999_95), 1e-30),
            ((1e-5, 0.999_999_999_95), 9.999_999_999_833_334e-6),
        ],
    );
}

#[test]
fn test_ellipj_signed_zero() {
    for m in [-1e12, -2.0, -1e-20, -0.0, 0.5, 1.0 - 1e-12] {
        for u in [-0.0, 0.0_f64] {
            xsref::assert_close(ellipj((u, m)), [u, 1.0, 1.0, u], 0.0, (u, m));
        }
    }
}

#[test]
fn test_ellipj_complex_arb() {
    // Arb references at the exact binary64 inputs.
    xsref::assert_cases(
        ellipj_complex,
        5e-14,
        &[
            (
                (c64(0.5, 0.75), 0.3),
                [
                    c64(0.655_979_805_742_069_3, 0.691_649_517_586_043_5),
                    c64(1.103_263_123_367_571_6, -0.411_241_984_416_919_4),
                    c64(1.016_054_435_820_497_3, -0.133_961_754_466_817_85),
                    c64(0.536_425_758_429_955_4, 0.736_313_286_248_73),
                ],
            ),
            (
                (c64(-0.25, 0.5), -2.0),
                [
                    c64(-0.213_486_348_168_441_86, 0.500_936_836_584_584_9),
                    c64(1.102_168_801_951_691, 0.097_029_761_426_854_43),
                    c64(0.811_619_184_239_278_7, -0.263_530_429_004_659_8),
                    c64(-0.191_327_315_609_005_45, 0.490_358_612_610_611_2),
                ],
            ),
            (
                (c64(9.0, 0.25), 0.5),
                [
                    c64(0.997_914_652_298_721_2, 0.033_897_692_113_906_3),
                    c64(0.191_282_376_231_335_95, -0.176_843_284_290_172_63),
                    c64(0.709_384_356_531_456_5, -0.023_842_507_470_122_02),
                    c64(7.664_596_697_522_514, 0.179_103_680_060_029_3),
                ],
            ),
            (
                (c64(0.25, 10.0), f64::EPSILON / 4.0),
                [
                    c64(2_724.717_441_262_085_7, 10_670.858_149_056_256),
                    c64(10_670.858_193_044_81, -2_724.717_430_029_963),
                    c64(1.000_000_002_954_390_3, -1.613_990_786_912_162_8e-9),
                    c64(0.250_000_000_806_995_4, 10.000_000_001_477_195),
                ],
            ),
            // The nearest binary64 value to i K(1 - m).
            (
                (c64(0.0, 1.854_074_677_301_371_9), 0.5),
                [
                    c64(0.0, 3.350_573_350_362_863e16),
                    c64(3.350_573_350_362_863e16, 0.0),
                    c64(2.369_213_136_904_510_4e16, 0.0),
                    c64(0.0, 38.743_640_149_019_32),
                ],
            ),
        ],
    );
}

#[test]
fn test_ellipj_complex_real_axis() {
    for m in [-2.0, 0.0, 0.5, 1.0] {
        for x in [-9.0, -0.0, 0.0, 0.25, 30.0] {
            let got = ellipj_complex((c64(x, 0.0), m));
            assert!(got.iter().all(|z| z.re.is_finite()));
            xsref::assert_close(got.map(|z| z.re), ellipj((x, m)), 5e-14, (x, m));
            assert_eq!(got.map(|z| z.im), [0.0; 4]);
        }
    }
    let input = (c64(1e16, 0.0), 0.5);
    let [sn, ..] = ellipj_complex(input);
    xsref::assert_close_atol(sn.re, 0.693_080_917_047_629_1, 0.0, 1e-15, input);
    let input = (c64(1.854_074_677_301_371_9, 0.0), 0.5);
    let [_, cn, ..] = ellipj_complex(input);
    xsref::assert_close_atol(cn.re, 2.984_563_820_671_77e-17, 0.0, 1e-30, input);
}

#[test]
fn test_ellipj_complex_signed_zero() {
    for m in [-1e12, -1e-20, 1.0] {
        for (x, y) in [(-0.0, -0.0), (-0.0, 0.0), (0.0, -0.0), (0.0_f64, 0.0_f64)] {
            let z = Complex64::new(x, y);
            // sn(z) ~ z, cn(z) ~ 1 - z^2 / 2, dn(z) ~ 1 - m z^2 / 2 and am(z) ~ z
            let want = [z, Complex64::new(1.0, -x * y), Complex64::new(1.0, -m * x * y), z];
            xsref::assert_close(ellipj_complex((z, m)), want, 0.0, (z, m));
        }
    }
    for x in [-0.5, 0.5, f64::INFINITY] {
        for y in [-0.0, 0.0] {
            let z = Complex64::new(x, y);
            // sn = tanh z, cn = dn = sech z and am = gd z
            let want = [y, -x.signum() * y, -x.signum() * y, y];
            xsref::assert_close(ellipj_complex((z, 1.0)).map(|w| w.im), want, 0.0, z);
        }
    }
    let z = Complex64::new(f64::NAN, -0.0);
    let want = [f64::NAN, f64::NAN, f64::NAN, -0.0];
    xsref::assert_close(ellipj_complex((z, 1.0)).map(|w| w.im), want, 0.0, z);
}

#[test]
fn test_ellipj_complex_am_cut() {
    let (_, _, _, right) = xsf::ellipj(Complex64::new(0.0, 2.0), 1.0);
    let (_, _, _, left) = xsf::ellipj(Complex64::new(-0.0, 2.0), 1.0);
    assert_eq!((right.re, left.re), (PI, -PI));
    assert_eq!(right.im, left.im);

    let (_, _, _, above) = xsf::ellipj(Complex64::new(-0.0, 0.25), 0.5);
    let (_, _, _, below) = xsf::ellipj(Complex64::new(0.25, -0.0), 0.5);
    assert_eq!(above.re.to_bits(), (-0.0_f64).to_bits());
    assert_eq!(below.im.to_bits(), (-0.0_f64).to_bits());
    let (sn, _, _, _) = xsf::ellipj(Complex64::new(-0.0, 0.25), -2.0);
    assert_eq!(sn.re.to_bits(), (-0.0_f64).to_bits());
}

#[test]
fn test_ellipj_complex_reduction_limits() {
    let pole = 5.969_854_608_178_058e19;
    xsref::assert_nan(
        ellipj_complex,
        &[
            (c64(1e100, 0.0), 0.5),
            (c64(2_393_460_300_860_368.0, 2.0), 0.777_251_184_834_123_3),
            (c64(0.0, pole), 0.3),
        ],
    );

    // Near the boundary between two quarter counts.
    let input = (c64(0.0, pole / 2.0), 0.3);
    let expected = c64(0.0, 1.351_131_068_962_999_2);
    xsref::assert_close_atol(ellipj_complex(input)[0], expected, 0.0, 2e-12, input);

    // Just inside K'/2, although the high words put the residual on the boundary.
    let input = (c64(0.490_873_852_123_405_2, 10.050_634_118_119_207), f64::EPSILON / 4.0);
    let expected = c64(5_461.243_185_897_335, 10_217.267_289_470_8);
    xsref::assert_close_atol(ellipj_complex(input)[0], expected, 0.0, 1e-10, input);

    let y = 1.598_693_750_386_681_9e18;
    let input = (c64(1.4e-6, y), 0.5);
    xsref::assert_close(ellipj_complex(input)[0].im, -0.001_060_163_903_245_705_3, 1e-15, input);
    let input = (c64(1.854_074_677_301_371_9, y), 0.5);
    xsref::assert_close(ellipj_complex(input)[2].re, 1.038_960_625_181_300_3e-15, 1e-15, input);

    for (x, y, re, im) in [
        (0.25, 1.130_211_707_759_394e24, 0.529_528_500_239_723_6, -1.196_404_158_884_031_7),
        (0.125, 8.318_700_333_945_978e23, 0.610_994_375_228_141, -2.271_960_192_394_487_4),
        (0.25, 1.126_035_409_533_194_4e24, 0.598_418_898_547_294_1, -1.327_504_960_548_195),
    ] {
        let input = (c64(x, y), 0.5);
        xsref::assert_close_atol(ellipj_complex(input)[0], c64(re, im), 0.0, 1e-15, input);
    }
}

#[test]
fn test_ellipj_complex_underflow() {
    let input = (c64(1e-250, 1e-250), -1e308);
    xsref::assert_close(ellipj_complex(input)[2].im, 1e-192, 1e-15, input);

    let input = (c64(DENORM_MIN, 347.0), -1e-300);
    let [sn, cn, _, _] = ellipj_complex(input);
    let expected = 1.070_250_361_174_112_6e-174;
    xsref::assert_close([sn.re, cn.im], [-expected, expected], 1e-15, input);

    let input = (c64(1.427_781_341_836_205_5e307, 0.0), 1e-323);
    xsref::assert_close(ellipj_complex(input)[0].re, -3.404_853_127_805_234e-16, 1e-15, input);
}

#[test]
fn test_ellipj_complex_branch_and_dn_sign() {
    // Arb references at the exact binary64 inputs.
    let (_, _, _, am) = xsf::ellipj(Complex64::new(3.157_479_824_015_545, 4.0), 0.02);
    assert_eq!(am.re, TAU);

    let input = (c64(0.0, 18.791_015_625), -7.628_711_515_097_353e-16);
    xsref::assert_close(ellipj_complex(input)[2].re, 7.568_990_311_862_427e-20, 1e-9, input);
}
