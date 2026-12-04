use core::f64::consts::{FRAC_PI_2, PI};

use num_complex::Complex64;

use crate::DENORM_MIN;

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
    assert_eq!(xsf::ellipcel(1.0, -3.0, 1.0, 1.0), 0.0);
}

#[test]
fn test_cel_endpoints() {
    assert_eq!(xsf::ellipcel(0.0, 2.0, 1.0, 1.0), f64::INFINITY);
    assert_eq!(xsf::ellipcel(-0.0, -2.0, 1.0, 1.0), f64::NEG_INFINITY);
    assert_eq!(xsf::ellipcel(0.5, -0.0, 1.0, -1.0), f64::NEG_INFINITY);
    assert_eq!(xsf::ellipcel(0.0, 0.0, -1.0, 0.0), f64::NEG_INFINITY);
    assert_eq!(xsf::ellipcel(0.0, 0.0, 0.0, 0.0), 0.0);
    assert_cel([0.0, 1.0, 1.0, 0.0], 1.0);
    assert_cel([0.0, -2.0, 1.0, 0.0], xsf::elliprc(1.0, -2.0));
    assert_cel([0.5, 0.0, -1.0, 0.0], -xsf::ellipk(0.75));
    assert_eq!(xsf::ellipcel(0.5, 2.0, f64::INFINITY, 1.0), f64::INFINITY);
    assert_eq!(xsf::ellipcel(0.5, 2.0, 0.0, f64::NEG_INFINITY), f64::NEG_INFINITY);
    assert_eq!(xsf::ellipcel(0.5, -2.0, 0.0, f64::INFINITY), f64::NEG_INFINITY);
    assert_eq!(xsf::ellipcel(0.0, 2.0, f64::INFINITY, 0.0), f64::INFINITY);
    assert_eq!(xsf::ellipcel(0.0, 2.0, f64::INFINITY, -1.0), f64::NEG_INFINITY);
    assert_eq!(xsf::ellipcel(0.5, 0.0, f64::INFINITY, -1.0), f64::NEG_INFINITY);
    assert_eq!(xsf::ellipcel(0.5, 1.0, f64::INFINITY, -f64::MAX), f64::INFINITY);
    assert_eq!(xsf::ellipcel(0.5, -2.0, f64::INFINITY, f64::NEG_INFINITY), f64::INFINITY);
    assert!(xsf::ellipcel(0.5, -2.0, f64::INFINITY, f64::INFINITY).is_nan());
    assert!(xsf::ellipcel(0.5, 2.0, f64::INFINITY, f64::NEG_INFINITY).is_nan());
    for i in 0..4 {
        let mut args = [0.0; 4];
        args[i] = f64::NAN;
        let [kc, p, a, b] = args;
        assert!(xsf::ellipcel(kc, p, a, b).is_nan());
    }
    assert!(xsf::ellipcel(f64::INFINITY, 1.0, 1.0, 1.0).is_nan());
    assert!(xsf::ellipcel(0.5, f64::INFINITY, f64::INFINITY, 1.0).is_nan());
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

fn assert_cel([kc, p, a, b]: [f64; 4], expected: f64) {
    let got = xsf::ellipcel(kc, p, a, b);
    assert!(
        (got - expected).abs() <= 3e-15 * expected.abs(),
        "ellipcel({kc:e}, {p:e}, {a:e}, {b:e}): {got:e} != {expected:e}"
    );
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
    for (got, expected) in [
        (xsf::ellipkinc(phi, m), -1_348.954_827_564_235_2),
        (xsf::ellipeinc(phi, m), -4.016_600_941_581_635_3e36),
        (xsf::ellipkinc(phi2, m2), 2.689_647_972_067_577),
        (xsf::ellipeinc(phi2, m2), 7.980_943_234_086_402e33),
    ] {
        let rel = (got - expected).abs() / expected.abs();
        assert!(rel < 1e-15, "rel = {rel:e}");
    }
    // overflows (was NaN)
    let (phi, m) = (-7.497_579_196_689_92e261, -2.657_819_711_198_385_3e169);
    assert_eq!(xsf::ellipeinc(phi, m), f64::NEG_INFINITY);
    assert_eq!(xsf::ellipeinc(-phi, m), f64::INFINITY);
}

#[test]
fn test_ellipkinc_ellipeinc_agm_phase() {
    // Regression test for scipy/scipy#19498: the AGM loop chose the wrong multiple of pi.
    // Reference values from mpmath.ellipf(phi, m) and mpmath.ellipe(phi, m) at 50 digits.
    let (phi, m) = (0.554_999_034_829_781_9, 0.127_060_253_286_362_56);
    for (got, expected) in [
        (xsf::ellipkinc(phi, m), 0.558_458_912_179_125_1),
        (xsf::ellipeinc(phi, m), 0.551_576_816_785_566),
    ] {
        let rel = (got - expected).abs() / expected.abs();
        assert!(rel <= 1e-15, "rel = {rel:e}");
    }
}

#[test]
fn test_ellipkinc_m1_pi2() {
    // fl(pi/2) < pi/2, so F(fl(pi/2) | 1) is finite (reference value from mpmath and Arb)
    let expected = 38.025_003_373_828_866;
    for s in [1.0, -1.0] {
        let got = xsf::ellipkinc(s * core::f64::consts::FRAC_PI_2, 1.0);
        let rel = (got - s * expected).abs() / expected;
        assert!(rel < 1e-15, "{got} != {}", s * expected);
    }
    // but infinite just above
    let above = f64::from_bits(core::f64::consts::FRAC_PI_2.to_bits() + 1);
    assert_eq!(xsf::ellipkinc(above, 1.0), f64::INFINITY);
    assert_eq!(xsf::ellipkinc(-above, 1.0), f64::NEG_INFINITY);
}

#[test]
fn test_ellipkinc_near_pi() {
    // Arb at the exact f64 inputs.
    xsref::np_assert_allclose!(
        [xsf::ellipkinc(11.0 * PI, -1e6), xsf::ellipkinc(PI, -9e29)],
        [0.182_469_051_964_988_75, 7.550_344_855_427_38e-14],
        rtol = 3e-15
    );
}

#[test]
fn test_ellipkinc_near_pi2_m_near_1() {
    // Arb at the exact f64 inputs.
    let m = 1.0 - f64::EPSILON / 2.0;
    xsref::np_assert_allclose!(
        [xsf::ellipkinc(FRAC_PI_2, m), xsf::ellipkinc(3.0 * FRAC_PI_2, m)],
        [19.754_694_640_147_109, 59.264_083_920_441_33],
        rtol = 3e-15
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
    for (n, m, expected) in [
        (0.5, 0.2, 2.369_674_499_839_966_6),
        (2.0, 0.5, -0.313_544_683_465_184_05),
        (1e20, 0.5, -5.034_307_962_536_964e-21),
        (2.0, -2.0, 0.303_283_723_335_666_06),
        (-1e-10, 0.875, 2.473_596_173_597_175),
        (0.7501, 0.75, 4.845_348_173_107_209),
        (below, below, 9.007_199_254_741_002e15),
        (above, below, -4.214_834_719_445_440_5e15),
    ] {
        let got = xsf::ellippi(n, m);
        let rel = ((got - expected) / expected).abs();
        assert!(rel < 3e-15, "ellippi({n}, {m}): {got} != {expected} (rel = {rel:e})");
    }
}

#[test]
fn test_ellippiinc_arb() {
    let below = 1.0 - f64::EPSILON / 2.0;
    let above = 1.0 + f64::EPSILON;
    for (n, phi, m, expected) in [
        (0.0, -2.0, -2.0, -1.424_385_437_641_423_6),
        (0.0, 1.25, 0.75, 1.543_544_340_727_297_3),
        (0.0, 1.25, 1.0, 1.821_468_319_699_330_7),
        (0.0, PI, -9e29, 7.550_344_855_427_378e-14),
        (0.5, 1.2, 0.2, 1.579_054_926_250_550_9),
        (5.0, 0.3, 0.2, 0.362_664_730_610_888_6),
        (5.0, 1.2, 0.2, 0.074_247_959_689_255_5),
        (5.0, 1.2, -1.0, 0.175_237_118_953_504_27),
        (-3.0, 1.25, -3.0, 0.563_821_532_580_997_7),
        (5.0, 2.5, 0.2, -0.469_987_306_138_522_8),
        (5.0, -4.5, -2.0, -0.507_003_876_503_481_9),
        (0.3, 1e5, -0.8, 101_312.147_101_792_7),
        (2.0, 1e5, 0.0, -0.035_786_932_626_347_29),
        (3.0, 1.3, 1.0, -0.397_517_158_326_907_9),
        (1.0, 1.4, 1.0, 18.284_893_471_699_224),
        (0.5, FRAC_PI_2, 1.0, 74.803_556_267_377_27),
        (below, FRAC_PI_2, below, 9.007_199_202_397_17e15),
        (above, FRAC_PI_2, below, -4.214_834_693_273_524_5e15),
        (1e20, 2e-10, 0.5, 5.493_061_443_340_548e-11),
        (-1e20, 1e-10, 0.5, 7.853_981_633_974_483e-11),
        (0.1, 1e-310, 0.5, 1e-310),
    ] {
        let got = xsf::ellippiinc(n, phi, m);
        let rel = ((got - expected) / expected).abs();
        assert!(rel < 3e-15, "ellippiinc({n}, {phi}, {m}): {got} != {expected} (rel = {rel:e})");
    }
}

#[test]
fn test_ellippi_special_values() {
    use xsf::{ellipk, ellippi, ellippiinc};

    for m in [-2.0, 0.0, 0.75, 1.0] {
        assert_eq!(ellippi(0.0, m), ellipk(m));
    }
    assert_eq!(ellippi(2.0, 0.0), 0.0);
    assert_eq!(ellippi(1.0, 0.5), f64::INFINITY);
    assert_eq!(ellippi(0.5, 1.0), f64::INFINITY);
    assert_eq!(ellippi(2.0, 1.0), f64::NEG_INFINITY);
    assert_eq!(ellippiinc(0.0, -2.0, 1.0), f64::NEG_INFINITY);
    assert_eq!(ellippiinc(2.0, f64::INFINITY, 0.5), f64::NEG_INFINITY);
    assert!(ellippiinc(2.0, f64::INFINITY, 0.0).is_nan());
    assert_eq!(ellippiinc(1.0, 2.0, 0.5), f64::INFINITY);
    assert_eq!(ellippiinc(1.0, -2.0, 0.5), f64::NEG_INFINITY);
    assert_eq!(ellippiinc(2.0, 2.0, 1.0), f64::NEG_INFINITY);
    assert_eq!(ellippiinc(2.0, -2.0, 1.0), f64::INFINITY);
    assert_eq!(ellippiinc(3.0, -0.0, 0.5).to_bits(), (-0.0_f64).to_bits());
    assert!(ellippi(0.5, 1.5).is_nan());
    assert!(ellippiinc(0.5, 0.1, 1.5).is_nan());
    assert!(ellippi(f64::NAN, 1.0).is_nan());
    assert!(ellippi(1.0, f64::NAN).is_nan());
    assert!(ellippiinc(f64::NAN, 0.0, 0.5).is_nan());
    assert!(ellippiinc(0.0, f64::NAN, 0.5).is_nan());
    assert!(ellippiinc(1.0, 0.0, f64::NAN).is_nan());
}

#[test]
fn test_ellipj_near_1() {
    // m close to 1 with large |u| (reference values from mpmath)
    for (u, m, expected, rtol) in [
        (
            -607.281_543_046_733_3,
            0.999_999_999_999_475_6,
            [
                0.999_999_999_997_620_9,
                2.181_313_477_196_956_8e-6,
                2.298_366_119_731_372e-6,
                -61.261_058_926_314_45,
            ],
            1e-12,
        ),
        (
            30.0,
            0.999_999_999_999_9,
            [
                0.991_112_190_818_886_4,
                -0.133_028_663_115_087_02,
                0.133_028_663_115_456_34,
                1.704_220_507_506_328_7,
            ],
            1e-14,
        ),
        (
            // between K and 2K
            21.5988,
            0.999_999_999_999,
            [
                0.999_999_954_996_353_5,
                -3.000_121_513_706_456e-4,
                3.000_138_179_281_605_5e-4,
                1.571_096_338_950_767_8,
            ],
            1e-14,
        ),
        (
            // near -21 K
            -407.508_951_116_008_1,
            0.999_999_999_999_999_8,
            [-1.0, 9.183_585_813_193_36e-10, 1.492_943_359_303_742e-8, -32.986_722_861_774_47],
            1e-11,
        ),
        (
            -400.0,
            1.0,
            [
                -1.0,
                3.830_339_193_428_011_4e-174,
                3.830_339_193_428_011_4e-174,
                -core::f64::consts::FRAC_PI_2,
            ],
            1e-14,
        ),
        (
            720.0,
            1.0,
            [1.0, 4.064_461_604_84e-313, 4.064_461_604_84e-313, core::f64::consts::FRAC_PI_2],
            1e-10,
        ),
    ] {
        let (sn, cn, dn, ph) = xsf::ellipj(u, m);
        for (got, expected) in [sn, cn, dn, ph].into_iter().zip(expected) {
            let rel = (got - expected).abs() / expected.abs();
            assert!(rel < rtol, "ellipj({u}, {m}): {got} != {expected} (rel = {rel:e})");
        }
    }
    // the smallest subnormal sech(u)
    let (_, cn, dn, _) = xsf::ellipj(-745.5, 1.0);
    assert_eq!((cn, dn), (DENORM_MIN, DENORM_MIN));

    // dn near the quarter period, where 1 - m sn^2 cancels (reference value from mpmath)
    let (_, _, dn, _) = xsf::ellipj(12.706_487_231_104_472, 0.999_999_999_85);
    let expected = 1.224_806_159_815_916_4e-5;
    assert!((dn - expected).abs() < 1e-13 * expected, "{dn} != {expected}");

    // The periodic outputs stay bounded at large |u|.
    for u in [-1e18, 1e17, 1e18] {
        let (sn, cn, dn, _) = xsf::ellipj(u, 0.999_999_999_9);
        assert!(sn.abs() <= 1.0 && cn.abs() <= 1.0 && dn.abs() <= 1.0, "ellipj({u})");
    }
}

#[test]
fn test_ellipj_large_u() {
    // Arb references at the exact binary64 inputs.
    for (u, m, expected) in [
        (
            1e30,
            0.5,
            [
                -0.479_680_397_618_716_9,
                0.877_443_283_717_158_4,
                0.940_719_595_878_694_8,
                8.472_130_847_939_79e29,
            ],
        ),
        (
            -1e16,
            -2.0,
            [
                -0.639_536_388_032_607_8,
                -0.768_760_826_513_816,
                1.348_337_340_295_665_3,
                -1.340_933_408_990_525_8e16,
            ],
        ),
    ] {
        let (sn, cn, dn, am) = xsf::ellipj(u, m);
        for (got, want) in [sn, cn, dn, am].into_iter().zip(expected) {
            assert!((got - want).abs() <= 4e-15 * want.abs(), "ellipj({u}, {m}): {got} != {want}");
        }
    }
}

#[test]
fn test_ellipj_max_u_amplitude() {
    // Arb references at the exact binary64 inputs.
    for (m, want) in
        [(1e-15, 1.797_693_134_862_315_3e308), (2.0_f64.powi(-37), 1.797_693_134_859_045_7e308)]
    {
        for u in [-f64::MAX, f64::MAX] {
            let am = xsf::ellipj(u, m).3;
            assert!(
                (am - u.signum() * want).abs() <= f64::EPSILON * want,
                "ellipj({u}, {m}): {am}"
            );
        }
    }
    for u in [5e294, 1e295, f64::MAX] {
        assert_eq!(xsf::ellipj(u, -1e30).3, f64::INFINITY);
        assert_eq!(xsf::ellipj(-u, -1e30).3, f64::NEG_INFINITY);
    }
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
        let (sn, cn, dn, am) = xsf::ellipj(u, m);
        let got = [sn, cn, dn, am][component];
        assert!(
            (got - want).abs() <= rtol * want.abs(),
            "ellipj({u}, {m}).{component}: {got} != {want}",
        );
    }
}

#[test]
fn test_ellipj_am_small_u() {
    // m = 1 or close to 1, where 2 atan(e^u) - pi/2 cancels (reference values from mpmath)
    for (u, m, expected) in [
        (1e-30, 1.0, 1e-30),
        (1.29e-15, 1.0, 1.29e-15),
        (-1.27e-10, 1.0, -1.27e-10),
        (1e-30, 0.999_999_999_95, 1e-30),
        (1e-5, 0.999_999_999_95, 9.999_999_999_833_334e-6),
    ] {
        let (_, _, _, ph) = xsf::ellipj(u, m);
        let rel = (ph - expected).abs() / expected.abs();
        assert!(rel < 1e-15, "ellipj({u}, {m}): {ph} != {expected}");
    }
}

#[test]
fn test_ellipj_complex_arb() {
    // Arb references at the exact binary64 inputs.
    for (x, y, m, expected) in [
        (
            0.5,
            0.75,
            0.3,
            [
                (0.655_979_805_742_069_3, 0.691_649_517_586_043_5),
                (1.103_263_123_367_571_6, -0.411_241_984_416_919_4),
                (1.016_054_435_820_497_3, -0.133_961_754_466_817_85),
                (0.536_425_758_429_955_4, 0.736_313_286_248_73),
            ],
        ),
        (
            -0.25,
            0.5,
            -2.0,
            [
                (-0.213_486_348_168_441_86, 0.500_936_836_584_584_9),
                (1.102_168_801_951_691, 0.097_029_761_426_854_43),
                (0.811_619_184_239_278_7, -0.263_530_429_004_659_8),
                (-0.191_327_315_609_005_45, 0.490_358_612_610_611_2),
            ],
        ),
        (
            9.0,
            0.25,
            0.5,
            [
                (0.997_914_652_298_721_2, 0.033_897_692_113_906_3),
                (0.191_282_376_231_335_95, -0.176_843_284_290_172_63),
                (0.709_384_356_531_456_5, -0.023_842_507_470_122_02),
                (7.664_596_697_522_514, 0.179_103_680_060_029_3),
            ],
        ),
        (
            0.25,
            10.0,
            f64::EPSILON / 4.0,
            [
                (2_724.717_441_262_085_7, 10_670.858_149_056_256),
                (10_670.858_193_044_81, -2_724.717_430_029_963),
                (1.000_000_002_954_390_3, -1.613_990_786_912_162_8e-9),
                (0.250_000_000_806_995_4, 10.000_000_001_477_195),
            ],
        ),
        // The nearest binary64 value to i K(1 - m).
        (
            0.0,
            1.854_074_677_301_371_9,
            0.5,
            [
                (0.0, 3.350_573_350_362_863e16),
                (3.350_573_350_362_863e16, 0.0),
                (2.369_213_136_904_510_4e16, 0.0),
                (0.0, 38.743_640_149_019_32),
            ],
        ),
    ] {
        let (sn, cn, dn, am) = xsf::ellipj(Complex64::new(x, y), m);
        xsref::np_assert_allclose!(
            [sn, cn, dn, am],
            expected.map(|(re, im)| Complex64::new(re, im)),
            rtol = 5e-14
        );
    }
}

#[test]
fn test_ellipj_complex_real_axis() {
    for m in [-2.0, 0.0, 0.5, 1.0] {
        for x in [-9.0, -0.0, 0.0, 0.25, 30.0] {
            let (s, c, d, a) = xsf::ellipj(x, m);
            let (sn, cn, dn, am) = xsf::ellipj(Complex64::new(x, 0.0), m);
            let got = [sn, cn, dn, am];
            assert!(got.iter().all(|z| z.re.is_finite()));
            xsref::np_assert_allclose!(got.map(|z| z.re), [s, c, d, a], rtol = 5e-14);
            assert_eq!(got.map(|z| z.im), [0.0; 4]);
        }
    }
    let (sn, _, _, _) = xsf::ellipj(Complex64::new(1e16, 0.0), 0.5);
    xsref::np_assert_allclose!([sn.re], [0.693_080_917_047_629_1], atol = 1e-15);
    let (_, cn, _, _) = xsf::ellipj(Complex64::new(1.854_074_677_301_371_9, 0.0), 0.5);
    xsref::np_assert_allclose!([cn.re], [2.984_563_820_671_77e-17], atol = 1e-30);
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
    for (x, y, m) in [
        (1e100, 0.0, 0.5),
        (2_393_460_300_860_368.0, 2.0, 0.777_251_184_834_123_3),
        (0.0, pole, 0.3),
    ] {
        let (sn, cn, dn, am) = xsf::ellipj(Complex64::new(x, y), m);
        assert!(
            [sn, cn, dn, am]
                .into_iter()
                .all(|z| z.re.is_nan() && z.im.is_nan()),
            "ellipj({x} + {y}i, {m})"
        );
    }

    // Near the boundary between two quarter counts.
    let (sn, _, _, _) = xsf::ellipj(Complex64::new(0.0, pole / 2.0), 0.3);
    xsref::np_assert_allclose!([sn], [Complex64::new(0.0, 1.351_131_068_962_999_2)], atol = 2e-12);

    // Just inside K'/2, although the high words put the residual on the boundary.
    let u = Complex64::new(0.490_873_852_123_405_2, 10.050_634_118_119_207);
    let (sn, _, _, _) = xsf::ellipj(u, f64::EPSILON / 4.0);
    xsref::np_assert_allclose!(
        [sn],
        [Complex64::new(5_461.243_185_897_335, 10_217.267_289_470_8)],
        atol = 1e-10
    );

    let y = 1.598_693_750_386_681_9e18;
    let (sn, _, _, _) = xsf::ellipj(Complex64::new(1.4e-6, y), 0.5);
    xsref::np_assert_allclose!([sn.im], [-0.001_060_163_903_245_705_3], rtol = 1e-15);
    let (_, _, dn, _) = xsf::ellipj(Complex64::new(1.854_074_677_301_371_9, y), 0.5);
    xsref::np_assert_allclose!([dn.re], [1.038_960_625_181_300_3e-15], rtol = 1e-15);

    for (x, y, re, im) in [
        (0.25, 1.130_211_707_759_394e24, 0.529_528_500_239_723_6, -1.196_404_158_884_031_7),
        (0.125, 8.318_700_333_945_978e23, 0.610_994_375_228_141, -2.271_960_192_394_487_4),
        (0.25, 1.126_035_409_533_194_4e24, 0.598_418_898_547_294_1, -1.327_504_960_548_195),
    ] {
        let (sn, _, _, _) = xsf::ellipj(Complex64::new(x, y), 0.5);
        xsref::np_assert_allclose!([sn], [Complex64::new(re, im)], atol = 1e-15);
    }
}

#[test]
fn test_ellipj_complex_underflow() {
    let (_, _, dn, _) = xsf::ellipj(Complex64::new(1e-250, 1e-250), -1e308);
    xsref::np_assert_allclose!([dn.im], [1e-192], rtol = 1e-15);

    let (sn, cn, _, _) = xsf::ellipj(Complex64::new(DENORM_MIN, 347.0), -1e-300);
    let expected = 1.070_250_361_174_112_6e-174;
    xsref::np_assert_allclose!([sn.re, cn.im], [-expected, expected], rtol = 1e-15);

    let (sn, _, _, _) = xsf::ellipj(Complex64::new(1.427_781_341_836_205_5e307, 0.0), 1e-323);
    xsref::np_assert_allclose!([sn.re], [-3.404_853_127_805_234e-16], rtol = 1e-15);
}

#[test]
fn test_ellipj_complex_branch_and_dn_sign() {
    // Arb references at the exact binary64 inputs.
    let (_, _, _, am) = xsf::ellipj(Complex64::new(3.157_479_824_015_545, 4.0), 0.02);
    assert_eq!(am.re, core::f64::consts::TAU);

    let (_, _, dn, _) =
        xsf::ellipj(Complex64::new(0.0, 18.791_015_625), -7.628_711_515_097_353e-16);
    xsref::np_assert_allclose!([dn.re], [7.568_990_311_862_427e-20], rtol = 1e-9);
}
