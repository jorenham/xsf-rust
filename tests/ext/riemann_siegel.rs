use xsf::{riemann_siegel_theta, riemann_siegel_z};

const INF: f64 = f64::INFINITY;

#[test]
fn test_riemann_siegel_theta() {
    xsref::assert_nan(riemann_siegel_theta, &[f64::NAN]);
    // Arb
    let cases = [
        (1e-300, -2.686_091_709_612_833e-300),
        (0.01, -0.026_858_223_408_248_27),
        (1.0, -1.767_547_952_812_290_4),
        (3.5, -3.160_658_854_900_429),
        (6.29, -3.530_972_827_945_172), // next to the minimum
        (7.99, -3.425_036_056_271_533_6),
        (8.01, -3.422_626_942_501_417),
        (17.0, -0.431_114_983_873_160_83),
        (100.0, 87.972_165_231_787_22),
        (12_345.6, 40_636.248_071_267_626),
        (1e15, 1.585_044_966_425_067e16),
        (1e300, 3.439_688_254_159_022e302),
        (1e306, INF),
        (INF, INF),
    ];
    xsref::assert_cases(riemann_siegel_theta, 1e-15, &cases);
    xsref::assert_cases(riemann_siegel_theta, 1e-15, &cases.map(|(t, y)| (-t, -y)));

    // At and next to the zeros, in absolute terms: one ulp of t changes θ by 2e-15 at 17.8456.
    for (t, y) in [
        (0.0, 0.0),
        (17.8, -0.023_768_075_104_411_17),
        (17.845_599_540_410_86, -8.631_547_144_427_467e-16),
        (17.85, 0.002_296_758_923_038_410_8),
    ] {
        xsref::assert_close_atol(riemann_siegel_theta(t), y, 0.0, 5e-16, t);
    }
}

#[test]
fn test_riemann_siegel_z() {
    let z = |t| riemann_siegel_z(t).unwrap();
    xsref::assert_nan(z, &[f64::NAN]);
    for t in [1.1e12, INF, -INF] {
        assert_eq!(riemann_siegel_z(t), None);
    }

    // Arb, with an absolute tolerance, as Z oscillates with an amplitude of at least 1
    for (t, y) in [
        (0.0, -1.460_354_508_809_586_7),
        (0.5, -1.065_349_212_493_779_3),
        (3.25, -0.551_739_431_214_621_2),
        (14.1, -0.027_463_168_231_813_97),
        (14.134_725_141_734_695, 6.668_186_342_283_778e-16), // next to the first zero
        (14.15, 0.012_130_543_510_709_255),
        (50.0, -0.340_735_005_955_025),
        (307.8, 3.605_152_403_968_725_5),
        (307.9, 4.235_433_618_977_487_5),
        (1234.5, -1.478_000_746_412_044),
        // Lehmer's pair of zeros, and between them
        (7_005.062_866_174_921, 7.849_548_595_650_786e-15),
        (7005.08, 0.003_928_962_876_049_165),
        (7_005.100_564_672_647, -1.718_949_327_083_640_3e-13),
        (1e5, 5.879_592_468_681_765),
        (1e6, -2.806_133_878_430_698_4),
    ] {
        for t in [t, -t] {
            xsref::assert_close_atol(z(t), y, 0.0, 1e-14, t);
        }
    }
}
