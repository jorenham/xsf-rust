use xsf::riemann_siegel_theta;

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

    // At and next to the zeros, compare with the change of 2e-15 per ulp of t at the positive one.
    for (t, y) in [
        (0.0, 0.0),
        (17.8, -0.023_768_075_104_411_17),
        (17.845_599_540_410_86, -8.631_547_144_427_467e-16),
        (17.85, 0.002_296_758_923_038_410_8),
    ] {
        xsref::assert_close_atol(riemann_siegel_theta(t), y, 0.0, 5e-16, t);
    }
}
