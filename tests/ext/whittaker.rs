use num_complex::{Complex, c64};
use xsf::{rgamma, whittaker_m, whittaker_w};

#[test]
fn test_whittaker_m() {
    // Arb at 256 bits, DLMF 13.14.2.
    xsref::assert_cases(
        |(kappa, mu, z)| whittaker_m(kappa, mu, z).unwrap(),
        2e-14,
        &[
            ((2.0, 0.5, 0.0), 0.0),
            ((0.3, 1.2, 2.5), 4.544_280_411_483_155),
            ((-2.5, 0.75, 10.0), 19_058.509_784_425_57),
            ((1.5, -1.25, 0.5), 2.851_477_396_577_269_8),
            ((4.0, 3.0, 0.001), 3.160_471_145_436_143e-11),
            ((-5.0, -7.75, 100.0), 1.904_081_167_025_408_3e20),
            ((0.3, 1.2, 800.0), 2.359_228_687_362_920_7e173),
            ((0.3, 1.2, 1400.0), 3.876_053_830_464_739e303),
            // M_{0,1/2}(z) = 2 sinh(z/2), with 1/2 + μ - κ = 1 exact
            ((0.0, 0.5, 800.0), 5.221_469_689_764_144e173),
            ((10.0, 9.5, 1490.0), 1.522_206_829_830_249e-292),
            // 1/2 + μ - κ = -2^-53 at these binary64 inputs
            ((1.1, 0.6, 100.0), -4_092.618_677_575_549),
            ((1.1, 0.6, 800.0), -4.103_034_939_429_108_3e154),
            // 1/2 + μ - κ = -1 - 2^-53, and -1 + 3 2^-55, which rounds to -1 + 2^-53
            ((2.1, 0.6, 100.0), 42.750_938_113_665_43),
            ((0.1, -1.4, 100.0), -854_474.621_822_601_9),
            ((0.1, -1.4, 800.0), -7.089_498_029_150_407e157),
            // M(-n, b, z) overflows and e^-z M(-n, b, z) underflows
            ((623.0, 0.5, 2615.0), 4.300_478_466_483_56e-6),
            ((500.5, 1.0, 2000.0), -0.006_805_316_016_256_5),
            // z^((μ + 1/2)/2) overflows
            ((200.5, 200.0, 2600.0), 1.316_223_965_053_534e120),
            // e^(-z/4) is subnormal
            ((177.5, 167.0, 2980.0), 5.403_659_889_630_142e-57),
            // z below 4κ, for a large κ
            ((10_000.5, 1.0, 1500.0), -6.927_665_498_603_288e-5),
            ((5e4, 1.5, 2000.0), 1.149_536_739_858_117_7e-7),
            ((2e6, 0.25, 3.0), -4.395_031_253_379_572e-4),
            // z near μ^2 / κ
            ((1e5, 500.0, 5.75), 2.063_456_885_117_471e66),
            // M(a, b, z) overflows
            ((318.0, -11.8, 1410.0), -449_079_637_372_135.8),
        ],
    );
    // M_{κ,-κ-1/2}(z) = e^{z/2} z^{-κ} (DLMF 13.18.3).
    xsref::assert_close(
        whittaker_m(0.25, -0.75, 3.0).unwrap(),
        1.5_f64.exp() / 3.0_f64.powf(0.25),
        2e-15,
        (),
    );
    xsref::assert_nan(
        |(kappa, mu, z)| whittaker_m(kappa, mu, z).unwrap(),
        &[
            (0.0, -0.5, 3.0),
            (1.0, -1.5, 2.0),
            (0.3, 1.2, -1.0),
            (f64::NAN, 1.2, 1.0),
            (f64::INFINITY, 1.2, 1.0),
        ],
    );
    // Limits at z = 0 (DLMF 13.14.14) and z = ∞ (DLMF 13.14.20)
    assert_eq!(whittaker_m(0.3, -0.7, 0.0), Some(f64::INFINITY));
    assert_eq!(whittaker_m(0.3, 1.2, f64::INFINITY), Some(f64::INFINITY));
    assert_eq!(whittaker_m(0.3, -1.1, f64::INFINITY), Some(f64::NEG_INFINITY));
    assert_eq!(whittaker_m(2.0, 0.5, f64::INFINITY), Some(0.0));
    // 1/2 + μ - κ = -2 - 2^-52, just below a pole of Γ
    assert_eq!(whittaker_m(3.25, 0.75 - f64::EPSILON, f64::INFINITY), Some(f64::NEG_INFINITY));
    // 1/2 + μ - κ = -10^20 + 1.75 and -10^20 + 3, where |a.lo| > 1
    assert_eq!(whittaker_m(1e20, 1.25, f64::INFINITY), Some(f64::NEG_INFINITY));
    assert_eq!(whittaker_m(1e20, 2.5, f64::INFINITY), Some(0.0));
    // M(a, b, z) overflows and e^-z M(a, b, z) underflows, but Arb gives -295.6
    assert_eq!(whittaker_m(623.2, 0.5, 2615.0), None);
}

#[test]
fn test_whittaker_m_complex() {
    // Arb at 256 bits, DLMF 13.14.2, and its conjugate below the negative real axis
    let above_cut = c64(5.799_913_817_641_117, -5.799_913_817_641_117);
    xsref::assert_cases(
        |(kappa, mu, z)| whittaker_m(kappa, mu, z).unwrap(),
        2e-14,
        &[
            ((0.3, 1.2, c64(2.5, 1.5)), c64(2.993_647_237_671_086, 4.667_540_171_114_003)),
            ((-1.5, 0.75, c64(-3.0, 4.0)), c64(1.070_918_089_870_275_5, -1.599_615_494_552_111_7)),
            ((2.0, -0.75, c64(-2.0, -5.0)), c64(-228.333_155_947_769_23, 268.165_904_031_437_83)),
            ((0.5, 1.0, c64(0.0, 2.5)), c64(-1.129_481_060_837_814_7, 3.114_507_176_123_892)),
            ((0.5, 1.25, c64(-2.5, 0.0)), above_cut),
            ((0.5, 1.25, c64(-2.5, -0.0)), above_cut.conj()),
            // M or e^{±z/2} overflows or underflows
            (
                (0.3, 1.2, c64(1400.0, 1.0)),
                c64(3.401_954_356_127_185_5e303, 1.857_551_497_190_026_2e303),
            ),
            (
                (1.1, 0.6, c64(800.0, 1.0)),
                c64(-3.603_456_937_901_241e154, -1.962_132_699_414_897_8e154),
            ),
            (
                (-10.0, 9.5, c64(-1490.0, 1.0)),
                c64(1.340_732_950_725_125_8e-292, 7.208_045_675_643_093e-293),
            ),
            (
                (10.0, 9.5, c64(1490.0, 1.0)),
                c64(1.340_732_950_725_125_8e-292, -7.208_045_675_643_093e-293),
            ),
            // One of M(a, b, z) and e^-z M(a, b, z) overflows and the other one underflows
            ((623.0, 0.5, c64(2615.0, 0.0)), c64(4.300_478_466_483_56e-6, 0.0)),
            (
                (-500.5, 1.0, c64(-2000.0, 1.0)),
                c64(-2.290_829_165_589_376e-4, 0.006_806_163_637_238_967),
            ),
            // z^(μ + 1/2) underflows
            (
                (-5.5, -227.4, c64(-2149.0, -66.0)),
                c64(-5.711_419_737_699_372_8e-123, 2.110_121_738_108_951_5e-122),
            ),
            // 1/2 + μ + κ = -2^-53 and 1/2 + μ - κ = -1 - 2^-53 at these binary64 inputs
            (
                (-1.1, 0.6, c64(-49.0, 1.0)),
                c64(7.523_053_935_172_466e-8, -1.369_429_477_072_792_9e-8),
            ),
            (
                (2.1, 0.6, c64(49.0, 1.0)),
                c64(-3.007_759_958_726_632_7e-8, 1.628_413_486_659_617_7e-8),
            ),
            // The 1F1 parameters differ by 1 + O(ε), not exactly 1 (Arb at 400 bits)
            ((-1.3, -0.2, c64(-100.0, 1.0)), c64(998.817_878_320_675_4, 489.665_288_442_344_24)),
            (
                (1.3, -0.2, c64(800.0, 1.0)),
                c64(6.405_049_711_232_598e153, 3.485_550_339_433_75e153),
            ),
            ((-1.05, -0.45, c64(-100.0, 1.0)), c64(21_026.295_058_498_123, -7_253.545_317_203_574)),
            // M(a, b, z) cancels beyond double-double
            (
                (-129.0, -290.6, c64(2797.0, 19.86)),
                c64(-2.329_156_152_111_786_5e-27, 3.223_965_176_295_194_3e-25),
            ),
            // and overflows
            ((318.0, -11.8, c64(1410.0, 0.0)), c64(-449_079_637_372_135.8, 0.0)),
            (
                (240.0, -2.55, c64(2431.0, -0.125)),
                c64(4.178_967_460_893_84e198, -2.032_972_839_548_39e197),
            ),
        ],
    );
    // Limits at z = 0 (DLMF 13.14.14) and z = +∞ (DLMF 13.14.20)
    assert_eq!(whittaker_m(2.0, 0.5, c64(0.0, 0.0)), Some(c64(0.0, 0.0)));
    assert_eq!(whittaker_m(0.3, -0.7, c64(0.0, 0.0)), Some(c64(f64::INFINITY, 0.0)));
    assert_eq!(whittaker_m(0.3, 1.2, c64(f64::INFINITY, 0.0)), Some(c64(f64::INFINITY, 0.0)));
    assert_eq!(whittaker_m(2.0, 0.5, c64(f64::INFINITY, 0.0)), Some(c64(0.0, 0.0)));
    xsref::assert_nan(
        |(kappa, mu, z)| whittaker_m(kappa, mu, z).unwrap(),
        &[
            (0.0, -0.5, c64(1.0, 1.0)),
            (0.3, 1.2, c64(f64::NAN, 1.0)),
            (0.3, 1.2, c64(f64::NEG_INFINITY, 0.0)),
            (0.3, 1.2, c64(0.0, f64::INFINITY)),
            (f64::INFINITY, 1.2, c64(1.0, 1.0)),
        ],
    );
    // Arb gives -295.6
    assert_eq!(whittaker_m(623.2, 0.5, c64(2615.0, 0.0)), None);
    // Arb gives 5.9e433 + 3.2e433i, -1.3e868 + 2.7e868i and 1.9e-982 + 1.3e-982i
    let inf = f64::INFINITY;
    assert_eq!(whittaker_m(0.3, 1.2, c64(2000.0, 1.0)), Some(c64(inf, inf)));
    assert_eq!(whittaker_m(0.0, 0.3, c64(-4000.0, 1.0)), Some(c64(-inf, inf)));
    assert_eq!(whittaker_m(-99.0, -499.75, c64(2000.0, 1.0)), Some(c64(0.0, 0.0)));
    // Arb gives -2.6e333 - 3.9e332i, but e^(-z/2) z^(μ + 1/2) underflows
    assert_eq!(whittaker_m(-107.8, -42.69, c64(1023.0, -20.78)), Some(c64(-inf, -inf)));
    // e^(-z/2) z^(μ + 1/2) is above 2^(2^31)
    assert_eq!(whittaker_m(39.75, -0.75, c64(-4e9, 1e-320)), Some(c64(-inf, inf)));
    // Arb gives 1.2e2760 + 1.6e2760i, but the signs of M(a, b, z) are lost in its overflow
    assert_eq!(whittaker_m(1.0, 800.0, c64(-2000.0, 1.0)), None);
}

#[test]
fn test_whittaker_w() {
    // Arb at 256 bits, DLMF 13.14.3 and its limits at z = 0 (DLMF 13.14.15 - 13.14.19).
    xsref::assert_cases(
        |(kappa, mu, z)| whittaker_w(kappa, mu, z).unwrap(),
        2e-14,
        &[
            ((0.3, 0.25, 0.0), 0.0),
            ((2.0, 0.5, 0.0), 0.0),
            ((3.0, 1.5, 0.0), 0.0),
            ((0.3, 1.2, 2.5), 0.588_353_713_027_313_9),
            ((0.3, -1.2, 2.5), 0.588_353_713_027_313_9),
            ((-2.5, 0.25, 0.01), 0.160_088_764_637_377_74),
            ((5.0, 2.5, 30.0), 4.311_387_305_152_733),
            ((3.0, 1.5, 6.0), 3.584_668_922_486_204),
            ((-1.5, 4.0, 0.1), 129_977.907_855_464_17),
            ((7.5, -0.75, 300.0), 2.304_315_274_331_063e-47),
            ((10.0, 0.0, 1500.0), 1.032_197_442_646_035_6e-294),
            ((10.0, -9.5, 1488.0), 4.082_580_680_506_289e-292),
            // z^((μ + 1/2)/2) overflows
            ((200.0, 200.0, 2600.0), 2.805_793_360_803_738_4e118),
            // e^(-z/4) is subnormal
            ((190.0, 167.0, 2980.0), 564_670_099_851.809_8),
            // U overflows or underflows
            ((105.0, 0.0, 2500.0), 8.583_223_179_730_556e-189),
            ((100.5, 1.0, 2600.0), 7.646_350_158_860_18e-224),
            ((-130.0, 150.0, 30.0), 2.990_543_192_319_892_4e-179),
            ((0.0, 1.0, 1e-200), 1.128_379_167_095_512_7e100),
            ((-82.2, 88.9, 2.88), 5.037_310_590_836_462e-28),
            // the recurrences of U cancel
            ((89.4, 43.9, 15.5), -2.224_832_982_058_775e137),
            // and z is small, also with an integer 2μ or 1/2 + μ - κ
            ((110.9, 33.9, 0.025), -2.778_856_313_228_832_4e259),
            ((172.0, 1.5, 0.0025), 3.450_488_566_376_247e307),
            ((266.0, 0.5, 1.3e-225), -1.666_453_959_326_396e306),
            // 1/2 + |μ| - κ rounds to -14, -12 and -70, but W depends on the rounding
            ((17.0, 2.499_999_999_999_999, 0.000_247), -15_226.594_972_754_092),
            ((16.3, -3.8, 0.02), 2_009_820.140_148_323_5),
            ((120.4, 49.9, 14.0), 5.008_661_648_563_082e198),
            // The rounding still matters close to the first oscillation.
            ((128.4, 63.9, 24.82), 8.646_231_140_976_207e218),
            // Near a root of U(-2, 1, z), the first-order changes in a and b cancel.
            ((2.5, 1e-18, 0.585_786_437_626_905), -2.317_637_742_794_676_4e-17),
            // U(-2, 26, z) at the float next to its root 27 - 27^(1/2)
            ((15.0, 12.5, 21.803_847_577_293_368), 0.006_893_578_905_466_25),
        ],
    );
    // Arb; keep the real value where the W series fails and complex continuation loses digits, and
    // use the series where the recurrences of U cancel.
    xsref::assert_cases(
        |(kappa, mu, z)| whittaker_w(kappa, mu, z).unwrap(),
        1e-12,
        &[
            ((147.8, 71.3, 32.08), 1.645_197_960_690_905_6e263),
            ((17.0 - 4e-15, 6.5, 4.9), 411_341_263_627.354_74),
        ],
    );
    // W_{κ,1/2}(0) = 1/Γ(1 - κ) (DLMF 13.14.17).
    assert_eq!(whittaker_w(0.25, -0.5, 0.0), Some(rgamma(0.75)));
    xsref::assert_nan(
        |(kappa, mu, z)| whittaker_w(kappa, mu, z).unwrap(),
        &[(0.3, 1.2, -1.0), (0.3, f64::NAN, 1.0), (f64::INFINITY, 1.2, 1.0)],
    );
    // Limits at z = 0 (DLMF 13.14.15, 1/2 + μ - κ = -2^-53 in the second) and z = ∞ (13.14.21)
    assert_eq!(whittaker_w(0.3, 1.2, 0.0), Some(f64::INFINITY));
    assert_eq!(whittaker_w(1.1, 0.6, 0.0), Some(f64::NEG_INFINITY));
    assert_eq!(whittaker_w(0.3, 1.2, f64::INFINITY), Some(0.0));
    // 1/2 + μ - κ = -2 - 2^-52 and -2 + 2^-53, on either side of a pole of Γ
    assert_eq!(whittaker_w(3.25, 0.75 - f64::EPSILON, 0.0), Some(f64::NEG_INFINITY));
    assert_eq!(whittaker_w(3.25, 0.75 + 0.5 * f64::EPSILON, 0.0), Some(f64::INFINITY));
    // U(-1, 3, 3) = 0
    assert_eq!(whittaker_w(2.5, 1.0, 3.0), Some(0.0));
    // Arb gives 2.2e-629 and 8.7e-885
    assert_eq!(whittaker_w(-300.0, 0.0, 1.0), Some(0.0));
    assert_eq!(whittaker_w(-300.0, 5.0, 300.0), Some(0.0));
    // Arb gives 2.2e308
    assert_eq!(whittaker_w(171.97, 1.5, 0.0025), Some(f64::INFINITY));
    // about e^(-z/2) z^κ = e^(-4.5e19)
    assert_eq!(whittaker_w(1e17, 1e17, 1e20), Some(0.0));
    // U(-n, 2, z) has the sign (-1)^n for z <= 2 / n, here for n = 3e9 - 1 > 2^31
    assert_eq!(whittaker_w(3e9, 0.5, 1e-10), Some(f64::NEG_INFINITY));
}

#[test]
fn test_whittaker_w_complex() {
    // Arb at 1000 bits, DLMF 13.14.3, and its conjugate below the negative real axis
    let above_cut = c64(-0.009_901_142_459_908_424, -11.090_445_923_410_746);
    xsref::assert_cases(
        |(kappa, mu, z)| whittaker_w(kappa, mu, z).unwrap(),
        2e-14,
        &[
            ((0.5, 0.25, c64(1.0, 2.0)), c64(0.821_336_643_858_475_9, -0.414_128_137_089_257_4)),
            ((-2.5, 1.5, c64(-3.0, 0.5)), c64(0.233_100_970_114_642_8, 0.468_836_515_496_235_1)),
            ((3.0, -0.75, c64(0.0, -10.0)), c64(1_074.385_581_499_271, -275.816_821_724_501_6)),
            ((7.5, 4.0, c64(-20.0, -5.0)), c64(441_128_462_570_457.3, -314_741_637_346_324.06)),
            ((1.5, 0.3, c64(-2.0, 0.0)), above_cut),
            ((1.5, 0.3, c64(-2.0, -0.0)), above_cut.conj()),
            // 1/2 + |μ| - κ = -1
            ((2.5, 1.0, c64(1.0, 1.0)), c64(-2.228_673_532_627_119, -0.485_402_137_609_885_43)),
            // 1/2 + |μ| - κ = -9 + 2.8e-17 and 1 + 2|μ| round to integers
            ((9.5, 2.8e-17, c64(0.25, 0.5)), c64(547_559.815_297_212_6, 175_187.556_071_281_2)),
            // and to an integer, from -16 - 3.3e-16
            (
                (30.62, -14.12, c64(0.01, 0.01)),
                c64(4.284_203_927_958_377_7e51, -1.338_845_806_966_619_3e52),
            ),
            // U is a polynomial that is small at 0
            (
                (131.0, 51.5, c64(0.001, 0.001)),
                c64(4.479_107_248_562_85e21, -5.642_012_402_747_763e18),
            ),
            // U overflows or underflows
            (
                (-4.2, 1.3, c64(1e-135, 1e-135)),
                c64(7.304_431_158_584_483e105, -5.306_979_879_599_097e105),
            ),
            (
                (105.0, 0.0, c64(2500.0, 1.0)),
                c64(7.705_928_573_291_29e-189, -3.780_441_850_508_204_5e-189),
            ),
            // e^(-z/4) is subnormal
            (
                (185.0, 167.0, c64(2980.0, 100.0)),
                c64(5.068_812_996_384_551e-6, 1.386_551_914_017_412e-6),
            ),
        ],
    );
    // On the positive real axis, also at 0 and +∞, it is the real function.
    for (kappa, mu, x) in
        [(0.25, -0.5, 0.0), (0.3, 1.2, 0.0), (105.0, 0.0, 2500.0), (0.3, 1.2, f64::INFINITY)]
    {
        let real = whittaker_w(kappa, mu, x).map(Complex::from);
        assert_eq!(whittaker_w(kappa, mu, c64(x, 0.0)), real);
    }
    xsref::assert_nan(
        |(kappa, mu, z)| whittaker_w(kappa, mu, z).unwrap(),
        &[
            (0.3, 1.2, c64(f64::NAN, 1.0)),
            (0.3, 1.2, c64(f64::NEG_INFINITY, 0.0)),
            (0.3, 1.2, c64(0.0, f64::INFINITY)),
            (0.3, f64::NAN, c64(1.0, 1.0)),
            (f64::INFINITY, 1.2, c64(1.0, 1.0)),
        ],
    );
    // Arb gives 8.9e-432 - 4.9e-432i and 3.4e868 - 1.9e868i
    assert_eq!(whittaker_w(1.0, 0.5, c64(2000.0, 1.0)), Some(c64(0.0, 0.0)));
    let inf = f64::INFINITY;
    assert_eq!(whittaker_w(0.0, 0.3, c64(-4000.0, 1.0)), Some(c64(inf, -inf)));
    // e^(-z/2) z^κ (DLMF 13.19.3), with a phase of 0.3 π
    assert_eq!(whittaker_w(0.3, 1.2, c64(-1e40, 0.0)), Some(c64(inf, inf)));
    // Arb gives 2.2e7 + 1.5e7i, but the terms cancel
    assert_eq!(whittaker_w(1.9, 158.7, c64(-148.0, -205.0)), None);
    // |z| overflows
    assert_eq!(whittaker_w(1.0, 0.3, c64(1.3e308, 1.3e308)), None);
}
