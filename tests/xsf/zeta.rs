use num_complex::{Complex64, c64};

xsref::tests! {
    test_riemann_zeta_f64: "riemann_zeta", "d-d", |x| xsf::riemann_zeta(x[0]);
    test_riemann_zeta_c64: "riemann_zeta", "cd-cd", |x| xsf::riemann_zeta(c64(x[0], x[1]));
    test_zeta_f64: "zeta", "d_d-d", |x| xsf::zeta(x[0], x[1]);
    test_zetac_f64: "zetac", "d-d", |x| xsf::zetac(x[0]);
}

fn zeta((x, q): (f64, f64)) -> f64 {
    xsf::zeta(x, q)
}

#[test]
fn test_zeta_complex() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        |(z, q): (Complex64, f64)| {
            let w = xsf::zeta(z, q);
            [w.re, w.im]
        },
        1e-13,
        &[
            // Nonreal z and q on either side of 1.
            ((c64(2.0, 0.5), 0.5), [4.495_915_861_961_305, 0.946_461_633_045_898_8]),
            ((c64(3.0, -0.5), 2.0), [0.173_928_724_638_746_76, 0.091_730_267_113_479_45]),
            ((c64(0.5, 14.0), 0.25), [0.700_339_924_262_759_7, 1.812_266_324_162_393_5]),
            ((c64(2.0, 1.0), 3.5), [-0.075_267_951_009_243_47, -0.222_201_033_811_121_86]),
            ((c64(1.0, 1e-10), 0.75), [1.085_860_879_786_472_2, -1e10]),
            ((c64(0.5, 1000.0), 0.25), [-0.969_742_399_628_453_5, 1.056_029_817_381_381]),
            ((c64(-200.0, 2.0), 0.75), [-5.332_519_982_152_433e215, 3.992_921_272_470_524e215]),
            ((c64(-6.0, 1.0), 2.25), [-3.728_849_738_668_340_6, 0.844_326_811_856_521_3]),
            ((c64(-7.999, 1e-6), 0.125), [0.003_751_326_819_065_034, 4.729_302_662_345_236e-9]),
            ((c64(-8.0, 10.0), 0.5), [121.775_264_344_546_16, -2.533_094_646_940_585]),
            ((c64(0.0, 1e-9), 0.5), [7.570_729_068_782_611e-19, -3.465_735_902_799_726_6e-10]),
            ((c64(-1e-9, 1e-9), 0.5), [3.465_735_902_799_726_6e-10, -3.465_735_887_658_268_7e-10]),
            ((c64(-2.0, 1e-200), 0.75), [0.015_625, 1.664_366_214_325_113_4e-202]),
            ((c64(-10.0, 1.0), 2.25), [-9.107_399_129_810_345, 2.075_199_434_263_886_6]),
        ],
    );
    xsref::assert_nan(|q| xsf::zeta(c64(2.0, 0.5), q), &[-1.0, -0.0, 0.0, f64::INFINITY, f64::NAN]);
    xsref::assert_nan(
        |z| xsf::zeta(z, 0.5),
        &[c64(f64::NAN, 1.0), c64(1.0, f64::INFINITY), c64(0.5, 2e9)],
    );
}

#[test]
fn test_dirichlet_eta_reference() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        xsf::dirichlet_eta,
        2e-15,
        &[
            (-4.001, 0.000_247_586_253_658_482_9),
            (-2.5, -0.087_841_120_721_362_84),
            (-0.0125, 0.497_172_847_882_576_43),
            (0.5, 0.604_898_643_421_630_4),
            (1.0 - 1e-12, 0.693_147_180_559_785_4),
            (1.0 + 1e-12, 0.693_147_180_560_105_2),
            (2.25, 0.846_268_404_276_776_3),
            (20.5, 0.999_999_325_815_556_1),
        ],
    );
}

#[test]
fn test_dirichlet_eta_limits() {
    use std::f64::consts::LN_2;

    let inf = f64::INFINITY;
    xsref::assert_cases(
        xsf::dirichlet_eta,
        0.0,
        &[
            (1.0, LN_2),
            // Arb at the binary64 neighbors of 1.
            (1.0 - f64::EPSILON / 2.0, LN_2),
            (1.0 + f64::EPSILON, LN_2.next_up()),
            (-0.0, 0.5),
            (-2.0, 0.0),
            (-20.0, 0.0),
            (-1e300, 0.0),
            (-f64::MAX, 0.0),
        ],
    );
    xsref::assert_cases(xsf::dirichlet_eta, 5e-14, &[(-218.1, -3.017_054_774_159_440_7e307)]);
    xsref::assert_cases(
        xsf::dirichlet_eta,
        0.0,
        &[(-218.5, -inf), (-220.5, inf), (53.0, 1.0 - f64::EPSILON / 2.0), (54.0, 1.0), (inf, 1.0)],
    );
    xsref::assert_nan(xsf::dirichlet_eta, &[-inf, f64::NAN]);
}

#[test]
fn test_dirichlet_beta() {
    use std::f64::consts::FRAC_PI_4;

    use xsf::dirichlet_beta;

    // Arb at the exact binary64 inputs.
    const CATALAN: f64 = 0.915_965_594_177_219;
    xsref::assert_cases(
        dirichlet_beta,
        2e-15,
        &[
            ((-193.0_f64).next_down(), -2.743_441_268_032_299e307),
            (-187.2, 1.553_762_916_899_304_4e308),
            (-12.0, 1_351_382.5),
            (-2.5, -0.474_776_053_276_489_75),
            (-2.0, -0.5),
            (-1.001, -0.000_583_156_874_275_654_7),
            (0.5, 0.667_691_457_189_609_2),
            (1.001, 0.785_590_987_659_196_2),
            (2.0, CATALAN),
        ],
    );
    let inf = f64::INFINITY;
    xsref::assert_cases(
        dirichlet_beta,
        0.0,
        &[
            (-f64::MAX, inf),
            (-258.0, -inf),
            (-257.0, 0.0),
            (-190.0, -inf),
            (-187.3, inf),
            (-1.0, 0.0),
            (-5e-324, 0.5),
            (-0.0, 0.5),
            (0.0, 0.5),
            (5e-324, 0.5),
            (1.0, FRAC_PI_4),
            (23.4, 0.999_999_999_993_155_3),
            (34.0, 1.0_f64.next_down()),
            (35.0, 1.0),
            (inf, 1.0),
        ],
    );
    xsref::assert_nan(dirichlet_beta, &[-inf, f64::NAN]);
}

#[test]
fn test_real_zeta_near_trivial_zeros() {
    // Arb references at the exact binary64 inputs, with 2000 bits of precision.
    xsref::assert_cases(
        xsf::riemann_zeta,
        1e-14,
        &[(-2.001, 3.041_558_916_493_677_7e-5), (-3.999, 7.986_678_361_516_183e-6)],
    );

    xsref::assert_cases(xsf::zetac, 1e-14, &[(-23.99, 212.516_631_814_996_7)]);
}

#[test]
fn test_real_zeta_near_reflected_pole() {
    // Arb references at the exact binary64 inputs, with 300 bits of precision.
    xsref::assert_cases(
        xsf::riemann_zeta,
        1e-15,
        &[
            (-0.0105, -0.490_460_599_294_315_3),
            (-0.011, -0.490_011_743_135_171_04),
            (-0.0111, -0.489_922_030_178_253_6),
            (-0.013, -0.488_221_165_654_815_1),
        ],
    );

    xsref::assert_cases(
        xsf::zetac,
        1e-15,
        &[(-0.0105, -1.490_460_599_294_315_2), (-0.011, -1.490_011_743_135_171)],
    );
}

#[test]
fn test_real_zeta_reflection() {
    // Arb references at the exact binary64 inputs.
    xsref::assert_cases(
        xsf::riemann_zeta,
        1e-15,
        &[
            (-15.5, 0.496_271_219_912_057_6),
            (-17.25, -3.651_561_168_571_04),
            (-19.75, 24.014_725_934_183_332),
        ],
    );
}

#[test]
fn test_real_zetac_reflection() {
    // Arb reference at the exact binary64 input.
    xsref::assert_cases(xsf::zetac, 1e-15, &[(-15.5, -0.503_728_780_087_942_4)]);
}

/// `riemann_zeta(z)` as `[re, im]`, to check each part on its own
fn riemann_zeta_parts(z: Complex64) -> [f64; 2] {
    let w = xsf::riemann_zeta(z);
    [w.re, w.im]
}

#[test]
fn test_riemann_zeta_c64_extreme() {
    // (k + 1)^z overflows in the Borwein sum, and 1 / inf = 0 (C99 Annex G)
    xsref::assert_cases(
        xsf::riemann_zeta,
        0.0,
        &[(c64(1000.0, 0.5), c64(1.0, -3.170_083_028_960_87e-302))],
    );
    // the reflection factor overflows, and zeta(1 - z) is finite
    assert_eq!(xsf::riemann_zeta(c64(-1000.0, 0.5)).re, f64::INFINITY);
    // too many Euler-Maclaurin terms (undefined behavior in xsf)
    xsref::assert_nan(
        xsf::riemann_zeta,
        &[c64(3.0, 7.4e19), c64(3.0, 1e300), c64(3.0, f64::INFINITY)],
    );
}

#[test]
fn test_riemann_zeta_c64_moderate_imag() {
    // An eta denominator zero and heights where the Borwein sum is too short (Arb references).
    xsref::assert_cases(
        xsf::riemann_zeta,
        1e-13,
        &[
            (
                c64(1.0, 27.194_160_850_963_16),
                c64(1.901_727_442_929_379_8, 0.482_487_690_810_793_9),
            ),
            (c64(0.5, -40.0), c64(0.793_044_952_561_928_6, 1.041_274_614_651_065)),
            (c64(-0.5, 45.0), c64(7.121_401_947_237_887, 9.435_007_642_389_886)),
            (c64(3.0, 47.0), c64(1.045_054_169_248_156, -0.166_468_454_920_766_37)),
        ],
    );
    // |zeta| is small here, so the condition number |z zeta'(z) / zeta(z)| is ~1e4. At
    // 0.5113 + 205.399i and its reflection, zeta nearly equals the pole term
    // 51^(1 - z) / (z - 1) of the Euler-Maclaurin sum.
    xsref::assert_cases(
        xsf::riemann_zeta,
        1e-11,
        &[
            (c64(0.5, 48.0), c64(-0.006_058_168_095_158_761, -0.005_369_758_200_077_69)),
            (c64(0.5113, 205.399), c64(0.006_752_103_844_721_618, 0.032_611_663_255_744_515)),
            (c64(0.4887, 205.399), c64(-0.027_473_464_617_302_98, -0.021_101_266_906_732_72)),
        ],
    );
}

#[test]
fn test_riemann_zeta_c64_large_imag() {
    // Euler-Maclaurin would sum up to |Im z| / 4 terms here, with phase errors up to
    // eps |Im z| ln(n) n^-Re z for the terms n (reference values from Arb)
    xsref::assert_cases(
        xsf::riemann_zeta,
        1e-14,
        &[
            (c64(0.5, 10_000.0), c64(-0.339_373_802_638_834_43, -0.037_091_505_973_206_03)),
            (c64(0.5, 100_000.0), c64(1.073_032_014_857_753_2, 5.780_848_544_363_504)),
            (c64(0.5, 1_000_000.0), c64(0.076_089_069_738_227_1, 2.805_102_101_019_299)),
            (c64(0.5, 10_000_000.0), c64(11.458_040_610_577_093, -8.643_437_226_836_022)),
            (c64(0.5, 100_000_000.0), c64(-3.362_839_487_530_728, 1.407_234_559_646_448)),
            (c64(0.5, 440_000_000.0), c64(1.019_678_895_438_891_8, -0.712_298_566_683_240_8)),
            (c64(3.0, 440_000_000.0), c64(1.096_574_097_079_266_3, -0.010_149_190_178_362_171)),
            (c64(2.0, 1e9), c64(1.178_794_251_128_900_7, -0.344_010_179_260_803_7)),
            (c64(0.75, -628.5), c64(0.740_383_413_795_038, -0.382_837_596_823_132_84)),
            (c64(1.5, 700.0), c64(0.758_349_527_857_669_7, -0.409_880_732_288_318)),
            (c64(20.0, -2e6), c64(0.999_999_229_164_378_6, -5.610_598_763_844_825e-7)),
            (c64(29.0, 1e9), c64(1.000_000_001_652_524_3, -8.594_330_484_188_579e-10)),
            (
                c64(0.5, 964_381_495.922_987_8),
                c64(0.262_192_322_970_139_8, 0.185_758_082_473_349_63),
            ),
        ],
    );
    // the reflection factor has an absolute error of about eps |Im z| in its logarithm
    xsref::assert_cases(
        xsf::riemann_zeta,
        1e-6,
        &[
            (c64(0.0, 4.4e8), c64(2_569.325_154_350_007, -8_919.800_076_141_766)),
            (c64(-2.5, 4.4e8), c64(1.297_536_788_792_769e23, -3.443_437_763_919_748e23)),
        ],
    );
}

#[test]
fn test_riemann_zeta_c64_borwein_height() {
    // Reference from Arb at the exact binary64 input.
    xsref::assert_cases(
        xsf::riemann_zeta,
        5e-15,
        &[
            (
                c64(0.427_718_477_200_037_64, 21.783_747_851_715_468),
                c64(0.476_703_263_844_432_9, 0.689_814_874_460_312_3),
            ),
            (
                c64(0.427_718_477_200_037_64, -21.783_747_851_715_468),
                c64(0.476_703_263_844_432_9, -0.689_814_874_460_312_3),
            ),
        ],
    );
}

#[test]
fn test_riemann_zeta_c64_near_eta_factor_zeros() {
    // 1 - 2^(1 - z) vanishes at 1 + 2 pi i k / ln(2) (reference values from Arb)
    // each part separately, as the norm hides e.g. Re zeta(1 + 1e-307i)
    xsref::assert_cases(
        riemann_zeta_parts,
        2e-14,
        &[
            (c64(1.000_001, 1e-6), [500_000.577_215_737_7, -500_000.000_041_060_5]),
            (c64(1.5, 1e-100), [2.612_375_348_685_488, -3.932_239_737_431_101_5e-100]),
            (c64(1.0, 1e-307), [0.577_215_664_901_532_9, -1.000_000_000_000_000_1e307]),
            (c64(0.0, 1e-307), [-0.5, -9.189_385_332_046_727e-308]),
            (c64(1e-300, 1e-300), [-0.5, -9.189_385_332_046_728e-301]),
            (
                c64(-1.606_574_395_346_453_3e-16, 2.407_500_379_740_984e-254),
                [-0.499_999_999_999_999_83, -2.212_344_867_648_871_6e-254],
            ),
            (c64(1.0, 9.064_720_283_654_388), [1.346_579_542_836_317_2, 0.109_883_136_796_269_5]),
            (c64(0.0, -9.064_720_283_654_388), [1.598_734_526_808_69, -0.278_338_669_639_082_5]),
            (
                c64(1.000_000_000_000_000_2, 18.129_440_567_308_777),
                [1.824_744_877_856_936_2, -0.216_035_216_066_775_78],
            ),
        ],
    );
}

#[test]
fn test_riemann_zeta_c64_small() {
    // the reflection formula evaluates zeta(1 - z) next to its pole (reference values from Arb)
    xsref::assert_cases(
        riemann_zeta_parts,
        1e-15,
        &[
            (c64(1e-6, -2e-6), [-0.500_000_918_935_523_7, 1.837_881_079_120_255_7e-6]),
            (c64(1e-5, 1e-5), [-0.500_009_189_385_33, -9.189_585_969_693_889e-6]),
            (c64(-1e-3, 3e-3), [-0.499_073_062_089_067_7, -0.002_750_778_612_088_271]),
            (c64(0.1, -0.2), [-0.550_613_484_192_186_5, 0.219_207_672_013_450_7]),
            (c64(-0.3, 1e-20), [-0.293_813_068_129_721_24, -5.089_726_696_918_256_5e-21]),
        ],
    );
}

#[test]
fn test_zeta_large_q() {
    // asymptotic expansion for q > 1e8 (reference value from mpmath)
    let q = 1.1e8;
    xsref::assert_cases(zeta, 1e-15, &[((36.0, q), 1.016_688_811_413_570_4e-283)]);

    assert_eq!(xsf::zeta(f64::INFINITY, q), 0.0);
    assert_eq!(xsf::zeta(f64::INFINITY, f64::INFINITY), 0.0);
}

#[test]
fn test_zeta_near_underflow() {
    // Arb references at the exact binary64 inputs where intermediate terms underflow.
    xsref::assert_cases(
        zeta,
        1e-15,
        &[
            ((134.5, 184.6), 3.022_021_892_059_726_4e-305),
            ((135.0, 185.6), 1.073_808_402_583_695_2e-306),
            ((146.0, 126.2), 2.576_686_993_438_873e-307),
            ((39.0, 1e8), 2.631_579_447_368_453_5e-306),
            ((40.5, 1e8), 2.531_647e-318),
            ((140.0, 160.0), 4.565_660_608_705_37e-309),
            ((3.018, 1.5e160), crate::DENORM_MIN),
            ((41.5, 1e8), 0.0),
            ((1e308, 100.0), 0.0),
            ((4.0, 1.5e160), 0.0),
        ],
    );
}

#[test]
fn test_zeta_near_1_tiny_q() {
    // the tail sum ~ 1 / (x - 1) isn't negligible (reference values from mpmath)
    xsref::assert_cases(
        zeta,
        1e-15,
        &[
            ((1.0 + f64::EPSILON, 1e-15), 5.503_599_627_370_504e15),
            ((1.000_000_000_001, 1e-17), 1.000_009_999_150_220_6e17),
        ],
    );
}

#[test]
fn test_zeta_negative_q() {
    // reference values from mpmath, by summing the terms with q + k < 0 directly
    xsref::assert_cases(
        zeta,
        1e-15,
        &[
            ((4.0, -431.636_697_197_915_6), 63.992_140_081_094_475),
            ((2.0, -1e10 - 0.5), 9.869_604_400_989_358),
            ((31.0, -7.5), 1.593_135_539_215_446_3e-29),
            ((31.0, -0.500_000_000_000_000_1), 3.304_063_430_367_368e-5),
        ],
    );
    // all terms underflow
    assert_eq!(xsf::zeta(1e300, 1.5), 0.0);
    assert_eq!(xsf::zeta(f64::INFINITY, 1.5), 0.0);
    assert_eq!(xsf::zeta(f64::INFINITY, -0.5), f64::INFINITY);
}

#[test]
fn test_zetac_large_x() {
    // zetac(x) = 2^-x to double precision, which underflows to 0 for x >= 1075
    for x in [127.0, 130.0, 1000.0, 1074.0, 1076.0, 1e300] {
        assert_eq!(xsf::zetac(x), (-x).exp2());
    }
}

#[test]
fn test_riemann_zeta_c64_near_trivial_zeros() {
    // Arb references at the exact binary64 inputs.
    for (z, expected) in [
        (
            c64(-2.717_262_829_204_574, 9.885_530_946_569_492e-306),
            [0.009_159_890_119_903_463, 4.0 * crate::DENORM_MIN],
        ),
        (
            c64(-20.0, 1.256_611_723_457_800_3e-163),
            [crate::DENORM_MIN, 1.662_258_522_544_854_7e-161],
        ),
        (
            c64(-72.0, 9.855_224_236_864_663e-186),
            [crate::DENORM_MIN, 1.024_900_898_003_083_4e-139],
        ),
        (
            c64(-160.0 + 2.0_f64.powi(-45), 1e-250),
            [1.310_079_053_384_937_1e143, 4.609_430_888_007_619e-94],
        ),
        (
            c64(-172.0 - 2.0_f64.powi(-44), 3e-120),
            [-3.133_425_617_135_346e160, 1.653_714_192_389_832e54],
        ),
        (
            c64(-186.0 - 2.0_f64.powi(-45), 5e-36),
            [3.765_647_450_738_287_5e180, -6.624_597_053_107_517e158],
        ),
        (
            c64(-256.0 + 2.0_f64.powi(-44), 0.001),
            [7.372_322_093_322_062e296, 1.987_540_266_703_931_4e299],
        ),
        (c64(-172.0, 1e-200), [1.825_987_977_811_127_5e-226, 5.512_380_641_297_365e-27]),
        (c64(-290.0, crate::DENORM_MIN), [-9.515_509_501_704_867e-289, -5.023_729_031_028_661e34]),
    ] {
        let w = xsf::riemann_zeta(z);
        xsref::assert_close([w.re, w.im], expected, 3e-15, z);
        assert_eq!(xsf::riemann_zeta(z.conj()), w.conj());
    }
}

#[test]
fn test_riemann_zeta_c64_reflection_overflow() {
    let inf = f64::INFINITY;
    // Arb encloses both components beyond the finite binary64 range.
    for (z, expected) in [
        (c64(-294.866_054_613_497_45, -16.147_667_799_398_363), c64(inf, -inf)),
        (c64(-294.866_054_613_497_45, 13.992_648_136_816_397), c64(-inf, inf)),
        (c64(-318.15, 0.181_562_081_173_460_3), c64(-inf, -inf)),
        (c64(-277.75, 0.008_655_229_681_926_03), c64(-inf, inf)),
    ] {
        xsref::assert_close(xsf::riemann_zeta(z), expected, 0.0, z);
        xsref::assert_close(xsf::riemann_zeta(z.conj()), expected.conj(), 0.0, z.conj());
    }

    // These adjacent heights straddle ln(2)/pi.
    for (z, expected) in [
        (
            c64(-260.219_236_647_189_06, 0.220_635_600_152_651_57),
            [1.517_603_124_314_672_6e295, inf],
        ),
        (c64(-260.219_236_647_189_06, 0.220_635_600_152_651_6), [1.524_074_267_530_954e295, inf]),
    ] {
        let w = xsf::riemann_zeta(z);
        xsref::assert_close([w.re, w.im], expected, 3e-13, z);
        assert_eq!(xsf::riemann_zeta(z.conj()), w.conj());
    }
}
