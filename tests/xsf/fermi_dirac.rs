use crate::DENORM_MIN;

fn fermi_dirac_integral((j, x): (f64, f64)) -> f64 {
    xsf::fermi_dirac_integral(j, x)
}

#[test]
fn test_fermi_dirac_arb() {
    // Arb at the exact f64 inputs, in order -1/2, 1/2, 3/2.
    xsref::assert_cases(
        |x| [-0.5, 0.5, 1.5].map(|j| xsf::fermi_dirac_integral(j, x)),
        5e-16,
        &[
            (-50.0, [1.928_749_847_963_917_8e-22; 3]),
            (-2.001, [0.123_552_525_023_107, 0.129_174_904_254_507_34, 0.132_117_545_552_409_82]),
            (-2.0, [0.123_665_621_801_209_95, 0.129_298_513_320_075_58, 0.132_246_782_251_772_36]),
            (-1.999, [0.123_778_812_736_914_45, 0.129_422_235_529_495_6, 0.132_376_142_616_764_56]),
            (-0.25, [0.513_793_310_787_905_1, 0.625_478_102_300_752_4, 0.693_846_356_450_971_5]),
            (0.0, [0.604_898_643_421_630_4, 0.765_147_024_625_408, 0.867_199_889_012_184_1]),
            (1.5, [1.249_323_347_852_712_2, 2.144_860_877_583_114, 2.927_749_412_793_217_3]),
            (3.0, [1.853_485_088_601_517_7, 4.487_547_421_351_709, 7.788_610_770_295_969_5]),
            (5.0, [2.472_987_622_482_944, 8.844_208_895_242_954, 20.914_467_402_762_63]),
            (8.0, [3.169_124_756_495_931, 17.355_020_120_423_223, 59.693_209_004_975_02]),
            (12.0, [3.897_268_231_925_439_3, 31.540_203_287_044_243, 156.515_186_427_957_27]),
            (20.0, [5.041_018_507_535_329, 67.491_512_221_658_92, 546.563_010_065_760_2]),
            (32.0, [6.380_502_084_525_109_5, 136.336_496_434_611_6, 1_753.502_196_107_498]),
            (47.99, [7.815_427_393_142_895, 250.220_331_308_286_57, 4_813.513_432_167_799]),
            (48.0, [7.816_242_211_169_056, 250.298_489_656_379, 4_816.016_026_265_832]),
            (48.01, [7.817_056_944_139_468, 250.376_656_152_226_4, 4_818.519_401_988_085]),
            (1000.0, [35.682_467_649_159_37, 23_788.350_896_394_342, 9_515_387.314_795_313]),
            (
                1e100,
                [1.128_379_167_095_512_6e50, 7.522_527_780_636_750_5e149, 3.009_011_112_254_7e249],
            ),
        ],
    );
}

#[test]
fn test_fermi_dirac_limits() {
    let inf = f64::INFINITY;
    for j in [-0.5, 0.5, 1.5] {
        xsref::assert_nan(fermi_dirac_integral, &[(j, f64::NAN)]);
        xsref::assert_cases(
            fermi_dirac_integral,
            0.0,
            &[
                ((j, inf), inf),
                ((j, -inf), 0.0),
                // Correctly rounded subnormals and underflow.
                ((j, -1e300), 0.0),
                ((j, -745.5), 0.0),
                ((j, -745.0), DENORM_MIN),
                ((j, -740.0), 85.0 * DENORM_MIN),
            ],
        );
    }
    xsref::assert_cases(
        fermi_dirac_integral,
        5e-16,
        &[
            ((-0.5, 1e300), 1.128_379_167_095_512_7e150),
            ((0.5, 3.85e205), 1.797_028_208_949_088e308),
            ((1.5, 3.239e123), 1.796_599_033_098_731_8e308),
        ],
    );
    xsref::assert_cases(
        fermi_dirac_integral,
        0.0,
        &[((0.5, 3.851e205), inf), ((1.5, 3.240e123), inf)],
    );
}

#[test]
fn test_fermi_dirac_identities() {
    for x in [-800.0_f64, -740.0, -50.0, -2.0, -0.25, 0.0, 0.25, 4.0, 50.0, 800.0, f64::MAX] {
        let w = (-x.abs()).exp();
        let (softplus, logistic) = if x < 0.0 {
            (w.ln_1p(), w / (1.0 + w))
        } else {
            (x + w.ln_1p(), 1.0 / (1.0 + w))
        };
        let expected = [softplus, logistic, w / (1.0 + w).powi(2)];
        assert!(!expected.iter().any(|e| e.is_nan()), "{x}: {expected:?}");
        let actual = [0.0, -1.0, -2.0].map(|j| xsf::fermi_dirac_integral(j, x));
        xsref::assert_close(actual, expected, 5e-16, x);
    }
    // F_{-3} vanishes at zero and has derivative -1/8 there.
    let x = [-1e-12, 0.0, 1e-12];
    let actual = x.map(|x| xsf::fermi_dirac_integral(-3.0, x));
    xsref::assert_close_atol(actual, [1.25e-13, 0.0, -1.25e-13], 0.0, 2e-16, (-3.0, x));
}

#[test]
fn test_fermi_dirac_general_arb() {
    xsref::assert_cases(
        fermi_dirac_integral,
        8e-15,
        &[
            ((-4.25, -3.0), 0.030_086_626_689_609_135),
            ((-3.75, 0.125), -0.119_247_388_174_304_93),
            ((-1.25, 4.0), 0.586_888_130_062_985_9),
            ((-1.25, 4.001), 0.586_855_394_273_662_6),
            ((2.25, 12.0), 420.695_886_730_356),
            ((7.5, 31.0), 44_340_198.685_620_4),
            ((-4.25, 800.0), -2.107_277_378_808_489_5e-10),
            ((2.25, 800.0), 328_665_141.020_036_76),
        ],
    );
    // Although exp(-750) rounds to zero, the second term is representable.
    xsref::assert_cases(
        fermi_dirac_integral,
        5e-13,
        &[
            ((-1200.0, -750.0), -3.113_450_362_834_565_4e-291),
            ((-1200.0, 750.0), -3.113_450_362_834_565_4e-291),
        ],
    );
}

#[test]
fn test_fermi_dirac_general_limits() {
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    for j in [-4.25, -2.0, -1.0, -0.75, 0.0, 2.25] {
        xsref::assert_nan(fermi_dirac_integral, &[(j, nan)]);
        xsref::assert_cases(
            fermi_dirac_integral,
            0.0,
            &[((j, -inf), 0.0), ((j, -740.0), 85.0 * DENORM_MIN)],
        );
    }
    assert_eq!([-4.25, -2.0].map(|j| xsf::fermi_dirac_integral(j, inf)), [0.0; 2]);
    xsref::assert_cases(
        fermi_dirac_integral,
        0.0,
        &[
            ((-1.0, inf), 1.0),
            ((-0.75, inf), inf),
            ((0.0, inf), inf),
            ((2.25, inf), inf),
            ((1.0, f64::MAX), inf),
            ((510.0, 1023.0), inf),
            ((-400.25, 4.001), inf),
        ],
    );
    xsref::assert_nan(fermi_dirac_integral, &[(nan, 0.0), (-inf, 0.0), (inf, 0.0)]);
    let expected = 1.103_262_651_320_837_2 * f64::MAX.powf(0.25);
    assert!(expected.is_finite());
    xsref::assert_cases(
        fermi_dirac_integral,
        8e-16,
        &[((-0.75, f64::MAX), expected), ((1.0, 1.8e154), 1.62e308)],
    );
}
