use core::f64::consts::PI;

use num_complex::{Complex64, c64};

fn as_tuple<T: Clone>(x: &[T; 4]) -> (T, T, T, T) {
    (x[0].clone(), x[1].clone(), x[2].clone(), x[3].clone())
}

fn scaled_bi(z: Complex64) -> [Complex64; 2] {
    let [.., bi, bip] = xsf::airy_scaled(z);
    [bi, bip]
}

xsref::tests! {
    test_airy_f64: "airy", "d-d_d_d_d", |x| as_tuple(&xsf::airy(x[0]));
}

#[test]
fn test_airy_f64_large() {
    // Arb: airyai(x), airyai(x, 1), airybi(x), airybi(x, 1)
    #[rustfmt::skip]
    let cases = [
        (20.0, [1.691_672_868_670_540_4e-27, -7.586_391_625_748_354e-27, 2.103_765_049_651_104e25, 9.381_839_336_133_965e25]),
        (50.0, [4.584_941_724_074_828_5e-104, -3.244_331_819_828_799e-103, 4.909_099_699_444_219_5e101, 3.468_798_779_545_976_5e102]),
        (100.0, [2.634_482_152_088_184_6e-291, -2.635_140_361_604_409_7e-290, 6.041_223_996_670_201e288, 6.039_712_745_310_603e289]),
    ];
    xsref::assert_cases(xsf::airy, 1e-15, &cases);
}

#[test]
fn test_airy_f64_overflow() {
    // mpmath: airyai(x), airyai(x, 1), airybi(x), airybi(x, 1)
    xsref::assert_cases(
        xsf::airy,
        1e-13,
        &[
            (
                103.5,
                [
                    1.214_559_328_776_030_7e-306,
                    -1.235_924_520_706_669e-305,
                    1.288_045_734_902_866_3e304,
                    1.310_081_374_026_67e305,
                ],
            ),
            (
                104.0,
                [
                    7.448_752_158_292_226e-309,
                    -7.598_056_033_156_867e-308,
                    2.095_173_527_033_602e306,
                    2.136_162_195_043_275_3e307,
                ],
            ),
        ],
    );
    let inf = f64::INFINITY;
    let [ai, aip, bi, _] = xsf::airy(106.5);
    xsref::assert_close([ai, aip], [5.3808e-320, -5.5542e-319], 1e-4, 106.5);
    assert_eq!(bi, inf);
    assert_eq!(xsf::airy(107.7), [0.0, 0.0, inf, inf]);
    let [_, _, bi, bip] = xsf::airy(104.4);
    xsref::assert_close(bi, 1.241_898_624_243_905_2e308, 1e-13, 104.4);
    assert_eq!(bip, inf);
    assert_eq!(xsf::airy(1e9), [0.0, 0.0, inf, inf]);
}

#[test]
fn test_airy_f64_ai_below_asymptotic() {
    // Arb: airyai(x) and airyai(x, 1), where their Maclaurin series cancel
    xsref::assert_cases(
        |x| {
            let [ai, aip, _, _] = xsf::airy(x);
            [ai, aip]
        },
        1e-15,
        &[
            (0.75, [0.179_336_305_478_645_23, -0.193_175_208_104_376_46]),
            (1.0, [0.135_292_416_312_881_42, -0.159_147_441_296_793_2]),
            (1.5, [0.071_749_497_008_105_41, -0.097_382_012_842_301_32]),
            (2.0, [0.034_924_130_423_274_38, -0.053_090_384_433_653_63]),
        ],
    );
}

#[test]
fn test_airy_f64_large_negative() {
    // mpmath: airyai(x), airyai(x, 1), airybi(x), airybi(x, 1)
    xsref::assert_cases(
        xsf::airy,
        1e-14,
        &[
            (
                -1e5,
                [
                    -0.013_152_978_737_498_165,
                    -9.130_078_851_932_488,
                    0.028_871_844_285_058_44,
                    -4.159_337_010_446_404,
                ],
            ),
            (
                -1e7,
                [
                    0.005_418_514_944_210_602,
                    -26.701_707_811_976_564,
                    0.008_443_821_410_258_535,
                    17.134_848_759_576_796,
                ],
            ),
        ],
    );
}

#[test]
fn test_airy_f64_negative_phase() {
    let [ai, aip, bi, bip]: [f64; 4] = [
        0.055_971_895_773_019_92,
        2.633_071_019_524_128_7,
        -0.083_264_574_117_080_63,
        1.769_965_940_135_989,
    ];
    let [out_ai, out_aip, out_bi, out_bip] = xsf::airy(-1e3);
    // The error is measured relative to the amplitude, as the outputs have zeros.
    let error = ((out_ai - ai).abs() + (out_bi - bi).abs()) / ai.hypot(bi)
        + ((out_aip - aip).abs() + (out_bip - bip).abs()) / aip.hypot(bip);
    xsref::assert_close_atol(error, 0.0, 0.0, 2e-15, -1e3);
}

#[test]
fn test_airy_extreme_negative_axis() {
    // Arb at 4352 bits on exact binary64 inputs.
    #[rustfmt::skip]
    let cases = [
        (-1e10, [1.736_206_448_152_818_5e-4, -177.565_614_169_293_27, 1.775_656_141_692_932_8e-3, 17.362_064_481_528_23]),
        (-1e12, [-4.292_183_607_069_769_6e-4, 366.171_387_489_254_9, -3.661_713_874_892_549e-4, -429.218_360_706_976_97]),
        (-3.16e15, [2.009_442_356_862_370_2e-5, -4_076.453_062_303_69, 7.251_684_564_040_645e-5, 1_129.585_460_704_333_2]),
        (-1.000_000_000_000_000_2e16, [-2.750_229_563_389_572_3e-5, -4_926.177_622_359_66, 4.926_177_622_359_659e-5, -2_750.229_563_389_573]),
        // Unlike in xsf, x = -1e24 has a finite result (mpmath at 180 digits on the f64 input).
        (-1e24, [3.134_496_752_621_85e-7, -469_104.665_572_430_07, 4.691_046_655_724_301e-7, 313_449.675_262_185]),
        (-2.998_076_996_061_15e154, [1.179_647_052_026_267e-39, -1.157_366_037_740_353_6e38, 6.684_198_567_844_994e-40, 2.042_553_674_427_869_4e38]),
        (-8.988_465_674_311_05e307, [-6.163_732_107_790_329e-79, -5.462_296_629_991_122_6e76, 5.761_459_305_057_033e-78, -5.843_681_494_200_523e75]),
    ];
    for (x, expected) in cases {
        let real = xsf::airy(x);
        xsref::assert_close(real, expected, 1e-15, x);
        for y in [0.0, -0.0] {
            let complex = xsf::airy(c64(x, y));
            assert_eq!(complex.map(|z| z.re), real);
            assert_eq!(complex.map(|z| z.im.to_bits()), [0; 4]);
        }
        assert_eq!(xsf::airy_scaled(x)[2..], real[2..]);
    }
}

#[test]
fn test_airy_c64_ai_below_k_switch() {
    // Arb at 400 bits, with the argument components rounded to f64 first.
    for (z, expected, scaled) in [
        (
            c64(2.0755, 0.0),
            [c64(0.031_109_818_257_465_886, 0.0), c64(-0.048_017_440_670_802_276, 0.0)],
            [c64(0.228_358_347_708_089_24, 0.0), c64(-0.352_466_971_102_415_04, 0.0)],
        ),
        (
            c64(1.9, 0.5),
            [
                c64(0.031_025_491_865_317_566, -0.028_648_763_750_968_69),
                c64(-0.050_928_709_336_331, 0.037_965_137_814_928_517),
            ],
            [
                c64(0.231_011_504_488_692_45, -0.012_585_201_421_497_867),
                c64(-0.347_561_393_801_165_85, -0.017_594_325_094_177_68),
            ],
        ),
        (
            c64(2.077_525_678_061_195, 0.103_129_859_490_835_27),
            [
                c64(0.030_670_233_197_678_68, -0.004_926_034_928_098_994),
                c64(-0.047_522_413_065_059_04, 0.006_637_639_719_485_435_5),
            ],
            [
                c64(0.228_249_286_112_001_4, -0.002_417_259_420_647_806),
                c64(-0.352_580_949_565_146_6, -0.003_485_971_030_493_098),
            ],
        ),
    ] {
        let [ai, aip, ..] = xsf::airy(z);
        xsref::assert_close([ai, aip], expected, 2e-15, z);
        let [ai, aip, ..] = xsf::airy_scaled(z);
        xsref::assert_close([ai, aip], scaled, 2e-15, z);
    }

    for y in [0.0, -0.0] {
        for eval in [xsf::airy::<Complex64>, xsf::airy_scaled::<Complex64>] {
            let [ai, aip, ..] = eval(c64(2.0755, y));
            assert_eq!(ai.im.to_bits(), 0.0_f64.to_bits());
            assert_eq!(aip.im.to_bits(), (-0.0_f64).to_bits());
        }
    }
}

#[test]
fn test_airy_c64_ai_derivative_miller_normalization() {
    // Arb at the exact binary64 inputs.
    let z = c64(-5.0, -8.571_428_571_428_571);
    let expected = c64(-440_299_386.959_401_5, 345_014_529.989_272_06);
    xsref::assert_cases(
        |z| xsf::airy(z)[1],
        4.0 * f64::EPSILON,
        &[(z, expected), (z.conj(), expected.conj())],
    );
}

#[test]
fn test_airy_c64_near_overflow() {
    // Arb: airyai(z), airyai(z, 1), airybi(z), and airybi(z, 1) for z = -51.8 + 89.7j
    let expected = [
        c64(1.360_456_903_014_940_5e304, -6.086_330_281_445_445e303),
        c64(-1.228_420_803_265_360_1e305, -8.892_381_505_257_792e304),
        c64(6.086_330_281_445_445e303, 1.360_456_903_014_940_5e304),
        c64(8.892_381_505_257_792e304, -1.228_420_803_265_360_1e305),
    ];
    xsref::assert_cases(xsf::airy, 2e-15, &[(c64(-51.8, 89.7), expected)]);
    // Arb: the same for z = -52.2 + 90.2j, where AMOS takes Ai' and Bi' to overflow
    let expected = [
        c64(7.975_579_981_739_534e306, 5.040_682_424_706_254e306),
        c64(3.902_755_411_123_642_5e306, -9.621_591_853_813_287e307),
        c64(-5.040_682_424_706_254e306, 7.975_579_981_739_534e306),
        c64(9.621_591_853_813_287e307, 3.902_755_411_123_642_5e306),
    ];
    xsref::assert_cases(xsf::airy, 2e-15, &[(c64(-52.2, 90.2), expected)]);
    // Arb: airyai(z, 1) and airybi(z, 1) for z = -52 + 90.5j, which overflow in one part
    let z = c64(-52.0, 90.5);
    let [_, aip, _, bip] = xsf::airy(z);
    let expected = [
        c64(5.883_384_696_044_813e307, f64::INFINITY),
        c64(f64::NEG_INFINITY, 5.883_384_696_044_813e307),
    ];
    xsref::assert_close([aip, bip], expected, 2e-15, z);
    // Arb: all four overflow in both parts at z = 132j
    let inf = f64::INFINITY;
    let expected = [c64(inf, inf), c64(inf, -inf), c64(-inf, inf), c64(inf, inf)];
    assert_eq!(xsf::airy(c64(0.0, 132.0)), expected);
    // Arb: airyai(z) and airyai(z, 1) for z = 101.5 exp(2 pi i / 3)
    let z = Complex64::from_polar(101.5, 2.0 * PI / 3.0);
    let [ai, aip, _, _] = xsf::airy(z);
    let expected = [
        c64(9.011_428_166_917_66e294, -5.202_750_477_955_84e294),
        c64(-9.076_541_392_795_495e295, -5.240_343_616_438_283e295),
    ];
    xsref::assert_close([ai, aip], expected, 1e-12, z);
}

#[test]
fn test_airy_c64_small_imaginary_axis() {
    for (y, expected) in [
        (
            1e-30,
            [
                -2.588_194_037_928_068e-31,
                8.627_313_459_760_229e-92,
                4.482_883_573_538_264e-31,
                -1.494_294_524_512_755e-91,
            ],
        ),
        (
            6.055_454_452_393_339e-6,
            [
                -1.567_269_111_076_08e-6,
                1.915_648_408_746_499_6e-17,
                2.714_589_729_471_567e-6,
                -3.318_000_373_354_031e-17,
            ],
        ),
        (
            6.055_454_452_393_35e-6,
            [
                -1.567_269_111_076_082_7e-6,
                1.915_648_408_746_51e-17,
                2.714_589_729_471_571_8e-6,
                -3.318_000_373_354_049e-17,
            ],
        ),
    ] {
        let values = xsf::airy(c64(0.0, y));
        xsref::assert_close(values.map(|w| w.im), expected, 2e-15, y);
        assert_eq!(xsf::airy(c64(0.0, -y)), values.map(|w| w.conj()));
    }
    let y = 1e-323;
    for s in [1.0, -1.0] {
        let expected = [-5e-324 * s, 0.0 * s, 5e-324 * s, -0.0 * s];
        let values = xsf::airy(c64(0.0, s * y));
        assert_eq!(values.map(|w| w.im.to_bits()), expected.map(f64::to_bits));
    }
    for (y, expected) in
        [(3.059_330_251_601_702_6e-108, 0.0_f64), (3.059_330_251_601_703e-108, 5e-324)]
    {
        for s in [1.0, -1.0] {
            let aip = xsf::airy(c64(0.0, s * y))[1];
            assert_eq!(aip.im.to_bits(), (s * expected).to_bits());
        }
    }
}

#[test]
fn test_airy_c64_small_part() {
    xsref::assert_cases(
        |z| xsf::airy(z).map(|w| w.im),
        2e-15,
        &[
            (
                c64(-2.0, 1e-20),
                [
                    6.182_590_207_416_91e-21,
                    -4.548_148_564_033_711e-21,
                    2.787_951_669_211_695e-21,
                    8.246_051_759_127_969e-21,
                ],
            ),
            (
                c64(11.0, 1e-20),
                [
                    -1.411_144_124_662_851_7e-31,
                    4.648_903_451_456_395e-31,
                    3.740_016_819_692_697_5e-10,
                    1.249_136_078_347_352_3e-9,
                ],
            ),
            (
                c64(3e-8, 2e-8),
                [
                    -5.176_388_075_856_133e-9,
                    2.130_168_283_641_261_4e-16,
                    8.965_767_147_076_532e-9,
                    3.689_559_833_413_552_3e-16,
                ],
            ),
        ],
    );
    xsref::assert_cases(
        |z| xsf::airy_scaled(z).map(|w| w.im),
        3e-14,
        &[
            (
                c64(3e-8, 2e-8),
                [
                    -5.175_137_084_938_977e-9,
                    -9.117_733_198_874_228e-13,
                    8.965_767_147_050_522e-9,
                    3.689_559_833_402_849e-16,
                ],
            ),
            (
                c64(-2.0, 1e-20),
                [
                    -0.216_230_713_915_357_7,
                    -0.587_872_570_816_026_2,
                    2.787_951_669_211_695e-21,
                    8.246_051_759_127_969e-21,
                ],
            ),
            (
                c64(11.0, 1e-20),
                [
                    -3.452_766_257_009_443_6e-23,
                    -1.145_153_016_330_014_5e-22,
                    1.023_293_052_038_967_8e-20,
                    3.417_717_971_998_523_6e-20,
                ],
            ),
        ],
    );
}

#[test]
fn test_airy_c64_large_re() {
    // Arb: acb(z).airy()
    let cases = [
        (
            c64(100.0, 0.0),
            [
                c64(2.634_482_152_088_184_6e-291, 0.0),
                c64(-2.635_140_361_604_409_7e-290, 0.0),
                c64(6.041_223_996_670_201e288, 0.0),
                c64(6.039_712_745_310_603e289, 0.0),
            ],
        ),
        (
            c64(50.0, -10.0),
            [
                c64(-2.947_625_110_756_879e-103, 1.523_716_010_365_468e-102),
                c64(1.025_318_671_408_916_6e-102, -1.104_194_741_809_931_5e-101),
                c64(-1.324_972_145_947_649_7e99, -1.430_009_952_035_945_3e100),
                c64(-1.948_467_003_455_968e100, -1.006_139_393_537_108_6e101),
            ],
        ),
        (
            c64(103.5, 0.5),
            [
                c64(4.482_483_837_040_778e-307, 1.136_862_260_721_522_6e-306),
                c64(-4.533_424_502_327_162e-306, -1.157_965_043_710_214e-305),
                c64(4.666_864_451_708_122_5e303, -1.192_055_426_868_804e304),
                c64(4.776_025_158_307_266e304, -1.211_305_065_370_481_7e305),
            ],
        ),
    ];
    xsref::assert_cases(xsf::airy, 1e-15, &cases);
}

#[test]
fn test_airy_c64_large_z() {
    // Arb: acb(z).airy()
    let cases = [
        (
            c64(-1e9, 0.01),
            [
                c64(-1.515_916_240_230_536_9e134, -3.086_303_900_140_106_4e134),
                c64(-9.759_749_875_879_668e138, 4.793_748_061_216_190_5e138),
                c64(3.086_303_900_140_106_4e134, -1.515_916_240_230_536_9e134),
                c64(-4.793_748_061_216_190_5e138, -9.759_749_875_879_668e138),
            ],
        ),
        (
            c64(1e7, 17_320_508.0),
            [
                c64(1.259_773_185_145_092_2e-76, 4.169_392_458_623_526e-77),
                c64(-3.946_776_067_567_571e-73, -4.431_737_222_813_579e-73),
                c64(1.783_635_530_916_716_3e71, -2.002_800_219_474_48e71),
                c64(1.138_638_812_082_685_2e75, -3.768_481_606_157_012_3e74),
            ],
        ),
    ];
    xsref::assert_cases(xsf::airy, 2e-15, &cases);
}

#[test]
fn test_airye_c64_large_z() {
    // Arb: acb(z).airy() scaled by e^zeta for Ai and Ai', e^-|Re zeta| for Bi and Bi'
    let cases = [
        (
            c64(1e10, 0.0),
            [
                c64(0.000_892_062_058_076_385_5, 0.0),
                c64(-89.206_205_807_638_57, 0.0),
                c64(0.001_784_124_116_152_771_2, 0.0),
                c64(178.412_411_615_277_08, 0.0),
            ],
        ),
        (
            c64(1e12, 0.0),
            [
                c64(0.000_282_094_791_773_878_16, 0.0),
                c64(-282.094_791_773_878_17, 0.0),
                c64(0.000_564_189_583_547_756_3, 0.0),
                c64(564.189_583_547_756_3, 0.0),
            ],
        ),
        (
            c64(1e9, 1e9),
            [
                c64(0.001_426_724_955_903_394, -0.000_283_793_238_578_379_6),
                c64(-53.653_462_821_538_63, -10.672_337_307_948_572),
                c64(0.002_662_229_475_706_160_6, -0.001_173_398_920_624_488_3),
                c64(109.381_640_521_432_9, -2.455_227_538_826_666_7),
            ],
        ),
        (
            c64(-5e9, 1e-6),
            [
                c64(0.000_544_321_472_578_650_8, 0.000_147_522_492_688_886_54),
                c64(-116.516_070_144_626_28, -67.595_314_208_259_65),
                c64(-0.001_904_607_400_333_194_8, -3.866_356_900_488_848e-5),
                c64(-38.727_986_817_026_08, 9.507_196_952_673_727),
            ],
        ),
    ];
    xsref::assert_cases(xsf::airy_scaled, 2e-15, &cases);
}

#[test]
fn test_airy_c64_large_phase() {
    // Arb: acb(z).airy() and the scaled ones (e^zeta for Ai and Ai', e^-|Re zeta| for Bi and Bi'),
    // for |ph z| > pi/3, and their conjugates
    let cases = [
        (
            c64(-95.8, 14.4),
            [
                c64(-1.641_283_069_088_02e60, -2.984_218_827_895_379_3e59),
                c64(-1.729_171_707_827_661_6e60, 1.632_703_823_389_417_4e61),
                c64(2.984_218_827_895_379_3e59, -1.641_283_069_088_02e60),
                c64(-1.632_703_823_389_417_4e61, -1.729_171_707_827_661_6e60),
            ],
            [
                c64(0.065_902_575_103_500_7, -0.061_174_096_705_638_61),
                c64(-0.648_587_509_119_586_3, -0.602_103_131_196_073_6),
                c64(0.016_085_546_432_400_23, -0.088_468_495_573_251_79),
                c64(-0.880_060_567_810_631_9, -0.093_205_871_955_009_94),
            ],
        ),
        (
            c64(30.0, 80.0),
            [
                c64(-2.390_496_929_241_727_3e54, -8.108_129_472_483_718e54),
                c64(-2.450_298_168_293_716_2e55, 7.418_817_286_333_621e55),
                c64(8.108_129_472_483_718e54, -2.390_496_929_241_727_3e54),
                c64(-7.418_817_286_333_621e55, -2.450_298_168_293_716_2e55),
            ],
            [
                c64(0.088_564_846_161_249_72, -0.027_675_892_243_092_602),
                c64(-0.818_588_242_770_607_3, -0.255_757_090_837_983_37),
                c64(0.089_000_875_527_667_57, -0.026_239_876_949_515_72),
                c64(-0.814_344_709_349_130_4, -0.268_962_999_446_502_54),
            ],
        ),
        (
            c64(-600.0, 0.5),
            [
                c64(-1_357.798_706_186_429_9, 11_803.262_113_559_258),
                c64(289_133.008_231_432_06, 33_143.593_967_670_23),
                c64(-11_803.262_114_102_576, -1_357.798_706_124_158_1),
                c64(-33_143.593_969_201_34, 289_133.008_218_124_2),
            ],
            [
                c64(0.040_311_560_072_121_576, -0.040_295_338_283_865_154),
                c64(-0.987_424_882_168_184, -0.987_033_128_763_382_6),
                c64(-0.056_624_255_356_529_88, -0.006_513_821_341_515_287),
                c64(-0.159_001_071_924_250_14, 1.387_069_195_877_931_8),
            ],
        ),
    ];
    for (z, expected, scaled) in cases {
        for (z, expected, scaled) in [
            (z, expected, scaled),
            (z.conj(), expected.map(|w| w.conj()), scaled.map(|w| w.conj())),
        ] {
            xsref::assert_close(xsf::airy(z), expected, 2e-15, z);
            xsref::assert_close(xsf::airy_scaled(z), scaled, 2e-15, z);
        }
    }
}

#[test]
fn test_airye_c64_large_zeta() {
    // Arb: Ai e^zeta and Ai' e^zeta at |zeta| = 5.7e8, whose rounding error squared is 145 eps
    let z = c64(-9e5, 1e5);
    let [ai, aip, ..] = xsf::airy_scaled(z);
    let expected = [
        c64(0.006_642_650_257_930_512, -0.006_284_926_565_899_082_5),
        c64(-6.321_131_862_627_363, -5.980_722_758_411_47),
    ];
    xsref::assert_close([ai, aip], expected, 2e-15, z);
}

#[test]
#[expect(
    clippy::excessive_precision,
    reason = "Arb references at 18 significant digits"
)]
fn test_airye_c64_large_negative_axis() {
    // Arb on exact binary64 inputs, with Ai and Ai' scaled by exp(-i 2/3 |x|^(3/2)).
    for (x, expected) in [
        (
            -1e6,
            [
                c64(0.001_728_028_758_390_723_91, 0.001_347_420_498_483_933_48),
                c64(-13.963_083_109_466_858_1, -10.887_633_850_059_089_7),
                c64(-0.017_706_164_485_687_762_7, 0.0),
                c64(-2.191_261_145_769_598_54, 0.0),
            ],
        ),
        (
            -13_197_286_479.765_16,
            [
                c64(8.955_803_638_953_034_02e-5, 7.762_447_736_623_366_88e-5),
                c64(-144.134_435_157_014_912, -124.928_601_056_828_646),
                c64(0.001_660_352_539_069_527_20, 0.0),
                c64(13.615_129_210_195_283_8, 0.0),
            ],
        ),
        (
            -2.0_f64.powi(34),
            [
                c64(0.001_194_150_424_282_326_16, -0.000_990_787_063_303_128_596),
                c64(-14.568_091_426_957_927_5, 12.087_151_023_307_437_3),
                c64(0.000_144_421_135_125_455_742, 0.0),
                c64(203.379_411_185_590_179, 0.0),
            ],
        ),
        (
            -2.0_f64.powi(36),
            [
                c64(3.484_957_456_866_045_59e-5, 3.197_847_445_603_924_43e-5),
                c64(-212.641_412_773_337_484, -195.122_840_689_806_603),
                c64(0.001_100_917_225_212_939_91, 0.0),
                c64(12.398_928_125_571_207_8, 0.0),
            ],
        ),
        (
            f64::MIN,
            [
                c64(-3.418_811_836_086_801_51e-79, -3.016_034_973_026_107_41e-78),
                c64(-5.755_942_504_457_463_68e+75, -5.077_823_737_746_773_38e+76),
                c64(-3.811_467_721_293_257_37e-78, 0.0),
                c64(4.069_738_997_622_663_96e+76, 0.0),
            ],
        ),
    ] {
        for im in [0.0, -0.0] {
            let z = c64(x, im);
            let actual = xsf::airy_scaled(z);
            xsref::assert_close(actual, expected, 6e-15, z);
            assert_eq!([actual[2].im.to_bits(), actual[3].im.to_bits()], [0; 2]);
        }
    }
}

#[test]
fn test_airye_c64_continuation_phase() {
    // scipy/xsf#516; Arb: Ai e^zeta and Ai' e^zeta at zeta = -2.1e7 i
    let z = c64(-1e5, 0.0);
    let [ai, aip, ..] = xsf::airy_scaled(z);
    let expected = [
        c64(-0.004_607_923_491_538_154, -0.012_319_411_137_112_426),
        c64(-3.198_568_602_675_145_6, -8.551_461_789_453_638),
    ];
    xsref::assert_close([ai, aip], expected, 2e-15, z);
}

#[test]
fn test_airy_c64_negative_real() {
    // Arb: acb(z).airy(); Bi and Bi' are not scaled, as Re zeta = 0
    let expected = [
        c64(0.100_809_025_019_288_57, 0.0),
        c64(-1.143_627_547_203_056_6, 0.0),
        c64(0.043_226_419_093_977_925, 0.0),
        c64(2.667_171_540_341_03, 0.0),
    ];
    let z = c64(-700.0, 0.0);
    xsref::assert_close(xsf::airy(z), expected, 2e-15, z);
    xsref::assert_close(scaled_bi(z), [expected[2], expected[3]], 2e-15, z);
}

#[test]
fn test_airy_c64_stokes_line() {
    // Arb: acb(z).airy(), and Bi e^-|Re zeta|; at ph z = pi/3, where the e^-zeta part of Bi is as
    // large as its e^zeta part, and its conjugate
    let z = c64(50.000_000_000_000_014, 86.602_540_378_443_86);
    let expected = [
        c64(0.054_699_249_999_691_67, -0.070_467_992_455_229_96),
        c64(-0.825_965_298_485_187_2, 0.336_981_030_968_697_7),
        c64(0.235_677_865_045_882_34, 0.122_054_143_239_856_78),
        c64(0.756_651_800_328_036_9, 0.583_668_266_825_105_8),
    ];
    let scaled = [
        c64(0.235_677_865_045_850_56, 0.122_054_143_239_840_32),
        c64(0.756_651_800_327_934_9, 0.583_668_266_825_027),
    ];
    for (z, expected, scaled) in
        [(z, expected, scaled), (z.conj(), expected.map(|w| w.conj()), scaled.map(|w| w.conj()))]
    {
        xsref::assert_close(xsf::airy(z), expected, 1e-15, z);
        xsref::assert_close(scaled_bi(z), scaled, 1e-15, z);
    }
}

#[test]
fn test_airy_c64_near_real_axis() {
    // Arb: Im Bi and Im Bi' (also scaled) by component, as their size follows Im z
    for sign in [1.0, -1.0] {
        let z = c64(1.5, sign * 1e-20);
        let [.., bi, bip] = xsf::airy(z);
        let [.., ebi, ebip] = xsf::airy_scaled(z);
        let actual = [bi.im, bip.im, ebi.im, ebip.im];
        let expected = [
            1.886_212_254_848_165_5e-20,
            2.818_412_255_621_842_4e-20,
            5.542_307_563_918_05e-21,
            8.281_415_584_286_761e-21,
        ];
        xsref::assert_close(actual, expected.map(|w| sign * w), 2e-15, z);
    }
}

#[test]
fn test_airy_c64_scaled_zeta_re_below_zero() {
    // Arb: Bi e^-|Re zeta| and Bi' e^-|Re zeta|, at ph z just above pi/3, where Re zeta = -5.5e-15
    // but its rounded value is 0
    let expected = [
        c64(0.054_250_139_932_712_535, 0.139_399_474_750_160_3),
        c64(-1.733_613_607_948_874_9, 1.348_329_937_932_414_5),
    ];
    xsref::assert_cases(
        scaled_bi,
        1e-15,
        &[
            (c64(30.0, 51.961_524_227_066_32), expected),
            (c64(30.0, -51.961_524_227_066_32), expected.map(|w| w.conj())),
        ],
    );
}

#[test]
fn test_airy_c64_scaled_zeta_re_above_zero() {
    // Arb: Bi e^-|Re zeta| and Bi' e^-|Re zeta|, at ph z just below pi/3, where Re zeta = 9.7e-14
    // but its rounded value is below 0
    let expected = [
        c64(-0.005_327_918_203_229_043, 0.070_112_237_908_936_32),
        c64(-3.082_427_605_065_668_3, 2.005_886_794_538_590_8),
    ];
    xsref::assert_cases(
        scaled_bi,
        1e-15,
        &[
            (c64(186.5, 323.027_475_611_595_6), expected),
            (c64(186.5, -323.027_475_611_595_6), expected.map(|w| w.conj())),
        ],
    );
}

#[test]
fn test_airy_c64_subnormal() {
    // Arb: acb(z).airy(); Ai'(z) = (3 + 3i) 2^-1074, with e^-zeta below it
    let z = c64(500_000.645_361_992_06, 866_025.031_184_198_1);
    let aip = xsf::airy(z)[1];
    xsref::assert_close(aip, c64(1.5e-323, 1.5e-323), 0.0, z);
}

#[test]
fn test_airy_c64_signed_zero_im() {
    // the same bits for real `z` with +0 and -0 as imaginary part, as AMOS
    for x in [2.5, 100.0] {
        let bits = |im: f64| xsf::airy(c64(x, im)).map(|w| (w.re.to_bits(), w.im.to_bits()));
        assert_eq!(bits(0.0), bits(-0.0));
    }
}

#[test]
fn test_airy_c64_positive_axis_underflow_and_overflow() {
    let expected =
        [c64(0.0, 0.0), c64(-0.0, -0.0), c64(f64::INFINITY, 0.0), c64(f64::INFINITY, 0.0)];
    for x in [108.0, 2.998_076_996_061_15e154, 8.988_465_674_311_05e307, f64::MAX] {
        for y in [0.0, -0.0] {
            let actual = xsf::airy(c64(x, y));
            for (a, e) in actual.into_iter().zip(expected) {
                assert_eq!((a.re.to_bits(), a.im.to_bits()), (e.re.to_bits(), e.im.to_bits()));
            }
        }
    }
}

#[test]
fn test_airy_c64_positive_axis_bi_overflow_transition() {
    for (x, expected) in [
        (104.2, [1.611_489_275_957_690_5e307, 1.644_595_627_865_468_7e308]),
        (104.4, [1.241_898_624_243_905e308, f64::INFINITY]),
    ] {
        for y in [0.0, -0.0] {
            let [_, _, actual_bi, actual_bip] = xsf::airy(c64(x, y));
            xsref::assert_close([actual_bi.re, actual_bip.re], expected, 2e-15, (x, y));
            assert_eq!(actual_bi.im.to_bits(), 0.0_f64.to_bits());
            assert_eq!(actual_bip.im.to_bits(), 0.0_f64.to_bits());
        }
    }
}

#[test]
fn test_airye_c64_large_re() {
    // Arb: acb(z).airy()[2:] e^-|Re zeta|
    let expected = [
        c64(-0.019_484_259_483_357_722, -0.210_288_835_538_684_27),
        c64(-0.286_530_073_905_391_7, -1.479_569_293_593_267_2),
    ];
    xsref::assert_cases(scaled_bi, 1e-15, &[(c64(50.0, -10.0), expected)]);
}

#[test]
fn test_airye_f64_cephes() {
    // Arb: airyai(x) e^zeta, airyai(x, 1) e^zeta, airybi(x) e^-zeta and airybi(x, 1) e^-zeta
    // for zeta = 2/3 x^(3/2)
    #[rustfmt::skip]
    let cases = [
        // AMOS cancels for Ai and Ai'
        (1.5, [0.244_184_897_671_408_43, -0.331_419_979_686_364, 0.552_094_372_285_784_1, 0.554_230_756_391_805]),
        (2.0, [0.230_164_918_652_511_6, -0.349_888_282_580_087_5, 0.500_437_254_304_095, 0.622_217_997_315_437_6]),
        (5.0, [0.187_002_118_935_943_43, -0.427_035_544_351_945_2, 0.381_108_531_088_877_4, 0.831_878_259_124_801_4]),
        // AMOS fails for x > 1.05e6
        (2e6, [0.007_501_317_867_926_573, -10.608_465_465_431_054, 0.015_002_635_736_958_195, 21.216_930_928_674_223]),
    ];
    xsref::assert_cases(xsf::airy_scaled, 2e-15, &cases);
}

xsref::tests! {
    test_airy_c64: "airy", "cd-cd_cd_cd_cd", |x| as_tuple(&xsf::airy(c64(x[0], x[1])));
    test_airye_f64: "airye", "d-d_d_d_d", |x| as_tuple(&xsf::airy_scaled(x[0]));
    test_airye_c64: "airye", "cd-cd_cd_cd_cd", |x| as_tuple(&xsf::airy_scaled(c64(x[0], x[1])));
    test_itairy: "itairy", "d-d_d_d_d", |x| as_tuple(&xsf::airy_integrals(x[0]));
}

#[test]
fn test_itairy_overflow() {
    // Wolfram: Integrate[AiryBi[t], {t, 0, x}]
    xsref::assert_cases(
        |x| xsf::airy_integrals(x)[1],
        1e-13,
        &[
            (104.3, 4.382_426_630_792_426e306),
            (104.5, 3.377_394_984_522_598_2e307),
            (104.663, 1.786_520_403_853_323_6e308),
        ],
    );
    assert_eq!(xsf::airy_integrals(104.67)[1], f64::INFINITY);
}

#[test]
fn test_itairy_inf() {
    // the limits as x -> inf
    let [a, b, c, d] = [1.0 / 3.0, f64::INFINITY, 2.0 / 3.0, 0.0];
    for x in [1e205, 1e300, f64::INFINITY] {
        xsref::assert_close(xsf::airy_integrals(x), [a, b, c, d], 0.0, x);
        xsref::assert_close(xsf::airy_integrals(-x), [-c, -d, -a, -b], 0.0, -x);
    }
    xsref::assert_nan(xsf::airy_integrals, &[f64::NAN]);
}

#[test]
fn test_itairy_2_20() {
    // mpmath: `_airy_int` in tools/accuracy/specs.py
    let cases = [
        (
            3.0,
            [
                0.329_920_376_007_021_8,
                10.062_003_031_306_201,
                0.801_462_842_671_323_4,
                -0.195_442_489_513_706_02,
            ],
        ),
        (
            9.0,
            [
                0.333_333_332_530_663_66,
                7_377_921.170_522_002,
                0.558_819_748_944_718_8,
                -0.010_330_373_551_680_188,
            ],
        ),
        (
            15.0,
            [
                0.333_333_333_333_333_3,
                4_967_308_973_718_509.0,
                0.683_580_628_361_935_9,
                0.072_026_214_312_908_51,
            ],
        ),
    ];
    xsref::assert_cases(xsf::airy_integrals, 2e-15, &cases);
}

#[test]
fn test_itairy_full_precision() {
    // Reference values were computed with the Python library mpmath.
    let cases = [
        (
            0.001,
            [
                0.000_354_898_644_200_709_35,
                0.000_615_150_771_650_307_1,
                0.000_355_157_463_574_916_5,
                0.000_614_702_483_241_709_4,
            ],
        ),
        (
            1.0,
            [
                0.236_317_341_917_109_8,
                0.872_769_116_738_008_2,
                0.465_673_983_467_068_6,
                0.373_005_009_634_294_95,
            ],
        ),
    ];
    xsref::assert_cases(xsf::airy_integrals, 5e-16, &cases);
}

#[test]
fn test_ai_zeros_0() {
    assert!(xsf::airy_ai_zeros::<0>().iter().all(|a| a.is_empty()));
}

#[test]
fn test_ai_zeros() {
    // >>> from scipy import special
    // >>> a, ap, ai, aip = special.ai_zeros(3)
    let [a, ap, ai, aip] = xsf::airy_ai_zeros::<3>();
    // >>> a
    // array([-2.33810741, -4.08794944, -5.52055983])
    xsref::assert_close(a, [-2.338_107_41, -4.087_949_44, -5.520_559_83], 1e-7, "a");
    // >>> ap
    // array([-1.01879297, -3.24819758, -4.82009921])
    xsref::assert_close(ap, [-1.018_792_97, -3.248_197_58, -4.820_099_21], 1e-7, "ap");
    // >>> ai
    // array([ 0.53565666, -0.41901548,  0.38040647])
    xsref::assert_close(ai, [0.535_656_66, -0.419_015_48, 0.380_406_47], 1e-7, "ai");
    // >>> aip
    // array([ 0.70121082, -0.80311137,  0.86520403])
    xsref::assert_close(aip, [0.701_210_82, -0.803_111_37, 0.865_204_03], 1e-7, "aip");
}

#[test]
fn test_ai_zeros_5() {
    // the 5th zeros of Ai and Ai', and Ai and Ai' there (Arb)
    let [a, ap, ai, aip] = xsf::airy_ai_zeros::<5>();
    xsref::assert_close(
        [a[4], ap[4], ai[4], aip[4]],
        [
            -7.944_133_587_120_853,
            -7.372_177_255_047_77,
            0.342_301_244_411_623_8,
            0.947_335_709_441_567_8,
        ],
        2e-15,
        5,
    );
}

#[test]
fn test_bi_zeros_0() {
    assert!(xsf::airy_bi_zeros::<0>().iter().all(|a| a.is_empty()));
}

#[test]
fn test_bi_zeros() {
    // >>> from scipy import special
    // >>> b, bp, bi, bip = special.bi_zeros(3)
    let [b, bp, bi, bip] = xsf::airy_bi_zeros::<3>();
    // >>> b
    // array([-1.17371322, -3.2710933 , -4.83073784])
    xsref::assert_close(b, [-1.173_713_22, -3.271_093_3, -4.830_737_84], 1e-7, "b");
    // >>> bp
    // array([-2.29443968, -4.07315509, -5.51239573])
    xsref::assert_close(bp, [-2.294_439_68, -4.073_155_09, -5.512_395_73], 1e-7, "bp");
    // >>> bi
    // array([-0.45494438,  0.39652284, -0.36796916])
    xsref::assert_close(bi, [-0.454_944_38, 0.396_522_84, -0.367_969_16], 1e-7, "bi");
    // >>> bip
    // array([ 0.60195789, -0.76031014,  0.83699101])
    xsref::assert_close(bip, [0.601_957_89, -0.760_310_14, 0.836_991_01], 1e-7, "bip");
}

#[test]
fn test_bi_zeros_5() {
    // the 5th zeros of Bi and Bi', and Bi and Bi' there (Arb)
    let [b, bp, bi, bip] = xsf::airy_bi_zeros::<5>();
    xsref::assert_close(
        [b[4], bp[4], bi[4], bip[4]],
        [
            -7.376_762_079_367_764,
            -7.940_178_689_168_579,
            -0.336_026_240_133_660_04,
            0.929_983_638_568_026_6,
        ],
        2e-15,
        5,
    );
}
