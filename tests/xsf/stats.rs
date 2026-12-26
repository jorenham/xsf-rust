use core::f64::consts::{FRAC_1_PI, LN_2, PI};
use num_complex::c64;

use crate::{DENORM_MIN, ONE_BELOW, assert_inverse_probability};

fn stdtr((nu, x): (f64, f64)) -> f64 {
    xsf::stdtr(nu, x)
}

fn stdtri((nu, p): (f64, f64)) -> f64 {
    xsf::stdtri(nu, p)
}

fn von_mises_cdf((k, x): (f64, f64)) -> f64 {
    xsf::von_mises_cdf(k, x)
}

fn owens_t((h, a): (f64, f64)) -> f64 {
    xsf::owens_t(h, a)
}

fn bdtri((k, n, y): (f64, i32, f64)) -> f64 {
    xsf::bdtri(k, n, y)
}

fn cdf_cvm((x, n): (f64, i32)) -> f64 {
    xsf::cdf_cvm(x, n)
}

fn chdtr((df, x): (f64, f64)) -> f64 {
    xsf::chdtr(df, x)
}

fn fdtr((a, b, x): (f64, f64, f64)) -> f64 {
    xsf::fdtr(a, b, x)
}

fn fdtrc((a, b, x): (f64, f64, f64)) -> f64 {
    xsf::fdtrc(a, b, x)
}

fn fdtr_fdtrc((a, b, x): (f64, f64, f64)) -> [f64; 2] {
    [xsf::fdtr(a, b, x), xsf::fdtrc(a, b, x)]
}

fn fdtri((a, b, p): (f64, f64, f64)) -> f64 {
    xsf::fdtri(a, b, p)
}

fn bdtr((k, n, p): (f64, i32, f64)) -> f64 {
    xsf::bdtr(k, n, p)
}

fn nbdtrc((k, n, p): (i32, i32, f64)) -> f64 {
    xsf::nbdtrc(k, n, p)
}

#[test]
fn test_stdtr() {
    const NU: [f64; 6] = [0.5, 1.0, 2.0, 3.0, 4.0, 10.0];
    const X: [f64; 9] = [-8.0, -4.0, -2.0, -1.0, 0.0, 1.0, 2.0, 4.0, 8.0];
    // values from scipy.special.stdtr
    const P_REF: [[f64; 9]; 6] = [
        [
            0.113_252_546_403_789,
            0.159_610_041_494_336,
            0.222_757_445_091_566,
            0.301_121_610_841_322,
            0.500_000_000_000_000,
            0.698_878_389_158_678,
            0.777_242_554_908_434,
            0.840_389_958_505_664,
            0.886_747_453_596_211,
        ],
        [
            0.039_583_424_160_566,
            0.077_979_130_377_369,
            0.147_583_617_650_433,
            0.250_000_000_000_000,
            0.500_000_000_000_000,
            0.750_000_000_000_000,
            0.852_416_382_349_567,
            0.922_020_869_622_631,
            0.960_416_575_839_434,
        ],
        [
            0.007_634_036_082_669,
            0.028_595_479_208_968,
            0.091_751_709_536_137,
            0.211_324_865_405_187,
            0.500_000_000_000_000,
            0.788_675_134_594_813,
            0.908_248_290_463_863,
            0.971_404_520_791_032,
            0.992_365_963_917_331,
        ],
        [
            0.002_038_288_793_893,
            0.014_004_228_005_073,
            0.069_662_984_279_422,
            0.195_501_109_477_885,
            0.500_000_000_000_000,
            0.804_498_890_522_115,
            0.930_337_015_720_578,
            0.985_995_771_994_927,
            0.997_961_711_206_107,
        ],
        [
            0.000_661_948_454_609,
            0.008_065_044_950_046,
            0.058_058_261_758_408,
            0.186_950_483_150_030,
            0.500_000_000_000_000,
            0.813_049_516_849_970,
            0.941_941_738_241_592,
            0.991_934_955_049_954,
            0.999_338_051_545_391,
        ],
        [
            0.000_005_887_471_395,
            0.001_259_166_312_368,
            0.036_694_017_385_370,
            0.170_446_566_151_030,
            0.500_000_000_000_000,
            0.829_553_433_848_970,
            0.963_305_982_614_630,
            0.998_740_833_687_632,
            0.999_994_112_528_605,
        ],
    ];
    for (i, &nu) in NU.iter().enumerate() {
        let p = X.map(|x| xsf::stdtr(nu, x));
        xsref::assert_close_atol(p, P_REF[i], 0.0, 1e-15, (nu, X));
    }
}

#[test]
fn test_stdtr_extreme() {
    // reference values from mpmath
    xsref::assert_cases(
        stdtr,
        1e-13,
        &[
            // x^2 << nu
            ((7.8e5, 5.9e-8), 0.500_000_023_537_587),
            ((7.8e5, -5.9e-8), 0.499_999_976_462_413),
            // large nu and 1 < x^2 <= 2
            ((1e9, 1.1), 0.864_333_938_921_217_7),
            ((1e8, -1.3), 0.096_800_486_083_800_24),
            // huge nu (ndtr)
            ((1e200, -2.33), 0.009_903_075_559_164_25),
            // nu = 2, F(x) = 1/2 + x / (2 sqrt(2 + x^2))
            ((2.0, -1e5), 4.999_999_999_25e-11),
            ((2.0, -1e150), 5e-301),
            ((2.0, -1e154), 5e-309),
            ((2.0, 1e200), 1.0),
            ((2.0, f64::INFINITY), 1.0),
            // huge |x|
            ((0.5, -1e200), 3.207_009_754_142_229e-101),
            ((0.0016, -3.8e274), 0.180_685_979_862_586_23),
            ((0.0016, 3.8e274), 0.819_314_020_137_413_8),
            ((1e306, 1e200), 1.0),
            ((5e-324, f64::INFINITY), 1.0),
        ],
    );
    for (nu, x) in [
        // nu = 2, F(x) = 1/2 + x / (2 sqrt(2 + x^2))
        (2.0, f64::NEG_INFINITY),
        // huge |x|
        (1e306, -1e200),
        (5e-324, f64::NEG_INFINITY),
    ] {
        assert_eq!(xsf::stdtr(nu, x), 0.0, "{nu:?}, {x:?}");
    }
}

#[test]
fn test_stdtr_invalid_degree() {
    for x in [f64::NEG_INFINITY, -1.0, -0.0, 0.0, 1.0, f64::INFINITY, f64::NAN] {
        assert!(xsf::stdtr(f64::NAN, x).is_nan());
    }
}

#[test]
fn test_stdtr_cauchy_tail() {
    // Cauchy CDF at exact binary64 inputs, evaluated in high precision.
    xsref::assert_cases(
        stdtr,
        6e-16,
        &[
            ((1.0, -1.000_000_000_000_000_2), 0.249_999_999_999_999_97),
            ((1.0, -1.0), 0.25),
            ((1.0, -0.999_999_999_999_999_9), 0.25),
            ((1.0, -1e8), 3.183_098_861_837_906_6e-9),
            ((1.0, -1e20), 3.183_098_861_837_906_7e-21),
        ],
    );
    for (x, reference) in
        [(-1e308, 3.183_098_861_837_906e-309_f64), (-f64::MAX, 1.770_657_516_629_887e-309)]
    {
        assert!(xsf::stdtr(1.0, x).to_bits().abs_diff(reference.to_bits()) <= 1);
        assert_eq!(xsf::stdtr(1.0, -x), 1.0);
    }
    assert_eq!(xsf::stdtr(1.0, f64::NEG_INFINITY).to_bits(), 0);
    assert_eq!(xsf::stdtr(1.0, -0.0), 0.5);
    assert_eq!(xsf::stdtr(1.0, 0.0), 0.5);
    assert_eq!(xsf::stdtr(1.0, f64::INFINITY), 1.0);
    assert!(xsf::stdtr(1.0, f64::NAN).is_nan());
}

#[test]
fn test_stdtr_degree_two_subnormal_tail() {
    // Arb evaluation of 1 / (sqrt(2 + x²) * (sqrt(2 + x²) - x)).
    assert_eq!(xsf::stdtr(2.0, -4.740_375_954_054_59e153).to_bits(), 0x000f_ffff_ffff_fffd);

    let x = -2.0_f64.powi(537);
    let above = x.next_up();
    assert_eq!(xsf::stdtr(2.0, above).to_bits(), 1);
    assert_eq!(xsf::stdtr(2.0, x).to_bits(), 0);
}

#[test]
fn test_stdtr_lower_tail() {
    // Rounded 256-bit Arb values.
    xsref::assert_cases(
        stdtr,
        2e-16,
        &[((100.0, -1.96), 0.026_389_450_683_114_834), ((100.0, -1.3), 0.098_294_731_711_183_11)],
    );
    assert_eq!(xsf::stdtr(2.003, -3e153).to_bits(), 0x000d_dd78_8ac2_053d);
}

#[test]
fn test_stdtr_tail() {
    // Arb
    xsref::assert_cases(
        stdtr,
        2e-15,
        &[
            ((30_003.0, -28.375), 4.205_739_883_671_263_5e-175),
            ((5e4, -37.0), 5.762_069_766_213_904e-296),
            ((1e5, -30.0), 3.689_268_436_111_116_6e-197),
            ((2e5, -2.5), 0.006_210_062_456_181_062),
            ((1e6, -20.0), 2.866_543_523_695_186e-89),
            ((3e7, -10.0), 7.620_500_678_968_407e-24),
            ((5e8, -35.0), 1.125_756_434_871_158_7e-268),
        ],
    );
}

#[test]
fn test_stdtr_huge_nu() {
    // reference values from the 1/nu series up to nu^-6 (mpmath), which agrees with Arb to 2e-27
    // at nu = 1e9
    xsref::assert_cases(
        stdtr,
        1e-15,
        &[
            ((2e9, -37.0), 5.726_914_668_651_248e-300),
            ((3e10, -30.0), 4.906_747_121_138_99e-198),
            ((5e12, -20.0), 2.753_624_140_745_236_8e-89),
            ((7e13, 2.5), 0.993_790_334_674_222_7),
            ((2e14, -37.0), 5.725_571_235_957_468e-300),
            ((1e16, -35.0), 1.124_910_706_514_676_8e-268),
            ((1e18, -30.0), 4.906_713_927_149_183e-198),
            ((1e20, -8.0), 6.220_960_574_271_784e-16),
            ((1e21, 1.5), 0.933_192_798_731_141_9),
            ((1e30, -10.0), 7.619_853_024_160_525e-24),
            ((1e50, -36.85), 1.462_274_937_250_674_6e-297),
            ((1e100, 0.9), 0.815_939_874_653_240_5),
            ((1e120, -3.0), 0.001_349_898_031_630_094_6),
            ((1e150, -30.0), 4.906_713_927_148_187e-198),
        ],
    );
}

#[test]
fn test_stdtr_huge_nu_half_minsub() {
    // Adjacent x values on either side of 2^-1075, from the normalized density integral.
    for (nu, below, above) in [
        (1_000_000_000.000_000_1, -38.485_422_595_634_134, -38.485_422_595_634_13),
        (1e14, -38.485_408_335_709_95, -38.485_408_335_709_94),
        (9.894_668_870_662_003e17, -38.485_408_335_567_36, -38.485_408_335_567_35),
    ] {
        assert_eq!(xsf::stdtr(nu, below).to_bits(), 0);
        assert_eq!(xsf::stdtr(nu, above).to_bits(), 1);
    }
}

#[test]
fn test_stdtri() {
    const P: [f64; 7] = [0.001, 0.01, 0.1, 0.5, 0.9, 0.99, 0.999];
    xsref::assert_cases(
        // the sign of a zero is ignored: `-0.0 + 0.0` is `+0.0`
        |nu| P.map(|p| xsf::stdtri(nu, p) + 0.0),
        1e-13,
        // values from Wolfram Alpha
        &[
            (
                0.5,
                [
                    -102_849.115_630_175_55,
                    -1_028.491_010_471_621_9,
                    -10.270_324_410_234_506,
                    0.0,
                    10.270_324_410_234_506,
                    1_028.491_010_471_621_9,
                    102_849.115_630_175_55,
                ],
            ),
            (
                1.0,
                [
                    -318.308_838_985_550_45,
                    -31.820_515_953_773_96,
                    -3.077_683_537_175_253_4,
                    0.0,
                    3.077_683_537_175_253_4,
                    31.820_515_953_773_96,
                    318.308_838_985_550_45,
                ],
            ),
            (
                2.0,
                [
                    -22.327_124_770_119_875,
                    -6.964_556_734_283_274,
                    -1.885_618_083_164_126_7,
                    0.0,
                    1.885_618_083_164_126_7,
                    6.964_556_734_283_274,
                    22.327_124_770_119_875,
                ],
            ),
            (
                3.0,
                [
                    -10.214_531_852_407_387,
                    -4.540_702_858_568_133_6,
                    -1.637_744_353_696_210_1,
                    0.0,
                    1.637_744_353_696_210_1,
                    4.540_702_858_568_133_6,
                    10.214_531_852_407_387,
                ],
            ),
            (
                4.0,
                [
                    -7.173_182_219_782_308_5,
                    -3.746_947_387_979_197,
                    -1.533_206_274_058_943_9,
                    0.0,
                    1.533_206_274_058_943_9,
                    3.746_947_387_979_197,
                    7.173_182_219_782_308_5,
                ],
            ),
            (
                10.0,
                [
                    -4.143_700_494_046_59,
                    -2.763_769_458_112_696,
                    -1.372_183_641_110_335_6,
                    0.0,
                    1.372_183_641_110_335_6,
                    2.763_769_458_112_696,
                    4.143_700_494_046_59,
                ],
            ),
        ],
    );
}

#[test]
fn test_stdtri_huge_t() {
    // reference values from mpmath
    xsref::assert_cases(
        stdtri,
        2e-13,
        &[
            ((0.0017, 0.79), 8.561_742_739_129_646e219),
            ((0.0017, 0.21), -8.561_742_739_128_98e219),
            ((1.08, 5.3e-315), -3.489_628_880_599_662e290),
            ((2.02, 1e-320), -1.860_555_975_007_462_2e158),
        ],
    );
}

#[test]
fn test_stdtri_large_nu() {
    // reference values from mpmath
    xsref::assert_cases(
        stdtri,
        1e-15,
        &[
            ((10.0, 0.500_000_000_1), 2.569_978_247_571_428_5e-10),
            ((3e19, 0.499_999_8), -5.013_256_549_406_37e-7),
            ((1e20, 0.01), -2.326_347_874_040_841),
            ((1e6, 0.01), -2.326_351_603_120_805_4),
            ((1e10, 1e-100), -21.273_453_802_184_924),
            ((1001.0, 1e-310), -55.953_590_999_699_58),
            ((1e200, 0.01), -2.326_347_874_040_841),
        ],
    );
}

#[test]
fn test_stdtri_halley() {
    // Arb references at the exact f64 inputs.
    xsref::assert_cases(
        stdtri,
        3e-16,
        &[
            ((4.0, 0.25), -0.740_697_084_112_682_6),
            ((4.105, 0.9354), 1.894_773_347_401_574),
            ((24.17, 0.07635), -1.476_578_459_393_231_6),
            ((73.0, 0.026), -1.975_432_349_957_675_6),
            ((400.0, 1e-12), -7.262_529_629_820_650_5),
            ((999.0, 0.4999), -0.000_250_725_566_366_989_3),
            ((999.0, 0.07), -1.476_965_651_631_032_8),
            ((1000.0, 1e-9), -6.053_690_272_079_834),
        ],
    );
}

#[test]
fn test_stdtri_newton_tail() {
    // Arb at the inverse sensitivity and Cornish-Fisher boundaries, and in the upper tail.
    xsref::assert_cases(
        stdtri,
        3e-16,
        &[
            ((32.0, 0.000_424_613_415_409_59), -3.681_424_397_220_137_5),
            ((100.0, 7.619_853_024_160_502e-24), -13.155_976_626_460_31),
            ((1000.0, 0.999_999), 4.781_608_620_452_438),
        ],
    );
}

#[test]
fn test_stdtri_small_nu() {
    // Arb references at the exact f64 inputs.
    xsref::assert_cases(
        stdtri,
        3e-16,
        &[
            ((0.002, 0.2), -2.088_555_449_140_930_2e197),
            ((0.003, 0.499), -0.039_383_439_725_830_895),
            ((0.125, 0.2), -282.756_363_764_901_9),
            ((0.125, 0.49), -0.061_673_032_110_911_07),
            ((0.13, 0.2), -217.888_552_180_661_35),
            ((3.7, 0.055), -2.093_793_905_720_709_3),
            ((0.5, 0.12), -7.121_290_049_567_876),
            ((0.75, 1e-230), -9.756_527_921_714_858e305),
            ((1e-12, 0.5 - f64::EPSILON), -4.440_892_244_472_296e-10),
            ((1e-18, 0.5 - f64::EPSILON), -3.668_287_069_836_344e183),
        ],
    );
}

#[test]
fn test_stdtri_power_tail() {
    // Arb references at the exact f64 inputs.
    xsref::assert_cases(
        stdtri,
        2e-16,
        &[
            ((3.5, 1e-17), -84_854.503_284_618_04),
            ((2.5, 5e-324), -1.841_873_305_455_253_8e129),
            ((1.01, 1.0 - 1e-7), 2_749_859.547_047_103_3),
            ((160.0, 2e-310), -1_067.239_307_924_477),
            ((352.0, 1.203e-12), -7.265_902_936_577_715_5),
            ((600.0, 6.5e-20), -9.383_433_883_086_704),
            ((600.0, 6.6e-20), -9.381_588_359_433_32),
        ],
    );
}

#[test]
fn test_stdtri_tiny_p() {
    // reference values from mpmath
    xsref::assert_cases(
        stdtri,
        2e-15,
        &[
            ((1.0, 1e-20), -3.183_098_861_837_907e19),
            ((2.0, 5e-324), -3.181_212_452_095_196_2e161),
            ((100.0, 5e-324), -16_559.999_468_166_71),
            ((1e4, 5e-324), -39.936_370_979_369_5),
            ((100_001.0, 5e-324), -38.610_245_498_234_78),
            ((1e200, 5e-324), -38.467_405_617_144_346),
        ],
    );
}

#[test]
fn test_stdtri_tiny_nu() {
    // |t| > f64::MAX for every p != 1/2 if nu < 1.5e-19 (Arb)
    for nu in [5e-324, 1e-310, 1e-300, 1e-19] {
        assert_eq!(xsf::stdtri(nu, 1e-300), f64::NEG_INFINITY);
        assert_eq!(xsf::stdtri(nu, 0.5 - f64::EPSILON / 4.0), f64::NEG_INFINITY);
        assert_eq!(xsf::stdtri(nu, 0.5), 0.0);
        assert_eq!(xsf::stdtri(nu, 0.5 + f64::EPSILON / 2.0), f64::INFINITY);
        assert_eq!(xsf::stdtri(nu, 0.7), f64::INFINITY);
    }
}

xsref::tests! {
    test_ndtr_f64: "ndtr", "d-d", |x| xsf::ndtr(x[0]);
    test_ndtr_c64: "ndtr", "cd-cd", |x| xsf::ndtr(c64(x[0], x[1]));
}

#[test]
fn test_ndtr_complex_small_phase_overflow() {
    let phase_limit = 0.5_f64 / 64.0;
    for (x, y) in [
        (1e-30, 316.227_766_016_837_96),
        (DENORM_MIN, f64::MAX),
        (DENORM_MIN, 64.0),
        (phase_limit.next_down(), 64.0),
    ] {
        for x in [-x, x] {
            for y in [-y, y] {
                let expected = c64(f64::INFINITY.copysign(x), f64::INFINITY.copysign(y));
                assert_eq!(xsf::ndtr(c64(x, y)), expected);
            }
        }
    }
    for x in [-0.0, 0.0] {
        assert_eq!(xsf::ndtr(c64(x, 64.0)), c64(0.5, f64::INFINITY));
    }
}

#[test]
fn test_ndtr_complex_underflow_signs() {
    for (y, negative_re) in [(-0.0625, true), (-DENORM_MIN, false)] {
        let z = c64(-40.0, y);
        let p = xsf::ndtr(z);
        assert_eq!(p, c64(0.0, 0.0));
        assert_eq!(p.re.is_sign_negative(), negative_re);
        assert!(p.im.is_sign_negative());

        let conjugate = xsf::ndtr(z.conj());
        assert_eq!(conjugate, c64(0.0, 0.0));
        assert_eq!(conjugate.re.to_bits(), p.re.to_bits());
        assert_eq!(conjugate.im.to_bits(), 0);

        let reflected = xsf::ndtr(-z);
        assert_eq!(reflected.re.to_bits(), 1.0_f64.to_bits());
        assert_eq!(reflected.im.to_bits(), 0);
        assert_eq!(xsf::ndtr(-z.conj()).im.to_bits(), p.im.to_bits());
    }
}

#[test]
fn test_ndtr_adjacent_central_inputs() {
    // Arb gives 0.10564977366685525769 and 0.10564977366685529825 at the exact inputs.
    // At 0.5 and its successor, both Arb values round to the same f64.
    for (x, expected) in [
        (-1.25_f64, 0.105_649_773_666_855_25),
        ((-1.25_f64).next_up(), 0.105_649_773_666_855_3),
        (0.5, 0.691_462_461_274_013_1),
        (0.5_f64.next_up(), 0.691_462_461_274_013_1),
    ] {
        assert_eq!(xsf::ndtr(x), expected, "x = {x:?}");
    }
}

#[test]
fn test_ndtr_rounded_limits() {
    let tiny = 2.0_f64.powi(-54);
    let log_half = -LN_2;
    for (x, log_p) in [
        (-tiny, -0.693_147_180_559_945_4),
        (-DENORM_MIN, log_half),
        (DENORM_MIN, log_half),
        (tiny, log_half),
    ] {
        assert_eq!(xsf::ndtr(x), 0.5);
        assert_eq!(xsf::log_ndtr(x), log_p);
    }
    assert_eq!(xsf::ndtr(8.5), 1.0);
    let y = xsf::log_ndtr(8.5);
    assert!(y.is_finite() && y < 0.0);
}

#[test]
fn test_ndtr_tails() {
    // Reference values from mpmath (`ncdf`, `owens_t` in tools/accuracy/specs.py, 50 digits),
    // confirmed with Wolfram (`CDF[NormalDistribution[], x]`, NIntegrate of Owen's T)
    xsref::assert_cases(
        xsf::ndtr,
        1e-15,
        &[(-20.0, 2.753_624_118_606_233_7e-89), (-30.0, 4.906_713_927_148_187e-198)],
    );
    // subnormal, to a multiple of 2^-1074
    let x = [-38.0, -38.4];
    xsref::assert_close_atol(x.map(xsf::ndtr), [2.885_428_35e-316, 6.4e-323], 0.0, 5e-324, x);
    // ~0.50016 and ~0.419 times 2^-1074
    xsref::assert_cases(xsf::ndtr, 0.0, &[(-38.4854, DENORM_MIN), (-38.49, 0.0)]);
    xsref::assert_cases(xsf::log_ndtr, 1e-15, &[(30.0, -4.906_713_927_148_187e-198)]);
    xsref::assert_cases(owens_t, 1e-15, &[((30.0, 2.0), 2.453_356_963_574_093_6e-198)]);
}

// Based on `scipy.special.tests.test_ndtr.TestLogNdtr.test_log_ndtr_moderate_le8`
#[test]
#[allow(clippy::approx_constant)]
fn test_log_ndtr() {
    xsref::assert_cases(
        xsf::log_ndtr,
        1e-14,
        &[
            (-0.75, -1.484_448_229_919_656_2),
            (-0.25, -0.913_061_764_811_135_1),
            (0.5, -0.368_946_415_288_656_4),
            (1.5, -0.069_143_455_612_233_98),
            (2.5, -0.006_229_025_485_860_002),
            (3.0, -0.001_350_809_964_748_193_8),
            (4.0, -3.167_174_337_748_927e-05),
            (5.0, -2.866_516_129_637_636e-07),
            (7.0, -1.279_812_543_886_654e-12),
            (8.0, -6.220_960_574_271_786e-16),
        ],
    );
    // Re z <= 0, or where ndtr(-z) is not small (Arb `log(erfc(-z / sqrt(2)) / 2)`)
    xsref::assert_cases(
        xsf::log_ndtr,
        5e-15,
        &[
            (c64(-1.0, 1.0), c64(-1.437_287_092_125_055, 1.506_063_651_222_255)),
            (c64(0.5, 3.0), c64(2.539_213_351_589_142_4, 0.289_633_353_249_173_66)),
        ],
    );
}

#[test]
fn test_ndtr_c64_bounded_overflow_phase() {
    for (z, expected) in [
        (c64(10.0, 316.227_766_016_837_96), c64(f64::INFINITY, f64::NEG_INFINITY)),
        (c64(-316.227_766_016_837_96, 10_000.0), c64(f64::NEG_INFINITY, f64::INFINITY)),
        // The initial quotient gives an adjacent quadrant; signs from the exact-product phase.
        (c64(5_000_003.0, 1_000_000_002.0), c64(f64::INFINITY, f64::NEG_INFINITY)),
    ] {
        assert_eq!(xsf::ndtr(z), expected);
        assert_eq!(xsf::ndtr(z.conj()), expected.conj());
        assert_eq!(xsf::ndtr(-z), -expected);
        assert_eq!(xsf::ndtr(-z.conj()), -expected.conj());
    }
}

#[test]
fn test_ndtr_c64_overflow_like_erfc() {
    // Arb at the exact binary64 inputs: a wide phase, and both components just above MAX.
    for (z, expected) in [
        (c64(-1e5, -1e12), c64(f64::INFINITY, f64::INFINITY)),
        (c64(-1e5, 1e50), c64(f64::INFINITY, f64::INFINITY)),
        (c64(-100.0, -106.962_610_289_764_34), c64(f64::NEG_INFINITY, f64::NEG_INFINITY)),
    ] {
        assert_eq!(xsf::ndtr(z), expected);
        assert_eq!(xsf::ndtr(z.conj()), expected.conj());
        assert_eq!(xsf::ndtr(-z), -expected);
        assert_eq!(xsf::ndtr(-z.conj()), -expected.conj());
    }

    let parts = |z| {
        let w: num_complex::Complex64 = xsf::ndtr(z);
        [w.re, w.im]
    };
    xsref::assert_cases(
        parts,
        2e-15,
        &[
            // An overflowing squared diagonal, and a finite part next to an overflowing one.
            (c64(-1e300, -1e300), [2.703_582_075_983_466_4e-301, -8.052_273_672_793_895e-302]),
            (
                c64(-250.0, -252.835_915_170_293_8),
                [3.027_401_123_304_904e306, -4.022_582_231_100_544e306],
            ),
            // The real part rounds just past MAX.
            (
                c64(-38.558_758_052_643_306, -54.008_571_720_344_385),
                [f64::NEG_INFINITY, 1.172_872_151_448_828_9e308],
            ),
        ],
    );
    // The real part is below 1% of the modulus.
    xsref::assert_cases(
        parts,
        5e-14,
        &[(c64(-250.0, -252.863_599_594_722_22), [3.968_472_849_220_208_6e307, f64::NEG_INFINITY])],
    );
}

#[test]
fn test_log_ndtr_gaussian_branch_cut() {
    // Arb at the exact binary64 inputs. Both CDFs lie just below the negative real axis.
    for (z, re) in [
        (c64(-10.2, 8.862_377_017_330_548), -16.272_510_341_068_76),
        (c64(11.8, 12.179_281_793_843_808), 0.199_478_311_041_230_98),
    ] {
        xsref::assert_close(xsf::log_ndtr(z), c64(re, -PI), 2e-15, z);
        xsref::assert_close(xsf::log_ndtr(z.conj()), c64(re, PI), 2e-15, z.conj());
    }
}

#[test]
fn test_ndtr_complex_gaussian_phase() {
    // Arb at the exact binary64 inputs, before scaling by 1/√2.
    let z = c64(-70.1, 70.3);
    let p = c64(-4_738.261_961_759_104, 1_687.580_892_783_256_8);
    xsref::assert_close(xsf::ndtr(z), p, 5e-15, z);
    // The coordinates coincide after scaling. Arb gives two negative infinities.
    let z_large = c64(-27_021_597_764_223_004.0, 27_021_597_764_223_008.0);
    assert_eq!(xsf::ndtr(z_large), c64(f64::NEG_INFINITY, f64::NEG_INFINITY));
    xsref::assert_cases(
        xsf::log_ndtr,
        5e-15,
        &[
            (z, c64(8.523_138_814_206_916, 2.799_440_375_330_489_5)),
            (c64(70.1, 70.3), c64(8.523_326_088_966_302, 0.342_085_585_458_468_46)),
            (c64(70.3, 70.1), c64(3.021_253_020_958_211e-9, 1.085_759_737_985_869_9e-9)),
            // The CDF underflows, but its log is finite.
            (c64(-45.0, 10.0), c64(-967.250_128_016_776_6, -2.170_872_055_430_518_5)),
        ],
    );
}

#[test]
fn test_log_ndtr_c64_near_0() {
    // mpmath `log1p(-erfc(z / sqrt(2)) / 2)`, where `ndtr(-z)` is small
    xsref::assert_cases(
        xsf::log_ndtr,
        5e-14,
        &[
            (
                c64(5.901_265_878_562_874, 0.416_992_545_962_521_9),
                c64(1.604_864_238_438_167_5e-9, 1.130_791_271_554_178e-9),
            ),
            (c64(14.9375, -14.0), c64(2.051_146_923_142_219_4e-8, -1.436_868_598_019_861_2e-8)),
            (c64(4.5, -1.25), c64(-6.615_497_872_514_756e-6, 2.853_073_261_677_222_5e-6)),
            (c64(6.25, -0.75), c64(-2.406_718_333_043_747_7e-11, 2.691_130_913_270_477e-10)),
        ],
    );
}

xsref::tests! {
    test_ndtri: "ndtri", "d-d", |x| xsf::ndtri(x[0]);
}

#[test]
fn test_von_mises_cdf() {
    // mpmath: the integral of the density from -pi to x, plus the period count
    xsref::assert_cases(
        von_mises_cdf,
        1e-14,
        &[
            ((1.0, 0.5), 0.664_076_474_604_993_1),
            ((10.0, -1.0), 0.001_410_801_706_404_327_5),
            ((10.0, -1.6), 4.284_519_997_566_591e-6),
            ((0.1, 3.0), 0.979_653_423_965_240_7),
            ((5.0, 7.0), 1.935_915_236_709_023),
            ((49.0, 0.1), 0.757_381_643_056_756),
            ((100.0, 0.2), 0.976_932_103_211_657),
            // Arb, where the low part of pi/2 matters.
            ((0.5, -3.13), 1.052_276_591_859_036_6e-3),
            // left tail
            ((20.0, -3.1), 3.150_549_424_635_017e-19),
            ((25.0, -3.0), 5.908_127_636_104_764e-23),
            ((100.0, -1.0), 5.101_678_232_611_33e-22),
            // `2k cos(x/2)^2` just above a Gauss-Laguerre node, and huge `k`
            ((30.0, -1.201_347_072_474_133_7), 3.642_830_244_123_969e-10),
            ((1e308, -5e-154), 2.866_515_718_791_936e-7),
            ((f64::INFINITY, 1.0), 1.0),
        ],
    );
    for (k, x) in [
        // left tail
        (1800.0, -1.0),
        // huge `k`
        (f64::INFINITY, -1.0),
    ] {
        assert_eq!(xsf::von_mises_cdf(k, x), 0.0, "{k:?}, {x:?}");
    }

    xsref::assert_nan(von_mises_cdf, &[(-1.0, 0.5), (f64::NAN, -2.0), (f64::NAN, 2.0)]);
    assert_eq!(xsf::von_mises_cdf(1.0, f64::INFINITY), f64::INFINITY);
    // The reduced angle is 8, outside the upper-tail shortcut's domain.
    let x = f64::from_bits(0x4369_21fb_5444_2d2d);
    assert_eq!(xsf::von_mises_cdf(45.0, x), 9_007_199_254_741_018.0);
    for k in [0.000_51, 0.001, 0.001_09] {
        for x in [-1e-16, 0.0, 1e-16] {
            assert_eq!(xsf::von_mises_cdf(k, x), 0.5);
        }
    }
}

#[test]
fn test_geninvgauss() {
    // (x, p, b), with references from mpmath, and from Arb at the exact inputs from b = 1e-30 on.
    for ((x, p, b), log, pdf, log_tol, pdf_tol) in [
        ((0.01, 0.5, 1.0), -47.621_353_440_210_626, 2.081_176_820_202_832e-21, 1e-14, 1e-14),
        ((1.0, 0.5, 1.0), -0.918_938_533_204_672_8, 0.398_942_280_401_432_7, 1e-14, 1e-14),
        ((5.0, 0.5, 1.0), -3.323_657_489_421_723, 0.036_020_844_672_153_66, 1e-14, 1e-14),
        ((0.3, -2.5, 10.0), -4.005_586_780_467_203, 0.018_213_598_738_512_592, 1e-14, 1e-14),
        ((7.0, 3.0, 0.25), -3.924_725_429_203_324, 0.019_747_558_229_980_97, 1e-14, 1e-14),
        ((1.0, 10.0, 1e-30), -710.508_827_183_894_6, 2.691_144_455_467_374e-309, 1e-14, 1.5e-13),
        (
            (1e-309, -10.0, 1e-309),
            691.265_494_449_479_2,
            1.632_261_621_956_617_8e300,
            1e-14,
            2e-12,
        ),
        ((1e-309, -2.0, 1e-310), 705.457_329_188_052_1, 2.378_073_561_251_758e306, 1e-14, 2e-12),
        // Terms as large as the parameters cancel.
        ((1.0001, 3.0, 1e6), 5.984_012_860_730_324, 397.030_403_441_257_8, 1e-14, 1e-14),
        ((1.000_000_1, 2.0, 1e14), 14.699_157_267_169_75, 2_419_707.606_734_690_3, 1e-14, 1e-14),
        ((0.02, -1e6, 4e4), 9.821_281_983_307_625, 18_421.651_859_902_107, 1e-14, 1e-14),
        ((2.4, 1e12, 1e12), -24_620_613.686_984_36, 0.0, 1e-14, 1e-14),
    ] {
        xsref::assert_close(xsf::geninvgauss_logpdf(x, p, b), log, log_tol, (x, p, b));
        xsref::assert_close(xsf::geninvgauss_pdf(x, p, b), pdf, pdf_tol, (x, p, b));
    }

    assert_eq!(xsf::geninvgauss_logpdf(0.0, 0.5, 0.5), f64::NEG_INFINITY);
    assert_eq!(xsf::geninvgauss_pdf(0.0, 0.5, 0.5), 0.0);
    assert_eq!(xsf::geninvgauss_pdf(2e6, 50.0, 2.0), 0.0);
    for p in [-2.0, 1.0, 2.5] {
        assert_eq!(xsf::geninvgauss_logpdf(f64::INFINITY, p, 1.0), f64::NEG_INFINITY);
        assert_eq!(xsf::geninvgauss_pdf(f64::INFINITY, p, 1.0), 0.0);
    }
    xsref::assert_nan(|b| xsf::geninvgauss_logpdf(1.0, 0.5, b), &[0.0, -1.0]);
    assert_eq!(xsf::geninvgauss_logpdf(f64::MIN_POSITIVE / 4.0, 0.5, 1.0), -(2.0_f64.powi(1023)));
}

#[test]
fn test_genhyperbolic() {
    let logpdf = |(x, p, a, b)| xsf::genhyperbolic_logpdf(x, p, a, b);
    let pdf = |(x, p, a, b)| xsf::genhyperbolic_pdf(x, p, a, b);
    // References from mpmath, and from Arb at the exact inputs from x = 1e12 on.
    let a = 2.0_f64.powi(-35);
    xsref::assert_cases(
        |input| [logpdf(input), pdf(input)],
        1e-14,
        &[
            ((-3.0, 2.0, 3.0, 1.5), [-11.470_885_563_926_888, 1.042_936_092_158_763_5e-5]),
            ((0.0, 2.0, 3.0, 1.5), [-1.447_878_690_690_421_3, 0.235_068_412_380_730_5]),
            ((1.2, 2.0, 3.0, 1.5), [-0.982_289_498_087_753, 0.374_452_807_711_144_86]),
            ((4.0, -0.7, 0.5, -0.2), [-5.972_599_781_992_024, 0.002_547_609_572_561_395]),
            ((-10.0, 1.0, 2.0, 0.0), [-18.825_827_120_241_21, 6.668_791_884_131_342e-9]),
            (
                (1e12, 1.0, 1.0, 0.999_999_999_999_090_5),
                [-28.635_381_924_158_843, 3.662_786_823_145_797e-13],
            ),
            (
                (1e16, 1.0, 1.0, 0.999_999_999_999_999_9),
                [-37.847_023_594_302_26, 3.658_023_545_260_439e-17],
            ),
            (
                (1000.0, 1.0, 1e4, 9_999.999_999_990_905),
                [-23.515_106_933_649_818, 6.130_823_555_449_843e-11],
            ),
            // Terms as large as the parameters cancel.
            ((0.001, 2.0, 1e6, 0.0), [5.488_816_495_777_089_5, 241.970_664_026_379_04]),
            ((0.75, 2.0, 1e10, 6e9), [10.259_271_604_639_865, 28_545.985_854_037_55]),
            ((0.75, 1e6, 1e10, 6e9), [-12.240_768_332_836_964, 4.829_496_534_787_159e-6]),
            ((1e-7, -3.0, 1e14, 1e3), [14.699_257_112_753_644, 2_419_949.215_915_14]),
            ((0.1, -1e6, 1e4, 0.0), [-9_944.250_419_466_953, 0.0]),
        ],
    );
    for x in [f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(logpdf((x, 2.0, 3.0, 1.5)), f64::NEG_INFINITY);
        assert_eq!(pdf((x, 2.0, 3.0, 1.5)), 0.0);
    }
    // a * x overflows, but (a - b) * x does not.
    let input = (2.0_f64.powi(1023), 2.0, 4.0, 3.75);
    xsref::assert_close(logpdf(input), -(2.0_f64.powi(1021)), 1e-15, input);
    let input = (1.0, -40.0, 0.01, 0.009_999_999_999_990_905);
    xsref::assert_close(logpdf(input), -26.793_512_213_003_332, 1e-14, input);
    xsref::assert_close(pdf(input), 2.310_603_862_999_326_4e-12, 2e-13, input);
    let input = (1024.0, -40.0, a, a * (1.0 - 2.0_f64.powi(-40)));
    xsref::assert_close(logpdf(input), -560.180_304_982_047_6, 1e-14, input);
    xsref::assert_close(pdf(input), 5.209_363_651_610_71e-244, 1e-12, input);
    let input = (2.0_f64.powi(52), 400.0, 1.0, 1.0 - 2.0_f64.powi(-43));
    xsref::assert_close(logpdf(input), -47.223_036_809_452_464, 1e-14, input);
    xsref::assert_close(pdf(input), 3.099_528_934_781_655e-21, 1e-14, input);

    // Rounding of a x and b x, which cancel, with a reference from Arb
    let input = (205.0, 27.5, 2137.75, 2137.625);
    xsref::assert_close(pdf(input), 5.376_885_441_774_322e-3, 1e-13, input);

    xsref::assert_nan(|b| pdf((1.0, 0.5, 1.0, b)), &[1.0, -1.0, 2.0]);
    xsref::assert_nan(|a| pdf((0.0, 0.5, a, 0.0)), &[0.0, -1.0, -100.0]);

    // Cauchy limit: p = -1/2, a -> 0, b = 0
    for x in [-30.0, -1.0, 0.0, 0.5, 20.0] {
        let expected = 1.0 / (PI * (1.0 + x * x));
        xsref::assert_close(pdf((x, -0.5, f64::from(f32::EPSILON), 0.0)), expected, 1e-6, x);
    }

    // Subnormal a^2 - b^2, with references from Arb
    let input = (0.0, -0.5, 2.0_f64.powi(-512), 0.0);
    xsref::assert_close(pdf(input), FRAC_1_PI, 1e-13, input);
    let input = (2.0_f64.powi(537), 400.0, 7.0 * 2.0_f64.powi(-540), 0.0);
    xsref::assert_close(logpdf(input), -376.614_353_784_893_6, 1e-13, input);
}

#[test]
fn test_nrdtrimn_nrdtrisd() {
    // reference values from scipy.special
    xsref::assert_close(xsf::nrdtrimn(0.3, 2.0, 1.0), 2.048_801_025_416_082, 1e-7, (0.3, 2.0, 1.0));
    xsref::assert_close(xsf::nrdtrisd(1.0, 0.7, 3.0), 3.813_878_803_572_981, 1e-7, (1.0, 0.7, 3.0));
    assert!(xsf::nrdtrimn(0.5, 0.0, 1.0).is_nan());
    assert!(xsf::nrdtrisd(0.0, 1.0, 1.0).is_nan());
}

xsref::tests! {
    test_kolmogorov: "kolmogorov", "d-d", |x| xsf::kolmogorov(x[0]);
    test_kolmogc: "kolmogc", "d-d", |x| xsf::kolmogc(x[0]);
    test_kolmogi: "kolmogi", "d-d", |x| xsf::kolmogi(x[0]);
    test_kolmogci: "kolmogci", "d-d", |x| xsf::kolmogci(x[0]);
    test_kolmogp: "kolmogp", "d-d", |x| xsf::kolmogp(x[0]);
}

#[test]
fn test_kolmogp_near_cutover() {
    // -8x sum_k (-1)^(k-1) k^2 exp(-2k^2 x^2), mpmath (dps = 40)
    xsref::assert_cases(
        xsf::kolmogp,
        1e-15,
        &[
            (0.83, -1.567_071_014_748_016_2),
            (0.85, -1.519_197_893_798_649),
            (0.9, -1.380_727_054_237_732_8),
        ],
    );
    // 2 sum_k (-1)^(k-1) exp(-2k^2 x^2), mpmath (dps = 40)
    xsref::assert_cases(xsf::kolmogorov, 1e-15, &[(0.83, 0.496_190_995_350_505_8)]);
}

#[test]
fn test_kolmogorov_subnormal() {
    // Arb, for the exact f64 input, rounded to the nearest subnormal
    xsref::assert_cases(xsf::kolmogorov, 0.0, &[(19.305, 5e-324)]);
}

#[test]
fn test_kolmogc_subnormal() {
    // Arb, for the exact f64 input, rounded to the nearest subnormal
    xsref::assert_cases(xsf::kolmogc, 0.0, &[(0.0406, 5e-324)]);
}

#[test]
fn test_kolmogp_subnormal() {
    // Arb, for the exact f64 inputs, rounded to the nearest subnormal
    xsref::assert_cases(xsf::kolmogp, 1e-3, &[(0.0405, -5.133e-321), (19.3, -4.45e-322)]);
    xsref::assert_cases(xsf::kolmogp, 1e-9, &[(0.0409, -1.124_960_279_7e-314)]);
}

xsref::tests! {
    test_smirnovc: "smirnovc", "p_d-d", |x| xsf::smirnovc(x[0] as i32, x[1]);
    test_smirnovi: "smirnovi", "p_d-d", |x| xsf::smirnovi(x[0] as i32, x[1]);
    test_smirnovci: "smirnovci", "p_d-d", |x| xsf::smirnovci(x[0] as i32, x[1]);
}

#[test]
fn test_smirnov() {
    xsref::test("smirnov", "p_d-d", |x| xsf::smirnov(x[0] as i32, x[1]));
    for (n, x) in [
        (1028, 0.007_797_285_769_397_566_f64),
        (78_130, 0.000_894_398_570_703_570_7),
        (315_657, 0.000_444_971_603_085_382_15),
    ] {
        assert!(xsf::smirnovc(n, x) <= xsf::smirnovc(n, x.next_up()), "n={n}, x={x}");
    }
}

#[test]
fn test_smirnov_huge_n() {
    // Alternating upper Abel sum in Arb for n x < 600, otherwise 40-digit mpmath quadrature of the
    // Birnbaum-Tingey summand. The last rows are a lattice endpoint at n x = 64 and inputs where
    // coarse lattice sums agree by chance.
    for (n, x, sf, dsf) in [
        (1_000_001, 2.898e-4, 0.845_217_393_958_897_8, -980.340_279_930_348_1),
        (1_000_001, 1e-3, 0.135_244_819_274_944_92, -541.070_101_585_947_6),
        (1_000_001, 1e-2, 1.368_391_509_019_319_2e-87, -5.473_904_817_440_139e-83),
        (i32::MAX, 8.93e-5, 1.334_481_821_876_919e-15, -1.023_656_755_377_329_7e-9),
        (1_000_001, 5e-6, 0.999_946_668_073_409_4, -20.665_863_232_554_255),
        (1_000_001, 2e-5, 0.999_186_996_712_556_1, -80.601_146_498_773_08),
        (i32::MAX, 5e-9, 0.999_999_889_292_490_5, -43.616_334_773_502_864),
        (i32::MAX, 2e-7, 0.999_828_082_754_388_1, -1_718.358_117_898_540_3),
        (1 << 20, 64.0 / 1_048_576.0, 0.992_177_567_271_768_9, -254.658_855_442_860_33),
        (1 << 20, 1.654_030_406_34e-4, 0.944_136_534_679_237, -655.624_613_852_815_4),
        (1 << 20, 1.964_793_6e-4, 0.922_110_958_817_808_6, -760.520_853_742_861_9),
        (1_179_648, 4.813_756_3e-4, 0.578_670_063_181_840_2, -1_314.785_643_240_307),
        (1_048_704, 5.413_926_3e-4, 0.540_574_041_032_564_8, -1_228.026_886_063_862_4),
    ] {
        xsref::assert_close(xsf::smirnov(n, x), sf, 2e-14, (n, x));
        xsref::assert_close(xsf::smirnovp(n, x), dsf, 2e-14, (n, x));
    }
    for (n, x, cdf) in [
        (1_000_001, 2.898e-4, 0.154_782_606_041_102_14),
        (1_000_001, 5e-6, 5.333_192_659_057_201e-5),
        (1_000_001, 2e-5, 8.130_032_874_439_025e-4),
        (i32::MAX, 5e-9, 1.107_075_095_437_120_3e-7),
        (i32::MAX, 2e-7, 1.719_172_456_119_586_7e-4),
    ] {
        xsref::assert_close(xsf::smirnovc(n, x), cdf, 2e-15, (n, x));
    }
    // Arb roots of the upper Abel sum
    let x = xsf::smirnovi(1_000_001, 0.999);
    xsref::assert_close(x, 2.220_021_872_610_714_3e-5, 2e-15, 0.999);
    let x = xsf::smirnovci(i32::MAX, 1e-8);
    xsref::assert_close(x, 1.450_279_235_771_409_5e-9, 2e-15, 1e-8);
}

#[test]
fn test_smirnov_asymptotic() {
    // Arb: below the median, above it, and in the tail
    for (n, x, sf, cdf, dsf) in [
        (1000, 0.01, 0.813_323_775_476_367_8, 0.186_676_224_523_632_22, -33.069_364_479_376_276),
        (1000, 0.04, 0.039_672_223_454_917_56, 0.960_327_776_545_082_4, -6.377_147_911_600_08),
        (10_000, 2e-3, 0.921_887_932_887_324_5, 0.078_112_067_112_675_45, -74.364_113_020_226_03),
        (10_000, 0.09, 3.108_489_846_706_639_3e-71, 1.0, -1.123_294_981_718_929_5e-67),
        (100_000, 2e-3, 0.448_730_736_721_388_1, 0.551_269_263_278_611_8, -359.283_584_423_136_7),
    ] {
        xsref::assert_close(xsf::smirnov(n, x), sf, 1e-15, (n, x));
        xsref::assert_close(xsf::smirnovc(n, x), cdf, 1e-15, (n, x));
        xsref::assert_close(xsf::smirnovp(n, x), dsf, 1e-15, (n, x));
    }
    xsref::assert_cases(
        |(n, x)| xsf::smirnovc(n, x),
        1e-15,
        &[((1_000_001, 6e-5), 0.007_213_859_896_325_615)],
    );
}

#[test]
fn test_smirnovp_large_n() {
    // scipy/xsf#315: `int` overflow made this -0.0
    let (n, x, h) = (50_000, 2e-3, 1e-8);
    let expected = (xsf::smirnov(n, x + h) - xsf::smirnov(n, x - h)) / (2.0 * h);
    assert!(expected.is_normal(), "{expected}");
    xsref::assert_close(xsf::smirnovp(n, x), expected, 1e-6, (n, x));
}

#[test]
fn test_smirnovp_signed_zero() {
    // the derivative underflows; `f64::max(0.0, -0.0)` gave +0 in debug builds
    let p = xsf::smirnovp(248, 0.992_187_5);
    assert_eq!(p.to_bits(), (-0.0_f64).to_bits(), "{p:?}");
}

xsref::tests! {
    test_smirnovp: "smirnovp", "p_d-d", |x| xsf::smirnovp(x[0] as i32, x[1]);
}

#[test]
fn test_smirnov_subnormal() {
    // Arb, for the exact f64 input, rounded to the nearest subnormal
    xsref::assert_cases(|(n, x)| xsf::smirnov(n, x), 0.0, &[((448, 0.8136), 5e-324)]);
}

#[test]
fn test_smirnovp_subnormal() {
    // Arb, for the exact f64 inputs, rounded to the nearest subnormal
    xsref::assert_cases(|(n, x)| xsf::smirnovp(n, x), 1e-4, &[((897, 0.6117), -7.6234e-320)]);
    xsref::assert_cases(
        |(n, x)| xsf::smirnovp(n, x),
        5e-13,
        &[((800, 0.6381), -6.601_407_956_5e-314), ((136, 0.995), -3.122_406_869_372_08e-309)],
    );
    // -n (1 - x)^(n-1) = -22 * 2^-1074 exactly; (1 - x)^(n-1) alone underflows to 0
    xsref::assert_cases(
        |(n, x)| xsf::smirnovp(n, x),
        0.0,
        &[((44, 1.0 - 2f64.powi(-25)), -1.087e-322)],
    );
}

#[test]
fn test_tukeylambdacdf_small_p_or_lambda() {
    // mpmath for the first four rows; the first has condition number ~2600.
    for (x, lambda, expected, tol) in [
        (-4.687_066_523_927_919_4, 0.212_969_479_099_442_08, 1.287_389_454_410_983_2e-13, 1e-12),
        (-20.0, 9e-5, 2.024_340_980_204_265e-9, 1e-14),
        (-20.0, -9e-5, 2.098_545_034_667_178_4e-9, 1e-14),
        (3.0, 5e-5, 0.952_584_620_711_382_7, 1e-15),
        // Arb, for the exact f64 inputs.
        (-2.0 / 3.0, 1.5, 3.700_743_400_408_518_5e-17, 1e-14),
        (-3.33, 0.3, 9.999_999_000_000_648e-11, 1e-14),
        (-7e-16, 1.25e15, 1.068_251_140_996_180_5e-16, 1e-14),
        ((-7e-16_f64).next_up(), 1.25e15, 1.068_251_140_996_181_7e-16, 1e-14),
        (-5e-309, 1e308, 6.931_471_805_599_45e-309, 1e-14),
        (-5e-324, 1e308, 3.524_386_327_921_519e-307, 1e-14),
        (-1e-323, 1e300, 5.297_139_684_260_761e-299, 1e-14),
        (-1e-315, 1e308, 1.611_809_565_247_663_6e-307, 1e-14),
        (-5e-324, 1_064.064_150_998_135_6, 0.499_755_859_375, 1e-14),
        (-5e-324, 1064.0, 0.499_765_664_304_078_15, 1e-14),
        (-5e-324, 1066.0, 0.499_305_508_216_176_75, 1e-14),
        (-1.5e-323, 1070.0, 0.497_516_534_197_701_03, 1e-14),
        (5e-324, 2000.0, 0.691_826_840_802_847_5, 1e-14),
        // 600-bit mpmath.
        (1e308, -1050.0, 0.500_000_002_072_261_5, 1e-14),
        (-1e308, -500.0, 0.239_112_378_775_298_78, 1e-14),
        (0.0, -1100.0, 0.5, 0.0),
        (1.0, -1e5, 0.5, 0.0),
        (1.0, f64::NEG_INFINITY, 0.5, 0.0),
        (f64::NEG_INFINITY, -2000.0, 0.0, 0.0),
        (f64::INFINITY, -2000.0, 1.0, 0.0),
    ] {
        xsref::assert_close(xsf::tukeylambdacdf(x, lambda), expected, tol, (x, lambda));
    }
    // The root lies just below 1/2 + 2^-53.
    assert_eq!(xsf::tukeylambdacdf(5e-324, 1023.0), 0.5_f64.next_up());
    // 600-bit mpmath; the root lies 0.45 ulp above this float.
    assert_eq!(xsf::tukeylambdacdf(5e-324, 4_494_864_696_481_276.5), 0.999_999_999_999_842_3);
}

xsref::tests! {
    test_owens_t: "owens_t", "d_d-d", |x| xsf::owens_t(x[0], x[1]);
}

#[test]
fn test_owens_t_large_h_small_a() {
    // scipy/xsf#326, with the reference values from mpmath
    xsref::assert_cases(
        owens_t,
        1e-13,
        &[
            ((5.0, 1e-10), 5.931_152_735_254_122e-17),
            ((6.0, 1e-14), 2.423_926_559_560_457e-23),
            ((8.0, 1e-3), 2.015_542_376_282_099_7e-18),
        ],
    );
}

#[test]
fn test_owens_t_arb() {
    // Arb quadrature
    xsref::assert_cases(
        owens_t,
        2e-15,
        &[
            // a near one
            ((0.5, 0.999_995), 0.106_670_753_085_494_38),
            ((2.0, 0.999_995), 0.011_116_274_434_607_564),
        ],
    );
    xsref::assert_cases(
        owens_t,
        f64::EPSILON,
        &[
            ((3.38, 0.88), 0.000_180_916_962_710_441_95),
            ((3.39, 1.01), 0.000_174_678_133_709_357_85),
            ((35.9, 0.45), 7.636_839_945_046_017e-283),
            ((36.1, 0.01), 1.599_553_201_893_052_8e-286),
            ((2.0, 2.5), 0.011_375_064_969_885_216),
            ((1.35, 1.14), 0.041_816_763_788_471_08),
        ],
    );
}

xsref::tests! {
    test_chdtr: "chdtr", "d_d-d", |x| xsf::chdtr(x[0], x[1]);
    test_chdtrc: "chdtrc", "d_d-d", |x| xsf::chdtrc(x[0], x[1]);
    test_chdtri: "chdtri", "d_d-d", |x| xsf::chdtri(x[0], x[1]);
    test_fdtr: "fdtr", "d_d_d-d", |x| xsf::fdtr(x[0], x[1], x[2]);
    test_fdtrc: "fdtrc", "d_d_d-d", |x| xsf::fdtrc(x[0], x[1], x[2]);
}

#[test]
fn test_fdtr_fdtrc_inf() {
    for &(a, b) in &[(1.0, 1.0), (1e-300, 1e300), (1e300, 1e-300)] {
        assert_eq!(xsf::fdtr(a, b, f64::INFINITY), 1.0);
        assert_eq!(xsf::fdtrc(a, b, f64::INFINITY), 0.0);
    }
    assert!(xsf::fdtr(f64::NAN, 1.0, f64::INFINITY).is_nan());
    assert!(xsf::fdtr(1.0, f64::NAN, f64::INFINITY).is_nan());
    // huge `a` or subnormal `b`
    assert_eq!(xsf::fdtrc(1e10, 5e-324, f64::INFINITY), 0.0);
    assert_eq!(xsf::fdtr(5e-324, 5e-324, f64::INFINITY), 1.0);
    assert_eq!(xsf::fdtr(1e10, 1.0, -0.0), 0.0);
    assert_eq!(xsf::fdtr(f64::INFINITY, 1.0, 1e-310), 0.0);
    assert_eq!(xsf::fdtrc(f64::INFINITY, 1.0, 1e-310), 1.0);
}

#[test]
fn test_fdtr_fdtrc_w_near_1() {
    // reference values from mpmath
    xsref::assert_cases(fdtr, 1e-13, &[((1.38, 0.112, 5.77e62), 0.999_743_687_449_994_5)]);
    xsref::assert_cases(fdtrc, 1e-12, &[((0.00118, 1.46e11, 0.00286), 0.007_474_128_501_559_321)]);
    // `incbet` slightly exceeds 1 here (the true value is 4.6245e-10)
    let p = xsf::fdtr(458_884.656_463_958_03, 2.951_258_965_120_171e-11, 1_072.009_775_175_712_8);
    assert!((0.0..1e-9).contains(&p));
    let q =
        xsf::fdtrc(2.951_258_965_120_171e-11, 458_884.656_463_958_03, 0.000_932_827_314_784_597_3);
    assert!((0.0..1e-9).contains(&q));
}

#[test]
fn test_fdtr_fdtrc_tiny_df() {
    // reference values from mpmath; one df is tiny and the other large, so that `w` is near 1
    // but below the mean
    xsref::assert_cases(
        fdtr,
        1e-12,
        &[
            ((1e7, 0.001, 0.5), 0.003_160_968_634_795_953_3),
            ((1e7, 0.002, 1.0), 0.006_312_353_390_409_258),
        ],
    );
    // `incbet` with tiny b and x near 1, where the continued fractions are cut off (mpmath and
    // Wolfram)
    xsref::assert_cases(fdtr, 1e-14, &[((1000.0, 6.2e-10, 0.3), 6.235_420_792_551_117e-9)]);
    // inaccurate either way, but the complement would be far worse
    xsref::assert_cases(fdtr, 0.02, &[((1e16, 1e-13, 6e-14), 1.462_771_840_746_950_6e-14)]);
    xsref::assert_cases(
        fdtrc,
        1e-12,
        &[
            ((0.002, 1e7, 1.0), 0.006_312_353_390_409_258),
            ((0.00115, 731_611.0, 3.25), 0.003_276_496_748_104_418_5),
        ],
    );
}

#[test]
fn test_fdtr_fdtrc_df_below_eps() {
    // reference values from mpmath and Arb; one df is below eps times the other (see `incbet_xy`)
    xsref::assert_cases(fdtrc, 1e-14, &[((1e-300, 1.0, 1.0), 3.460_809_111_296_668e-298)]);
    xsref::assert_cases(
        fdtr,
        1e-14,
        &[
            ((1.0, 1e-300, 1.0), 3.460_809_111_296_668e-298),
            ((0.1, 1e-20, 1e10), 4.334_779_851_161_283e-19),
            ((3.0, 1e-20, 1e-3), 1.981_442_661_534_338_8e-19),
            // both df are below eps / 1000
            ((1e-200, 1e-210, 1e100), 9.999_999_999_000_001e-11),
        ],
    );
    xsref::assert_cases(
        fdtrc,
        1e-14,
        &[
            // the small result is not computed as `1 - (1 - I)`
            ((2.3e-16, 1e6, 172.0), 3.562_342_396_438_712e-15),
            ((1e-15, 100.0, 0.093_75), 1.851_593_242_835_031_3e-14),
        ],
    );
}

#[test]
fn test_fdtr_fdtrc_ax_overflow() {
    // reference values from Arb; `a x` overflows and `1 - w = b / (b + a x)` is tiny
    xsref::assert_cases(
        fdtr_fdtrc,
        1e-13,
        &[
            ((4e178, 0.006, 8e182), [0.721_727_090_722_264_3, 0.278_272_909_277_735_74]),
            ((1e308, 10.0, 2.0), [0.891_178_018_914_151_3, 0.108_821_981_085_848_76]),
            ((1e200, 1e-250, 1e200), [5.181_396_116_814_895_5e-248, 1.0]),
        ],
    );
    xsref::assert_cases(fdtrc, 1e-13, &[((1.4e13, 1.0, 1.4e306), 6.743_355_313_447_234e-154)]);
    // fdtr(inf, b, x) = Q(b/2, b / (2 x))
    xsref::assert_cases(fdtr, 1e-13, &[((f64::INFINITY, 1.0, 1.0), 0.317_310_507_862_914_1)]);
}

#[test]
fn test_fdtr_fdtrc_subnormal_1mw() {
    // reference values from Arb; `1 - w = b / (b + a x)` is subnormal or underflows
    xsref::assert_cases(
        fdtr_fdtrc,
        1e-14,
        &[
            ((2.0, 1e-278, 1e307), [6.738_527_132_910_383e-276, 1.0]),
            ((0.1, 1e-300, 1e300), [6.995_845_500_149_159e-298, 1.0]),
            ((1e8, 0.002, 1e308), [0.511_065_903_382_357_5, 0.488_934_096_617_642_5]),
            ((1.0, 1.0, 1e308), [1.0, 6.366_197_723_675_813_5e-155]),
        ],
    );
    // `b / a` underflows, but `1 - w = 1/3`
    assert_eq!(xsf::fdtr(4.0, 1e-323, 5e-324), 0.0);
}

#[test]
fn test_fdtrc_subnormal_w() {
    // reference values from Arb; `w = a x / (b + a x)` is subnormal or underflows, or `b = inf`,
    // where `fdtrc` is the chi-square survival function of `a x`
    xsref::assert_cases(
        fdtrc,
        1e-14,
        &[
            ((3.0, f64::INFINITY, 0.5), 0.682_270_330_336_212_5),
            ((1e-20, f64::INFINITY, 1.0), 2.308_381_668_776_966_3e-19),
            ((0.01, 1e300, 1e-30), 0.308_584_120_241_167_6),
            ((0.5, 1e308, 1e-8), 0.992_198_754_982_112_5),
            ((1e-10, 1e300, 1e-20), 3.459_674_209_291_373e-9),
            // `a x` is subnormal or underflows
            ((0.001, f64::INFINITY, 5e-324), 0.313_213_691_198_101_83),
            ((2.7e-185, f64::INFINITY, 3.96e-318), 1.560_528_095_486_543e-182),
            ((1e-20, f64::INFINITY, 1e-310), 3.799_845_061_018_467e-18),
        ],
    );
    xsref::assert_cases(fdtr, 1e-14, &[((0.001, f64::INFINITY, 5e-324), 0.686_786_308_801_898_2)]);
    // `a / 2` rounds; Arb gives 1.1026785e-320, i.e. 2232 times the smallest subnormal
    assert_eq!(xsf::fdtrc(1.5e-323, f64::INFINITY, 5e-324), 1.103e-320);
    // `a x` is just below `2 MIN_POSITIVE`; Arb gives 8.7427288e-321
    assert_eq!(xsf::fdtrc(2.5e-323, f64::INFINITY, 1_801_439_850_948_198.2), 8.745e-321);
    assert_eq!(xsf::fdtr(5e-324, f64::INFINITY, 1.0), 1.0);
    assert_eq!(xsf::fdtr(5e-324, f64::INFINITY, 0.0), 0.0);
    assert_eq!(xsf::fdtrc(5e-324, f64::INFINITY, 0.0), 1.0);
    // `a / 2` rounds, while `a x` is normal, or `fdtrc` is the gamma limit `Q(a / 2, t)` as `b` is
    // large; Arb gives 1.7482875e-321 and 8.7427288e-321
    assert_eq!(xsf::fdtrc(5e-324, f64::INFINITY, 1e16), 1.75e-321);
    assert_eq!(xsf::fdtrc(2.5e-323, 1e20, 1_801_439_850_948_198.2), 8.745e-321);
    for (x, q) in [(0.0, 1.0), (1e-310, 1.0), (f64::INFINITY, 0.0)] {
        assert_eq!(xsf::fdtrc(3.0, f64::INFINITY, x), q);
    }
}

#[test]
fn test_fdtr_tiny_w() {
    // `w` underflows or `a x` is subnormal, with a finite `b`, where `fdtrc = O(a)` for a tiny (or
    // subnormal) `a`, or `fdtr = O(b)` for a subnormal `b`; from Arb
    xsref::assert_cases(
        fdtrc,
        1e-14,
        &[
            ((1e-307, 1.0, 5e-324), 7.263_599_949_158_365e-305),
            ((1e-308, 1.0, 1e-320), 7.237_048_719_471_299e-306),
            ((1e-310, 1e308, 1e-310), 7.138_593_445_859_812e-308),
            ((4.4e-308, 1e308, 1e-310), 3.127_590_211_779_119_6e-305),
            ((1e-20, 1.0, 1e-320), 3.921_326_185_559_873e-18),
            ((1e-10, 1.0, 1e-320), 3.806_196_858_474_085_4e-8),
            ((6e-5, 1.0, 1e-315), 0.021_850_396_135_364_984),
            ((3e-4, 0.01, 1e-315), 0.129_668_149_313_479_72),
            ((0.01, 1e45, 1e-313), 0.973_408_713_466_907_7),
        ],
    );
    xsref::assert_cases(
        fdtr,
        1e-14,
        &[
            ((1e-10, 1.0, 1e-320), 0.999_999_961_938_031_4),
            ((6e-307, 2.5e-323, 5e-324), 4.117_213_715_343_721e-17),
        ],
    );
}

#[test]
fn test_chdtr_fdtr_subnormal() {
    // reference values from mpmath; `x / 2`, `a x` or `w = a x / (b + a x)` is subnormal and rounds
    xsref::assert_cases(
        chdtr,
        1e-14,
        &[
            ((1.0, DENORM_MIN), 1.773_504_888_603_627_3e-162),
            ((1.0, f64::from_bits(3)), 3.071_800_574_533_264_4e-162),
            ((0.5, 2.5e-322), 3.696_239_685_446_701e-81),
            ((1.0, 1e-310), 7.978_845_608_028_641e-156),
            ((0.5, 1e-310), 2.933_738_615_886_127e-78),
        ],
    );
    xsref::assert_cases(
        fdtr,
        1e-14,
        &[
            ((0.3, 1.0, 1e-320), 6.990_002_794_838_8e-49),
            ((0.3, 1e-13, 1e-320), 2.479_968_749_514_133_6e-59),
            ((0.7, 1e-10, 3e-319), 1.311_231_953_921_511_3e-118),
        ],
    );
    assert_eq!(xsf::chdtr(2.002, f64::from_bits(3)), DENORM_MIN);
    // the chi-square limit if `b = inf`
    assert_eq!(xsf::fdtr(1.0, f64::INFINITY, 1e-300), xsf::chdtr(1.0, 1e-300));
    // `x^(a / 2)` underflows, but the subnormal result does not; from mpmath
    let p = [xsf::fdtr(2.2, 1e-290, 1e-310), xsf::ncfdtr(2.2, 1e-290, 0.0, 1e-310)];
    xsref::assert_close(p, [1.082_037_389_82e-312; 2], 1e-11, (2.2, 1e-290, 1e-310));
    // `df / 2` rounds to 0
    let tiny = DENORM_MIN;
    assert_eq!(xsf::chdtr(tiny, 0.0), 0.0);
    assert_eq!(xsf::chdtrc(tiny, 0.0), 1.0);
    assert_eq!(xsf::fdtr(tiny, 2.0, 0.0), 0.0);
    assert_eq!(xsf::fdtr(tiny, 2.0, 1.0), 1.0);
    assert_eq!(xsf::fdtr(tiny, tiny, 1e-300), 0.5);
    // the limit `B / (A + B)` as `A, B -> 0`, also if neither `a x` nor `w` is subnormal, which
    // mpmath confirms for `w` near 0, 1/2 and 1
    for x in [1e-300, 1.0, 1e300] {
        assert_eq!(xsf::fdtr(3.0 * tiny, 2.0 * tiny, x), 0.4);
        assert_eq!(xsf::fdtrc(3.0 * tiny, 2.0 * tiny, x), 0.6);
    }
    assert_eq!(xsf::fdtr(3.0 * tiny, tiny, 1e308), 0.25);
    assert_eq!(xsf::fdtr(5.0 * tiny, tiny, 1e10), 1.0 / 6.0);
    assert_eq!(xsf::fdtrc(tiny, 7.0 * tiny, 0.5), 0.125);
    assert_eq!(xsf::ncfdtr(3.0 * tiny, 2.0 * tiny, 0.0, 1.0), 0.4);
    xsref::assert_cases(
        fdtrc,
        1e-15,
        &[((16.0 * tiny, f64::MIN_POSITIVE, 1e-127), 3.552_713_678_800_488_3e-15)],
    );
    // from Arb; the small `fdtr` or `fdtrc` that is `O(df)` for the subnormal `df`
    xsref::assert_cases(
        fdtr,
        1e-15,
        &[
            ((1e-300, tiny, 1.0), 4.940_656_458_412_465e-24),
            ((1e-300, tiny, 1e300), 4.940_656_458_412_465e-24),
        ],
    );
    xsref::assert_cases(
        fdtrc,
        1e-15,
        &[
            ((tiny, 1e-300, 1.0), 4.940_656_458_412_465e-24),
            ((tiny, 1e-300, 1e-10), 4.940_656_458_412_465e-24),
            ((3.0 * tiny, 1e-300, 1.0), 1.482_196_937_523_739_7e-23),
            ((tiny, 1e-18, 1.0), 4.940_656_458_412_467e-306),
            ((1e-310, 1.0, 1.0), 3.575_938_365_946_359e-308),
        ],
    );
}

#[test]
fn test_fdtr_bdtr_large_df() {
    // reference values from mpmath (see `incbet_lnpow`)
    xsref::assert_cases(fdtr, 1e-12, &[((100.0, 1e20, 0.5), 6.953_305_247_616_099e-6)]);
    xsref::assert_cases(bdtr, 1e-11, &[((3e8, 1_000_000_000, 0.3), 0.500_015_600_125_545)]);
}

#[test]
fn test_bdtr_nbdtrc_large_n() {
    // reference values from mpmath
    xsref::assert_cases(
        bdtr,
        1e-14,
        &[
            ((0.0, 1_000_000_000, 1e-10), 0.904_837_418_031_435_4),
            ((2.0, 2_000_000_000, 1e-9), 0.676_676_416_183_063_4),
        ],
    );
    xsref::assert_cases(
        nbdtrc,
        1e-14,
        &[
            ((2_000_000_000, 1, 1e-13), 0.999_800_019_998_566_7),
            ((2_000_000_000, 3, 1e-9), 0.676_676_415_371_051_7),
        ],
    );
}

#[test]
fn test_fdtr_stdtr_huge_df() {
    // reference values from mpmath (see `incbet_xy`)
    xsref::assert_cases(
        fdtr_fdtrc,
        1e-13,
        &[
            ((100.0, 1e20, 0.5), [6.953_305_247_616_099e-6, 0.999_993_046_694_752_4]),
            ((30.0, 1e20, 2.0), [0.999_079_317_603_851_4, 9.206_823_961_486_663e-4]),
            ((1e20, 30.0, 2.0), [0.989_739_572_087_657_4, 0.010_260_427_912_342_617]),
            ((3.0, 1e14, 2.0), [0.888_389_774_905_280_1, 0.111_610_225_094_719_86]),
        ],
    );

    let q = 0.001_349_898_031_630_094_6;
    xsref::assert_cases(stdtr, 1e-14, &[((1e20, -3.0), q), ((1e20, 3.0), 1.0 - q)]);
}

#[test]
fn test_fdtr_fdtrc_huge_dfn() {
    // `dfn = 1e300`, where `-ln(B(dfn / 2, dfd / 2))` cancels `dfd / 2 ln(1 - w)`; from Arb
    xsref::assert_cases(
        fdtr_fdtrc,
        1e-15,
        &[
            ((1e300, 5.0, 0.5), [0.075_235_246_146_512_18, 0.924_764_753_853_487_8]),
            ((1e300, 5.0, 2.0), [0.776_495_071_123_322_7, 0.223_504_928_876_677_3]),
            ((1e300, 0.5, 0.5), [0.153_513_595_808_322_47, 0.846_486_404_191_677_5]),
        ],
    );
}

#[test]
fn test_fdtr_huge_dfn_rounded_w() {
    // the power of the rounded `w` underflows, unlike that of `1 - (1 - w)`; from Arb
    xsref::assert_cases(
        fdtr,
        1e-13,
        &[(
            (1.440_000_000_000_000_2e19, 2.0, 0.001_666_666_666_666_666_8),
            2.650_396_553_004_479e-261,
        )],
    );
}

#[test]
fn test_fdtr_fdtrc_rounded_tail() {
    // The beta argument denominator overflows.
    assert_eq!(xsf::fdtrc(f64::MAX, f64::MAX, 0.001), 1.0);
    // Both tails round to the smallest subnormal.
    let tiny = f64::from_bits(1);
    assert_eq!(xsf::fdtr(4.0, 2.0, 2.0_f64.powi(-538)), tiny);
    assert_eq!(xsf::fdtrc(2.0, 4.0, 2.0_f64.powi(538)), tiny);
}

#[test]
fn test_fdtr_fdtrc_exact_1mw() {
    // reference values from Arb; the Beta argument (`w` for fdtr, `1 - w` for fdtrc) is in
    // (1/2, 0.95], where its complement is inexact
    xsref::assert_cases(
        fdtr,
        1e-15,
        &[
            ((1.76e5, 1e4, 1.031), 0.981_513_729_308_534_3),
            ((1.2e7, 1.1e6, 1.0042), 0.998_524_516_014_640_7),
        ],
    );
    xsref::assert_cases(
        fdtrc,
        1e-15,
        &[
            ((5.165e4, 2.308e5, 0.987), 0.971_070_538_485_072_5),
            ((2.5e6, 3.3e7, 0.9976), 0.995_187_634_483_848_4),
        ],
    );
}

#[test]
fn test_fdtr_fdtrc_near_mean() {
    // reference values from Arb, within ~3 standard deviations of the mean, where the rounding of
    // `w` would be amplified ~`dfn + dfd` times
    xsref::assert_cases(
        fdtr,
        2e-15,
        &[
            ((3.4e6, 8.9e6, 0.9987), 0.074_583_358_906_805_76),
            ((6.1e6, 7.9e5, 0.99666), 0.023_866_291_181_763_397),
        ],
    );
    xsref::assert_cases(fdtrc, 2e-15, &[((6.7e6, 3.4e6, 1.00176), 0.030_944_149_108_297_337)]);
}

xsref::tests! {
    test_fdtri: "fdtri", "d_d_d-d", |x| xsf::fdtri(x[0], x[1], x[2]);
}

#[test]
fn test_fdtri_upper_tail() {
    // Reference from Arb for the exact f64 inputs.
    xsref::assert_cases(
        fdtri,
        1e-14,
        &[
            ((1.0, 1e4, 0.9998), 13.841_345_422_947_809),
            ((3.0, 1e6, 0.51), 0.806_527_634_576_881_4),
            ((3.0, 1.2e16, 0.5), 0.788_657_961_458_446_1),
        ],
    );
    assert_eq!(xsf::fdtri(1.0, f64::INFINITY, 1.0), f64::INFINITY);
}

#[test]
fn test_fdtri_tiny_p() {
    // reference values from Arb
    xsref::assert_cases(
        fdtri,
        1e-14,
        &[
            ((10.0, 20.0, 1e-20), 4.372_813_139_522_666e-5),
            ((3.0, 4.0, 1e-15), 7.238_446_978_136_566e-11),
            ((100.0, 50.0, 1e-30), 0.061_376_206_282_273_02),
        ],
    );
}

#[test]
fn test_fdtri_small_p_large_dfn() {
    // reference values from Arb; here `incbet(dfd/2, dfn/2, 1/2) > 1 - p`
    xsref::assert_cases(
        fdtri,
        1e-14,
        &[
            ((1e4, 1e3, 1e-14), 0.710_423_069_118_838),
            ((1e4, 1.0, 1e-14), 0.016_644_796_655_940_685),
            ((1e3, 0.5, 1e-9), 0.014_226_162_949_357_642),
        ],
    );
}

#[test]
fn test_fdtri_subnormal_w() {
    // reference values from Arb; here `w = dfn x / (dfd + dfn x)` is subnormal
    xsref::assert_cases(fdtri, 1e-12, &[((1e-3, 1e3, 0.7), 1.766_205_451_397_582_4e-307)]);
    // subnormal results, to within two of their spacings
    xsref::assert_cases(fdtri, 2e-4, &[((1e-3, 1e3, 0.69), 5.612e-320)]);
    xsref::assert_cases(fdtri, 1e-7, &[((2e-3, 400.0, 0.48), 9.817_442_6e-317)]);
}

#[test]
fn test_fdtri_lgam_overflow_boundary() {
    // At equal degrees of freedom d, the variance is about 4/d. Both quantiles round to 1.
    let d = 2.557e305;
    xsref::assert_cases(fdtri, 1e-14, &[((d, d, 0.1), 1.0), ((d, d, 0.9), 1.0)]);
}

#[test]
fn test_fdtri_huge_dfn() {
    // reference values from Arb; here `w = dfn x / (dfd + dfn x)` is close to 1
    xsref::assert_cases(
        fdtri,
        1e-15,
        &[
            ((1e10, 4.0, 1e-14), 0.055_799_129_486_423_39),
            ((1e8, 10.0, 1e-20), 0.084_358_636_560_782_81),
            ((1_318_190.8, 1133.5, 4.9e-33), 0.630_147_551_837_172_9),
            ((1e6, 1e3, 1e-100), 0.439_640_524_172_038_86),
            ((1e9, 4.0, 1e-8), 0.092_868_680_485_509_71),
            ((1e9, 2.0, 1e-7), 0.062_042_067_843_321_7),
        ],
    );
}

#[test]
fn test_fdtri_tiny_dfd_p_eps() {
    // reference values from Arb; here `1 - p` rounds to `1 - 2^-53` and
    // `incbet(dfd/2, dfn/2, 1/2)` to 1
    xsref::assert_cases(
        fdtri,
        1e-14,
        &[
            ((3.0, 1e-16, 1e-16), 4.044_941_625_584_34e-16),
            ((10.0, 1e-16, 1e-16), 5.425_247_889_451_073e-16),
            ((100.0, 1e-16, 1e-16), 6.004_433_381_771_332e-16),
        ],
    );
}

#[test]
fn test_fdtri_tiny_dfd_small_p() {
    // reference values from Arb; here the rounding of `1 - p` changes p by far more than the
    // ~eps / (1 - w) lost in the other branch
    xsref::assert_cases(
        fdtri,
        1e-14,
        &[
            ((30.0, 1e-12, 1e-13), 4.415_753_830_305_983e-13),
            ((100.0, 1e-14, 1e-15), 4.639_393_680_922_096e-15),
            ((1e3, 1e-10, 1e-13), 1.097_587_864_249_657_5e-11),
            ((1e4, 1e-9, 1e-12), 1.103_072_688_087_557_6e-10),
        ],
    );
}

xsref::tests! {
    test_gdtr: "gdtr", "d_d_d-d", |x| xsf::gdtr(x[0], x[1], x[2]);
    test_gdtrc: "gdtrc", "d_d_d-d", |x| xsf::gdtrc(x[0], x[1], x[2]);
    test_pdtr: "pdtr", "d_d-d", |x| xsf::pdtr(x[0], x[1]);
    test_pdtrc: "pdtrc", "d_d-d", |x| xsf::pdtrc(x[0], x[1]);
    test_pdtri: "pdtri", "p_d-d", |x| xsf::pdtri(x[0] as i32, x[1]);
    test_bdtr: "bdtr", "d_p_d-d", |x| xsf::bdtr(x[0], x[1] as i32, x[2]);
}

#[test]
fn test_domain_ends() {
    // NaN only outside the domain, like the other inverses
    assert_eq!(xsf::fdtri(3.0, 7.5, 0.0), 0.0);
    assert_eq!(xsf::pdtri(3, 1.0), 0.0);
}

#[test]
fn test_poisson_zero_count() {
    let minsub = DENORM_MIN;
    let p = 0.367_879_441_171_442_33;
    xsref::assert_close(xsf::pdtr(0.0, 1.0), p, f64::EPSILON, (0.0, 1.0));
    assert_eq!(xsf::pdtrc(0.0, minsub), minsub);
    assert_eq!(xsf::pdtrc(0.5, minsub), minsub);

    let m = xsf::pdtri(0, 0.05);
    xsref::assert_close(xsf::pdtr(0.0, m), 0.05, f64::EPSILON, (0.0, m));
}

#[test]
fn test_pdtr_subnormal_tail() {
    // Arb at 256 bits, rounded to f64.
    assert_eq!(xsf::pdtr(0.0, 730.0), 9.226_315e-318);
    assert_eq!(xsf::pdtr(1.0, 730.0), 6.744_435_22e-315);
    assert_eq!(xsf::pdtr(1.0, 744.5), 3.47e-321);
    assert_eq!(xsf::pdtr(0.0, 2000.0), 0.0);
    assert_eq!(xsf::gammaincc(0.25, 750.0), 0.0);

    for m in [730.0, 744.5] {
        let tails = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0].map(|k| xsf::pdtr(k, m));
        assert!(tails.windows(2).all(|pair| pair[0] <= pair[1]));
    }
}

#[test]
fn test_pdtri_k_max() {
    // `k + 1` overflows `int` in xsf; the median of Gamma(k + 1), from mpmath
    xsref::assert_close(xsf::pdtri(i32::MAX, 0.5), 2_147_483_647.666_666_7, 1e-15, (i32::MAX, 0.5));
}

#[test]
fn test_bdtri_small_y() {
    // mpmath: the p for which bdtr(96, 191, p) == 2.1e-22
    xsref::assert_cases(
        bdtri,
        1e-14,
        &[
            ((96.0, 191, 2.1e-22), 0.814_406_563_996_110_7),
            // Arb at the exact f64 inputs.
            ((0.0, 1_000_000, 0.01), 4.605_159_582_208_148e-6),
            ((2.0, 1_000_000, 0.01), 8.405_919_990_906_042e-6),
        ],
    );
}

xsref::tests! {
    test_bdtrc: "bdtrc", "d_p_d-d", |x| xsf::bdtrc(x[0], x[1] as i32, x[2]);
    test_bdtri: "bdtri", "d_p_d-d", |x| xsf::bdtri(x[0], x[1] as i32, x[2]);
}

#[test]
fn test_poisson_binom_smoke() {
    // Subset of xsf's `test_poisson_binom.cpp`
    // np.linspace(1e-5, 1 - 1e-5, 51)
    let p: Vec<f64> = (0..51)
        .map(|i| 1e-5 + f64::from(i) * (1.0 - 2e-5) / 50.0)
        .collect();

    let pmf = xsf::poisson_binom_pmf_all(&p);
    let cdf = xsf::poisson_binom_cdf_all(&p);

    xsref::assert_cases(
        |k: usize| pmf[k],
        1e-8,
        &[
            (0, 3.428_603_61e-26),
            (7, 2.575_893_01e-11),
            (14, 4.150_992_19e-5),
            (21, 4.122_831_29e-2),
            (25, 1.357_810_59e-1),
            (26, 1.357_810_59e-1),
            (44, 2.575_893_01e-11),
            (51, 3.428_603_61e-26),
        ],
    );

    xsref::assert_close_atol([cdf[25], cdf[51]], [0.5, 1.0], 0.0, 1e-15, [25, 51]);
}

#[test]
fn test_poisson_binom_cdf() {
    // SciPy's `poisson_binom_cdf` docstring example
    let p = [0.2, 0.4, 0.6];
    assert_eq!(xsf::poisson_binom_cdf(-1, p), 0.0);
    xsref::assert_cases(
        |k| xsf::poisson_binom_cdf(k, p),
        1e-15,
        &[(0, 0.192), (1, 0.656), (2, 0.952), (3, 1.0), (4, 1.0)],
    );
}

#[test]
fn test_wilcoxon() {
    // Subset of xsf's `test_wilcoxon.cpp`
    assert_eq!(xsf::wilcoxon_pmf_all(0), [1.0]);
    assert_eq!(xsf::wilcoxon_pmf_all(2), [0.25; 4]);
    assert_eq!(
        xsf::wilcoxon_pmf_all(5),
        [
            0.03125, 0.03125, 0.03125, 0.0625, 0.0625, 0.09375, 0.09375, 0.09375, 0.09375, 0.09375,
            0.09375, 0.0625, 0.0625, 0.03125, 0.03125, 0.03125,
        ]
    );
    assert_eq!(xsf::wilcoxon_cdf_all(3), [0.125, 0.25, 0.375, 0.625, 0.75, 0.875, 1.0]);

    let pmf = xsf::wilcoxon_pmf_all(3);
    assert_eq!(xsf::wilcoxon_pmf(3.0, &pmf), 0.25);
    assert_eq!(xsf::wilcoxon_pmf(-1.0, &pmf), 0.0);
    assert_eq!(xsf::wilcoxon_pmf(7.0, &pmf), 0.0);
    assert!(xsf::wilcoxon_pmf(f64::NAN, &pmf).is_nan());

    let cdf = xsf::wilcoxon_cdf_all(5);
    let k = [-1.0, -0.5, 5.0, 7.9, 9.0, 15.0, f64::INFINITY];
    assert_eq!(
        k.map(|k| xsf::wilcoxon_cdf(k, &cdf)),
        [0.0, 0.03125, 0.3125, 0.5, 0.6875, 1.0, 1.0]
    );
    assert_eq!(
        k.map(|k| xsf::wilcoxon_sf(k, &cdf)),
        [1.0, 1.0, 0.78125, 0.59375, 0.40625, 0.03125, 0.0]
    );
    assert_eq!(xsf::wilcoxon_sf(f64::NEG_INFINITY, &cdf), 1.0);
    assert_eq!(xsf::wilcoxon_sf(0.0, []), 1.0);
    assert!(xsf::wilcoxon_cdf(f64::NAN, &cdf).is_nan());
    assert!(xsf::wilcoxon_sf(f64::NAN, &cdf).is_nan());
}

#[test]
fn test_wilcoxon_sf_upper_tail() {
    let cdf = xsf::wilcoxon_cdf_all(101);
    // Exact counts out of 2^101 sign patterns. Half have a sum of at least 2576.
    let p = 2.0_f64.powi(-101);
    assert_eq!(
        [2576.0, 5101.0, 5148.0, 5151.0].map(|k| xsf::wilcoxon_sf(k, &cdf)),
        [0.5, 31583.0 * p, 5.0 * p, p]
    );
}

xsref::tests! {
    test_nbdtr: "nbdtr", "p_p_d-d", |x| xsf::nbdtr(x[0] as i32, x[1] as i32, x[2]);
    test_nbdtrc: "nbdtrc", "p_p_d-d", |x| xsf::nbdtrc(x[0] as i32, x[1] as i32, x[2]);
}

#[test]
fn test_cdf_cvm_inf_smoke() {
    assert!(xsf::cdf_cvm_inf(f64::NAN).is_nan());
    xsref::assert_close_atol(xsf::cdf_cvm_inf(-1.0), 0.0, 0.0, f64::EPSILON, -1.0);

    // reference value from Arb (python-flint) and mpmath
    xsref::assert_cases(xsf::cdf_cvm_inf, 4e-15, &[(0.5, 0.960_166_782_434_392_4)]);
}

#[test]
fn test_cdf_cvm_inf_near_1() {
    // reference values from mpmath (the series summed to convergence)
    xsref::assert_cases(
        xsf::cdf_cvm_inf,
        4e-15,
        &[
            (1.49, 0.999_817_995_788_864_9),
            (3.0, 0.999_999_924_322_565_5),
            (4.0, 0.999_999_999_526_554_7),
            (6.0, 0.999_999_999_999_979_9),
            (7.0, 0.999_999_999_999_999_9),
        ],
    );
}

#[test]
fn test_cdf_cvm_smoke() {
    const N: i32 = 10;
    let lower = 1.0 / (12.0 * f64::from(N));
    let upper = f64::from(N) / 3.0;

    let x = [lower, upper];
    xsref::assert_close_atol(x.map(|x| xsf::cdf_cvm(x, N)), [0.0, 1.0], 0.0, f64::EPSILON, (x, N));

    // reference value from mpmath (the series of Csorgo and Faraway (1996) summed to convergence)
    xsref::assert_cases(cdf_cvm, 4e-15, &[((0.5, N), 0.962_304_211_246_718_8)]);
}

#[test]
fn test_cdf_cvm_finite_n() {
    // reference values from mpmath (the series of Csorgo and Faraway (1996) summed to convergence)
    xsref::assert_cases(
        cdf_cvm,
        4e-15,
        &[
            ((0.3, 50), 0.864_968_825_999_295_4),
            ((1.0, 100), 0.997_617_780_218_287_6),
            ((1.5, 10), 0.999_963_160_218_789_8),
            ((2.0, 30), 0.999_993_433_827_002_8),
        ],
    );
}

#[test]
fn test_cdf_cvm_nonfinite() {
    xsref::assert_cases(xsf::cdf_cvm_inf, 0.0, &[(f64::INFINITY, 1.0), (1e308, 1.0)]);
    for n in [-1, 10] {
        assert_eq!(xsf::cdf_cvm(f64::INFINITY, n), 1.0);
        assert!(xsf::cdf_cvm(f64::NAN, n).is_nan());
    }
    assert_eq!(xsf::cdf_cvm(1e4, 1_000_000), 1.0);
    // around where `cdf_cvm_inf` reaches 1; mpmath gives 1 - 3e-18 and 1 - 9e-19
    xsref::assert_cases(cdf_cvm, 4e-15, &[((7.75, 10_000), 1.0)]);
    xsref::assert_cases(cdf_cvm, 0.0, &[((8.0, 10_000), 1.0), ((1e8, 1_000_000_000), 1.0)]);
}

#[test]
fn test_ndtr_special_values() {
    xsref::assert_cases(
        xsf::ndtr,
        0.0,
        &[
            // NaN and infinite tails.
            (f64::NAN, f64::NAN),
            (f64::NEG_INFINITY, 0.0),
            (f64::INFINITY, 1.0),
            // Symmetry at zero.
            (-0.0, 0.5),
            (0.0, 0.5),
        ],
    );
}

#[test]
fn test_log_ndtr_special_values() {
    xsref::assert_cases(
        xsf::log_ndtr,
        0.0,
        &[
            // NaN and infinite tails.
            (f64::NAN, f64::NAN),
            (f64::NEG_INFINITY, f64::NEG_INFINITY),
            // Preserve the upper-tail -0.0 convention used by SciPy 1.18.1.
            (f64::INFINITY, -0.0),
            // Log of the midpoint probability.
            (-0.0, -LN_2),
            (0.0, -LN_2),
        ],
    );
}

#[test]
fn test_ndtri_special_values() {
    assert_inverse_probability(
        xsf::ndtri,
        4.0 * f64::EPSILON,
        &[
            // Interior neighbours from sqrt(2) * erfinv(2*p - 1) in mpmath.
            (DENORM_MIN, -38.467_405_617_144_344),
            (ONE_BELOW, 8.209_536_151_601_387),
        ],
    );
}

#[test]
fn test_stdtri_special_values() {
    assert_inverse_probability(
        |p| xsf::stdtri(2.0, p),
        4.0 * f64::EPSILON,
        &[
            // Support endpoints. SciPy 1.18.1 stdtrit(2, 0) returns +inf.
            (0.0, f64::NEG_INFINITY),
            (1.0, f64::INFINITY),
            // Interior neighbours from (2*p - 1)/sqrt(2*p*(1 - p)) in mpmath.
            (DENORM_MIN, -3.181_212_452_095_196_4e161),
            (ONE_BELOW, 67_108_863.999_999_985),
        ],
    );
}

#[test]
fn test_fdtri_special_values() {
    assert_inverse_probability(
        |p| xsf::fdtri(2.0, 2.0, p),
        0.0,
        &[
            // Support endpoints.
            (0.0, 0.0),
            (1.0, f64::INFINITY),
            // Interior neighbours from p/(1 - p), rounded to f64.
            (DENORM_MIN, DENORM_MIN),
            (ONE_BELOW, ONE_BELOW / (1.0 - ONE_BELOW)),
        ],
    );
}

#[test]
fn test_nbdtri_large_k() {
    // Arb at the exact f64 inputs.
    xsref::assert_cases(
        |p| xsf::nbdtri(1_000_000, 2, p),
        1e-14,
        &[(0.51, 1.710_469_044_784_460_8e-6)],
    );
}

#[test]
fn test_large_count_quantiles_at_median() {
    let p = 0.5_f64.next_up();
    assert!(xsf::bdtri(2.0, 100_000, 0.5) >= xsf::bdtri(2.0, 100_000, p));
    assert!(xsf::nbdtri(1_000_000, 3, 0.5) <= xsf::nbdtri(1_000_000, 3, p));
    assert!(xsf::fdtri(3.0, 1e6, 0.5) <= xsf::fdtri(3.0, 1e6, p));
}

#[test]
fn test_nbdtri_special_values() {
    assert_inverse_probability(
        |p| xsf::nbdtri(0, 1, p),
        0.0,
        &[
            // Endpoints of the success probability.
            (0.0, 0.0),
            (1.0, 1.0),
            // Interior neighbours: one success with no failures has probability p.
            (DENORM_MIN, DENORM_MIN),
            (ONE_BELOW, ONE_BELOW),
        ],
    );
}
