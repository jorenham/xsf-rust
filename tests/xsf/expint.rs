use core::f64::consts::{FRAC_PI_4, PI};

use num_complex::{Complex, c64};
use xsf::{expn, scaled_expn};

use crate::DENORM_MIN;

xsref::tests! {
    test_exp1_f64: "exp1", "d-d", |x| xsf::exp1(x[0]);
    test_exp1_c64: "exp1", "cd-cd", |x| xsf::exp1(c64(x[0], x[1]));
    test_expi_f64: "expi", "d-d", |x| xsf::expi(x[0]);
    test_expi_c64: "expi", "cd-cd", |x| xsf::expi(c64(x[0], x[1]));
    test_scaled_exp1_f64: "scaled_exp1", "d-d", |x| xsf::scaled_exp1(x[0]);
}

#[test]
fn test_expi_near_zero() {
    // Arb Ei at the exact binary64 inputs, including the float nearest the zero.
    xsref::assert_cases(
        xsf::expi,
        5e-16,
        &[
            (0.37, -0.009_790_148_500_068_083),
            (0.372_507_410_781_366_6, -5.119_698_936_555_685e-17),
            (0.38, 0.029_011_221_419_283_04),
        ],
    );
    let z = c64(0.37, 0.001);
    xsref::assert_close(
        xsf::expi(z),
        c64(-0.009_786_817_349_013_313, 0.003_912_789_601_644_976),
        5e-16,
        z,
    );
}

#[test]
fn test_exp1_below_one() {
    // mpmath, where the power series partly cancels with -gamma - log(x), and for a tiny x
    let cases =
        [(0.976_056_815_098_759_7, 0.228_407_326_515_427_03), (1e-154, 354.020_888_656_181_5)];
    xsref::assert_cases(xsf::exp1, 4.0 * f64::EPSILON, &cases);
}

#[test]
fn test_scaled_exp1_cancelling_range() {
    // Arb x e^x E_1(x), where `-γ - ln(x)` nearly cancels with the series
    xsref::assert_cases(
        xsf::scaled_exp1,
        5e-16,
        &[
            (0.888, 0.573_344_935_376_319_8),
            (0.902, 0.576_385_601_196_441_8),
            (0.936, 0.583_565_274_795_896_7),
        ],
    );
}

#[test]
fn test_exp1_c64_cancelling_range() {
    // Arb, where the series nearly cancels with `-γ - ln(z)`
    let got = xsf::exp1(Complex::new(0.902, 0.0));
    xsref::assert_close(got.re, 0.259_282_355_135_032_7, 5e-16, 0.902);
}

#[test]
fn test_expn_real_order() {
    let expn = |(nu, x): (f64, f64)| expn(nu, x);
    // Arb expint at the exact binary64 inputs.
    xsref::assert_cases(
        expn,
        2e-15,
        &[
            ((-4.25, 0.625), 415.142_802_694_386_26),
            ((4.501, 1.001), 0.077_408_854_698_667_4),
            ((1e3, DENORM_MIN), 0.001_001_001_001_001_001),
            ((-182.0, 5.0), 8.113_543_971_230_344e205),
            ((-2.4e3, 900.0), 1.422_882_411_241_720_2e-21),
        ],
    );
    xsref::assert_cases(expn, 0.0, &[((190.0, 738.3), DENORM_MIN), ((-3.7e3, 1.8e3), 0.0)]);
}

#[test]
fn test_expn_integer_literal() {
    assert_eq!(expn(2, 0.5).to_bits(), expn(2_u32, 0.5).to_bits());
    assert_eq!(scaled_expn(2, 0.5).to_bits(), scaled_expn(2.0, 0.5).to_bits());
}

#[test]
fn test_scaled_expn_values() {
    // Arb x * exp(x) * expint(nu, x), evaluated at the exact binary64 inputs.
    xsref::assert_cases(
        |(nu, x): (f64, f64)| scaled_expn(nu, x),
        2e-15,
        &[
            ((-4.25, 0.625), 484.743_039_306_793_66),
            ((-4.25, 5.5), 2.460_312_436_734_665),
            ((-0.999, 1e-150), 7.076_467_674_993_274e149),
            ((-0.5, 1e-208), 8.862_269_254_527_58e103),
            ((-1e-16, 1e-300), 1.000_000_000_000_069),
            ((0.0, 0.5), 1.0),
            ((0.0, 2.0), 1.0),
            ((0.499, 1e-320), 3.695_905_450_769_115e-160),
            ((0.5, DENORM_MIN), 3.939_737_305_158_755e-162),
            ((0.999, 1e-300), 9.941_125_899_225_451e-298),
            ((1.001, 1e-300), 4.985_229_770_928_985e-298),
            ((1.0, 1.0), 0.596_347_362_323_194_1),
            ((1.0, 1000.0), 0.999_001_994_023_880_7),
            ((1.5, 1e300), 1.0),
            ((1.999, 1.0), 0.403_790_365_847_193_5),
            ((2.0, 0.5), 0.269_272_341_879_067_4),
            ((2.001, 1.0), 0.403_514_991_320_278_5),
            ((4.501, 1.001), 0.210_840_237_024_340_43),
            ((1000.0, 1.5), 0.001_499_248_125_946_602_7),
            ((-999.5, 1000.0), 39.798_300_323_997_15),
            ((-999.5, 1001.0), 38.837_512_178_539_534),
            ((-1000.0, 1100.0), 10.139_399_538_168_739),
            ((-9_999_999_998.0, 1e10), 125_330.080_411_794_13),
        ],
    );
}

#[test]
fn test_scaled_expn_special_values() {
    let inf = f64::INFINITY;
    let nan = f64::NAN;
    let scaled_expn = |(nu, x): (f64, f64)| scaled_expn(nu, x);
    xsref::assert_nan(scaled_expn, &[(1.0, -0.5), (1.0, -inf), (nan, 0.0), (nan, inf), (2.0, nan)]);
    xsref::assert_cases(
        scaled_expn,
        0.0,
        &[
            ((2.5, -0.0), 0.0),
            ((1.0, 0.0), 0.0),
            ((0.5, 0.0), 0.0),
            ((0.0, 0.0), 1.0),
            ((-2.0, 0.0), inf),
            ((1.5, DENORM_MIN), 2.0 * DENORM_MIN),
            ((1e308, 1e308), 0.5),
            ((-2.0, 1e-200), inf),
            ((-2.0, inf), 1.0),
            ((inf, 0.0), 0.0),
            ((inf, 1.0), 0.0),
            ((-inf, 1.0), inf),
            ((-inf, inf), 1.0),
        ],
    );
}

#[test]
fn test_exp1_c64_series_cancellation() {
    // Regression test: the power series was used for all abs(z) < 5, where it cancels by about
    // exp(abs(z) + Re z)
    xsref::assert_cases(
        xsf::exp1,
        1e-14,
        &[
            (c64(4.99, 0.0), c64(0.001_161_852_674_105_800_2, 0.0)),
            (c64(4.9, 0.01), c64(0.001_291_391_871_122_486_2, -1.519_673_054_612_154_9e-5)),
            (c64(3.5, 2.5), c64(-0.005_933_861_444_517_505, -0.000_658_946_009_220_895)),
        ],
    );
}

#[test]
fn test_exp1_c64_right_half_disk() {
    // Arb expint(1, z)
    xsref::assert_cases(
        xsf::exp1,
        1e-15,
        &[
            (c64(4.907, 0.0), c64(0.001_280_890_089_076_766_2, 0.0)),
            (c64(4.5, 1.0), c64(0.000_759_999_464_061_240_8, -0.001_888_350_870_931_470_6)),
            (c64(4.0, -2.5), c64(-0.003_289_704_615_973_005_3, 0.000_526_397_050_566_483_7)),
            (c64(2.0, 3.5), c64(-0.009_054_260_149_826_864, 0.027_919_800_606_822_774)),
        ],
    );
}

/// `exp1(z)` as `[re, im]`, to check each part on its own
fn exp1_parts(z: Complex<f64>) -> [f64; 2] {
    let w = xsf::exp1(z);
    [w.re, w.im]
}

#[test]
fn test_exp1_c64_negative_real_cut() {
    // the sign of `Im z` picks the side of the cut, also for `|z| >= 40` (continued fraction)
    xsref::assert_cases(
        |z| xsf::exp1(z).im,
        0.0,
        &[
            (c64(-39.0, 0.0), -PI),
            (c64(-39.0, -0.0), PI),
            (c64(-40.0, 0.0), -PI),
            (c64(-40.0, -0.0), PI),
            (c64(-100.0, 0.0), -PI),
            (c64(-100.0, -0.0), PI),
        ],
    );
}

#[test]
fn test_exp1_c64_near_negative_real_cut() {
    // and just off it (mpmath)
    for (x, y, im) in [
        (-40.0, 1e-30, 3.141_592_653_589_787_3),
        (-40.0, 1e-10, -588_460.025_499_896_4),
        (-45.0, 1e-17, -4.621_578_692_518_006),
        (-100.0, 1e-50, 3.141_592_650_901_676_3),
        (-39.999_999_999_999_99, 1e-6, -5_884_631_667.782_933),
        (-40.125, 0.24, -1_580_841_922_636_904.8),
        (-40.0, 0.99, -4_961_908_935_273_592.0),
    ] {
        for (z, im) in [(c64(x, -y), im), (c64(x, y), -im)] {
            xsref::assert_close(xsf::exp1(z).im, im, 1e-15, z);
        }
    }
}

#[test]
fn test_exp1_c64_near_negative_real_cut_exp_overflow() {
    // `exp(710)` overflows, but E1 does not, on both sides of `|Im z| = 1` (Arb)
    let below_one = 1.0_f64.next_down();
    for (x, y, re, im) in [
        (-710.0, 0.75, -2.307_759_350_779_169_3e305, 2.145_345_040_598_677_4e305),
        (-709.8, below_one, -1.397_299_739_654_388e305, 2.169_427_256_952_295e305),
        (-709.8, 1.0, -1.397_299_739_654_387_9e305, 2.169_427_256_952_295_3e305),
    ] {
        for (z, im) in [(c64(x, y), im), (c64(x, -y), -im)] {
            xsref::assert_close(exp1_parts(z), [re, im], 1e-15, z);
        }
    }
    xsref::assert_cases(
        |z| xsf::exp1(z).im,
        0.0,
        &[(c64(-710.0, 0.0), -PI), (c64(-710.0, -0.0), PI)],
    );
    // `y / x` is subnormal (Arb)
    for (x, y, im) in [
        (-750.0, 1.48e-321, 100.780_067_417_471_7),
        (-716.35, 1.48e-321, -3.141_592_653_589_528_4),
        (-710.0, 5e-310, -3.141_435_330_014_711_5),
        (-1417.0, 3.152_929_657_504_704e-305, 5.528_728_815_880_115e307),
    ] {
        for (z, im) in [(c64(x, y), im), (c64(x, -y), -im)] {
            xsref::assert_close(xsf::exp1(z).im, im, 1e-15, z);
        }
    }
}

#[test]
fn test_exp1_below_twice_maxlog_subnormal_fraction() {
    // `1 / z` is subnormal, so rotating it before `exp(-x)` loses the real part (mpmath; the subnormal costs bits)
    let z = c64(-1_419.565_425_786_768, 1.241_672_507_613_542e308);
    xsref::assert_close(exp1_parts(z), [6.731_329_597_421_645e291, f64::NEG_INFINITY], 2e-15, z);
}

#[test]
fn test_expi_exp1_beyond_exp_overflow() {
    // `exp(712)` overflows, but `Ei(712)` and `E1(-712 + i)` do not (Arb)
    xsref::assert_close(xsf::expi(712.0), 2.321_680_084_105_211_5e306, 1e-15, 712.0);
    for (x, y, re, im) in [
        (-712.0, 1.0, -1.257_154_343_466_966_8e306, 1.951_858_270_179_216_4e306),
        (-716.6, 3.0 * FRAC_PI_4, 1.617_350_753_780_958_3e308, 1.628_036_603_138_279_5e308),
    ] {
        for (z, im) in [(c64(x, y), im), (c64(x, -y), -im)] {
            xsref::assert_close(exp1_parts(z), [re, im], 1e-15, z);
        }
    }
}
