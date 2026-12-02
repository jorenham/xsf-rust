use core::f64::consts::{FRAC_PI_4, PI};

use num_complex::c64;
use xsf::expintx;
use xsref::np_assert_allclose;

xsref::tests! {
    test_exp1_f64: "exp1", "d-d", |x| xsf::exp1(x[0]);
    test_exp1_c64: "exp1", "cd-cd", |x| xsf::exp1(c64(x[0], x[1]));
    test_expi_f64: "expi", "d-d", |x| xsf::expi(x[0]);
    test_expi_c64: "expi", "cd-cd", |x| xsf::expi(c64(x[0], x[1]));
    test_scaled_exp1_f64: "scaled_exp1", "d-d", |x| xsf::scaled_exp1(x[0]);
}

#[test]
fn test_expintx_values() {
    // Arb exp(x) * expint(nu, x), evaluated at the exact binary64 inputs.
    let below_one = 1.0 - f64::EPSILON / 2.0;
    let above_one = 1.0 + f64::EPSILON;
    for (nu, x, expected) in [
        (-4.25, 0.625, 775.588_862_890_869_8),
        (-4.25, 5.5, 0.447_329_533_951_757_3),
        (-0.999, 1e-150, 7.076_467_674_993_274e299),
        (-1e-16, 1e-300, 1.000_000_000_000_069e300),
        (0.0, 0.5, 2.0),
        (0.0, 2.0, 0.5),
        (0.499, 1e-320, 3.695_946_597_067_393_6e160),
        (0.5, f64::from_bits(1), 7.974_117_080_030_036e161),
        (0.999, 1e-300, 994.112_589_922_545_1),
        (below_one, 1e-300, 690.198_312_233_338_6),
        (above_one, 1e-300, 690.198_312_233_259_3),
        (1.001, 1e-300, 498.522_977_092_898_5),
        (1.0, 1.0, 0.596_347_362_323_194_1),
        (1.0, 1000.0, 0.000_999_001_994_023_880_8),
        (1.5, 1e300, 1e-300),
        (1.999, 1.0, 0.403_790_365_847_193_5),
        (2.0, 0.5, 0.538_544_683_758_134_8),
        (2.001, 1.0, 0.403_514_991_320_278_5),
        (4.501, 1.001, 0.210_629_607_416_923_53),
        (1000.0, 1.5, 0.000_999_498_750_631_068_4),
        (-999.5, 1000.0, 0.039_798_300_323_997_14),
        (-999.5, 1001.0, 0.038_798_713_465_074_46),
        (-1000.0, 1100.0, 0.009_217_635_943_789_763),
    ] {
        let got = expintx(nu, x);
        assert!((got / expected - 1.0).abs() <= 2e-15, "nu={nu}, x={x}: {got} != {expected}");
    }
}

#[test]
fn test_expintx_special_values() {
    let inf = f64::INFINITY;
    let nan = f64::NAN;
    for (nu, x) in [(1.0, -0.5), (1.0, -inf), (nan, 0.0), (nan, inf), (2.0, nan)] {
        assert!(expintx(nu, x).is_nan());
    }
    for (nu, x, expected) in [
        (2.5, -0.0, 2.0 / 3.0),
        (2.0, 0.0, 1.0),
        (1.0, 0.0, inf),
        (-2.0, 0.0, inf),
        (1.5, f64::from_bits(1), 2.0),
        (1e308, 1e308, 5e-309),
        (-0.5, 1e-208, inf),
        (-2.0, inf, 0.0),
        (inf, 0.0, 0.0),
        (inf, 1.0, 0.0),
        (-inf, 1.0, inf),
        (-inf, inf, 0.0),
    ] {
        assert_eq!(expintx(nu, x).to_bits(), expected.to_bits(), "nu={nu}, x={x}");
    }
}

#[test]
fn test_exp1_c64_negative_real_cut() {
    // the sign of `Im z` picks the side of the cut, also for `|z| >= 40` (continued fraction)
    for x in [-39.0, -40.0, -100.0] {
        for y in [0.0, -0.0] {
            assert_eq!(xsf::exp1(c64(x, y)).im, -core::f64::consts::PI.copysign(y));
        }
    }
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
        for (y, im) in [(-y, im), (y, -im)] {
            np_assert_allclose!([xsf::exp1(c64(x, y)).im], [im], rtol = 1e-15);
        }
    }
}

#[test]
fn test_exp1_c64_near_negative_real_cut_exp_overflow() {
    // `exp(710)` overflows, but E1 does not, on both sides of `|Im z| = 1` (Arb)
    let below_one = f64::from_bits(1.0_f64.to_bits() - 1);
    for (x, y, re, im) in [
        (-710.0, 0.75, -2.307_759_350_779_169_3e305, 2.145_345_040_598_677_4e305),
        (-709.8, below_one, -1.397_299_739_654_388e305, 2.169_427_256_952_295e305),
        (-709.8, 1.0, -1.397_299_739_654_387_9e305, 2.169_427_256_952_295_3e305),
    ] {
        for (y, im) in [(y, im), (-y, -im)] {
            let res = xsf::exp1(c64(x, y));
            np_assert_allclose!([res.re, res.im], [re, im], rtol = 1e-15);
        }
    }
    for (y, im) in [(0.0, -PI), (-0.0, PI)] {
        assert_eq!(xsf::exp1(c64(-710.0, y)).im, im);
    }
    // `y / x` is subnormal (Arb)
    for (x, y, im) in [
        (-750.0, 1.48e-321, 100.780_067_417_471_7),
        (-716.35, 1.48e-321, -3.141_592_653_589_528_4),
        (-710.0, 5e-310, -3.141_435_330_014_711_5),
        (-1417.0, 3.152_929_657_504_704e-305, 5.528_728_815_880_115e307),
    ] {
        for (y, im) in [(y, im), (-y, -im)] {
            np_assert_allclose!([xsf::exp1(c64(x, y)).im], [im], rtol = 1e-15);
        }
    }
}

#[test]
fn test_exp1_below_twice_maxlog_subnormal_fraction() {
    // `1 / z` is subnormal, so rotating it before `exp(-x)` loses the real part (mpmath; the subnormal costs bits)
    let res = xsf::exp1(c64(-1_419.565_425_786_768, 1.241_672_507_613_542e308));
    np_assert_allclose!([res.re], [6.731_329_597_421_645e291], rtol = 2e-15);
    assert_eq!(res.im, f64::NEG_INFINITY);
}

#[test]
fn test_expi_exp1_beyond_exp_overflow() {
    // `exp(712)` overflows, but `Ei(712)` and `E1(-712 + i)` do not (Arb)
    np_assert_allclose!([xsf::expi(712.0)], [2.321_680_084_105_211_5e306], rtol = 1e-15);
    for (x, y, re, im) in [
        (-712.0, 1.0, -1.257_154_343_466_966_8e306, 1.951_858_270_179_216_4e306),
        (-716.6, 3.0 * FRAC_PI_4, 1.617_350_753_780_958_3e308, 1.628_036_603_138_279_5e308),
    ] {
        for (y, im) in [(y, im), (-y, -im)] {
            let res = xsf::exp1(c64(x, y));
            np_assert_allclose!([res.re, res.im], [re, im], rtol = 1e-15);
        }
    }
}
