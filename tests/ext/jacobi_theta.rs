use core::f64::consts::{FRAC_PI_4, PI};

use num_complex::Complex64;
use xsf::jacobi_theta;
use xsref::np_assert_allclose;

macro_rules! theta {
    ($j:expr, $z:expr, $q:expr) => {
        match $j {
            1 => jacobi_theta::<1, _>($z, $q),
            2 => jacobi_theta::<2, _>($z, $q),
            3 => jacobi_theta::<3, _>($z, $q),
            4 => jacobi_theta::<4, _>($z, $q),
            _ => unreachable!(),
        }
    };
}

#[test]
fn jacobi_theta_real_arb() {
    for (j, z, q, expected) in [
        (1, 0.375, 0.25, 0.438_567_009_063_814_96),
        (2, 0.375, 0.25, 1.353_943_986_339_306_3),
        (3, 0.375, -0.25, 0.634_712_992_074_520_6),
        (4, 0.375, -0.25, 1.366_392_275_779_534_8),
        (3, 0.001, 1.0 - 1e-6, 652.049_495_195_007),
        (4, 0.001, -(1.0 - 1e-6), 652.049_495_195_007),
        (2, 1e25, 0.9, 2.190_678_044_707_923_7),
        (1, PI, 0.75, 1.665_425_471_299_741_2e-18),
    ] {
        np_assert_allclose!([theta!(j, z, q)], [expected], rtol = 2e-14);
    }
}

#[test]
fn jacobi_theta_complex_arb() {
    let c = Complex64::new;
    let near_one = 1.0 - 1e-6;
    for (j, expected) in [(3, 2e-20), (4, -2e-20)] {
        let value = theta!(j, c(0.0, 0.0), c(1e-20, 1e-20));
        np_assert_allclose!([value.im], [expected], rtol = 1e-15);
    }
    for (j, z, q, expected, rtol) in [
        (
            1,
            c(0.375, 0.0),
            c(-0.25, 0.0),
            c(0.310_113_706_113_725_63, 0.310_113_706_113_725_63),
            2e-15,
        ),
        (
            2,
            c(0.125, 0.375),
            c(0.25, -0.125),
            c(1.566_036_351_544_489_7, -0.431_435_385_299_534_1),
            2e-15,
        ),
        (
            4,
            c(0.125, 0.375),
            c(0.25, -0.125),
            c(0.404_605_116_113_256_2, 0.394_530_533_343_734_7),
            2e-15,
        ),
        (
            1,
            c(0.125, 13.0),
            c(0.5, 0.25),
            c(-2.976_283_638_299_945e125, -1.770_190_994_622_566e126),
            2e-13,
        ),
        (
            3,
            c(1.0, 700.0),
            c(1e-320, 0.0),
            c(-4.280_716_110_789_671_6e287, -9.353_535_345_381_245e287),
            2e-13,
        ),
        (
            3,
            c(0.001, 0.002),
            c(0.0, near_one),
            c(-25_106.385_278_335_19, 1_836.209_984_647_697_4),
            2e-13,
        ),
        (
            3,
            c(0.375, 0.001),
            c(0.8, 0.6) * near_one,
            c(-125.971_521_518_444_9, -22.051_538_244_433_907),
            1e-13,
        ),
    ] {
        np_assert_allclose!([theta!(j, z, q)], [expected], rtol = rtol);
    }
}

#[test]
fn jacobi_theta_translated_zero() {
    let c = Complex64::new;
    let q = c(0.0, 2.061e-9);
    let value = jacobi_theta::<4, _>(c(-FRAC_PI_4, 30.0), q);
    np_assert_allclose!(
        [value.re, value.im],
        [52_623_542_939_611.54, 14.405_671_906_896_757],
        rtol = 2e-15
    );
}

#[test]
fn jacobi_theta_large_argument() {
    let c = Complex64::new;
    let value = jacobi_theta::<3, _>(c(1e8, 1.199), c(1.0 - 1e-6, 0.0));
    np_assert_allclose!(
        [value.re, value.im],
        [-1.155_478_991_426_824_1e109, 9.293_184_879_320_06e109],
        rtol = 2e-15
    );
}

#[test]
fn jacobi_theta_near_negative_nome() {
    let c = Complex64::new;
    let value = jacobi_theta::<3, _>(c(0.0, 24.0), c(-0.5, 1e-100));
    assert_eq!(value.re, f64::NEG_INFINITY);
    np_assert_allclose!([value.im], [1.144_331_604_584_518_5e263], rtol = 2e-15);
}

#[test]
fn jacobi_theta_imaginary_nome_quarter_period() {
    let c = Complex64::new;
    let value = jacobi_theta::<3, _>(c(FRAC_PI_4, 0.0), c(0.0, 0.25));
    np_assert_allclose!(
        [value.re, value.im],
        [0.992_187_500_465_661_3, 3.061_476_848_164_555_4e-17],
        rtol = 2e-15
    );
}

#[test]
fn jacobi_theta_domain() {
    let c = Complex64::new;
    for j in 1..=4 {
        let expected = f64::from(j >= 3);
        assert_eq!(theta!(j, 2.0, 0.0), expected);
        assert_eq!(theta!(j, c(2.0, -3.0), c(0.0, 0.0)), c(expected, 0.0));
    }
    for q in [-1.0, 1.0, 2.0, f64::NAN] {
        assert!(jacobi_theta::<1, _>(0.0, q).is_nan());
    }
    for q in [c(0.0, -1.0), c(0.8, 0.6), c(f64::NAN, 1.0)] {
        assert!(jacobi_theta::<1, _>(c(0.0, 0.0), q).is_nan());
    }
    // This nome is inside the disk although its modulus rounds to one.
    assert_eq!(jacobi_theta::<1, _>(c(0.0, 0.0), c(0.5, 0.75_f64.sqrt())), c(0.0, 0.0));
    for j in [1, 2] {
        assert!(theta!(j, 0.375, -0.25_f64).is_nan());
    }
    assert_eq!(jacobi_theta::<1, _>(0.0, -0.25), 0.0);
    assert_eq!(jacobi_theta::<3, _>(c(0.0, 40.0), c(0.5, 0.0)), c(f64::INFINITY, 0.0));
}

#[test]
fn jacobi_theta_overflow() {
    let c = Complex64::new;
    let z = jacobi_theta::<3, _>(c(0.0, 701.0), c(0.0, 1e-300));
    np_assert_allclose!([z.re], [5.777_331_086_163_995e17], rtol = 2e-15);
    assert_eq!(z.im, f64::INFINITY);
    let z = jacobi_theta::<3, _>(c(1e-300, 701.0), c(0.0, 1e-300));
    np_assert_allclose!([z.re], [5.777_331_101_365_746e17], rtol = 2e-15);
    assert_eq!(z.im, f64::INFINITY);
    assert_eq!(jacobi_theta::<3, _>(c(0.0, 1e200), c(0.5, 0.0)), c(f64::INFINITY, 0.0));
    let huge = jacobi_theta::<1, _>(c(0.125, 1e200), c(0.375, 0.25));
    assert!(huge.re.is_infinite() && huge.im.is_infinite());
}
