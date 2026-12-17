use core::f64::consts::{FRAC_PI_4, PI};

use num_complex::{Complex64, c64};
use xsf::{jacobi_theta, jacobi_theta_ln};

macro_rules! theta {
    ($f:ident, $j:expr, $z:expr, $q:expr) => {
        match $j {
            1 => $f::<1, _>($z, $q),
            2 => $f::<2, _>($z, $q),
            3 => $f::<3, _>($z, $q),
            4 => $f::<4, _>($z, $q),
            _ => unreachable!(),
        }
    };
    ($j:expr, $z:expr, $q:expr) => {
        theta!(jacobi_theta, $j, $z, $q)
    };
}

#[test]
fn jacobi_theta_real_arb() {
    xsref::assert_cases(
        |(j, z, q): (i32, f64, f64)| theta!(j, z, q),
        2e-14,
        &[
            ((1, 0.375, 0.25), 0.438_567_009_063_814_96),
            ((2, 0.375, 0.25), 1.353_943_986_339_306_3),
            ((3, 0.375, -0.25), 0.634_712_992_074_520_6),
            ((4, 0.375, -0.25), 1.366_392_275_779_534_8),
            ((3, 0.001, 1.0 - 1e-6), 652.049_495_195_007),
            ((4, 0.001, -(1.0 - 1e-6)), 652.049_495_195_007),
            ((2, 1e25, 0.9), 2.190_678_044_707_923_7),
            ((1, PI, 0.75), 1.665_425_471_299_741_2e-18),
        ],
    );
    // small nome
    xsref::assert_cases(
        |(j, z, q): (i32, f64, f64)| theta!(j, z, q),
        2e-15,
        &[((1, 0.7, 0.01), 0.407_384_445_973_272_17), ((3, 0.7, 0.01), 1.003_399_324_013_558)],
    );
}

#[test]
fn jacobi_theta_complex_arb() {
    let theta = |(j, z, q): (i32, Complex64, Complex64)| theta!(j, z, q);
    let near_one = 1.0 - 1e-6;
    for (j, expected) in [(3, 2e-20), (4, -2e-20)] {
        let input = (j, c64(0.0, 0.0), c64(1e-20, 1e-20));
        xsref::assert_close(theta(input).im, expected, 1e-15, input);
    }
    xsref::assert_cases(
        theta,
        2e-15,
        &[
            (
                (1, c64(0.375, 0.0), c64(-0.25, 0.0)),
                c64(0.310_113_706_113_725_63, 0.310_113_706_113_725_63),
            ),
            (
                (2, c64(0.125, 0.375), c64(0.25, -0.125)),
                c64(1.566_036_351_544_489_7, -0.431_435_385_299_534_1),
            ),
            (
                (4, c64(0.125, 0.375), c64(0.25, -0.125)),
                c64(0.404_605_116_113_256_2, 0.394_530_533_343_734_7),
            ),
        ],
    );
    xsref::assert_cases(
        theta,
        2e-13,
        &[
            (
                (1, c64(0.125, 13.0), c64(0.5, 0.25)),
                c64(-2.976_283_638_299_945e125, -1.770_190_994_622_566e126),
            ),
            (
                (3, c64(1.0, 700.0), c64(1e-320, 0.0)),
                c64(-4.280_716_110_789_671_6e287, -9.353_535_345_381_245e287),
            ),
            (
                (3, c64(0.001, 0.002), c64(0.0, near_one)),
                c64(-25_106.385_278_335_19, 1_836.209_984_647_697_4),
            ),
        ],
    );
    xsref::assert_cases(
        theta,
        1e-13,
        &[(
            (3, c64(0.375, 0.001), c64(0.8, 0.6) * near_one),
            c64(-125.971_521_518_444_9, -22.051_538_244_433_907),
        )],
    );
}

#[test]
fn jacobi_theta_translated_zero() {
    let (z, q) = (c64(-FRAC_PI_4, 30.0), c64(0.0, 2.061e-9));
    let value = jacobi_theta::<4, _>(z, q);
    let expected = [52_623_542_939_611.54, 14.405_671_906_896_757];
    xsref::assert_close([value.re, value.im], expected, 2e-15, (z, q));
}

#[test]
fn jacobi_theta_large_argument() {
    let (z, q) = (c64(1e8, 1.199), c64(1.0 - 1e-6, 0.0));
    let value = jacobi_theta::<3, _>(z, q);
    let expected = [-1.155_478_991_426_824_1e109, 9.293_184_879_320_06e109];
    xsref::assert_close([value.re, value.im], expected, 2e-15, (z, q));
}

#[test]
fn jacobi_theta_near_negative_nome() {
    let (z, q) = (c64(0.0, 24.0), c64(-0.5, 1e-100));
    let value = jacobi_theta::<3, _>(z, q);
    let expected = [f64::NEG_INFINITY, 1.144_331_604_584_518_5e263];
    xsref::assert_close([value.re, value.im], expected, 2e-15, (z, q));
}

#[test]
fn jacobi_theta_imaginary_nome_quarter_period() {
    let (z, q) = (c64(FRAC_PI_4, 0.0), c64(0.0, 0.25));
    let value = jacobi_theta::<3, _>(z, q);
    let expected = [0.992_187_500_465_661_3, 3.061_476_848_164_555_4e-17];
    xsref::assert_close([value.re, value.im], expected, 2e-15, (z, q));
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
}

#[test]
fn jacobi_theta_overflow() {
    let c = Complex64::new;
    for (x, expected) in [(0.0, 5.777_331_086_163_995e17), (1e-300, 5.777_331_101_365_746e17)] {
        let input = (c(x, 701.0), c(0.0, 1e-300));
        let z = jacobi_theta::<3, _>(input.0, input.1);
        xsref::assert_close([z.re, z.im], [expected, f64::INFINITY], 2e-15, input);
    }
    for y in [40.0, 1e200] {
        assert_eq!(jacobi_theta::<3, _>(c(0.0, y), c(0.5, 0.0)), c(f64::INFINITY, 0.0));
    }
    let huge = jacobi_theta::<1, _>(c(0.125, 1e200), c(0.375, 0.25));
    assert!(huge.re.is_infinite() && huge.im.is_infinite());
    assert!(jacobi_theta_ln::<3, _>(c(0.0, 1e308), c(0.0, 0.5)).re > 0.0);
}

#[test]
fn jacobi_theta_ln_arb() {
    xsref::assert_cases(
        |(j, z, q): (i32, f64, f64)| theta!(jacobi_theta_ln, j, z, q),
        2e-15,
        &[
            ((1, 0.5, 0.25), -0.527_548_292_380_825_1),
            ((1, 3.25, 0.25), -2.079_863_134_237_925_7),
            ((3, 1.5, 0.9999), -22_493.697_471_123_67),
            ((4, 0.0, 0.99999), -246_731.854_353_394_62),
            ((1, 0.0, 0.5), f64::NEG_INFINITY),
        ],
    );
    xsref::assert_cases(
        |(j, z, q): (i32, Complex64, Complex64)| theta!(jacobi_theta_ln, j, z, q),
        2e-15,
        &[
            (
                (3, c64(0.25, 0.5), c64(0.3, 0.2)),
                c64(0.735_431_767_813_603_3, 0.155_823_777_188_219_88),
            ),
            (
                (1, c64(0.125, 13.0), c64(0.5, 0.25)),
                c64(290.710_747_502_160_64, -1.737_371_828_989_679_8),
            ),
            (
                (3, c64(1.0, 1000.0), c64(0.5, 0.0)),
                c64(1_442_694.351_911_415_8, -1.413_363_021_531_946),
            ),
            (
                (4, c64(0.0, 60.0), c64(0.0, -0.6)),
                c64(7_047.976_337_459_565, 0.787_553_307_612_110_2),
            ),
            (
                (2, c64(0.5, 3.0), c64(0.0, 0.999)),
                c64(8_917.767_289_688_933, 2.898_938_652_870_734_6),
            ),
            ((1, c64(3.25, 0.0), c64(-0.25, 0.0)), c64(-2.079_863_134_237_925_7, -3.0 * FRAC_PI_4)),
            ((4, c64(0.0, 0.7), c64(0.5, 0.0)), c64(-1.404_500_599_590_696_3, PI)),
        ],
    );
}
