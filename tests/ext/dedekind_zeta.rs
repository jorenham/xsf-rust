use num_complex::c64;
use xsf::dedekind_zeta;

use crate::DENORM_MIN;

#[test]
fn test_dedekind_zeta() {
    // Arb zeta(s) * dirichlet_char(q, a).l(s) at the binary64 inputs.
    xsref::assert_cases(
        |(s, d)| dedekind_zeta(s, d),
        3e-15,
        &[
            ((0.0, -3), -1.0 / 6.0),
            ((-1.0, 12), 1.0 / 6.0),
            ((2.0, -8), 1.751_417_510_086_865_2),
            ((1e-14, 5), -2.406_059_125_298_061e-15),
            ((-1.0 + 1e-12, -3), -2.692_156_670_380_609e-14),
        ],
    );
    xsref::assert_cases(
        |(s, d)| dedekind_zeta(s, d),
        1e-14,
        &[
            ((c64(0.25, 0.5), 5), c64(0.083_747_370_423_303_03, -0.171_497_088_420_394_2)),
            ((c64(0.5, 10.0), 5), c64(0.137_697_098_106_038_06, 0.386_502_787_864_861_03)),
            ((c64(-7.0, 0.25), 4093), c64(-1.374_935_432_562_102e22, -2.021_216_699_423_309_5e22)),
            ((c64(-2.0, 1e-10), 5), c64(-3.685_595_429_301_813_6e-22, -9.731_480_396_980_692e-33)),
            ((c64(-29.0, DENORM_MIN), -4), c64(0.0, -1.798_952_965_886_443e-291)),
            ((c64(1.0, 1e-12), -3), c64(0.571_647_455_643_412, -604_599_788_078.072_6)),
        ],
    );
    let s = c64(1.0, 4e-309);
    xsref::assert_close(dedekind_zeta(s, 5).im, -1.076_022_352_410_010_6e308, 1e-14, s);
}

#[test]
fn large_discriminants() {
    // Arb dirichlet_char for conductors 4099 and 4129, upper incomplete gamma sums for larger ones.
    xsref::assert_cases(
        |(s, d)| dedekind_zeta(s, d),
        1e-14,
        &[
            ((0.5, -1_000_003), -0.148_661_961_880_491_58),
            ((2.0, -i32::MAX), 1.873_907_370_879_769),
        ],
    );
    xsref::assert_cases(
        |(s, d)| dedekind_zeta(s, d),
        2e-14,
        &[
            ((c64(-5.5, 12.0), 4129), c64(9.965_114_834_563_014e24, 1.546_168_640_961_715_6e25)),
            ((c64(-5.5, -12.0), -4099), c64(1.553_661_740_400_566e25, 8.602_523_688_315_682e24)),
            ((c64(0.5, 10.0), 1_000_033), c64(5.898_376_387_652_552, -0.661_697_614_576_196_8)),
            ((c64(6.0, 2.0), 4129), c64(1.003_227_739_053_086_4, -0.033_133_807_884_062_37)),
        ],
    );
    xsref::assert_nan(|s| dedekind_zeta(s, -i32::MAX), &[c64(0.5, 50.0)]);
}

#[test]
fn large_real_parts() {
    let one = c64(1.0, 0.0);
    assert_eq!(dedekind_zeta(c64(1_000_000_001.0, 1.0), 4093), one);
    assert_eq!(dedekind_zeta(c64(1e8, 1.0), 4093), one);
    // Arb gives positive components beyond the binary64 range.
    for x in [-1e9, -2e10] {
        assert_eq!(dedekind_zeta(c64(x, 1.0), 4093), c64(f64::INFINITY, f64::INFINITY));
    }
}

#[test]
fn special_values() {
    for (s, d) in [(0.0, 5), (-2.0, 8), (-1.0, -4), (-200.0, -20)] {
        assert_eq!(dedekind_zeta(s, d), 0.0);
    }
    assert_eq!(dedekind_zeta(1.0, -4), f64::INFINITY);
    assert_eq!(dedekind_zeta(c64(1.0, 0.0), 5), c64(f64::INFINITY, 0.0));
    assert_eq!(dedekind_zeta(c64(-261.0, 0.0), 5), c64(f64::INFINITY, 0.0));
    assert_eq!(dedekind_zeta(c64(-130.0, 1.0), 5), c64(f64::NEG_INFINITY, f64::INFINITY));
    assert_eq!(dedekind_zeta(f64::INFINITY, 5), 1.0);
    xsref::assert_nan(|s| dedekind_zeta(s, 5), &[f64::NAN, f64::NEG_INFINITY]);
}

#[test]
#[should_panic(expected = "d must be the discriminant of a quadratic field")]
fn square_factor() {
    let _ = dedekind_zeta(2.0, -27);
}

#[test]
#[should_panic(expected = "d must be the discriminant of a quadratic field")]
fn trivial_character() {
    let _ = dedekind_zeta(1.0, 1);
}
