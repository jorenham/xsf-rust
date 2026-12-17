use core::f64::consts::PI;

use num_complex::{Complex, c64};
use xsf::{fermi_dirac_integral, polylog, spence, zeta};

#[test]
fn polylog_identities() {
    for z in [Complex::new(0.125, -0.25), Complex::new(-1.5, 0.125), Complex::new(1.5, 0.25)] {
        let w: Complex<f64> = 1.0 - z;
        for (s, expected) in [(0.0, z / w), (-1.0, z / (w * w)), (1.0, -w.ln()), (2.0, spence(w))] {
            assert!(expected.is_finite(), "{s}, {z}: {expected}");
            xsref::assert_close(polylog(s, z), expected, 1.8e-15, (s, z));
        }
        assert_eq!(polylog(2.5, z.conj()), polylog(2.5, z).conj());
    }

    let expected = polylog(-1.0, -54.0);
    assert!(expected.is_finite(), "{expected}");
    let s = -1.0 + f64::EPSILON / 2.0;
    xsref::assert_close(polylog(s, -54.0), expected, 1e-14, (s, -54.0));
    for s in [1.01, 2.0, 3.125, 20.0] {
        assert_eq!(polylog(s, 1.0).to_bits(), zeta(s, 1.0).to_bits());
    }
    for x in [-10.0_f64, -0.5, 0.0, 1.5, 6.0, 50.0, 690.0] {
        let expected = fermi_dirac_integral(0.5, x);
        assert!(expected.is_finite(), "{x}: {expected}");
        xsref::assert_close(-polylog(1.5, -x.exp()), expected, 1e-14, x);
    }
    for s in [-8.0, -1.0, 0.0] {
        let expected = polylog(s, c64(2.0, 0.0)).re;
        assert!(expected.is_finite(), "{s}: {expected}");
        xsref::assert_close(polylog(s, 2.0), expected, 2e-15, s);
    }
}

#[test]
fn polylog_arb() {
    xsref::assert_cases(
        |(s, x): (f64, f64)| polylog(s, x),
        2e-14,
        &[
            ((-5.25, -2.5), 0.125_392_064_369_831_39),
            ((-12.25, -0.072), 7.567_203_482_020_34),
            ((-19.75, -1e24), 6.418_448_043_038_753e-19),
            ((2.001, 0.9999), 1.642_981_178_524_046_2),
            ((0.5, -1e300), -29.656_722_722_993_543),
            ((18.25, -3500.0), -3_475.412_656_897_14),
        ],
    );

    // Scale the absolute error near the zero by the Arb value of |Li_{s-1}(x)|.
    let error = (polylog(-3.999, -1.001) + 2.325_224_778_080_05e-6).abs();
    assert!(error <= 6e-16 * 0.249_860_032_623_726_5);

    // Arb evaluates the lower lip for exact real inputs. Conjugate it for the upper lip.
    xsref::assert_cases(
        |(s, z): (f64, Complex<f64>)| polylog(s, z),
        2e-14,
        &[
            (
                (-19.75, c64(1e20, 0.0)),
                c64(4.187_192_582_698_883_5e-18, 2.488_725_812_048_460_6e-17),
            ),
            ((5.001, c64(2.1, 0.0)), c64(2.311_701_681_629_198_6, 0.039_593_489_330_551_58)),
            ((-5.25, c64(0.25, 0.5)), c64(39.842_086_633_617_77, 22.357_115_048_816_755)),
            ((6.25, c64(145.0, 0.125)), c64(100.623_929_279_827_66, 77.547_221_645_132_64)),
            ((1.5, c64(2.0, 1e-5)), c64(1.548_857_103_836_855, 2.951_321_203_009_370_3)),
            ((-32.5, c64(2.0, 0.0)), c64(4_350_028_087.766_709, -3.236_911_160_898_987_3e41)),
            ((3.75, c64(1e300, 1e300)), c64(-2_682_704_006.010_168_6, 34_298_421.482_428_85)),
        ],
    );
}

#[test]
fn polylog_arb_extremes() {
    let real = |(s, x): (f64, f64)| polylog(s, x);
    xsref::assert_cases(
        real,
        2e-14,
        &[
            ((-100.0, -4e-31), -1.971_759_039_635_162_7e-31),
            ((-1000.0, 1e-300), 1.171_508_607_186_267_3e-299),
        ],
    );
    xsref::assert_cases(
        real,
        1e-13,
        &[
            ((-60.25, -2e39), -3.010_420_696_991_451_6e-38),
            ((-1000.0, -1e-300), 9.715_086_071_862_674e-300),
            ((-350.0, -1e-100), 2.293_488_615_990_071_6e-95),
            ((-500.0, -1e-80), -0.036_360_291_468_530_87),
        ],
    );
    assert_eq!(polylog(-270.0, -0.5), f64::NEG_INFINITY);
    assert_eq!(polylog(1000.0, -1e6), -1e6);
    assert_eq!(polylog(200.0, -3.0), -3.0);

    let inf = f64::INFINITY;
    xsref::assert_cases(
        |(s, y)| {
            let w = polylog(s, c64(1.0, y));
            [w.re, w.im]
        },
        8e-14,
        &[
            ((-0.5, 3e-206), [-1.206_002_090_930_446e308, 1.206_002_090_930_446e308]),
            ((-1.0, 1e-155), [-inf, -1e155]),
            ((-1.0, 1e-310), [-inf, -inf]),
            ((-18.0, 1e-16), [6.082_255_020_441_602e304, -inf]),
        ],
    );
}

#[test]
fn polylog_limits() {
    for s in [-20.0, -1.0, 0.0, 0.5, 1.0] {
        assert_eq!(polylog(s, 1.0), f64::INFINITY);
        assert_eq!(polylog(s, Complex::new(1.0, 0.0)), Complex::new(f64::INFINITY, 0.0));
    }
    assert!(polylog(f64::NAN, 1.0).is_nan());
    assert!(polylog(2.0, f64::NAN).is_nan());
    assert!(polylog(2.0, Complex::new(1.0, f64::NAN)).is_nan());
    assert!(polylog(2.0, 1.5).is_nan());
    assert!(polylog(0.5, f64::INFINITY).is_nan());
    assert_eq!(polylog(0.5, f64::NEG_INFINITY), f64::NEG_INFINITY);
    assert_eq!(polylog(0.0, f64::NEG_INFINITY).to_bits(), (-1.0_f64).to_bits());
    assert_eq!(polylog(-0.5, f64::NEG_INFINITY).to_bits(), 0);
    assert_eq!(polylog(-2.0, f64::INFINITY).to_bits(), 0);
    assert_eq!(polylog(f64::INFINITY, -0.5).to_bits(), (-0.5_f64).to_bits());
    assert_eq!(polylog(2.0, -0.0).to_bits(), (-0.0_f64).to_bits());
    assert_eq!(polylog(-20.0, 1e-300).to_bits(), 1e-300_f64.to_bits());
    assert_eq!(polylog(-200.0, -1.0).to_bits(), 0);
    assert_eq!(polylog(-20.0, 1.0 - f64::EPSILON / 2.0), f64::INFINITY);
    assert_eq!(polylog(-20.0, 1.0 + f64::EPSILON), f64::NEG_INFINITY);
    assert!(polylog(-19.75, Complex::new(1.0, 1e-16)).is_infinite());
    for y in [0.0, -0.0] {
        assert_eq!(polylog(1.0, Complex::new(2.0, y)), Complex::new(0.0, PI));
    }
}
