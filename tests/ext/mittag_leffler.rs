use num_complex::c64;
use xsf::{erfcx, hyp0f0, mittag_leffler};

#[test]
fn test_mittag_leffler() {
    // Arb series at the exact binary64 inputs, including zero coefficients at Gamma poles.
    let real = |(a, b, x)| mittag_leffler(a, b, x).unwrap();
    xsref::assert_cases(
        real,
        1e-14,
        &[
            ((0.25, -1.0, 0.0), 0.0),
            ((0.25, -1.0, 0.2), -0.054_150_156_735_188_73),
            ((0.75, 2.0, 0.5), 1.404_251_138_434_71),
            ((0.75, 2.0, 0.501), 1.405_290_439_604_644_2),
            ((0.1, 1.0, 0.99), 20.592_445_047_918_18),
            ((0.1, -170.5, 0.5), -4.149_046_850_648_247_7e307),
            ((1.0, -173.000_000_1, 0.5), 3.682_133_229_313_744e306),
            ((1.3, 170.0, 0.5001), 2.343_907_058_122_134e-305),
            ((171.6, 1.0, 1e300), 1.000_000_000_036_745_7),
            ((171.7, 1.0, 1e300), 1.000_000_000_021_959_3),
            ((0.01, 1.0, 0.5), 2.011_149_939_545_308_7),
            ((0.001, 1.0, 0.5), 2.001_150_494_994_240_7),
            ((1.0, -3.0, -100.0), 3.720_075_976_020_836e-36),
            ((1.0, -2f64.powi(53), -1.0), -0.367_879_441_171_442_33),
            ((1.5, 1.25, -4.0), -0.080_822_546_447_119_16),
            ((0.2, 0.2, -1.0), 0.050_669_327_168_145_05),
            ((0.2, 0.2, -1.001), 0.050_615_799_781_911_08),
            ((200.0, 1.0, 2.0), 1.0),
        ],
    );
    xsref::assert_cases(
        |(a, b, z)| mittag_leffler(a, b, z).unwrap(),
        1e-14,
        &[
            ((1.5, 1.25, c64(0.25, 0.25)), c64(1.258_290_204_273_144, 0.170_921_729_467_658_16)),
            ((3.5, -1.0, c64(20.0, 15.0)), c64(16.456_594_212_337_805, 16.406_827_794_176_237)),
            ((0.8, 0.8, c64(2.0, 1.0)), c64(-0.628_685_372_111_872_1, 15.038_700_421_464_634)),
        ],
    );
    let z = c64(-1.0, 1e-14);
    xsref::assert_close(
        mittag_leffler(0.4, 1.5, z).unwrap().im,
        2.929_194_738_493_848e-15,
        1e-14,
        z,
    );

    for x in [-8.0_f64, 0.0, 1.5] {
        xsref::assert_close(mittag_leffler(2.0, 1.0, -x * x).unwrap(), x.cos(), 2e-15, x);
        let z = c64(x, 0.5);
        xsref::assert_close(mittag_leffler(1.0, 1.0, z).unwrap(), hyp0f0(z), 2e-15, z);
        xsref::assert_close(mittag_leffler(0.5, 1.0, z).unwrap(), erfcx(-z), 2e-15, z);
    }
    xsref::assert_nan(
        real,
        &[
            (0.0, 1.0, 0.0),
            (-1.0, 1.0, 1.0),
            (f64::NAN, 1.0, 1.0),
            (f64::INFINITY, 1.0, 1.0),
            (1.0, f64::NAN, 1.0),
            (1.0, f64::NEG_INFINITY, 1.0),
            (1.0, 1.0, f64::NAN),
            (1.0, 1.0, f64::INFINITY),
        ],
    );
    xsref::assert_nan(|z| mittag_leffler(1.0, 1.0, z).unwrap(), &[c64(1.0, f64::NAN)]);

    // Scale before comparing the subnormal value. Arb series at the exact inputs.
    let tiny = mittag_leffler(1.3, 172.0, 0.5001).unwrap();
    xsref::assert_close(tiny * 1e300, 8.062_899_209_274_4e-310 * 1e300, 1e-14, tiny);
    for (a, b, z, expected) in [
        (1.3, -170.5, c64(0.75, 0.4), 8.928_529_484_674_001e303),
        (0.2, -0.25, c64(-1.0, 1e-14), -5.624_068_834_240_823e-16),
        (0.5, -3.5, c64(1e-8, 1e-8), -2.115_710_938_304_086_2e-16),
        (2.5, -2.5, c64(0.0, 1e-8), -4.166_666_666_666_667e-26),
        (0.15, -1.15, c64(0.0, 1e-8), -5.986_763_416_739_34e-25),
        // Arb z^91 exp(z).
        (1.0, -90.0, c64(-720.0, 1e-200), -1.847_346_465_188_308e-253),
    ] {
        xsref::assert_close(mittag_leffler(a, b, z).unwrap().im, expected, 1e-14, z);
    }
    // Within 4 κ eps, with the condition number κ from Arb.
    for (a, b, x, expected, kappa) in [
        (2.5, 2.5, -125.0, -0.013_461_831_387_094_444, 72.0),
        (3.0, 1.0, 1e8, 1.272_097_840_773_090_7e201, 155.0),
    ] {
        let tol = 4.0 * kappa * f64::EPSILON;
        xsref::assert_close(mittag_leffler(a, b, x).unwrap(), expected, tol, x);
    }
    for (a, b, x) in
        [(171.7, 1.0, 1e305), (0.1, 1.0, 1e300), (1.0001, -173.0, 0.5), (2.0, 1.0, -1e19)]
    {
        assert_eq!(mittag_leffler(a, b, x), None, "{a} {b} {x}");
    }
    for (a, b, z) in [
        (0.703, -4.311, c64(-441.5, -2.971)),
        (4.0, 1.0, c64(-1000.0, 1e-14)),
        (1.0, 0.0, c64(-1.0, 1e-14)),
        (0.5, 0.0, c64(16.0, 16.0)),
    ] {
        assert_eq!(mittag_leffler(a, b, z), None, "{a} {b} {z}");
    }
}
