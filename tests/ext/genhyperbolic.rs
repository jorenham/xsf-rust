use xsf::{genhyperbolic_cdf, genhyperbolic_sf, geninvgauss_cdf, geninvgauss_sf, stdtr};

const INF: f64 = f64::INFINITY;
const NAN: f64 = f64::NAN;

/// The CDF and SF
fn geninvgauss((x, p, b): (f64, f64, f64)) -> [f64; 2] {
    [geninvgauss_cdf(x, p, b), geninvgauss_sf(x, p, b)].map(Option::unwrap)
}

/// The CDF and SF
fn genhyperbolic((x, p, a, b): (f64, f64, f64, f64)) -> [f64; 2] {
    [genhyperbolic_cdf(x, p, a, b), genhyperbolic_sf(x, p, a, b)].map(Option::unwrap)
}

// The expected values are from rigorous quadrature in Arb.

#[test]
fn test_geninvgauss() {
    xsref::assert_cases(
        geninvgauss,
        2e-14,
        &[
            ((1.5, 0.7, 2.0), [0.561_952_928_935_729_7, 0.438_047_071_064_270_4]),
            ((0.02, -3.0, 0.5), [0.000_350_522_717_978_214_35, 0.999_649_477_282_021_8]),
            ((40.0, 2.5, 3.0), [1.0, 8.679_640_386_225_213e-24]),
            ((0.01, -1.0, 8.0), [1.480_552_206_681_499_3e-171, 1.0]),
            ((1.000_5, 10_000.0, 5_000_000_000.0), [1.0, 8.358_719_953_735_737e-272]),
            (
                (2_000_000_000.0, 1e17, 100_000_000.0),
                [0.500_000_000_388_983, 0.499_999_999_611_017_04],
            ),
            ((0.5, -0.75, 1.0), [0.445_744_873_513_450_7, 0.554_255_126_486_549_3]),
            ((1e-200, 0.001, 1e-300), [0.086_878_195_434_458_78, 0.913_121_804_565_541_3]),
            ((1e250, 0.0, 1e-300), [0.916_596_750_042_958_5, 0.083_403_249_957_041_47]),
            ((7e173, 9e-05, 3e-270), [0.814_190_446_930_726_3, 0.185_809_553_069_273_71]),
            ((3e-208, -0.004, 4e-210), [0.017_996_148_400_935_403, 0.982_003_851_599_064_6]),
        ],
    );
    // close to the largest parameters
    xsref::assert_cases(
        geninvgauss,
        2e-11,
        &[
            ((0.5, -7.5e19, 1e20), [0.499_999_999_992_863_5, 0.500_000_000_007_136_5]),
            ((1e-20, -1e20, 2.0), [0.499_999_781_179_912_34, 0.500_000_218_820_087_7]),
        ],
    );
}

#[test]
fn test_genhyperbolic() {
    xsref::assert_cases(
        genhyperbolic,
        4e-14,
        &[
            ((1.5, 0.7, 2.0, 1.0), [0.726_309_143_502_675_6, 0.273_690_856_497_324_44]),
            ((-3.0, -0.5, 0.8, -0.2), [0.023_732_454_412_201_728, 0.976_267_545_587_798_3]),
            ((0.3, -0.5, 50.0, 49.0), [8.127_931_913_574_674e-14, 0.999_999_999_999_918_7]),
            ((40.0, -2.0, 1.5, -1.0), [1.0, 1.685_147_861_621_219_6e-49]),
            ((-30.0, 1.0, 20.0, 3.0), [4.509_803_003_268_397e-293, 1.0]),
            ((200.0, -4.0, 1e-05, 0.0), [1.0, 5.340_093_513_229_01e-20]),
            (
                (1_000_000.0, 1.0, 0.001, 0.000_999),
                [0.632_304_494_751_644_6, 0.367_695_505_248_355_37],
            ),
            (
                (16_000_000.0, 3000.0, 32_000_000_000_000.0, 31_999_999_999_999.938),
                [0.016_947_444_416_134_92, 0.983_052_555_583_865_1],
            ),
            (
                (0.001, 1000.0, 100_000.0, 1000.0),
                [0.002_094_773_461_718_491, 0.997_905_226_538_281_5],
            ),
            ((1e200, -0.001, 1e-298, -9e-299), [0.903_759_897_755_434, 0.096_240_102_244_566_04]),
            ((6e-197, -3e-260, 6e-237, 5e-243), [0.499_999_999_234_120_5, 0.500_000_000_765_879_5]),
            ((-1e300, 0.001, 2e-300, 1e-300), [1.743_639_981_533_151e-05, 0.999_982_563_600_184_7]),
        ],
    );
    // close to the largest parameters
    xsref::assert_cases(
        genhyperbolic,
        2e-11,
        &[
            ((0.75, 0.1, 1e20, 6e19), [0.499_999_999_997_323_8, 0.500_000_000_002_676_2]),
            ((1.5, 6e19, 1e20, 6e19), [0.500_000_000_006_936_6, 0.499_999_999_993_063_5]),
        ],
    );
}

#[test]
fn test_geninvgauss_reflection() {
    for p in [-1e10, -3.0, 0.0, 1e-5, 0.7, 40.0] {
        for b in [1e-250, 0.25, 8.0, 1e6] {
            for k in [-400, -2, 0, 1, 9, 300] {
                let x = f64::from(k).exp2();
                let [cdf, sf] = geninvgauss((x, p, b));
                xsref::assert_close(geninvgauss((1.0 / x, -p, b)), [sf, cdf], 1e-14, (x, p, b));
                xsref::assert_close(cdf + sf, 1.0, 1e-15, (x, p, b));
            }
        }
    }
}

#[test]
fn test_genhyperbolic_sum() {
    for p in [-1e10, -0.5, 0.0, 2.0, 300.0] {
        for a in [1e-250, 0.2, 5.0, 1e9] {
            for skew in [-0.999_999, -0.3, 0.0, 0.8] {
                for x in [-1e200, -7.0, -0.1, 0.0, 3.0, 1e12] {
                    let [cdf, sf] = genhyperbolic((x, p, a, skew * a));
                    xsref::assert_close(cdf + sf, 1.0, 1e-13, (x, p, a, skew));
                }
            }
        }
    }
}

#[test]
fn test_genhyperbolic_student_t() {
    // the limit for a -> 0
    for df in [0.5_f64, 1.0, 3.0, 40.0] {
        for x in [-1e10, -2.0, 0.3, 5.0] {
            let t = x * df.sqrt();
            let actual = genhyperbolic((x, -0.5 * df, 1e-300, 0.0));
            xsref::assert_close(actual, [stdtr(df, t), stdtr(df, -t)], 1e-13, (x, df));
        }
    }
}

#[test]
fn test_geninvgauss_limits() {
    for (p, b) in [(0.0, 1.0), (-1e20, 1e-300), (1e20, 1e20)] {
        for x in [-INF, -1.0, 0.0] {
            assert_eq!(geninvgauss((x, p, b)), [0.0, 1.0]);
        }
        assert_eq!(geninvgauss((INF, p, b)), [1.0, 0.0]);
    }
    assert_eq!(geninvgauss((f64::from_bits(1), 1.0, 1.0)), [0.0, 1.0]);
    assert_eq!(geninvgauss((f64::MAX, 1.0, 1.0)), [1.0, 0.0]);

    for (x, p, b) in [(NAN, 1.0, 1.0), (1.0, NAN, 1.0), (1.0, 1.0, NAN), (1.0, INF, 0.0)] {
        assert!(geninvgauss((x, p, b)).into_iter().all(f64::is_nan), "{x} {p} {b}");
    }
    for (p, b) in [(2e20, 1.0), (-INF, 1.0), (1.0, 2e20), (1.0, INF), (1.0, 1e-301)] {
        assert_eq!([geninvgauss_cdf(0.0, p, b), geninvgauss_sf(0.0, p, b)], [None; 2]);
    }
}

#[test]
fn test_genhyperbolic_limits() {
    for (p, a, b) in [(0.0, 1.0, 0.5), (-1e20, 1e-300, 0.0), (1e20, 1e20, -9e19)] {
        for x in [f64::MAX, INF] {
            assert_eq!(genhyperbolic((x, p, a, b)), [1.0, 0.0]);
            assert_eq!(genhyperbolic((-x, p, a, b)), [0.0, 1.0]);
        }
    }

    let undefined = [
        (NAN, 1.0, 1.0, 0.0),
        (0.0, NAN, 1.0, 0.0),
        (0.0, 1.0, NAN, 0.0),
        (0.0, 1.0, 1.0, NAN),
        (0.0, 1.0, 1.0, -1.0),
        (0.0, 1.0, 0.0, 0.0),
        (0.0, INF, INF, INF),
    ];
    for args in undefined {
        assert!(genhyperbolic(args).into_iter().all(f64::is_nan), "{args:?}");
    }
    for (p, a, b) in [(2e20, 1.0, 0.5), (0.0, 2e20, 0.0), (0.0, INF, 1.0), (0.0, 1e-301, 0.0)] {
        assert_eq!([genhyperbolic_cdf(0.0, p, a, b), genhyperbolic_sf(0.0, p, a, b)], [None; 2]);
    }
}
