use core::f64::consts::FRAC_1_SQRT_2;

use xsf::{erf, erfc, stdtr, studentized_range_cdf, studentized_range_sf};

const INF: f64 = f64::INFINITY;

fn tails((q, k, df): (f64, f64, f64)) -> [f64; 2] {
    [studentized_range_cdf, studentized_range_sf].map(|f| f(q, k, df).unwrap())
}

#[test]
fn test_studentized_range_two_samples() {
    // The range of two samples is √2 times a Student t variable, or a normal one at df = ∞.
    for q in [0.01, 0.5, 3.0, 20.0] {
        for df in [0.1, 1.0, 4.5, 30.0, 1e10] {
            let sf = 2.0 * stdtr(df, -q * FRAC_1_SQRT_2);
            let [cdf, upper] = tails((q, 2.0, df));
            xsref::assert_close(upper, sf, 2e-14, (q, df));
            xsref::assert_close(cdf, 1.0 - sf, 1e-13, (q, df));
        }
        xsref::assert_close(tails((q, 2.0, INF)), [erf(0.5 * q), erfc(0.5 * q)], 1e-14, q);
    }
}

#[test]
fn test_studentized_range_values() {
    // Trapezoidal sums in Arb over the density of the range, or over s = χ_ν / √ν.
    xsref::assert_cases(
        tails,
        3e-14,
        &[
            ((3.5, 3.0, 10.0), [0.922_896_689_161_588_2, 0.077_103_310_838_411_82]),
            ((4.0, 10.0, 20.0), [0.807_969_151_794_907_6, 0.192_030_848_205_092_35]),
            ((20.0, 3.0, 5.0), [0.999_924_629_753_705_8, 7.537_024_629_420_422e-5]),
            ((1.0, 30.0, 10.0), [1.740_888_414_712_234_3e-8, 0.999_999_982_591_115_9]),
            ((2.5, 2.5, 0.5), [0.452_933_642_748_779_46, 0.547_066_357_251_220_5]),
            ((3.0, 1.5, 4.0), [0.951_160_287_842_741_4, 0.048_839_712_157_258_6]),
            ((50.0, 3.0, 30.0), [1.0, 1.544_978_864_934_767_5e-25]),
            ((5.0, 8.0, 1e5), [0.990_313_678_726_755_1, 0.009_686_321_273_244_887]),
            ((6.0, 1000.0, 3.0), [0.324_477_138_907_054_7, 0.675_522_861_092_945_3]),
            ((10.0, 1e5, 20.0), [0.748_658_750_425_669_2, 0.251_341_249_574_330_85]),
            // k near 1
            ((0.1, 1.000_000_001, INF), [0.999_999_997_277_227, 2.722_772_980_643_295_5e-9]),
            (
                (0.1, 1.0 + 9.0 * f64::EPSILON, 1.0),
                [0.999_999_999_999_993_3, 6.710_537_035_688_623e-15],
            ),
            ((0.001, 4.0, 8.0), [1.384_763_508_173_681e-10, 0.999_999_999_861_523_6]),
        ],
    );
}

#[test]
fn test_studentized_range_complement() {
    for k in [1.01, 2.0, 7.5, 1e5] {
        for df in [1e-10, 0.3, 12.0, 1e300, INF] {
            for q in [1e-320, 0.02, 1.0, 5.0, 1e5] {
                let [cdf, sf] = tails((q, k, df));
                xsref::assert_close(cdf + sf, 1.0, 1e-13, (q, k, df));
            }
        }
    }
}

#[test]
fn test_studentized_range_limits() {
    for df in [1.0, INF] {
        for q in [-INF, -1.0, 0.0] {
            assert_eq!(tails((q, 3.0, df)), [0.0, 1.0]);
        }
        assert_eq!(tails((INF, 3.0, df)), [1.0, 0.0]);
    }
    // These need no integral, so k and df may be too large or small for one.
    assert_eq!(tails((0.0, 1e101, 1e-11)), [0.0, 1.0]);
    assert_eq!(tails((INF, 1e101, 1e-11)), [1.0, 0.0]);
    // The tail underflows at a large df, but not at df = 3.
    assert_eq!(studentized_range_sf(1e100, 4.0, 1e5), Some(0.0));
    assert!(studentized_range_sf(1e100, 4.0, 3.0).unwrap() > 0.0);
    // P(W <= q) is 0 for these k, although erf(q / √8) rounds to 1 for q >= 18.
    for (q, k) in [(1.0, 1e15), (18.0, 1e28), (30.0, 1e100)] {
        assert_eq!(tails((q, k, INF)), [0.0, 1.0]);
        xsref::assert_close(tails((q, k, 1e15)), [0.0, 1.0], 1e-14, (q, k));
    }
    // The sum rounds to more than 1.
    let [_, sf] = tails((0.816_063_344_270_623_9, 35.836_581_695_562_224, INF));
    assert!(sf <= 1.0);
}

#[test]
fn test_studentized_range_domain() {
    let nan = f64::NAN;
    for f in [studentized_range_cdf, studentized_range_sf] {
        for (q, k, df) in [
            (nan, 3.0, 5.0),
            (1.0, nan, 5.0),
            (1.0, 3.0, nan),
            (1.0, 1.0, 5.0),
            (0.0, -INF, 5.0),
            (1.0, 3.0, 0.0),
            (1.0, 3.0, -1.0),
        ] {
            assert!(f(q, k, df).is_some_and(f64::is_nan), "{:?}", (q, k, df));
        }
        for (q, k, df) in [
            (1.0, 1e101, 5.0),
            (1.0, INF, 5.0),
            (1.0, 3.0, 1e-11),
            // Too many terms
            (1.0, 1e90, 1e-9),
        ] {
            assert_eq!(f(q, k, df), None, "{:?}", (q, k, df));
        }
    }
}
