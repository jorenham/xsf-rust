use core::f64::consts::SQRT_2;

use xsf::{tracy_widom_cdf, tracy_widom_pdf, tracy_widom_sf};

const INF: f64 = f64::INFINITY;

/// The CDF, SF and PDF
fn tracy_widom((beta, x): (u8, f64)) -> [f64; 3] {
    match beta {
        1 => [tracy_widom_cdf::<1>(x), tracy_widom_sf::<1>(x), tracy_widom_pdf::<1>(x)],
        2 => [tracy_widom_cdf::<2>(x), tracy_widom_sf::<2>(x), tracy_widom_pdf::<2>(x)],
        4 => [tracy_widom_cdf::<4>(x), tracy_widom_sf::<4>(x), tracy_widom_pdf::<4>(x)],
        _ => unreachable!(),
    }
}

// The expected values are from Fredholm determinants of the Airy kernel in Arb.

#[test]
fn test_tracy_widom_cdf_pdf() {
    xsref::assert_cases(
        |args| {
            let [cdf, _, pdf] = tracy_widom(args);
            [cdf, pdf]
        },
        1e-14,
        &[
            ((1, -20.0), [7.817_684_493_329_977e-155, 4.032_693_096_357_256e-153]),
            ((1, -6.25), [6.718_258_294_428_182e-7, 3.880_655_822_503_758_5e-6]),
            ((1, -6.0), [2.707_319_325_304_773e-6, 1.455_451_226_520_047_3e-5]),
            ((1, -5.5), [3.287_508_834_018_236e-5, 0.000_151_922_691_770_983_43]),
            ((1, -1.2), [0.521_714_130_381_452_6, 0.315_475_569_888_907_8]),
            ((1, 0.0), [0.831_908_066_202_951_9, 0.181_419_571_221_334_73]),
            ((2, -15.0), [4.450_133_352_443_491e-123, 2.503_570_979_198_216e-121]),
            ((2, -6.25), [1.012_879_836_611_529_7e-9, 9.911_760_266_724_232e-9]),
            ((2, -6.0), [1.062_254_674_124_451e-8, 9.582_544_316_852_528e-8]),
            ((2, -1.8), [0.502_183_859_444_990_3, 0.444_462_616_551_600_35]),
            ((4, -15.0), [8.385_862_663_942_63e-164, 6.478_147_716_895_403e-162]),
            ((4, -4.25), [0.001_889_925_432_476_433_6, 0.009_784_936_596_545_38]),
            ((4, -4.2), [0.002_439_656_432_968_787, 0.012_285_331_354_080_003]),
            ((4, -2.3), [0.514_886_618_355_065_1, 0.554_267_563_319_046_5]),
            ((4, -0.5), [0.991_369_345_770_992_1, 0.028_658_451_810_882_467]),
        ],
    );
}

#[test]
fn test_tracy_widom_sf_pdf() {
    let sf_pdf = |args| {
        let [_, sf, pdf] = tracy_widom(args);
        [sf, pdf]
    };
    xsref::assert_cases(
        sf_pdf,
        1e-14,
        &[
            ((1, 3.75), [0.000_375_459_868_491_412_76, 0.000_790_043_008_230_428_1]),
            ((1, 6.0), [1.940_814_072_646_217e-6, 4.973_847_314_520_065_6e-6]),
            ((1, 6.25), [1.016_722_602_431_278_9e-6, 2.652_930_910_062_056_7e-6]),
            ((1, 12.0), [1.976_572_957_521_576_6e-14, 6.965_923_444_376_805e-14]),
            ((1, 100.0), [1.316_255_564_380_930_8e-292, 1.317_241_076_044_092_3e-291]),
            ((2, 0.25), [0.017_365_792_514_877_035, 0.040_834_707_035_289_62]),
            ((2, 6.0), [3.817_232_659_009_459e-12, 1.957_541_219_525_74e-11]),
            ((2, 6.25), [1.046_911_439_646_746_2e-12, 5.465_961_562_617_252e-12]),
            ((2, 60.0), [3.218_826_557_424_880_3e-274, 4.994_606_638_092_898_5e-273]),
            ((4, 1.0), [1.760_286_343_676_084_6e-5, 8.611_645_012_220_977e-5]),
            ((4, 4.25), [2.387_562_704_652_975e-14, 1.799_338_093_594_691e-13]),
            ((4, 9.0), [5.415_806_598_967_871_6e-33, 5.634_999_444_176_702e-32]),
            ((4, 40.0), [5.796_643_904_955_042e-255, 1.237_448_171_564_470_4e-253]),
        ],
    );
    // Cancellation just below the right tail
    let case = ((4, 4.2), [3.477_139_152_491_656e-14, 2.608_255_423_157_053e-13]);
    xsref::assert_cases(sf_pdf, 2e-13, &[case]);
}

#[test]
fn test_tracy_widom_moments() {
    // Bornemann, On the numerical evaluation of distributions in random matrix theory (2010)
    let published = [
        (1, [1.0, -1.206_533_574_582_0, 1.607_781_034_581]),
        (2, [1.0, -1.771_086_807_411, 0.813_194_792_832_9]),
        (4, [1.0, -2.306_884_893_241, 0.517_723_720_772_6]),
    ];
    // The trapezoidal rule converges exponentially.
    let step = 1.0 / 16.0;
    for (beta, moments) in published {
        let moment = |f: &dyn Fn(f64) -> f64| {
            let x = (-200..=200).map(|i| step * f64::from(i));
            x.map(|x| step * f(x) * tracy_widom((beta, x))[2])
                .sum::<f64>()
        };
        let mean = moment(&|x| x);
        let actual = [moment(&|_| 1.0), mean, moment(&|x| (x - mean).powi(2))];
        xsref::assert_close(actual, moments, 1e-12, beta);
    }
}

#[test]
fn test_tracy_widom_monotone() {
    // Across the tails, and each switch between Taylor series
    let step = 1e-9;
    for (beta, scale) in [(1, 1.0), (2, 1.0), (4, SQRT_2)] {
        for half_units in -13..=13 {
            let x = 0.5 * f64::from(half_units) / scale;
            let [below, at, above] = [x - step, x, x + step].map(|x| tracy_widom((beta, x)));
            // The larger of the CDF and the SF changes by less than its rounding error.
            let monotone = if at[0] < at[1] {
                below[0] < at[0] && at[0] < above[0]
            } else {
                below[1] > at[1] && at[1] > above[1]
            };
            assert!(monotone, "{beta} {x}");
            xsref::assert_close(below, above, 1e-7, (beta, x));
            xsref::assert_close(at[0] + at[1], 1.0, 1e-15, (beta, x));
        }
    }
}

#[test]
fn test_tracy_widom_limits() {
    for beta in [1, 2, 4] {
        for x in [-INF, -f64::MAX, -30.0] {
            assert_eq!(tracy_widom((beta, x)), [0.0, 1.0, 0.0]);
        }
        for x in [110.0, f64::MAX, INF] {
            assert_eq!(tracy_widom((beta, x)), [1.0, 0.0, 0.0]);
        }
    }
    xsref::assert_nan(tracy_widom, &[(1, f64::NAN), (2, f64::NAN), (4, f64::NAN)]);
    // Subnormal, with F_2(-20.75) = 2.7e-324
    assert_eq!(tracy_widom_cdf::<2>(-20.75), f64::from_bits(1));
    assert!(tracy_widom_pdf::<2>(-20.75) > 0.0);
    assert!(tracy_widom_sf::<1>(107.0) > 0.0);
}
