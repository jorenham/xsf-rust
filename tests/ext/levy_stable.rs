use core::f64::consts::{FRAC_1_PI, PI, TAU};

use xsf::{erf, erfc, levy_stable_cdf, levy_stable_pdf, levy_stable_sf};

const EPS: f64 = f64::EPSILON;
const INF: f64 = f64::INFINITY;

/// The PDF, CDF and SF
fn levy_stable((x, alpha, beta): (f64, f64, f64)) -> [f64; 3] {
    [levy_stable_pdf, levy_stable_cdf, levy_stable_sf].map(|f| f(x, alpha, beta).unwrap())
}

#[test]
fn test_levy_stable_values() {
    // Sums in Arb of the inversion integral of the characteristic function, or of series in x.
    xsref::assert_cases(
        levy_stable,
        3e-13,
        &[
            (
                (0.5, 1.5, 0.5),
                [0.254_112_686_602_229_47, 0.598_389_078_433_622_2, 0.401_610_921_566_377_84],
            ),
            (
                (-2.0, 1.2, 0.9),
                [0.034_414_546_565_377_9, 0.019_578_460_293_898_158, 0.980_421_539_706_101_8],
            ),
            (
                (3.0, 0.7, -0.4),
                [0.017_581_104_217_857_41, 0.914_831_349_542_133_6, 0.085_168_650_457_866_38],
            ),
            (
                (1.5, 0.3, 0.2),
                [0.040_066_338_697_949_774, 0.681_716_539_164_176_8, 0.318_283_460_835_823_15],
            ),
            (
                (-4.0, 1.0, 0.5),
                [0.009_109_706_169_991_967, 0.036_687_415_045_805_23, 0.963_312_584_954_194_8],
            ),
            (
                (0.1, 1.0, -1.0),
                [0.270_231_741_519_196_16, 0.661_395_285_235_572_2, 0.338_604_714_764_427_7],
            ),
            (
                (0.01, 0.02, 0.6),
                [0.203_650_499_889_634_2, 0.476_746_563_175_473_7, 0.523_253_436_824_526_3],
            ),
            (
                (-0.3, 0.25, 1.0),
                [0.744_948_644_062_469, 0.186_579_621_597_410_5, 0.813_420_378_402_589_5],
            ),
            // α near 1
            (
                (2.0, 1.0001, 0.3),
                [0.074_660_541_256_935_91, 0.808_497_984_695_185_6, 0.191_502_015_304_814_42],
            ),
            (
                (2.0, 1.0 - 0.5 * EPS, 0.3),
                [0.074_656_542_939_613_35, 0.808_483_373_281_398_2, 0.191_516_626_718_601_87],
            ),
            (
                (0.5, 1.0 + EPS, 1e-6),
                [0.254_647_823_487_351_6, 0.647_583_468_406_528_9, 0.352_416_531_593_471],
            ),
            // Heavy tails
            (
                (100.0, 1.9, 0.1),
                [1.589_500_016_932_571e-7, 0.999_991_641_917_548_4, 8.358_082_451_595_566e-6],
            ),
            ((1e100, 0.8, -0.5), [1.409_792_264_999_937_6e-181, 1.0, 1.762_240_331_249_921_7e-81]),
            // Light tails, and light tails next to a small heavy one
            (
                (-3.0, 1.0, 1.0),
                [1.525_776_800_048_704_3e-11, 3.657_920_025_754_286_5e-13, 0.999_999_999_999_634_2],
            ),
            (
                (8.0, 1.7, -1.0),
                [6.252_624_302_948_346e-14, 0.999_999_999_999_992_8, 7.267_654_804_226_873e-15],
            ),
            (
                (12.0, 1.999_999, -0.999_999),
                [6.981_578_439_755_769e-16, 0.999_999_999_999_996_3, 3.638_832_535_579_774e-15],
            ),
            (
                (9.0, 1.999_999_999, 0.0),
                [4.544_514_869_931_198e-10, 0.999_999_999_894_992_6, 1.050_073_926_136_835_8e-10],
            ),
            (
                (-6.0, 0.95, 0.999_999_999),
                [7.727_291_823_730_236e-12, 5.126_606_331_650_491_6e-11, 0.999_999_999_948_733_9],
            ),
            (
                (15.0, 1.999_999_999_999, -0.999_999_999_999),
                [1.053_474_049_518_308e-25, 1.0, 1.616_769_313_381_322_7e-26],
            ),
            // x near ζ
            ((1e-310, 1.6, 0.0), [0.285_388_457_040_129_8, 0.5, 0.5]),
            (
                (-0.377, 0.2568, 0.883),
                [0.750_578_994_264_662_3, 0.053_167_168_836_252_76, 0.946_832_831_163_747_3],
            ),
        ],
    );
}

#[test]
fn test_levy_stable_normal() {
    for beta in [-1.0, 0.0, 0.3] {
        for x in [-50.0_f64, -7.0, -1.5, 0.0, 0.2, 4.0, 30.0] {
            let pdf = (-0.25 * x * x).exp() / (4.0 * PI).sqrt();
            let expected = [pdf, 0.5 * erfc(-0.5 * x), 0.5 * erfc(0.5 * x)];
            xsref::assert_close(levy_stable((x, 2.0, beta)), expected, 5e-13, (x, beta));
        }
    }
}

#[test]
fn test_levy_stable_cauchy() {
    for x in [-1e100_f64, -30.0, -1.0, -1e-9, 0.0, 1e-300, 0.7, 12.0, 1e9] {
        let sf = FRAC_1_PI * 1.0_f64.atan2(x);
        let expected = [FRAC_1_PI / (1.0 + x * x), FRAC_1_PI * 1.0_f64.atan2(-x), sf];
        xsref::assert_close(levy_stable((x, 1.0, 0.0)), expected, 1e-13, x);
    }
}

#[test]
fn test_levy_stable_levy() {
    for x in [-0.998_046_875_f64, -0.75, -0.5, 0.0, 3.0, 1e4, 1e100] {
        let y = x + 1.0;
        let pdf = (-0.5 / y).exp() / TAU.sqrt() / y / y.sqrt();
        let z = (0.5 / y).sqrt();
        xsref::assert_close(levy_stable((x, 0.5, 1.0)), [pdf, erfc(z), erf(z)], 3e-13, x);
        xsref::assert_close(levy_stable((-x, 0.5, -1.0)), [pdf, erf(z), erfc(z)], 3e-13, x);
    }
    for x in [-1e100, -2.0, -1.0] {
        xsref::assert_close(levy_stable((x, 0.5, 1.0)), [0.0, 0.0, 1.0], EPS, x);
    }
}

#[test]
fn test_levy_stable_complement() {
    for alpha in [0.01, 0.1, 0.4, 0.99, 1.0 - 0.5 * EPS, 1.0, 1.0 + EPS, 1.3, 2.0 - EPS, 2.0] {
        for beta in [-1.0, -0.6, 0.0, 1e-20, 1.0 - 0.5 * EPS] {
            for x in [-1e100, -40.0, -1.0, 1e-320, 0.3, 5.0, 1e20] {
                let [_, cdf, sf] = levy_stable((x, alpha, beta));
                xsref::assert_close(cdf + sf, 1.0, 2e-13, (x, alpha, beta));
            }
        }
    }
}

#[test]
fn test_levy_stable_limits() {
    for alpha in [0.01, 1.0, 1.5, 2.0] {
        assert_eq!(levy_stable((-INF, alpha, 0.5)), [0.0, 0.0, 1.0]);
        assert_eq!(levy_stable((INF, alpha, 0.5)), [0.0, 1.0, 0.0]);
    }
    // A light tail that underflows
    xsref::assert_close(levy_stable((-8.0, 1.0, 1.0)), [0.0, 0.0, 1.0], EPS, ());
    // The density at the center is Γ(1 + 1/α) / π.
    let factorial: f64 = (1..=100).map(f64::from).product();
    xsref::assert_close(levy_stable((0.0, 0.01, 0.0)), [factorial / PI, 0.5, 0.5], 1e-11, ());
}

#[test]
fn test_levy_stable_unsupported() {
    for f in [levy_stable_pdf, levy_stable_cdf, levy_stable_sf] {
        for (x, alpha) in [(1.0, 0.0099), (1.1e100, 1.5), (-1.1e100, 1.5)] {
            assert_eq!(f(x, alpha, 0.5), None);
        }
    }
}

#[test]
fn test_levy_stable_domain() {
    let nan = f64::NAN;
    for f in [levy_stable_pdf, levy_stable_cdf, levy_stable_sf] {
        for (x, alpha, beta) in [
            (nan, 1.5, 0.5),
            (1.0, nan, 0.5),
            (1.0, 1.5, nan),
            (1.0, 0.0, 0.5),
            (1.0, 2.0 + 2.0 * EPS, 0.5),
            (INF, -1.0, 0.5),
            (1.0, 1.5, 1.0 + EPS),
        ] {
            assert!(f(x, alpha, beta).is_some_and(f64::is_nan), "{:?}", (x, alpha, beta));
        }
    }
}
