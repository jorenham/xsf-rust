use core::f64::consts::PI;

#[test]
fn test_bivariate_normal_cdf() {
    let bvn = |(h, k, r)| xsf::bivariate_normal_cdf(h, k, r);
    // mpmath: the integral of npdf(x) * ncdf((k - r*x) / sqrt(1 - r^2)) over x <= h
    xsref::assert_cases(
        bvn,
        1e-14,
        &[
            ((1.0, 2.0, 0.2), 0.825_336_189_341_017_8),
            ((-0.5, 0.3, -0.6), 0.101_592_099_747_496_54),
            ((2.0, -1.0, 0.8), 0.158_655_206_571_701_87),
            ((0.4, 0.7, -0.95), 0.413_466_121_994_546_5),
            ((-1.5, -2.0, 0.99), 0.022_749_515_662_487_264),
            ((3.0, 3.0, -0.999), 0.997_300_203_936_739_8),
            // inside the other margin, where the Genz rule stays (Arb, unchanged from xsf)
            ((-1.5, 2.0, -0.5), 0.058_603_699_607_869_56),
        ],
    );

    // tails, with the same mpmath reference
    xsref::assert_cases(
        bvn,
        1e-13,
        &[
            ((-9.7, -5.1, -0.91), 2.024_467_204_119_687e-270),
            ((-7.1, -9.9, -0.85), 2.122_919_138_611_580_3e-214),
            ((-2.0, -3.0, -0.5), 2.070_170_677_124_85e-8),
            ((-9.7, -8.9, 0.29), 1.891_416_212_000_242_4e-32),
            ((-2.74e-7, -2.74e-7, -0.999_999_999_999_999_9), 3.650_845_087_604_527e-306),
            ((-9.96, -1.37, 0.277), 1.060_108_852_508_866_8e-23),
            ((-9.5, -5.7, 0.92), 1.049_451_507_536_259_1e-21),
            ((-2.3, -9.6, 0.87), 3.997_221_205_726_240_6e-22),
            ((-9.9, -3.0, 0.83), 2.081_375_219_493_206e-23),
            ((-35.0, -14.0, 0.78), 1.124_910_706_472_406_2e-268),
        ],
    );

    // Arb quadrature of Plackett's integral at the exact f64 inputs, one or more per integration
    // rule of the conditional tail
    xsref::assert_cases(
        bvn,
        f64::EPSILON,
        &[
            ((-9.5, 9.0, -0.94), 4.953_548_914_486_861e-22),
            ((-20.0, 20.03, -0.9999), 1.248_832_674_538_533_5e-89),
            ((-8.0, -7.6, 0.935), 3.047_235_981_623_419e-16),
            ((-1.0, -1.0, -0.8), 5.624_443_371_187_701e-5),
            ((-1.0, -2.6, -0.25), 0.000_174_810_659_265_534_38),
            ((-7.0, -4.0, -0.9), 1.553_284_359_534_251_4e-136),
            ((-4.0, -3.8, 0.9), 1.569_239_259_296_538_5e-5),
            ((-7.0, -5.0, 0.5), 6.365_749_399_854_04e-14),
            ((-10.0, -9.0, 0.9), 4.403_457_424_479_533_4e-24),
            // small-r Plackett branch; passes on master too (coverage only)
            ((-3.5, -0.3, 0.1), 0.000_123_313_971_196_844_1),
            ((-2.1, -3.8, 0.35), 1.679_978_944_654_819e-5),
            ((-3.4, -3.9, 0.75), 1.574_515_159_653_642_7e-5),
        ],
    );

    // `phid(-38)` underflows to 0, but `P` doesn't (mpmath: 2.0e-316)
    for (h, k) in [(-38.0, -34.0), (-34.0, -38.0)] {
        assert!(xsf::bivariate_normal_cdf(h, k, 0.9) > 0.0);
    }

    // orthant probability
    for r in [-1.0, -0.8, -0.5, 0.0, 0.5, 0.95, 1.0] {
        let p = xsf::bivariate_normal_cdf(0.0, 0.0, r);
        xsref::assert_close_atol(p, 0.25 + r.asin() / (2.0 * PI), 0.0, 1e-15, (0.0, 0.0, r));
    }

    let inf = f64::INFINITY;
    xsref::assert_cases(
        bvn,
        0.0,
        &[
            ((-inf, 0.0, 0.5), 0.0),
            ((inf, inf, 0.5), 1.0),
            // huge |dh| and |dk| (were NaN)
            ((1e70, 38.0, 0.97), 1.0),
            ((-1e200, -1e200, 0.5), 0.0),
            // below 2^-1075 (Arb), as in xsf
            ((-30.0, -25.0, -0.5), 0.0),
        ],
    );
    assert_eq!(bvn((inf, 1.0, 0.5)), xsf::ndtr(1.0));
    xsref::assert_nan(bvn, &[(f64::NAN, 0.0, 0.5), (1.0, -1.0, f64::NAN), (f64::NAN, -41.0, 0.5)]);
}

#[test]
fn test_trivariate_normal_cdf() {
    let tvn = |[h1, h2, h3, r12, r13, r23, eps]: [f64; 7]| {
        xsf::trivariate_normal_cdf(h1, h2, h3, r12, r13, r23, eps)
    };
    // P(X < 0, Y < 0, Z < 0) = 1 / 4 for the equicorrelation matrix with rho = 1/2
    let input = [0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1e-7];
    xsref::assert_close_atol(tvn(input), 0.25, 0.0, 1e-15, input);

    // mpmath: the integral of npdf(x) * bivariate_normal_cdf(...) over x <= h1
    xsref::assert_cases(
        tvn,
        1e-14,
        &[
            ([0.5, -0.3, 1.2, 0.3, -0.2, 0.5, 1e-14], 0.292_929_637_622_110_7),
            ([-1.0, 0.0, 1.0, 0.9, 0.8, 0.7, 1e-14], 0.157_894_486_614_603_12),
            ([1.0, 2.0, -0.5, -0.4, 0.6, -0.1, 1e-14], 0.292_319_806_202_785_64),
            // permuting the variables describes the same event
            ([1.2, 0.5, -0.3, -0.2, 0.5, 0.3, 1e-14], 0.292_929_637_622_110_7),
        ],
    );

    // X3 = -X2, the difference of two bivariate CDFs (Arb), as in xsf
    let input = [0.5, 1.0, 0.5, 0.3, -0.3, -1.0, 1e-7];
    xsref::assert_close(tvn(input), 0.359_940_384_547_684_6, f64::EPSILON, input);

    // independent variables
    let p_ref = xsf::ndtr(1.0) * xsf::ndtr(-0.5) * xsf::ndtr(0.25);
    xsref::assert_cases(tvn, 1e-15, &[([1.0, -0.5, 0.25, 0.0, 0.0, 0.0, 1e-7], p_ref)]);

    let inf = f64::INFINITY;
    xsref::assert_cases(
        tvn,
        0.0,
        &[
            ([-inf, 0.0, 0.0, 0.2, -0.3, 0.4, 1e-7], 0.0),
            ([inf, inf, inf, 0.2, -0.3, 0.4, 1e-7], 1.0),
        ],
    );
    assert_eq!(
        tvn([1.0, inf, 2.0, 0.2, -0.3, 0.4, 1e-7]),
        xsf::bivariate_normal_cdf(1.0, 2.0, -0.3)
    );
    xsref::assert_nan(
        tvn,
        &[
            // invalid correlations
            [0.0, 0.0, 0.0, 1.1, 0.0, 0.0, 1e-7],
            [0.0, 0.0, 0.0, 0.9, 0.9, -0.9, 1e-7],
            [f64::NAN, 0.0, 0.0, 0.0, 0.0, 0.0, 1e-7],
        ],
    );
}
