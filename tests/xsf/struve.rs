use crate::DENORM_MIN;

xsref::tests! {
    test_itstruve0_f64: "itstruve0", "d-d", |x| xsf::itstruve0(x[0]);
    test_it2struve0_f64: "it2struve0", "d-d", |x| xsf::it2struve0(x[0]);
}

#[test]
fn test_itstruve0_it2struve0_large_x() {
    // the Neumann series for 0.5 <= x < 40, and the asymptotic expansion beyond (mpmath)
    xsref::assert_cases(xsf::itstruve0, 1e-13, &[(29.75, 3.083_654_670_049_084_3)]);
    xsref::assert_cases(xsf::it2struve0, 1e-13, &[(24.45, 0.026_264_940_692_299_028)]);
    xsref::assert_cases(
        xsf::it2struve0,
        1e-15,
        &[(43.25, 0.014_760_727_000_063_827), (1000.0, 0.000_661_413_224_079_251_6)],
    );
    // These two fail if Euler's constant is truncated to 14 digits.
    xsref::assert_cases(
        xsf::itstruve0,
        5e-16,
        &[(39.0, 3.029_148_118_151_591), (40.0, 3.148_417_627_447_186)],
    );
    // from x = 40 (Arb `hypgeom`)
    xsref::assert_cases(xsf::itstruve0, 2e-15, &[(50.0, 3.244_522_325_991_606_5)]);
}

#[test]
fn test_itstruve0_subnormal() {
    // x^2/pi = 2.9e-324 rounds to the smallest subnormal.
    assert_eq!(xsf::itstruve0(3e-162), DENORM_MIN);
}

#[test]
fn test_it2struve0_small_x() {
    // the power series (Arb `hypgeom`)
    xsref::assert_cases(xsf::it2struve0, 1e-15, &[(0.25, 1.412_009_245_804_970_7)]);
}

xsref::tests! {
    test_itmodstruve0_f64: "itmodstruve0", "d-d", |x| xsf::itmodstruve0(x[0]);
}

#[test]
fn test_itmodstruve0_subnormal() {
    // x^2/pi = 2.9e-324 rounds to the smallest subnormal.
    assert_eq!(xsf::itmodstruve0(3e-162), DENORM_MIN);
}

#[test]
fn test_itmodstruve0_series_asymptotic() {
    // series for x <= 40, asymptotic expansion beyond (reference values from mpmath)
    xsref::assert_cases(
        xsf::itmodstruve0,
        4e-15,
        &[
            (12.5, 32_045.561_159_494_297),
            (21.25, 151_236_397.186_908_4),
            (37.5, 1.280_693_999_522_079e15),
            (45.0, 2.107_522_588_189_009_7e18),
            (110.0, 2.265_187_556_512_247_2e46),
        ],
    );
}

xsref::tests! {
    test_struve_h_f64: "struve_h", "d_d-d", |x| xsf::struve_h(x[0], x[1]);
    test_struve_l_f64: "struve_l", "d_d-d", |x| xsf::struve_l(x[0], x[1]);
}

fn struve_h((v, z): (f64, f64)) -> f64 {
    xsf::struve_h(v, z)
}

fn struve_l((v, z): (f64, f64)) -> f64 {
    xsf::struve_l(v, z)
}

#[test]
fn test_struve_l_near_half_integer() {
    // asymptotic expansion, which is exact at half-integers for L_v - I_{-v} (reference
    // values from mpmath)
    xsref::assert_cases(
        struve_l,
        2e-12,
        &[
            ((0.5, 13.0), 48_951.351_990_355_41),
            ((-7.499_999_999_7, 15.0), 50_900.655_128_588_08),
            ((-15.500_000_1, 15.0), 162.742_950_300_856_3),
        ],
    );
}

#[test]
fn test_struve_h_l_accurate() {
    // near the asymptotic expansion's threshold, a large leading-term exponent, one that
    // overflows (so the Bessel series wins), and L near v = -k - 1/2 (reference values from Arb)
    xsref::assert_cases(
        struve_h,
        4e-15,
        &[
            ((1.25, 24.3125), 1.212_287_286_917_358_4),
            ((-4.625, 7.75e-85), 9.505_033_476_174_251e305),
            ((-26.875, 6e-9), 5.884_482_434_547_347e245),
            ((800.0, 320.0), 2.599_493_516_768_558e-215),
        ],
    );
    xsref::assert_cases(
        struve_l,
        4e-15,
        &[
            ((-11.499_999_924_029_11, 11.98), 87.982_999_403_718_21),
            ((-10.500_000_254_090_715, 12.125), 247.092_250_919_801_02),
        ],
    );
}

#[test]
fn test_struve_h_bessel_series_no_underflow() {
    // large orders, where the coefficients (z/2)^n / n! of the Bessel series are large, but no
    // Bessel function underflows (reference values from Arb)
    xsref::assert_cases(
        struve_h,
        4e-15,
        &[
            ((780.375, 288.375), 6.404_200_113_649_084e-237),
            ((824.75, 320.125), 1.232_368_280_124_034_4e-232),
        ],
    );
}

#[test]
fn test_struve_h_l_power_series_cancellation() {
    // power series whose largest term is 4e4 to 2e8 times the sum (reference values from Arb)
    xsref::assert_cases(
        struve_h,
        1e-15,
        &[
            ((-7.555, 15.3), 6.617_629_020_047_206e-5),
            ((0.06, 13.18), 0.000_323_590_515_247_530_25),
        ],
    );
    xsref::assert_cases(struve_l, 1e-15, &[((-34.03, 23.55), -0.000_412_097_474_182_587_1)]);
}

#[test]
fn test_struve_h_l_large_order() {
    // leading terms that over- or underflow in f64 (reference values from Arb)
    xsref::assert_cases(struve_h, 1e-15, &[((992.0625, 393.3125), 4.561_590_588_241_463e-270)]);
    xsref::assert_cases(
        struve_l,
        1e-15,
        &[
            ((-176.75, 135.8125), 2_409_448_390_992.781_7),
            ((-421.75, 238.5), -4.365_343_490_813_207_5e45),
        ],
    );
}

#[test]
fn test_struve_h_l_large_order_extremes() {
    // H below v near underflow, and L near overflow (reference values from Arb)
    xsref::assert_cases(
        struve_h,
        1e-15,
        &[
            ((1300.0, 564.0), 4.853_255_341_549_292e-302),
            ((1570.0, 740.0), 1.390_785_716_160_306_9e-307),
        ],
    );
    xsref::assert_cases(
        struve_l,
        1e-15,
        &[
            ((-500.0, 100.0), -7.422_061_295_134_686e280),
            ((-870.0, 304.0), -6.633_444_125_668_699e278),
        ],
    );
}

#[test]
fn test_struve_h_turning_point() {
    // Arb via the hypergeometric series (DLMF 11.2.1)
    xsref::assert_cases(
        struve_h,
        1e-15,
        &[
            ((1640.0, 1629.0), 1.593_742_970_459_715e210),
            ((2343.0, 2342.0), 1.225_919_005_466_829e308),
        ],
    );
}

#[test]
fn test_struve_l_large_z_iv() {
    // the large-z expansion, where `iv` of large order was the largest error (Arb)
    xsref::assert_cases(
        struve_l,
        1e-15,
        &[
            ((-520.0625, 361.0), 33_718_042_048.289_43),
            ((-441.5625, 306.0), 200_138_468.051_341_92),
            ((-1010.375, 701.5), 3.838_949_295_084_25e22),
        ],
    );
}

#[test]
fn test_struve_h_l_zero_negative_half_order() {
    // H and L of order -n - 1/2 are (-1)^n J and I of order n + 1/2 (DLMF 11.4.3-4), so they vanish
    // at 0.
    for v in [-1.5, -2.5, -100.5, -2_147_483_648.5] {
        assert_eq!(xsf::struve_h(v, 0.0), 0.0);
        assert_eq!(xsf::struve_l(v, 0.0), 0.0);
    }
}
