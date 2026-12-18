xsref::tests! {
    test_wright_bessel_f64: "wright_bessel", "d_d_d-d", |x| xsf::wright_bessel(x[0], x[1], x[2]);
    test_log_wright_bessel_f64: "log_wright_bessel", "d_d_d-d", |x| {
        xsf::log_wright_bessel(x[0], x[1], x[2])
    };
}

fn wright_bessel((a, b, x): (f64, f64, f64)) -> f64 {
    xsf::wright_bessel(a, b, x)
}

fn log_wright_bessel((a, b, x): (f64, f64, f64)) -> f64 {
    xsf::log_wright_bessel(a, b, x)
}

#[test]
fn test_log_wright_bessel_near_zero() {
    // Keep the precision when Phi is close to 1, where its logarithm is close to 0.
    // In the last three cases b is one ulp below 1, so log(Gamma(b)) is also close to 0.
    let b1 = 0.999_999_999_999_999_9;
    xsref::assert_cases(
        log_wright_bessel,
        9e-14,
        &[
            ((10.0, 1.0, 1e-3), 2.755_731_922_018_888_3e-10),
            ((10.0, 2.0, 1e-3), 2.505_210_838_512_792_5e-11),
            ((20.0, 1.0, 2.5), 1.027_579_405_828_041_2e-18),
            ((1e-4, 1.0, 1e-12), 1.000_057_715_007_667_5e-12),
            ((1e-4, 1.0, 1e-10), 1.000_057_715_007_667_5e-10),
            ((100.0, 1.0, 1.5), 1.607_265_432_188_200_3e-158),
            ((10.0, b1, 3.63e-10), 3.594_925_664_826_874e-17),
            ((100.0, b1, 2.5), -6.408_381_213_480_008e-17),
            ((1e-4, b1, 1e-20), -6.407_381_155_765e-17),
        ],
    );
}

#[test]
fn test_wright_bessel_large_a() {
    // unlike in xsf, the terms around the maximum term account for b (Arb)
    xsref::assert_cases(
        wright_bessel,
        1e-13,
        &[((5.0, 100.0, 1e12), 4.066_520_826_827_190_5e-147)], // was 3.3e-2 off
    );
    xsref::assert_cases(
        log_wright_bessel,
        1e-14,
        &[
            ((5.0, 100.0, 1e12), -337.077_220_869_952_3), // was 9.9e-5 off
            ((177.0, 177.0, 2.5), -737.509_837_141_777_4), // was 3.5e-7 off
        ],
    );
}

#[test]
fn test_wright_bessel_huge_x() {
    // unlike in xsf, no `int` overflow of k_max = 2147367898 and 2.3e9 (Arb)
    xsref::assert_cases(
        log_wright_bessel,
        1e-14,
        &[
            ((5.0, 0.0, 3.064e59), 12_884_207_403.503_17), // was -inf
            ((5.0, 0.0, 1e60), 15_691_925_841.974_194),    // was -inf
        ],
    );
    xsref::assert_cases(
        wright_bessel,
        0.0,
        &[((5.0, 0.0, 3.064e59), f64::INFINITY), ((5.0, 0.0, 1e60), f64::INFINITY)],
    );
}

#[test]
fn test_wright_bessel_peak() {
    // unlike in xsf, the terms around the maximum term instead of the integral (Arb)
    xsref::assert_cases(
        wright_bessel,
        1e-13,
        &[
            ((0.5, 100.0, 1e3), 3.411_236_758_044_524_3e-117), // was 5.1e-8 off
            ((1.0, 100.0, 1e5), 1.026_933_459_623_076_3e22),   // was NaN
        ],
    );
    xsref::assert_cases(
        log_wright_bessel,
        1e-14,
        &[((1.0, 100.0, 1e5), 50.683_449_183_697)], // was NaN
    );
}

#[test]
fn test_wright_bessel_small_a_large_x() {
    // Arb references.
    let abx = (1e-7, 0.5, 1e5);
    xsref::assert_cases(wright_bessel, 0.0, &[(abx, f64::INFINITY)]);
    xsref::assert_cases(log_wright_bessel, 1e-14, &[(abx, 99_999.447_026_181_52)]);
    xsref::assert_cases(wright_bessel, 1e-13, &[((0.01, 79.0, 1e3), 2.853_847_653_072_93e300)]);
}

#[test]
fn test_wright_bessel_asymptotic() {
    // unlike in xsf, the series around the maximum term just above Z = 14 + b^2 / (2 (1 + a)) (Arb)
    xsref::assert_cases(
        wright_bessel,
        1e-13,
        &[
            ((0.5, 10.0, 709.782_712_893_384_1), 2.680_788_404_494_657e48), // was 8.1e-8 off
            ((4.0, 1.0, 224_388.0), 11_866_812.621_349_995),                // was 1.5e-6 off
        ],
    );
}

#[test]
fn test_wright_bessel_asymptotic_overflow() {
    // Regression test: in the large-x asymptotic expansion, pow(Z, 0.5 - b) * exp(.../a * Z)
    // overflowed in exp (or underflowed in pow) before the product was formed, so the
    // finite results below were returned as inf. The last case overflows: it was NaN.
    // The asymptotic expansion has a relative error of up to ~1e-7 here.
    //
    // Unlike in xsf, these cases use the series around the maximum term.
    xsref::assert_cases(
        wright_bessel,
        1e-6,
        &[
            ((0.75, 20.0, 10.0_f64.powf(4.5)), 1.153_548_523_932_893_3e271),
            ((2.0, 30.0, 1e8), 3.980_356_527_302_694_7e298),
            ((2.0, 30.0, 1.077e8), 6.652_307_057_991_812e307),
            ((4.9, 80.0, 5e15), 3.334_148_696_466_592_6e91),
            ((4.9, 150.0, 4.9e18), f64::INFINITY),
        ],
    );
    xsref::assert_cases(
        wright_bessel,
        1e-12,
        &[
            ((4.0, 10.0, 2e13), 2.557_441_567_905_184e300),
            ((1.0, 120.0, 1e9), f64::INFINITY),
            ((2.0, 30.0, 1e308), f64::INFINITY),
        ],
    );
}

#[test]
fn test_log_wright_bessel_ax_overflow() {
    // a x overflows, but Z = (a x)^(1/(1+a)) of the asymptotic expansion does not (#2264)
    xsref::assert_cases(
        log_wright_bessel,
        1e-13,
        &[
            ((2.0, 30.0, 1e308), 8.772_053_214_638_599e102),
            ((4.9, 1.0, f64::MAX), 2.780_995_443_939_785e52),
        ],
    );

    let abx = (1.5, 0.3, 1.5e308);
    // The rounded exponent 1/(1+a) gives Z a relative error of about log(a*x) * eps.
    xsref::assert_cases(log_wright_bessel, 1e-12, &[(abx, 3.653_606_379_054_813_5e123)]);
    xsref::assert_cases(
        wright_bessel,
        0.0,
        &[(abx, f64::INFINITY), ((4.9, 1.0, f64::MAX), f64::INFINITY)],
    );
}

#[test]
fn test_wright_bessel_small_a() {
    // Unlike in xsf, the small-a central-moment expansion keeps full precision across b, x (Arb).
    xsref::assert_cases(
        wright_bessel,
        1e-14,
        &[
            ((1e-3, 1e-4, 9.0), 74.162_117_505_790_79), // was 9.3e-12 off
            ((1e-3, 0.0, 9.0), 73.343_488_395_151_2),   // was 8.9e-12 off
            ((1e-4, 0.0, 100.0), 2.703_606_807_972_109_4e41), // was 4.9e-12 off
            ((1e-3, 1e-3, 9.0), 81.533_854_433_943_53), // was 1.3e-11 off
            ((1e-3, 2e-3, 1.0), 0.008_170_469_851_098_084), // was 2.9e-12 off
            ((3e-5, 0.0, 101.0), 2.217_936_054_752_113_6e41), // was 6.2e-12 off
            ((1e-3, 50.0, 9.0), 1.286_243_759_933_415e-59), // was 9.5e-12 off
            ((1e-4, 70.0, 100.0), 1.505_653_019_952_824e-55), // was 9.6e-12 off
        ],
    );
    xsref::assert_cases(
        wright_bessel,
        2e-13,
        &[
            ((1e-5, 175.0, 700.0), 1.522_450_567_864_168_3e-12), // exp_rgamma path (v > 171)
            ((1e-6, 0.0, 715.0), 2.371_591_621_527_246e307),     // log-space overflow guard
        ],
    );
    xsref::assert_cases(
        log_wright_bessel,
        1e-14,
        &[
            ((1e-3, 1e-4, 9.0), 4.306_253_474_056_421), // was 2.2e-12 off
            ((1e-3, 0.0, 9.0), 4.295_153_726_212_741),  // was 2.1e-12 off
            ((1e-3, 1e-3, 9.0), 4.401_018_325_823_045), // was 2.8e-12 off
            ((1e-3, 2e-3, 1.0), -4.807_228_862_449_492), // was 6.0e-13 off
            ((1e-200, 0.0, 1e-200), -921.034_037_197_618_3), // was -inf (u0 == 0 underflow)
            ((1e-200, 1.0, 1e308), 1e308),              // large u0 rejected to asymptotic
        ],
    );
    xsref::assert_cases(
        wright_bessel,
        0.0,
        &[((1e-200, 0.0, 1e-200), 0.0), ((1e-200, 1.0, 1e308), f64::INFINITY)],
    );
}
