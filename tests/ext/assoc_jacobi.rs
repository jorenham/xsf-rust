use xsf::{eval_assoc_jacobi, eval_jacobi};

fn assoc_jacobi((n, alpha, beta, c, x): (i32, f64, f64, f64, f64)) -> f64 {
    eval_assoc_jacobi(n, alpha, beta, c, x)
}

#[test]
fn test_eval_assoc_jacobi() {
    // The terminating 4F3 sums of DLMF 18.30.5, in exact rational arithmetic
    xsref::assert_cases(
        assoc_jacobi,
        4e-15,
        &[
            ((5, 0.5, 1.5, 0.25, 0.3), 0.562_205_238_882_821),
            ((20, 2.0, -0.5, 1.5, -0.7), -0.343_386_737_360_609),
            ((50, 3.5, 0.25, 2.5, 0.9), 2.713_690_323_101_953),
            ((10, 1.0, 2.0, 0.5, 2.5), 5_557_778.677_163_233),
            ((30, 0.75, 4.0, 3.0, -1.5), 7_293_373_193_941.288),
            ((12, -0.5, 6.0, -0.75, 0.6), -2.539_738_685_558_594_6),
            ((7, 1.25, -0.25, 9.5, -1.0), -6.083_893_300_600_433),
            ((9, 2.5, 0.5, 4.0, 1.0), 17.617_027_062_029_877),
        ],
    );
    // Growth followed by decay and near poles, by Arb at the exact binary64 inputs
    xsref::assert_cases(
        assoc_jacobi,
        1e-15,
        &[
            ((80, -81.0, 0.3, 0.2, 0.9), 0.138_661_579_678_948_63),
            ((60, 0.5, -61.0, 0.1, -0.8), 0.415_509_022_650_026_15),
            ((200, -201.0, 284.5, -40.5, 0.9), 4.776_572_468_640_451e96),
            ((10_000, 0.25, -0.75, -9999.25, 64.0), 0.0),
            ((2, -3.0, 1e-100, 0.5, 0.5), -1.544_444_444_444_444_5e-100),
            ((2, -0.5, 1e-16, -0.75, 0.5), 6.333_333_333_333_335e-17),
        ],
    );
    // near zeros
    xsref::assert_cases(
        assoc_jacobi,
        1e-15,
        &[
            ((20, 1.5, 0.5, 0.75, 0.94), -0.002_885_769_548_762_581_7),
            ((20, 1.5, 0.5, 0.75, -0.989), -0.009_302_520_607_695_59),
        ],
    );
    // DLMF 18.30.7 (associated Legendre polynomials), by Arb
    xsref::assert_cases(
        assoc_jacobi,
        1e-15,
        &[
            ((10, 0.0, 0.0, 0.5, 0.3), 0.323_986_997_007_523_3),
            ((25, 0.0, 0.0, 2.75, -0.8), 0.494_551_333_305_082_2),
        ],
    );
    // The exact rational recurrence: 2c + α + β = -2k for some k, where the 4F3 is singular, or
    // close to 0, coefficient denominators that cancel in f64 (exact binary inputs), and
    // C_{c+1} = 0, where p_n is a multiple of a small or zero p_1; exact zeros of A x + B and C
    // (the last past an intermediate overflow), and odd n with α = β at small x
    let h = 2.0_f64.powi(-30);
    xsref::assert_cases(
        assoc_jacobi,
        4e-15,
        &[
            ((6, -0.5, -0.5, 0.5, 0.3), 0.190_497_417_249_417_2),
            ((5, 0.5, 0.5, -2.5, 0.7), 0.0),
            ((3, 0.5, -0.5, 1e-8, 0.3), -0.307_500_003_792_5),
            ((1, -0.25, -0.75, 2.0_f64.powi(-55), 0.5), 1.0),
            ((1, -0.75, (-0.75_f64).next_up(), 0.75, 0.5), 2.857_142_857_142_856_3),
            ((1, -0.75, (-0.75_f64).next_up(), 0.5, 0.5), 1_125_899_906_842_623.9),
            ((3, 0.0, 0.0, (-1.0_f64).next_up(), 3.0 * 2.0_f64.powi(-54)), 0.75_f64.next_down()),
            ((30, -0.75, 0.25_f64.next_up(), -0.25, 4.0), 9_380_522_630.630_346),
            ((40, -h, 1.0 - h, h - 1.0, 4.0), 0.0),
            ((60, 3.5, 8.5, -6.5, 4.0), 0.0),
            ((400, 0.25, -0.75, -399.25, 4.0), 0.0),
            // The terms cancel exactly in the last step: p_0, ..., p_3 = 1, 2, 1, 0.
            ((3, 0.0, 0.0, -1.5, 0.5), 0.0),
            ((3, 0.0, 0.0, 0.5, 0.0), 0.0),
            ((3, 0.0, 0.0, 0.5, 1e-100), -1.980_952_380_952_381e-100),
            ((21, 1.5, 1.5, 2.25, -1e-20), -1.112_355_731_840_216_7e-19),
        ],
    );

    // A removable pole at α = -1/8, so the condition number in α is about 1e16
    let p = eval_assoc_jacobi(2, (-0.125_f64).next_up(), -0.375, -0.75, 0.5);
    assert!((p - 2.440_177_689_540_709e-17).abs() < 1e-16);

    for (n, alpha, beta, x) in [(0, 1.0, 2.0, 0.5), (7, 0.0, 0.0, 0.3), (40, 2.5, -0.5, -0.9)] {
        let p = eval_jacobi(n, alpha, beta, x);
        assert_eq!(eval_assoc_jacobi(n, alpha, beta, 0.0, x), p);
    }
    assert_eq!(eval_assoc_jacobi(0, 1.0, 2.0, -1.0, f64::NAN), 1.0);
    assert_eq!(eval_assoc_jacobi(400, 0.0, 0.0, 0.5, 4.0), f64::INFINITY);
    assert_eq!(eval_assoc_jacobi(3, 0.0, 0.0, 0.5, 1e300), f64::INFINITY);

    // n < 0, poles of the coefficients at k + c = -1 and 2(k + c) + α + β = 0 (with α ≠ β), and
    // a pole past an overflow
    xsref::assert_nan(
        assoc_jacobi,
        &[
            (-1, 1.0, 2.0, 0.5, 0.5),
            (2, 0.0, 0.0, -2.0, 1e308),
            (5, 0.0, 0.0, -4.0, 1e308),
            (1, 1.0, 2.0, -1.0, 0.5),
            (5, 1.0, 2.0, -3.0, 0.5),
            (3, 1.0, 0.0, -0.5, 0.5),
            (3, 1.0, 2.0, 0.5, f64::NAN),
            (3, 1.0, 2.0, f64::NAN, 0.5),
            // The exact value is 1, but cancellation of over 69,000 bits exhausts the replay.
            (140, 0.0, 0.0, -70.5, 1e300),
        ],
    );
}
