use core::f64::consts::TAU;

const ATOL: f64 = 1.5e-15;

/// Translated from `scipy.special.tests.test_basic.TestSystematic.test_diric`
#[test]
fn test_diric() {
    // Test behavior near multiples of tau. Regression test for scipy/scipy#4001.
    let (n_odd, n_even) = ([1, 5, 25], [2, 4, 24]);
    xsref::np_assert_allclose!(n_odd.map(|n| xsf::diric(n, TAU + 1e-9)), [1.0; 3], atol = ATOL);
    xsref::np_assert_allclose!(n_odd.map(|n| xsf::diric(n, TAU + 1e-15)), [1.0; 3], atol = ATOL);
    xsref::np_assert_allclose!(n_even.map(|n| xsf::diric(n, TAU + 1e-9)), [-1.0; 3], atol = ATOL);

    // Test at some values not near a multiple of pi
    let x = [0.1 * TAU, 0.2 * TAU, 0.3 * TAU, 0.4 * TAU];
    let octave_result = [
        0.872_677_996_249_965,
        0.539_344_662_916_632,
        0.127_322_003_750_035,
        -0.206_011_329_583_298,
    ];
    xsref::np_assert_allclose!(x.map(|x| xsf::diric(3, x)), &octave_result, atol = ATOL);
}

#[test]
fn test_diric_near_tau_and_large_n() {
    // reference values from mpmath (80 dps)
    xsref::assert_cases(
        |(n, x)| xsf::diric(n, x),
        1e-15,
        &[
            ((3, TAU + 1e-6), 0.999_999_999_999_666_7),
            ((1000, 2.0 * TAU + 1e-8), 0.999_999_999_995_833_3),
            ((1 << 30, 1e-7), -0.005_147_813_091_498_542_5),
            ((u32::MAX, -1e-7), 0.004_191_549_762_497_768),
        ],
    );
}
