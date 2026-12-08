const ATOL: f64 = 1.5e-10;

/// Translated from `scipy.special.tests.test_basic.TestBessel.test_jvp`
#[test]
fn test_bessel_j_prime() {
    let jv0 = (xsf::bessel_j(1.0, 2.0) - xsf::bessel_j(3.0, 2.0)) * 0.5;
    xsref::np_assert_allclose!(&[xsf::bessel_j_prime(2.0, 2.0, 1)], &[jv0], atol = ATOL);
    assert!(xsf::bessel_j_prime(1e-20, -2.0, 1).is_nan());
    // zeros and infinities at x = ±0 have the sign of the leading term (DLMF 10.2.2)
    xsref::assert_cases(
        |(v, x, n)| xsf::bessel_j_prime(v, x, n),
        0.0,
        &[
            ((0.0, -0.0, 1), 0.0),
            ((2.0, -0.0, 1), -0.0),
            ((1.0, -0.0, 2), 0.0),
            ((1.0, 0.0, 2), -0.0),
            ((-3.0, 0.0, 1), -0.0),
            ((2.25, 0.0, 1), 0.0),
            ((-0.5, 0.0, 2), f64::INFINITY),
            ((-1.25, 0.0, 1), f64::INFINITY),
            ((-1.5, -0.0, 2), f64::NEG_INFINITY),
            ((1e-20, 0.0, 1), f64::INFINITY),
            ((-1e-20, 0.0, 1), f64::NEG_INFINITY),
        ],
    );
}

/// Translated from `scipy.special.tests.test_basic.TestBessel.test_yvp`
#[test]
fn test_bessel_y_prime() {
    let yvpr = (xsf::bessel_y(1.0, 0.2) - xsf::bessel_y(3.0, 0.2)) * 0.5;
    xsref::np_assert_allclose!(&[xsf::bessel_y_prime(2.0, 0.2, 1)], &[yvpr], atol = ATOL);
    // zeros and infinities at x = 0 have the sign of the dominant term (DLMF 10.2.3)
    xsref::assert_cases(
        |(v, x, n)| xsf::bessel_y_prime(v, x, n),
        0.0,
        &[
            ((0.5, 0.0, 2), f64::NEG_INFINITY),
            ((-1.25, 0.0, 1), f64::NEG_INFINITY),
            ((-0.5, 0.0, 3), f64::INFINITY),
            ((-1.5, 0.0, 1), -0.0),
        ],
    );
}

/// Translated from `scipy.special.tests.test_basic.TestBessel.test_ivp0`
#[test]
fn test_bessel_i_prime_0() {
    xsref::np_assert_allclose!(
        &[xsf::bessel_i(1.0, 2.0)],
        &[xsf::bessel_i_prime(0.0, 2.0, 1)],
        atol = ATOL
    );
}

/// Translated from `scipy.special.tests.test_basic.TestBessel.test_ivp`
#[test]
fn test_bessel_i_prime() {
    let y = f64::midpoint(xsf::bessel_i(0.0, 2.0), xsf::bessel_i(2.0, 2.0));
    xsref::np_assert_allclose!(&[xsf::bessel_i_prime(1.0, 2.0, 1)], &[y], atol = ATOL);
    assert!(xsf::bessel_i_prime(1e-20, -2.0, 1).is_nan());
    // infinities at x = 0 have the sign of the leading term (DLMF 10.25.2)
    xsref::assert_cases(
        |(v, x, n)| xsf::bessel_i_prime(v, x, n),
        0.0,
        &[
            ((-0.5, 0.0, 1), f64::NEG_INFINITY),
            ((-1.25, 0.0, 2), f64::NEG_INFINITY),
            ((1.0_f64.next_down(), 0.0, 2), f64::NEG_INFINITY),
            ((0.5, 0.0, 1024), f64::NEG_INFINITY),
        ],
    );
}

/// As in xsf where `I` overflows in a part (`ierr = 2`): the exact `Re I_250'` is 1.5958e308, but
/// the sum would mix the finite part of `I_249` with the overflowing one
#[test]
fn test_bessel_i_prime_overflow() {
    let di = xsf::bessel_i_prime(250.0, num_complex::c64(754.9, 0.001), 1);
    assert!(di.re.is_nan() && di.im.is_nan(), "{di}");
}

/// Translated from `scipy.special.tests.test_basic.TestBessel.test_kvp_v0n1`
#[test]
fn test_bessel_k_prime_v0n1() {
    let z = 2.2;
    xsref::np_assert_allclose!(
        &[-xsf::bessel_k(1.0, z)],
        &[xsf::bessel_k_prime(0.0, z, 1)],
        atol = ATOL
    );
}

/// Translated from `scipy.special.tests.test_basic.TestBessel.test_kvp_n1`
#[test]
fn test_bessel_k_prime_n1() {
    let (v, z) = (3.0, 2.2);
    let xc = -xsf::bessel_k(v + 1.0, z) + v / z * xsf::bessel_k(v, z);
    xsref::np_assert_allclose!(&[xsf::bessel_k_prime(v, z, 1)], &[xc], atol = ATOL);
}

/// Translated from `scipy.special.tests.test_basic.TestBessel.test_kvp_n2`
#[test]
fn test_bessel_k_prime_n2() {
    let (v, z) = (3.0, 2.2);
    let xc = (z * z + v * v - v) / (z * z) * xsf::bessel_k(v, z) + xsf::bessel_k(v + 1.0, z) / z;
    xsref::np_assert_allclose!(&[xsf::bessel_k_prime(v, z, 2)], &[xc], atol = ATOL);
}

#[test]
fn test_bessel_prime_large_n() {
    // `1 << n` overflowed for n >= 31 (and panicked in debug builds for n >= 32)
    xsref::assert_cases(
        |(v, x, n)| xsf::bessel_i_prime(v, x, n),
        1e-13,
        &[
            ((0.0, 50.0, 31), 2.297_645_414_977_523_4e20),
            ((0.0, 50.0, 32), 2.283_520_782_378_117_5e20),
        ],
    );
    // Arb
    xsref::assert_cases(
        |(v, x, n)| xsf::bessel_j_prime(v, x, n),
        1e-13,
        &[
            ((0.0, 10.0, 31), -0.057_250_936_023_276_89),
            ((0.0, 0.0, 1024), 0.024_927_805_892_979_545),
            ((0.0, 10.0, 1024), -0.020_981_599_175_626_32),
            ((800.0, 55.32, 517), 5e-324),
        ],
    );
    // Arb
    let (x, n) = (400.0, 1024);
    xsref::assert_close(xsf::bessel_i_prime(0.0, x, n), 5.519_550_156_901_217e171, 1e-13, (x, n));
    let (x, n) = (800.0, 1600);
    xsref::assert_close(xsf::bessel_k_prime(0.0, x, n), 4.330_376_304_759_045e-215, 1e-13, (x, n));
    // NaN where the terms underflow
    xsref::assert_nan(|(v, x, n)| xsf::bessel_i_prime(v, x, n), &[(1044.0, 2.5, 1024)]);
    xsref::assert_nan(|(v, x, n)| xsf::bessel_k_prime(v, x, n), &[(0.0, 776.0, 1024)]);
    // NaN where the sum cancels to below single precision
    xsref::assert_nan(|(v, x, n)| xsf::bessel_j_prime(v, x, n), &[(300.25, 400.0, 1024)]);
    // NaN where the shifted orders round to integers
    let (v, x, n) = (1.000_000_000_000_01, 200.0, 1024);
    xsref::assert_nan(|v| xsf::bessel_j_prime(v, x, n), &[v, 1.0_f64.next_up()]);
    xsref::assert_nan(|v| xsf::bessel_i_prime(v, x, n), &[v]);
}
