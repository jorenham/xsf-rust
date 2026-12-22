use core::f64::consts::PI;
use num_complex::c64;
use num_traits::ToPrimitive;

/// Ported from `scipy.special.tests.test_basic.TestSphericalHarmonics.test_all`
#[test]
fn test_sph_harm_y_vs_all() {
    let cases = [
        [0, 0],
        [0, 3],
        [3, 0],
        [2, 4],
        [7, 1],
        [7, 4],
        [7, 5],
        [10, 1],
        [10, 4],
        [10, 5],
        [10, 9],
        [50, 1],
        [50, 4],
        [50, 5],
        [50, 9],
        [50, 14],
    ];
    let args = [
        (0.0, 0.0),
        (PI / 4.0, PI / 6.0),
        (PI / 2.0, PI / 3.0),
        (3.0 * PI / 4.0, PI),
        (PI, 2.0 * PI / 3.0),
    ];

    for [n_max, m_max] in cases {
        for (theta, phi) in &args {
            test_sph_harm_y_vs_all_single(n_max, m_max, *theta, *phi);
        }
    }
}

fn test_sph_harm_y_vs_all_single(n_max: usize, m_max: usize, theta: f64, phi: f64) {
    const RTOL: f64 = 1e-5;
    const ATOL: f64 = 1e-8;

    let y_all = xsf::sph_harm_y_all(n_max, m_max, theta, phi);
    assert_eq!(y_all.shape(), (n_max + 1, 2 * m_max + 1));

    let m_max = m_max.to_isize().unwrap();
    for n in 0..=n_max {
        for m in -m_max..=m_max {
            let expected = xsf::sph_harm_y(n, m, theta, phi);
            xsref::assert_close_atol(y_all[(n, m)], expected, RTOL, ATOL, (n, m, theta, phi));
        }
    }
}

// Basic smoke tests for functionality
#[test]
fn test_sph_harm_y_basic() {
    // Test Y_0^0 at theta=0, phi=0 should be sqrt(1/(4*pi))
    let expected = c64((4.0 * PI).sqrt().recip(), 0.0);
    xsref::assert_close(xsf::sph_harm_y(0, 0, 0.0, 0.0), expected, 1e-14, (0, 0, 0.0, 0.0));
}

#[test]
fn test_sph_harm_y_phase() {
    // The sign of an exactly zero phase is kept.
    let zero = xsf::sph_harm_y(1, -1, 1.0, 0.0).im;
    assert_eq!(zero.to_bits(), (-0.0_f64).to_bits());

    // Arb evaluated at the exact binary64 angles.
    let cases = [
        (10, 1.5, 6.1, c64(-0.136_584_685_692_695_8, -0.511_259_417_163_415_4)),
        (7, 1.0, 1e22, c64(-0.259_174_761_072_709_65, 0.299_865_277_232_319_9)),
    ];
    for (m, theta, phi, expected) in cases {
        let all = xsf::sph_harm_y_all(10, 10, theta, phi)[(10, m)];
        for actual in [xsf::sph_harm_y(10, m, theta, phi), all] {
            xsref::assert_close(actual, expected, 3.0 * f64::EPSILON, (m, theta, phi));
        }
    }
}

#[test]
fn test_sph_harm_y_scaled_diagonal() {
    // Arb evaluated at the exact binary64 angles.
    let actual = xsf::sph_harm_y(2400, 850, 0.4, 1.2);
    xsref::assert_close(
        [actual.re, actual.im],
        [-0.408_905_152_969_318_84, 0.662_200_443_587_074_7],
        1e-12,
        (2400, 850, 0.4, 1.2),
    );
}

#[test]
fn test_sph_harm_y_subnormal_projection() {
    let theta = f64::from_bits(0x3f10_3ba3_f94e_ae3b);
    let phi = f64::from_bits(0x3f84_1b2f_769c_f0e0);
    // Arb gives P in units of MIN_SUBNORMAL as 0.60, and each projection as 0.424.
    // Projecting the rounded P would give one unit in both components.
    let p = xsf::sph_legendre_p(100, 80, theta);
    xsref::assert_close(p, f64::from_bits(1), 0.0, (100, 80, theta));
    let all = xsf::sph_harm_y_all(100, 80, theta, phi);
    for harmonic in [xsf::sph_harm_y(100, 80, theta, phi), all[(100, 80)]] {
        xsref::assert_close(harmonic, c64(0.0, 0.0), 0.0, (100, 80, theta, phi));
    }
}

#[test]
fn test_sph_harm_y_all_basic() {
    let y_all = xsf::sph_harm_y_all(1, 1, PI / 2.0, 0.0);

    assert_eq!(y_all.shape(), (2, 3));
    assert!(y_all[(0, 0)].norm() > 0.0);
}

#[test]
fn test_scipy_compatibility() {
    const ATOL: f64 = 1.5e-8;

    // Verify that our implementation matches scipy.special.sph_harm_y_all
    let y_all = xsf::sph_harm_y_all(3, 1, PI / 4.0, PI / 6.0);

    // Expected scipy output with reasonable tolerance for floating-point differences
    let expected = [
        [c64(0.282_094_79, 0.0), c64(0.0, 0.0), c64(0.0, 0.0)],
        [
            c64(0.345_494_15, 0.0),
            c64(-0.211_571_09, -0.122_150_63),
            c64(0.211_571_09, -0.122_150_63),
        ],
        [
            c64(0.157_695_78, 0.0),
            c64(-0.334_523_27, -0.193_137_1),
            c64(0.334_523_27, -0.193_137_1),
        ],
        [
            c64(-0.131_937_76, 0.0),
            c64(-0.296_859_95, -0.171_392_17),
            c64(0.296_859_95, -0.171_392_17),
        ],
    ];

    assert_eq!(y_all.shape(), (expected.len(), 3));

    for (n, row_expected) in expected.into_iter().enumerate() {
        let row_actual = [0, 1, -1].map(|m| y_all[(n, m)]);
        xsref::assert_close_atol(row_actual, row_expected, 0.0, ATOL, n);
    }
}
