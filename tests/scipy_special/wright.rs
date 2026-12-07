//! based on <https://github.com/scipy/scipy/blob/main/scipy/special/tests/test_wrightomega.py>

use core::f64::consts::PI;
use num_complex::c64;

const INF: f64 = f64::INFINITY;

#[test]
fn test_wrightomega_nan() {
    let nan = f64::NAN;
    xsref::assert_nan(
        xsf::wrightomega,
        &[c64(nan, 0.0), c64(0.0, nan), c64(nan, nan), c64(nan, 1.0), c64(1.0, nan)],
    );
}

#[test]
fn test_wrightomega_inf_branch() {
    xsref::assert_cases(
        xsf::wrightomega,
        0.0,
        &[
            (c64(-INF, PI / 4.0), c64(0.0, 0.0)),
            (c64(-INF, -PI / 4.0), c64(0.0, -0.0)),
            (c64(-INF, 3.0 * PI / 4.0), c64(-0.0, 0.0)),
            (c64(-INF, -3.0 * PI / 4.0), c64(-0.0, -0.0)),
        ],
    );
}

#[test]
fn test_wrightomega_inf() {
    let pts = [c64(INF, 10.0), c64(-INF, 10.0), c64(10.0, INF), c64(10.0, -INF)];
    xsref::assert_cases(xsf::wrightomega, 0.0, &pts.map(|z| (z, z)));
}

#[test]
fn test_wrightomega_huge() {
    // reference values from scipy.special.wrightomega
    for (im, re) in [(1e51, -117.431_839_742_696_33), (1e308, -709.196_208_642_166)] {
        for z in [c64(0.0, im), c64(0.0, -im)] {
            let res = xsf::wrightomega(z);
            xsref::assert_close(res.re, re, 1e-15, z);
            xsref::assert_close(res.im, z.im, 0.0, z);
        }
    }
    // |z| overflows, but omega(z) rounds to z
    let z = c64(1.3e308, 1.3e308);
    xsref::assert_close(xsf::wrightomega(z), z, 0.0, z);
}

#[test]
fn test_wrightomega_pi_inside_strip() {
    // `y = +-PI` is inside the strip `|y| < pi`, so that `omega(conj(z)) = conj(omega(z))` (mpmath)
    for (x, re, im) in [
        (-60.0, -8.756_510_762_696_52e-27, 1.072_363_287_723_564_2e-42),
        (-3.0, -0.052_469_097_457_714_87, 6.781_426_556_467_746e-18),
        (-2.0, -0.158_594_339_563_039_37, 2.308_304_536_576_337_7e-17),
        (-1.5, -0.301_709_562_684_336, 5.291_317_630_438_808e-17),
    ] {
        for (z, im) in [(c64(x, PI), im), (c64(x, -PI), -im)] {
            let res = xsf::wrightomega(z);
            xsref::assert_close((res.re, res.im), (re, im), 1e-15, z);
        }
    }
    // underflowing to the signed zeros of `exp(z)`
    let neg_zero = c64(-0.0, -0.0);
    xsref::assert_cases(
        xsf::wrightomega,
        0.0,
        &[(c64(-800.0, -PI), neg_zero), (c64(-INF, -PI), neg_zero)],
    );

    // the wing beyond the cut, `omega(z) = z - pi i - ln(pi i - z)` (mpmath)
    let z = c64(-1e300, PI.next_up());
    xsref::assert_close(xsf::wrightomega(z).im, 3.216_245_299_353_273e-16, 1e-15, z);
}

#[test]
fn test_wrightomega_singular() {
    let w = c64(-1.0, 0.0);
    xsref::assert_cases(xsf::wrightomega, 0.0, &[(c64(-1.0, PI), w), (c64(-1.0, -PI), w)]);
}

#[test]
fn test_wrightomega_real_infinities() {
    xsref::assert_cases(xsf::wrightomega::<f64>, 0.0, &[(-INF, 0.0), (INF, INF)]);
}

#[test]
fn test_wrightomega_real_nan() {
    xsref::assert_nan(xsf::wrightomega::<f64>, &[f64::NAN]);
}

#[test]
fn test_wrightomega_real_series_crossover() {
    // the neighbours of the crossover at 1e20 (mpmath)
    let x = 1e20_f64;
    xsref::assert_cases(
        xsf::wrightomega::<f64>,
        2.0 * f64::EPSILON,
        &[
            (x.next_down(), 99_999_999_999_999_983_569.948),
            (x.next_up(), 100_000_000_000_000_016_337.948),
        ],
    );
}

#[test]
fn test_wrightomega_exp_approximation_crossover() {
    // the neighbours of the crossover at -50, towards and away from 0 (mpmath)
    let x = -50.0_f64;
    xsref::assert_cases(
        xsf::wrightomega::<f64>,
        2.0 * f64::EPSILON,
        &[(x.next_up(), 1.928_749_847_963_931_5e-22), (x.next_down(), 1.928_749_847_963_904_2e-22)],
    );
}

#[test]
fn test_wrightomega_real_versus_complex() {
    // x = np.linspace(-500, 500, 1001)
    for x in (-500..=500).map(f64::from) {
        xsref::assert_close(xsf::wrightomega(c64(x, 0.0)).re, xsf::wrightomega(x), 1e-14, x);
    }
}
