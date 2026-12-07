//! Translated from `scipy.special.tests.test_logsumexp` at
//! <https://github.com/scipy/scipy/blob/5a7df53/scipy/special/tests/test_logsumexp.py>

use core::f64::consts::{E, LN_2};
use xsref::np_assert_allclose;

/// Corresponds to `TestLogSumExp.test_logsumexp`.
#[test]
fn test_logsumexp() {
    // default rtol of `xp_assert_close`
    let rtol: f64 = f64::EPSILON.sqrt() * 4.0;

    // Test with zero-size array
    xsref::assert_close(xsf::logsumexp([]), f64::NEG_INFINITY, 0.0, "[]");

    // Test whether logsumexp() function correctly handles large inputs.
    let xs = (0..200).map(f64::from).collect::<Vec<f64>>();
    let desired = xs.iter().copied().map(f64::exp).sum::<f64>().ln();
    xsref::assert_close(xsf::logsumexp(&xs), desired, rtol, "0..200");

    // Now test with large numbers
    xsref::assert_cases(xsf::logsumexp, rtol, &[([1000.0, 1000.0], 1000.0 + LN_2)]);

    let (x, n) = (10_000.0, 1_000);
    let desired = x + (n as f64).ln();
    xsref::assert_close(xsf::logsumexp(vec![x; n]), desired, rtol, "[1e4; 1000]");

    let ys = vec![1e-40; 1_000_000];
    let xs = ys.iter().copied().map(f64::ln).collect::<Vec<f64>>();
    let desired = ys.iter().sum::<f64>();
    xsref::assert_close(xsf::logsumexp(&xs).exp(), desired, rtol, "[ln(1e-40); 1e6]");

    // Handling special values properly
    xsref::assert_nan(xsf::logsumexp, &[[f64::NAN]]);
    xsref::assert_cases(
        xsf::logsumexp,
        0.0,
        &[([f64::INFINITY], f64::INFINITY), ([f64::NEG_INFINITY], f64::NEG_INFINITY)],
    );
    let xs = [f64::NEG_INFINITY; 2];
    xsref::assert_close(xsf::logsumexp(xs), f64::NEG_INFINITY, 0.0, xs);
}

#[test]
fn test_logsumexp_tied_max() {
    // ln(2 + 1/e)
    xsref::assert_cases(xsf::logsumexp, 1e-15, &[([0.0, 0.0, -1.0], 0.861_994_804_058_251_1)]);
}

#[test]
fn test_logsumexp_nan() {
    xsref::assert_nan(
        xsf::logsumexp,
        &[[f64::NAN, 0.0], [f64::NAN, f64::INFINITY], [0.0, f64::NAN]],
    );
}

/// Corresponds to `TestSoftmax.test_softmax_fixtures`.
#[test]
fn test_softmax() {
    np_assert_allclose!(xsf::softmax([1000.0, 0.0, 0.0, 0.0]), [1.0, 0.0, 0.0, 0.0], rtol = 1e-13);
    np_assert_allclose!(xsf::softmax([1.0, 1.0]), [0.5, 0.5], rtol = 1e-13);
    np_assert_allclose!(xsf::softmax([0.0, 1.0]), [1.0 / (1.0 + E), E / (1.0 + E)], rtol = 1e-13);

    // Expected value computed using mpmath (with mpmath.mp.dps = 200) and then
    // converted to float.
    let x = [0.0, 1.0, 2.0, 3.0];
    let expected = [
        0.032_058_603_280_084_99,
        0.087_144_318_742_032_56,
        0.236_882_818_089_910_13,
        0.643_914_259_887_972_2,
    ];
    np_assert_allclose!(xsf::softmax(x), expected, rtol = 1e-13);

    // Translation property.  If all the values are changed by the same amount,
    // the softmax result does not change.
    np_assert_allclose!(xsf::softmax(x.map(|x| x + 100.0)), expected, rtol = 1e-13);
}

/// Corresponds to `TestLogSoftmax.*`
#[test]
fn test_log_softmax() {
    // test_log_softmax_basic
    np_assert_allclose!(xsf::log_softmax([1000.0, 1.0]), [0., -999.], rtol = 1e-13);

    // test_log_softmax_scalar
    np_assert_allclose!(xsf::log_softmax([1.0]), [0.], rtol = 1e-13);

    // near 0: -ln(1 + e^-40), which `ln` of the sum rounds to 0
    let expect = [-4.248_354_255_291_589e-18, -40.0];
    np_assert_allclose!(xsf::log_softmax([0.0, -40.0]), expect, rtol = 1e-15);

    // a repeated maximum: -ln(2 + 1/e) and -1 - ln(2 + 1/e)
    let expect = [-0.861_994_804_058_251_1, -0.861_994_804_058_251_1, -1.861_994_804_058_251];
    np_assert_allclose!(xsf::log_softmax([0.0, 0.0, -1.0]), expect, rtol = 1e-15);

    // NaN propagates past a larger element
    assert!(
        xsf::log_softmax([f64::NAN, f64::INFINITY, 0.0])
            .iter()
            .all(|y| y.is_nan())
    );

    // test_log_softmax_translation
    let x = [0.0, 1.0, 2.0, 3.0];
    // Expected value computed using mpmath (with mpmath.mp.dps = 200)
    let expect = [
        -3.440_189_698_561_195_3,
        -2.440_189_698_561_195_3,
        -1.440_189_698_561_195_3,
        -0.440_189_698_561_195_33,
    ];
    np_assert_allclose!(xsf::log_softmax(x), expect, rtol = 1e-13);

    // Translation property.  If all the values are changed by the same amount,
    // the softmax result does not change.
    np_assert_allclose!(xsf::log_softmax(x.map(|x| x + 100.0)), expect, rtol = 1e-13);
}
