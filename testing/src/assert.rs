use core::fmt::Debug;
use std::env;
use std::sync::LazyLock;

use crate::xsref::same_class;
use crate::{TestOutput, TestOutputValue, extended_absolute_error, extended_relative_error};

/// `rtol`, but at least `sqrt(EPSILON)` if it is positive and `LIBM_WOBBLE` is set
///
/// There, `tools/lints/libm_wobble.py` moves the results of libm by up to an ulp, and a check fails
/// only if it loses half of the digits.
pub fn wobble_rtol(rtol: f64) -> f64 {
    static WOBBLE: LazyLock<bool> = LazyLock::new(|| env::var_os("LIBM_WOBBLE").is_some());
    if *WOBBLE && rtol > 0.0 {
        rtol.max(f64::EPSILON.sqrt())
    } else {
        rtol
    }
}

/// Asserts that `actual` is `expected`
///
/// A NaN part must be NaN. With `rtol == 0`, every other part must have the same bits. Else an
/// infinite part, or a zero part of a real value, must have the same bits, and every other part
/// must be finite, with an extended relative error (norm-wise if complex) of at most `rtol`.
#[track_caller]
pub fn assert_close<T: TestOutput>(actual: T, expected: T, rtol: f64, input: impl Debug) {
    let close = is_close(actual, expected, rtol);
    assert!(close, "{input:?}: got {actual:?}, expected {expected:?}");
}

/// The condition of [`assert_close`] (apart from it, as that is compiled for each type of `input`)
fn is_close<T: TestOutput>(actual: T, expected: T, rtol: f64) -> bool {
    let rtol = wobble_rtol(rtol);
    let equal = |a: T::Value, e: T::Value| {
        (a.parts().into_iter().zip(e.parts()))
            .all(|(a, e)| a.to_bits() == e.to_bits() || a.is_nan() && e.is_nan())
    };
    let close = |(a, e)| match rtol {
        0.0 => equal(a, e),
        _ => same_class(a, e, !T::Value::COMPLEX) && extended_relative_error(a, e) <= rtol,
    };
    let (a, e) = (actual.values(), expected.values());
    a.len() == e.len() && a.into_iter().zip(e).all(close)
}

/// Asserts that `actual` is within an absolute and relative tolerance of `expected`
///
/// NaN parts must be NaN and infinite parts must be the same infinity. For each value, the
/// absolute error of the finite parts must be at most `atol + rtol * |expected|`, with
/// `|expected|` taken over the finite parts and `rtol` widened like in [`assert_close`]. Both
/// magnitudes are norm-wise for complex values. Either sign of zero is accepted. For a purely
/// relative tolerance, use [`assert_close`].
#[track_caller]
pub fn assert_close_atol<T: TestOutput>(
    actual: T,
    expected: T,
    rtol: f64,
    atol: f64,
    input: impl Debug,
) {
    let rtol = wobble_rtol(rtol);
    let close = |(a, e): (T::Value, T::Value)| {
        // (scaling the parts first keeps the norm finite near `f64::MAX`)
        let [re, im] = e
            .parts()
            .map(|p| if p.is_finite() { rtol * p } else { 0.0 });
        same_class(a, e, false) && extended_absolute_error(a, e) <= atol + re.hypot(im)
    };
    let (a, e) = (actual.values(), expected.values());
    let close = a.len() == e.len() && a.into_iter().zip(e).all(close);
    assert!(close, "{input:?}: got {actual:?}, expected {expected:?}");
}

/// Asserts that `f(input)` is `expected` for each `(input, expected)`, like [`assert_close`]
#[track_caller]
pub fn assert_cases<I: Copy + Debug, T: TestOutput>(
    f: impl Fn(I) -> T,
    rtol: f64,
    cases: &[(I, T)],
) {
    for &(input, expected) in cases {
        assert_close(f(input), expected, rtol, input);
    }
}

/// Asserts that every part of `f(input)` is NaN for each input
#[track_caller]
pub fn assert_nan<I: Copy + Debug, T: TestOutput>(f: impl Fn(I) -> T, inputs: &[I]) {
    for &input in inputs {
        assert_close(f(input), T::nan(), 0.0, input);
    }
}

#[cfg(test)]
mod tests {
    use std::panic::{UnwindSafe, catch_unwind};

    use num_complex::{Complex, c64};

    use super::{TestOutput, assert_close, assert_close_atol};

    fn close<T: TestOutput + UnwindSafe>(actual: T, expected: T, rtol: f64) -> bool {
        catch_unwind(move || assert_close(actual, expected, rtol, ())).is_ok()
    }

    #[test]
    fn test_close() {
        let (inf, nan, max) = (f64::INFINITY, f64::NAN, f64::MAX);
        for rtol in [0.0, 1e-15] {
            assert!(close(nan, -nan, rtol));
            assert!(!close(1.0, nan, rtol));
            assert!(!close(nan, 1.0, rtol));
            assert!(close(inf, inf, rtol));
            assert!(!close(max, inf, rtol));
            assert!(!close(-inf, inf, rtol));
            assert!(!close(-0.0, 0.0, rtol));
            assert!(!close(0.0, f64::MIN_POSITIVE, rtol));
            assert!(close(c64(nan, 1.0), c64(nan, 1.0), rtol));
            assert!(!close(c64(1.0, max), c64(1.0, inf), rtol));
            assert!(close((1.0, -0.0), (1.0, -0.0), rtol));
            assert!(!close([1.0, 0.0], [1.0, -0.0], rtol));
            assert!(close(f32::INFINITY, f32::INFINITY, rtol));
        }
        assert!(close(1.0 + 1e-15, 1.0, 2e-15));
        assert!(!close(1.0 + 1e-15, 1.0, 0.0));
        assert!(!close(1.0 + 4e-15, 1.0, 2e-15));
        // a complex zero part is only sign-exact if `rtol` is 0
        assert!(close(c64(1.0, -0.0), c64(1.0, 0.0), 1e-15));
        assert!(!close(c64(1.0, -0.0), c64(1.0, 0.0), 0.0));
        assert!(!close([c64(1.0, 2e-15), c64(1.0, 0.0)], [c64(1.0, 0.0); 2], 1e-15));
        let (one, two) = (f64::from_bits(1), f64::from_bits(2));
        assert!(!close(c64(two, 1e308), c64(one, 1e308), 0.0));
        assert!(!close(c64(1e300, one), c64(1e300, two), 0.0));
    }

    #[test]
    fn test_close_atol() {
        fn passes<T: TestOutput + UnwindSafe>(
            actual: T,
            expected: T,
            rtol: f64,
            atol: f64,
        ) -> bool {
            catch_unwind(move || assert_close_atol(actual, expected, rtol, atol, ())).is_ok()
        }

        assert!(passes(11.5, 10.0, 0.1, 0.5));
        assert!(!passes(11.6, 10.0, 0.1, 0.5));
        assert!(passes(-0.0, 0.0, 0.0, 0.0));
        assert!(passes([0.25, 100.0], [0.0, 100.0], 0.1, 0.25));
        assert!(!passes([0.5, 100.0], [0.0, 100.0], 0.1, 0.25));
        assert!(passes(c64(0.0, 5.0), c64(3.0, 4.0), 0.5, 0.75));
        assert!(!passes(c64(0.0, 5.0), c64(3.0, 4.0), 0.5, 0.5));
        assert!(!passes(c64(0.0, f64::MAX), c64(f64::MAX, f64::MAX), 0.1, 0.0));

        let (nan, inf) = (f64::NAN, f64::INFINITY);
        assert!(passes([nan, inf, -inf], [-nan, inf, -inf], 0.0, 0.0));
        assert!(!passes(nan, 1.0, 0.1, 1.0));
        assert!(!passes(1.0, nan, 0.1, 1.0));
        assert!(!passes(inf, -inf, 0.1, 1.0));
        assert!(!passes(f64::MAX, inf, 0.1, 1.0));
        assert!(passes(c64(nan, 11.5), c64(nan, 10.0), 0.1, 0.5));
        assert!(!passes(c64(inf, 11.6), c64(inf, 10.0), 0.1, 0.5));
        assert!(!passes(c64(nan, 10.0), c64(10.0, nan), 0.1, 1.0));
    }

    #[test]
    fn test_array() {
        let row = [1.0, 2.0, 3.0, 4.0];
        assert_eq!(<[f64; 3]>::from_row(&row), [1.0, 2.0, 3.0]);
        assert_eq!(<[Complex<f64>; 2]>::from_row(&row), [c64(1.0, 2.0), c64(3.0, 4.0)]);
        assert!(<[f64; 9]>::nan().iter().all(|x| x.is_nan()));
    }
}
