use core::fmt::Debug;
use std::env;
use std::sync::LazyLock;

use crate::xsref::same_class;
use crate::{TestOutput, TestOutputValue, extended_relative_error};

/// `rtol`, but at least `sqrt(EPSILON)` if it is positive and `LIBM_WOBBLE` is set
///
/// There, `tools/libm_wobble.py` moves the results of libm by up to an ulp, and a check fails only
/// if it loses half of the digits.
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

    use super::{TestOutput, assert_close};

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
    fn test_array() {
        let row = [1.0, 2.0, 3.0, 4.0];
        assert_eq!(<[f64; 3]>::from_row(&row), [1.0, 2.0, 3.0]);
        assert_eq!(<[Complex<f64>; 2]>::from_row(&row), [c64(1.0, 2.0), c64(3.0, 4.0)]);
        assert!(<[f64; 9]>::nan().iter().all(|x| x.is_nan()));
    }
}
