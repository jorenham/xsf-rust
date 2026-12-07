//! Tests that only use the public API, mirroring the layout of `src/`.

#![warn(clippy::pedantic)]
#![allow(
    clippy::doc_markdown,
    clippy::many_single_char_names,
    clippy::similar_names,
    // casts between the test indices, the reference data, and the argument types
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::cast_sign_loss
)]

mod ext;
mod numpy;
mod properties;
mod scipy_special;
mod xsf;

/// The smallest positive subnormal `f64`
const DENORM_MIN: f64 = f64::from_bits(1);

/// The largest `f64` probability below one.
const ONE_BELOW: f64 = 1.0_f64.next_down();

#[track_caller]
fn assert_special_values(f: impl Fn(f64) -> f64, rtol: f64, cases: &[(f64, f64)]) {
    for &(input, expected) in cases {
        let actual = f(input);
        assert!(
            if expected.is_nan() {
                actual.is_nan()
            } else if rtol == 0.0 || expected == 0.0 || expected.is_infinite() {
                actual.to_bits() == expected.to_bits()
            } else {
                actual.is_finite() && xsref::extended_relative_error(actual, expected) <= rtol
            },
            "{input:?}: got {actual:?}, expected {expected:?}"
        );
    }
}

#[track_caller]
fn assert_inverse_probability(f: impl Fn(f64) -> f64, rtol: f64, cases: &[(f64, f64)]) {
    assert_special_values(&f, rtol, cases);
    assert_special_values(
        f,
        0.0,
        &[
            // Adjacent probabilities outside the domain.
            (-DENORM_MIN, f64::NAN),
            (1.0_f64.next_up(), f64::NAN),
            // Other invalid probabilities.
            (-0.1, f64::NAN),
            (1.1, f64::NAN),
            (f64::NEG_INFINITY, f64::NAN),
            (f64::INFINITY, f64::NAN),
            (f64::NAN, f64::NAN),
        ],
    );
}
