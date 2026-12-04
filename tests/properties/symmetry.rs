//! Symmetry in the parameters, e.g. B(a, b) = B(b, a)

// exact parameters, e.g. c = a
#![allow(clippy::float_cmp)]

use proptest::prelude::*;

use super::strategies::{arg, balanced, moderate};
use super::{NEAR_POLE, config, int_distance, is_pole};

/// Within `tol` relative to a finite `expected`, or both the same inf, or both NaN
pub(super) fn close(actual: f64, expected: f64, tol: f64) -> bool {
    actual.to_bits() == expected.to_bits()
        || (actual.is_nan() && expected.is_nan())
        || (expected.is_finite() && (actual - expected).abs() <= tol * expected.abs())
}

/// A pole of Gamma, or within `NEAR_POLE` of a negative one, e.g. -3 + 1e-13
fn at_pole(x: f64) -> bool {
    is_pole(x) || (x.round() < 0.0 && int_distance(x) < NEAR_POLE)
}

/// `hyp2f1(a, b, c, x) = hyp2f1(b, a, c, x)`, up to half the digits for ill-conditioned parameters
fn hyp2f1_symmetric(a: f64, b: f64, c: f64, x: f64) -> Result<(), TestCaseError> {
    // known: asymmetries near the poles of c
    prop_assume!(!at_pole(c));
    let (ab, ba) = (xsf::hyp2f1(a, b, c, x), xsf::hyp2f1(b, a, c, x));
    prop_assert!(close(ab, ba, f64::EPSILON.sqrt()), "{ab:e} != {ba:e}");
    Ok(())
}

proptest! {
    #![proptest_config(config())]

    #[test]
    fn hyp2f1(a in moderate(), b in moderate(), c in moderate(), x in arg()) {
        hyp2f1_symmetric(a, b, c, x)?;
    }

    // a nearly integer c - a - b
    #[test]
    fn hyp2f1_balanced([a, b, c] in balanced(), x in arg()) {
        hyp2f1_symmetric(a, b, c, x)?;
    }

    #[test]
    fn beta(a in arg(), b in arg()) {
        // e.g. beta(-0, -29) = -inf but beta(-29, -0) = inf
        prop_assume!(!(is_pole(a) && is_pole(b)));
        let (ab, ba) = (xsf::beta(a, b), xsf::beta(b, a));
        prop_assert!(close(ab, ba, 0.0), "{ab:e} != {ba:e}");
    }
}
