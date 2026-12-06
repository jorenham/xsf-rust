//! Translated into pure Rust from `xsf/cephes/gdtr.h` (scipy/xsf@09c93c7).
//!
//! Cephes Math Library Release 2.3:  March,1995
//! Copyright 1984, 1987, 1995 by Stephen L. Moshier
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.

use super::dd_real::two_prod_split;
use super::igam::{igam_value_fac, igam_with_fac, igamc_with_fac};
use crate::utils::pow2;

// Unlike in xsf, correct for rounding of the rate product.
#[inline]
fn gamma_dist<const UPPER: bool>(a: f64, b: f64, x: f64) -> f64 {
    if x < 0.0 {
        return f64::NAN;
    }
    let t = a * x;
    let split_range = pow2(-484).to_bits()..pow2(511).to_bits();
    // Bound the linear and quadratic terms of the log-density change.
    let dx = if t <= pow2(52)
        && (b - t).abs() <= pow2(26)
        && split_range.contains(&a.to_bits())
        && split_range.contains(&x.to_bits())
    {
        two_prod_split(a, x).1
    } else {
        0.0
    };
    if UPPER {
        igamc_with_fac(b, t, dx, igam_value_fac)
    } else {
        igam_with_fac(b, t, dx, igam_value_fac)
    }
}

/// Gamma distribution function
///
/// Returns the integral from zero to x of the Gamma probability
/// density function:
///
/// ```text
///                x
///        b       -
///       a       | |   b-1  -at
/// y =  -----    |    t    e    dt
///       -     | |
///      | (b)   -
///               0
/// ```
///
///  The incomplete Gamma integral is used, according to the
/// relation
///
/// ```text
/// y = igam( b, ax ).
/// ```
///
/// ACCURACY:
///
/// See igam().
///
/// ERROR MESSAGES:
///
/// ```text
///   message         condition      value returned
/// gdtr domain         x < 0            NaN
/// ```
pub(crate) fn gdtr(a: f64, b: f64, x: f64) -> f64 {
    gamma_dist::<false>(a, b, x)
}

/// Complemented Gamma distribution function
///
/// Returns the integral from x to infinity of the Gamma
/// probability density function:
///
/// ```text
///               inf.
///        b       -
///       a       | |   b-1  -at
/// y =  -----    |    t    e    dt
///       -     | |
///      | (b)   -
///               x
/// ```
///
///  The incomplete Gamma integral is used, according to the
/// relation
///
/// ```text
/// y = igamc( b, ax ).
/// ```
///
/// ACCURACY:
///
/// See igamc().
///
/// ERROR MESSAGES:
///
/// ```text
///   message         condition      value returned
/// gdtrc domain         x < 0            NaN
/// ```
pub(crate) fn gdtrc(a: f64, b: f64, x: f64) -> f64 {
    gamma_dist::<true>(a, b, x)
}
