//! Translated into pure Rust from `xsf/cephes/nbdtr.h` (scipy/xsf@09c93c7).
//!
//! Cephes Math Library Release 2.3:  March, 1995
//! Copyright 1984, 1987, 1995 by Stephen L. Moshier
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.
//!
//! Unlike in xsf, `k + 1` is computed in `f64`, so that it doesn't overflow for `k = i32::MAX`.

use core::f64::consts::LN_2;

use crate::consts::{I32_MAX, MIN_SUBNORMAL_EXP, SQRT_EPSILON};
use crate::utils::pow2;
use crate::xsf::cephes::incbet::{incbet, incbet_xy};
use crate::xsf::cephes::incbi::incbi_dist;

const MAX_SHAPE: f64 = I32_MAX + 1.0;
const ONE_TAIL: f64 = f64::EPSILON / 4.0;

// For lambda = a - (a + b)x > 0, I_x(a, b) <= exp(-lambda^2 (a + b) / (2 (a - c) (b + c)))
// with c = 2 λ / 3.
#[inline]
fn nbdtr_rounds_one(a: f64, b: f64, lambda: f64) -> bool {
    const LIMIT: f64 =
        2.0 * (f64::MANTISSA_DIGITS as f64 + 1.0) * LN_2 * (1.0 + 8.0 * f64::EPSILON);
    // The integer shapes are exact. Pad the offset down and the threshold up to cover roundoff.
    let lower = lambda - 4.0 * MAX_SHAPE * f64::EPSILON;
    let shift = (2.0 / 3.0) * lower;
    lower > 0.0 && lower * lower * (a + b) > LIMIT * (a - shift) * (b + shift)
}

/// Complemented negative binomial distribution
///
/// Returns the sum of the terms k+1 to infinity of the negative
/// binomial distribution:
///
/// ```text
///   inf
///   --  ( n+j-1 )   n      j
///   >   (       )  p  (1-p)
///   --  (   j   )
///  j=k+1
/// ```
///
/// The terms are not computed individually; instead the incomplete
/// beta integral is employed, according to the formula
///
/// ```text
/// y = nbdtrc( k, n, p ) = incbet( k+1, n, 1-p ).
/// ```
///
/// The arguments must be positive, with p ranging from 0 to 1.
///
/// ACCURACY:
///
/// Tested at random points (a,b,p), with p between 0 and 1.
///
/// ```text
///               a,b                     Relative error:
/// arithmetic  domain     # trials      peak         rms
///    IEEE     0,100         2000      3.1e-13     9.3e-15
/// ```
///
/// Outputs smaller than the IEEE gradual underflow threshold
/// were excluded from these statistics.
///
/// See also incbet.c.
pub(crate) fn nbdtrc(k: i32, n: i32, p: f64) -> f64 {
    if (p < 0.0) || (p > 1.0) || k < 0 {
        // domerr
        return f64::NAN;
    }

    // Unlike in xsf, use I_p(n, k + 1) <= MAX_SHAPE*p for n = 1,
    // and <= (MAX_SHAPE*p)^2 for n >= 2, to certify rounding to one.
    if p <= (SQRT_EPSILON / 2.0) / MAX_SHAPE && (n >= 2 || n == 1 && p <= ONE_TAIL / MAX_SHAPE) {
        return 1.0;
    }
    let dk = f64::from(k) + 1.0;
    let dn = f64::from(n);
    // Unlike in xsf, certify rounding to one with the Chernoff bound.
    // Skip it below 2^-32 to limit its cost on the small-p fallback.
    if p >= 0.5 / MAX_SHAPE && n > 0 && nbdtr_rounds_one(dn, dk, dn - (dn + dk) * p) {
        return 1.0;
    }
    // Unlike in xsf (scipy/xsf#358), `p` is passed as the exact `1 - (1 - p)`.
    incbet_xy(dk, dn, 1.0 - p, p, None)
}

/// Negative binomial distribution
///
/// Returns the sum of the terms 0 through k of the negative
/// binomial distribution:
///
/// ```text
///   k
///   --  ( n+j-1 )   n      j
///   >   (       )  p  (1-p)
///   --  (   j   )
///  j=0
/// ```
///
/// In a sequence of Bernoulli trials, this is the probability
/// that k or fewer failures precede the nth success.
///
/// The terms are not computed individually; instead the incomplete
/// beta integral is employed, according to the formula
///
/// ```text
/// y = nbdtr( k, n, p ) = incbet( n, k+1, p ).
/// ```
///
/// The arguments must be positive, with p ranging from 0 to 1.
///
/// ACCURACY:
///
/// Tested at random points (a,b,p), with p between 0 and 1.
///
/// ```text
///               a,b                     Relative error:
/// arithmetic  domain     # trials      peak         rms
///    IEEE     0,100         2000      1.6e-13     4.1e-15
/// ```
///
/// See also incbet.c.
pub(crate) fn nbdtr(k: i32, n: i32, p: f64) -> f64 {
    if p < 0.0 || k < 0 {
        // domerr
        return f64::NAN;
    }
    let dk = f64::from(k) + 1.0;
    let dn = f64::from(n);
    // Skip the Chernoff check for smaller p to limit its cost.
    if p >= pow2(-13) {
        // Check p > 1 here to save a comparison on the small-p path.
        if p > 1.0 {
            return f64::NAN;
        }
        // Unlike in xsf, certify rounding to one with the Chernoff bound.
        if n > 0 && nbdtr_rounds_one(dk, dn, (dn + dk) * p - dn) {
            return 1.0;
        }
    } else {
        /// Keeps (n + k + 1) p <= 2^-541, so I_p(n, k + 1) < 2^-1082 for n >= 2, as in `incbet`.
        const ZERO_P_MAX: f64 = pow2(MIN_SUBNORMAL_EXP / 2 - 4) / (2.0 * MAX_SHAPE);
        // Unlike in xsf, skip the beta series where the result rounds to zero.
        if p <= ZERO_P_MAX && n >= 2 {
            return 0.0;
        }
    }
    incbet(dn, dk, p)
}

/// Functional inverse of negative binomial distribution
///
/// Finds the argument p such that nbdtr(k,n,p) is equal to y.
///
/// ACCURACY:
///
/// Tested at random points (a,b,y), with y between 0 and 1.
///
/// ```text
///               a,b                     Relative error:
/// arithmetic  domain     # trials      peak         rms
///    IEEE     0,100         2000      3.1e-15     3.6e-16
/// ```
///
/// See also incbi.c.
pub(crate) fn nbdtri(k: i32, n: i32, p: f64) -> f64 {
    if (p < 0.0) || (p > 1.0) || k < 0 {
        // domerr
        return f64::NAN;
    }
    let dk = f64::from(k) + 1.0;
    let dn = f64::from(n);
    // Unlike in xsf, refine small reflected roots and expand about the median.
    incbi_dist(dn, dk, p, 1.0 - p).0
}
