//! Translated into pure Rust from `xsf/cephes/gdtr.h` (scipy/xsf@09c93c7).
//!
//! Cephes Math Library Release 2.3:  March,1995
//! Copyright 1984, 1987, 1995 by Stephen L. Moshier
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.

use super::dd_real::{DoubleDouble, frexp_f64, two_prod_split};
use super::igam::{igam_value_fac, igam_with_fac, igamc_with_fac};
use super::lgam1p;
use crate::ext::{exp_rounded, ln_dd};
use crate::utils::{EGAMMA, pow2};

/// The Euler-Mascheroni constant γ in double-double
const EGAMMA_DD: DoubleDouble = DoubleDouble {
    hi: EGAMMA,
    lo: -4.942_915_152_430_645e-18,
};

// Unlike in xsf, correct for rounding of the rate product.
#[inline]
fn gamma_dist<const UPPER: bool>(a: f64, b: f64, x: f64) -> f64 {
    if x < 0.0 {
        return f64::NAN;
    }
    let t = a * x;
    // Unlike in xsf, use the leading term P(b, t) ≈ t^b / Γ(b + 1) where t underflows (DLMF 8.7.1).
    // For b >= 1, P(b, t) <= t rounds to zero where t does.
    if t < f64::MIN_POSITIVE && a > 0.0 && x > 0.0 && b > 0.0 && b < 1.0 {
        let ln_t = ln_dd(a) + ln_dd(x);
        return if UPPER && b < f64::MIN_POSITIVE {
            // For subnormal b, ln Γ(1 + b) ≈ -γ b, and 1 - P ≈ -b (ln(t) + γ) is rounded once.
            let (m, e) = frexp_f64(b);
            ((ln_t + EGAMMA_DD) * -m).ldexp_rounded(e)
        } else {
            let ln_p = ln_t * b - lgam1p(b);
            if UPPER {
                -ln_p.hi.exp_m1()
            } else {
                exp_rounded(ln_p)
            }
        };
    }
    let dx = move || {
        // The lowest product bit is 2^(-2*(484+52)), and high products are at most 2^1022.
        let split_range = pow2(-484).to_bits()..pow2(511).to_bits();
        if split_range.contains(&a.to_bits()) && split_range.contains(&x.to_bits()) {
            Some(two_prod_split(a, x).1)
        } else {
            None
        }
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
