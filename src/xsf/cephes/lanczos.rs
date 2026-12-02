//! The subset of `xsf/cephes/lanczos.h` (scipy/xsf@f2a68ec) that is used in Rust, translated into
//! pure Rust.
//!
//! (C) Copyright John Maddock 2006.
//! Use, modification and distribution are subject to the
//! Boost Software License, Version 1.0. (See accompanying file
//! LICENSE_1_0.txt or copy at <https://www.boost.org/LICENSE_1_0.txt>)
//!
//! Both lanczos.h and lanczos.c were formed from Boost's lanczos.hpp
//!
//! Scipy changes:
//! - 06-22-2016: Removed all code not related to double precision and
//!   ported to c for use in Cephes. Note that the order of the
//!   coefficients is reversed to match the behavior of polevl.
//!
//! Optimal values for G for each N are taken from
//! <https://web.viu.ca/pughg/phdThesis/phdThesis.pdf>,
//! as are the theoretical error bounds.
//!
//! Constants calculated using the method described by Godfrey
//! <https://my.fit.edu/~gabdo/gamma.txt> and elaborated by Toth at
//! <https://www.rskey.org/gamma.htm> using NTL::RR at 1000 bit precision.
//!
//! Lanczos Coefficients for N=13 G=6.024680040776729583740234375
//! Max experimental error (with arbitrary precision arithmetic) 2.852e-17 for 0 < x <= 172
//! Generated with compiler: Microsoft Visual C++ version 8.0 on Win32 at Mar 23 2006
//!
//! Use for double precision.

use crate::xsf::cephes::{polevl::ratevl_fma, psi};

const LANCZOS_SUM_EXPG_SCALED_NUM: [f64; 13] = [
    6.061_842_346_248_907e-3,
    5.098_416_655_656_676e-1,
    19.519_927_882_476_175,
    449.944_556_906_316_8,
    6_955.999_602_515_376,
    75_999.293_040_145_42,
    601_859.617_168_109_9,
    3_481_712.154_980_646,
    14_605_578.087_685_067,
    43_338_889.324_676_14,
    86_363_131.288_138_6,
    103_794_043.116_344_54,
    56_906_521.913_471_565,
];

const LANCZOS_SUM_EXPG_SCALED_DENOM: [f64; 13] = [
    1.0,
    66.0,
    1_925.0,
    32_670.0,
    357_423.0,
    2_637_558.0,
    13_339_535.0,
    45_995_730.0,
    105_258_076.0,
    150_917_976.0,
    120_543_840.0,
    39_916_800.0,
    0.0,
];

pub(crate) const LANCZOS_G: f64 = 6.024_680_040_776_73; // 6.024680040776729583740234375

#[doc(hidden)]
#[must_use]
#[inline]
pub fn lanczos_sum_expg_scaled(x: f64) -> f64 {
    ratevl_fma(x, &LANCZOS_SUM_EXPG_SCALED_NUM, &LANCZOS_SUM_EXPG_SCALED_DENOM)
}

/// `ln(Gamma(x + m) / Gamma(x))` for `x > 0` and `x + m > 0`
///
/// Unlike `lgam(x + m) - lgam(x)` in xsf, this does not lose ~`x ln(x)` eps through cancellation,
/// because in the Lanczos form `Gamma(z) = L(z) ((z + g - 1/2) / e)^(z - 1/2)` only terms of size
/// ~`|m| ln(x)` remain.
pub(crate) fn lgam_ratio(x: f64, m: f64) -> f64 {
    let xgh = x + LANCZOS_G - 0.5;
    (x - 0.5) * (m / xgh).ln_1p()
        + m * ((xgh + m).ln() - 1.0)
        + (lanczos_sum_expg_scaled(x + m) / lanczos_sum_expg_scaled(x)).ln()
}

/// Log Gamma difference by four-point Gauss-Legendre on [x, x + d], for a short step.
pub(crate) fn lgam_ratio_integrate(x: f64, d: f64) -> f64 {
    const OUTER_NODE: f64 = 0.861_136_311_594_052_6 / 2.0;
    const INNER_NODE: f64 = 0.339_981_043_584_856_26 / 2.0;
    const OUTER_WEIGHT: f64 = 0.347_854_845_137_453_85 / 2.0;
    const INNER_WEIGHT: f64 = 0.652_145_154_862_546_1 / 2.0;
    let m = x + 0.5 * d;
    d * (OUTER_WEIGHT * (psi(m - d * OUTER_NODE) + psi(m + d * OUTER_NODE))
        + INNER_WEIGHT * (psi(m - d * INNER_NODE) + psi(m + d * INNER_NODE)))
}
