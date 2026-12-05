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

use crate::xsf::cephes::polevl::ratevl_fma;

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

// Gamma(x + m) / Gamma(x) for 1 <= x <= 1e4, x + m >= 1, and |m| <= 1.
pub(super) fn gamma_ratio_small_step(x: f64, m: f64) -> f64 {
    fn divided_difference(x: f64, y: f64, coeffs: &[f64]) -> (f64, f64) {
        let mut value = coeffs[0];
        let mut diff = 0.0;
        for &c in &coeffs[1..] {
            diff = diff * x + value;
            value = value * y + c;
        }
        (value, diff)
    }

    // ~ L(b) / L(a) - 1 for a >= b, where L = P / Q is the Lanczos rational function, from
    // P(b), Q(b) and their divided differences. -|m| keeps the step if x + m rounds to x.
    let y = x + m;
    let (a, b) = if m < 0.0 { (x, y) } else { (y, x) };
    let (p, dp) = divided_difference(a, b, &LANCZOS_SUM_EXPG_SCALED_NUM);
    let (q, dq) = divided_difference(a, b, &LANCZOS_SUM_EXPG_SCALED_DENOM);
    // P(a) = P(b) + (a - b) P[a, b], with nonnegative terms.
    let pa = dp.mul_add(a - b, p);
    let correction = -m.abs() * (-p / q).mul_add(dq, dp) / pa;
    let xgh = x + LANCZOS_G - 0.5;
    let exponent = (x - 0.5).mul_add((m / xgh).ln_1p(), -m);
    let power = (xgh + m).powf(m);
    let scale = exponent.exp();
    if m < 0.0 {
        let leading = power * scale;
        leading.mul_add(correction, leading)
    } else {
        power * (scale / (1.0 + correction))
    }
}
