use core::f64::consts::FRAC_1_SQRT_2;

use num_bigint::BigUint;
use num_traits::{Euclid, ToPrimitive};

use crate::consts::{MIN_SUBNORMAL_EXP, SQRT_FRAC_2_PI};
use crate::erfcx;
use crate::xsf::cephes::dd_real::ldexp_f64;
use crate::xsf::cephes::mul_exp_sq;

/// Cap the number of coefficient slots weighted by integer word count.
pub(super) const EXACT_WORK_LIMIT: u64 = 600_000;

/// Binary shift of the least positive f64 subnormal.
pub(super) const SUBNORMAL_SHIFT: u64 = MIN_SUBNORMAL_EXP.unsigned_abs() as u64;

/// Bound the bit count for choosing m ranks from a pool of size s.
pub(super) fn binomial_bit_bound(s: u64, m: u64) -> u64 {
    // C(s,m) <= min(2^s, (e*s/m)^m) by the factorial bound in DLMF 5.6.1.
    s.min(m * u64::from((s / m).ilog2() + 3))
}

/// Normalize fixed-width counts, using native division when both integers fit in f64 exactly.
pub(super) fn exact_ratio(num: u128, denom: u128) -> f64 {
    if denom <= 1 << f64::MANTISSA_DIGITS {
        num as f64 / denom as f64
    } else {
        rounded_div(num.into(), &denom.into())
    }
}

/// Round num/denom to nearest, ties to even, including subnormal results.
pub(super) fn rounded_div(num: BigUint, denom: &BigUint) -> f64 {
    let diff = denom.bits() - num.bits();
    if diff > SUBNORMAL_SHIFT + 1 {
        return 0.0;
    }

    let below = (&num << diff) < *denom;
    let shift =
        (diff + u64::from(f64::MANTISSA_DIGITS - 1) + u64::from(below)).min(SUBNORMAL_SHIFT);
    let (quot, rem) = (num << shift).div_rem_euclid(denom);
    let mut quot = quot.to_u64().unwrap();
    let twice_rem = rem << 1u32;
    if twice_rem > *denom || (twice_rem == *denom && quot % 2 == 1) {
        quot += 1;
    }
    ldexp_f64(quot as f64, -(shift as i32))
}

/// Log(sinh(x)/x) and its first two derivatives for x >= 0.
pub(super) fn log_sinhc(x: f64) -> (f64, f64, f64) {
    /// Below this, use the log-sinc series at i*x (<https://dlmf.nist.gov/4.19.E7>).
    const SERIES_MAX: f64 = 0.125;
    if x < SERIES_MAX {
        let x2 = x * x;
        let (a, b, c, d) = (6.0, -180.0, 2835.0, -37800.0);
        let poly = |p, q, r, den| p + x2 * (q + x2 * (r + x2 / den));
        return (
            x2 * poly(1.0 / a, 1.0 / b, 1.0 / c, d),
            x * poly(2.0 / a, 4.0 / b, 6.0 / c, d / 8.0),
            poly(2.0 / a, 12.0 / b, 30.0 / c, d / 56.0),
        );
    }
    let twice_x = 2.0 * x;
    let e = (-twice_x).exp();
    let d = -(-twice_x).exp_m1();
    (x + (d / twice_x).ln(), 1.0 + 2.0 * e / d - 1.0 / x, 1.0 / (x * x) - 4.0 * e / (d * d))
}

/// Fit the saddlepoint by bracketed Newton steps and evaluate its lattice tail.
pub(super) fn lattice_saddlepoint_tail(
    target: f64,
    span: f64,
    initial: f64,
    mut hi: f64,
    rtol: f64,
    cumulants: impl Fn(f64) -> (f64, f64, f64),
) -> f64 {
    /// Iteration cap for bracketed Newton steps.
    const MAX_ITER: usize = 32;
    let mut lo = 0.0;
    let mut t = initial.min(hi);
    let (mut cgf, mut mean, mut var) = cumulants(t);
    for _ in 0..MAX_ITER {
        let err = mean - target;
        if err.abs() <= rtol * target {
            break;
        }
        if err < 0.0 {
            lo = t;
        } else {
            hi = t;
        }
        let next = t - err / var;
        t = if next > lo && next < hi {
            next
        } else {
            lo.midpoint(hi)
        };
        (cgf, mean, var) = cumulants(t);
    }

    // Lugannani-Rice with Daniels' midpoint lattice correction (https://doi.org/10.2307/1403269).
    let w = (2.0 * t.mul_add(target, -cgf)).sqrt();
    let u = span * (t / span).sinh() * var.sqrt();
    let factor = 0.5 * erfcx(w * FRAC_1_SQRT_2) + 0.5 * SQRT_FRAC_2_PI * (1.0 / u - 1.0 / w);
    mul_exp_sq(factor.max(0.0), -0.5, w)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rounded_div_subnormal_ties_to_even() {
        let mid = 1u64 << f64::MANTISSA_DIGITS;
        let normal = f64::MIN_POSITIVE.to_bits();
        for (num, shift, bits) in
            [(1, 1, 0), (3, 2, 1), (mid - 1, 1, normal), (2 * mid - 3, 2, normal - 1)]
        {
            let denom = BigUint::from(1u8) << (SUBNORMAL_SHIFT + shift);
            assert_eq!(rounded_div(num.into(), &denom).to_bits(), bits);
        }
    }
}
