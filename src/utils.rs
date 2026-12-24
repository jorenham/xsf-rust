use core::ops::Neg;

use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, two_sum};

/// `2^k` for a normal result (`-1022 <= k <= 1023`)
pub(crate) const fn pow2(k: i32) -> f64 {
    assert!(-1022 <= k && k <= 1023);
    f64::from_bits(((1023 + k) as u64) << 52)
}

/// Descending Taylor coefficients of (exp(x) - 1 - x) / x^2.
pub(crate) const fn exp_remainder_coeffs<const N: usize>() -> [f64; N] {
    let mut c = [0.0; N];
    let mut i = N - 1;
    c[i] = 0.5;
    while i > 0 {
        c[i - 1] = c[i] / (N - i + 2) as f64;
        i -= 1;
    }
    c
}

/// Adjacent float below a nonnegative `x`, clamped at zero. NaN is returned unchanged.
#[inline]
pub(crate) fn next_down_nonneg(x: f64) -> f64 {
    if x.is_nan() {
        x
    } else {
        f64::from_bits((x + 0.0).to_bits().saturating_sub(1))
    }
}

/// `m * e^e`, without spurious over- or underflow of `e^e`
///
/// This is `m * h * h` with `h = e^(e/2)`, which is a normal float for `|e| <= 1400 = 2 * 700`
/// (`ln(f64::MIN_POSITIVE) ~ -708.4`), and `e^(ln|m| + e)` beyond that.
pub(crate) fn mul_exp(m: f64, e: f64) -> f64 {
    if e.abs() > 1400.0 {
        return m.signum() * (m.abs().ln() + e).exp();
    }
    let h = (0.5 * e).exp();
    m * h * h
}

/// `m * e^e`
pub(crate) fn mul_exp_dd(m: f64, e: Dd) -> f64 {
    mul_exp(m * (1.0 + e.lo), e.hi)
}

/// Terms of increasing magnitude that don't overlap and add up to the exact sum of `values`
pub(crate) fn expansion(values: impl Iterator<Item = f64>) -> Vec<f64> {
    let mut partials = Vec::new();
    for mut x in values {
        partials.retain_mut(|y| {
            (x, *y) = two_sum(x, *y);
            *y != 0.0
        });
        partials.push(x);
    }
    partials
}

/// Sum from an exact expansion, so that cancellation leaves zero exactly
pub(crate) fn expansion_sum(values: impl Iterator<Item = f64>) -> f64 {
    expansion(values).into_iter().sum()
}

/// An integer, or an integer-valued `f64`, as the exponent of `neg_one_pow` and `neg_if_odd`
pub(crate) trait Integer: Copy {
    fn is_even(self) -> bool;
}

macro_rules! impl_integer {
    ($($t:ty),*) => {$(
        impl Integer for $t {
            #[inline]
            fn is_even(self) -> bool {
                self & 1 == 0
            }
        }
    )*};
}
impl_integer!(i32, u32, i64, usize);

impl Integer for f64 {
    #[inline]
    fn is_even(self) -> bool {
        self % 2.0 == 0.0
    }
}

/// `(-1)^n`
#[inline]
#[must_use]
pub(crate) fn neg_one_pow<T: Integer>(n: T) -> f64 {
    if n.is_even() { 1.0 } else { -1.0 }
}

/// `(-1)^n x`
#[inline]
#[must_use]
pub(crate) fn neg_if_odd<T: Integer, U: Neg<Output = U>>(n: T, x: U) -> U {
    if n.is_even() { x } else { -x }
}

/// Whether `x` is zero or a negative integer, i.e. a pole of the Gamma function, as
/// `x <= 0 && x == std::floor(x)` in xsf (also true for `-inf`)
pub(crate) fn is_nonpos_int(x: f64) -> bool {
    x <= 0.0 && x == x.floor()
}

/// Whether `x` is a negative integer (also true for `-inf`)
pub(crate) fn is_neg_int(x: f64) -> bool {
    x < 0.0 && x == x.trunc()
}

/// The distance from `x` to the nearest integer.
pub(crate) fn integer_distance(x: f64) -> f64 {
    (x - x.round()).abs()
}

/// The greatest common divisor of two nonnegative integers, by Euclid's algorithm.
pub(crate) fn gcd<N: num_traits::Num + Clone>(mut a: N, mut b: N) -> N {
    while !b.is_zero() {
        (a, b) = (b.clone(), a % b);
    }
    a
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::consts::DENORM_MIN;

    #[test]
    fn test_pow2() {
        assert!((-1022..=1023).all(|k| pow2(k) == 2.0_f64.powi(k)));
    }

    #[test]
    fn test_next_down_nonneg() {
        for zero in [0.0, -0.0] {
            assert_eq!(next_down_nonneg(zero).to_bits(), 0);
        }
        assert_eq!(next_down_nonneg(DENORM_MIN).to_bits(), 0);
        assert_eq!(next_down_nonneg(f64::MIN_POSITIVE).to_bits(), (1 << 52) - 1);
        assert_eq!(next_down_nonneg(f64::INFINITY), f64::MAX);
        assert!(next_down_nonneg(f64::NAN).is_nan());
    }
}
