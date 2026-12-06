use core::f64::consts::PI;
use core::ops::Neg;

/// ln(pi)
pub(crate) const LN_PI: f64 = 1.144_729_885_849_400_2;
/// ln(2 pi), as `TAU.ln()`
pub(crate) const LN_TAU: f64 = 1.837_877_066_409_345_3;
/// ln(sqrt(2 pi)), correctly rounded (1 ulp above `0.5 * LN_TAU`)
pub(crate) const LN_SQRT_TAU: f64 = 0.918_938_533_204_672_8;
/// sqrt(pi), as `PI.sqrt()` (1 ulp below the correctly rounded value)
pub(crate) const SQRT_PI: f64 = 1.772_453_850_905_515_9;
/// sqrt(2 pi), as `TAU.sqrt()` (1 ulp below the correctly rounded `SQRT_TAU`)
pub(crate) const SQRT_TAU_DOWN: f64 = 2.506_628_274_631_000_2;
/// sqrt(2 pi), correctly rounded
pub(crate) const SQRT_TAU: f64 = 2.506_628_274_631_000_7;
/// sqrt(f64::EPSILON)
pub(crate) const SQRT_EPSILON: f64 = 1.490_116_119_384_765_6e-8;
/// f64::EPSILON^2
pub(crate) const EPSILON_SQ: f64 = f64::EPSILON * f64::EPSILON;
/// The smallest positive subnormal `f64`, `std::numeric_limits<double>::denorm_min()`
pub(crate) const DENORM_MIN: f64 = f64::from_bits(1);
/// The binary exponent of `DENORM_MIN`, -1074
#[expect(
    clippy::cast_possible_wrap,
    reason = "the binary64 mantissa width fits i32"
)]
pub(crate) const MIN_SUBNORMAL_EXP: i32 = f64::MIN_EXP - f64::MANTISSA_DIGITS as i32;
/// pi^2 / 6
pub(crate) const FRAC_PI_SQ_6: f64 = PI * PI / 6.0;
/// Euler-Mascheroni constant
pub(crate) const EGAMMA: f64 = 0.577_215_664_901_532_9;
/// sqrt(1/pi)
pub(crate) const FRAC_1_SQRT_PI: f64 = 0.564_189_583_547_756_3;
/// sqrt(2/pi)
pub(crate) const SQRT_FRAC_2_PI: f64 = 0.797_884_560_802_865_4;
/// sqrt(3)
pub(crate) const SQRT_3: f64 = 1.732_050_807_568_877_2;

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

// The standard adjacent-float methods require Rust 1.86.
/// Smallest float above a finite nonnegative `x`. Infinity and NaN are returned unchanged.
#[inline]
pub(crate) fn next_up_nonneg(x: f64) -> f64 {
    if x.is_finite() {
        f64::from_bits((x + 0.0).to_bits() + 1)
    } else {
        x
    }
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
    use core::f64::consts::{FRAC_2_PI, FRAC_2_SQRT_PI, LN_2, LN_10, SQRT_2, TAU};
    use std::hint::black_box;

    #[test]
    fn test_adjacent_nonnegative() {
        for zero in [0.0, -0.0] {
            assert_eq!(next_up_nonneg(zero).to_bits(), DENORM_MIN.to_bits());
            assert_eq!(next_down_nonneg(zero).to_bits(), 0);
        }
        assert_eq!(next_down_nonneg(DENORM_MIN).to_bits(), 0);
        assert_eq!(next_up_nonneg(DENORM_MIN).to_bits(), 2);
        assert_eq!(next_down_nonneg(f64::MIN_POSITIVE).to_bits(), (1 << 52) - 1);
        assert_eq!(next_up_nonneg(f64::MAX), f64::INFINITY);
        assert_eq!(next_up_nonneg(f64::INFINITY), f64::INFINITY);
        assert_eq!(next_down_nonneg(f64::INFINITY), f64::MAX);
        assert!(next_up_nonneg(f64::NAN).is_nan());
        assert!(next_down_nonneg(f64::NAN).is_nan());
    }

    /// The constants must be bit-identical to the expressions they replace
    #[test]
    fn test_consts_bits() {
        let pi = black_box(PI);
        let tau = black_box(TAU);
        assert_eq!(LN_PI.to_bits(), pi.ln().to_bits());
        assert_eq!(LN_TAU.to_bits(), tau.ln().to_bits());
        assert_eq!(LN_TAU.to_bits(), (2.0 * pi).ln().to_bits());
        assert_eq!(LN_SQRT_TAU.to_bits(), (0.5 * LN_TAU).to_bits() + 1);
        assert_eq!(SQRT_PI.to_bits(), pi.sqrt().to_bits());
        assert_eq!(SQRT_TAU_DOWN.to_bits(), tau.sqrt().to_bits());
        assert_eq!(SQRT_TAU.to_bits(), SQRT_TAU_DOWN.to_bits() + 1);
        assert_eq!(SQRT_TAU.to_bits(), (SQRT_2 * black_box(SQRT_PI)).to_bits());
        assert_eq!(SQRT_3.to_bits(), black_box(3.0_f64).sqrt().to_bits());
        assert_eq!(FRAC_PI_SQ_6.to_bits(), 1.644_934_066_848_226_4_f64.to_bits());
        assert_eq!(SQRT_EPSILON.to_bits(), black_box(f64::EPSILON).sqrt().to_bits());
        assert_eq!(FRAC_1_SQRT_PI.to_bits(), (1.0 / pi.sqrt()).to_bits());
        assert_eq!(SQRT_FRAC_2_PI.to_bits(), (2.0 / pi).sqrt().to_bits());
        assert_eq!(FRAC_2_PI.to_bits(), (2.0 / pi).to_bits());
        assert_eq!(FRAC_2_SQRT_PI.to_bits(), (2.0 / pi.sqrt()).to_bits());
        assert_eq!(SQRT_2.to_bits(), black_box(2.0_f64).sqrt().to_bits());
        let (ln10, ln2) = (black_box(10.0_f64).ln(), black_box(2.0_f64).ln());
        assert_eq!((LN_10 / LN_2).to_bits(), (ln10 / ln2).to_bits());
        assert!((-1022..=1023).all(|k| pow2(k) == 2.0_f64.powi(k)));
    }
}
