//! Mathematical constants and numeric limits not in `core`.

use core::f64::consts::{LN_2, PI};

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
/// Unit roundoff of `f64`, half of `f64::EPSILON`
pub(crate) const UNIT_ROUNDOFF: f64 = 0.5 * f64::EPSILON;
/// f64::EPSILON^2
pub(crate) const EPSILON_SQ: f64 = f64::EPSILON * f64::EPSILON;
/// The smallest positive subnormal `f64`, `std::numeric_limits<double>::denorm_min()`
pub(crate) const DENORM_MIN: f64 = f64::from_bits(1);
/// `i32::MAX` as `f64`, exactly.
pub(crate) const I32_MAX: f64 = i32::MAX as f64;
/// The binary exponent of `DENORM_MIN`, -1074
#[expect(
    clippy::cast_possible_wrap,
    reason = "the binary64 mantissa width fits i32"
)]
pub(crate) const MIN_SUBNORMAL_EXP: i32 = f64::MIN_EXP - f64::MANTISSA_DIGITS as i32;
/// pi^2 / 6
pub(crate) const FRAC_PI_SQ_6: f64 = PI * PI / 6.0;
/// pi^2 / 4
pub(crate) const FRAC_PI_SQ_4: f64 = PI * PI / 4.0;
/// ln(ε)
pub(crate) const LN_EPSILON: f64 = -52.0 * LN_2;
/// Euler-Mascheroni constant
pub(crate) const EGAMMA: f64 = 0.577_215_664_901_532_9;
/// sqrt(1/pi)
pub(crate) const FRAC_1_SQRT_PI: f64 = 0.564_189_583_547_756_3;
/// sqrt(2/pi)
pub(crate) const SQRT_FRAC_2_PI: f64 = 0.797_884_560_802_865_4;
/// sqrt(3)
pub(crate) const SQRT_3: f64 = 1.732_050_807_568_877_2;

#[cfg(test)]
mod tests {
    use super::*;
    use core::f64::consts::{FRAC_2_PI, FRAC_2_SQRT_PI, LN_10, SQRT_2, TAU};
    use std::hint::black_box;

    /// The constants must be bit-identical to the expressions they replace
    #[test]
    fn test_consts_bits() {
        let pi = black_box(PI);
        let tau = black_box(TAU);
        assert_eq!(LN_PI.to_bits(), pi.ln().to_bits());
        assert_eq!(LN_TAU.to_bits(), tau.ln().to_bits());
        assert_eq!(LN_TAU.to_bits(), (2.0 * pi).ln().to_bits());
        assert_eq!(LN_SQRT_TAU.to_bits(), (0.5 * LN_TAU).next_up().to_bits());
        assert_eq!(SQRT_PI.to_bits(), pi.sqrt().to_bits());
        assert_eq!(SQRT_TAU_DOWN.to_bits(), tau.sqrt().to_bits());
        assert_eq!(SQRT_TAU.to_bits(), SQRT_TAU_DOWN.next_up().to_bits());
        assert_eq!(SQRT_TAU.to_bits(), (SQRT_2 * black_box(SQRT_PI)).to_bits());
        assert_eq!(SQRT_3.to_bits(), black_box(3.0_f64).sqrt().to_bits());
        assert_eq!(FRAC_PI_SQ_6.to_bits(), 1.644_934_066_848_226_4_f64.to_bits());
        assert_eq!(LN_EPSILON.to_bits(), black_box(f64::EPSILON).ln().to_bits());
        assert_eq!(SQRT_EPSILON.to_bits(), black_box(f64::EPSILON).sqrt().to_bits());
        assert_eq!(FRAC_1_SQRT_PI.to_bits(), (1.0 / pi.sqrt()).to_bits());
        assert_eq!(SQRT_FRAC_2_PI.to_bits(), (2.0 / pi).sqrt().to_bits());
        assert_eq!(FRAC_2_PI.to_bits(), (2.0 / pi).to_bits());
        assert_eq!(FRAC_2_SQRT_PI.to_bits(), (2.0 / pi.sqrt()).to_bits());
        assert_eq!(SQRT_2.to_bits(), black_box(2.0_f64).sqrt().to_bits());
        let (ln10, ln2) = (black_box(10.0_f64).ln(), black_box(2.0_f64).ln());
        assert_eq!((LN_10 / LN_2).to_bits(), (ln10 / ln2).to_bits());
    }
}
