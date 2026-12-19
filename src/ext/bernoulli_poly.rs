//! Bernoulli and Euler polynomials.

use super::clausen::fourier_coefficients;
use super::{exp_rounded_times, ln_dd, ln_gamma_stirling};
use crate::consts::EPSILON_SQ;
use crate::utils::{neg_if_odd, pow2};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, LN_PI_DD, LOG2};
use crate::{bernoulli, cospi, sinpi};

/// Bernoulli polynomial $B_n(x)$
///
/// # Definition
///
/// $$
/// \frac{t e^{xt}}{e^t - 1} = \sum\_{n=0}^\infty B_n(x) \frac{t^n}{n!},
/// $$
///
/// where $|t| < 2\pi$ and $x$ is real [^DLMF].
///
/// - Overflow gives signed infinity.
///
/// # See also
/// - [`bernoulli`]: Bernoulli numbers $B_0, \ldots, B_{N-1}$
/// - [`euler`](crate::euler): Euler numbers $E_0, \ldots, E_{N-1}$
/// - [`eval_euler`]: Euler polynomial $E_n(x)$
/// - [`zeta`](crate::zeta): Hurwitz zeta function $\zeta(z, q)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/24.2.E3>.
#[must_use]
pub fn eval_bernoulli(n: u32, x: f64) -> f64 {
    polynomial(n, x, false)
}

/// Euler polynomial $E_n(x)$
///
/// # Definition
///
/// $$
/// \frac{2 e^{xt}}{e^t + 1} = \sum\_{n=0}^\infty E_n(x) \frac{t^n}{n!},
/// $$
///
/// where $|t| < \pi$ and $x$ is real [^DLMF].
///
/// - Overflow gives signed infinity.
///
/// # See also
/// - [`bernoulli`]: Bernoulli numbers $B_0, \ldots, B_{N-1}$
/// - [`euler`](crate::euler): Euler numbers $E_0, \ldots, E_{N-1}$
/// - [`eval_bernoulli`]: Bernoulli polynomial $B_n(x)$
/// - [`zeta`](crate::zeta): Hurwitz zeta function $\zeta(z, q)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/24.2.E8>.
#[must_use]
pub fn eval_euler(n: u32, x: f64) -> f64 {
    polynomial(n, x, true)
}

/// For |x| >= 4n the tail after k = 16 is O((4 pi)^-17) times |x|^n (DLMF 24.8.1, 24.8.5).
const DEGREE: u32 = 16;

/// Expansion at zero (DLMF 24.2.5, 24.4.22), factoring out x^n for large arguments.
fn expansion(n: u32, x: f64, euler: bool, large: bool) -> f64 {
    let b = bernoulli::<{ DEGREE as usize + 2 }>();
    // Clear the denominators of B_0, ..., B_16 and E_0(0), ..., E_16(0) for exact zeros.
    let scale = if euler {
        pow2(DEGREE.cast_signed())
    } else {
        2.0 * 3.0 * 5.0 * 7.0 * 11.0 * 13.0 * 17.0
    };
    // Near 1, reflect with an exact subtraction (DLMF 24.4.3-4).
    let reflect = x > 0.5 && x <= 2.0;
    let z = if large {
        1.0
    } else if reflect {
        1.0 - x
    } else {
        x
    };
    let mut binom = Dd::ONE;
    let mut sum = Dd::new(scale);
    for k in 1..=n.min(DEGREE) {
        let value = if euler {
            // DLMF 24.4.26
            let j = f64::from(k + 1);
            2.0 * (1.0 - pow2(k.cast_signed() + 1)) * b[k as usize + 1] / j
        } else {
            b[k as usize]
        };
        binom = binom * f64::from(n - k + 1) / f64::from(k);
        if large {
            binom = binom / x;
        }
        sum = sum * z + binom * (value * scale).round();
    }
    let value = if large {
        exp_rounded_times(ln_dd(x.abs()) * f64::from(n), sum / scale)
    } else {
        (sum / scale).hi.copysign(sum.hi)
    };
    if (large && x < 0.0) || (reflect && value != 0.0) {
        neg_if_odd(n, value)
    } else {
        value
    }
}

/// Periodic term as a multiplier and log scale (DLMF 24.8.1-2, 24.8.4-5).
fn fourier(n: u32, x: f64, euler: bool) -> (Dd, Dd) {
    let degree = f64::from(n);
    let order = degree + f64::from(euler);
    let mut scale = ln_gamma_stirling(Dd::new(degree + 1.0)) - LN_PI_DD * order;
    scale = scale + LOG2 * if euler { 2.0 } else { 1.0 - degree };
    let phase = if euler { x } else { 2.0 * x };
    let sine = n.is_multiple_of(2) == euler;
    let mut cos = cospi(phase);
    if !euler && !sine && cos == 0.0 {
        // Only even harmonics survive at quarter periods. Keep 2^-n in the scale.
        cos = -1.0;
        scale = scale - LOG2 * degree;
    }
    let (first, second) = fourier_coefficients(order, cos, euler);
    let wave = if sine {
        // Lift subnormal phases by a mantissa width before applying the factorial.
        let sin = if phase < f64::MIN_POSITIVE {
            scale = scale - LOG2 * f64::from(f64::MANTISSA_DIGITS);
            sinpi(phase * pow2(f64::MANTISSA_DIGITS.cast_signed()))
        } else {
            sinpi(phase)
        };
        Dd::new(sin) * first
    } else {
        Dd::new(cos) * first - second
    };
    let sign_power = if euler { n.div_ceil(2) } else { n / 2 + 1 };
    (neg_if_odd(sign_power, wave), scale)
}

/// Translate from [0, 1] (DLMF 24.4.1-4), summing from the largest power down.
fn translated(n: u32, x: f64, euler: bool) -> f64 {
    let (mut wave, mut scale) = fourier(n, x.abs(), euler);
    // For negative x evaluate at 1 + |x| without rounding away the fractional part.
    let mut t = if x < 0.0 { x.abs() } else { x - 1.0 };
    if euler && x < 0.0 {
        wave = -wave;
    }
    if t > 0.0 {
        let d = f64::from(n);
        let (power, mut factor) = if euler { (d, 2.0) } else { (d - 1.0, d) };
        let mut exponent = ln_dd(t) * power;
        if wave == 0.0 {
            scale = exponent;
        } else if exponent.hi > scale.hi {
            wave = wave * (scale - exponent).exp();
            scale = exponent;
        }
        // Successive ratios are <= exp(-power/t), with t < 4n.
        loop {
            let term = (exponent - scale).exp() * factor;
            wave = wave + term;
            t -= 1.0;
            if t <= 0.0 || term.hi.abs() <= EPSILON_SQ * wave.hi.abs() {
                break;
            }
            exponent = ln_dd(t) * power;
            if euler {
                factor = -factor;
            }
        }
    }
    let y = if wave == 0.0 {
        0.0
    } else {
        exp_rounded_times(scale, wave)
    };
    if x < 0.0 { neg_if_odd(n, y) } else { y }
}

/// Common dispatch for the two monic polynomial families.
fn polynomial(n: u32, x: f64, euler: bool) -> f64 {
    if x.is_nan() {
        x
    } else if n == 0 || x.is_infinite() {
        // Leading coefficient 1 (DLMF 24.2.5, 24.2.10).
        x.powf(f64::from(n))
    } else {
        let large = x.abs() >= 4.0 * f64::from(n);
        if n <= DEGREE || large {
            expansion(n, x, euler, large)
        } else {
            translated(n, x, euler)
        }
    }
}
