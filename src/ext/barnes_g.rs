use core::f64::consts::{PI, TAU};
use std::sync::LazyLock;

use crate::utils::{EGAMMA, LN_SQRT_TAU};
use crate::xsf::cephes::ZETA;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::polevl::polevl;
use crate::{bernoulli, clausen, lgam1p, sinpi};

/// Barnes G-function of a real argument.
///
/// # Definition
///
/// $$
/// G(1) = 1, \qquad G(x+1) = \Gamma(x) G(x),
/// $$
///
/// where $\Gamma$ is the gamma function. See <https://dlmf.nist.gov/5.17>.
///
/// - At $x = -n$ for $n = 0, 1, \ldots$, the zero has order $n+1$.
/// - For integers $n \ge 1$, $G(n+2) = 1! \cdot 2! \cdots n!$.
/// - Overflow gives signed infinity. The value at $+\infty$ is $+\infty$.
/// - NaN and $-\infty$ give NaN.
///
/// # See also
/// - [`log_barnes_g`]: Natural logarithm of the absolute value.
/// - [`gamma`](crate::gamma): Gamma function.
#[must_use]
pub fn barnes_g(x: f64) -> f64 {
    if x.abs() <= 0.5 {
        // G(x) = x G(1 + x)/Gamma(1 + x), https://dlmf.nist.gov/5.17.E1.
        x * (log_g1p(x) - lgam1p(x)).exp()
    } else if x < 0.0 && x.fract() == 0.0 {
        // Zeros of the product in https://dlmf.nist.gov/5.17.E3.
        0.0
    } else if (1.0..=28.0).contains(&x) && x.fract() == 0.0 {
        // G(28) < f64::MAX < G(29) by https://dlmf.nist.gov/5.17.E2.
        let (g, _) =
            (1..x as u32).fold((Dd::ONE, Dd::ONE), |(g, fact), k| (g * fact, fact * f64::from(k)));
        g.hi
    } else {
        // Odd-order zeros at the nonpositive even integers, https://dlmf.nist.gov/5.17.E3.
        let g = log_barnes_g(x).exp();
        if x < 0.0 && -x % 4.0 < 2.0 { -g } else { g }
    }
}

/// Natural logarithm of the absolute value of the Barnes G-function.
///
/// # Definition
///
/// $$
/// L(x) = \ln\abs{G(x)}, \qquad L(x+1) = L(x) + \ln\abs{\Gamma(x)},
/// $$
///
/// where $G$ is the [Barnes G-function](barnes_g) and $\Gamma$ is the gamma function.
///
/// - At nonpositive integers the result is $-\infty$.
/// - Overflow and $+\infty$ give $+\infty$.
/// - NaN and $-\infty$ give NaN.
///
/// # See also
/// - [`barnes_g`]: Barnes G-function.
/// - [`gammaln`](crate::gammaln): Natural logarithm of the absolute gamma function.
#[must_use]
pub fn log_barnes_g(x: f64) -> f64 {
    if x.abs() <= 0.5 {
        x.abs().ln() + (log_g1p(x) - lgam1p(x))
    } else if x < 0.0 && x.fract() == 0.0 {
        // Zeros of the product in https://dlmf.nist.gov/5.17.E3.
        f64::NEG_INFINITY
    } else if x < 0.0 {
        // Reflect https://dlmf.nist.gov/5.17.E4 using https://dlmf.nist.gov/5.5.E3
        // and https://dlmf.nist.gov/25.12.E9. Reduce before multiplying by 2 pi.
        let z = 1.0 - x;
        let r = x.round() - x;
        log_g1p(z) + z * (sinpi(r).abs() / PI).ln() + clausen(2, TAU * r) / TAU
    } else if x == f64::INFINITY {
        x
    } else {
        log_g1p(x - 1.0)
    }
}

/// Log G(1 + z) for z >= -1/2.
fn log_g1p(z: f64) -> f64 {
    if z < 8.0 {
        // Expand https://dlmf.nist.gov/5.17.E3 at 1. Each extra power halves the tail
        // for |h| <= 1/2. Shift up by https://dlmf.nist.gov/5.17.E1 to avoid cancellation.
        const N: usize = f64::MANTISSA_DIGITS as usize;
        static SERIES: LazyLock<[f64; N]> =
            LazyLock::new(|| core::array::from_fn(|i| ZETA[N - 1 - i] / (N + 2 - i) as f64));
        let n = z.round() as u32;
        let h = z - f64::from(n);
        let p = h * polevl(-h, &*SERIES) - 0.5 * (1.0 + EGAMMA);
        let g = h * (LN_SQRT_TAU - 0.5 + h * p);
        if n == 0 {
            g
        } else {
            (1..n).fold(g + f64::from(n) * lgam1p(h), |s, k| {
                s + f64::from(n - k) * (h + f64::from(k - 1)).ln_1p()
            })
        }
    } else {
        // https://dlmf.nist.gov/5.17.E5 with https://dlmf.nist.gov/5.11.E1.
        // At z >= 8 the first omitted term B_20/(18 * 20 * z^18) is below 9e-17.
        const ZETA_PRIME_NEG_ONE: f64 = -0.165_421_143_700_450_94; // https://dlmf.nist.gov/5.17.E7
        const TERMS: usize = 8;
        let b = bernoulli::<{ 2 * TERMS + 3 }>();
        let t = 1.0 / (z * z);
        let p = (1..=TERMS)
            .rev()
            .fold(0.0, |p, k| p * t + b[2 * k + 2] / (4 * k * (k + 1)) as f64);
        let l = z.ln();
        z * (z * (0.5 * l - 0.75) + LN_SQRT_TAU) + (ZETA_PRIME_NEG_ONE - l / 12.0 + t * p)
    }
}
