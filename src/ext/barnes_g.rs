use core::array;
use core::f64::consts::{PI, TAU};
use std::sync::LazyLock;

use crate::consts::{EGAMMA, LN_SQRT_TAU};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::polevl::polevl;
use crate::xsf::cephes::{ZETA, gamma};
use crate::{bernoulli, clausen, lgam1p, rgamma, sinpi};

/// Barnes G-function $G(x)$ for real $x$
///
/// # Definition
///
/// $$
/// G(x) = \begin{cases}
/// 1 & x = 1, \\\\
/// \Gamma(x-1) G(x-1) & \text{otherwise},
/// \end{cases}
/// $$
///
/// where $x \notin \\{0, -1, -2, \ldots\\}$ and $\Gamma$ is the gamma function [^DLMF].
///
/// - At $x = -n$ for $n = 0, 1, \ldots$, the zero has order $n+1$.
/// - For integers $n \ge 0$, $G(n+2)$ is the [superfactorial](crate::superfactorial)
///   $\mathrm{sf}(n)$.
/// - Overflow gives signed infinity. The value at $+\infty$ is $+\infty$.
/// - NaN and $-\infty$ give NaN.
///
/// # See also
/// - [`log_barnes_g`]: Natural logarithm of $\abs{G(x)}$
/// - [`gamma`](crate::gamma): Gamma function $\Gamma(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/5.17.E1>.
#[must_use]
pub fn barnes_g(x: f64) -> f64 {
    if x.abs() <= 0.5 {
        // G(x) = x G(1 + x)/Gamma(1 + x), DLMF 5.17.1.
        x * (log_g1p(x) - lgam1p(x)).exp()
    } else if x < 0.0 && x.fract() == 0.0 {
        // Zeros of the product in DLMF 5.17.3.
        0.0
    } else if x >= 29.0 {
        // G(28) < f64::MAX < G(29) by DLMF 5.17.2.
        f64::INFINITY
    } else if x.fract() == 0.0 {
        // Round the superfactorial once, DLMF 5.17.2.
        let (g, _) =
            (1..x as u32).fold((Dd::ONE, Dd::ONE), |(g, fact), k| (g * fact, fact * f64::from(k)));
        g.hi
    } else if (0.5..5.5).contains(&x) {
        // Compare log rounding with n - 1 product steps. First log G(n) > n - 1 at n = 6.
        log_g1p(x - 1.0).exp()
    } else if x > -43.0 {
        // Shift G(1 + h) by Gamma or its reciprocal using DLMF 5.17.1 and 5.5.1.
        let n = x.round() as i32;
        let h = x - f64::from(n);
        let g = log_g_series(h).exp();
        let (step, fact) = if x < 0.0 {
            (-1.0, h * rgamma(1.0 + h))
        } else {
            (1.0, gamma(1.0 + h))
        };
        (1..=(n - 1).abs())
            .fold((g, fact), |(g, fact), k| (g * fact, fact * (h + step * f64::from(k))))
            .0
    } else {
        // For nonintegers x <= -43, spacing >= 2^-47 gives |sin(pi x)| >= 2^-46,
        // forcing overflow by DLMF 5.17.4.
        // Odd-order zeros at the nonpositive even integers, DLMF 5.17.3.
        let g = if x.is_finite() {
            f64::INFINITY
        } else {
            f64::NAN
        };
        if -x % 4.0 < 2.0 { -g } else { g }
    }
}

/// Natural logarithm $\ln\abs{G(x)}$ of the Barnes G-function for real $x$
///
/// # Definition
///
/// $$
/// L(x) = \ln\abs{G(x)} = \begin{cases}
/// 0 & x = 1, \\\\
/// L(x-1) + \ln\abs{\Gamma(x-1)} & \text{otherwise},
/// \end{cases}
/// $$
///
/// where $x \notin \\{0, -1, -2, \ldots\\}$, $G$ is the [Barnes G-function](barnes_g) [^DLMF], and
/// $\Gamma$ is the gamma function.
///
/// - At nonpositive integers the result is $-\infty$.
/// - Overflow and $+\infty$ give $+\infty$.
/// - NaN and $-\infty$ give NaN.
///
/// # See also
/// - [`barnes_g`]: Barnes G-function $G(x)$
/// - [`gammaln`](crate::gammaln): Natural logarithm of $\abs{\Gamma(x)}$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/5.17.E1>.
#[must_use]
pub fn log_barnes_g(x: f64) -> f64 {
    if x.abs() <= 0.5 {
        x.abs().ln() + (log_g1p(x) - lgam1p(x))
    } else if x < 0.0 && x.fract() == 0.0 {
        // Zeros of the product in DLMF 5.17.3.
        f64::NEG_INFINITY
    } else if x < 0.0 {
        // Reflect DLMF 5.17.4 using 5.5.3 and 25.12.9. Reduce before multiplying by 2 pi.
        let z = 1.0 - x;
        let r = x.round() - x;
        log_g1p(z) + z * (sinpi(r).abs() / PI).ln() + clausen(2, TAU * r) / TAU
    } else if x == f64::INFINITY {
        x
    } else {
        log_g1p(x - 1.0)
    }
}

/// Log G(1 + h) for |h| <= 1/2.
fn log_g_series(h: f64) -> f64 {
    // Expand DLMF 5.17.3 at 1. Each extra power halves the tail for |h| <= 1/2.
    const N: usize = f64::MANTISSA_DIGITS as usize;
    static SERIES: LazyLock<[f64; N]> =
        LazyLock::new(|| array::from_fn(|i| ZETA[N - 1 - i] / (N + 2 - i) as f64));
    let p = h * polevl(-h, &*SERIES) - 0.5 * (1.0 + EGAMMA);
    h * (LN_SQRT_TAU - 0.5 + h * p)
}

/// Log G(1 + z) for z >= -1/2.
fn log_g1p(z: f64) -> f64 {
    if z < 8.0 {
        // Shift up by DLMF 5.17.1 to avoid cancellation.
        let n = z.round() as u32;
        let h = z - f64::from(n);
        let g = log_g_series(h);
        if n == 0 {
            g
        } else {
            (1..n).fold(g + f64::from(n) * lgam1p(h), |s, k| {
                s + f64::from(n - k) * (h + f64::from(k - 1)).ln_1p()
            })
        }
    } else {
        // DLMF 5.17.5 with 5.11.1.
        // At z >= 8 the first omitted term B_20/(18 * 20 * z^18) is below 9e-17.
        const ZETA_PRIME_NEG_ONE: f64 = -0.165_421_143_700_450_94; // DLMF 5.17.7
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
