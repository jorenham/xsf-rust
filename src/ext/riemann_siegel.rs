//! The Riemann-Siegel theta and Z-functions.

use core::f64::consts::{FRAC_PI_2, FRAC_PI_8, TAU};

use crate::ext::{ln_dd, ln_dd_series};
use crate::utils::{neg_if_odd, pow2};
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::{STIRLING_COEFFS, rs_critical_line, zeta_em_log_abs_coeff};

/// Riemann-Siegel theta function $\vartheta(t)$ for real $t$
///
/// # Definition
///
/// $$
/// \vartheta(t) = \Im \ln\Gamma\left(\frac14 + \frac{it}{2}\right) - \frac{t}{2} \ln\pi
/// $$
///
/// where $t$ is real and $\ln\Gamma$ is the principal branch of the log-gamma function [^DLMF]. It
/// is the phase for which $e^{i\vartheta(t)} \zeta(\tfrac12 + it)$ is real.
///
/// - The function is odd, and its only positive zero is at $t \approx 17.8456$.
///
/// # See also
/// - [`riemann_siegel_z`]: Riemann-Siegel Z-function $Z(t)$
/// - [`loggamma`](crate::loggamma): Principal branch of the log-gamma function $\ln\Gamma(z)$
/// - [`riemann_zeta`](crate::riemann_zeta): Riemann zeta function $\zeta(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/25.10.E2>.
#[must_use]
pub fn riemann_siegel_theta(t: f64) -> f64 {
    if t.is_infinite() {
        t
    } else {
        let (ratio, rest) = theta_terms(t);
        0.5 * t * (ratio.hi.ln() + ratio.lo / ratio.hi) + rest
    }
}

/// Riemann-Siegel Z-function $Z(t)$ for real $t$
///
/// # Definition
///
/// $$
/// Z(t) = e^{i\vartheta(t)} \zeta\left(\frac12 + it\right)
/// $$
///
/// where $t$ is real, $\vartheta$ is the Riemann-Siegel theta function and $\zeta$ is the Riemann
/// zeta function [^DLMF].
///
/// - The function is real and even, with $|Z(t)| = |\zeta(\tfrac12 + it)|$. Its sign changes are
///   zeros of $\zeta$ on the critical line, the first at $t \approx 14.1347$.
/// - Returns `None` for $|t| > 10^{12}$.
///
/// # See also
/// - [`riemann_siegel_theta`]: Riemann-Siegel theta function $\vartheta(t)$
/// - [`riemann_zeta`](crate::riemann_zeta): Riemann zeta function $\zeta(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/25.10.E1>.
#[doc(alias = "hardy_z")]
#[must_use]
pub fn riemann_siegel_z(t: f64) -> Option<f64> {
    // The sum has 4e5 terms here, and one ulp of t is 1/2000 of the mean distance of the zeros.
    const MAX_T: f64 = 1e12;
    // From here on, the truncated Riemann-Siegel correction errs by at most 4ε (measured on a
    // grid).
    const MIN_RIEMANN_SIEGEL_T: f64 = 49.0 * TAU;
    let t = t.abs();
    if t > MAX_T {
        return None;
    }
    let (ratio, rest) = theta_terms(t);
    let theta = ln_dd(ratio) * (0.5 * t) + rest;
    Some(if t >= MIN_RIEMANN_SIEGEL_T {
        // DLMF 25.10.3, where rest + π/8 is θ(t) without its leading terms
        let (n_max, correction) = rs_critical_line(t);
        let tail = C64::cis(rest + FRAC_PI_8) * correction;
        2.0 * cos_sum(n_max, t, |x| theta - ln_dd(x) * t, tail.re)
    } else {
        // For smaller t, the f64 terms of the logarithm change the phases by less than 1e-17.
        let phase = |x: f64| theta - ln_dd_series::<1>(x) * t;
        let (n_max, tail) = euler_maclaurin_tail(t);
        let (sin, cos) = phase(f64::from(n_max) + 0.5).sin_cos();
        cos_sum(n_max, t, phase, tail.re * cos - tail.im * sin)
    })
}

/// tail + Σ cos(phase(n)) / √n for n <= N, where phase(n) = θ(t) - t ln(n)
fn cos_sum(n_max: u32, t: f64, phase: impl Fn(f64) -> Dd, tail: f64) -> f64 {
    let t_ln_2 = Dd::LN_2 * t;
    let mut sum = Dd::new(tail);
    // Each n is an m > N/2 divided by a power of 2, which saves half of the logarithms.
    for m in n_max / 2 + 1..=n_max {
        let (mut n, mut phase) = (m, phase(f64::from(m)));
        loop {
            sum = sum + phase.sin_cos().1 / f64::from(n).sqrt();
            if n % 2 == 1 {
                break;
            }
            n /= 2;
            phase = phase + t_ln_2;
        }
    }
    sum.hi
}

/// `(N, c)` with ζ(s) = Σ n^(-s) + c x^(-it) for n <= N, where s = 1/2 + it and x = N + 1/2
///
/// The midpoint form of the Euler-Maclaurin formula (DLMF 2.10.1, 24.4.27) gives
///
/// c = √x (1/(s - 1) + Σ B[2k](1/2) / (2k)! s (s + 1) ... (s + 2k - 2) / x^(2k)).
fn euler_maclaurin_tail(t: f64) -> (u32, C64) {
    // A compromise: more terms shorten the sum over n at t = 308 and lengthen it below t = 50.
    const TERMS: usize = 30;
    const DEGREE: f64 = (2 * TERMS) as f64;
    let s = c64(0.5, t);
    // Puts the bound (|s + DEGREE| / (2πx))^(DEGREE + 1) of the first omitted term below ε.
    let n = ((s + DEGREE).norm() / TAU * f64::EPSILON.powf(-1.0 / (DEGREE + 1.0))).ceil();
    let x = n + 0.5;
    let series = (1..=TERMS).rev().fold(C64::ZERO, |sum, k| {
        let degree = (2 * k) as f64;
        let coeff = (1.0 - pow2(1 - degree as i32)) * zeta_em_log_abs_coeff(k).exp();
        sum * ((s + (degree - 1.0)) / x) * ((s + degree) / x) + neg_if_odd(k, coeff)
    });
    (n as u32, x.sqrt() * (1.0 / (s - 1.0) + s / x * series / x))
}

/// `(r, s)` with θ(t) = t/2 ln(r) + s and bounded s, where r = |t|/(2πe) for |t| ≥ 8
///
/// The duplication and reflection formulas (DLMF 5.5.5, 5.5.3) give
///
/// θ(t) = (Im ln Γ(1/2 + it) - t ln(2π) - atan(tanh(πt/2))) / 2.
fn theta_terms(t: f64) -> (Dd, f64) {
    // At |z| ≥ 8 the first omitted term of ln Γ(1/2 + z) is below 2^-53.
    const MIN_NORM: f64 = 8.0;
    // Stirling's series (DLMF 5.11.8) at z = n + it and n steps down with Γ(x + 1) = x Γ(x) give Im
    // ln Γ(1/2 + it) = t (ln|z| - 1) + Im(tail) + n arg(z) - Σ arg(k + 1/2 + it) for k < n.
    let n = (MIN_NORM * MIN_NORM - t * t).max(0.0).sqrt().ceil();
    let z = c64(n, t);
    let ratio = Dd::new(z.norm()).quick_div(Dd::TAU_E);
    let rz = z.conj() / z.norm_sqr();
    let tail = rz * (rz * rz).evalpoly(&HALF_STIRLING_COEFFS);
    // Σ (arg(k + 1/2 + it) - arg(z)), whose terms all have the sign of t, so that none cancel
    let shift: f64 = (0..n as u32)
        .map(|k| f64::from(k) + 0.5)
        .map(|x| (t * (n - x) / (n * x + t * t)).atan())
        .sum();
    (ratio, 0.5 * (tail.im - shift - (FRAC_PI_2 * t).tanh().atan()))
}

/// Coefficients `B[2n](1/2) / (2n (2n - 1))` of ln Γ(z + 1/2), highest degree first, with
/// `B[2n](1/2) = (2^(1 - 2n) - 1) B[2n]` (DLMF 5.11.8, 24.4.27)
const HALF_STIRLING_COEFFS: [f64; STIRLING_COEFFS.len()] = {
    let mut coeffs = STIRLING_COEFFS;
    let mut power = 0.5;
    let mut i = coeffs.len();
    while i > 0 {
        i -= 1;
        coeffs[i] *= power - 1.0;
        power /= 4.0;
    }
    coeffs
};
