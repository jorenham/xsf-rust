//! The Riemann-Siegel theta function.

use core::f64::consts::FRAC_PI_2;

use crate::xsf::STIRLING_COEFFS;
use crate::xsf::c64::c64;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;

/// Riemann-Siegel theta function $\vartheta(t)$ for real $t$
///
/// # Definition
///
/// $$
/// \vartheta(t) = \Im \ln\Gamma\left(\frac14 + \frac{it}{2}\right) - \frac{t}{2} \ln\pi
/// $$
///
/// where $\ln\Gamma$ is the principal branch of the log-gamma function [^DLMF].
///
/// - $\vartheta$ is odd, and its only positive zero is $t \approx 17.8456$.
/// - $e^{i\vartheta(t)} \zeta(\tfrac12 + it)$ is real.
///
/// # Examples
///
/// ```
/// // next to the zero at t = 17.845599540410...
/// assert!(xsf::riemann_siegel_theta(17.845_599_540_4).abs() < 1e-10);
/// ```
///
/// # See also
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
