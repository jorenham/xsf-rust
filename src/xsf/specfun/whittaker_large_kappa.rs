//! Unlike in xsf: `M_{κ,μ}(x)` for large `κ` and `x > 0`, where it oscillates, and from that also
//! `M(a, b, x)` for large negative `a` and `L_n^(α)(x)` for large `n`, without their recurrences

use core::f64::consts::PI;

use super::hyp1f1_recurrence::MAX_SERIES_ITERATIONS;
use super::hyperg::REPLAY_TOL;
use crate::ext::{exp_rounded_times, ln_dd, ln_gamma};
use crate::utils::pow2;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::polevl::polevl;

/// The largest error of `cos(p)` in `whittaker_wave`, less than what rounding `x` can change
const MAX_ERROR: f64 = pow2(-45);
/// The least `κx` for which `wave_error` can be below that
const MIN_KAPPA_X: f64 = pow2(16);

/// An estimate of the error of `cos(p)` in `whittaker_wave`, or infinite or NaN where that fails
fn wave_error(k: f64, mu: f64, x: f64) -> f64 {
    let (s, m) = (k * x, mu * mu);
    let f = s - x * x / 4.0 - m;
    // (the double-double `p0 < πκ` is only accurate for these `κ`)
    if !(f > 0.0 && k <= 1.0 / f64::EPSILON) {
        return f64::INFINITY;
    }
    // About the ratio of two successive `p_i`, and what `p2` leaves out. The factor is measured.
    let d = (1.0 + x / k) * (s / f).powi(2) / f;
    let q = m / (k * k);
    f64::EPSILON + d * d.sqrt() * (d + 10.0 * q * (q + m / s)) / 28.0
}

/// `w` with `M_{κ,μ}(x) = Γ(1 + 2μ) sqrt(Γ(1/2 - μ + κ) / Γ(1/2 + μ + κ)) w`, and its relative
/// error, if that is small except near the zeros
///
/// In `ln(x)`, `W = M_{κ,μ}(x) / sqrt(x)` solves `W'' + f W = 0` for `f = κx - x^2/4 - μ^2` (DLMF
/// 13.14.1). So `W = C cos(p) / sqrt(p')`, with `p'^2 = f + sqrt(p') (1 / sqrt(p'))''`. This has a
/// Liouville-Green expansion `p = p0 + p1 + p2 + ...`, with `p0' = sqrt(f)` and `p_i` of the order
/// of `κ^(1 - 2i)`. For small `x` it is that of `J_(2μ)(2 sqrt(κx))` (DLMF 13.8.9, 10.17.3), which
/// gives `C` and the constant of `p0`.
fn whittaker_wave(kappa: Dd, mu: Dd, x: f64) -> Option<(f64, f64)> {
    // The coefficients of `μ^0` and `μ^2` in `p2`, and of `μ^0` in `p2'`, by powers of `x / κ`
    const P2_0: [f64; 7] = [7.0, -126.0, 882.0, -1440.0, 7200.0, 10080.0, -12000.0];
    const P2_1: [f64; 8] =
        [21.0, -378.0, 2772.0, -15084.0, 13680.0, -116928.0, 145344.0, -116928.0];
    const DP2_0: [f64; 5] = [25.0, 112.0, 360.0, -512.0, 400.0];

    let error = wave_error(kappa.hi, mu.hi, x);
    (error <= MAX_ERROR).then_some(())?;
    let (kx, mu2, half_x) = (kappa * x, mu * mu, Dd::new(x / 2.0));
    let f = kx - half_x * half_x - mu2;
    let r = f.sqrt();
    let p0 = r
        + kappa * (r / kappa).atan2(1.0 - half_x / kappa)
        + mu * (mu * r * 2.0 / kx).atan2(1.0 - mu2 * 2.0 / kx)
        - (mu * 2.0 + 0.5) * Dd::FRAC_PI_2;

    let (v, s, m) = (x / kappa.hi, kx.hi, mu2.hi);
    let q = m / kappa.hi / kappa.hi;
    let (f, r) = (f.hi, r.hi);
    let p1 = -(s * (12.0 + v * (v - 12.0)) + m * (8.0 + 6.0 * v * v - 16.0 * q))
        / (192.0 * (1.0 - q) * f * r);
    let p2 = -(s * s * (s * polevl(v, &P2_0) + m * polevl(v, &P2_1))
        + m * m * (512.0 * m - 48384.0 * s))
        / (1474560.0 * ((1.0 - q) * f * r).powi(3));
    // p' = sqrt(f) (1 + dp1 + dp2)
    let dp1 = s * (s * (4.0 + v * v) + 16.0 * m * (1.0 - v)) / (128.0 * f.powi(3));
    let dp2 = -s * s * (s * s * polevl(v, &DP2_0) + m * (7296.0 * s + 8960.0 * m))
        / (32768.0 * f.powi(6));

    let (_, cos) = (p0 + (p1 + p2)).sin_cos();
    let w = cos * (x / (PI * r * (1.0 + (dp1 + dp2)))).sqrt();
    Some((w, error / cos.abs()))
}

/// `ln(sqrt(Γ(1/2 - μ + κ) / Γ(1/2 + μ + κ)))`
fn ln_amplitude(kappa: Dd, mu: Dd) -> Option<Dd> {
    let ln_gamma = |mu| ln_gamma(kappa + mu + 0.5).map(|g| g.0);
    Some((ln_gamma(-mu)? - ln_gamma(mu)?).mul_pwr2(0.5))
}

/// `e^l M_{κ,μ}(x)`, but `None` near the zeros of a polynomial, where `laguerre_poly_checked` is
/// more accurate
pub(crate) fn whittaker_m_large_kappa(
    kappa: Dd,
    mu: Dd,
    x: f64,
    l: impl FnOnce() -> Dd,
) -> Option<f64> {
    let (w, error) = whittaker_wave(kappa, mu, x)?;
    let polynomial = kappa <= MAX_SERIES_ITERATIONS && (kappa - mu - 0.5).is_integer();
    (error <= REPLAY_TOL || !polynomial).then_some(())?;
    let (ln_gamma, sign, _) = ln_gamma(mu * 2.0 + 1.0)?;
    Some(exp_rounded_times(l() + ln_gamma + ln_amplitude(kappa, mu)?, Dd::new(sign * w)))
}

/// `(κ, μ)` with `M(a, b, x) = e^(x/2) |x|^(-μ - 1/2) M_{κ,μ}(|x|)` (DLMF 13.14.4, and 13.2.39 for
/// `x < 0`), unless `κ|x|` is certainly too small for `whittaker_wave`
#[inline]
fn whittaker_parameters(a: f64, b: Dd, x: f64) -> Option<(Dd, Dd)> {
    ((b.hi / 2.0 - a) * x >= MIN_KAPPA_X).then_some(())?;
    Some(((b.mul_pwr2(0.5) - a) * x.signum(), (b - 1.0).mul_pwr2(0.5)))
}

/// `ln(e^(x/2) |x|^(-μ - 1/2))`
fn ln_kummer_factor(mu: Dd, x: f64) -> Dd {
    Dd::new(x / 2.0) - (mu + 0.5) * ln_dd(x.abs())
}

/// `M(a, b, x)` for large negative `a` and `x > 0`, or `b - a` and `x < 0`
#[inline]
pub(crate) fn hyp1f1_large_neg_a(a: f64, b: f64, x: f64) -> Option<f64> {
    let (kappa, mu) = whittaker_parameters(a, b.into(), x)?;
    whittaker_m_large_kappa(kappa, mu, x.abs(), || ln_kummer_factor(mu, x))
}

/// `L_n^(α)(x) = binom(n + α, n) M(-n, α + 1, x)` (DLMF 13.6.19) for large `n` and `x > 0`
#[inline]
pub(crate) fn laguerre_large_n(n: f64, alpha: f64, x: f64) -> Option<f64> {
    let (kappa, mu) = whittaker_parameters(-n, Dd::new(alpha) + 1.0, x)?;
    let (w, _) = whittaker_wave(kappa, mu, x)?;
    Some(exp_rounded_times(ln_kummer_factor(mu, x) - ln_amplitude(kappa, mu)?, Dd::new(w)))
}
