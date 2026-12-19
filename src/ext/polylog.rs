use core::f64::consts::{LN_2, PI, TAU};

use num_complex::Complex;

use super::quadpack::quad;
use crate::consts::{EGAMMA, LN_EPSILON};
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::consts::MAXLOG;
use crate::xsf::cephes::{lgam_sgn, lgam1p, rgamma};
use crate::xsf::kahan_step;
use crate::xsf::log::clog1p;
use crate::{
    cospi, expit, gamma, gammaln, gen_harmonic, log1mexp, riemann_zeta, sinpi, softplus, zetac,
};

// Measured: use faster direct powers at moderate orders and scale before range loss.
const MIN_DIRECT_ORDER: f64 = -32.0;
// Keep the log series within hypot(4, π), below its convergence radius of 2*π.
// Measured: 3.5 sends costly calls to inversion, 4.5 lengthens the log series.
const LOG_SERIES_MAX_RE: f64 = 4.0;
// exp(-40) < EPSILON/50, leaving room below roundoff.
const LOG_ROUNDOFF_LIMIT: f64 = -40.0;

/// Argument type for [`polylog`].
pub trait PolylogArg: crate::sealed::Sealed {
    /// Evaluate the polylogarithm of order `s`.
    fn polylog(self, s: f64) -> Self;
}

impl PolylogArg for f64 {
    fn polylog(self, s: f64) -> Self {
        if self > 1.0 && !(s <= 0.0 && s.fract() == 0.0) {
            f64::NAN
        } else {
            cpolylog(s, self.into()).re
        }
    }
}

impl PolylogArg for Complex<f64> {
    fn polylog(self, s: f64) -> Self {
        cpolylog(s, self.into()).into()
    }
}

/// Polylogarithm $\Li_s(z)$ of real order $s$
///
/// # Definition
///
/// For $|z| < 1$ [^DLMF],
///
/// $$ \Li_s(z) = \sum_{k=1}^\infty \frac{z^k}{k^s}. $$
///
/// Elsewhere the function is defined by analytic continuation. Complex arguments use the
/// principal branch, with values on the cut $[1, \infty)$ taken from the upper half-plane.
/// At $z = 1$ the result is $\zeta(s)$ for $s > 1$ and $+\infty$ for $s \le 1$. Real $z > 1$
/// returns NaN unless $s$ is a non-positive integer.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/25.12.E10>.
///
/// # Types
///
/// The argument and result are both [`f64`] or both [`Complex<f64>`].
///
/// # See also
/// - [`zeta`](crate::zeta): Hurwitz zeta function, reducing to $\zeta(s)$ at $q = 1$
/// - [`spence`](crate::spence): Dilogarithm $\Li_2(1-z)$
/// - [`fermi_dirac_integral`](crate::fermi_dirac_integral): Complete Fermi-Dirac integral
///   $-\Li_{j+1}(-e^x)$
#[must_use]
#[inline]
pub fn polylog<T: PolylogArg>(s: f64, z: T) -> T {
    z.polylog(s)
}

/// Evaluate `Li_{j+1}(exp(x))` for nonpositive x, retaining j near the zeta pole.
pub(crate) fn polylog_exp(j: f64, x: f64) -> f64 {
    let s = j + 1.0;
    if x == 0.0 {
        // At z = 1 use zeta(1 + j), DLMF 25.12.10.
        if j <= 0.5 {
            j.recip() + regular_zeta(j)
        } else {
            riemann_zeta(s)
        }
    } else if x - s * LN_2 <= LOG_ROUNDOFF_LIMIT {
        // The tail is at most three times the second term (geometric for s < 2, integral test
        // otherwise), DLMF 25.12.10.
        x.exp()
    } else if s == 1.0 {
        // Sum z^k/k as -ln(1 - z), DLMF 25.12.10.
        -log1mexp(x)
    } else if x <= -LN_2 {
        // At tiny fugacity scale if exp(x) underflows or t_3 / t_2 exceeds the power series bound.
        let log_ratio = x - s * 0.5_f64.ln_1p();
        if x < LOG_ROUNDOFF_LIMIT && (x < f64::MIN_POSITIVE.ln() || log_ratio > -LN_2) {
            scaled_negative_series(s, x, 1.0)
        } else {
            polylog(s, x.exp())
        }
    } else if s < -1.0 {
        pole_sum(s, x.into(), false).re
    } else {
        // Use ln(z) = x directly, including the integer limit of DLMF 25.12.12.
        log_series(s, x.into()).re
    }
}

/// Evaluate the real polylogarithm at `-exp(x)` from its log magnitude.
pub(crate) fn polylog_neg_exp(s: f64, x: f64) -> f64 {
    // A degree d with 4 * 2^(-d) < EPSILON, including the 2*ζ(d) coefficient bound.
    const UNSHIFTED_EM_BOUND_DEGREE: f64 = 64.0;

    if !s.is_finite() || x.is_nan() {
        return f64::NAN;
    }
    if s == 1.0 {
        return -softplus(x);
    }
    if s == 0.0 {
        return -expit(x);
    }
    if x == f64::INFINITY {
        return if s > 0.0 { f64::NEG_INFINITY } else { -0.0 };
    }
    // The alternating-series or gamma-integral bound is exp(x - s*ln(2)) relative to exp(x).
    if (-s).mul_add(LN_2, x) <= LOG_ROUNDOFF_LIMIT {
        return -x.exp();
    }
    // Tiny fugacity can coexist with large later terms at orders that need scaling.
    if x < LOG_ROUNDOFF_LIMIT && s < MIN_DIRECT_ORDER {
        return scaled_negative_series(s, x, -1.0);
    }
    if x <= LOG_SERIES_MAX_RE {
        return cpolylog(s, (-x.exp()).into()).re;
    }
    let c = cospi(s);
    let back = if c == 0.0 {
        0.0
    } else {
        c * polylog_neg_exp(s, -x)
    };
    if s < 0.0 && s.fract() == 0.0 {
        return -back;
    }
    // For a ≤ s, monotonicity in gamma shape gives F ≥ x^a / (2*Γ(a+1)).
    if s > 0.0 && x > MAXLOG {
        // At x = a = MAX_EXP, Stirling already puts the lower bound above f64::MAX.
        let a = s.min(x).min(f64::from(f64::MAX_EXP));
        if a.mul_add(x.ln(), -gammaln(a + 1.0)) > MAXLOG + LN_2 {
            return f64::NEG_INFINITY;
        }
    }
    let q = c64(x, PI);
    // For k = 0..d, the mean of (|s| + k)/x is at most 1/2, bounding the degree-d correction.
    if x >= UNSHIFTED_EM_BOUND_DEGREE + 2.0 * s.abs() {
        let correction = hurwitz(s, q, 0, |w| (w / x).powf(s)).re;
        let g = rgamma(s + 1.0);
        // Split x^s into two factors to keep the gamma-normalized product in range.
        let scale = x.powf(0.5 * s);
        if g.is_normal() && scale.is_normal() {
            return ((g * scale) * correction) * scale - back;
        }
        let (lg, sign) = lgam_sgn(s + 1.0);
        return f64::from(sign) * C64::from(correction).mul_exp(s.mul_add(x.ln(), -lg)).re - back;
    }
    let value = inversion_correction(s, q, true).re - back;
    if value.is_nan() && s < -1.0 {
        pole_sum(s, q, true).re
    } else {
        value
    }
}

/// Sum around the largest term at negative orders when it dominates the series.
fn scaled_negative_series(s: f64, x: f64, sign: f64) -> f64 {
    // Cap the backward sum at 31 terms.
    const MAX_SERIES_PEAK: u32 = 32;
    // The peak follows the last magnitude ratio exp(x - s*log1p(1/k)) of at least one.
    let peak = ((x / s).exp_m1().recip() as u32).saturating_add(1);
    // Near the peak the log ratio falls by about |x|/k per step, so below k = |x| the terms decay
    // fast on both sides of the peak.
    if peak > MAX_SERIES_PEAK || f64::from(peak) >= -x {
        let negative = sign < 0.0;
        return pole_sum(s, c64(x, if negative { PI } else { 0.0 }), negative).re;
    }
    let ratio = |k| (-s).mul_add((1.0 / f64::from(k)).ln_1p(), x);
    let (mut sum, mut err) = (1.0, 0.0);
    let mut term = 1.0;
    for k in (1..peak).rev() {
        term *= sign * (-ratio(k)).exp();
        kahan_step(&mut sum, &mut err, term);
    }
    term = 1.0;
    for k in peak.. {
        term *= sign * ratio(k).exp();
        kahan_step(&mut sum, &mut err, term);
        if term.abs() <= f64::EPSILON * sum.abs() {
            break;
        }
    }
    let k = f64::from(peak);
    // Split the peak magnitude exp(k*x - s*ln(k)) so the sum can absorb one factor first.
    let scale = ((-s / k).mul_add(k.ln(), x) * (0.5 * k)).exp();
    let sign = if peak.is_multiple_of(2) { 1.0 } else { sign };
    ((sign * sum) * scale) * scale
}

fn cpolylog(s: f64, z: C64) -> C64 {
    // At s >= -1, this radius keeps all term ratios at most one.
    const POWER_SERIES_RADIUS: f64 = 0.5;
    // Measured: bound |t_2 / t_1| = |z| * 2^(-s) below one without frequent pole sums.
    const SECOND_RATIO_LIMIT: f64 = 0.75;

    if s.is_nan() || z.is_nan() {
        return C64::NAN;
    }
    if z == C64::ZERO {
        return z;
    }
    if z == C64::ONE {
        return riemann_zeta(s.max(1.0)).into();
    }
    if s == f64::NEG_INFINITY {
        return C64::NAN;
    }
    if z == -C64::ONE && s < 0.0 && s % 2.0 == 0.0 {
        return C64::ZERO;
    }
    if !z.is_finite() {
        return match (z.re, z.im, s) {
            (f64::NEG_INFINITY, 0.0, s) if s > 0.0 => C64::NEG_INFINITY,
            (_, 0.0, 0.0) => (-1.0).into(),
            (f64::NEG_INFINITY, 0.0, s) if s < 0.0 => C64::ZERO,
            (_, 0.0, s) if s < 0.0 && s.fract() == 0.0 => C64::ZERO,
            _ => C64::NAN,
        };
    }
    // The correction rounds away at this order even at the largest finite magnitude.
    if s >= 2.0 * (f64::from(f64::MAX_EXP) + f64::from(f64::MANTISSA_DIGITS)) {
        return z;
    }
    // Normalize to the upper half-plane, including either signed zero on the cut.
    if z.im < 0.0 {
        return cpolylog(s, z.conj()).conj();
    }
    let z = c64(z.re, z.im.abs());
    // Outside the power series, return z when the second-term bound rounds away, which for
    // x > 1/2 needs s > 52.
    if s > f64::from(f64::MANTISSA_DIGITS - 1) && z.is_real() && z.re < -POWER_SERIES_RADIUS {
        let x = -z.re;
        if (x * (-0.5 * s).exp2()).powi(2) < 0.5 * (x - x.next_down()) {
            return z;
        }
    }
    let r = z.norm();
    let value = if s == 1.0 {
        -clog1p(-z)
    } else if s == -1.0 {
        let w = 1.0 - z;
        if w.re == 0.0 {
            let inv = 1.0 / w.im;
            c64(-inv * inv, inv)
        } else {
            z / w / w
        }
    } else if r <= POWER_SERIES_RADIUS
        && (s >= -1.0
            || r <= SECOND_RATIO_LIMIT * s.exp2()
            // For positive sums below MIN_DIRECT_ORDER, bound |t_3 / t_2| = |z| * (3/2)^(-s)
            // by 1/2 in log space.
            || z.is_real()
                && z.re > 0.0
                && (s >= MIN_DIRECT_ORDER || r.ln() - s * 0.5_f64.ln_1p() <= -LN_2))
    {
        power_series(s, z)
    } else {
        let mu = z.ln();
        if mu.re > LOG_SERIES_MAX_RE {
            inversion(s, z, mu)
        } else if s < MIN_DIRECT_ORDER && z.is_real() && r <= POWER_SERIES_RADIUS {
            scaled_negative_series(s, mu.re, z.re.signum()).into()
        } else if s < -1.0 {
            pole_sum(s, mu, z.is_real() && z.re < 0.0)
        } else {
            log_series(s, mu)
        }
    };
    if z.is_real() && (z.re < 1.0 || s <= 0.0 && s.fract() == 0.0) {
        value.re.into()
    } else {
        value
    }
}

fn power_series(s: f64, z: C64) -> C64 {
    let (mut sum, mut err, mut term) = (C64::ONE, C64::ZERO, C64::ONE);
    let r = z.norm();
    for k in 1.. {
        let k = f64::from(k);
        // Use a split binary power to keep the first ratio accurate and in range at large orders.
        let step = if s < MIN_DIRECT_ORDER && k == 1.0 {
            let factor = (0.5 * s).exp2();
            z / factor / factor
        } else {
            z.mul_exp(-s * (1.0 / k).ln_1p())
        };
        term *= step;
        let next = r.max(step.norm());
        if term.norm() <= (1.0 - next) * f64::EPSILON * sum.norm() {
            break;
        }
        kahan_step(&mut sum, &mut err, term);
    }
    z * sum
}

fn log_series(s: f64, mu: C64) -> C64 {
    let order = s.round();
    let pole = order - 1.0;
    let mut sum = if pole >= 0.0 {
        C64::ZERO
    } else {
        gamma(1.0 - s) * (-mu).powf(s - 1.0)
    };
    if !sum.is_finite() {
        sum = scaled_power(-mu, s - 1.0, gammaln(1.0 - s));
        if !sum.is_finite() {
            return sum;
        }
    }
    let tolerance = f64::EPSILON * (1.0 - mu.norm() / TAU);
    let (mut err, mut p) = (C64::ZERO, C64::ONE);
    // The reflection factor sin(π * (s - k) / 2) repeats every four terms.
    let (sin, cos) = (sinpi(0.5 * (s % 4.0)), cospi(0.5 * (s % 4.0)));
    for k in 0.. {
        let x = s - f64::from(k);
        let term = if f64::from(k) == pole {
            p * pole_limit(k, s - order, (-mu).ln())
        } else if x > -1.0 {
            p * riemann_zeta(x)
        } else {
            if k == 0 || s - f64::from(k - 1) > -1.0 {
                p *= 2.0 * gamma(1.0 - x) * TAU.powf(x - 1.0);
            }
            // Bound the tail using the coefficient envelope, including at the trivial zeros.
            if p.norm() <= tolerance * sum.norm() {
                break;
            }
            p * ([sin, -cos, -sin, cos][(k % 4) as usize] * riemann_zeta(1.0 - x))
        };
        kahan_step(&mut sum, &mut err, term);
        p *= if x <= -1.0 {
            (mu / TAU) * ((1.0 - x) / f64::from(k + 1))
        } else {
            mu / f64::from(k + 1)
        };
        if p == C64::ZERO {
            break;
        }
    }
    sum
}

/// Combine the gamma and zeta poles nearest a positive integer order.
fn pole_limit(n: u32, d: f64, log_mu: C64) -> C64 {
    if d == 0.0 {
        return gen_harmonic(u64::from(n), 1.0) - log_mu;
    }
    let log_gamma = (1..=n).fold(lgam1p(-d), |sum, j| sum - (d / f64::from(j)).ln_1p());
    let w = d * log_mu + log_gamma;
    let (sin, cos) = w.im.sin_cos();
    let expm1 = c64(w.re.exp_m1() * cos - 2.0 * (0.5 * w.im).sin().powi(2), w.re.exp() * sin);
    regular_zeta(d) - expm1 / d
}

/// Regular part of `zeta(1 + d)` for `|d| <= 1/2`, <https://dlmf.nist.gov/25.2.E4>.
fn regular_zeta(d: f64) -> f64 {
    STIELTJES.iter().rfold(0.0_f64, |p, &a| p.mul_add(d, a))
}

/// Coefficients `(-1)^n gamma_n / n!` in the Laurent series <https://dlmf.nist.gov/25.2.E4>.
/// Twelve terms put the first omitted term below EPSILON for `|d| <= 1/2`.
const STIELTJES: [f64; 12] = [
    EGAMMA,
    0.07281584548367673,
    -0.00484518159643616,
    -0.00034230573671722433,
    9.689041939447084e-05,
    -6.6110318108421895e-06,
    -3.316240908752772e-07,
    1.0462094584479188e-07,
    -8.733218100273798e-09,
    9.47827778276236e-11,
    5.658421927608708e-11,
    -6.768689863513697e-12,
];

/// Euler-Maclaurin for the scaled Hurwitz zeta in the inversion and pole sums.
fn hurwitz(s: f64, q: C64, shift: u32, power: impl Fn(C64) -> C64) -> C64 {
    let w = q + c64(0.0, TAU * f64::from(shift));
    let inv = 1.0 / w;
    let inv2 = inv * inv;
    let p = power(w);
    let si = c64(0.0, s * TAU);
    let mut sum = -p + 0.5 * si * (p * inv);
    let mut err = C64::ZERO;
    let mut term = s * (1.0 - s) * p * inv2;
    let mut previous = f64::INFINITY;
    for k in 1.. {
        let size = term.norm();
        let k = f64::from(k);
        if !size.is_finite() || size == 0.0 || (2.0 * k > s + 1.0 && size >= previous) {
            break;
        }
        kahan_step(&mut sum, &mut err, -2.0 * (1.0 + zetac(2.0 * k)) * term);
        if 2.0 * k > s + 1.0 && size <= f64::EPSILON * sum.norm() {
            break;
        }
        term *= ((2.0 * k - s) * (2.0 * k + 1.0 - s)) * inv2;
        previous = size;
    }
    for k in (0..shift).rev() {
        let a = q + c64(0.0, TAU * f64::from(k));
        kahan_step(&mut sum, &mut err, si * (power(a) / a));
    }
    sum
}

/// Sum the logarithmic poles, pairing conjugates on the negative real axis.
fn pole_sum(s: f64, mu: C64, negative_real: bool) -> C64 {
    // Ten periods damp the pole tail before its Euler-Maclaurin terms reach their minimum.
    // Measured: six periods raised the peak error from 1.5e-13 to 9.2e-13.
    const POLE_SHIFT: u32 = 10;

    let log_gamma = || gammaln(-s) + (-s).ln();
    let lg = (s < MIN_DIRECT_ORDER).then(log_gamma);
    let g = if lg.is_none() { -s * gamma(-s) } else { 1.0 };
    let power = |z: C64| match lg {
        Some(lg) => scaled_power(z, s, lg),
        None => g * z.powf(s),
    };
    let si = c64(0.0, s * TAU);
    let tail = |q| hurwitz(s, q, POLE_SHIFT, power) / si;
    if negative_real {
        let q = -mu.conj();
        let value = 2.0 * tail(q).re;
        if value.is_finite() {
            return value.into();
        }
        // Factor out the nearest pole before taking the real component.
        let r = q.norm();
        let sum = hurwitz(s, q, POLE_SHIFT, |w| (w / r).powf(s)) / si;
        return C64::from(2.0 * sum.re).mul_exp(s.mul_add(r.ln(), lg.unwrap_or_else(log_gamma)));
    }
    let lead = power(-mu) / -mu;
    if !lead.is_finite() {
        return scaled_pole(-mu, s - 1.0, lg.unwrap_or_else(log_gamma));
    }
    let period = c64(0.0, TAU);
    lead + tail(period - mu) + tail(period - mu.conj()).conj()
}

/// Continue from the reciprocal argument with the Hurwitz zeta correction.
fn inversion(s: f64, z: C64, q: C64) -> C64 {
    let back = c64(cospi(s), sinpi(s)) * cpolylog(s, 1.0 / z);
    if s < 0.0 && s.fract() == 0.0 {
        return -back;
    }
    inversion_correction(s, q, z.is_real() && z.re < 0.0) - back
}

fn inversion_correction(s: f64, q: C64, real: bool) -> C64 {
    // Measured: Euler-Maclaurin starts losing accuracy at small log magnitudes near this order.
    const HERMITE_MIN_ORDER: f64 = 1.75;
    // Measured: Euler-Maclaurin is faster for moderate orders from this log magnitude.
    const EM_MIN_LOG_RE: f64 = 32.0;
    // Measured: Euler-Maclaurin degrades at higher orders even at large log magnitudes.
    const EM_MAX_ORDER: f64 = 32.0;
    // The degree of correction 18 exceeds every positive order on this path.
    const EM_DEGREE: u32 = 2 * 18;
    // Each correction has coefficient 2*ζ(2*k) < 4.
    const EM_COEFFICIENT_BOUND: f64 = 4.0;
    // Measured: doubling the cap can nearly double the work at extreme negative orders.
    const EM_MAX_SHIFT: f64 = 256.0;

    if s >= HERMITE_MIN_ORDER && (q.re < EM_MIN_LOG_RE || s > EM_MAX_ORDER) {
        hermite(s, q, real)
    } else {
        let root = 1.0 / f64::from(EM_DEGREE);
        let margin = (EM_COEFFICIENT_BOUND / f64::EPSILON).powf(root);
        // Skip the coefficient when the arithmetic mean bound needs no shift.
        let shift = if q.re >= margin * (0.5 * f64::from(EM_DEGREE + 1) - s.min(0.0)) {
            0
        } else {
            // Bound the 18th Euler-Maclaurin correction.
            let coefficient: f64 = (0..EM_DEGREE).map(|k| (s - f64::from(k)).abs()).product();
            let radius = (EM_COEFFICIENT_BOUND * coefficient / f64::EPSILON).powf(root);
            let height = ((radius - q.re).max(0.0) * (radius + q.re)).sqrt();
            ((height - q.im) / TAU).ceil().clamp(0.0, EM_MAX_SHIFT) as u32
        };
        if s >= MIN_DIRECT_ORDER {
            let g = rgamma(s + 1.0);
            hurwitz(s, q, shift, |z| g * z.powf(s))
        } else {
            let (lg, sign) = lgam_sgn(s + 1.0);
            hurwitz(s, q, shift, |z| f64::from(sign) * scaled_power(z, s, -lg))
        }
    }
}

/// Multiply a complex power by a real exponential without intermediate overflow.
fn scaled_power(z: C64, s: f64, scale: f64) -> C64 {
    let w = z.ln();
    C64::cis(s * w.im).mul_exp(s.mul_add(w.re, scale))
}

fn scaled_pole(z: C64, s: f64, scale: f64) -> C64 {
    if s.fract() != 0.0 {
        return scaled_power(z, s, scale);
    }
    // Measure the phase from the nearest axis to preserve small components.
    let (w, turn) = if z.re.abs() >= z.im.abs() {
        if z.re < 0.0 { (-z, 2.0) } else { (z, 0.0) }
    } else if z.im < 0.0 {
        (c64(-z.im, z.re), -1.0)
    } else {
        (c64(z.im, -z.re), 1.0)
    };
    let p = scaled_power(w, s, scale);
    match (turn * (s % 4.0)).rem_euclid(4.0) {
        0.0 => p,
        1.0 => c64(-p.im, p.re),
        2.0 => -p,
        _ => c64(p.im, -p.re),
    }
}

/// Evaluate the inversion correction with Hermite's integral.
fn hermite(s: f64, q: C64, real: bool) -> C64 {
    // First power of two above quadpack's roundoff floor of 50*EPSILON.
    const REL_TOL: f64 = 64.0 * f64::EPSILON;
    // Leave over 100 natural-log units of headroom below MAXLOG for quadrature intermediates.
    const HERMITE_LOG_TARGET: f64 = 600.0;

    // Keep the quadrature samples finite beyond the finite fugacity range.
    let scale = if real && q.re > MAXLOG {
        q.re - HERMITE_LOG_TARGET
    } else {
        0.0
    };
    let lg = gammaln(s) + scale;
    let power = |z: C64, t: f64| scaled_power(z, s - 1.0, -lg - t);
    let f = |t: f64| (power(q + t, t) - power(q - t, t)) / -(-t).exp_m1();
    // Split at the branch point and bound the gamma tail by Chernoff's inequality.
    let l = -LN_EPSILON;
    let end = q.re + s + 2.0 * ((s * l).sqrt() + l);
    // Measured: twice REL_TOL times the envelope avoids excess subdivision under cancellation.
    let epsabs = 2.0 * REL_TOL * (s + 1.0).sqrt() * f((s - q.re).max(1.0)).norm();
    let integrate = |f: &dyn Fn(f64) -> f64| {
        quad(f, 0.0, q.re, epsabs, REL_TOL).0 + quad(f, q.re, end, epsabs, REL_TOL).0
    };
    let im = if real { 0.0 } else { integrate(&|t| f(t).im) };
    let value = power(q, 0.0) * (c64(0.0, PI) - q / s) + c64(integrate(&|t| f(t).re), im);
    if scale == 0.0 {
        value
    } else {
        value.mul_exp(scale)
    }
}
