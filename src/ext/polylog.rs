use core::f64::consts::{PI, TAU};

use num_complex::Complex;

use super::quadpack::quad;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::{lgam_sgn, lgam1p, rgamma};
use crate::xsf::kahan_step;
use crate::xsf::log::clog1p;
use crate::{cospi, gamma, gammaln, gen_harmonic, riemann_zeta, sinpi, zetac};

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

/// Polylogarithm $\mathrm{Li}_s(z)$ of real order $s$
///
/// # Definition
///
/// For $|z| < 1$ [^DLMF],
///
/// $$ \mathrm{Li}_s(z) = \sum_{k=1}^\infty \frac{z^k}{k^s}. $$
///
/// Elsewhere the function is defined by analytic continuation. Complex arguments use the
/// principal branch, with values on the cut $[1, \infty)$ taken from the upper half-plane.
/// At $z = 1$ the result is $\zeta(s)$ for $s > 1$ and $+\infty$ otherwise. Real $z > 1$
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
/// - [`spence`](crate::spence): Dilogarithm $\mathrm{Li}_2(1-z)$
/// - [`fermi_dirac`](crate::fermi_dirac): Complete Fermi-Dirac integral $-\mathrm{Li}_{j+1}(-e^x)$
#[must_use]
#[inline]
pub fn polylog<T: PolylogArg>(s: f64, z: T) -> T {
    z.polylog(s)
}

fn cpolylog(s: f64, z: C64) -> C64 {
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
    let r = z.norm();
    let value = if s == 1.0 {
        -clog1p(-z)
    // The series gate bounds the second term for alternating sums at negative orders.
    } else if r <= 0.5
        && (s >= -1.0 || r <= 2.0_f64.powf(s - 1.0) || s >= -32.0 && z.is_real() && z.re > 0.0)
    {
        power_series(s, z)
    } else {
        let mu = z.ln();
        // Switch to inversion before the logarithmic expansion approaches its convergence limit.
        if mu.re > 4.0 {
            inversion(s, z, mu)
        } else if s < -1.0 {
            pole_sum(s, mu, z)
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
        let step = z.mul_exp(-s * (1.0 / k).ln_1p());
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
        return sum;
    }
    let tolerance = f64::EPSILON * (1.0 - mu.norm() / TAU);
    let (mut err, mut p) = (C64::ZERO, C64::ONE);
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
    let regular = STIELTJES.iter().rfold(0.0_f64, |p, &a| p.mul_add(d, a));
    regular - expm1 / d
}

/// Coefficients of the regular part of zeta at 1 from <https://dlmf.nist.gov/25.2.E4>.
const STIELTJES: [f64; 12] = [
    0.5772156649015329,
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
fn pole_sum(s: f64, mu: C64, z: C64) -> C64 {
    let g = -s * gamma(-s);
    let lg = gammaln(-s) + (-s).ln();
    let power = |z: C64| match s {
        ..-32.0 => scaled_power(z, s, lg),
        _ => g * z.powf(s),
    };
    let tail = |q| hurwitz(s, q, 10, power) / c64(0.0, s * TAU);
    if z.is_real() && z.re < 0.0 {
        return (2.0 * tail(-mu.conj()).re).into();
    }
    let lead = power(-mu) / -mu;
    if !lead.is_finite() {
        return scaled_power(-mu, s - 1.0, lg);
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
    let value = if s >= 1.75 && (q.re < 32.0 || s > 32.0) {
        hermite(s, q, z.is_real() && z.re < 0.0)
    } else {
        // A shift makes the Euler-Maclaurin tail small before its terms start increasing.
        let shift = match q.re {
            ..90.0 if s < 0.0 => 10,
            ..32.0 if s < 2.0 => 6,
            _ => 0,
        };
        if s >= -32.0 {
            let g = rgamma(s + 1.0);
            hurwitz(s, q, shift, |z| g * z.powf(s))
        } else {
            let (lg, sign) = lgam_sgn(s + 1.0);
            hurwitz(s, q, shift, |z| f64::from(sign) * scaled_power(z, s, -lg))
        }
    };
    value - back
}

/// Multiply a complex power by a real exponential without intermediate overflow.
fn scaled_power(z: C64, s: f64, scale: f64) -> C64 {
    let w = z.ln();
    C64::cis(s * w.im).mul_exp(s.mul_add(w.re, scale))
}

/// Evaluate the inversion correction with Hermite's integral.
fn hermite(s: f64, q: C64, real: bool) -> C64 {
    let lg = gammaln(s);
    let power = |z: C64, t: f64| scaled_power(z, s - 1.0, -lg - t);
    let f = |t: f64| (power(q + t, t) - power(q - t, t)) / -(-t).exp_m1();
    // Split at the branch point and bound the gamma tail by Chernoff's inequality.
    let l = -f64::EPSILON.ln();
    let end = q.re + s + 2.0 * ((s * l).sqrt() + l);
    // Scale the absolute tolerance by the envelope when a component cancels.
    let epsabs = 128.0 * f64::EPSILON * (s + 1.0).sqrt() * f((s - q.re).max(1.0)).norm();
    let integrate = |f: &dyn Fn(f64) -> f64| {
        quad(f, 0.0, q.re, epsabs, 64.0 * f64::EPSILON).0
            + quad(f, q.re, end, epsabs, 64.0 * f64::EPSILON).0
    };
    let im = if real { 0.0 } else { integrate(&|t| f(t).im) };
    power(q, 0.0) * (c64(0.0, PI) - q / s) + c64(integrate(&|t| f(t).re), im)
}
