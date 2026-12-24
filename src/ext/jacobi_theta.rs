use core::f64::consts::{FRAC_1_SQRT_2, PI};

use num_complex::Complex;

use crate::consts::SQRT_EPSILON;
use crate::ext::ln_dd;
use crate::utils::{Integer, mul_exp, neg_if_odd, neg_one_pow};
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::consts::{MACHEP, MAXLOG, MINLOG};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64};
use crate::xsf::{ReducedPhase, reduce_radians_dd};
use crate::{cospi, sinpi};

mod real;

const PI_DD: Dd = Dd::FRAC_PI_2.mul_pwr2(2.0);

/// Argument type for [`jacobi_theta`].
pub trait JacobiThetaArg: crate::sealed::Sealed {
    /// Evaluate the Jacobi theta function with index `j` and nome `q`.
    fn jacobi_theta(self, j: i32, q: Self) -> Self;

    /// Evaluate the logarithm of the Jacobi theta function with index `j` and nome `q`.
    fn jacobi_theta_ln(self, j: i32, q: Self) -> Self;
}

/// Jacobi theta function $\theta_j(z,q)$ with nome $q$
///
/// # Definition
///
/// $$
/// \begin{aligned}
/// \theta_1(z,q) &= 2\sum_{n=0}^\infty (-1)^n q^{(n+1/2)^2} \sin((2n+1)z), &
/// \theta_2(z,q) &= 2\sum_{n=0}^\infty q^{(n+1/2)^2} \cos((2n+1)z), \\\\
/// \theta_3(z,q) &= 1 + 2\sum_{n=1}^\infty q^{n^2} \cos(2nz), &
/// \theta_4(z,q) &= 1 + 2\sum_{n=1}^\infty (-1)^n q^{n^2} \cos(2nz),
/// \end{aligned}
/// $$
///
/// where $|q| < 1$, and $q^{(n+1/2)^2} = q^{1/4} q^{n(n+1)}$ with the principal root $q^{1/4}$,
/// which is $|q|^{1/4}e^{i\pi/4}$ for $q<0$ [^DLMF].
///
/// - Returns `NaN` for $\theta_1$ and $\theta_2$ in the `f64` overload with $q<0$, except
///   $\theta_1(0,q)=0$.
/// - Returns `NaN` if `z` is not finite or $|q|\ge 1$.
///
/// # Arguments
///
/// - `J` selects $\theta_1$, $\theta_2$, $\theta_3$, or $\theta_4$.
///   Other values fail to compile.
/// - `z` is the argument in radians.
/// - `q` is the nome $e^{i\pi\tau}$, with $|q|<1$.
///
/// # Types
///
/// Both arguments `z` and `q` and the result have the same type, [`f64`] or [`Complex<f64>`].
///
/// # See also
/// - [`jacobi_theta_ln`]: logarithm of $\theta_j(z,q)$
/// - [`ellipj`](crate::ellipj): Jacobi elliptic functions
/// - [`ellipk`](crate::ellipk): complete elliptic integral of the first kind $K(m)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/20.2.E1>,
///   <https://dlmf.nist.gov/20.2.E2>, <https://dlmf.nist.gov/20.2.E3> and
///   <https://dlmf.nist.gov/20.2.E4>.
#[must_use]
#[inline]
pub fn jacobi_theta<const J: u8, T: JacobiThetaArg>(z: T, q: T) -> T {
    const { assert!(1 <= J && J <= 4, "Jacobi theta index must be in 1..=4") };
    z.jacobi_theta(J.into(), q)
}

/// Logarithm of the Jacobi theta function $\theta_j(z,q)$ with nome $q$
///
/// # Definition
///
/// $$
/// \ln\theta_j(z,q) = \ln\abs{\theta_j(z,q)} + i\arg\theta_j(z,q),
/// $$
///
/// where $\theta_j$ is the [Jacobi theta function](jacobi_theta) selected by `J`, and
/// $-\pi<\arg\theta_j\le\pi$.
///
/// - The [`f64`] overload returns $\ln\abs{\theta_j(z,q)}$.
/// - At the zeros of $\theta_j$ the result is $-\infty$.
/// - Returns `NaN` if `z` is not finite or $|q|\ge 1$, and for $\theta_1$ and $\theta_2$ in the
///   `f64` overload with $q<0$, except $\theta_1(0,q)$.
///
/// # See also
/// - [`jacobi_theta`]: Jacobi theta function $\theta_j(z,q)$
#[must_use]
#[inline]
pub fn jacobi_theta_ln<const J: u8, T: JacobiThetaArg>(z: T, q: T) -> T {
    const { assert!(1 <= J && J <= 4, "Jacobi theta index must be in 1..=4") };
    z.jacobi_theta_ln(J.into(), q)
}

impl JacobiThetaArg for f64 {
    fn jacobi_theta(self, j: i32, q: f64) -> f64 {
        let (m, e) = theta_real(j, self, q);
        mul_exp(m, e)
    }

    fn jacobi_theta_ln(self, j: i32, q: f64) -> f64 {
        let (m, e) = theta_real(j, self, q);
        m.abs().ln() + e
    }
}

impl JacobiThetaArg for Complex<f64> {
    fn jacobi_theta(self, j: i32, q: Self) -> Self {
        theta_complex(j, self.into(), q.into(), false).into()
    }

    fn jacobi_theta_ln(self, j: i32, q: Self) -> Self {
        theta_complex(j, self.into(), q.into(), true).into()
    }
}

// The f64 overload as (m, e) with θ_j(z, q) = m * exp(e).
fn theta_real(j: i32, z: f64, q: f64) -> (f64, f64) {
    if !z.is_finite() || !(q.abs() < 1.0) || (q < 0.0 && (j == 2 || (j == 1 && z != 0.0))) {
        (f64::NAN, 0.0)
    } else {
        real::theta(j, z, q)
    }
}

// m * exp(e), or its principal logarithm if `ln`.
fn exp_scaled(m: C64, e: f64, ln: bool) -> C64 {
    // Keep an exact zero component when the other component overflows.
    let scale = |v| if v == 0.0 { v } else { mul_exp(v, e) };
    if ln {
        // Adding 0 turns -0 into +0, so the negative real axis has argument +π.
        c64(m.re, m.im + 0.0).ln() + e
    } else {
        c64(scale(m.re), scale(m.im))
    }
}

// An odd shift of tau exchanges theta_3 and theta_4.
fn shift_nome(j: i32, odd: bool) -> i32 {
    if odd && j >= 3 { 7 - j } else { j }
}

// θ_j(x + k*π/2) as a signed theta function of x.
fn real_shift(j: i32, k: i32) -> (i32, f64) {
    if j >= 3 {
        return (shift_nome(j, !k.is_even()), 1.0);
    }
    let quadrant = j - 1 + k;
    (1 + quadrant % 2, neg_one_pow(quadrant / 2))
}

// θ_j(z, q), or its principal logarithm if `ln`.
fn theta_complex(j: i32, z: C64, q: C64, ln: bool) -> C64 {
    let q_max = q.linf_norm();
    if !z.is_finite() || !q.is_finite() || q_max >= 1.0 {
        return C64::NAN;
    }
    if q == C64::ZERO || (z.is_real() && q.is_real()) {
        let (m, e) = real::theta(j, z.re, q.re);
        return if q.re < 0.0 && j <= 2 {
            if ln {
                exp_scaled(FRAC_1_SQRT_2 * c64(m, m), e, true)
            } else {
                let v = FRAC_1_SQRT_2 * mul_exp(m, e);
                c64(v, v)
            }
        } else {
            exp_scaled(m.into(), e, ln)
        };
    }

    // Scale before squaring, including subnormal nomes.
    let (_, e) = frexp_f64(q_max);
    let re = Dd::new(q.re).ldexp(-e);
    let im = Dd::new(q.im).ldexp(-e);
    let log_r = ln_dd(re * re + im * im).mul_pwr2(0.5) + Dd::LN_2 * f64::from(e);
    if log_r >= 0.0 {
        return C64::NAN;
    }
    if j == 1 && z == C64::ZERO {
        return exp_scaled(C64::ZERO, 0.0, ln);
    }
    let b = -log_r / PI_DD;
    let (x, k) = reduce_radians_dd(z.re);
    let (j, sign) = real_shift(j, k);
    if q.re == 0.0 && j >= 3 && (x == 0.0 || z.is_real() || q_max < SQRT_EPSILON) {
        // theta_3(z, i*r) = theta_3(2*z, r^4) + i*sign(r)*theta_2(2*z, r^4).
        let t = -log_r.hi;
        let odd_sign = neg_if_odd(j - 3, q.im.signum());
        let y = 2.0 * z.im;
        if (ln && y.is_finite()) || z.im.abs() <= (t * (MAXLOG + t)).sqrt() {
            let at = |i| modular_theta(i, x.mul_pwr2(2.0), y.into(), Dd::ZERO, 4.0 * b, Dd::ZERO);
            let (even, e_even) = at(3);
            let (odd, e_odd) = at(2);
            // Factor out the larger exponential for the logarithm.
            let e = if ln { e_even.max(e_odd) } else { 0.0 };
            let even = exp_scaled(even, e_even - e, false);
            let odd = exp_scaled(odd, e_odd - e, false);
            let sum = even + odd_sign * c64(-odd.im, odd.re);
            // Keep (|even| + |odd|) / |sum| <= 4 in the max norm.
            if !sum.is_nan() && sum.linf_norm() >= 0.5 * even.linf_norm().max(odd.linf_norm()) {
                return exp_scaled(sum, e, ln);
            }
        } else if x == 0.0 && !ln {
            // At x = 0 the nearest term in each sum is at least exp(y^2/t - t).
            return c64(f64::INFINITY, odd_sign * f64::INFINITY);
        }
    }
    // Measure the angle of -q in the left half-plane.
    let (angle, phase) = if q.re < 0.0 {
        let phase = if j >= 3 {
            0.0
        } else if q.im < 0.0 {
            -0.25
        } else {
            0.25
        };
        ((-im).atan2(-re), phase)
    } else {
        (im.atan2(re), 0.0)
    };
    let j = shift_nome(j, q.re < 0.0);
    let (m, e) = modular_theta(j, x, z.im.into(), angle / PI_DD, b, phase.into());
    exp_scaled(sign * m, e, ln)
}

// Work in units of pi for tau and the accumulated phase; x and y are radians. Returns (m, e) with
// θ_j = m * exp(e).
fn modular_theta(
    mut j: i32,
    mut x: Dd,
    mut y: Dd,
    mut a: Dd,
    mut b: Dd,
    mut phase: Dd,
) -> (C64, f64) {
    let mut growth = Dd::ZERO;
    let mut factor = 1.0;
    let t = b * PI_DD;
    // Reduce large heights before squaring the period count.
    if y.hi.abs() > PI && y.hi.abs() * SQRT_EPSILON > t.hi {
        let (u, v, angle) = reduce_height(j, x, y, a, t);
        growth = Dd::new((((y.hi - v.hi) / t.hi) * (y.hi + v.hi)).min(f64::MAX));
        phase = phase + angle;
        (x, y) = (u, v);
    }
    loop {
        let k = (a + 0.5).floor();
        a = a - k;
        if j <= 2 {
            phase = phase + 0.25 * f64::from(k.integer_mod(8));
        } else {
            j = shift_nome(j, k.integer_mod(2) != 0);
        }
        // After T, |Re tau| <= 1/2. Each inversion at least doubles Im tau.
        if b >= 0.5 {
            break;
        }
        let norm = a * a + b * b;
        let (u, v) = ((x * a + y * b) / norm, (y * a - x * b) / norm);
        // S: z -> z/τ, multiplier exp(-i*z*z'/π) / √(-i*τ).
        growth = growth + (x * v + y * u) / PI_DD;
        phase = phase - (x * u - y * v) / (PI_DD * PI_DD) + Dd::new(a.hi.atan2(b.hi)) / PI_DD * 0.5;
        factor /= norm.hi.sqrt().sqrt();
        match j {
            1 => phase = phase + 0.5,
            2 | 4 => j = 6 - j,
            _ => (),
        }
        (a, b) = (-a / norm, b / norm);
        // Remove real periods before the next inversion.
        let k = (u / PI_DD + 0.5).floor();
        (x, y) = (u - k * PI_DD, v);
        if j <= 2 {
            phase = phase + f64::from(k.integer_mod(2));
        }
    }

    // Shift by m half-periods so |Im z| ≤ π*Im(τ)/4.
    let m = (y / (Dd::FRAC_PI_2 * b) + 0.5).floor();
    if m != 0.0 {
        let u = x - m * a * Dd::FRAC_PI_2;
        let v = y - m * b * Dd::FRAC_PI_2;
        growth = growth + m * (y + v) * 0.5;
        phase = phase - m * (x + u) / PI_DD * 0.5;
        if j == 1 || j == 4 {
            phase = phase + m.mul_pwr2(0.5);
        }
        if m.integer_mod(2) != 0 {
            j = 5 - j;
        }
        (x, y) = (u, v);
    }
    let k = (x / Dd::FRAC_PI_2 + 0.5).floor();
    let (j, sign) = real_shift(j, k.integer_mod(4));
    let x = x - k * Dd::FRAC_PI_2;

    let t = b * PI_DD;
    if j <= 2 {
        growth = growth + (y.abs() - t.mul_pwr2(0.25));
        phase = phase + a.mul_pwr2(0.25);
    }
    let value = fourier::<0>(j, x.hi, y.hi, a.hi, t.hi) * cispi(phase) * (sign * factor);
    let correction = if growth.hi.abs() <= MAXLOG - MINLOG {
        growth.lo.exp()
    } else {
        1.0
    };
    (value * correction, growth.hi)
}

// Reduce y by m imaginary periods without forming m or m^2. The two products
// modulo 2 give the real displacement m*a and phase m*(m*a - 2*x/π).
#[cold]
fn reduce_height(j: i32, x: Dd, y: Dd, a: Dd, t: Dd) -> (Dd, Dd, Dd) {
    let steps = frexp_f64(y.hi).1 - frexp_f64(t.hi).1 + 2;
    let product = |coefficient: Dd| {
        let mut v = y.ldexp(-steps);
        let mut p = Dd::ZERO;
        for _ in 0..steps {
            v = v.mul_pwr2(2.0);
            let digit = (v.hi / t.hi).round();
            v = v - t * digit;
            p = p.mul_pwr2(2.0) + coefficient * digit;
            p = p - 2.0 * (0.5 * p.hi).round();
        }
        (v, p)
    };
    let (v, shift) = product(a);
    let (_, phase) = product(shift - x / Dd::FRAC_PI_2 + f64::from(j == 1 || j == 4));
    (x - shift * PI_DD, v, phase)
}

/// exp(i π x)
pub(crate) fn cispi(x: Dd) -> C64 {
    let k = (x.mul_pwr2(2.0) + 0.5).floor();
    let r = x - k.mul_pwr2(0.5);
    let (re, im) = ReducedPhase::new(k.integer_mod(4) as u64, PI * r.hi).cos_sin();
    c64(re, im)
}

/// Pair the positive and negative frequencies after scaling out the largest exponential.
///
/// `D` is the order of the derivative in x: 0 for any j, or 1 and 3 with j = 1 only, with the same
/// scaling as the value.
pub(super) fn fourier<const D: i32>(j: i32, x: f64, y: f64, a: f64, t: f64) -> C64 {
    let half = i32::from(j <= 2);
    let alternating = i32::from(j == 1 || j == 4);
    let y_abs = y.abs();
    let mut sum = if half == 1 { C64::ZERO } else { C64::ONE };
    for n in (1 - half).. {
        let k = f64::from(2 * n + half);
        let power = f64::from(n * (n + half));
        let weight = (2.0 * f64::from(n) * y_abs - t * power).exp() * k.powi(D);
        // The first harmonic may carry the entire imaginary component.
        if n > 1 && k * weight < MACHEP {
            break;
        }
        let (s, c) = (k * x).sin_cos();
        let log_ratio = -2.0 * k * y_abs;
        let even = 1.0 + log_ratio.exp();
        let odd = (-log_ratio.exp_m1()).copysign(y);
        let pair = if j == 1 && D == 0 {
            c64(s * even, c * odd)
        } else {
            c64(c * even, -s * odd)
        };
        let phase = a * power;
        let term = pair * c64(cospi(phase), sinpi(phase)) * weight;
        sum += neg_if_odd(n * alternating, term);
    }
    if D == 3 { -sum } else { sum }
}
