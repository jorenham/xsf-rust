use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4, PI};

use num_complex::Complex;

use crate::ext::ln_dd;
use crate::utils::{mul_exp, neg_if_odd, neg_one_pow};
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::consts::{MAXLOG, MINLOG};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, FRAC_PI_2_DD, LOG2, frexp_f64};
use crate::{cospi, sinpi};

mod real;

const PI_DD: Dd = Dd {
    hi: PI,
    lo: 2.0 * FRAC_PI_2_DD.lo,
};

/// Argument type for [`jacobi_theta`].
pub trait JacobiThetaArg: crate::sealed::Sealed {
    /// Evaluate the Jacobi theta function with index `j` and nome `q`.
    fn jacobi_theta(self, j: i32, q: Self) -> Self;
}

/// Jacobi theta function $\theta_j(z,q)$ with nome $q$
///
/// # Arguments
///
/// - `j` selects $\theta_1$, $\theta_2$, $\theta_3$, or $\theta_4$.
/// - `z` is the argument in radians.
/// - `q` is the nome $e^{i\pi\tau}$, with $|q|<1$.
///
/// # Returns
///
/// The value defined by the Fourier series in [DLMF 20.2(i)](https://dlmf.nist.gov/20.2#i).
/// At $q=0$, the four values are $0,0,1,1$. For $q<0$, the first two functions use
/// $q^{1/4}=|q|^{1/4} e^{i\pi/4}$. The real overload returns NaN for nonreal values.
/// A nonfinite argument or a nome outside the open unit disk gives NaN.
///
/// # Types
///
/// Both arguments `z` and `q` and the result have the same type, [`f64`] or [`Complex<f64>`].
///
/// # Panics
///
/// Panics if `j` is outside `1..=4`.
///
/// # See also
///
/// - [`ellipj`](crate::ellipj) computes the Jacobi elliptic functions.
/// - [`ellipk`](crate::ellipk) computes the complete elliptic integral of the first kind.
#[must_use]
#[inline]
pub fn jacobi_theta<T: JacobiThetaArg>(j: i32, z: T, q: T) -> T {
    assert!((1..=4).contains(&j), "Jacobi theta index must be in 1..=4");
    z.jacobi_theta(j, q)
}

impl JacobiThetaArg for f64 {
    fn jacobi_theta(self, j: i32, q: f64) -> f64 {
        if !self.is_finite() || !(q.abs() < 1.0) {
            return f64::NAN;
        }
        if q < 0.0 && j <= 2 && !(j == 1 && self == 0.0) {
            return f64::NAN;
        }
        theta_real_axis(j, self, q)
    }
}

impl JacobiThetaArg for Complex<f64> {
    fn jacobi_theta(self, j: i32, q: Self) -> Self {
        theta_complex(j, self.into(), q.into()).into()
    }
}

// T: adding an odd integer to tau exchanges theta_3 and theta_4.
fn shift_nome(j: i32, odd: bool) -> i32 {
    if odd && j >= 3 { 7 - j } else { j }
}

fn theta_real_axis(j: i32, z: f64, q: f64) -> f64 {
    if q == 0.0 {
        return f64::from(j >= 3);
    }
    let (x, quadrant) = reduce_argument(z);
    let (j, sign) = real_shift(shift_nome(j, q < 0.0), quadrant);
    sign * real::theta(j, x, q.abs())
}

// theta_j(x + k*pi/2) as a signed theta function of x.
fn real_shift(j: i32, k: i32) -> (i32, f64) {
    if j >= 3 {
        return (shift_nome(j, k % 2 != 0), 1.0);
    }
    let quadrant = j - 1 + k;
    (1 + quadrant % 2, neg_one_pow(quadrant / 2))
}

fn reduce_argument(z: f64) -> (Dd, i32) {
    if z.abs() <= FRAC_PI_4 {
        return (Dd::new(z), 0);
    }
    // Beyond this range let libm reduce the full exponent of the argument.
    if z.abs() < 1.0 / f64::EPSILON.sqrt() {
        let k = (z / FRAC_PI_2_DD.hi).round();
        return (Dd::new(z) - FRAC_PI_2_DD * k, (k as i32).rem_euclid(4));
    }
    let (s, c) = z.sin_cos();
    let (s, c, k) = if s.abs() <= c.abs() {
        if c >= 0.0 { (s, c, 0) } else { (-s, -c, 2) }
    } else if s >= 0.0 {
        (-c, s, 1)
    } else {
        (c, -s, 3)
    };
    (Dd::new(s).atan2(Dd::new(c)), k)
}

fn theta_complex(j: i32, z: C64, q: C64) -> C64 {
    if !z.is_finite() || !q.is_finite() || q.linf_norm() >= 1.0 {
        return C64::NAN;
    }
    if q == C64::ZERO || (z.is_real() && q.is_real()) {
        let value = theta_real_axis(j, z.re, q.re);
        return if q.re < 0.0 && j <= 2 {
            let v = FRAC_1_SQRT_2 * value;
            c64(v, v)
        } else {
            value.into()
        };
    }

    // Scale before squaring, including subnormal nomes.
    let (_, e) = frexp_f64(q.linf_norm());
    let re = Dd::new(q.re).ldexp(-e);
    let im = Dd::new(q.im).ldexp(-e);
    let log_r = ln_dd(re * re + im * im).mul_pwr2(0.5) + LOG2 * f64::from(e);
    if log_r >= 0.0 {
        return C64::NAN;
    }
    if j == 1 && z == C64::ZERO {
        return C64::ZERO;
    }
    let b = -log_r / PI_DD;
    let (x, k) = reduce_argument(z.re);
    let (j, sign) = real_shift(j, k);
    if q.re == 0.0 && j >= 3 && (x == 0.0 || q.im.abs() < f64::EPSILON.sqrt()) {
        // Even and odd harmonics can have very different magnitudes:
        // theta_3(z,ir) = theta_3(2z,r^4) + i*sign(r)*theta_2(2z,r^4).
        let t = -4.0 * log_r.hi;
        let odd_sign = neg_if_odd(j - 3, q.im.signum());
        if z.im.abs() <= 0.5 * (t * (MAXLOG + t / 4.0)).sqrt() {
            let at = |i| modular_theta(i, x.mul_pwr2(2.0), (2.0 * z.im).into(), Dd::ZERO, 4.0 * b);
            let even = at(3);
            let odd = at(2);
            let sum = c64(even.re - odd_sign * odd.im, even.im + odd_sign * odd.re);
            if !sum.is_nan() {
                return sum;
            }
        } else if x == 0.0 {
            // At x = 0 the nearest term in each sum is at least exp((2y)^2/t - t/4).
            return c64(f64::INFINITY, odd_sign * f64::INFINITY);
        }
    }
    let angle = if q.is_real() && q.re < 0.0 {
        PI_DD
    } else {
        im.atan2(re)
    };
    sign * modular_theta(j, x, z.im.into(), angle / PI_DD, b)
}

// Work in units of pi for tau and the accumulated phase; x and y are radians.
fn modular_theta(mut j: i32, mut x: Dd, mut y: Dd, mut a: Dd, mut b: Dd) -> C64 {
    let mut phase = Dd::ZERO;
    let mut growth = Dd::ZERO;
    let mut factor = 1.0;
    let t = b * PI_DD;
    // Above this height, squaring the period count loses bits even in double-double.
    if y.hi.abs() > PI && y.hi.abs() * f64::EPSILON.sqrt() > t.hi {
        let (u, v, angle) = reduce_height(j, x, y, a, t);
        growth = Dd::new((((y.hi - v.hi) / t.hi) * (y.hi + v.hi)).min(f64::MAX));
        phase = angle;
        (x, y) = (u, v);
    }
    loop {
        let k = (a + 0.5).floor();
        a = a - k;
        if j <= 2 {
            phase = phase + 0.25 * f64::from(residue(k, 8));
        } else {
            j = shift_nome(j, residue(k, 2) != 0);
        }
        // After T, |Re tau| <= 1/2. Each inversion at least doubles Im tau.
        if b >= 0.5 {
            break;
        }
        let norm = a * a + b * b;
        let (u, v) = ((x * a + y * b) / norm, (y * a - x * b) / norm);
        // S: z -> z/tau, multiplier exp(-i*z*z'/pi) / sqrt(-i*tau).
        growth = growth + (x * v + y * u) / PI_DD;
        phase = phase - (x * u - y * v) / (PI_DD * PI_DD) + Dd::new(a.hi.atan2(b.hi)) / PI_DD * 0.5;
        factor /= norm.hi.sqrt().sqrt();
        if j == 1 {
            phase = phase + 0.5;
        } else if j == 2 || j == 4 {
            j = 6 - j;
        }
        (a, b) = (-a / norm, b / norm);
        // Remove real periods before the next inversion.
        let k = (u / PI_DD + 0.5).floor();
        (x, y) = (u - k * PI_DD, v);
        if j <= 2 {
            phase = phase + f64::from(residue(k, 2));
        }
    }

    // Shift by m half-periods so |Im z| <= pi*Im(tau)/4.
    let m = (y / (FRAC_PI_2_DD * b) + 0.5).floor();
    if m != 0.0 {
        let u = x - m * a * FRAC_PI_2_DD;
        let v = y - m * b * FRAC_PI_2_DD;
        growth = growth + m * (y + v) * 0.5;
        phase = phase - m * (x + u) / PI_DD * 0.5;
        if j == 1 || j == 4 {
            phase = phase + m.mul_pwr2(0.5);
        }
        if residue(m, 2) != 0 {
            j = 5 - j;
        }
        (x, y) = (u, v);
    }
    let k = (x / FRAC_PI_2_DD + 0.5).floor();
    let (j, sign) = real_shift(j, residue(k, 4));
    x = x - k * FRAC_PI_2_DD;

    let t = b * PI_DD;
    if j <= 2 {
        growth = growth + (y.abs() - t.mul_pwr2(0.25));
        phase = phase + a.mul_pwr2(0.25);
    }
    let value = fourier(j, x.hi, y.hi, a.hi, t.hi) * cispi(phase) * (sign * factor);
    // Keep an exact zero component when the other component overflows.
    let correction = if growth.hi.abs() <= MAXLOG - MINLOG {
        growth.lo.exp()
    } else {
        1.0
    };
    let scale = |v| {
        if v == 0.0 {
            v
        } else {
            mul_exp(v * correction, growth.hi)
        }
    };
    c64(scale(value.re), scale(value.im))
}

// Reduce y by m imaginary periods without forming m or m^2. The two products
// modulo 2 give the real displacement m*a and phase m*(m*a - 2*x/pi).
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
    let (_, phase) = product(shift - x / FRAC_PI_2_DD + f64::from(j == 1 || j == 4));
    (x - shift * PI_DD, v, phase)
}

fn residue(integer: Dd, modulus: i32) -> i32 {
    let m = f64::from(modulus);
    ((integer.hi % m) as i32 + (integer.lo % m) as i32).rem_euclid(modulus)
}

fn cispi(x: Dd) -> C64 {
    let k = (x.mul_pwr2(2.0) + 0.5).floor();
    let r = x - k.mul_pwr2(0.5);
    let (s, c) = (PI * r.hi).sin_cos();
    match residue(k, 4) {
        0 => c64(c, s),
        1 => c64(-s, c),
        2 => c64(-c, -s),
        _ => c64(s, -c),
    }
}

// Pair the positive and negative frequencies after scaling out the largest exponential.
fn fourier(j: i32, x: f64, y: f64, a: f64, t: f64) -> C64 {
    let half = i32::from(j <= 2);
    let mut sum = if half == 1 { C64::ZERO } else { C64::ONE };
    for n in (1 - half).. {
        let k = f64::from(2 * n + half);
        let power = f64::from(n * (n + half));
        let weight = (2.0 * f64::from(n) * y.abs() - t * power).exp();
        // The first harmonic may carry the entire imaginary component.
        if n > 1 && k * weight < 0.5 * f64::EPSILON {
            break;
        }
        let (s, c) = (k * x).sin_cos();
        let log_ratio = -2.0 * k * y.abs();
        let even = 1.0 + log_ratio.exp();
        let odd = (-log_ratio.exp_m1()).copysign(y);
        let pair = if j == 1 {
            c64(s * even, c * odd)
        } else {
            c64(c * even, -s * odd)
        };
        let term = pair * c64(cospi(a * power), sinpi(a * power)) * weight;
        sum += if j == 1 || j == 4 {
            neg_if_odd(n, term)
        } else {
            term
        };
    }
    sum
}
