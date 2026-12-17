use std::f64::consts::LN_2;
use std::ops::{Mul, Sub};

use crate::ext::{DD_ROUNDING, ln_abs_gamma_ratio_dd, ln_dd};
use crate::xsf::cephes::ZETA_A;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, FRAC_PI_2_DD, LN_PI_DD, LOG2, dd, two_sum};
use crate::xsf::{ZETA_BORWEIN_COEFF, kahan_step, reflection_cos_sin};
use crate::{comb, dirichlet_eta, scaled_expn, zeta};

// At higher degrees the forward differences can exhaust double-double precision.
const FRACTIONAL_LIMIT: f64 = 10.0;
const INTEGER_LIMIT: usize = 12;
const REL_TOL: f64 = 1e-13;

/// Lerch transcendent $\Phi(z,s,a)$ for real arguments
///
/// # Definition
///
/// For $|z| < 1$ [^DLMF],
///
/// $$ \Phi(z,s,a) = \sum_{n=0}^\infty \frac{z^n}{(n+a)^s} $$
///
/// for $a > 0$, and at $z = 1$ for $s > 1$. At $z = -1$ it is continued analytically.
/// Other arguments, and those where it cannot be computed accurately, return NaN.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/25.14.E1>.
///
/// # See also
/// - [`zeta`]: Hurwitz zeta function $\Phi(1,s,a)$
/// - [`polylog`](crate::polylog): Polylogarithm $z\Phi(z,s,1)$
/// - [`dirichlet_eta`]: Dirichlet eta function $\Phi(-1,s,1)$
#[must_use]
pub fn lerch_phi(z: f64, s: f64, a: f64) -> f64 {
    // The geometric factor loses at least one bit per term inside this radius.
    const DIRECT_RADIUS: f64 = 0.5;

    if !((-1.0..=1.0).contains(&z) && s.is_finite() && a > 0.0 && a.is_finite()) {
        return f64::NAN;
    }
    let p = -s;
    let leading = a.powf(p);
    match z {
        0.0 => return leading,
        _ if s > 0.0 && leading < f64::MIN_POSITIVE => return f64::NAN,
        1.0 => return if s > 1.0 { zeta(s, a) } else { f64::NAN },
        -1.0 if a == 1.0 => return dirichlet_eta(s),
        _ => {},
    }

    let t = -z.abs().ln();
    if s.abs() / a <= f64::EPSILON * (1.0 - z) {
        // The variation across the geometric sum is below one ulp.
        let half = a.powf(0.5 * p);
        return half * (half / (1.0 - z));
    }
    let first = p * a.recip().ln_1p();
    let growing = z < 0.0 && first > t;
    if growing {
        if p <= INTEGER_LIMIT as f64 && p == p.trunc() {
            return integer_order(z, p as usize, a).hi;
        }
        if p < FRACTIONAL_LIMIT {
            return alternating(z, p, a);
        }
        // The scaled sum allows one growing term before a wide peak.
        if t <= p.sqrt() {
            return if p * (a + 1.0).recip().ln_1p() <= t {
                borwein(z, t, p, a)
            } else {
                poisson(z, p, a)
            };
        }
    } else if z < 0.0 && (-z > DIRECT_RADIUS || first > t - LN_2 || leading.is_infinite()) {
        return borwein(z, t, p, a);
    }

    let mut sum = 0.0;
    let mut error = 0.0;
    let mut abs_sum = 0.0;
    let mut weight = 1.0;
    for index in 0.. {
        let n = f64::from(index);
        let (x, lo) = two_sum(a, n);
        // Here |s|/x <= 1/2 and every derivative index j satisfies j/x <= 1.
        if z > DIRECT_RADIUS && x >= 2.0 * s.abs().max(ZETA_A.len() as f64) {
            return sum + em_tail(t, s, x, weight);
        }
        let mut term = weight * x.powf(p);
        if p > 0.0
            && (!term.is_finite() || weight.abs() < f64::MIN_POSITIVE || growing && lo != 0.0)
        {
            let log = ln_dd(z.abs()) * n + ln_dd(dd(x, lo)) * p;
            term = (log.hi.exp() * log.lo.exp()).copysign(weight);
        }
        abs_sum += term.abs();
        kahan_step(&mut sum, &mut error, term);
        if !sum.is_finite() {
            return if z < 0.0 { f64::NAN } else { sum };
        }
        // For negative orders the successive ratios decrease towards |z|.
        let ratio = if s > 0.0 {
            z.abs()
        } else {
            (p * x.recip().ln_1p() - t).exp()
        };
        if ratio < 1.0 && term.abs() <= f64::EPSILON * (1.0 - ratio) * sum.abs() {
            // Allow for n products in the weight, powf and the final product.
            if z < 0.0 && abs_sum / sum.abs() > REL_TOL / ((n + 2.0) * f64::EPSILON) {
                let scale = abs_sum.min(f64::MAX);
                let log_scale = ln_dd(scale);
                let precise = weighted_sum(
                    std::iter::repeat_n(0.0, index as usize + 1),
                    -ln_dd(-z),
                    f64::EPSILON.powi(2),
                    |n| ln_dd(Dd::new(a) + n) * p,
                    |u| (u - log_scale).exp(),
                )
                .filter(|s| term.abs() / scale <= REL_TOL * (1.0 - ratio) * s.abs());
                return scale * precise.unwrap_or(f64::NAN);
            }
            return sum;
        }
        weight *= z;
    }
    unreachable!()
}

/// Poisson summation (DLMF 1.8.14) of DLMF 25.14.1 extended to all n + a > 0 gives the paired terms
/// 2Γ(q) exp(at) Re[exp(iπka) / (t + iπk)^q] for positive odd k, also as t tends to zero.
fn poisson(z: f64, p: f64, a: f64) -> f64 {
    // At an even p and t = 0 the sine is linear in a to relative O(a²). Keep its argument normal.
    if z == -1.0 && a.is_subnormal() && p % 2.0 == 0.0 {
        return poisson(z, p, f64::MIN_POSITIVE) * (a / f64::MIN_POSITIVE);
    }
    let t = -ln_dd(-z);
    let u = t / (2.0 * FRAC_PI_2_DD);
    let q = Dd::ONE + p;
    let log_gamma = ln_abs_gamma_ratio_dd([q], []).unwrap_or(Dd::NAN);
    let scale = (LOG2 + log_gamma + t * a - q * LN_PI_DD).exp();
    // Remove the extra terms by DLMF 25.14.4, budgeting one rounding per shift.
    let shifts = a.ceil() - 1.0;
    if !scale.is_finite() || shifts > REL_TOL / f64::EPSILON {
        return f64::NAN;
    }
    let (mut sum, mut size) = (Dd::ZERO, 0.0);
    for j in (1..=shifts as u32).rev() {
        let power = (ln_dd(a - f64::from(j)) * p).exp();
        sum = (power - sum) / -z;
        size = (power.hi + size) / -z;
    }
    let u2 = u * u;
    let floor = f64::EPSILON * scale.hi * (1.0 + u2.hi).powf(-0.5 * q.hi);
    // The phase terms after the exact 2ka product span at most p + q quarter turns.
    let rounding = DD_ROUNDING * FRAC_PI_2_DD.hi * (p + q.hi);
    for k in (1..).step_by(2).map(f64::from) {
        let weight = scale * (-0.5 * q * ln_dd(u2 + k * k)).exp();
        let phase = Dd::new(2.0 * k) * a - p + q * (u / k).atan() / FRAC_PI_2_DD;
        let term = weight * reflection_cos_sin(phase).1;
        sum = sum + term;
        size += if z == -1.0 { term.hi.abs() } else { weight.hi };
        // Bound the odd tail by half the integral of x^(-q). For integral p at t = 0,
        // |sin(kθ)| ≤ k |sin θ| also gives the integral of x^(-p) times the first term.
        let tail = scale.hi * k.powf(-p) / (2.0 * p);
        if tail <= f64::EPSILON * sum.hi.abs().max(floor) {
            let budget = REL_TOL * sum.hi.abs() - rounding * size;
            if !(budget >= 0.0) {
                return f64::NAN;
            }
            let linear = z == -1.0 && p.fract() == 0.0;
            if tail <= budget || linear && size * k.powf(1.0 - p) <= 2.0 * (p - 1.0) * budget {
                return sum.hi;
            }
        }
    }
    unreachable!()
}

/// Euler-Maclaurin tail starting with z^n (a+n)^(-s), with x = a+n and t = -log(z).
fn em_tail(t: f64, s: f64, x: f64, weight: f64) -> f64 {
    // Integral divided by the first term: x exp(tx) E_s(tx).
    let integral = scaled_expn(s, t * x) / t;
    let mut correction = 0.5;
    let (mut prev, mut d) = (1.0, t + s / x);
    for (k, coeff) in ZETA_A.iter().enumerate() {
        correction += d / coeff;
        // d_j = (-1)^j f^(j)/f, from x f' + (tx+s) f = 0.
        for j in [2 * k + 1, 2 * k + 2] {
            let j = j as f64;
            (prev, d) = (d, (t + (s + j) / x) * d - (t * j / x) * prev);
        }
    }
    let half = x.powf(-0.5 * s);
    half * (weight * half * (integral + correction))
}

/// Euler's transformation in forward differences of (a+n)^(-s).
fn alternating(z: f64, p: f64, a: f64) -> f64 {
    // Each weight loses at least one bit. Allow a second mantissa for cancellation.
    const TERMS: usize = 2 * f64::MANTISSA_DIGITS as usize;
    let denom = Dd::ONE - z;
    let r = Dd::new(z) / denom;
    let m = p.round() as usize;
    let delta = p - m as f64;
    // Near integer order, transform x^m expm1(delta log x) after removing the polynomial.
    let near_integer = delta.abs() < f64::EPSILON.sqrt().sqrt();
    let mut sum = if near_integer {
        denom * integer_order(z, m, a)
    } else {
        Dd::ZERO
    };
    let mut weight = Dd::ONE;
    let mut differences = [Dd::ZERO; TERMS];
    for n in 0..TERMS {
        let x = Dd::new(a) + n as f64;
        let log_x = ln_dd(x);
        let mut d = if near_integer {
            let u = log_x * delta;
            let power = (0..m).fold(Dd::ONE, |acc, _| acc * x);
            // Taylor series for expm1(u), with |u| ≤ ε^(1/4) * |log(x)| < 0.1.
            let (mut term, mut residual) = (u, u);
            for k in 2.. {
                term = term * u / f64::from(k);
                residual = residual + term;
                if term.hi.abs() <= f64::EPSILON.powi(2) * residual.hi.abs() {
                    break;
                }
            }
            power * residual
        } else {
            (log_x * p).exp()
        };
        for previous in &mut differences[..n] {
            (d, *previous) = (d - *previous, d);
        }
        differences[n] = d;
        let term = d * weight;
        sum = sum + term;
        weight = weight * r;
        if n as f64 > p.ceil() && term.hi.abs() <= f64::EPSILON * sum.hi.abs() {
            return (sum / denom).hi;
        }
    }
    f64::NAN
}

/// Derivatives at zero of exp(a*x)/(1-z*exp(x)), by the product rule.
fn integer_order(z: f64, m: usize, a: f64) -> Dd {
    let denom = Dd::ONE - z;
    let mut values = [Dd::ZERO; INTEGER_LIMIT + 1];
    values[0] = Dd::ONE / denom;
    let mut power = Dd::ONE;
    for k in 1..=m {
        power = power * a;
        let sum = (0..k).fold(Dd::ZERO, |sum, j| sum + values[j] * comb(k, j) as f64);
        values[k] = (power + z * sum) / denom;
    }
    values[m]
}

/// Borwein's weighted alternating sum, scaled by the initial term a^p.
fn borwein(z: f64, t: f64, p: f64, a: f64) -> f64 {
    let coeffs = ZETA_BORWEIN_COEFF.iter().copied();
    let power = |n: f64| {
        let ratio = n / a;
        let log = if ratio.is_infinite() {
            n.ln() - a.ln()
        } else {
            ratio.ln_1p()
        };
        p * log
    };
    let sum = weighted_sum(coeffs.clone(), t, f64::EPSILON, power, f64::exp).or_else(|| {
        let power = |n: f64| {
            let log = if (n / a).is_infinite() {
                ln_dd(n) - ln_dd(a)
            } else {
                ln_dd(Dd::ONE + Dd::new(n) / a)
            };
            log * p
        };
        weighted_sum(coeffs, -ln_dd(-z), f64::EPSILON.powi(2), power, Dd::exp)
    });
    let half = a.powf(0.5 * p);
    half * (half * sum.unwrap_or(f64::NAN))
}

/// Alternating sum of (1 - c_n) exp(power(n) - t n), or `None` if the rounding bound
/// exceeds the tolerance.
fn weighted_sum<T>(
    coeffs: impl DoubleEndedIterator<Item = f64> + ExactSizeIterator,
    t: T,
    eps: f64,
    power: impl Fn(f64) -> T,
    exp: impl Fn(T) -> T,
) -> Option<f64>
where
    T: Copy + From<f64> + Into<f64> + Mul<Output = T> + Sub<Output = T>,
{
    let mut sum = T::from(0.0);
    let mut error = 0.0;
    for (n, c) in coeffs.enumerate().rev() {
        let power = power(n as f64);
        let decay = t * T::from(n as f64);
        let exponent = power - decay;
        let weight = exp(exponent);
        let term = (T::from(1.0) - T::from(c)) * weight;
        sum = term - sum;
        let weight = weight.into();
        if weight != 0.0 {
            // The stored coefficient has f64 precision even on the retry.
            // The shared log(|z|) perturbs each suffix sum once.
            error += weight * (1.0 + c * (f64::EPSILON / eps - 1.0))
                + term.into()
                    * (1.0 + 2.0 * power.into().abs() + decay.into() + exponent.into().abs())
                + (1.0 + t.into()) * sum.into().abs();
        }
    }
    let sum = sum.into();
    (error / sum.abs() <= REL_TOL / eps).then_some(sum)
}
