use num_bigint::BigInt;

use super::fixed;
use super::quadpack::{REL_ROUNDOFF_FLOOR, quad};
use super::{
    HYP2F1_RECUR_MAXITER, HYP2F1_RECUR_TOL, Scaled, hyp2f1_poly_dd, hyp2f1_recur, ln_dd, ln_gamma,
};
use crate::utils::{EPSILON_SQ, SQRT_EPSILON, is_neg_int, is_nonpos_int, mul_exp};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::hyp2f1::HYP2F1_MAXITER;
use crate::{hyp2f1, log_expit};

// Allow one Gauss series budget for growth and one for geometric decay.
// r^n <= exp(-n(1-r)) <= 2^-53 when 1/(1-r) <= TAIL_FACTOR.
const TAIL_FACTOR: f64 =
    HYP2F1_MAXITER as f64 / (f64::MANTISSA_DIGITS as f64 * std::f64::consts::LN_2);

/// First Appell hypergeometric function $F_1(a;b_1,b_2;c;x,y)$
///
/// # Definition
///
/// For $\max(\abs x,\abs y) < 1$ [^DLMF],
///
/// $$
/// F_1(a;b_1,b_2;c;x,y) = \sum\_{m,n=0}^\infty
///   \frac{\rpow a {m+n} \rpow {b_1} m \rpow {b_2} n}{\rpow c {m+n}}
///   \frac{x^m y^n}{m! n!} ,
/// $$
///
/// where $\rpow a n$ is the rising factorial ([`pow_rising`](crate::pow_rising)).
///
/// - Returns the real principal value for finite arguments with $x < 1$ and $y < 1$,
///   by analytic continuation outside the domain of convergence.
/// - Returns NaN for nonpositive integer $c$, nonfinite inputs, or $x \ge 1$ or $y \ge 1$,
///   where the principal value can be complex or undefined. Numerical failure also returns NaN.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/16.13.E1>.
///
/// # See also
/// - [`hyp2f1`]: Gauss' hypergeometric function
#[must_use]
pub fn appell_f1(a: f64, b1: f64, b2: f64, c: f64, x: f64, y: f64) -> f64 {
    if ![a, b1, b2, c, x, y].into_iter().all(f64::is_finite)
        || is_nonpos_int(c)
        || x >= 1.0
        || y >= 1.0
    {
        return f64::NAN;
    }
    if x == 0.0 || b1 == 0.0 {
        return hyp2f1(a, b2, c, y);
    }
    if y == 0.0 || b2 == 0.0 {
        return hyp2f1(a, b1, c, x);
    }
    let total = Dd::new(b1) + b2;
    if x == y && total.is_finite() {
        if total.lo == 0.0 {
            return hyp2f1(a, total.hi, c, x);
        }
        if let Some((value, _)) = hyp2f1_recur(a, total, c, x).and_then(checked) {
            return value;
        }
    }
    let cd = Dd::new(c);
    let d = cd - a;
    let terminates = d <= 0.0 && d.is_integer();
    // DLMF 16.16.1. Keep the argument nonpositive, away from the cut.
    if total == c {
        let (x, y, b) = if x < y { (x, y, b1) } else { (y, x, b2) };
        let z = (Dd::new(x) - y) / (Dd::ONE - y);
        // A rounded argument can move a polynomial zero. Keep both words of z
        // and the scale, also for the Euler transform with uppers c-a and c-b.
        let direct = terminating(Dd::new(a), b);
        let euler = terminating(d, c - b);
        let poly = if let Some((n, q)) = direct {
            polynomial(n, q, cd, z, (x, y))
        } else if let Some((n, q)) = euler {
            polynomial(n, q, cd, z, (x, y)).map(|p| p.mul_exp((d - b) * ln_dd(Dd::ONE - z)))
        } else {
            None
        };
        let scaled = |p: Scaled| checked(p.mul_exp(-a * ln_dd(Dd::ONE - y)));
        if let Some((value, _)) = poly.and_then(scaled) {
            return value;
        }
        let params = direct.or(euler);
        // Guard rejected polynomials within the helper's degree cap.
        let quotient_is_exact = || {
            let (num, den) = quotient(x, y);
            let (v, _, shift) = fixed::pair(z.hi, 0.0);
            num << shift == v * den
        };
        // Positive b1,b2 give a positive beta integral.
        if z.is_finite()
            && ((b1 > 0.0 && b2 > 0.0)
                || (z.lo == 0.0
                    && params.is_none_or(|(n, _)| n > HYP2F1_RECUR_MAXITER && quotient_is_exact())))
        {
            let value = hyp2f1(a, b, c, z.hi);
            if value.is_normal() {
                return mul_exp(value, -a * (-y).ln_1p());
            }
        }
        if params.is_none()
            && let Some((value, _)) = hyp2f1_recur(a, b, c, z.hi).and_then(scaled)
        {
            return value;
        }
    }

    let b = [b1, b2].map(Dd::new);
    let gauss = |b, x, h, y| series(Dd::new(a), [Dd::new(b)], cd, [Dd::new(x)], Some((h, y)));
    // Sum a terminating b_i polynomial explicitly if it ends before the diagonal
    // series. Large arguments amplify roundoff past its last coefficient.
    let degree = if terminates { -d.hi } else { -a };
    if terminates || is_neg_int(a) {
        for (outer, u, inner, v) in [(b1, x, b2, y), (b2, y, b1, x)] {
            if is_neg_int(outer) && -outer < degree {
                let s = gauss(outer, u, inner, v);
                if !s.is_nan() {
                    return s;
                }
            }
        }
    }
    let euler = a > 0.0 && a < c;
    // For 0 < a < c the weights decrease. Bound the absolute binomial series by e.
    if is_nonpos_int(a)
        || (euler && x.abs().max(y.abs()) <= 0.5 && (b1 * x).abs() + (b2 * y).abs() <= 0.5)
    {
        return series(Dd::new(a), b, cd, [x, y].map(Dd::new), None);
    }
    if !euler {
        // DLMF 16.16.8. Use the smaller upper parameter to damp the coefficients,
        // or the terminating series if c - a is a nonpositive integer.
        let (p, u, scale) = if d < a || terminates {
            let scale = -b1 * (-x).ln_1p() - b2 * (-y).ln_1p();
            if terminates {
                let z = [x, y].map(|v| v / (Dd::new(v) - 1.0));
                return mul_exp(series(d, b, cd, z, None), scale);
            }
            (d, [x, y].map(|v| 1.0 / (Dd::ONE - v)), scale)
        } else {
            (Dd::new(a), [x, y].map(|v| Dd::ONE - v), 0.0)
        };
        // Rescale the odds t/(1-t) by 1/m in the Euler integral. This gives
        // three binomial factors with arguments 1-u_i/m, u_i = 1,1-x,1-y.
        // The midpoint minimizes the largest modulus.
        let lo = u[0].hi.min(u[1].hi).min(1.0);
        let hi = u[0].hi.max(u[1].hi).max(1.0);
        let m = 0.5 * (hi + lo);
        if m <= TAIL_FACTOR * lo {
            let z = [Dd::ONE, u[0], u[1]].map(|v| 1.0 - v / m);
            let b = [cd - b1 - b2, b[0], b[1]];
            let s = series(p, b, cd, z, None);
            if !s.is_nan() {
                return mul_exp(s, scale - p.hi * m.ln());
            }
        }
        // A small outer argument can still give a fast series of Gauss functions.
        let (x, y, b1, b2) = if x.abs() <= y.abs() {
            (x, y, b1, b2)
        } else {
            (y, x, b2, b1)
        };
        if x.abs() <= 0.5 {
            let s = gauss(b1, x, b2, y);
            if !s.is_nan() {
                return s;
            }
        }
    }
    integral(a, b1, b2, c, d, x, y).unwrap_or(f64::NAN)
}

fn checked(s: Scaled) -> Option<(f64, f64)> {
    let (value, err) = s.to_f64();
    (err <= HYP2F1_RECUR_TOL).then_some((value, err))
}

// A zero low word of (x-y)/(1-y) can result from underflow.
fn quotient(x: f64, y: f64) -> (BigInt, BigInt) {
    let (x, y, shift) = fixed::pair(x, y);
    (x - &y, (BigInt::from(1) << shift) - y)
}

fn terminating(a: Dd, b: f64) -> Option<(f64, Dd)> {
    let a_terminates = a < 0.0 && a.is_integer();
    let b_terminates = is_neg_int(b);
    if b_terminates && (!a_terminates || a <= b) {
        Some((-b, a))
    } else {
        a_terminates.then_some((-a.hi, Dd::new(b)))
    }
}

// Near a zero, retry F(-n,b;c;z) at the exact quotient by Horner's rule
// with denominators cleared. Rounding a small factor to zero can lose
// a large contribution to the outer sum.
fn polynomial(n: f64, b: Dd, c: Dd, z: Dd, (x, y): (f64, f64)) -> Option<Scaled> {
    let p = hyp2f1_poly_dd(-n, b, c, z);
    if p.is_some_and(|s| s.err <= HYP2F1_RECUR_TOL)
        || !z.is_finite()
        || z.lo != 0.0
        || n > HYP2F1_MAXITER as f64
    {
        return p;
    }
    let (bh, bl, bs) = fixed::pair(b.hi, b.lo);
    let (ch, cl, cs) = fixed::pair(c.hi, c.lo);
    let (num, divisor) = quotient(x, y);
    let (b, c, n) = (bh + bl, ch + cl, n as i32);
    let mut den = BigInt::from(1);
    let mut sum = den.clone();
    for k in (0..n).rev() {
        den *= ((&c + (BigInt::from(k) << cs)) * (k + 1) * &divisor) << bs;
        sum = &den + ((sum * (&b + (BigInt::from(k) << bs)) * &num * (k - n)) << cs);
    }
    if sum == BigInt::ZERO {
        return Some(Scaled::ZERO);
    }
    // Two rounded mantissas and one division.
    let (s, d) = (sum.bits() as i32, den.bits() as i32);
    Scaled::new(fixed::to_f64(&sum, s)? / fixed::to_f64(&den, d)?, s - d, 2.0 * f64::EPSILON)
}

// Sum by total degree. Logarithmically differentiating P(t) = product (1-z_i t)^(-b_i)
// gives n [t^n]P = sum_i [t^n] b_i z_i t P/(1-z_i t). Scale each summand h_i
// by (a)_n/(c)_n. Only the single-variable expansion has an extra Gauss factor.
fn series<const N: usize>(a: Dd, b: [Dd; N], c: Dd, z: [Dd; N], gauss: Option<(f64, f64)>) -> f64 {
    let factor = |n: f64| {
        let Some((b, y)) = gauss else {
            return (1.0, EPSILON_SQ);
        };
        let (a, c) = (a + n, c + n);
        if n > 0.0
            && let Some((degree, q)) = terminating(a, b)
            && let Some(p) = polynomial(degree, q, c, Dd::new(y), (y, 0.0))
        {
            // Weight the polynomial's absolute error in the outer sum.
            p.to_f64()
        } else if a.lo == 0.0 && c.lo == 0.0 {
            (hyp2f1(a.hi, b, c.hi, y), f64::EPSILON)
        } else {
            hyp2f1_recur(a, b, c, y)
                .and_then(checked)
                .unwrap_or((f64::NAN, f64::INFINITY))
        }
    };
    let radius = z.iter().map(|v| v.hi.abs()).fold(0.0, f64::max);
    let growth = (0..N).map(|i| (z[i].hi * b[i].hi).abs()).sum::<f64>();
    let start = (-c.hi).max(-a.hi).max(0.0);
    // Bound F(C-d,b;C;y) for C = c+k >= max(|b|,|d|). For y >= 0 its
    // coefficients are bounded by those of (1-y)^(-|b|-max(0,-d)).
    // For y < 0 apply Pfaff, then use |(d)_j/(C)_j| <= 1.
    let (start, log_bound) = if let Some((inner, y)) = gauss {
        let d = (c - a).hi;
        let start = start.max(-b[0].hi).max(inner.abs().max(d.abs()) - c.hi);
        let log_bound = if y < 0.0 {
            // For b = -m < 0 the absolute binomial sum at w = y/(y-1)
            // is at most 2^ceil(m). Each factor (1-w)^p, 0 < p <= 1,
            // has absolute sum 2-(1-w)^p. Positive b cancels the prefactor.
            let m = (-inner).max(0.0);
            // For d >= 0 the beta average is bounded by the endpoint maximum.
            let extra = if d < 0.0 { m.ceil() } else { 0.0 };
            m * (-y).ln_1p() + extra * std::f64::consts::LN_2
        } else {
            (-inner.abs() + d.min(0.0)) * (-y).ln_1p()
        };
        (start, log_bound)
    } else {
        (start, 0.0)
    };
    let scaled = |t| if N == 1 { mul_exp(t, log_bound) } else { t };
    let mut h = [Dd::ZERO; N];
    let (first, err) = factor(0.0);
    let (mut term, mut sum) = (Dd::ONE, Dd::new(first));
    let mut error = first.abs() * err;
    let limit = if N == 3 {
        2 * HYP2F1_MAXITER
    } else {
        HYP2F1_MAXITER
    };
    for k in 0..=limit {
        let k = k as f64;
        if !sum.is_finite() {
            return f64::NAN;
        }
        let last = a == -k || (N == 1 && b[0] == -k);
        if last && sum == Dd::ZERO {
            return 0.0;
        }
        let ratio = (a + k) / (c + k);
        // For all j >= k > start, |(a+j)/(c+j)| <= max(1,ratio).
        // Since k*term = sum h_i, each step multiplies ||h||_1 by at most q = kq/k.
        // The tail is at most exp(log_bound) * ||h||_1 * q / ((k+1)*(1-q)).
        let kq = ratio.hi.max(1.0) * (radius * k + growth);
        if last
            || (k > start
                && kq < k
                && scaled(h.iter().map(|v| v.hi.abs()).sum::<f64>() * kq)
                    <= 0.5 * f64::EPSILON * sum.hi.abs() * (k + 1.0) * (k - kq))
        {
            // Reject cancellation costing more than half the output precision.
            return if error > SQRT_EPSILON * sum.hi.abs() {
                f64::NAN
            } else {
                sum.hi
            };
        }
        let mut next = Dd::ZERO;
        for i in 0..N {
            h[i] = z[i] * (h[i] + b[i] * term) * ratio;
            next = next + h[i];
        }
        term = next / (k + 1.0);
        let (g, err) = factor(k + 1.0);
        let value = term * g;
        error += value.hi.abs() * err;
        sum = sum + value;
    }
    f64::NAN
}

// DLMF 16.15.1 with s = log(t/(1-t)). The integrand including dt/ds is
// exp(a s) product (1 + exp(s + l_i))^(-b_i) / B(a,d).
fn integral(a: f64, b1: f64, b2: f64, c: f64, d: Dd, x: f64, y: f64) -> Option<f64> {
    let (lc, sc, _) = ln_gamma(c)?;
    let (la, sa, _) = ln_gamma(a)?;
    let (ld, sd, _) = ln_gamma(d)?;
    let norm = (lc - la - ld).hi;
    let b = [c - b1 - b2, b1, b2];
    let (lx, ly) = ((-x).ln_1p(), (-y).ln_1p());
    let l = [0.0, lx, ly];
    // Beyond these limits all three binomial arguments have magnitude <= 1/2
    // and sum |b_i z_i| <= 1, limiting cancellation in the expansions.
    let margin = b.iter().map(|v| v.abs()).sum::<f64>().max(2.0).ln();
    let lo = -margin - lx.max(ly).max(0.0);
    let hi = margin - lx.min(ly).min(0.0);
    // Integrating each tail termwise gives 1/(p+n) = (p)_n / (p+1)_n / p,
    // continuing the integral to negative p. Keep the low part of d near poles.
    let tail = |p: Dd, z: [f64; 3], scale: f64| {
        let s = series(p, b.map(Dd::new), p + 1.0, z.map(Dd::new), None);
        mul_exp(s * p.hi.signum(), norm + scale - p.hi.abs().ln())
    };
    let left = tail(Dd::new(a), l.map(|v| -(lo + v).exp()), a * lo);
    let right = tail(d, l.map(|v| -(-hi - v).exp()), -d.hi * hi - b1 * lx - b2 * ly);
    let f = |s: f64| {
        (norm + a * s + b[0] * log_expit(-s) + b1 * log_expit(-s - lx) + b2 * log_expit(-s - ly))
            .exp()
    };
    let (middle, err) = quad(f, lo, hi, 0.0, 2.0 * REL_ROUNDOFF_FLOOR);
    let sum = left + middle + right;
    (middle > 0.0 && err <= SQRT_EPSILON * sum.abs()).then_some(sc * sa * sd * sum)
}
