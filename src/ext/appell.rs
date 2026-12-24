use std::f64::consts::LN_2;

use num_bigint::BigInt;

use super::fixed;
use super::quadpack::{REL_ROUNDOFF_FLOOR, quad};
use super::{
    HYP2F1_RECUR_MAXITER, HYP2F1_RECUR_TOL, Scaled, hyp2f1_poly_dd, hyp2f1_recur, ln_dd, ln_gamma,
};
use crate::consts::{EPSILON_SQ, SQRT_EPSILON};
use crate::utils::{is_neg_int, is_nonpos_int, mul_exp};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::hyp2f1::HYP2F1_MAXITER;
use crate::{hyp2f1, log_expit};

/// Allow one Gauss series budget for growth and one for geometric decay.
/// r^n <= exp(-n(1-r)) <= 2^-53 when 1/(1-r) <= TAIL_FACTOR.
const TAIL_FACTOR: f64 = HYP2F1_MAXITER as f64 / (f64::MANTISSA_DIGITS as f64 * LN_2);

/// Appell hypergeometric function $F_1(a;b_1,b_2;c;x,y)$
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
/// - Returns `Some(NaN)` for nonpositive integer $c$, nonfinite inputs, or $x \ge 1$ or $y \ge 1$,
///   where the principal value can be complex or undefined.
/// - Returns `None` if the evaluation fails numerically.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/16.13.E1>.
///
/// # See also
/// - [`hyp2f1`]: Gauss' hypergeometric function
/// - [`lauricella_fd`](crate::lauricella_fd): Lauricella function $F_D$, for more variables
#[must_use]
pub fn appell_f1(a: f64, b1: f64, b2: f64, c: f64, x: f64, y: f64) -> Option<f64> {
    let defined = [a, b1, b2, c, x, y].into_iter().all(f64::is_finite)
        && !is_nonpos_int(c)
        && x < 1.0
        && y < 1.0;
    if defined {
        // The principal value is real here, so NaN means failure.
        appell_f1_defined(a, b1, b2, c, x, y).filter(|v| !v.is_nan())
    } else {
        Some(f64::NAN)
    }
}

/// F1 where its principal value is real.
fn appell_f1_defined(a: f64, b1: f64, b2: f64, c: f64, x: f64, y: f64) -> Option<f64> {
    let orders = [(b1, x, b2, y), (b2, y, b1, x)];
    // Only one sum of DLMF 16.13.1 remains.
    // https://functions.wolfram.com/HypergeometricFunctions/AppellF1/03/03/0001/
    for (b1, x, b2, y) in orders {
        if x == 0.0 || b1 == 0.0 {
            return Some(hyp2f1(a, b2, c, y));
        }
    }
    let total = Dd::new(b1) + b2;
    // F1(a; b1, b2; c; x, x) = F(a, b1+b2; c; x)
    // https://functions.wolfram.com/HypergeometricFunctions/AppellF1/03/05/0001/
    if x == y && total.is_finite() {
        if total.lo == 0.0 {
            return Some(hyp2f1(a, total.hi, c, x));
        }
        if let Some((value, _)) = hyp2f1_recur(a, total, c, x).and_then(checked_gauss) {
            return Some(value);
        }
    }
    let cd = Dd::new(c);
    let d = cd - a;
    if total == c {
        let (b1, x, b2, y) = if x < y { orders[0] } else { orders[1] };
        if let Some(value) = gauss_reduction(a, b1, b2, c, d, x, y) {
            return Some(value);
        }
    }

    let euler_terminates = d <= 0.0 && d.is_integer();
    let b = [b1, b2].map(Dd::new);
    let gauss_sum = |(b1, x, b2, y): (f64, f64, f64, f64)| {
        series(Dd::new(a), [Dd::new(b1)], cd, [Dd::new(x)], Some((b2, y)))
    };
    // Sum a terminating b_i polynomial explicitly if it ends before the diagonal series. Large
    // arguments amplify roundoff past its last coefficient.
    if euler_terminates || is_neg_int(a) {
        let degree = if euler_terminates { -d.hi } else { -a };
        for order @ (b1, ..) in orders {
            if is_neg_int(b1)
                && -b1 < degree
                && let Some(s) = gauss_sum(order)
            {
                return Some(s);
            }
        }
    }
    let integrable = a > 0.0 && a < c;
    // For 0 < a < c the weights decrease. Bound the absolute binomial series by e.
    let small = x.abs().max(y.abs()) <= 0.5 && (b1 * x).abs() + (b2 * y).abs() <= 0.5;
    // DLMF 16.16.8 has upper parameter c - a and arguments x/(x-1), y/(y-1).
    let pfaff_scale = || -b1 * (-x).ln_1p() - b2 * (-y).ln_1p();
    if is_nonpos_int(a) || (integrable && small) {
        series(Dd::new(a), b, cd, [x, y].map(Dd::new), None)
    } else if euler_terminates {
        let z = [x, y].map(|v| v / (Dd::new(v) - 1.0));
        series(d, b, cd, z, None).map(|s| mul_exp(s, pfaff_scale()))
    } else if integrable {
        euler_integral(a, b1, b2, c, d, x, y)
    } else {
        // Use the smaller upper parameter to damp the coefficients.
        let (p, u, scale) = if d < a {
            (d, [x, y].map(|v| 1.0 / (Dd::ONE - v)), pfaff_scale())
        } else {
            (Dd::new(a), [x, y].map(|v| Dd::ONE - v), 0.0)
        };
        // F1 = exp(scale) R_{-p}(c-b1-b2, b1, b2; 1, u_1, u_2), continuing DLMF 19.16.9
        // analytically. Expand R about m by homogeneity (DLMF 19.16.11) and DLMF 19.19.2. The
        // midpoint minimizes max |1-u_i/m|.
        let lo = u[0].hi.min(u[1].hi).min(1.0);
        let hi = u[0].hi.max(u[1].hi).max(1.0);
        let m = 0.5 * (hi + lo);
        let z = [Dd::ONE, u[0], u[1]].map(|v| 1.0 - v / m);
        // A small outer argument can still give a fast series of Gauss functions.
        let order @ (_, outer, ..) = if x.abs() <= y.abs() {
            orders[0]
        } else {
            orders[1]
        };
        if m <= TAIL_FACTOR * lo
            && let Some(s) = series(p, [cd - b1 - b2, b[0], b[1]], cd, z, None)
        {
            Some(mul_exp(s, scale - p.hi * m.ln()))
        } else if outer.abs() <= 0.5
            && let Some(s) = gauss_sum(order)
        {
            Some(s)
        } else {
            euler_integral(a, b1, b2, c, d, x, y)
        }
    }
}

/// DLMF 16.16.1 for c = b1 + b2 and x <= y, keeping z nonpositive.
fn gauss_reduction(a: f64, b1: f64, b2: f64, c: f64, d: Dd, x: f64, y: f64) -> Option<f64> {
    let z = (Dd::new(x) - y) / (Dd::ONE - y);
    let scaled = |p: Scaled| checked_gauss(p.mul_exp(-a * ln_dd(Dd::ONE - y))).map(|(v, _)| v);

    // Keep both words of z near polynomial zeros, also after Euler's transformation.
    let direct = gauss_degree(Dd::new(a), b1);
    // Euler's transformation has upper parameters c - a and c - b1 = b2.
    let params = direct.or_else(|| gauss_degree(d, b2));
    let poly = params
        .and_then(|(n, q)| gauss_polynomial(n, q, Dd::new(c), z, (x, y)))
        .map(|p| match direct {
            Some(_) => p,
            None => p.mul_exp((d - b1) * ln_dd(Dd::ONE - z)),
        });

    // Positive beta weights tolerate rounding z. Otherwise keep rejected polynomials out of the
    // ordinary Gauss path unless they exceed the recurrence cap at an exact quotient.
    let positive = b1 > 0.0 && b2 > 0.0;
    let quotient_is_exact = || {
        let (num, den) = exact_quotient(x, y);
        let (v, _, shift) = fixed::pair(z.hi, 0.0);
        num << shift == v * den
    };
    let exact_past_cap = |(n, _): (f64, Dd)| n > HYP2F1_RECUR_MAXITER && quotient_is_exact();
    if let Some(value) = poly.and_then(scaled) {
        Some(value)
    } else if z.is_finite()
        && (positive || (z.lo == 0.0 && params.is_none_or(exact_past_cap)))
        && let Some(value) = Some(hyp2f1(a, b1, c, z.hi)).filter(|v| v.is_normal())
    {
        Some(mul_exp(value, -a * (-y).ln_1p()))
    } else if params.is_none() {
        hyp2f1_recur(a, b1, c, z.hi).and_then(scaled)
    } else {
        None
    }
}

/// The value and error of a Gauss sum within the recurrence tolerance.
fn checked_gauss(s: Scaled) -> Option<(f64, f64)> {
    let (value, err) = s.to_f64();
    (err <= HYP2F1_RECUR_TOL).then_some((value, err))
}

/// (x-y)/(1-y) as an exact fraction. A zero low word of its double-double value can result from
/// underflow.
fn exact_quotient(x: f64, y: f64) -> (BigInt, BigInt) {
    let (x, y, shift) = fixed::pair(x, y);
    (x - &y, (BigInt::from(1) << shift) - y)
}

/// The smaller terminating degree and the other upper parameter.
fn gauss_degree(a: Dd, b: f64) -> Option<(f64, Dd)> {
    let a_terminates = a < 0.0 && a.is_integer();
    let b_terminates = is_neg_int(b);
    if b_terminates && (!a_terminates || a <= b) {
        Some((-b, a))
    } else {
        a_terminates.then_some((-a.hi, Dd::new(b)))
    }
}

/// F(-n, b; c; z), retried near a zero at the exact quotient by Horner's rule with denominators
/// cleared. Rounding a small factor to zero can lose a large contribution to the outer sum.
fn gauss_polynomial(n: f64, b: Dd, c: Dd, z: Dd, (x, y): (f64, f64)) -> Option<Scaled> {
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
    let (num, divisor) = exact_quotient(x, y);
    let (b, c, n) = (bh + bl, ch + cl, n as i32);
    let mut den = BigInt::from(1);
    let mut sum = den.clone();
    for k in (0..n).rev() {
        den *= ((&c + (BigInt::from(k) << cs)) * (k + 1) * &divisor) << bs;
        sum = &den + ((sum * (&b + (BigInt::from(k) << bs)) * &num * (k - n)) << cs);
    }
    if sum == BigInt::ZERO {
        Some(Scaled::ZERO)
    } else {
        // Two rounded mantissas and one division.
        let (s, d) = (sum.bits() as i32, den.bits() as i32);
        Scaled::new(fixed::to_f64(&sum, s)? / fixed::to_f64(&den, d)?, s - d, 2.0 * f64::EPSILON)
    }
}

/// Log of a uniform bound on |F(C-d, b; C; y)| for C > max(|b|, |d|).
fn log_gauss_bound(b: f64, d: f64, y: f64) -> f64 {
    if y < 0.0 {
        // For d >= 0 bound the beta average by its endpoint maximum. For d < 0 use Pfaff at
        // w = y/(y-1) and |(d)_j/(C)_j| <= 1. Positive b cancels the prefactor. For b = -m < 0
        // split (1-w)^m into ceil(m) powers with exponents in (0, 1], each with absolute sum <= 2.
        let m = (-b).max(0.0);
        let extra = if d < 0.0 { m.ceil() } else { 0.0 };
        m * (-y).ln_1p() + extra * LN_2
    } else {
        // Majorize by the binomial series with exponent |b| + max(0, -d).
        (-b.abs() + d.min(0.0)) * (-y).ln_1p()
    }
}

/// Sum (a)_N/(c)_N T_N(b, z) (DLMF 19.19.2) by total degree N, where T_N = [t^N]P
/// (DLMF 19.19.1) for P(t) = product (1-z_i t)^(-b_i). Logarithmic differentiation gives
/// N T_N = sum_i [t^N] b_i z_i t P/(1-z_i t). Scale each summand h_i by (a)_N/(c)_N. Only the
/// single-variable expansion has an extra Gauss factor.
fn series<const N: usize>(
    a: Dd,
    b: [Dd; N],
    c: Dd,
    z: [Dd; N],
    gauss: Option<(f64, f64)>,
) -> Option<f64> {
    let factor = |n: f64| {
        let Some((b, y)) = gauss else {
            return Some((1.0, EPSILON_SQ));
        };
        let (a, c) = (a + n, c + n);
        if let Some((degree, q)) = gauss_degree(a, b)
            && let Some(p) = gauss_polynomial(degree, q, c, Dd::new(y), (y, 0.0))
        {
            // Weight the polynomial's absolute error in the outer sum.
            Some(p.to_f64())
        } else if a.lo == 0.0 && c.lo == 0.0 {
            Some((hyp2f1(a.hi, b, c.hi, y), f64::EPSILON))
        } else {
            hyp2f1_recur(a, b, c, y).and_then(checked_gauss)
        }
    };
    let radius = z.iter().map(|v| v.hi.abs()).fold(0.0, f64::max);
    let growth = (0..N).map(|i| (z[i].hi * b[i].hi).abs()).sum::<f64>();
    let start = (-c.hi).max(-a.hi).max(0.0);
    let (start, log_bound) = if let Some((inner, y)) = gauss {
        let d = (c - a).hi;
        let start = start.max(-b[0].hi).max(inner.abs().max(d.abs()) - c.hi);
        (start, log_gauss_bound(inner, d, y))
    } else {
        (start, 0.0)
    };
    let scaled = |t| if N == 1 { mul_exp(t, log_bound) } else { t };
    let mut h = [Dd::ZERO; N];
    let (first, err) = factor(0.0)?;
    let (mut term, mut sum) = (Dd::ONE, Dd::new(first));
    let mut error = first.abs() * err;
    // Allow initial growth before geometric decay in the three-factor expansion.
    let limit = HYP2F1_MAXITER * if N == 3 { 2 } else { 1 };
    for k in 0..=limit {
        let k = k as f64;
        if !sum.is_finite() {
            return None;
        }
        let last = a == -k || (N == 1 && b[0] == -k);
        if last && sum == Dd::ZERO {
            return Some(0.0);
        }
        let ratio = (a + k) / (c + k);
        // For all j >= k > start, |(a+j)/(c+j)| <= max(1, ratio). Since k*term = sum h_i, each step
        // multiplies ||h||_1 by at most q = kq/k. The tail is at most
        // exp(log_bound) * ||h||_1 * q / ((k+1)*(1-q)).
        let kq = ratio.hi.max(1.0) * (radius * k + growth);
        let converged = k > start && kq < k && {
            let tail = scaled(h.iter().map(|v| v.hi.abs()).sum::<f64>() * kq);
            tail <= 0.5 * f64::EPSILON * sum.hi.abs() * (k + 1.0) * (k - kq)
        };
        if last || converged {
            // Reject cancellation costing more than half the output precision.
            return if error > SQRT_EPSILON * sum.hi.abs() {
                None
            } else {
                Some(sum.hi)
            };
        }
        for i in 0..N {
            h[i] = z[i] * (h[i] + b[i] * term) * ratio;
        }
        term = h.into_iter().fold(Dd::ZERO, |s, v| s + v) / (k + 1.0);
        let (g, err) = factor(k + 1.0)?;
        let value = term * g;
        error += value.hi.abs() * err;
        sum = sum + value;
    }
    None
}

/// DLMF 16.15.1 with s = log(t/(1-t)). The integrand including dt/ds is
/// exp(a s) product (1 + exp(s + l_i))^(-b_i) / B(a, d).
fn euler_integral(a: f64, b1: f64, b2: f64, c: f64, d: Dd, x: f64, y: f64) -> Option<f64> {
    let (lc, sc, _) = ln_gamma(c)?;
    let (la, sa, _) = ln_gamma(a)?;
    let (ld, sd, _) = ln_gamma(d)?;
    let norm = (lc - la - ld).hi;
    let b = [c - b1 - b2, b1, b2];
    let (lx, ly) = ((-x).ln_1p(), (-y).ln_1p());
    let l = [0.0, lx, ly];
    // Beyond these limits all three binomial arguments have magnitude <= 1/2 and
    // sum |b_i z_i| <= 1, limiting cancellation in the expansions.
    let margin = b.iter().map(|v| v.abs()).sum::<f64>().max(2.0).ln();
    let lo = -margin - lx.max(ly).max(0.0);
    let hi = margin - lx.min(ly).min(0.0);
    // Integrating each tail termwise gives 1/(p+n) = (p)_n / (p+1)_n / p, continuing the integral
    // to negative p. Keep the low part of d near poles.
    let tail = |p: Dd, z: [f64; 3], scale: f64| {
        let s = series(p, b.map(Dd::new), p + 1.0, z.map(Dd::new), None)?;
        Some(mul_exp(s * p.hi.signum(), norm + scale - p.hi.abs().ln()))
    };
    let left = tail(Dd::new(a), l.map(|v| -(lo + v).exp()), a * lo)?;
    let right = tail(d, l.map(|v| -(-hi - v).exp()), -d.hi * hi - b1 * lx - b2 * ly)?;
    let f = |s: f64| {
        (norm + a * s + b[0] * log_expit(-s) + b1 * log_expit(-s - lx) + b2 * log_expit(-s - ly))
            .exp()
    };
    // Leave room above the roundoff floor for the quadrature error.
    let (middle, err) = quad(f, lo, hi, 0.0, 2.0 * REL_ROUNDOFF_FLOOR);
    let sum = left + middle + right;
    (middle > 0.0 && err <= SQRT_EPSILON * sum.abs()).then_some(sc * sa * sd * sum)
}
