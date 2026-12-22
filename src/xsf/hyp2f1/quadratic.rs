//! A series in the disk obtained by opening the cut at one.

use core::mem;

use num_bigint::BigInt;

use super::fixed_ode::{DIGITS, Fix, MAX_PREC};
use super::inverse::{polar_dd, power_factor};
use super::{C64, SERIES_RETRY_MAXITER, SERIES_ROUNDOFF};
use crate::ext::{Scaled, fixed};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::specfun::ComplexDd;

/// F(a, b; c; z) within an epsilon by a double-double series, if that is precise enough
pub(super) fn evaluate(params: [f64; 3], z: C64) -> Option<C64> {
    transformed(params, z, |params, t| {
        let (sum, bits) = series(params, t)?;
        (bits <= 2 * DIGITS).then_some(sum)
    })
}

/// F(a, b; c; z) within an epsilon by the same series in fixed point
#[cold]
pub(super) fn evaluate_fixed(params: [f64; 3], z: C64) -> Option<C64> {
    transformed(params, z, |params, t| {
        let (_, bits) = series(params, t)?;
        fixed_series(params, z, bits + DIGITS)
    })
}

/// F(a, b; c; z) = (1 + t)^(2p) (1 - z)^d G(t) at z = 4t/(1 + t)^2, |t| <= 1/2, where `sum` gives G
/// from its parameters, of which p is the first, and t
fn transformed(
    params: [f64; 3],
    z: C64,
    sum: impl FnOnce([Dd; 3], ComplexDd) -> Option<ComplexDd>,
) -> Option<C64> {
    let [one_minus_z, one_plus_t] = open_cut(z);
    let t = ComplexDd(one_plus_t.0 - 1.0, one_plus_t.1);
    // At least one bit per term asymptotically, or NaN on the cut
    (C64::from(t).norm() <= 0.5).then_some(())?;
    let (params @ [p, ..], d) = select_params(params);
    let sum = sum(params, t)?;
    let (factor, exponent) = power_product([(one_plus_t, p + p), (one_minus_z, d)])?;
    let f = C64::from((sum * factor).ldexp(exponent));
    f.norm().is_normal().then_some(f)
}

/// 1 - z and 1 + t = 2/(1 + sqrt(1 - z))
fn open_cut(z: C64) -> [ComplexDd; 2] {
    let (x, y) = (Dd::ONE - z.re, Dd::new(-z.im));
    let re = ((x * x + y * y).sqrt() + x).mul_pwr2(0.5).sqrt();
    let im = y / re.mul_pwr2(2.0);
    let one_plus_re = re + 1.0;
    let scale = Dd::new(2.0) / (one_plus_re * one_plus_re + im * im);
    [ComplexDd(x, y), ComplexDd(one_plus_re * scale, -im * scale)]
}

/// The parameters of G and the exponent d of 1 - z, zero unless Euler's transformation helps
fn select_params([a, b, c]: [f64; 3]) -> ([Dd; 3], Dd) {
    let [a, b, c] = [a.max(b), a.min(b), c].map(Dd::new);
    // For a > 0 > b and c < 0, put c - a first after Euler's transformation (DLMF 15.8.1), so that
    // the factors n + (c - a) and n + 2(c - a) - c reduce to -a and -2a at n = -c.
    if c.hi < 0.0 && b.hi < 0.0 && a.hi > 0.0 {
        ([c - a, c - b, c], c - a - b)
    } else {
        ([a, b, c], Dd::ZERO)
    }
}

/// G(t) = sum of g_n t^n in double-double, and the bits that resolve it
fn series(params: [Dd; 3], t: ComplexDd) -> Option<(ComplexDd, i32)> {
    let mut power = ComplexDd(Dd::ONE, Dd::ZERO);
    let (mut sum, mut last, mut g) = (power, Dd::ZERO, Dd::ONE);
    let r = C64::from(t).norm();
    let bits = recurrence_bits(params, r, 0.0, |_, [p, q, den]| {
        (last, g) = (g, (p * g + q * last).div_corrected(den));
        power = power * t;
        let term = power.scale(g);
        sum = sum + term;
        Some([term, sum].map(C64::from))
    })?;
    Some((sum, bits))
}

/// The sum of `series` in fixed point, with at least `prec` bits and as many as resolve it
fn fixed_series(params @ [a, b, c]: [Dd; 3], z: C64, prec: i32) -> Option<ComplexDd> {
    (prec <= MAX_PREC).then_some(())?;
    let t = fixed_argument(z, prec);
    let t2 = t.mul(&t, prec);
    let factors = [(b + b - c).mul_pwr2(2.0), a, a + a, a + a - c, c];
    let parts = factors.map(|x| fixed::pair(x.hi, x.lo));
    let shift = parts.iter().map(|part| part.2).max()?;
    let [slope, a, two_a, two_a_minus_c, c] = parts.map(|(hi, lo, s)| (hi + lo) << (shift - s));
    let mut last = Fix(BigInt::ZERO, BigInt::ZERO);
    let mut term = Fix(BigInt::ONE << prec, BigInt::ZERO);
    let mut sum = term.clone();
    let bits = recurrence_bits(params, t.to_c64(prec)?.norm(), 1.0, |k, _| {
        let n = BigInt::from(k) << shift;
        let p = (&a + &n) * &slope;
        let q = (&two_a + &n - (BigInt::ONE << shift)) * (&two_a_minus_c + &n);
        let den = ((&c + n) * (k + 1)) << shift;
        let (u, v) = (term.mul(&t, prec), last.mul(&t2, prec));
        let next = Fix((u.0 * &p + v.0 * &q) / &den, (u.1 * p + v.1 * q) / den);
        sum.add(&next);
        last = mem::replace(&mut term, next);
        Some([term.to_c64(prec)?, sum.to_c64(prec)?])
    })?;
    if bits <= prec {
        sum.to_dd(prec)
    } else {
        fixed_series(params, z, bits + DIGITS)
    }
}

/// t = (1 - s) / (1 + s) for s = sqrt(1 - z)
fn fixed_argument(z: C64, prec: i32) -> Fix {
    let one = BigInt::ONE << prec;
    let Fix(x, y) = Fix::point(z, prec);
    let (x, y) = (&one - x, -y);
    let re = (((&x * &x + &y * &y).sqrt() + x) << (prec - 1)).sqrt();
    let im = (y << (prec - 1)) / &re;
    Fix(&one - &re, -&im).div(&Fix(one + re, im), prec)
}

/// The bits that resolve G(t) to an epsilon for |t| = r, if it converges. For n = k, `step` returns
/// term n + 1 and the sum so far, with `grid` 1 in fixed point and 0 in floating point.
//
// Write F = (1 + t)^(2a) G in the hypergeometric equation (DLMF 15.10.1). Equating powers of t
// gives a three-term recurrence for the real coefficients of G:
//
// (c + n) (n + 1) g_(n+1) = 2(2b - c) (a + n) g_n + (2a + n - 1) (2a - c + n) g_(n-1)
fn recurrence_bits(
    [a, b, c]: [Dd; 3],
    r: f64,
    grid: f64,
    mut step: impl FnMut(u64, [Dd; 3]) -> Option<[C64; 2]>,
) -> Option<i32> {
    let slope = (b + b - c).mul_pwr2(2.0);
    let two_a = a + a;
    let two_a_minus_c = two_a - c;
    // The norms of the last two terms, and bounds of their errors in units of roundoff
    let ([mut prev, mut size], [mut prev_error, mut error]) = ([0.0, 1.0], [0.0; 2]);
    let mut mass = 1.0;
    for k in 0..SERIES_RETRY_MAXITER {
        let n = k as f64;
        let p = (a + n) * slope;
        let q = (two_a + (n - 1.0)) * (two_a_minus_c + n);
        let den = (c + n) * Dd::new(n + 1.0);
        let [term, sum] = step(k, [p, q, den])?.map(C64::linf_norm);
        let [u, v] = [size + error + grid, prev + prev_error + grid];
        let bound = grid + r * (p.hi.abs() * u + r * q.hi.abs() * v) / den.hi.abs();
        (prev, size, prev_error, error) = (size, term, error, bound);
        // Account for cancellation in the recurrence as well as in the final sum.
        mass += bound;
        let last = size.max(prev);
        if last < f64::EPSILON * sum
            && n + c.hi > 0.0
            && let rho = pair_contraction([slope, a, two_a, two_a_minus_c, c].map(f64::from), n, r)
            && 4.0 * last * rho < f64::EPSILON * (1.0 - rho) * sum
        {
            let lost = (SERIES_ROUNDOFF * mass / sum).log2().ceil();
            return lost.is_finite().then_some(lost as i32 + DIGITS);
        }
    }
    None
}

/// The factor by which each pair of terms past n > -c contracts at |t| = r, if below one
fn pair_contraction([slope, a, two_a, two_a_minus_c, c]: [f64; 5], n: f64, r: f64) -> f64 {
    // Each factor varies monotonically towards one. If rho < 1, every pair of terms contracts by at
    // least this factor, including across a zero coefficient.
    let factor = |x: f64, y: f64| ((n + x) / (n + y)).abs().max(1.0);
    r * (slope.abs() * factor(a, 1.0) / (n + c)
        + r * factor(two_a - 1.0, 1.0) * factor(two_a_minus_c, c))
}

/// The product of the powers x^p as m 2^e
fn power_product(powers: [(ComplexDd, Dd); 2]) -> Option<(ComplexDd, i32)> {
    let [(r1, t1), (r2, t2)] = powers.map(|(x, p)| {
        let (log_r, turns) = polar_dd(x.0, x.1);
        (p * log_r, p * turns)
    });
    let (m, _, e) = power_factor(Scaled::new(1.0, 0, 0.0)?, -Dd::ONE, (r1 + r2, t1 + t2));
    Some((m, e))
}
