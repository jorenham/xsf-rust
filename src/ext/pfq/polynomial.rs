//! Sum a hypergeometric polynomial that cancels beyond double-double, by term ratios in integers.

use num_bigint::BigInt;
use num_traits::{Float, Signed};

use super::{Estimate, PFQ_DD_MAXITER, first_zero};
use crate::ext::Scaled;
use crate::ext::fixed::to_f64;
use crate::utils::pow2;
use crate::xsf::cephes::dd_real::ldexp_f64;

/// x, y and 1 times a common power of 2, as integers with room for x + n and y + n
fn integers(x: f64, y: f64, n: f64) -> Option<[i128; 3]> {
    // The exponents of the lowest bits
    let [x_low, y_low] = [x, y].map(|v| {
        let (m, e, _) = v.integer_decode();
        i32::from(e) + m.trailing_zeros().cast_signed()
    });
    let shift = -x_low.min(y_low).min(0);
    // (also false for NaN)
    let fits = shift < 127 && [x, y].iter().all(|v| v.abs() + n < pow2(127 - shift));
    fits.then(|| [x, y, 1.0].map(|v| (v * pow2(shift)) as i128))
}

/// The degree, and the factors (u + r k)/(v + s k) of the term ratios (DLMF 16.2.1) as integers u,
/// v, r and s
fn factors(a: &[f64], b: &[f64], z: f64) -> Option<(u32, Vec<[i128; 4]>)> {
    let n = first_zero(a);
    ((1.0..=f64::from(PFQ_DD_MAXITER)).contains(&n) && first_zero(b) >= n).then_some(())?;
    let b = [b, &[1.0]].concat();
    let paired = (0..a.len().max(b.len())).map(|i| {
        let [x, y] = [a, &b].map(|v| v.get(i));
        let [u, v, d] = integers(*x.unwrap_or(&1.0), *y.unwrap_or(&1.0), n)?;
        Some([u, v, d * i128::from(x.is_some()), d * i128::from(y.is_some())])
    });
    let argument = integers(z, 1.0, 0.0).map(|[u, v, _]| [u, v, 0, 0]);
    Some((n as u32, paired.chain([argument]).collect::<Option<_>>()?))
}

/// The tail h 2^-bits (h up to `err`) times p/q, for p and q below 2^63, on the finest grid with
/// room for the result plus 1
fn scale_tail((h, bits, err): (i128, i32, f64), p: i128, q: i128) -> (i128, i32, f64) {
    const BITS: i32 = 124;
    let len = |v: i128| (i128::BITS - v.unsigned_abs().leading_zeros()).cast_signed();
    // (|p/q| < 2^growth)
    let growth = (len(p) - len(q) + 1).max(0);
    let shift = (len(h) + growth - BITS - 1).max(bits - BITS);
    let h = if shift < 0 { h << -shift } else { h >> shift };
    let quot = h / q;
    // The shift, the division and a 1 below the grid each lose at most 1.
    let err = (ldexp_f64(err, -shift) + 1.0) * (p as f64 / q as f64).abs() + 2.0;
    (quot * p + (h - quot * q) * p / q, bits - shift, err)
}

/// The bound on the products of factors in `horner`
const HORNER_MAX: i128 = 1 << 63;

/// The tail times the term ratio at k, dividing only when the next product exceeds `HORNER_MAX`
fn times_ratio(tail: (i128, i32, f64), factors: &[[i128; 4]], k: i128) -> (i128, i32, f64) {
    let (tail, p, q) = factors
        .iter()
        .fold((tail, 1, 1), |(tail, p, q), [u, v, r, s]| {
            let (x, y) = (u + r * k, v + s * k);
            if (p * x).abs().max((q * y).abs()) < HORNER_MAX {
                (tail, p * x, q * y)
            } else {
                (scale_tail(tail, p, q), x, y)
            }
        });
    scale_tail(tail, p, q)
}

/// The polynomial pFq(a; b; z) by Horner's rule in 128-bit integers, if its factors fit in 64 bits
#[cold]
pub(super) fn horner(a: &[f64], b: &[f64], z: f64) -> Option<Estimate> {
    let (n, factors) = factors(a, b, z)?;
    let small =
        |[u, v, r, s]: &[i128; 4]| u.abs().max(v.abs()) + r.max(s) * i128::from(n) < HORNER_MAX;
    factors.iter().all(small).then_some(())?;
    let (h, bits, err) = (0..i128::from(n)).rev().fold((1, 0, 0.0), |tail, k| {
        let (h, bits, err) = times_ratio(tail, &factors, k);
        // Add 1, which is below the grid for negative `bits`.
        (h + 1_i128.checked_shl(bits.cast_unsigned()).unwrap_or(0), bits, err)
    });
    let y = Scaled::new(h as f64, -bits, 0.0)?;
    Some(Estimate::folded(y, err / y.m.abs() + f64::EPSILON))
}

/// The integers P, Q and T for the n terms from t_(k+1) on, by binary splitting: the last one is
/// t_k P/Q, and their sum t_k T/Q
fn split(factors: &[[i128; 4]], k: u32, n: u32) -> [BigInt; 3] {
    if n == 1 {
        let k = i128::from(k);
        let p: BigInt = factors
            .iter()
            .map(|[u, _, r, _]| BigInt::from(u + r * k))
            .product();
        let q = factors
            .iter()
            .map(|[_, v, _, s]| BigInt::from(v + s * k))
            .product();
        return [p.clone(), q, p];
    }
    let half = n / 2;
    let [p, q, t] = split(factors, k, half);
    let [u, v, w] = split(factors, k + half, n - half);
    [&p * u, q * &v, t * v + p * w]
}

/// The polynomial pFq(a; b; z) by `horner` if that is accurate, or else by `exact_polynomial`
#[cold]
pub(crate) fn cancelling_polynomial(a: &[f64], b: &[f64], z: f64) -> Option<f64> {
    horner(a, b, z)
        .and_then(Estimate::accurate)
        .or_else(|| exact_polynomial(a, b, z))
}

/// The polynomial pFq(a; b; z) as an exact fraction, rounded at the end
#[cold]
pub(super) fn exact_polynomial(a: &[f64], b: &[f64], z: f64) -> Option<f64> {
    let (n, factors) = factors(a, b, z)?;
    let [_, den, sum] = split(&factors, 0, n);
    let num = sum + &den;
    // a quotient of at least 64 bits, and one bit that says if it is exact
    let shift = (den.bits() + 64).saturating_sub(num.bits());
    let num = num << shift;
    let quotient = &num / &den;
    let rest = (num - &quotient * &den) * den.signum();
    to_f64(&((quotient << 1) + rest.signum()), shift as i32 + 1)
}
