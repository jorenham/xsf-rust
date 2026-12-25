//! Sum a hypergeometric polynomial that cancels beyond double-double by its exact term ratios.

use num_bigint::BigInt;
use num_traits::Float;

use super::{PFQ_DD_MAXITER, first_zero};
use crate::ext::fixed::to_f64;
use crate::utils::pow2;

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

/// The polynomial pFq(a; b; z) as an exact fraction, rounded at the end
#[cold]
pub(crate) fn exact_polynomial(a: &[f64], b: &[f64], z: f64) -> Option<f64> {
    let (n, factors) = factors(a, b, z)?;
    let [_, den, sum] = split(&factors, 0, n);
    let num = sum + &den;
    // a quotient of at least 64 bits
    let shift = (den.bits() + 64).saturating_sub(num.bits());
    to_f64(&((num << shift) / den), shift as i32)
}
