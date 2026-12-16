//! Enclose a cancelling series when double-double precision is exhausted.
use core::iter::zip;

use num_bigint::{BigInt, Sign};
use num_traits::{One, Signed};

use super::series::{UNITY_LAST_PREFIX, pfq_ratio_bound};
use super::{Estimate, PFQ_DD_MAXITER, PFQ_MAXITER, hyp3f2_endpoint::N, pfq_settled};
use crate::ext::fixed::{pair, to_f64};
use crate::utils::MIN_SUBNORMAL_EXP;

const FIT_BITS: u32 = 2 * f64::MANTISSA_DIGITS;
const MAX_BITS: i32 = f64::MANTISSA_DIGITS.cast_signed() - MIN_SUBNORMAL_EXP;
// Charge ratio construction and term steps across all grids. The ratio degree bounds the tail fit,
// and the degree and check count bound the coefficient shifts.
const MAX_BIT_STEPS: u64 = 1 << 26;
// As in ENDPOINT_ORDER, each inverse power at N contributes log2(N) nominal bits.
const TAIL_POWER: usize = FIT_BITS.div_ceil(N.ilog2()) as usize - 1;

// Multiply a polynomial (ascending coefficients) by v + d*x.
fn mul_linear(c: &mut Vec<BigInt>, v: &BigInt, d: &BigInt) {
    c.push(BigInt::ZERO);
    for j in (1..c.len()).rev() {
        c[j] = &c[j] * v + &c[j - 1] * d;
    }
    c[0] *= v;
}

fn eval_at(c: &[BigInt], n: u32) -> BigInt {
    c.iter().rev().fold(BigInt::ZERO, |v, x| v * n + x)
}

// Coefficients in x = k-n, by synthetic division at n.
fn shift_origin(c: &[BigInt], n: i32) -> Vec<BigInt> {
    let mut c = c.to_vec();
    for i in 1..c.len() {
        for j in (i..c.len()).rev() {
            c[j - 1] = &c[j - 1] + &c[j] * n;
        }
    }
    c
}

// h(k) = P(k)/(2^FIT_BITS k^TAIL_POWER). Fit h(k) - A(k)/B(k) h(k+1) to 1 in descending
// powers of k, retaining the exact numerator of the defect for these rounded coefficients.
fn tail_model(a: &[BigInt], b: &[BigInt]) -> Option<impl Fn(u32, i32) -> Option<(BigInt, BigInt)>> {
    let one = BigInt::one();
    let basis = |c: &[BigInt], zeros: usize, ones: usize| {
        let mut v = c.to_vec();
        for _ in 0..ones {
            mul_linear(&mut v, &one, &one);
        }
        core::iter::repeat_n(BigInt::ZERO, zeros)
            .chain(v)
            .collect::<Vec<_>>()
    };
    let lower = basis(b, 0, TAIL_POWER);
    let q = basis(&lower, TAIL_POWER, 0);
    let mut defect = vec![BigInt::ZERO; q.len()];
    let mut p = vec![BigInt::ZERO; TAIL_POWER + 2];
    // Clear denominators with Q = B(k) k^TAIL_POWER (k+1)^TAIL_POWER. The leading powers of the
    // two basis polynomials cancel, leaving the coefficient at degree d.
    for i in (0..p.len()).rev() {
        let d = a.len() + TAIL_POWER + i - 2;
        let (l, r) = (basis(&lower, i, 0), basis(a, TAIL_POWER, i));
        let lead = &l[d] - &r[d]; // proportional to excess + TAIL_POWER + 1 - i
        (lead.sign() == Sign::Plus).then_some(())?;
        p[i] = ((&q[d] << FIT_BITS) - &defect[d]) / lead;
        for ((x, l), r) in zip(zip(&mut defect, l), r) {
            *x += &p[i] * (l - r);
        }
    }
    // The fitted difference h(k) - r_k h(k+1) is now C/(2^FIT_BITS Q).
    // Shifting the origin preserves the leading coefficient.
    (defect[q.len() - 1].sign() == Sign::Plus).then_some(())?;
    Some(move |n, bits: i32| {
        let h = eval_at(&p, n) << bits;
        let den = BigInt::from(n).pow(TAIL_POWER as u32);
        // Once settled, Q(n+x) has positive coefficients. For x >= 0, Q/C is a weighted
        // mean of its coefficient ratios when the coefficients of C are also positive.
        // Telescoping t_k h(k) (which tends to zero) then encloses tail/t_n.
        let n = n.cast_signed();
        let bounds: Vec<_> = zip(shift_origin(&q, n), shift_origin(&defect, n))
            .map(|(q, c)| (c.sign() == Sign::Plus).then(|| &h * q / (&den * c)))
            .collect::<Option<_>>()?;
        Some((bounds.iter().min()?.clone(), bounds.iter().max()? + 1))
    })
}

/// The exact term ratio A(k)/B(k), with a common dyadic scale in each pair.
fn polynomials(
    a: &[f64],
    b: &[f64],
    z: f64,
    remaining: &mut u64,
) -> Option<(Vec<BigInt>, Vec<BigInt>)> {
    let (u, v, shift) = pair(z, 1.0);
    let mut product_bits = shift as u64;
    let (mut num, mut den) = (vec![u], vec![v]);
    let entire = a.len() <= b.len();
    let lower = b.iter().copied().chain((!entire).then_some(1.0));
    for (i, y) in lower.enumerate() {
        let (x, y, e) = pair(a.get(i).copied().unwrap_or(1.0), y);
        let d = BigInt::one() << e;
        // Each coefficient fits within the product of the linear factors' one-norms.
        product_bits += x.bits().max(y.bits()).max(d.bits()) + 1;
        *remaining = remaining.checked_sub(product_bits * den.len() as u64)?;
        if i < a.len() {
            mul_linear(&mut num, &x, &d);
        } else {
            // An unpaired b_j + k contributes only its dyadic scale to A(k) (DLMF 16.2.1).
            for c in &mut num {
                *c <<= e;
            }
        }
        mul_linear(&mut den, &y, &d);
    }
    Some((num, den))
}

/// Fixed-point series for p = q + 1 at -1 < z <= 1 or p <= q. Sort descending off unity.
#[cold]
pub(super) fn estimate(a: &[f64], b: &[f64], z: f64) -> Option<Estimate> {
    let settled = pfq_settled(a, b).ceil().max(1.0) as u32;
    (settled <= PFQ_DD_MAXITER).then_some(())?;
    let mut remaining = MAX_BIT_STEPS;
    let (num, mut den) = polynomials(a, b, z, &mut remaining)?;
    let entire = a.len() <= b.len();
    let ratio = |n: u32| {
        let rho = pfq_ratio_bound(a, b, z, f64::from(n));
        if entire {
            // Require at least one bit of decay per term for the shorter entire-series budget.
            (rho <= 0.5).then_some(0.5)
        } else {
            (rho < 1.0).then_some(rho)
        }
    };
    let (model, last) = if entire {
        // Last dyadic prefix within the double-double term budget.
        let last = 1 << PFQ_DD_MAXITER.ilog2();
        (settled <= last).then_some(())?;
        ratio(last)?;
        // The factorial has no matching numerator factor (DLMF 16.2.1).
        mul_linear(&mut den, &BigInt::one(), &BigInt::one());
        (None, last)
    } else if z == 1.0 {
        (Some(tail_model(&num, &den)?), UNITY_LAST_PREFIX)
    } else {
        // Require decay by the midpoint of the double-double budget or settlement, if later.
        ratio(settled.max(PFQ_DD_MAXITER / 2))?;
        (None, 1 << PFQ_MAXITER.ilog2())
    };
    let tail = |n, bits: i32| {
        if let Some(model) = &model {
            model(n, bits)
        } else {
            // After settlement, tail/t_n lies in [0, 1] for decreasing alternating terms
            // or [1, 1/(1-rho)] for positive ratios (DLMF 16.2.1).
            let rho = ratio(n)?;
            let one = BigInt::one() << bits;
            if z < 0.0 {
                Some((BigInt::ZERO, one))
            } else {
                let (r, d, _) = pair(rho, 1.0);
                // Round up on the grid, exactly 2 for the entire-series bound.
                Some((one, ((&d << bits) - 1) / (d - r) + 1))
            }
        }
    };
    let mut bits = FIT_BITS.cast_signed();
    'precision: loop {
        let one = BigInt::one() << bits;
        let (mut term_lo, mut term_hi) = (one.clone(), one);
        let (mut sum_lo, mut sum_hi) = (BigInt::ZERO, BigInt::ZERO);
        // At the tail check, [sum_lo, sum_hi] encloses the prefix before t_n
        // and [term_lo, term_hi] encloses t_n.
        for n in 1..=last {
            sum_lo += &term_lo;
            sum_hi += &term_hi;
            let (u, v) = (eval_at(&num, n - 1), eval_at(&den, n - 1));
            let width = [&term_lo, &term_hi, &sum_lo, &sum_hi, &u, &v].map(BigInt::bits);
            remaining = remaining.checked_sub(width.into_iter().fold(0, u64::max))?;
            if u.sign() != v.sign() {
                core::mem::swap(&mut term_lo, &mut term_hi);
            }
            // Integer division truncates toward zero. Widen by one grid unit on either side.
            term_lo = term_lo * &u / &v - 1;
            term_hi = term_hi * u / v + 1;
            if n < settled || (n != settled && !n.is_power_of_two()) {
                continue;
            }
            if let Some((l, h)) = tail(n, bits) {
                let lo_factor = if term_lo.is_negative() { &h } else { &l };
                let hi_factor = if term_hi.is_negative() { &l } else { &h };
                let lower = &sum_lo + ((&term_lo * lo_factor) >> bits);
                let upper = &sum_hi + ((&term_hi * hi_factor) >> bits) + 1;
                let y = to_f64(&lower, bits)?;
                if (y.is_normal() || y.is_infinite()) && y == to_f64(&upper, bits)? {
                    return y.is_normal().then(|| Estimate::new(y, f64::EPSILON));
                }
                // Refine the grid once prefix uncertainty dominates the tail multiplier's width.
                let size = term_lo.abs().max(term_hi.abs());
                if size * (h - l) <= ((&sum_hi - &sum_lo) << bits) {
                    (bits < MAX_BITS).then_some(())?;
                    bits = (2 * bits).min(MAX_BITS);
                    continue 'precision;
                }
            }
        }
        return None;
    }
}
