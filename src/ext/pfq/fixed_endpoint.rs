//! Enclose a cancelling series when double-double precision is exhausted.
use core::cell::OnceCell;
use core::f64::consts::LOG2_E;
use core::iter::{successors, zip};
use core::{iter, mem};

use num_bigint::{BigInt, Sign};
use num_traits::{One, Signed};

use super::series::{UNITY_LAST_PREFIX, pfq_ratio, pfq_ratio_bound, pfq_ratio_bound_log};
use super::{
    Estimate, PFQ_DD_MAXITER, PFQ_MAXITER, entire_cancellation, hyp3f2_endpoint::N, pfq_settled,
};
use crate::consts::MIN_SUBNORMAL_EXP;
use crate::ext::fixed::{pair, to_f64};
use crate::utils::pow2;

const FIT_BITS: u32 = 2 * f64::MANTISSA_DIGITS;
const MAX_BITS: i32 = f64::MANTISSA_DIGITS.cast_signed() - MIN_SUBNORMAL_EXP;
// Bound on a tail summed in pairs with norm ratio below 15/16, in units of its first pair: 2
// (15/16)/(1-15/16)
const PAIRED_TAIL: u32 = 30;
// Charge ratio construction and term steps across all grids. The ratio degree bounds the tail fit,
// and the degree and check count bound the coefficient shifts.
pub(super) const MAX_BIT_STEPS: u64 = 1 << 26;
// As in ENDPOINT_ORDER, each inverse power at N contributes log2(N) nominal bits.
const TAIL_POWER: usize = FIT_BITS.div_ceil(N.ilog2()) as usize - 1;

// For large parameters the D/k² term of the ratio can dominate the corrections to h(k). Its j-fold
// contribution relative to the leading term is (D/k)^j / ((s+1)...(s+j)) for excess s. At k >= |D|
// this is at most 1/j!. Fit through the first j with j! >= 2^FIT_BITS, or k^(1-j). The exact defect
// still decides whether the fit suffices.
const LONG_TAIL_POWER: usize = {
    let (mut j, mut factorial) = (1, 1_u128);
    while factorial < 1 << FIT_BITS {
        j += 1;
        factorial *= j as u128;
    }
    j - 1
};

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

/// Unlike in xsf, tabulate the term ratio polynomials at successive integers. After degree + 1
/// values the highest backward difference is constant, so each step needs only additions.
pub(super) fn polynomial_values(c: &[BigInt]) -> impl FnMut() -> BigInt {
    let mut diffs = Vec::with_capacity(c.len());
    move || {
        if diffs.len() < c.len() {
            let mut v = eval_at(c, diffs.len() as u32);
            for d in &mut diffs {
                mem::swap(d, &mut v);
                v = &*d - v;
            }
            diffs.push(v);
        } else {
            for i in (1..diffs.len()).rev() {
                let (lo, hi) = diffs.split_at_mut(i);
                lo[i - 1] += &hi[0];
            }
        }
        diffs[0].clone()
    }
}

// Coefficients in x = k-n, by synthetic division at n.
pub(super) fn shift_origin(c: &[BigInt], n: i32) -> Vec<BigInt> {
    let mut c = c.to_vec();
    for i in 1..c.len() {
        for j in (i..c.len()).rev() {
            c[j - 1] = &c[j - 1] + &c[j] * n;
        }
    }
    c
}

/// h(k) = P(k)/(2^FIT_BITS k^power). Fit h(k) - A(k)/B(k) h(k+1) to 1 in descending powers of k,
/// retaining the exact numerator of the defect for these rounded coefficients.
fn tail_model(
    a: &[BigInt],
    b: &[BigInt],
    power: usize,
) -> Option<impl Fn(u32, i32) -> Option<(BigInt, BigInt)>> {
    let one = BigInt::one();
    let basis = |c: &[BigInt], zeros: usize, ones: usize| {
        let mut v = c.to_vec();
        for _ in 0..ones {
            mul_linear(&mut v, &one, &one);
        }
        iter::repeat_n(BigInt::ZERO, zeros)
            .chain(v)
            .collect::<Vec<_>>()
    };
    let lower = basis(b, 0, power);
    let q = basis(&lower, power, 0);
    let mut defect = vec![BigInt::ZERO; q.len()];
    let mut p = vec![BigInt::ZERO; power + 2];
    // Clear denominators with Q = B(k) k^power (k+1)^power. The leading powers of the two basis
    // polynomials cancel, leaving the coefficient at degree d.
    for i in (0..p.len()).rev() {
        let d = a.len() + power + i - 2;
        let (l, r) = (basis(&lower, i, 0), basis(a, power, i));
        let lead = &l[d] - &r[d]; // proportional to excess + power + 1 - i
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
        let den = BigInt::from(n).pow(power as u32);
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
pub(super) fn polynomials(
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

/// Sum Y_j = θ^j F at -s/4. Each θ multiplies t_n by n (DLMF 16.2.1, 16.3.1).
fn taylor_seed(
    a: &[f64],
    b: &[f64],
    num: &[BigInt],
    den: &[BigInt],
    s: i32,
    bits: i32,
) -> Option<(Vec<BigInt>, BigInt)> {
    let (p, q) = (a.len(), b.len());
    let mut y = vec![BigInt::ZERO; p];
    let (mut num, mut den) = (polynomial_values(num), polynomial_values(den));
    let (mut t, mut radius, mut err) = (BigInt::ONE << bits, BigInt::ZERO, BigInt::ZERO);
    let mut n = 0;
    while n < PFQ_MAXITER && t.magnitude() > radius.magnitude() {
        y[0] += &t;
        let mut v = t.clone();
        for s in &mut y[1..] {
            v *= n;
            *s += &v;
        }
        err += &radius;
        let u = num() * -s;
        let d = den() * 4_u32;
        t = t * &u / &d;
        // One grid unit each for truncating the term and its propagated radius.
        radius = radius * u.abs() / d.abs() + 2;
        n += 1;
    }
    // Bound each alternating tail by its first term since (n/(n+1))^q >= 1-q/n.
    let k = f64::from(n);
    let rho = pfq_ratio_bound(a, b, -f64::from(s) / 4.0, k);
    (rho <= (1.0 - q as f64 / k).next_down()).then_some(())?;
    Some((y, (err + radius + t.abs()) * BigInt::from(n).pow(q as u32)))
}

/// log2 of the error of `taylor_seed` in grid units, by its radius recurrence in f64, which does
/// not depend on the grid except through the number of terms
fn seed_error_bits(a: &[f64], b: &[f64], s: i32, bits: i32) -> f64 {
    // The term is 2^(log_t + bits) grid units. Scale the radius and its sum by 2^-shift, beyond
    // which the two grid units per term are negligible.
    let (mut log_t, mut radius, mut sum, mut shift) = (0.0, 0.0_f64, 0.0, 0);
    let (mut n, scale) = (0, pow2(f64::MAX_EXP / 2));
    while n < PFQ_MAXITER && log_t + f64::from(bits - shift) > radius.log2() {
        sum += radius;
        let rho = f64::from(s) / 4.0 * pfq_ratio::<f64>(a, b, f64::from(n), false).abs();
        log_t += rho.log2();
        radius = radius * rho + if shift == 0 { 2.0 } else { 0.0 };
        if radius > scale {
            (radius, sum, shift) = (radius / scale, sum / scale, shift + f64::MAX_EXP / 2);
        }
        n += 1;
    }
    (sum + 2.0 * radius).log2() + f64::from(shift) + b.len() as f64 * f64::from(n).log2()
}

/// Continue Y_j = θ^j F in z from -3/4 or in 1/z from z = -1/2.
#[cold]
#[inline(never)]
pub(super) fn taylor(a: &[f64], b: &[f64], z: f64) -> Option<Estimate> {
    let (p, q) = (a.len(), b.len());
    (p == q + 1 && (3..=8).contains(&p) && z <= -0.75).then_some(())?;
    if let Some(y) = super::asymptotic::inverse_3f2(a, b, z) {
        return Some(y);
    }
    taylor_from(a, b, z, z < -1.125).or_else(|| {
        // At -1 the last seed term at -3/4 can still dwarf the result. Retry from -1/2, where each
        // term gains log2(3/2) more bits of decay, and continue in two steps in 1/z.
        (z == -1.0).then_some(())?;
        taylor_from(a, b, z, true)
    })
}

/// Take steps in 1/z from -1/2 if `inverse`, otherwise one step in z from -3/4.
fn taylor_from(a: &[f64], b: &[f64], z: f64, inverse: bool) -> Option<Estimate> {
    let (p, q) = (a.len(), b.len());
    // In max_j |Y_j|/L^j both companion matrices have norm <= L. Their last rows are bounded by L
    // times prod(1+|root|/L)-1, with sum |root|/L at most 2/3 up to rounding, below ln 2.
    let size = |v: &[f64]| v.iter().map(Signed::abs).sum::<f64>();
    let l = (1.5 * size(a).max(size(b) + q as f64)).ceil() as u32;
    (l <= PFQ_MAXITER / 6).then_some(())?;
    let (s, max_bits, end) = if inverse {
        // From -c/d = -(3/2)^i / 2, a third of the distance to 1/z = 0 reaches -3c/(2d). Keep c in
        // one u32 and the comparison exact.
        let end = (0..=u32::MAX.ilog(3))
            .find(|&i| -z * f64::from(4 << i) <= 3.0 * f64::from(3_u32.pow(i)))?;
        // Budget L bits per doubling (growth like |z|^L) plus L for the seed. At -1/2 we gain one
        // bit per term asymptotically. Reserve half the terms for cancellation.
        let growth = (f64::from(l) * (-4.0 * z).log2()).ceil() as i32;
        (2, (MAX_BITS + growth).min(PFQ_MAXITER.cast_signed() / 2), end)
    } else {
        (3, MAX_BITS + f64::MAX_EXP, 0)
    };
    let mut remaining = MAX_BIT_STEPS;
    let (num, seed_den) = polynomials(a, b, 1.0, &mut remaining)?;
    let den = shift_origin(&seed_den, -1);
    let scale = &num[p];
    // Tighten L before repeated propagation by testing the two last rows exactly.
    let l = if inverse {
        let rows = [&num, &den].map(|v| v[..p].iter().map(Signed::abs).collect::<Vec<_>>());
        (1..=l).find(|&r| {
            let limit = scale * BigInt::from(r).pow(p as u32);
            rows.iter().all(|row| eval_at(row, r) <= limit)
        })?
    } else {
        l
    };
    let dot = |c: &[BigInt], v: &[BigInt]| zip(c, v).map(|(a, b)| a * b).sum::<BigInt>();
    let (start, matrix, sign) = if inverse {
        (2 * l, &den, -1_i32)
    } else {
        (6 * l, &num, 1)
    };
    // Step i continues from -(c+x)/d to -c/(d-x) in z (or from -3/4 to z), with radius ratio r and
    // x = u/v, also in f64.
    let params = |i: u32| {
        if inverse {
            let (c, d) = (3_u32.pow(i), 2_u32 << i);
            let (u, v, x) = if i == end {
                let (n, t, _) = pair(-z, 1.0);
                (&n * d - t * c, n, f64::from(d) + f64::from(c) / z)
            } else {
                (BigInt::from(d), BigInt::from(3), f64::from(d) / 3.0)
            };
            (c, d, d, u, v, x)
        } else {
            // The subtraction in x = u/v is exact by Sterbenz.
            let x = -4.0 * z - 3.0;
            let (u, v, _) = pair(x, 1.0);
            (3, 4, 3, u, v, x)
        }
    };
    let chain = |bits: i32| {
        let (mut y, mut err) = taylor_seed(a, b, &num, &seed_den, s, bits)?;
        if inverse {
            // Every step but the last sums the terms k <= 2L, with radius ratios at least
            // (L+k)/(3(k+1)). As (3/2)^12 > 2^7, the radius grows by at least (3/2)^L/2 >=
            // 2^(7L/12-1) per step. Give up once the final radius must exceed
            // 2^(MAX_EXP-MANTISSA_DIGITS-1), the largest half-spacing of f64.
            let gain = u64::from(end * (7 * l / 12).saturating_sub(1));
            let limit = bits + f64::MAX_EXP - f64::MANTISSA_DIGITS.cast_signed();
            (err.bits() + gain <= u64::from(limit.cast_unsigned())).then_some(())?;
        }
        'chain: for i in 0..=end {
            // DLMF 16.8.3 with companion matrices A, B of num(θ), den(θ-1) and x = u/v gives
            //   (c+x)(c+d+x) Y' = ((c+x)A+dB) Y for z = -(c+x)/d,
            //   (d-x)(c+d-x) Y' = (cA+(d-x)B) Y for z = -c/(d-x).
            let (c, d, r, u, v, _) = params(i);
            let m: Vec<_> = zip(&num, &den).map(|(a, b)| a * c + b * d).collect();
            let w = &v * (c + d);
            let h = &v * (c + d + r);
            let denom = &v * &w * r;
            let step = &u * sign;
            let mut prev = vec![BigInt::ZERO; p];
            let mut sum = prev.clone();
            let (mut prev_err, mut err_sum) = (BigInt::ZERO, BigInt::ZERO);
            for k in 0..PFQ_MAXITER {
                for (s, t) in zip(&mut sum, &y) {
                    *s += t;
                }
                err_sum += &err;
                // For x <= d/3 and d/(c+d) <= 2/3 the norms sum to at most (11L+17k)/(27(k+1)),
                // below 15/16 for k >= 2L. At -3/4 use (1.5(7L+10k)+2.25(L+k))/(21(k+1)) for k >=
                // 6L.
                if k >= start {
                    let mag = y.iter().chain(&prev).map(Signed::abs).max()?;
                    let bound = &err_sum + (&mag + (&err).max(&prev_err)) * PAIRED_TAIL;
                    if i == end {
                        let lo = to_f64(&(&sum[0] - &bound), bits)?;
                        if lo.is_normal() && lo == to_f64(&(&sum[0] + &bound), bits)? {
                            return Some(Estimate::new(lo, f64::EPSILON));
                        }
                        // Leave a coarser grid once its accumulated error dominates.
                        (bits == max_bits || mag > err_sum).then_some(())?;
                    } else if mag <= err_sum {
                        // Carry the enclosure once the accumulated error dominates.
                        (y, err) = (sum, bound);
                        continue 'chain;
                    }
                }
                // One grid unit for truncating the propagated radius and one for the new
                // coefficient.
                let d = &denom * (k + 1);
                let hk = &h * k;
                let r = &u * ((&w * l + &hk) * &err + &u * (l + k) * &prev_err) / &d + 2;
                (prev_err, err) = (err, r);
                let hk = hk * sign;
                let last = -(&v * dot(&m, &y) + &step * dot(matrix, &prev));
                for j in 0..p {
                    let diagonal = &hk * &y[j] + &u * k.saturating_sub(1) * &prev[j];
                    prev[j] = if j < q {
                        &u * (&w * &y[j + 1] + &step * &prev[j + 1] - diagonal) / &d
                    } else {
                        &u * (&last - diagonal * scale) / (&d * scale)
                    };
                }
                mem::swap(&mut y, &mut prev);
            }
            break;
        }
        None
    };
    // The finest grid covers results down to the least subnormal. As the radii in grid units do not
    // depend on the grid, predict the accumulated one by their recurrences in f64, each step's
    // normalized to its incoming radius, and first try a grid with 2 * MANTISSA_DIGITS more bits.
    let carried: f64 = (0..=end)
        .map(|i| {
            let (c, d, r, _, _, x) = params(i);
            let (c, d, r) = (f64::from(c), f64::from(d), f64::from(r));
            let (l, (mut e, mut prev, mut sum)) = (f64::from(l), (1.0, 0.0, 0.0_f64));
            for k in 0..PFQ_MAXITER {
                sum += e;
                if k >= start && e < f64::EPSILON * sum {
                    break;
                }
                let k = f64::from(k);
                let next = x * (((c + d) * l + (c + d + r) * k) * e + x * (l + k) * prev);
                (prev, e) = (e, next / ((c + d) * r * (k + 1.0)));
            }
            // A carried bound is at most PAIRED_TAIL + 1 times the accumulated radius.
            let carry = if i == end { 1 } else { PAIRED_TAIL + 1 };
            (f64::from(carry) * sum).log2()
        })
        .sum();
    let first = seed_error_bits(a, b, s, max_bits) + carried + f64::from(FIT_BITS);
    (first < f64::from(max_bits))
        .then(|| chain(first.ceil() as i32))
        .flatten()
        .or_else(|| chain(max_bits))
}

/// Fixed-point series for p = q + 1 at -1 < z <= 1 or p <= q. Sort descending off unity.
#[cold]
#[inline(never)]
pub(super) fn estimate(a: &[f64], b: &[f64], z: f64) -> Option<Estimate> {
    let settled = pfq_settled(a, b).ceil().max(1.0) as u32;
    (settled <= PFQ_DD_MAXITER).then_some(())?;
    let mut remaining = MAX_BIT_STEPS;
    let (num, mut den) = polynomials(a, b, z, &mut remaining)?;
    let entire = a.len() <= b.len();
    let ratio = |n: u32| {
        let n = f64::from(n);
        if entire {
            // Require at least one bit of decay per term.
            (pfq_ratio_bound(a, b, z, n) <= 0.5).then_some(0.5)
        } else {
            Some(pfq_ratio_bound_log(a, b, z, n)).filter(|&rho| rho < 1.0)
        }
    };
    // For an alternating tail (DLMF 16.2.1), require decay by halfway through the full dyadic
    // prefix and budget one bit of cancellation per remaining term.
    let (decay_at, last, max_bits, lost) = if entire && z < 0.0 {
        let last = 1_u32 << PFQ_MAXITER.ilog2();
        // Start on a grid that resolves the expected cancellation of an alternating series.
        let lost = entire_cancellation(a.len(), b.len(), z) * LOG2_E;
        (last / 2, last, last.cast_signed() / 2, lost)
    } else {
        let last = 1 << PFQ_DD_MAXITER.ilog2();
        (last, last, MAX_BITS, 0.0)
    };
    let first = (f64::from(FIT_BITS) + lost).min(f64::from(max_bits)).ceil() as i32;
    let (model, last) = if entire {
        (settled <= decay_at).then_some(())?;
        ratio(decay_at)?;
        // The factorial has no matching numerator factor (DLMF 16.2.1).
        mul_linear(&mut den, &BigInt::one(), &BigInt::one());
        (None, last)
    } else if z == 1.0 {
        (Some(tail_model(&num, &den, TAIL_POWER)?), UNITY_LAST_PREFIX)
    } else {
        let last = 1 << PFQ_MAXITER.ilog2();
        // For z < 0, leave a series that decays late to the faster accelerated sum.
        let decay_at = if z > 0.0 { last } else { PFQ_DD_MAXITER / 2 };
        ratio(settled.max(decay_at))?;
        (None, last)
    };
    let extended = OnceCell::new();
    let tail = |n, bits: i32| {
        if let Some(model) = &model {
            // Keep the cheaper fit for short prefixes. From the first endpoint checkpoint N, reuse
            // the higher-order fit across longer prefixes and precision retries.
            if n >= N {
                let fit = extended.get_or_init(|| tail_model(&num, &den, LONG_TAIL_POWER));
                return fit.as_ref()?(n, bits);
            }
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
    let grids = successors(Some(first), |&bits| {
        if bits < max_bits {
            Some((2 * bits).min(max_bits))
        } else {
            // For p = q + 1 and z > 0, refine beyond `max_bits` until the bit steps run out.
            (!entire && z > 0.0).then_some(2 * bits)
        }
    });
    'precision: for bits in grids {
        let (mut num, mut den) = (polynomial_values(&num), polynomial_values(&den));
        let one = BigInt::one() << bits;
        let (mut term_lo, mut term_hi) = (one.clone(), one);
        let (mut sum_lo, mut sum_hi) = (BigInt::ZERO, BigInt::ZERO);
        // At the tail check, [sum_lo, sum_hi] encloses the prefix before t_n
        // and [term_lo, term_hi] encloses t_n.
        for n in 1..=last {
            sum_lo += &term_lo;
            sum_hi += &term_hi;
            let (u, v) = (num(), den());
            let width = [&term_lo, &term_hi, &sum_lo, &sum_hi, &u, &v].map(BigInt::bits);
            remaining = remaining.checked_sub(width.into_iter().fold(0, u64::max))?;
            if u.sign() != v.sign() {
                mem::swap(&mut term_lo, &mut term_hi);
            }
            // Integer division truncates toward zero. Widen by one grid unit on either side.
            term_lo = term_lo * &u / &v - 1;
            term_hi = term_hi * u / v + 1;
            if n < settled || (n != settled && !n.is_power_of_two()) {
                continue;
            }
            // At unity all subsequent ratios are nonnegative. Once the term interval contains zero,
            // every later prefix encloses this one, even if the terms grow again. Refine now if the
            // prefix through t_n already spans two rounding bins.
            if z == 1.0
                && !term_lo.is_positive()
                && !term_hi.is_negative()
                && to_f64(&(&sum_lo + &term_lo), bits)? != to_f64(&(&sum_hi + &term_hi), bits)?
            {
                continue 'precision;
            }
            if let Some((l, h)) = tail(n, bits) {
                let lo_factor = if term_lo.is_negative() { &h } else { &l };
                let hi_factor = if term_hi.is_negative() { &l } else { &h };
                let lower = &sum_lo + ((&term_lo * lo_factor) >> bits);
                let upper = &sum_hi + ((&term_hi * hi_factor) >> bits) + 1;
                let y = to_f64(&lower, bits)?;
                if (y.is_normal() || y.is_infinite()) && y == to_f64(&upper, bits)? {
                    return Some(Estimate::new(y, f64::EPSILON));
                }
                // Refine the grid once prefix uncertainty dominates the tail multiplier's width.
                let size = term_lo.abs().max(term_hi.abs());
                if size * (h - l) <= ((&sum_hi - &sum_lo) << bits) {
                    continue 'precision;
                }
            }
        }
        break;
    }
    None
}

#[cfg(test)]
mod tests {
    use super::taylor;

    #[test]
    fn test_taylor_limits() {
        // The next centre's numerator would exceed u32.
        assert!(taylor(&[1.0; 3], &[-10.5; 2], -2500.0).is_none());
        // The seed runs out of precision before settlement, or 6L exceeds the work limit.
        assert!(taylor(&[1e-300; 3], &[-5.5; 2], -1.0).is_none());
        assert!(taylor(&[400.5; 3], &[-90.5; 2], -1.0).is_none());
        // (1+θ/3)(1+θ/1.25)(1-z)^(-2) vanishes at -1 (DLMF 16.2.1).
        assert!(taylor(&[2.0, 4.0, 2.25], &[3.0, 1.25], -1.0).is_none());
    }
}
