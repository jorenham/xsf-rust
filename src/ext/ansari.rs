use core::f64::consts::{LN_2, PI};
use std::collections::BTreeMap;

use num_bigint::{BigInt, BigUint};
use num_traits::NumAssignRef;

use super::rank_distribution::{EXACT_WORK_LIMIT, binomial_bit_bound, exact_ratio, rounded_div};
use crate::utils::{gcd, pow2};
use crate::xsf::c64::{C64, c64};
use crate::{cexpm1, comb, ndtr};

/// Largest sample size whose partition table, m + 1 periods for each of m parts, fits the exact
/// work budget (checked in the tests).
const MAX_PARTS: u64 = 10;

/// Prefix lengths of the rows without and with the odd singleton, on the shorter side of the
/// support, and whether that side is the complement of the requested tail.
fn subset_lengths(
    h: u64,
    m: u64,
    odd: u64,
    left: u64,
    right: u64,
    upper: bool,
) -> (u64, u64, bool) {
    let reflect = left > right;
    let len = left.min(right) + 1;
    let r = m.div_ceil(2);
    // The odd singleton replaces the last score in a minimum subset.
    let (without, with) = match (odd, reflect) {
        (0, _) => (len, 0),
        (_, false) => (len, len.saturating_sub(h + 1 - r)),
        (_, true) => (len.saturating_sub(r), len),
    };
    (without, with, upper ^ reflect)
}

/// Sum the k smallest scores in the paired rank sequence.
fn min_score(k: u64) -> u64 {
    k.div_ceil(2) * (k / 2 + 1)
}

/// Evaluate a tail at the integer cutoff, using the smaller sample.
fn tail(m: i32, n: i32, w: f64, mut upper: bool) -> f64 {
    if m < 1 || n < 1 || w.is_nan() {
        return f64::NAN;
    }

    let (mut m, mut n) = (m as u64, n as u64);
    let s = m + n;
    let h = s / 2;
    let odd = s % 2;
    let total = min_score(s);
    let mut lo = min_score(m);
    let mut hi = total - min_score(n);
    let mut w = w.floor() as u64;
    if w < lo || w >= hi {
        return f64::from(u8::from((w < lo) == upper));
    }

    // The two sample scores sum to total.
    if m > n {
        core::mem::swap(&mut m, &mut n);
        w = total - w - 1;
        (lo, hi) = (total - hi, total - lo);
        upper = !upper;
    }
    if m <= 2 {
        let count = if m == 1 {
            u128::from(2 * w)
        } else {
            two_sample_count(h, odd, w - m)
        };
        let denom = comb(u128::from(s), u128::from(m));
        return exact_ratio(if upper { denom - count } else { count }, denom);
    }

    let (left, right) = (w - lo, hi - w - 1);
    let bits = binomial_bit_bound(s, m);
    // The numerator sums at most four coefficient terms before subtraction.
    let fixed = bits + 2 <= u64::from(u128::BITS);
    let words = if fixed { 1 } else { bits.div_ceil(64) };
    // Size-only dispatch keeps one distribution across the support.
    let slots = (hi - lo).div_ceil(2);
    let dp = slots <= EXACT_WORK_LIMIT / words / m;
    let (without, with, complement) = subset_lengths(h, m, odd, left, right, upper);
    if dp && fixed {
        let (without, with) = (without as usize, with as usize);
        let (count, denom) = if bits + 2 <= u64::from(u64::BITS) {
            (u128::from(exact_count::<u64>(h, m, without, with)), u128::from(comb(s, m)))
        } else {
            (exact_count::<u128>(h, m, without, with), comb(u128::from(s), u128::from(m)))
        };
        return exact_ratio(if complement { denom - count } else { count }, denom);
    }
    if dp || m <= MAX_PARTS {
        let count = if dp {
            exact_count::<BigUint>(h, m, without as usize, with as usize)
        } else {
            partition_count(h, m, without, with)
        };
        let denom = comb(BigUint::from(s), BigUint::from(m));
        return rounded_div(if complement { &denom - count } else { count }, &denom);
    }

    // Reflection of paired scores exchanges the tails at the midpoint.
    if odd == 0 && left == right {
        return 0.5;
    }
    // Estimate work at the central half-period mn/4 with one odd mode per h + 1 scores.
    if m * slots.div_ceil(h + 1) <= EXACT_WORK_LIMIT {
        let p = fourier_tail(s, m, without, with, left.max(right) + 1, bits);
        return if complement { 1.0 - p } else { p };
    }

    // Midpoint correction with the untied Ansari-Bradley mean and variance.
    let sf = s as f64;
    let var = if odd == 0 {
        (sf + 2.0) * (sf - 2.0) / (sf - 1.0)
    } else {
        (sf + 1.0) * (1.0 + 3.0 / (sf * sf))
    } * (m * n) as f64
        / 48.0;
    let delta = i128::from(s) * i128::from(2 * w + 1) - 2 * i128::from(m) * i128::from(total);
    let z = delta as f64 / (2.0 * sf * var.sqrt());
    let a = (-excess_kurtosis(m as f64, sf, h as f64, odd as f64) / 24.0).clamp(0.0, 1.0 / 3.0);
    // The fourth-cumulant quantile correction has derivative 1 - 3*a + 3*a*z^2.
    let p = ndtr(-z.abs() * (1.0 + a * (z * z - 3.0)));
    if (z > 0.0) ^ upper { 1.0 - p } else { p }
}

/// Approximate saddlepoint for two equal selections from 1..=h (q-binomial, DLMF 26.9.4).
fn fourier_tilt(h: u64, m: u64, mid: f64) -> f64 {
    // Bisect t*mid in [0, m]; a unit error costs at most a factor e in the radial weight.
    let (mut lo, mut hi) = (0.0, m as f64);
    while hi - lo > 1.0 {
        let x = (lo + hi) / 2.0;
        let term = |j: u64| j as f64 / (x * j as f64 / mid).exp_m1();
        let mean = (1..=m / 2).map(|j| term(j) - term(h + 1 - j)).sum::<f64>();
        if 2.0 * mean > mid {
            lo = x;
        } else {
            hi = x;
        }
    }
    (lo + hi) / (2.0 * mid)
}

/// Half-angle beyond which Cauchy's bound on both normalized subset rows is at most eps.
fn fourier_cutoff(m: u64, t: f64, ratio: f64, log_count: f64) -> f64 {
    // At the modal radius the sum is at most 3 sqrt(m) times the peak (Newton and DLMF 5.6.1).
    let budget = 0.5 * (log_count - (3.0 * (m as f64).sqrt()).ln()) + f64::EPSILON.ln();
    // Shrink the radius for sparse selections to minimize peak / (budget - m*shrink).
    let shrink = (budget / m as f64 - 1.0).max(0.0);
    let peak = (2.0 * (t * (m.div_ceil(2) - 1) as f64 - shrink).exp() / ratio.sqrt()).min(1.0);
    (peak / budget.min(m as f64).max(peak)).asin()
}

/// Clenshaw sum (cf. DLMF 3.11.15) of the two subset-count rows in `exact_count`.
fn subset_mode(
    h: usize,
    log_q: C64,
    ratios: &[f64],
    powers: &mut [C64],
    [mut current, mut previous]: [C64; 2],
) -> C64 {
    let m = ratios.len() - 1;
    let dq = cexpm1(log_q);
    // Advance q^j - 1 without subtracting nearly equal powers at low frequencies.
    let advance = |x: C64| x + (1.0 + x) * dq;
    for j in 1..=m {
        powers[j] = advance(powers[j - 1]);
    }
    let mut first = cexpm1(log_q * (h + 1 - m) as f64);
    let mut second = cexpm1(log_q * (2 * h + 2 - m) as f64);
    for j in (1..=m).rev() {
        let divisor = powers[j];
        let factor = current * (divisor.conj() / (divisor.norm_sqr() * ratios[j]));
        current = previous + 2.0 * (1.0 + powers[j / 2]) * first * factor;
        previous = second * factor / ratios[j - 1];
        first = advance(first);
        second = advance(second);
    }
    // The geometric series sums the coefficients through the cutoff.
    -current / dq
}

/// Invert the indicator's square-wave Fourier series on a tilted circle (DLMF 1.9.31).
fn fourier_tail(s: u64, m: u64, without: u64, with: u64, span: u64, bits: u64) -> f64 {
    // Leave room for a subnormal tail while accumulating the radial weight.
    const SCALE: f64 = pow2(f64::MAX_EXP / 2);
    let h = s / 2;
    let k = without.max(with) - 1;
    let t = fourier_tilt(h, m, k as f64 + 0.5);
    // Shorten the half-period only if the first alias weighs less than eps / C(s, m).
    let alias_limit = (bits as f64 * LN_2 - f64::EPSILON.ln()) / t;
    let half_period = (alias_limit.ceil() as u64).clamp(k + 1, span);
    let step = PI / half_period as f64;

    // Shift row j of prod(1 + x q^i)^2 to its minimum score as in exact_count (DLMF 17.2.35).
    // Positive ratios F_j(r)/F_(j-1)(r) at r = exp(-t) keep |F_j(q)/F_j(r)| <= 1.
    let mut ratios = vec![1.0; m as usize + 1];
    let mut log_count = 0.0;
    let mut weight = SCALE;
    let radial = (t * k as f64 / m as f64).exp();
    let diff = |i: u64| (-t * i as f64).exp_m1();
    for j in 1..=m {
        let first = 2.0 * (-t * (j / 2) as f64).exp() * diff(h + 1 - j);
        let second = diff(2 * h + 2 - j) / ratios[j as usize - 1];
        let ratio = (first + second) / diff(j);
        ratios[j as usize] = ratio;
        log_count += ratio.ln();
        weight *= ratio * j as f64 / (s + 1 - j) as f64 * radial;
    }
    if weight == 0.0 {
        return 0.0;
    }
    let ratio = ratios[m as usize];
    if s % 2 == 1 {
        log_count -= ratio.ln().max(0.0);
    }
    let cutoff = fourier_cutoff(m, t, ratio, log_count);
    let modes = ((cutoff / step).ceil() as u64).min(half_period.div_ceil(2));

    // Pair conjugate odd harmonics of the square wave, except the real mode at pi.
    let mut powers = vec![C64::ZERO; m as usize + 1];
    let mut sum = 0.0;
    for i in 0..modes {
        let theta = (2 * i + 1) as f64 * step;
        let log_q = c64(-t, theta);
        let shift = |len| (log_q * ((k + 1 - len) as f64)).exp();
        let singleton = if s % 2 == 1 {
            shift(with) / ratio
        } else {
            C64::ZERO
        };
        let rows = [shift(without), singleton];
        let mode = subset_mode(h as usize, log_q, &ratios, &mut powers, rows);
        let pair = if 2 * i + 1 == half_period { 1.0 } else { 2.0 };
        sum += pair * (mode * C64::cis(-theta * k as f64)).re;
    }
    // Sum the alternating aliases of the constant CDF beyond the support.
    let alias = (-t * half_period as f64).exp();
    sum / half_period as f64 * weight / SCALE + alias / (1.0 + alias)
}

/// Standardized fourth cumulant of a sum sampled without replacement.
fn excess_kurtosis(m: f64, s: f64, h: f64, odd: f64) -> f64 {
    // Central moments of a discrete uniform, shifted for the odd singleton.
    let v = (h * h - 1.0) / 12.0;
    let d = (h + 1.0) / 2.0;
    let a = odd * d / s;
    let m2 = 2.0 * h * (v + a * a) + odd * (d - a).powi(2);
    let m4 = 2.0 * h * (v * ((3.0 * h * h - 7.0) / 20.0 + 6.0 * a * a) + a.powi(4))
        + odd * (d - a).powi(4);

    // Inclusion probabilities for one through four distinct ranks.
    let p1 = m / s;
    let p2 = p1 * (m - 1.0) / (s - 1.0);
    let p3 = p2 * (m - 2.0) / (s - 2.0);
    let p4 = p3 * (m - 3.0) / (s - 3.0);
    // Expand the fourth power by partitions of four sampled indices.
    let e4 = (p1 - 7.0 * p2 + 12.0 * p3 - 6.0 * p4) * (m4 / (m2 * m2)) + 3.0 * (p2 - 2.0 * p3 + p4);
    e4 / (p1 - p2).powi(2) - 3.0
}

/// Count pairs by inclusion-exclusion on ordered scores, then remove self-pairs.
fn two_sample_count(h: u64, odd: u64, k: u64) -> u128 {
    let (h, k) = (i128::from(h), i128::from(k));
    let triangle = |j: i128| {
        let j = (j + 1).max(0);
        j * (j + 1) / 2
    };
    (2 * (triangle(k) - 2 * triangle(k - h) + triangle(k - 2 * h)) - (k / 2 + 1).min(h)
        + i128::from(2 * odd) * (k - h + 1).clamp(0, h)) as u128
}

/// Sum coefficient prefixes for subsets without and with the odd singleton.
fn exact_count<T: Clone + NumAssignRef>(h: u64, m: u64, without: usize, with: usize) -> T {
    let len = without.max(with);
    let mut rows = [vec![T::zero(); len], vec![T::zero(); len], vec![T::zero(); len]];
    rows[1][0] = T::one();
    for j in 1..=m as usize {
        let [prev2, prev, row] = &mut rows;
        // (1-q^j) F_j = 2(q^(j-1)-q^h) F_(j-1) + (q^(j-2)-q^(2h)) F_(j-2).
        // Each row starts at its own minimum score.
        let a = j / 2;
        let c = a + h as usize - j + 1;
        let d = 2 + 2 * h as usize - j;
        let degree = j * (h as usize - 1) - 2 * (min_score(j as u64) as usize - j);
        let half = (degree / 2).min(len - 1);
        for i in 0..=half {
            let (lo, hi) = row.split_at_mut(i);
            let x = &mut hi[0];
            x.clone_from(&prev2[i]);
            if let Some(v) = prev.get(i.wrapping_sub(a)) {
                *x += v;
                *x += v;
            }
            if let Some(v) = lo.get(i.wrapping_sub(j)) {
                *x += v;
            }
            if let Some(v) = prev.get(i.wrapping_sub(c)) {
                *x -= v;
                *x -= v;
            }
            if let Some(v) = prev2.get(i.wrapping_sub(d)) {
                *x -= v;
            }
        }
        // The paired scores are invariant under reflection.
        let last = degree.min(len - 1);
        let (lo, hi) = row[..=last].split_at_mut(half + 1);
        for (i, dst) in (half + 1..=last).zip(hi) {
            dst.clone_from(&lo[degree - i]);
        }
        rows.rotate_left(1);
    }
    rows[1][..without]
        .iter()
        .chain(&rows[0][..with])
        .fold(T::zero(), |mut sum, count| {
            sum += count;
            sum
        })
}

/// Least common multiple of 1 through m, the period of partition counts into parts at most m.
fn partition_period(m: u64) -> u64 {
    (2..=m).fold(1, |period, j| period / gcd(period, j) * j)
}

/// Count as `exact_count` does, from the row numerators over (q;q)_m.
fn partition_count(h: u64, m: u64, without: u64, with: u64) -> BigUint {
    type Poly = BTreeMap<u64, i64>;
    let add_product = |mut out: Poly, p: &Poly, factor: [(u64, i64); 2]| {
        for (&e, &c) in p {
            for (f, d) in factor {
                *out.entry(e + f).or_default() += c * d;
            }
        }
        out
    };
    // N_j = (q;q)_j F_j = 2(q^a-q^c) N_(j-1) + (1-q^d)(1-q^(j-1)) N_(j-2), where F_j is the
    // generating function of row j shifted to its minimum score.
    let (mut prev2, mut prev) = (Poly::new(), Poly::from([(0, 1)]));
    for j in 1..=m {
        let (a, c, d) = (j / 2, j / 2 + h + 1 - j, 2 + 2 * h - j);
        let row = add_product(Poly::new(), &prev, [(a, 2), (c, -2)]);
        let older = add_product(Poly::new(), &prev2, [(0, 1), (d, -1)]);
        prev2 = core::mem::replace(&mut prev, add_product(row, &older, [(0, 1), (j - 1, -1)]));
    }
    let singleton = add_product(Poly::new(), &prev2, [(0, 1), (m, -1)]);

    // The table holds the coefficients of 1 / ((1-q)(q;q)_m), the cumulative counts of partitions
    // into parts at most m (DLMF 26.9.5), built from those of 1 / (1-q) by DLMF 26.9.8.
    // Partitions of integers up to y into parts at most m are counted by a polynomial of degree
    // m in y on each residue class mod period, as no pole has order above m + 1, so forward
    // differences extend the table past (m + 1) periods.
    let period = partition_period(m);
    let mut table = vec![1_i128; without.max(with).min((m + 1) * period) as usize];
    for j in 1..=m as usize {
        for y in j..table.len() {
            table[y] += table[y - j];
        }
    }
    let partitions = |y: u64| {
        if y < table.len() as u64 {
            return BigInt::from(table[y as usize]);
        }
        let (r, t) = (y % period, y / period);
        let mut diff: Vec<_> = (0..=m).map(|i| table[(r + i * period) as usize]).collect();
        let (mut sum, mut binom) = (BigInt::ZERO, BigInt::from(1));
        for k in 0..=m.min(t) as usize {
            sum += &binom * diff[0];
            for i in 0..m as usize - k {
                diff[i] = diff[i + 1] - diff[i];
            }
            binom = binom * (t - k as u64) / (k + 1);
        }
        sum
    };
    let count = |numer: &Poly, len: u64| -> BigInt {
        numer
            .iter()
            .filter_map(|(&e, &c)| Some(partitions(len.checked_sub(e + 1)?) * c))
            .sum()
    };
    let total = count(&prev, without) + count(&singleton, with);
    BigUint::try_from(total).expect("subset counts are nonnegative")
}

/// Cumulative distribution function of the Ansari-Bradley $W$ null distribution
///
/// # Definition
///
/// $$ P(W \le w), \qquad W = \sum_{i=1}^{m} \min(R_i, m+n+1-R_i) $$
///
/// where $m$ and $n$ are the first and second sample sizes, respectively, and the $R_i$ are
/// the pooled ranks of the first sample. Both samples are independent draws from a common
/// continuous distribution.
///
/// - Support: integers from $L(m)$ to $L(m+n)-L(n)$, where $L(k)=\lfloor(k+1)^2/4\rfloor$
/// - NaN if $m < 1$, $n < 1$, or $w$ is NaN
/// - Approximate for some sample-size pairs
///
/// # See also
///
/// - [`ansaric`]: Survival function
#[must_use]
pub fn ansari(m: i32, n: i32, w: f64) -> f64 {
    tail(m, n, w, false)
}

/// Survival function of the Ansari-Bradley $W$ null distribution
///
/// # Definition
///
/// $$ P(W > w), \qquad W = \sum_{i=1}^{m} \min(R_i, m+n+1-R_i) $$
///
/// where $m$ and $n$ are the first and second sample sizes, respectively, and the $R_i$ are
/// the pooled ranks of the first sample. Both samples are independent draws from a common
/// continuous distribution.
///
/// - Support: integers from $L(m)$ to $L(m+n)-L(n)$, where $L(k)=\lfloor(k+1)^2/4\rfloor$
/// - NaN if $m < 1$, $n < 1$, or $w$ is NaN
/// - Approximate for some sample-size pairs
///
/// # See also
///
/// - [`ansari`]: Cumulative distribution function
#[must_use]
pub fn ansaric(m: i32, n: i32, w: f64) -> f64 {
    tail(m, n, w, true)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn max_parts_fits_work_limit() {
        let fits = |m: u64| m * (m + 1) * partition_period(m) <= EXACT_WORK_LIMIT;
        assert!(fits(MAX_PARTS) && !fits(MAX_PARTS + 1));
    }
}
