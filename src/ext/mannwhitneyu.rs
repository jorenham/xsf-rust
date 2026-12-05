use core::f64::consts::{FRAC_1_SQRT_2, LN_2};
use core::iter::Sum;

use num_bigint::BigUint;
use num_traits::{Euclid, NumAssignRef, ToPrimitive};

use crate::utils::{MIN_SUBNORMAL_EXP, SQRT_FRAC_2_PI};
use crate::xsf::cephes::dd_real::ldexp_f64;
use crate::xsf::cephes::mul_exp_sq;
use crate::{comb, erfcx, ndtr};

/// Work budget in coefficient slots per factor, including binomial normalization.
const EXACT_WORK_LIMIT: u64 = 600_000;
/// Binary shift of the least positive f64 subnormal.
const SUBNORMAL_SHIFT: u64 = MIN_SUBNORMAL_EXP.unsigned_abs() as u64;

/// Reduce either inclusive tail to the shorter integer tail by symmetry.
fn inclusive_tail(m: i32, n: i32, u: f64, upper: bool) -> f64 {
    if m <= 0 || n <= 0 || u.is_nan() {
        return f64::NAN;
    }

    let (m, n) = (i64::from(m.min(n)), i64::from(m.max(n)));
    let degree = m * n;
    let k = if upper {
        degree.saturating_sub(u.ceil() as i64)
    } else {
        u.floor() as i64
    };
    if k < 0 {
        return 0.0;
    }
    if k >= degree {
        return 1.0;
    }

    let other = degree - k - 1;
    if k == other {
        return 0.5;
    }
    short_tail(m as u64, n as u64, k.min(other) as u64, k > other)
}

/// Evaluate the requested tail using a cutoff on the lower half of the support.
fn short_tail(m: u64, n: u64, k: u64, complement: bool) -> f64 {
    // At most 2^k compositions through k (DLMF 26.11.3), among at least 2^m rank orders.
    if m.saturating_sub(k) > SUBNORMAL_SHIFT + 1 {
        return f64::from(u8::from(complement));
    }

    // C(m+n,m) <= min(2^(m+n), (e*(m+n)/m)^m) by the factorial bound in DLMF 5.6.1.
    let bits = (m + n).min(m * u64::from((n / m + 1).ilog2() + 3));
    let fixed = bits <= u64::from(u128::BITS);
    let exact = |k| exact_tail(m, n, k, fixed, complement);
    if m <= 3 {
        return exact(k);
    }

    let words = if fixed { 1 } else { bits.div_ceil(64) };
    let limit = (EXACT_WORK_LIMIT / words).checked_sub(m).map(|work| {
        // Largest k with min(m, k) * (k + 1) <= work.
        if work >= m * (m + 1) {
            work / m - 1
        } else {
            ((4 * work + 1).isqrt() - 1) / 2
        }
    });
    if limit.is_some_and(|last| k <= last) {
        return exact(k);
    }

    let var12 = (m * n) as f64 * (m + n + 1) as f64;
    let tail = approx_tail(m, n, k, var12);
    let p = if complement { 1.0 - tail } else { tail };
    if let Some(last) = limit {
        // Chernoff bound from coth(x) - 1/x <= x/3 (https://dlmf.nist.gov/4.36.E3).
        let d = (m * n - 2 * last) as f64 / 2.0;
        if tail < (-6.0 * d * d / var12).exp() {
            let anchor = exact(last);
            return if complement {
                p.min(anchor)
            } else {
                p.max(anchor)
            };
        }
    }
    p
}

/// Count the partitions of 0 through k into at most three parts (<https://dlmf.nist.gov/26.9.E3>).
fn three_part_partitions(k: u64) -> u128 {
    let k = u128::from(k);
    ((k + 1) * (k * (2 * k + 19) + 47)).div_ceil(72)
}

/// Normalize the exact count, taking the complement in integer arithmetic.
fn exact_tail(m: u64, n: u64, k: u64, fixed: bool, complement: bool) -> f64 {
    if fixed {
        let count = match m {
            1 => u128::from(k + 1),
            2 => u128::from((k / 2 + 1) * (k.div_ceil(2) + 1)),
            // For k < 3n/2 only single numerator shifts contribute (DLMF 26.9.4).
            3 => (1..=3)
                .filter_map(|i| k.checked_sub(n + i))
                .fold(three_part_partitions(k), |sum, j| sum - three_part_partitions(j)),
            _ => tail_count(m, n, k),
        };
        let denom = comb(u128::from(m + n), u128::from(m));
        let num = if complement { denom - count } else { count };
        if denom <= 1 << f64::MANTISSA_DIGITS {
            return num as f64 / denom as f64;
        }
        return rounded_div(num.into(), &denom.into());
    }
    let count = tail_count::<BigUint>(m, n, k);
    let denom = comb(BigUint::from(m + n), BigUint::from(m));
    rounded_div(if complement { &denom - count } else { count }, &denom)
}

/// Blend the central Edgeworth approximation into the saddlepoint tail.
fn approx_tail(m: u64, n: u64, k: u64, var12: f64) -> f64 {
    let s = (m + n) as f64;
    let mn = (m * n) as f64;
    let d = (m * n - 2 * k - 1) as f64 / 2.0;
    let var = var12 / 12.0;
    let z = -d / var.sqrt();
    // Round the Chernoff underflow cutoff up to a whole standard deviation (DLMF 4.36.3).
    let z_limit = (2.0 * (SUBNORMAL_SHIFT + 1) as f64 * LN_2).sqrt().ceil();
    if z < -z_limit {
        return 0.0;
    }
    let s2 = s * s;
    let mid = k as f64 + 0.5;
    let tilt = || tilted_tail(m, n, mid, d / s, var / s2);
    // Blend over 3 to 4 standard deviations or the outer quarter to eighth of the support.
    let weight = (-3.0 - z).max(2.0 - 8.0 * (mid / mn));
    if weight >= 1.0 {
        return tilt();
    }
    let z2 = z * z;

    // Standardized cumulants over 4! and 6! (Fix-Hodges, https://doi.org/10.1214/aoms/1177728547).
    let a = -(s2 + s - mn) / (20.0 * var12);
    let b =
        (2.0 * (s2 - mn).powi(2) + s * (4.0 * s2 - 5.0 * mn + s - 1.0)) / (210.0 * var12 * var12);

    // Midpoint variance correction in the normal quantile (https://doi.org/10.1214/aos/1176347637).
    let z_adj = z
        * (1.0 - a * (z2 - 3.0) - b * ((z2 - 10.0) * z2 + 15.0)
            + 0.5 * a * a * ((15.0 * z2 - 96.0) * z2 + 105.0)
            + 0.5 / var12);
    let tail = ndtr(z_adj);
    if weight > 0.0 {
        (1.0 - weight) * tail + weight * tilt()
    } else {
        tail
    }
}

/// Fit the saddlepoint of the centered rank sum scaled by m+n.
fn tilted_tail(m: u64, n: u64, mid: f64, target: f64, var0: f64) -> f64 {
    /// Iteration cap for bracketed Newton steps.
    const MAX_ITER: usize = 32;
    /// Relative tolerance on the tilted mean.
    const RTOL: f64 = 1e-12;
    let scale = (m + n) as f64;
    let mut lo = 0.0;
    let mut hi = m as f64 * scale / mid;
    let mut t = (target / var0).min(hi);
    let span = 2.0 * scale;
    let cumulants = |t| tilted_cumulants(m, n, t, span);
    let (mut cgf, mut mean, mut var) = cumulants(t);
    for _ in 0..MAX_ITER {
        let err = mean - target;
        if err.abs() <= RTOL * target {
            break;
        }
        if err < 0.0 {
            lo = t;
        } else {
            hi = t;
        }
        let next = t - err / var;
        t = if next > lo && next < hi {
            next
        } else {
            (lo + hi) / 2.0
        };
        (cgf, mean, var) = cumulants(t);
    }

    // Lugannani-Rice with Daniels' midpoint lattice correction (https://doi.org/10.2307/1403269).
    let w = (2.0 * t.mul_add(target, -cgf)).sqrt();
    let u = span * (t / span).sinh() * var.sqrt();
    let factor = 0.5 * erfcx(w * FRAC_1_SQRT_2) + 0.5 * SQRT_FRAC_2_PI * (1.0 / u - 1.0 / w);
    mul_exp_sq(factor.max(0.0), -0.5, w)
}

/// Log-sinhc sum and derivatives from the centered q-binomial product (DLMF 26.9.4).
fn tilted_cumulants(m: u64, n: u64, t: f64, span: f64) -> (f64, f64, f64) {
    /// Cap the quadrature cost using two nodes per block with the same mean and variance.
    const MAX_BLOCKS: u64 = 256;
    let mut sums = (0.0, 0.0, 0.0);
    let block = m.div_ceil(MAX_BLOCKS) as usize;
    for first in (1..=m).step_by(block) {
        let size = (block as u64).min(m - first + 1) as f64;
        let center = first as f64 + (size - 1.0) / 2.0;
        let spread = ((size * size - 1.0) / 12.0).sqrt();
        let count = if size == 1.0 { 1 } else { 2 };
        let weight = size / count as f64;
        for i in [center - spread, center + spread].into_iter().take(count) {
            let a = (n as f64 + i) / span;
            let b = i / span;
            let (fa, da, dda) = log_sinhc(a * t);
            let (fb, db, ddb) = log_sinhc(b * t);
            sums.0 += weight * (fa - fb);
            sums.1 += weight * (a * da - b * db);
            sums.2 += weight * (a * a * dda - b * b * ddb);
        }
    }
    sums
}

/// Log(sinh(x)/x) and its first two derivatives for x >= 0.
fn log_sinhc(x: f64) -> (f64, f64, f64) {
    /// Below this, use the log-sinc series at i*x (<https://dlmf.nist.gov/4.19.E7>).
    const SERIES_MAX: f64 = 0.125;
    if x < SERIES_MAX {
        let x2 = x * x;
        let (a, b, c, d) = (6.0, -180.0, 2835.0, -37800.0);
        let poly = |p, q, r, den| p + x2 * (q + x2 * (r + x2 / den));
        return (
            x2 * poly(1.0 / a, 1.0 / b, 1.0 / c, d),
            x * poly(2.0 / a, 4.0 / b, 6.0 / c, d / 8.0),
            poly(2.0 / a, 12.0 / b, 30.0 / c, d / 56.0),
        );
    }
    let twice_x = 2.0 * x;
    let e = (-twice_x).exp();
    let d = -(-twice_x).exp_m1();
    (x + (d / twice_x).ln(), 1.0 + 2.0 * e / d - 1.0 / x, 1.0 / (x * x) - 4.0 * e / (d * d))
}

/// Sum coefficients through k in the q-binomial product (<https://dlmf.nist.gov/26.9.E4>).
fn tail_count<T>(m: u64, n: u64, k: u64) -> T
where
    T: Clone + NumAssignRef + Sum,
{
    let mut counts = vec![T::zero(); k as usize + 1];
    counts[0] = T::one();

    for i in 1..=m.min(k) {
        let degree = i * n;
        let half = k.min(degree / 2) as usize;
        let last = k.min(degree) as usize;

        // Multiply by 1 - q^(n+i), then divide by 1 - q^i on the increasing half.
        let shift = (n + i) as usize;
        for j in (shift..=half).rev() {
            let (lo, hi) = counts.split_at_mut(j);
            hi[0] -= &lo[j - shift];
        }
        let stride = i as usize;
        for j in stride..=half {
            let (lo, hi) = counts.split_at_mut(j);
            hi[0] += &lo[j - stride];
        }

        // Reflect the coefficients needed by the next factor.
        let (lo, hi) = counts[..=last].split_at_mut(half + 1);
        for (j, count) in (half + 1..=last).zip(hi) {
            count.clone_from(&lo[(degree - j as u64) as usize]);
        }
    }

    counts.into_iter().sum()
}

/// Round num/denom to nearest, ties to even, including subnormal results.
fn rounded_div(num: BigUint, denom: &BigUint) -> f64 {
    let diff = denom.bits() - num.bits();
    if diff > SUBNORMAL_SHIFT + 1 {
        return 0.0;
    }

    let below = (&num << diff) < *denom;
    let shift =
        (diff + u64::from(f64::MANTISSA_DIGITS - 1) + u64::from(below)).min(SUBNORMAL_SHIFT);
    let (quot, rem) = (num << shift).div_rem_euclid(denom);
    let mut quot = quot.to_u64().unwrap();
    let twice_rem = rem << 1u32;
    if twice_rem > *denom || (twice_rem == *denom && quot % 2 == 1) {
        quot += 1;
    }
    ldexp_f64(quot as f64, -(shift as i32))
}

/// Cumulative distribution function of the Mann-Whitney $U$ null distribution
///
/// # Definition
///
/// $$ P(U \le u), \qquad U = \sum_{i=1}^m \sum_{j=1}^n \mathbf{1}(X_i > Y_j) $$
///
/// where the $X_i$ and $Y_j$ are independent draws from a common continuous distribution [^DB].
///
/// - Support: integers $0 \le U \le mn$
/// - NaN if $m < 1$, $n < 1$, or $u$ is NaN
/// - Approximate for some large $m$ and $n$
///
/// [^DB]: Di Bucchianico, [Combinatorics, computer algebra and the Wilcoxon-Mann-Whitney
///     test](https://doi.org/10.1016/S0378-3758(98)00261-4), 1999.
///
/// # See also
///
/// - [`mannwhitneyuc`]: Inclusive survival function
#[must_use]
pub fn mannwhitneyu(m: i32, n: i32, u: f64) -> f64 {
    inclusive_tail(m, n, u, false)
}

/// Inclusive survival function of the Mann-Whitney $U$ null distribution
///
/// # Definition
///
/// $$ P(U \ge u), \qquad U = \sum_{i=1}^m \sum_{j=1}^n \mathbf{1}(X_i > Y_j) $$
///
/// where the $X_i$ and $Y_j$ are independent draws from a common continuous distribution [^DB].
///
/// - Support: integers $0 \le U \le mn$
/// - NaN if $m < 1$, $n < 1$, or $u$ is NaN
/// - Approximate for some large $m$ and $n$
///
/// [^DB]: Di Bucchianico, [Combinatorics, computer algebra and the Wilcoxon-Mann-Whitney
///     test](https://doi.org/10.1016/S0378-3758(98)00261-4), 1999.
///
/// # See also
///
/// - [`mannwhitneyu`]: Cumulative distribution function
#[must_use]
pub fn mannwhitneyuc(m: i32, n: i32, u: f64) -> f64 {
    inclusive_tail(m, n, u, true)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rounded_div_subnormal_ties_to_even() {
        let mid = 1u64 << f64::MANTISSA_DIGITS;
        let normal = f64::MIN_POSITIVE.to_bits();
        for (num, shift, bits) in
            [(1, 1, 0), (3, 2, 1), (mid - 1, 1, normal), (2 * mid - 3, 2, normal - 1)]
        {
            let denom = BigUint::from(1u8) << (SUBNORMAL_SHIFT + shift);
            assert_eq!(rounded_div(num.into(), &denom).to_bits(), bits);
        }
    }
}
