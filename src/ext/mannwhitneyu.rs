use core::f64::consts::FRAC_1_SQRT_2;
use core::ops::{AddAssign, SubAssign};

use num_bigint::BigUint;
use num_traits::{Euclid, ToPrimitive};

use crate::utils::{MIN_SUBNORMAL_EXP, SQRT_FRAC_2_PI};
use crate::xsf::cephes::dd_real::ldexp_f64;
use crate::xsf::cephes::mul_exp_sq;
use crate::{comb, erfcx, ndtr};

// Charge a slot per coefficient per factor, including the binomial normalization.
const EXACT_WORK_LIMIT: u64 = 600_000;
const SUBNORMAL_SHIFT: u64 = MIN_SUBNORMAL_EXP.unsigned_abs() as u64;

fn mwu(m: i32, n: i32, u: f64, upper: bool) -> f64 {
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
    probability(m as u64, n as u64, k.min(other) as u64, k > other)
}

fn probability(m: u64, n: u64, k: u64, complement: bool) -> f64 {
    if m <= 3 {
        let count = match m {
            1 => u128::from(k + 1),
            // Reflection ensures k < n for m = 2.
            2 => u128::from((k / 2 + 1) * (k.div_ceil(2) + 1)),
            // Since k < 3n/2, only single shifts from the numerator can contribute.
            _ => (1..=m)
                .filter_map(|i| k.checked_sub(n + i))
                .fold(count_three_parts(k), |count, j| count - count_three_parts(j)),
        };
        let total = comb(u128::from(m + n), u128::from(m));
        return ratio_u128(count, total, complement);
    }
    // There are at most 2^k compositions of sizes 0 through k and at least 2^m rank orders.
    if m.saturating_sub(k) > SUBNORMAL_SHIFT + 1 {
        return f64::from(u8::from(complement));
    }

    // C(m+n, m) <= min(2^(m+n), (e*(m+n)/m)^m).
    let bits = (m + n).min(m * u64::from((n / m + 1).ilog2() + 3));
    let fixed = bits <= u64::from(u128::BITS);
    let words = if fixed { 1 } else { bits.div_ceil(64) };
    let last_exact = (EXACT_WORK_LIMIT / words).checked_sub(m).map(|work| {
        // Invert min(m, k) * (k + 1) <= work. This also bounds the vector size.
        if work >= m * (m + 1) {
            work / m - 1
        } else {
            ((4 * work + 1).isqrt() - 1) / 2
        }
    });
    if last_exact.is_some_and(|last| k <= last) {
        return exact_probability(m, n, k, fixed, complement);
    }

    let var12 = (m * n) as f64 * (m + n + 1) as f64;
    let tail = approximate_tail(m, n, k, var12);
    // Clamp to the last exact CDF value only if its sub-Gaussian bound exceeds the tail.
    if let Some(last) = last_exact.filter(|&last| {
        let distance = (m * n - 2 * last) as f64 / 2.0;
        tail < (-6.0 * distance * distance / var12).exp()
    }) {
        let anchor = exact_probability(m, n, last, fixed, complement);
        return if complement {
            (1.0 - tail).min(anchor)
        } else {
            tail.max(anchor)
        };
    }
    if complement { 1.0 - tail } else { tail }
}

fn count_three_parts(k: u64) -> u128 {
    // Summing round((j+3)^2/12) for j = 0..=k gives this ceiling:
    // the numerator differs from 72 times the count by 0 to 25, periodic modulo 6.
    let k = u128::from(k);
    ((k + 1) * (k * (2 * k + 19) + 47)).div_ceil(72)
}

fn exact_probability(m: u64, n: u64, k: u64, fixed: bool, complement: bool) -> f64 {
    if fixed {
        let total = comb(u128::from(m + n), u128::from(m));
        return ratio_u128(tail_count::<u128>(m, n, k), total, complement);
    }
    let count = tail_count::<BigUint>(m, n, k);
    let total = comb(BigUint::from(m + n), BigUint::from(m));
    let numerator = if complement { &total - count } else { count };
    ratio(numerator, &total)
}

fn approximate_tail(m: u64, n: u64, k: u64, var12: f64) -> f64 {
    let sum = (m + n) as f64;
    let product = (m * n) as f64;
    let distance = (m * n - 2 * k - 1) as f64 / 2.0;
    let variance = var12 / 12.0;
    let z = -distance / variance.sqrt();
    // The bound follows from (log(sinh(x)/x))' <= x/3 in the generating function.
    if z < -39.0 {
        return 0.0;
    }
    let tilt = || tilted_tail(m, n, k, distance / sum, variance / (sum * sum));
    // Tilt in deep tails and near the endpoint of highly unequal samples.
    let weight = (-3.0 - z).max(2.0 - 8.0 * ((k as f64 + 0.5) / product));
    if weight >= 1.0 {
        return tilt();
    }
    let z2 = z * z;

    // Fix and Hodges (1955), doi:10.1214/aoms/1177728547: cumulants divided by 4! and 6!.
    let s2 = sum * sum;
    let a = -(s2 + sum - product) / (20.0 * var12);
    let b = (2.0 * (s2 - product).powi(2) + sum * (4.0 * s2 - 5.0 * product + sum - 1.0))
        / (210.0 * var12 * var12);

    // Second-order normal quantile of the Edgeworth CDF, with midpoint lattice correction.
    let adjusted = z
        * (1.0 - a * (z2 - 3.0) - b * ((z2 - 10.0) * z2 + 15.0)
            + 0.5 * a * a * ((15.0 * z2 - 96.0) * z2 + 105.0)
            + 0.5 / var12);
    let tail = ndtr(adjusted);
    if weight > 0.0 {
        (1.0 - weight) * tail + weight * tilt()
    } else {
        tail
    }
}

fn tilted_tail(m: u64, n: u64, k: u64, target: f64, variance: f64) -> f64 {
    // Tilt the centered rank sum divided by m+n until its mean reaches the cutoff.
    let scale = (m + n) as f64;
    let mut lo = 0.0;
    let mut hi = m as f64 * scale / (k as f64 + 0.5);
    let mut t = (target / variance).min(hi);
    let (mut value, mut mean, mut var) = tilted_cumulants(m, n, t);
    for _ in 0..32 {
        let error = mean - target;
        if error.abs() <= 1e-12 * target {
            break;
        }
        if error < 0.0 {
            lo = t;
        } else {
            hi = t;
        }
        let next = t - error / var;
        t = if next > lo && next < hi {
            next
        } else {
            (lo + hi) / 2.0
        };
        (value, mean, var) = tilted_cumulants(m, n, t);
    }

    // Lugannani–Rice normal tail with the lattice correction for the half-unit cutoff.
    let w = (2.0 * t.mul_add(target, -value)).sqrt();
    let u = 2.0 * scale * (t / (2.0 * scale)).sinh() * var.sqrt();
    let factor = 0.5 * erfcx(w * FRAC_1_SQRT_2) + 0.5 * SQRT_FRAC_2_PI * (1.0 / u - 1.0 / w);
    mul_exp_sq(factor.max(0.0), -0.5, w)
}

fn tilted_cumulants(m: u64, n: u64, t: f64) -> (f64, f64, f64) {
    // The q-binomial product gives K(t) as the sum of log(sinh(x)/x)
    // at x = (n+i)t / (2(m+n)), minus the same terms with i in place of n+i.
    let scale = 2.0 * (m + n) as f64;
    let mut sums = (0.0, 0.0, 0.0);
    // On large samples, two nodes per block match the first three moments of
    // its integer indices and keep the number of terms bounded.
    let block = m.div_ceil(256) as usize;
    for first in (1..=m).step_by(block) {
        let size = (block as u64).min(m - first + 1) as f64;
        let center = first as f64 + (size - 1.0) / 2.0;
        let spread = ((size * size - 1.0) / 12.0).sqrt();
        let count = if size == 1.0 { 1 } else { 2 };
        let weight = size / count as f64;
        for i in [center - spread, center + spread].into_iter().take(count) {
            let a = (n as f64 + i) / scale;
            let b = i / scale;
            let (fa, da, dda) = log_sinhc(a * t);
            let (fb, db, ddb) = log_sinhc(b * t);
            sums.0 += weight * (fa - fb);
            sums.1 += weight * (a * da - b * db);
            sums.2 += weight * (a * a * dda - b * b * ddb);
        }
    }
    sums
}

fn log_sinhc(x: f64) -> (f64, f64, f64) {
    // Differentiate the Taylor polynomial to avoid cancellation at zero.
    if x < 0.125 {
        let x2 = x * x;
        return (
            x2 * (1.0 / 6.0 + x2 * (-1.0 / 180.0 + x2 * (1.0 / 2835.0 - x2 / 37800.0))),
            x * (1.0 / 3.0 + x2 * (-1.0 / 45.0 + x2 * (2.0 / 945.0 - x2 / 4725.0))),
            1.0 / 3.0 + x2 * (-1.0 / 15.0 + x2 * (2.0 / 189.0 - x2 / 675.0)),
        );
    }
    let e = (-2.0 * x).exp();
    let d = -(-2.0 * x).exp_m1();
    (x + (d / (2.0 * x)).ln(), 1.0 + 2.0 * e / d - 1.0 / x, 1.0 / (x * x) - 4.0 * e / (d * d))
}

fn tail_count<T>(m: u64, n: u64, k: u64) -> T
where
    T: Clone + Default + From<u8> + for<'a> AddAssign<&'a T> + for<'a> SubAssign<&'a T>,
{
    let mut counts = vec![T::default(); k as usize + 1];
    counts[0] = T::from(1);

    for i in 1..=m.min(k) {
        let degree = i * n;
        let half = k.min(degree / 2) as usize;
        let last = k.min(degree) as usize;

        // Multiply by (1 - q^(n+i)), then divide by (1 - q^i).
        // Symmetry and unimodality guarantee nonnegative differences in this half.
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

        // Fill the reflected half for the next factor.
        let (lo, hi) = counts[..=last].split_at_mut(half + 1);
        for (j, count) in (half + 1..=last).zip(hi) {
            count.clone_from(&lo[(degree - j as u64) as usize]);
        }
    }

    counts.iter().fold(T::default(), |mut sum, count| {
        sum += count;
        sum
    })
}

fn ratio_u128(count: u128, total: u128, complement: bool) -> f64 {
    let numerator = if complement { total - count } else { count };
    if total <= 1 << f64::MANTISSA_DIGITS {
        return numerator as f64 / total as f64;
    }
    ratio(BigUint::from(numerator), &BigUint::from(total))
}

fn ratio(numerator: BigUint, denominator: &BigUint) -> f64 {
    let diff = denominator.bits() - numerator.bits();
    if diff > SUBNORMAL_SHIFT + 1 {
        return 0.0;
    }

    // Round the integer significand before scaling, including at the subnormal boundary.
    let below = (&numerator << diff) < *denominator;
    let shift =
        (diff + u64::from(f64::MANTISSA_DIGITS - 1) + u64::from(below)).min(SUBNORMAL_SHIFT);
    let scaled = numerator << shift;
    let (mantissa, remainder) = scaled.div_rem_euclid(denominator);
    let mut mantissa = mantissa.to_u64().unwrap();
    let twice_remainder = remainder << 1u32;
    if twice_remainder > *denominator || (twice_remainder == *denominator && mantissa % 2 == 1) {
        mantissa += 1;
    }
    ldexp_f64(mantissa as f64, -(shift as i32))
}

/// Cumulative distribution function of the Mann-Whitney $U$ null distribution
///
/// # Definition
///
/// For independent samples of sizes $m,n$ from the same continuous distribution,
/// let $U$ count the pairs in which the first sample's observation exceeds the second's.
/// The cumulative probability is
/// $$
/// \Pr(U \le u) = \frac{1}{\binom{m+n}{m}}
/// \sum_{j=0}^{\lfloor u \rfloor} [q^j] \prod_{i=1}^{m} \frac{1-q^{n+i}}{1-q^i},
/// $$
/// where $[q^j]$ extracts the coefficient of $q^j$.
/// The sample sizes must be positive. The result is $0$ for $u<0$ and $1$ for $u\ge mn$.
/// Invalid sample sizes or a NaN threshold return NaN.
///
/// Results for large samples may be approximate. Accuracy depends on the sample sizes
/// and the threshold.
///
/// See [Di Bucchianico (1999)][reference].
///
/// [reference]: https://doi.org/10.1016/S0378-3758(98)00261-4
///
/// # See also
///
/// - [`mannwhitneyuc`]: Inclusive survival function
#[must_use]
pub fn mannwhitneyu(m: i32, n: i32, u: f64) -> f64 {
    mwu(m, n, u, false)
}

/// Inclusive survival function of the Mann-Whitney $U$ null distribution
///
/// # Definition
///
/// For positive sample sizes $m,n$ and the statistic $U$ defined in [`mannwhitneyu`],
/// the inclusive survival probability is
/// $$
/// \Pr(U \ge u) = \Pr(U \le mn - \lceil u \rceil).
/// $$
/// The result is $1$ for $u\le 0$ and $0$ for $u>mn$.
/// Invalid sample sizes or a NaN threshold return NaN.
/// Computation and accuracy follow [`mannwhitneyu`].
///
/// See [Di Bucchianico (1999)][reference].
///
/// [reference]: https://doi.org/10.1016/S0378-3758(98)00261-4
///
/// # See also
///
/// - [`mannwhitneyu`]: Cumulative distribution function
#[must_use]
pub fn mannwhitneyuc(m: i32, n: i32, u: f64) -> f64 {
    mwu(m, n, u, true)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ratio_rounds_subnormal_ties_to_even() {
        let denominator = BigUint::from(1u8) << 1075u32;
        assert_eq!(ratio(BigUint::from(1u8), &denominator), 0.0);
        let twice_denominator = &denominator << 1u32;
        assert_eq!(ratio(BigUint::from(3u8), &twice_denominator), f64::from_bits(1));

        let midpoint = 1u64 << f64::MANTISSA_DIGITS;
        assert_eq!(ratio(BigUint::from(midpoint - 1), &denominator), f64::MIN_POSITIVE);
        assert_eq!(
            ratio(BigUint::from(2 * midpoint - 3), &twice_denominator),
            f64::from_bits(f64::MIN_POSITIVE.to_bits() - 1)
        );
    }
}
