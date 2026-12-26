use core::iter::{self, Sum};

use num_bigint::BigUint;
use num_traits::{FromPrimitive, NumAssignRef};

use crate::comb;

use super::rank_distribution::{
    RankDistribution, below_subnormal, binomial_bit_bound, exact_ratio, rounded_div,
};

/// Coefficient budget for direct counting before trying the other methods.
const DIRECT_COUNTS: u64 = 1024;

/// Scratch space for two copies of the denominator degree in `partitions`.
const PARTITION_SLOTS: usize = 128;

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
    let (degree, var) = (m * n, (m * n) as f64 * (m + n + 1) as f64 / 12.0);
    // Chernoff bound from coth(x) - 1/x <= x/3 (DLMF 4.36.3).
    if below_subnormal((degree - 2 * k - 1) as f64 / 2.0, var) {
        return f64::from(u8::from(complement));
    }
    if m <= 3 || k < DIRECT_COUNTS {
        return exact_tail(m, n, k, complement);
    }
    let requested = |p| if complement { 1.0 - p } else { p };
    if m * (m + 1) + 2 <= PARTITION_SLOTS as u64 {
        return requested(sparse_tail(m, n, k));
    }
    let width = (m + n) as f64 + 0.5;
    RankDistribution {
        offset: n,
        len: m,
        den: |i| i,
        degree,
        var,
        width,
    }
    .lower_tail(k, odd_sums(m as f64, n as f64))
    .map_or_else(|| exact_tail(m, n, k, complement), requested)
}

/// Expand the numerator by subset size j (DLMF 17.2.35). The q-binomial coefficient leaves
/// denominator factors 1..=j and 1..=m-j.
fn sparse_tail(m: u64, n: u64, k: u64) -> f64 {
    let count = (0..=m)
        .map_while(|j| {
            let index = k.checked_sub(j * n + j * (j + 1) / 2)?;
            let term = partitions(j, m - j, index);
            Some(if j % 2 == 0 { term } else { -term })
        })
        .sum::<f64>();
    (1..=m).fold(count, |p, i| p * i as f64 / (n + i) as f64)
}

/// Extract coefficient k of 1 / ((1-q) (q;q)_a (q;q)_b). Multiply by 1+q^i for each denominator
/// factor so the denominator is unchanged in q^2, then keep the parity of k.
fn partitions(a: u64, b: u64, mut k: u64) -> f64 {
    let factors = iter::once(1).chain(1..=a).chain(1..=b);
    let mut c = [0.0; PARTITION_SLOTS];
    c[0] = 1.0;
    let mut len = 1;
    while k > 0 {
        for i in factors.clone() {
            for j in (0..len).rev() {
                c[j + i as usize] += c[j];
            }
            len += i as usize;
        }
        let parity = k as usize % 2;
        len = (len - parity).div_ceil(2);
        for j in 0..len {
            c[j] = c[2 * j + parity];
        }
        c[len..].fill(0.0);
        k /= 2;
    }
    c[0]
}

/// Sums of y^(2j+1) over y = m+n+1/2, -n-1/2, -m-1/2, 1/2 for j = 1, 2, ..., scaled by the first y.
fn odd_sums(m: f64, n: f64) -> impl Iterator<Item = f64> + Clone {
    // As the four numbers add up to 0, Newton's identities give the sums without cancellation.
    let w = m + n + 0.5;
    let y = [1.0, -(n + 0.5) / w, -(m + 0.5) / w, 0.5 / w];
    let p2 = y.iter().map(|y| y * y).sum::<f64>();
    let e3 = (m / w) * (n / w) * ((m + n + 1.0) / w);
    let e4 = y.iter().product::<f64>();
    let next = move |p: [f64; 4]| [p[1], p[2], p[3], 0.5 * p2 * p[2] + e3 * p[1] - e4 * p[0]];
    iter::successors(Some([4.0, 0.0, p2, 3.0 * e3]), move |&p| Some(next(next(p)))).map(|p| p[3])
}

/// Count the partitions of 0 through k into at most three parts (<https://dlmf.nist.gov/26.9.E3>).
fn three_part_partitions(k: u64) -> u128 {
    let k = u128::from(k);
    ((k + 1) * (k * (2 * k + 19) + 47)).div_ceil(72)
}

/// Normalize the exact count, taking the complement in integer arithmetic.
fn exact_tail(m: u64, n: u64, k: u64, complement: bool) -> f64 {
    let fixed = binomial_bit_bound(m + n, m) <= u64::from(u128::BITS);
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
        return exact_ratio(if complement { denom - count } else { count }, denom);
    }
    let count = BigUint::from_f64(tail_count(m, n, k)).unwrap();
    let denom = comb(BigUint::from(m + n), BigUint::from(m));
    rounded_div(if complement { &denom - count } else { count }, &denom)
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
