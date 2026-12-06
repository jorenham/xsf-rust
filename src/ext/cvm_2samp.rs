use core::f64::consts::{FRAC_PI_2, LN_2, PI};
use core::ops::AddAssign;
use std::sync::LazyLock;

use num_traits::{One, Zero};

use super::rank_distribution::exact_ratio;
use crate::utils::gcd;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::{binomln, cdf_cvm_inf, comb};

/// Three KS narrow-band budgets (2^23 slots) cover prefix construction and the join.
const WORK_LIMIT: u128 = 3 << 23;
/// The KS rank-kernel budget allows 2^19 integer rank intervals in one pass.
const RANK_LIMIT: u128 = 1 << 19;
/// At t = 1 the second branch cut is suppressed by exp(-4*pi^2) relative to the first.
const SF_SWITCH: f64 = 1.0;
/// A 2^20-ulp grid separates CDF nodes beyond Bessel-series roundoff near t = 1.
/// Its relative spacing is at most 2^-32, even in the steep lower tail.
const CDF_GRID: u64 = 1 << 20;
/// At the f64 underflow boundary the peak width is about 1/sqrt(750) radians.
/// 128 midpoint panels resolve it with three panels per width.
const PANELS: usize = 128;

/// Cumulative distribution function of the two-sample Cramér-von Mises rank statistic.
///
/// # Definition
///
/// $$ P(U \le u), \qquad U = m\sum_{i=1}^m(r_i-i)^2 + n\sum_{j=1}^n(s_j-j)^2, $$
///
/// where $r_i$ and $s_j$ are the ordered pooled ranks of two independent samples of
/// sizes $m$ and $n$ from the same continuous distribution, with ranks starting at one.
///
/// - Support: integer values up to $(mn)^2$. Below the minimum the CDF is zero.
///   A fractional $u$ counts through $\lfloor u\rfloor$.
/// - Approximate for some large sample sizes.
/// - NaN if $m < 1$, $n < 1$, or $u$ is NaN.
///
/// # See also
///
/// - [`sf_cvm_2samp`]: Survival function of $U$
/// - [`cdf_cvm_inf`]: Limiting distribution of the normalized statistic
#[must_use]
pub fn cdf_cvm_2samp(m: i32, n: i32, u: f64) -> f64 {
    rank_tail(m, n, u, false)
}

/// Survival function of the two-sample Cramér-von Mises rank statistic.
///
/// # Definition
///
/// $$ P(U > u), \qquad U = m\sum_{i=1}^m(r_i-i)^2 + n\sum_{j=1}^n(s_j-j)^2, $$
///
/// where $r_i$ and $s_j$ are the ordered pooled ranks of two independent samples of
/// sizes $m$ and $n$ from the same continuous distribution, with ranks starting at one.
///
/// - Support: integer values up to $(mn)^2$. Below the minimum the SF is one.
///   The inclusive tail at integer $k$ is $P(U > k-1)$.
/// - Approximate for some large sample sizes.
/// - NaN if $m < 1$, $n < 1$, or $u$ is NaN.
///
/// # See also
///
/// - [`cdf_cvm_2samp`]: Cumulative distribution function of $U$
#[must_use]
pub fn sf_cvm_2samp(m: i32, n: i32, u: f64) -> f64 {
    rank_tail(m, n, u, true)
}

fn rank_tail(m: i32, n: i32, u: f64, sf: bool) -> f64 {
    if m < 1 || n < 1 || u.is_nan() {
        return f64::NAN;
    }
    let (m, n) = (m.min(n) as u128, m.max(n) as u128);
    let p = m * n;
    let k = u as u128;
    if k >= p * p {
        return f64::from(!sf);
    }

    let g = gcd(m, n);
    let s = m + n;
    let even = (s / g) % 2 == 0;
    // At each pooled rank, the nearest residue to zero minimizes the squared CDF gap.
    // The centered residues mod s/g occur g times, with a choice of sign at a half-period.
    let lo = (2 * p * (4 * p - 1) + s * s - g * g + if even { 3 * g * g } else { 0 }) / 12;
    if k < lo {
        return f64::from(sf);
    }
    if m == 1 {
        // With j observations before the singleton, 4U = 3n^2 + (2j-n)^2.
        let r = (4 * k - 3 * n * n).isqrt();
        let count = 2 * ((n + r) / 2) + 1 - n;
        return (if sf { s - count } else { count }) as f64 / s as f64;
    }

    let stride = if even { 2 * g } else { g };
    // Moving the closest pair of unlike ranks past each other gives the second maximum.
    let top = k > p * p - (2 * p - s);
    if m == 2 && n <= RANK_LIMIT {
        let total = s * (s - 1) / 2;
        let count = if top {
            total - 2
        } else {
            two_rank_count(n as u64, k as u64).into()
        };
        return count_tail(count, total, sf);
    }
    // C(s,m) < min(2^s, (e*s/m)^m). Bound average histogram length by convexity.
    let bits = s.min(m * u128::from((n / m + 1).ilog2() + 3));
    let width = 1 + (p * p).div_ceil(6 * stride);
    if bits <= u128::BITS.into() && width <= WORK_LIMIT / ((m / 2 + 1) * (n + 1)) {
        let total = comb(s, m);
        let count = if top {
            total - 2
        } else if k - lo < stride {
            if even { 1 << g } else { 1 }
        } else {
            // Only the half-sample counts occupy histogram slots.
            let count = if comb(n + m / 2, m / 2) <= u32::MAX.into() {
                half_sample_count::<u32>
            } else {
                half_sample_count::<u128>
            };
            count(m as usize, n as usize, stride as usize, ((k - lo) / stride) as usize)
        };
        return count_tail(count, total, sf);
    }

    let k = k - (k - lo) % stride;
    let log_total = binomln(s as f64, m as f64);
    let first = ((if even { g as f64 } else { 0.0 }) * LN_2 - log_total).exp();
    if k == lo {
        return if sf { 1.0 - first } else { first };
    }
    let last = (LN_2 - log_total).exp();
    if top {
        return if sf { last } else { 1.0 - last };
    }
    // Anderson (1962), eqs. 9 and 15. Center in integer arithmetic before converting U.
    let t = (6 * k - p * (4 * p - 1) + 3 * stride) as f64 / (6 * p * s) as f64;
    let a = 1.0 + 1.0 / s as f64;
    let scale = (a * (a - 0.75 * s as f64 / p as f64)).sqrt();
    let x = ((Dd::from(t) - Dd::from(a) / 6.0) / scale + Dd::ONE / 6.0).hi;
    let (cdf, survival) = limiting_tails(x);
    if sf {
        survival.clamp(last, 1.0 - first)
    } else {
        cdf.clamp(first, 1.0 - last)
    }
}

/// Select the requested integer count before rounding the ratio.
fn count_tail(count: u128, total: u128, sf: bool) -> f64 {
    exact_ratio(if sf { total - count } else { count }, total)
}

/// For two observations, 8U = 22n^2 + (4i-n)^2 + (4j-3n)^2 with 0 <= i <= j <= n.
fn two_rank_count(n: u64, k: u64) -> u64 {
    let r2 = 8 * k - 22 * n * n;
    (0..=n)
        .filter_map(|i| {
            let d = r2.checked_sub((4 * i).abs_diff(n).pow(2))?.isqrt();
            let lo = i.max((3 * n).saturating_sub(d).div_ceil(4));
            let hi = n.min((3 * n + d) / 4);
            Some((hi + 1).saturating_sub(lo))
        })
        .sum()
}

/// Count paths on the U lattice, splitting at the middle observation of the smaller sample.
fn half_sample_count<T>(m: usize, n: usize, stride: usize, k: usize) -> u128
where
    T: Copy + Zero + One + AddAssign + Into<u128>,
{
    // j_i counts observations of the other sample before rank r_i. Summation by parts
    // gives U = (mn)^2 + sum_i [m*j_i^2 - n*(2i-1)*j_i], with nondecreasing j_i.
    let cost = |i: usize, j: usize| {
        let a = n * (2 * i - 1);
        let b = (a + m) / (2 * m);
        // Subtract the minimum at the nearest integer b. The minima are nondecreasing.
        j.abs_diff(b) * (m * (j + b)).abs_diff(a) / stride
    };
    let mut row: Vec<Vec<T>> = vec![vec![T::one()]; n + 1];
    let mut prev = Vec::new();
    for i in 1..=m / 2 {
        prev = row;
        row = Vec::with_capacity(n + 1);
        for (j, above) in prev.iter().enumerate() {
            let shift = cost(i, j);
            let left = row.last().map_or(&[][..], Vec::as_slice);
            let end = if shift <= k && !above.is_empty() {
                (shift + above.len()).min(k + 1)
            } else {
                0
            };
            let mut counts = Vec::with_capacity(left.len().max(end));
            counts.extend_from_slice(left);
            counts.resize(left.len().max(end), T::zero());
            if end > 0 {
                for (to, &from) in counts[shift..end].iter_mut().zip(above) {
                    *to += from;
                }
            }
            row.push(counts);
        }
    }

    // Fix the middle j. Reversing the suffix makes it a prefix bounded by n-j.
    let i = m.div_ceil(2);
    let left = if m % 2 == 0 { &prev } else { &row };
    let mut count = 0;
    for (j, left) in left.iter().enumerate() {
        if let Some(limit) = k.checked_sub(cost(i, j)) {
            let right = &row[n - j];
            let a = left.len().min(limit + 1);
            let b = right.len().min(limit + 1 - a);
            let mut sum: u128 = right[..b].iter().map(|&v| v.into()).sum();
            let tail = right[b..]
                .iter()
                .copied()
                .chain(core::iter::repeat(T::zero()));
            for (&v, w) in left[..a].iter().rev().zip(tail) {
                sum += w.into();
                count += v.into() * sum;
            }
        }
    }
    count
}

/// Invert the limiting MGF sqrt(y/sin(y)), y = sqrt(2s), on its first cut [pi, 2pi].
fn limiting_survival(x: f64) -> f64 {
    static NODES: LazyLock<[(f64, f64); PANELS]> = LazyLock::new(|| {
        core::array::from_fn(|i| {
            let theta = FRAC_PI_2 * (i as f64 + 0.5) / PANELS as f64;
            let (s, c) = theta.sin_cos();
            let y = PI * (1.0 + s * s);
            let w = 2.0 * PI * s * c / (y * (PI * s.min(c).powi(2)).sin()).sqrt();
            (0.5 * (y + PI) * PI * s * s, w / PANELS as f64)
        })
    });
    let head = (-0.5 * PI * PI * x).exp();
    if head == 0.0 {
        return 0.0;
    }
    head * NODES.iter().map(|&(d, w)| w * (-d * x).exp()).sum::<f64>()
}

fn limiting_tails(x: f64) -> (f64, f64) {
    static SEAM: LazyLock<f64> = LazyLock::new(|| limiting_survival(SF_SWITCH));
    if x <= 0.0 {
        return (0.0, 1.0);
    }
    if x < SF_SWITCH {
        // Interpolate ordered series values: adjacent f64 arguments can otherwise
        // see independent roundoff larger than their probability increment.
        let bits = x.to_bits();
        let base = bits / CDF_GRID * CDF_GRID;
        let lo = cdf_cvm_inf(f64::from_bits(base));
        let hi = cdf_cvm_inf(f64::from_bits(base + CDF_GRID));
        let t = (bits - base) as f64 / CDF_GRID as f64;
        let p = (hi - lo).mul_add(t, lo);
        (p.min(1.0 - *SEAM), (1.0 - p).max(*SEAM))
    } else {
        let q = limiting_survival(x);
        (1.0 - q, q)
    }
}
