use core::f64::consts::{FRAC_PI_2, LN_2, PI};
use core::ops::AddAssign;
use std::sync::LazyLock;

use num_traits::{One, Zero};

use super::rank_distribution::exact_ratio;
use crate::utils::{gcd, mul_exp};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::{binomln, cdf_cvm_inf, comb};

// Since stride <= 2m, the histogram budget implies m²n³ <= 24 * WORK_LIMIT.
// Enumerating that range for 2 <= m <= n gives a largest admitted C(m+n,m) of
// C(112,56), which fits in 109 bits and bounds every partial count.
/// Three KS narrow-band budgets (2^23 slots) cover prefix construction and the join.
const WORK_LIMIT: u128 = 3 << 23;
/// Bound enumeration to about 2^19 integer rank intervals per call.
const RANK_LIMIT: u128 = 1 << 19;
/// At t = 1 the second branch cut is suppressed by exp(-4*pi^2) relative to the first.
const SF_SWITCH: f64 = 1.0;
// The relative spacing is at most 2^-32, even in the steep lower tail.
/// Separate CDF nodes beyond Bessel-series roundoff near t = 1.
const CDF_GRID: u64 = 1 << 20;
// At the f64 underflow boundary the peak width is about 1/sqrt(750) radians.
/// Resolve the survival integral with at least three midpoint panels per peak width.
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
///   For the inclusive tail at integer $k$, pass $k-1$ when it is exactly representable.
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

/// Select the requested tail of the pooled-rank distribution.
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
    // Each even residue period has a tie at its midpoint.
    let ties = if (s / g) % 2 == 0 { g } else { 0 };
    let lo = (2 * p * (4 * p - 1) + s * s - g * g + 3 * ties * ties) / 12;
    if k < lo {
        return f64::from(sf);
    }
    if m == 1 {
        // With j observations before the singleton, 4U = 3n^2 + (2j-n)^2.
        let r = (4 * k - 3 * n * n).isqrt();
        let count = 2 * ((n + r) / 2) + 1 - n;
        return count_tail(count, s, sf);
    }

    let stride = g + ties;
    // Moving the closest pair of unlike ranks past each other gives the second maximum.
    let top = k >= p * p - (2 * p - s);
    let k = k - (k - lo) % stride;
    let ranks = m == 2 && n <= RANK_LIMIT || m == 3 && (n + 1) * (n + 2) / 2 <= RANK_LIMIT;
    let width = 1 + (p * p).div_ceil(6 * stride);
    let histogram = width <= WORK_LIMIT / ((m / 2 + 1) * (n + 1));
    let total = (ranks || histogram).then(|| comb(s, m));
    if k == lo || top {
        let power = if top { 1 } else { ties };
        if let Some(total) = total {
            return count_tail(1 << power, total, sf != top);
        }
        let atom = (power as f64 * LN_2 - binomln(s as f64, m as f64)).exp();
        return if sf == top { atom } else { 1.0 - atom };
    }
    if let Some(total) = total {
        let count = if ranks {
            // Complete the squares in U. The radius bounds the sum of
            // (2m*j_i - (2i-1)*n)^2 over the nondecreasing preceding-rank counts.
            let r2 = 4 * m * k - m * (8 * m * m + 1) / 3 * n * n;
            rank_count(n as u64, (2 * m) as u64, n as u64, 0, r2 as u64).into()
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
    let log_total = binomln(s as f64, m as f64);
    let first = (ties as f64 * LN_2 - log_total).exp();
    let last = (LN_2 - log_total).exp();
    // Anderson (1962), eqs. 9 and 15. Center in integer arithmetic before converting U.
    let t = (6 * k - p * (4 * p - 1) + 3 * stride) as f64 / (6 * p * s) as f64;
    let (a, scale) = moments(p, s);
    let z = (Dd::from(t) - Dd::from(a) / 6.0) / scale;
    let tail = if m <= 12 {
        // At fixed m, T tends to the one-sample law for m observations. Match the
        // standardized cutoff at the same m, rounding min(n, 1024/m) to the nearest
        // odd multiple of m for stride 2m. These pairs all fit an exact work budget.
        let h = m * (2 * (p.min(1024) / (2 * m * m)) + 1);
        let (ph, sh) = (m * h, m + h);
        let (ah, scale_h) = moments(ph, sh);
        let t_h = ah / 6.0 + z.hi * scale_h;
        let u_h = ph as f64 * ((4 * ph - 1) as f64 / 6.0 + sh as f64 * t_h);
        rank_tail(m as i32, h as i32, u_h, sf)
    } else {
        let (cdf, survival) = limiting_tails((z + Dd::ONE / 6.0).hi);
        if sf { survival } else { cdf }
    };
    if sf {
        tail.clamp(last, 1.0 - first)
    } else {
        tail.clamp(first, 1.0 - last)
    }
}

/// Return six times the mean and sqrt(45) times the standard deviation of T.
fn moments(p: u128, s: u128) -> (f64, f64) {
    let a = 1.0 + 1.0 / s as f64;
    (a, (a * (a - 0.75 * s as f64 / p as f64)).sqrt())
}

/// Select the requested integer count before rounding the ratio.
fn count_tail(count: u128, total: u128, sf: bool) -> f64 {
    exact_ratio(if sf { total - count } else { count }, total)
}

/// Enumerate the first one or two ranks and solve the last quadratic interval.
fn rank_count(n: u64, step: u64, center: u64, start: u64, r2: u64) -> u64 {
    if center == (step - 1) * n {
        let d = r2.isqrt();
        let lo = start.max(center.saturating_sub(d).div_ceil(step));
        let hi = n.min((center + d) / step);
        return (hi + 1).saturating_sub(lo);
    }
    (start..=n)
        .filter_map(|j| {
            let rest = r2.checked_sub((step * j).abs_diff(center).pow(2))?;
            Some(rank_count(n, step, center + 2 * n, j, rest))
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
            let len = above.len().min((k + 1).saturating_sub(shift));
            if len == 0 {
                row.push(left.to_vec());
                continue;
            }
            let mut counts = vec![T::zero(); left.len().max(shift + len)];
            counts[..left.len()].copy_from_slice(left);
            for (to, &from) in counts[shift..].iter_mut().zip(&above[..len]) {
                *to += from;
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
            (0.5 * (y - PI) * (y + PI), w)
        })
    });
    // Apply the exponential at the start of the cut after summing the scaled terms.
    let terms = NODES.iter().map(|&(d, w)| w * (-d * x).exp());
    let sum = terms.take_while(|&t| t > 0.0).sum::<f64>();
    mul_exp(sum / PANELS as f64, -0.5 * PI * PI * x)
}

/// Join the interpolated limiting CDF to the direct survival integral.
fn limiting_tails(x: f64) -> (f64, f64) {
    static SEAM: LazyLock<f64> = LazyLock::new(|| limiting_survival(SF_SWITCH));
    if x <= 0.0 {
        return (0.0, 1.0);
    }
    if x < SF_SWITCH {
        // Direct subtraction magnifies adjacent CDF reversals in the SF.
        let bits = x.to_bits();
        let base = bits & !(CDF_GRID - 1);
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
