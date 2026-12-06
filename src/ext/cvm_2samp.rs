use core::f64::consts::{FRAC_PI_2, LN_2, PI};
use core::ops::AddAssign;
use std::sync::LazyLock;

use num_bigint::BigUint;
use num_traits::{One, ToPrimitive, Zero};

use super::rank_distribution::{exact_ratio, rounded_div};
use crate::utils::{gcd, mul_exp};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::{binomln, cdf_cvm_inf, comb};

/// One KS narrow-band budget for the truncated lower histogram.
const COMPACT_LIMIT: u128 = 1 << 23;
// Since stride <= 2m, the histogram budget implies m^2*n^3 <= 24 * WORK_LIMIT.
// Enumerating that range for 2 <= m <= n gives a largest admitted C(m+n,m) of
// C(112,56), which fits in 109 bits and bounds every partial count.
/// Three KS narrow-band budgets (2^23 slots) cover prefix construction and the join.
const WORK_LIMIT: u128 = 3 * COMPACT_LIMIT;
/// Maximum number of final rank intervals in a traversal.
const RANK_LIMIT: u128 = 1 << 19;
/// At m = 12 a 0.64 ms reference cut peak absolute decision error from 0.00253 to 0.000066.
const SMALL_SAMPLE: u128 = 12;
/// This product cap gave 0.324% peak relative decision error within 17.7M histogram slots.
const REFERENCE_PRODUCT: u128 = 1024;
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
    if (k == lo || top) && (total.is_some() || m > SMALL_SAMPLE) {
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
            let r2 = squared_radius(m, n, k);
            rank_count(m as u64, n as u64, 1, (0, n as u64), r2 + 1, None).into()
        } else {
            histogram_count(m, n, stride, (k - lo) / stride)
        };
        return count_tail(count, total, sf);
    }
    // Anderson (1962), eqs. 9 and 15. Center in integer arithmetic before converting U.
    let t = (6 * k - p * (4 * p - 1) + 3 * stride) as f64 / (6 * p * s) as f64;
    let (a, scale) = moments(p, s);
    let z = (Dd::from(t) - Dd::from(a) / 6.0) / scale;
    if m <= SMALL_SAMPLE {
        return small_sample_tail(m, n, k, lo, stride, z.hi, sf);
    }
    let log_total = binomln(s as f64, m as f64);
    let first = (ties as f64 * LN_2 - log_total).exp();
    let last = (LN_2 - log_total).exp();
    let (cdf, survival) = limiting_tails((z + Dd::ONE / 6.0).hi);
    let tail = if sf { survival } else { cdf };
    if sf {
        tail.clamp(last, 1.0 - first)
    } else {
        tail.clamp(first, 1.0 - last)
    }
}

/// Count sparse tails in the original sample and match the interior to an exact reference pair.
fn small_sample_tail(m: u128, n: u128, k: u128, lo: u128, stride: u128, z: f64, sf: bool) -> f64 {
    let p = m * n;
    let total = comb(BigUint::from(m + n), BigUint::from(m));
    let base = squared_radius(m, n, lo);
    let level = (k - lo) / stride;
    let unit = 4 * m * stride;
    let radius = |q: u128| base + unit * q;
    // Subtract an integer from each rank to preserve its squared distance.
    // Once h >= sqrt(radius), all rank intervals are disjoint and inside [0,h].
    let step = 2 * m;
    let compact = |r| n - n.saturating_sub(r) / step * step;
    // Balance the rank width h against h^2/(4*m*stride) score levels.
    // At m <= 12 every compact count fits u128.
    let slots = COMPACT_LIMIT / (m / 2 + 1);
    let h = compact(((slots * unit) as f64).cbrt() as u128);
    // Beyond the inscribed ball keep at most one rank budget per row.
    let levels = (1 + (h * h - base) / unit).max(RANK_LIMIT / (n + 1));
    let last_level = levels.min(slots / (h + 1)) - 1;
    let lower = |q| {
        let count = histogram_count(m, compact(radius(q).isqrt()), stride, q).into();
        rounded_div(if sf { &total - count } else { count }, &total)
    };
    if level <= last_level {
        return lower(level);
    }
    let total_f = total.to_f64().unwrap();
    let r2 = radius(level);
    let inner = n as f64 - m as f64 * (m as f64).sqrt();
    let join = ((n * n + unit / 2) as f64).sqrt();
    let norm = crate::gamma(1.0 + m as f64 / 2.0) * total_f;
    let volume = |r: f64| (PI.sqrt() * r / step as f64).powi(m as i32) / norm;
    // At the join each rank has at most 1 + n/m choices. Count it when within the rank budget.
    let at_join = |cdf: f64| {
        if (1 + n / m).saturating_pow(m as u32 - 1) <= RANK_LIMIT {
            let count = rank_count(m as u64, n as u64, 1, (0, n as u64), n * n + 1, None);
            cdf.min(rounded_div(count.into(), &total))
        } else {
            cdf
        }
    };
    let tail = if r2 <= n * n {
        let r = ((r2 + unit / 2) as f64).sqrt();
        let cdf = volume(r);
        let cdf = if r > inner { at_join(cdf) } else { cdf };
        if sf { 1.0 - cdf } else { cdf }
    } else {
        let deficit = p * p - k;
        let budget = RANK_LIMIT as u64;
        let upper = |d| {
            let mut work = budget;
            let r2 = squared_radius(m, n, p * p - d);
            let count = rank_count(m as u64, n as u64, 1, (0, n as u64), r2 + 1, Some(&mut work));
            (count, budget - work)
        };
        let ratio =
            |count: u64| rounded_div(if sf { count.into() } else { &total - count }, &total);
        // Completed geometric probes supply a fixed floor at the work boundary.
        let (mut probe, mut floor, mut spent) = (stride, 2, 0);
        while spent < budget {
            let (count, cost) = upper(probe);
            if cost == budget {
                break;
            }
            if probe >= deficit {
                return ratio(if probe == deficit {
                    count
                } else {
                    upper(deficit).0
                });
            }
            floor = count;
            spent += cost;
            probe = (probe + probe.div_ceil(2)).min(p * p - lo);
        }
        // The nearest odd multiple of m gives the reference pair stride 2m.
        let h = m * (2 * (p.min(REFERENCE_PRODUCT) / (2 * m * m)) + 1);
        let (ph, sh) = (m * h, m + h);
        let (ah, scale_h) = moments(ph, sh);
        let t_h = ah / 6.0 + z * scale_h;
        let u_h = ph as f64 * ((4 * ph - 1) as f64 / 6.0 + sh as f64 * t_h);
        let q = rank_tail(m as i32, h as i32, u_h, true);
        let (corner, cap) = corner_count(m, n, deficit as f64 - stride as f64 / 2.0);
        let cap = (cap / total_f).min(1.0 / (h * h) as f64);
        let c = (corner / total_f).min(cap);
        // Blend over one endpoint-pair cell of the reference. Both terms increase with q and c.
        let q = (q - cap).max(0.0) + (cap + q.min(cap)) / (1.0 + cap / c);
        let first = at_join(volume(join));
        if sf {
            q.min(1.0 - first).max(ratio(floor))
        } else {
            (1.0 - q).max(first).min(ratio(floor))
        }
    };

    // Preserve the last exact CDF at the histogram work boundary.
    let width = 1 + radius(last_level).isqrt() / m;
    let max_prob = (width.min(n + 1) as f64).powi(m as i32) / total_f;
    if sf && tail > 1.0 - max_prob {
        tail.min(lower(last_level))
    } else if !sf && tail < max_prob {
        tail.max(lower(last_level))
    } else {
        tail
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

/// Approximate the number of orders near the two separated corners.
fn corner_count(m: u128, n: u128, deficit: f64) -> (f64, f64) {
    // In rank gaps, shifting each unit cell by 1/2 gives an orthant simplex.
    // Its weighted radius r has deficit r - a*r^2 after averaging the quadratic
    // over directions uniform on the simplex face.
    let weight = |i| (n * (m * m - i * i) + m * (m * (m + 1) - i * (i + 1)) / 2) as f64;
    let (mut shift, mut prod, mut sum_sq) = (0.0, 1.0, 0.0);
    let (mut sum, mut squares, mut a) = (0.0, 0.0, 0.0);
    for i in 0..m {
        let w = weight(i);
        let j = (i + 1) as f64;
        shift += (w - m as f64 * j * j / 2.0) / 2.0;
        prod *= w * j;
        sum_sq += w * w;
        sum += w.recip();
        squares += (w * w).recip();
        a += sum * sum + squares;
    }
    a /= (m + 1) as f64;
    // Stop before a gap can span the sample, the two corners overlap, or r turns.
    let cap = ((n as f64) * weight(m - 1).min(weight(0) / 2.0)).min(0.5 / a);
    let m = m as f64;
    let end = cap * (1.0 - a * cap);
    let e = (deficit + shift).min(end);
    let r = 2.0 * e / (1.0 + (1.0 - 4.0 * a * e).max(0.0).sqrt());
    let variance = m * (m - 1.0) * sum_sq / 24.0;
    let count = |r: f64, e: f64| 2.0 * r.powi(m as i32) / prod * (-variance / (e * e)).exp();
    (count(r.min(cap), e), count(cap, end))
}

/// Squared radius of the rank-space ball bounding orders with score at most k.
fn squared_radius(m: u128, n: u128, k: u128) -> u128 {
    4 * m * k - m * (8 * m * m + 1) / 3 * n * n
}

/// Count lower orders or reflected upper orders with a budget on final rank intervals.
fn rank_count(
    m: u64,
    n: u64,
    i: u64,
    (start, end): (u64, u64),
    limit: u128,
    upper: Option<&mut u64>,
) -> u64 {
    let step = 2 * m;
    let center = |i| (2 * i - 1) * n;
    let square = |i, j: u64| u128::from((step * j).abs_diff(center(i))).pow(2);
    let inside = || {
        limit.checked_sub(1).map_or(0..0, |r2| {
            let d = r2.isqrt() as u64;
            start.max(center(i).saturating_sub(d).div_ceil(step))
                ..end.min((center(i) + d) / step) + 1
        })
    };
    let remaining = |j| limit.saturating_sub(square(i, j));
    if i == m {
        let interval = inside();
        let below = interval.end.saturating_sub(interval.start);
        // Reflect in j_1 + j_m = n. Count orders on the dividing plane only once.
        return upper.map_or(below, |work| {
            *work -= 1;
            2 * (end + 1 - start - below) - u64::from(square(i, end) >= limit)
        });
    }
    let Some(work) = upper else {
        return inside()
            .map(|j| rank_count(m, n, i + 1, (j, end), remaining(j), None))
            .sum();
    };
    // At simplex vertices the score is convex in the number of ranks at start.
    let max = |j| (i..=m).map(|h| square(h, j)).sum::<u128>();
    if max(start).max(max(end)) < limit {
        return 0;
    }
    let mut count = 0;
    let mut visit = |j| {
        if *work == 0 {
            return true;
        }
        let end = if i == 1 { n - j } else { end };
        let add = rank_count(m, n, i + 1, (j, end), remaining(j), Some(work));
        count += add;
        add == 0 || *work == 0
    };
    let end = if i == 1 { n / 2 } else { end };
    if let Some(gap) = (start..=end).find(|&j| visit(j)) {
        (gap + 1..=end).rev().any(visit);
    }
    count
}

/// Count orders at or below the histogram level, in the narrowest sufficient integer type.
fn histogram_count(m: u128, n: u128, stride: u128, level: u128) -> u128 {
    let count = if comb(n + m / 2, m / 2) <= u32::MAX.into() {
        half_sample_count::<u32>
    } else {
        half_sample_count::<u128>
    };
    count(m as usize, n as usize, stride as usize, level as usize)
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
