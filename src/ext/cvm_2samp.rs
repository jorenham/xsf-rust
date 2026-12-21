use core::array;
use core::f64::consts::{FRAC_PI_2, LN_2, PI};
use core::iter;
use core::ops::{AddAssign, Mul};
use std::sync::LazyLock;

use num_bigint::BigUint;
use num_traits::{One, ToPrimitive, Zero};

use super::rank_distribution::{exact_ratio, rounded_div};
use crate::consts::SQRT_PI;
use crate::utils::{gcd, mul_exp};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::gamma;
use crate::{binomln, cdf_cvm_inf, comb};

/// One narrow-band coefficient budget for the truncated lower histogram.
const COMPACT_LIMIT: u128 = 1 << 23;
/// Coefficient budget for both histogram halves and their join.
const WORK_LIMIT: u128 = 3 * COMPACT_LIMIT;
/// Maximum number of final rank intervals in a traversal.
const RANK_LIMIT: u128 = 1 << 19;
/// Largest rank dimension supported by the sparse kernels and finite reference.
const SMALL_SAMPLE: u128 = 12;
/// Cap mn before rounding to a stride-2m reference within the histogram budget.
const REFERENCE_PRODUCT: u128 = 1024;
/// At t = 1 the second branch cut is suppressed by exp(-4*pi^2).
const SF_SWITCH: f64 = 1.0;
/// Interpolation spacing of at most 2^-32 relative, above Bessel-series roundoff.
const CDF_GRID: u64 = 1 << (f64::MANTISSA_DIGITS - 1 - 32);
/// About three midpoint panels across the survival peak at binary64 underflow.
const PANELS: usize = 128;

/// Cumulative distribution function of the two-sample Cramér-von Mises rank statistic
///
/// # Definition
///
/// $$ P(U \le u), \qquad U = m\sum_{i=1}^m(r_i-i)^2 + n\sum_{j=1}^n(s_j-j)^2 $$
///
/// where $r_i$ and $s_j$ are the ordered pooled ranks of two independent samples of
/// sizes $m$ and $n$ drawn from one continuous distribution, with ranks starting at one.
///
/// - Support: contained in the integers from $1$ to $(mn)^2$. A fractional $u$
///   counts through $\lfloor u\rfloor$.
/// - Approximate for some sample-size pairs
/// - Returns `NaN` if $m < 1$, $n < 1$, or $u$ is NaN
///
/// # See also
/// - [`sf_cvm_2samp`]: survival function of $U$
/// - [`cdf_cvm_inf`]: cumulative distribution function of the normalized limiting statistic
#[must_use]
pub fn cdf_cvm_2samp(m: i32, n: i32, u: f64) -> f64 {
    rank_tail(m, n, u, false)
}

/// Survival function of the two-sample Cramér-von Mises rank statistic
///
/// # Definition
///
/// $$ P(U > u), \qquad U = m\sum_{i=1}^m(r_i-i)^2 + n\sum_{j=1}^n(s_j-j)^2 $$
///
/// where $r_i$ and $s_j$ are the ordered pooled ranks of two independent samples of
/// sizes $m$ and $n$ drawn from one continuous distribution, with ranks starting at one.
///
/// - Support: contained in the integers from $1$ to $(mn)^2$. For the inclusive
///   tail at integer $k$, pass $k-1$ when it is exactly representable.
/// - Approximate for some sample-size pairs
/// - Returns `NaN` if $m < 1$, $n < 1$, or $u$ is NaN
///
/// # See also
/// - [`cdf_cvm_2samp`]: cumulative distribution function of $U$
/// - [`cdf_cvm_inf`]: cumulative distribution function of the normalized limiting statistic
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
    let (p, s) = (m * n, m + n);
    let hi = p * p;
    let k = u as u128;
    if k >= hi {
        return f64::from(!sf);
    }

    let g = gcd(m, n);
    // Each even residue period has a tie at its midpoint.
    let ties = if (s / g) % 2 == 0 { g } else { 0 };
    let lo = (2 * p * (4 * p - 1) + s * s - g * g + 3 * ties * ties) / 12;
    if k < lo {
        return f64::from(sf);
    }
    let stride = g + ties;
    // Moving the closest pair of unlike ranks past each other gives the second maximum.
    let top = k >= hi - (2 * p - s);
    let level = (k - lo) / stride;
    let k = lo + level * stride;
    let ranks = m == 2 && n <= RANK_LIMIT || m == 3 && (n + 1) * (n + 2) / 2 <= RANK_LIMIT;
    // With stride <= 2m, the budget implies m^2*n^3 <= 24*WORK_LIMIT.
    // The largest binomial coefficient this guard admits is C(112,56), which fits u128.
    if m == 1 || ranks || hi.div_ceil(6 * stride) < WORK_LIMIT / ((m / 2 + 1) * (n + 1)) {
        let count = if top {
            2
        } else if level == 0 {
            1 << ties
        } else if m == 1 {
            // With j observations before the singleton, 4U = 3n^2 + (2j-n)^2.
            let r = (4 * k - 3 * n * n).isqrt();
            2 * ((n + r) / 2) + 1 - n
        } else if ranks {
            let r2 = squared_radius(m, n, k);
            rank_count(m as u64, n as u64, 1, (0, n as u64), r2 + 1, None).into()
        } else {
            histogram_count(m, n, stride, level)
        };
        let total = comb(s, m);
        return exact_ratio(if sf == top { count } else { total - count }, total);
    }
    if m <= SMALL_SAMPLE {
        return small_sample_tail(m, n, level, lo, stride, sf);
    }
    // Unlike in SciPy, split equal samples at the middle pooled rank. Each endpoint has fewer than
    // 2^n prefixes.
    if m == n && n <= u128::BITS.into() {
        let total = comb(BigUint::from(s), BigUint::from(n));
        let count = if top {
            2_u8.into()
        } else {
            equal_count(n as usize, level as usize)
        };
        return rounded_div(if sf == top { count } else { &total - count }, &total);
    }

    let log_total = binomln(s as f64, m as f64);
    let first = (ties as f64 * LN_2 - log_total).exp();
    let last = (LN_2 - log_total).exp();
    let (cdf, survival) = if top {
        (1.0 - last, last)
    } else if level == 0 {
        (first, 1.0 - first)
    } else {
        limiting_tails((standardized(p, s, k, stride) + Dd::ONE / 6.0).hi)
    };
    if sf {
        survival.clamp(last, 1.0 - first)
    } else {
        cdf.clamp(first, 1.0 - last)
    }
}

/// Count sparse tails and match the remaining cutoffs to a finite reference.
fn small_sample_tail(m: u128, n: u128, level: u128, lo: u128, stride: u128, sf: bool) -> f64 {
    let (p, s) = (m * n, m + n);
    let total = comb(BigUint::from(s), BigUint::from(m));
    let ratio = |count: u128, complement| {
        let count = if complement {
            &total - count
        } else {
            count.into()
        };
        rounded_div(count, &total)
    };
    let base = squared_radius(m, n, lo);
    let unit = 4 * m * stride;
    let radius = |q: u128| base + unit * q;
    // A width >= the integer radius separates the rank intervals.
    // Reducing n by multiples of 2m translates their centers by integers.
    let step = 2 * m;
    let compact = |r| n - n.saturating_sub(r) / step * step;
    // Balance width h against h^2/(4*m*stride) score levels.
    let slots = COMPACT_LIMIT / (m / 2 + 1);
    let h = compact(((slots * unit) as f64).cbrt() as u128);
    // Beyond the inscribed ball keep at most one rank budget per row.
    let levels = (1 + (h * h - base) / unit).max(RANK_LIMIT / (n + 1));
    let last_level = levels.min(slots / (h + 1)) - 1;
    let lower = |q| ratio(histogram_count(m, compact(radius(q).isqrt()), stride, q), sf);
    if level <= last_level {
        return lower(level);
    }
    let hi = p * p;
    let k = lo + level * stride;
    let deficit = hi - k;
    let budget = RANK_LIMIT as u64;
    let upper = |d| {
        let mut work = budget;
        let r2 = squared_radius(m, n, hi - d);
        let count = rank_count(m as u64, n as u64, 1, (0, n as u64), r2 + 1, Some(&mut work));
        (count, budget - work)
    };
    let upper_ratio = |count: u64| ratio(count.into(), !sf);
    // Unlike in SciPy, split the larger sample when the histogram rows over the smaller sample hold
    // fewer than COMPACT_LIMIT levels in total, the total count fits in u128 and the entries fit in
    // u64. Try the sparse upper tail first, without probing for an approximation floor.
    if (hi - lo) / stride < COMPACT_LIMIT / (m + 1)
        && total.bits() <= u128::BITS.into()
        && comb(n / 2 + m, m) <= u64::MAX.into()
    {
        let (count, cost) = upper(deficit);
        return if cost < budget {
            upper_ratio(count)
        } else {
            let count =
                half_sample_count::<u64>(n as usize, m as usize, stride as usize, level as usize);
            ratio(count, sf)
        };
    }
    let total_f = total.to_f64().unwrap();
    let r2 = radius(level);
    let join = n * n;
    // Erode the inscribed ball by half a cell diagonal.
    let inner = n as f64 - m as f64 * (m as f64).sqrt();
    let norm = gamma(1.0 + m as f64 / 2.0) * total_f;
    let ball_cdf = |r2: u128| {
        let r = ((r2 + unit / 2) as f64).sqrt();
        let cdf = (SQRT_PI * r / step as f64).powi(m as i32) / norm;
        // Cap at the join count once the eroded volume bound no longer suffices.
        if r > inner && (1 + n / m).saturating_pow(m as u32 - 1) <= RANK_LIMIT {
            let count = rank_count(m as u64, n as u64, 1, (0, n as u64), join + 1, None);
            cdf.min(ratio(count.into(), false))
        } else {
            cdf
        }
    };
    let tail = if r2 <= join {
        let cdf = ball_cdf(r2);
        if sf { 1.0 - cdf } else { cdf }
    } else {
        // Completed geometric probes supply a fixed floor at the work boundary.
        let (mut probe, mut floor, mut spent) = (stride, 2, 0);
        while spent < budget {
            let (count, cost) = upper(probe);
            if cost == budget {
                break;
            }
            if probe >= deficit {
                return upper_ratio(if probe == deficit {
                    count
                } else {
                    upper(deficit).0
                });
            }
            floor = count;
            spent += cost;
            probe = (probe + probe.div_ceil(2)).min(hi - lo);
        }
        // The nearest odd multiple of m gives the reference pair stride 2m.
        let h = m * (2 * (p.min(REFERENCE_PRODUCT) / (2 * m * m)) + 1);
        let (ph, sh) = (m * h, m + h);
        let (ah, scale_h) = moments(ph, sh);
        let t_h = ah / 6.0 + standardized(p, s, k, stride).hi * scale_h;
        let u_h = ph as f64 * ((4 * ph - 1) as f64 / 6.0 + sh as f64 * t_h);
        let q = rank_tail(m as i32, h as i32, u_h, true);
        let (corner, cap) = corner_count(m, n, deficit as f64 - stride as f64 / 2.0);
        let cap = (cap / total_f).min(1.0 / (h * h) as f64);
        let c = (corner / total_f).min(cap);
        // Blend over one endpoint-pair cell of the reference. Both terms increase with q and c.
        let q = (q - cap).max(0.0) + (cap + q.min(cap)) / (1.0 + cap / c);
        let first = ball_cdf(join);
        if sf {
            q.min(1.0 - first).max(upper_ratio(floor))
        } else {
            (1.0 - q).max(first).min(upper_ratio(floor))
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

/// Center the midpoint-corrected statistic in units of sqrt(45) standard deviations.
fn standardized(p: u128, s: u128, k: u128, stride: u128) -> Dd {
    // Anderson (1962), eqs. 9 and 15, with integer centering before conversion.
    let t = (6 * k - p * (4 * p - 1) + 3 * stride) as f64 / (6 * p * s) as f64;
    let (a, scale) = moments(p, s);
    (Dd::from(t) - Dd::from(a) / 6.0) / scale
}

/// Return six times the mean and sqrt(45) times the standard deviation of T.
fn moments(p: u128, s: u128) -> (f64, f64) {
    let a = 1.0 + 1.0 / s as f64;
    (a, (a * (a - 0.75 * s as f64 / p as f64)).sqrt())
}

/// Estimate the number of orders near the two separated corners and its cap.
fn corner_count(m: u128, n: u128, deficit: f64) -> (f64, f64) {
    // In rank gaps, shifting each unit cell by 1/2 gives an orthant simplex.
    // Its weighted radius r has deficit r - a*r^2 after averaging the quadratic
    // over directions uniform on the simplex face.
    let weight = |i| (n * (m * m - i * i) + m * (m * (m + 1) - i * (i + 1)) / 2) as f64;
    // Sum (w_i - m*(i+1)^2/2)/2 over the gaps.
    let shift = (m * (m + 1) * (2 * n * (4 * m - 1) + m * (2 * m + 1))) as f64 / 24.0;
    let (mut prod, mut sum_sq) = (1.0, 0.0);
    let (mut sum, mut squares, mut a) = (0.0, 0.0, 0.0);
    for i in 0..m {
        let w = weight(i);
        let w2 = w * w;
        prod *= w * (i + 1) as f64;
        sum_sq += w2;
        sum += w.recip();
        squares += w2.recip();
        a += sum * sum + squares;
    }
    a /= (m + 1) as f64;
    // Stop before a gap can span the sample, the two corners overlap, or r turns.
    let cap = (n as f64 * weight(m - 1).min(weight(0) / 2.0)).min(0.5 / a);
    let m = m as f64;
    let end = cap * (1.0 - a * cap);
    let e = (deficit + shift).min(end);
    let r = 2.0 * e / (1.0 + (1.0 - 4.0 * a * e).max(0.0).sqrt());
    let variance = m * (m - 1.0) * sum_sq / 24.0;
    let count = |r: f64, e: f64| 2.0 * r.powi(m as i32) / prod * (-variance / (e * e)).exp();
    (count(r.min(cap), e), count(cap, end))
}

/// Bound the sum of (2m*j_i - (2i-1)*n)^2 for scores U <= k.
fn squared_radius(m: u128, n: u128, k: u128) -> u128 {
    4 * m * k - m * (8 * m * m + 1) / 3 * n * n
}

/// Count a lower tail or budgeted reflected upper tail by rank intervals.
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
    let mut ranks = start..=end;
    if ranks.any(&mut visit) {
        ranks.rev().any(visit);
    }
    count
}

/// Count orders through the histogram level using fixed-width coefficients.
fn histogram_count(m: u128, n: u128, stride: u128, level: u128) -> u128 {
    let count = if comb(n + m / 2, m / 2) <= u32::MAX.into() {
        half_sample_count::<u32>
    } else {
        half_sample_count::<u128>
    };
    count(m as usize, n as usize, stride as usize, level as usize)
}

/// Count paths on the U lattice, splitting at the middle observation of the first sample.
fn half_sample_count<T>(m: usize, n: usize, stride: usize, k: usize) -> u128
where
    T: Copy + Zero + One + AddAssign + Into<u128>,
{
    // U = (mn)^2 + sum_j [n*i_j^2 - m*(2j-1)*i_j], with i_j first-sample observations before the
    // j-th second-sample observation.
    let mut row = vec![Vec::new(); n + 1];
    row[0].push(T::one());
    let mut left = None;
    for i in 0..=m / 2 {
        // `left` holds the paths with i_j < ceil(m/2). The reversed suffix gives the rest.
        if 2 * i == m {
            left = Some(row.clone());
        }
        for j in 1..=n {
            let a = m * (2 * j - 1);
            let b = (a + n) / (2 * n);
            // Subtract the minimum at the nearest integer b. The minima are nondecreasing.
            let shift = i.abs_diff(b) * (n * (i + b)).abs_diff(a) / stride;
            let (prev, rest) = row.split_at_mut(j);
            let above = &prev[j - 1];
            let counts = &mut rest[0];
            let len = above.len().min((k + 1).saturating_sub(shift));
            if len == 0 {
                continue;
            }
            counts.resize(counts.len().max(len + shift), T::zero());
            for (to, &from) in counts[shift..].iter_mut().zip(&above[..len]) {
                *to += from;
            }
        }
    }
    let left = left.as_ref().unwrap_or(&row);
    left.iter()
        .zip(row.iter().rev())
        .map(|(a, b)| join_count::<_, u128>(a, b, k))
        .sum()
}

/// Count pairs of histogram entries whose levels sum to at most the limit.
fn join_count<T, U>(left: &[T], right: &[T], limit: usize) -> U
where
    T: Copy + Zero + Into<u128>,
    U: Zero + From<u128> + AddAssign + Mul<u128, Output = U>,
{
    let a = left.len().min(limit + 1);
    let b = right.len().min(limit + 1 - a);
    let mut sum: u128 = right[..b].iter().map(|&v| v.into()).sum();
    let tail = right[b..].iter().copied().chain(iter::repeat(T::zero()));
    let mut count = U::zero();
    for (&v, w) in left[..a].iter().rev().zip(tail) {
        sum += w.into();
        count += U::from(sum) * v.into();
    }
    count
}

/// Count equal-sample walks by absolute rank gap d (Xiao et al., 2006, eq. 9).
fn equal_count(n: usize, k: usize) -> BigUint {
    // Crossing from d to d+1 and back costs ((d+1)^2 + d^2 - 1)/4 levels. Charge it on descent. The
    // d ascents per half pair up at the join, costing (d^3 - d)/6 in total.
    let mut row = vec![vec![1_u128]; n + 1];
    let mut count = BigUint::zero();
    for down in 1..=n / 2 {
        for d in 0..=n - 2 * down {
            let shift = d * (d + 1) / 2;
            let extra = (d * d * d - d) / 6;
            // Rows from d on go stale but cannot reach the limit, since any walk reaching gap d has
            // level >= (d^3 - d)/6.
            let Some(limit) = k.checked_sub(extra) else {
                break;
            };
            let (left, rest) = row.split_at_mut(d);
            let (to, right) = rest.split_first_mut().unwrap();
            let above = &right[0];
            // Both signs of the gap give the same counts, and meet at d = 0.
            let below = left.last().unwrap_or(above);
            to.clear();
            to.extend_from_slice(&below[..below.len().min(limit + 1)]);
            to.resize(to.len().max((shift + above.len()).min(limit + 1)), 0);
            for (v, &w) in to.iter_mut().skip(shift).zip(above) {
                *v += w;
            }
            if 2 * down + d == n {
                let pairs = if 2 * n <= u128::BITS as usize {
                    join_count::<_, u128>(to, to, limit).into()
                } else {
                    join_count::<_, BigUint>(to, to, limit)
                };
                count += pairs << usize::from(d != 0);
            }
        }
    }
    count
}

/// Invert the limiting MGF sqrt(y/sin(y)), y = sqrt(2s), on its first cut [pi, 2pi].
fn limiting_survival(x: f64) -> f64 {
    /// Exponent offsets and weights of the midpoint panels.
    static NODES: LazyLock<[(f64, f64); PANELS]> = LazyLock::new(|| {
        array::from_fn(|i| {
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
    /// Survival probability at the start of the direct integral.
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
