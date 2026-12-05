use core::f64::consts::LN_2;

use crate::utils::{SQRT_PI, pow2};
use crate::xsf::cephes::dd_real::ldexp_f64;
use crate::{kolmogc, kolmogorov, pow_rising, sinpi};

/// Match SciPy's automatic exact range.
const MAX_EXACT_N: i64 = 10_000;
/// Budget in cell updates for inexpensive unbalanced pairs beyond the size limit.
const MAX_WORK: i64 = 1 << 22;
/// Diagonal setup costs about eight cell updates in the narrow-band timings.
const DIAGONAL_COST: i64 = 8;
/// Smooth the size transition over 1/32 of either budget threshold.
const JOIN_WIDTH: f64 = 1.0 / 32.0;
/// Keep small probabilities normal until the final rounding.
const SCALE: f64 = pow2(f64::MAX_EXP / 2);
/// Log of half the smallest subnormal.
const LOG_ZERO: f64 = (f64::MIN_EXP as f64 - f64::MANTISSA_DIGITS as f64 - 1.0) * LN_2;
/// Log of half the gap immediately below one.
const LOG_ONE_GAP: f64 = -(f64::MANTISSA_DIGITS as f64 + 1.0) * LN_2;

/// Cumulative distribution function of the two-sided two-sample Kolmogorov-Smirnov statistic
///
/// # Definition
///
/// $$ P(D_{m,n} \le x), \qquad D_{m,n} = \sup_t \left|\hat F_m(t) - \hat G_n(t)\right| $$
///
/// where $\hat F_m$ and $\hat G_n$ are the empirical CDFs of independent samples of sizes $m$ and
/// $n$ from a common continuous distribution [^Hodges].
///
/// - Support: $k/L$ for integers $\lfloor (m+n)/(2g) \rfloor \le k \le L$, with $g = \gcd(m, n)$
///   and $L = \mathrm{lcm}(m, n)$
/// - The `f64` nearest to $k/L$ counts as $k/L$
/// - NaN if $m < 1$, $n < 1$, or $x$ is NaN
///
/// [^Hodges]: Hodges, [The Significance Probability of the Smirnov Two-Sample
///     Test](https://doi.org/10.1007/BF02589501), 1958.
///
/// # See also
///
/// - [`kolmogn2c`]: Survival function of $D_{m,n}$
/// - [`crate::kolmogn1`]: CDF of the one-sample statistic $D_n$
/// - [`crate::kolmogc`]: CDF of the limiting distribution of $\sqrt{mn/(m+n)}D_{m,n}$
#[must_use]
pub fn kolmogn2(m: i32, n: i32, x: f64) -> f64 {
    probability(m, n, x, false)
}

/// Survival function of the two-sided two-sample Kolmogorov-Smirnov statistic
///
/// # Definition
///
/// $$ P(D_{m,n} > x), \qquad D_{m,n} = \sup_t \left|\hat F_m(t) - \hat G_n(t)\right| $$
///
/// where $\hat F_m$ and $\hat G_n$ are the empirical CDFs of independent samples of sizes $m$ and
/// $n$ from a common continuous distribution [^Hodges].
///
/// - Support: $k/L$ for integers $\lfloor (m+n)/(2g) \rfloor \le k \le L$, with $g = \gcd(m, n)$
///   and $L = \mathrm{lcm}(m, n)$
/// - The `f64` nearest to $k/L$ counts as $k/L$
/// - NaN if $m < 1$, $n < 1$, or $x$ is NaN
///
/// [^Hodges]: Hodges, [The Significance Probability of the Smirnov Two-Sample
///     Test](https://doi.org/10.1007/BF02589501), 1958.
///
/// # See also
///
/// - [`kolmogn2`]: Cumulative distribution function of $D_{m,n}$
/// - [`crate::kolmogn1c`]: Survival function of the one-sample statistic $D_n$
/// - [`crate::kolmogorov`]: Survival function of the limiting distribution of
///   $\sqrt{mn/(m+n)}D_{m,n}$
#[must_use]
pub fn kolmogn2c(m: i32, n: i32, x: f64) -> f64 {
    probability(m, n, x, true)
}

/// Select a direct tail and complement it when needed.
fn probability(m: i32, n: i32, x: f64, sf: bool) -> f64 {
    if m <= 0 || n <= 0 || x.is_nan() {
        return f64::NAN;
    }
    if x <= 0.0 || x >= 1.0 {
        return f64::from((x >= 1.0) != sf);
    }

    let (m, n) = (i64::from(m.max(n)), i64::from(m.min(n)));
    let (mut g, mut r) = (m, n);
    while r != 0 {
        (g, r) = (r, g % r);
    }
    let (a, b) = (m / g, n / g);
    let lcm = a * n;
    let k = lattice_floor(x, lcm);

    // Every residue modulo a + b occurs before the path returns to zero.
    if k < (a + b) / 2 {
        return f64::from(sf);
    }
    if n == 1 {
        // The single observation has a uniform rank among m + 1 observations.
        let inside = 2 * k - m + 1;
        let count = if sf { m + 1 - inside } else { inside };
        return count as f64 / (m + 1) as f64;
    }

    let work = (m + 1) * (n + 1) + DIAGONAL_COST * (m + n);
    if m <= MAX_EXACT_N || work <= MAX_WORK {
        return exact(m, n, a, b, k, sf);
    }

    let z = limit(m, n, k, lcm);
    let approx = if sf { kolmogorov(z) } else { kolmogc(z) };
    let ratio = (m as f64 / MAX_EXACT_N as f64).min(work as f64 / MAX_WORK as f64);
    let t = (ratio - 1.0) / JOIN_WIDTH;
    if t >= 1.0 {
        return approx;
    }
    // The weight depends only on the sizes, preserving the ordering in the threshold.
    let w = t * t;
    (1.0 - w) * exact(m, n, a, b, k, sf) + w * approx
}

/// Compute the smaller tail directly, using a bound when its contribution rounds away.
fn exact(m: i64, n: i64, a: i64, b: i64, k: i64, sf: bool) -> f64 {
    let h = k + 1;
    let d = h as f64 / (a * n) as f64;
    let total = (m + n) as f64;
    let ne = (m * n) as f64 / total;
    let upper = 2.0 * ne * d * d >= 1.0;
    let p = if m == n {
        if upper {
            square_sf(n, h)
        } else {
            square_cdf(n, h)
        }
    } else {
        // Sum Hoeffding bounds for the hypergeometric count at each pooled rank.
        let log_bound = (2.0 * total).ln() - 2.0 * ne * (m as f64 / total) * d * d;
        if log_bound < if sf { LOG_ZERO } else { LOG_ONE_GAP } {
            return f64::from(!sf);
        }
        band(m, n, a, b, k, upper)
    };
    if upper == sf { p } else { 1.0 - p }
}

/// Unlike in xsf, approximate large samples with a continuity and crossing-rate correction.
fn limit(m: i64, n: i64, k: i64, lcm: i64) -> f64 {
    let total = (m + n) as f64;
    let ne = (m * n) as f64 / total;
    // Interpolate the offset between 1/6 and 1/4 effective-size steps as the sizes balance.
    let gap = (m - n) as f64;
    let off = if m == n {
        1.0
    } else {
        0.5 + lcm as f64 / ne * (0.25 - (gap / m as f64).sqrt() / 12.0)
    };
    let d = ((k as f64 + off) / lcm as f64).min(1.0);
    let rest = (((lcm - k) as f64 - off) / lcm as f64).max(0.0);
    let skew = gap / total;
    let q = d * skew;
    let excess = excess_rate(d, rest) - excess_rate(q, rest + (2 * n) as f64 / total * d);

    // Symmetric crossing entropy, adjusted to the optimal quartic rate at zero and the exact
    // binomial exponent at one. The quadratic uses the equal-size half-step variance correction.
    let p = ne / total;
    let w = (1.0 - p) / (1.5 - 3.0 * p);
    let d2 = d * d;
    ((ne - 0.25) * d2 + (w + (1.0 - w) * d2) * (total / 4.0) * excess).sqrt()
}

/// (1+d)*ln(1+d) + (1-d)*ln(1-d) - d*d.
fn excess_rate(d: f64, rest: f64) -> f64 {
    let squared = d * d;
    if d <= 0.125 {
        // Start at d^4 to avoid cancellation. Each term is at most 1/64 of the preceding one.
        let mut power = squared * squared;
        let mut sum = 0.0;
        for j in 2.. {
            let term = power / f64::from(j * (2 * j - 1));
            if term <= f64::EPSILON * sum {
                break;
            }
            sum += term;
            power *= squared;
        }
        return sum;
    }
    let lower = if rest == 0.0 { 0.0 } else { rest * rest.ln() };
    (1.0 + d) * d.ln_1p() + lower - squared
}

/// Unlike in xsf, use a CDF cut on the rounded lattice instead of snapping x to it.
fn lattice_floor(x: f64, lcm: i64) -> i64 {
    // The upper midpoint rounds to x only when its mantissa is even.
    let fraction = f64::MANTISSA_DIGITS - 1;
    let bit = 1 << fraction;
    let bits = x.to_bits();
    let exp = (bits >> fraction) as u32;
    let mantissa = (bits & (bit - 1)) | bit;
    let shift = f64::MAX_EXP as u32 + fraction - exp;
    let midpoint = u128::from(2 * mantissa + 1) * lcm as u128;
    (midpoint - u128::from(mantissa & 1))
        .checked_shr(shift)
        .unwrap_or(0) as i64
}

/// Hodges' reflection sum, factored into successive binomial ratios.
fn square_sf(n: i64, h: i64) -> f64 {
    // The kth binomial ratio is at most exp(-(k^2 - 1)*rate) times the first.
    let rate = (h * h) as f64 / (n as f64 + 0.5);
    if rate > LN_2 - LOG_ZERO {
        return 0.0;
    }
    let blocks = ((1.0 - f64::EPSILON.ln() / rate).sqrt() as i64).min(n / h);
    let mut p = 0.0;
    for block in (0..blocks).rev() {
        let off = block * h;
        let scale = if block == 0 { SCALE } else { 1.0 };
        let r = (0..h).fold(scale, |r, j| (n - off - j) as f64 * r / (n + off + j + 1) as f64);
        p = r * (1.0 - p);
    }
    (2.0 * p) / SCALE
}

/// Unlike in xsf, sum the positive eigenmode weights for paths between the two barriers.
fn square_cdf(n: i64, h: i64) -> f64 {
    // The walk has 2*h - 1 states. Only odd modes contribute at the central state.
    let n = n as f64;
    let norm = (2.0 * SQRT_PI / h as f64) * pow_rising(n + 0.5, 0.5);
    if h == 2 {
        return ldexp_f64(norm, -(n as i32));
    }
    let log_mode = |j| {
        let s = sinpi(j as f64 / (2 * h) as f64);
        n * (-s * s).ln_1p()
    };
    let lead = log_mode(1);
    let mut sum = 1.0;
    for j in (3..h).step_by(2) {
        let term = (log_mode(j) - lead).exp();
        if term <= f64::EPSILON * sum {
            break;
        }
        sum += term;
    }
    let p = lead.exp();
    if p.is_normal() {
        (norm * sum) * p
    } else {
        (lead + (norm * sum).ln()).exp()
    }
}

/// Unlike in xsf, propagate either tail along anti-diagonals that share the same denominator.
fn band(m: i64, n: i64, a: i64, b: i64, k: i64, sf: bool) -> f64 {
    let edge = if sf { SCALE } else { 0.0 };
    let mut row = vec![edge; n as usize + 2];
    let mut next = row.clone();
    row[1] = SCALE - edge;
    let width = a + b;
    for s in 1..=m + n {
        let mid = b * s;
        let lo = (mid - k + width - 1).div_euclid(width).max(s - m).max(0) as usize;
        let hi = ((mid + k) / width).min(s).min(n) as usize;
        // Slots are offset by one. The high end only grows, so it needs no reset.
        next[lo] = edge;
        let total = s as f64;
        let inv = 1.0 / total;
        let left = &row[lo..=hi];
        let right = &row[lo + 1..=hi + 1];
        for (j, ((out, &l), &r)) in next[lo + 1..=hi + 1]
            .iter_mut()
            .zip(left)
            .zip(right)
            .enumerate()
        {
            let j = (j + lo) as f64;
            *out = (j * l + (total - j) * r) * inv;
        }
        core::mem::swap(&mut row, &mut next);
    }
    (row[n as usize + 1] / SCALE).min(1.0)
}
