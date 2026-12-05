use core::f64::consts::{FRAC_1_SQRT_2, LN_2, PI};

use crate::utils::{MIN_SUBNORMAL_EXP, SQRT_PI, SQRT_TAU, gcd, mul_exp, pow2};
use crate::xsf::cephes::dd_real::ldexp_f64;
use crate::{binomln, comb, kolmogc, kolmogorov, pow_rising, sinpi};

/// Larger-sample cutoff for diagonal counting, matching SciPy's automatic exact range.
const EXACT_DIAGONAL_SIZE_LIMIT: f64 = 10_000.0;
/// Hard limit on hypergeometric terms and state setup in one rank pass.
const RANK_KERNEL_WORK_LIMIT: i64 = 1 << 19;
/// At most two checkpoints per smaller-sample observation, plus the final rank.
const RANK_CHECKPOINT_LIMIT: i64 = 1 << 15;
/// Diagonal setup costs about eight cell updates in the narrow-band timings.
const DIAGONAL_SETUP_COST: f64 = 8.0;
/// Smaller-sample cutoff for exact rank transfers, whose cost is independent of the larger size.
const EXACT_RANK_SIZE_LIMIT: f64 = 512.0;
/// Below z=1/2 the omitted second CDF eigenmode is smaller than exp(-4*pi^2).
const NARROW_STRIP_CUTOFF: f64 = 0.5;
/// Smallest z at which to evaluate the central estimate for a lower-tail overlap.
const NARROW_STRIP_OVERLAP_START: f64 = NARROW_STRIP_CUTOFF / 2.0;
/// Above z=3 the second Kolmogorov harmonic is below 1e-23 relative to the first.
const FIRST_CROSSING_CUTOFF: f64 = 3.0;
/// Smallest z for the upper-tail overlap with the central estimate.
const FIRST_CROSSING_OVERLAP_START: f64 = 2.0;
/// Wide enough to join the two lower-tail estimates inside z=0.35 to 0.5.
const CDF_OVERLAP_START: f64 = pow2(-7);
/// Join the two upper-tail estimates inside z=2 to 3.
const SURVIVAL_OVERLAP_START: f64 = pow2(-16);
/// Hard limit on diagonal setup and band updates in one pass.
const DIAGONAL_WORK_LIMIT: f64 = 3.0 * pow2(20);
/// Midpoint panels resolve the O(1/z) relative peak width even near f64 underflow at z near 19.
const FIRST_CROSSING_PANELS: i64 = 4096;
/// Keep small probabilities normal until the final rounding.
const PATH_PROBABILITY_SCALE: f64 = pow2(f64::MAX_EXP / 2);
/// Quarter of the least subnormal on the scaled row, leaving room for accumulated roundoff.
const SCALED_ZERO_CDF: f64 = pow2(f64::MAX_EXP / 2 + MIN_SUBNORMAL_EXP - 2);
/// Log of half the smallest subnormal.
const LOG_HALF_MIN_SUBNORMAL: f64 =
    (f64::MIN_EXP as f64 - f64::MANTISSA_DIGITS as f64 - 1.0) * LN_2;
/// Log of half the gap immediately below one.
const LOG_HALF_ULP_BELOW_ONE: f64 = -(f64::MANTISSA_DIGITS as f64 + 1.0) * LN_2;

/// Cumulative distribution function of the two-sided two-sample Kolmogorov-Smirnov statistic
///
/// # Definition
///
/// $$ P(D_{m,n} \le x), \qquad D_{m,n} = \sup_t \left|\hat F_m(t) - \hat G_n(t)\right| $$
///
/// where the empirical CDFs use $m$ and $n$ independent draws from one continuous law [^Hodges].
///
/// - Support: contained in the lattice $k/L$ for integers $\lfloor (m+n)/(2g) \rfloor \le k \le L$,
///   with $g=\gcd(m,n)$ and $L=\mathrm{lcm}(m,n)$. The nearest `f64` to $k/L$ counts as $k/L$.
/// - Approximate for some large $m$ and $n$
/// - NaN if $m < 1$, $n < 1$, or $x$ is NaN
///
/// [^Hodges]: Hodges, [The Significance Probability of the Smirnov Two-Sample
///     Test](https://doi.org/10.1007/BF02589501), 1958.
///
/// # See also
///
/// - [`kolmogn2c`]: Survival function of $D_{m,n}$
/// - [`crate::kolmogn1`]: Cumulative distribution function of the one-sample statistic
#[must_use]
pub fn kolmogn2(m: i32, n: i32, x: f64) -> f64 {
    empirical_distance_tail(m, n, x, false)
}

/// Survival function of the two-sided two-sample Kolmogorov-Smirnov statistic
///
/// # Definition
///
/// $$ P(D_{m,n} > x), \qquad D_{m,n} = \sup_t \left|\hat F_m(t) - \hat G_n(t)\right| $$
///
/// where the empirical CDFs use $m$ and $n$ independent draws from one continuous law [^Hodges].
///
/// - Support: contained in the lattice $k/L$ for integers $\lfloor (m+n)/(2g) \rfloor \le k \le L$,
///   with $g=\gcd(m,n)$ and $L=\mathrm{lcm}(m,n)$. The nearest `f64` to $k/L$ counts as $k/L$.
/// - Approximate for some large $m$ and $n$
/// - NaN if $m < 1$, $n < 1$, or $x$ is NaN
///
/// [^Hodges]: Hodges, [The Significance Probability of the Smirnov Two-Sample
///     Test](https://doi.org/10.1007/BF02589501), 1958.
///
/// # See also
///
/// - [`kolmogn2`]: Cumulative distribution function of $D_{m,n}$
/// - [`crate::kolmogn1c`]: Survival function of the one-sample statistic
#[must_use]
pub fn kolmogn2c(m: i32, n: i32, x: f64) -> f64 {
    empirical_distance_tail(m, n, x, true)
}

/// Select a direct tail and complement it when needed.
fn empirical_distance_tail(m: i32, n: i32, x: f64, sf: bool) -> f64 {
    if m <= 0 || n <= 0 || x.is_nan() {
        return f64::NAN;
    }
    if x <= 0.0 || x >= 1.0 {
        return f64::from((x >= 1.0) != sf);
    }

    let (m, n) = (i64::from(m.max(n)), i64::from(m.min(n)));
    let g = gcd(m, n);
    let (a, b) = (m / g, n / g);
    let lcm = a * n;
    let k = rounded_lattice_floor(x, lcm);

    // Every residue modulo a + b occurs before the path returns to zero.
    let first = (a + b) / 2;
    if k < first {
        return f64::from(sf);
    }
    let total = m + n;
    if n <= 2 || total <= i64::from(f64::MANTISSA_DIGITS) {
        return integer_path_tail(m, n, a, b, k, sf);
    }
    if k == first && m != n {
        // The count at each rank is forced except for one tie per period when a+b is even.
        let ties = if (a + b) % 2 == 0 { g } else { 0 };
        let log_cdf = ties as f64 * LN_2 - binomln(total as f64, n as f64);
        return if sf { -log_cdf.exp_m1() } else { log_cdf.exp() };
    }
    let h = k + 1;
    let z = (h as f64 / lcm as f64) * ((m * n) as f64 / total as f64).sqrt();
    // Sum Hoeffding bounds for the hypergeometric count at each pooled rank.
    let log_roundoff = if sf {
        LOG_HALF_MIN_SUBNORMAL
    } else {
        LOG_HALF_ULP_BELOW_ONE
    };
    if (2.0 * total as f64).ln() - 2.0 * z * z * (m as f64 / total as f64) < log_roundoff {
        return f64::from(!sf);
    }

    let upper = z >= FRAC_1_SQRT_2;
    let direct = |p, is_sf| if is_sf == sf { p } else { 1.0 - p };
    if m == n {
        let p = if upper {
            equal_sample_reflection_tail(n, h)
        } else {
            equal_sample_eigenmode_cdf(n, h)
        };
        return direct(p, upper);
    }

    let diagonal_ratio = m as f64 / EXACT_DIAGONAL_SIZE_LIMIT;
    let rank_ratio = n as f64 / EXACT_RANK_SIZE_LIMIT;
    let ratio = diagonal_ratio.min(rank_ratio);
    if ratio > 1.0 && z < NARROW_STRIP_OVERLAP_START {
        return direct(narrow_strip_cdf(m, n, a, b, k), false);
    }
    let exact = || {
        let p = if rank_ratio < diagonal_ratio || m > n * n {
            // Rank transfers cost at most O(n^3), versus O(m*n) cells in the full band.
            rank_count_tail(m, n, a, b, k, upper)
        } else {
            diagonal_path_tail(m, n, a, b, k, upper)
        };
        p.map(|(p, work_ratio)| (direct(p, upper), work_ratio))
    };
    let approx = || {
        let (p, start, is_sf) = if z < NARROW_STRIP_CUTOFF {
            (narrow_strip_cdf(m, n, a, b, k), CDF_OVERLAP_START, false)
        } else if z > FIRST_CROSSING_OVERLAP_START {
            let p = first_crossing_survival(m, n, a, b, k);
            if z >= FIRST_CROSSING_CUTOFF {
                return direct(p, true);
            }
            (p, SURVIVAL_OVERLAP_START, true)
        } else {
            return corrected_limiting_tail(m, n, k, lcm, sf);
        };
        let central = corrected_limiting_tail(m, n, k, lcm, is_sf);
        direct(combine_overlapping_tails(p, central, start), is_sf)
    };
    taper_at_budget(ratio, exact, approx)
}

/// Divide integer path counts after selecting the requested tail.
fn integer_path_tail(m: i64, n: i64, a: i64, b: i64, k: i64, sf: bool) -> f64 {
    let (inside, total) = match n {
        // The single observation has a uniform rank among m + 1 observations.
        1 => ((2 * k - m + 1) as u64, (m + 1) as u64),
        2 => {
            let total = (m + 2) * (m + 1) / 2;
            // Below 1/2 the rank intervals are disjoint. Above it the two excluded triangles
            // each contain choose(m-floor(k/b)+1, 2) pairs.
            let inside = if k < a {
                (k / b - (a - k + b - 1) / b + 1).pow(2)
            } else {
                let outside = m - k / b;
                total - outside * (outside + 1)
            };
            (inside as u64, total as u64)
        },
        _ => {
            // All counts fit in the significand when m + n is small enough.
            let mut row = [0_u64; f64::MANTISSA_DIGITS as usize / 2 + 1];
            row[0] = 1;
            for i in 0..=m {
                let lo = (b * i - k + a - 1).div_euclid(a).max(0) as usize;
                let hi = ((b * i + k) / a).min(n) as usize;
                let mut left = 0;
                for cell in &mut row[lo..=hi] {
                    left += *cell;
                    *cell = left;
                }
            }
            (row[n as usize], comb((m + n) as u64, n as u64))
        },
    };
    (if sf { total - inside } else { inside }) as f64 / total as f64
}

/// Taper from exact to approximate between one and two budgets, with zero slope at both ends.
fn taper_at_budget(
    ratio: f64,
    exact: impl FnOnce() -> Option<(f64, f64)>,
    approx: impl FnOnce() -> f64,
) -> f64 {
    let Some((first, work_ratio)) = (ratio < 2.0).then(exact).flatten() else {
        return approx();
    };
    let ratio = ratio.max(work_ratio);
    if ratio <= 1.0 {
        return first;
    }
    if ratio >= 2.0 {
        return approx();
    }
    let t = ratio - 1.0;
    let last = approx();
    // Fuse the weighted sum to retain subnormals.
    (t * t * (3.0 - 2.0 * t)).mul_add(last - first, first)
}

/// Map the last quarter of the work budget onto the taper interval [1, 2].
fn work_taper_ratio(work: f64, limit: f64) -> f64 {
    4.0 * (work / limit) - 2.0
}

/// Use the cheaper strip count, or the eigenmode estimate when the count exceeds its budget.
fn narrow_strip_cdf(m: i64, n: i64, a: i64, b: i64, k: i64) -> f64 {
    // A diagonal update uses two neighbors; a rank transfer sums a distribution at each state.
    let rank_work = 32.0 * n as f64 * rank_band_width(a + b, k);
    let exact = || {
        if diagonal_work(m + n, a + b, k) <= rank_work {
            diagonal_path_tail(m, n, a, b, k, false)
        } else {
            rank_count_tail(m, n, a, b, k, false)
        }
    };
    taper_at_budget(1.0, exact, || strip_eigenmode_cdf(m, n, a, b, k))
}

/// Upper bound on the number of counts per pooled rank.
fn rank_band_width(period: i64, k: i64) -> f64 {
    2.0 * (k + 1) as f64 / period as f64 + 1.0
}

fn diagonal_work(total: i64, period: i64, k: i64) -> f64 {
    total as f64 * (rank_band_width(period, k) + DIAGONAL_SETUP_COST)
}

/// Blend in probability space. Integrating a linear weight from p0 to 2*p0 gives two monotone
/// pieces whose sum is p when the estimates agree, including at the ends of the overlap.
fn combine_overlapping_tails(tail: f64, central: f64, p0: f64) -> f64 {
    if tail >= 2.0 * p0 && central >= 2.0 * p0 {
        return central;
    }
    let high = |p: f64| {
        let t = ((p - p0) / p0).clamp(0.0, 1.0);
        (p - 2.0 * p0).max(0.0) + (0.5 * p0) * t * t
    };
    tail - high(tail) + high(central)
}

/// Admissible smaller-sample counts at pooled rank r, given |(a+b)*j-b*r| <= k.
fn rank_count_bounds(m: i64, n: i64, period: i64, b: i64, k: i64, r: i64) -> (i64, i64) {
    let mid = b * r;
    let lo = (mid - k + period - 1).div_euclid(period).max(r - m).max(0);
    let hi = ((mid + k) / period).min(r).min(n);
    (lo, hi)
}

/// Propagate a tail by counting subsets of the ranks between band constraints.
fn rank_count_tail(m: i64, n: i64, a: i64, b: i64, k: i64, sf: bool) -> Option<(f64, f64)> {
    /// Mode weight leaves room for multiplication by the scaled row and summation.
    const HYPERGEOMETRIC_MODE_WEIGHT: f64 = pow2(f64::MAX_EXP / 4);

    if 2 * n + 1 > RANK_CHECKPOINT_LIMIT {
        return None;
    }
    let period = a + b;
    let mut stops = Vec::with_capacity((2 * n + 1) as usize);
    stops.push(m + n);
    // The count only increases. Check just before the upper bound rises and just after the lower
    // bound rises, at ranks where the jth selected observation can occur.
    for j in 1..=n {
        for r in [((j - 1) * period + k) / b + 1, (j * period - k - 1).div_euclid(b)] {
            if j <= r && r < m + j {
                stops.push(r);
            }
        }
    }
    stops.sort_unstable();
    stops.dedup();

    let edge = if sf { PATH_PROBABILITY_SCALE } else { 0.0 };
    let mut row = vec![PATH_PROBABILITY_SCALE - edge];
    let mut next = Vec::new();
    let mut prev = 0;
    let mut base = 0;
    let mut remaining = RANK_KERNEL_WORK_LIMIT;
    for r in stops {
        let span = r - prev;
        let (lo, hi) = rank_count_bounds(m, n, period, b, k, r);
        let value = |j: i64| row.get((j - base) as usize).copied().unwrap_or(edge);
        next.clear();
        for j in lo..=hi {
            // Given j selected ranks out of r, their number in the last span is hypergeometric.
            // Start at its mode. Scaling both the kernel and the row retains subnormal products.
            let mode = (j + 1) * (span + 1) / (r + 2);
            let mut norm = HYPERGEOMETRIC_MODE_WEIGHT;
            let mut sum = HYPERGEOMETRIC_MODE_WEIGHT * value(j - mode);
            let mut weight = HYPERGEOMETRIC_MODE_WEIGHT;
            let first = (j - prev).max(0);
            // Charge state setup and the mode as well as both sides of the kernel.
            remaining -= 4 + mode - first;
            if remaining < 0 {
                return None;
            }
            for h in (first + 1..=mode).rev() {
                weight *= (h * (prev - j + h)) as f64 / ((span - h + 1) * (j - h + 1)) as f64;
                norm += weight;
                sum += weight * value(j - h + 1);
            }
            weight = HYPERGEOMETRIC_MODE_WEIGHT;
            let last = span.min(j);
            for h in mode..last {
                remaining -= 1;
                if remaining < 0 {
                    return None;
                }
                weight *= ((span - h) * (j - h)) as f64 / ((h + 1) * (prev - j + h + 1)) as f64;
                norm += weight;
                sum += weight * value(j - h - 1);
                // Beyond the mode the remaining weights decrease. Outside a CDF row only their
                // contribution to the normalization matters.
                let bound = (last - h) as f64 * weight;
                let cdf_is_zero = !sf && j - h <= base;
                if bound <= f64::EPSILON * norm
                    && (cdf_is_zero || bound * PATH_PROBABILITY_SCALE <= f64::EPSILON * sum)
                {
                    break;
                }
            }
            next.push(sum / norm);
        }
        if !sf && next.iter().all(|&p| p <= SCALED_ZERO_CDF) {
            return Some((0.0, 1.0));
        }
        core::mem::swap(&mut row, &mut next);
        prev = r;
        base = lo;
    }
    let work = (RANK_KERNEL_WORK_LIMIT - remaining) as f64;
    Some((
        (row[0] / PATH_PROBABILITY_SCALE).min(1.0),
        work_taper_ratio(work, RANK_KERNEL_WORK_LIMIT as f64),
    ))
}

/// Approximate survival by doubling the one-sided first-crossing mass.
fn first_crossing_survival(m: i64, n: i64, a: i64, b: i64, k: i64) -> f64 {
    let last = n - k / a - 1;
    let total = binomln((m + n) as f64, n as f64);
    // A stride sharing a factor with b repeatedly samples the same subset of boundary residues.
    let mut step = (n + FIRST_CROSSING_PANELS - 1) / FIRST_CROSSING_PANELS;
    while gcd(step, b) != 1 {
        step += 1;
    }
    let log_scale = PATH_PROBABILITY_SCALE.ln();
    let sum = (0..=last).step_by(step as usize).fold(0.0, |sum, start| {
        let count = (last + 1 - start).min(step);
        let j = start + count / 2;
        // Keep the first exterior lattice point and use its cyclic ballot factor. The factor is
        // exact for unit upward steps and averages the final-step overshoot otherwise.
        let i = (a * j + k) / b + 1;
        let log_mass = binomln((i + j) as f64, j as f64)
            + binomln((m - i + n - j) as f64, (n - j) as f64)
            - total;
        let ballot = (b * i - a * j) as f64 / (b as f64 * (i + j) as f64);
        sum + count as f64 * ballot * (log_mass + log_scale).exp()
    });
    2.0 * sum / PATH_PROBABILITY_SCALE
}

/// Approximate the narrow-strip CDF by the leading eigenmode of the killed walk.
fn strip_eigenmode_cdf(m: i64, n: i64, a: i64, b: i64, k: i64) -> f64 {
    /// Quartic log-sinc denominator after factoring out pq*(1-pq), with q = 1-p.
    const QUARTIC_DENOMINATOR: f64 = 180.0 / 5.0;
    /// Sextic log-sinc denominator after factoring out pq*(1-pq)^2, with q = 1-p.
    const SEXTIC_DENOMINATOR: f64 = 2835.0 / 7.0;

    let total = (m + n) as f64;
    let p = n as f64 / total;
    let ne = (m * n) as f64 / total;
    let w = (k as f64 + 0.5) / (a + b) as f64 + mean_boundary_shift(a, b, p);
    // Expand log(sinc(theta)) - p*log(sinc(p*theta)) - q*log(sinc(q*theta)), with q = 1-p.
    let theta2 = (PI / (2.0 * w)).powi(2);
    let t = (1.0 - p * (1.0 - p)) * theta2;
    let rate = ne * theta2 * (0.5 + t * (1.0 / QUARTIC_DENOMINATOR + t / SEXTIC_DENOMINATOR));
    mul_exp(SQRT_TAU * ne.sqrt() / w, -rate)
}

/// Estimate the mean boundary shift from Spitzer's identity for the walk maximum.
fn mean_boundary_shift(a: i64, b: i64, p: f64) -> f64 {
    /// At smaller p the upward ladder height is at most p; using its skip-free limit costs O(p).
    const SKIP_FREE_FRACTION_CUTOFF: f64 = 1.0 / 1024.0;
    /// Sample several thousand ranks to resolve the fractional parts of r*p.
    const BOUNDARY_SHIFT_RANKS: i64 = 4096;
    /// Four times as many ranks halves the leading inverse-square-root error.
    const EXTRAPOLATION_FACTOR: i64 = 4;
    if b == 1 || p < SKIP_FREE_FRACTION_CUTOFF {
        // Unit upward jumps give mean overshoot p/2 and skew correction (1-2*p)/6.
        return (1.0 + p) / 6.0;
    }
    let v = p * (1.0 - p);
    // E[M_K] sums v*P(Bin(r-1,p)=floor(r*p)) over r=1..K.
    let accumulate = |(mean, mass), r| {
        let j = r * b / (a + b);
        let ratio = if (r + 1) * b / (a + b) == j {
            r as f64 * (1.0 - p) / (r - j) as f64
        } else {
            r as f64 * p / (j + 1) as f64
        };
        (mean + v * mass, mass * ratio)
    };
    let (short_mean, mass) = (1..=BOUNDARY_SHIFT_RANKS).fold((0.0, 1.0), accumulate);
    let (long_mean, _) = (BOUNDARY_SHIFT_RANKS + 1..=EXTRAPOLATION_FACTOR * BOUNDARY_SHIFT_RANKS)
        .fold((short_mean, mass), accumulate);
    // Extrapolate sqrt(2*K*v/pi) - E[M_K] to cancel the leading error.
    let root = (2.0 * BOUNDARY_SHIFT_RANKS as f64 * v / PI).sqrt();
    let scale = (EXTRAPOLATION_FACTOR as f64).sqrt();
    (scale * (scale * root - long_mean) - (root - short_mean)) / (scale - 1.0)
}

/// Correct the limiting distribution for lattice overshoot and the finite-sample crossing rate.
fn corrected_limiting_tail(m: i64, n: i64, k: i64, lcm: i64, sf: bool) -> f64 {
    /// Fitted boundary shift for equal samples, in effective-size units.
    const BALANCED_BOUNDARY_SHIFT: f64 = 1.0 / 4.0;
    /// Reciprocal of the shift difference between the equal-sample and one-sample limits, 1/4-1/6.
    const BOUNDARY_SHIFT_SPAN_DENOMINATOR: f64 = 12.0;
    /// The equal-sample reflection exponent uses ne - 1/4 at order d^2.
    const REFLECTION_RATE_CORRECTION: f64 = 1.0 / 4.0;

    let total = (m + n) as f64;
    let ne = (m * n) as f64 / total;
    // The square-root shift was fitted to path counts at z from 0.35 to 5 and size ratios 1 to 25.
    let gap = (m - n) as f64;
    let shift = BALANCED_BOUNDARY_SHIFT - (gap / m as f64).sqrt() / BOUNDARY_SHIFT_SPAN_DENOMINATOR;
    let off = 0.5 + lcm as f64 / ne * shift;
    let d = (k as f64 + off) / lcm as f64;
    let delta = (2 * n) as f64 / total * d;
    let q = gap / total * d;

    // E(d) = (1+d)log(1+d) + (1-d)log(1-d) - d^2. In the central region d < 0.14; expand
    // E(d)-E(q) in positive terms using d^2-q^2 = delta*(d+q) even for nearly equal arguments.
    let d2 = d * d;
    let q2 = q * q;
    let diff = delta * (d + q);
    let mut power = d2;
    let mut term = diff;
    let mut excess = 0.0;
    for j in 2.. {
        term = q2 * term + diff * power;
        let add = term / f64::from(j * (2 * j - 1));
        if add <= f64::EPSILON * excess {
            break;
        }
        excess += add;
        power *= d2;
    }

    // With s=m/total and H the binary entropy, minimize H(u+s*d)-s*H(u+d)-(1-s)*H(u) over u.
    // In z^2 (half the exponent) its quartic coefficient is 2*ne*(1-p)/9, versus ne*(1-2*p)/3
    // for the symmetric entropy. Their ratio w tapers to unit weight at d=1 to match the endpoint.
    let p = ne / total;
    let w = (1.0 - p) / (1.5 - 3.0 * p);
    let z = ((ne - REFLECTION_RATE_CORRECTION) * d2
        + (w + (1.0 - w) * d2) * (total / 4.0) * excess)
        .sqrt();
    if sf { kolmogorov(z) } else { kolmogc(z) }
}

/// Largest lattice numerator whose ratio rounds to at most x.
fn rounded_lattice_floor(x: f64, lcm: i64) -> i64 {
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
fn equal_sample_reflection_tail(n: i64, h: i64) -> f64 {
    // The kth binomial ratio is at most exp(-(k^2 - 1)*rate) times the first.
    let rate = (h * h) as f64 / (n as f64 + 0.5);
    if rate > LN_2 - LOG_HALF_MIN_SUBNORMAL {
        return 0.0;
    }
    let blocks = ((1.0 - f64::EPSILON.ln() / rate).sqrt() as i64).min(n / h);
    let ratio = |block: i64, scale| {
        let off = block * h;
        (0..h).fold(scale, |r, j| (n - off - j) as f64 * r / (n + off + j + 1) as f64)
    };
    let rest = (1..blocks)
        .rev()
        .fold(0.0, |p, block| ratio(block, 1.0) * (1.0 - p));
    2.0 * (ratio(0, PATH_PROBABILITY_SCALE) * (1.0 - rest)) / PATH_PROBABILITY_SCALE
}

/// Sum the positive eigenmode weights for paths between the two barriers.
fn equal_sample_eigenmode_cdf(n: i64, h: i64) -> f64 {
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
    mul_exp(norm * sum, lead)
}

/// Propagate either tail along anti-diagonals that share the same denominator.
fn diagonal_path_tail(m: i64, n: i64, a: i64, b: i64, k: i64, sf: bool) -> Option<(f64, f64)> {
    let work = diagonal_work(m + n, a + b, k);
    if work > DIAGONAL_WORK_LIMIT {
        return None;
    }
    let edge = if sf { PATH_PROBABILITY_SCALE } else { 0.0 };
    let mut row = vec![edge; n as usize + 2];
    let mut next = row.clone();
    row[1] = PATH_PROBABILITY_SCALE - edge;
    for s in 1..=m + n {
        let (lo, hi) = rank_count_bounds(m, n, a + b, b, k, s);
        let (lo, hi) = (lo as usize, hi as usize);
        // Slots are offset by one. The high end only grows, so it needs no reset.
        next[lo] = edge;
        let total = s as f64;
        let inv = 1.0 / total;
        let parents = row[lo..=hi].iter().zip(&row[lo + 1..=hi + 1]);
        for (j, (out, (&left, &right))) in (lo..).zip(next[lo + 1..=hi + 1].iter_mut().zip(parents))
        {
            let count = j as f64;
            *out = (count * left + (total - count) * right) * inv;
        }
        let band = &next[lo + 1..=hi + 1];
        if sf {
            // Subnormal intermediates can make the diagonal work estimate too low.
            if band.iter().any(|p| p.is_subnormal()) {
                return None;
            }
        } else if s % 64 == 0 && band.iter().all(|&p| p <= SCALED_ZERO_CDF) {
            // Later CDF rows average the previous row and the zero boundary.
            return Some((0.0, 1.0));
        }
        core::mem::swap(&mut row, &mut next);
    }
    Some((
        (row[n as usize + 1] / PATH_PROBABILITY_SCALE).min(1.0),
        work_taper_ratio(work, DIAGONAL_WORK_LIMIT),
    ))
}
