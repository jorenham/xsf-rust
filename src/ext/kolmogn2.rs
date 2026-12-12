use core::f64::consts::{FRAC_1_SQRT_2, LN_2, PI};

use crate::utils::{MIN_SUBNORMAL_EXP, SQRT_PI, SQRT_TAU, gcd, mul_exp, pow2};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, ldexp_f64};
use crate::{binomln, comb, kolmogc, kolmogorov, nchypergeom_fisher_sf, pow_rising, sinpi};

/// Hard limit on hypergeometric terms and state setup in one rank pass.
const RANK_KERNEL_WORK_LIMIT: i64 = 1 << 19;
/// Diagonal setup costs about eight cell updates in the narrow-band timings.
const DIAGONAL_SETUP_COST: i64 = 8;
/// Scan every 64 diagonals to amortize the scan while catching CDF underflow early.
const DIAGONAL_SCAN_INTERVAL: i64 = 64;
/// Below z=1/2 the omitted second CDF eigenmode is smaller than exp(-4*pi^2).
const NARROW_STRIP_CUTOFF: f64 = 0.5;
/// Above z=3 the second Kolmogorov harmonic is below 1e-23 relative to the first.
const FIRST_CROSSING_CUTOFF: f64 = 3.0;
/// Smallest z for the upper-tail overlap with the central estimate.
const FIRST_CROSSING_OVERLAP_START: f64 = 2.0;
/// The equal-sample reflection exponent uses ne - 1/4 at order d^2.
const REFLECTION_RATE_CORRECTION: f64 = 1.0 / 4.0;
/// Wide enough to join the two lower-tail estimates inside z=0.35 to 0.5.
const CDF_OVERLAP_START: f64 = pow2(-7);
/// Join the two upper-tail estimates inside z=2 to 3.
const SURVIVAL_OVERLAP_START: f64 = pow2(-16);
/// Work budget for the diagonal pass through the CDF/SF switch.
const DIAGONAL_WORK_LIMIT: i64 = 3 << 20;
/// At four times the switch width, the leading SF is 2*exp(-16) < SURVIVAL_OVERLAP_START.
const UPPER_DIAGONAL_WORK_LIMIT: i64 = 4 * DIAGONAL_WORK_LIMIT;
/// Largest power-of-two budget below 13.5 ms at the measured 1.24 ns per cell.
const LOWER_DIAGONAL_WORK_LIMIT: i64 = 1 << 23;
/// The narrow-band setup takes 13 ns, about ten cell updates per diagonal.
const LOWER_DIAGONAL_SETUP_COST: i64 = 10;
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
    let first_tail = || {
        // The count at each rank is forced except for one tie per period when a+b is even.
        let ties = if (a + b) % 2 == 0 { g } else { 0 };
        // Choosing one rank from each of n disjoint pairs gives at least 2^n paths.
        // Skip the binomial when the first CDF is below half a subnormal.
        if n - ties > i64::from(-MIN_SUBNORMAL_EXP) {
            f64::from(sf)
        } else {
            let log_cdf = ties as f64 * LN_2 - binomln(total as f64, n as f64);
            if sf { -log_cdf.exp_m1() } else { log_cdf.exp() }
        }
    };
    let h = k + 1;
    let ne = ((m * n) as f64 / total as f64).sqrt();
    let z = (h as f64 / lcm as f64) * ne;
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

    let full = diagonal_work(m, n) <= DIAGONAL_WORK_LIMIT;
    // A band has at most 1 + 2*(k+1)/(a+b) cells per diagonal.
    let diagonal_cutoff = |limit, setup: i64| (limit - (setup + 1) * total) / (2 * g) - 1;
    let d = if full {
        lcm
    } else {
        diagonal_cutoff(DIAGONAL_WORK_LIMIT, DIAGONAL_SETUP_COST)
    };
    let r = if full { 0 } else { rank_cutoff(n, a, b) };
    let seam = (FRAC_1_SQRT_2 / ne * lcm as f64).ceil() as i64 - 2;
    // Extend only a diagonal band that reaches the switch. Count crossings with their actual
    // overshoot without increasing the cost of the CDF pass.
    let extend = !full && d >= seam.max(r);
    let cut = if extend {
        diagonal_cutoff(UPPER_DIAGONAL_WORK_LIMIT, DIAGONAL_SETUP_COST)
    } else {
        d.max(r)
    };
    // Paths outside the band at the middle rank have already crossed. Use just one side of
    // that hypergeometric tail to leave rounding margin when skipping a redundant bound.
    let mid_tail = |k| {
        let mid = total / 2;
        let (_, hi) = rank_count_bounds(m, n, a + b, b, k, mid);
        nchypergeom_fisher_sf(hi as f64, total as f64, n as f64, mid as f64, 1.0)
    };
    let joined = |p: f64, bound| if sf { p.min(bound) } else { p.max(bound) };
    let exact = |k| {
        // Use the same recurrence through the last exact lattice point.
        if r > d {
            let upper = ((k + 1) as f64 / lcm as f64) * ne >= FRAC_1_SQRT_2;
            return rank_count_tail(m, n, a, b, k, upper, sf);
        }
        if k <= seam {
            return direct(diagonal_path_tail(m, n, a, b, k, false), false);
        }
        // Both recurrences are ordered. Cap the direct SF at the CDF complement on the
        // previous lattice point so roundoff cannot reverse the switch.
        let p = diagonal_path_tail(m, n, a, b, k, true);
        if extend && p < mid_tail(seam) {
            direct(p, true)
        } else {
            let bound = diagonal_path_tail(m, n, a, b, seam.max(first), false);
            joined(direct(p, true), direct(bound, false))
        }
    };
    if k <= cut {
        // The factor of two below the rounding midpoint is an empirical margin.
        let check_cdf = extend && !sf && k > d && z >= FIRST_CROSSING_CUTOFF;
        let saturated = check_cdf && first_crossing_survival(m, n, a, b, k) < f64::EPSILON / 8.0;
        return if saturated { 1.0 } else { exact(k) };
    }
    // Reserve a separate single-pass budget for the narrow-strip CDF.
    let narrow = diagonal_cutoff(LOWER_DIAGONAL_WORK_LIMIT, LOWER_DIAGONAL_SETUP_COST)
        .min((NARROW_STRIP_CUTOFF / ne * lcm as f64) as i64 - 1);
    let lower = |k| {
        let p = direct(diagonal_path_tail(m, n, a, b, k, false), false);
        if r > d && r >= first {
            // The rank and diagonal recurrences can round a flat step differently.
            joined(p, exact(r))
        } else {
            p
        }
    };
    if k <= narrow {
        return lower(k);
    }
    if k == first {
        return first_tail();
    }
    let last = cut.max(narrow).max(first);
    let p = approximate_tail(m, n, a, b, k, last, z, sf);
    if p == f64::from(!sf) || (extend && direct(p, true) < mid_tail(cut)) {
        return p;
    }
    // Floor the approximate CDF at the last exact CDF and cap its complement.
    let bound = if narrow > cut && narrow >= first {
        lower(narrow)
    } else if cut >= first {
        exact(cut)
    } else {
        first_tail()
    };
    joined(p, bound)
}

/// Use the strip and crossing estimates for the extreme tails of the limiting distribution.
/// Inline to reuse the effective sample size and its square root from the caller.
#[allow(clippy::inline_always)]
#[inline(always)]
fn approximate_tail(m: i64, n: i64, a: i64, b: i64, k: i64, last: i64, z: f64, sf: bool) -> f64 {
    /// Fitted boundary shift for equal samples, in effective-size units.
    const BALANCED_BOUNDARY_SHIFT: f64 = 1.0 / 4.0;
    /// Reciprocal of the shift difference between the equal-sample and one-sample limits, 1/4-1/6.
    const INV_SHIFT_SPAN: f64 = 12.0;

    let direct = |p, is_sf| if is_sf == sf { p } else { 1.0 - p };
    let lcm = a * n;
    let total = m + n;
    let ne = (m * n) as f64 / total as f64;
    // The square-root shift was fitted to path counts at z from 0.35 to 5 and size ratios 1 to 25.
    let gap = m - n;
    let fit = BALANCED_BOUNDARY_SHIFT - (gap as f64 / m as f64).sqrt() / INV_SHIFT_SPAN;
    // The reflection effect at z = 2 can mask corrections below 1/(4*sqrt(ne)).
    // Since the mean is at most 1/4, beating that scale requires gap*n > (12/4)^2 * total.
    let mut shift = fit;
    if z < NARROW_STRIP_CUTOFF || (z <= FIRST_CROSSING_OVERLAP_START && gap * n > 9 * total) {
        let p = n as f64 / total as f64;
        let mean = mean_boundary_shift(a, b, p);
        let correction = mean - fit;
        let root = ne.sqrt();
        if correction * root > REFLECTION_RATE_CORRECTION {
            // The r-th rounding harmonic makes d cycles across the ranks. Keep the fit if
            // its O(1/(r*d)) average can mask the correction. Constant modes are in the mean.
            let limit = (1.0 / correction) as i64;
            if (1..=limit).all(|r| {
                let rem = r * n % total;
                let d = rem.min(total - rem);
                d == 0 || r * d > limit
            }) {
                // Taper over one lattice period at each end to keep both joins monotone.
                let lower = (k - last) as f64 / (a + b) as f64;
                let upper = (FIRST_CROSSING_OVERLAP_START - z) * root;
                shift += correction * lower.min(upper).min(1.0);
            }
        }
        if z < NARROW_STRIP_CUTOFF {
            let w = (k as f64 + 0.5) / (a + b) as f64 + mean;
            let p = strip_eigenmode_cdf(ne, p, w);
            let central = corrected_limiting_tail(m, n, k, lcm, ne, shift, false);
            return direct(combine_overlapping_tails(p, central, CDF_OVERLAP_START), false);
        }
    }
    if z > FIRST_CROSSING_OVERLAP_START {
        let crossing = first_crossing_survival(m, n, a, b, k);
        let p = if z >= FIRST_CROSSING_CUTOFF {
            crossing
        } else {
            let central = corrected_limiting_tail(m, n, k, lcm, ne, fit, true);
            combine_overlapping_tails(crossing, central, SURVIVAL_OVERLAP_START)
        };
        direct(p, true)
    } else {
        corrected_limiting_tail(m, n, k, lcm, ne, shift, sf)
    }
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

/// Bound diagonal work by charging every grid cell and the setup at each pooled rank.
fn diagonal_work(m: i64, n: i64) -> i64 {
    (m + 1) * (n + 1) + DIAGONAL_SETUP_COST * (m + n)
}

/// Bound rank work using the states at boundary crossings and their kernel lengths.
fn rank_cutoff(n: i64, a: i64, b: i64) -> i64 {
    const SETUP_COST: i64 = 4;
    // Each kernel step updates the norm and the weighted sum.
    const KERNEL_STEP_COST: i64 = 2;
    let kernel = KERNEL_STEP_COST * n;
    // Reserve work for the terminal checkpoint, which visits just the state n.
    let pair_limit = (RANK_KERNEL_WORK_LIMIT - kernel - SETUP_COST) / (kernel + 2 * SETUP_COST);
    // A crossing pins one edge, leaving at most floor((2*k+b)/(a+b)) states.
    for w in 1..=n {
        // Offset i from the pinned edge visits counts i+1..=n or 0..n-i.
        // Pair j and n-j to bound their kernel steps by n in total.
        // Here k >= a*(w/2), clipping at least w/2 crossings from each family.
        let clipped = w / 2;
        let pairs = (w * (2 * n + 1 - w) - clipped * (clipped + 1)) / 2;
        if pairs > pair_limit {
            return (w * (a + b) - b - 1) / 2;
        }
    }
    a * n
}

/// Blend in probability space. Integrating a linear weight from p0 to 2*p0 gives two monotone
/// pieces whose sum is p when the estimates agree, including at the ends of the overlap.
fn combine_overlapping_tails(tail: f64, central: f64, p0: f64) -> f64 {
    let low = if tail <= p0 {
        tail
    } else {
        let t = ((2.0 * p0 - tail) / p0).max(0.0);
        p0 + (0.5 * p0) * (1.0 - t * t)
    };
    if central >= 2.0 * p0 {
        central - (1.5 * p0 - low)
    } else {
        let t = ((central - p0) / p0).max(0.0);
        low + (0.5 * p0) * t * t
    }
}

/// Admissible smaller-sample counts at pooled rank r, given |(a+b)*j-b*r| <= k.
fn rank_count_bounds(m: i64, n: i64, period: i64, b: i64, k: i64, r: i64) -> (i64, i64) {
    let mid = b * r;
    let lo = (mid - k + period - 1).div_euclid(period).max(r - m).max(0);
    let hi = ((mid + k) / period).min(r).min(n);
    (lo, hi)
}

/// Propagate a tail by counting subsets of the ranks between band constraints.
fn rank_count_tail(m: i64, n: i64, a: i64, b: i64, k: i64, upper: bool, sf: bool) -> f64 {
    /// Mode weight leaves room for multiplication by the scaled row and summation.
    const HYPERGEOMETRIC_MODE_WEIGHT: f64 = pow2(f64::MAX_EXP / 4);

    // Both integers fit in f64. Recover the quotient's rounding error with an FMA.
    let ratio = |num: i64, den: i64| {
        let (num, den) = (num as f64, den as f64);
        let hi = num / den;
        Dd {
            hi,
            lo: (-hi).mul_add(den, num) / den,
        }
    };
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

    let scale = Dd::new(PATH_PROBABILITY_SCALE);
    let edge = if upper { scale } else { Dd::ZERO };
    let mut row = vec![scale - edge];
    let mut next = Vec::new();
    let mut prev = 0;
    let mut base = 0;
    for r in stops {
        let span = r - prev;
        let (lo, hi) = rank_count_bounds(m, n, period, b, k, r);
        let value = |j: i64| row.get((j - base) as usize).copied().unwrap_or(edge);
        next.clear();
        for j in lo..=hi {
            // Given j selected ranks out of r, their number in the last span is hypergeometric.
            // Start at its mode. Keep extra precision so flat lattice steps round alike even
            // when the checkpoints and hence the order of the operations change.
            let mode = (j + 1) * (span + 1) / (r + 2);
            let mut norm = Dd::new(HYPERGEOMETRIC_MODE_WEIGHT);
            let mut sum = value(j - mode) * HYPERGEOMETRIC_MODE_WEIGHT;
            let mut weight = norm;
            let first = (j - prev).max(0);
            for h in (first + 1..=mode).rev() {
                weight = weight * ratio(h * (prev - j + h), (span - h + 1) * (j - h + 1));
                norm = norm + weight;
                sum = sum + weight * value(j - h + 1);
            }
            weight = Dd::new(HYPERGEOMETRIC_MODE_WEIGHT);
            for h in mode..span.min(j) {
                weight = weight * ratio((span - h) * (j - h), (h + 1) * (prev - j + h + 1));
                norm = norm + weight;
                sum = sum + weight * value(j - h - 1);
            }
            next.push(sum / norm);
        }
        if !upper && next.iter().all(|p| p.hi <= SCALED_ZERO_CDF) {
            return f64::from(sf);
        }
        core::mem::swap(&mut row, &mut next);
        prev = r;
        base = lo;
    }
    let p = if sf == upper { row[0] } else { scale - row[0] };
    if p.hi < PATH_PROBABILITY_SCALE * f64::MIN_POSITIVE {
        return p
            .mul_pwr2(pow2(-MIN_SUBNORMAL_EXP - f64::MAX_EXP / 2))
            .round_subnormal_units();
    }
    (p.hi / PATH_PROBABILITY_SCALE).min(1.0)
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
    let mut sum = 0.0;
    // At z > 2 each ballot-weighted mass decreases as i grows. Keep the quadrature panels
    // fixed as k grows so the last panel can disappear without changing any other terms.
    for start in (0..=last).step_by(step as usize) {
        let count = (n - start).min(step);
        let j = start + count / 2;
        if j > last {
            break;
        }
        // Keep the first exterior lattice point and use its cyclic ballot factor. The factor is
        // exact for unit upward steps and averages the final-step overshoot otherwise.
        let i = (a * j + k) / b + 1;
        let log_mass = binomln((i + j) as f64, j as f64)
            + binomln((m - i + n - j) as f64, (n - j) as f64)
            - total;
        let ballot = (b * i - a * j) as f64 / (b as f64 * (i + j) as f64);
        sum += count as f64 * ballot * (log_mass + log_scale).exp();
    }
    2.0 * sum / PATH_PROBABILITY_SCALE
}

/// Approximate the narrow-strip CDF by the leading eigenmode of the killed walk.
fn strip_eigenmode_cdf(ne: f64, p: f64, w: f64) -> f64 {
    /// Quartic log-sinc denominator after factoring out pq*(1-pq), with q = 1-p.
    const QUARTIC_DENOMINATOR: f64 = 180.0 / 5.0;
    /// Sextic log-sinc denominator after factoring out pq*(1-pq)^2, with q = 1-p.
    const SEXTIC_DENOMINATOR: f64 = 2835.0 / 7.0;

    // Expand log(sinc(θ)) - p*log(sinc(p*θ)) - q*log(sinc(q*θ)), with q = 1-p.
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
    let period = a + b;
    // E[M_K] sums v*P(Bin(r-1,p)=floor(r*p)) over r=1..K. Track j = floor(r*b/(a+b)) through
    // its remainder to avoid integer division.
    let accumulate = |(mean, mass, j, rem): (f64, f64, i64, i64), r: i64| {
        let up = rem + b >= period;
        let (weight, count) = if up { (p, j + 1) } else { (1.0 - p, r - j) };
        let ratio = r as f64 * weight / count as f64;
        let rem = rem + b - if up { period } else { 0 };
        (mean + v * mass, mass * ratio, j + i64::from(up), rem)
    };
    let short = (1..=BOUNDARY_SHIFT_RANKS).fold((0.0, 1.0, 0, b), accumulate);
    let (long_mean, ..) = (BOUNDARY_SHIFT_RANKS + 1..=EXTRAPOLATION_FACTOR * BOUNDARY_SHIFT_RANKS)
        .fold(short, accumulate);
    let short_mean = short.0;
    // Extrapolate √(2*K*v/π) - E[M_K] to cancel the leading error.
    let root = (2.0 * BOUNDARY_SHIFT_RANKS as f64 * v / PI).sqrt();
    let scale = (EXTRAPOLATION_FACTOR as f64).sqrt();
    (scale * (scale * root - long_mean) - (root - short_mean)) / (scale - 1.0)
}

/// Correct the limiting distribution for lattice overshoot and the finite-sample crossing rate.
fn corrected_limiting_tail(m: i64, n: i64, k: i64, lcm: i64, ne: f64, shift: f64, sf: bool) -> f64 {
    let total = (m + n) as f64;
    let gap = (m - n) as f64;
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
fn diagonal_path_tail(m: i64, n: i64, a: i64, b: i64, k: i64, sf: bool) -> f64 {
    // Even after dividing by up to m+n < 2^32, retained inputs produce normal updates.
    // The total discarded mass is below 2^-958 before undoing the 2^512 row scale.
    const MIN_DIAGONAL_VALUE: f64 = pow2(f64::MIN_EXP - 1 + 32);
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
            // j <= n fits in i32, allowing packed conversion to f64.
            #[allow(clippy::cast_possible_wrap)]
            let count = f64::from(j as i32);
            let p = (count * left + (total - count) * right) * inv;
            *out = if p < MIN_DIAGONAL_VALUE {
                0.0
            } else {
                p.min(PATH_PROBABILITY_SCALE)
            };
        }
        let band = &next[lo + 1..=hi + 1];
        if !sf && s % DIAGONAL_SCAN_INTERVAL == 0 && band.iter().all(|&p| p <= SCALED_ZERO_CDF) {
            // Later CDF rows average the previous row and the zero boundary.
            return 0.0;
        }
        core::mem::swap(&mut row, &mut next);
    }
    row[n as usize + 1] / PATH_PROBABILITY_SCALE
}
