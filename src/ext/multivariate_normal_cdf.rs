use core::f64::consts::FRAC_1_SQRT_2;

use crate::utils::{SQRT_FRAC_2_PI, neg_if_odd};
use crate::xsf::{bivariate_normal_cdf, erfdiff, ndtr, ndtri, trivariate_normal_cdf};

/// Number of independently shifted copies of the integration sequence.
const SHIFT_COUNT: usize = 8;
/// Initial number of points per shift before estimating the integration error.
const INITIAL_POINTS_PER_SHIFT: usize = 128;
/// Absolute tolerance for the specialized trivariate CDF.
const TRIVARIATE_ABSOLUTE_TOLERANCE: f64 = 1e-14;
/// Switch to the error function difference if subtraction loses more than four bits.
const SUBTRACTION_CANCELLATION_THRESHOLD: f64 = 1.0 / 16.0;
/// Reject low-dimensional corner sums whose cancellation amplifies rounding too much.
const CORNER_CANCELLATION_THRESHOLD: f64 = 1e-4;
/// Multipliers for the embedded lattice of Cools, Kuo, and Nuyens (2006), up to 2^20 points.
/// https://people.cs.kuleuven.be/~dirk.nuyens/taiwan/exod2_base2_m20_CKN.txt
const LATTICE_MULTIPLIERS: [u32; 32] = [
    1, 182667, 469891, 498753, 110745, 446247, 250185, 118627, 245333, 283199, 408519, 391023,
    246327, 126539, 399185, 461527, 300343, 69681, 516695, 436179, 106383, 238523, 413283, 70841,
    47719, 300129, 113029, 123925, 410745, 211325, 17489, 511893,
];
/// Converts a reversed 32-bit lattice index to a fraction.
const LATTICE_INDEX_SCALE: f64 = 1.0 / (1_u64 << u32::BITS) as f64;
/// Limit on the width times the tail slope for the narrow-interval expansion.
const MIDPOINT_EXPANSION_THRESHOLD: f64 = 1e-3;
/// Smallest absolute error target for the normal box integral.
const MINIMUM_BOX_TOLERANCE: f64 = 1e-18;
/// Largest absolute error target for the normal box integral.
const MAXIMUM_BOX_TOLERANCE: f64 = 1e-6;
/// Relative error target for the normal box integral.
const BOX_RELATIVE_TOLERANCE: f64 = 1e-4;
/// Total point budget across all shifts.
const BOX_POINT_BUDGET: usize = 1 << 15;
/// Budget for conditional normal evaluations, subject to the initial point count.
const CONDITIONAL_EVALUATION_BUDGET: usize = 13 << 14;
/// Multiplier of the standard error across shifts.
const STANDARD_ERROR_MULTIPLIER: f64 = 3.0;

/// Probability that a centered multivariate normal vector lies within rectangular bounds
///
/// # Definition
///
/// $$
/// P(\mathrm{lower} \le X \le \mathrm{upper})
/// = \int_{[\mathrm{lower},\,\mathrm{upper}]}
/// \frac{\exp(-x^\mathsf{T}\Sigma^{-1}x/2)}{(2\pi)^{n/2}\sqrt{\det\Sigma}}\,\mathrm{d}x
/// $$
///
/// where $X$ is an $n$-dimensional centered normal vector with covariance $\Sigma$ [^Genz].
///
/// - Support: `lower` and `upper` have equal nonzero length $n$, with `lower[i] <= upper[i]`.
///   Bounds may be infinite. Equal bounds in any coordinate give zero probability.
///   `cov` contains the $n^2$ entries of a finite, symmetric positive-definite covariance
///   matrix in row-major order.
/// - NaN if an argument contains NaN or violates these requirements
/// - Approximate
///
/// [^Genz]: Genz, [Numerical Computation of Multivariate Normal
///     Probabilities](https://doi.org/10.1080/10618600.1992.10477010), 1992.
///
/// # See also
///
/// - [`bivariate_normal_cdf`]: CDF of the standard bivariate normal distribution
/// - [`trivariate_normal_cdf`]: CDF of the standard trivariate normal distribution
#[must_use]
pub fn multivariate_normal_cdf(lower: &[f64], upper: &[f64], cov: &[f64]) -> f64 {
    let n = lower.len();
    if n == 0
        || n != upper.len()
        || n.checked_mul(n) != Some(cov.len())
        || !lower.iter().zip(upper).all(|(&lo, &hi)| lo <= hi)
    {
        return f64::NAN;
    }

    let scales: Vec<_> = (0..n).map(|i| cov[i * n + i].sqrt()).collect();
    if !scales.iter().all(|&s| s.is_finite() && s > 0.0) {
        return f64::NAN;
    }
    let mut bounds: Vec<_> = lower
        .iter()
        .zip(upper)
        .zip(&scales)
        .map(|((&lo, &hi), &s)| {
            let ends = if lo > -hi {
                [-hi / s, -lo / s]
            } else {
                [lo / s, hi / s]
            };
            let width = if lo == hi { 0.0 } else { (hi - lo) / s };
            StandardizedBounds { ends, width }
        })
        .collect();
    let mut chol = vec![0.0; cov.len()];
    let mut independent = true;
    for i in 0..n {
        chol[i * n + i] = 1.0;
        for j in 0..i {
            let c = cov[i * n + j];
            // For a valid covariance, dividing by the smaller scale gives at most the larger.
            let r = (c / scales[i].min(scales[j])) / scales[i].max(scales[j]);
            if c != cov[j * n + i] || !r.is_finite() || r.abs() >= 1.0 {
                return f64::NAN;
            }
            independent &= r == 0.0;
            let r = if (lower[i] > -upper[i]) == (lower[j] > -upper[j]) {
                r
            } else {
                -r
            };
            chol[i * n + j] = r;
            chol[j * n + i] = r;
        }
    }
    if independent {
        return bounds
            .iter()
            .map(|bound| bound.conditional_normal(0.0, 1.0).mass)
            .product();
    }
    // Marginalize fully unbounded coordinates after validating the whole covariance.
    let active = bounds.iter().filter(|b| b.is_restricted()).count();
    let specialized = if bounds.iter().any(|b| b.width == 0.0) {
        Some(0.0)
    } else if active <= 3 {
        low_dimensional_box_probability(&chol, &bounds)
    } else {
        None
    };
    let pivot_count = if specialized.is_some() { 0 } else { active };
    if !pivoted_cholesky(&mut chol, &mut bounds, pivot_count) {
        return f64::NAN;
    }
    specialized.unwrap_or_else(|| integrate_normal_box(&chol, &bounds[..active], n))
}

/// Reuse the specialized CDFs when the corner sum is well conditioned.
fn low_dimensional_box_probability(corr: &[f64], bounds: &[StandardizedBounds]) -> Option<f64> {
    let n = bounds.len();
    let mut indices = (0..n).filter(|&i| bounds[i].is_restricted());
    let Some(i) = indices.next() else {
        return Some(1.0);
    };
    let Some(j) = indices.next() else {
        return Some(bounds[i].conditional_normal(0.0, 1.0).mass);
    };
    let k = indices.next();
    let corner_probability = |a, b, c| {
        if let Some(k) = k {
            trivariate_normal_cdf(
                a,
                b,
                c,
                corr[i * n + j],
                corr[i * n + k],
                corr[j * n + k],
                TRIVARIATE_ABSOLUTE_TOLERANCE,
            )
        } else {
            bivariate_normal_cdf(a, b, corr[i * n + j])
        }
    };
    let third = k.map_or([f64::NEG_INFINITY, f64::INFINITY], |k| bounds[k].ends);
    let (mut value, mut total) = (0.0, 0.0);
    for (x, a) in bounds[i].ends.into_iter().enumerate() {
        for (y, b) in bounds[j].ends.into_iter().enumerate() {
            for (z, c) in third.into_iter().enumerate() {
                if [a, b, c].contains(&f64::NEG_INFINITY) {
                    continue;
                }
                let p = corner_probability(a, b, c);
                total += p;
                value += neg_if_odd(x + y + z, -p);
            }
        }
    }
    (bounds[i].ends[0] == f64::NEG_INFINITY
        && bounds[j].ends[0] == f64::NEG_INFINITY
        && third[0] == f64::NEG_INFINITY
        || value > (CORNER_CANCELLATION_THRESHOLD * total).max(TRIVARIATE_ABSOLUTE_TOLERANCE))
    .then_some(value.clamp(0.0, 1.0))
    .filter(|p| p.is_finite())
}

/// Factor the correlation matrix, pivoting on the smallest conditional interval mass.
fn pivoted_cholesky(chol: &mut [f64], bounds: &mut [StandardizedBounds], active: usize) -> bool {
    let n = bounds.len();
    let mut conditional_means = vec![0.0; n];
    for k in 0..n {
        let mut pivot = k;
        let mut smallest: Option<TruncatedNormal> = None;
        for i in k..n {
            let variance = chol[i * n + i];
            if variance <= 0.0 || variance.is_nan() {
                return false;
            }
            if k < active && bounds[i].is_restricted() {
                let normal = bounds[i].conditional_normal(conditional_means[i], variance.sqrt());
                if smallest.is_none_or(|best| normal.mass < best.mass) {
                    (pivot, smallest) = (i, Some(normal));
                }
            }
        }
        // A truncated median gives a finite representative even in extreme tails.
        let median = smallest
            .filter(|normal| normal.mass > 0.0)
            .map_or(0.0, |normal| normal.standard_normal_quantile(0.5));
        if pivot != k {
            bounds.swap(k, pivot);
            conditional_means.swap(k, pivot);
            for i in 0..n {
                chol.swap(k * n + i, pivot * n + i);
            }
            for i in 0..n {
                chol.swap(i * n + k, i * n + pivot);
            }
        }
        let s = chol[k * n + k].sqrt();
        chol[k * n + k] = s;
        for i in k + 1..n {
            chol[i * n + k] /= s;
            conditional_means[i] += chol[i * n + k] * median;
        }
        for i in k + 1..n {
            for j in k + 1..=i {
                let c = (-chol[i * n + k]).mul_add(chol[j * n + k], chol[i * n + j]);
                chol[i * n + j] = c;
                chol[j * n + i] = c;
            }
        }
    }
    true
}

/// Keep the width before subtracting conditional means or scaling the endpoints.
struct StandardizedBounds {
    ends: [f64; 2],
    width: f64,
}

impl StandardizedBounds {
    /// Whether either endpoint restricts this coordinate.
    fn is_restricted(&self) -> bool {
        self.ends != [f64::NEG_INFINITY, f64::INFINITY]
    }

    /// Left tail, interval mass, and right tail of the conditional normal.
    fn conditional_normal(&self, mean: f64, scale: f64) -> TruncatedNormal {
        let [a, b] = self.ends.map(|x| (x - mean) / scale);
        let reflect = a > -b;
        let (a, b) = if reflect { (-b, -a) } else { (a, b) };
        let left = if a == f64::NEG_INFINITY { 0.0 } else { ndtr(a) };
        let (high, right) = if b <= 0.0 {
            let high = ndtr(b);
            (high, 1.0 - high)
        } else {
            let right = ndtr(-b);
            (1.0 - right, right)
        };
        let mass = if self.width == 0.0 {
            0.0
        } else if high - left < SUBTRACTION_CANCELLATION_THRESHOLD * high {
            let width = self.width / scale;
            let mid = f64::midpoint(a, b);
            let slope = width * mid;
            if slope.is_finite() && width.max(slope.abs()) <= MIDPOINT_EXPANSION_THRESHOLD {
                // Integrate the quadratic Taylor expansion of the density about the midpoint.
                let correction = (slope * slope - width * width) / 24.0;
                ((0.5 * SQRT_FRAC_2_PI) * (-0.5 * mid * mid).exp()) * width * (1.0 + correction)
            } else {
                0.5 * erfdiff(a * FRAC_1_SQRT_2, b * FRAC_1_SQRT_2)
            }
        } else {
            high - left
        };
        if reflect {
            TruncatedNormal {
                left: right,
                mass,
                right: left,
            }
        } else {
            TruncatedNormal { left, mass, right }
        }
    }
}

/// Probability below, within, and above a truncated standard normal interval.
#[derive(Clone, Copy)]
struct TruncatedNormal {
    left: f64,
    mass: f64,
    right: f64,
}

impl TruncatedNormal {
    /// Standard normal quantile at the given fraction of the interval mass.
    fn standard_normal_quantile(self, fraction: f64) -> f64 {
        /// Smallest positive probability accepted by the inverse normal CDF.
        const MINIMUM_PROBABILITY: f64 = f64::from_bits(1);
        let probability = self.left + fraction * self.mass;
        if probability <= 0.5 {
            ndtri(probability.max(MINIMUM_PROBABILITY))
        } else {
            -ndtri((self.right + (1.0 - fraction) * self.mass).max(MINIMUM_PROBABILITY))
        }
    }
}

/// Successive square roots of primes for a Richtmyer sequence.
fn richtmyer_steps(n: usize) -> Vec<f64> {
    let mut primes = Vec::with_capacity(n);
    let mut p = 2;
    while primes.len() < n {
        if primes
            .iter()
            .take_while(|&&q| q <= p / q)
            .all(|q| p % q != 0)
        {
            primes.push(p);
        }
        p += 1;
    }
    primes
        .into_iter()
        .map(|p| f64::from(p).sqrt().fract())
        .collect()
}

/// Integrate the normal box probability over the conditional quantiles.
fn integrate_normal_box(chol: &[f64], bounds: &[StandardizedBounds], n: usize) -> f64 {
    let initial = bounds[0].conditional_normal(0.0, chol[0]);
    if initial.mass == 0.0 {
        return 0.0;
    }

    let integration_dimension = bounds.len() - 1;
    let lattice = integration_dimension <= LATTICE_MULTIPLIERS.len();
    let steps = if lattice {
        Vec::new()
    } else {
        richtmyer_steps(integration_dimension)
    };
    // A fixed seed and SplitMix64 shifts make the batch estimates reproducible.
    let mut seed = 0_u64;
    let shifts: [Vec<_>; SHIFT_COUNT] = core::array::from_fn(|_| {
        (0..integration_dimension)
            .map(|_| next_uniform_shift(&mut seed))
            .collect()
    });
    let mut quantiles = vec![0.0; integration_dimension];
    let mut sums = [0.0; SHIFT_COUNT];
    let points_per_shift =
        (CONDITIONAL_EVALUATION_BUDGET / integration_dimension).min(BOX_POINT_BUDGET) / SHIFT_COUNT;
    // Keep at least one batch and use complete dyadic lattice levels.
    let limit = 1 << points_per_shift.max(INITIAL_POINTS_PER_SHIFT).ilog2();
    let (mut start, mut end) = (0, INITIAL_POINTS_PER_SHIFT);
    loop {
        for (sum, offset) in sums.iter_mut().zip(&shifts) {
            for k in start..end {
                let index = (k as u32).reverse_bits();
                let mut normal = initial;
                let mut weight = normal.mass;
                for (j, bound) in bounds[1..].iter().enumerate() {
                    if weight == 0.0 {
                        break;
                    }
                    let t = if lattice {
                        f64::from(index.wrapping_mul(LATTICE_MULTIPLIERS[j])) * LATTICE_INDEX_SCALE
                    } else {
                        k as f64 * steps[j]
                    };
                    let u = (t + offset[j]).fract();
                    let v = if j == 0 {
                        // Smooth both endpoints of the leading integral with a cubic map.
                        weight *= 6.0 * u * (1.0 - u);
                        u * u * (3.0 - 2.0 * u)
                    } else {
                        (2.0 * u - 1.0).abs()
                    };
                    quantiles[j] = normal.standard_normal_quantile(v);
                    let i = j + 1;
                    let row = &chol[i * n..=i * n + i];
                    let mean = row[..i]
                        .iter()
                        .zip(&quantiles)
                        .map(|(l, y)| l * y)
                        .sum::<f64>();
                    normal = bound.conditional_normal(mean, row[i]);
                    weight *= normal.mass;
                }
                *sum += weight;
            }
        }
        let means = sums.map(|s| s / end as f64);
        let probability = means.iter().sum::<f64>() / SHIFT_COUNT as f64;
        let spread = means
            .iter()
            .fold(0.0_f64, |norm, m| norm.hypot(m - probability));
        let error =
            STANDARD_ERROR_MULTIPLIER * spread / ((SHIFT_COUNT * (SHIFT_COUNT - 1)) as f64).sqrt();
        let tolerance = (BOX_RELATIVE_TOLERANCE * probability)
            .clamp(MINIMUM_BOX_TOLERANCE, MAXIMUM_BOX_TOLERANCE);
        if error <= tolerance || end == limit {
            return probability.clamp(0.0, 1.0);
        }
        (start, end) = (end, end * 2);
    }
}

/// Generate a reproducible uniform offset with SplitMix64.
fn next_uniform_shift(seed: &mut u64) -> f64 {
    /// SplitMix64 Weyl increment.
    const WEYL_INCREMENT: u64 = 0x9e37_79b9_7f4a_7c15;
    /// SplitMix64 xor shifts and multipliers.
    const MIXING_STEPS: [(u32, u64); 2] =
        [(30, 0xbf58_476d_1ce4_e5b9), (27, 0x94d0_49bb_1331_11eb)];
    /// Final SplitMix64 xor shift.
    const FINAL_XOR_SHIFT: u32 = 31;
    /// Number of random bits exactly representable in an f64.
    const UNIFORM_PRECISION: u32 = f64::MANTISSA_DIGITS;
    *seed = seed.wrapping_add(WEYL_INCREMENT);
    let x = MIXING_STEPS
        .into_iter()
        .fold(*seed, |x, (shift, factor)| (x ^ (x >> shift)).wrapping_mul(factor));
    ((x ^ (x >> FINAL_XOR_SHIFT)) >> (u64::BITS - UNIFORM_PRECISION)) as f64
        / (1_u64 << UNIFORM_PRECISION) as f64
}
