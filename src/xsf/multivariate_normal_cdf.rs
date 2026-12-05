use core::f64::consts::FRAC_1_SQRT_2;

use super::cephes::{ndtr, ndtri};
use super::erf::erfdiff;
use super::multivariate_normal::{bivariate_normal_cdf, trivariate_normal_cdf};

/// Number of independently shifted copies of the integration sequence.
const BATCHES: usize = 8;
/// Initial number of points per shift before estimating the integration error.
const FIRST_POINTS: usize = 128;
/// Absolute tolerance for the specialized trivariate CDF.
const TRIVARIATE_TOL: f64 = 1e-14;
/// Switch to the error function difference if subtraction loses more than four bits.
const DIFFERENCE_THRESHOLD: f64 = 1.0 / 16.0;
/// Reject low-dimensional corner sums whose cancellation amplifies rounding too much.
const CORNER_THRESHOLD: f64 = 1e-4;
/// Multipliers for the embedded lattice of Cools, Kuo, and Nuyens (2006).
/// https://people.cs.kuleuven.be/~dirk.nuyens/taiwan/exod2_base2_m20_CKN.txt
const LATTICE: [u32; 32] = [
    1, 182667, 469891, 498753, 110745, 446247, 250185, 118627, 245333, 283199, 408519, 391023,
    246327, 126539, 399185, 461527, 300343, 69681, 516695, 436179, 106383, 238523, 413283, 70841,
    47719, 300129, 113029, 123925, 410745, 211325, 17489, 511893,
];
/// Largest power-of-two lattice size for which the multipliers were optimized.
const LATTICE_LIMIT: usize = 1 << 20;
/// Converts a reversed 32-bit lattice index to a fraction.
const LATTICE_SCALE: f64 = 1.0 / (1_u64 << u32::BITS) as f64;
/// Limit on the width times the tail slope for the narrow-interval expansion.
const NARROW_INTERVAL: f64 = 1e-3;
/// Standard normal density at zero.
const NORMAL_DENSITY_ZERO: f64 = 0.398_942_280_401_432_7;
/// Multiplier of the standard error across shifts.
const ERROR_FACTOR: f64 = 3.0;

/// Probability that a centered multivariate normal vector lies within rectangular bounds.
///
/// `lower` and `upper` give the limits for each coordinate and must have the same nonzero
/// length. Use negative infinity for an unbounded lower limit and positive infinity for
/// an unbounded upper limit. `cov` is the finite, symmetric positive-definite covariance
/// matrix in row-major order. Pass a correlation matrix for unit variances. For a nonzero
/// mean, subtract it from both limits.
///
/// `abs_tol` is the requested absolute integration error and must be finite and positive.
/// `max_points` caps the number of integration points and must be at least eight.
/// Returns `(probability, estimated_absolute_error)`. The estimate is reproducible and is
/// advisory. It can exceed `abs_tol` when the budget is exhausted. Zero estimated error
/// on specialized paths represents zero sampling error. Invalid inputs return `(NaN, NaN)`.
/// Equal limits give zero probability. Reversed limits are invalid.
///
/// # See also
/// - [`bivariate_normal_cdf`]: CDF of the standard bivariate normal distribution
/// - [`trivariate_normal_cdf`]: CDF of the standard trivariate normal distribution
#[must_use]
pub fn multivariate_normal_cdf(
    lower: &[f64],
    upper: &[f64],
    cov: &[f64],
    abs_tol: f64,
    max_points: usize,
) -> (f64, f64) {
    let invalid = (f64::NAN, f64::NAN);
    let n = lower.len();
    if n == 0
        || n != upper.len()
        || n.checked_mul(n) != Some(cov.len())
        || !abs_tol.is_finite()
        || abs_tol <= 0.0
        || max_points < BATCHES
        || !lower.iter().zip(upper).all(|(&lo, &hi)| lo <= hi)
    {
        return invalid;
    }

    let scales: Vec<_> = (0..n).map(|i| cov[i * n + i].sqrt()).collect();
    if !scales.iter().all(|&s| s.is_finite() && s > 0.0) {
        return invalid;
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
            Limits { ends, width }
        })
        .collect();
    let mut chol = vec![0.0; cov.len()];
    let mut independent = true;
    for i in 0..n {
        chol[i * n + i] = 1.0;
        for j in 0..i {
            let c = cov[i * n + j];
            // For a valid covariance, dividing by the smaller scale gives at most the larger.
            let (big, small) = (scales[i].max(scales[j]), scales[i].min(scales[j]));
            let r = (c / small) / big;
            if c != cov[j * n + i] || !(r.abs() < 1.0) {
                return invalid;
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
        return (bounds.iter().map(|b| b.interval(0.0, 1.0).1).product(), 0.0);
    }
    // Marginalize fully unbounded coordinates after validating the whole covariance.
    let active = bounds.iter().filter(|b| b.bounded()).count();
    let exact = if bounds.iter().any(|b| b.width == 0.0) {
        Some(0.0)
    } else if active <= 3 {
        small_box(&chol, &bounds)
    } else {
        None
    };
    if !reorder_cholesky(&mut chol, &mut bounds, if exact.is_some() { 0 } else { active }) {
        return invalid;
    }
    if let Some(p) = exact {
        (p, 0.0)
    } else {
        integrate(&chol, &bounds[..active], abs_tol, max_points)
    }
}

/// Reuse the specialized CDFs when the corner sum is well conditioned.
fn small_box(corr: &[f64], bounds: &[Limits]) -> Option<f64> {
    let n = bounds.len();
    let mut indices = (0..n).filter(|&i| bounds[i].bounded());
    let Some(i) = indices.next() else {
        return Some(1.0);
    };
    let Some(j) = indices.next() else {
        return Some(bounds[i].interval(0.0, 1.0).1);
    };
    let k = indices.next();
    let eval = |a, b, c| {
        if let Some(k) = k {
            trivariate_normal_cdf(
                a,
                b,
                c,
                corr[i * n + j],
                corr[i * n + k],
                corr[j * n + k],
                TRIVARIATE_TOL,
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
                let p = eval(a, b, c);
                total += p;
                value += if (x + y + z) % 2 == 1 { p } else { -p };
            }
        }
    }
    (bounds[i].ends[0] == f64::NEG_INFINITY
        && bounds[j].ends[0] == f64::NEG_INFINITY
        && third[0] == f64::NEG_INFINITY
        || value > (CORNER_THRESHOLD * total).max(TRIVARIATE_TOL))
    .then_some(value.clamp(0.0, 1.0))
    .filter(|p| p.is_finite())
}

/// Pivot on the smallest conditional interval mass at the preceding truncated means.
fn reorder_cholesky(chol: &mut [f64], bounds: &mut [Limits], active: usize) -> bool {
    let n = bounds.len();
    let mut means = vec![0.0; n];
    for k in 0..n {
        let mut pivot = k;
        let (mut left, mut best, mut right) = (0.0, f64::INFINITY, 0.0);
        for i in k..n {
            let variance = chol[i * n + i];
            if !(variance > 0.0) {
                return false;
            }
            if k < active && bounds[i].bounded() {
                let (a, mass, b) = bounds[i].interval(means[i], variance.sqrt());
                if mass < best {
                    (pivot, left, best, right) = (i, a, mass, b);
                }
            }
        }
        // A truncated median gives a finite representative even in extreme tails.
        let center = if best.is_finite() && best > 0.0 {
            quantile(left, best, right, 0.5)
        } else {
            0.0
        };
        if pivot != k {
            bounds.swap(k, pivot);
            means.swap(k, pivot);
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
            means[i] += chol[i * n + k] * center;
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
struct Limits {
    ends: [f64; 2],
    width: f64,
}

impl Limits {
    fn bounded(&self) -> bool {
        self.ends != [f64::NEG_INFINITY, f64::INFINITY]
    }

    /// Left tail, interval mass, and right tail of the conditional normal.
    fn interval(&self, mean: f64, scale: f64) -> (f64, f64, f64) {
        let [a, b] = self.ends.map(|x| (x - mean) / scale);
        let reflect = a > -b;
        let (a, b) = if reflect { (-b, -a) } else { (a, b) };
        let left = ndtr(a);
        let (high, right) = if b <= 0.0 {
            let high = ndtr(b);
            (high, 1.0 - high)
        } else {
            let right = ndtr(-b);
            (1.0 - right, right)
        };
        let mass = if self.width == 0.0 {
            0.0
        } else if high - left < DIFFERENCE_THRESHOLD * high {
            let width = self.width / scale;
            let mid = f64::midpoint(a, b);
            let slope = width * mid;
            if slope.is_finite() && width.max(slope.abs()) <= NARROW_INTERVAL {
                // Integrate the quadratic Taylor expansion of the density about the midpoint.
                let correction = (slope * slope - width * width) / 24.0;
                (NORMAL_DENSITY_ZERO * (-0.5 * mid * mid).exp()) * width * (1.0 + correction)
            } else {
                0.5 * erfdiff(a * FRAC_1_SQRT_2, b * FRAC_1_SQRT_2)
            }
        } else {
            high - left
        };
        if reflect {
            (right, mass, left)
        } else {
            (left, mass, right)
        }
    }
}

fn quantile(left: f64, mass: f64, right: f64, u: f64) -> f64 {
    let p = left + u * mass;
    let tiny = f64::from_bits(1);
    if p <= 0.5 {
        ndtri(p.max(tiny))
    } else {
        -ndtri((right + (1.0 - u) * mass).max(tiny))
    }
}

/// Successive square roots of primes for a Richtmyer sequence.
fn generators(n: usize) -> Vec<f64> {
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

fn integrate(chol: &[f64], bounds: &[Limits], abs_tol: f64, max_points: usize) -> (f64, f64) {
    let n = chol.len().isqrt();
    let d = bounds.len();
    let lattice = d - 1 <= LATTICE.len();
    let steps = if lattice {
        Vec::new()
    } else {
        generators(d - 1)
    };
    // A fixed seed and SplitMix64 shifts make the batch estimates reproducible.
    let mut seed = 0_u64;
    let shifts: Vec<Vec<_>> = (0..BATCHES)
        .map(|_| (0..d - 1).map(|_| shift(&mut seed)).collect())
        .collect();
    let mut z = vec![0.0; d - 1];
    let mut sums = [0.0; BATCHES];
    let initial = bounds[0].interval(0.0, chol[0]);
    let limit = max_points / BATCHES;
    let limit = if lattice {
        1 << limit.min(LATTICE_LIMIT).ilog2()
    } else {
        limit
    };
    let (mut start, mut end) = (0, FIRST_POINTS.min(limit));
    loop {
        for (sum, offset) in sums.iter_mut().zip(&shifts) {
            for k in start..end {
                let index = (k as u32).reverse_bits();
                let (mut a, mut p, mut b) = initial;
                let mut weight = p;
                for i in 1..d {
                    if weight == 0.0 {
                        break;
                    }
                    let j = i - 1;
                    let t = if lattice {
                        f64::from(index.wrapping_mul(LATTICE[j])) * LATTICE_SCALE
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
                    z[j] = quantile(a, p, b, v);
                    let row = &chol[i * n..=i * n + i];
                    let mean = row.iter().zip(&z[..i]).map(|(l, y)| l * y).sum::<f64>();
                    (a, p, b) = bounds[i].interval(mean, row[i]);
                    weight *= p;
                }
                *sum += weight;
            }
        }
        let means = sums.map(|s| s / end as f64);
        let prob = means.iter().sum::<f64>() / BATCHES as f64;
        let spread = means.iter().fold(0.0_f64, |norm, m| norm.hypot(m - prob));
        let error = ERROR_FACTOR * spread / ((BATCHES * (BATCHES - 1)) as f64).sqrt();
        if error <= abs_tol || end == limit {
            return (prob.clamp(0.0, 1.0), error);
        }
        (start, end) = (end, end.saturating_mul(2).min(limit));
    }
}

fn shift(seed: &mut u64) -> f64 {
    /// SplitMix64 Weyl increment.
    const INCREMENT: u64 = 0x9e37_79b9_7f4a_7c15;
    /// SplitMix64 xor shifts and multipliers.
    const MIX: [(u32, u64); 2] = [(30, 0xbf58_476d_1ce4_e5b9), (27, 0x94d0_49bb_1331_11eb)];
    /// Final SplitMix64 xor shift.
    const LAST_SHIFT: u32 = 31;
    /// Number of random bits exactly representable in an f64.
    const BITS: u32 = f64::MANTISSA_DIGITS;
    *seed = seed.wrapping_add(INCREMENT);
    let x = MIX
        .into_iter()
        .fold(*seed, |x, (shift, factor)| (x ^ (x >> shift)).wrapping_mul(factor));
    ((x ^ (x >> LAST_SHIFT)) >> (u64::BITS - BITS)) as f64 / (1_u64 << BITS) as f64
}
