use core::f64::consts::{FRAC_1_SQRT_2, LN_2};

use num_bigint::BigUint;
use num_traits::NumAssignRef;

use crate::utils::SQRT_FRAC_2_PI;
use crate::xsf::cephes::mul_exp_sq;
use crate::{comb, erfcx, factorial, ndtr};

use super::rank_distribution::{SUBNORMAL_SHIFT, log_sinhc, rounded_div};

/// Largest n for which n! fits in a u128.
const FIXED_FACTORIAL_LIMIT: u64 = 34;
/// Work budget in coefficient slots per factor, weighted by the factorial's word count.
const EXACT_WORK_LIMIT: u64 = 600_000;
/// Start the one-standard-deviation blend into the tilted tail here.
const CENTRAL_Z: f64 = 3.5;

/// Reduce either inclusive tail to the shorter integer tail by symmetry.
fn inclusive_tail(n: i32, d: f64, upper: bool) -> f64 {
    if n < 1 || d.is_nan() {
        return f64::NAN;
    }

    let n = i64::from(n);
    let degree = n * (n - 1) / 2;
    let k = if upper {
        degree.saturating_sub(d.ceil() as i64)
    } else {
        d.floor() as i64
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
    short_tail(n as u64, k.min(other) as u64, k > other, degree as u64)
}

/// Evaluate the requested tail using a cutoff on the lower half of the support.
fn short_tail(n: u64, k: u64, complement: bool, degree: u64) -> f64 {
    if n <= FIXED_FACTORIAL_LIMIT {
        return exact_tail(n, k, complement);
    }
    let v = variance(n);
    let d = (degree - 2 * k - 1) as f64 / 2.0;
    let z = d / v.sqrt();
    // Centered discrete uniforms are sub-Gaussian with their exact variance (DLMF 4.36.3).
    let z_limit = (2.0 * (SUBNORMAL_SHIFT + 1) as f64 * LN_2).sqrt().ceil();
    if z >= z_limit {
        return f64::from(u8::from(complement));
    }

    let words = (n * u64::from(n.ilog2() + 1)).div_ceil(64);
    let last = n.max((EXACT_WORK_LIMIT / (n * words)).saturating_sub(1));
    if k <= last {
        return exact_tail(n, k, complement);
    }

    let tail = approx_tail(n, k, d, z, v);
    let p = if complement { 1.0 - tail } else { tail };
    // Only the exact value at the boundary can constrain the approximate tail.
    let anchor_d = (degree - 2 * last - 1) as f64 / 2.0;
    if tail < (-0.5 * anchor_d * anchor_d / v).exp() {
        let anchor = exact_tail(n, last, complement);
        if complement {
            p.min(anchor)
        } else {
            p.max(anchor)
        }
    } else {
        p
    }
}

/// Normalize the exact count, taking the complement in integer arithmetic.
fn exact_tail(n: u64, k: u64, complement: bool) -> f64 {
    if n <= FIXED_FACTORIAL_LIMIT {
        let count = tail_count::<u128>(n, k);
        let denom = factorial(u128::from(n));
        let num = if complement { denom - count } else { count };
        if denom <= 1 << f64::MANTISSA_DIGITS {
            return num as f64 / denom as f64;
        }
        return rounded_div(num.into(), &denom.into());
    }

    let denom = factorial(BigUint::from(n));
    let count = if k <= n {
        // At most C(n+k,k) <= 2^(n+k) unrestricted inversion vectors through k.
        if denom.bits() > n + k + SUBNORMAL_SHIFT + 2 {
            return f64::from(u8::from(complement));
        }
        pentagonal_tail_count(n, k)
    } else {
        tail_count(n, k)
    };
    rounded_div(if complement { &denom - count } else { count }, &denom)
}

/// Multiply the truncated cumulative counts by 1 + q + ... + q^(i-1).
fn tail_count<T: Clone + NumAssignRef>(n: u64, k: u64) -> T {
    let mut counts = vec![T::one(); k as usize + 1];
    for i in 2..=n {
        for j in 1..counts.len() {
            let (lo, hi) = counts.split_at_mut(j);
            hi[0] += &lo[j - 1];
        }
        let i = i as usize;
        for j in (i..counts.len()).rev() {
            let (lo, hi) = counts.split_at_mut(j);
            hi[0] -= &lo[j - i];
        }
    }
    counts.pop().unwrap()
}

/// For k <= n the numerator agrees with Euler's pentagonal series (DLMF 27.14.4).
fn pentagonal_tail_count(n: u64, k: u64) -> BigUint {
    let mut j = k;
    let mut b = comb(BigUint::from(n + k), BigUint::from(k));
    let mut count = b.clone();
    for i in 1.. {
        let g = i * (3 * i - 1) / 2;
        if g > k {
            break;
        }
        for g in [g, g + i].into_iter().take_while(|&g| g <= k) {
            while j > k - g {
                b *= j;
                b /= n + j;
                j -= 1;
            }
            if i % 2 == 0 {
                count += &b;
            } else {
                count -= &b;
            }
        }
    }
    count
}

fn variance(n: u64) -> f64 {
    let n = n as f64;
    n * (n - 1.0) * (2.0 * n + 5.0) / 72.0
}

/// Blend a continuity-corrected Edgeworth expansion into the tilted tail.
fn approx_tail(n: u64, k: u64, d: f64, z: f64, v: f64) -> f64 {
    let tilt = || tilted_tail(n, k as f64 + 0.5, d, v);
    let weight = z - CENTRAL_Z;
    if weight >= 1.0 {
        return tilt();
    }

    // Divide out the midpoint lattice factor sinhc(t/2) before expanding.
    // Log-sinhc coefficients (DLMF 4.19.7) and sums of even powers give the cumulants.
    let n = n as f64;
    let s = n * (n + 1.0);
    let s2 = s * (2.0 * n + 1.0);
    let s4 = s2 * (3.0 * s - 1.0) / 30.0;
    let s6 = s2 * ((3.0 * s - 3.0) * s + 1.0) / 42.0;
    let s8 = s2 * (((5.0 * s - 10.0) * s + 9.0) * s - 3.0) / 90.0;
    let v = v - 1.0 / 12.0;
    let z = d / v.sqrt();
    let v2 = v * v;
    let a = -(s4 - n - 1.0) / (2880.0 * v2);
    let b = (s6 - n - 1.0) / (181_440.0 * v2 * v);
    let c = -(s8 - n - 1.0) / (9_676_800.0 * v2 * v2);
    let x = z * z;
    // Probabilists' odd Hermite polynomials divided by z.
    let h3 = x - 3.0;
    let h5 = (x - 10.0) * x + 15.0;
    let h7 = ((x - 21.0) * x + 105.0) * x - 105.0;
    let h9 = (((x - 36.0) * x + 378.0) * x - 1260.0) * x + 945.0;
    let h11 = ((((x - 55.0) * x + 990.0) * x - 6930.0) * x + 17_325.0) * x - 10_395.0;
    let correction = a * h3 + b * h5 + (c + a * a / 2.0) * h7 + a * b * h9 + a * a * a / 6.0 * h11;
    let tail = ndtr(-z) + 0.5 * SQRT_FRAC_2_PI * z * (-0.5 * x).exp() * correction;
    if weight > 0.0 {
        tail + weight * (tilt() - tail)
    } else {
        tail
    }
}

/// Solve for the saddlepoint on the centered distribution scaled by 2n.
fn tilted_tail(n: u64, mid: f64, d: f64, v: f64) -> f64 {
    /// Iteration cap for bracketed Newton steps.
    const MAX_ITER: usize = 32;
    /// Relative tolerance on the tilted mean.
    const RTOL: f64 = 1e-13;
    let scale = 2.0 * n as f64;
    let target = d / scale;
    let mut lo = 0.0;
    // The (unreflected) tilted mean at lambda > 0 is bounded by n/lambda.
    let mut hi = n as f64 * scale / mid;
    let mut t = (d * scale / v).min(hi);
    let (mut cgf, mut mean, mut var) = tilted_cumulants(n, t);
    for _ in 0..MAX_ITER {
        let err = mean - target;
        if err.abs() <= RTOL * target {
            break;
        }
        if err < 0.0 {
            lo = t;
        } else {
            hi = t;
        }
        let next = t - err / var;
        t = if next > lo && next < hi {
            next
        } else {
            (lo + hi) / 2.0
        };
        (cgf, mean, var) = tilted_cumulants(n, t);
    }

    // Lugannani-Rice with the midpoint lattice correction (https://doi.org/10.2307/1403269).
    let w = (2.0 * t.mul_add(target, -cgf)).sqrt();
    let u = (2.0 * scale) * (t / (2.0 * scale)).sinh() * var.sqrt();
    let factor = 0.5 * erfcx(w * FRAC_1_SQRT_2) + 0.5 * SQRT_FRAC_2_PI * (1.0 / u - 1.0 / w);
    mul_exp_sq(factor, -0.5, w)
}

/// Sum log-sinhc terms and their derivatives for the scaled inversion count.
fn tilted_cumulants(n: u64, t: f64) -> (f64, f64, f64) {
    /// Use two nodes per block with the same mean and variance.
    const MAX_BLOCKS: u64 = 128;
    let b = 0.25 / n as f64;
    let (f, df, ddf) = log_sinhc(b * t);
    let m = (n - 1) as f64;
    let mut sums = (-m * f, -m * b * df, -m * b * b * ddf);
    let block = n.div_ceil(MAX_BLOCKS);
    for first in (2..=n).step_by(block as usize) {
        let size = block.min(n - first + 1) as f64;
        let center = first as f64 + (size - 1.0) / 2.0;
        let spread = ((size * size - 1.0) / 12.0).sqrt();
        let nodes = if size == 1.0 { 1 } else { 2 };
        let weight = size / nodes as f64;
        for i in [center - spread, center + spread].into_iter().take(nodes) {
            let a = i * b;
            let (f, df, ddf) = log_sinhc(a * t);
            sums.0 += weight * f;
            sums.1 += weight * a * df;
            sums.2 += weight * a * a * ddf;
        }
    }
    sums
}

/// Cumulative distribution function of the Kendall $\tau$ null distribution without ties
///
/// # Definition
///
/// $$ P(D \le d), \qquad D = \sum_{1 \le i < j \le n} \mathbf{1}(\pi_i > \pi_j) $$
///
/// where $\pi$ is a uniform random permutation of $1, \ldots, n$ [^DLMF].
///
/// - Support: integers $0 \le D \le n(n-1)/2$
/// - NaN if $n < 1$ or $d$ is NaN
/// - Approximate for some large $n$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions,
///     [Multiset Permutations](https://dlmf.nist.gov/26.16.E2).
///
/// # See also
///
/// - [`kendalltauc`]: Inclusive survival function
#[must_use]
pub fn kendalltau(n: i32, d: f64) -> f64 {
    inclusive_tail(n, d, false)
}

/// Inclusive survival function of the Kendall $\tau$ null distribution without ties
///
/// # Definition
///
/// $$ P(D \ge d), \qquad D = \sum_{1 \le i < j \le n} \mathbf{1}(\pi_i > \pi_j) $$
///
/// where $\pi$ is a uniform random permutation of $1, \ldots, n$ [^DLMF].
///
/// - Support: integers $0 \le D \le n(n-1)/2$
/// - NaN if $n < 1$ or $d$ is NaN
/// - Approximate for some large $n$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions,
///     [Multiset Permutations](https://dlmf.nist.gov/26.16.E2).
///
/// # See also
///
/// - [`kendalltau`]: Cumulative distribution function
#[must_use]
pub fn kendalltauc(n: i32, d: f64) -> f64 {
    inclusive_tail(n, d, true)
}
