use core::f64::consts::LN_2;
use core::iter;

use num_bigint::BigUint;
use num_traits::{FromPrimitive, NumAssignRef};

use crate::consts::{SQRT_FRAC_2_PI, UNIT_ROUNDOFF};
use crate::xsf::cephes::lgam;
use crate::{factorial, ndtr};

use super::rank_distribution::{
    RankDistribution, SUBNORMAL_SHIFT, below_subnormal, exact_ratio, rounded_div,
};

/// Largest n for which n! fits in a u128.
const FIXED_FACTORIAL_LIMIT: u64 = 34;

/// Coefficient budget for direct counting before trying the integral.
const DIRECT_COUNTS: u64 = 512;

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
    let var = variance(n);
    let d = (degree - 2 * k - 1) as f64 / 2.0;
    // Centered discrete uniforms are sub-Gaussian with their exact variance (DLMF 4.36.3). For
    // small k, use that at most C(n+k,k) <= 2^(n+k) inversion vectors sum to k or less.
    let negligible = below_subnormal(d, var)
        || (k <= n && lgam((n + 1) as f64) > (n + k + SUBNORMAL_SHIFT + 1) as f64 * LN_2);
    if negligible {
        return f64::from(u8::from(complement));
    }
    if k < DIRECT_COUNTS {
        return exact_tail(n, k, complement);
    }
    let tail = central_tail(n as f64, d, var - 1.0 / 12.0)
        .unwrap_or_else(|| lower_tail(n, k, degree, var));
    if complement { 1.0 - tail } else { tail }
}

/// Keep terms through n^-5 when the next order is small even relative to the Gaussian density.
fn central_tail(n: f64, d: f64, var: f64) -> Option<f64> {
    let z = d / var.sqrt();
    let gaussian = (-0.5 * z * z).exp();
    if n.powi(6) * UNIT_ROUNDOFF * gaussian < 1.0 {
        return None;
    }

    let (mut odd, mut even, mut sum) = (z, 1.0, 0.0);
    for (j, coeff) in central_coeffs(n, var).into_iter().enumerate() {
        let i = (2 * j + 1) as f64;
        even = z * odd - i * even;
        odd = z * even - (i + 1.0) * odd;
        sum += coeff * odd;
    }
    Some(ndtr(-z) + 0.5 * SQRT_FRAC_2_PI * gaussian * sum)
}

/// Exponentiate the terms of log(M / sinhc) beyond the quadratic, keeping orders through n^-5.
fn central_coeffs(n: f64, var: f64) -> [f64; 9] {
    // Power sums about n+1/2, scaled by the variance.
    let w = n + 0.5;
    let h = 1.0 / (w * w);
    let x = w * w / var;
    let s4 = w * (0.2 - h / 6.0 + 7.0 * h * h / 240.0) - (n + 1.0) * h * h;
    let a = -x * x * s4 / 2880.0;
    let b = x.powi(3) * w * (1.0 / 7.0 - h / 4.0) / 181440.0;
    let c = -x.powi(4) * w * (1.0 / 9.0 - h / 3.0) / 9676800.0;
    let d = x.powi(5) * w / (11.0 * 479001600.0);
    let e = -691.0 * x.powi(6) * w / (13.0 * 15692092416000.0);
    [
        a,
        b,
        c + a * a / 2.0,
        d + a * b,
        e + a * c + b * b / 2.0 + a.powi(3) / 6.0,
        a * d + b * c + a * a * b / 2.0,
        a * a * c / 2.0 + a * b * b / 2.0 + a.powi(4) / 24.0,
        a.powi(3) * b / 6.0,
        a.powi(5) / 120.0,
    ]
}

/// General tail outside the range of the short expansion.
fn lower_tail(n: u64, k: u64, degree: u64, var: f64) -> f64 {
    let width = n as f64 + 0.5;
    // Sums of cosh(i u) - cosh(u) over i = 1, ..., n.
    let square = 1.0 / (width * width);
    let odd_sums = iter::successors(
        Some([-1.5 * n as f64 / width, 0.5 * (n - 1) as f64 / width]),
        move |[a, b]| Some([a * 2.25 * square, b * 0.25 * square]),
    )
    .map(|[a, b]| 1.0 + a + b)
    .skip(1);
    let dist = RankDistribution {
        offset: 0,
        len: n,
        den: |_| 1,
        degree,
        var,
        width,
    };
    dist.lower_tail(k, odd_sums).unwrap()
}

/// Normalize the exact count, taking the complement in integer arithmetic.
fn exact_tail(n: u64, k: u64, complement: bool) -> f64 {
    if n <= FIXED_FACTORIAL_LIMIT {
        let count = tail_count(n, k);
        let denom = factorial(u128::from(n));
        return exact_ratio(if complement { denom - count } else { count }, denom);
    }
    // At most 2^(n+k) counts, as above.
    let count = if n + k <= u64::from(u128::BITS) {
        tail_count::<u128>(n, k).into()
    } else {
        BigUint::from_f64(tail_count(n, k)).unwrap()
    };
    let denom = factorial(BigUint::from(n));
    rounded_div(if complement { &denom - count } else { count }, &denom)
}

/// Count inversions using the Mahonian generating function (DLMF 26.16.2).
fn tail_count<T: Clone + NumAssignRef + FromPrimitive>(n: u64, k: u64) -> T {
    let mut counts = vec![T::one()];
    let mut total = T::one();
    for i in 2..=n {
        convolve_uniform(&mut counts, i as usize, k as usize, &total);
        // The total can overflow after its last use.
        if counts.len() as u64 <= k {
            total *= T::from_u64(i).unwrap();
        }
    }
    counts.swap_remove(k as usize)
}

/// Multiply the truncated cumulative counts by 1 + q + ... + q^(i-1).
fn convolve_uniform<T: Clone + NumAssignRef>(counts: &mut Vec<T>, i: usize, k: usize, total: &T) {
    let last = k.min((i * (i - 1) / 2 - 1) / 2);
    if counts.len() <= last {
        // Reflect only the upper-half counts needed for the next factor.
        let degree = (i - 1) * (i - 2) / 2;
        let start = counts.len();
        counts.resize(last + 1, total.clone());
        let (lo, hi) = counts.split_at_mut(start);
        for (j, count) in (start..degree).zip(hi) {
            *count -= &lo[degree - j - 1];
        }
    }

    let (mut prev, rest) = counts.split_first_mut().unwrap();
    for count in rest {
        *count += &*prev;
        prev = count;
    }
    for j in (i..counts.len()).rev() {
        let (lo, hi) = counts.split_at_mut(j);
        hi[0] -= &lo[j - i];
    }
}

/// Variance of the sum of independent discrete uniforms on 0 through i-1, for i = 1 to n.
fn variance(n: u64) -> f64 {
    let n = n as f64;
    n * (n - 1.0) * (2.0 * n + 5.0) / 72.0
}

/// Cumulative distribution function of the Kendall $\tau$ null distribution without ties
///
/// # Definition
///
/// $$ P(D \le d), \qquad D = \sum_{1 \le i < j \le n} \mathbf{1}(\pi_i > \pi_j) $$
///
/// where $\pi$ is a uniform random permutation of $1, \ldots, n$ [^SciPy].
///
/// - Support: integers $0 \le D \le n(n-1)/2$
/// - NaN if $n < 1$ or $d$ is NaN
///
/// [^SciPy]: SciPy User Guide, [Kendall's tau permutation test][permutation].
///
/// [permutation]:
///     https://docs.scipy.org/doc/scipy/tutorial/stats/hypothesis_kendalltau.html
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
/// where $\pi$ is a uniform random permutation of $1, \ldots, n$ [^SciPy].
///
/// - Support: integers $0 \le D \le n(n-1)/2$
/// - NaN if $n < 1$ or $d$ is NaN
///
/// [^SciPy]: SciPy User Guide, [Kendall's tau permutation test][permutation].
///
/// [permutation]:
///     https://docs.scipy.org/doc/scipy/tutorial/stats/hypothesis_kendalltau.html
///
/// # See also
///
/// - [`kendalltau`]: Cumulative distribution function
#[must_use]
pub fn kendalltauc(n: i32, d: f64) -> f64 {
    inclusive_tail(n, d, true)
}
