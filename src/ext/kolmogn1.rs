use core::mem;
use std::f64::consts::LN_2;

use crate::consts::SQRT_TAU;
use crate::utils::pow2;
use crate::xsf::cephes::dd_real::{DoubleDouble, frexp_f64, ldexp_f64};
use crate::xsf::cephes::lgam_stirling_corr;

mod spectral;
mod tail;

pub(crate) use tail::smirnov_lattice;

/// Cumulative distribution function of the two-sided one-sample Kolmogorov-Smirnov statistic
///
/// # Definition
///
/// $$ P(D_n \le x), \qquad D_n = \sup_t \abs{\hat F_n(t) - F(t)} $$
///
/// where $\hat F_n$ is the empirical CDF of $n$ draws from a continuous CDF $F$ [^SL].
///
/// - Support: $1/(2n) \le D_n \le 1$
/// - NaN if $n < 1$ or $x$ is NaN
///
/// [^SL]: Simard and L'Ecuyer, [Computing the Two-Sided Kolmogorov-Smirnov
///     Distribution](https://doi.org/10.18637/jss.v039.i11), 2011.
///
/// # See also
///
/// - [`kolmogn1c`]: Survival function of $D_n$
/// - [`crate::smirnov`]: Survival function of the one-sided statistic $D_n^+$
/// - [`crate::kolmogc`]: CDF of the limiting distribution of $\sqrt{n}D_n$
#[must_use]
pub fn kolmogn1(n: i32, x: f64) -> f64 {
    distribution(n, x, false)
}

/// Survival function of the two-sided one-sample Kolmogorov-Smirnov statistic
///
/// # Definition
///
/// $$ P(D_n > x), \qquad D_n = \sup_t \abs{\hat F_n(t) - F(t)} $$
///
/// where $\hat F_n$ is the empirical CDF of $n$ draws from a continuous CDF $F$ [^SL].
///
/// - Support: $1/(2n) \le D_n \le 1$
/// - NaN if $n < 1$ or $x$ is NaN
///
/// [^SL]: Simard and L'Ecuyer, [Computing the Two-Sided Kolmogorov-Smirnov
///     Distribution](https://doi.org/10.18637/jss.v039.i11), 2011.
///
/// # See also
///
/// - [`kolmogn1`]: Cumulative distribution function of $D_n$
/// - [`crate::smirnov`]: Survival function of the one-sided statistic $D_n^+$
/// - [`crate::kolmogorov`]: Survival function of the limiting distribution of $\sqrt{n}D_n$
#[must_use]
pub fn kolmogn1c(n: i32, x: f64) -> f64 {
    distribution(n, x, true)
}

/// At n*x = 16, omitted poles changed the CDF by at most 4.1e-17 relative in high-precision overlap
/// checks.
const SPECTRAL_MIN_NX: f64 = 16.0;
/// The overlap correction keeps the SF error near the switch below 2e-12 in Arb probes. At larger
/// n*x^2 it decays faster than the SF.
const MILLER_NX2: f64 = 4.0;

fn distribution(n: i32, x: f64, sf: bool) -> f64 {
    /// The DKW bound is less than half an ulp below 1.
    const CDF_ROUNDS_TO_ONE: f64 = 0.5 * (f64::MANTISSA_DIGITS as f64 + 2.0) * LN_2;

    let nf = f64::from(n);
    let t = nf * x;
    let tail_start = (MILLER_NX2 / nf).sqrt().min(0.5);
    let lower_join =
        || join(x, 1.0 / nf, LOWER_JOIN_REL_WIDTH, |a| ruben_lower(n, a), |b| durbin(n, b));
    let tail_join =
        || join(x, tail_start, JOIN_REL_WIDTH, |a| 1.0 - central_cdf(n, a), |b| tail::sf(n, b));

    let (p, p_is_sf) = if n < 1 || x.is_nan() {
        (f64::NAN, sf)
    } else if x <= 0.0 {
        (0.0, false)
    } else if x >= 1.0 {
        (0.0, true)
    } else if n > 2
        && let Some(p) = lower_join()
    {
        (p, false)
    } else if t <= 1.0 {
        (ruben_lower(n, x), false)
    } else if nf * (1.0 - x) <= 1.0 {
        // Ruben-Gambino, scaling before the final product for subnormal tails.
        let half = (1.0 - x).powf(0.5 * nf);
        ((2.0 * half) * half, true)
    } else if !sf && t * x >= CDF_ROUNDS_TO_ONE {
        (0.0, true)
    } else if let Some(p) = tail_join() {
        (p, true)
    } else if x >= tail_start {
        (tail::sf(n, x), true)
    } else {
        (central_cdf(n, x), false)
    };
    if sf == p_is_sf { p } else { 1.0 - p }
}

fn ruben_lower(n: i32, x: f64) -> f64 {
    /// The product uses at most 420 rounded operations. The log form bounds the cost above 140 and
    /// avoids premature underflow.
    const RUBEN_PRODUCT_N: i32 = 140;
    let nf = f64::from(n);
    // Both forms give zero below the support.
    let u = (2.0 * nf).mul_add(x, -1.0).max(0.0);
    if n <= RUBEN_PRODUCT_N {
        (1..=n).fold(1.0, |p, j| p * (f64::from(j) / nf * u))
    } else {
        (nf * u.ln() - nf + log_factorial_correction(nf)).exp()
    }
}

fn central_cdf(n: i32, x: f64) -> f64 {
    let nf = f64::from(n);
    let t = nf * x;
    join(x, SPECTRAL_MIN_NX / nf, JOIN_REL_WIDTH, |a| durbin(n, a), |b| spectral::cdf(nf, b))
        .unwrap_or_else(|| {
            if t < SPECTRAL_MIN_NX {
                durbin(n, x)
            } else {
                spectral::cdf(nf, x)
            }
        })
        .clamp(0.0, 1.0)
}

/// The bulk joins span the roundoff in the CDF complement. The narrower lower join limits
/// interpolation error across the density jump at n*x = 1.
const JOIN_REL_WIDTH: f64 = pow2(-33);
const LOWER_JOIN_REL_WIDTH: f64 = pow2(-44);

/// Interpolate where kernel roundoff exceeds the change between adjacent inputs.
fn join(
    x: f64,
    switch: f64,
    rel_width: f64,
    left: impl FnOnce(f64) -> f64,
    right: impl FnOnce(f64) -> f64,
) -> Option<f64> {
    let width = switch * rel_width;
    let lo = switch - width;
    let hi = switch + width;
    (lo..=hi).contains(&x).then(|| {
        // Anchor at the adjacent inputs handled by the kernels.
        let lo = lo.next_down();
        let hi = hi.next_up();
        let a = left(lo);
        let b = right(hi);
        ((x - lo) / (hi - lo)).mul_add(b - a, a)
    })
}

/// log(n! / n^n) + n
fn log_factorial_correction(n: f64) -> f64 {
    (SQRT_TAU * n.sqrt()).ln() + lgam_stirling_corr(n)
}

/// Durbin matrix with Marsaglia-Tsang-Wang scaling, using only row k of H^n.
fn durbin(n: i32, x: f64) -> f64 {
    let nf = f64::from(n);
    let mut k = (nf * x).ceil() as i32;
    let mut h = (-nf).mul_add(x, f64::from(k));
    if h < 0.0 {
        // The rounded product landed on an integer from above.
        k += 1;
        h += 1.0;
    }
    let order = 2 * k - 1;
    let m = order as usize;
    let last = m - 1;
    let center = last / 2;
    let mut matrix = vec![0.0; m * m];
    let mut square = vec![0.0; m * m];
    let mut row = vec![0.0; m];
    let mut next = vec![0.0; m];

    let mut inv_fac = 1.0;
    let mut h_power = 1.0;
    for j in 0..m {
        // Fill the subdiagonals, starting with the first superdiagonal.
        for i in j..last {
            matrix[i * m + (i + 1 - j)] = inv_fac;
        }
        inv_fac /= (j + 1) as f64;
        h_power *= h;
        let edge = (1.0 - h_power) * inv_fac;
        matrix[j * m] = edge;
        matrix[last * m + last - j] = edge;
    }
    matrix[last * m] = (1.0 - 2.0 * h_power + (2.0 * h - 1.0).max(0.0).powi(order)) * inv_fac;

    row[center] = 1.0;
    let mut exponent = 0;
    let mut matrix_exponent = 0;
    let mut power = n;
    loop {
        if power % 2 != 0 {
            row_times_matrix(&mut next, &row, &matrix);
            exponent += matrix_exponent + rescale(&mut next);
            mem::swap(&mut row, &mut next);
        }
        power /= 2;
        if power == 0 {
            break;
        }
        for (out, input) in square.chunks_exact_mut(m).zip(matrix.chunks_exact(m)) {
            row_times_matrix(out, input, &matrix);
        }
        matrix_exponent = 2 * matrix_exponent + rescale(&mut square);
        mem::swap(&mut matrix, &mut square);
    }

    // Split n!/n^n into a significand and a power of two, retaining the low bits of n.
    let shift = (nf / LN_2) as i64;
    let residual = (DoubleDouble::LN_2 * shift as f64 - nf).hi;
    let factor = (residual + log_factorial_correction(nf)).exp();
    let scale = (exponent - shift).clamp(i64::from(i32::MIN), i64::from(i32::MAX)) as i32;
    ldexp_f64(row[center] * factor, scale)
}

fn rescale(values: &mut [f64]) -> i64 {
    /// Leave room to square the matrix before scaling it again.
    const LIMIT: f64 = pow2(256);
    let largest = values.iter().copied().fold(0.0, f64::max);
    if largest > LIMIT {
        let (_, exponent) = frexp_f64(largest);
        let factor = ldexp_f64(1.0, -exponent);
        for v in values {
            *v *= factor;
        }
        i64::from(exponent)
    } else {
        0
    }
}

fn row_times_matrix(out: &mut [f64], row: &[f64], matrix: &[f64]) {
    out.fill(0.0);
    for (&a, input) in row.iter().zip(matrix.chunks_exact(row.len())) {
        for (b, &c) in out.iter_mut().zip(input) {
            *b += a * c;
        }
    }
}
