//! Translated into pure Rust from `xsf/gen_harmonic.h` (scipy/xsf@527cef1).
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.
//!
//! In xsf, the integer arguments are templated on `T`, which is either `long long` or `double`,
//! where the *values* are expected to be positive integers less than 2**53. Here they are `u64`.

use core::f64::consts::LN_2;

use crate::consts::{EGAMMA, MIN_SUBNORMAL_EXP};
use crate::xsf::cephes::{ZETA_A, zeta};
use crate::xsf::digamma;

//
// If zeta(a, n + 1) / zeta(a, 1) exceeds zeta_ratio_threshold, the two
// values are close enough that the loss of precision in the subtraction
// zeta(a, 1) - zeta(a, n + 1) should be avoided by using the direct
// sum of powers instead.  The most conservative value would 0.5, but
// experimentation shows that 0.9 maintains a relative error of less
// than 6e-15.
//
// (Measured against mpmath on ~4400 sampled inputs with at most 2e5 terms in the direct
// sums, indices below 2**53, and results above 1e-300: max relative error 5.5e-15 for
// gen_harmonic, and 6.1e-14 for normalized_gen_harmonic when its numerator is a direct sum
// of 6e4 nearly equal terms. Results near the underflow threshold are less accurate, e.g.
// 2.6e-12 for normalized_gen_harmonic(74, 133, 439, 163.53) = 2.4e-306.)
//
const ZETA_RATIO_THRESHOLD: f64 = 0.9;
// Near the pole even the largest finite range fails the zeta ratio test.
const ZETA_MIN_EXPONENT: f64 = 1.0 + (1.0 - ZETA_RATIO_THRESHOLD) / (1.0 + u64::BITS as f64 * LN_2);

const EM_TERMS: usize = 5;
// Smallest power-of-two shift with |B10| / (10! * EM_STEP^10) < 2^-53 (DLMF 2.10.1).
const EM_STEP: u64 = 8;
// Use 20 terms to leave margin above the measured tail crossover near 5 terms.
const EM_TAIL_LIMIT: u64 = 20;
// Round up the measured crossover near 152 terms for the split normalized sum at a = -5.
const DIRECT_LIMIT: u64 = 160;

/// `(n + 1) as f64` without overflowing at `u64::MAX` (which rounds to 2**64 either way)
#[inline]
fn succ_f64(n: u64) -> f64 {
    // Unlike in xsf, saturates at u64::MAX instead of overflowing (UB in C++)
    n.saturating_add(1) as f64
}

//
// Compute sum_{i=m}^{n} i**-a.
//
// This function assumes 1 <= m <= n and `a` is finite.
// An empty prefix also sums to zero.
//
fn direct_sum_powers(m: u64, n: u64, a: f64) -> f64 {
    let add_term = |sum: f64, i: u64| sum + (i as f64).powf(-a);
    if a >= 0.0 {
        (m..=n).rev().fold(0.0, add_term)
    } else {
        (m..=n).fold(0.0, add_term)
    }
}

// Unlike in xsf, long sums use the finite Euler-Maclaurin formula.
fn sum_powers(m: u64, n: u64, a: f64) -> f64 {
    // Amortize the endpoint work over a range longer than the shifted prefix.
    if n - m < DIRECT_LIMIT {
        direct_sum_powers(m, n, a)
    } else {
        long_sum_powers(m, n, a)
    }
}

fn em_tail_start(m: u64, n: u64, a: f64) -> Option<u64> {
    // Keep the fifth-order Euler-Maclaurin remainder below roundoff.
    let start = m.max((EM_STEP as f64 * (a.abs() + EM_TERMS as f64 - 0.5)).ceil() as u64);
    // Short tails cost less to sum than to evaluate the endpoint corrections.
    (n.saturating_sub(start) >= EM_TAIL_LIMIT).then_some(start)
}

fn long_sum_powers(m: u64, n: u64, a: f64) -> f64 {
    // Unlike in xsf, the harmonic prefix uses digamma.
    if a == 1.0 && m == 1 {
        return digamma(succ_f64(n)) + EGAMMA;
    }
    // Beyond the half-subnormal exponent at 2, all terms after 1 round away.
    if a > f64::from(1 - MIN_SUBNORMAL_EXP) {
        return f64::from(u8::from(m == 1));
    }
    let upper = (n as f64).powf(-a);
    if upper.is_infinite() {
        return upper;
    }
    let Some(start) = em_tail_start(m, n, a) else {
        return direct_sum_powers(m, n, a);
    };
    let (x, y) = (start as f64, n as f64);
    let lower = x.powf(-a);
    let log_ratio = ((n - start) as f64 / x).ln_1p();
    let (base, scale) = if a <= 1.0 { (y, upper) } else { (x, lower) };
    let decay = -(1.0 - a).abs();
    let factor = base
        * if a == 1.0 {
            log_ratio
        } else {
            (decay * log_ratio).exp_m1() / decay
        };
    let integral = if scale < f64::MIN_POSITIVE {
        let half = base.powf(-0.5 * a);
        half * (half * factor)
    } else {
        scale * factor
    };
    let correction = |x: f64| {
        let inv = x.recip();
        let mut term = a * inv;
        let mut sum = 0.0;
        for (i, c) in ZETA_A[..EM_TERMS].iter().enumerate() {
            sum += term / c;
            let j = (2 * i + 1) as f64;
            term *= ((a + j) * inv) * ((a + j + 1.0) * inv);
        }
        sum
    };
    let endpoints = lower * (0.5 + correction(x)) + upper * (0.5 - correction(y));
    (integral + endpoints) + direct_sum_powers(m, start - 1, a)
}

//
// Computes
//
//      sum_{i=j}^{k} i**-a
//      -------------------
//      sum_{i=1}^{n} i**-a
//
// Requires 1 <= j <= k <= n and finite a.
//
fn normalized_sum_powers(j: u64, k: u64, n: u64, a: f64) -> f64 {
    // Unlike in xsf, long ranges can sum the numerator and denominator separately (capped at 1).
    let direct_terms = |m, n| {
        if a == 1.0 && m == 1 {
            0
        } else {
            // Count each tail as the direct terms it replaces at the cutoff.
            em_tail_start(m, n, a).map_or(n - m + 1, |start| start - m + EM_TAIL_LIMIT)
        }
    };
    // Split long ranges when they require fewer direct terms.
    if n > DIRECT_LIMIT
        && (direct_terms(j, k).saturating_add(direct_terms(1, n)) < n
            // Overflow at the upper endpoint lets the denominator return immediately.
            // It needs -a * log2(n) > MAX_EXP with log2(n) <= 64.
            || (-a > f64::from(f64::MAX_EXP) / f64::from(u64::BITS)
                && (n as f64).powf(-a).is_infinite()))
    {
        return long_sum_powers(j, k, a) / long_sum_powers(1, n, a);
    }
    let mut numer = 0.0;
    let mut denom = 0.0;
    if a >= 0.0 {
        for i in (1..=n).rev() {
            let term = (i as f64).powf(-a);
            denom += term;
            if i >= j && i <= k {
                numer += term;
            }
        }
    } else {
        for i in 1..=n {
            let term = (i as f64).powf(-a);
            denom += term;
            if i >= j && i <= k {
                numer += term;
            }
        }
    }
    numer / denom
}

/// Generalized harmonic number $H_{n,a}$
///
/// Corresponds to `xsf::gen_harmonic`, which is used by [`scipy.stats.zipfian`][zipfian].
///
/// [zipfian]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.zipfian.html
///
/// # Definition
///
/// $$
/// H_{n,a} = \sum_{i=1}^n i^{-a}
/// $$
///
/// where $n \ge 1$ is an integer and $a$ is real.
///
/// - Returns `NaN` if $n = 0$.
///
/// # See also
/// - [`normalized_gen_harmonic`]: ratio of partial sums of $i^{-a}$
/// - [`zeta`](crate::zeta): Hurwitz zeta function $\zeta(z, q)$
#[must_use]
pub fn gen_harmonic(n: u64, a: f64) -> f64 {
    if n < 1 {
        return f64::NAN;
    }
    if n == 1 {
        // IEEE: pow(1.0, _) is 1.0.
        return 1.0;
    }
    if a.is_nan() {
        return f64::NAN;
    }
    if a.is_infinite() {
        return if a > 0.0 {
            // a = +inf
            1.0
        } else {
            // a = -inf
            f64::INFINITY
        };
    }
    if a == 0.0 {
        return n as f64;
    }
    // Unlike in xsf, skip the zeta subtraction when the pole dominates both terms.
    if a < ZETA_MIN_EXPONENT {
        sum_powers(1, n, a)
    } else {
        // If here, we know a is finite and a > 1, and n > 1.
        //
        // For a > 1, we can use the formula zeta(a, 1) - zeta(a, n + 1),
        // where zeta(a, k) is the Hurwitz zeta function.
        // But if zeta(a, 1) and zeta(a, n + 1) are close, precision is lost
        // in the subtraction, so we use the explicit sum instead. We consider
        // the values "close" if zeta(a, n + 1)/zeta(a, 1) > zeta_ratio_threshold.
        //
        let z1 = zeta(a, 1.0);
        let znp1 = zeta(a, succ_f64(n));
        if znp1 / z1 <= ZETA_RATIO_THRESHOLD {
            z1 - znp1
        } else {
            sum_powers(1, n, a)
        }
    }
}

/// Normalized generalized harmonic number $\sum_{i=j}^k i^{-a} \big/ \sum_{i=1}^n i^{-a}$
///
/// Corresponds to `xsf::normalized_gen_harmonic`, which is used by
/// [`scipy.stats.zipfian`][zipfian].
///
/// [zipfian]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.zipfian.html
///
/// # Definition
///
/// $$
/// \frac{\sum_{i=j}^k i^{-a}}{\sum_{i=1}^n i^{-a}}
/// $$
///
/// where $j$, $k$ and $n$ are integers with $1 \le j \le k \le n$, and $a$ is real.
///
/// - Returns `NaN` unless $1 \le j \le k \le n$.
///
/// # See also
/// - [`gen_harmonic`]: generalized harmonic number $H_{n,a}$
#[must_use]
pub fn normalized_gen_harmonic(j: u64, k: u64, n: u64, a: f64) -> f64 {
    if j < 1 || k < j || n < k {
        return f64::NAN;
    }
    //
    // Now we know 1 <= j <= k <= n
    //
    if n == 1 {
        // IEEE: pow(1.0, _) is 1.0.
        // n == 1 implies j == k == 1.
        return 1.0;
    }
    if a.is_nan() {
        return f64::NAN;
    }
    if a.is_infinite() {
        return if a > 0.0 {
            // a = +inf
            if j == 1 {
                // Numerator and denominator are both 1.
                1.0
            } else {
                // Numerator is 0, denominator is 1.
                0.0
            }
        } else {
            // a = -inf
            if k == 1 {
                // Numerator is 1, denominator is +inf.
                0.0
            } else {
                // Numerator and denominator are both +inf.
                f64::NAN
            }
        };
    }
    if a == 0.0 {
        return (k - j + 1) as f64 / n as f64;
    }
    // Unlike in xsf, skip both zeta subtractions when the full range fails the ratio test.
    let ratio = if a < ZETA_MIN_EXPONENT {
        normalized_sum_powers(j, k, n, a)
    } else {
        // If here, we know a is finite and a > 1, n > 1, and 1 <= j <= k <= n.
        // See the comments in _gen_harmonic() for an explanation of why
        // we check the ratios of the zeta functions before using them
        // to compute the result.
        let zj = zeta(a, j as f64);
        let zkp1 = zeta(a, succ_f64(k));
        let z1 = zeta(a, 1.0);
        let znp1 = zeta(a, succ_f64(n));
        let zeta_numer_ok = zkp1 / zj < ZETA_RATIO_THRESHOLD;
        let zeta_denom_ok = znp1 / z1 < ZETA_RATIO_THRESHOLD;
        if zeta_numer_ok {
            if zeta_denom_ok {
                // OK to use the zeta formula for the numerator
                // and denominator.
                (zj - zkp1) / (z1 - znp1)
            } else {
                (zj - zkp1) / sum_powers(1, n, a)
            }
        } else if zeta_denom_ok {
            sum_powers(j, k, a) / (z1 - znp1)
        } else {
            normalized_sum_powers(j, k, n, a)
        }
    };
    // Keep NaN from overflowing sums.
    if ratio > 1.0 { 1.0 } else { ratio }
}
