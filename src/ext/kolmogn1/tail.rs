use core::f64::consts::LN_2;

use crate::consts::SQRT_TAU;
use crate::utils::mul_exp;
use crate::xsf::cephes::{lgam_stirling_corr, smirnov_contour, smirnov_contour_applies};
use crate::xsf::log::log1pmx;

/// -ln(ε/2)
const NEGLIGIBLE: f64 = f64::MANTISSA_DIGITS as f64 * LN_2;
/// From this n x^2 on, three alternating crossings of the two bounds are negligible, as their
/// probability is ~e^(-16 n x^2) relative to the SF.
pub(super) const MIN_NX2: f64 = NEGLIGIBLE / 16.0;

/// 2 P(D+ > x) - P(D+ > x, D- > x) with the one-sided statistics D+ and D-, for n x^2 >= `MIN_NX2`
/// or x >= 1/2
pub(super) fn sf(n: i32, x: f64) -> f64 {
    let nf = f64::from(n);
    let t = nf * x;
    let s = t * x;
    // Relative to the SF, the overlap is ~e^(-6 n x^2).
    let overlaps = x < 0.5 && 6.0 * s < NEGLIGIBLE;
    let twice = if smirnov_contour_applies(t, x) {
        2.0 * smirnov_contour(nf, x, |g| g).0
    } else if overlaps {
        2.0 * smirnov_sum(n, x)
    } else {
        smirnov_twice(n, x, s)
    };
    if overlaps {
        twice - overlap(n, x)
    } else {
        twice
    }
}

/// P(D+ > x, D- > x) for x < 1/2, without three alternating crossings
///
/// Let T e^(-T) = z, t = n x and R(t) = sum_(d >= t) (d - t)^d/d! z^d. The series in z of n^n/n!
/// times the probability is e^(2tT) R(2t), for P(D+ > 2x), if the lower bound is crossed last, and
/// e^(2tT) (1 - T) R(t)^2 if the upper bound is.
fn overlap(n: i32, x: f64) -> f64 {
    /// From here on, the error of the contour integral is negligible relative to the SF.
    const CONTOUR_MIN_N: i32 = 64;
    if n >= CONTOUR_MIN_N {
        // At the poles that it takes into account, (1 - T) R(t)^2 / R(2t) = g / (1 - g).
        smirnov_contour(f64::from(n), 2.0 * x, |g| g / (1.0 - g)).0
    } else {
        smirnov_sum(n, 2.0 * x) + upper_last_sum(n, f64::from(n) * x)
    }
}

/// n!/n^n times the coefficient of z^n in e^(2tT) (1 - T) R(t)^2, see `overlap`
fn upper_last_sum(n: i32, t: f64) -> f64 {
    let r: Vec<f64> = (0..=n).map(|d| scaled_power(f64::from(d) - t, d)).collect();
    let width = 2.0 * t;
    let sum: f64 = (0..=n)
        .map(|j| {
            let r = &r[..=(n - j) as usize];
            let r_squared: f64 = r.iter().zip(r.iter().rev()).map(|(a, b)| a * b).sum();
            let jf = f64::from(j);
            let a = width + jf;
            (width * width - jf) / (a * a) * scaled_power(a, j) * r_squared
        })
        .sum();
    sum / scaled_power(f64::from(n), n)
}

/// P(D+ > x) by the Birnbaum-Tingey sum
fn smirnov_sum(n: i32, x: f64) -> f64 {
    let nf = f64::from(n);
    // Round t = n x to a multiple of the ulp of n, so that t + j and n - t - j are exact, and
    // correct the sum ~e^(-2 t^2 / n) for it.
    let t = (nf * x + nf) - nf;
    let correction = 1.0 - 4.0 * x * nf.mul_add(x, -t);
    let sum: f64 = (0..=n)
        .map(|j| {
            let a = t + f64::from(j);
            t / a * scaled_power(a, j) * scaled_power(nf - a, n - j)
        })
        .sum();
    correction * sum / scaled_power(nf, n)
}

/// (a/4)^k / k!, or 0 for a <= 0. The scale 1/4 avoids overflow and cancels in the sums.
fn scaled_power(a: f64, k: i32) -> f64 {
    /// For larger n with an overlap, the contour integral applies from `MIN_NX2` on.
    const MAX_N: usize = 170;
    static INV_FACTORIAL: [f64; MAX_N + 1] = {
        let mut table = [1.0; MAX_N + 1];
        let mut k = 1;
        while k <= MAX_N {
            table[k] = table[k - 1] / k as f64;
            k += 1;
        }
        table
    };
    if a > 0.0 {
        (0.25 * a).powi(k) * INV_FACTORIAL[k as usize]
    } else {
        0.0
    }
}

/// Twice the one-sided Smirnov survival probability for 0 < x < 1, by trapezoidal sums of the
/// Birnbaum-Tingey terms on the integer lattice.
fn smirnov_twice(n: i32, x: f64, s: f64) -> f64 {
    /// At this point the DKW bound is less than half the smallest subnormal.
    const ZERO_S: f64 = 0.5 * (f64::MANTISSA_DIGITS as f64 + 2.0 - f64::MIN_EXP as f64) * LN_2;
    /// Narrower peaks in the deep tail need more initial nodes.
    const MIN_NODES: f64 = 64.0;
    const NODES_PER_SQRT_S: f64 = 16.0;
    const REL_TOL: f64 = 1e-12;
    if s >= ZERO_S {
        return 0.0;
    }

    let nf = f64::from(n);
    let t = nf * x;
    let last = (n - t.ceil() as i32) as usize;
    let shift = 2.0 * s;
    let corr = lgam_stirling_corr(nf) + shift;
    let half_first = 0.5 * (nf * (-x).ln_1p() + shift).exp();
    let term = |j| {
        let j = j as f64;
        let m = nf - j;
        let a = t / j;
        let b = t / m;
        let right = if b > 0.5 {
            // Recover the exact distance to the endpoint before taking its log.
            let v = (-nf).mul_add(x, m).max(0.0);
            (v / m).ln() + b
        } else {
            log1pmx(-b)
        };
        // Binomial PMF at p = j/n + x, times x/p. The linear terms cancel.
        let log = j * log1pmx(a) + m * right + corr - lgam_stirling_corr(j) - lgam_stirling_corr(m);
        (t / (j + t)) * log.exp() / (SQRT_TAU * (j * (m / nf)).sqrt())
    };

    let max_stride = (nf / (NODES_PER_SQRT_S * s.sqrt()).max(MIN_NODES)) as usize;
    let mut stride = (max_stride.next_power_of_two() / 2).max(1);
    let trapezoid = |stride: usize, sum: f64| stride as f64 * (sum + half_first);
    let mut sum = (stride..=last).step_by(stride).map(term).sum::<f64>();
    while stride > 1 {
        let old = trapezoid(stride, sum);
        stride /= 2;
        sum += (stride..=last).step_by(2 * stride).map(term).sum::<f64>();
        // Convergence of neighboring trapezoidal sums on the integer lattice.
        let estimate = trapezoid(stride, sum);
        if (estimate - old).abs() <= REL_TOL * (estimate + half_first) {
            break;
        }
    }
    // The discrete sum gives the left endpoint full weight at stride one.
    let estimate = trapezoid(stride, sum) + half_first;
    mul_exp(2.0 * estimate, -shift)
}
