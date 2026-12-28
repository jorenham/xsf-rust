use core::f64::consts::LN_2;

use super::SPECTRAL_MIN_NX;
use crate::consts::SQRT_TAU;
use crate::utils::mul_exp;
use crate::xsf::cephes::{lgam_stirling_corr, smirnov_contour};
use crate::xsf::log::log1pmx;

/// -ln(ε/2)
const NEGLIGIBLE: f64 = f64::MANTISSA_DIGITS as f64 * LN_2;
/// From this n x^2 on, three alternating crossings of the two bounds are negligible, as their
/// probability is ~e^(-16 n x^2) relative to the SF.
pub(super) const MIN_NX2: f64 = NEGLIGIBLE / 16.0;

/// Largest n for which some of the tail lies below n x = 16. For larger n, the poles that
/// `smirnov_contour` omits are below 3e-15 relative to the SF in Arb probes.
const SUM_MAX_N: i32 = (SPECTRAL_MIN_NX * SPECTRAL_MIN_NX / MIN_NX2) as i32;

/// 2 P(D+ > x) - P(D+ > x, D- > x) with the one-sided statistics D+ and D-, for n x^2 >= `MIN_NX2`
/// or x >= 1/2
pub(super) fn sf(n: i32, x: f64) -> f64 {
    let nf = f64::from(n);
    let t = nf * x;
    let s = t * x;
    // Relative to the SF, the overlap is ~e^(-6 s).
    if x >= 0.5 || 6.0 * s >= NEGLIGIBLE {
        smirnov_twice(n, x, s)
    } else if n <= SUM_MAX_N {
        2.0 * smirnov_sum(n, x) - overlap(n, t)
    } else {
        // The integrand of P(D+ > x, D- > x) is that of P(D+ > x) times e^(-t w) / (1 - g).
        smirnov_contour(nf, x, |g, w| g * (2.0 - (-t * w).exp() / (1.0 - g))).0
    }
}

/// P(D+ > x, D- > x) for t = n x < n/2, without three alternating crossings
///
/// Let T e^(-T) = z and R(t) = sum_(d >= t) (d - t)^d/d! z^d. At fixed t, sum_n n^n/n! P z^n is
/// e^(2tT) R(2t) if the lower bound is crossed last, and e^(2tT) (1 - T) R(t)^2 if the upper bound
/// is. [z^j] e^(2tT) = 2t (2t + j)^(j-1)/j!, [z^j] e^(2tT) (1 - T) = (4t^2 - j) (2t + j)^(j-2)/j!.
fn overlap(n: i32, t: f64) -> f64 {
    let nf = f64::from(n);
    let u = 2.0 * t;
    let first = t as i32;
    let last = n - 2 * first;
    let r: Vec<f64> = (first..=n - first)
        .map(|d| power_term(f64::from(d) - t, d))
        .collect();
    let sum: f64 = (0..=last)
        .map(|j| {
            let r = &r[..=(last - j) as usize];
            // The sum of r[i] r[len - 1 - i], which is symmetric
            let half = r.len() / 2;
            let pairs: f64 = r[..half]
                .iter()
                .zip(r.iter().rev())
                .map(|(a, b)| a * b)
                .sum();
            let middle = if r.len() % 2 == 1 { r[half] } else { 0.0 };
            let r_squared = 2.0 * pairs + middle * middle;
            let jf = f64::from(j);
            let a = u + jf;
            power_term(a, j) / a * (u * power_term(nf - a, n - j) + (u * u - jf) / a * r_squared)
        })
        .sum();
    sum / power_term(nf, n)
}

/// P(D+ > x) by the Birnbaum-Tingey sum, 10 times faster than the double-double `smirnov`, which is
/// only a few ulps more accurate
fn smirnov_sum(n: i32, x: f64) -> f64 {
    let nf = f64::from(n);
    // Round t = n x to a multiple of the ulp of n, so that t + j and n - t - j are exact, and
    // correct the sum ~e^(-2 t^2 / n) for it.
    let t = (nf * x + nf) - nf;
    let correction = 1.0 - 4.0 * x * nf.mul_add(x, -t);
    let sum: f64 = (0..=(nf - t) as i32)
        .map(|j| {
            let a = t + f64::from(j);
            t / a * power_term(a, j) * power_term(nf - a, n - j)
        })
        .sum();
    correction * sum / power_term(nf, n)
}

/// a^k / k! for k <= `SUM_MAX_N`, or 0 for a < 0 < k
fn power_term(a: f64, k: i32) -> f64 {
    static INV_FACTORIAL: [f64; SUM_MAX_N as usize + 1] = {
        let mut table = [1.0; SUM_MAX_N as usize + 1];
        let mut k = 1;
        while k < table.len() {
            table[k] = table[k - 1] / k as f64;
            k += 1;
        }
        table
    };
    // `powi` is slower, as its branches on the bits of k are mispredicted.
    (0..=SUM_MAX_N.ilog2())
        .fold((INV_FACTORIAL[k as usize], a.max(0.0)), |(term, square), bit| {
            (term * if (k >> bit) & 1 == 1 { square } else { 1.0 }, square * square)
        })
        .0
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
