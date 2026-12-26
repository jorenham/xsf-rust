use core::f64::consts::LN_2;

use crate::consts::SQRT_TAU;
use crate::utils::mul_exp;
use crate::xsf::cephes::lgam_stirling_corr;
use crate::xsf::log::log1pmx;

pub(super) fn sf(n: i32, x: f64) -> f64 {
    let s = f64::from(n) * x * x;
    let twice = smirnov_twice(n, x, s);
    if x < 0.5 {
        // The second harmonic of Pelz-Good, matched in log space through order 1/n. The factor
        // (1 - 4*x^2)*exp(4*x^2) preserves that order and makes the correction vanish at x = 1/2.
        let square = 4.0 * x * x;
        let log_overlap =
            -8.0 * s - (8.0 / 3.0) * x + (s * (24.0 - 64.0 * s) - 2.0) / (9.0 * f64::from(n));
        twice - 2.0 * (1.0 - square) * (log_overlap + square).exp()
    } else {
        twice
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
