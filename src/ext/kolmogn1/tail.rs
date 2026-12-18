use crate::utils::{SQRT_TAU, mul_exp};
use crate::xsf::cephes::lgam_stirling_corr;
use crate::xsf::log::log1pmx;

pub(super) fn sf(n: i32, x: f64) -> f64 {
    let s = f64::from(n) * x * x;
    let (twice, _) = smirnov_lattice::<false>(n, x, 2.0);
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

/// `scale` times the one-sided Smirnov survival probability `P(D_n^+ >= x)` and, if `SLOPE`, its
/// derivative in `x`, by trapezoidal sums of the Birnbaum-Tingey terms on the integer lattice, for
/// `0 < x < 1`.
pub(crate) fn smirnov_lattice<const SLOPE: bool>(n: i32, x: f64, scale: f64) -> (f64, f64) {
    /// At this point the DKW bound is less than half the smallest subnormal.
    const ZERO_S: f64 =
        0.5 * (f64::MANTISSA_DIGITS as f64 + 2.0 - f64::MIN_EXP as f64) * std::f64::consts::LN_2;
    /// Narrower peaks in the deep tail need more initial nodes.
    const MIN_NODES: f64 = 64.0;
    const NODES_PER_SQRT_S: f64 = 16.0;
    /// Near j = 0 the terms follow `j^(-3/2) exp(-(n x)^2/(2 j))`, a first-passage density up to a
    /// factor, so they vary on the scale (n x)^2.
    const NODES_PER_EDGE: f64 = 16.0;
    const REL_TOL: f64 = 1e-12;
    let nf = f64::from(n);
    let s = nf * x * x;
    if s >= ZERO_S {
        return (0.0, 0.0);
    }

    let t = nf * x;
    let last = (n - t.ceil() as i32) as usize;
    let shift = 2.0 * s;
    let corr = lgam_stirling_corr(nf) + shift;
    // d/dx ln of term j: 1/x + (j - 1)/p - (n - j)/(1 - p), with p = j/n + x and m = n - j.
    let log_slope = |j: f64, m: f64| 1.0 / x - nf * (nf * t + m - t) / ((j + t) * (m - t));
    let first = 0.5 * (nf * (-x).ln_1p() + shift).exp();
    let half_first = (first, first * log_slope(0.0, nf));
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
        let value = (t / (j + t)) * log.exp() / (SQRT_TAU * (j * (m / nf)).sqrt());
        // The term vanishes at an integer endpoint m = n x, where its log slope is infinite.
        if SLOPE && value != 0.0 {
            (value, value * log_slope(j, m))
        } else {
            (value, 0.0)
        }
    };
    let add = |(a, b): (f64, f64), (c, d): (f64, f64)| (a + c, b + d);
    let lattice_sum =
        |start: usize, step| (start..=last).step_by(step).map(term).fold((0.0, 0.0), add);

    let max_stride =
        (nf / (NODES_PER_SQRT_S * s.sqrt()).max(MIN_NODES)).min(t * t / NODES_PER_EDGE) as usize;
    let mut stride = (max_stride.next_power_of_two() / 2).max(1);
    let trapezoid = |stride: usize, sum| {
        let (value, slope) = add(sum, half_first);
        (stride as f64 * value, stride as f64 * slope)
    };
    let mut sum = lattice_sum(stride, stride);
    while stride > 1 {
        let old = trapezoid(stride, sum);
        stride /= 2;
        sum = add(sum, lattice_sum(stride, 2 * stride));
        // Convergence of neighboring trapezoidal sums on the integer lattice.
        let estimate = trapezoid(stride, sum);
        if (estimate.0 - old.0).abs() <= REL_TOL * (estimate.0 + half_first.0) {
            break;
        }
    }
    // The discrete sum gives the left endpoint full weight at stride one.
    let (value, slope) = add(trapezoid(stride, sum), half_first);
    (mul_exp(scale * value, -shift), mul_exp(scale * slope, -shift))
}
