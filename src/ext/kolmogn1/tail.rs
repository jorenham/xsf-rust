use core::f64::consts::{SQRT_2, TAU};

use crate::consts::SQRT_TAU;
use crate::utils::mul_exp;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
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
/// `0 < x < 1`. With `SLOPE` the stride follows an aliasing estimate, otherwise it halves until
/// neighboring sums agree.
pub(crate) fn smirnov_lattice<const SLOPE: bool>(n: i32, x: f64, scale: f64) -> (f64, f64) {
    /// At this point the DKW bound is less than half the smallest subnormal.
    const ZERO_S: f64 =
        0.5 * (f64::MANTISSA_DIGITS as f64 + 2.0 - f64::MIN_EXP as f64) * std::f64::consts::LN_2;
    /// Narrower peaks in the deep tail need more initial nodes.
    const MIN_NODES: f64 = 64.0;
    const NODES_PER_SQRT_S: f64 = 16.0;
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
    let trapezoid = |stride: usize, sum| {
        let (value, slope) = add(sum, half_first);
        (stride as f64 * value, stride as f64 * slope)
    };

    let (stride, sum) = if SLOPE {
        let stride = aliasing_stride(t, s);
        // Compensated, since the rounding of up to ~10^5 terms would exceed the aliasing error.
        let (value, slope) = (stride..=last)
            .step_by(stride)
            .map(term)
            .fold((Dd::ZERO, Dd::ZERO), |(a, b), (v, d)| (a + v, b + d));
        (stride, (value.into(), slope.into()))
    } else {
        let max_stride = (nf / (NODES_PER_SQRT_S * s.sqrt()).max(MIN_NODES)) as usize;
        let mut stride = (max_stride.next_power_of_two() / 2).max(1);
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
        (stride, sum)
    };
    // The discrete sum gives the left endpoint full weight at stride one.
    let (value, slope) = add(trapezoid(stride, sum), half_first);
    (mul_exp(scale * value, -shift), mul_exp(scale * slope, -shift))
}

/// A lattice stride whose estimated aliasing error in `smirnov_lattice` is near rounding, for both
/// the sum and its slope, given `t = n x` and `s = n x^2`.
fn aliasing_stride(t: f64, s: f64) -> usize {
    // A stride h aliases the frequencies 2 pi k / h (Poisson summation), which the edges dominate.
    // Near j = 0 the terms approach e^(-s/2) times the generalized Poisson law with characteristic
    // function exp(-t (1 - u)), u e^(-u) = e^(-1 - i w) (Consul and Jain, Technometrics 1973), and
    // the other edge is smaller. Relative to the sum e^(-2 s), this edge model puts the k = +-1
    // aliases near 4 exp(3 s / 2 - t (1 - Re u)). For the slope, multiply by decay / (2 sqrt(2) s).
    // Both are asymptotic estimates, measured with a 2x margin.
    let value = (4.0 / f64::EPSILON).ln() + 1.5 * s;
    let decay = value + (1.0 + value / (2.0 * SQRT_2 * s)).ln();
    // Solve 1 - Re u = decay / t on |u| = e^(Re u - 1) for w; past w = pi the NaN gives stride 1.
    let re = 1.0 - decay / t;
    let im = ((2.0 * (re - 1.0)).exp() - re * re).sqrt();
    ((TAU / (im.atan2(re) - im)) as usize).max(1)
}
