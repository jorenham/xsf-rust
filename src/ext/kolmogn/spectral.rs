use std::f64::consts::PI;

use crate::utils::{SQRT_TAU, mul_exp};
use crate::xsf::cephes::lgam_stirling_corr;
use crate::xsf::cephes::polevl::polevl;

/// For k = ceil(t) and h = k-t, the leading minor of order k-1 in qI-H is
/// [z^(k-1)] exp(h*z)/(exp(z)-q*z). By antidiagonal symmetry, the central resolvent entry is this
/// minor squared divided by the determinant. The determinant uses [z^(2k-1)] with exp(2*h*z) in the
/// numerator and the corner correction -(2*h-1)_+^(2k-1)/(2k-1)!. The dominant poles
/// z = a +/- i*theta satisfy a = theta*cot(theta). The other Lambert W branches have |z| >= 2*pi,
/// so their coefficients decay geometrically with matrix order.
pub(super) fn cdf(n: f64, t: f64) -> f64 {
    /// For n*x^2 <= 4, omitted modes contribute less than 1.5e-36 relative.
    const MAX_MODE: i32 = 16;
    let width = 2.0 * t;
    let (leading_rate, leading_weight) = mode(width, 1);
    let mut sum = leading_weight;
    for j in 2..=MAX_MODE {
        let (rate, weight) = mode(width, j);
        let term = weight * (n * (leading_rate - rate)).exp();
        sum += term;
        // The odd terms dominate the even terms and decay at least geometrically.
        if j % 2 == 1 && term <= f64::EPSILON * sum / 8.0 {
            break;
        }
    }

    let normalization = SQRT_TAU * n.sqrt() * lgam_stirling_corr(n).exp();
    mul_exp(normalization * sum, -n * leading_rate)
}

/// Equation for the leading pole pairs: width*theta + eta(theta) = j*pi,
/// where eta = atan((1-a)/theta). The weight is the resolvent residue.
fn mode(width: f64, j: i32) -> (f64, f64) {
    let phase = f64::from(j) * PI;
    let mut theta = phase / (width + 1.0 / 3.0);
    // Two steps leave a relative phase residual below 2e-20 in high-precision checks of modes 1..16
    // at widths 32..8192.
    for _ in 0..2 {
        let (v, slope) = phase_terms(theta);
        let eta = (v / theta).atan();
        theta -= (width * theta + eta - phase) / (width + slope);
    }

    let (v, slope) = phase_terms(theta);
    let ratio = v / theta;
    let sec_plus_one = (1.0 + ratio * ratio).sqrt() + 1.0;
    let weight = if j % 2 == 1 {
        sec_plus_one
    } else {
        -ratio * ratio / sec_plus_one
    };
    (rate(theta, v), weight / (width + slope))
}

/// Below this angle, both eight-term series have relative remainders < 1.7e-18.
const SMALL_ANGLE: f64 = 0.25;

fn phase_terms(theta: f64) -> (f64, f64) {
    /// Bernoulli series for 1 - theta*cot(theta).
    const COEFFICIENTS: [f64; 8] = [
        3617.0 / 162_820_783_125.0,
        4.0 / 18_243_225.0,
        1382.0 / 638_512_875.0,
        2.0 / 93_555.0,
        1.0 / 4725.0,
        2.0 / 945.0,
        1.0 / 45.0,
        1.0 / 3.0,
    ];
    let theta2 = theta * theta;
    let v = if theta <= SMALL_ANGLE {
        theta2 * polevl(theta2, &COEFFICIENTS)
    } else {
        1.0 - theta / theta.tan()
    };
    let slope = 1.0 - 2.0 * v / (theta2 + v * v);
    (v, slope)
}

fn rate(theta: f64, v: f64) -> f64 {
    /// -ln(q/e) = 1 - theta*cot(theta) - ln(sin(theta)/theta).
    const COEFFICIENTS: [f64; 8] = [
        (17.0 / 16.0) * (3617.0 / 162_820_783_125.0),
        (15.0 / 14.0) * (4.0 / 18_243_225.0),
        (13.0 / 12.0) * (1382.0 / 638_512_875.0),
        (11.0 / 10.0) * (2.0 / 93_555.0),
        (9.0 / 8.0) * (1.0 / 4725.0),
        (7.0 / 6.0) * (2.0 / 945.0),
        1.0 / 36.0,
        0.5,
    ];
    if theta <= SMALL_ANGLE {
        let theta2 = theta * theta;
        theta2 * polevl(theta2, &COEFFICIENTS)
    } else {
        v - (theta.sin() / theta).ln()
    }
}
