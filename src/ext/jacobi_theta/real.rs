use core::f64::consts::PI;

use super::{real_shift, shift_nome};
use crate::ext::ln_dd;
use crate::utils::neg_if_odd;
use crate::xsf::cephes::consts::MACHEP;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, FRAC_PI_2_DD};
use crate::xsf::reduce_radians_dd;

// θ_j(z, q) as (m, e) with θ_j(z, q) = m * exp(e).
pub(super) fn theta(j: i32, z: f64, q: f64) -> (f64, f64) {
    if q == 0.0 {
        (f64::from(j >= 3), 0.0)
    } else {
        let (x, quadrant) = reduce_radians_dd(z);
        let (j, sign) = real_shift(shift_nome(j, q < 0.0), quadrant);
        let q = q.abs();
        // At exp(-π) the nome and its modular transform coincide.
        let (m, e) = if q <= (-PI).exp() {
            (fourier(j, x.hi, q), 0.0)
        } else {
            gaussians(j, x, q)
        };
        (sign * m, e)
    }
}

fn fourier(j: i32, x: f64, q: f64) -> f64 {
    let harmonic = |angle: f64| if j == 1 { angle.sin() } else { angle.cos() };
    let odd = i32::from(j <= 2);
    let alternating = i32::from(j == 1 || j == 4);
    let mut tail = 0.0;
    for n in 1.. {
        let k = f64::from(2 * n + odd);
        let weight = q.powi(n * (n + odd));
        // Even at a zero of theta_1, |sin(k*x)| <= k*|sin(x)|.
        if weight * k < MACHEP {
            break;
        }
        let term = weight * harmonic(k * x);
        tail += neg_if_odd(n * alternating, term);
    }
    if j <= 2 {
        (2.0 * q.sqrt().sqrt()) * (harmonic(x) + tail)
    } else {
        1.0 + 2.0 * tail
    }
}

// Pair the modular Gaussians at opposite centers and factor out the nearest one.
fn gaussians(j: i32, x: Dd, q: f64) -> (f64, f64) {
    let inv_t = 1.0 / -ln_dd(q);
    let half = i32::from(j == 1 || j == 4);
    let alternating = i32::from(j <= 2);
    let center = if half == 1 { FRAC_PI_2_DD } else { Dd::ZERO };
    let distance = center - x.abs();
    let mut sum = f64::from(1 - half);
    for n in (1 - half).. {
        let shift = f64::from(n) * PI;
        let weight = (-shift * (shift + 2.0 * distance.hi) * inv_t.hi).exp();
        let separation = -4.0 * (center.hi + shift) * inv_t.hi * x.hi.abs();
        let pair = weight
            * if j == 1 {
                -separation.exp_m1()
            } else {
                1.0 + separation.exp()
            };
        sum += neg_if_odd(n * alternating, pair);
        if pair <= f64::EPSILON * sum.abs() {
            break;
        }
    }
    let exponent = -distance * distance * inv_t;
    let scale = (PI * inv_t.hi).sqrt() * exponent.lo.exp();
    let m = sum * scale;
    (if j == 1 { m.copysign(x.hi) } else { m }, exponent.hi)
}
