//! Gamma ratios and their roundoff estimates for the connection coefficients.

use core::f64::consts::{FRAC_1_PI, PI};

use super::power::ScaledC64;
use super::{C64, c64};
use crate::ext::{Scaled, fold_exp, mul_gamma_ratio};
use crate::utils::is_nonpos_int;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, two_sum};
use crate::xsf::cephes::lanczos::LANCZOS_G;
use crate::xsf::cephes::{gamma, gammasgn, lanczos_sum_expg_scaled, lgam, rgamma};

fn four_gammas_lanczos(u: f64, v: f64, w: f64, x: f64) -> f64 {
    // Γ(t) = L(t) ((t + g - 1/2) / e)^(t - 1/2), after reflecting t < 1/2.
    // Since u + v = w + x, we can absorb the largest power into the other three,
    // avoiding intermediate overflow and underflow. The caller orders |u| ≥ |v|
    // and |w| ≥ |x|, so only u and w can have the largest magnitude.
    // At a pole the Lanczos expression can spuriously give a finite value.
    if is_nonpos_int(u) || is_nonpos_int(v) {
        // The sign of the divergence depends on the direction of approach.
        return f64::NAN;
    }
    if is_nonpos_int(w) || is_nonpos_int(x) {
        return 0.0;
    }

    let (u_num, u_den, ugh, u_prime) = lanczos_parts(u);
    let (v_num, v_den, vgh, v_prime) = lanczos_parts(v);
    let (w_num, w_den, wgh, w_prime) = lanczos_parts(w);
    let (x_num, x_den, xgh, x_prime) = lanczos_parts(x);
    let mut result = u_num / u_den * v_num / v_den * w_den / w_num * x_den / x_num;

    if u.abs() >= w.abs() {
        // u has greatest absolute value. Absorb ugh into the others.
        result *= pow_ratio(vgh, ugh, v_prime - u_prime, v, v > 100.0);
        result *= pow_ratio(ugh, wgh, u_prime - w_prime, w, u > 100.0);
        result *= pow_ratio(ugh, xgh, u_prime - x_prime, x, u > 100.0);
    } else {
        // w has greatest absolute value. Absorb wgh into the others.
        result *= pow_ratio(ugh, wgh, u_prime - w_prime, u, u > 100.0);
        result *= pow_ratio(vgh, wgh, v_prime - w_prime, v, v > 100.0);
        result *= pow_ratio(wgh, xgh, w_prime - x_prime, x, x > 100.0);
    }
    result
}

/// `(num, den, gh, t')`, with `num / den` the Lanczos sum factor of `gamma(t)`, `t'` either `t` or
/// `1 - t` if `t < 0.5` (reflection), and `gh = t' + g - 1/2`
///
/// `num` or `den` is 1, so that `r * num / den` rounds as a single product or quotient.
fn lanczos_parts(t: f64) -> (f64, f64, f64, f64) {
    if t >= 0.5 {
        (lanczos_sum_expg_scaled(t), 1.0, t + LANCZOS_G - 0.5, t)
    } else {
        let den = lanczos_sum_expg_scaled(1.0 - t) * (PI * t).sin() * FRAC_1_PI;
        (1.0, den, 0.5 - t + LANCZOS_G, 1.0 - t)
    }
}

/// `(num_gh / den_gh)^(e - 1/2)`, where `d` is the difference of the primed arguments of `num_gh`
/// and `den_gh` (before the Lanczos shift), via `ln_1p(d / den_gh)` if `big` and the base is close
/// to 1
fn pow_ratio(num_gh: f64, den_gh: f64, d: f64, e: f64, big: bool) -> f64 {
    if (d * (e - 0.5)).abs() < 100.0 * den_gh && big {
        // Boost's beta-function criterion for a base close to one.
        ((e - 0.5) * (d / den_gh).ln_1p()).exp()
    } else {
        (num_gh / den_gh).powf(e - 0.5)
    }
}

/// Range where the direct ratio was more accurate in scipy/special/_precompute/hyp2f1_data.py.
pub(super) fn in_direct_gamma_range(args: impl IntoIterator<Item = f64>) -> bool {
    args.into_iter().all(|x| x.abs() <= 100.0)
}

pub(super) fn four_gammas(u: f64, v: f64, w: f64, x: f64) -> f64 {
    four_gammas_estimate(u, v, w, x).0
}

/// The `pole_rounding` of c - p, if inexact
pub(super) fn difference_rounding(c: f64, p: f64) -> f64 {
    match two_sum(c, -p) {
        (_, 0.0) => 0.0,
        (difference, _) => pole_rounding(difference),
    }
}

/// The relative error of terms proportional to the distance of `p` to a nonpositive integer from
/// the rounding of `p`
pub(super) fn pole_rounding(p: f64) -> f64 {
    if p.round() > 0.0 {
        0.0
    } else {
        f64::EPSILON * p.abs() / super::integer_distance(p)
    }
}

/// The Lanczos formula absorbs the largest magnitude. Preserve the order of ties.
fn ordered_args([u, v, w, x]: [f64; 4]) -> [f64; 4] {
    let order = |a: f64, b: f64| if b.abs() > a.abs() { (b, a) } else { (a, b) };
    let (u, v) = order(u, v);
    let (w, x) = order(w, x);
    [u, v, w, x]
}

/// Direct factors of the four-gamma ratio.
fn gamma_products([u, v, w, x]: [f64; 4]) -> (f64, f64) {
    (gamma(u) * gamma(v), rgamma(w) * rgamma(x))
}

/// One epsilon per recurrence step or unit of the exponent.
fn gamma_roundoff(args: [f64; 4]) -> f64 {
    f64::EPSILON * args.map(|t| t.abs() + 1.0).iter().sum::<f64>()
}

/// Direct ratio and relative roundoff bound when all three products are normal.
pub(super) fn direct_four_gammas(args: [f64; 4]) -> Option<(f64, f64)> {
    in_direct_gamma_range(args).then_some(())?;
    let args = ordered_args(args);
    let (num, reciprocal) = gamma_products(args);
    let result = num * reciprocal;
    (num.is_normal() && reciprocal.is_normal() && result.is_normal())
        .then(|| (result, gamma_roundoff(args)))
}

/// `four_gammas`, and an estimated bound of its relative error: eps per unit of each argument (the
/// rounding of a recurrence or of the exponent of a power), with the rounding of pi t in the sine
/// of each argument t < 1/2 that the Lanczos approximation reflects, or that of the logarithms
//
// Unlike in xsf, also estimate the error.
pub(super) fn four_gammas_estimate(u: f64, v: f64, w: f64, x: f64) -> (f64, f64) {
    let args @ [u, v, w, x] = ordered_args([u, v, w, x]);
    let powers = gamma_roundoff(args);
    if in_direct_gamma_range(args) {
        let (num, reciprocal) = gamma_products(args);
        let result = num * reciprocal;
        if result.is_finite() && result != 0.0 {
            return (result, powers);
        }
    }
    let result = four_gammas_lanczos(u, v, w, x);
    if result.is_finite() && result != 0.0 {
        return (result, powers + args.map(pole_rounding).iter().sum::<f64>());
    }
    // If overflow or underflow, try again with logs.
    let logs = [lgam(v), lgam(x), lgam(u), lgam(w)];
    let magnitude = (logs[0] - logs[1] + logs[2] - logs[3]).exp();
    let result = magnitude * (gammasgn(u) * gammasgn(w) * gammasgn(v) * gammasgn(x));
    let rounding = f64::EPSILON * logs.map(f64::abs).iter().sum::<f64>();
    (result, powers + rounding)
}

pub(super) fn scaled_gamma_ratio(
    num: impl IntoIterator<Item = Dd>,
    den: impl IntoIterator<Item = Dd>,
) -> Option<Scaled> {
    mul_gamma_ratio(num, den, || Scaled::new(1.0, 0, 0.0))
}

/// The product of the gamma functions at `num` divided by that at `den`, or 0 at a pole
pub(super) fn gamma_ratio<const N: usize, const M: usize>(num: [Dd; N], den: [Dd; M]) -> ScaledC64 {
    // (directly where that tends to be more accurate, as in `four_gammas`)
    let (num_f64, den_f64) = (num.map(f64::from), den.map(f64::from));
    if in_direct_gamma_range(num_f64.into_iter().chain(den_f64)) {
        let direct = num_f64.map(gamma).iter().product::<f64>()
            * den_f64.map(rgamma).iter().product::<f64>();
        if direct.is_normal() {
            return ScaledC64::from(c64(direct, 0.0)).normalized();
        }
    }
    scaled_gamma_ratio(num, den).map_or(ScaledC64::from(C64::ZERO), |y| {
        let Scaled { m, e, .. } = fold_exp(y);
        ScaledC64 {
            mantissa: c64(m, 0.0),
            exponent: e.into(),
        }
    })
}
