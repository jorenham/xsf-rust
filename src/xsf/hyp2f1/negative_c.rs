//! Recurrence and connection checks for negative lower parameters.

use core::f64::consts::PI;

use super::estimate::{CONFIRM_BAND, CONTINUED_ROUNDOFF, Retry};
use super::gamma_ratio::{difference_rounding, scaled_gamma_ratio};
use super::inverse::polar_dd;
use super::power::{ScaledC64, pfaff_power};
use super::series::{
    TermMass, gauss_form, hypergeometric_series_generator, series_eval, series_eval_cancellation,
    truncated_series,
};
use super::{
    C64, CERT_FLOOR, Cancelled, Estimate, HYP2F1_EPS, HYP2F1_MAXITER, OUTWARD, Recheck,
    UNIT_ROUNDOFF, c64, centered, continuation, fixed_series, lopez_temme, mod_upper,
    negative_c_dd,
};
use crate::consts::{LN_EPSILON, SQRT_EPSILON};
use crate::ext::{HYP2F1_RECUR_TOL, cispi, ln_dd_series};
use crate::sinpi;
use crate::utils::{integer_distance, pow2};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, two_sum};
use crate::xsf::cephes::hyp2f1::HYP2F1_ETHRESH;
use crate::xsf::cephes::lgam_stirling_corr_fit;

fn seed_series(a: f64, b: f64, c: f64, z: C64) -> Option<C64> {
    let (mut sum, mut term) = (C64::ONE, C64::ONE);
    let radius = z.norm() * OUTWARD;
    for j in 0..HYP2F1_MAXITER {
        let j = j as f64;
        let p = (a + j) / (1.0 + j);
        let q = (b + j) / (c + j);
        let rho = radius * p.max(1.0) * q.max(1.0);
        if rho < 1.0 && term.l1_norm() * rho <= UNIT_ROUNDOFF * sum.l1_norm() * (1.0 - rho) {
            return Some(sum);
        }
        term = term * (p * q) * z;
        if !term.l1_norm().is_normal() {
            return None;
        }
        sum += term;
    }
    None
}

fn steps_for_c_down(a: f64, b: f64, c: f64) -> Option<usize> {
    let shift = (a.max(b) - c).floor() + 1.0;
    if shift >= HYP2F1_MAXITER as f64 {
        return None;
    }
    let n = shift as usize;
    let (_, low) = two_sum(c, (n + 1) as f64);
    let t = c + n as f64;
    // Lower-index arguments have the same dyadic fractional part and no coarser grid than c or
    // c+n+1. Check the outer endpoint exactly, without a lattice cutoff.
    (low == 0.0 && t >= a.max(b)).then_some(n)
}

// DLMF 15.5.18 gives F_(t-1) = ((1-l*z)*F_t + β*z*F_(t+1))/(1-z) for F_t = F(a, b; t; z).
//
// Carry an absolute bound over the vertical segment of width `vertical` from z.
#[cold]
fn c_down(a: f64, b: f64, c: f64, z: C64, vertical: f64) -> Option<(C64, f64)> {
    let n = steps_for_c_down(a, b, c)?;
    let r = (mod_upper(z) + vertical) * OUTWARD;
    let k = (1..=4).find(|&k| r <= 1.0 - pow2(-k))?;
    // At a seed with t >= max(a, b), the absolute series is at most (1-r)^(-min(a,b)), by
    // comparison with the binomial series.
    let e = f64::from(k) * a.min(b).ceil();
    if e > 1023.0 {
        return None;
    }
    let mut u = pow2(e as i32);
    let mut v = u;
    let t0 = c + n as f64;
    let (mut f, mut fp) = (seed_series(a, b, t0, z)?, seed_series(a, b, t0 + 1.0, z)?);
    let w = 1.0 - z;
    let inv = C64::ONE / w;
    // On a vertical segment from the real axis, |1-z| is smallest at its base.
    let inv_bound = OUTWARD / w.re.mul_add(w.re, w.im * w.im).sqrt();
    for k in (1..=n).rev() {
        let t = c + k as f64;
        let d = t - 1.0;
        let l = (2.0 * t - 1.0 - a - b) / d;
        let beta = (t - a) * (t - b) / (t * d);
        let p = 1.0 - l * z;
        let next = (p * f + (beta * z) * fp) * inv;
        // t and d are exact, and nonzero beta factors stay normal under the shift cap. The
        // coefficient 1-l*z needs an additive allowance for cancellation.
        let l_error = 16.0 * UNIT_ROUNDOFF * ((2.0 * t).abs() + 1.0 + a + b) / d.abs();
        let p_error = l_error * r + 8.0 * UNIT_ROUNDOFF * (1.0 + l.abs() * r);
        let pa =
            ((mod_upper(p) + p_error + l.abs() * vertical) * inv_bound * OUTWARD).max(CERT_FLOOR);
        let qa = (beta.abs() * OUTWARD * r * inv_bound * OUTWARD).max(CERT_FLOOR);
        let new_u = ((pa * u + qa * v) * OUTWARD).max(CERT_FLOOR);
        (f, fp, u, v) = (next, f, new_u, u);
        if !f.l1_norm().is_normal() || !u.is_normal() {
            return None;
        }
    }
    Some((f, u))
}

// The true component is at most `bound` in magnitude. If the candidates are separated by more than
// twice the resulting error radius, the triangle inequality proves that the replacement is closer.
fn closer_component(candidate: f64, legacy: f64, bound: f64) -> Option<f64> {
    if candidate == legacy {
        Some(legacy)
    } else {
        (candidate.is_finite()
            && (candidate - legacy).abs().next_down() > 2.0 * (candidate.abs() + bound).next_up())
        .then_some(candidate)
    }
}

#[cold]
fn certified_c_down(a: f64, b: f64, c: f64, z: C64, current: C64) -> Option<C64> {
    if !current.is_finite() {
        return None;
    }
    let tiny = z.im.abs();
    let scaled = tiny != 0.0 && tiny < f64::MIN_POSITIVE.sqrt() * SQRT_EPSILON;
    let (re, imag, im_bound) = if scaled {
        let real_z = c64(z.re, 0.0);
        // Enlarge the segment to keep the coefficient bounds in normal range.
        let vertical = tiny.max(CERT_FLOOR);
        // By DLMF 15.5.1, F' = (ab/c)F(a+1, b+1; c+1; z). Use the same enclosure on the shifted
        // function over the segment.
        let [(ap, da), (bp, db), (cp, dc)] = [a, b, c].map(|v| two_sum(v, 1.0));
        if da != 0.0 || db != 0.0 || dc != 0.0 {
            return None;
        }
        let (f, u) = c_down(a, b, c, real_z, vertical)?;
        let re = closer_component(f.re, current.re, u)?;
        let (shifted, shifted_u) = c_down(ap, bp, cp, real_z, vertical)?;
        let scale = (a * b).max(CERT_FLOOR) / c.abs() * OUTWARD;
        let im_bound = ((scale * shifted_u * OUTWARD) * tiny).next_up();
        (re, ((a * b) / c) * shifted.re * z.im, im_bound)
    } else {
        let (f, u) = c_down(a, b, c, z, 0.0)?;
        (closer_component(f.re, current.re, u)?, f.im, if tiny == 0.0 { 0.0 } else { u })
    };
    Some(c64(re, closer_component(imag, current.im, im_bound)?))
}

// Both denominators in the connection are positive. Negative upper parameters warrant a bound on
// all ratios after the stop. Otherwise estimate the tail from the last two terms.
fn connection_gauss([a, b, c]: [f64; 3], z: C64, bounded: bool) -> (Cancelled, f64) {
    let stop = series_eval_cancellation(hypergeometric_series_generator([a, b, c], z), HYP2F1_EPS);
    if !bounded {
        return stop.estimated_tail();
    }
    stop.bounded_tail(|k| {
        let (p, q) = ((a + k).abs() / (k + 1.0), (b + k).abs() / (c + k));
        let ratio = if a > 0.0 && c > a + b {
            // For f2 with c > a + b, the product's positive excess over 1 decreases. This needs b >
            // 0 too, as for f2 = F(1-a,1-b;2-c;z) with the caller's a, b < 0.
            (p * q).max(1.0)
        } else {
            // For w3 or if rounding closes the f2 gap, bound each factor separately.
            p.max(1.0) * q.max(1.0)
        };
        z.norm() * OUTWARD * ratio
    })
}

// DLMF 15.10.17 solved for w1 = F(a,b;c;z), with w2 = z^(1-c) (1-z)^(c-a-b) F(1-a,1-b;2-c;z)
// (DLMF 15.10.12, 15.8.1), w3 = F(a,b;a+b+1-c;1-z), and Γ(c-1) by reflection (DLMF 5.5.3),
// and an estimated bound of its absolute error. For a, b > 0 > c, the gamma ratios are positive
// except for the sine.
// For a, b < 0, also include the signs of Gamma(a + 1) and Gamma(b + 1).
fn negative_c_connection([a, b, c]: [f64; 3], z: C64) -> Option<Estimate> {
    let w = 1.0 - z;
    let bounded = a < 0.0;
    let d = if bounded {
        f64::from(Dd::new(a) + b - c + 1.0)
    } else {
        a + b + 1.0 - c
    };
    let (w3, w3_tail) = if bounded && w.norm_sqr() >= 1.0 {
        // Unlike in xsf, use the convergent Lopez-Temme series and bound its beta moments.
        let r = (w / (w - 2.0)).norm() * OUTWARD;
        if r >= 1.0 {
            return None;
        }
        let bound = |k: f64| r * ((a + k).abs() / (k + 1.0)).max(1.0) * (1.0 - 2.0 * b / (d + k));
        let (mut s, tail) = series_eval_cancellation(
            lopez_temme::lopez_temme_series_generator(a, b, d, w),
            HYP2F1_EPS,
        )
        .bounded_tail(bound);
        s.value *= (1.0 - w * 0.5).powf(-a);
        s.cancellation += 2.0 * (1.0 - a);
        (s, tail)
    } else {
        connection_gauss([a, b, d], w, bounded)
    };
    if !(w3.value.is_finite() && w3_tail.is_finite()) {
        return None;
    }
    let (f2, f2_tail) = connection_gauss([1.0 - a, 1.0 - b, 2.0 - c], z, bounded);
    // The gamma ratios can over- or underflow where the terms do not, so keep their logs.
    let one_c = -Dd::new(c) + 1.0;
    let (a1, b1) = (one_c + a, one_c + b);
    let g1 = scaled_gamma_ratio([a1, b1], [a1 + b, one_c])?;
    // (with Γ(a) = Γ(a + 1) / a, as `ln_gamma` fails at a subnormal a)
    let (a_1, b_1) = (Dd::new(a) + 1.0, Dd::new(b) + 1.0);
    let g2 = scaled_gamma_ratio([a1, b1], [a_1, b_1, one_c, one_c + 1.0])?;
    let sin = sinpi(c);
    let ln_g2 = g2.l.hi + a.abs().ln() + b.abs().ln() + (PI / sin.abs()).ln();
    let g = g1.l.exp().hi;
    let t1 = if g.is_normal() {
        g * w3.value
    } else {
        (w3.value.ln() + g1.l.hi).exp()
    };
    let (ln_z, ln_w) = ((1.0 - c) * z.ln(), (c - a - b) * w.ln());
    let t2 = (ln_z + ln_w + ln_g2).exp() * (sin.signum() * g2.m) * f2.value;
    // (with the tail of each series, and the rounding of the exponent of t2)
    let exponent_cancellation = ln_z.norm() + ln_w.norm() + ln_g2.abs();
    let t1_error = f64::EPSILON * w3.cancellation + w3_tail + g1.err;
    let t2_error = f64::EPSILON * (f2.cancellation + exponent_cancellation) + f2_tail + g2.err;
    Some(Estimate {
        value: t1 + t2,
        error: t1.norm() * t1_error + t2.norm() * t2_error,
    })
}

/// ln Γ(x) for x >= 1/2 by Stirling's formula (DLMF 5.11.1), with only its correction in f64
//
// (The correction of `ln_gamma_stirling` in `ext` cancels for x < 13.)
fn ln_gamma(x: Dd) -> Dd {
    (x - 0.5) * ln_dd_series::<3>(x) - x + Dd::LN_SQRT_TAU + lgam_stirling_corr_fit(x.hi)
}

/// 1/Γ(p + 1) as a logarithm and a factor, by reflection for p < -1/2 (DLMF 5.5.3)
fn reciprocal_gamma(p: f64) -> (Dd, f64) {
    if p < -0.5 {
        (ln_gamma(Dd::new(-p)), -sinpi(p) / PI)
    } else {
        (-ln_gamma(Dd::new(p) + 1.0), 1.0)
    }
}

/// w2 in `negative_c_connection` with its coefficient, over F(1 - a, 1 - b; 2 - c; z)
fn second_solution([a, b, c]: [f64; 3], z: C64) -> ScaledC64 {
    let (n, d) = (-Dd::new(c) + 1.0, Dd::new(c) - a - b);
    let ((l_a, s_a), (l_b, s_b)) = (reciprocal_gamma(a), reciprocal_gamma(b));
    let ln_gammas = ln_gamma(n + a) + ln_gamma(n + b) - 2.0 * ln_gamma(n) + l_a + l_b;
    let (ln_z, turns_z) = polar_dd(z.re.into(), z.im);
    // Take the half turn between 1 - z and z - 1 apart, as the argument of either can be tiny.
    let w = Dd::ONE - z.re;
    let (half_turn, (ln_w, turns_w)) = if z.re > 1.0 {
        (z.im.signum(), polar_dd(-w, z.im))
    } else {
        (0.0, polar_dd(w, -z.im))
    };
    let size = ScaledC64::exp(ln_gammas + n * ln_z + d * ln_w);
    let phase = cispi((n * turns_z + d * turns_w).mul_pwr2(0.5) - d * half_turn);
    size * phase * (PI / sinpi(c) * s_a * s_b / n.hi) * a * b
}

/// About an upper bound of ln |w2 / (a b z / c)| for the w2 of `second_solution`
//
// With n = 1 - c, Γ(n+p) / (Γ(n) |Γ(p+1)|) is at most about (n+p)^(n+p) / (n^n |p|^p) by Stirling's
// formula (DLMF 5.11.3), for p < 0 after a reflection, and then also proportional to the distance
// of p to a pole.
fn ln_second_bound([a, b, c]: [f64; 3], z: C64) -> f64 {
    let n = 1.0 - c;
    let ln_gammas = |p: f64| {
        let distance = if p < -1.0 { integer_distance(p) } else { 0.5 };
        p * ((n + p).ln() - p.abs().ln()) + n * (p / n).ln_1p() + (2.0 * distance).ln()
    };
    let ln_powers = (c - a - b) * (1.0 - z).norm().ln() - c * z.norm().ln();
    ln_powers + ln_gammas(a) + ln_gammas(b) - integer_distance(c).ln()
}

/// F(a, b; c; z) for large -c as in `negative_c_connection`, if both series are asymptotic, with
/// terms that only fall or may also `grow`, and little cancels
//
// The truncated series at z is also that of w3, as for its integral over t < 0 (DLMF 15.6.1), with
// a negligible tail for c < min(a, b). Leave c >= ln(eps) to the other forms, which lose up to
// about exp(-c), but can use double-double.
#[inline]
pub(super) fn large_c(params @ [a, b, c]: [f64; 3], z: C64, grow: bool) -> Option<Estimate> {
    (c < a.min(b).min(LN_EPSILON) && z != C64::ONE).then_some(())?;
    let bound = ln_second_bound(params, z);
    // Next to the negative real axis, the tail can exceed Im F, and w2 can lose a subnormal Im z.
    let accurate = z.re >= -z.im.abs() && !z.im.is_subnormal();
    (accurate || bound < LN_EPSILON).then_some(())?;
    // (half the digits of the second series suffice if w2 is about negligible)
    let tol = if bound < LN_EPSILON {
        SQRT_EPSILON
    } else {
        UNIT_ROUNDOFF
    };
    let second = truncated_series([1.0 - a, 1.0 - b, 2.0 - c], z, tol, grow)?;
    let first = truncated_series(params, z, UNIT_ROUNDOFF, grow)?;
    let w2 = if bound + second.value.norm().ln() < LN_EPSILON {
        C64::ZERO
    } else {
        accurate.then_some(())?;
        (second_solution(params, z) * second.value).to_c64()
    };
    let value = first.value + w2;
    let size = value.norm();
    let cancellation = if size.is_finite() {
        first.cancellation * (first.value.norm() / size) + second.cancellation * (w2.norm() / size)
    } else {
        // (w2 dominates beyond f64)
        second.cancellation
    };
    let tolerance = if grow {
        CONFIRM_BAND * HYP2F1_ETHRESH
    } else {
        CONTINUED_ROUNDOFF
    };
    (HYP2F1_EPS * cancellation <= tolerance).then_some(Estimate {
        value,
        // (finite, so that an infinite value replaces a finite one)
        error: tolerance * size.clamp(0.0, f64::MAX),
    })
}

/// `large_c` with its series in fixed point, for terms that cancel beyond f64
#[cold]
pub(super) fn large_c_fixed(params @ [a, b, c]: [f64; 3], z: C64) -> Option<Estimate> {
    (c < a.min(b).min(LN_EPSILON) && z != C64::ONE && !z.im.is_subnormal()).then_some(())?;
    let [p, q, r] = params.map(Dd::new);
    let second = fixed_series::truncated([1.0 - p, 1.0 - q, 2.0 - r], z, f64::NEG_INFINITY)?;
    let w2 = second_solution(params, z) * second;
    // (next to a large w2, the least term of the first series need not resolve its sum)
    let log2_w2 = w2.mantissa.norm().log2() + w2.exponent;
    let first = fixed_series::truncated([p, q, r], z, log2_w2)?;
    let w2 = w2.to_c64();
    let value = first + w2;
    // (finite, so that an infinite value replaces a finite one)
    let [size, size_1, size_2] = [value, first, w2].map(|w| w.norm().clamp(0.0, f64::MAX));
    let error = CONFIRM_BAND * HYP2F1_ETHRESH * size;
    let resolved = HYP2F1_EPS * (size_1 + size_2) <= error;
    resolved.then_some(Estimate { value, error })
}

// Unlike in xsf, retry with the negative-c connection when its series have positive denominators.
#[inline]
pub(super) fn connection_estimate([a, b, c]: [f64; 3], z: C64, r: f64) -> Option<Estimate> {
    if !(c < 0.0 && a < 0.0 && b < 0.0 && c < a + b && r < 1.0) {
        return None;
    }
    negative_c_connection([a, b, c], z).filter(Estimate::resolved)
}

#[inline]
pub(super) fn retry_connection(params: [f64; 3], z: C64, r: f64, value: C64) -> C64 {
    connection_estimate(params, z, r).map_or(value, |check| check.keep_if_close(value))
}

// The Pfaff series (DLMF 15.8.1) minus its b = 0 terms, so the small correction to 1 survives.
#[cold]
pub(super) fn bounded_pfaff([a, b, c]: [f64; 3], z: C64) -> Option<C64> {
    let (a, b) = (a.min(b), a.max(b));
    let n = (-c).ceil();
    let end = ((n - 1.0) as u64).min(HYP2F1_MAXITER);
    let w = z / (z - 1.0);
    let r = w.norm();
    // The terms must not grow before the first tail check.
    if !(r < 1.0 && (-a - 1.0) * r <= 2.0) {
        return None;
    }
    let d = c + n;
    // Keeps |1 - b/(c+j)| <= 1 for j <= n-2.
    if !(d > 0.0 && -b <= 2.0 * (2.0 - d)) {
        return None;
    }
    // ε/8 per tail bound, at the scale of the first correction.
    let tol = (f64::EPSILON / 8.0) * (a * b / c).abs() * r;
    if !tol.is_normal() {
        return None;
    }
    let (mut term, mut delta, mut sum) = (C64::ONE, 0.0, C64::ZERO);
    let mut next_late_check = 1.0;
    for k in 0..end {
        let k = k as f64;
        sum += term * delta;
        let ratio = (a + k) / (k + 1.0);
        term = term * ratio * w;
        delta += (1.0 + delta) * (-b / (c + k));
        // |delta| <= 2 for k+1 < n.
        let mag = term.l1_norm();
        if k >= next_late_check && 2.0 * mag <= tol {
            // |a+k|/(k+1) never exceeds max(1, |ratio|) again, so q bounds the rest.
            let q = ratio.abs().max(1.0) * r;
            let gap = 1.0 - q;
            if 2.0 * mag > tol * gap || q >= 1.0 {
                continue;
            }
            // Bound the terms past the sign change of c + k, with m = ceil(-b).
            let crossing = n - k - 1.0;
            // For q <= 1/2, growth <= 1 + 2^60, so 64 steps suffice.
            let late_is_small = (q <= 0.5 && crossing >= 64.0) || {
                let m = (-b).ceil();
                let growth = 1.0 + m * m / (d * (1.0 - d) * gap.powf(m));
                let late = mag * (q.powf(crossing) * growth);
                late <= tol * gap
            };
            if late_is_small {
                return Some(C64::ONE + pfaff_power(a, z) * sum);
            }
            // Doubling keeps a failing path at O(log n) checks.
            next_late_check = 2.0 * k;
        }
    }
    None
}

/// The first accurate one of the Gauss series and its Euler and Pfaff transforms (DLMF 15.8.1), or
/// else the one that loses the fewest digits
pub(super) fn best_form([a, b, c]: [f64; 3], z: C64) -> Option<(Estimate, Retry)> {
    let (ra, rb) = (difference_rounding(c, a), difference_rounding(c, b));
    let w = z / (z - 1.0);
    let gauss = (Retry::Gauss, a, b, z, 0.0, 0.0);
    let euler = (Retry::Euler, c - a, c - b, z, a + b - c, ra.max(rb));
    let pfaff_a = (Retry::PfaffA, a, c - b, w, a, rb);
    let pfaff_b = (Retry::PfaffB, b, c - a, w, b, ra);
    // Try the faster converging argument first.
    let forms = if w.norm_sqr() < z.norm_sqr() {
        [pfaff_a, pfaff_b, gauss, euler]
    } else {
        [gauss, euler, pfaff_a, pfaff_b]
    };
    // The first form within `CONTINUED_ROUNDOFF`, else the least lossy one
    let mut best: Option<(Estimate, Retry)> = None;
    for (kind, p, q, x, e, rounding) in forms {
        let Some(form) = gauss_form([p, q, c], z, x, e, rounding) else {
            continue;
        };
        let relative = form.relative_error();
        if best.is_none_or(|(least, _)| relative < least.relative_error()) {
            best = Some((form, kind));
        }
        if relative <= CONTINUED_ROUNDOFF {
            break;
        }
    }
    best
}

/// Check a `lossy` value for c < 0 and |z| < 1 with the Gauss series and its Euler and Pfaff
/// transforms (DLMF 15.8.1)
pub(super) fn check_forms(
    params @ [a, b, c]: [f64; 3],
    z: C64,
    (value, lossy): (C64, bool),
    unusable_direct: bool,
    recheck: &mut Recheck,
) -> C64 {
    if !(lossy && c < 0.0 && z.norm_sqr() < 1.0) {
        return value;
    }
    let best = best_form(params, z);
    // Unlike in xsf, retry in DD if even the best form misses the recurrence tolerance.
    if a > 0.0
        && b > 0.0
        && best.is_none_or(|(form, _)| form.relative_error() > HYP2F1_RECUR_TOL)
        && let Some(f) = retry_lowering(params, z)
    {
        return f;
    }
    // Unlike in xsf, try centered beta moments if no form resolves the direct sum.
    let result = match best {
        Some((form, kind)) => {
            recheck.lost &= !form.accurate();
            let kept = form.with_close_value(value);
            // Unlike in xsf, retry this form in double-double if the error is still large.
            recheck.retry = kept.exceeds(1.0).then_some(kind);
            recheck.error = kept.relative_error();
            return kept.value;
        },
        None if unusable_direct => centered::retry_centered(params, z, value, &mut recheck.lost),
        // Unlike in xsf, check unresolved Maclaurin sums from the positive real axis.
        None if z.re > 0.0 => continuation::from_real(params, z, value).unwrap_or(value),
        None => value,
    };
    recheck.lost &= result == value || !result.is_finite();
    result
}

/// Retry only if the dispatcher has not already tried lowering.
fn retry_lowering([a, b, c]: [f64; 3], z: C64) -> Option<C64> {
    let (lo, hi, r) = (a.min(b), a.max(b), z.norm());
    if r < 1.0 && !negative_c_dd::needed(lo, hi, c, z, r) {
        negative_c_dd::evaluate(lo, hi, c, z, r)
    } else {
        None
    }
}

pub(super) fn euler_series(
    params @ [a, b, c]: [f64; 3],
    z: C64,
    prefactor: C64,
    recheck: &mut Recheck,
) -> C64 {
    let mut stats = TermMass::default();
    let sum = series_eval(stats.measure(hypergeometric_series_generator([c - a, c - b, c], z)));
    // Unlike in xsf, also lower c in DD when the Euler sum cancels.
    if !(f64::EPSILON * stats.mass <= CONTINUED_ROUNDOFF * sum.l1_norm())
        && let Some(f) = retry_lowering(params, z)
    {
        return f;
    }
    let value = prefactor * sum;
    let error = 8.0 * UNIT_ROUNDOFF * stats.count * stats.mass;
    // Unlike in xsf, retry a lossy Euler sum in double-double.
    recheck.retry = (error > HYP2F1_ETHRESH * sum.l1_norm()).then_some(Retry::Euler);
    if error <= HYP2F1_RECUR_TOL * sum.l1_norm() {
        return value;
    }
    // Unlike in xsf, try Taylor continuation when cancellation alone exceeds the tolerance.
    if !(f64::EPSILON * stats.mass <= HYP2F1_RECUR_TOL * sum.l1_norm())
        && let Some(check) = continuation::check([a, b, c], z, value.into())
    {
        return check.value;
    }
    // Unlike in xsf, check components by recurrence and connection when DD lowering is unavailable.
    let value = certified_c_down(a, b, c, z, value).unwrap_or(value);
    negative_c_connection([a, b, c], z)
        .filter(|alt| alt.error < alt.value.norm())
        .map_or(value, |alt| alt.keep_close_components(value))
}
