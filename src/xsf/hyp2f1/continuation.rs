//! Rust-only analytic continuation of the Gauss hypergeometric function by Taylor series.

use core::cell::Cell;
use core::iter;
use core::ops::AddAssign;
use num_complex::Complex64;

use super::estimate::{CONFIRM_BAND, CONTINUED_ROUNDOFF};
use super::near_one::{hyp2f1_transform1_limit_dd, offset_connection};
use super::power::{pfaff_power, pow_1mz};
use super::series::{TermMass, hypergeometric_series_generator, large_c_pfaff};
use super::{C64, Estimate, HYP2F1_MAXITER, SERIES_ROUNDOFF, c64};
use crate::consts::{LN_EPSILON, SQRT_EPSILON};
use crate::ext::{hyp2f1_recur, ln_dd, mul_gamma_ratio};
use crate::xsf::c64::DIV_SCALE_BELOW;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64, ldexp_f64, two_sum};
use crate::xsf::cephes::hyp2f1::{HYP2F1_ETHRESH, max_term_index};
use crate::xsf::complex::Num;
use crate::xsf::tools::{self, series_eval_fixed_length};

// A step is at most this fraction of the distance to the nearest singular point, 0 or 1, for
// Taylor terms that decay asymptotically as 4^-k.
pub(super) const TAYLOR_STEP_RATIO: f64 = 0.25;
// A step h also has |κ h| at most this, for the local exponents κ of the equation, as
// the Taylor terms of a solution near exp(κ h) cancel by up to exp(|κ h| - Re(κ h)).
// (measured for large a, b and c near a + b: 4 sums up to 45% more terms, 16 cancels too much)
const TAYLOR_STEP_PHASE: f64 = 8.0;
// Target of the estimated cancellation exponent |g h| - Re(g h) per arc step, g = F'/F, and limit
// of |κ h| per chord step
const TAYLOR_STEP_CANCEL: f64 = 2.0;
// The Taylor terms of a continuation, as many as of 20 series: about that many were measured for
// a, b <= 400, c near a + b and |1 - z| near 1, as the steps shrink with the distance to 0
pub(super) const TAYLOR_MAX_TERMS: u64 = 20 * HYP2F1_MAXITER;

/// Share of `HYP2F1_ETHRESH` by which a half-step continuation may differ in `confirms`, leaving
/// the rest for its own error
const CONFIRM_SHARE: f64 = 0.5;
// Unit perturbations of F and F' give the columns of the transfer matrix.
const BASIS: [[C64; 2]; 2] = [[C64::ONE, C64::ZERO], [C64::ZERO, C64::ONE]];
// Triple the shared term budget: the ordinary one for F and each error-transfer column.
const INVERSE_TAYLOR_MAX_TERMS: u64 = (1 + BASIS.len() as u64) * TAYLOR_MAX_TERMS;

/// F(p + h) and F'(p + h) from F(p) and F'(p), for each solution in `x`, by the Taylor series
/// at p of the hypergeometric equation (DLMF 15.10.1), and the sums of the absolute values of
/// the terms of the first, if they converge within `terms`, which it reduces by the number of
/// terms
//
// With e_k = F^(k)(p) h^k / k!, the equation gives p (1 - p) (k + 2) (k + 1) e_(k+2) =
// (k + a) (k + b) h^2 e_k - ((1 - 2p) k + c - (a + b + 1) p) (k + 1) h e_(k+1).
#[inline(never)]
pub(super) fn taylor_step<T: Num + AddAssign, const N: usize>(
    [a, b, c]: [f64; 3],
    p: T,
    h: T,
    x: [[T; 2]; N],
    mut terms: u64,
) -> Option<([[T; 2]; N], [f64; 2], u64)> {
    let l1 = |z: T| z.real().abs() + z.imag().abs();
    let one_minus_p = -p + 1.0;
    let g = h / (p * one_minus_p);
    let upper_sum = a + b + 1.0;
    // c - (a + b + 1) p, without rounding a + b near p = 1 or cancelling near p = 0
    let t = if p.abs() < one_minus_p.abs() {
        -(p * upper_sum) + c
    } else {
        let (a_plus_b, low) = two_sum(a, b);
        one_minus_p * upper_sum + (c - a_plus_b - low - 1.0)
    };
    let (u, v, s) = (g * h, g * (-(p * 2.0) + 1.0), g * t);
    // For each solution, [e_k, e_(k+1)], the sums of the terms of F and h F', their absolute
    // values, and whether they have yet to converge
    let mut solutions = x.map(|[f, fp]| {
        let (e0, e1) = (f, fp * h);
        ([e0, e1], [e0 + e1, e1], [l1(e0) + l1(e1), l1(e1)], true)
    });
    let mut k = 0.0;
    while solutions.iter().any(|solution| solution.3) {
        let (ab, vs, w) = ((k + a) * (k + b), v * k + s, (k + 2.0) * (k + 1.0));
        for ([e0, e1], [sum, derivative], [abs_sum, abs_derivative], pending) in
            solutions.iter_mut().filter(|solution| solution.3)
        {
            terms = terms.checked_sub(1)?;
            let e2 = (u * *e0 * ab - vs * *e1 * (k + 1.0)) / w;
            *sum += e2;
            *derivative += e2 * (k + 2.0);
            let magnitude = l1(e2);
            *abs_sum += magnitude;
            *abs_derivative += magnitude * (k + 2.0);
            // (also for the derivative, whose terms have an extra factor k + 2)
            let tail = (k + 2.0) * (l1(*e1) + magnitude);
            // (stop at a non-finite sum, which no later term repairs)
            if !(sum.is_finite() && derivative.is_finite()) {
                return None;
            }
            *pending = !(tail <= f64::EPSILON * abs_sum.min(*abs_derivative));
            (*e0, *e1) = (*e1, e2);
        }
        k += 1.0;
    }
    let [abs_sum, abs_derivative] = solutions[0].2;
    let next = solutions.map(|(_, [sum, derivative], _, _)| [sum, derivative / h]);
    Some((next, [abs_sum, abs_derivative / h.abs()], terms))
}

fn real_taylor_step<const N: usize>(
    params: [f64; 3],
    p: C64,
    h: C64,
    initial: [[C64; 2]; N],
    terms: u64,
) -> Option<([[C64; 2]; N], [f64; 2], u64)> {
    let real = initial.map(|v| v.map(|v| v.re));
    taylor_step(params, p.re, h.re, real, terms)
        .filter(|(next, abs, _)| {
            next.iter().flatten().all(|v| v.is_normal()) && abs.iter().all(|v| v.is_finite())
        })
        .map(|(next, abs, remaining)| (next.map(|v| v.map(C64::from)), abs, remaining))
}

/// A Taylor step from center to center + increment, kept for the backward error pass.
struct TaylorStep {
    center: C64,
    increment: C64,
    /// Absolute term sums of F and of h F' / |h|, used to estimate the step's rounding errors.
    abs_sums: [f64; 2],
    /// The scale of [F, F'] at the step's start.
    input_scale: i32,
    /// How unit perturbations of [F, F'] at the start reach the end, or None if deferred.
    columns: Option<[[C64; 2]; 2]>,
}

impl TaylorStep {
    fn transfer_columns(
        &self,
        params: [f64; 3],
        end: f64,
        terms: &mut u64,
    ) -> Option<[[C64; 2]; 2]> {
        if let Some(columns) = self.columns {
            return Some(columns);
        }
        // A normal real solve matches the complex fallback in values and term count.
        let (columns, _, remaining) = if self.center.re < end {
            real_taylor_step(params, self.center, self.increment, BASIS, *terms)
        } else {
            taylor_step(params, self.center, self.increment, BASIS, *terms)
        }?;
        *terms = remaining;
        Some(columns)
    }
}

// Sum past the largest Maclaurin term. Return the sum and its error in units of epsilon.
pub(super) fn maclaurin([a, b, c]: [f64; 3], start: C64) -> Option<(C64, f64)> {
    // The peak depends on the seed radius because term magnitudes use |x|^k.
    let head = (max_term_index(a, b, c, start.re.abs()) + 1.0).max(2.0);
    if !(head <= HYP2F1_MAXITER as f64) {
        return None;
    }
    let mut stats = TermMass::default();
    let mut terms = stats.measure(hypergeometric_series_generator([a, b, c], start));
    let head = series_eval_fixed_length(&mut terms, C64::ZERO, head as u64);
    let sum = tools::series_eval(terms, head, f64::EPSILON, HYP2F1_MAXITER);
    // Allow for recurrence roundoff and truncation in the seed estimate.
    Some((sum, stats.count * stats.mass))
}

// Map the target into the disk about one, retaining the power needed to undo Pfaff.
fn pfaff_transform(params @ [a, b, c]: [f64; 3], z: C64) -> Option<(Option<C64>, [f64; 3], C64)> {
    if !((1.0 - z).norm() > 1.0) {
        return Some((None, params, z));
    }
    // Keep at least one upper parameter positive after the transform.
    let (a, b) = if a < 0.0 && 0.0 < b && c <= b {
        (b, a)
    } else {
        (a, b)
    };
    let w = z / (z - 1.0);
    // For Re z >= 1, Im w = -Im z / |z - 1|^2 keeps its sign if it underflows, so that w
    // stays on the opposite lip of the cut, which the transform maps onto itself.
    // There, the prefactor has an unwrapped phase of at least |a| π/2, so take the slower
    // power that rounds less.
    let (power, im) = if z.re < 1.0 {
        (pfaff_power(a, z), w.im)
    } else {
        (pow_1mz(z, -a), -z.im / (z - 1.0).norm_sqr())
    };
    // The error estimate assumes normal rounding of the prefactor.
    power
        .norm()
        .is_normal()
        .then_some((Some(power), [a, c - b, c], c64(w.re, im)))
}

// Seed at min(1/2, 1 − r), capping the first term ratio for a b < 0.
// Halve the radius until both F and F′ are finite.
fn maclaurin_seed(
    params @ [a, b, c]: [f64; 3],
    end: f64,
    ab: f64,
) -> Option<(C64, [C64; 2], [f64; 2], bool)> {
    let mut x0 = end.min(if ab < 0.0 {
        (TAYLOR_STEP_RATIO * c / -ab).min(0.5)
    } else {
        0.5
    });
    // F' = (a b / c) F(a + 1, b + 1; c + 1) (DLMF 15.5.1)
    let ab_c = Some(ab / c).filter(|ab_c| ab_c.is_finite())?;
    let mut recovered = false;
    loop {
        let start = c64(x0, 0.0);
        let (f, f_error) = maclaurin(params, start)?;
        let (g, g_error) = maclaurin([a + 1.0, b + 1.0, c + 1.0], start)?;
        let x = [f, g * ab_c];
        if x[0].is_finite() && x[1].is_finite() {
            return Some((start, x, [f_error, g_error * ab_c.abs()], recovered));
        }
        (x0, recovered) = (x0 / 2.0, true);
        if x0 == 0.0 {
            return None;
        }
    }
}

/// The large-c series as a seed like that of `maclaurin_seed`, at 1 - v/c for the least v of the
/// form 2^k max(c r, -ln(ε)) where it resolves F and F'
fn large_c_seed(params @ [a, b, c]: [f64; 3], r: f64) -> Option<(C64, [C64; 2], [f64; 2], bool)> {
    let seed = |v: f64| {
        let start = c64(1.0 - v / c, 0.0);
        // F' = (a b / c) F(a + 1, b + 1; c + 1) (DLMF 15.5.1)
        let g = large_c_pfaff(params, 1.0, start)?;
        let x = [large_c_pfaff(params, 0.0, start)?, g * (a * b / c)];
        // (the terms fall from the first on, so allow for the roundoff of two)
        let errors = x.map(|v| 2.0 * SERIES_ROUNDOFF * v.norm());
        let normal = errors.iter().all(|e| e.is_normal());
        normal.then_some((start, x, errors, false))
    };
    // (a start below 3/4 is hardly better than the Maclaurin seed at 1/2)
    iter::successors(Some((c * r).max(-LN_EPSILON)), |v| Some(2.0 * v))
        .take_while(|v| *v < 0.25 * c)
        .find_map(seed)
}

/// The point at the angle `turned` on the arc around 1 from 1 - r to z, or z from its `angle` on
fn arc_point(z: C64, r: f64, angle: f64, turned: f64) -> C64 {
    if turned < angle.abs() {
        1.0 - r * C64::cis(turned.copysign(angle))
    } else {
        z
    }
}

/// F(z) by Taylor steps from `large_c_seed`, first along the real axis and then around 1
//
// For large c and p = min(a, b) and d = c - max(a, b) of order 1, v = c (1 - z) turns DLMF 15.10.1
// near z = 1 into Kummer's equation, with F ~ c^p U(p, 1 + p - d, v), like v^(-p) for large v (DLMF
// 13.7.3), while the other solutions grow like exp(v) v^(d - 1). So their share falls on the way to
// a smaller Re v. Near a zero of F or a turning point it can still grow, relative to F.
fn from_large_c(params: [f64; 3], z: C64, terms: u64, step_scale: f64) -> Option<Estimate> {
    let [a, b, _] = params;
    let w = 1.0 - z;
    let (r, angle) = (w.norm(), w.im.atan2(w.re));
    let start = large_c_seed(params, r)?;
    let end = 1.0 - r;
    let continued = |step_scale: f64| {
        let mut turned = 0.0;
        let path = |p: C64, _| {
            // F first follows the smaller local exponent κ. Limit |κ h| by the geometric mean of
            // both, whose product is -a b / (p (1 - p)).
            let mean = ((a * b).abs() / (p * (1.0 - p)).norm()).sqrt();
            let h = step_length(params, p, p.norm().min((1.0 - p).norm()));
            let h = step_scale * h.min(TAYLOR_STEP_CANCEL / mean);
            if p.re < end {
                return c64((p.re + h).min(end), 0.0);
            }
            turned += h / r;
            arc_point(z, r, angle, turned)
        };
        // (shorter steps need more terms)
        let terms = (terms as f64 / step_scale) as u64;
        taylor_path(params, z, None, start, f64::NEG_INFINITY, 1.0, path, None, terms)
    };
    let (f, _) = continued(step_scale)?;
    // Compare with the smaller part for Re z > 1: next to the cut, Im F can be that of a small
    // solution at 1 - z, which the connection computes separately (DLMF 15.8.4).
    let size = if z.re > 1.0 {
        f.value.min_component_abs()
    } else {
        f.value.norm()
    };
    // Reject a large error estimate, as where the other solutions grew relative to F.
    (f.error <= CONFIRM_BAND * HYP2F1_ETHRESH * size).then_some(())?;
    // Between the tolerance and CONFIRM_BAND, require half steps to agree, as in `confirms`.
    let tol = HYP2F1_ETHRESH * f.value.norm();
    let agrees = |(g, _): (Estimate, bool)| (g.value - f.value).norm() <= CONFIRM_SHARE * tol;
    (f.error <= tol || continued(0.5 * step_scale).is_some_and(agrees)).then_some(Estimate {
        value: f.value,
        error: f.error.min(tol),
    })
}

// Unlike in xsf, use Taylor steps from a large-c or Maclaurin seed. After any Pfaff transform,
// require c > 0, a positive upper parameter unless `negative_uppers`, and r = |1 - z| < 1. Continue
// along the real axis, then around 1, with the steps scaled by `step_scale`. The result flags
// overflow recovery.
fn hyp2f1_continued(
    params: [f64; 3],
    z: C64,
    reference: Option<C64>,
    terms: u64,
    negative_uppers: bool,
    step_scale: f64,
) -> Option<(Estimate, bool)> {
    let (power, params @ [a, b, c], z) = pfaff_transform(params, z)?;
    let w = 1.0 - z;
    let r = w.norm();
    let (end, angle) = (1.0 - r, w.im.atan2(w.re));
    let ab = a * b;
    if !((negative_uppers || a.max(b) > 0.0) && c > 0.0 && r < 1.0 && end < 1.0 && ab.is_normal()) {
        return None;
    }
    // First try the large-c series with half the terms, unless a Pfaff transform has rounded 1 - z.
    if power.is_none()
        && let Some(f) = from_large_c(params, z, terms / 2, step_scale)
    {
        return Some((f, false));
    }
    let start = maclaurin_seed(params, end, ab)?;
    let shortened = Cell::new(false);
    let arc = |cancel_limit: bool| {
        let mut turned = 0.0;
        let shortened = &shortened;
        move |p: C64, x: [C64; 2]| {
            let mut h = step_scale * step_length(params, p, r.min(p.norm()));
            // Re(g h) along the arc can be zero or negative, so also limit the estimated
            // cancellation |g h| - Re(g h) for g = F'/F.
            if cancel_limit {
                let dir = c64(0.0, -angle.signum()) * ((1.0 - p) / r);
                let limited = step_scale * cancel_step(params, p, x, dir);
                if limited < h {
                    h = limited;
                    shortened.set(true);
                }
            }
            turned += h / r;
            arc_point(z, r, angle, turned)
        }
    };
    // Keep Re z >= 1 on the plain step rule used by the cut fallbacks. Retry with it if the limited
    // path shortened a step and fails, e.g. by exhausting the terms.
    let path = |cancel_limit| {
        let path = arc(cancel_limit);
        taylor_path(params, z, power, start, end, step_scale, path, reference, terms)
    };
    if z.re < 1.0 {
        path(true).or_else(|| if shortened.get() { path(false) } else { None })
    } else {
        path(false)
    }
}

/// Retry an inaccurate sum for a >= b and c > 0 by Taylor steps from a Maclaurin seed in the Pfaff
/// plane along a level curve that limits the relative growth of the two solutions.
pub(super) fn along_level(params: [f64; 3], z: C64, old: Estimate) -> Option<Estimate> {
    let Estimate { value, error } = old;
    if error <= HYP2F1_ETHRESH * value.norm() {
        return None;
    }
    // (the smaller upper parameter b becomes c - b)
    let (Some(power), params @ [a, b, c], w) = pfaff_transform(params, z)? else {
        return None;
    };
    // For large b, model the slow solution u of DLMF 15.10.1 by t^(-k) with t = (a + b + 1) w - c
    // and k = a b / (a + b + 1). For a second solution v, (v/u)' is the Wronskian divided by u^2.
    // The Wronskian is proportional to w^(-c) (1 - w)^(c-a-b-1), so where |t| is large compared
    // with c, level(w) approximates log |(v/u)'| up to a constant.
    let (e0, e1) = (2.0 * a * b / (a + b + 1.0) - c, c - a - b - 1.0);
    let saddle = e0 / (e0 + e1);
    (e0.max(e1) < 0.0 && 0.0 < saddle && saddle < 1.0 && !w.is_real()).then_some(())?;
    let level = |p: C64| e0 * p.norm().ln() + e1 * (1.0 - p).norm().ln();
    let slope = |p: C64| e0 / p - e1 / (1.0 - p);
    let target = level(w);
    // On (0, 1), the level falls to a saddle and rises again. Seed where it reaches the target on
    // the right, or at the saddle if the target lies lower.
    let (mut end, mut above) = (saddle, 1.0);
    loop {
        let mid = 0.5 * (end + above);
        if mid == end || mid == above {
            break;
        }
        if level(mid.into()) < target {
            end = mid;
        } else {
            above = mid;
        }
    }
    let side = w.im.signum();
    let path = |p: C64, x| {
        // (the level curves cross the axis vertically)
        let tangent = if p.is_real() {
            c64(0.0, side)
        } else {
            let g = slope(p);
            c64(0.0, side) * g.conj() / g.norm()
        };
        let distance = p.norm().min((1.0 - p).norm());
        let h = step_length(params, p, distance).min(cancel_step(params, p, x, tangent));
        if (w - p).norm() <= h {
            return w;
        }
        // Approach the target level by a Newton step of at most h. Stay right of the seed, where
        // `taylor_path` would step along the axis, and fail the path rather than cross the axis.
        let q = p + h * tangent;
        let newton = (level(q) - target) / slope(q);
        let q = q - newton * (h / newton.norm()).min(1.0);
        let q = c64(q.re.max(end), q.im);
        if q.im * side > 0.0 { q } else { p }
    };
    let start = maclaurin_seed(params, end, a * b)?;
    let terms = INVERSE_TAYLOR_MAX_TERMS;
    let (mut f, _) =
        taylor_path(params, w, Some(power), start, end, 1.0, path, Some(value), terms)?;
    f.accurate().then_some(())?;
    // `keep_if_close` checks twice this error. Keep any result within the target tolerance.
    f.error = f.error.max(0.5 * HYP2F1_ETHRESH * f.value.norm());
    Some(f)
}

/// Retry a cancelled sum within one Taylor step of the real axis, keeping `old` if close. Seed F
/// and F' (DLMF 15.5.1) by the real backward recurrence in c, shifting in double-double to preserve
/// pole distances.
#[cold]
pub(super) fn from_real(params @ [a, b, c]: [f64; 3], z: C64, old: C64) -> Option<C64> {
    let x = z.re;
    let p = c64(x, 0.0);
    // The Taylor step divides by p (1 - p) (DLMF 15.10.1).
    let reachable = || {
        (x * (1.0 - x)).is_finite() && z.im.abs() <= step_length(params, p, x.abs().min(1.0 - x))
    };
    (x < 1.0 && (z.is_real() || reachable())).then_some(())?;
    let (f, err) = hyp2f1_recur(a, b, c, x)?.to_f64();
    f.is_normal().then_some(())?;
    let error = err * f.abs();
    let (value, error) = if z.is_real() {
        (f.into(), error)
    } else {
        let [ap, bp, cp] = params.map(|v| Dd::new(v) + 1.0);
        let (g, eg) = hyp2f1_recur(ap, bp, cp, x)?.to_f64();
        let ab = a * b;
        let scale = ab / c;
        let df = scale * g;
        [ab, scale, g, df]
            .into_iter()
            .all(f64::is_normal)
            .then_some(())?;
        // Three roundings in (ab/c) g.
        let errors = [error, (eg + 3.0 * f64::EPSILON) * df.abs()];
        let seeds = [f.into(), df.into()];
        let ([v, _], [error, _]) = hyp2f1_taylor_c64(params, p.into(), z.into(), seeds, errors)?;
        (v.into(), error)
    };
    let check = Estimate { value, error };
    check.accurate().then(|| check.keep_if_close(old))
}

/// Continue from a real seed in the same half-plane along the segment to z.
#[cold]
fn continue_large_uppers(params @ [a, b, c]: [f64; 3], z: C64, old: C64) -> Option<Estimate> {
    let ab = a * b;
    // Target ab |x| = 1 - c and keep the segment away from zero.
    let start = maclaurin_seed(params, (1.0 - c).copysign(z.re) / ab, ab)?;
    let path = |p: C64, _| {
        // The chord can follow a decaying solution. Limit |kappa h| to 2 for at most exp(4)
        // cancellation in the local exponential model.
        let h = step_length(params, p, p.norm().min((p - 1.0).norm()))
            * (TAYLOR_STEP_CANCEL / TAYLOR_STEP_PHASE);
        let d = z - p;
        let fraction = h / d.norm();
        if fraction < 1.0 { p + fraction * d } else { z }
    };
    let terms = INVERSE_TAYLOR_MAX_TERMS;
    let end = f64::NEG_INFINITY;
    let (f, _) = taylor_path(params, z, None, start, end, 1.0, path, Some(old), terms)?;
    let accurate = f.value.is_finite() && f.error < SQRT_EPSILON * f.value.min_component_abs();
    (accurate && (!old.is_finite() || (f.value - old).norm() > 2.0 * f.error)).then_some(f)
}

/// The step along the unit direction `dir` with estimated cancellation |g h| - Re(g h) of
/// `TAYLOR_STEP_CANCEL` for g = F'/F, at most 2 |κ| in the local exponential model g = κ
fn cancel_step(params: [f64; 3], p: C64, x: [C64; 2], dir: C64) -> f64 {
    let limit = 2.0 * local_exponent(params, p);
    let rate = if x[0].norm() * limit > x[1].norm() {
        let g = x[1] / x[0];
        (g.norm() - (g * dir).re).min(limit)
    } else {
        limit
    };
    TAYLOR_STEP_CANCEL / rate
}

/// An upper bound on the local exponents |κ| at p (DLMF 15.10.1)
fn local_exponent([a, b, c]: [f64; 3], p: C64) -> f64 {
    // The local exponents are the roots of p (1 - p) κ^2 + (c - (a + b + 1) p) κ = a b.
    let (s, t) = ((p * (1.0 - p)).norm(), (c - (a + b + 1.0) * p).norm());
    (t + t.hypot(2.0 * (s * a * b).abs().sqrt())) / (2.0 * s)
}

/// The Taylor step from p, given the distance to the nearest singular point
fn step_length(params: [f64; 3], p: C64, distance: f64) -> f64 {
    (TAYLOR_STEP_RATIO * distance).min(TAYLOR_STEP_PHASE / local_exponent(params, p))
}

/// F(z) times `power` (if any) and its error, by Taylor steps from `start` (point, [F, F'], their
/// errors in units of epsilon, and whether it recovered from overflow), first along the real axis
/// up to `end` with steps scaled by `radial_scale`, then to the points that `path` gives, until it
/// reaches z
fn taylor_path(
    params: [f64; 3],
    z: C64,
    power: Option<C64>,
    (mut p, mut x, errors, mut recovered): (C64, [C64; 2], [f64; 2], bool),
    end: f64,
    radial_scale: f64,
    mut path: impl FnMut(C64, [C64; 2]) -> C64,
    reference: Option<C64>,
    mut terms: u64,
) -> Option<(Estimate, bool)> {
    // A nonfinite reference still lets us defer the complex transfer columns. Keep the real columns
    // eager in that case to preserve the fallback to a complex radial step.
    let nonfinite = reference.is_some_and(|v| !v.is_finite());
    let mut steps = Vec::new();
    let mut scale = 0;
    let radial_columns_pending = |step: &TaylorStep| step.center.re < end && step.columns.is_none();
    while p != z {
        let radial = p.re < end;
        let q = if radial {
            let h = radial_scale * step_length(params, p, p.re.min(1.0 - p.re));
            c64((p.re + h).min(end), 0.0)
        } else {
            path(p, x)
        };
        if q == p {
            return None;
        }
        let h = q - p;
        let real = radial
            // Preserve signed zeros at real targets.
            && !z.is_real()
            // Avoid scaled division since p * (1 - p) >= h / 2 on radial steps.
            && h.re >= 2.0 * DIV_SCALE_BELOW
            && x.iter().all(|v| v.is_real() && v.re.is_normal());
        let deferred = if reference.is_none() || (radial && nonfinite) {
            None
        } else if !radial {
            Some(taylor_step(params, p, h, [x], terms)?)
        } else if real && p.is_real() && x[1].im.is_sign_positive() {
            // Unscaled division and a +0 imaginary derivative preserve +0 imaginary sums.
            real_taylor_step(params, p, h, [x], terms)
        } else {
            None
        };
        let (next, abs_sums, remaining, columns) = if let Some(([next], abs, left)) = deferred {
            (next, abs, left, None)
        } else {
            // Arc overshoots settle pending columns before radial steps resume.
            // Charging eager columns ahead of pending radial columns would reorder the budget.
            if radial && steps.last().is_some_and(radial_columns_pending) {
                return None;
            }
            let initial = [x, BASIS[0], BASIS[1]];
            let ([next, t0, t1], abs, left) = real
                .then(|| real_taylor_step(params, p, h, initial, terms))
                .flatten()
                .or_else(|| taylor_step(params, p, h, initial, terms))?;
            (next, abs, left, Some([t0, t1]))
        };
        terms = remaining;
        steps.push(TaylorStep {
            center: p,
            increment: h,
            abs_sums,
            input_scale: scale,
            columns,
        });
        // A rounded arc point left of end starts another radial step. Settle the budget first.
        if columns.is_none() && !radial && q != z && q.re < end {
            for step in steps.iter_mut().filter(|step| step.columns.is_none()) {
                if radial_columns_pending(step) {
                    return None;
                }
                step.columns = Some(step.transfer_columns(params, end, &mut terms)?);
            }
        }
        // Keep [F, F'] scaled to avoid intermediate overflow.
        let (next, shift) = normalized(next);
        (x, p, scale) = (next, q, scale + shift);
        recovered |= scale > f64::MAX_EXP;
    }
    let value = power.map_or(x[0], |power| power * x[0]).ldexp(scale);
    // A retry of a nonfinite sum can only replace it with a finite value.
    if nonfinite && !value.is_finite() {
        return None;
    }
    let pfaff_error = power.map(|power| (power.norm(), x[1].norm() * z.norm() * f64::EPSILON));
    let absolute_error = |error| {
        let error = pfaff_error.map_or(error, |(norm, argument)| norm * (error + argument));
        ldexp_f64(error, scale)
    };
    let distance = reference.map(|reference| (reference - value).norm());
    // Allow for omitted partial-sum roundoff with a factor of two.
    let error = propagate_error(
        &steps,
        errors,
        scale,
        |step| step.transfer_columns(params, end, &mut terms),
        |error| distance.is_some_and(|distance| distance <= 2.0 * absolute_error(error)),
    )?;
    Some((
        Estimate {
            value,
            error: absolute_error(error),
        },
        recovered,
    ))
}

// Weight local rounding errors by the first row of the remaining transfer product.
fn propagate_error(
    steps: &[TaylorStep],
    seed_errors: [f64; 2],
    scale: i32,
    mut columns: impl FnMut(&TaylorStep) -> Option<[[C64; 2]; 2]>,
    reject: impl Fn(f64) -> bool,
) -> Option<f64> {
    let contribution = |row: [C64; 2], abs: [f64; 2], exponent| {
        let unit = ldexp_f64(f64::EPSILON, exponent);
        (row[0].l1_norm() * abs[0] + row[1].l1_norm() * abs[1]) * unit
    };
    let (mut row, mut row_scale, mut error) = ([C64::ONE, C64::ZERO], 0, 0.0);
    for step in steps.iter().rev() {
        error += contribution(row, step.abs_sums, row_scale + step.input_scale - scale);
        // Later contributions can only increase the error or make it nonfinite.
        if reject(error) {
            return None;
        }
        let columns = columns(step)?;
        let (next, shift) = normalized(columns.map(|t| row[0] * t[0] + row[1] * t[1]));
        (row, row_scale) = (next, row_scale + shift);
    }
    Some(error + contribution(row, seed_errors, row_scale - scale))
}

/// `x` times 2^-shift, with its largest component magnitude in [0.5, 1) if finite and nonzero,
/// and `shift`
pub(super) fn normalized(x: [C64; 2]) -> ([C64; 2], i32) {
    let (_, shift) = frexp_f64(x[0].linf_norm().max(x[1].linf_norm()));
    (x.map(|v| v.ldexp(-shift)), shift)
}

/// `hyp2f1_continued` as `(F, error)`
pub(crate) fn hyp2f1_continued_c64(
    a: f64,
    b: f64,
    c: f64,
    z: Complex64,
) -> Option<(Complex64, f64)> {
    hyp2f1_continued([a, b, c], z.into(), None, TAYLOR_MAX_TERMS, false, 1.0)
        .map(|(f, _)| (f.value.into(), f.error))
}

/// Whether `hyp2f1_continued` with half the step size agrees with `value` to `CONFIRM_SHARE` of
/// `HYP2F1_ETHRESH`
//
// The half steps round at other points but share the seed, so they cannot detect a seed error. The
// error estimate of the second run is not used: it is of the same order as that of the first and
// would reject every value.
pub(super) fn confirms(params: [f64; 3], z: C64, value: C64) -> bool {
    hyp2f1_continued(params, z, None, TAYLOR_MAX_TERMS, false, 0.5).is_some_and(|(f, _)| {
        (f.value - value).norm() <= CONFIRM_SHARE * HYP2F1_ETHRESH * value.norm()
    })
}

/// `hyp2f1_continued` for a small upper parameter p, unless its estimated relative error exceeds
/// `CONTINUED_ROUNDOFF`
//
// The derivatives of F carry the factor p (DLMF 15.5.1), so the Taylor steps from the real axis
// keep Im F at the scale of p, whereas the transforms stop or round relative to |F|.
pub(super) fn small_upper([a, b, c]: [f64; 3], z: C64) -> Option<C64> {
    let [p, q] = if b.abs() < a.abs() { [b, a] } else { [a, b] };
    // Keep the terms down to ε |p| normal, and skip the Pfaff transform that puts q first: its
    // factor (1 - z)^(-q) would round Im F.
    let swapped = (1.0 - z).norm() > 1.0 && p < 0.0 && 0.0 < q && c <= q;
    if !(p.abs() >= f64::MIN_POSITIVE / f64::EPSILON) || swapped {
        return None;
    }
    let (f, _) = hyp2f1_continued([p, q, c], z, None, TAYLOR_MAX_TERMS, true, 1.0)?;
    (f.relative_error() <= CONTINUED_ROUNDOFF).then_some(f.value)
}

// Unlike in xsf, continue the second solution at zero if it dominates in DLMF 15.10.19.
#[cold]
#[inline(never)]
fn mixed_second_solution(a: f64, b: f64, c: f64, z: C64) -> Option<Estimate> {
    // Retry only where the larger endpoint shape already exceeds its roundoff budget.
    if super::beta_endpoints::shape_within_tolerance(c - a) {
        return None;
    }
    let [a, b, c] = [a, b, c].map(Dd::new);
    let balance = c - a - b;
    let (p, q, r) = (1.0 - b, 1.0 - a, 2.0 - c);
    // Near balance w2 can dominate the omitted solution. Its Euler form (DLMF 15.10.12)
    // requires exact shifts so the continuation uses the intended parameters.
    if balance.hi.abs() >= a.hi.min((c - b).hi) || [p, q, r].iter().any(|s| s.lo != 0.0) {
        return None;
    }
    let one_c = 1.0 - c;
    let shared = super::gamma_ratio::scaled_gamma_ratio([one_c + a, p], [one_c])?;
    // The Euler integral for w5 is a beta mean of (t-z)^(-a), bounded by |Im z|^(-a).
    let (omitted, omitted_error) = mul_gamma_ratio([], [a + p], || Some(shared))?
        .mul_exp(-a * ln_dd(z.im.abs()))
        .to_f64();
    // Reject an omission bound that the final check below cannot accept before continuing.
    let omitted = omitted * (1.0 + omitted_error);
    if !(omitted < SQRT_EPSILON * f64::MAX) {
        return None;
    }
    let g = mul_gamma_ratio([c - 1.0], [a, c - b], || Some(shared))?;
    let left = one_c.hi * (-z).ln();
    let right = balance.hi * (1.0 - z).ln();
    let (scale, gamma_error) = g.mul_exp(Dd::new(left.re) + right.re).to_f64();
    if !scale.is_normal() {
        return None;
    }
    let (f, _) = hyp2f1_continued([p.hi, q.hi, r.hi], z, None, TAYLOR_MAX_TERMS, false, 1.0)?;
    let value = -scale * (C64::cis(left.im + right.im) * f.value);
    let rounding = f64::EPSILON * (one_c.hi + balance.hi.abs() + left.norm() + right.norm());
    // Cover underflow in the unscaled continuation before applying the prefactor.
    let error = omitted
        + scale.abs() * (f.error + f64::MIN_POSITIVE)
        + (gamma_error + rounding) * value.norm();

    (value.norm().is_normal() && error < SQRT_EPSILON * value.min_component_abs())
        .then_some(Estimate { value, error })
}

/// Compare with Taylor continuation, or the second solution at zero for mixed signs and c < 0.
/// Beyond the cut, preserve a close component when the continuation cannot resolve it.
pub(super) fn check(params @ [a, b, c]: [f64; 3], z: C64, old: Estimate) -> Option<Estimate> {
    let result = old.value;
    // Unlike in xsf, continue cancelling sums for large positive uppers and negative c.
    // As in the upper recurrence, model growth by exp(p |w|). Require both the series at zero
    // and the connection at one (exponent c - a - b) to risk cancellation beyond 1/epsilon.
    let m = a.min(b);
    let r2 = z.norm_sqr();
    let large = |p: f64, radius_sq: f64| p * radius_sq.sqrt() > -LN_EPSILON;
    if c < 0.0
        && m > 1.0 - c
        && !z.is_real()
        && r2 < 1.0
        && large(m, r2)
        && large(a + b - c, (1.0 - z).norm_sqr())
    {
        return continue_large_uppers(params, z, result);
    }
    if c < 0.0 && m < c && a.max(b) > 0.0 && !z.is_real() {
        let tolerance = SQRT_EPSILON * result.min_component_abs();
        if result.is_finite() && 0.0 < old.error && old.error <= tolerance {
            return None;
        }
        let f = mixed_second_solution(a.max(b), a.min(b), c, z)?;
        // Replace a failed sum only when the two values disagree beyond twice the estimated error.
        return (!result.is_finite() || (f.value - result).norm() > 2.0 * f.error).then_some(f);
    }
    let reference = (old.error == 0.0 && result.is_finite()).then_some(result);
    let (Estimate { value: f, error }, recovered) =
        hyp2f1_continued(params, z, reference, TAYLOR_MAX_TERMS, false, 1.0)?;
    // (a first-order estimate, so only if well below one; NaN `result` is less accurate)
    let (tolerance, distance) = (SQRT_EPSILON * f.norm(), (result - f).norm());
    let less_accurate = old.error > error;
    // (unless it recovered from overflow: for such large parameters, both estimates exceed the
    // errors by different factors, so the smaller one need not be the more accurate)
    let preferred = less_accurate && !recovered;
    let accurate = error < tolerance && (preferred || !(distance <= 2.0 * error));
    if !accurate {
        return None;
    }
    // (keep a close `result` if the estimate does not resolve a component)
    let close = distance < tolerance && old.error < tolerance;
    let unresolved = z.re > 1.0 && error >= f.min_component_abs() && close;
    if !unresolved {
        return Some(Estimate { value: f, error });
    }
    // (only that smaller component if `result` is less accurate)
    less_accurate.then(|| Estimate {
        value: if f.re.abs() < f.im.abs() {
            c64(result.re, f.im)
        } else {
            c64(f.re, result.im)
        },
        error: error + old.error,
    })
}

#[cold]
pub(super) fn retry_inverse(params: [f64; 3], z: C64, old: C64) -> Option<Estimate> {
    let (Estimate { value, error }, _) =
        hyp2f1_continued(params, z, Some(old), INVERSE_TAYLOR_MAX_TERMS, false, 1.0)?;
    let component = value.min_component_abs();
    let error = error + 2.0 * f64::EPSILON * value.norm();
    (component.is_normal() && error <= SQRT_EPSILON * component)
        .then(|| Estimate { value, error }.with_close_components(old))
}

/// F(z) by Taylor steps seeded by the 1 - z connection.
#[cold]
pub(super) fn from_one(params @ [a, b, c]: [f64; 3], z: C64) -> Option<Estimate> {
    let d = z - 1.0;
    let d_abs = d.norm();
    let u = d / d_abs;
    // Inside |1 - z| < 1 the caller requires a zero balance. Seed where the phase of p^(1 - c) on
    // the arc, or the first term ratio a b |1 - p| on the ray, is at most one.
    let zero = d_abs < 1.0;
    let arc = zero && z.re <= 1.0;
    let r = z.norm();
    let circle = |t: f64| r * C64::cis(t.copysign(z.im));
    let scale = (1.0 - c).max(a * b);
    let mut t = if zero { 1.0 / scale } else { 0.5 };
    let end = if arc { z.im.atan2(z.re).abs() } else { d_abs };
    (t < end).then_some(())?;
    let p = if arc { circle(t) } else { 1.0 + t * u };
    let w = 1.0 - p;
    let connection = |params, m| {
        if zero {
            return hyp2f1_transform1_limit_dd(params, m, p);
        }
        let f = offset_connection::<false>(params, w, false);
        f.or_else(|| offset_connection::<true>(params, w, false))
            .map(|(f, _)| f)
    };
    let (f, g) = (connection(params, 0.0)?, connection([a + 1.0, b + 1.0, c + 1.0], -1.0)?);
    // F' = (a b / c) F(a + 1, b + 1; c + 1) (DLMF 15.5.1)
    let ab_c = a * b / c;
    let x = [f.value, g.value * ab_c];
    if !x.iter().all(|v| v.is_finite()) {
        return None;
    }
    // Forming a b / c and scaling F' round three times.
    let derivative_error = g.error * ab_c.abs() + 3.0 * f64::EPSILON * x[1].norm();
    let errors = [f.error, derivative_error].map(|e| e / f64::EPSILON);
    let path = |p: C64, _| {
        let h = step_length(params, p, p.norm().min((p - 1.0).norm()));
        // Limit the local phase increment to one at zero balance.
        let h = if zero { h / TAYLOR_STEP_PHASE } else { h };
        if arc {
            t += h / r;
            return if t < end { circle(t) } else { z };
        }
        if (z - p).norm() <= h { z } else { p + h * u }
    };
    let start = (p, x, errors, false);
    let end = f64::NEG_INFINITY;
    taylor_path(params, z, None, start, end, 1.0, path, None, TAYLOR_MAX_TERMS).map(|(f, _)| f)
}

/// Continue `[F, F']` and first-order error bounds from `p` to `z` by Taylor steps, or `None` if
/// that takes more than four steps or a step fails
pub(crate) fn hyp2f1_taylor_c64(
    params: [f64; 3],
    p: Complex64,
    z: Complex64,
    x: [Complex64; 2],
    mut errors: [f64; 2],
) -> Option<([Complex64; 2], [f64; 2])> {
    let (mut p, z, mut x) = (C64::from(p), C64::from(z), x.map(C64::from));
    let u = (z - p) / (z - p).norm();
    // Two half-radius steps suffice to reach 2p when 0 is nearest. Allow two more near 1.
    let mut path = [p; 4];
    let (mut q, mut len) = (p, 0);
    while q != z {
        let next = path.get_mut(len)?;
        let h = 0.5 * q.norm().min((q - 1.0).norm());
        q = if (z - q).norm() <= h { z } else { q + h * u };
        *next = q;
        len += 1;
    }
    let mut terms = HYP2F1_MAXITER;
    for &q in &path[..len] {
        let ([next, t0, t1], abs, left) =
            taylor_step(params, p, q - p, [x, BASIS[0], BASIS[1]], terms)?;
        // Propagate the incoming errors through both columns, allowing for rounding in x and sums.
        let incoming = [0, 1].map(|j| errors[j] + f64::EPSILON * x[j].l1_norm());
        errors = [0, 1].map(|i| {
            incoming[0] * t0[i].l1_norm() + incoming[1] * t1[i].l1_norm() + f64::EPSILON * abs[i]
        });
        (p, x, terms) = (q, next, left);
    }
    Some((x.map(Complex64::from), errors))
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, LN_2};

    #[test]
    fn test_hyp2f1_continuation_maclaurin_growth() {
        // The Maclaurin terms at 1/2 first decay below eps and then grow.
        let half = c64(0.5, 0.0);
        let (a, b, c) = (1e-20, 700.0, 240.125);
        let value = check([a, b, c], half, C64::NAN.into()).unwrap().value;
        xsref::assert_close(
            [value.re, value.im],
            [1.000_007_275_456_677, 0.0],
            1e-14,
            (a, b, c, half),
        );
        // Its terms stay below eps, so the sum rounds to 1, which the error estimate covers.
        let exact = c64(1.000_000_000_000_007_3, 0.0);
        assert!(check([1e-29, 700.0, 240.125], half, exact.into()).is_none());
    }

    #[test]
    fn test_hyp2f1_taylor_error_bound() {
        // [F, F'] of F = 2F1(1, 1; 2; z) = -ln(1 - z) / z at 1/4 + i/4 (Arb) and 1/2 + i/2
        let params = [1.0, 1.0, 2.0];
        let (p, z) = (Complex64::new(0.25, 0.25), Complex64::new(0.5, 0.5));
        let x = [
            Complex64::new(1.113_504_738_039_02, 0.173_497_479_547_548_83),
            Complex64::new(0.625_995_564_826_862_5, 0.280_014_516_982_942_2),
        ];
        let exact = [
            Complex64::new(FRAC_PI_4 + 0.5 * LN_2, FRAC_PI_4 - 0.5 * LN_2),
            Complex64::new(2.0 - FRAC_PI_2, LN_2),
        ];
        let errors = x.map(|v| 0.5 * f64::EPSILON * v.norm());
        let (y, bounds) = hyp2f1_taylor_c64(params, p, z, x, errors).unwrap();
        for ((y, exact), bound) in y.into_iter().zip(exact).zip(bounds) {
            assert!((y - exact).norm() <= bound && bound < 8.0 * f64::EPSILON * exact.norm());
        }
        // The steps shrink toward the singular point at 1.
        let near_one = Complex64::new(0.999, 0.001);
        assert!(hyp2f1_taylor_c64(params, p, near_one, x, errors).is_none());
    }

    #[test]
    fn test_hyp2f1_continued_maclaurin_overflow_at_0() {
        // The Maclaurin term recurrence overflows for any x0.
        assert!(
            hyp2f1_continued(
                [0.5, -1.3e308, 1.0],
                c64(0.25, 0.25),
                None,
                TAYLOR_MAX_TERMS,
                false,
                1.0
            )
            .is_none()
        );
    }
}
