//! Rust-only analytic continuation of the Gauss hypergeometric function by Taylor series.

use super::HYP2F1_MAXITER;
use super::estimate::{Estimate, keep_close_component};
use super::power::{pfaff_power, pow_1mz};
use super::series::hypergeometric_series_generator;
use crate::ext::{Scaled, ln_dd, mul_gamma_ratio};
use crate::xsf::c64::{C64, DIV_SCALE_BELOW, c64};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64, ldexp_f64, two_sum};
use crate::xsf::cephes::hyp2f1::max_term_index;
use crate::xsf::complex::Num;
use crate::xsf::tools::{self, series_eval_fixed_length};
use core::ops::AddAssign;
use num_complex::Complex64;

// A step is at most this fraction of the distance to the nearest singular point, 0 or 1, for
// Taylor terms that decay asymptotically as 4^-k.
const TAYLOR_STEP_RATIO: f64 = 0.25;
// A step h also has |κ h| at most this, for the local exponents κ of the equation, as
// the Taylor terms of a solution near exp(κ h) cancel by up to exp(|κ h| - Re(κ h)).
// (measured for large a, b and c near a + b: 4 sums up to 45% more terms, 16 cancels too much)
const TAYLOR_STEP_PHASE: f64 = 8.0;
// The Taylor terms of a continuation, as many as of 20 series: about that many were measured for
// a, b <= 400, c near a + b and |1 - z| near 1, as the steps shrink with the distance to 0
const TAYLOR_MAX_TERMS: u64 = 20 * HYP2F1_MAXITER;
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
fn hyp2f1_taylor_step<T: Num + AddAssign, const N: usize>(
    a: f64,
    b: f64,
    c: f64,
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
            *abs_sum += l1(e2);
            *abs_derivative += l1(e2) * (k + 2.0);
            // (also for the derivative, whose terms have an extra factor k + 2)
            let tail = (k + 2.0) * (l1(*e1) + l1(e2));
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
    a: f64,
    b: f64,
    c: f64,
    p: C64,
    h: C64,
    initial: [[C64; 2]; N],
    terms: u64,
) -> Option<([[C64; 2]; N], [f64; 2], u64)> {
    let real = initial.map(|v| v.map(|v| v.re));
    hyp2f1_taylor_step(a, b, c, p.re, h.re, real, terms)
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

// Sum past the largest Maclaurin term. Return the sum and its error in units of epsilon.
fn maclaurin(a: f64, b: f64, c: f64, start: C64) -> Option<(C64, f64)> {
    let head = (max_term_index(a, b, c, start.re) + 1.0).max(2.0);
    if !(head <= HYP2F1_MAXITER as f64) {
        return None;
    }
    let mut series_generator = hypergeometric_series_generator(a, b, c, start);
    let (mut n, mut abs_sum) = (0.0, 0.0);
    let mut terms = || {
        let term = series_generator();
        (n, abs_sum) = (n + 1.0, abs_sum + term.l1_norm());
        term
    };
    let head = series_eval_fixed_length(&mut terms, C64::ZERO, head as u64);
    let sum = tools::series_eval(terms, head, f64::EPSILON, HYP2F1_MAXITER);
    // Allow for recurrence roundoff and truncation in the seed estimate.
    Some((sum, n * abs_sum))
}

// Unlike in xsf, use Taylor steps from a Maclaurin seed.
// After any Pfaff transform, require c > 0, a positive upper parameter, and r = |1 - z| < 1.
// Seed at min(1/2, 1 - r), capping the first term ratio at TAYLOR_STEP_RATIO for a b < 0.
// Halve the seed point while F or F' is nonfinite. Continue on the real axis, then around 1.
// The result flags overflow recovery.
fn hyp2f1_continued(
    a: f64,
    b: f64,
    c: f64,
    z: C64,
    reference: Option<C64>,
) -> Option<(Estimate, bool)> {
    hyp2f1_continued_with_budget(a, b, c, z, reference, TAYLOR_MAX_TERMS)
}

fn hyp2f1_continued_with_budget(
    a: f64,
    b: f64,
    c: f64,
    z: C64,
    reference: Option<C64>,
    budget: u64,
) -> Option<(Estimate, bool)> {
    let (power, a, b, z) = if (1.0 - z).norm() > 1.0 {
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
        let power = Some(power).filter(|p| p.norm().is_normal())?;
        (Some(power), a, c - b, c64(w.re, im))
    } else {
        (None, a, b, z)
    };
    let w = 1.0 - z;
    let r = w.norm();
    let (end, angle) = (1.0 - r, w.im.atan2(w.re));
    let ab = a * b;
    if !(a.max(b) > 0.0 && c > 0.0 && r < 1.0 && end < 1.0 && ab.is_normal()) {
        return None;
    }
    let mut x0 = end.min(if ab < 0.0 {
        (TAYLOR_STEP_RATIO * c / -ab).min(0.5)
    } else {
        0.5
    });
    // F' = (a b / c) F(a + 1, b + 1; c + 1) (DLMF 15.5.1)
    let ab_c = Some(ab / c).filter(|ab_c| ab_c.is_finite())?;
    let mut recovered = false;
    let (mut p, mut x, errors) = loop {
        let start = c64(x0, 0.0);
        let [f, g] =
            [(a, b, c), (a + 1.0, b + 1.0, c + 1.0)].map(|(a, b, c)| maclaurin(a, b, c, start));
        let ((f, f_error), (g, g_error)) = (f?, g?);
        let x = [f, g * ab_c];
        if x[0].is_finite() && x[1].is_finite() {
            break (start, x, [f_error, g_error * ab_c.abs()]);
        }
        (x0, recovered) = (x0 / 2.0, true);
        if x0 == 0.0 {
            return None;
        }
    };
    // The local exponents are the roots of p (1 - p) κ^2 + (c - (a + b + 1) p) κ = a b.
    let step = |p: C64, distance: f64| {
        let (s, t) = ((p * (1.0 - p)).norm(), (c - (a + b + 1.0) * p).norm());
        let kappa = (t + t.hypot(2.0 * (s * a * b).abs().sqrt())) / (2.0 * s);
        (TAYLOR_STEP_RATIO * distance).min(TAYLOR_STEP_PHASE / kappa)
    };
    let mut steps = Vec::new();
    let (mut turned, mut terms, mut scale) = (0.0, budget, 0);
    let transfer_columns = |step: &TaylorStep, terms: &mut u64| -> Option<[[C64; 2]; 2]> {
        if let Some(columns) = step.columns {
            return Some(columns);
        }
        // A normal real solve matches the complex fallback in values and term count.
        let (columns, _, remaining) = if step.center.re < end {
            real_taylor_step(a, b, c, step.center, step.increment, BASIS, *terms)
        } else {
            hyp2f1_taylor_step(a, b, c, step.center, step.increment, BASIS, *terms)
        }?;
        *terms = remaining;
        Some(columns)
    };
    let radial_columns_pending = |step: &TaylorStep| step.center.re < end && step.columns.is_none();
    while p != z {
        let radial = p.re < end;
        let q = if radial {
            c64((p.re + step(p, p.re.min(1.0 - p.re))).min(end), 0.0)
        } else {
            turned = (turned + step(p, r.min(p.norm())) / r).min(angle.abs());
            if turned < angle.abs() {
                1.0 - r * C64::cis(turned.copysign(angle))
            } else {
                z
            }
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
        let deferred = if reference.is_none() {
            None
        } else if !radial {
            Some(hyp2f1_taylor_step(a, b, c, p, h, [x], terms)?)
        } else if real && p.is_real() && x[1].im.is_sign_positive() {
            // Unscaled division and a +0 imaginary derivative preserve +0 imaginary sums.
            real_taylor_step(a, b, c, p, h, [x], terms)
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
                .then(|| real_taylor_step(a, b, c, p, h, initial, terms))
                .flatten()
                .or_else(|| hyp2f1_taylor_step(a, b, c, p, h, initial, terms))?;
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
                step.columns = Some(transfer_columns(step, &mut terms)?);
            }
        }
        // Keep [F, F'] scaled to avoid intermediate overflow.
        let (next, shift) = normalized(next);
        (x, p, scale) = (next, q, scale + shift);
        recovered |= scale > f64::MAX_EXP;
    }
    let (value, pfaff_error) = match power {
        Some(power) => {
            let argument = x[1].norm() * z.norm() * f64::EPSILON;
            (power * x[0], Some((power.norm(), argument)))
        },
        None => (x[0], None),
    };
    let value = value.ldexp(scale);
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
        |step| transfer_columns(step, &mut terms),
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
fn normalized(x: [C64; 2]) -> ([C64; 2], i32) {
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
    hyp2f1_continued(a, b, c, z.into(), None).map(|(f, _)| (f.value.into(), f.error))
}

// Unlike in xsf, continue the second solution at zero if it dominates in DLMF 15.10.19.
#[cold]
#[inline(never)]
fn mixed_second_solution(a: f64, b: f64, c: f64, z: C64) -> Option<Estimate> {
    // Retry only where the larger endpoint shape already exceeds its roundoff budget.
    if super::beta_endpoints::endpoint_roundoff(c - a).is_some() {
        return None;
    }
    let (a, b, c) = (Dd::new(a), Dd::new(b), Dd::new(c));
    let balance = c - a - b;
    let (p, q, r) = (1.0 - b, 1.0 - a, 2.0 - c);
    // Near balance use the Euler form of w2 (DLMF 15.10.12), with exact shifted parameters.
    // Restrict the retry to near balance, where w2 can dominate the omitted solution.
    if balance.hi.abs() >= a.hi.min((c - b).hi) {
        return None;
    }
    // Require exact shifts so the continuation uses the intended parameters.
    if [p, q, r].iter().any(|s| s.lo != 0.0) {
        return None;
    }
    let one_c = 1.0 - c;
    let shared = mul_gamma_ratio([one_c + a, p], [one_c], || Scaled::new(1.0, 0, 0.0))?;
    // The Euler integral for w5 is a beta mean of (t-z)^(-a), bounded by |Im z|^(-a).
    let (omitted, omitted_error) = mul_gamma_ratio([], [a + p], || Some(shared))?
        .mul_exp(-a * ln_dd(z.im.abs()))
        .to_f64();
    // Reject an omission bound that the final check below cannot accept before continuing.
    let omitted = omitted * (1.0 + omitted_error);
    if !(omitted < f64::EPSILON.sqrt() * f64::MAX) {
        return None;
    }
    let g = mul_gamma_ratio([c - 1.0], [a, c - b], || Some(shared))?;
    let left = one_c.hi * (-z).ln();
    let right = balance.hi * (1.0 - z).ln();
    let (scale, gamma_error) = g.mul_exp(Dd::new(left.re) + right.re).to_f64();
    if !scale.is_normal() {
        return None;
    }
    let (f, _) = hyp2f1_continued(p.hi, q.hi, r.hi, z, None)?;
    let value = -scale * (C64::cis(left.im + right.im) * f.value);
    let rounding = f64::EPSILON * (one_c.hi + balance.hi.abs() + left.norm() + right.norm());
    // Cover underflow in the unscaled continuation before applying the prefactor.
    let error = omitted
        + scale.abs() * (f.error + f64::MIN_POSITIVE)
        + (gamma_error + rounding) * value.norm();

    (value.norm().is_normal() && error < f64::EPSILON.sqrt() * value.re.abs().min(value.im.abs()))
        .then_some(Estimate { value, error })
}

/// `hyp2f1_continued` if its error estimate is below half its distance from `result`, which is
/// then less accurate, or below the estimated error of `result` if `hyp2f1_continued` did not
/// recover from overflow. For Re z > 1, where a small component may stem from the cut, if the
/// continuation's error estimate exceeds that component and both the distance and the error of
/// `result` are below sqrt(eps) times the modulus of the continuation, `result` is kept: only in
/// that component if its error exceeds the continuation's, else entirely.
/// For mixed-sign parameters with negative `c`, also try the second solution at zero.
pub(super) fn hyp2f1_continuation(a: f64, b: f64, c: f64, z: C64, result: Estimate) -> Option<C64> {
    hyp2f1_continuation_estimate(a, b, c, z, result).map(|f| f.value)
}

// Retain the continuation's error estimate when deciding whether to retry with beta endpoints.
pub(super) fn hyp2f1_continuation_estimate(
    a: f64,
    b: f64,
    c: f64,
    z: C64,
    Estimate {
        value: result,
        error: result_error,
    }: Estimate,
) -> Option<Estimate> {
    if c < 0.0 && a.min(b) < c && a.max(b) > 0.0 && !z.is_real() {
        let tolerance = f64::EPSILON.sqrt() * result.re.abs().min(result.im.abs());
        if result.is_finite() && 0.0 < result_error && result_error <= tolerance {
            return None;
        }
        let f = mixed_second_solution(a.max(b), a.min(b), c, z)?;
        // Replace a failed sum only when the two values disagree beyond twice the estimated error.
        return (!result.is_finite() || (f.value - result).norm() > 2.0 * f.error).then_some(f);
    }
    let reference = (result_error == 0.0 && result.is_finite()).then_some(result);
    let (Estimate { value: f, error }, recovered) = hyp2f1_continued(a, b, c, z, reference)?;
    // (a first-order estimate, so only if well below one; NaN `result` is less accurate)
    let (tolerance, distance) = (f64::EPSILON.sqrt() * f.norm(), (result - f).norm());
    let less_accurate = result_error > error;
    // (unless it recovered from overflow: for such large parameters, both estimates exceed the
    // errors by different factors, so the smaller one need not be the more accurate)
    let preferred = less_accurate && !recovered;
    let accurate = error < tolerance && (preferred || !(distance <= 2.0 * error));
    if !accurate {
        return None;
    }
    // (keep a close `result` if the estimate does not resolve a component)
    let close = distance < tolerance && result_error < tolerance;
    let unresolved = z.re > 1.0 && error >= f.re.abs().min(f.im.abs()) && close;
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
        error: error + result_error,
    })
}

#[cold]
pub(super) fn hyp2f1_inverse_continuation(
    a: f64,
    b: f64,
    c: f64,
    z: C64,
    old: C64,
) -> Option<Estimate> {
    let (Estimate { value, error }, _) =
        hyp2f1_continued_with_budget(a, b, c, z, Some(old), INVERSE_TAYLOR_MAX_TERMS)?;
    let component = value.re.abs().min(value.im.abs());
    let error = error + 2.0 * f64::EPSILON * value.norm();
    (component.is_normal() && error <= f64::EPSILON.sqrt() * component).then(|| {
        let chosen = c64(
            keep_close_component(old.re, value.re, error),
            keep_close_component(old.im, value.im, error),
        );
        Estimate { value, error }.with_value(chosen)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_hyp2f1_continuation_maclaurin_growth() {
        // The Maclaurin terms at 1/2 first decay below eps and then grow.
        let half = c64(0.5, 0.0);
        let (a, b, c) = (1e-20, 700.0, 240.125);
        let value = hyp2f1_continuation(a, b, c, half, C64::NAN.into()).unwrap();
        xsref::assert_close(
            [value.re, value.im],
            [1.000_007_275_456_677, 0.0],
            1e-14,
            (a, b, c, half),
        );
        // Its terms stay below eps, so the sum rounds to 1, which the error estimate covers.
        let exact = c64(1.000_000_000_000_007_3, 0.0);
        assert_eq!(hyp2f1_continuation(1e-29, 700.0, 240.125, half, exact.into()), None);
    }

    #[test]
    fn test_hyp2f1_continued_maclaurin_overflow_at_0() {
        // The Maclaurin term recurrence overflows for any x0.
        assert!(hyp2f1_continued(0.5, -1.3e308, 1.0, c64(0.25, 0.25), None).is_none());
    }
}
