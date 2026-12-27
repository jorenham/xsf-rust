//! The connection at 1/z (DLMF 15.8.2).

mod cut;
mod limit;
mod scaled;

use core::cell::Cell;
use core::f64::consts::{FRAC_PI_2, PI};
use core::iter;
use core::ops::{Add, Sub};

use super::estimate::{CONFIRM_BAND, CONTINUED_ROUNDOFF, Recheck, Retry, keep_close_component};
use super::gamma_ratio::{difference_rounding, four_gammas, four_gammas_estimate, pole_rounding};
use super::near_one::{self, SeriesForm, offset_connection, offset_series, on_cut_lip};
use super::power::{self, ScaledC64, ldexp_sat, rounding_loss};
use super::series::{
    HALF_EXPONENT_RANGE, SumEnd, confluent, connection_terms, growth_bounds,
    hypergeometric_series_generator, past_growth, scaled_series_generator, series_eval_pairs,
    tail_bound, term_tail_bound,
};
use super::{
    C64, Cancelled, Estimate, HYP2F1_EPS, HYP2F1_MAXITER, SERIES_ROUNDOFF, c64, continuation,
    fixed_ode, fixed_series, guarded, lopez_temme, pfaff,
};
use crate::consts::{DENORM_MIN, EPSILON_SQ, SQRT_EPSILON};
use crate::ext::{Scaled, ln_dd, scaled_gamma_ratio_dd, split_exp};
use crate::xsf::cephes::consts::MAXGAM;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, two_sum};
use crate::xsf::cephes::hyp2f1::{HYP2F1_ETHRESH, max_term_index};
use crate::xsf::cephes::lgam;
use crate::xsf::complex::prepare_cpow;
use crate::xsf::{reflection_cos_sin, specfun::ComplexDd};
pub(super) use limit::TRANSFORM2_POLE_OFFSET;
use limit::{hyp2f1_transform2_near_integer, inverse_limit, prefer_paired};
pub(super) use scaled::pfaff_check;
pub(crate) use scaled::sum_scaled_parts;
use scaled::{ScaledInverseSums, scaled_inverse};

// Unlike in xsf, retry a lossy 1/z sum with a scaled Pfaff series (DLMF 15.8.1).
#[cold]
fn hyp2f1_inverse_pfaff(a: f64, b: f64, c: f64, z: C64, old: C64) -> Option<Estimate> {
    // Re z < 1/2 gives |z/(z-1)| < 1.
    (z.re < 0.5 && a > 0.0 && c > 0.0).then_some(())?;
    let power = power::one_minus_z_pow_sqrt(z, -a);
    // The Taylor retry requires a normal power. Also try this series if no finite result survived.
    (!old.is_finite() || power.to_c64().norm() < f64::MIN_POSITIVE).then_some(())?;
    let sum = offset_series::<false>(
        [Dd::new(a), Dd::new(c) - b, 1.0 - Dd::new(c)],
        z / (z - 1.0),
        (1.0, power::error(z, a) + SERIES_ROUNDOFF * f64::EPSILON),
        power.mantissa,
        SeriesForm::Direct,
    )?;
    let (re, im) = (sum.value.re.abs(), sum.value.im.abs());
    let component = if z.is_real() { re } else { re.min(im) };
    // Allow one subnormal ulp, compared before the scaled error is rounded.
    let tolerance = (SQRT_EPSILON * component).max(ldexp_sat(DENORM_MIN, -power.exponent));
    (sum.error.is_finite() && sum.error > 0.0 && sum.error <= tolerance).then_some(())?;
    let mut check = sum.ldexp(power.exponent);
    // With 0 < a < c and a tiny tilt, the beta integrand fixes the lost imaginary sign.
    if im == 0.0 && a < c && !z.is_real() && power::below_tilt(b, z.im, 1.0 - z.re) {
        check.value.im = check.value.im.copysign(z.im);
    }
    check
        .value
        .is_finite()
        .then(|| check.with_close_components(old))
}

/// A bound of the solution at 1/z whose series does not pass a pole, by the norms of the terms of
/// its Euler transform (DLMF 15.8.1), as the terms of the series itself can cancel to nothing
#[cold]
fn regular_solution(params: [[f64; 3]; 2], w: C64, gammas: [f64; 2], powers: [C64; 2]) -> f64 {
    let regular = usize::from(params[0][2] < params[1][2]);
    let [p, q, r] = params[regular];
    let euler = [r - p, r - q, r];
    let mut term = hypergeometric_series_generator(euler, w);
    let norms = || (term().norm().into(), C64::ZERO);
    let (norm_sum, end) = series_eval_pairs(norms, false, Some(([euler; 2], w.norm())), false);
    if matches!(end, SumEnd::Exhausted) {
        return f64::INFINITY;
    }
    let factor = powers[regular].norm() * gammas[regular].abs();
    factor * (1.0 - w).norm().powf(r - p - q) * norm_sum.value.re
}

// Sum the two solutions at 1/z and estimate the rounding loss in each.
fn inverse_pair(
    params: [[f64; 3]; 2],
    w: C64,
    near: bool,
    gammas: [f64; 2],
    powers: [C64; 2],
) -> (Cancelled, SumEnd, [f64; 2]) {
    let factors = [0, 1].map(|i| powers[i] * gammas[i]);
    let regrowth = (params, w.norm());
    let mut underflow = false;
    let mut visited = 0;
    // Unlike in xsf, the terms of both series are returned apart, for `series_eval_pairs`, and
    // whether the max norm of either fell below half the exponent range, or is NaN, is kept,
    // as is the number of terms.
    let g = connection_terms(params, w, factors, |x, y| {
        visited += 1;
        let in_range = |t: C64| t.linf_norm() >= HALF_EXPONENT_RANGE.start;
        underflow |= !(in_range(x) && in_range(y));
    });
    let (mut sum, mut end) = series_eval_pairs(g, near, Some(regrowth), false);
    // Unlike in xsf, resum with a separate scale for terms that underflow, as they can grow again.
    if underflow {
        let [mut first, mut second] =
            [0, 1].map(|i| scaled_series_generator::<true, _, _>(params[i], w, factors[i]));
        (sum, end) = series_eval_pairs(|| (first(), second()), near, Some(regrowth), false);
    }
    // Unlike in xsf, where the recurrence may have left the exponent range, also count the
    // rounding of its visited terms and their products with the seed.
    let in_range = |f: &C64| HALF_EXPONENT_RANGE.contains(&f.linf_norm());
    let suspect = underflow
        || !sum.value.is_finite()
        || matches!(end, SumEnd::Exhausted)
        || !factors.iter().all(in_range);
    let checked = if suspect { visited } else { 0 };
    // The relative rounding loss of each solution from its coefficient, power and seed
    // (c - a and c - b are not nonpositive integers here)
    let loss = [0, 1].map(|i| {
        let sizes = [gammas[i].abs(), powers[i].linf_norm(), factors[i].linf_norm()];
        let seed: f64 = sizes.map(rounding_loss).iter().sum();
        let terms = iter::repeat_with(hypergeometric_series_generator(params[i], w));
        let recurrence: f64 = terms
            .take(checked as usize)
            .map(|t| rounding_loss(t.linf_norm()) + rounding_loss((factors[i] * t).linf_norm()))
            .sum();
        (seed + recurrence).min(1.0)
    });
    (sum, end, loss)
}

// Euler connection at 1/z, reusing the ordered gamma ratios of the direct connection.
fn euler_connection(
    [a, b, c]: [f64; 3],
    w: C64,
    pow: impl Fn(f64) -> C64,
    [ga, gb]: [f64; 2],
    near: bool,
) -> Cancelled {
    let (ca, cb) = (c - a, c - b);
    // Unequal magnitudes give the same four_gammas order after swapping; ties keep the argument
    // order, which its logarithmic fallback depends on.
    let euler_gamma = |v, x: f64, y: f64, previous| {
        if x.abs() != y.abs() {
            previous
        } else {
            four_gammas(c, v, x, y)
        }
    };
    let ea = euler_gamma(a - b, cb, a, gb);
    let eb = euler_gamma(b - a, ca, b, ga);
    let factors = [pow(a - c) * ea, pow(b - c) * eb];
    // Use 1-a and 1-b directly so tiny upper parameters survive the Euler transform.
    let regrowth = ([[ca, 1.0 - a, b - a + 1.0], [cb, 1.0 - b, a - b + 1.0]], w.norm());
    let g = connection_terms(regrowth.0, w, factors, |_, _| {});
    series_eval_pairs(g, near, Some(regrowth), false).0
}

/// Unlike in xsf, the 1/z connection with only the series of the smaller upper parameter p replaced
/// by its Euler transform (DLMF 15.8.1), as its terms cancel when p is large and negative. The
/// gamma ratios and powers are formed in double-double from the exact parameters and z. Also return
/// those gamma ratios where `mixed_dd` should refine the sum.
fn mixed_connection(
    [p, q, c]: [f64; 3],
    z: C64,
    w: C64,
    near: bool,
) -> Option<(Cancelled, Option<[Scaled; 2]>)> {
    let [c_dd, p_dd, q_dd] = [c, p, q].map(Dd::new);
    // Γ(c) Γ(y - x) / (Γ(y) Γ(c - x)), the coefficient of the solution with power (-z)^(-x)
    let ratio = |x: Dd, y: Dd| scaled_gamma_ratio_dd([c_dd, y - x], [y, c_dd - x]);
    let (gq, gp) = (ratio(q_dd, p_dd)?, ratio(p_dd, q_dd)?);
    // The factors in double-double, rounded once for the binary64 terms
    let polar = inverse_polar(z);
    let (euler, phase) = euler_ratio(gp, c_dd - p_dd - q_dd, z);
    let factor = |g, power| {
        let (factor, _, exponent) = power_factor(g, power, polar);
        factor.ldexp(exponent)
    };
    let factors_dd = [factor(gq, q_dd), factor(euler, c_dd - q_dd) * phase];
    let factors = factors_dd.map(C64::from);
    let seeds = factors.map(C64::norm);
    seeds.iter().all(|s| s.is_normal()).then_some(())?;
    let params = mixed_series([p, q, c]);
    // The term count, and k max(|Re|, |Im|) of term k summed over both series
    let (k, weighted) = (Cell::new(0), Cell::new(0.0));
    // Keep the parameters in double-double, as rounding one near a pole offsets all later terms.
    let [mut left, mut right] =
        mixed_series([p_dd, q_dd, c_dd]).map(|series| hypergeometric_series_generator(series, w));
    // Past its growth, a subnormal term of the series of q has lost its precision and can stay at
    // the smallest subnormal for ratios above one half, so drop the later ones.
    let [zero, root] = growth_bounds(([params[0]], w.norm()));
    let mut dropped = false;
    let mut g = || {
        let (x, y) = (if dropped { C64::ZERO } else { left() }, right());
        let j = k.get() as f64;
        let past = past_growth(j, [zero, root]);
        dropped = past && x.linf_norm() < f64::MIN_POSITIVE;
        let norms = x.linf_norm() * seeds[0] + y.linf_norm() * seeds[1];
        weighted.set(weighted.get() + j * norms);
        k.set(k.get() + 1);
        (factors[0] * x, factors[1] * y)
    };
    // Also sum the terms in double-double, as most are small against the sum. Start from the low
    // parts of the factors, the first terms.
    let low = factors_dd.map(|ComplexDd(re, im)| ComplexDd(Dd::new(re.lo), Dd::new(im.lo)));
    let accurate = Cell::new(low[0] + low[1]);
    let mut terms = || {
        let (x, y) = g();
        let ComplexDd(re, im) = accurate.get();
        accurate.set(ComplexDd(re + x.re + y.re, im + x.im + y.im));
        (x, y)
    };
    let regrowth = (params, w.norm());
    let (mut sum, end) = series_eval_pairs(&mut terms, near, Some(regrowth), false);
    // An early stop keeps the binary64 sum of `series_eval_pairs`.
    if let SumEnd::Converged { regrowth_error, .. } = end {
        // Add terms until their tail cannot change the rounding of the larger part of the sum, as
        // those after `HYP2F1_EPS` can add several roundings. The smaller part then changes by less
        // than half a rounding unit of the larger. Also stop once the tail is unbounded or below
        // the double-double resolution.
        let larger = || {
            let ComplexDd(re, im) = accurate.get();
            if re.hi.abs() < im.hi.abs() { im } else { re }
        };
        while k.get() < HYP2F1_MAXITER {
            let (x, y) = terms();
            let tail = tail_bound(regrowth, k.get() - 1, [x, y]);
            let part = larger();
            if !tail.is_finite()
                || tail < EPSILON_SQ * part.hi.abs()
                || (part + tail).hi == (part - tail).hi
            {
                break;
            }
        }
        let ComplexDd(re, im) = accurate.get();
        sum.value = c64(re.hi, im.hi);
        // Past the pole of p - q + 1, regrowing terms carry the rounding of their many factors.
        sum.cancellation += regrowth_error / (f64::EPSILON * sum.value.norm());
    }
    (!matches!(end, SumEnd::Exhausted)).then_some(())?;
    // Unlike in xsf, refine a sum with `mixed_dd` if it is lossy, if the term recurrences, at
    // `SERIES_ROUNDOFF` per step, can make it lossy, or if it skips continuation and a seed is
    // within `CONTINUED_ROUNDOFF` of the sum: its series can still grow past the pole, or the other
    // power can decide the result.
    let close = seeds[0].min(seeds[1]) <= CONTINUED_ROUNDOFF * sum.value.norm();
    let recurrence = SERIES_ROUNDOFF * weighted.get();
    let refine = sum.is_lossy()
        || Cancelled::from_sum(sum.value, recurrence).is_lossy()
        || (!sum.is_continued() && close);
    Some((sum, refine.then_some([gq, gp])))
}

/// The parameters of the two Gauss series in 1/z of `mixed_connection`
fn mixed_series<T>([p, q, c]: [T; 3]) -> [[T; 3]; 2]
where
    T: Copy + Add<f64, Output = T> + Sub<Output = T>,
    f64: Sub<T, Output = T>,
{
    [[q, q - c + 1.0, q - p + 1.0], [c - q, 1.0 - q, p - q + 1.0]]
}

// Allow a factor two each way on the seed norms and another two for the sums.
const MIXED_BOUND: f64 = 8.0;

/// Defer a `mixed_connection` sum with estimated seed norms `[s_q, s_p]` for a late peak past the
/// pole of p - q + 1, or for proven regrowth on the cut. If `turning`, also for a late peak whose
/// terms turn by more than a quarter turn.
fn mixed_continues(args: [f64; 3], z: C64, w: C64, [s_q, s_p]: [f64; 2], turning: bool) -> bool {
    let params = mixed_series(args);
    let w_abs = w.norm();
    let [zero, root] = growth_bounds((params, w_abs));
    let [alpha, beta, gamma] = params[1];
    let ln_term = |k: f64| {
        let poch = |x: f64| lgam(x + k) - lgam(x);
        let term = poch(alpha) + poch(beta) - poch(gamma) - lgam(k + 1.0) + k * w_abs.ln();
        s_p.ln() + term
    };
    if (zero + 1.0).max(root + 2.0) * f64::EPSILON > CONTINUED_ROUNDOFF {
        // the largest term past the pole
        let k = max_term_index(alpha, beta, gamma, w_abs).max((-gamma).floor() + 1.0);
        let n = HYP2F1_MAXITER as f64;
        if w.im.atan2(w.re).abs() * n <= FRAC_PI_2 {
            ln_term(k) > (2.0 * f64::EPSILON * (s_q + s_p)).ln()
        } else if turning && k < n {
            // The terms past the pole can cancel, so sum them, less their rounding, and require
            // more than the roundoff of the whole sum, also over their norms.
            let (sum, mass, omitted) = regrowth_sum(params[1], z, w, k);
            let roundoff = MIXED_BOUND * n * f64::EPSILON;
            let lower = sum - omitted - (SERIES_ROUNDOFF * n * f64::EPSILON + roundoff) * mass;
            lower > 0.0 && ln_term(k) + lower.ln() > (roundoff * (s_q + s_p)).ln()
        } else {
            false
        }
    } else {
        // Avoid the proof if even its last term looks small against the seed of q.
        let last = (CONTINUED_ROUNDOFF / f64::EPSILON).floor() as u32;
        z.is_real()
            && w.re > 0.5
            && w.re < 1.0
            && ln_term(f64::from(last) - 1.0) > (MIXED_BOUND * HYP2F1_EPS * s_q).ln()
            && mixed_regrows(args, z.re, w.re, [zero, root], last)
    }
}

/// Past the pole of F(α, β; γ; w) and up to the term limit: the norm of the sum of the terms and
/// the sum of their norms, both relative to term k, and a bound on the norms omitted
fn regrowth_sum([alpha, beta, gamma]: [f64; 3], z: C64, w: C64, k: f64) -> (f64, f64, f64) {
    let n = HYP2F1_MAXITER as f64;
    let w_abs = w.norm();
    // the ratio of the terms j + 1 and j, positive past the pole
    let ratio = |j: f64| (j + alpha) * (j + beta) / ((j + 1.0) * (j + gamma));
    let (mut sum, mut mass) = (C64::ONE, 1.0);
    // With all term ratios positive, as at the caller (large < 0 < c), the terms decrease from term
    // k back to the pole, so bound those left by the last.
    let first = (-gamma).floor().max(-1.0) + 1.0;
    let (mut term, mut norm, mut j) = (C64::ONE, 1.0, k);
    while j > first && (j - first) * norm >= f64::EPSILON * mass {
        j -= 1.0;
        let r = ratio(j);
        term *= z / r;
        norm /= w_abs * r;
        sum += term;
        mass += norm;
    }
    let head = (j - first) * norm;
    (term, norm, j) = (C64::ONE, 1.0, k);
    // The terms after k below the term limit, until a negligible tail bound
    let tail = (1..HYP2F1_MAXITER - k as u64).find_map(|_| {
        let r = ratio(j);
        term *= w * r;
        norm *= w_abs * r;
        j += 1.0;
        sum += term;
        mass += norm;
        // (a cheap check before the tail bound)
        let bound = (norm * n < f64::EPSILON * mass)
            .then(|| term_tail_bound([alpha, beta, gamma], w_abs, j as u64, c64(norm, 0.0)));
        bound.filter(|&tail| tail < f64::EPSILON * mass)
    });
    (sum.norm(), mass, head + tail.unwrap_or(0.0))
}

/// On the cut, also defer a sum that saves a small term before the pole, grows past it and cannot
/// converge until the regrowth roundoff alone forces continuation.
fn mixed_regrows([p, q, c]: [f64; 3], z: f64, w: f64, [zero, root]: [f64; 2], last: u32) -> bool {
    let d = q - p;
    // Keep the shifts within the factorial range and away from Gamma poles.
    let near_pole = |x| super::integer_distance(x) < SQRT_EPSILON;
    if !(d > 2.0 && c - p < MAXGAM - 1.0)
        || c < SQRT_EPSILON
        || [p, q, d].into_iter().any(near_pole)
    {
        return false;
    }
    // Shift each Gamma argument to [1, 2]. Log convexity gives 3/4 < (1 + t)^(t - 1) <= Gamma(1 +
    // t) <= 1 there. Omitting two such factors above and two below costs at most (4/3)^2 per seed,
    // below 2 including rounding.
    let scale = |x: f64| {
        let n = 1 - x.floor() as i32;
        if n > 0 {
            1.0 / (0..n).map(|k| (x + f64::from(k)).abs()).product::<f64>()
        } else {
            (n..0).map(|k| x + f64::from(k)).product()
        }
    };
    let g = scale(c);
    let sq = g * (scale(-d) / scale(p)) / scale(c - q) * z.powf(-q);
    let power = (z - 1.0).powf(c - p - q);
    let sp = g * (scale(d) / scale(c - p)) / scale(q) * power / z.powf(c - q);
    if !power.is_normal()
        || !HALF_EXPONENT_RANGE.contains(&sq)
        || !HALF_EXPONENT_RANGE.contains(&sp)
    {
        return false;
    }
    let params = mixed_series([p, q, c]);
    let [a, b, gamma] = params[1];
    // Bound both subsequent ratios by one before rounding. Both factors in the upper bound for p
    // decrease, and those for q are already below one.
    let k = f64::from(last);
    if !(w * (k + a.max(1.0)) * (k + b) < (k + 1.0) * (k + gamma)) {
        return false;
    }
    let (mut terms, mut saved) = ([1.0; 2], false);
    let (mut rest, mut tail) = (0.0, 0.0);
    for k in (0..last).map(f64::from) {
        let [x, y] = terms;
        // Keep the unweighted recurrence in range when forming the ratios first.
        let range = f64::MIN_POSITIVE / f64::EPSILON..HALF_EXPONENT_RANGE.end;
        if !range.contains(&x) || !range.contains(&y) {
            return false;
        }
        let (u, v) = (sq * x, sp * y);
        if k > 0.0 {
            rest += u;
        }
        if k <= -gamma {
            // Before the pole the tail bound has ratio > 1, so a small term is saved.
            rest += v;
            saved |= MIXED_BOUND * (u + v) < HYP2F1_EPS * (sq - MIXED_BOUND * rest);
        } else {
            // The terms of p now point the same way. Past growth require the lower bound on |term|
            // to exceed HYP2F1_EPS * |sum| even for aligned summands.
            tail += v;
            let past_growth = k > zero && !(k - 1.0 < root);
            let large = v > MIXED_BOUND * (u + HYP2F1_EPS * (sq + rest + tail));
            if !saved || (past_growth && !large) {
                return false;
            }
        }
        let next = |term: f64, [a, b, c]: [f64; 3]| {
            term * (w * (a + k) * (b + k) / ((k + 1.0) * (c + k))).abs()
        };
        terms = [next(x, params[0]), next(y, params[1])];
    }
    // Even subtracting everything except the first q term (already saved), the change exceeds twice
    // the roundoff. Bound all later terms by their first.
    let n = HYP2F1_MAXITER as f64;
    let [x, y] = terms;
    let rest = rest + n * sq * x;
    let mass = sq + rest + tail + n * sp * y;
    mass < f64::MAX / MIXED_BOUND && tail > MIXED_BOUND * (rest + n * f64::EPSILON * mass)
}

/// Sum both series separately with bounded tails, keeping the low parts of 1/z and the parameters.
fn mixed_dd([p, q, c]: [Dd; 3], z: C64, [gq, gp]: [Scaled; 2]) -> Option<C64> {
    let w = scaled::inverse_argument(z.re.into(), z.im);
    let polar = inverse_polar(z);
    let [first, second] = mixed_series([p, q, c]);
    let first = connection_part(first, w, gq, q, polar)?;
    let (gp, phase) = euler_ratio(gp, c - p - q, z);
    let mut second = connection_part(second, w, gp, c - q, polar)?;
    second.value = second.value * phase;
    resolved_dd(first + second, f64::EPSILON)
}

/// The gamma ratio `gp` of `mixed_connection` times |1 - z|^d, and the phase of (1 - z)^d, as
/// (-z)^(-p) (1 - 1/z)^d = (-z)^(q - c) (1 - z)^d for d = c - p - q.
fn euler_ratio(gp: Scaled, d: Dd, z: C64) -> (Scaled, ComplexDd) {
    // Fold the modulus into the gamma ratio before scaling.
    let (log_r, turns) = polar_dd(1.0 - Dd::new(z.re), -z.im);
    let mut gp = gp.mul_exp(d * log_r);
    // As the power loss in `connection_part`, for (1 - z)^d
    gp.err += EPSILON_SQ * d.hi.abs() * (log_r.hi.abs() + PI);
    let (cos, sin) = reflection_cos_sin(d * turns);
    (gp, ComplexDd(cos, sin))
}

pub(super) fn hyp2f1_inverse(
    params @ [a, b, c]: [f64; 3],
    z: C64,
    z_abs: f64,
    recheck: &mut Recheck,
) -> C64 {
    // Unlike in xsf (scipy/xsf#387), also try the 1/z series of Euler if it reduces both upper
    // parameters.
    let euler = c - a < a && c - b < b;
    if super::integer_distance(a - b) < HYP2F1_EPS {
        // Unlike in xsf, replace an inaccurate limit by fixed-point continuation where |1 - z| < 1,
        // or else leave that to the caller.
        let limit = inverse_limit(params, z, euler);
        if (1.0 - z).norm() >= 1.0 {
            recheck.error = limit.relative_error();
        }
        return fixed_ode::replace_inaccurate(params, z, limit);
    }
    // Unlike in xsf, keep the rounding errors that a cancellation of the two solutions magnifies.
    if let Some(value) = guarded::inverse(params, z) {
        return value;
    }
    // Unlike in xsf, count both term norms when a is near b.
    let near = (a - b).abs() < TRANSFORM2_POLE_OFFSET;
    let pow = prepare_cpow(-z, Some(z_abs));
    let w = 1.0 / z;
    let inner = [[a, a - c + 1.0, a - b + 1.0], [b, b - c + 1.0, b - a + 1.0]];
    let (ca, cb) = (c - a, c - b);
    let (ga, ga_error) = four_gammas_estimate(c, b - a, b, ca);
    let (gb, gb_error) = four_gammas_estimate(c, a - b, a, cb);
    let powers = [pow(-a), pow(-b)];
    let (unpaired, end, loss) = inverse_pair(inner, w, near, [ga, gb], powers);
    let checks = ScaledInverseSums::new(params, z, loss, unpaired.value);
    let regrowth_error = match end {
        SumEnd::Converged { regrowth_error, .. } => regrowth_error,
        // Unlike in xsf, an exhausted sum has no error bound where fixed point can replace it.
        SumEnd::Exhausted if (1.0 - z).norm() < 1.0 => f64::INFINITY,
        _ => 0.0,
    };
    let (small, large) = (a.min(b), a.max(b));
    // Unlike in xsf, the unpaired sums also lose the rounding of a - b and a - b ± 1 relative to
    // d, and the difference of the rounding errors of 1/Γ(c - a) and 1/Γ(c - b).
    let a_minus_b = Dd::new(a) - b;
    let d = f64::from(a_minus_b - a_minus_b.hi.round()).abs();
    let (rounding, complements) = if d < TRANSFORM2_POLE_OFFSET {
        let errors =
            [(a_minus_b, a - b), (a_minus_b + 1.0, a - b + 1.0), (1.0 - a_minus_b, b - a + 1.0)]
                .into_iter()
                .map(|(exact, value)| f64::from(exact - value).abs());
        // c - p, the relative error of its distance to a pole, and the pole rounding
        let [(c_small, e_small, r_small), (c_large, e_large, r_large)] =
            [small, large].map(|p| match two_sum(c, -p) {
                (s, e) if e != 0.0 && s.round() <= 0.0 => {
                    (s, e / (s - s.round() + e), pole_rounding(s))
                },
                (s, _) => (s, 0.0, 0.0),
            });
        let rounding = 1.0 + (errors.sum::<f64>() / d + (e_small - e_large).abs()) / f64::EPSILON;
        // Unlike in xsf, the paired tail loses the pole rounding of c - large, also in c - small
        // rebuilt from it, and its head of m terms that of c - small.
        let rebuilt = if r_large > 0.0 {
            pole_rounding(c_small) * (c_large / c_small).abs()
        } else {
            0.0
        };
        (rounding, [r_large + rebuilt, r_small].map(|r| r / f64::EPSILON))
    } else {
        // (the pairing needs d < TRANSFORM2_POLE_OFFSET)
        (1.0, [0.0; 2])
    };
    let with_rounding = |x: Cancelled| Cancelled {
        cancellation: x.cancellation * rounding,
        ..x
    };
    let unpaired = with_rounding(unpaired);
    let end = match end {
        SumEnd::Early(early, terms) => SumEnd::Early(with_rounding(early), terms),
        other => other,
    };
    // The error of the unpaired sum from the gamma ratios, which scale each solution as a whole. A
    // small one is often overstated, so ignore it.
    let coefficient_error = || {
        let (sum, terms) = match end {
            SumEnd::Early(early, terms) => (early, terms),
            SumEnd::Converged { terms, .. } => (unpaired, terms),
            SumEnd::Exhausted => return 0.0,
        };
        let norm = sum.value.norm();
        let large = |error: &f64| *error > CONFIRM_BAND * HYP2F1_ETHRESH * norm;
        let [x, y] = [ga_error + difference_rounding(c, a), gb_error + difference_rounding(c, b)];
        Some(x.max(y) * sum.cancellation * norm)
            .filter(large)
            // Each solution can be much smaller than its terms.
            .map(|_| {
                let series = iter::repeat_with(hypergeometric_series_generator(inner[0], w));
                let first = powers[0] * ga * series.take(terms as usize).fold(C64::ZERO, C64::add);
                x * first.norm() + y * (sum.value - first).norm()
            })
            .filter(large)
            .unwrap_or(0.0)
    };
    // A closer estimate of the roundoff of the unpaired sum. An early sum has only its own if the
    // solution without a pole is negligible, as the later terms of the other one then cancelled in
    // all measured sums. The roundings of a later term add up as a random walk.
    let unpaired_error = || match end {
        SumEnd::Early(early, _)
            if !Estimate::from(early).exceeds(CONFIRM_BAND)
                && regular_solution(inner, w, [ga, gb], powers)
                    <= HYP2F1_EPS * unpaired.value.norm() =>
        {
            Estimate::from(early).error
        },
        SumEnd::Converged { terms, .. } => Estimate::from(unpaired).error * (terms as f64).sqrt(),
        SumEnd::Early(..) | SumEnd::Exhausted => f64::INFINITY,
    };
    // Unlike in xsf, replace an inaccurate result by fixed-point continuation where |1 - z| < 1, or
    // else leave that to the caller.
    let mut replace_or_leave = |mut estimate: Estimate| {
        if estimate.value == unpaired.value {
            estimate.error += coefficient_error();
        }
        if (1.0 - z).norm() < 1.0 {
            fixed_ode::replace_inaccurate(params, z, estimate)
        } else {
            recheck.error = estimate.relative_error();
            let mass = unpaired.cancellation / rounding * unpaired.value.norm();
            recheck.inverse_dd = SERIES_ROUNDOFF * f64::EPSILON * mass < estimate.value.norm();
            estimate.value
        }
    };
    // Unlike in xsf, try pole pairing when an unpaired sum is lossy.
    let pair = |x, y, a_minus_b| hyp2f1_transform2_near_integer(x, y, a_minus_b, c, z, complements);
    let paired = prefer_paired(unpaired, || pair((a, ca), (b, cb), a_minus_b));
    let mut series = paired.unwrap_or(unpaired);
    // Only the original series carries the early-stop or regrowth error.
    let mut kept_unpaired = paired.is_none();
    if euler {
        let euler_series = with_rounding(euler_connection(params, w, pow, [ga, gb], near));
        let euler_series = prefer_paired(euler_series, || pair((ca, a), (cb, b), -a_minus_b))
            .unwrap_or(euler_series);
        // A kept early 1/z sum has its own cancellation, not that of the terms past it.
        let cancellation = match end {
            SumEnd::Early(early, _) if kept_unpaired => early.cancellation,
            _ => series.cancellation,
        };
        if euler_series.cancellation < cancellation
            && let Some(euler_series) = times_euler_power(params, z, euler_series)
        {
            series = euler_series;
            kept_unpaired = false;
        }
    }
    // Unlike in xsf, try `mixed_connection` for negative upper parameters and c > 0, unless the
    // scaled sums retry a lost seed, or the caller's beta contour, which keeps any value within
    // twice its error, has a smaller error. Keep a lossy one for when the later retries fail.
    let tried = large < 0.0 && c > 0.0 && series.is_continued() && loss == [0.0; 2];
    let cancellation = series.cancellation;
    let endpoint = recheck.estimate;
    let mixed_sum = || {
        mixed_connection([small, large, c], z, w, near)
            .map(|(mixed, ratios)| (with_rounding(mixed), ratios))
            .filter(|(mixed, ..)| mixed.cancellation < cancellation)
            .filter(|&(mixed, ..)| endpoint.is_none_or(|e| Estimate::from(mixed).error < e.error))
    };
    // The sum refined by `mixed_dd` where requested. A resolved refinement is within one rounding.
    let refined = |(mixed, ratios): (Cancelled, Option<_>)| {
        let value = ratios.and_then(|ratios| mixed_dd([small, large, c].map(Dd::new), z, ratios));
        value.map_or(mixed, |value| Cancelled {
            value,
            cancellation: 1.0,
        })
    };
    // The seed norms of `mixed_connection` from the unpaired coefficients and powers
    let seeds = || {
        let [(g_small, p_small), (g_large, p_large)] = if a < b {
            [(ga, powers[0]), (gb, powers[1])]
        } else {
            [(gb, powers[1]), (ga, powers[0])]
        };
        let euler = (1.0 - w).norm().powf(c - small - large);
        [g_large.abs() * p_large.norm(), g_small.abs() * p_small.norm() * euler]
    };
    // Try a sum that would continue only as the fallback.
    let deferred = tried && mixed_continues([small, large, c], z, w, seeds(), false);
    // Unlike in xsf, use the shorter Pfaff series of the 1 - z connection where |1 - z| < 1 < Re z.
    if tried
        && !deferred
        && z.re > 1.0
        && (1.0 - z).norm() < 1.0
        && let Some(value) = cut::evaluate([small, large, c], z)
    {
        return value;
    }
    // Only then also defer a sum whose late peak turns off the real axis.
    let deferred = deferred
        || (tried && !z.is_real() && mixed_continues([small, large, c], z, w, seeds(), true));
    let mut mixed = (tried && !deferred).then(mixed_sum).flatten();
    // Unlike in xsf, outside the convergence disk of the 1 - z series, also refine a candidate for
    // continuation if it retains half the significand. Take the ratios only once, even on failure.
    if let Some((sum, ratios)) = &mut mixed
        && (!sum.is_continued() || (sum.is_accurate() && (1.0 - z).norm() >= 1.0))
    {
        let candidate = refined((*sum, ratios.take()));
        if !candidate.is_continued() {
            series = candidate;
            kept_unpaired = false;
        }
    }
    // Unlike in xsf, compare with a Pfaff transform in a negative upper parameter.
    let pfaff = pfaff::retry_negative_upper(params, z, series);
    kept_unpaired &= pfaff.is_none();
    let series = pfaff.unwrap_or(series);
    let estimate = match pfaff {
        Some(p) => p.into(),
        // For c < 0, allow a skip only within the existing continuation roundoff budget.
        None if c < 0.0 && !series.is_continued() => series.into(),
        // Unlike in xsf, keep the error of a sum past regrowing terms where no 1 - z check follows.
        None if c > 0.0 && regrowth_error > 0.0 && (1.0 - z).norm() >= 1.0 => Estimate {
            value: series.value,
            error: regrowth_error,
        },
        None => series.value.into(),
    };
    // Unlike in xsf, retry with Lopez-Temme where its tail is bounded, but not after regrowth.
    if z.re < 1.0
        && series.is_lossy()
        && regrowth_error == 0.0
        && let Some(value) = lopez_temme::retry(params, z, series.cancellation)
    {
        // Unlike in xsf, also sum a lossier connection again in double-double.
        let lossy = series.exceeds_endpoint_tolerance();
        recheck.retry = lossy.then_some(Retry::Connection);
        return value;
    }
    // Unlike in xsf, continue the Maclaurin series analytically if the 1/z series cancel.
    let continued = series
        .worth_continuing(z)
        .then(|| continuation::check(params, z, estimate))
        .flatten()
        .map(|f| match end {
            // Keep a well-conditioned earlier sum unless the continuation resolves the change.
            SumEnd::Early(early, _) if !early.is_lossy() => f.with_close_value(early.value),
            _ => f,
        });
    let (sum, kept) = if let Some(sum) = continued {
        kept_unpaired = false;
        (sum, series)
    } else if !euler
        // Unlike in xsf, compare with paired Euler including rounding of its power.
        && let Some(paired) = prefer_paired(series, || {
            let (paired, full) = pair((ca, a), (cb, b), -a_minus_b)?;
            let cancellation = full + ((1.0 - z).ln() * (c - a - b)).norm();
            let paired = Cancelled {
                cancellation,
                ..paired
            };
            Some((times_euler_power(params, z, paired)?, cancellation))
        })
    {
        kept_unpaired = false;
        (paired.into(), paired)
    } else {
        (series.into(), series)
    };
    // Unlike in xsf, also try the paired 1 - z series if the 1/z series cancel.
    let w = 1.0 - z;
    let retried = near_one::retry_near_balance(params, w, sum, series.cancellation, z.re > 1.0);
    let value = retried.value;
    let lip = on_cut_lip(w);
    // Unlike in xsf, let the sum before that retry gate the 1 - z check.
    if let Some(check) = inverse_offset_check(params, z, sum.value, kept, unpaired, &end) {
        let (retained, later) = if kept_unpaired {
            let error = Estimate::from(unpaired).error;
            match end {
                // Unlike in xsf, the later terms can change it by up to twice their roundoff.
                SumEnd::Early(early, _) => (Estimate::from(early).error, 2.0 * error),
                _ => (error + regrowth_error, 0.0),
            }
        } else {
            (sum.error, 0.0)
        };
        let retained = (value == sum.value).then_some(retained);
        let (chosen, errors) = select_connection(check, value, lip, retained);
        // Unlike in xsf, replace an inaccurate result by fixed-point continuation. A kept sum has
        // its own estimate.
        let own = (chosen == value).then(|| retained.map_or(retried.error, |bound| bound + later));
        let error = own.map_or(errors.norm(), |own| own.min(errors.norm()));
        let value = checks.select_parts(chosen, errors, false).value;
        return replace_or_leave(Estimate { value, error });
    }
    // Unlike in xsf, retry Taylor continuation (DLMF 15.10.1) with more terms when the retained
    // finite 1/z sum has lost half the significand and the preceding checks leave it unresolved.
    if euler
        && c > 0.0
        && value.is_finite()
        && value == kept.value
        && !kept.is_accurate()
        && let Some(retry) = continuation::retry_inverse(params, z, value)
    {
        return checks.select(retry).value;
    }
    // Unlike in xsf, compare the checked sum componentwise after the preceding retries.
    let smaller_power = if b > a { powers[1] } else { powers[0] };
    let norm = smaller_power.linf_norm();
    // In the small-parameter solution the alternating interval past its lower pole has
    // length c-large if c>large; in Euler's form its upper zero is only |small| from the pole.
    let cancels = !unpaired.is_usable() && small < 0.0 && c - large > -small;
    // The Euler power amplifies the large solution for Re z > 1/2 and negative balance.
    let lost = norm < f64::MIN_POSITIVE && z.re > 0.5 && c - large < small;
    let loss = lost.then(|| (DENORM_MIN / norm).min(1.0));
    if (lost || cancels)
        && (value == unpaired.value || (lost && value.is_nan() && unpaired.value.is_nan()))
        && let Some(check) = scaled_inverse([small, large, c], z, loss, value)
    {
        return checks.select(check.with_close_components(value)).value;
    }
    let unresolved = |v: C64| !kept.is_accurate() && (v == kept.value || v.is_nan());
    if unresolved(value)
        && let Some(retry) = hyp2f1_inverse_pfaff(small, large, c, z, value)
    {
        return retry.value;
    }
    // Unlike in xsf, retry a cancelled 1/z sum in fixed point to the right of one. Limit its cost
    // to parameters on a common grid and, off the cut, to the grid bits of one binary64 series.
    let on_grid = |x: f64| x > -f64::from(f64::MAX_EXP) && (x / f64::EPSILON).fract() == 0.0;
    let bits = if z.is_real() {
        f64::MAX_EXP
    } else {
        fixed_ode::DIGITS
    };
    if c < small
        && large < 0.0
        && z.re > 1.0
        && unresolved(value)
        && params.into_iter().all(on_grid)
        && let budget = HYP2F1_MAXITER as i32 * bits
        && let Some(f) = fixed_series::inverse(params.map(Dd::new), z, Some(budget))
    {
        return f.value;
    }
    // Unlike in xsf, check an inaccurate sum by continuation along a level curve unless a bounded
    // beta endpoint already checks it. Compare only after the upper recurrence can correct the sum.
    let mut check_level = |old| {
        if endpoint.is_none() && c > 0.0 && !z.is_real() {
            recheck.estimate = continuation::along_level([large, small, c], z, old);
        }
    };
    // Unlike in xsf, fall back to a lossy `mixed_connection` sum, which cancels less.
    if unresolved(value)
        && let Some(mixed) = mixed.or_else(|| deferred.then(mixed_sum).flatten())
    {
        let mixed = refined(mixed);
        check_level(mixed.into());
        return mixed.value;
    }
    let unscaled = value == unpaired.value;
    let error = retried.error + if unscaled { regrowth_error } else { 0.0 };
    // Unlike in xsf, retry the kept 1/z sum by Taylor continuation seeded near 1.
    // Re z > 1/2 keeps the ray from 1 at least sqrt(3)/2 from 0.
    if c < 0.0
        && z.re > 0.5
        && kept.is_continued()
        && value == kept.value
        && w.norm() >= 1.0
        && let Some(f) = continuation::from_one(params, z).filter(|f| f.error < error)
    {
        // Unlike in xsf, also check an inaccurate continuation.
        return replace_or_leave(checks.select(f));
    }
    let scaled = checks.select_parts(value, c64(error, error), unscaled);
    let value = scaled.value;
    // Unlike in xsf, flag the sum by a closer estimate of its error.
    let error = if w.norm() < 1.0 {
        error
    } else if value == unpaired.value && scaled.exceeds(CONFIRM_BAND) {
        scaled.error.min(unpaired_error())
    } else {
        scaled.error
    };
    // Unlike in xsf, check a lossy mixed-sign sum on the cut with the double-double Pfaff forms.
    let mixed = lip && small < 0.0 && 0.0 < c && c < large;
    if mixed && value == unpaired.value && kept.exceeds_endpoint_tolerance() {
        return pfaff_check(params, z)
            .filter(|s| !s.exceeds_endpoint_tolerance())
            .map_or(value, |s| s.keep_if_close(value));
    }
    // Unlike in xsf, retry a cancelled 1/z sum from the real axis if it survives the checks.
    let unresolved =
        c < 0.0 && unresolved(value) && Estimate { value, error }.exceeds(CONFIRM_BAND);
    if unresolved && let Some(f) = continuation::from_real(params, z, value) {
        return f;
    }
    // Unlike in xsf, replace an unresolved or inaccurate sum by fixed-point continuation.
    let error = if unresolved { f64::INFINITY } else { error };
    let estimate = Estimate { value, error };
    check_level(estimate);
    replace_or_leave(estimate)
}

/// Log modulus and argument in quarter turns of -z for the powers in DLMF 15.8.2.
fn inverse_polar(z: C64) -> (Dd, Dd) {
    polar_dd(Dd::new(-z.re), -z.im)
}

/// Log modulus and argument in quarter turns of x + i y, retaining the low part of x.
pub(super) fn polar_dd(x: Dd, y: impl Into<Dd>) -> (Dd, Dd) {
    let (ComplexDd(x, y), e) = power::frexp_dd(ComplexDd(x, y.into()));
    let log_r = 0.5 * ln_dd(x * x + y * y) + Dd::LN_2 * f64::from(e);
    (log_r, y.atan2(x) / Dd::FRAC_PI_2)
}

/// F(a, b; c; z) by the `form` in double-double, if its error estimate is small
#[cold]
pub(super) fn retry(params: [f64; 3], z: C64, form: Retry) -> Option<Estimate> {
    // The relative error estimate needs room for the low words of the parameters.
    let tiny = f64::MIN_POSITIVE / EPSILON_SQ;
    if params.into_iter().any(|p| p.abs() < tiny) {
        return None;
    }
    let args @ [a, b, c] = params.map(Dd::new);
    let x = ComplexDd(z.re.into(), z.im.into());
    let pfaff = || {
        let (inv, e) = scaled::inverse_argument(x.0 - 1.0, z.im);
        (x * inv).ldexp(e)
    };
    let (sum, p) = match form {
        Retry::Gauss => (gauss_series(args, x)?, Dd::ZERO),
        Retry::Euler => (gauss_series([c - a, c - b, c], x)?, c - a - b),
        Retry::PfaffA => (gauss_series([a, c - b, c], pfaff())?, -a),
        Retry::PfaffB => (gauss_series([b, c - a, c], pfaff())?, -b),
        Retry::Connection => retry_connection(args, z)?,
    };
    let power = power::one_minus_z_pow(z, p.hi) * power::one_minus_z_pow(z, p.lo);
    let value = (power * sum.normalized()).to_c64();
    let accurate = power::error(z, p.hi) < CONTINUED_ROUNDOFF;
    let error = CONTINUED_ROUNDOFF * value.norm();
    (accurate && value.norm().is_normal()).then_some(Estimate { value, error })
}

/// The Gauss series to output precision, as no second solution can cancel it
fn gauss_series(args: [Dd; 3], w: ComplexDd) -> Option<ScaledC64> {
    let w = power::frexp_dd(w);
    let ([sum, _], [error, _], exponent) =
        scaled::inverse_series_theta::<false, true>(args, w, ScaledC64::ONE, 0.0, f64::EPSILON)?;
    let mantissa = C64::from(sum);
    (error < CONTINUED_ROUNDOFF * mantissa.norm()).then_some(ScaledC64 { mantissa, exponent })
}

/// F(a, b; c; z) / (1 - z)^p by the connection at one or infinity, and p
fn retry_connection(args @ [a, b, c]: [Dd; 3], z: C64) -> Option<(ScaledC64, Dd)> {
    let w = 1.0 - z;
    if z.re >= 0.5 && w.norm() < 1.0 && z.norm() < 1.1 {
        let (f, error) = hyp2f1_at_offset([a, c - b, c], w)?;
        (error <= CONTINUED_ROUNDOFF).then_some((f.into(), Dd::ZERO))
    } else {
        // The terms of both 1/z series decay faster for c-a-b >= 0 (DLMF 15.8.1). Their tail bound
        // is infinite for |z| <= 1.
        let d = c - a - b;
        let (args, p) = if d < 0.0 {
            ([c - a, c - b, c], d)
        } else {
            (args, Dd::ZERO)
        };
        let f = direct_sum(args, z, CONTINUED_ROUNDOFF, |p, q| {
            scaled_gamma_ratio_dd([c, q - p], [q, c - p])
        })?;
        Some((f.into(), p))
    }
}

/// Try both scaled 1/z series with the coefficients and final addition in double-double.
#[cold]
pub(super) fn direct_dd(params: [f64; 3], z: C64) -> Option<C64> {
    let args @ [a, b, c] = params.map(Dd::new);
    if (b - a).is_integer() {
        return None;
    }
    direct_sum(args, z, f64::EPSILON, |p, q| scaled_gamma_ratio_dd([c, q - p], [q, c - p]))
}

/// log Γ(c) - log Γ(c-p) through c^-3 (DLMF 5.11.8). For (|p|+1)/c < sqrt(eps) the omitted terms
/// are O(|p| eps²), within the power roundoff in `connection_part_theta`.
fn ln_gamma_shift_large_c(p: Dd, c: Dd) -> Dd {
    let t = (p + 1.0) / c;
    p * (ln_dd(c) - t * ((2.0 * p + 1.0 + p * t) / c / 12.0 + 0.5))
}

/// The 1/z connection with the shifts c-a and c-b kept apart, or else `series::confluent`
pub(super) fn split_shifts(params @ [a, b, c]: [f64; 3], z: C64) -> Option<C64> {
    // Rounding c-p by e changes log Γ(c-p) by about e log c. Even with the exact difference,
    // subtracting the two double-double logs loses about c log(c) eps².
    let lost = two_sum(c, -a).1.abs().max(two_sum(c, -b).1.abs());
    let lossy = (lost + c * EPSILON_SQ) * c.ln() > CONTINUED_ROUNDOFF;
    let confluent = || confluent(params, z).map(|f| f.value);
    // The log gamma expansion needs small shifts.
    if lossy && a.abs().max(b.abs()) + 1.0 < SQRT_EPSILON * c {
        return paired_shifts(params, z).or_else(confluent);
    }
    // Unlike in xsf, expand about the confluent limit if a and b are both next to poles, or if the
    // shifts are lossy and the connection cancels like 1/d.
    let d = super::integer_distance(a - b);
    let near_poles = d >= HYP2F1_EPS && pole_rounding(a).min(pole_rounding(b)) >= SQRT_EPSILON;
    let cancels = lossy && d * CONTINUED_ROUNDOFF < f64::EPSILON;
    if near_poles || cancels {
        confluent()
    } else {
        None
    }
}

/// The 1/z connection without subtracting log gamma values of order c log c
fn paired_shifts(params: [f64; 3], z: C64) -> Option<C64> {
    let args @ [a, b, c] = params.map(Dd::new);
    if (a - b).is_integer() {
        limit::split_shifts(params, z)
    } else {
        direct_sum(args, z, CONTINUED_ROUNDOFF, |p, q| {
            Some(scaled_gamma_ratio_dd([q - p], [q])?.mul_exp(ln_gamma_shift_large_c(p, c)))
        })
    }
}

/// Both solutions at 1/z with each gamma ratio scaled together with its power.
fn direct_sum(
    [a, b, c]: [Dd; 3],
    z: C64,
    tol: f64,
    ratio: impl Fn(Dd, Dd) -> Option<Scaled>,
) -> Option<C64> {
    let w = scaled::inverse_argument(z.re.into(), z.im);
    let polar = inverse_polar(z);
    let part = |p: Dd, q: Dd| {
        let args = [p, p - c + 1.0, p - q + 1.0];
        // Only relax the tolerance when both error estimates survive underflow.
        connection_part(args, w, ratio(p, q)?, p, polar)
            .filter(|s| tol <= f64::EPSILON || s.error > 0.0)
    };
    resolved_dd(part(a, b)? + part(b, a)?, tol)
}

/// Accept a double-double connection only below the requested relative error.
fn resolved_dd(sum: Estimate<ComplexDd>, tol: f64) -> Option<C64> {
    let value = C64::from(sum.value);
    (value.is_finite() && sum.error < tol * value.norm()).then_some(value)
}

/// One Gauss series times its gamma coefficient and the power with exponent `-p`.
fn connection_part(
    args: [Dd; 3],
    w: (ComplexDd, i32),
    g: Scaled,
    p: Dd,
    polar: (Dd, Dd),
) -> Option<Estimate<ComplexDd>> {
    let [part, _] = connection_part_theta::<false, true>(args, w, g, p, polar)?;
    Some(part)
}

/// `connection_part` and, if `THETA`, its image under `θ = w d/dw`, with the binary64 tail of
/// `inverse_series_theta` if `LEAN`.
fn connection_part_theta<const THETA: bool, const LEAN: bool>(
    args: [Dd; 3],
    w: (ComplexDd, i32),
    g: Scaled,
    p: Dd,
    (log_r, turns): (Dd, Dd),
) -> Option<[Estimate<ComplexDd>; 2]> {
    let loss = 1.0 + g.l.hi.abs() + p.hi.abs() * (log_r.hi.abs() + PI);
    let rounding = g.err + EPSILON_SQ * loss;
    let ([sum, theta], [error, theta_error], shift) =
        scaled::inverse_series_theta::<THETA, LEAN>(args, w, ScaledC64::ONE, rounding, EPSILON_SQ)?;
    let (factor, scale, e) = power_factor(g, p, (log_r, turns));
    let exponent = shift + f64::from(e);
    let part = |sum: ComplexDd, error: f64| Estimate {
        value: (sum * factor).ldexp(exponent as i32),
        error: ldexp_sat(error * scale.hi.abs(), exponent),
    };
    // θ w^(-p) F = w^(-p) (θ F - p F)
    let theta = if THETA {
        part(theta + sum.scale(-p), theta_error + p.hi.abs() * error)
    } else {
        Estimate::default()
    };
    Some([part(sum, error), theta])
}

/// `g (-z)^(-p)` as `m 2^e`, with `m` in double-double, from the log modulus and quarter turns of
/// -z, and also the real scale `g |z|^(-p) 2^(-e)` of `m`
pub(super) fn power_factor(g: Scaled, p: Dd, (log_r, turns): (Dd, Dd)) -> (ComplexDd, Dd, i32) {
    // Combine the scales before rounding even when the power alone underflows.
    let (r, e) = split_exp(g.l - p * log_r, g.e);
    let scale = r.exp() * g.m;
    let (cos, sin) = reflection_cos_sin(-p * turns);
    (ComplexDd(scale * cos, scale * sin), scale, e)
}

/// F(a, b; c; 1 - t) and its relative error estimate given [a, c - b, c] (DLMF 15.8.4).
pub(crate) fn hyp2f1_at_offset(params @ [a, cb, c]: [Dd; 3], t: C64) -> Option<(C64, f64)> {
    let (b, d) = (c - cb, cb - a);
    // At integral d one of the gamma ratios has a pole.
    let g = scaled_gamma_ratio_dd([c, d], [c - a, cb])?;
    let h = scaled_gamma_ratio_dd([c, -d], [a, b])?;
    let [(f, error), _] = offset_terms::<false>(params, t, [g, h])?;
    Some((f.into(), error + f64::EPSILON))
}

/// The sum of both terms of DLMF 15.8.4 given [a, c - b, c] and their gamma coefficients, with the
/// relative error estimate of that double-double sum, and, if `THETA`, its image under `θ = t d/dt`
/// with an absolute error estimate.
pub(crate) fn offset_terms<const THETA: bool>(
    [a, cb, c]: [Dd; 3],
    t: C64,
    [g, h]: [Scaled; 2],
) -> Option<[(ComplexDd, f64); 2]> {
    let (b, d) = (c - cb, cb - a);
    let w = power::frexp_dd(ComplexDd(t.re.into(), t.im.into()));
    let part = |args, g, p, polar| connection_part_theta::<THETA, true>(args, w, g, p, polar);
    let first = part([a, b, 1.0 - d], g, Dd::ZERO, (Dd::ZERO, Dd::ZERO))?;
    let second = part([c - a, cb, d + 1.0], h, -d, inverse_polar(-t))?;
    let [sum, theta] = [0, 1].map(|i| first[i] + second[i]);
    let norm = C64::from(sum.value).norm();
    norm.is_normal()
        .then_some([(sum.value, sum.error / norm), (theta.value, theta.error)])
}

// Unlike in xsf, check an exhausted unpaired sum (even if retried) or a lossy kept sum with the
// 1 - z connection (DLMF 15.8.4) where |1 - z| < 1, and its Pfaff forms if the unpaired sum is
// exhausted or continued. Keep an overflow.
// On the cut lips, also check any sum, retrying the Pfaff forms as needed, part by part, and
// take each part of the check with a smaller estimated error than an unretried sum's.
fn inverse_offset_check(
    params @ [a, b, c]: [f64; 3],
    z: C64,
    value: C64,
    kept: Cancelled,
    unpaired: Cancelled,
    end: &SumEnd,
) -> Option<(Estimate, [f64; 2])> {
    let w = 1.0 - z;
    let lip = on_cut_lip(w);
    let exhausted = matches!(end, SumEnd::Exhausted);
    let kept_value = value == kept.value;
    if !((exhausted || lip || (kept.is_lossy() && kept_value)) && w.norm() < 1.0) {
        return None;
    }
    let pfaff = exhausted || lip || unpaired.is_continued();
    let inaccurate = kept_value && !kept.is_accurate();
    offset_connection::<false>(params, w, pfaff)
        .or_else(|| {
            // Unlike in xsf, retry a failed 1 - z check in double-double for a lossy 1/z sum.
            (a.max(b) < 0.0 && c < a.min(b) && inaccurate).then_some(())?;
            offset_connection::<true>(params, w, false)
        })
        .or_else(|| {
            // Unlike in xsf, retry an inaccurate 1/z sum with the paired 1 - z series or its
            // logarithmic limit (DLMF 15.8.10). Also retry a lossy kept sum near a nonzero
            // integer balance, or at exact zero balance with a, b < 0 and Re z <= 1.
            let d = Dd::new(c) - a - b;
            let m = d.hi.round();
            let zero = d == 0.0 && a < 0.0 && b < 0.0 && z.re <= 1.0;
            let lossy = (m != 0.0 || zero) && kept_value && kept.exceeds_endpoint_tolerance();
            (inaccurate || lossy).then_some(())?;
            let check = if m == 0.0 && d != m {
                near_one::paired_near_balance(a, b, c, w)
            } else {
                let kept = (!inaccurate && (d != m || zero)).then_some(value);
                near_one::near_integer_check(params, m, z, kept)
            }?;
            Some((check, [check.error; 2]))
        })
}

// Choose the whole connection or, on a lip, compare each component with the retained sum.
fn select_connection(
    (check, [re, im]): (Estimate, [f64; 2]),
    value: C64,
    lip: bool,
    retained: Option<f64>,
) -> (C64, C64) {
    // Unlike in xsf, prefer the 1 - z check when it has the smaller estimated error.
    let smaller = |error| retained.is_some_and(|bound| error < bound);
    let chosen = if !check.value.is_finite() || (!lip && smaller(check.error)) {
        check.value
    } else if lip {
        let pick = |old, new, error| {
            if smaller(error) {
                new
            } else {
                keep_close_component(old, new, error)
            }
        };
        c64(pick(value.re, check.value.re, re), pick(value.im, check.value.im, im))
    } else {
        check.keep_if_close(value)
    };
    let distance = chosen - check.value;
    let errors = c64(re + distance.re.abs(), im + distance.im.abs());
    (chosen, errors)
}

/// `series` times the power (1 - z)^(c - a - b) of the Euler transform, if both are normal
fn times_euler_power([a, b, c]: [f64; 3], z: C64, series: Cancelled) -> Option<Cancelled> {
    let prefactor = (1.0 - z).powf(c - a - b);
    let normal = prefactor.norm().is_normal() && series.value.norm().is_normal();
    normal.then(|| series.times(prefactor))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mixed_regrows_power_underflow() {
        // The parameters are in range, but (z - 1)^(c - p - q) = 1e-4^101.4 underflows.
        let args = [-100.3, -0.4, 0.7];
        let (z, w) = (1.0001, 1.0 / 1.0001);
        // Any bounds and term count do, as the guard returns first.
        let bounds = growth_bounds((mixed_series(args), w));
        let last = (CONTINUED_ROUNDOFF / f64::EPSILON).floor() as u32;
        assert!(!mixed_regrows(args, z, w, bounds, last));
    }
}
