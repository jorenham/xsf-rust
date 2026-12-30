//! Scaled 1/z solutions and componentwise error comparisons.

use super::super::estimate::CONTINUED_ROUNDOFF;
use super::super::gamma_ratio::scaled_gamma_ratio;
use super::super::near_one::{
    SeriesForm, negative_zero_balance, offset_series, offset_series_or_pfaff,
};
use super::super::power::{self, ScaledC64, ldexp_sat};
use super::super::series::{cancellation_norm, series_term_small, term_tail_bound};
use super::super::{C64, Estimate, HYP2F1_MAXITER, OUTWARD, SERIES_ROUNDOFF, c64};
use crate::consts::{EPSILON_SQ, SQRT_EPSILON};
use crate::ext::{fold_exp, scaled_gamma_ratio_dd};
use crate::utils::pow2;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::specfun::ComplexDd;
use crate::{cospi, sinpi};

/// The sum of the (value, sum of absolute terms, exponent) parts at the largest exponent of a
/// nonzero part, and the sum of the absolute bounds at that exponent
pub(crate) fn sum_scaled_parts(parts: [(C64, f64, f64); 2]) -> (ScaledC64, f64) {
    let exponent = parts
        .iter()
        .filter_map(|&(part, _, exponent)| (part != C64::ZERO).then_some(exponent))
        .reduce(f64::max)
        .unwrap_or(0.0);
    let [first, second] =
        parts.map(|(value, error, e)| Estimate { value, error }.ldexp(e - exponent));
    let Estimate {
        value: mantissa,
        error,
    } = first + second;
    (ScaledC64 { mantissa, exponent }, error)
}

// Unlike in xsf, check a lost 1/z power with its gamma coefficient at a common scale,
// or a cancelled connection with Euler's form of both inner series (DLMF 15.8.1).
#[cold]
pub(super) fn scaled_inverse(
    params: [f64; 3],
    z: C64,
    loss: Option<f64>,
    old: C64,
) -> Option<Estimate> {
    let [a, b, c] = params.map(Dd::new);
    let w = 1.0 / z;
    let part = |p: Dd, q: Dd, euler| {
        let (params, d) = if euler {
            ([1.0 - q, c - q, q - p], c - a - b)
        } else {
            ([p, p - c + 1.0, q - p], Dd::ZERO)
        };
        let common = power::one_minus_z_pow(w, d.hi) * ((1.0 - w).ln() * d.lo).exp();
        // Relative argument error in (1-w)^d is amplified by |d w/(1-w)|.
        let amplification = d.hi.abs() * w.norm() / (1.0 - w).norm();
        let gamma = fold_exp(scaled_gamma_ratio([c, q - p], [q, c - p])?);
        let power = power::scaled_pow(Dd::new(-z.re), -z.im, -p.hi) * common;
        let rounding = gamma.err + f64::EPSILON * (1.0 + p.hi.abs() + amplification);
        let s = offset_series::<false>(
            params,
            w,
            (gamma.m, rounding),
            power.mantissa,
            SeriesForm::Direct,
        )?;
        let mut s = s.ldexp(power.exponent + f64::from(gamma.e));
        s.error = SERIES_ROUNDOFF * s.error + f64::MIN_POSITIVE;
        Some(s)
    };
    let large = part(b, a, true)?;
    // Rounding the subnormal power perturbs this solution by at most loss times its norm.
    // The other series can take MAXITER updates at SERIES_ROUNDOFF eps each.
    // The budget is a near-agreement heuristic that omits cancellation in that series.
    let budget = (HYP2F1_MAXITER as f64 * SERIES_ROUNDOFF * f64::EPSILON) * old.min_component_abs();
    if loss.is_some_and(|loss| loss * large.value.norm() <= large.error + budget) {
        return None;
    }
    let sum = large + part(a, b, loss.is_none())?;
    // Keep half the significand in the norm after cancellation. For a lost power, cap each
    // component's estimated error at its magnitude times SQRT_EPSILON.
    (sum.accurate()
        && (loss.is_none() || sum.error <= SQRT_EPSILON * sum.value.min_component_abs()))
    .then_some(sum)
}

// Unlike in xsf, keep the low part of 1/z: (re + i im)^-1 at the binary exponent it returns.
pub(super) fn inverse_argument(re: Dd, im: f64) -> (ComplexDd, i32) {
    let (ComplexDd(x, y), n) = power::frexp_dd(ComplexDd(re, Dd::new(im)));
    let norm = x * x + y * y;
    (ComplexDd(x / norm, -y / norm), -n)
}

// Unlike in xsf, bound the tail of a double-double Gauss series. Past the lower pole, each ratio
// (k + x) / (k + y) varies monotonically from its value to one.
pub(super) fn inverse_tail_bound([a, b, c]: [f64; 3], radius: f64, k: u64, term: C64) -> f64 {
    let n = k as f64;
    if n + c <= 0.0 {
        term_tail_bound([a, b, c], radius, k, term)
    } else {
        let factor = |x: f64, y: f64| ((n + x) / (n + y)).abs().max(1.0);
        let ratio = (factor(a, c) * factor(b, 1.0)).min(factor(b, c) * factor(a, 1.0));
        let ratio = OUTWARD * radius * ratio;
        term.norm() * ratio / (1.0 - ratio).max(0.0)
    }
}

/// Gauss series (DLMF 15.2.1) in the requested precision, its absolute error and its exponent.
// Unlike in xsf, sum each 1/z series in double-double with separate term and sum exponents.
pub(super) fn inverse_series<T: From<ComplexDd>>(
    params: [Dd; 3],
    w: (ComplexDd, i32),
    seed: ScaledC64,
    seed_error: f64,
) -> Option<(T, f64, f64)> {
    let ([sum, _], [error, _], exponent) =
        inverse_series_theta::<false, false>(params, w, seed, seed_error, EPSILON_SQ)?;
    Some((sum.into(), error, exponent))
}

/// `inverse_series` and, if `THETA`, its image under `θ = w d/dw`, as `[sum, θ sum]` at the same
/// exponent with their absolute errors. If `LEAN`, the terms are binary64 once the remaining tail
/// is below one rounding of the sum, where their errors stay below that of double-double.
pub(super) fn inverse_series_theta<const THETA: bool, const LEAN: bool>(
    params: [Dd; 3],
    (w, we): (ComplexDd, i32),
    seed: ScaledC64,
    seed_error: f64,
    tolerance: f64,
) -> Option<([ComplexDd; 2], [f64; 2], f64)> {
    let radius = ldexp_sat(C64::from(w).norm(), f64::from(we));
    let args = params.map(f64::from);
    let mut term = ComplexDd(Dd::new(seed.mantissa.re), Dd::new(seed.mantissa.im));
    let (mut value, mut mass) = (ComplexDd::default(), 0.0);
    let (mut theta, mut theta_mass) = (ComplexDd::default(), 0.0);
    // the relative error of the binary64 terms, and the absolute errors they add to both sums
    let (mut lean, mut lean_errors) = (None::<f64>, [0.0; 2]);
    let (mut exponent, mut term_e) = (seed.exponent, seed.exponent);
    // If `LEAN`, rescale only the terms and step factors out of 2^±300: their products then lie
    // within 2^±600, so that their double-double low words, 2^-106 below, stay normal, and the sums
    // and masses, weighted by k < HYP2F1_MAXITER, stay finite.
    let range = pow2(-300)..=pow2(300);
    let (lean_steps, w_lean) = (LEAN && range.contains(&radius), w.ldexp(we));
    for k in 0..HYP2F1_MAXITER {
        if !lean_steps || !range.contains(&C64::from(term).linf_norm()) {
            let (mantissa, shift) = power::frexp_dd(term);
            (term, term_e) = (mantissa, term_e + f64::from(shift));
        }
        // (past an upper zero, the terms are zero, but their exponent can still grow)
        if term_e > exponent && C64::from(term) != C64::ZERO {
            let shift = exponent - term_e;
            value = value.ldexp(shift as i32);
            theta = theta.ldexp(shift as i32);
            [mass, theta_mass] = [mass, theta_mass].map(|m| ldexp_sat(m, shift));
            lean_errors = lean_errors.map(|e| ldexp_sat(e, shift));
            exponent = term_e;
        }
        let t = if term_e == exponent {
            term
        } else {
            term.ldexp((term_e - exponent) as i32)
        };
        value = value + t;
        let v = C64::from(value);
        let last = C64::from(t);
        mass += (k + 1) as f64 * cancellation_norm(last) + cancellation_norm(v);
        if THETA {
            // (one more rounding than the term)
            let kt = t.scale(k as f64);
            theta = theta + kt;
            theta_mass +=
                (k + 2) as f64 * cancellation_norm(C64::from(kt)) + cancellation_norm(theta.into());
        }
        if let Some(rel) = lean {
            let e = rel * last.norm();
            lean_errors[0] += e;
            lean_errors[1] += k as f64 * e;
        }
        // Unlike in xsf, stop at an exact upper zero before the lower pole.
        let tail = if params[0] == -(k as f64) && params[2] < params[0] {
            0.0
        } else if series_term_small(last.linf_norm(), v, f64::EPSILON) {
            inverse_tail_bound(args, radius, k, last)
        } else {
            f64::INFINITY
        };
        // Truncate at `tolerance`, or at output precision at the iteration limit.
        let tolerance = if k + 1 == HYP2F1_MAXITER {
            f64::EPSILON
        } else {
            tolerance
        };
        if tail <= tolerance * v.linf_norm() {
            let error = seed_error * v.norm() + SERIES_ROUNDOFF * EPSILON_SQ * mass + tail;
            // The tail bound is |t| r / (1 - r) for a ratio bound r of the later terms, so that
            // those of θ sum to at most (k + 1 / (1 - r)) times it.
            let theta_tail = if tail > 0.0 {
                tail * (k as f64 + 1.0 + tail / last.norm())
            } else {
                0.0
            };
            let theta_error = seed_error * C64::from(theta).norm()
                + SERIES_ROUNDOFF * EPSILON_SQ * theta_mass
                + theta_tail;
            let errors = [error, theta_error];
            let errors = [0, 1].map(|i| errors[i] + lean_errors[i]);
            return Some(([value, theta], errors, exponent));
        }
        let k = k as f64;
        if lean_steps
            && lean.is_none()
            && tail <= f64::EPSILON * v.linf_norm()
            && v.norm() >= f64::MIN_POSITIVE / EPSILON_SQ
        {
            // (the rounding of the term)
            lean = Some(0.0);
        }
        if let Some(rel) = lean.as_mut() {
            // (adding k in double-double, as near a lower pole)
            let [a, b, c] = params.map(|v| (v + k).hi);
            let ratio = (a * b) / (c * (k + 1.0));
            if range.contains(&(ratio.abs() * radius)) {
                let step = C64::from(term) * (C64::from(w_lean) * ratio);
                term = ComplexDd(step.re.into(), step.im.into());
                *rel += SERIES_ROUNDOFF * f64::EPSILON;
                continue;
            }
        } else if lean_steps {
            let [a, b, c] = params.map(|v| v + k);
            let ratio = (a * b) / (c * (k + 1.0));
            if range.contains(&(ratio.hi.abs() * radius)) {
                term = term * ComplexDd(ratio * w_lean.0, ratio * w_lean.1);
                continue;
            }
        }
        let [(a, i), (b, j), (c, l)] = params.map(|v| (v + k).frexp());
        let ratio = (a * b) / (c * (k + 1.0));
        term = term * ComplexDd(ratio * w.0, ratio * w.1);
        term_e += f64::from(i + j - l + we);
    }
    None
}

/// The 1/z connection at the binary exponent of its larger solution, its absolute error estimate,
/// the rounding loss of an unscaled sum at that exponent, and whether it replaces only a finite
/// component outside its interval
#[derive(Clone, Copy)]
struct InverseEstimate {
    value: ScaledC64,
    error: f64,
    lost: f64,
    exclusive: bool,
}

impl InverseEstimate {
    /// The sum of both solutions, each as its value, absolute error estimate and exponent, and the
    /// relative rounding `loss` of each in an unscaled sum
    fn sum(parts: [(C64, f64, f64); 2], loss: [f64; 2], exclusive: bool) -> Option<Self> {
        let (value, roundoff) = sum_scaled_parts(parts);
        let error = roundoff + f64::EPSILON * value.mantissa.norm();
        let lost = (0..2)
            .map(|i| {
                let (part, _, exponent) = parts[i];
                ldexp_sat(part.norm() * loss[i], exponent - value.exponent)
            })
            .sum();
        let sum = Self {
            value,
            error,
            lost,
            exclusive,
        };
        (value.mantissa.is_finite() && error.is_finite()).then_some(sum)
    }

    /// Componentwise, the sum where it resolves the component with an error estimate at most
    /// that of `old`, plus the rounding loss where `old` is the `unscaled` sum, and whether it
    /// replaced each component
    fn select(self, old: C64, errors: C64, unscaled: [bool; 2]) -> (C64, [bool; 2]) {
        let e = self.value.exponent;
        let accurate = self.error <= SQRT_EPSILON * self.value.mantissa.norm();
        let select = |m: f64, fallback: f64, err: f64, unscaled: bool| {
            let err = ldexp_sat(err, -e) + if unscaled { self.lost } else { 0.0 };
            let v = ldexp_sat(m, e);
            // The endpoints of the interval, rounded outward
            let upper = ldexp_sat((m.abs() + self.error).next_up(), e);
            // Unlike in xsf, compare absolute errors even when a finite result crosses zero.
            let resolved = if v.is_finite() {
                let separated = if fallback.is_finite() && err.is_finite() {
                    let excludes = |x: f64| (m - x).abs() > self.error;
                    // When the interval covers both zero and the finite fallback, it
                    // cannot resolve the smaller component, including subnormal ulps.
                    excludes(ldexp_sat(fallback, -e)) || (!self.exclusive && excludes(0.0))
                } else {
                    // Replace an infinity only if the entire interval rounds to finite values.
                    fallback.is_nan() || upper.is_finite()
                };
                // Keep half the significand normwise, unless the entire interval rounds to zero.
                (accurate && separated) || upper == 0.0
            } else {
                m.abs() > self.error
                    && ldexp_sat((m.abs() - self.error).next_down(), e).is_infinite()
            };
            let take = resolved && (!fallback.is_finite() || self.error <= err);
            (if take { v } else { fallback }, take)
        };
        let m = self.value.mantissa;
        let (re, take_re) = select(m.re, old.re, errors.re, unscaled[0]);
        let (im, take_im) = select(m.im, old.im, errors.im, unscaled[1]);
        (c64(re, im), [take_re, take_im])
    }

    /// `select`, with the errors of the selected components, and whether each is still `unscaled`
    fn refine(self, old: C64, errors: C64, unscaled: [bool; 2]) -> (C64, C64, [bool; 2]) {
        let (value, [re, im]) = self.select(old, errors, unscaled);
        let own = ldexp_sat(self.error, self.value.exponent);
        let error = |taken, old| if taken { own } else { old };
        let unscaled = [unscaled[0] && !re, unscaled[1] && !im];
        (value, c64(error(re, errors.re), error(im, errors.im)), unscaled)
    }
}

impl From<Estimate> for InverseEstimate {
    fn from(estimate: Estimate) -> Self {
        Self {
            value: estimate.value.into(),
            error: estimate.error,
            lost: 0.0,
            exclusive: false,
        }
    }
}

// Unlike in xsf, evaluate both connection coefficients before rounding into binary64.
#[cold]
fn scaled_inverse_sum<const PFAFF_ONLY: bool>(
    [a, b, c]: [f64; 3],
    z: C64,
    loss: [f64; 2],
    signed_dd: bool,
) -> Option<InverseEstimate> {
    // Unlike in xsf, take the upper lip of the cut as the conjugate of the lower one, also where a
    // component cancels to zero.
    if z.is_real() && z.re > 1.0 && z.im.is_sign_positive() {
        let mut lower = scaled_inverse_sum::<PFAFF_ONLY>([a, b, c], z.conj(), loss, signed_dd)?;
        lower.value.mantissa = lower.value.mantissa.conj();
        return Some(lower);
    }
    let [a, b, c] = [a, b, c].map(Dd::new);
    let w = inverse_argument(Dd::new(z.re), z.im);
    let unscaled = w.0.ldexp(w.1);
    let wh = C64::from(unscaled);
    // Unlike in xsf, also take Pfaff's transformations (DLMF 15.8.1) in
    // w / (w - 1) = 1 / (1 - z), where they converge.
    let u = ((1.0 - z).norm() > 1.0).then(|| inverse_argument(Dd::ONE - z.re, -z.im));
    let part = |p: Dd, q: Dd| {
        // Unlike in xsf, take the signed double-double Gamma ratio if `signed_dd`.
        let gamma = if signed_dd {
            scaled_gamma_ratio_dd([c, q - p], [q, c - p])
        } else {
            scaled_gamma_ratio([c, q - p], [q, c - p])
        };
        let gamma = fold_exp(gamma?);
        // Unlike in xsf, exact half-integral phases have a zero component on the cut.
        let power = if z.is_real() && z.re > 0.0 {
            power::scaled_pow(Dd::new(z.re), 0.0, -p.hi)
                * c64(cospi(p.hi), sinpi(p.hi) * z.im.signum())
        } else {
            power::scaled_pow(Dd::new(-z.re), -z.im, -p.hi)
        };
        let seed = ScaledC64 {
            mantissa: power.mantissa * gamma.m,
            exponent: power.exponent + f64::from(gamma.e),
        }
        .normalized();
        let error = gamma.err + SERIES_ROUNDOFF * f64::EPSILON;
        // Unlike in xsf, keep the low parts of 1/z and of d in the power (1 - 1/z)^d.
        let transformed = |d: Dd| {
            let low =
                (1.0 - wh).ln() * d.lo - c64(unscaled.0.lo, unscaled.1.lo) / (1.0 - wh) * d.hi;
            (seed * power::one_minus_z_pow(wh, d.hi) * low.exp()).normalized()
        };
        let (upper, lower) = (p - c + 1.0, p - q + 1.0);
        let power_error = error + SERIES_ROUNDOFF * f64::EPSILON;
        let forms_pfaff = [([p, c - q, lower], -p), ([1.0 - q, upper, lower], -upper)];
        // Unlike in xsf, for a < 0 < b near the unit circle pair b with c - a. The other series
        // pairs 1 - b with 1 + a - c and terminates for integral b.
        if PFAFF_ONLY {
            let (params, d) = forms_pfaff[usize::from(p < q)];
            return Some([inverse_series(params, u?, transformed(d), power_error), None]);
        }
        let direct = inverse_series([p, upper, lower], w, seed, error);
        // Unlike in xsf, also take Euler's transformation (DLMF 15.8.1), with the rounding of
        // its power.
        let euler = inverse_series([1.0 - q, c - q, lower], w, transformed(c - p - q), power_error);
        let forms = offset_series_or_pfaff::<false>(
            [p, upper, q - p],
            wh,
            (1.0, error),
            seed.mantissa,
            true,
        )
        .map(|s| (s.value, s.error, seed.exponent));
        let pfaff = u.map(|u| {
            forms_pfaff.map(|(params, d)| inverse_series(params, u, transformed(d), power_error))
        });
        // Take the double-double form with the smallest absolute error.
        let dd = [direct, euler]
            .into_iter()
            .chain(pfaff.into_iter().flatten())
            .flatten()
            .min_by(|x, y| x.1.total_cmp(&ldexp_sat(y.1, y.2 - x.2)));
        Some([dd, forms])
    };
    // Unlike in xsf, sum the series of both solutions in double-double, or both in binary64 at
    // the same rounded 1/z, add them in binary64 at a common scale, and take the sum with the
    // smaller error estimate. The binary64 series estimate one rounding per term update, so their
    // sum replaces only a finite component outside its interval.
    let [first, second] = [part(a, b)?, part(b, a)?];
    (0..2)
        .filter_map(|k| InverseEstimate::sum([first[k]?, second[k]?], loss, k == 1))
        .min_by(|x, y| {
            let shift = y.value.exponent - x.value.exponent;
            x.error.total_cmp(&ldexp_sat(y.error, shift))
        })
}

/// The 1/z connection through its convergent Pfaff form alone, if its estimated error is small
pub(in super::super) fn pfaff_check(params: [f64; 3], z: C64) -> Option<Estimate> {
    let sum = scaled_inverse_sum::<true>(params, z, [0.0; 2], true)?;
    let (value, error) = (sum.value.mantissa, sum.error);
    let check = Estimate { value, error }.ldexp(sum.value.exponent);
    check.accurate().then_some(check)
}

// Scaled alternatives computed when either seed or its recurrence lost precision.
pub(super) struct ScaledInverseSums {
    params: [f64; 3],
    z: C64,
    loss: [f64; 2],
    whole: Option<Estimate>,
    parts: Option<InverseEstimate>,
}

impl ScaledInverseSums {
    pub(super) fn new(params @ [a, b, c]: [f64; 3], z: C64, loss: [f64; 2], old: C64) -> Self {
        // Unlike in xsf, if a seed loses precision out of range, prefer a more accurate scaled sum
        // componentwise: first the whole checked sum, then both solutions at a common scale.
        let (whole, parts) = if loss == [0.0; 2] {
            (None, None)
        } else {
            (
                scaled_inverse([a.min(b), a.max(b), c], z, None, old),
                scaled_inverse_sum::<false>(params, z, loss, true),
            )
        };
        Self {
            params,
            z,
            loss,
            whole,
            parts,
        }
    }

    pub(super) fn select(&self, old: Estimate) -> Estimate {
        self.select_parts(old.value, c64(old.error, old.error), false)
    }

    pub(super) fn select_parts(&self, old: C64, errors: C64, unscaled: bool) -> Estimate {
        // Unlike in xsf, check a lossy retained 1/z sum against the scaled sum at zero balance.
        let lossy = unscaled && errors.re > CONTINUED_ROUNDOFF * old.norm();
        let retry = lossy && self.loss == [0.0; 2] && self.z.re <= 1.0;
        let (old, errors, unscaled) = self.whole.map_or((old, errors, [unscaled; 2]), |s| {
            InverseEstimate::from(s).refine(old, errors, [unscaled; 2])
        });
        let pick = |s: Option<InverseEstimate>| {
            let (value, errors, _) =
                s.map_or((old, errors, unscaled), |s| s.refine(old, errors, unscaled));
            let error = errors.linf_norm();
            Estimate { value, error }
        };
        let (params, z) = (self.params, self.z);
        if retry && negative_zero_balance(params) && (1.0 - z).norm() < 1.0 {
            return pick(scaled_inverse_sum::<false>(params, z, self.loss, true));
        }
        let scaled = pick(self.parts);
        // Unlike in xsf, keep a component that the binary64 Gamma ratio resolves.
        if scaled.value.is_nan() && self.loss != [0.0; 2] {
            let other = pick(scaled_inverse_sum::<false>(self.params, self.z, self.loss, false));
            let fill = |v: f64, o: f64| if v.is_nan() { o } else { v };
            let (v, o) = (scaled.value, other.value);
            let value = c64(fill(v.re, o.re), fill(v.im, o.im));
            Estimate { value, ..other }
        } else {
            scaled
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utils::pow2;

    #[test]
    fn inverse_estimate_select() {
        let sum = |mantissa: C64, exponent: f64, error: f64| InverseEstimate {
            value: ScaledC64 { mantissa, exponent },
            error,
            lost: 0.0,
            exclusive: false,
        };
        let select =
            |sum: InverseEstimate, old: C64, errors: C64| sum.select(old, errors, [false; 2]).0;
        let (nan, inf) = (c64(f64::NAN, f64::NAN), c64(f64::INFINITY, f64::INFINITY));
        let value = c64(1.0, 0.5);
        // NaN stays unless the sum keeps half the significand.
        assert!(select(sum(value, 0.0, 2.0 * SQRT_EPSILON), nan, inf).is_nan());
        assert_eq!(select(sum(value, 0.0, f64::EPSILON), nan, inf), value);
        // A finite value with a smaller error estimate stays.
        let old = c64(1.0 + f64::EPSILON, 0.5);
        assert_eq!(select(sum(value, 0.0, f64::EPSILON), old, C64::ZERO), old);
        // An `exclusive` sum keeps a finite value in its interval.
        let wide = sum(value, 0.0, 2.0 * f64::EPSILON);
        let exclusive = InverseEstimate {
            exclusive: true,
            ..wide
        };
        assert_eq!(select(exclusive, old, C64::ONE), old);
        assert_eq!(select(wide, old, C64::ONE), value);
        // A component whose interval covers both zero and the finite value stays.
        let old = c64(1.5, f64::EPSILON / 2.0);
        let crossing = sum(c64(1.0, -f64::EPSILON / 4.0), 0.0, f64::EPSILON);
        assert_eq!(select(crossing, old, C64::ONE), c64(1.0, old.im));
        // An infinite component stays unless its entire interval is finite.
        let large = sum(c64(2.0 - f64::EPSILON, 1.5), 1023.0, f64::EPSILON);
        assert_eq!(select(large, inf, inf), c64(f64::INFINITY, 1.5 * pow2(1023)));
        // An interval that rounds to zero or overflows entirely resolves its component.
        assert_eq!(select(sum(value, -1200.0, 1.0), nan, inf), C64::ZERO);
        assert_eq!(select(sum(value, 1100.0, 0.25), nan, inf), inf);
        // The upper endpoint 2^-1075 (1 + 2^-53) rounds up to the least subnormal.
        let tie = sum(c64(0.25, 0.25), -1075.0, 0.75_f64.next_up());
        assert!(select(tie, nan, inf).is_nan());
    }
}
