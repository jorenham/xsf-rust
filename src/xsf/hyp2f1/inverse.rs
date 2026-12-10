//! The connection at 1/z (DLMF 15.8.2).

use super::continuation::{hyp2f1_continuation_estimate, hyp2f1_inverse_continuation};
use super::estimate::{Cancelled, Estimate, keep_close_component};
use super::gamma_ratio::four_gammas;
use super::inverse_limit::{
    TRANSFORM2_POLE_OFFSET, hyp2f1_inverse_limit, hyp2f1_transform2_near_integer,
    hyp2f1_transform2_pick,
};
use super::inverse_scaled::{InverseEstimate, scaled_inverse, scaled_inverse_sum};
use super::lopez_temme::hyp2f1_lopez_temme_retry;
use super::near_one::{
    hyp2f1_near_balance_retry, hyp2f1_transform1_offset_parts, offset_series, on_cut_lip,
};
use super::pfaff::hyp2f1_pfaff_negative_retry;
use super::power::{inverse_rounding_loss, ldexp_sat};
use super::series::{
    HALF_EXPONENT_RANGE, SumEnd, hypergeometric_series_generator, scaled_series_generator,
    series_eval_pairs,
};
use super::{HYP2F1_EPS, SERIES_ROUNDOFF, power};
use crate::utils::{DENORM_MIN, SQRT_EPSILON};
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::complex::prepare_cpow;
use core::iter;

fn hyp2f1_transform2_generator(
    a: f64,
    b: f64,
    c: f64,
    w: C64,
    [factor1, factor2]: [C64; 2],
    underflow: &mut bool,
    visited: &mut u32,
) -> impl FnMut() -> (C64, C64) {
    /* 1/z transformation of standard series.*/
    let mut generator1 = hypergeometric_series_generator(a, a - c + 1.0, a - b + 1.0, w);
    let mut generator2 = hypergeometric_series_generator(b, b - c + 1.0, b - a + 1.0, w);
    // Unlike in xsf, the terms of both series are returned apart, for `series_eval_pairs`, and
    // whether the max norm of either fell below half the exponent range, or is NaN, is kept,
    // as is the number of terms.
    move || {
        *visited += 1;
        let (term1, term2) = (generator1(), generator2());
        let in_range = |term: C64| term.linf_norm() >= HALF_EXPONENT_RANGE.start;
        *underflow |= !(in_range(term1) && in_range(term2));
        (factor1 * term1, factor2 * term2)
    }
}

/// `hyp2f1_transform2_generator` for `(c - a, c - b, c)`, but without `c - (c - a)` losing `a` if tiny
fn hyp2f1_transform2_euler_generator(
    a: f64,
    b: f64,
    c: f64,
    w: C64,
    [factor1, factor2]: [C64; 2],
) -> impl FnMut() -> (C64, C64) {
    let mut generator1 = hypergeometric_series_generator(c - a, 1.0 - a, b - a + 1.0, w);
    let mut generator2 = hypergeometric_series_generator(c - b, 1.0 - b, a - b + 1.0, w);
    // (the terms of both series apart, for `series_eval_pairs`)
    move || (factor1 * generator1(), factor2 * generator2())
}

// Unlike in xsf, retry a lossy 1/z sum with a scaled Pfaff series (DLMF 15.8.1).
#[cold]
pub(super) fn hyp2f1_inverse_pfaff(a: f64, b: f64, c: f64, z: C64, old: C64) -> Option<Estimate> {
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
        false,
        false,
    )?;
    let (re, im) = (sum.value.re.abs(), sum.value.im.abs());
    let component = if z.is_real() { re } else { re.min(im) };
    // Allow one subnormal ulp, compared before the scaled error is rounded.
    let tolerance = (SQRT_EPSILON * component).max(ldexp_sat(DENORM_MIN, -power.exponent));
    (sum.error.is_finite() && sum.error > 0.0 && sum.error <= tolerance).then_some(())?;
    let scale = |x| ldexp_sat(x, power.exponent);
    let mut value = c64(scale(sum.value.re), scale(sum.value.im));
    // With 0 < a < c and a tiny tilt, the beta integrand fixes the lost imaginary sign.
    if im == 0.0 && a < c && !z.is_real() && power::below_tilt(b, z.im, 1.0 - z.re) {
        value.im = value.im.copysign(z.im);
    }
    let error = scale(sum.error);
    value.is_finite().then(|| {
        let chosen = c64(
            keep_close_component(old.re, value.re, error),
            keep_close_component(old.im, value.im, error),
        );
        Estimate { value, error }.with_value(chosen)
    })
}

pub(super) fn hyp2f1_inverse(a: f64, b: f64, c: f64, z: C64, z_abs: f64) -> C64 {
    // Unlike in xsf (scipy/xsf#387), also try the 1/z series of Euler if it reduces both upper
    // parameters.
    let euler = c - a < a && c - b < b;
    if (a - b - (a - b).round()).abs() < HYP2F1_EPS {
        return hyp2f1_inverse_limit(a, b, c, z, euler);
    }
    // Unlike in xsf, count both term norms when a is near b.
    let near = (a - b).abs() < TRANSFORM2_POLE_OFFSET;
    let pow = prepare_cpow(-z, Some(z_abs));
    let w = 1.0 / z;
    let regrowth = ([[a, a - c + 1.0, a - b + 1.0], [b, b - c + 1.0, b - a + 1.0]], w.norm());
    let (ca, cb) = (c - a, c - b);
    let ga = four_gammas(c, b - a, b, ca);
    let gb = four_gammas(c, a - b, a, cb);
    let powers = [pow(-a), pow(-b)];
    let factors = [powers[0] * ga, powers[1] * gb];
    let mut underflow = false;
    let mut visited = 0;
    let g = hyp2f1_transform2_generator(a, b, c, w, factors, &mut underflow, &mut visited);
    let mut sum = series_eval_pairs(g, near, Some(regrowth));
    // Unlike in xsf, resum with a separate scale for terms that underflow, as they can grow again.
    if underflow {
        let [mut first, mut second] =
            [0, 1].map(|i| scaled_series_generator::<true, _, _>(regrowth.0[i], w, factors[i]));
        sum = series_eval_pairs(|| (first(), second()), near, Some(regrowth));
    }
    // Unlike in xsf, where the recurrence may have left the exponent range, also count the
    // rounding of its visited terms and their products with the seed.
    let in_range = |f: &C64| HALF_EXPONENT_RANGE.contains(&f.linf_norm());
    let suspect = underflow
        || !sum.0.value.is_finite()
        || matches!(sum.2, SumEnd::Exhausted)
        || !factors.iter().all(in_range);
    let checked = if suspect { visited } else { 0 };
    // The relative rounding loss of each solution from its coefficient, power and seed
    // (c - a and c - b are not nonpositive integers here)
    let loss = [0, 1].map(|i| {
        let sizes = [[ga, gb][i].abs(), powers[i].linf_norm(), factors[i].linf_norm()];
        let seed: f64 = sizes.map(inverse_rounding_loss).iter().sum();
        let [p, q, r] = regrowth.0[i];
        let terms = iter::repeat_with(hypergeometric_series_generator(p, q, r, w));
        let recurrence: f64 = terms
            .take(checked as usize)
            .map(|t| {
                inverse_rounding_loss(t.linf_norm())
                    + inverse_rounding_loss((factors[i] * t).linf_norm())
            })
            .sum();
        (seed + recurrence).min(1.0)
    });
    // Unlike in xsf, if a seed loses precision out of range, prefer a more accurate scaled sum
    // componentwise: first the whole checked sum, then both solutions at a common scale.
    let (whole, scaled) = if loss == [0.0; 2] {
        (None, None)
    } else {
        (
            scaled_inverse([a.min(b), a.max(b), c], z, None, sum.0.value),
            scaled_inverse_sum([a, b, c], z, loss, true),
        )
    };
    let select_parts = |old: Estimate, errors: C64, unscaled: bool| {
        let (old, errors, unscaled) = whole.map_or((old.value, errors, [unscaled; 2]), |s| {
            let whole = InverseEstimate::from(s);
            let (value, taken) = whole.select(old.value, errors, [unscaled; 2]);
            let error = |taken, error| if taken { s.error } else { error };
            let errors = c64(error(taken[0], errors.re), error(taken[1], errors.im));
            (value, errors, taken.map(|taken| unscaled && !taken))
        });
        let pick =
            |s: Option<InverseEstimate>| s.map_or(old, |s| s.select(old, errors, unscaled).0);
        let value = pick(scaled);
        // Unlike in xsf, keep a component that the binary64 Gamma ratio resolves.
        if value.is_nan() && loss != [0.0; 2] {
            let other = pick(scaled_inverse_sum([a, b, c], z, loss, false));
            let fill = |v: f64, o: f64| if v.is_nan() { o } else { v };
            c64(fill(value.re, other.re), fill(value.im, other.im))
        } else {
            value
        }
    };
    let select = |old: Estimate| select_parts(old, c64(old.error, old.error), false);
    let (unpaired, regrowth_error, end) = sum;
    // Unlike in xsf, try pole pairing when the unpaired sum is lossy.
    let paired = hyp2f1_transform2_pick(unpaired, || {
        hyp2f1_transform2_near_integer((a, c - a), (b, c - b), Dd::new(a) - b, c, z)
    });
    let mut series = paired.unwrap_or(unpaired);
    // The estimated error of the unpaired sum, or of the earlier one it kept, while it is retained
    let mut unpaired_error = paired.is_none().then(|| match end {
        SumEnd::Early(early) => Estimate::from(early).error,
        _ => Estimate::from(unpaired).error + regrowth_error,
    });
    let euler_paired = || hyp2f1_transform2_near_integer((ca, a), (cb, b), Dd::new(b) - a, c, z);
    if euler {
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
        let g = hyp2f1_transform2_euler_generator(a, b, c, w, factors);
        let regrowth = ([[ca, 1.0 - a, b - a + 1.0], [cb, 1.0 - b, a - b + 1.0]], w.norm());
        let euler_series = series_eval_pairs(g, near, Some(regrowth)).0;
        let euler_series =
            hyp2f1_transform2_pick(euler_series, euler_paired).unwrap_or(euler_series);
        if euler_series.cancellation < series.cancellation
            && let Some(euler_series) = times_euler_power(a, b, c, z, euler_series)
        {
            series = euler_series;
            unpaired_error = None;
        }
    }
    // Unlike in xsf, compare with a Pfaff transform in a negative upper parameter.
    let pfaff = hyp2f1_pfaff_negative_retry(a, b, c, z, series);
    unpaired_error = unpaired_error.filter(|_| pfaff.is_none());
    let (series, estimate) = match pfaff {
        Some(p) => (p, p.into()),
        // For c < 0, allow a skip only within the existing continuation roundoff budget.
        None if c < 0.0 && !series.is_continued() => (series, series.into()),
        // Unlike in xsf, keep the error of a sum past regrowing terms where no 1 - z check follows.
        None if c > 0.0 && regrowth_error > 0.0 && (1.0 - z).norm() >= 1.0 => (
            series,
            Estimate {
                value: series.value,
                error: regrowth_error,
            },
        ),
        None => (series, series.value.into()),
    };
    // Unlike in xsf, retry with Lopez-Temme where its tail is bounded, but not after regrowth.
    if z.re < 1.0
        && series.is_lossy()
        && regrowth_error == 0.0
        && let Some(value) = hyp2f1_lopez_temme_retry(a, b, c, z, series.cancellation)
    {
        return value.value;
    }
    // Unlike in xsf, continue the Maclaurin series analytically if the 1/z series cancel.
    let (sum, kept) = if series.is_lossy() {
        let continued = series
            .worth_continuing(z)
            .then(|| hyp2f1_continuation_estimate(a, b, c, z, estimate))
            .flatten()
            .map(|f| match end {
                // Keep a well-conditioned earlier sum unless the continuation resolves the change.
                SumEnd::Early(early) if !early.is_lossy() => {
                    let value = f.keep_if_close(early.value);
                    Estimate {
                        value,
                        error: f.error + (f.value - value).norm(),
                    }
                },
                _ => f,
            });
        match continued {
            Some(sum) => {
                unpaired_error = None;
                (sum, series)
            },
            None if euler => (series.into(), series),
            None => {
                // Unlike in xsf, compare with paired Euler including rounding of its power.
                let paired = hyp2f1_transform2_pick(series, || {
                    let (paired, full) = euler_paired()?;
                    let cancellation = full + ((1.0 - z).ln() * (c - a - b)).norm();
                    let paired = Cancelled {
                        cancellation,
                        ..paired
                    };
                    Some((times_euler_power(a, b, c, z, paired)?, cancellation))
                });
                unpaired_error = unpaired_error.filter(|_| paired.is_none());
                let kept = paired.unwrap_or(series);
                (kept.into(), kept)
            },
        }
    } else {
        (series.into(), series)
    };
    // Unlike in xsf, also try the paired 1 - z series if the 1/z series cancel.
    let w = 1.0 - z;
    let retried = hyp2f1_near_balance_retry(a, b, c, w, sum, series.cancellation, z.re > 1.0);
    let value = retried.value;
    // Unlike in xsf, check an exhausted unpaired sum (even if retried) or a lossy kept sum with the
    // 1 - z connection (DLMF 15.8.4) where |1 - z| < 1, and its Pfaff forms if the unpaired sum is
    // exhausted or continued. Keep an overflow.
    // On the cut lips, also check any sum, retrying the Pfaff forms as needed, part by part, and
    // take each part of the check with a smaller estimated error than an unretried sum's.
    let exhausted = matches!(end, SumEnd::Exhausted);
    let lip = on_cut_lip(w);
    let pfaff = exhausted || lip || unpaired.is_continued();
    let (small, large) = (a.min(b), a.max(b));
    let check = ((exhausted || lip || (kept.is_lossy() && value == kept.value)) && w.norm() < 1.0)
        .then(|| {
            hyp2f1_transform1_offset_parts::<false>([a, b, c], w, pfaff).or_else(|| {
                // Unlike in xsf, retry a failed 1 - z check in double-double for a lossy 1/z sum.
                (large < 0.0 && c < small && value == kept.value && !kept.is_accurate())
                    .then_some(())?;
                hyp2f1_transform1_offset_parts::<true>([a, b, c], w, false)
            })
        })
        .flatten();
    // Unlike in xsf, retry Taylor continuation (DLMF 15.10.1) with more terms when the retained
    // finite 1/z sum has lost half the significand and the preceding checks leave it unresolved.
    if check.is_none()
        && euler
        && c > 0.0
        && value.is_finite()
        && value == kept.value
        && !kept.is_accurate()
        && let Some(retry) = hyp2f1_inverse_continuation(a, b, c, z, value)
    {
        return select(retry);
    }
    if let Some((check, [re, im])) = check {
        // Unlike in xsf, prefer the 1 - z check when it has the smaller estimated error.
        let retained = unpaired_error.unwrap_or(sum.error);
        let smaller = |error| value == sum.value && error < retained;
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
        return select_parts(check.with_value(chosen), errors, false);
    }
    // Unlike in xsf, compare the checked sum componentwise after the preceding retries.
    let norm = powers[usize::from(b > a)].linf_norm();
    // In the small-parameter solution the alternating interval past its lower pole has
    // length c-large if c>large; in Euler's form its upper zero is only |small| from the pole.
    let cancels = !unpaired.is_usable() && small < 0.0 && c - large > -small;
    // The Euler power amplifies the large solution for Re z > 1/2 and negative balance.
    let lost = norm < f64::MIN_POSITIVE && z.re > 0.5 && c - large < small;
    let loss = lost.then(|| (f64::from_bits(1) / norm).min(1.0));
    if (lost || cancels)
        && (value == unpaired.value || (lost && value.is_nan() && unpaired.value.is_nan()))
        && let Some(check) = scaled_inverse([small, large, c], z, loss, value)
    {
        return select(check.with_value(c64(
            keep_close_component(value.re, check.value.re, check.error),
            keep_close_component(value.im, check.value.im, check.error),
        )));
    }
    if !kept.is_accurate()
        && (value == kept.value || value.is_nan())
        && let Some(retry) = hyp2f1_inverse_pfaff(small, large, c, z, value)
    {
        return retry.value;
    }
    let unscaled = value == unpaired.value;
    let error = retried.error + if unscaled { regrowth_error } else { 0.0 };
    let old = Estimate {
        value,
        error: retried.error + regrowth_error,
    };
    select_parts(old, c64(error, error), unscaled)
}

/// `series` times the power (1 - z)^(c - a - b) of the Euler transform, if both are normal
fn times_euler_power(a: f64, b: f64, c: f64, z: C64, series: Cancelled) -> Option<Cancelled> {
    let prefactor = (1.0 - z).powf(c - a - b);
    let normal = prefactor.norm().is_normal() && series.value.norm().is_normal();
    normal.then(|| Cancelled {
        value: prefactor * series.value,
        ..series
    })
}
