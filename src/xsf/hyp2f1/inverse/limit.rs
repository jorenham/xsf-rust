//! The logarithmic 1/z limit and paired series for nearly integral a − b.

use super::super::continuation::hyp2f1_continuation_estimate;
use super::super::estimate::{Cancelled, Estimate, cancellation};
use super::super::gamma_ratio::{four_gammas, gamma_ratio};
use super::super::near_one::{
    hyp2f1_near_balance_retry, hyp2f1_transform1_limit_dd, hyp2f1_transform1_offset, small_balance,
};
use super::super::paired::{hyp2f1_paired, paired_log_ratio};
use super::super::power::{ScaledC64, ldexp_sat};
use super::super::series::{
    hypergeometric_series_generator, series_eval, series_eval_finite, weighted,
};
use super::super::{HYP2F1_EPS, HYP2F1_MAXITER, power};
use super::hyp2f1_inverse_pfaff;
use super::scaled::sum_scaled_parts;
use crate::digamma;
use crate::utils::neg_one_pow;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::poch;

fn hyp2f1_transform2_limit_series_generator(
    a: f64,
    b: f64,
    c: f64,
    m: f64,
    factor: f64,
    z: C64,
) -> impl FnMut() -> C64 {
    /* 1/z transform in limit as a - b approaches a non-negative integer m. (Can swap a and b to
     * handle the m a negative integer case. */
    let mut d1 = digamma(1.0);
    let mut d2 = digamma(1.0 + m);
    let mut d3 = digamma(a);
    let mut d4 = digamma(c - a);
    let log_neg_z = (-z).ln();
    // Unlike in xsf, start from the caller's factor, which includes the gammas of the prefactor.
    let mut factor = c64(factor, 0.0);
    let mut k: u64 = 0;
    move || {
        let term = (d1 + d2 - d3 - d4 + log_neg_z) * factor;
        let k_ = k as f64;
        // Use digamma(x + 1) = digamma(x) + 1/x
        d1 += 1.0 / (1.0 + k_); // d1 = digamma(1 + k)
        d2 += 1.0 / (1.0 + m + k_); // d2 = digamma(1 + m + k)
        let ak = a + k_;
        // Unlike in xsf, restart d3 = digamma(a + k) when a + k is within 1/2 of its pole at 0, as
        // the recurrence keeps the rounding error of 1/(a + k) in every later term.
        d3 = if (-0.5..0.5).contains(&ak) {
            digamma(ak + 1.0)
        } else {
            d3 + 1.0 / ak
        };
        let s = c - a - k_ - 1.0;
        d4 -= 1.0 / s; // d4 = digamma(c - a - k)
        // Unlike in xsf, take 1 - c + b + m as 1 - c + a, so that the zero of the factor cancels
        // the pole of d4 exactly.
        let f = -(b + m + k_) * s / ((k + 1) as f64 * (m + k_ + 1.0));
        factor *= f / z;
        k += 1;
        term
    }
}

fn hyp2f1_transform2_limit_series_cminus_a_int_generator(
    a: f64,
    b: f64,
    c: f64,
    m: f64,
    n: f64,
    scaled_factor: Option<ScaledC64>,
    z: C64,
) -> impl FnMut() -> C64 {
    /* 1/z transform in limit as a - b approaches a non-negative integer m, and c - a approaches
     * a positive integer n. */
    let mut d1 = digamma(1.0);
    let mut d2 = digamma(1.0 + m);
    let mut d3 = digamma(a);
    let mut d4 = digamma(n);
    let log_neg_z = (-z).ln();
    // Unlike in xsf, if scaled, start with the gamma prefactor relative to its scale.
    let mut factor = scaled_factor.map_or(C64::ONE, |scale| scale.mantissa);
    let mut k: u64 = 0;
    move || {
        let k_ = k as f64;
        if k_ < n {
            let term = (d1 + d2 - d3 - d4 + log_neg_z) * factor;
            // Use digamma(x + 1) = digamma(x) + 1/x
            d1 += 1.0 / (1.0 + k_); // d1 = digamma(1 + k)
            d2 += 1.0 / (1.0 + m + k_); // d2 = digamma(1 + m + k)
            d3 += 1.0 / (a + k_); // d3 = digamma(a + k)
            d4 -= 1.0 / (n - k_ - 1.0); // d4 = digamma(c - a - k)
            let f = (b + m + k_) * (1.0 - c + b + m + k_) / ((k + 1) as f64 * (m + k_ + 1.0));
            factor *= f / z;
            k += 1;
            return term;
        }
        if k_ == n {
            /* When c - a approaches a positive integer and k_ >= c - a = n then
             * poch(1 - c + b + m + k) = poch(1 - c + a + k) = approaches zero and
             * digamma(c - a - k) approaches a pole. However we can use the limit
             * digamma(-n + epsilon) / gamma(-n + epsilon) -> (-1)**(n + 1) * (n+1)! as epsilon -> 0
             * to continue the series.
             *
             * poch(1 - c + b, m + k) = gamma(1 - c + b + m + k)/gamma(1 - c + b)
             *
             * If a - b is an integer and c - a is an integer, then a and b must both be integers, so assume
             * a and b are integers and take the limit as c approaches an integer.
             *
             * gamma(1 - c + epsilon + a + k)/gamma(1 - c - epsilon + b) =
             * (gamma(c + epsilon - b) / gamma(c + epsilon - a - k)) *
             * (sin(pi * (c + epsilon - b)) / sin(pi * (c + epsilon - a - k))) (reflection principle)
             *
             * In the limit as epsilon goes to zero, the ratio of sines will approach
             * (-1)**(a - b + k) = (-1)**(m + k)
             *
             * We may then replace
             *
             * poch(1 - c - epsilon + b, m + k)*digamma(c + epsilon - a - k)
             *
             * with
             *
             * (-1)**(a - b + k)*gamma(c + epsilon - b) * digamma(c + epsilon - a - k) / gamma(c + epsilon - a - k)
             *
             * and taking the limit epsilon -> 0 gives
             *
             * (-1)**(a - b + k) * gamma(c - b) * (-1)**(k + a - c + 1)(k + a - c)!
             * = (-1)**(c - b - 1)*Gamma(k + a - c + 1)
             */
            // Only a - b and c - a need to be integers, so a = b may be fractional.
            let f = if let Some(scale) = scaled_factor {
                // Unlike in xsf, include the gamma prefactor relative to the scale.
                let gammas = gamma_ratio([c.into()], [a.into(), (c - b).into()]);
                (-1.0_f64).powf(m + n)
                    * crate::binom(c - 1.0, b - 1.0)
                    * poch(c - a + 1.0, m - 1.0)
                    * ldexp_sat(gammas.mantissa.re, gammas.exponent - scale.exponent)
            } else {
                // (-1)^n (a)_n / (n n!) = (-1)^n binom(c-1, n) / n, since m = 0 and c = a + n.
                neg_one_pow(n) * crate::binom(c - 1.0, n) / n
            };
            factor = f / z.powf(k_);
        }
        let term = factor;
        let f = (b + m + k_) * (k_ + a - c + 1.0) / ((k + 1) as f64 * (m + k_ + 1.0));
        factor *= f / z;
        k += 1;
        term
    }
}

fn hyp2f1_transform2_limit_finite_part_generator(
    b: f64,
    c: f64,
    m: f64,
    z: C64,
) -> impl FnMut() -> C64 {
    /* Initial finite sum in limit as a - b approaches a non-negative integer m. The limiting series
     * for the 1 - z transform also has an initial finite sum, but it is a standard hypergeometric
     * series. */
    // Unlike in xsf, start from 1, as the caller includes Γ(m) / Γ(c - b).
    let mut term = C64::ONE;
    let mut k: u64 = 0;
    move || {
        let output = term;
        let k_ = k as f64;
        term = term * (b + k_) * (c - b - k_ - 1.0) / ((k + 1) as f64 * (m - k_ - 1.0)) / z;
        k += 1;
        output
    }
}

fn unscaled_inverse_limit(a: f64, b: f64, c: f64, n: f64, z: C64) -> bool {
    // a = b > 0 and an integer c - a = n > 0. For |z| >= 1.1, the terms stay
    // below 2^(n-1) * 11^a < 2^(4c), and z^n must stay finite.
    a == b
        && a > 0.0
        && n > 0.0
        && n == n.round()
        && c - n == a
        && (4.0 * c).max(n * z.l1_norm().log2()) < f64::from(f64::MAX_EXP - 1)
}

/// The result, and its estimated cancellation as in `series_eval_cancellation`
fn hyp2f1_transform2_limiting_case(a: f64, b: f64, c: f64, m: f64, z: C64) -> (ScaledC64, f64) {
    /* 1 / z transform in limiting case where a - b approaches a non-negative integer m. Negative integer case
     * can be handled by swapping a and b. */
    // Unlike in xsf, take each ratio of gammas, including those of the first term of the series,
    // as one, as its factors can overflow or underflow alone. The second uses
    // (1 - x)_m / Γ(x) = (-1)^m / Γ(x - m) for x = c - b, so it is 0 at a pole of
    // Γ(x - m), not 0 times infinity.
    //
    // (x is c - b rounded as in xsf, which in the Euler transform is the original a up to
    // rounding.)
    let (a_dd, b_dd, c_dd, cb) = (Dd::new(a), Dd::new(b), Dd::new(c), Dd::new(c - b));
    let series_generator1 = hyp2f1_transform2_limit_finite_part_generator(b, c, m, z);
    // Unlike in xsf, also return the estimated cancellation, with the norm of the k-th term of
    // each sum weighted by k, as each step of its recurrence rounds.
    let (mut finite_abs, mut series_abs) = (0.0, 0.0);
    // Unlike in xsf, keep a separate scale for each power and ratio, and for each part, as they
    // can underflow or overflow alone.
    let finite_factor = power::neg_z_pow(z, -b) * gamma_ratio([c_dd, m.into()], [a_dd, cb]);
    let finite_sum = series_eval_finite(weighted(series_generator1, &mut finite_abs), m as u64);
    let finite = finite_factor.mantissa * finite_sum;
    let n = c - a;
    let n_int = n.round();
    // Unlike in xsf, require an integer c - a (in binary64), so that the switch at k == n occurs.
    let n_is_integer = n == n_int;
    // Unlike in xsf, take x - m as c - a for c - a below 1/2 and not an integer, so that a zero of
    // 1 / Γ(c - a) cancels the pole of digamma(c - a) exactly.
    let x_m = if n < 0.5 && !n_is_integer {
        Dd::new(n)
    } else {
        cb - m
    };
    let mut factor = gamma_ratio([c_dd, b_dd + m], [a_dd, b_dd, x_m, (m + 1.0).into()]);
    factor.mantissa *= neg_one_pow(m);
    let series = if n_is_integer {
        let unscaled = unscaled_inverse_limit(a, b, c, n, z);
        let scale = (!unscaled).then_some(factor);
        let g = hyp2f1_transform2_limit_series_cminus_a_int_generator(a, b, c, m, n, scale, z);
        let sum = series_eval(weighted(g, &mut series_abs));
        if unscaled {
            series_abs *= factor.mantissa.re.abs();
            sum * factor.mantissa.re
        } else {
            sum
        }
    } else {
        let g = hyp2f1_transform2_limit_series_generator(a, b, c, m, factor.mantissa.re, z);
        series_eval(weighted(g, &mut series_abs))
    };
    let prefactor = power::neg_z_pow(z, -a);
    sum_scaled_parts([
        (finite, finite_factor.mantissa.norm() * finite_abs, finite_factor.exponent),
        (
            prefactor.mantissa * series,
            prefactor.mantissa.norm() * series_abs,
            prefactor.exponent + factor.exponent,
        ),
    ])
}

/// The offset of a - b from an integer below which `hyp2f1_inverse` pairs the two 1/z series,
/// whose poles cancel between them: an empirical cutoff, beyond which the pairing was measured
/// to be less accurate
pub(super) const TRANSFORM2_POLE_OFFSET: f64 = 1.0 / 1024.0;

/// The 1/z series (DLMF 15.8.2) for a - b near an integer m, uniformly in the offset, and its
/// estimated cancellation as in `series_eval_cancellation`, without and with the rounding of the
/// powers of -z (which the unpaired estimate omits too), where that is accurate
//
// With a = b + m + d, the k-th term of the first series is paired with the (k + m)-th term of
// the second, whose poles in d cancel. With p = b + m, their sum is -Γ(c) Γ(-m-d) /
// (Γ(b) Γ(c-a)) (-z)^(-a) times the sum of `hyp2f1_paired` for p, p - c + 1, w = 1/z,
// log_power = -d log(-z) and log_ratio = log(Γ(1+m+d) Γ(p) Γ(c-a) / (m! Γ(1-d)
// Γ(a) Γ(c-a+d))).
//
// Each parameter is passed with its complement to c, and a - b exactly, so that for the Euler
// transform c - (c - a) does not lose a tiny a, as in `hyp2f1_transform2_euler_generator`.
pub(super) fn hyp2f1_transform2_near_integer(
    (a, ca): (f64, f64),
    (b, cb): (f64, f64),
    a_minus_b: Dd,
    c: f64,
    z: C64,
) -> Option<(Cancelled, f64)> {
    let ((a, ca), (b, cb), a_minus_b) = if a_minus_b < 0.0 {
        ((b, cb), (a, ca), -a_minus_b)
    } else {
        ((a, ca), (b, cb), a_minus_b)
    };
    let m = f64::from(a_minus_b).round();
    let d = f64::from(a_minus_b - m);
    // Not if the first series terminates, which the pairing divides by, or if c - b is an integer
    // of at most m, where the second series stops before its poles or vanishes, and those of the
    // first cancel in its gamma ratio.
    let terminates = ca > 0.0 && ca.fract() == 0.0;
    let stops = cb.fract() == 0.0 && cb <= m;
    if d.abs() >= TRANSFORM2_POLE_OFFSET || m > HYP2F1_MAXITER as f64 || terminates || stops {
        return None;
    }
    let w = 1.0 / z;
    let p = b + m;
    let log_ratio = || paired_log_ratio(m, d, p, ca);
    // Γ(-m-d) / Γ(b) = (-1)^m (b)_m / (1+d)_m Γ(-d) / Γ(p), a balanced ratio.
    let rising = neg_one_pow(m) * (poch(b, m) / poch(1.0 + d, m));
    let prefactor = (-z).powf(-a) * (rising * -four_gammas(c, -d, p, ca));
    let log_z = (-z).ln();
    let log_power = log_z * -d;
    // (1 - (c - b) keeps the exact zero of the second series if c - b is an integer)
    let tail =
        hyp2f1_paired((p, 1.0 - cb + m), m, d, w, log_ratio, log_power, (prefactor, 0.0), None)?
            .series;
    // The pairing rebuilds a, 1 - (c - a) and c - b - m from d, with its rounding error.
    let rebuilt = a.abs().min((1.0 - ca).abs()).min((cb - m).abs());
    let tail = Cancelled {
        // (from zero like the unpaired series, so that a zero imaginary part is +0)
        value: C64::ZERO + tail.value,
        cancellation: tail.cancellation.max(d.abs() / rebuilt),
    };
    if m == 0.0 {
        return Some((tail, tail.cancellation));
    }
    // The first m terms of the second series.
    let mut terms = hypergeometric_series_generator(b, 1.0 - cb, 1.0 - f64::from(a_minus_b), w);
    let (head, head_abs) = (0..m as u64)
        .map(|_| terms())
        .fold((C64::ZERO, 0.0), |(sum, abs), term| (sum + term, abs + term.norm()));
    let factor = (-z).powf(-b) * four_gammas(c, f64::from(a_minus_b), a, cb);
    let value = factor * head + tail.value;
    let abs_sum = factor.norm() * head_abs + tail.value.norm() * tail.cancellation;
    // (-z)^(-b) and (-z)^(-a) lose about |b log(-z)| and |a log(-z)| to rounding.
    let powers =
        (factor * head).norm() * (b * log_z).norm() + tail.value.norm() * (a * log_z).norm();
    let series = Cancelled {
        value,
        cancellation: cancellation(abs_sum, value),
    };
    Some((series, cancellation(abs_sum + powers, value)))
}

/// The factor by which the paired 1/z series must cancel less than the unpaired ones to be used,
/// as their estimates are rough: an empirical choice
const TRANSFORM2_PAIRED_MARGIN: f64 = 1.25;

/// If the `unpaired` sum loses more than HYP2F1_EPS, the `paired` sum and its full cancellation
/// if its comparable one is clearly less and keeps some digits
pub(super) fn hyp2f1_transform2_pick(
    unpaired: Cancelled,
    paired: impl FnOnce() -> Option<(Cancelled, f64)>,
) -> Option<Cancelled> {
    unpaired
        .is_lossy()
        .then(paired)
        .flatten()
        .filter(|(paired, _)| {
            let lost = paired.cancellation;
            TRANSFORM2_PAIRED_MARGIN * lost < unpaired.cancellation && lost * f64::EPSILON < 1.0
        })
        .map(|(paired, full)| Cancelled {
            cancellation: full,
            ..paired
        })
}

/// `hyp2f1_transform2_limiting_case` of the Euler transform (DLMF 15.8.1), times its power.
/// None unless (if `exact`) c - (c - a) and c - (c - b) round-trip to a and b, and both the result
/// before the power and the product are nonzero and finite
fn hyp2f1_inverse_euler_limit(
    a: f64,
    b: f64,
    c: f64,
    m: f64,
    z: C64,
    exact: bool,
) -> Option<Cancelled> {
    // (only if c - (c - a) and c - (c - b) are exact when `exact`, and b is an integer or not
    // near one)
    let b_near_int = b != b.round() && (b - b.round()).abs() < HYP2F1_EPS;
    if exact && (c - (c - a) != a || c - (c - b) != b) || b_near_int {
        return None;
    }
    let (result, lost) = hyp2f1_transform2_limiting_case(c - b, c - a, c, m, z);
    // Unlike in xsf, multiply by the power with a separate scale, as it can underflow or
    // overflow alone. (The result before it must be in range, as elsewhere the Euler form
    // tends to be less accurate.) Its degree is rounded, so correct it to first order.
    let degree = Dd::new(c) - a - b;
    let rounding = 1.0 + degree.lo * (1.0 - z).ln();
    let value = (power::one_minus_z_pow(z, degree.hi) * result * rounding).to_c64();
    let in_range = |x: C64| x.norm().is_finite() && x != C64::ZERO;
    let cancelled = Cancelled {
        value,
        cancellation: lost,
    };
    (in_range(result.to_c64()) && in_range(value)).then_some(cancelled)
}

/// `hyp2f1_inverse` for a - b near an integer, from the limit of the 1/z transform, also on the
/// Euler transform if `euler`
pub(super) fn hyp2f1_inverse_limit(a: f64, b: f64, c: f64, z: C64, euler: bool) -> C64 {
    let (a, b) = if b > a { (b, a) } else { (a, b) };
    let m = (a - b).round();
    let euler_limit = if euler {
        hyp2f1_inverse_euler_limit(a, b, c, m, z, true)
    } else {
        None
    };
    // Unlike in xsf, if the Euler result is not used or loses more than HYP2F1_EPS to
    // cancellation, use the one that cancels less, or NaN if that overflows or is not usable
    // (unless it is zero, as if it underflows).
    let best = euler_limit.filter(|l| !l.is_lossy()).unwrap_or_else(|| {
        let (result, lost) = hyp2f1_transform2_limiting_case(a, b, c, m, z);
        let limit = Cancelled {
            value: result.to_c64(),
            cancellation: lost,
        };
        euler_limit
            .filter(|l| l.cancellation < lost)
            .unwrap_or(limit)
    });
    let usable = best.value == C64::ZERO || best.is_usable();
    let result = if best.value.norm().is_finite() && usable {
        best.value
    } else {
        C64::NAN
    };
    // Unlike in xsf, continue the Maclaurin series analytically if the limit is NaN or lossy and
    // the continuation is more accurate.
    // (For the Pfaff transform with Re z >= 1, lossy means above CONTINUED_ROUNDOFF instead.)
    let estimate = Estimate {
        value: result,
        error: f64::EPSILON * best.cancellation * result.norm(),
    };
    let lossy = result.is_nan() || best.is_lossy();
    let continued = (result.is_nan() || best.worth_continuing(z))
        .then(|| hyp2f1_continuation_estimate(a, b, c, z, estimate))
        .flatten();
    let selected = continued.unwrap_or_else(|| {
        // Unlike in xsf, if that fails, use the Euler form even if it does not reduce a and b:
        // for a NaN limit if usable, else if not lossy.
        // For the unscaled limit, also if it loses fewer digits.
        if euler || !lossy {
            return estimate;
        }
        // Heuristic loss of the extra Euler power (1 - z)^(c - a - b).
        let unscaled = unscaled_inverse_limit(a, b, c, c - a, z);
        let power_loss = if unscaled { (c - a - b).abs() } else { 0.0 };
        if unscaled && !result.is_nan() && best.cancellation <= 1.0 + power_loss {
            return estimate;
        }
        hyp2f1_inverse_euler_limit(a, b, c, m, z, true)
            .filter(|l| {
                l.is_usable()
                    && (result.is_nan()
                        || ((!l.is_lossy() || (unscaled && best.is_continued()))
                            && l.cancellation + power_loss < best.cancellation))
            })
            .map_or(estimate, Estimate::from)
    });
    let (value, accurate) = (selected.value, selected.accurate());
    // Unlike in xsf, recover an unusable or inaccurate 1/z limit, or one on the cut whose imaginary
    // part (which can cancel there) is unresolved, with the convergent 1 - z connection, or its
    // logarithmic limit at an exact nonzero integer balance.
    let w = 1.0 - z;
    let unresolved = z.im == 0.0 && !(value.im.abs() > selected.error);
    if (!accurate || unresolved && a < 0.0 && c < 0.0 && z.re > 1.0)
        && w.norm() < 1.0
        && let Some(check) = hyp2f1_transform1_offset::<true>([a, b, c], w, false).or_else(|| {
            let d = Dd::new(c) - a - b;
            let m = d.hi.round();
            (m != 0.0 && d == m).then(|| hyp2f1_transform1_limit_dd([a, b, c], m, z))?
        })
    {
        // Keep the real part of the limit where its estimate is more accurate.
        let keep = !value.re.is_nan() && check.value.re.is_finite() && selected.error < check.error;
        let re = if keep { value.re } else { check.value.re };
        return c64(re, check.value.im);
    }
    // Unlike in xsf, retry an inaccurate limit with the Euler limit even if c - a or c - b rounds.
    let (value, cancellation) = if !accurate
        && let Some(retry) = hyp2f1_inverse_euler_limit(a, b, c, m, z, false)
        && retry.is_accurate()
    {
        (retry.value, retry.cancellation)
    } else {
        (value, best.cancellation)
    };
    // Unlike in xsf, retry the logarithmic series at exact balance to the right of one.
    let try_limit = z.re > 1.0;
    if try_limit && c == a + b && small_balance(a, b, c) == Some(0.0) {
        let cancellation = if value.is_finite() {
            cancellation
        } else {
            f64::INFINITY
        };
        hyp2f1_near_balance_retry(a, b, c, w, value.into(), cancellation, try_limit).value
    } else if !accurate && (value == result || value.is_nan()) {
        hyp2f1_inverse_pfaff(b, a, c, z, value).map_or(value, |v| v.value)
    } else {
        value
    }
}
