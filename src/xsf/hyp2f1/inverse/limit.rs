//! The logarithmic 1/z limit and paired series for nearly integral a − b.

use core::cell::LazyCell;
use core::f64::consts::PI;

use super::super::estimate::{CONTINUED_ROUNDOFF, cancellation};
use super::super::gamma_ratio::{four_gammas, gamma_ratio};
use super::super::near_one::{self, offset_connection, small_balance};
use super::super::paired::{hyp2f1_paired, paired_log_ratio};
use super::super::power::{self, ScaledC64};
use super::super::series::{
    hypergeometric_series_generator, series_eval, series_eval_finite, series_eval_settled, weighted,
};
use super::super::{C64, Cancelled, Estimate, HYP2F1_MAXITER, c64, continuation};
use super::scaled::sum_scaled_parts;
use super::{hyp2f1_inverse_pfaff, ln_gamma_shift_large_c};
use crate::utils::neg_one_pow;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::poch;
use crate::xsf::digamma_plain;

/// The upper parameters a = b + m of a limit and their distances c - a and c - b to the lower one
//
// Unlike in xsf, keep the rounding errors, which matter next to a pole.
#[derive(Clone, Copy)]
struct LimitParams {
    a: Dd,
    b: Dd,
    ca: Dd,
    cb: Dd,
}

impl LimitParams {
    /// Those of F(a, b; c; z), with a or b rounded to an integer difference m
    fn new([a, b, c]: [f64; 3], m: f64) -> Self {
        let (keep_a, keep_b) = ((Dd::new(a), Dd::new(a) - m), (Dd::new(b) + m, Dd::new(b)));
        // (keep the smaller one, unless that moves c - a onto a pole)
        let (small, large) = if a.abs() < b.abs() {
            (keep_a, keep_b)
        } else {
            (keep_b, keep_a)
        };
        let ca = Dd::new(c) - small.0;
        let (a, b) = if ca.is_integer() && ca <= 0.0 {
            large
        } else {
            small
        };
        Self {
            a,
            b,
            ca: Dd::new(c) - a,
            cb: Dd::new(c) - b,
        }
    }

    /// Those of its Euler transform (DLMF 15.8.1)
    fn euler(self) -> Self {
        Self {
            a: self.cb,
            b: self.ca,
            ca: self.b,
            cb: self.a,
        }
    }
}

/// p + k, also accurate near zero
fn shift(p: Dd, k: f64) -> f64 {
    p.hi + k + p.lo
}

/// ψ(x), also near its poles
fn digamma_dd(x: Dd) -> f64 {
    if x.hi < 0.5 && x.lo != 0.0 {
        // (DLMF 5.5.4)
        let distance = f64::from(x - x.hi.round());
        digamma_plain(f64::from(1.0 - x)) - PI / (PI * distance).tan()
    } else {
        digamma_plain(x.hi)
    }
}

/// (-z)^(-p)
fn neg_z_pow_recip(z: C64, p: Dd) -> ScaledC64 {
    let power = power::neg_z_pow(z, -p.hi);
    if p.lo == 0.0 {
        power
    } else {
        power * (1.0 - (-z).ln() * p.lo)
    }
}

fn hyp2f1_transform2_limit_series_generator(
    LimitParams { a, ca, .. }: LimitParams,
    m: f64,
    factor: f64,
    z: C64,
    (log_neg_z, mut d4): (C64, f64),
) -> impl FnMut() -> C64 {
    let [mut d1, mut d2] = [1.0, 1.0 + m].map(digamma_plain);
    let mut d3 = digamma_dd(a);
    // Unlike in xsf, start from the caller's factor, which includes the gammas of the prefactor.
    let mut factor = c64(factor, 0.0);
    let mut k = 0.0;
    move || {
        let term = (d1 + d2 - d3 - d4 + log_neg_z) * factor;
        d1 += 1.0 / (1.0 + k); // d1 = digamma(1 + k)
        d2 += 1.0 / (1.0 + m + k); // d2 = digamma(1 + m + k)
        let ak = shift(a, k);
        // Unlike in xsf, restart d3 = digamma(a + k) when a + k is within 1/2 of its pole at 0, as
        // the recurrence keeps the rounding error of 1/(a + k) in every later term.
        d3 = if (-0.5..0.5).contains(&ak) {
            digamma_plain(ak + 1.0)
        } else {
            d3 + 1.0 / ak
        };
        let s = shift(ca, -k - 1.0);
        d4 -= 1.0 / s; // d4 = digamma(c - a - k)
        // Unlike in xsf, take b + m as a, so that the zeros of the factor cancel the poles of d3
        // and d4 exactly.
        let f = -ak * s / ((k + 1.0) * (m + k + 1.0));
        factor *= f / z;
        k += 1.0;
        term
    }
}

fn hyp2f1_transform2_limit_series_cminus_a_int_generator(
    LimitParams { a, b, ca, .. }: LimitParams,
    c: f64,
    m: f64,
    scaled_factor: Option<ScaledC64>,
    z: C64,
) -> impl FnMut() -> C64 {
    let n = ca.hi;
    let [mut d1, mut d2, mut d4] = [1.0, 1.0 + m, n].map(digamma_plain);
    let mut d3 = digamma_dd(a);
    let log_neg_z = (-z).ln();
    // Unlike in xsf, if scaled, start with the gamma prefactor relative to its scale.
    let mut factor = scaled_factor.map_or(C64::ONE, |scale| scale.mantissa);
    let mut k = 0.0;
    move || {
        let ak = shift(a, k);
        let (term, upper) = if k < n {
            let term = (d1 + d2 - d3 - d4 + log_neg_z) * factor;
            d1 += 1.0 / (1.0 + k); // d1 = digamma(1 + k)
            d2 += 1.0 / (1.0 + m + k); // d2 = digamma(1 + m + k)
            d3 += 1.0 / ak; // d3 = digamma(a + k)
            d4 -= 1.0 / (n - k - 1.0); // d4 = digamma(c - a - k)
            (term, 1.0 - n + k)
        } else {
            if k == n {
                // The Pochhammer zero cancels the digamma pole:
                // ψ(-j+ε)/Γ(-j+ε) tends to (-1)^(j+1) j!. Only the differences
                // a-b and c-a must be integral.
                factor = if let Some(scale) = scaled_factor {
                    // Unlike in xsf, take the gammas, including those of the prefactor, and the
                    // power together, relative to the scale.
                    let [n1, mn1] = [n + 1.0, m + n + 1.0].map(Dd::new);
                    let gammas = gamma_ratio([c.into(); 2], [a, b, n1, mn1]);
                    let mut first = power::neg_z_pow(z, -n) * gammas * neg_one_pow(m);
                    first.exponent -= scale.exponent;
                    first.to_c64()
                } else {
                    // (-1)^n (a)_n / (n n!) = (-1)^n binom(c-1, n) / n, since m = 0 and c = a + n.
                    neg_one_pow(n) * crate::binom(c - 1.0, n) / n / z.powf(k)
                };
            }
            (factor, k - n + 1.0)
        };
        let f = ak * upper / ((k + 1.0) * (m + k + 1.0));
        factor *= f / z;
        k += 1.0;
        term
    }
}

/// The first m terms and their weighted mass at the scale of the prefactor.
fn finite_part(
    LimitParams { b, cb, .. }: LimitParams,
    m: f64,
    z: C64,
    factor: ScaledC64,
) -> (C64, f64, f64) {
    // Unlike in xsf, start from 1, as the prefactor includes the gamma ratios.
    let terms = super::super::series::recurrence(C64::ONE, 0, |term, k| {
        term * shift(b, k) * shift(cb, -k - 1.0) / ((k + 1.0) * (m - k - 1.0)) / z
    });
    let mut mass = 0.0;
    let sum = series_eval_finite(weighted(terms, &mut mass), m as u64);
    (factor.mantissa * sum, factor.mantissa.norm() * mass, factor.exponent)
}

fn unscaled_inverse_limit(a: Dd, b: Dd, c: f64, n: f64, z: C64) -> bool {
    // a = b > 0 and an integer c - a = n > 0. For |z| >= 1.1, the terms stay
    // below 2^(n-1) * 11^a < 2^(4c), and z^n must stay finite.
    a == b
        && a > 0.0
        && n > 0.0
        && n == n.round()
        && Dd::new(c - n) == a
        && (4.0 * c).max(n * z.l1_norm().log2()) < f64::from(f64::MAX_EXP - 1)
}

/// The logarithmic 1/z limit for nonnegative m and its estimated cancellation.
fn hyp2f1_transform2_limiting_case(
    params @ LimitParams { a, b, ca, cb }: LimitParams,
    c: f64,
    m: f64,
    z: C64,
) -> (ScaledC64, f64) {
    // Unlike in xsf, take each ratio of gammas, including those of the first term of the series,
    // as one, as its factors can overflow or underflow alone. The second uses
    // (1 - c + b)_m / Γ(c - b) = (-1)^m / Γ(c - a), so it is 0 at a pole of Γ(c - a), not 0 times
    // infinity.
    let c_dd = Dd::new(c);
    // Unlike in xsf, keep a separate scale for each power and ratio, and for each part, as they
    // can underflow or overflow alone.
    let finite_factor = neg_z_pow_recip(z, b) * gamma_ratio([c_dd, m.into()], [a, cb]);
    let finite = finite_part(params, m, z, finite_factor);
    let mut factor = gamma_ratio([c_dd], [b, ca, (m + 1.0).into()]);
    factor.mantissa *= neg_one_pow(m);
    // Unlike in xsf, weight each term by its index for the rounding in the recurrence.
    let mut series_abs = 0.0;
    // Unlike in xsf, require an integer c - a (in binary64 if positive), so that the switch at
    // k == n occurs.
    let series = if ca.is_integer() || (ca.hi > 0.0 && ca.hi.fract() == 0.0) {
        let unscaled = unscaled_inverse_limit(a, b, c, ca.hi, z);
        let scale = (!unscaled).then_some(factor);
        let g = hyp2f1_transform2_limit_series_cminus_a_int_generator(params, c, m, scale, z);
        let sum = series_eval(weighted(g, &mut series_abs));
        if unscaled {
            series_abs *= factor.mantissa.re.abs();
            sum * factor.mantissa.re
        } else {
            sum
        }
    } else {
        let start = ((-z).ln(), digamma_dd(ca));
        let g = hyp2f1_transform2_limit_series_generator(params, m, factor.mantissa.re, z, start);
        series_eval(weighted(g, &mut series_abs))
    };
    let prefactor = neg_z_pow_recip(z, a);
    let (result, mass) = sum_scaled_parts([
        finite,
        (
            prefactor.mantissa * series,
            prefactor.mantissa.norm() * series_abs,
            prefactor.exponent + factor.exponent,
        ),
    ]);
    (result, cancellation(mass, result.mantissa))
}

/// Logarithmic limit with Γ(c) / Γ(c-p) combined with (-z)^(-p) before rounding.
pub(super) fn split_shifts([a, b, c]: [f64; 3], z: C64) -> Option<C64> {
    let (a, b) = (a.max(b), a.min(b));
    let m = a - b;
    (m <= HYP2F1_MAXITER as f64).then_some(())?;
    let power = |p: f64| {
        let ratio = ScaledC64::exp(ln_gamma_shift_large_c(p.into(), c.into()));
        power::scaled_pow((-z.re).into(), -z.im, -p) * ratio
    };
    let head = power(b) * gamma_ratio([m.into()], [a.into()]);
    let tail = power(a) * gamma_ratio([], [b.into(), (m + 1.0).into()]) * neg_one_pow(m);
    // Unlike in xsf, cancel log c analytically for large c (DLMF 5.11.2).
    let start = ((-z / c).ln(), (-a / c).ln_1p() - 0.5 / (c - a));
    let params = LimitParams::new([a, b, c], m);
    let mut terms = hyp2f1_transform2_limit_series_generator(params, m, 1.0, z, start);
    let sum = series_eval_settled(HYP2F1_MAXITER, |k| (terms(), k + a > 0.0));
    // Scale the parts only when added, as either factor alone can underflow.
    let tail_mass = tail.mantissa.norm() * sum.value.norm() * sum.cancellation;
    let (value, mass) = sum_scaled_parts([
        finite_part(params, m, z, head),
        (tail.mantissa * sum.value, tail_mass, tail.exponent),
    ]);
    let error = f64::EPSILON * cancellation(mass, value.mantissa);
    let value = value.to_c64();
    (value.is_finite() && error < CONTINUED_ROUNDOFF).then_some(value)
}

/// Empirical largest distance of a - b from an integer where pairing the 1/z series helps.
pub(in super::super) const TRANSFORM2_POLE_OFFSET: f64 = 1.0 / 1024.0;

/// For a = b + m + d, pair term k of the first 1/z series with term k + m of the second
/// to cancel their poles in d (DLMF 15.8.2). Their common factor is
/// -Γ(c) Γ(-m-d) (-z)^(-a) / (Γ(b) Γ(c-a)). Return cancellation without and with power
/// roundoff, counting the relative rounding errors in eps of the paired terms and of the first
/// m terms. Both complements and the exact difference preserve tiny Euler parameters.
pub(super) fn hyp2f1_transform2_near_integer(
    (a, ca): (f64, f64),
    (b, cb): (f64, f64),
    a_minus_b: Dd,
    c: f64,
    z: C64,
    [tail_rounding, head_rounding]: [f64; 2],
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
    let upper = (p, 1.0 - cb + m);
    let tail = hyp2f1_paired(upper, m, d, w, log_ratio, log_power, (prefactor, 0.0), None, true)?;
    let tail = tail.series;
    // The pairing rebuilds a, 1 - (c - a) and c - b - m from d, with its rounding error.
    let rebuilt = a.abs().min((1.0 - ca).abs()).min((cb - m).abs());
    let tail = Cancelled {
        // (from zero like the unpaired series, so that a zero imaginary part is +0)
        value: C64::ZERO + tail.value,
        cancellation: tail.cancellation.max(d.abs() / rebuilt) * (1.0 + tail_rounding),
    };
    if m == 0.0 {
        return Some((tail, tail.cancellation));
    }
    // The first m terms of the second series.
    let mut terms = hypergeometric_series_generator([b, 1.0 - cb, 1.0 - f64::from(a_minus_b)], w);
    let (head, head_abs) = (0..m as u64)
        .map(|_| terms())
        .fold((C64::ZERO, 0.0), |(sum, abs), term| (sum + term, abs + term.norm()));
    let factor = (-z).powf(-b) * four_gammas(c, f64::from(a_minus_b), a, cb);
    let scaled_head = factor * head;
    let value = scaled_head + tail.value;
    let abs_sum =
        factor.norm() * head_abs * (1.0 + head_rounding) + tail.value.norm() * tail.cancellation;
    // (-z)^(-b) and (-z)^(-a) lose about |b log(-z)| and |a log(-z)| to rounding.
    let powers = scaled_head.norm() * (b * log_z).norm() + tail.value.norm() * (a * log_z).norm();
    let series = Cancelled::from_sum(value, abs_sum);
    Some((series, cancellation(abs_sum + powers, value)))
}

/// Empirical margin for comparing the paired and unpaired cancellation estimates.
const TRANSFORM2_PAIRED_MARGIN: f64 = 1.25;

/// If the `unpaired` sum loses more than HYP2F1_EPS, the `paired` sum and its full cancellation
/// if its comparable one is clearly less and keeps some digits
pub(super) fn prefer_paired(
    unpaired: Cancelled,
    paired: impl FnOnce() -> Option<(Cancelled, f64)>,
) -> Option<Cancelled> {
    if !unpaired.is_lossy() {
        return None;
    }
    let (paired, full) = paired()?;
    (TRANSFORM2_PAIRED_MARGIN * paired.cancellation < unpaired.cancellation
        && paired.relative_roundoff() < 1.0)
        .then_some(Cancelled {
            cancellation: full,
            ..paired
        })
}

/// `hyp2f1_transform2_limiting_case` of the Euler transform (DLMF 15.8.1), times its power. Both
/// the sum and the product must be finite and nonzero.
fn hyp2f1_inverse_euler_limit(params @ [a, b, c]: [f64; 3], m: f64, z: C64) -> Option<Cancelled> {
    let euler = LimitParams::new(params, m).euler();
    let (result, cancellation) = hyp2f1_transform2_limiting_case(euler, c, m, z);
    // Unlike in xsf, multiply by the power with a separate scale, as it can underflow or
    // overflow alone. (The result before it must be in range, as elsewhere the Euler form
    // tends to be less accurate.) Its degree is rounded, so correct it to first order.
    let degree = Dd::new(c) - a - b;
    let rounding = 1.0 + degree.lo * (1.0 - z).ln();
    let value = (power::one_minus_z_pow(z, degree.hi) * result * rounding).to_c64();
    let in_range = |x: C64| x.norm().is_finite() && x != C64::ZERO;
    let cancelled = Cancelled {
        value,
        cancellation,
    };
    (in_range(result.to_c64()) && in_range(value)).then_some(cancelled)
}

// The 1 - z connection with its Pfaff forms where |1 - z| < 1, or else for c < 0 the Taylor
// continuation from near 1, as in `hyp2f1_inverse`
fn near_one_check(params @ [_, _, c]: [f64; 3], z: C64) -> Option<Estimate> {
    let w = 1.0 - z;
    if w.norm() < 1.0 {
        offset_connection::<false>(params, w, true).map(|(sum, _)| sum)
    } else if c < 0.0 && z.re > 0.5 {
        // (Re z > 1/2 keeps the ray from 1 at least sqrt(3)/2 from 0.)
        continuation::from_one(params, z)
    } else {
        None
    }
}

/// Whether the rounding of `whole` stays below CONTINUED_ROUNDOFF relative to `part`
fn resolves(part: f64, whole: f64) -> bool {
    CONTINUED_ROUNDOFF * part > f64::EPSILON * whole
}

/// Whether `l` is not lossy and resolves the smaller part of F, if not zero as for real z < 1
fn keeps_parts(l: &Cancelled) -> bool {
    let part = l.value.min_component_abs();
    !l.is_lossy() && (part == 0.0 || resolves(part, l.value.norm()))
}

/// The limit of the 1/z transform itself, or `euler_form` if the former is lossy and cancels more
fn direct_or_euler_limit(
    params @ [_, _, c]: [f64; 3],
    m: f64,
    z: C64,
    euler_form: impl FnOnce() -> Option<Cancelled>,
) -> Cancelled {
    let (result, cancellation) =
        hyp2f1_transform2_limiting_case(LimitParams::new(params, m), c, m, z);
    let limit = Cancelled {
        value: result.to_c64(),
        cancellation,
    };
    if limit.is_lossy() {
        euler_form()
            .filter(|l| l.cancellation < cancellation)
            .unwrap_or(limit)
    } else {
        limit
    }
}

/// `hyp2f1_inverse` for a - b near an integer, from the limit of the 1/z transform, also on the
/// Euler transform if `euler`, with its estimated error
// Unlike in xsf, also return the estimated error.
pub(super) fn inverse_limit([a, b, c]: [f64; 3], z: C64, euler: bool) -> Estimate {
    let params @ [a, b, c] = if b > a { [b, a, c] } else { [a, b, c] };
    let m = (a - b).round();
    let euler_form = LazyCell::new(|| hyp2f1_inverse_euler_limit(params, m, z));
    let allowed_euler_form = || euler.then(|| *euler_form).flatten();
    // Unlike in xsf, if the Euler result is not used or loses more than HYP2F1_EPS to cancellation,
    // use the one that cancels less, or NaN if that overflows or is not usable (unless it is zero,
    // as if it underflows). The Euler product rounds F, but Im F is proportional to a small upper
    // parameter.
    let best = resolves(a.abs().min(b.abs()), c.abs().max(1.0))
        .then(allowed_euler_form)
        .flatten()
        .filter(keeps_parts)
        .unwrap_or_else(|| direct_or_euler_limit(params, m, z, allowed_euler_form));
    let usable = best.value == C64::ZERO || best.is_usable();
    let result = if best.value.norm().is_finite() && usable {
        best.value
    } else {
        C64::NAN
    };
    // Unlike in xsf, continue the Maclaurin series analytically if the limit is NaN or lossy and
    // the continuation is more accurate. (For the Pfaff transform with Re z >= 1, lossy means above
    // CONTINUED_ROUNDOFF instead.)
    let estimate = Estimate::from(Cancelled {
        value: result,
        ..best
    });
    let continued = (result.is_nan() || best.worth_continuing(z))
        .then(|| continuation::check(params, z, estimate))
        .flatten();
    let selected = continued.unwrap_or_else(|| {
        // Unlike in xsf, if that fails, use the Euler form even if it does not reduce a and b: for
        // a NaN limit if usable, else for a lossy one if not lossy, or for the unscaled limit, also
        // if it loses fewer digits. (The estimated loss of the limit tends to be too large for
        // c > 0.)
        let lossy = if c > 0.0 {
            best.is_continued()
        } else {
            best.is_lossy()
        };
        if euler || !(result.is_nan() || lossy) {
            return estimate;
        }
        // Heuristic loss of the extra Euler power (1 - z)^(c - a - b).
        let unscaled = unscaled_inverse_limit(a.into(), b.into(), c, c - a, z);
        let power_loss = if unscaled { (c - a - b).abs() } else { 0.0 };
        if unscaled && !result.is_nan() && best.cancellation <= 1.0 + power_loss {
            return estimate;
        }
        euler_form
            .filter(|l| {
                l.is_usable()
                    && (result.is_nan()
                        || ((keeps_parts(l) || (unscaled && best.is_continued()))
                            && l.cancellation + power_loss < best.cancellation))
            })
            .map_or(estimate, Estimate::from)
    });
    let (value, accurate) = (selected.value, selected.accurate());
    // Unlike in xsf, recover an unusable or inaccurate 1/z limit, or one on the cut whose imaginary
    // part (which can cancel there) is unresolved, with the convergent 1 - z connection, or at or
    // near a nonzero integer balance, its paired tails or logarithmic limit.
    let w = 1.0 - z;
    let unresolved = z.im == 0.0 && !(value.im.abs() > selected.error);
    if (!accurate || unresolved && a < 0.0 && c < 0.0 && z.re > 1.0)
        && w.norm() < 1.0
        && let Some(check) = offset_connection::<true>(params, w, false)
            .map(|(sum, _)| sum)
            .or_else(|| {
                let m = (Dd::new(c) - a - b).hi.round();
                (m != 0.0).then(|| near_one::near_integer_check(params, m, z, None))?
            })
    {
        // Keep the real part of the limit where its estimate is more accurate.
        let keep = !value.re.is_nan() && check.value.re.is_finite() && selected.error < check.error;
        let re = if keep { value.re } else { check.value.re };
        return Estimate {
            value: c64(re, check.value.im),
            error: check.error,
        };
    }
    let check_limit = !(selected.relative_error() <= CONTINUED_ROUNDOFF);
    // Unlike in xsf, retry an inaccurate limit with the Euler limit.
    let (estimate, cancellation) = if !accurate
        && let Some(retry) = *euler_form
        && retry.is_accurate()
    {
        (retry.into(), retry.cancellation)
    } else if check_limit && z.re <= 1.0
        // Unlike in xsf, also check a lossy 1/z limit at exact zero balance for Re z <= 1.
        && let Some(check) = near_one::zero_balance_check(params, z, value)
    {
        return check.into();
    } else if check_limit
        // Unlike in xsf, retry a lossy or unusable 1/z limit from near 1.
        && let Some(check) = near_one_check(params, z)
        && check.accurate()
        && (check.error < selected.error || selected.error.is_nan())
    {
        return check;
    } else {
        (selected, best.cancellation)
    };
    let value = estimate.value;
    // Unlike in xsf, retry the logarithmic series at exact balance to the right of one.
    if z.re > 1.0 && c == a + b && small_balance(a, b, c) == Some(0.0) {
        let cancellation = if value.is_finite() {
            cancellation
        } else {
            f64::INFINITY
        };
        near_one::retry_near_balance(params, w, estimate, cancellation, true)
    } else if !accurate && (value == result || value.is_nan()) {
        hyp2f1_inverse_pfaff(b, a, c, z, value).unwrap_or(estimate)
    } else {
        estimate
    }
}
