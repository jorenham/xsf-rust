//! The complex `hyp2f1` is translated into pure Rust from `xsf/hyp2f1.h` (scipy/xsf@f2a68ec).
//!
//! ```text
//! Implementation of Gauss's hypergeometric function for complex values.
//!
//! This implementation is based on the Fortran implementation by Shanjie Zhang and
//! Jianming Jin included in specfun.f [1]_.  Computation of Gauss's hypergeometric
//! function involves handling a patchwork of special cases. By default the Zhang and
//! Jin implementation has been followed as closely as possible except for situations where
//! an improvement was obvious. We've attempted to document the reasons behind decisions
//! made by Zhang and Jin and to document the reasons for deviating from their implementation
//! when this has been done. References to the NIST Digital Library of Mathematical
//! Functions [2]_ have been added where they are appropriate. The review paper by
//! Pearson et al [3]_ is an excellent resource for best practices for numerical
//! computation of hypergeometric functions. We have followed this review paper
//! when making improvements to and correcting defects in Zhang and Jin's
//! implementation. When Pearson et al propose several competing alternatives for a
//! given case, we've used our best judgment to decide on the method to use.
//!
//! Author: Albert Steppi
//!
//! Distributed under the same license as Scipy.
//!
//! References
//! ----------
//! .. [1] S. Zhang and J.M. Jin, "Computation of Special Functions", Wiley 1996
//! .. [2] NIST Digital Library of Mathematical Functions. http://dlmf.nist.gov/,
//!        Release 1.1.1 of 2021-03-15. F. W. J. Olver, A. B. Olde Daalhuis,
//!        D. W. Lozier, B. I. Schneider, R. F. Boisvert, C. W. Clark, B. R. Miller,
//!        B. V. Saunders, H. S. Cohl, and M. A. McClain, eds.
//! .. [3] Pearson, J.W., Olver, S. & Porter, M.A.
//!        "Numerical methods for the computation of the confluent and Gauss
//!        hypergeometric functions."
//!        Numer Algor 74, 821-866 (2017). https://doi.org/10.1007/s11075-016-0173-0
//! .. [4] Raimundas Vidunas, "Degenerate Gauss Hypergeometric Functions",
//!        Kyushu Journal of Mathematics, 2007, Volume 61, Issue 1, Pages 109-135,
//! .. [5] López, J.L., Temme, N.M. New series expansions of the Gauss hypergeometric
//!        function. Adv Comput Math 39, 349-365 (2013).
//!        https://doi.org/10.1007/s10444-012-9283-y
//! ```
//!
//! The C++ generator classes are functions that return `FnMut` closures here. `set_error` is a
//! no-op in our build of xsf, so the calls to it are omitted.
//!
//! The dispatcher calls one evaluator per region. The inverse connection uses `inverse::limit`
//! near integer differences, including paired series for nearly integral a − b, and
//! `inverse::scaled` when either solution loses scale.

mod beta_endpoints;
mod centered;
mod continuation;
mod estimate;
mod fixed_ode;
mod fixed_series;
mod gamma_ratio;
mod guarded;
mod inverse;
mod lopez_temme;
mod maclaurin;
mod near_one;
mod negative_c;
mod negative_c_dd;
mod paired;
mod pfaff;
mod polynomial;
mod power;
mod quadratic;
mod series;

use crate::consts::{LN_EPSILON, SQRT_EPSILON, UNIT_ROUNDOFF};
use crate::utils::{integer_distance, is_neg_int, is_nonpos_int, pow2};
use crate::xsf::c64::{C64, ViaC64, c64};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::hyp2f1::{HYP2F1_ETHRESH, hyp2f1_at_1};
pub(crate) use continuation::{hyp2f1_continued_c64, hyp2f1_taylor_c64};
use estimate::{CONFIRM_BAND, CONTINUED_ROUNDOFF, Cancelled, Estimate, Recheck, Retry};
pub(crate) use fixed_series::hyp2f1_fixed_c64;
pub(crate) use gamma_ratio::gamma_ratio;
use gamma_ratio::{difference_error, four_gammas};
pub(crate) use inverse::{hyp2f1_at_offset, offset_terms, sum_scaled_parts};
pub(crate) use power::{ScaledC64, scaled_pow};

const HYP2F1_EPS: f64 = 1e-15;
const SERIES_ROUNDOFF: f64 = 8.0; // 8 eps = 16 unit roundoffs per term update and addition.
// Zhang and Jin used limits of 500 and 1500. Both cut off convergent sums in
// scipy/special/_precompute/hyp2f1_data.py, which motivated xsf's larger limit.
const HYP2F1_MAXITER: u64 = 3000;
// Unlike in xsf, use the smaller Zhang and Jin iteration limit for optional series retries.
const SERIES_RETRY_MAXITER: u64 = 500;
/// The factor by which a replacement sum must cancel less, as the estimates can overstate the
/// roundoff of two sums by factors that differ by about 30
const LOSS_MARGIN: f64 = 100.0;

// F(a,b;c;z) has a positive beta weight and a finite positive power.
fn positive_beta_parameters(a: f64, b: f64, c: f64) -> bool {
    a > 0.0 && a.is_finite() && b > 0.0 && b < c && c.is_finite()
}

const OUTWARD: f64 = 1.0 + 32.0 * UNIT_ROUNDOFF;
// Floors keep the products of nonnegative enclosure factors normal.
const CERT_FLOOR: f64 = pow2(-400);
// Only used for bounded inputs. The normal floor also covers a subnormal squared modulus.
fn mod_upper(z: C64) -> f64 {
    (z.re.mul_add(z.re, z.im * z.im).max(f64::MIN_POSITIVE)).sqrt() * OUTWARD
}

/// Whether `hyp2f1_c64` at a real z = x > 1 can take the Euler polynomial for a negative integer
/// c - a or c - b, or the limit for an integer c - a - b (`hyp2f1_near_one`) or a - b
/// (`hyp2f1_inverse`), each up to rounding
pub(crate) fn hyp2f1_cut_limit(a: f64, b: f64, c: f64, x: f64) -> bool {
    is_neg_int(c - a)
        || is_neg_int(c - b)
        || integer_distance(if x < 1.1 { c - a - b } else { a - b }) < HYP2F1_EPS
}

/// F(a, b; c; x) for 1/2 <= x < 1 by the 1 - x connection (DLMF 15.8.4) with c - a - b in
/// double-double, and its estimated relative error, or `None` if it fails
pub(crate) fn hyp2f1_real_connection(a: f64, b: f64, c: f64, x: f64) -> Option<(f64, f64)> {
    let w = c64(1.0 - x, 0.0);
    let (sum, _) = near_one::offset_connection::<false>([a, b, c], w, false)?;
    Some((sum.value.re, sum.relative_error()))
}

/// The real neighborhood where xsf assumes divergence for nonterminating series.
pub(crate) fn hyp2f1_near_divergence(a: f64, b: f64, c: f64, x: f64) -> bool {
    (1.0 - x).abs() < HYP2F1_EPS && c - a - b <= 0.0
}

/// In xsf's Pfaff disk, |z/(z-1)| < 1.1 / sqrt(1 + 1.1²) < 3/4.
fn in_pfaff_region(z: C64, r: f64) -> bool {
    z.re < 0.0 && r < 1.1
}

/// How hard to try to resolve a complex 2F1 that its first sum doesn't
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Effort {
    /// For recurrence seeds, which the caller checks
    Seed,
    /// Without the slow fixed-point continuation near one, for callers with an alternative
    Quick,
    Full,
}

fn hyp2f1_c64(a: f64, b: f64, c: f64, z: C64, effort: Effort) -> C64 {
    let seed = effort == Effort::Seed;
    if a.is_nan() || b.is_nan() || c.is_nan() || z.is_nan() {
        return C64::NAN;
    }

    // As in mpmath, an upper zero takes precedence over a pole of c.
    if a == 0.0 || b == 0.0 {
        return C64::ONE;
    }
    // Unlike in xsf, 2F1 -> 1 as c -> inf (DLMF 15.12.2), also at z = 1 (DLMF 15.4.20)
    if c == f64::INFINITY && a.is_finite() && b.is_finite() && z.is_finite() {
        return C64::ONE;
    }
    let z_abs = z.norm();
    if z_abs == 0.0 {
        // At c = 0 mpmath returns NaN with zero imaginary part.
        return if c == 0.0 { C64::NAN_RE } else { C64::ONE };
    }
    let a_neg_int = is_neg_int(a);
    let b_neg_int = is_neg_int(b);
    let c_non_pos_int = is_nonpos_int(c);
    // As in mpmath, accept a lower pole only if an upper parameter terminates at or before it [4].
    if c_non_pos_int && !((a_neg_int && c <= a) || (b_neg_int && c <= b)) {
        return C64::INFINITY;
    }
    // Unlike in xsf, cancel a finite common upper and lower parameter:
    // F(a,b;a;z) = (1-z)^(-b) (DLMF 15.4.6).
    // At a pole of c, the other upper parameter has to terminate the series first.
    for (common, other, terminates) in [(a, b, b_neg_int), (b, a, a_neg_int)] {
        let cancels = common == c && c.is_finite() && other.is_finite();
        if cancels && (!c_non_pos_int || (terminates && c <= other)) {
            return power::pow_1mz(z, -other);
        }
    }
    if a_neg_int || b_neg_int {
        return polynomial::terminating_direct(a, b, c, z, seed);
    }
    // Unlike in xsf, try the asymptotic series for large -c first.
    if let Some(f) = negative_c::large_c([a, b, c], z, false) {
        return f.value;
    }
    // Unlike in xsf, separate the tail when a+n can lose half its bits to rounding in a.
    let (lo, hi) = (a.min(b), a.max(b));
    if gamma_ratio::pole_rounding(lo) >= SQRT_EPSILON
        && let Some(value) = near_one::near_terminating(lo, hi, c, z, z_abs)
    {
        return value;
    }
    let (p, q) = if a.abs() < b.abs() { (a, b) } else { (b, a) };
    let size = q.abs().max(c.abs());
    // Unlike in xsf, try DD upper shifts for a growing Pfaff series or a possible early stop.
    //
    // As in negative_c_dd::needed, exp(size) at unit radius can cost a word. Limit the shifts and
    // distance to the lower pole to the series budget.
    let retry = in_pfaff_region(z, z_abs)
        && p.abs() < 1.0
        && size > -LN_EPSILON
        && size < HYP2F1_MAXITER as f64
        && (q.abs() > c.abs()
            || (c > 0.0 && (c - q).abs() * z_abs > c * (1.0 - z).norm())
            || p.abs() < HYP2F1_EPS
            || is_neg_int(c - p)
            || is_neg_int(c - q));
    if retry && let Some(value) = negative_c_dd::shifted(p, q, c, z).filter(|v| v.is_finite()) {
        return value;
    }
    // Unlike in xsf, lower c in DD if the transforms themselves risk losing precision.
    if negative_c_dd::applies(lo, hi, c)
        && negative_c_dd::needed(lo, hi, c, z, z_abs)
        && let Some(value) = negative_c_dd::evaluate(lo, hi, c, z, z_abs)
    {
        return value;
    }
    // Unlike in xsf, retry unresolved shifts by fixed-point Pfaff summation before Euler.
    if retry && let Some(value) = negative_c_dd::fixed_sum(p, q, c, z) {
        return value;
    }
    let params = [a, b, c];
    let mut recheck = Recheck::default();
    // Unlike in xsf, resolve the tail for a small upper parameter p except for recurrence seeds.
    // For |p| < 1 and k >= 1, |(p)_k / k!| <= |p| (DLMF 15.2.1).
    let split = !seed && !z.is_real() && p.abs() < 1.0;
    let value = hyp2f1_nonterminating(params, z, z_abs, split, &mut recheck);
    let check = polynomial::upper_recurrence(params, z, z_abs, value);
    let result = check.map_or(value, |f| f.keep_if_close(value));
    let gap = check.map(|f| (f.value - result).norm() / result.norm());
    // Unlike in xsf, retry past the lower pole near the unit circle.
    let result =
        near_one::past_pole(params, z, z_abs, gap).map_or(result, |f| f.keep_if_close(result));
    // Unlike in xsf, retry an inaccurate or NaN result, or an infinity from a lossy sum, unless
    // another estimate is more accurate. For recurrence seeds, leave that to the caller.
    let lost = recheck.lost || result.is_nan();
    let own = if lost { f64::INFINITY } else { recheck.error };
    let checks = [check, recheck.estimate].into_iter().flatten();
    let error = checks.map(Estimate::relative_error).fold(own, f64::min);
    let overflow = result.norm().is_infinite() && !recheck.lost;
    let connection = (recheck.error > HYP2F1_ETHRESH).then_some(Retry::Connection);
    let form = recheck
        .retry
        .or(connection)
        .filter(|_| !z.is_real() && z.is_finite());
    let estimate = Estimate {
        value: result,
        error: error * result.norm(),
    };
    let inaccurate = !(seed || overflow || error <= CONFIRM_BAND * HYP2F1_ETHRESH);
    let near_one = (1.0 - z).norm() < 1.0;
    let continued = |estimate| fixed_ode::continued(params, z, estimate);
    if inaccurate {
        let continued = || if near_one { None } else { continued(estimate) };
        recheck.estimate = resolve(params, z, recheck.inverse_dd, form, estimate)
            .or_else(continued)
            .or(recheck.estimate);
    }
    // Unlike in xsf, check the result against that sum, a beta contour or a level continuation.
    let result = recheck.estimate.map_or(result, |f| f.keep_if_close(result));
    if seed {
        return result;
    }
    // Unlike in xsf, check the result against the asymptotic series for large -c, in fixed point if
    // no other sum resolves it (one infinite component can hide a wrong or NaN other one).
    let infinite = overflow && result.re.is_infinite() && result.im.is_infinite();
    let unresolved = !(infinite || error <= SQRT_EPSILON || recheck.estimate.is_some());
    let check = match negative_c::large_c(params, z, true) {
        None if unresolved => negative_c::large_c_fixed(params, z),
        check => check,
    };
    let result = check.map_or(result, |f| f.keep_if_close(result));
    let best = check.or(recheck.estimate);
    if best.is_some_and(|f| !f.exceeds(1.0)) {
        return result;
    }
    // Unlike in xsf, sum a lossy form again in double-double if no check resolved F. The quadratic
    // argument comes second, as it resolves F only by the norm, and the fixed-point continuation
    // last, as it is the slowest near one.
    let last = || {
        if inaccurate && near_one && effort == Effort::Full {
            continued(best.unwrap_or(estimate))
        } else {
            None
        }
    };
    form.and_then(|form| {
        inverse::retry(params, z, form)
            .or_else(|| quadratic::evaluate(params, z, false).map(Estimate::within_epsilon))
    })
    .or_else(last)
    .map_or(result, |f| f.keep_if_close(result))
}

/// The connection at one (DLMF 15.8.4) in double-double, if accurate or confirming the `result`
fn connection_at_one([a, b, c]: [Dd; 3], w: C64, result: C64) -> Option<Estimate> {
    let (value, error) = hyp2f1_at_offset([a, c - b, c], w)?;
    // (a sum that agrees with the result confirms it, even if both overstate their errors)
    let confirms = (value - result).norm() <= HYP2F1_ETHRESH * value.norm();
    let accurate = confirms || error < CONFIRM_BAND * HYP2F1_ETHRESH;
    // (it exceeds the actual error, so an accepted sum that disagrees replaces the result)
    let error = if confirms { error } else { f64::EPSILON };
    accurate.then_some(Estimate {
        value,
        error: error * value.norm(),
    })
}

/// F(a, b; c; z), if accurate, by the first series that resolves it or confirms the `result`
#[cold]
fn resolve(
    params: [f64; 3],
    z: C64,
    inverse_dd: bool,
    form: Option<Retry>,
    result: Estimate,
) -> Option<Estimate> {
    let w = 1.0 - z;
    let [a, b, c] = params.map(Dd::new);
    // (1 - z is exact for 1/2 <= Re z <= 2)
    let near_one = z.re >= 0.5 && w.norm() < z.norm().recip().min(1.0);
    let balance = c - a - b;
    let m = balance.hi.round();
    let lost = !(result.relative_error() <= SQRT_EPSILON);
    let quadratic = |fixed| quadratic::evaluate(params, z, fixed).map(Estimate::within_epsilon);
    quadratic(lost)
        .or_else(|| {
            near_one
                .then(|| connection_at_one([a, b, c], w, result.value))
                .flatten()
        })
        .or_else(|| {
            inverse_dd
                .then(|| inverse::direct_dd(params, z))
                .flatten()
                .map(Estimate::within_epsilon)
        })
        // Unlike in xsf, expand about the confluent limit at large c.
        .or_else(|| {
            (c.hi > 0.0).then_some(())?;
            series::confluent(params, z)
        })
        // Unlike in xsf, sum the lossy form in double-double before the other fixed-point sums.
        .or_else(|| inverse::retry(params, z, form?))
        // Try the faster quadratic argument first, but do not replace a small error by its NaN.
        .or_else(|| quadratic(!lost).filter(|f| f.value.is_finite()))
        .or_else(|| fixed_series::evaluate([a, b, c], z))
        .or_else(|| {
            near_one
                .then(|| near_one::hyp2f1_transform1_limit_dd(params, m, z))
                .flatten()
        })
        .or_else(|| series::gauss_before_pole(params, z))
        // Unlike in xsf, last try the forms that can lose a small Im F.
        .or_else(|| {
            (lost && c.hi < 0.0 && z.norm_sqr() < 1.0).then_some(())?;
            let (form, _) = negative_c::best_form(params, z)?;
            (!form.exceeds(CONFIRM_BAND)).then_some(form)
        })
}

fn hyp2f1_nonterminating(
    params @ [a, b, c]: [f64; 3],
    z: C64,
    z_abs: f64,
    split: bool,
    recheck: &mut Recheck,
) -> C64 {
    let in_annulus = (0.9..1.1).contains(&z_abs);
    let lopez_temme = || in_annulus && z.re >= 0.0 && (1.0 - z).norm() >= 0.9;
    let euler = || is_neg_int(c - a) || is_neg_int(c - b);
    // Unlike in xsf, sum the Lopez-Temme tail separately for a small upper parameter, since the
    // Euler product and stopping relative to the full sum can lose Im F.
    let evaluate_lopez = || {
        if split && let Some(value) = lopez_temme::lopez_temme_minus_one(params, z) {
            (value, 0.0, false)
        } else {
            lopez_temme::hyp2f1_lopez_temme(params, z, z_abs)
        }
    };
    let mut lopez_sum = None;
    // Unlike in xsf, try a beta contour for a large negative nonintegral upper parameter.
    // Reuse the strict pass only when Lopez-Temme loses precision and Euler cannot return.
    recheck.estimate = match beta_endpoints::evaluate(a, b, c, z, z_abs, || {
        a.max(b) > 0.0
            && lopez_temme()
            && !euler()
            && lopez_sum.get_or_insert_with(evaluate_lopez).1 > HYP2F1_ETHRESH
    }) {
        Some(beta_endpoints::Endpoint::Accepted(value)) => return value,
        Some(beta_endpoints::Endpoint::Bounded(estimate)) => Some(estimate),
        None => None,
    };
    // Kummer's Theorem for z = -1; c = 1 + a - b (DLMF 15.4.26)
    if (z + 1.0).norm() < HYP2F1_EPS && (1.0 + a - b - c).abs() < HYP2F1_EPS {
        let denominators = [a + 1.0, 0.5 * a - b + 1.0];
        let kummer = |p| four_gammas(p, 0.5 * a + 1.0, denominators[0], denominators[1]);
        let value = kummer(a - b + 1.0);
        // Unlike in xsf, if Γ(1 + a - b) leaves no finite value, use Γ(c) instead, unless a
        // reciprocal gamma also vanishes.
        let ratio = if value.is_finite() || denominators.into_iter().any(is_nonpos_int) {
            value
        } else {
            kummer(c)
        };
        return c64(ratio, 0.0);
    }
    // Unlike in xsf, use Gauss summation before checking for a rounded Euler polynomial.
    if z.re == 1.0 && z.is_real() {
        // The Euler factor can give a signed real zero on the lower lip.
        let exact_zero = |y| if z.im.is_sign_negative() { y } else { 0.0 };
        if let Some(y) = hyp2f1_at_1(a, b, c, || f64::INFINITY, exact_zero) {
            return c64(y, 0.0);
        }
    }
    // Terminating Euler transform (DLMF 15.8.1).
    if euler() {
        // Unlike in xsf, also try the 1 / z connection in double-double for a lost sum.
        recheck.inverse_dd = z_abs > 1.0;
        return polynomial::euler(a, b, c, z, z_abs, &mut recheck.lost);
    }
    // Unlike in xsf, try the 1 - z connection off z = 1. Keep infinity if it fails.
    if z.is_real() && hyp2f1_near_divergence(a, b, c, z.re) {
        if z.re != 1.0 {
            let value = near_one::hyp2f1_near_one_checked(params, z, z_abs, false, recheck);
            if !value.is_nan() {
                return value;
            }
        }
        return C64::INFINITY;
    }
    // Gauss's Summation Theorem for z = 1; c - a - b > 0 (DLMF 15.4.20).
    if z.re == 1.0 && z.is_real() && c - a - b > 0.0 {
        return c64(four_gammas(c, c - a - b, c - a, c - b), 0.0);
    }
    // Unlike in xsf, check a lossy result against other series forms for c < 0.
    let check_forms = |series, lost| negative_c::check_forms(params, z, series, false, lost);
    if z_abs < 0.9 && z.re >= 0.0 {
        // Unlike in xsf, sum F - 1 directly, as both the Euler product and a sum stopped relative
        // to F can lose Im F.
        if split && let Some(value) = maclaurin::maclaurin_minus_one(params, z, z_abs) {
            return value;
        }
        return maclaurin::hyp2f1_maclaurin(params, z, z_abs, recheck);
    }
    if lopez_sum.is_some() || lopez_temme() {
        // López-Temme covers the points near exp(±iπ/3) missed by the standard transforms [5].
        let (value, error, truncated) = lopez_sum.unwrap_or_else(evaluate_lopez);
        // Unlike in xsf, leave the error to the caller, unknown for a truncated sum.
        recheck.error = if truncated { f64::INFINITY } else { error };
        recheck.lost = c < 0.0 && !(value.is_finite() && recheck.error <= SQRT_EPSILON);
        return check_forms((value, error > HYP2F1_ETHRESH), recheck);
    }
    if in_pfaff_region(z, z_abs) {
        // The Pfaff transform avoids cancellation in the left half-plane (DLMF 15.8.1).
        return check_forms(pfaff::hyp2f1_pfaff(params, z, recheck), recheck);
    }
    if in_annulus {
        // Unlike in xsf, first try the large-c series of the Pfaff transform with a tail bound, as
        // the two solutions at 1 - z can grow like exp(c |1 - z|) and then cancel.
        return series::large_c_pfaff(params, 0.0, z).unwrap_or_else(|| {
            let value = near_one::hyp2f1_near_one_checked(params, z, z_abs, split, recheck);
            // Unlike in xsf, check an infinity, as the gamma ratio of an integer limit can overflow
            recheck.lost = value.norm().is_infinite() && !fixed_ode::leading_overflows(params, z);
            value
        });
    }
    if let Some(value) = series::very_large_c(params, z, z_abs) {
        return value;
    }
    // Unlike in xsf, first try the large-c series with a tail bound, even on the cut, preferably
    // with a tail that is also small next to Im F, which is proportional to a small a and b. If its
    // shifts c-a and c-b lose digits, replace the 1/z connection by `split_shifts`.
    let small = a.abs().min(1.0) * b.abs().min(1.0);
    let mut tols = [f64::EPSILON * small, f64::EPSILON].into_iter();
    if c > 0.0
        && z.is_finite()
        && let Some(value) = tols
            .find_map(|tol| series::large_c_bounded(params, z, z_abs, tol))
            .or_else(|| inverse::split_shifts(params, z))
    {
        return value;
    }
    let value = inverse::hyp2f1_inverse(params, z, z_abs, recheck);
    // Unlike in xsf, lower c in DD if the two solutions cancel.
    let (lo, hi) = (a.min(b), a.max(b));
    if !(recheck.error <= CONTINUED_ROUNDOFF)
        && z_abs >= 2.0
        && negative_c_dd::applies(lo, hi, c)
        && let Some(value) = negative_c_dd::evaluate(lo, hi, c, z, z_abs)
    {
        recheck.error = f64::EPSILON;
        return value;
    }
    // Unlike in xsf, check the 1/z connection against the large-c expansion (DLMF 15.12.2).
    // A second term ratio below one allows initial growth but only one later turning point.
    if a < c
        && 2.0 * c > z_abs * (a + 1.0) * (b + 1.0)
        && positive_beta_parameters(a, b, c)
        && let Some(check) = series::large_c(params, z, z_abs)
    {
        return check.keep_if_close(value);
    }
    // Unlike in xsf, check the result with the centered Pfaff series, unless it is the limit for an
    // integer a - b and the rounding of c - a and c - b is small next to their distance to a pole.
    if integer_distance(a - b) < HYP2F1_EPS
        && difference_error(c, a).max(difference_error(c, b)) <= CONTINUED_ROUNDOFF
    {
        value
    } else {
        centered::retry_rounded_pole(params, z, value)
    }
}

pub trait Hyp2F1Arg: crate::sealed::Sealed {
    fn hyp2f1(self, a: f64, b: f64, c: f64, effort: Effort) -> Self;
}

// Unlike in xsf, use the symmetric quadratic transform (DLMF 15.8.21)
// for moderate positive real arguments.
fn hyp2f1_symmetric_real(h: f64, b: f64, c: f64, z: f64) -> Option<f64> {
    if h != b || !(0.5..=32.0).contains(&h) || c != 2.0 * h || !(z > 0.0 && z <= 0.75) {
        return None;
    }
    let u = 1.0 + (1.0 - z).sqrt();
    let rho = z / (u * u);
    let w = rho * rho;
    // Successive positive terms have ratio at most w <= 1/9.
    let tail = w / (1.0 - w);
    let (mut sum, mut term) = (1.0, 1.0);
    let mut n = 0.0;
    while term * tail > f64::EPSILON * 0.25 * sum {
        term *= w * (h + n) * (n + 0.5) / ((h + n + 0.5) * (n + 1.0));
        sum += term;
        n += 1.0;
    }
    Some((c * rho.ln_1p()).exp() * sum)
}

impl Hyp2F1Arg for f64 {
    #[inline]
    fn hyp2f1(self, a: f64, b: f64, c: f64, _effort: Effort) -> Self {
        // Unlike in xsf, try the symmetric real fast path before Cephes.
        hyp2f1_symmetric_real(a, b, c, self)
            .unwrap_or_else(|| crate::xsf::cephes::hyp2f1(a, b, c, self))
    }
}

impl Hyp2F1Arg for num_complex::Complex<f64> {
    #[inline]
    fn hyp2f1(self, a: f64, b: f64, c: f64, effort: Effort) -> Self {
        // Unlike in xsf, exactly real arguments can use the symmetric real fast path.
        if self.im == 0.0
            && let Some(value) = hyp2f1_symmetric_real(a, b, c, self.re)
        {
            return Self::new(value, 0.0);
        }
        self.via(|z| hyp2f1_c64(a, b, c, z, effort))
    }
}

/// Gauss' hypergeometric function $_2F_1$
///
/// Corresponds to [`scipy.special.hyp2f1`][hyp2f1] in SciPy, and accepts both `f64` and
/// `num_complex::Complex<f64>` inputs for `z`.
///
/// [hyp2f1]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.hyp2f1.html
///
/// # Definition
///
/// For $\abs z < 1$,
///
/// $$
/// \hyp 2 1 {a_1\enspace a_2} b z
/// = \sum\_{n=0}^\infty
///     {\rpow{a_1}{n} \ \rpow{a_2}{n} \over \rpow b n}
///     {z^n \over n!}
/// ,
/// $$
///
/// with the rising factorial $\rpow \square n$ ([`pow_rising`](crate::pow_rising)), and the
/// analytic continuation elsewhere [^1]. A non-positive integer $a_1$ or $a_2$ equal to $-n$ makes
/// it a polynomial of degree at most $n$. At $z = 1$, away from poles of $b$, the series also
/// converges when $b - a_1 - a_2 > 0$ [^2]. For $b = +\infty$ and finite $a_1$, $a_2$ and $z$, it is
/// $1$ [^3].
///
/// For `f64` $z$, it is:
///
/// - NaN where the internal error estimates say that none of its digits are correct;
/// - usually NaN for $z > 1$, where it is generally complex, unless $a_1$, $a_2$, $b - a_1$ or
///   $b - a_2$ is a non-positive integer, so that it is a polynomial, or a polynomial times a power
///   of $1 - z$, if that is real; if $a_1$ or $a_2$ is only near a non-positive integer, it can be
///   the real part of the principal value;
/// - $\pm\infty$ at $z = 1$ where it diverges, and $+\infty$ e.g. at a pole of $b$; it may also
///   be $+\infty$ where $b - a_1$ or $b - a_2$ rounds to $b$.
///
/// Here, a parameter within about $10^{-13}$ of an integer can count as one.
///
/// [^1]: NIST Digital Library of Mathematical Functions <https://dlmf.nist.gov/15.2>
/// [^2]: NIST Digital Library of Mathematical Functions <https://dlmf.nist.gov/15.4.E20>
/// [^3]: NIST Digital Library of Mathematical Functions <https://dlmf.nist.gov/15.12.E2>
///
/// # See also
/// - [`hyp0f1`](crate::hyp0f1): Confluent hypergeometric limit function,
///   $_0F_1\left[b\middle\| z\right]$
/// - [`hyp1f1`](crate::hyp1f1): Kummer's confluent hypergeometric function, $\hyp 1 1 a b z$
#[must_use]
#[inline]
pub fn hyp2f1<T: Hyp2F1Arg>(a: f64, b: f64, c: f64, z: T) -> T {
    z.hyp2f1(a, b, c, Effort::Full)
}
