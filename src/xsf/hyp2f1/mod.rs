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

mod beta_endpoints;
mod continuation;
mod polynomial;
mod power;

use core::f64::consts::{FRAC_1_PI, PI, TAU};
use core::iter;
use core::ops::{Add, Div, Mul, Range, Sub};

use crate::ext::{
    HYP2F1_RECUR_TOL, Scaled, fold_exp, hyp2f1_poly_dd, ln_dd, mul_gamma_ratio,
    scaled_gamma_ratio_dd,
};
use crate::utils::{
    DENORM_MIN, EPSILON_SQ, SQRT_EPSILON, is_neg_int, is_nonpos_int, neg_one_pow, pow2,
};
use crate::xsf::c64::{C64, ViaC64, c64};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, two_sum};
use crate::xsf::cephes::hyp2f1::{
    HYP2F1_ETHRESH, hyp2f1_at_1, ln_max_growth, max_term_index, max_term_root,
};
use crate::xsf::cephes::lanczos::LANCZOS_G;
use crate::xsf::cephes::{gamma, gammasgn, lanczos_sum_expg_scaled, lgam, poch, rgamma};
use crate::xsf::complex::{cpow_integral, prepare_cpow};
use crate::xsf::specfun::ComplexDd;
use crate::xsf::tools::{self, Real, series_eval_fixed_length};
use crate::{cospi, digamma, sinpi};

pub(crate) use continuation::hyp2f1_continued_c64;
use continuation::{
    hyp2f1_continuation, hyp2f1_continuation_estimate, hyp2f1_inverse_continuation,
};
use power::{ScaledC64, ldexp_sat};

const HYP2F1_EPS: f64 = 1e-15;
const SERIES_ROUNDOFF: f64 = 8.0; // 8 eps = 16 unit roundoffs per term update and addition.
/* The original implementation in SciPy from Zhang and Jin used 1500 for the
 * maximum number of series iterations in some cases and 500 in others.
 * Through the empirical results on the test cases in
 * scipy/special/_precompute/hyp2f1_data.py, it was determined that these values
 * can lead to early termination of series which would have eventually converged
 * at a reasonable level of accuracy. We've bumped the iteration limit to 3000,
 * and may adjust it again based on further analysis. */
const HYP2F1_MAXITER: u64 = 3000;
// Unlike in xsf, use the smaller Zhang and Jin iteration limit for optional series retries.
const SERIES_RETRY_MAXITER: u64 = 500;

/// `tools::series_eval` with the tolerance and term limit of hyp2f1
fn series_eval(g: impl FnMut() -> C64) -> C64 {
    tools::series_eval(g, C64::ZERO, HYP2F1_EPS, HYP2F1_MAXITER)
}

fn four_gammas_lanczos(u: f64, v: f64, w: f64, x: f64) -> f64 {
    /* Compute ratio of gamma functions using lanczos approximation.
     *
     * Computes gamma(u)*gamma(v)/(gamma(w)*gamma(x))
     *
     * It is assumed that x = u + v - w, but it is left to the user to
     * ensure this.
     *
     * The lanczos approximation takes the form
     *
     * gamma(x) = factor(x) * lanczos_sum_expg_scaled(x)
     *
     * where factor(x) = ((x + lanczos_g - 0.5)/e)**(x - 0.5).
     *
     * The formula above is only valid for x >= 0.5, but can be extended to
     * x < 0.5 with the reflection principle.
     *
     * Using the lanczos approximation when computing this ratio of gamma functions
     * allows factors to be combined analytically to avoid underflow and overflow
     * and produce a more accurate result. The condition x = u + v - w makes it
     * possible to cancel the factors in the expression
     *
     * factor(u) * factor(v) / (factor(w) * factor(x))
     *
     * by taking one factor and absorbing it into the others. Currently, this
     * implementation takes the factor corresponding to the argument with largest
     * absolute value and absorbs it into the others.
     *
     * Since this is only called internally by four_gammas. It is assumed that
     * |u| >= |v| and |w| >= |x|.
     */

    /* The below implementation may incorrectly return finite results
     * at poles of the gamma function. Handle these cases explicitly. */
    if is_nonpos_int(u) || is_nonpos_int(v) {
        /* Return nan if numerator has pole. Diverges to +- infinity
         * depending on direction so value is undefined. */
        return f64::NAN;
    }
    if is_nonpos_int(w) || is_nonpos_int(x) {
        // Return 0 if denominator has pole but not numerator.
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
    // This exhausts all cases because we assume |u| >= |v| and |w| >= |x|.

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
        /* Special case where base is close to 1. Condition taken from
         * Boost's beta function implementation. */
        ((e - 0.5) * (d / den_gh).ln_1p()).exp()
    } else {
        (num_gh / den_gh).powf(e - 0.5)
    }
}

/// Whether `four_gammas` tries the direct ratio of gamma functions at these arguments
fn in_direct_gamma_range(args: impl IntoIterator<Item = f64>) -> bool {
    /* Direct ratio tends to be more accurate for arguments in this range. Range
     * chosen empirically based on the relevant benchmarks in
     * scipy/special/_precompute/hyp2f1_data.py */
    args.into_iter().all(|x| x.abs() <= 100.0)
}

fn four_gammas(u: f64, v: f64, w: f64, x: f64) -> f64 {
    four_gammas_estimate(u, v, w, x).value
}

/// The relative error of terms proportional to the distance of `p` to a nonpositive integer from
/// the rounding of `p`
fn pole_rounding(p: f64) -> f64 {
    if p.round() > 0.0 {
        0.0
    } else {
        f64::EPSILON * p.abs() / (p - p.round()).abs()
    }
}

/// `four_gammas`, and an estimated bound of its relative error: eps per unit of each argument (the
/// rounding of a recurrence or of the exponent of a power), with the rounding of pi t in the sine
/// of each argument t < 1/2 that the Lanczos approximation reflects, or that of the logarithms
//
// Unlike in xsf, also estimate the error.
fn four_gammas_estimate(mut u: f64, mut v: f64, mut w: f64, mut x: f64) -> Estimate<f64> {
    // Without loss of generality, ensure |u| >= |v| and |w| >= |x|.
    if v.abs() > u.abs() {
        core::mem::swap(&mut u, &mut v);
    }
    if x.abs() > w.abs() {
        core::mem::swap(&mut x, &mut w);
    }
    let args = [u, v, w, x];
    let powers = f64::EPSILON * args.map(|t| t.abs() + 1.0).iter().sum::<f64>();
    if in_direct_gamma_range(args) {
        let result = gamma(u) * gamma(v) * (rgamma(w) * rgamma(x));
        if result.is_finite() && result != 0.0 {
            return Estimate {
                value: result,
                error: powers,
            };
        }
    }
    let mut result = four_gammas_lanczos(u, v, w, x);
    if result.is_finite() && result != 0.0 {
        return Estimate {
            value: result,
            error: powers + args.map(pole_rounding).iter().sum::<f64>(),
        };
    }
    // If overflow or underflow, try again with logs.
    let logs = [lgam(v), lgam(x), lgam(u), lgam(w)];
    result = (logs[0] - logs[1] + logs[2] - logs[3]).exp();
    result *= gammasgn(u) * gammasgn(w) * gammasgn(v) * gammasgn(x);
    let rounding = f64::EPSILON * logs.map(f64::abs).iter().sum::<f64>();
    Estimate {
        value: result,
        error: powers + rounding,
    }
}

// Unlike in xsf, also accept double-double parameters to retain pole offsets in the term ratios.
fn hypergeometric_series_generator<T>(a: T, b: T, c: T, z: C64) -> impl FnMut() -> C64
where
    T: Copy + core::ops::Add<f64, Output: Into<f64>>,
{
    /* Maclaurin series for hyp2f1.
     *
     * Series is convergent for |z| < 1 but is only practical for numerical
     * computation when |z| < 0.9.
     */
    let mut term = C64::ONE;
    let mut k: u64 = 0;
    move || {
        let output = term;
        term = next_term(term, [a, b, c], k as f64, z);
        k += 1;
        output
    }
}

/// The term k + 1 of the Maclaurin series (DLMF 15.2.1) from its term k
fn next_term<T, M>(term: M, [a, b, c]: [T; 3], k: f64, z: C64) -> M
where
    T: Copy + Add<f64, Output: Into<f64>>,
    M: Mul<f64, Output = M> + Div<f64, Output = M> + Mul<C64, Output = M>,
{
    term * (a + k).into() * (b + k).into() / ((k + 1.0) * (c + k).into()) * z
}

/// `series_eval` of the Maclaurin series for |z| < 1, where `rounding` is the relative error of
/// the later terms from rounding `a` and `b`, and its estimated cancellation as in
/// `series_eval_cancellation`
//
// Unlike in xsf, a small term only ends the sum if the later ones can add up to the tolerance,
// e.g. after a tiny first term from a tiny `a`. They are then summed as a series of their own, as
// they can be far below the sum, and kept only if their estimated error (each of the n terms errs
// by about n eps) implies an accurate result, and their sum exceeds that error plus the rounding
// of the earlier terms, so that the result is closer than without them.
//
// Unlike in xsf, also return the estimated cancellation.
fn hypergeometric_series(a: f64, b: f64, c: f64, z: C64, rounding: f64) -> Cancelled {
    let mut series_generator = hypergeometric_series_generator(a, b, c, z);
    let (mut n, mut last) = (0.0, C64::ZERO);
    let head = series_eval_cancellation(|| {
        (n, last) = (n + 1.0, series_generator());
        last
    });
    // Unlike in xsf, continue the series analytically if it cancels.
    if head.is_continued() {
        let estimate = if c < 0.0 {
            head.into()
        } else {
            head.value.into()
        };
        if let Some(value) = hyp2f1_continuation(a, b, c, z, estimate) {
            return Cancelled { value, ..head };
        }
    }
    let x = z.norm();
    let growth = ln_max_growth(a, b, c, x, n - 1.0);
    // A subnormal term would pass its rounding on to the larger later ones.
    if !(growth > 0.0 && last.norm() >= f64::MIN_POSITIVE) {
        return head;
    }
    let peak = (last.norm().ln() + growth).exp();
    // As a heuristic, the later terms have the magnitudes of the real ones at |z|, which grow up to
    // the largest one, at m, and then fall like a Gaussian, from the slope of the logarithm of the
    // term ratio there, but no faster than a geometric series in the limit |z| of that ratio (also
    // if the slope is negative, as `max` drops the NaN).
    let m = max_term_index(a, b, c, x);
    let slope = 1.0 / (c + m) + 1.0 / (m + 1.0) - 1.0 / (a + m) - 1.0 / (b + m);
    let width = (TAU / slope).sqrt().max(1.0 / (1.0 - x));
    let mass = peak * (m - n + 1.0 + width);
    let negligible = head.value.norm() * HYP2F1_EPS;
    if !(mass >= negligible) {
        return head;
    }
    // Their sum, as they turn by the angle of z (the Fourier transform of the Gaussian), unless
    // negligible, and the number of them until one is below `HYP2F1_EPS` times that sum
    let angle = z.im.atan2(z.re);
    let sum = (peak * width * (-angle * angle / (2.0 * slope)).exp()).max(negligible);
    let length = m - n + (2.0 * (peak / (HYP2F1_EPS * sum)).ln() / slope).sqrt();
    // Unlike in xsf, NaN if z is real, as then (with z.re >= 0) the later terms have the same
    // sign, so that `head` is wrong.
    let fallback = if z.is_real() && peak > head.value.norm() {
        Cancelled {
            value: C64::NAN,
            cancellation: f64::INFINITY,
        }
    } else {
        head
    };
    // Give up if the sum would take too long, or be below the rounding of the terms.
    if !(length <= HYP2F1_MAXITER as f64 && mass * f64::EPSILON <= sum) {
        return fallback;
    }
    let n_head = n as u64;
    let tail = series_eval_cancellation(|| {
        n += 1.0;
        series_generator()
    });
    if tail.value.is_nan() {
        return fallback;
    }
    // Add the first term 1 last, so that the rounding of the rest of `head` isn't lost.
    let mut head_terms = hypergeometric_series_generator(a, b, c, z);
    let value = head_terms() + series_eval_fixed_length(head_terms, tail.value, n_head - 1);
    let error = (n * f64::EPSILON + rounding) * tail.cancellation * tail.value.norm();
    // The first term 1 is exact.
    let head_abs = head.cancellation * head.value.norm();
    let head_rounding = f64::EPSILON * (head_abs - 1.0);
    if error <= HYP2F1_RECUR_TOL * value.norm() && error + head_rounding <= tail.value.norm() {
        let abs_sum = head_abs + tail.cancellation * tail.value.norm();
        Cancelled {
            value,
            cancellation: cancellation(abs_sum, value),
        }
    } else {
        head
    }
}

fn hyp2f1_transform1_generator(a: f64, b: f64, c: f64, z: C64) -> impl FnMut() -> (C64, C64) {
    /* 1 -z transformation of standard series.*/
    let factor1 = c64(four_gammas(c, c - a - b, c - a, c - b), 0.0);
    let factor2 = (1.0 - z).powf(c - a - b) * four_gammas(c, a + b - c, a, b);
    let mut generator1 = hypergeometric_series_generator(a, b, a + b - c + 1.0, 1.0 - z);
    let mut generator2 = hypergeometric_series_generator(c - a, c - b, c - a - b + 1.0, 1.0 - z);
    move || (factor1 * generator1(), factor2 * generator2())
}

// Unlike in xsf, each term comes with its factor and digammas, for the roundoff bound.
fn hyp2f1_transform1_limit_series_generator<T: Real, Z: Copy + Mul<Output = Z>>(
    [a, b, m]: [f64; 3],
    w: C64,
    complex: impl Fn(T, T) -> Z,
) -> (impl FnMut() -> (Z, Z, [f64; 4]), [f64; 2], C64) {
    let psi = [a, b, 1.0 + m, 1.0].map(digamma);
    let [mut d1, mut d2, mut d3, mut d4] = psi.map(T::from_f64);
    let [a, b, one, re, im] = [a, b, 1.0, w.re, w.im].map(T::from_f64);
    let log = w.ln();
    let mut factor = complex(T::from_f64(rgamma(m + 1.0)), T::from_f64(0.0));
    let mut k = 0.0;
    let next = move || {
        let term = complex(d1 + d2 - d3 - d4 + T::from_f64(log.re), T::from_f64(log.im)) * factor;
        let state = (term, factor, [d1, d2, d3, d4].map(Real::to_f64));
        let (p, q) = (a + T::from_f64(k), b + T::from_f64(k));
        // Use digamma(x + 1) = digamma(x) + 1/x.
        d1 = d1 + one / p;
        d2 = d2 + one / q;
        d3 = d3 + one / T::from_f64(1.0 + m + k);
        d4 = d4 + one / T::from_f64(1.0 + k);
        let ratio = p * q / T::from_f64((k + 1.0) * (m + k + 1.0));
        factor = factor * complex(re * ratio, im * ratio);
        k += 1.0;
        state
    };
    (next, [psi[0], psi[1]], log)
}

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

/// The estimated cancellation `abs_sum / |sum|`, or infinity if NaN (e.g. if `sum` is NaN)
fn cancellation(abs_sum: f64, sum: C64) -> f64 {
    let ratio = abs_sum / sum.norm();
    if ratio.is_nan() { f64::INFINITY } else { ratio }
}

/// A value with its estimated absolute error
#[derive(Clone, Copy)]
struct Estimate<T = C64> {
    value: T,
    error: f64,
}

// A value whose only error is its final rounding to f64
impl From<C64> for Estimate<C64> {
    fn from(value: C64) -> Self {
        Self { value, error: 0.0 }
    }
}

/// The value with the error of its estimated roundoff
impl From<Cancelled> for Estimate<C64> {
    fn from(series: Cancelled) -> Self {
        Self {
            value: series.value,
            error: f64::EPSILON * series.cancellation * series.value.norm(),
        }
    }
}

impl<T: Add<Output = T>> Add for Estimate<T> {
    type Output = Self;

    fn add(self, other: Self) -> Self {
        Self {
            value: self.value + other.value,
            error: self.error + other.error,
        }
    }
}

impl<T: Sub<Output = T>> Sub for Estimate<T> {
    type Output = Self;

    fn sub(self, other: Self) -> Self {
        Self {
            value: self.value - other.value,
            error: self.error + other.error,
        }
    }
}

impl Estimate<f64> {
    // The value with an estimated absolute error of rel_error |value|
    fn from_relative(value: f64, rel_error: f64) -> Self {
        Self {
            value,
            error: rel_error * value.abs(),
        }
    }
}

// Twice the error separates the candidates by the triangle inequality.
fn separated(old: f64, new: f64, error: f64) -> bool {
    !old.is_finite() || (new - old).abs() > 2.0 * error.next_up()
}

fn keep_close_component(old: f64, new: f64, error: f64) -> f64 {
    if separated(old, new, error) { new } else { old }
}

impl Estimate<C64> {
    fn exceeds_endpoint_tolerance(self) -> bool {
        self.error > HYP2F1_ETHRESH * self.value.linf_norm()
    }

    // By the triangle inequality, the estimate is closer beyond twice its error.
    fn keep_if_close(self, other: C64) -> C64 {
        if (self.value - other).norm() <= 2.0 * self.error {
            other
        } else {
            self.value
        }
    }

    // Transfer the bound to the returned value when a comparison keeps an earlier sum.
    fn with_value(self, value: C64) -> Self {
        Self {
            value,
            error: self.error + (value - self.value).norm(),
        }
    }

    // Whether the estimate is finite with an estimated error below its magnitude.
    fn resolved(&self) -> bool {
        self.value.is_finite() && self.error < self.value.linf_norm()
    }

    // Whether the estimate leaves at least half the significand.
    fn accurate(&self) -> bool {
        self.value.is_finite() && self.error <= pow2(-26) * self.value.linf_norm()
    }
}

/// A `Cancelled` sum with its estimated absolute error
struct Bounded {
    series: Cancelled,
    error: f64,
}

/// A value with its estimated cancellation
#[derive(Clone, Copy)]
struct Cancelled {
    value: C64,
    cancellation: f64,
}

impl Cancelled {
    fn exceeds_endpoint_tolerance(self) -> bool {
        self.cancellation * f64::EPSILON > HYP2F1_ETHRESH
    }

    /// Whether the estimated relative roundoff exceeds `HYP2F1_EPS`
    fn is_lossy(self) -> bool {
        self.cancellation * f64::EPSILON > HYP2F1_EPS
    }

    /// Whether the estimated relative roundoff exceeds `CONTINUED_ROUNDOFF`
    fn is_continued(self) -> bool {
        self.cancellation * f64::EPSILON > CONTINUED_ROUNDOFF
    }

    /// Whether to try `hyp2f1_continuation` for a 1/z sum: if lossy, but for the Pfaff transform
    /// (|1 - z| > 1) with Re z >= 1 only if `is_continued`
    fn worth_continuing(self, z: C64) -> bool {
        self.is_lossy() && (self.is_continued() || z.re < 1.0 || (1.0 - z).norm() <= 1.0)
    }

    /// Whether the estimated relative roundoff is below sqrt(EPSILON)
    fn is_accurate(self) -> bool {
        self.cancellation * f64::EPSILON < f64::EPSILON.sqrt()
    }

    /// Whether the estimated relative roundoff is at most `USABLE_ERROR`
    fn is_usable(self) -> bool {
        self.cancellation * f64::EPSILON <= USABLE_ERROR
    }
}

/// The estimated relative roundoff of a series above which to try `hyp2f1_continuation`; below
/// it the continuation gains little accuracy at much more cost
const CONTINUED_ROUNDOFF: f64 = 100.0 * HYP2F1_EPS;

/// The factor by which a replacement sum must cancel less, as the estimates can overstate the
/// roundoff of two sums by factors that differ by about 30
const LOSS_MARGIN: f64 = 100.0;

/// The largest estimated relative error of a usable sum
const USABLE_ERROR: f64 = 0.125;

/// `series_eval` of the generator, and its estimated cancellation sum(|term|) / |sum|
fn series_eval_cancellation(g: impl FnMut() -> C64) -> Cancelled {
    series_eval_cancellation_to(g, HYP2F1_EPS)
}

// Unlike in xsf, bound the sum norm before evaluating it.
#[inline]
fn series_term_small(term_norm: f64, sum: C64, tol: f64) -> bool {
    term_norm < series_stop_bound(sum, tol) && term_norm < sum.norm() * tol
}

#[inline]
fn series_stop_bound(sum: C64, tol: f64) -> f64 {
    // |sum| ≤ √2 * linf_norm(sum), so 4 * linf_norm(sum) also covers the factor-of-two
    // hypot allowance.
    (4.0 * sum.linf_norm()) * tol
}

/// `series_eval_cancellation` to the relative tolerance `tol`
fn series_eval_cancellation_to(mut g: impl FnMut() -> C64, tol: f64) -> Cancelled {
    let (mut value, mut abs_sum) = (C64::ZERO, 0.0);
    for _ in 0..HYP2F1_MAXITER {
        let term = g();
        let term_norm = term.norm();
        abs_sum += term_norm;
        value += term;
        if series_term_small(term_norm, value, tol) {
            return Cancelled {
                value,
                cancellation: cancellation(abs_sum, value),
            };
        }
    }
    Cancelled {
        value: C64::NAN,
        cancellation: f64::INFINITY,
    }
}

/// Maclaurin comparison for the near-one expansion, with an early rejection bound.
fn series_eval_maclaurin_retry(a: f64, b: f64, c: f64, z: C64, limit: f64) -> Cancelled {
    let mut g = hypergeometric_series_generator(a, b, c, z);
    let cap = HYP2F1_MAXITER as f64;
    let radius = z.norm_sqr().sqrt();
    // Assume repeatable hypot results with 0 <= hypot(v) <= 2 * |v| for the vectors bounded here.
    // The growth test also needs hypot(v) >= |v| / 2 when |v| >= floor.
    // The radius check keeps the exact norm strictly between one half and two.
    // The [0.75, 1.25] window leaves rounding slack and ensures upper >= 0.75.
    let can_bound =
        [a, b, c].iter().all(|x| x.abs() <= cap) && c > 0.0 && (0.75..=1.25).contains(&radius);
    if !can_bound {
        return series_eval_cancellation(g);
    }

    let (mut sum, mut abs_sum) = (C64::ZERO, 0.0);
    for n in 1..=HYP2F1_MAXITER {
        let term = g();
        let term_norm = term.norm();
        abs_sum += term_norm;
        sum += term;
        if series_term_small(term_norm, sum, HYP2F1_EPS) {
            return Cancelled {
                value: sum,
                cancellation: cancellation(abs_sum, sum),
            };
        }
        if (n.is_power_of_two() || n % 32 == 0)
            && maclaurin_retry_cannot_win([a, b, c], radius, n, term, sum, abs_sum, limit)
        {
            break;
        }
    }
    Cancelled {
        value: C64::NAN,
        cancellation: f64::INFINITY,
    }
}

/// Whether all remaining Maclaurin terms either lose the cancellation comparison or fail to stop.
fn maclaurin_retry_cannot_win(
    [a, b, c]: [f64; 3],
    radius: f64,
    n: u64,
    term: C64,
    sum: C64,
    abs_sum: f64,
    limit: f64,
) -> bool {
    let k = (n - 1) as f64;
    let (ak, bk) = (a + k, b + k);
    if !(k >= 1.0 && ak > 1.0 && bk > 1.0) {
        return false;
    }
    // Leave room for both upper factors, the complex multiply, and the sum of all terms.
    // Twice the cap bounds each shifted factor. Use a power of two for exact scaling.
    let scale = (2 * HYP2F1_MAXITER).next_power_of_two() as f64;
    // The denominator can shrink a term by scale^2.
    let floor = f64::MIN_POSITIVE * scale * scale;
    // Two products with coordinates below 2 cost a factor of 4. The extra scale covers the
    // sum and roundoff.
    let safe = f64::MAX / (4.0 * scale * scale * scale);
    let (term_upper, sum_upper) = (term.l1_norm().next_up(), sum.l1_norm().next_up());
    if !(term_upper <= safe && sum_upper <= safe) {
        return false;
    }

    // Each positive linear ratio stays between its current value and one. The padding bounds
    // rounding in the ratios and in one generator update, with a floor for underflow.
    let (ra, rb) = (ak / n as f64, bk / (c + k));
    // 64 * EPSILON = 128u covers <16u in the ratios, <40u in the update, and the padding roundoff.
    let pad = 64.0 * f64::EPSILON;
    let upper = radius * ra.max(1.0) * rb.max(1.0) * (1.0 + pad);
    let pending = (HYP2F1_MAXITER - n) as f64;
    if upper < 1.0 {
        // With upper >= 0.75, 1 - upper is exact by Sterbenz's lemma.
        let length = pending.min((upper / (1.0 - upper)).next_up());
        let tail = (term_upper.max(floor) * length).next_up();
        let tail = (tail + pending * floor).next_up();
        // The accumulated mass can only increase, while the rounded sum norm is bounded by
        // twice the magnitude bound, including the rounding of the remaining additions.
        // The factor of two covers hypot.
        let bound = 2.0 * ((sum_upper + tail).next_up() * (1.0 + pending * f64::EPSILON)).next_up();
        return abs_sum / bound >= limit;
    }

    let lower = radius * ra.min(1.0) * rb.min(1.0) * (1.0 - pad);
    let term_lower = term.linf_norm();
    if !(lower >= 1.0 && upper <= 2.0 && term_lower >= floor) {
        return false;
    }
    // All later terms must stay finite and at least as large as their predecessors.
    // Since ln(2) > 1/2, 2^ceil(2 m (upper - 1)) bounds upper^m.
    let exponent = (2.0 * ((upper - 1.0) * pending).next_up()).ceil();
    if exponent >= f64::from(f64::MAX_EXP) || (term_upper * pow2(exponent as i32)).next_up() > safe
    {
        return false;
    }
    // At a later stop test, the current term bounds those added since the check.
    // The factor of eight allows a factor of two each for
    // sum roundoff and for the upper sum and lower term norms in the stopping test.
    let relative_sum = ((sum_upper / term_lower).next_up() + pending).next_up();
    (8.0 * HYP2F1_EPS) * relative_sum < 1.0
}

/// `series_eval_cancellation_to`, but with sum((k + 1) |term k| + |partial sum k|) for the terms
/// k = 0, 1, ... in the cancellation, which also counts the roundings of the term ratios, of the
/// series argument in them, and of the partial sums, and where only a small term k >= `first` ends
/// the sum. Also returns that index.
fn series_eval_conditioned(mut g: impl FnMut() -> C64, tol: f64, first: f64) -> (Cancelled, f64) {
    let (mut sum, mut bound) = (C64::ZERO, 0.0);
    for n in 1..=HYP2F1_MAXITER {
        let term = g();
        sum += term;
        let (term_norm, sum_norm) = (term.norm(), sum.norm());
        bound += n as f64 * term_norm + sum_norm;
        if term_norm < sum_norm * tol && (n - 1) as f64 >= first {
            return (
                Cancelled {
                    value: sum,
                    cancellation: cancellation(bound, sum),
                },
                (n - 1) as f64,
            );
        }
    }
    (
        Cancelled {
            value: C64::NAN,
            cancellation: f64::INFINITY,
        },
        f64::INFINITY,
    )
}

/// |term|, by its cheaper squared norm where that is accurate
#[inline]
fn cancellation_norm(term: C64) -> f64 {
    let square = term.norm_sqr();
    // A subnormal square of the smaller component has negligible error above this floor.
    if (f64::MIN_POSITIVE / f64::EPSILON..=f64::MAX).contains(&square) {
        square.sqrt()
    } else {
        term.norm()
    }
}

/// The parameters `[α, β, γ]` of two Gauss series F(α, β; γ; w) (DLMF 15.2.1), and |w| < 1
type Regrowth = ([[f64; 3]; 2], f64);

/// The bounds `[zero, root]` past which the terms of all series decrease: k > zero and
/// k - 1 >= root, unless root is NaN
fn growth_bounds<const N: usize>((params, w_abs): ([[f64; 3]; N], f64)) -> [f64; 2] {
    // f64::max skips the NaN root of a negative discriminant.
    params
        .into_iter()
        .fold([0.0, f64::NAN], |[zero, root], [alpha, beta, gamma]| {
            let zero = zero.max(-alpha).max(-beta).max(-gamma);
            [zero, root.max(max_term_root(alpha, beta, gamma, w_abs))]
        })
}

/// A bound on the sum of the norms of the terms after the terms k of both series
//
// 1 + |x - y| / |k + y| bounds each factor |k + x| / |k + y| of the later term ratios.
fn tail_bound((params, w_abs): Regrowth, k: u64, terms: [C64; 2]) -> f64 {
    term_tail_bound(params[0], w_abs, k, terms[0]) + term_tail_bound(params[1], w_abs, k, terms[1])
}

fn term_tail_bound([alpha, beta, gamma]: [f64; 3], w_abs: f64, k: u64, term: C64) -> f64 {
    let k = k as f64;
    let factor = |x: f64, y: f64| 1.0 + (x - y).abs() / (k + y).max((y - y.round()).abs());
    let paired = factor(alpha, 1.0) * factor(beta, gamma);
    let ratio = w_abs * paired.min(factor(alpha, gamma) * factor(beta, 1.0));
    // (infinite or NaN unless the ratio is below 1)
    term.norm() * ratio / (1.0 - ratio).max(0.0)
}

/// How `series_eval_pairs` ended: at its last small term, at an earlier one (with its own sum and
/// cancellation), or at the term limit
enum SumEnd {
    Converged,
    Early(Cancelled),
    Exhausted,
}

/// `series_eval_cancellation` of the sums of the pairs of terms, with both norms in the
/// cancellation if `pairs`, ended by a small term past the growth in `regrowth` or by a first one
/// that bounds a negligible tail. Keep an earlier small sum if the later terms change it by at
/// most twice their roundoff, else also return the recurrence roundoff (k + 1) eps sum(|term|).
/// On exhaustion, flagged, return the earlier sum or NaN.
fn series_eval_pairs(
    mut g: impl FnMut() -> (C64, C64),
    pairs: bool,
    regrowth: Option<Regrowth>,
) -> (Cancelled, f64, SumEnd) {
    let [zero, root] = regrowth.map_or([f64::NEG_INFINITY, f64::NAN], growth_bounds);
    let (mut sum, mut abs_sum, mut early) = (C64::ZERO, 0.0, None::<Cancelled>);
    for k in 0..HYP2F1_MAXITER {
        let (first, second) = g();
        let term = first + second;
        sum += term;
        // Unlike in xsf, estimate cancellation from the term norms.
        let norm_estimate = cancellation_norm(term);
        abs_sum += if pairs {
            cancellation_norm(first) + cancellation_norm(second)
        } else {
            norm_estimate
        };
        // Assume hypot is at least half the estimated norm.
        if 0.5 * norm_estimate < series_stop_bound(sum, HYP2F1_EPS)
            && series_term_small(term.norm(), sum, HYP2F1_EPS)
        {
            let mut result = Cancelled {
                value: sum,
                cancellation: cancellation(abs_sum, sum),
            };
            // Unlike in xsf, sum past a small term while later terms can grow again.
            let bounded = |r| series_term_small(tail_bound(r, k, [first, second]), sum, HYP2F1_EPS);
            let past_growth = k as f64 > zero && (root.is_nan() || k as f64 - 1.0 >= root);
            if past_growth || (early.is_none() && regrowth.is_some_and(bounded)) {
                let Some(early) = early else {
                    return (result, 0.0, SumEnd::Converged);
                };
                let roundoff = f64::EPSILON * abs_sum;
                if (sum - early.value).norm() > 2.0 * roundoff {
                    return (result, (k + 1) as f64 * roundoff, SumEnd::Converged);
                }
                result.value = early.value;
                return (result, 0.0, SumEnd::Early(early));
            }
            early.get_or_insert(result);
        }
    }
    let result = early.unwrap_or(Cancelled {
        value: C64::NAN,
        cancellation: f64::INFINITY,
    });
    (result, 0.0, SumEnd::Exhausted)
}

/// `series_eval_cancellation`, and the estimated relative size of the omitted tail, a geometric
/// series in the ratio of the last two terms
fn series_eval_tail(mut g: impl FnMut() -> C64) -> (Cancelled, f64) {
    let (mut previous, mut last) = (0.0, 0.0);
    let series = series_eval_cancellation(|| {
        let term = g();
        (previous, last) = (last, term.norm());
        term
    });
    (series, geometric_tail(last, last / previous) / series.value.norm())
}

// Bound the omitted tail using a bound on every ratio past the last term k.
fn series_eval_bounded(
    mut g: impl FnMut() -> C64,
    ratio_bound: impl FnOnce(f64) -> f64,
) -> (Cancelled, f64) {
    let (mut last, mut k) = (0.0, -1.0);
    let mut series = series_eval_cancellation(|| {
        let term = g();
        last = term.norm();
        k += 1.0;
        term
    });
    series.cancellation *= SERIES_ROUNDOFF * (k + 1.0);
    (series, geometric_tail(last, ratio_bound(k)) / series.value.norm())
}

/// The sum of the terms after `last` of a geometric series in `ratio`, or infinity unless that is
/// below one
fn geometric_tail(last: f64, ratio: f64) -> f64 {
    if ratio < 1.0 {
        let product = last * ratio;
        if product < f64::MIN_POSITIVE && last > 0.0 && ratio > 0.0 {
            // Round outward before division can magnify a subnormal product's rounding error.
            return (product.next_up() / (1.0 - ratio).next_down()).next_up();
        }
        product / (1.0 - ratio)
    } else {
        f64::INFINITY
    }
}

/// `series_eval_cancellation`, but converged only after three successive small terms
/// and when the generator allows stopping
//
// One term of the limit or paired series can vanish with its logarithmic coefficient.
fn series_eval_settled<T: Copy + Default + Into<C64> + Add<Output = T>>(
    limit: u64,
    mut g: impl FnMut(f64) -> (T, bool),
) -> Cancelled {
    let (mut sum, mut abs_sum, mut small) = (T::default(), 0.0, 0);
    for k in 0..limit {
        let (term, can_stop) = g(k as f64);
        sum = sum + term;
        let (sum, term) = (sum.into(), term.into());
        abs_sum += term.norm();
        // (a NaN sum never settles)
        if sum.norm().is_nan() {
            break;
        }
        small = if term.norm() < sum.norm() * HYP2F1_EPS {
            small + 1
        } else {
            0
        };
        if small >= 3 && can_stop {
            return Cancelled {
                value: sum,
                cancellation: cancellation(abs_sum, sum),
            };
        }
    }
    Cancelled {
        value: C64::NAN,
        cancellation: f64::INFINITY,
    }
}

/// `series_eval_cancellation` of a series whose ratio of terms `n + 1` and `n` divides by `c + n`
///
/// A `retry` gives the term magnitudes that make it NaN.
//
// Unlike in xsf, stop only after two successive terms are small relative to the sum and the
// nearest denominator ahead, since the terms of one parity can be small and a small denominator can
// grow them again. A retry can replace a NaN, so it waits until all denominators ahead are positive
// and the last pair plus its geometric tail is small.
fn series_eval_lopez_temme(mut g: impl FnMut() -> C64, c: f64, retry: Option<f64>) -> Cancelled {
    let (mut sum, mut abs_sum) = (C64::ZERO, 0.0);
    // The previous term magnitude, and the magnitudes of the pairs of terms ending 2 and 1 before
    let (mut previous, mut older_pair, mut last_pair) = (0.0, 0.0, 0.0);
    for n in 0..HYP2F1_MAXITER {
        let term = g();
        sum += term;
        let magnitude = term.norm();
        abs_sum += magnitude;
        if retry.is_some_and(|limit| !(abs_sum < limit)) {
            break;
        }
        let ahead = c + n as f64;
        let nearest = match retry {
            _ if ahead > 0.0 => ahead,
            None => (c - c.round()).abs(),
            Some(_) => 0.0,
        };
        let tol = sum.norm() * HYP2F1_EPS * nearest.min(1.0);
        // Skip pairs with the first term, since the terms after it can be tiny and still grow.
        let pair = previous + magnitude;
        let settled = match retry {
            None => previous < tol && magnitude < tol,
            Some(_) => n > 3 && 0.0 < pair && pair < tol * (1.0 - pair / older_pair),
        };
        if settled {
            return Cancelled {
                value: sum,
                cancellation: cancellation(abs_sum, sum),
            };
        }
        (previous, older_pair, last_pair) = (magnitude, last_pair, pair);
    }
    Cancelled {
        value: C64::NAN,
        cancellation: f64::INFINITY,
    }
}

const HYP2F1_MAX_FIXED_TERMS: u64 = 1 << 20;

/// `series_eval_fixed_length`, or NaN if that would sum more than `HYP2F1_MAX_FIXED_TERMS` terms
//
// Unlike in xsf (scipy/xsf#388), cap num_terms.
fn series_eval_finite(g: impl FnMut() -> C64, num_terms: u64) -> C64 {
    if num_terms > HYP2F1_MAX_FIXED_TERMS {
        return C64::NAN;
    }
    series_eval_fixed_length(g, C64::ZERO, num_terms)
}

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

#[allow(non_snake_case)]
fn lopez_temme_series_generator(a: f64, b: f64, c: f64, z: C64) -> impl FnMut() -> C64 {
    /* Lopez-Temme Series for Gaussian hypergeometric function [4].
     *
     * Converges for all z with real(z) < 1, including in the regions surrounding
     * the points exp(+- i*pi/3) that are not covered by any of the standard
     * transformations.
     */
    let mut n: u64 = 0;
    let mut phi_previous = 1.0;
    let mut phi = 1.0 - 2.0 * b / c;
    let mut Z = z * a / (z - 2.0);
    move || {
        if n == 0 {
            n += 1;
            return C64::ONE;
        }
        if n > 1 {
            // Update phi and Z for n>=2
            let n1 = (n - 1) as f64;
            let new_phi = (n1 * phi_previous - (2.0 * b - c) * phi) / (c + n1);
            phi_previous = phi;
            phi = new_phi;
            Z = Z * z / (z - 2.0) * ((a + n1) / n as f64);
        }
        n += 1;
        Z * phi
    }
}

/// The series, and its estimated cancellation as in `series_eval_cancellation`
///
/// Unless summed in pairs, a `retry` gives the term magnitudes that make it NaN.
fn lopez_temme_series(a: f64, b: f64, c: f64, z: C64, retry: Option<f64>) -> Cancelled {
    // Unlike in xsf, sum the even series (DLMF 15.8.13) when c = 2b. The odd
    // terms vanish, so the single-term rule would stop at the first one.
    let even = (c.is_finite() && c == 2.0 * b).then(|| {
        let w = z / (2.0 - z);
        let half_a = 0.5 * a;
        let terms = hypergeometric_series_generator(half_a, half_a + 0.5, b + 0.5, w * w);
        series_eval_lopez_temme(terms, b + 0.5, retry)
    });
    // Large negative powers after the Euler transform can still cancel, so
    // prefer the paired sum for a symmetric positive beta weight.
    if let Some(even) = even
        && even.cancellation <= 16.0
    {
        even
    } else {
        // Unlike in xsf, keep the even sum if the paired sum fails, or else restart term by term.
        lopez_temme_paired(a, b, c, z, HYP2F1_MAXITER)
            .or(even)
            .unwrap_or_else(|| {
                series_eval_lopez_temme(lopez_temme_series_generator(a, b, c, z), c, retry)
            })
    }
}

/// `prefactor` times the Lopez-Temme series of `p, q, c, z`, re-summed more accurately when the
/// sum `series` loses precision, or NaN
//
// Unlike in xsf, if the series loses more than HYP2F1_EPS to cancellation, also sum it with the
// upper parameters swapped, and prefer that if it cancels 4 times less. Take the preferred finite
// order with a small estimated error, smaller if swapped since that can replace a NaN, or a swapped
// sum that checks xsf's, or else NaN.
fn lopez_temme_reordered(
    p: f64,
    q: f64,
    c: f64,
    z: C64,
    prefactor: C64,
    series: Cancelled,
) -> Cancelled {
    // A usable sum estimates the swapped one, so stop that at twice the term magnitudes it can
    // have if preferred.
    let limit = if series.is_usable() {
        0.5 * series.cancellation * series.value.norm() * (1.0 - z * 0.5).norm().powf(q - p)
    } else {
        f64::INFINITY
    };
    let swapped_series = lopez_temme_series(q, p, c, z, Some(limit));
    let swapped = Cancelled {
        value: (1.0 - z * 0.5).powf(-q) * swapped_series.value, // Lopez-Temme prefactor.
        ..swapped_series
    };
    let swapped_error = swapped.cancellation * f64::EPSILON;
    let primary = Some(Cancelled {
        value: prefactor * series.value,
        ..series
    })
    .filter(|p| p.is_usable() && p.value.is_finite());
    let certified = (swapped_error <= crate::ext::HYP2F1_RECUR_TOL && swapped.value.is_finite())
        .then_some(swapped);
    // xsf's sum, if the usable swapped one confirms it within its estimated error, or else the
    // swapped one, if within USABLE_ERROR of xsf's. Both are finite if the distance is that small.
    let checked = || {
        let xsf = prefactor * series_eval(lopez_temme_series_generator(p, q, c, z));
        let distance = (xsf - swapped.value).norm() / swapped.value.norm();
        let confirmed = if distance <= swapped_error {
            xsf
        } else {
            swapped.value
        };
        // Both branches carry the swapped series' cancellation estimate.
        (swapped.is_usable() && distance <= USABLE_ERROR).then_some(Cancelled {
            value: confirmed,
            ..swapped
        })
    };
    let preferred = if 4.0 * swapped.cancellation < series.cancellation {
        certified.or_else(checked).or(primary)
    } else {
        primary.or(certified).or_else(checked)
    };
    preferred.unwrap_or(Cancelled {
        value: C64::NAN,
        cancellation: f64::INFINITY,
    })
}

/// The Lopez-Temme series and its estimated cancellation, once a tail bound holds for a pair of
/// terms within `max_terms` terms, or `None` (always unless a, b > 0 and b < c)
fn lopez_temme_paired(a: f64, b: f64, c: f64, z: C64, max_terms: u64) -> Option<Cancelled> {
    if !(a > 0.0 && a.is_finite() && b > 0.0 && b < c && c.is_finite()) {
        return None;
    }
    let mut terms = lopez_temme_series_generator(a, b, c, z);
    // Unlike in xsf, bound both tails using decreasing absolute beta moments.
    // For odd moments, reflection gives a beta-weight difference of fixed sign.
    let w2 = (z / (z - 2.0)).norm_sqr();
    let upper = a.max(1.0);
    let ratio = |n: f64| w2 * ((upper + n) / (n + 1.0)) * ((upper + n + 1.0) / (n + 2.0));
    // The ratio does not increase with n, so no pair can stop if the last one cannot.
    if ratio((max_terms - 2) as f64) >= 1.0 {
        return None;
    }
    let (mut sum, mut abs_sum) = (C64::ZERO, 0.0);
    for n in (0..max_terms - 1).step_by(2) {
        let even = terms();
        let odd = terms();
        sum += even;
        sum += odd;
        // Unlike in xsf, skip Euclidean norms when the pair is too large to stop.
        // Two bounds √2 with rounding room; half-MAX keeps the norms finite.
        let pair_abs = even.l1_norm() + odd.l1_norm();
        abs_sum += pair_abs;
        let sum_abs = sum.l1_norm();
        if pair_abs.max(sum_abs) <= 0.5 * f64::MAX && pair_abs > 2.0 * HYP2F1_EPS * sum_abs {
            continue;
        }
        let last = even.norm() + odd.norm();
        let tol = sum.norm() * HYP2F1_EPS;
        if !last.is_finite() || !tol.is_finite() {
            return None;
        }
        if last < tol {
            let ratio = ratio(n as f64);
            if last * ratio < tol * (1.0 - ratio) {
                return Some(Cancelled {
                    value: sum,
                    cancellation: abs_sum / sum_abs,
                });
            }
        }
    }
    None
}

/// The parameters (p, q) of the Lopez-Temme series F(p, q; c; z) for F(a, b; c; z), its
/// prefactor, and the Euler transform prefactor if that applies
fn lopez_temme_form(a: f64, b: f64, c: f64, z: C64) -> (f64, f64, C64, Option<C64>) {
    /* This condition for applying Euler Transformation (DLMF 15.8.1)
     * was determined empirically to work better for this case than that
     * used in Zhang and Jin's implementation for |z| < 0.9,
     *  real(z) >= 0. */
    if (c - a <= a && c - b < b) || (c - a < a && c - b <= b) {
        let prefactor = (1.0 - z * 0.5).powf(a - c); // Lopez-Temme prefactor
        let euler = (1.0 - z).powf(c - a - b); // Euler transform prefactor.
        return (c - a, c - b, prefactor, Some(euler));
    }
    (a, b, (1.0 - z * 0.5).powf(-a), None) // Lopez-Temme prefactor.
}

// Term roundoff and, for the double-double retry, the scaled gamma ratio and its relative error.
type LimitBound = (f64, Option<(f64, f64)>);

// Unlike in xsf, `settled` or a recovered gamma ratio sums the series with `series_eval_settled`.
fn hyp2f1_transform1_limiting_case<
    T: Real,
    Z: Copy + Default + Into<C64> + Add<Output = Z> + Mul<Output = Z>,
>(
    [a, b, c]: [f64; 3],
    z: C64,
    settled: bool,
    bound: Option<LimitBound>,
    complex: impl Fn(T, T) -> Z,
) -> Bounded {
    let (eps, scaled_ratio) = bound.unwrap_or((f64::EPSILON, None));
    /* 1 - z transform in limiting case where c - a - b approaches an integer m. */
    let m = (c - a - b).round();
    // Γ(c) / (Γ(a) Γ(b)) for c near a + b + m and m ≥ 0.
    // Unlike in xsf, cancel it as four gammas if the ratio over- or underflows.
    // (in the order of a and b whose rising factorial is representable, if any)
    let recover = |ratio: f64, a: f64, b: f64, m: f64| {
        if ratio.is_finite() && ratio != 0.0 {
            return (ratio, None);
        }
        [(a, b), (b, a)]
            .into_iter()
            .map(|(a, b)| {
                let gammas = four_gammas_estimate(c, 1.0, a, b + m + 1.0);
                (gammas.value * poch(b, m + 1.0), gammas.error)
            })
            .find(|(value, _)| value.is_finite() && *value != 0.0)
            .map_or((ratio, None), |(value, error)| (value, Some(error)))
    };
    let mut result = C64::ZERO;
    let w = 1.0 - z;
    // Unlike in xsf, a bounded sum takes w^m with `cpow_integral` and bounds the rounding of the
    // finite sum and its gammas, which must be normal.
    let power = if bound.is_some() {
        cpow_integral(w, Dd::new(m))
    } else {
        w.powf(m)
    };
    let finite_sum = |terms, gammas: Estimate<f64>, scale: f64| {
        let n = m.abs();
        if bound.is_none() {
            return (series_eval_finite(terms, n as u64), 0.0);
        }
        let mut weight = 0.0;
        let sum = series_eval_finite(weighted(terms, &mut weight), n as u64);
        let rounding = gammas.error + f64::EPSILON * SERIES_ROUNDOFF * n;
        let error = if gammas.value.is_normal() {
            scale * weight * rounding
        } else {
            f64::INFINITY
        };
        (sum, error)
    };
    let (prefactor, parameters, prefactor_error, finite_error) = if m >= 0.0 {
        let finite_error = if m != 0.0 {
            let series_generator = hypergeometric_series_generator(a, b, 1.0 - m, w);
            let gammas = four_gammas_estimate(m, c, a + m, b + m);
            let (sum, error) = finite_sum(series_generator, gammas, gammas.value.abs());
            result += sum * gammas.value;
            error
        } else {
            0.0
        };
        let direct = || recover(gamma(c) / (gamma(a) * gamma(b)), a, b, m);
        let (gammas, error) = scaled_ratio.map_or_else(direct, |(ratio, err)| (ratio, Some(err)));
        let prefactor = power * (neg_one_pow(m + 1.0) * gammas);
        (prefactor, [a + m, b + m, m], error, finite_error)
    } else {
        let gammas = four_gammas_estimate(-m, c, a, b);
        result = power * gammas.value;
        let series_generator1 = hypergeometric_series_generator(a + m, b + m, 1.0 + m, w);
        let (sum, finite_error) = finite_sum(series_generator1, gammas, result.norm());
        result *= sum;
        let direct = || recover(gamma(c) * (rgamma(a + m) * rgamma(b + m)), a + m, b + m, -m);
        let (gammas, error) = scaled_ratio.map_or_else(direct, |(ratio, err)| (ratio, Some(err)));
        let prefactor = neg_one_pow(m + 1.0) * gammas;
        (c64(prefactor, 0.0), [a, b, -m], error, finite_error)
    };
    let (mut series_generator, psi, log) =
        hyp2f1_transform1_limit_series_generator(parameters, w, complex);
    let mut roundoff_terms = HYP2F1_MAXITER as f64;
    let (series, series_error) = if bound.is_some() {
        let (radius, log_norm) = (w.norm(), log.norm());
        let seed_error = scaled_ratio.map(|_| {
            let psi_scale = psi[0].abs() + psi[1].abs() + 2.0 * (-a.min(b)).ln_1p();
            16.0 * f64::EPSILON * (psi_scale + log_norm + 1.0)
        });
        let with_seed = |error, norm| seed_error.map_or(error, |seed| error + norm * seed);
        let (mut digamma_roundoff, mut error, mut tail) = (0.0, 0.0, f64::INFINITY);
        let mut factors = Z::default();
        let series = series_eval_settled(HYP2F1_MAXITER, |k| {
            let (term, factor, d) = series_generator();
            digamma_roundoff += eps * d.into_iter().map(f64::abs).sum::<f64>();
            let factor_norm = factor.into().norm();
            let roundoff = (digamma_roundoff + eps * log_norm) * factor_norm;
            error += roundoff;
            // The common seed error scales by the unweighted sum.
            if seed_error.is_some() {
                factors = factors + factor;
                roundoff_terms = k + 1.0;
            }
            // Past both upper poles, the factor ratios are bounded by radius.
            if k > (-a).max(-b) {
                let slope = 1.0 / (a + k) + 1.0 / (b + k);
                let head = term.into().norm() + roundoff + factor_norm * slope / (1.0 - radius);
                tail = geometric_tail(with_seed(head, factor_norm), radius);
            }
            (term, tail.is_finite())
        });
        (series, prefactor.norm() * with_seed(error + tail, factors.into().norm()))
    } else if settled || prefactor_error.is_some() {
        (series_eval_settled(HYP2F1_MAXITER, |_| (series_generator().0, true)), 0.0)
    } else {
        (series_eval_cancellation(|| series_generator().0.into()), 0.0)
    };
    let abs_sum = result.norm() + prefactor.norm() * series.value.norm() * series.cancellation;
    result += prefactor * series.value;
    let lost = cancellation(abs_sum, result);
    // Unlike in xsf, a cancelled or scaled ratio gives NaN if the sum loses 2/3 of the digits.
    if prefactor_error.is_some() && eps * lost >= f64::EPSILON.cbrt() {
        result = C64::NAN;
    }
    let series = Cancelled {
        value: result,
        cancellation: lost,
    };
    let error = eps * lost * result.norm() * roundoff_terms
        + prefactor_error.unwrap_or(0.0) * result.norm()
        + series_error
        + finite_error;
    Bounded { series, error }
}

/// The product of the gamma functions at `num` divided by that at `den`, or 0 at a pole
fn gamma_ratio<const N: usize, const M: usize>(num: [Dd; N], den: [Dd; M]) -> ScaledC64 {
    // (directly where that tends to be more accurate, as in `four_gammas`)
    let (num_f64, den_f64) = (num.map(f64::from), den.map(f64::from));
    if in_direct_gamma_range(num_f64.into_iter().chain(den_f64)) {
        let direct = num_f64.map(gamma).iter().product::<f64>()
            * den_f64.map(rgamma).iter().product::<f64>();
        if direct.is_normal() {
            return ScaledC64::from(c64(direct, 0.0)).normalized();
        }
    }
    mul_gamma_ratio(num, den, || Scaled::new(1.0, 0, 0.0)).map_or(ScaledC64::from(C64::ZERO), |y| {
        let Scaled { m, e, .. } = fold_exp(y);
        ScaledC64 {
            mantissa: c64(m, 0.0),
            exponent: e.into(),
        }
    })
}

/// The generator, adding the norm of its k-th term (from 1) times k to `abs_sum`
fn weighted<'s>(mut g: impl FnMut() -> C64 + 's, abs_sum: &'s mut f64) -> impl FnMut() -> C64 + 's {
    let mut k = 0.0;
    move || {
        let term = g();
        k += 1.0;
        *abs_sum += k * term.norm();
        term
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

/// The sum of the (value, sum of absolute terms, exponent) parts at the largest exponent of a
/// nonzero part, and its estimated cancellation as in `series_eval_cancellation`
fn sum_scaled_parts(parts: [(C64, f64, f64); 2]) -> (ScaledC64, f64) {
    let exponent = parts
        .iter()
        .filter_map(|&(part, _, exponent)| (part != C64::ZERO).then_some(exponent))
        .reduce(f64::max)
        .unwrap_or(0.0);
    let [(first, first_abs), (second, second_abs)] =
        parts.map(|(part, part_abs, part_exponent)| {
            let shift = part_exponent - exponent;
            let part = ScaledC64 {
                mantissa: part,
                exponent: shift,
            };
            (part.to_c64(), ldexp_sat(part_abs, shift))
        });
    let mantissa = first + second;
    (ScaledC64 { mantissa, exponent }, cancellation(first_abs + second_abs, mantissa))
}

#[cold]
fn hyp2f1_euler_cut_lip(a: f64, b: f64, c: f64, z: C64) -> Option<C64> {
    // Bound the cost of the extra compensated polynomial evaluation.
    const MAX_DEGREE: f64 = 32.0;
    let terminating = |a: f64, b: f64| {
        let (p, low) = two_sum(c, -b);
        let n = -p;
        ((1.0..=MAX_DEGREE).contains(&n) && n.fract() == 0.0 && low == 0.0 && 0.0 < a && a < c)
            .then_some((n, a))
    };
    let (n, a) = terminating(a, b).or_else(|| terminating(b, a))?;
    let d = Dd::new(-n) - a;
    let nearest = d.hi.round();
    let delta = (d - nearest).hi;
    if !(delta != 0.0 && delta.abs() < 0.5 && delta.abs() <= f64::EPSILON * d.hi.abs()) {
        return None;
    }
    let phase = c64(cospi(delta), -z.im.signum() * sinpi(delta));
    let polynomial = hyp2f1_poly_dd(-n, Dd::new(c) - a, c, z.re)?;
    let r = Dd::new(z.re) - 1.0;
    let certified_lip = z.im == 0.0 || {
        // For these ordinates, |1 - z*t| <= x on the vertical segment for 0 <= t <= 1.
        // The beta integral (DLMF 15.6.1) then bounds |P'| by n*x^(n-1).
        // The normalized power contributes |d P|/(x-1).
        let (p, _) = polynomial.to_f64();
        let shift = z.im.abs() * (n * z.re.powf(n - 1.0) + d.hi.abs() * p.abs() / r.hi);
        let limit = f64::EPSILON / 4.0 * p.abs() * phase.re.abs().min(phase.im.abs());
        p.is_normal() && limit.is_normal() && shift <= limit
    };
    let polynomial = certified_lip.then_some(polynomial)?;
    let (v, err) = polynomial.with_l(d * ln_dd(r)).to_f64();
    let value = phase * (neg_one_pow(nearest) * v);
    ([value.re.abs(), value.im.abs()]
        .into_iter()
        .all(|a| (2.0 * f64::MIN_POSITIVE..=0.5 * f64::MAX).contains(&a))
        && err <= 8.0 * f64::EPSILON)
        .then_some(value)
}

const CERT_U: f64 = f64::EPSILON / 2.0;
const OUTWARD: f64 = 1.0 + 32.0 * CERT_U;
// Floors keep the products of nonnegative enclosure factors normal.
const CERT_FLOOR: f64 = pow2(-400);

fn seed_series(a: f64, b: f64, c: f64, z: C64) -> Option<C64> {
    let (mut sum, mut term) = (C64::ONE, C64::ONE);
    let radius = z.norm() * OUTWARD;
    for j in 0..HYP2F1_MAXITER {
        let j = j as f64;
        let p = (a + j) / (1.0 + j);
        let q = (b + j) / (c + j);
        let rho = radius * p.max(1.0) * q.max(1.0);
        if rho < 1.0 && term.l1_norm() * rho <= CERT_U * sum.l1_norm() * (1.0 - rho) {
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

// Only used for bounded inputs. The normal floor also covers a subnormal squared modulus.
fn mod_upper(z: C64) -> f64 {
    (z.re.mul_add(z.re, z.im * z.im).max(f64::MIN_POSITIVE)).sqrt() * OUTWARD
}

fn steps_for_c_down(a: f64, b: f64, c: f64) -> Option<usize> {
    let shift = (a.max(b) - c).floor() + 1.0;
    if shift >= HYP2F1_MAXITER as f64 {
        return None;
    }
    let n = shift as usize;
    let (_, low) = two_sum(c, (n + 1) as f64);
    let t = c + n as f64;
    // Lower-index arguments have the same dyadic fractional part and no coarser
    // grid than c or c+n+1. Check the outer endpoint exactly, without a lattice cutoff.
    (low == 0.0 && t >= a.max(b)).then_some(n)
}

// DLMF 15.5.18, with t=c+k and F_t=F(a,b;t;z):
// F_(t-1) = ((1-l*z)*F_t + β*z*F_(t+1))/(1-z).
// Carry an absolute bound over the vertical segment of width `vertical` from z.
#[cold]
fn c_down(a: f64, b: f64, c: f64, z: C64, vertical: f64) -> Option<(C64, f64)> {
    let n = steps_for_c_down(a, b, c)?;
    let r = (mod_upper(z) + vertical) * OUTWARD;
    let k = (1..=4).find(|&k| r <= 1.0 - pow2(-k))?;
    // At a seed with t >= max(a,b), the absolute series is at most
    // (1-r)^(-min(a,b)), by comparison with the binomial series.
    let e = f64::from(k) * a.min(b).ceil();
    if e > 1023.0 {
        return None;
    }
    let (mut u, mut v) = (pow2(e as i32), pow2(e as i32));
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
        // t and d are exact, and nonzero beta factors stay normal under the
        // shift cap. The coefficient 1-l*z needs an additive allowance for cancellation.
        let l_error = 16.0 * CERT_U * ((2.0 * t).abs() + 1.0 + a + b) / d.abs();
        let p_error = l_error * r + 8.0 * CERT_U * (1.0 + l.abs() * r);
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

// The true component is at most `bound` in magnitude. If the
// candidates are separated by more than twice the resulting error radius,
// the triangle inequality proves that the replacement is closer.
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
    let scaled = tiny != 0.0 && tiny < f64::MIN_POSITIVE.sqrt() * f64::EPSILON.sqrt();
    let (value, re_bound, im_bound) = if scaled {
        let real_z = c64(z.re, 0.0);
        // Enlarge the segment to keep the coefficient bounds in normal range.
        let vertical = tiny.max(CERT_FLOOR);
        // DLMF 15.5.1: F'=(ab/c)F(a+1,b+1;c+1). Use the same
        // enclosure on the shifted function over the segment.
        let [(ap, da), (bp, db), (cp, dc)] = [a, b, c].map(|v| two_sum(v, 1.0));
        if da != 0.0 || db != 0.0 || dc != 0.0 {
            return None;
        }
        let (f, u) = c_down(a, b, c, real_z, vertical)?;
        closer_component(f.re, current.re, u)?;
        let (shifted, shifted_u) = c_down(ap, bp, cp, real_z, vertical)?;
        let scale = (a * b).max(CERT_FLOOR) / c.abs() * OUTWARD;
        let im_bound = ((scale * shifted_u * OUTWARD) * tiny).next_up();
        (c64(f.re, ((a * b) / c) * shifted.re * z.im), u, im_bound)
    } else {
        let (f, u) = c_down(a, b, c, z, 0.0)?;
        (f, u, if tiny == 0.0 { 0.0 } else { u })
    };
    Some(c64(
        closer_component(value.re, current.re, re_bound)?,
        closer_component(value.im, current.im, im_bound)?,
    ))
}

// Requires c > 0 so the ratio bound can divide by c + k directly.
fn gauss_series_bounded(a: f64, b: f64, c: f64, z: C64) -> (Cancelled, f64) {
    let ratio_bound = |k: f64| {
        let (p, q) = ((a + k).abs() / (k + 1.0), (b + k).abs() / (c + k));
        let ratio = if a > 0.0 && c > a + b {
            // For f2 with c > a + b, the product's positive excess over 1 decreases.
            // This needs b > 0 too, as for f2 = F(1-a,1-b;2-c;z) with the caller's a, b < 0.
            (p * q).max(1.0)
        } else {
            // For w3 or if rounding closes the f2 gap, bound each factor separately.
            p.max(1.0) * q.max(1.0)
        };
        z.norm() * OUTWARD * ratio
    };
    series_eval_bounded(hypergeometric_series_generator(a, b, c, z), ratio_bound)
}

fn hyp2f1_negative_c_positive_ab(a: f64, b: f64, c: f64, z: C64) -> Option<(C64, f64)> {
    let w = 1.0 - z;
    // For |1 - z| > 1, this is NaN unless the terms first decrease below the tolerance.
    let w3 = series_eval_tail(hypergeometric_series_generator(a, b, a + b + 1.0 - c, w));
    hyp2f1_negative_c_connection(a, b, c, z, w, w3, || {
        series_eval_tail(hypergeometric_series_generator(1.0 - a, 1.0 - b, 2.0 - c, z))
    })
}

fn hyp2f1_negative_c_bounded(a: f64, b: f64, c: f64, z: C64) -> Option<(C64, f64)> {
    let w = 1.0 - z;
    let d = f64::from(Dd::new(a) + b - c + 1.0);
    let w3 = if w.norm_sqr() >= 1.0 {
        // Unlike in xsf, use the convergent Lopez-Temme series and bound its beta moments.
        let r = (w / (w - 2.0)).norm() * OUTWARD;
        if r >= 1.0 {
            return None;
        }
        let bound = |k: f64| r * ((a + k).abs() / (k + 1.0)).max(1.0) * (1.0 - 2.0 * b / (d + k));
        let (mut s, tail) = series_eval_bounded(lopez_temme_series_generator(a, b, d, w), bound);
        s.value *= (1.0 - w * 0.5).powf(-a);
        s.cancellation += 2.0 * (1.0 - a);
        (s, tail)
    } else {
        gauss_series_bounded(a, b, d, w)
    };
    hyp2f1_negative_c_connection(a, b, c, z, w, w3, || {
        gauss_series_bounded(1.0 - a, 1.0 - b, 2.0 - c, z)
    })
}

// DLMF 15.10.17 solved for w1 = F(a,b;c;z), with w2 = z^(1-c) (1-z)^(c-a-b) F(1-a,1-b;2-c;z)
// (DLMF 15.10.12, 15.8.1), w3 = F(a,b;a+b+1-c;1-z), and Γ(c-1) by reflection (DLMF 5.5.3),
// and an estimated bound of its absolute error. For a, b > 0 > c, the gamma ratios are positive
// except for the sine.
// For a, b < 0, also include the signs of Gamma(a + 1) and Gamma(b + 1).
fn hyp2f1_negative_c_connection(
    a: f64,
    b: f64,
    c: f64,
    z: C64,
    w: C64,
    (w3, w3_tail): (Cancelled, f64),
    eval_f2: impl FnOnce() -> (Cancelled, f64),
) -> Option<(C64, f64)> {
    if !(w3.value.is_finite() && w3_tail.is_finite()) {
        return None;
    }
    let (f2, f2_tail) = eval_f2();
    // The gamma ratios can over- or underflow where the terms do not, so keep their logs.
    let one_c = -Dd::new(c) + 1.0;
    let (a1, b1) = (one_c + a, one_c + b);
    let one = || Scaled::new(1.0, 0, 0.0);
    let g1 = mul_gamma_ratio([a1, b1], [a1 + b, one_c], one)?;
    // (with Γ(a) = Γ(a + 1) / a, as `ln_gamma` fails at a subnormal a)
    let (a_1, b_1) = (Dd::new(a) + 1.0, Dd::new(b) + 1.0);
    let g2 = mul_gamma_ratio([a1, b1], [a_1, b_1, one_c, one_c + 1.0], one)?;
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
    Some((t1 + t2, t1.norm() * t1_error + t2.norm() * t2_error))
}

// Unlike in xsf, retry with the negative-c connection when its series have positive denominators.
#[inline]
fn hyp2f1_negative_c_estimate(a: f64, b: f64, c: f64, z: C64, r: f64) -> Option<Estimate> {
    if !(c < 0.0 && a < 0.0 && b < 0.0 && c < a + b && r < 1.0) {
        return None;
    }
    hyp2f1_negative_c_bounded(a, b, c, z)
        .map(|(alt, error)| Estimate { value: alt, error })
        .filter(Estimate::resolved)
}

#[inline]
fn hyp2f1_negative_c_retry(a: f64, b: f64, c: f64, z: C64, r: f64, value: C64) -> C64 {
    hyp2f1_negative_c_estimate(a, b, c, z, r).map_or(value, |check| check.keep_if_close(value))
}

// Leave room to cross the lower pole.
const CENTERED_MAXITER: u64 = 2 * HYP2F1_MAXITER;

fn centered_tail_ratio(r: f64, slope: f64, excess: f64, spread: f64, k: f64, d: f64) -> f64 {
    (r * (slope.abs() + excess / d) + r * r * spread * (k / d)) * OUTWARD
}

/// For beta moments about s, integration by parts gives
/// (c+k) mu_(k+1) = (b-c*s+k*(1-2*s)) mu_k + k*s*(1-s) mu_(k-1).
// Unlike in xsf, sum weighted beta moments with a roundoff and tail estimate.
fn centered_series(
    a: f64,
    b: f64,
    c: f64,
    z: C64,
    s: f64,
    gauss_min_sum: Option<f64>,
) -> Option<Estimate> {
    let (pz, spread) = (z * s, s * (1.0 - s));
    let w = z / (1.0 - pz);
    let r = w.norm() * OUTWARD;
    if !(r * s.max(1.0 - s) < 1.0 && -c < (CENTERED_MAXITER - 1) as f64) {
        return None;
    }
    let (offset, slope) = (Dd::new(b) - Dd::new(c) * s, 1.0 - Dd::new(s) * 2.0);
    let excess = (offset - slope * c).hi.abs();
    let [mut prev, mut term, mut sum] = [C64::ZERO, C64::ONE, C64::ZERO].map(Estimate::from);
    let mut prev_ratio = C64::ZERO;
    // Unlike in xsf, bound Gauss addition errors on the scale of the imaginary sum.
    let mut im_error = 0.0;
    // Estimate 64u for the w factors, coefficients, complex products and adds.
    let roundoff = 64.0 * CERT_U;
    for k in 0..CENTERED_MAXITER {
        let k = k as f64;
        let d = c + k;
        let (mass, prev_mass) = (term.value.norm(), prev.value.norm());
        sum = sum + term;
        let sum_mass = sum.value.norm();
        sum.error = (sum.error + f64::EPSILON * sum_mass) * OUTWARD;
        if gauss_min_sum.is_some() {
            im_error = (im_error + term.error + f64::EPSILON * sum.value.im.abs()) * OUTWARD;
        }
        if !sum.error.is_finite() {
            break;
        }
        // Past the pole, the binomial factors are at most one.
        if d > 0.0 {
            let rho = centered_tail_ratio(r, slope.hi, excess, spread, k, d);
            // Summing the recurrence gives T ≤ ρ*(|t_k| + |t_(k-1)| + T) with term errors.
            let tail = geometric_tail(mass + term.error + prev_mass + prev.error, rho);
            if tail <= f64::EPSILON * sum_mass {
                if gauss_min_sum.is_some()
                    && !z.is_real()
                    && (sum.error + tail >= sum.value.re.abs()
                        || im_error + tail >= sum.value.im.abs())
                {
                    return None;
                }
                let power = pfaff_power(a, pz);
                let (scale, value) = (power.norm(), power * sum.value);
                // Estimate 8u for log, exp, sin_cos and products, scaled by log and phase sizes.
                let rounding = 8.0 * CERT_U * (1.0 + a.abs() * (1.0 + (1.0 - pz).ln().norm()));
                return (scale.is_normal() && value.linf_norm().is_normal()).then_some(Estimate {
                    value,
                    error: (sum.error + tail) * scale + rounding * value.norm(),
                });
            }
            // Unlike in xsf, reject Gauss tails that cannot meet the series budget.
            if k >= -b
                && gauss_min_sum.is_some_and(|min| {
                    min > sum_mass + sum.error + geometric_tail(mass + term.error, r)
                })
            {
                break;
            }
        }
        let ratio = w * ((a + k) / (k + 1.0));
        let p = ratio * ((offset + slope * k).hi / d);
        let q = (ratio * prev_ratio) * (spread * (k / d));
        let (x, y) = (p * term.value, q * prev.value);
        let error = (1.0 + roundoff) * (p.norm() * term.error + q.norm() * prev.error)
            + roundoff * (x.norm() + y.norm())
            + f64::MIN_POSITIVE * mass.max(prev_mass).max(1.0);
        let next = Estimate {
            value: x + y,
            error,
        };
        (prev, term, prev_ratio) = (term, next, ratio);
    }
    None
}

#[cold]
fn hyp2f1_centered_retry(a: f64, b: f64, c: f64, z: C64, value: C64) -> C64 {
    if !(a < 0.0 && b < 0.0 && c < a + b) {
        return value;
    }
    let (lo, hi) = (a.min(b), a.max(b));
    let orders = [(lo, hi), (hi, lo)];
    let order_count = if lo == hi { 1 } else { 2 };
    [[0.5; 2], [hi / c, lo / c], [1.0; 2]]
        .into_iter()
        .find_map(|centers| {
            orders
                .into_iter()
                .take(order_count)
                .zip(centers)
                .filter_map(|((a, b), s)| centered_series(a, b, c, z, s, None))
                .filter(Estimate::accurate)
                .min_by(|x, y| x.error.total_cmp(&y.error))
        })
        .map_or(value, |check| check.keep_if_close(value))
}

/// The Pfaff transform (1 - z)^(-b) F(b, c - a; c; z / (z - 1)) (DLMF 15.8.1) for b < 0 < a,
/// c < a and Re z < 1/2, or with a and b swapped, and the estimated cancellation of its series, if
/// that sum is finite
//
// Its upper parameters are then both negative. For 0 < c, and k >= 1, each of its series
// coefficients is smaller in magnitude than that of the transform in a, as |b + k| < c - b + k
// and |c - a + k| < a + k. From k = max(-b, a - c) on, its term ratios are below |w| for the
// argument w, so a term below HYP2F1_EPS (1 - |w|) there leaves an omitted tail below
// HYP2F1_EPS. For c < 0, the sum only stops there, as a denominator c + k near zero can make the
// later terms large after a small one.
fn hyp2f1_pfaff_negative(a: f64, b: f64, c: f64, z: C64) -> Option<Cancelled> {
    let (a, b) = if a < b { (b, a) } else { (a, b) };
    if !(b < 0.0 && 0.0 < a && c < a) {
        return None;
    }
    let w = z / (z - 1.0);
    let w_abs = w.norm();
    if !(w_abs < 1.0) {
        return None;
    }
    let series_generator = hypergeometric_series_generator(b, c - a, c, w);
    let tol = HYP2F1_EPS * (1.0 - w_abs);
    let first = if c < 0.0 { (-b).max(a - c) } else { 0.0 };
    let (series, _) = series_eval_conditioned(series_generator, tol, first);
    // (times the power from z with a separate scale, as rounding 1 - z can lose all digits of the
    // power for a large b, and it can overflow alone)
    series.value.is_finite().then(|| Cancelled {
        value: (power::one_minus_z_pow_sqrt(z, -b) * series.value).to_c64(),
        ..series
    })
}

/// `hyp2f1_pfaff_negative` if `series` loses more than HYP2F1_EPS to cancellation, and it cancels
/// less and is accurate
fn hyp2f1_pfaff_negative_retry(
    a: f64,
    b: f64,
    c: f64,
    z: C64,
    series: Cancelled,
) -> Option<Cancelled> {
    if !series.is_lossy() {
        return None;
    }
    hyp2f1_pfaff_negative(a, b, c, z)
        .filter(|p| p.cancellation < series.cancellation && p.is_accurate())
}

// The Pfaff series (DLMF 15.8.1) minus its b = 0 terms, so the small correction to 1 survives.
#[cold]
fn hyp2f1_pfaff_small_negative(a: f64, b: f64, c: f64, z: C64) -> Option<C64> {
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

/// (1 - z)^(-e) F(p, q; c; x) if resolved, with the relative error `rounding` of later terms
fn gauss_form([p, q, c]: [f64; 3], z: C64, x: C64, e: f64, rounding: f64) -> Option<Estimate> {
    let x_abs = x.norm();
    let [zero, root] = growth_bounds(([[p, q, c]], x_abs));
    let first = zero.max(root) + 1.0;
    if !(x_abs < 1.0 && first < HYP2F1_MAXITER as f64) {
        return None;
    }
    let series = gauss_series_conditioned(p, q, c, x, HYP2F1_EPS, first)?;
    let value = power::pow_1mz(z, -e) * series.value;
    // A subnormal power or product has an absolute rounding error up to DENORM_MIN.
    let error = (f64::EPSILON * series.cancellation + rounding) * value.norm()
        + DENORM_MIN * (series.value.norm() + 1.0);
    let estimate = Estimate { value, error };
    estimate.resolved().then_some(estimate)
}

/// The `pole_rounding` of c - p, if inexact
fn difference_rounding(c: f64, p: f64) -> f64 {
    match two_sum(c, -p) {
        (_, 0.0) => 0.0,
        (difference, _) => pole_rounding(difference),
    }
}

/// Check a `lossy` value for c < 0 and |z| < 1 with the Gauss series and its Euler and Pfaff
/// transforms (DLMF 15.8.1)
fn hyp2f1_negative_c_forms(a: f64, b: f64, c: f64, z: C64, value: C64, lossy: bool) -> C64 {
    if !(lossy && c < 0.0 && z.norm_sqr() < 1.0) {
        return value;
    }
    let form = |p, q, x, e, rounding| gauss_form([p, q, c], z, x, e, rounding);
    let (ra, rb) = (difference_rounding(c, a), difference_rounding(c, b));
    let w = z / (z - 1.0);
    let gauss = || form(a, b, z, 0.0, 0.0);
    let euler = || form(c - a, c - b, z, a + b - c, ra.max(rb));
    let pfaff_a = || form(a, c - b, w, a, rb);
    let pfaff_b = || form(b, c - a, w, b, ra);
    // (the faster converging first)
    let forms: [&dyn Fn() -> Option<Estimate>; 4] = if w.norm_sqr() < z.norm_sqr() {
        [&pfaff_a, &pfaff_b, &gauss, &euler]
    } else {
        [&gauss, &euler, &pfaff_a, &pfaff_b]
    };
    // The first form within `CONTINUED_ROUNDOFF`, else the least lossy one
    let relative = |form: &Estimate| form.error / form.value.norm();
    let mut best: Option<Estimate> = None;
    for form in forms.into_iter().filter_map(|form| form()) {
        if relative(&form) <= CONTINUED_ROUNDOFF {
            return form.keep_if_close(value);
        }
        if best.is_none_or(|least| relative(&form) < relative(&least)) {
            best = Some(form);
        }
    }
    best.map_or(value, |form| form.keep_if_close(value))
}

/// F(a, b; c; z) in the Maclaurin region: the Gauss series (DLMF 15.2.1), after the Euler
/// transformation (DLMF 15.8.1) where it applies.
/// Also report whether it is lossy.
fn hyp2f1_maclaurin(a: f64, b: f64, c: f64, z: C64, z_abs: f64) -> (C64, bool) {
    /* Apply Euler Hypergeometric Transformation (DLMF 15.8.1) to reduce
     * size of a and b if possible. We follow Zhang and Jin's
     * implementation [1] although there is very likely a better heuristic
     * to determine when this transformation should be applied. As it
     * stands, this hurts precision in some cases. */
    // The guard compares signed values, so both magnitudes can grow (a = 0.375, b = 0.25,
    // c = -0.6875 gives c - a = -1.0625, c - b = -0.9375).
    if c - a < a && c - b < b {
        // Unlike in xsf, for a, b < 0 and c < -2, first try a tail-bounded Pfaff series.
        if c < -2.0
            && a < 0.0
            && b < 0.0
            && let Some(value) = hyp2f1_pfaff_small_negative(a, b, c, z)
        {
            return (value, false);
        }
        let prefactor = (1.0 - z).powf(c - a - b);
        // Unlike in xsf, check Euler roundoff and try a recurrence and connection if needed.
        if a > 0.0 && b > 0.0 && c < 0.0 {
            let value = maclaurin_euler_negative_c(a, b, c, z, prefactor);
            // Unlike in xsf, check the result with the centered Pfaff series.
            return (hyp2f1_rounded_pole_retry(a, b, c, z, value), false);
        }
        // Unlike in xsf, account for the rounding of `c - a` or `c - b` near a nonpositive
        // integer, as the later terms are proportional to their distance to it.
        let rounding = pole_rounding(c - a).max(pole_rounding(c - b));
        let series = hypergeometric_series(c - a, c - b, c, z, rounding);
        let mut value = prefactor * series.value;
        // Unlike in xsf, retry a nonfinite Euler result, or one past the continuation threshold.
        if series.is_continued() || !value.is_finite() {
            if let Some(check) = hyp2f1_negative_c_estimate(a, b, c, z, z_abs) {
                value = check.keep_if_close(value);
                if value == check.value
                    && check.error <= CONTINUED_ROUNDOFF * check.value.linf_norm()
                {
                    return (value, false);
                }
            }
            // Unlike in xsf, retry a cancelled Euler series with centered beta moments.
            value = hyp2f1_centered_retry(a, b, c, z, value);
        }
        // Unlike in xsf, check the result with the centered Pfaff series.
        let value = hyp2f1_rounded_pole_retry(a, b, c, z, value);
        return (value, series.is_continued());
    }
    let series = hypergeometric_series(a, b, c, z, 0.0);
    // Unlike in xsf, retry a lossy negative-c result with Pfaff in a negative upper parameter.
    let series = if c < 0.0 {
        hyp2f1_pfaff_negative_retry(a, b, c, z, series).unwrap_or(series)
    } else {
        series
    };
    // Unlike in xsf, also try the paired 1 - z series if the Maclaurin series cancels.
    let value =
        hyp2f1_near_balance_retry(a, b, c, 1.0 - z, series.value.into(), series.cancellation, true)
            .value;
    (value, series.is_continued())
}

fn maclaurin_euler_negative_c(a: f64, b: f64, c: f64, z: C64, prefactor: C64) -> C64 {
    let mut series_generator = hypergeometric_series_generator(c - a, c - b, c, z);
    let (mut mass, mut terms) = (0.0, 0.0);
    let sum = series_eval(|| {
        let term = series_generator();
        mass += term.l1_norm();
        terms += 1.0;
        term
    });
    let value = prefactor * sum;
    if 8.0 * CERT_U * terms * mass <= HYP2F1_RECUR_TOL * sum.l1_norm() {
        return value;
    }
    let current = certified_c_down(a, b, c, z, value).unwrap_or(value);
    // Keep a current component if it agrees with the connection within twice the estimated error.
    match hyp2f1_negative_c_positive_ab(a, b, c, z) {
        Some((alt, error)) if error < alt.norm() => {
            let pick = |alt: f64, current: f64| {
                if (alt - current).abs() <= 2.0 * error {
                    current
                } else {
                    alt
                }
            };
            c64(pick(alt.re, current.re), pick(alt.im, current.im))
        },
        _ => current,
    }
}

/// F(a, b; c; z) in the Lopez-Temme region: the series in powers of z / (z - 2) of
/// Lopez and Temme \[5\].
/// Also report whether the selected value warrants a bounded endpoint check.
fn hyp2f1_lopez_temme(a: f64, b: f64, c: f64, z: C64, z_abs: f64) -> (C64, bool) {
    let (p, q, prefactor, euler) = lopez_temme_form(a, b, c, z);
    let series = lopez_temme_series(p, q, c, z, None);
    let can_try_pfaff = || a < 0.0 && b < 0.0 && c < a + b && z_abs < 1.0;
    // Unlike in xsf, for c < 0, where this series is not continued analytically, use the
    // Pfaff transform in a negative upper parameter instead if this one is lossy and the
    // other cancels less and is accurate.
    let mut tried_bounded_pfaff = false;
    if c < 0.0 {
        if let Some(pfaff) = hyp2f1_pfaff_negative_retry(a, b, c, z, series) {
            return (pfaff.value, !pfaff.value.is_finite() || pfaff.exceeds_endpoint_tolerance());
        }
        // Unlike in xsf, try bounded Pfaff before reordering a severely lossy sum.
        // Its two negative upper parameters are outside the beta endpoint retry.
        if !series.is_accurate() && can_try_pfaff() {
            tried_bounded_pfaff = true;
            if let Some(pfaff) = hyp2f1_pfaff_small_negative(a, b, c, z) {
                return (pfaff, false);
            }
        }
    }
    let selected = if series.is_lossy() {
        lopez_temme_reordered(p, q, c, z, prefactor, series)
    } else {
        Cancelled {
            value: prefactor * series.value,
            ..series
        }
    };
    let value = euler.map_or(selected.value, |euler| euler * selected.value);
    // Unlike in xsf, continue the Maclaurin series analytically if this series cancels.
    // The original sum still decides whether to continue after reordering.
    let mut lossy = selected.exceeds_endpoint_tolerance();
    let value = if series.is_continued() {
        hyp2f1_continuation_estimate(a, b, c, z, value.into()).map_or(value, |f| {
            lossy = f.exceeds_endpoint_tolerance();
            f.value
        })
    } else {
        value
    };
    // Unlike in xsf, retry a nonfinite Lopez-Temme result, or one past the continuation threshold.
    if selected.is_continued() || !value.is_finite() {
        let value = hyp2f1_negative_c_retry(a, b, c, z, z_abs, value);
        // Unlike in xsf, try bounded Pfaff once if the connection leaves a nonfinite result.
        if !tried_bounded_pfaff && !value.is_finite() && can_try_pfaff() {
            return (hyp2f1_pfaff_small_negative(a, b, c, z).unwrap_or(value), false);
        }
        return (value, lossy || !value.is_finite());
    }
    (value, lossy)
}

// The pole step divides the subtraction residual by |c + m|, and later terms can amplify it.
fn tiny_pole_rounding(upper: f64, c: f64, m: f64) -> bool {
    upper.abs() <= SQRT_EPSILON && two_sum(c, -upper).1.abs() > f64::EPSILON * (c + m).abs()
}

// Unlike in xsf, bound the sum needed to certify the Gauss tail within the series budget.
fn gauss_pole_min_sum(a: f64, b: f64, c: f64, z: C64) -> Option<f64> {
    if !(0.0 < a && a <= 1.0 && b < c && c < 0.0) {
        return None;
    }
    let r = z.norm();
    let k = (CENTERED_MAXITER - 1) as f64;
    let d = c + k;
    let rho = centered_tail_ratio(r * OUTWARD, 1.0, c - b, 0.0, k, d);
    if !(d > 0.0 && rho < 1.0) {
        return None;
    }

    // |t_j| <= w_j = r^j |(b)_j/(c)_j|. The weight ratios increase before -c,
    // cross one at (-c-r*b)/(1+r) after the pole, and stay below r past -b.
    let peak = (-(c + r * b) / (1.0 + r)).ceil().min(k);
    let log_r = r.ln();
    let log_weight = |j| j * log_r + lgam(b + j) - lgam(c + j);
    let log_unit = log_weight(0.0);
    let log_peak = log_unit.max(log_weight(peak));
    let width = (k + 1.0).min((-b).ceil() + 1.0 / (1.0 - r));

    // (a)_n/n! >= a*n^(a-1) by log concavity. Compare in units of the peak weight.
    let n = k - 1.0;
    let log_prev = log_weight(n) + (a - 1.0) * n.ln();
    let ratio = r * ((a + n) / k) * ((b + n) / (c + n)).abs();
    let log_min = log_prev + a.ln() + (geometric_tail(1.0 + ratio, rho) / f64::EPSILON).ln();
    if log_min - log_peak > width.ln() {
        None
    } else {
        Some((log_min - log_unit).exp())
    }
}

fn gauss_pole_retry(a: f64, b: f64, c: f64, z: C64, value: C64) -> C64 {
    let Some(min_sum) = gauss_pole_min_sum(a, b, c, z) else {
        return value;
    };
    centered_series(a, b, c, z, 0.0, Some(min_sum))
        .filter(Estimate::accurate)
        .map_or(value, |check| check.keep_if_close(value))
}

#[inline]
fn hyp2f1_rounded_pole_retry(a: f64, b: f64, c: f64, z: C64, value: C64) -> C64 {
    if c < -0.5 && z.re < 0.5 && a.abs().min(b.abs()) <= SQRT_EPSILON {
        let small = if a.abs() <= b.abs() { a } else { b };
        if tiny_pole_rounding(small, c, -c.round()) {
            return hyp2f1_pfaff_pole_retry((a, b), c, z, z / (z - 1.0), value, None, false);
        }
    }
    value
}

#[inline]
fn hyp2f1_pfaff_pole_retry(
    (a, b): (f64, f64),
    c: f64,
    z: C64,
    w: C64,
    value: C64,
    direct_stop: Option<f64>,
    componentwise: bool,
) -> C64 {
    #[cold]
    fn retry(a: f64, b: f64, c: f64, z: C64, mut value: C64, componentwise: bool) -> C64 {
        if let Some(pfaff) = centered_series(a, b, c, z, 1.0, None)
            && pfaff.resolved()
        {
            // Unlike in xsf, check components separately when the smaller one is unresolved.
            let unresolved = pfaff.value.re.abs().min(pfaff.value.im.abs()) <= pfaff.error;
            value = if componentwise && unresolved {
                c64(
                    keep_close_component(value.re, pfaff.value.re, pfaff.error),
                    keep_close_component(value.im, pfaff.value.im, pfaff.error),
                )
            } else {
                pfaff.keep_if_close(value)
            };
            if pfaff.accurate() {
                return value;
            }
        }
        // Unlike in xsf, check a cancelling tail near the smallest convergent center.
        if c < b && a.abs() < -b {
            // For s <= 1/2, convergence needs 2s (|z|^2 - Re z) > |z|^2 - 1.
            let r2 = z.norm_sqr();
            let center = ((r2 - 1.0) / (2.0 * (r2 - z.re)) + 1.0 / 16.0).max(0.0);
            if let Some(check) = centered_series(a, b, c, z, center, None)
                && (check.accurate()
                    || value.is_finite() && (check.value - value).norm() > 2.0 * check.error)
            {
                return check.keep_if_close(value);
            }
        }
        // Unlike in xsf, check a lossy Pfaff transform with the Gauss series past the pole.
        gauss_pole_retry(a, b, c, z, value)
    }

    let m = -c.round();
    let (small, other) = if a.abs() <= b.abs() { (a, b) } else { (b, a) };
    // The centered tail bound uses |a + k| <= k + 1.
    if !(small.abs() <= 1.0 && m < CENTERED_MAXITER as f64) {
        return value;
    }

    let r = w.l1_norm().max(CERT_FLOOR) * OUTWARD;
    let d = (c + m).abs();
    let q = r * (1.0 + other.abs() / (1.0 - d)) * OUTWARD;
    // The pole ratio is at most q/d. Since d >= 2^-53, 0.75^128 / d < 1.
    let growth = |q: f64, steps: f64| {
        if steps >= 128.0 && q <= 0.75 {
            1.0
        } else {
            q.powi(steps as i32).max(f64::MIN_POSITIVE) / d
        }
    };
    let (ratio, growth_to_pole) = if q < 1.0 {
        (q, growth(q, m))
    } else {
        // Outside |k-m| <= h, |c+k| >= |other| and the ratio is at most 2r.
        let h = other.abs().ceil();
        let far = 2.0 * r;
        let early = m - h - 1.0;
        let near = 2.0 * h + 1.0;
        if !(far < 1.0 && early > 0.0) {
            return retry(small, other, c, z, value, componentwise);
        }
        let peak = far.powi(early as i32).max(f64::MIN_POSITIVE) * growth(q, near);
        // Charge the near block and the following geometric tail to a second far tail.
        if !((near + 1.0) * peak * OUTWARD <= 1.0) {
            return retry(small, other, c, z, value, componentwise);
        }
        (far, 1.0)
    };
    let ar = small.abs().max(CERT_FLOOR) * r;
    let first = ar * (1.0 + (other / c).abs()) * OUTWARD;
    let tail = first * (1.0 + growth_to_pole) * OUTWARD / (1.0 - ratio);
    // |a log(1-z)| <= |a| r/(1-r).
    let power = ar / (1.0 - r) * OUTWARD;
    let dist = (value - C64::ONE).l1_norm() * OUTWARD;
    if power < 1.0 && dist + (tail + power) / (1.0 - power) <= f64::EPSILON {
        return value;
    }

    if let Some(last) = direct_stop
        && q < 1.0
        && a.abs() <= 1.0
        && last < m
        && two_sum(c, -b).1 == 0.0
    {
        // Bound the last included term without relying on the computed term's roundoff.
        let head_ratio = mod_upper(w) * (1.0 + (b / (c + last)).abs()) * OUTWARD;
        let term = a.abs().max(CERT_FLOOR) * head_ratio.powi(last as i32).max(CERT_FLOOR);
        let growth = q.powi((m - last) as i32).max(f64::MIN_POSITIVE) / d;
        let tail = geometric_tail(term * (1.0 + growth) * OUTWARD, q).max(f64::MIN_POSITIVE);
        // The Pfaff power has magnitude at most 1/(1-r) for |a| <= 1.
        if tail <= (f64::EPSILON * value.linf_norm() * (1.0 - r)) / OUTWARD {
            return value;
        }
    }
    retry(small, other, c, z, value, componentwise)
}

/// F(a, b; c; z) by the Pfaff transform (DLMF 15.8.1), and whether it is lossy
fn hyp2f1_pfaff(a: f64, b: f64, c: f64, z: C64) -> (C64, bool) {
    let (a, b) = if 0.0 < b && b < a && a < c {
        (b, a)
    } else {
        (a, b)
    };
    let z_pfaff = z / (z - 1.0);
    let series_generator = hypergeometric_series_generator(a, c - b, c, z_pfaff);
    let positive_parameters = a > 0.0 && a.is_finite() && b > 0.0 && b < c && c.is_finite();
    if z.is_real() || !positive_parameters {
        // Unlike in xsf, for b < 0 < a and c < a, or a and b swapped, use the transform in the
        // negative upper parameter if it cancels less or this one is not finite, and try analytic
        // continuation if the selected series cancels.
        let (series, last) = series_eval_conditioned(series_generator, HYP2F1_EPS, 0.0);
        let pfaff = Cancelled {
            value: (1.0 - z).powf(-a) * series.value,
            ..series
        };
        // (as the other sums at least max(-b, a - c) terms for c < 0, there only if this one would
        // be continued, is not finite, or c is near a pole)
        // √EPSILON corresponds to losing half the bits of the pole offset.
        let needs_continuation = pfaff.is_continued();
        let try_negative = 0.0 < c || needs_continuation || !pfaff.value.is_finite();
        let m = if c < -0.5 { -c.round() } else { 0.0 };
        let near_pole = m > 0.0 && (c + m).abs() < -c * SQRT_EPSILON;
        let negative =
            if (try_negative || near_pole) && a.is_sign_negative() != b.is_sign_negative() {
                hyp2f1_pfaff_negative(a, b, c, z)
            } else {
                None
            };
        let negative =
            negative.filter(|n| n.cancellation <= pfaff.cancellation || !pfaff.value.is_finite());
        let best = negative.unwrap_or(pfaff);
        let continued = best.is_continued().then(|| {
            // For c < 0, the direct Pfaff series can stop before large terms past the pole.
            let estimate = if c < 0.0 && negative.is_none() {
                best.value.into()
            } else {
                best.into()
            };
            hyp2f1_continuation(a, b, c, z, estimate)
        });
        let continued = continued.flatten();
        // (else the negative one only if accurate, as both can lose all digits)
        let accurate = best.is_accurate();
        let value = continued.unwrap_or(if accurate { best.value } else { pfaff.value });
        // Unlike in xsf, check a lossy negative-upper Pfaff sum in the other parameter.
        // |b| <= 1 enables the centered tail bound, and |b| < -a makes it sum in b.
        let unresolved = !accurate && continued.is_none();
        let lossy_negative = c < 0.0
            && needs_continuation
            && ((a < c && 0.0 < b && b <= 1.0)
                || (unresolved && c < a && b.abs() < -a && b.abs() <= 1.0));
        let used_negative = negative.is_some() && (accurate || continued.is_some());
        // A direct stop before the pole can warrant checking the alternate transform.
        let before_pole = last <= m;
        // Unlike in xsf, check Pfaff stops before a pole or with a rounded upper parameter.
        let pole_retry = m > 0.0
            && (before_pole || {
                let subtrahend = if used_negative { a.max(b) } else { b };
                c - subtrahend == c
                    || if near_pole {
                        two_sum(c, -subtrahend).1 != 0.0
                    } else {
                        tiny_pole_rounding(subtrahend, c, m)
                    }
            });
        let retried = if pole_retry || lossy_negative {
            let direct_stop =
                (before_pole && !used_negative && continued.is_none()).then_some(last);
            hyp2f1_pfaff_pole_retry((a, b), c, z, z_pfaff, value, direct_stop, !pole_retry)
        } else {
            value
        };
        // Unlike in xsf, for a, b < 0, replace an unresolved a-form result that no retry replaced
        // by an accurate b-form that is far less lossy.
        if unresolved && a < 0.0 && b < 0.0 && (retried == value || retried.is_nan()) {
            let value = pfaff_b_form(a, b, c, z, z_pfaff)
                .filter(|f| {
                    !retried.is_finite() || f.cancellation * LOSS_MARGIN <= pfaff.cancellation
                })
                .map_or(retried, |f| f.value);
            return (value, needs_continuation);
        }
        return (retried, needs_continuation);
    }
    // Unlike in xsf, evaluate the Pfaff prefactor without rounding |1-z| first.
    let power = pfaff_power(a, z);
    // Unlike in xsf, sum this positive-parameter Pfaff series to machine epsilon, and continue it
    // analytically if it cancels.
    let series = series_eval_cancellation_to(series_generator, f64::EPSILON);
    // (only for a normal power, as the continuation's error is then relative to its value)
    let sum = if series.is_continued() && power.norm().is_normal() {
        hyp2f1_continuation(a, c - b, c, z_pfaff, series.value.into()).unwrap_or(series.value)
    } else {
        series.value
    };
    (power * sum, false)
}

/// The b-form of the Pfaff transform, (1 - z)^(-b) F(b, c - a; c; w) for w = z / (z - 1), if its
/// series is accurate
//
// From k >= -b with c + k >= 2 |a w| / (1 - |w|) on, its term ratios are at most (1 + |w|) / 2,
// so the tail after a term is below 2 / (1 - |w|) times it. Before then, a product that underflows
// can regrow with a corrupted magnitude.
fn pfaff_b_form(a: f64, b: f64, c: f64, z: C64, w: C64) -> Option<Cancelled> {
    let w_abs = w.norm();
    let first = (-b).max(-2.0 * a * w_abs / (1.0 - w_abs) - c);
    let series = gauss_series_conditioned(b, c - a, c, w, HYP2F1_EPS * (1.0 - w_abs) / 2.0, first)?;
    series.is_accurate().then(|| Cancelled {
        value: (1.0 - z).powf(-b) * series.value,
        ..series
    })
}

/// `series_eval_conditioned` of the Gauss series F(p, q; c; x), unless a product that gives one
/// of its terms before `first` underflows
fn gauss_series_conditioned(
    p: f64,
    q: f64,
    c: f64,
    x: C64,
    tol: f64,
    first: f64,
) -> Option<Cancelled> {
    let mut generator = hypergeometric_series_generator(p, q, c, x);
    let (mut k, mut underflow) = (0.0, false);
    let terms = || {
        let term = generator();
        // (a lower bound of the partial products that give the next term)
        let smallest = term.norm() * (p + k).abs().min(1.0) * (q + k).abs().min(1.0);
        underflow |= k < first && !(smallest >= f64::MIN_POSITIVE);
        k += 1.0;
        term
    };
    let (series, _) = series_eval_conditioned(terms, tol, first);
    (!underflow).then_some(series)
}

/// (1 - z)^(-a), from ln |1 - z| without rounding |1 - z| first
fn pfaff_power(a: f64, z: C64) -> C64 {
    let log_modulus = 0.5 * z.re.mul_add(z.re - 2.0, z.im * z.im).ln_1p();
    let (sin, cos) = (a * z.im.atan2(1.0 - z.re)).sin_cos();
    c64(cos, sin) * (-a * log_modulus).exp()
}

// Unlike in xsf, use the complementary incomplete beta integral (DLMF 8.17.4, 8.17.7)
// when c = a + 1 and d = 1 - b is small. The constant terms of the two series
// then combine as [d B(d,a) - 1] - [w^d - 1], for w = 1 - z.
fn hyp2f1_incomplete_beta(a: f64, b: f64, c: f64, z: C64) -> Option<C64> {
    // c - 1 is exact here, so the numerator comparison tests the identity exactly.
    if !(1.0 < c && c < 2.0) {
        return None;
    }
    let shape = c - 1.0;
    let d = if shape == a {
        1.0 - b
    } else if shape == b {
        1.0 - a
    } else {
        return None;
    };
    if !(d > 0.0 && d <= 1.0 / 64.0) {
        return None;
    }
    // Below the cut, a subnormal d*Im(z) can erase the phase of expm1(d*log(w)).
    // Use z F'(z) = a [(1-z)^(-b) - F(z)] where (Im(z)/(1-Re(z)))^2 underflows.
    let y = z.im;
    let tiny_phase = z.re < 1.0 && y != 0.0 && y.abs() < f64::MIN_POSITIVE.sqrt() * (1.0 - z.re);
    let z = if tiny_phase { c64(z.re, 0.0) } else { z };
    let w = 1.0 - z;
    let log_power = w.ln() * d;
    // log(d B(d,a)) = log Γ(1+d) - integral of ψ from a to a+d.
    let log_beta = crate::lgam1p(d) - digamma_integral(shape, d).value;
    let constant = log_beta.exp_m1() - crate::xsf::cexpm1(log_power);

    // Factor the first nonconstant term out of F(1-a,d;1+d;w) - 1. The normalized
    // series starts at one even for a subnormal w, and its term ratios are at most |w|.
    let mut term = C64::ONE;
    let mut n = 1.0;
    let tail = series_eval(|| {
        let value = term;
        term *= w * ((1.0 - shape + n) * (d + n) / ((n + 1.0) * (d + n + 1.0)));
        n += 1.0;
        value
    });
    let value = z.powf(-shape)
        * shape
        * (constant / d - (log_power.exp() * w) * ((1.0 - shape) / (1.0 + d)) * tail);
    if tiny_phase {
        let derivative = (shape / z.re) * ((1.0 - z.re).powf(d - 1.0) - value.re);
        return Some(c64(value.re, y * derivative));
    }
    Some(value)
}

/// `ln |Gamma(x + h)| - ln |Gamma(x)|` on a pole-free interval, and an estimated
/// bound of its absolute error, or NaN if `x < -HYP2F1_MAXITER`
//
// Unlike in xsf, only the integer shifts retain the precision of x.
// Gamma(x + 1) = x Gamma(x) (DLMF 5.5.1) moves x to at least max(1, 128 |h|), where
// three-point Gauss quadrature errs by less than 4.2e-4 (h/x)^6 |h| < 1e-16 |h|.
fn digamma_integral<T: Copy + Into<f64> + Add<f64, Output = T>>(mut x: T, h: f64) -> Estimate<f64> {
    if x.into() < -(HYP2F1_MAXITER as f64) {
        return Estimate {
            value: f64::NAN,
            error: f64::NAN,
        };
    }
    let (mut integral, mut error) = (0.0, 0.0);
    while x.into() < (128.0 * h.abs()).max(1.0) {
        let y = h / x.into();
        let term = y.ln_1p();
        integral -= term;
        // (with the rounding of y, which ln_1p amplifies near -1)
        error += term.abs() + (y / (1.0 + y)).abs();
        x = x + 1.0;
    }
    let mid = x.into() + 0.5 * h;
    let step = 0.5 * (3.0_f64 / 5.0).sqrt() * h;
    let quadrature =
        h / 18.0 * (5.0 * (digamma(mid - step) + digamma(mid + step)) + 8.0 * digamma(mid));
    // Unlike in xsf, also return a bound of the absolute error.
    let error = f64::EPSILON * (error + quadrature.abs() + h.abs());
    Estimate {
        value: integral + quadrature,
        error,
    }
}

// log(Γ(1+m+d) Γ(p) Γ(q) / (m! Γ(1-d) Γ(p+d) Γ(q+d))).
fn paired_log_ratio<T: Copy + Into<f64> + Add<f64, Output = T>>(
    m: f64,
    d: f64,
    p: T,
    q: T,
) -> Estimate<f64> {
    let ln_m = digamma_integral(m + 1.0, d);
    let [ln_p, ln_q] = [p, q].map(|x| digamma_integral(x, d));
    ln_m - Estimate::from_relative(crate::lgam1p(-d), f64::EPSILON) - ln_p - ln_q
}

/// The 1 - z series (DLMF 15.8.4) for a balance c - a - b near zero, uniformly in the balance,
/// and its estimated cancellation as in `series_eval_cancellation`, where it is safe and more
/// accurate than the two separate series
fn hyp2f1_transform1_near_balance(a: f64, b: f64, c: f64, w: C64) -> Option<Cancelled> {
    let d = small_balance(a, b, c)?;
    // Beyond its direct ratio, `four_gammas` reflects x < 1/2 with a relative error near
    // ε |x| / dist(x, Z), worth it only where both the unpaired series, which lose ε / |d|
    // to their cancelling poles, and the limit for an integer balance, which is off by about
    // |d|, lose more.
    let tolerance = d.abs().max(f64::EPSILON / d.abs());
    let reflected = |x: f64| x < 0.5 && (x - x.round()).abs() <= (tolerance * x).abs();
    if !in_direct_gamma_range([c, -d, a, b]) && [a, b, c].into_iter().any(reflected) {
        return None;
    }
    hyp2f1_transform1_paired(a, b, c, d, w).map(|paired| paired.series)
}

/// The balance c - a - b, if the unpaired 1 - z series lose more than HYP2F1_EPS to their
/// cancelling poles in it
fn small_balance(a: f64, b: f64, c: f64) -> Option<f64> {
    let d = f64::from(Dd::new(c) - a - b);
    (f64::EPSILON / d.abs() > HYP2F1_EPS).then_some(d)
}

/// The 1 - z series for the balance `d`, as in `hyp2f1_transform1_near_balance`, and an
/// estimated bound of its absolute error
//
// The k-th terms of the two series, whose poles in the balance d cancel, are paired: with
// A_k = Γ(a+k) Γ(b+k) / (Γ(a+d) Γ(b+d) k! Γ(1-d+k)) and
// B_k = (a+d)_k (b+d)_k / (k! Γ(1+d+k)), it is -Γ(c) Γ(-d) / (Γ(a) Γ(b))
// w^d / B_0 times the sum of B_k w^k expm1(log(A_k / B_k) - d log(w)), w = 1 - z.
fn hyp2f1_transform1_paired(a: f64, b: f64, c: f64, d: f64, w: C64) -> Option<Bounded> {
    let log_power = w.ln() * d;
    // log(A_0 / B_0)
    let log_ratio = || {
        let [ln_a, ln_b] = [a, b].map(|x| digamma_integral(x, d));
        let [plus, minus] =
            [d, -d].map(|x| Estimate::from_relative(crate::lgam1p(x), f64::EPSILON));
        plus - minus - ln_a - ln_b
    };
    let gammas = four_gammas_estimate(c, -d, a, b);
    let prefactor = log_power.exp() * -gammas.value;
    // (with the rounding of the exponent of the power)
    let error = gammas.error + f64::EPSILON * (log_power.norm() + 1.0);
    hyp2f1_paired((a, b), 0.0, d, w, log_ratio, log_power, (prefactor, error), None)
}

/// `old`, or, for negative a and b where it loses more than HYP2F1_ETHRESH to its estimated
/// `cancellation`, the 1 - z series, w = 1 - z, for a balance near zero, if their error bound
/// makes them usable and, by the triangle inequality, closer (or accurate, if `old` is not
/// finite)
///
/// Also try the logarithmic limit at exact balance where `try_limit` is set.
/// `hyp2f1_near_one` already evaluates the limit.
fn hyp2f1_near_balance_retry(
    a: f64,
    b: f64,
    c: f64,
    w: C64,
    old: Estimate,
    cancellation: f64,
    try_limit: bool,
) -> Estimate {
    let value = old.value;
    let lossy = cancellation * f64::EPSILON > HYP2F1_ETHRESH;
    // The bound also covers `four_gammas` reflecting near a pole, as it includes its error.
    let eligible = a < 0.0 && b < 0.0 && lossy && w.norm() < 1.0;
    let d = eligible.then(|| small_balance(a, b, c)).flatten();
    let estimate = d
        .and_then(|d| {
            if d == 0.0 {
                // Unlike in xsf, retry with the convergent 1 - z logarithmic series at zero balance.
                try_limit.then(|| {
                    let bound = Some((f64::EPSILON, None));
                    hyp2f1_transform1_limiting_case([a, b, c], 1.0 - w, true, bound, c64)
                })
            } else {
                hyp2f1_transform1_paired(a, b, c, d, w)
            }
        })
        .map(|paired| Estimate {
            value: paired.series.value,
            error: paired.error,
        })
        .filter(|paired| {
            if value.is_finite() {
                paired.error <= USABLE_ERROR * paired.value.norm()
            } else {
                paired.accurate()
            }
        })
        .map_or(old, |paired| paired.with_value(paired.keep_if_close(value)));
    // Unlike in xsf, check the zero-balance limit with a double-double sum.
    // With |w| < 1 and Re w < 1/2, 1/2 < Re z < 2, so 1 - z is exact by Sterbenz's lemma.
    if try_limit
        && d == Some(0.0)
        && w.re < 0.5
        && let Some(check) = hyp2f1_transform1_limit_dd([a, b, c], 0.0, 1.0 - w)
    {
        return check.with_value(check.keep_if_close(estimate.value));
    }
    estimate
}

/// The logarithmic 1 - z limit at the exact integer balance `m`, summed in double-double, if
/// accurate
fn hyp2f1_transform1_limit_dd([a, b, c]: [f64; 3], m: f64, z: C64) -> Option<Estimate> {
    // Gamma(c) / (Gamma(a) Gamma(b)), with a + m and b + m for m < 0
    let [p, q] = [a, b].map(|x| Dd::new(x) + m.min(0.0));
    let (ratio, error) = mul_gamma_ratio([c.into()], [p, q], || Scaled::new(1.0, 0, 0.0))
        .map(Scaled::to_f64)
        .filter(|(ratio, _)| ratio.is_normal())?;
    let bound = Some((64.0 * EPSILON_SQ, Some((ratio, error + 2.0 * f64::EPSILON))));
    let Bounded { series, error } =
        hyp2f1_transform1_limiting_case([a, b, c], z, true, bound, ComplexDd);
    Some(Estimate {
        value: series.value,
        error,
    })
    .filter(Estimate::accurate)
}

struct TailBound {
    cap: f64,
    settle: Option<(f64, u64)>,
}

/// `prefactor` times the sum of w^k B_k expm1(log_ratio() + log(A_k / B_k) - log_power) over
/// k, with A_k = (a)_k (b)_k / ((1-offset)_k (1+m)_k) and
/// B_k = (a+offset)_k (b+offset)_k / (k! (1+m+offset)_k),
/// its estimated cancellation as in `series_eval_cancellation`, and an estimated bound of its
/// absolute error given the relative error of the prefactor and the error of `log_ratio()`.
/// The cap bounds both omitted tails from the specified index.
fn hyp2f1_paired<T: Copy + Into<f64> + Add<f64, Output = T> + Add<Output = T>>(
    (a, b): (T, T),
    m: f64,
    offset: T,
    w: C64,
    log_ratio: impl FnOnce() -> Estimate<f64>,
    log_power: C64,
    (prefactor, prefactor_error): (C64, f64),
    bound: Option<&TailBound>,
) -> Option<Bounded> {
    // The phase of exp(log_power) must not underflow before the prefactor restores its scale,
    // and an over- or underflowed prefactor loses the scale.
    let d = offset.into();
    let scaled = prefactor.is_finite() && prefactor.norm() >= f64::MIN_POSITIVE;
    if w.im != 0.0 && log_power.im.abs() < f64::MIN_POSITIVE || !scaled {
        return None;
    }
    // (only then, as its digamma integrals can be slow)
    let Estimate {
        value: mut log_ratio,
        error: log_error,
    } = Some(log_ratio()).filter(|x| x.value.is_finite())?;
    // The error of the exponents, the sum of those of the terms, and the last term and ratio
    let mut log_error = log_error + f64::EPSILON * log_power.norm();
    let (mut error, mut last, mut ratio) = (0.0, 0.0, 0.0);
    let mut upper = C64::ONE; // w^k B_k
    let settle = bound.and_then(|b| b.settle);
    let limit = settle.map_or(HYP2F1_MAXITER, |(_, limit)| limit);
    let series = series_eval_settled(limit, |k| {
        let expm1 = crate::xsf::cexpm1(log_ratio - log_power);
        let term = upper * expm1;
        // (that of the exponent, and the rounding of the k factors of w^k B_k)
        let rounding = f64::EPSILON * (k + 1.0) * expm1.norm();
        let upper_norm = upper.norm();
        let ratio_norm = (expm1 + 1.0).norm();
        error += upper_norm * (ratio_norm * log_error + rounding);
        let (p, q, n) = (a + k, b + k, k + 1.0);
        // Unlike in xsf, add the full offset before rounding the shifted factors.
        let (shifted, nd) = ((p + offset).into() * (q + offset).into(), n - d);
        let sum = (p + q + offset).into() * nd;
        let (p, q) = (p.into(), q.into());
        // A_k+1 / B_k+1 = (A_k / B_k) (1 + y)
        let product = (1.0 + n / (n + m)) * p * q;
        let y = d * ((product - sum) / (nd * shifted));
        let ln = y.ln_1p();
        log_ratio += ln;
        // Bound roundoff in ln_1p even when the numerator of y cancels.
        let amplified = (d / (nd * shifted) / (1.0 + y)).abs() * (product.abs() + sum.abs());
        log_error += f64::EPSILON * (ln.abs() + amplified);
        let factor = w * (shifted / (n * (n + m + d)));
        (last, ratio) = match bound {
            // Unlike in xsf, bound the two unpaired tails when a ratio cap is available.
            Some(b) => (upper_norm * (1.0 + ratio_norm), b.cap),
            None => (term.norm(), factor.norm()),
        };
        let settled = settle.is_none_or(|(start, _)| {
            // Unlike in xsf, wait for the cap to apply and the omitted tail to fit the error.
            error += SERIES_ROUNDOFF * upper_norm * rounding;
            log_error += f64::EPSILON * (log_ratio.abs() + SERIES_ROUNDOFF * amplified);
            k >= start && geometric_tail(last, ratio) <= error
        });
        upper *= factor;
        (term, settled)
    });
    let value = series.value * prefactor;
    // A product whose imaginary part cancels by more than 1 / |d| loses more than the unpaired
    // series.
    let rotated = (series.value.re * prefactor.im).abs() + (series.value.im * prefactor.re).abs();
    let accurate = value.im.abs() >= d.abs() * rotated;
    (accurate && value.is_finite()).then(|| {
        // Unlike in xsf, also return a bound of the absolute error of the sum.
        let abs_sum = series.cancellation * series.value.norm();
        let error = f64::EPSILON * abs_sum + error + geometric_tail(last, ratio);
        Bounded {
            series: Cancelled { value, ..series },
            error: prefactor.norm() * error + prefactor_error * value.norm(),
        }
    })
}

/// The gamma coefficients of the 1 - z connection (DLMF 15.8.4), retaining pole offsets.
fn offset_gammas([a, b, c]: [Dd; 3], d: Dd, roundoff: f64) -> Option<[Scaled; 2]> {
    // Reflect Γ(-d) at its unrounded distance to the pole.
    let reflection = -PI / crate::xsf::trig::sinpi_sub(d.hi, -d.lo);
    let second = mul_gamma_ratio([c], [d + 1.0, a, b], || {
        Scaled::new(reflection, 0, f64::EPSILON * roundoff)
    })?;
    let first = mul_gamma_ratio([c, d], [c - a, c - b], || Scaled::new(1.0, 0, 0.0))?;
    Some([first, second])
}

// Unlike in xsf, sum a cancelled connection series in double-double past both upper zeros.
fn offset_sum_dd(p: Dd, q: Dd, c: Dd, w: C64) -> Option<(Cancelled, f64)> {
    let radius = w.norm() * OUTWARD;
    // Once p+k, q+k and c+k are positive, all later term ratios are at most radius.
    (radius < 1.0 && p <= 1.0 && q <= c).then_some(())?;
    let mut term = ComplexDd(Dd::ONE, Dd::ZERO);
    let crossing = (-p.hi).max(-q.hi).max(-c.hi);
    let mut underflow = false;
    let sum = series_eval_settled(SERIES_RETRY_MAXITER, |k| {
        let current = term;
        let ratio = (p + k) * (q + k) / ((c + k) * (1.0 + k));
        term = term * ComplexDd(ratio * w.re, ratio * w.im);
        underflow |= k <= crossing && !C64::from(current).norm().is_normal();
        (current, k > crossing)
    });
    (!underflow).then_some(())?;
    let tail = C64::from(term).norm().max(f64::MIN_POSITIVE) / (1.0 - radius);
    let error = 64.0 * EPSILON_SQ * SERIES_RETRY_MAXITER as f64 * sum.cancellation
        + tail / sum.value.norm();
    Some((sum, error))
}

/// The magnitudes that leave half the exponent range for another factor
const HALF_EXPONENT_RANGE: Range<f64> = pow2(f64::MIN_EXP / 2)..pow2(f64::MAX_EXP / 2);

/// `factor` times the terms of `hypergeometric_series_generator`, but with a separate scale, so
/// that the terms can underflow and grow again, or with `UNDERFLOW_ONLY`, only until a rescaling
/// gives the scale a positive exponent
fn scaled_series_generator<const UNDERFLOW_ONLY: bool, T, F>(
    params: [T; 3],
    w: C64,
    factor: F,
) -> impl FnMut() -> C64
where
    T: Copy + Add<f64, Output: Into<f64>>,
    F: Copy + Mul<C64, Output = C64>,
    ScaledC64: Mul<F, Output = ScaledC64>,
{
    let (mut term, mut k) = (ScaledC64::ONE, 0.0);
    move || {
        let output = if term.exponent == 0.0 {
            factor * term.mantissa
        } else {
            (term * factor).to_c64()
        };
        let next = |term: ScaledC64| ScaledC64 {
            mantissa: next_term(term.mantissa, params, k, w),
            ..term
        };
        // Unlike in xsf, rescale past half the exponent range, and redo the update that left it,
        // or with `UNDERFLOW_ONLY`, only below it or while rescaled.
        let plain = next(term);
        let norm = plain.mantissa.linf_norm();
        let Range { start, end } = HALF_EXPONENT_RANGE;
        term = if norm >= start && (norm < end || UNDERFLOW_ONLY && term.exponent == 0.0) {
            plain
        } else {
            let scaled = next_term(term, params, k, w).normalized();
            if UNDERFLOW_ONLY && scaled.exponent > 0.0 {
                scaled.to_c64().into()
            } else {
                scaled
            }
        };
        k += 1.0;
        output
    }
}

/// One series of the offset-preserving connection, including its coefficient and power of w.
fn offset_series<const DD: bool>(
    [p, q, d]: [Dd; 3],
    w: C64,
    (g, error): (f64, f64),
    power: impl Mul<C64, Output = C64>,
    bound_tail: bool,
    pfaff: bool,
) -> Option<Estimate> {
    g.is_normal().then_some(())?;
    let k = d.hi.round().max(0.0);
    // Unlike in xsf, `pfaff` sums (1 - w)^(-p) F(p, 1 - d - q; 1 - d; w / (w - 1)) (DLMF 15.8.1).
    let (q, w, log_factor) = if pfaff {
        (1.0 - d - q, w / (w - 1.0), Some((1.0 - w).ln() * -p.hi))
    } else {
        (q, w, None)
    };
    // A ratio <= 1/2 past the pole bounds the tail by the last term.
    let r = ((p + k).hi.abs() / (k + 1.0)).max(1.0);
    let s = ((q + k).hi.abs() / (1.0 - d + k).hi).max(1.0);
    (!bound_tail || w.norm() * OUTWARD * r * s <= 0.5).then_some(())?;
    let (sum, rounding) = if DD {
        offset_sum_dd(p, q, 1.0 - d, w)?
    } else {
        let terms = || scaled_series_generator::<false, _, _>([p, q, 1.0 - d], w, 1.0);
        let mut rest = terms();
        let (sum, stop) = series_eval_conditioned(&mut rest, f64::EPSILON, k);
        // Unlike in xsf, sum past regrowing terms unless negligible or `bound_tail` holds.
        let [zero, root] = growth_bounds(([[p.hi, q.hi, (1.0 - d).hi]], w.norm()));
        let growth = k.max(zero).max(root + 1.0);
        let pending = (growth.ceil() - stop).max(0.0);
        let tol = f64::EPSILON * sum.value.norm();
        let regrows = !bound_tail
            && pending > 0.0
            && (growth.ceil() > HYP2F1_MAXITER as f64
                || iter::repeat_with(rest)
                    .take(pending as usize)
                    .any(|t| t.norm() >= tol));
        let sum = if regrows {
            series_eval_conditioned(terms(), f64::EPSILON, growth).0
        } else {
            sum
        };
        let bound = if bound_tail {
            SERIES_ROUNDOFF * sum.cancellation + 1.0
        } else {
            sum.cancellation
        };
        (sum, f64::EPSILON * bound)
    };
    let scaled = sum.value * g;
    let scaled = log_factor.map_or(scaled, |l| scaled * l.exp());
    (!DD || scaled.norm().is_normal()).then_some(())?;
    let value = power * scaled;
    let norm = value.norm();
    let rounding = rounding + f64::EPSILON * log_factor.map_or(0.0, C64::norm);
    norm.is_normal().then_some(Estimate {
        value,
        error: (error + rounding) * norm,
    })
}

/// `offset_series`, or with `pfaff`, if that fails or is inaccurate, whichever of it, its Pfaff
/// forms in either upper parameter and its Euler form has the smallest estimated relative error
fn offset_series_or_pfaff<const DD: bool>(
    [p, q, d]: [Dd; 3],
    w: C64,
    g: (f64, f64),
    power: impl Mul<C64, Output = C64> + Copy,
    pfaff: bool,
) -> Option<Estimate> {
    let plain = offset_series::<DD>([p, q, d], w, g, power, false, false);
    if !pfaff || plain.is_some_and(|e| e.accurate()) {
        return plain;
    }
    let relative = |e: &Estimate| e.error / e.value.norm();
    let forms =
        [[p, q, d], [q, p, d]].map(|form| offset_series::<DD>(form, w, g, power, false, true));
    // Unlike in xsf, also try the Euler form (DLMF 15.8.1), with the rounding of its power:
    // (1 - w)^(1 - d - p - q) F(1 - d - p, 1 - d - q; 1 - d; w)
    let log_factor = (1.0 - w).ln() * (1.0 - d - p - q).hi;
    let factor = log_factor.exp();
    let power = power * factor;
    let subnormal = [factor, power].map(|v| inverse_rounding_loss(v.linf_norm()));
    let g_euler = (g.0, g.1 + f64::EPSILON * log_factor.norm() + subnormal.iter().sum::<f64>());
    let euler = [1.0 - d - p, 1.0 - d - q, d];
    let euler = offset_series::<DD>(euler, w, g_euler, power, false, false);
    iter::once(plain)
        .chain(forms)
        .chain([euler])
        .flatten()
        .min_by(|x, y| relative(x).total_cmp(&relative(y)))
}

/// Whether z = 1 - w is on a lip of the cut x > 1, with w negative to working precision
fn on_cut_lip(w: C64) -> bool {
    w.re < 0.0 && w.im.abs() <= f64::EPSILON * -w.re
}

/// The 1 - z connection
fn hyp2f1_transform1_offset<const DD: bool>(
    [a, b, c]: [f64; 3],
    w: C64,
    pfaff: bool,
) -> Option<Estimate> {
    hyp2f1_transform1_offset_parts::<DD>([a, b, c], w, pfaff).map(|(sum, _)| sum)
}

/// The 1 - z connection, and the estimated errors of its real and imaginary parts
fn hyp2f1_transform1_offset_parts<const DD: bool>(
    [a, b, c]: [f64; 3],
    w: C64,
    pfaff: bool,
) -> Option<(Estimate, [f64; 2])> {
    let [a, b, c] = [a.min(b), a.max(b), c].map(Dd::new);
    let d = c - a - b;
    let m = d.hi.round();
    let Dd { hi: delta, lo } = d - m;
    // Keep the phase of the integer power near the cut.
    let (log_power, integer) = (w.ln() * delta, w.powi(m as i32));
    // Unlike in xsf, split off the half turn of w < 0 so that neither component leaks, with the
    // cosine to first order in the low part of the fraction.
    let times_fraction = |integer: C64| {
        if w.re < 0.0 {
            let sin = sinpi(delta);
            let turn = c64(cospi(delta) - PI * lo * sin, w.im.signum() * sin);
            integer * ((-w).ln() * delta).exp() * turn
        } else {
            integer * log_power.exp()
        }
    };
    let [first, second] = offset_gammas([a, b, c], d, 1.0 + m.abs() + log_power.norm())?;
    let power = times_fraction(integer);
    let unscaled = second.to_f64();
    let lip = on_cut_lip(w);
    // (unscaled where the power is normal and the coefficient times it leaves half the exponent
    // range for the sum)
    let unscaled_range = power.norm().is_normal()
        && HALF_EXPONENT_RANGE.contains(&(power.norm() * unscaled.0.abs()));
    let (second, power, exponent) = if !lip && unscaled_range {
        (unscaled, power, 0.0)
    } else {
        // Unlike in xsf, carry the power's scale through the series product, also if it overflows
        // with the coefficient, or on the cut lips, where w^m can lose its imaginary part.
        let ScaledC64 { mantissa, exponent } = power::scaled_pow(Dd::new(w.re), w.im, m);
        let Scaled { m: g, e, err, .. } = fold_exp(second);
        let power = times_fraction(mantissa);
        power.norm().is_normal().then_some(())?;
        ((g, err), power, exponent + f64::from(e))
    };
    let series = offset_series_or_pfaff::<DD>([c - a, c - b, -d], w, second, power, pfaff)?;
    let second = Estimate {
        value: ScaledC64 {
            mantissa: series.value,
            exponent,
        }
        .to_c64(),
        error: ldexp_sat(series.error, exponent),
    };
    let first = offset_series_or_pfaff::<DD>([a, b, d], w, first.to_f64(), 1.0, pfaff)?;
    let sum = first + second;
    if sum.value.is_finite() && !sum.accurate() {
        return None;
    }
    // Unlike in xsf, keep an overflowing sum whose parts are accurate, summing each one that
    // overflows at a safe scale. On the cut lips, where the series are (nearly) real and the power
    // has the phase of its turn, bound each part by the relative errors of the terms.
    let share = |x: f64, e: Estimate| e.error * if lip { x.abs() / e.value.norm() } else { 1.0 };
    let safe = exponent.max(0.0) + 1.0;
    let part = |s: f64, f: f64, total: f64| {
        let scale = if total.is_finite() { 0.0 } else { safe };
        let scaled_sum = |s: f64, f: f64| ldexp_sat(s, exponent - scale) + ldexp_sat(f, -scale);
        let y = scaled_sum(s, f);
        let error = scaled_sum(share(s, series), share(f, first));
        (sum.value.is_finite() || error <= pow2(-26) * y.abs())
            .then(|| [ldexp_sat(y, scale), ldexp_sat(error, scale)])
    };
    let [re, re_error] = part(series.value.re, first.value.re, sum.value.re)?;
    let [im, im_error] = part(series.value.im, first.value.im, sum.value.im)?;
    let value = c64(re, im);
    Some((Estimate { value, ..sum }, [re_error, im_error]))
}

fn near_integer_connection(a: f64, b: f64, c: f64, w: C64, old: C64) -> Option<C64> {
    let [a, b, c] = [a, b, c].map(Dd::new);
    let balance = c - a - b;
    let euler = balance < 0.0;
    let (a, b) = if euler { (c - a, c - b) } else { (a, b) };
    let d = balance.abs();
    let m = d.hi.round();
    let delta = d - m;
    let t = delta.hi;
    (m >= 1.0 && t != 0.0 && t.abs() * HYP2F1_ETHRESH < f64::EPSILON).then_some(())?;
    let (p, q) = (a + m, b + m);
    let radius = OUTWARD * w.norm();
    let cap = (1.0 + radius) / 2.0;
    let s = (cap / radius).sqrt();
    // |k+x| <= s(k+y) iff k >= max((x-sy)/(s-1), (-x-sy)/(s+1)). Pair both series' factors.
    let start = |x: f64, y: f64| ((x - s * y) / (s - 1.0)).max((-x - s * y) / (s + 1.0));
    let (lo, hi) = (p.hi.min(q.hi), p.hi.max(q.hi));
    let k = start(lo, 1.0 - t)
        .max(start(hi, 1.0 + m))
        .max(start(lo + t, 1.0))
        .max(start(hi + t, 1.0 + m + t));
    // Reserve the head and digamma shifts, then allow for decay to the recurrence roundoff.
    let shifts = |x: f64| (1.0 - x).next_up().ceil().max(0.0);
    let limit = (SERIES_RETRY_MAXITER as f64 - m - shifts(lo) - shifts(hi)) as u64;
    let remaining = limit.saturating_sub(k.ceil() as u64);
    (cap.powi(remaining as i32) < f64::EPSILON * limit as f64).then_some(())?;
    let (log_power, integer) = (w.ln() * t, w.powi(m as i32));
    let power = integer * log_power.exp();
    let real_phase = w.is_real()
        || (w.re == 0.0 && m % 2.0 == 0.0)
        || (w.re.abs() == w.im.abs() && m % 4.0 == 0.0);
    (power.norm().is_normal() && (real_phase || integer.im.is_normal())).then_some(())?;
    // Euler moves the power roundoff from the tail coefficient to the head.
    let power_error = 1.0 + m + log_power.norm();
    let reflection = if euler { 1.0 } else { power_error };
    let [(g, head_error), (h, tail_error)] =
        offset_gammas([a, b, c], d, reflection)?.map(Scaled::to_f64);
    let head_factor = if euler { g / power } else { c64(g, 0.0) };
    let prefactor = (if euler { c64(-h, 0.0) } else { -h * power }, tail_error);
    (g.is_normal() && head_factor.norm().is_normal()).then_some(())?;
    let ratio = || paired_log_ratio(m, t, p, q);
    let settle = Some((k, limit));
    let bound = TailBound { cap, settle };
    let tail = hyp2f1_paired((p, q), m, delta, w, ratio, log_power, prefactor, Some(&bound))?;
    let mut weight = 0.0;
    let terms = hypergeometric_series_generator(a, b, 1.0 - d, w);
    let head = head_factor * series_eval_finite(weighted(terms, &mut weight), m as u64);
    let rounding = SERIES_ROUNDOFF * m + if euler { power_error } else { 0.0 };
    let head_error = head_factor.norm() * weight * (head_error + f64::EPSILON * rounding);
    let value = head + tail.series.value;
    let error = head_error + tail.error;
    (Estimate { value, error }).accurate().then_some(())?;
    let keep = |old, new| keep_close_component(old, new, error);
    Some(c64(keep(old.re, value.re), keep(old.im, value.im)))
}

/// The real head adds no imaginary error.
fn paired_with_head(tail: &Bounded, (head, rounding): (f64, f64)) -> Option<(Estimate, f64)> {
    let value = head + tail.series.value;
    let error = tail.error + head.abs() * rounding + 0.5 * f64::EPSILON * value.re.abs();
    let sum = Estimate { value, error };
    sum.accurate().then_some((sum, tail.error))
}

/// On the cut the second series gives the jump even when the real sum cancels.
fn offset_imaginary(
    w: C64,
    second_series: Estimate,
    direct: Option<Estimate>,
) -> Option<Estimate<f64>> {
    let sum = direct.or((w.is_real() && w.re < 0.0).then_some(second_series))?;
    let value = sum.value.im;
    let error = if w.is_real() {
        (second_series.error / second_series.value.norm()) * second_series.value.im.abs()
    } else {
        sum.error
    };
    Some(Estimate { value, error })
}

/// Check the unit-balance connection near a lower pole, including the jump across the cut.
fn hyp2f1_lower_pole(a: f64, b: f64, c: f64, w: C64, old: C64) -> Option<C64> {
    (pole_rounding(c) > CONTINUED_ROUNDOFF).then_some(())?;
    let [a, b, c] = [a.min(b), a.max(b), c].map(Dd::new);
    let d = c - a - b;
    // Past the constant term, n ± δ ≥ n/2 bounds the two unpaired ratios.
    let cap = 2.0 * w.norm() * ((1.0 + a.hi.abs()) * (1.0 + b.hi.abs()));
    ((Dd::new(0.5)..Dd::new(1.5)).contains(&d) && (w.is_real() || cap <= 0.5)).then_some(())?;
    let delta = (d - 1.0).hi;
    let log_power = w.ln() * delta;
    let power = w * log_power.exp();
    (power.norm().is_normal() && (w.re > 0.0 || power.im.is_normal())).then_some(())?;
    let [first, second @ (g, error)] =
        offset_gammas([a, b, c], d, 2.0 + log_power.norm())?.map(Scaled::to_f64);
    let paired = if cap <= 0.5 && first.0.is_normal() {
        let (p, q) = (a.hi + 1.0, b.hi + 1.0);
        let ratio = || paired_log_ratio(1.0, delta, p, q);
        let prefactor = (-g * power, error);
        let bound = TailBound { cap, settle: None };
        hyp2f1_paired((p, q), 1.0, delta, w, ratio, log_power, prefactor, Some(&bound))
            .and_then(|tail| paired_with_head(&tail, first))
    } else {
        None
    };
    let second_series = if w.is_real() || paired.is_none() {
        offset_series::<false>([c - a, c - b, -d], w, second, power, true, false)
    } else {
        None
    };
    let direct = second_series
        .and_then(|second| {
            Some(offset_series::<false>([a, b, d], w, first, 1.0, true, false)? + second)
        })
        .filter(Estimate::accurate);
    let direct_im = second_series.and_then(|series| offset_imaginary(w, series, direct));

    // Keep the direct real part unless the paired estimate is provably closer.
    let re = match (direct, paired.map(|(sum, _)| sum)) {
        (Some(d), Some(p)) if separated(d.value.re, p.value.re, p.error) => Some(p),
        (direct, paired) => direct.or(paired),
    };
    let im = direct_im.or_else(|| {
        paired.map(|(sum, error)| Estimate {
            value: sum.value.im,
            error,
        })
    })?;
    let re = re.map_or(old.re, |s| keep_close_component(old.re, s.value.re, s.error));
    Some(c64(re, keep_close_component(old.im, im.value, im.error)))
}

/// The limit of the 1 - z series for an integer balance, if it is closer than `result`.
/// Returns the limit with its estimated relative error.
#[cold]
fn hyp2f1_transform1_near_limit(
    a: f64,
    b: f64,
    c: f64,
    z: C64,
    offset: f64,
    result: C64,
) -> Option<(C64, f64)> {
    // At the integer balance, which its gamma ratios assume.
    let Bounded { series: limit, .. } =
        hyp2f1_transform1_limiting_case([a, b, a + b + (c - a - b).round()], z, true, None, c64);
    // A heuristic for the relative derivative of the terms of the limit in the balance, from
    // their logarithm and digammas (DLMF 15.8.10). The sum amplifies it by its cancellation.
    let sensitivity =
        (1.0 - z).ln().norm() + [a, b, c].map(|x| digamma(x).abs()).iter().sum::<f64>();
    let error = (offset * sensitivity + f64::EPSILON) * limit.cancellation;
    // The margin covers the heuristic estimate.
    let agree = (result - limit.value).norm() <= 32.0 * error * limit.value.norm();
    (error < f64::EPSILON.cbrt() && !agree).then_some((limit.value, error))
}

/// Whether `hyp2f1_c64` at a real z = x > 1 can take the Euler polynomial for a negative integer
/// c - a or c - b, or the limit for an integer c - a - b (`hyp2f1_near_one`) or a - b
/// (`hyp2f1_inverse`), each up to rounding
pub(crate) fn hyp2f1_cut_limit(a: f64, b: f64, c: f64, x: f64) -> bool {
    let near_int = |t: f64| (t - t.round()).abs() < HYP2F1_EPS;
    is_neg_int(c - a) || is_neg_int(c - b) || near_int(if x < 1.1 { c - a - b } else { a - b })
}

/// The selected connection value and whether to check it with the Gauss and paired series.
/// Also whether to check it last with `hyp2f1_transform1_offset` in its Pfaff and Euler forms.
fn hyp2f1_near_one(a: f64, b: f64, c: f64, z: C64, z_abs: f64) -> (C64, bool, bool, bool) {
    // Unlike in xsf, retry with bounded endpoints when the selected result loses precision.
    let retry = |value: C64, error: f64, scale: f64| {
        let failed = !value.is_finite();
        let pair = failed || error > HYP2F1_EPS * scale;
        if (failed || error > HYP2F1_ETHRESH * scale) && a.max(b) > 0.0 {
            (beta_endpoints::retry(a, b, c, z, z_abs, value), c < 0.0, pair, false)
        } else {
            (value, false, pair, false)
        }
    };
    if let Some(value) = hyp2f1_incomplete_beta(a, b, c, z) {
        return retry(value, 0.0, 1.0);
    }
    let balance = c - a - b;
    let offset = (balance - balance.round()).abs();
    let near_integer = offset.powi(3) < f64::EPSILON;
    let w = 1.0 - z;
    let (mut estimate, poles) = if offset < HYP2F1_EPS {
        // Removable singularity when c - a - b is an integer. Need to use limiting formula.
        // Unlike in xsf (scipy/xsf#388), use Maclaurin when large c makes its terms decay fast.
        if c > HYP2F1_MAXITER as f64 * (1.0 + a.abs()) * (1.0 + b.abs()) {
            let series_generator = hypergeometric_series_generator(a, b, c, z);
            return retry(series_eval(series_generator), 0.0, 1.0);
        }
        (hyp2f1_transform1_limiting_case([a, b, c], z, false, None, c64).series, 0.0)
    } else {
        // Unlike in xsf, pair the series near zero balance and count both unpaired term norms
        // near an integer balance.
        let unpaired =
            || series_eval_pairs(hyp2f1_transform1_generator(a, b, c, z), near_integer, None).0;
        hyp2f1_transform1_near_balance(a, b, c, w)
            .map_or_else(|| (unpaired(), 1.0 / balance.abs()), |paired| (paired, 0.0))
    };
    let initial = estimate.value;
    // Unlike in xsf, retry a lossy sum with Maclaurin, stopping when it cannot win.
    if c > 0.0 && estimate.is_lossy() {
        // Put the smaller positive upper parameter first near a negative integer balance.
        let (a, b) = if near_integer && balance.round() < 0.0 && 0.0 < b && b < a {
            (b, a)
        } else {
            (a, b)
        };
        let maclaurin = series_eval_maclaurin_retry(a, b, c, z, estimate.cancellation);
        if maclaurin.cancellation < estimate.cancellation {
            estimate = maclaurin;
        }
    }
    let mut selected = (estimate.value, f64::EPSILON * estimate.cancellation, 1.0);
    // Unlike in xsf, compare with the integer limit where pole rounding can dominate.
    // Pole roundoff scales as ε / offset^2, while the limit error scales as offset.
    let near = near_integer && balance.abs() <= HYP2F1_MAXITER as f64;
    if near
        && offset >= HYP2F1_EPS
        && let Some((limit, error)) = hyp2f1_transform1_near_limit(a, b, c, z, offset, selected.0)
    {
        selected = (limit, error, 1.0);
    }
    // Unlike in xsf, try continuation if the best series sum before the limit check is lossy.
    let continued = estimate
        .is_lossy()
        .then(|| hyp2f1_continuation_estimate(a, b, c, z, selected.0.into()))
        .flatten();
    if let Some(continued) = continued {
        selected = (continued.value, continued.error, continued.value.linf_norm());
    }
    let (mut result, error, scale) = selected;
    // Unlike in xsf, check with the pole offsets retained near an upper pole.
    let pole = |p| pole_rounding(p) > f64::EPSILON.sqrt();
    if near
        && balance.round() > 0.0
        && [a, b].into_iter().any(pole)
        && let Some(check) = hyp2f1_transform1_offset::<false>([a, b, c], w, false)
    {
        if !result.is_finite() {
            result = hyp2f1_transform1_limiting_case([a, b, c], z, true, None, c64)
                .series
                .value;
        }
        let value = check.keep_if_close(result);
        return if value == result {
            retry(value, error, scale)
        } else {
            retry(value, check.error, check.value.linf_norm())
        };
    }
    // Unlike in xsf, retry with paired 1 - z for cancellation or pole loss.
    let cancellation = estimate.cancellation.max(poles);
    let value = hyp2f1_near_balance_retry(a, b, c, w, result.into(), cancellation, false).value;
    // Unlike in xsf, retry nonfinite results or severe cancellation for negative c.
    let value = if estimate.is_continued() || !value.is_finite() {
        hyp2f1_negative_c_retry(a, b, c, z, z_abs, value)
    } else {
        value
    };
    let (mut value, try_gauss, pair, _) = retry(value, error, scale);
    if offset < HYP2F1_EPS && balance < 0.0 && c > 0.0 && value == initial {
        value = retry_rounded_limit(a, b, c, z, balance.round(), value);
    }
    (value, try_gauss, pair, estimate.is_lossy() && continued.is_none())
}

// Unlike in xsf, check a surviving integer limit if rounding x + m loses its pole distance.
#[cold]
fn retry_rounded_limit(a: f64, b: f64, c: f64, z: C64, m: f64, value: C64) -> C64 {
    let lost = |x: f64| (x + m) - m != x && pole_rounding(x + m) > HYP2F1_ETHRESH;
    if !lost(a) && !lost(b) {
        return value;
    }
    // Even allowing for continuation error, the limit must miss the target tolerance.
    hyp2f1_continuation_estimate(a, b, c, z, value.into())
        .filter(|f| (f.value - value).norm() > f.error + HYP2F1_ETHRESH * value.norm())
        .map_or(value, |f| f.value)
}

/// The offset of a - b from an integer below which `hyp2f1_inverse` pairs the two 1/z series,
/// whose poles cancel between them: an empirical cutoff, beyond which the pairing was measured
/// to be less accurate
const TRANSFORM2_POLE_OFFSET: f64 = 1.0 / 1024.0;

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
fn hyp2f1_transform2_near_integer(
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
fn hyp2f1_transform2_pick(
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
fn hyp2f1_inverse_limit(a: f64, b: f64, c: f64, z: C64, euler: bool) -> C64 {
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

// Unlike in xsf, check a lost 1/z power with its gamma coefficient at a common scale,
// or a cancelled connection with Euler's form of both inner series (DLMF 15.8.1).
#[cold]
fn scaled_inverse([a, b, c]: [f64; 3], z: C64, loss: Option<f64>, old: C64) -> Option<Estimate> {
    let [a, b, c] = [a, b, c].map(Dd::new);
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
        let gamma = fold_exp(mul_gamma_ratio([c, q - p], [q, c - p], || Scaled::new(1.0, 0, 0.0))?);
        let power = power::scaled_pow(Dd::new(-z.re), -z.im, -p.hi) * common;
        let rounding = gamma.err + f64::EPSILON * (1.0 + p.hi.abs() + amplification);
        let s =
            offset_series::<false>(params, w, (gamma.m, rounding), power.mantissa, false, false)?;
        let exponent = power.exponent + f64::from(gamma.e);
        Some(Estimate {
            value: c64(ldexp_sat(s.value.re, exponent), ldexp_sat(s.value.im, exponent)),
            error: SERIES_ROUNDOFF * ldexp_sat(s.error, exponent) + f64::MIN_POSITIVE,
        })
    };
    let large = part(b, a, true)?;
    let component = |z: C64| z.re.abs().min(z.im.abs());
    // Rounding the subnormal power perturbs this solution by at most loss times its norm.
    // The other series can take MAXITER updates at SERIES_ROUNDOFF eps each.
    // The budget is a near-agreement heuristic that omits cancellation in that series.
    let budget = (HYP2F1_MAXITER as f64 * SERIES_ROUNDOFF * f64::EPSILON) * component(old);
    if loss.is_some_and(|loss| loss * large.value.norm() <= large.error + budget) {
        return None;
    }
    let sum = large + part(a, b, loss.is_none())?;
    // Keep half the significand in the norm after cancellation. For a lost power, cap each
    // component's estimated error at its magnitude times SQRT_EPSILON.
    (sum.accurate() && (loss.is_none() || sum.error <= SQRT_EPSILON * component(sum.value)))
        .then_some(sum)
}

// A subnormal has an absolute rounding error of at most one unit in its last place; a zero or
// nonfinite value may have lost all.
fn inverse_rounding_loss(size: f64) -> f64 {
    if size.is_normal() {
        0.0
    } else if size.is_subnormal() {
        DENORM_MIN / size
    } else {
        1.0
    }
}

// Unlike in xsf, keep the low part of 1/z: (re + i im)^-1 at the binary exponent it returns.
fn inverse_argument(re: Dd, im: f64) -> (ComplexDd, i32) {
    let n = Dd::new(re.hi.abs().max(im.abs())).frexp().1;
    let (x, y) = (re.ldexp(-n), Dd::new(im).ldexp(-n));
    let norm = x * x + y * y;
    (ComplexDd(x / norm, -y / norm), -n)
}

// Unlike in xsf, bound the tail of a double-double Gauss series. Past the lower pole, each ratio
// (k + x) / (k + y) varies monotonically from its value to one.
fn inverse_tail_bound([a, b, c]: [f64; 3], radius: f64, k: u64, term: C64) -> f64 {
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

// Unlike in xsf, sum a Gauss series (DLMF 15.2.1) of the 1/z connection in double-double with
// one binary exponent for the term and another for the partial sum, so that neither under- nor
// overflows. Returns the sum rounded to binary64, its absolute error estimate and its exponent.
fn inverse_series(
    params: [Dd; 3],
    (w, we): (ComplexDd, i32),
    seed: ScaledC64,
    seed_error: f64,
) -> Option<(C64, f64, f64)> {
    let radius = ldexp_sat(C64::from(w).norm(), f64::from(we));
    let args = params.map(f64::from);
    let mut term = ComplexDd(Dd::new(seed.mantissa.re), Dd::new(seed.mantissa.im));
    let (mut value, mut mass) = (ComplexDd::default(), 0.0);
    let (mut exponent, mut term_e) = (seed.exponent, seed.exponent);
    for k in 0..HYP2F1_MAXITER {
        let shift = Dd::new(C64::from(term).linf_norm()).frexp().1;
        term = term.ldexp(-shift);
        term_e += f64::from(shift);
        if term_e > exponent {
            value = value.ldexp((exponent - term_e) as i32);
            mass = ldexp_sat(mass, exponent - term_e);
            exponent = term_e;
        }
        let t = term.ldexp((term_e - exponent) as i32);
        value = value + t;
        let v = C64::from(value);
        let last = C64::from(t);
        mass += (k + 1) as f64 * cancellation_norm(last) + cancellation_norm(v);
        let tail = if series_term_small(last.linf_norm(), v, f64::EPSILON) {
            inverse_tail_bound(args, radius, k, last)
        } else {
            f64::INFINITY
        };
        // Truncate at double-double precision, or at output precision at the iteration limit.
        let tolerance = if k + 1 == HYP2F1_MAXITER {
            f64::EPSILON
        } else {
            EPSILON_SQ
        };
        if tail <= tolerance * v.linf_norm() {
            let error = seed_error * v.norm() + SERIES_ROUNDOFF * EPSILON_SQ * mass + tail;
            return Some((v, error, exponent));
        }
        let k = k as f64;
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
        let (value, _) = sum_scaled_parts(parts.map(|(v, _, e)| (v, 0.0, e)));
        let total = |bounds: [f64; 2]| {
            (0..2)
                .map(|i| ldexp_sat(bounds[i], parts[i].2 - value.exponent))
                .sum::<f64>()
        };
        let error = total(parts.map(|(_, n, _)| n)) + f64::EPSILON * value.mantissa.norm();
        let lost = total([0, 1].map(|i| parts[i].0.norm() * loss[i]));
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
        let replaces = |m: f64, fallback: f64, err: f64, unscaled: bool| {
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
            resolved && (!fallback.is_finite() || self.error <= err)
        };
        let m = self.value.mantissa;
        let taken = [
            replaces(m.re, old.re, errors.re, unscaled[0]),
            replaces(m.im, old.im, errors.im, unscaled[1]),
        ];
        let pick = |taken, m, fallback| if taken { ldexp_sat(m, e) } else { fallback };
        (c64(pick(taken[0], m.re, old.re), pick(taken[1], m.im, old.im)), taken)
    }
}

impl From<Estimate> for InverseEstimate {
    fn from(estimate: Estimate) -> Self {
        Self {
            value: ScaledC64 {
                mantissa: estimate.value,
                exponent: 0.0,
            },
            error: estimate.error,
            lost: 0.0,
            exclusive: false,
        }
    }
}

// Unlike in xsf, evaluate both connection coefficients before rounding into binary64.
#[cold]
fn scaled_inverse_sum(
    [a, b, c]: [f64; 3],
    z: C64,
    loss: [f64; 2],
    signed_dd: bool,
) -> Option<InverseEstimate> {
    // Unlike in xsf, take the upper lip of the cut as the conjugate of the lower one, also where a
    // component cancels to zero.
    if z.is_real() && z.re > 1.0 && z.im.is_sign_positive() {
        let lower = scaled_inverse_sum([a, b, c], z.conj(), loss, signed_dd)?;
        let mantissa = lower.value.mantissa.conj();
        let value = ScaledC64 {
            mantissa,
            ..lower.value
        };
        return Some(InverseEstimate { value, ..lower });
    }
    let (a, b, c) = (Dd::new(a), Dd::new(b), Dd::new(c));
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
            mul_gamma_ratio([c, q - p], [q, c - p], || Scaled::new(1.0, 0, 0.0))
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
        let direct = inverse_series([p, upper, lower], w, seed, error);
        // Unlike in xsf, also take Euler's transformation (DLMF 15.8.1), with the rounding of
        // its power.
        let power_error = error + SERIES_ROUNDOFF * f64::EPSILON;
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
            [([p, c - q, lower], -p), ([1.0 - q, upper, lower], -upper)]
                .map(|(params, d)| inverse_series(params, u, transformed(d), power_error))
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

fn hyp2f1_inverse(a: f64, b: f64, c: f64, z: C64, z_abs: f64) -> C64 {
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

/// F(a, b; c; z) from the Lopez-Temme series, if it cancels less than half as much as the 1/z
/// series lost to `cancellation` (the estimates use different norms) and its estimated summation
/// roundoff is below sqrt(EPSILON)
fn hyp2f1_lopez_temme_retry(a: f64, b: f64, c: f64, z: C64, cancellation: f64) -> Option<Estimate> {
    let (p, q, prefactor, euler) = lopez_temme_form(a, b, c, z);
    // (not if a prefactor component is subnormal or zero, as the result would lose it)
    let normal = |f: C64| f.re.is_normal() && (f.im.is_normal() || z.is_real());
    if !normal(prefactor) || !euler.is_none_or(normal) {
        return None;
    }
    let paired = lopez_temme_paired(p, q, c, z, SERIES_RETRY_MAXITER)?;
    let result = prefactor * paired.value;
    let value = euler.map_or(result, |euler| euler * result);
    let accurate = 2.0 * paired.cancellation < cancellation && paired.is_accurate();
    (accurate && value.norm().is_normal()).then(|| Cancelled { value, ..paired }.into())
}

// Unlike in xsf, raise the Ferrers order for F(1/2,1/2;1/2-n;z) (DLMF 14.3.1,
// 14.10.1). This avoids cancellation in the Euler-transformed polynomial.
fn hyp2f1_ferrers(n: u64, z: C64) -> C64 {
    let y = z.im;
    let tiny = f64::MIN_POSITIVE.sqrt() * (1.0 - z.re).abs().min(1.0);
    let tiny_phase = y != 0.0 && y.abs() < tiny;
    let z = if tiny_phase {
        c64(z.re, 0.0_f64.copysign(y))
    } else {
        z
    };
    let w = 1.0 - z;
    let ratio = z / w;
    let mut previous = 1.0 / w.sqrt();
    let n_f = n as f64;
    // Sum the differences when successive values can be nearly equal. On the real
    // axis below the equator this also preserves the difference needed for F'_n.
    let (mut value, diff) =
        if (1.0 - ratio).norm_sqr() >= 0.25 || (tiny_phase && (1.0 - 2.0 * z.re) * n_f > 1.0) {
            let mut diff = -ratio * previous;
            let mut value = previous;
            let mut comp = C64::ZERO;
            tools::kahan_step(&mut value, &mut comp, diff);
            for j in 1..n {
                let k = (2.0 * j as f64).powi(2);
                diff = ratio * (previous / (k - 1.0) - diff);
                previous = value;
                tools::kahan_step(&mut value, &mut comp, diff);
            }
            (value, diff)
        } else {
            // At the equator F_n vanishes for odd n. Form 1-r from 1-2z to retain
            // the distance to the root.
            let linear = (1.0 - 2.0 * z) / w;
            let mut value = linear * previous;
            for j in 1..n {
                let k = (2.0 * j as f64).powi(2);
                let next = linear * value + ratio * (previous + previous / (k - 1.0));
                (previous, value) = (value, next);
            }
            (value, value - previous)
        };
    if tiny_phase {
        // z F'_n = -(n+1/2)(F_(n+1)-F_n). Use the next difference divided by z
        // before scaling by Im(z), so even a subnormal ordinate retains its phase.
        let h = diff - previous / ((2.0 * n_f).powi(2) - 1.0);
        let factor = (n_f + 0.5) / w.re;
        let component = if z.re > 1.0 { -h.im } else { h.re };
        let derivative = factor * component;
        let offset = if derivative.is_infinite() {
            (y * component) * factor
        } else {
            y * derivative
        };
        if z.re > 1.0 {
            value.re = offset;
        } else {
            value.im = offset;
            // At the odd equatorial root the leading real part is quadratic.
            // The hypergeometric ODE gives F''(1/2) = (4n+2) F'(1/2).
            if z.re == 0.5 && n % 2 == 1 {
                value.re = -((2.0 * n_f + 1.0) * y) * offset;
            }
        }
    }
    value
}

fn hyp2f1_c64(a: f64, b: f64, c: f64, z: C64) -> C64 {
    /* Special Cases
     * nan input */
    if a.is_nan() || b.is_nan() || c.is_nan() || z.is_nan() {
        return C64::NAN;
    }

    /* Takes constant value 1 when a = 0 or b = 0, even if c is a non-positive
     * integer. This follows mpmath. */
    if a == 0.0 || b == 0.0 {
        return C64::ONE;
    }
    // Unlike in xsf, 2F1 -> 1 as c -> inf (DLMF 15.12.2), also at z = 1 (DLMF 15.4.20)
    if c == f64::INFINITY && a.is_finite() && b.is_finite() && z.is_finite() {
        return C64::ONE;
    }
    let z_abs = z.norm();
    // Equals 1 when z i 0, unless c is 0.
    if z_abs == 0.0 {
        if c != 0.0 {
            return C64::ONE;
        }
        // Returning real part NAN and imaginary part 0 follows mpmath.
        return C64::NAN_RE;
    }
    let a_neg_int = is_neg_int(a);
    let b_neg_int = is_neg_int(b);
    let c_non_pos_int = is_nonpos_int(c);
    /* Diverges when c is a non-positive integer unless a is an integer with
     * c <= a <= 0 or b is an integer with c <= b <= 0, (or z equals 0 with
     * c != 0) Cases z = 0, a = 0, or b = 0 have already been handled. We follow
     * mpmath in handling the degenerate cases where any of a, b, c are
     * non-positive integers. See [3] for a treatment of degenerate cases. */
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
    /* Reduces to a polynomial when a or b is a negative integer.
     * If a and b are both negative integers, we take care to terminate
     * the series at a or b of smaller magnitude. This is to ensure proper
     * handling of situations like a < c < b <= 0, a, b, c all non-positive
     * integers, where terminating at a would lead to a term of the form 0 / 0. */
    if a_neg_int || b_neg_int {
        return polynomial::terminating_direct(a, b, c, z);
    }
    let value = hyp2f1_nonterminating(a, b, c, z, z_abs);
    hyp2f1_upper_recurrence(a, b, c, z, z_abs, value)
}

// Unlike in xsf, check a large upper parameter by its recurrence (DLMF 15.5.11), as Cephes
// `hyp2f1ra` does for real z. Its seeds use the Gauss series in z, or in z / (z - 1) if that is
// smaller, as Cephes `hyp2f1` does for z < -0.5.
fn hyp2f1_upper_recurrence(a: f64, b: f64, c: f64, z: C64, z_abs: f64, value: C64) -> C64 {
    let (a, b) = if b.abs() > a.abs() { (b, a) } else { (a, b) };
    // As a heuristic, the terms grow like |a x|^k / k!, so they may cancel beyond
    // `HYP2F1_ETHRESH` when e^|a x| does, and the series is practical for |x| < 0.9.
    // Sampled cases with c > 0 and a b < 0 showed no improvements.
    let cancels = |x_abs: f64| a.abs() * x_abs > (HYP2F1_ETHRESH / f64::EPSILON).ln();
    let large = a.abs() > c.abs() + 1.0 && a.abs() < HYP2F1_MAX_FIXED_TERMS as f64;
    if !(large && cancels(0.9) && (c < 0.0 || a * b > 0.0)) {
        return value;
    }
    let w = z / (z - 1.0);
    let w_abs = w.norm();
    let pfaff = w_abs < z_abs;
    let x_abs = if pfaff { w_abs } else { z_abs };
    if !(x_abs < 0.9 && cancels(x_abs)) {
        return value;
    }
    let rounding = difference_rounding(c, b);
    let seed = |t| {
        // F(0, b; c; z) = 1 exactly; the conditioned series rejects its zero terms.
        if t == 0.0 {
            Some(C64::ONE.into())
        } else if pfaff {
            gauss_form([t, c - b, c], z, w, t, rounding)
        } else {
            gauss_form([t, b, c], z, z, 0.0, 0.0)
        }
    };
    // As in Cephes, start next to c if a is beyond it, else next to zero, so that no step crosses
    // either.
    let beyond = if c < 0.0 { a <= c } else { a >= c };
    let n = if beyond { (a - c).round() } else { a.round() };
    let t = a - n;
    seed(t)
        .and_then(|first| Some([first, seed(t + n.signum())?]))
        .and_then(|seeds| polynomial::degree_recurrence(b, c, z, t, n, seeds))
        .filter(Estimate::resolved)
        .map_or(value, |estimate| estimate.keep_if_close(value))
}

fn hyp2f1_nonterminating(a: f64, b: f64, c: f64, z: C64, z_abs: f64) -> C64 {
    let in_annulus = (0.9..1.1).contains(&z_abs);
    let lopez_temme = || in_annulus && z.re >= 0.0 && (1.0 - z).norm() >= 0.9;
    let euler = || is_neg_int(c - a) || is_neg_int(c - b);
    let mut continuation = None;
    // Unlike in xsf, try a beta contour for a large negative nonintegral upper parameter.
    // Reuse the strict pass only when Lopez-Temme loses precision and Euler cannot return.
    let endpoint = match beta_endpoints::evaluate(a, b, c, z, z_abs, || {
        a.max(b) > 0.0
            && lopez_temme()
            && !euler()
            && continuation
                .get_or_insert_with(|| hyp2f1_lopez_temme(a, b, c, z, z_abs))
                .1
    }) {
        Some(beta_endpoints::Endpoint::Accepted(value)) => return value,
        Some(beta_endpoints::Endpoint::Bounded(estimate)) => Some(estimate),
        None => None,
    };
    // Kummer's Theorem for z = -1; c = 1 + a - b (DLMF 15.4.26)
    if (z + 1.0).norm() < HYP2F1_EPS && (1.0 + a - b - c).abs() < HYP2F1_EPS {
        return c64(four_gammas(a - b + 1.0, 0.5 * a + 1.0, a + 1.0, 0.5 * a - b + 1.0), 0.0);
    }
    // Unlike in xsf, use Gauss summation before checking for a rounded Euler polynomial.
    if z.re == 1.0 && z.is_real() {
        // The Euler factor can give a signed real zero on the lower lip.
        let exact_zero = |y| if z.im.is_sign_negative() { y } else { 0.0 };
        if let Some(y) = hyp2f1_at_1(a, b, c, || f64::INFINITY, exact_zero) {
            return c64(y, 0.0);
        }
    }
    /* If one of c - a or c - b is a negative integer, reduces to evaluating
     * a polynomial through an Euler hypergeometric transformation.
     * (DLMF 15.8.1) */
    if euler() {
        let value = polynomial::euler(a, b, c, z, z_abs);
        if !value.is_finite() && z.is_finite() && z != C64::ONE {
            // Unlike in xsf, retry with the reversed polynomial.
            return polynomial::euler_reversed(a, b, c, z).unwrap_or(value);
        }
        return value;
    }
    /* Diverges as real(z) -> 1 when c <= a + b.
     * Todo: Actually check for overflow instead of using a fixed tolerance for
     * all parameter combinations like in the Fortran original. */
    if (1.0 - z.re).abs() < HYP2F1_EPS && z.is_real() && c - a - b <= 0.0 {
        return C64::INFINITY;
    }
    // Gauss's Summation Theorem for z = 1; c - a - b > 0 (DLMF 15.4.20).
    if z.re == 1.0 && z.is_real() && c - a - b > 0.0 {
        return c64(four_gammas(c, c - a - b, c - a, c - b), 0.0);
    }
    // Unlike in xsf, check a lossy result against other series forms for c < 0.
    let checked = |(value, lossy)| hyp2f1_negative_c_forms(a, b, c, z, value, lossy);
    /* |z| < 0.9, z.real() >= 0. Use the Maclaurin Series. */
    if z_abs < 0.9 && z.re >= 0.0 {
        return checked(hyp2f1_maclaurin(a, b, c, z, z_abs));
    }
    /* Points near exp(iπ/3), exp(-iπ/3) not handled by any of the standard
     * transformations. Use series of López and Temme [5]. These regions
     * were not correctly handled by Zhang and Jin's implementation.
     * -------------------------------------------------------------------------*/
    if continuation.is_some() || lopez_temme() {
        let (value, lossy) = continuation.unwrap_or_else(|| hyp2f1_lopez_temme(a, b, c, z, z_abs));
        return checked((endpoint.map_or(value, |estimate| estimate.keep_if_close(value)), lossy));
    }
    /* z/(z - 1) transformation (DLMF 15.8.1). Avoids cancellation issues that
     * occur with Maclaurin series for real(z) < 0.
     * -------------------------------------------------------------------------*/
    if z_abs < 1.1 && z.re < 0.0 {
        return checked(hyp2f1_pfaff(a, b, c, z));
    }
    /* 1 - z transformation (DLMF 15.8.4). */
    if in_annulus {
        let (value, try_gauss, pair, check_offset) = hyp2f1_near_one(a, b, c, z, z_abs);
        // Unlike in xsf, retain lower pole offsets and pair cancelling tails near unit balance.
        if let Some(check) = hyp2f1_lower_pole(a, b, c, 1.0 - z, value) {
            return check;
        }
        // Unlike in xsf, retry a NaN with a and b swapped if the Gauss series confirms it.
        let d = c - b - a;
        let limit = d != c - a - b && (d - d.round()).abs() < HYP2F1_EPS;
        if value.is_nan() && limit && b.abs() <= 1.0 && z_abs < 1.0 {
            let (retry, ..) = hyp2f1_near_one(b, a, c, z, z_abs);
            let tol = HYP2F1_ETHRESH * retry.linf_norm();
            if centered_series(b, a, c, z, 0.0, None)
                .is_some_and(|s| s.error + (s.value - retry).norm() < tol)
            {
                return retry;
            }
        }
        // Unlike in xsf, check a lossy connection against the Gauss series past the pole.
        let value = if try_gauss {
            gauss_pole_retry(a.max(b), a.min(b), c, z, value)
        } else {
            value
        };
        // Unlike in xsf, pair the cancelling connection tails near a nonzero integer balance.
        let value = if pair {
            near_integer_connection(a, b, c, 1.0 - z, value).unwrap_or(value)
        } else {
            value
        };
        // Unlike in xsf, check a lossy sum that continuation did not replace componentwise with
        // the scaled 1 - z connection in the Pfaff and Euler forms of its series.
        let check =
            check_offset.then(|| hyp2f1_transform1_offset::<false>([a, b, c], 1.0 - z, true));
        return check.flatten().map_or(value, |check| {
            let keep = |old, new| keep_close_component(old, new, check.error);
            c64(keep(value.re, check.value.re), keep(value.im, check.value.im))
        });
    }
    /* 1/z transformation (DLMF 15.8.2). */
    let value = hyp2f1_inverse(a, b, c, z, z_abs);
    // Unlike in xsf, check the result with the centered Pfaff series.
    hyp2f1_rounded_pole_retry(a, b, c, z, value)
}

pub trait Hyp2F1Arg: crate::sealed::Sealed {
    fn hyp2f1(self, a: f64, b: f64, c: f64) -> Self;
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
    fn hyp2f1(self, a: f64, b: f64, c: f64) -> Self {
        // Unlike in xsf, try the symmetric real fast path before Cephes.
        hyp2f1_symmetric_real(a, b, c, self)
            .unwrap_or_else(|| crate::xsf::cephes::hyp2f1(a, b, c, self))
    }
}

impl Hyp2F1Arg for num_complex::Complex<f64> {
    #[inline]
    fn hyp2f1(self, a: f64, b: f64, c: f64) -> Self {
        // Unlike in xsf, exactly real arguments can use the symmetric real fast path.
        if self.im == 0.0
            && let Some(value) = hyp2f1_symmetric_real(a, b, c, self.re)
        {
            return Self::new(value, 0.0);
        }
        self.via(|z| hyp2f1_c64(a, b, c, z))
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
    z.hyp2f1(a, b, c)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utils::DENORM_MIN;

    #[test]
    fn gauss_pole_converged_at_crossing() {
        let (a, b, c) =
            (1.332_267_636_244_512e-21, -4_000.000_000_000_002_3, -4_000.000_000_000_000_5);
        let z = c64(0.999_999_99, 0.0);
        let min = gauss_pole_min_sum(a, b, c, z).unwrap();
        assert_eq!(centered_series(a, b, c, z, 0.0, Some(min)).unwrap().value, C64::ONE);
    }

    #[test]
    fn scaled_series_generator_range() {
        for ([p, q, r], term) in
            [([300, 300, 99], 999), ([350, 350, 240], 917), ([-1074, 600, 60], 3)]
        {
            let params = [p, q, r].map(|n| Dd::new(ldexp_sat(1.0, n.into())));
            let mut terms = scaled_series_generator::<false, _, _>(params, c64(0.5, 0.0), 1.0);
            let [_, _, last] = [(); 3].map(|()| terms());
            assert_eq!(last, c64(pow2(term), 0.0));
        }
        let params = [300, 300, 80].map(|n| Dd::new(pow2(n)));
        let mut terms = scaled_series_generator::<false, _, _>(params, c64(0.5, DENORM_MIN), 1.0);
        let [_, term] = [(); 2].map(|()| terms());
        assert_eq!(term, c64(pow2(519), pow2(-554)));
    }

    #[test]
    fn gauss_pole_budget() {
        for (a, b, c, z, fits) in [
            (0.5, -52.1, -49.987, c64(0.98, 0.198_997_487_4), false),
            (1.0, -5990.01, -5988.99, c64(0.99, 0.0), false),
            (1.0, -50.01, -48.99, c64(0.95, 0.3), false),
            (1.0, -50.01, -48.99, c64(0.6, 0.79), true),
        ] {
            assert_eq!(gauss_pole_min_sum(a, b, c, z).is_some(), fits);
        }
    }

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
