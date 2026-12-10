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
//! Maclaurin, López–Temme, Pfaff, near-one and inverse evaluations each have a regional module.
//! The inverse connection uses `inverse_limit` for integer differences and paired series for
//! nearly integral a − b, and `inverse_scaled` for scaled sums. The regions share Taylor
//! continuation, negative-c and centered retries, polynomial and beta-endpoint evaluations, and
//! the series, paired, gamma, power and error helpers.

mod beta_endpoints;
mod centered;
mod continuation;
mod estimate;
mod gamma_ratio;
mod inverse;
mod inverse_limit;
mod inverse_scaled;
mod lopez_temme;
mod maclaurin;
mod near_one;
mod negative_c;
mod paired;
mod pfaff;
mod polynomial;
mod power;
mod series;

use crate::utils::{is_neg_int, is_nonpos_int, pow2};
use crate::xsf::c64::{C64, ViaC64, c64};
use crate::xsf::cephes::hyp2f1::{HYP2F1_ETHRESH, hyp2f1_at_1};
use centered::{centered_series, gauss_pole_retry, hyp2f1_rounded_pole_retry};
pub(crate) use continuation::hyp2f1_continued_c64;
use estimate::{Estimate, keep_close_component};
use gamma_ratio::{difference_rounding, four_gammas};
use inverse::hyp2f1_inverse;
use lopez_temme::hyp2f1_lopez_temme;
use maclaurin::hyp2f1_maclaurin;
use near_one::{
    hyp2f1_lower_pole, hyp2f1_near_one, hyp2f1_transform1_offset, near_integer_connection,
};
use negative_c::hyp2f1_negative_c_forms;
use pfaff::hyp2f1_pfaff;
use series::{HYP2F1_MAX_FIXED_TERMS, gauss_form};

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

/// The factor by which a replacement sum must cancel less, as the estimates can overstate the
/// roundoff of two sums by factors that differ by about 30
const LOSS_MARGIN: f64 = 100.0;

const CERT_U: f64 = f64::EPSILON / 2.0;
const OUTWARD: f64 = 1.0 + 32.0 * CERT_U;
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
    let near_int = |t: f64| (t - t.round()).abs() < HYP2F1_EPS;
    is_neg_int(c - a) || is_neg_int(c - b) || near_int(if x < 1.1 { c - a - b } else { a - b })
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
