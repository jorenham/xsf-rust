//! Translated into pure Rust from `xsf/cdflib.h` (scipy/xsf@09c93c7).
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.
//!
//! Note that our `igam` and `igamc` can differ from those in xsf in the last bits (e.g. because
//! `f64::exp_m1` is used instead of the Cephes `expm1`), so the roots found by `gdtrib` can as well.

use crate::ext::{exp_rounded, ln_dd};
use crate::xsf::cephes::dd_real::ldexp_f64;
use crate::xsf::cephes::{igam, igamc, lgam1p};
use crate::xsf::gamma::gammaincinv;
use crate::xsf::tools::{bracket_root_for_cdf_inversion, find_root_chandrupatla};

/// Inverse of [`gdtr`](crate::gdtr) with respect to `a`
///
/// Corresponds to [`scipy.special.gdtria`][gdtria], and `xsf::gdtria`.
///
/// [gdtria]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.gdtria.html
///
/// # Definition
///
/// The rate $a > 0$ with
///
/// $$
/// P(b, a x) = p,
/// $$
///
/// where $b > 0$ is the shape, $x > 0$, $0 \le p \le 1$, and $P$ is the regularized lower
/// incomplete gamma function [^DLMF].
///
/// - Returns `NaN` if $x = 0$, $b < 0$ or $p \notin [0, 1]$.
///
/// # See also
/// - [`gdtr`](crate::gdtr): cumulative distribution function of the gamma distribution
/// - [`gdtrib`]: inverse of [`gdtr`](crate::gdtr) with respect to `b`
/// - [`gdtrix`]: inverse of [`gdtr`](crate::gdtr) with respect to `x`
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.2.E4>.
#[must_use]
#[inline]
pub fn gdtria(p: f64, b: f64, x: f64) -> f64 {
    if x == 0.0 {
        f64::NAN
    } else if b == 0.0 && p == 0.0 {
        if x.is_infinite() && x > 0.0 {
            f64::NAN
        } else {
            0.0
        }
    } else {
        gammaincinv_div(b, p, x)
    }
}

/// Inverse of [`gdtr`](crate::gdtr) with respect to `x`
///
/// Corresponds to [`scipy.special.gdtrix`][gdtrix], and `xsf::gdtrix`.
///
/// [gdtrix]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.gdtrix.html
///
/// # Definition
///
/// The $x \ge 0$ with
///
/// $$
/// P(b, a x) = p,
/// $$
///
/// where $a > 0$ is the rate, $b > 0$ the shape, $0 \le p \le 1$, and $P$ is the regularized lower
/// incomplete gamma function [^DLMF].
///
/// - Returns `NaN` if $a = b = 0$, $a$ or $b$ is $+\infty$, $b < 0$ or $p \notin [0, 1]$.
///
/// # See also
/// - [`gdtr`](crate::gdtr): cumulative distribution function of the gamma distribution
/// - [`gdtria`]: inverse of [`gdtr`](crate::gdtr) with respect to `a`
/// - [`gdtrib`]: inverse of [`gdtr`](crate::gdtr) with respect to `b`
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.2.E4>.
#[must_use]
#[inline]
pub fn gdtrix(a: f64, b: f64, p: f64) -> f64 {
    if a == 0.0 && b == 0.0 {
        return f64::NAN;
    }
    // if a or b is positive infinite, return NaN
    if (a.is_infinite() || b.is_infinite()) && (a >= 0.0 && b >= 0.0) {
        return f64::NAN;
    }
    gammaincinv_div(b, p, a)
}

/// `gammaincinv(b, p) / s`, with a subnormal root scaled before rounding
fn gammaincinv_div(b: f64, p: f64, s: f64) -> f64 {
    // Unlike in xsf, the root y <= p^(1/b) underflows for subnormal b.
    if 0.0 < b && b < f64::MIN_POSITIVE && 0.0 < p && p < 1.0 && s > 0.0 {
        0.0
    } else {
        let y = gammaincinv(b, p);
        // Unlike in xsf, solve the leading term P(b, y) ≈ y^b / Γ(b + 1) for ln(y) where y
        // underflows (DLMF 8.7.1), except for b = 1, where p / s can be an exact rounding midpoint.
        if y < f64::MIN_POSITIVE && p > 0.0 && s > 0.0 && b != 1.0 {
            let ln_r = (ln_dd(p) + lgam1p(b)) / b - ln_dd(s);
            // `max` replaces the NaN where ln(y) overflows, and the root underflows.
            exp_rounded(ln_r).max(0.0)
        } else {
            y / s
        }
    }
}

/// Inverse of [`gdtr`](crate::gdtr) with respect to `b`
///
/// Corresponds to [`scipy.special.gdtrib`][gdtrib].
///
/// [gdtrib]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.gdtrib.html
///
/// # Definition
///
/// The shape $b > 0$ with
///
/// $$
/// P(b, a x) = p,
/// $$
///
/// where $a > 0$ is the rate, $x \ge 0$, $0 \le p \le 1$, and $P$ is the regularized lower
/// incomplete gamma function [^DLMF].
///
/// - Returns `NaN` if $a \le 0$, $x < 0$, $x = p = 0$, $p \notin [0, 1]$, or $a$ or $x$ is
///   infinite.
///
/// # See also
/// - [`gdtr`](crate::gdtr): cumulative distribution function of the gamma distribution
/// - [`gdtrc`](crate::gdtrc): survival function of the gamma distribution
/// - [`gdtria`]: inverse of [`gdtr`](crate::gdtr) with respect to `a`
/// - [`gdtrix`]: inverse of [`gdtr`](crate::gdtr) with respect to `x`
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.2.E4>.
#[must_use]
pub fn gdtrib(a: f64, p: f64, x: f64) -> f64 {
    if p.is_nan() || a.is_nan() || x.is_nan() {
        return f64::NAN;
    }
    if !(0.0..=1.0).contains(&p) {
        return f64::NAN;
    }
    if !(a > 0.0) || a.is_infinite() {
        return f64::NAN;
    }
    if !(x >= 0.0) || x.is_infinite() {
        return f64::NAN;
    }
    if x == 0.0 {
        if p == 0.0 {
            return f64::NAN;
        }
        /* gdtrib(a, p, x) tends to 0 as x -> 0 when p > 0 */
        return 0.0;
    }
    if p == 0.0 {
        /* gdtrib(a, p, x) tends to infinity as p -> 0 from the right when x > 0. */
        return f64::INFINITY;
    }
    if p == 1.0 {
        /* gdtrib(a, p, x) tends to 0 as p -> 1.0 from the left when x > 0. */
        return 0.0;
    }
    let q = 1.0 - p;
    let func = |b: f64| {
        if p <= q {
            return igam(b, a * x) - p;
        }
        q - igamc(b, a * x)
    };
    find_positive_root(func, f64::MIN_POSITIVE, f64::MAX, false)
}

/// Root of `func` in `[lower_bound, upper_bound]`, or 0 or inf if it lies below or above, or NaN if
/// the search fails
pub(crate) fn find_positive_root(
    func: impl Fn(f64) -> f64,
    lower_bound: f64,
    upper_bound: f64,
    increasing: bool,
) -> f64 {
    find_positive_root_from(func, 0, lower_bound, upper_bound, increasing)
}

/// As in [`find_positive_root`], starting at `8^k` with `k` in `[-357, 340]`.
/// Both `8^k` and 1, and `8^(k + 1)` if `k > 0`, must lie within `[lower_bound, upper_bound]`.
pub(crate) fn find_positive_root_from(
    func: impl Fn(f64) -> f64,
    k: i32,
    lower_bound: f64,
    upper_bound: f64,
    increasing: bool,
) -> f64 {
    /* To explain the magic constants used below:
     * start is the initial guess for the root. -0.875 * start is the initial step size
     * for the leading bracket endpoint if the bracket search will proceed to the
     * left, likewise 7.0 * start is the initial step size when the bracket search will
     * proceed to the right. 0.125 is the scale factor for a left moving bracket
     * search and 8.0 the scale factor for a right moving bracket search. These
     * constants are chosen so that:
     *
     * 1. The scale factor and bracket endpoints remain powers of 2, allowing for
     *    exact arithmetic, preventing roundoff error from causing numerical catastrophe
     *    which could lead to unexpected results.
     * 2. The bracket sizes remain constant in a relative sense. Each candidate bracket
     *    will contain roughly the same number of floating point values. This means that
     *    the number of necessary function evaluations in the worst case scenario for
     *    Chandrupatla's algorithm will remain constant.
     *
     * `increasing` specifies whether the function is increasing. For start = 1.0, 359 is equal to
     * max(ceil(log_8(DBL_MAX)), ceil(log_(1/8)(DBL_TRUE_MIN))) + 1. An upper bound for the
     * number of iterations needed in this bracket search to check all positive floating point
     * values, including the subnormals.
     */
    // Unlike in xsf, the search can start away from 1, adding up to |k| steps in one direction.
    let bracket = |k: i32| {
        let start = ldexp_f64(1.0, 3 * k);
        bracket_root_for_cdf_inversion(
            &func,
            start,
            lower_bound,
            upper_bound,
            -0.875 * start,
            7.0 * start,
            0.125,
            8.0,
            increasing,
            359 + u64::from(k.unsigned_abs()),
        )
    };
    let mut bounds = bracket(k);
    if k != 0 && (bounds.2 == 0.0 || bounds.3 == 0.0) {
        // Use the original search to resolve ties on a rounded CDF plateau.
        bounds = bracket(0);
    }
    let (xl, xr, f_xl, f_xr, bracket_status) = bounds;
    if bracket_status == 1 {
        return 0.0;
    }
    if bracket_status == 2 {
        return f64::INFINITY;
    }
    if bracket_status >= 3 {
        return f64::NAN;
    }
    // Unlike in xsf, the absolute tolerance is 2 subnormal ulps instead of `1e-100`, so that roots
    // below `~1e-84` keep their relative precision, and subnormal ones end at adjacent values
    let (result, root_status) =
        find_root_chandrupatla(&func, xl, xr, f_xl, f_xr, f64::EPSILON, f64::from_bits(2), 100);
    if root_status != 0 {
        /* The root finding return should only fail if there's a bug in our code. */
        return f64::NAN;
    }
    result
}
