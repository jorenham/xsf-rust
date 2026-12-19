//! Translated into pure Rust from `xsf/cephes/fdtr.h` (scipy/xsf@09c93c7).
//!
//! Cephes Math Library Release 2.3:  March, 1995
//! Copyright 1984, 1987, 1995 by Stephen L. Moshier
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.

use core::f64::consts::LN_2;

use crate::consts::{EGAMMA, MIN_SUBNORMAL_EXP, SQRT_EPSILON};
use crate::xsf::cephes::consts::MACHEP;
use crate::xsf::cephes::igam::{igam, igamc};
use crate::xsf::cephes::incbet::{betainc_xy, betainc_xy_lambda, incbet};
use crate::xsf::cephes::incbi::{betainccinv_refine, incbi, incbi_dist};
use crate::xsf::cephes::{lgam1p, ln_a_beta, psi};
use crate::xsf::expint::exp1;

/// Complemented F distribution
///
/// Returns the area from x to infinity under the F density
/// function (also known as Snedcor's density or the
/// variance ratio density).
///
/// The incomplete beta integral is used, according to the
/// formula
///
/// ```text
///  1-P(x) = incbet( df2/2, df1/2, (df2/(df2 + df1*x) ).
/// ```
///
/// ACCURACY:
///
/// Tested at random points (a,b,x) in the indicated intervals.
///
/// ```text
///                x     a,b                     Relative error:
/// arithmetic  domain  domain     # trials      peak         rms
///    IEEE      0,1    1,100        20000      4.5e-14     3.5e-15
///    IEEE      1,5    1,100        20000      4.0e-14     1.3e-14
///    IEEE      0,1    1,10000      20000      2.3e-11     7.1e-13
///    IEEE      1,5    1,10000      20000      4.7e-11     6.1e-12
/// ```
///
/// Outputs smaller than the IEEE gradual underflow threshold
/// were excluded from these statistics.
///
/// See also incbet.c.
///
/// ERROR MESSAGES:
///
/// ```text
///   message         condition      value returned
/// fdtrc domain    a<=0, b<=0, x<0       NaN
/// ```
pub(crate) fn fdtrc(a: f64, b: f64, x: f64) -> f64 {
    if (a <= 0.0) || (b <= 0.0) || (x < 0.0) {
        return f64::NAN;
    }
    if let Some(q) = fdtr_rounded_tail(a, b, x, true) {
        return q;
    }
    let (w, w1) = fdtr_w(a, b, x);
    if b < 2.0 * f64::MIN_POSITIVE && a < f64::INFINITY && 0.0 < x && x < f64::INFINITY {
        // Unlike in xsf, the limit `A / (A + B)` of `I_y(B, A)` as `B -> 0`, as in `fdtr`
        a / (a + b)
    } else if let Some((_, q)) = fdtr_tiny_y(a, b, x) {
        q
    } else if b == f64::INFINITY {
        // Unlike in xsf, where `w` is NaN: the chi-square survival function of `a x`, the limit
        fdtr_chi2(a, x).1
    } else if let Some((q, _)) = fdtr_tiny_y(b, a, 1.0 / x)
        && x >= f64::MIN_POSITIVE
    {
        // Unlike in xsf, likewise `fdtr(b, a, 1 / x)` if `a x / b` is subnormal
        q
    } else if let Some((_, q)) = fdtr_tiny_w(a, b, x, w) {
        // Unlike in xsf, also if `1 / x` overflows, or only `a x` is subnormal
        q
    } else {
        fdtr_betainc(b, a, w1, w, Some(-fdtr_lambda(a, x, w1)))
    }
}

/// F distribution
///
/// Returns the area from zero to x under the F density
/// function (also known as Snedcor's density or the
/// variance ratio density).  This is the density
/// of x = (u1/df1)/(u2/df2), where u1 and u2 are random
/// variables having Chi square distributions with df1
/// and df2 degrees of freedom, respectively.
///
/// The incomplete beta integral is used, according to the
/// formula
///
/// ```text
///     P(x) = incbet( df1/2, df2/2, (df1*x/(df2 + df1*x) ).
/// ```
///
/// The arguments a and b are greater than zero, and x is
/// nonnegative.
///
/// ACCURACY:
///
/// Tested at random points (a,b,x).
///
/// ```text
///                x     a,b                     Relative error:
/// arithmetic  domain  domain     # trials      peak         rms
///    IEEE      0,1    0,100        20000      8.9e-14     1.3e-14
///    IEEE      1,5    0,100        20000      9.6e-14     2.7e-15
///    IEEE      0,1    1,10000      20000      4.0e-11     6.7e-12
///    IEEE      1,5    1,10000      20000      1.1e-11     2.9e-13
/// ```
///
/// Outputs smaller than the IEEE gradual underflow threshold
/// were excluded from these statistics.
///
/// See also incbet.c.
///
/// ERROR MESSAGES:
///
/// ```text
///   message         condition      value returned
/// fdtr domain     a<=0, b<=0, x<0       NaN
/// ```
pub(crate) fn fdtr(a: f64, b: f64, x: f64) -> f64 {
    if (a <= 0.0) || (b <= 0.0) || (x < 0.0) {
        return f64::NAN;
    }
    if let Some(p) = fdtr_rounded_tail(a, b, x, false) {
        return p;
    }
    // Unlike in xsf, fdtr(a, b, inf) is 1, not NaN from `w = inf / inf`
    if x == f64::INFINITY && !(a + b).is_nan() {
        return 1.0;
    }
    let (w, w1) = fdtr_w(a, b, x);
    let ax = a * x;
    if a < 2.0 * f64::MIN_POSITIVE && 0.0 < x && b < f64::INFINITY {
        // Unlike in xsf, the limit `B / (A + B)` of `I_w(A, B)` as `A -> 0` for `0 < w < 1`, as
        // `A = a / 2` (and `B`) can round
        b / (a + b)
    } else if let Some((p, _)) = fdtr_tiny_y(a, b, x) {
        p
    } else if let Some((p, _)) = fdtr_tiny_w(a, b, x, w) {
        p
    } else if !(ax.min(w) < 2.0 * f64::MIN_POSITIVE && w < f64::EPSILON) {
        fdtr_betainc(a, b, w, w1, Some(fdtr_lambda(a, x, w1)))
    } else if x > 0.0 {
        // Unlike in xsf, if `w` is subnormal, as it rounds, while `b` is inf, or `a x >= eps`, so
        // that `b > 1e291`: the chi-square CDF of `a x`
        fdtr_chi2(a, x).0
    } else {
        0.0
    }
}

// Unlike in xsf, skip the beta integral when a Chernoff bound shows the result rounds to 0 or 1.
#[inline]
fn fdtr_rounded_tail(a: f64, b: f64, x: f64, complement: bool) -> Option<f64> {
    // For x > 1, swap the degrees and take the reciprocal of x.
    let (a, b, x, one) = if x > 1.0 {
        (b, a, x.recip(), !complement)
    } else {
        (a, b, x, complement)
    };
    // For x < 1, I_w(a / 2, b / 2) <= (e x (1 + a / b))^(a / 2); 4 > e covers rounding.
    let base = 4.0 * x * (1.0 + a / b);
    // Below these rounding midpoints the tail rounds to 0, or its complement to 1.
    let cutoff = if one {
        -f64::from(f64::MANTISSA_DIGITS + 1)
    } else {
        f64::from(MIN_SUBNORMAL_EXP - 1)
    };
    (base < 1.0 && 0.5 * a * base.log2() < cutoff).then_some(if one { 1.0 } else { 0.0 })
}

/// `(fdtr, fdtrc)` if `a x` or `w` is subnormal (as they round), `w < eps` and `b` is finite, else
/// `None`
///
/// Unlike in xsf, the first term `w^A / (A B(A, B))` of DLMF 8.17.7, with `A = a / 2`, and with
/// [`ln_a_beta`], so that `fdtrc = O(A)` keeps its digits for a tiny `A`.
fn fdtr_tiny_w(a: f64, b: f64, x: f64, w: f64) -> Option<(f64, f64)> {
    let ax = a * x;
    let tiny = ax.min(w) < 2.0 * f64::MIN_POSITIVE && w < f64::EPSILON && ax < f64::EPSILON;
    if !(tiny && b < f64::INFINITY && x > 0.0) {
        return None;
    }
    let (ha, hb) = (0.5 * a, 0.5 * b);
    if a < 2.0 * f64::MIN_POSITIVE {
        // `A` is subnormal and rounds: `ln(A B(A, B)) = ln(1 + A / B) - A (psi(1 + B) - psi(1))` up
        // to `O(A^2)`, with the `A` terms as `a (...) / 2`
        let ln_w = x.ln() + a.ln() - (b + ax).ln();
        let ln_p = 0.5 * (a * (ln_w + EGAMMA + psi(1.0 + hb))) - (a / b).ln_1p();
        return Some((ln_p.exp(), -ln_p.exp_m1()));
    }
    let ln_ab = if b < 2.0 * f64::MIN_POSITIVE {
        // `A B(A, B) = 1 + A / B` up to a relative `O(B)`, without the rounding of `B`
        (a / b).ln_1p()
    } else {
        ln_a_beta(ha, hb)
    };
    // `ln(w^A / (x^A A B(A, B)))`, with `ln(a / (b + a x))`, which can underflow
    let ln_rest = ha * (a.ln() - (b + ax).ln()) - ln_ab;
    let ln_p = ha * x.ln() + ln_rest;
    // `x^A` apart, unless it underflows, while the rest can be large
    let x_ha = x.powf(ha);
    let p = if x_ha >= f64::MIN_POSITIVE {
        x_ha * ln_rest.exp()
    } else {
        ln_p.exp()
    };
    Some((p, -ln_p.exp_m1()))
}

/// `(w, 1 - w)` with `w = a x / (b + a x)`
///
/// Unlike in xsf (scipy/xsf#358), `1 - w` is computed without cancellation and passed to
/// `betainc_xy` as well.
pub(crate) fn fdtr_w(a: f64, b: f64, x: f64) -> (f64, f64) {
    let ax = a * x;
    if ax.is_infinite() && b.is_finite() {
        // Unlike in xsf, `w` is not inf / inf if `a x` overflows. Dividing by `x` first, since
        // `b / a` can overflow if `x` is inf.
        let r = b / x / a;
        (1.0 / (1.0 + r), r / (1.0 + r))
    } else {
        let s = b + ax;
        // Unlike in xsf, without the rounding of a subnormal `a x`, in the division order that
        // neither underflows nor overflows spuriously (at most one does)
        let w = if ax < f64::MIN_POSITIVE {
            let (u, v) = (a / s * x, x / s * a);
            if u.is_finite() && v.is_finite() {
                u.max(v)
            } else {
                u.min(v)
            }
        } else {
            ax / s
        };
        (w, b / s)
    }
}

/// `lambda = A (1 - w) - B w = A (1 - x) (1 - w)` of `I_w(A, B)` in `fdtr`, with `A = a / 2`,
/// `B = b / 2` and `w = a x / (b + a x)`, given `1 - w`
///
/// Unlike `lambda` from `w` and `1 - w`, this has only a small relative error, so that it does not
/// amplify the rounding of `w` (see `incbet_xy`).
fn fdtr_lambda(a: f64, x: f64, w1: f64) -> f64 {
    0.5 * a * w1 * (1.0 - x)
}

/// `I_x(p / 2, q / 2)`, given `y = 1 - x` and `lambda` if known (see `incbet_xy`)
///
/// Unlike in xsf, also if `q` is subnormal, where `q / 2` rounds (e.g. to 0), and
/// `I_x(P, Q) = O(Q)` for `y > 0`. Then `(P + Q) / Q I_x(P, Q)`, whose log has a derivative in `Q`
/// of about `|ln(y)| + ln(P + 1)`, is evaluated at `Q0 = MIN_POSITIVE` instead.
fn fdtr_betainc(p: f64, q: f64, x: f64, y: f64, lambda: Option<f64>) -> f64 {
    let q0 = 2.0 * f64::MIN_POSITIVE;
    if q < q0 && y > 0.0 {
        q / q0 * ((p + q0) / (p + q)) * betainc_xy(0.5 * p, 0.5 * q0, x, y)
    } else {
        betainc_xy_lambda(0.5 * p, 0.5 * q, x, y, lambda, false)
    }
}

/// `(chdtr(a, a x), chdtrc(a, a x))`, the limits as `b -> inf`
///
/// Unlike in xsf, also if `a x` is subnormal or underflows, as it rounds. Then
/// `P = (a x / 2)^A / Gamma(A + 1)` with `A = a / 2`, up to a relative `~a x` (DLMF 8.7.1).
fn fdtr_chi2(a: f64, x: f64) -> (f64, f64) {
    let ax = a * x;
    if ax >= 2.0 * f64::MIN_POSITIVE {
        return igam_half(a, 0.5 * ax);
    } else if x == 0.0 {
        return (0.0, 1.0);
    }
    let ha = 0.5 * a;
    // `ln((a / 2)^A / Gamma(A + 1))`, with `x^A` apart unless it underflows, as in `fdtr`, and
    // with `a` instead of `A` in the products, as `A` can round
    let ln_rest = a * (0.5 * (a.ln() - LN_2)) - lgam1p(ha);
    let ln_p = a * (0.5 * x.ln()) + ln_rest;
    let x_ha = x.powf(ha);
    let p = if x_ha >= f64::MIN_POSITIVE {
        x_ha * ln_rest.exp()
    } else {
        ln_p.exp()
    };
    (p, -ln_p.exp_m1())
}

/// `(P(d / 2, t), Q(d / 2, t))`
///
/// Unlike in xsf, also if `d` is subnormal, where `d / 2` can round. Then `Q = d / 2 E1(t)` for
/// `t > 0`, up to a relative `O(d)` (DLMF 8.4.4, 5.7.1).
fn igam_half(d: f64, t: f64) -> (f64, f64) {
    if d < 2.0 * f64::MIN_POSITIVE && t > 0.0 {
        let q = d * (0.5 * exp1(t));
        (1.0 - q, q)
    } else {
        (igam(0.5 * d, t), igamc(0.5 * d, t))
    }
}

/// `(fdtr, fdtrc)` if `y = 1 - w` is subnormal or zero, else `None`
///
/// Unlike in xsf, where `fdtr` can be NaN or lose all digits then. With `A = a/2` and `B = b/2`:
///
/// - If `A <= 1 / sqrt(eps)`, `I_y(B, A) = (y / y0)^B I_y0(B, A)` with `y0 = MIN_POSITIVE`, up to
///   a relative `(2 A + 1) y0` (DLMF 8.17.8).
/// - Otherwise `I_y(B, A) = P(B, t)` with `t = (A + (B - 1)/2) y`, up to a relative
///   `B |B^2 - 1| / (24 A^2)`, which is below eps for subnormal `y` unless `P` underflows.
fn fdtr_tiny_y(a: f64, b: f64, x: f64) -> Option<(f64, f64)> {
    // y = b / (a x), in the division order that does not underflow spuriously (e.g. `b / a`
    // does for fdtr(4, 1e-323, 5e-324), where `1 - w = 1/3`)
    let y = b / a / x;
    // Unlike in xsf, try the second division order only if the first leaves subnormal `y` possible.
    if y >= f64::MIN_POSITIVE {
        return None;
    }
    let y = y.max(b / x / a);
    if !(0.0..f64::MIN_POSITIVE).contains(&y) {
        return None;
    }
    let (ha, hb) = (0.5 * a, 0.5 * b);
    if ha <= 1.0 / SQRT_EPSILON {
        let y0 = f64::MIN_POSITIVE;
        let (p0, q0) = (fdtr_betainc(a, b, 1.0, y0, None), betainc_xy(hb, ha, y0, 1.0));
        // B ln(y / y0), where `max(a, x) y0` is exact if `b` is normal
        let ln_r = b * (0.5 * (b.ln() - a.min(x).ln() - (a.max(x) * y0).ln()));
        // fdtr = p0 + q0 (1 - (y / y0)^B) has no cancellation
        return Some((p0 - q0 * ln_r.exp_m1(), q0 * ln_r.exp()));
    }
    // t = s b / x, with y = b / (a x)
    let s = 0.5 + (0.25 * b - 0.5) / a;
    let t = s * (b / x);
    if t >= f64::MIN_POSITIVE {
        let (p, q) = igam_half(b, t);
        return Some((q, p));
    }
    // P(B, t) = t^B / Γ(1 + B) for tiny t
    let ln_p = b * (0.5 * (s.ln() + b.ln() - x.ln())) - lgam1p(hb);
    Some((-ln_p.exp_m1(), ln_p.exp()))
}

/// Inverse of F distribution
///
/// Finds the F density argument x such that the integral
/// from -infinity to x of the F density is equal to the
/// given probability p.
///
/// This is accomplished using the inverse beta integral
/// function and the relations
///
/// ```text
///      z = incbi( df2/2, df1/2, 1-p )
///      x = df2 (1-z) / (df1 z).
/// ```
///
/// Note: the following relations hold for the inverse of
/// the uncomplemented F distribution:
///
/// ```text
///      z = incbi( df1/2, df2/2, p )
///      x = df2 z / (df1 (1-z)).
/// ```
///
/// ACCURACY:
///
/// Tested at random points (a,b,p).
///
/// ```text
///              a,b                     Relative error:
/// arithmetic  domain     # trials      peak         rms
///  For p between .001 and 1:
///    IEEE     1,100        20000      2.9e-14     3.3e-15
///    IEEE     1,10000      20000      9.1e-12     2.3e-13
///  For p between 10^-6 and 10^-3:
///    IEEE     1,100        20000      2.6e-11     2.6e-13
///    IEEE     1,10000      20000      2.8e-12     8.4e-14
/// ```
///
/// See also fdtrc.c.
///
/// ERROR MESSAGES:
///
/// ```text
///   message         condition      value returned
/// fdtri domain   p < 0 or p > 1        NaN
///                a<=0, b<=0
/// ```
pub(crate) fn fdtri(a: f64, b: f64, mut y: f64) -> f64 {
    // Unlike in xsf, y = 0 is in the domain (x = 0) instead of NaN
    if (a <= 0.0) || (b <= 0.0) || (y < 0.0) || (y > 1.0) {
        return f64::NAN;
    }
    // Unlike in xsf, the original `y` is used below instead of the rounded `1 - (1 - y)`.
    let p = y;
    y = 1.0 - y;
    /* Compute probability for x = 0.5.  */
    /* If that is greater than y, then the solution w < .5.
     * Otherwise, solve at 1-y to remove cancellation in (b - b*w).  */
    // Unlike in xsf, that probability is only computed where it can change the branch.
    //
    // Unlike in xsf, the solution at the rounded `1 - p` is only used if that rounding loses
    // less than the ~eps of the other branch.
    //
    // Tried if p is at least the mean `b / (a + b)` of w, or 1/2 (where `1 - p` is exact), and
    // not at `y = 1 - MACHEP`.
    if y < 0.001
        || (y < 1.0 - MACHEP && p >= (b / (a + b)).min(0.5) && incbet(0.5 * b, 0.5 * a, 0.5) > y)
    {
        let (mut w, mut wc) = incbi(0.5 * b, 0.5 * a, y);
        // Kept if the error of `1 - p` relative to p is at most eps, or if w is NaN.
        if w.is_nan() || (1.0 - y - p).abs() <= f64::EPSILON * p {
            // Unlike in xsf, use the inverse beta complement to avoid cancellation.
            if w > 0.5 {
                wc = betainccinv_refine(0.5 * a, 0.5 * b, y, wc, 0.0);
                w = 1.0 - wc;
            }
            return fdtri_x(a, b, p, wc, w);
        }
    }
    // Unlike in xsf, refine small reflected roots and expand about the median.
    let (mut w, mut wc) = incbi_dist(0.5 * a, 0.5 * b, p, y);
    // Unlike in xsf, `1 - w` is refined for `w > 1/2`, as it has lost the digits of `x` to
    // the rounding of `w` near 1 (e.g. for huge `a`)
    if w > 0.5 {
        wc = betainccinv_refine(0.5 * b, 0.5 * a, p, wc, 0.0);
        w = 1.0 - wc;
    }
    fdtri_x(a, b, p, w, wc)
}

/// `x = b w / (a (1 - w))` of `fdtri(a, b, p)`, given `w = a x / (b + a x)` and `1 - w`
///
/// Unlike in xsf, if `w` is subnormal, where it has lost digits, and `a x < eps`, `x` is the root
/// of the first term `w^A / (A B(A, B))` of `I_w(A, B) = p` (DLMF 8.17.7), which is within a
/// relative `O(a x)` of `I_w(A, B)`, with `A = a / 2` and `B = b / 2`.
fn fdtri_x(a: f64, b: f64, p: f64, w: f64, wc: f64) -> f64 {
    if w < f64::MIN_POSITIVE {
        let x = ((p.ln() + ln_a_beta(0.5 * a, 0.5 * b)) / (0.5 * a) + (b / a).ln()).exp();
        // a Newton step in `ln(x)`, as the argument of `exp` errs by up to `~|ln(x)| eps`
        let x = x * ((p / fdtr(a, b, x)).ln() / (0.5 * a)).exp();
        if a * x < f64::EPSILON {
            return x;
        }
    }
    b * w / (a * wc)
}
