//! Inverses of distribution functions with respect to a parameter, which `scipy.special` computes
//! with cdflib or Boost, and noncentral distribution functions from cdflib's series. Roots that
//! need iteration are bracketed and solved to machine precision with the Chandrupatla solver of
//! [`gdtrib`](crate::gdtrib), whereas cdflib's `dinvr` stops at a relative tolerance of `1e-10`
//! (`1e-8` for the noncentral t). If the probability can't be reached, 0 or inf is returned,
//! whichever limit is closest, instead of cdflib's search bound. If it is 0 or 1, the limit where
//! the CDF is smallest or largest is returned.

use core::cell::{Cell, OnceCell};
use core::f64::consts::{FRAC_1_SQRT_2, LN_2, PI, SQRT_2};
use core::mem;

use crate::consts::{
    DENORM_MIN, EPSILON_SQ, FRAC_1_SQRT_PI, I32_MAX, LN_EPSILON, SQRT_EPSILON, SQRT_FRAC_2_PI,
    SQRT_PI,
};
use crate::ext::quadpack::quad_unimodal;
use crate::ext::{exp_rounded, ln_abs_gamma_ratio_dd, ln_dd, ln_dd_series, split_exp};
use crate::utils::{exp_remainder_coeffs, pow2};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, dd, frexp_f64, ldexp_f64, two_sum};
use crate::xsf::cephes::polevl::polevl;
use crate::xsf::cephes::{
    INCBET_DEVIANCE_CUTOFF, INCBET_LN_POW_MIN_GAIN, INCBET_PSERIES_COMPL_MAX, LGAM_STIRLING_MIN,
    betainc_xy, fdtr, fdtr_w, igam, igam_exp_scaled, igam_fac, igamc, incbd, incbet_bfrac,
    incbet_cf_factor, incbet_deviance, incbet_lambda, incbet_ln, incbet_ln_pow_asymp,
    incbet_lnpow_d, incbet_maxiter, incbet_pseries_compl_with_sum, incbet_pseries_sum,
    incbet_use_pseries, lbeta, lgam_stirling_corr, lgam_stirling_corr_fit, lgam1p_taylor_dd,
    ln_a_beta, ln_gamma_term_with_norm, ln_igam_fac_norm, mul_exp_sq,
};
use crate::xsf::{
    bracket_root_for_cdf_inversion, erfcx, find_positive_root, find_positive_root_from,
    find_root_chandrupatla,
};

/// Inverse of [`stdtr`](crate::stdtr) with respect to `nu`
///
/// Corresponds to [`scipy.special.stdtridf`][stdtridf].
///
/// [stdtridf]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.stdtridf.html
///
/// # Definition
///
/// The $\nu > 0$ with
///
/// $$
/// F_\nu(t) = \frac{1}{\sqrt{\nu} \B\left(\frac{\nu}{2}, \frac{1}{2}\right)}
/// \int_{-\infty}^t \left(1 + \frac{s^2}{\nu}\right)^{-(\nu+1)/2} \dd s = p,
/// $$
///
/// where $0 \le p \le 1$, $t$ is finite and nonzero, and $\B$ is the beta function.
///
/// - Returns `NaN` if $t = 0$, $t$ is infinite, or $p \notin [0, 1]$.
///
/// # See also
/// - [`stdtr`](crate::stdtr): cumulative distribution function of Student's t distribution
/// - [`stdtri`](crate::stdtri): inverse of [`stdtr`](crate::stdtr) with respect to `x`
/// - [`nctdtridf`]: inverse of [`nctdtr`] with respect to `df`
#[must_use]
pub fn stdtridf(p: f64, t: f64) -> f64 {
    // stdtr(df, t) is 1/2 if t = 0, and 1 or 0 if t = +-inf, independent of df
    if !((0.0..=1.0).contains(&p) && t != 0.0 && t.is_finite()) {
        return f64::NAN;
    }
    // Unlike in cdflib, use a log residual with a Gaussian tail expansion for subnormal p.
    // A subnormal lower tail requires t < -1, where w = df / (df + t^2) is below the beta mean.
    if p.is_subnormal() && t < -1.0 {
        let ln_p = ln_dd(p);
        let t2 = Dd::new(t) * t;
        // [-40, -37) brackets subnormal p: ndtr(-40) < DENORM_MIN, ndtr(-37) > MIN_POSITIVE.
        if (-40.0..-37.0).contains(&t) {
            let u = Dd::ONE / t2;
            // The Mills recurrence uses 2k - 1, and 16 terms give a remainder below 2^-106.
            let mills = |df: f64| {
                (1..=16).rev().fold(Dd::ONE, |s, k| {
                    1.0 - f64::from(2 * k - 1) * u * s / (Dd::ONE + f64::from(2 * k) / df)
                })
            };
            let target = ln_p + 0.5 * t2 + Dd::LN_SQRT_TAU;
            if target <= ln_dd(-mills(f64::INFINITY) / t) {
                return f64::INFINITY;
            }
            // Every root has df > 3 t^2 since stdtr(4800, -40) > MIN_POSITIVE.
            let residual = |df: f64| {
                let df = df.max(3.0 * t2.hi);
                // Use z = t^2/(2 df + t^2) <= 1/7 and log1p(t^2/df) = 2 atanh(z); nine terms
                // truncate the series below 5e-16.
                let z = t2 / (t2 + 2.0 * df);
                let z2 = z.hi * z.hi;
                let s = (1..=9)
                    .rev()
                    .fold(0.0, |s, k| 1.0 / f64::from(2 * k + 1) + z2 * s);
                // t^2/2 - (df - 1) atanh(z), with the linear term in z combined first.
                let power = z * (0.5 * t2 + 1.0 - (df - 1.0) * z2 * s);
                // Leading terms of ln(Gamma((df + 1)/2) / (Gamma(df/2) sqrt(df/2))).
                let gamma = (-0.25 + 1.0 / (24.0 * df * df)) / df;
                (power + gamma + ln_dd(-mills(df) / t) - target).hi
            };
            return find_df_root(residual, false);
        }
        let ln_2p = ln_p + Dd::LN_2;
        let residual = |df: f64| {
            let a = 0.5 * df;
            let w = df / (t2 + df);
            let (ln_w, factor) = if w.hi.is_normal() {
                let y = t2.hi / (df + t2.hi);
                let (cf, _) = incbet_cf_factor(a, 0.5, w.hi, y);
                (ln_dd(w), cf * y.sqrt())
            } else {
                // For subnormal w or overflowing t^2, only the leading beta term is needed.
                (ln_dd(df) - 2.0 * ln_dd(-t), 1.0)
            };
            (a * ln_w - ln_2p + factor.ln() - ln_a_beta(a, 0.5)).hi
        };
        return find_df_root(residual, false);
    }
    // stdtr(df, -t) = 1 - stdtr(df, t) is used for the upper tail
    let func = cdf_minus_p(p, |df| crate::stdtr(df, t), |df| crate::stdtr(df, -t));
    // stdtr(df, t) increases from 1/2 at df = 0 to ndtr(t) at df = inf if t > 0
    if let Some(limit) = limit_if_p_is_0_or_1(p, t > 0.0) {
        return limit;
    }
    let q = if t < 0.0 { p } else { 1.0 - p };
    let abs_t = t.abs();
    if q < 0.5 && abs_t <= 10.0 {
        let z = -crate::ndtri(q);
        let delta = abs_t - z;
        // Near the normal limit, rounding in the CDF can dominate the df correction.
        if delta >= f64::EPSILON.sqrt().sqrt() {
            // Invert the first two Cornish-Fisher terms for the reciprocal df.
            let z2 = z * z;
            let d = delta / z;
            let g1 = (z2 + 1.0) / 4.0;
            let g2 = ((5.0 * z2 + 16.0) * z2 + 3.0) / 96.0;
            let u = (2.0 * d) / (g1 + (g1 * g1 + 4.0 * g2 * d).sqrt());
            if (0.001..=0.5).contains(&u) {
                let (lo, hi) = ((1.25 * u).recip(), (0.75 * u).recip());
                // ~ df ln(tail / q) / 2, without the leading 1/df curvature near the root
                let residual = |df| {
                    let tail = crate::stdtr(df, -abs_t);
                    df * ((tail - q) / (tail + q))
                };
                let (flo, fhi) = (residual(lo), residual(hi));
                if flo > 0.0 && fhi < 0.0 {
                    // Stop with a bracket just over one relative ulp wide.
                    let rtol = f64::EPSILON / 3.0;
                    let (x, status) =
                        find_root_chandrupatla(residual, lo, hi, flo, fhi, rtol, 0.0, 100);
                    if status == 0 {
                        return x;
                    }
                }
            }
        }
    }
    find_df_root(func, t > 0.0)
}

/// Inverse of [`fdtr`](crate::fdtr) with respect to `dfd`
///
/// Corresponds to [`scipy.special.fdtridfd`][fdtridfd].
///
/// [fdtridfd]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.fdtridfd.html
///
/// # Definition
///
/// The $d_2 > 0$ with
///
/// $$
/// \I_{d_1 f / (d_1 f + d_2)}\left(\frac{d_1}{2}, \frac{d_2}{2}\right) = p,
/// $$
///
/// where $d_1 > 0$ is `dfn`, $0 < f < \infty$, $0 \le p \le 1$, and $\I$ is the regularized
/// incomplete beta function [^DLMF].
///
/// - For $f < 1$, [`fdtr`](crate::fdtr) can peak in `dfd`, so that there can be two roots, of which
///   one is returned.
/// - Returns `NaN` if $d_1 \le 0$, $f \le 0$, $f$ is infinite, or $p \notin [0, 1]$.
///
/// # See also
/// - [`fdtr`](crate::fdtr): cumulative distribution function of the F distribution
/// - [`fdtri`](crate::fdtri): inverse of [`fdtr`](crate::fdtr) with respect to `x`
/// - [`ncfdtridfd`]: inverse of [`ncfdtr`] with respect to `dfd`
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E2>.
#[must_use]
pub fn fdtridfd(dfn: f64, p: f64, f: f64) -> f64 {
    // fdtr(dfn, dfd, f) is 0 or 1 if f = 0 or inf, independent of dfd
    if !(dfn > 0.0 && (0.0..=1.0).contains(&p) && is_pos_finite(f)) {
        return f64::NAN;
    }
    let func = cdf_minus_p(p, |dfd| crate::fdtr(dfn, dfd, f), |dfd| crate::fdtrc(dfn, dfd, f));
    // fdtr(dfn, dfd, f) goes from 0 at dfd = 0 to chdtr(dfn, dfn f) at dfd = inf
    limit_if_p_is_0_or_1(p, true).unwrap_or_else(|| find_df_root(func, true))
}

/// Inverse of [`bdtr`](crate::bdtr) with respect to `k`
///
/// Corresponds to [`scipy.special.bdtrik`][bdtrik].
///
/// [bdtrik]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.bdtrik.html
///
/// # Definition
///
/// The real $k$ with
///
/// $$
/// \I_{1-p}(n - k, k + 1) = y,
/// $$
///
/// where $0 \le k \le n$, $0 \le p \le 1$, $0 \le y \le 1$, and $\I$ is the regularized incomplete
/// beta function, which is continuous in $k$ [^DLMF].
///
/// - Returns 0 if $y$ lies below $(1 - p)^n$, the value at $k = 0$.
///
/// # See also
/// - [`bdtr`](crate::bdtr): cumulative distribution function of the binomial distribution
/// - [`bdtri`](crate::bdtri): inverse of [`bdtr`](crate::bdtr) with respect to `p`
/// - [`bdtrin`]: inverse of [`bdtr`](crate::bdtr) with respect to `n`
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E2>.
#[must_use]
pub fn bdtrik(y: f64, n: f64, p: f64) -> f64 {
    if !((0.0..=1.0).contains(&y) && (0.0..f64::INFINITY).contains(&n) && (0.0..=1.0).contains(&p))
    {
        f64::NAN
    } else if y > 0.0 && (y == 1.0 || p == 1.0) {
        // the CDF is 0 below k = n if p = 1
        n
    } else {
        // The CDF `betaincc(k + 1, n - k, p)` increases from (1 - p)^n at k = 0 to 1 at k = n,
        // beyond which it stays 1.
        // Also require n - k to round to n throughout the skipped interval.
        let lower = if n - DISCRETE_K_MIN == n {
            DISCRETE_K_MIN
        } else {
            f64::MIN_POSITIVE
        };
        invert_betainc(y, true, lower, n, 1.0 - p, p, |k| ((n - k).max(0.0), k + 1.0))
    }
}

/// Inverse of [`bdtr`](crate::bdtr) with respect to `n`
///
/// Corresponds to [`scipy.special.bdtrin`][bdtrin].
///
/// [bdtrin]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.bdtrin.html
///
/// # Definition
///
/// The real $n \ge k$ with
///
/// $$
/// \I_{1-p}(n - k, k + 1) = y,
/// $$
///
/// where $k \ge 0$, $0 < p < 1$, $0 \le y \le 1$, and $\I$ is the regularized incomplete beta
/// function, which is continuous in $n$ [^DLMF].
///
/// - Returns `NaN` if $p$ is 0 or 1, unless $y$ is 0 or 1.
///
/// # See also
/// - [`bdtr`](crate::bdtr): cumulative distribution function of the binomial distribution
/// - [`bdtri`](crate::bdtri): inverse of [`bdtr`](crate::bdtr) with respect to `p`
/// - [`bdtrik`]: inverse of [`bdtr`](crate::bdtr) with respect to `k`
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E2>.
#[must_use]
pub fn bdtrin(k: f64, y: f64, p: f64) -> f64 {
    // As in SciPy, NaN if p is 0 or 1, where the CDF is 1 or 0 for all n > k, unless y is 0 or 1,
    // which give the limits n = inf and n = k.
    let p_is_valid = p > 0.0 && p < 1.0 || (p == 0.0 || p == 1.0) && (y == 0.0 || y == 1.0);
    if !((0.0..f64::INFINITY).contains(&k) && (0.0..=1.0).contains(&y) && p_is_valid) {
        return f64::NAN;
    }
    // The CDF `betaincc(k + 1, n - k, p)` decreases from 1 at n = k to 0 at n = inf. It is solved
    // for `n - k`, which keeps its precision if `n` is close to `k`.
    k + invert_betainc(y, false, f64::MIN_POSITIVE, f64::MAX, 1.0 - p, p, |nk| (nk, k + 1.0))
}

/// Inverse of [`betainc`](crate::betainc) with respect to `a`
///
/// Corresponds to [`scipy.special.btdtria`][btdtria].
///
/// Unlike in SciPy, NaN is returned for `x > 1` even if `p` is 0 or 1, instead of the limit.
///
/// [btdtria]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.btdtria.html
///
/// # Definition
///
/// The $a > 0$ with
///
/// $$
/// \I_x(a, b) = \frac{1}{\B(a, b)} \int_0^x t^{a-1} (1 - t)^{b-1} \dd t = p,
/// $$
///
/// where $b > 0$, $0 < x \le 1$, $0 \le p \le 1$, and $\B$ is the beta function [^DLMF].
///
/// # See also
/// - [`betainc`](crate::betainc): regularized incomplete beta function $\I_x(a, b)$
/// - [`betaincinv`](crate::betaincinv): inverse of [`betainc`](crate::betainc) with respect to `x`
/// - [`btdtrib`]: inverse of [`betainc`](crate::betainc) with respect to `b`
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E1> and
///   <https://dlmf.nist.gov/8.17.E2>.
#[must_use]
pub fn btdtria(p: f64, b: f64, x: f64) -> f64 {
    if !btdtr_is_valid(p, b, x) {
        return f64::NAN;
    }
    // the CDF decreases from 1 at a = 0 to 0 at a = inf
    invert_betainc(p, false, f64::MIN_POSITIVE, f64::MAX, x, 1.0 - x, |a| (a, b))
}

/// Inverse of [`betainc`](crate::betainc) with respect to `b`
///
/// Corresponds to [`scipy.special.btdtrib`][btdtrib].
///
/// Unlike in SciPy, NaN is returned for `x > 1` even if `p` is 0 or 1, instead of the limit.
///
/// [btdtrib]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.btdtrib.html
///
/// # Definition
///
/// The $b > 0$ with
///
/// $$
/// \I_x(a, b) = \frac{1}{\B(a, b)} \int_0^x t^{a-1} (1 - t)^{b-1} \dd t = p,
/// $$
///
/// where $a > 0$, $0 < x \le 1$, $0 \le p \le 1$, and $\B$ is the beta function [^DLMF].
///
/// # See also
/// - [`betainc`](crate::betainc): regularized incomplete beta function $\I_x(a, b)$
/// - [`betaincinv`](crate::betaincinv): inverse of [`betainc`](crate::betainc) with respect to `x`
/// - [`btdtria`]: inverse of [`betainc`](crate::betainc) with respect to `a`
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E1> and
///   <https://dlmf.nist.gov/8.17.E2>.
#[must_use]
pub fn btdtrib(a: f64, p: f64, x: f64) -> f64 {
    if !btdtr_is_valid(p, a, x) {
        return f64::NAN;
    }
    // At tiny p, seed the power-of-8 search from the interpolation of I_x(a, b) between 0 at b = 0
    // and x^a at b = 1 (DLMF 8.17.1 and 8.17.2). Roots above 1 still start at 1.
    if p > 0.0 && p < f64::EPSILON {
        // Leave the first left step above MIN_POSITIVE.
        let k = ((p.log2() - a * x.log2()) / 3.0) as i32;
        let k = k.clamp((f64::MIN_EXP - 1) / 3 + 1, 0);
        let residual = |b| betainc_xy(a, b, x, 1.0 - x) - p;
        return find_positive_root_from(residual, k, f64::MIN_POSITIVE, f64::MAX, true);
    }
    invert_betainc(p, true, f64::MIN_POSITIVE, f64::MAX, x, 1.0 - x, |b| (a, b))
}

/// Whether `p`, the other shape and `x` are valid arguments of [`btdtria`] and [`btdtrib`]. As in
/// SciPy, the limits are also returned for `p` = 0 or 1 if the other shape is inf or `x = 1`, where
/// the CDF doesn't depend on the shape that is solved for.
fn btdtr_is_valid(p: f64, shape: f64, x: f64) -> bool {
    let is_limit = p == 0.0 || p == 1.0;
    (0.0..=1.0).contains(&p)
        && shape > 0.0
        && x > 0.0
        && x <= 1.0
        && (is_limit || shape.is_finite() && x < 1.0)
}

/// Inverse of [`chdtr`](crate::chdtr) with respect to `v`
///
/// Corresponds to [`scipy.special.chdtriv`][chdtriv].
///
/// [chdtriv]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.chdtriv.html
///
/// # Definition
///
/// The $v > 0$ with
///
/// $$
/// P\left(\frac{v}{2}, \frac{x}{2}\right) = p,
/// $$
///
/// where $x > 0$, $0 \le p \le 1$, and $P$ is the regularized lower incomplete gamma function
/// [^DLMF].
///
/// - Returns `NaN` if $x \le 0$ or $p \notin [0, 1]$.
///
/// # See also
/// - [`chdtr`](crate::chdtr): cumulative distribution function of the chi-square distribution
/// - [`chdtri`](crate::chdtri): inverse of [`chdtrc`](crate::chdtrc) with respect to `x`
/// - [`gdtrib`](crate::gdtrib): inverse of [`gdtr`](crate::gdtr) with respect to `b`
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.2.E4>.
#[must_use]
pub fn chdtriv(p: f64, x: f64) -> f64 {
    if !(x > 0.0) {
        return f64::NAN;
    }
    // chdtr(v, x) = gdtr(1/2, v/2, x) decreases from 1 at v = 0 to 0 at v = inf, also if x = inf
    limit_if_p_is_0_or_1(p, false).unwrap_or_else(|| {
        // as in SciPy, NaN if x/2 underflows to 0, where the CDF would be 0 for all v
        if 0.5 * x == 0.0 {
            return f64::NAN;
        }
        2.0 * crate::gdtrib(0.5, p, x)
    })
}

/// Inverse of [`nbdtr`](crate::nbdtr) with respect to `k`
///
/// Corresponds to [`scipy.special.nbdtrik`][nbdtrik].
///
/// [nbdtrik]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.nbdtrik.html
///
/// # Definition
///
/// The real $k \ge 0$ with
///
/// $$
/// \I_p(n, k + 1) = y,
/// $$
///
/// where $n > 0$, $0 \le p \le 1$, $0 \le y \le 1$, and $\I$ is the regularized incomplete beta
/// function, which is continuous in $k$ [^DLMF].
///
/// - Returns 0 if $y$ lies below $p^n$, the value at $k = 0$.
///
/// # See also
/// - [`nbdtr`](crate::nbdtr): cumulative distribution function of the negative binomial
///   distribution
/// - [`nbdtri`](crate::nbdtri): inverse of [`nbdtr`](crate::nbdtr) with respect to `p`
/// - [`nbdtrin`]: inverse of [`nbdtr`](crate::nbdtr) with respect to `n`
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E2>.
#[must_use]
pub fn nbdtrik(y: f64, n: f64, p: f64) -> f64 {
    if !((0.0..=1.0).contains(&y) && is_pos_finite(n) && (0.0..=1.0).contains(&p)) {
        return f64::NAN;
    }
    // the CDF increases from p^n at k = 0 to 1 at k = inf
    invert_betainc(y, true, DISCRETE_K_MIN, f64::MAX, p, 1.0 - p, |k| (n, k + 1.0))
}

/// Inverse of [`nbdtr`](crate::nbdtr) with respect to `n`
///
/// Corresponds to [`scipy.special.nbdtrin`][nbdtrin].
///
/// [nbdtrin]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.nbdtrin.html
///
/// # Definition
///
/// The real $n > 0$ with
///
/// $$
/// \I_p(n, k + 1) = y,
/// $$
///
/// where $k \ge 0$, $0 < p < 1$, $0 \le y \le 1$, and $\I$ is the regularized incomplete beta
/// function, which is continuous in $n$ [^DLMF].
///
/// - Returns $\infty$ at $y = 0$, 0 at $y = 1$, and `NaN` if $p$ is 0 or 1.
///
/// # See also
/// - [`nbdtr`](crate::nbdtr): cumulative distribution function of the negative binomial
///   distribution
/// - [`nbdtri`](crate::nbdtri): inverse of [`nbdtr`](crate::nbdtr) with respect to `p`
/// - [`nbdtrik`]: inverse of [`nbdtr`](crate::nbdtr) with respect to `k`
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E2>.
#[must_use]
pub fn nbdtrin(k: f64, y: f64, p: f64) -> f64 {
    // NaN if p is 0 or 1, where the CDF is 0 or 1 for all n > 0
    if !((0.0..f64::INFINITY).contains(&k) && (0.0..=1.0).contains(&y) && p > 0.0 && p < 1.0) {
        return f64::NAN;
    }
    // Unlike in SciPy, the root is found for n, instead of for n + k, which loses n if k >> n.
    // The CDF decreases from 1 at n = 0 to 0 at n = inf.
    invert_betainc(y, false, f64::MIN_POSITIVE, f64::MAX, p, 1.0 - p, |n| (n, k + 1.0))
}

/// Inverse of [`pdtr`](crate::pdtr) with respect to `k`
///
/// Corresponds to [`scipy.special.pdtrik`][pdtrik].
///
/// [pdtrik]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.pdtrik.html
///
/// # Definition
///
/// The real $k \ge 0$ with
///
/// $$
/// Q(k + 1, m) = p,
/// $$
///
/// where $m \ge 0$, $0 \le p < 1$, and $Q$ is the regularized upper incomplete gamma function,
/// which is continuous in $k$ [^DLMF].
///
/// - Returns 0 if $p$ lies below $e^{-m}$, the value at $k = 0$.
/// - Returns `NaN` if $p = 1$.
///
/// # See also
/// - [`pdtr`](crate::pdtr): cumulative distribution function of the Poisson distribution
/// - [`pdtri`](crate::pdtri): inverse of [`pdtr`](crate::pdtr) with respect to `m`
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.2.E4>.
#[must_use]
pub fn pdtrik(p: f64, m: f64) -> f64 {
    // as in SciPy, 0 if p = 0, also if m = inf
    if !((0.0..1.0).contains(&p) && m >= 0.0 && (m.is_finite() || p == 0.0)) {
        return f64::NAN;
    }
    // the CDF increases from exp(-m) at k = 0 to 1 at k = inf
    invert_cdf(p, true, DISCRETE_K_MIN, f64::MAX, |k| igamc(k + 1.0, m), |k| igam(k + 1.0, m))
}

// 8^-18 is the largest search-grid point where k + 1 rounds to 1.
const DISCRETE_K_MIN: f64 = f64::EPSILON / 4.0;

/// `cdf(x) - p`, which is computed as `(1 - p) - sf(x)` with the survival function `sf` if
/// `p > 1/2`, where `1 - p` is exact, so that the root keeps the precision of the smaller tail.
fn cdf_minus_p(p: f64, cdf: impl Fn(f64) -> f64, sf: impl Fn(f64) -> f64) -> impl Fn(f64) -> f64 {
    let q = 1.0 - p;
    move |x| if p <= q { cdf(x) - p } else { q - sf(x) }
}

/// 0 or inf, wherever a CDF that is `increasing` in its parameter is smallest if `p = 0`, or
/// largest if `p = 1`.
fn limit_if_p_is_0_or_1(p: f64, increasing: bool) -> Option<f64> {
    (p == 0.0 || p == 1.0).then_some(if (p == 0.0) == increasing {
        0.0
    } else {
        f64::INFINITY
    })
}

/// The root in `[lower, upper]` of `cdf(x) = p`, with the survival function `sf`, for a CDF
/// that is `increasing` in `x`, or the limit if `p` is 0 or 1
fn invert_cdf(
    p: f64,
    increasing: bool,
    lower: f64,
    upper: f64,
    cdf: impl Fn(f64) -> f64,
    sf: impl Fn(f64) -> f64,
) -> f64 {
    limit_if_p_is_0_or_1(p, increasing)
        .unwrap_or_else(|| find_positive_root(cdf_minus_p(p, cdf, sf), lower, upper, increasing))
}

/// [`invert_cdf`] of `betainc(a, b, x)`, with `(a, b) = ab(v)`, given `y = 1 - x`, so that the CDF
/// can also be a complement `betaincc(b, a, y)`, by swapping `x` and `y`
fn invert_betainc(
    p: f64,
    increasing: bool,
    lower: f64,
    upper: f64,
    x: f64,
    y: f64,
    ab: impl Fn(f64) -> (f64, f64),
) -> f64 {
    let cdf = |v| {
        let (a, b) = ab(v);
        betainc_xy(a, b, x, y)
    };
    let sf = |v| {
        let (a, b) = ab(v);
        betainc_xy(b, a, y, x)
    };
    invert_cdf(p, increasing, lower, upper, cdf, sf)
}

/// The degrees of freedom are searched for in `[8^-DF_K, 8^DF_K]`, like in cdflib from `1e-100`,
/// instead of in all of `f64`, which saves ~460 evaluations of the CDF if `p` can't be reached.
const DF_K: i32 = 110;

/// [`find_positive_root`], also searching the other way from the start (1) if `func` doesn't
/// change sign in the given direction, and then around the extremum of `func` with
/// [`find_extremum_root`].
///
/// The CDFs need not be monotonic in the degrees of freedom: e.g. `fdtr(dfn, dfd, f)` can peak in
/// `dfd` if `f < 1`, so that if `p` lies above its limit at `dfd = inf`, there can be two roots.
fn find_df_root(func: impl Fn(f64) -> f64, increasing: bool) -> f64 {
    let (lower, upper) = (8f64.powi(-DF_K), 8f64.powi(DF_K));
    let x = find_positive_root(&func, lower, upper, increasing);
    if x == 0.0 || x == f64::INFINITY {
        let x_other = find_positive_root(&func, lower, upper, !increasing);
        if x_other > 0.0 && x_other < f64::INFINITY {
            return x_other;
        }
        return scan_same_sign(&func)
            .and_then(|points| find_extremum_root(&func, &points, increasing))
            .unwrap_or(x);
    }
    x
}

/// The number of search points below 1 over which [`scan_same_sign`] needs `func` to stay constant
/// to assume that it reached its limit, since the CDFs can also round to a constant before a peak
/// at small `df`, e.g. the noncentral t CDF with `t > 0` between `df = 1` and its peak at
/// `df ~ 1 / nc^2`, which `8^14 > 1e12` spans for `|nc| <= 1e6`.
const PLATEAU_K: i32 = 14;

/// `(k, func(8^k))` at the search points `8^k` of [`find_df_root`] from 1 outwards, until `func`
/// reaches its limits, i.e. stops changing, if `func` has the same sign at all of them.
fn scan_same_sign(func: impl Fn(f64) -> f64) -> Option<Vec<(i32, f64)>> {
    let y0 = func(1.0);
    if y0 == 0.0 {
        return None;
    }
    let mut points = vec![(0, y0)];
    for step in [-1, 1] {
        let mut y_prev = y0;
        let mut plateau = 0;
        let mut k = step;
        while (-DF_K..=DF_K).contains(&k) {
            let yk = func(8f64.powi(k));
            // A zero or sign change anywhere rules out the same-sign search.
            if yk == 0.0 || yk.signum() != y0.signum() {
                return None;
            }
            points.push((k, yk));
            plateau = if yk == y_prev { plateau + 1 } else { 0 };
            if plateau == if step < 0 { PLATEAU_K } else { 1 } {
                break;
            }
            y_prev = yk;
            k += step;
        }
    }
    points.sort_by_key(|&(k, _)| k);
    Some(points)
}

/// Root of `func` next to its extremum, if it has the same sign at all `points` of
/// [`scan_same_sign`], but the opposite sign at an extremum between them. Of the two roots, the
/// one where `func` is `increasing` is returned.
fn find_extremum_root(
    func: impl Fn(f64) -> f64,
    points: &[(i32, f64)],
    increasing: bool,
) -> Option<f64> {
    // `sign * func`, which is positive at the points, and negative at the root's extremum
    let sign = points[0].1.signum();
    let g = |x: f64| sign * func(x);
    let gs: Vec<f64> = points.iter().map(|&(_, y)| sign * y).collect();
    // the smallest local minimum, which is bracketed by its neighbors, unless it's rounding noise
    let below = |i: usize, j: usize| gs[i] < (1.0 - 8.0 * f64::EPSILON) * gs[j];
    let i = (1..gs.len() - 1)
        .filter(|&i| below(i, i - 1) && below(i, i + 1))
        .min_by(|&i, &j| gs[i].total_cmp(&gs[j]))?;
    let (xl, xr) = (8f64.powi(points[i - 1].0), 8f64.powi(points[i + 1].0));

    // Golden-section search for the minimum of `g` in `ln x`, until `g` is negative. 100 steps
    // shrink the interval by `0.618^100 ~ 1e-21`, below the spacing of `ln x`.
    let inv_phi = (5f64.sqrt() - 1.0) / 2.0;
    let (mut a, mut b) = (xl.ln(), xr.ln());
    let (mut c, mut d) = (b - inv_phi * (b - a), a + inv_phi * (b - a));
    let (mut gc, mut gd) = (g(c.exp()), g(d.exp()));
    for _ in 0..100 {
        if !(gc >= 0.0 && gd >= 0.0) {
            break;
        }
        if gc < gd {
            (b, d, gd) = (d, c, gc);
            c = b - inv_phi * (b - a);
            gc = g(c.exp());
        } else {
            (a, c, gc) = (c, d, gd);
            d = a + inv_phi * (b - a);
            gd = g(d.exp());
        }
    }
    let xm = if gc < 0.0 {
        c.exp()
    } else if gd < 0.0 {
        d.exp()
    } else {
        return None;
    };

    // `func` increases from the search points to the extremum if it's negative there
    let (x1, x2) = if increasing == (sign < 0.0) {
        (xl, xm)
    } else {
        (xm, xr)
    };
    // only a relative tolerance, as in `find_positive_root`
    let (x, status) =
        find_root_chandrupatla(&func, x1, x2, func(x1), func(x2), f64::EPSILON, 0.0, 100);
    (status == 0).then_some(x)
}

/// The largest noncentrality for [`cumchn`] and [`cumfnc`]: as in cdflib, where `nc / 2` must fit
/// an `int`, since they sum `~17 sqrt(nc)` terms.
const NC_MAX: f64 = 2.0 * I32_MAX;

/// Whether `x` is positive and finite
fn is_pos_finite(x: f64) -> bool {
    x > 0.0 && x < f64::INFINITY
}

/// The exponent of the largest power of 2 by which [`rescale`] divides at once.
const RESCALE: i32 = 500;

/// `-ln(a B(a, b))`, with limit 0 at `a = 0`.
fn ln_beta_norm(a: f64, b: f64) -> f64 {
    if a == 0.0 { 0.0 } else { -lbeta(a, b) - a.ln() }
}

/// The estimated rounding of `incbet_lnpow_d` in units of `|t| eps`: evaluating, weighting and
/// adding its two `log1pmx` terms of the same sign
const LN_POW_ROUNDINGS: f64 = 3.0;

/// `ln(x^a y^b / (a B(a, b)))`, with `y = 1 - x`, i.e. `ln(I_x(a, b) - I_x(a + 1, b))`
/// (A&S 26.5.16), and whether it avoids the cancellation of `lbeta(a, b)`, given
/// `t0 = -ln(a B(a, b))`
fn ln_beta_term(
    a: f64,
    b: f64,
    x: f64,
    y: f64,
    lnx: f64,
    lny: f64,
    t0: f64,
    stirling: bool,
) -> (f64, bool) {
    // Unlike in cdflib, the limit if `a = dfn / 2` rounds to 0, as `a B(a, b) -> 1`
    if a == 0.0 {
        return (b * lny, false);
    }
    let t = t0 + a * lnx + b * lny;
    // Unlike in cdflib, by Stirling's formula for large `a` and `b` where its estimated rounding is
    // `INCBET_LN_POW_MIN_GAIN` times smaller, with `a` and `b` swapped above the mean
    if stirling
        && a.min(b) >= LGAM_STIRLING_MIN
        && x.min(y) >= f64::MIN_POSITIVE
        && t0.abs() + (a * lnx).abs() + (b * lny).abs()
            >= INCBET_LN_POW_MIN_GAIN * LN_POW_ROUNDINGS * t.abs()
    {
        let lambda = incbet_lambda(a, b, x, y).hi;
        let ln_pow = if lambda >= 0.0 {
            incbet_lnpow_d(a, b, x, -lambda)
        } else {
            incbet_lnpow_d(b, a, y, lambda)
        };
        return (ln_pow - a.ln(), true);
    }
    // Unlike in cdflib, without the cancellation of `lbeta(a, b)` against `a ln(x)` or `b ln(y)`
    // for a huge `b` or `a`, like the `I_x(a, b)` that the terms start from, if `x` or `y` is
    // normal (a subnormal one is rounded here)
    let ln_pow = |p, q, v: f64| incbet_ln_pow_asymp(p, q, v, t).filter(|_| v >= f64::MIN_POSITIVE);
    if let Some(p) = ln_pow(a, b, x) {
        (p - a.ln() + b * lny, true)
    } else if let Some(p) = ln_pow(b, a, y) {
        (p - a.ln() + a * lnx, true)
    } else {
        (t, false)
    }
}

/// `(m, k)` with `I_x(a, b) = m 2^k`, where `m ~ 1` and `k < 0` if `I_x(a, b)` underflows, so that
/// the terms of a series that starts there can be carried as multiples of `2^k`
fn betainc_scaled(a: f64, b: f64, x: f64, y: f64, lnx: f64, lny: f64) -> (f64, i32) {
    let ix = betainc_xy(a, b, x, y);
    if ix >= f64::MIN_POSITIVE {
        return (ix, 0);
    }
    let (ln_term, _) = ln_beta_term(a, b, x, y, lnx, lny, ln_beta_norm(a, b), false);
    if !ln_term.is_finite() {
        return (ix, 0);
    }
    // I_x(a, b) = x^a y^b / (a B(a, b)) w, with x below the mean if I_x underflows
    let (w, _) = incbet_cf_factor(a, b, x, y);
    if !(w > 0.0 && w.is_finite()) {
        return (ix, 0);
    }
    scaled_exp(ln_term, w)
}

/// `(m, k)` with `exp(ln_term) w = m 2^k` and `m ~ 1`
fn scaled_exp(ln_term: f64, w: f64) -> (f64, i32) {
    let k = ((ln_term + w.ln()) / LN_2).round() as i32;
    ((ln_term - f64::from(k) * LN_2).exp() * w, k)
}

/// `(m, k)` with `P(a, x) = m 2^k`, as [`betainc_scaled`] for `I_x(a, b)`
fn igam_scaled(a: f64, x: f64) -> (f64, i32) {
    let p = igam(a, x);
    if p >= f64::MIN_POSITIVE {
        return (p, 0);
    }
    igam_exp_scaled(a, x).map_or((p, 0), |(m, ln_f)| scaled_exp(ln_f, m))
}

/// The factor that makes the last down term `dnterm` of a series in units of `2^scale` equal
/// `exp(ln_last)` if the series starts scaled (`scale_up < 0`) and `dnterm` is normal, else 1
///
/// Unlike in cdflib, as the scaled terms share the `~|ln| eps` rounding error of the first one,
/// which dominates the sum when the last down term is much larger, e.g. for tiny `x`.
#[cold]
fn last_term_norm(scale_up: i32, scale: i32, dnterm: f64, ln_last: impl FnOnce() -> f64) -> f64 {
    if scale_up < 0 && dnterm >= f64::MIN_POSITIVE {
        // `scale ln(2)` in double-double, as it would round to `~|scale| eps`
        let r = ln_last() - Dd::LN_2 * f64::from(scale);
        r.hi.exp() * (1.0 + r.lo) / dnterm
    } else {
        1.0
    }
}

/// Divides the `values` by powers of 2, adding their exponents to `scale`, while
/// `peak * num / den > 2^RESCALE` and `scale < 0`, so that the scaled terms stay finite and below
/// their unscaled values. Returns the sum of the exponents.
///
/// `num / den` is separate, as it can overflow.
fn rescale(mut peak: f64, num: f64, den: f64, scale: &mut i32, values: &mut [&mut f64]) -> i32 {
    let mut shift = 0;
    while *scale < 0 && peak * num > pow2(RESCALE) * den {
        let k = RESCALE.min(-*scale);
        peak *= pow2(-k);
        for v in values.iter_mut() {
            **v *= pow2(-k);
        }
        *scale += k;
        shift += k;
    }
    shift
}

/// `lambda^k exp(-lambda) / k!` for `k >= 0`
fn poisson_weight(k: f64, lambda: f64) -> f64 {
    // `igam_fac` loses `~|ln(lambda)| eps` if λ < 1
    match k {
        0.0 => (-lambda).exp(),
        1.0 => lambda * (-lambda).exp(),
        _ => igam_fac(k + 1.0, lambda) / lambda,
    }
}

// Unlike in xsf, switch tails at EPSILON^(1/4), a quarter-significand loss.
const SF_SWITCH: f64 = 1.0 / 8192.0;

// Refine when CDF rounding costs five bits in the survival probability (32 eps).
const CHN_UPPER: f64 = 1.0 / 32.0;

fn poisson_shift_lost(df: f64, nc: f64) -> bool {
    let lambda = nc / 2.0;
    // The Poisson Bernstein bound beyond λ + √(2 λ t) + 2t/3 is exp(-t).
    // Round both coefficients up for t = 105 ln(2), so the omitted mass is <= EPSILON^2 / 2.
    let last = lambda + 13.0 * lambda.sqrt() + 50.0;
    df + 2.0 * last == df
}

/// `(S(a), t(a))` of [`poisson_sf`], shared by the trials of an inverse that only change `nc`
type SfStart = OnceCell<(f64, f64)>;

/// `sum_j w_j S(a + j)` with Poisson weights `w_j` of mean `nc / 2` and a survival function `S`,
/// given `start(a) = (S(a), t(a))` for `t(a) = S(a + 1) - S(a)`, and `ratio(a) = (r, err)`, where
/// `t(a) = r (1 + err) t(a - 1)`
///
/// Unlike in xsf, these inverses sum conditional survival probabilities. As `t > 0`, the recurrence
/// upwards from the first one that matters doesn't cancel.
fn poisson_sf(
    nc: f64,
    a: f64,
    first: &SfStart,
    start: impl Fn(f64) -> (f64, f64),
    ratio: impl Fn(Dd) -> (f64, f64),
) -> f64 {
    let lambda = nc / 2.0;
    let mode = lambda.floor();
    let weight = poisson_weight(mode, lambda);
    let (mut j, mut w) = (mode, weight);
    // Bound the Poisson mass below j by a geometric series. Its S are below that of the mode.
    while j > 0.0 && w > (1.0 - j / lambda) * f64::EPSILON * weight {
        w *= j / lambda;
        j -= 1.0;
    }
    let shape = |j| Dd::new(a) + j;
    let a = shape(j);
    let (sf, mut step) = if j == 0.0 {
        *first.get_or_init(|| start(a.hi))
    } else {
        start(a.hi)
    };
    // S stays at 0 or 1 if its steps underflow.
    if step == 0.0 {
        return sf;
    }
    // For the rounding of a: S and t grow by about ratio(a + 1) per unit of a in the upper tail.
    let shift = ratio(a + 1.0).0.max(1.0).powf(a.lo);
    step *= shift;
    let mut sf = Dd::new(sf * shift);
    let mut sum = w * sf.hi;
    // The rounding of x and the shapes has the same sign in many ratios, so sum it.
    let mut drift = 0.0;
    loop {
        j += 1.0;
        // Drop the rounding of the weights below the mode there.
        w = if j == mode { weight } else { w * (lambda / j) };
        // Bound the remaining Poisson mass by a geometric series. The least q is EPSILON / 2.
        if w <= (1.0 - lambda / (j + 1.0)) * f64::EPSILON * sum.max(f64::EPSILON / 2.0) {
            break;
        }
        sf = sf + step * (1.0 + drift);
        sum += w * sf.hi;
        let (r, err) = ratio(shape(j));
        step *= r;
        drift += err;
    }
    sum
}

/// Survival function of the noncentral chi-square distribution, by the recurrence DLMF 8.8.6
fn chn_sf(x: f64, df: f64, nc: f64, first: &SfStart) -> f64 {
    // x = dfn f in `fnc_sf` can underflow.
    let t = (x / 2.0).max(f64::MIN_POSITIVE);
    // t^a exp(-t) / Gamma(a + 1), without rounding a + 1 for a large a
    let step = |a| {
        if a < 1.0 {
            poisson_weight(a, t)
        } else {
            igam_fac(a, t) / a
        }
    };
    let ratio = |a: Dd| (t / a.hi, -a.lo / a.hi);
    poisson_sf(nc, df / 2.0, first, |a| (igamc(a, t), step(a)), ratio)
}

/// Survival function of the noncentral F distribution, by the recurrence DLMF 8.17.21
fn fnc_sf(f: f64, dfn: f64, dfd: f64, nc: f64, first: &SfStart) -> f64 {
    if dfd.is_infinite() {
        return chn_sf(dfn * f, dfn, nc, first);
    }
    let b = dfd / 2.0;
    let prod = Dd::new(dfn) * f;
    let (x, y) = fdtr_w(dfn, dfd, f);
    let (x, y) = if x.is_normal() && prod.hi.is_normal() {
        (prod / (prod + dfd), dfd / (prod + dfd))
    } else {
        // For a tiny a, x^a is about 1 even if x underflows.
        (Dd::new(x.max(DENORM_MIN)), Dd::new(y))
    };
    let ratio = |a: Dd| {
        let c = a + b - 1.0;
        (x.hi * c.hi / a.hi, x.lo / x.hi + c.lo / c.hi - a.lo / a.hi)
    };
    let central = |a| nct_beta_start(b, a, y, x, &OnceCell::new());
    let start = |a: f64| {
        // `nct_beta_start` needs its second shape >= 1/2, so take the step from a + 1 below that.
        let start = if a >= 0.5 {
            central(a).map(|(sf, _, step)| (sf, step))
        } else {
            central(a + 1.0)
                .map(|(_, _, next)| (crate::fdtrc(dfn, dfd, f), next / ratio(Dd::new(a) + 1.0).0))
        };
        start.unwrap_or_else(|| {
            let (x, y) = (x.hi, y.hi);
            let (ln_x, ln_y) = (incbet_ln(x, y), incbet_ln(y, x));
            let (ln_step, _) = ln_beta_term(a, b, x, y, ln_x, ln_y, ln_beta_norm(a, b), true);
            (crate::fdtrc(2.0 * a, dfd, dfn / (2.0 * a) * f), ln_step.exp())
        })
    };
    poisson_sf(nc, dfn / 2.0, first, start, ratio)
}

fn chn_residual(x: f64, df: f64, nch: &Nch, p: f64, ln_norm: Option<f64>, first: &SfStart) -> f64 {
    let q = 1.0 - p;
    if q >= SF_SWITCH || poisson_shift_lost(df, nch.nc) {
        return cumchn_with_norm::<false>(x, df, nch, ln_norm).0 - p;
    }
    let sf = if x < 2.0 * f64::MIN_POSITIVE {
        // Use the log of the leading CDF term before x / 2 rounds.
        let a = df / 2.0;
        -(a * (x.ln() - LN_2) - crate::xsf::lgam1p(a) - nch.nc / 2.0).exp_m1()
    } else if nch.nc == 0.0 {
        crate::chdtrc(df, x)
    } else {
        chn_sf(x, df, nch.nc, first)
    };
    q - sf
}

fn fnc_residual(f: f64, ncf: &Ncf, p: f64, first: &SfStart) -> f64 {
    let q = 1.0 - p;
    if q < SF_SWITCH && (ncf.pnonc == 0.0 || ncf.dfn.is_infinite()) {
        return q - crate::fdtrc(ncf.dfn, ncf.dfd, f);
    }
    if q >= SF_SWITCH || poisson_shift_lost(ncf.dfn, ncf.pnonc) {
        return cumfnc(f, ncf) - p;
    }
    q - fnc_sf(f, ncf.dfn, ncf.dfd, ncf.pnonc, first)
}

/// Cumulative distribution function of the noncentral chi-square distribution
///
/// Corresponds to [`scipy.special.chndtr`][chndtr].
///
/// [chndtr]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.chndtr.html
///
/// # Definition
///
/// $$
/// F(x; \nu, \lambda) = \sum_{j=0}^\infty \frac{e^{-\lambda/2} (\lambda/2)^j}{j!}
/// P\left(\frac{\nu}{2} + j, \frac{x}{2}\right),
/// $$
///
/// where $x \ge 0$, $\nu > 0$ is `df`, $\lambda \ge 0$ is `nc`, and $P$ is the regularized lower
/// incomplete gamma function.
///
/// # See also
/// - [`chdtr`](crate::chdtr): cumulative distribution function of the chi-square distribution
/// - [`chndtri`]: inverse of [`chndtr`] with respect to `x`
/// - [`chndtridf`]: inverse of [`chndtr`] with respect to `df`
/// - [`chndtrinc`]: inverse of [`chndtr`] with respect to `nc`
#[must_use]
pub fn chndtr(x: f64, df: f64, nc: f64) -> f64 {
    // the edge cases of SciPy
    if !(x >= 0.0 && df >= 0.0 && nc >= 0.0) {
        f64::NAN
    } else if nc == 0.0 && (df == 0.0 || x.is_infinite()) {
        1.0
    } else if nc == 0.0 && df.is_infinite() {
        0.0
    } else if df == 0.0 || df.is_infinite() && nc.is_finite() {
        f64::NAN
    } else if nc.is_infinite() {
        if x.is_infinite() { f64::NAN } else { 0.0 }
    } else if x.is_infinite() {
        1.0
    } else if nc > NC_MAX {
        f64::NAN
    } else if nc > 0.0 && df <= 1.0 && x > 0.0 && x * (1.0 + nc) <= EPSILON_SQ {
        // Unlike in cdflib, use the leading term directly. Recurring down from a + 1 amplifies the
        // rounding of the shape by |ln(x/2)|.
        let a = df / 2.0;
        let l = (ln_dd_series::<1>(x) - Dd::LN_2) * a - nc / 2.0 - crate::xsf::lgam1p(a);
        let (r, e) = split_exp(l, 0);
        r.exp_reduced().ldexp_rounded(e)
    } else {
        // Unlike in SciPy, cdflib's series (A&S 26.4.25), as Boost's returns 0 where its central
        // term underflows, e.g. `chndtr(20, 63.5, 774) = 1.9e-147`.
        let p = cumchn(x, df, &Nch::new(nc));
        // the rounding of the sum can exceed 1, but keep NaN
        if p > 1.0 { 1.0 } else { p }
    }
}

/// Inverse of [`chndtr`] with respect to `x`
///
/// Corresponds to [`scipy.special.chndtrix`][chndtrix].
///
/// [chndtrix]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.chndtrix.html
///
/// # Definition
///
/// The $x \ge 0$ with
///
/// $$
/// F(x; \nu, \lambda) = \sum_{j=0}^\infty \frac{e^{-\lambda/2} (\lambda/2)^j}{j!}
/// P\left(\frac{\nu}{2} + j, \frac{x}{2}\right) = p,
/// $$
///
/// where $\nu > 0$ is `df`, $\lambda \ge 0$ is `nc`, $0 \le p \le 1$, and $P$ is the regularized
/// lower incomplete gamma function.
///
/// # See also
/// - [`chndtr`]: cumulative distribution function of the noncentral chi-square distribution
/// - [`chndtridf`]: inverse of [`chndtr`] with respect to `df`
/// - [`chndtrinc`]: inverse of [`chndtr`] with respect to `nc`
#[must_use]
pub fn chndtri(p: f64, df: f64, nc: f64) -> f64 {
    if !((0.0..=1.0).contains(&p) && is_pos_finite(df) && (0.0..=NC_MAX).contains(&nc)) {
        return f64::NAN;
    }
    limit_if_p_is_0_or_1(p, true).unwrap_or_else(|| {
        const LEFT_STEPS: f64 = 358.0; // 8^-358 is DENORM_MIN.
        const MIN_P: f64 = 0.001; // Empirical cutoff that avoids deep lower-tail restarts.
        const MAX_P: f64 = 0.9; // Empirical cutoff that avoids costly upper-tail fallback.
        let nch = Nch::new(nc);
        let a = df / 2.0;
        let center = nch.icent;
        // The small-x log CDF changes by a * ln(8) per step, against roundoff of about
        // (a + center) * |ln(x)| * EPSILON, with |ln(x)| <= 358 * ln(8).
        let k = if p.is_normal() && a > (a + center) * (LEFT_STEPS * f64::EPSILON) {
            // Unlike in SciPy CDFLIB (cdfchn starts at 5), seed from the small-x asymptote
            // when it estimates a quantile below 1.
            let log_tail = LN_2 + (p.ln() + nc / 2.0 + crate::xsf::lgam1p(a)) / a;
            // Unlike in cdflib, invert the leading term directly when the omitted terms change
            // ln(x) by O(x (1 + nc) / a) below a rounding.
            if log_tail < (EPSILON_SQ * a / (1.0 + nc)).ln()
                && let Some(lg) = ln_abs_gamma_ratio_dd([Dd::ONE + a], [])
            {
                return exp_rounded(Dd::LN_2 + (ln_dd(p) + nc / 2.0 + lg) / a);
            }
            // Leave room for the first left step, at 8^-358.
            (log_tail / (3.0 * LN_2))
                .round()
                .clamp(1.0 - LEFT_STEPS, 0.0) as i32
        } else {
            0
        };
        // Unlike in xsf, start at the grid point near the mean for normal `p` outside the upper
        // tail, where the CDF rounds to 1.
        let k = if k == 0 && p.is_normal() && p <= 1.0 - f64::EPSILON.sqrt() {
            // The first right step, to 8^(k + 1), is not clamped and must stay finite.
            const MAX_START_K: i32 = (f64::MAX_EXP - 1) / 3 - 1;
            let (_, exp) = frexp_f64((df + nc).max(1.0));
            ((exp - 1) / 3).min(MAX_START_K)
        } else {
            k
        };
        // Unlike in cdflib, cache the fixed-shape log prefactor across CDF evaluations.
        let ln_norm = (nc >= 2.0 * f64::MIN_POSITIVE).then(|| ln_igam_fac_norm(a + center));
        let residual = |x| chn_residual(x, df, &nch, p, ln_norm, &OnceCell::new());
        // Unlike in cdflib, try bracketed Newton before the existing solver.
        if let Some(ln_norm) = ln_norm
            && (MIN_P..MAX_P).contains(&p)
            && k >= 0
            && let Some(x) = chndtri_newton(p, df, &nch, ln_norm, residual)
        {
            x
        } else {
            let x = find_positive_root_from(residual, k, DENORM_MIN, f64::MAX, true);
            // Unlike in cdflib, refine flat lower tails, where d ln(F) / d ln(x) tends to a, and
            // upper tails still solved with the CDF.
            if a < 1.0 && x <= 2.0 || 1.0 - p <= CHN_UPPER {
                chn_refine::<true>(x, df, nc, p).unwrap_or(x)
            } else {
                x
            }
        }
    })
}

/// Refines the quantile and reuses a bracket established by the Newton trials.
fn chndtri_newton(
    p: f64,
    df: f64,
    nch: &Nch,
    ln_norm: f64,
    residual: impl Fn(f64) -> f64,
) -> Option<f64> {
    const MAX_STEPS: usize = 7; // Empirical budget for convergence from the normal seed.
    const REL_TOL: f64 = 2.0 * f64::EPSILON;

    let nc = nch.nc;
    let mean = df + nc;
    let variance = 2.0 * df + 4.0 * nc;
    let third_cumulant = 8.0 * df + 24.0 * nc;
    let z = crate::ndtri(p);
    let sigma = variance.sqrt();
    let skew = third_cumulant / variance / 6.0;
    let mut x = mean + (sigma * z + (z * z - 1.0) * skew);
    if !is_pos_finite(x) {
        return None;
    }
    // Allow one CDF rounding within the relative step tolerance.
    let min_slope = p * ((0.5 * f64::EPSILON) / REL_TOL);
    let (mut lo, mut hi) = ((0.0, -p), (f64::MAX, 1.0 - p));
    for _ in 0..MAX_STEPS {
        let (cdf, pdf_x) = cumchn_with_norm::<true>(x, df, nch, Some(ln_norm));
        if !(cdf.is_finite() && pdf_x > min_slope && pdf_x.is_finite()) {
            return None;
        }
        let f = cdf - p;
        if f < 0.0 {
            lo = (x, f);
        } else if f > 0.0 {
            hi = (x, f);
        } else {
            return Some(x);
        }
        let step = f / pdf_x;
        let next = x - x * step;
        if !(lo.0 < next && next < hi.0) {
            break;
        }
        if step.abs() <= REL_TOL {
            return Some(next);
        }
        x = next;
    }
    if lo.0 == 0.0 || hi.0 == f64::MAX {
        return None;
    }
    let (x, status) = find_root_chandrupatla(
        residual,
        lo.0,
        hi.0,
        lo.1,
        hi.1,
        f64::EPSILON,
        2.0 * DENORM_MIN,
        100,
    );
    (status == 0).then_some(x)
}

/// Inverse of [`chndtr`] with respect to `df`
///
/// Corresponds to [`scipy.special.chndtridf`][chndtridf].
///
/// [chndtridf]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.chndtridf.html
///
/// # Definition
///
/// The $\nu > 0$ with $F(x; \nu, \lambda) = p$, where $x \ge 0$, $\lambda \ge 0$ is `nc`, $0 \le p
/// \le 1$, and $F$ is the noncentral chi-square distribution function [`chndtr`].
///
/// # See also
/// - [`chndtr`]: cumulative distribution function of the noncentral chi-square distribution
/// - [`chndtri`]: inverse of [`chndtr`] with respect to `x`
/// - [`chndtrinc`]: inverse of [`chndtr`] with respect to `nc`
#[must_use]
pub fn chndtridf(x: f64, p: f64, nc: f64) -> f64 {
    if !(is_pos_finite(x) && (0.0..=1.0).contains(&p) && (0.0..=NC_MAX).contains(&nc)) {
        return f64::NAN;
    }
    // the CDF decreases in df
    limit_if_p_is_0_or_1(p, false).unwrap_or_else(|| {
        let nch = Nch::new(nc);
        find_df_root(|df| chn_residual(x, df, &nch, p, None, &OnceCell::new()), false)
    })
}

/// Inverse of [`chndtr`] with respect to `nc`
///
/// Corresponds to [`scipy.special.chndtrinc`][chndtrinc].
///
/// [chndtrinc]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.chndtrinc.html
///
/// # Definition
///
/// The $\lambda \ge 0$ with $F(x; \nu, \lambda) = p$, where $x \ge 0$, $\nu > 0$ is `df`, $0 \le p
/// \le 1$, and $F$ is the noncentral chi-square distribution function [`chndtr`].
///
/// # See also
/// - [`chndtr`]: cumulative distribution function of the noncentral chi-square distribution
/// - [`chndtri`]: inverse of [`chndtr`] with respect to `x`
/// - [`chndtridf`]: inverse of [`chndtr`] with respect to `df`
#[must_use]
pub fn chndtrinc(x: f64, df: f64, p: f64) -> f64 {
    if !(is_pos_finite(x) && is_pos_finite(df) && (0.0..=1.0).contains(&p)) {
        return f64::NAN;
    }
    // the CDF decreases in nc, from chdtr(df, x) at nc = 0
    limit_if_p_is_0_or_1(p, false).unwrap_or_else(|| {
        let first = OnceCell::new();
        let func = |nc| chn_residual(x, df, &Nch::new(nc), p, None, &first);
        let nc = find_positive_root(func, f64::MIN_POSITIVE, NC_MAX, false);
        // Unlike in cdflib, refine in the upper tail or when exp(-nc/2) amplifies CDF roundoff of
        // O(max(1, |ln p|) eps) by at least two bits.
        if 2.0 * nc < (-p.ln()).max(1.0) || nc <= 2.0 && 1.0 - p <= CHN_UPPER {
            chn_refine::<false>(x, df, nc, p).unwrap_or(nc)
        } else {
            nc
        }
    })
}

/// One Newton correction in x or nc, retaining the residual beyond the rounding of the CDF.
fn chn_refine<const X: bool>(x: f64, df: f64, nc: f64, p: f64) -> Option<f64> {
    // For m significand bits, allow 2m terms for growth (-2 ln(eps) < 2m), 3m to lose 1.5m bits at
    // half a bit per term and m for the Poisson tail.
    const MAX_TERMS: u32 = 6 * f64::MANTISSA_DIGITS;

    // Keep roots found from the survival probability, which can resolve much flatter tails.
    if 1.0 - p < SF_SWITCH {
        return None;
    }
    let (a, t, b) = (df / 2.0, x / 2.0, nc / 2.0);
    // Keep the series short. For large t, require t/(a+k) to lose at least half a bit per term.
    // Otherwise both t/(a+k) and b/k halve or better after -2 ln(eps) terms.
    let limit = -f64::EPSILON.ln();
    if b > limit || t > limit.max((a + 1.0) * FRAC_1_SQRT_2) || !t.is_normal() {
        return None;
    }
    // Expand each P(a+j, t) in A&S 26.4.25 by A&S 6.5.21 and collect powers of t. After dividing
    // out exp(-b-t) t^a / Gamma(a+1), the kth term is t^k / (a+1)_k times sum_{j=0}^k b^j/j!. Only
    // j=k enters the derivatives.
    let lg = if X && a <= 0.5 && t <= 1.0 {
        lgam1p_taylor_dd(a)
    } else {
        ln_abs_gamma_ratio_dd([Dd::ONE + a], [])?
    };
    let (r, e) = split_exp(ln_dd_series::<2>(p) + b + t + lg - ln_dd_series::<2>(t) * a, 0);
    let target = r.exp_reduced().ldexp(e);
    let (mut term, mut diag, mut sum) = (Dd::ONE, Dd::ONE, Dd::ONE);
    let mut slope = if X { a } else { 1.0 };
    for k in 1..=MAX_TERMS {
        let k = f64::from(k);
        // Once the remaining terms are small their own roundoff is negligible.
        if term.hi <= SQRT_EPSILON * sum.hi {
            let ratio = t / (a + k);
            diag = Dd::new(diag.hi * ratio * b / k);
            term = Dd::new(term.hi * ratio + diag.hi);
        } else {
            let ratio = Dd::new(t).quick_div(Dd::new(a) + k);
            diag = (diag * ratio * b).quick_div(Dd::new(k));
            term = term * ratio + diag;
        }
        sum = sum + term;
        slope += if X { diag.hi * (a + k) } else { diag.hi };
        if term.hi <= f64::EPSILON * SQRT_EPSILON * sum.hi {
            let step = (target - sum).hi / slope;
            let next = if X { x + x * step } else { nc - 2.0 * step };
            return is_pos_finite(next).then_some(next);
        }
    }
    None
}

/// The noncentrality terms of [`cumchn`], cached across trials when `nc` is fixed.
struct Nch {
    nc: f64,
    icent: f64,
    centwt: f64,
}

impl Nch {
    /// Precomputes the Poisson series center and its weight.
    fn new(nc: f64) -> Self {
        let lambda = nc / 2.0;
        let icent = lambda.floor().max(1.0);
        let centwt = if nc >= 2.0 * f64::MIN_POSITIVE {
            poisson_weight(icent, lambda)
        } else {
            0.0
        };
        Self { nc, icent, centwt }
    }
}

/// CDF of the noncentral chi-square distribution, from cdflib's `cumchn`.
///
/// It sums the series A&S 26.4.25 backward and forward from the term with the largest Poisson
/// weight, with the incomplete gamma functions from the recurrence A&S 6.5.21.
///
/// Unlike in cdflib, as in [`cumfnc`], with `ln_igam_fac` for the first terms of the recurrence,
/// since the `lgam` differences lose `~a ln(a) eps`, and `igam` instead of `cumchi`.
fn cumchn(x: f64, df: f64, nch: &Nch) -> f64 {
    cumchn_with_norm::<false>(x, df, nch, None).0
}

/// [`cumchn`] and, if `PDF` and unscaled, its density times `x`, with
/// `ln_norm = ln_igam_fac_norm(df / 2 + nch.icent)` if given
fn cumchn_with_norm<const PDF: bool>(
    x: f64,
    df: f64,
    nch: &Nch,
    ln_norm: Option<f64>,
) -> (f64, f64) {
    let eps = f64::EPSILON;

    if !(x > 0.0) {
        return (0.0, 0.0);
    }
    let Nch { nc, icent, centwt } = *nch;
    if !(nc >= 2.0 * f64::MIN_POSITIVE) {
        return (crate::chdtr(df, x), 0.0);
    }

    let xnonc = nc / 2.0;
    // Unlike in cdflib, the first term `exp(-nc / 2) chdtr(df, x)` for a subnormal `x`, as `x / 2`
    // rounds, to `~(1 + nc) x` relative
    if x < 2.0 * f64::MIN_POSITIVE {
        return (crate::chdtr(df, x) * (-xnonc).exp(), 0.0);
    }
    let chid2 = x / 2.0;
    let acent = df / 2.0 + icent;
    // in units of `2^scale` where `P(acent, chid2)` underflows, as the terms below `icent` need not
    let (mut pdn, mut scale) = igam_scaled(acent, chid2);
    let scale_up = scale;
    let mut pup = pdn;
    let mut ssum = centwt * pdn;

    let mut wt = centwt;
    let mut i = icent;

    // chid2^acent exp(-chid2) / Γ(acent + 1), in units of `2^scale`
    let ln_norm = ln_norm.unwrap_or_else(|| ln_igam_fac_norm(acent));
    let ln_centaj = ln_gamma_term_with_norm(acent, chid2, ln_norm);
    let centaj = (ln_centaj - f64::from(scale) * LN_2).exp();
    // Unlike in cdflib, also sum x times the density when requested.
    let mut pdf_x = if PDF { centwt * centaj * acent } else { 0.0 };
    let mut adn = acent;
    let mut dnterm = centaj;

    // as in `cumfnc`, and in cdflib
    loop {
        wt *= i / xnonc;
        i -= 1.0;
        let den = if scale < 0 {
            // `dnterm` is scaled via the denominator, as scaling it first can make it subnormal
            let shift = rescale(pdn, adn, chid2, &mut scale, &mut [&mut pdn, &mut ssum]);
            ldexp_f64(chid2, shift)
        } else {
            chid2
        };
        dnterm = dnterm * adn / den;
        adn -= 1.0;
        pdn += dnterm;
        if PDF {
            pdf_x += wt * dnterm * adn;
        }
        let term = wt * pdn;
        ssum += term;
        if !(i > 0.0 && term > eps * ssum && wt >= f64::MIN_POSITIVE) {
            break;
        }
    }
    let norm = last_term_norm(scale_up, scale, dnterm, || {
        let a = df / 2.0 + i;
        // as `ln_igam_fac_norm` needs `a >= 1`
        if a < 1.0 {
            a * chid2.ln() - chid2 - crate::xsf::lgam1p(a)
        } else {
            ln_gamma_term_with_norm(a, chid2, ln_igam_fac_norm(a))
        }
    });

    i = icent;
    wt = centwt;

    let mut aup = acent;
    let mut upterm = centaj;
    if scale != scale_up {
        upterm = (ln_centaj - f64::from(scale) * LN_2).exp();
        pup = ldexp_f64(pup, scale_up - scale);
    }

    loop {
        i += 1.0;
        wt *= xnonc / i;
        pup -= upterm;
        if PDF {
            pdf_x += wt * upterm * chid2;
        }
        let term = wt * pup;
        ssum += term;
        if !(term > eps * ssum) {
            break;
        }
        aup += 1.0;
        upterm *= chid2 / aup;
    }

    // The density sum is usable only when the recurrence starts unscaled.
    let pdf_x = if PDF && scale_up == 0 { pdf_x } else { 0.0 };
    (ldexp_f64(ssum * norm, scale), pdf_x)
}

/// Cumulative distribution function of the noncentral F distribution
///
/// Corresponds to [`scipy.special.ncfdtr`][ncfdtr].
///
/// [ncfdtr]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ncfdtr.html
///
/// # Definition
///
/// $$
/// F(f; d_1, d_2, \lambda) = \sum_{j=0}^\infty \frac{e^{-\lambda/2} (\lambda/2)^j}{j!}
/// \I_{d_1 f / (d_1 f + d_2)}\left(\frac{d_1}{2} + j, \frac{d_2}{2}\right),
/// $$
///
/// where $f \ge 0$, $d_1 > 0$ is `dfn`, $d_2 > 0$ is `dfd`, $\lambda \ge 0$ is `nc`, and $\I$ is
/// the regularized incomplete beta function.
///
/// # See also
/// - [`fdtr`](crate::fdtr): cumulative distribution function of the F distribution
/// - [`ncfdtri`]: inverse of [`ncfdtr`] with respect to `f`
/// - [`ncfdtridfd`]: inverse of [`ncfdtr`] with respect to `dfd`
/// - [`ncfdtridfn`]: inverse of [`ncfdtr`] with respect to `dfn`
/// - [`ncfdtrinc`]: inverse of [`ncfdtr`] with respect to `nc`
#[must_use]
pub fn ncfdtr(dfn: f64, dfd: f64, nc: f64, f: f64) -> f64 {
    // as in SciPy, also for infinite parameters
    if f == f64::INFINITY && dfn > 0.0 && dfd > 0.0 && nc >= 0.0 {
        return 1.0;
    }
    if !(is_pos_finite(dfn) && is_pos_finite(dfd) && (0.0..=NC_MAX).contains(&nc) && f >= 0.0) {
        return f64::NAN;
    }
    let p = cumfnc(f, &Ncf::new(dfn, dfd, nc));
    // the rounding of the sum can exceed 1, but keep NaN
    if p > 1.0 { 1.0 } else { p }
}

/// Inverse of [`ncfdtr`] with respect to `f`
///
/// Corresponds to [`scipy.special.ncfdtri`][ncfdtri].
///
/// [ncfdtri]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ncfdtri.html
///
/// # Definition
///
/// The $f \ge 0$ with
///
/// $$
/// F(f; d_1, d_2, \lambda) = \sum_{j=0}^\infty \frac{e^{-\lambda/2} (\lambda/2)^j}{j!}
/// \I_{d_1 f / (d_1 f + d_2)}\left(\frac{d_1}{2} + j, \frac{d_2}{2}\right) = p,
/// $$
///
/// where $d_1 > 0$ is `dfn`, $d_2 > 0$ is `dfd`, $\lambda \ge 0$ is `nc`, $0 \le p \le 1$, and $\I$
/// is the regularized incomplete beta function.
///
/// # See also
/// - [`ncfdtr`]: cumulative distribution function of the noncentral F distribution
/// - [`ncfdtridfd`]: inverse of [`ncfdtr`] with respect to `dfd`
/// - [`ncfdtridfn`]: inverse of [`ncfdtr`] with respect to `dfn`
/// - [`ncfdtrinc`]: inverse of [`ncfdtr`] with respect to `nc`
#[must_use]
pub fn ncfdtri(dfn: f64, dfd: f64, nc: f64, p: f64) -> f64 {
    if !(is_pos_finite(dfn)
        && is_pos_finite(dfd)
        && (0.0..=NC_MAX).contains(&nc)
        && (0.0..=1.0).contains(&p))
    {
        return f64::NAN;
    }
    limit_if_p_is_0_or_1(p, true).unwrap_or_else(|| {
        // as low as the smallest subnormal, like `chndtri`
        let ncf = Ncf::new(dfn, dfd, nc);
        find_positive_root(
            |f| fnc_residual(f, &ncf, p, &OnceCell::new()),
            DENORM_MIN,
            f64::MAX,
            true,
        )
    })
}

/// The terms of [`cumfnc`] that do not depend on `f`.
struct Ncf {
    dfn: f64,
    dfd: f64,
    pnonc: f64,
    i_min: f64,
    icent: f64,
    centwt: f64,
    adn: f64,
    a: f64,
    b: f64,
    norm_down: f64,
    norm_up: f64,
}

impl Ncf {
    fn new(dfn: f64, dfd: f64, pnonc: f64) -> Self {
        let xnonc = pnonc / 2.0;
        // Unlike in cdflib, reserve the first term for separate evaluation when
        // `dfn / 2 + dfd / 2 < 1 / 2`. It can exceed the next by `~1 / (dfn / 2 + dfd / 2)`
        // relative, so the backward sum can stop before it.
        let i_min = if dfn + dfd < 1.0 { 1.0 } else { 0.0 };
        let icent = xnonc.floor().max(i_min + 1.0);
        let adn = dfn / 2.0 + icent;
        // The shape aup - 1, without rounding away dfn / 2.
        let a = dfn / 2.0 + (icent - 1.0);
        // Unlike in cdflib, if `dfd / 2` is subnormal, where it rounds (e.g. to 0), the series for
        // `b = MIN_POSITIVE` scaled by `dfd / (2 b)`, as its terms are `O(b)` (but the first if
        // `dfn / 2 ~ b`, which is separate then)
        let b = (dfd / 2.0).max(f64::MIN_POSITIVE);
        let (centwt, norm_down, norm_up) = if (2.0 * f64::MIN_POSITIVE..=NC_MAX).contains(&pnonc) {
            (poisson_weight(icent, xnonc), ln_beta_norm(adn, b), ln_beta_norm(a, b))
        } else {
            // cumfnc handles central and invalid nc before using the series.
            (0.0, 0.0, 0.0)
        };
        Self {
            dfn,
            dfd,
            pnonc,
            i_min,
            icent,
            centwt,
            adn,
            a,
            b,
            norm_down,
            norm_up,
        }
    }
}

/// CDF of the noncentral F distribution as `E[Q(b, z (1 + D))]`, expanded to degree 16 in the
/// centered moments of `D = U / E[U] - 1`, where `U` is the noncentral chi-square numerator,
/// `b = dfd / 2` and `z = b E[U] / (dfn f)`.
///
/// `None` unless `r = 64 sd(D) <= 1/2`, `(1 + b + z) r <= 12` and
/// `(1 + b + z) |z.lo / z.hi| <= sqrt(EPSILON)`, which keep each truncation below `EPSILON / 2`.
fn ncf_moment_expansion(dfn: f64, dfd: f64, nc: f64, f: f64) -> Option<f64> {
    // Below it, the Poisson sum is short, while `igamc` can lose hundreds of ulps at a large `b`.
    const NC_MIN: f64 = 1e4;
    let sum = dfn + nc;
    let inv = 2.0 / sum;
    let variance = (1.0 + nc / sum) * inv;
    let r = 64.0 * variance.sqrt();
    let b = dfd / 2.0;
    if !(nc >= NC_MIN && r <= 0.5 && b.is_normal()) {
        return None;
    }
    // in double-double, as rounding `z` would cost up to `z + 1` ulps
    let z = (Dd::new(nc) / dfn + 1.0) / f * b;
    // first order in `z.lo`, then the moment terms
    let mut correction = z.lo / z.hi;
    let span = 1.0 + b + z.hi;
    if !(z.hi.is_normal() && span * r <= 12.0 && span * correction.abs() <= f64::EPSILON.sqrt()) {
        return None;
    }
    let z = z.hi;
    let q = if b == 1.0 { (-z).exp() } else { igamc(b, z) };
    // the terms lose relative accuracy where `Q` is subnormal
    if !(q >= f64::MIN_POSITIVE) {
        return None;
    }
    // `Q(b, z (1 + d)) = Q(b, z) - fac sum_k L_k^(b - 1 - k)(z) d^(k + 1) / (k + 1)` by Taylor
    // and the Rodrigues formula DLMF 18.5.5, and `coef` follows `L_k^(b - 1 - k)(z)`
    let fac = igam_fac(b, z);
    let (mut prev_coef, mut coef) = (0.0, 1.0);
    let (mut prev2, mut prev, mut moment) = (0.0, 1.0, 0.0);
    for k in 1..16 {
        let n = f64::from(k);
        // `(1 - inv t)^2 M'(t) = (variance t - inv^2 t^2) M(t)` for the centered MGF
        // `M(t) = exp(-t + nc inv t / (2 - 2 inv t)) / (1 - inv t)^(dfn / 2)` of `D`
        let next =
            n * (2.0 * inv * moment + variance * prev - (n - 1.0) * inv * inv * (prev + prev2));
        (prev2, prev, moment) = (prev, moment, next);
        (prev_coef, coef) = (coef, ((b - n - z) * coef - z * prev_coef) / n);
        correction += coef * moment / (n + 1.0);
    }
    let p = q - fac * correction;
    p.is_finite().then_some(p)
}

/// CDF of the noncentral F distribution, from cdflib's `cumfnc`.
///
/// Where [`ncf_moment_expansion`] does not apply, it sums the series A&S 26.6.20 forward and
/// backward from the term with the largest Poisson weight, with the incomplete beta functions from
/// the recurrences A&S 26.5.16.
///
/// Unlike in SciPy,
/// - cdflib's series is used, as Boost's is inaccurate where its central term underflows, e.g.
///   `ncfdtr(5, 50, 1500, 5)`,
/// - the series is summed to machine precision, instead of to a relative tolerance of `1e-4` or
///   until the sum is below `1e-300`,
/// - `nc` is treated as 0 below `2 MIN_POSITIVE` instead of `1e-10`,
/// - the central Poisson weight is computed with `igam_fac`, since `exp` loses `~nc ln(nc) eps`,
/// - the first terms of the recurrences are computed with `lbeta`, also if `a < 2`, where the
///   `lgam` differences lose `~b ln(b) eps`,
/// - the first term is evaluated separately where the backward sum could miss it or lose digits,
/// - `ln(1 - x)` is computed with `ln_1p`,
/// - subnormal `x` is handled separately, since it rounds,
/// - the beta terms are rescaled by powers of 2 if the central one underflows,
/// - `cumf` and `bratio` are replaced by [`fdtr`](crate::fdtr) and `betainc_xy`.
fn cumfnc(f: f64, ncf: &Ncf) -> f64 {
    let Ncf {
        dfn,
        dfd,
        pnonc,
        i_min,
        icent,
        centwt,
        mut adn,
        a,
        b,
        norm_down,
        norm_up,
    } = *ncf;
    let eps = f64::EPSILON;

    if !(f > 0.0) {
        return 0.0;
    }
    // the weights below are subnormal if `nc / 2 < MIN_POSITIVE`, where `nc` changes the CDF by
    // less than `nc / 2` relative
    if !(pnonc >= 2.0 * f64::MIN_POSITIVE) {
        return fdtr(dfn, dfd, f);
    }
    if !(pnonc <= NC_MAX) {
        return f64::NAN;
    }
    // Unlike in cdflib, expand in centered moments when the numerator is concentrated.
    if let Some(p) = ncf_moment_expansion(dfn, dfd, pnonc, f) {
        return p;
    }

    let xnonc = pnonc / 2.0;
    let prod = dfn * f;
    let dsum = dfd + prod;
    // Unlike in cdflib, a subnormal `x = dfn f / dsum`, which rounds: if `dfn f < eps`, the first
    // term `exp(-nc / 2) fdtr(dfn, dfd, f)`, to `~(1 + nc) dfn f` relative, else (`dfd > 1e291`)
    // the noncentral chi-square CDF of `dfn f`
    if prod / dsum < 2.0 * f64::MIN_POSITIVE {
        if prod >= eps {
            return cumchn(prod, dfn, &Nch::new(pnonc));
        }
        return fdtr(dfn, dfd, f) * (-xnonc).exp();
    }
    // `dfd / dsum`, also if `prod` overflows
    let mut yy = if prod.is_finite() {
        dfd / dsum
    } else {
        dfd / dfn / f
    };
    let xx;
    // `ln` of the rounded complement would lose ~ε / min(xx, yy), which `b` or `adn` amplify
    let (lnxx, lnyy);
    if yy > 0.5 {
        // Unlike in cdflib, without the rounding of a subnormal `prod`
        xx = fdtr_w(dfn, dfd, f).0;
        yy = 1.0 - xx;
        (lnxx, lnyy) = (xx.ln(), (-xx).ln_1p());
    } else {
        xx = 1.0 - yy;
        // without the rounding of a subnormal `yy`
        let ln_y = if !prod.is_finite() {
            dfd.ln() - dfn.ln() - f.ln()
        } else if yy < f64::MIN_POSITIVE {
            dfd.ln() - dsum.ln()
        } else {
            yy.ln()
        };
        (lnxx, lnyy) = ((-yy).ln_1p(), ln_y);
    }
    let mut aup = adn;
    // If `I_x(adn, b)` underflows, the beta terms are carried as multiples of `2^scale`, since the
    // terms below `icent` can still be significant, e.g. if x is tiny. Unlike in cdflib, if `yy` is
    // subnormal or 0, as it rounds: `1 - I_y(b, adn)` by DLMF 8.17.7. If `adn > 1 / eps`, its limit
    // `Q(b, z)` as `adn -> inf`, with `z = adn y`, which avoids cancelling `ln(y)` and `ln(adn)`.
    // Else, or if `z` is subnormal, `z < eps` and the first term suffices. `z` avoids the rounding
    // of `yy`, and the overflow of `adn / dsum` for a tiny `dsum`.
    let z = if prod.is_finite() {
        let r = adn / dsum;
        if r.is_finite() {
            r * dfd
        } else {
            adn * dfd / dsum
        }
    } else {
        adn / dfn / f * dfd
    };
    let (mut betdn, mut scale) = if yy >= f64::MIN_POSITIVE {
        betainc_scaled(adn, b, xx, yy, lnxx, lnyy)
    } else if adn * eps > 1.0 && z >= f64::MIN_POSITIVE {
        (igamc(b, z), 0)
    } else {
        (-(b * lnyy - ln_a_beta(b, adn)).exp_m1(), 0)
    };
    let scale_up = scale;
    let mut betup = betdn;
    let mut ssum = centwt * betdn;

    let mut xmult = centwt;
    let mut i = icent;

    // Unlike in cdflib, by Stirling's formula only once the Poisson weight `exp(-nc / 2)` of the
    // zero term is below `eps`, as the inversion for `nc` amplifies the rounding of the CDF near
    // the central F limit
    let stirling = icent > -eps.ln();
    // x^adn y^b / (adn B(adn, b))
    let (ln_cent, asymp) = ln_beta_term(adn, b, xx, yy, lnxx, lnyy, norm_down, stirling);
    let cent_term = (ln_cent - f64::from(scale) * LN_2).exp();
    let mut dnterm = cent_term;

    // Unlike in cdflib, also evaluate the first term separately if its power series applies and the
    // recurrence would carry an estimated error of `icent |ln x| > 1` ulp down to it
    let first_apart = icent * -lnxx > 1.0 && incbet_use_pseries(b, xx);
    let i_min = i_min.max(f64::from(first_apart));

    // Unlike in cdflib, test the size of a term only after a step, as the central one can underflow
    // while the next doesn't, with `>` instead of `>=`, which goes on to the end if `eps * ssum`
    // underflows, and stop at a subnormal Poisson weight, which gets stuck while the scaled `betdn`
    // grows
    while i > i_min {
        xmult *= i / xnonc;
        i -= 1.0;
        // Unlike in cdflib, `dfn / 2` last, not `adn - 1`, which loses up to `~icent eps` of it
        // (all if `dfn < eps`), while `I_x(dfn / 2, b)` depends on it relatively
        adn = if i > 0.0 { adn - 1.0 } else { dfn / 2.0 };
        let num = adn + 1.0;
        let shift = rescale(betdn, num, (adn + b) * xx, &mut scale, &mut [&mut betdn, &mut ssum]);
        // Unlike in cdflib, `xx` scaled first, as `(adn + b) xx` can round to a subnormal
        dnterm = dnterm * num / ((adn + b) * ldexp_f64(xx, shift));
        betdn += dnterm;
        ssum += xmult * betdn;
        if !(xmult * betdn > eps * ssum && xmult >= f64::MIN_POSITIVE) {
            break;
        }
    }
    let norm = last_term_norm(scale_up, scale, dnterm, || {
        // without the `~icent eps` of rounding that `adn` carries down from `icent`
        let a_last = dfn / 2.0 + i;
        ln_beta_term(a_last, b, xx, yy, lnxx, lnyy, ln_beta_norm(a_last, b), stirling).0
    });

    i = icent + 1.0;
    xmult = centwt;

    // Unlike in cdflib, from the first term of the down sum if that avoids the cancellation: the
    // result depends on the difference of both sums, so their first terms should share their
    // rounding error, which is independent for `a` and `adn` otherwise
    let mut upterm = if asymp {
        ldexp_f64(cent_term, scale_up - scale) * aup / ((a + b) * xx)
    } else {
        (ln_beta_term(a, b, xx, yy, lnxx, lnyy, norm_up, stirling).0 - f64::from(scale) * LN_2)
            .exp()
    };
    betup = ldexp_f64(betup, scale_up - scale);

    loop {
        xmult *= xnonc / i;
        i += 1.0;
        aup += 1.0;
        upterm *= (aup + b - 2.0) * xx / (aup - 1.0);
        betup -= upterm;
        ssum += xmult * betup;
        if !(xmult * betup > eps * ssum) {
            break;
        }
    }

    let first = if i_min > 0.0 {
        fdtr(dfn, dfd, f) * (-xnonc).exp()
    } else {
        0.0
    };
    ldexp_f64(ssum * norm * (dfd / (2.0 * b)), scale) + first
}

/// Inverse of [`ncfdtr`] with respect to `dfd`
///
/// Corresponds to [`scipy.special.ncfdtridfd`][ncfdtridfd].
///
/// [ncfdtridfd]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ncfdtridfd.html
///
/// # Definition
///
/// The $d_2 > 0$ with $F(f; d_1, d_2, \lambda) = p$, where $f \ge 0$, $d_1 > 0$ is `dfn`, $\lambda
/// \ge 0$ is `nc`, $0 \le p \le 1$, and $F$ is the noncentral F distribution function [`ncfdtr`].
///
/// - For $f < 1$, [`ncfdtr`] can peak in `dfd`, so that there can be two roots, of which one is
///   returned.
///
/// # See also
/// - [`ncfdtr`]: cumulative distribution function of the noncentral F distribution
/// - [`ncfdtri`]: inverse of [`ncfdtr`] with respect to `f`
/// - [`ncfdtridfn`]: inverse of [`ncfdtr`] with respect to `dfn`
/// - [`ncfdtrinc`]: inverse of [`ncfdtr`] with respect to `nc`
/// - [`fdtridfd`]: inverse of [`fdtr`](crate::fdtr) with respect to `dfd`
#[must_use]
pub fn ncfdtridfd(dfn: f64, p: f64, nc: f64, f: f64) -> f64 {
    if !(dfn > 0.0 && (0.0..=1.0).contains(&p) && (0.0..=NC_MAX).contains(&nc) && is_pos_finite(f))
    {
        return f64::NAN;
    }
    limit_if_p_is_0_or_1(p, true).unwrap_or_else(|| {
        find_df_root(|dfd| fnc_residual(f, &Ncf::new(dfn, dfd, nc), p, &OnceCell::new()), true)
    })
}

/// Inverse of [`ncfdtr`] with respect to `dfn`
///
/// Corresponds to [`scipy.special.ncfdtridfn`][ncfdtridfn].
///
/// [ncfdtridfn]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ncfdtridfn.html
///
/// # Definition
///
/// The $d_1 > 0$ with $F(f; d_1, d_2, \lambda) = p$, where $f \ge 0$, $d_2 > 0$ is `dfd`, $\lambda
/// \ge 0$ is `nc`, $0 \le p \le 1$, and $F$ is the noncentral F distribution function [`ncfdtr`].
///
/// - [`ncfdtr`] need not be monotonic in `dfn`, so that there can be two roots, of which one is
///   returned.
///
/// # See also
/// - [`ncfdtr`]: cumulative distribution function of the noncentral F distribution
/// - [`ncfdtri`]: inverse of [`ncfdtr`] with respect to `f`
/// - [`ncfdtridfd`]: inverse of [`ncfdtr`] with respect to `dfd`
/// - [`ncfdtrinc`]: inverse of [`ncfdtr`] with respect to `nc`
#[must_use]
pub fn ncfdtridfn(p: f64, dfd: f64, nc: f64, f: f64) -> f64 {
    if !(dfd > 0.0 && (0.0..=1.0).contains(&p) && (0.0..=NC_MAX).contains(&nc) && is_pos_finite(f))
    {
        return f64::NAN;
    }
    // ncfdtr goes from exp(-nc/2) at dfn = 0 to chdtrc(dfd, dfd / f) at dfn = inf
    let increasing = crate::chdtrc(dfd, dfd / f) > (-nc / 2.0).exp();
    let func = |dfn| fnc_residual(f, &Ncf::new(dfn, dfd, nc), p, &OnceCell::new());
    limit_if_p_is_0_or_1(p, increasing).unwrap_or_else(|| find_df_root(func, increasing))
}

/// Inverse of [`ncfdtr`] with respect to `nc`
///
/// Corresponds to [`scipy.special.ncfdtrinc`][ncfdtrinc].
///
/// [ncfdtrinc]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ncfdtrinc.html
///
/// # Definition
///
/// The $\lambda \ge 0$ with $F(f; d_1, d_2, \lambda) = p$, where $f \ge 0$, $d_1 > 0$ is `dfn`,
/// $d_2 > 0$ is `dfd`, $0 \le p \le 1$, and $F$ is the noncentral F distribution function
/// [`ncfdtr`].
///
/// # See also
/// - [`ncfdtr`]: cumulative distribution function of the noncentral F distribution
/// - [`ncfdtri`]: inverse of [`ncfdtr`] with respect to `f`
/// - [`ncfdtridfd`]: inverse of [`ncfdtr`] with respect to `dfd`
/// - [`ncfdtridfn`]: inverse of [`ncfdtr`] with respect to `dfn`
#[must_use]
pub fn ncfdtrinc(dfn: f64, dfd: f64, p: f64, f: f64) -> f64 {
    if !(dfn > 0.0 && dfd > 0.0 && (0.0..=1.0).contains(&p) && is_pos_finite(f)) {
        return f64::NAN;
    }
    // the CDF decreases in nc
    limit_if_p_is_0_or_1(p, false).unwrap_or_else(|| {
        let first = OnceCell::new();
        let func = |nc| fnc_residual(f, &Ncf::new(dfn, dfd, nc), p, &first);
        find_positive_root(func, f64::MIN_POSITIVE, NC_MAX, false)
    })
}

/// Cumulative distribution function of the noncentral t distribution
///
/// Corresponds to [`scipy.special.nctdtr`][nctdtr]. It is slower, but also accurate where SciPy's
/// loses all digits or returns NaN, e.g. for `t < 0 < nc` or a large `nc`.
///
/// [nctdtr]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.nctdtr.html
///
/// # Definition
///
/// $$
/// F(t; \nu, \mu) = \frac{2^{1-\nu/2}}{\Gamma(\nu/2)} \int_0^\infty s^{\nu-1} e^{-s^2/2}
/// \Phi\left(\frac{t s}{\sqrt{\nu}} - \mu\right) \dd s,
/// $$
///
/// where $\nu > 0$ is `df`, $\mu$ is `nc`, and $\Phi$ is the standard normal distribution function
/// [`ndtr`](crate::ndtr).
///
/// # See also
/// - [`stdtr`](crate::stdtr): cumulative distribution function of Student's t distribution
/// - [`nctdtrit`]: inverse of [`nctdtr`] with respect to `t`
/// - [`nctdtridf`]: inverse of [`nctdtr`] with respect to `df`
/// - [`nctdtrinc`]: inverse of [`nctdtr`] with respect to `nc`
#[must_use]
pub fn nctdtr(df: f64, nc: f64, t: f64) -> f64 {
    if !(df > 0.0 && !nc.is_nan() && !t.is_nan()) {
        f64::NAN
    } else if t.is_infinite() {
        // the limits of SciPy, where infinite `t` goes before infinite `nc`
        if t > 0.0 { 1.0 } else { 0.0 }
    } else if nc.is_infinite() {
        f64::NAN
    } else if df.is_infinite() {
        crate::ndtr(t - nc)
    } else if t == 0.0 || 0.5 * df == 0.0 {
        // the `df -> 0` limit, also if `df / 2` underflows
        crate::ndtr(-nc)
    } else if nc == 0.0 && t.abs() <= 1.0 {
        // The beta power w^(df/2), w = df / (df + t^2), has relative condition number at most
        // t^2 / 2 in 1 - w. Unlike in SciPy, larger |t| keeps the quadrature for the lower tail.
        crate::stdtr(df, t)
    } else {
        // Unlike in SciPy, mixed signs use quadrature because Boost's series cancels
        // for `t < 0 < nc`, e.g. `nctdtr(10, 10, -1) = 2.6e-27`.
        if nc != 0.0 && t.is_sign_negative() == nc.is_sign_negative() {
            if let Some(p) = nct_series::<false>(df, nc, t) {
                return p.hi.min(1.0);
            }
        } else if let Some(p) = nct_mixed_quad(df, nc, t) {
            return p;
        }
        let p = nct_quad::<false>(t, df, nc);
        // For `t < 0 < nc` the normal argument is below `-nc`, so scaling cannot overflow.
        if p < f64::MIN_POSITIVE && t < 0.0 && nc > 0.0 {
            nct_quad::<true>(t, df, nc)
        } else {
            p
        }
    }
}

/// Exponential for normal probabilities that need only a few guard bits.
fn nct_exp(l: Dd) -> Dd {
    let (r, e) = split_exp(l, 0);
    if e < f64::MIN_EXP - 1 {
        Dd::ZERO
    } else {
        r.exp_reduced().ldexp(e)
    }
}

/// `1 / (a B(a, 1/2))` for the heavy tail.
fn nct_beta_norm(a: Dd) -> Option<Dd> {
    ln_abs_gamma_ratio_dd([a + 0.5], [Dd::new(0.5), a + 1.0]).map(Dd::exp)
}

/// `I_x(a, 1/2)` and its increment to `I_x(a, 3/2)` (DLMF 8.17.8 and 8.17.21).
fn nct_half_beta(df: f64, x: Dd, y: Dd, scale: Dd) -> Option<(Dd, Dd)> {
    const MAX_TERMS: u32 = 16 * f64::MANTISSA_DIGITS;
    const TOL: f64 = f64::EPSILON * SQRT_EPSILON / 16.0;
    let a = Dd::new(df / 2.0);
    let diff = scale * df;
    // Unlike in xsf, reflect if x > 7/8 and a y <= 1 or if x > 1/2 and I_x >= scale >= ε. In both
    // cases a y <= -ln(ε), so ratios are <= y + a y / j <= 3/4 once j >= -4 ln(ε).
    let reflect = x.hi > 0.875 && a.hi * y.hi <= 1.0 || x.hi > 0.5 && scale.hi >= f64::EPSILON;
    let (z, b, tol) = if reflect {
        // Once the reflected ratio is below 7/8 it stays there.
        (y, Dd::new(0.5), TOL / 8.0)
    } else {
        // When reflection would cancel, direct ratios stay below x. After n terms the relative tail
        // is at most x^n <= exp(-n y), and the absolute tail is at most the next term over y.
        if y.hi * f64::from(MAX_TERMS) < -TOL.ln() {
            return None;
        }
        (x, a, TOL * y.hi.min(0.125))
    };
    let mut term = Dd::ONE;
    let mut sum = Dd::ONE;
    for j in 1..=MAX_TERMS {
        let j = f64::from(j);
        term = (term * z * (a + (j - 0.5))).quick_div(b + j);
        sum = sum + term;
        if term.hi <= tol {
            break;
        }
    }
    let ix = if reflect {
        1.0 - diff * sum
    } else {
        scale * sum
    };
    Some((ix, diff))
}

/// 2/i for the half-integer recurrence steps in the search and final residual.
static NCT_INV: [Dd; Dd::RECIP_SMALL_MAX as usize + 1] = {
    let mut table = [Dd::ZERO; Dd::RECIP_SMALL_MAX as usize + 1];
    let mut i = 2;
    while i < table.len() {
        table[i] = Dd::recip_small(i as u32).mul_pwr2(2.0);
        i += 1;
    }
    table
};

// The first |t| for which t^2 overflows.
const NCT_LARGE_T: f64 = pow2(f64::MAX_EXP / 2);

/// Boost's even and odd beta mixtures for same-sign inputs and, when polishing, mixed signs.
/// Returns the CDF in double-double precision. [`nctdtr`] rounds and caps it at 1, while
/// [`nct_polish`] subtracts the target probability before rounding.
fn nct_series<const POLISH: bool>(df: f64, nc: f64, t: f64) -> Option<Dd> {
    nct_series_with_slope::<POLISH, false>(df, nc, t).map(|v| v.0)
}

/// Optionally accumulate `|t| F'(t)` for the same-sign upper series.
fn nct_series_with_slope<const POLISH: bool, const SLOPE: bool>(
    df: f64,
    nc: f64,
    t: f64,
) -> Option<(Dd, f64)> {
    const MAX_TERMS: usize = 256;
    const MAX_RATIO: f64 = 3.0 / 4.0;
    // The duplication remainder below is less than ε² from here on.
    const DUPLICATION_MIN: f64 = pow2(19);

    let a = df / 2.0;
    let lambda = (Dd::new(nc) * nc).mul_pwr2(0.5);
    // Unlike in SciPy/cdflib, scale both beta arguments by 1/t^2 before t^2 can overflow.
    let large = t.abs() >= NCT_LARGE_T;
    let (nu, t2) = if large {
        (Dd::new(df / t / t), Dd::ONE)
    } else {
        (Dd::new(df), Dd::new(t) * t)
    };
    let den = nu + t2;
    let x = nu.quick_div(den);
    // Unlike in SciPy, use forward recurrences and double-double accumulation for Boost's mixtures.
    // For small df the lower series converges slowly. Keep x and y complementary even if the
    // division residuals underflow, since subtracting the upper tail can lose digits.
    let heavy = POLISH || large || t > 0.0 && a <= 1.0 && x.hi <= 0.25;
    // At large a, subtracting x near one loses low bits in the reflected normalization sqrt(y).
    let y = if heavy && a < DUPLICATION_MIN {
        1.0 - x
    } else {
        t2.quick_div(den)
    };
    let lower = !heavy && t > 0.0 && t <= nc;
    // Unlike in SciPy/cdflib, use the upper series in double-double for the final residual even
    // with mixed signs. Allow enough steps to pass the Poisson peak up to exp(-λ) underflow.
    let max_terms = if POLISH {
        f64::MAX_EXP as usize
    } else {
        MAX_TERMS
    };
    let final_weight_ratio = lambda.hi / max_terms as f64;
    // Require a final Poisson ratio <= 1/4 for the CDF. Reject the lower series if even its bound
    // at the cap is too large.
    let max_ratio = if POLISH { MAX_RATIO } else { 0.25 };
    if !(final_weight_ratio <= max_ratio && a.is_normal() && y.hi.is_normal())
        || !large && !x.hi.is_normal()
        || (lower && y.hi * (1.0 + final_weight_ratio) > MAX_RATIO)
    {
        return None;
    }
    let half_t2 = t2.mul_pwr2(0.5);
    // Near x = 1, use a ln(x) = -(t^2/2)(1 - y/2 - y^2/6 + O(y^3)).
    let ln_xa = if large {
        // Unlike in SciPy/cdflib, keep x^a even when x itself underflows.
        (ln_dd(df) - ln_dd(t.abs()).mul_pwr2(2.0) - ln_dd(den)) * a
    } else if y.hi <= f64::EPSILON.sqrt() {
        -half_t2 + (half_t2 * y) * (0.5 + y.hi / 6.0)
    } else {
        ln_dd(x) * a
    };
    let exp = |l: Dd| if heavy { l.exp() } else { nct_exp(l) };
    let xa = exp(ln_xa);
    if !xa.hi.is_normal() {
        return None;
    }

    let even_weight = exp(-lambda);
    let signed_nc = if t < 0.0 { -nc } else { nc };
    let mut weights = (even_weight, even_weight * Dd::FRAC_2_PI.sqrt() * signed_nc);
    // Beta differences at j = 0, with b = 1/2 and b = 1.
    let ay = if large { y * a } else { half_t2 * x };
    let (even_diff, seed) = if heavy {
        // Unlike in xsf, use a fixed 1 / sqrt(π) and duplication at large a for the final residual.
        let norm = if POLISH {
            let a = Dd::new(a);
            let log_ratio = ln_abs_gamma_ratio_dd([a + 0.5], [a + 1.0])?;
            // Keep the range check above. Reflection amplifies cancellation in the log ratio. The
            // Stirling correction by duplication (DLMF 5.5.5) errs by less than ε² for a >= 2^19
            // (DLMF 5.11.1, 5.11(ii)).
            if a.hi >= DUPLICATION_MIN {
                let u = Dd::ONE / a;
                let corr = u * (u * u / 192.0 - 0.125);
                FRAC_1_SQRT_PI_DD * corr.exp() / a.sqrt()
            } else {
                log_ratio.exp() * FRAC_1_SQRT_PI_DD
            }
        } else {
            nct_beta_norm(Dd::new(a))?
        };
        let scale = xa * y.sqrt() * norm;
        let (seed, diff) = nct_half_beta(df, x, y, scale)?;
        (diff, Some(seed))
    } else {
        let norm = (2.0 / SQRT_PI) * (a / (a + 0.5)) * crate::pow_rising(a + 1.0, 0.5);
        (xa * (y.sqrt() * norm), None)
    };
    let mut diffs = (even_diff, xa * ay);
    // Accumulate weights in the lower tail and beta differences in the upper tail.
    let (mut sums, mut factors, mut sum) = if lower {
        (weights, diffs, Dd::new(2.0 * crate::ndtr(-nc)))
    } else {
        let central_beta = if let Some(seed) = seed {
            seed
        } else if ay.hi >= 1.0 {
            // incbd avoids cancellation near x = 1 and includes a factor y.
            let (fraction, cut_off) = incbd(a, 0.5, x.hi, y.hi);
            if cut_off {
                return None;
            }
            diffs.0 * (0.5 * (fraction / ay.hi))
        } else {
            Dd::new(2.0 * crate::stdtr(df, -t.abs()))
        };
        if !central_beta.hi.is_normal() {
            return None;
        }
        ((central_beta, xa), weights, Dd::ZERO)
    };

    let delta = ay - y;
    // Allow the heavy-tail subtraction to lose at most half the bits.
    let tol = (f64::EPSILON / 16.0) * if heavy { SQRT_EPSILON } else { 1.0 };
    let inv = |k: usize| {
        if POLISH && k >= NCT_INV.len() {
            Dd::new(2.0).quick_div(Dd::new(k as f64))
        } else {
            NCT_INV[k]
        }
    };
    let mut slope = 0.0;
    for i in 1..=max_terms {
        let j = i as f64;
        if SLOPE {
            // The omitted slope is at most df times the omitted probability.
            slope += (j - 0.5) * weights.0.hi * diffs.0.hi + j * weights.1.hi * diffs.1.hi;
        }
        let inv_j_half = inv(2 * i + 1);
        let term = Dd::dot([(sums.0, factors.0), (sums.1, factors.1)]);
        sum = sum + term;
        let even_diff_ratio = y + delta * inv_j_half;
        let odd_diff_ratio = y + delta * inv(2 * i + 2);
        // At ratio 3/4, the remainder is at most 3 times this term.
        // A term budget of ε/16 keeps the remainder below ε/4 of the sum.
        let size = if POLISH && signed_nc < 0.0 {
            sums.0.hi * factors.0.hi - sums.1.hi * factors.1.hi
        } else {
            term.hi
        };
        if size <= tol * sum.hi && sum.hi.is_normal() {
            // Beta differences have ratios monotone toward y. The upper beta CDF
            // can grow by at most max(1 + difference / CDF, beta_growth).
            let beta_growth = even_diff_ratio.hi.max(odd_diff_ratio.hi).max(y.hi);
            let weight_ratio = lambda.hi / j;
            let growth = if lower {
                beta_growth * (1.0 + weight_ratio)
            } else {
                let cdf_growth = 1.0 + (diffs.0.hi / sums.0.hi).max(diffs.1.hi / sums.1.hi);
                weight_ratio * beta_growth.max(cdf_growth)
            };
            if growth <= MAX_RATIO {
                let p = sum.mul_pwr2(0.5);
                return if t < 0.0 || lower {
                    Some((p, slope))
                } else {
                    let limit = if heavy { 1.0 - SQRT_EPSILON } else { 0.5 };
                    (p.hi <= limit).then(|| (1.0 - p, slope))
                };
            }
        }
        weights = (weights.0 * lambda * inv(2 * i), weights.1 * lambda * inv_j_half);
        let next_diffs = (diffs.0 * even_diff_ratio, diffs.1 * odd_diff_ratio);
        let (increment, next_factors) = if lower {
            (weights, next_diffs)
        } else {
            (diffs, weights)
        };
        sums = (sums.0 + increment.0, sums.1 + increment.1);
        (diffs, factors) = (next_diffs, next_factors);
    }
    None
}

// For X = max(0, Z + |nc|), Z standard normal, the heavy-tail probability is
// E[P(df/2, df X^2/(2t^2))], with P the regularized lower incomplete gamma.
/// Invert the heavy tail in the direction of the noncentrality when the first correction suffices.
fn nct_heavy_tail_quantile(df: f64, nc: f64, p: f64) -> Option<f64> {
    /// Heavy-tail range. The lower limit bounds amplification of the moment error by 1/df.
    const MIN_DF: f64 = pow2(-26);
    /// Above this range the tail is too light to amortize the moment calculation.
    const MAX_DF: f64 = 0.5;
    /// Cap the even and odd series for E[X^df], allowing twice nc^2 terms to reach the tail.
    const MAX_MOMENT_PAIRS: u32 = 256;
    /// Relative error budget for truncating the quantile after its first correction.
    const TRUNCATION_TOLERANCE: f64 = f64::EPSILON / 16.0;
    if !(MIN_DF..=MAX_DF).contains(&df) || nc * nc > f64::from(MAX_MOMENT_PAIRS) / 2.0 {
        return None;
    }
    let (tail, sign) = if nc <= 0.0 {
        (Dd::new(p), -1.0)
    } else {
        (1.0 - Dd::new(p), 1.0)
    };
    let nc_squared = Dd::new(nc) * nc;
    let half_df = Dd::new(0.5 * df);
    let mut even_weight = nct_beta_norm(half_df)?;
    let mut odd_weight = Dd::FRAC_2_PI.sqrt() * nc.abs();
    let (mut leading_moment, mut higher_moment) = (Dd::ZERO, 0.0);
    for pair in 0..MAX_MOMENT_PAIRS {
        // Expanding exp(|nc| x) leaves chi-square moments with df+k and df+k+1 degrees of freedom.
        let k = f64::from(2 * pair + 1);
        let weight = even_weight + odd_weight;
        leading_moment = leading_moment + weight;
        higher_moment += (df + k) * weight.hi + odd_weight.hi;
        if f64::from(pair) > nc_squared.hi && weight.hi <= EPSILON_SQ * leading_moment.hi {
            // Both weight ratios are now below 1/2. With r = df/t0^2 at the leading quantile t0,
            // the error in log(t) after the correction is bounded by (r (df+k+4))^2.
            let log_t0 = ln_dd(df).mul_pwr2(0.5)
                + (ln_dd(leading_moment) - ln_dd(tail.mul_pwr2(2.0)) - nc_squared.mul_pwr2(0.5))
                    / df;
            let r = df * (-2.0 * log_t0.hi).exp();
            if (r * (df + k + 4.0)).powi(2) <= TRUNCATION_TOLERANCE {
                let correction = r * higher_moment / (2.0 * (df + 2.0) * leading_moment.hi);
                return Some(sign * exp_rounded(log_t0 - correction));
            }
            break;
        }
        even_weight = even_weight * (Dd::new(df) + k) * nc_squared / (k * (k + 1.0));
        odd_weight = odd_weight * (Dd::new(df) + (k + 1.0)) * nc_squared / ((k + 1.0) * (k + 2.0));
    }
    None
}

/// One Newton step in t from a same-sign trial point.
fn nct_t_newton(df: f64, nc: f64, t: f64, p: f64) -> Option<f64> {
    let (cdf, slope) = nct_series_with_slope::<true, true>(df, nc, t)?;
    let step = (cdf - p).hi / slope;
    // |t² F''(t)| <= (1 + |nc|)². Limit amplification to half the bits and bound the quadratic
    // remainder by ε times the slope, even if |t| halves along the step.
    let limit = 0.5 * SQRT_EPSILON * slope.sqrt() / (1.0 + nc.abs());
    (slope >= SQRT_EPSILON && step.abs() <= limit).then(|| t - t.abs() * step)
}

/// Inverse of [`nctdtr`] with respect to `t`
///
/// Corresponds to [`scipy.special.nctdtrit`][nctdtrit]. It is slower, but also accurate where
/// SciPy's loses all digits or returns NaN, e.g. for a small `df` or a large `nc`.
///
/// [nctdtrit]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.nctdtrit.html
///
/// # Definition
///
/// The $t$ with
///
/// $$
/// F(t; \nu, \mu) = \frac{2^{1-\nu/2}}{\Gamma(\nu/2)} \int_0^\infty s^{\nu-1} e^{-s^2/2}
/// \Phi\left(\frac{t s}{\sqrt{\nu}} - \mu\right) \dd s = p,
/// $$
///
/// where $\nu > 0$ is `df`, $\mu$ is `nc`, $0 \le p \le 1$, and $\Phi$ is the standard normal
/// distribution function [`ndtr`](crate::ndtr).
///
/// # See also
/// - [`nctdtr`]: cumulative distribution function of the noncentral t distribution
/// - [`nctdtridf`]: inverse of [`nctdtr`] with respect to `df`
/// - [`nctdtrinc`]: inverse of [`nctdtr`] with respect to `nc`
/// - [`stdtri`](crate::stdtri): inverse of [`stdtr`](crate::stdtr) with respect to `x`
#[must_use]
pub fn nctdtrit(df: f64, nc: f64, p: f64) -> f64 {
    if !(df > 0.0 && nc.is_finite() && (0.0..=1.0).contains(&p)) {
        f64::NAN
    } else if df.is_infinite() || p == 0.0 || p == 1.0 {
        // Unlike in SciPy, -inf if `p = 0`, instead of inf
        nc + crate::ndtri(p)
    } else if p > 0.5 {
        // `F(t; nc) = 1 - F(-t; -nc)`, since `1 - p` is exact, but not `nctdtr` near 1
        -nctdtrit(df, -nc, 1.0 - p)
    } else if let Some(quantile) = nct_heavy_tail_quantile(df, nc, p) {
        // Unlike in SciPy, invert the heavy tail directly.
        quantile
    } else {
        // Unlike in SciPy, search in `asinh(t)`, as the tails can be as heavy as `|t|^-df`.
        let x0 = (nc + crate::ndtri(p)).asinh();
        // Unlike in SciPy, use cumtnc away from the root if the first unit step stays on nc's side
        // of zero. Check the sign again as the bracket expands. Require a nonzero Poisson mode and
        // λ/256 <= 1/4 as in nct_series. Require p >= SF_SWITCH, and limit amplification by df or
        // 1/df to half the bits.
        let coarse = p >= SF_SWITCH
            && (1.0..=64.0).contains(&(0.5 * nc * nc))
            && (SQRT_EPSILON..=SQRT_EPSILON.recip()).contains(&df)
            && x0 * nc.signum() > 1.0;
        let root = Cell::new(None);
        let func = |x: f64| {
            let t = x.sinh();
            if coarse && t * nc > 0.0 {
                let residual = cumtnc(t, df, nc) - p;
                // Recompute with the accurate CDF when the absolute residual is small.
                if residual.abs() > SQRT_EPSILON {
                    return residual;
                }
                // Unlike in xsf, try Newton halfway in bits from √ε to ε. Only the double-double
                // residual and the local slope decide whether to stop.
                if residual.abs() <= SQRT_EPSILON * SQRT_EPSILON.sqrt()
                    && let Some(t) = nct_t_newton(df, nc, t, p)
                {
                    root.set(Some(t));
                    return 0.0;
                }
            }
            nctdtr(df, nc, t) - p
        };
        // Allow an absolute error of ε, as the rounding of `nctdtr` can jump at `t = 0`.
        let x = nct_root(func, x0, f64::MAX.asinh(), true, f64::EPSILON);
        root.get()
            .unwrap_or_else(|| nct_polish(x.sinh(), p, |t| (df, nc, t)))
    }
}

// 1 / sqrt(π) and 1 / sqrt(2 π)
const FRAC_1_SQRT_PI_DD: Dd = dd(FRAC_1_SQRT_PI, 7.667_729_806_582_94e-18);
const FRAC_1_SQRT_TAU: Dd = dd(0.5 * SQRT_FRAC_2_PI, -2.492_327_202_277_73e-17);

/// CDF of the noncentral t distribution for same-sign inputs.
fn cumtnc(t: f64, df: f64, pnonc: f64) -> f64 {
    if nct_long_tail(t, pnonc) {
        cumtnc_sum::<true>(t, df, pnonc)
    } else {
        cumtnc_sum::<false>(t, df, pnonc)
    }
}

/// At λ > -2 ln ε the Gaussian envelope at index zero is below ε of its peak.
fn nct_long_tail(t: f64, nc: f64) -> bool {
    t < 0.0 && nc < 0.0 && 0.5 * nc * nc > -2.0 * LN_EPSILON
}

/// Sum both sides of the Poisson mode, retaining the low parts throughout for long upper tails.
///
/// It sums the series for the upper tail on p. 532 of Johnson, Kotz and Balakrishnan, Continuous
/// Univariate Distributions, Vol. 2, 2nd ed. (1995), forward and backward from the term with the
/// largest Poisson weight.
///
/// Unlike in SciPy, and as in [`cumfnc`],
/// - the series is summed to machine precision, instead of to a relative tolerance of `1e-7`,
/// - `t` and `nc` are treated as 0 below `eps` and `1e-102` instead of `1e-10`, and the shortcuts
///   for `B(2 cent)` and `B(2 cent + 1)` near 0 or 1 are dropped, since they cut off the sum at
///   `1e-10`, or lose the terms below `cent`,
/// - the Poisson weights are computed from `λ` with its low part, as products if `cent < 13`, and
///   else by Stirling's formula, and `ln(1 - x)` with `ln_1p`,
/// - each beta term shares its power `x^a y^b / B(a, b)` with its increment in [`nct_beta_start`],
///   since their rounding is amplified where the recurrences cancel,
/// - the beta terms are rescaled by powers of 2 if the central ones underflow,
/// - `cumt`, `cumnor` and `bratio` are replaced by [`stdtr`](crate::stdtr), [`ndtr`](crate::ndtr)
///   and `betainc_xy`.
///
/// Unlike in SciPy, the lower tail for `t > 0` and `nc > 0` is summed from the complements of
/// `B(j)` if it is the smaller tail, instead of as 1 minus the upper tail. As in SciPy, the series
/// can cancel if `nc` and `t` have opposite signs.
fn cumtnc_sum<const WIDE: bool>(t: f64, df: f64, pnonc: f64) -> f64 {
    let tiny = f64::EPSILON;

    // Unlike in SciPy/cdflib, delegate to nctdtr when t^2 overflows. Its series scales the beta
    // arguments and evaluates the power from logarithms.
    if t.abs() >= NCT_LARGE_T {
        return nctdtr(df, pnonc, t);
    }

    // the weights below, `~lambda^1.5` if `lambda = nc^2 / 2 < 1`, are subnormal if `|nc| < 1e-102`
    if pnonc.abs() < 1e-102 {
        return crate::stdtr(df, t);
    }
    let qrevs = t < 0.0;
    let tt = t.abs();
    let dpnonc = if qrevs { -pnonc } else { pnonc };
    let t2 = tt * tt;
    // t is effectively 0, also if 1 - x underflows
    if tt <= tiny || t2 / df == 0.0 {
        return crate::ndtr(-pnonc);
    }

    // Unlike in SciPy/cdflib, keep the low parts of λ, x and 1 - x for the starts and recurrences.
    let lmbda_dd = (Dd::new(dpnonc) * dpnonc).mul_pwr2(0.5);
    let lmbda = lmbda_dd.hi;
    let lmbda_lo = lmbda_dd.lo / lmbda;
    let t2_dd = Dd::new(tt) * tt;
    let den = t2_dd + df;
    let (x_dd, omx_dd) = if den.hi.is_finite() {
        (Dd::new(df).quick_div(den), t2_dd.quick_div(den))
    } else {
        // Unlike in SciPy/cdflib, scale by df if only the sum overflows.
        let r = t2 / df;
        (Dd::new(1.0 / (1.0 + r)), Dd::new(r / (1.0 + r)))
    };
    let (x, omx) = (x_dd.hi, omx_dd.hi);

    // Case : i = lambda. Unlike in SciPy/cdflib, also `cent = 0` if λ < 1, the mode of the Poisson
    // weights.
    let cent = lmbda.floor();
    // Compute d=T(2i) and e=t(2i+1), offset by exp(-lambda): λ^k exp(-λ) / Γ(k + 1) for k = cent
    // and cent + 1/2. Unlike in SciPy/cdflib, with the low part of λ and without rounding a large
    // exponent, as all terms share their rounding.
    let (dcent, mut ecent) = if cent < LGAM_STIRLING_MIN {
        // exp(-λ) λ^cent divided by cent!, and times sqrt(λ / π) by Γ(cent + 3/2) / sqrt(π) = (1/2)
        // (3/2) ... (cent + 1/2)
        let exp = (-lmbda).exp();
        let mut power = Dd::new(exp) - exp * lmbda_dd.lo;
        let (mut factorial, mut half) = (1.0, 0.5);
        for j in 1..=cent as u32 {
            power = power * lmbda_dd;
            factorial *= f64::from(j);
            half *= f64::from(j) + 0.5;
        }
        let e = (power * FRAC_1_SQRT_PI_DD * lmbda_dd.quick_sqrt()).quick_div(Dd::new(half));
        (power.quick_div(Dd::new(factorial)), e)
    } else {
        // exp(k log1pmx(δ / k) - corr(k)) / sqrt(2 π k) with δ = λ - k, by Stirling's formula (DLMF
        // 5.11.1), where the exponent is small, so that `1 + expm1` keeps its digits
        let poisson_weight = |k: f64| {
            let delta = (lmbda - k) + lmbda_dd.lo;
            let e = k * crate::log1pmx(delta / k) - lgam_stirling_corr(k);
            ((Dd::ONE + e.exp_m1()) * FRAC_1_SQRT_TAU).quick_div(Dd::new(k).quick_sqrt())
        };
        (poisson_weight(cent), poisson_weight(cent + 0.5))
    };
    if dpnonc < 0.0 {
        ecent = -ecent;
    }
    // Compute bcent=B(2*cent) and bbcent=B(2*cent+1), with their complements, and s(cent) =
    // B(2*(cent+1)) - B(2*cent) and ss(cent) = B(2*cent+3) - B(2*cent+1). Unlike in SciPy/cdflib,
    // each pair shares one power, with `betainc` and `lbeta` only if that fails.
    let a = 0.5 * df;
    // Skip the lower sum if the chi-square Chernoff bound puts the upper tail below 1/2:
    //   P(W < 1/2) + P(Z > 2) <= (exp(3/4) / 4)^(df/2) + Φ(-2) < 1/2 for df >= 3.
    let lower = !qrevs && dpnonc > 0.0 && !(df >= 3.0 && tt >= 2.0 * (dpnonc + 2.0));
    let corr_a = OnceCell::new();
    let beta = |b| nct_beta_start(a, b, x_dd, omx_dd, &corr_a);
    let starts = beta(cent + 0.5).and_then(|s| Some((s, beta(cent + 1.0)?)));
    let ((bcent, ccent, scent), (bbcent, cccent, sscent), scale_cent) = if let Some((s, ss)) =
        starts
    {
        (s, ss, 0)
    } else {
        // Unlike in SciPy/cdflib, avoid subtracting the upper tail from one if the central
        // complements underflow on the lower side of the mean.
        if lower && t2 < 2.0 * cent {
            return nctdtr(df, pnonc, t);
        }
        // If they underflow, the terms are carried as multiples of `2^scale`, since the later ones
        // can still be significant. The complements are left out (NaN).
        let (lnx, lnomx) = if x > 0.5 {
            ((-omx).ln_1p(), omx.ln())
        } else {
            (x.ln(), (-x).ln_1p())
        };
        let (bcent, scale_b) = betainc_scaled(a, cent + 0.5, x, omx, lnx, lnomx);
        let (bbcent, scale_bb) = betainc_scaled(a, cent + 1.0, x, omx, lnx, lnomx);
        let scale = scale_b.max(scale_bb);
        let s =
            |b: f64| (-lbeta(a, b) - b.ln() + a * lnx + b * lnomx - f64::from(scale) * LN_2).exp();
        let bcent = ldexp_f64(bcent, scale_b - scale);
        let bbcent = ldexp_f64(bbcent, scale_bb - scale);
        ((bcent, f64::NAN, s(cent + 0.5)), (bbcent, f64::NAN, s(cent + 1.0)), scale)
    };
    let mut scale = scale_cent;

    // First term in ccum is D*B + E*BB, and in lcum D*(1-B) + E*(1-BB), which is only summed (not
    // NaN) if its terms are positive
    let mut ccum = dcent.hi * bcent + ecent.hi * bbcent;
    let lcent = if lower {
        dcent.hi * ccent + ecent.hi * cccent
    } else {
        f64::NAN
    };
    let mut lcum = lcent;
    // Unlike in SciPy/cdflib, keep the rounding errors of both sums in `ccum_lo` and `lcum_lo`.
    let mut ccum_lo = 0.0;
    let mut lcum_lo = 0.0;
    let add = |sum: &mut f64, lo: &mut f64, term: f64| {
        let (s, e) = two_sum(*sum, term);
        *sum = s;
        *lo += e;
    };
    // Unlike in SciPy/cdflib, advance (df + 2i - 1) y and (df + 2i) y by addition with their low
    // parts. Rounding df + 2i in the same direction at each step biases the tails.
    let start = (Dd::new(df) + 2.0 * cent) * omx_dd;
    let step = omx_dd.mul_pwr2(2.0);
    let advance = |a: &mut Dd, b: Dd| {
        let (hi, lo) = two_sum(a.hi, b.hi);
        a.lo += lo + b.lo;
        a.hi = hi;
    };
    let mut m = start + omx_dd;
    let mut mm = start + step;
    // The common correction to both Poisson weights after j steps is (1 + λ_lo / λ)^j, except if
    // WIDE, where `d` and `e` already carry λ_lo.
    let weight = |term: f64, j: f64| {
        if WIDE {
            term
        } else {
            term + term * (j * lmbda_lo)
        }
    };
    // Sum forward. If nc < 0, the sum can cancel to 0 or below, and terms that are NaN end it too.
    let mut xi = cent + 1.0;
    let mut d = dcent;
    let mut e = ecent;
    let mut b = Dd::new(bcent);
    let mut c = ccent;
    let mut s = Dd::new(scent);
    let mut bb = Dd::new(bbcent);
    let mut cc = cccent;
    let mut ss = Dd::new(sscent);
    // Unlike in SciPy/cdflib, budget for sqrt(λ) terms per standard deviation in long tails.
    let tol = if WIDE {
        f64::EPSILON / cent.sqrt()
    } else {
        f64::EPSILON
    };
    let significant = |term: f64, sum: f64| term.abs() > tol * sum.abs();
    let mut prev = lcent;
    let mut add_lower_and_continue = |upper: bool, term: f64, xi: f64, prev: &mut f64| {
        if lower {
            let term = weight(term, xi - cent);
            add(&mut lcum, &mut lcum_lo, term);
            // Unlike in SciPy/cdflib, estimate the omitted lower tail from the last term ratio r.
            // For decreasing ratios below 1 the remaining sum is at most term * r / (1 - r).
            let last = mem::replace(prev, term);
            upper || significant(term, lcum) || {
                let r = term / last;
                term * r > tol * lcum * (1.0 - r)
            }
        } else {
            upper
        }
    };
    loop {
        rescale(
            (b.hi + s.hi).max(bb.hi + ss.hi),
            1.0,
            1.0,
            &mut scale,
            &mut [
                &mut b.hi,
                &mut bb.hi,
                &mut s.hi,
                &mut ss.hi,
                &mut b.lo,
                &mut bb.lo,
                &mut s.lo,
                &mut ss.lo,
                &mut ccum,
                &mut ccum_lo,
            ],
        );
        c -= s.hi;
        cc -= ss.hi;
        if WIDE {
            b = b + s;
            bb = bb + ss;
            d = (d * lmbda_dd).quick_div(Dd::new(xi));
            e = (e * lmbda_dd).quick_div(Dd::new(xi + 0.5));
        } else {
            b.hi += s.hi;
            bb.hi += ss.hi;
            d.hi *= lmbda / xi;
            e.hi *= lmbda / (xi + 0.5);
        }
        let term = weight(d.hi * b.hi + e.hi * bb.hi, xi - cent);
        add(&mut ccum, &mut ccum_lo, term);
        let upper = significant(term, ccum);
        // if scaled, not past the underflow of the Poisson weights, which would get stuck at a
        // subnormal, while `b` and `bb` grow
        if !add_lower_and_continue(upper, d.hi * c + e.hi * cc, xi, &mut prev)
            || scale < 0 && d.hi < f64::MIN_POSITIVE && e.hi.abs() < f64::MIN_POSITIVE
        {
            break;
        }
        if WIDE {
            s = (m * s).quick_div(Dd::new(2.0 * xi + 1.0));
            ss = (mm * ss).quick_div(Dd::new(2.0 * xi + 2.0));
        } else {
            s.hi *= (m.hi + m.lo) / (2.0 * xi + 1.0);
            ss.hi *= (mm.hi + mm.lo) / (2.0 * xi + 2.0);
        }
        advance(&mut m, step);
        advance(&mut mm, step);
        xi += 1.0;
    }
    // Sum Backward
    prev = lcent;
    xi = cent;
    m = start - omx_dd;
    mm = start;
    d = dcent;
    e = ecent;
    let shift = scale_cent - scale;
    b = Dd::new(ldexp_f64(bcent, shift));
    bb = Dd::new(ldexp_f64(bbcent, shift));
    c = ccent;
    cc = cccent;
    s = Dd::new(ldexp_f64(scent, shift));
    ss = Dd::new(ldexp_f64(sscent, shift));
    // Unlike in SciPy/cdflib, use corrected division for s and ss and multiply before dividing d
    // and e when the lower tail is dominated by indices more than one standard deviation (of the
    // difference of the Poisson and chi-square factors) below the Poisson peak.
    let lower_tail = lower && cent - 0.5 * t2 > (cent * (1.0 + cent / a)).sqrt();
    while xi >= 0.5 {
        if WIDE {
            s = (s * (2.0 * xi + 1.0)).quick_div(m);
            ss = (ss * (2.0 * xi + 2.0)).quick_div(mm);
            d = (d * xi).quick_div(lmbda_dd);
            e = (e * (xi + 0.5)).quick_div(lmbda_dd);
            b = b - s;
            bb = bb - ss;
        } else {
            if !lower_tail {
                s.hi *= (2.0 * xi + 1.0) / (m.hi + m.lo);
                ss.hi *= (2.0 * xi + 2.0) / (mm.hi + mm.lo);
                d.hi *= xi / lmbda;
                e.hi *= (xi + 0.5) / lmbda;
            } else {
                s.hi = (s * (2.0 * xi + 1.0)).quick_div(m).hi;
                ss.hi = (ss * (2.0 * xi + 2.0)).quick_div(mm).hi;
                d.hi = d.hi * xi / lmbda;
                e.hi = e.hi * (xi + 0.5) / lmbda;
            }
            b.hi -= s.hi;
            bb.hi -= ss.hi;
        }
        advance(&mut m, -step);
        advance(&mut mm, -step);
        c += s.hi;
        cc += ss.hi;
        xi -= 1.0;
        let term = weight(d.hi * b.hi + e.hi * bb.hi, xi - cent);
        add(&mut ccum, &mut ccum_lo, term);
        let upper = significant(term, ccum);
        if !add_lower_and_continue(upper, d.hi * c + e.hi * cc, xi, &mut prev) {
            break;
        }
    }
    // Due to roundoff error the answer may not lie between zero and one
    // Force it to do so
    let ccum = ldexp_f64(0.5 * (ccum + ccum_lo), scale).clamp(0.0, 1.0);
    if qrevs {
        ccum
    } else if !lower {
        1.0 - ccum
    } else {
        // Unlike in SciPy/cdflib, sum the smaller lower tail directly, as `1 - ccum` loses its
        // digits. Since the odd weights sum to `1 - 2 ndtr(-nc)`, add `ndtr(-nc)` to `lcum / 2`.
        let lower = crate::ndtr(-pnonc) + 0.5 * (lcum + lcum_lo);
        if lower < ccum { lower } else { 1.0 - ccum }
    }
}

/// `(I_x(a, b), 1 - I_x(a, b), s)` with `s = x^a y^b / (b B(a, b))` and `y = 1 - x`, if both are
/// normal and the continued fraction converges
///
/// Write c = a + b, λ = a y - b x. As in `incbet_lnpow_d`, Stirling's formula gives
///
/// ```text
/// x^a y^b / B(a, b) = sqrt(a b / (2 π c)) exp(a log1pmx(-λ / a) + b log1pmx(λ / b)
///                                            + corr(c) - corr(a) - corr(b)).
/// ```
///
/// Keep the low part through the final divisions so the two starts agree where they cancel.
fn nct_beta_start(a: f64, b: f64, x: Dd, y: Dd, corr_a: &OnceCell<f64>) -> Option<(f64, f64, f64)> {
    let pseries = a < 1.0 && incbet_use_pseries(b, x.hi);
    let bfrac = |a, b, x, y, lambda| {
        let (w, cutoff) = incbet_bfrac::<false>(a, b, x, y, lambda, incbet_maxiter(a, b, x))?;
        (!cutoff).then_some(w)
    };
    // Unlike in SciPy/cdflib, use I_x(a, 1) = x^a and up to two recurrence steps (DLMF 8.17.1 and
    // 8.17.21). Correct the power to first order when (a eps)^2 <= eps.
    if (b == 1.0 || b == 2.0 || b == 3.0) && a * f64::EPSILON <= SQRT_EPSILON {
        let p = x.hi.powf(a);
        let ix = Dd::new(p) + p * (a * (x.lo / x.hi));
        if b == 1.0 {
            let ix = ix.hi;
            let s = a * y.hi * ix;
            let cx = if ix > 0.5 {
                let ln_x = if x.hi <= 0.5 {
                    x.hi.ln()
                } else {
                    (-y.hi).ln_1p()
                };
                -(a * ln_x).exp_m1()
            } else {
                1.0 - ix
            };
            return (s.is_normal() && ix.is_normal() && cx.is_normal()).then_some((ix, cx, s));
        }
        if p.is_normal() {
            let s = ix * y * a;
            let s2 = (s * y * (Dd::new(a) + 1.0)).mul_pwr2(0.5);
            let (ix, step) = if b == 2.0 {
                (ix + s, s2.hi)
            } else {
                (ix + s + s2, s2.hi * y.hi * (a + 2.0) / 3.0)
            };
            // Keep the low parts through the subtraction. For p = m 2^e, half an ulp of p gives a
            // relative error eps / (4 m). Fall back if that would cost more than 2 eps in cx.
            let cx = (Dd::ONE - ix).hi;
            let (m, _) = frexp_f64(p);
            if ix.hi <= 8.0 * m * cx {
                return Some((ix.hi, cx, step));
            }
            // Above the mean, reuse the increment as the prefactor of the fraction for I_y(b, a)
            // when no series fallback applies on cutoff.
            let lambda = (x * b - y * a).hi;
            if lambda > 0.0 && !pseries && step.is_normal() {
                let w = bfrac(b, a, y.hi, x.hi, lambda)?;
                let cx = step * w;
                return Some((1.0 - cx, cx, step));
            }
        }
    }
    // Recover the power from the same series when the complement is small (DLMF 8.17.7).
    if a <= INCBET_PSERIES_COMPL_MAX && pseries {
        let (c, series) = incbet_pseries_compl_with_sum(a, b, x.hi);
        if c <= 0.5 {
            let power = (1.0 - c) * a * (b * (-x.hi).ln_1p()).exp() / (1.0 + a * series);
            return (power.is_normal() && c.is_normal()).then_some((1.0 - c, c, power / b));
        }
    }
    let lambda = y * a - x * b;
    let below_mean = lambda.hi >= 0.0;
    // Unlike in SciPy/cdflib, form both powers relative to the beta mean. For large deviations,
    // compute 1 + d/p directly as u (a + b)/p to avoid cancellation.
    let sum = Dd::new(a) + b;
    let deviance = |p: f64, u: Dd, d: Dd| {
        if d.hi.abs() <= INCBET_DEVIANCE_CUTOFF * p {
            incbet_deviance(p, d)
        } else {
            ln_dd_series::<2>((u * sum).quick_div(Dd::new(p))) * p - d
        }
    };
    let corr = lgam_stirling_corr_fit(sum.hi)
        - corr_a.get_or_init(|| lgam_stirling_corr_fit(a))
        - lgam_stirling_corr_fit(b);
    let norm = (Dd::new(a).quick_div(sum) * Dd::new(b)).quick_sqrt() * FRAC_1_SQRT_TAU;
    // Use the two powers directly when the low parts enter only to first order. Either power can
    // underflow even if their product is normal. In that case combine the logs first.
    let product = || {
        if a.max(b) * f64::EPSILON > SQRT_EPSILON {
            return None;
        }
        let u = (x * sum).quick_div(Dd::new(a));
        let v = (y * sum).quick_div(Dd::new(b));
        let du = a * (u.lo / u.hi) + b * (v.lo / v.hi);
        let (ua, vb) = (u.hi.powf(a), v.hi.powf(b));
        if !ua.is_normal() || !vb.is_normal() || !(ua * vb).is_normal() {
            return None;
        }
        Some(norm * (Dd::ONE + (corr + du).exp_m1()) * (Dd::new(ua) * Dd::new(vb)))
    };
    let power = product().unwrap_or_else(|| {
        let l = deviance(a, x, -lambda) + deviance(b, y, lambda) + corr;
        let exp = l.hi.exp();
        norm * dd(exp, exp * l.lo)
    });
    let (x, y) = (x.hi, y.hi);
    // I_x(a, b) = x^a y^b / (a B(a, b)) w (DLMF 8.17.8), or its complement as I_y(b, a), whichever
    // has its variable below the mean, by the continued fraction of TOMS 708. For a < 1 near the
    // mean this can converge slowly, so use the power series where it applies below the mean. Above
    // the mean compute the complement directly to avoid cancellation in `1 - I_x`.
    let series = || {
        let series = incbet_pseries_sum(a, b, x);
        let ix =
            (power.quick_div(Dd::new(a)) * (Dd::ONE + a * series)).hi * (-b * (-x).ln_1p()).exp();
        (ix, 1.0 - ix)
    };
    let fraction = || {
        let (a, b, x, y, lambda) = if below_mean {
            (a, b, x, y, lambda.hi)
        } else {
            (b, a, y, x, -lambda.hi)
        };
        let w = bfrac(a, b, x, y, lambda)?;
        let tail = (power * w).quick_div(Dd::new(a)).hi;
        Some(if below_mean {
            (tail, 1.0 - tail)
        } else {
            (1.0 - tail, tail)
        })
    };
    // Fall back to the series, then to `betainc_scaled`, if the continued fraction is cut off.
    let (ix, cx) = if pseries && below_mean {
        series()
    } else {
        fraction().or_else(|| pseries.then(series))?
    };
    (power.hi.is_normal() && ix >= f64::MIN_POSITIVE && cx >= f64::MIN_POSITIVE).then_some((
        ix,
        cx,
        power.quick_div(Dd::new(b)).hi,
    ))
}

// Gil, Segura and Temme (arXiv:2306.06681), Eq. 3.11, with u = √(y * τ). The lower tail is
// exp(-λ)/π times the integral of exp(-λ*u^2) / ((1+r+r/u^2)^a * (1+u^2)).
fn nct_mixed_quad(df: f64, nc: f64, t: f64) -> Option<f64> {
    let n = nc.abs();
    // log(1+r) >= log(2)*min(r,1), so the lower tail is at most exp(-bound/2)/2.
    let bound = n * n + LN_2 * df.min(t * t);
    if nc < 0.0 && bound >= 2.0 * f64::from(f64::MANTISSA_DIGITS) * LN_2 {
        return Some(1.0);
    }
    // The central case and tails outside these measured ranges use nct_quad.
    if !(0.001..=1e5).contains(&df)
        || !(0.0625..=32.0).contains(&n)
        || !(1e-4..=100.0).contains(&t.abs())
    {
        return None;
    }

    let a = df / 2.0;
    let r = (Dd::new(t) * t).quick_div(Dd::new(df));
    let lambda = (Dd::new(n) * n).mul_pwr2(0.5);
    let y = r.hi / (1.0 + r.hi);
    let q = a * y / lambda.hi;
    // Factor out the exponential at its maximum, u^2 = h.
    let h = 2.0 * q / (y + (y * y + 4.0 * q).sqrt());
    let beta = lambda * h;
    let den = r + (r + 1.0) * h;
    // The f64 tail of ln starts below 2^-32, before scaling by a <= 50000.
    let shift = lambda + beta + a * ln_dd_series::<3>(den.quick_div(Dd::new(h)));
    let k = r.quick_div(den).hi;
    let integral = nct_mixed_trapezoid(a, y, lambda.hi, h, k, beta.hi);
    let p = nct_exp(-shift) * (integral * Dd::FRAC_2_PI.mul_pwr2(0.5));
    p.hi.is_normal()
        .then(|| if nc < 0.0 { (1.0 - p).hi } else { p.hi })
}

// The trapezoidal rule in x = ln(u/√h). With v = u^2 = h*e^(2x), ρ = r/(1+r) and ζ = ρ/v, the
// integrand is proportional to F(x) = u * (1+ζ)^-a * exp(-λ*v) / (1+v), which is log-concave.
fn nct_mixed_trapezoid(a: f64, rho: f64, lambda: f64, h: f64, k: f64, beta: f64) -> Dd {
    // the error budget of each truncated side, relative to the integral
    const TRUNCATION: f64 = f64::EPSILON / 8.0;
    const CACHED: usize = 32; // enough for most sides
    let step = nct_mixed_step(a, rho, lambda, h, beta);
    // Sum the left side from a Taylor series once its radius R = v/NCT_TAYLOR_RATIO is at most
    // half of min(ρ, 1, 1/λ).
    let v_tail = 0.5 * NCT_TAYLOR_RATIO * rho.min(1.0).min(1.0 / lambda);
    let s = h.sqrt();
    // Reuse exp(±2x) - 1 on the left without changing the stopping tests.
    let mut cache = [None; CACHED];
    let f0 = s / (1.0 + h);
    let mut sum = Dd::new(f0);
    for dir in [1.0, -1.0] {
        let mut prev = f0;
        for j in 1_u32.. {
            let x = dir * f64::from(j) * step;
            let offsets = || {
                let g = (2.0 * x.abs()).exp_m1();
                (g, -g / (1.0 + g))
            };
            let (g, inv) = match cache.get_mut(j as usize - 1) {
                Some(pair) => *pair.get_or_insert_with(offsets),
                None => offsets(),
            };
            let (e, m, v) = if x < 0.0 {
                (inv, g, h / (1.0 + g))
            } else {
                (g, inv, h * (1.0 + g))
            };
            let f = (x + (-a).mul_add((k * m).ln_1p(), -beta * e)).exp() * (s / (1.0 + v));
            sum = sum + f;
            // As F is log-concave, the remaining nodes decrease at least as fast as f / prev
            // (negated, so that NaN also stops).
            if !(f >= prev || f * f > TRUNCATION * sum.hi * (prev - f)) {
                break;
            }
            if dir < 0.0 && v <= v_tail {
                sum =
                    sum + f * nct_mixed_left_tail(a, rho, lambda, step, v, TRUNCATION * sum.hi / f);
                break;
            }
            prev = f;
        }
    }
    sum * step
}

// A step with a trapezoidal error of at most ε/4 of the integral: for d < π/4, the error is at most
// 2/expm1(2πd/step) times the largest L1 norm of F on x + iy, |y| < d (Trefethen and Weideman 2014,
// Theorem 5.1). Both bounds of that norm, relative to the integral, use
// |1+v*e^(2iy)| >= (1+v)*cos(y), |exp(-λ*u^2)| = exp(-λ*v) * exp(λ*(1 - cos(2y))*v), and
// 2(λ-c) E[v] <= 1 + 2a E[ζ/(1+ζ)] under F*exp(c*v), from integrating by parts.
fn nct_mixed_step(a: f64, rho: f64, lambda: f64, h: f64, beta: f64) -> f64 {
    const TOLERANCE: f64 = f64::EPSILON / 4.0;
    // ln(2/TOLERANCE)
    const LN_RATIO: f64 = (f64::MANTISSA_DIGITS + 2) as f64 * LN_2;
    // Split where aζ = K = 2λh + 4, as aζ/(1+ζ) = λh at x = 0. K >= 4 keeps the decay rates
    // left of the split positive.
    const SPLIT_OFFSET: f64 = 4.0;
    // For a norm bound exp(c*d^2), the step 2πd / (c*d^2 + LN_RATIO) is largest at
    // tan(2d) ~ 2d = 2*sqrt(LN_RATIO/c), and d stays below π/4.
    let strip = |c: f64| {
        let tan_2d_sq = 4.0 * LN_RATIO / c;
        let cos_2d = (1.0 + tan_2d_sq).sqrt().recip();
        (0.5 * tan_2d_sq.sqrt().atan(), cos_2d, (0.5 + 0.5 * cos_2d).sqrt())
    };
    let step = |d: f64, ln_norm: f64| 2.0 * PI * d / (2.0 * ln_norm.exp() / TOLERANCE).ln_1p();
    // With |1+ζ*e^(-2iy)| >= (1+ζ)*cos(y) and a E[ζ/(1+ζ)] <= a, the norm is at most
    // cos(d)^-(a+1) * cos(2d)^-(a+1/2), about exp((5a+3)/2 * d^2).
    let (d, cos_2d, cos_d) = strip(2.5 * a + 1.5);
    let global = step(d, -(a + 1.0) * cos_d.ln() - (a + 0.5) * cos_2d.ln());

    // Split at x0 < 0, where ζ0 = K/a <= 1. Right of x0, |1+ζ*e^(-2iy)|^-a <= (1+ζ)^-a * exp(2Kτ),
    // τ = tan(d)^2, and a E[ζ/(1+ζ)] <= K + left_mean. Left of x0, the bounds decay geometrically
    // from F(x0), which log-concavity bounds by the integral (see `left_peak`).
    let zeta_h = rho / h;
    let big_k = 2.0 * beta + SPLIT_OFFSET;
    let zeta0 = big_k / a;
    if !(zeta_h < zeta0 && zeta0 <= 1.0) {
        return global;
    }
    // about exp((4K+3/2) * d^2)
    let (d, cos_2d, cos_d) = strip(4.0 * big_k + 1.5);
    let tau = (1.0 - cos_2d) / (1.0 + cos_2d);
    let x0 = 0.5 * (zeta_h / zeta0).ln();
    let v0 = rho / zeta0;
    // ln(F(0)/F(x0))
    let ln_r = -x0 + a * (zeta0.ln_1p() - zeta_h.ln_1p())
        - lambda * (h - v0)
        - ((1.0 + h) / (1.0 + v0)).ln();
    // F(x0) * exp(λ*v0) relative to the integral, which is at least |x0| times the logarithmic
    // mean of F(x0) and F(0)
    let left_peak = (lambda * v0).exp() * ln_r / (-x0 * ln_r.exp_m1());
    // |F| left of x0, with |1+ζ*e^(-2iy)| >= 1 + ζ*cos(2d), at rate 2k_c - 1 in x
    let k_c = big_k * cos_2d / (1.0 + zeta0 * cos_2d);
    let left = left_peak * (a * (zeta0.ln_1p() - (zeta0 * cos_2d).ln_1p())).exp()
        / (cos_d * (2.0 * k_c - 1.0));
    // a E[ζ/(1+ζ)] left of x0, bounding F*ζ*exp(c*v) by F*ζ*exp(λ*v), which decays at rate
    // 2K/(1+ζ0) - 3 in x
    let left_mean = left_peak * big_k / (2.0 * big_k / (1.0 + zeta0) - 3.0);
    let right = (2.0 * tau * big_k - (0.5 + big_k + left_mean) * cos_2d.ln()).exp() / cos_d;
    global.max(step(d, (right + left).ln()))
}

// The ratio v/R of the Taylor remainder bound in `nct_mixed_left_tail`, 3 bits per term.
const NCT_TAYLOR_RATIO: f64 = 0.125;

// The sum of F(x - j*step) / F(x) over j >= 1, where F is proportional to u^(2a+1) * K(v) with
// K(v) = (1+v/ρ)^-a * exp(-λv) / (1+v).
fn nct_mixed_left_tail(a: f64, rho: f64, lambda: f64, step: f64, v: f64, tol: f64) -> f64 {
    // (ρ+v)(1+v) K' = q(v) K gives a recurrence for the Taylor terms t_n = c_n v^n.
    let q = [-(a + rho + lambda * rho), -(a + 1.0 + lambda * (1.0 + rho)), -lambda];
    // K(-v) has the coefficients |c_n|, so the remainder after t_n is at most
    // K(-R) * NCT_TAYLOR_RATIO^(n+1) / (1 - NCT_TAYLOR_RATIO) times the largest geometric sum.
    let radius = v / NCT_TAYLOR_RATIO;
    let ratio = (-(2.0 * a + 1.0) * step).exp();
    let mut bound = (1.0 - radius / rho).powf(-a) * (lambda * radius).exp()
        / ((1.0 - radius) * (1.0 - NCT_TAYLOR_RATIO))
        * (ratio / (1.0 - ratio));
    let decay = (-2.0 * step).exp();
    let k_v = (-a * (v / rho).ln_1p() - lambda * v).exp() / (1.0 + v);
    let (mut geometric, mut terms, mut tail) = (ratio, [0.0, 0.0, 1.0], 0.0);
    for n in 0_u32.. {
        let [t2, t1, t0] = terms;
        tail += t0 * geometric / (1.0 - geometric);
        bound *= NCT_TAYLOR_RATIO;
        if bound <= tol * k_v {
            break;
        }
        let n = f64::from(n);
        let next = (q[0] - (1.0 + rho) * n) * t0 + (q[1] - (n - 1.0)) * v * t1 + q[2] * v * v * t2;
        terms = [t1, t0, next * v / (rho * (n + 1.0))];
        geometric *= decay;
    }
    tail / k_v
}

// Keep the normal tail and both integrals above underflow until the final sum.
const NCT_TAIL_SCALE: f64 = pow2(128);

fn nct_ndtr<const SCALED: bool>(z: f64) -> f64 {
    if !SCALED {
        crate::ndtr(z)
    } else if z < -40.0 {
        // Below 40 standard deviations the omitted probability is < 2^-1160.
        0.0
    } else {
        mul_exp_sq(0.5 * NCT_TAIL_SCALE * erfcx(-z * FRAC_1_SQRT_2), -0.5, z)
    }
}

/// CDF of the noncentral t distribution, as `E[ndtr(t W - nc)]` over the chi distribution of
/// `W = sqrt(V / df)` with `V ~ chi^2(df)`, by quadrature in `s = ln(W)`.
///
/// Below `w0`, integrate the Taylor series of the normal CDF to handle small `df`.
fn nct_quad<const SCALED: bool>(t: f64, df: f64, nc: f64) -> f64 {
    // above the `50 eps` floor of the error estimate of `quad`
    const EPSREL: f64 = 1e-13;
    /// Taylor coefficients through 1/19! for |u| < 1.
    const EXP_REMAINDER: [f64; 18] = exp_remainder_coeffs();
    let reflect = t > 0.0 && nc < 0.0;
    let (t, nc) = if reflect { (-t, -nc) } else { (t, nc) };
    let a = 0.5 * df;
    // the density `2 x^a e^-x / Gamma(a)` of `s`, with `x = a e^(2 s)` left unrounded
    let peak = 2.0 * igam_fac(a, a);
    let w0 = (0.5 / (t.abs() * (nc.abs() + 2.0))).min(0.5);
    let s0 = w0.ln();
    // `t e^s - nc`, from a finite `t - nc` if `e^s > 1/2`, as `e^s` rounds away a small `s`, with
    // the rounding error of `t - nc`, which would otherwise bias all nodes alike
    let (t_nc, t_nc_err) = two_sum(t, -nc);
    // Return the normal argument and 1 - exp(2 s), sharing the exponential.
    let node = |s: f64| {
        if s > -LN_2 && t_nc.is_finite() {
            let offset = s.exp_m1();
            (t_nc + (t * offset + t_nc_err), -offset * (2.0 + offset))
        } else {
            let w = s.exp();
            (t * w - nc, 1.0 - w * w)
        }
    };
    // the derivatives of `ln(density(s) ndtr(z))`, with `z = t w - nc` and `w = e^s`
    let slopes = |s: f64| {
        let w = s.exp();
        let (x, z) = (t * w, node(s).0);
        // ndtr'(z) / ndtr(z)
        let h = SQRT_FRAC_2_PI / erfcx(-z / SQRT_2);
        let xh = x * h;
        let d1 = xh - df * (2.0 * s).exp_m1();
        // clamped, as `x z` can overflow where `x h` is 0
        let d2 = -2.0 * df * w * w + xh * (1.0 - x * (z + h)).max(-f64::MAX);
        (d1, d2)
    };
    let d1 = |s: f64| slopes(s).0;
    // the mode, to well within the width `~1 / sqrt(2 df)` of the density
    let mode = if d1(s0) > 0.0 {
        // bracketed in doubling steps from 0, since the mode is `~x h / (2 df)` if `df` is large
        let width = 1.0 / (df + 1.0).sqrt();
        let up = d1(0.0) > 0.0;
        let (mut near, mut step) = (0.0, width);
        let far = loop {
            let far = if up { near + step } else { s0.max(near - step) };
            if (d1(far) > 0.0) != up {
                break far;
            }
            (near, step) = (far, 2.0 * step);
        };
        let (lo, hi) = if up { (near, far) } else { (far, near) };
        find_root_chandrupatla(d1, lo, hi, d1(lo), d1(hi), 1e-8, 1e-3 * width, 100).0
    } else {
        s0
    };
    // at most 1, the scale of the density if `df` is small, and at most `1 / |x|`, the scale of the
    // step of `ndtr(x - nc)` that the curvature misses beyond it
    let x = t * mode.exp();
    let width = 1.0 / (-slopes(mode).1).max(1.0).max(x * x).min(f64::MAX).sqrt();
    let integrand = |s: f64| {
        let (z, remainder) = node(s);
        let u = 2.0 * s;
        let ln_ratio = if u.abs() < 1.0 {
            -u * u * polevl(u, &EXP_REMAINDER)
        } else {
            u + remainder
        };
        peak * (a * ln_ratio).exp() * nct_ndtr::<SCALED>(z)
    };
    let above = quad_unimodal(integrand, s0, f64::INFINITY, mode, width, EPSREL);
    let head = nct_head::<SCALED>(a, nc, t * w0, w0, above);
    if reflect {
        // For the unreflected t > 0 > nc, P(T <= t) >= P(T <= 0) >= 1/2.
        return (1.0 - (Dd::new(head) + above)).hi.clamp(0.5, 1.0);
    }

    // the rounding of the sum can exceed 1, but keep NaN
    let p = head + above;
    let p = if SCALED { p / NCT_TAIL_SCALE } else { p };
    if p > 1.0 { 1.0 } else { p }
}

// Integrate the Taylor series of ndtr(t W - nc) below w0.
fn nct_head<const SCALED: bool>(a: f64, nc: f64, d: f64, w0: f64, above: f64) -> f64 {
    // On |r| = 8 the relative density is <= exp(6), since |nc*d| <= 1/2 and |d| <= 1/4.
    const TERMS: usize = 23;
    let y = a * w0 * w0;
    // P(W ≤ w0) has leading term y^a / Γ(a + 1) when y underflows.
    let mass = if y < f64::MIN_POSITIVE {
        (a * (a.ln() + 2.0 * w0.ln())).exp() * crate::rgamma(a + 1.0)
    } else {
        igam(a, y)
    };
    let phi0 = nct_ndtr::<SCALED>(-nc);
    let leading = mass * phi0;
    // The correction is bounded by the leading term. Skip densities beyond |nc| = 40.
    if mass == 0.0 || leading < 0.5 * f64::EPSILON * above || nc.abs() >= 40.0 {
        return leading;
    }

    // Integrate exp(nc*d*r - (d*r)^2/2), the normal density relative to its value at -nc.
    let mut c = [0.0; TERMS];
    let (b, d2) = (nc * d, d * d);
    let (mut prev, mut term) = (0.0, 1.0);
    for (j, c) in c.iter_mut().enumerate() {
        let n = (j + 1) as f64;
        *c = term / n;
        (prev, term) = (term, (b * term - d2 * prev) / n);
    }

    // m[n] = a exp(y) integral_0^1 x^(a+n/2-1) exp(-y*x) dx.
    // Each backward step contracts by y/a <= 1/4, so 27 extra steps suffice.
    let (mut next2, mut next1, mut correction) = (0.0, 0.0, 0.0);
    for n in (1..=TERMS + 2 * 27).rev() {
        let m = (a + y * next2) / (a + 0.5 * n as f64);
        (next2, next1) = (next1, m);
        if n <= TERMS {
            correction += c[n - 1] * m;
        }
    }
    let m0 = 1.0 + (y / a) * next2;
    let scale = if SCALED { NCT_TAIL_SCALE } else { 1.0 };
    let density = mul_exp_sq(0.5 * SQRT_FRAC_2_PI * scale, -0.5, nc);
    mass * (phi0 + (d * density) * (correction / m0))
}

/// The largest `|nc|` for which [`cumtnc`] is computed, as in cdflib, since it sums `~12 |nc|`
/// terms.
const NCT_MAX: f64 = 1e6;

/// One secant step in the original variable after the bracketed search.
fn nct_polish(x: f64, p: f64, args: impl Fn(f64) -> (f64, f64, f64)) -> f64 {
    let (df, nc, t) = args(x);
    // Unlike in SciPy/cdflib, subtract p before rounding the series. Allow cancellation of at most
    // half the bits, and stay within the noncentrality bound of the recurrence.
    if !x.is_normal() || p.min(1.0 - p) < SQRT_EPSILON || nc.abs() > NCT_MAX {
        return x;
    }
    let cdf = match nct_series::<true>(df, nc, t) {
        Some(cdf) => cdf,
        // Keep the search's reflected tail if the series cannot resolve it.
        None if 1.0 - p >= SF_SWITCH && nct_long_tail(t, nc) => Dd::new(cumtnc(t, df, nc)),
        None => return x,
    };
    let f = (cdf - p).hi;
    // Balance rounding and truncation in the first difference. Reject steps beyond the sampled
    // distance, including a nonfinite step on a flat CDF.
    let h = x * SQRT_EPSILON;
    let (df, nc, t) = args(x + h);
    // Unlike in xsf, resolve a shifted CDF that rounds to p before taking the secant step.
    // Otherwise the step is -h regardless of the slope.
    let mut shifted = nct_residual(t, df, nc, p);
    if shifted == 0.0 {
        let Some(cdf) = nct_series::<true>(df, nc, t) else {
            // On the long tail, keep the rounded zero unless both endpoints tie.
            return if f == 0.0 { x } else { x + h };
        };
        shifted = (cdf - p).hi;
        // If the secant would extrapolate past the better endpoint, keep that endpoint.
        if shifted.signum() == f.signum() && shifted.abs() < f.abs() {
            return x + h;
        }
    }
    let step = f * h / (shifted - f);
    if step.abs() <= h.abs() { x - step } else { x }
}

fn nct_residual(t: f64, df: f64, nc: f64, p: f64) -> f64 {
    // Unlike in xsf, reflect the upper tail near p = 1.
    if 1.0 - p < SF_SWITCH {
        (1.0 - p) - nctdtr(df, -nc, -t)
    } else if nc > 0.0 && (t < -f64::EPSILON || (t > f64::EPSILON && p < SQRT_EPSILON)) {
        // Unlike in SciPy/cdflib, use `nctdtr` where the series of `cumtnc` cancels, except for
        // `|t| <= EPSILON`, which `cumtnc` treats as 0. For t > 0, use it only below p = √ε, where
        // `1 - ccum` can lose more than half the bits at the root.
        nctdtr(df, nc, t) - p
    } else if p < SQRT_EPSILON {
        // Unlike in SciPy/cdflib, retain the low parts throughout the long tail search below the
        // polishing range.
        cumtnc(t, df, nc) - p
    } else {
        // Unlike in SciPy/cdflib, defer the extended-precision recurrence to the final step.
        cumtnc_sum::<false>(t, df, nc) - p
    }
}

/// Inverse of [`nctdtr`] with respect to `df`
///
/// Corresponds to [`scipy.special.nctdtridf`][nctdtridf].
///
/// [nctdtridf]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.nctdtridf.html
///
/// # Definition
///
/// The $\nu > 0$ with $F(t; \nu, \mu) = p$, where $\mu$ is `nc`, $0 \le p \le 1$, and $F$ is the
/// noncentral t distribution function [`nctdtr`].
///
/// # See also
/// - [`nctdtr`]: cumulative distribution function of the noncentral t distribution
/// - [`nctdtrit`]: inverse of [`nctdtr`] with respect to `t`
/// - [`nctdtrinc`]: inverse of [`nctdtr`] with respect to `nc`
/// - [`stdtridf`]: inverse of [`stdtr`](crate::stdtr) with respect to `nu`
#[must_use]
pub fn nctdtridf(p: f64, nc: f64, t: f64) -> f64 {
    // the CDF is ndtr(-nc) if t = 0, and 1 or 0 if t = +-inf, independent of df
    if !((0.0..=1.0).contains(&p) && nc.abs() <= NCT_MAX && t != 0.0 && t.is_finite()) {
        return f64::NAN;
    }
    let increasing = t > 0.0;
    if let Some(df) = limit_if_p_is_0_or_1(p, increasing) {
        return df;
    }
    let func = |df| nct_residual(t, df, nc, p);
    // The CDF goes from ndtr(-nc) at df = 0 to ndtr(t - nc) at df = inf. If p lies outside, and
    // also beyond the CDF at the search points, only an extremum in between can reach it, which
    // saves the searches of `find_df_root` up to its bounds.
    let q = 1.0 - p;
    let (at_0, at_inf) = if q < SF_SWITCH {
        (q - crate::ndtr(nc), q - crate::ndtr(nc - t))
    } else {
        (crate::ndtr(-nc) - p, crate::ndtr(t - nc) - p)
    };
    if (at_0 > 0.0 && at_inf > 0.0) || (at_0 < 0.0 && at_inf < 0.0) {
        let closest = if at_0.abs() < at_inf.abs() {
            0.0
        } else {
            f64::INFINITY
        };
        // With `s = sign(t) nc`, the distance of the CDF from 0 if `t > 0`, or from 1 if `t < 0`,
        // is at least `ndtr(-s)`, and by Markov's inequality at most `4 t^2 / s^2 + ndtr(-s / 2)`
        // if `s > 0`. The same distance `q` of `p` must lie in between.
        let (q, s) = if t > 0.0 { (p, nc) } else { (1.0 - p, -nc) };
        // `q < ndtr(-s)`, without the rounding of `1 - p`
        let below_min = (t > 0.0) == (at_0 > 0.0);
        if below_min || s > 0.0 && q > 4.0 * t * t / (s * s) + crate::ndtr(-s / 2.0) {
            return closest;
        }
        if let Some(points) = scan_same_sign(func) {
            return find_extremum_root(func, &points, increasing).unwrap_or(closest);
        }
    }
    nct_polish(find_df_root(func, increasing), p, |df| (df, nc, t))
}

/// Bracket and solve in `asinh(t)` or `nc`. Both intervals lie within [-NCT_MAX, NCT_MAX], and k
/// steps of 1, 2, 4, ... cover a distance of 2^k - 1.
fn nct_root(func: impl Fn(f64) -> f64, start: f64, bound: f64, increasing: bool, atol: f64) -> f64 {
    const EXPANSIONS: u64 = (2 * NCT_MAX as u64).ilog2() as u64 + 1;
    let (xl, xr, fl, fr, status) = bracket_root_for_cdf_inversion(
        &func, start, -bound, bound, -1.0, 1.0, 2.0, 2.0, increasing, EXPANSIONS,
    );
    match status {
        0 => find_root_chandrupatla(func, xl, xr, fl, fr, f64::EPSILON, atol, 100).0,
        1 => f64::NEG_INFINITY,
        _ => {
            // EXPANSIONS reaches either boundary before the iteration limit.
            debug_assert_eq!(status, 2);
            f64::INFINITY
        },
    }
}

/// Invert the upper series in nc, keeping the beta starts fixed across trial points.
fn nct_nc_series(df: f64, p: f64, t: f64, start: f64) -> Option<f64> {
    // Unlike in SciPy/cdflib, skip the unscaled beta starts for large |t|.
    if t.abs() >= NCT_LARGE_T {
        return None;
    }
    let a = 0.5 * df;
    let x = df / (df + t * t);
    let y = t * t / (df + t * t);
    // A tiny upper tail is usable when summed directly, without beta reflection or cancellation
    // between the even and odd series (check the sign of nc after the search).
    let tiny_upper = 1.0 - p < SQRT_EPSILON;
    if p < SQRT_EPSILON || tiny_upper && (t < 0.0 || x > 0.5) {
        return None;
    }
    // Unlike in xsf, restart at zero if the normal approximation would take the first step beyond
    // the range of normal initial weights.
    let bound = (-2.0 * f64::MIN_POSITIVE.ln()).sqrt();
    let start = if start.abs() + 1.0 > bound {
        0.0
    } else {
        start
    };
    let xa = x.powf(a);
    if !xa.is_normal() || x > 0.875 && xa < f64::EPSILON {
        return None;
    }
    let (b0, _, s0) = nct_beta_start(a, 0.5, Dd::new(x), Dd::new(y), &OnceCell::new())?;
    // Unlike in xsf, sum forward from zero in f64 for the search. Differentiating the Poisson
    // weights and shifting indices replaces the betas by their increments in the derivative, with
    // an extra boundary term from the first odd weight.
    let eval = |nc: f64| {
        let u = t.signum() * nc;
        let lambda = 0.5 * u * u;
        let mut d = (-lambda).exp();
        let mut e = SQRT_FRAC_2_PI * d * u;
        let (mut b, mut bb) = (b0, xa);
        let (mut s, mut ss) = (s0, xa * (a * y));
        let mut sum = 0.0;
        let mut slope = SQRT_FRAC_2_PI * d * xa;
        let inv = |k: usize| NCT_INV.get(k).map_or(2.0 / k as f64, |v| v.hi);
        for i in 1..=f64::MAX_EXP as usize {
            sum += d * b + e * bb;
            slope += u * (d * s + e * ss);
            let j = i as f64;
            // Both weight ratios are at most r from here on.
            let r = lambda * inv(2 * i);
            if d + e.abs() <= f64::EPSILON * (1.0 - r) {
                break;
            }
            b += s;
            bb += ss;
            d *= r;
            let inv_half = inv(2 * i + 1);
            e *= lambda * inv_half;
            s *= y * (a + j - 0.5) * inv_half;
            ss *= y * (a + j) * inv(2 * i + 2);
        }
        let f = if t < 0.0 {
            0.5 * sum - p
        } else {
            (1.0 - p) - 0.5 * sum
        };
        (f, 0.5 * slope)
    };
    // F is an average of shifted normal CDFs, so |F''| <= max |z φ(z)| < 1/4. Stop when one Newton
    // step should leave a quadratic remainder below ε |nc F'|. Check the step again with the
    // double-double residual before accepting the root.
    let limit = |nc: f64, slope: f64| SQRT_EPSILON * nc.abs().min(slope);
    let trial = |nc| {
        let (f, slope) = eval(nc);
        if f.abs() <= slope * limit(nc, slope) {
            0.0
        } else {
            f
        }
    };
    let mut nc = nct_root(trial, start, bound, false, 1e-100);
    if !nc.is_normal() || tiny_upper && nc < 0.0 {
        return None;
    }
    // Near zero a Newton correction larger than √ε |nc| can still leave a small absolute error.
    // Recompute the slope and residual there and require the same final error bound.
    for _ in 0..2 {
        let slope = eval(nc).1;
        let step = (nct_series::<true>(df, nc, t)? - p).hi / slope;
        if step.abs() <= limit(nc, slope) {
            return Some(nc + step);
        }
        if !(step.abs() <= SQRT_EPSILON * slope) {
            break;
        }
        nc += step;
    }
    None
}

/// Inverse of [`nctdtr`] with respect to `nc`
///
/// Corresponds to [`scipy.special.nctdtrinc`][nctdtrinc].
///
/// [nctdtrinc]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.nctdtrinc.html
///
/// # Definition
///
/// The $\mu$ with $F(t; \nu, \mu) = p$, where $\nu > 0$ is `df`, $0 \le p \le 1$, and $F$ is the
/// noncentral t distribution function [`nctdtr`].
///
/// # See also
/// - [`nctdtr`]: cumulative distribution function of the noncentral t distribution
/// - [`nctdtrit`]: inverse of [`nctdtr`] with respect to `t`
/// - [`nctdtridf`]: inverse of [`nctdtr`] with respect to `df`
/// - [`stdtridf`]: inverse of [`stdtr`](crate::stdtr) with respect to `nu`
#[must_use]
pub fn nctdtrinc(df: f64, p: f64, t: f64) -> f64 {
    if !(df > 0.0 && (0.0..=1.0).contains(&p) && t.is_finite()) {
        return f64::NAN;
    }
    // The CDF decreases in nc, from 1 at -inf to 0 at inf.
    if p == 0.0 || p == 1.0 {
        return if p == 0.0 {
            f64::INFINITY
        } else {
            f64::NEG_INFINITY
        };
    }
    // Unlike in SciPy/cdflib, start with a normal approximation to t W - Z when df >= 1.
    // Linearizing W = sqrt(V / df) at V = df gives variance 1/(2 df). Below one degree of freedom
    // the chi density peaks at zero.
    let start = if df >= 1.0 && t.abs() < NCT_LARGE_T {
        t - crate::ndtri(p) * (1.0 + 0.5 * t * t / df).sqrt()
    } else {
        0.0
    };
    let start = if start.abs() < NCT_MAX { start } else { 0.0 };
    nct_nc_series(df, p, t, start).unwrap_or_else(|| {
        // Unlike in SciPy/cdflib, subtract p before rounding within the first unit step from zero
        // when t^2 overflows. Rounding the CDF can shift the root beyond the reach of nct_polish.
        let residual = |nc: f64| {
            if t.abs() >= NCT_LARGE_T
                && nc.abs() <= 1.0
                && let Some(cdf) = nct_series::<true>(df, nc, t)
            {
                (cdf - p).hi
            } else {
                nct_residual(t, df, nc, p)
            }
        };
        let nc = nct_root(residual, start, NCT_MAX, false, 1e-100);
        nct_polish(nc, p, |nc| (df, nc, t))
    })
}

#[cfg(test)]
mod tests {
    #[test]
    fn test_nct_t_newton() {
        // Arb roots approached from either side. A larger step needs further bracketing.
        let root = super::nct_t_newton(1.0, 4.0, 3.330_320_996, 0.25).unwrap();
        assert_eq!(root, 3.330_320_996_040_128);
        let root = super::nct_t_newton(12.0, -3.0, -11.503_154_662_5, 1.0 / 8192.0).unwrap();
        assert_eq!(root, -11.503_154_662_530_32);
        assert!(super::nct_t_newton(1.0, 4.0, 3.33, 0.25).is_none());
    }

    #[test]
    fn test_cumtnc_overflowing_sum() {
        let (df, nc) = (1e308, 4.0);
        // Only df + t^2 overflows. The smaller tail is below half a subnormal (Arb).
        assert_eq!(super::cumtnc(1e154, df, nc), 1.0);
        assert_eq!(super::cumtnc(-1e154, df, -nc), 0.0);
    }

    #[test]
    fn test_nct_nc_series_reflection() {
        // Both starts require reflection. Only the first retains enough bits for polishing.
        let root = super::nct_nc_series(100.0, 0.99, 3.0, 0.0).unwrap();
        assert_eq!(root, 0.614_999_713_064_917); // Arb
        assert!(super::nct_nc_series(1000.0, 0.5, 10.0, 0.0).is_none());
    }

    #[test]
    fn test_nct_polish_rounded_zero() {
        // The shifted point rounds to p and is closer to the Arb root. The secant would extrapolate
        // beyond it.
        let nc = -8.933_167_199_603_881e-9;
        let root = super::nct_polish(nc, 0.750_000_002_52, |x| (1.0, x, 1.0));
        assert_eq!(root, nc + nc * f64::EPSILON.sqrt());
    }

    #[test]
    fn test_cumtnc_beta_tails() {
        // Arb at the exact f64 inputs. Small shapes, then tails dominated by the forward and
        // backward recurrences.
        xsref::assert_cases(
            |(df, nc, t)| super::cumtnc(t, df, nc),
            2.0 * f64::EPSILON,
            &[
                ((10.0, 1.99, 2.3), 0.5879874750915901),
                ((5.0, 1.6, 1.23), 0.34309180672737416),
                ((5.0, 2.1, 1.45), 0.2545890311883229),
                ((0.2627, -8.938, -8.483), 0.8119032388441687),
                ((1.995, -0.8431, -4.271), 0.07819630803939098),
                ((22.8, -8.754, -14.62), 0.006012473977602679),
                ((48.8, -3.386, -18.92), 5.159860731005744e-16),
                ((9724.0, 8.362, 4.02), 7.114417258382395e-6),
                ((1.0, 2.0, 1e200), 1.0),
                ((0.2337, 18.24, 7.119), 0.04243419038548364),
                ((1.9, 1.0, 0.3693), 0.2530520024942706),
                ((2.0, 36.75, 34.63), 0.3246060334783888),
                ((1.0, -38.0, -39.0), 0.6699627403827705),
            ],
        );
        // A subnormal factor in a normal product and a shape too large for a linear correction.
        xsref::assert_cases(
            |(df, nc, t)| super::cumtnc(t, df, nc),
            2e-15,
            &[
                ((1000.0, -32.0, -89.2), 1.1215836724392991e-172),
                ((1e9, -5.0, -8.0), 0.0013498982532225257),
            ],
        );
        // The central complements underflow above the mean, leaving an error of 12 ε.
        xsref::assert_cases(
            |(df, nc, t)| super::cumtnc(t, df, nc),
            3e-15,
            &[((2.0, 36.6, 0.1656), 1.3132845383673161e-288)],
        );
    }
}
