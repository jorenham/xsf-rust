use core::f64::consts::LN_2;

use crate::xsf::cephes::consts::{MACHEP, MAXLOG};
use crate::xsf::cephes::{
    INCBET_BASYM_LAMBDA_MAX, IncbetNorm, LGAM_STIRLING_MIN, betainc_xy, incbet_apser, incbet_bfrac,
    incbet_cf_factor, incbet_cf_log, incbet_lambda, incbet_ln, incbet_lnpow_d, incbet_maxiter,
    incbet_pseries_log, incbet_pseries_sum, incbet_tail, incbet_use_deep_tail,
};

/// `log_betainc(a, b, x)` with both `x` and `y = 1 - x`.
fn log_betainc_xy(a: f64, b: f64, x: f64, y: f64) -> f64 {
    if !(a > 0.0 && b > 0.0 && a.is_finite() && b.is_finite() && x > 0.0 && y > 0.0) {
        return betainc_xy(a, b, x, y).ln();
    }
    if (a + b).is_infinite() {
        let d = 0.5 * incbet_lambda(a, b, x, y).hi;
        // At this scale any nonzero dyadic deviation puts the smaller tail below range.
        return if d > 0.0 {
            2.0 * incbet_lnpow_d(0.5 * a, 0.5 * b, x, -d)
        } else if d < 0.0 {
            -0.0
        } else {
            -LN_2
        };
    }

    let (t, flag) = incbet_tail::<true>(a, b, x, y, None, &mut IncbetNorm::default());
    // Reuse a normal complement unless the swapped call can use the compensated prefactor.
    if flag
        && (f64::MIN_POSITIVE..0.5).contains(&t)
        && !incbet_use_deep_tail(b, a, || incbet_lambda(b, a, y, x).hi)
    {
        return (-t).ln_1p();
    }
    let p = if flag { 1.0 - t } else { t };
    if p > 0.5 {
        let (q, swapped) = incbet_tail::<true>(b, a, y, x, None, &mut IncbetNorm::default());
        let q = if swapped { 1.0 - q } else { q };
        (-q).ln_1p()
    } else if p < f64::MIN_POSITIVE {
        incbet_log_tail(a, b, x, y)
    } else {
        p.ln()
    }
}

/// Reuse the kernel's factors for a probability below the normal range.
fn incbet_log_tail(a: f64, b: f64, x: f64, y: f64) -> f64 {
    if b * x <= 1.0 && x <= 0.95 {
        let u = a * incbet_ln(x, y);
        let s = incbet_pseries_sum(a, b, x);
        if a.min(b) < f64::MIN_POSITIVE {
            return u + (a * s).ln_1p() + (b.ln() - (a + b).ln());
        }
        let lp = incbet_pseries_log(a, b, x, u, s + a.recip(), &mut IncbetNorm::default());
        if lp <= 0.0 && u.is_finite() {
            return lp;
        }
    }
    // Below this shape the quadratic term in apser is negligible.
    let scale = f64::MIN_POSITIVE.sqrt();
    if b <= scale && a * y <= 1.0 {
        return b.ln() + (incbet_apser(scale, a, y) / scale).ln();
    }
    let l = (a.min(b) >= LGAM_STIRLING_MIN).then(|| incbet_lambda(a, b, x, y).hi);
    let lp = if let Some(l) = l {
        incbet_lnpow_d(a, b, x, -l)
    } else {
        incbet_cf_log(
            a,
            b,
            x,
            y,
            a * incbet_ln(x, y),
            b * incbet_ln(y, x),
            &mut IncbetNorm::default(),
        )
    };
    // Below the mean, the CF factor is at most a + 1 for b >= 1.
    if lp < -MAXLOG / MACHEP {
        return lp;
    }
    // The positive fraction avoids cancellation near the mean.
    let w = l
        .filter(|&l| l <= INCBET_BASYM_LAMBDA_MAX * a.min(b))
        .and_then(|_| incbet_bfrac::<true>(a, b, x, y, b.floor().min(incbet_maxiter(a, b, x))))
        .filter(|&(_, cut_off)| !cut_off)
        .map_or_else(|| incbet_cf_factor(a, b, x, y).0, |(w, _)| w);
    lp + (w / a).ln()
}

/// Natural logarithm of the regularized incomplete Beta function, $\ln \I_x(a,b)$
///
/// Computes $\ln(\B_x(a,b) / \B(a,b))$ for $a,b > 0$ and $0 \le x \le 1$ [^DLMF].
/// The result is $-\infty$ at $x = 0$ and zero at $x = 1$.
///
/// # Notes
/// Retains finite logarithms when $\I_x(a,b)$ underflows, and small logarithms when it rounds to 1.
/// For invalid inputs and for zero or infinite shape parameters, follows
/// [`betainc`](crate::betainc) by taking the logarithm of its result.
///
/// # See also
/// - [`betainc`](crate::betainc): Regularized incomplete Beta function
/// - [`log_betaincc`]: Natural logarithm of its complement
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E2>.
#[must_use]
pub fn log_betainc(a: f64, b: f64, x: f64) -> f64 {
    log_betainc_xy(a, b, x, 1.0 - x)
}

/// Natural logarithm of the complement of the regularized incomplete Beta function,
/// $\ln(1 - \I_x(a,b))$
///
/// Computes $\ln \I_{1-x}(b,a)$ for $a,b > 0$ and $0 \le x \le 1$ [^DLMF].
/// The result is zero at $x = 0$ and $-\infty$ at $x = 1$.
///
/// # Notes
/// Retains finite logarithms when $1 - \I_x(a,b)$ underflows, and small logarithms when it
/// rounds to 1. For invalid inputs and for zero or infinite shape parameters, follows
/// [`betaincc`](crate::betaincc) by taking the logarithm of its result.
///
/// # See also
/// - [`betaincc`](crate::betaincc): Complement of the regularized incomplete Beta function
/// - [`log_betainc`]: Natural logarithm of the regularized incomplete Beta function
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E4>.
#[must_use]
pub fn log_betaincc(a: f64, b: f64, x: f64) -> f64 {
    if x < 0.0 {
        f64::NAN
    } else {
        log_betainc_xy(b, a, 1.0 - x, x)
    }
}
