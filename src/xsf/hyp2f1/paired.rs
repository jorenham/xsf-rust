//! Paired terms of connection series whose coefficients have cancelling poles.

use core::ops::Add;

use super::estimate::Bounded;
use super::series::{geometric_tail, series_eval_settled};
use super::{C64, Cancelled, Estimate, HYP2F1_MAXITER, SERIES_ROUNDOFF};
use crate::xsf::digamma_plain;

/// `ln |Gamma(x + h)| - ln |Gamma(x)|` and an estimated bound of its absolute error, or NaN if
/// `x < -HYP2F1_MAXITER`, and the number of poles between x and x + h
//
// Unlike in xsf, only the integer shifts retain the precision of x, and they count the poles
// they cross, whose parity is the sign of the ratio.
// Gamma(x + 1) = x Gamma(x) (DLMF 5.5.1) moves x to at least max(1, 128 |h|), where
// three-point Gauss quadrature errs by less than 4.2e-4 (h/x)^6 |h| < 1e-16 |h|.
pub(super) fn digamma_integral<T: Copy + Into<f64> + Add<f64, Output = T>>(
    mut x: T,
    h: f64,
) -> (Estimate<f64>, u32) {
    if x.into() < -(HYP2F1_MAXITER as f64) {
        let nan = Estimate {
            value: f64::NAN,
            error: f64::NAN,
        };
        return (nan, 0);
    }
    let (mut integral, mut error, mut poles) = (0.0, 0.0, 0);
    while x.into() < (128.0 * h.abs()).max(1.0) {
        let y = h / x.into();
        let (term, crossed) = ln_abs_1p(y);
        poles += u32::from(crossed);
        integral -= term;
        // (with the rounding of y, which ln_1p amplifies near -1)
        error += term.abs() + (y / (1.0 + y)).abs();
        x = x + 1.0;
    }
    let mid = x.into() + 0.5 * h;
    let step = 0.5 * (3.0_f64 / 5.0).sqrt() * h;
    let quadrature = h / 18.0
        * (5.0 * (digamma_plain(mid - step) + digamma_plain(mid + step))
            + 8.0 * digamma_plain(mid));
    // Unlike in xsf, also return a bound of the absolute error.
    let error = f64::EPSILON * (error + quadrature.abs() + h.abs());
    let value = Estimate {
        value: integral + quadrature,
        error,
    };
    (value, poles)
}

// ln |1 + y|, and whether y < -1 crosses a pole
fn ln_abs_1p(y: f64) -> (f64, bool) {
    if y < -1.0 {
        ((-1.0 - y).ln(), true)
    } else {
        (y.ln_1p(), false)
    }
}

// log |Γ(1+m+d) Γ(p) Γ(q) / (m! Γ(1-d) Γ(p+d) Γ(q+d))|, and the number of poles crossed by
// p + d and q + d.
pub(super) fn paired_log_ratio<T: Copy + Into<f64> + Add<f64, Output = T>>(
    m: f64,
    d: f64,
    p: T,
    q: T,
) -> (Estimate<f64>, u32) {
    let (ln_m, _) = digamma_integral(m + 1.0, d);
    let [(ln_p, p_poles), (ln_q, q_poles)] = [p, q].map(|x| digamma_integral(x, d));
    let ratio = ln_m - Estimate::from_relative(crate::lgam1p(-d), f64::EPSILON) - ln_p - ln_q;
    (ratio, p_poles + q_poles)
}

pub(super) struct TailBound {
    pub(super) cap: f64,
    pub(super) settle: Option<(f64, u64)>,
}

/// `prefactor` times the sum of w^k B_k (s e^x - 1) over k, with
/// x = log_ratio() + log |A_k / B_k| - log_power, s the sign of A_k / B_k times (-1)^n for the
/// n poles counted by `log_ratio()`, A_k = (a)_k (b)_k / ((1-offset)_k (1+m)_k) and
/// B_k = (a+offset)_k (b+offset)_k / (k! (1+m+offset)_k),
/// its estimated cancellation as in `series_eval_cancellation`, and an estimated bound of its
/// absolute error given the relative error of the prefactor and the error of `log_ratio()`.
/// The cap bounds both omitted tails from the specified index. Unless `signed`, a pole crossed
/// in `log_ratio()` or in A_k / B_k gives None, and otherwise a nonfinite bound does.
pub(super) fn hyp2f1_paired<T: Copy + Into<f64> + Add<f64, Output = T> + Add<Output = T>>(
    (a, b): (T, T),
    m: f64,
    offset: T,
    w: C64,
    log_ratio: impl FnOnce() -> (Estimate<f64>, u32),
    log_power: C64,
    (prefactor, prefactor_error): (C64, f64),
    bound: Option<&TailBound>,
    signed: bool,
) -> Option<Bounded> {
    // The phase of exp(log_power) must not underflow before the prefactor restores its scale,
    // and an over- or underflowed prefactor loses the scale.
    let d = offset.into();
    let scaled = prefactor.is_finite() && prefactor.norm() >= f64::MIN_POSITIVE;
    if w.im != 0.0 && log_power.im.abs() < f64::MIN_POSITIVE || !scaled {
        return None;
    }
    // (only then, as its digamma integrals can be slow)
    let (initial, poles) =
        Some(log_ratio()).filter(|&(x, poles)| x.value.is_finite() && (signed || poles == 0))?;
    let mut negative = poles % 2 == 1;
    let mut log_ratio = initial.value;
    // The error of the exponents, the sum of those of the terms, and the last term and ratio
    let mut log_error = initial.error + f64::EPSILON * log_power.norm();
    let (mut error, mut last, mut ratio) = (0.0, 0.0, 0.0);
    let mut upper = C64::ONE; // w^k B_k
    let settle = bound.and_then(|b| b.settle);
    let limit = settle.map_or(HYP2F1_MAXITER, |(_, limit)| limit);
    let series = series_eval_settled(limit, |k| {
        let expm1 = crate::xsf::cexpm1(log_ratio - log_power);
        // Unlike in xsf, also pair terms with a negative ratio, as -e^x - 1 = -2 - expm1(x).
        let expm1 = if negative { -2.0 - expm1 } else { expm1 };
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
        let (ln, crossed) = ln_abs_1p(y);
        let ln = if crossed && !signed { f64::NAN } else { ln };
        negative ^= crossed;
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
    // Unlike in xsf, also return a bound of the absolute error of the sum.
    let abs_sum = series.cancellation * series.value.norm();
    let error = f64::EPSILON * abs_sum + error + geometric_tail(last, ratio);
    let error = prefactor.norm() * error + prefactor_error * value.norm();
    // Unlike in xsf, reject a nonfinite bound, as left by a y rounded to -1.
    let bounded = error.is_finite() || !signed;
    (accurate && value.is_finite() && bounded).then_some(Bounded {
        series: Cancelled { value, ..series },
        between: series.cancellation,
        error,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_hyp2f1_paired_rounded_zero() {
        // y rounds to -1 at k = 0.
        let (p, q, d) = (2.0_f64.powi(-80), 0.5, 2.0_f64.powi(-12));
        let w = C64::from(0.25);
        let ratio = || paired_log_ratio(0.0, d, p, q);
        let paired =
            hyp2f1_paired((p, q), 0.0, d, w, ratio, w.ln() * d, (C64::ONE, 0.0), None, true);
        assert!(paired.is_none());
    }
}
