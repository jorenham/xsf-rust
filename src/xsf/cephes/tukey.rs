//! Translated into pure Rust from `xsf/cephes/tukey.h` (scipy/xsf@665846c). Original header comment
//! appears below.
//!
//! Compute the CDF of the Tukey-Lambda distribution
//! using a bracketing search with special checks
//!
//! The PPF of the Tukey-lambda distribution is
//! G(p) = (p**lam - (1-p)**lam) / lam
//!
//! Author:  Travis Oliphant

const TUKEY_SMALLVAL: f64 = 1e-4;
const TUKEY_EPS: f64 = 1.0e-18;
const TUKEY_MAXCOUNT: i32 = 60;
const TUKEY_SHIFT: f64 = 7.0 / 8.0;

pub(crate) fn tukeylambdacdf(x: f64, lmbda: f64) -> f64 {
    if x.is_nan() || lmbda.is_nan() {
        return f64::NAN;
    }
    // Unlike in xsf, return the limits for infinite x or λ = -∞ directly.
    if x.is_infinite() {
        return f64::from(x > 0.0);
    }
    if lmbda == f64::NEG_INFINITY {
        return 0.5;
    }

    let bound = 1.0 / lmbda;
    let delta = x.mul_add(lmbda, 1.0);
    if lmbda > 0.0 {
        // Unlike in xsf, use the fused support distance for negative x and normal lambda.
        let below = if x < 0.0 && lmbda >= f64::MIN_POSITIVE {
            delta <= 0.0
        } else {
            x <= -bound
        };
        if below {
            return 0.0;
        }
        if x >= bound {
            return 1.0;
        }
    }

    // Unlike in xsf, the logistic CDF is only used for zero or subnormal λ (not for
    // |lambda| < 1e-4), as its relative error is ~lambda x^2 / 2.
    if lmbda.abs() < f64::MIN_POSITIVE {
        if x >= 0.0 {
            return 1.0 / (1.0 + (-x).exp());
        }
        let ex = x.exp();
        return ex / (1.0 + ex);
    }

    let pmin: f64 = 0.0;
    let mut pmid: f64 = 0.5;
    let pmax = 1.0;
    let mut plow = pmin;
    let mut phigh = pmax;
    let mut count = 0;
    let mut scaled_x = None;

    // Unlike in xsf, the tolerance is relative (with more iterations for small p), so that a
    // tiny CDF is accurate too, e.g. for `tukeylambdacdf(-9.9, 0.1)`.
    while (f64::from(count) < f64::from(TUKEY_MAXCOUNT) - pmid.log2())
        && ((pmid - plow).abs() > TUKEY_EPS * pmid)
    {
        let log_power = lmbda * (-pmid).ln_1p();
        let (xeval, target) = if lmbda.abs() < TUKEY_SMALLVAL {
            // Unlike in xsf, use exp_m1 to avoid cancellation for small lambda.
            (((lmbda * pmid.ln()).exp_m1() - log_power.exp_m1()) / lmbda, x)
        } else {
            let power = pmid.powf(lmbda);
            // Unlike in xsf, shift at 7/8 of the lower bound, leaving at most 1/8.
            // Base the choice on p to keep each comparison monotone in x.
            let shifted = if power <= 1.0 - TUKEY_SHIFT && log_power >= TUKEY_SHIFT.ln() {
                power - log_power.exp_m1()
            } else {
                f64::INFINITY
            };
            if shifted <= 1.0 - TUKEY_SHIFT {
                (shifted, delta)
            } else if x.is_subnormal() && !(x * lmbda).is_normal() && lmbda > 1022.0 {
                // Unlike in xsf, compare scaled products using the difference of squares, as x λ
                // and both powers can be subnormal. Correct for the rounding error of 1 - p.
                let (half, scale) = (lmbda / 2.0, f64::MIN_POSITIVE.sqrt().recip());
                let (q, target) = (1.0 - pmid, x * scale * scale * lmbda);
                let (a, b, error) =
                    (pmid.powf(half) * scale, q.powf(half) * scale, (1.0 - q) - pmid);
                // Unlike in xsf, evaluate at the midpoints p + h to the neighbouring floats and
                // stop at p once they bracket the root. An underflowed power stays negligible.
                let quantile = |h: f64| {
                    let da = a * (half * h / pmid).exp_m1();
                    let db = if b == 0.0 {
                        0.0
                    } else {
                        b * (half * (error - h) / q).exp_m1()
                    };
                    ((a - b) + (da - db)) * ((a + b) + (da + db))
                };
                let lower = quantile((pmid.next_down() - pmid) / 2.0);
                let upper = quantile((pmid.next_up() - pmid) / 2.0);
                let xeval = if target < lower {
                    lower
                } else if target > upper {
                    upper
                } else {
                    target
                };
                (xeval, target)
            } else {
                // Unlike in xsf, preserve small p when evaluating (1 - p)^λ.
                let numerator = power - log_power.exp();
                if !numerator.is_finite() {
                    // Unlike in xsf, scale both sides by 2^λ when the numerator overflows.
                    let target = *scaled_x.get_or_insert_with(|| scale_by_exp2(x, lmbda));
                    let scaled =
                        (2.0 * pmid).powf(lmbda) - (lmbda * (1.0 - 2.0 * pmid).ln_1p()).exp();
                    (scaled / lmbda, target)
                } else if x.is_subnormal() && (x * lmbda).is_normal() {
                    // Unlike in xsf, compare without dividing by λ, as x is subnormal.
                    (numerator * lmbda.signum(), x * lmbda.abs())
                } else {
                    (numerator / lmbda, x)
                }
            }
        };
        if xeval == target {
            return pmid;
        }
        if xeval > target {
            phigh = pmid;
            pmid = f64::midpoint(pmid, plow);
        } else {
            plow = pmid;
            pmid = f64::midpoint(pmid, phigh);
        }
        count += 1;
    }
    pmid
}

/// `x 2^λ`, in two steps where 2^λ is below the normal range
#[cold]
#[inline(never)]
fn scale_by_exp2(x: f64, lmbda: f64) -> f64 {
    let scale = lmbda.exp2();
    if scale.is_normal() {
        return x * scale;
    }
    let half = (lmbda / 2.0).exp2();
    x * half * half
}
