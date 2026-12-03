//! Translated into pure Rust from `xsf/cephes/poch.h` (scipy/xsf@09c93c7).
//!
//! Pochhammer symbol (a)_m = gamma(a + m) / gamma(a)

use core::f64::consts::{FRAC_1_PI, PI};

use crate::ext::ln_dd;
use crate::utils::{FRAC_PI_SQ_6, LN_PI, is_nonpos_int, neg_one_pow, pow2};
use crate::xsf::cephes::beta::lgam_stirling_ratio;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, LOG2, quick_two_sum, two_sum};
use crate::xsf::cephes::lanczos::gamma_ratio_small_step;
use crate::xsf::cephes::{
    LGAM_STIRLING_MIN, gammasgn, lgam, lgam_ratio, lgam_ratio_integrate, psi,
};
use crate::xsf::trig::{cephes_cospi, cephes_sinpi, sinpi_sub};

/// From here on, `m - 1` and `m + 1` aren't exact, and `m` is an even integer
const BIG: f64 = pow2(53);

/// `xsf::cephes::detail::is_nonpos_int`, which is false for `|x| >= 1e13`
fn is_small_nonpos_int(x: f64) -> bool {
    x <= 0.0 && x == x.ceil() && x.abs() < 1e13
}

pub(crate) fn poch(a: f64, mut m: f64) -> f64 {
    let original_sum = a + m;
    let mut r = 1.0;

    let finite = a.is_finite() && m.is_finite();
    // Unlike in xsf (scipy/xsf#357), the poles are those of the exact a + m, of any size
    if finite {
        let (s, e) = two_sum(a, m);
        let sum_pole = is_nonpos_int(s) && e.fract() == 0.0;
        if is_nonpos_int(a) != sum_pole {
            return if sum_pole { f64::INFINITY } else { 0.0 };
        }
        if sum_pole {
            // both are poles: the limit (-1)^m Gamma(1 - a) / Gamma(1 - a - m), which the loops
            // below can't reach when they overflow, or for |m| >= 2^53 (an even integer)
            if m.abs() >= BIG {
                return if m > 0.0 { f64::INFINITY } else { 0.0 };
            }
            let sgn = neg_one_pow(m);
            return sgn * poch((1.0 - s) - e, m);
        }
        if m <= -BIG && a + m < 0.0 {
            // Gamma(a + m) underflows, with the sign of sin(pi (a + m)) = sin(pi a)
            return 0.0_f64.copysign(cephes_sinpi(a) * gammasgn(a));
        }
    }

    /*
     * 1. Reduce magnitude of `m` to |m| < 1 by using recurrence relations.
     *
     * This may end up in over/underflow, but then the function itself either
     * diverges or goes to zero. In case the remainder goes to the opposite
     * direction, we end up returning 0*INF = NAN, which is OK.
     */

    /* Recurse down */
    while m >= 1.0 {
        if a + m == 1.0 {
            break;
        }
        m -= 1.0;
        r *= a + m;
        if !r.is_finite() || r == 0.0 {
            break;
        }
    }

    /* Recurse up */
    while m <= -1.0 {
        if a + m == 0.0 {
            break;
        }
        r /= a + m;
        m += 1.0;
        if !r.is_finite() || r == 0.0 {
            break;
        }
    }

    /*
     * 2. Evaluate function with reduced `m`
     *
     * Now either `m` is not big, or the `r` product has over/underflown.
     * If so, the function itself does similarly.
     */

    // Unlike in xsf, `r` is the result if it over- or underflows for a, a + m >= 1, where
    // Gamma(a + m) / Gamma(a) can't undo that, instead of NaN if lgam(a) overflows
    if finite && (r == 0.0 || r.is_infinite()) && a >= 1.0 && a + m >= 1.0 {
        return r;
    }

    if m == 0.0 {
        /* Easy case */
        return r;
    } else if a > 1e4 && m.abs() <= 1.0 {
        /* Avoid loss of precision */
        return r
            * a.powf(m)
            * (1.0
                + m * (m - 1.0) / (2.0 * a)
                + m * (m - 1.0) * (m - 2.0) * (3.0 * m - 1.0) / (24.0 * a * a)
                + m * m * (m - 1.0) * (m - 1.0) * (m - 2.0) * (m - 3.0) / (48.0 * a * a * a));
    } else if a >= 1.0 && m.abs() <= 1.0 {
        // Unlike in xsf (scipy/xsf#357), the Lanczos ratio avoids the cancellation in
        // lgam(a + m) - lgam(a). Keep the log ratio if the unreduced a + m is below 1, or to
        // round the same way at overflow and underflow.
        if original_sum >= 1.0 {
            let res = r * gamma_ratio_small_step(a, m);
            if res.is_normal() && res.abs() < f64::MAX / 2.0 {
                return res;
            }
        }
        return r * lgam_ratio(a, m).exp();
    }

    /* Check for zero */
    if !is_small_nonpos_int(a + m) && is_small_nonpos_int(a) {
        return 0.0;
    }

    if (a < -10.0 || a + m < 0.0) && m.abs() <= 1.0 {
        // Unlike in xsf (scipy/xsf#357), the reflection formula avoids the cancellation in
        // lgam(a + m) - lgam(a), and the rounding error of a + m near the poles.
        return r * (cephes_sinpi(a) / sinpi_sub(a, -m)) * poch(1.0 - a - m, m);
    }

    r * (lgam(a + m) - lgam(a)).exp() * gammasgn(a + m) * gammasgn(a)
}

/// Rising factorial $\rpow x m$
///
/// $$\rpow x m = {\Gamma(x+m) \over \Gamma(x)}$$
///
/// Corresponds to [`scipy.special.poch`][poch] in SciPy.
///
/// [poch]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.poch.html
///
/// # See also
/// - [`pow_falling`]: falling factorial $\fpow x m$
/// - [`gamma`](crate::gamma): gamma function $\Gamma(x)$
#[doc(alias = "poch")]
#[must_use]
#[inline]
pub fn pow_rising(x: f64, m: f64) -> f64 {
    poch(x, m)
}

/// Logarithm of the absolute value of [`pow_rising`], $\ln\abs{\rpow x d}$
///
/// $$\ln\abs{\rpow x d} = \ln\abs{\Gamma(x+d) \over \Gamma(x)}$$
///
/// Where both gamma functions have a pole, the limit is taken with $d$ fixed.
///
/// # See also
/// - [`pow_rising`]: rising factorial $\rpow x m$
/// - [`gammaln`](crate::gammaln): $\ln\abs{\Gamma(x)}$
#[must_use]
pub fn pow_rising_ln(x: f64, d: f64) -> f64 {
    if x.is_nan() || d.is_nan() {
        f64::NAN
    } else if d == 0.0 {
        0.0
    } else if !x.is_finite() || !d.is_finite() {
        if x.is_infinite() && d.is_finite() && (x.is_sign_positive() || d.fract() == 0.0) {
            f64::INFINITY.copysign(d)
        } else if x.is_finite() && is_nonpos_int(x) {
            f64::NEG_INFINITY
        } else if x.is_finite() && d.is_sign_positive() {
            f64::INFINITY
        } else {
            f64::NAN
        }
    } else {
        pow_rising_ln_finite(Dd::new(x), d)
    }
}

fn pow_rising_ln_finite(x: Dd, d: f64) -> f64 {
    if d == 1.0 && x.hi != 0.0 {
        return x.hi.abs().ln() + (x.lo / x.hi).ln_1p();
    }
    // Sum in magnitude order to recover the endpoint residual without spurious overflow.
    let (hi, lo) = if x.hi.abs() >= d.abs() {
        quick_two_sum(x.hi, d)
    } else {
        quick_two_sum(d, x.hi)
    };
    if hi.is_infinite() {
        // A negative overflow has two poles, since both inputs are large integers.
        return pow_rising_ln_large(x.hi, d);
    }
    let y = if x.lo == 0.0 {
        Dd { hi, lo }
    } else {
        let (hi, lo) = quick_two_sum(hi, lo + x.lo);
        Dd { hi, lo }
    };
    let x_pole = x.hi <= 0.0 && x.is_integer();
    let y_pole = y.hi <= 0.0 && y.is_integer();
    if x_pole != y_pole {
        if x_pole {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        }
    } else if d.abs() >= pow2(1013) {
        // Below this step, d * ln(max(|x|, |x + d|)) is far from overflow.
        pow_rising_ln_large(x.hi, d)
    } else if d == -1.0 {
        let l = y.hi.abs().ln() + (y.lo / y.hi).ln_1p();
        -l + 0.0
    } else {
        let (a, b) = if d > 0.0 { (x, y) } else { (y, x) };
        let step = d.abs();
        let value = if x_pole {
            // The ratio of residues at the two poles.
            positive_ratio(1.0 - b, 1.0 - a, step)
        } else if b.hi <= 0.5 {
            // Reflect both endpoints into the positive half-line.
            positive_ratio(1.0 - b, 1.0 - a, step) + log_sin_ratio(a, b, step)
        } else if a.hi > 0.0 {
            positive_ratio(a, b, step)
        } else {
            log_abs_gamma(b) - log_abs_gamma(a)
        };
        if d > 0.0 { value } else { -value }
    }
}

// Scale Stirling's leading terms to classify overflow.
fn pow_rising_ln_large(x: f64, d: f64) -> f64 {
    const SCALE: f64 = 0.5 * pow2(-1022);
    let (x, d) = (x * SCALE, d * SCALE);
    let (y, e) = two_sum(x, d);
    let (x, y) = (Dd::new(x), Dd { hi: y, lo: e });
    let (a, b) = if d > 0.0 { (x, y) } else { (y, x) };
    let (a, b) = if b.hi <= 0.0 { (-b, -a) } else { (a, b) };
    let log_minus_one = |z| ln_dd(z) + LOG2 * 1023.0 - 1.0;
    let value = if a.hi > 0.0 {
        d.abs() * log_minus_one(b) + a * (ln_dd(b) - ln_dd(a))
    } else {
        // Across zero the two log Gamma magnitudes add.
        let g = b * log_minus_one(b);
        if a.hi == 0.0 {
            g
        } else {
            g - a * log_minus_one(-a)
        }
    };
    (value.hi * pow2(1023)).copysign(d)
}

// Difference at positive endpoints a <= b, with d the unrounded step.
fn positive_ratio(a: Dd, b: Dd, d: f64) -> f64 {
    let x = a.hi;
    if d <= x * f64::EPSILON {
        d * psi(x)
    } else if d <= x / 20.0 && b.hi < f64::MAX {
        lgam_ratio_integrate(x, d)
    } else if x >= LGAM_STIRLING_MIN {
        lgam_stirling_ratio(x, d, b.hi, b.lo - a.lo)
    } else if x >= 4.0 && b.hi <= 256.0 {
        lgam_ratio(x, d)
    } else {
        log_abs_gamma(b) - log_abs_gamma(a)
    }
}

fn reduced(z: Dd) -> f64 {
    (z.hi - z.hi.round()) + (z.lo - z.lo.round())
}

fn log_sin_ratio(a: Dd, b: Dd, d: f64) -> f64 {
    let t = reduced(a);
    let u = reduced(b);
    if d.fract() == 0.0 {
        0.0
    } else if d <= 0.5 * t.abs().min(1.0 - t.abs()) {
        // Use the sine difference so a step below endpoint precision still contributes.
        let r = if t.abs() < f64::MIN_POSITIVE {
            d / t
        } else {
            let h = 0.5 * d;
            (d / cephes_sinpi(t)) * (PI * crate::sinc(h) * cephes_cospi(t + h))
        };
        -r.ln_1p()
    } else if t.abs().max(u.abs()) <= pow2(-16) {
        let (t, u) = (t.abs(), u.abs());
        let delta = t - u;
        let ratio = if delta.abs() <= 0.5 * u {
            (delta / u).ln_1p()
        } else if (t / u).is_normal() {
            (t / u).ln()
        } else {
            t.ln() - u.ln()
        };
        ratio - FRAC_PI_SQ_6 * delta * (t + u)
    } else {
        log_sin_abs(t) - log_sin_abs(u)
    }
}

fn log_sin_abs(t: f64) -> f64 {
    if t.abs() < f64::MIN_POSITIVE {
        t.abs().ln() + LN_PI
    } else {
        cephes_sinpi(t).abs().ln()
    }
}

fn log_abs_gamma(z: Dd) -> f64 {
    if z.hi < 0.5 {
        LN_PI - log_sin_abs(reduced(z)) - lgam_with_residual(1.0 - z)
    } else {
        lgam_with_residual(z)
    }
}

fn lgam_with_residual(z: Dd) -> f64 {
    let v = lgam(z.hi);
    if z.lo == 0.0 { v } else { v + z.lo * psi(z.hi) }
}

/// Falling factorial $\fpow x m$
///
/// $$\fpow x m = {\Gamma(x+1) \over \Gamma(x-m+1)}$$
///
/// Note that there is no `scipy.special` analogue for this function, but it can be expressed in
/// terms of the rising factorial as `pow_rising(x - m + 1, m)`.
///
/// # See also
/// - [`pow_falling_ln`]: logarithm of the absolute falling factorial
/// - [`pow_rising`]: rising factorial $\rpow x m$
/// - [`gamma`](crate::gamma): gamma function $\Gamma(x)$
#[must_use]
#[inline]
pub fn pow_falling(x: f64, m: f64) -> f64 {
    // `poch(a, m)` amplifies the rounding error of `a` near the poles of Gamma(a) and Gamma(x + 1),
    // so it is only the last resort
    let a = x - m + 1.0;
    // Reflection (DLMF 5.5.3), where the sine of x - m isn't affected by the rounding of `a`:
    // -x poch(1 - x, m - 1) sin(pi (x - m)) / sin(pi x)
    let reflected = (a < 0.5 && x != x.floor())
        .then(|| poch(1.0 - x, m - 1.0))
        .filter(|p| p.is_normal());
    if let Some(p) = reflected {
        // -x / sin(pi x), which is -1 / pi if sin(pi x) is subnormal
        let s = cephes_sinpi(x);
        let r = if s.is_normal() { -x / s } else { -FRAC_1_PI };
        p * (sinpi_sub(x, m) * r)
    } else {
        // Gamma(x + 1) / Gamma(x + 1 - m), where x + 1 is exact near the poles of Gamma(x + 1)
        let q = poch(x + 1.0, -m);
        if q.is_normal() { 1.0 / q } else { poch(a, m) }
    }
}

/// Logarithm of the absolute value of [`pow_falling`], $\ln\abs{\fpow x m}$
///
/// $$\ln\abs{\fpow x m} = \ln\abs{\Gamma(x+1) \over \Gamma(x-m+1)}$$
///
/// Where both gamma functions have a pole, the limit is taken with $m$ fixed.
///
/// # See also
/// - [`pow_falling`]: falling factorial $\fpow x m$
/// - [`pow_rising_ln`]: logarithm of the absolute rising factorial
#[must_use]
pub fn pow_falling_ln(x: f64, m: f64) -> f64 {
    if m == 0.0 || !x.is_finite() || !m.is_finite() {
        return 0.0 - pow_rising_ln(x + 1.0, -m);
    }

    let (hi, lo) = two_sum(x, 1.0);
    0.0 - pow_rising_ln_finite(Dd { hi, lo }, -m)
}
