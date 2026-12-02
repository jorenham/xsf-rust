//! Translated into pure Rust from `xsf/cephes/poch.h` (scipy/xsf@09c93c7).
//!
//! Pochhammer symbol (a)_m = gamma(a + m) / gamma(a)

use core::f64::consts::{FRAC_1_PI, PI};

use crate::ext::ln_dd;
use crate::utils::{EGAMMA, LN_PI, is_nonpos_int, neg_one_pow, pow2};
use crate::xsf::cephes::beta::lgam_stirling_ratio;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64, two_sum};
use crate::xsf::cephes::lanczos::lgam_ratio_integrate;
use crate::xsf::cephes::{LGAM_STIRLING_MIN, gammasgn, lgam, lgam_ratio, psi};
use crate::xsf::loggamma::LOGGAMMA_STIRLING_COEFFS;
use crate::xsf::trig::{cephes_cospi, cephes_sinpi, sinpi_sub};

/// From here on, `m - 1` and `m + 1` aren't exact, and `m` is an even integer
const BIG: f64 = pow2(53);

/// `xsf::cephes::detail::is_nonpos_int`, which is false for `|x| >= 1e13`
fn is_small_nonpos_int(x: f64) -> bool {
    x <= 0.0 && x == x.ceil() && x.abs() < 1e13
}

pub(crate) fn poch(a: f64, mut m: f64) -> f64 {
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
        // Unlike in xsf (scipy/xsf#357), `lgam_ratio` avoids the cancellation in
        // lgam(a + m) - lgam(a) (below)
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

/// Natural logarithm of the absolute rising factorial.
///
/// $$\ln\abs{\rpow x d} = \ln\abs{\frac{\Gamma(x+d)}{\Gamma(x)}}$$
///
/// See [DLMF 5.2.5](https://dlmf.nist.gov/5.2.E5) for the Pochhammer symbol.
///
/// For finite arguments, a pole of just the denominator gives negative infinity, and a pole
/// of just the numerator gives positive infinity. At simultaneous poles the limit is taken
/// with $d$ fixed. Pole evaluation uses the exact sum $x+d$.
///
/// A NaN argument gives NaN. Otherwise $d=0$ gives zero. For $x=+\infty$ and finite nonzero $d$,
/// or $x=-\infty$ and nonzero integer $d$, the result is infinity with the sign of $d$.
/// For finite $x$ and infinite $d$, the result is negative infinity at a pole of $\Gamma(x)$
/// and positive infinity elsewhere if $d=+\infty$. All other infinite inputs give NaN.
///
/// # See also
/// - [`pow_rising`]: rising factorial $\rpow x d$
/// - [`gammaln`](crate::gammaln): natural logarithm of $\abs{\Gamma(x)}$
#[must_use]
pub fn pochln(x: f64, d: f64) -> f64 {
    if x.is_nan() || d.is_nan() {
        return f64::NAN;
    }
    if d == 0.0 {
        return 0.0;
    }
    if !x.is_finite() || !d.is_finite() {
        if x.is_infinite() && d.is_finite() && (x.is_sign_positive() || d.fract() == 0.0) {
            return f64::INFINITY.copysign(d);
        }
        if x.is_finite() {
            if is_nonpos_int(x) {
                return f64::NEG_INFINITY;
            }
            if d.is_sign_positive() {
                return f64::INFINITY;
            }
        }
        return f64::NAN;
    }
    if d == 1.0 {
        return x.abs().ln();
    }
    let (y, e) = two_sum(x, d);
    if y.is_infinite() {
        // The shifted argument can overflow while the log ratio remains finite.
        // A negative overflow here has two poles, since both inputs are large integers.
        let (x, step) = (x.abs(), d.abs());
        let l = (step / x).ln_1p();
        return (step * (x.ln() + l - 1.0) + x * l).copysign(d);
    }
    let y = Dd { hi: y, lo: e };
    let x_pole = is_nonpos_int(x);
    let y_pole = y.hi <= 0.0 && y.is_integer();
    if x_pole != y_pole {
        return if x_pole {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        };
    }
    let x = Dd::new(x);
    if d == -1.0 {
        let l = if e == 0.0 {
            y.hi.abs().ln()
        } else {
            ln_dd(y.abs()).hi
        };
        return -l + 0.0;
    }
    let (a, b) = if d > 0.0 { (x, y) } else { (y, x) };
    let step = d.abs();
    let value = if x_pole {
        // The ratio of residues at the two poles.
        pochln_forward(1.0 - b, 1.0 - a, step)
    } else if a.hi >= 4.0 || (a.hi >= -POCHLN_SHIFT && b.hi <= POCHLN_RECUR_MAX) {
        pochln_forward(a, b, step)
    } else if b.hi <= -0.5 {
        // Reflection leaves a positive Gamma ratio and the ratio of sines.
        let g = pochln_forward(1.0 - b, 1.0 - a, step);
        let s = log_sin_ratio(a, b, step);
        let result = g + s;
        if a.hi >= -128.0 && result.abs() < 0.5 * g.abs().max(s.abs()) {
            pochln_recur(a, b, step)
        } else {
            result
        }
    } else {
        log_abs_gamma(b) - log_abs_gamma(a)
    };
    if d > 0.0 { value } else { -value }
}

// Log Gamma difference for a <= b and b = a + d.
fn pochln_forward(a: Dd, b: Dd, d: f64) -> f64 {
    let x = a.hi;
    if x < 4.0 {
        if d >= 0.125 {
            let (g, h) = (log_abs_gamma(a), log_abs_gamma(b));
            let r = h - g;
            // Scale for cancellation in the reflection formula as well as in h - g.
            let t = (-x).max(0.0);
            let scale = (t * t.ln_1p()).max(1.0);
            if b.hi > POCHLN_RECUR_MAX || r.abs() >= 0.5 * (g.abs() + h.abs()).max(scale) {
                return r;
            }
        }
        return pochln_recur(a, b, d);
    }
    if d <= x * f64::EPSILON {
        return d * psi(x);
    }
    if d <= x / 20.0 {
        return lgam_ratio_integrate(x, d);
    }
    if x >= LGAM_STIRLING_MIN {
        let y = b.hi;
        // Both main terms are positive in this ordering.
        if d > f64::MAX / (y.ln() - 1.0) {
            return f64::INFINITY;
        }
        return lgam_stirling_ratio(x, d, y, b.lo - a.lo);
    }
    if d <= x / 4.0 {
        return pochln_recur(a, b, d);
    }
    if b.hi <= POCHLN_RECUR_MAX {
        lgam_ratio(x, d)
    } else {
        log_abs_gamma(b) - lgam(x)
    }
}

// At 32 the next Stirling term B_18 / (18 * 17 * x^17) is smaller than 2e-26.
const POCHLN_SHIFT: f64 = 32.0;
// Beyond 256 the log Gamma term dominates the possible contribution from a small argument.
const POCHLN_RECUR_MAX: f64 = 256.0;

fn pochln_recur(a: Dd, b: Dd, d: f64) -> f64 {
    if a.hi.abs().max(b.hi.abs()) <= f64::EPSILON / 4.0 {
        // Remove the pole at zero before taking the difference of the regular parts.
        return (log_abs_ratio(b, a, -d) - EGAMMA * d).hi;
    }
    if a.hi >= 0.5 && d <= f64::EPSILON * a.hi {
        // Retain the midpoint correction even at the zero of psi.
        return d * (psi(a.hi) + (a.lo + 0.5 * d) * crate::trigamma(a.hi));
    }
    if d.is_subnormal() {
        return d * psi(a.hi);
    }
    let n = (POCHLN_SHIFT - a.hi).ceil();
    let x = a + n;
    let y = b + n;
    let main = d * (ln_dd(y) - 1.0) + (x - 0.5) * log_abs_ratio(x, y, d);
    let corr = stirling_corr_difference(x.hi, y.hi, d);
    (0..n as u32)
        .map(f64::from)
        .fold(main + corr, |s, i| s - log_abs_ratio(a + i, b + i, d))
        .hi
}

// corr(y) - corr(x), with 1/y - 1/x = -d/(xy) factored out.
fn stirling_corr_difference(x: f64, y: f64, d: f64) -> f64 {
    let (u, v) = (x.recip(), y.recip());
    let (p, q) = LOGGAMMA_STIRLING_COEFFS
        .into_iter()
        .fold((0.0, 0.0), |(p, q), c| (p * v * v + c, q * u * u + p));
    -d * u * v * (p + u * (u + v) * q)
}

fn log_abs_ratio(a: Dd, b: Dd, d: f64) -> Dd {
    if d.abs() <= 0.5 * a.hi.abs() {
        // ln(1 + d/a), preserving d even if the endpoints rounded to the same value.
        let (_, k) = frexp_f64(a.hi);
        let r = Dd::new(d).ldexp(-k) / a.ldexp(-k);
        // The Taylor tail is below |r| * 2^-96.
        if r.hi.abs() <= 1.0 / 256.0 {
            let p = (2..=12)
                .rev()
                .fold(Dd::ZERO, |p, n| 1.0 / f64::from(n) - r * p);
            return r * (1.0 - r * p);
        }
        return ln_dd(r + 1.0);
    }
    ln_dd(b.abs()) - ln_dd(a.abs())
}

fn reduced(z: Dd) -> f64 {
    (z.hi - z.hi.round()) + z.lo
}

fn log_sin_ratio(a: Dd, b: Dd, d: f64) -> f64 {
    if d.fract() == 0.0 {
        return 0.0;
    }
    let t = reduced(a);
    let s = cephes_sinpi(t);
    if d <= 0.25 && d <= 0.25 * t.abs() {
        // sin(pi * (t + d)) - sin(pi * t) = pi d sinc(d/2) cos(pi * (t + d/2)).
        let h = 0.5 * d;
        return -((d / s) * (PI * crate::sinc(h) * cephes_cospi(t + h))).ln_1p();
    }
    s.abs().ln() - cephes_sinpi(reduced(b)).abs().ln()
}

fn log_abs_gamma(z: Dd) -> f64 {
    if z.hi < 0.5 {
        let t = reduced(z);
        let reflected = if t.abs() < f64::MIN_POSITIVE {
            -t.abs().ln()
        } else {
            LN_PI - cephes_sinpi(t).abs().ln()
        };
        reflected - log_abs_gamma(1.0 - z)
    } else {
        let v = lgam(z.hi);
        if z.lo == 0.0 || !v.is_finite() {
            v
        } else {
            v + z.lo * psi(z.hi)
        }
    }
}

/// Falling factorial $\fpow x m$
///
/// $$\fpow x m = {\Gamma(x+1) \over \Gamma(x-m+1)}$$
///
/// Note that there is no `scipy.special` analogue for this function, but it can be expressed in
/// terms of the rising factorial as `pow_rising(x - m + 1, m)`.
///
/// # See also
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
