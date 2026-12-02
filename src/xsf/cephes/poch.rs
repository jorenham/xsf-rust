//! Translated into pure Rust from `xsf/cephes/poch.h` (scipy/xsf@09c93c7).
//!
//! Pochhammer symbol (a)_m = gamma(a + m) / gamma(a)

use core::f64::consts::{FRAC_1_PI, PI};

use crate::ext::ln_dd;
use crate::utils::{EGAMMA, FRAC_PI_SQ_6, LN_PI, is_nonpos_int, neg_one_pow, pow2};
use crate::xsf::cephes::dd_real::{
    DoubleDouble as Dd, FRAC_PI_2_DD, LOG2, frexp_f64, quick_two_sum, two_sum,
};
use crate::xsf::cephes::gamma::{lgam_integrate, lgam_stirling_ratio};
use crate::xsf::cephes::psi::{psi_integrate_1_2, psi_with_residual};
use crate::xsf::cephes::{
    LGAM_STIRLING_MIN, gammasgn, lgam, lgam_ratio, lgam_ratio_integrate, psi,
};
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
    // Ordering keeps the residual calculation in range when the signs differ.
    let (y, e) = if x.abs() >= d.abs() {
        quick_two_sum(x, d)
    } else {
        quick_two_sum(d, x)
    };
    if y.is_infinite() {
        // A negative overflow has two poles, since both inputs are large integers.
        return pochln_large(x, d);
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
    // Below this step, d * ln(max(|x|, |x + d|)) is far from overflow.
    if d.abs() >= pow2(1013) {
        return pochln_large(x, d);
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
        if result.abs() < 0.5 * g.abs().max(s.abs()) {
            pochln_reflect(a, b, step)
        } else {
            result
        }
    } else {
        log_abs_gamma(b) - log_abs_gamma(a)
    };
    if d > 0.0 { value } else { -value }
}

// Stirling's leading terms in units of 2^1023. The omitted terms are below DD precision.
fn pochln_large(x: f64, d: f64) -> f64 {
    const SCALE: f64 = 0.5 * pow2(-1022);
    let (x, d) = (x * SCALE, d * SCALE);
    let (y, e) = two_sum(x, d);
    let (x, y) = (Dd::new(x), Dd { hi: y, lo: e });
    let (a, b) = if d > 0.0 { (x, y) } else { (y, x) };
    let (a, b) = if b.hi <= 0.0 { (-b, -a) } else { (a, b) };
    let log_minus_one = |z| ln_dd(z) + LOG2 * 1023.0 - 1.0;
    let value = if a.hi > 0.0 {
        d.abs() * log_minus_one(b) + a * log_abs_ratio(a, b, d.abs())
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

const PSI_ZERO: f64 = 1.461_632_144_968_362_2;

// Log Gamma difference for a <= b and b = a + d.
fn pochln_forward(a: Dd, b: Dd, d: f64) -> f64 {
    let x = a.hi;
    if x < 4.0 {
        return pochln_forward_small(a, b, d);
    }
    if d <= x * f64::EPSILON {
        return d * psi(x);
    }
    // At x >= 4, the (d / x)^8 quadrature error is below 3.4e-16 * d here.
    // At MAX, rounding the midpoint can put an intermediate node out of range.
    if d <= x / 20.0 && b.hi < f64::MAX {
        return lgam_ratio_integrate(x, d);
    }
    if x >= LGAM_STIRLING_MIN {
        return lgam_stirling_ratio(x, d, b.hi, b.lo - a.lo);
    }
    if d <= x / 4.0 {
        // At 16 the omitted Stirling difference is below 7e-22 * d.
        return pochln_shifted(a, b, d, 16.0).hi;
    }
    if b.hi <= POCHLN_RECUR_MAX {
        lgam_ratio(x, d)
    } else {
        lgam_with_residual(b) - lgam(x)
    }
}

#[inline(never)]
fn pochln_forward_small(a: Dd, b: Dd, d: f64) -> f64 {
    let x = a.hi;
    // Stay clear of cancellation around the zero of psi.
    if d <= x / 32.0 && x >= 0.5 && (x + 0.5 * d - PSI_ZERO).abs() >= 0.03125_f64.max(4.0 * d) {
        return pochln_integrate(a, b, d);
    }
    let (g, h) = (log_abs_gamma(a), log_abs_gamma(b));
    let r = h - g;
    // Scale for cancellation in the reflection formula as well as in h - g.
    let scale = if x < 0.0 {
        (-x * (-x).ln_1p()).max(1.0)
    } else {
        1.0
    };
    if b.hi > POCHLN_RECUR_MAX || r.abs() >= 0.5 * (g.abs() + h.abs()).max(scale) {
        return r;
    }
    pochln_recur(a, b, d)
}

fn pochln_integrate(a: Dd, b: Dd, d: f64) -> f64 {
    if d <= f64::EPSILON * a.hi {
        return pochln_recur(a, b, d);
    }
    // The midpoint error is quadratic in the step.
    if d <= a.hi * pow2(-29) {
        return (d * psi_with_residual(a + 0.5 * d)).hi;
    }
    if a.hi >= 1.0 && b.hi <= 2.0 {
        return psi_integrate_1_2(a, d);
    }
    let psi_at = |t| psi_with_residual(a + d * t);
    lgam_integrate(d, |t| psi_at(0.5 - t) + psi_at(0.5 + t)).hi
}

// At 32 the next Stirling term B_18 / (18 * 17 * x^17) is smaller than 2e-26.
const POCHLN_SHIFT: f64 = 32.0;
// Beyond 256 the log Gamma term dominates the possible contribution from a small argument.
const POCHLN_RECUR_MAX: f64 = 256.0;

#[inline(never)]
fn pochln_recur(a: Dd, b: Dd, d: f64) -> f64 {
    if d <= pow2(-24) && (a.hi - PSI_ZERO).abs() <= pow2(-24) {
        return pochln_near_psi_zero(a, d);
    }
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
    pochln_shifted(a, b, d, POCHLN_SHIFT).hi
}

#[inline(never)]
fn pochln_near_psi_zero(a: Dd, d: f64) -> f64 {
    // Keep three words of the root when the linear and quadratic terms cancel.
    const ROOT_LO: f64 = 9.549_995_429_965_697e-17;
    const ROOT_TAIL: f64 = 2.893_929_928_204_15e-33;
    // Taylor coefficients of psi at its zero, from the Hurwitz zeta values.
    const C1: Dd = Dd {
        hi: 0.967_672_245_447_621_2,
        lo: -3.387_874_303_038_943e-17,
    };
    const C2: Dd = Dd {
        hi: -0.442_763_168_983_592_1,
        lo: -2.468_596_825_880_88e-17,
    };
    const C3: f64 = 0.258_499_760_955_651;
    const C4: f64 = -0.163_942_705_442_406_52;
    // Average the Taylor series over the step using even powers of the half-width.
    let h = 0.5 * d;
    let m = Dd::new(a.hi - PSI_ZERO) + h + a.lo - ROOT_LO - ROOT_TAIL;
    let h2 = Dd::new(h) * h;
    let m2 = m * m;
    let mean = m * (C1 + C3 * (m2 + h2))
        + C2 * (m2 + h2 / 3.0)
        + C4 * (m2 * (m2 + 2.0 * h2) + h2 * h2 / 5.0);
    d * mean.hi
}

fn pochln_shifted(a: Dd, b: Dd, d: f64, shift: f64) -> Dd {
    let n = (shift - a.hi).ceil().max(0.0);
    let x = a + n;
    let y = b + n;
    let result = d * (ln_dd(y) - 1.0)
        + (x - 0.5) * log_abs_ratio(x, y, d)
        + stirling_corr_difference(x, y, d);
    let indices = (0..n as u32).map(f64::from);
    if n > 0.0 && d >= 1.0 / 256.0 {
        // Bound each ratio by 2^+-512 and each new product by 2^+-768.
        const SAFE: core::ops::RangeInclusive<f64> = pow2(-256)..=pow2(256);
        let product = indices.clone().try_fold(Dd::ONE, |p, i| {
            let (u, v) = ((a + i).abs(), (b + i).abs());
            (SAFE.contains(&p.hi) && SAFE.contains(&u.hi) && SAFE.contains(&v.hi))
                .then(|| p * (v / u))
        });
        if let Some(p) = product {
            return result - ln_dd(p);
        }
    }
    indices.fold(result, |s, i| s - log_abs_ratio(a + i, b + i, d))
}

// corr(y) - corr(x), with 1/y - 1/x = -d/(xy) factored out.
fn stirling_corr_difference(x: Dd, y: Dd, d: f64) -> Dd {
    // Low words of B_(2n) / (2n * (2n - 1)).
    const COEFFS_LO: [f64; 8] = [
        4.861760957508855e-19,
        2.2240044563805217e-19,
        1.0675702776872475e-19,
        3.6870174889237694e-20,
        5.36938218754726e-20,
        6.883823317368282e-22,
        1.0601087908747154e-19,
        4.625929269271485e-18,
    ];
    let (u, v) = (1.0 / x, 1.0 / y);
    let (u2, v2) = (u * u, v * v);
    let (p, q) = LOGGAMMA_STIRLING_COEFFS
        .into_iter()
        .zip(COEFFS_LO)
        .fold((Dd::ZERO, Dd::ZERO), |(p, q), (hi, lo)| (p * v2 + Dd { hi, lo }, q * u2 + p));
    -d * u * v * (p + u * (u + v) * q)
}

fn log_abs_ratio(a: Dd, b: Dd, d: f64) -> Dd {
    if d.abs() <= 0.5 * a.hi.abs() {
        // ln(1 + d/a), preserving d even if the endpoints rounded to the same value.
        let (_, k) = frexp_f64(a.hi);
        return log1p_dd(Dd::new(d).ldexp(-k) / a.ldexp(-k));
    }
    ln_dd(b.abs()) - ln_dd(a.abs())
}

fn log1p_dd(r: Dd) -> Dd {
    const COEFFS: [(f64, f64); 5] = [
        (1.0 / 11.0, -2.523234146875356e-18),
        (1.0 / 9.0, 6.1679056923619804e-18),
        (1.0 / 7.0, 7.93016446160826e-18),
        (1.0 / 5.0, -1.1102230246251566e-17),
        (1.0 / 3.0, 1.850371707708594e-17),
    ];
    if r.hi.abs() <= f64::EPSILON {
        return r - r * r.mul_pwr2(0.5);
    }
    if r.hi.abs() > 1.0 / 256.0 {
        return ln_dd(r + 1.0);
    }
    // Twice atanh(r / (2 + r)), with a relative tail below 2^-110.
    let u = r / (r.mul_pwr2(0.5) + 1.0);
    let t = u.mul_pwr2(0.5);
    let z = t * t;
    let p = COEFFS
        .into_iter()
        .fold(Dd::ZERO, |p, (hi, lo)| p * z + Dd { hi, lo });
    u * (z * p + 1.0)
}

fn pochln_reflect(a: Dd, b: Dd, d: f64) -> f64 {
    // Scale very short steps before cancellation to keep the residual in range.
    let step = d.max(pow2(-500));
    let g = pochln_shifted(1.0 - b, 1.0 - a, step, POCHLN_SHIFT);
    let t = reduced_dd(a);
    let s = if step <= 0.25 * t.hi.abs() {
        // Use the sine difference so a step below DD precision still contributes.
        let h = Dd::new(0.5 * step);
        let c = 0.5 - (t + h).abs();
        let cos = FRAC_PI_2_DD.mul_pwr2(2.0) * c * sincpi_dd(c);
        -log1p_dd((step / t) * (sincpi_dd(h) / sincpi_dd(t)) * cos)
    } else {
        let u = reduced_dd(b);
        ln_dd((t * sincpi_dd(t)).abs()) - ln_dd((u * sincpi_dd(u)).abs())
    };
    ((g + s) * (d / step)).hi
}

fn reduced_dd(z: Dd) -> Dd {
    let t = Dd::new(z.hi - z.hi.round()) + (z.lo - z.lo.round());
    t - t.hi.round()
}

fn sincpi_dd(t: Dd) -> Dd {
    // Taylor coefficients (-1)^n pi^(2n) / (2n + 1)! for |t| <= 1/2.
    const COEFFS: [(f64, f64); 17] = [
        (9.334912237173012e-22, 1.1236931034629124e-38),
        (-9.987905210635048e-20, -2.744333377375952e-37),
        (9.411473315855849e-18, 1.144790299439467e-34),
        (-7.743082723388031e-16, 9.117209625456688e-33),
        (5.507458912150965e-14, 2.6402920002328606e-30),
        (-3.3481335350440666e-12, -4.013513666328584e-29),
        (1.7165384749821432e-10, 8.501706692936653e-27),
        (-7.304711822217775e-09, 1.7231504593537484e-25),
        (2.5312174041370274e-07, 2.3636074197084703e-23),
        (-6.975873661656381e-06, 2.3386829645434924e-22),
        (0.000148428793031071, 7.156938521930286e-21),
        (-0.0023460810354558235, -1.6959772863819877e-19),
        (0.0261478478176548, 6.311763718038651e-19),
        (-0.19075182412208422, 4.4195856292634144e-18),
        (0.8117424252833536, 3.561384032141524e-17),
        (-1.6449340668482264, -3.040672350398476e-17),
        (1.0, 0.0),
    ];
    let z = t * t;
    COEFFS
        .into_iter()
        .fold(Dd::ZERO, |p, (hi, lo)| p * z + Dd { hi, lo })
}

fn reduced(z: Dd) -> f64 {
    (z.hi - z.hi.round()) + z.lo
}

fn log_sin_ratio(a: Dd, b: Dd, d: f64) -> f64 {
    if d.fract() == 0.0 {
        return 0.0;
    }
    let t = reduced(a);
    if d <= 0.5 * t.abs().min(1.0 - t.abs()) {
        // sin(pi * (t + d)) - sin(pi * t) = pi d sinc(d/2) cos(pi * (t + d/2)).
        let h = 0.5 * d;
        return -((d / cephes_sinpi(t)) * (PI * crate::sinc(h) * cephes_cospi(t + h))).ln_1p();
    }
    let u = reduced(b);
    if t.abs().max(u.abs()) <= pow2(-16) {
        let (t, u) = (reduced_dd(a).abs(), reduced_dd(b).abs());
        let diff = (t - u).hi;
        let log_ratio = if diff.abs() <= 0.5 * u.hi {
            (diff / u.hi).ln_1p()
        } else {
            (t.hi / u.hi).ln()
        };
        // log(sinc(t) / sinc(u)) to second order.
        return log_ratio - FRAC_PI_SQ_6 * diff * (t.hi + u.hi);
    }
    cephes_sinpi(t).abs().ln() - cephes_sinpi(u).abs().ln()
}

fn log_abs_gamma(z: Dd) -> f64 {
    if z.hi < 0.5 {
        let t = reduced(z);
        let reflected = if t.abs() < f64::MIN_POSITIVE {
            -t.abs().ln()
        } else {
            LN_PI - cephes_sinpi(t).abs().ln()
        };
        reflected - lgam_with_residual(1.0 - z)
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
