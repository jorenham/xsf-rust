//! Translated into pure Rust from `xsf/cephes/struve.h` (scipy/xsf@8b83283). Original header
//! comment appears below.
//!
//! Compute the Struve function.
//!
//! # Notes
//!
//! We use three expansions for the Struve function discussed in \[1\]:
//!
//! - power series
//! - expansion in Bessel functions
//! - asymptotic large-z expansion
//!
//! Rounding errors are estimated based on the largest terms in the sums.
//!
//! ``struve_convergence.py`` plots the convergence regions of the different
//! expansions.
//!
//! (i)
//!
//! Looking at the error in the asymptotic expansion, one finds that
//! it's not worth trying if z ~> 0.7 * v + 12 for v > 0.
//!
//! (ii)
//!
//! The Bessel function expansion tends to fail for |z| >~ |v| and is not tried
//! there.
//!
//! For Struve H it covers the quadrant v > z where the power series may fail to
//! produce reasonable results.
//!
//! (iii)
//!
//! The three expansions together cover for Struve H the region z > 0, v real.
//!
//! They also cover Struve L, except that some loss of precision may occur around
//! the transition region z ~ 0.7 |v|, v < 0, |v| >> 1 where the function changes
//! rapidly.
//!
//! (iv)
//!
//! The power series is evaluated in double-double precision. This fixes accuracy
//! issues in Struve H for |v| << |z| before the asymptotic expansion kicks in.
//! Moreover, it improves the Struve L behavior for negative v.
//!
//! # References
//!
//! \[1\] NIST Digital Library of Mathematical Functions
//!     <https://dlmf.nist.gov/11>
//!
//! ```text
//! Copyright (C) 2013  Pauli Virtanen
//!
//! Redistribution and use in source and binary forms, with or without
//! modification, are permitted provided that the following conditions are met:
//!
//! a. Redistributions of source code must retain the above copyright notice,
//!    this list of conditions and the following disclaimer.
//! b. Redistributions in binary form must reproduce the above copyright
//!    notice, this list of conditions and the following disclaimer in the
//!    documentation and/or other materials provided with the distribution.
//! c. Neither the name of Enthought nor the names of the SciPy Developers
//!    may be used to endorse or promote products derived from this software
//!    without specific prior written permission.
//!
//! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
//! AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
//! IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
//! ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDERS OR CONTRIBUTORS
//! BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY,
//! OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
//! SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
//! INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
//! CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
//! ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF
//! THE POSSIBILITY OF SUCH DAMAGE.
//! ```
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.

use core::f64::consts::{FRAC_2_SQRT_PI, TAU};

use crate::consts::SQRT_PI;
use crate::ext::{ln_dd, ln_gamma};
use crate::utils::neg_one_pow;
use crate::xsf::bessel::{cyl_bessel_j_f64, cyl_bessel_y_f64};
use crate::xsf::cephes::consts::{MAXLOG, MINLOG};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::{gammasgn, iv, lgam, pow_rgamma, rgamma};

const STRUVE_MAXITER: i32 = 10000;
const STRUVE_SUM_EPS: f64 = 1e-16; /* be sure we are in the tail of the sum */
const STRUVE_SUM_TINY: f64 = 1e-100;
// Unlike in xsf, return early only if accurate to about ε (instead of 1e-12), and else the
// best of the three expansions
const STRUVE_GOOD_EPS: f64 = 1e-15;
const STRUVE_ACCEPTABLE_EPS: f64 = 1e-7;
const STRUVE_ACCEPTABLE_ATOL: f64 = 1e-300;

/// `h^(v+k) / Gamma(v + dg) / exp(scale)` as `exp` of a double-double exponent, if normal
///
/// Unlike in xsf, this is used where `pow_rgamma` over- or underflows, instead of `exp` of the
/// exponent in f64, whose relative error is about `eps` times the (often large) exponent.
fn exp_rgamma_dd(h: f64, v: f64, k: i32, dg: f64, scale: f64) -> Option<f64> {
    // (skip the slow double-double where it over- or underflows anyway)
    let ln_t_approx = (v + f64::from(k)) * h.ln() - lgam(v + dg) - scale;
    if !(MINLOG..MAXLOG).contains(&ln_t_approx) {
        return None;
    }
    let v_dd = Dd::new(v);
    let (ln_g, sign, _) = ln_gamma(v_dd + dg)?;
    let ln_t = (v_dd + f64::from(k)) * ln_dd(h) - ln_g - scale;
    let t = sign * f64::from(ln_t.exp());
    t.is_normal().then_some(t)
}

/*
 * Large-z expansion for Struve H and L
 * https://dlmf.nist.gov/11.6.1, https://dlmf.nist.gov/11.6.2
 */
fn struve_asymp_large_z(v: f64, z: f64, is_h: bool, err: &mut f64) -> f64 {
    let sgn = if is_h { -1 } else { 1 };

    /* Asymptotic expansion divergenge point */
    let half_z = z / 2.0;
    let maxiter = if half_z <= 0.0 {
        0
    } else if half_z > f64::from(STRUVE_MAXITER) {
        STRUVE_MAXITER
    } else {
        half_z as i32
    };
    if maxiter == 0 {
        *err = f64::INFINITY;
        return f64::NAN;
    }

    /* Evaluate sum */
    let fallback = || {
        // Unlike in xsf, leave room for division by sqrt(π) past the Dd::exp limit.
        if is_h && let Some(t) = exp_rgamma_dd(half_z, v, -1, 0.5, 4.0_f64.ln()) {
            return (4.0 / SQRT_PI) * t;
        }
        (1.0 / SQRT_PI) * (-lgam(v + 0.5) + (v - 1.0) * half_z.ln()).exp() * gammasgn(v + 0.5)
    };
    let mut term = f64::from(-sgn)
        * pow_rgamma(half_z, v, -1, v + 0.5, 0.0)
            .or_else(|| exp_rgamma_dd(half_z, v, -1, 0.5, 0.0))
            .map_or_else(fallback, |t| t * (1.0 / SQRT_PI));
    let mut sum = term;
    let mut maxterm: f64 = 0.0;

    for n in 0..maxiter {
        term *= f64::from(sgn * (1 + 2 * n)) * (f64::from(1 + 2 * n) - 2.0 * v) / (z * z);
        sum += term;
        if term.abs() > maxterm {
            maxterm = term.abs();
        }
        if term.abs() < STRUVE_SUM_EPS * sum.abs() || term == 0.0 || !sum.is_finite() {
            break;
        }
    }

    /*
     * This error estimate is strictly speaking valid only for
     * n > v - 0.5, but numerical results indicate that it works
     * reasonably.
     */
    // Unlike in xsf, reject a partial sum that overflowed.
    *err = if sum.is_finite() {
        term.abs() + maxterm.abs() * STRUVE_SUM_EPS
    } else {
        f64::INFINITY
    };

    // Unlike in xsf, below the turning point the sum approximates H directly.
    if is_h && z >= v {
        // H_v = Struve K_v + Y_v, DLMF 11.2.5
        sum += cyl_bessel_y_f64(v, z);
    } else if !is_h {
        // L_v = M_v + I_v (DLMF 11.2.6), but use I_{-v}: then the full series is exact at
        // half-integer v (DLMF 11.4.2, 11.4.4). I_{-v} - I_v = (2/pi) sin(pi v) K_v(z)
        // (DLMF 10.27.2) can matter at finite z.
        sum += iv(-v, z);
    }

    sum
}

/*
 * Power series for Struve H and L
 * https://dlmf.nist.gov/11.2.1
 *
 * Starts to converge roughly at |n| > |z|
 */
fn struve_power_series(v: f64, z: f64, is_h: bool, err: &mut f64) -> f64 {
    let mut term;
    let mut sum;
    let scaleexp;
    let mut cdiv;
    let mut ctmp;

    let sgn = if is_h { -1 } else { 1 };

    let half_z = z / 2.0;
    let mut tmp = -lgam(v + 1.5) + (v + 1.0) * half_z.ln();
    if tmp < -600.0 || tmp > 600.0 {
        /* Scale exponent to postpone underflow/overflow */
        scaleexp = tmp / 2.0;
        tmp -= scaleexp;
    } else {
        scaleexp = 0.0;
    }

    let lead = pow_rgamma(half_z, v, 1, v + 1.5, scaleexp)
        .or_else(|| exp_rgamma_dd(half_z, v, 1, 1.5, scaleexp));
    term = FRAC_2_SQRT_PI * lead.unwrap_or_else(|| tmp.exp() * gammasgn(v + 1.5));
    sum = term;
    let mut maxterm: f64 = 0.0;

    let mut cterm = Dd::new(term);
    let mut csum = Dd::new(sum);
    // Unlike in xsf, z^2 is exact (instead of rounded) unless it or its rounding error under- or
    // overflows: the n-th term would have n times its rounding error, which cancellation amplifies
    let z2 = Dd::new(f64::from(sgn) * z) * Dd::new(z);
    let c2v = Dd::new(2.0 * v);

    for n in 0..STRUVE_MAXITER {
        /* cdiv = (3 + 2*n) * (3 + 2*n + 2*v)) */
        cdiv = Dd::new(f64::from(3 + 2 * n));
        ctmp = Dd::new(f64::from(3 + 2 * n));
        ctmp = ctmp + c2v;
        cdiv = cdiv * ctmp;

        /* cterm *= z2 / cdiv */
        cterm = cterm * z2;
        cterm = cterm / cdiv;

        csum = csum + cterm;

        term = f64::from(cterm);
        sum = f64::from(csum);

        if term.abs() > maxterm {
            maxterm = term.abs();
        }
        if term.abs() < STRUVE_SUM_TINY * sum.abs() || term == 0.0 || !sum.is_finite() {
            break;
        }
    }

    // Unlike in xsf, about the accumulated double-double rounding error (instead of 1e-22), unless
    // the leading term is `exp` of a large exponent, which loses about eps times the exponent
    let rel_err = if lead.is_some() { 1e-30 } else { 1e-22 };
    *err = term.abs() + maxterm.abs() * rel_err;

    if scaleexp != 0.0 {
        sum *= scaleexp.exp();
        *err *= scaleexp.exp();
    }

    if sum == 0.0 && term == 0.0 && v < 0.0 && !is_h {
        /* Spurious underflow */
        *err = f64::INFINITY;
        return f64::NAN;
    }

    sum
}

/*
 * Bessel series
 * https://dlmf.nist.gov/11.4.19
 */
fn struve_bessel_series(v: f64, z: f64, is_h: bool, err: &mut f64) -> f64 {
    let mut term = 0.0;

    if is_h && v < 0.0 {
        /* Works less reliably in this region */
        *err = f64::INFINITY;
        return f64::NAN;
    }

    let mut sum = 0.0;
    let mut maxterm: f64 = 0.0;

    let mut cterm = (z / TAU).sqrt();
    let half_z = if is_h { z / 2.0 } else { -z / 2.0 };
    let mut bessel = 0.0;

    for n in 0..STRUVE_MAXITER {
        let order = f64::from(n) + v + 0.5;
        bessel = if is_h {
            cyl_bessel_j_f64(order, z)
        } else {
            iv(order, z)
        };
        term = cterm * bessel / (f64::from(n) + 0.5);
        cterm *= half_z / f64::from(n + 1);
        sum += term;
        if term.abs() > maxterm {
            maxterm = term.abs();
        }
        if term.abs() < STRUVE_SUM_EPS * sum.abs() || term == 0.0 || !sum.is_finite() {
            break;
        }
    }

    *err = term.abs() + maxterm.abs() * 1e-16;

    /* Account for potential underflow of the Bessel functions */
    // Unlike in xsf, only if the last one is not normal: where they can underflow, they decrease
    // with n, so that any underflow implies that the last one is not normal
    if !bessel.is_normal() {
        *err += 1e-300 * cterm.abs();
    }

    sum
}

fn struve_hl(v: f64, z: f64, is_h: bool) -> f64 {
    let mut value = [0.0; 4];
    let mut err = [0.0; 4];
    let mut tmp;
    let n = (-v - 0.5) as i32;
    let is_neg_half_int = f64::from(n) == -v - 0.5 && n > 0;

    if z < 0.0 {
        let n = v as i32;
        if v == f64::from(n) {
            tmp = -neg_one_pow(n);
            return tmp * struve_hl(v, -z, is_h);
        }
        return f64::NAN;
    } else if z == 0.0 && !is_neg_half_int {
        // At orders -n - 1/2, H and L reduce to J and I of order n + 1/2 (DLMF 11.4.3-4), which
        // vanish at 0. Unlike in xsf, the identity below handles these orders when n fits in i32,
        // which keeps the sign of zero for H.
        if v < -1.0 && (v.is_infinite() || v % 1.0 != -0.5) {
            return gammasgn(v + 1.5) * f64::INFINITY;
        } else if v == -1.0 {
            return FRAC_2_SQRT_PI * rgamma(0.5);
        }
        return 0.0;
    }

    if is_neg_half_int {
        if is_h {
            return neg_one_pow(n) * cyl_bessel_j_f64(f64::from(n) + 0.5, z);
        }
        return iv(f64::from(n) + 0.5, z);
    }

    /* Try the asymptotic expansion */
    /* Exclude regions where our error estimation fails */
    if z >= v && z >= 0.7 * v + 12.0 {
        value[0] = struve_asymp_large_z(v, z, is_h, &mut err[0]);
        if err[0] < STRUVE_GOOD_EPS * value[0].abs() {
            return value[0];
        }
    } else {
        err[0] = f64::INFINITY;
    }

    // Unlike in xsf, try the expansion for H below v first.
    //
    // Its remainder after 85 integrations by parts (DLMF 11.5.1) is at most sqrt(π 85! 2^85)
    // (v/z²)^42 relative to the first term.
    let z2 = z * z;
    if is_h && z < v && z2.is_finite() && z2 >= 169.0 * v {
        return struve_asymp_large_z(v, z, is_h, &mut err[0]);
    }

    /* Try power series */
    value[1] = struve_power_series(v, z, is_h, &mut err[1]);
    if err[1] < STRUVE_GOOD_EPS * value[1].abs() {
        return value[1];
    }

    /* Try bessel series */
    if z.abs() < v.abs() + 20.0 {
        value[2] = struve_bessel_series(v, z, is_h, &mut err[2]);
        if err[2] < STRUVE_GOOD_EPS * value[2].abs() {
            return value[2];
        }
    } else {
        err[2] = f64::INFINITY;
    }

    /* Return the best of the three, if it is acceptable */
    let mut n = 0;
    if err[1] < err[n] {
        n = 1;
    }
    if err[2] < err[n] {
        n = 2;
    }
    if err[n] < STRUVE_ACCEPTABLE_EPS * value[n].abs() || err[n] < STRUVE_ACCEPTABLE_ATOL {
        return value[n];
    }

    /* Maybe it really is an overflow? */
    tmp = -lgam(v + 1.5) + (v + 1.0) * (z / 2.0).ln();
    if !is_h {
        tmp = tmp.abs();
    }
    if tmp > 700.0 {
        return f64::INFINITY * gammasgn(v + 1.5);
    }

    /* Failure */
    f64::NAN
}

pub(crate) fn struve_h(v: f64, z: f64) -> f64 {
    struve_hl(v, z, true)
}

pub(crate) fn struve_l(v: f64, z: f64) -> f64 {
    struve_hl(v, z, false)
}
