//! Translated into pure Rust from `xsf/loggamma.h` (scipy/xsf@cfcd469) and `xsf/zlog1.h`
//! (scipy/xsf@075f2a4). Original header comment appears below.
//!
//! An implementation of the principal branch of the logarithm of
//! Gamma. Also contains implementations of Gamma and 1/Gamma which are
//! easily computed from log-Gamma.
//!
//! Author: Josh Wilson
//!
//! Distributed under the same license as Scipy.
//!
//! References
//! ----------
//! \[1\] Hare, "Computing the Principal Branch of log-Gamma",
//!     Journal of Algorithms, 1997.
//!
//! \[2\] Julia,
//!     <https://github.com/JuliaLang/julia/blob/v0.6.4/base/special/gamma.jl>
//!     (unlike in xsf, a permalink to the last Julia release that contains it)
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.

use crate::consts::{LN_PI, LN_SQRT_TAU};
use crate::ext::{exp_rounded_times, ln_dd, ln_dd_series, split_exp};
use crate::utils::{integer_distance, is_nonpos_int, neg_if_odd, pow2};
use crate::xsf::c64::{C64, ViaC64, c64};
use crate::xsf::cephes::consts::{MAXGAM, MAXLOG, MINLOG};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64};
use crate::xsf::cephes::polevl::polevl;
use crate::xsf::complex::Num;
use crate::xsf::digamma::{negative_real_psi_sign, reflection_margin};
use crate::xsf::gamma::cgamma;
use crate::xsf::phase::{Quadrant, reduce_radians_dd};
use crate::xsf::specfun::gamma2_poly;
use crate::xsf::trig::{cephes_cospi, cephes_sinpi};
use crate::xsf::zeta::reflection_cos_sin;

use core::f64::consts::{FRAC_PI_2, LN_2, PI, TAU};
use num_complex::Complex;

const LOGGAMMA_SMALLX: f64 = 7.0;
const LOGGAMMA_SMALLY: f64 = 7.0;
pub(crate) const LOGGAMMA_TAYLOR_RADIUS: f64 = 0.2;
const LOGGAMMA_TAYLOR_RADIUS_SQ: f64 = LOGGAMMA_TAYLOR_RADIUS * LOGGAMMA_TAYLOR_RADIUS;

/// Stirling coefficients `B[2n] / (2n (2n - 1))`, highest degree first (DLMF 5.11.1).
pub(crate) const STIRLING_COEFFS: [f64; 8] = [
    -0.029_550_653_594_771_242,
    0.006_410_256_410_256_41,
    -0.001_917_526_917_526_917_6,
    0.000_841_750_841_750_841_7,
    -0.000_595_238_095_238_095_3,
    0.000_793_650_793_650_793_7,
    -0.002_777_777_777_777_778,
    1.0 / 12.0,
];

fn loggamma_stirling(z: C64) -> C64 {
    let rz = 1.0 / z;
    let rzz = rz / z;
    // Both callers have |z| > 7, so only the large-magnitude scaling in clog can apply.
    let logz = if z.linf_norm() <= f64::MAX / 2.0 {
        c64(z.re.hypot(z.im).ln(), z.im.atan2(z.re))
    } else {
        z.ln()
    };
    let mut w = (z - 0.5) * logz - z + LN_SQRT_TAU + rz * rzz.evalpoly(&STIRLING_COEFFS);
    if z.im.abs() <= z.re * f64::MIN_POSITIVE && !z.is_real() && z.re.is_finite() {
        // Unlike in xsf, which corrects only the leading terms by y (log(x) - 1/(2x)).
        // At this ratio the linear term y * ψ(x) (DLMF 5.2.2) resolves the imaginary component.
        w.im = z.im * crate::xsf::cephes::psi(z.re);
    }
    w
}

fn loggamma_recurrence(mut z: C64) -> C64 {
    /* Backward recurrence relation.
     *
     * See Proposition 2.2 in [1] and the Julia implementation [2].
     *
     */
    let mut signflips = 0;
    let mut sb = false;
    let mut shiftprod = z;

    z += 1.0;
    while z.re <= LOGGAMMA_SMALLX {
        shiftprod *= z;
        let nsb = shiftprod.im.is_sign_negative();
        signflips += i32::from(nsb && !sb);
        sb = nsb;
        z += 1.0;
    }
    loggamma_stirling(z) - shiftprod.ln() - f64::from(signflips) * TAU * C64::I
}

/* Taylor series for log-Gamma around z = 1.
 *
 * It is
 *
 * loggamma(z + 1) = -gamma*z + zeta(2)*z**2/2 - zeta(3)*z**3/3 ...
 *
 * where gamma is the Euler-Mascheroni constant.
 */
const LOGGAMMA_TAYLOR_COEFFS: [f64; 23] = [
    -0.043_478_266_053_040_26,
    0.045_454_556_293_204_67,
    -0.047_619_070_330_142_226,
    0.050_000_047_698_101_69,
    -0.052_631_679_379_616_66,
    0.055_555_767_627_403_614,
    -0.058_823_978_658_684_585,
    0.062_500_955_141_213_04,
    -0.066_668_705_882_420_46,
    0.071_432_946_295_361_33,
    -0.076_932_516_411_352_2,
    0.083_353_840_546_109,
    -0.090_954_017_145_829_04,
    0.100_099_457_512_781_8,
    -0.111_334_265_869_564_69,
    0.125_509_669_524_743_04,
    -0.144_049_896_768_846_1,
    0.169_557_176_997_408_2,
    -0.207_385_551_028_673_98,
    0.270_580_808_427_784_54,
    -0.400_685_634_386_531_43,
    0.822_467_033_424_113_2,
    -0.577_215_664_901_532_9,
];

/// `xsf::detail::loggamma_taylor`
pub(crate) fn loggamma_taylor<T: Num>(z: T) -> T {
    let z = z - 1.0;
    z * z.evalpoly(&LOGGAMMA_TAYLOR_COEFFS)
}

#[inline(never)]
fn cloggamma_taylor(z: C64) -> C64 {
    loggamma_taylor(z)
}

/// `xsf::detail::zlog1` from `xsf/zlog1.h` (original author: Josh Wilson, 2016)
fn zlog1_c64(mut z: C64) -> C64 {
    /* Compute log, paying special attention to accuracy around 1. We
     * implement this ourselves because some systems (most notably the
     * Travis CI machines) are weak in this regime. */
    let mut coeff = c64(-1.0, 0.0);
    let mut res = C64::ZERO;

    if (z - 1.0).norm() > 0.1 {
        return z.ln();
    }

    z -= 1.0;
    for n in 1..17 {
        coeff *= -z;
        res += coeff / f64::from(n);
        if (res / coeff).norm() < f64::EPSILON {
            break;
        }
    }
    res
}

fn uses_stirling(z: C64) -> bool {
    z.re > LOGGAMMA_SMALLX || z.im.abs() > LOGGAMMA_SMALLY
}

/// `xsf::loggamma` for complex `z`
pub(crate) fn cloggamma(z: C64) -> C64 {
    // Compute the principal branch of log-Gamma

    if z.is_nan() {
        return C64::NAN;
    }
    if z.is_real() && is_nonpos_int(z.re) {
        return C64::NAN;
    }
    if uses_stirling(z) {
        return if z.re == f64::INFINITY && z.is_real() {
            // Unlike in xsf, return the positive real-axis limit at infinity.
            z
        } else {
            loggamma_stirling(z)
        };
    }
    // Unlike in xsf, compare squared distances to avoid hypot rounding at the Taylor cutoff.
    if (z - 1.0).norm_sqr() < LOGGAMMA_TAYLOR_RADIUS_SQ {
        return cloggamma_taylor(z);
    }
    if (z - 2.0).norm_sqr() < LOGGAMMA_TAYLOR_RADIUS_SQ {
        // Recurrence relation and the Taylor series around 1.
        return zlog1_c64(z - 1.0) + cloggamma_taylor(z - 1.0);
    }
    if z.re < 0.1 {
        // Reflection formula; see Proposition 3.1 in [1]
        let tmp = TAU.copysign(z.im) * (0.5 * z.re + 0.25).floor();
        return c64(LN_PI, tmp) - z.sinpi().ln() - cloggamma(1.0 - z);
    }
    if !z.im.is_sign_negative() {
        // z.imag() >= 0 but is not -0.0
        return loggamma_recurrence(z);
    }
    loggamma_recurrence(z.conj()).conj()
}

fn scaled_stirling_terms(z: C64, exponent: i32) -> (Dd, Dd, Dd, Dd) {
    let scale = pow2(exponent);
    let x = Dd::new(z.re / scale);
    let y = Dd::new(z.im / scale);
    let log_r_minus_one = (x * x + y * y).sqrt().log() + (Dd::LN_2 * f64::from(exponent) - 1.0);
    (x, y, log_r_minus_one, y.atan2(x))
}

fn cloggamma_public(z: C64) -> C64 {
    let mut w = cloggamma(z);
    // Unlike in xsf, the public loggamma recomputes overflowing Stirling
    // components using the leading term z * (log(z) - 1) (DLMF 5.11.1),
    // with scaling and double-double intermediates.
    if !w.is_finite() && z.is_finite() && uses_stirling(z) {
        // Scale by the largest finite power of two so both coordinates have magnitude below 2.
        const SCALE_EXPONENT: i32 = f64::MAX_EXP - 1;
        const SCALE: f64 = pow2(SCALE_EXPONENT);
        let (x, y, log_r_minus_one, arg) = scaled_stirling_terms(z, SCALE_EXPONENT);
        if !w.re.is_finite() {
            w.re = (x * log_r_minus_one - y * arg).hi * SCALE;
        }
        if !w.im.is_finite() {
            w.im = (y * log_r_minus_one + x * arg).hi * SCALE;
        }
    }
    w
}

fn stirling_real_error(z: C64) -> f64 {
    let ln_z = z.ln();
    let scaled = 4.0 * f64::EPSILON * z;
    scaled.re.abs() * (ln_z.re + 1.0) + scaled.im.abs() * ln_z.im.abs()
}

fn rgamma_magnitude_overflows(z: C64, log_magnitude: f64) -> bool {
    if log_magnitude - stirling_real_error(z) > MAXLOG {
        return true;
    }
    // Near cancellation, compare the scaled real terms of DLMF 5.11.1 before exponentiating.
    let exponent = frexp_f64(z.linf_norm()).1 - 1;
    let (x, y, log_r_minus_one, arg) = scaled_stirling_terms(z, exponent);
    let limit = (MAXLOG + LN_SQRT_TAU - 0.5 * (log_r_minus_one + 1.0)).ldexp(-exponent);
    y * arg - x * log_r_minus_one > limit
}

const MIN_HEIGHT: f64 = 32.0;
const MIN_REAL: f64 = 20.0;
const LN_MIN_NORMAL: f64 = (f64::MIN_EXP - 1) as f64 * LN_2;
const ROTATION_ERROR: f64 = 8.0 * f64::EPSILON;
// At |Im z| >= 10 the reflection correction exp(-2π |Im z|) is below 6e-28.
const REFLECTION_FREE_HEIGHT: f64 = 10.0;

#[inline]
pub(super) fn gamma_complex<const RECIPROCAL: bool>(z: C64) -> C64 {
    let ordinary: fn(C64) -> C64 = if RECIPROCAL { crgamma } else { cgamma };
    let height = z.im.abs();
    if height >= MIN_HEIGHT || (z.re.abs() >= MIN_REAL && height >= f64::MIN_POSITIVE) {
        gamma_stirling(z, RECIPROCAL, ordinary)
    } else if -MIN_REAL < z.re && z.re <= 0.0 && height <= 0.5 && !z.is_real() {
        // Unlike in xsf, recur directly (DLMF 5.5.1) so adding multiples of π in log Γ cannot erase
        // the small phase. Reduce both components to [-1/2, 1/2] for the series at 1.
        let mut w = z;
        let mut prod = C64::ONE;
        while w.re < -0.5 {
            prod *= w;
            w += 1.0;
        }
        prod *= gamma2_poly(w, None);
        if RECIPROCAL {
            prod * w
        } else {
            // At a pole, Im(1/prod) scales as y ψ(n + 1)/n!. Scale past 20! before dividing by iy.
            const SCALE: f64 = pow2(64);
            (SCALE / prod) / (SCALE * w)
        }
    } else if height >= pow2(-26) && z.re.abs() < MIN_REAL {
        // Unlike in xsf, retain both log residuals through exponentiation. Keep the existing
        // near-axis paths below sqrt(ε), where a small component can need separate treatment.
        gamma_shifted::<RECIPROCAL>(z)
    } else {
        ordinary(z)
    }
}

/// Unlike in xsf, carry the Stirling residuals into the exponential.
#[cold]
fn gamma_stirling(z: C64, reciprocal: bool, ordinary: fn(C64) -> C64) -> C64 {
    // Bound the phase and leave margin beyond MAXLOG - MINLOG for the estimate.
    const MAX_COORDINATE: f64 = pow2(20);
    const LOG_MAGNITUDE_CUTOFF: f64 = 1500.0;
    // Unlike in xsf, which exponentiates the branch-adjusted loggamma (reflected only for
    // |Im z| <= 7), reflect near the negative real axis directly (DLMF 5.5.3).
    let reflect = z.re < 0.0 && z.im.abs() < MIN_HEIGHT;
    if reflect && let Some(w) = gamma_first_order(z, reciprocal) {
        return w;
    }
    let w = if reflect { -z } else { z };
    if !w.is_finite() || w.linf_norm() > MAX_COORDINATE {
        return ordinary(z);
    }
    // Below this bound |w| < -MINLOG, so ln |w| < 7 and |arg w| <= π (DLMF 5.11.1).
    if 6.0 * w.re.abs() + 3.5 + PI * w.im.abs() >= -MINLOG {
        let leading = (w - 0.5) * w.ln() - w;
        // Unlike in xsf, stop when both components underflow or overflow. Allow 1 for ln sqrt(2π)
        // and 1/|w| for the phase correction starting at 1/(12w) and rounding (DLMF 5.11.1).
        if !reflect && leading.re.abs() > 1.0 - MINLOG {
            let l = if reciprocal { -leading } else { leading };
            let (sin, cos) = l.im.sin_cos();
            if sin.abs().min(cos.abs()) * w.linf_norm() > 1.0 {
                return c64(cos, sin).mul_exp(l.re);
            }
        }
        if leading.re.abs() > LOG_MAGNITUDE_CUTOFF {
            return ordinary(z);
        }
    }
    let (log_abs, phase, turns) = stirling_polar::<2>(z, reflect, reciprocal);
    let (sin, cos) = phase.sin_cos();
    // Unlike in xsf, retry with full precision near component overflow or underflow. Allow one log
    // unit below MAXLOG. For a normal magnitude a component can round to zero only within ε/2 of an
    // axis, covered by the rotation margin in exp_stirling.
    let value = if log_abs.hi >= MAXLOG - 1.0
        || log_abs.hi < LN_MIN_NORMAL
        || sin.abs().min(cos.abs()) <= ROTATION_ERROR
    {
        let (log_abs, phase, _) = stirling_polar::<6>(z, reflect, reciprocal);
        let value = exp_stirling(log_abs, phase);
        // Unlike in xsf, avoid the reflected phase error in a lone finite component.
        if reciprocal
            && reflect
            && z.im.abs() >= REFLECTION_FREE_HEIGHT
            && value.re.is_infinite() != value.im.is_infinite()
        {
            let (l, p, _) = stirling_polar::<6>(z, false, true);
            return exp_stirling(l, p);
        }
        value
    } else {
        exp_rotated(log_abs, c64(cos, sin))
    };
    let (re, im) = Quadrant::from_index(turns).rotate(value.im, value.re);
    c64(re, im)
}

/// Log magnitude, phase and quarter turns of Γ(z) or its reciprocal.
fn stirling_polar<const N: usize>(z: C64, reflect: bool, reciprocal: bool) -> (Dd, Dd, u64) {
    let w = if reflect { -z } else { z };
    let (log_abs, phase, _) = stirling_dd::<N>(Dd::new(w.re), Dd::new(w.im), reflect);
    let (log_abs, phase, turns) = if reflect {
        // Γ(z) = π / (i^k g Γ(1 - z)) with i^k g = sin(πz) and |arg g| ≤ π/4
        let sin = z.sinpi();
        let turns = match (sin.im.abs() <= sin.re.abs(), sin.re < 0.0, sin.im < 0.0) {
            (true, false, _) => 0,
            (false, _, false) => 1,
            (true, true, _) => 2,
            (false, _, true) => 3,
        };
        let (re, im) = Quadrant::from_index(4 - turns).rotate(sin.im, sin.re);
        // sin(πz) rounds π y; add the first-order change i δ cot(πz) of its logarithm.
        let delta = (Dd::FRAC_PI_2.mul_pwr2(2.0) * z.im - PI * z.im).hi;
        let cot = z.cospi() / sin;
        (
            Dd::LN_PI - ln_dd(sin.norm()) + delta * cot.im - log_abs,
            -(Dd::new(im).atan2_stirling(Dd::new(re)) + delta * cot.re + phase),
            turns,
        )
    } else {
        (log_abs, phase, 0)
    };
    if reciprocal {
        (-log_abs, -phase, turns)
    } else {
        (log_abs, phase, 4 - turns)
    }
}

/// Unlike in xsf, which exponentiates log Γ(z), Γ(x + iy) ≈ Γ(x) (1 + iyψ(x)) to first order in y,
/// for x < 0 (DLMF 5.2.2).
fn gamma_first_order(z: C64, reciprocal: bool) -> Option<C64> {
    // ψ'(x) < π²/sin²(πx) ≤ (π/(2d))² for the distance d from x to the nearest pole, and likewise
    // |ψ⁽ⁿ⁾(x)|/n! < (π/(2d))ⁿ⁺¹ for the higher Taylor coefficients (DLMF 5.15.1).
    //
    // With t = |y| max(|ψ(x)|, π/(2d)), the error of the first-order term is then below t² in Re
    // and t³ in Im, relative to Γ(x). So both parts are within ε/4 where t³ ≤ ε/4 |yψ(x)|, which
    // needs t ≤ √(ε/4) = 2^-27.
    const SQRT_QUARTER_EPS: f64 = pow2(-27);
    let (x, height) = (z.re, z.im.abs());
    let pole_term = height * FRAC_PI_2 / integer_distance(x);
    // (with Γ(1 - x) finite)
    if !(x > 1.0 - MAXGAM && pole_term <= SQRT_QUARTER_EPS) {
        return None;
    }
    // ψ(x) = ψ(1 - x) - π cot(πx) (DLMF 5.5.4), with ψ(1 - x) from the derivative of Stirling's
    // series for ln Γ(1 - x) (DLMF 5.11.2)
    let (log_abs, _, log_w) = stirling_dd::<2>(Dd::new(-x), Dd::ZERO, true);
    let rw2 = (x * x).recip();
    let coeffs = &STIRLING_COEFFS[2..];
    let dtail = coeffs
        .iter()
        .zip((1..2 * coeffs.len()).rev().step_by(2))
        .fold(0.0, |s, (c, k)| (s - k as f64 * c) * rw2);
    let (sin, pi) = (cephes_sinpi(x), Dd::FRAC_PI_2.mul_pwr2(2.0));
    let psi = log_w - pi * (cephes_cospi(x) / sin) + (dtail - 0.5 / x);
    // Near the zeros of ψ, where its terms cancel, take them in double-double.
    let psi = if psi.hi.abs() > reflection_margin(log_w.hi) {
        psi
    } else {
        let (cos, sin) = reflection_cos_sin(Dd::new(2.0 * x));
        log_w - pi * (cos / sin) - Dd::new(0.5) / x + dtail
    };
    // 1/Γ(x + iy) ≈ (1/Γ(x)) (1 - iyψ(x))
    let phase = (psi * if reciprocal { -z.im } else { z.im }).hi;
    if phase.abs().max(pole_term).powi(3) > f64::EPSILON / 4.0 * phase.abs() {
        return None;
    }
    // Γ(x) = π / (sin(πx) Γ(1 - x)) (DLMF 5.5.3)
    let (l, m) = if reciprocal {
        (log_abs, Dd::new(sin).quick_div(pi))
    } else {
        (-log_abs, pi.quick_div(Dd::new(sin)))
    };
    // Unlike in xsf, use a mixed-precision exponential.
    let (r, e) = split_exp(l, 0);
    let re = (m * r.exp_reduced()).ldexp_rounded(e);
    (re.is_normal() && phase.is_normal()).then(|| c64(re, re * phase))
}

/// log Γ(z), or log Γ(z + 1) if `plus_one`. Unlike in xsf, also return ln |z|.
#[allow(clippy::inline_always)]
#[inline(always)] // Drop the phase for real arguments in gamma_first_order.
fn stirling_dd<const N: usize>(x: Dd, y: Dd, plus_one: bool) -> (Dd, Dd, Dd) {
    let z = c64(x.hi, y.hi);
    let norm_sqr = if N == 1 {
        // Unlike in xsf, accumulate the bounded squared norm with one final normalization.
        Dd::dot([(x, x), (y, y)])
    } else {
        x * x + y * y
    };
    // Unlike in xsf, keep the cubic term in double-double outside the box. At |r| <= 1/25 the f64
    // tail of atanh(r) starts below 2^-25 (DLMF 4.38.5). Even scaled by MAX_COORDINATE = 2^20, its
    // rounding error is below ε in both log magnitude and phase.
    let log_r = ln_dd_series::<N>(norm_sqr).mul_pwr2(0.5);
    let (arg, tail) = if N == 1 {
        // Unlike in xsf, use Horner for the full correction at these bounded arguments to avoid
        // fused multiply-add calls in the small terms.
        let inv_norm_sqr = z.norm_sqr().recip();
        let rz = z.conj() * inv_norm_sqr;
        (y.atan2_small(x, inv_norm_sqr), rz * polevl(rz * rz, &STIRLING_COEFFS))
    } else {
        let rz = 1.0 / z;
        // At |z| >= 32 the two omitted stored terms total less than 2e-22 in magnitude, and at
        // |z| >= MIN_REAL = 20 less than |B14|/(14*13*20^13) + |B16|/(16*15*20^15) < 7.9e-20.
        (y.atan2_stirling(x), rz * (rz * rz).evalpoly(&STIRLING_COEFFS[2..]))
    };
    let xm = x + if plus_one { 0.5 } else { -0.5 };
    let log_abs = Dd::dot([(xm, log_r), (-y, arg), (-x, Dd::ONE)]) + Dd::LN_SQRT_TAU + tail.re;
    let phase = Dd::dot([(y, log_r - 1.0), (xm, arg)]) + tail.im;
    (log_abs, phase, log_r)
}

/// Unlike in xsf, apply the recurrence product outside the exponential and retain both log
/// residuals.
fn gamma_shifted<const RECIPROCAL: bool>(z: C64) -> C64 {
    // At |z| >= 10 the first omitted Stirling term is below 2e-18. On the left also require
    // |Im z| >= 10 for a negligible reflection correction.
    const MIN: f64 = REFLECTION_FREE_HEIGHT;
    let n = if z.im.abs() < MIN && z.re < MIN {
        (MIN - z.re).ceil() as i32
    } else {
        0
    };
    // Unlike in xsf, carry the rounding error of the shift into log Γ.
    let x = Dd::new(z.re) + f64::from(n);
    let (l, p, _) = stirling_dd::<1>(x, Dd::new(z.im), false);
    let product = (0..n).fold(C64::ONE, |a, k| a * (z + f64::from(k)));
    let (s, c) = p.hi.sin_cos();
    let rotation = c64(c - s * p.lo, s + c * p.lo);
    if RECIPROCAL {
        (product * rotation.conj()) * ((-l.hi).exp() * (1.0 - l.lo))
    } else {
        rotation * (l.hi.exp() * (1.0 + l.lo)) / product
    }
}

fn exp_stirling(log_abs: Dd, phase: Dd) -> C64 {
    let (sin, cos) = phase.sin_cos();
    let limit = if log_abs.hi >= MAXLOG - 1.0 {
        (MAXLOG - log_abs.hi).exp()
    } else if log_abs.hi < LN_MIN_NORMAL {
        (MINLOG - log_abs.hi).exp()
    } else {
        0.0
    };
    let gap = (cos.abs() - limit).abs().min((sin.abs() - limit).abs());
    // Cover absolute rotation error and rounding in the logarithms, including near the axes.
    if limit <= 2.0 && gap <= ROTATION_ERROR * (1.0 + MINLOG.abs() * limit) {
        return exp_stirling_at_edge(log_abs, phase);
    }
    let rotation = c64(cos, sin);
    if log_abs.hi < LN_MIN_NORMAL {
        // Defer subnormal rounding until after applying the rotation.
        const SCALE: i32 = f64::MAX_EXP / 2;
        let scaled = log_abs + f64::from(SCALE) * Dd::LN_2;
        return pow2(-SCALE) * exp_rotated(scaled, rotation);
    }
    exp_rotated(log_abs, rotation)
}

fn exp_rotated(log_abs: Dd, rotation: C64) -> C64 {
    (rotation * (1.0 + log_abs.lo)).mul_exp(log_abs.hi)
}

#[cold]
fn exp_stirling_at_edge(log_abs: Dd, phase: Dd) -> C64 {
    let (r, q) = reduce_radians_dd(phase.hi);
    let r = r + phase.lo;
    let step = i32::from(r.abs() > Dd::FRAC_PI_2.mul_pwr2(0.5)) * r.hi.signum() as i32;
    let (cos, sin) =
        Quadrant::from_index((q + step) as u64).cos_sin_dd(r - f64::from(step) * Dd::FRAC_PI_2);
    let scale = |r: Dd| {
        if r.hi == 0.0 {
            r.hi
        } else {
            exp_rounded_times(log_abs, r)
        }
    };
    c64(scale(cos), scale(sin))
}

/// `exp(w)` for `w = +-loggamma(z)`, with only the magnitude where the computed `Im(w)` is
/// non-finite
#[inline(never)]
pub(crate) fn exp_loggamma(w: C64, z: C64) -> C64 {
    if !w.re.is_finite() || w.im.is_finite() {
        return w.exp();
    }
    // Rounding in (z - 1/2)*ln(z) - z (DLMF 5.11.1) moves Re(w) by less than
    // 4*ε*(|x|*(ln|z| + 1) + |y|*|arg z|). Im(w) overflows only for |z| > 1e305, where this
    // bound is far beyond the range of exp, so a larger |Re(w)| means 0, or inf + NaN i like
    // C's cexp(inf + i inf). This assumes round-to-nearest and errors of about one ulp in
    // hypot, ln and atan2, which leave an error below 3.5*ε times the same scale.
    let tol = stirling_real_error(z);
    if w.re < -tol {
        // (with the sign of conj(Γ(z)) = Γ(conj(z)))
        c64(0.0, 0.0f64.copysign(z.im))
    } else if w.re > tol {
        c64(f64::INFINITY, f64::NAN)
    } else {
        C64::NAN
    }
}

/// `1/Gamma(z)` for `Re(z) <= -2^53` and `Im(z) != 0`, where its reflected phase resolves the
/// signs of the overflowing components
pub(crate) fn rgamma_large_negative(z: C64) -> Option<C64> {
    // Here the real part is an even integer, so sin(π*z) = i*sinh(π*Im(z)).
    // For z = -N + iy with |y| ≤ √ε*N, replacing Im(log Γ(N + 1 - iy)) with
    // -y*ln(N) errs by about |y|/(2N) + |y|^3/(6N^2) (DLMF 5.11.1), at most ε*|y|.
    if !(z.re <= -pow2(53) && z.re.is_finite() && z.im.abs() <= -z.re * f64::EPSILON.sqrt()) {
        return None;
    }
    let phase = -z.im * (-z.re).ln();
    let sign = z.im.signum();
    // The reflected magnitude forces overflow in both components, even for subnormal y.
    // Near zero the signs follow directly from the quadrant.
    if phase.abs() <= 0.5 {
        return Some(c64(f64::INFINITY, f64::INFINITY.copysign(sign)));
    }
    let (sin, cos) = phase.sin_cos();
    // The rounding of ln(N) and of the product, and the omitted terms above, shift the
    // phase by less than 2*ε*|phase|, so the signs hold beyond that.
    (sin.abs().min(cos.abs()) > 2.0 * f64::EPSILON * phase.abs())
        .then(|| c64(f64::INFINITY.copysign(-sign * sin), f64::INFINITY.copysign(sign * cos)))
}

/// `xsf::rgamma` for complex `z`
fn crgamma(z: C64) -> C64 {
    const MIN_REAL: f64 = -178.0;

    // Unlike in xsf, keep the limit 0 at positive real infinity.
    if !z.is_finite() && z != c64(f64::INFINITY, 0.0) {
        return C64::NAN;
    }
    // Compute 1/Gamma(z) using loggamma.
    if z.is_real() && is_nonpos_int(z.re) {
        // Zeros at 0, -1, -2, ...
        return C64::ZERO;
    }
    // Unlike in xsf, keep the directional imaginary zero on the negative real axis.
    let psi_negative = if z.is_real() && z.re < 0.0 {
        negative_real_psi_sign(z.re)
    } else {
        None
    };
    // Unlike in xsf, match the compensated real reciprocal on both sides of zero.
    if let Some(psi_negative) = psi_negative {
        let re = crate::xsf::cephes::rgamma_with_subnormals(z.re);
        if re.is_finite() && re != 0.0 {
            let derivative_negative = re.is_sign_negative() == psi_negative;
            return c64(re, if derivative_negative { -z.im } else { z.im });
        }
    } else if MIN_REAL < z.re && z.re < MAXGAM && z.is_real() {
        // The real 1/Gamma is more accurate, and does not underflow or overflow too early here.
        return c64(crate::xsf::cephes::rgamma_with_subnormals(z.re), z.im);
    }
    // Unlike in xsf, recover the signs from the reflected phase (DLMF 5.5.3).
    if let Some(w) = rgamma_large_negative(z) {
        return w;
    }
    // Unlike in xsf, reflect at a nonpositive integer before forming the complex phase.
    if (f64::MIN_POSITIVE..=pow2(-27)).contains(&z.im.abs())
        && z.re >= -170.0
        && is_nonpos_int(z.re)
    {
        let w = 1.0 - z.re;
        // Through 170!, the real gamma factor is finite. For this |y| the omitted
        // terms change the leading components by less than 2^-50 relative.
        let im = crate::xsf::cephes::gamma(w) * neg_if_odd(z.re, z.im);
        let re = (im * crate::xsf::cephes::psi(w)) * z.im;
        // Preserve the existing result near the subnormal and zero boundaries.
        if re.abs() >= 2.0 * f64::MIN_POSITIVE {
            return c64(re, im);
        }
    }
    // Unlike in xsf, keep only the magnitude where the computed Im(log Γ) is non-finite, and
    // exp(-log Γ) where Re(log Γ) = +inf.
    let w = -cloggamma(z);
    let value = exp_loggamma(w, z);
    // Unlike in xsf, keep only the magnitude on overflow if the Stirling phase is unresolved.
    // At |Im(w)| ≥ 2^53 in DLMF 5.11.1, its binary64 spacing is at least 2 radians (> π/2).
    if (pow2(53)..f64::INFINITY).contains(&w.im.abs())
        && uses_stirling(z)
        && (value.re.is_infinite() || value.im.is_infinite())
        && rgamma_magnitude_overflows(z, w.re)
    {
        c64(f64::INFINITY, f64::NAN)
    } else {
        value
    }
}

pub trait LogGammaArg: crate::sealed::Sealed {
    fn xsf_loggamma(self) -> Self;
    fn xsf_rgamma(self) -> Self;
}

impl LogGammaArg for f64 {
    #[inline]
    fn xsf_loggamma(self) -> f64 {
        if self < 0.0 {
            return f64::NAN;
        }
        // Unlike in xsf, `lgam` itself uses the Taylor series near its zeros at 1 and 2
        crate::xsf::cephes::lgam(self)
    }

    #[inline]
    fn xsf_rgamma(self) -> f64 {
        // Unlike in xsf, return NaN at -infinity, where there is no limit.
        if self == f64::NEG_INFINITY {
            f64::NAN
        } else {
            crate::xsf::cephes::rgamma_with_subnormals(self)
        }
    }
}

impl LogGammaArg for Complex<f64> {
    #[inline]
    fn xsf_loggamma(self) -> Self {
        self.via(cloggamma_public)
    }

    #[inline]
    fn xsf_rgamma(self) -> Self {
        self.via(gamma_complex::<true>)
    }
}

/// Principal branch of the logarithm of $\Gamma(z)$
///
/// Corresponds to [`scipy.special.loggamma`][loggamma].
///
/// [loggamma]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.loggamma.html
///
/// # Definition
///
/// $$
/// \ln \Gamma(z), \qquad \Gamma(z) = \int_0^\infty t^{z-1} e^{-t} \dd t
/// $$
///
/// where $\ln \Gamma$ is real for $z > 0$ and extends to the complex plane by analytic
/// continuation, with a branch cut along the negative real axis, and $\Gamma$ is the gamma function
/// [^DLMF].
///
/// - $e^{\ln \Gamma(z)} = \Gamma(z)$, but $\ln \Gamma(z)$ can differ from the principal logarithm
///   of $\Gamma(z)$ by a multiple of $2 \pi i$.
/// - Returns `NaN` for `f64` $x < 0$.
///
/// # See also
/// - [`gamma`](crate::gamma): gamma function $\Gamma(z)$
/// - [`gammaln`](crate::gammaln): logarithm of the absolute value of the gamma function,
///   $\ln\abs{\Gamma(x)}$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/5.2.E1>.
#[doc(alias = "lgamma", alias = "ln_gamma", alias = "log_gamma")]
#[inline]
pub fn loggamma<T: LogGammaArg>(z: T) -> T {
    z.xsf_loggamma()
}

/// Reciprocal gamma function $1 / \Gamma(z)$ for real or complex argument
///
/// Corresponds to [`scipy.special.rgamma`][rgamma].
///
/// [rgamma]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.rgamma.html
///
/// # Definition
///
/// $$
/// \mathrm{rgamma}(z) = \frac{1}{\Gamma(z)}
/// $$
///
/// where $\Gamma$ is the gamma function, so that $1 / \Gamma$ is entire with zeros at $z = 0, -1,
/// -2, \ldots$ [^DLMF].
///
/// - For complex `x + i y` with `y = ±0` on the negative real axis away from stationary points, the
///   imaginary zero of a finite, nonzero result follows the sign of `y * (1/Γ)′(x)`.
/// - For complex `x + i y` with `y = ±0` on the positive real axis where Γ(x) does not overflow,
///   the input imaginary zero is preserved.
/// - Returns `inf + NaN i` where $\abs{1 / \Gamma(z)}$ overflows and its phase cannot be resolved.
///
/// # See also
/// - [`gamma`](crate::gamma): gamma function $\Gamma(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/5.2.i>.
#[inline]
pub fn rgamma<T: LogGammaArg>(z: T) -> T {
    z.xsf_rgamma()
}
