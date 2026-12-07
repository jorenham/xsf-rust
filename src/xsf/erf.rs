//! The `voigt_profile` is translated into pure Rust from `xsf/erf.h` (scipy/xsf@09c93c7), and the
//! other functions use `xsf/faddeeva.rs`.

use core::cmp::Ordering;
use core::f64::consts::{FRAC_1_SQRT_2, FRAC_2_PI, FRAC_2_SQRT_PI, PI};

use num_complex::Complex64;

use crate::utils::{SQRT_FRAC_2_PI, SQRT_TAU_DOWN, mul_exp, pow2};
use crate::xsf::c64::{C64, ViaC64, c64};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, FRAC_PI_2_DD, two_prod};
use crate::xsf::cephes::mul_exp_sq;
use crate::xsf::faddeeva::{
    self, GAUSSIAN_UNDERFLOW, MIN_NEAR_DIAGONAL_ARG, NEAR_DIAGONAL_MAX_EXP,
};
use crate::xsf::phase::{self, Quadrant, ReducedPhase};

pub trait ErfArg: crate::sealed::Sealed {
    fn erf(self) -> Self;
    fn erfc(self) -> Self;
    fn erfcx(self) -> Self;
    fn erfi(self) -> Self;
    fn dawsn(self) -> Self;
}

impl ErfArg for f64 {
    #[inline]
    fn erf(self) -> Self {
        crate::xsf::cephes::erf(self)
    }
    #[inline]
    fn erfc(self) -> Self {
        crate::xsf::cephes::erfc(self)
    }
    #[inline]
    fn erfcx(self) -> Self {
        crate::xsf::faddeeva::erfcx(self)
    }
    #[inline]
    fn erfi(self) -> Self {
        crate::xsf::faddeeva::erfi(self)
    }
    #[inline]
    fn dawsn(self) -> Self {
        crate::xsf::faddeeva::dawson(self)
    }
}

impl ErfArg for Complex64 {
    #[inline]
    fn erf(self) -> Self {
        self.via(crate::xsf::faddeeva::erf_c64)
    }
    #[inline]
    fn erfc(self) -> Self {
        self.via(erfc_c64)
    }
    #[inline]
    fn erfcx(self) -> Self {
        self.via(crate::xsf::faddeeva::erfcx_c64)
    }
    #[inline]
    fn erfi(self) -> Self {
        self.via(crate::xsf::faddeeva::erfi_c64)
    }
    #[inline]
    fn dawsn(self) -> Self {
        self.via(crate::xsf::faddeeva::dawson_c64)
    }
}

fn erfc_c64(z: C64) -> C64 {
    gaussian_tail::<true>(z)
}

// k/2 * erfc(z * sqrt(k/2)) for k = 1 or 2, with the Gaussian factor exp(-k*z^2/2) of the
// unscaled z, so that ndtr shares the overflow and zero-sign recovery of erfc.
#[inline]
pub(super) fn gaussian_tail<const UNSCALED: bool>(z: C64) -> C64 {
    let k: f64 = if UNSCALED { 2.0 } else { 1.0 };
    let (x_abs, y_abs) = (z.re.abs(), z.im.abs());
    // Unlike in xsf, try certifying overflow before evaluation in this wedge,
    // where the exact Gaussian factor exceeds MAX.
    if y_abs >= 64.0
        && x_abs <= y_abs * 0.5
        && let Some(result) = erfc_overflow(z, k)
    {
        return result;
    }
    let result = faddeeva::erfc_c64::<UNSCALED>(z * (0.5 * k).sqrt()) * (0.5 * k);
    if result.is_nan() && z.is_finite() && x_abs == y_abs && (k * z.re * z.re).is_infinite() {
        return erfc_overrange_diagonal(z, k, result);
    }
    let recovery = if result.is_nan() {
        erfc_overflow(z, k).or_else(|| {
            // Unlike in xsf, recover a finite component independently of its infinite companion.
            if result.re.is_infinite() || result.im.is_infinite() {
                erfc_rescale_overflow(z, k, result)
            } else {
                None
            }
        })
    } else if result.re.is_infinite() && result.im.is_infinite() {
        // Unlike in xsf, include the Faddeeva factor when deciding overflow.
        // The rounded phase has at least one radian between representable values here.
        if (k * x_abs) * y_abs > pow2(53) {
            erfc_overflow(z, k)
        } else {
            erfc_rescale_overflow(z, k, result)
        }
    } else {
        // Unlike in xsf, keep the sign of a component that rounds to zero in the Gaussian tail.
        return if result.im == 0.0 && z.im != 0.0 {
            gaussian_tail_zeros(z, k, result)
        } else {
            result
        };
    };
    // Unlike in xsf, scale the rotated tail component by component.
    recovery
        .or_else(|| erfc_gaussian_growth(z, k))
        .unwrap_or(result)
}

#[cold]
fn erfc_gaussian_growth(z: C64, k: f64) -> Option<C64> {
    let t = if z.re < 0.0 { -z } else { z };
    if !t.is_finite() || t.re >= t.im.abs() {
        return None;
    }
    let scale = 0.5 * k;
    let factor = scale * faddeeva::erfcx_c64(t * scale.sqrt());
    let tail = faddeeva::gaussian_growth(t.re, t.im, scale, factor)?;
    Some(if z.re < 0.0 { k - tail } else { tail })
}

#[cold]
#[inline(never)]
fn erfc_rescale_overflow(z: C64, k: f64, result: C64) -> Option<C64> {
    // The continued fraction takes the scaled argument, the phase and exponent the unscaled one.
    let t = z * (0.5 * k).sqrt();
    let (x, y) = (t.re.abs(), t.im);
    let partial = result.is_nan();
    let min_real = if partial { 8.0 } else { 32.0 };
    // In this region the general Gaussian continued fraction has degree three through nine.
    if !(x >= min_real && x < y.abs() && t.is_finite()) {
        return None;
    }
    let (w, degree) = crate::xsf::faddeeva::w_continued_fraction(-y, x);
    let (x0, y0) = (z.re.abs(), z.im);
    let theta = (Dd::new(-x0) * y0).mul_pwr2(k);
    let (sin, cos) = theta.sin_cos();
    let projected = c64(cos, sin) * w;
    let exp = ((Dd::new(y0.abs()) - x0) * (Dd::new(y0.abs()) + x0)).mul_pwr2(0.5 * k);
    // Keep the upper and lower overflow tests at the same scaled magnitude.
    let scale = mul_exp(f64::MIN_POSITIVE, exp.hi) * (1.0 + exp.lo) * (0.5 * k);
    if !scale.is_finite() {
        return None;
    }
    let limit = f64::MAX * f64::MIN_POSITIVE;

    // Bound the remainder of the Gaussian Cauchy transform (DLMF 7.7.2)
    // by 1/(x*(|z|-4)^8).
    // For degree three use its Hermite norm and six powers of the same distance.
    // Pad for the continued fraction and its rotation and scale.
    let distance_squared = (t.norm() - 4.0).powi(2);
    let remainder = 1.0 / (x * distance_squared.powi(if degree < 4.0 { 3 } else { 4 }));
    let roundoff = w.l1_norm() * pow2(-44);
    let error = scale * (remainder + roundoff);
    let scaled = projected * scale;
    let finite = |val: f64, error: f64| {
        let a = val.abs();
        (a > error && a + error < limit).then(|| val / f64::MIN_POSITIVE)
    };
    let reflect_real = |re| if z.re < 0.0 { k - re } else { re };
    let certify = |val: f64, error: f64| {
        if val.abs() - error > limit {
            Some(f64::INFINITY.copysign(val))
        } else {
            finite(val, error)
        }
    };
    if partial {
        let companion = |val: f64| {
            certify(val, error).or_else(|| {
                // Unlike in xsf, tighten the overflow test for an infinite companion
                // whose sign is already known. The degree-n remainder uses the squared
                // monic Hermite norm n!/2^n for the normalized weight (DLMF Table 18.3.1)
                // and the squared distance to its zeros per level.
                if !(val.abs() > error && degree > 4.0) {
                    return None;
                }
                let mut remainder = remainder;
                let mut n = 5.0;
                while n <= degree {
                    remainder *= n / (2.0 * distance_squared);
                    n += 1.0;
                }
                certify(val, scale * (remainder + roundoff))
            })
        };
        // Unlike in xsf, recover a finite part even when the NaN part overflows.
        let repair = |missing, overflowed| {
            let value = certify(missing, error)?;
            let other = companion(overflowed);
            (value.is_finite() || other.is_some()).then_some((value, other))
        };
        return if result.re.is_nan() {
            repair(scaled.re, scaled.im)
                .map(|(re, im)| c64(reflect_real(re), im.unwrap_or(result.im)))
        } else {
            repair(scaled.im, scaled.re).map(|(im, re)| c64(re.map_or(result.re, reflect_real), im))
        };
    }
    Some(c64(reflect_real(certify(scaled.re, error)?), certify(scaled.im, error)?))
}

// Recover the zero signs of k/2 * erfc(z * sqrt(k/2)), with k = 1 or 2.
#[cold]
fn gaussian_tail_zeros(z: C64, k: f64, result: C64) -> C64 {
    let reflected = z.re < 0.0;
    let limit = if reflected { k } else { 0.0 };
    if result.re != limit {
        return result;
    }

    // Reflection and conjugation leave the imaginary part unchanged.
    let (x, y) = (z.re.abs(), z.im);
    let ay = y.abs();
    // The Laplace integral bounds the reflected tail's magnitude by
    // exp(-k(x²-y²)/2)/(sqrt(pi)*x*sqrt(k/2)). The monotone lower bound
    // x(x-|y|) on x²-y² leaves room for rounding below half the smallest subnormal.
    if !z.is_finite() {
        return result;
    }
    let diff = x - ay;
    if k * (diff * x) < 2.0 * GAUSSIAN_UNDERFLOW {
        // Unlike in xsf, use the factored exponent to certify underflow near the diagonal.
        return if k == 2.0 && x >= MIN_NEAR_DIAGONAL_ARG && diff * (x + ay) > GAUSSIAN_UNDERFLOW {
            let tail = faddeeva::erfc_near_diagonal(x, y);
            if reflected { c64(k, tail.im) } else { tail }
        } else {
            result
        };
    }

    let hi = -x * y;
    let phase = k * hi;
    let signs = if phase.abs() <= 1.0 {
        // The integral along the vertical segment has positive cosine throughout.
        // The leading real part exceeds cos(1) - |y|/x, well above the remainder.
        c64(1.0, -y)
    } else {
        let (rotation, error) = if phase.abs() > pow2(53) {
            // Unlike in xsf, reduce the original product even when it overflows.
            // The reducer doubles its product; x/2 is exact in this wide-phase region.
            let (re, im) = phase::reduce_product_phase((-0.5 * k) * x, y).cos_sin();
            (c64(re, im), 0.0)
        } else {
            let lo = (-x).mul_add(y, -hi);
            let Some(rotation) = phase_rotation(recentered_phase(phase, k * lo)) else {
                return result;
            };
            rotation
        };
        let leading = c64(1.0, -y / x) * rotation;
        // Integration by parts bounds the normalized remainder by sqrt(2)/(k*x²).
        let error = error + (2.0 / k / x) / x + pow2(-44);
        if leading.re.abs().min(leading.im.abs()) <= error {
            return result;
        }
        leading
    };
    let im = 0.0_f64.copysign(signs.im);
    if reflected {
        c64(k, im)
    } else {
        c64(0.0_f64.copysign(signs.re), im)
    }
}

#[cold]
fn erfc_overrange_diagonal(z: C64, k: f64, result: C64) -> C64 {
    let x = z.re.abs();
    let ReducedPhase { quadrant, angle: r } = phase::reduce_diagonal_phase(x, k);
    let (sin, cos) = r.sin_cos();
    let (re, im) = quadrant.rotate(sin.abs().copysign(r), cos.abs());
    // On |r| <= pi/4, Taylor bounds give 7|r|/8 <= |sin r| <= |r|
    // and 11/16 <= cos r <= 1. Odd quadrants exchange the magnitudes.
    let sin_bounds = (0.875 * r.abs(), r.abs());
    let cos_bounds = (0.6875, 1.0);
    let (re_bounds, im_bounds) = if matches!(quadrant, Quadrant::Zero | Quadrant::HalfTurn) {
        (cos_bounds, sin_bounds)
    } else {
        (sin_bounds, cos_bounds)
    };

    // Unlike in xsf, rotate the diagonal tail before dividing to retain subnormals.
    let component = |factor: f64, (lo, hi): (f64, f64), old: f64| {
        const PAD: f64 = 8.0 * f64::EPSILON;
        if !old.is_nan() {
            return old;
        }
        let scale = 0.5 * SQRT_FRAC_2_PI * (0.5 * k).sqrt();
        let value = (scale * factor) / x;
        let lower = ((scale * lo) * (1.0 - PAD)) / x;
        let upper = ((scale * hi) * (1.0 + PAD)) / x;
        if lower.classify() == upper.classify() && lower.classify() == value.classify() {
            value
        } else {
            old
        }
    };
    let re = if z.re < 0.0 && result.re.is_nan() {
        k
    } else {
        component(re, re_bounds, result.re)
    };
    c64(re, component(-z.im.signum() * im, im_bounds, result.im))
}

#[cold]
fn erfc_overflow(z: C64, k: f64) -> Option<C64> {
    // Leave roundoff margin above ln(6*MAX).
    const LOG_OVERFLOW_BOUND: f64 = 713.0;

    let (x, y) = (z.re, z.im);
    let (x_abs, y_abs) = (x.abs(), y.abs());
    if !z.is_finite() || x == 0.0 || x_abs >= y_abs {
        return None;
    }

    // Unlike in xsf, recover signed infinities when the leading term of erfcx
    // certifies both signs. Use the original argument for the phase.
    let (hi, lo) = two_prod(-x, y);
    let phase = k * hi;
    let exponent = if y_abs >= 64.0 && x_abs <= y_abs * 0.5 {
        if phase.abs() < 0.5 {
            // Integrate from 0 to iy, then to z: the small phase keeps the horizontal
            // cosine positive and its sine term below the vertical integral.
            return Some(c64(-f64::INFINITY.copysign(x), -f64::INFINITY.copysign(y)));
        }
        // In this wedge the exponent is at least 1536k; the sign test suffices.
        f64::INFINITY
    } else {
        let exponent = 0.5 * k * (y_abs - x_abs) * (y_abs + x_abs);
        // A positive clearance is below one, and ln(|y|) > 3 whenever
        // the exponent exceeds LOG_OVERFLOW_BOUND.
        if exponent <= LOG_OVERFLOW_BOUND + 3.0 {
            return None;
        }
        exponent
    };
    let ReducedPhase { quadrant, angle: r } = if phase.abs() > pow2(53) {
        phase::reduce_product_phase((-0.5 * k) * x, y)
    } else {
        // Keep the rounded quadrant within the exact-integer range of f64.
        recentered_phase(phase, k * lo)
    };
    if r.abs() > 1.0 {
        return None;
    }

    // Fifth-degree sine and fourth-degree cosine bound the component
    // error by |r|^6/600 for |r| <= 1 and |x/y| <= 1.
    let r2 = r * r;
    let sin = r * (1.0 - r2 * (1.0 / 6.0 - r2 / 120.0));
    let cos = 1.0 - r2 * (0.5 - r2 / 24.0);
    let project = |sin, cos| {
        let (re, im) = quadrant.rotate(sin, cos);
        c64(x / y_abs, -y.signum()) * c64(re, im)
    };
    let mut leading = project(sin, cos);
    // The normalized erfcx remainder is bounded by 6/(k*y^2).
    // Allow for phase reduction and floating-point evaluation.
    let error = (8.0 / k / y_abs) / y_abs;
    let pad = pow2(-44);
    let mut clearance =
        leading.re.abs().min(leading.im.abs()) - (r2 * r2 * r2 / 600.0 + error + pad);
    // Unlike in xsf, retry with full trigonometry above the near-diagonal cutoff.
    if clearance <= 0.0
        && k == 2.0
        && exponent > NEAR_DIAGONAL_MAX_EXP
        && x_abs >= MIN_NEAR_DIAGONAL_ARG
        && x_abs >= 0.5 * y_abs
    {
        let (sin, cos) = r.sin_cos();
        leading = project(sin, cos);
        clearance = leading.re.abs().min(leading.im.abs()) - (error + pad);
    }
    // The exact scale is at least sqrt(k/2) * exp(exponent) / (2*sqrt(pi)*|y|),
    // which exceeds exp(exponent) / (6*|y|).
    // Positive clearance gives true normalized magnitudes above 2^-45, so
    // exponent >= 1536 suffices even at |y| = MAX.
    if clearance > 0.0
        && (exponent >= 1536.0 || exponent - y_abs.ln() + clearance.ln() > LOG_OVERFLOW_BOUND)
    {
        Some(c64(f64::INFINITY.copysign(leading.re), f64::INFINITY.copysign(leading.im)))
    } else {
        None
    }
}

fn phase_rotation(ReducedPhase { quadrant, angle: r }: ReducedPhase) -> Option<(C64, f64)> {
    if r.abs() > 1.0 {
        return None;
    }
    let r2 = r * r;
    let sin = r * (1.0 - r2 / 6.0);
    let cos = 1.0 - 0.5 * r2;
    let (re, im) = quadrant.rotate(sin, cos);
    Some((c64(re, im), r2 * r2 / 20.0))
}

fn recentered_phase(phase: f64, lo: f64) -> ReducedPhase {
    let quadrant = (phase * FRAC_2_PI).round();
    let r = (-quadrant).mul_add(FRAC_PI_2_DD.hi, phase) + (-quadrant).mul_add(FRAC_PI_2_DD.lo, lo);
    // Unlike in xsf, recenter if the rounded product picked a neighboring quadrant.
    if r.abs() > 1.0 {
        let step = 1.0_f64.copysign(r);
        ReducedPhase::new((quadrant + step) as i64 as u64, r - step * FRAC_PI_2_DD.hi)
    } else {
        ReducedPhase::new(quadrant as i64 as u64, r)
    }
}

/// Error function $\erf(z)$ for real or complex input
///
/// This function is defined as [^DLMF]:
///
/// $$
/// \erf(z) = {2 \over \sqrt\pi} \int_0^z e^{-t^2} \dd t .
/// $$
///
/// Corresponds to [`scipy.special.erf`][erf].
///
/// [erf]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.erf.html
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/7.2.E1>.
///
/// # See also
/// - [`erfc`]: Complementary error function
/// - [`erfi`]: Imaginary error function
/// - [`erfinv`](crate::erfinv): Inverse error function
/// - [`erf_zeros`]: Zeros of the error function
#[inline]
pub fn erf<T: ErfArg>(z: T) -> T {
    z.erf()
}

/// Error function difference, $\erf(b) - \erf(a)$
///
/// This function is defined as [^DLMF]:
///
/// $$
/// \erf(b) - \erf(a) = {2 \over \sqrt\pi} \int_a^b e^{-t^2} \dd t .
/// $$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/7.2.E1>.
///
/// # See also
/// - [`erf`]: Error function
/// - [`erfdiff_ln`]: Logarithm of the absolute error function difference
#[must_use]
pub fn erfdiff(a: f64, b: f64) -> f64 {
    match a.partial_cmp(&b) {
        Some(Ordering::Less) => erfdiff_ordered(a, b),
        Some(Ordering::Greater) => -erfdiff_ordered(b, a),
        Some(Ordering::Equal) => 0.0,
        None => f64::NAN,
    }
}

fn erfdiff_ordered(mut a: f64, mut b: f64) -> f64 {
    let h = b - a;
    if h < f64::MIN_POSITIVE {
        return FRAC_2_SQRT_PI * h;
    }
    if b <= 0.0 {
        (a, b) = (-b, -a);
    }
    if a == 0.0 {
        erf(b)
    } else if a < 0.0 || a <= 0.25 && h >= 0.5 {
        erf(b) - erf(a)
    } else if b == f64::INFINITY {
        erfc(a)
    } else if a >= 28.0 {
        // exp(-28^2) rounds to zero.
        0.0
    } else {
        mul_exp_sq(erfdiff_factor(a, b, h), -1.0, a)
    }
}

/// Logarithm of the absolute error function difference, $\ln\abs{\erf(b) - \erf(a)}$
///
/// Near $\abs{\erf(b) - \erf(a)} = 1$, the error is small in absolute rather than relative terms.
///
/// # See also
/// - [`erfdiff`]: Error function difference
#[must_use]
pub fn erfdiff_ln(a: f64, b: f64) -> f64 {
    match a.partial_cmp(&b) {
        Some(Ordering::Less) => erfdiff_ln_ordered(a, b),
        Some(Ordering::Greater) => erfdiff_ln_ordered(b, a),
        Some(Ordering::Equal) => f64::NEG_INFINITY,
        None => f64::NAN,
    }
}

fn erfdiff_ln_ordered(mut a: f64, mut b: f64) -> f64 {
    if -a > b {
        (a, b) = (-b, -a);
    }
    let h = b - a;
    if h < f64::MIN_POSITIVE {
        // A subnormal width implies a negligible Gaussian correction.
        h.ln() + FRAC_2_SQRT_PI.ln()
    } else if a < 0.0 && b < 0.375 {
        // Sum the small terms directly before taking the logarithm.
        (erf(-a) + erf(b)).ln()
    } else if a < 0.0 {
        (erf(-a) - erfc(b)).ln_1p()
    } else if a <= 0.5 && h >= 0.5 {
        (-(erf(a) + erfc(b))).ln_1p()
    } else {
        erfdiff_factor(a, b, h).ln() - a * a
    }
}

// exp(a^2) * (erf(b) - erf(a)) for 0 <= a < b.
fn erfdiff_factor(a: f64, b: f64, h: f64) -> f64 {
    let q = h * (a + 0.5 * h);
    if h <= 0.5 && q <= 0.5 {
        // Midpoint expansion of exp(-q*t - k*t^2), averaged over -1 <= t <= 1.
        let k = 0.25 * h * h;
        let size = h.max(q);
        let correction = if size <= 1e-4 {
            (q * q - 2.0 * k) / 6.0
        } else {
            let (mut prev, mut curr) = (1.0, -q);
            let mut correction = 0.0;
            // The first omitted even term contributes at most 1.8e-17.
            let degree = if size <= 0.125 { 10 } else { 18 };
            for n in 2..=degree {
                (prev, curr) = (curr, (-q * curr - 2.0 * k * prev) / f64::from(n));
                if n % 2 == 0 {
                    correction += curr / f64::from(n + 1);
                }
            }
            correction
        };
        return (FRAC_2_SQRT_PI * (-h * (a + 0.25 * h)).exp() * (1.0 + correction)) * h;
    }
    let x = erfcx(a);
    if q >= 19.0 {
        // The discarded tail is at most exp(-38) < EPSILON/4 of the retained tail.
        x
    } else {
        x - (-2.0 * q).exp() * erfcx(b)
    }
}

/// Complementary error function $1 - \erf(z)$ for real or complex input
///
/// Corresponds to [`scipy.special.erfc`][erfc].
///
/// [erfc]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.erfc.html
///
/// # See also
/// - [`erf`]: Error function
/// - [`erfcinv`](crate::erfcinv): Inverse of the complementary error function
/// - [`erfcx`]: Scaled complementary error function
#[inline]
pub fn erfc<T: ErfArg>(z: T) -> T {
    z.erfc()
}

/// Scaled complementary error function $e^{z^2} \erfc(z)$ for real or complex input
///
/// Corresponds to [`scipy.special.erfcx`][erfcx].
///
/// [erfcx]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.erfcx.html
///
/// # See also
/// - [`erfc`]: Complementary error function
/// - [`erf`]: Error function
#[inline]
pub fn erfcx<T: ErfArg>(z: T) -> T {
    z.erfcx()
}

/// Imaginary error function $-i \erf(i z)$ for real or complex input
///
/// Corresponds to [`scipy.special.erfi`][erfi].
///
/// [erfi]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.erfi.html
///
/// # See also
/// - [`erf`]: Error function
#[inline]
pub fn erfi<T: ErfArg>(z: T) -> T {
    z.erfi()
}

/// Zeros of the error function $\erf(z)$ in the first quadrant of the complex plane
///
/// Zeros in the other quadrants can be obtained by using the symmetries $\erf(-z) = -\erf(z)$
/// and $\erf(\overline z) = \overline{\erf(z)}$.
///
/// Corresponds to [`scipy.special.erf_zeros`][erf_zeros].
///
/// [erf_zeros]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.erf_zeros.html
///
/// # Panics
/// - if `N` is too large to fit into a [`c_int`](core::ffi::c_int)
///
/// # See also
/// - [`erf`]: Error function
/// - [`erfinv`](crate::erfinv): Inverse error function
#[doc(alias = "cerzo")]
#[must_use]
#[inline]
pub fn erf_zeros<const N: usize>() -> [Complex64; N] {
    let mut zo = [C64::NAN_RE; N];
    crate::xsf::specfun::cerzo(N.try_into().unwrap(), &mut zo);
    zo.map(Into::into)
}

/// Dawson function $\sqrt\pi e^{-z^2} \erfi(z) / 2$ for real or complex input
///
/// Corresponds to [`scipy.special.dawsn`][dawsn].
///
/// [dawsn]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.dawsn.html
///
/// # See also
/// - [`erfi`]: Imaginary error function
#[doc(alias = "dawson")]
#[must_use]
#[inline]
pub fn dawsn<T: ErfArg>(z: T) -> T {
    z.dawsn()
}

/// Faddeeva function $e^{-z^2} \erfc(-i z)$
///
/// Corresponds to [`scipy.special.wofz`][wofz].
///
/// [wofz]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.wofz.html
///
/// # See also
/// - [`erfc`]: Complementary error function
/// - [`erfcx`]: Scaled complementary error function
/// - [`voigt_profile`]: Voigt profile, which is computed from this function
#[doc(alias = "faddeeva")]
#[must_use]
#[inline]
pub fn wofz(z: Complex64) -> Complex64 {
    z.via(crate::xsf::faddeeva::w)
}

/// Voigt profile
///
/// The convolution of the densities of a normal distribution with standard deviation `sigma` and a
/// Cauchy distribution with half-width at half-maximum `gamma`, evaluated at `x`.
///
/// Corresponds to [`scipy.special.voigt_profile`][voigt].
///
/// [voigt]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.voigt_profile.html
///
/// # See also
/// - [`wofz`]: Faddeeva function
#[must_use]
#[inline]
pub fn voigt_profile(x: f64, sigma: f64, gamma: f64) -> f64 {
    if sigma == 0.0 && gamma == 0.0 {
        if x.is_nan() {
            x
        } else if x == 0.0 {
            f64::INFINITY
        } else {
            0.0
        }
    } else if sigma == 0.0 {
        let squares = x * x + gamma * gamma;
        // Unlike in xsf, avoid range loss in the Cauchy square sum and numerator.
        if x.is_finite() && (!squares.is_normal() || gamma.abs() < f64::MIN_POSITIVE * PI) {
            voigt_cauchy(x, gamma, Dd::new(x.abs().max(gamma.abs())).frexp().1)
        } else {
            gamma / PI / squares
        }
    } else if gamma == 0.0 {
        let t = x / sigma;
        let e = -t * t / 2.0;
        let norm = 1.0 / SQRT_TAU_DOWN;
        let g = e.exp();
        // Unlike in xsf, split the exponential if either factor loses range.
        if sigma.abs() > norm / f64::MAX && g != 0.0 {
            norm / sigma * g
        } else {
            let k = pow2(52);
            let h = (0.5 * e).exp();
            (norm * h * k) * (h / (sigma * k))
        }
    } else {
        let w = faddeeva::w(c64(x / sigma * FRAC_1_SQRT_2, gamma / sigma * FRAC_1_SQRT_2)).re;
        let scale = x.abs().max(gamma);
        // Unlike in xsf, use the Cauchy limit on range loss.
        if !w.is_normal()
            && sigma > 0.0
            && gamma > 0.0
            && scale.is_finite()
            && sigma < scale * pow2(-28)
        {
            voigt_cauchy(x, gamma, Dd::new(scale).frexp().1) // Correction below eps/2.
        } else if (w / sigma).is_infinite() {
            w / SQRT_TAU_DOWN / sigma // Unlike in xsf, normalize first.
        } else {
            w / sigma / SQRT_TAU_DOWN
        }
    }
}

fn voigt_cauchy(x: f64, gamma: f64, e: i32) -> f64 {
    let (g, ge) = Dd::new(gamma).frexp();
    let x = Dd::new(x).ldexp(-e);
    let y = g.ldexp(ge - e);
    (g / (FRAC_PI_2_DD * 2.0 * (x * x + y * y)))
        .ldexp_rounded(ge - 2 * e)
        .copysign(gamma)
}
