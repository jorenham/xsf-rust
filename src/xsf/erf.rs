//! The `voigt_profile` is translated into pure Rust from `xsf/erf.h` (scipy/xsf@09c93c7), and the
//! other functions use `xsf/faddeeva.rs`.

use core::cmp::Ordering;
use core::f64::consts::{FRAC_1_SQRT_2, FRAC_2_PI, FRAC_2_SQRT_PI, LOG2_E, PI};

use num_complex::Complex64;

use crate::utils::{MIN_SUBNORMAL_EXP, SQRT_FRAC_2_PI, SQRT_TAU_DOWN, mul_exp, pow2};
use crate::xsf::c64::{C64, ViaC64, c64};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, FRAC_PI_2_DD, two_prod, two_sum};
use crate::xsf::cephes::mul_exp_sq;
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
    gaussian_tail(z, 2.0)
}

// k/2 * erfc(z * sqrt(k/2)) for k = 1 or 2, with the Gaussian factor exp(-k*z^2/2) of the
// unscaled z, so that ndtr shares the overflow and zero-sign recovery of erfc.
#[inline]
pub(super) fn gaussian_tail(z: C64, k: f64) -> C64 {
    let raw_erfc = |z: C64| crate::xsf::faddeeva::erfc_c64(z * (0.5 * k).sqrt()) * (0.5 * k);

    let (x_abs, y_abs) = (z.re.abs(), z.im.abs());
    // Unlike in xsf, try certifying overflow before evaluation in this wedge,
    // where the exact Gaussian factor exceeds MAX.
    if y_abs >= 64.0 && x_abs <= y_abs * 0.5 {
        if let Some(result) = erfc_overflow(z, k) {
            return result;
        }
    }
    let result = raw_erfc(z);
    if result.is_nan() && z.is_finite() && x_abs == y_abs && (k * z.re * z.re).is_infinite() {
        return erfc_overrange_diagonal(z, k, result);
    }
    if result.is_nan() {
        return erfc_overflow(z, k)
            .or_else(|| {
                // Unlike in xsf, recover a finite component independently of its infinite companion.
                if result.re.is_infinite() || result.im.is_infinite() {
                    erfc_rescale_overflow(z, k, result)
                } else {
                    None
                }
            })
            .unwrap_or(result);
    }
    if result.re.is_infinite() && result.im.is_infinite() {
        // Unlike in xsf, include the Faddeeva factor when deciding overflow.
        // The rounded phase has at least one radian between representable values here.
        return if (k * x_abs) * y_abs > pow2(53) {
            erfc_overflow(z, k)
        } else {
            erfc_rescale_overflow(z, k, result)
        }
        .unwrap_or(result);
    }
    // Unlike in xsf, keep the sign of a component that rounds to zero in the Gaussian tail.
    if result.im == 0.0 && z.im != 0.0 {
        return gaussian_tail_zeros(z, k, result);
    }
    result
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
    if !z.is_finite() || k * ((x - ay) * x) < 1500.0 {
        return result;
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
    let (re, im) = quadrant.rotate(sin, cos);

    let leading = c64(x / y_abs, -y.signum()) * c64(re, im);
    // The normalized erfcx remainder is bounded by 6/(k*y^2).
    // Allow for phase reduction and floating-point evaluation.
    let error = r2 * r2 * r2 / 600.0 + (8.0 / k / y_abs) / y_abs + pow2(-44);
    let clearance = leading.re.abs().min(leading.im.abs()) - error;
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

/// Difference of error functions $\erf(b) - \erf(a)$ for real endpoints
///
/// By the definition of the error function (<https://dlmf.nist.gov/7.2.E1>),
/// this is $2/\sqrt{\pi}$ times the integral of $e^{-t^2}$ from $a$ to $b$.
///
/// Equal endpoints return positive zero. Reversing distinct endpoints negates the result,
/// including when it underflows to zero. Infinite endpoints use $\erf(\pm\infty)=\pm1$.
/// A NaN endpoint returns NaN.
///
/// See also [`erfdiff_ln`] for the natural logarithm of the magnitude.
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

/// Natural logarithm of the absolute error function difference for real endpoints
///
/// Returns $\ln|\erf(b) - \erf(a)|$, where the error function is defined in
/// <https://dlmf.nist.gov/7.2.E1>. Swapping the endpoints leaves the result unchanged.
///
/// Equal endpoints return negative infinity. Infinite endpoints use $\erf(\pm\infty)=\pm1$.
/// A NaN endpoint returns NaN. The logarithm can remain finite even when [`erfdiff`]
/// underflows to zero.
#[must_use]
pub fn erfdiff_ln(a: f64, b: f64) -> f64 {
    let (mut a, mut b) = match a.partial_cmp(&b) {
        Some(Ordering::Less) => (a, b),
        Some(Ordering::Greater) => (b, a),
        Some(Ordering::Equal) => return f64::NEG_INFINITY,
        None => return f64::NAN,
    };
    let h = b - a;
    if h < f64::MIN_POSITIVE {
        // A subnormal width implies a negligible Gaussian correction.
        return h.ln() + FRAC_2_SQRT_PI.ln();
    }
    if -a > b {
        (a, b) = (-b, -a);
    }
    // Scale before cancellation or underflow can lose significant bits.
    if b >= 25.0 && (a < 0.0 || b >= 26.5) && a.abs() <= const { pow2(-900) } {
        return erfdiff_ln_tiny_residual(a, b);
    }
    if a < 0.0 {
        if b < 0.375 {
            return (erf(-a) + erf(b)).ln();
        }
        let left = erf(-a);
        let right = erfc(b);
        let offset = left - right;
        // Limit endpoint-error amplification to about 4. Below 1, the absolute
        // error in erfc(b) comes from evaluating and subtracting erf(b).
        let cutoff = if b < 1.0 {
            0.375 * (1.0 - right)
        } else {
            0.25 * (left + right)
        };
        if offset.abs() < cutoff {
            let tail = if b < 1.0 {
                1.0 - erf_dd(b)
            } else {
                erfc_dd(b, 0)
            };
            return (erf_dd(-a) - tail).hi.ln_1p();
        }
        return offset.ln_1p();
    }
    if a <= 0.5 && h >= 0.5 {
        return (-(erf(a) + erfc(b))).ln_1p();
    }
    erfdiff_factor(a, b, h).ln() - a * a
}

const FRAC_2_SQRT_PI_DD: Dd = Dd {
    hi: FRAC_2_SQRT_PI,
    lo: 1.533_545_961_316_588e-17,
};

// Interpolate erf(sqrt(z))/sqrt(z) at 21 Chebyshev roots on [0, 1] with 120 decimal digits.
// Convert to powers of z and split coefficients into two f64 words (lo = 0 for |c| <= 1e-17).
// The stored polynomial has absolute error < 1.4e-33 on [0, 1].
const ERF_POLY: [(f64, f64); 21] = [
    (FRAC_2_SQRT_PI_DD.hi, FRAC_2_SQRT_PI_DD.lo),
    (-0.37612638903183754, 1.339189720603078e-17),
    (0.11283791670955126, -4.017569161828403e-18),
    (-0.026866170645131252, 4.609288084142524e-19),
    (0.005223977625442188, -8.962508043758417e-20),
    (-0.0008548327023450853, 5.014955045909527e-20),
    (0.00012055332981789664, 6.471996959784864e-21),
    (-1.492565035840625e-05, -5.513021093901805e-22),
    (1.6462114365889242e-06, 4.846776537610472e-23),
    (-1.6365844691234686e-07, -3.446006411623245e-24),
    (1.4807192815870185e-08, -8.045503993588663e-25),
    (-1.229055530145034e-09, 2.5675087807124226e-26),
    (9.422759058419774e-11, 6.074743510551858e-27),
    (-6.7113667406950235e-12, 4.089190453041908e-29),
    (4.4632226049435803e-13, 2.3959982254938873e-29),
    (-2.7834973641135708e-14, -1.194234654664411e-30),
    (1.6340953506569751e-15, -2.24575165829093e-32),
    (-9.052834408563129e-17, 1.5388834200936239e-33),
    (4.7082344761930055e-18, 0.0),
    (-2.1870727134115755e-19, 0.0),
    (7.042541504460301e-21, 0.0),
];

fn erf_dd(x: f64) -> Dd {
    if x <= 0.5 * f64::EPSILON {
        return FRAC_2_SQRT_PI_DD * Dd::new(x);
    }
    let z = Dd::new(x) * Dd::new(x);
    horner_dd(z, &ERF_POLY) * Dd::new(x)
}

fn horner_dd(z: Dd, coefficients: &[(f64, f64)]) -> Dd {
    // Accumulate the Horner rounding errors in a separate word.
    let (value, error) = coefficients
        .iter()
        .rev()
        .fold((0.0, 0.0), |(value, error), &(hi, lo)| {
            let (product, product_error) = two_prod(value, z.hi);
            let (sum, sum_error) = two_sum(product, hi);
            (sum, error * z.hi + (product_error + sum_error + value * z.lo + lo))
        });
    Dd::new(value) + error
}

// Interpolate erfcx(b)/z at 40 Chebyshev roots on [-1, 1] with 120 decimal digits.
// z = (37 + 27*t)/320, b = 1/z - 4, so 1 <= b <= 28.
// Convert to powers of t and split coefficients as above. The stored polynomial has
// absolute error < 4e-33 on [-1, 1].
const ERFCX_POLY: [(f64, f64); 40] = [
    (1.0268857012228598, -1.9221493604032336e-18),
    (0.5866846833324293, 3.3556883400389564e-17),
    (0.30161631886168677, 1.289546179913541e-20),
    (0.138633026809683, -8.777538125458723e-18),
    (0.05639632034030137, 2.504521278766596e-19),
    (0.019983543210053845, 8.198343667569427e-19),
    (0.006004932302771206, 1.2736671231276678e-20),
    (0.0014544460559804751, 7.727132560094206e-21),
    (0.00025078977165314445, -1.1954688013169158e-20),
    (1.6531112964203057e-05, 1.1015582180187523e-21),
    (-6.138975174859071e-06, 3.11616043978979e-22),
    (-2.2006583716630974e-06, -1.3222787475538604e-22),
    (-1.7353517939560072e-07, 6.352628848083214e-24),
    (8.027499515791719e-08, -3.0219990279546185e-24),
    (2.3294549010605322e-08, -3.137367440430948e-25),
    (-1.0777021747369677e-09, 2.0173834429333208e-26),
    (-1.552537883443499e-09, 7.453334542891495e-26),
    (-1.1181748294237522e-10, -1.0906724334611354e-28),
    (9.112288823368606e-11, 5.619528909764222e-27),
    (1.51571587161357e-11, 1.1632809429347677e-27),
    (-5.4397796280077635e-12, -1.4849188829562595e-28),
    (-1.390390548248802e-12, 1.0457883084078555e-29),
    (3.589476001420701e-13, 1.8581138713822414e-29),
    (1.1639007275714994e-13, 2.0270679493675505e-30),
    (-2.7548430496027383e-14, 1.5027991866727116e-30),
    (-9.453599440347656e-15, -5.406720220592127e-31),
    (2.4658522366425796e-15, 2.596363988689971e-32),
    (7.444120797393628e-16, -8.214346761280689e-33),
    (-2.4662022792974905e-16, -1.3714732086889788e-32),
    (-5.430509280746254e-17, -9.73947531096991e-34),
    (2.5983467479074007e-17, 6.476703017066276e-34),
    (3.1958761446165852e-18, 0.0),
    (-2.7246283057538617e-18, 0.0),
    (-6.346012528796204e-20, 0.0),
    (2.65955813211804e-19, 0.0),
    (-1.9655652290172488e-20, 0.0),
    (-2.1346422838756517e-20, 0.0),
    (3.486382834658267e-21, 0.0),
    (1.0272684070112686e-21, 0.0),
    (-2.446455670199679e-22, 0.0),
];

fn erfc_dd(b: f64, scale_exp: i32) -> Dd {
    // Split ln(2) so k * LN_2_HI is exact throughout the range.
    const LN_2_HI: f64 = 0.6931471803691238;
    const LN_2_LO: Dd = Dd {
        hi: 1.9082149292705877e-10,
        lo: 1.1612227229362532e-26,
    };
    let square = Dd::new(b) * Dd::new(b);
    let k = (square.hi * LOG2_E).round();
    let reduced = (Dd::new(k * LN_2_HI - square.hi) - square.lo) + LN_2_LO * Dd::new(k);
    let z = 1.0 / (Dd::new(b) + 4.0);
    let t = (z * 320.0 - 37.0) / 27.0;
    (reduced.exp() * horner_dd(t, &ERFCX_POLY) * z).ldexp(scale_exp - k as i32)
}

fn erfdiff_ln_tiny_residual(a: f64, b: f64) -> f64 {
    // Scale before evaluating the tails and subtracting so subnormals round only once.
    const SCALE_EXP: i32 = 128;
    const SCALE: f64 = pow2(SCALE_EXP);
    let left = FRAC_2_SQRT_PI_DD * Dd::new(-a * SCALE);
    let offset = if b < 28.0 {
        left - erfc_dd(b, SCALE_EXP)
    } else if a == 0.0 {
        return -0.0;
    } else {
        left
    };
    // log1p(offset) rounds to offset at these magnitudes.
    if offset.hi.abs() < f64::MIN_POSITIVE * SCALE {
        offset
            .mul_pwr2(const { pow2(-MIN_SUBNORMAL_EXP - SCALE_EXP) })
            .round_subnormal_units()
    } else {
        offset.hi / SCALE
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
    const INV_SQRT_2: f64 = FRAC_1_SQRT_2;

    if sigma == 0.0 {
        if gamma == 0.0 {
            if x.is_nan() {
                return x;
            }
            if x == 0.0 {
                return f64::INFINITY;
            }
            return 0.0;
        }
        return gamma / PI / (x * x + gamma * gamma);
    }
    if gamma == 0.0 {
        return 1.0 / SQRT_TAU_DOWN / sigma * (-(x / sigma) * (x / sigma) / 2.0).exp();
    }

    let zreal = x / sigma * INV_SQRT_2;
    let zimag = gamma / sigma * INV_SQRT_2;
    let z = c64(zreal, zimag);
    let w = crate::xsf::faddeeva::w(z);
    w.re / sigma / SQRT_TAU_DOWN
}
