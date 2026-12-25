//! Scaled complex powers for the connection and transformation formulas.

use core::f64::consts::LN_2;
use core::ops::{Div, Mul};

use super::{C64, c64};
use crate::consts::{DENORM_MIN, EPSILON_SQ, MIN_SUBNORMAL_EXP};
use crate::ext::HYP2F1_RECUR_TOL;
use crate::utils::pow2;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64, ldexp_f64};
use crate::xsf::complex::Num;
use crate::xsf::specfun::ComplexDd;

// (1-z)^p, on the lip of the cut that the sign of a zero Im z selects.
pub(super) fn pow_1mz(z: C64, p: f64) -> C64 {
    let w = 1.0 - z;
    if w == C64::ZERO {
        return c64(0.0_f64.powf(p), 0.0);
    }
    // The power at an infinite or NaN z is infinite, zero or NaN.
    if !z.is_finite() {
        return w.powf(p);
    }
    // Unlike in xsf, where the square of p times the ratio of the components of 1-z underflows,
    // take the power of the larger one, on its lip of the cut, times 1 + i p t for the tilt t.
    let (axis, tilt) = if below_tilt(p, w.im, w.re) {
        (c64(z.re, 0.0_f64.copysign(z.im)), Some((w.im, w.re)))
    } else if below_tilt(p, w.re, w.im) {
        (c64(1.0, z.im), Some((-w.re, w.im)))
    } else {
        (z, None)
    };
    let scaled = one_minus_z_pow_sqrt(axis, p);
    let ScaledC64 { mantissa, exponent } = scaled;
    // The squarings lose about |p| 2^-104 of the power, or |p z| 2^-53 where 1-z rounds to 1.
    // Unlike in xsf, beyond the accepted error only a real or imaginary power, or an
    // underflow, is certain: the rest is NaN.
    let error = error(axis, p);
    let certain = mantissa.re == 0.0
        || mantissa.im == 0.0
        || exponent + 2.0 * error < f64::from(MIN_SUBNORMAL_EXP - 1);
    if error > HYP2F1_RECUR_TOL && !certain {
        return C64::NAN;
    }
    let mut value = scaled.to_c64();
    // The linear term only reaches a component that vanishes on the axis.
    if let Some((num, den)) = tilt {
        let linear = |component: f64| {
            let [(p, ep), (num, en), (den, ed)] = [p, num, den].map(frexp_f64);
            ldexp_sat(p * component * num / den, exponent + f64::from(ep + en - ed))
        };
        // (a zero stays positive)
        if mantissa.im == 0.0 {
            value.im = linear(mantissa.re) + 0.0;
        } else if mantissa.re == 0.0 {
            value.re = 0.0 - linear(mantissa.im);
        }
    }
    value
}

pub(super) fn error(z: C64, p: f64) -> f64 {
    p.abs() * EPSILON_SQ.min(z.l1_norm() * super::UNIT_ROUNDOFF)
}

// Compare mantissas and exponents since the bound itself can underflow.
pub(super) fn below_tilt(p: f64, small: f64, large: f64) -> bool {
    let [(pm, pe), (sm, se), (lm, le)] =
        [p.abs().max(1.0), small.abs(), large.abs()].map(frexp_f64);
    pm * sm < ldexp_f64(lm, le - se - pe + (f64::MIN_EXP - 1) / 2)
}

// The saturating cast covers the full range of binary64 scale factors.
pub(super) fn ldexp_sat(m: f64, e: f64) -> f64 {
    ldexp_f64(m, e as i32)
}

// mantissa 2^exponent, where the exponent can exceed i32.
#[derive(Clone, Copy)]
pub(crate) struct ScaledC64 {
    pub(crate) mantissa: C64,
    pub(crate) exponent: f64,
}

impl ScaledC64 {
    pub(crate) const ONE: Self = Self {
        mantissa: C64::ONE,
        exponent: 0.0,
    };

    pub(crate) fn to_c64(self) -> C64 {
        self.mantissa.ldexp(self.exponent as i32)
    }

    /// exp(l), also beyond f64 (`split_exp` clamps the exponent, which gives NaN far beyond it)
    pub(crate) fn exp(l: Dd) -> Self {
        // (from there on, the double-double remainder below has no correct digits)
        const MAX: f64 = pow2(60);
        let l = if l.hi.abs() > MAX {
            Dd::new(MAX.copysign(l.hi))
        } else {
            l
        };
        let exponent = (l.hi / LN_2).round();
        Self {
            mantissa: c64((l - Dd::LN_2 * exponent).hi.exp(), 0.0),
            exponent,
        }
    }

    /// `2^e` times this
    pub(crate) fn ldexp(self, e: i32) -> Self {
        Self {
            exponent: self.exponent + f64::from(e),
            ..self
        }
    }

    // The same value, exactly, with the larger component of a finite mantissa in [0.5, 1).
    pub(crate) fn normalized(self) -> Self {
        let Self { mantissa, exponent } = self;
        let (_, shift) = frexp_f64(mantissa.linf_norm());
        Self {
            mantissa: mantissa.ldexp(-shift),
            exponent: exponent + f64::from(shift),
        }
    }
}

impl From<C64> for ScaledC64 {
    fn from(mantissa: C64) -> Self {
        Self {
            mantissa,
            exponent: 0.0,
        }
    }
}

impl Mul for ScaledC64 {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self {
        Self {
            mantissa: self.mantissa * rhs.mantissa,
            exponent: self.exponent + rhs.exponent,
        }
    }
}

impl Mul<C64> for ScaledC64 {
    type Output = Self;

    // Scale the factor by its larger component, which then stays in range until the final
    // scaling.
    fn mul(self, rhs: C64) -> Self {
        self * Self::from(rhs).normalized()
    }
}

// As for `Mul<C64>`, scale a real factor or divisor by its exponent, but so that the mantissa
// does not shrink and round off its smaller component.
impl Mul<f64> for ScaledC64 {
    type Output = Self;

    fn mul(self, rhs: f64) -> Self {
        let (m, e) = frexp_f64(rhs);
        Self {
            mantissa: self.mantissa * (2.0 * m),
            exponent: self.exponent + f64::from(e - 1),
        }
    }
}

impl Div<f64> for ScaledC64 {
    type Output = Self;

    fn div(self, rhs: f64) -> Self {
        let (m, e) = frexp_f64(rhs);
        Self {
            mantissa: self.mantissa / m,
            exponent: self.exponent - f64::from(e),
        }
    }
}

// (-z)^p, for |z| > 1, with a separate scale.
// (1 - (z + 1) is -z to about an ulp of |z|.)
pub(super) fn neg_z_pow(z: C64, p: f64) -> ScaledC64 {
    let power = ScaledC64::from((-z).powf(p));
    if !z.is_finite() {
        power
    } else if power.mantissa.norm().is_normal() {
        power.normalized()
    } else {
        one_minus_z_pow(z + 1.0, p)
    }
}

// (1-z)^p, for finite z != 1.
pub(super) fn one_minus_z_pow_sqrt(z: C64, p: f64) -> ScaledC64 {
    // Unlike in xsf, a half power is a square root, which keeps a component that vanishes on
    // the cut.
    let half = p - p.round();
    if half.abs() == 0.5 {
        let power = one_minus_z_pow(z, p.round());
        let root = (1.0 - z).sqrt();
        let mantissa = power.mantissa * if half > 0.0 { root } else { 1.0 / root };
        ScaledC64 { mantissa, ..power }
    } else {
        one_minus_z_pow(z, p)
    }
}

// (1-z)^p, for finite z != 1, or NaN for a nonfinite p.
pub(super) fn one_minus_z_pow(z: C64, p: f64) -> ScaledC64 {
    scaled_pow(Dd::ONE - z.re, -z.im, p)
}

/// Double-double mantissa and its binary exponent, chosen from the larger component.
pub(super) fn frexp_dd(z: ComplexDd) -> (ComplexDd, i32) {
    let e = frexp_f64(C64::from(z).linf_norm()).1;
    (z.ldexp(-e), e)
}

// (real + i im)^p, for finite nonzero real + i im, or NaN for a nonfinite p.
pub(crate) fn scaled_pow(real: Dd, im: f64, p: f64) -> ScaledC64 {
    // (halving a nonfinite degree never reaches zero)
    if !p.is_finite() {
        return C64::NAN.into();
    }
    let n = p.round();
    let w = c64(real.hi, im);
    let (value, exponent) = integer_power(ComplexDd(real, Dd::new(im)), n);
    // The remaining exponent is small and barely amplifies rounding in 1-z.
    let mantissa = C64::from(value) * w.powf(p - n);
    ScaledC64 { mantissa, exponent }
}

// Unlike in xsf, keep the integral power in double-double until the final multiplication.
pub(super) fn integer_power(w: ComplexDd, n: f64) -> (ComplexDd, f64) {
    let multiply = |(z, i): (ComplexDd, f64), (w, j): (ComplexDd, f64)| {
        let (product, shift) = frexp_dd(z * w);
        (product, i + j + f64::from(shift))
    };
    let (mantissa, shift) = frexp_dd(w);
    let mut base = (mantissa, f64::from(shift));
    let mut value = None;
    let mut degree = n.abs();
    while degree != 0.0 {
        let half = (degree / 2.0).floor();
        if degree != 2.0 * half {
            value = Some(value.map_or(base, |value| multiply(value, base)));
        }
        degree = half;
        if degree != 0.0 {
            base = multiply(base, base);
        }
    }
    let (mut value, mut exponent) = value.unwrap_or((ComplexDd(Dd::ONE, Dd::ZERO), 0.0));
    if n < 0.0 {
        let ComplexDd(re, im) = value;
        let norm = re * re + im * im;
        value = ComplexDd(re / norm, -im / norm);
        exponent = -exponent;
    }
    (value, exponent)
}

// A subnormal has an absolute rounding error of at most one unit in its last place; a zero or
// nonfinite value may have lost all.
pub(super) fn rounding_loss(size: f64) -> f64 {
    if size.is_normal() {
        0.0
    } else if size.is_subnormal() {
        DENORM_MIN / size
    } else {
        1.0
    }
}

/// (1 - z)^(-a), from ln |1 - z| without rounding |1 - z| first
pub(super) fn pfaff_power(a: f64, z: C64) -> C64 {
    let log_modulus = 0.5 * z.re.mul_add(z.re - 2.0, z.im * z.im).ln_1p();
    let (sin, cos) = (a * z.im.atan2(1.0 - z.re)).sin_cos();
    c64(cos, sin) * (-a * log_modulus).exp()
}
