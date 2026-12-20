//! Translated into pure Rust from `xsf/wright.h` (scipy/xsf@90cc595). Original author: Piers
//! Lawrence (ACM TOMS 917).

use core::f64::consts::PI;

use crate::xsf::c64::{C64, ViaC64, c64};
use num_complex::Complex64;

const TWOITERTOL: f64 = f64::EPSILON;
/// `pi - PI`, the low word of `pi` in double-double
const PI_LO: f64 = 1.224_646_799_147_353_2e-16;
const I: C64 = C64::I;

fn wrightomega_ext(z: C64) -> C64 {
    let pi = PI;

    // extract real and imaginary parts of z
    let (x, y) = (z.re, z.im);

    // compute if we are near the branch cuts
    //
    // Unlike in xsf, these distances are compensated for `pi - PI`, as `y = +-PI` lies inside the
    // strip `|y| < pi`, but `y -+ PI` is 0 there, which put such `y` on a cut, for some `x` on its
    // outer side.
    let ympi = (y - pi) - PI_LO;
    let yppi = (y + pi) + PI_LO;
    let near = 0.1e-1;

    // Test for floating point exceptions
    if x.is_nan() || y.is_nan() {
        // NaN output for NaN inpu
        return C64::NAN;
    } else if x.is_infinite() && x.is_sign_negative() && yppi > 0.0 && ympi < 0.0 {
        // Signed zeros between branches
        return if y.abs() <= pi / 2.0 {
            if y >= 0.0 { C64::ZERO } else { c64(0.0, -0.0) }
        } else {
            if y >= 0.0 {
                c64(-0.0, 0.0)
            } else {
                c64(-0.0, -0.0)
            }
        };
    } else if x.is_infinite() || y.is_infinite() {
        // Asymptotic for large z
        return c64(x, y);
    }

    // Test if exactly on the singular points
    if x == -1.0 && y.abs() == pi {
        return c64(-1.0, 0.0);
    }

    // Choose approximation based on region
    let mut w: C64;
    #[allow(clippy::manual_range_contains)]
    if -2.0 < x && x <= 1.0 && 1.0 < y && y < 2.0 * pi {
        // Region 1: upper branch point
        // Series about z = -1 + Pi*I
        let pz = (2.0 * c64(x + 1.0, ympi)).conj().sqrt().conj();
        w = -1.0
            + (I + (1.0 / 3.0
                + (-1.0 / 36.0 * I + (1.0 / 270.0 + 1.0 / 4320.0 * I * pz) * pz) * pz)
                * pz)
                * pz;
    } else if -2.0 < x && x <= 1.0 && -2.0 * pi < y && y < -1.0 {
        // Region 2: lower branch point
        // Series about z = -1 - Pi*I
        let pz = (2.0 * c64(x + 1.0, yppi)).conj().sqrt().conj();
        w = -1.0
            + (-I
                + (1.0 / 3.0 + (1.0 / 36.0 * I + (1.0 / 270.0 - 1.0 / 4320.0 * I * pz) * pz) * pz)
                    * pz)
                * pz;
    } else if x <= -2.0 && yppi > 0.0 && ympi < 0.0 {
        // Region 3: between branch cuts
        // Series: About -infinity
        let pz = z.exp();
        if pz == C64::ZERO {
            // sf_error(underflow)
            //
            // Unlike in xsf, `pz` itself, as the series loses the sign of a zero real part
            return pz;
        }
        w = (1.0 + (-1.0 + (3.0 / 2.0 + (-8.0 / 3.0 + 125.0 / 24.0 * pz) * pz) * pz) * pz) * pz;
    } else if (-2.0 < x && x <= 1.0 && -1.0 <= y && y <= 1.0)
        || ((-2.0 < x) && (x - 0.1e1) * (x - 0.1e1) + y * y <= pi * pi)
    {
        // Region 4: Mushroom
        // Series about z=1
        let pz = z - 1.0;
        w = 1.0 / 2.0
            + 1.0 / 2.0 * z
            + (1.0 / 16.0 + (-1.0 / 192.0 + (-1.0 / 3072.0 + 13.0 / 61440.0 * pz) * pz) * pz)
                * pz
                * pz;
    } else {
        let (t, pz) = if x <= -0.105e1 && pi < y && y - pi <= -0.75e0 * (x + 0.1e1) {
            // Region 5: Top wing
            // Negative log series
            let t = c64(x, ympi);
            (t, (-t).ln())
        } else if x <= -0.105e1 && 0.75e0 * (x + 0.1e1) < y + pi && y + pi <= 0.0e0 {
            // Region 6: Bottom wing
            // Negative log series
            let t = c64(x, yppi);
            (t, (-t).ln())
        } else {
            // Region 7: Everywhere else
            // Series solution about infinity
            (z, z.ln())
        };
        w = t - pz;
        if z.norm() > 1e50 {
            // Series is accurate and the iterative scheme could overflow
            //
            // Unlike in xsf, this skips the negligible correction terms below, which can overflow.
            return w;
        }
        let mut fac = pz / t;
        w += fac;
        fac /= t;
        w += fac * (0.5 * pz - 1.0);
        fac /= t;
        w += fac * (pz * pz / 3.0 - 3.0 * pz / 2.0 + 1.0);
    }

    // Regularize if near branch cuts
    let (s, z) = if x <= -0.1e1 + near && (ympi.abs() <= near || yppi.abs() <= near) {
        let y = if ympi.abs() <= near { ympi } else { yppi };
        (-1.0, c64(x, y))
    } else {
        (1.0, z)
    };

    // Iteration one
    w = s * w;
    let r = z - s * w - w.ln();
    let wp1 = s * w + 1.0;
    let e = r / wp1 * (2.0 * wp1 * (wp1 + 2.0 / 3.0 * r) - r)
        / (2.0 * wp1 * (wp1 + 2.0 / 3.0 * r) - 2.0 * r);
    w *= 1.0 + e;

    // Iteration two
    if ((2.0 * w * w - 8.0 * w - 1.0) * r.norm().powf(4.0)).norm()
        >= TWOITERTOL * 72.0 * wp1.norm().powf(6.0)
    {
        let r = z - s * w - w.ln();
        let wp1 = s * w + 1.0;
        let e = r / wp1 * (2.0 * wp1 * (wp1 + 2.0 / 3.0 * r) - r)
            / (2.0 * wp1 * (wp1 + 2.0 / 3.0 * r) - 2.0 * r);
        w *= 1.0 + e;
    }

    // Undo regularization
    s * w
}

fn wrightomega_real(x: f64) -> f64 {
    if x.is_nan() {
        return x;
    }

    // if (isinf(x)) {
    //     if (x > 0.0) {
    //         return x;
    //     } else {
    //         return 0.0;
    //     }
    // }
    if x.is_infinite() {
        // Positive infinity is asymptotically x
        // Negative infinity is zero
        return if x.is_sign_positive() { x } else { 0.0 };
    }

    // if (x < -50.0) {
    //     w = exp(x);
    //     if (w == 0.0) {
    //         sf_error("wrightomega", SF_ERROR_UNDERFLOW, "underflow in exponential series");
    //     }
    //     return w;
    // }
    if x < -50.0 {
        // Skip the iterative scheme because it exp(x) is already accurate to double precision.
        let w = x.exp();
        if w == 0.0 {
            // underflow in exponential series
        }
        return w;
    }
    // if (x > 1e20) {
    //     return x;
    // }
    if x > 1e20 {
        // Skip the iterative scheme because the result is just x to double precision
        return x;
    }

    // Split into three distinct intervals (-inf,-2), [-2,1), [1,inf)
    // if (x < -2.0) {
    //     w = exp(x);
    // } else if (x < 1) {
    //     w = exp(2.0*(x-1.0)/3.0);
    // } else {
    //     w = log(x);
    //     w = x - w + w/x;
    // }
    let w = if x < -2.0 {
        // exponential is approx < 1.3-1 accurate
        x.exp()
    } else if x < 1.0 {
        // on [-2,1) approx < 1.5e-1 accurate
        (2.0 * (x - 1.0) / 3.0).exp()
    } else {
        // infinite series with 2 terms approx <1.7e-1 accurate
        let w = x.ln();
        x - w + w / x
    };

    // Iteration one of Fritsch, Shafer, and Crowley (FSC) iteration
    // r = x - w - log(w);
    let r = x - w - w.ln();
    // wp1 = w + 1.0;
    let wp1 = w + 1.0;
    // e = r/wp1*(2.0*wp1*(wp1+2.0/3.0*r)-r)/(2.0*wp1*(wp1+2.0/3.0*r)-2.0*r);
    let e = r / wp1 * (2.0 * wp1 * (wp1 + 2.0 / 3.0 * r) - r)
        / (2.0 * wp1 * (wp1 + 2.0 / 3.0 * r) - 2.0 * r);
    // w = w*(1.0+e);
    let w = w * (1.0 + e);

    // Iteration two (if needed based on the condition number)
    // if (fabs((2.0*w*w-8.0*w-1.0)*pow(fabs(r),4.0)) >= TWOITERTOL*72.0*pow(fabs(wp1),6.0)) {
    //     r = x - w - log(w);
    //     wp1 = w+1.0;
    //     e = r/wp1*(2.0*wp1*(wp1+2.0/3.0*r)-r)/(2.0*wp1*(wp1+2.0/3.0*r)-2.0*r);
    //     w = w*(1.0+e);
    // }
    // return w;
    if ((2.0 * w * w - 8.0 * w - 1.0) * r.abs().powf(4.0)).abs()
        >= TWOITERTOL * 72.0 * wp1.abs().powf(6.0)
    {
        let r = x - w - w.ln();
        let wp1 = w + 1.0;
        let e = r / wp1 * (2.0 * wp1 * (wp1 + 2.0 / 3.0 * r) - r)
            / (2.0 * wp1 * (wp1 + 2.0 / 3.0 * r) - 2.0 * r);
        w * (1.0 + e)
    } else {
        w
    }
}

pub trait WrightOmegaArg: crate::sealed::Sealed {
    fn wrightomega(self) -> Self;
}

impl WrightOmegaArg for f64 {
    #[inline]
    fn wrightomega(self) -> Self {
        wrightomega_real(self)
    }
}

impl WrightOmegaArg for Complex64 {
    #[inline]
    fn wrightomega(self) -> Self {
        self.via(wrightomega_ext)
    }
}

/// Wright omega function $\omega(z)$
///
/// Corresponds to [`scipy.special.wrightomega`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.wrightomega.html
///
/// # Definition
///
/// $$
/// \omega(z) + \ln \omega(z) = z
/// $$
///
/// where $z$ is real or complex, and $\ln$ is the principal branch of the logarithm [^DLMF].
///
/// # See also
/// - [`lambertw`](crate::lambertw): Lambert W function $W_k(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/4.13.E1_2>.
#[must_use]
#[inline]
pub fn wrightomega<T: WrightOmegaArg>(z: T) -> T {
    z.wrightomega()
}
