//! Translated into pure Rust from `xsf/expint.h` (scipy/xsf@69fdcb3).
//!
//! The functions exp1, expi below are based on translations of the Fortran code
//! by Shanjie Zhang and Jianming Jin from the book
//!
//!  Shanjie Zhang, Jianming Jin,
//!  Computation of Special Functions,
//!  Wiley, 1996,
//!  ISBN: 0-471-11963-6,
//!  LC: QA351.C45.

use core::f64::consts::PI;

use num_complex::Complex;

use crate::consts::{EGAMMA, SQRT_TAU};
use crate::utils::mul_exp;
use crate::xsf::c64::{C64, ViaC64, c64};
use crate::xsf::cephes::consts::{MACHEP, MAXLOG};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, two_sum};
use crate::xsf::cephes::polevl::polevl;
use crate::xsf::cephes::{gamma, igam_fac, igamc, lgam_stirling_corr, lgam1p, ln_igam_fac, psi};

fn exp1_f64(x: f64) -> f64 {
    // ============================================
    // Purpose: Compute exponential integral E1(x)
    // Input :  x  --- Argument of E1(x)
    // Output:  E1 --- E1(x)  ( x > 0 )
    // ============================================
    const GA: f64 = EGAMMA;

    if x == 0.0 {
        f64::INFINITY
    } else if x <= 1.0 {
        // Unlike in xsf, add the leading term x of the series to -GA first, which is exact where E1
        // is smallest, x >= GA / 2
        let mut tail = 0.0;
        let mut r = 1.0;
        for k in 1..26 {
            let k = f64::from(k);
            r = -r * k * x / (k + 1.0).powi(2);
            // EPSILON / 8 is an ulp of E1(1), the smallest value here; adding such a term would
            // make `x * tail` a slow subnormal for a tiny x
            if r.abs() <= f64::EPSILON / 8.0 {
                break;
            }
            tail += r;
        }
        (x - GA) + x * tail - x.ln()
    } else {
        let m = 20 + (80.0 / x) as i32;
        let mut t0 = 0.0;
        for k in (1..=m).rev() {
            let k = f64::from(k);
            t0 = k / (1.0 + k / (x + t0));
        }
        let t = 1.0 / (x + t0);
        (-x).exp() * t
    }
}

pub(crate) fn exp1_c64(z: C64) -> C64 {
    exp1_c64_scaled::<false>(z)
}

// Halve E1 before multiplying by the exponential if that factor would overflow.
pub(crate) fn exp1_half_c64(z: C64) -> C64 {
    exp1_c64_scaled::<true>(z)
}

fn exp1_c64_scaled<const HALF: bool>(z: C64) -> C64 {
    // ====================================================
    // Purpose: Compute complex exponential integral E1(z)
    // Input :  z   --- Argument of E1(z)
    // Output:  CE1 --- E1(z)
    // ====================================================
    const EL: f64 = EGAMMA;

    let scale = if HALF { 0.5 } else { 1.0 };

    let x = z.re;
    let a0 = z.norm();
    // Continued fraction converges slowly near negative real axis,
    // so use power series in a wedge around it until radius 40.0
    let xt = -2.0 * z.im.abs();

    if a0 == 0.0 {
        return C64::INFINITY;
    }
    let mut ce1;
    // The power series terms cancel by roughly exp(abs(z) + Re z)
    //
    // Unlike in xsf, for |z| < 5 use the fraction above the measured error crossover at
    // |z| + Re z = 2 (x = 1 in `exp1_f64`), instead of at 4
    if (a0 < 5.0 && a0 + x <= 2.0) || ((x < xt) && (a0 < 40.0)) {
        // Power series. Unlike in xsf, without the leading term, which is added to `-EL` first (see
        // `exp1_f64`)
        ce1 = C64::ZERO;
        let mut cr = C64::ONE;
        for k in 1..501 {
            cr = -cr * z * (f64::from(k) / f64::from(k + 1).powi(2));
            ce1 += cr;
            if cr.norm() < (ce1 + 1.0).norm() * 1e-15 {
                break;
            }
        }
        if (x <= 0.0) && z.is_real() {
            // Careful on the branch cut -- use the sign of the imaginary part
            //  to get the right sign on the factor if pi.
            ce1 = (z - EL) + z * ce1 - (-z).ln() - PI.copysign(z.im) * C64::I;
        } else {
            ce1 = (z - EL) + z * ce1 - z.ln();
        }
        ce1 *= scale;
    } else if a0 < 5.0 && z.is_real() {
        // Unlike in xsf, the real E1, which is more accurate than the continued fraction
        ce1 = c64(exp1_f64(x) * scale, 0.0);
    } else if (x < xt) && (z.im.abs() < 1.0) {
        // Unlike in xsf, as so close to the cut the fraction can miss part of the jump of `2 pi i`
        // across it, E1 on the cut on the side of `z` (the principal value, approximated by the
        // fraction, minus `pi i` times the sign of `Im z`) plus the integral of
        // `E1'(t) = -exp(-t) / t` from there to `z`, with `exp(-x)` last, as it can overflow
        // before E1 does
        let pv = exp1_cf(c64(x, 0.0)).re;
        let e1 = if z.im.abs() < -x * f64::MIN_POSITIVE {
            // the integral is `i y / x` as `y^2` underflows, with `exp(-x)` in halves around the
            // division, as `y / x` would lose bits as a subnormal, and `y exp(-x)` can overflow
            let half = -x / 2.0;
            c64(pv * scale, 0.0).mul_exp(-x)
                - (c64(0.0, z.im).mul_exp(half) / x * scale).mul_exp(half)
        } else {
            ((pv - exp1_vertical(x, z.im)) * scale).mul_exp(-x)
        };
        ce1 = e1 - (PI * scale).copysign(z.im) * C64::I;
    } else {
        let zc = exp1_cf(z);
        ce1 = if x <= -2.0 * MAXLOG {
            // Unlike in xsf, which gives NaN or infinite parts here, `exp(-x)` split around
            // the rotation, as that would lose a tiny `zc` part to underflow
            (c64(0.0, -z.im).exp() * zc.mul_exp(MAXLOG) * scale).mul_exp(-x - MAXLOG)
        } else if x < -MAXLOG {
            // `exp(-x)` overflows before E1 does, so apply it in two halves
            let h = (-x / 2.0).exp();
            (c64(0.0, -z.im).exp() * (zc * h)) * (h * scale)
        } else {
            ((-z).exp() * zc) * scale
        };
    }
    ce1
}

/// `exp(z) E1(z)` from the continued fraction of E1 <https://dlmf.nist.gov/6.9>
///
/// ```text
///                  1     1     1     2     2     3     3
/// E1 = exp(-z) * ----- ----- ----- ----- ----- ----- ----- ...
///                Z +   1 +   Z +   1 +   Z +   1 +   Z +
/// ```
fn exp1_cf(z: C64) -> C64 {
    let mut zc = C64::ZERO;
    let mut zd = 1.0 / z;
    let mut zdc = zd;
    zc += zdc;
    for k in 1..501 {
        let fk = f64::from(k);
        zd = 1.0 / (zd * fk + 1.0);
        zdc *= zd - 1.0;
        zc += zdc;

        zd = 1.0 / (zd * fk + z);
        zdc *= z * zd - 1.0;
        zc += zdc;
        if (zdc.norm() <= zc.norm() * 1e-15) && (k > 20) {
            break;
        }
    }
    zc
}

/// `exp(x)` times the integral of `exp(-t) / t` from `x` to `x + i y`, for `|y| < 1` and
/// `|x| > 39`, from the Taylor series of `exp(-u) / (x + u)` at 0 up to `k = 19`, beyond which
/// its terms `a_k (i y)^(k + 1) / (k + 1)` are below `EPSILON` relative to the first one, with
/// `x a_k + a_(k - 1) = (-1)^k / k!`
fn exp1_vertical(x: f64, y: f64) -> C64 {
    let iy = c64(0.0, y);
    let (.., sum) = (1..20).fold((1.0 / x, 1.0, iy, iy / x), |(a, f, p, sum), k| {
        let k = f64::from(k);
        let f = -f / k;
        let a = (f - a) / x;
        let p = p * iy;
        (a, f, p, sum + p * (a / (k + 1.0)))
    });
    sum
}

// Taylor series at the zero r = EI_ZERO + EI_ZERO_LO, generated by tools/coeffs/expi_coeffs.py.
// Integrating exp(r + h)/(r + h) gives the coefficient of h^k as exp(r) (-1)^(k-1) sum_{j=0}^{k-1}
// (-r)^j/j! / (k r^k). The alternating sum is bounded by 1. For q = |h|/r <= 1/16 the tail relative
// to the linear term is at most q^13 / (14 (1 - q)) < 2^-55. The switch measures |h| from the
// rounded zero, which can exceed 1/16 by a rounding error that leaves this bound intact.
const EI_ZERO: f64 = 0.372_507_410_781_366_6;
const EI_ZERO_LO: f64 = 1.314_018_341_438_602_8e-17;
const EI_RADIUS: f64 = EI_ZERO / 16.0;
const EI_COEFF: [f64; 13] = [
    28_926.955_305_435_45,
    -11_673.463_991_167_164,
    4_743.765_650_402_431,
    -1_943.796_645_723_498_8,
    804.531_839_982_138_2,
    -337.155_827_178_746_9,
    143.534_948_809_675_1,
    -62.378_801_528_915_42,
    27.886_297_962_942_05,
    -12.969_697_383_536_516,
    6.522_376_145_438_925,
    -3.281_607_866_398_561_5,
    3.896_215_733_907_167_2,
];

fn expi_f64(x: f64) -> f64 {
    // ============================================
    // Purpose: Compute exponential integral Ei(x)
    // Input :  x  --- Argument of Ei(x)
    // Output:  EI --- Ei(x)
    // ============================================
    const GA: f64 = EGAMMA;

    if x == 0.0 {
        f64::NEG_INFINITY
    } else if x < 0.0 {
        -exp1_f64(-x)
    } else if (x - EI_ZERO).abs() <= EI_RADIUS {
        // Unlike in xsf, expand at the zero to avoid cancellation with log(x).
        let h = (x - EI_ZERO) - EI_ZERO_LO;
        h * polevl(h, &EI_COEFF)
    } else if x.abs() <= 40.0 {
        // Power series around x=0
        let mut ei = 1.0;
        let mut r = 1.0;

        for k in 1..=100 {
            let k = f64::from(k);
            r = r * k * x / ((k + 1.0) * (k + 1.0));
            ei += r;
            if (r / ei).abs() <= 1.0e-15 {
                break;
            }
        }
        GA + x.ln() + x * ei
    } else if x.is_infinite() {
        // Special use-case needed because exp(inf) / inf is undefined/NaN
        f64::INFINITY
    } else {
        // Asymptotic expansion (the series is not convergent)
        let mut ei = 1.0;
        let mut r = 1.0;
        for k in 1..=20 {
            r = r * f64::from(k) / x;
            ei += r;
        }
        if x > MAXLOG {
            // `exp(x)` overflows before `Ei(x)` does, so apply it in two halves
            let h = (x / 2.0).exp();
            h * (h / x * ei)
        } else {
            x.exp() / x * ei
        }
    }
}

pub(crate) fn expi_c64(z: C64) -> C64 {
    // ============================================
    // Purpose: Compute exponential integral Ei(x)
    // Input :  x  --- Complex argument of Ei(x)
    // Output:  EI --- Ei(x)
    // ============================================
    // Unlike in xsf, expand at the zero before the log and branch jump can cancel.
    let d = z - EI_ZERO;
    // Comparing the components first avoids the norm for most arguments.
    if d.re.abs() <= EI_RADIUS && d.im.abs() <= EI_RADIUS && d.norm() <= EI_RADIUS {
        let h = d - EI_ZERO_LO;
        return h * polevl(h, &EI_COEFF);
    }
    let mut cei = -exp1_c64(-z);
    if z.im > 0.0 {
        cei += c64(0.0, PI);
    } else if z.im < 0.0 {
        cei -= c64(0.0, PI);
    } else if z.re > 0.0 {
        cei += c64(0.0, PI.copysign(z.im));
    }
    cei
}

//
// Compute a factor of the exponential integral E1.
// This is used in scaled_exp1(x) for moderate values of x.
//
// The function uses the continued fraction expansion given in equation 5.1.22
// of Abramowitz & Stegun, "Handbook of Mathematical Functions".
// For n=1, this is
//
//    E1(x) = exp(-x)*C(x)
//
// where C(x), expressed in the notation used in A&S, is the continued fraction
//
//            1    1    1    2    2    3    3
//    C(x) = ---  ---  ---  ---  ---  ---  ---  ...
//           x +  1 +  x +  1 +  x +  1 +  x +
//
// Here, we pull a factor of 1/z out of C(x), so
//
//    E1(x) = (exp(-x)/x)*F(x)
//
// and a bit of algebra gives the continued fraction expansion of F(x) to be
//
//            1    1    1    2    2    3    3
//    F(x) = ---  ---  ---  ---  ---  ---  ---  ...
//           1 +  x +  1 +  x +  1 +  x +  1 +
//
fn expint1_factor_cont_frac(x: f64) -> f64 {
    // The number of terms to use in the truncated continued fraction
    // depends on x.  Larger values of x require fewer terms.
    let m = 20 + (80.0 / x) as i32;
    let mut t0 = 0.0;
    for k in (1..=m).rev() {
        let k = f64::from(k);
        t0 = k / (x + k / (1.0 + t0));
    }
    1.0 / (1.0 + t0)
}

pub trait ExpIntArg: crate::sealed::Sealed {
    fn expi(self) -> Self;
    fn exp1(self) -> Self;
}

impl ExpIntArg for f64 {
    #[inline]
    fn expi(self) -> Self {
        expi_f64(self)
    }

    #[inline]
    fn exp1(self) -> Self {
        exp1_f64(self)
    }
}

impl ExpIntArg for Complex<f64> {
    #[inline]
    fn expi(self) -> Self {
        self.via(expi_c64)
    }

    #[inline]
    fn exp1(self) -> Self {
        self.via(exp1_c64)
    }
}

/// Exponential integral $E_1(z)$ for real or complex input
///
/// Corresponds to [`scipy.special.exp1`][exp1].
///
/// [exp1]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.exp1.html
///
/// # Definition
///
/// $$
/// E_1(z) = \int_z^\infty \frac{e^{-t}}{t} \dd t
/// $$
///
/// where $z \ne 0$, and the path does not cross the negative real axis or pass through the origin
/// [^DLMF].
///
/// - Returns `NaN` for `f64` $x < 0$.
///
/// # See also
/// - [`scaled_exp1`]: scaled exponential integral $x e^x E_1(x)$
/// - [`expn`]: generalized exponential integral $E_\nu(x)$
/// - [`expi`]: exponential integral $\mathrm{Ei}(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/6.2.E1>.
#[must_use]
#[inline]
pub fn exp1<T: ExpIntArg>(z: T) -> T {
    z.exp1()
}

/// Exponential integral $\mathrm{Ei}(z)$ for real or complex input
///
/// Corresponds to [`scipy.special.expi`][expi].
///
/// [expi]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.expi.html
///
/// # Definition
///
/// $$
/// \mathrm{Ei}(x) = \int_{-\infty}^x \frac{e^t}{t} \dd t
/// $$
///
/// where $x \ne 0$ is real, and the integral is a Cauchy principal value for $x > 0$ [^DLMF].
///
/// - For complex $z$, $\mathrm{Ei}$ is the analytic continuation from $(0, \infty)$, with a branch
///   cut along the negative real axis.
///
/// # See also
/// - [`exp1`]: exponential integral $E_1(z)$
/// - [`expn`]: generalized exponential integral $E_\nu(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/6.2.E5> and
///   <https://dlmf.nist.gov/6.2.E6>.
#[must_use]
#[inline]
pub fn expi<T: ExpIntArg>(z: T) -> T {
    z.expi()
}

/// Scaled exponential integral $x e^x E_1(x)$ for real input
///
/// # Definition
///
/// $$
/// F(x) = x e^x E_1(x), \qquad E_1(x) = \int_x^\infty \frac{e^{-t}}{t} \dd t
/// $$
///
/// where $x > 0$ [^DLMF].
///
/// - $F(0) = 0$, $F$ is increasing on $[0, \infty)$, and $F(x) \to 1$ as $x \to \infty$.
/// - Returns `NaN` for $x < 0$.
///
/// # See also
/// - [`exp1`]: exponential integral $E_1(z)$
/// - [`expi`]: exponential integral $\mathrm{Ei}(z)$
/// - [`scaled_expn`]: scaled generalized exponential integral $x e^x E_\nu(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/6.2.E1>.
#[must_use]
#[inline]
pub fn scaled_exp1(x: f64) -> f64 {
    if x < 0.0 {
        f64::NAN
    } else if x == 0.0 {
        0.0
    } else if x <= 1.0 {
        // For small x, the naive implementation is sufficiently accurate.
        x * x.exp() * exp1_f64(x)
    } else if x <= 1250.0 {
        // For moderate x, use the continued fraction expansion.
        expint1_factor_cont_frac(x)
    } else {
        // For large x, use the asymptotic expansion.  This is equation 5.1.51
        // from Abramowitz & Stegun, "Handbook of Mathematical Functions".
        1.0 + (-1.0 + (2.0 + (-6.0 + (24.0 - 120.0 / x) / x) / x) / x) / x
    }
}

/// Order type for [`expn`] and [`scaled_expn`].
pub trait ExpnOrder: crate::sealed::Sealed {
    /// Evaluates [`expn`] for this order.
    fn expn(self, x: f64) -> f64;
    /// Evaluates [`scaled_expn`] for this order.
    fn scaled_expn(self, x: f64) -> f64;
}

impl ExpnOrder for u32 {
    #[inline]
    fn expn(self, x: f64) -> f64 {
        crate::xsf::cephes::expn(self, x)
    }

    #[inline]
    fn scaled_expn(self, x: f64) -> f64 {
        f64::from(self).scaled_expn(x)
    }
}

// Unlike in xsf, `expn` also accepts real orders.
impl ExpnOrder for f64 {
    #[inline]
    fn expn(self, x: f64) -> f64 {
        expn_f64(self, x)
    }

    #[inline]
    fn scaled_expn(self, x: f64) -> f64 {
        scaled_expn_f64(self, x)
    }
}

/// Generalized exponential integral, $E_\nu(x)$
///
/// # Definition
///
/// $$
/// E_\nu(x) = x^{\nu-1} \Gamma(1-\nu, x)
/// $$
///
/// where $\nu$ is real, $x > 0$, and $\Gamma(a, x)$ is the upper incomplete gamma function [^DLMF].
///
/// - Returns `NaN` for $x < 0$.
///
/// # Types
/// - `N`: either [`u32`] for integer order or [`f64`] for real order
///
/// # See also
/// - [`scaled_expn`]: scaled generalized exponential integral $x e^x E_\nu(x)$
/// - [`exp1`]: exponential integral $E_1(z)$
/// - [`expi`]: exponential integral $\mathrm{Ei}(z)$
/// - [`scipy.special.expn`][scipy]: Corresponding function in SciPy for integer order
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.expn.html
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.19.E1>.
#[must_use]
#[inline]
pub fn expn<N: ExpnOrder>(n: N, x: f64) -> f64 {
    n.expn(x)
}

/// Scaled generalized exponential integral, $x e^x E_\nu(x)$
///
/// # Definition
///
/// $$
/// x e^x E_\nu(x) = e^x x^\nu \Gamma(1-\nu, x)
/// $$
///
/// where $\nu$ is real, $x > 0$, and $\Gamma(a, x)$ is the upper incomplete gamma function [^DLMF].
///
/// - Returns `NaN` for $x < 0$.
/// - For orders below $-2^{53}$, where $1 - \nu$ is inexact, results just above $x = 1 - \nu$ can
///   be inaccurate.
///
/// # Types
/// - `N`: either [`u32`] for integer order or [`f64`] for real order
///
/// # See also
/// - [`expn`]: generalized exponential integral $E_\nu(x)$
/// - [`scaled_exp1`]: scaled exponential integral $x e^x E_1(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.19.E1>.
#[must_use]
#[inline]
pub fn scaled_expn<N: ExpnOrder>(nu: N, x: f64) -> f64 {
    nu.scaled_expn(x)
}

fn scaled_expn_f64(nu: f64, x: f64) -> f64 {
    if nu == 1.0 {
        return scaled_exp1(x);
    }

    if nu.is_nan() || x.is_nan() || x < 0.0 {
        f64::NAN
    } else if nu == f64::INFINITY {
        0.0
    } else if nu == 0.0 || x.is_infinite() {
        1.0
    } else if x == 0.0 {
        if nu > 0.0 { 0.0 } else { f64::INFINITY }
    } else if nu == f64::NEG_INFINITY {
        f64::INFINITY
    } else if expn_use_series(nu, x) {
        x * (x.exp() * expn_series(nu, x))
    } else if let Some(gap) = expn_cf_gap(nu, x) {
        scaled_expn_cf(nu, x, gap)
    } else {
        scaled_expn_gamma(nu, x)
    }
}

fn expn_f64(nu: f64, x: f64) -> f64 {
    if nu.is_nan() || x.is_nan() || x < 0.0 {
        return f64::NAN;
    }
    if x.is_infinite() || nu == f64::INFINITY {
        return 0.0;
    }
    if x == 0.0 || nu == f64::NEG_INFINITY {
        return if nu > 1.0 {
            (nu - 1.0).recip()
        } else {
            f64::INFINITY
        };
    }

    if expn_use_series(nu, x) {
        // Multiplying by x can lose precision for subnormal x.
        return expn_series(nu, x);
    }
    if nu < -127.0 && expn_cf_gap(nu, x).is_none() {
        return expn_large_shape(nu, x);
    }

    let scaled = scaled_expn_f64(nu, x);
    if x <= 1.0 {
        scaled / (x * x.exp())
    } else if x > MAXLOG {
        mul_exp(scaled / x, -x)
    } else {
        (-x).exp() * (scaled / x)
    }
}

fn expn_use_series(nu: f64, x: f64) -> bool {
    x <= 1.0 && nu >= 0.5
}

fn expn_cf_gap(nu: f64, x: f64) -> Option<f64> {
    // Halve the continued fraction denominators before adding x and nu.
    let gap = 0.5 * x + 0.5 * nu;
    (x > 1.0 && gap > 0.5).then_some(gap)
}

fn expn_large_shape(nu: f64, x: f64) -> f64 {
    // E = Q(a, x) Γ(a) / x^a. Combine the powers in Stirling's formula before
    // exponentiating. Near x = a/e, rounding log(a/x) to f64 loses precision in a * (log(a/x) - 1).
    let a = 1.0 - Dd::new(nu);
    if a.hi / x >= 1024.0 {
        // For a >= 128 E already exceeds f64::MAX. This also keeps the double-double ratio bounded.
        return f64::INFINITY;
    }
    // Halve a and x so the back multiplication in division stays finite.
    let log_ratio = (a * 0.5 / (0.5 * x)).log() - 1.0;
    // Screen the exponent before multiplying by a, which can be close to f64::MAX.
    if log_ratio.hi > 1100.0 / a.hi {
        return f64::INFINITY;
    }
    if log_ratio.hi < -750.0 / a.hi {
        return 0.0;
    }

    let e = a * log_ratio;
    let prefactor = SQRT_TAU / a.hi.sqrt() * igamc(a.hi, x);
    mul_exp(prefactor * (e.lo + lgam_stirling_corr(a.hi)).exp(), e.hi)
}

fn expn_series(nu: f64, x: f64) -> f64 {
    // DLMF 8.19.8 and 8.19.10. Combine the gamma pole with the nearest series term.
    // For x <= 1, the terms beyond k = LAST (including the combined pole) are negligible.
    const LAST: u32 = 20;
    let order = nu.round();
    let pole = (order - 1.0) as u32;
    // Keep the pole helper out of the fold to encourage inlining.
    let pole_term = if pole <= LAST {
        expint_series_pole(pole, order - nu, x)
    } else {
        0.0
    };
    (0..=LAST).rev().fold(0.0, |sum, k| {
        let coefficient = if k == pole {
            pole_term
        } else {
            (nu - f64::from(k + 1)).recip()
        };
        coefficient - x / f64::from(k + 1) * sum
    })
}

fn expint_series_pole(k: u32, delta: f64, x: f64) -> f64 {
    let log_x = x.ln();
    if delta == 0.0 {
        psi(f64::from(k + 1)) - log_x
    } else {
        let log_gamma = (1..=k).fold(lgam1p(delta), |s, j| s - (-delta / f64::from(j)).ln_1p());
        let z = log_gamma - delta * log_x;
        if z > 0.5 {
            // powf avoids magnifying the rounding error in log(x) for tiny x.
            (log_gamma.exp() * x.powf(-delta) - 1.0) / delta
        } else {
            z.exp_m1() / delta
        }
    }
}

fn scaled_expn_gamma(nu: f64, x: f64) -> f64 {
    // For positive shape, F = x Q(a, x) / (x^a exp(-x) / Gamma(a)).
    let (a, offset) = two_sum(1.0, -nu);
    let q = igamc(a, x);
    if a <= 128.0 {
        // Use ν directly in the power and correct for the rounding of 1 - ν in Γ(a).
        let p = x.powf(0.5 * nu);
        let correction = if offset == 0.0 {
            1.0
        } else {
            (offset * psi(a)).exp()
        };
        p * (p * (gamma(a) * q * x.exp() * correction))
    } else {
        let xq = x * q;
        let fac = igam_fac(a, x);
        if fac >= f64::MIN_POSITIVE {
            xq / fac
        } else {
            mul_exp(xq, -ln_igam_fac(a, x))
        }
    }
}

fn scaled_expn_cf(nu: f64, x: f64, gap: f64) -> f64 {
    // DLMF 8.9.2 (contracted 8.19.17), with halved denominators and quartered numerators.
    // Steed's algorithm sums the differences of successive convergents.
    let mut d = (gap + 1.0).recip();
    let mut term = -0.25 * nu * d;
    let mut h = gap + term;
    for k in 2..=1_000 {
        let k = f64::from(k);
        let ad = -0.25 * k * ((nu + (k - 1.0)) * d);
        d = (gap + k + ad).recip();
        let ratio = -ad * d;
        term *= ratio;
        h += term;
        if term.abs() <= MACHEP * (1.0 - ratio.abs()) * h.abs() {
            return (0.5 * x) / h;
        }
    }
    // Near x = 1 - ν, the fraction converges too slowly for large -ν.
    scaled_expn_gamma(nu, x)
}
