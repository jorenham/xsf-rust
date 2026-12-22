use core::f64::consts::LN_2;

use num_complex::Complex;

use crate::utils::{is_neg_int, is_nonpos_int};
use crate::xsf::c64::C64;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::complex::Num;
use crate::xsf::{MAX_SERIES_ITERATIONS, Term, laguerre_poly};
use crate::{gammasgn, hyp1f1, hypu, rgamma};

/// Argument type for [`whittaker_m`].
pub trait WhittakerMArg: crate::sealed::Sealed + Sized {
    /// Evaluate $M_{\kappa,\mu}(z)$.
    fn whittaker_m(self, kappa: f64, mu: f64) -> Option<Self>;
}

impl WhittakerMArg for f64 {
    #[inline]
    fn whittaker_m(self, kappa: f64, mu: f64) -> Option<Self> {
        whittaker_m_impl(kappa, mu, self)
    }
}

impl WhittakerMArg for Complex<f64> {
    #[inline]
    fn whittaker_m(self, kappa: f64, mu: f64) -> Option<Self> {
        whittaker_m_impl(kappa, mu, C64::from(self)).map(Into::into)
    }
}

/// Whittaker function $M_{\kappa,\mu}(z)$ for real parameters and real or complex argument
///
/// # Definition
///
/// $$
/// M_{\kappa,\mu}(z) = e^{-z/2} z^{\mu+1/2} M\left(\tfrac12 + \mu - \kappa, 1 + 2\mu, z\right),
/// $$
///
/// where $M(a, b, z)$ is Kummer's confluent hypergeometric function, with the principal branch of
/// $z^{\mu+1/2}$ cut along the negative real axis [^DLMF].
///
/// - At $z = 0$ and $z = +\infty$ it is the limit along the positive real axis, which can be
///   $\pm\infty$.
/// - For complex $z$ on the negative real axis, the sign of the zero imaginary part selects the
///   side of the branch cut.
/// - Returns `Some(NaN)` if real $z < 0$, $2\mu$ is a negative integer, $\kappa$ or $\mu$ is
///   infinite, complex $z$ is nonfinite other than $+\infty$, or any argument is NaN. For complex
///   $z$ both components are NaN.
/// - Returns `None` if the evaluation fails numerically.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/13.14.E2>.
///
/// # Types
/// - `T`: [`f64`] or [`Complex<f64>`](num_complex::Complex).
///
/// # See also
/// - [`whittaker_w`]: Whittaker function $W_{\kappa,\mu}(z)$
/// - [`hyp1f1`]: Kummer's confluent hypergeometric function $M(a, b, z)$
#[must_use]
pub fn whittaker_m<T: WhittakerMArg>(kappa: f64, mu: f64, z: T) -> Option<T> {
    z.whittaker_m(kappa, mu)
}

/// Evaluate $M_{\kappa,\mu}(z)$ for real or complex `z`
fn whittaker_m_impl<T: Scalar>(kappa: f64, mu: f64, z: T) -> Option<T> {
    let valid_z = if T::COMPLEX {
        z.is_finite() || z == T::from(f64::INFINITY)
    } else {
        z.real() >= 0.0
    };
    if !(valid_z && kappa.is_finite() && mu.is_finite()) || is_neg_int(2.0 * mu) {
        return Some(T::NAN);
    }
    let (a, b, p) = parameters(kappa, mu);
    let y = if z == T::from(0.0) {
        // DLMF 13.14.14: M_{κ,μ}(z) ~ z^{μ+1/2} as z -> 0
        T::from(if p > 0.0 { 0.0 } else { f64::INFINITY })
    } else if z == T::from(f64::INFINITY) {
        // DLMF 13.14.20: M grows like Γ(b) / Γ(a) e^{z/2} z^{-κ}, or is e^{-z/2} times a polynomial
        let s = rgamma_sign(a) * gammasgn(b);
        T::from(if s == 0.0 {
            0.0
        } else {
            f64::INFINITY.copysign(s)
        })
    } else {
        // As b = 1 + 2μ rounds, keep exact the parameter at whose poles of Γ the dominant term of M
        // vanishes (DLMF 13.7.2): a for Re z >= 0, else b - a.
        let q = if z.real() < 0.0 {
            b - (Dd::from(mu) + 0.5 + kappa)
        } else {
            a
        };
        let f = hyp1f1_dd(q, b, z);
        // DLMF 13.2.39 moves the exponential factor of M out of the overflowing or underflowing
        // function.
        let (m, t) = if is_normal(f) || is_nan(f) {
            (f, z * -0.5)
        } else {
            (hyp1f1_dd(b - q, b, -z), z * 0.5)
        };
        let y = scale(m, t, p, z);
        if is_normal(m) || !is_nan(m) && f.is_finite() == m.is_finite() {
            y
        } else {
            // M is unknown if one function overflows and the other one underflows.
            let unknown = f.is_finite() || m == T::from(0.0);
            laguerre(q, b, p, z).unwrap_or(if unknown { T::NAN } else { y })
        }
    };
    // With defined arguments, NaN means that the evaluation failed.
    Some(y).filter(|&y| !is_nan(y))
}

/// $M_{\kappa,\mu}(z)$ for b > 0 from the polynomial M(q, b, z) or M(b - q, b, -z) (DLMF 13.2.39),
/// scaled by a power of 2
fn laguerre<T: Scalar>(q: Dd, b: f64, p: f64, z: T) -> Option<T> {
    let (q, x) = if z.real() < 0.0 { (b - q, -z) } else { (q, z) };
    if !(b > 0.0 && q.lo == 0.0 && is_neg_int(q.hi) && q.hi >= -MAX_SERIES_ITERATIONS) {
        return None;
    }
    let (m, _, e) = laguerre_poly(-q.hi as i32, b, x);
    // e^(-x/2) = 2^-k e^t, with |e^t z^p| ~ 1
    let k = ((0.5 * x.real() - p * x.abs().ln()) / LN_2).round();
    let l = Dd::LN_2 * k;
    let y = scale(m, x * -0.5 + l.hi + l.lo, p, z);
    is_normal(y).then(|| y.ldexp((-e).saturating_sub(k as i32)))
}

/// Whittaker function $W_{\kappa,\mu}(z)$ for real parameters and nonnegative argument
///
/// # Definition
///
/// $$
/// W_{\kappa,\mu}(z) = e^{-z/2} z^{\mu+1/2} U\left(\tfrac12 + \mu - \kappa, 1 + 2\mu, z\right),
/// $$
///
/// where $U(a, b, z)$ is Tricomi's confluent hypergeometric function [^DLMF].
///
/// - At $z = 0$ and $z = \infty$ it is the limit, which can be $\pm\infty$ at $z = 0$.
/// - Returns `Some(NaN)` if $z < 0$, $\kappa$ or $\mu$ is infinite, or any argument is NaN.
/// - Returns `None` if the evaluation fails numerically.
///
/// # See also
/// - [`whittaker_m`]: Whittaker function $M_{\kappa,\mu}(z)$
/// - [`hypu`]: Tricomi's confluent hypergeometric function $U(a, b, x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/13.14.E3>.
#[must_use]
pub fn whittaker_w(kappa: f64, mu: f64, z: f64) -> Option<f64> {
    if !(z >= 0.0 && kappa.is_finite() && mu.is_finite()) {
        return Some(f64::NAN);
    }
    // W is even in μ (DLMF 13.14.31).
    let mu = mu.abs();
    let (a, b, p) = parameters(kappa, mu);
    let y = if z == 0.0 {
        // DLMF 13.14.15 - 13.14.19
        let s = rgamma_sign(a);
        if mu == 0.5 {
            rgamma(1.0 - kappa)
        } else if mu < 0.5 || s == 0.0 {
            0.0
        } else {
            f64::INFINITY.copysign(s)
        }
    } else if z == f64::INFINITY {
        // DLMF 13.14.21
        0.0
    } else {
        scale(hypu(a.hi, b, z), -0.5 * z, p, z)
    };
    // With defined arguments, NaN means that the evaluation failed.
    Some(y).filter(|y| !y.is_nan())
}

/// `(1/2 + μ - κ, 1 + 2μ, μ + 1/2)`, with the first in double-double, as M and U can depend
/// strongly on it near a nonpositive integer
fn parameters(kappa: f64, mu: f64) -> (Dd, f64, f64) {
    let p = Dd::from(mu) + 0.5;
    (p - kappa, 2.0 * p.hi, p.hi)
}

/// The sign of 1/Γ(a), or 0 where a is a nonpositive integer, for a double-double `a`
fn rgamma_sign(a: Dd) -> f64 {
    let f = a.lo.floor();
    if !is_nonpos_int(a.hi) {
        gammasgn(a.hi)
    } else if a.lo == f {
        0.0
    } else if (a.hi % 2.0 == 0.0) == (f % 2.0 == 0.0) {
        // Γ has the sign (-1)^n on (n, n + 1) for an integer n <= 0, here n = a.hi + f.
        1.0
    } else {
        -1.0
    }
}

/// M(a, b, z), interpolated between the floats around `a` where its rounding moves `a` or `b - a`
/// by more than ε times its distance to a pole of Γ, near which M is linear in `a` (DLMF 13.7.2)
fn hyp1f1_dd<T: Scalar>(a: Dd, b: f64, z: T) -> T {
    let Dd { hi, lo } = a;
    let m = z.hyp1f1(hi, b);
    let pole_distance = |x: f64| (x - x.round().min(0.0)).abs();
    if !m.is_finite() || lo.abs() <= f64::EPSILON * pole_distance(hi).min(pole_distance(b - hi)) {
        m
    } else {
        let next = if lo > 0.0 {
            hi.next_up()
        } else {
            hi.next_down()
        };
        m + (z.hyp1f1(next, b) - m) * (lo / (next - hi))
    }
}

/// Real or complex functions for `whittaker_m`
trait Scalar: Num + PartialEq + Term {
    const NAN: Self;

    fn exp(self) -> Self;
    fn powf(self, p: f64) -> Self;
    fn hyp1f1(self, a: f64, b: f64) -> Self;
}

impl Scalar for f64 {
    const NAN: Self = Self::NAN;

    #[inline]
    fn exp(self) -> Self {
        Self::exp(self)
    }
    #[inline]
    fn powf(self, p: f64) -> Self {
        Self::powf(self, p)
    }
    #[inline]
    fn hyp1f1(self, a: f64, b: f64) -> Self {
        hyp1f1(a, b, self)
    }
}

impl Scalar for C64 {
    const NAN: Self = Self::NAN;

    #[inline]
    fn exp(self) -> Self {
        Self::exp(self)
    }
    #[inline]
    fn powf(self, p: f64) -> Self {
        Self::powf(self, p)
    }
    #[inline]
    fn hyp1f1(self, a: f64, b: f64) -> Self {
        hyp1f1(a, b, Complex::from(self)).into()
    }
}

/// Whether either component is NaN
#[inline]
fn is_nan<T: Num>(z: T) -> bool {
    z.real().is_nan() || z.imag().is_nan()
}

/// Whether `z` is finite with a normal largest component
#[inline]
fn is_normal<T: Num>(z: T) -> bool {
    z.is_finite() && z.real().abs().max(z.imag().abs()).is_normal()
}

/// $e^t z^p f$, in 2 or 16 equal parts if $e^t$, $z^p$ or their product overflows or underflows
fn scale<T: Scalar>(f: T, t: T, p: f64, z: T) -> T {
    let part = |n: f64| {
        let (e, w) = ((t / n).exp(), z.powf(p / n));
        let h = e * w;
        (h, is_normal(e) && is_normal(w) && is_normal(h))
    };
    let (h, normal) = part(1.0);
    if normal {
        return h * f;
    }
    let (h, _) = part(2.0);
    let y = h * f * h;
    if is_normal(h) || !is_normal(f) {
        return y;
    }
    // e^(t/16) is normal for |z| <= 2^14.
    let (h, normal) = part(16.0);
    let y16 = (0..16).fold(f, |y, _| y * h);
    if normal && is_normal(y16) { y16 } else { y }
}
