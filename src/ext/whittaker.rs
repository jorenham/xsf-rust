use num_complex::Complex;

use crate::ext::pfq::gamma_series;
use crate::ext::{Scaled, add_exp_in, ln_dd, ln_gamma};
use crate::utils::{is_neg_int, is_nonpos_int, pow2};
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::consts::{MACHEP, MAXLOG, MINLOG};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64};
use crate::xsf::complex::Num;
use crate::xsf::{
    Hyp1F1Arg, MAX_SERIES_ITERATIONS, Term, chgm_sum_dd, laguerre_poly, reflection_cos_sin,
};
use crate::{gammaln, gammasgn, hypu, rgamma};

/// Argument type for [`whittaker_m`] and [`whittaker_w`].
pub trait WhittakerArg: crate::sealed::Sealed + Sized {
    /// Evaluate $M_{\kappa,\mu}(z)$.
    fn whittaker_m(self, kappa: f64, mu: f64) -> Option<Self>;
    /// Evaluate $W_{\kappa,\mu}(z)$.
    fn whittaker_w(self, kappa: f64, mu: f64) -> Option<Self>;
}

impl WhittakerArg for f64 {
    #[inline]
    fn whittaker_m(self, kappa: f64, mu: f64) -> Option<Self> {
        whittaker_m_impl(kappa, mu, self)
    }
    #[inline]
    fn whittaker_w(self, kappa: f64, mu: f64) -> Option<Self> {
        whittaker_w_real(kappa, mu, self)
    }
}

impl WhittakerArg for Complex<f64> {
    #[inline]
    fn whittaker_m(self, kappa: f64, mu: f64) -> Option<Self> {
        whittaker_m_impl(kappa, mu, C64::from(self)).map(Into::into)
    }
    #[inline]
    fn whittaker_w(self, kappa: f64, mu: f64) -> Option<Self> {
        whittaker_w_complex(kappa, mu, C64::from(self)).map(Into::into)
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
/// - [`hyp1f1`](crate::hyp1f1): Kummer's confluent hypergeometric function $M(a, b, z)$
#[must_use]
pub fn whittaker_m<T: WhittakerArg>(kappa: f64, mu: f64, z: T) -> Option<T> {
    z.whittaker_m(kappa, mu)
}

/// Whether M and W are defined, apart from the poles of M in μ
fn is_valid<T: Scalar>(kappa: f64, mu: f64, z: T) -> bool {
    let valid_z = if T::COMPLEX {
        z.is_finite() || z == T::from(f64::INFINITY)
    } else {
        z.real() >= 0.0
    };
    valid_z && kappa.is_finite() && mu.is_finite()
}

/// Evaluate $M_{\kappa,\mu}(z)$ for real or complex `z`
fn whittaker_m_impl<T: Scalar>(kappa: f64, mu: f64, z: T) -> Option<T> {
    if !is_valid(kappa, mu, z) || is_neg_int(2.0 * mu) {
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
        let y = scale_checked(m, t, p, z).or_else(|| laguerre(q, b, p, z));
        y.unwrap_or_else(|| {
            // If one function overflows and the other underflows, only the size of e^t z^p tells
            // whether the infinity or 0 is right.
            let l = t.real() + p * z.abs().ln();
            let unknown = f.is_finite() && !m.is_finite() && l < 0.0
                || !f.is_finite() && m == T::from(0.0) && l > 0.0;
            if is_normal(m) || unknown {
                T::NAN
            } else {
                scale(m, t, p, z)
            }
        })
    };
    // With defined arguments, NaN means that the evaluation failed.
    Some(y).filter(|&y| !is_nan(y))
}

/// $M_{\kappa,\mu}(z)$ for b > 0 from the polynomial M(q, b, z) or M(b - q, b, -z) (DLMF 13.2.39)
fn laguerre<T: Scalar>(q: Dd, b: f64, p: f64, z: T) -> Option<T> {
    let (q, x) = if z.real() < 0.0 { (b - q, -z) } else { (q, z) };
    let poly = q.lo == 0.0 && is_nonpos_int(q.hi) && q.hi >= -MAX_SERIES_ITERATIONS;
    (b > 0.0 && poly).then_some(())?;
    let (m, _, e) = laguerre_poly(-q.hi as i32, b, x);
    scale_parts(m, e, x * -0.5, p, z)
}

/// Whittaker function $W_{\kappa,\mu}(z)$ for real parameters and real or complex argument
///
/// # Definition
///
/// $$
/// W_{\kappa,\mu}(z) = e^{-z/2} z^{\mu+1/2} U\left(\tfrac12 + \mu - \kappa, 1 + 2\mu, z\right),
/// $$
///
/// where $U(a, b, z)$ is Tricomi's confluent hypergeometric function, with principal branches cut
/// along the negative real axis [^DLMF].
///
/// - At $z = 0$ it is the limit along the positive real axis, which can be $\pm\infty$. At
///   $z = +\infty$ it is 0.
/// - For complex $z$ on the negative real axis, the sign of the zero imaginary part selects the
///   side of the branch cut.
/// - Returns `Some(NaN)` if real $z < 0$, $\kappa$ or $\mu$ is infinite, complex $z$ is nonfinite
///   other than $+\infty$, or any argument is NaN. For complex $z$ both components are NaN.
/// - Returns `None` if the evaluation fails numerically.
///
/// # Types
/// - `T`: [`f64`] or [`Complex<f64>`](num_complex::Complex).
///
/// # See also
/// - [`whittaker_m`]: Whittaker function $M_{\kappa,\mu}(z)$
/// - [`hypu`]: Tricomi's confluent hypergeometric function $U(a, b, x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/13.14.E3>.
#[must_use]
pub fn whittaker_w<T: WhittakerArg>(kappa: f64, mu: f64, z: T) -> Option<T> {
    z.whittaker_w(kappa, mu)
}

/// $W_{\kappa,\mu}(z)$ for real `z`
fn whittaker_w_real(kappa: f64, mu: f64, z: f64) -> Option<f64> {
    if !is_valid(kappa, mu, z) {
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
        let (f, t) = (hypu(a.hi, b, z), -0.5 * z);
        let y = scale(f, t, p, z);
        // ln(e^t z^p), and at most that of W for z -> 0 (DLMF 13.14.18), or for a = -n, where W has
        // the sign (-1)^n, by M(-n, b, z) >= 1 - n z / b > 0
        let l = t + p * z.ln();
        let first = || {
            let g = gammaln(b.max(2.0) - 1.0);
            let valid = a.lo == 0.0 && (y < 0.0) == (a.hi % 2.0 != 0.0);
            let n = if valid { -a.hi } else { f64::NAN };
            let poly = || gammaln(b + n) - gammaln(b) + (-n * z / b).ln_1p();
            ln_gamma(a).map_or_else(poly, |v| g - v.0.hi - 2.0 * mu * z.ln()) + l
        };
        if is_normal(f) && is_normal(y) || y.is_infinite() && first() > MAXLOG {
            y
        } else if !is_normal(f) && l <= 0.0 && f * l.exp() == 0.0 {
            0.0
        } else if is_normal(f) {
            let (f, e) = frexp_f64(f);
            scale_parts(f, -e, t, p, z).unwrap_or(y)
        } else {
            // (at an exact root of a polynomial U, f = 0 and the terms of the series cancel)
            let series = || whittaker_w_series(a, Dd::from(2.0 * mu) + 1.0, z);
            let y = (f != 0.0).then(series).flatten();
            y.or_else(|| whittaker_w_scaled(a, kappa, mu, z))?
        }
    };
    // With defined arguments, NaN means that the evaluation failed.
    Some(y).filter(|y| !y.is_nan())
}

/// $W_{\kappa,\mu}(z)$ for complex `z`
fn whittaker_w_complex(kappa: f64, mu: f64, z: C64) -> Option<C64> {
    if !is_valid(kappa, mu, z) {
        return Some(C64::NAN);
    }
    if z.im == 0.0 && z.re >= 0.0 {
        return whittaker_w_real(kappa, mu, z.re).map(C64::from);
    }
    // W is even in μ (DLMF 13.14.31).
    let (a, b, p) = parameters(kappa, mu.abs());
    let u = interpolate_dd(a, pole_distance(a.hi), |a| hypu(a, b, Complex::from(z)).into());
    let t = z * -0.5;
    // `scale` loses digits where e^(t/2) is subnormal.
    let subnormal = (t.re * 0.5).exp() < f64::MIN_POSITIVE;
    let parts = || scale_parts(u, 0, t, p, z);
    let y = subnormal.then(parts).flatten();
    y.or_else(|| scale_checked(u, t, p, z))
}

/// $W_{\kappa,\mu}(z)$ for a < 1, b = 1 + 2μ and small z > 0 by DLMF 13.14.33, or `None` if its
/// terms cancel
fn whittaker_w_series(a: Dd, b: Dd, z: f64) -> Option<f64> {
    // The terms of M(a, b, z) are at most about e^(-a z / b) and e^(2 (-a z)^(1/2)). Try this only
    // if they cancel at most half of the digits.
    let (eps, x) = (pow2(-100), -a.hi * z);
    (a < 1.0 && (x / b.hi).min(2.0 * x.sqrt()).exp() < pow2(50)).then_some(())?;
    // The terms have poles at an integer b. Near it, take the mean at b +- δ, where the error δ^2
    // of the mean balances the cancellation 1/δ of the terms.
    let near = (b - b.hi.round()).abs() < pow2(-36);
    let (delta, n) = if near { (pow2(-35), 2) } else { (0.0, 1) };
    let (l, sin) = (ln_dd(z), |x: Dd| reflection_cos_sin(2.0 * x).1);
    let mut terms = Vec::with_capacity(4);
    for b in [b + delta, b - delta].into_iter().take(n) {
        // f Γ(u) Γ(v) / Γ(w) z^(b/2) M(a, b, z), with DLMF 5.5.3 for the Γ of negative arguments
        for (a, b, f, uv, w) in [
            (a, b, sin(b - a) / sin(b), [b - a, Dd::ONE], b),
            (a - b + 1.0, -b + 2.0, sin(a) * Dd::FRAC_2_PI * 0.5, [b - 1.0, -a + 1.0], Dd::ONE),
        ] {
            // (sin(π a) is 0 for an integer a, and only subnormal for a subnormal μ)
            if f.hi.abs() >= f64::MIN_POSITIVE {
                let (m, err) = chgm_sum_dd(a, b, z, 0.0)?;
                let m = (m * f / n as f64, err / m.hi.abs() + eps * l.hi * l.hi);
                terms.push(gamma_series(uv, [w], m, (l * b - z) * 0.5, &mut [], true)?);
            }
        }
    }
    let (y, err) = add_exp_in(terms, Dd::exp, eps)?.to_f64();
    (err <= pow2(if y.is_normal() { -48 } else { -26 })).then_some(y)
}

/// $W_{\kappa,\mu}(z)$ for z > 0 and μ >= 0, also where U overflows or underflows, or `None` if its
/// estimated error is too large
fn whittaker_w_scaled(a: Dd, kappa: f64, mu: f64, z: f64) -> Option<f64> {
    // (w, err, l) with W = w e^l and the rounding error err of w, for a = 0 or a >= 1
    let start = |a: Dd| {
        if a == 0.0 {
            return Some((1.0, 0.0, ln_dd(z) * (mu + 0.5) - 0.5 * z));
        }
        // DLMF 13.4.4 with z t = x e^y, where e^(a y - x e^y) (x e^y + z)^c is largest at y = 0
        let (c, s, d) = (-a + 2.0 * mu, 2.0 * mu - z, 4.0 * a.hi * z);
        let g = s.abs() + s.hypot(d.sqrt());
        let x = 0.5 * if s > 0.0 { g } else { d / g };
        let (q, r) = (x / (x + z), z / (x + z));
        let f = |y: f64| {
            // ln((x e^y + z) / (x + z)) without cancellation
            let v = if y > 0.0 { q } else { r };
            let ln = (v * y.abs().exp_m1()).ln_1p() + y.min(0.0);
            (a.hi * y + c.hi * ln - x * y.exp_m1()).exp()
        };
        // The trapezoidal rule with step h errs by about e^(-pi^2 / h), as f is analytic for
        // |Im y| < pi / 2, and by e^(-2 (pi σ / h)^2) for a peak of width σ >= 2 h.
        let h = 0.5 / (x - c.hi * q * r + 4.0).sqrt();
        let side = |h: f64| {
            let terms = (1..4096).map(|k| f(h * f64::from(k)));
            terms.take_while(|&t| t > MACHEP).sum::<f64>()
        };
        let sum = 1.0 + side(h) + side(-h);
        let l = ln_dd(x) * a + ln_dd(Dd::from(x) + z) * c - x + ln_dd(z) * (0.5 - mu) - 0.5 * z;
        Some((h * sum, f64::EPSILON * sum, l - ln_gamma(a)?.0))
    };
    // a + m = 0 for an integer a <= 0, and else a + m >= 1
    let i = if a.is_integer() { 0.0 } else { 1.0 };
    let m = (i - a.floor().hi).max(0.0);
    let (w, err, l) = (m <= MAX_SERIES_ITERATIONS).then(|| start(a + m))??;
    let next = (i * m > 0.0).then(|| start(a + m + 1.0));
    let (w1, _, l1) = next.unwrap_or(Some((0.0, 0.0, l)))?;
    // W_κ, W_{κ-1}, and estimates of their rounding errors, all over 2^e e^l (DLMF 13.15.11)
    let (mut v, mut e, mut root) = ([w, w1 * (l1 - l).hi.exp(), err, 0.0], 0, false);
    for k in (1..=m as i32).rev().map(f64::from) {
        let (s, a_k) = (z - 2.0 * (kappa - k), a.hi + k);
        let t = (a_k + a.lo) * (a_k - 2.0 * mu + a.lo);
        let (f, g, err) = (s * v[0], t * v[1], s * v[2] - t * v[3]);
        // f - g = 0 also without the rounding of f and g
        root = f == g && s.mul_add(v[0], -f) == t.mul_add(v[1], -g);
        v = [f - g, v[0], err + (f64::EPSILON * f.abs().max(g.abs())).copysign(err), v[2]];
        if v[0].abs() > pow2(512) {
            (v, e) = (v.map(|w| w * pow2(-512)), e + 512);
        }
    }
    let y = Scaled::new(v[0], e, 0.0).map_or(0.0, |y| y.with_l(l).to_f64().0);
    // The sign, and whether W overflows or underflows, need fewer digits.
    let tol = pow2(if y.is_normal() { -40 } else { -26 });
    (v[2].abs() <= tol * v[0].abs() || i == 0.0 && root).then_some(y)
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

/// M(a, b, z) for a double-double `a`, with the poles of Γ at `a` and `b - a` (DLMF 13.7.2)
fn hyp1f1_dd<T: Scalar>(a: Dd, b: f64, z: T) -> T {
    let distance = pole_distance(a.hi).min(pole_distance(b - a.hi));
    interpolate_dd(a, distance, |a| z.hyp1f1(a, b))
}

/// The distance of `x` to the nearest pole of Γ
fn pole_distance(x: f64) -> f64 {
    (x - x.round().min(0.0)).abs()
}

/// f(a), interpolated between the floats around `a` where its rounding exceeds ε times the distance
/// to a pole of Γ, near which f is linear in `a`
fn interpolate_dd<T: Num>(a: Dd, distance: f64, f: impl Fn(f64) -> T) -> T {
    let Dd { hi, lo } = a;
    let y = f(hi);
    if !y.is_finite() || lo.abs() <= f64::EPSILON * distance {
        y
    } else {
        let next = if lo > 0.0 {
            hi.next_up()
        } else {
            hi.next_down()
        };
        y + (f(next) - y) * (lo / (next - hi))
    }
}

/// Real or complex functions for `whittaker_m` and `whittaker_w`
trait Scalar: Num + PartialEq + Term {
    const NAN: Self;

    fn exp(self) -> Self;
    fn powf(self, p: f64) -> Self;
    fn hyp1f1(self, a: f64, b: f64) -> Self;
    /// $h^2 e^{i (t + φ)}$ times `self`, for t = φ = 0 if real. A component that overflows is NaN
    /// if the rounding errors can change its sign.
    fn scale_polar(self, h: f64, t: f64, phi: f64) -> Self;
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
        // NaN instead of an overflowing polynomial, as the DLMF 13.2.39 branch of
        // `whittaker_m_impl` would then return 0 where M(b - a, b, -x) underflows
        Hyp1F1Arg::hyp1f1(self, a, b)
    }
    #[inline]
    fn scale_polar(self, h: f64, _: f64, _: f64) -> Self {
        h * self * h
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
        // NaN instead of infinities, as for `f64`
        Hyp1F1Arg::hyp1f1(Complex::from(self), a, b).into()
    }
    #[inline]
    fn scale_polar(self, h: f64, t: f64, phi: f64) -> Self {
        let w = Self::cis(t) * Self::cis(phi) * self;
        // The rounding error of e^{iφ}, and an assumed relative error of 2^-40 of `self`
        let err = (pow2(-40) + 2.0 * f64::EPSILON * phi.abs()) * w.norm();
        let scale = |x: f64| {
            let y = h * x * h;
            if y.is_infinite() && x.abs() <= err {
                f64::NAN
            } else {
                y
            }
        };
        c64(scale(w.re), scale(w.im))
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

/// $e^t z^p f$, also where $e^t$, $z^p$ or their product overflows or underflows
fn scale<T: Scalar>(f: T, t: T, p: f64, z: T) -> T {
    let (e, w) = (t.exp(), z.powf(p));
    let ew = e * w;
    if is_normal(e) && is_normal(w) && is_normal(ew) {
        ew * f
    } else {
        let h = (t.real() * 0.5).exp() * z.abs().powf(0.5 * p);
        f.scale_polar(h, t.imag(), p * z.imag().atan2(z.real()))
    }
}

/// $e^t z^p f$, or `None` if f is not normal, or if the result is NaN, or is infinite or 0 although
/// its logarithm is in range
fn scale_checked<T: Scalar>(f: T, t: T, p: f64, z: T) -> Option<T> {
    let y = scale(f, t, p, z);
    let l = || t.real() + p * z.abs().ln() + f.abs().ln();
    let valid = if y == T::from(0.0) {
        l() < MINLOG
    } else {
        y.is_finite() || !is_nan(y) && l() > MAXLOG
    };
    (is_normal(f) && valid).then_some(y)
}

/// $2^{-e} e^t z^p f$ from n equal parts $e^{t/n} z^{p/n} 2^{-k} \approx 1$, or `None` if n > 512
/// or if f is not normal
fn scale_parts<T: Scalar>(f: T, e: i32, t: T, p: f64, z: T) -> Option<T> {
    let (u, v) = (t.real(), p * z.abs().ln());
    // |u| / n and |v| / n are below 512, so that e^(t/n) and z^(p/n) are normal.
    let n = u.abs().max(v.abs()) / 256.0;
    let n = (n < 512.0 && is_normal(f)).then(|| (n as u32).next_power_of_two())?;
    let m = f64::from(n);
    let k = ((u + v) / (m * Dd::LN_2.hi)).round() as i32;
    let h = ((t / m).exp() * z.powf(p / m)).ldexp(-k);
    let y = (0..n.trailing_zeros()).fold(h, |y, _| y * y) * f;
    is_normal(y).then(|| y.ldexp(n.cast_signed() * k - e))
}
