use core::f64::consts::{FRAC_PI_2, PI};

use num_complex::{Complex, Complex64};

use super::jacobi_theta::{cispi, fourier};
use super::{dedekind_eta, fixed};
use crate::consts::MIN_SUBNORMAL_EXP;
use crate::elliprf;
use crate::utils::{Integer, pow2};
use crate::xsf::ComplexDd;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::consts::MAXLOG;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64, ldexp_f64};

/// Weierstrass elliptic function $\wp(z;g_2,g_3)$
///
/// # Definition
///
/// The even elliptic function with $\wp(z)=z^{-2}+O(z^2)$ at the origin and
/// $$
/// \wp'(z)^2=4\wp(z)^3-g_2\wp(z)-g_3.
/// $$
///
/// The invariants $g_2,g_3$ determine the period lattice [^DLMF].
///
/// - Returns $+\infty+0i$ at lattice points.
/// - Returns NaN in both components for nonfinite inputs or $g_2^3=27g_3^2$.
/// - Returns NaN if the period count is too large to resolve a fractional part.
///
/// # See also
/// - [`weierstrass_p_prime`]: derivative with respect to $z$
/// - [`weierstrass_half_periods`]: half-periods of the lattice
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/23.3>.
#[must_use]
pub fn weierstrass_p(z: Complex64, g2: Complex64, g3: Complex64) -> Complex64 {
    evaluate(Function::P, z.into(), g2.into(), g3.into()).into()
}

/// Derivative $\wp'(z;g_2,g_3)$ of the [Weierstrass elliptic function](weierstrass_p)
///
/// # Definition
///
/// The odd elliptic function $d\wp(z;g_2,g_3)/dz$ has triple poles at lattice points [^DLMF].
///
/// - Returns $+\infty+0i$ at lattice points.
/// - Returns NaN in both components for nonfinite inputs or $g_2^3=27g_3^2$.
/// - Returns NaN if the period count is too large to resolve a fractional part.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/23.3>.
#[must_use]
pub fn weierstrass_p_prime(z: Complex64, g2: Complex64, g3: Complex64) -> Complex64 {
    evaluate(Function::Prime, z.into(), g2.into(), g3.into()).into()
}

/// Weierstrass zeta function $\zeta(z;g_2,g_3)$
///
/// # Definition
///
/// The odd meromorphic function with $\zeta'(z)=-\wp(z)$ for the same invariants as the
/// [Weierstrass elliptic function](weierstrass_p) [^DLMF].
///
/// - Returns $+\infty+0i$ at lattice points.
/// - Returns NaN in both components for nonfinite inputs or $g_2^3=27g_3^2$.
/// - Returns NaN if the period count is too large to resolve a fractional part.
///
/// # See also
/// - [`weierstrass_sigma`]: Weierstrass sigma function
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/23.2>.
#[must_use]
pub fn weierstrass_zeta(z: Complex64, g2: Complex64, g3: Complex64) -> Complex64 {
    evaluate(Function::Zeta, z.into(), g2.into(), g3.into()).into()
}

/// Weierstrass sigma function $\sigma(z;g_2,g_3)$
///
/// # Definition
///
/// The entire function with $\sigma'(0)=1$ and logarithmic derivative $\sigma'/\sigma$ equal to the
/// [Weierstrass zeta function](weierstrass_zeta) with the same invariants [^DLMF].
///
/// - Returns zero at lattice points.
/// - Returns NaN in both components for nonfinite inputs or $g_2^3=27g_3^2$.
/// - Returns NaN if the period count is too large to resolve a fractional part.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/23.2>.
#[must_use]
pub fn weierstrass_sigma(z: Complex64, g2: Complex64, g3: Complex64) -> Complex64 {
    evaluate(Function::Sigma, z.into(), g2.into(), g3.into()).into()
}

/// Half-periods $(\omega_1,\omega_3)$ of the [Weierstrass elliptic function](weierstrass_p)
///
/// # Definition
///
/// Returns a pair with $\Im(\omega_3/\omega_1)>0$ such that $2\omega_1,2\omega_3$ generate the
/// period lattice with invariants $g_2,g_3$. The basis is not unique [^DLMF].
///
/// - Returns NaN in all components for nonfinite inputs or $g_2^3=27g_3^2$.
///
/// # See also
/// - [`weierstrass_invariants`]: inverse conversion
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/23.22>.
#[must_use]
pub fn weierstrass_half_periods(g2: Complex64, g3: Complex64) -> (Complex64, Complex64) {
    match periods(g2.into(), g3.into()) {
        Some((w1, w3, _)) => (w1.into(), w3.into()),
        None => (C64::NAN.into(), C64::NAN.into()),
    }
}

/// Half-periods and e3. Pick the most isolated root first so the other two can approach one another
/// without spoiling the accuracy of the short period.
fn periods(g2: C64, g3: C64) -> Option<(C64, C64, C64)> {
    if !g2.is_finite() || !g3.is_finite() {
        return None;
    }
    // Scale the roots by a power of two before forming the discriminant.
    let exponent = |z: C64, n| {
        if z == C64::ZERO {
            MIN_SUBNORMAL_EXP
        } else {
            frexp_f64(z.linf_norm()).1.div_euclid(n)
        }
    };
    let k = exponent(g2, 4).max(exponent(g3, 6));
    let scale = |z: C64, n| c64(ldexp_f64(z.re, n), ldexp_f64(z.im, n));
    let a = scale(g2, -4 * k);
    let b = scale(g3, -6 * k);
    let dd = |z: C64| ComplexDd(z.re.into(), z.im.into());
    let delta = C64::from(dd(a) * dd(a) * dd(a) + (dd(b) * dd(b)).scale(-27.0));
    if delta == C64::ZERO {
        return None;
    }

    // Cardano for 4e^3 - a e - b = 0. Take the larger radicand and obtain the second cube root from
    // the product to keep the branches consistent.
    let mut r = (-delta / 27.0).sqrt();
    if (r * b.conj()).re < 0.0 {
        r = -r;
    }
    let u = (b + r).powf(1.0 / 3.0) * 0.5;
    let v = a / (12.0 * u);
    let h = c64(-0.5, 0.5 * 3.0_f64.sqrt());
    let mut e = u + v;
    for root in [h * u + h.conj() * v, h.conj() * u + h * v] {
        if root.norm_sqr() > e.norm_sqr() {
            e = root;
        }
    }
    e -= ((4.0 * e * e - a) * e - b) / (12.0 * e * e - a);

    // Recover e2-e3 directly, even near a double root (DLMF 23.3).
    //
    // Δ = 16 (e1-e2)² (e1-e3)² (e2-e3)² = (12 e1² - a)² (e2-e3)².
    let mut gap = delta.sqrt() / (12.0 * e * e - a);
    if (gap * e.conj()).re < 0.0 {
        gap = -gap;
    }
    let d = (3.0 * e + gap) * 0.5;
    let m = gap / d;
    // DLMF 23.6.16 and 23.22. The ordering puts m and 1-m in the right half-plane for Carlson's
    // K(m) = R_F(0, 1-m, 1).
    let rf = |x: C64| C64::from(elliprf(Complex64::ZERO, x.into(), Complex64::ONE));
    let factor = pow2(-k) / d.sqrt();
    Some((rf(C64::ONE - m) * factor, C64::I * rf(m) * factor, scale(e - d, 2 * k)))
}

#[derive(Clone, Copy)]
enum Function {
    P,
    Prime,
    Zeta,
    Sigma,
}

fn evaluate(f: Function, z: C64, g2: C64, g3: C64) -> C64 {
    let Some((w1, w3, e3)) = periods(g2, g3) else {
        return C64::NAN;
    };
    let tau = w3 / w1;
    let u = z / (2.0 * w1);
    let n = (u.im / tau.im).round();
    let m = (u.re - n * tau.re).round();
    let shift = m * w1 + n * w3;
    let r = z - 2.0 * shift;
    // Once the spacing of the period count reaches one, its fractional part is lost.
    if !r.is_finite() || m.abs().max(n.abs()) >= 1.0 / f64::EPSILON {
        return C64::NAN;
    }
    if r == C64::ZERO {
        return if matches!(f, Function::Sigma) {
            C64::ZERO
        } else {
            C64::INFINITY
        };
    }

    let s = FRAC_PI_2 / w1;
    let v = s * r;
    let y = v.im.abs();
    let theta = |j, x: C64| fourier::<0>(j, x.re, x.im, tau.re, PI * tau.im);
    let t1 = theta(1, v);
    // DLMF 23.6.7. For j = 1, 2 the sums omit q^(1/4) exp(|Im v|).
    if matches!(f, Function::P) {
        let c = theta(2, C64::ZERO) * theta(3, C64::ZERO);
        return e3 + (s * c * theta(4, v) * (-y).exp() / t1).powi(2);
    }
    let d = fourier::<1>(1, 0.0, 0.0, tau.re, PI * tau.im);
    if matches!(f, Function::Prime) {
        // Multiply the differences in DLMF 23.6.5-7, taking the sign from -2/z^3.
        return -2.0
            * (s / t1).powi(3)
            * d
            * d
            * theta(2, v)
            * theta(3, v)
            * theta(4, v)
            * (-2.0 * y).exp();
    }

    // DLMF 23.6.8, 23.6.9, 23.6.13. Restore the quasi-periods using the Legendre relation (DLMF
    // 23.2.14-16), η1 ω3 - η3 ω1 = iπ/2.
    let eta = -s * (PI / 6.0) * fourier::<3>(1, 0.0, 0.0, tau.re, PI * tau.im) / d;
    let quasi = (eta * shift - C64::I * (FRAC_PI_2 * n)) / w1;
    if matches!(f, Function::Zeta) {
        let derivative = fourier::<1>(1, v.re, v.im, tau.re, PI * tau.im);
        return 2.0 * quasi + (eta * r / w1 + s * derivative / t1);
    }
    let exponent = eta * r * r / (2.0 * w1) + 2.0 * quasi * (r + shift);
    let value = (t1 / (s * d) * C64::cis(exponent.im)).mul_exp(exponent.re + y);
    if m.is_even() && n.is_even() {
        value
    } else {
        -value
    }
}

/// Weierstrass invariants $(g_2,g_3)$ of a lattice
///
/// # Definition
///
/// For the lattice $L$ generated by $2\omega_1,2\omega_3$, returns [^DLMF]
/// $$
/// g_2=60\sum_{0\ne w\in L}w^{-4},\qquad
/// g_3=140\sum_{0\ne w\in L}w^{-6}.
/// $$
///
/// - Returns NaN in all components for nonfinite inputs, $\omega_1=0$ or
///   $\Im(\omega_3/\omega_1)\le 0$.
///
/// # See also
/// - [`weierstrass_half_periods`]: inverse conversion
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/23.3>.
#[must_use]
pub fn weierstrass_invariants(w1: Complex64, w3: Complex64) -> (Complex64, Complex64) {
    let Some((tau, w)) = reduced(w1, w3) else {
        return (C64::NAN.into(), C64::NAN.into());
    };
    let (a, b, _) = constants(tau);
    // DLMF 23.6.2-4 and 23.3. Each root has the common factor (π/(2ω1))²/3.
    let s = (FRAC_PI_2 / w).powi(2) / 3.0;
    let g2 = 12.0 * (a * a + a * b + b * b) * s * s;
    let g3 = 4.0 * (a + 2.0 * b) * (a - b) * (-2.0 * a - b) * s * s * s;
    (g2.into(), g3.into())
}

/// Klein's absolute invariant $J(\tau)$
///
/// # Definition
///
/// For a lattice with period ratio $\tau$ and invariants $g_2,g_3$, returns [^DLMF]
/// $$
/// J(\tau)=\frac{g_2^3}{g_2^3-27g_3^2}=\frac{j(\tau)}{1728}.
/// $$
///
/// - Returns NaN in both components for nonfinite inputs or $\Im\tau\le 0$.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/23.15.E7>.
#[must_use]
pub fn klein_invariant(tau: Complex64) -> Complex64 {
    let height = tau.im;
    let Some((tau, w)) = reduced(Complex64::ONE, tau) else {
        return C64::NAN.into();
    };
    let (a, b, c) = constants(tau);
    // DLMF 23.15.7. Factor q² out of the denominator before it can underflow.
    let ratio = (a * a + a * b + b * b).powi(3) / (c * b * (a + b)).powi(2);
    let phase = cispi(Dd::new(-2.0 * tau.re));
    // The exponential amplifies rounding in Im τ. Recover it from the invariant area.
    let scale = ratio * phase * (4.0 / 27.0);
    if tau.im > MAXLOG {
        scale.mul_exp(f64::INFINITY).into()
    } else {
        let norm = Dd::new(w.re) * w.re + Dd::new(w.im) * w.im;
        let exponent = Dd::FRAC_PI_2.mul_pwr2(4.0) * (Dd::new(height) / norm);
        (scale * exponent.lo.exp()).mul_exp(exponent.hi).into()
    }
}

/// θ2^4, θ4^4 and θ2^4/q at zero.
fn constants(tau: C64) -> (C64, C64, C64) {
    let t = PI * tau.im;
    let fourth = |j| fourier::<0>(j, 0.0, 0.0, tau.re, t.min(f64::MAX)).powi(4);
    let c = fourth(2);
    (c * cispi(tau.re.into()) * (-t).exp(), fourth(4), c)
}

/// Use a common fixed-point grid for both generators so translations are exact.
fn reduced(w1: Complex64, w3: Complex64) -> Option<(C64, C64)> {
    if !w1.is_finite() || !w3.is_finite() {
        return None;
    }
    let (x, y, i) = fixed::pair(w1.re, w1.im);
    let (u, v, j) = fixed::pair(w3.re, w3.im);
    let shift = i.max(j);
    let b = Complex::new(x << (shift - i), y << (shift - i));
    let a = Complex::new(u << (shift - j), v << (shift - j));
    let area = &a.im * &b.re - &a.re * &b.im;
    if area <= 0.into() {
        return None;
    }
    let (tau, w, _) = dedekind_eta::reduce(a, b, area, shift);
    Some((tau, w))
}
