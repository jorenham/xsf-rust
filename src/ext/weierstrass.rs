use core::f64::consts::{FRAC_PI_2, PI, SQRT_2};

use num_bigint::BigInt;
use num_complex::{Complex, Complex64};

use super::jacobi_theta::{cispi, fourier};
use super::{dedekind_eta, fixed};
use crate::consts::MIN_SUBNORMAL_EXP;
use crate::elliprf;
use crate::utils::{Integer, pow2};
use crate::xsf::ComplexDd;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::consts::MAXLOG;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64};
use crate::xsf::complex::Num as _;

/// Weierstrass elliptic function $\wp(z; g_2, g_3)$
///
/// # Definition
///
/// The even elliptic function with $\wp(z) = z^{-2} + O(z^2)$ at the origin and
/// $$
/// \wp\'(z)^2 = 4\wp(z)^3 - g_2\wp(z) - g_3.
/// $$
///
/// The invariants $g_2, g_3$ determine the period lattice [^DLMF].
///
/// - Returns $+\infty + 0i$ at lattice points.
/// - Returns `Some(NaN)` for nonfinite inputs or $g_2^3 = 27g_3^2$.
/// - Returns `None` if the period count is too large to resolve a fractional part.
///
/// # See also
/// - [`weierstrass_p_prime`]: derivative with respect to $z$
/// - [`weierstrass_half_periods`]: half-periods of the lattice
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/23.3>.
#[must_use]
pub fn weierstrass_p(z: Complex64, g2: Complex64, g3: Complex64) -> Option<Complex64> {
    evaluate(Function::P, z.into(), g2.into(), g3.into()).map(Into::into)
}

/// Derivative $\wp\'(z; g_2, g_3)$ of the [Weierstrass elliptic function](weierstrass_p)
///
/// # Definition
///
/// The odd elliptic function $d\wp(z; g_2, g_3)/dz$ has triple poles at lattice points [^DLMF].
///
/// - Returns $+\infty + 0i$ at lattice points.
/// - Returns `Some(NaN)` for nonfinite inputs or $g_2^3 = 27g_3^2$.
/// - Returns `None` if the period count is too large to resolve a fractional part.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/23.3>.
#[must_use]
pub fn weierstrass_p_prime(z: Complex64, g2: Complex64, g3: Complex64) -> Option<Complex64> {
    evaluate(Function::Prime, z.into(), g2.into(), g3.into()).map(Into::into)
}

/// Weierstrass zeta function $\zeta(z; g_2, g_3)$
///
/// # Definition
///
/// The odd meromorphic function with $\zeta\'(z) = -\wp(z)$ for the same invariants as the
/// [Weierstrass elliptic function](weierstrass_p) [^DLMF].
///
/// - Returns $+\infty + 0i$ at lattice points.
/// - Returns `Some(NaN)` for nonfinite inputs or $g_2^3 = 27g_3^2$.
/// - Returns `None` if the period count is too large to resolve a fractional part.
///
/// # See also
/// - [`weierstrass_sigma`]: Weierstrass sigma function
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/23.2>.
#[must_use]
pub fn weierstrass_zeta(z: Complex64, g2: Complex64, g3: Complex64) -> Option<Complex64> {
    evaluate(Function::Zeta, z.into(), g2.into(), g3.into()).map(Into::into)
}

/// Weierstrass sigma function $\sigma(z; g_2, g_3)$
///
/// # Definition
///
/// The entire function with $\sigma\'(0) = 1$ and logarithmic derivative $\sigma\'/\sigma$ equal to
/// the [Weierstrass zeta function](weierstrass_zeta) with the same invariants [^DLMF].
///
/// - Returns zero at lattice points.
/// - Returns `Some(NaN)` for nonfinite inputs or $g_2^3 = 27g_3^2$.
/// - Returns `None` if the period count is too large to resolve a fractional part.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/23.2>.
#[must_use]
pub fn weierstrass_sigma(z: Complex64, g2: Complex64, g3: Complex64) -> Option<Complex64> {
    evaluate(Function::Sigma, z.into(), g2.into(), g3.into()).map(Into::into)
}

/// Half-periods $(\omega_1, \omega_3)$ of the [Weierstrass elliptic function](weierstrass_p)
///
/// # Definition
///
/// Returns a pair with $\Im(\omega_3/\omega_1) > 0$ such that $2\omega_1, 2\omega_3$ generate the
/// period lattice with invariants $g_2, g_3$. The basis is not unique [^DLMF].
///
/// For real $g_2, g_3$, the basis follows DLMF 23.5 [^DLMF2]: $\omega_1 > 0$, and $\omega_3$ is
/// purely imaginary if $g_2^3 > 27g_3^2$ (rectangular lattice), otherwise its real part is
/// $\omega_1/2$ (rhombic lattice).
///
/// - Returns NaN in all components for nonfinite inputs or $g_2^3 = 27g_3^2$.
///
/// # See also
/// - [`weierstrass_invariants`]: inverse conversion
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/23.22>.
/// [^DLMF2]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/23.5>.
#[must_use]
pub fn weierstrass_half_periods(g2: Complex64, g3: Complex64) -> (Complex64, Complex64) {
    let (w1, w3) = match Cubic::new(g2.into(), g3.into()) {
        Some(cubic) if g2.im == 0.0 && g3.im == 0.0 => cubic.real_periods(),
        Some(cubic) => cubic.periods(),
        None => (C64::NAN, C64::NAN),
    };
    (w1.into(), w3.into())
}

/// Error bound of the double-double discriminant relative to |a|³ + 27|b|² (∞-norms). Each of the
/// five operations (a², a³, b², 27b², the sum) errs by at most 3u² (u = 2^-53) of terms that sum to
/// at most 4|a|³ + 54|b|² < 4(|a|³ + 27|b|²), in total 60u² < 2^6 u².
const DD_ERROR: f64 = pow2(-100);

/// Roots of 4t³ - a t - b for a = g2 2^-4k and b = g3 2^-6k, i.e. the roots of the invariants
/// scaled by 2^-2k.
struct Cubic {
    /// The root of largest magnitude, e1
    e1: C64,
    /// e2 - e3 for the other two roots, with |e2| <= |e3|
    gap: C64,
    b: C64,
    k: i32,
}

impl Cubic {
    /// Pick the most isolated root first so the other two can approach one another without spoiling
    /// the accuracy of the short period. Returns `None` for nonfinite or singular input.
    fn new(g2: C64, g3: C64) -> Option<Self> {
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
        let a = g2.ldexp(-4 * k);
        let b = g3.ldexp(-6 * k);
        let root = sqrt_discriminant(g2, g3, a, b, k)?;

        // Cardano for 4e^3 - a e - b = 0. Take the larger radicand and obtain the second cube root
        // from the product to keep the branches consistent.
        let mut r = C64::I * root / 27.0_f64.sqrt();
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
        let mut gap = root / (12.0 * e * e - a);
        if (gap * e.conj()).re < 0.0 {
            gap = -gap;
        }
        Some(Self { e1: e, gap, b, k })
    }

    /// e1 - e3
    fn span(&self) -> C64 {
        (3.0 * self.e1 + self.gap) * 0.5
    }

    /// The unscaled root e2 of least magnitude, from e1 e2 e3 = g3/4 without cancellation (DLMF
    /// 23.3).
    fn e2(&self) -> C64 {
        let e3 = self.e1 - self.span();
        (self.b / (4.0 * self.e1 * e3)).ldexp(2 * self.k)
    }

    /// Half-periods with Im(ω3/ω1) > 0 (DLMF 23.6.16 and 23.22). The ordering puts m and 1-m in the
    /// right half-plane for Carlson's K(m) = R_F(0, 1-m, 1).
    fn periods(&self) -> (C64, C64) {
        let d = self.span();
        let m = self.gap / d;
        let factor = pow2(-self.k) / d.sqrt();
        (rf(C64::ONE - m) * factor, C64::I * rf(m) * factor)
    }

    /// The DLMF 23.5 basis for real invariants.
    fn real_periods(&self) -> (C64, C64) {
        let real = |z: C64| z.im.abs() < z.re.abs();
        if real(self.e1) && real(self.gap) {
            // Three real roots: one generator lies on each axis.
            let (w1, w3) = self.periods();
            let (x, y) = if real(w1) { (w1, w3) } else { (w3, w1) };
            (c64(x.norm(), 0.0), c64(0.0, y.norm()))
        } else {
            // Label the real root e2 and e1 = α + iβ with β > 0, so 1 - m = (e1 - e2)/(e1 - e3) =
            // 1/2 + 3i e2/(4β). Then K(m)/√(e1 - e3) and its conjugate generate the lattice.
            let (e2, beta) = if real(self.e1) {
                (self.e1.re, 0.5 * self.gap.im.abs())
            } else {
                (-2.0 * self.e1.re, self.e1.im.abs())
            };
            let w = rf(c64(0.5, 0.75 * e2 / beta)) * pow2(-self.k) / c64(0.0, 2.0 * beta).sqrt();
            (c64(2.0 * w.re.abs(), 0.0), c64(w.re.abs(), w.im.abs()))
        }
    }
}

/// r^-k, scaling r by a power of two so that an overflow keeps the phase.
fn inverse_power(r: C64, k: i32) -> C64 {
    let e = frexp_f64(r.linf_norm()).1;
    r.ldexp(-e).powi(-k).ldexp(-k * e)
}

/// Carlson's K(m) = R_F(0, x, 1) for x = 1 - m
fn rf(x: C64) -> C64 {
    elliprf(Complex64::ZERO, x.into(), Complex64::ONE).into()
}

/// A square root of Δ = a³ - 27b², or `None` if Δ = 0 exactly.
fn sqrt_discriminant(g2: C64, g3: C64, a: C64, b: C64, k: i32) -> Option<C64> {
    let dd = |z: C64| ComplexDd(z.re.into(), z.im.into());
    let delta = C64::from(dd(a) * dd(a) * dd(a) + (dd(b) * dd(b)).scale(-27.0));
    let size = a.linf_norm().powi(3) + 27.0 * b.linf_norm().powi(2);
    // Keep Δ where its error is at most about u|Δ|.
    if 0.5 * f64::EPSILON * delta.linf_norm() > DD_ERROR * size {
        return Some(delta.sqrt());
    }
    // Otherwise find Δ 2^12k = g2^3 - 27 g3^2 exactly on a common fixed-point grid.
    let (x, y, p) = fixed::pair(g2.re, g2.im);
    let (u, v, q) = fixed::pair(g3.re, g3.im);
    let shift = (3 * p).max(2 * q);
    let g2 = Complex::new(x, y);
    let g3 = Complex::new(u, v);
    let (cube, square) = (&g2 * &g2 * &g2, &g3 * &g3);
    let part =
        |c: BigInt, s: BigInt| -> BigInt { (c << (shift - 3 * p)) - ((s * 27) << (shift - 2 * q)) };
    let (re, im) = (part(cube.re, square.re), part(cube.im, square.im));
    if re == BigInt::ZERO && im == BigInt::ZERO {
        return None;
    }
    // Keep the exponent through the square root, where Δ itself may underflow.
    let bits = i32::try_from(re.bits().max(im.bits())).ok()?;
    let half = (bits - shift - 12 * k).div_euclid(2);
    let scaled = |n: &BigInt| fixed::to_f64(n, shift + 12 * k + 2 * half);
    Some(c64(scaled(&re)?, scaled(&im)?).sqrt().ldexp(half))
}

#[derive(Clone, Copy)]
enum Function {
    P,
    Prime,
    Zeta,
    Sigma,
}

/// `None` if the translation into the fundamental cell is unresolved; `Some(NaN)` if undefined.
fn evaluate(f: Function, z: C64, g2: C64, g3: C64) -> Option<C64> {
    let cubic = match Cubic::new(g2, g3) {
        Some(cubic) if z.is_finite() => cubic,
        _ => return Some(C64::NAN),
    };
    let (w1, w3) = cubic.periods();
    let tau = w3 / w1;
    let u = z / (2.0 * w1);
    let n = (u.im / tau.im).round();
    let m = (u.re - n * tau.re).round();
    // The periods carry rounding errors near ε, so from 2^51 periods on the translation can move
    // the residual by half a period.
    if !(m.abs().max(n.abs()) < 0.5 / f64::EPSILON) {
        return None;
    }
    let shift = m * w1 + n * w3;
    let r = z - 2.0 * shift;
    if r == C64::ZERO {
        return Some(if matches!(f, Function::Sigma) {
            C64::ZERO
        } else {
            C64::INFINITY
        });
    }
    // Conjugation symmetry makes all four functions real for real input.
    let real = z.im == 0.0 && g2.im == 0.0 && g3.im == 0.0;
    let project = |w: C64| if real { c64(w.re, 0.0) } else { w };

    let s = FRAC_PI_2 / w1;
    let v = s * r;
    // Once v is subnormal, the Laurent series (DLMF 23.9) reduce to their leading terms.
    let local = v.linf_norm() < f64::MIN_POSITIVE;
    let y = v.im.abs();
    let theta = |j, x: C64| fourier::<0>(j, x.re, x.im, tau.re, PI * tau.im);
    let d = || fourier::<1>(1, 0.0, 0.0, tau.re, PI * tau.im);
    // DLMF 23.6.8, 23.6.9, 23.6.13. Restore the quasi-periods using the Legendre relation (DLMF
    // 23.2.14-16), η1 ω3 - η3 ω1 = iπ/2.
    let eta = |d: C64| -s * (PI / 6.0) * fourier::<3>(1, 0.0, 0.0, tau.re, PI * tau.im) / d;
    let quasi = |eta: C64| (eta * shift - C64::I * (FRAC_PI_2 * n)) / w1;
    // Where the theta form overflows, use the leading terms c/r^k of p and p' if the corrections
    // (DLMF 23.9), at most (|g2| r^4 + |g3| r^6)/14 relative, are below half an ulp.
    let pole = |k, c: f64, value: C64| {
        // |g| <= √2 ||g||∞ without overflow.
        let term = |g: C64, n| SQRT_2 * (g.linf_norm().powf(1.0 / f64::from(n)) * r.norm()).powi(n);
        if value.is_finite() || term(g2, 4) + term(g3, 6) >= f64::EPSILON {
            value
        } else {
            inverse_power(r, k) * c
        }
    };
    let value = match f {
        // DLMF 23.6.6. The root of least magnitude avoids cancellation near zeros of p. For j = 1,
        // 2 the sums omit q^(1/4) exp(|Im v|).
        Function::P => {
            let c = theta(2, C64::ZERO) * theta(4, C64::ZERO);
            pole(2, 1.0, cubic.e2() + (s * c * theta(3, v) * (-y).exp() / theta(1, v)).powi(2))
        },
        // Multiply the differences in DLMF 23.6.5-7, taking the sign from -2/z^3.
        Function::Prime => {
            let d = d();
            let value = -2.0
                * (s / theta(1, v)).powi(3)
                * d
                * d
                * theta(2, v)
                * theta(3, v)
                * theta(4, v)
                * (-2.0 * y).exp();
            pole(3, -2.0, value)
        },
        Function::Zeta => {
            let eta = eta(d());
            let near = if local {
                C64::ONE / r
            } else {
                let derivative = fourier::<1>(1, v.re, v.im, tau.re, PI * tau.im);
                eta * r / w1 + s * derivative / theta(1, v)
            };
            2.0 * quasi(eta) + near
        },
        Function::Sigma => {
            let d = d();
            let eta = eta(d);
            let near = if local { r } else { theta(1, v) / (s * d) };
            let exponent = eta * r * r / (2.0 * w1) + 2.0 * quasi(eta) * (r + shift);
            let value = project(near * C64::cis(exponent.im)).mul_exp(exponent.re + y);
            if m.is_even() && n.is_even() {
                value
            } else {
                -value
            }
        },
    };
    Some(project(value))
}

/// Weierstrass invariants $(g_2, g_3)$ of a lattice
///
/// # Definition
///
/// For the lattice $L$ generated by $2\omega_1, 2\omega_3$, returns [^DLMF]
/// $$
/// g_2 = 60 \sum_{0 \ne w \in L} w^{-4}, \qquad
/// g_3 = 140 \sum_{0 \ne w \in L} w^{-6}.
/// $$
///
/// - Returns NaN in all components for nonfinite inputs, $\omega_1 = 0$ or
///   $\Im(\omega_3/\omega_1) \le 0$.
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
/// For a lattice with period ratio $\tau$ and invariants $g_2, g_3$, returns [^DLMF]
/// $$
/// J(\tau) = \frac{g_2^3}{g_2^3 - 27g_3^2} = \frac{j(\tau)}{1728}.
/// $$
///
/// - Returns NaN in both components for nonfinite inputs or $\Im\tau \le 0$.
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
