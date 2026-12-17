use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use num_complex::Complex64;

use super::ellint_carlson::elliprc_duplication;
use super::{elliprf, elliprj, phase::Quadrant};
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, FRAC_PI_2_DD, dd};
use crate::xsf::cephes::{ELLPJ_TINY_M, ellpj};

/// Bulirsch's general complete elliptic integral $\mathrm{cel}(k_c, p, a, b)$
///
/// # Definition
///
/// $$
/// \mathrm{cel}(k_c,p,a,b) =
/// \int_0^{\pi/2}
/// \frac{a\cos^2\theta + b\sin^2\theta}
/// {(\cos^2\theta + p\sin^2\theta)\sqrt{\cos^2\theta + k_c^2\sin^2\theta}}
/// \\,\dd\theta
/// $$
///
/// taken as a Cauchy principal value for $p < 0$ [^DLMF].
///
/// - With $m = 1 - k_c^2$, $\mathrm{cel}(k_c,1,1,1) = K(m)$ and $\mathrm{cel}(k_c,1,1,k_c^2) =
///   E(m)$.
///
/// # See also
/// - [`ellipk`]: complete elliptic integral of the first kind $K(m)$
/// - [`ellipe`]: complete elliptic integral of the second kind $E(m)$
/// - [`ellippi`]: complete elliptic integral of the third kind $\Pi(n \vert m)$
/// - [`elliprj`]: symmetric elliptic integral of the third kind $R_J(x, y, z, p)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.2.E11>.
#[must_use]
pub fn ellipcel(kc: f64, p: f64, a: f64, b: f64) -> f64 {
    let kc = kc.abs();
    if !kc.is_finite() || !p.is_finite() || a.is_nan() || b.is_nan() {
        f64::NAN
    } else if a == 0.0 && b == 0.0 {
        0.0
    } else if p == 0.0 && b != 0.0 {
        f64::INFINITY.copysign(b)
    } else if kc == 0.0 {
        if b != 0.0 {
            f64::INFINITY.copysign(if p < 0.0 { -b } else { b })
        } else if p == 0.0 {
            f64::INFINITY.copysign(a)
        } else {
            a * elliprc_duplication(1.0, p)
        }
    } else if a.is_infinite() || b.is_infinite() {
        // cel(kc,p,1,0) > 0 and cel(kc,p,0,1) has the sign of p, so only the signs matter.
        a + p.signum() * b
    } else if p < 0.0 {
        // Bulirsch's principal value transformation, with the numerator simplified.
        let g = 1.0 - p;
        let root = kc.hypot((-p).sqrt()) / g.sqrt();
        cel_agm(kc, root, (a - b) / g, ((a * kc * kc - b) / g) / root)
    } else if p == 0.0 {
        cel_agm(kc, 1.0, a, a)
    } else {
        let root = p.sqrt();
        cel_agm(kc, root, a, b / root)
    }
}

// Bulirsch's AGM iteration (doi:10.1007/BF02165405).
fn cel_agm(mut kc: f64, mut p: f64, mut a: f64, mut b: f64) -> f64 {
    let mut m = 1.0;
    let mut e = kc;
    loop {
        let q = e / p;
        (a, b) = (a + b / p, 2.0 * (b + a * q));
        p += q;
        let next = m + kc;
        if (m - kc).abs() <= 1.5e-8 * m {
            break FRAC_PI_2 * ((a + b / next) / (next + p));
        }
        m = next;
        kc = 2.0 * e.sqrt();
        e = kc * m;
        if !e.is_finite() {
            break f64::NAN;
        }
    }
}

/// Complete elliptic integral of the first kind $K(m)$
///
/// Corresponds to [`scipy.special.ellipk`][ellipk] in SciPy
///
/// [ellipk]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ellipk.html
///
/// # Definition
///
/// $$
/// K(m) = \int_0^{\pi/2} {\dd \theta \over \sqrt{1 - m \sin^2 \theta}}
/// $$
///
/// where $m = k^2$ [^DLMF].
///
/// # See also
/// - [`ellipe`]: complete elliptic integral of the second kind $E(m)$
/// - [`ellipkinc`]: incomplete elliptic integral of the first kind $F(\phi \vert m)$
/// - [`ellipkm1`]: complete elliptic integral of the first kind around $m = 1$
/// - [`ellipj`]: Jacobi elliptic functions
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.2.E8> and
///   <https://dlmf.nist.gov/19.2.E4>.
#[doc(alias = "ellip_k")]
#[must_use]
#[inline]
pub fn ellipk(m: f64) -> f64 {
    crate::xsf::cephes::ellpk(1.0 - m)
}

/// Complete elliptic integral of the first kind around $m = 1$
///
/// Corresponds to [`scipy.special.ellipkm1`][scipy] in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ellipkm1.html
///
/// # Definition
///
/// $$
/// K(1 - p) = \int_0^{\pi/2} {\dd \theta \over \sqrt{1 - (1 - p) \sin^2 \theta}}
/// $$
///
/// where $K(m)$ with $m = k^2 = 1 - p$ is the complete elliptic integral of the first kind [^DLMF].
///
/// - Returns $+\infty$ at $p = 0$, and `NaN` for $p < 0$.
///
/// # See also
/// - [`ellipk`]: complete elliptic integral of the first kind $K(m)$
/// - [`ellipkinc`]: incomplete elliptic integral of the first kind $F(\phi \vert m)$
/// - [`ellipj`]: Jacobi elliptic functions
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.2.E8> and
///   <https://dlmf.nist.gov/19.2.E4>.
#[doc(alias = "ellip_k_m1")]
#[must_use]
#[inline]
pub fn ellipkm1(p: f64) -> f64 {
    crate::xsf::cephes::ellpk(p)
}

/// Incomplete elliptic integral of the first kind $F(\phi \vert m)$
///
/// Corresponds to [`scipy.special.ellipkinc`][scipy] in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ellipkinc.html
///
/// # Definition
///
/// $$
/// F(\phi \vert m) = \int_0^\phi {\dd \theta \over \sqrt{1 - m \sin^2 \theta}}
/// $$
///
/// where $m = k^2$ [^DLMF].
///
/// # See also
/// - [`ellipk`]: complete elliptic integral of the first kind $K(m)$
/// - [`ellipkm1`]: complete elliptic integral of the first kind around $m = 1$
/// - [`ellipj`]: Jacobi elliptic functions
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.2.E4>.
#[doc(alias = "ellip_k_inc")]
#[must_use]
#[inline]
pub fn ellipkinc(phi: f64, m: f64) -> f64 {
    crate::xsf::cephes::ellik(phi, m)
}

/// Complete elliptic integral of the second kind $E(m)$
///
/// Corresponds to [`scipy.special.ellipe`][scipy] in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ellipe.html
///
/// # Definition
///
/// $$
/// E(m) = \int_0^{\pi/2} \sqrt{1 - m \sin^2 \theta} \dd \theta
/// $$
///
/// where $m = k^2$ [^DLMF].
///
/// # See also
/// - [`ellipk`]: complete elliptic integral of the first kind $K(m)$
/// - [`ellipeinc`]: incomplete elliptic integral of the second kind $E(\phi \vert m)$
/// - [`ellipj`]: Jacobi elliptic functions
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.2.E8> and
///   <https://dlmf.nist.gov/19.2.E5>.
#[doc(alias = "ellip_e")]
#[must_use]
#[inline]
pub fn ellipe(m: f64) -> f64 {
    crate::xsf::cephes::ellpe(m)
}

/// Incomplete elliptic integral of the second kind $E(\phi \vert m)$
///
/// Corresponds to [`scipy.special.ellipeinc`][scipy] in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ellipeinc.html
///
/// # Definition
///
/// $$
/// E(\phi \vert m) = \int_0^\phi \sqrt{1 - m \sin^2 \theta} \dd \theta
/// $$
///
/// where $m = k^2$ [^DLMF].
///
/// # See also
/// - [`ellipe`]: complete elliptic integral of the second kind $E(m)$
/// - [`ellipk`]: complete elliptic integral of the first kind $K(m)$
/// - [`ellipj`]: Jacobi elliptic functions
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.2.E5>.
#[doc(alias = "ellip_e_inc")]
#[must_use]
#[inline]
pub fn ellipeinc(phi: f64, m: f64) -> f64 {
    crate::xsf::cephes::ellie(phi, m)
}

/// Complete elliptic integral of the third kind $\Pi(n \vert m)$
///
/// # Definition
///
/// $$
/// \Pi(n \vert m) = \int_0^{\pi/2}
/// \frac{\dd\theta}{(1 - n\sin^2\theta)\sqrt{1 - m\sin^2\theta}}
/// $$
///
/// where $m = k^2$ [^DLMF], taken as a Cauchy [principal value][pv] for $n > 1$.
///
/// - Returns `NaN` if $m > 1$ or $n$ is infinite.
/// - For $n = 1$ or $m = 1$, the integral diverges, to $-\infty$ if $n > 1$.
/// - Extreme inputs can give inaccurate or nonfinite results.
///
/// [pv]: https://dlmf.nist.gov/19.6.E5
///
/// # See also
/// - [`ellippiinc`]: incomplete elliptic integral of the third kind $\Pi(n, \phi \vert m)$
/// - [`ellipk`]: complete elliptic integral of the first kind $K(m)$
/// - [`ellipe`]: complete elliptic integral of the second kind $E(m)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.2.E8> and
///   <https://dlmf.nist.gov/19.2.E7>.
#[doc(alias = "ellip_pi")]
#[must_use]
pub fn ellippi(n: f64, m: f64) -> f64 {
    if !n.is_finite() || m.is_nan() || m > 1.0 {
        f64::NAN
    } else if n == 0.0 {
        ellipk(m)
    } else if m == f64::NEG_INFINITY || (m == 0.0 && n > 1.0) {
        0.0
    } else if m == 1.0 || n == 1.0 {
        if n > 1.0 {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        }
    } else if n > 1.0 {
        let q = if m > 0.5 { (n - m) / n } else { 1.0 - m / n };
        let root = q.sqrt();
        -m * cel_agm((1.0 - m).sqrt(), root, 0.0, root.recip()) / n
    } else {
        ellipcel((1.0 - m).sqrt(), 1.0 - n, 1.0, 1.0)
    }
}

/// Incomplete elliptic integral of the third kind $\Pi(n, \phi \vert m)$
///
/// # Definition
///
/// $$
/// \Pi(n, \phi \vert m) = \int_0^\phi
/// \frac{\dd\theta}{(1 - n\sin^2\theta)\sqrt{1 - m\sin^2\theta}}
/// $$
///
/// where $m = k^2$ [^DLMF], taken as a Cauchy [principal value][pv] across poles for $n > 1$.
///
/// - Returns `NaN` if $m > 1$ or $n$ is infinite.
/// - For $n = 1$ or $m = 1$, the integral diverges once $\lvert\phi\rvert > \pi/2$, with the sign
///   of $\phi$, or the opposite sign if $m = 1 < n$.
/// - Near a pole or for extreme inputs, results can be inaccurate or nonfinite.
///
/// [pv]: https://dlmf.nist.gov/19.7.E8
///
/// # See also
/// - [`ellippi`]: complete elliptic integral of the third kind $\Pi(n \vert m)$
/// - [`ellipkinc`]: incomplete elliptic integral of the first kind $F(\phi \vert m)$
/// - [`ellipeinc`]: incomplete elliptic integral of the second kind $E(\phi \vert m)$
/// - [`elliprj`]: symmetric elliptic integral of the third kind $R_J(x, y, z, p)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.2.E7>.
#[doc(alias = "ellip_pi_inc")]
#[must_use]
pub fn ellippiinc(n: f64, phi: f64, m: f64) -> f64 {
    let within_quarter = phi.abs() <= FRAC_PI_2;
    if !n.is_finite() || phi.is_nan() || m.is_nan() || m > 1.0 {
        f64::NAN
    } else if phi.is_infinite() || (!within_quarter && (n == 1.0 || m == 1.0)) {
        phi * ellippi(n, m)
    } else if phi == 0.0 || m == f64::NEG_INFINITY {
        phi * 0.0
    } else {
        let (s, c) = phi.sin_cos();
        let s = s * c.signum();
        let principal = ellippi_reduced(n, s, c.abs(), m);
        if within_quarter {
            principal
        } else {
            // The residual sine and angle differ by at most π/2 - 1.
            let quarters = 2.0 * (phi / PI - s / PI).round();
            quarters * ellippi(n, m) + principal
        }
    }
}

fn ellippi_reduced(n: f64, s: f64, c: f64, m: f64) -> f64 {
    let x = c * c;
    let ss = s * s;
    // Avoid cancellation near the quarter period.
    let complement = |a, b| {
        let ratio = a / b;
        if ratio >= 0.5 && ss > 0.5 {
            x + ((b - a) / b) * ss
        } else {
            1.0 - (ratio * s) * s
        }
    };
    let y = complement(m, 1.0);
    let p = complement(n, 1.0);
    s * if p < 0.0 {
        // DLMF 19.7.8.
        let rs = (m / n * s) * s;
        let q = complement(m, n);
        elliprc_duplication(x * (y / q), p) / q.sqrt() - (rs / 3.0) * elliprj(x, y, 1.0, q)
    } else if p == 0.0 {
        f64::INFINITY
    } else if p > 2.0 {
        // DLMF 19.7.9.
        let nc = 1.0 - n;
        let r = (1.0 - m) / nc;
        let rs = (r * s) * s;
        let q = x + rs;
        let rc = c * elliprc_duplication(y / q, p) / q.sqrt();
        elliprf(x, y, 1.0) / nc + (-n / nc) * (rc + (rs / 3.0) * elliprj(x, y, 1.0, q))
    } else {
        // DLMF 19.25.14.
        elliprf(x, y, 1.0) + ((n * s) * s / 3.0) * elliprj(x, y, 1.0, p)
    }
}

/// Jacobi elliptic functions
///
/// Corresponds to [`scipy.special.ellipj`][scipy] in SciPy for real `u` and $0 \le m \le 1$
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ellipj.html
///
/// # Definition
///
/// $$
/// u = \int_0^\phi \frac{\dd\theta}{\sqrt{1 - m \sin^2\theta}}, \qquad
/// \mathrm{sn}(u \mid m) = \sin\phi, \qquad
/// \mathrm{cn}(u \mid m) = \cos\phi, \qquad
/// \mathrm{dn}(u \mid m) = \sqrt{1 - m \sin^2\phi}
/// $$
///
/// where $m = k^2$ and $-K(m) \le u \le K(m)$ [^DLMF], continued analytically to other `u`.
///
/// - On the branch cut of $\phi$ along the imaginary axis, the sign of $\Re u = \pm 0$ selects $\Re
///   \phi = \pm\pi$.
/// - Returns `NaN` in all four at poles and for some large complex `u`.
///
/// # Arguments
/// - `u` - Real or complex argument
/// - `m` - Parameter, `m <= 1`
///
/// # Returns
/// - $\mathrm{sn}(u \mid m)$ - sine amplitude
/// - $\mathrm{cn}(u \mid m)$ - cosine amplitude
/// - $\mathrm{dn}(u \mid m)$ - delta amplitude
/// - phase $\phi$ s.t. $\mathrm{sn}(u \mid m) = \sin(\phi)$ and
///   $\mathrm{cn}(u \mid m) = \cos(\phi)$
///
/// # Types
/// - `T`: either [`f64`] or [`Complex<f64>`](num_complex::Complex)
///
/// # See also
/// - [`ellipk`]: complete elliptic integral of the first kind $K(m)$
/// - [`ellipe`]: complete elliptic integral of the second kind $E(m)$
/// - [`ellipkinc`]: incomplete elliptic integral of the first kind $F(\phi \vert m)$
/// - [`ellipeinc`]: incomplete elliptic integral of the second kind $E(\phi \vert m)$
/// - [`jacobi_theta`](crate::jacobi_theta): Jacobi theta function $\theta_j(z,q)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/22.16.E10>,
///   <https://dlmf.nist.gov/22.16.E12>, <https://dlmf.nist.gov/22.16.E13> and
///   <https://dlmf.nist.gov/22.6.E1>.
#[doc(alias = "ellip_j")]
#[must_use]
#[inline]
pub fn ellipj<T: EllipjArg>(u: T, m: f64) -> (T, T, T, T) {
    u.ellipj(m)
}

pub trait EllipjArg: crate::sealed::Sealed + Sized {
    fn ellipj(self, m: f64) -> (Self, Self, Self, Self);
}

impl EllipjArg for f64 {
    #[inline]
    fn ellipj(self, m: f64) -> (Self, Self, Self, Self) {
        const DIRECT_LIMIT: f64 = 8.0; // Crossover for phase loss in the unreduced AGM.
        const NEGATIVE_AGM_LIMIT: f64 = -10.0; // Avoid amplitude reversals for more negative m.
        let x = self.abs();
        let limit = if m <= NEGATIVE_AGM_LIMIT || 1.0 - m <= f64::EPSILON.sqrt() {
            FRAC_PI_4
        } else {
            DIRECT_LIMIT
        };
        let long = if m < 0.0 {
            ((1.0 - m) * x) * x > limit * limit
        } else {
            x > limit
        };
        // Unlike in xsf, reduce large real arguments by quarter periods.
        if long && x.is_finite() && m.is_finite() && m < 1.0 && m != 0.0 {
            ellipj_real_reduced(self, m)
        } else {
            ellpj(self, m)
        }
    }
}

fn ellipj_real_reduced(u: f64, m: f64) -> (f64, f64, f64, f64) {
    let (x, mc_scaled, scale) = if m < 0.0 {
        let mc = 1.0 - Dd::new(m);
        let scale = mc.sqrt();
        let x = scale * u.abs();
        let mc_scaled = MC_SCALE / mc;
        (x, mc_scaled, scale)
    } else {
        (Dd::new(u.abs()), MC_SCALE - Dd::new(m * MC_SCALE), Dd::ONE)
    };

    let direct_error = if m > 0.0 && m < ELLPJ_TINY_M {
        let shift = 0.25 * m * x.hi;
        if shift <= f64::EPSILON {
            return ellpj(u, m);
        }
        // The quadratic rotation error scales with the smaller component.
        let (s, c) = u.sin_cos();
        shift * (f64::EPSILON + m + shift * (s.abs().min(c.abs()) + shift))
    } else if m < 0.0 && 1.0 - m == 1.0 {
        // The tiny-m expansion loses the negative-m scaling of u.
        0.5 * -m * x.hi
    } else {
        f64::EPSILON * x.hi // Phase rounding in the unreduced AGM.
    };
    let reduced = ellipj_reduced(x, mc_scaled, m == 0.5, Some(direct_error));
    let Ok((s, c, d, q)) = reduced else {
        let (s, c, d, am) = ellpj(u, m);
        let am = if let Err(ReductionError::QuarterCountOverflow(period)) = reduced {
            let rate = FRAC_PI_2_DD / period;
            // The bounded periodic correction is sub-ulp.
            let am = if x.is_finite() {
                (rate * x).hi
            } else {
                // Fold the scale into the rate and halve u to defer overflow; a NaN in the
                // halved product signals overflow.
                let half = (rate * scale * (0.5 * u.abs())).hi;
                if half.is_nan() {
                    f64::INFINITY
                } else {
                    2.0 * half
                }
            };
            am.copysign(u)
        } else {
            am
        };
        return (s, c, d, am);
    };
    let (s, c, d) = if m < 0.0 {
        (s / (scale.hi * d), c / d, 1.0 / d)
    } else {
        (s, c, d)
    };
    let quadrant = q.integer_mod(4);
    let side = if quadrant < 2 { 1.0 } else { -1.0 };
    let angle = (side * s).atan2(side * c);
    let am = (FRAC_PI_2_DD * (q - f64::from(quadrant & 1)) + angle).hi;
    (s * u.signum(), c, d, am.copysign(u))
}

impl EllipjArg for Complex64 {
    #[inline]
    fn ellipj(self, m: f64) -> (Self, Self, Self, Self) {
        ellipj_c64(self.into(), m).map(Self::from).into()
    }
}

// Keep the AGM square-root residual normal even for tiny complements.
const KC_SCALE: f64 = 2.0 / f64::EPSILON;
const MC_SCALE: f64 = KC_SCALE * KC_SCALE;
const DD_EPS: f64 = f64::EPSILON * f64::EPSILON;
// Split the 1e-9 relative error budget between the two axes.
const AXIS_REL_TOL: f64 = 1e-9 / 2.0;
// Minimum reliable component magnitude relative to the tiny-m phase correction.
const PHASE_CANCELLATION_LIMIT: f64 = 2e-6;

fn ellipj_c64(u: C64, m: f64) -> [C64; 4] {
    if u == C64::ZERO && m != 0.0 && m.is_finite() && m <= 1.0 {
        let xy = u.re * u.im;
        return [u, c64(1.0, -xy), c64(1.0, -m * xy), u];
    }
    if u.is_real() && (m == 1.0 || (m == 0.0 && !u.re.is_finite())) {
        let (s, c, d, a) = ellpj(u.re, m);
        let y = u.im;
        return if m == 0.0 {
            [s.into(), c.into(), d.into(), c64(a, y)]
        } else {
            [c64(s, c * d * y), c64(c, -s * d * y), c64(d, -s * c * y), c64(a, y)]
        };
    }
    if m == 0.0 {
        return [u.sin(), u.cos(), C64::ONE, u];
    }
    if !u.is_finite() || !m.is_finite() || m > 1.0 {
        return [C64::NAN; 4];
    }

    let (x, y) = (u.re, u.im);
    // Half an ulp of x exceeds pi, so the lifted amplitude rounds to x.
    let trig_real = m > 0.0 && x.abs() > 4.0 * KC_SCALE && m * x.abs() <= f64::EPSILON;
    let reduced = |x, mc| {
        ellipj_reduced(x, mc, m == 0.5, None).unwrap_or((f64::NAN, f64::NAN, f64::NAN, Dd::ZERO))
    };
    let (real, imaginary, denominator) = if m < 0.0 {
        // DLMF 22.17: imaginary and reciprocal modulus transformations.
        let mc = 1.0 - Dd::new(m);
        let scale = mc.sqrt();
        let scaled = |x| if x == 0.0 { Dd::new(x) } else { scale * x };
        let (s, c, d, q) = reduced(scaled(x), MC_SCALE / mc);
        let (sy, dy, cy, _) = reduced(scaled(y), (-m / mc).mul_pwr2(MC_SCALE));
        let c = c / d;
        ((s / (scale.hi * d), c, 1.0 / d, q), (sy / scale.hi, cy, dy), (dy, c))
    } else {
        let m_scaled = Dd::new(m * MC_SCALE);
        let real @ (s, ..) = if trig_real {
            let (s, c) = x.sin_cos();
            let delta = (m * (x - s * c)) * 0.25;
            let (s, c) = (s - delta * c, c + delta * s);
            if s.abs().min(c.abs()) < PHASE_CANCELLATION_LIMIT * delta.abs() {
                return [C64::NAN; 4];
            }
            (s, c, 1.0, Dd::ZERO)
        } else {
            reduced(x.into(), MC_SCALE - m_scaled)
        };
        let (sy, cy, dy, _) = reduced(y.into(), m_scaled);
        (real, (sy, cy, dy), (cy, s))
    };

    // DLMF 22.8.1-3 and Table 22.6.1, clearing the imaginary-axis denominators.
    let (s, c, d, q) = real;
    let (sy, cy, dy) = imaginary;
    let (p, v) = denominator;
    let k = m.abs().sqrt();
    let ksy = k * sy;
    let h = p.hypot(ksy * v);
    if h == 0.0 || !h.is_finite() {
        return [C64::NAN; 4];
    }
    let cy = cy / h;
    let dy = dy / h;
    let t = (d / h) * sy;
    let ccy = c * cy;
    let sn = c64((s / h) * dy, ccy * t);
    let cn = c64(ccy / h, (-s * t) * dy);
    let dn = c64((d * dy) * cy, -(ksy / h) * ((k.copysign(m) / h * s) * c));

    let am = if trig_real {
        x
    } else {
        let angle = sn.re.atan2(cn.re);
        if x == 0.0 {
            angle.abs().copysign(x)
        } else {
            // Use the rotated component signs to lift the phase before rounding.
            let quadrant = q.integer_mod(4);
            let sn_re_negative = sn.re.is_sign_negative();
            let wrap = match quadrant {
                0 => false,
                1 => sn_re_negative && c.is_sign_negative(),
                2 => sn_re_negative,
                _ => sn_re_negative || c.is_sign_positive(),
            };
            let quarters = q + f64::from(4 * i32::from(wrap) - quadrant);
            if quarters == Dd::ZERO {
                angle
            } else {
                (FRAC_PI_2_DD * quarters + angle).hi
            }
        }
    };
    [sn, cn, dn, c64(am, t.asinh())]
}

enum ReductionError {
    PhaseLoss,
    QuarterCountOverflow(Dd),
}

fn quarter_residual(
    u: Dd,
    mc_scaled: Dd,
    lemniscatic: bool,
    direct_phase_error: Option<f64>,
) -> Result<(f64, Dd, Option<f64>), ReductionError> {
    if u.hi.abs() <= FRAC_PI_4 {
        return Ok((u.hi, Dd::ZERO, None));
    }

    let (k_hi, k_tail, k_error) = if lemniscatic {
        // Three words of K(1/2) = Gamma(1/4)^2 / (4 sqrt(pi)).
        let k_tail = dd(4.220_810_632_962_078_7e-17, 2.957_483_860_555_797_3e-33);
        (1.854_074_677_301_371_9, k_tail, f64::EPSILON * k_tail.lo)
    } else {
        let sqrt = |a: Dd| {
            let s = a.hi.sqrt();
            Dd::new(s) + ((-s).mul_add(s, a.hi) + a.lo) / (2.0 * s)
        };
        let (mut a, mut b) = (Dd::ONE, sqrt(mc_scaled).mul_pwr2(1.0 / KC_SCALE));
        // The budget counts four initial/final operations and two per AGM step.
        let mut error_ops = 4.0;
        while a.hi - b.hi > f64::EPSILON * a.hi {
            (a, b) = ((a + b).mul_pwr2(0.5), sqrt(a * b));
            error_ops += 2.0;
        }
        let period = FRAC_PI_2_DD / (a + b).mul_pwr2(0.5);
        (period.hi, Dd::new(period.lo), error_ops * DD_EPS * period.hi)
    };
    // Below 2^106, two 53-bit words retain the integer quarter count.
    let limit = MC_SCALE * k_hi;
    // The three-word period supports real phase reduction at the limit.
    let refine_limit = lemniscatic && direct_phase_error.is_some();
    // Double-double scaling can produce NaN on overflow.
    if !u.is_finite()
        || (u.hi.abs() >= limit && (!refine_limit || u.abs() - limit >= k_tail.mul_pwr2(MC_SCALE)))
    {
        return Err(ReductionError::QuarterCountOverflow(dd(k_hi, k_tail.hi)));
    }

    let mut r = u;
    let (mut q, mut rounding) = (Dd::ZERO, 0.0);
    // Each pass removes one binary64 word of the quarter count.
    for _ in 0..2 {
        if r.abs() - 0.5 * k_hi <= k_tail.mul_pwr2(0.5) {
            break;
        }
        let n = (r.hi / k_hi).round();
        let leading = r - Dd::new(n) * k_hi;
        r = leading - k_tail * n;
        q = q + n;
        rounding += DD_EPS * (leading.hi.abs() + (k_tail.hi * n).abs());
    }
    let error = (q.hi.abs() + 0.5) * k_error + rounding;
    if error > direct_phase_error.unwrap_or(AXIS_REL_TOL * r.hi.abs()) {
        return Err(ReductionError::PhaseLoss);
    }
    // For K/3 < |r| <= K/2, 2|r|-K is closer to zero.
    if direct_phase_error.is_some() && 3.0 * r.hi.abs() > k_hi && r.hi.abs() <= 0.5 * k_hi {
        Ok(((r.abs().mul_pwr2(2.0) - k_hi - k_tail).hi, q, Some(r.hi)))
    } else {
        Ok((r.hi, q, None))
    }
}

fn ellipj_reduced(
    u: Dd,
    mc_scaled: Dd,
    lemniscatic: bool,
    direct_phase_error: Option<f64>,
) -> Result<(f64, f64, f64, Dd), ReductionError> {
    let mc = mc_scaled.mul_pwr2(1.0 / MC_SCALE);
    let m = (MC_SCALE - mc_scaled).mul_pwr2(1.0 / MC_SCALE).hi;
    if mc.hi == 0.0 || m == 0.0 {
        let (s, c, d, _) = ellpj(u.hi, m);
        return Ok((s, c, d, Dd::ZERO));
    }
    let (r, q, original_residual) =
        quarter_residual(u, mc_scaled, lemniscatic, direct_phase_error)?;

    let near_one = mc.hi <= f64::EPSILON.sqrt();
    // Halve large residuals to keep cn well conditioned.
    let double = (near_one || direct_phase_error.is_some()) && r.abs() > FRAC_PI_4;
    let r = if double { 0.5 * r } else { r };
    let (s, c, _, _) = ellpj(r, m);
    let s = if r.abs() < f64::MIN_POSITIVE { r } else { s };
    // Restore the lost complement to first order near m = 1.
    let delta = if near_one { (mc - (1.0 - m)).hi } else { 0.0 };
    let (s, c) = if delta != 0.0 {
        let b = r.cosh();
        let da = 0.25 * delta * (r.sinh().mul_add(b, -r) / b);
        (s + da / b, c - da * r.tanh())
    } else {
        (s, c)
    };
    let (k, kc) = (m.sqrt(), mc.hi.sqrt());
    let dn = |c| kc.hypot(k * c);
    let (s, c) = if double {
        let a = c * c;
        let b = s * s;
        let t = (kc * b).powi(2);
        let den = a * (1.0 + b) + t;
        (2.0 * s * c * dn(c) / den, (a * a - t) / den)
    } else {
        (s, c)
    };
    let (s, c) = if let Some(original) = original_residual {
        // Recover sn and cn at the original residual by the half-argument identities.
        let d = dn(c);
        let den = d + kc;
        (((d + kc * s) / den).sqrt().copysign(original), (kc * (1.0 - s) / den).sqrt())
    } else {
        (s, c)
    };
    let d = dn(c);
    let quadrant = q.integer_mod(4);
    let (s, c, d) = if quadrant % 2 == 0 {
        (s, c, d)
    } else {
        (kc * s / d, c / d, kc / d)
    };
    let (c, s) = Quadrant::from_index(quadrant as u64).rotate(s, c);
    Ok((s, c, d, q))
}
