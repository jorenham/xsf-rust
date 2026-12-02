use core::f64::consts::{FRAC_PI_2, PI};

use super::{elliprc, elliprf, elliprj};
use crate::utils::pow2;
use crate::xsf::cephes::dd_real::frexp_f64;

const CEL_KC_LARGE: f64 = pow2(510);

/// Bulirsch's general complete elliptic integral
///
/// This function is defined as [^DLMF]:
///
/// $$
/// \mathrm{cel}(k_c,p,a,b) =
/// \int_0^{\pi/2}
/// \frac{a\cos^2\theta + b\sin^2\theta}
/// {(\cos^2\theta + p\sin^2\theta)\sqrt{\cos^2\theta + k_c^2\sin^2\theta}}
/// \,\dd\theta .
/// $$
///
/// The function is even in $k_c$. For $p < 0$, an interior pole is taken as a Cauchy principal value.
/// With $m = 1 - k_c^2$, $\mathrm{cel}(k_c,1,1,1) = K(m)$ and
/// $\mathrm{cel}(k_c,1,1,k_c^2) = E(m)$, where $K$ is [`ellipk`] and $E$ is [`ellipe`].
///
/// At $p = 0$, the integral is infinite with the sign of $b$ if $b \ne 0$.
/// For $p = b = 0$, it reduces to $a K(m)$, with zero returned when $a = 0$.
/// At $k_c = 0$ and $p \ne 0$, the integral is infinite with the sign of $b/p$ if $b \ne 0$,
/// and equals $a R_C(1,p)$ otherwise.
/// Infinite coefficients give signed infinity when the sign is determined, and NaN otherwise.
/// Nonfinite $k_c$ or $p$, or any NaN input, returns NaN.
///
/// Extreme finite inputs can overflow or underflow during evaluation and may return NaN.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.2.E11>.
///
/// # Examples
///
/// ```
/// use xsf::{ellipcel, ellipe};
///
/// let kc = 0.5;
/// assert!((ellipcel(kc, 1.0, 1.0, kc * kc) - ellipe(1.0 - kc * kc)).abs() < 1e-14);
/// ```
///
/// # See also
/// - [`ellipk`]: Complete elliptic integral of the first kind
/// - [`ellipe`]: Complete elliptic integral of the second kind
/// - [`elliprj`](super::elliprj): Symmetric elliptic integral of the third kind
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
            a * elliprc(1.0, p)
        }
    } else if a.is_infinite() || b.is_infinite() {
        // cel(kc,p,1,0) > 0 and cel(kc,p,0,1) has the sign of p, so only the signs matter.
        a + p.signum() * b
    } else if p < 0.0 {
        // Bulirsch's principal value transformation, with the numerator simplified.
        let g = 1.0 - p;
        let g_root = g.sqrt();
        let h = kc.hypot((-p).sqrt());
        let root = h / g_root;
        let num = a * kc * kc - b;
        let bp = if num.is_finite() || kc <= CEL_KC_LARGE {
            (num / g) / root
        } else {
            // Divide out the large factor in root before multiplying by kc.
            (a * (kc / h)) * (kc / g_root) - (b / g) / root
        };
        cel_agm(kc, root, (a - b) / g, bp, 1.0)
    } else if p == 0.0 {
        cel_agm(kc, 1.0, a, a, 1.0)
    } else {
        let root = p.sqrt();
        cel_agm(kc, root, a, b / root, 1.0)
    }
}

// Bulirsch's AGM iteration (doi:10.1007/BF02165405).
fn cel_agm(kc: f64, p: f64, a: f64, b: f64, factor: f64) -> f64 {
    let eval = |scale: f64| {
        let (mut kc, mut p, mut a, mut b) = (kc * scale, p * scale, a, b * scale);
        let mut m = scale;
        let mut e = kc * m;
        loop {
            let q = e / p;
            (a, b) = (a + b / p, 2.0 * (b + a * q));
            p += q;
            let next = m + kc;
            if (m - kc).abs() <= 1.5e-8 * m {
                let numerator = a + b / next;
                let denominator = next + p;
                let factor = factor * scale;
                break if factor.abs() > 1.0 {
                    // Apply a large numerator factor before the quotient can underflow.
                    FRAC_PI_2 * (numerator * (factor / denominator))
                } else {
                    (FRAC_PI_2 * (numerator / denominator)) * factor
                };
            }
            m = next;
            kc = 2.0 * e.sqrt();
            e = kc * m;
            if !e.is_finite() {
                break f64::NAN;
            }
        }
    };
    let result = eval(1.0);
    if result.is_nan() && kc > CEL_KC_LARGE {
        // Bring kc below 2^500 to leave headroom for products of AGM arguments.
        let (_, exponent) = frexp_f64(kc);
        eval(pow2(500 - exponent))
    } else {
        result
    }
}

/// Complete elliptic integral of the first kind $K(m)$
///
/// This function is defined as [^DLMF]:
///
/// $$
/// K(m) = \int_0^{\pi/2} {\dd \theta \over \sqrt{1 - m \sin^2 \theta}} .
/// $$
///
/// Corresponds to [`scipy.special.ellipk`][ellipk] in SciPy
///
/// [ellipk]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ellipk.html
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.2.E8>, with $m = k^2$.
///
/// # See also
/// - [`ellipe`]: Complete elliptic integral of the second kind
/// - [`ellipkinc`]: Incomplete elliptic integral of the first kind
/// - [`ellipkm1`]: Complete elliptic integral of the first kind around $m = 1$
/// - [`ellipj`]: Jacobi elliptic functions
#[doc(alias = "ellip_k")]
#[must_use]
#[inline]
pub fn ellipk(m: f64) -> f64 {
    crate::xsf::cephes::ellpk(1.0 - m)
}

/// Complete elliptic integral of the first kind around $m = 1$
///
/// This computes $K(1 - p)$, where $K$ is [`ellipk`].
///
/// Corresponds to [`scipy.special.ellipkm1`][scipy] in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ellipkm1.html
///
/// # See also
/// - [`ellipk`]: Complete elliptic integral of the first kind
/// - [`ellipkinc`]: Incomplete elliptic integral of the first kind
/// - [`ellipj`]: Jacobi elliptic functions
#[doc(alias = "ellip_k_m1")]
#[must_use]
#[inline]
pub fn ellipkm1(p: f64) -> f64 {
    crate::xsf::cephes::ellpk(p)
}

/// Incomplete elliptic integral of the first kind $F(\phi \vert m)$
///
/// This function is defined as [^DLMF]:
///
/// $$
/// F(\phi \vert m) = \int_0^\phi {\dd \theta \over \sqrt{1 - m \sin^2 \theta}} .
/// $$
///
/// Corresponds to [`scipy.special.ellipkinc`][scipy] in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ellipkinc.html
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.2.E4>, with $m = k^2$.
///
/// # See also
/// - [`ellipk`]: Complete elliptic integral of the first kind
/// - [`ellipkm1`]: Complete elliptic integral of the first kind around $m = 1$
/// - [`ellipj`]: Jacobi elliptic functions
#[doc(alias = "ellip_k_inc")]
#[must_use]
#[inline]
pub fn ellipkinc(phi: f64, m: f64) -> f64 {
    crate::xsf::cephes::ellik(phi, m)
}

/// Complete elliptic integral of the second kind $E(m)$
///
/// This function is defined as [^DLMF]:
///
/// $$
/// E(m) = \int_0^{\pi/2} \sqrt{1 - m \sin^2 \theta} \dd \theta .
/// $$
///
/// Corresponds to [`scipy.special.ellipe`][scipy] in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ellipe.html
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.2.E8>, with $m = k^2$.
///
/// # See also
/// - [`ellipk`]: Complete elliptic integral of the first kind
/// - [`ellipeinc`]: Incomplete elliptic integral of the second kind
/// - [`ellipj`]: Jacobi elliptic functions
#[doc(alias = "ellip_e")]
#[must_use]
#[inline]
pub fn ellipe(m: f64) -> f64 {
    crate::xsf::cephes::ellpe(m)
}

/// Incomplete elliptic integral of the second kind $E(\phi \vert m)$
///
/// This function is defined as [^DLMF]:
///
/// $$
/// E(\phi \vert m) = \int_0^\phi \sqrt{1 - m \sin^2 \theta} \dd \theta .
/// $$
///
/// Corresponds to [`scipy.special.ellipeinc`][scipy] in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ellipeinc.html
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.2.E5>, with $m = k^2$.
///
/// # See also
/// - [`ellipe`]: Complete elliptic integral of the second kind
/// - [`ellipk`]: Complete elliptic integral of the first kind
/// - [`ellipj`]: Jacobi elliptic functions
#[doc(alias = "ellip_e_inc")]
#[must_use]
#[inline]
pub fn ellipeinc(phi: f64, m: f64) -> f64 {
    crate::xsf::cephes::ellie(phi, m)
}

/// Complete elliptic integral of the third kind $\Pi(n \vert m)$
///
/// This function is defined as [^DLMF]:
///
/// $$
/// \Pi(n \vert m) = \int_0^{\pi/2}
/// \frac{\dd\theta}{(1 - n\sin^2\theta)\sqrt{1 - m\sin^2\theta}} .
/// $$
///
/// The parameter is $m = k^2$.
/// For $n > 1$, the integral is a [Cauchy principal value][pv].
/// $\Pi(0 \vert m) = K(m)$, where $K$ is [`ellipk`].
///
/// Returns NaN for nonfinite $n$, NaN inputs, or $m > 1$.
/// Returns $+\infty$ for $n = 1$ when $m$ is finite and $m \le 1$.
/// At $m = 1$, the result is $-\infty$ for $n > 1$ and $+\infty$ otherwise.
/// At $m = -\infty$, the result is zero.
///
/// [pv]: https://dlmf.nist.gov/19.6.E5
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.2.E7>.
///
/// # Examples
///
/// ```
/// use xsf::{ellipk, ellippi};
///
/// assert_eq!(ellippi(0.0, 0.5), ellipk(0.5));
/// assert!(ellippi(2.0, 0.5) < 0.0);
/// ```
///
/// # See also
/// - [`ellippiinc`]: Incomplete elliptic integral of the third kind
/// - [`ellipk`]: Complete elliptic integral of the first kind
/// - [`ellipe`]: Complete elliptic integral of the second kind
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
        ellippi_pv_numerator(n, m) / n
    } else {
        ellipcel((1.0 - m).sqrt(), 1.0 - n, 1.0, 1.0)
    }
}

// DLMF 19.6.5. Factor out the exact numerator -m and leave 1/n for the caller.
fn ellippi_pv_numerator(n: f64, m: f64) -> f64 {
    let q = if m > 0.5 { (n - m) / n } else { 1.0 - m / n };
    let root = q.sqrt();
    cel_agm((1.0 - m).sqrt(), root, 0.0, root.recip(), -m)
}

/// Incomplete elliptic integral of the third kind $\Pi(n, \phi \vert m)$
///
/// This function is defined as [^DLMF]:
///
/// $$
/// \Pi(n, \phi \vert m) = \int_0^\phi
/// \frac{\dd\theta}{(1 - n\sin^2\theta)\sqrt{1 - m\sin^2\theta}} .
/// $$
///
/// The parameter is $m = k^2$.
/// For $n > 1$, interior poles are taken as [Cauchy principal values][pv].
/// A shift of $\phi$ by $\pi$ adds $2\Pi(n \vert m)$ where both integrals are finite.
/// $\Pi(0, \phi \vert m) = F(\phi \vert m)$, where $F$ is [`ellipkinc`].
///
/// Returns NaN for nonfinite $n$, NaN inputs, or $m > 1$. At $m = -\infty$, the result
/// is zero for finite $\phi$.
/// For $n = 1$ or $m = 1$, the integral diverges once the interval reaches $\pm\pi/2$.
/// For positive $\phi$ the divergence is to $+\infty$, except for $m = 1$ with $n > 1$,
/// when it is to $-\infty$. The floating-point value `FRAC_PI_2` lies just below $\pi/2$.
///
/// [pv]: https://dlmf.nist.gov/19.7.E8
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.2.E7>.
///
/// # Examples
///
/// ```
/// use xsf::ellippiinc;
///
/// assert!((ellippiinc(0.5, 1.2, 0.2) - 1.579_054_926_250_550_8).abs() < 1e-14);
/// assert!((ellippiinc(5.0, 1.2, 0.2) - 0.074_247_959_689_255_5).abs() < 1e-14);
/// ```
///
/// # See also
/// - [`ellippi`]: Complete elliptic integral of the third kind
/// - [`ellipkinc`]: Incomplete elliptic integral of the first kind
/// - [`ellipeinc`]: Incomplete elliptic integral of the second kind
/// - [`elliprj`]: Symmetric elliptic integral of the third kind
#[doc(alias = "ellip_pi_inc")]
#[must_use]
pub fn ellippiinc(n: f64, phi: f64, m: f64) -> f64 {
    let within_quarter = phi.abs() <= FRAC_PI_2;
    if !n.is_finite() || phi.is_nan() || m.is_nan() || m > 1.0 {
        f64::NAN
    } else if n == 0.0 {
        ellipkinc(phi, m)
    } else if phi.is_infinite() || (!within_quarter && (n == 1.0 || m == 1.0)) {
        phi * ellippi(n, m)
    } else if phi == 0.0 || m == f64::NEG_INFINITY {
        phi * 0.0
    } else {
        let (s, c) = phi.sin_cos();
        let s = s * c.signum();
        let principal = ellippi_reduced(n, s, c.abs(), m);
        if within_quarter || (n > 1.0 && m == 0.0) {
            principal
        } else {
            // The sine of the residual differs from the angle by at most pi/2 - 1.
            let quarters = 2.0 * (phi / PI - s / PI).round();
            let periodic = if n > 1.0 {
                // Include the period count before 1/n can underflow the result.
                (quarters / n) * ellippi_pv_numerator(n, m)
            } else {
                quarters * ellippi(n, m)
            };
            periodic + principal
        }
    }
}

fn ellippi_reduced(n: f64, s: f64, c: f64, m: f64) -> f64 {
    let x = c * c;
    let ss = s * s;
    // Rewrite 1 - (a/b)*sin^2(phi) near the quarter period.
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
        // DLMF 19.7.8, combining the two RF terms before evaluation.
        let rs = ((m / n) * s) * s;
        let q = complement(m, n);
        elliprc(x * (y / q), p) / q.sqrt() - weighted_rj(x, y, q, rs / 3.0)
    } else if p == 0.0 {
        f64::INFINITY
    } else if p > 2.0 {
        // DLMF 19.7.9, with like terms combined to keep all terms positive.
        let nc = 1.0 - n;
        let r = (1.0 - m) / nc;
        let rs = (r * s) * s;
        let q = x + rs;
        let rc = c * elliprc(y / q, p) / q.sqrt();
        elliprf(x, y, 1.0) / nc + (-n / nc) * (rc + weighted_rj(x, y, q, rs / 3.0))
    } else {
        // DLMF 19.25.14.
        elliprf(x, y, 1.0) + weighted_rj(x, y, p, ((n * s) * s) / 3.0)
    }
}

// Keep RJ from underflowing before multiplication by a large coefficient.
fn weighted_rj(x: f64, y: f64, p: f64, a: f64) -> f64 {
    if a == 0.0 {
        0.0
    } else if a.abs() > const { pow2(500) } {
        let scale = y.max(p).sqrt().recip();
        ((a * scale) * scale.sqrt()) * elliprj(x * scale, y * scale, scale, p * scale)
    } else {
        a * elliprj(x, y, 1.0, p)
    }
}

/// Jacobi elliptic functions
///
/// Corresponds to [`scipy.special.ellipj`][scipy] in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ellipj.html
///
/// # Arguments
/// - `u` - Real argument
/// - `m` - Parameter, `m <= 1`
///
/// # Returns
/// - $\mathrm{sn}(u \mid m)$ - sine amplitude
/// - $\mathrm{cn}(u \mid m)$ - cosine amplitude
/// - $\mathrm{dn}(u \mid m)$ - delta amplitude
/// - phase $\phi$ s.t. $\mathrm{sn}(u \mid m) = \sin(\phi)$ and
///   $\mathrm{cn}(u \mid m) = \cos(\phi)$
///
/// # See also
/// - [`ellipk`] - Complete elliptic integral of the first kind
/// - [`ellipe`] - Complete elliptic integral of the second kind
/// - [`ellipkinc`] - Incomplete elliptic integral of the first kind
/// - [`ellipeinc`] - Incomplete elliptic integral of the second kind
#[doc(alias = "ellip_j")]
#[must_use]
#[inline]
pub fn ellipj(u: f64, m: f64) -> (f64, f64, f64, f64) {
    crate::xsf::cephes::ellpj(u, m)
}
