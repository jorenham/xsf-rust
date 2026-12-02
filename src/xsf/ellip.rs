use core::f64::consts::FRAC_PI_2;

use super::elliprc;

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
/// Extreme finite inputs can overflow or underflow, and very large $|k_c|$ returns NaN.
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
    } else if a.is_infinite() || b.is_infinite() {
        // The integral is linear in a and b.
        let term = |c: f64, ca, cb| {
            if c == 0.0 {
                0.0
            } else {
                c * ellipcel(kc, p, ca, cb)
            }
        };
        term(a, 1.0, 0.0) + term(b, 0.0, 1.0)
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
