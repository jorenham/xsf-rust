//! The spheroidal wave functions are translated into pure Rust from `xsf/sphd_wave.h`
//! (scipy/xsf@b1eb270).
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.

use crate::utils::neg_one_pow;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::phase::Quadrant;
use crate::xsf::specfun::{self, Status};

/// Characteristic value of the prolate spheroidal wave functions
///
/// Corresponds to [`scipy.special.pro_cv`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.pro_cv.html
///
/// # Definition
///
/// $$
/// \lambda^m_n(c^2) + c^2,
/// $$
///
/// where $\lambda^m_n(\gamma^2)$, $n \ge m$, is the eigenvalue $\lambda$ of the spheroidal
/// differential equation
///
/// $$
/// \frac{\dd}{\dd x}\left((1 - x^2) \frac{\dd w}{\dd x}\right) +
/// \left(\lambda + \gamma^2 (1 - x^2) - \frac{m^2}{1 - x^2}\right) w = 0
/// $$
///
/// for which it has a solution bounded on $(-1, 1)$, with $\gamma^2 = c^2$ [^DLMF].
///
/// - Returns `NaN` if $n < m$ or $n - m > 198$.
///
/// # See also
/// - [`oblate_segv`]: characteristic value of the oblate spheroidal wave functions
/// - [`prolate_segv_seq`]: characteristic values for a sequence of degrees
/// - [`prolate_aswfa`]: prolate spheroidal angular function of the 1st kind for precomputed
///   characteristic value
/// - [`prolate_radial1`]: prolate spheroidal radial function of the 1st kind for precomputed
///   characteristic value
/// - [`prolate_radial2`]: prolate spheroidal radial function of the 2nd kind for precomputed
///   characteristic value
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.2.E1> and
///   <https://dlmf.nist.gov/30.3.i>.
#[doc(alias = "pro_cv")]
#[must_use]
#[inline]
pub fn prolate_segv(m: u64, n: u64, c: f64) -> f64 {
    let (m, n) = (m as f64, n as f64);
    if (n < m) || ((n - m) > 198.0) {
        return f64::NAN;
    }
    segv(m, n, c, 1)
}

/// Characteristic values of the prolate spheroidal wave functions for the degrees `m..=n`
///
/// Corresponds to [`scipy.special.pro_cv_seq`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.pro_cv_seq.html
///
/// # Definition
///
/// $$
/// \lambda^m_k(c^2) + c^2 \qquad (k = m, \dots, n),
/// $$
///
/// the values of [`prolate_segv`] at the degrees $k$ [^DLMF].
///
/// # Arguments
/// - `m`, `n`: Mode parameters ($n \ge m$)
/// - `c`: Spheroidal parameter
///
/// # Returns
/// - Vector of length `n - m + 1` with the characteristic values for modes $m, \dots, n$; its last
///   element equals [`prolate_segv`]`(m, n, c)`
///
/// # Panics
/// - if `n < m` or `n - m > 199`
///
/// # See also
/// - [`prolate_segv`]: characteristic value of the prolate spheroidal wave functions
/// - [`oblate_segv_seq`]: characteristic values of the oblate spheroidal wave functions
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.2.E1> and
///   <https://dlmf.nist.gov/30.3.i>.
#[doc(alias = "pro_cv_seq")]
#[inline]
#[must_use]
pub fn prolate_segv_seq(m: u64, n: u64, c: f64) -> Vec<f64> {
    segv_seq(m, n, c, 1)
}

/// Characteristic value of the oblate spheroidal wave functions
///
/// Corresponds to [`scipy.special.obl_cv`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.obl_cv.html
///
/// # Definition
///
/// $$
/// \lambda^m_n(-c^2) - c^2,
/// $$
///
/// where $\lambda^m_n(\gamma^2)$, $n \ge m$, is the eigenvalue $\lambda$ of the spheroidal
/// differential equation
///
/// $$
/// \frac{\dd}{\dd x}\left((1 - x^2) \frac{\dd w}{\dd x}\right) +
/// \left(\lambda + \gamma^2 (1 - x^2) - \frac{m^2}{1 - x^2}\right) w = 0
/// $$
///
/// for which it has a solution bounded on $(-1, 1)$, with $\gamma^2 = -c^2$ [^DLMF].
///
/// - Returns `NaN` if $n < m$ or $n - m > 198$.
///
/// # See also
/// - [`prolate_segv`]: characteristic value of the prolate spheroidal wave functions
/// - [`oblate_segv_seq`]: characteristic values for a sequence of degrees
/// - [`oblate_aswfa`]: oblate spheroidal angular function of the 1st kind for precomputed
///   characteristic value
/// - [`oblate_radial1`]: oblate spheroidal radial function of the 1st kind for precomputed
///   characteristic value
/// - [`oblate_radial2`]: oblate spheroidal radial function of the 2nd kind for precomputed
///   characteristic value
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.2.E1> and
///   <https://dlmf.nist.gov/30.3.i>.
#[doc(alias = "obl_cv")]
#[must_use]
#[inline]
pub fn oblate_segv(m: u64, n: u64, c: f64) -> f64 {
    let (m, n) = (m as f64, n as f64);
    if (n < m) || ((n - m) > 198.0) {
        return f64::NAN;
    }
    segv(m, n, c, -1)
}

/// Characteristic values of the oblate spheroidal wave functions for the degrees `m..=n`
///
/// Corresponds to [`scipy.special.obl_cv_seq`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.obl_cv_seq.html
///
/// # Definition
///
/// $$
/// \lambda^m_k(-c^2) - c^2 \qquad (k = m, \dots, n),
/// $$
///
/// the values of [`oblate_segv`] at the degrees $k$ [^DLMF].
///
/// # Arguments
/// - `m`, `n`: Mode parameters ($n \ge m$)
/// - `c`: Spheroidal parameter
///
/// # Returns
/// - Vector of length `n - m + 1` with the characteristic values for modes $m, \dots, n$; its last
///   element equals [`oblate_segv`]`(m, n, c)`
///
/// # Panics
/// - if `n < m` or `n - m > 199`
///
/// # See also
/// - [`oblate_segv`]: characteristic value of the oblate spheroidal wave functions
/// - [`prolate_segv_seq`]: characteristic values of the prolate spheroidal wave functions
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.2.E1> and
///   <https://dlmf.nist.gov/30.3.i>.
#[doc(alias = "obl_cv_seq")]
#[inline]
#[must_use]
pub fn oblate_segv_seq(m: u64, n: u64, c: f64) -> Vec<f64> {
    segv_seq(m, n, c, -1)
}

/// Prolate spheroidal angular function of the 1st kind and its derivative
///
/// Corresponds to [`scipy.special.pro_ang1`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.pro_ang1.html
///
/// # Definition
///
/// $$
/// S_{mn}(c, x) = \kappa \\, \mathsf{Ps}^m_n(x, c^2),
/// $$
///
/// where $\mathsf{Ps}^m_n(x, \gamma^2)$ is the spheroidal wave function of the first kind, the
/// solution of the spheroidal differential equation bounded on $(-1, 1)$ [^DLMF], and the constant
/// $\kappa$ makes $S_{mn}(c, 0) = (-1)^m \mathsf{P}^m_n(0)$ if $n - m$ is even, or $\partial_x
/// S_{mn}(c, 0) = (-1)^m {\mathsf{P}^m_n}\'(0)$ if $n - m$ is odd, with $\mathsf{P}^m_n$ the
/// Ferrers function [`assoc_legendre_p`](crate::assoc_legendre_p).
///
/// - Returns `NaN` if $|x| \ge 1$, $n < m$, $n - m > 198$, or $|c| + (n - m) / 2 \ge 1100$.
///
/// # Arguments
/// - `m`: Mode parameter ($m \ge 0$)
/// - `n`: Mode parameter ($n \ge m$)
/// - `c`: Spheroidal parameter
/// - `x`: Real argument ($|x| < 1$)
///
/// # Returns
/// - $s$: Value of the function
/// - $s\'$: Value of the derivative w.r.t. $x$
///
/// # See also
/// - [`prolate_aswfa`]: Prolate spheroidal angular function for precomputed characteristic value
/// - [`oblate_aswfa_nocv`]: Oblate spheroidal angular function of the 1st kind
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.3.i>.
#[doc(alias = "pro_ang1")]
#[must_use]
#[inline]
pub fn prolate_aswfa_nocv(m: u64, n: u64, c: f64, x: f64) -> (f64, f64) {
    aswfa_nocv(m as f64, n as f64, c, x, 1)
}

/// Oblate spheroidal angular function of the 1st kind and its derivative
///
/// Corresponds to [`scipy.special.obl_ang1`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.obl_ang1.html
///
/// # Definition
///
/// $$
/// S_{mn}(c, x) = \kappa \\, \mathsf{Ps}^m_n(x, -c^2),
/// $$
///
/// where $\mathsf{Ps}^m_n(x, \gamma^2)$ is the spheroidal wave function of the first kind, the
/// solution of the spheroidal differential equation bounded on $(-1, 1)$ [^DLMF], and the constant
/// $\kappa$ makes $S_{mn}(c, 0) = (-1)^m \mathsf{P}^m_n(0)$ if $n - m$ is even, or $\partial_x
/// S_{mn}(c, 0) = (-1)^m {\mathsf{P}^m_n}\'(0)$ if $n - m$ is odd, with $\mathsf{P}^m_n$ the
/// Ferrers function [`assoc_legendre_p`](crate::assoc_legendre_p).
///
/// - Returns `NaN` if $|x| \ge 1$, $n < m$, $n - m > 198$, or $|c| + (n - m) / 2 \ge 1100$.
///
/// # Arguments
/// - `m`: Mode parameter ($m \ge 0$)
/// - `n`: Mode parameter ($n \ge m$)
/// - `c`: Spheroidal parameter
/// - `x`: Real argument ($|x| < 1$)
///
/// # Returns
/// - $s$: Value of the function
/// - $s\'$: Value of the derivative w.r.t. $x$
///
/// # See also
/// - [`oblate_aswfa`]: Oblate spheroidal angular function for precomputed characteristic value
/// - [`oblate_radial1_nocv`]: Oblate spheroidal radial function of the 1st kind
/// - [`oblate_radial2_nocv`]: Oblate spheroidal radial function of the 2nd kind
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.3.i>.
#[doc(alias = "obl_ang1")]
#[must_use]
#[inline]
pub fn oblate_aswfa_nocv(m: u64, n: u64, c: f64, x: f64) -> (f64, f64) {
    aswfa_nocv(m as f64, n as f64, c, x, -1)
}

/// Prolate spheroidal radial function of the 1st kind and its derivative
///
/// Corresponds to [`scipy.special.pro_rad1`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.pro_rad1.html
///
/// # Definition
///
/// $$
/// \frac{\dd}{\dd x}\left((1 - x^2) \frac{\dd w}{\dd x}\right) +
/// \left(\lambda^m_n(c^2) + c^2 (1 - x^2) - \frac{m^2}{1 - x^2}\right) w = 0,
/// $$
///
/// where $\lambda^m_n(\gamma^2)$ is the spheroidal eigenvalue [^DLMF]. The radial function of the
/// first kind is the solution with $w(x) = j_n(c x) + O(x^{-2})$ as $x \to \infty$, where $j_n$ is
/// the spherical Bessel function of the first kind [^DLMF-radial].
///
/// - Returns `NaN` if $x \le 1$, $n < m$, $n - m > 198$, or $c + (n + m) / 2 \ge 1100$.
///
/// # Arguments
/// - `m`: Mode parameter ($m \ge 0$)
/// - `n`: Mode parameter ($n \ge m$)
/// - `c`: Spheroidal parameter
/// - `x`: Real argument ($x > 1$)
///
/// # Returns
/// - $s$: Value of the function
/// - $s\'$: Value of the derivative w.r.t. $x$
///
/// # See also
/// - [`prolate_aswfa_nocv`]: Prolate spheroidal angular function of the 1st kind
/// - [`prolate_radial1`]: Prolate spheroidal radial function for precomputed characteristic value
/// - [`prolate_radial2_nocv`]: Prolate spheroidal radial function of the 2nd kind
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.2.E1> and
///   <https://dlmf.nist.gov/30.3.i>.
/// [^DLMF-radial]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.11.E3>
///   and <https://dlmf.nist.gov/30.11.E6>.
#[doc(alias = "pro_rad1")]
#[must_use]
#[inline]
pub fn prolate_radial1_nocv(m: u64, n: u64, c: f64, x: f64) -> (f64, f64) {
    radial_nocv(m as f64, n as f64, c, x, 1, 1)
}

/// Oblate spheroidal radial function of the 1st kind and its derivative
///
/// Corresponds to [`scipy.special.obl_rad1`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.obl_rad1.html
///
/// # Definition
///
/// $$
/// \frac{\dd}{\dd x}\left((1 + x^2) \frac{\dd w}{\dd x}\right) -
/// \left(\lambda^m_n(-c^2) - c^2 (1 + x^2) - \frac{m^2}{1 + x^2}\right) w = 0,
/// $$
///
/// where $\lambda^m_n(\gamma^2)$ is the spheroidal eigenvalue [^DLMF]. The radial function of the
/// first kind is the solution with $w(x) = j_n(c x) + O(x^{-2})$ as $x \to \infty$, where $j_n$ is
/// the spherical Bessel function of the first kind.
///
/// - Returns `NaN` if $x < 0$, $n < m$, or $n - m > 198$.
///
/// # Arguments
/// - `m`: Mode parameter ($m \ge 0$)
/// - `n`: Mode parameter ($n \ge m$)
/// - `c`: Spheroidal parameter
/// - `x`: Real argument ($x \ge 0$)
///
/// # Returns
/// - $s$: Value of the function
/// - $s\'$: Value of the derivative w.r.t. $x$
///
/// # See also
/// - [`oblate_aswfa_nocv`]: Oblate spheroidal angular function of the 1st kind
/// - [`oblate_radial1`]: Oblate spheroidal radial function of the 1st kind for precomputed
///   characteristic value
/// - [`oblate_radial2_nocv`]: Oblate spheroidal radial function of the 2nd kind
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.14.E7> and
///   <https://dlmf.nist.gov/30.3.i>.
#[doc(alias = "obl_rad1")]
#[must_use]
#[inline]
pub fn oblate_radial1_nocv(m: u64, n: u64, c: f64, x: f64) -> (f64, f64) {
    radial_nocv(m as f64, n as f64, c, x, -1, 1)
}

/// Prolate spheroidal radial function of the 2nd kind and its derivative
///
/// Corresponds to [`scipy.special.pro_rad2`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.pro_rad2.html
///
/// # Definition
///
/// $$
/// \frac{\dd}{\dd x}\left((1 - x^2) \frac{\dd w}{\dd x}\right) +
/// \left(\lambda^m_n(c^2) + c^2 (1 - x^2) - \frac{m^2}{1 - x^2}\right) w = 0,
/// $$
///
/// where $\lambda^m_n(\gamma^2)$ is the spheroidal eigenvalue [^DLMF]. The radial function of the
/// second kind is the solution with $w(x) = y_n(c x) + O(x^{-2})$ as $x \to \infty$, where $y_n$ is
/// the spherical Bessel function of the second kind [^DLMF-radial].
///
/// - Returns `NaN` if $x \le 1$, $n < m$, $n - m > 198$, or $c + (n + m) / 2 \ge 1100$.
///
/// # Arguments
/// - `m`: Mode parameter ($m \ge 0$)
/// - `n`: Mode parameter ($n \ge m$)
/// - `c`: Spheroidal parameter
/// - `x`: Real argument ($x > 1$)
///
/// # Returns
/// - $s$: Value of the function
/// - $s\'$: Value of the derivative w.r.t. $x$
///
/// # See also
/// - [`prolate_aswfa_nocv`]: Prolate spheroidal angular function of the 1st kind
/// - [`prolate_radial1_nocv`]: Prolate spheroidal radial function of the 1st kind
/// - [`prolate_radial2`]: Prolate spheroidal radial function of the 2nd kind for precomputed
///   characteristic value
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.2.E1> and
///   <https://dlmf.nist.gov/30.3.i>.
/// [^DLMF-radial]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.11.E3>
///   and <https://dlmf.nist.gov/30.11.E6>.
#[doc(alias = "pro_rad2")]
#[must_use]
#[inline]
pub fn prolate_radial2_nocv(m: u64, n: u64, c: f64, x: f64) -> (f64, f64) {
    radial_nocv(m as f64, n as f64, c, x, 1, 2)
}

/// Oblate spheroidal radial function of the 2nd kind and its derivative
///
/// Corresponds to [`scipy.special.obl_rad2`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.obl_rad2.html
///
/// # Definition
///
/// $$
/// \frac{\dd}{\dd x}\left((1 + x^2) \frac{\dd w}{\dd x}\right) -
/// \left(\lambda^m_n(-c^2) - c^2 (1 + x^2) - \frac{m^2}{1 + x^2}\right) w = 0,
/// $$
///
/// where $\lambda^m_n(\gamma^2)$ is the spheroidal eigenvalue [^DLMF]. The radial function of the
/// second kind is the solution with $w(x) = y_n(c x) + O(x^{-2})$ as $x \to \infty$, where $y_n$ is
/// the spherical Bessel function of the second kind.
///
/// - For $c < 0$, this is $(-1)^{n+1}$ times the function at $-c$.
/// - Returns `NaN` if $x < 0$, $n < m$, $n - m > 198$, or no accurate value is found.
///
/// # Arguments
/// - `m`: Mode parameter ($m \ge 0$)
/// - `n`: Mode parameter ($n \ge m$)
/// - `c`: Spheroidal parameter
/// - `x`: Real argument ($x \ge 0$)
///
/// # Returns
/// - $s$: Value of the function
/// - $s\'$: Value of the derivative w.r.t. $x$
///
/// # See also
/// - [`oblate_aswfa_nocv`]: Oblate spheroidal angular function of the 1st kind
/// - [`oblate_radial1_nocv`]: Oblate spheroidal radial function of the 1st kind
/// - [`oblate_radial2`]: Oblate spheroidal radial function of the 2nd kind for precomputed
///   characteristic value
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.14.E7> and
///   <https://dlmf.nist.gov/30.3.i>.
#[doc(alias = "obl_rad2")]
#[must_use]
#[inline]
pub fn oblate_radial2_nocv(m: u64, n: u64, c: f64, x: f64) -> (f64, f64) {
    radial_nocv(m as f64, n as f64, c, x, -1, 2)
}

/// Prolate spheroidal angular function for precomputed characteristic value
///
/// Corresponds to [`scipy.special.pro_ang1_cv`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.pro_ang1_cv.html
///
/// # Definition
///
/// $$
/// S_{mn}(c, x) = \kappa \\, \mathsf{Ps}^m_n(x, c^2),
/// $$
///
/// where $\mathsf{Ps}^m_n(x, \gamma^2)$ is the spheroidal wave function of the first kind, the
/// solution of the spheroidal differential equation bounded on $(-1, 1)$ [^DLMF], `cv` is the
/// characteristic value from [`prolate_segv`], and the constant $\kappa$ makes $S_{mn}(c, 0) =
/// (-1)^m \mathsf{P}^m_n(0)$ if $n - m$ is even, or $\partial_x S_{mn}(c, 0) = (-1)^m
/// {\mathsf{P}^m_n}\'(0)$ if $n - m$ is odd, with $\mathsf{P}^m_n$ the Ferrers function
/// [`assoc_legendre_p`](crate::assoc_legendre_p).
///
/// - Returns `NaN` if $|x| \ge 1$, $n < m$, or $|c| + (n - m) / 2 \ge 1100$.
///
/// # Arguments
/// - `m`: Mode parameter ($m \ge 0$)
/// - `n`: Mode parameter ($n \ge m$)
/// - `c`: Spheroidal parameter
/// - `cv`: Characteristic value
/// - `x`: Real argument ($|x| < 1$)
///
/// # Returns
/// - $s$: Value of the function
/// - $s\'$: Value of the derivative w.r.t. $x$
///
/// # See also
/// - [`prolate_aswfa_nocv`]: prolate spheroidal angular function of the 1st kind
/// - [`prolate_segv`]: characteristic value of the prolate spheroidal wave functions
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.3.i>.
#[doc(alias = "pro_ang1_cv")]
#[must_use]
#[inline]
pub fn prolate_aswfa(m: u64, n: u64, c: f64, cv: f64, x: f64) -> (f64, f64) {
    aswfa_cv(m as f64, n as f64, c, cv, x, 1)
}

/// Oblate spheroidal angular function for precomputed characteristic value
///
/// Corresponds to [`scipy.special.obl_ang1_cv`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.obl_ang1_cv.html
///
/// # Definition
///
/// $$
/// S_{mn}(c, x) = \kappa \\, \mathsf{Ps}^m_n(x, -c^2),
/// $$
///
/// where $\mathsf{Ps}^m_n(x, \gamma^2)$ is the spheroidal wave function of the first kind, the
/// solution of the spheroidal differential equation bounded on $(-1, 1)$ [^DLMF], `cv` is the
/// characteristic value from [`oblate_segv`], and the constant $\kappa$ makes $S_{mn}(c, 0) =
/// (-1)^m \mathsf{P}^m_n(0)$ if $n - m$ is even, or $\partial_x S_{mn}(c, 0) = (-1)^m
/// {\mathsf{P}^m_n}\'(0)$ if $n - m$ is odd, with $\mathsf{P}^m_n$ the Ferrers function
/// [`assoc_legendre_p`](crate::assoc_legendre_p).
///
/// - Returns `NaN` if $|x| \ge 1$, $n < m$, or $|c| + (n - m) / 2 \ge 1100$.
///
/// # Arguments
/// - `m`: Mode parameter ($m \ge 0$)
/// - `n`: Mode parameter ($n \ge m$)
/// - `c`: Spheroidal parameter
/// - `cv`: Characteristic value
/// - `x`: Real argument ($|x| < 1$)
///
/// # Returns
/// - $s$: Value of the function
/// - $s\'$: Value of the derivative w.r.t. $x$
///
/// # See also
/// - [`oblate_aswfa_nocv`]: oblate spheroidal angular function of the 1st kind
/// - [`oblate_segv`]: characteristic value of the oblate spheroidal wave functions
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.3.i>.
#[doc(alias = "obl_ang1_cv")]
#[must_use]
#[inline]
pub fn oblate_aswfa(m: u64, n: u64, c: f64, cv: f64, x: f64) -> (f64, f64) {
    aswfa_cv(m as f64, n as f64, c, cv, x, -1)
}

/// Prolate spheroidal radial function of the 1st kind for precomputed characteristic value
///
/// Corresponds to [`scipy.special.pro_rad1_cv`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.pro_rad1_cv.html
///
/// # Definition
///
/// $$
/// \frac{\dd}{\dd x}\left((1 - x^2) \frac{\dd w}{\dd x}\right) +
/// \left(\lambda^m_n(c^2) + c^2 (1 - x^2) - \frac{m^2}{1 - x^2}\right) w = 0,
/// $$
///
/// where $\lambda^m_n(\gamma^2)$ is the spheroidal eigenvalue [^DLMF], given by `cv` $=
/// \lambda^m_n(c^2) + c^2$ from [`prolate_segv`]. The radial function of the first kind is the
/// solution with $w(x) = j_n(c x) + O(x^{-2})$ as $x \to \infty$, where $j_n$ is the spherical
/// Bessel function of the first kind [^DLMF-radial].
///
/// - Returns `NaN` if $x \le 1$, $n < m$, or $c + (n + m) / 2 \ge 1100$.
///
/// # Arguments
/// - `m`: Mode parameter ($m \ge 0$)
/// - `n`: Mode parameter ($n \ge m$)
/// - `c`: Spheroidal parameter
/// - `cv`: Characteristic value
/// - `x`: Real argument ($x > 1$)
///
/// # Returns
/// - $s$: Value of the function
/// - $s\'$: Value of the derivative w.r.t. $x$
///
/// # See also
/// - [`prolate_radial1_nocv`]: Prolate spheroidal radial function of the 1st kind
/// - [`prolate_radial2`]: Prolate spheroidal radial function of the 2nd kind for precomputed
///   characteristic value
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.2.E1> and
///   <https://dlmf.nist.gov/30.3.i>.
/// [^DLMF-radial]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.11.E3>
///   and <https://dlmf.nist.gov/30.11.E6>.
#[doc(alias = "pro_rad1_cv")]
#[must_use]
#[inline]
pub fn prolate_radial1(m: u64, n: u64, c: f64, cv: f64, x: f64) -> (f64, f64) {
    radial_cv(m as f64, n as f64, c, cv, x, 1, 1)
}

/// Oblate spheroidal radial function of the 1st kind for precomputed characteristic value
///
/// Corresponds to [`scipy.special.obl_rad1_cv`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.obl_rad1_cv.html
///
/// # Definition
///
/// $$
/// \frac{\dd}{\dd x}\left((1 + x^2) \frac{\dd w}{\dd x}\right) -
/// \left(\lambda^m_n(-c^2) - c^2 (1 + x^2) - \frac{m^2}{1 + x^2}\right) w = 0,
/// $$
///
/// where $\lambda^m_n(\gamma^2)$ is the spheroidal eigenvalue [^DLMF], given by `cv` $=
/// \lambda^m_n(-c^2) - c^2$ from [`oblate_segv`]. The radial function of the first kind is the
/// solution with $w(x) = j_n(c x) + O(x^{-2})$ as $x \to \infty$, where $j_n$ is the spherical
/// Bessel function of the first kind.
///
/// - Returns `NaN` if $x < 0$ or $n < m$.
///
/// # Arguments
/// - `m`: Mode parameter ($m \ge 0$)
/// - `n`: Mode parameter ($n \ge m$)
/// - `c`: Spheroidal parameter
/// - `cv`: Characteristic value
/// - `x`: Real argument ($x \ge 0$)
///
/// # Returns
/// - $s$: Value of the function
/// - $s\'$: Value of the derivative w.r.t. $x$
///
/// # See also
/// - [`oblate_radial1_nocv`]: Oblate spheroidal radial function of the 1st kind
/// - [`oblate_radial2`]: Oblate spheroidal radial function of the 2nd kind for precomputed
///   characteristic value
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.14.E7> and
///   <https://dlmf.nist.gov/30.3.i>.
#[doc(alias = "obl_rad1_cv")]
#[must_use]
#[inline]
pub fn oblate_radial1(m: u64, n: u64, c: f64, cv: f64, x: f64) -> (f64, f64) {
    radial_cv(m as f64, n as f64, c, cv, x, -1, 1)
}

/// Prolate spheroidal radial function of the 2nd kind for precomputed characteristic value
///
/// Corresponds to [`scipy.special.pro_rad2_cv`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.pro_rad2_cv.html
///
/// # Definition
///
/// $$
/// \frac{\dd}{\dd x}\left((1 - x^2) \frac{\dd w}{\dd x}\right) +
/// \left(\lambda^m_n(c^2) + c^2 (1 - x^2) - \frac{m^2}{1 - x^2}\right) w = 0,
/// $$
///
/// where $\lambda^m_n(\gamma^2)$ is the spheroidal eigenvalue [^DLMF], given by `cv` $=
/// \lambda^m_n(c^2) + c^2$ from [`prolate_segv`]. The radial function of the second kind is the
/// solution with $w(x) = y_n(c x) + O(x^{-2})$ as $x \to \infty$, where $y_n$ is the spherical
/// Bessel function of the second kind [^DLMF-radial].
///
/// - Returns `NaN` if $x \le 1$, $n < m$, or $c + (n + m) / 2 \ge 1100$.
///
/// # Arguments
/// - `m`: Mode parameter ($m \ge 0$)
/// - `n`: Mode parameter ($n \ge m$)
/// - `c`: Spheroidal parameter
/// - `cv`: Characteristic value
/// - `x`: Real argument ($x > 1$)
///
/// # Returns
/// - $s$: Value of the function
/// - $s\'$: Value of the derivative w.r.t. $x$
///
/// # See also
/// - [`prolate_radial1`]: Prolate spheroidal radial function of the 1st kind for precomputed
///   characteristic value
/// - [`prolate_radial2_nocv`]: Prolate spheroidal radial function of the 2nd kind
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.2.E1> and
///   <https://dlmf.nist.gov/30.3.i>.
/// [^DLMF-radial]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.11.E3>
///   and <https://dlmf.nist.gov/30.11.E6>.
#[doc(alias = "pro_rad2_cv")]
#[must_use]
#[inline]
pub fn prolate_radial2(m: u64, n: u64, c: f64, cv: f64, x: f64) -> (f64, f64) {
    radial_cv(m as f64, n as f64, c, cv, x, 1, 2)
}

/// Oblate spheroidal radial function of the 2nd kind for precomputed characteristic value
///
/// Corresponds to [`scipy.special.obl_rad2_cv`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.obl_rad2_cv.html
///
/// # Definition
///
/// $$
/// \frac{\dd}{\dd x}\left((1 + x^2) \frac{\dd w}{\dd x}\right) -
/// \left(\lambda^m_n(-c^2) - c^2 (1 + x^2) - \frac{m^2}{1 + x^2}\right) w = 0,
/// $$
///
/// where $\lambda^m_n(\gamma^2)$ is the spheroidal eigenvalue [^DLMF], given by `cv` $=
/// \lambda^m_n(-c^2) - c^2$ from [`oblate_segv`]. The radial function of the second kind is the
/// solution with $w(x) = y_n(c x) + O(x^{-2})$ as $x \to \infty$, where $y_n$ is the spherical
/// Bessel function of the second kind.
///
/// - For $c < 0$, this is $(-1)^{n+1}$ times the function at $-c$.
/// - Returns `NaN` if $x < 0$, $n < m$, or no accurate value is found.
///
/// # Arguments
/// - `m`: Mode parameter ($m \ge 0$)
/// - `n`: Mode parameter ($n \ge m$)
/// - `c`: Spheroidal parameter
/// - `cv`: Characteristic value
/// - `x`: Real argument ($x \ge 0$)
///
/// # Returns
/// - $s$: Value of the function
/// - $s\'$: Value of the derivative w.r.t. $x$
///
/// # See also
/// - [`oblate_radial1`]: Oblate spheroidal radial function of the 1st kind for precomputed
///   characteristic value
/// - [`oblate_radial2_nocv`]: Oblate spheroidal radial function of the 2nd kind
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/30.14.E7> and
///   <https://dlmf.nist.gov/30.3.i>.
#[doc(alias = "obl_rad2_cv")]
#[must_use]
#[inline]
pub fn oblate_radial2(m: u64, n: u64, c: f64, cv: f64, x: f64) -> (f64, f64) {
    radial_cv(m as f64, n as f64, c, cv, x, -1, 2)
}

/// The bound on `0.5 (n - m) + c` that caps the cost of all but the oblate radial functions, while
/// admitting `c = 1000` through `n - m = 199`.
const MAX_EXPANSION: f64 = 1100.0;

/// Unlike in xsf, the functions return NaN if `0.5 (n - m) + c` is not within `(lo, hi)`. This caps
/// their cost, and keeps the oblate radial functions within the fixed-size buffers in `specfun`.
/// The oblate radial functions also need `m + n + 2 c` roughly at most 200, and all radial
/// functions `|c x| < 2^31 / 1.1`.
fn out_of_bounds(m: f64, n: f64, c: f64, lo: f64, hi: f64) -> bool {
    // `sckb` uses `max(c, 1e-10)`
    let h = 0.5 * (n - m);
    !(lo < h + c && h + c.max(0.0) < hi) || m >= 1e8
}

/// The upper bound on `0.5 (n - m) + c` of the prolate (`kd = 1`) or oblate (`kd = -1`) radial
/// functions
fn max_expansion(kd: i32) -> f64 {
    if kd == 1 {
        MAX_EXPANSION
    } else {
        // `nm = 25 + (int)(0.5 (n - m) + c)` indexes buffers of size 200 in `sckb` and `rswfo`
        175.0
    }
}

/// `specfun::segv` for the last `len` degrees up to `n`. Unlike in xsf, it can't return an error.
fn segv_last(m: f64, n: f64, c: f64, kd: i32, len: usize) -> Vec<f64> {
    let mut eg = vec![f64::NAN; len];
    // Unlike in xsf, use `|c|`: the characteristic values only depend on `c^2`
    let c = c.abs();
    if !out_of_bounds(m, n, c, -1e9, MAX_EXPANSION) {
        specfun::segv(m as i32, n as i32, c, kd, &mut eg);
    }
    eg
}

/// `specfun::segv` for the degree `n`
fn segv(m: f64, n: f64, c: f64, kd: i32) -> f64 {
    segv_last(m, n, c, kd, 1)[0]
}

/// Characteristic values of the spheroidal functions for `n' = m..=n`
fn segv_seq(m: u64, n: u64, c: f64, kd: i32) -> Vec<f64> {
    // a `ValueError` in SciPy
    assert!(n >= m && n - m <= 199, "n - m must be in 0..=199");
    segv_last(m as f64, n as f64, c, kd, (n - m) as usize + 1)
}

/// `specfun::aswfa`, i.e. `prolate_aswfa` (`kd = 1`) or `oblate_aswfa` (`kd = -1`)
fn aswfa(m: f64, n: f64, c: f64, cv: Option<f64>, x: f64, kd: i32) -> (f64, f64) {
    // Unlike in xsf, use `|c|`: the angular functions only depend on `c^2`.
    let c = c.abs();
    if out_of_bounds(m, n, c, -1e9, MAX_EXPANSION) {
        return (f64::NAN, f64::NAN);
    }
    // Unlike in xsf, skip `segv` where `sdmn` ignores `cv`, i.e. for c < 1e-10.
    let cv = cv.unwrap_or_else(|| if c < 1e-10 { 0.0 } else { segv(m, n, c, kd) });
    let (m, n) = (m as i32, n as i32);
    let (mut s1f, mut s1d) = (f64::NAN, f64::NAN);
    if specfun::aswfa(x.abs(), m, n, c, kd, cv, &mut s1f, &mut s1d) == Status::NoMemory {
        return (f64::NAN, f64::NAN);
    }
    // Unlike in xsf, reflect a negative x here (DLMF 30.4.2), so that S keeps the digits next to -1
    // too.
    if x < 0.0 {
        let sign = neg_one_pow(n - m);
        (sign * s1f, -sign * s1d)
    } else {
        (s1f, s1d)
    }
}

fn aswfa_cv(m: f64, n: f64, c: f64, cv: f64, x: f64, kd: i32) -> (f64, f64) {
    if (x >= 1.0) || (x <= -1.0) || (n < m) {
        return (f64::NAN, f64::NAN);
    }
    aswfa(m, n, c, Some(cv), x, kd)
}

fn aswfa_nocv(m: f64, n: f64, c: f64, x: f64, kd: i32) -> (f64, f64) {
    if (x >= 1.0) || (x <= -1.0) || (n < m) || ((n - m) > 198.0) {
        return (f64::NAN, f64::NAN);
    }
    aswfa(m, n, c, None, x, kd)
}

/// `specfun::rswfp` (`kd = 1`) or `specfun::rswfo` (`kd = -1`), returning `(r1f, r1d)` if `kf = 1`,
/// or `(r2f, r2d)` if `kf = 2`
fn radial(m: f64, n: f64, c: f64, cv: Option<f64>, x: f64, kd: i32, kf: i32) -> (f64, f64) {
    // Unlike in xsf, support c < 0 for the oblate R2, which has the parity of y_n (DLMF 30.11.6).
    if kd == -1 && kf == 2 && c < 0.0 {
        let (r2f, r2d) = radial(m, n, -c, cv, x, kd, kf);
        let sign = if n % 2.0 == 0.0 { -1.0 } else { 1.0 };
        return (sign * r2f, sign * r2d);
    }
    // as in `aswfa`, and `kmn` requires `nn = 25 + (int)(0.5 (n - m) + c) + m >= m + 2`
    if out_of_bounds(m, n, c, -24.0, max_expansion(kd)) {
        return (f64::NAN, f64::NAN);
    }
    let cx = c * x;
    let too_large = if kd == 1 {
        // `rmn2sp` takes `O(m^2)` steps
        0.5 * (n + m) + c >= MAX_EXPANSION
    } else {
        // Keep the limits of the buffers of size 200 and 252 in xsf, since the oblate functions
        // lose their digits for larger c
        let nm = 25.0 + ((n - m) / 2.0).floor() + c.trunc();
        2.0 * nm + m > 251.0
            || kf == 2
                && (25.0 + (0.5 * (n - m) + c).trunc() + m > 199.0
                    || (2.0 * (nm - c.trunc() + c) + m).trunc() > 250.0)
    };
    // `msta1(c x, ..)` (`rmn1`) converts `1.1 |c x|` to `int`
    if too_large || !(cx.abs() < 1e9) {
        return (f64::NAN, f64::NAN);
    }
    let try_far = cv.is_none() && kd == 1 && kf == 1 && c > 0.0 && x >= 2.0 && cx >= 32.0;
    let cv = cv.unwrap_or_else(|| segv(m, n, c, kd));
    // Unlike in xsf, normalize the far oscillatory solution at infinity.
    if try_far && let Some(result) = prolate_radial1_far(m, n as i32, c, cv, x) {
        return result;
    }
    let rswf = if kd == 1 {
        specfun::rswfp
    } else {
        specfun::rswfo
    };
    rswf(m as i32, n as i32, c, x, cv, kf).unwrap_or((f64::NAN, f64::NAN))
}

/// The domain of `x`: `x > 1` for the prolate (`kd = 1`), and `x >= 0` for the oblate functions
fn radial_x_invalid(x: f64, kd: i32) -> bool {
    if kd == 1 { x <= 1.0 } else { x < 0.0 }
}

fn radial_cv(m: f64, n: f64, c: f64, cv: f64, x: f64, kd: i32, kf: i32) -> (f64, f64) {
    if radial_x_invalid(x, kd) || (n < m) {
        return (f64::NAN, f64::NAN);
    }
    radial(m, n, c, Some(cv), x, kd, kf)
}

fn radial_nocv(m: f64, n: f64, c: f64, x: f64, kd: i32, kf: i32) -> (f64, f64) {
    if radial_x_invalid(x, kd) || (n < m) || ((n - m) > 198.0) {
        return (f64::NAN, f64::NAN);
    }
    radial(m, n, c, None, x, kd, kf)
}

// For z=c*x, U=c*√(x²-1)*R satisfies U''+(1+Q)U=0 (DLMF 30.2.4).
// The outgoing solution uses i times the spherical Hankel phase at infinity,
// exp(i*(z-n*π/2)) (DLMF 30.11.6 and 10.52.4).
#[cold]
fn prolate_radial1_far(m: f64, n: i32, c: f64, cv: f64, x: f64) -> Option<(f64, f64)> {
    const N: usize = 6;
    let product = Dd::from(c) * x;
    let z = product.hi;
    let d = (c / z).powi(2);
    let alpha = c.mul_add(c, -cv) / z;
    let beta = (1.0 - m * m) * d / z;
    // z*Q(z/t) = α*t^2/(1-d*t^2) + β*t^4/(1-d*t^2)^2.
    let coefficients = |q: [f64; 3]| {
        let mut a = [0.0; N + 1];
        a[0] = 1.0;
        for k in 1..=N {
            let first = ((k - 1) * k) as f64 / z * a[k - 1];
            a[k] = q
                .iter()
                .zip(a[..k].iter().rev().step_by(2))
                .fold(first, |sum, (qj, aj)| sum + qj * aj)
                / (2 * k) as f64;
        }
        a
    };
    let (alpha_abs, beta_abs) = (alpha.abs(), beta.abs());
    let majorant =
        coefficients([alpha_abs, alpha_abs * d + beta_abs, d * (alpha_abs * d + 2.0 * beta_abs)]);
    // The residual starts at degree N+2. Bound its second derivative term
    // and the omitted geometric tails of Q, grouped by first omitted power.
    // Integrating each residual monomial divides by at least N+1.
    let gap = 1.0 - d;
    let alpha_bound = alpha_abs / gap;
    let beta_bound = beta_abs / (gap * gap);
    let d2 = d * d;
    let [b0, b1, b2, b3, b4, b5, b6] = majorant;
    let residual = b6 * ((N * (N + 1)) as f64 / z + alpha_bound + beta_bound)
        + (b4 + b5) * (alpha_bound * d + beta_bound)
        + (b2 + b3) * (alpha_bound * d2 + beta_bound * d * (1.0 + gap))
        + (b0 + b1) * (alpha_bound * d2 * d + beta_bound * d2 * (1.0 + 2.0 * gap));
    let integral = alpha_bound + beta_bound / 3.0;
    // The Volterra bound covers both outputs. The extra factor allows bound rounding.
    // Unlike in xsf, fall back to the Bessel sum when the far residual is too large.
    if !(residual / (N + 1) as f64 * integral.exp() <= f64::EPSILON / 4.0) {
        return None;
    }

    let (sin, cos) = product.sin_cos();
    let (cos, sin) = Quadrant::from_index((n as u64).wrapping_neg()).rotate(sin, cos);
    let [a0, a1, a2, a3, a4, a5, a6] =
        coefficients([alpha, -(alpha * d + beta), d * (alpha * d + 2.0 * beta)]);
    let (re, im) = (a0 - a2 + a4 - a6, -a1 + a3 - a5);
    let (dr, di) = (-2.0 * a2 + 4.0 * a4 - 6.0 * a6, -a1 + 3.0 * a3 - 5.0 * a5);
    let u = sin * re + cos * im;
    let v = cos * re - sin * im - (sin * dr + cos * di) / z;
    let scale = gap.sqrt();
    let value = u / z / scale;
    let derivative = (v - value / scale) / x / scale;
    Some((value, derivative))
}
