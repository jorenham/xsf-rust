//! `cbrt` uses the implementation from the Rust standard library, which (at least on Linux) is more
//! accurate than the Cephes one in xsf.

/// Cube root of $x$, $\sqrt\[3\]{x}$
///
/// This corresponds to [`scipy.special.cbrt`][cbrt] in SciPy.
///
/// [cbrt]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.cbrt.html
///
/// # Definition
///
/// $$
/// \left(\sqrt\[3\]{x}\right)^3 = x
/// $$
///
/// where $\sqrt\[3\]{x}$ is real, also for $x < 0$.
///
/// # See also
/// - [`f64::cbrt`]: cube root in the standard library
#[must_use]
#[inline]
pub fn cbrt(x: f64) -> f64 {
    x.cbrt()
}
