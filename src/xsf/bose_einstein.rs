use crate::ext::polylog_exp;

/// Complete Bose-Einstein integral, $G_j(x)$
///
/// # Definition
/// For $j > -1$ and $x < 0$, or $j > 0$ and $x = 0$ [^DLMF],
///
/// $$
/// G_j(x) = \frac{1}{\Gamma(j+1)} \int_0^\infty \frac{t^j}{e^{t-x}-1}\,\dd t
///        = \mathrm{Li}_{j+1}(e^x),
/// $$
///
/// where $\mathrm{Li}_s$ is the [polylogarithm](crate::polylog).
///
/// - For $x < 0$, the polylogarithm gives the continuation to $j \le -1$.
/// - At $x = -\infty$ the result is $0$. At $x = 0$ and $j > 0$ it is $\zeta(j+1)$.
/// - Positive $x$, $x = 0$ with $j \le 0$, and infinite orders return NaN.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/25.12.E15>
/// and <https://dlmf.nist.gov/25.12.E16>.
///
/// # See also
/// - [`fermi_dirac_integral`](crate::fermi_dirac_integral): Complete Fermi-Dirac integral $F_j(x)$
/// - [`polylog`](crate::polylog): Polylogarithm $\mathrm{Li}_s(z)$
#[must_use]
pub fn bose_einstein_integral(j: f64, x: f64) -> f64 {
    if j.is_finite() && (x < 0.0 || x == 0.0 && j > 0.0) {
        polylog_exp(j, x)
    } else {
        f64::NAN
    }
}
