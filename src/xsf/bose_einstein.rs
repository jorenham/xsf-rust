use crate::ext::polylog_exp;

/// Complete Bose-Einstein integral, $G_j(x)$
///
/// # Definition
///
/// $$
/// G_j(x) = \frac{1}{\Gamma(j+1)} \int_0^\infty \frac{t^j}{e^{t-x}-1}\\,\dd t = \Li_{j+1}(e^x)
/// $$
///
/// where $j > -1$ and $x < 0$, or $j > 0$ and $x = 0$, and $\Li_s$ is the polylogarithm [^DLMF].
///
/// - For $x < 0$ and $j \le -1$, returns the continuation $\Li_{j+1}(e^x)$.
/// - For $x = -\infty$, returns $0$.
/// - Returns `NaN` for $x > 0$, for $x = 0$ with $j \le 0$, and for infinite $j$.
///
/// # See also
/// - [`fermi_dirac_integral`](crate::fermi_dirac_integral): Complete Fermi-Dirac integral $F_j(x)$
/// - [`polylog`](crate::polylog): Polylogarithm $\Li_s(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/25.12.E15>
/// and <https://dlmf.nist.gov/25.12.E16>.
#[must_use]
pub fn bose_einstein_integral(j: f64, x: f64) -> f64 {
    if j.is_finite() && (x < 0.0 || x == 0.0 && j > 0.0) {
        polylog_exp(j, x)
    } else {
        f64::NAN
    }
}
