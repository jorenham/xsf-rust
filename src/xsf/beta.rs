/// Beta function $\B(a,b)$
///
/// # Definition
///
/// $$
/// \B(a,b) = \int_0^1 t^{a-1} (1-t)^{b-1} \dd t = \frac{\Gamma(a)\Gamma(b)}{\Gamma(a+b)}
/// $$
///
/// where $a, b > 0$ [^DLMF], and the gamma ratio extends $\B$ to other real $a$ and $b$.
///
/// # See also
/// - [`gamma`](crate::gamma): gamma function $\Gamma(z)$
/// - [`betainc`](crate::betainc): regularized incomplete beta function $\I_x(a,b)$
/// - [`betaln`]: logarithm of the absolute value of the beta function, $\ln\abs{\B(a,b)}$
/// - [`scipy.special.beta`][scipy]: Corresponding function in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.beta.html
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/5.12.E1>.
#[must_use]
#[inline]
pub fn beta(a: f64, b: f64) -> f64 {
    crate::xsf::cephes::beta(a, b)
}

/// Logarithm of the absolute value of [`beta`], $\ln{\abs{\B(a,b)}}$
///
/// # Definition
///
/// $$
/// \ln\abs{\B(a,b)}, \qquad \B(a,b) = \frac{\Gamma(a)\Gamma(b)}{\Gamma(a+b)}
/// $$
///
/// where $a, b > 0$ [^DLMF], and the gamma ratio extends $\B$ to other real $a$ and $b$.
///
/// # See also
/// - [`gamma`](crate::gamma): gamma function $\Gamma(z)$
/// - [`betainc`](crate::betainc): regularized incomplete beta function $\I_x(a,b)$
/// - [`beta`]: beta function $\B(a,b)$
/// - [`multibetaln`]: logarithm of the multivariate beta function, $\ln \B(\alpha)$
/// - [`scipy.special.betaln`][scipy]: Corresponding function in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.betaln.html
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/5.12.E1>.
#[doc(alias = "lbeta", alias = "logbeta", alias = "beta_ln")]
#[must_use]
#[inline]
pub fn betaln(a: f64, b: f64) -> f64 {
    crate::xsf::cephes::lbeta(a, b)
}

/// Logarithm of the multivariate beta function, $\ln \B(\alpha)$
///
/// # Definition
///
/// $$
/// \ln \B(\alpha) = \sum_{i=1}^n \ln \Gamma(\alpha_i) -
/// \ln \Gamma\left(\sum_{i=1}^n \alpha_i\right)
/// $$
///
/// where $\alpha = (\alpha_1, \ldots, \alpha_n)$ with $n \ge 1$ and all $\alpha_i > 0$.
///
/// - Returns `NaN` if $\alpha$ is empty, or if a component is nonpositive, infinite or `NaN`.
///
/// # See also
/// - [`betaln`]: logarithm of the absolute value of the beta function, $\ln\abs{\B(a,b)}$
/// - [`multigammaln`](crate::multigammaln): logarithm of the multivariate gamma function
#[must_use]
pub fn multibetaln(alpha: impl AsRef<[f64]>) -> f64 {
    let alpha = alpha.as_ref();
    match alpha {
        [first, rest @ ..] if alpha.iter().all(|&a| a > 0.0 && a.is_finite()) => {
            // Telescope the log Γ terms with betaln.
            let fold = |(sum, log_beta), &a| (sum + a, log_beta + betaln(sum, a));
            rest.iter().fold((*first, 0.0), fold).1
        },
        _ => f64::NAN,
    }
}
