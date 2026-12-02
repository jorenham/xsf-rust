/// Beta function $\B(a,b)$
///
/// This function is defined as [^DLMF]:
///
/// $$
/// \B(a,b)
/// = \int_0^1 t^{a-1} (1-t)^{b-1} \dd t
/// = {\Gamma(a)\Gamma(b) \over \Gamma(a+b)} ,
/// $$
///
/// where $\Gamma$ is the Gamma function.
///
/// # See also
/// - [`gamma`](crate::gamma): Gamma function $\Gamma(x)$
/// - [`betainc`](crate::betainc): Regularized incomplete Beta function $\I_x(a,b)$
/// - [`betaln`]: Natural logarithm of the absolute value of the Beta function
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

/// Natural logarithm of the absolute value of [`beta`], $\ln{\abs{\B(a,b)}}$
///
/// # See also
/// - [`gamma`](crate::gamma): Gamma function $\Gamma(x)$
/// - [`betainc`](crate::betainc): Regularized incomplete Beta function $\I_x(a,b)$
/// - [`beta`]: Beta function $\B(a,b)$
/// - [`scipy.special.betaln`][scipy]: Corresponding function in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.betaln.html
#[doc(alias = "lbeta", alias = "logbeta", alias = "beta_ln")]
#[must_use]
#[inline]
pub fn betaln(a: f64, b: f64) -> f64 {
    crate::xsf::cephes::lbeta(a, b)
}

/// Logarithm of the multivariate beta function, $\ln \B(\alpha)$
///
/// $$
/// \ln \B(\alpha) =
///     \sum_{i=1}^n \ln \Gamma(\alpha_i) - \ln \Gamma\left(\sum_{i=1}^n \alpha_i\right)
/// $$
///
/// Returns NaN if $\alpha$ is empty, or if a component is nonpositive or infinite.
///
/// # See also
/// - [`betaln`]: Natural logarithm of the absolute value of the Beta function
/// - [`multigammaln`](crate::multigammaln): Logarithm of the multivariate Gamma function
#[must_use]
pub fn multibetaln(alpha: impl AsRef<[f64]>) -> f64 {
    let alpha = alpha.as_ref();
    match alpha {
        [first, rest @ ..] if alpha.iter().all(|&a| a > 0.0 && a.is_finite()) => {
            // Telescope the log Gamma terms with betaln.
            let fold = |(sum, log_beta), &a| (sum + a, log_beta + betaln(sum, a));
            rest.iter().fold((*first, 0.0), fold).1
        },
        _ => f64::NAN,
    }
}
