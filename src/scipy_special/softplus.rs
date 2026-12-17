use crate::LogAddExpArg;

/// Softplus function, $\ln(1 + e^x)$
///
/// Corresponds to [`scipy.special.softplus`][softplus] in SciPy.
///
/// [softplus]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.softplus.html
///
/// # Definition
///
/// $$
/// \mathrm{softplus}(x) = \ln\left(1 + e^x\right)
/// $$
///
/// # See also
/// - [`logaddexp`](crate::logaddexp): logarithm of the sum of exponentials, $\ln(e^x + e^y)$
/// - [`expit`](crate::expit): logistic sigmoid, the derivative of $\mathrm{softplus}(x)$
#[inline]
pub fn softplus<T: LogAddExpArg>(x: T) -> T {
    x.softplus()
}
