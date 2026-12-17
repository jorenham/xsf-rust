use num_traits::Float;

/// Logistic sigmoid function, $\mathrm{expit}(x)$
///
/// Corresponds to [`scipy.special.expit`][expit].
///
/// [expit]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.expit.html
///
/// # Definition
///
/// $$
/// \mathrm{expit}(x) = \frac{1}{1 + e^{-x}}
/// $$
///
/// # See also
/// - [`logit`]: inverse of the logistic sigmoid, $\mathrm{logit}(x)$
/// - [`log_expit`]: logarithm of the logistic sigmoid, $\ln \mathrm{expit}(x)$
#[must_use]
#[inline]
pub fn expit<T: Float>(x: T) -> T {
    let e = (-x).exp();
    if e.is_infinite() {
        // Unlike in xsf, e^x where e^-x overflows, since expit is subnormal there, not 0
        x.exp()
    } else {
        (T::one() + e).recip()
    }
}

/// Relative error exponential, $(e^x - 1) / x$
///
/// Corresponds to [`scipy.special.exprel`][exprel].
///
/// [exprel]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.exprel.html
///
/// # Definition
///
/// $$
/// \mathrm{exprel}(x) = \frac{e^x - 1}{x}
/// $$
///
/// for $x \ne 0$, and $\mathrm{exprel}(0) = 1$.
///
/// # See also
/// - [`expm1`](crate::expm1): exponential minus one, $e^z - 1$
#[must_use]
#[inline]
pub fn exprel<T: Float>(x: T) -> T {
    if x.abs() < T::epsilon() {
        // Unlike in xsf, `1 + x / 2` in `T` (xsf widens `float` to `double`).
        // Add first to avoid slow halving of subnormals.
        let two = T::one() + T::one();
        return (two + x) / two;
    }
    let y = x.exp_m1();
    if x == T::infinity() {
        x
    } else if y.is_infinite() {
        // Unlike in xsf, not infinite where e^x overflows but e^x / x does not (x < ~716.4)
        let h = (x / (T::one() + T::one())).exp();
        h / x * h
    } else {
        y / x
    }
}

/// Logit function, $\mathrm{logit}(x)$
///
/// Corresponds to [`scipy.special.logit`][logit].
///
/// [logit]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.logit.html
///
/// # Definition
///
/// $$
/// \mathrm{logit}(x) = \ln \frac{x}{1 - x}
/// $$
///
/// # See also
/// - [`expit`]: logistic sigmoid, the inverse of $\mathrm{logit}(x)$
#[must_use]
#[inline]
#[allow(clippy::missing_panics_doc)]
pub fn logit<T: Float>(x: T) -> T {
    // The standard formula is log(x/(1 - x)), but this expression
    // loses precision near x=0.5, as does log(x) - log1p(-x).
    // We use the standard formula away from p=0.5, and use
    // log1p(2*(x - 0.5)) - log1p(-2*(x - 0.5)) around p=0.5, which
    // provides very good precision in this interval.
    let a = T::from(0.3).unwrap();
    let b = T::from(0.65).unwrap();
    if a <= x && x <= b {
        let s = x + x - T::one();
        s.ln_1p() - (-s).ln_1p()
    } else {
        (x / (T::one() - x)).ln()
    }
}

/// Logarithm of the logistic sigmoid, $\ln \mathrm{expit}(x)$
///
/// Corresponds to [`scipy.special.log_expit`][log_expit].
///
/// [log_expit]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.log_expit.html
///
/// # Definition
///
/// $$
/// \ln \mathrm{expit}(x) = -\ln\left(1 + e^{-x}\right)
/// $$
///
/// # See also
/// - [`expit`]: logistic sigmoid, $\mathrm{expit}(x) = 1 / (1 + e^{-x})$
#[must_use]
#[inline]
pub fn log_expit<T: Float>(x: T) -> T {
    if x.is_sign_negative() {
        x - x.exp().ln_1p()
    } else {
        -(-x).exp().ln_1p()
    }
}

/// Logarithm of one minus the exponential, $\ln(1 - e^x)$
///
/// This function has no analogue in `scipy.special`.
///
/// # Definition
///
/// $$
/// \mathrm{log1mexp}(x) = \ln\left(1 - e^x\right)
/// $$
///
/// # See also
/// - [`expm1`](crate::expm1): exponential minus one, $e^z - 1$
#[must_use]
pub fn log1mexp<T: Float>(x: T) -> T {
    if x > T::zero() {
        T::nan()
    } else if x.is_zero() {
        T::neg_infinity()
    } else if x < -T::one() {
        (-x.exp()).ln_1p()
    } else {
        (-x.exp_m1()).ln()
    }
}
