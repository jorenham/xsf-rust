use num_traits::Float;

/// Expit (a.k.a. logistic sigmoid) function, $1 / (1 + e^{-x})$
///
/// Corresponds to [`scipy.special.expit`][expit]. Translated into pure Rust from xsf.
///
/// [expit]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.expit.html
///
/// # See also
/// - [`logit`]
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
/// Corresponds to [`scipy.special.exprel`][exprel]. Translated into pure Rust from xsf.
///
/// [exprel]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.exprel.html
///
/// # See also
/// - [`expm1`](crate::expm1)
#[must_use]
#[inline]
pub fn exprel<T: Float>(x: T) -> T {
    if x.abs() < T::epsilon() {
        // Unlike in xsf, `1 + x / 2`, since 1 is too large for `-eps < x < -eps / 2` (xsf returns 1
        // for |x| < eps in `double`, and widens `float` to `double`)
        return T::one() + x / (T::one() + T::one());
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

/// Logit function, $\ln(x / (1 - x))$
///
/// Corresponds to [`scipy.special.logit`][logit]. Translated into pure Rust from xsf.
///
/// [logit]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.logit.html
///
/// # See also
/// - [`expit`]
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

/// Natural logarithm of [`expit`]
///
/// Corresponds to [`scipy.special.log_expit`][log_expit]. Translated into pure Rust from xsf.
///
/// [log_expit]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.log_expit.html
#[must_use]
#[inline]
pub fn log_expit<T: Float>(x: T) -> T {
    if x.is_sign_negative() {
        x - x.exp().ln_1p()
    } else {
        -(-x).exp().ln_1p()
    }
}

/// Compute $\ln(1 - e^x)$
///
/// Translated into pure Rust from xsf.
/// This function has no analogue in `scipy.special`.
///
/// # See also
/// - [`expm1`](crate::expm1)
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
