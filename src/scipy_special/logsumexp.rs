//! Translated from `scipy/special/_logsumexp.py`

use crate::xsf::kahan_step;

const NINF: f64 = f64::NEG_INFINITY;

/// Return the maximum value in a slice of f64, propagating NaNs
#[inline]
fn fmax(xs: &[f64]) -> f64 {
    xs.iter()
        .fold(NINF, |a, &b| if a >= b || a.is_nan() { a } else { b })
}

/// Logarithm of the sum of exponentials of a sequence
///
/// Corresponds to [`scipy.special.logsumexp`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.logsumexp.html
///
/// # Definition
///
/// $$
/// \mathrm{logsumexp}(\bm{x}) = \ln \sum_k e^{x_k}
/// $$
///
/// where $\bm{x} = (x_0, \ldots, x_{n-1})$ is a sequence of real values.
///
/// # Notes
///
/// Unlike the SciPy version, this implementation only supports 1-dimensional sequences, and doesn't
/// support complex numbers at the moment.
///
/// # See also
/// - [`logaddexp`](crate::logaddexp): logarithm of the sum of two exponentials, $\ln(e^x + e^y)$
/// - [`softmax`]: softmax function $\sigma(\bm{x})$
/// - [`log_softmax`]: logarithm of the softmax function
#[must_use]
#[allow(clippy::missing_panics_doc)]
pub fn logsumexp(xs: impl AsRef<[f64]>) -> f64 {
    let xs = xs.as_ref();
    let x_max = fmax(xs);

    // fast-path for -/+inf and NaN
    if !x_max.is_finite() {
        return x_max;
    }

    // for precision, the maximum terms are separated out of the main sum.
    let (mut m, mut s, mut comp) = (0.0, 0.0, 0.0);

    // Shift, exponentiate, and sum; unlike in SciPy (pairwise), with Kahan summation
    for &x in xs {
        if x == x_max {
            m += 1.0;
        } else {
            kahan_step(&mut s, &mut comp, (x - x_max).exp());
        }
    }

    // Take log and undo shift
    (s / m).ln_1p() + m.ln() + x_max
}

/// Softmax function $\sigma(\bm{x})$
///
/// Corresponds to [`scipy.special.softmax`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.softmax.html
///
/// # Definition
///
/// $$
/// \sigma(\bm{x})\_j = \frac{e^{x_j}}{\sum_k e^{x_k}}
/// $$
///
/// where $\bm{x} = (x_0, \ldots, x_{n-1})$ is a sequence of real values.
///
/// - $\sigma(\bm{x})$ is the gradient of [`logsumexp`].
///
/// # See also
/// - [`log_softmax`]: logarithm of the softmax function
/// - [`logsumexp`]: logarithm of the sum of exponentials of a sequence
#[must_use]
pub fn softmax(xs: impl AsRef<[f64]>) -> Vec<f64> {
    let xs = xs.as_ref();
    let x_max = fmax(xs);
    let exs0 = xs.iter().map(|&x| (x - x_max).exp()).collect::<Vec<f64>>();
    // Unlike in SciPy (pairwise), use Kahan summation
    let (mut s, mut comp) = (0.0, 0.0);
    for &ex in &exs0 {
        kahan_step(&mut s, &mut comp, ex);
    }
    let s = s.recip();
    exs0.into_iter().map(|ex| ex * s).collect()
}

/// Logarithm of the [`softmax`] function
///
/// Corresponds to [`scipy.special.log_softmax`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.log_softmax.html
///
/// # Definition
///
/// $$
/// \ln \sigma(\bm{x})\_j = x_j - \ln \sum_k e^{x_k}
/// $$
///
/// where $\bm{x} = (x_0, \ldots, x_{n-1})$ is a sequence of real values.
///
/// # Notes
///
/// `log_softmax` is more accurate than taking the log of [`softmax`] with inputs that make
/// [`softmax`] saturate.
///
/// # See also
/// - [`softmax`]: softmax function $\sigma(\bm{x})$
/// - [`logsumexp`]: logarithm of the sum of exponentials of a sequence
#[must_use]
pub fn log_softmax(xs: impl AsRef<[f64]>) -> Vec<f64> {
    let xs = xs.as_ref();
    let x_max = fmax(xs);
    let x_max = if x_max.is_finite() { x_max } else { 0.0 };

    let xs0 = xs.iter().map(|&x| x - x_max).collect::<Vec<f64>>();
    // Unlike in SciPy, `logsumexp` takes `ln_1p` of the terms below the maximum, as the result
    // for the maximum is about minus their sum, which `ln` of the whole sum rounds away
    let s = logsumexp(&xs0);
    xs0.iter().map(|&x| x - s).collect()
}
