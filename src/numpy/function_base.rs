//! <https://github.com/numpy/numpy/blob/4992eaf/numpy/lib/_function_base_impl.py>
use core::f64::consts::PI;

/// Normalized sinc function, $\mathrm{sinc}(x)$
///
/// Corresponds to [`scipy.special.sinc`][scipy] and [`numpy.sinc`][numpy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.sinc.html
/// [numpy]: https://numpy.org/doc/stable/reference/generated/numpy.sinc.html
///
/// # Definition
///
/// $$
/// \mathrm{sinc}(x) = \frac{\sin(\pi x)}{\pi x}
/// $$
///
/// for $x \ne 0$, and $\mathrm{sinc}(0) = 1$, its limit value.
///
/// # See also
/// - [`sinpi`](crate::sinpi): sine of $\pi z$
#[must_use]
#[inline]
pub fn sinc(x: f64) -> f64 {
    if x == 0.0 {
        1.0
    } else {
        // Unlike in NumPy, sin(π x) is computed with `sinpi`, as the rounding error of y = π x in
        // sin(y) / y is amplified for large x and near the nonzero integers, where sinc is 0.
        crate::sinpi(x) / (PI * x)
    }
}
