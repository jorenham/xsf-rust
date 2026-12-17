//! <https://github.com/numpy/numpy/blob/4992eaf/numpy/_core/src/npymath/npy_math_internal.h.src>

use core::f64::consts::{LN_2, LOG2_E};

pub trait LogAddExpArg: crate::sealed::Sealed {
    fn softplus(self) -> Self;
    fn npy_logaddexp(self, other: Self) -> Self;
    fn npy_logaddexp2(self, other: Self) -> Self;
}

impl LogAddExpArg for f32 {
    /// `npy_logaddexp(x, 0)` in `f64`, via `log_expit` to avoid a false dependency in widening `x`
    #[inline]
    fn softplus(self) -> Self {
        -crate::log_expit(-f64::from(self)) as f32
    }

    #[inline]
    fn npy_logaddexp(self, other: Self) -> Self {
        f64::from(self).npy_logaddexp(f64::from(other)) as f32
    }

    #[inline]
    fn npy_logaddexp2(self, other: Self) -> Self {
        f64::from(self).npy_logaddexp2(f64::from(other)) as f32
    }
}

impl LogAddExpArg for f64 {
    #[inline]
    fn softplus(self) -> Self {
        self.npy_logaddexp(0.0)
    }

    #[inline]
    fn npy_logaddexp(self, other: Self) -> Self {
        if self == other {
            // Handles infinities of the same sign without warnings
            self + LN_2
        } else {
            let tmp = self - other;
            if tmp > 0.0 {
                self + (-tmp).exp().ln_1p()
            } else if tmp <= 0.0 {
                other + tmp.exp().ln_1p()
            } else {
                // NaNs
                tmp
            }
        }
    }

    #[inline]
    fn npy_logaddexp2(self, other: Self) -> Self {
        if self == other {
            // Handles infinities of the same sign without warnings
            self + 1.0
        } else {
            let tmp = self - other;
            if tmp > 0.0 {
                self + (-tmp).exp2().ln_1p() * LOG2_E
            } else if tmp <= 0.0 {
                other + tmp.exp2().ln_1p() * LOG2_E
            } else {
                // NaNs
                tmp
            }
        }
    }
}

/// Logarithm of the sum of exponentials, $\ln(e^x + e^y)$
///
/// Corresponds to [`numpy.logaddexp`][numpy].
///
/// [numpy]: https://numpy.org/doc/stable/reference/generated/numpy.logaddexp.html
///
/// # Definition
///
/// $$
/// \mathrm{logaddexp}(x, y) = \ln\left(e^x + e^y\right)
/// $$
///
/// # Notes
///
/// This function is useful in statistics where the calculated probabilities of events may be so
/// small as to exceed the range of normal floating point numbers. In such cases the logarithm of
/// the calculated probability is stored. This function allows adding probabilities stored in such
/// a fashion.
///
/// # See also
/// - [`logaddexp2`]: base-2 logarithm of the sum of powers of 2, $\log_2(2^x + 2^y)$
#[inline]
pub fn logaddexp<T: LogAddExpArg>(x: T, y: T) -> T {
    x.npy_logaddexp(y)
}

/// Base-2 logarithm of the sum of powers of 2, $\log_2(2^x + 2^y)$
///
/// Corresponds to [`numpy.logaddexp2`][numpy].
///
/// [numpy]: https://numpy.org/doc/stable/reference/generated/numpy.logaddexp2.html
///
/// # Definition
///
/// $$
/// \mathrm{logaddexp2}(x, y) = \log_2\left(2^x + 2^y\right)
/// $$
///
/// # Notes
///
/// This function is useful in machine learning when the calculated probabilities of events may be
/// so small as to exceed the range of normal floating point numbers. In such cases the base-2
/// logarithm of the calculated probability can be used instead. This function allows adding
/// probabilities stored in such a fashion.
///
/// # See also
/// - [`logaddexp`]: logarithm of the sum of exponentials, $\ln(e^x + e^y)$
#[inline]
pub fn logaddexp2<T: LogAddExpArg>(x: T, y: T) -> T {
    x.npy_logaddexp2(y)
}
