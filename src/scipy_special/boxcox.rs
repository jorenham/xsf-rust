// ported from `scipy/special/_boxcox.pxd`

use core::f64::consts::LN_2;

use crate::utils::pow2;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;

// Use the product residual when cancellation leaves at most 1/16 of the unit base.
const CANCELLING_LAMBDA_Y: f64 = -1.0 + 1.0 / 16.0;
const MIN_ABS_LAMBDA: f64 = 1e-19;
const MAX_ABS_LAMBDA: f64 = 1e+273;
const MIN_ABS_LOG_X: f64 = 1e-289;
const LOG_F64_MAX: f64 = 709.78;
const SQRT_F64_MIN_POSITIVE: f64 = pow2((f64::MIN_EXP - 1) / 2);

/// Box-Cox transformation of $x$
///
/// Corresponds to [`scipy.special.boxcox`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.boxcox.html
///
/// # Definition
///
/// $$
/// \mathrm{boxcox}(x, \lambda) = \begin{cases}
///     \dfrac{x^\lambda - 1}{\lambda} & \lambda \ne 0 \\\\
///     \ln x                          & \lambda = 0
/// \end{cases}
/// $$
///
/// - Returns `NaN` if $x < 0$.
///
/// # See also
/// - [`inv_boxcox`]: inverse of the Box-Cox transformation of $x$
/// - [`boxcox1p`]: Box-Cox transformation of $1 + x$
#[must_use]
#[inline]
pub fn boxcox(x: f64, lambda: f64) -> f64 {
    boxcox_from_log(x.ln(), lambda)
}

/// Box-Cox transformation of $1 + x$
///
/// Corresponds to [`scipy.special.boxcox1p`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.boxcox1p.html
///
/// # Definition
///
/// $$
/// \mathrm{boxcox1p}(x, \lambda) = \begin{cases}
///     \dfrac{(1 + x)^\lambda - 1}{\lambda} & \lambda \ne 0 \\\\
///     \ln(1 + x)                         & \lambda = 0
/// \end{cases}
/// $$
///
/// - Returns `NaN` if $x < -1$.
///
/// # See also
/// - [`inv_boxcox1p`]: inverse of the Box-Cox transformation of $1 + x$
/// - [`boxcox`]: Box-Cox transformation of $x$
#[doc(alias = "boxcox_1p")]
#[must_use]
#[inline]
pub fn boxcox1p(x: f64, lambda: f64) -> f64 {
    boxcox_from_log(x.ln_1p(), lambda)
}

fn boxcox_from_log(log_x: f64, lambda: f64) -> f64 {
    // The linear limit also avoids underflow of λ * log1p(x) for tiny x.
    let abs_lambda = lambda.abs();
    if abs_lambda < MIN_ABS_LAMBDA || (abs_lambda < MAX_ABS_LAMBDA && log_x.abs() < MIN_ABS_LOG_X) {
        // Unlike in xsf, use the endpoint formula for positive lambda.
        if log_x == f64::NEG_INFINITY {
            let denominator = if lambda > 0.0 { lambda } else { 0.0 };
            return -1.0 / denominator;
        }
        return log_x;
    }

    let lambda_log_x = lambda * log_x;
    if lambda_log_x < LOG_F64_MAX {
        lambda_log_x.exp_m1() / lambda
    } else {
        1.0_f64.copysign(lambda) * (lambda_log_x - abs_lambda.ln()).exp() - 1.0 / lambda
    }
}

// Unlike in xsf, keep the product residual and use extra precision near λ*y = -1.
fn inv_boxcox_boundary(y: f64, lambda: f64, product: f64, offset: f64) -> f64 {
    // Allow one bit of headroom past the half-subnormal rounding threshold.
    const SATURATION: f64 = 1076.0 * LN_2;
    if product < -1.0 {
        return f64::NAN;
    }
    // Sterbenz gives the exact difference from one, and FMA recovers the product tail.
    let base = Dd::new(1.0 + product) + lambda.mul_add(y, -product);
    let log_base = base.hi.ln();
    let log_power = log_base / lambda;
    if offset == 1.0 && log_power.abs() < 1.0 {
        return (log_power + (base.lo / base.hi) / lambda).exp_m1();
    }
    if !(-SATURATION..=SATURATION).contains(&log_power) {
        return log_power.exp() - offset;
    }

    // Round only once near overflow or underflow.
    if log_power.abs() >= -f64::MIN_POSITIVE.ln() {
        return crate::ext::exp_rounded(base.log() / lambda) - offset;
    }

    // Correct the power for the rounding of the base and of the reciprocal.
    let exponent = 1.0 / lambda;
    let lo = (-exponent).mul_add(lambda, 1.0) / lambda;
    let correction = exponent * (base.lo / base.hi) + lo * log_base;
    let power = base.hi.powf(exponent);
    power * correction + (power - offset)
}

/// `ln(1 + λ y) / λ`, also where `λ y` overflows or underflows
fn inv_boxcox_log(y: f64, lambda: f64, lambda_y: f64) -> f64 {
    // Unlike in xsf, also use the linear limit in `inv_boxcox`.
    if lambda_y.abs() < SQRT_F64_MIN_POSITIVE {
        y
    } else if lambda_y < f64::MAX {
        lambda_y.ln_1p() / lambda
    } else {
        ((1.0_f64.copysign(lambda) * (y + 1.0 / lambda)).ln() + lambda.abs().ln()) / lambda
    }
}

/// Inverse of the Box-Cox transformation of $x$
///
/// Corresponds to [`scipy.special.inv_boxcox`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.inv_boxcox.html
///
/// # Definition
///
/// $$
/// \mathrm{inv\\_boxcox}(y, \lambda) = \begin{cases}
///     (1 + \lambda y)^{1/\lambda} & \lambda \ne 0 \\\\
///     e^y                         & \lambda = 0
/// \end{cases}
/// $$
///
/// which solves $\mathrm{boxcox}(x, \lambda) = y$ for $x$.
///
/// - Returns `NaN` if $\lambda y < -1$.
///
/// # See also
/// - [`boxcox`]: Box-Cox transformation of $x$
/// - [`inv_boxcox1p`]: inverse of the Box-Cox transformation of $1 + x$
#[doc(alias = "boxcox_inv")]
#[must_use]
#[inline]
pub fn inv_boxcox(y: f64, lambda: f64) -> f64 {
    if lambda == 0.0 {
        return y.exp();
    }

    let lambda_y = lambda * y;
    if lambda_y <= CANCELLING_LAMBDA_Y {
        return inv_boxcox_boundary(y, lambda, lambda_y, 0.0);
    }
    inv_boxcox_log(y, lambda, lambda_y).exp()
}

/// Inverse of the Box-Cox transformation of $1 + x$
///
/// Corresponds to [`scipy.special.inv_boxcox1p`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.inv_boxcox1p.html
///
/// # Definition
///
/// $$
/// \mathrm{inv\\_boxcox1p}(y, \lambda) = \begin{cases}
///     (1 + \lambda y)^{1/\lambda} - 1 & \lambda \ne 0 \\\\
///     e^y - 1                         & \lambda = 0
/// \end{cases}
/// $$
///
/// which solves $\mathrm{boxcox1p}(x, \lambda) = y$ for $x$.
///
/// - Returns `NaN` if $\lambda y < -1$.
///
/// # See also
/// - [`boxcox1p`]: Box-Cox transformation of $1 + x$
/// - [`inv_boxcox`]: inverse of the Box-Cox transformation of $x$
#[doc(alias = "boxcox_1p_inv", alias = "inv_boxcox_1p")]
#[must_use]
#[inline]
pub fn inv_boxcox1p(y: f64, lambda: f64) -> f64 {
    if lambda == 0.0 {
        return y.exp_m1();
    }
    let lambda_y = lambda * y;
    if lambda_y <= CANCELLING_LAMBDA_Y {
        inv_boxcox_boundary(y, lambda, lambda_y, 1.0)
    } else {
        inv_boxcox_log(y, lambda, lambda_y).exp_m1()
    }
}
