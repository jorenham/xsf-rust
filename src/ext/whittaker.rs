use crate::utils::{is_neg_int, is_nonpos_int};
use crate::{hyp1f1, hypu, rgamma};

/// Whittaker function $M_{\kappa,\mu}(z)$ for real parameters and nonnegative argument
///
/// # Definition
///
/// $$ M_{\kappa,\mu}(z) = e^{-z/2} z^{\mu+1/2}
/// M\left(\tfrac12 + \mu - \kappa, 1 + 2\mu, z\right), $$
///
/// where $M(a, b, z)$ is Kummer's confluent hypergeometric function [^DLMF].
///
/// - At $z = 0$ the right limit is used if finite, otherwise the result is `Some(NaN)`.
/// - Returns `Some(NaN)` if $2\mu$ is a negative integer.
/// - Returns `Some(NaN)` if $z < 0$ or any argument is nonfinite.
/// - Returns `None` if the evaluation fails numerically.
///
/// # See also
/// - [`whittaker_w`]: Whittaker function $W_{\kappa,\mu}(z)$
/// - [`hyp1f1`]: Kummer's confluent hypergeometric function $M(a, b, z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, 13.14.2.
#[must_use]
pub fn whittaker_m(kappa: f64, mu: f64, z: f64) -> Option<f64> {
    // The limit at z = 0 is finite only for μ > -1/2 (DLMF 13.14.14).
    let undefined = z < 0.0 || (z == 0.0 && mu <= -0.5) || is_neg_int(2.0 * mu);
    if undefined || ![kappa, mu, z].into_iter().all(f64::is_finite) {
        return Some(f64::NAN);
    }
    let (b, p) = (1.0 + 2.0 * mu, mu + 0.5);
    let m = hyp1f1(p - kappa, b, z);
    let y = if m.is_infinite() {
        // DLMF 13.2.39 moves the exponential growth of M out of the overflowing function.
        scale(hyp1f1(p + kappa, b, -z), 0.5 * z, p, z)
    } else {
        scale(m, -0.5 * z, p, z)
    };
    // With defined arguments, NaN means that the evaluation failed.
    Some(y).filter(|y| !y.is_nan())
}

/// Whittaker function $W_{\kappa,\mu}(z)$ for real parameters and nonnegative argument
///
/// # Definition
///
/// $$ W_{\kappa,\mu}(z) = e^{-z/2} z^{\mu+1/2}
/// U\left(\tfrac12 + \mu - \kappa, 1 + 2\mu, z\right), $$
///
/// where $U(a, b, z)$ is Tricomi's confluent hypergeometric function [^DLMF].
///
/// - At $z = 0$ the right limit is used if finite, otherwise the result is `Some(NaN)`.
/// - Returns `Some(NaN)` if $z < 0$ or any argument is nonfinite.
/// - Returns `None` if the evaluation fails numerically.
///
/// # See also
/// - [`whittaker_m`]: Whittaker function $M_{\kappa,\mu}(z)$
/// - [`hypu`]: Tricomi's confluent hypergeometric function $U(a, b, x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, 13.14.3.
#[must_use]
pub fn whittaker_w(kappa: f64, mu: f64, z: f64) -> Option<f64> {
    if z < 0.0 || ![kappa, mu, z].into_iter().all(f64::is_finite) {
        return Some(f64::NAN);
    }
    // W is even in μ (DLMF 13.14.31).
    let mu = mu.abs();
    let p = mu + 0.5;
    let a = p - kappa;
    let y = if z == 0.0 {
        // DLMF 13.14.15 - 13.14.19
        if mu == 0.5 {
            rgamma(1.0 - kappa)
        } else if mu < 0.5 || is_nonpos_int(a) {
            0.0
        } else {
            return Some(f64::NAN);
        }
    } else {
        scale(hypu(a, 2.0 * p, z), -0.5 * z, p, z)
    };
    // With defined arguments, NaN means that the evaluation failed.
    Some(y).filter(|y| !y.is_nan())
}

/// $e^t z^p f$, in two halves if the factor $e^t z^p$ alone overflows or underflows.
fn scale(f: f64, t: f64, p: f64, z: f64) -> f64 {
    let factor = t.exp() * z.powf(p);
    if factor.is_normal() {
        factor * f
    } else {
        let h = (0.5 * t).exp() * z.powf(0.5 * p);
        h * f * h
    }
}
