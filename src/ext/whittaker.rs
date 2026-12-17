use crate::utils::{is_neg_int, is_nonpos_int};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, two_sum};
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
    let (a, b, p) = parameters(kappa, mu);
    let m = hyp1f1(a, b, z);
    let y = if m.is_infinite() {
        // DLMF 13.2.39 moves the exponential growth of M out of the overflowing function. Its
        // parameter b - a is interpolated between the nearest floats, as M is linear in a near a
        // pole of Γ(a) (DLMF 13.7.2), where rounding b - a would change the result entirely.
        let (c, dc) = two_sum(b, -a);
        let k = hyp1f1(c, b, -z);
        let k = if dc == 0.0 {
            k
        } else {
            let c1 = if dc > 0.0 { c.next_up() } else { c.next_down() };
            k + (hyp1f1(c1, b, -z) - k) * (dc / (c1 - c))
        };
        scale(k, 0.5 * z, p, z)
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
    let (a, b, p) = parameters(kappa, mu);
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
        scale(hypu(a, b, z), -0.5 * z, p, z)
    };
    // With defined arguments, NaN means that the evaluation failed.
    Some(y).filter(|y| !y.is_nan())
}

/// `(1/2 + μ - κ, 1 + 2μ, μ + 1/2)`, with the first computed in double-double, as M and U can
/// depend strongly on it near a nonpositive integer
fn parameters(kappa: f64, mu: f64) -> (f64, f64, f64) {
    let p = Dd::from(mu) + 0.5;
    ((p - kappa).hi, 2.0 * p.hi, p.hi)
}

/// $e^t z^p f$, in two halves if $e^t$, $z^p$ or their product overflows or underflows
fn scale(f: f64, t: f64, p: f64, z: f64) -> f64 {
    let (e, w) = (t.exp(), z.powf(p));
    if e.is_normal() && w.is_normal() && (e * w).is_normal() {
        e * w * f
    } else {
        let h = (0.5 * t).exp() * z.powf(0.5 * p);
        h * f * h
    }
}
