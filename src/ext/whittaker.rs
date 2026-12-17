use crate::utils::{is_neg_int, is_nonpos_int};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::{gammasgn, hyp1f1, hypu, rgamma};

/// Whittaker function $M_{\kappa,\mu}(z)$ for real parameters and nonnegative argument
///
/// # Definition
///
/// $$
/// M_{\kappa,\mu}(z) = e^{-z/2} z^{\mu+1/2} M\left(\tfrac12 + \mu - \kappa, 1 + 2\mu, z\right),
/// $$
///
/// where $M(a, b, z)$ is Kummer's confluent hypergeometric function [^DLMF].
///
/// - At $z = 0$ and $z = \infty$ it is the limit, which can be $\pm\infty$.
/// - Returns `Some(NaN)` if $z < 0$, $2\mu$ is a negative integer, $\kappa$ or $\mu$ is
///   infinite, or any argument is NaN.
/// - Returns `None` if the evaluation fails numerically.
///
/// # See also
/// - [`whittaker_w`]: Whittaker function $W_{\kappa,\mu}(z)$
/// - [`hyp1f1`]: Kummer's confluent hypergeometric function $M(a, b, z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/13.14.E2>.
#[must_use]
pub fn whittaker_m(kappa: f64, mu: f64, z: f64) -> Option<f64> {
    if !(z >= 0.0 && kappa.is_finite() && mu.is_finite()) || is_neg_int(2.0 * mu) {
        return Some(f64::NAN);
    }
    let (a, b, p) = parameters(kappa, mu);
    let m = hyp1f1(a.hi, b, z);
    let y = if z == f64::INFINITY {
        // DLMF 13.14.20: M grows like Γ(b) / Γ(a) e^{z/2} z^{-κ}, or is e^{-z/2} times a polynomial
        let s = rgamma_sign(a) * gammasgn(b);
        if s == 0.0 {
            0.0
        } else {
            f64::INFINITY.copysign(s)
        }
    } else if m.is_infinite() {
        // DLMF 13.2.39 moves the exponential growth of M out of the overflowing function. Its
        // parameter b - a is interpolated between the nearest floats, as M is linear in a near a
        // pole of Γ(a) (DLMF 13.7.2), where rounding b - a would change the result entirely.
        let Dd { hi: c, lo: dc } = b - a;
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
/// $$
/// W_{\kappa,\mu}(z) = e^{-z/2} z^{\mu+1/2} U\left(\tfrac12 + \mu - \kappa, 1 + 2\mu, z\right),
/// $$
///
/// where $U(a, b, z)$ is Tricomi's confluent hypergeometric function [^DLMF].
///
/// - At $z = 0$ and $z = \infty$ it is the limit, which can be $\pm\infty$ at $z = 0$.
/// - Returns `Some(NaN)` if $z < 0$, $\kappa$ or $\mu$ is infinite, or any argument is NaN.
/// - Returns `None` if the evaluation fails numerically.
///
/// # See also
/// - [`whittaker_m`]: Whittaker function $M_{\kappa,\mu}(z)$
/// - [`hypu`]: Tricomi's confluent hypergeometric function $U(a, b, x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/13.14.E3>.
#[must_use]
pub fn whittaker_w(kappa: f64, mu: f64, z: f64) -> Option<f64> {
    if !(z >= 0.0 && kappa.is_finite() && mu.is_finite()) {
        return Some(f64::NAN);
    }
    // W is even in μ (DLMF 13.14.31).
    let mu = mu.abs();
    let (a, b, p) = parameters(kappa, mu);
    let y = if z == 0.0 {
        // DLMF 13.14.15 - 13.14.19
        let s = rgamma_sign(a);
        if mu == 0.5 {
            rgamma(1.0 - kappa)
        } else if mu < 0.5 || s == 0.0 {
            0.0
        } else {
            f64::INFINITY.copysign(s)
        }
    } else if z == f64::INFINITY {
        // DLMF 13.14.21
        0.0
    } else {
        scale(hypu(a.hi, b, z), -0.5 * z, p, z)
    };
    // With defined arguments, NaN means that the evaluation failed.
    Some(y).filter(|y| !y.is_nan())
}

/// `(1/2 + μ - κ, 1 + 2μ, μ + 1/2)`, with the first in double-double, as M and U can depend
/// strongly on it near a nonpositive integer
fn parameters(kappa: f64, mu: f64) -> (Dd, f64, f64) {
    let p = Dd::from(mu) + 0.5;
    (p - kappa, 2.0 * p.hi, p.hi)
}

/// The sign of 1/Γ(a), or 0 where a is a nonpositive integer, for a double-double `a`
fn rgamma_sign(a: Dd) -> f64 {
    let f = a.lo.floor();
    if !is_nonpos_int(a.hi) {
        gammasgn(a.hi)
    } else if a.lo == f {
        0.0
    } else if (a.hi % 2.0 == 0.0) == (f % 2.0 == 0.0) {
        // Γ has the sign (-1)^n on (n, n + 1) for an integer n <= 0, here n = a.hi + f.
        1.0
    } else {
        -1.0
    }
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
