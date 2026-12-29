//! Translated into pure Rust from `xsf/digammainv.h` (scipy/xsf@aed2682).
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.

use crate::consts::EGAMMA;
use crate::xsf::cephes::consts::MAXLOG;
use crate::xsf::cephes::{psi, zeta};
use crate::xsf::tools::{NewtonRootFinderStatus, find_root_newton};

/// Initial guess for `digammainv`, from T. Minka, "Estimating a Dirichlet distribution" (2000),
/// Appendix C, <https://tminka.github.io/papers/dirichlet/minka-dirichlet.pdf>:
///   x0 = exp(y) + 0.5      if y >= -2.22
///   x0 = -1 / (y + gamma)  if y < -2.22
/// where gamma = 0.5772... is the Euler-Mascheroni constant.
fn digammainv_initial_guess(y: f64) -> f64 {
    if y >= -2.22 {
        return y.exp() + 0.5;
    }
    -1.0 / (y + EGAMMA)
}

/// Refine an initial guess x using Newton-Raphson iteration:
///   x_new = x_old - (psi(x_old) - y) / psi'(x_old)
/// where psi'(x) = zeta(2, x) (the trigamma function).
fn digammainv_newton_raphson(x: f64, y: f64) -> f64 {
    let (res, status) =
        find_root_newton(|x| (psi(x) - y, zeta(2.0, x)), x, 4.0 * f64::EPSILON, 0.0, 100);
    match status {
        NewtonRootFinderStatus::DerivativeZero | NewtonRootFinderStatus::ObjectiveReturnedNan => {
            f64::NAN
        },
        // Unlike in xsf, also accept iterates that keep cycling next to the root due to rounding.
        _ => res,
    }
}

/// Inverse of the digamma function, $\psi^{-1}(y)$
///
/// Corresponds to [`scipy.special.digammainv`][scipy].
///
/// [scipy]: https://scipy.github.io/devdocs/reference/generated/scipy.special.digammainv.html
///
/// # Definition
///
/// The $x > 0$ with
///
/// $$
/// \psi(x) = \frac{\Gamma\'(x)}{\Gamma(x)} = y
/// $$
///
/// where $y$ is real, and $\Gamma$ is the gamma function [^DLMF].
///
/// # See also
/// - [`digamma`](crate::digamma): digamma function $\psi(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/5.2.E2>.
#[must_use]
#[inline]
pub fn digammainv(y: f64) -> f64 {
    if y.is_nan() {
        f64::NAN
    } else if y > MAXLOG {
        // digamma(x) app. log(x) for large x, so digammainv(y) must be inf for y > log(DBL_MAX)
        f64::INFINITY
    } else if y.is_infinite() && y < 0.0 {
        // digamma(x) -> - inf for x -> 0+, so digammainv must be zero for y = - inf
        0.0
    } else {
        let x = digammainv_initial_guess(y);
        digammainv_newton_raphson(x, y)
    }
}
