//! Translated from <https://github.com/scipy/scipy/blob/38ecfef/scipy/special/_basic.py#L1539-L1579>

use crate::ext::{exp_rounded_times, ln_dd, ln_gamma};
use crate::utils::neg_one_pow;
use crate::xsf::cephes::{gamma, zeta_normalized};

/// Polygamma function $\psi^{(n)}(x)$
///
/// Corresponds to [`scipy.special.polygamma`][polygamma].
///
/// [polygamma]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.polygamma.html
///
/// # Definition
///
/// $$
/// \psi^{(n)}(x) = \frac{\mathrm{d}^n}{\mathrm{d}x^n} \psi(x)
/// $$
///
/// where $n \ge 0$ is an integer, $x$ is real, and $\psi$ is the [`digamma`](crate::digamma)
/// function [^DLMF].
///
/// # See also
/// - [`digamma`](crate::digamma): digamma function $\psi(z) = \psi^{(0)}(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/5.15>.
#[must_use]
#[inline]
pub fn polygamma(n: u32, x: f64) -> f64 {
    if n == 0 {
        crate::digamma(x)
    } else {
        let n1p = f64::from(n) + 1.0;
        let sign = -neg_one_pow(n);
        let g = sign * gamma(n1p);
        let z = crate::zeta(n1p, x);
        let value = g * z;
        let lost_range = z.abs() < f64::MIN_POSITIVE || !value.is_finite();
        // Unlike in SciPy, rescale the product when its factors lose range.
        if lost_range && x > 1.0 {
            if x.is_infinite() {
                return sign * 0.0;
            }
            let Some((lg, _, _)) = ln_gamma(n1p) else {
                return value;
            };
            return sign * exp_rounded_times(lg - n1p * ln_dd(x), zeta_normalized(n1p, x).into());
        }
        // Unlike in SciPy, reflect even orders at negative half-integers (the cot term vanishes).
        if lost_range && n.is_multiple_of(2) && x.fract() == -0.5 {
            return polygamma(n, 1.0 - x);
        }
        value
    }
}
