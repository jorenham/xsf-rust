use num_complex::{Complex, Complex64};

use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, two_sum};
use crate::xsf::{hurwitz_power, hurwitz_regular};
use crate::{cospi, polylog, riemann_zeta, sinpi, zeta};

/// Coefficient type for [`dirichlet_l`].
pub trait DirichletLArg<S = f64>:
    crate::sealed::Sealed + Copy + PartialEq + Into<Complex64>
{
    /// Value type of the series.
    type Output;

    /// Evaluate the Dirichlet $L$-function at $s$.
    fn dirichlet_l(s: S, chi: &[Self]) -> Self::Output;
}

impl DirichletLArg for f64 {
    type Output = Self;

    fn dirichlet_l(s: f64, chi: &[Self]) -> Self {
        series(s, &chi[..period(chi)])
    }
}

impl DirichletLArg for Complex<f64> {
    type Output = Self;

    fn dirichlet_l(s: f64, chi: &[Self]) -> Self {
        // Each component has its own shortest period.
        let component = |part: fn(&Self) -> f64| {
            let values: Vec<f64> = chi.iter().map(part).collect();
            f64::dirichlet_l(s, &values)
        };
        Self::new(component(|c| c.re), component(|c| c.im))
    }
}

impl<T: DirichletLArg<Output = T>> DirichletLArg<Complex64> for T {
    type Output = Complex64;

    fn dirichlet_l(s: Complex64, chi: &[Self]) -> Complex64 {
        if s.im == 0.0 {
            T::dirichlet_l(s.re, chi).into()
        } else {
            let k = period(chi);
            complex_series(s.into(), k, |a| C64::from(chi[a].into())).into()
        }
    }
}

/// Hurwitz sum for a nonreal argument and a character of period `k`.
pub(super) fn complex_series(z: C64, k: usize, c: impl Fn(usize) -> C64) -> C64 {
    let n = k as f64;
    if z.is_nan() {
        return C64::NAN;
    }
    let d = z - 1.0;
    // Keep the phase of k^-s accurate for large imaginary orders.
    let scale = hurwitz_power(Dd::new(n), -z);
    let terms = (1..=k)
        .map(|a| (a as f64, c(a % k)))
        .filter(|&(_, c)| c != C64::ZERO);
    if d.norm() <= 0.5 {
        // Sum the common pole exactly before adding the regular parts.
        let re = expansion_sum((0..k).map(|a| c(a).re));
        let im = expansion_sum((0..k).map(|a| c(a).im));
        let sum = terms.fold(C64::ZERO, |v, (x, c)| v + c * (scale * hurwitz_regular(z, x / n)));
        return scale * c64(re, im) / d + sum;
    }
    let hurwitz = |q| scale * C64::from(zeta(Complex64::from(z), q));
    terms.fold(C64::ZERO, |sum, (x, c)| {
        // Split off a^-s as in `series`.
        let term = if z.re >= 2.0 {
            hurwitz_power(Dd::new(x), -z) + hurwitz(1.0 + x / n)
        } else {
            hurwitz(x / n)
        };
        sum + c * term
    })
}

/// Dirichlet $L$-function $L(s, \chi)$ for real or complex $s$ and coefficients
///
/// # Definition
///
/// $$ L(s, \chi) = \sum_{n=1}^\infty \frac{\chi(n)}{n^s}, \qquad \Re s > 1, $$
///
/// where `chi` gives one period $\chi(0), \ldots, \chi(k-1)$ of a Dirichlet character [^DLMF]
/// or any periodic sequence.
///
/// - Analytic continuation extends $L$ to all complex $s$ except for a possible pole at $s = 1$.
/// - The residue at $s = 1$ is the mean of `chi`. If the mean is zero, $L(1, \chi)$ is finite.
/// - NaN $s$ gives NaN.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/25.15.E1>.
///
/// # Types
/// - `S`: [`f64`] or [`Complex<f64>`], the type of `s`.
/// - `T`: [`f64`] or [`Complex<f64>`], the element type of `chi`.
/// - `T::Output`: [`f64`] if `S` and `T` are both [`f64`], otherwise [`Complex<f64>`].
///
/// # Panics
///
/// Panics if `chi` is empty.
///
/// # See also
/// - [`dirichlet_beta`](crate::dirichlet_beta): Dirichlet beta function $\beta(s)$
/// - [`dirichlet_eta`](crate::dirichlet_eta): Dirichlet eta function $\eta(s)$
/// - [`zeta`]: Hurwitz zeta function $\zeta(s, q)$
/// - [`polylog`]: Polylogarithm $\Li_s(z)$
#[must_use]
pub fn dirichlet_l<T: DirichletLArg<S>, S>(s: S, chi: &[T]) -> T::Output {
    assert!(!chi.is_empty(), "chi must not be empty");
    T::dirichlet_l(s, chi)
}

/// Shortest exact period, to avoid roundoff in redundant Fourier modes.
fn period<T: PartialEq>(chi: &[T]) -> usize {
    let k = chi.len();
    (1..=k / 2)
        .find(|&p| k.is_multiple_of(p) && chi[p..] == chi[..k - p])
        .unwrap_or(k)
}

/// Accumulate an exact expansion so cancellation leaves zero exactly.
fn expansion_sum(values: impl Iterator<Item = f64>) -> f64 {
    expansion(values).into_iter().sum()
}

/// Terms of increasing magnitude that don't overlap and add up to the exact sum of `values`
pub(super) fn expansion(values: impl Iterator<Item = f64>) -> Vec<f64> {
    let mut partials = Vec::new();
    for mut x in values {
        partials.retain_mut(|y| {
            (x, *y) = two_sum(x, *y);
            *y != 0.0
        });
        partials.push(x);
    }
    partials
}

/// Terms of the Hurwitz sum for real s >= 2.
pub(super) fn hurwitz_terms(s: f64, k: usize) -> impl DoubleEndedIterator<Item = (usize, f64)> {
    // DLMF 25.15.3 and 25.11.3. Split off a^-s to avoid overflow in (a/k)^-s. At s >= 2 the tail is
    // smaller than the first term in each residue class.
    let n = k as f64;
    let scale = n.powf(-s);
    (1..=k).map(move |a| {
        let x = a as f64;
        (a % k, x.powf(-s) + scale * zeta(s, 1.0 + x / n))
    })
}

/// One real component of the periodic series.
fn series(s: f64, chi: &[f64]) -> f64 {
    let k = chi.len();
    let n = k as f64;
    if s == 0.0 {
        // DLMF 25.11.13. Pair opposite residues to preserve trivial zeros.
        return (1..=k / 2)
            .fold(-0.5 * chi[0], |sum, a| sum + (chi[a] - chi[k - a]) * (0.5 - a as f64 / n));
    }
    if s >= 2.0 {
        return hurwitz_terms(s, k).fold(0.0, |sum, (a, term)| sum + chi[a] * term);
    }

    // Fourier inversion (DLMF 25.12.10). Pair frequencies j and k-j and residues a and k-a.
    // A rounding residual in the constant term would introduce a spurious pole at s = 1.
    let total = expansion_sum(chi.iter().copied());
    let mut sum = 0.0;
    if total != 0.0 || s.is_nan() {
        sum = total * riemann_zeta(s) / n;
    }
    let angle = |a: u64| 2.0 * (a % k as u64) as f64 / n;
    for j in 1..=k / 2 {
        // Subtract the constant chi(0) from the cosine sum at nonzero frequencies.
        let (mut cosine, mut sine) = (0.0, 0.0);
        for a in 1..=k / 2 {
            let x = angle(a as u64 * j as u64);
            let other = if a == k - a { chi[0] } else { chi[k - a] };
            cosine += ((chi[a] - chi[0]) + (other - chi[0])) * cospi(x);
            sine += (chi[a] - other) * sinpi(x);
        }
        let x = angle(j as u64);
        let li = polylog(s, Complex::new(cospi(x), sinpi(x)));
        let weight = if 2 * j == k { 1.0 } else { 2.0 } / n;
        // At negative integer orders, inversion makes one component exactly zero.
        if cosine != 0.0 && (s > 0.0 || s % 2.0 != 0.0) {
            sum += weight * cosine * li.re;
        }
        if sine != 0.0 && s % 2.0 != -1.0 {
            sum += weight * sine * li.im;
        }
    }
    sum
}
