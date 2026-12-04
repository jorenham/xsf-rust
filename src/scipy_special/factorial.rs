#![allow(
    clippy::needless_pass_by_value,
    reason = "Keep the same-type public signature"
)]

use num_traits::{CheckedMul, Unsigned};

/// Factorial $n!$
///
/// Pure rust implementation of [`scipy.special.factorial(n, exact=True)`][factorial].
///
/// [factorial]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.factorial.html
///
/// # Maximum `n`
///
/// Anything larger than the maximum `n` for the given unsigned integer type will overflow.
///
/// | type     | `n <= _` |
/// |----------|---------:|
/// | [`u8`]   |        5 |
/// | [`u16`]  |        8 |
/// | [`u32`]  |       12 |
/// | [`u64`]  |       20 |
/// | [`u128`] |       34 |
///
/// [`num_bigint::BigUint`] has no fixed maximum.
///
/// # Examples
///
/// ```
/// assert_eq!([0_u32, 1, 2, 4, 8].map(xsf::factorial), [1, 1, 2, 24, 40_320]);
/// ```
///
/// # See also
/// - [`factorial_checked`]: factorial with overflow checking
/// - [`multifactorial`]: multifactorial $n!_{(k)}$
#[inline]
pub fn factorial<N: Unsigned + Clone + PartialOrd>(n: N) -> N {
    multifactorial(n, N::one())
}

/// Factorial $n!$ with overflow checking
///
/// # Types
/// - `N`: An unsigned integer, including [`num_bigint::BigUint`].
///
/// # Examples
///
/// ```
/// assert_eq!(xsf::factorial_checked(12_u32), Some(479_001_600));
/// assert_eq!(xsf::factorial_checked(13_u32), None);
/// ```
///
/// # See also
/// - [`factorial`]: unchecked factorial
/// - [`multifactorial_checked`]: multifactorial with overflow checking
#[inline]
pub fn factorial_checked<N: Unsigned + Clone + PartialOrd + CheckedMul>(n: N) -> Option<N> {
    multifactorial_checked(n, N::one())
}

/// Superfactorial $\mathrm{sf}(n) = \prod_{k=1}^n k!$ ([OEIS A000178](https://oeis.org/A000178))
///
/// The empty product is $\mathrm{sf}(0) = 1$.
///
/// # Maximum `n`
///
/// Anything larger than the maximum `n` for the given unsigned integer type will overflow.
///
/// | type     | `n <= _` |
/// |----------|---------:|
/// | [`u8`]   |        3 |
/// | [`u16`]  |        5 |
/// | [`u32`]  |        6 |
/// | [`u64`]  |        8 |
/// | [`u128`] |       11 |
///
/// [`usize`] follows the limit for its bit width. [`num_bigint::BigUint`] has no fixed maximum.
///
/// # See also
/// - [`factorial`]: factorial $n!$
#[inline]
#[allow(
    clippy::needless_pass_by_value,
    reason = "Keep the same-type public signature"
)]
pub fn superfactorial<N: Unsigned + Clone + PartialOrd>(n: N) -> N {
    let mut product = N::one();
    let mut factorial = N::one();
    let mut k = N::zero();
    while k < n {
        k = k + N::one();
        factorial = factorial * k.clone();
        product = product * factorial.clone();
    }
    product
}

/// Hyperfactorial $H(n) = \prod_{k=1}^n k^k$ ([OEIS A002109](https://oeis.org/A002109))
///
/// The empty product is $H(0) = 1$.
///
/// # Maximum `n`
///
/// Anything larger than the maximum `n` for the given unsigned integer type will overflow.
///
/// | type     | `n <= _` |
/// |----------|---------:|
/// | [`u8`]   |        3 |
/// | [`u16`]  |        4 |
/// | [`u32`]  |        5 |
/// | [`u64`]  |        7 |
/// | [`u128`] |        9 |
///
/// [`usize`] follows the limit for its bit width. [`num_bigint::BigUint`] has no fixed maximum.
///
/// # See also
/// - [`factorial`]: factorial $n!$
#[inline]
pub fn hyperfactorial<N: Unsigned + Clone + PartialOrd>(mut n: N) -> N {
    let mut product = N::one();
    while !n.is_zero() {
        let mut power = N::one();
        let mut exponent = n.clone();
        while !exponent.is_zero() {
            power = power * n.clone();
            exponent = exponent - N::one();
        }
        product = product * power;
        n = n - N::one();
    }
    product
}

/// Multifactorial $n!_{(k)}$ for positive $k$
///
/// Corresponds to [`scipy.special.factorialk(n, k, exact=True)`][factorialk].
///
/// [factorialk]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.factorialk.html
///
/// # Types
/// - `N`: An unsigned integer, including [`num_bigint::BigUint`].
///
/// # Panics
/// - If $k = 0$ and $n = 1$, as $1^\infty$ is indeterminate.
/// - If $k = 0$ and $n > 1$, as $n^\infty$ is divergent.
///
/// # See also
/// - [`multifactorial_checked`]: multifactorial with overflow checking
/// - [`factorial`]: factorial $n!$, the special case $k = 1$
#[doc(alias = "factorialk", alias = "factorial2")]
#[inline]
pub fn multifactorial<N: Unsigned + Clone + PartialOrd>(n: N, k: N) -> N {
    if k.is_zero() {
        if n.is_zero() {
            n
        } else if n.is_one() {
            panic!("1^∞ is indeterminate");
        } else {
            panic!("n^∞ is divergent for n>1");
        }
    } else if n <= k {
        if n.is_zero() { N::one() } else { n }
    } else {
        let (mut out, mut val) = (n.clone(), n);
        while val > k {
            val = val - k.clone();
            out = out * val.clone();
        }
        out
    }
}

/// Multifactorial $n!_{(k)}$ for positive $k$ with overflow checking
///
/// Corresponds to [`scipy.special.factorialk(n, k, exact=True)`][factorialk].
///
/// [factorialk]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.factorialk.html
///
/// # Types
/// - `N`: An unsigned integer, including [`num_bigint::BigUint`].
///
/// # See also
/// - [`multifactorial`]: unchecked multifactorial
/// - [`factorial_checked`]: factorial $n!$ with overflow checking
#[doc(alias = "factorialk_checked", alias = "factorial2_checked")]
#[inline]
pub fn multifactorial_checked<N: Unsigned + Clone + PartialOrd + CheckedMul>(
    n: N,
    k: N,
) -> Option<N> {
    if k.is_zero() {
        n.is_zero().then_some(n)
    } else if n <= k {
        Some(if n.is_zero() { N::one() } else { n })
    } else {
        let (mut out, mut val) = (n.clone(), n);
        while val > k {
            val = val - k.clone();
            out = out.checked_mul(&val)?;
        }
        Some(out)
    }
}
