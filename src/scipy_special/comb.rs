use num_traits::{CheckedMul, Unsigned};

use crate::utils::gcd;

/// $k$-combinations of $n$ things, $_nC_k$
///
/// This is often expressed as "$n$ choose $k$".
///
/// Corresponds to [`scipy.special.comb(n, k, exact=True)`][comb].
///
/// [comb]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.comb.html
///
/// # Definition
///
/// $$ _nC_k = {n \choose k} = \frac{n!}{k! \\, (n-k)!} $$
///
/// where $0 \le k \le n$, and $_nC_k = 0$ for $k > n$ [^DLMF].
///
/// # Types
/// - `N`: An unsigned integer, including [`num_bigint::BigUint`].
///
/// # Panics
/// - In debug builds, if the result does not fit in `N` (release builds wrap around).
///
/// # See also
/// - [`comb_rep`]: choosing with replacement
/// - [`perm`](crate::perm): $k$-permutations of $n$, $_nP_k$
/// - [`binom`](crate::binom): the binomial coefficient as a floating point function
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/26.3.E1> and
///   <https://dlmf.nist.gov/26.3.E2>.
#[inline]
pub fn comb<N: Unsigned + Clone + Ord + CheckedMul>(n: N, k: N) -> N {
    if n < k {
        N::zero()
    } else {
        let complement = n.clone() - k.clone();
        choose(n, &k.min(complement))
    }
}

/// `C(n, k)`, as the product of `(n + 1 - j) / j` for `j = 1, ..., k`
///
/// This only overflows if the result does.
fn choose<N: Unsigned + Clone + PartialOrd + CheckedMul>(mut m: N, k: &N) -> N {
    // manual unrolling because fold and range require the `std::iter::Step` nightly trait
    let (mut val, mut j) = (N::one(), N::one());
    while j <= *k {
        val = mul_div_exact(val, &m, &j);
        j = j + N::one();
        m = m - N::one();
    }
    val
}

/// `value * factor / divisor` for an exact division, without overflowing if the result fits.
fn mul_div_exact<N: Unsigned + Clone + CheckedMul>(value: N, factor: &N, divisor: &N) -> N {
    if let Some(product) = value.checked_mul(factor) {
        product / divisor.clone()
    } else {
        // After cancelling gcd(value, divisor), the remaining divisor divides factor.
        let g = gcd(value.clone(), divisor.clone());
        value / g.clone() * (factor.clone() / (divisor.clone() / g))
    }
}

/// $k$-combinations of $n$ things with replacement
///
/// Because this (also) counts the number of multisets of size $k$ drawn from an $n$-element set, it
/// is also known as the *multiset coefficient*, and sometimes expressed as "$n$ multichoose $k$".
///
/// Corresponds to [`scipy.special.comb(n, k, exact=True, repetition=True)`][comb].
///
/// [comb]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.comb.html
///
/// # Definition
///
/// $$ \left(\\!\\!{n \choose k}\\!\\!\right) = {n + k - 1 \choose k} $$
///
/// where ${n \choose k}$ is [`comb`].
///
/// - Returns 1 if $n = k = 0$.
///
/// # Types
/// - `N`: An unsigned integer, including [`num_bigint::BigUint`].
///
/// # Panics
/// - In debug builds, if the result does not fit in `N` (release builds wrap around).
///
/// # See also
/// - [`comb`]: $k$-combinations of $n$ without replacement
/// - [`perm`](crate::perm): $k$-permutations of $n$, $_nP_k$
/// - [`binom`](crate::binom): the binomial coefficient as a floating point function
#[inline]
#[doc(alias = "multiset")]
#[doc(alias = "multichoose")]
pub fn comb_rep<N: Unsigned + Clone + Ord + CheckedMul>(n: N, k: N) -> N {
    if n == N::zero() {
        if k == n { N::one() } else { N::zero() }
    } else {
        let n = n - N::one();
        choose(n.clone() + k.clone(), &k.min(n))
    }
}

/// Catalan number $C_n$
///
/// # Definition
///
/// $$ C_n = \frac{1}{n+1}{2n \choose n} $$
///
/// where $n \ge 0$ [^DLMF].
///
/// # Maximum `n`
///
/// Anything larger than the maximum `n` for the given unsigned integer type will overflow.
///
/// | type     | `n <= _` |
/// |----------|---------:|
/// | [`u8`]   |        6 |
/// | [`u16`]  |       11 |
/// | [`u32`]  |       19 |
/// | [`u64`]  |       36 |
/// | [`u128`] |       69 |
///
/// [`num_bigint::BigUint`] has no fixed maximum.
///
/// # See also
/// - [`comb`]: binomial coefficient
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/26.5.E1>.
#[allow(
    clippy::needless_pass_by_value,
    reason = "Keep the same-type public signature"
)]
#[inline]
pub fn catalan<N: Unsigned + Clone + Ord + CheckedMul>(n: N) -> N {
    let two = N::one() + N::one();
    let (mut k, mut value) = (N::one(), N::one());
    // C_k = C_{k-1} 2 (2k - 1) / (k + 1)
    while k < n {
        k = k + N::one();
        let factor = two.clone() * (k.clone() + k.clone() - N::one());
        value = mul_div_exact(value, &factor, &(k.clone() + N::one()));
    }
    value
}
