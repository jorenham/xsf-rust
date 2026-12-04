use num_traits::{CheckedMul, Unsigned};

/// $k$-combinations of $n$ things, $_nC_k$
///
/// This is often expressed as "$n$ choose $k$".
///
/// Pure rust implementation of [`scipy.special.comb(n, k, exact=True)`][comb].
///
/// [comb]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.comb.html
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

/// The greatest common divisor, by Euclid's algorithm
fn gcd<N: Unsigned + Clone>(mut a: N, mut b: N) -> N {
    while !b.is_zero() {
        (a, b) = (b.clone(), a % b);
    }
    a
}

/// $k$-combinations of $n$ things with replacement
///
/// Because this (also) counts the number of multisets of size $k$ drawn from an $n$-element set, it
/// is also known as the *multiset coefficient*, and sometimes expressed as "$n$ multichoose $k$".
///
/// It is equivalent to [`comb(n + k - 1, k)`](comb).
///
/// Pure rust implementation of [`scipy.special.comb(n, k, exact=True, repetition=True)`][comb].
///
/// [comb]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.comb.html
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
/// $$ C_n = \frac{1}{n+1}\binom{2n}{n} $$
///
/// See [OEIS A000108](https://oeis.org/A000108).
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
