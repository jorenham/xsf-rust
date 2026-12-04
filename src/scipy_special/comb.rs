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
        val = if let Some(p) = val.checked_mul(&m) {
            p / j.clone()
        } else {
            // `val m` is a multiple of `j`, so `j / g` divides `m`, as it is coprime to `val / g`;
            // both factors are at most the result
            let g = gcd(val.clone(), j.clone());
            val / g.clone() * (m.clone() / (j.clone() / g))
        };
        j = j + N::one();
        m = m - N::one();
    }
    val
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
