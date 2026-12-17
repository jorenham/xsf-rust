use core::{iter, ops::Sub};

use num_traits::{One, Zero};

/// $k$-permutations of $n$ things, $_nP_k$
///
/// Permutations of $n$ things taken $k$ at a time, also known as "partial permutations".
/// It can be written in terms of the falling factorial, but unlike
/// [`xsf::pow_falling`](crate::pow_falling), this function computes the result exactly for integer
/// types.
///
/// Corresponds to [`scipy.special.perm(n, k, exact=True)`][perm].
///
/// [perm]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.perm.html
///
/// # Definition
///
/// $$ _nP_k = n(n-1)(n-2) \cdots (n-k+1) $$
///
/// where $_nP_0 = 1$ [^DLMF].
///
/// # Types
/// - `N`: A numeric type supporting multiplication and subtraction, including
///   [`num_bigint::BigUint`] and [`num_bigint::BigInt`].
///
/// # Returns
/// The number of $k$-permutations of $n$, which is 0 if $n$ is a non-negative integer below $k$
/// (unless a partial product overflows)
///
/// # Panics
/// - For an integer `N`, in debug builds, if a factor or partial product overflows (release builds
///   wrap around).
///
/// # See also
/// - [`comb`](crate::comb): $k$-combinations of $n$ things, $_nC_k$
/// - [`factorial`](crate::factorial): factorial $n!$, the special case $k = n$
/// - [`pow_falling`](crate::pow_falling): falling factorial power function
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/26.1.E1>.
#[inline]
pub fn perm<N: One + Zero + Sub<Output = N> + Clone>(n: N, k: u32) -> N {
    // n, n - 1, ..., up to a zero factor, past which `j - 1` could underflow
    let factors = iter::successors(Some(n), |j| (!j.is_zero()).then(|| j.clone() - N::one()));
    // (`0..k` first, so that `zip` stops before computing another factor)
    (0..k).zip(factors).fold(N::one(), |p, (_, j)| p * j)
}
