use core::mem;

use num_bigint::BigUint;
use num_traits::Unsigned;

pub trait Stirling2Output: crate::sealed::Sealed {
    fn stirling2(n: u32, k: u32) -> Self;
}

macro_rules! impl_stirling2_exact {
    ($($T:ty),*) => {$(
        impl Stirling2Output for $T {
            #[inline]
            fn stirling2(n: u32, k: u32) -> Self {
                stirling2_exact(n, k, |n| {
                    let shift = (u128::BITS + 1).checked_sub(n).unwrap();
                    Self::try_from(u128::MAX >> shift).ok().unwrap()
                }, |factor, cell, prev| {
                    factor.checked_mul(cell)
                        .and_then(|product| product.checked_add(*prev))
                        .expect("stirling2 overflow")
                })
            }
        }
    )*};
}

impl_stirling2_exact!(u8, u16, u32, u64, u128, usize);

impl Stirling2Output for BigUint {
    #[inline]
    fn stirling2(n: u32, k: u32) -> Self {
        stirling2_exact(
            n,
            k,
            |n| (Self::ONE << (n - 1)) - Self::ONE,
            |factor, cell, prev| factor * cell + prev,
        )
    }
}

impl Stirling2Output for f64 {
    // Dynamic programming for n <= 219 (n <= 50 in SciPy), and else the asymptotic approximation of
    // N. M. Temme, "Asymptotic estimates of Stirling numbers", Studies in Applied Mathematics,
    // 89(3):233-243, 1993 (relative error ~1e-6, worse for k close to n).
    #[inline]
    fn stirling2(n: u32, k: u32) -> Self {
        crate::xsf::stirling2_float(n.into(), k.into())
    }
}

/// Stirling number of the second kind $S(n,k)$
///
/// Stirling numbers of the second kind count the number of ways to partition a set with $n$
/// elements into $k$ non-empty subsets.
///
/// For an unsigned integer `T`, this corresponds to [`scipy.special.stirling2(n, k,
/// exact=True)`][stirling2], and for `T = f64` to [`scipy.special.stirling2(n, k,
/// exact=False)`][stirling2].
///
/// [stirling2]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.stirling2.html
///
/// # Definition
///
/// $$ S(n,k) = \frac{1}{k!} \sum_{j=0}^k (-1)^{k-j} {k \choose j} j^n $$
///
/// where $n, k \ge 0$ [^DLMF].
///
/// # Examples
///
/// ```
/// use xsf::stirling2;
///
/// assert_eq!(stirling2::<u64>(10, 3), 9_330);
/// assert_eq!(stirling2::<u64>(10, 0), 0);
/// assert_eq!(stirling2::<u64>(9, 3), 3_025);
///
/// // won't fit in u64
/// assert_eq!(stirling2::<u128>(42, 4), 805_932_309_912_663_709_372_025);
///
/// // won't fit in u128
/// assert_eq!(stirling2::<f64>(50, 10), 2.615_471_651_586_288e43);
/// ```
///
/// # Types
/// - `T`: An unsigned integer (including [`num_bigint::BigUint`]) or `f64`.
///
/// # See also
/// - [`stirling1`](crate::stirling1): Stirling number of the first kind $s(n,k)$
/// - [`comb`](crate::comb): $k$-combinations of $n$ things, $_nC_k$
/// - [`perm`](crate::perm): $k$-permutations of $n$ things, $_nP_k$
///
/// # Panics
/// - For an integer `T`, this function will panic if the result does not fit in type `T`.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/26.8.E6>.
#[must_use]
#[inline]
pub fn stirling2<T: Stirling2Output>(n: u32, k: u32) -> T {
    T::stirling2(n, k)
}

#[inline]
fn stirling2_exact<T: Unsigned + Clone + TryFrom<u128>>(
    n: u32,
    k: u32,
    two_blocks: impl FnOnce(u32) -> T,
    update: impl Fn(T, T, &T) -> T,
) -> T {
    if n == k || (n > 0 && k == 1) {
        return T::one();
    } else if n < k || k == 0 {
        return T::zero();
    } else if k == 2 {
        // S(n, 2) = 2^(n-1) - 1
        return two_blocks(n);
    } else if n == k + 1 {
        // S(n, n-1) = C(n, 2) = n(n-1)/2
        return T::try_from(u128::from(n) * (u128::from(n) - 1) / 2)
            .ok()
            .unwrap();
    }

    let deficit = (n - k) as usize;
    let k = k as usize;
    let mut n_row = vec![T::one(); k];
    for i in 2..n as usize {
        // S(i + 1, j + 1) can contribute to S(n, k) only if i - j <= n - k.
        for j in (i.saturating_sub(deficit).max(1)..i.min(k)).rev() {
            let factor = T::try_from((j + 1) as u128).ok().unwrap();
            let cell = mem::replace(&mut n_row[j], T::zero());
            n_row[j] = update(factor, cell, &n_row[j - 1]);
        }
    }
    n_row.pop().unwrap()
}
