use num_bigint::{BigInt, BigUint, Sign};
use num_traits::{One, Zero};

/// Return types supported by [`stirling1`].
pub trait Stirling1Output: crate::sealed::Sealed {
    /// Returns the signed Stirling number of the first kind (see [`stirling1`]).
    fn stirling1(n: u32, k: u32) -> Self;
}

macro_rules! impl_stirling1_exact {
    ($($t:ty),*) => {$(
        impl Stirling1Output for $t {
            #[inline]
            fn stirling1(n: u32, k: u32) -> Self {
                stirling1_impl::<u128>(n, k)
                    .and_then(|value| {
                        if stirling1_is_negative(n, k) {
                            // Convert one less than the magnitude to allow the signed minimum.
                            Self::try_from(value - 1).ok().map(|value| -value - 1)
                        } else {
                            Self::try_from(value).ok()
                        }
                    })
                    .expect("stirling1 result does not fit in the output type")
            }
        }
    )*};
}

impl_stirling1_exact!(i8, i16, i32, i64, i128, isize);

impl Stirling1Output for BigInt {
    #[inline]
    fn stirling1(n: u32, k: u32) -> Self {
        let value = stirling1_impl::<BigUint>(n, k).unwrap();
        let sign = if stirling1_is_negative(n, k) {
            Sign::Minus
        } else {
            Sign::Plus
        };
        Self::from_biguint(sign, value)
    }
}

impl Stirling1Output for f64 {
    #[inline]
    fn stirling1(n: u32, k: u32) -> Self {
        let value = stirling1_impl::<Self>(n, k).unwrap_or(Self::INFINITY);
        if stirling1_is_negative(n, k) {
            -value
        } else {
            value
        }
    }
}

/// Stirling number of the first kind $s(n,k)$.
///
/// $|s(n,k)|$ counts the permutations of $n$ elements with $k$ cycles, and
/// $s(n,k) = (-1)^{n-k} |s(n,k)|$ (see <https://dlmf.nist.gov/26.8>).
///
/// # Types
/// - `T`: A signed integer (including [`num_bigint::BigInt`]) for an exact result, or
///   `f64`, which returns signed infinity on overflow.
///
/// # Panics
/// Panics if the result does not fit in the signed integer type `T`.
///
/// # See also
/// - [`stirling2`](crate::stirling2): Stirling number of the second kind $S(n,k)$
#[must_use]
#[inline]
pub fn stirling1<T: Stirling1Output>(n: u32, k: u32) -> T {
    T::stirling1(n, k)
}

fn stirling1_is_negative(n: u32, k: u32) -> bool {
    k != 0 && k < n && (n - k) % 2 == 1
}

trait Stirling1Value: Clone + From<u32> + One + Zero {
    const OVERFLOW_EXP: Option<u32>;

    fn try_add(&self, rhs: &Self) -> Option<Self>;
    fn try_mul(&self, rhs: &Self) -> Option<Self>;
    fn try_mul_factor(self, factor: u32) -> Option<Self>;
    fn try_mul_ratio(self, numerator: u32, denominator: u32) -> Option<Self>;
}

impl Stirling1Value for u128 {
    // The guard rejects magnitudes of at least 2^128, so it admits the magnitude of i128::MIN.
    const OVERFLOW_EXP: Option<u32> = Some(Self::BITS);

    fn try_add(&self, rhs: &Self) -> Option<Self> {
        self.checked_add(*rhs)
    }

    fn try_mul(&self, rhs: &Self) -> Option<Self> {
        self.checked_mul(*rhs)
    }

    fn try_mul_factor(self, factor: u32) -> Option<Self> {
        self.checked_mul(Self::from(factor))
    }

    fn try_mul_ratio(self, numerator: u32, denominator: u32) -> Option<Self> {
        // The undivided product is at most a term of the final sum, or 4 C(n, 4) < 2^126 for d = 2.
        Some(self.checked_mul(Self::from(numerator))? / Self::from(denominator))
    }
}

impl Stirling1Value for BigUint {
    const OVERFLOW_EXP: Option<u32> = None;

    fn try_add(&self, rhs: &Self) -> Option<Self> {
        Some(self + rhs)
    }

    fn try_mul(&self, rhs: &Self) -> Option<Self> {
        Some(self * rhs)
    }

    fn try_mul_factor(self, factor: u32) -> Option<Self> {
        Some(self * factor)
    }

    fn try_mul_ratio(self, numerator: u32, denominator: u32) -> Option<Self> {
        Some(self * numerator / denominator)
    }
}

impl Stirling1Value for f64 {
    const OVERFLOW_EXP: Option<u32> = Some(Self::MAX_EXP as u32);

    fn try_add(&self, rhs: &Self) -> Option<Self> {
        Some(*self + *rhs)
    }

    fn try_mul(&self, rhs: &Self) -> Option<Self> {
        Some(*self * *rhs)
    }

    fn try_mul_factor(self, factor: u32) -> Option<Self> {
        Some(self * Self::from(factor))
    }

    fn try_mul_ratio(self, numerator: u32, denominator: u32) -> Option<Self> {
        Some(self * (Self::from(numerator) / Self::from(denominator)))
    }
}

fn stirling1_impl<T: Stirling1Value>(n: u32, k: u32) -> Option<T> {
    if k == n {
        return Some(T::one());
    }
    if k == 0 || k > n {
        return Some(T::zero());
    }
    let d = n - k;
    if d == 1 {
        // Divide the even factor of n * (n - 1) before multiplying.
        return T::from(n / 2).try_mul_factor(n - 1 + n % 2);
    }

    // c(n, k) >= k * ... * (n - 1). The last min(d, n / 2) factors are at least n / 2.
    let half = n / 2;
    if T::OVERFLOW_EXP
        .is_some_and(|exp| u64::from(d.min(half)) * u64::from(half.ilog2()) >= u64::from(exp))
    {
        return None;
    }

    // At deficit i, row[j] counts permutations of i + j elements with j cycles
    // and no fixed points. Removing one element shortens its cycle or removes a 2-cycle.
    let width = d.min(k);
    let mut row = vec![T::zero(); width as usize + 1];
    row[1] = T::one();
    for i in 2..=d {
        for j in (1..=i.min(width)).rev() {
            let idx = j as usize;
            row[idx] = row[idx].try_add(&row[idx - 1])?.try_mul_factor(i + j - 1)?;
        }
    }

    // Choose the moved elements, walking binomial coefficients from d+width down to d+1.
    let m = d + width;
    let mut choose =
        (1..=m.min(n - m)).try_fold(T::one(), |value, j| value.try_mul_ratio(n - j + 1, j))?;
    let mut sum = choose.try_mul(&row[width as usize])?;
    for j in (1..width).rev() {
        let m = d + j;
        choose = choose.try_mul_ratio(m + 1, n - m)?;
        sum = sum.try_add(&choose.try_mul(&row[j as usize])?)?;
    }
    Some(sum)
}
