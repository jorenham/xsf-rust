use core::mem;
use num_bigint::BigInt;
#[cfg(feature = "num-rational")]
use num_rational::Ratio;
use num_traits::{NumAssignRef, Unsigned};

/// Exact Bernoulli number $B_n$
///
/// # Definition
///
/// $$ \frac{t}{e^t - 1} = \sum_{n=0}^\infty B_n \frac{t^n}{n!} $$
///
/// where $|t| < 2\pi$ [^DLMF].
///
/// - $B_0 = 1$ and $B_1 = -1/2$.
/// - $B_n = 0$ for odd $n > 1$.
///
/// # See also
/// - [`bernoulli`](crate::bernoulli): the first $N$ Bernoulli numbers as `f64`
/// - [`euler_exact`]: exact Euler number $E_n$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/24.2.E1>.
#[cfg(feature = "num-rational")]
#[must_use]
pub fn bernoulli_exact(n: usize) -> Ratio<BigInt> {
    match n {
        0 => Ratio::from_integer(BigInt::ONE),
        1 => Ratio::new(-BigInt::ONE, 2.into()),
        _ if n % 2 == 1 => Ratio::from_integer(BigInt::ZERO),
        _ => {
            // DLMF 4.19.3: B_n = (-1)^(n/2-1) n T_{n-1} / (2^n (2^n - 1)).
            let power = BigInt::ONE << n;
            Ratio::new(signed_zigzag(n - 1) * n, (power - 1) << n)
        },
    }
}

/// Exact Euler number $E_n$
///
/// # Definition
///
/// $$ \frac{1}{\cosh t} = \sum_{n=0}^\infty E_n \frac{t^n}{n!} $$
///
/// where $|t| < \pi/2$ [^DLMF].
///
/// - $E_0 = 1$ and $E_2 = -1$.
/// - $E_n = 0$ for odd $n$.
///
/// # See also
/// - [`euler`](crate::euler): the first $N$ Euler numbers as `f64`
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/24.2.E6>.
#[must_use]
pub fn euler_exact(n: usize) -> BigInt {
    if n % 2 == 1 {
        BigInt::ZERO
    } else {
        signed_zigzag(n)
    }
}

/// Seidel's triangle gives secant numbers for even n and tangent numbers for odd n. Each row
/// consists of the previous row's partial sums in reverse reading order.
fn signed_zigzag(n: usize) -> BigInt {
    let mut row = Vec::with_capacity(n);
    let mut last = BigInt::ONE;
    for _ in 0..n {
        row.push(last);
        row.reverse();
        last = BigInt::ZERO;
        for cell in &mut row {
            *cell += &last;
            mem::swap(cell, &mut last);
        }
    }
    if (n / 2).is_multiple_of(2) {
        last
    } else {
        -last
    }
}

/// Bell number $B_n$
///
/// Counts the partitions of an $n$-element set.
///
/// # Definition
///
/// $$ B_n = \sum_{k=0}^n S(n,k) $$
///
/// where $S(n,k)$ is the Stirling number of the second kind [^DLMF].
///
/// # Maximum `n`
///
/// Anything larger than the maximum `n` for the given unsigned integer type will overflow.
///
/// | type     | `n <= _` |
/// |----------|---------:|
/// | [`u8`]   |        6 |
/// | [`u16`]  |        9 |
/// | [`u32`]  |       15 |
/// | [`u64`]  |       25 |
/// | [`u128`] |       42 |
///
/// [`num_bigint::BigUint`] has no fixed maximum.
///
/// # See also
/// - [`stirling2`](crate::stirling2): Stirling number of the second kind $S(n,k)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/26.7.E2>.
#[inline]
pub fn bell<N: Unsigned + Clone + PartialOrd + NumAssignRef>(mut n: N) -> N {
    let mut row = Vec::new();
    let mut last = N::one();
    while !n.is_zero() {
        // Start each row with the previous row's last value, then take prefix sums.
        for cell in &mut row {
            *cell += &last;
            mem::swap(cell, &mut last);
        }
        row.push(last.clone());
        n -= N::one();
    }
    last
}

/// Integer partition function $p(n)$
///
/// Counts the unordered sums of positive integers that equal $n$.
///
/// # Definition
///
/// $$ \sum_{n\ge 0} p(n) x^n = \prod_{k\ge 1} \frac{1}{1-x^k} $$
///
/// where $|x| < 1$ [^DLMF].
///
/// # Maximum `n`
///
/// Anything larger than the maximum `n` for the given unsigned integer type will overflow.
///
/// | type     | `n <= _` |
/// |----------|---------:|
/// | [`u8`]   |       16 |
/// | [`u16`]  |       43 |
/// | [`u32`]  |      127 |
/// | [`u64`]  |      416 |
/// | [`u128`] |     1458 |
///
/// [`num_bigint::BigUint`] has no fixed maximum.
///
/// # See also
/// - [`bell`]: number of set partitions
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/27.14.E2> and
///   <https://dlmf.nist.gov/27.14.E3>.
#[doc(alias = "npartitions")]
#[inline]
pub fn partition<N: Unsigned + Clone + PartialOrd>(mut n: N) -> N {
    let mut values = Vec::new();
    let mut value = N::one();
    while !n.is_zero() {
        values.push(value);
        let m = values.len();
        let term = |offset| {
            m.checked_sub(offset)
                .map_or_else(N::zero, |i| values[i].clone())
        };
        value = N::zero();
        for k in (1..).step_by(2) {
            let lower = k * (3 * k - 1) / 2;
            if lower > m {
                break;
            }
            // Pair each positive term with the following negative term from the same
            // pentagonal sequence. Each difference is nonnegative.
            let next_lower = lower + 3 * k + 1;
            value = value + (term(lower) - term(next_lower));
            value = value + (term(lower + k) - term(next_lower + k + 1));
        }
        n = n - N::one();
    }
    value
}

/// Fibonacci number $F_n$
///
/// # Definition
///
/// $$ F_0 = 0, \quad F_1 = 1, \quad F_{n+2} = F_{n+1} + F_n $$
///
/// where $n \ge 0$ [^DLMF].
///
/// # Maximum `n`
///
/// Anything larger than the maximum `n` for the given unsigned integer type will overflow.
///
/// | type     | `n <= _` |
/// |----------|---------:|
/// | [`u8`]   |       13 |
/// | [`u16`]  |       24 |
/// | [`u32`]  |       47 |
/// | [`u64`]  |       93 |
/// | [`u128`] |      186 |
///
/// [`num_bigint::BigUint`] has no fixed maximum.
///
/// # See also
/// - [`lucas`]: Lucas number $L_n$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/26.11.E5>.
#[inline]
pub fn fibonacci<N: Unsigned + Clone + PartialOrd>(n: N) -> N {
    if n.is_zero() { n } else { fibonacci_pair(n).0 }
}

/// Lucas number $L_n$
///
/// # Definition
///
/// $$ L_0 = 2, \quad L_1 = 1, \quad L_{n+2} = L_{n+1} + L_n $$
///
/// where $n \ge 0$ [^DLMF].
///
/// # Maximum `n`
///
/// Anything larger than the maximum `n` for the given unsigned integer type will overflow.
///
/// | type     | `n <= _` |
/// |----------|---------:|
/// | [`u8`]   |       11 |
/// | [`u16`]  |       23 |
/// | [`u32`]  |       46 |
/// | [`u64`]  |       92 |
/// | [`u128`] |      184 |
///
/// [`num_bigint::BigUint`] has no fixed maximum.
///
/// # See also
/// - [`fibonacci`]: Fibonacci number $F_n$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/24.15#iv>.
#[inline]
pub fn lucas<N: Unsigned + Clone + PartialOrd>(n: N) -> N {
    if n.is_zero() {
        N::one() + N::one()
    } else {
        let (f, previous) = fibonacci_pair(n);
        f + previous.clone() + previous
    }
}

/// `(F_n, F_{n-1})` for `n >= 1` so that the pair fits whenever F_n does.
fn fibonacci_pair<N: Unsigned + Clone>(n: N) -> (N, N) {
    if n.is_one() {
        return (N::one(), N::zero());
    }

    let two = N::one() + N::one();
    let (f, previous) = fibonacci_pair(n.clone() / two.clone());
    let even = f.clone() * (f.clone() + previous.clone() + previous.clone());
    let before_even = f.clone() * f + previous.clone() * previous;
    if (n % two).is_zero() {
        (even, before_even)
    } else {
        (even.clone() + before_even, even)
    }
}

/// Busy beaver function $\mathrm{BB}(n)$
///
/// # Definition
///
/// $$ \mathrm{BB}(n) = \max \lbrace s(M) : M \in \mathcal{T}_n \text{ halts} \rbrace $$
///
/// where $\mathcal{T}_n$ is the set of 2-symbol Turing machines with $n$ non-halting states, and
/// $s(M)$ is the number of steps $M$ takes on a blank tape [^OEIS].
///
/// - $\mathrm{BB}(0) = 0$: with no states, the machine starts in the halt state.
/// - Saturates at [`u64::MAX`].
///
/// [^OEIS]: The On-Line Encyclopedia of Integer Sequences, <https://oeis.org/A060843>. See also
///   <https://bbchallenge.org>.
#[must_use]
#[inline]
pub const fn busy_beaver(n: u32) -> u64 {
    const BB: [u64; 6] = [0, 1, 6, 21, 107, 47_176_870];
    if n < BB.len() as u32 {
        BB[n as usize]
    } else {
        u64::MAX
    }
}
