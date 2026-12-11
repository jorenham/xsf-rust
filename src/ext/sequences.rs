use num_traits::{NumAssignRef, Unsigned};

/// Bell number $B_n$
///
/// Counts the partitions of an $n$-element set.
///
/// # Definition
///
/// $$ B_n = \sum_{k=0}^n S(n,k) $$
///
/// See [OEIS A000110](https://oeis.org/A000110).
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
#[inline]
pub fn bell<N: Unsigned + Clone + PartialOrd + NumAssignRef>(mut n: N) -> N {
    let mut row = Vec::new();
    let mut last = N::one();
    while !n.is_zero() {
        // Start each row with the previous row's last value, then take prefix sums.
        for cell in &mut row {
            *cell += &last;
            core::mem::swap(cell, &mut last);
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
/// See [OEIS A000041](https://oeis.org/A000041).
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
/// See [OEIS A000045](https://oeis.org/A000045).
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
/// See [OEIS A000032](https://oeis.org/A000032).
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
/// $$ \mathrm{BB}(1) = 1, \quad \mathrm{BB}(2) = 6, \quad \mathrm{BB}(3) = 21, \quad
///    \mathrm{BB}(4) = 107, \quad \mathrm{BB}(5) = 47\\,176\\,870 $$
///
/// where $\mathrm{BB}(n)$ is the maximum number of steps of a halting 2-symbol Turing machine with
/// $n$ non-halting states, started on a blank tape.
///
/// - $\mathrm{BB}(0) = 0$: with no states, the machine starts in the halt state.
/// - Saturates at [`u64::MAX`] for $n \ge 6$.
///
/// See [bbchallenge](https://bbchallenge.org) and [OEIS A060843](https://oeis.org/A060843).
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
