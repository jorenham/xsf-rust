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
