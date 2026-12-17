/// Nearest integer to $x$, with ties to even
///
/// Corresponds to [`scipy.special.round`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.round.html
///
/// # Definition
///
/// The integer $n$ with $\abs{x - n} < 1/2$, or the even $n$ with $\abs{x - n} = 1/2$.
///
/// - Returns `-0.0` for $-1/2 \le x < 0$.
///
/// # See also
/// - [`f64::round_ties_even`]: the same rounding in the standard library
#[doc(alias = "round_even")]
#[must_use]
#[inline]
pub fn round(x: f64) -> f64 {
    x.round_ties_even()
}
