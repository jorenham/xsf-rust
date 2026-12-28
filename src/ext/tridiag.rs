//! Eigenvalues of a real symmetric tridiagonal matrix `T`, given its diagonal `d` and off-diagonal
//! `e` (`e.len() + 1 == d.len()`)
//!
//! Like in LAPACK, `T` is first split into unreduced blocks, which are then scaled separately.

use core::iter::once;
use core::ops::Range;

use crate::consts::EPSILON_SQ;
use crate::xsf::cephes::dd_real::{frexp_f64, ldexp_f64};

/// Maximum number of QL iterations per eigenvalue, like in EISPACK's `tql1`
const MAX_ITER: usize = 30;

/// The largest magnitude of the entries
fn max_abs(d: &[f64], e: &[f64]) -> f64 {
    d.iter().chain(e).fold(0.0, |m, x| x.abs().max(m))
}

/// The diagonal and off-diagonal of the block `b` of `T`
fn block<'a>(d: &'a [f64], e: &'a [f64], b: &Range<usize>) -> (&'a [f64], &'a [f64]) {
    (&d[b.clone()], &e[b.start..b.end - 1])
}

/// The ranges of the unreduced blocks of `T`
///
/// Like in LAPACK's `dsteqr`, it is split where `|e_i| <= eps sqrt(|d_i| |d_{i + 1}|)`, which is
/// relative, so that the small eigenvalues of graded matrices stay accurate.
fn blocks(d: &[f64], e: &[f64]) -> Vec<Range<usize>> {
    let mut parts = Vec::new();
    let mut start = 0;
    for (i, ei) in e.iter().enumerate() {
        if ei.abs() <= f64::EPSILON * d[i].abs().sqrt() * d[i + 1].abs().sqrt() {
            parts.push(start..i + 1);
            start = i + 1;
        }
    }
    parts.push(start..d.len());
    parts
}

/// `d` and `e` scaled by `2^-k`, and `k`, so that their largest magnitude is in
/// `[2^-405, 2^509)`, as in LAPACK's `dsteqr`
///
/// This avoids over- and underflow, e.g. of `e^2`, without needlessly pushing small entries
/// towards underflow.
fn scaled(d: &[f64], e: &[f64]) -> (Vec<f64>, Vec<f64>, i32) {
    let (_, m) = frexp_f64(max_abs(d, e));
    let k = m - m.clamp(-404, 509);
    let scale = |x: &[f64]| x.iter().map(|&xi| ldexp_f64(xi, -k)).collect();
    (scale(d), scale(e), k)
}

/// The eigenvalues of an unreduced block scaled by `2^-k`, unsorted, and `k`, by the implicit QL
/// method with Wilkinson shifts (EISPACK's `tql1`, LAPACK's `dsteqr`), or `None` if it doesn't
/// converge
fn ql(d: &[f64], e: &[f64]) -> Option<(Vec<f64>, i32)> {
    let n = d.len();
    let (mut d, e, k) = scaled(d, e);
    // `e[i]` couples `d[i]` and `d[i + 1]`, and `e[n - 1] = 0`
    let mut e: Vec<f64> = e.into_iter().chain(once(0.0)).collect();
    for l in 0..n {
        for iter in 0.. {
            // split off the block `l..=m` at the first negligible `e[m]`, relative like in
            // `blocks`, or if `e[m]^2` underflows (as in `dsteqr`)
            let m = (l..n - 1)
                .find(|&m| {
                    e[m] * e[m] <= EPSILON_SQ * d[m].abs() * d[m + 1].abs() + f64::MIN_POSITIVE
                })
                .unwrap_or(n - 1);
            if m == l {
                break;
            }
            if iter == MAX_ITER {
                return None;
            }

            // the Wilkinson shift is the eigenvalue of the top 2x2 block closest to `d[l]`
            let g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            let mut g = d[m] - d[l] + e[l] / (g + g.hypot(1.0).copysign(g));

            // chase the bulge up from `m` to `l` with Givens rotations
            let (mut s, mut c, mut p) = (1.0, 1.0, 0.0);
            let mut deflated = false;
            for i in (l..m).rev() {
                let f = s * e[i];
                let b = c * e[i];
                let r = f.hypot(g);
                e[i + 1] = r;
                if r == 0.0 {
                    // `e[i + 1]` underflowed, so restart on the split blocks
                    d[i + 1] -= p;
                    e[m] = 0.0;
                    deflated = true;
                    break;
                }
                s = f / r;
                c = g / r;
                let g1 = d[i + 1] - p;
                let r = (d[i] - g1) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g1 + p;
                g = c * r - b;
            }
            if !deflated {
                d[l] -= p;
                e[l] = g;
                e[m] = 0.0;
            }
        }
    }
    Some((d, k))
}

/// Whether all entries are finite, after checking that the sizes match
fn check(d: &[f64], e: &[f64]) -> bool {
    assert!(e.len() + 1 == d.len(), "invalid matrix size");
    d.iter().chain(e).all(|x| x.is_finite())
}

/// All eigenvalues in ascending order
///
/// They are NaN if an entry isn't finite, or if the QL iteration doesn't converge.
///
/// # Panics
/// - if `e.len() + 1 != d.len()`
pub(crate) fn eigvals(d: &[f64], e: &[f64]) -> Vec<f64> {
    let n = d.len();
    if !check(d, e) {
        return vec![f64::NAN; n];
    }
    let mut w = Vec::with_capacity(n);
    for b in blocks(d, e) {
        let (db, eb) = block(d, e, &b);
        let Some((wb, k)) = ql(db, eb) else {
            return vec![f64::NAN; n];
        };
        w.extend(wb.into_iter().map(|x| ldexp_f64(x, k)));
    }
    w.sort_by(f64::total_cmp);
    w
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::f64::consts::PI;

    const N: usize = 9;

    /// The second-difference matrix `tridiag(-1, 2, -1)` of size `N`
    ///
    /// Its eigenvalues are `2 - 2 cos(k pi / (N + 1))`.
    fn laplacian() -> ([f64; N], [f64; N - 1]) {
        ([2.0; N], [-1.0; N - 1])
    }

    #[test]
    fn test_eigvals_laplacian() {
        let (d, e) = laplacian();
        let actual = eigvals(&d, &e);
        for (k, lambda) in actual.into_iter().enumerate() {
            let expected = 2.0 - 2.0 * ((k + 1) as f64 * PI / (N + 1) as f64).cos();
            assert!((lambda - expected).abs() <= 1e-15, "{k}: {lambda} != {expected}");
        }
    }

    #[test]
    fn test_eigvals_legendre() {
        // Golub-Welsch: the roots `0, +-sqrt(3/5)` of the Legendre polynomial `P_3`
        let e = [1.0 / 3.0_f64.sqrt(), 2.0 / 15.0_f64.sqrt()];
        let r = (3.0_f64 / 5.0).sqrt();
        let actual = eigvals(&[0.0; 3], &e);
        for (x, y) in actual.iter().zip([-r, 0.0, r]) {
            assert!((x - y).abs() <= 2e-16, "{actual:?}");
        }
    }

    #[test]
    fn test_eigvals_diagonal() {
        // unsorted, and already split into 1x1 blocks
        assert_eq!(eigvals(&[3.0, 0.0, -1.0], &[0.0, 0.0]), [-1.0, 0.0, 3.0]);
        assert_eq!(eigvals(&[5.0], &[]), [5.0]);
    }

    /// `eigvals(d, e)` to within 2 ulp
    fn assert_eigvals(d: &[f64], e: &[f64], expected: &[f64]) {
        let actual = eigvals(d, e);
        for (a, b) in actual.iter().zip(expected) {
            assert!((a - b).abs() <= 2.0 * f64::EPSILON * b.abs(), "{actual:?}");
        }
    }

    #[test]
    fn test_eigvals_split() {
        // each block is scaled separately
        assert_eigvals(&[1e308, 1e-100], &[0.0], &[1e-100, 1e308]);
        assert_eigvals(&[1e308, 0.0, 0.0], &[0.0, 1e-100], &[-1e-100, 1e-100, 1e308]);
    }

    #[test]
    fn test_graded() {
        // `e_0` isn't negligible relative to `d_0`, with `det(T) = 1e-40`
        let (d, e) = ([2e-40, 1.0], [1e-20]);
        assert_eigvals(&d, &e, &[1e-40, 1.0]);
    }

    #[test]
    fn test_eigvals_unscaled() {
        // scaling to `[0.5, 1)` would underflow `e^2`, and deflate the `0` block
        assert_eigvals(&[0.0, 0.0, 1e150], &[1e-150, 1e-150], &[-1e-150, 1e-150, 1e150]);
    }

    #[test]
    fn test_eigvals_extreme() {
        // over- and underflow without scaling
        assert_eigvals(&[1e308; 2], &[1e307], &[9e307, 1.1e308]);
        assert_eigvals(&[0.0; 2], &[1.5e308], &[-1.5e308, 1.5e308]);
        assert_eigvals(&[0.0; 2], &[5e-324], &[-5e-324, 5e-324]);
    }

    #[test]
    fn test_eigvals_nan() {
        for (d, e) in [([1.0, f64::NAN], 1.0), ([1.0, 1.0], f64::INFINITY)] {
            assert!(eigvals(&d, &[e]).into_iter().all(f64::is_nan));
        }
    }
}
