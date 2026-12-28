//! Translated from scipy/special/_ellip_harm.pxd

use core::f64::consts::{FRAC_PI_2, PI};
use core::iter::once;

use crate::utils::pow2;
use crate::xsf::cephes::dd_real::{frexp_f64, ldexp_f64};

/// `x^2 - c`, without the rounding error of `x^2`, which matters if `x^2 ~ c`
pub(super) fn sq_sub(x: f64, c: f64) -> f64 {
    // Veltkamp's split `x = hi + lo` (as in Dekker's `two_prod`), where `hi` and `lo` have at
    // most 26 bits, so that `hi^2`, `hi lo`, and `lo^2` are exact
    const SPLITTER: f64 = pow2(27) + 1.0;
    let x2 = x * x;
    if x2.is_infinite() {
        // and `SPLITTER x` might overflow
        return x2;
    }
    let t = SPLITTER * x;
    let hi = t - (t - x);
    let lo = x - hi;
    ((hi * hi - c) + 2.0 * hi * lo) + lo * lo
}

/// A charge on the line of `s^2`, with the energy `-q_i q_j ln|x_i - x_j|` between two of them
///
/// In equilibrium, unit charges between fixed ones at `0`, `h2`, and `k2` are at the roots of a
/// Lamé polynomial, see <https://dlmf.nist.gov/29.12.iii>.
#[derive(Clone, Copy)]
struct Charge {
    /// `1` if it can move, and less if it is fixed
    q: f64,
    /// `s^2`, or `s^2 - h2` if `from_h`
    x: f64,
    from_h: bool,
}

/// The charge at `0`, `h2`, or `k2` if `psi` has or lacks its factor, see DLMF 29.12(iii)
fn fixed_q(has: bool) -> f64 {
    if has { 0.75 } else { 0.25 }
}

/// The distance between the charges `a < b`, without cancellation, for `h2 = 1`
fn distance(a: Charge, b: Charge) -> f64 {
    if a.from_h == b.from_h {
        b.x - a.x
    } else {
        (1.0 - a.x) + b.x
    }
}

/// The fixed charges `q0`, `qh`, and `qk` at `0`, `1`, and `1 + gap`, with `inner` unit charges
/// between the first two and `outer` between the last two, at the roots of Chebyshev polynomials
fn charges(gap: f64, [q0, qh, qk]: [f64; 3], inner: usize, outer: usize) -> Vec<Charge> {
    // the roots `sin^2` of a shifted Chebyshev polynomial, and `cos^2 = 1 - sin^2`
    let roots = |len: usize| {
        (0..len).map(move |i| {
            let (sin, cos) = (FRAC_PI_2 * (i as f64 + 0.5) / len as f64).sin_cos();
            (sin * sin, cos * cos)
        })
    };
    let charge = |q, x, from_h| Charge { q, x, from_h };
    let inner = roots(inner).map(|(sin2, cos2)| {
        // relative to the closer of `0` and `1`
        if sin2 < cos2 {
            charge(1.0, sin2, false)
        } else {
            charge(1.0, -cos2, true)
        }
    });
    let outer = roots(outer).map(|(sin2, _)| charge(1.0, gap * sin2, true));
    once(charge(q0, 0.0, false))
        .chain(inner)
        .chain([charge(qh, 0.0, true)])
        .chain(outer)
        .chain([charge(qk, gap, true)])
        .collect()
}

/// The step of Newton's method for the minimum of the energy, relative to the positions `x`, and
/// its squared length in the norm of the Hessian matrix
fn newton_step(charges: &[Charge]) -> (Vec<f64>, f64) {
    let n = charges.len();
    let movable_x = |charge: Charge| if charge.q < 1.0 { 0.0 } else { charge.x };
    let mut force = vec![0.0; n];
    // the upper triangle of the Hessian matrix
    let mut hess = vec![0.0; n * n];
    for (i, &b) in charges.iter().enumerate() {
        for (j, &a) in charges[..i].iter().enumerate() {
            let d = distance(a, b);
            let q = a.q * b.q;
            // the derivatives of `ln(d)`
            let (d_a, d_b) = (-movable_x(a) / d, movable_x(b) / d);
            force[i] += q * d_b;
            force[j] += q * d_a;
            hess[i * n + i] += q * d_b * d_b;
            hess[j * n + j] += q * d_a * d_a;
            hess[j * n + i] = q * d_a * d_b;
        }
    }
    for i in (0..n).filter(|&i| charges[i].q < 1.0) {
        // instead of `0`, so that its step is `0`
        hess[i * n + i] = 1.0;
    }
    solve(hess, force)
}

/// Move the unit charges to their equilibrium, or `None` if that takes over 100 steps
fn relax(mut charges: Vec<Charge>) -> Option<Vec<Charge>> {
    for _ in 0..100 {
        let (step, length2) = newton_step(&charges);
        // The largest relative decrease of a distance. Divided by `1 + shrink`, the step keeps the
        // order of the charges, and always decreases the (convex) energy.
        let shrink = (1..step.len())
            .map(|i| {
                let (a, b) = (charges[i - 1], charges[i]);
                (step[i - 1] * a.x - step[i] * b.x) / distance(a, b)
            })
            .fold(0.0, f64::max);
        for (charge, dx) in charges.iter_mut().zip(step) {
            charge.x += charge.x * dx / (1.0 + shrink);
        }
        // the convergence is quadratic, so the next step would be negligible
        if length2 <= f64::EPSILON {
            return Some(charges);
        }
    }
    None
}

/// The solution `x` of `A x = b`, and `b^T x`, for the upper triangle of a symmetric positive
/// definite row-major matrix `A`, by Gaussian elimination
fn solve(mut a: Vec<f64>, mut b: Vec<f64>) -> (Vec<f64>, f64) {
    let n = b.len();
    let mut b_x = 0.0;
    for j in 0..n {
        let (above, below) = a.split_at_mut((j + 1) * n);
        let row = &above[j * n..];
        b_x += b[j] * b[j] / row[j];
        for (i, row_i) in (j + 1..n).zip(below.chunks_exact_mut(n)) {
            let l = row[i] / row[j];
            for (x, y) in row_i[i..].iter_mut().zip(&row[i..]) {
                *x -= l * y;
            }
            b[i] -= l * b[j];
        }
    }
    for (j, row) in a.chunks_exact(n).enumerate().rev() {
        let sum: f64 = row[j + 1..]
            .iter()
            .zip(&b[j + 1..])
            .map(|(x, y)| x * y)
            .sum();
        b[j] = (b[j] - sum) / row[j];
    }
    (b, b_x)
}

/// The pivots of the Hessian matrix of the energy, with the terms of the fixed charges in `fixed`
///
/// Its off-diagonal elements are `-1 / d^2`, and its rows sum to `fixed`. By eliminating with these
/// sums instead of the diagonal (as in the GTH algorithm), nothing is subtracted.
fn pivots(roots: &[Charge], h2: f64, fixed: impl Fn(Charge) -> f64) -> Vec<f64> {
    let n = roots.len();
    let mut sums: Vec<f64> = roots.iter().map(|&root| fixed(root)).collect();
    // the negated upper triangle
    let mut a = vec![0.0; n * n];
    for (j, &root) in roots.iter().enumerate() {
        for (i, &below) in roots[..j].iter().enumerate() {
            a[i * n + j] = (h2 * distance(below, root)).powi(-2);
        }
    }
    for j in 0..n {
        let (above, below) = a.split_at_mut((j + 1) * n);
        let row = &above[j * n..];
        let pivot = sums[j] + row[j + 1..].iter().sum::<f64>();
        for (i, row_i) in (j + 1..n).zip(below.chunks_exact_mut(n)) {
            let l = row[i] / pivot;
            // `l` can underflow
            sums[i] += row[i] * (sums[j] / pivot);
            for (x, y) in row_i[i + 1..].iter_mut().zip(&row[i + 1..]) {
                *x += l * y;
            }
        }
        sums[j] = pivot;
    }
    sums
}

/// Lamé function of the first kind `E_n^p`, as `psi(s)` times a monic polynomial in `s^2`
pub(crate) struct Lame {
    h2: f64,
    k2: f64,
    /// whether `psi` (DLMF 29.12.1) has the factors `s`, `sqrt(|s^2 - h2|)`, and `sqrt(|s^2 - k2|)`
    psi: [bool; 3],
    /// the ascending roots of the polynomial, in units of `h2`
    roots: Vec<Charge>,
}

impl Lame {
    /// `lame_coefficients`, or `None` if `p` is invalid, or if the roots can't be found, as `h2`
    /// and `k2` are not positive and ascending, or `k2 / h2` overflows
    ///
    /// Unlike in SciPy, these are the roots of the polynomial instead of its coefficients, whose
    /// terms cancel for large `n`.
    pub(crate) fn new(h2: f64, k2: f64, n: u32, p: u32) -> Option<Self> {
        let n = n as usize;
        let r = n / 2;
        let i = (p as usize).checked_sub(1)?;

        // the factors `sqrt(|s^2 - h2|)` and `sqrt(|s^2 - k2|)` of the types K, L, M, and N, the
        // number of roots, and that of the `inner` ones, which is the order within the type
        let (has_h, has_k, len, inner) = if i <= r {
            (false, false, r, i)
        } else if i <= n {
            (true, false, n - r - 1, i - r - 1)
        } else if i <= 2 * n - r {
            (false, true, n - r - 1, i - n - 1)
        } else if i <= 2 * n {
            (true, true, r - 1, i + r - 2 * n - 1)
        } else {
            return None;
        };
        // Unlike in SciPy, also `None` for `k2 < h2 < 0`, as the roots need this order
        let ordered = 0.0 < h2 && h2 < k2;
        if !(k2 - h2).is_finite() || (len > 0 && !ordered) {
            return None;
        }

        let psi = [(n % 2 == 1) == (has_h == has_k), has_h, has_k];
        let roots = if len > 0 {
            // in units of `h2`, so that the steps can't underflow
            relax(charges((k2 - h2) / h2, psi.map(fixed_q), inner, len - inner))?
                .into_iter()
                .filter(|root| root.q == 1.0)
                .collect()
        } else {
            Vec::new()
        };
        Some(Self { h2, k2, psi, roots })
    }

    /// `ellip_harm_eval`
    ///
    /// Unlike in SciPy, `s^2 - h2` and `s^2 - k2` are computed with [`sq_sub`].
    pub(crate) fn eval(&self, s: f64, signm: f64, signn: f64) -> f64 {
        self.eval_with(s, sq_sub(s, self.h2), sq_sub(s, self.k2), signm, signn)
    }

    /// [`Self::eval`], with `s^2 - h2` and `s^2 - k2` given, e.g. without cancellation
    ///
    /// Unlike in SciPy, their square roots are taken separately, and without `s^2` if that
    /// overflows, so that they can't overflow needlessly.
    pub(crate) fn eval_with(&self, s: f64, s2_h2: f64, s2_k2: f64, signm: f64, signn: f64) -> f64 {
        let (h2, k2) = (self.h2, self.k2);
        // `sqrt(|s^2 - c|)`
        let root = |s2_c: f64, c: f64| {
            if s2_c.is_finite() {
                s2_c.abs().sqrt()
            } else {
                s.abs() * (1.0 - c / s / s).abs().sqrt()
            }
        };
        let [has_s, has_h, has_k] = self.psi;
        let mut psi = if has_s { s } else { 1.0 };
        if has_h {
            psi *= signm * root(s2_h2, h2);
        }
        if has_k {
            psi *= signn * root(s2_k2, k2);
        }

        let factors = self.roots.iter().map(|root| {
            let s2 = if root.from_h { s2_h2 } else { s * s };
            s2 - root.x * h2
        });
        // `psi` last, as it can be tiny
        factors.product::<f64>() * psi
    }

    /// `_ellipsoid_norm`
    ///
    /// Unlike in SciPy, without integrals. In Cartesian coordinates, the integrand is the square of
    /// a harmonic polynomial, which is an eigenstate of Gaudin's spin model. Its norm is the
    /// determinant of the Hessian matrix of the energy of the charges, times simple factors, see
    /// Theorem 5.2 of <https://arxiv.org/abs/math/0408001>.
    pub(super) fn norm(&self) -> f64 {
        let (h2, k2) = (self.h2, self.k2);
        let gap = (k2 - h2) / h2;
        let q = self.psi.map(fixed_q);
        // from a root to the fixed charges, up to the sign
        let distances = |root: Charge| {
            if root.from_h {
                [1.0 + root.x, root.x, gap - root.x]
            } else {
                [root.x, 1.0 - root.x, gap + (1.0 - root.x)]
            }
            .map(|d| h2 * d)
        };
        let fixed = |root| {
            q.iter()
                .zip(distances(root))
                .map(|(q, d)| q / (d * d))
                .sum()
        };

        let mut norm = 4.0 * PI;
        // apart, as the partial products can overflow
        let mut exp = 0;
        // runs over `3, 5, ..., 2 n + 1`
        let mut odd = 1.0;
        let mut multiply = |x: f64| {
            odd += 2.0;
            let (m, e) = frexp_f64(norm * x / odd);
            norm = m;
            exp += e;
        };
        let factors = [h2 * k2, h2 * (k2 - h2), k2 * (k2 - h2)];
        for (factor, _) in factors.into_iter().zip(self.psi).filter(|(_, has)| *has) {
            multiply(factor);
        }
        for (&root, pivot) in self.roots.iter().zip(pivots(&self.roots, h2, fixed)) {
            let [a, b, c] = distances(root);
            let x = a * b * (c * pivot.sqrt());
            multiply(8.0 * x);
            multiply(x);
        }
        ldexp_f64(norm, exp)
    }
}

/// Ellipsoidal harmonic function $E^p_n(s)$
///
/// Corresponds to [`scipy.special.ellip_harm`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ellip_harm.html
///
/// # Definition
///
/// $$
/// (s^2 - h^2)(s^2 - k^2)E\'\'(s) + s(2s^2 - h^2 - k^2)E\'(s) + (a - n(n+1) s^2)E(s) = 0
/// $$
///
/// where $E^p_n(s)$, also known as the Lamé function of the first kind, is the solution of this
/// Lamé equation of degree $n$ and order $p$ for an eigenvalue $a$.
///
/// - Returns `NaN` if `p` or a sign is invalid, and usually if not `0 < h2 < k2`.
///
/// # Arguments
/// - `h2`: $h^2$
/// - `k2`: $k^2$, should be larger than `h2`
/// - `n`: degree
/// - `p`: order, `1 <= p <= 2n + 1`
/// - `s`: coordinate
/// - `signm`, `signn`: the sign, `+1.0` or `-1.0`, of the prefactor of the functions of type L
///   (`signm`), M (`signn`), and N (`signm * signn`), see DLMF 29.12.1
///
/// # See also
/// - [`ellip_harm_2`](crate::ellip_harm_2): ellipsoidal harmonic function $F^p_n(s)$
/// - [`ellip_normal`](crate::ellip_normal): ellipsoidal harmonic normalization constant
///   $\gamma^p_n$
#[must_use]
pub fn ellip_harm(h2: f64, k2: f64, n: u32, p: u32, s: f64, signm: f64, signn: f64) -> f64 {
    if signm.abs() != 1.0 || signn.abs() != 1.0 {
        return f64::NAN;
    }
    Lame::new(h2, k2, n, p).map_or(f64::NAN, |e| e.eval(s, signm, signn))
}
