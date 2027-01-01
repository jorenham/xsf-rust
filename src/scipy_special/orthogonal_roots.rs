//! Translated from `scipy/special/_orthogonal.py` (scipy/scipy@7d279ba)
//!
//! - <https://github.com/scipy/scipy/blob/7d279ba/scipy/special/_orthogonal.py>
//!
//! The nodes are in ascending order, and the weights sum to the integral of the weight function.
//! Most weight functions are in [DLMF Table 18.3.1](https://dlmf.nist.gov/18.3.T1).

use core::array::from_fn;
use core::f64::consts::{FRAC_PI_2, LN_2, PI};
use core::ops::{Add, Mul};

use super::orthogonal_eval::{eval_gegenbauer_l, eval_jacobi_l_real, gegenbauer_normalized};
use crate::consts::{EPSILON_SQ, SQRT_EPSILON};
use crate::ext::tridiag::eigvals;
use crate::ext::{ln_abs_gamma_ratio_dd, ln_dd, ln_gamma};
use crate::utils::pow2;
use crate::xsf::cephes::consts::MAXLOG;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, dd, ldexp_f64, two_sum};
use crate::xsf::cephes::{gamma, incbet_lnpow, lgam_ratio, lgam1p};
use Nodes::{Plain, Shifted, Symmetric};

/// Compute the Golub-Welsch nodes and refine them by Newton iteration.
///
/// The monic orthogonal polynomials satisfy `p_{k+1}(x) = (x - a_k) p_k(x) - b_k^2 p_{k-1}(x)`,
/// so the roots of `f(n, x)` are the eigenvalues of the tridiagonal matrix with diagonal `a_k` and
/// off-diagonal `b_k`. They are refined by a Newton step with the derivative `df(n, x)`.
fn refined_roots(
    n: i32,
    an: impl Fn(f64) -> f64,
    bn: impl Fn(f64) -> f64,
    f: impl Fn(i32, f64) -> f64,
    df: impl Fn(i32, f64) -> f64,
) -> (Vec<f64>, Vec<f64>) {
    let d: Vec<f64> = (0..n).map(|k| an(f64::from(k))).collect();
    let e: Vec<f64> = (1..n).map(|k| bn(f64::from(k))).collect();
    let mut x = eigvals(&d, &e);

    // improve roots by Newton's method
    //
    // Unlike in SciPy, which takes one step, at most 4 steps are taken while
    // `step^2 > eps sigma^2`, i.e. while the error of a step, about `step^2 / sigma`, matters for
    // `sigma = 1 - x^2` and thus for the weights. This only happens for a root very close to an
    // endpoint.
    //
    // Unlike in SciPy, a root and its weight where the polynomials overflow are the eigenvalue and
    // 0, instead of NaN for all.
    //
    // `dx` are the rounding errors of the refined roots.
    let mut dx = vec![0.0; x.len()];
    for (xi, dxi) in x.iter_mut().zip(&mut dx) {
        for _ in 0..4 {
            let step = f(n, *xi) / df(n, *xi);
            if !step.is_finite() {
                break;
            }
            (*xi, *dxi) = two_sum(*xi, -step);
            let s = one_minus_x2(*xi, *dxi);
            if step * step <= f64::EPSILON * s * s {
                break;
            }
        }
    }

    (x, dx)
}

/// Corresponds to `_gen_roots_and_weights` in SciPy.
///
/// The weights sum to `mu0`, and are proportional to `1 / (sigma(x) df(n, x)^2)` at the roots,
/// where `sigma f'' + tau f' + lambda f = 0` and `sigma = 1 - x^2` (DLMF Table 18.8.1). For a root
/// `x + dx` with the rounding error `dx`, `df(n, x + dx)` is `df(n, x) (1 - tau(x) dx / sigma)` to
/// first order, since `f(n, x + dx) = 0`.
fn gen_roots_and_weights(
    n: usize,
    mu0: f64,
    an: impl Fn(f64) -> f64,
    bn: impl Fn(f64) -> f64,
    f: impl Fn(i32, f64) -> f64,
    df: impl Fn(i32, f64) -> f64,
    tau: impl Fn(f64) -> f64,
    nodes: Nodes,
) -> (Vec<f64>, Vec<f64>) {
    let n = i32::try_from(n).expect("n is too large");
    let (mut x, dx) = refined_roots(n, an, bn, f, &df);

    // Unlike in SciPy, the weights are computed from `df` at the refined roots, instead of
    // `1 / (f(n - 1, x) df(n, x))` with `df` at the eigenvalues, which is more sensitive to the
    // rounding of `x` (about n^2 times near x = +-1).
    //
    // They are `mu0 / sum(1 / r^2) / r^2`, with `r = sqrt(sigma) df` scaled to `r >= 1`, so that
    // only the weights that are tiny relative to `mu0 / n` underflow. A non-finite `r` is an
    // overflow, with weight 0.
    let r: Vec<f64> = x
        .iter()
        .zip(&dx)
        .map(|(&xi, &dxi)| {
            let s = one_minus_x2(xi, dxi);
            s.sqrt() * df(n, xi) * (1.0 - tau(xi) * dxi / s)
        })
        .collect();
    // A zero `r` is an underflow, with weight NaN, and the others 0 (relatively tiny), instead of
    // NaN for all.
    let r_min = r
        .iter()
        .map(|ri| ri.abs())
        .filter(|&ri| ri > 0.0)
        .fold(f64::INFINITY, f64::min);
    let r: Vec<f64> = r
        .iter()
        .map(|&ri| {
            if ri.is_finite() {
                ri / r_min
            } else {
                f64::INFINITY
            }
        })
        .collect();
    let scale = mu0 / r.iter().map(|ri| 1.0 / (ri * ri)).sum::<f64>();
    let mut w: Vec<f64> = r.iter().map(|ri| scale / ri / ri).collect();

    match nodes {
        Plain => {},
        Symmetric => {
            w = w
                .iter()
                .zip(w.iter().rev())
                .map(|(a, b)| (a + b) / 2.0)
                .collect();
            x = x
                .iter()
                .zip(x.iter().rev())
                .map(|(a, b)| (a - b) / 2.0)
                .collect();
        },
        Shifted => {
            x = x
                .iter()
                .zip(&dx)
                .map(|(xi, dxi)| ((xi + 1.0) + dxi) / 2.0)
                .collect();
        },
    }
    (x, w)
}

/// Transformations of the Gaussian nodes and weights in [`gen_roots_and_weights`]
#[derive(Clone, Copy)]
enum Nodes {
    Plain,
    /// Makes the roots antisymmetric and the weights symmetric
    Symmetric,
    /// Shifts the roots `x` to `[0, 1]` as `(x + 1) / 2`, but with their rounding errors, so that
    /// the ones near 0 have a small relative error
    Shifted,
}

/// The rule for `f(x / s)` from the one for `f(x)`
fn scale((x, w): (Vec<f64>, Vec<f64>), s: f64) -> (Vec<f64>, Vec<f64>) {
    let x = x.into_iter().map(|xi| xi * s).collect();
    let w = w.into_iter().map(|wi| wi * s).collect();
    (x, w)
}

/// `(m, e)` with `m 2^e = exp(l)`, and `e >= 0` only as large as needed for a finite `m`
fn exp_scaled(l: Dd) -> (f64, f64) {
    let e = ((l.hi - MAXLOG) / LN_2).ceil().max(0.0);
    let r = l - Dd::LN_2 * e;
    (r.hi.exp() * (1.0 + r.lo), e)
}

/// `(m, e)` with `m 2^e = exp(l)` and `|ln(m)| <= ln(2) / 2`
fn exp_frexp(l: Dd) -> (Dd, i32) {
    let e = (l.hi / LN_2).round();
    ((l - Dd::LN_2 * e).exp_reduced(), e as i32)
}

/// The rule with the weights multiplied by `2^e`, for weights computed with `mu0 / 2^e`
fn ldexp_weights((x, w): (Vec<f64>, Vec<f64>), e: f64) -> (Vec<f64>, Vec<f64>) {
    (x, w.into_iter().map(|wi| ldexp_f64(wi, e as i32)).collect())
}

/// `1 - (x + dx)^2` for `|dx| <= ulp(x)`, with a small relative error near `x + dx = +-1`
fn one_minus_x2(x: f64, dx: f64) -> f64 {
    ((1.0 - x) - dx) * ((1.0 + x) + dx)
}

/// Panics if `n` is zero, like the `ValueError` in SciPy
fn check_n(n: usize) {
    assert!(n >= 1, "n must be a positive integer");
}

/// Diagonal and squared off-diagonal entries of the Jacobi matrix (DLMF 18.9.2).
fn jacobi_matrix(n: usize, a: Dd, b: Dd) -> Vec<(Dd, Dd)> {
    let ab = a + b;
    let diff = b - a;
    let diagonal_numerator = diff * ab;
    let mut coeff = Vec::with_capacity(n + 1);
    coeff.push((diff.quick_div(ab + 2.0), Dd::ZERO));
    for j in 1..=n {
        let k = j as f64;
        let t = ab + 2.0 * k;
        let d = diagonal_numerator.quick_div(t * (t + 2.0));
        let r = if j == 1 {
            Dd::ONE
        } else {
            ((ab + k) * k).quick_div(t - 1.0)
        };
        let s = ((a + k) * (b + k) * r)
            .mul_pwr2(4.0)
            .quick_div(t * t * (t + 1.0));
        coeff.push((d, s));
    }
    coeff
}

/// `(p_(n-1) 2^(n-1-e), p_n 2^(n-e), e)` at `z` for the monic polynomials
/// `p_(k+1) = (z - d_k) p_k - s_k p_(k-1)` of the `n` rows `(d_k, s_k)` of a Jacobi matrix
fn monic_recurrence(matrix: &[(Dd, Dd)], z: Dd) -> (Dd, Dd, i32) {
    // The binary exponent step of the recurrence, so that the squared slope stays normal.
    const RESCALE: i32 = 256;
    // Unlike in SciPy, keep the polynomials `p_k 2^k 2^-e` in range: for large exponents they
    // underflow at the middle roots and overflow at the outer ones.
    matrix
        .iter()
        .fold((Dd::ZERO, Dd::ONE, 0), |(prev, f, e), &(d, s)| {
            let next = Dd::dot([((z - d).mul_pwr2(2.0), f), (s.mul_pwr2(-4.0), prev)]);
            let shift = if next.hi.abs() > pow2(RESCALE) {
                RESCALE
            } else if next.hi.abs() < pow2(-RESCALE) && f.hi.abs() < 1.0 {
                -RESCALE
            } else {
                return (f, next, e);
            };
            let unit = pow2(-shift);
            (f.mul_pwr2(unit), next.mul_pwr2(unit), e + shift)
        })
}

/// The weights proportional to `w 2^e` for the given `(w, e)`, summing to `mass 2^k`, or `None` if
/// that needs a factor that isn't a normal number
fn normalized(weights: &[(Dd, i32)], (mass, k): (Dd, i32)) -> Option<Vec<f64>> {
    let top = weights.iter().map(|&(_, e)| e).max()?;
    let sum = weights
        .iter()
        .fold(Dd::ZERO, |s, &(w, e)| s + w.ldexp(e - top));
    let scale = mass / sum;
    scale.hi.is_normal().then(|| {
        weights
            .iter()
            .map(|&(w, e)| (w * scale).ldexp_rounded(e - top + k))
            .collect()
    })
}

/// Jacobi nodes and weights for exponents `a, b`. Return `None` for the general rule.
fn jacobi_weights(n: usize, a: Dd, b: Dd, nodes: Nodes) -> Option<(Vec<f64>, Vec<f64>)> {
    // Keep the general rule if n² is less than the number of Stirling terms in the three log-Gamma
    // evaluations of ln_abs_gamma_ratio_dd.
    const MASS_TERMS: usize = 3 * 16;
    // Unlike in xsf, discard negligible exponents before products in the recurrence can become
    // subnormal. For unshifted nodes outside the Legendre limit at least one exponent has magnitude
    // >= ε², so one below ε⁴ is negligible even relative to their difference.
    const TOL: f64 = EPSILON_SQ * EPSILON_SQ;
    if n.saturating_mul(n) < MASS_TERMS {
        return None;
    }
    let k = f64::from(i32::try_from(n).ok()?);
    let [a, b] = [a, b].map(|v| if v.hi.abs() < TOL { Dd::ZERO } else { v });
    let (p, q) = (a + 1.0, b + 1.0);
    // Unlike in xsf, go straight to iterated refinement near the exponent limit. For endpoint gaps
    // below sqrt(epsilon), eigenvalue roundoff can exceed the step bound below.
    if p.hi.min(q.hi) < SQRT_EPSILON {
        return None;
    }
    // Unlike in xsf, keep the beta integral and normalization in double-double.
    let shifted = matches!(nodes, Shifted);
    let sum_pq = p + q;
    let log_scale = if shifted {
        Dd::ZERO
    } else {
        (sum_pq - 1.0) * Dd::LN_2
    };
    // Unlike in xsf, reuse the Jacobi matrix coefficients for the final polynomial pair. Scale the
    // monic polynomials by 2^k to avoid exponential decay (DLMF 18.9.2).
    let matrix = jacobi_matrix(n, a, b);
    let coeff = &matrix[..n];
    let d: Vec<_> = coeff.iter().map(|(d, _)| d.hi).collect();
    let e: Vec<_> = coeff[1..].iter().map(|(_, s)| s.hi.sqrt()).collect();
    let mut x = eigvals(&d, &e);
    // For this scaling, sigma f' = (h - n x) f + c f_{n-1} (DLMF 18.9.15 and 18.9.2).
    let t = a + b + 2.0 * k;
    let h = (a - b) * k / t;
    let c = (t + 1.0) * matrix[n].1.mul_pwr2(2.0);
    // The refined root next to `z` and its weight as `w 2^(-2e)`, or only the refined root if the
    // second-order terms of the step can matter
    let newton = |z: Dd| {
        let (prev, f, e) = monic_recurrence(coeff, z);
        let sigma = Dd::ONE - z * z;
        let slope = (h - z * k) * f + c * prev;
        let dx = (-sigma * f).quick_div(slope);
        let root = z + dx;
        if !(dx.hi.abs() * (k + p.hi + q.hi) < SQRT_EPSILON * sigma.hi) {
            return Err(root);
        }
        // Unlike in xsf, correct the reciprocal of sigma f'^2 at z + dx before summing. At a root,
        // (sigma f'^2)' = (sigma' - 2 tau) f'^2 (DLMF Table 18.8.1).
        let tau = q.hi - p.hi - (p.hi + q.hi) * z.hi;
        let w = (sigma + dx * (2.0 * (z.hi + tau))).quick_div(slope * slope);
        Ok((root, w, e))
    };
    // weights as `w 2^e`
    let mut weights = vec![(Dd::ZERO, 0); n];
    let symmetric = matches!(nodes, Symmetric);
    // Unlike in xsf, check the outer roots before the interior. Their gaps shrink with degree, so
    // the step test can still require iterated refinement at either end.
    let last = if symmetric { (n - 1) / 2 } else { n - 1 };
    for i in [0, last].into_iter().chain(1..last) {
        let j = n - 1 - i;
        // Unlike in xsf, start at zero for a middle root on the scale of eigenvalue roundoff. The
        // root is odd in b - a, so this avoids cancellation in z + dx for tiny differences.
        let z = if i == j && (b - a).hi.abs() <= f64::EPSILON {
            0.0
        } else {
            x[i]
        };
        // Unlike in xsf, repeat the Newton step once where its second-order terms can matter, and
        // else fall back to iterated refinement.
        let (root, w, e) = newton(Dd::new(z)).or_else(newton).ok()?;
        if !w.hi.is_normal() {
            return None;
        }
        let (w, exponent) = w.frexp();
        weights[i] = (w, exponent - 2 * e);
        x[i] = if shifted {
            (root + 1.0).hi * 0.5
        } else {
            root.hi
        };
        if symmetric && i < j {
            x[j] = -x[i];
            weights[j] = weights[i];
        }
    }
    // Unlike in xsf, keep the mass as `m 2^j`, as it can over- or underflow where weights don't.
    let l = ln_abs_gamma_ratio_dd([p, q], [sum_pq])? + log_scale;
    let j = if (f64::MIN_POSITIVE.ln()..709.0).contains(&l.hi) {
        0.0
    } else {
        (l.hi / LN_2).round().clamp(-1e9, 1e9)
    };
    let (mass, k) = (l - Dd::LN_2 * j).exp().frexp();
    normalized(&weights, (mass, j as i32 + k)).map(|w| (x, w))
}

/// Gauss-Jacobi quadrature
///
/// Corresponds to [`scipy.special.roots_jacobi`][docs].
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.roots_jacobi.html
///
/// # Definition
///
/// Nodes $x_i$ (zeros of $P_n^{(\alpha,\beta)}$ in ascending order) and weights $w_i$ of the
/// $n$-point Gauss quadrature [^DLMF-quad]
///
/// $$
/// \int\_{-1}^1 f(x) (1 - x)^\alpha (1 + x)^\beta \dd x \approx \sum\_{i=1}^n w_i f(x_i)
/// $$
///
/// exact for polynomials of degree at most $2n - 1$, for $\alpha, \beta > -1$ [^DLMF-op].
///
/// # Panics
/// - if `n` is zero
/// - if $\alpha \le -1$ or $\beta \le -1$
///
/// # See also
/// - [`eval_jacobi`]: Jacobi polynomial $P_n^{(\alpha,\beta)}$
///
/// [`eval_jacobi`]: crate::eval_jacobi
///
/// [^DLMF-quad]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/3.5.v>.
///
/// [^DLMF-op]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.3.T1>.
#[must_use]
pub fn roots_jacobi(n: usize, alpha: f64, beta: f64) -> (Vec<f64>, Vec<f64>) {
    check_jacobi(n, alpha, beta);
    // Unlike in xsf, use the Legendre rule below double-double precision at unit scale. Only the
    // middle node needs a correction. The first diagonal entry shifts by (beta - alpha) / 2 to
    // first order and the squared first component of the normalized eigenvector is w / 2.
    if alpha.abs().max(beta.abs()) < EPSILON_SQ {
        let (mut x, w) = roots_legendre(n);
        if !n.is_multiple_of(2) {
            x[n / 2] = (beta - alpha) * (w[n / 2] * 0.25);
        }
        return (x, w);
    }
    // Unlike in SciPy, the rule for α == β < -1/2 isn't the Gauss-Gegenbauer one, which is
    // less accurate near -1 (see `roots_gegenbauer`).
    if alpha == beta && alpha >= -0.5 {
        // Unlike in xsf, keep the Jacobi exponent before the shift to Gegenbauer.
        return gegenbauer(n, alpha + 0.5, alpha.into());
    }

    let (a, b) = (alpha, beta);
    let nodes = if a == b { Symmetric } else { Plain };
    if let Some(rule) = jacobi_weights(n, a.into(), b.into(), nodes) {
        return rule;
    }
    // Unlike in SciPy, the weights sum to `m` and are then scaled by `2^e`, with
    // `m 2^e = mu0 = 2^s B(p, q)` for `s = a + b + 1`, `p = a + 1` and `q = b + 1`, so that they
    // can be finite where `mu0` overflows. Where `B(p, q)` underflows, `ln(mu0)` is computed by
    // `incbet_lnpow` (for `p, q >= 13`), instead of `s ln(2) + betaln(p, q)`, which cancels.
    let (s, p, q) = (a + b + 1.0, a + 1.0, b + 1.0);
    let beta_pq = crate::beta(p, q);
    let (m, e) = if beta_pq.is_normal() || p.min(q) < 13.0 {
        // `2^(s - e) <= 2^1000`, and also `2^(s - e) B(p, q) <= 2^1000` if `B(p, q) > 1`
        let e = (s - 1000.0 + beta_pq.log2().max(0.0)).ceil().max(0.0);
        ((s - e).exp2() * beta_pq, e)
    } else {
        // `ln(2^-(p + q) / B(p, q))` is symmetric, but `incbet_lnpow` needs `p >= q`
        exp_scaled(Dd::new(-incbet_lnpow(p.max(q), p.min(q), 0.5, 0.5) - LN_2))
    };
    ldexp_weights(jacobi(n, a, b, m, nodes), e)
}

/// Panics if `n` is zero, or if `alpha <= -1` or `beta <= -1`, like the `ValueError` in SciPy
fn check_jacobi(n: usize, alpha: f64, beta: f64) {
    check_n(n);
    assert!(alpha > -1.0 && beta > -1.0, "alpha and beta must be greater than -1");
}

/// The Gauss-Jacobi rule, with the weights summing to `mu0`
///
/// Unlike in SciPy, `2 + a + b` is `(a + 1) + (b + 1)` and `b^2 - a^2` is `(b - a) (b + a)`, which
/// don't cancel for `a, b` near -1.
fn jacobi(n: usize, a: f64, b: f64, mu0: f64, nodes: Nodes) -> (Vec<f64>, Vec<f64>) {
    let ab2 = (a + 1.0) + (b + 1.0);
    let an = |k: f64| {
        if k == 0.0 {
            (b - a) / ab2
        } else {
            (b - a) * (b + a) / ((2.0 * k - 2.0 + ab2) * (2.0 * k + ab2))
        }
    };
    let bn = |k: f64| {
        let r = if k == 1.0 {
            1.0
        } else {
            (k * (k - 2.0 + ab2) / (2.0 * k - 3.0 + ab2)).sqrt()
        };
        let s = ((k - 1.0 + (a + 1.0)) * (k - 1.0 + (b + 1.0)) / (2.0 * k - 1.0 + ab2)).sqrt();
        2.0 / (2.0 * k - 2.0 + ab2) * s * r
    };
    // Newton refinement uses absolute residuals near the roots, so disable relative-error replay.
    let f = |n, x| eval_jacobi_l_real::<false>(n, a, b, x, 0.0, false);
    let df = |n, x| {
        0.5 * (f64::from(n) - 1.0 + ab2)
            * eval_jacobi_l_real::<false>(n - 1, a + 1.0, b + 1.0, x, 0.0, false)
    };
    gen_roots_and_weights(n, mu0, an, bn, f, df, |x| b - a - ab2 * x, nodes)
}

/// Gauss-Jacobi (shifted) quadrature
///
/// Has no corresponding function in `scipy.special`, see [`roots_gengegenbauer`] instead.
///
/// # Definition
///
/// Nodes $x_i$ (zeros of $P_n^{*(\alpha,\beta)}$ in ascending order) and weights $w_i$ of the
/// $n$-point Gauss quadrature [^DLMF-quad]
///
/// $$
/// \int\_0^1 f(x) (1 - x)^\alpha x^\beta \dd x \approx \sum\_{i=1}^n w_i f(x_i)
/// $$
///
/// exact for polynomials of degree at most $2n - 1$, for $\alpha, \beta > -1$ [^DLMF-op].
///
/// # Panics
/// - if `n` is zero
/// - if $\alpha \le -1$ or $\beta \le -1$
///
/// # See also
/// - [`eval_sh_jacobi`](crate::eval_sh_jacobi): Shifted Jacobi polynomial $P_n^{*(\alpha,\beta)}$
/// - [`roots_jacobi`]: Gauss-Jacobi quadrature
///
/// [^DLMF-quad]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/3.5.v>.
///
/// [^DLMF-op]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.3.T1>.
#[must_use]
pub fn roots_sh_jacobi(n: usize, alpha: f64, beta: f64) -> (Vec<f64>, Vec<f64>) {
    shifted_jacobi(n, alpha.into(), beta.into())
}

fn shifted_jacobi(n: usize, alpha: Dd, beta: Dd) -> (Vec<f64>, Vec<f64>) {
    check_jacobi(n, alpha.hi, beta.hi);
    if let Some(rule) = jacobi_weights(n, alpha, beta, Shifted) {
        return rule;
    }
    // the weights sum to `B(alpha + 1, beta + 1)`, without the factor `2^(alpha + beta + 1)` of
    // `roots_jacobi`, which can overflow
    let mu0 = crate::beta(alpha.hi + 1.0, beta.hi + 1.0);
    jacobi(n, alpha.hi, beta.hi, mu0, Shifted)
}

/// Gauss-Jacobi quadrature for the generalized Gegenbauer polynomials
///
/// Corresponds to [`scipy.special.roots_sh_jacobi`][docs], which, despite its name, isn't
/// [`roots_sh_jacobi`] (see [`eval_gengegenbauer`](crate::eval_gengegenbauer)).
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.roots_sh_jacobi.html
///
/// # Definition
///
/// Nodes $x_i$ (zeros of $G_n^{(p,q)}$ in ascending order) and weights $w_i$ of the $n$-point Gauss
/// quadrature [^DLMF]
///
/// $$
/// \int\_0^1 f(x) (1 - x)^{p-q} x^{q-1} \dd x \approx \sum\_{i=1}^n w_i f(x_i)
/// $$
///
/// exact for polynomials of degree at most $2n - 1$, for $p - q > -1$ and $q > 0$ [^AS].
///
/// - For small $q$, the nodes and weights have relative errors up to about $2^{-54} / q$, from
///   the rounding of $q - 1$ (also in SciPy).
///
/// # Panics
/// - if `n` is zero
/// - if $p - q \le -1$ or $q \le 0$, or if $q - 1$ rounds to $-1$ (for $q \le 2^{-54}$)
///
/// # See also
/// - [`eval_gengegenbauer`](crate::eval_gengegenbauer): Generalized Gegenbauer polynomial
///   $G_n^{(p,q)}$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/3.5.v>.
///
/// [^AS]: M. Abramowitz and I. A. Stegun, *Handbook of Mathematical Functions* (1964), eq. 22.2.2.
#[must_use]
pub fn roots_gengegenbauer(n: usize, p: f64, q: f64) -> (Vec<f64>, Vec<f64>) {
    assert!(
        p - q > -1.0 && q > 0.0,
        "(p - q) must be greater than -1, and q must be greater than 0"
    );
    // Unlike in xsf, retain the rounding errors in both exponents for the weights.
    let (a, da) = two_sum(p, -q);
    let (b, db) = two_sum(q, -1.0);
    shifted_jacobi(n, dd(a, da), dd(b, db))
}

/// Gauss-Gegenbauer quadrature
///
/// Corresponds to [`scipy.special.roots_gegenbauer`][docs].
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.roots_gegenbauer.html
///
/// # Definition
///
/// Nodes $x_i$ (zeros of $C_n^{(\alpha)}$ in ascending order) and weights $w_i$ of the $n$-point
/// Gauss quadrature [^DLMF-quad]
///
/// $$
/// \int\_{-1}^1 f(x) (1 - x^2)^{\alpha - 1/2} \dd x \approx \sum\_{i=1}^n w_i f(x_i)
/// $$
///
/// exact for polynomials of degree at most $2n - 1$, for $\alpha > -1/2$ [^DLMF-op].
///
/// - For $\alpha = 0$, the nodes and weights are those of $T_n$, see [`roots_chebyshev_t`].
/// - The weights can be `NaN` for huge $\alpha$, e.g. for $n = 200$ and $\alpha = 10^{14}$ (also
///   in SciPy). Near $\alpha = -1/2$, some weights can lose accuracy.
///
/// # Panics
/// - if `n` is zero
/// - if $\alpha \le -1/2$
///
/// # See also
/// - [`eval_gegenbauer`](crate::eval_gegenbauer): Gegenbauer (ultraspherical) polynomial
///   $C_n^{(\alpha)}$
///
/// [^DLMF-quad]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/3.5.v>.
///
/// [^DLMF-op]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.3.T1>.
#[must_use]
pub fn roots_gegenbauer(n: usize, alpha: f64) -> (Vec<f64>, Vec<f64>) {
    check_n(n);
    assert!(alpha > -0.5, "alpha must be greater than -0.5");
    gegenbauer(n, alpha, Dd::new(alpha) - 0.5)
}

/// Gegenbauer rule with the unrounded Jacobi exponent `a = alpha - 1/2`.
fn gegenbauer(n: usize, alpha: f64, a: Dd) -> (Vec<f64>, Vec<f64>) {
    // Unlike in SciPy, a subnormal alpha is treated as 0, where `C_n` at the central root would
    // underflow.
    if alpha.abs() < f64::MIN_POSITIVE {
        // C(n,0,x) == 0 uniformly, however, as alpha->0, C(n,alpha,x)->T(n,x)
        return roots_chebyshev_t(n);
    }

    // Unlike in SciPy, `B(1/2, alpha + 1/2)` doesn't overflow, so it needs no approximation for
    // large alpha.
    let mu0 = || crate::beta(0.5, alpha + 0.5);
    let an = |_| 0.0;
    let bn = |k: f64| {
        if k == 1.0 {
            // the general case, without the cancelling factors `2 alpha` for small alpha
            (1.0 / (2.0 * (1.0 + alpha))).sqrt()
        } else {
            (k * (k + 2.0 * alpha - 1.0) / (4.0 * (k + alpha) * (k + alpha - 1.0))).sqrt()
        }
    };
    // Unlike in SciPy, bypass the public evaluator to retain first differences for quadrature.
    let f = |n: i32, x| eval_gegenbauer_l::<false>(i64::from(n), alpha, x);
    let delta = 2.0 * alpha + 1.0;
    // Unlike in SciPy, normalize the near-endpoint weights by total mass minus
    // the interior weights. Up to δ = 1/8 the two endpoints carry at least 1/34
    // of the total mass for every supported degree.
    if n > 1 && delta <= 0.125 {
        let mu0 = mu0();
        let ni = i32::try_from(n).expect("n is too large");
        let degree = f64::from(ni);
        let gap = delta / (degree * (degree - 1.0 + delta));
        let at_one = (lgam_ratio(degree, delta) - lgam1p(delta)).exp();
        let slope = |x: f64| {
            let value = gegenbauer_normalized(i64::from(ni - 1), alpha + 1.0, x.abs());
            if x < 0.0 && n.is_multiple_of(2) {
                -value
            } else {
                value
            }
        };
        // Unlike in SciPy, use the shifted Gegenbauer derivative (DLMF 18.9.19) near α = -1/2.
        let df = |_, x| 2.0 * alpha * at_one * slope(x);
        let (mut x, dx) = refined_roots(ni, an, bn, f, df);
        // Gaussian weight prefactor with the normalized Gegenbauer slope.
        let norm = mu0 * gap / at_one;
        let mut w = vec![0.0; n];
        for j in 1..n.div_ceil(2) {
            let k = n - 1 - j;
            let (difference, error) = two_sum(x[k], -x[j]);
            let xi = 0.5 * difference;
            let dxi = 0.5 * (error + (dx[k] - dx[j]));
            let s = one_minus_x2(xi, dxi);
            let df = slope(xi) * (1.0 + delta * xi * dxi / s);
            w[j] = norm / s / df / df;
            w[k] = w[j];
            (x[j], x[k]) = (-xi, xi);
        }
        w[0] = 0.5 * (mu0 - w[1..n - 1].iter().sum::<f64>());
        w[n - 1] = w[0];
        let outer = if delta <= f64::EPSILON.sqrt() {
            // Unlike in SciPy, use the first two Taylor terms for the outer root's gap.
            let curvature = 0.5 * (degree - 1.0) * (degree + delta) / (2.0 + delta);
            1.0 - gap.mul_add(gap * curvature, gap)
        } else {
            0.5 * (x[n - 1] - x[0])
        };
        (x[0], x[n - 1]) = (-outer, outer);
        return (x, w);
    }
    if let Some(rule) = jacobi_weights(n, a, a, Symmetric) {
        return rule;
    }
    let df = |n: i32, x: f64| {
        let c = f64::from(n);
        (-c * x * f(n, x) + ((c - 1.0) + 2.0 * alpha) * f(n - 1, x)) / one_minus_x2(x, 0.0)
    };
    gen_roots_and_weights(n, mu0(), an, bn, f, df, |x| -(2.0 * alpha + 1.0) * x, Symmetric)
}

/// Legendre quadrature rules distinguished by their interval and fixed endpoints.
#[derive(Clone, Copy)]
enum Legendre {
    Gauss,
    Shifted,
    Lobatto,
    Radau,
}

impl Legendre {
    /// Jacobi exponents and weight constant `2^(a+b+1) (n+a)! (n+b)! / (n! (n+a+b)!)`.
    fn jacobi(self, n: f64) -> (f64, f64, Dd) {
        match self {
            Self::Gauss => (0.0, 0.0, Dd::new(2.0)),
            Self::Shifted => (0.0, 0.0, Dd::ONE), // Half the interval length.
            Self::Lobatto => (1.0, 1.0, Dd::new(8.0 * (n + 1.0)) / (n + 2.0)),
            Self::Radau => (0.0, 1.0, Dd::new(4.0)),
        }
    }

    /// Multiply the Jacobi denominator by the factors for the fixed endpoints.
    fn weight_factor(self, sigma: Dd, y: Dd) -> Dd {
        match self {
            Self::Gauss | Self::Shifted => sigma,
            Self::Lobatto => sigma * sigma,
            Self::Radau => sigma * (2.0 - y),
        }
    }
}

/// Newton iteration near `t = 1`. Return the last iterate, correction and slope.
fn legendre_step(c: &[Dd]) -> (Dd, Dd, Dd) {
    // Cap at ceil(log2(53)) iterations: quadratic convergence doubles the correct bits.
    const MAX_STEPS: usize = 6;
    let mut t = 1.0;
    for _ in 0..MAX_STEPS {
        let [p, dp] = horner_with_derivative(c, [0.0; 2], t);
        let step = p / dp;
        t -= step;
        // Near a simple root the remaining error is O(step^2), so finish in double-double.
        if step.abs() < f64::EPSILON.sqrt() {
            break;
        }
    }
    let [p, dp] = horner_with_derivative(c, [Dd::ZERO; 2], t.into());
    (Dd::new(t), -p.quick_div(dp), dp)
}

/// The `m` free nodes of a Legendre rule, from the zeros of `P_m^(a,b)`.
fn legendre_rule(m: usize, rule: Legendre) -> (Vec<f64>, Vec<f64>) {
    // One root spacing is about pi in phase; pi^40 / 40! < 1e-27.
    const ORDER: usize = 40;

    // Unlike in SciPy, step from root to root with the Jacobi equation (DLMF Table 18.8.1).
    // Keep the distance y = 1 - x and slope in double-double to limit accumulated roundoff.
    let n = f64::from(i32::try_from(m).expect("n is too large"));
    let (a, b, scale) = rule.jacobi(n);
    let tau = |y: Dd| (1.0 - y) * (a + b + 2.0) + (a - b);
    let mut lambda = [Dd::ZERO; ORDER];
    let mut step = [(Dd::ZERO, Dd::ZERO); ORDER];
    for (k, l) in lambda.iter_mut().take(m).enumerate() {
        let j = k as f64;
        *l = Dd::new(n - j) * (n + j + a + b + 1.0) * Dd::recip_small(k as u32 + 1);
        let inv = Dd::recip_small(k as u32 + 2);
        step[k] = (inv, *l * inv);
    }
    let angle = PI / (n + (a + b + 1.0) / 2.0);
    let chord = 2.0 * (angle / 2.0).sin();
    let mut x = vec![0.0; m];
    let mut w = vec![0.0; m];
    let (mut y, mut slope) = (Dd::ZERO, Dd::ZERO);
    let mut c = [Dd::ZERO; ORDER + 1];
    let c = &mut c[..=m.min(ORDER)];
    let count = if a == b { m.div_ceil(2) } else { m };
    for index in 1..=count {
        // Expand P(1 - y - h t) in t, estimating h from successive phases (DLMF 18.15.4_5).
        let theta = angle * (index as f64 + a / 2.0 - 0.25);
        let h;
        if index <= 2 {
            // Stepping farther than the first root's distance to y = 0 amplifies roundoff.
            y = Dd::ZERO;
            h = Dd::new(2.0 * (theta / 2.0).sin().powi(2));
            c[0] = Dd::new(1.0 + a * n);
            for k in 0..c.len() - 1 {
                c[k + 1] = -c[k] * h * lambda[k] / (2.0 * (k as f64 + a + 1.0));
            }
        } else {
            h = Dd::new(chord * (theta - angle / 2.0).sin());
            c[0] = Dd::ZERO;
            c[1] = slope * h;
            // Split (tau + 2k x) / (k + 2) into 2x + (tau - 4x) / (k + 2).
            let r = -h.quick_div(y * (2.0 - y));
            let u = r * (1.0 - y).mul_pwr2(2.0);
            let v = r * tau(y) - u.mul_pwr2(2.0);
            let rh = r * h;
            for k in 0..c.len() - 2 {
                let (inv, l) = step[k];
                c[k + 2] = (u + v * inv) * c[k + 1] + (rh * l) * c[k];
            }
        }
        let (t, dt, dp) = legendre_step(c);
        let dy = h * dt;
        y = y + h * t + dy;
        // Correct the slope for the last Newton step, as in gen_roots_and_weights.
        let s = y * (2.0 - y);
        slope = dp.quick_div(h) * (1.0 - (tau(y) * dy).quick_div(s));
        let (i, j) = (index - 1, m - index);
        let factor = rule.weight_factor(s, y);
        w[j] = scale.quick_div(factor * slope * slope).hi;
        if a == b {
            w[i] = w[j];
        }
        match rule {
            Legendre::Radau => x[j] = (1.0 - y).hi,
            Legendre::Gauss | Legendre::Lobatto => {
                x[j] = (1.0 - y).hi;
                x[i] = if i == j { 0.0 } else { -x[j] };
            },
            Legendre::Shifted => {
                // Unlike in SciPy, shift before rounding the node near -1.
                x[j] = (2.0 - y).hi / 2.0;
                x[i] = y.hi / 2.0;
            },
        }
    }
    (x, w)
}

/// Gauss-Legendre quadrature
///
/// Corresponds to [`scipy.special.roots_legendre`][docs].
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.roots_legendre.html
///
/// # Definition
///
/// Nodes $x_i$ (zeros of $P_n$ in ascending order) and weights $w_i$ of the $n$-point Gauss
/// quadrature [^DLMF-quad]
///
/// $$
/// \int\_{-1}^1 f(x) \dd x \approx \sum\_{i=1}^n w_i f(x_i)
/// $$
///
/// exact for polynomials of degree at most $2n - 1$ [^DLMF-op].
///
/// # Panics
/// - if `n` is zero
///
/// # See also
/// - [`eval_legendre`](crate::eval_legendre): Legendre polynomial $P_n$
///
/// [^DLMF-quad]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/3.5.v>.
///
/// [^DLMF-op]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.3.T1>.
#[must_use]
pub fn roots_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    check_n(n);
    legendre_rule(n, Legendre::Gauss)
}

/// Gauss-Lobatto-Legendre quadrature
///
/// # Definition
///
/// Nodes $x_i$ ($-1$, zeros of $P_{n-1}\'$ in ascending order, and $1$) and weights $w_i$ of the
/// $n$-point Gauss-Lobatto quadrature [^AS]
///
/// $$
/// \int\_{-1}^1 f(x) \dd x \approx \sum\_{i=1}^n w_i f(x_i)
/// $$
///
/// exact for polynomials of degree at most $2n - 3$.
///
/// # Panics
/// - if `n` is less than two
///
/// # See also
/// - [`roots_legendre`]: Gauss-Legendre quadrature
/// - [`roots_legendre_radau`]: Gauss-Radau-Legendre quadrature
///
/// [^AS]: M. Abramowitz and I. A. Stegun, *Handbook of Mathematical Functions* (1964), eq. 25.4.32.
#[must_use]
pub fn roots_legendre_lobatto(n: usize) -> (Vec<f64>, Vec<f64>) {
    assert!(n >= 2, "n must be at least two");
    if n == 2 {
        return (vec![-1.0, 1.0], vec![1.0, 1.0]);
    }
    let nf = f64::from(i32::try_from(n).expect("n is too large"));
    let endpoint = 2.0 / (nf * (nf - 1.0));
    let (mut x, mut w) = legendre_rule(n - 2, Legendre::Lobatto);
    x.insert(0, -1.0);
    x.push(1.0);
    w.insert(0, endpoint);
    w.push(endpoint);
    (x, w)
}

/// Gauss-Radau-Legendre quadrature
///
/// # Definition
///
/// Nodes $x_i$ ($-1$ and zeros of $P_{n-1}^{(0,1)}$ in ascending order) and weights $w_i$ of the
/// $n$-point Gauss-Radau quadrature [^AS]
///
/// $$
/// \int\_{-1}^1 f(x) \dd x \approx \sum\_{i=1}^n w_i f(x_i)
/// $$
///
/// exact for polynomials of degree at most $2n - 2$.
///
/// # Panics
/// - if `n` is zero
///
/// # See also
/// - [`roots_legendre`]: Gauss-Legendre quadrature
/// - [`roots_legendre_lobatto`]: Gauss-Lobatto-Legendre quadrature
///
/// [^AS]: M. Abramowitz and I. A. Stegun, *Handbook of Mathematical Functions* (1964), eq. 25.4.31.
#[must_use]
pub fn roots_legendre_radau(n: usize) -> (Vec<f64>, Vec<f64>) {
    check_n(n);
    if n == 1 {
        return (vec![-1.0], vec![2.0]);
    }
    let nf = f64::from(i32::try_from(n).expect("n is too large"));
    let endpoint = 2.0 / (nf * nf);
    let (mut x, mut w) = legendre_rule(n - 1, Legendre::Radau);
    x.insert(0, -1.0);
    w.insert(0, endpoint);
    (x, w)
}

/// Gauss-Legendre (shifted) quadrature
///
/// Corresponds to [`scipy.special.roots_sh_legendre`][docs].
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.roots_sh_legendre.html
///
/// # Definition
///
/// Nodes $x_i$ (zeros of $P_n^*$ in ascending order) and weights $w_i$ of the $n$-point Gauss
/// quadrature [^DLMF-quad]
///
/// $$
/// \int\_0^1 f(x) \dd x \approx \sum\_{i=1}^n w_i f(x_i)
/// $$
///
/// exact for polynomials of degree at most $2n - 1$ [^DLMF-op].
///
/// # Panics
/// - if `n` is zero
///
/// # See also
/// - [`eval_sh_legendre`](crate::eval_sh_legendre): Shifted Legendre polynomial $P_n^*$
///
/// [^DLMF-quad]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/3.5.v>.
///
/// [^DLMF-op]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.3.T1>.
#[must_use]
pub fn roots_sh_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    check_n(n);
    legendre_rule(n, Legendre::Shifted)
}

/// Gauss-Chebyshev (first kind) quadrature
///
/// Corresponds to [`scipy.special.roots_chebyt`][docs].
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.roots_chebyt.html
///
/// # Definition
///
/// Nodes $x_i$ (zeros of $T_n$ in ascending order) and weights $w_i$ of the $n$-point Gauss
/// quadrature [^DLMF-quad]
///
/// $$
/// \int\_{-1}^1 \frac{f(x)}{\sqrt{1 - x^2}} \dd x \approx \sum\_{i=1}^n w_i f(x_i)
/// $$
///
/// exact for polynomials of degree at most $2n - 1$ [^DLMF-op].
///
/// # Panics
/// - if `n` is zero
///
/// # See also
/// - [`eval_chebyshev_t`](crate::eval_chebyshev_t): Chebyshev polynomial of the first kind $T_n$
///
/// [^DLMF-quad]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/3.5.v>.
///
/// [^DLMF-op]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.3.T1>.
#[doc(alias = "roots_chebyt")]
#[must_use]
pub fn roots_chebyshev_t(n: usize) -> (Vec<f64>, Vec<f64>) {
    check_n(n);
    let m = n as f64;
    // `sin(pi k / (2n))` for `k = 1 - n, 3 - n, ..., n - 1`
    let x = (0..n).map(|i| crate::sinpi((2.0 * i as f64 + 1.0 - m) / (2.0 * m)));
    (x.collect(), vec![PI / m; n])
}

/// Gauss-Chebyshev (second kind) quadrature
///
/// Corresponds to [`scipy.special.roots_chebyu`][docs].
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.roots_chebyu.html
///
/// # Definition
///
/// Nodes $x_i$ (zeros of $U_n$ in ascending order) and weights $w_i$ of the $n$-point Gauss
/// quadrature [^DLMF-quad]
///
/// $$
/// \int\_{-1}^1 f(x) \sqrt{1 - x^2} \dd x \approx \sum\_{i=1}^n w_i f(x_i)
/// $$
///
/// exact for polynomials of degree at most $2n - 1$ [^DLMF-op].
///
/// # Panics
/// - if `n` is zero
///
/// # See also
/// - [`eval_chebyshev_u`](crate::eval_chebyshev_u): Chebyshev polynomial of the second kind $U_n$
///
/// [^DLMF-quad]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/3.5.v>.
///
/// [^DLMF-op]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.3.T1>.
#[doc(alias = "roots_chebyu")]
#[must_use]
pub fn roots_chebyshev_u(n: usize) -> (Vec<f64>, Vec<f64>) {
    check_n(n);
    let m = n as f64 + 1.0;
    // Unlike in SciPy, `cos(t)` and `sin(t)` with `t = pi k / (n + 1)` are `sinpi` of arguments in
    // `[-1/2, 1/2]`, as in `roots_chebyshev_t`, which is more accurate near `t = 0` and `t = pi`.
    let rule = (1..=n).rev().map(|k| {
        let sin = crate::sinpi(k.min(n + 1 - k) as f64 / m);
        (crate::sinpi((m - 2.0 * k as f64) / (2.0 * m)), PI * sin * sin / m)
    });
    rule.unzip()
}

/// Gauss-Chebyshev (first kind) quadrature on $[-2, 2]$
///
/// Corresponds to [`scipy.special.roots_chebyc`][docs].
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.roots_chebyc.html
///
/// # Definition
///
/// Nodes $x_i$ (zeros of $C_n(x) = 2 T_n(x / 2)$ in ascending order) and weights $w_i$ of the
/// $n$-point Gauss quadrature [^DLMF]
///
/// $$
/// \int\_{-2}^2 \frac{f(x)}{\sqrt{1 - (x / 2)^2}} \dd x \approx \sum\_{i=1}^n w_i f(x_i)
/// $$
///
/// exact for polynomials of degree at most $2n - 1$ [^AS].
///
/// # Panics
/// - if `n` is zero
///
/// # See also
/// - [`eval_chebyshev_c`](crate::eval_chebyshev_c): Chebyshev polynomial of the first kind $C_n$
///   on $[-2, 2]$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/3.5.v>.
///
/// [^AS]: M. Abramowitz and I. A. Stegun, *Handbook of Mathematical Functions* (1964), eq. 22.2.6.
#[doc(alias = "roots_chebyc")]
#[must_use]
pub fn roots_chebyshev_c(n: usize) -> (Vec<f64>, Vec<f64>) {
    scale(roots_chebyshev_t(n), 2.0)
}

/// Gauss-Chebyshev (second kind) quadrature on $[-2, 2]$
///
/// Corresponds to [`scipy.special.roots_chebys`][docs].
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.roots_chebys.html
///
/// # Definition
///
/// Nodes $x_i$ (zeros of $S_n(x) = U_n(x / 2)$ in ascending order) and weights $w_i$ of the
/// $n$-point Gauss quadrature [^DLMF]
///
/// $$
/// \int\_{-2}^2 f(x) \sqrt{1 - (x / 2)^2} \dd x \approx \sum\_{i=1}^n w_i f(x_i)
/// $$
///
/// exact for polynomials of degree at most $2n - 1$ [^AS].
///
/// # Panics
/// - if `n` is zero
///
/// # See also
/// - [`eval_chebyshev_s`](crate::eval_chebyshev_s): Chebyshev polynomial of the second kind $S_n$
///   on $[-2, 2]$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/3.5.v>.
///
/// [^AS]: M. Abramowitz and I. A. Stegun, *Handbook of Mathematical Functions* (1964), eq. 22.2.7.
#[doc(alias = "roots_chebys")]
#[must_use]
pub fn roots_chebyshev_s(n: usize) -> (Vec<f64>, Vec<f64>) {
    scale(roots_chebyshev_u(n), 2.0)
}

/// Gauss-Chebyshev (first kind, shifted) quadrature
///
/// Corresponds to [`scipy.special.roots_sh_chebyt`][docs].
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.roots_sh_chebyt.html
///
/// # Definition
///
/// Nodes $x_i$ (zeros of $T_n^*(x) = T_n(2x - 1)$ in ascending order) and weights $w_i$ of the
/// $n$-point Gauss quadrature [^DLMF-quad]
///
/// $$
/// \int\_0^1 \frac{f(x)}{\sqrt{x - x^2}} \dd x \approx \sum\_{i=1}^n w_i f(x_i)
/// $$
///
/// exact for polynomials of degree at most $2n - 1$ [^DLMF-op].
///
/// # Panics
/// - if `n` is zero
///
/// # See also
/// - [`eval_sh_chebyshev_t`](crate::eval_sh_chebyshev_t): Shifted Chebyshev polynomial of the
///   first kind $T_n^*$
///
/// [^DLMF-quad]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/3.5.v>.
///
/// [^DLMF-op]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.3.T1>.
#[doc(alias = "roots_sh_chebyt")]
#[must_use]
pub fn roots_sh_chebyshev_t(n: usize) -> (Vec<f64>, Vec<f64>) {
    let (_, w) = roots_chebyshev_t(n);
    let m = n as f64;
    // Unlike in SciPy, the nodes are `sin(t / 2 + pi / 4)^2` instead of `(1 + sin(t)) / 2`, with
    // `sin(t)` the nodes of `roots_chebyshev_t`, which cancels near 0.
    let x = (0..n).map(|i| crate::sinpi((2.0 * i as f64 + 1.0) / (4.0 * m)).powi(2));
    (x.collect(), w)
}

/// Gauss-Chebyshev (second kind, shifted) quadrature
///
/// Corresponds to [`scipy.special.roots_sh_chebyu`][docs].
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.roots_sh_chebyu.html
///
/// # Definition
///
/// Nodes $x_i$ (zeros of $U_n^*(x) = U_n(2x - 1)$ in ascending order) and weights $w_i$ of the
/// $n$-point Gauss quadrature [^DLMF-quad]
///
/// $$
/// \int\_0^1 f(x) \sqrt{x - x^2} \dd x \approx \sum\_{i=1}^n w_i f(x_i)
/// $$
///
/// exact for polynomials of degree at most $2n - 1$ [^DLMF-op].
///
/// # Panics
/// - if `n` is zero
///
/// # See also
/// - [`eval_sh_chebyshev_u`](crate::eval_sh_chebyshev_u): Shifted Chebyshev polynomial of the
///   second kind $U_n^*$
///
/// [^DLMF-quad]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/3.5.v>.
///
/// [^DLMF-op]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.3.T1>.
#[doc(alias = "roots_sh_chebyu")]
#[must_use]
pub fn roots_sh_chebyshev_u(n: usize) -> (Vec<f64>, Vec<f64>) {
    let (_, w) = roots_chebyshev_u(n);
    let m = n as f64 + 1.0;
    // Unlike in SciPy, the nodes are `cos(t / 2)^2` instead of `(1 + cos(t)) / 2`, with `cos(t)`
    // the nodes of `roots_chebyshev_u`, which cancels near 0.
    let x = (1..=n).map(|k| crate::sinpi(k as f64 / (2.0 * m)).powi(2));
    // the weights sum to `B(3/2, 3/2) = pi/8` instead of `pi/2`
    (x.collect(), w.into_iter().map(|wi| wi / 4.0).collect())
}

/// Gauss-generalized Laguerre quadrature
///
/// Corresponds to [`scipy.special.roots_genlaguerre`][docs].
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.roots_genlaguerre.html
///
/// # Definition
///
/// Nodes $x_i$ (zeros of $L_n^{(\alpha)}$ in ascending order) and weights $w_i$ of the $n$-point
/// Gauss quadrature [^DLMF-quad]
///
/// $$
/// \int\_0^\infty f(x) x^\alpha e^{-x} \dd x \approx \sum\_{i=1}^n w_i f(x_i)
/// $$
///
/// exact for polynomials of degree at most $2n - 1$, for $\alpha > -1$ [^DLMF-op].
///
/// # Panics
/// - if `n` is zero
/// - if $\alpha \le -1$
///
/// # See also
/// - [`eval_genlaguerre`]: Generalized Laguerre polynomial $L_n^{(\alpha)}$
///
/// [`eval_genlaguerre`]: crate::eval_genlaguerre
///
/// [^DLMF-quad]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/3.5.v>.
///
/// [^DLMF-op]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.3.T1>.
#[must_use]
pub fn roots_genlaguerre(n: usize, alpha: f64) -> (Vec<f64>, Vec<f64>) {
    check_n(n);
    assert!(alpha > -1.0, "alpha must be greater than -1");

    let mu0 = gamma(alpha + 1.0);
    if n == 1 {
        return (vec![alpha + 1.0], vec![mu0]);
    }
    // Unlike in SciPy, the weights can be finite where `mu0` overflows (α > 170.6), but not where
    // it exceeds `2^i32::MAX`, as for α > 1e9.
    let mass = if mu0.is_finite() {
        Dd::new(mu0).frexp()
    } else {
        ln_gamma(Dd::new(alpha.min(1e9)) + 1.0).map_or((Dd::NAN, 0), |(l, _, _)| exp_frexp(l))
    };
    laguerre_rule(n, alpha.into(), mass)
}

/// A zero `x` of `L_n^(alpha)`, and its derivative `2^e dp` there, up to a factor that all zeros
/// have in common
struct LaguerreZero {
    x: Dd,
    dp: Dd,
    e: i32,
}

/// The function `u = x^(b / 2) exp(-x / 2) L_n^(b - 1)(x)`, with `kappa = n + b / 2`, the `n` rows
/// of the Jacobi matrix, and `c = n (n + b - 1)` of the next row (DLMF Table 18.9.2)
struct Laguerre {
    b: Dd,
    kappa: Dd,
    rows: Vec<(Dd, Dd)>,
    c: Dd,
}

impl Laguerre {
    /// `u'' / u = 1/4 - kappa / x + b (b - 2) / (4 x^2)` (DLMF Table 18.8.1)
    fn curvature(&self, x: Dd) -> Dd {
        let r = Dd::ONE.quick_div(x);
        ((self.b * (self.b - 2.0)).mul_pwr2(0.25) * r - self.kappa) * r + 0.25
    }

    /// The zero near `x + h`, from the recurrence of the monic `p_n`
    fn zero_near(&self, x: Dd, h: f64) -> LaguerreZero {
        // x u' / u = kappa - x / 2 + c p_(n-1) / p_n (DLMF 18.9.14 and 18.9.23)
        let h = newton(h, |h| {
            let x = x.hi + h;
            let ratio = self.rows.iter().fold(1.0, |r, (d, s)| x - d.hi - s.hi / r);
            x / (self.kappa.hi - 0.5 * x + self.c.hi / ratio)
        });
        let x = x + h;
        let (prev, p, e) = monic_recurrence(&self.rows, x);
        // (`p` is scaled by twice the factor of `prev`)
        let factor = self.kappa - x.mul_pwr2(0.5);
        let du = Dd::dot([(factor, p), (self.c.mul_pwr2(2.0), prev)]).quick_div(x);
        let (zero, du) = refined_zero(x, [p, du], self.curvature(x).hi);
        // without the factor x^(b / 2) exp(-x / 2), relative to its value at x
        let dp = du - du * (0.5 * (self.b.hi / x.hi - 1.0) * (zero - x).hi);
        LaguerreZero { x: zero, dp, e }
    }

    /// The zero after the given one, near `x + h`, from the Taylor series of `u` about `x`
    fn next_zero(&self, &LaguerreZero { x, dp, e }: &LaguerreZero, h: f64) -> LaguerreZero {
        let r = Dd::ONE.quick_div(x);
        // u'(x) = dp, for the factor x^(b / 2) exp(-x / 2) relative to its value at x. (1 + r h)^2
        // u'' = (u''(x) / u(x) + q1 h + q2 h^2) u at x + h
        let r2 = r * r;
        let (q1, q2) = ((0.5 - self.kappa * r) * r, r2.mul_pwr2(0.25));
        let c = taylor([self.curvature(x), q1, q2, -r2, r.mul_pwr2(-2.0)], [Dd::ZERO, dp]);
        let (zero, du) = taylor_zero(&c, x, h, |x| self.curvature(x).hi);
        // without that factor at the next zero
        let (m, k) = exp_frexp((zero - x - self.b * ln_dd(zero.quick_div(x))).mul_pwr2(0.5));
        // (`dp` would overflow after thousands of zeros otherwise)
        let (dp, shift) = (du * m).frexp();
        let e = e + k + shift;
        LaguerreZero { x: zero, dp, e }
    }
}

/// The Gauss-Laguerre rule for `n > 1`, with the weights summing to `s 2^e` for `mass = (s, e)`
fn laguerre_rule(n: usize, alpha: Dd, mass: (Dd, i32)) -> (Vec<f64>, Vec<f64>) {
    // Unlike in SciPy, which uses Golub-Welsch, step from zero to zero as in `hermite_rule`.
    let (b, m) = (alpha + 1.0, n as f64);
    let kappa = b.mul_pwr2(0.5) + m;
    let squared = |k| (alpha + k) * k;
    let row = |k| (b + 2.0 * k, squared(k));
    let rows = (0..n).map(|k| row(k as f64)).collect();
    let u = Laguerre {
        b,
        kappa,
        rows,
        c: squared(m),
    };
    // Start just below the first zero x: 1 / x is less than the sum m / b of the reciprocal zeros,
    // and for large b, u is like Ai(-t) with t = 0 at about the turning point y. The first zero is
    // at t = 2.34, and `airy` is at t = 1.89.
    let b = b.hi;
    let y = (b / ((m + b).sqrt() + m.sqrt())).powi(2);
    let airy = 3.0 * (y * y / (4.0 * (m * (m + b)).sqrt())).cbrt();
    let mut zeros = vec![u.zero_near(Dd::new((y + airy).max(b / m)), 0.0)];
    // half a period of cos(sqrt(4 kappa x)), which is like u next to 0
    let c = PI / (4.0 * kappa.hi).sqrt();
    let mut h = c * (2.0 * zeros[0].x.hi.sqrt() + c);
    for i in 1..n {
        let zero = &zeros[i - 1];
        // half a period halfway to the next zero, estimated from the previous distance
        h = PI / (-u.curvature(zero.x + 0.5 * h).hi).sqrt();
        // (the recurrence takes n steps, and the series only converges for h < x)
        zeros.push(if n < TAYLOR_TERMS || h > zero.x.hi / 3.0 {
            u.zero_near(zero.x, h)
        } else {
            u.next_zero(zero, h)
        });
    }
    let weight = |zero: &LaguerreZero| {
        let (w, e) = Dd::ONE.quick_div(zero.x * zero.dp * zero.dp).frexp();
        (w, e - 2 * zero.e)
    };
    let weights: Vec<_> = zeros.iter().map(weight).collect();
    let w = normalized(&weights, mass).unwrap_or_else(|| vec![f64::NAN; n]);
    (zeros.iter().map(|zero| zero.x.hi).collect(), w)
}

/// Gauss-Laguerre quadrature
///
/// Corresponds to [`scipy.special.roots_laguerre`][docs].
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.roots_laguerre.html
///
/// # Definition
///
/// Nodes $x_i$ (zeros of $L_n$ in ascending order) and weights $w_i$ of the $n$-point Gauss
/// quadrature [^DLMF-quad]
///
/// $$
/// \int\_0^\infty f(x) e^{-x} \dd x \approx \sum\_{i=1}^n w_i f(x_i)
/// $$
///
/// exact for polynomials of degree at most $2n - 1$ [^DLMF-op].
///
/// # Panics
/// - if `n` is zero
///
/// # See also
/// - [`eval_laguerre`](crate::eval_laguerre): Laguerre polynomial $L_n$
///
/// [^DLMF-quad]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/3.5.v>.
///
/// [^DLMF-op]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.3.T1>.
#[must_use]
pub fn roots_laguerre(n: usize) -> (Vec<f64>, Vec<f64>) {
    roots_genlaguerre(n, 0.0)
}

/// Gauss-Hermite (physicists') quadrature
///
/// Corresponds to [`scipy.special.roots_hermite`][docs].
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.roots_hermite.html
///
/// # Definition
///
/// Nodes $x_i$ (zeros of $H_n$ in ascending order) and weights $w_i$ of the $n$-point Gauss
/// quadrature [^DLMF-quad]
///
/// $$
/// \int\_{-\infty}^\infty f(x) e^{-x^2} \dd x \approx \sum\_{i=1}^n w_i f(x_i)
/// $$
///
/// exact for polynomials of degree at most $2n - 1$ [^DLMF-op].
///
/// # Panics
/// - if `n` is zero
///
/// # See also
/// - [`eval_hermite_h`]: Physicists' Hermite polynomial $H_n$
///
/// [`eval_hermite_h`]: crate::eval_hermite_h
///
/// [^DLMF-quad]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/3.5.v>.
///
/// [^DLMF-op]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.3.T1>.
#[doc(alias = "roots_hermite")]
#[must_use]
pub fn roots_hermite_h(n: usize) -> (Vec<f64>, Vec<f64>) {
    check_n(n);
    hermite_rule(n, Dd::ONE)
}

/// Gauss-Hermite (probabilists') quadrature
///
/// Corresponds to [`scipy.special.roots_hermitenorm`][docs].
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.roots_hermitenorm.html
///
/// # Definition
///
/// Nodes $x_i$ (zeros of $He_n$ in ascending order) and weights $w_i$ of the $n$-point Gauss
/// quadrature [^DLMF-quad]
///
/// $$
/// \int\_{-\infty}^\infty f(x) e^{-x^2 / 2} \dd x \approx \sum\_{i=1}^n w_i f(x_i)
/// $$
///
/// exact for polynomials of degree at most $2n - 1$ [^DLMF-op].
///
/// # Panics
/// - if `n` is zero
///
/// # See also
/// - [`eval_hermite_he`]: Probabilists' (normalized) Hermite polynomial $He_n$
///
/// [`eval_hermite_he`]: crate::eval_hermite_he
///
/// [^DLMF-quad]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/3.5.v>.
///
/// [^DLMF-op]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.3.T1>.
#[doc(alias = "roots_hermitenorm")]
#[must_use]
pub fn roots_hermite_he(n: usize) -> (Vec<f64>, Vec<f64>) {
    check_n(n);
    hermite_rule(n, Dd::SQRT_2)
}

/// The number of terms of the Taylor series in [`taylor_zero`], and how many of them are computed
/// in double-double. For a step to the next zero, the terms of the derivative are below 1e-19 of
/// its value from the 43rd on, and below 1e-3 of it from the 17th, so f64 suffices for the latter.
/// In [`laguerre_rule`], this holds for `h <= x / 3`, as the series only converges for `|h| < x`.
const TAYLOR_TERMS: usize = 44;
const TAYLOR_DD_TERMS: usize = 16;

/// The Taylor coefficients about `x` of the solution `u` of
/// `u'' = (q[0] + q[1] h + q[2] h^2) u + (q[3] h^2 + q[4] h) u''` at `x + h`, with the first `N` of
/// these terms and the given `u(x)` and `u'(x)`
fn taylor<const N: usize>(q: [Dd; N], [u, du]: [Dd; 2]) -> [Dd; TAYLOR_TERMS] {
    // the coefficients of u and u'', after two zeros
    let mut c = [Dd::ZERO; TAYLOR_TERMS + 2];
    let mut d = [Dd::ZERO; TAYLOR_TERMS];
    (c[2], c[3]) = (u, du);
    for degree in 2..TAYLOR_TERMS {
        let [c4, c3, c2] = [c[degree - 2], c[degree - 1], c[degree]];
        let shifted = [c2, c3, c4, d[degree - 2], d[degree - 1]];
        let terms: [_; N] = from_fn(|i| (q[i], shifted[i]));
        let divisor = degree * (degree - 1);
        (d[degree], c[degree + 2]) = if degree < TAYLOR_DD_TERMS {
            let d = Dd::dot(terms);
            (d, d * Dd::recip_small(divisor as u32))
        } else {
            let d = terms.iter().map(|(a, b)| a.hi * b.hi).sum::<f64>();
            (d.into(), Dd::new(d / divisor as f64))
        };
    }
    from_fn(|k| c[k + 2])
}

/// `[p(h), p'(h)]` for the polynomial `p` with the coefficients `c`, by Horner's method from the
/// `init` of the higher-order terms
fn horner_with_derivative<T>(c: &[Dd], init: [T; 2], h: T) -> [T; 2]
where
    T: Copy + From<Dd> + Add<Output = T> + Mul<Output = T>,
{
    c.iter()
        .rfold(init, |[p, dp], &ck| [p * h + ck.into(), dp * h + p])
}

/// The zero `h` of `u` near the given one by Newton's method, with the steps `u / u'`, where
/// `u'' = 0` at the zero
fn newton(mut h: f64, step: impl Fn(f64) -> f64) -> f64 {
    // The convergence is cubic: a step below h / 1024 leaves an error of about 1e-9 h, for the last
    // step in `refined_zero`.
    for _ in 0..8 {
        let step = step(h);
        h -= step;
        if step.abs() <= h / 1024.0 {
            break;
        }
    }
    h
}

/// The zero next to `x` and `u'` there by a Newton step in double-double, from `[u, u']` and
/// `u'' / u` at `x`
fn refined_zero(x: Dd, [u, du]: [Dd; 2], curvature: f64) -> (Dd, Dd) {
    let step = u.hi / du.hi;
    // u'(x - step) = u'(x) (1 - curvature step^2 / 2), as u'' = 0 at the zero
    (x - step, du - 0.5 * curvature * step * step * du.hi)
}

/// The zero near `x + h` and `u'` there, from the Taylor coefficients `c` of `u` about `x`
fn taylor_zero(c: &[Dd; TAYLOR_TERMS], x: Dd, h: f64, curvature: impl Fn(Dd) -> f64) -> (Dd, Dd) {
    let h = newton(h, |h| {
        let [u, du] = horner_with_derivative(c, [0.0; 2], h);
        u / du
    });
    let (head, tail) = c.split_at(TAYLOR_DD_TERMS);
    let init = horner_with_derivative(tail, [0.0; 2], h).map(Dd::new);
    let x = x + h;
    refined_zero(x, horner_with_derivative(head, init, h.into()), curvature(x))
}

/// The next zero after `x` of the solution `u` of `u'' = (x^2 - mu2) u` with the given `u(x)` and
/// `u'(x)`, and `u'` there, from the estimate `x + h`
fn hermite_step(mu2: f64, x: Dd, u: [Dd; 2], h: f64) -> (Dd, Dd) {
    let c = taylor([x * x - mu2, x.mul_pwr2(2.0), Dd::ONE], u);
    taylor_zero(&c, x, h, |x| x.hi * x.hi - mu2)
}

/// The Gauss-Hermite rule for `exp(-x^2)`, with the nodes and weights multiplied by `scale`
///
/// The nodes are the zeros of `u = exp(-x^2 / 2) H_n(x)`, which satisfies `u'' = (x^2 - 2 n - 1) u`
/// (DLMF Table 18.8.1), and the weights are proportional to `exp(-x^2) / u'^2` there.
fn hermite_rule(n: usize, scale: Dd) -> (Vec<f64>, Vec<f64>) {
    // Unlike in SciPy, which uses Golub-Welsch for n <= 150 and asymptotic expansions above, each
    // zero is found from the previous one (Glaser, Liu and Rokhlin, "A fast algorithm for the
    // calculation of the roots of special functions", SIAM J. Sci. Comput. 29 (2007),
    // <https://doi.org/10.1137/06067016X>), in double-double, as the relative error of a weight is
    // about 2 x^2 times that of its node.
    let mu2 = 2.0 * n as f64 + 1.0;
    // the first non-negative zero and u' there: 0 for odd n, else a quarter period after the
    // extremum at 0
    let (mut x, mut du) = if n % 2 == 1 {
        (Dd::ZERO, Dd::ONE)
    } else {
        hermite_step(mu2, Dd::ZERO, [Dd::ONE, Dd::ZERO], FRAC_PI_2 / mu2.sqrt())
    };
    let mut zeros = vec![(x, du)];
    for _ in 1..n.div_ceil(2) {
        // half a period at x, which is less than the distance to the next zero
        let h = PI / (mu2 - x.hi * x.hi).sqrt();
        (x, du) = hermite_step(mu2, x, [Dd::ZERO, du], h);
        zeros.push((x, du));
    }
    // the square roots of the weights up to a factor, as exp(-x^2) can underflow
    let sqrt_w = |&(x, du): &(Dd, Dd)| {
        let x2 = x * x;
        let e = (-0.5 * x2.hi).exp();
        (Dd::new(e) - 0.5 * e * x2.lo).quick_div(du)
    };
    let sqrt_w: Vec<Dd> = zeros.iter().map(sqrt_w).collect();
    // over all zeros: twice each, but once the 1 at x = 0
    let sum = Dd::dot(sqrt_w.iter().map(|&r| (r, r))).mul_pwr2(2.0) - (n % 2) as f64;
    let factor = scale * Dd::FRAC_PI_2.mul_pwr2(2.0).sqrt() / sum;
    let node_weight = |(&(x, _), r): (&(Dd, Dd), Dd)| ((x * scale).hi, (r * (r * factor)).hi);
    let half: Vec<(f64, f64)> = zeros.iter().zip(sqrt_w).map(node_weight).collect();
    let negative = half.iter().skip(n % 2).rev().map(|&(x, w)| (-x, w));
    negative.chain(half.iter().copied()).unzip()
}
