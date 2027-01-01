//! Translated from `scipy/special/_orthogonal.py` (scipy/scipy@7d279ba)
//!
//! - <https://github.com/scipy/scipy/blob/7d279ba/scipy/special/_orthogonal.py>
//!
//! The nodes are in ascending order, and the weights sum to the integral of the weight function.
//! Most weight functions are in [DLMF Table 18.3.1](https://dlmf.nist.gov/18.3.T1).

use core::array::from_fn;
use core::f64::consts::{FRAC_PI_2, LN_2, PI};
use core::ops::{Add, Mul};

use crate::consts::SQRT_EPSILON;
use crate::ext::{ln_dd, ln_gamma, scaled_gamma_ratio_dd};
use crate::utils::pow2;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, two_prod, two_sum};
use crate::xsf::cephes::gamma;

/// Changes of an exponent below this matter less than rounding, as they change the nodes and
/// weights by a factor of up to about `ln(n^2)` times as much (except for a node next to 0)
const NEGLIGIBLE: f64 = f64::EPSILON / 1024.0;

/// The rule for `f(x / s)` from the one for `f(x)`
fn scale((x, w): (Vec<f64>, Vec<f64>), s: f64) -> (Vec<f64>, Vec<f64>) {
    let x = x.into_iter().map(|xi| xi * s).collect();
    let w = w.into_iter().map(|wi| wi * s).collect();
    (x, w)
}

/// `(m, e)` with `m 2^e = exp(l)` and `|ln(m)| <= ln(2) / 2`
fn exp_frexp(l: Dd) -> (Dd, i32) {
    let e = (l.hi / LN_2).round();
    ((l - Dd::LN_2 * e).exp_reduced(), e as i32)
}

/// Panics if `n` is zero, like the `ValueError` in SciPy
fn check_n(n: usize) {
    assert!(n >= 1, "n must be a positive integer");
}

/// `(p_(n-1) 2^(n-1-e), p_n 2^(n-e), e)` at `z` for the monic polynomials
/// `p_(k+1) = (z - d_k) p_k - s_k p_(k-1)`, from the first two in this form and the rows
/// `(d_k, s_k)` of a Jacobi matrix
fn monic_recurrence(matrix: &[(Dd, Dd)], first: [Dd; 2], z: Dd) -> (Dd, Dd, i32) {
    // The binary exponent step of the recurrence, so that the squared slope stays normal.
    const RESCALE: i32 = 256;
    // Unlike in SciPy, keep the polynomials `p_k 2^k 2^-e` in range: for large exponents they
    // underflow at the middle roots and overflow at the outer ones.
    let [prev, f] = first;
    matrix.iter().fold((prev, f, 0), |(prev, f, e), &(d, s)| {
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
    // Unlike in SciPy, use the Legendre rule for negligible exponents. Only the middle node needs a
    // correction. The first diagonal entry of the Jacobi matrix shifts by (beta - alpha) / 2 to
    // first order, and the squared first component of the normalized eigenvector is w / 2.
    if alpha.abs().max(beta.abs()) < NEGLIGIBLE {
        let (mut x, w) = roots_legendre(n);
        if !n.is_multiple_of(2) {
            x[n / 2] = (beta - alpha) * (w[n / 2] * 0.25);
        }
        return (x, w);
    }
    let [p, q] = [alpha, beta].map(|v| Dd::new(v) + 1.0);
    if alpha == beta {
        gegenbauer(n, p)
    } else {
        jacobi_rule(n, [p, q], false)
    }
}

/// Panics if `n` is zero, or if `alpha <= -1` or `beta <= -1`, like the `ValueError` in SciPy
fn check_jacobi(n: usize, alpha: f64, beta: f64) {
    check_n(n);
    assert!(alpha > -1.0 && beta > -1.0, "alpha and beta must be greater than -1");
}

/// The Jacobi polynomials `P_k(1 - 2 x)`, which are orthogonal for `x^(p - 1) (1 - x)^(q - 1)` on
/// `(0, 1)`
struct Jacobi {
    p: Dd,
    q: Dd,
    /// `p (p - 2) / 4` and `q (q - 2) / 4`
    squares: [Dd; 2],
    /// `n (n + p + q - 1)`
    lambda: Dd,
    /// `lambda + p q / 2`
    kappa: Dd,
    /// `[d, b, c]` with `p_1 = x - d` and `p_2 = x^2 - b x + c`
    first: [Dd; 3],
    recurrence: Recurrence,
}

impl Jacobi {
    /// For the degree `n > 2`
    fn new(n: usize, p: Dd, q: Dd) -> Self {
        let (pq, m) = (p + q, n as f64);
        let t = |k: f64| pq + 2.0 * (k - 1.0);
        // the squared off-diagonal entries of the Jacobi matrix, times t + 1 (DLMF 18.9.2)
        let squared = |k: f64| {
            let (t, product) = (t(k), (p + (k - 1.0)) * (q + (k - 1.0)) * (pq + (k - 2.0)) * k);
            product.quick_div(t * t * (t - 1.0))
        };
        let row = |k: f64| {
            let d = ((p - q) * (pq - 2.0)).quick_div(t(k) * (t(k) + 2.0));
            (d.mul_pwr2(0.5) + 0.5, squared(k).quick_div(t(k) + 1.0))
        };
        // (DLMF 18.9.17)
        let recurrence = Recurrence {
            rows: (2..n).map(|k| row(k as f64)).collect(),
            slope: [p.mul_pwr2(0.5) + ((q + (m - 1.0)) * m).quick_div(t(m)), pq.mul_pwr2(0.5) + m],
            c: squared(m),
        };
        let b = (p + 1.0).quick_div(pq + 2.0);
        let first = [p.quick_div(pq), b.mul_pwr2(2.0), (b * p).quick_div(pq + 1.0)];
        let lambda = (pq + (m - 1.0)) * m;
        Self {
            p,
            q,
            squares: [p, q].map(|v| (v * (v - 2.0)).mul_pwr2(0.25)),
            lambda,
            kappa: lambda + (p * q).mul_pwr2(0.5),
            first,
            recurrence,
        }
    }

    /// The first `count` zeros, or those up to about `end`
    fn first_zeros(&self, count: usize, end: f64) -> Vec<Zero> {
        let p = self.p.hi;
        let (r, s) = (self.lambda.hi.sqrt(), (self.lambda + self.p * self.q).hi.sqrt());
        let y = 1.0 / (1.0 + ((r + s) / p).powi(2));
        let start = below_first_zero(p / (r * r), y, y * (1.0 - y), r * s);
        self.zeros(start, self.kappa.hi, count, end)
    }
}

impl Weighted for Jacobi {
    fn recurrence(&self) -> &Recurrence {
        &self.recurrence
    }

    fn first_polynomials(&self, x: Dd) -> [Dd; 2] {
        // The recurrence for k = 2 would cancel next to 0 for small p and q.
        let [d, b, c] = self.first;
        [(x - d).mul_pwr2(2.0), ((x - b) * x + c).mul_pwr2(4.0)]
    }

    fn first_ratio(&self, x: f64) -> f64 {
        // p_2 as in double-double, as it cancels for large p and q
        let [d, b, c] = self.first;
        let (y, dy) = two_sum(x, -b.hi);
        let (product, error) = two_prod(y, x);
        (product + c.hi + (error + (c.lo + (dy - b.lo) * x))) / (x - d.hi)
    }

    fn sigma(&self, x: Dd) -> Dd {
        x * (1.0 - x)
    }

    fn curvature(&self, x: Dd) -> f64 {
        let (r, s) = (1.0 / x.hi, 1.0 / (1.0 - x.hi));
        let [p2, q2] = self.squares;
        (p2.hi * r - self.kappa.hi * s) * r + q2.hi * s * s
    }

    fn log_slope(&self, x: f64) -> f64 {
        0.5 * (self.p.hi / x - self.q.hi / (1.0 - x))
    }

    fn ln_ratio(&self, x: Dd, z: Dd) -> Dd {
        let (r, s) = (z.quick_div(x), (1.0 - z).quick_div(1.0 - x));
        (self.p * ln_dd(r) + self.q * ln_dd(s)).mul_pwr2(-0.5)
    }

    fn step(&self, x: Dd, du: Dd, h: f64) -> (Dd, Dd) {
        let s = x.quick_div(1.0 - x);
        let [p2, q2] = self.squares;
        // (1 + d h - s h^2)^2 u'' = (q0 + q1 h + q2 h^2) u at x + x h, where the derivatives are
        // for h, as x^TAYLOR_TERMS can underflow
        let d = 1.0 - s;
        let coefficients = [
            (q2 * s - self.kappa) * s + p2,
            -s * (self.kappa * d + (p2 - q2 * s).mul_pwr2(2.0)),
            s * s * (self.kappa + p2 + q2),
            s.mul_pwr2(2.0) - d * d,
            d.mul_pwr2(-2.0),
            (d * s).mul_pwr2(2.0),
            -s * s,
        ];
        let c = taylor(coefficients, [Dd::ZERO, du]);
        let curvature = |z| self.curvature(x * z) * x.hi * x.hi;
        let (zero, du) = taylor_zero(&c, Dd::ONE, h / x.hi, curvature);
        (x * zero, du)
    }
}

/// The zeros of the Jacobi polynomial of degree `n > 1` on `(0, 1)`, as `[lower, upper]` with the
/// distances `x` of the lower ones to 0, where the exponent is `q - 1`, and of the upper ones to 1,
/// where it is `p - 1`, both ascending
fn jacobi_zeros(n: usize, p: Dd, q: Dd) -> [Vec<Zero>; 2] {
    if n == 2 {
        // (twice as fast as below)
        let scale = p + q + 1.0;
        let root = ((p + 1.0) * (q + 1.0)).quick_div(scale).sqrt();
        return [q, p].map(|v| {
            let x = (v * (v + 1.0)).quick_div(scale * (v + 1.0 + root));
            vec![Zero {
                x,
                dp: Dd::ONE,
                e: 0,
            }]
        });
    }
    // Most zeros are next to the end with the smaller exponent.
    if p > q {
        let [lower, upper] = jacobi_zeros(n, q, p);
        return [upper, lower];
    }
    let jacobi = Jacobi::new(n, p, q);
    let upper = if (p - q).hi.abs() < SQRT_EPSILON {
        let mut zeros = jacobi.first_zeros(n / 2, 1.0);
        if n % 2 == 1 {
            // The distance to 1/2 needs a small relative error.
            zeros.push(jacobi.zero_near(Dd::new(0.5), 0.0));
        }
        zeros
    } else {
        jacobi.first_zeros(n, 0.5)
    };
    let rest = n - upper.len();
    let lower = if p == q || rest == 0 {
        upper[..rest].to_vec()
    } else {
        Jacobi::new(n, q, p).first_zeros(rest, 1.0)
    };
    [lower, upper]
}

/// The Gauss-Jacobi rule for the exponents `p - 1` at the upper and `q - 1` at the lower end of
/// `[0, 1]` if `shifted`, else of `[-1, 1]`
fn jacobi_rule(n: usize, [p, q]: [Dd; 2], shifted: bool) -> (Vec<f64>, Vec<f64>) {
    let (start, length) = if shifted { (0.0, 1.0) } else { (-1.0, 2.0) };
    let pq = p + q;
    let mass = jacobi_mass(n, [p, q], if shifted { Dd::ZERO } else { pq - 1.0 });
    if n == 1 {
        let x = q.quick_div(pq) * length + start;
        return (vec![x.hi], vec![mass.0.ldexp_rounded(mass.1)]);
    }
    // Unlike in SciPy, which uses Golub-Welsch, step from zero to zero as in `hermite_rule`, from
    // both ends to the middle, as the distance to the nearer end matters for the weights.
    let [lower, upper] = jacobi_zeros(n, p, q);
    let zeros = lower.iter().chain(upper.iter().rev());
    let weights: Vec<_> = zeros
        .map(|zero| zero.weight(zero.x * (1.0 - zero.x)))
        .collect();
    let w = normalized(&weights, mass).unwrap_or_else(|| vec![f64::NAN; n]);
    let upper = upper.iter().rev().map(|zero| 1.0 - zero.x);
    let x = lower.iter().map(|zero| zero.x).chain(upper);
    (x.map(|x| (x * length + start).hi).collect(), w)
}

/// `(m, e)` with the value `m 2^e = 2^s B(p, q)`, for a rule with `n` nodes
fn jacobi_mass(n: usize, [p, q]: [Dd; 2], s: Dd) -> (Dd, i32) {
    // The gamma functions in double-double take longer than all else for fewer nodes.
    const MIN_N: usize = 7;
    // All weights under- or overflow beyond 2^+-MAX_E.
    const MAX_E: f64 = 1e9;
    if n < MIN_N
        && let beta = crate::beta(p.hi, q.hi)
        && beta.is_normal()
        && s.hi < MAX_E
    {
        let e = s.hi.round();
        let (m, k) = (Dd::new(beta) * (s - e).hi.exp2()).frexp();
        return (m, e as i32 + k);
    }
    // Unlike in SciPy, the weights can be finite where the mass isn't.
    let Some(beta) = scaled_gamma_ratio_dd([p, q], [p + q]) else {
        return (Dd::NAN, 0);
    };
    let l = beta.l + Dd::LN_2 * s;
    let (m, e) = exp_frexp(if l.hi.abs() < MAX_E {
        l
    } else {
        Dd::new(MAX_E.copysign(l.hi))
    });
    (m * beta.m, e + beta.e)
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
    check_jacobi(n, alpha, beta);
    jacobi_rule(n, [alpha, beta].map(|v| Dd::new(v) + 1.0), true)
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
    check_jacobi(n, p - q, q - 1.0);
    // Unlike in SciPy, don't round the exponents p - q and q - 1.
    jacobi_rule(n, [Dd::new(p) - q + 1.0, q.into()], true)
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
    gegenbauer(n, Dd::new(alpha) + 0.5)
}

/// The Gauss-Jacobi rule for two exponents `p - 1`
fn gegenbauer(n: usize, p: Dd) -> (Vec<f64>, Vec<f64>) {
    if (p - 0.5).hi.abs() < NEGLIGIBLE {
        roots_chebyshev_t(n)
    } else {
        jacobi_rule(n, [p, p], false)
    }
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
        // Correct the slope for the last Newton step, by the differential equation.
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

/// A zero `x` of an orthogonal polynomial, and its derivative `2^e dp` there, up to a factor that
/// all zeros have in common
#[derive(Clone)]
struct Zero {
    x: Dd,
    dp: Dd,
    e: i32,
}

impl Zero {
    /// `(w, e)`, where the weight of the node is proportional to `w 2^e`
    fn weight(&self, sigma: Dd) -> (Dd, i32) {
        let (w, e) = Dd::ONE.quick_div(sigma * self.dp * self.dp).frexp();
        (w, e - 2 * self.e)
    }
}

/// The recurrence of the monic orthogonal polynomials `p_k`, by the rows of the Jacobi matrix, and
/// `sigma u' = (slope[0] - slope[1] x) u + c u p_(n-1) / p_n` for `u` in [`Weighted`]
struct Recurrence {
    rows: Vec<(Dd, Dd)>,
    slope: [Dd; 2],
    c: Dd,
}

/// The function `u = sqrt(sigma w) p_n` for the polynomials `p_k` that are orthogonal on an
/// interval from 0 for the weight function `w`, with `sigma` from DLMF Table 18.8.1
trait Weighted {
    fn recurrence(&self) -> &Recurrence;

    /// `[2^(k-1) p_(k-1), 2^k p_k]` from which the rows continue
    fn first_polynomials(&self, x: Dd) -> [Dd; 2];

    /// `p_k / p_(k-1)` for these
    fn first_ratio(&self, x: f64) -> f64;

    fn sigma(&self, x: Dd) -> Dd;

    /// `u'' / u`
    fn curvature(&self, x: Dd) -> f64;

    /// The derivative of `ln(sqrt(sigma w))`
    fn log_slope(&self, x: f64) -> f64;

    /// `ln(sqrt(sigma w))` at `x` minus the one at `z`
    fn ln_ratio(&self, x: Dd, z: Dd) -> Dd;

    /// The zero near `x + h` and `u'` there, for the zero `x` with `u'(x) = du`
    fn step(&self, x: Dd, du: Dd, h: f64) -> (Dd, Dd);

    /// The zero near `x + h`, from the recurrence
    fn zero_near(&self, x: Dd, h: f64) -> Zero {
        let Recurrence { rows, slope, c } = self.recurrence();
        let h = newton(h, |h| {
            let x = x.hi + h;
            let first = self.first_ratio(x);
            let ratio = rows.iter().fold(first, |r, (d, s)| x - d.hi - s.hi / r);
            self.sigma(x.into()).hi / (slope[0].hi - slope[1].hi * x + c.hi / ratio)
        });
        let x = x + h;
        let (prev, p, e) = monic_recurrence(rows, self.first_polynomials(x), x);
        // (`p` is scaled by twice the factor of `prev`)
        let factor = slope[0] - slope[1] * x;
        let du = Dd::dot([(factor, p), (c.mul_pwr2(2.0), prev)]).quick_div(self.sigma(x));
        let (zero, du) = refined_zero(x, [p, du], self.curvature(x));
        // without the factor sqrt(sigma w), relative to its value at x
        let dp = du - du * (self.log_slope(x.hi) * (zero - x).hi);
        Zero { x: zero, dp, e }
    }

    /// The zero after the given one, near `x + h`, from the Taylor series of `u` about `x`
    fn next_zero(&self, &Zero { x, dp, e }: &Zero, h: f64) -> Zero {
        // u'(x) = dp, for the factor sqrt(sigma w) relative to its value at x
        let (zero, du) = self.step(x, dp, h);
        // without that factor at the next zero
        let (m, k) = exp_frexp(self.ln_ratio(x, zero));
        // (`dp` would overflow after thousands of zeros otherwise)
        let (dp, shift) = (du * m).frexp();
        let e = e + k + shift;
        Zero { x: zero, dp, e }
    }

    /// The first `count` zeros, or those up to about `end`, for a `start` just below the first one,
    /// where `u'' / u` is about `-kappa / x` next to 0
    fn zeros(&self, start: f64, kappa: f64, count: usize, end: f64) -> Vec<Zero> {
        let mut zeros = vec![self.zero_near(Dd::new(start), 0.0)];
        // half a period of cos(sqrt(4 kappa x)), which is like u next to 0
        let c = PI / (4.0 * kappa).sqrt();
        let mut h = c * (2.0 * zeros[0].x.hi.sqrt() + c);
        for i in 1..count {
            let zero = &zeros[i - 1];
            if zero.x.hi + 0.5 * h >= end {
                break;
            }
            // half a period halfway to the next zero, estimated from the previous distance
            h = PI / (-self.curvature(zero.x + 0.5 * h)).sqrt();
            // (the recurrence takes n steps, and the series converges for h < x)
            let recur = self.recurrence().rows.len() < TAYLOR_TERMS || h > zero.x.hi / 3.0;
            zeros.push(if recur {
                self.zero_near(zero.x, h)
            } else {
                self.next_zero(zero, h)
            });
        }
        zeros
    }
}

/// A point just below the first zero of `u` in [`Weighted`], where `1 / bound` is the sum of the
/// reciprocal zeros, and `u'' / u = 2 root (y - x) / sigma^2` next to the turning point `y`
fn below_first_zero(bound: f64, y: f64, sigma: f64, root: f64) -> f64 {
    // For a large exponent, u is like Ai(-t) with t = 0 at about y. The first zero is at t = 2.34,
    // and this is at t = 1.89.
    (y + 3.0 * (sigma * sigma / (4.0 * root)).cbrt()).max(bound)
}

/// The Laguerre polynomials, which are orthogonal for `x^(b - 1) exp(-x)`, with `kappa = n + b / 2`
struct Laguerre {
    b: Dd,
    kappa: Dd,
    recurrence: Recurrence,
}

impl Laguerre {
    /// `u'' / u` (DLMF Table 18.8.1)
    fn exact_curvature(&self, x: Dd) -> Dd {
        let r = Dd::ONE.quick_div(x);
        ((self.b * (self.b - 2.0)).mul_pwr2(0.25) * r - self.kappa) * r + 0.25
    }
}

impl Weighted for Laguerre {
    fn recurrence(&self) -> &Recurrence {
        &self.recurrence
    }

    fn first_polynomials(&self, _: Dd) -> [Dd; 2] {
        [Dd::ZERO, Dd::ONE]
    }

    fn first_ratio(&self, _: f64) -> f64 {
        f64::INFINITY
    }

    fn sigma(&self, x: Dd) -> Dd {
        x
    }

    fn curvature(&self, x: Dd) -> f64 {
        self.exact_curvature(x).hi
    }

    fn log_slope(&self, x: f64) -> f64 {
        0.5 * (self.b.hi / x - 1.0)
    }

    fn ln_ratio(&self, x: Dd, z: Dd) -> Dd {
        (z - x - self.b * ln_dd(z.quick_div(x))).mul_pwr2(0.5)
    }

    fn step(&self, x: Dd, du: Dd, h: f64) -> (Dd, Dd) {
        let r = Dd::ONE.quick_div(x);
        // (1 + r h)^2 u'' = (u''(x) / u(x) + q1 h + q2 h^2) u at x + h
        let r2 = r * r;
        let (q1, q2) = ((0.5 - self.kappa * r) * r, r2.mul_pwr2(0.25));
        let c = taylor([self.exact_curvature(x), q1, q2, -r2, r.mul_pwr2(-2.0)], [Dd::ZERO, du]);
        taylor_zero(&c, x, h, |x| self.curvature(x))
    }
}

/// The Gauss-Laguerre rule for `n > 1`, with the weights summing to `s 2^e` for `mass = (s, e)`
fn laguerre_rule(n: usize, alpha: Dd, mass: (Dd, i32)) -> (Vec<f64>, Vec<f64>) {
    // Unlike in SciPy, which uses Golub-Welsch, step from zero to zero as in `hermite_rule`.
    let (b, m) = (alpha + 1.0, n as f64);
    let kappa = b.mul_pwr2(0.5) + m;
    // (DLMF Table 18.9.2, and 18.9.14 with 18.9.23)
    let squared = |k| (alpha + k) * k;
    let row = |k| (b + 2.0 * k, squared(k));
    let recurrence = Recurrence {
        rows: (0..n).map(|k| row(k as f64)).collect(),
        slope: [kappa, Dd::new(0.5)],
        c: squared(m),
    };
    let u = Laguerre {
        b,
        kappa,
        recurrence,
    };
    let b = b.hi;
    let y = (b / ((m + b).sqrt() + m.sqrt())).powi(2);
    let start = below_first_zero(b / m, y, y, (m * (m + b)).sqrt());
    let zeros = u.zeros(start, kappa.hi, n, f64::INFINITY);
    let weights: Vec<_> = zeros.iter().map(|zero| zero.weight(zero.x)).collect();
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
/// In [`laguerre_rule`], this holds for `h <= x / 3`, as the series converges for `|h| < x`.
const TAYLOR_TERMS: usize = 44;
const TAYLOR_DD_TERMS: usize = 16;

/// The Taylor coefficients about `x` of the solution `u` of
/// `u'' = (q[0] + q[1] h + q[2] h^2) u + (q[3] h^2 + q[4] h + q[5] h^3 + q[6] h^4) u''` at `x + h`,
/// with the first `N` of these terms and the given `u(x)` and `u'(x)`
fn taylor<const N: usize>(q: [Dd; N], [u, du]: [Dd; 2]) -> [Dd; TAYLOR_TERMS] {
    // the coefficients of u after two zeros, and of u'' after four
    let mut c = [Dd::ZERO; TAYLOR_TERMS + 2];
    let mut d = [Dd::ZERO; TAYLOR_TERMS + 2];
    (c[2], c[3]) = (u, du);
    for degree in 2..TAYLOR_TERMS {
        let [c4, c3, c2] = [c[degree - 2], c[degree - 1], c[degree]];
        let [d4, d3, d2, d1] = [d[degree - 2], d[degree - 1], d[degree], d[degree + 1]];
        let shifted = [c2, c3, c4, d2, d1, d3, d4];
        let terms: [_; N] = from_fn(|i| (q[i], shifted[i]));
        let divisor = degree * (degree - 1);
        (d[degree + 2], c[degree + 2]) = if degree < TAYLOR_DD_TERMS {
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
