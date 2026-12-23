//! Lauricella hypergeometric function F_D, as Carlson's function R_{-a}(b; z)

use core::cell::Cell;
use core::f64::consts::{LN_2, PI};
use core::iter::zip;

use super::{DD_ROUNDING, Scaled, ln_dd, scaled_gamma_ratio_dd};
use crate::consts::LN_EPSILON;
use crate::utils::is_nonpos_int;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;

/// Largest bound on the relative error of a result
const TOLERANCE: f64 = 1e-11;
/// Limits the time: the evaluated factors, and the steps of `taylor_coefficient` for each of them
const MAX_WORK: i32 = 1 << 18;

/// `[b, z]` of a factor (q + z)^-b
type Factor = [Dd; 2];

/// q^d prod_i (q + z_i)^-b_i for sum b = a + d, relative to its value at q0
struct Integrand {
    /// d minus the sum of the b_i for which q0 > z_i
    slope: f64,
    /// Decay rates in |ln(q)| for q -> 0 and q -> infinity: d and a
    rates: [f64; 2],
    /// b_i and the shares of z_i and q0 in q0 + z_i
    factors: Vec<(f64, [f64; 2])>,
}

impl Integrand {
    fn new(a: Dd, d: Dd, factors: &[Factor], q0: f64) -> Self {
        let below = factors.iter().filter(|[_, z]| *z < q0);
        let shares = |z: Dd| [z, Dd::new(q0)].map(|v| (v / (z + q0)).hi);
        Self {
            slope: below.fold(d, |s, &[b, _]| s - b).hi,
            rates: [d.hi, a.hi],
            factors: factors.iter().map(|&[b, z]| (b.hi, shares(z))).collect(),
        }
    }

    /// The logarithm at q = q0 e^t, and the size of its terms
    fn ln(&self, t: f64) -> (f64, f64) {
        // ln((q + z) / (q0 + z)), minus t if `by_q`
        let powers = [t, -t].map(|t| (t.exp_m1(), t.exp()));
        let ln_ratio = |shares: [f64; 2], by_q: usize| {
            let (change, power) = powers[by_q];
            let x = shares[1 - by_q] * change;
            if x > -0.5 {
                x.ln_1p()
            } else {
                (shares[by_q] + shares[1 - by_q] * power).ln()
            }
        };
        // Near q0 the terms are small if they follow the smaller of q0 and z_i. Far from it the
        // rate must be exact.
        let (near, right) = (t.abs() < -LN_EPSILON, usize::from(t > 0.0));
        let linear = if near {
            self.slope * t
        } else {
            -self.rates[right] * t.abs()
        };
        let term = |&(b, shares): &(f64, [f64; 2])| {
            let by_q = if near {
                usize::from(shares[1] > 0.5)
            } else {
                right
            };
            -b * ln_ratio(shares, by_q)
        };
        let add = |(sum, size), v: f64| (sum + v, size + v.abs());
        self.factors
            .iter()
            .map(term)
            .fold((linear, linear.abs()), add)
    }

    /// Lower bound on the decay rate in |t| from q = q0 e^t on
    fn decay(&self, t: f64) -> f64 {
        let right = usize::from(t > 0.0);
        let growth = |&(b, shares): &(f64, [f64; 2])| {
            let moved = shares[1 - right] * (-t.abs()).exp();
            b.max(0.0) * moved / (shares[right] + moved)
        };
        self.rates[right] - self.factors.iter().map(growth).sum::<f64>()
    }
}

/// ln(q) near the maximum of q^d prod_i (q + z_i)^-b_i, within [lo, hi]
fn ln_peak(d: f64, factors: &[Factor], lo: f64, hi: f64) -> f64 {
    let halve = |(lo, hi): (f64, f64), _| {
        let mid = 0.5 * (lo + hi);
        let q = mid.exp();
        let rising = d > factors.iter().map(|[b, z]| b.hi * q / (q + z.hi)).sum();
        if rising { (mid, hi) } else { (lo, mid) }
    };
    (0..f64::MANTISSA_DIGITS).fold((lo, hi), halve).0
}

/// Step for the trapezoidal rule in ln(q), for which the error is below rounding
///
/// On the line at Im ln(q) = y the integral of the absolute value is at most cos(y)^-p times that
/// on the real line, for p = min(a, d) + sum_i max(-b_i, 0), as |q + z| >= |q| cos(y) + z. One more
/// power allows for the map of the tails. By Poisson summation this bounds the relative error by
///
/// 2 cos(y)^-(p + 1) exp(-2 π y / step),
///
/// which is nearly minimal for this y.
fn step(p: f64) -> f64 {
    const DIGITS: f64 = f64::MANTISSA_DIGITS as f64 * LN_2;
    let y = (4.0 / (PI * PI) + 0.5 * (p + 1.0) / DIGITS).sqrt().recip();
    2.0 * PI * y / (DIGITS - (p + 1.0) * y.cos().ln())
}

/// T_m(b, w) of DLMF 19.19.1 for the pairs `[b_i, w_i]`, and a bound on its error / `DD_ROUNDING`
fn taylor_coefficient(m: u32, pairs: &[[Dd; 2]]) -> (Dd, f64) {
    // Logarithmic differentiation of prod_i (1 - w_i t)^-b_i shows that k T_k is the sum over i of
    // h_i = w_i (h_i + b_i T_(k-1)).
    let mut terms = vec![(Dd::ZERO, 0.0); pairs.len()];
    (1..=m)
        .map(f64::from)
        .fold((Dd::ONE, 0.0), |(t, t_err), k| {
            for (&[b, w], (h, err)) in zip(pairs, &mut terms) {
                *h = w * (*h + b * t);
                *err = w.hi * (*err + b.hi.abs() * t_err) + h.hi.abs();
            }
            let sum = terms.iter().fold(Dd::ZERO, |s, &(h, _)| s + h);
            (sum / k, terms.iter().map(|(_, err)| err).sum::<f64>() / k)
        })
}

/// `[b_i, w_i / max w]` for w_i = z_i / (q + z_i) at q = q0 e^t, where `z_max` is the largest z_i
fn scaled_weights(factors: &[Factor], z_max: Dd, q0: f64, t: f64) -> Vec<[Dd; 2]> {
    // Multiply q + z by e^-t for t > 0, to prevent overflow.
    let (q, scale) = (q0 * t.min(0.0).exp(), (-t.max(0.0)).exp());
    let ratio = (z_max * scale + q).div_corrected(z_max);
    let weight = |z: Dd| (z * ratio).div_corrected(z * scale + q);
    factors.iter().map(|&[b, z]| [b, weight(z)]).collect()
}

/// `y` times the exponential of the sum of `terms`
fn mul_exp_sum(y: Scaled, terms: impl IntoIterator<Item = Dd>) -> Scaled {
    terms.into_iter().fold(y, |y, v| Scaled {
        err: y.err + DD_ROUNDING * v.hi.abs(),
        ..y.mul_exp(v)
    })
}

/// R_{-a}(b; z) for sum b = a + d and d > 0
///
/// For w_i = z_i / (q + z_i), m partial integrations of DLMF 19.16.9 give
///
/// Γ(a + d) m! / (Γ(d) Γ(a + m)) ∫ q^(d - 1) prod_i (q + z_i)^-b_i T_m(b, w) dq
///
/// over q > 0, for all a > -m. If all b_i > 0 then this has no cancellation. T_m is homogeneous in
/// w, so that the largest w_i^m can be taken out as another factor.
fn integral(a: Dd, d: Dd, factors: &[Factor], work: &Cell<f64>) -> Option<Scaled> {
    if a == 0.0 {
        return Scaled::new(1.0, 0, 0.0);
    }
    let m = if a > 0.0 { 0.0 } else { 2.0 - a.hi.ceil() };
    let by_z = |[_, x]: &&Factor, [_, y]: &&Factor| x.hi.total_cmp(&y.hi);
    let [_, z_min] = *factors.iter().min_by(by_z)?;
    let [_, z_max] = *factors.iter().max_by(by_z)?;
    let all: Vec<_> = factors
        .iter()
        .copied()
        .chain([[Dd::new(m), z_max]])
        .collect();

    // ln(q) = u + e^(u - hi) - e^(lo - u) for real u, so that the tails decay double exponentially
    let margin = 1.0 + all.iter().map(|[b, _]| b.hi.abs()).sum::<f64>().ln_1p();
    let (lo, hi) = (z_min.hi.ln() - margin, z_max.hi.ln() + margin);
    let center = ln_peak(d.hi, &all, lo.max(-700.0), hi.min(700.0));
    let q0 = center.exp();
    let integrand = Integrand::new(a + m, d, &all, q0);
    let negative = all.iter().map(|[b, _]| (-b.hi).max(0.0)).sum::<f64>();
    let step = step(d.hi.min((a + m).hi) + negative);

    let (mut nodes, mut top) = (Vec::<[f64; 3]>::new(), f64::NEG_INFINITY);
    // Add the node at u = center + i step. Return whether to stop, as the rest is negligible.
    let mut add = |i: i32| {
        work.set(work.get() - (1.0 + m) * all.len() as f64);
        if work.get() < 0.0 {
            return true;
        }
        let v = step * f64::from(i);
        let (right, left) = ((center - hi + v).exp(), (lo - center - v).exp());
        let (t, dt) = (v + right - left, 1.0 + right + left);
        let (ln, size) = integrand.ln(t);
        let (coef, err) = if m > 0.0 {
            taylor_coefficient(m as u32, &scaled_weights(factors, z_max, q0, t))
        } else {
            (Dd::ONE, 0.0)
        };
        let error = f64::EPSILON * (1.0 + size) * coef.hi.abs() + DD_ROUNDING * err;
        nodes.push([ln, dt * coef.hi, dt * error]);
        let ln_term = ln + (dt * coef.hi.abs()).ln();
        top = ln_term.max(top);
        // The coefficient grows at most by this rate for q -> 0.
        let growth = if t < 0.0 {
            m / (1.0 + z_min.hi / (q0 * t.exp()))
        } else {
            0.0
        };
        ln_term < top + LN_EPSILON - LN_2 && dt * (integrand.decay(t) - growth) > 1.0
    };
    let _ = (0..MAX_WORK).any(&mut add) && (1..MAX_WORK).any(|i| add(-i));
    (work.get() >= 0.0).then_some(())?;

    let total = |k: usize| nodes.iter().map(|n| (n[0] - top).exp() * n[k]).sum::<f64>();
    let (sum, error) = (total(1), total(2));
    let gammas = scaled_gamma_ratio_dd([a + d, Dd::new(m + 1.0)], [d, a + m])?;
    let powers = all.iter().map(|&[b, z]| -b * ln_dd(z + q0));
    let y = mul_exp_sum(gammas, powers.chain([d * ln_dd(q0), m * ln_dd(z_max), Dd::new(top)]));
    Some(Scaled {
        m: y.m * step * sum,
        err: y.err + error / sum.abs(),
        ..y
    })
}

/// R_{-a}(b; z) for sum b = a + d, unless a <= 0 and d <= 0, and a bound on its relative error
fn carlson_r(a: Dd, d: Dd, factors: &[Factor], work: &Cell<f64>) -> Option<(f64, f64)> {
    let y = if d > 0.0 {
        integral(a, d, factors, work)?
    } else {
        // Substitute 1 / q for q in DLMF 19.16.9.
        let inverse: Vec<_> = factors.iter().map(|&[b, z]| [b, 1.0 / z]).collect();
        mul_exp_sum(integral(d, a, &inverse, work)?, factors.iter().map(|&[b, z]| -b * ln_dd(z)))
    };
    Some(y.to_f64())
}

/// F(a, d) = F_D(a; b; a + d; x) for a <= 0 and d <= 0, and a bound on its relative error
///
/// With 1 = (1 - t) + t in the Euler integral, (a + d) F(a, d) = d F(a, d + 1) + a F(a + 1, d).
/// Start where a > 0 or d > 0. The last factor is that of 1 - t, with b = a + d - sum b_i.
fn raised(a: Dd, d: Dd, factors: &[Factor], work: &Cell<f64>) -> Option<(f64, f64)> {
    let start = |i: f64, j: f64| {
        let mut factors = factors.to_vec();
        let [b0, _] = factors.last_mut()?;
        *b0 = *b0 + (i + j);
        let (y, err) = carlson_r(a + i, d + j, &factors, work)?;
        Some((y, err * y.abs()))
    };
    let [rows, cols] = [a, d].map(|v| 1.0 + (-v).floor().hi);
    let last_row = (0..cols as u32).map(|j| start(rows, j.into()));
    let mut row = last_row.collect::<Option<Vec<_>>>()?;
    for i in (0..rows as u32).rev().map(f64::from) {
        let mut right = start(i, cols)?;
        for (j, below) in row.iter_mut().enumerate().rev() {
            let (a, d) = (a + i, d + j as f64);
            let [u, v] = [d, a].map(|w| (w / (a + d)).hi);
            let terms = [u * right.0, v * below.0];
            let rounding = 2.0 * f64::EPSILON * (terms[0].abs() + terms[1].abs());
            right = (terms[0] + terms[1], u.abs() * right.1 + v.abs() * below.1 + rounding);
            *below = right;
        }
    }
    let (y, err) = row[0];
    Some((y, err / y.abs()))
}

/// Lauricella hypergeometric function $F_D(a;b_1,\ldots,b_n;c;x_1,\ldots,x_n)$
///
/// # Definition
///
/// For $\max_i \abs{x_i} < 1$ [^Carlson],
///
/// $$
/// F_D(a;b_1,\ldots,b_n;c;x_1,\ldots,x_n) = \sum\_{m_1,\ldots,m_n=0}^\infty
///   \frac{\rpow a {m_1+\cdots+m_n}}{\rpow c {m_1+\cdots+m_n}}
///   \prod\_{i=1}^n \frac{\rpow {b_i} {m_i}}{m_i!} x_i^{m_i} ,
/// $$
///
/// where $\rpow a n$ is the rising factorial ([`pow_rising`](crate::pow_rising)). It is
/// $_2F_1(a,b_1;c;x_1)$ for $n = 1$, the Appell function $F_1$ for $n = 2$, and 1 for $n = 0$.
///
/// - Returns the real principal value for finite arguments with all $x_i < 1$, by analytic
///   continuation outside the domain of convergence.
/// - Returns `Some(NaN)` for nonpositive integer $c$, nonfinite inputs, or an $x_i \ge 1$, where
///   the principal value can be complex or undefined.
/// - Returns `None` if the evaluation is not accurate or takes too long. This can happen
///   - for parameters above about $10^9$, or above $10^5$ if $\sum_i b_i \gg c$,
///   - for $a$ or $c - a$ below about $-10$, and
///   - near a zero of the function.
///
/// [^Carlson]: B. C. Carlson, [Lauricella's hypergeometric function
///     $F_D$](https://doi.org/10.1016/0022-247X(63)90067-2), 1963.
///
/// # Panics
///
/// Panics if `b` and `x` have different lengths.
///
/// # See also
/// - [`hyp2f1`](crate::hyp2f1): Gauss' hypergeometric function
/// - [`appell_f1`](crate::appell_f1): Appell function $F_1$
/// - [`elliprf`](crate::elliprf), [`elliprd`](crate::elliprd), [`elliprj`](crate::elliprj):
///   Carlson's elliptic integrals, which are special cases
#[must_use]
pub fn lauricella_fd(a: f64, b: impl AsRef<[f64]>, c: f64, x: impl AsRef<[f64]>) -> Option<f64> {
    let (b, x) = (b.as_ref(), x.as_ref());
    assert_eq!(b.len(), x.len(), "`b` and `x` must have the same length");
    let defined = [a, c].iter().chain(b).chain(x).all(|v| v.is_finite())
        && !is_nonpos_int(c)
        && x.iter().all(|&v| v < 1.0);
    if !defined {
        return Some(f64::NAN);
    }
    let used = zip(b, x).filter(|&(&b, &x)| b != 0.0 && x != 0.0);
    let mut factors: Vec<_> = used
        .map(|(&b, &x)| [Dd::new(b), 1.0 - Dd::new(x)])
        .collect();
    factors.push([factors.iter().fold(Dd::new(c), |s, &[b, _]| s - b), Dd::ONE]);

    let (a, d) = (Dd::new(a), Dd::new(c) - a);
    let method = if a > 0.0 || d > 0.0 {
        carlson_r
    } else {
        raised
    };
    let (y, err) = method(a, d, &factors, &Cell::new(MAX_WORK.into()))?;
    (err <= TOLERANCE).then_some(y)
}
