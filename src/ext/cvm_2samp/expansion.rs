//! Expansion of the distribution of T = U/(mnN) - (4mn - 1)/(6N), with N = m + n, in powers of 1/N.

use core::array;
use core::f64::consts::{LN_2, PI};
use core::ops::Add;

use super::super::rank_distribution::SUBNORMAL_SHIFT;
use super::log_terms::LOG_TERMS;
use crate::consts::UNIT_ROUNDOFF;
use crate::utils::mul_exp;
use crate::xsf::c64::{C64, c64};

/// Angle between the asymptotes of the contour and the imaginary axis.
const ANGLE: f64 = PI / 5.0;
/// Number of terms, from the limiting distribution on.
const ORDERS: usize = LOG_TERMS.len() + 1;
/// Largest number of nodes. The integrand is negligible before, except in the far tails.
const NODES: u32 = 64;

/// P(T <= t) and P(T > t) for p = mn and s = m + n, with t halfway between two atoms at a distance
/// of `step`.
pub(super) fn tails(p: f64, s: f64, t: f64, step: f64) -> (f64, f64) {
    let contour = Contour::new(t);
    let tail = if contour.log_scale < -((SUBNORMAL_SHIFT + 1) as f64) * LN_2 {
        0.0
    } else {
        let terms = contour.integrate(&LogTerms::new(s, s * s / p - 1.0), step);
        mul_exp(sum(terms).abs(), contour.log_scale).min(1.0)
    };
    if contour.upper {
        (1.0 - tail, tail)
    } else {
        (tail, 1.0 - tail)
    }
}

/// Talbot's contour s = focus + scale (1 - sin(ANGLE - iu)) for the inverse Laplace transform.
///
/// It passes to the right of the pole at 0 for P(T <= t). For -P(T > t), it passes between the pole
/// and the branch point at -π^2/2.
struct Contour {
    t: f64,
    upper: bool,
    focus: f64,
    scale: f64,
    /// Exponent of the integrand on the real axis.
    log_scale: f64,
    /// Distance between the nodes in u.
    spacing: f64,
}

impl Contour {
    fn new(t: f64) -> Self {
        // The mean of the limiting distribution.
        let upper = t > 1.0 / 6.0;
        // With ω = sqrt(2s), the limit of the integrand is about exp(ω^2 t/2 - ω/2) ω^(-3/2).
        let w = (1.0 + (1.0 + 24.0 * t).sqrt()) / (4.0 * t);
        let branch = -0.5 * PI * PI;
        let (focus, dist, decay) = if upper {
            // Between the middle and the branch point, but at a few 1/t from the latter.
            (branch, 1.0 / (0.25 * t - 2.0 / branch), 0.0)
        } else {
            (0.0, 0.5 * w * w, 0.5 * w)
        };
        Self {
            t,
            upper,
            focus,
            scale: dist / (1.0 - ANGLE.sin()),
            log_scale: (focus + dist) * t - decay,
            // The integrand is about exp(-ω u^2/4) for large ω.
            spacing: 0.1_f64.min(0.8 / w.sqrt()),
        }
    }

    /// The terms of the tail, divided by the exponential of `log_scale`.
    fn integrate(&self, logs: &LogTerms, step: f64) -> [f64; ORDERS] {
        let mut sums = [0.0; ORDERS];
        for j in 0..NODES {
            let terms = self.integrand(logs, step, self.spacing * (f64::from(j) + 0.5));
            sums = array::from_fn(|i| sums[i] + terms[i]);
            if terms
                .iter()
                .all(|x| x.abs() <= 0.1 * UNIT_ROUNDOFF * sums[0].abs())
            {
                break;
            }
        }
        sums.map(|sum| sum * self.scale * self.spacing / PI)
    }

    /// The terms of E[exp(-sT)] exp(st) step / (2 sinh(s step/2)) at one node.
    fn integrand(&self, logs: &LogTerms, step: f64, u: f64) -> [f64; ORDERS] {
        let turn = c64(ANGLE, -u);
        let s = self.focus + self.scale * (1.0 - turn.sin());
        let w = (2.0 * s).sqrt();
        let decay = (-w).exp();
        let tanh = (1.0 - decay) / (1.0 + decay);
        // The limit of E[exp(-sT)] is sqrt(ω / sinh(ω)).
        let limit = (2.0 * w / (1.0 - decay * decay)).sqrt();
        let exp = (s * self.t - 0.5 * w - self.log_scale).exp();
        let pole = 0.5 * step / (0.5 * step * s).sinh();
        let value = limit * exp * pole * turn.cos();
        logs.factors(w * tanh, w / tanh).map(|f| (value * f).re)
    }
}

/// Coefficients of L_j / N^j by the powers of a = ω tanh(ω/2), then by those of b = ω coth(ω/2).
struct LogTerms([Vec<Vec<f64>>; ORDERS - 1]);

impl LogTerms {
    /// Evaluate the polynomials in `ratio` = N^2 / (mn) - 1.
    fn new(n: f64, ratio: f64) -> Self {
        Self(array::from_fn(|j| {
            // The degree in a and b together is 2 (j + 1).
            let mut rows: Vec<_> = (0..2 * j + 3).rev().map(|len| vec![0.0; len + 1]).collect();
            let power = n.powf((j + 1) as f64);
            for (layer, k) in LOG_TERMS[j].iter().zip(0..) {
                let scale = ratio.powi(k) / power;
                for (sums, row) in rows.iter_mut().zip(*layer) {
                    for (sum, c) in sums.iter_mut().zip(*row) {
                        *sum += scale * c;
                    }
                }
            }
            rows
        }))
    }

    /// The terms of E[exp(-sT)] relative to its limit, which is the exponential of the sum of L_j.
    fn factors(&self, a: C64, b: C64) -> [C64; ORDERS] {
        let logs = self.0.each_ref().map(|rows| {
            let rows = rows
                .iter()
                .rev()
                .map(|row| horner(row.iter().rev().copied(), b));
            horner(rows, a)
        });
        let mut factors = [C64::ONE; ORDERS];
        for j in 1..ORDERS {
            let terms = (1..=j).map(|k| k as f64 * logs[k - 1] * factors[j - k]);
            factors[j] = terms.fold(C64::ZERO, |sum, x| sum + x) / j as f64;
        }
        factors
    }
}

/// Evaluate a polynomial with the coefficients from the highest power down.
fn horner<T>(coeffs: impl Iterator<Item = T>, x: C64) -> C64
where
    C64: Add<T, Output = C64>,
{
    coeffs.fold(C64::ZERO, |sum, c| sum * x + c)
}

/// Sum a series directly and as the exponential of the series of its logarithm, and weigh both by
/// the inverse squares of their last terms.
fn sum(terms: [f64; ORDERS]) -> f64 {
    let mut logs = [0.0; ORDERS];
    for j in 1..ORDERS {
        let known: f64 = (1..j).map(|k| k as f64 * logs[k] * terms[j - k]).sum();
        logs[j] = (terms[j] - known / j as f64) / terms[0];
    }
    let direct: f64 = terms.iter().sum();
    let exp = terms[0] * logs.iter().sum::<f64>().exp();
    // The last term can change its sign where the terms do not decrease yet.
    let a = terms[ORDERS - 1].hypot(terms[ORDERS - 2].powi(2) / terms[0]);
    let b = exp * logs[ORDERS - 1];
    (direct * b * b + exp * a * a) / (a * a + b * b)
}
