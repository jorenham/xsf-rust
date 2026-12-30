//! Lauricella hypergeometric function F_D, as Carlson's function R_{-a}(b; z)

use core::cell::Cell;
use core::iter::zip;

use num_bigint::BigInt;
use num_traits::Signed;

use super::fixed::{pair, to_f64};
use super::multivariate_t_cdf::log_radius_step;
use super::{DD_ROUNDING, Scaled, ln_dd, scaled_gamma_ratio_dd};
use crate::consts::LN_EPSILON;
use crate::utils::is_nonpos_int;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, ldexp_f64};

/// Largest bound on the relative error of a result
const TOLERANCE: f64 = 1e-11;
/// Limits the time: the evaluated factors, and the steps of `taylor_coefficient` for each of them,
/// which cost one per 64 bits in fixed point
const MAX_WORK: f64 = 262_144.0;

/// `[b, z]` of a factor (q + z)^-b
type Factor = [Dd; 2];

/// Take `cost` from `work`, or return `None` if that is used up
fn spend(work: &Cell<f64>, cost: f64) -> Option<()> {
    work.set(work.get() - cost);
    (work.get() >= 0.0).then_some(())
}

/// `factor * exp(ln)`, with a bound on its relative error
#[derive(Clone, Copy)]
struct Term {
    factor: f64,
    ln: f64,
    err: f64,
    /// Whether the integrand decays from here on, by a factor e or more for each unit
    decays: bool,
}

impl Term {
    fn ln_abs(self) -> f64 {
        self.ln + self.factor.abs().ln()
    }
}

/// The trapezoidal rule for `term`, up to where all further terms are negligible
fn trapezoid(step: f64, term: impl Fn(f64) -> Option<Term>) -> Option<Scaled> {
    let negligible = term(0.0)?.ln_abs() + LN_EPSILON;
    let more = |v: Term| !v.decays || v.ln_abs() > negligible;
    let side = |start: i32, step: f64| {
        let terms = (start..).map(|i| term(step * f64::from(i)));
        let kept = terms.take_while(|v| v.is_none_or(more));
        kept.collect::<Option<Vec<_>>>()
    };
    let terms = [side(0, step)?, side(1, -step)?].concat();
    // The sums are relative to the largest term, as that can overflow.
    let top = terms.iter().map(|v| v.ln_abs()).reduce(f64::max)?;
    let (sum, error) = terms.iter().fold((0.0, 0.0), |(sum, error), v| {
        let value = v.factor * (v.ln - top).exp();
        (sum + value, error + v.err * value.abs())
    });
    Some(Scaled::new(step * sum, 0, error / sum.abs())?.mul_exp(Dd::new(top)))
}

/// ln((fixed + moved e^t) / (fixed + moved)), for `powers` = [e^t - 1, e^t]
fn ln_growth(fixed: f64, moved: f64, powers: [f64; 2]) -> f64 {
    let sum = fixed + moved;
    let change = moved / sum * powers[0];
    if change > -0.5 {
        change.ln_1p()
    } else {
        (fixed / sum + moved / sum * powers[1]).ln()
    }
}

/// The logarithm of q^d prod_i (q + z_i)^-b_i at q = q0 e^t relative to that at q0, and the size of
/// its terms, for sum b = a + d
fn ln_integrand([a, d]: [Dd; 2], factors: &[Factor], q0: f64, t: f64) -> (f64, f64) {
    // Near q0 the terms are small if they follow the smaller of q0 and z_i. Far from it the power
    // of q must be exact.
    let near = t.abs() < -LN_EPSILON;
    let by_q = |z: Dd| if near { z < q0 } else { t > 0.0 };
    let power = if near {
        let below = factors.iter().filter(|[_, z]| by_q(*z));
        below.fold(d, |s, &[b, _]| s - b)
    } else if t > 0.0 {
        -a
    } else {
        d
    };
    let [up, down] = [t, -t].map(|t| [t.exp_m1(), t.exp()]);
    let ln_factor = |&[b, z]: &Factor| {
        // The rest of q + z = q (1 + z / q) is in `power`.
        let ln = if by_q(z) {
            ln_growth(q0, z.hi, down)
        } else {
            ln_growth(z.hi, q0, up)
        };
        -b.hi * ln
    };
    let terms = factors.iter().map(ln_factor).chain([power.hi * t]);
    terms.fold((0.0, 0.0), |(sum, size), v| (sum + v, size + v.abs()))
}

/// The rate in ln(q) at which q^d prod_i (q + z_i)^-b_i, with sum b = a + d, decays to the right or
/// left. If all b_i > 0 then it only increases in that direction.
fn decay_rate([a, d]: [Dd; 2], factors: &[Factor], q: f64, right: bool) -> f64 {
    let power = if right { a } else { d };
    let growth = |[b, z]: &Factor| b.hi * if right { z.hi } else { q } / (q + z.hi);
    power.hi - factors.iter().map(growth).sum::<f64>()
}

/// ln(q) near the maximum of q^d prod_i (q + z_i)^-b_i, within [lo, hi]
fn ln_peak(powers: [Dd; 2], factors: &[Factor], lo: f64, hi: f64) -> f64 {
    let halve = |(lo, hi): (f64, f64), _| {
        let mid = 0.5 * (lo + hi);
        let rising = decay_rate(powers, factors, mid.exp(), false) > 0.0;
        if rising { (mid, hi) } else { (lo, mid) }
    };
    (0..f64::MANTISSA_DIGITS).fold((lo, hi), halve).0
}

/// T_m(b, w) of DLMF 19.19.1, for w_i = z_i / (q + z_i) divided by that of `z_max`, and a bound on
/// its relative error
fn taylor_coefficient(m: u32, factors: &[Factor], z_max: f64, q: f64) -> (f64, f64) {
    // The share of q in q + z_max
    let share = Dd::new(1.0 / (1.0 + z_max / q));
    let weight = |z: Dd| z / ((1.0 - share) * z + share * z_max);
    let pairs: Vec<_> = factors.iter().map(|&[b, z]| [b, weight(z)]).collect();
    // Logarithmic differentiation of prod_i (1 - w_i t)^-b_i shows that k T_k is the sum over i of
    // h_i = w_i (h_i + b_i T_(k-1)).
    let mut terms = vec![(Dd::ZERO, 0.0); pairs.len()];
    let (t, err) = (1..=m).fold((Dd::ONE, 0.0), |(t, t_err), k| {
        for (&[b, w], (h, err)) in zip(&pairs, &mut terms) {
            *h = w * (*h + b * t);
            *err = w.hi * (*err + b.hi.abs() * t_err) + h.hi.abs();
        }
        let sum = terms.iter().fold(Dd::ZERO, |s, &(h, _)| s + h);
        let err = terms.iter().map(|(_, err)| err).sum::<f64>();
        (sum / f64::from(k), err / f64::from(k))
    });
    (t.hi, DD_ROUNDING * err / t.hi.abs())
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
    // For a < 0, a + m is in (1, 2].
    let m = if a > 0.0 { 0.0 } else { 2.0 - a.hi.ceil() };
    let powers = [a + m, d];
    // T_m can underflow at large q if b_i = 0 for the largest z_i.
    let factors: Vec<_> = factors.iter().copied().filter(|[b, _]| *b != 0.0).collect();
    let z = factors.iter().map(|[_, z]| z.hi);
    let (z_min, z_max) = (z.clone().fold(f64::INFINITY, f64::min), z.fold(0.0, f64::max));
    let all = [&factors[..], &[[m, z_max].map(Dd::new)]].concat();
    // Bounds the growth, as T_m is at most (q + z_min)^-m times a constant for q -> 0.
    let bound = all.iter().copied().filter(|[b, _]| *b > 0.0);
    let bound: Vec<_> = bound.chain([[m, z_min].map(Dd::new)]).collect();

    // ln(q) = u + e^(u - hi) - e^(lo - u) for real u, so that the tails decay double exponentially.
    // Outside of [lo, hi] the integrand is a power of q, up to a factor e.
    let margin = all.iter().map(|[b, _]| b.hi.abs()).sum::<f64>().ln_1p();
    let (lo, hi) = (z_min.ln() - margin, z_max.ln() + margin);
    let center = ln_peak(powers, &all, lo, hi);
    let q0 = center.exp();
    let cost = (1.0 + m) * all.len() as f64;
    let term = |v: f64| {
        spend(work, cost)?;
        let (right, left) = ((center - hi + v).exp(), (lo - center - v).exp());
        // For a tiny power, the integrand can decay beyond the largest t.
        let t = Some(v + right - left).filter(|t| t.is_finite())?;
        let dt = 1.0 + right + left;
        let q = q0 * t.exp();
        let (ln, size) = ln_integrand(powers, &all, q0, t);
        let (coef, coef_err) = if m > 0.0 {
            taylor_coefficient(m as u32, &factors, z_max, q)
        } else {
            (1.0, 0.0)
        };
        Some(Term {
            factor: dt * coef,
            ln,
            err: f64::EPSILON * (1.0 + size) + coef_err,
            decays: dt * decay_rate(powers, &bound, q, t > 0.0) > 1.0,
        })
    };
    let rising = all.iter().map(|[b, _]| (-b.hi).max(0.0)).sum::<f64>();
    // At Im ln(q) = y the integrand is at most cos(y)^-p times that at y = 0, for p = `rising` plus
    // the lowest of `powers`. One more power allows for the map of the tails.
    let step = 2.0 * log_radius_step(2.0 * (1.0 + rising + powers[0].hi.min(d.hi)), -LN_EPSILON);
    let sum = trapezoid(step, term)?;

    let gammas = scaled_gamma_ratio_dd([a + d, Dd::new(m + 1.0)], [d, a + m])?;
    let powers = all.iter().map(|&[b, z]| -b * ln_dd(z + q0));
    let y = mul_exp_sum(gammas, powers.chain([d * ln_dd(q0), m * ln_dd(z_max), sum.l]));
    Some(Scaled {
        m: y.m * sum.m,
        err: y.err + sum.err,
        ..y
    })
}

/// R_{-a}(b; z) for sum b = a + d, if a > 0 or d > 0, and a bound on its relative error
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

/// The weight of F(p + n, q + k) in F(p, q) for [`raised`], over all paths that end with p + 1:
/// binomial(n + k - 1, k) (p)_n (q)_k / (p + q)_(n + k)
fn path_weight(p: Dd, n: u32, q: Dd, k: u32) -> f64 {
    let c = p + q;
    let first = (0..n).map(f64::from).map(|i| (p + i) / (c + i));
    let n = f64::from(n);
    let rest = (0..k).map(f64::from);
    let rest = rest.map(|i| (q + i) * (n + i) / ((c + n + i) * (i + 1.0)));
    first.chain(rest).fold(Dd::ONE, |w, v| w * v).hi
}

/// F(a, d) = F_D(a; b; a + d; x) for a <= 0 and d <= 0, and a bound on its relative error
///
/// With 1 = (1 - t) + t in the Euler integral, (a + d) F(a, d) = d F(a, d + 1) + a F(a + 1, d).
/// Repeat this until a > 0 or d > 0.
fn raised(a: Dd, d: Dd, factors: &[Factor], work: &Cell<f64>) -> Option<(f64, f64)> {
    let [rows, cols] = [a, d].map(|v| 1.0 + (-v).floor().hi);
    // The steps of `path_weight` in all terms
    spend(work, (rows + cols).powi(2))?;
    let (rows, cols) = (rows as u32, cols as u32);
    // The factor of 1 - t, with b = c - sum b_i
    let (&[b0, z0], rest) = factors.split_last()?;
    let term = |i: u32, j: u32, weight: f64| {
        let factors = [rest, &[[b0 + f64::from(i + j), z0]]].concat();
        let (y, err) = carlson_r(a + f64::from(i), d + f64::from(j), &factors, work)?;
        Some((weight * y, (err + f64::EPSILON) * (weight * y).abs()))
    };
    let last_row = (0..cols).map(|j| term(rows, j, path_weight(a, rows, d, j)));
    let last_col = (0..rows).map(|i| term(i, cols, path_weight(d, cols, a, i)));
    let terms = last_row.chain(last_col).collect::<Option<Vec<_>>>()?;
    let (y, err) = terms.into_iter().reduce(|u, v| (u.0 + v.0, u.1 + v.1))?;
    Some((y, err / y.abs()))
}

/// The sum of (a)_n / (c)_n T_n(b, w) over n, for w_i = 1 - z_i / mid
///
/// The h_i of `taylor_coefficient`, times (a)_n / (c)_n, are summed in fixed point, from the exact
/// fractions w_i = `w[i] / den` and b_i w_i = `bw[i] / den`.
struct MidpointSeries {
    a: f64,
    c: f64,
    w: Vec<BigInt>,
    bw: Vec<BigInt>,
    den: BigInt,
}

impl MidpointSeries {
    /// For z_i = 1 - x_i, with z_0 = 1 and b_0 = c - sum b_i
    fn new(a: f64, b: &[f64], c: f64, x: &[f64], mid: f64) -> Self {
        // Multiplying by 2^shift makes all values integers.
        let values = b.iter().chain(x).chain([&c, &mid]);
        let shift = values.map(|&v| pair(v, 0.0).2).fold(0, i32::max);
        let scaled = |&v: &f64| pair(v, ldexp_f64(1.0, -shift)).0;

        let b0 = scaled(&c) - b.iter().map(scaled).sum::<BigInt>();
        let b = b.iter().map(scaled).chain([b0]);
        let x = x.iter().map(scaled).chain([BigInt::ZERO]);
        // w_i = (mid - 1 + x_i) / mid
        let mid = scaled(&mid);
        let mid_m1 = &mid - scaled(&1.0);
        let w_mid: Vec<_> = x.map(|x| &mid_m1 + x).collect();
        Self {
            a,
            c,
            // b_i adds a factor 2^shift, so that w_i and `den` need that too.
            bw: zip(b, &w_mid).map(|(b, w)| b * w).collect(),
            w: w_mid.iter().map(|w| w << shift).collect(),
            den: mid << shift,
        }
    }

    /// The sum up to the term n and the sum of its |h_i|, for n = 1, 2, .. in units of 2^-bits
    ///
    /// Each h_i and each term is rounded, by less than one unit.
    fn partial_sums(&self, bits: i32) -> impl Iterator<Item = (BigInt, BigInt)> {
        let (a, c, shift) = pair(self.a, self.c);
        let mut h = vec![BigInt::ZERO; self.w.len()];
        let mut term = BigInt::ONE << bits;
        let mut sum = term.clone();
        (0_u32..).map(move |k| {
            let k_scaled = BigInt::from(k) << shift;
            let (num, den) = (&a + &k_scaled, (&c + &k_scaled) * &self.den);
            for (h, (w, bw)) in zip(&mut h, zip(&self.w, &self.bw)) {
                *h = (&*h * w + &term * bw) * &num / &den;
            }
            term = h.iter().sum::<BigInt>() / (k + 1);
            sum += &term;
            (sum.clone(), h.iter().map(Signed::abs).sum())
        })
    }

    /// max |w_i| and sum_i |b_i w_i|
    fn norms(&self) -> Option<[f64; 2]> {
        let bits = self.den.bits() as i32;
        let den = to_f64(&self.den, bits)?;
        let max_w = self.w.iter().map(Signed::abs).max()?;
        let sum_bw = self.bw.iter().map(Signed::abs).sum::<BigInt>();
        Some([to_f64(&max_w, bits)? / den, to_f64(&sum_bw, bits)? / den])
    }

    /// The first partial sum with a negligible rest, and a bound on its relative error
    fn sum(&self, bits: i32, work: &Cell<f64>) -> Option<Scaled> {
        let [max_w, sum_bw] = self.norms()?;
        // As |T_n| <= sum_i |h_i| / n, the step from n to n + 1 multiplies sum_i |h_i| by at most
        // this times |(a + n) / (c + n)|.
        let growth = |n: f64| max_w + sum_bw / n;

        let count = self.w.len() as f64;
        let step_work = count * f64::from(bits) / 64.0;
        // Bounds on the errors of sum_i |h_i| and of the partial sum, in units of 2^-bits
        let (mut h_err, mut sum_err) = (0.0, 0.0);
        let sums = self.partial_sums(bits);
        let affordable = sums.take_while(|_| spend(work, step_work).is_some());
        for (n, (sum, h_sum)) in zip(1_u32.., affordable) {
            // The step from k to n = k + 1
            let (k, n) = (f64::from(n - 1), f64::from(n));
            let ratio = ((self.a + k) / (self.c + k)).abs();
            // The term k is off by at most h_err / k + 1, and each new h_i is rounded.
            h_err = ratio * (growth(k.max(1.0)) * h_err + sum_bw) + count;
            sum_err += h_err / n + 1.0;
            // The h_i / 2^bits stay below h_err, so that this stops an overflow of both.
            sum_err.is_finite().then_some(())?;

            let ends = self.a + k == 0.0;
            if !ends && k <= -self.c {
                continue;
            }
            // For k > -c, (a + k) / (c + k) tends to 1 monotonically, so that all later ratios are
            // at most max(ratio, 1) in size. For a + k = 0 all later terms are 0.
            let decay = if ends {
                0.0
            } else {
                ratio.max(1.0) * growth(n)
            };

            // Relative to 2^(top - 1), which is at most |sum| if that is nonzero
            let top = sum.bits() as i32;
            let relative = |units: f64| ldexp_f64(units, 1 - top);
            let rounding = relative(sum_err);
            let h_bound = to_f64(&h_sum, top - 1)? + relative(h_err);
            // The later terms are at most h_bound / n (decay + decay^2 + ..).
            let tail = h_bound * decay / ((1.0 - decay).max(0.0) * n);
            if tail <= rounding.max(f64::EPSILON) {
                let err = rounding + tail + f64::EPSILON;
                return Scaled::new(to_f64(&sum, top)?, top - bits, err);
            }
        }
        None
    }
}

/// F_D(a; b; c; x) = R_{-a}(b; z) for z_i = 1 - x_i, with z_0 = 1 and sum b = c
///
/// By DLMF 19.16.11 and 19.19.2 this is mid^-a times the `MidpointSeries`. The midpoint of the z_i
/// minimizes max |w_i|.
fn midpoint_series(a: f64, b: &[f64], c: f64, x: &[f64]) -> Option<Scaled> {
    let [lo, hi] = [f64::min, f64::max].map(|f| x.iter().copied().fold(0.0, f));
    let mid = 1.0 - 0.5 * (lo + hi);
    let series = MidpointSeries::new(a, b, c, x, mid);
    let work = Cell::new(MAX_WORK);
    let mut bits = 256;
    let mut sum = series.sum(bits, &work)?;
    while sum.err > TOLERANCE {
        bits *= 2;
        sum = series.sum(bits, &work)?;
    }
    Some(mul_exp_sum(sum, [-a * ln_dd(mid)]))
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
/// where $\rpow a n$ is the rising factorial ([`pow_rising`](crate::pow_rising)).
///
/// - Returns the analytic continuation for finite arguments with all $x_i < 1$.
/// - Returns `Some(NaN)` for nonpositive integer $c$, nonfinite inputs, or an $x_i \ge 1$.
/// - Returns `None` if the evaluation is too inaccurate or slow, e.g. for very large parameters.
///
/// [^Carlson]: B. C. Carlson, [Lauricella's hypergeometric function
///     $F_D$](https://doi.org/10.1016/0022-247X(63)90067-2), 1963.
///
/// # Panics
///
/// Panics if `b` and `x` have different lengths.
///
/// # See also
/// - [`hyp2f1`](crate::hyp2f1): Gauss' hypergeometric function, for $n = 1$
/// - [`appell_f1`](crate::appell_f1): Appell function $F_1$, for $n = 2$
/// - [`elliprj`](crate::elliprj): Carlson's elliptic integral $R_J$, a special case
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
    let (b, x): (Vec<_>, Vec<_>) = used.unzip();
    if a == 0.0 || b.is_empty() {
        return Some(1.0);
    }
    let b0 = b.iter().fold(Dd::new(c), |s, &b| s - b);
    let factors = zip(&b, &x).map(|(&b, &x)| [Dd::new(b), 1.0 - Dd::new(x)]);
    let factors: Vec<_> = factors.chain([[b0, Dd::ONE]]).collect();

    let (a, d) = (Dd::new(a), Dd::new(c) - a);
    let method = if a > 0.0 || d > 0.0 {
        carlson_r
    } else {
        raised
    };
    method(a, d, &factors, &Cell::new(MAX_WORK))
        .filter(|&(_, err)| err <= TOLERANCE)
        .or_else(|| midpoint_series(a.hi, &b, c, &x).map(Scaled::to_f64))
        .map(|(y, _)| y)
}
