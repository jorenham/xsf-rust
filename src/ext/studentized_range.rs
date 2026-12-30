use core::cell::Cell;
use core::f64::consts::{FRAC_1_SQRT_2, PI, SQRT_2};

use super::multivariate_t_cdf::{chi_log_density, log_radius_step};
use crate::consts::{DENORM_MIN, LN_SQRT_TAU, SQRT_EPSILON, SQRT_TAU};
use crate::utils::pow2;
use crate::xsf::cephes::igam_fac;
use crate::xsf::{
    NewtonRootFinderStatus, bracket_root_for_cdf_inversion, erf, erfc, find_root_chandrupatla,
    find_root_newton, log_ndtr, ndtr, ndtri, stdtri,
};

/// Bound on the terms on each side of the outer sum, for huge k, or for huge q with a small df
const MAX_TERMS: i32 = 1 << 15;
/// For a smaller df the density of ln(s) is so wide that the outer sum becomes slow.
const MIN_DF: f64 = 1e-10;
/// For k > 1e145 the normal tails can underflow where P(W > w) does not.
const MAX_K: f64 = 1e100;

/// A probability and its derivative with respect to ln(w) or ln(q)
type Dual = [f64; 2];

/// The range W of k standard normal samples, integrated over the largest sample z:
///
/// P(W <= w) = k ∫ φ(z) (Φ(z) - Φ(z - w))^(k - 1) dz
///
/// P(W > w) = k ∫ φ(z) (Φ(z)^(k - 1) - (Φ(z) - Φ(z - w))^(k - 1)) dz
struct NormalRange {
    k: f64,
    /// Whether to evaluate P(W > w)
    upper: bool,
    /// Relative error to aim for
    tol: f64,
    /// Whether to evaluate the derivative, which is 0 otherwise
    with_derivative: bool,
    step: f64,
    /// About the median of the largest sample
    median: f64,
    /// Ascending from `Self::START`, and extended when needed
    nodes: Vec<Node>,
}

/// A point z of the trapezoidal rule
struct Node {
    z: f64,
    /// Φ(z)
    cdf: f64,
    /// 1 - Φ(z)
    sf: f64,
    /// Density of the largest sample times the step
    weight: f64,
}

impl NormalRange {
    /// φ(z) / φ(0) is below `UNIT_ROUNDOFF` to the left of this.
    const START: f64 = -9.0;

    /// `slope` is that of ln P(W <= w) in ln(w), at the least w that matters.
    fn new(k: f64, slope: f64, upper: bool, tol: f64, with_derivative: bool) -> Self {
        // On Im z = y the integrand is at most exp(k y^2 / 2) times that on the real line. By
        // Poisson summation the error is then 2 exp(-2 π^2 / (k step^2)). For large k the largest
        // sample has a Gumbel density of scale b = 1 / √(2 ln k). Its error exp(-π^2 b / step) is
        // as if k were -4 ln(ε) ln(k) / π^2. Both rules aim for a relative error of ε = `tol`. A
        // short interval also has a peak around its center, of variance 1 / (1 + slope). The zeros
        // of Φ nearest to the real line, at 1.9 +- 2.8i, limit the step as k = 3 does.
        let ln_tol = tol.ln();
        let gumbel = -4.0 * ln_tol * k.ln() / (PI * PI);
        let k_step = k.min(gumbel.max(1.0 + slope)).max(3.0);
        Self {
            k,
            upper,
            tol,
            with_derivative,
            step: PI * (-2.0 / (ln_tol * k_step)).sqrt(),
            median: -ndtri(1.0 / (k + 1.0)),
            nodes: Vec::new(),
        }
    }

    fn node(&mut self, i: usize) -> &Node {
        for j in self.nodes.len()..=i {
            let z = Self::START + self.step * j as f64;
            let others = ((self.k - 1.0) * log_ndtr(z)).exp();
            self.nodes.push(Node {
                z,
                cdf: ndtr(z),
                sf: ndtr(-z),
                weight: self.step * self.k * (-0.5 * z * z).exp() / SQRT_TAU * others,
            });
        }
        &self.nodes[i]
    }

    /// The probability at w, or 0 if it is below `floor`. Only w can underflow, not `ln_w`.
    fn probability(&mut self, w: f64, ln_w: f64, floor: f64) -> Dual {
        let k = self.k;
        let below = range_cdf_bound(k, ln_w);
        // For x = Φ(z - w) / Φ(z), 1 - (1 - x)^(k - 1) is at most (k - 1) x if k >= 2, and at most
        // x if k < 2. The factor is then 2 by Chebyshev's integral inequality, as x increases with
        // z.
        let above = (k.ln() + (k - 1.0).max(2.0).ln() + log_ndtr(-FRAC_1_SQRT_2 * w)).exp();
        let (bound, other, peak) = if self.upper {
            (above, below, self.median.max(0.5 * w))
        } else {
            (below, above, self.median.min(0.5 * w))
        };
        if bound <= floor {
            [0.0, 0.0]
        } else if other < 0.5 * self.tol {
            [1.0, 0.0]
        } else {
            self.integrate(w, ln_w, peak, floor)
        }
    }

    /// Add the terms on either side of `peak` until they are negligible.
    fn integrate(&mut self, w: f64, ln_w: f64, peak: f64, floor: f64) -> Dual {
        let (upper, with_derivative, others) = (self.upper, self.with_derivative, self.k - 1.0);
        let cutoff = 0.5 * self.tol;
        let start = ((peak - Self::START) / self.step) as usize;
        let (mut sum, mut derivative) = (0.0, 0.0);
        let mut add = |i| {
            let node = self.node(i);
            let ln_fraction = node.ln_fraction(w, ln_w);
            let ln_p = others * ln_fraction;
            let term = node.weight * if upper { -ln_p.exp_m1() } else { ln_p.exp() };
            sum += term;
            if with_derivative {
                let ln_density = ln_p - ln_fraction - 0.5 * (node.z - w).powi(2) + ln_w;
                derivative += node.weight * others * ln_density.exp() / (SQRT_TAU * node.cdf);
            }
            term > floor.max(cutoff * sum)
        };
        // The first range ends at least `-START` beyond the peak.
        let _ = (start..2 * start).all(&mut add);
        let _ = (0..start).rev().all(&mut add);
        [sum, if upper { -derivative } else { derivative }]
    }
}

impl Node {
    /// ln(1 - Φ(z - w) / Φ(z)), for the probability that a sample below z is above z - w
    fn ln_fraction(&self, w: f64, ln_w: f64) -> f64 {
        if w < const { pow2(-6) } {
            // The next term of this series in w has a smaller error than the differences below.
            let m = self.z - 0.5 * w;
            let (m2, w2) = (m * m, w * w);
            let series = w2 / 24.0 * (m2 - 1.0 + w2 / 80.0 * ((m2 - 6.0) * m2 + 3.0));
            ln_w - LN_SQRT_TAU - 0.5 * m2 + series.ln_1p() - self.cdf.ln()
        } else if self.z < w {
            (-ndtr(self.z - w) / self.cdf).ln_1p()
        } else {
            ((ndtr(w - self.z) - self.sf) / self.cdf).ln()
        }
    }
}

/// Upper bound on P(W <= w), from the probability of the central interval of width w
fn range_cdf_bound(k: f64, ln_w: f64) -> f64 {
    // φ(0) w is a bound for all w, also where w underflows. For large w a huge k needs the tails.
    let ln_center = if ln_w < 0.0 {
        ln_w - LN_SQRT_TAU
    } else {
        (-erfc(0.5 * FRAC_1_SQRT_2 * ln_w.exp())).ln_1p()
    };
    k * ((k - 1.0) * ln_center).exp()
}

/// d ln P(W <= w) / d ln(w) where the samples are near the center, and about 0 for large w
fn range_log_slope(k: f64, ln_w: f64) -> f64 {
    let w = ln_w.exp().clamp(f64::MIN_POSITIVE, f64::MAX);
    (k - 1.0) * (-0.125 * w * w).exp() * w / (SQRT_TAU * erf(0.5 * FRAC_1_SQRT_2 * w))
}

/// ln(q s) at the peak of P(W <= q s) times the density of ln(s), for s = χ_ν / √ν
fn ln_range_at_peak(ln_q: f64, k: f64, df: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, 0.5 * ((k - 1.0) / df).ln_1p());
    for _ in 0..f64::MANTISSA_DIGITS {
        let t = 0.5 * (lo + hi);
        if df * (2.0 * t).exp_m1() < range_log_slope(k, ln_q + t) {
            lo = t;
        } else {
            hi = t;
        }
    }
    ln_q + lo
}

/// Either tail of the studentized range distribution
fn studentized_range_tail(q: f64, k: f64, df: f64, upper: bool) -> Option<f64> {
    studentized_range(q, k, df, upper, f64::EPSILON, false).map(|[p, _]| p)
}

/// Either tail to a relative error of about `tol`, and its derivative if `with_derivative`
fn studentized_range(
    q: f64,
    k: f64,
    df: f64,
    upper: bool,
    tol: f64,
    with_derivative: bool,
) -> Option<Dual> {
    if !(k > 1.0 && df > 0.0) || q.is_nan() {
        return Some([f64::NAN; 2]);
    }
    if q <= 0.0 || q == f64::INFINITY {
        return Some([f64::from(u8::from((q > 0.0) != upper)), 0.0]);
    }
    if k > MAX_K || df < MIN_DF {
        return None;
    }
    // P(W > w) does not need the narrow peak of P(W <= w) for small w.
    let ln_peak = if upper {
        f64::INFINITY
    } else {
        ln_range_at_peak(q.ln(), k, df)
    };
    if range_cdf_bound(k, ln_peak) == 0.0 {
        return Some([0.0, 0.0]);
    }
    let slope = range_log_slope(k, ln_peak);
    let mut range = NormalRange::new(k, slope, upper, tol, with_derivative);
    let p = if df == f64::INFINITY {
        Some(range.probability(q, q.ln(), 0.0))
    } else {
        average_over_scale(range, q, df, slope)
    };
    p.map(|[p, dp]| [p.clamp(0.0, 1.0), dp])
}

/// Average the probability for the normal range q s over s = χ_ν / √ν, or None if that is too slow.
fn average_over_scale(mut range: NormalRange, q: f64, df: f64, slope: f64) -> Option<Dual> {
    let (k, upper, tol) = (range.k, range.upper, range.tol);
    let ln_tol = tol.ln();
    // For large k, ln(W) has a Gumbel density of scale 1 / (4 ln k). As in `NormalRange::new`, that
    // is as if the power k - 1 of W were this.
    let gumbel = -16.0 * ln_tol * (k.ln() / PI).powi(2);
    let step = 0.5 * log_radius_step(df + (k - 1.0).min(gumbel.max(slope)), -ln_tol);
    // With ln(s) = center + u + 1 - exp(-u) the density s^ν decays double exponentially for u < 0.
    // The slope is 2 at the center, for which `step` is halved. This is near the peak for P(W > w),
    // and near s = 1 / q for P(W <= w), unless a smaller s is negligible.
    let least = if upper {
        f64::MIN_POSITIVE.ln()
    } else {
        ln_tol
    };
    let center = (-(q / (2.0 * df + 1.0).sqrt()).hypot(1.0).ln()).max(least / df);
    let a = 0.5 * df;
    let norm = 2.0 * step * igam_fac(a, a);
    let mut sum = [0.0, 0.0];
    // Add the term at u = i * step. Return false if it and those beyond it are negligible.
    let mut add = |i: i32| {
        let u = step * f64::from(i);
        let t = center - (-u).exp_m1() + u;
        let weight = norm * (1.0 + (-u).exp()) * chi_log_density(a, t).exp();
        let floor = (0.5 * tol * sum[0]).max(DENORM_MIN) / weight;
        if !(floor < 1.0) {
            return false;
        }
        let [p, dp] = range.probability(q * t.exp(), q.ln() + t, floor);
        sum = [sum[0] + weight * p, sum[1] + weight * dp];
        // P(W > w) stays 0 for larger w, and P(W <= w) for smaller w.
        p > 0.0 || upper == (i < 0)
    };
    let too_slow = (0..MAX_TERMS).all(&mut add) || (1..MAX_TERMS).all(|i| add(-i));
    (!too_slow).then_some(sum)
}

/// Quantile as if the differences of the k (k - 1) / 2 pairs of samples were independent
fn independent_pairs_quantile(p: f64, k: f64, df: f64, upper: bool) -> f64 {
    let ln_cdf = if upper { (-p).ln_1p() } else { p.ln() };
    // With a small df the lower quantile could be so much too large that Newton's method fails.
    let df = if upper { df } else { f64::INFINITY };
    let pair_sf = -(2.0 * ln_cdf / (k * (k - 1.0))).exp_m1();
    -SQRT_2 * stdtri(df, 0.5 * pair_sf)
}

/// Quantile by Newton's method for ln(q), or None if it does not converge
fn newton_quantile(p: f64, k: f64, df: f64, upper: bool) -> Option<f64> {
    let mut q = independent_pairs_quantile(p, k, df, upper);
    // The first pass has a less accurate tail, which is about 3 times as fast.
    for tol in [SQRT_EPSILON, f64::EPSILON] {
        let residual = |ln_ratio: f64| {
            let tail = studentized_range(q * ln_ratio.exp(), k, df, upper, tol, true);
            tail.map_or((f64::NAN, f64::NAN), |[tail, dp]| ((tail / p).ln(), dp / tail))
        };
        // The error after a step is about the square of that step.
        let (ln_ratio, status) = find_root_newton(residual, 0.0, 0.0, tol.sqrt(), 8);
        if status != NewtonRootFinderStatus::Success {
            return None;
        }
        q *= ln_ratio.exp();
    }
    Some(q)
}

/// Root in ln(q) of the logarithm of either tail relative to p
fn ln_quantile(p: f64, k: f64, df: f64, upper: bool) -> Option<f64> {
    let failed = Cell::new(false);
    // 0 ends the search where the tail is `None`.
    let residual = |ln_q: f64| {
        let tail = studentized_range_tail(ln_q.exp().min(f64::MAX), k, df, upper);
        failed.set(tail.is_none());
        tail.map_or(0.0, |tail| (tail / p).ln())
    };
    let (lo, hi) = (DENORM_MIN.ln(), f64::MAX.ln());
    let (a, b, fa, fb, status) =
        bracket_root_for_cdf_inversion(residual, 0.0, lo, hi, -2.0, 2.0, 4.0, 4.0, !upper, 64);
    let ln_q = match status {
        0 => find_root_chandrupatla(residual, a, b, fa, fb, f64::EPSILON, f64::EPSILON, 100).0,
        1 => f64::NEG_INFINITY,
        _ => f64::INFINITY,
    };
    (!failed.get() && !ln_q.is_nan()).then_some(ln_q)
}

/// Inverse of either tail of the studentized range distribution
fn studentized_range_quantile(p: f64, k: f64, df: f64, upper: bool) -> Option<f64> {
    if !(k > 1.0 && df > 0.0 && (0.0..=1.0).contains(&p)) {
        Some(f64::NAN)
    } else if p > 0.5 {
        // 1 - p is exact, and the smaller tail determines q best.
        studentized_range_quantile(1.0 - p, k, df, !upper)
    } else if p == 0.0 {
        Some(if upper { f64::INFINITY } else { 0.0 })
    } else {
        newton_quantile(p, k, df, upper).or_else(|| ln_quantile(p, k, df, upper).map(f64::exp))
    }
}

/// Cumulative distribution function of the studentized range distribution
///
/// # Definition
///
/// $$ P(Q \le q), \qquad Q = \frac{\max_i Z_i - \min_i Z_i}{\sqrt{V / \nu}} $$
///
/// where $Z_1, \ldots, Z_k \sim N(0, 1)$ and $V \sim \chi^2_\nu$ are independent, with $\nu$ = `df`
/// [^Lund]. Real $k$ is defined by the integral
///
/// $$ P(Q \le q) = k \int_0^\infty f(s) \int_{-\infty}^\infty \varphi(z)
///     \left[ \Phi(z) - \Phi(z - q s) \right]^{k - 1} dz\\, ds $$
///
/// where $f$ is the density of $\sqrt{V / \nu}$.
///
/// - At $\nu = \infty$, $Q$ is the range of the normal variables
/// - 0 for $q \le 0$ and 1 for $q = \infty$
/// - Returns `Some(NaN)` if $k \le 1$, $\nu \le 0$, or an argument is NaN.
/// - Returns `None` if $k > 10^{100}$ or $0 < \nu < 10^{-10}$, except at these $q$.
/// - Returns `None` if the evaluation is too expensive, which requires $k > 10^9$ or $q > 10^{15}$.
///
/// [^Lund]: Lund and Lund, [Algorithm AS 190: Probabilities and Upper Quantiles for the Studentized
///     Range](https://doi.org/10.2307/2347300), 1983.
///
/// # See also
///
/// - [`studentized_range_sf`]: Survival function
/// - [`studentized_range_icdf`]: Inverse in $q$
/// - [`stdtr`](crate::stdtr): CDF of the Student t distribution, for $k = 2$
#[must_use]
pub fn studentized_range_cdf(q: f64, k: f64, df: f64) -> Option<f64> {
    studentized_range_tail(q, k, df, false)
}

/// Survival function of the studentized range distribution
///
/// # Definition
///
/// $$ P(Q > q), \qquad Q = \frac{\max_i Z_i - \min_i Z_i}{\sqrt{V / \nu}} $$
///
/// where $Z_1, \ldots, Z_k \sim N(0, 1)$ and $V \sim \chi^2_\nu$ are independent, with $\nu$ = `df`
/// [^Lund]. Real $k$ is defined by the integral
///
/// $$ P(Q > q) = k \int_0^\infty f(s) \int_{-\infty}^\infty \varphi(z) \left( \Phi(z)^{k - 1} -
///     \left[ \Phi(z) - \Phi(z - q s) \right]^{k - 1} \right) dz\\, ds $$
///
/// where $f$ is the density of $\sqrt{V / \nu}$.
///
/// - At $\nu = \infty$, $Q$ is the range of the normal variables
/// - 1 for $q \le 0$ and 0 for $q = \infty$
/// - Returns `Some(NaN)` if $k \le 1$, $\nu \le 0$, or an argument is NaN.
/// - Returns `None` if $k > 10^{100}$ or $0 < \nu < 10^{-10}$, except at these $q$.
/// - Returns `None` if the evaluation is too expensive, which requires $k > 10^9$ or $q > 10^{15}$.
///
/// [^Lund]: Lund and Lund, [Algorithm AS 190: Probabilities and Upper Quantiles for the Studentized
///     Range](https://doi.org/10.2307/2347300), 1983.
///
/// # See also
///
/// - [`studentized_range_cdf`]: Cumulative distribution function
/// - [`studentized_range_isf`]: Inverse in $q$
/// - [`stdtr`](crate::stdtr): CDF of the Student t distribution, for $k = 2$
#[must_use]
pub fn studentized_range_sf(q: f64, k: f64, df: f64) -> Option<f64> {
    studentized_range_tail(q, k, df, true)
}

/// Inverse of [`studentized_range_cdf`] with respect to $q$
///
/// - 0 at $p = 0$ and $\infty$ at $p = 1$, or if $q$ is out of range for `f64`
/// - Returns `Some(NaN)` if $p \notin [0, 1]$, $k \le 1$, `df` $\le 0$, or an argument is NaN.
/// - Returns `None` if $0 \lt p \lt 1$ and [`studentized_range_cdf`] fails in the search for $q$.
///
/// # See also
///
/// - [`studentized_range_isf`]: Inverse of the survival function, for $p$ close to 1
#[must_use]
pub fn studentized_range_icdf(p: f64, k: f64, df: f64) -> Option<f64> {
    studentized_range_quantile(p, k, df, false)
}

/// Inverse of [`studentized_range_sf`] with respect to $q$
///
/// The critical value of Tukey's range test at the significance level $p$.
///
/// - $\infty$ at $p = 0$ and 0 at $p = 1$, or if $q$ is out of range for `f64`
/// - Returns `Some(NaN)` if $p \notin [0, 1]$, $k \le 1$, `df` $\le 0$, or an argument is NaN.
/// - Returns `None` if $0 \lt p \lt 1$ and [`studentized_range_sf`] fails in the search for $q$.
///
/// # See also
///
/// - [`studentized_range_icdf`]: Inverse of the cumulative distribution function
#[must_use]
pub fn studentized_range_isf(p: f64, k: f64, df: f64) -> Option<f64> {
    studentized_range_quantile(p, k, df, true)
}
