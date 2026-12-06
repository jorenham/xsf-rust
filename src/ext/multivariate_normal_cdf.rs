use core::f64::consts::{FRAC_1_SQRT_2, TAU};
use core::ops::RangeInclusive;
use std::sync::LazyLock;

use super::multivariate_t::{bivariate_t_cdf, trivariate_t_cdf_impl};
use super::multivariate_t_cdf::{T_RELATIVE_TOLERANCE, student_box_probability, student_interval};
use crate::utils::{DENORM_MIN, SQRT_EPSILON, SQRT_FRAC_2_PI, SQRT_TAU, neg_if_odd};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, two_prod, two_sum};
use crate::xsf::{bivariate_normal_cdf_impl, erfdiff, ndtr, ndtri, stdtr, trivariate_normal_cdf};

/// Binary64 unit roundoff.
pub(super) const U: f64 = 0.5 * f64::EPSILON;
/// Absolute cutoff one word below double-double precision.
const SCHUR_FLOOR: f64 = U * U * U;
/// Number of independently shifted copies of the integration sequence.
const SHIFT_COUNT: usize = 8;
/// Four shifts met the stopping rule with fewer evaluations on the rare-box survey.
const EP_SHIFT_COUNT: usize = 4;
/// Initial number of points per shift before estimating the integration error.
pub(super) const INITIAL_POINTS_PER_SHIFT: usize = 1 << 7;
/// Absolute tolerance for the specialized trivariate normal CDF.
const TRIVARIATE_ABSOLUTE_TOLERANCE: f64 = 1e-14;
/// Gap from unit correlation below which rounding can distort the specialized normal CDFs.
const NEAR_UNIT_CORRELATION_THRESHOLD: f64 = 1e-14;
// The compensated Schur residual has O(u^2) absolute error in addition to relative rounding.
const MIN_NORMAL_PAIR_RESIDUAL: f64 = U * U / BOX_RELATIVE_TOLERANCE;
// Allow 32u for correlation normalization and evaluation of the minors.
const MIN_STUDENT_CORNER_RESIDUAL: f64 = 32.0 * U / T_RELATIVE_TOLERANCE;
/// Switch to the error function difference if subtraction loses more than four bits.
pub(super) const SUBTRACTION_CANCELLATION_THRESHOLD: f64 = 1.0 / 16.0;
/// Reject low-dimensional corner sums whose cancellation amplifies rounding too much.
const CORNER_CANCELLATION_THRESHOLD: f64 = 1e-4;
/// Multipliers for the embedded lattice of Cools, Kuo, and Nuyens (2006), up to 2^20 points.
/// <https://people.cs.kuleuven.be/~dirk.nuyens/taiwan/exod2_base2_m20_CKN.txt>
const LATTICE_MULTIPLIERS: [u32; 32] = [
    1, 182667, 469891, 498753, 110745, 446247, 250185, 118627, 245333, 283199, 408519, 391023,
    246327, 126539, 399185, 461527, 300343, 69681, 516695, 436179, 106383, 238523, 413283, 70841,
    47719, 300129, 113029, 123925, 410745, 211325, 17489, 511893,
];
/// Converts a reversed 32-bit lattice index to a fraction.
const LATTICE_INDEX_SCALE: f64 = 1.0 / (1_u64 << u32::BITS) as f64;
/// Limit on the width and the width times the tail slope for the midpoint expansion.
const MAX_MIDPOINT_WIDTH_OR_SLOPE: f64 = 1e-3;
/// Smallest and largest absolute error targets for the normal box integral.
const BOX_ABSOLUTE_TOLERANCE: [f64; 2] = [1e-18, 1e-6];
/// Relative error target for the normal box integral.
pub(super) const BOX_RELATIVE_TOLERANCE: f64 = 1e-4;
/// Gaussian grid tail target for relative accuracy down to the squared box tolerance.
pub(super) const FACTOR_TAIL: f64 =
    BOX_RELATIVE_TOLERANCE * BOX_RELATIVE_TOLERANCE * BOX_RELATIVE_TOLERANCE;
/// Total point budget across all shifts.
const BOX_POINT_BUDGET: usize = 1 << 15;
/// Loading-to-residual scale ratio above which to cluster points and use the full budget.
const NARROW_CONDITIONAL_SCALE_RATIO: f64 = 256.0;
/// Leading interval width, in marginal standard deviations, above which EP keeps the cubic map.
// It also smooths steep conditionals. Its Jacobian adds variation to nearly flat EP weights.
const EP_CUBIC_WIDTH: f64 = 2.0;
/// First-loading to residual-scale ratio above which EP keeps the cubic map.
const EP_STEEP_LOADING_RATIO: f64 = 2.0;
/// Leading pivot masses for which EP beat the ordinary lattice in the survey.
const EP_PIVOT_MASS: RangeInclusive<f64> = 1e-4..=0.45;
const EP_MAX_SWEEPS: usize = 8;
const EP_TRIAL_POINTS_PER_SHIFT: usize = 8 * INITIAL_POINTS_PER_SHIFT;
const EP_MAX_POINTS_PER_SHIFT: usize = 4 * EP_TRIAL_POINTS_PER_SHIFT;
const EP_MAX_PILOT_RELATIVE_SPREAD: f64 = 32.0 * BOX_RELATIVE_TOLERANCE;
const EP_WIDE_INTERVAL: f64 = 2.0;
const EP_INACTIVE_TAIL: f64 = 3.0;
const EP_NONPIVOT_LOADING_RATIO: f64 = 4.0 / 3.0;
/// Budget for conditional normal evaluations: a full 2^14-point level in 13 integration
/// dimensions fits the benchmark timing window.
const CONDITIONAL_EVALUATION_BUDGET: usize = 13 << 14;
/// Largest box that can use the initial level within the evaluation budget.
const MAX_DIMENSION: usize =
    1 + CONDITIONAL_EVALUATION_BUDGET / (SHIFT_COUNT * INITIAL_POINTS_PER_SHIFT);
/// Multiplier of the standard error across shifts.
const STANDARD_ERROR_MULTIPLIER: f64 = 3.0;

/// Probability that a centered multivariate normal vector lies within rectangular bounds
///
/// # Definition
///
/// $$
/// P(\mathrm{lower} \le X \le \mathrm{upper})
/// = \int_{[\mathrm{lower},\,\mathrm{upper}]}
/// \frac{\exp(-x^\mathsf{T}\Sigma^{-1}x/2)}{(2\pi)^{n/2}\sqrt{\det\Sigma}}\,\mathrm{d}x
/// $$
///
/// where $X$ is an $n$-dimensional centered normal vector with covariance $\Sigma$ [^Genz].
///
/// - Support: `lower` and `upper` have equal nonzero length $n$, with `lower[i] <= upper[i]`.
///   Bounds may be infinite. At most 209 coordinates may differ from $[-\infty, \infty]$.
///   Equal bounds in any coordinate give zero probability.
///   `cov` contains the $n^2$ entries of a finite, symmetric positive-definite covariance
///   matrix in row-major order.
/// - Approximate
/// - NaN for invalid bounds, shape, or covariance. Each variance must be positive, and each
///   coordinate pair and the retained marginal must be numerically positive definite.
///
/// [^Genz]: Genz, [Numerical Computation of Multivariate Normal
///     Probabilities](https://doi.org/10.1080/10618600.1992.10477010), 1992.
///
/// # See also
///
/// - [`bivariate_normal_cdf`](crate::bivariate_normal_cdf): CDF of the standard bivariate normal distribution
/// - [`trivariate_normal_cdf`]: CDF of the standard trivariate normal distribution
#[must_use]
pub fn multivariate_normal_cdf(lower: &[f64], upper: &[f64], cov: &[f64]) -> f64 {
    box_probability(lower, upper, cov, f64::INFINITY)
}

/// Screen the matrix and integrate the retained normal or Student t marginal.
pub(super) fn box_probability(lower: &[f64], upper: &[f64], cov: &[f64], df: f64) -> f64 {
    let n = lower.len();
    let student = df.is_finite();
    if n == 0
        || n != upper.len()
        || n.checked_mul(n) != Some(cov.len())
        || !lower.iter().zip(upper).all(|(&lo, &hi)| lo <= hi)
    {
        return f64::NAN;
    }

    let indices: Vec<_> = (0..n)
        .filter(|&i| lower[i] != f64::NEG_INFINITY || upper[i] != f64::INFINITY)
        .collect();
    if indices.len() > MAX_DIMENSION {
        return f64::NAN;
    }

    // Scale by powers of two to keep variances near unity without rounding the covariance.
    let mut scaled = Vec::with_capacity(n);
    for (i, &v) in cov.iter().step_by(n + 1).enumerate() {
        if !v.is_finite() || v <= 0.0 {
            return f64::NAN;
        }
        let s = f64::from_bits(v.sqrt().to_bits() & f64::INFINITY.to_bits());
        let sign_scale = if lower[i] > -upper[i] { -s } else { s };
        scaled.push((sign_scale, (v / s) / s));
    }
    for (i, &(s, v)) in scaled.iter().enumerate() {
        for (j, &(t, w)) in scaled[..i].iter().enumerate() {
            let c = cov[i * n + j];
            if c != cov[j * n + i] {
                return f64::NAN;
            }
            if c.abs() >= cov[i * n + i].min(cov[j * n + j]) {
                let c = scaled_covariance(c, s, t);
                let d = schur_numerator(v, w, c, c);
                if d <= 0.0 || !d.is_finite() {
                    return f64::NAN;
                }
            }
        }
    }

    // Independent normal marginals factor out of the box integral.
    let mut p = 1.0;
    let mut joint = Vec::new();
    let mut bounds = Vec::new();
    for &i in &indices {
        let (lo, hi) = (lower[i], upper[i]);
        let (s, v) = scaled[i];
        let ends = reflect_interval([lo, hi], s < 0.0);
        if student && indices.len() == 1 {
            return student_interval(ends, cov[i * n + i].sqrt(), df);
        }
        let ends = ends.map(|x| x / s.abs());
        let width = if lo == hi { 0.0 } else { (hi - lo) / s.abs() };
        let b = StandardizedBounds { ends, width };
        if student || indices.iter().any(|&j| j != i && cov[i * n + j] != 0.0) {
            joint.push(i);
            bounds.push(b);
        } else {
            p *= b.conditional_normal(0.0, v.sqrt()).mass;
        }
    }
    let m = joint.len();
    if m == 0 {
        return p;
    }

    let cov = {
        let mut a = vec![0.0; m * m];
        for (i, &k) in joint.iter().enumerate() {
            let (s, v) = scaled[k];
            a[i * m + i] = v;
            for (j, &l) in joint[..i].iter().enumerate() {
                let c = scaled_covariance(cov[k * n + l], s, scaled[l].0);
                a[i * m + j] = c;
                a[j * m + i] = c;
            }
        }
        a
    };
    let mut chol = cov.clone();
    // The pairwise check already certifies a bivariate marginal.
    let fast = m == 2 || shifted_cholesky(&mut chol, m);
    if !fast && !verified_schur(&cov, m) {
        return f64::NAN;
    }
    if p == 0.0 || bounds.iter().any(|b| b.width == 0.0) {
        return p * 0.0;
    }
    if let Some(value) = wide_box_probability(&cov, &bounds, df)
        .or_else(|| low_dimensional_box_probability(&cov, &bounds, df))
    {
        return p * value;
    }
    if let Some(value) = (!student && m >= 4)
        .then(|| factor_box_probability(&cov, &bounds))
        .flatten()
    {
        return p * value;
    }
    let d = m - usize::from(!student);
    let budget = BOX_POINT_BUDGET.min(CONDITIONAL_EVALUATION_BUDGET / d);
    if !student {
        if let Some(value) =
            chain_box_probability(&cov, &bounds, budget, |chain| chain.box_mass(1.0))
        {
            return p * value;
        }
    }
    // Integration uses the unshifted covariance.
    let ordered = fast
        .then(|| {
            chol.copy_from_slice(&cov);
            pivoted_cholesky(&mut chol, &bounds, |v, x| move |c, y| schur_numerator(v, c, x, y) / v)
        })
        .flatten()
        .or_else(|| {
            let mut dd: Vec<_> = cov.iter().copied().map(Dd::from).collect();
            let ordered = pivoted_cholesky(&mut dd, &bounds, |v, x| {
                let q = x / v;
                move |c, y| c - q * y
            })?;
            chol.iter_mut().zip(dd).for_each(|(c, d)| *c = d.into());
            Some(ordered)
        });
    let Some(ordered) = ordered else {
        return f64::NAN;
    };
    p * if student {
        student_box_probability(&cov, &bounds, &chol, &ordered, df, budget)
    } else {
        integrate_box(&chol, &ordered, None, budget)
    }
}

/// Relative error target for the normal and Student t chain integrals.
pub(super) const CHAIN_TOLERANCE: f64 = 2e-12;
/// Clip interior coordinates at ten marginal standard deviations.
const CHAIN_CUTOFF: f64 = 10.0;
/// Marginal tail allowance, since P(|Z| > 10) < 1.53e-23.
const CHAIN_TAIL: f64 = 2e-23;
/// Density evaluations per lattice coordinate that fit the release timing budget.
const CHAIN_BUDGET_MULTIPLIER: usize = 16;
/// Rule orders and widths in conditional sigmas, with remainders 7.87e-25 and 9.71e-25.
const CHAIN_RULE_SPECS: [(usize, f64); 2] = [(8, 3.0 / 8.0), (20, 4.0)];
/// Panel error bound from max |phi^(2m)| <= (2m-1)!! / sqrt(2*pi).
const CHAIN_PANEL_ERROR: f64 = 1e-24;

/// Nodes on [0, 1], with the normal density constant included in the weights.
static CHAIN_RULES: LazyLock<[Vec<(f64, f64)>; 2]> = LazyLock::new(|| {
    CHAIN_RULE_SPECS.map(|(order, _)| {
        let (x, w) = crate::roots_sh_legendre(order);
        x.into_iter()
            .zip(w)
            .map(|(x, w)| (x, w / SQRT_TAU))
            .collect()
    })
});

/// Standardized bounds and conditional normal parameters for one coordinate.
struct ChainStep {
    bounds: StandardizedBounds,
    rho: f64,
    residual: f64,
}

/// Gaussian chain and the remaining density evaluation budget.
pub(super) struct MarkovChain {
    steps: Vec<ChainStep>,
    remaining: usize,
}

/// Accept a chain integral whose quadrature and covariance errors fit the relative target.
pub(super) fn chain_box_probability(
    cov: &[f64],
    bounds: &[StandardizedBounds],
    budget: usize,
    integrate: impl FnOnce(&mut MarkovChain) -> Option<(f64, f64)>,
) -> Option<f64> {
    let n = bounds.len();
    if n < 3 {
        return None;
    }
    let steps = chain_steps(cov, bounds)?;
    let kl = chain_covariance_kl(cov, &steps)?;
    let mut chain = MarkovChain {
        steps,
        remaining: CHAIN_BUDGET_MULTIPLIER * n * budget,
    };
    let (p, error) = integrate(&mut chain)?;
    // Bernoulli KL also gives delta^2 <= 2*kl*(p + error + delta) for the box mass.
    let box_error = kl + kl.sqrt() * (kl + 2.0 * (p + error)).sqrt();
    let covariance_error = (0.5 * kl).sqrt().min(box_error);
    // Analytic quadrature and covariance errors; floating-point evaluation is not included.
    let error = error + covariance_error;
    (p > 0.0 && error <= CHAIN_TOLERANCE * (p - error)).then(|| p.min(1.0))
}

/// Compute standardized chain transitions from the diagonal and adjacent entries.
fn chain_steps(cov: &[f64], bounds: &[StandardizedBounds]) -> Option<Vec<ChainStep>> {
    let n = bounds.len();
    let mut steps = Vec::with_capacity(n);
    for (i, (row, b)) in cov.chunks_exact(n).zip(bounds).enumerate() {
        let v = row[i];
        let (rho, variance) = if i == 0 {
            (0.0, 1.0)
        } else {
            let w = cov[(i - 1) * (n + 1)];
            let c = row[i - 1];
            let vw = v * w;
            (c / vw.sqrt(), schur_numerator(v, w, c, c) / vw)
        };
        // Keep rounding of the transition means small on the innovation scale.
        if variance * CHAIN_TOLERANCE <= 8.0 * f64::EPSILON {
            return None;
        }
        steps.push(ChainStep {
            bounds: b.scaled(v.sqrt().recip()),
            rho,
            residual: variance.sqrt(),
        });
    }
    Some(steps)
}

/// Screen chain identities and bound Gaussian KL divergence in innovation coordinates.
fn chain_covariance_kl(cov: &[f64], steps: &[ChainStep]) -> Option<f64> {
    let n = steps.len();
    // Start above zero to cover underflow of the squared entries.
    let mut squared = f64::MIN_POSITIVE;
    for (i, row) in cov.chunks_exact(n).enumerate().skip(2) {
        let prev = &cov[(i - 1) * n..i * n];
        let w = prev[i - 1];
        let link = row[i - 1];
        let scale = w * row[i].sqrt() * steps[i].residual;
        let mut previous = 0.0;
        for (j, step) in steps[..i].iter().enumerate() {
            let a = row[j] * w;
            let b = prev[j] * link;
            if (a - b).abs() > 8.0 * f64::EPSILON * a.abs().max(b.abs()) {
                return None;
            }
            // Bound Cov(innovation_i, X_j) for marginally standardized X_j.
            let low = prev[j].mul_add(link, -b);
            let high = row[j].mul_add(w, -b);
            let mismatch = (high - low).abs() + f64::EPSILON * high.abs() + 2.0 * DENORM_MIN;
            let current = mismatch / (scale * cov[j * (n + 1)].sqrt());
            let entry = (current + step.rho.abs() * previous) / step.residual;
            squared += entry * entry;
            previous = current;
        }
    }
    // The innovation covariance is I+E with zero diagonal in E.
    // For ||E||_F <= 1/2, KL <= ||E||_F^2/2 <= squared, also after chi mixing.
    (squared <= 1.0 / 16.0).then_some(squared)
}

impl MarkovChain {
    /// Integrate one Gaussian box at the given radial scale.
    pub(super) fn box_mass(&mut self, radius: f64) -> Option<(f64, f64)> {
        let first = self.steps[0].bounds.scaled(radius);
        let mut previous: Vec<(f64, f64)> = Vec::new();
        let mut current = Vec::new();
        let mut error = 0.0;
        for (mid, right) in self.steps[1..].iter().zip(&self.steps[2..]) {
            let panels = ChainPanels::new(mid, right, radius, previous.len(), &mut self.remaining)?;
            if panels.count == 0 {
                return Some((0.0, CHAIN_TAIL));
            }
            error += CHAIN_PANEL_ERROR * panels.count as f64 + CHAIN_TAIL;
            panels.propagate(first, mid, right, &previous, &mut current);
            core::mem::swap(&mut previous, &mut current);
        }
        let last = &self.steps[self.steps.len() - 1];
        let b = last.bounds.scaled(radius);
        let p = previous
            .iter()
            .map(|&(mean, mass)| mass * b.conditional_normal(mean, last.residual).mass)
            .sum();
        Some((p, error))
    }
}

/// Quadrature panels for one clipped interior interval.
struct ChainPanels {
    lo: f64,
    step: f64,
    count: usize,
    rule: &'static [(f64, f64)],
}

impl ChainPanels {
    /// Clip the interval, choose the rule, and debit the shared evaluation budget.
    fn new(
        mid: &ChainStep,
        right: &ChainStep,
        radius: f64,
        previous_sites: usize,
        remaining: &mut usize,
    ) -> Option<Self> {
        let b = mid.bounds.scaled(radius);
        let lo = b.ends[0].max(-CHAIN_CUTOFF);
        let hi = b.ends[1].min(CHAIN_CUTOFF);
        let width = if [lo, hi] == b.ends { b.width } else { hi - lo };
        // The inverse conditional sigma given both neighbors is sqrt of the precision diagonal.
        let span = width * mid.residual.recip().hypot(right.rho / right.residual);
        let index = usize::from(span > CHAIN_RULE_SPECS[0].1);
        let rule = &CHAIN_RULES[index];
        let count = (span / CHAIN_RULE_SPECS[index].1).ceil() as usize;
        let sites = count.checked_mul(rule.len())?;
        *remaining = remaining.checked_sub(sites.checked_mul(previous_sites.max(1))?)?;
        Some(Self {
            lo,
            step: width / count as f64,
            count,
            rule,
        })
    }

    /// Propagate weighted densities to the sites of the current panels.
    fn propagate(
        &self,
        first: StandardizedBounds,
        mid: &ChainStep,
        right: &ChainStep,
        previous: &[(f64, f64)],
        current: &mut Vec<(f64, f64)>,
    ) {
        current.clear();
        for panel in 0..self.count {
            for &(z, w) in self.rule {
                let x = self.lo + self.step * (panel as f64 + z);
                let density = if previous.is_empty() {
                    (-0.5 * x * x).exp() * first.conditional_normal(mid.rho * x, mid.residual).mass
                } else {
                    previous
                        .iter()
                        .map(|&(mean, mass)| {
                            let d = (x - mean) / mid.residual;
                            mass * (-0.5 * d * d).exp()
                        })
                        .sum::<f64>()
                        / mid.residual
                };
                current.push((right.rho * x, w * self.step * density));
            }
        }
    }
}

/// Reflect an interval about zero.
fn reflect_interval([a, b]: [f64; 2], reflect: bool) -> [f64; 2] {
    if reflect { [-b, -a] } else { [a, b] }
}

/// Scale a covariance entry by the signed powers of two for its coordinates.
fn scaled_covariance(c: f64, s: f64, t: f64) -> f64 {
    // Dividing by the smaller scale first also preserves tiny off-diagonal entries.
    if s.abs() <= t.abs() {
        (c / s) / t
    } else {
        (c / t) / s
    }
}

/// Compute a*b - x*y while preserving a small Schur complement.
fn schur_numerator(a: f64, b: f64, x: f64, y: f64) -> f64 {
    let (q, e) = two_prod(x, y);
    a.mul_add(b, -q) - e
}

/// A box with at most one appreciable marginal tail can round to its marginal probability.
fn wide_box_probability(cov: &[f64], bounds: &[StandardizedBounds], df: f64) -> Option<f64> {
    let n = bounds.len();
    // At most 2n omitted tails cost at most u/4 in total.
    let tol = U / (8.0 * n as f64);
    let z = gaussian_cutoff(tol);
    let mut active = bounds
        .iter()
        .zip(cov.iter().step_by(n + 1))
        .filter_map(|(b, v)| {
            let s = v.sqrt();
            let [a, b_hi] = b.ends;
            let wide = a <= -z * s
                && b_hi >= z * s
                && (df == f64::INFINITY || stdtr(df, a.max(-b_hi) / s) <= tol);
            (!wide).then_some((b, s))
        });
    match (active.next(), active.next()) {
        (None, _) => Some(1.0),
        (Some((b, s)), None) => {
            let p = if df.is_finite() {
                student_interval(b.ends, s, df)
            } else {
                b.conditional_normal(0.0, s).mass
            };
            (p >= 0.5).then_some(p)
        },
        _ => None,
    }
}

fn student_corner_min_residual(cov: &[f64], n: usize) -> f64 {
    let (a, b, x) = (cov[0], cov[n + 1], cov[1]);
    let ab = schur_numerator(a, b, x, x);
    let residual = ab / (a * b);
    if n == 2 || residual <= MIN_STUDENT_CORNER_RESIDUAL {
        return residual;
    }
    let (c, y, z) = (cov[8], cov[2], cov[5]);
    let ac = schur_numerator(a, c, y, y);
    let bc = schur_numerator(b, c, z, z);
    let cross = schur_numerator(a, z, x, y);
    // The determinant of the Schur numerator is a * det(cov).
    residual
        .min(ac / (a * c))
        .min(bc / (b * c))
        .min(schur_numerator(ab, ac, cross, cross) / (a * a * b * c))
}

/// Reuse the specialized CDFs when the corner sum is well conditioned.
fn low_dimensional_box_probability(
    cov: &[f64],
    bounds: &[StandardizedBounds],
    df: f64,
) -> Option<f64> {
    let n = bounds.len();
    if n > 3 {
        return None;
    }
    let s = |i: usize| cov[i * n + i].sqrt();
    let r = |i: usize, j: usize| (cov[i * n + j] / s(i)) / s(j);
    let r12 = r(0, 1);
    let [a, b] = [0, 1].map(|i| bounds[i].ends.map(|x| x / s(i)));
    let c = if n == 3 {
        bounds[2].ends.map(|x| x / s(2))
    } else {
        [f64::NEG_INFINITY, f64::INFINITY]
    };
    let one_sided = [a[0], b[0], c[0]] == [f64::NEG_INFINITY; 3];
    let pair_determinant = || schur_numerator(cov[0], cov[3], cov[1], cov[1]);
    if n == 2 && one_sided && a[1] == 0.0 && b[1] == 0.0 {
        // The orthant angle preserves the covariance residual near +/-1.
        return Some(pair_determinant().sqrt().atan2(-cov[1]) / TAU);
    }
    let (r13, r23) = if n == 3 {
        (r(0, 2), r(1, 2))
    } else {
        (0.0, 0.0)
    };
    let student = df.is_finite();
    let student_residual = student.then(|| student_corner_min_residual(cov, n));
    // 1 - r12^2 from the covariance, which resolves r12 rounded to +/-1
    let residual = (n == 2 && !student).then(|| pair_determinant() / (cov[0] * cov[3]));
    if let Some(s2) = residual {
        let max_abs = |ends: [f64; 2]| {
            ends.into_iter()
                .filter(|x| x.is_finite())
                .map(f64::abs)
                .fold(0.0, f64::max)
        };
        // Bound endpoint rounding relative to the conditional standard deviation.
        let error = U * (max_abs(a) + max_abs(b));
        let budget = BOX_RELATIVE_TOLERANCE * s2.sqrt();
        if s2 <= MIN_NORMAL_PAIR_RESIDUAL || error > budget {
            return None;
        }
        if one_sided {
            let (p, dropped) = bivariate_normal_cdf_impl(a[1], b[1], r12, residual);
            // The conditional mean of a unit Gaussian on mass p is bounded by sqrt(-2 log p).
            let slope = (-2.0 * p.max(DENORM_MIN).ln()).sqrt();
            let usable = dropped <= BOX_RELATIVE_TOLERANCE * p && error * slope <= budget;
            // Like integration, cap at the smaller marginal.
            return (usable && p.is_finite()).then_some(p.min(ndtr(a[1].min(b[1]))));
        }
    }
    let unresolved = match student_residual {
        Some(d) => d <= MIN_STUDENT_CORNER_RESIDUAL,
        None => {
            residual.is_none()
                && [r12, r13, r23]
                    .into_iter()
                    .any(|r| 1.0 - r.abs() < NEAR_UNIT_CORRELATION_THRESHOLD)
        },
    };
    if unresolved {
        return None;
    }
    let corner = |a, b, c| match (n, student) {
        (2, true) => bivariate_t_cdf(a, b, r12, df),
        (_, true) => trivariate_t_cdf_impl(
            [a, b, c],
            [r12, r13, r23],
            df,
            Some(CORNER_CANCELLATION_THRESHOLD.sqrt()),
        ),
        (2, false) => bivariate_normal_cdf_impl(a, b, r12, residual).0,
        (_, false) => trivariate_normal_cdf(a, b, c, r12, r13, r23, TRIVARIATE_ABSOLUTE_TOLERANCE),
    };
    let (mut value, mut total) = (0.0, 0.0);
    for (i, a) in a.into_iter().enumerate() {
        for (j, b) in b.into_iter().enumerate() {
            for (k, c) in c.into_iter().enumerate() {
                if [a, b, c].contains(&f64::NEG_INFINITY) {
                    continue;
                }
                let p = corner(a, b, c);
                total += p;
                value += neg_if_odd(i + j + k, -p);
            }
        }
    }
    // The Student t kernels use relative quadrature tolerances.
    let tol = if student {
        0.0
    } else if n == 3 {
        TRIVARIATE_ABSOLUTE_TOLERANCE / BOX_RELATIVE_TOLERANCE
    } else {
        TRIVARIATE_ABSOLUTE_TOLERANCE
    };
    (value > (CORNER_CANCELLATION_THRESHOLD * total).max(tol))
        .then_some(value.clamp(0.0, 1.0))
        .filter(|p| p.is_finite())
        // The log-density slope amplifies residual rounding in the tail.
        .filter(|p| {
            student_residual.is_none_or(|d| d >= MIN_STUDENT_CORNER_RESIDUAL * (-p.ln()).max(1.0))
        })
}

/// Factor the scaled covariance, pivoting on the smallest conditional interval mass.
fn pivoted_cholesky<T: Copy + From<f64> + Into<f64>, F: Fn(T, T) -> T>(
    chol: &mut [T],
    bounds: &[StandardizedBounds],
    schur: impl Fn(T, T) -> F,
) -> Option<Vec<StandardizedBounds>> {
    let n = bounds.len();
    let mut ordered: Vec<_> = bounds.iter().map(|&b| (b, 0.0)).collect();
    for k in 0..n {
        let mut best: Option<(usize, f64, TruncatedNormal)> = None;
        for i in k..n {
            let v: f64 = chol[i * n + i].into();
            if !v.is_finite() || v <= 0.0 {
                return None;
            }
            let (b, mean) = ordered[i];
            let scale = v.sqrt();
            let normal = b.conditional_normal(mean, scale);
            if best.is_none_or(|(_, _, best)| normal.mass < best.mass) {
                best = Some((i, scale, normal));
            }
        }
        let (pivot, scale, smallest) = best.unwrap();
        // A truncated median gives a finite representative in extreme tails.
        let median = if smallest.mass > 0.0 {
            smallest.standard_normal_quantile(0.5)
        } else {
            0.0
        };
        if pivot != k {
            ordered.swap(k, pivot);
            for i in 0..n {
                chol.swap(k * n + i, pivot * n + i);
            }
            for i in 0..n {
                chol.swap(i * n + k, i * n + pivot);
            }
        }
        let v = chol[k * n + k];
        chol[k * n + k] = scale.into();
        // Descend so each update reads only unscaled pivot-column entries.
        for i in (k + 1..n).rev() {
            let x = chol[i * n + k];
            let update = schur(v, x);
            for j in k + 1..=i {
                let y = chol[j * n + k];
                let c = update(chol[i * n + j], y);
                chol[i * n + j] = c;
                chol[j * n + i] = c;
            }
            let l = x.into() / scale;
            chol[i * n + k] = l.into();
            ordered[i].1 += l * median;
        }
    }
    Some(ordered.into_iter().map(|(b, _)| b).collect())
}

/// Flush tiny words and charge them to the certificate's error bound.
fn screen_entry(x: f64) -> f64 {
    if x.abs() < SCHUR_FLOOR { 0.0 } else { x }
}

/// Screen both words of a double-double.
fn screen_words(hi: f64, lo: f64) -> Dd {
    Dd {
        hi: screen_entry(hi),
        lo: screen_entry(lo),
    }
}

/// Factor a diagonal minorant using bound I and Corollary 2.4 of Rump (2006).
fn shifted_cholesky(a: &mut [f64], n: usize) -> bool {
    for x in &mut *a {
        *x = screen_entry(*x);
    }
    let d = a.iter().step_by(n + 1).copied().fold(0.0, f64::max);
    let m = n as f64;
    // For n <= 209, (n+2)u covers gamma_(n+1)/(1-gamma_(n+1)) and rounding,
    // underflow and discarded words on the unit diagonal scale.
    let shift = m * (m + 2.0) * U * d;
    for diag in a.iter_mut().step_by(n + 1) {
        *diag -= shift;
    }
    for k in 0..n {
        let v = a[k * n + k];
        if !(v > 0.0 && v.is_finite()) {
            return false;
        }
        let s = v.sqrt();
        for i in k + 1..n {
            a[i * n + k] /= s;
            let x = a[i * n + k];
            if x != 0.0 && x.abs() < f64::MIN_POSITIVE.sqrt() {
                return false;
            }
            for j in k + 1..=i {
                a[i * n + j] -= x * a[j * n + k];
            }
        }
    }
    true
}

/// Compensated c - x*y and an absolute bound on the discarded low terms.
fn sub_product(c: Dd, x: Dd, y: Dd) -> (Dd, f64) {
    let (p, e) = two_prod(x.hi, y.hi);
    let (s, t) = two_sum(c.hi, -p);
    let a = x.hi * y.lo;
    let b = x.lo * y.hi;
    let (hi, lo) = two_sum(s, ((t - e) + c.lo - a) - b);
    // The omitted low-low product costs at most u*|b|. Use 8u for it and gamma_5.
    let mag = t.abs() + e.abs() + c.lo.abs() + a.abs() + b.abs();
    let err = 8.0 * U * mag + 2.0 * SCHUR_FLOOR;
    (screen_words(hi, lo), err)
}

/// Enclose each Schur complement from below by charging its error row sums to its diagonal.
fn verified_schur(cov: &[f64], n: usize) -> bool {
    let mut a: Vec<_> = cov.iter().map(|&x| Dd::from(screen_entry(x))).collect();
    // Include both dropped off-diagonals and rounding when scaling into the subnormal range.
    for d in a.iter_mut().step_by(n + 1) {
        d.lo = -(n as f64) * SCHUR_FLOOR;
    }
    let mut row = vec![0.0; n];
    // A row sum has at most n terms. Include the products, division and endpoint rounding.
    let outward = 1.0 + (n as f64 + 8.0) * f64::EPSILON;
    for k in (0..n).rev() {
        let v = a[k * n + k];
        if !(v.hi > 0.0 && v.hi.is_finite()) {
            return false;
        }
        row[..k].fill(0.0);
        for i in 0..k {
            let x = a[k * n + i];
            if x == 0.0 {
                continue;
            }
            let q = x / v;
            let q = screen_words(q.hi, q.lo);
            let (r, e) = sub_product(x, q, v);
            let dq = outward * ((r.hi.abs() + r.lo.abs() + e) / v.hi);
            for j in 0..=i {
                let x = a[k * n + j];
                if x == 0.0 {
                    continue;
                }
                let (b, e) = sub_product(a[i * n + j], q, x);
                a[i * n + j] = b;
                let e = e + dq * (x.hi.abs() + x.lo.abs());
                row[i] += e;
                if i != j {
                    row[j] += e;
                }
            }
        }
        for i in 0..k {
            let d = &mut a[i * n + i];
            // Subtract the row bound in the low word, then renormalize exactly.
            let shift = outward * (row[i] + f64::EPSILON * d.lo.abs());
            (d.hi, d.lo) = two_sum(d.hi, d.lo - shift);
        }
    }
    true
}

/// Keep the width before subtracting conditional means or scaling the endpoints.
#[derive(Clone, Copy)]
pub(super) struct StandardizedBounds {
    pub(super) ends: [f64; 2],
    width: f64,
}

impl StandardizedBounds {
    /// Multiply the finite endpoints and width by a sampled chi scale.
    fn scaled(self, s: f64) -> Self {
        let scale = |x: f64| if x.is_infinite() { x } else { x * s };
        Self {
            ends: self.ends.map(scale),
            width: scale(self.width),
        }
    }

    /// Left tail, interval mass, and right tail of the conditional normal.
    fn conditional_normal(&self, mean: f64, scale: f64) -> TruncatedNormal {
        let [a, b] = self.ends.map(|x| (x - mean) / scale);
        let reflect = a > -b;
        let [a, b] = reflect_interval([a, b], reflect);
        let left = ndtr(a);
        let (high, right) = if b <= 0.0 {
            let high = ndtr(b);
            (high, 1.0 - high)
        } else {
            let right = ndtr(-b);
            (1.0 - right, right)
        };
        let difference = high - left;
        let mass = if self.width == 0.0 {
            0.0
        } else if difference < SUBTRACTION_CANCELLATION_THRESHOLD * high {
            let width = self.width / scale;
            let mid = f64::midpoint(a, b);
            let slope = width * mid;
            if slope.is_finite() && width.max(slope.abs()) <= MAX_MIDPOINT_WIDTH_OR_SLOPE {
                // Integrate the quadratic density expansion about the midpoint.
                let correction = (slope * slope - width * width) / 24.0;
                ((0.5 * SQRT_FRAC_2_PI) * (-0.5 * mid * mid).exp()) * width * (1.0 + correction)
            } else {
                0.5 * erfdiff(a * FRAC_1_SQRT_2, b * FRAC_1_SQRT_2)
            }
        } else {
            difference
        };
        let (left, right) = if reflect {
            (right, left)
        } else {
            (left, right)
        };
        TruncatedNormal { left, mass, right }
    }
}

/// Probability below, within, and above a truncated standard normal interval.
#[derive(Clone, Copy)]
struct TruncatedNormal {
    left: f64,
    mass: f64,
    right: f64,
}

impl TruncatedNormal {
    /// Standard normal quantile at the given fraction of the interval mass.
    fn standard_normal_quantile(self, fraction: f64) -> f64 {
        let probability = self.left + fraction * self.mass;
        if probability <= 0.5 {
            ndtri(probability.max(DENORM_MIN))
        } else {
            -ndtri((self.right + (1.0 - fraction) * self.mass).max(DENORM_MIN))
        }
    }
}

/// Successive square roots of primes for a Richtmyer sequence.
fn richtmyer_steps(n: usize) -> Vec<f64> {
    let mut primes = Vec::with_capacity(n);
    let mut p = 2;
    while primes.len() < n {
        if primes
            .iter()
            .take_while(|&&q| q <= p / q)
            .all(|q| p % q != 0)
        {
            primes.push(p);
        }
        p += 1;
    }
    primes
        .into_iter()
        .map(|p| f64::from(p).sqrt().fract())
        .collect()
}

/// Smooth the leading lattice coordinate and include its Jacobian in the weight.
pub(super) fn cubic_coordinate(u: f64, weight: &mut f64) -> f64 {
    *weight *= 6.0 * u * (1.0 - u);
    u * u * (3.0 - 2.0 * u)
}

/// Gaussian grid radius at the requested tail tolerance.
pub(super) fn gaussian_cutoff(tail: f64) -> f64 {
    (-2.0 * tail.ln()).sqrt()
}

/// Recover the common loading and independent residual scale of each coordinate, if they exist.
fn one_factor_loadings(cov: &[f64], n: usize) -> Option<Vec<(f64, f64)>> {
    let pivot = cov
        .chunks_exact(n)
        .enumerate()
        .position(|(i, row)| row[i + 1..].iter().any(|&c| c != 0.0))
        .unwrap_or(0);
    let row = &cov[pivot * n..(pivot + 1) * n];
    let mut linked = (pivot + 1..n).filter(|&j| row[j] != 0.0);
    // c_ij = l_i*l_j off the diagonal. Two links determine the pivot loading squared.
    let first = match (linked.next(), linked.next()) {
        (Some(i), Some(j)) => (row[i] * row[j] / cov[i * n + j]).sqrt(),
        (Some(i), None) => (row[i].abs() * (row[pivot] / cov[i * n + i]).sqrt()).sqrt(),
        _ => 0.0,
    };
    let mut factors: Vec<(f64, f64)> = Vec::with_capacity(n);
    for i in 0..n {
        let l = if i == pivot || first == 0.0 {
            first
        } else {
            row[i] / first
        };
        let s = (-l).mul_add(l, cov[i * n + i]).sqrt();
        if !(s > 0.0) {
            return None;
        }
        for (j, &(m, t)) in factors.iter().enumerate() {
            // Allow rounding in the three-entry reconstruction and its square root and products.
            let product = l * m;
            if (product - cov[i * n + j]).abs() > 8.0 * f64::EPSILON * (s * t).max(product.abs()) {
                return None;
            }
        }
        factors.push((l, s));
    }
    Some(factors)
}

/// Loadings, independent residual scales, and quadrature nodes for a common Gaussian factor.
pub(super) struct FactorGrid {
    loadings: Vec<(f64, f64)>,
    nodes: Vec<(f64, f64)>,
    bandwidth: f64,
}

impl FactorGrid {
    pub(super) fn new(cov: &[f64], n: usize, max_nodes: usize) -> Option<Self> {
        let loadings = one_factor_loadings(cov, n)?;
        let bandwidth: f64 = loadings.iter().map(|(l, s)| (l / s).powi(2)).sum();
        let nodes = if bandwidth == 0.0 {
            vec![(0.0, 1.0)]
        } else {
            // On Im(z)=v the L1 norm of the integrand is <= exp((1 + bandwidth)*v^2/2).
            // Poisson summation bounds grid aliasing by 3*tail; the two normal tails cost <= tail.
            let cut = gaussian_cutoff(FACTOR_TAIL);
            let step = TAU / (cut * (1.0 + bandwidth).sqrt());
            let half = (cut / step).ceil();
            if 2.0 * half + 1.0 > max_nodes as f64 {
                return None;
            }
            let half = half as i32;
            (-half..=half)
                .map(|k| {
                    let z = f64::from(k) * step;
                    (z, step / SQRT_TAU * (-0.5 * z * z).exp())
                })
                .collect()
        };
        Some(Self {
            loadings,
            nodes,
            bandwidth,
        })
    }

    pub(super) fn node_count(&self) -> usize {
        self.nodes.len()
    }

    pub(super) fn integration_error(&self) -> f64 {
        if self.bandwidth == 0.0 {
            0.0
        } else {
            4.0 * FACTOR_TAIL
        }
    }

    pub(super) fn box_mass(&self, bounds: &[StandardizedBounds], scale: f64) -> f64 {
        self.nodes
            .iter()
            .map(|&(z, w)| {
                bounds
                    .iter()
                    .zip(&self.loadings)
                    .fold(w, |p, (b, &(l, s))| {
                        p * b.scaled(scale).conditional_normal(l * z, s).mass
                    })
            })
            .sum()
    }
}

/// Integrate a one-factor box if the grid meets the relative error target.
fn factor_box_probability(cov: &[f64], bounds: &[StandardizedBounds]) -> Option<f64> {
    let n = bounds.len();
    let max_nodes = BOX_POINT_BUDGET.min(CONDITIONAL_EVALUATION_BUDGET / n) / 2;
    let grid = FactorGrid::new(cov, n, max_nodes)?;
    let p = grid.box_mass(bounds, 1.0);
    // Pinsker bounds the covariance error by the Frobenius norm after residual scaling.
    let covariance_error = 16.0 * f64::EPSILON * (n as f64 + grid.bandwidth);
    let error = grid.integration_error() + covariance_error;
    (error <= BOX_RELATIVE_TOLERANCE * (p - error)).then(|| p.clamp(0.0, 1.0))
}

/// Euclidean norm without squaring the entries.
pub(super) fn hypot_norm(values: impl Iterator<Item = f64>) -> f64 {
    values.fold(0.0, f64::hypot)
}

/// Map a lattice coordinate to a chi scale, multiplying its weight into the second argument.
type RadialSampler<'a> = &'a dyn Fn(f64, &mut f64) -> f64;

/// Chi coordinate and lattice settings for the Student t integral.
pub(super) struct RadialLattice<'a> {
    pub(super) sample: RadialSampler<'a>,
    pub(super) narrow: Vec<f64>,
    pub(super) refinement: f64,
    pub(super) shift_count: usize,
    pub(super) relative_tolerance: f64,
    pub(super) plain_limit: usize,
}

/// Integrate conditional normal quantiles with an optional chi coordinate.
pub(super) fn integrate_box(
    chol: &[f64],
    bounds: &[StandardizedBounds],
    radial: Option<&RadialLattice<'_>>,
    budget: usize,
) -> f64 {
    let n = bounds.len();
    let initial = radial
        .is_none()
        .then(|| bounds[0].conditional_normal(0.0, chol[0]));
    if initial.is_some_and(|normal| normal.mass == 0.0) {
        return 0.0;
    }

    let normal_narrow;
    let narrow = if let Some(radial) = radial {
        &radial.narrow
    } else {
        normal_narrow = normal_narrow_weights(chol, n);
        &normal_narrow
    };
    // Restrict EP to bounded 5..=20D boxes in the surveyed pivot-mass range.
    let proposal = initial
        .filter(|normal| {
            (5..=20).contains(&n)
                && EP_PIVOT_MASS.contains(&normal.mass)
                && bounds.iter().all(|b| b.width.is_finite())
                && !narrow.contains(&1.0)
                && ep_box_shape(chol, bounds)
        })
        .and_then(|_| ep_proposal(chol, bounds))
        .unwrap_or_default();
    let integrand = |initial, proposal, cubic_first| BoxIntegrand {
        chol,
        bounds,
        radial,
        initial,
        proposal,
        cubic_first,
        narrow,
        quantiles: vec![0.0; n - 1],
    };
    let mut provisional = None;
    if let Some(first) = proposal.first() {
        if let Some(probability) = reduced_ep_box(chol, bounds) {
            return probability;
        }
        let initial = bounds[0].conditional_normal(chol[0] * first.bias, chol[0] * first.scale);
        let cubic_first = bounds[0].width > EP_CUBIC_WIDTH * chol[0]
            || (1..n).any(|i| chol[i * n].abs() > EP_STEEP_LOADING_RATIO * chol[i * n + i]);
        let estimate =
            shifted_lattice::<true>(integrand(Some(initial), &proposal, cubic_first), budget);
        if estimate.converged {
            return estimate.probability;
        }
        provisional = Some(estimate);
    }
    let ordinary = shifted_lattice::<false>(integrand(initial, &[], radial.is_none()), budget);
    // At the budget exit, keep the EP estimate only if the ordinary lattice also failed.
    provisional
        .filter(|ep| !ordinary.converged && ep.error < ordinary.error)
        .unwrap_or(ordinary)
        .probability
}

// Drop wide marginals when their total tail mass is below one unit roundoff of the result.
fn reduced_ep_box(chol: &[f64], bounds: &[StandardizedBounds]) -> Option<f64> {
    let n = bounds.len();
    let mut axes = [0; 3];
    let mut active = [bounds[0]; 3];
    let mut m = 0;
    let mut tail = 0.0;
    for (i, (row, &bound)) in chol.chunks_exact(n).zip(bounds).enumerate() {
        let scale = dot(&row[..=i], &row[..=i]).sqrt();
        let [a, b] = bound.ends;
        if a.max(-b) <= -8.0 * scale {
            tail += ndtr(a / scale) + ndtr(-b / scale);
        } else {
            *axes.get_mut(m)? = i;
            active[m] = bound;
            m += 1;
        }
    }
    if m < 2 {
        return None;
    }
    let mut cov = [0.0; 9];
    for (i, &a) in axes[..m].iter().enumerate() {
        let row = &chol[a * n..=a * n + a];
        for (j, &b) in axes[..=i].iter().enumerate() {
            let c = dot(row, &chol[b * n..=b * n + b]);
            cov[i * m + j] = c;
            cov[j * m + i] = c;
        }
    }
    let probability = low_dimensional_box_probability(&cov[..m * m], &active[..m], f64::INFINITY)?;
    (tail <= U * probability).then_some(probability)
}

// EP works well on narrow boxes and boxes with few restrictive intervals.
fn ep_box_shape(chol: &[f64], bounds: &[StandardizedBounds]) -> bool {
    let n = bounds.len();
    let mut restrictive = 0;
    let mut wide = false;
    for (i, (row, bound)) in chol.chunks_exact(n).zip(bounds).enumerate() {
        // Only the first coordinate has a cubic map for steep EP conditionals.
        if i > 1
            && row[1..i]
                .iter()
                .any(|l| l.abs() > EP_NONPIVOT_LOADING_RATIO * row[i])
        {
            return false;
        }
        let scale = dot(&row[..=i], &row[..=i]).sqrt();
        wide |= bound.width > EP_WIDE_INTERVAL * scale;
        restrictive += usize::from(bound.ends[0].max(-bound.ends[1]) > -EP_INACTIVE_TAIL * scale);
        if wide && restrictive > 2 {
            return false;
        }
    }
    true
}

/// Full clustering weight for each coordinate whose residual is tiny next to its largest loading.
fn normal_narrow_weights(chol: &[f64], n: usize) -> Vec<f64> {
    // A small residual makes the conditional mass change sharply along its largest loading.
    let mut narrow = vec![0.0_f64; n - 1];
    for (i, row) in chol.chunks_exact(n).enumerate().skip(1) {
        let j = (0..i)
            .max_by(|&j, &k| row[j].abs().total_cmp(&row[k].abs()))
            .unwrap();
        if row[i] * NARROW_CONDITIONAL_SCALE_RATIO < row[j].abs() {
            narrow[j] = 1.0;
        }
    }
    narrow
}

// The proposal for z_i is N(bias + coeff . z_<i, scale^2), truncated to the box.
struct Proposal {
    bias: f64,
    scale: f64,
    log_scale: f64,
    coeff: Vec<f64>,
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(x, y)| x * y).sum()
}

fn ep_proposal(chol: &[f64], bounds: &[StandardizedBounds]) -> Option<Vec<Proposal>> {
    let n = bounds.len();
    // EP replaces each interval by exp(eta*x - tau*x^2/2), matching its first two moments.
    let mut cov = vec![0.0; n * n];
    for (i, row) in chol.chunks_exact(n).enumerate() {
        for (j, other) in chol.chunks_exact(n).take(i + 1).enumerate() {
            cov[i * n + j] = dot(row, &other[..=j]);
            cov[j * n + i] = cov[i * n + j];
        }
    }
    let mut mean = vec![0.0; n];
    let mut sites = vec![(0.0, 0.0); n];
    let mut col = vec![0.0; n];
    // Bound the fit work before falling back to the ordinary lattice.
    for _ in 0..EP_MAX_SWEEPS {
        let mut delta = 0.0_f64;
        for (i, (tau, eta)) in sites.iter_mut().enumerate() {
            let v = cov[i * n + i];
            let cavity = (v.recip() - *tau).recip();
            let center = cavity * (mean[i] / v - *eta);
            let sd = cavity.sqrt();
            let [a, b] = bounds[i].ends.map(|x| (x - center) / sd);
            let mass = bounds[i].conditional_normal(center, sd).mass;
            let [pa, pb] = [a, b].map(|x| (-0.5 * x * x).exp() / (SQRT_TAU * mass));
            let h = pa - pb;
            let var = cavity * (1.0 + a * pa - b * pb - h * h);
            // Reject cancellation in the truncated variance or loss of positive cavity precision.
            if !(var > SQRT_EPSILON * cavity && var <= cavity && center.is_finite()) {
                return None;
            }
            let tilted = center + sd * h;
            *tau = var.recip() - cavity.recip();
            *eta = tilted / var - center / cavity;
            let dv = var / v - 1.0;
            let dm = tilted - mean[i];
            delta = delta.max(dv.abs()).max(dm.abs() / sd);
            col.copy_from_slice(&cov[i * n..(i + 1) * n]);
            for (j, row) in cov.chunks_exact_mut(n).enumerate() {
                let gain = col[j] / v;
                mean[j] += gain * dm;
                let update = gain * dv;
                for (x, c) in row.iter_mut().zip(&col) {
                    *x += update * c;
                }
            }
        }
        // Half of the significand suffices for the importance proposal.
        if delta <= SQRT_EPSILON {
            return proposal_conditionals(chol, &sites);
        }
    }
    None
}

fn proposal_conditionals(chol: &[f64], sites: &[(f64, f64)]) -> Option<Vec<Proposal>> {
    let n = sites.len();
    // Eliminate future sites in reverse order. Add site i after recording its proposal,
    // since the conditional sweep enforces the current interval exactly.
    let mut precision = vec![0.0; n * n];
    let mut linear = vec![0.0; n];
    let mut proposal = Vec::with_capacity(n);
    for (i, &(tau, eta)) in sites.iter().enumerate().rev() {
        let var = (1.0_f64 + precision[i * n + i]).recip();
        if !(var > 0.0 && var.is_finite()) {
            return None;
        }
        let coeff = precision[i * n..i * n + i]
            .iter()
            .map(|x| -var * x)
            .collect();
        let scale = var.sqrt();
        proposal.push(Proposal {
            scale,
            log_scale: scale.ln(),
            bias: linear[i] * var,
            coeff,
        });
        let row = &chol[i * n..=i * n + i];
        for (j, &x) in row.iter().enumerate() {
            linear[j] += eta * x;
            for (k, &y) in row.iter().enumerate() {
                precision[j * n + k] += tau * x * y;
            }
        }
        for j in 0..i {
            let factor = precision[j * n + i] / (1.0 + precision[i * n + i]);
            linear[j] -= factor * linear[i];
            for k in 0..i {
                precision[j * n + k] -= factor * precision[i * n + k];
            }
        }
    }
    proposal.reverse();
    Some(proposal)
}

/// Conditional normal sweep for one lattice point.
struct BoxIntegrand<'a> {
    chol: &'a [f64],
    bounds: &'a [StandardizedBounds],
    radial: Option<&'a RadialLattice<'a>>,
    initial: Option<TruncatedNormal>,
    proposal: &'a [Proposal],
    cubic_first: bool,
    narrow: &'a [f64],
    quantiles: Vec<f64>,
}

impl BoxIntegrand<'_> {
    fn evaluate<const EP: bool>(&mut self, coordinate: impl Fn(usize) -> f64) -> f64 {
        let proposal = self.proposal;
        let mut weight = 1.0;
        let radial = self.radial.is_some();
        let (s, mut normal) = if let Some(radial) = self.radial {
            let s = (radial.sample)(coordinate(0), &mut weight);
            (
                s,
                self.bounds[0]
                    .scaled(s)
                    .conditional_normal(0.0, self.chol[0]),
            )
        } else {
            (1.0, self.initial.unwrap())
        };
        let mut shift = if EP { proposal[0].bias } else { 0.0 };
        let mut log_weight = 0.0;
        weight *= normal.mass;
        for (j, bound) in self.bounds[1..].iter().enumerate() {
            if weight == 0.0 {
                break;
            }
            let u = coordinate(j + usize::from(radial));
            let w = self.narrow[j];
            let v = if w > 0.0 {
                // Move the fold of the uniform tent to zero as clustering reaches full
                // strength.
                let linear = 1.0 - w;
                let fold = 0.5 * linear;
                let u = if u < fold {
                    1.0 - u / fold
                } else {
                    (u - fold) / (1.0 - fold)
                };
                // Cluster points at the endpoints of a nearly deterministic restriction.
                let x = 2.0 * u.min(1.0 - u);
                let q = 0.5 * x.powi(4);
                let v = if u <= 0.5 { q } else { 1.0 - q };
                let jac = 4.0 * x.powi(3);
                weight *= jac + linear * (1.0 - jac);
                v + linear * (u - v)
            } else if j == 0 && self.cubic_first {
                cubic_coordinate(u, &mut weight)
            } else {
                (2.0 * u - 1.0).abs()
            };
            let y = normal.standard_normal_quantile(v);
            self.quantiles[j] = if EP {
                let z = shift + proposal[j].scale * y;
                // Include the interval mass, any Jacobian, and the Gaussian density ratio.
                log_weight += weight.ln() + proposal[j].log_scale + 0.5 * (y - z) * (y + z);
                weight = 1.0;
                z
            } else {
                y
            };
            let i = j + 1;
            let n = self.bounds.len();
            let row = &self.chol[i * n..=i * n + i];
            let mut mean = dot(&row[..i], &self.quantiles);
            let mut scale = row[i];
            if EP {
                shift = proposal[i].bias + dot(&proposal[i].coeff, &self.quantiles);
                mean += scale * shift;
                scale *= proposal[i].scale;
            }
            let bound = if radial { bound.scaled(s) } else { *bound };
            normal = bound.conditional_normal(mean, scale);
            weight *= normal.mass;
        }
        if EP {
            (log_weight + weight.ln()).exp()
        } else {
            weight
        }
    }
}

struct LatticeEstimate {
    probability: f64,
    error: f64,
    converged: bool,
}

/// Refine randomly shifted lattices until convergence or the budget is reached.
fn shifted_lattice<const EP: bool>(
    mut integrand: BoxIntegrand<'_>,
    budget: usize,
) -> LatticeEstimate {
    let radial = integrand.radial.is_some();
    let d = integrand.bounds.len() - 1 + usize::from(radial);
    let steps = (d > LATTICE_MULTIPLIERS.len()).then(|| richtmyer_steps(d));
    // A fixed seed and SplitMix64 shifts make the batch estimates reproducible.
    let mut seed = 0_u64;
    let shift_count = if EP { EP_SHIFT_COUNT } else { SHIFT_COUNT };
    let (count, relative_tolerance) = integrand
        .radial
        .map_or((shift_count, BOX_RELATIVE_TOLERANCE), |radial| {
            (radial.shift_count, radial.relative_tolerance)
        });
    let mut shifts: Vec<_> = (0..count * d)
        .map(|_| next_uniform_shift(&mut seed))
        .collect();
    let mut sums = [0.0; SHIFT_COUNT];
    let sums = &mut sums[..count];
    let radial_refinement = integrand.radial.map_or(0.0, |radial| radial.refinement);
    let sharp = integrand
        .narrow
        .iter()
        .copied()
        .fold(radial_refinement, f64::max);
    let full_limit = 1 << (budget / count).ilog2();
    let limit = if EP {
        full_limit.min(EP_MAX_POINTS_PER_SHIFT)
    } else {
        full_limit
    };
    let ordinary_limit = full_limit * EP_SHIFT_COUNT / SHIFT_COUNT;
    let preferred_limit = ordinary_limit.min(EP_TRIAL_POINTS_PER_SHIFT);
    let mut verified = false;
    // The shifted estimates can all miss a narrow peak. Use the full level in that case.
    let mut end = if !radial && sharp > 0.0 {
        limit
    } else {
        // Give EP a preceding estimate at the ordinary starting level.
        let initial_points = if EP {
            INITIAL_POINTS_PER_SHIFT / 2
        } else {
            INITIAL_POINTS_PER_SHIFT
        };
        initial_points.min(limit)
    };
    // Blend the converged lattice with the full level as a layer becomes unresolved.
    let mut plain = None;
    // Shift estimates can agree by chance. Check the preceding level for EP and radial.
    let mut previous = f64::NAN;
    let mut previous_error = 0.0;
    let mut start = 0;
    loop {
        for (sum, offset) in sums.iter_mut().zip(shifts.chunks_exact(d)) {
            for k in start..end {
                let index = (k as u32).reverse_bits();
                let coordinate = |j: usize| {
                    let t = if let Some(steps) = &steps {
                        k as f64 * steps[j]
                    } else {
                        f64::from(index.wrapping_mul(LATTICE_MULTIPLIERS[j])) * LATTICE_INDEX_SCALE
                    };
                    (t + offset[j]).fract()
                };
                *sum += integrand.evaluate::<EP>(coordinate);
            }
        }
        let means = sums.iter().map(|sum| sum / end as f64);
        let probability = means.clone().sum::<f64>() / count as f64;
        let spread = hypot_norm(means.map(|m| m - probability));
        let error = STANDARD_ERROR_MULTIPLIER * spread / ((count * (count - 1)) as f64).sqrt();
        let tolerance = (relative_tolerance * probability)
            .clamp(BOX_ABSOLUTE_TOLERANCE[0], BOX_ABSOLUTE_TOLERANCE[1]);
        let drift = (probability - previous).abs();
        // The cubic Jacobian adds spread at coarse levels even for smooth conditional weights.
        let agrees = if EP && integrand.cubic_first {
            drift <= tolerance
                && previous_error <= (2.0 * tolerance).max(relative_tolerance * probability)
        } else {
            !(EP || radial) || drift + previous_error <= tolerance
        };
        let converged =
            error <= tolerance && agrees && (!radial || tolerance > BOX_ABSOLUTE_TOLERANCE[0]);
        let usable = converged
            || integrand
                .radial
                .is_some_and(|radial| end >= radial.plain_limit);
        let estimate = |probability: f64, error| LatticeEstimate {
            probability: probability.clamp(0.0, 1.0),
            error,
            converged,
        };
        if EP {
            if converged {
                return estimate(probability, error);
            }
            if start == 0 && !verified && error > EP_MAX_PILOT_RELATIVE_SPREAD * probability {
                return estimate(probability, f64::INFINITY);
            }
            if end == ordinary_limit
                && end == preferred_limit
                && !verified
                && error <= tolerance
                && previous_error > 2.0 * tolerance
            {
                // Check the precise estimate using an independent set of shifts.
                verified = true;
                previous = probability;
                previous_error = error;
                sums.fill(0.0);
                shifts.fill_with(|| next_uniform_shift(&mut seed));
                start = 0;
                continue;
            }
            if verified
                || end == limit
                || end >= preferred_limit && error > 4.0 * tolerance
                || end >= EP_MAX_POINTS_PER_SHIFT / 2 && (error > tolerance || drift > tolerance)
            {
                return estimate(probability, error.max(drift + previous_error));
            }
        }
        if !radial && end == limit || usable && sharp == 0.0 {
            return estimate(probability, error);
        }
        if usable {
            plain.get_or_insert(probability);
        }
        if end == limit {
            let base = plain.unwrap_or(probability);
            return estimate(probability + (1.0 - sharp) * (base - probability), error);
        }
        previous = probability;
        previous_error = if EP { error } else { 0.0 };
        (start, end) = (end, end * 2);
    }
}

/// Generate a reproducible uniform offset with SplitMix64.
fn next_uniform_shift(seed: &mut u64) -> f64 {
    *seed = seed.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let x = (*seed ^ (*seed >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    let x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    let bits = (x ^ (x >> 31)) >> (u64::BITS - f64::MANTISSA_DIGITS);
    bits as f64 / (1_u64 << f64::MANTISSA_DIGITS) as f64
}
