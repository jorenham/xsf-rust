use core::f64::consts::{FRAC_1_SQRT_2, TAU};

use crate::utils::{DENORM_MIN, SQRT_FRAC_2_PI, neg_if_odd};
use crate::xsf::cephes::dd_real::{DoubleDouble, two_prod, two_sum};
use crate::xsf::{bivariate_normal_cdf, erfdiff, ndtr, ndtri, trivariate_normal_cdf};

/// Unit roundoff in binary64, and an absolute cutoff one word below double-double precision.
const U: f64 = 0.5 * f64::EPSILON;
const SCHUR_FLOOR: f64 = U * U * U;
/// Number of independently shifted copies of the integration sequence.
const SHIFT_COUNT: usize = 8;
/// Initial number of points per shift before estimating the integration error.
const INITIAL_POINTS_PER_SHIFT: usize = 1 << 7;
/// Absolute tolerance for the specialized trivariate CDF.
const TRIVARIATE_ABSOLUTE_TOLERANCE: f64 = 1e-14;
/// Gap from unit correlation below which rounding can distort the specialized CDFs.
const NEAR_UNIT_CORRELATION_THRESHOLD: f64 = 1e-14;
/// Switch to the error function difference if subtraction loses more than four bits.
const SUBTRACTION_CANCELLATION_THRESHOLD: f64 = 1.0 / 16.0;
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
/// Limit on the width times the tail slope for the narrow-interval expansion.
const MIDPOINT_EXPANSION_THRESHOLD: f64 = 1e-3;
/// Smallest absolute error target for the normal box integral.
const MINIMUM_BOX_TOLERANCE: f64 = 1e-18;
/// Largest absolute error target for the normal box integral.
const MAXIMUM_BOX_TOLERANCE: f64 = 1e-6;
/// Relative error target for the normal box integral.
const BOX_RELATIVE_TOLERANCE: f64 = 1e-4;
/// Total point budget across all shifts.
const BOX_POINT_BUDGET: usize = 1 << 15;
/// Loading-to-residual scale ratio above which to cluster points and use the full budget.
const NARROW_CONDITIONAL_SCALE_RATIO: f64 = 256.0;
/// Budget for conditional normal evaluations, allowing a full 2^14-point level in
/// 13 integration dimensions within the benchmark timing window.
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
/// - [`bivariate_normal_cdf`]: CDF of the standard bivariate normal distribution
/// - [`trivariate_normal_cdf`]: CDF of the standard trivariate normal distribution
#[must_use]
pub fn multivariate_normal_cdf(lower: &[f64], upper: &[f64], cov: &[f64]) -> f64 {
    let n = lower.len();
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
    let mut scales = Vec::with_capacity(n);
    let mut variances = Vec::with_capacity(n);
    for i in 0..n {
        let v = cov[i * n + i];
        if !v.is_finite() || v <= 0.0 {
            return f64::NAN;
        }
        let s = f64::from_bits(v.sqrt().to_bits() & (0x7ff_u64 << 52));
        variances.push((v / s) / s);
        scales.push(if lower[i] > -upper[i] { -s } else { s });
    }
    for i in 0..n {
        for j in 0..i {
            let c = cov[i * n + j];
            if c != cov[j * n + i] {
                return f64::NAN;
            }
            if c.abs() >= cov[i * n + i].min(cov[j * n + j]) {
                let c = scaled_covariance(c, scales[i], scales[j]);
                let d = schur_numerator(variances[i], variances[j], c, c);
                if d <= 0.0 || !d.is_finite() {
                    return f64::NAN;
                }
            }
        }
    }

    // An unbounded coordinate integrates out. A coordinate uncorrelated with every
    // other retained coordinate contributes a separate univariate probability.
    let mut p = 1.0;
    let mut joint = Vec::new();
    let mut bounds = Vec::new();
    for &i in &indices {
        let (lo, hi) = (lower[i], upper[i]);
        let s = scales[i];
        let ends = if s < 0.0 {
            [hi / s, lo / s]
        } else {
            [lo / s, hi / s]
        };
        let width = if lo == hi { 0.0 } else { (hi - lo) / s.abs() };
        let b = StandardizedBounds { ends, width };
        if indices.iter().any(|&j| j != i && cov[i * n + j] != 0.0) {
            joint.push(i);
            bounds.push(b);
        } else {
            p *= b.conditional_normal(0.0, variances[i].sqrt()).mass;
        }
    }
    let m = joint.len();
    if m == 0 {
        return p;
    }

    let cov = {
        let mut a = vec![0.0; m * m];
        for (i, &k) in joint.iter().enumerate() {
            a[i * m + i] = variances[k];
            for (j, &l) in joint[..i].iter().enumerate() {
                let c = scaled_covariance(cov[k * n + l], scales[k], scales[l]);
                a[i * m + j] = c;
                a[j * m + i] = c;
            }
        }
        a
    };
    let shortcut = if p == 0.0 || bounds.iter().any(|b| b.width == 0.0) {
        Some(0.0)
    } else {
        wide_box_probability(&cov, &bounds).or_else(|| {
            if m <= 3 {
                low_dimensional_box_probability(&cov, &bounds)
            } else {
                None
            }
        })
    };
    let mut chol = cov.clone();
    let fast = m == 2 || shifted_cholesky(&mut chol, m);
    if !fast && !verified_schur(&cov, m) {
        return f64::NAN;
    }
    if let Some(value) = shortcut {
        return p * value;
    }
    // Integrate with the unshifted covariance and the original minimum-mass pivot rule.
    chol.copy_from_slice(&cov);
    if !fast
        || !pivoted_cholesky(&mut chol, &mut bounds, |v, x| {
            move |c, y| schur_numerator(v, c, x, y) / v
        })
    {
        let mut dd: Vec<_> = cov.into_iter().map(DoubleDouble::from).collect();
        if !pivoted_cholesky(&mut dd, &mut bounds, |v, x| {
            let q = x / v;
            move |c, y| c - q * y
        }) {
            return f64::NAN;
        }
        chol.iter_mut().zip(dd).for_each(|(c, d)| *c = d.into());
    }
    p * integrate_normal_box(&chol, &bounds)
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
fn wide_box_probability(cov: &[f64], bounds: &[StandardizedBounds]) -> Option<f64> {
    let n = bounds.len();
    // At most 2n omitted tails, each below exp(-z^2/2), cost at most u/4 in total.
    let z = (-2.0 * (U / (8.0 * n as f64)).ln()).sqrt();
    let mut active = bounds
        .iter()
        .zip(cov.iter().step_by(n + 1))
        .filter_map(|(b, v)| {
            let s = v.sqrt();
            (b.ends[0] > -z * s || b.ends[1] < z * s).then_some((b, s))
        });
    match (active.next(), active.next()) {
        (None, _) => Some(1.0),
        (Some((b, s)), None) => Some(b.conditional_normal(0.0, s).mass).filter(|p| *p >= 0.5),
        _ => None,
    }
}

/// Reuse the specialized CDFs when the corner sum is well conditioned.
fn low_dimensional_box_probability(cov: &[f64], bounds: &[StandardizedBounds]) -> Option<f64> {
    let n = bounds.len();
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
    let near_unit = |r: f64| 1.0 - r.abs() < NEAR_UNIT_CORRELATION_THRESHOLD;
    let (r13, r23) = if n == 3 {
        let (r13, r23) = (r(0, 2), r(1, 2));
        if [r12, r13, r23].into_iter().any(near_unit) {
            return None;
        }
        (r13, r23)
    } else {
        if one_sided && a[1] == 0.0 && b[1] == 0.0 {
            // The orthant angle retains the original covariance residual near ±1.
            let d = schur_numerator(cov[0], cov[3], cov[1], cov[1]);
            return Some(d.sqrt().atan2(-cov[1]) / TAU);
        }
        if near_unit(r12) {
            return None;
        }
        (0.0, 0.0)
    };
    let (mut value, mut total) = (0.0, 0.0);
    for (i, a) in a.into_iter().enumerate() {
        for (j, b) in b.into_iter().enumerate() {
            for (k, c) in c.into_iter().enumerate() {
                if [a, b, c].contains(&f64::NEG_INFINITY) {
                    continue;
                }
                let p = if n == 3 {
                    trivariate_normal_cdf(a, b, c, r12, r13, r23, TRIVARIATE_ABSOLUTE_TOLERANCE)
                } else {
                    bivariate_normal_cdf(a, b, r12)
                };
                total += p;
                value += neg_if_odd(i + j + k, -p);
            }
        }
    }
    // The trivariate kernel controls absolute error. In a tail or a canceling
    // corner sum, integrate the positive conditional probability instead.
    let tol = if n == 3 {
        TRIVARIATE_ABSOLUTE_TOLERANCE / BOX_RELATIVE_TOLERANCE
    } else {
        TRIVARIATE_ABSOLUTE_TOLERANCE
    };
    (n == 2 && one_sided || value > (CORNER_CANCELLATION_THRESHOLD * total).max(tol))
        .then_some(value.clamp(0.0, 1.0))
        .filter(|p| p.is_finite())
}

/// Factor the scaled covariance, pivoting on the smallest conditional interval mass.
fn pivoted_cholesky<T: Copy + From<f64> + Into<f64>, F: Fn(T, T) -> T>(
    chol: &mut [T],
    bounds: &mut [StandardizedBounds],
    schur: impl Fn(T, T) -> F,
) -> bool {
    let n = bounds.len();
    // Keep the original bounds for a possible retry.
    let mut ordered: Vec<_> = bounds.iter().map(|&b| (b, 0.0)).collect();
    for k in 0..n {
        let mut pivot = k;
        let mut smallest: Option<TruncatedNormal> = None;
        for i in k..n {
            let v: f64 = chol[i * n + i].into();
            if !v.is_finite() || v <= 0.0 {
                return false;
            }
            let (b, mean) = ordered[i];
            let normal = b.conditional_normal(mean, v.sqrt());
            if smallest.is_none_or(|best| normal.mass < best.mass) {
                (pivot, smallest) = (i, Some(normal));
            }
        }
        // A truncated median gives a finite representative in extreme tails.
        let median = smallest
            .filter(|normal| normal.mass > 0.0)
            .map_or(0.0, |normal| normal.standard_normal_quantile(0.5));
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
        let s = f64::sqrt(v.into());
        chol[k * n + k] = s.into();
        for i in k + 1..n {
            let update = schur(v, chol[i * n + k]);
            for j in k + 1..=i {
                let y = chol[j * n + k];
                let c = update(chol[i * n + j], y);
                chol[i * n + j] = c;
                chol[j * n + i] = c;
            }
        }
        for i in k + 1..n {
            let l = chol[i * n + k].into() / s;
            chol[i * n + k] = l.into();
            ordered[i].1 += l * median;
        }
    }
    for (b, (ordered, _)) in bounds.iter_mut().zip(ordered) {
        *b = ordered;
    }
    true
}

/// Keep products of the retained words normal. Both bounds account for discarded words.
fn screen_entry(x: f64) -> f64 {
    if x.abs() < SCHUR_FLOOR { 0.0 } else { x }
}

/// Factor a diagonal minorant using bound I and Corollary 2.4 of Rump (2006).
fn shifted_cholesky(a: &mut [f64], n: usize) -> bool {
    for x in &mut *a {
        *x = screen_entry(*x);
    }
    let d = a.iter().step_by(n + 1).copied().fold(0.0, f64::max);
    let m = n as f64;
    // For n <= 209, (n+2)u exceeds gamma_(n+1)/(1-gamma_(n+1)). The spare u also
    // covers rounding, underflow and the dropped input words on the unit diagonal scale.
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
fn sub_product(c: DoubleDouble, x: DoubleDouble, y: DoubleDouble) -> (DoubleDouble, f64) {
    let (p, e) = two_prod(x.hi, y.hi);
    let (s, t) = two_sum(c.hi, -p);
    let a = x.hi * y.lo;
    let b = x.lo * y.hi;
    let (hi, lo) = two_sum(s, ((t - e) + c.lo - a) - b);
    // The omitted low-low product costs at most u*|b|. Use 8u for it and gamma_5.
    let mag = t.abs() + e.abs() + c.lo.abs() + a.abs() + b.abs();
    let err = 8.0 * U * mag + 2.0 * SCHUR_FLOOR;
    (
        DoubleDouble {
            hi: screen_entry(hi),
            lo: screen_entry(lo),
        },
        err,
    )
}

/// Enclose each Schur complement from below by charging its error row sums to its diagonal.
fn verified_schur(cov: &[f64], n: usize) -> bool {
    let mut a: Vec<_> = cov
        .iter()
        .map(|&x| DoubleDouble::from(screen_entry(x)))
        .collect();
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
            let q = DoubleDouble {
                hi: screen_entry(q.hi),
                lo: screen_entry(q.lo),
            };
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
struct StandardizedBounds {
    ends: [f64; 2],
    width: f64,
}

impl StandardizedBounds {
    /// Left tail, interval mass, and right tail of the conditional normal.
    fn conditional_normal(&self, mean: f64, scale: f64) -> TruncatedNormal {
        let [a, b] = self.ends.map(|x| (x - mean) / scale);
        let reflect = a > -b;
        let (a, b) = if reflect { (-b, -a) } else { (a, b) };
        let left = if a == f64::NEG_INFINITY { 0.0 } else { ndtr(a) };
        let (high, right) = if b <= 0.0 {
            let high = ndtr(b);
            (high, 1.0 - high)
        } else {
            let right = ndtr(-b);
            (1.0 - right, right)
        };
        let mass = if self.width == 0.0 {
            0.0
        } else if high - left < SUBTRACTION_CANCELLATION_THRESHOLD * high {
            let width = self.width / scale;
            let mid = f64::midpoint(a, b);
            let slope = width * mid;
            if slope.is_finite() && width.max(slope.abs()) <= MIDPOINT_EXPANSION_THRESHOLD {
                // Integrate the quadratic Taylor expansion of the density about the midpoint.
                let correction = (slope * slope - width * width) / 24.0;
                ((0.5 * SQRT_FRAC_2_PI) * (-0.5 * mid * mid).exp()) * width * (1.0 + correction)
            } else {
                0.5 * erfdiff(a * FRAC_1_SQRT_2, b * FRAC_1_SQRT_2)
            }
        } else {
            high - left
        };
        if reflect {
            TruncatedNormal {
                left: right,
                mass,
                right: left,
            }
        } else {
            TruncatedNormal { left, mass, right }
        }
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

/// Integrate the normal box probability over the conditional quantiles.
fn integrate_normal_box(chol: &[f64], bounds: &[StandardizedBounds]) -> f64 {
    let n = bounds.len();
    let initial = bounds[0].conditional_normal(0.0, chol[0]);
    if initial.mass == 0.0 {
        return 0.0;
    }

    let d = n - 1;
    let lattice = d <= LATTICE_MULTIPLIERS.len();
    let steps = if lattice {
        Vec::new()
    } else {
        richtmyer_steps(d)
    };
    // A fixed seed and SplitMix64 shifts make the batch estimates reproducible.
    let mut seed = 0_u64;
    let shifts: [Vec<_>; SHIFT_COUNT] =
        core::array::from_fn(|_| (0..d).map(|_| next_uniform_shift(&mut seed)).collect());
    let mut quantiles = vec![0.0; d];
    let mut sums = [0.0; SHIFT_COUNT];
    let points_per_shift = (CONDITIONAL_EVALUATION_BUDGET / d).min(BOX_POINT_BUDGET) / SHIFT_COUNT;
    let limit = 1 << points_per_shift.ilog2();
    // A small residual makes the conditional mass change sharply along its largest loading.
    let mut narrow = vec![false; d];
    for i in 1..n {
        let row = &chol[i * n..=i * n + i];
        let j = (0..i)
            .max_by(|&j, &k| row[j].abs().total_cmp(&row[k].abs()))
            .unwrap();
        if row[i] * NARROW_CONDITIONAL_SCALE_RATIO < row[j].abs() {
            narrow[j] = true;
        }
    }
    // The shifted estimates can all miss a narrow peak. Use the full level in that case.
    let mut end = if narrow.contains(&true) {
        limit
    } else {
        INITIAL_POINTS_PER_SHIFT
    };
    let mut start = 0;
    loop {
        for (sum, offset) in sums.iter_mut().zip(&shifts) {
            for k in start..end {
                let index = (k as u32).reverse_bits();
                let mut normal = initial;
                let mut weight = normal.mass;
                for (j, bound) in bounds[1..].iter().enumerate() {
                    if weight == 0.0 {
                        break;
                    }
                    let t = if lattice {
                        f64::from(index.wrapping_mul(LATTICE_MULTIPLIERS[j])) * LATTICE_INDEX_SCALE
                    } else {
                        k as f64 * steps[j]
                    };
                    let u = (t + offset[j]).fract();
                    let v = if narrow[j] {
                        // Cluster points at the endpoints of a nearly deterministic restriction.
                        let x = 2.0 * u.min(1.0 - u);
                        let q = 0.5 * x.powi(4);
                        weight *= 4.0 * x.powi(3);
                        if u <= 0.5 { q } else { 1.0 - q }
                    } else if j == 0 {
                        // Smooth both endpoints of the leading integral with a cubic map.
                        weight *= 6.0 * u * (1.0 - u);
                        u * u * (3.0 - 2.0 * u)
                    } else {
                        (2.0 * u - 1.0).abs()
                    };
                    quantiles[j] = normal.standard_normal_quantile(v);
                    let i = j + 1;
                    let row = &chol[i * n..=i * n + i];
                    let mean = row[..i]
                        .iter()
                        .zip(&quantiles)
                        .map(|(l, y)| l * y)
                        .sum::<f64>();
                    normal = bound.conditional_normal(mean, row[i]);
                    weight *= normal.mass;
                }
                *sum += weight;
            }
        }
        let means = sums.map(|s| s / end as f64);
        let probability = means.iter().sum::<f64>() / SHIFT_COUNT as f64;
        let spread = means
            .iter()
            .fold(0.0_f64, |norm, m| norm.hypot(m - probability));
        let error =
            STANDARD_ERROR_MULTIPLIER * spread / ((SHIFT_COUNT * (SHIFT_COUNT - 1)) as f64).sqrt();
        let tolerance = (BOX_RELATIVE_TOLERANCE * probability)
            .clamp(MINIMUM_BOX_TOLERANCE, MAXIMUM_BOX_TOLERANCE);
        if end == limit || error <= tolerance {
            return probability.clamp(0.0, 1.0);
        }
        (start, end) = (end, end * 2);
    }
}

/// Generate a reproducible uniform offset with SplitMix64.
fn next_uniform_shift(seed: &mut u64) -> f64 {
    /// SplitMix64 Weyl increment.
    const WEYL_INCREMENT: u64 = 0x9e37_79b9_7f4a_7c15;
    /// SplitMix64 xor shifts and multipliers.
    const MIXING_STEPS: [(u32, u64); 2] =
        [(30, 0xbf58_476d_1ce4_e5b9), (27, 0x94d0_49bb_1331_11eb)];
    /// Final SplitMix64 xor shift.
    const FINAL_XOR_SHIFT: u32 = 31;
    /// Number of random bits exactly representable in an f64.
    const UNIFORM_PRECISION: u32 = f64::MANTISSA_DIGITS;
    *seed = seed.wrapping_add(WEYL_INCREMENT);
    let x = MIXING_STEPS
        .into_iter()
        .fold(*seed, |x, (shift, factor)| (x ^ (x >> shift)).wrapping_mul(factor));
    ((x ^ (x >> FINAL_XOR_SHIFT)) >> (u64::BITS - UNIFORM_PRECISION)) as f64
        / (1_u64 << UNIFORM_PRECISION) as f64
}
