use core::f64::consts::{FRAC_1_SQRT_2, PI, SQRT_2, TAU};

use super::multivariate_normal_cdf::{
    BOX_RELATIVE_TOLERANCE, INITIAL_POINTS_PER_SHIFT, RadialLattice,
    SUBTRACTION_CANCELLATION_THRESHOLD, StandardizedBounds, U, box_probability, cubic_coordinate,
    gaussian_cutoff, hypot_norm, integrate_box, multivariate_normal_cdf,
};
use super::quadpack::{KRONROD_POINTS, quad_unimodal, quad_with_limit};
use crate::utils::{DENORM_MIN, SQRT_EPSILON, SQRT_TAU, mul_exp};
use crate::xsf::cephes::igam_fac;
use crate::xsf::{erfinv, gammaincinv, log1pmx, ndtri, stdtr};

/// Number of shifted lattices for the Student t integral.
const T_SHIFT_COUNT: usize = 2;
/// Relative error target for the general Student t box integral.
const T_RELATIVE_TOLERANCE: f64 = 1e-5;
/// Maximum number of projected dual steps for the box distance.
const DISTANCE_ITERATIONS: usize = 16;
/// Points per retained coordinate before refining a sharp Student t integral.
const T_POINTS_PER_COORDINATE: usize = 1000;
/// Gaussian grid tail target for relative accuracy down to the squared box tolerance.
const FACTOR_TAIL: f64 = BOX_RELATIVE_TOLERANCE * BOX_RELATIVE_TOLERANCE * BOX_RELATIVE_TOLERANCE;

/// Probability that a centered multivariate Student t vector lies within rectangular bounds
///
/// # Definition
///
/// $$ P(\mathrm{lower} \le X \le \mathrm{upper}), \qquad X = Z / \sqrt{V/\nu} $$
///
/// where $Z$ is a centered normal vector with covariance $\Sigma$ (`shape`), and an independent
/// $V \sim \chi^2_\nu$ with $\nu$ = `df` [^Genz].
///
/// - Bounds and `shape` as for [`multivariate_normal_cdf`]
/// - NaN if $\nu \le 0$
/// - Approximate
/// - [`multivariate_normal_cdf`] at $\nu = \infty$
///
/// [^Genz]: Genz and Bretz, [Computation of Multivariate Normal and t
///     Probabilities](https://doi.org/10.1007/978-3-642-01689-9), 2009.
///
/// # See also
///
/// - [`multivariate_normal_cdf`]: Rectangular probability of a centered normal vector
/// - [`stdtr`]: CDF of the standard Student t distribution
/// - [`bivariate_t_cdf`](crate::bivariate_t_cdf): CDF of the bivariate Student t distribution
/// - [`trivariate_t_cdf`](crate::trivariate_t_cdf): CDF of the trivariate Student t distribution
#[must_use]
pub fn multivariate_t_cdf(lower: &[f64], upper: &[f64], shape: &[f64], df: f64) -> f64 {
    if df.is_nan() || df <= 0.0 {
        return f64::NAN;
    }
    // A positive radial scale preserves every orthant.
    if df == f64::INFINITY
        || lower
            .iter()
            .chain(upper)
            .all(|x| *x == 0.0 || x.is_infinite())
    {
        return multivariate_normal_cdf(lower, upper, shape);
    }
    box_probability(lower, upper, shape, df)
}

/// Integrate the Student t box, with no mass if the radial scale underflows.
pub(super) fn student_box_probability(
    cov: &[f64],
    bounds: &[StandardizedBounds],
    chol: &[f64],
    ordered: &[StandardizedBounds],
    df: f64,
    budget: usize,
) -> f64 {
    let chi = Chi::new(chol, ordered, df);
    if chi.log_scale < DENORM_MIN.ln() {
        return 0.0;
    }
    one_factor_probability(cov, bounds, chi, budget).unwrap_or_else(|remaining| {
        let proposal = chi.lattice_proposal();
        let sample = |u, weight: &mut f64| chi.sample(u, proposal, weight);
        let radial = RadialLattice {
            sample: &sample,
            narrow: chi.narrow_weights(chol, ordered, remaining),
            refinement: (chi.tilt.recip() - 1.0).max(chi.span).min(1.0),
            shift_count: T_SHIFT_COUNT,
            relative_tolerance: T_RELATIVE_TOLERANCE,
            plain_limit: 1 << (T_POINTS_PER_COORDINATE * ordered.len() / T_SHIFT_COUNT).ilog2(),
        };
        integrate_box(chol, ordered, Some(&radial), remaining)
    })
}

/// Student t interval mass with the endpoints reflected into the smaller tail.
pub(super) fn student_interval([a, b]: [f64; 2], scale: f64, df: f64) -> f64 {
    let high = stdtr(df, b / scale);
    let p = high - stdtr(df, a / scale);
    let range = b - a;
    let width = range / scale;
    if !(width > 0.0 && width.is_finite() && p <= SUBTRACTION_CANCELLATION_THRESHOLD * high) {
        return p.max(0.0);
    }
    let root = df.sqrt();
    let log_norm = -root.ln() - crate::betaln(0.5 * df, 0.5);
    let density = |t: f64| {
        let x = t.abs() / root;
        let shape = if x < f64::MAX.sqrt() {
            (x * x).ln_1p()
        } else {
            2.0 * (t.abs().ln() - root.ln())
        };
        mul_exp(width, log_norm - (0.5 * df + 0.5) * shape)
    };
    let mode = 0.0_f64.clamp(a, b);
    let mid = f64::midpoint(a, b) / scale;
    let radius = root.hypot(mid);
    let df1 = df + 1.0;
    let length = radius / df1.sqrt().max((mid.abs() / radius) * df1);
    let integral = if width <= SQRT_EPSILON * length {
        density(mid)
    } else {
        // Subtract the endpoint density so a constant integrates exactly.
        let center = mode / scale;
        let floor = density(a / scale);
        floor
            + quad_unimodal(
                |u| density(width.mul_add(u, center)) - floor,
                (a - mode) / range,
                (b - mode) / range,
                0.0,
                root.hypot(center) / df1.sqrt() / width,
                FACTOR_TAIL,
            )
    };
    let mix = (2.0 * (p / high) / SUBTRACTION_CANCELLATION_THRESHOLD - 1.0).max(0.0);
    integral + mix * (p - integral)
}

/// Shared radial proposal for quadrature and the conditional lattice.
#[derive(Clone, Copy)]
struct Chi {
    df: f64,
    tilt: f64,
    log_scale: f64,
    correction: f64,
    span: f64,
}

impl Chi {
    /// Tilt the chi density toward the box and resolve its upper tail at small df.
    fn new(chol: &[f64], bounds: &[StandardizedBounds], df: f64) -> Self {
        let distance = box_distance_bound(chol, bounds);
        let cut = gaussian_cutoff(FACTOR_TAIL);
        // Blend as exp(-distance^2/2) falls from sqrt(FACTOR_TAIL) to FACTOR_TAIL.
        let effective = distance * (2.0 * (distance / cut).powi(2) - 1.0).clamp(0.0, 1.0);
        let root = df.sqrt();
        let squared = (effective / root).powi(2);
        let log_tilt = if squared.is_finite() {
            -0.5 * squared.ln_1p()
        } else {
            root.ln() - effective.ln()
        };
        let a = 0.5 * df;
        let span = if 0.0 < a && a < 0.5 {
            -(crate::gammaincc(a, a) * KRONROD_POINTS as f64)
                .min(1.0)
                .ln()
        } else {
            0.0
        };
        Self {
            df,
            tilt: log_tilt.exp(),
            log_scale: df * log_tilt,
            correction: -a * (2.0 * log_tilt).exp_m1(),
            span,
        }
    }
    /// Marsaglia-Tsang parameter h = a - 1/3 and the density-ratio normalization.
    /// Gamma mode parameter and density ratio for the Marsaglia-Tsang transform.
    fn lattice_proposal(self) -> Option<(f64, f64)> {
        let a = (0.5 * self.df).max(1.0);
        (self.df > 1.0 && a < 1.0 / f64::EPSILON).then(|| {
            let h = a - 1.0 / 3.0;
            (h, (TAU / h).sqrt() * igam_fac(a, h))
        })
    }

    /// Draw a chi scale and accumulate its change of measure.
    fn sample(self, u: f64, proposal: Option<(f64, f64)>, weight: &mut f64) -> f64 {
        let v = cubic_coordinate(u, weight).clamp(DENORM_MIN, 1.0 - U);
        let (s, jac) = if let Some((h, norm)) = proposal {
            let z = ndtri(v);
            let x = z / (3.0 * h.sqrt());
            let t = (1.0 + x).max(0.0);
            let jac = if t > 0.0 {
                norm * (0.5 * z * z + h * (3.0 * log1pmx(x) - x * x * (3.0 + x))).exp()
            } else {
                0.0
            };
            if self.df >= 2.0 {
                ((h / (0.5 * self.df) * t).sqrt() * t, jac)
            } else {
                // Interpolate the uniform coordinate with the shape-one gamma CDF and its Jacobian.
                let blend = self.df - 1.0;
                let g = -h * t * t * t;
                let upper = v > 0.5;
                let (u, p) = if upper {
                    (1.0 - v, g.exp())
                } else {
                    (v, -g.exp_m1())
                };
                (self.quantile((1.0 - blend) * u + blend * p, upper), (1.0 - blend) + blend * jac)
            }
        } else if self.span > 0.0 {
            // Exponential coordinates cover both sides of the upper-tail layer.
            let ratio = (-self.span * v).exp() / -(-self.span).exp_m1();
            let tail = -ratio * (-self.span * (1.0 - v)).exp_m1();
            (self.quantile(tail.clamp(DENORM_MIN, 1.0), true), self.span * ratio)
        } else {
            (self.quantile(v, false), 1.0)
        };
        *weight *= jac;
        if self.log_scale < 0.0 {
            *weight *= (self.log_scale + self.correction * s * s).exp();
        }
        s * self.tilt
    }

    /// Chi quantile divided by the square root of its degrees of freedom.
    fn quantile(self, u: f64, upper: bool) -> f64 {
        let df = self.df;
        if df == 1.0 {
            return SQRT_2 * erfinv(u);
        }
        if df == 2.0 {
            return (-(-u).ln_1p()).sqrt();
        }
        let a = 0.5 * df;
        if a == 0.0 {
            // The lower-tail quantile rounds to zero.
            return 0.0;
        }
        if a >= 1.0 / f64::EPSILON {
            // The omitted term in the chi quantile is O((1 + z^2) / df).
            return 1.0 + FRAC_1_SQRT_2 * ndtri(u) / df.sqrt();
        }
        let x = if upper {
            crate::gammainccinv(a, u)
        } else {
            gammaincinv(a, u)
        };
        if x >= f64::MIN_POSITIVE {
            return if upper {
                x.sqrt() / a.sqrt()
            } else {
                (x / a).sqrt()
            };
        }
        // P(a,x) ~ x^a/Gamma(1+a) when the inverse cannot represent the squared radius.
        let log_p = if upper { (-u).ln_1p() } else { u.ln() };
        ((log_p + crate::lgam1p(a)) / df - 0.5 * a.ln()).exp()
    }

    fn narrow_weights(
        self,
        chol: &[f64],
        bounds: &[StandardizedBounds],
        budget: usize,
    ) -> Vec<f64> {
        let n = bounds.len();
        // The projected factor grid needs cut^2*hypot(1,loading/residual)/pi sites.
        let sites = INITIAL_POINTS_PER_SHIFT.min(budget / (2 * KRONROD_POINTS)) as f64;
        let spacing = gaussian_cutoff(FACTOR_TAIL).powi(2) / (PI * sites);
        let mut narrow = vec![0.0_f64; n - 1];
        for (i, row) in chol.chunks_exact(n).enumerate().skip(1) {
            // In a tilted tail the Gaussian slope also scales with the gap in residual widths.
            let gap = (1.0 - self.tilt) * bounds[i].ends[1].min(0.0) / row[i];
            let slope = gap.hypot(1.0) / row[i];
            let loadings = &row[..i];
            let total: f64 = loadings.iter().map(|l| l * l).sum();
            let joint = total.sqrt() / row[i];
            let bandwidth = joint.hypot(1.0) + joint;
            for (w, &l) in narrow.iter_mut().zip(loadings) {
                // A loading spanning one residual width sees the full row bandwidth.
                let projection = (l.abs() / row[i]).min(1.0);
                let bandwidth = (l * slope).hypot(1.0).max(projection * bandwidth);
                *w = w.max((spacing * bandwidth - 1.0).clamp(0.0, 1.0));
            }
        }
        narrow
    }
}

/// Maximize the supporting half-space distance to the box in whitened coordinates.
fn box_distance_bound(chol: &[f64], bounds: &[StandardizedBounds]) -> f64 {
    let n = bounds.len();
    let unit = bounds.iter().map(|b| -b.ends[1]).fold(0.0, f64::max);
    if unit == 0.0 || unit.is_infinite() {
        return unit;
    }
    let mut z = vec![0.0; n];
    let mut next = vec![0.0; n];
    // Each scaled variance is below four. The trace bounds the gradient Lipschitz constant.
    let trace_bound = 4.0 * n as f64;
    let rows = chol
        .chunks_exact(n)
        .enumerate()
        .map(|(i, row)| &row[..=i])
        .zip(bounds);
    // Sum unit weights for one-sided faces and inverse marginal scales for all upper faces.
    let mut supports = [0.0; 2];
    for (row, b) in rows.clone() {
        let weights = [
            if b.ends[0] == f64::NEG_INFINITY {
                1.0
            } else {
                0.0
            },
            if b.ends[1].is_finite() {
                hypot_norm(row.iter().copied()).recip()
            } else {
                0.0
            },
        ];
        for ((support, ray), w) in supports.iter_mut().zip([&mut z, &mut next]).zip(weights) {
            if w > 0.0 {
                *support -= w * b.ends[1] / unit;
                ray.iter_mut().zip(row).for_each(|(v, l)| *v += w * l);
            }
        }
    }
    let face_bound = supports
        .into_iter()
        .zip([&z, &next])
        .map(|(support, ray)| support / hypot_norm(ray.iter().copied()))
        .fold(0.0, f64::max);
    z.fill(0.0);
    let mut dual = vec![0.0; n];
    let mut bound = 0.0_f64;
    let mut step = 1.0;
    for _ in 0..DISTANCE_ITERATIONS {
        next.fill(0.0);
        let mut support = 0.0;
        for ((row, b), y) in rows.clone().zip(&mut dual) {
            // Proximal step for min(y*x, x in box) - |L^T y|^2/2.
            let mean = row.iter().zip(&z).map(|(l, z)| l * z).sum::<f64>();
            let x = step * (mean - trace_bound * *y);
            let face = x.clamp(b.ends[0] / unit, b.ends[1] / unit);
            *y = (face - x) / trace_bound;
            support += *y * face;
            for (v, l) in next.iter_mut().zip(row) {
                *v += *y * l;
            }
        }
        // Optimize along this dual ray. Its support divided by its norm bounds the distance.
        let norm = hypot_norm(next.iter().copied());
        let distance = support / norm;
        if !(distance > bound) {
            break;
        }
        bound = distance;
        step = distance / norm;
        core::mem::swap(&mut z, &mut next);
    }
    unit * bound.max(face_bound)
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
            if (l * m - cov[i * n + j]).abs() > 8.0 * f64::EPSILON * (s * t).max((l * m).abs()) {
                return None;
            }
        }
        factors.push((l, s));
    }
    Some(factors)
}

/// Integrate one-factor boxes or return the remaining lattice budget.
fn one_factor_probability(
    cov: &[f64],
    bounds: &[StandardizedBounds],
    chi: Chi,
    budget: usize,
) -> Result<f64, usize> {
    let factors = one_factor_loadings(cov, bounds.len()).ok_or(budget)?;
    // A refinement replaces one Kronrod panel by two. Reserve half the budget for a possible retry.
    let max_nodes = budget / (2 * KRONROD_POINTS);
    // On Im(z)=v the L1 norm of the integrand is <= exp((1 + bandwidth)*v^2/2).
    // Poisson summation bounds grid aliasing by 3*tail; the two normal tails cost <= tail.
    let bandwidth: f64 = factors.iter().map(|(l, s)| (l / s).powi(2)).sum();
    let nodes;
    let grid: &[_] = if bandwidth == 0.0 {
        &[(0.0, 1.0)]
    } else {
        let cut = gaussian_cutoff(FACTOR_TAIL);
        let step = TAU / (cut * (1.0 + bandwidth).sqrt());
        let half = (cut / step).ceil();
        if 2.0 * half + 1.0 > max_nodes as f64 {
            return Err(budget);
        }
        let half = half as i32;
        nodes = (-half..=half)
            .map(|k| {
                let z = f64::from(k) * step;
                (z, step / SQRT_TAU * (-0.5 * z * z).exp())
            })
            .collect::<Vec<_>>();
        &nodes
    };

    let angular = |r| {
        grid.iter()
            .map(|&(z, w)| {
                bounds
                    .iter()
                    .zip(&factors)
                    .fold(w, |p, (b, &(l, s))| p * b.scaled(r).normal_mass(l * z, s))
            })
            .sum::<f64>()
    };
    let sites = grid.len();
    let panels = (max_nodes / sites).div_ceil(2);
    let radial_integrand = |u| {
        let mut w = 1.0;
        let s = chi.sample(u, None, &mut w);
        w * angular(s)
    };
    let (p, error, used) =
        quad_with_limit(radial_integrand, 0.0, 1.0, 0.0, BOX_RELATIVE_TOLERANCE, panels);
    // Retry if the angular bound obscures the result or the radial rule loses half the
    // target digits.
    let angular_ok = bandwidth == 0.0 || 4.0 * FACTOR_TAIL < BOX_RELATIVE_TOLERANCE * p;
    if p > 0.0 && angular_ok && error <= BOX_RELATIVE_TOLERANCE.sqrt() * p {
        Ok(p.clamp(0.0, 1.0))
    } else {
        Err(budget - used * KRONROD_POINTS * sites)
    }
}
