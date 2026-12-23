//! Lévy alpha-stable distribution

use core::f64::consts::{FRAC_1_PI, PI};
use core::iter::successors;

use super::quadpack::{quad, quad_unimodal};
use crate::consts::UNIT_ROUNDOFF;
use crate::utils::{mul_exp, pow2};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::{find_root_chandrupatla, gamma, gammaln, reflection_cos_sin};

/// 1 - α for α = 1, where the relative error of the results is about ln(x)^2 times this
const MIN_DELTA: f64 = pow2(-64);
/// If g ~ g(0) + k z^2 for small z, then z exp(-g) also has a peak at z = 1 / √(2k), besides that
/// at g = 1. As exp(-g) underflows for g > 750, its s is above this.
const SECOND_PEAK: f64 = -6.0;
/// Relative tolerance of each piece of the integral, with a true error far below it
const QUAD_TOLERANCE: f64 = 1e-12;

/// Integral representation of Nolan (1997) for x > ζ = -β tan(πα/2)
///
/// For δ = 1 - α, on the interval of θ between -θ0 and π/2, of length `len`, it uses
///
/// - u = θ + θ0, v = π/2 - θ, and t = π - αu - v
/// - z, the one of u and v for which g(z) increases: u if α < 1, and v if α > 1
/// - ln(g) = -ln(y / gain sin(v) / sin(αu)) / δ + ln(y sin(t) / sin(αu))
struct Stable {
    alpha: f64,
    delta: f64,
    /// Whether this is the distribution of -X, for x < ζ
    mirrored: bool,
    /// |x - ζ|
    y: f64,
    /// √(1 + ζ^2)
    gain: f64,
    /// ln(y / gain)
    ln_y: f64,
    /// π/2 + θ0
    len: f64,
    /// π/2 - θ0
    rest: f64,
    /// t at z = 0
    edge: f64,
}

/// A node z = `len` / (1 + exp(-s))
struct Node {
    s: f64,
    z: f64,
    /// `len` - z
    far: f64,
    u: f64,
    v: f64,
    sin_u: f64,
    sin_v: f64,
    sin_t: f64,
}

impl Stable {
    /// `f` of the distribution, `Some(NaN)` where that is undefined, and `at_inf` for infinite x
    fn evaluate(
        x: f64,
        alpha: f64,
        beta: f64,
        at_inf: f64,
        f: impl FnOnce(Self) -> Option<f64>,
    ) -> Option<f64> {
        if x.is_nan() || !(alpha > 0.0 && alpha <= 2.0 && beta.abs() <= 1.0) {
            Some(f64::NAN)
        } else if x.is_infinite() {
            Some(at_inf)
        } else {
            f(Self::new(x, alpha, beta))
        }
    }

    fn new(x: f64, alpha: f64, beta: f64) -> Self {
        let turns = Dd::new(alpha) - if alpha == 1.0 { MIN_DELTA } else { 0.0 };
        let (cos, sin) = reflection_cos_sin(turns);
        let (delta, tan) = ((1.0 - turns).hi, sin / cos);
        let y = (tan * beta + x).hi;
        let mirrored = y < 0.0;
        let (x, y, beta) = if mirrored {
            (-x, -y, -beta)
        } else {
            (x, y, beta)
        };

        let shift = beta * tan.hi;
        let gain = shift.hypot(1.0);
        let ln_y = if y > 0.5 * gain && y < 2.0 * gain {
            // (y / gain)^2 - 1, which is O(δ) for α near 1
            0.5 * ((x * (x + 2.0 * shift) - 1.0) / (gain * gain)).ln_1p()
        } else {
            (y / gain).ln()
        };

        // α (π/2 +- θ0) = πα/2 +- atan(β tan(πα/2)), and π minus that for the opposite sign of δ
        let tan = tan.hi.abs();
        let angle = |b: f64, sign: f64| {
            let (sin, cos) = ((1.0 + b) * tan, 1.0 - b * tan * tan);
            sin.atan2(sign * cos)
        };
        let sign = delta.signum();
        let (len, rest) = (angle(beta, sign) / alpha, angle(-beta, sign) / alpha);
        let edge = if delta > 0.0 { rest } else { angle(beta, 1.0) };
        Self {
            alpha,
            delta,
            mirrored,
            y,
            gain,
            ln_y,
            len,
            rest,
            edge,
        }
    }

    fn node(&self, s: f64) -> Node {
        let e = (-s.abs()).exp();
        let (small, large) = (self.len * e / (1.0 + e), self.len / (1.0 + e));
        let (z, far) = if s < 0.0 {
            (small, large)
        } else {
            (large, small)
        };
        let (u, v) = if self.delta > 0.0 { (z, far) } else { (far, z) };
        let t = self.edge + self.delta.abs() * z;
        // sin(a) = sin(b) for a + b = π
        let sin = |a: f64, b: f64| a.min(b).sin();
        Node {
            s,
            z,
            far,
            u,
            v,
            sin_u: sin(self.alpha * u, v + t),
            sin_v: sin(v, self.rest + u),
            sin_t: sin(t, self.alpha * u + v),
        }
    }

    fn ln_g(&self, s: f64) -> f64 {
        let p = self.node(s);
        let ln_sin_u = p.sin_u.ln();
        let ln_ratio = if p.sin_t < 0.5 * p.sin_u {
            // sin(v) = sin(αu + t), which is near sin(αu) for α near 1
            let t = self.edge + self.delta.abs() * p.z;
            let cot = (self.alpha * p.u).cos() / p.sin_u;
            (p.sin_t * cot - 2.0 * (0.5 * t).sin().powi(2)).ln_1p()
        } else {
            p.sin_v.ln() - ln_sin_u
        };
        self.ln_y + (self.gain * p.sin_t).ln() - ln_sin_u - (self.ln_y + ln_ratio) / self.delta
    }

    /// ln(g(p) / g(p0)) for p = p0 + `step` in s, without cancellation for α near 1
    fn ln_g_ratio(&self, p0: &Node, p: &Node, step: f64) -> f64 {
        let (scale, change) = if step < 0.0 {
            (p0.z * (p.far / self.len), step.exp_m1())
        } else {
            (p.z * (p0.far / self.len), -(-step).exp_m1())
        };
        let change = change * self.delta.signum();
        let du = scale * change;
        // sin(du) / sin(v), also if du underflows
        let ratio = if du.abs() < f64::EPSILON {
            scale / p0.sin_v * change
        } else {
            du.sin() / p0.sin_v
        };
        // The ratio of sin(v) / sin(αu) at p to that at p0 is 1 + b - a.
        let a = ratio * (p0.sin_t / p.sin_u);
        let mean = 0.5 * (self.alpha * (p.u + p0.u) + du);
        let b = 2.0 * (0.5 * self.delta * du).sin() * mean.cos() / p.sin_u;
        let ln_sin_u = (p.sin_u / p0.sin_u).ln();
        let ln_ratio = if a.abs() + b.abs() < 0.5 {
            (b - a).ln_1p()
        } else {
            (p.sin_v / p0.sin_v).ln() - ln_sin_u
        };
        (p.sin_t / p0.sin_t).ln() - ln_sin_u - ln_ratio / self.delta
    }

    /// dz / ds
    fn dz(&self, p: &Node) -> f64 {
        p.z * (p.far / self.len)
    }

    /// d ln(g) / ds
    ///
    /// d ln(g) / dz = ((cot(v) + α cot(αu))^2 + δ^2) sin(αu) sin(v) / (|δ| sin(t))
    fn slope(&self, p: &Node) -> f64 {
        let cos_u = (self.alpha * p.u).cos();
        // (cot(v) + α cot(αu)) sin(αu) sin(v), without cancellation for α near 0 or 1
        let a = if self.alpha < 0.5 {
            p.sin_u * p.v.cos() + self.alpha * cos_u * p.sin_v
        } else {
            p.sin_t - self.delta * cos_u * p.sin_v
        };
        let b = self.delta * p.sin_u * p.sin_v;
        let squares = a * (a / p.sin_t) + b * (b / p.sin_t);
        (p.u / p.sin_u) * (p.v / p.sin_v) / self.len * squares / self.delta.abs()
    }

    /// Whether the density is that at x = ζ to within rounding, from its Taylor series in x
    fn is_central(&self) -> bool {
        self.y <= UNIT_ROUNDOFF / gamma(1.0 + 2.0 / self.alpha)
    }

    /// The node where g = 1, or the first one if g > 1 there, and ln(g) at it
    fn start(&self) -> Option<(Node, f64)> {
        const LAST: f64 = 740.0;
        let first = if self.edge == 0.0 {
            SECOND_PEAK
        } else {
            self.min_s()
        };
        let ln_g = |s| self.ln_g(s);
        let (g1, g2) = (ln_g(first), ln_g(LAST));
        if g1 >= 0.0 {
            Some((self.node(first), g1))
        } else {
            let root = find_root_chandrupatla(ln_g, first, LAST, g1, g2, UNIT_ROUNDOFF, 0.0, 200);
            (root.1 == 0).then(|| (self.node(root.0), 0.0))
        }
    }

    /// Below this s, αz can underflow.
    fn min_s(&self) -> f64 {
        (f64::MIN_POSITIVE / self.alpha).ln()
    }

    /// Integral of `f(node, ln(g))` over s, with `below` instead of `f` for g < 1
    fn integrate(
        &self,
        (start, ln_g0): &(Node, f64),
        below: impl Fn(&Node, f64) -> f64,
        above: impl Fn(&Node, f64) -> f64,
    ) -> f64 {
        const TOL: f64 = QUAD_TOLERANCE;
        let node = |step| {
            let p = self.node(start.s + step);
            let ln_g = ln_g0 + self.ln_g_ratio(start, &p, step);
            (p, ln_g)
        };
        let below = |step| {
            let (p, ln_g) = node(step);
            below(&p, ln_g)
        };
        let above = |step| {
            let (p, ln_g) = node(step);
            // exp(-g) underflows for g > 750.
            if ln_g < 7.0 { above(&p, ln_g) } else { 0.0 }
        };
        let width = 1.0 / (1.0 + self.slope(start));
        let sum = quad_unimodal(below, self.min_s() - start.s, 0.0, 0.0, width, TOL);
        // The integrand can vanish between its peaks, so always integrate up to the second one.
        let gap = (SECOND_PEAK - start.s).max(0.0);
        let ends = successors(Some(0.0), |&x| (x < gap).then(|| (3.0 * x).max(width).min(gap)));
        let sum = ends
            .clone()
            .zip(ends.skip(1))
            .fold(sum, |sum, (a, b)| sum + quad(above, a, b, TOL * sum, TOL).0);
        let width = if gap > 0.0 { 1.0 } else { width };
        sum + quad_unimodal(above, gap, f64::INFINITY, gap, width, TOL)
    }

    fn pdf(&self) -> Option<f64> {
        if self.is_central() || self.len == 0.0 {
            let ln_scale = gammaln(1.0 + 1.0 / self.alpha) - self.gain.ln() / self.alpha;
            Some(mul_exp(FRAC_1_PI * self.len.min(self.rest).sin(), ln_scale))
        } else {
            let scale = self.alpha / (PI * self.delta.abs());
            let f = |p: &Node, ln_g| self.dz(p) * peak(ln_g);
            Some(scale * self.integrate(&self.start()?, f, f) / self.y)
        }
    }

    /// P(X > x), from the integral of exp(-g) or 1 - exp(-g) over z
    fn sf(&self) -> Option<f64> {
        let rest = if self.mirrored { self.rest } else { 0.0 };
        let integral = if self.is_central() || self.len == 0.0 {
            if self.mirrored { 0.0 } else { self.len }
        } else {
            let start = self.start()?;
            // Integration by parts turns the step at g = 1 into a peak.
            if self.mirrored == (self.delta > 0.0) {
                let f = |p: &Node, ln_g| p.z * self.slope(p) * peak(ln_g);
                self.integrate(&start, f, f)
            } else {
                let step = |ln_g: f64| -(-ln_g.exp()).exp_m1();
                let below = |p: &Node, ln_g| self.dz(p) * step(ln_g);
                let above = |p: &Node, ln_g| p.far * self.slope(p) * peak(ln_g);
                start.0.far * step(start.1) + self.integrate(&start, below, above)
            }
        };
        Some((FRAC_1_PI * (rest + integral)).min(1.0))
    }
}

/// g exp(-g)
fn peak(ln_g: f64) -> f64 {
    (ln_g - ln_g.exp()).exp()
}

/// Probability density function of the Lévy alpha-stable distribution
///
/// # Definition
///
/// The density $f(x; \alpha, \beta)$ of $X$ with the characteristic function
///
/// $$
/// \mathbb{E}\left[e^{i t X}\right] = \begin{cases}
/// \exp\left(-|t|^\alpha \left[1 + i \beta \sgn(t) \tan\left(\tfrac{\pi \alpha}{2}\right)
///     \left(|t|^{1 - \alpha} - 1\right)\right]\right) & \alpha \ne 1 \\\\
/// \exp\left(-|t| \left[1 + i \beta \sgn(t) \tfrac{2}{\pi} \ln |t|\right]\right) & \alpha = 1
/// \end{cases}
/// $$
///
/// where $0 < \alpha \le 2$ is the stability and $-1 \le \beta \le 1$ the skewness parameter. This
/// is Nolan's $S_0$ parametrization [^Nolan], which is continuous at $\alpha = 1$.
///
/// - In the $S_1$ parametrization, the default of `scipy.stats.levy_stable`, the density at $x$ is
///   $f(x - \beta \tan(\pi \alpha / 2); \alpha, \beta)$ for $\alpha \ne 1$, and $f(x; 1, \beta)$
///   for $\alpha = 1$
/// - With location $\mu$ and scale $\sigma > 0$ in $S_0$, the density is $f((x - \mu) / \sigma) /
///   \sigma$
/// - $f(x; \alpha, \beta) = f(-x; \alpha, -\beta)$
/// - For $\alpha = 2$ this is the normal distribution with mean 0 and variance 2, for any $\beta$
/// - For $\alpha = 1$ and $\beta = 0$ this is the standard Cauchy distribution
/// - For $\alpha = 1/2$ and $\beta = 1$, $X + 1$ has the standard Lévy distribution
/// - Returns `Some(NaN)` if $\alpha$ or $\beta$ is out of range, or any argument is NaN
/// - Returns `None` if the evaluation fails, for which no example is known
///
/// # See also
///
/// - [`levy_stable_cdf`]: Cumulative distribution function
/// - [`levy_stable_sf`]: Survival function
///
/// [^Nolan]: Nolan, [Numerical calculation of stable densities and distribution
///     functions](https://doi.org/10.1080/15326349708807450), 1997.
#[must_use]
pub fn levy_stable_pdf(x: f64, alpha: f64, beta: f64) -> Option<f64> {
    Stable::evaluate(x, alpha, beta, 0.0, |s| s.pdf())
}

/// Cumulative distribution function of the Lévy alpha-stable distribution
///
/// # Definition
///
/// $$ F(x; \alpha, \beta) = \int_{-\infty}^x f(t; \alpha, \beta) \dd t $$
///
/// where $f$ is [`levy_stable_pdf`], in the $S_0$ parametrization.
///
/// - In the $S_1$ parametrization, the default of `scipy.stats.levy_stable`, it is $F(x - \beta
///   \tan(\pi \alpha / 2); \alpha, \beta)$ for $\alpha \ne 1$, and $F(x; 1, \beta)$ for
///   $\alpha = 1$
/// - Returns `Some(NaN)` and `None` as [`levy_stable_pdf`] does
///
/// # See also
///
/// - [`levy_stable_sf`]: Survival function
/// - [`levy_stable_pdf`]: Probability density function
#[must_use]
pub fn levy_stable_cdf(x: f64, alpha: f64, beta: f64) -> Option<f64> {
    levy_stable_sf(-x, alpha, -beta)
}

/// Survival function of the Lévy alpha-stable distribution
///
/// # Definition
///
/// $$ 1 - F(x; \alpha, \beta) = F(-x; \alpha, -\beta) $$
///
/// where $F$ is [`levy_stable_cdf`], in the $S_0$ parametrization.
///
/// - Returns `Some(NaN)` and `None` as [`levy_stable_pdf`] does
///
/// # See also
///
/// - [`levy_stable_cdf`]: Cumulative distribution function
/// - [`levy_stable_pdf`]: Probability density function
#[must_use]
pub fn levy_stable_sf(x: f64, alpha: f64, beta: f64) -> Option<f64> {
    Stable::evaluate(x, alpha, beta, 0.5 - 0.5 * x.signum(), |s| s.sf())
}
