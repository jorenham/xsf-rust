//! Lévy alpha-stable distribution

use core::f64::consts::{FRAC_1_PI, PI};
use core::iter::successors;

use super::quadpack::{quad, quad_unimodal};
use crate::consts::UNIT_ROUNDOFF;
use crate::utils::pow2;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::{find_root_chandrupatla, reflection_cos_sin};

/// Smallest supported α
const MIN_ALPHA: f64 = 0.01;
/// Largest supported |x|
const MAX_X: f64 = 1e100;
/// An |x - ζ| below this acts like 0, as the density is constant there, even for α = `MIN_ALPHA`.
const MIN_Y: f64 = 1e-240;
/// 1 - α for α = 1, where the relative error of the results is about ln(x)^2 times this
const MIN_DELTA: f64 = pow2(-64);
/// The integrals over s start at -`END`, where exp(s) is far below `MIN_Y`.
const END: f64 = 600.0;
/// If g ~ g(0) + k z^2 for small z, then z exp(-g) also has a peak at z = 1 / √(2k), besides that
/// at g = 1. As exp(-g) underflows for g > 750, its s is above this.
const SECOND_PEAK: f64 = -6.0;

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
    z: f64,
    /// `len` - z
    far: f64,
    /// dz / ds
    dz: f64,
    t: f64,
    sin_u: f64,
    cos_u: f64,
    sin_v: f64,
    sin_t: f64,
}

impl Node {
    /// sin(αu + a) / sin(αu) - 1, without cancellation for small a
    fn sin_ratio_m1(&self, a: f64) -> f64 {
        a.sin() * self.cos_u / self.sin_u - 2.0 * (0.5 * a).sin().powi(2)
    }
}

impl Stable {
    /// `f` of the distribution, `at_inf` for infinite x, and `None` outside the supported range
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
        } else if alpha < MIN_ALPHA || x.abs() > MAX_X {
            None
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
        let sign = if mirrored { -1.0 } else { 1.0 };
        let (x, y, beta) = (sign * x, y.abs().max(MIN_Y), sign * beta);

        let shift = beta * tan.hi;
        let gain = shift.hypot(1.0);
        // (y / gain)^2 - 1, which is O(δ) for α near 1
        let excess = (x * (x + 2.0 * shift) - 1.0) / (gain * gain);
        let ln_y = if excess > -0.5 {
            0.5 * excess.ln_1p()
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
        let part = |s: f64| self.len / (1.0 + (-s).exp());
        let (z, far) = (part(s), part(-s));
        let (u, v) = if self.delta > 0.0 { (z, far) } else { (far, z) };
        let t = self.edge + self.delta.abs() * z;
        // sin(a) = sin(b) for a + b = π
        let sin = |a: f64, b: f64| a.min(b).sin();
        Node {
            z,
            far,
            dz: z * (far / self.len),
            t,
            sin_u: sin(self.alpha * u, v + t),
            cos_u: (self.alpha * u).cos(),
            sin_v: sin(v, self.rest + u),
            sin_t: sin(t, self.alpha * u + v),
        }
    }

    fn ln_g(&self, s: f64) -> f64 {
        let p = self.node(s);
        let ln_ratio = if p.sin_t < 0.5 * p.sin_u {
            // sin(v) = sin(αu + t), which is near sin(αu) for α near 1
            p.sin_ratio_m1(p.t).ln_1p()
        } else {
            (p.sin_v / p.sin_u).ln()
        };
        self.ln_y + (self.gain * p.sin_t / p.sin_u).ln() - (self.ln_y + ln_ratio) / self.delta
    }

    /// ln(g(p) / g(p0)) for p = p0 + `step` in s, without cancellation for α near 1
    fn ln_g_ratio(&self, p0: &Node, p: &Node, step: f64) -> f64 {
        let (left, right) = if step < 0.0 { (p, p0) } else { (p0, p) };
        let dz = -(-step.abs()).exp_m1() * right.z * (left.far / self.len);
        let du = dz.copysign(step * self.delta);
        // The ratio of sin(v) / sin(αu) at p to that at p0 is 1 + b - a.
        let a = du.sin() / p0.sin_v * (p0.sin_t / p.sin_u);
        let b = p.sin_ratio_m1(self.delta * du);
        let sin_u_ratio = p0.sin_u / p.sin_u;
        let ln_ratio = if a.abs() + b.abs() < 0.5 {
            (b - a).ln_1p()
        } else {
            (p.sin_v / p0.sin_v * sin_u_ratio).ln()
        };
        (p.sin_t / p0.sin_t * sin_u_ratio).ln() - ln_ratio / self.delta
    }

    /// Integral of `f(g)` over z
    fn integrate(&self, f: impl Fn(f64) -> f64) -> Option<f64> {
        // For each piece, where the true error is far below it
        const TOL: f64 = 1e-12;
        // Start where g = 1, or from the left end if g > 1 there.
        let ln_g = |s| self.ln_g(s);
        let (g1, g2) = (ln_g(-END), ln_g(END));
        let (start, ln_g0) = if g1 >= 0.0 {
            (-END, g1)
        } else {
            let root = find_root_chandrupatla(ln_g, -END, END, g1, g2, UNIT_ROUNDOFF, 0.0, 200);
            ((root.1 == 0).then_some(root.0)?, 0.0)
        };
        let p0 = self.node(start);
        let f = |step| {
            let p = self.node(start + step);
            // exp(-g) underflows for g > 750.
            let ln_g = (ln_g0 + self.ln_g_ratio(&p0, &p, step)).min(7.0);
            p.dz * f(ln_g.exp())
        };
        // About d ln(g) / ds at the start, but for terms of order 1
        let slope = self.ln_g_ratio(&p0, &p0, MIN_DELTA) / MIN_DELTA;
        // This maximum bounds the number of pieces, also for a NaN slope.
        let width = (1.0 / (1.0 + slope.abs())).max(MIN_DELTA);
        let sum = quad_unimodal(f, -END - start, 0.0, 0.0, width, TOL);
        // The integrand can vanish between its peaks, so always integrate up to the second one.
        let gap = (SECOND_PEAK - start).max(0.0);
        let ends = successors(Some(0.0), |&x| (x < gap).then(|| (3.0 * x).max(width).min(gap)));
        let pieces = ends.clone().zip(ends.skip(1));
        let sum = pieces.fold(sum, |sum, (a, b)| sum + quad(f, a, b, TOL * sum, TOL).0);
        let width = if gap > 0.0 { 1.0 } else { width };
        Some(sum + quad_unimodal(f, gap, f64::INFINITY, gap, width, TOL))
    }

    fn pdf(&self) -> Option<f64> {
        if self.len == 0.0 {
            Some(0.0)
        } else {
            let scale = self.alpha / (PI * self.delta.abs());
            Some(scale * self.integrate(|g| g * (-g).exp())? / self.y)
        }
    }

    /// P(X > x), from the integral of exp(-g) or 1 - exp(-g) over z
    fn sf(&self) -> Option<f64> {
        let rest = if self.mirrored { self.rest } else { 0.0 };
        let integral = if self.len == 0.0 {
            0.0
        } else if self.mirrored == (self.delta > 0.0) {
            self.integrate(|g| (-g).exp())?
        } else {
            self.integrate(|g| -(-g).exp_m1())?
        };
        Some((FRAC_1_PI * (rest + integral)).min(1.0))
    }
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
/// for $0 < \alpha \le 2$ and $-1 \le \beta \le 1$. This is the $S_0$ parametrization of Nolan
/// [^Nolan]. In $S_1$, the default of `scipy.stats.levy_stable`, the density is $f(x - \beta
/// \tan(\pi \alpha / 2); \alpha, \beta)$ for $\alpha \ne 1$, and the same for $\alpha = 1$.
///
/// - Returns `Some(NaN)` if an argument is NaN, or $\alpha$ or $\beta$ is out of range
/// - Returns `None` if $\alpha < 0.01$ or $10^{100} < |x| < \infty$, or if the evaluation fails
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
/// where $f$ is [`levy_stable_pdf`], with the same parametrization, `Some(NaN)` and `None`.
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
/// where $F$ is [`levy_stable_cdf`], with the same parametrization, `Some(NaN)` and `None`.
///
/// # See also
///
/// - [`levy_stable_cdf`]: Cumulative distribution function
/// - [`levy_stable_pdf`]: Probability density function
#[must_use]
pub fn levy_stable_sf(x: f64, alpha: f64, beta: f64) -> Option<f64> {
    Stable::evaluate(x, alpha, beta, 0.5 - 0.5 * x.signum(), |s| s.sf())
}
