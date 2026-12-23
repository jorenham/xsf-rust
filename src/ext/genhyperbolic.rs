//! Generalized inverse Gaussian and generalized hyperbolic distributions

use super::hyp2f1_recur::ln_dd;
use super::nchypergeom_wallenius::exprel_minus_one;
use super::quadpack::quad_unimodal_capped;
use crate::utils::{mul_exp_dd, pow2};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::{erfc, erfcx};

/// Largest |p|, a, or b, as the rounding error of `Point::fall` is about 2^-104 times that
const MAX_PARAMETER: f64 = 1e20;
/// Smallest scale parameter, for which `MAX_OFFSET` is far enough
const MIN_SCALE: f64 = 1e-300;
/// Bound on |u|: e^(u/2) is finite, and the kernel vanishes before it, as α β >= `MIN_SCALE` / 2
const MAX_OFFSET: f64 = 1400.0;
/// Largest width of a piece of the integral
///
/// Beside a plateau, the kernel exp(-α^2 e^u) falls from 0.99 to 1e-16 over a width of 8 in u. The
/// 21 nodes in a piece of width 32 are at most 2.4 apart, so that the error estimate sees it.
const MAX_WIDTH: f64 = 32.0;
/// Largest `Point::fall` of a point where the kernel is above `f64::EPSILON` times its maximum
const MAX_FALL: f64 = 36.0;
/// Relative tolerance of each piece of the integral, with a true error far below it
const QUAD_TOLERANCE: f64 = 2e-14;

/// sqrt(x) for x > 0, also where the residual in `Dd::sqrt` would underflow
fn sqrt(x: Dd) -> Dd {
    if x.hi < pow2(-500) {
        x.mul_pwr2(pow2(600)).sqrt().mul_pwr2(pow2(-300))
    } else {
        x.sqrt()
    }
}

/// sqrt(x^2 + y^2) without over- or underflow of the squares
fn hypot(x: Dd, y: Dd) -> Dd {
    let scale = x.abs().hi.max(y.abs().hi);
    let (x, y) = (x / scale, y / scale);
    (x * x + y * y).sqrt() * scale
}

/// A point v on the axis of v^p exp(-(ψ v + χ / v) / 2)
#[derive(Clone, Copy)]
struct Point {
    /// α = sqrt(ψ v / 2)
    alpha: Dd,
    /// β = sqrt(χ / (2 v))
    beta: Dd,
}

impl Point {
    /// The mode in ln(v), where α^2 - β^2 = p, for k = sqrt(ψ χ) = 2 α β
    fn mode(p: f64, k: Dd) -> Self {
        let large = sqrt((hypot(Dd::new(p), k) + p.abs()) / 2.0);
        let small = k / (large * 2.0);
        let (alpha, beta) = if p < 0.0 {
            (small, large)
        } else {
            (large, small)
        };
        Self { alpha, beta }
    }

    /// ln(v / v0), where v0 is the mode, from the coordinate that can't underflow there
    fn offset(self, mode: Self) -> Dd {
        let ratio = if mode.alpha > mode.beta {
            self.alpha / mode.alpha
        } else {
            mode.beta / self.beta
        };
        ln_dd(ratio) * 2.0
    }

    /// The logarithm of the kernel at the mode, relative to that here, or NaN if it overflows
    fn fall(self, mode: Self, p: f64) -> Dd {
        let diff = |x: Dd, y: Dd| (x - y) * (x + y);
        diff(self.alpha, mode.alpha) + diff(self.beta, mode.beta) - self.offset(mode) * p
    }
}

/// v^p exp(-(ψ v + χ / v) / 2) relative to its value at a point v0, as a function of u = ln(v / v0)
struct Kernel {
    alpha: f64,
    beta: f64,
    /// α^2 - β^2 - p
    slope: f64,
    p: f64,
}

impl Kernel {
    fn new(origin: Point, p: f64) -> Self {
        let Point { alpha, beta } = origin;
        Self {
            alpha: alpha.hi,
            beta: beta.hi,
            slope: ((alpha - beta) * (alpha + beta) - p).hi,
            p,
        }
    }

    /// Minus the logarithm, α^2 (e^u - 1) + β^2 (e^-u - 1) - p u
    fn decay(&self, u: f64) -> f64 {
        let (alpha, beta) = (self.alpha, self.beta);
        if u.abs() < 0.25 {
            // The linear terms cancel near the mode.
            let rest = alpha * alpha * exprel_minus_one(u) - beta * beta * exprel_minus_one(-u);
            u * (self.slope + rest)
        } else {
            // α^2 can underflow where α^2 e^u does not.
            let half = (0.5 * u).exp();
            let (a, b) = (alpha * half, beta / half);
            (a * a - alpha * alpha) + (b * b - beta * beta) - self.p * u
        }
    }

    /// Three times the scale in u on which the logarithm changes by about 1, but at most 3
    ///
    /// The 21-point rule resolves a Gaussian on pieces of about three standard deviations.
    fn width(&self) -> f64 {
        3.0 / (1.0 + self.alpha.hypot(self.beta) + self.slope.abs())
    }

    fn integral(&self, a: f64, b: f64) -> f64 {
        integrate(|u| (-self.decay(u)).exp(), a, b, self.width())
    }
}

/// Integral of a function that is largest near 0 between a and b, which have 0 between them, in any
/// order
fn integrate(f: impl Fn(f64) -> f64, a: f64, b: f64, width: f64) -> f64 {
    quad_unimodal_capped(f, a, b, 0.0, width, MAX_WIDTH, QUAD_TOLERANCE)
}

/// exp(-x), and 0 if x is NaN from an overflow
fn exp_neg(x: Dd) -> f64 {
    if x.hi < 1e3 { mul_exp_dd(1.0, -x) } else { 0.0 }
}

/// The CDF and survival function, as the integrals on both sides of x over their sum
fn geninvgauss(x: f64, p: f64, b: f64) -> (f64, f64) {
    let mode = Point::mode(p, Dd::new(b));
    let (root_b, root_x) = (sqrt(Dd::new(b) / 2.0), sqrt(Dd::new(x)));
    let origin = Point {
        alpha: root_b * root_x,
        beta: root_b / root_x,
    };
    let offset = origin.offset(mode).hi.clamp(-MAX_OFFSET, MAX_OFFSET);
    let end = MAX_OFFSET.copysign(offset);
    let scale = exp_neg(origin.fall(mode, p));
    let tail = if scale > 0.0 {
        Kernel::new(origin, p).integral(0.0, end)
    } else {
        0.0
    };
    let rest = Kernel::new(mode, p).integral(-end, offset);
    let total = scale * tail + rest;
    let (tail, rest) = (scale * (tail / total), rest / total);
    if end > 0.0 {
        (rest, tail)
    } else {
        (tail, rest)
    }
}

/// [`geninvgauss`] with its limits, `None` for parameters that are too large or small to support
fn geninvgauss_checked(x: f64, p: f64, b: f64) -> Option<(f64, f64)> {
    if b <= 0.0 || [x, p, b].into_iter().any(f64::is_nan) {
        Some((f64::NAN, f64::NAN))
    } else if p.abs() > MAX_PARAMETER || !(MIN_SCALE..=MAX_PARAMETER).contains(&b) {
        None
    } else if x <= 0.0 {
        Some((0.0, 1.0))
    } else if x.is_infinite() {
        Some((1.0, 0.0))
    } else {
        Some(geninvgauss(x, p, b))
    }
}

/// X = b V + sqrt(V) Z, where Z is standard normal and ln(V) has the kernel with χ = 1 and ψ = γ^2,
/// for γ^2 = a^2 - b^2
///
/// P(X > x) is the mean of erfc(t) / 2, with t = (x / sqrt(v) - b sqrt(v)) / sqrt(2) at V = v.
struct Mixture {
    x: f64,
    p: f64,
    a: f64,
    b: f64,
    gamma: Dd,
    mode: Point,
}

impl Mixture {
    fn new(x: f64, p: f64, a: f64, b: f64) -> Self {
        let gamma = sqrt(Dd::new(a) - b) * sqrt(Dd::new(a) + b);
        let mode = Point::mode(p, gamma);
        Self {
            x,
            p,
            a,
            b,
            gamma,
            mode,
        }
    }

    fn sf(&self) -> f64 {
        let left = self.mode.beta.hi * self.x;
        if left.is_infinite() {
            // x is infinite, or V is concentrated far below x^2.
            0.5 - 0.5 * left.signum()
        } else {
            let (_, right) = self.terms(self.mode);
            let (scale, integral) = if left > right.hi {
                self.upper_tail()
            } else {
                self.body()
            };
            let norm = Kernel::new(self.mode, self.p).integral(-MAX_OFFSET, MAX_OFFSET);
            (scale * (0.5 * integral / norm)).min(1.0)
        }
    }

    /// The terms of t = x β - (b / γ) α
    fn terms(&self, at: Point) -> (Dd, Dd) {
        (at.beta * self.x, at.alpha * (self.b / self.gamma))
    }

    /// Integral of erfc(t) times the kernel relative to its mode, for t > 0 there, as two factors,
    /// the first of which can be tiny
    ///
    /// Times exp(-t^2) and up to a factor, it is the kernel with ψ = a^2 and χ = 1 + x^2, which has
    /// t > 0 at its mode too.
    fn upper_tail(&self) -> (f64, f64) {
        let root = hypot(Dd::ONE, Dd::new(self.x));
        let joint = Point::mode(self.p, root * self.a);
        let origin = Point {
            alpha: joint.alpha * (self.gamma / self.a),
            beta: joint.beta / root,
        };
        let (left, right) = self.terms(origin);
        let t0 = left - right;
        let scale = exp_neg(origin.fall(self.mode, self.p) + t0 * t0);
        if scale > 0.0 {
            let t = scaled_difference(left, right);
            let kernel = Kernel::new(origin, self.p);
            let joint = Kernel::new(joint, self.p);
            let integrand = |u: f64| match t(u) {
                t if t > 0.0 => erfcx(t) * (-joint.decay(u)).exp(),
                t => erfc(t) * (t0.hi * t0.hi - kernel.decay(u)).exp(),
            };
            (scale, integrate(integrand, -MAX_OFFSET, MAX_OFFSET, joint.width()))
        } else {
            (0.0, 0.0)
        }
    }

    /// Integral of erfc(t) times the kernel relative to its mode, for t <= 0 there, as two factors
    fn body(&self) -> (f64, f64) {
        // erfc(t) steps at v = x / b, which can be too narrow to find from the mode.
        let (root_x, root_b) = (sqrt(Dd::new(0.5 * self.x.abs())), sqrt(Dd::new(self.b.abs())));
        let step = Point {
            alpha: self.gamma * (root_x / root_b),
            beta: root_b / (root_x * 2.0),
        };
        let steps = self.b != 0.0
            && self.x * self.b.signum() > 0.0
            && step.fall(self.mode, self.p).hi < MAX_FALL;
        let origin = if steps { step } else { self.mode };
        let (left, right) = self.terms(origin);
        let t = scaled_difference(left, right);
        let kernel = Kernel::new(origin, self.p);
        let integrand = |u: f64| erfc(t(u)) * (-kernel.decay(u)).exp();
        let rate = if steps { left.hi.abs() } else { 0.0 };
        let width = kernel.width().min(1.5 / rate);
        let scale = exp_neg(origin.fall(self.mode, self.p));
        (scale, integrate(integrand, -MAX_OFFSET, MAX_OFFSET, width))
    }
}

/// x e^(-u/2) - y e^(u/2) as a function of u, without extra cancellation where x is close to y
fn scaled_difference(x: Dd, y: Dd) -> impl Fn(f64) -> f64 {
    let (diff, x, y) = ((x - y).hi, x.hi, y.hi);
    move |u| {
        let half = 0.5 * u;
        let root = half.exp();
        let two_sinh = if u.abs() < 0.25 {
            // The exponentials cancel.
            2.0 * half.sinh()
        } else {
            root - 1.0 / root
        };
        if y.abs() < x.abs() {
            diff / root - y * two_sinh
        } else {
            diff * root - x * two_sinh
        }
    }
}

/// Cumulative distribution function of the generalized inverse Gaussian distribution
///
/// Corresponds to the `cdf` of [`scipy.stats.geninvgauss`][geninvgauss] with `loc=0` and `scale=1`.
///
/// [geninvgauss]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.geninvgauss.html
///
/// # Definition
///
/// $$
/// F(x; p, b) = \frac{1}{2 K_p(b)} \int_0^x t^{p-1}
/// \exp\left(-\frac{b}{2} \left(t + \frac{1}{t}\right)\right) \dd t,
/// $$
///
/// where $b > 0$, and $K_p$ is the modified Bessel function of the second kind [^Jorgensen].
///
/// - $F(x; p, b) = 1 - F(1/x; -p, b)$, and $p = -1/2$ is the inverse Gaussian distribution
/// - 0 for $x \le 0$ and 1 for $x = \infty$
/// - Returns `Some(NaN)` if $b \le 0$ or any argument is NaN
/// - Returns `None` if $|p| > 10^{20}$, or if $b$ is not in $[10^{-300}, 10^{20}]$
/// - Less accurate if $|p|$ or $b$ is above about $10^{17}$
///
/// # See also
///
/// - [`geninvgauss_sf`]: Survival function
/// - [`geninvgauss_pdf`](crate::geninvgauss_pdf): Probability density function
///
/// [^Jorgensen]: Jørgensen, [Statistical Properties of the Generalized Inverse Gaussian
///     Distribution](https://doi.org/10.1007/978-1-4612-5698-4), 1982.
#[must_use]
pub fn geninvgauss_cdf(x: f64, p: f64, b: f64) -> Option<f64> {
    geninvgauss_checked(x, p, b).map(|(cdf, _)| cdf)
}

/// Survival function of the generalized inverse Gaussian distribution
///
/// Corresponds to the `sf` of [`scipy.stats.geninvgauss`][geninvgauss] with `loc=0` and `scale=1`.
///
/// [geninvgauss]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.geninvgauss.html
///
/// # Definition
///
/// $$ 1 - F(x; p, b) = F(1/x; -p, b) $$
///
/// where $F$ is [`geninvgauss_cdf`].
///
/// - Returns `Some(NaN)` and `None` as [`geninvgauss_cdf`] does
///
/// # See also
///
/// - [`geninvgauss_cdf`]: Cumulative distribution function
/// - [`geninvgauss_pdf`](crate::geninvgauss_pdf): Probability density function
#[must_use]
pub fn geninvgauss_sf(x: f64, p: f64, b: f64) -> Option<f64> {
    geninvgauss_checked(x, p, b).map(|(_, sf)| sf)
}

/// Cumulative distribution function of the generalized hyperbolic distribution
///
/// Corresponds to the `cdf` of [`scipy.stats.genhyperbolic`][genhyperbolic] with `loc=0` and
/// `scale=1`.
///
/// [genhyperbolic]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.genhyperbolic.html
///
/// # Definition
///
/// $$ F(x; p, a, b) = \int_{-\infty}^x f(t; p, a, b) \dd t $$
///
/// where $f$ is [`genhyperbolic_pdf`](crate::genhyperbolic_pdf), and $|b| < a$ [^Barndorff].
///
/// - $F(x; p, a, b) = 1 - F(-x; p, a, -b)$, and $p = -1/2$ is the normal-inverse Gaussian
///   distribution
/// - Returns `Some(NaN)` if $|b| \ge a$ or any argument is NaN
/// - Returns `None` if $|p|$ or $a$ is above $10^{20}$, or if $\sqrt{a^2 - b^2} < 10^{-300}$
/// - Less accurate if $|p|$ or $a$ is above about $10^{17}$
///
/// # See also
///
/// - [`genhyperbolic_sf`]: Survival function
/// - [`genhyperbolic_pdf`](crate::genhyperbolic_pdf): Probability density function
///
/// [^Barndorff]: Barndorff-Nielsen, [Exponentially decreasing distributions for the logarithm of
///     particle size](https://doi.org/10.1098/rspa.1977.0041), 1977.
#[must_use]
pub fn genhyperbolic_cdf(x: f64, p: f64, a: f64, b: f64) -> Option<f64> {
    genhyperbolic_sf(-x, p, a, -b)
}

/// Survival function of the generalized hyperbolic distribution
///
/// Corresponds to the `sf` of [`scipy.stats.genhyperbolic`][genhyperbolic] with `loc=0` and
/// `scale=1`.
///
/// [genhyperbolic]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.genhyperbolic.html
///
/// # Definition
///
/// $$ 1 - F(x; p, a, b) = F(-x; p, a, -b) $$
///
/// where $F$ is [`genhyperbolic_cdf`].
///
/// - Returns `Some(NaN)` and `None` as [`genhyperbolic_cdf`] does
///
/// # See also
///
/// - [`genhyperbolic_cdf`]: Cumulative distribution function
/// - [`genhyperbolic_pdf`](crate::genhyperbolic_pdf): Probability density function
#[must_use]
pub fn genhyperbolic_sf(x: f64, p: f64, a: f64, b: f64) -> Option<f64> {
    if b.abs() >= a || [x, p, a, b].into_iter().any(f64::is_nan) {
        Some(f64::NAN)
    } else {
        let mixture = Mixture::new(x, p, a, b);
        (p.abs().max(a) <= MAX_PARAMETER && mixture.gamma.hi >= MIN_SCALE).then(|| mixture.sf())
    }
}
