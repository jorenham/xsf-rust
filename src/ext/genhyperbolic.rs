//! Generalized inverse Gaussian and generalized hyperbolic distributions

use super::hyp2f1_recur::ln_dd;
use super::nchypergeom_wallenius::exprel_minus_one;
use super::quadpack::{REL_ROUNDOFF_FLOOR, quad_unimodal};
use crate::utils::mul_exp_dd;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::{erfc, erfcx};

/// Largest |p|, a, or b, far below where the rounding errors of [`Point::scale`] show
const MAX_PARAMETER: f64 = 1e15;
/// Smallest b or sqrt(a^2 - b^2), as the pieces of the integral can miss the ends of a longer
/// plateau of the kernel, which is about 2 ln(2 / b) wide
const MIN_SCALE: f64 = 1e-30;
/// Largest b |x| or a |x|, beyond which the supported parameters leave no mass
const MAX_PRODUCT: f64 = 1e40;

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
        let p2 = Dd::new(p) * p;
        let large = (((p2 + k * k).sqrt() + p.abs()) / 2.0).sqrt();
        let small = k / (large * 2.0);
        let (alpha, beta) = if p < 0.0 {
            (small, large)
        } else {
            (large, small)
        };
        Self { alpha, beta }
    }

    /// ln(v / v0), where v0 is the mode
    fn offset(self, mode: Self) -> Dd {
        ln_dd(self.alpha / mode.alpha) * 2.0
    }

    /// The kernel here, relative to that at the mode, times exp(-shift)
    fn scale(self, mode: Self, p: f64, shift: Dd) -> f64 {
        let diff = |x: Dd, y: Dd| (x - y) * (x + y);
        let fall = diff(self.alpha, mode.alpha) + diff(self.beta, mode.beta);
        // Far below underflow, the low part of the exponent can make this -0.
        mul_exp_dd(1.0, self.offset(mode) * p - fall - shift).abs()
    }
}

/// v^p exp(-(ψ v + χ / v) / 2) relative to its value at a point v0, as a function of u = ln(v / v0)
struct Kernel {
    /// α^2
    a: f64,
    /// β^2
    b: f64,
    /// α^2 - β^2 - p
    slope: f64,
    p: f64,
}

impl Kernel {
    fn new(Point { alpha, beta }: Point, p: f64) -> Self {
        Self {
            a: alpha.hi * alpha.hi,
            b: beta.hi * beta.hi,
            slope: ((alpha - beta) * (alpha + beta) - p).hi,
            p,
        }
    }

    /// Minus the logarithm, α^2 (e^u - 1) + β^2 (e^-u - 1) - p u
    fn decay(&self, u: f64) -> f64 {
        if u.abs() < 0.25 {
            // The linear terms cancel near the mode.
            u * (self.slope + self.a * exprel_minus_one(u) - self.b * exprel_minus_one(-u))
        } else {
            let e = u.exp();
            (e - 1.0) * (self.a - self.b / e) - self.p * u
        }
    }

    /// Integral of a function of u that is about as wide as the kernel, from `start` to `end`
    fn integrate(&self, f: impl Fn(f64) -> f64, start: f64, end: f64) -> f64 {
        // The 21-point rule resolves a Gaussian on pieces of about three standard deviations.
        let width = 3.0 / (1.0 + (self.a + self.b).sqrt() + self.slope.abs());
        quad_unimodal(f, start, end, 0.0, width, 2.0 * REL_ROUNDOFF_FLOOR)
    }

    fn integral(&self, start: f64, end: f64) -> f64 {
        self.integrate(|u| (-self.decay(u)).exp(), start, end)
    }
}

/// Whether the parameters are neither too large nor too small to support
fn supported(p: f64, scale: f64, largest: f64) -> bool {
    p.abs().max(largest) <= MAX_PARAMETER && scale >= MIN_SCALE
}

/// The CDF and survival function, as the integrals on both sides of x over their sum
fn geninvgauss(x: f64, p: f64, b: f64) -> Option<(f64, f64)> {
    if b <= 0.0 || [x, p, b].into_iter().any(f64::is_nan) {
        return Some((f64::NAN, f64::NAN));
    } else if !supported(p, b, b) {
        return None;
    }
    let mode = Point::mode(p, Dd::new(b));
    let root_b = (Dd::new(b) / 2.0).sqrt();
    let root_x = Dd::new(x.clamp(b / MAX_PRODUCT, MAX_PRODUCT / b)).sqrt();
    let origin = Point {
        alpha: root_b * root_x,
        beta: root_b / root_x,
    };
    let offset = origin.offset(mode).hi;
    let end = f64::INFINITY.copysign(offset);
    let tail = Kernel::new(origin, p).integral(0.0, end);
    let rest = Kernel::new(mode, p).integral(-end, offset);
    let scale = origin.scale(mode, p, Dd::ZERO);
    let total = scale * tail + rest;
    let (tail, rest) = (scale * (tail / total), rest / total);
    Some(if end > 0.0 {
        (rest, tail)
    } else {
        (tail, rest)
    })
}

/// The CDF and survival function of X = b V + sqrt(V) Z, where Z is standard normal and ln(V) has
/// the kernel with χ = 1 and ψ = γ^2 = a^2 - b^2
///
/// P(X > x) is the mean of erfc(t) / 2, with t = (x / sqrt(v) - b sqrt(v)) / sqrt(2) at V = v.
fn genhyperbolic(x: f64, p: f64, a: f64, b: f64) -> Option<(f64, f64)> {
    if b.abs() >= a || [x, p, a, b].into_iter().any(f64::is_nan) {
        return Some((f64::NAN, f64::NAN));
    }
    let gamma = (Dd::new(a) - b).sqrt() * (Dd::new(a) + b).sqrt();
    if !supported(p, gamma.hi, a) {
        return None;
    }
    let mode = Point::mode(p, gamma);
    let x = x.clamp(-MAX_PRODUCT / a, MAX_PRODUCT / a);
    let sign = (mode.beta * x - mode.alpha * (b / gamma)).hi.signum();
    let tail = upper_tail(sign * x, p, a, sign * b, gamma, mode);
    // The tail is not very close to 1, as t >= 0 at the mode.
    Some(if sign > 0.0 {
        (1.0 - tail, tail)
    } else {
        (tail, 1.0 - tail)
    })
}

/// P(X > x) for t >= 0 at the mode of the kernel
///
/// Times exp(-t^2) and up to a factor, the kernel is that with ψ = a^2 and χ = 1 + x^2, whose mode
/// also has t >= 0.
fn upper_tail(x: f64, p: f64, a: f64, b: f64, gamma: Dd, mode: Point) -> f64 {
    let root = (Dd::new(x) * x + 1.0).sqrt();
    let joint = Point::mode(p, root * a);
    let origin = Point {
        alpha: joint.alpha * (gamma / a),
        beta: joint.beta / root,
    };
    let (left, right) = (origin.beta * x, joint.alpha * (Dd::new(b) / a));
    let t0 = left - right;
    let t = scaled_difference(left, right);
    let (kernel, joint) = (Kernel::new(origin, p), Kernel::new(joint, p));
    let integrand = |u: f64| match t(u) {
        t if t > 0.0 => erfcx(t) * (-joint.decay(u)).exp(),
        t => erfc(t) * (t0.hi * t0.hi - kernel.decay(u)).exp(),
    };
    let integral = joint.integrate(integrand, f64::NEG_INFINITY, f64::INFINITY);
    let norm = Kernel::new(mode, p).integral(f64::NEG_INFINITY, f64::INFINITY);
    origin.scale(mode, p, t0 * t0) * (0.5 * integral / norm)
}

/// x e^(-u/2) - y e^(u/2) as a function of u, without extra cancellation where x is close to y
fn scaled_difference(x: Dd, y: Dd) -> impl Fn(f64) -> f64 {
    let (sum, diff, x, y) = ((x + y).hi, (x - y).hi, x.hi, y.hi);
    move |u| {
        let half = 0.5 * u;
        if u.abs() < 0.25 {
            diff * half.cosh() - sum * half.sinh()
        } else {
            let root = half.exp();
            x / root - y * root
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
/// - Returns `None` if $|p| > 10^{15}$, or if $b$ is not in $[10^{-30}, 10^{15}]$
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
    geninvgauss(x, p, b).map(|(cdf, _)| cdf)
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
    geninvgauss(x, p, b).map(|(_, sf)| sf)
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
/// - Returns `None` if $|p|$ or $a$ is above $10^{15}$, or if $\sqrt{a^2 - b^2} < 10^{-30}$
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
    genhyperbolic(x, p, a, b).map(|(cdf, _)| cdf)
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
    genhyperbolic(x, p, a, b).map(|(_, sf)| sf)
}
