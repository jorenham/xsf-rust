//! Tricomi's `U(a, b, z)` for real `a`, `b` and complex `z`

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};
use core::ops::{Add, Mul};

use super::hyperg::{
    ComplexDd, FixedTarget, ID_ACCEPT, MAX_TERMS, Term, cchg_fixed, term_ratio_bound,
};
use crate::consts::{EPSILON_SQ, LN_EPSILON, SQRT_EPSILON};
use crate::ext::gamma_quot;
use crate::gammaln;
use crate::numpy::sinc;
use crate::utils::neg_if_odd;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::{gamma, psi, rgamma, rgamma_sum};
use crate::xsf::hyp2f1::{ScaledC64, cancellation, gamma_ratio, scaled_pow, sum_scaled_parts};
use crate::xsf::tools::Real;
use crate::xsf::{cexpm1, kahan_step};

/// The estimated relative error below which no further method is tried. A lower one gains only the
/// last digits, but runs the integral more often, which is up to 45 times slower.
const TOL: f64 = 128.0 * f64::EPSILON;

/// The error in ε of the factors of a sum: up to three gamma factors, about 3 ε each
const FACTOR_ERROR: f64 = 10.0;

/// The largest distance of `b` to an integer for `paired_series`, as `gamma_quot` supports
const PAIRED_MAX_OFFSET: f64 = 0.04;

/// A method that does not apply: no value, with an infinite error estimate
const FAILED: (C64, f64) = (C64::NAN, f64::INFINITY);

/// A method for `U(a, b, z)`, returning its value and estimated relative error
type Method = fn(f64, f64, C64) -> (C64, f64);

/// The arithmetic of a series: `C64`, or `ComplexDd` where its terms cancel
trait SeriesTerm: Term + Add<Output = Self> + Mul<Output = Self> + From<C64> + Into<C64> {
    type Real: Real + From<Dd>;
    /// `x self`
    fn scale(self, x: Self::Real) -> Self;
}

impl SeriesTerm for C64 {
    type Real = f64;
    fn scale(self, x: f64) -> Self {
        self * x
    }
}

impl SeriesTerm for ComplexDd {
    type Real = Dd;
    fn scale(self, x: Dd) -> Self {
        Self::scale(self, x)
    }
}

/// `U(a, b, z)` on the principal branch
pub(super) fn hypu_c64(a: f64, b: f64, z: C64) -> C64 {
    if !(a.is_finite() && b.is_finite()) || z.is_nan() {
        C64::NAN
    } else if z.is_real() && z.re >= 0.0 {
        c64(super::hypu_f64(a, b, z.re), z.im)
    } else if let Some(u) = polynomial(a, b, z) {
        u
    } else if is_negligible_b(a, b, z) {
        hypu_c64(a, 0.0, z)
    } else if b < 1.0 && z.powf(1.0 - b).norm() < f64::MIN_POSITIVE {
        small_z(a, b, z)
    } else if a.abs() < f64::MIN_POSITIVE / f64::EPSILON {
        small_a(a, b, z)
    } else {
        select(a, b, z)
    }
}

/// Whether the polynomial `U(a, b, z)` equals `U(a, 0, z)` to full precision, for a `b != 0` so
/// tiny that the terms of `M(a, b, z)`, about `1/b`, can overflow
fn is_negligible_b(a: f64, b: f64, z: C64) -> bool {
    b != 0.0
        && b.abs() < f64::MIN_POSITIVE / f64::EPSILON
        && b.abs() <= f64::EPSILON * z.norm()
        && super::hypu_poly_params(a, b).is_some()
}

/// `U(a, b, z) = (-1)^m (b)_m M(-m, b, z)` for an integer `-m <= 0` (DLMF 13.2.7), as `hypu_poly`,
/// if `hyp1f1` keeps half the digits
fn polynomial(a: f64, b: f64, z: C64) -> Option<C64> {
    let (n, c, reflected) = super::hypu_poly_params(a, b)?;
    let s = if reflected { z.powf(1.0 - b) } else { C64::ONE };
    s.norm().is_normal().then_some(())?;
    let (m, error) = super::hyp1f1_estimate(n, c, z);
    let u = s * m * neg_if_odd(n, crate::pow_rising(c, -n));
    (error <= SQRT_EPSILON * m.norm() && u.norm().is_normal()).then_some(u)
}

/// `polynomial` with factors that can overflow or underflow, and its estimated relative error
fn scaled_polynomial(a: f64, b: f64, z: C64) -> (C64, f64) {
    let Some((n, c, reflected)) = super::hypu_poly_params(a, b) else {
        return FAILED;
    };
    polynomial_sum(n, c, z).map_or(FAILED, |(m, error)| {
        let s = if reflected {
            power(z, 1.0 - b)
        } else {
            ScaledC64::ONE
        };
        let u = s * m * alternating_rising(c, -n);
        (u.to_c64(), error / m.norm() + FACTOR_ERROR * f64::EPSILON)
    })
}

/// `M(n, c, z)` for an integer `n <= 0` and its estimated error, in fixed point if `hyp1f1` loses
/// half the digits
fn polynomial_sum(n: f64, c: f64, z: C64) -> Option<(C64, f64)> {
    let target = FixedTarget::Fallback {
        previous_zero: false,
    };
    Some(super::hyp1f1_estimate(n, c, z))
        .filter(|(m, error)| *error <= SQRT_EPSILON * m.norm())
        .or_else(|| cchg_fixed(n, c, z, z.norm(), target).map(|m| (m, f64::EPSILON * m.norm())))
        .filter(|(m, _)| m.norm().is_normal())
}

/// `(-1)^n (x)_n = (1 - x - n)_n != 0` for an integer `n >= 0`
fn alternating_rising(x: f64, n: f64) -> ScaledC64 {
    let (x, end) = (Dd::new(x), Dd::new(x) + n);
    let mid = x + 0.5 * (n - 1.0);
    if n.powi(3) <= 24.0 * f64::EPSILON * mid.hi * mid.hi {
        // (x)_n = mid^n (1 - n (n^2 - 1) / (24 mid^2) + ...); Γ would lose digits for a huge x
        scaled_pow(-mid, 0.0, n)
    } else if end.hi > 0.0 {
        gamma_ratio([end], [x]) * neg_if_odd(n, 1.0)
    } else {
        gamma_ratio([1.0 - x], [1.0 - end])
    }
}

/// DLMF 13.2.42 (13.2.40 and 13.2.9 for an integer `b`) for `b < 1`, without the terms of order
/// `z^(1-b)`, where that underflows
fn small_z(a: f64, b: f64, z: C64) -> C64 {
    if super::hypu_poly_params(a, b).is_some() {
        scaled_polynomial(a, b, z).0
    } else {
        let a = Dd::new(a);
        let gammas = scaled_gamma(Dd::ONE - b) * scaled_rgamma(a - b + 1.0);
        finite_sum::<C64>(a, b, z).map_or(C64::NAN, |(sum, _)| (gammas * sum).to_c64())
    }
}

/// `U(a, b, z)` for a tiny `a`, where it is linear in `a`, from a larger one, as `1/a` can overflow
fn small_a(a: f64, b: f64, z: C64) -> C64 {
    let u = select(a / EPSILON_SQ, b, z);
    if u.is_finite() {
        C64::ONE + (u - 1.0) * EPSILON_SQ
    } else {
        select(a, b, z)
    }
}

/// `U(a, b, z)` by the method with the smallest estimated error, or NaN if that is above
/// `10^-ID_ACCEPT` as in `chgu`
fn select(a: f64, b: f64, z: C64) -> C64 {
    // Skip the series when its terms can reach e^|z| >= 1 / sqrt(ε) (DLMF 13.2.2).
    let methods: &[Method] = if z.norm() >= -0.5 * LN_EPSILON {
        &[nearby_polynomial, integral]
    } else if b.fract() == 0.0 {
        &[nearby_polynomial, paired_series::<C64>, paired_series::<ComplexDd>, integral]
    } else {
        &[
            nearby_polynomial,
            paired_series::<C64>,
            paired_series::<ComplexDd>,
            connection::<C64>,
            connection::<ComplexDd>,
            integral,
        ]
    };
    let accepted = 10f64.powi(-ID_ACCEPT);
    let mut best = asymptotic(a, b, z);
    for method in methods.iter().chain(&[scaled_polynomial as Method]) {
        // More digits don't change a result that overflows or underflows.
        let out_of_range =
            best.0 == C64::ZERO || best.0.re.is_infinite() && best.0.im.is_infinite();
        if best.1 <= if out_of_range { accepted } else { TOL } {
            break;
        }
        let next = method(a, b, z);
        if next.1 < best.1 {
            best = next;
        }
    }
    if best.1 <= accepted { best.0 } else { C64::NAN }
}

/// DLMF 13.7.3 to the term with the smallest error bound DLMF 13.7.5 relative to the sum, or to the
/// end if it terminates, and that bound plus the rounding error of the sum
fn asymptotic(a: f64, b: f64, z: C64) -> (C64, f64) {
    let Dd { hi: s, lo: e } = Dd::new(a) - b + 1.0;
    let terminates = super::hypu_poly_params(a, b).is_some();
    let rz = z.norm();
    // DLMF 13.7.6-13.7.9 for |z| >= 2r, i.e. outside the excluded region of DLMF Figure 13.7.1
    let r = (b - 2.0 * a).abs();
    let sigma = r / rz;
    if !(terminates || sigma <= 0.5) {
        return FAILED;
    }
    let r1 = z.re >= r;
    let r3 = z.re < 0.0 && z.im.abs() < r;
    let nu = if r3 {
        (0.5 + 0.5 * (1.0 - 4.0 * sigma * sigma).sqrt())
            .sqrt()
            .recip()
    } else {
        1.0
    };
    // C_n, with χ(n) <= sqrt(π (n + 1) / 2) by Wendel's inequality
    let c = |n: f64| {
        let chi = (FRAC_PI_2 * (n + 1.0)).sqrt();
        if r1 {
            1.0
        } else if r3 {
            (chi + sigma * nu * nu * n) * nu.powf(n)
        } else {
            chi
        }
    };
    let sig = nu * sigma;
    let alpha = 1.0 / (1.0 - sig);
    let rho = 0.5 * (2.0 * a * (a - b) + b).abs() + sig * (1.0 + 0.25 * sig) * alpha * alpha;
    let bound = 2.0 * alpha * (2.0 * alpha * rho * c(1.0) * nu / rz).exp();

    let w = -1.0 / z;
    let (mut sum, mut t, mut mass) = (C64::ONE, C64::ONE, 1.0);
    let mut best = FAILED;
    // The terms grow from n = |z| + |a| + |s| on, as their ratio is about (n - |a| - |s|) / |z|.
    let n_max = (rz + a.abs() + s.abs()).min(f64::from(MAX_TERMS));
    let mut n = 1.0;
    while n <= n_max + 1.0 {
        t = t * w * ((a + (n - 1.0)) * ((s + (n - 1.0)) + e) / n);
        let truncation = if t == C64::ZERO {
            0.0
        } else if terminates {
            f64::INFINITY
        } else {
            bound * c(n) * t.norm() / sum.norm()
        };
        let rounding = f64::EPSILON * mass / sum.norm();
        if truncation + rounding < best.1 {
            best = (sum, truncation + rounding);
        }
        if truncation <= rounding {
            break;
        }
        sum += t;
        mass += t.norm();
        n += 1.0;
    }
    ((power(z, -a) * best.0).to_c64(), best.1)
}

/// `U(m, b, z)` for the integer `m <= 0` within `TOL` of `a`, and the estimated relative change of
/// `U` from its factors `z^-a` for large `z` (DLMF 13.7.3) and `1/Γ(s)` with `s = a - b + 1 > 0`
/// (DLMF 13.2.42)
fn nearby_polynomial(a: f64, b: f64, z: C64) -> (C64, f64) {
    let (m, s) = (a.round(), a - b + 1.0);
    let offset = (a - m).abs();
    if offset <= TOL && s > 0.0 {
        let change = offset * (z.norm().max(1.0).ln() + psi(s).abs());
        let (v, error) = asymptotic(m, b, z);
        if error <= TOL {
            (v, error + change)
        } else {
            // the other sum for the polynomial, with the difference between the two as its error
            polynomial(m, b, z).map_or(FAILED, |u| (u, change + cancellation((u - v).norm(), u)))
        }
    } else {
        FAILED
    }
}

/// DLMF 13.2.42 for non-integer `b`, and its estimated relative error
fn connection<T: SeriesTerm>(a: f64, b: f64, z: C64) -> (C64, f64) {
    let (a, c) = (Dd::new(a), Dd::new(2.0) - b);
    let s = a - b + 1.0;
    let sine = PI / crate::sinpi(b);
    let z_pow = power(z, 1.0 - b);
    combine([
        (kummer::<T>(a, Dd::new(b), z), scaled_rgamma(Dd::new(b)) * scaled_rgamma(s) * sine),
        (kummer::<T>(s, c, z), z_pow * scaled_rgamma(c) * scaled_rgamma(a) * -sine),
    ])
}

/// `M(a, b, z)` and its error in ε, by DLMF 13.2.2, or for `Re z < 0` after DLMF 13.2.39
fn kummer<T: SeriesTerm>(a: Dd, b: Dd, z: C64) -> (C64, f64) {
    if z.re < 0.0 {
        let (sum, error) = kummer_sum::<T>(b - a, b, -z);
        let scale = z.exp();
        (scale * sum, scale.norm() * error)
    } else {
        kummer_sum::<T>(a, b, z)
    }
}

/// The sum of the products of a sum, given with its error in ε, and a factor, and its estimated
/// relative error
fn combine(parts: [((C64, f64), ScaledC64); 2]) -> (C64, f64) {
    let (u, error) = sum_scaled_parts(parts.map(|((sum, error), factor)| {
        let ScaledC64 { mantissa, exponent } = factor;
        let error = error + FACTOR_ERROR * sum.norm();
        (mantissa * sum, mantissa.norm() * error, exponent)
    }));
    (u.to_c64(), f64::EPSILON * cancellation(error, u.mantissa))
}

/// DLMF 13.2.2 and its error in ε
fn kummer_sum<T: SeriesTerm>(a: Dd, b: Dd, z: C64) -> (C64, f64) {
    let r = z.norm();
    let mut t = T::from(C64::ONE);
    let (mut sum, mut mass) = (t, 1.0);
    for k in 0..=MAX_TERMS {
        let k = f64::from(k);
        // the tail after the term t_k, whose ratios are at most q
        let tail = term_ratio_bound(a.hi, b.hi, r, k).map(|q| t.norm() * q / (1.0 - q));
        if tail.is_some_and(|tail| tail <= f64::EPSILON * sum.norm()) {
            return rounded(sum, mass);
        }
        t = (t * T::from(z)).scale(kummer_ratio::<T>(a, b, k));
        sum = sum + t;
        mass += t.norm();
        if !mass.is_finite() {
            break;
        }
    }
    FAILED
}

/// `(a + k) / ((b + k) (k + 1))`, the ratio of two successive coefficients of DLMF 13.2.2
fn kummer_ratio<T: SeriesTerm>(a: Dd, b: Dd, k: f64) -> T::Real {
    T::Real::from(a + k) / (T::Real::from(b + k) * T::Real::from_f64(k + 1.0))
}

/// The value of a sum and its error in ε, from the sum of the moduli of its terms
fn rounded<T: SeriesTerm>(sum: T, mass: f64) -> (C64, f64) {
    (sum.into(), sum.norm().max(T::EPS / f64::EPSILON * mass))
}

/// DLMF 13.2.42 with the terms that have a pole at an integer `b` paired, so that it has the limit
/// DLMF 13.2.9 there, and its estimated relative error
fn paired_series<T: SeriesTerm>(a: f64, b: f64, z: C64) -> (C64, f64) {
    // b = 1 + n + d, or b = 1 - n - d, where U(a, b, z) = z^(1 - b) U(s, 2 - b, z) (DLMF 13.2.40)
    let nearest = b.round();
    if (b - nearest).abs() > PAIRED_MAX_OFFSET {
        return FAILED;
    }
    let n = (nearest - 1.0).abs();
    let s = Dd::new(a) - b + 1.0;
    let z_pow = power(z, 1.0 - b);
    let (p, q, d, head_power, tail_power) = if nearest >= 1.0 {
        (Dd::new(a), s, b - nearest, z_pow, ScaledC64::ONE)
    } else {
        (s, Dd::new(a), nearest - b, ScaledC64::ONE, z_pow)
    };
    let (Some(head), Some(tail)) =
        (finite_sum::<T>(q, b.min(2.0 - b), z), paired_tail::<T>(p, n, d, z))
    else {
        return FAILED;
    };
    let head_factor = if n == 0.0 {
        C64::ZERO.into()
    } else {
        head_power * scaled_rgamma(p) * scaled_gamma(Dd::new(n) + d)
    };
    let tail_factor = tail_power
        * scaled_rgamma(q)
        * scaled_rgamma(Dd::new(n + 1.0) + d)
        * neg_if_odd(n, sinc(d).recip());
    combine([(head, head_factor), (tail, tail_factor)])
}

/// The terms of `M(a, c, z)` before the possible pole of `(c)_k` for `c < 1` (DLMF 13.2.2), and the
/// error of their sum in ε
fn finite_sum<T: SeriesTerm>(a: Dd, c: f64, z: C64) -> Option<(C64, f64)> {
    let n = 1.0 - c.round();
    // the ratios of the terms are at most 1/2
    let decreasing = 4.0 * (a.hi.abs() + n) * z.norm() <= n - 1.0;
    let (mut sum, mut mass, mut t) = (T::default(), 0.0, T::from(C64::ONE));
    let mut k = 0.0;
    while k < n && !(decreasing && t.norm() <= f64::EPSILON * sum.norm()) {
        if k > f64::from(MAX_TERMS) {
            return None;
        }
        sum = sum + t;
        mass += t.norm();
        t = (t * T::from(z)).scale(kummer_ratio::<T>(a, Dd::new(c), k));
        k += 1.0;
    }
    Some(rounded(sum, mass))
}

/// `sum_k (p)_k / (n + 1 + d)_k z^k / k! β_k` with
///
/// ```text
/// β_k = (g(k - d) / g(k) - 1) / d with g(s) = Γ(p + s) z^s / (Γ(1 + s) Γ(n + 1 + d + s))
///     = ψ(k + 1) + ψ(n + k + 1) - ψ(p + k) - ln z if d = 0
/// ```
///
/// (as `recip_log` for `hyp2f1`), and its error in ε if those of the parts are independent
fn paired_tail<T: SeriesTerm>(p: Dd, n: f64, d: f64, z: C64) -> Option<(C64, f64)> {
    let ln_z = z.ln();
    let power = if d.is_normal() {
        cexpm1(ln_z * -d) * d.recip()
    } else {
        -ln_z
    };
    // the product of the factors 1 + d q of g(-d) / g(0)
    let gammas = [(Dd::ONE - d, 1.0), (Dd::new(n + 1.0), 1.0), (p, -1.0)];
    let start = (power, power.norm());
    let (beta_0, error_0) = gammas
        .into_iter()
        .try_fold(start, |(beta, error), (v, sign)| {
            let (q, _) = gamma_quot(v, Dd::new(d * sign))?;
            let step = (beta * d + 1.0) * (sign * q);
            Some((beta + step, error.hypot(step.norm())))
        })?;
    let (one, real) = (T::from(C64::ONE), T::Real::from_f64);
    let (mut t, mut beta) = (one, T::from(beta_0));
    let (mut sum, mut sum_t, mut mass) = (beta, t, beta.norm());
    let rz = z.norm();
    let (mut k, mut settled) = (0.0, false);
    // This ends, as the terms converge within about 1,000 steps or overflow, which counts as small.
    loop {
        k += 1.0;
        let ratio = T::Real::from(p + (k - 1.0)) / ((real(n + k) + real(d)) * real(k));
        let step = (real(n + 2.0 * k) - real(1.0) / ratio) / ((real(k) - real(d)) * real(n + k));
        t = (t * T::from(z)).scale(ratio);
        beta = beta + (beta * d + one).scale(step);
        let term = t * beta;
        let size = term.norm();
        (sum, sum_t, mass) = (sum + term, sum_t + t, mass + size);
        // A single term can vanish where β does. Require two successive small terms.
        let small = !(size > f64::EPSILON * sum.norm());
        if k > rz && small && settled {
            // the derivative to β_0, as β_k d + 1 is proportional to β_0 d + 1
            let slope = (sum_t + sum * d).into() / (beta_0 * d + 1.0);
            let (value, error) = rounded(sum, mass);
            return Some((value, error.hypot(slope.norm() * error_0)));
        }
        settled = small;
    }
}

/// `z^p`, without the rounding error of a phase `p arg z`
fn power(z: C64, p: f64) -> ScaledC64 {
    let n = p.round();
    if n.abs() <= 64.0 {
        // the product is cheaper than `scaled_pow` for small n, and its errors nearly average out
        let whole = (0..n.abs() as u32).fold(C64::ONE, |t, _| t * z);
        let direct = if n < 0.0 { 1.0 / whole } else { whole } * z.powf(p - n);
        if whole.norm().is_normal() && direct.norm().is_normal() {
            return ScaledC64::from(direct).normalized();
        }
    }
    scaled_pow(Dd::new(z.re), z.im, p)
}

/// Up to this `|x|`, Γ(x) and 1/Γ(x) don't overflow or underflow, except at poles
const DIRECT_GAMMA_MAX: f64 = 170.0;

/// `1 / Γ(x)`
fn scaled_rgamma(x: Dd) -> ScaledC64 {
    if x.hi.abs() <= DIRECT_GAMMA_MAX {
        ScaledC64::from(c64(rgamma_sum(x.hi, x.lo), 0.0)).normalized()
    } else {
        gamma_ratio([], [x])
    }
}

/// `Γ(x)` for `x >= 1/2`
fn scaled_gamma(x: Dd) -> ScaledC64 {
    if x.hi <= DIRECT_GAMMA_MAX {
        // to first order in x.lo, with ψ(x) ~ ln(x)
        ScaledC64::from(c64(gamma(x.hi) * (1.0 + x.lo * x.hi.ln()), 0.0)).normalized()
    } else {
        gamma_ratio([x], [])
    }
}

/// DLMF 13.4.4 for `U(a + m)` and `U(a + m + 1)` with `a + m >= 1`, and the recurrence DLMF 13.3.7
/// back to `a`, after DLMF 13.2.40 for `b < 1`; with its estimated relative error
fn integral(a: f64, b: f64, z: C64) -> (C64, f64) {
    // The refinement budget: at most six halvings of the step of the double exponential rule, down
    // to 2^-7. Its error about squares per halving, from 1/2 at h = 1/2, so it is below ε by then.
    const LEVELS: u32 = 6;

    let (a, b, power) = if b < 1.0 {
        (a - b + 1.0, 2.0 - b, z.powf(1.0 - b))
    } else {
        (a, b, C64::ONE)
    };
    let m = (1.0 - a).ceil().max(0.0);
    if m > f64::from(MAX_TERMS) || !power.norm().is_normal() {
        return FAILED;
    }
    let a0 = a + m;
    // 1/Γ(a0) and |power|, in the exponent if they underflow, so that the sum doesn't
    let (g, power, ln_scale) = match (rgamma(a0), power.norm()) {
        (g, r) if g.is_normal() && (g * r).is_normal() => (g, power, 0.0),
        (_, r) => (1.0, power / r, r.ln() - gammaln(a0)),
    };
    // On the ray t = τ e^(iφ), the exponential decays at least like e^(-|z| τ cos(π/4)), and the
    // ray stays sin(π/4) away from the branch point t = -1.
    let theta = z.im.atan2(z.re);
    let phi = -theta.signum() * theta.abs().min(3.0 * FRAC_PI_4);
    let dir = C64::cis(phi);
    // the decay length σ of the exponential
    let ln_sigma = -(z * dir).re.ln();
    // τ = σ exp(u - e^-u). The integrand for U(a0 + 1) has an extra factor r = t / (1 + t).
    let k = b - a0 - 1.0;
    let add_node = |u: f64, s0: &mut Sum, s1: &mut Sum| {
        let e_u = (-u).exp();
        let ln_tau = ln_sigma + u - e_u;
        let t = dir * ln_tau.exp();
        let (zt, r) = (z * t, t / (t + 1.0));
        let x = c64(ln_tau, phi) * a0;
        let y = (t + 1.0).ln() * k;
        let v = (x - zt + y + ln_scale).exp() * (1.0 + e_u);
        // Relative variance from the exponent terms and the sensitivity of the exponent and ln r to
        // ln τ, with variance ε²/12 per rounding (uniform in ±ε/2).
        let slope = (r * k - zt + a0).l1_norm() + (1.0 - r).l1_norm();
        let node = (ln_sigma.abs() + u.abs() + e_u) * slope;
        let logs = x.norm_sqr() + zt.norm_sqr() + y.norm_sqr();
        let terms = logs + node * node + ln_scale * ln_scale;
        let var = f64::EPSILON * f64::EPSILON / 12.0 * terms;
        if m > 0.0 {
            s1.add(v * r, var);
        }
        s0.add(v, var)
    };
    let mut h = 0.5;
    let (mut s0, mut s1) = (Sum::default(), Sum::default());
    add_node(0.0, &mut s0, &mut s1);
    // Stop below ε times the largest term. A dip at |1 + t| < 1 can precede the large-τ peak of
    // τ^(b - 1) e^(-τ / σ), so walk up to at least ln(τ / σ) = ln(b - 1).
    let ln_peak = (b - 1.0).ln();
    let [lo, hi] = [-1.0, 1.0].map(|sign| {
        let mut u = 0.0;
        loop {
            u += sign * h;
            let size = add_node(u, &mut s0, &mut s1);
            let small = !(size > f64::EPSILON * s0.max);
            if small && (sign < 0.0 || !(u - (-u).exp() < ln_peak)) {
                break u;
            }
        }
    });
    (s0.prev, s1.prev) = (s0.value * h, s1.value * h);
    for _ in 0..LEVELS {
        h *= 0.5;
        let mut u = lo + h;
        while u < hi {
            add_node(u, &mut s0, &mut s1);
            u += 2.0 * h;
        }
        // Update both previous sums even when the first has yet to converge.
        if !(s0.converged(h) & (m == 0.0 || s1.converged(h))) {
            continue;
        }
        let g = g * h;
        if m == 0.0 {
            let error = s0.relative_error() + f64::EPSILON * ln_scale.abs();
            return (s0.value * (power * g), error);
        }
        // scaled, so that an overflow of U is an infinity and not a NaN from the recurrence
        let headroom = 2f64.powi(600);
        let g = g / headroom;
        let (mut u0, mut u1) = (s0.value * g, s1.value * (g / a0));
        // The recurrence propagates the relative errors of U(a + m) and U(a + m + 1) as it does the
        // parts x and y of U(a) that start from them, and the rounding error of each step, about ε
        // (|p u0| + |q u1|), as an estimated covariance (v0, v01, v1) of the errors of u0 and u1 in
        // units of (|u0| + |u1|)².
        let (mut x, mut y) = ([u0, C64::ZERO], [C64::ZERO, u1]);
        let (mut v0, mut v01, mut v1) = (0.0, C64::ZERO, 0.0);
        let mut c = a0;
        for _ in 0..m as u32 {
            // U(c - 1) = (2c - b + z) U(c) - c (c - b + 1) U(c + 1)
            let (p, q) = (z + (2.0 * c - b), c * (c - b + 1.0));
            let (pu, qu, n) = (p * u0, u1 * q, u0.norm() + u1.norm());
            (u0, u1) = (pu - qu, u0);
            x = [p * x[0] - x[1] * q, x[0]];
            y = [p * y[0] - y[1] * q, y[0]];
            let d = f64::EPSILON * (pu.norm() + qu.norm()) / n;
            let scale = (n / (u0.norm() + u1.norm())).powi(2);
            (v0, v01, v1) = (
                (p.norm_sqr() * v0 - 2.0 * q * (p * v01).re + q * q * v1 + d * d) * scale,
                (p * v0 - v01.conj() * q) * scale,
                v0 * scale,
            );
            c -= 1.0;
        }
        let e = x[0].norm() * s0.relative_error()
            + y[0].norm() * s1.relative_error()
            + v0.sqrt() * (u0.norm() + u1.norm());
        return (power * u0 * headroom, e / u0.norm());
    }
    FAILED
}

/// Compensated quadrature sum assuming independent relative rounding errors in the terms
#[derive(Default)]
struct Sum {
    value: C64,
    comp: C64,
    /// Σ |x|
    l1: f64,
    /// Σ v |x|, with the estimated variance v of the relative error of x
    sq: f64,
    /// max |x|
    max: f64,
    /// the rule `value h` with the last step h
    prev: C64,
    /// the change of the rule at the last halving of the step, divided by h
    change: f64,
}

impl Sum {
    /// Add a term and return its modulus for the range search.
    fn add(&mut self, x: C64, var: f64) -> f64 {
        kahan_step(&mut self.value, &mut self.comp, x);
        let n = x.norm();
        (self.l1, self.sq, self.max) = (self.l1 + n, self.sq + var * n, self.max.max(n));
        n
    }

    /// Whether the rule with the step h changed by at most the rounding error from the step 2h
    fn converged(&mut self, h: f64) -> bool {
        self.change = (self.value * h - self.prev).norm() / h;
        self.prev = self.value * h;
        !(self.change > self.rounding())
    }

    /// An estimate of the rounding error: that of the compensated sum, at most about ε Σ |x|
    /// (Higham 2002, section 4.3), plus the standard deviation sqrt(Σ v |x|²) of the errors of the
    /// terms, at most sqrt(max |x| Σ v |x|)
    fn rounding(&self) -> f64 {
        f64::EPSILON * self.l1 + self.max.sqrt() * self.sq.sqrt()
    }

    /// Relative quadrature error estimated from the rounding error and the last change
    fn relative_error(&self) -> f64 {
        (self.rounding() + self.change) / self.value.norm()
    }
}
