//! Tricomi's `U(a, b, z)` for real `a`, `b` and complex `z`

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use super::hyperg::{ID_ACCEPT, MAX_TERMS, term_ratio_bound};
use crate::consts::LN_EPSILON;
use crate::ext::gamma_quot;
use crate::gammaln;
use crate::numpy::sinc;
use crate::utils::neg_if_odd;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::{gamma, rgamma, rgamma_sum};
use crate::xsf::hyp2f1::{ScaledC64, cancellation, gamma_ratio, scaled_pow, sum_scaled_parts};
use crate::xsf::{cexpm1, kahan_step};

/// The estimated relative error below which no further method is tried, as the final products and
/// powers add a few ε each
const TOL: f64 = 16.0 * f64::EPSILON;

/// The largest distance of `b` to an integer for `paired_series`, as `gamma_quot` supports
const PAIRED_MAX_OFFSET: f64 = 0.04;

/// A method that does not apply: no value, with an infinite error estimate
const FAILED: (C64, f64) = (C64::NAN, f64::INFINITY);

/// A method for `U(a, b, z)`, returning its value and estimated relative error
type Method = fn(f64, f64, C64) -> (C64, f64);

/// `U(a, b, z)` on the principal branch
pub(super) fn hypu_c64(a: f64, b: f64, z: C64) -> C64 {
    if !(a.is_finite() && b.is_finite()) || z.is_nan() {
        C64::NAN
    } else if z.is_real() && z.re >= 0.0 {
        c64(super::hypu_f64(a, b, z.re), z.im)
    } else if let Some(u) = polynomial(a, b, z) {
        u
    } else if b < 1.0 && z.powf(1.0 - b).norm() < f64::MIN_POSITIVE {
        small_z(a, b, z)
    } else {
        select(a, b, z)
    }
}

/// `U(a, b, z) = (-1)^m (b)_m M(-m, b, z)` for an integer `-m <= 0` (DLMF 13.2.7), as `hypu_poly`
fn polynomial(a: f64, b: f64, z: C64) -> Option<C64> {
    let (n, c, reflected) = super::hypu_poly_params(a, b)?;
    let s = if reflected { z.powf(1.0 - b) } else { C64::ONE };
    let u = s * super::hyp1f1_c64(n, c, z) * neg_if_odd(n, crate::pow_rising(c, -n));
    (s.norm().is_normal() && u.norm().is_normal()).then_some(u)
}

/// DLMF 13.2.42 (13.2.40 and 13.2.9 for an integer `b`) for `b < 1`, without the terms of order
/// `z^(1-b)`, where that underflows
fn small_z(a: f64, b: f64, z: C64) -> C64 {
    let a = Dd::new(a);
    let gammas = scaled_gamma(Dd::ONE - b) * scaled_rgamma(a - b + 1.0);
    finite_sum(a, b, z).map_or(C64::NAN, |(sum, _)| (gammas * sum).to_c64())
}

/// `U(a, b, z)` by the method with the smallest estimated error, or NaN if that is above
/// `10^-ID_ACCEPT` as in `chgu`
fn select(a: f64, b: f64, z: C64) -> C64 {
    // Skip the series when its terms can reach e^|z| >= 1 / sqrt(ε) (DLMF 13.2.2).
    let methods: &[Method] = if z.norm() >= -0.5 * LN_EPSILON {
        &[integral]
    } else {
        &[series, integral]
    };
    let mut best = asymptotic(a, b, z);
    for method in methods {
        if best.1 <= TOL {
            break;
        }
        let next = method(a, b, z);
        if next.1 < best.1 {
            best = next;
        }
    }
    if best.1 <= 10f64.powi(-ID_ACCEPT) {
        best.0
    } else {
        C64::NAN
    }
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
    (z.powf(-a) * best.0, best.1)
}

/// DLMF 13.2.42, with its terms paired if `b` is so close to an integer that they cancel
fn series(a: f64, b: f64, z: C64) -> (C64, f64) {
    let offset = (b - b.round()).abs();
    if offset > PAIRED_MAX_OFFSET {
        return connection(a, b, z);
    }
    let paired = paired_series(a, b, z);
    // The unpaired terms lose about 1 / offset, i.e. here all digits.
    if paired.1 <= TOL || offset < f64::EPSILON {
        return paired;
    }
    // `cchg` is often more accurate than estimated, so only pair if that avoids a cancellation.
    let unpaired = connection(a, b, z);
    if PAIRED_MAX_OFFSET * unpaired.1 <= paired.1 {
        unpaired
    } else {
        paired
    }
}

/// DLMF 13.2.42 for non-integer `b`, and its estimated relative error from the moduli of the terms
/// of both series
fn connection(a: f64, b: f64, z: C64) -> (C64, f64) {
    let (a, c) = (Dd::new(a), Dd::new(2.0) - b);
    let s = a - b + 1.0;
    let sine = PI / crate::sinpi(b);
    let z_pow = power(z, 1.0 - b);
    combine([
        (kummer(a, Dd::new(b), z), scaled_rgamma(Dd::new(b)) * scaled_rgamma(s) * sine),
        (kummer(s, c, z), z_pow * scaled_rgamma(c) * scaled_rgamma(a) * -sine),
    ])
}

/// `M(a, b, z)`, and its error in ε, estimated from the terms of DLMF 13.2.2, or for `Re z < 0` of
/// `e^z M(b - a, b, -z)` (DLMF 13.2.39)
fn kummer(a: Dd, b: Dd, z: C64) -> (C64, f64) {
    let (p, scale) = if z.re < 0.0 {
        (b - a, z.exp())
    } else {
        (a, C64::ONE)
    };
    // `cchg` would round b - a.hi again
    let value = if z.re < 0.0 && a.lo != 0.0 {
        scale * super::hyp1f1_c64(p.hi, b.hi, -z)
    } else {
        super::hyp1f1_c64(a.hi, b.hi, z)
    };
    let mass = scale.norm() * hyp1f1_mass(p, b.hi, z.norm());
    (value, mass)
}

/// The sum of the parts `factor sum`, each with the sum of the moduli of its terms, and its
/// estimated relative error
fn combine(parts: [((C64, f64), ScaledC64); 2]) -> (C64, f64) {
    let (u, mass) = sum_scaled_parts(parts.map(|((sum, mass), factor)| {
        let ScaledC64 { mantissa, exponent } = factor;
        (mantissa * sum, mantissa.norm() * mass, exponent)
    }));
    (u.to_c64(), f64::EPSILON * cancellation(mass, u.mantissa))
}

/// The sum of the moduli of the terms of `M(a, b, z)` for `|z| = r` (DLMF 13.2.2), and of their
/// errors in ε from leaving out `a.lo`
fn hyp1f1_mass(a: Dd, b: f64, r: f64) -> f64 {
    let (mut sum, mut t, mut error) = (1.0, 1.0, 0.0);
    for k in 0..=MAX_TERMS {
        let k = f64::from(k);
        // the tail after the term t_k, whose ratios are at most q
        if let Some(q) = term_ratio_bound(a.hi, b, r, k) {
            let tail = (t + error) * q / (1.0 - q);
            if tail <= f64::EPSILON * sum {
                return sum + tail;
            }
        }
        let (ak, ratio) = ((a.hi + k).abs(), r / ((b + k).abs() * (k + 1.0)));
        error = (error * ak + t * (a.lo.abs() / f64::EPSILON)) * ratio;
        t *= ak * ratio;
        sum += t + error;
        if !sum.is_finite() {
            break;
        }
    }
    f64::INFINITY
}

/// DLMF 13.2.42 with the terms that have a pole at an integer `b` paired, so that it has the limit
/// DLMF 13.2.9 there, and its estimated relative error from the moduli of the terms
fn paired_series(a: f64, b: f64, z: C64) -> (C64, f64) {
    // b = 1 + n + d, or b = 1 - n - d, where U(a, b, z) = z^(1 - b) U(s, 2 - b, z) (DLMF 13.2.40)
    let nearest = b.round();
    let n = (nearest - 1.0).abs();
    let s = Dd::new(a) - b + 1.0;
    let z_pow = power(z, 1.0 - b);
    let (p, q, d, head_power, tail_power) = if nearest >= 1.0 {
        (Dd::new(a), s, b - nearest, z_pow, ScaledC64::ONE)
    } else {
        (s, Dd::new(a), nearest - b, ScaledC64::ONE, z_pow)
    };
    let (Some(head), Some(tail)) = (finite_sum(q, b.min(2.0 - b), z), paired_tail(p, n, d, z))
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
/// sum of their moduli
fn finite_sum(a: Dd, c: f64, z: C64) -> Option<(C64, f64)> {
    let n = 1.0 - c.round();
    // the ratios of the terms are at most 1/2
    let decreasing = 4.0 * (a.hi.abs() + n) * z.norm() <= n - 1.0;
    let (mut sum, mut mass, mut t) = (C64::ZERO, 0.0, C64::ONE);
    let mut k = 0.0;
    while k < n && !(decreasing && t.norm() <= f64::EPSILON * sum.norm()) {
        if k > f64::from(MAX_TERMS) {
            return None;
        }
        sum += t;
        mass += t.norm();
        t = t * z * (((a.hi + k) + a.lo) / ((c + k) * (k + 1.0)));
        k += 1.0;
    }
    Some((sum, mass))
}

/// `sum_k (p)_k / (n + 1 + d)_k z^k / k! β_k` with
///
/// ```text
/// β_k = (g(k - d) / g(k) - 1) / d with g(s) = Γ(p + s) z^s / (Γ(1 + s) Γ(n + 1 + d + s))
///     = ψ(k + 1) + ψ(n + k + 1) - ψ(p + k) - ln z if d = 0
/// ```
///
/// and the sum of the moduli of its terms (as `recip_log` for `hyp2f1`)
fn paired_tail(p: Dd, n: f64, d: f64, z: C64) -> Option<(C64, f64)> {
    let ln_z = z.ln();
    let power = if d.is_normal() {
        cexpm1(ln_z * -d) * d.recip()
    } else {
        -ln_z
    };
    // the product of the factors 1 + d q of g(-d) / g(0)
    let gammas = [(Dd::ONE - d, 1.0), (Dd::new(n + 1.0), 1.0), (p, -1.0)];
    let mut beta = gammas.into_iter().try_fold(power, |beta, (v, sign)| {
        let (q, _) = gamma_quot(v, Dd::new(d * sign))?;
        Some(beta + (beta * d + 1.0) * (sign * q))
    })?;
    let rz = z.norm();
    let mut t = C64::ONE;
    let mut sum = beta;
    let mut mass = sum.norm();
    let mut settled = false;
    for k in 1..=MAX_TERMS + 1 {
        let k = f64::from(k);
        let (pk, ck) = ((p.hi + (k - 1.0)) + p.lo, n + k + d);
        t = t * z * (pk / (ck * k));
        beta += (beta * d + 1.0) * (((n + 2.0 * k) - k * ck / pk) / ((k - d) * (n + k)));
        let term = t * beta;
        sum += term;
        let size = term.norm();
        mass += size;
        // A single term can vanish where β does. Require two successive small terms.
        let small = !(size > f64::EPSILON * sum.norm());
        if k > rz && small && settled {
            break;
        }
        settled = small;
    }
    Some((sum, mass))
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

/// The largest integer where 1/Γ(x) is a normal number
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
    // 1/Γ(a0), in the exponent if it underflows
    let (g, ln_gamma) = match rgamma(a0) {
        g if g.is_normal() => (g, 0.0),
        _ => (1.0, gammaln(a0)),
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
        let v = (x - zt + y - ln_gamma).exp() * (1.0 + e_u);
        // Relative variance from the exponent terms and the sensitivity of the exponent and ln r to
        // ln τ, with variance ε²/12 per rounding (uniform in ±ε/2).
        let slope = (r * k - zt + a0).l1_norm() + (1.0 - r).l1_norm();
        let node = (ln_sigma.abs() + u.abs() + e_u) * slope;
        let logs = x.norm_sqr() + zt.norm_sqr() + y.norm_sqr();
        let terms = logs + node * node + ln_gamma * ln_gamma;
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
            let error = s0.relative_error() + f64::EPSILON * ln_gamma;
            return (s0.value * (power * g), error);
        }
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
        return (power * u0, e / u0.norm());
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
