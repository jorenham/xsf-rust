//! Tricomi's `U(a, b, z)` for real `a`, `b` and complex `z`

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use super::hyperg::{ID_ACCEPT, MAX_TERMS, term_ratio_bound};
use crate::utils::EGAMMA;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::two_sum;
use crate::xsf::cephes::rgamma_sum;
use crate::xsf::kahan_step;
use crate::{digamma, gamma, rgamma};

/// The estimated relative error below which no further method is tried, as the final products and
/// powers add a few ε each
const TOL: f64 = 16.0 * f64::EPSILON;

/// A method that does not apply: no value, with an infinite error estimate
const FAILED: (C64, f64) = (C64::NAN, f64::INFINITY);

/// A method for `U(a, b, z)`, returning its value and estimated relative error
type Method = fn(f64, f64, C64) -> (C64, f64);

/// `U(a, b, z)` on the principal branch
pub(super) fn hypu_c64(a: f64, b: f64, z: C64) -> C64 {
    if !(a.is_finite() && b.is_finite()) || z.is_nan() {
        C64::NAN
    } else if z.im == 0.0 && z.re >= 0.0 {
        c64(super::hypu_f64(a, b, z.re), z.im)
    } else if let Some(u) = polynomial(a, b, z) {
        u
    } else if b < 1.0 {
        // DLMF 13.2.40, after which 1 - b, 2 - b and b - 1 are exact
        let p = z.powf(1.0 - b);
        if p.norm() < f64::MIN_POSITIVE {
            small_z(a, b, z)
        } else {
            p * select(a - b + 1.0, 2.0 - b, z)
        }
    } else {
        select(a, b, z)
    }
}

/// `U(a, b, z) = (-1)^m (b)_m M(-m, b, z)` for an integer `-m <= 0` (DLMF 13.2.7), as `hypu_poly`
fn polynomial(a: f64, b: f64, z: C64) -> Option<C64> {
    let (n, c, reflected) = super::hypu_poly_params(a, b)?;
    let s = if reflected { z.powf(1.0 - b) } else { C64::ONE };
    let u = s * super::hyp1f1_c64(n, c, z) * (crate::cospi(n) * crate::pow_rising(c, -n));
    (s.norm().is_normal() && u.norm().is_normal()).then_some(u)
}

/// DLMF 13.2.42 (13.2.40 and 13.2.9 for an integer `b`) for `b < 1`, without the terms of order
/// `z^(1-b)`, where that underflows
fn small_z(a: f64, b: f64, z: C64) -> C64 {
    let (mut sum, mut t, mut k) = (C64::ONE, C64::ONE, 1.0);
    while k < 1.0 - b && t.norm() > f64::EPSILON * sum.norm() {
        t = t * z * ((a + (k - 1.0)) / ((b + (k - 1.0)) * k));
        sum += t;
        k += 1.0;
    }
    sum * (gamma(1.0 - b) * rgamma_sum(a, 1.0 - b))
}

/// `U(a, b, z)` for `b >= 1` by the method with the smallest estimated error, or NaN if that is
/// above `10^-ID_ACCEPT` as in `chgu`
fn select(a: f64, b: f64, z: C64) -> C64 {
    let series = if b == b.round() {
        integer_b
    } else {
        connection
    };
    // The terms of the series reach about e^|z| (DLMF 13.2.2), so where that exceeds 1 / sqrt(ε),
    // only the integral is tried.
    let methods: &[Method] = if z.norm() < -0.5 * f64::EPSILON.ln() {
        &[series, integral]
    } else {
        &[integral]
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
    // a - b + 1 = s + e exactly
    let (s, e) = two_sum(a, 1.0 - b);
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

/// DLMF 13.2.42 for non-integer `b > 1`, and its estimated relative error from the moduli of the
/// terms of both series
fn connection(a: f64, b: f64, z: C64) -> (C64, f64) {
    let s = a - b + 1.0;
    let (c1, c2) = (rgamma(b) * rgamma_sum(a, 1.0 - b), rgamma(2.0 - b) * rgamma(a));
    let p = z.powf(1.0 - b);
    let u = super::hyp1f1_c64(a, b, z) * c1 - p * super::hyp1f1_c64(s, 2.0 - b, z) * c2;
    let mass = hyp1f1_mass(a, b, z) * c1.abs() + p.norm() * hyp1f1_mass(s, 2.0 - b, z) * c2.abs();
    (u * (PI / crate::sinpi(b)), f64::EPSILON * mass / u.norm())
}

/// An estimate of the cancellation in `cchg` for `M(a, b, z)`: the sum of the moduli of the terms
/// of DLMF 13.2.2, or of `e^z M(b - a, b, -z)` (DLMF 13.2.39) for `Re z < 0`
fn hyp1f1_mass(a: f64, b: f64, z: C64) -> f64 {
    let (a, scale) = if z.re < 0.0 {
        (b - a, z.re.exp())
    } else {
        (a, 1.0)
    };
    let r = z.norm();
    let (mut sum, mut t, mut k) = (1.0, 1.0, 0.0);
    while k <= f64::from(MAX_TERMS) {
        // the tail after the term t_k, whose ratios are at most q
        if let Some(q) = term_ratio_bound(a, b, r, k) {
            let tail = t * q / (1.0 - q);
            if tail <= f64::EPSILON * sum {
                return scale * (sum + tail);
            }
        }
        t *= ((a + k) / (b + k)).abs() * r / (k + 1.0);
        sum += t;
        k += 1.0;
    }
    f64::INFINITY
}

/// DLMF 13.2.9 for an integer `b >= 1`, and its estimated relative error from the cancellation of
/// the terms
fn integer_b(a: f64, b: f64, z: C64) -> (C64, f64) {
    let n = b - 1.0;
    if n > f64::from(MAX_TERMS) {
        return FAILED;
    }
    let ln_z = z.ln();
    let rz = z.norm();
    let mut psi = digamma(a) + EGAMMA - digamma(n + 1.0);
    let mut t = C64::ONE;
    let mut sum = ln_z + psi;
    let mut mass = sum.norm();
    let mut k = 1.0;
    let mut settled = false;
    loop {
        t = t * z * ((a + (k - 1.0)) / ((n + k) * k));
        psi += 1.0 / (a + (k - 1.0)) - 1.0 / k - 1.0 / (n + k);
        let term = t * (ln_z + psi);
        sum += term;
        mass += term.norm();
        // One term vanishes where ln z + ψ does, which changes by about 1/k per term, so the sum
        // has converged after two successive small terms.
        let small = !(term.norm() > f64::EPSILON * sum.norm());
        if k > rz && small && settled || k > f64::from(MAX_TERMS) {
            break;
        }
        settled = small;
        k += 1.0;
    }
    // (-1)^(n + 1) / (n! Γ(a - n))
    let c = rgamma_sum(a, -n) * rgamma(n + 1.0) * if n % 2.0 == 0.0 { -1.0 } else { 1.0 };
    // sum_{k=1}^n (k - 1)! (1 - a + k)_(n - k) / (n - k)! z^-k, by Horner from k = n
    let w = 1.0 / z;
    let (mut poly, mut poly_mass, mut ck) = (C64::ZERO, 0.0, gamma(n));
    let mut k = n;
    while k >= 1.0 {
        poly = (poly + ck) * w;
        poly_mass = (poly_mass + ck.abs()) * w.norm();
        if k > 1.0 {
            ck *= (k - a) / ((k - 1.0) * (n - k + 1.0));
        }
        k -= 1.0;
    }
    let g = rgamma(a);
    let u = sum * c + poly * g;
    (u, f64::EPSILON * (mass * c.abs() + poly_mass * g.abs()) / u.norm())
}

/// DLMF 13.4.4 for `U(a + m)` and `U(a + m + 1)` with `a + m >= 1`, and the recurrence DLMF 13.3.7
/// back to `a`; with its estimated relative error
fn integral(a: f64, b: f64, z: C64) -> (C64, f64) {
    // The refinement budget: at most six halvings of the step of the double exponential rule, down
    // to 2^-7. Its error about squares per halving, from 1/2 at h = 1/2, so it is below ε by then.
    const LEVELS: u32 = 6;

    let m = (1.0 - a).ceil().max(0.0);
    if m > f64::from(MAX_TERMS) {
        return FAILED;
    }
    let a0 = a + m;
    // On the ray t = τ e^(iφ), the exponential decays at least like e^(-|z| τ cos(π/4)), and the
    // ray stays sin(π/4) away from the branch point t = -1.
    let theta = z.im.atan2(z.re);
    let phi = -theta.signum() * theta.abs().min(3.0 * FRAC_PI_4);
    let dir = C64::cis(phi);
    // the decay length σ of the exponential
    let ln_sigma = -(z * dir).re.ln();
    // With τ = σ exp(u - e^-u), the integrand t^(a - 1) e^(-z t) (1 + t)^(b - a - 1) dt/du, its
    // part r = t / (1 + t) for U(a + 1), and an estimate of the variance of their relative rounding
    // error, with ε²/12 for one rounding, uniform in ±ε/2: from the terms of the exponent, and from
    // ln τ times the derivatives in ln τ of the exponent and of ln r
    let k = b - a0 - 1.0;
    let f = |u: f64| {
        let e_u = (-u).exp();
        let ln_tau = ln_sigma + u - e_u;
        let t = dir * ln_tau.exp();
        let (ln_t, zt, ln_1t, r) = (c64(ln_tau, phi), z * t, (t + 1.0).ln(), t / (t + 1.0));
        let v = (ln_t * a0 - zt + ln_1t * k).exp() * (1.0 + e_u);
        let slope = (r * k - zt + a0).l1_norm() + (1.0 - r).l1_norm();
        let node = (ln_sigma.abs() + u.abs() + e_u) * slope;
        let terms = (ln_t * a0).norm_sqr() + zt.norm_sqr() + (ln_1t * k).norm_sqr() + node * node;
        let var = f64::EPSILON * f64::EPSILON / 12.0 * terms;
        (v, v * r, var)
    };
    let mut h = 0.5;
    let (v, w, var) = f(0.0);
    let (mut s0, mut s1) = (Sum::default(), Sum::default());
    s0.add(v, var);
    s1.add(w, var);
    // The range of u: outward until the terms are below ε of the largest. For large τ, the modulus
    // is about τ^(b - 1) e^(-τ / σ), largest at τ = (b - 1) σ, and it can dip before that, where
    // |1 + t| < 1, so the upward walk passes ln(τ / σ) = u - e^-u = ln(b - 1).
    let ln_peak = (b - 1.0).ln();
    let mut range = [0.0; 2];
    for (end, sign) in range.iter_mut().zip([-1.0, 1.0]) {
        let mut u = 0.0;
        loop {
            u += sign * h;
            let (v, w, var) = f(u);
            s0.add(v, var);
            s1.add(w, var);
            let small = !(v.norm() > f64::EPSILON * s0.max);
            if small && (sign < 0.0 || !(u - (-u).exp() < ln_peak)) {
                break;
            }
        }
        *end = u;
    }
    (s0.prev, s1.prev) = (s0.value * h, s1.value * h);
    for _ in 0..LEVELS {
        h *= 0.5;
        let mut u = range[0] + h;
        while u < range[1] {
            let (v, w, var) = f(u);
            s0.add(v, var);
            s1.add(w, var);
            u += 2.0 * h;
        }
        // U(a + m + 1) is only needed for m > 0
        if !(s0.converged(h) & (m == 0.0 || s1.converged(h))) {
            continue;
        }
        let g = rgamma(a0) * h;
        if !g.is_normal() {
            return FAILED;
        }
        if m == 0.0 {
            return (s0.value * g, s0.error() / s0.value.norm());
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
        let e = x[0].norm() * (s0.error() / s0.value.norm())
            + y[0].norm() * (s1.error() / s1.value.norm())
            + v0.sqrt() * (u0.norm() + u1.norm());
        return (u0, e / u0.norm());
    }
    FAILED
}

/// A compensated sum of terms whose relative rounding errors are taken as independent, for
/// `integral`
#[derive(Clone, Copy, Default)]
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
    fn add(&mut self, x: C64, var: f64) {
        kahan_step(&mut self.value, &mut self.comp, x);
        let n = x.norm();
        (self.l1, self.sq, self.max) = (self.l1 + n, self.sq + var * n, self.max.max(n));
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

    /// The rounding error plus the last change as an estimate of the quadrature error
    fn error(&self) -> f64 {
        self.rounding() + self.change
    }
}
