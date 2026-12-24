//! Tricomi's `U(a, b, z)` for real `a`, `b` and complex `z`, an extension of `xsf::hypu`

use core::f64::consts::{FRAC_PI_2, PI};

use super::hyperg::{LOG2_SCALE, MAX_TERMS, SCALE, term_ratio_bound};
use crate::consts::{EGAMMA, LN_EPSILON};
use crate::gammaln;
use crate::utils::neg_if_odd;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64};
use crate::xsf::cephes::{gamma, rgamma, rgamma_sum};
use crate::xsf::digamma_plain;
use crate::xsf::hyp2f1::{ScaledC64, gamma_ratio, scaled_pow, sum_scaled_parts};

/// The estimated relative error below which no further method is tried, as the final products and
/// powers add a few ε each
const TOL: f64 = 16.0 * f64::EPSILON;

/// The largest estimated relative error of a result that isn't NaN
const MAX_ERROR: f64 = 1e-10;

/// A value and its estimated relative error
type Estimate = (ScaledC64, f64);

/// `U(a, b, z)` on the principal branch
pub(super) fn hypu_c64(a: f64, b: f64, z: C64) -> C64 {
    if !(a.is_finite() && b.is_finite()) || z.is_nan() {
        C64::NAN
    } else if z.is_real() && z.re >= 0.0 {
        c64(super::hypu_f64(a, b, z.re), z.im)
    } else if let Some(u) = polynomial(a, b, z) {
        u
    } else {
        let (u, error) = hypu_scaled(a, b, z);
        if error <= MAX_ERROR {
            u.to_c64()
        } else {
            C64::NAN
        }
    }
}

/// `U(a, b, z) = (-1)^m (b)_m M(-m, b, z)` for an integer `-m <= 0` (DLMF 13.2.7), as `hypu_poly`
fn polynomial(a: f64, b: f64, z: C64) -> Option<C64> {
    let (n, c, reflected) = super::hypu_poly_params(a, b)?;
    let s = if reflected {
        power(z, 1.0 - b).to_c64()
    } else {
        C64::ONE
    };
    let u = s * super::hyp1f1_c64(n, c, z) * neg_if_odd(n, crate::pow_rising(c, -n));
    (s.norm().is_normal() && u.norm().is_normal()).then_some(u)
}

/// `U(a, b, z)`, also beyond the range of `f64`
fn hypu_scaled(a: f64, b: f64, z: C64) -> Estimate {
    let (a, c) = (Dd::new(a), Dd::new(a) - b + 1.0);
    let u = asymptotic(a.hi, c, b, z);
    if u.1 <= TOL {
        return u;
    }
    let v = if b <= 1.0 {
        convergent(a, c, b, z)
    } else {
        // DLMF 13.2.40
        times(power(z, 1.0 - b), convergent(c, a, 2.0 - b, z))
    };
    better(u, v)
}

/// `U(a, b, z)` for `b <= 1` and `c = a - b + 1`
fn convergent(a: Dd, c: Dd, b: f64, z: C64) -> Estimate {
    let mut best = failed();
    for method in [first_series, series, continued] {
        best = better(best, method(a, c, b, z));
        if best.1 <= TOL {
            return best;
        }
    }
    // (17 continuations, so only for those that lost three digits)
    if best.1 > 1e-13 {
        better(best, near_polynomial(a, c, b, z))
    } else {
        best
    }
}

/// The value with the smaller estimated error
fn better(u: Estimate, v: Estimate) -> Estimate {
    if v.1 < u.1 { v } else { u }
}

/// A method that does not apply: no value, with an infinite error estimate
fn failed() -> Estimate {
    (C64::NAN.into(), f64::INFINITY)
}

fn times(factor: ScaledC64, (u, error): Estimate) -> Estimate {
    (factor * u, error)
}

fn add(terms: [Estimate; 2]) -> Estimate {
    let (sum, error) = sum_scaled_parts(terms.map(|(u, error)| {
        let ScaledC64 { mantissa, exponent } = u.normalized();
        (mantissa, error * mantissa.norm(), exponent)
    }));
    (sum, error / sum.mantissa.norm())
}

/// `z^p`
fn power(z: C64, p: f64) -> ScaledC64 {
    scaled_pow(Dd::new(z.re), z.im, p)
}

/// `1 / Γ(x)`
fn scaled_rgamma(x: Dd) -> ScaledC64 {
    if x.hi.abs() <= 170.0 {
        ScaledC64::from(c64(rgamma_sum(x.hi, x.lo), 0.0)).normalized()
    } else {
        gamma_ratio([], [x])
    }
}

/// DLMF 13.7.3 to the term with the smallest error bound DLMF 13.7.5 relative to the sum, or to the
/// end if it terminates, and that bound plus the rounding error of the sum
fn asymptotic(a: f64, c: Dd, b: f64, z: C64) -> (ScaledC64, f64) {
    let Dd { hi: s, lo: e } = c;
    let terminates = super::hypu_poly_params(a, b).is_some();
    let rz = z.norm();
    // DLMF 13.7.6-13.7.9 for |z| >= 2r, i.e. outside the excluded region of DLMF Figure 13.7.1
    let r = (b - 2.0 * a).abs();
    let sigma = r / rz;
    if !(terminates || sigma <= 0.5) {
        return failed();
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
    let mut best = (C64::NAN, f64::INFINITY);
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
    (power(z, -a) * best.0, best.1)
}

/// The first term of DLMF 13.2.42 for `b <= 1`, with the terms before the possible pole of `(b)_k`
/// of `M(a, b, z)`, or of its transform DLMF 13.2.39. The others are of order `z^(1-b)`, and
/// included in the estimated error.
fn first_series(a: Dd, c: Dd, b: f64, z: C64) -> Estimate {
    let (n, r) = (1.0 - b, z.norm());
    // a bound of the second term of DLMF 13.2.42 relative to Γ(1 - b) / Γ(c), but for the factors
    // of sin(πb), and with 1 / Γ(a) for a < 1/2 by DLMF 5.5.3
    let ln_rgamma = if a.hi < 0.5 {
        gammaln(1.0 - a.hi)
    } else {
        -gammaln(a.hi)
    };
    let growth = r * (c.hi.abs() / (n + 1.0)).max(1.0);
    let ln_rest = n * r.ln() + gammaln(c.hi) + ln_rgamma - gammaln(n) - gammaln(n + 1.0) + growth;
    let rest = ln_rest.exp() * (1.0 + r.ln().abs());
    // the terms are about ((p / b) w)^k / k!
    let d = 1.0 - c;
    let (p, w, scale) = if d.hi.abs() < a.hi.abs() {
        (d, -z, z.exp())
    } else {
        (a, z, C64::ONE)
    };
    // From a ratio of 1/4 next to the pole, the terms at least halve.
    let halve = (p.hi.abs() + n) * r <= 0.25 * n;
    if !(rest <= MAX_ERROR && (halve || n <= f64::from(MAX_TERMS))) {
        return failed();
    }
    let (mut sum, mut mass, mut t, mut k) = (C64::ZERO, 0.0, C64::ONE, 0.0);
    while k < n.round() && !(halve && t.norm() <= f64::EPSILON * sum.norm()) {
        sum += t;
        mass += t.norm();
        t = t * w * ((p + k).hi / ((b + k) * (k + 1.0)));
        k += 1.0;
    }
    let error = (f64::EPSILON * scale.norm() * mass + rest) / (scale * sum).norm();
    let gammas = gamma_ratio([Dd::ONE - b], []) * scaled_rgamma(c);
    (gammas * (scale * sum), error)
}

/// `U(a, b, z)` by both series at 0
fn series(a: Dd, c: Dd, b: f64, z: C64) -> Estimate {
    if b < -f64::from(MAX_TERMS) {
        failed()
    } else if b.fract() == 0.0 {
        times(power(z, 1.0 - b), integer_b(c, a, 2.0 - b, z))
    } else {
        connection(a, c, b, z)
    }
}

/// DLMF 13.2.42 for non-integer `b`
fn connection(a: Dd, c: Dd, b: f64, z: C64) -> Estimate {
    let scale = PI / crate::sinpi(b);
    let gammas = scaled_rgamma(Dd::new(b)) * scaled_rgamma(c) * scale;
    let first = times(gammas, kummer(a, b, 1.0 - c, z));
    let gammas = scaled_rgamma(Dd::new(2.0) - b) * scaled_rgamma(a) * -scale;
    let second = times(power(z, 1.0 - b) * gammas, kummer(c, 2.0 - b, 1.0 - a, z));
    add([first, second])
}

/// `M(a, b, z)` by DLMF 13.2.2, or for `Re z < 0` by `e^z M(d, b, -z)` with `d = b - a` (DLMF
/// 13.2.39)
fn kummer(a: Dd, b: f64, d: Dd, z: C64) -> Estimate {
    let (p, w, scale) = if z.re < 0.0 {
        (d, -z, z.exp())
    } else {
        (a, z, C64::ONE)
    };
    let r = z.norm();
    let (mut sum, mut mass, mut t, mut k) = (C64::ONE, 1.0, C64::ONE, 0.0);
    // until the tail after the term t_k, whose ratios are at most q, is negligible
    while term_ratio_bound(p.hi, b, r, k)
        .is_none_or(|q| t.norm() * q > f64::EPSILON * (1.0 - q) * sum.norm())
    {
        t = t * w * ((p + k).hi / ((b + k) * (k + 1.0)));
        sum += t;
        mass += t.norm();
        k += 1.0;
    }
    let m = scale * sum;
    (m.into(), f64::EPSILON * scale.norm() * mass / m.norm())
}

/// DLMF 13.2.9 for an integer `b >= 1`
fn integer_b(a: Dd, c: Dd, b: f64, z: C64) -> Estimate {
    let [ga, gc] = [a, c].map(scaled_rgamma);
    let a = a.hi;
    let n = b - 1.0;
    if n > f64::from(MAX_TERMS) {
        return failed();
    }
    let ln_z = z.ln();
    let rz = z.norm();
    let mut psi = digamma_plain(a) + EGAMMA - digamma_plain(b);
    let mut t = C64::ONE;
    let mut sum = ln_z + psi;
    let mut mass = sum.norm();
    let mut settled = false;
    for k in 1..=MAX_TERMS + 1 {
        let k = f64::from(k);
        t = t * z * ((a + (k - 1.0)) / ((n + k) * k));
        psi += 1.0 / (a + (k - 1.0)) - 1.0 / k - 1.0 / (n + k);
        let term = t * (ln_z + psi);
        sum += term;
        let size = term.norm();
        mass += size;
        // A single term can vanish where ln z + ψ does. Require two successive small terms.
        let small = !(size > f64::EPSILON * sum.norm());
        if k > rz && small && settled {
            break;
        }
        settled = small;
    }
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
    let estimate = |sum: C64, mass: f64| (sum.into(), f64::EPSILON * mass / sum.norm());
    add([
        times(gc * neg_if_odd(b, rgamma(b)), estimate(sum, mass)),
        times(ga, estimate(poly, poly_mass)),
    ])
}

/// `U(a, b, z)` for `b <= 1` and `c = a - b + 1` next to an integer `-n <= 0`, by interpolation in
/// `c` between the polynomial `z^(b-1) U` at `-n` and `U` around it, where `continued` is accurate
fn near_polynomial(a: Dd, c: Dd, b: f64, z: C64) -> Estimate {
    // the nodes of degree 16 in [-1/2, 1/2]
    const NODES: usize = 16;
    let node = |k: usize| 0.5 * (PI * (k as f64 + 0.5) / NODES as f64).cos();
    let n = -c.hi.round();
    let offset = (c + n).hi;
    // Farther from -n, `continued` loses less than three digits.
    if !(n >= 0.0 && offset.abs() <= 1e-3) {
        return failed();
    }
    // the Lagrange polynomial of the node x at the offset, without the factor of the node 0
    let weight = |x: f64| {
        let others = (0..NODES).map(node).filter(|&y| y != x);
        others.map(|y| (offset - y) / (x - y)).product::<f64>()
    };
    let rising = neg_if_odd(n, crate::pow_rising(2.0 - b, n));
    let polynomial = power(z, 1.0 - b) * (super::hyp1f1_c64(-n, 2.0 - b, z) * rising);
    let start = (polynomial * weight(0.0), f64::EPSILON);
    (0..NODES).map(node).fold(start, |sum, x| {
        let u = continued(a + (x - offset), Dd::new(x) - n, b, z);
        add([sum, times(ScaledC64::ONE * (weight(x) * offset / x), u)])
    })
}

/// `U(a, b, z)` for `b <= 1` by Taylor steps from the positive real axis, along which `U` does not
/// become much smaller than the other solutions
fn continued(a: Dd, c: Dd, b: f64, z: C64) -> Estimate {
    let (a, c) = (a.hi, c.hi);
    // The modulus of the turning point next to 0, a zero of (z + 1 - b)² + 4az. Inside it, U can
    // become smaller on the arc from the axis to z, but not on the way inward.
    let (turning, outer) = if a > 0.0 {
        (0.0, 0.0)
    } else if c > 0.0 {
        (1.0 - b, 1.0 - b)
    } else {
        (((-a).sqrt() - (-c).sqrt()).powi(2), 1.0 - b)
    };
    let r = z.norm();
    let start = r.max(outer).max(1.0);
    // about the numbers of recurrence steps, Taylor steps, and oscillations
    if (-a).max(start - b).max((a.abs() * start).sqrt()) > f64::from(MAX_TERMS) {
        return failed();
    }
    let mut u = Solution::on_axis(a, c, b, start);
    u.continue_to(c64(turning.max(r).min(start), 0.0));
    u.continue_to(z);
    let u_scaled = ScaledC64 {
        mantissa: u.u,
        exponent: u.exponent,
    };
    (u_scaled, u.errors[0].max(u.errors[1]) / u.u.norm())
}

/// `-x U'(a, b, x) / U(a, b, x)` for `a, c > 0` by backward recurrence in `a`, where `U` is the
/// minimal solution (DLMF 13.3.22 and 13.3.25)
fn log_derivative(a: f64, c: f64, x: f64) -> f64 {
    // The other solutions decrease by exp(-4 (sqrt((a + n) x) - sqrt(a x))) = ε.
    let d = -0.25 * LN_EPSILON / x.sqrt();
    let n = (d * (d + 2.0 * a.max(c).sqrt())).ceil() as u32;
    // the fixed point of the recurrence
    let (t, p) = (x + (c - a), 4.0 * x * (a + f64::from(n)));
    let start = 0.5 * p / (t + (t * t + p).sqrt());
    (0..n).rev().map(f64::from).fold(start, |v, k| {
        let v = x + v;
        (a + k) * v / (c + k + v)
    })
}

/// `M(a, b, x)` and `x M'(a, b, x)` for `a, b, x > 0`, divided by `2^e`, and `e`
fn kummer_on_axis(a: f64, b: f64, x: f64) -> (f64, f64, f64) {
    let (mut t, mut sum, mut derivative, mut k, mut e) = (1.0, 1.0, 0.0, 0.0, 0.0);
    loop {
        let q = (a + k) * x / ((b + k) * (k + 1.0));
        k += 1.0;
        t *= q;
        sum += t;
        derivative += k * t;
        if q < 0.5 && k * t <= f64::EPSILON * derivative {
            return (sum, derivative, e);
        }
        if derivative > SCALE {
            (t, sum, derivative, e) =
                (t / SCALE, sum / SCALE, derivative / SCALE, e + f64::from(LOG2_SCALE));
        }
    }
}

/// `U(a, b, z)` and `z U'(a, b, z)`, divided by `2^exponent`
struct Solution {
    a: f64,
    b: f64,
    z: C64,
    u: C64,
    du: C64,
    exponent: f64,
    /// `sqrt((z + 1 - b)² + 4az)`, the difference of the exponents `λ` of the solutions `z^λ`
    root: C64,
    /// the larger `|λ|`
    scale: f64,
    /// the errors that grow as each of these
    errors: [f64; 2],
}

impl Solution {
    /// For `x > 0`, from `U(a + m)` with `a + m >= 1` and the Wronskian DLMF 13.2.35, and the
    /// recurrence DLMF 13.3.22 and 13.3.25 back to `a`
    fn on_axis(a: f64, c: f64, b: f64, x: f64) -> Self {
        let m = (1.0 - a).ceil().max(0.0);
        let (n, c0) = (1.0 - b, c + m);
        let v = log_derivative(a + m, c0, x);
        let (y, dy, e) = kummer_on_axis(c0, 1.0 + n, x);
        let gammas = gamma_ratio([Dd::ONE + n], [Dd::new(c0)]);
        let u = gammas * ScaledC64::exp(Dd::new(x)) / ((n + v) * y + dy);
        let mut s = Self {
            a,
            b,
            z: c64(x, 0.0),
            u: u.mantissa,
            du: u.mantissa * -v,
            exponent: u.exponent - e,
            root: C64::ONE,
            scale: 1.0,
            errors: [0.0; 2],
        };
        for j in (0..m as u32).rev().map(f64::from) {
            let t = s.u * x - s.du;
            (s.u, s.du) = (s.u * (c + j) + t, t * -(a + j));
            s.normalize(s.u.norm() + s.du.norm());
        }
        s.update_exponents();
        s.errors = [f64::EPSILON * s.size(); 2];
        s
    }

    fn update_exponents(&mut self) {
        let w = self.z + (1.0 - self.b);
        let root = (w * w + self.z * (4.0 * self.a)).sqrt();
        let same_branch = (root * self.root.conj()).re >= 0.0;
        self.root = if same_branch { root } else { -root };
        self.scale = 0.5 * (w + root).norm().max((w - root).norm());
    }

    fn size(&self) -> f64 {
        self.u.norm() + self.du.norm() / self.scale
    }

    fn normalize(&mut self, size: f64) {
        let e = frexp_f64(size).1;
        let s = 2f64.powi(-e);
        self.u *= s;
        self.du *= s;
        self.errors = self.errors.map(|x| x * s);
        self.exponent += f64::from(e);
    }

    /// Along the straight line in `ln z`
    fn continue_to(&mut self, target: C64) {
        while self.z != target {
            let distance = (target / self.z).ln();
            // half the radius of convergence, and changes of the solutions by up to e²
            let steps = (distance.norm() * (0.5 * self.scale).max(2.0)).ceil();
            let d = distance / steps;
            let next = if steps <= 1.0 {
                target
            } else {
                self.z * d.exp()
            };
            self.step(next, d);
        }
    }

    /// To `next = z e^d`
    fn step(&mut self, next: C64, d: C64) {
        let (z, root) = (self.z, self.root);
        self.taylor(next - z);
        self.z = next;
        self.update_exponents();
        // the growth of both solutions, from the mean exponents
        let (mean, split) = ((z + next) * 0.5 + (1.0 - self.b), (root + self.root) * 0.5);
        let growth = [mean + split, mean - split].map(|l| (0.5 * (l * d).re).exp());
        let size = self.size();
        self.errors = [0, 1].map(|i| self.errors[i] * growth[i] + f64::EPSILON * size);
        self.normalize(size);
    }

    /// The Taylor series of `U` and `z U'` at `z + h`, from the differential equation DLMF 13.2.1
    fn taylor(&mut self, h: C64) {
        let r = h / self.z;
        let (p, q) = (r * (self.z - self.b), r * h);
        let (mut t0, mut t1) = (self.u, r * self.du);
        let (mut sum, mut derivative, mut k) = (t0 + t1, t1, 0.0);
        while !((k + 1.0) * (t0.l1_norm() + t1.l1_norm())
            <= 0.25 * f64::EPSILON * (sum.l1_norm() + derivative.l1_norm()))
        {
            let t2 = ((p - r * k) * t1 + q * t0 * ((self.a + k) / (k + 1.0))) * (1.0 / (k + 2.0));
            sum += t2;
            derivative += t2 * (k + 2.0);
            (t0, t1) = (t1, t2);
            k += 1.0;
        }
        (self.u, self.du) = (sum, derivative * ((self.z + h) / h));
    }
}
