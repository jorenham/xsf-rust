//! Tricomi's `U(a, b, z)` for real `a`, `b` and complex `z`, an extension of `xsf::hypu`

use core::f64::consts::{FRAC_PI_2, PI};
use core::ops::Add;

use super::hyperg::{CCHG_DD_ROUNDOFF, ComplexDd, LOG2_SCALE, SCALE, term_ratio_bound};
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

/// The largest number of terms, recurrence steps or Taylor steps
const MAX_STEPS: f64 = 1e4;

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
    if best.1 > MAX_ERROR {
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

/// DLMF 13.7.3, in double-double if it cancels
fn asymptotic(a: f64, c: Dd, b: f64, z: C64) -> Estimate {
    let Some(bound) = remainder(a, b, z) else {
        return failed();
    };
    // The terms grow from n = |z| + |a| + |c| on, as their ratio is about (n - |a| - |c|) / |z|.
    let n_max = (z.norm() + a.abs() + c.hi.abs()).min(MAX_STEPS) as u32;
    let w = -1.0 / z;
    let next = |t: C64, n: f64| t * w * ((a + n) * (c + n).hi / (n + 1.0));
    let mut u = asymptotic_sum(C64::ONE, next, &bound, f64::EPSILON, n_max);
    let [truncation, rounding] = u.1;
    if truncation <= rounding.max(TOL) && truncation + rounding > TOL {
        let (x, y) = (Dd::new(z.re), Dd::new(z.im));
        let d = x * x + y * y;
        let w = ComplexDd(-x / d, y / d);
        let next = |t: ComplexDd, n: f64| (t * w).scale((Dd::new(a) + n) * (c + n) / (n + 1.0));
        let one = ComplexDd(Dd::ONE, Dd::ZERO);
        u = asymptotic_sum(one, next, &bound, CCHG_DD_ROUNDOFF, n_max);
    }
    (power(z, -a) * u.0, u.1[0] + u.1[1])
}

/// The sum of the terms from `t = 1` on to the one with the smallest error bound, or to a
/// negligible one, and its relative truncation and rounding errors
fn asymptotic_sum<T: Copy + Add<Output = T>>(
    mut t: T,
    next: impl Fn(T, f64) -> T,
    bound: impl Fn(f64) -> f64,
    epsilon: f64,
    n_max: u32,
) -> (C64, [f64; 2])
where
    C64: From<T>,
{
    let (mut sum, mut mass) = (t, 1.0);
    let mut best = (C64::NAN, [f64::INFINITY; 2]);
    for n in 1..=n_max {
        t = next(t, f64::from(n - 1));
        let (size, total) = (C64::from(t).norm(), C64::from(sum).norm());
        let errors = [bound(f64::from(n)) * size, epsilon * mass].map(|x| x / total);
        if errors[0] + errors[1] < best.1[0] + best.1[1] {
            best = (sum.into(), errors);
        }
        if errors[0] <= errors[1].max(f64::EPSILON) {
            break;
        }
        sum = sum + t;
        mass += size;
    }
    best
}

/// The factor of the term `t_n` in the bound of the remainder of DLMF 13.7.3, if known. DLMF 13.7.5
/// holds with `C_n = n |z|^n ∫ |dt| / |t|^(n + 1)` for a path from `z` to infinity in `|t| >= |z|`
/// on which `|t^(b - 2a) e^-t|` does not increase. Here, that is the arc by the angle `φ` to `Re t
/// = max(b - 2a, 0)`, and the ray from there.
fn remainder(a: f64, b: f64, z: C64) -> Option<impl Fn(f64) -> f64> {
    let (r, kappa) = (z.norm(), b - 2.0 * a);
    let sigma = kappa.abs() / r;
    if sigma >= 1.0 {
        return None;
    }
    let phi = (z.im.abs().atan2(z.re) - (kappa.max(0.0) / r).acos()).max(0.0);
    // C_n = χ(n) <= sqrt(π (n + 1) / 2) (Wendel's inequality) in region R2 of DLMF Figure 13.7.1
    let chi_sq = if z.im.abs() >= kappa.abs() {
        FRAC_PI_2
    } else {
        f64::INFINITY
    };
    let c = move |n: f64| (1.0 + n * phi).min((chi_sq * (n + 1.0)).sqrt());
    let alpha = 1.0 / (1.0 - sigma);
    let rho = 0.5 * (2.0 * a * (a - b) + b).abs() + sigma * (1.0 + 0.25 * sigma) * alpha * alpha;
    let bound = 2.0 * alpha * (2.0 * alpha * rho * c(1.0) / r).exp();
    bound.is_finite().then_some(move |n| bound * c(n))
}

/// `Γ(x) / Γ(y)`
fn gamma_quotient(x: Dd, y: Dd) -> ScaledC64 {
    if x.hi <= 170.0 {
        scaled_rgamma(y) / rgamma_sum(x.hi, x.lo)
    } else {
        gamma_ratio([x], [y])
    }
}

/// The first term of DLMF 13.2.42 for `b <= 1`, with the terms before the possible pole of `(b)_k`
/// of `M(a, b, z)`, or of its transform DLMF 13.2.39. The others are of order `z^min(n, 1 - b)` for
/// `n = round(1 - b)`, and included in the estimated error.
fn first_series(a: Dd, c: Dd, b: f64, z: C64) -> Estimate {
    let (n, ln_r) = (1.0 - b, z.norm().ln());
    // a bound of the second term of DLMF 13.2.42 relative to Γ(1 - b) / Γ(c), but for the factors
    // of sin(πb), and with 1 / Γ(a) for a < 1/2 by DLMF 5.5.3
    let ln_rgamma = if a.hi < 0.5 {
        gammaln(1.0 - a.hi)
    } else {
        -gammaln(a.hi)
    };
    let growth = z.norm() * (c.hi.abs() / (n + 1.0)).max(1.0);
    let ln_rest = n.min(n.round()) * ln_r + gammaln(c.hi) + ln_rgamma - 2.0 * gammaln(n) + growth;
    let rest = ln_rest.exp() * (1.0 + ln_r.abs()) / n;
    if !(rest <= MAX_ERROR && n >= 0.5) {
        return failed();
    }
    let (m, error) = kummer(a, b, 1.0 - c, z, n.round());
    (gamma_quotient(Dd::ONE - b, c) * m, error + rest / m.mantissa.norm())
}

/// `U(a, b, z)` by both series at 0
fn series(a: Dd, c: Dd, b: f64, z: C64) -> Estimate {
    if b < -MAX_STEPS {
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
    let first = times(gammas, kummer(a, b, 1.0 - c, z, MAX_STEPS));
    let gammas = scaled_rgamma(Dd::new(2.0) - b) * scaled_rgamma(a) * -scale;
    let second = times(power(z, 1.0 - b) * gammas, kummer(c, 2.0 - b, 1.0 - a, z, MAX_STEPS));
    add([first, second])
}

/// The first `n` terms, or all but a negligible tail, of DLMF 13.2.2 for `M(a, b, z)`, or of DLMF
/// 13.2.39 for `e^z M(d, b, -z)` with `d = b - a`
fn kummer(a: Dd, b: f64, d: Dd, z: C64, n: f64) -> Estimate {
    let (p, w, scale) = if z.re < 0.0 {
        (d, -z, z.exp())
    } else {
        (a, z, C64::ONE)
    };
    let r = z.norm();
    // Next to a pole of 1 / (b)_k, the terms at least halve from a ratio of 1/4 on.
    let halve = n < 1.5 - b && 4.0 * (p.hi.abs() - b) * r <= -b;
    let negligible = |k: f64, t: f64, sum: f64| {
        let q = if halve {
            Some(0.5)
        } else {
            term_ratio_bound(p.hi, b, r, k)
        };
        q.is_some_and(|q| !(t * q > f64::EPSILON * (1.0 - q) * sum))
    };
    let (mut sum, mut mass, mut t, mut k) = (C64::ONE, 1.0, C64::ONE, 1.0);
    while k < n.min(MAX_STEPS) && !negligible(k - 1.0, t.l1_norm(), sum.linf_norm()) {
        t = t * w * ((p + (k - 1.0)).hi / ((b + (k - 1.0)) * k));
        sum += t;
        mass += t.l1_norm();
        k += 1.0;
    }
    if k >= MAX_STEPS {
        return failed();
    }
    let m = scale * sum;
    (m.into(), f64::EPSILON * scale.norm() * mass / m.norm())
}

/// DLMF 13.2.9 for an integer `b >= 1`
fn integer_b(a: Dd, c: Dd, b: f64, z: C64) -> Estimate {
    let [ga, gc] = [a, c].map(scaled_rgamma);
    let a = a.hi;
    let n = b - 1.0;
    if n > MAX_STEPS {
        return failed();
    }
    let ln_z = z.ln();
    let rz = z.norm();
    let mut psi = digamma_plain(a) + EGAMMA - digamma_plain(b);
    let mut t = C64::ONE;
    let mut sum = ln_z + psi;
    let mut mass = sum.norm();
    let mut settled = false;
    for k in 1..=MAX_STEPS as u32 {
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
    if !(0.0..=MAX_STEPS).contains(&n) {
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
    let a = a.hi;
    // The modulus of the turning point next to 0, a zero of (z + 1 - b)² + 4az. Inside it, U can
    // become smaller on the arc from the axis to z, but not on the way inward.
    let (turning, outer) = if a > 0.0 {
        (0.0, 0.0)
    } else if c.hi > 0.0 {
        (1.0 - b, 1.0 - b)
    } else {
        (((-a).sqrt() - (-c.hi).sqrt()).powi(2), 1.0 - b)
    };
    let r = z.norm();
    let start = r.max(outer).max(1.0);
    // about the numbers of recurrence steps, Taylor steps, and oscillations
    if (-a).max(start - b).max((a.abs() * start).sqrt()) > MAX_STEPS {
        return failed();
    }
    let mut u = Solution::on_axis(a, c, b, start);
    u.continue_to(c64(turning.max(r).min(start), 0.0));
    u.continue_to(z);
    let w = ScaledC64 {
        mantissa: u.w * C64::cis(0.5 * z.im),
        exponent: u.exponent,
    };
    (
        w * ScaledC64::exp((Dd::new(z.re) - start) * 0.5),
        u.errors[0].max(u.errors[1]) / u.w.norm(),
    )
}

/// `-x U'(a, b, x) / U(a, b, x)` for `a, c > 0` by backward recurrence in `a`, where `U` is the
/// minimal solution (DLMF 13.3.22 and 13.3.25)
fn log_derivative(a: f64, c: Dd, x: f64) -> f64 {
    // The other solutions decrease by exp(-4 (sqrt((a + n) x) - sqrt(a x))) = ε.
    let d = -0.25 * LN_EPSILON / x.sqrt();
    let n = (d * (d + 2.0 * a.max(c.hi).sqrt())).ceil() as u32;
    // the fixed point of the recurrence
    let (t, p) = (x + (c - a).hi, 4.0 * x * (a + f64::from(n)));
    let start = 0.5 * p / (t + (t * t + p).sqrt());
    (0..n).rev().map(f64::from).fold(start, |v, k| {
        let v = x + v;
        (a + k) * v / ((c + k).hi + v)
    })
}

/// `M(a, b, x)` and `x M'(a, b, x)` for `a, b, x > 0`, divided by `2^e`, and `e`
fn kummer_on_axis(a: Dd, b: f64, x: f64) -> (f64, f64, f64) {
    let (mut t, mut sum, mut derivative, mut k, mut e) = (1.0, 1.0, 0.0, 0.0, 0.0);
    loop {
        let q = (a + k).hi * x / ((b + k) * (k + 1.0));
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

/// `W = e^((x - z)/2) U(a, b, z)` and `z W'`, divided by `2^exponent`
struct Solution {
    a: f64,
    b: f64,
    z: C64,
    w: C64,
    dw: C64,
    exponent: f64,
    /// the estimated absolute errors of `w` that grow as each of the solutions
    errors: [f64; 2],
}

impl Solution {
    /// For `x > 0`, from `U(a + m)` with `a + m >= 1` and the Wronskian DLMF 13.2.35, and the
    /// recurrence DLMF 13.3.22 and 13.3.25 back to `a`
    fn on_axis(a: f64, c: Dd, b: f64, x: f64) -> Self {
        let m = (1.0 - a).ceil().max(0.0);
        let (n, c0) = (1.0 - b, c + m);
        let v = log_derivative(a + m, c0, x);
        let (y, dy, e) = kummer_on_axis(c0, 1.0 + n, x);
        let gammas = gamma_quotient(Dd::ONE + n, c0);
        let u = gammas * ScaledC64::exp(Dd::new(x)) / ((n + v) * y + dy);
        let mut s = Self {
            a,
            b,
            z: c64(x, 0.0),
            w: u.mantissa,
            dw: u.mantissa * -v,
            exponent: u.exponent - e,
            errors: [0.0; 2],
        };
        for j in (0..m as u32).rev().map(f64::from) {
            let t = s.w * x - s.dw;
            (s.w, s.dw) = (s.w * (c + j).hi + t, t * -(a + j));
            s.normalize(s.w.norm() + s.dw.norm());
        }
        s.dw -= s.w * (0.5 * x);
        s.errors = [f64::EPSILON * s.w.norm(); 2];
        s
    }

    fn normalize(&mut self, size: f64) {
        let e = frexp_f64(size).1;
        let s = 2f64.powi(-e);
        self.w *= s;
        self.dw *= s;
        self.errors = self.errors.map(|x| x * s);
        self.exponent += f64::from(e);
    }

    /// By Taylor steps along the straight line in `ln z`
    fn continue_to(&mut self, target: C64) {
        let (start, path) = (self.z, (target / self.z).ln());
        let (n, mut s, mut last) = (1.0 - self.b, 0.0, C64::ONE);
        while self.z != target {
            // the exponents λ = (n ± root) / 2 of the solutions z^λ, on the same branch as before
            let t = self.z + n;
            let root = (t * t + self.z * (4.0 * self.a)).sqrt();
            let root = root * (root * last.conj()).re.signum();
            last = root;
            let scale = 0.5 * (n + root).norm_sqr().max((n - root).norm_sqr()).sqrt();
            // half the radius of convergence, and changes of the solutions by up to e³
            let step = (0.5f64.min(3.0 / scale) / path.norm()).min(1.0 - s);
            s += step;
            let next = if s < 1.0 {
                start * (path * s).exp()
            } else {
                target
            };
            self.taylor(next - self.z);
            self.z = next;
            let growth = [root, -root].map(|root| (0.5 * step * ((root + n) * path).re).exp());
            let size = self.w.norm() + self.dw.norm() / scale;
            self.errors = [0, 1].map(|i| self.errors[i] * growth[i] + f64::EPSILON * size);
            self.normalize(size);
        }
    }

    /// The Taylor series of `W` and `z W'` at `z + h`, from the differential equation `z W'' + b W'
    /// + (b/2 - a - z/4) W = 0`
    fn taylor(&mut self, h: C64) {
        let r = h / self.z;
        let q = r * h;
        let (q, q1) = (q * (0.25 * self.z - (0.5 * self.b - self.a)), q * h * 0.25);
        let (mut t0, mut t1, mut t2) = (C64::ZERO, self.w, r * self.dw);
        let (mut sum, mut derivative, mut k) = (t1 + t2, t2, 1.0);
        let tol = 0.0625 * f64::EPSILON * (t1.l1_norm() + t2.l1_norm());
        while k * (t1.l1_norm() + t2.l1_norm()) > tol {
            let next =
                (t1 * q + t0 * q1 - t2 * r * (k * (k - 1.0 + self.b))) * (1.0 / (k * (k + 1.0)));
            (t0, t1, t2) = (t1, t2, next);
            k += 1.0;
            sum += t2;
            derivative += t2 * k;
        }
        (self.w, self.dw) = (sum, derivative * (1.0 + 1.0 / r));
    }
}
