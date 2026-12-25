//! Tricomi's `U(a, b, z)` for real `a`, `b` and complex `z`, an extension of `xsf::hypu`

use core::f64::consts::{LN_2, PI};
use core::ops::Add;

use super::hyperg::{CCHG_DD_ROUNDOFF, ComplexDd, LOG2_SCALE, SCALE, term_ratio_bound};
use crate::consts::{EGAMMA, LN_EPSILON};
use crate::gammaln;
use crate::utils::neg_if_odd;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64};
use crate::xsf::cephes::rgamma_sum;
use crate::xsf::hyp2f1::{ScaledC64, gamma_ratio, scaled_pow, sum_scaled_parts};
use crate::xsf::{digamma_plain, sinpi_sub};

/// The estimated relative error below which no further method is tried, as the final products and
/// powers add a few ε each
const TOL: f64 = 64.0 * f64::EPSILON;

/// The largest estimated relative error of a result that isn't NaN, for an error below 1e-10 with a
/// margin, as the estimates aren't bounds
const MAX_ERROR: f64 = 3e-11;

/// The largest number of terms, recurrence steps or Taylor steps, as a bound on the cost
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

/// `u` with the given estimated number of digits, or `U(a, b, x)` for `x > 0` by the methods for
/// complex `z` where these are accurate enough to show that `u` is wrong
pub(super) fn hypu_corrected(u: f64, digits: i32, a: f64, b: f64, x: f64) -> f64 {
    let (v, error) = hypu_scaled(a, b, x.into());
    let v = v.to_c64().re;
    // (or for two digits more than `u`, as neither estimate is a bound)
    let max_error = if u.is_nan() {
        MAX_ERROR
    } else {
        10f64.powi(-digits - 2).max(MAX_ERROR)
    };
    // (also up to about the effect of the rounding of `a` and `b`)
    let tol = error + TOL + f64::EPSILON * (a.abs() + b.abs());
    let agrees = u == v || (u / v - 1.0).abs() <= tol;
    if error <= max_error && !v.is_nan() && !agrees {
        v
    } else {
        u
    }
}

/// `W_{κ,μ}(z)` on the principal branch (DLMF 13.14.3), or `None` if too inaccurate
pub(crate) fn whittaker_w_c64(kappa: f64, mu: f64, z: C64) -> Option<C64> {
    // W is even in μ (DLMF 13.14.31).
    let [p, q] = [-mu.abs(), mu.abs()].map(|mu| Dd::from(mu) + 0.5);
    let (u, error) = select(p - kappa, q - kappa, 2.0 * p.hi, z);
    (error <= MAX_ERROR).then(|| (power(z, p) * ScaledC64::cexp(z * -0.5) * u).to_c64())
}

/// `U(a, b, z) = (-1)^m (b)_m M(-m, b, z)` for an integer `-m <= 0` (DLMF 13.2.7), as `hypu_poly`
fn polynomial(a: f64, b: f64, z: C64) -> Option<C64> {
    let (n, c, reflected) = super::hypu_poly_params(a, b)?;
    let s = if reflected { z.powf(1.0 - b) } else { C64::ONE };
    let u = s * super::hyp1f1_c64(n, c, z) * neg_if_odd(n, crate::pow_rising(c, -n));
    (s.norm().is_normal() && u.norm().is_normal()).then_some(u)
}

/// `U(a, b, z)`, also beyond the range of `f64`
fn hypu_scaled(a: f64, b: f64, z: C64) -> Estimate {
    let c = Dd::new(a) - b + 1.0;
    if b <= 1.0 {
        select(a.into(), c, b, z)
    } else {
        // DLMF 13.2.40
        times(power(z, Dd::ONE - b), select(c, a.into(), 2.0 - b, z))
    }
}

/// `U(a, b, z)` for `b <= 1` and `c = a - b + 1` by the first method with a negligible estimated
/// error, or that with the smallest
pub(crate) fn select(a: Dd, c: Dd, b: f64, z: C64) -> Estimate {
    let mut best = failed();
    for method in [asymptotic, first_series, connection, integer_b, continued] {
        let next = method(a, c, b, z);
        if next.1 < best.1 {
            best = next;
        }
        if best.1 <= TOL {
            break;
        }
    }
    best
}

/// A method that does not apply: no value, with an infinite error estimate
fn failed() -> Estimate {
    (C64::NAN.into(), f64::INFINITY)
}

fn times(factor: ScaledC64, (u, error): Estimate) -> Estimate {
    (factor * u, error)
}

/// `z^p`, or NaN if its binary exponent can exceed the exact integers of `f64`, up to 2^53
fn power(z: C64, p: Dd) -> ScaledC64 {
    if (p.hi * z.norm().log2()).abs() < 2.0 / f64::EPSILON {
        scaled_pow(Dd::new(z.re), z.im, p.hi) * (z.ln() * p.lo).exp()
    } else {
        C64::NAN.into()
    }
}

/// `1 / Γ(x)`
fn scaled_rgamma(x: Dd) -> ScaledC64 {
    if x.hi.abs() <= 170.0 {
        ScaledC64::from(c64(rgamma_sum(x.hi, x.lo), 0.0)).normalized()
    } else {
        gamma_ratio([], [x])
    }
}

/// DLMF 13.7.3
fn asymptotic(a: Dd, c: Dd, b: f64, z: C64) -> Estimate {
    let Some(bound) = remainder(a, c, b, z) else {
        return failed();
    };
    let (x, y) = (Dd::new(z.re), Dd::new(z.im));
    let d = x * x + y * y;
    // The terms grow from n = |z| + |a| + |c| on, as their ratio is about (n - |a| - |c|) / |z|.
    let n_max = z.norm() + a.hi.abs() + c.hi.abs();
    let sum = hypergeometric([a, c], [], ComplexDd(-x / d, y / d), bound, n_max);
    times(power(z, -a), sum)
}

/// The series `sum_k (a_1)_k ... / ((b_1)_k ... k!) z^k`, in double-double if it cancels, with a
/// bound `bound(k) |t_k|` of the terms after `t_k` for `k < n_max`
fn hypergeometric<const P: usize, const Q: usize>(
    a: [Dd; P],
    b: [Dd; Q],
    z: ComplexDd,
    bound: impl Fn(f64) -> f64,
    n_max: f64,
) -> Estimate {
    let next = |t: C64, k: f64| {
        let [p, q] = [&a[..], &b[..]].map(|x| x.iter().map(|&x| (x + k).hi).product::<f64>());
        t * C64::from(z) * (p / (q * (k + 1.0)))
    };
    let u = partial_sum(C64::ONE, next, &bound, f64::EPSILON, n_max);
    let [truncation, rounding] = u.1;
    let (sum, [truncation, rounding]) =
        if truncation <= rounding.max(TOL) && truncation + rounding > TOL {
            let next = |t: ComplexDd, k: f64| {
                let [p, q] = [&a[..], &b[..]].map(|x| x.iter().fold(Dd::ONE, |p, &x| p * (x + k)));
                (t * z).scale(p / (q * (k + 1.0)))
            };
            partial_sum(ComplexDd(Dd::ONE, Dd::ZERO), next, &bound, CCHG_DD_ROUNDOFF, n_max)
        } else {
            u
        };
    (sum.into(), truncation + rounding)
}

/// The sum of the terms from `t_0 = 1` to the one with the smallest error bound, or to a negligible
/// one, and its relative truncation and rounding errors
fn partial_sum<T: Copy + Add<Output = T>>(
    mut t: T,
    next: impl Fn(T, f64) -> T,
    bound: impl Fn(f64) -> f64,
    epsilon: f64,
    n_max: f64,
) -> (C64, [f64; 2])
where
    C64: From<T>,
{
    let (mut sum, mut mass, mut size) = (t, 1.0, 1.0);
    let mut best = (C64::NAN, [f64::INFINITY; 2]);
    for k in (0..n_max.min(MAX_STEPS) as u32).map(f64::from) {
        let errors = [bound(k) * size, epsilon * mass].map(|x| x / C64::from(sum).linf_norm());
        if errors[0] + errors[1] < best.1[0] + best.1[1] {
            best = (sum.into(), errors);
        }
        // (or after an overflow, or an underflow, from which the terms could grow again)
        if !(errors[0] > errors[1].max(f64::EPSILON) && size >= f64::MIN_POSITIVE) {
            break;
        }
        t = next(t, k);
        sum = sum + t;
        size = C64::from(t).l1_norm();
        mass += size;
    }
    best
}

/// An estimate of the remainder of DLMF 13.7.3 after `t_k` divided by `|t_k|`, if known. DLMF
/// 13.7.5 holds with `C_n = n |z|^n ∫ |dt| / |t|^(n + 1)` for a path from `z` to infinity on which
/// `|t| >= |z|` and `|t^(b - 2a) e^-t|` does not increase. Here, that is the arc by the angle `φ`
/// to `Re t = max(b - 2a, 0)`, and the ray from there. The exponent `2 α ρ C_1 / |z|` of DLMF
/// 13.7.5 is far too large for an estimate, as the sum is about `exp(-ac / t)`: here, `α ρ /
/// (2|z|)`, from `Re(1 / t) <= 1 / (2|z|)` on a ray from the imaginary axis.
fn remainder(a: Dd, c: Dd, b: f64, z: C64) -> Option<impl Fn(f64) -> f64> {
    let (r, kappa) = (z.norm(), b - 2.0 * a.hi);
    let sigma = kappa.abs() / r;
    let phi = (z.im.abs().atan2(z.re) - (kappa.max(0.0) / r).acos()).max(0.0);
    let alpha = 1.0 / (1.0 - sigma).max(0.0);
    let rho = (a.hi * (a.hi - b) + 0.5 * b).abs() + sigma * (1.0 + 0.25 * sigma) * alpha * alpha;
    let bound = 2.0 * alpha * (0.5 * alpha * rho / r).exp();
    let ends = |x: Dd| x.hi <= 0.0 && (x - x.hi.round()).hi == 0.0;
    (bound.is_finite() || ends(a) || ends(c)).then_some(move |k: f64| {
        let ratio = ((a + k) * (c + k)).hi.abs() / ((k + 1.0) * r);
        // (finite, for 0 after the last term)
        (bound * (1.0 + (k + 1.0) * phi)).min(f64::MAX) * ratio
    })
}

/// The first term of DLMF 13.2.42 for `b <= 1`, with the terms before the possible pole of `(b)_k`
/// of `M(a, b, z)`, or of its transform DLMF 13.2.39. The others are of order `z^min(n, round(n))`
/// for `n = 1 - b`, and included in the estimated error.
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
    let ln_rest = n.min(n.round()) * ln_r + gammaln(c.hi) + ln_rgamma - 2.0 * gammaln(n)
        + growth
        + ((1.0 + ln_r.abs()) / n).ln();
    if !(ln_rest <= MAX_ERROR.ln() && n >= 0.5) {
        return failed();
    }
    let (m, error) = kummer(a, b.into(), z, n.round());
    let ln_m = m.mantissa.norm().ln() + m.exponent * LN_2;
    (scaled_rgamma(c) * gamma_ratio([Dd::ONE - b], []) * m, error + (ln_rest - ln_m).exp())
}

/// The sum of a series at 0 and `z^(1-b)` times another
fn both_series(b: f64, z: C64, series: impl FnOnce() -> [Estimate; 2]) -> Estimate {
    if b < -MAX_STEPS || z.norm() > MAX_STEPS {
        failed()
    } else {
        let [first, second] = series();
        let parts = [first, times(power(z, Dd::ONE - b), second)].map(|(u, error)| {
            let ScaledC64 { mantissa, exponent } = u.normalized();
            // with the roundings of the gamma functions, the power, the sine and the products
            (mantissa, (error + 4.0 * f64::EPSILON) * mantissa.norm(), exponent)
        });
        let (sum, error) = sum_scaled_parts(parts);
        (sum, error / sum.mantissa.norm())
    }
}

/// DLMF 13.2.42 for a non-integer `b`, or for `c = -n`, where its first term is 0
fn connection(a: Dd, c: Dd, _: f64, z: C64) -> Estimate {
    // (without the rounding of `b`, as next to the poles of Γ, the two terms don't cancel)
    let b = a - c + 1.0;
    let d = 2.0 - b;
    if !b.is_integer() {
        // Γ(1 - b) = s / Γ(b) and Γ(b - 1) = -s / Γ(2 - b) (DLMF 5.5.3)
        let s = PI / sinpi_sub(b.hi, -b.lo);
        let part = |a: Dd, b: Dd, c: Dd, s: f64| {
            times(scaled_rgamma(b) * scaled_rgamma(c) * s, kummer(a, b, z, MAX_STEPS))
        };
        both_series(b.hi, z, || [part(a, b, c, s), part(c, d, a, -s)])
    } else if c <= 0.0 && c.is_integer() {
        // Γ(b - 1) / Γ(a) = (-1)^n (2 - b)_n
        let scale = gamma_ratio([d - c], [d]) * neg_if_odd(c.hi, 1.0);
        times(power(z, d - 1.0) * scale, kummer(c, d, z, MAX_STEPS))
    } else {
        failed()
    }
}

/// The first `n` terms, or all but a negligible tail, of DLMF 13.2.2 for `M(a, b, z)`, or of DLMF
/// 13.2.39 for `e^z M(b - a, b, -z)`
fn kummer(a: Dd, b: Dd, z: C64, n: f64) -> Estimate {
    let (p, w, scale) = if z.re < 0.0 {
        (b - a, -z, ScaledC64::cexp(z))
    } else {
        (a, z, ScaledC64::ONE)
    };
    let r = z.norm();
    // While 6 q <= 1, the terms up to the pole of 1 / (b)_k add up to at most |t_k|, and those from
    // there on to at most |t_k| / δ, with the distance δ of b to the integers. (`first_series`
    // stops before the pole)
    let pole = if n < MAX_STEPS {
        0.0
    } else {
        1.0 / (b - b.hi.round()).hi.abs()
    };
    let tail = |k: f64| {
        let q = ((p.hi.abs() + k) / (k + 1.0)).max(1.0) * r / (-b.hi - k);
        if k == n - 1.0 || (p + k).hi == 0.0 {
            0.0
        } else if q > 0.0 && 6.0 * q <= 1.0 {
            1.0 + pole
        } else {
            term_ratio_bound(p.hi, b.hi, r, k).map_or(f64::INFINITY, |q| q / (1.0 - q))
        }
    };
    times(scale, hypergeometric([p], [b], ComplexDd(w.re.into(), w.im.into()), tail, n))
}

/// DLMF 13.2.9 and 13.2.40 for an integer `b <= 1`, or with an error of about `δ ∂U/∂b` at the
/// distance `δ` from it, less than the error `ε / δ` of `connection` for a small `δ`
fn integer_b(a: Dd, c: Dd, b: f64, z: C64) -> Estimate {
    let (n, delta) = (1.0 - b.round(), b - b.round());
    if delta * delta > f64::EPSILON {
        return failed();
    }
    both_series(b, z, || {
        let polynomial = if n == 0.0 {
            (C64::ZERO.into(), 0.0)
        } else {
            let last = |k: f64| if k == n - 1.0 { 0.0 } else { f64::INFINITY };
            let w = ComplexDd(z.re.into(), z.im.into());
            let sum = hypergeometric([a], [Dd::new(b)], w, last, n);
            times(scaled_rgamma(c) * gamma_ratio([Dd::ONE - b], []), sum)
        };
        let scale = scaled_rgamma(a) * scaled_rgamma(Dd::new(n) + 1.0) * -neg_if_odd(n, 1.0);
        // (for a finite limit where `a` is next to a pole)
        let (sum, error) = logarithmic(a + n, n, z);
        let slope = z.ln().l1_norm() + (n + a.hi.abs()).ln_1p();
        [polynomial, (scale * sum, error * (1.0 + slope * delta.abs() / f64::EPSILON))]
    })
}

/// `sum_k (a)_k z^k / ((n + 1)_k k!) (ln z + ψ(a + k) - ψ(1 + k) - ψ(n + 1 + k))`
fn logarithmic(a: Dd, n: f64, z: C64) -> Estimate {
    let ln_z = z.ln();
    // DLMF 5.5.4, next to a pole
    let psi_a = if a.hi < 0.5 {
        digamma_plain((Dd::ONE - a).hi) - PI / (PI * (a - a.hi.round()).hi).tan()
    } else {
        digamma_plain(a.hi)
    };
    let mut psi = psi_a + EGAMMA - digamma_plain(n + 1.0);
    // the largest summand of ln z + ψ, which can cancel, next to a pole of ψ(a + k)
    let mut scale = ln_z.norm().max(psi.abs());
    let (mut t, mut sum, mut mass, mut k) = (C64::ONE, ln_z + psi, scale, 0.0);
    while k <= z.norm() || t.norm() * scale > f64::EPSILON * sum.norm() {
        let (p, q) = ((a + k).hi, n + 1.0 + k);
        k += 1.0;
        t = t * z * (p / (q * k));
        psi += 1.0 / p - 1.0 / q - 1.0 / k;
        scale = scale.max(psi.abs());
        sum += t * (ln_z + psi);
        mass += t.norm() * scale;
    }
    (sum.into(), f64::EPSILON * mass / sum.norm())
}

/// `U(a, b, z)` for `b <= 1` by Taylor steps from the positive real axis, along which `U` does not
/// become much smaller than the other solutions
fn continued(a: Dd, c: Dd, b: f64, z: C64) -> Estimate {
    let r = z.norm();
    let start = r.max(1.0 - b).max(1.0);
    // about the numbers of recurrence and Taylor steps, with fewer of these next to the axis
    let arc = (z.ln() - start.ln()).norm().min(1.0);
    if a.hi.abs().max((start - b) * arc) > MAX_STEPS {
        return failed();
    }
    let mut u = Solution::on_axis(a, c, b, start);
    // The turning point next to 0, a zero (p - q)² of (z + 1 - b)² + 4az. Inside its modulus, U can
    // become smaller on the arc from the axis to z, but not on the way inward from halfway to it.
    let [p, q] = [a, c].map(|x| c64(-x.hi, 0.0).sqrt());
    let t = p - q;
    let radius = t.norm_sqr().max(r).min(start);
    let (half, arg) = (t.im.abs().atan2(t.re.abs()), z.im.abs().atan2(z.re));
    let angle = if half < arg { half } else { 0.0 };
    u.continue_to(C64::cis(angle.copysign(z.im)) * radius);
    u.continue_to(z);
    let w = ScaledC64 {
        mantissa: u.w * C64::cis(0.5 * z.im),
        exponent: u.exponent,
    };
    (w * ScaledC64::exp((Dd::new(z.re) - start) * 0.5), u.error / u.w.norm())
}

/// `W = U(a, b, z) / 2^exponent` and `z W'`
struct Solution {
    a: Dd,
    b: f64,
    z: C64,
    w: C64,
    dw: C64,
    exponent: f64,
    /// the estimated absolute error of `w`
    error: f64,
}

impl Solution {
    /// For `x >= 1` and `a + m` in `[1, 2)`, by the backward recurrence DLMF 13.3.24 and 13.3.26 in
    /// `a`, where `U` is the minimal solution, with `sum_k (a+m)_k (c+m)_k / k! U(a + m + k) =
    /// x^-(a+m)`, and for `m > 0` on to `a`
    fn on_axis(a: Dd, c: Dd, b: f64, x: f64) -> Self {
        let m = (1.0 - a.hi).ceil();
        let (a0, c0, up) = (a + m, c + m, (-m).max(0.0));
        // For more than n terms, the integrand of DLMF 13.4.4 and the terms of the sum in it are
        // below exp(-x t - (sqrt(n / t) - sqrt(c))²) <= ε.
        let l = -LN_EPSILON;
        let n = up + l + l / x * (c.hi.max(c0.hi).sqrt() + 0.5 * l.sqrt()).powi(2);
        // v = -x U' / U at a + m + k
        let (mut v, mut va, mut w, mut sum, mut exponent) = (0.0, 0.0, 1.0, 1.0, 0.0);
        for k in (0..n as u32).rev().map(f64::from) {
            let q = (c0 + k).hi;
            let t = q + (x + v);
            let r = (a0 + k).hi / (t * (k + 1.0));
            v = (x + v) * r * (k + 1.0);
            sum = w + sum * q * r;
            if k < up {
                (w, sum) = (w * t, sum * t);
            } else {
                va = v;
            }
            if sum > SCALE {
                (w, sum, exponent) = (w / SCALE, sum / SCALE, exponent - f64::from(LOG2_SCALE));
            }
        }
        let w = c64(x.powf(-a0.hi) / sum, 0.0);
        let mut s = Self {
            a,
            b,
            z: c64(x, 0.0),
            w,
            dw: w * -va,
            exponent,
            error: 0.0,
        };
        for j in (0..m as u32).rev().map(f64::from) {
            let t = s.w * x - s.dw;
            (s.w, s.dw) = (s.w * (c + j).hi + t, t * -(a + j).hi);
            s.normalize(s.w.norm() + s.dw.norm());
        }
        s.dw -= s.w * (0.5 * x);
        // the random walk of the roundings of the recurrences
        s.error = f64::EPSILON * (1.0 + m.abs()).sqrt() * s.size(s.exponents().1);
        s
    }

    /// The `root` in the exponents `λ = (z + 1 - b ± root) / 2` of the solutions `z^λ` next to `z`,
    /// and the largest `|λ - z/2|`, at least 1 as both can vanish for `b = 1`
    fn exponents(&self) -> (C64, f64) {
        let n = 1.0 - self.b;
        let t = self.z + n;
        let root = (t * t + self.z * (4.0 * self.a.hi)).sqrt();
        let largest = 0.5 * (n + root).norm().max((n - root).norm());
        (root, largest.max(1.0))
    }

    /// The amplitude of `W`, which can oscillate
    fn size(&self, scale: f64) -> f64 {
        self.w.norm() + self.dw.norm() / scale
    }

    fn normalize(&mut self, size: f64) {
        let e = frexp_f64(size).1;
        let s = 2f64.powi(-e);
        self.w *= s;
        self.dw *= s;
        self.error *= s;
        self.exponent += f64::from(e);
    }

    /// By Taylor steps along the straight line in `ln z`
    fn continue_to(&mut self, target: C64) {
        let (start, path) = (self.z, target.ln() - self.z.ln());
        let (n, mut s) = (1.0 - self.b, 0.0);
        while self.z != target {
            let (root, scale) = self.exponents();
            // half the radius of convergence, and changes of the solutions by up to e²
            let step = (0.5f64.min(2.0 / scale) / path.norm()).min(1.0 - s);
            s += step;
            let next = if s < 1.0 {
                start * (path * s).exp()
            } else {
                target
            };
            let mass = self.taylor(next - self.z);
            self.z = next;
            let growth = 0.5 * step * ((n * path).re + (root * path).re.abs());
            let size = self.size(scale);
            // a random walk of the roundings of the steps
            let rounding = f64::EPSILON * mass.max(size);
            self.error = rounding.hypot(self.error * growth.exp());
            self.normalize(size);
        }
    }

    /// The Taylor series of `W` and `z W'` at `z + h`, from the differential equation `z W'' + b W'
    /// + (b/2 - a - z/4) W = 0`, and the sum of the moduli of the terms of `W`
    fn taylor(&mut self, h: C64) -> f64 {
        let r = h / self.z;
        let (q0, q1) = (h * h * 0.25, h * (0.25 * self.z - (0.5 * self.b - self.a).hi));
        let (mut t0, mut t1, mut t2) = (C64::ZERO, self.w, r * self.dw);
        let (mut sum, mut derivative, mut k) = (t1 + t2, self.dw, 1.0);
        let mut mass = t1.l1_norm() + t2.l1_norm();
        // (so that the terms left out are negligible next to the roundings)
        let tol = 0.0625 * f64::EPSILON * mass;
        while k * (t1.l1_norm() + t2.l1_norm()) > tol {
            // (k + 1) t_(k+1) / r
            let d = (t0 * q0 + t1 * q1) * (1.0 / k) - t2 * (k - 1.0 + self.b);
            k += 1.0;
            (t0, t1, t2) = (t1, t2, d * r * (1.0 / k));
            sum += t2;
            derivative += d;
            mass += t2.l1_norm();
        }
        (self.w, self.dw) = (sum, derivative * (1.0 + r));
        mass
    }
}
