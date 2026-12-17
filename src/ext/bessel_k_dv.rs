use core::f64::consts::PI;

use crate::ext::ln_dd;
use crate::utils::mul_exp;
use crate::xsf::cephes::consts::MAXLOG;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;

/// Derivative of the modified Bessel function of the second kind with respect to its order,
/// $\partial K_v(x) / \partial v$
///
/// # Definition
///
/// $$ \frac{\partial K_v(x)}{\partial v} = \int_0^\infty t \sinh(vt) \\, e^{-x\cosh t} \dd t, $$
///
/// where $v$ is real and $x > 0$.
///
/// - It is odd in $v$.
/// - At $x = 0$ it is $+\infty$ for $v > 0$ and $-\infty$ for $v < 0$. At $x = \infty$ it is 0.
/// - Returns NaN if $x < 0$, $v$ is infinite, or either argument is NaN.
///
/// # See also
/// - [`bessel_k`](crate::bessel_k): modified Bessel function $K_v(z)$
/// - [`bessel_k_ln`](crate::bessel_k_ln): logarithm $\ln K_v(x)$
/// - [`bessel_k_prime`](crate::bessel_k_prime): derivatives $K_v\'(z)$ with respect to $z$
#[must_use]
pub fn bessel_k_dv(v: f64, x: f64) -> f64 {
    if !v.is_finite() || !(x >= 0.0) {
        f64::NAN
    } else if v == 0.0 || x == f64::INFINITY {
        0.0_f64.copysign(v)
    } else if x == 0.0 {
        f64::INFINITY.copysign(v)
    } else {
        k_dv_trapezoid(v.abs(), x).copysign(v)
    }
}

/// The integral of [`bessel_k_dv`] (DLMF 10.32.9 differentiated) by the trapezoidal rule, for
/// finite `v, x > 0`
fn k_dv_trapezoid(v: f64, x: f64) -> f64 {
    // Take e^c out of the integral, where c = v t0 - x cosh t0 is the maximum of vt - x cosh t, at
    // t0 = asinh(v/x). Beyond |c| = 2 MAXLOG, the rest of the integral cannot bring e^c back into
    // range.
    let m = v.max(x);
    let (a, b) = (v / m, x / m);
    let hyp = a.hypot(b);
    let c_over_m = a * ((a + hyp).ln() - b.ln()) - hyp;
    if !(m * c_over_m.abs() <= 2.0 * MAXLOG) {
        return if c_over_m > 0.0 { f64::INFINITY } else { 0.0 };
    }

    // With s = x e^t0 and w = x e^-t0, x cosh t0 = (s + w) / 2 and x sinh t0 = (s - w) / 2. A
    // rounded s only moves t0, and dv = v - x sinh t0 keeps the expansion at t0 exact:
    //     t sinh(vt) e^(-x cosh t) = t sinh(vt) e^-vt e^c e^p, with b = t - t0 and
    //     p = dv (e^b - 1) - v (e^b - 1 - b) - 2w sinh^2(b/2).
    let r = v.hypot(x);
    let s = Dd::new(v) + r;
    let w = Dd::new(x) / s * x;
    let t0 = ln_dd(s) - ln_dd(x);
    let c = Dd::new(v) * t0 - (s + w).mul_pwr2(0.5);
    let dv = (Dd::new(v) - (s - w).mul_pwr2(0.5)).hi;
    let (w, t0) = (w.hi, t0.hi);

    // In the strip |Im t| < d < π/2, the integrand grows by a factor of about (cos d)^-r at most,
    // so the error is about e^(-2πd/h) (cos d)^-r (Trefethen and Weideman 2014, Theorem 5.1). With
    // u = tan d = 2π/(hr), its exponent is r (u atan(u) - ln √(1 + u^2)) ≈ r u^2 / (2 + 2u/π),
    // which is L = -ln ε for this h.
    let l = -f64::EPSILON.ln();
    let h = 2.0 * PI * PI / (l + (l * l + 2.0 * PI * PI * l * r).sqrt());

    let j0 = (t0 / h).round().max(1.0);
    let b0 = j0 * h - t0;
    let term = |j: f64| {
        let t = j * h;
        let b = (j - j0) * h + b0;
        let (e, sinh_half) = (b.exp_m1(), (0.5 * b).sinh());
        let p = dv * e - v * (e - b) - 2.0 * w * sinh_half * sinh_half;
        -0.5 * t * (-2.0 * v * t).exp_m1() * p.exp()
    };

    // The integrand is log-concave, so the terms decrease away from their peak. Stop where the
    // geometric tail y ρ / (1 - ρ), with ρ = y / y_prev, no longer changes the sum.
    let mut sum = 0.0;
    for (mut j, step) in [(j0, 1.0), (j0 - 1.0, -1.0)] {
        let mut prev = 0.0;
        while j >= 1.0 {
            let y = term(j);
            sum += y;
            let ratio = y / prev;
            if !(y / sum * ratio > f64::EPSILON * (1.0 - ratio)) {
                break;
            }
            (prev, j) = (y, j + step);
        }
    }
    mul_exp(h * sum * (1.0 + c.lo), c.hi)
}
