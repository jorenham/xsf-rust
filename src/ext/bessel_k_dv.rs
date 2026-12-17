use core::f64::consts::PI;

use crate::ext::ln_dd;
use crate::log1pmx;
use crate::utils::mul_exp;
use crate::xsf::bessel::bessel_debye_exponent_near_zero;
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

    // With w = x e^-t0 and dv = v - x sinh t0, the expansion about t0 is exact:
    //     t sinh(vt) e^(-x cosh t) = t sinh(vt) e^-vt e^c e^p, with b = t - t0 and
    //     p = dv (e^b - 1) - v (e^b - 1 - b) - 2w sinh^2(b/2).
    let r = v.hypot(x);
    let (t0, w, dv, c) = if let Some(eta) = bessel_debye_exponent_near_zero(v, x, -c_over_m) {
        // c = -v η(x/v) can be large even when c/m rounds to zero. Expand at the exact saddle.
        ((a / b).asinh(), x * (b / (a + hyp)), 0.0, -eta)
    } else if m * c_over_m.abs() > 2.0 * MAXLOG {
        return if c_over_m > 0.0 { f64::INFINITY } else { 0.0 };
    } else {
        // A rounded s = x e^t0 only moves t0, with dv accounting for the shift.
        let s = Dd::new(v) + r;
        let w = Dd::new(x) / s * x;
        let t0 = ln_dd(s) - ln_dd(x);
        let c = Dd::new(v) * t0 - (s + w).mul_pwr2(0.5);
        let dv = Dd::new(v) - (s - w).mul_pwr2(0.5);
        (t0.hi, w.hi, dv.hi, c)
    };
    if c.hi.abs() > 2.0 * MAXLOG {
        return if c.hi > 0.0 { f64::INFINITY } else { 0.0 };
    }

    // Step heuristic from the strip bound of Trefethen and Weideman (2014, Theorem 5.1), checked by
    // a parameter sweep. With u = 2π/(hr), it sets the approximate decay rate to L = -ln ε:
    //     r (u atan(u) - ln √(1 + u^2)) ≈ r u^2 / (2 + 2u/π) = L.
    let l = -f64::EPSILON.ln();
    let h = 2.0 * PI * PI / (l + (l * l + 2.0 * PI * PI * l * r).sqrt());

    // Step in integer offsets from j0, which can be too large for j0 + 1 to differ from j0.
    let j0 = (t0 / h).round().max(1.0);
    let b0 = j0 * h - t0;
    let term = |k: i32| {
        let t = (j0 + f64::from(k)) * h;
        let b = f64::from(k) * h + b0;
        let p = if b > MAXLOG {
            // Here e^b overflows but x e^t can still be small, and x e^-t is negligible.
            v * t - 0.5 * mul_exp(x, t) - c.hi
        } else {
            let e = b.exp_m1();
            // Near the saddle, e - b = e - log1p(e) loses its leading digits.
            let emx = if e.abs() < 0.5 { -log1pmx(e) } else { e - b };
            let sinh_half = (0.5 * b).sinh();
            dv * e - v * emx - 2.0 * w * sinh_half * sinh_half
        };
        -0.5 * t * (-2.0 * v * t).exp_m1() * p.exp()
    };

    // The integrand is log-concave, so the terms decrease away from their peak. Stop where the
    // geometric tail y ρ / (1 - ρ), with ρ = y / y_prev, no longer changes the sum.
    let mut sum = 0.0;
    for (mut k, step) in [(0, 1), (-1, -1)] {
        let mut prev = 0.0;
        while f64::from(k) > -j0 {
            let y = term(k);
            sum += y;
            let ratio = y / prev;
            if !(y / sum * ratio > f64::EPSILON * (1.0 - ratio)) {
                break;
            }
            (prev, k) = (y, k + step);
        }
    }
    mul_exp(h * sum * (1.0 + c.lo), c.hi)
}
