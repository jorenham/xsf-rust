use core::f64::consts::{FRAC_1_PI, PI};

use crate::ext::quadpack::{REL_ROUNDOFF_FLOOR, quad, quad_unimodal};
use crate::{bessel_j, bessel_y, cospi, gammaln, rgamma, sinc, sinpi};

/// Order-to-argument ratio where DLMF 11.10.15/16 and the Maclaurin series cancel equally:
/// root of `r * acosh(r) - sqrt(r^2 - 1) = sqrt(r^2 + 1) - r * asinh(r)`.
const SERIES_RATIO: f64 = 1.345_556_939_983_632_4;

/// Anger function $\mathbf{J}_\nu(x)$ for real order and real argument
///
/// # Definition
///
/// $$ \mathbf{J}_\nu(x) = \frac{1}{\pi} \int_0^\pi \cos(\nu\theta - x\sin\theta) \dd\theta, $$
///
/// where $\nu$ is the real order and $x$ is the real argument [^DLMF].
///
/// - For integer order $\nu = n$, $\mathbf{J}_n(x) = J_n(x)$ ([`bessel_j`]).
/// - NaN inputs return NaN.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/11.10.E1>.
///
/// # See also
/// - [`weber_e`]: Weber function $\mathbf{E}_\nu(x)$
/// - [`bessel_j`]: Bessel function of the first kind $J_\nu(z)$
/// - [`bessel_y`]: Bessel function of the second kind $Y_\nu(z)$
/// - [`struve_h`](crate::struve_h): Struve function $H_\nu(x)$
#[must_use]
pub fn anger_j(v: f64, x: f64) -> f64 {
    if !(v.is_finite() && x.is_finite()) {
        nonfinite(v, x)
    } else {
        // DLMF 11.10.12: J_v(-x) = J_{-v}(x).
        let (v, x) = if x < 0.0 { (-v, -x) } else { (v, x) };
        let sv = sinpi(v);
        if sv == 0.0 {
            // DLMF 11.10.15 at integer order: J_n(x) matches bessel_j(n, x) exactly.
            bessel_j(v, x)
        } else if v < 0.0 && in_wedge(-v, x) {
            // DLMF 11.10.1 minus J_m(x) to preserve accuracy near integer orders.
            let m = v.round();
            let d = v - m;
            let amp = 2.0 * (0.5 * PI * d.abs()).sin();
            let f = |t: f64| 2.0 * (0.5 * d * t).sin() * ((m + 0.5 * d) * t - x * t.sin()).sin();
            bessel_j(m, x) - direct_quad(-v, x, amp, f)
        } else if x <= 1.0 || (v < 0.0 && -v > SERIES_RATIO * x) {
            // DLMF 11.10.8 Maclaurin series.
            let u = 0.5 * v.abs();
            cospi(0.5 * v) * series_sum(u, x, 1.0) + sinpi(0.5 * v) * series_sum(u, x, 1.5)
        } else {
            // DLMF 11.10.15.
            bessel_j(v, x) + sv * anger_a(v, x)
        }
    }
}

/// Weber function $\mathbf{E}_\nu(x)$ for real order and real argument
///
/// # Definition
///
/// $$ \mathbf{E}_\nu(x) = \frac{1}{\pi} \int_0^\pi \sin(\nu\theta - x\sin\theta) \dd\theta, $$
///
/// where $\nu$ is the real order and $x$ is the real argument [^DLMF].
///
/// - For order $\nu = 0$, $\mathbf{E}_0(x) = -H_0(x)$ ([`struve_h`](crate::struve_h)).
/// - NaN inputs return NaN.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/11.10.E2>.
///
/// # See also
/// - [`anger_j`]: Anger function $\mathbf{J}_\nu(x)$
/// - [`bessel_j`]: Bessel function of the first kind $J_\nu(z)$
/// - [`bessel_y`]: Bessel function of the second kind $Y_\nu(z)$
/// - [`struve_h`](crate::struve_h): Struve function $H_\nu(x)$
#[must_use]
pub fn weber_e(v: f64, x: f64) -> f64 {
    if !(v.is_finite() && x.is_finite()) {
        nonfinite(v, x)
    } else {
        // DLMF 11.10.12: E_v(-x) = -E_{-v}(x).
        let (v, x, sign) = if x < 0.0 { (-v, -x, -1.0) } else { (v, x, 1.0) };
        let av = v.abs();
        let val = if in_wedge(av, x) {
            // DLMF 11.10.2 direct integral where Bessel and series both cancel.
            direct_quad(av, x, 1.0, |t| (v * t - x * t.sin()).sin())
        } else if x <= 1.0 || av > SERIES_RATIO * x {
            // DLMF 11.10.9 Maclaurin series.
            let u = 0.5 * av;
            sinpi(0.5 * v) * series_sum(u, x, 1.0) - cospi(0.5 * v) * series_sum(u, x, 1.5)
        } else {
            // DLMF 11.10.16. Skip A_v when cos(pi*v) == 0 (half-integer order).
            let cv = cospi(v);
            let term_v = if cv == 0.0 { 0.0 } else { cv * anger_a(v, x) };
            -bessel_y(v, x) - term_v - anger_a(-v, x)
        };
        sign * val
    }
}

/// Non-finite inputs: NaN or (inf, inf) -> NaN; one infinite argument -> 0 (Riemann-Lebesgue /
/// DLMF 11.11.1-2).
fn nonfinite(v: f64, x: f64) -> f64 {
    if v.is_infinite() != x.is_infinite() && !v.is_nan() && !x.is_nan() {
        0.0
    } else {
        f64::NAN
    }
}

/// True in the turning-point wedge where both DLMF 11.10.15/16 and the Maclaurin series cancel
/// worse than the direct integral's `O(|v| + x)` conditioning.
fn in_wedge(av: f64, x: f64) -> bool {
    av > x && x > 1.0 && {
        let r = av / x;
        let c = if r > SERIES_RATIO {
            r.hypot(1.0) - r * r.asinh()
        } else {
            r * r.acosh() - ((r - 1.0) * (r + 1.0)).sqrt()
        };
        x * c > (av + x).ln()
    }
}

/// Direct quadrature of an oscillatory integrand of amplitude `amp` over `[0, pi]`.
fn direct_quad(av: f64, x: f64, amp: f64, f: impl Fn(f64) -> f64) -> f64 {
    // At most one cycle per chunk so `quad` converges in ~1 panel in O(|v| + x).
    let n = ((av + x) / 2.0).ceil() as usize;
    let nf = n as f64;
    let epsabs = 2.0 * REL_ROUNDOFF_FLOOR * amp * (PI / nf);
    let piece =
        |k: usize| quad(&f, PI * (k as f64 / nf), PI * ((k + 1) as f64 / nf), epsabs, 0.0).0;
    FRAC_1_PI * (0..n).map(piece).sum::<f64>()
}

/// Associated Anger-Weber function `A_v(x) = (1/pi) int_0^inf exp(-v*t - x*sinh(t)) dt` for
/// `x > 0` (DLMF 11.10.4).
fn anger_a(v: f64, x: f64) -> f64 {
    let cubic = (6.0 / x).cbrt();
    let (mode, width) = if v < -x {
        let curv = (-v - x).sqrt() * (-v + x).sqrt();
        ((-v / x).acosh(), curv.sqrt().recip().min(cubic))
    } else {
        (0.0, (1.0 / (v + x)).min(cubic))
    };
    let f = |t: f64| (-v * t - x * t.sinh()).exp();
    FRAC_1_PI * quad_unimodal(f, 0.0, f64::INFINITY, mode, width, 2.0 * REL_ROUNDOFF_FLOOR)
}

/// One series of DLMF 11.10.10-11 for `u = |v|/2 >= 0` and `a` in `{1.0, 1.5}`.
fn series_sum(u: f64, x: f64, a: f64) -> f64 {
    let (hx, hx2) = (0.5 * x, 0.25 * x * x);
    let (t0, pref) = if a == 1.0 {
        (sinc(u), 1.0)
    } else {
        (sinc(0.5 - u) / (0.5 + u), hx)
    };
    let step = |mut t: f64, mut m: f64, limit: f64, stop_early: bool| {
        let mut s = t;
        while m < limit && t != 0.0 {
            let r = -hx2 / ((m - u) * (m + u));
            t *= r;
            s += t;
            m += 1.0;
            if stop_early && r.abs() < 1.0 && t.abs() <= s.abs() * f64::EPSILON {
                break;
            }
        }
        s
    };
    // Split at n = max(0, round(u + 1 - a)) so n + a - u in [0.5, 1.5] avoids Gamma poles.
    let n = (u + 1.5 - a).floor().max(0.0);
    let sum = if n == 0.0 {
        step(t0, a, f64::INFINITY, true)
    } else {
        let sign = if n % 2.0 == 0.0 { 1.0 } else { -1.0 };
        let tn = if n + a + u <= 170.0 {
            let p = hx.powi(n as i32);
            sign * (p * rgamma(n + a + u)) * (p * rgamma(n + a - u))
        } else {
            sign * (2.0 * n * hx.ln() - gammaln(n + a + u) - gammaln(n + a - u)).exp()
        };
        step(t0, a, n + a - 1.0, tn == 0.0) + step(tn, n + a, f64::INFINITY, true)
    };
    pref * sum
}
