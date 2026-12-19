use core::f64::consts::{LN_2, TAU};

use crate::consts::SQRT_TAU;
use crate::ext::split_exp;
use crate::utils::pow2;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::{DoubleDouble, frexp_f64, ldexp_f64};
use crate::xsf::cloggamma;
use crate::{exprel, gammaln};

/// Regular Coulomb wave function $F_\ell(\eta, \rho)$
///
/// # Definition
///
/// $$
/// F_\ell(\eta, \rho)
/// = C_\ell(\eta) \rho^{\ell+1} e^{-i\rho} M(\ell + 1 - i\eta, 2\ell + 2, 2i\rho),
/// \quad
/// C_\ell(\eta) = \frac{2^\ell e^{-\pi\eta/2} \abs{\Gamma(\ell + 1 + i\eta)}}{\Gamma(2\ell + 2)},
/// $$
///
/// where $M(a, b, z)$ is Kummer's confluent hypergeometric function [^DLMF].
///
/// - At $\rho = 0$ it is 0.
/// - Returns `Some(NaN)` if $\ell \le -1/2$, $\rho < 0$, any argument is infinite, or any
///   argument is NaN.
/// - Returns `None` if the evaluation fails numerically.
///
/// # See also
/// - [`coulomb_g`]: irregular Coulomb wave function $G_\ell(\eta, \rho)$
/// - [`coulomb_f_prime`]: derivative of $F_\ell(\eta, \rho)$ w.r.t. $\rho$
/// - [`hyp1f1`](crate::hyp1f1): Kummer's confluent hypergeometric function $M(a, b, z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/33.2.E4>.
#[must_use]
pub fn coulomb_f(l: f64, eta: f64, rho: f64) -> Option<f64> {
    coulomb(l, eta, rho).map(|c| c.f)
}

/// Irregular Coulomb wave function $G_\ell(\eta, \rho)$
///
/// # Definition
///
/// $$
/// G_\ell(\eta, \rho) + i F_\ell(\eta, \rho)
/// = e^{i\theta_\ell} (-2i\rho)^{\ell+1+i\eta} U(\ell + 1 + i\eta, 2\ell + 2, -2i\rho),
/// $$
///
/// where $\theta_\ell = \rho - \eta \ln(2\rho) - \ell\pi/2 + \arg\Gamma(\ell + 1 + i\eta)$, $U$ is
/// Tricomi's confluent hypergeometric function, and $F_\ell$ is the regular Coulomb wave function
/// [^DLMF].
///
/// - At $\rho = 0$ it is the limit, which can be $+\infty$.
/// - Returns `Some(NaN)` if $\ell \le -1/2$, $\rho < 0$, any argument is infinite, or any
///   argument is NaN.
/// - Returns `None` if the evaluation fails numerically.
///
/// # See also
/// - [`coulomb_f`]: regular Coulomb wave function $F_\ell(\eta, \rho)$
/// - [`coulomb_g_prime`]: derivative of $G_\ell(\eta, \rho)$ w.r.t. $\rho$
/// - [`hypu`](crate::hypu): Tricomi's confluent hypergeometric function $U(a, b, x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/33.2.E8>.
#[must_use]
pub fn coulomb_g(l: f64, eta: f64, rho: f64) -> Option<f64> {
    coulomb(l, eta, rho).map(|c| c.g)
}

/// Derivative of [`coulomb_f(l, eta, rho)`](coulomb_f) w.r.t. `rho`
///
/// # Definition
///
/// $$
/// F_\ell\'(\eta, \rho) = \frac{\partial F_\ell(\eta, \rho)}{\partial \rho},
/// $$
///
/// where $F_\ell$ is the regular Coulomb wave function [^DLMF].
///
/// - At $\rho = 0$ it is the limit, which can be $+\infty$.
/// - Returns `Some(NaN)` if $\ell \le -1/2$, $\rho < 0$, any argument is infinite, or any
///   argument is NaN.
/// - Returns `None` if the evaluation fails numerically.
///
/// # See also
/// - [`coulomb_f`]: regular Coulomb wave function $F_\ell(\eta, \rho)$
/// - [`coulomb_g_prime`]: derivative of $G_\ell(\eta, \rho)$ w.r.t. $\rho$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/33.2.E4>.
#[must_use]
pub fn coulomb_f_prime(l: f64, eta: f64, rho: f64) -> Option<f64> {
    coulomb(l, eta, rho).map(|c| c.fp)
}

/// Derivative of [`coulomb_g(l, eta, rho)`](coulomb_g) w.r.t. `rho`
///
/// # Definition
///
/// $$
/// G_\ell\'(\eta, \rho) = \frac{\partial G_\ell(\eta, \rho)}{\partial \rho},
/// $$
///
/// where $G_\ell$ is the irregular Coulomb wave function [^DLMF].
///
/// - At $\rho = 0$ it is the limit, which can be $\pm\infty$.
/// - Returns `Some(NaN)` if $\ell \le -1/2$, $\rho < 0$, any argument is infinite, or any
///   argument is NaN.
/// - Returns `None` if the evaluation fails numerically.
///
/// # See also
/// - [`coulomb_g`]: irregular Coulomb wave function $G_\ell(\eta, \rho)$
/// - [`coulomb_f_prime`]: derivative of $F_\ell(\eta, \rho)$ w.r.t. $\rho$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/33.2.E8>.
#[must_use]
pub fn coulomb_g_prime(l: f64, eta: f64, rho: f64) -> Option<f64> {
    coulomb(l, eta, rho).map(|c| c.gp)
}

/// Bound on the terms of each continued fraction, series and recurrence
const MAXITER: u32 = 1 << 16;

/// Below this `rho`, the continued fraction for `H⁺'/H⁺` (DLMF 33.8.2) needs about `40 / rho`
/// terms, and Taylor steps from `rho = 1` (DLMF 33.23(iii)) are cheaper and more accurate.
const RHO_TAYLOR: f64 = 1.0;

/// The largest accepted relative error of `F` at `l0` in units of `f64::EPSILON`, as estimated from
/// the cancellation in Steed's method or in the power series of `F`: 2^12, from which on
/// `docs/accuracy.md` flags an error
const MAX_LOSS: f64 = pow2(12);

/// `F_l`, `G_l` and their derivatives w.r.t. `rho`
struct Coulomb {
    f: f64,
    g: f64,
    fp: f64,
    gp: f64,
}

/// All four Coulomb wave functions, or `None` if the evaluation fails
fn coulomb(l: f64, eta: f64, rho: f64) -> Option<Coulomb> {
    if !(l > -0.5 && l.is_finite() && eta.is_finite() && rho >= 0.0 && rho.is_finite()) {
        let nan = f64::NAN;
        return Some(Coulomb {
            f: nan,
            g: nan,
            fp: nan,
            gp: nan,
        });
    }
    if rho == 0.0 {
        return Some(at_zero(l, eta));
    }
    let (f, sign) = cf1(l, eta, rho)?;

    // Recur F down to l0 in (-1/2, 1), the stable direction (DLMF 33.23(iv)), from F_l = sign, with
    // DLMF 33.4.3 and 33.4.4, scaled by 2^-exp.
    let n = l.floor().max(0.0);
    if n > f64::from(MAXITER) {
        return None;
    }
    let l0 = l - n;
    let (mut fk, mut fpk, mut exp) = (sign, sign * f, 0);
    for j in (1..=n as u32).rev() {
        let (r, s) = coefficients(l0 + f64::from(j), eta, rho);
        let fm = (s * fk + fpk) / r;
        let (m, e) = frexp_f64(fm);
        fpk = ldexp_f64(s * fm - r * fk, -e);
        fk = m;
        exp += e;
    }

    let c0 = if rho >= RHO_TAYLOR {
        at_l0(l0, eta, rho, fpk / fk, fk)?
    } else {
        at_small_rho(l0, eta, rho)?
    };
    // The recurrence gives F_l / F_l0, here from F or F' at l0, whichever is the larger fraction of
    // its modulus (DLMF 33.3.1), as their errors are relative to it.
    let scale = if (c0.f / c0.f.hypot(c0.g)).abs() >= (c0.fp / c0.fp.hypot(c0.gp)).abs() {
        c0.f / fk
    } else {
        c0.fp / fpk
    };

    // Recur G up from l0, the stable direction, with DLMF 33.4.4 and 33.4.3.
    let (mut g, mut gp) = (c0.g, c0.gp);
    for j in 1..=n as u32 {
        let (r, s) = coefficients(l0 + f64::from(j), eta, rho);
        let g_prev = g;
        g = (s * g - gp) / r;
        gp = r * g_prev - s * g;
        if g.is_infinite() {
            break;
        }
    }
    // F_l' is scaled separately, as F_l can underflow where F_l' does not.
    let c = Coulomb {
        f: ldexp_f64(scale * sign, -exp),
        g,
        fp: ldexp_f64(scale * sign * f, -exp),
        gp,
    };
    // With valid arguments, NaN means that the evaluation failed.
    if [c.f, c.g, c.fp, c.gp].iter().any(|v| v.is_nan()) {
        None
    } else {
        Some(c)
    }
}

/// The limits at `rho = 0`, from `F ~ C rho^(l+1)` and `G ~ rho^-l / ((2l + 1) C)` (DLMF 33.5.1,
/// 33.5.2), and for `l = 0` from `G' ~ 2η ln(rho) / C` (DLMF 33.6.5)
fn at_zero(l: f64, eta: f64) -> Coulomb {
    let inf = f64::INFINITY;
    if l == 0.0 {
        let (c, e) = norm(0.0, eta);
        let gp = if eta == 0.0 { -0.0 } else { inf.copysign(-eta) };
        Coulomb {
            f: 0.0,
            g: ldexp_f64(c.recip(), -e),
            fp: ldexp_f64(c, e),
            gp,
        }
    } else if l > 0.0 {
        Coulomb {
            f: 0.0,
            g: inf,
            fp: 0.0,
            gp: -inf,
        }
    } else {
        Coulomb {
            f: 0.0,
            g: 0.0,
            fp: inf,
            gp: inf,
        }
    }
}

/// `(R_k, S_k)` of the recurrences DLMF 33.4.1
fn coefficients(k: f64, eta: f64, rho: f64) -> (f64, f64) {
    let e = eta / k;
    (e.hypot(1.0), k / rho + e)
}

/// `F_l'/F_l` and the sign of `F_l`, from the continued fraction DLMF 33.8.1 by the modified Lentz
/// method
fn cf1(l: f64, eta: f64, rho: f64) -> Option<(f64, f64)> {
    let mut k = l + 1.0;
    let e = eta / k;
    // Scale the Lentz floor with |e| so a / c fits for h = 0 and finite a = -(1 + e²).
    let tiny = f64::MIN_POSITIVE.sqrt() * e.abs().max(1.0);
    let mut h = k / rho + e;
    if h == 0.0 {
        h = tiny;
    }
    let (mut c, mut d, mut sign) = (h, 0.0, 1.0);
    for _ in 0..MAXITER {
        // a_k = -R_k^2, b_k = T_k = S_k + S_(k+1)
        let e = eta / k;
        let a = -(1.0 + e * e);
        let b = (2.0 * k + 1.0) * (rho.recip() + e / (k + 1.0));
        k += 1.0;
        d = b + a * d;
        c = b + a / c;
        if d == 0.0 {
            d = tiny;
        }
        if c == 0.0 {
            c = tiny;
        }
        d = d.recip();
        let delta = c * d;
        h *= delta;
        if !h.is_finite() {
            return None;
        }
        // The denominators are the ratios F_(k-1)/F_k, and F_k > 0 for large k.
        if d < 0.0 {
            sign = -sign;
        }
        if (delta - 1.0).abs() <= f64::EPSILON {
            return Some((h, sign));
        }
    }
    None
}

/// `(p, q)` with `p + iq = H⁺'/H⁺ = (G' + iF')/(G + iF)`, from the continued fraction DLMF 33.8.2
///
/// Its length is found by Steed's algorithm, and its value is then summed backward, which is more
/// accurate.
fn cf2(l: f64, eta: f64, rho: f64) -> Option<(f64, f64)> {
    let (a, b) = (c64(1.0 + l, eta), c64(-l, eta));
    let num = |k: f64| (a + k) * (b + k);
    let den = |k: f64| c64(2.0 * (rho - eta), 2.0 * (k + 1.0));
    // The denominators have imaginary parts of at least 2, so a plain division is safe.
    let recip = |z: C64| z.conj() * z.norm_sqr().recip();
    let c = 1.0 - eta / rho;
    // p + iq = ic + i t / rho, with t = num(0) / (den(0) + num(1) / (den(1) + ...))
    let pq = |t: C64| (-t.im / rho, c + t.re / rho);

    let mut d = recip(den(0.0));
    let mut delta = num(0.0) * d;
    let mut t = delta;
    let mut n = 0;
    loop {
        let (p, q) = pq(t);
        if delta.l1_norm() <= f64::EPSILON * rho * (p.abs() + q.abs()) {
            break;
        }
        n += 1;
        if n > MAXITER {
            return None;
        }
        let k = f64::from(n);
        d = recip(den(k) + num(k) * d);
        delta *= den(k) * d - 1.0;
        t += delta;
    }
    let t = (0..=n).rev().fold(C64::ZERO, |t, k| {
        let k = f64::from(k);
        num(k) * recip(den(k) + t)
    });
    Some(pq(t))
}

/// The functions at `l0` from `f = F'/F` and the sign of `F`, by Steed's method (DLMF 33.8.4 -
/// 33.8.6), or by the power series of `F` (DLMF 33.6.1) inside the turning point (DLMF 33.2.2)
fn at_l0(l0: f64, eta: f64, rho: f64, f: f64, sign: f64) -> Option<Coulomb> {
    let (p, q) = cf2(l0, eta, rho)?;
    // Inside the turning point, q = 1/(F² + G²) cancels in the continued fraction, and Steed's F
    // has a relative error of about (|p| + q) / q ε.
    let steed_loss = if q > 0.0 {
        (p.abs() + q) / q
    } else {
        f64::INFINITY
    };
    let turning_point = eta + (eta * eta + l0 * (l0 + 1.0)).sqrt();
    let from_series = (rho < turning_point)
        .then(|| series(l0, eta, rho))
        .flatten()
        .filter(|&(_, _, loss)| loss < steed_loss);
    let (f0, g0, loss) = if let Some((f0, _, loss)) = from_series {
        // DLMF 33.2.12 with G' = pG - qF
        (f0, (1.0 - q * f0 * f0) / (f0 * (f - p)), loss)
    } else {
        let f0 = ((f - p) * (f - p) / q + q).sqrt().recip().copysign(sign);
        (f0, (f - p) / q * f0, steed_loss)
    };
    if !(loss <= MAX_LOSS) {
        return None;
    }
    Some(Coulomb {
        f: f0,
        g: g0,
        fp: f * f0,
        gp: p * g0 - q * f0,
    })
}

/// The functions at `l0` and `rho < RHO_TAYLOR`, with `G` from `RHO_TAYLOR` by Taylor steps, the
/// stable direction for `G` (DLMF 33.23(iii))
fn at_small_rho(l0: f64, eta: f64, rho: f64) -> Option<Coulomb> {
    let (f1, sign) = cf1(l0, eta, RHO_TAYLOR)?;
    let c1 = at_l0(l0, eta, RHO_TAYLOR, f1, sign)?;
    let [g, gp] = taylor(l0, eta, rho, [c1.g, c1.gp]);
    // The Taylor steps have an error relative to the modulus, too large for F where it is
    // recessive, and there its power series is accurate.
    let [f, fp] = match series(l0, eta, rho) {
        Some((f, fp, loss)) if loss * f.abs() < f.hypot(g) => [f, fp],
        _ => taylor(l0, eta, rho, [c1.f, c1.fp]),
    };
    Some(Coulomb { f, g, fp, gp })
}

/// `(w, w')` at `rho` of a solution of DLMF 33.2.1 at `l0` with `(w, w')` at `RHO_TAYLOR`
fn taylor(l0: f64, eta: f64, rho: f64, mut w: [f64; 2]) -> [f64; 2] {
    let lambda = l0 * (l0 + 1.0);
    let mut r = RHO_TAYLOR;
    while r > rho {
        // Each step stays within half the distance to the singularity at 0, and within a radian of
        // the local oscillation.
        let local = (lambda + (2.0 * eta - r) * r).abs().sqrt();
        let last = 1.0 - rho / r;
        let beta = 0.5_f64.min(local.recip()).min(last);
        w = taylor_step(lambda, eta, r, beta, w);
        r = if beta == last { rho } else { r * (1.0 - beta) };
    }
    w
}

/// `(w, w')` at `r (1 - beta)` of a solution of DLMF 33.2.1 with `(w, w')` at `r`, from its Taylor
/// series about `r`, for `0 < beta <= 1/2`
fn taylor_step(lambda: f64, eta: f64, r: f64, beta: f64, [w, wp]: [f64; 2]) -> [f64; 2] {
    // With d_m = w^(m)(r) r^m / m!, ρ² w'' = (λ + 2ηρ - ρ²) w gives
    //   (m+1)(m+2) d_(m+2) = (v0 - m(m-1)) d_m - 2m(m+1) d_(m+1) + v1 d_(m-1) - r² d_(m-2)
    let v0 = lambda + (2.0 * eta - r) * r;
    let v1 = 2.0 * (eta - r) * r;
    let u = -beta;
    // d = [d_(m-2), d_(m-1), d_m, d_(m+1)]
    let mut d = [0.0, 0.0, w, wp * r];
    let (mut val, mut der) = (w + d[3] * u, d[3]);
    let mut um = u;
    let mut small = 0;
    for m in 0..MAXITER {
        let m = f64::from(m);
        let next = ((v0 - m * (m - 1.0)) * d[2] - 2.0 * m * (m + 1.0) * d[3] + v1 * d[1]
            - r * r * d[0])
            / ((m + 1.0) * (m + 2.0));
        d = [d[1], d[2], d[3], next];
        let dder = (m + 2.0) * next * um;
        um *= u;
        let dval = next * um;
        val += dval;
        der += dder;
        let converged =
            dval.abs() <= f64::EPSILON * val.abs() && dder.abs() <= f64::EPSILON * der.abs();
        small = if converged { small + 1 } else { 0 };
        // Every coefficient in d can contribute to the next term.
        if small == d.len() {
            break;
        }
    }
    [val, der / r]
}

/// `F` and `F'` at `l` from the power series DLMF 33.6.1 and 33.6.2, and the ratio of the sum of
/// the absolute terms of `F` to its absolute value
fn series(l: f64, eta: f64, rho: f64) -> Option<(f64, f64, f64)> {
    // t_n = A_(l+1+n) ρ^n, with n (n + 2l + 1) t_n = 2ηρ t_(n-1) - ρ² t_(n-2) (DLMF 33.6.3)
    let (mut t0, mut t1) = (1.0, eta * rho / (l + 1.0));
    let mut sum = t0 + t1;
    let mut abs_sum = t0.abs() + t1.abs();
    let mut sum_prime = (l + 1.0) * t0 + (l + 2.0) * t1;
    for n in 2..MAXITER {
        let n = f64::from(n);
        let t2 = (2.0 * eta * rho * t1 - rho * rho * t0) / (n * (n + 2.0 * l + 1.0));
        sum += t2;
        abs_sum += t2.abs();
        sum_prime += (n + l + 1.0) * t2;
        (t0, t1) = (t1, t2);
        // The terms decrease once n (n + 2l + 1) exceeds 2|η|ρ + ρ².
        let decreasing = n * (n + 2.0 * l + 1.0) > (2.0 * eta.abs() + rho) * rho;
        if decreasing && t0.abs() + t1.abs() <= f64::EPSILON * sum.abs() {
            let (c, e) = norm(l, eta);
            // C_l can underflow on its own, and the sums can be near overflow.
            let (m, k) = frexp_f64(c * rho.powf(l + 1.0));
            let f = ldexp_f64(m * sum, e + k);
            let fp = ldexp_f64(m * sum_prime / rho, e + k);
            return Some((f, fp, abs_sum / sum.abs()));
        }
    }
    None
}

/// `(c, e)` with `C_l(eta) = c 2^e` (DLMF 33.2.5), from `C_0(eta)` (DLMF 33.2.6)
fn norm(l: f64, eta: f64) -> (f64, i32) {
    // C_0² = x / (e^x - 1) = e^-x / exprel(-x) with x = 2πη, and e^(-x/2) from πη in double-double,
    // as e^(-x/2) amplifies the rounding error of x/2 by x/2.
    let x = TAU * eta;
    if x.is_infinite() {
        return (SQRT_TAU * (-eta).max(0.0).sqrt(), 0);
    }
    let (r, e) = split_exp(-DoubleDouble::FRAC_PI_2.mul_pwr2(2.0) * eta.max(0.0), 0);
    let c0 = r.exp().hi / exprel(-x.abs()).sqrt();
    // C_l / C_0 = 2^l |Γ(l + 1 + iη) / Γ(1 + iη)| / Γ(2l + 2), which is 1 at l = 0
    if l == 0.0 {
        return (c0, e);
    }
    let ln_gamma_ratio = (cloggamma(c64(1.0 + l, eta)) - cloggamma(c64(1.0, eta))).re;
    let ratio = (l * LN_2 + ln_gamma_ratio - gammaln(2.0 * l + 2.0)).exp();
    (c0 * ratio, e)
}
