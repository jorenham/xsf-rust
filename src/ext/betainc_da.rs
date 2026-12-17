use core::ops::Neg;

use crate::ext::log_betainc::log_betainc_xy;
use crate::utils::mul_exp;
use crate::xsf::cephes::consts::MACHEP;
use crate::xsf::cephes::{
    INCBET_MAXITER, betainc_xy_lambda, incbet_lambda, ln_sub_psi, ln_sub_psi_diff,
};

/// Compute the derivative of [`betainc(a, b, x)`](crate::betainc) w.r.t. `a`
///
/// # Definition
///
/// $$
/// \frac{\partial \I_x(a, b)}{\partial a}
/// = \frac{1}{\B(a, b)} \int_0^x t^{a-1} (1-t)^{b-1} \left(\ln t - \psi(a) + \psi(a+b)\right)
///   \dd t,
/// $$
///
/// where $a, b > 0$, $0 \le x \le 1$, and $\psi$ is the digamma function.
///
/// - The derivative of [`betaincc`](crate::betaincc) w.r.t. `a` is its negative.
/// - At $x = 0$ and $x = 1$ it is 0.
/// - Returns `Some(NaN)` if $a \le 0$, $b \le 0$, $a$ or $b$ is infinite, $x \notin [0, 1]$, or
///   any argument is NaN.
/// - Returns `None` if the evaluation fails numerically.
///
/// # See also
/// - [`betainc_db`]: derivative of $\I_x(a, b)$ w.r.t. `b`
/// - [`betainc`](crate::betainc): regularized incomplete beta function $\I_x(a, b)$
/// - [`digamma`](crate::digamma): digamma function $\psi(x)$
/// - [`gammainc_da`](crate::gammainc_da): derivative of $P(a, x)$ w.r.t. `a`
#[must_use]
pub fn betainc_da(a: f64, b: f64, x: f64) -> Option<f64> {
    betainc_da_xy(a, b, x, 1.0 - x)
}

/// Compute the derivative of [`betainc(a, b, x)`](crate::betainc) w.r.t. `b`
///
/// # Definition
///
/// $$
/// \frac{\partial \I_x(a, b)}{\partial b}
/// = \frac{1}{\B(a, b)} \int_0^x t^{a-1} (1-t)^{b-1} \left(\ln(1-t) - \psi(b) + \psi(a+b)\right)
///   \dd t,
/// $$
///
/// where $a, b > 0$, $0 \le x \le 1$, and $\psi$ is the digamma function.
///
/// - The derivative of [`betaincc`](crate::betaincc) w.r.t. `b` is its negative.
/// - At $x = 0$ and $x = 1$ it is 0.
/// - Returns `Some(NaN)` if $a \le 0$, $b \le 0$, $a$ or $b$ is infinite, $x \notin [0, 1]$, or
///   any argument is NaN.
/// - Returns `None` if the evaluation fails numerically.
///
/// # See also
/// - [`betainc_da`]: derivative of $\I_x(a, b)$ w.r.t. `a`
/// - [`betainc`](crate::betainc): regularized incomplete beta function $\I_x(a, b)$
/// - [`digamma`](crate::digamma): digamma function $\psi(x)$
/// - [`gammainc_da`](crate::gammainc_da): derivative of $P(a, x)$ w.r.t. `a`
#[must_use]
pub fn betainc_db(a: f64, b: f64, x: f64) -> Option<f64> {
    // I_x(a, b) = 1 - I_(1-x)(b, a) (DLMF 8.17.4)
    betainc_da_xy(b, a, 1.0 - x, x).map(Neg::neg)
}

/// `betainc_da(a, b, x)`, given `y = 1 - x`
fn betainc_da_xy(a: f64, b: f64, x: f64, y: f64) -> Option<f64> {
    if !(a > 0.0 && b > 0.0 && a.max(b) < f64::INFINITY && x >= 0.0 && y >= 0.0) {
        Some(f64::NAN)
    } else if x == 0.0 || y == 0.0 {
        Some(-0.0)
    } else {
        let lambda = incbet_lambda(a, b, x, y).hi;
        // Differentiate the tail below the mean `a / (a + b)`, using DLMF 8.17.4 above it.
        let d = if lambda >= 0.0 {
            tail_dp::<false>(a, b, x, y, lambda)
        } else {
            -tail_dp::<true>(b, a, y, x, -lambda)
        };
        // With defined arguments, NaN means that the evaluation failed.
        Some(d).filter(|d| !d.is_nan())
    }
}

/// `∂I_u(p, q)/∂p`, or `∂I_u(p, q)/∂q` if `WRT_Q`, for `u` at or below the mean
///
/// With `v = 1 - u`, this requires `lambda = p v - q u >= 0`. Here `I_u(p, q) = K W` (DLMF 8.17.8),
/// with `K = u^p v^q / (p B(p, q))` and `W = 2F1(p + q, 1; p + 1; u)`, so that the derivative is
/// `I_u(p, q) (∂ln K + ∂ln W)`.
fn tail_dp<const WRT_Q: bool>(p: f64, q: f64, u: f64, v: f64, lambda: f64) -> f64 {
    let s = p + q;
    // ∂ln K/∂p = ln u - ψ(p + 1) + ψ(p + q) and ∂ln K/∂q = ln v - ψ(q) + ψ(p + q) (DLMF 5.5.2),
    // with ψ(z) = ln z - ln_sub_psi(z) and u (p + q) = p - λ, v (p + q) = q + λ, so that the logs
    // cancel analytically near the mean.
    let dln_k = if WRT_Q {
        let r = lambda / q;
        let ln_r1 = if r.is_finite() {
            r.ln_1p()
        } else {
            lambda.ln() - q.ln()
        };
        ln_r1 + ln_sub_psi_diff(q, p)
    } else {
        let r = (lambda + 1.0) / (p + 1.0);
        let w = u * (s / (p + 1.0));
        let ln_w = if r <= 0.5 {
            (-r).ln_1p()
        } else if w.is_normal() {
            w.ln()
        } else {
            u.ln() + (s / (p + 1.0)).ln()
        };
        ln_w + ln_sub_psi(p + 1.0) - ln_sub_psi(s)
    };
    // The terms of `bfrac` are positive for `n < q`, and those of `incbd` for all `n` if `q < 1`.
    let dln_w = if q >= 1.0 {
        bfrac_dln::<WRT_Q>(p, q, u, v, lambda)
    } else {
        incbd_dln::<WRT_Q>(p, q, u, v)
    };
    let dln = dln_k + dln_w;
    let i = betainc_xy_lambda(p, q, u, v, None, true);
    if dln.is_infinite() {
        // `ln_sub_psi(z) ~ 1 / z` can overflow for a subnormal `z`.
        f64::NAN
    } else if i < f64::MIN_POSITIVE {
        // Rescale a tail below the normal range by its logarithm.
        mul_exp(dln, log_betainc_xy(p, q, u, v))
    } else {
        i * dln
    }
}

/// `∂ln W` from the TOMS 708 continued fraction `bfrac` (see `incbet_bfrac`), `W = 1 / H` with
///
/// ```text
/// H = (1 + λ) / (p + 1) + (α_1 / p) / (β_1 + α_2 / (β_2 + ...)),
/// α_n = (p + n - 1) (p + q + n - 1) n (q - n) u² / (p + 2n - 1)²,
/// β_n = n + n (q - n) u / (p + 2n - 1) + (p + n) (1 + λ + n (1 + v)) / (p + 2n + 1),
/// ```
///
/// where `α_1 / p` cancels the `p` of `α_1`.
fn bfrac_dln<const WRT_Q: bool>(p: f64, q: f64, u: f64, v: f64, lambda: f64) -> f64 {
    let (dp, dq) = if WRT_Q { (0.0, 1.0) } else { (1.0, 0.0) };
    let dlambda = dp * v - dq * u;
    let h0 = (1.0 + lambda) / (p + 1.0);
    let dh0 = (dlambda - dp * h0) / (p + 1.0);
    cf_dln(h0, dh0, |n| {
        let k = p + 2.0 * n - 1.0;
        // α_n = a1 a2 w u, with a1 = (p + n - 1) / k (1 / k for n = 1) and a2 = (p + q + n - 1) / k
        let (a1, da1) = if n == 1.0 {
            (1.0 / k, -dp / k / k)
        } else {
            ((p + n - 1.0) / k, dp * n / k / k)
        };
        let (a2, da2) = ((p + q + n - 1.0) / k, (dq * k + dp * (n - q)) / k / k);
        let w = n * (q - n) * u;
        let alpha = a1 * a2 * w * u;
        let dalpha = ((da1 * a2 + a1 * da2) * w + a1 * a2 * n * u * dq) * u;
        let e = (p + n) / (k + 2.0);
        let m = 1.0 + lambda + n * (1.0 + v);
        let beta = n + w / k + e * m;
        let dbeta = n * u * (dq - (q - n) * dp / k) / k
            + dp * (n + 1.0) / (k + 2.0) / (k + 2.0) * m
            + e * dlambda;
        [alpha, dalpha, beta, dbeta]
    })
}

/// `∂ln W` from the continued fraction of `incbd`, `W = 1 / (v H)`, where, with `k = p + 2n`,
///
/// ```text
/// H = 1 + c_1 / (1 + c_2 / (1 + ...)),
/// c_(2n+1) = -(u / v) (p + n) (q - 1 - n) / (k (k + 1)),
/// c_(2n+2) = (u / v) (n + 1) (p + q + n) / ((k + 1) (k + 2)).
/// ```
fn incbd_dln<const WRT_Q: bool>(p: f64, q: f64, u: f64, v: f64) -> f64 {
    let (dp, dq) = if WRT_Q { (0.0, 1.0) } else { (1.0, 0.0) };
    let z = u / v;
    cf_dln(1.0, 0.0, |m| {
        let n = (0.5 * (m - 1.0)).floor();
        let k = p + 2.0 * n;
        // `c = ±z r1 r2`, with the derivatives of the ratios `r1` and `r2` in closed form
        let (r1, dr1, r2, dr2) = if m % 2.0 == 1.0 {
            let f = q - 1.0 - n;
            (
                (p + n) / k,
                dp * n / k / k,
                -f / (k + 1.0),
                (dp * f - dq * (k + 1.0)) / (k + 1.0) / (k + 1.0),
            )
        } else {
            let g = n + 2.0 - q;
            (
                (n + 1.0) / (k + 1.0),
                -dp * (n + 1.0) / (k + 1.0) / (k + 1.0),
                (p + q + n) / (k + 2.0),
                (dq * (k + 2.0) + dp * g) / (k + 2.0) / (k + 2.0),
            )
        };
        [z * r1 * r2, z * (dr1 * r2 + r1 * dr2), 1.0, 0.0]
    })
}

/// `-∂H / H` for `H = h0 + α_1 / (β_1 + α_2 / (β_2 + ...))`, or NaN if it needs more than
/// `INCBET_MAXITER` terms
///
/// The arguments are `dh0 = ∂h0` and `term(n) = [α_n, ∂α_n, β_n, ∂β_n]`.
///
/// Steed's algorithm, differentiated term by term as in \[1\]: with `D_0 = 0`, the differences of
/// the convergents are
///
/// ```text
/// D_n = 1 / (β_n + α_n D_(n-1)),
/// Δ_1 = α_1 D_1,
/// Δ_n = -α_n D_(n-1) D_n Δ_(n-1).
/// ```
///
/// As in `incbet_bfrac`, the successive differences are summed in pairs, `Δ_(n-1) β_n D_n`.
///
/// \[1\] R. J. Boik and J. F. Robison-Cox, "Derivatives of the incomplete beta function", J. Stat.
/// Softw. 3(1) (1998).
fn cf_dln(h0: f64, dh0: f64, term: impl Fn(f64) -> [f64; 4]) -> f64 {
    let (mut h, mut dh) = (h0, dh0);
    let (mut d, mut dd) = (0.0, 0.0);
    let (mut delta, mut ddelta) = (0.0, 0.0);
    let mut n = 1.0;
    while n <= INCBET_MAXITER {
        let [alpha, dalpha, beta, dbeta] = term(n);
        let d_next = (beta + alpha * d).recip();
        let dd_next = -d_next * d_next * (dbeta + dalpha * d + alpha * dd);
        if n % 2.0 == 0.0 {
            let m = beta * d_next;
            let dm = dbeta * d_next + beta * dd_next;
            h += delta * m;
            dh += ddelta * m + delta * dm;
        }
        (delta, ddelta) = if n == 1.0 {
            (alpha * d_next, dalpha * d_next + alpha * dd_next)
        } else {
            let r = -alpha * d * d_next;
            let dr = -(dalpha * d * d_next + alpha * (dd * d_next + d * dd_next));
            (r * delta, dr * delta + r * ddelta)
        };
        (d, dd) = (d_next, dd_next);
        if n % 2.0 == 0.0 && delta.abs() <= MACHEP * h.abs() && ddelta.abs() <= MACHEP * dh.abs() {
            return -dh / h;
        }
        n += 1.0;
    }
    f64::NAN
}
