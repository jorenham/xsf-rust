//! Associated Jacobi polynomials (DLMF 18.30(i))

use crate::utils::{neg_one_pow, pow2};
use crate::xsf::Real;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, ldexp_f64};

// Replay in double-double if a sum cancels to below this fraction of the magnitudes of its terms:
// a coefficient denominator with α + β, both values of the state relative to either step that gave
// them, or the last step. Measured on [-1, 1]: replays about 8% of the points (13% for c < 0), and
// lowers the peak error about 100x.
const REPLAY_TOL: f64 = 1.0 / 16.0;

// Past 2^SCALE_EXP, the state is scaled by 2^-SCALE_EXP, so that it overflows only in a step that
// grows it by about 2^SCALE_EXP, and later zero coefficients can still give a finite result.
const SCALE_EXP: i32 = f64::MAX_EXP / 2;

/// `P_n^{(α,β)}(x; c)` by DLMF 18.30.3, and whether a sum cancels as in `REPLAY_TOL`
///
/// The recurrence is on the differences `d_k = p_k - p_{k-1}`, which stay small near `x = 1`:
/// `d_{k+1} = (A (x - 1) + E) p_k + C d_k`, with `t = 2m + α + β` and
/// `E = A + B - C - 1 = α (α + (α - β) / t) / ((m + 1) (m + α + β + 1))`. The first step omits
/// `C p_{-1} = 0`: `d_0 = 0` and `E = A + B - 1`.
fn recurrence<T: Real>(n: u32, alpha: T, beta: T, c: T, x: T) -> (f64, bool) {
    let [zero, half, one, two] = [0.0, 0.5, 1.0, 2.0].map(T::from_f64);
    let (s, xm1) = (alpha + beta, x - one);
    // (the replay checks are in f64)
    let size = |y: T| y.to_f64().abs();
    let ab = size(alpha) + size(beta);
    let (mut p, mut d, mut cancels, mut last, mut overflow) = (one, zero, false, false, false);
    let (mut tol_prev, mut scale, mut p_prev) = (0.0, 0, zero);
    for k in 0..n {
        let kf = f64::from(k);
        let m = c + T::from_f64(kf);
        let (t, ms1, mc) = (two * m + s, m + s + one, size(c) + kf);
        // m + 1 is exact if it cancels, by Sterbenz's lemma, but α + β is rounded
        cancels |= size(ms1) < REPLAY_TOL * (mc + ab + 1.0);
        // (α - β) / t and (m + β) / t, which are 0 and 1/2 if α = β, also at t = 0
        let (bt, ct) = if alpha == beta {
            (zero, half)
        } else {
            cancels |= size(t) < REPLAY_TOL * (2.0 * mc + ab);
            let g = one / t;
            ((alpha - beta) * g, (m + beta) * g)
        };
        // The coefficients of DLMF 18.9.2 at m
        let r = one / (two * (m + one) * ms1);
        let a = (t + one) * r * (t + two);
        let cc = two * (m + alpha) * r * (t + two) * ct;
        let e = if k == 0 {
            r * ((t * (t + two) + s * s) * half + s * (t + one) * bt)
        } else {
            two * r * alpha * (alpha + bt)
        };
        // A pole, or a denominator rounded to 0
        if !(a + cc + e).to_f64().is_finite() {
            return (f64::NAN, true);
        }
        // Past an overflow, only the poles remain to check
        if overflow {
            continue;
        }
        let (u, ep, v) = (a * xm1 * p, e * p, cc * d);
        let prev = size(p);
        let tol_mass = REPLAY_TOL * (prev + size(u) + size(ep) + size(v));
        d = u + ep + v;
        let p_old = p;
        p = p + d;
        let now = size(p);
        last = now < tol_mass;
        // (faster than `f64::max`, which handles NaN)
        let lim = if tol_mass > tol_prev {
            tol_mass
        } else {
            tol_prev
        };
        cancels |= now.max(prev) < lim;
        tol_prev = tol_mass;
        if last && (cc * p_prev == zero || now < f64::EPSILON * tol_mass) {
            // Where the step cancels below its rounding error, or C p_{k-1} = 0, the direct form
            // p_{k+1} = (A x + B) p_k - C p_{k-1}, with A x + B = (t + 1) r ((t + 2) x + sbt),
            // keeps the exact zeros of t + 1, of C p_{k-1}, and of (t + 2) x + sbt if its terms are
            // exact
            let sbt = if alpha == beta {
                zero
            } else {
                s * (alpha - beta) / t
            };
            p = (t + one) * r * ((t + two) * x + sbt) * p_old - cc * p_prev;
            d = p - p_old;
        }
        p_prev = p_old;
        if now > pow2(SCALE_EXP) {
            overflow = now == f64::INFINITY;
            let down = T::from_f64(pow2(-SCALE_EXP));
            (p, d, p_prev) = (p * down, d * down, p_prev * down);
            (tol_prev, scale) = (tol_prev * pow2(-SCALE_EXP), scale + 1);
        }
    }
    let p = ldexp_f64(p.to_f64(), SCALE_EXP.saturating_mul(scale));
    (p, (cancels || last) && !overflow)
}

/// `recurrence` at `|x|`, by `P_n^{(α,β)}(-x; c) = (-1)^n P_n^{(β,α)}(x; c)`
fn reflected<T: Real>(n: u32, alpha: f64, beta: f64, c: f64, x: f64) -> (f64, bool) {
    let (alpha, beta, x, sign) = if x < 0.0 {
        (beta, alpha, -x, neg_one_pow(n))
    } else {
        (alpha, beta, x, 1.0)
    };
    let [alpha, beta, c, x] = [alpha, beta, c, x].map(T::from_f64);
    let (p, cancels) = recurrence(n, alpha, beta, c, x);
    (p * sign, cancels)
}

/// Evaluate associated Jacobi polynomial $P_n^{(\alpha,\beta)}(x; c)$ at a point.
///
/// Not in SciPy.
///
/// # Definition
///
/// $$
/// p_{k+1} = (A_{k+c} \\, x + B_{k+c}) \\, p_k - C_{k+c} \\, p_{k-1},
/// \qquad p_{-1} = 0, \quad p_0 = 1
/// $$
///
/// where $P_n^{(\alpha,\beta)}(x; c) = p_n$, and $A_m$, $B_m$ and $C_m$ are the coefficients of
/// the recurrence of the Jacobi polynomials, see [DLMF 18.30.3] and [DLMF 18.9.2].
///
/// - $c = 0$: the Jacobi polynomials $P_n^{(\alpha,\beta)}(x)$, with $A_0$ and $B_0$ defined by
///   continuity in $\alpha$ and $\beta$
/// - $\alpha = \beta = 0$: the associated Legendre polynomials $P_n(x; c)$, see [DLMF 18.30.6]
/// - $\alpha = \beta$: $B_m = 0$, and $C_m$ takes its limit at $2m + \alpha + \beta = 0$
/// - NaN if $n < 0$, or if $A_{k+c}$, $B_{k+c}$ or $C_{k+c}$ has a pole for some $0 \le k < n$
///
/// [DLMF 18.30.3]: https://dlmf.nist.gov/18.30.E3
/// [DLMF 18.9.2]: https://dlmf.nist.gov/18.9.E2
/// [DLMF 18.30.6]: https://dlmf.nist.gov/18.30.E6
///
/// # See also
/// - [`eval_jacobi`](crate::eval_jacobi): Jacobi polynomials $P_n^{(\alpha, \beta)}$
#[must_use]
pub fn eval_assoc_jacobi(n: i32, alpha: f64, beta: f64, c: f64, x: f64) -> f64 {
    let Ok(n) = u32::try_from(n) else {
        return f64::NAN;
    };
    if c == 0.0 {
        return crate::eval_jacobi(n.cast_signed(), alpha, beta, x);
    }
    let (p, cancels) = reflected::<f64>(n, alpha, beta, c, x);
    if cancels {
        reflected::<Dd>(n, alpha, beta, c, x).0
    } else {
        p
    }
}
