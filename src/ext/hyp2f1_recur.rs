//! The Gauss hypergeometric function `F(a, b; c; x)` for real `x < 1` and large real parameters,
//! by backward recurrence in `c`. Not a port: `hyp2f1` (in `cephes/hyp2f1.rs`) tries it first for
//! large parameters, where its series and transformations can lose all precision, for a tiny
//! negative `a` or `b`, near a negative integer `a`, `b`, `c - a` or `c - b`, and near an integer
//! `b - a` or `c - a - b` (the log case of steps 4 and 5).
//!
//! # Algorithm
//!
//! 1. Write `F(a, b; c; x) = (1 - x)^s (1 - z)^p F(p, q; c; z)` with `z <= 0` (DLMF 15.8.1), in 4
//!    combinations (these and the same with `a` and `b` swapped):
//!    - for `x < 0`: `z = x`, and `(p, q, s)` is `(a, b, -a)` or `(c - a, c - b, -b)`
//!    - for `0 < x < 1`: `z = x / (x - 1)`, and `(p, q, s)` is `(a, c - b, 0)` or
//!      `(c - a, b, c - a - b)`
//!
//! 2. Sum `(1 - z)^p F(p, q; C; z) = F(p, C - q; C; w)` (DLMF 15.8.1) at `C = c`, with
//!    `w = z / (z - 1)` (so `0 <= w < 1`, and `w = x` if `x > 0`).
//!    - It cancels little if `C > max(0, q)`, and `p >= 0` or `|p|` is small.
//!    - The twins `(p, q)` and `(c - q, c - p)` share this series.
//!    - If `p = -n` is a negative integer (with `n <= HYP2F1_RECUR_MAXITER`), its terms can
//!      alternate in sign and cancel. So unless its sum or that of `F(-n, q; c; z)` is within
//!      `HYP2F1_ETHRESH`, we also recur up in the degree (DLMF 15.5.11), for `F(-n, c - q; c; w)`
//!      and the form (DLMF 15.8.7)
//!      `F(-n, q; c; z) = (c - q)_n / (c)_n F(-n, q; q - c - n + 1; 1 - z)`, often more stable if
//!      `c < 0`. If neither is within `HYP2F1_ETHRESH` either, e.g. near a root, we also sum
//!      `F(-n, c - q; c; w)` in double-double. The best of these is returned if its error bound is
//!      at most `HYP2F1_RECUR_TOL`.
//!
//! 3. If `c <= max(0, q)` and that loses too much precision, also sum it at `C = c + n` and
//!    `C = c + n + 1`, with the smallest `n` with `c + n > max(0, q)`, and recur down to `C = c`
//!    (DLMF 15.5.18).
//!    - For `Re z < 1/2`, `F(p, q; c + n; z)` is minimal as `n -> inf` (Gil, Segura and Temme
//!      2007, sec. 3.2), so this is stable for `c + n` much larger than `|p|` and `|q|`.
//!    - In between, it can be unstable (Deano and Segura 2007), so `recur_down` bounds its error.
//!
//! 4. For `x < -1`, first try the 1/x transformation (DLMF 15.8.2), with `w = 1 / (1 - x)`, as for
//!    large `|x|` the series of step 2 take about `|p| |x|` terms.
//!    - If the Pfaff series has positive terms and `w <= |1/x|`, while the nonterminating
//!      reciprocal series is expected to cancel too much, the 4 combinations come first instead,
//!      and the 1/x transformation follows only if their error bounds exceed `HYP2F1_RECUR_TOL`.
//!    - Else the 4 combinations follow only if the error bound of the 1/x transformation exceeds
//!      `HYP2F1_ETHRESH`.
//!    - If `b - a` is not an integer and `a` or `c - b` is a non-positive integer, the term of `b`
//!      is 0 (at a pole of its Gamma factors).
//!    - If `b - a` is near an integer (a pole of its Gamma factors), its two terms combined come
//!      first (DLMF 15.8.9 at an integer, see `recip_log`).
//!
//! 5. If `-1 <= x < 0.9` and all error bounds so far exceed `HYP2F1_RECUR_TOL`, also try the same
//!    transformation of `F(a, b; c; x)` if `x < 0` (i.e. DLMF 15.8.3), or of the Pfaff form
//!    `(1 - x)^-b F(c - a, b; c; x / (x - 1))` if `0 < x < 1` (i.e. the 1 - x transformation,
//!    DLMF 15.8.4), with series in `w = 1 / (1 - x)` or `w = 1 - x`.
//!    - The 4 combinations can all cancel if `a` and `b` are large with opposite signs and
//!      `0 < x < 1` (or with the same sign and `x < 0`), while these two terms rarely do.
//!    - For `x >= 0.9`, where `w = x` is close to 1, it is tried first instead, as in step 4.
//!    - The log case of step 4 applies too: if `b - a` is near an integer for `x < 0`, or
//!      `c - a - b` for `0 < x < 1` (DLMF 15.8.10).
//!
//! 6. If `c < 0` and all error bounds so far exceed `HYP2F1_RECUR_TOL`, also try `F` from two other
//!    solutions of its differential equation (DLMF 15.10.19): the second solution at 0, and one
//!    term of the transformation of step 4 (or of step 5 if `0 < x < 1`). See `recip_connect`. For
//!    `c > 0`, it rarely had the smallest error bound in our tests.
//!
//! 7. If all error bounds still exceed `HYP2F1_RECUR_TOL`, recur down in `c` as in step 3, but from
//!    other start values, as those of step 3 can lose precision for every `n` (e.g. if `p` is large
//!    and negative).
//!    - `F(p, q; c + k; z)` is a multiple of (DLMF 15.8.1)
//!      - `F(a, b; c + k; x)` for `(p, q, z) = (a, b, x)`
//!      - `(1 - x)^k F(a + k, b + k; c + k; x)` for `(c - a, c - b, x)`
//!      - `F(a, b + k; c + k; x)` for `(a, c - b, x / (x - 1))`
//!      - `F(a + k, b; c + k; x)` for `(c - a, b, x / (x - 1))`
//!    - For each, `y_n` and `y_(n+1)` (with `n` as in step 3, but at least 1) come from steps 1 to
//!      5, then recur down to `k = 0`. If `z > 0`, the recurrence need not be stable, but its error
//!      bound still holds.
//!    - Those with `c > max(0, q)` (so `n = 1`) are skipped unless steps 1 to 6 got within
//!      `HYP2F1_RECUR_SHIFT_TOL`, as their start values hardly differ from `F(a, b; c; x)`, and
//!      improve the bound only a little.
//!
//! 8. If they still do in the log case of steps 4 and 5, interpolate that transformation in `b`,
//!    between Chebyshev nodes around the integer `b - a` (or `c - a - b`), as the series of
//!    `recip_log` can cancel completely. Its error bound is an estimate (see `recip_interp`).
//!
//! Finally, return the result with the smallest error bound, which is too large if it exceeds
//! `HYP2F1_RECUR_TOL`.
//!
//! For an integer `c <= 0` at or below an integer `a` or `b < 0`, where the steps above pass
//! through the poles of `1 / (c)_k`, only the polynomial is computed (DLMF 15.2.5), for any finite
//! `x`.
//!
//! The parameters are double-double, so that e.g. `C - q + k` is accurate if `q = c - b` and `c` is
//! tiny, and so are `s ln(1 - x)` and the `ln Gamma` of the transformations. The values are kept as
//! `m 2^e`, to avoid over- and underflow. A combination is skipped (or only its step 3) if it would
//! take more than `HYP2F1_RECUR_MAXITER` series terms and recurrence steps.
//!
//! # References
//!
//! - A. Gil, J. Segura and N.M. Temme, "Numerically satisfactory solutions of hypergeometric
//!   recursions", Math. Comp. 76 (2007), 1449-1468. <https://doi.org/10.1090/S0025-5718-07-01918-7>
//! - A. Deano and J. Segura, "Transitory minimal solutions of hypergeometric recursions and
//!   pseudoconvergence of associated continued fractions", Math. Comp. 76 (2007), 879-901.
//!   <https://doi.org/10.1090/S0025-5718-07-01934-5>
//! - R.C. Forrey, "Computing the hypergeometric function", J. Comput. Phys. 137 (1997), 79-100.
//!   <https://doi.org/10.1006/jcph.1997.5794>
//! - N. Michel and M.V. Stoitsov, "Fast computation of the Gauss hypergeometric function with all
//!   its parameters complex with application to the Poschl-Teller-Ginocchio potential wave
//!   functions", Comput. Phys. Commun. 178 (2008), 535-551.
//!   <https://doi.org/10.1016/j.cpc.2007.11.007>

use core::array;
use core::cmp::Ordering;
use core::f64::consts::{LN_2, LOG2_E, PI};

use crate::consts::{DENORM_MIN, EPSILON_SQ, MIN_SUBNORMAL_EXP, SQRT_EPSILON};
use crate::ext::{digamma_regular, ln_abs_gamma_ratio_dd};
use crate::numpy::sinc;
use crate::utils::{neg_one_pow, pow2};
use crate::xsf::cephes::consts::MACHEP;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, dd, frexp_f64, ldexp_f64, two_sum};
use crate::xsf::cephes::hyp2f1::{HYP2F1_EPS, HYP2F1_ETHRESH, HYP2F1_MAXITER, HYP2F1_RECUR_NEAR1};
use crate::xsf::cephes::{LGAM_STIRLING_MIN, lgam_sgn, lgam_stirling_corr, psi};
use crate::xsf::{Real, cospi, reflection_cos_sin, sinpi};

/// The largest accepted error bound. These bounds are pessimistic (the actual errors are usually
/// 10 to 300 times smaller), and the methods of the caller are often far worse if this fails.
pub(crate) const HYP2F1_RECUR_TOL: f64 = 1e-10;

/// The largest error bound of steps 1 to 6 for which step 7 also tries the forms with
/// `c > max(0, q)` (empirical)
const HYP2F1_RECUR_SHIFT_TOL: f64 = 100.0 * HYP2F1_RECUR_TOL;

/// The largest distance of `b - a` to an integer for which `hyp2f1_recip` first tries `recip_log`,
/// as its two terms lose about the inverse of that distance (and for which `hyp2f1` first tries
/// `hyp2f1_recur`)
pub(crate) const HYP2F1_RECUR_NEAR_INT: f64 = 1e-3;

/// The number of nodes of `recip_interp` (even, so that none is at the integer), and half the width
/// of their interval in `b` (empirical: closer nodes cancel more, wider ones interpolate worse)
const HYP2F1_RECUR_NODES: usize = 16;
const HYP2F1_RECUR_NODE_WIDTH: f64 = 0.05;

/// The maximum number of series terms plus recurrence steps, per combination
pub(crate) const HYP2F1_RECUR_MAXITER: f64 = 1e6;

/// The combinations `(p, q, s)` of step 1
type Combinations = [(Dd, Dd, Dd); 4];

/// `(A_k, B_k, C_k, b_abs)` of `recur_down`
type Coefs = (f64, f64, f64, f64);

/// `m 2^e exp(l)`, with a bound of its relative error
#[derive(Clone, Copy, Debug)]
pub(crate) struct Scaled {
    pub(crate) m: f64,
    pub(crate) e: i32,
    pub(crate) l: Dd,
    pub(crate) err: f64,
}

impl Scaled {
    pub(crate) const ZERO: Self = Self {
        m: 0.0,
        e: 0,
        l: Dd::ZERO,
        err: 0.0,
    };

    pub(crate) const ONE: Self = Self {
        m: 1.0,
        ..Self::ZERO
    };

    /// `Some(m 2^e)` if `m` is nonzero and `err` is finite
    pub(crate) fn new(m: f64, e: i32, err: f64) -> Option<Self> {
        let l = Dd::ZERO;
        (m != 0.0 && err.is_finite()).then_some(Self { m, e, l, err })
    }

    pub(crate) fn with_l(self, l: Dd) -> Self {
        Self { l, ..self }
    }

    /// This times `exp(l)`
    pub(crate) fn mul_exp(self, l: Dd) -> Self {
        self.with_l(self.l + l)
    }

    /// The product, with its error bound to first order
    pub(crate) fn times(self, rhs: Self) -> Self {
        let [(m, e), (r, k)] = [self.m, rhs.m].map(frexp_f64);
        Self {
            m: m * r,
            e: self.e + rhs.e + e + k,
            l: self.l + rhs.l,
            err: self.err + rhs.err + MACHEP,
        }
    }

    /// A zero value whose scaled absolute error `|self| (1 + self.err)` is stored in `err`
    ///
    /// Only valid as an input to `add_exp_in` / `add_exp`; `fold_exp` and `to_f64` interpret
    /// `err` as a relative error and must not be called on the returned value.
    pub(crate) fn into_zero_err(self) -> Self {
        let (m, k) = frexp_f64(self.m.abs());
        Self {
            m: 0.0,
            e: self.e + k,
            l: self.l,
            err: m * (1.0 + self.err),
        }
    }

    /// The value as an `f64` (which can overflow or underflow), and its error bound (not counting
    /// the rounding of an underflow), or 0 if both ends of its interval overflow, or underflow to
    /// the same `f64`
    pub(crate) fn to_f64(self) -> (f64, f64) {
        let y = fold_exp(self);
        let [v, lo, hi] = [0.0, -y.err, y.err].map(|err| ldexp_f64(y.m * (1.0 + err), y.e));
        if !v.is_normal() && lo == hi {
            // (0, not -0, if the sign is uncertain)
            ((lo + hi) / 2.0, 0.0)
        } else {
            (v, y.err)
        }
    }
}

/// The error bound of `y`, or infinity for `None`
fn err_of(y: Option<Scaled>) -> f64 {
    y.map_or(f64::INFINITY, |y| y.err)
}

/// The one of `u` and `v` with the smaller error bound, or `u` if they're equal
fn min_err(u: Option<Scaled>, v: Option<Scaled>) -> Option<Scaled> {
    if err_of(v) < err_of(u) { v } else { u }
}

/// The first of `ys` with an error bound of at most `HYP2F1_ETHRESH`, or else the one with the
/// smallest error bound
fn best_of(ys: impl IntoIterator<Item = Option<Scaled>>) -> Option<Scaled> {
    let mut best = None;
    for y in ys {
        best = min_err(best, y);
        if err_of(best) <= HYP2F1_ETHRESH {
            break;
        }
    }
    best
}

const RESCALE_LIMIT_EXP: i32 = 500;

/// The exponent `k` that scales `|x|` to about 1 by `2^-k`, if `|x|` is outside `[2^-500, 2^500]`
fn rescale_exp(x: f64) -> Option<i32> {
    const MIN: u64 = pow2(-RESCALE_LIMIT_EXP).to_bits();
    const MAX: u64 = pow2(RESCALE_LIMIT_EXP).to_bits();
    // (|x| is finite and nonzero, so log2(|x|) is in [-1075, 1024])
    let x = x.abs();
    // For positive finite values the bit order matches the numerical order.
    let bits = x.to_bits();
    (!(MIN..=MAX).contains(&bits) && x != 0.0 && x.is_finite()).then(|| x.log2().round() as i32)
}

/// `t 2^e`, with `t` scaled to about 1 if `|t|` is outside `[2^-500, 2^500]`
fn rescaled(t: f64, e: i32) -> (f64, i32) {
    rescale_exp(t).map_or((t, e), |s| (ldexp_f64(t, -s), e + s))
}

/// `t 2^e` times `f`, or `None` if `f` underflows (unless its numerator `num` is 0), or `f` or the
/// product overflows. If `f` is far from 1, `|t|` is first scaled to `[1, 2)`, so that `t f` can't
/// underflow (e.g. for tiny `p` and `r` in `series_w`).
fn mul_scaled((t, e): (f64, i32), f: f64, num: f64) -> Option<(f64, i32)> {
    if !f.is_finite() || num != 0.0 && !f.is_normal() {
        return None;
    }
    let (t, e) = if t != 0.0 && rescale_exp(f).is_some() {
        let (m, s) = frexp_f64(t);
        (2.0 * m, e + s - 1)
    } else {
        (t, e)
    };
    let t = t * f;
    t.is_finite().then(|| rescaled(t, e))
}

// Keep the scale of (r / c) w when the ordinary product is subnormal.
#[cold]
fn mul_scaled_ratio((t, e): (f64, i32), r: f64, c: f64, w: f64) -> Option<(f64, i32)> {
    let (r, re) = frexp_f64(r);
    let (c, ce) = frexp_f64(c);
    let (w, we) = frexp_f64(w);
    mul_scaled((t, e + re - ce + we), (r / c) * w, r)
}

/// `v + k`, rounded to `f64` (if `v` is a double, `v.hi + k` is the same, and faster)
fn add_hi(v: Dd, k: f64) -> f64 {
    if v.lo == 0.0 { v.hi + k } else { (v + k).hi }
}

/// `F(p, r; c; w)` for `0 <= w < 1` by its series, with a bound of its rounding errors; `budget`
/// is the number of terms left. The terms are evaluated at `w.hi`, and the sum is corrected to
/// first order in `w.lo`, since it can be much more sensitive to `w` than `F(a, b; c; x)` itself.
/// Each term `t_k` has at most `8 eps` more relative error than `t_(k-1)` (from `p + k`, `r + k`,
/// `c + k` and 5 operations), and summing `k` terms adds at most `k eps` of `sum_j |t_j|`.
///
/// With `weights = Some((beta_0, err, eps))` (step 4), it sums `t_k beta_k` instead, with `err`
/// bounding the error of `beta_0`, and
///
/// ```text
/// beta_(k+1) = beta_k + (1 + eps beta_k) d_k
/// 1 + eps d_k = (1 - eps/(p + k)) (1 - eps/(r + k)) / ((1 - eps/(k + 1)) (1 - eps/(c + k)))
/// ```
///
/// i.e. `d_k = 1/(k + 1) + 1/(c + k) - 1/(p + k) - 1/(r + k)` if `eps = 0`.
///
/// It sums through at most `t_kmax`. It's inlined, since the weights slow down the unweighted
/// series otherwise.
#[allow(clippy::inline_always)]
#[inline(always)]
fn series_weighted(
    p: Dd,
    r: Dd,
    c: Dd,
    w: Dd,
    budget: &mut f64,
    weights: Option<(f64, f64, f64)>,
    kmax: f64,
) -> Option<Scaled> {
    let (w, w_lo) = (w.hi, w.lo);
    // from here on, the factors of the term ratios have constant signs
    let kmin = [-p.hi, -r.hi, -c.hi].into_iter().fold(0.0, f64::max).ceil();
    // `beta_k` and a bound of its absolute error, the sum of `|t_k|` times that bound, and the
    // sum of `|parts|` of `d_(k-1)`
    let (mut beta, mut beta_err, eps) = weights.unwrap_or((1.0, 0.0, 0.0));
    let (mut sum_err, mut d_abs) = (beta_err, 0.0);
    // The terms are `t 2^te`, and the sums are scaled by `2^-e`, since the terms can underflow
    // before `k = -c`, and be huge after it.
    let (mut sum, mut sum_abs, mut k_sum, mut k_sum_abs) = (beta, beta.abs(), 0.0, 0.0_f64);
    let (mut t, mut te, mut e, mut k) = (1.0, 0, 0, 0.0);
    // the factors `(p + k) / (k + 1)` and `(r + k) / (c + k)` of the next term ratio, and `p + k`,
    // `r + k` and `c + k`
    let (mut pk, mut rk, mut ck) = (p.hi, r.hi, c.hi);
    let (mut f0, mut f1) = (pk, rk / ck);
    // As in rescale_exp, absolute binary64 encodings preserve the in-range test.
    let tame = pow2(-RESCALE_LIMIT_EXP / 2).to_bits()..=pow2(RESCALE_LIMIT_EXP / 2).to_bits();
    while k < kmax {
        let fw = f1 * w;
        if [f0, fw]
            .into_iter()
            .all(|f| tame.contains(&f.abs().to_bits()))
        {
            // (usually: then `|t f0 fw|` is 0 or in `[2^-1000, 2^1000]`, and one rescale equals two
            // `mul_scaled`, as scaling by powers of 2 is exact)
            (t, te) = rescaled(t * f0 * fw, te);
        } else {
            (t, te) = mul_scaled((t, te), f0, pk)?;
            (t, te) = match mul_scaled((t, te), fw, rk) {
                Some(term) => term,
                None if fw.abs() < f64::MIN_POSITIVE && w != 0.0 => {
                    mul_scaled_ratio((t, te), rk, ck, w)?
                },
                None => return None,
            };
        }
        let term = if te == 0 {
            t
        } else if te < -1075 - RESCALE_LIMIT_EXP {
            // |t| <= 2^RESCALE_LIMIT_EXP, so this term rounds to signed zero.
            0.0_f64.copysign(t)
        } else {
            ldexp_f64(t, te)
        };
        let term_abs = term.abs();
        k += 1.0;
        if weights.is_some() {
            let parts = [1.0 / k, 1.0 / ck, -1.0 / pk, -1.0 / rk];
            // the second-order terms of the denominator and the numerator of `1 + eps d`, and
            // the inverse of that denominator
            let (den, num) = (eps * parts[0] * parts[1], eps * parts[2] * parts[3]);
            let scale = 1.0 / (1.0 - eps * (parts[0] + parts[1] - den));
            let d = (parts.into_iter().sum::<f64>() + (num - den)) * scale;
            let parts_abs = parts.into_iter().map(f64::abs).sum::<f64>();
            d_abs = (parts_abs + num.abs() + den.abs()) * scale.abs();
            let ratio = 1.0 + eps * beta;
            beta += ratio * d;
            // (the error of `beta_(k-1)`, and 2 roundings per part, and 4 additions)
            beta_err = beta_err * (1.0 + (eps * d).abs())
                + MACHEP * (5.0 * d_abs * ratio.abs() + beta.abs());
            sum_err += term_abs * beta_err;
        }
        // (the rounding of `term * beta` is within the `(k + 1) eps` of `sum_abs` below)
        let term_beta = term * beta;
        let term_beta_abs = term_beta.abs();
        sum += term_beta;
        sum_abs += term_beta_abs;
        k_sum += k * term_beta;
        k_sum_abs += k * term_beta_abs;
        if !k_sum_abs.is_finite() {
            return None;
        }
        (pk, rk, ck) = (add_hi(p, k), add_hi(r, k), add_hi(c, k));
        (f0, f1) = (pk / (k + 1.0), rk / ck);
        // For j >= k > kmin, the term ratio is at most `rho`, which bounds the rest of the series
        // geometrically. With weights, `|1 + eps beta_j|` grows by at most `u = 1 + |eps| d_abs`
        // per term, which is in `rho`, so
        // `|beta_j| <= |beta_k| + (j - k) u^(j-k) |1 + eps beta_k| d_abs`.
        if k > kmin {
            let rho = w * f0.max(1.0) * f1.max(1.0) * (1.0 + eps.abs() * d_abs);
            let beta_max = beta.abs() + (1.0 + eps * beta).abs() * d_abs / (1.0 - rho);
            if rho < 1.0 && term_abs * beta_max * rho / (1.0 - rho) <= sum.abs() * MACHEP / 2.0 {
                break;
            }
        }
        *budget -= 1.0;
        if *budget < 0.0 {
            return None;
        }
        if let Some(s) = rescale_exp(sum_abs) {
            [sum, sum_abs, k_sum, k_sum_abs] =
                [sum, sum_abs, k_sum, k_sum_abs].map(|v| ldexp_f64(v, -s));
            // (separately, since a 5-element array makes the series about 4% slower)
            sum_err = ldexp_f64(sum_err, -s);
            (e, te) = (e + s, te - s);
        }
    }
    // dF/dw = (sum of k t_k) / w
    if w != 0.0 {
        sum += k_sum * (w_lo / w);
    }
    let err = (MACHEP * (8.0 * k_sum_abs + (k + 1.0) * sum_abs) + sum_err) / sum.abs();
    Scaled::new(sum, e, err)
}

/// `series_weighted` without weights
fn series_w(p: Dd, r: Dd, c: Dd, w: Dd, budget: &mut f64) -> Option<Scaled> {
    series_weighted(p, r, c, w, budget, None, f64::INFINITY)
}

/// `2F1(-n, n + 1; 1; 1 - t)` for `t < 0.3`, and its relative error bound.
pub(crate) fn legendre_series(n: f64, t: Dd) -> Option<(f64, f64)> {
    let b = Dd::new(n) + 1.0;
    // Pfaff's transformation, with equal upper parameters.
    let lnt = ln_dd(t);
    // Clamp tiny t against underflow, but keep its true log. The first ratio changes by ~eps^2.
    let min_t = MACHEP * MACHEP / (b.hi * b.hi).max(1.0);
    let t = if t.hi < min_t { Dd::new(min_t) } else { t };
    let y = recip_log(b, b, Dd::ONE, t, -lnt)?.mul_exp(-b * lnt);
    (y.err <= HYP2F1_RECUR_TOL).then(|| y.to_f64())
}

/// Legendre recurrence seed for `0 < n < 2`, and its absolute error bound.
pub(crate) fn legendre_seed(n: f64, w: Dd, t: Dd) -> Option<(f64, f64)> {
    let z = w.hi;
    if z * z > 0.5 {
        return legendre_series(n, t).map(|(p, err)| (p, err * p.abs()));
    }
    // Compensated, so the bound does not charge a rounding of the sum per term.
    let tail_factor = z / (1.0 - z);
    let tol = (MACHEP / 2.0) / tail_factor;
    let (mut sum, mut lo, mut moment, mut mass) = (1.0, 0.0, 0.0, 0.0);
    let mut term = 1.0_f64;
    for k in (1_u32..).map(f64::from) {
        term *= (k - 1.0 - n) * (k + n) / (k * k) * z;
        let (hi, error) = two_sum(sum, term);
        (sum, lo) = (hi, lo + error);
        let weighted = k * term;
        moment += weighted;
        mass += weighted.abs();
        if k >= 2.0 && term.abs() <= tol {
            break;
        }
    }
    // Six roundings per term, plus one for higher orders. w.lo corrects the argument to first
    // order.
    let p = sum + (lo + moment * (w.lo / z));
    Some((p, MACHEP * (7.0 * mass + p.abs()) + term.abs() * tail_factor))
}

/// For `2F1(-u, b; c; r)` with `-1 < u < 2` and `b > -1`, the nonincreasing bound on the term
/// modulus ratios at `k >= 1`, if below one at `terms`.
#[inline]
pub(crate) fn jacobi_tail_ratio(r: f64, b: f64, c: f64, terms: u32) -> Option<impl Fn(f64) -> f64> {
    let excess = (b - c).max(0.0);
    let rho = move |k: f64| r * (1.0 + excess / (k + c));
    if rho(f64::from(terms)) >= 1.0 {
        return None;
    }
    Some(rho)
}

/// `2F1(-u, b; c; w)` for `u > -1`, `c > 0` and `0 < w < 1`, and an estimate of its absolute error,
/// or `None` if the accumulated roundoff of the terms exceeds `HYP2F1_ETHRESH` times their absolute
/// sum so far, or if it needs more terms than the series of `hyp2f1`.
pub(crate) fn jacobi_seed(u: f64, b: Dd, c: f64, w: Dd) -> Option<(f64, f64)> {
    let z = w.hi;
    let terms = HYP2F1_MAXITER as u32;
    let rho = jacobi_tail_ratio(z, b.hi, c, terms)?;
    let (mut sum, mut lo, mut moment, mut mass, mut size) = (1.0, 0.0, 0.0, 0.0, 1.0);
    let mut term = 1.0_f64;
    for k in (1..=terms).map(f64::from) {
        term *= (k - 1.0 - u) * ((k - 1.0 + b.hi) + b.lo) / (k * (k - 1.0 + c)) * z;
        let (hi, error) = two_sum(sum, term);
        (sum, lo) = (hi, lo + error);
        let weighted = k * term;
        moment += weighted;
        mass += weighted.abs();
        size += term.abs();
        // Nine roundings per term, plus one for higher orders.
        let bound = 10.0 * MACHEP * mass;
        if !(bound <= HYP2F1_ETHRESH * size && size.is_finite()) {
            return None;
        }
        // For the exterior Pfaff sum the mass grows with the degree. Keep the tail tolerance
        // relative to the unweighted sum of magnitudes there.
        let tol = MACHEP * if u >= 2.0 { size } else { mass };
        if term.abs() * z > tol {
            continue;
        }
        // For j >= k, |j - u| / (j + 1) <= max(1, u/k - 1), and similarly for negative b.
        let rho = rho(k) * (u / k - 1.0).max(1.0) * (-b.hi / k - 1.0).max(1.0);
        let tail = term.abs() * rho / (1.0 - rho);
        if rho < 1.0 && tail <= tol {
            // w.lo corrects the argument to first order.
            let p = sum + (lo + moment * (w.lo / z));
            return Some((p, bound + MACHEP * p.abs() + tail));
        }
    }
    None
}

/// `x P_n(x) - P_(n-1)(x)` and `P_n(x)` for `n >= 1/2`, with `w = (1-x)/2` and `t = (1+x)/2`.
#[cold]
#[inline(never)]
pub(crate) fn legendre_pair_dd(n: f64, x: Dd, w: Dd, t: Dd) -> (Dd, Dd) {
    // Next to an integer degree, delta keeps the digits near P_1(0) = 0. That matters where the
    // linear term, of about (n + 1) x, is at least two bits below 1.
    let near_origin = (n + 1.0) * x.hi.abs() <= 0.25;
    let m = if near_origin { n.round() } else { n.floor() }.max(1.0);
    let (prev, delta) = legendre_seeds_dd(n - m, w, t);
    let p = x * prev + delta;
    // DLMF 14.10.3, with integer offsets from n to keep its fractional part exact.
    let ratios = (0..m as u32 - 1).rev().map(|j| {
        let v = n - f64::from(j);
        Dd::new(v - 1.0).quick_div(Dd::new(v))
    });
    // A rounding of p costs up to 1/√(1 - x^2) times its size. Where that is at least 4 near
    // x = -1, carry sum = p + prev, whose steps multiply p by the small u = 1 + x.
    if t.hi <= 1.0 / 64.0 {
        let u = t.mul_pwr2(2.0);
        let (sum, p) = ratios.fold((u * prev + delta, p), |(sum, p), r| {
            let up = u * p;
            let next = up + r * (up - sum);
            (next, next - p)
        });
        (u * p - sum, p)
    } else {
        let (prev, p) = ratios.fold((prev, p), |(prev, p), r| {
            let xp = x * p;
            (p, xp + r * (xp - prev))
        });
        (x * p - prev, p)
    }
}

/// Double-double `P_n` and `P_(n+1) - x P_n` for `-1 < n < 1`, or `n (n + 1) t <= 1/4`, from the
/// series in w or its logarithmic continuation near the left endpoint. The difference keeps the
/// digits of a tiny `n`.
pub(crate) fn legendre_seeds_dd(n: f64, w: Dd, t: Dd) -> (Dd, Dd) {
    // P_(n+1) - x P_n is linear in n to a relative O(n). Scale it from EPSILON_SQ for smaller n,
    // whose series terms would underflow.
    let (n, ratio) = if n.abs() < EPSILON_SQ {
        let seed = EPSILON_SQ.copysign(n);
        (seed, n / seed)
    } else {
        (n, 1.0)
    };
    let nn = Dd::new(n) * (Dd::new(n) + 1.0);
    // From k >= 3 the ratio of terms is under max(z, 1/36), as n (n + 1) z <= 1/4 for n > 1; the
    // factor k covers z F'(z). The terms of F are proportional to nn, and so is the slope of a tiny
    // degree.
    let scale = nn.hi.abs().min(1.0);
    let converged = |k: f64, term: f64, weight: f64, tol: f64| {
        k >= 3.0 && k * term.abs() <= tol * scale && k * weight.abs() <= tol
    };
    // F(z) and Q(z) = F(z) ln(z) + S(z). The terms of S follow from the e-derivative of the
    // Frobenius ratio z ((k - 1 + e)(k + e) - n(n + 1)) / (k + e)^2 at e = 0, which avoids dividing
    // by k - 1 - n.
    let series = |z: Dd, log: bool| {
        let (mut f, mut df, mut s, mut ds) = (Dd::ONE, Dd::ZERO, Dd::ZERO, Dd::ZERO);
        let (mut term, mut weight, mut k) = (Dd::ONE, Dd::ZERO, 0.0);
        while !converged(k, term.hi, weight.hi, f64::EPSILON / 256.0) {
            k += 1.0;
            let ratio = (z * (Dd::new((k - 1.0) * k) - nn)).quick_div(Dd::new(k * k));
            if log {
                let inner = term * z * (nn.mul_pwr2(2.0) + k);
                weight = weight * ratio + inner.quick_div(Dd::new(k * k * k));
                s = s + weight;
                ds = ds + weight * Dd::new(k);
            }
            term = term * ratio;
            f = f + term;
            df = df + term * Dd::new(k);
        }
        // The rest decays geometrically from eps / 256, so that rounding it to double precision
        // adds less than the roundings above.
        let (z, nn, mut term, mut weight) = (z.hi, nn.hi, term.hi, weight.hi);
        let (mut f_rest, mut df_rest, mut s_rest, mut ds_rest) = (0.0, 0.0, 0.0, 0.0);
        while !converged(k, term, weight, EPSILON_SQ) {
            k += 1.0;
            let ratio = z * ((k - 1.0) * k - nn) / (k * k);
            if log {
                weight = weight * ratio + term * z * (2.0 * nn + k) / (k * k * k);
                s_rest += weight;
                ds_rest += k * weight;
            }
            term *= ratio;
            f_rest += term;
            df_rest += k * term;
        }
        (f + f_rest, df + df_rest, s + s_rest, ds + ds_rest)
    };
    let (p, slope) = if w.hi * w.hi <= 0.5 {
        let (f, df, _, _) = series(w, false);
        (f, t * df)
    } else {
        // DLMF 15.8.10 gives P_n = c F(t) + d S(t) with d = sin(πn) / π, and c by way of
        // ψ(-n) = ψ(n + 1) + π cot(πn) (DLMF 5.5.4).
        let (cos, sin) = reflection_cos_sin(Dd::new(2.0 * n));
        // (from n + 18 on, where Stirling's series is accurate to double-double precision)
        let v = Dd::new(n) + 1.0;
        let (psi, _) = digamma_regular(v + 17.0).expect("n + 1 > 0");
        let psi = (0..17).fold(psi, |s, k| s - Dd::ONE.quick_div(v + f64::from(k)));
        let d = (sin * Dd::FRAC_2_PI).mul_pwr2(0.5);
        let c = cos + d * ((psi + Dd::EULER_GAMMA).mul_pwr2(2.0) + ln_dd(t));
        let (f, df, s, ds) = series(t, true);
        (c * f + d * s, -w * (c * df + d * (f + ds)))
    };
    // DLMF 14.10.4 gives P_(n+1) = x P_n - (1 - x^2) P_n' / (n + 1).
    (p, slope.mul_pwr2(2.0) / (Dd::new(n) + 1.0) * ratio)
}

/// `y_0` from `y_n` and `y_(n+1)` by the recurrence `A_k y_(k-1) + B_k y_k + C_k y_(k+1) = 0`,
/// where `coefs(k)` is `(A_k, B_k, C_k, b_abs)`, with `|b_abs|` the sum of `|parts|` of `B_k` (at
/// most 5 roundings in `A_k` and `B_k`, and 4 in `C_k`).
///
/// The relative error bound is to first order, with `g` another solution and
/// `d_k = g_(k+1) / y_(k+1) - g_k / y_k`:
///
/// - A relative error `t_m` of `y_m` (with `y_(m+1)` exact) gives `y_0` the relative error
///   `t_m u_m`, with `u_m = (d_0 + ... + d_m) / d_m`, which is small if `y` is dominant in the
///   direction of the recurrence, and large if it is minimal.
/// - The Casoratian `W_k = y_k g_(k+1) - y_(k+1) g_k` satisfies `C_k W_k = A_k W_(k-1)`, so
///   `d_(k-1) / d_k = C_k / A_k * y_(k+1) / y_(k-1)`, and on the way back up we evaluate
///   `u_m = 1 + u_(m-1) d_(m-1) / d_m`.
/// - The bound is `sum_m |t_m u_m|`, plus the errors of `y_n` and `y_(n+1)` times `|u_n|` and
///   `|1 - u_n|`. Where `y` oscillates in `k`, the `d_k` change sign, and `|u_m|` can stay small,
///   while `(|d_0| + ... + |d_m|) / |d_m|` grows like `m`.
fn recur_down(n: f64, y_n: Scaled, y_n1: Scaled, coefs: impl Fn(f64) -> Coefs) -> Option<Scaled> {
    let n = n as u32;
    let finite_nonzero = |v: f64| (v != 0.0 && v.is_finite()).then_some(v);
    // y_(k+1) and y_k, scaled by 2^-e
    let (mut y1, mut y0, mut e) = (ldexp_f64(y_n1.m, y_n1.e - y_n.e), y_n.m, y_n.e);
    // `t_(k-1)` and `d_(k-1) / d_k`, for the error bound
    let mut steps = Vec::with_capacity(n as usize);
    for k in (1..=n).rev().map(f64::from) {
        let (coef_a, coef_b, coef_c, b_abs) = coefs(k);
        let (t0, t1) = (coef_b * y0, coef_c * y1);
        let ym = finite_nonzero(-(t0 + t1) / coef_a)?;
        // The rounding errors of the step: of t0, t1 (incl. `coef_c`) and their sum (6), of the
        // parts of `coef_b` (5), and of `coef_a` and the division (6).
        let t_m = MACHEP * (6.0 * (t0.abs() + t1.abs()) + 5.0 * (b_abs * y0).abs())
            / (coef_a * ym).abs()
            + 6.0 * MACHEP;
        // d_(k-1) / d_k, failing if it's 0 (if C_k = 0, where the Casoratian vanishes)
        let rho = finite_nonzero(coef_c / coef_a * (y1 / ym))?;
        steps.push((t_m, rho));
        (y1, y0) = (y0, ym);
        if let Some(s) = rescale_exp(y0) {
            (y0, y1) = (ldexp_f64(y0, -s), ldexp_f64(y1, -s));
            e += s;
        }
    }
    let (u, err) = steps
        .into_iter()
        .rfold((1.0_f64, 0.0), |(u, err), (t_m, rho)| (1.0 + u * rho, err + t_m * u.abs()));
    let err = err + (y_n.err * u.abs() + y_n1.err * (1.0 - u).abs());
    Scaled::new(y0, e, err)
}

/// `2F1(-n, n + alpha + beta + 1; alpha + 1; (1-x)/2)` and its estimated relative error.
/// Requires fractional `1 <= n < HYP2F1_MAXITER`, `-2 < alpha < -1`, `beta > -1` and `|x| < 1`.
pub(crate) fn jacobi_pfaff(n: f64, alpha: f64, beta: f64, x: f64, old: f64) -> Option<(f64, f64)> {
    let shift = n.floor();
    let frac = n - shift;
    let c = Dd::new(alpha + 1.0);
    let w = (Dd::ONE - x).mul_pwr2(0.5);
    let q = c + n;
    let p = q + beta;
    let start = c + shift;
    let lower = jacobi_seed(frac, p, start.hi, w)?;
    let upper = jacobi_seed(frac - 1.0, p, (start + 1.0).hi, w)?;
    // Rounding the lower parameter adds one roundoff per term to the ten in the seed estimate.
    let scaled = |(v, e): (f64, f64)| Scaled::new(v, 0, 1.125 * e / v.abs());
    let coefs = coefs_c(p, q, c, w / (w - 1.0));
    let (g, err) = recur_down(shift, scaled(lower)?, scaled(upper)?, coefs)?.to_f64();
    let difference = ((old - g) / g).abs();
    if difference < 0.5 * HYP2F1_EPS && (err <= HYP2F1_ETHRESH || w.hi >= HYP2F1_RECUR_NEAR1) {
        return None;
    }
    if g.is_normal() && err <= HYP2F1_ETHRESH && (old.is_nan() || difference > 2.0 * err) {
        return Some((g, err));
    }
    let (y, error) = jacobi_pfaff_dd(Dd::new(n), p, c, Dd::new(beta), w)?;
    (error <= SQRT_EPSILON).then_some((y.hi, error))
}

/// Returns `F(-n, p; c; w)` and its estimated relative error by lowering c with `beta = p - c - n`
/// (DLMF 15.5.18 after 15.8.1). Requires `1 <= n < HYP2F1_MAXITER`, `c + floor(n) > 0`, `p > -1`
/// and `0 < w < 1`. Each lowering step requires `c + j != 0` for integer `0 <= j < floor(n)`.
pub(crate) fn jacobi_pfaff_dd(n: Dd, p: Dd, c: Dd, beta: Dd, w: Dd) -> Option<(Dd, f64)> {
    jacobi_pfaff_pair(n, p, c, beta, w).map(|([y, _], error)| (y, error + MACHEP))
}

/// As in `jacobi_pfaff_dd`, with the preceding F(1 - n, p; c + 1; w) and error before rounding.
pub(crate) fn jacobi_pfaff_pair(n: Dd, p: Dd, c: Dd, beta: Dd, w: Dd) -> Option<([Dd; 2], f64)> {
    // Estimated roundoff per double-double term ratio or lowering step.
    const ROUND: f64 = 32.0 * EPSILON_SQ;
    let shift = n.floor().hi;
    let (frac, start) = (n - shift, c + shift);
    // Form the lower seed from the start seed and its first moment.
    let next_c = start - 1.0;
    let offset = Dd::ONE - w * p / next_c;
    let slope = (Dd::ONE - w) / next_c;
    // The offset is computed once and multiplies the entire start seed.
    let offset_error = ROUND * (1.0 + (w.hi * p.hi / next_c.hi).abs());
    let (mut upper, mut y, mut term, mut mass) = (Dd::ONE, offset, Dd::ONE, offset.hi.abs());
    let tail_ratio = jacobi_tail_ratio(w.hi, p.hi, start.hi, HYP2F1_MAXITER as u32)?;
    // `quick_div` would lose digits where the sum cancels.
    let div = |v: Dd, d: Dd| {
        let q = v.hi / d.hi;
        Dd::new(q) + (v - d * q).hi / d.hi
    };
    for j in (1..=HYP2F1_MAXITER as u32).map(f64::from) {
        let k = j - 1.0;
        term = div(term * (Dd::new(k) - frac) * (p + k) * w, (start + k) * j);
        upper = upper + term;
        y = y + term * (offset + slope * j);
        mass += term.hi.abs() * (offset.hi.abs() + slope.hi.abs() * j);
        let round = ROUND * j;
        // All upper-seed terms after the first have one sign.
        let upper_mass = 2.0 + upper.hi.abs();
        let tail = round * upper_mass;
        // Weight the moment tail by 1/j and |offset|/j+|slope| to estimate the seed tails.
        if j * term.hi.abs() <= tail * (1.0 - tail_ratio(j) * (1.0 + 8.0 * MACHEP)) {
            let mut relative = (round * mass
                + offset_error * upper_mass
                + tail * (offset.hi.abs() / j + slope.hi.abs()))
                / y.hi.abs();
            let mut increment = relative + tail * (1.0 + 1.0 / j) / upper.hi.abs();
            // Write the seed errors as h*(y,upper) + (0,v*upper). Estimate |h| and |v|
            // by relative and increment. The next upper value copies the old y.
            let mut e = 0;
            for j in (1..shift as u32).rev().map(f64::from) {
                let next_c = c + (j - 1.0);
                let degree = n - j;
                let scale = div(w, next_c);
                let current_term = scale * (p + degree) * y;
                let upper_term = div(scale * (degree + beta) * degree * upper, next_c + 1.0);
                let local = ROUND * (y.hi.abs() + current_term.hi.abs() + upper_term.hi.abs())
                    + f64::MIN_POSITIVE;
                (upper, y) = (y, y - current_term - upper_term);
                increment =
                    (increment * upper_term.hi.abs() + local * (1.0 + relative)) / y.hi.abs();
                relative += increment;
                // The values at a middle c can underflow.
                if let Some(s) = rescale_exp(y.hi) {
                    (upper, y, e) = (upper.ldexp(-s), y.ldexp(-s), e + s);
                }
            }
            let [y, upper] = [y, upper].map(|v| v.ldexp(e));
            // Unlike in xsf, use a Pfaff recurrence and keep both values. Double the estimate for
            // binary64 roundoff.
            return y.hi.is_normal().then_some(([y, upper], 2.0 * relative));
        }
    }
    None
}

/// The coefficients of `recur_down` for `y_k = F(p, q; c + k; z)` (DLMF 15.5.18, `C = c + k`):
///
/// ```text
/// A_k = C (C - 1) (z - 1)
/// B_k = C (C - 1 - (2 C - p - q - 1) z)
/// C_k = (C - p) (C - q) z
/// ```
fn coefs_c(p: Dd, q: Dd, c: Dd, z: Dd) -> impl Fn(f64) -> Coefs {
    // (z - 1 is computed from z, since it can be tiny)
    let (z, z1) = (z.hi, add_hi(z, -1.0));
    let (q_abs, z_abs) = (q.hi.abs(), z.abs());
    move |k| {
        // (C - 1, C - p and C - q are computed from c, since they can be tiny)
        let (cc, cc1) = (add_hi(c, k), add_hi(c, k - 1.0));
        let cc_minus = |v: Dd| (-v + c.hi + k + c.lo).hi;
        let (cc_p, cc_q) = (cc_minus(p), cc_minus(q));
        let coef_b = cc * (cc1 - (cc_p + cc1 - q.hi) * z);
        let cc1_abs = cc1.abs();
        let b_abs = cc * (cc1_abs + (cc_p.abs() + cc1_abs + q_abs) * z_abs);
        (cc * cc1 * z1, coef_b, cc_p * cc_q * z, b_abs)
    }
}

/// The coefficients of `recur_down` for `y_k = F(k - n, r; c; t)` (DLMF 15.5.11, `a = k - n`):
///
/// ```text
/// A_k = c - a
/// B_k = 2 a - c + (r - a) t
/// C_k = a (t - 1)
/// ```
fn coefs_a(n: f64, r: Dd, c: Dd, t: Dd) -> impl Fn(f64) -> Coefs {
    // (t - 1 is computed from t, since it can be tiny)
    let t1 = add_hi(t, -1.0);
    move |k| {
        let a = k - n;
        let (c_2a, r_a_t) = (add_hi(c, -2.0 * a), add_hi(r, -a) * t.hi);
        let b_abs = c_2a.abs() + r_a_t.abs();
        (add_hi(c, -a), r_a_t - c_2a, a * t1, b_abs)
    }
}

/// `F(-n, r; c; t)` for `n >= 1` (step 2), by recurring up from `F(0) = 1` and
/// `F(-1) = 1 - r t / c`, i.e. down in `k` for `y_k = F(k - n, r; c; t)`
fn poly_up(n: f64, r: Dd, c: Dd, t: Dd) -> Option<Scaled> {
    // (r / c first, since r t can underflow if c is tiny, and fail if r / c is subnormal)
    let r_c = Some(r.hi / c.hi).filter(|&r_c| r_c == 0.0 || r_c.is_normal())?;
    let rtc = r_c * t.hi;
    // (the roundings of r, t, c, the quotient and the product (5), and of the difference)
    let err = MACHEP * (5.0 * rtc.abs() + 1.0) / (1.0 - rtc).abs();
    let (y_1, y_0) = (Scaled::new(1.0 - rtc, 0, err)?, Scaled::new(1.0, 0, 0.0)?);
    recur_down(n - 1.0, y_1, y_0, coefs_a(n, r, c, t))
}

/// The polynomial forms of step 2 of `combs` with `p = -n`; `ln_1mx` is `ln(1 - x)`, and
/// `(one_mz, ln_1mz)` is `1 - z` and its log
fn hyp2f1_poly(
    combs: Combinations,
    c: Dd,
    w: Dd,
    ln_1mx: Dd,
    (one_mz, ln_1mz): (Dd, Dd),
) -> Option<Scaled> {
    let is_poly = |p: Dd| p.is_integer() && (1.0..=HYP2F1_RECUR_MAXITER).contains(&-p.hi);
    combs
        .into_iter()
        .filter(|&(p, ..)| is_poly(p))
        .map(|(p, q, s)| {
            let (n, r, l) = (-p.hi, c - q, s * ln_1mx);
            // (with the factor `(1 - z)^p` of the forms in `z` and `1 - z`)
            let l_z = l + p * ln_1mz;
            // The sums of `F(p, q; c; z)` and `F(p, c - q; c; w)` come first: if the terms of one
            // have one sign, it is more accurate than the recurrences.
            let sum = |q: Dd, t: Dd, l: Dd| {
                let mut budget = HYP2F1_RECUR_MAXITER;
                Some(series_weighted(p, q, c, t, &mut budget, None, n)?.with_l(l))
            };
            let direct = min_err(sum(q, Dd::ONE - one_mz, l_z), sum(r, w, l));
            if err_of(direct) <= HYP2F1_ETHRESH {
                return direct;
            }
            // `(1 - z)^p F(p, q; c; z) = F(p, c - q; c; w)`, as in step 2
            let y_w = poly_up(n, r, c, w).map(|y| y.with_l(l));
            // `(c - q)_n / (c)_n = Γ(c - q + n) Γ(c) / (Γ(c - q) Γ(c + n))`
            let y_1mz = mul_gamma_ratio([r + n, c], [r, c + n], || {
                let y = poly_up(n, q, q - c + (1.0 - n), one_mz)?;
                Some(y.with_l(l_z))
            });
            let best = min_err(direct, min_err(y_w, y_1mz));
            if err_of(best) <= HYP2F1_ETHRESH {
                return best;
            }
            // (e.g. near a root), only if accurate, as the rounding of `w` can make it less so than
            // the paths of the caller
            let y_dd = poly_dd(n, r, c, w, false).filter(|y| y.err <= HYP2F1_ETHRESH);
            min_err(best, y_dd.map(|y| y.with_l(l)))
        })
        .fold(None, min_err)
}

/// The smallest `n >= 1` with `c + n > max(0, q)`
fn recur_start(q: Dd, c: Dd) -> f64 {
    (q.hi.max(0.0) - c.hi).max(0.0).floor() + 1.0
}

/// Whether the series `F(p, r; c; w)` likely takes more than `HYP2F1_RECUR_MAXITER` terms
fn series_too_long(p: Dd, r: Dd, c: Dd, w: Dd) -> bool {
    // The terms peak near k = |p| w / (1 - w), then decay like w^k, for about
    // ln(2^53) / (1 - w) ~ 40 / (1 - w) terms, and at least until k = (w r - c) / (1 - w).
    (p.hi.abs() * w.hi + 40.0).max(w.hi * r.hi - c.hi) / (1.0 - w.hi) > HYP2F1_RECUR_MAXITER
}

/// `(1 - z)^p F(p, q; c; z)` for `z <= 0` (steps 2 and 3), with `w = z / (z - 1)` and `r = c - q`.
/// `shared` holds the step-2 sum and the budget left after it, for the twin `(c - q, c - p)`.
fn hyp2f1_recur_form(
    p: Dd,
    q: Dd,
    r: Dd,
    c: Dd,
    z: f64,
    w: Dd,
    shared: &mut Option<(Scaled, f64)>,
) -> Option<Scaled> {
    if series_too_long(p, r, c, w) {
        return None;
    }
    // the step-2 sum, and the number of series terms plus recurrence steps left
    let (direct, mut budget) = if let Some((y, budget)) = *shared {
        (Some(y), budget)
    } else {
        let mut budget = HYP2F1_RECUR_MAXITER;
        (series_w(p, r, c, w, &mut budget), budget)
    };
    // (if it failed, the twin sums it again: e.g. for subnormal `p`, `p / (k + 1)` underflows,
    // but `p / (c + k)` may not)
    *shared = direct.map(|y| (y, budget));
    let n = recur_start(q, c);
    // Give up if too little is left for the n steps and the series at c + n and c + n + 1, each
    // estimated at n terms fewer than this one (without its first -c terms).
    let terms = (HYP2F1_RECUR_MAXITER - budget - n).max(0.0);
    if c.hi > q.hi.max(0.0) || err_of(direct) <= HYP2F1_ETHRESH || budget - n < 2.0 * terms {
        return direct;
    }
    budget -= n;
    let (c_n, r_n) = (c + n, r + n);
    let recur = series_w(p, r_n, c_n, w, &mut budget).and_then(|y_n| {
        let y_n1 = series_w(p, r_n + 1.0, c_n + 1.0, w, &mut budget)?;
        // (the recurrence is symmetric in p and q)
        recur_down(n, y_n, y_n1, coefs_c(p, q, c, Dd::new(z)))
    });
    min_err(direct, recur)
}

/// The 4 combinations `(p, q, s)` of step 1 for `x = z < 0`
fn neg_z_combinations(a: Dd, b: Dd, c: Dd) -> Combinations {
    let (ca, cb) = (c - a, c - b);
    [(a, b, -a), (b, a, -b), (ca, cb, -b), (cb, ca, -a)]
}

/// `best_of` the forms of `combs` (steps 1 to 3); `ln_1mx` is `ln(1 - x)`. `combs[i]` and
/// `combs[3 - i]` must be twins, `(p, q)` and `(c - q, c - p)`.
fn best_combination(combs: Combinations, c: Dd, z: f64, w: Dd, ln_1mx: Dd) -> Option<Scaled> {
    // First try those with p >= 0 and small |p|, whose series cancel less and are shorter.
    let key = |i: usize| (combs[i].0.hi < 0.0, combs[i].0.hi.abs());
    let mut order = [0, 1, 2, 3];
    order.sort_by(|&i, &j| key(i).partial_cmp(&key(j)).unwrap_or(Ordering::Equal));
    // At exact Euler balance, both twin pairs can have the same parameters.
    // Keep one pair so each still uses the same first series and budget.
    let bits = |(p, q, s): (Dd, Dd, Dd)| [p, q, s].map(|d| (d.hi.to_bits(), d.lo.to_bits()));
    let duplicate = bits(combs[0]) == bits(combs[1]) && bits(combs[2]) == bits(combs[3]);
    // the step-2 sums of the twins
    let mut shared = [None; 2];
    let order = order
        .into_iter()
        .filter(|&i| !duplicate || i == 0 || i == 3);
    best_of(order.map(|i| {
        let (p, q, s) = combs[i];
        // `c - q` is the `p` of the twin, while `c - (c - p)` would round a tiny `p`
        let r = combs[3 - i].0;
        let y = hyp2f1_recur_form(p, q, r, c, z, w, &mut shared[i.min(3 - i)])?;
        Some(y.with_l(s * ln_1mx))
    }))
}

/// Natural logarithm of a positive finite double-double.
pub(crate) fn ln_dd(v: impl Into<Dd>) -> Dd {
    ln_dd_series::<6>(v)
}

/// Natural logarithm with terms from degree `2 * N + 1` in f64, for `1 <= N <= 6`.
pub(crate) fn ln_dd_series<const N: usize>(v: impl Into<Dd>) -> Dd {
    // ln(k/8), k = 6..=12, rounded to double-double.
    #[rustfmt::skip]
    const LOG_ANCHORS: [Dd; 7] = [
        dd(-0.2876820724517809, -2.607160616442564e-17),
        dd(-0.13353139262452263, 3.664457663660085e-18),
        dd(0.0, 0.0),
        dd(0.11778303565638346, -1.1971685747593677e-18),
        dd(0.22314355131420976, -9.091270597324799e-18),
        dd(0.3184537311185346, 2.7114779367326236e-17),
        dd(0.4054651081081644, -2.8811380259626426e-18),
    ];

    let v = v.into();
    if !(v.hi > 0.0 && v.hi.is_finite() && v.lo.is_finite()) {
        let (_, e) = frexp_f64(v.hi);
        return v.ldexp(1 - e).log() + Dd::LN_2 * f64::from(e - 1);
    }
    if v.hi == 1.0 {
        return Dd::new(v.lo) - 0.5 * (Dd::new(v.lo) * v.lo);
    }
    // Reduce so that m.hi is in [3/4, 3/2), then choose the nearest anchor k/8 to m.hi.
    let (m, e) = frexp_f64(v.hi);
    let e = if m < 0.75 { e - 1 } else { e };
    let m = v.ldexp(-e);
    let k = (8.0 * m.hi + 0.5) as u32;
    let anchor = 0.125 * f64::from(k);
    let d = m - anchor;
    // Correct the quotient using the residual of the rounded division.
    let (den, err) = two_sum(m.hi, anchor);
    let r = d.quick_div(dd(den, err + m.lo));
    let log_anchor = LOG_ANCHORS[(k - 6) as usize];
    if N == 1 {
        // Unlike in xsf, use only the linear term in double-double for small Stirling arguments. At
        // |r| <= 1/25 the first omitted term of 2 atanh(r) is below 2e-22.
        let square = r.hi * r.hi;
        let tail = (1..=6)
            .rev()
            .fold(0.0, |s, k| s * square + 1.0 / f64::from(2 * k + 1));
        let base = Dd::LN_2 * Dd::new(f64::from(e)) + log_anchor;
        return base + dd(r.hi, r.lo + r.hi * square * tail).mul_pwr2(2.0);
    }
    let r2 = r * r;
    // ln(m/anchor) = 2 atanh(r), |r| <= 1/25. Use N = 6 for full precision (DLMF 4.38.5).
    let tail = (N..=11)
        .rev()
        .fold(0.0, |s, j| 1.0 / (2 * j + 1) as f64 + r2.hi * s);
    let s = const {
        [
            Dd::recip_small(11),
            Dd::recip_small(9),
            Dd::recip_small(7),
            Dd::recip_small(5),
            Dd::recip_small(3),
        ]
    }
    .into_iter()
    .skip(6 - N)
    .fold(Dd::new(tail), |s, c| s * r2 + c);
    (Dd::LN_2 * f64::from(e) + log_anchor) + 2.0 * (r + r * r2 * s)
}

// DLMF 5.11.1 for g > 0. Below LGAM_STIRLING_MIN, the correction has rounding errors of f64.
pub(crate) fn ln_gamma_stirling(g: Dd) -> Dd {
    (g - 0.5) * ln_dd(g) - g + Dd::LN_SQRT_TAU + lgam_stirling_corr(g.hi)
}

// Below this midpoint, the nearest integer is a Gamma pole.
const NEAREST_POLE_CUTOFF: f64 = 0.5;

/// A lower bound `d` of the distance of `g.hi + [-|g.lo|, |g.lo|]` to the integers (negative if it
/// contains one), or `None` if `g < 1/2` and `d <= 0`, i.e. at (or too close to) a pole of `Gamma`
pub(crate) fn pole_distance(g: Dd) -> Option<f64> {
    let d = (g.hi - g.hi.round()).abs() - g.lo.abs();
    (!(g.hi < NEAREST_POLE_CUTOFF && d <= 0.0)).then_some(d)
}

/// The relative rounding error of a few `f64` operations, in the error bounds of `ln_gamma`
const F64_ROUNDING: f64 = 4.0 * MACHEP;
/// The relative rounding error of a few double-double operations, in the same
pub(crate) const DD_ROUNDING: f64 = 4.0 * MACHEP * MACHEP;

/// `ln|Gamma(g)|`, the sign of `Gamma(g)`, and a bound of the absolute error of the former, or
/// `None` at a pole or for a non-finite `g`:
///
/// - for `g >= 13`, by Stirling's formula in double-double, with the correction of cephes' `lgam`
///   (DLMF 5.11.1)
/// - for `g <= -13` or within `|g.lo|` of a pole, by the reflection formula
///   `Gamma(g) Gamma(1 - g) = pi / sin(pi g)` (DLMF 5.5.3), with `ln_sinpi`
///   (also if the quadratic error near a pole can exceed rounding)
/// - else by `lgam` at `g.hi`, to first order in `g.lo`
///
/// The second-order term `f'' g.lo^2 / 2` of `f = ln Gamma` is bounded between `g.hi` and
/// `g.hi + g.lo`, with `d` the smallest distance to a pole there: `f'' < 1/d^2 + pi^2` if
/// `g < 1/2`, and `f'' < 1/g + 1/g^2` if `g > 0`.
pub(crate) fn ln_gamma(g: impl Into<Dd>) -> Option<(Dd, f64, f64)> {
    let g = g.into();
    // (a non-finite `g` would recurse forever in the reflection)
    if !g.hi.is_finite() || !g.lo.is_finite() {
        return None;
    }
    if g.hi >= LGAM_STIRLING_MIN {
        let v = ln_gamma_stirling(g);
        // (the correction is below 0.01, and its error below eps)
        return Some((v, 1.0, 2.0 * MACHEP + 16.0 * MACHEP * MACHEP * v.hi.abs()));
    }
    let taylor_tol = f64::EPSILON.sqrt();
    match pole_distance(g) {
        // Unlike in xsf, reflect when (g.lo / d)^2 / 2 can exceed unit roundoff.
        Some(d)
            if g.hi > -13.0 && (g.hi >= NEAREST_POLE_CUTOFF || g.lo.abs() <= d * taylor_tol) =>
        {
            let (v, sign) = lgam_sgn(g.hi);
            if !v.is_finite() {
                return None;
            }
            let dpsi = psi(g.hi) * g.lo;
            let err =
                F64_ROUNDING * (v.abs() + dpsi.abs() + 1.0) + trigamma_lo(g, d) * g.lo.abs() / 2.0;
            Some((Dd::new(v) + dpsi, f64::from(sign), err))
        },
        d => {
            let (ln_sin, sign, sin_err) = ln_sinpi(g, d)?;
            let (v, _, err) = ln_gamma(-g + 1.0)?;
            let err = err + sin_err + DD_ROUNDING * (v.hi.abs() + ln_sin.hi.abs() + 1.0);
            Some((Dd::LN_PI - v - ln_sin, sign, err))
        },
    }
}

/// `ln|sin(pi g)|`, its sign, and a bound of its absolute error, for `g` at a distance `d` from
/// the integers (if known), by whichever of these has the smaller bound:
///
/// - if `d` is known, to first order in `g.lo`, with the second-order term bounded by
///   `|f''| < (pi / 2d)^2` for `f = ln|sin(pi g)|` (since `|sin(pi g)| >= 2d`)
/// - for `g = k + e` with `0 < |e| <= 1/1000`, by `ln|sin(pi e)| = ln(pi |e|) - x^2/6 - x^4/180 -
///   ...` with `x = pi e`, whose tail is below `x^4/100` for `|x| <= pi/1000`
///
/// `None` if neither applies, i.e. if `d` is unknown and `e = 0` or `|e| > 1/1000` (only for
/// `|g| > 2^42`).
fn ln_sinpi(g: Dd, d: Option<f64>) -> Option<(Dd, f64, f64)> {
    let first_order = d.map(|d| {
        let s = sinpi(g.hi);
        // d/dg ln|sin(π g)| = π cot(π g)
        let dsin = PI * cospi(g.hi) / s * g.lo;
        let ln_sin = s.abs().ln();
        let err = F64_ROUNDING * (1.0 + ln_sin.abs() + dsin.abs())
            + (PI / (2.0 * d) * g.lo).powi(2) / 2.0;
        (Dd::new(ln_sin + dsin), s.signum(), err)
    });
    let k = g.hi.round();
    let e = g - k;
    let near_int = (e.hi != 0.0 && e.hi.abs() <= 1e-3).then(|| {
        let ln_e = ln_dd(if e.hi < 0.0 { -e } else { e });
        let x2 = (PI * e.hi).powi(2);
        let err = DD_ROUNDING * (ln_e.hi.abs() + 2.0) + F64_ROUNDING * x2 + x2 * x2 / 100.0;
        (Dd::LN_PI + ln_e - x2 / 6.0, cospi(k) * e.hi.signum(), err)
    });
    [first_order, near_int]
        .into_iter()
        .flatten()
        .min_by(|u, v| u.2.total_cmp(&v.2))
}

/// `|g.lo|` times the bound of `(ln Gamma)''` in `ln_gamma` (0 if `g.lo = 0`, even if it overflows)
pub(crate) fn trigamma_lo(g: Dd, d: f64) -> f64 {
    let lo = g.lo.abs();
    if lo == 0.0 {
        0.0
    } else if g.hi < NEAREST_POLE_CUTOFF {
        (d.powi(-2) + PI * PI) * lo
    } else {
        let g = g.hi - lo;
        (1.0 + 1.0 / g) / g * lo
    }
}

/// An approximation to `psi(v)`, taken at `v.hi`, and a bound of its absolute error, or `None` at
/// (or too close to) a pole. For `v < 0`, `psi` uses `psi(v) = psi(1 - v) - pi cot(pi v)` (DLMF
/// 5.5.4), with `|pi cot(pi v)| <= 1/d` (`d` a lower bound of the distance of `v` to a pole), and
/// its error is relative to both terms. If also `v.lo != 0`, as `v.lo` matters near a pole, `psi`
/// is taken at the high word of `1 - v`, and the cotangent at the double-double `v - k` for
/// `k = round(v.hi)`.
fn psi_dd(v: Dd) -> Option<(f64, f64)> {
    // At a negative-integer high word, the low word is the pole offset.
    let d = pole_distance(v).or_else(|| {
        let d = v.lo.abs();
        (v.hi < 0.0 && v.hi.fract() == 0.0 && d > 0.0 && d <= NEAREST_POLE_CUTOFF).then_some(d)
    })?;
    let (y, lo_err) = if v.hi < 0.0 && v.lo != 0.0 {
        let u = -v + 1.0;
        let e = (v - v.hi.round()).hi;
        (psi(u.hi) - PI * cospi(e) / sinpi(e), trigamma_lo(u, d))
    } else {
        (psi(v.hi), trigamma_lo(v, d))
    };
    let cot = if v.hi < 0.0 { 1.0 / d } else { 0.0 };
    let err = 8.0 * MACHEP * (y.abs() + 2.0 * cot + 1.0) + lo_err;
    Some((y, err))
}

/// `(Gamma(v + e) / Gamma(v) - 1) / e` for `|e| <= 0.04`, which is `psi(v)` at
/// `e = 0`, and a bound of its absolute error, or `None` at a pole of either:
///
/// - for `v < 1/4`, by the reflection formula (DLMF 5.5.3), with `u = 1 - v - e` and
///   `s = sin(pi v) / sin(pi (v + e))`:
///
///   ```text
///   Gamma(v + e) / Gamma(v) = s Gamma(u + e) / Gamma(u)
///   (s - 1) / e = -pi cos(pi (v + e/2)) sinc(e/2) / sin(pi (v + e))
///   ```
///
/// - else as `expm1(e l) / e`, with `e l = ln Gamma(v + e) - ln Gamma(v)` from `v + n >= 13`,
///   where it is `e psi(x) + e^3 psi''(x) / 24 + e^5 psi''''(x) / 1920` at the midpoint `x`
///   (DLMF 5.15.9 for the derivatives, up to about `e^2 / (80 x^10)` in `l`), minus the
///   `ln(1 + e / (v + i))`, `i < n`.
pub(crate) fn gamma_quot(v: Dd, e: Dd) -> Option<(f64, f64)> {
    if v.hi < 0.25 && e.hi != 0.0 {
        let (ve, mid) = (v + e, v + e * 0.5);
        if v.is_integer() || ve.is_integer() {
            return None;
        }
        // sin(π g) or cos(π g), from the distance of g to the nearest integer k
        let reduced = |g: Dd, f: fn(f64) -> f64| {
            let k = g.hi.round();
            neg_one_pow(k) * f((g - k).hi)
        };
        let sin_ve = reduced(ve, sinpi);
        let q_sin = -PI * reduced(mid, cospi) * sinc(0.5 * e.hi) / sin_ve;
        // (a few roundings each of the sine and the cosine, which can be near 0)
        let sin_err = 8.0 * MACHEP * (q_sin.abs() + PI / sin_ve.abs());
        let (q, q_err) = gamma_quot(-ve + 1.0, e)?;
        let y = q_sin + q * (1.0 + e.hi * q_sin);
        let err = sin_err * (1.0 + (e.hi * q).abs()) + q_err * (1.0 + e.hi * q_sin).abs();
        return Some((y, err + 2.0 * MACHEP * y.abs()));
    }
    let e = e.hi;
    // `psi(v)` at e = 0, and for a subnormal `e`, where `e / (v + i)` and `e l` underflow, but
    // this is within about `e (ψ'(v) + ψ(v)^2) / 2` of it
    if !e.is_normal() {
        return psi_dd(v);
    }
    let n = (13.0 - v.hi).ceil().max(0.0);
    let (mut l, l_abs) = (0..n as u32)
        .map(|i| (e / (v.hi + f64::from(i))).ln_1p() / e)
        .fold((0.0, 0.0), |(l, l_abs), t| (l - t, l_abs + t.abs()));
    let x = v.hi + n + 0.5 * e;
    let x2 = 1.0 / (x * x);
    let psi2 = -x2 * (1.0 + 1.0 / x + x2 * (0.5 - x2 / 6.0 * (1.0 - x2)));
    let psi4 = -6.0 * x2 * x2 * (1.0 + 2.0 / x + 5.0 / 3.0 * x2);
    let psi_x = psi(x);
    l += psi_x + e * e / 24.0 * (psi2 + e * e / 80.0 * psi4);
    let y = (e * l).exp_m1() / e;
    // (the roundings of the terms, and of `psi` as in `psi_dd`)
    let l_err = MACHEP * (4.0 * l_abs + 8.0 * (psi_x.abs() + 1.0));
    Some((y, l_err * (1.0 + (e * y).abs()) + 2.0 * MACHEP * y.abs()))
}

/// `y()` times `Gamma(num_0) Gamma(num_1) ... / (Gamma(den_0) Gamma(den_1) ...)`, with the error
/// bounds of their `ln_gamma` added; `y` is only evaluated if no argument is at a pole
pub(crate) fn mul_gamma_ratio(
    num: impl IntoIterator<Item = Dd>,
    den: impl IntoIterator<Item = Dd>,
    y: impl FnOnce() -> Option<Scaled>,
) -> Option<Scaled> {
    let num = num.into_iter().map(|g| (g, 1.0));
    let mut gammas = num.chain(den.into_iter().map(|g| (g, -1.0)));
    let (ln_g, sign, err) =
        gammas.try_fold((Dd::ZERO, 1.0, 0.0), |(ln_g, sign, err), (g, power)| {
            let (v, v_sign, v_err) = ln_gamma(g)?;
            Some((ln_g + v * power, sign * v_sign, err + v_err))
        })?;
    let mut y = y()?;
    (y.m, y.l, y.err) = (sign * y.m, y.l + ln_g, y.err + err);
    Some(y)
}

// Use 1/Γ(g) = g/Γ(1 + g) before ψ(g) can overflow.
pub(crate) fn mul_gamma_ratio_subnormal_den(
    num: impl IntoIterator<Item = Dd>,
    den: [Dd; 2],
    y: impl FnOnce() -> Option<Scaled>,
) -> Option<Scaled> {
    let [(a, ma, ea), (b, mb, eb)] = den.map(|g| {
        if g.hi.is_subnormal() && g.lo == 0.0 {
            let (m, e) = frexp_f64(g.hi);
            (g + 1.0, m, e)
        } else {
            (g, 1.0, 0)
        }
    });
    mul_gamma_ratio(num, [a, b], || {
        let mut y = y()?;
        y.m *= ma * mb;
        y.e += ea + eb;
        Some(y)
    })
}

/// The sum of the `terms`, with an error bound that includes their cancellation
pub(crate) fn add_exp(terms: impl IntoIterator<Item = Scaled, IntoIter: Clone>) -> Option<Scaled> {
    add_exp_in(terms, |r| r.hi.exp() * (1.0 + r.lo), MACHEP)
}

/// `add_exp` in the arithmetic of `T`, whose operations and `exp` have the relative error `eps`
pub(crate) fn add_exp_in<T: Real>(
    terms: impl IntoIterator<Item = Scaled, IntoIter: Clone>,
    exp: impl Fn(Dd) -> T,
    eps: f64,
) -> Option<Scaled> {
    let (m, lmax, err_abs) = sum_exp_in(terms, exp, eps)?;
    // (and 1 eps for the sum, as an `f64`)
    let m = m.to_f64();
    Some(Scaled::new(m, 0, err_abs / m.abs() + MACHEP)?.with_l(lmax))
}

/// Mantissa, log scale and absolute mantissa error before rounding the sum to binary64.
pub(super) fn sum_exp_in<T: Real>(
    terms: impl IntoIterator<Item = Scaled, IntoIter: Clone>,
    exp: impl Fn(Dd) -> T,
    eps: f64,
) -> Option<(T, Dd, f64)> {
    // normalize each value and error independently into `l` so neither a subnormal value nor a
    // tiny value with a large relative error can underflow and discard its uncertainty
    let terms = terms.into_iter().map(|y| {
        let (m, km) = frexp_f64(y.m);
        let l_val = y.l + Dd::LN_2 * (i64::from(y.e) + i64::from(km)) as f64;
        // (3 eps for `exp(r)` and the products; a zero term stores its scaled absolute error
        // in `y.err`)
        let (err_m, ke) = if y.m == 0.0 {
            let (em, ke) = frexp_f64(y.err * (1.0 + 3.0 * eps));
            (em, i64::from(ke))
        } else {
            let (em, ke) = frexp_f64(y.err + 3.0 * eps);
            (m.abs() * em, i64::from(km) + i64::from(ke))
        };
        let l_err = y.l + Dd::LN_2 * (i64::from(y.e) + ke) as f64;
        let l_ref = if y.m == 0.0 && y.err == 0.0 {
            Dd::new(f64::NEG_INFINITY)
        } else if y.m == 0.0 {
            l_err
        } else {
            l_val
        };
        (m, l_val, err_m, l_err, l_ref)
    });
    let lmax = terms
        .clone()
        .map(|(_, _, _, _, l_ref)| l_ref)
        .reduce(|u, v| if u.hi >= v.hi { u } else { v })?;
    let (m, err_abs) =
        terms.fold((T::from_f64(0.0), 0.0), |(m, err_abs), (ym, l_val, err_m, l_err, _)| {
            let t = if ym == 0.0 {
                T::from_f64(0.0)
            } else {
                T::from_f64(ym) * exp(l_val - lmax)
            };
            let err = if err_m == 0.0 {
                0.0
            } else if !err_m.is_finite() {
                err_m
            } else {
                let d = l_err - lmax;
                // range-reduce the full double-double exponent before `exp` so its low word is
                // preserved (e.g. `Dd::LN_2 * 1024` for `y.err ~ 1e308`)
                if d.hi > 750.0 {
                    f64::INFINITY
                } else if d.hi < -750.0 {
                    0.0
                } else {
                    let q = (d.hi * LOG2_E).round() as i32;
                    let r = d - Dd::LN_2 * f64::from(q);
                    let scale = r.hi.exp() * (1.0 + r.lo);
                    ldexp_f64(err_m * (1.0 + 8.0 * MACHEP) * scale, q)
                }
            };
            (m + t, err_abs + err)
        });
    Some((m, lmax, err_abs))
}

/// `hyp2f1_recip` if `m = b - a = n + eps >= 0` is within `HYP2F1_RECUR_NEAR_INT` of an integer
/// `n`, where its two terms cancel, with the terms `k >= n` of the series of the first added to
/// the second analytically (as Forrey 1997 and Michel and Stoitsov 2008 do). At `eps = 0`, that is
/// the limit of the transformation (DLMF 15.8.9). With `w = 1 / (1 - t)`:
///
/// ```text
/// F(a, b; c; t) / Gamma(c) = (1 - t)^-a Gamma(m) / (Gamma(b) Gamma(c - a)) S_1
///     + (-1)^n (1 - t)^-b / (Gamma(a) Gamma(c - b) Gamma(m + 1)) S_2 / sinc(eps)
/// S_1 = sum_(k < n) (a)_k (c - b)_k / ((1 - m)_k k!) w^k
/// S_2 = sum_k (b)_k (c - a)_k / ((m + 1)_k k!) w^k beta_k
/// beta_k = (g(k - eps) / g(k) - 1) / eps
///        = ln(1 - t) + psi(k + 1) + psi(m + k + 1) - psi(b + k) - psi(c - a + k) if eps = 0
/// g(s) = Gamma(b + s) Gamma(c - a + s) / (Gamma(1 + s) Gamma(m + 1 + s)) w^s
/// ```
///
/// `S_2` is summed by `series_weighted` with the weights `beta_k` (and `beta_0` by `gamma_quot`).
/// It cancels if `|g|` peaks far above `|g(0)|` (e.g. if `b (c - a) w / (m + 1)` is large),
/// whatever the signs of `b` and `c - a`.
fn recip_log(a: Dd, b: Dd, c: Dd, w: Dd, ln_1mt: Dd) -> Option<Scaled> {
    let (one, m, ca, cb) = (Dd::ONE, b - a, c - a, c - b);
    let n = m.hi.round();
    let eps = m - n;
    let (e, m1) = (eps.hi, m + 1.0);
    let near_int = e.abs() <= HYP2F1_RECUR_NEAR_INT;
    if !near_int || series_too_long(b, ca, m1, w) || n > HYP2F1_RECUR_MAXITER {
        return None;
    }
    // `(w^-eps - 1) / eps`, and a bound of its absolute error (`ln(1 - t)` if `eps` is 0 or
    // subnormal, where `eps ln(1 - t)` underflows)
    let ln_quot = if e.is_normal() {
        let q = (e * ln_1mt.hi).exp_m1() / e;
        (Dd::new(q), F64_ROUNDING * q.abs())
    } else {
        (ln_1mt, 0.0)
    };
    // `beta_0` and a bound of its absolute error, from the factors `1 + eps q` of
    // `g(-eps) / g(0)`, with `q = sign * gamma_quot(v, sign * eps)`
    let (beta, beta_err) = [(one - eps, 1.0), (one + n, 1.0), (b, -1.0), (ca, -1.0)]
        .into_iter()
        .try_fold(ln_quot, |(beta, beta_err), (v, sign)| {
            let (y, err) = gamma_quot(v, eps * sign)?;
            let ratio = 1.0 + e * beta.hi;
            let beta_err = beta_err * (1.0 + (e * y).abs()) + err * ratio.abs();
            Some((beta + sign * y * ratio, beta_err))
        })?;
    let weights = Some((beta.hi, beta_err + MACHEP * beta.hi.abs(), e));
    let mut budget = HYP2F1_RECUR_MAXITER;
    let term2 = mul_gamma_ratio([c], [a, cb, m1], || {
        let mut s2 = series_weighted(b, ca, m1, w, &mut budget, weights, f64::INFINITY)?;
        // (-1)^n / sinc(eps)
        s2.m *= neg_one_pow(n) / sinc(e);
        Some(s2.with_l(-b * ln_1mt))
    })?;
    if n == 0.0 {
        // (S_1 is an empty sum)
        return add_exp([term2]);
    }
    let s1 = series_weighted(a, cb, one - m, w, &mut budget, None, n - 1.0)?;
    let term1 = mul_gamma_ratio([c, m], [b, ca], || Some(s1.with_l(-a * ln_1mt)))?;
    add_exp([term1, term2])
}

/// `F(a, b; c; x)` for `x < -1`, `0 < a <= b` and `a < c` by `recip_log` if its error bound is at
/// most `tol`, or else far from 0 by `recip_log_dd`
pub(crate) fn hyp2f1_recip_log(a: f64, b: f64, c: f64, x: f64, tol: f64) -> Option<f64> {
    let (a, b, c, s) = (Dd::new(a), Dd::new(b), Dd::new(c), Dd::ONE - x);
    let (w, ln_s) = (Dd::ONE / s, ln_dd(s));
    if let Some((y, err)) = recip_log(a, b, c, w, ln_s).map(Scaled::to_f64)
        && err <= tol
    {
        return Some(y);
    }
    // (below 20, its gamma functions take longer than the Pfaff series of `hyp2f1`)
    (s.hi >= 20.0).then(|| recip_log_dd(a, b, c, w, ln_s))?
}

/// The limit of `recip_log` for an integer `n = b - a` (DLMF 15.8.9) in double-double, if its error
/// bound is at most `HYP2F1_EPS`, for `a > 0`, `c > a` and `w < 1/2`:
///
/// ```text
/// F(a, b; c; t) = (1 - t)^-a Gamma(c) Gamma(max(n, 1)) / (Gamma(b) Gamma(c - a)) S
/// S = sum_(k < n) u_k + sum_k u_(n + k) beta_k
/// u_(k+1) / u_k = -w (a + k) (c - b + k) / ((k + 1) max(n - k - 1, 1))    if k < n
///               = w (a + k) (c - b + k) / ((k + 1) (k - n + 1))           if k >= n
/// ```
///
/// The bound includes the rounding of `b - a` to `n`: `-d ln(F) / db` is a mean of `ln(1 - t u)`
/// over `0 < u < 1` by Euler's integral (DLMF 15.6.1).
fn recip_log_dd(a: Dd, b: Dd, c: Dd, w: Dd, ln_1mt: Dd) -> Option<f64> {
    let n = (b - a).hi.round();
    let gap_err = (b - a - n).hi.abs() * ln_1mt.hi;
    let (b, ca) = (a + n, c - a);
    let cb = ca - n;
    // For large b and c - a, the terms cancel as those of K_0(2 z) in DLMF 10.31.2, by exp(4 z).
    let z = (b * ca * w).hi.sqrt();
    let cancels = DD_ROUNDING * (4.0 * z).exp() > HYP2F1_EPS;
    let too_long = n > HYP2F1_RECUR_MAXITER || series_too_long(b, ca, Dd::new(n + 1.0), w);
    if gap_err > HYP2F1_EPS || cancels || too_long {
        return None;
    }
    let (mut sum, mut mass, mut u) = (Dd::ZERO, 0.0, Dd::ONE);
    // psi(1) + psi(n + 1)
    let mut psi = Dd::EULER_GAMMA * -2.0;
    for k in (0..n as u32).map(f64::from) {
        sum = sum + u;
        mass += u.hi.abs();
        let den = Dd::new(k + 1.0) * (n - k - 1.0).max(1.0);
        u = -u * w * ((a + k) * (cb + k)).quick_div(den);
        psi = psi + Dd::ONE.quick_div(Dd::new(k + 1.0));
    }
    let [(psi_b, err_b), (psi_ca, err_ca)] = [digamma_regular(b)?, digamma_regular(ca)?];
    let mut beta = ln_1mt + psi - psi_b - psi_ca;
    let beta_err = err_b + err_ca + DD_ROUNDING * ln_1mt.hi;
    let mut k = 0.0;
    loop {
        sum = sum + u * beta;
        mass += u.hi.abs() * (beta.hi.abs() + beta_err / DD_ROUNDING);
        let (p, q) = (Dd::new(k + 1.0) * (n + k + 1.0), (b + k) * (ca + k));
        u = u * w * q.quick_div(p);
        beta = beta + Dd::new(n + 2.0 * (k + 1.0)).quick_div(p) - (b + ca + 2.0 * k).quick_div(q);
        k += 1.0;
        // (also ends for NaN)
        let slow = q.hi * w.hi >= 0.5 * p.hi;
        if !(slow || u.hi.abs() * (beta.hi.abs() + 1.0) >= DD_ROUNDING * mass) {
            break;
        }
    }
    let gammas = ln_abs_gamma_ratio_dd([c, Dd::new(n.max(1.0))], [b, ca])?;
    let err = gap_err + 4.0 * (n + k) * DD_ROUNDING * mass / sum.hi.abs();
    (err <= HYP2F1_EPS).then(|| exp_rounded_times(gammas - a * ln_1mt, sum))
}

/// Step 6: `F(p, q; c; t)` for `p <= q` from `w5 = (-t)^-q F(q, q - c + 1; q - p + 1; 1/t)`, a term
/// of `hyp2f1_recip` (with its `t < 0`), and the second solution at 0, by steps 1 to 3 (DLMF
/// 15.10.19, solved for `F`):
///
/// ```text
/// F(p, q; c; t) = Gamma(q - c + 1) Gamma(1 - p) / (Gamma(1 - c) Gamma(q - p + 1)) w5
///     - Gamma(c - 1) Gamma(q - c + 1) Gamma(1 - p) / (Gamma(1 - c) Gamma(q) Gamma(c - p)) w2
/// w2 = (-t)^(1-c) F(q - c + 1, p - c + 1; 2 - c; t)
/// ```
///
/// `ln_mt` and `ln_1mt` are `ln(-t)` and `ln(1 - t)`.
fn recip_connect(
    (p, q, c): (Dd, Dd, Dd),
    x: f64,
    (ln_mt, ln_1mt): (Dd, Dd),
    w5: impl FnOnce() -> Option<Scaled>,
) -> Option<Scaled> {
    // t and t / (t - 1), from x
    let (t, w) = if x < 0.0 {
        (x, Dd::new(x) / (Dd::new(x) - 1.0))
    } else {
        (x / (x - 1.0), Dd::new(x))
    };
    let (q2, p1, c1) = (q - c + 1.0, -p + 1.0, -c + 1.0);
    let term5 = mul_gamma_ratio([q2, p1], [c1, q - p + 1.0], w5)?;
    let term2 = mul_gamma_ratio([c - 1.0, q2, p1], [c1, q, c - p], || {
        let combs = neg_z_combinations(q2, p - c + 1.0, c1 + 1.0);
        let y = best_combination(combs, c1 + 1.0, t, w, ln_1mt)?;
        Some(Scaled { m: -y.m, ..y }.mul_exp(c1 * ln_mt))
    })?;
    add_exp([term5, term2])
}

/// `F(a, b; c; t)` for `t < 0` by the 1/t transformation (steps 4 and 5, DLMF 15.8.2), where
/// `t = x` if `x < 0`, and `t = x / (x - 1)` if `0 < x < 1`:
///
/// ```text
/// F(a, b; c; t) = G(a, b) (-t)^-a F(a, a - c + 1; a - b + 1; 1/t) + G(b, a) (-t)^-b F(b, ...)
/// G(a, b) = Gamma(c) Gamma(b - a) / (Gamma(b) Gamma(c - a))
/// ```
///
/// If `b - a` is near an integer (a pole of `G`; in step 5 with `0 < x < 1`, that's `c - a - b`),
/// it first tries `recip_log`. `ln_1mx` is `ln(1 - x)`. With `connect`, it is by `recip_connect`
/// instead.
fn hyp2f1_recip(a: Dd, b: Dd, c: Dd, x: f64, ln_1mx: Dd, connect: bool) -> Option<Scaled> {
    let one = Dd::ONE;
    let ln_x = ln_dd(x.abs());
    // z = 1/t, w = 1 / (1 - t), 1 - z, ln(-t) and ln(1 - z), from x (e.g. w = 1 - x if 0 < x < 1)
    let (z, w, one_mz, ln_mt, ln_1mz) = if x < 0.0 {
        let one_mz = (Dd::new(x) - 1.0) / x;
        (1.0 / x, one / (one - x), one_mz, ln_x, ln_1mx - ln_x)
    } else {
        ((x - 1.0) / x, one - x, one / x, ln_x - ln_1mx, -ln_x)
    };
    // `(-t)^-a F(a, a - c + 1; a - b + 1; 1/t)`, also by its polynomial forms. Unlike in
    // `hyp2f1_recur_dd`, this keeps the smaller bound even if both are within tolerance, since the
    // two terms can cancel.
    let series = |a: Dd, b: Dd| {
        let (p, q, cc) = (a, a - c + 1.0, a - b + 1.0);
        let combs = neg_z_combinations(p, q, cc);
        let poly = hyp2f1_poly(combs, cc, w, ln_1mz, (one_mz, ln_1mz));
        let y = min_err(poly, best_combination(combs, cc, z, w, ln_1mz))?;
        Some(y.with_l(y.l - a * ln_mt))
    };
    // the term `G(a, b) (-t)^-a F(a, a - c + 1; a - b + 1; 1/t)`
    let term = |a: Dd, b: Dd| {
        let (num, den) = ([c, b - a], [b, c - a]);
        if w.hi.is_subnormal() {
            mul_gamma_ratio_subnormal_den(num, den, || series(a, b))
        } else {
            mul_gamma_ratio(num, den, || series(a, b))
        }
    };
    let m = b - a;
    let (p, q) = if m.hi < 0.0 { (b, a) } else { (a, b) };
    // ln(-t) + ln(1 - 1/t) = ln(1 - t)
    let ln_1mt = ln_mt + ln_1mz;
    if connect {
        return recip_connect((p, q, c), x, (ln_mt, ln_1mt), || series(q, p));
    }
    let log = recip_log(p, q, c, w, ln_1mt);
    // (at an integer, the two terms have poles)
    if m.is_integer() || err_of(log) <= HYP2F1_ETHRESH {
        return log;
    }
    // (a term is 0 at a pole of its `Γ(b) Γ(c - a)`)
    let is_zero = |&(a, b): &(Dd, Dd)| [b, c - a].iter().any(|g| g.hi <= 0.0 && g.is_integer());
    let terms = [(a, b), (b, a)].into_iter().filter(|t| !is_zero(t));
    let sum = terms.map(|(a, b)| term(a, b)).collect::<Option<Vec<_>>>();
    min_err(log, sum.and_then(add_exp))
}

/// `F(a, b; c; x)` by `hyp2f1_recip`: the 1/x transformation (step 4) if `x < 0`, or else the 1/t
/// transformation of its Pfaff form (step 5), with `ln_1mx = ln(1 - x)`; with `connect`, step 6
fn recip_of_x(a: Dd, b: Dd, c: Dd, x: f64, ln_1mx: Dd, connect: bool) -> Option<Scaled> {
    if x < 0.0 {
        hyp2f1_recip(a, b, c, x, ln_1mx, connect)
    } else {
        // F(a, b; c; x) = (1 - x)^-b F(c - a, b; c; x / (x - 1))
        hyp2f1_recip(c - a, b, c, x, ln_1mx, connect).map(|y| y.with_l(y.l - b * ln_1mx))
    }
}

/// Step 8: `recip_of_x` by polynomial interpolation in `b`, between Chebyshev nodes around
/// `b - shift`, where `b - a` (or `c - a - b` if `x > 0`) is an integer.
///
/// Its error bound is heuristic: the bounds of the nodes, plus the distance to the interpolants
/// through every other node, which estimates the error of the interpolation but doesn't bound it.
fn recip_interp(a: Dd, b: Dd, c: Dd, x: f64, ln_1mx: Dd, shift: f64) -> Option<Scaled> {
    const N: usize = HYP2F1_RECUR_NODES;
    // the nodes relative to `b` (Chebyshev points of the first kind)
    let offsets: [f64; N] = array::from_fn(|j| {
        HYP2F1_RECUR_NODE_WIDTH * cospi((2 * j + 1) as f64 / (2 * N) as f64) - shift
    });
    let mut ys = [recip_of_x(a, b + offsets[0], c, x, ln_1mx, false)?; N];
    for (y, o) in ys.iter_mut().zip(offsets).skip(1) {
        *y = recip_of_x(a, b + o, c, x, ln_1mx, false)?;
    }
    // the interpolant at `b` through every `step`-th node from `first`
    let interp = |first: usize, step: usize| {
        let nodes = || ys.iter().zip(offsets).skip(first).step_by(step);
        add_exp(nodes().map(|(&y, o)| {
            // the Lagrange basis polynomial of this node at 0, with 3 roundings per factor
            let basis = nodes().filter(|&(_, k)| k != o).map(|(_, k)| k / (k - o));
            let m = y.m * basis.product::<f64>();
            let err = y.err + (3 * N) as f64 * MACHEP;
            Scaled { m, err, ..y }
        }))
    };
    let full = interp(0, 1)?;
    // the distance of `y` to `full`, relative to that (`add_exp` returns them as `m exp(l)`)
    let dist = |y: Scaled| (y.m / full.m * (y.l - full.l).hi.exp() - 1.0).abs();
    let err = full.err + dist(interp(0, 2)?).max(dist(interp(1, 2)?));
    Some(Scaled { err, ..full })
}

/// `F(a, b; c; x)` for finite `x != 0` and an integer `a` or `b = -n < 0`, with `c` not an integer
/// in `(-n, 0]`: the polynomial (DLMF 15.2.4, or 15.2.5 for an integer `c <= -n`) in double-double,
/// as its terms can cancel by `1 / eps` or more; if that is inaccurate, its Pfaff transformation
/// (DLMF 15.8.1) for `x < 1`, and its reversal about 1 (DLMF 15.8.7); at `x = 1`, Chu-Vandermonde
pub(crate) fn hyp2f1_poly_dd(
    a: impl Into<Dd>,
    b: impl Into<Dd>,
    c: impl Into<Dd>,
    x: impl Into<Dd>,
) -> Option<Scaled> {
    hyp2f1_poly_dd_with_tail::<false>(a, b, c, x)
}

pub(crate) fn hyp2f1_poly_dd_with_tail<const NEAR_EQUAL: bool>(
    a: impl Into<Dd>,
    b: impl Into<Dd>,
    c: impl Into<Dd>,
    x: impl Into<Dd>,
) -> Option<Scaled> {
    let x = x.into();
    if x.hi == 0.0 || !x.hi.is_finite() {
        return None;
    }
    let (a, b, c) = (a.into(), b.into(), c.into());
    // (`a >= b`, as in `hyp2f1_recur`, so the lower degree first)
    let (a, b) = if b.hi > a.hi { (b, a) } else { (a, b) };
    // (no factor of `(c)_n` is 0)
    let no_pole = |p: Dd, c: Dd| p.hi >= c.hi || !(c.hi <= 0.0 && c.is_integer());
    let is_poly =
        |p: Dd| p.is_integer() && no_pole(p, c) && (1.0..=HYP2F1_RECUR_MAXITER).contains(&-p.hi);
    let (p, q) = if is_poly(a) {
        (a, b)
    } else if is_poly(b) {
        (b, a)
    } else {
        return None;
    };
    let n = -p.hi;
    let y = if x == 1.0 {
        chu_vandermonde(n, q, c, true)
    } else {
        let direct = || poly_dd_impl::<NEAR_EQUAL>(n, q, c, x, true);
        let pfaff = || {
            if !(x < 1.0) {
                return None;
            }
            let w = x / (x - Dd::ONE);
            let y = poly_dd(n, c - q, c, w, true)?;
            Some(y.with_l(ln_dd(Dd::ONE - x) * n))
        };
        // `F(-n, q; d; 1 - x)` times `F(-n, q; c; 1)`, with `1 - x` exact in double-double
        let reversal = || {
            let d = q - c + (1.0 - n);
            let y = no_pole(p, d).then(|| poly_dd(n, q, d, Dd::ONE - x, true))??;
            let at_one = chu_vandermonde(n, q, c, false)?;
            Scaled::new(at_one.m * y.m, at_one.e + y.e, at_one.err + y.err + MACHEP)
        };
        let methods: [&dyn Fn() -> Option<Scaled>; 3] = [&direct, &pfaff, &reversal];
        best_of(methods.into_iter().map(|method| method()))
    };
    // (not if its mantissa is NaN or infinite, which `Scaled::new` accepts)
    y.filter(|y| y.m.is_finite())
}

pub(crate) fn poly_dd(n: f64, b: Dd, c: Dd, x: Dd, scale_c: bool) -> Option<Scaled> {
    poly_dd_impl::<false>(n, b, c, x, scale_c)
}

/// `F(-n, b; c; x)` by its terms in double-double, with geometric tail bounds for `c <= -n` and,
/// in the near-equality retry, for `c > -1/2`. If `scale_c`, use the mantissa of `c + k` to avoid
/// overflow in the term ratio for subnormal or huge `c`.
fn poly_dd_impl<const NEAR_EQUAL: bool>(
    n: f64,
    b: Dd,
    c: Dd,
    x: Dd,
    scale_c: bool,
) -> Option<Scaled> {
    // the term `t 2^te`, and the sums scaled by `2^-e`
    let (mut t, mut te, mut e) = (Dd::ONE, 0, 0);
    let (mut sum, mut sum_abs, mut k_sum_abs, mut k, mut tail) = (Dd::ONE, 1.0, 0.0, 0.0, 0.0);
    // (the mantissas of `b + k` and `x`, which avoids subnormal rounding in the update)
    let (xm, xe) = x.frexp();
    // The relative error of `x` if it was computed, as its low word can be subnormal, e.g.
    // for `1 / (1 - x)` with `x = -1.3e308`. A term `t_k` has `k` factors `x`.
    let x_err = (DENORM_MIN / x.hi.abs()).min(1.0);
    let rounding = |k: f64, sum_abs: f64, k_sum_abs: f64| {
        DD_ROUNDING * (8.0 * k_sum_abs + (k + 1.0) * sum_abs) + x_err * k_sum_abs
    };
    // For c > -1/2, |c + k| >= |c| and |(b + k)/(c + k)| <= 1 + |(b - c)/c|, with 8u slack
    // for the high-word ratios and products.
    let ratio_factor = (NEAR_EQUAL && c.hi > -0.5 && c.hi != 0.0)
        .then(|| x.hi.abs() * (1.0 + ((b - c).hi / c.hi).abs()) * (1.0 + 8.0 * MACHEP));
    while k < n {
        let (bm, be) = (b + k).frexp();
        let (cm, ce) = if scale_c { (c + k).frexp() } else { (c + k, 0) };
        t = t * (bm * (k - n)) * xm / (cm * (k + 1.0));
        te += be + xe - ce;
        k += 1.0;
        if let Some(s) = rescale_exp(t.hi) {
            (t, te) = (t.ldexp(-s), te + s);
        }
        // If k times the term overflows at the scale of the sums (e.g. the first term for
        // x = 1e308), restart them at its own scale, where they are negligible (`sum_abs` is at
        // most 2^500).
        if !(k * t.ldexp(te - e).hi).is_finite() {
            (sum, sum_abs, k_sum_abs, e) = (Dd::ZERO, 0.0, 0.0, te);
        }
        let term = t.ldexp(te - e);
        let term_abs = term.hi.abs();
        sum = sum + term;
        sum_abs += term_abs;
        k_sum_abs += k * term_abs;
        if !k_sum_abs.is_finite() {
            return None;
        }
        // Stop once the rest is below `thr`: for c <= -n and b + k > 0, the ratios of the next
        // terms are at most `r`, so the rest is at most `|t_k| r / (1 - r)` (with slack for
        // rounding). Only if the rounding of `sum` is at most `|sum| / 4`, so that the full sum is
        // at least `|sum| / 2` (hence `2 tail` below).
        let bk = (b + k).hi;
        let r = if let Some(factor) = ratio_factor.filter(|_| k < n) {
            factor * ((n - k) / (k + 1.0))
        } else if c.hi <= -n && bk > 0.0 {
            x.hi.abs() * (bk / (k + 1.0)).max(1.0) * (1.0 + 4.0 * MACHEP)
        } else {
            1.0
        };
        let abs = sum.hi.abs();
        let thr = DD_ROUNDING * abs;
        let negligible = term_abs.max(f64::MIN_POSITIVE)
            <= thr * (1.0 - r) / r * (1.0 - 4.0 * MACHEP)
            && rounding(k, sum_abs, k_sum_abs) <= abs / 4.0;
        if r < 1.0 && negligible {
            tail = thr;
            break;
        }
        if let Some(s) = rescale_exp(sum_abs) {
            sum = sum.ldexp(-s);
            [sum_abs, k_sum_abs] = [sum_abs, k_sum_abs].map(|v| ldexp_f64(v, -s));
            e += s;
        }
    }
    let err = MACHEP + (rounding(k, sum_abs, k_sum_abs) + 2.0 * tail) / sum.hi.abs();
    Scaled::new(sum.hi, e, err)
}

/// `F(-n, b; c; 1) = (c - b)_n / (c)_n` (DLMF 15.4.24) for `n >= 1` and `c` not an integer in
/// `(-n, 0]`, in double-double. If `round_subnormal`, a subnormal value is rounded with its low
/// word, so that `Scaled::to_f64` returns it without rounding the high word again.
pub(crate) fn chu_vandermonde(n: f64, b: Dd, c: Dd, round_subnormal: bool) -> Option<Scaled> {
    let cb = c - b;
    // the product `t 2^e`, with the mantissas of the factors as in `poly_dd`, or `None` if a
    // numerator is 0
    let product = (0..n as u32)
        .map(f64::from)
        .try_fold((Dd::ONE, 0), |(t, e), k| {
            let ((num, num_e), (den, den_e)) = ((cb + k).frexp(), (c + k).frexp());
            let t = (num.hi != 0.0).then(|| t * num / den)?;
            let e = e + num_e - den_e;
            Some(rescale_exp(t.hi).map_or((t, e), |s| (t.ldexp(-s), e + s)))
        });
    match product {
        Some((t, e)) => {
            let units =
                round_subnormal.then(|| t.ldexp(e - MIN_SUBNORMAL_EXP).round_subnormal_units());
            let m = units
                .filter(|v| v.is_subnormal())
                .map_or(t.hi, |v| ldexp_f64(v, -e));
            // (an addition, a product, and a division per factor)
            Scaled::new(m, e, MACHEP + 3.0 * n * DD_ROUNDING)
        },
        None => Some(Scaled::ZERO),
    }
}

/// A matrix 2^e M with a maximum row sum norm |M| below 1, and a bound of the absolute error of M
type Scaled2x2<T> = ([T; 4], i32, f64);

/// The first row (y, z) of the matrix ((y, z), (1, 0)) of the step from `power_product_term(k, ..)`
/// up, and its absolute error bound, for operations with a relative error `eps`
fn degree_step<T: Real>(k: u32, [p, u, q, v]: [T; 4], eps: f64) -> ([T; 2], f64) {
    let k = f64::from(k);
    let [j, d] = [k, k + 1.0].map(T::from_f64);
    let y = ((p - j) * u + (q - j) * v) / d;
    let z = (p + q + T::from_f64(1.0 - k)) * (u * v) / d;
    let [p, u, q, v] = [p, u, q, v].map(|v| v.to_f64().abs());
    let size = (p + k) * u + (q + k) * v + (p + q + k + 1.0) * u * v;
    // (an underflow before the division as well)
    ([y, z], (9.0 * eps * size + f64::MIN_POSITIVE) / d.to_f64())
}

/// 2^e M with M scaled by a power of 2, if in range
fn normalized<T: Real>((m, e, err): Scaled2x2<T>) -> Option<Scaled2x2<T>> {
    let (_, i) = frexp_f64(norm(m));
    let scale = ldexp_f64(1.0, -i);
    let err = (err + f64::MIN_POSITIVE) * scale;
    let finite = m.iter().map(|v| v.to_f64().abs()).sum::<f64>().is_finite();
    let m = m.map(|v| v * T::from_f64(scale));
    (finite && scale.is_normal() && err.is_finite()).then_some((m, e + i, err))
}

/// The maximum row sum norm
fn norm<T: Real>(m: [T; 4]) -> f64 {
    let [p, q, r, s] = m.map(|v| v.to_f64().abs());
    (p + q).max(r + s)
}

/// The matrix of the n steps from `power_product_term(k, ..)` up, if in range
fn degree_block<T: Real>(k: u32, n: u32, params: [T; 4], eps: f64) -> Option<Scaled2x2<T>> {
    let [zero, one] = [0.0, 1.0].map(T::from_f64);
    let start = ([one, zero, zero, one], 0.0);
    let (m, err) = (k..k + n).fold(start, |(m @ [r, s, v, w], err), k| {
        let ([y, z], step_err) = degree_step(k, params, eps);
        let next = [y * r + z * v, y * s + z * w, r, s];
        let step = norm([y, z, one, zero]);
        (next, err * (step + step_err) + (step_err + 4.0 * eps * step) * norm(m))
    });
    normalized((m, 0, err))
}

/// `degree_block` as a balanced product, in which the steps cancel within each block before they
/// amplify its error
fn degree_steps<T: Real>(k: u32, n: u32, params: [T; 4], eps: f64) -> Option<Scaled2x2<T>> {
    const BLOCK: u32 = 4;
    let block = if n <= BLOCK {
        degree_block(k, n, params, eps)
    } else {
        None
    };
    // (split a block that overflows)
    if block.is_some() || n <= 1 {
        return block;
    }
    let half = n / 2;
    let ([p, q, r, s], e0, err0) = degree_steps(k, half, params, eps)?;
    let ([t, v, w, z], e1, err1) = degree_steps(k + half, n - half, params, eps)?;
    let m = [t * p + v * r, t * q + v * s, w * p + z * r, w * q + z * s];
    let err = err0 + err1 + err0 * err1 + 4.0 * eps;
    normalized((m, e0 + e1, err))
}

/// The coefficient of `t^n` in `(1 + u t)^p (1 + v t)^q` for `params = [p, u, q, v]`, by its
/// recurrence in `n` in `T`, whose operations have a relative error `eps`
fn power_product_term<T: Real>(n: f64, params: [T; 4], eps: f64) -> Option<Scaled> {
    (0.0..=HYP2F1_RECUR_MAXITER).contains(&n).then_some(())?;
    let ([y, ..], e, err) = degree_steps(0, n as u32, params, eps)?;
    let y = y.to_f64();
    if y == 0.0 {
        // (an interval around the absolute error)
        Scaled::new(err, e, 2.0)
    } else {
        Scaled::new(y, e, err / y.abs() + MACHEP)
    }
}

/// `factor P_n^(α, β)(1 - 2w)` for an integer `n`, if accurate or certain to overflow or underflow,
/// by DLMF 18.5.7 as a coefficient of a product of powers
pub(crate) fn jacobi_powers(n: f64, [a, b, w]: [Dd; 3], factor: Scaled) -> Option<f64> {
    let s = a + b + 1.0 + n;
    // From either endpoint, whichever has the least absolute error in `f64`
    let forms = [[-s, w - 1.0, b + n, -Dd::ONE], [-s, w, a + n, Dd::ONE]];
    let log2_error = |y: Scaled| (y.m.abs() * y.err).log2() + f64::from(y.e);
    let (y, form) = forms
        .into_iter()
        .filter_map(|form| Some((power_product_term(n, form.map(|v| v.hi), MACHEP)?, form)))
        .min_by(|(y, _), (z, _)| log2_error(*y).total_cmp(&log2_error(*z)))?;
    let (y, err) = match y.times(factor).to_f64() {
        certain @ (_, 0.0) => certain,
        _ => power_product_term(n, form, DD_ROUNDING)?
            .times(factor)
            .to_f64(),
    };
    (err <= HYP2F1_RECUR_TOL).then_some(y)
}

// The direct series, if a bound on its term ratios shows that it is short.
#[cold]
fn short_direct(a: Dd, b: Dd, c: Dd, w: Dd) -> Option<Scaled> {
    let dist = (c.hi - c.hi.round()).abs();
    if b.lo != 0.0
        || c.lo != 0.0
        || c.hi >= -1.0
        || dist == 0.0
        || !(2.0 * c.hi..c.hi).contains(&b.hi)
    {
        return None;
    }

    // For 0 < a <= 1, the ratios are at most w (1 + gap/|c + k|), with w = 1 - 2h. Outside
    // |c + k| < d that is at most 1 - h, and inside, for at most 2d + 1 ratios,
    // (1 - h) 2^growth, as 2^growth bounds 1 + gap/dist.
    let h = (1.0 - w.hi) / 2.0;
    let gap = c.hi - b.hi;
    let d = (gap / h).floor() + 1.0;
    let growth = f64::from(frexp_f64(gap / dist).1.max(0) + 1);
    // (1 - h)^n <= 2^(-nh). Include 1/h for the geometric tail and target MACHEP / 2.
    let bits = f64::from(f64::MANTISSA_DIGITS) + f64::from(2 - frexp_f64(h).1);
    let n = ((bits + (2.0 * d + 1.0) * growth) / h).floor() + 1.0;
    // The partial sum is at least 1 before the pole. Only try if the sum is short.
    if n >= (-c.hi).min(-b.hi * (1.0 - w.hi)) || n > HYP2F1_MAXITER as f64 {
        return None;
    }
    let mut budget = n;
    let mut y = series_weighted(a, b, c, w, &mut budget, None, n)?;
    y.err += MACHEP / 2.0;
    (y.err <= HYP2F1_ETHRESH).then_some(y)
}

/// `F(a, b; c; x)` by steps 1 to 5, with `ln_1mx = ln(1 - x)`
fn hyp2f1_recur_dd(a: Dd, b: Dd, c: Dd, x: f64, ln_1mx: Dd) -> Option<Scaled> {
    // `z`, `w`, and the combinations `(p, q, s)` of step 1
    let (z, w, combinations) = if x < 0.0 {
        // (if x is huge, w rounds to 1, and the series fails)
        let w = Dd::new(x) / (Dd::new(x) - 1.0);
        (x, w, neg_z_combinations(a, b, c))
    } else {
        let (ca, cb, zero) = (c - a, c - b, Dd::ZERO);
        let cab = ca - b;
        let combinations = [(a, cb, zero), (cb, a, cab), (ca, b, cab), (b, ca, zero)];
        (x / (x - 1.0), Dd::new(x), combinations)
    };
    // 1 - z, which is 1 - x if x < 0, and 1 / (1 - x) else, and its log
    let (one_mz, ln_1mz) = if x < 0.0 {
        (Dd::ONE - x, ln_1mx)
    } else {
        (1.0 / (Dd::ONE - x), -ln_1mx)
    };
    // the polynomial cases of step 2
    let poly = hyp2f1_poly(combinations, c, w, ln_1mx, (one_mz, ln_1mz));
    if err_of(poly) <= HYP2F1_RECUR_TOL {
        return poly;
    }
    if x >= HYP2F1_RECUR_NEAR1
        && a.hi > 0.0
        && a <= Dd::ONE
        && let Some(y) = short_direct(a, b, c, w)
    {
        return Some(y);
    }
    // the 1/x transformation (step 4), or the 1/t transformation (step 5)
    let try_recip = || recip_of_x(a, b, c, x, ln_1mx, false);
    // For x < -1 or x >= 0.9, first try that, as its series are much shorter if w is near 1.
    let recip_first =
        !(-1.0..HYP2F1_RECUR_NEAR1).contains(&x) && !pfaff_before_recip(a, b, c, x, w);
    let recip = recip_first.then(try_recip).flatten();
    if err_of(recip) <= HYP2F1_ETHRESH {
        return recip;
    }
    let best = min_err(best_combination(combinations, c, z, w, ln_1mx), recip);
    // Else, if that fails, try it last (step 5).
    if !recip_first && !(err_of(best) <= HYP2F1_RECUR_TOL) {
        min_err(best, try_recip())
    } else {
        best
    }
}

/// Whether, at `x < -1`, the Pfaff series (positive terms, `w <= |1/x|`) should come before the
/// 1/x transformation, because its nonterminating `b` series would cancel too much
fn pfaff_before_recip(a: Dd, b: Dd, c: Dd, x: f64, w: Dd) -> bool {
    let positive_pfaff = x < -1.0 && w.hi <= -1.0 / x && c.hi > 0.0 && b.hi < 0.0 && a.hi > 1.0;
    if !positive_pfaff {
        return false;
    }
    // The reciprocal b series starts like (-r)^k/k!, suggesting exp(2r) cancellation.
    let r = -b.hi * (a.hi - c.hi) / ((a.hi - b.hi - 1.0) * (1.0 - x));
    let cancels = 2.0 * r > (HYP2F1_ETHRESH / MACHEP).ln();
    // Keep reciprocal priority when its other form terminates, or would if `a` lost its low word.
    let terminates = a.hi.fract() == 0.0 || (c - b).is_integer();
    cancels && !terminates
}

/// `(r, e + k)` with `exp(l) = 2^k exp(r)` and `|r| <= ln(2) / 2`
pub(crate) fn split_exp(l: Dd, e: i32) -> (Dd, i32) {
    // If `|k|` is so large that it's clamped, then so is `e + k`, since `|e|` is at most about 1e9
    // (2^1000 per term), and the value overflows or underflows.
    let k = (l.hi / LN_2).round().clamp(-1e12, 1e12);
    let e = (f64::from(e) + k).clamp(-1e9, 1e9) as i32;
    (l - Dd::LN_2 * k, e)
}

/// `exp(l)` rounded once from double-double, also if subnormal
pub(crate) fn exp_rounded(l: Dd) -> f64 {
    let (r, e) = split_exp(l, 0);
    r.exp().ldexp_rounded(e)
}

/// `m exp(l)` rounded once from double-double, including overflow and subnormal results.
/// Requires a finite, nonzero multiplier `m`.
pub(crate) fn exp_rounded_times(l: Dd, m: Dd) -> f64 {
    let (m, e) = m.frexp();
    let (r, e) = split_exp(l, e);
    // The reduced mantissa has magnitude at least 2^(-3/2).
    if e > f64::MAX_EXP + 1 {
        return f64::INFINITY.copysign(m.hi);
    }
    (m * r.exp()).ldexp_rounded(e)
}

/// `y` with `exp(l)` folded into `m 2^e` (so `l = 0`), and its roundings into the error bound
pub(crate) fn fold_exp(y: Scaled) -> Scaled {
    let (r, e) = split_exp(y.l, y.e);
    // For an unclamped `k`, `exp(r.lo)` rounds to 1. It is left out, as `r` is huge for a clamped
    // `k`, where `m` must keep its sign.
    let (m, l) = (y.m * r.hi.exp(), Dd::ZERO);
    // (the roundings of `exp` and the product, and `exp(r.lo)`)
    let err = y.err + 4.0 * MACHEP;
    Scaled { m, e, l, err }
}

/// Step 7: `F(a, b; c; x)` by recurring down in `c` from start values by `hyp2f1_recur_dd`, with
/// `ln_1mx = ln(1 - x)`, where `err` is the error bound of steps 1 to 6
fn hyp2f1_recur_shifted(a: Dd, b: Dd, c: Dd, x: f64, ln_1mx: Dd, err: f64) -> Option<Scaled> {
    let x_dd = Dd::new(x);
    let z_pfaff = x_dd / (x_dd - 1.0);
    // `(p, q, z)` of `F(p, q; c + k; z)`, and the direction `(i, j)` of `(a, b)` along which it's a
    // multiple of `F(a + i k, b + j k; c + k; x) (1 - x)^(i j k)` (DLMF 15.8.1)
    let forms = [
        (a, b, x_dd, 0.0, 0.0),
        (c - a, c - b, x_dd, 1.0, 1.0),
        (a, c - b, z_pfaff, 0.0, 1.0),
        (c - a, b, z_pfaff, 1.0, 0.0),
    ];
    best_of(forms.into_iter().map(|(p, q, z, i, j)| {
        // (if c > max(0, q), only if steps 1 to 6 nearly succeeded, see the module docs)
        let n = recur_start(q, c);
        if c.hi > q.hi.max(0.0) && err > HYP2F1_RECUR_SHIFT_TOL || n > HYP2F1_RECUR_MAXITER {
            return None;
        }
        // (only the start values that we would return)
        let start = |k: f64| {
            let y = hyp2f1_recur_dd(a + i * k, b + j * k, c + k, x, ln_1mx);
            let y = y.filter(|y| y.err <= HYP2F1_RECUR_TOL)?;
            Some(y.with_l(y.l + ln_1mx * (i * j * k)))
        };
        let (y_n, y_n1) = (start(n)?, start(n + 1.0)?);
        // (with `y_(n+1)` relative to `exp(y_n.l)`)
        let y_n1 = fold_exp(y_n1.with_l(y_n1.l - y_n.l));
        Some(recur_down(n, y_n, y_n1, coefs_c(p, q, c, z))?.with_l(y_n.l))
    }))
}

/// `F(a, b; c; x)` for real `x < 1` with `x != 0`, or any finite `x` for a non-positive integer
/// `c` (see the module docs). Its error bound (that of `Scaled::to_f64`) is too large if it
/// exceeds `HYP2F1_RECUR_TOL`.
pub(crate) fn hyp2f1_recur(
    a: impl Into<Dd>,
    b: impl Into<Dd>,
    c: impl Into<Dd>,
    x: f64,
) -> Option<Scaled> {
    hyp2f1_recur_impl(a, b, c, x, false)
}

/// `hyp2f1_recur`, which may return a signed infinity before the interpolation in the balance if
/// `allow_overflow_exit`, for callers that use the result as the final binary64 value.
pub(crate) fn hyp2f1_recur_impl(
    a: impl Into<Dd>,
    b: impl Into<Dd>,
    c: impl Into<Dd>,
    x: f64,
    allow_overflow_exit: bool,
) -> Option<Scaled> {
    let (a, b, c) = (a.into(), b.into(), c.into());
    // (beyond 1e15, the coefficients of the recurrence can overflow)
    let in_range =
        x != 0.0 && x.is_finite() && [a, b, c].iter().all(|v| (-1e15..=1e15).contains(&v.hi));
    if !in_range {
        return None;
    }
    // In a fixed order, as step 7 is not symmetric in `a` and `b`: the larger first, which was more
    // often accurate in our tests.
    let (a, b) = if b > a { (b, a) } else { (a, b) };
    if c.hi <= 0.0 && c.is_integer() {
        return hyp2f1_poly_dd(a, b, c, x);
    }
    if x >= 1.0 {
        return None;
    }
    // (`log1p` of `Dd` is only as accurate as that of `f64`, but `ln_dd` is accurate)
    let ln_1mx = ln_dd(Dd::ONE - x);
    // DLMF 15.4.6, as no step below has a polynomial of degree 0
    if a == c || b == c {
        let power = if b == c { a } else { b };
        return Some(Scaled::new(1.0, 0, 0.0)?.with_l(-power * ln_1mx));
    }
    let mut best = hyp2f1_recur_dd(a, b, c, x, ln_1mx);
    // step 6
    if !(err_of(best) <= HYP2F1_RECUR_TOL) && c.hi < 0.0 {
        best = min_err(best, recip_of_x(a, b, c, x, ln_1mx, true));
    }
    let err = err_of(best);
    if err <= HYP2F1_RECUR_TOL {
        return best;
    }
    best = min_err(best, hyp2f1_recur_shifted(a, b, c, x, ln_1mx, err));
    if err_of(best) <= HYP2F1_RECUR_TOL {
        return best;
    }
    // Step 8, with `eps` the distance of `b - a` (or `c - a - b` if `x > 0`) to an integer. Last,
    // as its error bound is heuristic.
    let m = if x < 0.0 { b - a } else { c - a - b };
    let eps = (m - m.hi.round()).hi;
    if eps.abs() <= HYP2F1_RECUR_NEAR_INT {
        // Skip the interpolation once the result overflows, if its first-order error is at
        // most sqrt(HYP2F1_RECUR_TOL).
        if let Some(y) = best.filter(|y| allow_overflow_exit && y.err * y.err <= HYP2F1_RECUR_TOL) {
            let y = fold_exp(y);
            // Halving in the exponent is exact and leaves room for error and rounding.
            let half = ldexp_f64(y.m, y.e - 1);
            if y.m.is_finite() && half.is_infinite() {
                return Scaled::new(half, 0, 0.0);
            }
        }
        let shift = if x < 0.0 { eps } else { -eps };
        best = min_err(best, recip_interp(a, b, c, x, ln_1mx, shift));
    }
    best
}

#[cfg(test)]
mod tests {
    use super::{
        Dd, HYP2F1_RECUR_TOL, Scaled, coefs_c, dd, exp_rounded, gamma_quot, hyp2f1_recur, ln_dd,
        ln_gamma, psi_dd, recur_down,
    };
    use crate::consts::DENORM_MIN;
    use crate::utils::pow2;

    #[test]
    fn test_ln_dd_near_one() {
        let x = 1.0 - pow2(-53);
        let expected = dd(-pow2(-53), -pow2(-107));
        assert!((ln_dd(x) - expected).abs().hi <= pow2(-158));

        let x = dd(1.0, pow2(-60));
        let expected = dd(x.lo, -pow2(-121));
        assert!((ln_dd(x) - expected).abs().hi <= pow2(-175));

        for lo in [-DENORM_MIN, DENORM_MIN] {
            assert_eq!(ln_dd(dd(1.0, lo)), Dd::new(lo));
        }
    }

    #[test]
    fn test_ln_dd_low_part() {
        let x = dd(1.23, pow2(-55));
        // Arb at the exact sum of the two words.
        let expected = dd(0.207_014_169_384_326_12, 1.099_277_669_699_777_1e-17);
        assert!((ln_dd(x) - expected).abs().hi <= 2e-32);
    }

    #[test]
    fn test_ln_gamma_near_pole() {
        // Arb; `-n + e` with `e = +-1e-17` only in the low word
        let ln_gamma_at = |n: f64, e| ln_gamma(dd(-n, e)).map(|(v, sign, _)| (v.hi, sign));
        assert_eq!(ln_gamma_at(1.0, 1e-17), Some((39.143_946_580_898_78, -1.0)));
        assert_eq!(ln_gamma_at(1.0, -1e-17), Some((39.143_946_580_898_78, 1.0)));
        assert_eq!(ln_gamma_at(2.0, 1e-17), Some((38.450_799_400_338_83, 1.0)));
        assert_eq!(ln_gamma_at(1.0, 0.0), None);
    }

    #[test]
    fn test_ln_gamma_non_finite() {
        for (hi, lo) in [(1.0, f64::NAN), (1.0, f64::INFINITY), (f64::NAN, 0.0)] {
            assert!(ln_gamma(dd(hi, lo)).is_none(), "{hi:e} + {lo:e}");
        }
    }

    #[test]
    fn test_gamma_quot() {
        // Arb; the last two are next to a pole
        for (v, e, desired) in [
            (2.5, 1e-3, 0.703_649_225_211_809_1_f64),
            (1.0, -2.5e-4, -0.577_462_985_633_150_5),
            (1000.0, 2.5e-4, 6.913_222_526_976_623),
            (0.24, 1e-9, -4.406_160_326_799_55),
            (-7.3, -3.3e-5, 4.336_750_268_419_202),
            (0.98, 0.04, -0.570_759_743_970_275_3),
            (13.5, -0.04, 2.436_589_945_228_180_4),
            (-7.3, 0.02, 4.699_610_668_760_759),
            (-135.999_997_964, -2.0344e-6, -624_989_001.899_548_8),
            (-399.999_999_998_5, 1e-12, -666_229_553.282_955_2),
        ] {
            let (y, err) = gamma_quot(Dd::new(v), Dd::new(e)).unwrap();
            let tol = 1e-14 * desired.abs().max(1.0);
            assert!((y - desired).abs() <= err && err <= tol, "{y} {err}");
        }
        // psi(v) at a subnormal e, whatever the branch, and to within the bound at the smallest
        // normal ones, where e / (v + i) is subnormal
        let tiny = DENORM_MIN;
        for (v, e, desired) in [
            (1.0, tiny, -0.577_215_664_901_532_9),
            (-7.3, -tiny, 4.337_307_305_510_05),
            (0.3, 4.0 * f64::MIN_POSITIVE, -3.502_524_222_200_133),
            (12.5, -f64::MIN_POSITIVE, 2.485_195_651_274_912_3),
        ] {
            let (y, err) = gamma_quot(Dd::new(v), Dd::new(e)).unwrap();
            assert!((y - desired).abs() <= err && err <= 1e-14, "{y} {err}");
        }
        // ψ at e = 0, and None at a pole of Γ(v) or Γ(v + e)
        let (one, pole, e) = (Dd::ONE, Dd::new(-3.0), Dd::new(1.0 / 4096.0));
        assert_eq!(gamma_quot(one, Dd::ZERO), psi_dd(one));
        assert_eq!(gamma_quot(pole, e), None);
        assert_eq!(gamma_quot(pole + e, -e), None);
    }

    #[test]
    fn test_recur_down_start_errors() {
        // y_0 = y_2 / 8 (as B_1 = 0), so the error of y_2 carries over, although u_1 = 0
        let y = |m, err| Scaled::new(m, 0, err).unwrap();
        let (p, q, c, z) = (Dd::new(3.5), Dd::new(1.5), Dd::ONE, Dd::new(-0.5));
        let y_0 = recur_down(1.0, y(0.5, 0.0), y(0.8, 1e-6), coefs_c(p, q, c, z)).unwrap();
        assert!((y_0.m - 0.1).abs() < 1e-15 && y_0.err >= 1e-6, "{y_0:?}");
    }

    #[test]
    fn test_hyp2f1_recur_interp() {
        // Arb; step 8 at an integer `b - a` and `c - a - b`, and at 5e-4 from one: within its error
        // bound
        for (a, b, c, x, desired) in [
            (-130.5, -106.5, 88.75, -56.25, -7.673_134_033_185_444e147),
            (-209.25, 294.875, 145.625, 0.955, -1.377_551_721_883_881_6e-135),
            (-129.875, -111.875_5, 121.5, -71.875, -2.123_783_401_591_176_3e153),
            (-294.75, 181.0, -146.750_5, 0.984, -9.089_494_319_571_015e122),
        ] {
            let (y, err) = hyp2f1_recur(a, b, c, x).map(Scaled::to_f64).unwrap();
            assert!((y / desired - 1.0).abs() <= err && err <= HYP2F1_RECUR_TOL, "{y} {err}");
        }
    }

    #[test]
    fn test_exp_rounded() {
        // (2^52 - 1/2 - 2^-8) times the smallest subnormal (Arb), which `ldexp` alone rounds up to
        // the smallest normal
        let l = dd(-708.396_418_532_264_1, -2.758_730_638_543_521_8e-14);
        assert_eq!(exp_rounded(l), f64::MIN_POSITIVE - DENORM_MIN);
        assert_eq!(exp_rounded(Dd::new(-1e300)), 0.0);
        assert_eq!(exp_rounded(Dd::new(1e300)), f64::INFINITY);
    }

    #[test]
    fn test_hyp2f1_recur_connect() {
        // Arb; step 6 for x < 0 and 0 < x < 1: within its error bound
        for (a, b, c, x, desired) in [
            (-430.375, -193.75, -651.5, -18.5, 9.891_276_940_572_099e225),
            (786.875, 195.75, -474.75, 0.05, 2.450_524_293_296_754_5e-7),
        ] {
            let (y, err) = hyp2f1_recur(a, b, c, x).map(Scaled::to_f64).unwrap();
            assert!((y / desired - 1.0).abs() <= err && err <= HYP2F1_RECUR_TOL, "{y} {err}");
        }
    }

    #[test]
    fn test_hyp2f1_recur_overflow() {
        // the terms or their ratios over- or underflow: fail instead of returning e.g. NaN or 1.0
        // (direct sums of the series in high precision)
        for (a, b, c, x, desired) in [
            (10.1, 0.2, 1.4e-309, -0.18, -9.670_216_976_660_568e307),
            (5e-324, 2000.3, 10.7, 0.5, 6.216_729_240_191_533e249),
            (10.0, 9e306, 1e308, 0.5, 1.584_770_156_297_082),
            (0.125, 1.135, -20.2, -1e308, 7.103_393_504_675_01e-39),
            (1e-150, 1e-200, -1000.5, 0.8, -5.767_096_442_064_845e249),
            (1e-140, 1e-180, -1000.5, 0.8, -5.767_096_442_064_845e279),
        ] {
            let actual = hyp2f1_recur(a, b, c, x).map(Scaled::to_f64);
            let actual = actual.filter(|&(_, err)| err <= HYP2F1_RECUR_TOL);
            assert!(
                actual.is_none_or(|(y, _)| (y / desired - 1.0).abs() < 1e-10),
                "{actual:?} != {desired}"
            );
        }
    }
}
