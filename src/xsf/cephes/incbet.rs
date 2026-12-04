//! Translated into pure Rust from `xsf/cephes/incbet.h` (scipy/xsf@09c93c7).
//!
//! Cephes Math Library, Release 2.3:  March, 1995
//! Copyright 1984, 1995 by Stephen L. Moshier
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.

use crate::ext::ln_dd;
use crate::utils::{
    EGAMMA, FRAC_PI_SQ_6, MIN_SUBNORMAL_EXP, SQRT_EPSILON, SQRT_TAU_DOWN, mul_exp, pow2,
};
use crate::xsf::cephes::beta::BETA_ASYMP_FACTOR;
use crate::xsf::cephes::consts::{MACHEP, MAXGAM, MAXLOG, MINLOG};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64};
use crate::xsf::cephes::polevl::polevl;
use crate::xsf::cephes::unity::ZETA;
use crate::xsf::cephes::zeta::{ZETA_A, ZETA_ASYMPTOTIC_Q};
use crate::xsf::cephes::{
    LGAM_STIRLING_MIN, beta, lbeta, lgam_stirling_corr, ln_pow_beta, psi, zeta,
};
use crate::xsf::faddeeva::erfcx;
use crate::xsf::log::log1pmx;
use crate::xsf::trigamma;

use core::f64::consts::{LN_2, SQRT_2, TAU};

/// `min(a, b)` above which `B(a, b)` is always subnormal.
const INCBET_DEEP_TAIL_MIN: f64 = 1.0 + MAXLOG / (2.0 * LN_2);
/// Largest `lambda / min(a, b)` for the near-mean expansion.
const INCBET_BASYM_LAMBDA_MAX: f64 = 0.03;

const INCBET_BIG: f64 = 4.503_599_627_370_496e15;
const INCBET_BIGINV: f64 = 2.220_446_049_250_313e-16;

/// If `a` and `b` are both below this, `I_x(a, b)` is `b / (a + b)` up to a relative
/// `745 max(a, b) < eps`
pub(super) const INCBET_TINY: f64 = 1e-3 * MACHEP;

/// If `m = a max(|ln(x)|, 1/b)` is at most this, `1 - incbet_apser` is `I_x(a, b)` up to its
/// neglected terms of ~`1.3 m^3 < eps` (measured)
const INCBET_APSER_MAX: f64 = 1e-9;

/// Largest `m = a max(|ln(x)|, 1/b)` for `1 - incbet_apser`, whose O(m^3) absolute truncation
/// error stays below eps (measured)
const INCBET_APSER_COMPL_MAX: f64 = 3e-6;

/// `incbet_pseries_compl` is used for `a` up to this, where `1 - incbet_pseries` would cancel and
/// its series in `a` converges fast
const INCBET_PSERIES_COMPL_MAX: f64 = 0.1;

/// Largest `a (1 - x)` for `incbet_pseries_compl` if `b <= INCBET_PSERIES_COMPL_MAX`, where the
/// continued fractions converge slowly; above it, `incbet_pseries_compl` cancels (measured)
const INCBET_PSERIES_COMPL_AY_MAX: f64 = 0.5;

/// Lazy beta and log beta values for a fixed pair of positive shapes, in either order.
#[derive(Default)]
pub(super) struct IncbetNorm {
    beta: Option<f64>,
    lbeta: Option<f64>,
}

/// `t / (a B(a, b))` if `a` or `b` is subnormal, where `B(a, b)` and `1 / a` can overflow
///
/// Unlike in xsf, which returns NaN or 0 then.
///
/// Here `1 / (a B(a, b)) = b / (a + b) Gamma(a + b + 1) / (Gamma(a + 1) Gamma(b + 1))`, and the
/// ratio of Gamma functions is 1 up to `min(a, b) (psi(a + b + 1) + gamma) < eps`. If `b / (a + b)`
/// is subnormal, `t` is divided first, so that the product keeps its digits.
///
/// Unlike in xsf, `t` is evaluated only if subnormal beta normalization is needed.
fn incbet_subnormal_div_a_beta(a: f64, b: f64, t: impl FnOnce() -> f64) -> Option<f64> {
    if a.min(b) >= f64::MIN_POSITIVE {
        return None;
    }
    let t = t();
    let r = b / (a + b);
    Some(if r >= f64::MIN_POSITIVE {
        t * r
    } else {
        t / (a + b) * b
    })
}

/// The sum of the power series `x^a / B(a, b) (1 / a + sum_(n >= 1) (1 - b)_n / n! x^n / (a + n))`
/// of `I_x(a, b)`, without its `1 / a` term
pub(crate) fn incbet_pseries_sum(a: f64, b: f64, x: f64) -> f64 {
    incbet_pseries_sum_to(a, b, x, MACHEP * (1.0 / a))
}

/// `incbet_pseries_sum`, up to terms of at most `z`
pub(crate) fn incbet_pseries_sum_to(a: f64, b: f64, x: f64, z: f64) -> f64 {
    let mut u = (1.0 - b) * x;
    let mut v = u / (a + 1.0);
    let t1 = v;
    let mut t = u;
    let mut n = 2.0;
    let mut s = 0.0;
    while v.abs() > z {
        u = (n - b) * x / n;
        t *= u;
        v = t / (a + n);
        s += v;
        n += 1.0;
    }
    s + t1
}

/// `x^p`, given `y = 1 - x`
///
/// Unlike in xsf, the larger of `x` and `y`, which can be `1 -` the smaller rounded, is corrected,
/// as `x^p` amplifies its rounding error `p` times: with `e = (1 - x) - y` (exact by Sterbenz),
/// this is `(x + e)^p = x^p exp(p ln(1 + e / x))`.
fn incbet_pow(x: f64, y: f64, p: f64) -> f64 {
    if x <= y {
        return x.powf(p);
    }
    let r = ((1.0 - x) - y) / x;
    // to first order, which errs by `~(p r)^2 / 2`
    if (p * r).abs() < SQRT_EPSILON {
        return x.powf(p) * (1.0 + p * r);
    }
    // squared, as `x^p` can underflow where `(x + e)^p` does not, and by the log of the latter if
    // `x^(p/2)` does too
    let h = x.powf(0.5 * p);
    if !h.is_normal() {
        return (p * (-y).ln_1p()).exp();
    }
    let h = h * (0.5 * p * r.ln_1p()).exp();
    h * h
}

/// `ln(x)`, given `y = 1 - x`, as `ln_1p(-y)` if `x` is the larger and not exactly `1 - y` (see
/// `incbet_pow`), and else as in xsf, as the callers amplify a different rounding `a` times
fn incbet_ln(x: f64, y: f64) -> f64 {
    if x <= y || (1.0 - x) - y == 0.0 {
        x.ln()
    } else {
        (-y).ln_1p()
    }
}

/// Whether the bound `e ((a + b) x)^a` puts `I_x(a, b)` below `2^cutoff_exp` for `b >= 1`.
/// The `+ 1` covers rounding of `(a + b) x`, and the `- 2` covers Euler's number `e < 2^2`.
fn incbet_pseries_tail_below(a: f64, b: f64, x: f64, cutoff_exp: i32) -> bool {
    if b < 1.0 {
        return false;
    }
    let (_, exp) = frexp_f64(((a + b) * x).max(f64::MIN_POSITIVE));
    a * f64::from(exp + 1) <= f64::from(cutoff_exp - 2)
}

/// Power series for incomplete beta integral.
/// Use when b*x is small and x not too close to 1.
fn incbet_pseries(a: f64, b: f64, x: f64, y: f64, norm: &mut IncbetNorm) -> f64 {
    let ln_x = x.ln();
    // Unlike in xsf, `I_x(a, b) = 1 - O(a)` is computed as `1 - incbet_apser` for tiny `a`, up to
    // where the series cancels (`INCBET_APSER_COMPL_MAX`)
    if a * ln_x.abs().max(1.0 / b) <= INCBET_APSER_COMPL_MAX {
        return 1.0 - incbet_apser(a, b, x);
    }
    let u = a * if x <= y { ln_x } else { incbet_ln(x, y) };
    // Unlike in xsf, skip the series when the tail rounds to zero.
    if u < -MAXLOG && incbet_pseries_tail_below(a, b, x, MIN_SUBNORMAL_EXP - 1) {
        return 0.0;
    }

    let ai = 1.0 / a;
    let mut s = incbet_pseries_sum(a, b, x);
    if let Some(p) = incbet_subnormal_div_a_beta(a, b, || x.powf(a) * (a * s + 1.0)) {
        return p;
    }
    s += ai;

    // Unlike in xsf, also for `a + b >= MAXGAM` (see `incbet_xy`)
    let bt = if u > -MAXLOG {
        *norm.beta.get_or_insert_with(|| beta(a, b))
    } else {
        0.0
    };
    if bt >= f64::MIN_POSITIVE {
        let t = 1.0 / bt;
        // `triple_product(s, t, pow(x, a))` in xsf, which only disables optimizations for gcc on
        // 32-bit x86, to prevent aggressive optimizations from degrading accuracy
        s = (s * t) * incbet_pow(x, y, a);
    } else {
        let t = incbet_pseries_log(a, b, x, u, s, norm);
        // Unlike in xsf, also 0 if `t` is NaN, as `lbeta` can be `inf - inf` if `a` and `b` are
        // both huge, where `x^a` underflows
        s = if t >= MINLOG { t.exp() } else { 0.0 };
    }
    s
}

/// Unlike in xsf, return the log of the series result.
#[inline]
fn incbet_pseries_log(a: f64, b: f64, x: f64, u: f64, s: f64, norm: &mut IncbetNorm) -> f64 {
    let t = -*norm.lbeta.get_or_insert_with(|| lbeta(a, b)) + u + s.ln();
    incbet_ln_pow_asymp(a, b, x, t).map_or(t, |p| p + s.ln())
}

/// The factor by which the rounding of `p ln(v) - lbeta(p, q)` beyond `|t| eps` must exceed all
/// that of `incbet_ln_pow_asymp`, as the error of either form is random within its bound
const INCBET_LN_POW_MIN_GAIN: f64 = 2.0;

/// `p ln(v) - lbeta(p, q)` (`t`) as `p ln(q v) - ln_pow_beta(q, p)` if `q > BETA_ASYMP_FACTOR
/// max(p, 1)` and the former rounds `INCBET_LN_POW_MIN_GAIN` times more, else `None`
///
/// Unlike in xsf, which loses the `p ln(q)` of `lbeta` (`lbeta_asymp`) to cancellation. On top of
/// the `|t| eps` that both lose, the former rounds by up to `(p ln(q) + p |ln(v)|) eps`, the
/// latter by up to `(p |ln(q v)| + p + |ln_pow_beta|) eps`, with `p eps` from rounding `q v`, so
/// only if that is normal. Where `|t|` dominates, either may be the more accurate.
pub(crate) fn incbet_ln_pow_asymp(p: f64, q: f64, v: f64, t: f64) -> Option<f64> {
    let qv = q * v;
    if q <= BETA_ASYMP_FACTOR * p.max(1.0) || qv < f64::MIN_POSITIVE {
        return None;
    }
    let ln_qv = qv.ln();
    let ln_pb = ln_pow_beta(q, p);
    let excess = p * (q.ln() + v.ln().abs());
    let bound_pow = p * (ln_qv.abs() + 1.0) + ln_pb.abs() + t.abs();
    (excess >= INCBET_LN_POW_MIN_GAIN * bound_pow).then_some(p * ln_qv - ln_pb)
}

/// `ln(x) + psi(b)`, as `ln(b x)` for `b eps > 0.02`, where `psi(b)` is `ln(b)` up to `eps / 0.04`,
/// which avoids the cancellation
fn incbet_ln_x_psi(b: f64, x: f64) -> f64 {
    if b * MACHEP <= 0.02 {
        x.ln() + psi(b)
    } else {
        (b * x).ln()
    }
}

const INCBET_ZETA_CORRECTIONS: usize = 6;
const INCBET_ZETA_MAX_K: usize = 20;
// The truncation error is at most twice the first omitted term, which is bounded by (7/6) q^-15,
// so it is below 2^-58 from q ~= 15.4 on.
const INCBET_ZETA_MIN_Q: usize = 16;

// First six Euler-Maclaurin correction coefficients of q^(k-1) * zeta(k, q).
const INCBET_ZETA_COEFFS: [[f64; INCBET_ZETA_CORRECTIONS]; INCBET_ZETA_MAX_K - 1] = {
    let mut coeffs = [[0.0; INCBET_ZETA_CORRECTIONS]; INCBET_ZETA_MAX_K - 1];
    let mut k = 2;
    while k <= INCBET_ZETA_MAX_K {
        let mut rising = k as f64;
        let mut j = 0;
        while j < INCBET_ZETA_CORRECTIONS {
            coeffs[k - 2][INCBET_ZETA_CORRECTIONS - 1 - j] = rising / ZETA_A[j];
            j += 1;
            rising *= ((k + 2 * j - 1) * (k + 2 * j)) as f64;
        }
        k += 1;
    }
    coeffs
};

/// `1 - I_x(a, b)` for small `a`, `b x <= 1` and `x <= 0.95`, as `-expm1(ln(I_x(a, b)))`
///
/// Here `I_x(a, b) = x^a (1 + a s) / (a B(a, b))`, with `s` from `incbet_pseries_sum`, and
///
/// ```text
/// ln(a B(a, b)) = ln(1 + a/b) - a (gamma + psi(1 + b))
///                 + sum_{k >= 2} (-a)^k (zeta(k) - zeta(k, 1 + b)) / k,
/// ```
///
/// from the Taylor series of `lgam1p(a)` and `ln(Gamma(1 + b + a) / Gamma(1 + b))` in `a`
/// (DLMF 5.7.3 and 5.15.1), which avoids the cancellation of `1 - incbet_pseries`.
fn incbet_pseries_compl(a: f64, b: f64, x: f64) -> f64 {
    // `s` is needed up to ~eps, not ~eps / a as in `incbet_pseries`
    let s = incbet_pseries_sum_to(a, b, x, MACHEP);
    let mut ln_i = a * (incbet_ln_x_psi(1.0 + b, x) + EGAMMA) + (a * s).ln_1p() - (a / b).ln_1p();
    let mut t = -a;
    // Unlike in xsf, reuse the integer Hurwitz zeta evaluations at 1 from lgam1p.
    let zetas = &*ZETA;
    let q = 1.0 + b;
    // Unlike in xsf's `zeta`, reuse the powers of the shifted prefix across k.
    let mut powers = [(0.0, 0.0); INCBET_ZETA_MIN_Q - 1];
    let mut count = 0;
    let mut shifted = q;
    while shifted < INCBET_ZETA_MIN_Q as f64 {
        let inv = 1.0 / shifted;
        powers[count] = (inv, inv);
        shifted += 1.0;
        count += 1;
    }
    let r = if shifted <= ZETA_ASYMPTOTIC_Q {
        1.0 / shifted
    } else {
        0.0
    };
    let r2 = r * r;
    let mut scale = 1.0;
    for k in 2_u32.. {
        t *= -a;
        let z = zetas
            .get((k - 2) as usize)
            .copied()
            .unwrap_or_else(|| zeta(f64::from(k), 1.0));
        let kf = f64::from(k);
        scale *= r;
        let zq = match INCBET_ZETA_COEFFS.get((k - 2) as usize) {
            Some(coeffs) if r != 0.0 => {
                let tail = scale * (1.0 / (kf - 1.0) + 0.5 * r + r2 * polevl(r2, coeffs));
                // Add prefix terms from smallest to largest.
                powers[..count]
                    .iter_mut()
                    .rev()
                    .fold(tail, |sum, (inv, power)| {
                        *power *= *inv;
                        sum + *power
                    })
            },
            _ => zeta(kf, q),
        };
        let term = t * (z - zq) / kf;
        ln_i -= term;
        if term.abs() <= MACHEP * ln_i.abs() || ln_i.is_nan() {
            break;
        }
    }
    -ln_i.exp_m1()
}

/// `1 - I_x(a, b)` for tiny `a`, `b x <= 1` and `x <= 0.95` (`apser` of TOMS 708 \[1\])
///
/// To second order in `a`, with `gamma` the Euler-Mascheroni constant, `c = ln(x) + psi(b) + gamma`
/// and `S_k = sum_{j >= 1} (1 - b)_j x^j / (j^k j!)`,
///
/// ```text
/// 1 - I_x(a, b) = -a (c + S_1) - a^2 ((psi'(b) - pi^2 / 6 + c^2) / 2 - S_2 + c S_1),
/// ```
///
/// where the neglected terms are smaller by a factor of ~`1.3 m^2` (measured), with
/// `m = a max(|ln(x)|, 1/b)`. Unlike in TOMS 708, which stops at first order, this includes the
/// `a^2` terms of `1 - I_x(a, b) = -(expm1(L) (1 + a S) + a S)`, with `L = ln(x^a / (a B(a, b)))`
/// and `S = sum_{j >= 1} (1 - b)_j x^j / (j! (a + j))`.
///
/// \[1\] See `incbet_lnpow`.
fn incbet_apser(a: f64, b: f64, x: f64) -> f64 {
    let bx = b * x;
    let t1 = x - bx;
    let mut t = t1;
    let c0 = incbet_ln_x_psi(b, x) + EGAMMA;
    let c = c0 + t1;
    let tol = 5.0 * MACHEP * c.abs();
    let mut j = 1.0;
    let mut s = 0.0;
    let mut s2 = t1;
    loop {
        j += 1.0;
        t *= x - bx / j;
        let aj = t / j;
        s += aj;
        s2 += aj / j;
        if aj.abs() <= tol {
            break;
        }
    }
    let d2 = 0.5 * (trigamma(b) - FRAC_PI_SQ_6 + c0 * c0) - s2 + c0 * (t1 + s);
    -a * (c + s) - a * a * d2
}

/// The iteration limit of the continued fractions, which bounds the run time
const INCBET_MAXITER: f64 = 1e6;

/// The iteration limit of the continued fractions at `(a, b, x)`
///
/// Unlike in xsf (scipy/xsf#358), where it is always 300. The continued fractions also stop at
/// NaN, which would otherwise persist until this limit.
fn incbet_maxiter(a: f64, b: f64, x: f64) -> f64 {
    (8.0 * ((a + b).sqrt() + 1.0 / (1.0 - x).sqrt())).clamp(300.0, INCBET_MAXITER)
}

/// `corr(a + b) - corr(a) - corr(b)`, the Stirling correction of `-ln(B(a, b))`, with `corr` the
/// correction to Stirling's formula of `ln(Gamma)` (`lgam_stirling_corr`)
pub(super) fn incbet_corr(a: f64, b: f64) -> f64 {
    lgam_stirling_corr(a + b) - lgam_stirling_corr(a) - lgam_stirling_corr(b)
}

/// `x` and `y = 1 - x` in double-double, with the larger as `1 -` the smaller (see `incbet_pow`)
fn incbet_xy_dd(x: f64, y: f64) -> (Dd, Dd) {
    if x <= y {
        (Dd::new(x), Dd::ONE - x)
    } else {
        (Dd::ONE - y, Dd::new(y))
    }
}

/// `lambda = a y - b x` by a compensated dot product, with `y = 1 - x` exact for the smaller of `x`
/// and `y` (see `incbet_xy_dd`)
fn incbet_lambda(a: f64, b: f64, x: f64, y: f64) -> Dd {
    let (x, y) = incbet_xy_dd(x, y);
    Dd::dot([(Dd::new(a), y), (Dd::new(-b), x)])
}

/// `ln(x^a y^b / B(a, b))` for `a, b >= 13` and `x <= a / (a + b)`, with `y = 1 - x`
///
/// Unlike in xsf (scipy/xsf#358), where `incbet` computes this as
/// `a ln(x) + b ln(y) - lbeta(a, b)`.
///
/// Instead, Stirling's formula is used for the Gamma functions in `B(a, b)`, as in `brcomp` of
/// TOMS 708 \[1\]. With `c = a + b` and `d = c x - a = b - c y`, the large linear parts `d` and
/// `-d` of `a ln(c x / a) = a ln(1 + d / a)` and `b ln(c y / b) = b ln(1 - d / b)` then cancel
/// analytically:
///
/// ```text
/// ln(x^a y^b / B(a, b)) = a log1pmx(d / a) + b log1pmx(-d / b) + ln(a b / (2 pi c)) / 2
///                         + incbet_corr(a, b).
/// ```
///
/// \[1\] A. R. DiDonato and A. H. Morris, "Algorithm 708: Significant digit computation of the
/// incomplete beta function ratios", ACM Trans. Math. Softw. 18(3), 360-373 (1992).
pub(crate) fn incbet_lnpow(a: f64, b: f64, x: f64, y: f64) -> f64 {
    incbet_lnpow_d(a, b, x, x * b - y * a)
}

/// `incbet_lnpow` with precomputed `d = b x - a (1 - x)`.
fn incbet_lnpow_d(a: f64, b: f64, x: f64, d: f64) -> f64 {
    let c = a + b;
    // 1 + d / a = c x / a can be close to 0, so its log is then computed directly
    let t = d / a;
    let phi_a = if t > -0.5 {
        log1pmx(t)
    } else {
        (c * x / a).ln() - t
    };
    a * phi_a + b * log1pmx(-d / b) + 0.5 * (a / c * (b / TAU)).ln() + incbet_corr(a, b)
}

/// `I_x(a, b)` for `a, b > 100` and `|lambda| <= 0.03 min(a, b)`, with `lambda = a (1 - x) - b x`
/// (`basym` of TOMS 708 \[1\])
///
/// This is an expansion in powers of `w0 = 1 / sqrt(min(a, b) (1 + min(a, b) / max(a, b)))`, with
/// leading term `erfc(z0) / 2`, where `z0^2 = -a log1pmx(-lambda / a) - b log1pmx(lambda / b)`.
///
/// \[1\] See `incbet_lnpow`.
fn incbet_basym(a: f64, b: f64, lambda: f64) -> f64 {
    // the maximum (even) number of terms
    const NUM: usize = 20;

    // `x` above the mean, e.g. within a few ulp of it after the swap in `incbet_xy`
    if lambda < 0.0 {
        return 1.0 - incbet_basym(b, a, -lambda);
    }
    let f = -a * log1pmx(-lambda / a) - b * log1pmx(lambda / b);
    // e^-f with the Stirling corrections of 1 / B(a, b)
    let t = (incbet_corr(a, b) - f).exp();
    if t == 0.0 {
        return 0.0;
    }
    let z0 = f.sqrt();
    let z2 = 2.0 * f;
    let (lo, hi) = (a.min(b), a.max(b));
    let h = lo / hi;
    let r0 = 1.0 / (1.0 + h);
    let r1 = (b - a) / hi;
    let w0 = 1.0 / (lo * (1.0 + h)).sqrt();

    let [mut a0, mut b0, mut c, mut d] = [[0.0; NUM + 1]; 4];
    a0[0] = 2.0 / 3.0 * r1;
    c[0] = -0.5 * a0[0];
    d[0] = -c[0];
    // TOMS 708's `j0` and `j1` times its final factor 2 / sqrt(pi)
    let mut j0 = 0.5 * erfcx(z0);
    let mut j1 = 1.0 / SQRT_TAU_DOWN;
    let mut sum = j0 + d[0] * w0 * j1;
    let (mut s, mut hn, mut w, mut znm1, mut zn) = (1.0, 1.0, w0, SQRT_2 * z0, z2);
    // Constant stage numbers let the compiler unroll the short coefficient recurrences.
    macro_rules! stage {
        ($n:expr) => {{
            let n: usize = $n;
            hn *= h * h;
            a0[n - 1] = 2.0 * r0 * (1.0 + h * hn) / (n + 2) as f64;
            s += hn;
            a0[n] = 2.0 * r1 * s / (n + 3) as f64;
            for i in n..=n + 1 {
                let r = -0.5 * (i + 1) as f64;
                b0[0] = r * a0[0];
                for m in 2..=i {
                    let bsum: f64 = (1..m)
                        .map(|j| (j as f64 * r - (m - j) as f64) * a0[j - 1] * b0[m - j - 1])
                        .sum();
                    b0[m - 1] = r * a0[m - 1] + bsum / m as f64;
                }
                c[i - 1] = b0[i - 1] / (i + 1) as f64;
                let dsum: f64 = (1..i).map(|j| d[i - j - 1] * c[j - 1]).sum();
                d[i - 1] = -(dsum + c[i - 1]);
            }
            j0 = znm1 / SQRT_TAU_DOWN + (n - 1) as f64 * j0;
            j1 = zn / SQRT_TAU_DOWN + n as f64 * j1;
            znm1 *= z2;
            zn *= z2;
            w *= w0;
            let t0 = d[n - 1] * w * j0;
            w *= w0;
            let t1 = d[n] * w * j1;
            sum += t0 + t1;
            t0.abs() + t1.abs() <= MACHEP * sum
        }};
    }
    const { assert!(NUM >= 6) };
    if stage!(2) || stage!(4) || stage!(6) {
        return t * sum;
    }
    for n in (8..=NUM).step_by(2) {
        if stage!(n) {
            break;
        }
    }
    t * sum
}

/// `x k1 k2 / (k3 k4)`, a term of the continued fractions
///
/// Unlike in xsf, the ratios are taken first if a product overflows (e.g. `k3 k4 ~ a^2` for
/// `a > 1.3e154`).
fn incbet_term<const CHECK_OVERFLOW: bool>(x: f64, k1: f64, k2: f64, k3: f64, k4: f64) -> f64 {
    let (num, den) = (x * k1 * k2, k3 * k4);
    if !CHECK_OVERFLOW || num.is_finite() && den.is_finite() {
        num / den
    } else {
        x * (k1 / k3) * (k2 / k4)
    }
}

/// Continued fraction expansion #1 for incomplete beta integral
fn incbcf(a: f64, b: f64, x: f64) -> (f64, bool) {
    incbet_cf(a, x, a + b, b - 1.0, 1.0, incbet_maxiter(a, b, x))
}

/// Continued fraction expansion #2 for incomplete beta integral
///
/// `xc = 1 - x` is passed as well, since `x` can be rounded (see `incbet_xy`).
pub(crate) fn incbd(a: f64, b: f64, x: f64, xc: f64) -> (f64, bool) {
    incbet_cf(a, x / xc, b - 1.0, a + b, -1.0, incbet_maxiter(a, b, x))
}

/// Selects the continued fraction loop according to the range of its products.
///
/// Unlike in xsf, which divides the products directly, the loop can recover from overflow.
fn incbet_cf(a: f64, z: f64, k2: f64, k6: f64, step: f64, nmax: f64) -> (f64, bool) {
    /// Starting magnitude for finite three-factor products, with one bit for coefficient growth.
    const LIMIT: f64 = pow2(f64::MAX_EXP / 3 - 1);
    // Skip overflow recovery when the starting magnitudes guarantee finite products.
    if a.abs() < LIMIT && z.abs() < LIMIT && k2.abs() < LIMIT && k6.abs() < LIMIT {
        incbet_cf_loop::<false>(a, z, k2, k6, step, nmax)
    } else {
        incbet_cf_loop::<true>(a, z, k2, k6, step, nmax)
    }
}

/// The continued fraction of `incbcf` and `incbd`, with iteration limit `nmax`, and whether it was
/// cut off there
///
/// Unlike in xsf, `incbcf` and `incbd` share this loop (xsf duplicates it). They only differ in
/// their argument `z`, and in `k2` and `k6`, which are swapped and step by `step` in opposite
/// directions:
///
/// ```text
///           z        k2       k6       step
/// incbcf    x        a + b    b - 1     1
/// incbd     x / xc   b - 1    a + b    -1
/// ```
fn incbet_cf_loop<const CHECK_OVERFLOW: bool>(
    a: f64,
    z: f64,
    mut k2: f64,
    mut k6: f64,
    step: f64,
    nmax: f64,
) -> (f64, bool) {
    let mut xk;
    let mut pk;
    let mut qk;
    let mut t;

    let mut k1 = a;
    let mut k3 = a;
    let mut k4 = a + 1.0;
    let mut k5 = 1.0;
    let mut k7 = a + 1.0;
    let mut k8 = a + 2.0;

    let mut pkm2 = 0.0;
    let mut qkm2 = 1.0;
    let mut pkm1 = 1.0;
    let mut qkm1 = 1.0;
    let mut ans = 1.0;
    let mut r = 1.0;
    let mut n = 0;
    let thresh = 3.0 * MACHEP;
    loop {
        xk = -incbet_term::<CHECK_OVERFLOW>(z, k1, k2, k3, k4);
        pk = pkm1 + pkm2 * xk;
        qk = qkm1 + qkm2 * xk;
        pkm2 = pkm1;
        pkm1 = pk;
        qkm2 = qkm1;
        qkm1 = qk;

        xk = incbet_term::<CHECK_OVERFLOW>(z, k5, k6, k7, k8);
        pk = pkm1 + pkm2 * xk;
        qk = qkm1 + qkm2 * xk;
        pkm2 = pkm1;
        pkm1 = pk;
        qkm2 = qkm1;
        qkm1 = qk;

        if qk != 0.0 {
            r = pk / qk;
        }
        if r != 0.0 {
            t = ((ans - r) / r).abs();
            ans = r;
        } else {
            t = 1.0;
        }
        // also stop at NaN (see `incbet_maxiter`)
        if t < thresh || r.is_nan() {
            break;
        }

        k1 += 1.0;
        k2 += step;
        k3 += 2.0;
        k4 += 2.0;
        k5 += 1.0;
        k6 -= step;
        k7 += 2.0;
        k8 += 2.0;

        if (qk.abs() + pk.abs()) > INCBET_BIG {
            pkm2 *= INCBET_BIGINV;
            pkm1 *= INCBET_BIGINV;
            qkm2 *= INCBET_BIGINV;
            qkm1 *= INCBET_BIGINV;
        }
        if (qk.abs() < INCBET_BIGINV) || (pk.abs() < INCBET_BIGINV) {
            pkm2 *= INCBET_BIG;
            pkm1 *= INCBET_BIG;
            qkm2 *= INCBET_BIG;
            qkm1 *= INCBET_BIG;
        }

        n += 1;
        if f64::from(n) >= nmax {
            return (ans, true);
        }
    }

    (ans, false)
}

/// `I_x(a, b) a B(a, b) / (x^a y^b)` for `x` below the mean, with `y = 1 - x`, by the continued
/// fraction `bfrac` of TOMS 708 \[1\], with iteration limit `nmax`, and whether it was cut off
/// there, or `None` if its recurrences overflow
///
/// Its partial numerators and denominators are positive for `n < b`, so that, unlike those of
/// `incbcf`, its recurrences do not cancel.
///
/// \[1\] See `incbet_lnpow`.
fn incbet_bfrac<const SCALED: bool>(
    a: f64,
    b: f64,
    x: f64,
    y: f64,
    nmax: f64,
) -> Option<(f64, bool)> {
    // with a compensated `lambda`, as it cancels
    let c = 1.0 + incbet_lambda(a, b, x, y).hi;
    let inv_a = 1.0 / a;
    let c0 = b * inv_a;
    let c1 = 1.0 + inv_a;
    // Unlike in xsf, scale the log tail's partial denominators by 1/c and numerators by 1/c^2.
    let (c, scale) = if SCALED { (1.0, c.recip()) } else { (c, 1.0) };
    let (mut an, mut bn, mut anp1, mut bnp1) = (0.0, 1.0, 1.0, c / c1);
    let mut delta = 1.0;
    let (mut p, mut s, mut n) = (1.0, a + 1.0, 0.0);
    loop {
        n += 1.0;
        let t = n * inv_a;
        let w = if SCALED {
            (b - n) * x * scale * n
        } else {
            n * (b - n) * x
        };
        let inv_s = 1.0 / s;
        let e = a * inv_s;
        let alpha = if SCALED {
            p * (p * x + c0 * x) * e * e * (w * scale)
        } else {
            p * (p + c0) * e * e * (w * x)
        };
        let beta = n * scale + w * inv_s + (1.0 + t) / (c1 + t + t) * (c + n * (1.0 + y) * scale);
        p = 1.0 + t;
        s += 2.0;
        (an, anp1) = (anp1, alpha * an + beta * anp1);
        (bn, bnp1) = (bnp1, alpha * bn + beta * bnp1);
        if !(anp1.is_finite() && bnp1.is_finite()) {
            return None;
        }
        // The determinant between consecutive numerator/denominator pairs is
        // multiplied by -alpha at each step.
        delta *= -alpha;
        let converged = delta.abs() <= 3.0 * MACHEP * (anp1 * bn).abs();
        if converged || n >= nmax {
            return Some(((a * scale) * (anp1 / bnp1), !converged));
        }
        // Scaling by an exact power of two keeps all four recurrence values in range.
        if bnp1.abs() > INCBET_BIG {
            an *= INCBET_BIGINV;
            bn *= INCBET_BIGINV;
            anp1 *= INCBET_BIGINV;
            bnp1 *= INCBET_BIGINV;
            delta *= INCBET_BIGINV * INCBET_BIGINV;
        }
    }
}

const INCBET_DEVIANCE_CUTOFF: f64 = 1.0 / 8.0;
const INCBET_DEVIANCE_LAST_TERM: i32 = 8;

/// `a log1pmx(d / a)` for `|d| <= a / 8`, from the series of `atanh`.
/// The omitted terms change the exponent of a representable tail by less than `1e-18`.
fn incbet_deviance(a: f64, d: Dd) -> Dd {
    let r = d / (d + 2.0 * a);
    let r2 = r.hi * r.hi;
    let tail = (2..=INCBET_DEVIANCE_LAST_TERM)
        .rev()
        .fold(0.0, |s, k| r2 * s + 1.0 / f64::from(2 * k + 1));
    let r3 = r * r * r;
    -d * r + r3 * (2.0 * a) / 3.0 + (2.0 * a * r3.hi * r2 * tail)
}

/// Stirling's prefactor times the positive continued fraction of TOMS 708.
#[inline(never)]
fn incbet_deep_tail(a: f64, b: f64, x: f64, y: f64, lambda: Dd) -> Option<f64> {
    const BOUND_ROUNDING_MARGIN: f64 = 8.0 * MACHEP;
    const UNDERFLOW_BOUND: f64 = -2.0 * MINLOG * (1.0 + BOUND_ROUNDING_MARGIN);

    let l2 = lambda.hi * lambda.hi;
    let a_shifted = a - lambda.hi;
    // Keep the legacy prefactor when the deviance has O(eps) absolute rounding error.
    if l2 * (a_shifted + b) <= 2.0 * a_shifted * b {
        return None;
    }
    // The Chernoff bound certifies underflow with a margin for rounding.
    let (a_lower, b_shifted) = (a - (2.0 / 3.0) * lambda.hi, b + (2.0 / 3.0) * lambda.hi);
    if l2 * (a_lower + b_shifted) > UNDERFLOW_BOUND * a_lower * b_shifted {
        return Some(0.0);
    }
    let l = if lambda.hi <= INCBET_DEVIANCE_CUTOFF * a.min(b) {
        incbet_deviance(a, -lambda) + incbet_deviance(b, lambda)
    } else {
        let (x, y) = incbet_xy_dd(x, y);
        let c = Dd::new(a) + b;
        ln_dd(x * c / a) * a + ln_dd(y * c / b) * b
    };
    if !l.hi.is_finite() || l.hi < MINLOG {
        return None;
    }
    let (w, cut_off) = incbet_bfrac::<false>(a, b, x, y, b.floor().min(incbet_maxiter(a, b, x)))?;
    (!cut_off).then(|| {
        let m = (a / (a + b) * (b / TAU)).sqrt() * (w / a);
        mul_exp(m * (l.lo + incbet_corr(a, b)).exp(), l.hi)
    })
}

/// Whether the kernel can use a compensated Stirling prefactor outside the `basym` region.
fn incbet_use_deep_tail(a: f64, b: f64, lambda: impl FnOnce() -> f64) -> bool {
    let lo = a.min(b);
    lo > INCBET_DEEP_TAIL_MIN && a + b < MACHEP.recip() && lambda() > INCBET_BASYM_LAMBDA_MAX * lo
}

/// Incomplete beta integral
///
/// Returns incomplete beta integral of the arguments, evaluated
/// from zero to x.  The function is defined as
///
/// ```text
///                  x
///     -            -
///    | (a+b)      | |  a-1     b-1
///  -----------    |   t   (1-t)   dt.
///   -     -     | |
///  | (a) | (b)   -
///                 0
/// ```
///
/// The domain of definition is 0 <= x <= 1.  In this
/// implementation a and b are restricted to positive values.
/// The integral from x to 1 may be obtained by the symmetry
/// relation
///
/// ```text
///    1 - incbet( a, b, x )  =  incbet( b, a, 1-x ).
/// ```
///
/// The integral is evaluated by a continued fraction expansion
/// or, when b*x is small, by a power series.
///
/// ACCURACY:
///
/// Tested at uniformly distributed random points (a,b,x) with a and b
/// in "domain" and x between 0 and 1.
///
/// ```text
///                                        Relative error
/// arithmetic   domain     # trials      peak         rms
///    IEEE      0,5         10000       3.6e-15     4.9e-16
///    IEEE      0,85       250000       1.5e-13     1.7e-14
///    IEEE      0,1000        400       2.1e-13     3.8e-14
///    IEEE      0,10000       400       1.9e-13     3.8e-14
///    IEEE      0,100000      400       5.5e-13     7.9e-14
/// ```
///
/// Outputs smaller than the IEEE gradual underflow threshold
/// were excluded from these statistics.
///
/// ERROR MESSAGES:
///
/// ```text
///   message         condition      value returned
/// incbet domain      x<0, x>1          NaN
/// incbet underflow                     0.0
/// ```
pub(super) fn incbet(aa: f64, bb: f64, xx: f64) -> f64 {
    incbet_xy(aa, bb, xx, 1.0 - xx, None)
}

/// `incbet(aa, bb, xx)`, given `yy = 1 - xx`, and `lambda = aa yy - bb xx` if it is known more
/// accurately than from `xx` and `yy` (as in `fdtr`)
///
/// Unlike in xsf (scipy/xsf#358), `yy` is passed, which is exact also if `xx` is rounded (e.g. in
/// `fdtr`).
pub(super) fn incbet_xy(aa: f64, bb: f64, xx: f64, yy: f64, lambda: Option<f64>) -> f64 {
    incbet_xy_with_norm(aa, bb, xx, yy, lambda, &mut IncbetNorm::default())
}

/// Incomplete beta integral with reusable normalization for the same shapes.
///
/// Unlike in xsf, `beta` and `lbeta` are reused across calls.
pub(super) fn incbet_xy_with_norm(
    aa: f64,
    bb: f64,
    xx: f64,
    yy: f64,
    lambda: Option<f64>,
    norm: &mut IncbetNorm,
) -> f64 {
    let (t, flag) = incbet_tail::<false>(aa, bb, xx, yy, lambda, norm);
    // Unlike in xsf, `1 - t` is not clamped to `1 - MACHEP` if `t <= MACHEP`, so that `incbi` can
    // tell `x` far past the root of `I_x(a, b) = 1 - MACHEP` from the root.
    if flag { 1.0 - t } else { t }
}

/// The incomplete beta integral before the final complement in `incbet_xy`.
fn incbet_tail<const LOG: bool>(
    aa: f64,
    bb: f64,
    xx: f64,
    yy: f64,
    lambda: Option<f64>,
    norm: &mut IncbetNorm,
) -> (f64, bool) {
    let mut flag = false;

    if aa <= 0.0 || bb <= 0.0 {
        // domerr
        return (f64::NAN, false);
    }

    if (xx <= 0.0) || (yy <= 0.0) {
        if xx == 0.0 {
            return (0.0, false);
        }
        if yy == 0.0 {
            return (1.0, false);
        }
        // domerr
        return (f64::NAN, false);
    }

    let t = 'done: {
        // Unlike in xsf, `I_x(a, b)` is `b / (a + b)` for tiny `a` and `b` (see `INCBET_TINY`)
        if aa.max(bb) < INCBET_TINY {
            break 'done bb / (aa + bb);
        }
        if (bb * xx) <= 1.0 && xx <= 0.95 {
            break 'done incbet_pseries(aa, bb, xx, yy, norm);
        }
        // Unlike in xsf, `I_x(a, b) = O(b)` is `incbet_apser(b, a, 1 - x)` for tiny `b`, i.e.
        // `b <= eps min(1, a)` as in TOMS 708. Being off by a relative ~`1.3 m^2`, with
        // `m = b max(|ln(1 - x)|, 1/a)`, it is also used up to `INCBET_APSER_MAX` where the
        // continued fractions would be cut off at `INCBET_MAXITER`, and are worse.
        if aa * yy <= 1.0
            && (bb <= MACHEP * aa.min(1.0)
                || bb * yy.ln().abs().max(1.0 / aa) <= INCBET_APSER_MAX
                    && incbet_maxiter(aa, bb, xx) >= INCBET_MAXITER)
        {
            break 'done incbet_apser(bb, aa, yy);
        }

        /* Reverse a and b if x is greater than the mean. */
        // Unlike in xsf (scipy/xsf#358), `yy` is also compared with its mean, as `xx` or the mean
        // can be rounded to 1.
        let past_mean = xx > (aa / (aa + bb)) || yy < bb / (aa + bb);
        // Unlike in xsf (scipy/xsf#358), they are also reversed if the power series of the
        // complement applies and its absolute error of ~(1 - ln(b)) eps, relative to its result of
        // at least ~b/5 (both measured), is below the ~0.1 eps / y of the continued fractions, or
        // for `incbet_pseries_compl`.
        flag = past_mean
            || aa * yy <= 1.0 && 50.0 * (1.0 - bb.ln()) * yy < bb
            || bb <= INCBET_PSERIES_COMPL_MAX && aa * yy <= INCBET_PSERIES_COMPL_AY_MAX;
        let (a, b, xc, x) = if flag {
            (bb, aa, xx, yy)
        } else {
            (aa, bb, yy, xx)
        };

        if flag && (b * x) <= 1.0 && x <= 0.95 {
            /// At this `b * x` or above, `frexp((a + b) * x)` has exponent at least `-1`.
            const BX_TAIL_LIMIT: f64 = pow2(-2);
            /// Base-2 exponent of half the spacing below 1.
            #[expect(
                clippy::cast_possible_wrap,
                reason = "the binary64 mantissa width fits i32"
            )]
            const HALF_GAP_BELOW_ONE_EXP: i32 = -(f64::MANTISSA_DIGITS as i32 + 1);

            // Unlike in xsf, the small `1 - I_x(a, b)` is computed directly for small `a`
            if a <= INCBET_PSERIES_COMPL_MAX {
                return (incbet_pseries_compl(a, b, x), false);
            }
            // Unlike in xsf, round to 1 when the tail is below half the spacing below 1.
            if b * x < BX_TAIL_LIMIT && incbet_pseries_tail_below(a, b, x, HALF_GAP_BELOW_ONE_EXP) {
                return (1.0, false);
            }
            break 'done incbet_pseries(a, b, x, xc, norm);
        }

        // Unlike in xsf (scipy/xsf#358), `incbet_basym` is used near the mean (as in TOMS 708),
        // where it is generally more accurate than the continued fractions.
        // Unlike in xsf, `lambda` is a compensated dot product (see `incbet_lambda`), as it cancels
        if a.min(b) > 100.0 {
            let l = lambda
                .map_or_else(|| incbet_lambda(a, b, x, xc), |l| Dd::new(if flag { -l } else { l }));
            if l.hi <= INCBET_BASYM_LAMBDA_MAX * a.min(b) {
                // Unlike in xsf, keep the smaller tail for the logarithm.
                if LOG && l.hi < 0.0 {
                    return (incbet_basym(b, a, -l.hi), !flag);
                }
                break 'done incbet_basym(a, b, l.hi);
            }
            // Unlike in xsf, use a compensated Stirling prefactor when B(a, b) must be subnormal.
            if !flag && lambda.is_none() && incbet_use_deep_tail(a, b, || l.hi) {
                if let Some(p) = incbet_deep_tail(a, b, x, xc, l) {
                    break 'done p;
                }
            }
        }

        let (w, cut_off) = incbet_cf_factor(a, b, x, xc);
        // Unlike in xsf, the small `I_x(a, b) = 1 - I_(1-x)(b, a)` is `incbet_pseries_compl` if the
        // continued fractions were cut off at `INCBET_MAXITER` (below it, they are still close)
        if cut_off
            && aa * yy <= 1.0
            && yy <= 0.95
            && bb <= INCBET_PSERIES_COMPL_MAX
            && incbet_maxiter(a, b, x) >= INCBET_MAXITER
        {
            return (incbet_pseries_compl(bb, aa, yy), false);
        }

        /* Multiply w by the factor
         * a      b   _             _     _
         * x  (1-x)   | (a+b) / ( a | (a) | (b) ) .   */

        let mut y = a * incbet_ln(x, xc);
        let mut t = b * incbet_ln(xc, x);
        // Unlike in xsf, also for `a + b >= MAXGAM` where `B(a, b)` and `x^a (1-x)^b / a` are normal,
        // as the logarithms below lose `|ln(I_x(a, b))| eps`
        let bt = if y + t - a.ln() > -MAXLOG {
            *norm.beta.get_or_insert_with(|| beta(a, b))
        } else {
            0.0
        };
        if bt >= f64::MIN_POSITIVE {
            t = incbet_pow(xc, x, b);
            t *= incbet_pow(x, xc, a);
            if let Some(p) = incbet_subnormal_div_a_beta(a, b, || t * w) {
                break 'done p;
            }
            t /= a;
            t *= w;
            t *= 1.0 / bt;
            break 'done t;
        }
        y = incbet_cf_log(a, b, x, xc, y, t, norm) + (w / a).ln();
        if y < MINLOG { 0.0 } else { y.exp() }
    };

    (t, flag)
}

/// Unlike in xsf, return the continued fraction's log prefactor separately.
#[inline]
fn incbet_cf_log(
    a: f64,
    b: f64,
    x: f64,
    xc: f64,
    mut y: f64,
    t: f64,
    norm: &mut IncbetNorm,
) -> f64 {
    if a.min(b) >= LGAM_STIRLING_MIN {
        y = incbet_lnpow(a, b, x, xc);
    } else if x < xc {
        // Unlike in xsf (scipy/xsf#358), the log of the larger (possibly rounded) of `x` and
        // `xc` is `ln_1p` of minus the smaller one.
        y += b * (-x).ln_1p() - *norm.lbeta.get_or_insert_with(|| lbeta(a, b));
        if let Some(p) = incbet_ln_pow_asymp(a, b, x, y) {
            y = p + b * (-x).ln_1p();
        }
    } else {
        y = a * (-xc).ln_1p() + t - *norm.lbeta.get_or_insert_with(|| lbeta(a, b));
        if let Some(p) = incbet_ln_pow_asymp(b, a, xc, y) {
            y = p + a * (-xc).ln_1p();
        }
    }
    y
}

/// `I_x(a, b) a B(a, b) / (x^a y^b)`, i.e. `2F1(a + b, 1; a + 1; x)` (DLMF 8.17.8), with
/// `y = 1 - x`, by the continued fractions of `incbet_xy`, for `x` below the mean `a / (a + b)`,
/// and whether they were cut off
pub(crate) fn incbet_cf_factor(a: f64, b: f64, x: f64, y: f64) -> (f64, bool) {
    /* Choose expansion for better convergence. */
    // Unlike in xsf (scipy/xsf#358), `incbd` is also used if `x` is close to 1, where `incbcf`
    // amplifies the rounding error of `x` by ~`a / |a y - b|`.
    if x * (a + b - 2.0) - (a - 1.0) < 0.0 && x <= 0.95 {
        // Unlike in xsf, use bfrac near the mean for moderate shapes to avoid cancellation.
        // Above half the mean, the power prefactor stays normal when a + b < MAXGAM.
        if a.min(b) > 1.0 && a + b < MAXGAM && x * (a + b) >= 0.5 * a {
            if let Some(w) = incbet_bfrac::<false>(a, b, x, y, incbet_maxiter(a, b, x)) {
                return w;
            }
        }
        incbcf(a, b, x)
    } else {
        let (w, cut_off) = incbd(a, b, x, y);
        (w / y, cut_off)
    }
}

/// Regularized incomplete Beta function $\I_x(a,b)$
///
/// Computes the regularized incomplete Beta function, defined as [^DLMF]:
///
/// $$
/// \I_x(a,b)
/// = {\Gamma(a+b) \over \Gamma(a)\Gamma(b)} \int_0^x t^{a-1} (1-t)^{b-1} \dd t
/// = {\B_x(a,b) \over \B(a,b)} ,
/// $$
///
/// for $0 \le x \le 1$, with $\B$ the Beta function, and $\B_x$ the (non-regularized)
/// incomplete Beta function.
///
/// # Notes
/// This can be less accurate than [`scipy.special.betainc`][scipy], especially for small `x`.
///
/// # See also
/// - [`betaincinv`](crate::betaincinv): Inverse of the regularized incomplete Beta function
/// - [`betaincc`]: Complement of the regularized incomplete Beta function
/// - [`beta`](crate::beta): Beta function $\B(a, b)$
/// - [`gamma`](crate::gamma): Gamma function $\Gamma(x)$
/// - [`scipy.special.betainc`][scipy]: Corresponding function in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.betainc.html
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17>.
#[doc(
    alias = "inc_beta",
    alias = "beta_inc",
    alias = "ibeta",
    alias = "incbet"
)]
#[must_use]
pub fn betainc(a: f64, b: f64, x: f64) -> f64 {
    // Cephes `incbet` (SciPy wraps Boost `ibeta`)
    betainc_xy(a, b, x, 1.0 - x)
}

/// `betainc(a, b, x)`, given `y = 1 - x`, which is exact also if `x` is rounded
pub(crate) fn betainc_xy(a: f64, b: f64, x: f64, y: f64) -> f64 {
    betainc_xy_lambda(a, b, x, y, None)
}

/// `betainc_xy(a, b, x, y)`, given `lambda = a y - b x` if known (see `incbet_xy`)
pub(crate) fn betainc_xy_lambda(a: f64, b: f64, x: f64, y: f64, lambda: Option<f64>) -> f64 {
    if (a < 0.0 || b < 0.0 || !(0.0..=1.0).contains(&x))
        || (a.is_nan() || b.is_nan())
        || (a == 0.0 && b == 0.0)
        || (a.is_infinite() && b.is_infinite())
    {
        f64::NAN
    } else if a == 0.0 || b.is_infinite() {
        if x > 0.0 { 1.0 } else { 0.0 }
    } else if a.is_infinite() || b == 0.0 {
        if y > 0.0 { 0.0 } else { 1.0 }
    } else {
        incbet_xy(a, b, x, y, lambda)
    }
}

/// Complement of the regularized incomplete Beta function, $1 - \I_x(a,b)$
///
/// Computes [^DLMF]:
///
/// $$
/// 1 - \I_x(a,b)
/// = \I_{1-x}(b,a)
/// = {\Gamma(a+b) \over \Gamma(a)\Gamma(b)} \int_x^1 t^{a-1} (1-t)^{b-1} \dd t ,
/// $$
///
/// for $0 \le x \le 1$, with $\I_x(a,b)$ the regularized incomplete Beta function.
///
/// This function is the survival function of the Beta distribution.
///
/// # See also
/// - [`betainc`]: Regularized incomplete Beta function $\I_x(a,b)$
/// - [`betainccinv`](crate::betainccinv): Inverse of the complement of the regularized incomplete
///   Beta function
/// - [`beta`](crate::beta): Beta function $\B(a, b)$
/// - [`scipy.special.betaincc`][scipy]: Corresponding function in SciPy
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.betaincc.html
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E4>.
#[doc(alias = "ibetac")]
#[must_use]
pub fn betaincc(a: f64, b: f64, x: f64) -> f64 {
    // `betainc_xy` checks `1 - x`, which rounds to 1 for tiny negative `x`
    if x < 0.0 {
        f64::NAN
    } else {
        // Cephes `incbet` for `I_{1-x}(b, a)`, given both `x` and `1 - x` (SciPy wraps Boost
        // `ibetac`)
        betainc_xy(b, a, 1.0 - x, x)
    }
}

/// `log_betainc(a, b, x)` with both `x` and `y = 1 - x`.
fn log_betainc_xy(a: f64, b: f64, x: f64, y: f64) -> f64 {
    if !(a > 0.0 && b > 0.0 && a.is_finite() && b.is_finite() && x > 0.0 && y > 0.0) {
        return betainc_xy(a, b, x, y).ln();
    }
    if (a + b).is_infinite() {
        let d = 0.5 * incbet_lambda(a, b, x, y).hi;
        // At this scale any nonzero dyadic deviation puts the smaller tail below range.
        return if d > 0.0 {
            2.0 * incbet_lnpow_d(0.5 * a, 0.5 * b, x, -d)
        } else if d < 0.0 {
            -0.0
        } else {
            -LN_2
        };
    }

    let (t, flag) = incbet_tail::<true>(a, b, x, y, None, &mut IncbetNorm::default());
    // Reuse a normal complement unless the swapped call can use the compensated prefactor.
    if flag
        && (f64::MIN_POSITIVE..0.5).contains(&t)
        && !incbet_use_deep_tail(b, a, || incbet_lambda(b, a, y, x).hi)
    {
        return (-t).ln_1p();
    }
    let p = if flag { 1.0 - t } else { t };
    if p > 0.5 {
        let (q, swapped) = incbet_tail::<true>(b, a, y, x, None);
        let q = if swapped { 1.0 - q } else { q };
        (-q).ln_1p()
    } else if p < f64::MIN_POSITIVE {
        incbet_log_tail(a, b, x, y)
    } else {
        p.ln()
    }
}

/// Reuse the kernel's factors for a probability below the normal range.
fn incbet_log_tail(a: f64, b: f64, x: f64, y: f64) -> f64 {
    if b * x <= 1.0 && x <= 0.95 {
        let u = a * incbet_ln(x, y);
        let s = incbet_pseries_sum(a, b, x);
        if a.min(b) < f64::MIN_POSITIVE {
            return u + (a * s).ln_1p() + (b.ln() - (a + b).ln());
        }
        let lp = incbet_pseries_log(a, b, x, u, s + a.recip(), &mut IncbetNorm::default());
        if lp <= 0.0 && u.is_finite() {
            return lp;
        }
    }
    // Below this shape the quadratic term in apser is negligible.
    let scale = f64::MIN_POSITIVE.sqrt();
    if b <= scale && a * y <= 1.0 {
        return b.ln() + (incbet_apser(scale, a, y) / scale).ln();
    }
    let l = (a.min(b) >= LGAM_STIRLING_MIN).then(|| incbet_lambda(a, b, x, y).hi);
    let lp = if let Some(l) = l {
        incbet_lnpow_d(a, b, x, -l)
    } else {
        incbet_cf_log(
            a,
            b,
            x,
            y,
            a * incbet_ln(x, y),
            b * incbet_ln(y, x),
            &mut IncbetNorm::default(),
        )
    };
    // Below the mean, the CF factor is at most a + 1 for b >= 1.
    if lp < -MAXLOG / MACHEP {
        return lp;
    }
    // The positive fraction avoids cancellation near the mean.
    let w = l
        .filter(|&l| l <= INCBET_BASYM_LAMBDA_MAX * a.min(b))
        .and_then(|_| incbet_bfrac::<true>(a, b, x, y, b.floor().min(incbet_maxiter(a, b, x))))
        .filter(|&(_, cut_off)| !cut_off)
        .map_or_else(|| incbet_cf_factor(a, b, x, y).0, |(w, _)| w);
    lp + (w / a).ln()
}

/// Natural logarithm of the regularized incomplete Beta function, $\ln \I_x(a,b)$
///
/// Computes $\ln(\B_x(a,b) / \B(a,b))$ for $a,b > 0$ and $0 \le x \le 1$ [^DLMF].
/// The result is $-\infty$ at $x = 0$ and zero at $x = 1$.
///
/// # Notes
/// Retains finite logarithms when $\I_x(a,b)$ underflows, and small logarithms when it rounds to 1.
/// For invalid inputs and for zero or infinite shape parameters, follows [`betainc`] by taking
/// the logarithm of its result.
///
/// # See also
/// - [`betainc`]: Regularized incomplete Beta function
/// - [`log_betaincc`]: Natural logarithm of its complement
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E2>.
#[must_use]
pub fn log_betainc(a: f64, b: f64, x: f64) -> f64 {
    log_betainc_xy(a, b, x, 1.0 - x)
}

/// Natural logarithm of the complement of the regularized incomplete Beta function,
/// $\ln(1 - \I_x(a,b))$
///
/// Computes $\ln \I_{1-x}(b,a)$ for $a,b > 0$ and $0 \le x \le 1$ [^DLMF].
/// The result is zero at $x = 0$ and $-\infty$ at $x = 1$.
///
/// # Notes
/// Retains finite logarithms when $1 - \I_x(a,b)$ underflows, and small logarithms when it
/// rounds to 1. For invalid inputs and for zero or infinite shape parameters, follows
/// [`betaincc`] by taking the logarithm of its result.
///
/// # See also
/// - [`betaincc`]: Complement of the regularized incomplete Beta function
/// - [`log_betainc`]: Natural logarithm of the regularized incomplete Beta function
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E4>.
#[must_use]
pub fn log_betaincc(a: f64, b: f64, x: f64) -> f64 {
    if x < 0.0 {
        f64::NAN
    } else {
        log_betainc_xy(b, a, 1.0 - x, x)
    }
}
