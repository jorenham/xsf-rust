//! Translated into pure Rust from `xsf/cpu/par_cyl.h` (scipy/xsf@67fce76).
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.
//!
//! `pow(2.0, y)` is written as `y.exp2()`, which is what LLVM optimizes it to anyway.
//!
//! Unlike in xsf (scipy/xsf#382), `pbdv` and `pbvv` return NaN for `|v| >= LARGE_V` where they
//! would recur over their work buffer of `|v|` values (in xsf e.g. 4 GiB and 20 s for
//! `pbvv(2.7e8, 0.0)`), and the `double` -> `int` conversions saturate. Like in xsf, they also
//! return NaN if the allocation of their work buffer fails.

use core::array;
use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, LN_2, LN_10, PI, SQRT_2, TAU};
use core::ops::{Add, Mul, Sub};

use num_complex::Complex64;
use num_traits::ToPrimitive;

use crate::consts::{DENORM_MIN, EPSILON_SQ, SQRT_EPSILON, SQRT_FRAC_2_PI, SQRT_PI, SQRT_TAU};
use crate::ext::{exp_rounded, ln_dd};
use crate::utils::{integer_distance, mul_exp, neg_one_pow, pow2};
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::consts::MAXLOG;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, dd, two_sum};
use crate::xsf::cephes::polevl::polevl;
use crate::xsf::cephes::{lgam, lgam_stirling_corr, mul_exp_sq, zeta_dd};
use crate::xsf::log::clog1p;
use crate::xsf::loggamma::STIRLING_COEFFS;
use crate::xsf::phase;
use crate::xsf::specfun::{cgama, cpbdn, gamma2, gamma2_memo};
use crate::xsf::tools::INT_OVERFLOW;
use crate::{airy, airy_scaled, cospi, log1pmx, rgamma, sinpi};

fn dvsa(x: f64, va: f64) -> f64 {
    // ===================================================
    // Purpose: Compute parabolic cylinder function Dv(x)
    //          for small argument
    // Input:   x  --- Argument
    //          va --- Order
    // Output:  PD --- Dv(x)
    // Routine called: GAMMA2 for computing Г(x)
    // ===================================================

    let eps = 1.0e-15;
    let sq2 = SQRT_2;

    let mut pd;
    let ep = (-0.25 * x * x).exp();
    let va0 = 0.5 * (1.0 - va);
    if va == 0.0 {
        pd = ep;
    } else if x == 0.0 {
        if (va0 <= 0.0) && (va0 == f64::from(va0 as i32)) {
            pd = 0.0;
        } else {
            let ga0 = gamma2(va0);
            pd = SQRT_PI / ((-0.5 * va).exp2() * ga0);
        }
    } else {
        let g1 = gamma2(-va);
        let a0 = (-0.5 * va - 1.0).exp2() * ep / g1;
        let vt = -0.5 * va;
        let mut gamma = series_gamma(va);
        let g0 = gamma(0, vt);
        pd = g0;
        let mut r = 1.0;
        for m in 1..=250 {
            let vm = 0.5 * (f64::from(m) - va);
            let gm = gamma(m as usize, vm);
            r = -r * sq2 * x / f64::from(m);
            let r1 = gm * r;
            pd += r1;
            if r1.abs() < pd.abs() * eps {
                break;
            }
        }
        pd *= a0;
    }
    pd
}

fn dvla(x: f64, va: f64) -> f64 {
    // ====================================================
    // Purpose: Compute parabolic cylinder functions Dv(x)
    //          for large argument
    // Input:   x  --- Argument
    //          va --- Order
    // Output:  PD --- Dv(x)
    // Routines called:
    //       (1) VVLA for computing Vv(x) for large |x|
    //       (2) GAMMA2 for computing Г(x)
    // ====================================================

    let ep = (-0.25 * x * x).exp();
    let a0 = x.abs().powf(va) * ep;
    let mut pd = dvla_series(x, va) * a0;
    if x < 0.0 {
        let x1 = -x;
        let vl = vvla(x1, va);
        let gl = gamma2(-va);
        pd = PI * vl / gl + (PI * va).cos() * pd;
    }
    pd
}

const DVLA_TERMS: i32 = 16;

// Unlike in xsf, sum up to epsilon instead of 1e-12.
fn dvla_series(x: f64, va: f64) -> f64 {
    let mut r = 1.0;
    let mut pd = 1.0;
    for k in 1..=DVLA_TERMS {
        let kf = f64::from(k);
        r = -0.5 * r * (2.0 * kf - va - 1.0) * (2.0 * kf - va - 2.0) / (kf * x * x);
        pd += r;
        if (r / pd).abs() < f64::EPSILON {
            break;
        }
    }
    pd
}

fn vvla(x: f64, va: f64) -> f64 {
    vvla_qe(x, va, (0.25 * x * x).exp())
}

/// `vvla` with `qe = e^(x^2 / 4)` given, e.g. 1 to apply it separately (if `x > 0`)
fn vvla_qe(x: f64, va: f64, qe: f64) -> f64 {
    // ===================================================
    // Purpose: Compute parabolic cylinder function Vv(x)
    //          for large argument
    // Input:   x  --- Argument
    //          va --- Order
    // Output:  PV --- Vv(x)
    // Routines called:
    //       (1) DVLA for computing Dv(x) for large |x|
    //       (2) GAMMA2 for computing Г(x)
    // ===================================================

    // Unlike in xsf, sum up to epsilon instead of 1e-12, with at most the VVLA_X^2 / 2 terms that
    // decrease at any x beyond VVLA_X, instead of 18.
    let eps = f64::EPSILON;

    let a0 = x.abs().powf(-va - 1.0) * SQRT_FRAC_2_PI * qe;
    let mut r = 1.0;
    let mut pv = 1.0;
    for k in 1..=36 {
        let kf = f64::from(k);
        r = 0.5 * r * (2.0 * kf + va - 1.0) * (2.0 * kf + va) / (kf * x * x);
        pv += r;
        if (r / pv).abs() < eps {
            break;
        }
    }
    pv *= a0;
    if x < 0.0 {
        let x1 = -x;
        let pdl = dvla(x1, va);
        // Unlike in xsf, sin(π v)^2 Γ(-v) / π = -sin(π v) / Γ(v + 1), which is finite (DLMF 5.5.3).
        pv = -sinpi(va) * rgamma(va + 1.0) * pdl - cospi(va) * pv;
    }
    pv
}

/// `sqrt(2 ln(1 / eps))`, beyond which the smallest term `~ e^(-x^2 / 2)` of `vvla` is below `eps`
const VVLA_X: f64 = 8.49;

/// The term limit of the small-argument series for V, excluding the constant term.
const VVSA_TERMS: usize = 250;

/// `|v|` from which `pbvv` uses only its uniform expansions (for `|v| < INT_OVERFLOW`)
const UNIFORM_V: f64 = 20.0;

/// For `v >= 0`, the lower cutoff of the small-order recurrence in `pbdv`.
const D_X_SMALL: f64 = 4.5;
/// The argument from which `dvla` is accurate
const D_X_LARGE: f64 = 12.0;
const D_X_MIN: f64 = 53.0;
const D_X_MAX: f64 = 60.0;
// One quarter of the Gaussian exponent coefficient in exp(-x^2 / 4).
const PB_GAUSSIAN_SCALE: f64 = 1.0 / 16.0;

/// `Gamma(z)` for term `m` of the small-argument series of order `va`, with `z = (m - va) / 2`.
/// Pass increasing `m` in order to reuse the previous term of the same parity.
fn series_gamma(va: f64) -> impl FnMut(usize, f64) -> f64 {
    // Unlike in xsf, reuse the gamma2 series for each parity of m.
    let mut memo = [(f64::NAN, 0.0); 2];
    // Unlike in xsf, Γ(z) = (z - 1) Γ(z - 1) in double-double for z > 1, starting from
    // the (possibly virtual) term with z in (0, 1] up to the rounding of z, away from the poles.
    let mut prev = [(f64::NAN, Dd::ZERO); 2];
    move |m, z| {
        let (i, m) = (m % 2, m as f64);
        let g = if z > 1.0 {
            let (mut k, mut g) = prev[i];
            if k.is_nan() {
                k = m - 2.0 * (z - 1.0).ceil();
                g = Dd::new(gamma2_memo(0.5 * (k - va), &mut memo[i]));
            }
            while k < m {
                let (hi, lo) = two_sum(k, -va);
                g = g * dd(hi, lo).mul_pwr2(0.5);
                k += 2.0;
            }
            g
        } else {
            Dd::new(gamma2_memo(z, &mut memo[i]))
        };
        prev[i] = (m, g);
        g.hi
    }
}

/// The small-argument series for V.
fn vvsa(x: f64, va: f64) -> f64 {
    vvsa_with_gamma(x, va, series_gamma(va))
}

/// `vvsa` with `gamma(m, z)` for `gamma2(z)` in the terms `m = 1, 2, ...` of the series for nonzero
/// `x`, after the constant term.
fn vvsa_with_gamma(x: f64, va: f64, mut gamma: impl FnMut(usize, f64) -> f64) -> f64 {
    // ===================================================
    // Purpose: Compute parabolic cylinder function Vv(x)
    //          for small argument
    // Input:   x  --- Argument
    //          va --- Order
    // Output:  PV --- Vv(x)
    // Routine called : GAMMA2 for computing Г(x)
    // ===================================================

    let eps = 1.0e-15;
    let ep = (-0.25 * x * x).exp();
    let va0 = 1.0 + 0.5 * va;

    let mut pv;
    if x == 0.0 {
        if ((va0 <= 0.0) && (va0 == f64::from(va0 as i32))) || va == 0.0 {
            pv = 0.0;
        } else {
            let vb0 = -0.5 * va;
            let sv0 = (va0 * PI).sin();
            let ga0 = gamma2(va0);
            pv = vb0.exp2() * sv0 / ga0;
        }
    } else {
        let sq2 = SQRT_2;
        let a0 = (-0.5 * va).exp2() * ep / TAU;
        // Unlike in xsf, compute the weights 1 -+ cos(π v) without cancellation, as Γ(-v / 2) or
        // Γ((1 - v) / 2) is large where they are small.
        let gw = [2.0 * sinpi(0.5 * va).powi(2), 2.0 * cospi(0.5 * va).powi(2)];
        // Unlike in xsf, 2 sin(π v / 2)^2 Γ(-v / 2) = -2π sin(π v / 2) / Γ(v / 2 + 1), which is also
        // finite where Γ(-v / 2) overflows (DLMF 5.5.3).
        pv = -TAU * sinpi(0.5 * va) * rgamma(va0);
        let mut r = 1.0;

        for m in 1..=VVSA_TERMS {
            let vm = 0.5 * (m as f64 - va);
            let gm = gamma(m, vm);
            r = r * sq2 * x / m as f64;
            let r1 = gw[m % 2] * r * gm;
            pv += r1;
            // Unlike in xsf (scipy/xsf#374), the convergence test ignores the weight `gw`.
            if (r * gm / pv).abs() < eps {
                break;
            }
        }
        pv *= a0;
    }
    pv
}

/// Whether `pbvv_impl` uses its backward series branch, for the positive shifted order
/// `v = w + 1`.
#[inline]
fn pbvv_impl_uses_series(x: f64, v: f64) -> bool {
    (0.0..=7.5).contains(&x) || (x.abs() <= 10.0 && v <= 0.5 * x * x)
}

/// Heuristic for losing over nine bits in `pbvv_impl` for `0 <= v < UNIFORM_V` and `|x| <= 10`.
///
/// For `vvsa(x, v + 1)`, Stirling's formula at the saddle point estimates the largest Kummer series
/// term (DLMF 12.4.1-12.4.2). Its log excess over `e^(z / 2)` peaks at `a ln 3` for `z = 4 a / 3`,
/// with `a = (v + 1) / 2` and `z = x^2 / 2`.
fn pbvv_impl_loses_accuracy(v: f64, x: f64) -> bool {
    const LN_3: f64 = 1.098_612_288_668_109_8;
    // 2^9 times machine epsilon is about 1e-13, above the typical error of either fallback.
    const LOG_LIMIT: f64 = 9.0 * LN_2;
    let z = 0.5 * x * x;
    if x < 0.0 && !pbvv_impl_uses_series(x, v + 1.0) {
        // Forward recurrence can amplify seed errors by the ratio of the growing and decaying
        // exponentials at low orders, exp(z / 2) / exp(-z / 2) = exp(z).
        return z > LOG_LIMIT;
    }
    let a = 0.5 * (v + 1.0);
    a * LN_3 > LOG_LIMIT && z < 4.0 * a && {
        let k = 0.5 * ((z * z + 4.0 * a * z).sqrt() - z);
        a * (a / (a - k)).ln() + k - 0.5 * z > LOG_LIMIT
    }
}

/// `pbdv` with `dv` and `dp` as `buf[..num]` and `buf[num..]`, like the C++ `malloc` block
fn pbdv_impl(x: f64, mut v: f64, buf: &mut [f64], num: usize) -> (f64, f64) {
    // ====================================================
    // Purpose: Compute parabolic cylinder functions Dv(x)
    //          and their derivatives
    // Input:   x --- Argument of Dv(x)
    //          v --- Order of Dv(x)
    // Output:  DV(na) --- Dn+v0(x)
    //          DP(na) --- Dn+v0'(x)
    //          ( na = |n|, v0 = v-n, |v0| < 1,
    //            n = 0,±1,±2,… )
    //          PDF --- Dv(x)
    //          PDD --- Dv'(x)
    // Routines called:
    //       (1) DVSA for computing Dv(x) for small |x|
    //       (2) DVLA for computing Dv(x) for large |x|
    // ====================================================

    let dv = |k: i32| k as usize;
    let dp = |k: i32| num + k as usize;

    let mut pdf;
    let mut pd0 = 0.0;
    let mut pd1 = 0.0;

    let xa = x.abs();
    v += if v < 0.0 { -1.0 } else { 1.0 };
    let nv = v as i32;
    let v0 = v - f64::from(nv);
    let na = nv.abs();
    let ep = (-0.25 * x * x).exp();
    let mut ja = 0;
    if na >= 1 {
        ja = 1;
    }
    if v >= 0.0 {
        if v0 == 0.0 {
            pd0 = ep;
            pd1 = x * ep;
        } else if x > D_X_SMALL && x < D_X_LARGE {
            // Unlike in xsf, avoid `dvsa` and `dvla` here, as in `pbdv`.
            let (d, dp) = pbdv(v0, x);
            (pd0, pd1) = (d, 0.5 * x * d - dp);
        } else {
            for l in 0..=ja {
                let v1 = v0 + f64::from(l);
                if xa <= 5.8 {
                    pd1 = dvsa(x, v1);
                } else {
                    pd1 = dvla(x, v1);
                }
                if l == 0 {
                    pd0 = pd1;
                }
            }
        }
        buf[dv(0)] = pd0;
        buf[dv(1)] = pd1;
        for k in 2..=na {
            pdf = x * pd1 - (f64::from(k) + v0 - 1.0) * pd0;
            buf[dv(k)] = pdf;
            pd0 = pd1;
            pd1 = pdf;
        }
    } else if x <= 0.0 {
        if xa <= 5.8 {
            pd0 = dvsa(x, v0);
            let v1 = v0 - 1.0;
            pd1 = dvsa(x, v1);
        } else {
            pd0 = dvla(x, v0);
            let v1 = v0 - 1.0;
            pd1 = dvla(x, v1);
        }
        buf[dv(0)] = pd0;
        buf[dv(1)] = pd1;
        for k in 2..=na {
            let pd = (-x * pd1 + pd0) / (f64::from(k) - 1.0 - v0);
            buf[dv(k)] = pd;
            pd0 = pd1;
            pd1 = pd;
        }
    } else if x <= 2.0 {
        let mut v2 = f64::from(nv) + v0;
        if nv == 0 {
            v2 -= 1.0;
        }
        let nk = (-v2) as i32;
        let mut f1 = dvsa(x, v2);
        let v1 = v2 + 1.0;
        let mut f0 = dvsa(x, v1);
        buf[dv(nk)] = f1;
        buf[dv(nk - 1)] = f0;
        for k in (0..=nk - 2).rev() {
            let f = x * f0 + (f64::from(k) - v0 + 1.0) * f1;
            buf[dv(k)] = f;
            f1 = f0;
            f0 = f;
        }
    } else {
        if xa <= 5.8 {
            pd0 = dvsa(x, v0);
        } else {
            pd0 = dvla(x, v0);
        }
        buf[dv(0)] = pd0;
        let m = 100 + na;
        let mut f1 = 0.0;
        let mut f0 = 1e-30;
        let mut f = 0.0;
        for k in (0..=m).rev() {
            f = x * f0 + (f64::from(k) - v0 + 1.0) * f1;
            if k <= na {
                buf[dv(k)] = f;
            }
            f1 = f0;
            f0 = f;
        }
        let s0 = pd0 / f;
        for k in 0..=na {
            buf[dv(k)] *= s0;
        }
    }
    for k in 0..na {
        let v1 = v0.abs() + f64::from(k);
        if v >= 0.0 {
            buf[dp(k)] = 0.5 * x * buf[dv(k)] - buf[dv(k + 1)];
        } else {
            buf[dp(k)] = -0.5 * x * buf[dv(k)] - v1 * buf[dv(k + 1)];
        }
    }
    pdf = buf[dv(na - 1)];
    let pdd = buf[dp(na - 1)];
    (pdf, pdd)
}

/// `pbvv` with `vv` and `vp` as `buf[..num]` and `buf[num..]`, like the C++ `malloc` block
fn pbvv_impl(x: f64, mut v: f64, buf: &mut [f64], num: usize) -> (f64, f64) {
    // ===================================================
    // Purpose: Compute parabolic cylinder functions Vv(x)
    //          and their derivatives
    // Input:   x --- Argument of Vv(x)
    //          v --- Order of Vv(x)
    // Output:  VV(na) --- Vv(x)
    //          VP(na) --- Vv'(x)
    //          ( na = |n|, v = n+v0, |v0| < 1
    //            n = 0,±1,±2,… )
    //          PVF --- Vv(x)
    //          PVD --- Vv'(x)
    // Routines called:
    //       (1) VVSA for computing Vv(x) for small |x|
    //       (2) VVLA for computing Vv(x) for large |x|
    // ===================================================

    let vv = |k: i32| k as usize;
    let vp = |k: i32| num + k as usize;

    let mut f0 = 0.0;
    let mut f1 = 0.0;

    let xa = x.abs();
    // Unlike in xsf, split the order before `v +- 1` can round it.
    let (order, v0) = (v, v.fract());
    let shift = if v < 0.0 { -1 } else { 1 };
    let nv = v as i32 + shift;
    v += f64::from(shift);
    let na = nv.abs();
    let qe = (0.25 * x * x).exp();
    let q2p = SQRT_FRAC_2_PI;
    let mut ja = 0;
    if na >= 1 {
        ja = 1;
    }
    let mut f = 0.0;
    if v <= 0.0 {
        // Unlike in xsf, `pbvv` uses the Maclaurin series up to |x| = VVLA_X instead of `vvsa` up to
        // 7.5 here.
        if v0 == 0.0 {
            let pv0 = vvla(x, v0);
            f0 = q2p * qe;
            f1 = x * f0;
            buf[vv(0)] = pv0;
            buf[vv(1)] = f0;
            buf[vv(2)] = f1;
        } else {
            for l in 0..=ja {
                let v1 = v0 - f64::from(l);
                f1 = vvla(x, v1);
                if l == 0 {
                    f0 = f1;
                }
            }
            buf[vv(0)] = f0;
            buf[vv(1)] = f1;
        }
        let mut kv = 2;
        if v0 == 0.0 {
            kv = 3;
        }
        for k in kv..=na {
            f = x * f1 + (f64::from(k) - v0 - 2.0) * f0;
            buf[vv(k)] = f;
            f0 = f1;
            f1 = f;
        }
    } else if pbvv_impl_uses_series(x, v) {
        // Unlike in xsf (scipy/xsf#374 for 7.5 < |x| <= 10), this branch is also used for
        // -10 <= x < 0 and 7.5 < x <= 10 if v <= x^2 / 2 (here v is the order + 1), where the
        // recurrences below are unstable or have not converged.
        f1 = vvsa(x, v);
        f0 = vvsa(x, order);
        buf[vv(nv)] = f1;
        buf[vv(nv - 1)] = f0;
        for k in (0..=nv - 2).rev() {
            f = x * f0 - (f64::from(k) + v0 + 2.0) * f1;
            if k <= na {
                buf[vv(k)] = f;
            }
            f1 = f0;
            f0 = f;
        }
    } else if x > 7.5 {
        let pv0 = vvla(x, v0);
        let m = 100 + na.abs();
        buf[vv(1)] = pv0;
        f1 = 0.0;
        f0 = 1.0e-40;
        for k in (0..=m).rev() {
            f = x * f0 - (f64::from(k) + v0 + 2.0) * f1;
            if k <= na {
                buf[vv(k)] = f;
            }
            f1 = f0;
            f0 = f;
        }
        let s0 = pv0 / f;
        for k in 0..=na {
            buf[vv(k)] *= s0;
        }
    } else {
        if xa <= 7.5 {
            f0 = vvsa(x, v0);
            let v1 = v0 + 1.0;
            f1 = vvsa(x, v1);
        } else {
            f0 = vvla(x, v0);
            let v1 = v0 + 1.0;
            f1 = vvla(x, v1);
        }
        buf[vv(0)] = f0;
        buf[vv(1)] = f1;
        for k in 2..=na {
            f = (x * f1 - f0) / (f64::from(k) + v0);
            buf[vv(k)] = f;
            f0 = f1;
            f1 = f;
        }
    }
    for k in 0..na {
        let v1 = v0 + f64::from(k);
        if v >= 0.0 {
            buf[vp(k)] = 0.5 * x * buf[vv(k)] - (v1 + 1.0) * buf[vv(k + 1)];
        } else {
            buf[vp(k)] = -0.5 * x * buf[vv(k)] + buf[vv(k + 1)];
        }
    }
    (buf[vv(na - 1)], buf[vp(na - 1)])
}

/// `(2^(-3/4) sqrt(r), 2^(-1/4) / sqrt(r))` for `r = |Γ(1/4 + iy) / Γ(3/4 + iy)|`, from the shifted
/// factors `|k + 3/4 + iy|^2 / |k + 1/4 + iy|^2` (DLMF 5.5.1) and the difference of Stirling's
/// series (DLMF 5.11.1) at `w` and `w + 1/2`, with the leading terms combined so that no large
/// logarithms cancel
fn pbwa_scales(y: f64) -> (f64, f64) {
    // The first omitted Stirling term is below 2e-18 at |w| > 10.
    const SHIFT: u8 = 10;
    let shifts = (0..SHIFT)
        .map(|k| {
            let k = f64::from(k);
            ((k + 0.75).powi(2) + y * y) / ((k + 0.25).powi(2) + y * y)
        })
        .product::<f64>();
    let w = c64(f64::from(SHIFT) + 0.25, y);
    let series = |z: C64| {
        let rz = 1.0 / z;
        rz * (rz * rz).evalpoly(&STIRLING_COEFFS)
    };
    // r = sqrt(q) e^t
    let q = shifts / w.norm();
    let t = 0.5 - (w * clog1p(0.5 / w)).re + (series(w) - series(w + 0.5)).re;
    ((q / 8.0).sqrt().sqrt() * (0.5 * t).exp(), (0.5 / q).sqrt().sqrt() * (-0.5 * t).exp())
}

fn pbwa_impl(a: f64, x: f64) -> [f64; 4] {
    // ======================================================
    // Purpose: Compute parabolic cylinder functions W(a,±x)
    //          and their derivatives
    // Input  : a --- Parameter  ( 0 ≤ |a| ≤ 5 )
    //          x --- Argument of W(a,±x)  ( 0 ≤ |x| ≤ 5 )
    // Output : W1F --- W(a,x)
    //          W1D --- W'(a,x)
    //          W2F --- W(a,-x)
    //          W2D --- W'(a,-x)
    // Routine called:
    //         CGAMA for computing complex gamma function
    // ======================================================

    let mut d = [0.0; 80];
    let mut h = [0.0; 100];
    let eps = 1e-15;

    // Unlike in xsf, which uses literal gamma values for a = 0 and else divides the moduli of two
    // `cgama` values, and multiplies the results by p0 = 2^(-3/4) truncated to 14 digits, compute
    // p0 f1 and p0 f2 directly, with p0 folded into exact scalings.
    let (f1, f2) = pbwa_scales(0.5 * a);
    let mut h0 = 1.0;
    let mut h1 = a;
    h[0] = a;
    for l1 in 2..=100 {
        let hl = a * h1 - 0.25 * (f64::from(2 * l1) - 2.0) * (f64::from(2 * l1) - 3.0) * h0;
        h[l1 as usize - 1] = hl;
        h0 = h1;
        h1 = hl;
    }
    let mut y1f = 1.0;
    let mut r = 1.0;
    for k in 1..=100 {
        let kf = f64::from(k);
        r = 0.5 * r * x * x / (kf * (2.0 * kf - 1.0));
        let r1 = h[k as usize - 1] * r;
        y1f += r1;
        if (r1.abs() <= eps * y1f.abs()) && (k > 30) {
            break;
        }
    }
    let mut y1d = a;
    r = 1.0;
    for k in 1..100 {
        let kf = f64::from(k);
        r = 0.5 * r * x * x / (kf * (2.0 * kf + 1.0));
        let r1 = h[k as usize] * r;
        y1d += r1;
        if (r1.abs() <= eps * y1d.abs()) && (k > 30) {
            break;
        }
    }
    y1d *= x;
    let mut d1 = 1.0;
    let mut d2 = a;
    d[0] = 1.0;
    d[1] = a;
    for l2 in 3..=80 {
        let dl = a * d2 - 0.25 * (f64::from(2 * l2 - 1) - 2.0) * (f64::from(2 * l2 - 1) - 3.0) * d1;
        d[l2 as usize - 1] = dl;
        d1 = d2;
        d2 = dl;
    }
    let mut y2f = 1.0;
    r = 1.0;
    for k in 1..80 {
        let kf = f64::from(k);
        r = 0.5 * r * x * x / (kf * (2.0 * kf + 1.0));
        let r1 = d[k as usize] * r;
        y2f += r1;
        if (r1.abs() <= eps * y2f.abs()) && (k > 30) {
            break;
        }
    }
    y2f *= x;
    let mut y2d = 1.0;
    r = 1.0;
    for k in 1..80 {
        let kf = f64::from(k);
        r = 0.5 * r * x * x / (kf * (2.0 * kf - 1.0));
        let r1 = d[k as usize] * r;
        y2d += r1;
        if (r1.abs() <= eps * y2d.abs()) && (k > 30) {
            break;
        }
    }
    [f1 * y1f - f2 * y2f, f1 * y1d - f2 * y2d, f1 * y1f + f2 * y2f, f1 * y1d + f2 * y2d]
}

/// Half-width of the original Zhang and Jin box in both a and x.
const PBWA_BOX: f64 = 5.0;

/// `|a|` from which `pbwa` uses its large-order expansions at `|x| < ceil(|a|)`, where their
/// sampled local errors stay below 1e-14.
const PBWA_UNIFORM: f64 = 26.0;

/// Real solution on the positive side, or imaginary solution with reflected derivative.
fn pbwa_components(reflect: bool, w: C64, dw: C64) -> (f64, f64) {
    if reflect {
        (w.im, -dw.im)
    } else {
        (w.re, dw.re)
    }
}

/// `W(a, x)` and `W'(a, x)` from DLMF 12.14.17 and 12.14.23 at `x >= 10`, followed by Taylor
/// steps of `w'' = (a - x^2 / 4) w` (DLMF 12.2.3) toward `x`, a direction in which `W` does not
/// decay between the turning points. Outside them the solution oscillates.
///
/// For larger orders start at `|a|` or beyond, so the first term ratio is at most about 1/2.
/// Start at least at `|x|` and reflect the seed on the negative oscillatory side.
fn pbwa_ode(a: f64, x: f64) -> (f64, f64) {
    const X: f64 = 10.0;
    let start = X.max(a.abs().ceil()).max(x.abs());

    // `s = s1 + i s2` (12.14.23) and its derivative `ds`, where the terms `t` of `s` decrease
    // until `r ~ X^2 / 2 = 50`, and drop below eps by `r = 24`
    // for |a| <= 5 at X. Larger orders can require more terms.
    let z = c64(0.5, a);
    let mut t = C64::ONE;
    let mut s = t;
    let mut ds = C64::ZERO;
    for r in 1..=50 {
        let r = f64::from(r);
        t *= -C64::I * (z + 2.0 * r - 2.0) * (z + 2.0 * r - 1.0) / (2.0 * r * start * start);
        s += t;
        ds -= t * (2.0 * r / start);
        if t.norm() < f64::EPSILON {
            break;
        }
    }
    // 12.14.17 as `Re(u)` with `u = sqrt(2 k / x) s e^(i omega)` (12.14.5, 12.14.19)
    let e = (PI * a).exp();
    let k = 1.0 / ((1.0 + e * e).sqrt() + e);
    // On the negative oscillatory side use Im(u) / k (12.14.18).
    let reflect = x < -PBWA_BOX && -x >= 2.0 * a.max(0.0).sqrt();
    let (seed_x, scale) = if reflect {
        (-start, 2.0 / k)
    } else {
        (start, 2.0 * k)
    };
    let in_box = a.abs() <= PBWA_BOX && x.abs() <= PBWA_BOX;
    let (rho, phase) = if in_box {
        let omega = X * X / 4.0 - a * X.ln() + FRAC_PI_4 + cgama(z, 0).im / 2.0;
        ((scale / X).sqrt(), C64::cis(omega))
    } else {
        let delta = ln_dd(start) * -a + pbwa_gamma_phase(a);
        (scale.sqrt() / start.sqrt(), pbwa_phase(0.5 * start, delta))
    };
    let f = rho * phase;
    let u = s * f;
    let du = u * c64(-0.5 / start, start / 2.0 - a / start) + ds * f;
    let (mut w, mut dw) = pbwa_components(reflect, u, du);
    if seed_x == x {
        return (w, dw);
    }
    // steps `h` of at most 1/2 from `x0`, with `b_m = c_m h^m` the terms of `w(x0 + h)`
    let rate = ((0.25 * seed_x * seed_x + a.abs()) / 8.0).sqrt().max(2.0);
    let n = (rate * (seed_x - x).abs()).ceil() as i32;
    let step = (x - seed_x) / f64::from(n);
    let mut x0 = seed_x;
    for i in 1..=n {
        let x1 = if i == n {
            x
        } else {
            seed_x + f64::from(i) * step
        };
        // Keep the constant step in the original box. Elsewhere follow the mesh to the endpoint.
        let h = if in_box { step } else { x1 - x0 };
        let q = a - x0 * x0 / 4.0;
        // `b_(m-2)`, `b_(m-1)`, `b_m`, `b_(m+1)`
        let mut b = [0.0, 0.0, w, dw * h];
        (w, dw) = (w + b[3], b[3]);
        // `(m + 2) (m + 1) c_(m+2) = q c_m - x0 c_(m-1) / 2 - c_(m-2) / 4`, where `h^2 |q| <= 8`
        // makes the terms negligible by `m = 30`
        for m in 0..30 {
            let m = f64::from(m);
            let next = h * h * (q * b[2] - h * x0 / 2.0 * b[1] - h * h / 4.0 * b[0])
                / ((m + 2.0) * (m + 1.0));
            b = [b[1], b[2], b[3], next];
            w += next;
            dw += (m + 2.0) * next;
        }
        dw /= h;
        x0 = x1;
    }
    (w, dw)
}

/// Half the imaginary part of log Gamma(1/2 + i a), from Stirling's series (DLMF 5.11.1).
fn pbwa_gamma_phase(a: f64) -> Dd {
    const LAST_B: u16 = 20; // Index of the last retained Bernoulli number of the Stirling series.
    let y = Dd::new(a.abs());
    let mut x = 0.5;
    let mut shift = Dd::ZERO;
    // Shift small arguments until the first omitted Stirling term is below 1e-23.
    while x < 16.0 && y.hi < 16.0 {
        shift = shift + (y / x).atan();
        x += 1.0;
    }
    let norm = y * y + x * x;
    let inv = c64(x, -y.hi) / norm.hi;
    let inv2 = inv * inv;
    // The imaginary part of the B_2 term is -y / (12 norm).
    // Sum the remaining even terms in reverse order.
    let bern = crate::bernoulli::<{ LAST_B as usize + 1 }>();
    let tail = (4..=LAST_B)
        .rev()
        .step_by(2)
        .fold(C64::ZERO, |s, n| s * inv2 + bern[usize::from(n)] / f64::from(n * (n - 1)));
    let angle = (y * (ln_dd(norm) * 0.5 - 1.0) - shift) + (x - 0.5) * (y / x).atan();
    (angle - y / (12.0 * norm) + (inv * inv2 * tail).im) * f64::copysign(0.5, a)
}

/// `exp(i (y^2 + pi/4 + delta))`, including when the square overflows.
fn pbwa_phase(y: f64, delta: Dd) -> C64 {
    let (q, angle) = if y >= phase::MIN_DIAGONAL_TAIL_ARG {
        let phase::ReducedPhase { quadrant, angle } = phase::reduce_diagonal_phase(y, 1.0);
        (quadrant, delta + angle)
    } else {
        let offset = delta + Dd::FRAC_PI_2 * 0.5;
        if y * y > 2.0 / f64::EPSILON {
            let phase::ReducedPhase { quadrant, angle } = phase::reduce_product_phase(0.5 * y, y);
            (quadrant, offset + angle)
        } else {
            (phase::Quadrant::Zero, Dd::new(y) * y + offset)
        }
    };
    let (s, c) = angle.sin_cos();
    let (c, s) = q.rotate(s, c);
    c64(c, s)
}

/// Large-order expansions (DLMF 12.14.25-36), using the same coefficients as `pbdv`.
fn pbwa_uniform(a: f64, x: f64) -> (f64, f64) {
    let b = a.abs();
    let root = Dd::new(b).sqrt();
    let t = Dd::new(0.5 * x.abs()) / root;
    let inv = 0.5 / b; // 1 / mu^2
    let inv4 = inv * inv;
    // l(μ) times |a|^(1/4) (12.14.29-30) is 1 / |Σ_s u_s(t) (i / μ^2)^s / t^(3 s)| as t -> ∞.
    // The even u_s have lower degrees, so the sum tends to 1 + i im.
    let odd = U_POLY.iter().skip(1).step_by(2).rev();
    let im = inv * odd.fold(0.0, |s, p| p[0] - s * inv4);
    let h = im.hypot(1.0);
    let l = 1.0 - im * im / (h * (h + 1.0)); // 1 / h as one minus a small correction
    // Use the Airy form through the turning point t = 1, where the elementary coefficients diverge.
    // At a (t-1)^(3/2) >= 64 the elementary expansion needs no Airy phase correction.
    let dt = t - 1.0;
    let outer = dt.hi.max(0.0);
    if a > 0.0 && b * outer * outer.sqrt() < 64.0 {
        pbwa_airy(b, x, root, t, dt, inv, l)
    } else {
        pbwa_elementary(a, x, root, t, inv, l)
    }
}

/// Oscillatory exponent -pi a / 2 for positive a, with a capped at `f64::MAX_EXP`.
fn pbwa_osc_exp(a: f64) -> Dd {
    // Beyond this cap exp(π a / 2) overflows even with a subnormal prefactor.
    Dd::FRAC_PI_2 * -a.min(f64::from(f64::MAX_EXP))
}

/// Airy expansions through the turning point (DLMF 12.14.32-33).
fn pbwa_airy(b: f64, x: f64, root: Dd, t: Dd, dt: Dd, inv: f64, l: f64) -> (f64, f64) {
    let inv4 = inv * inv;
    let (zeta, phi, coefs) = airy_coefs(t.hi, dt.hi);
    let [sa, sb, sc, sd] = coefs.map(|cs| cs.iter().rev().fold(0.0, |s, &c| c - s * inv4));
    let mu23 = b.cbrt() * f64::cbrt(2.0);
    let mu43 = mu23 * mu23;
    let z = -mu43 * zeta;
    // Combine the Airy exponential with exp(-π a / 2) before either rounds.
    let ([ai, aip, bi, bip], e) = if z > 1.0 {
        let q = (-dt * (t + 1.0)).sqrt();
        let s = t * q + t.atan2_stirling(q);
        // Cap the exponent like `pbwa_osc_exp`, as s <= π/2.
        (airy_scaled(z), s * -b.min(f64::from(f64::MAX_EXP) * FRAC_PI_2 / s.hi))
    } else {
        (airy(z), pbwa_osc_exp(b))
    };
    let reflect = x < 0.0;
    let (v, vp, factor, e) = if reflect {
        (ai, aip, SQRT_2, -e)
    } else {
        (bi, bip, 1.0 / SQRT_2, e)
    };
    // Correct the rounded oscillatory Airy argument using its action and w'' = z w.
    let (v, vp) = if dt.hi > SQRT_EPSILON {
        let p = (dt * (t + 1.0)).sqrt();
        let action = (t * p - ln_dd(t + p)) * b;
        let sz = (-z).sqrt();
        let dz = ((zeta_dd(-z, sz) - action) / sz).hi;
        (v + dz * vp, vp + dz * z * v)
    } else {
        (v, vp)
    };
    let pre = SQRT_PI * l * factor * (mu23 / root.hi).sqrt() * (1.0 + e.lo);
    let w = pre * phi * (v * sa + vp * (inv / mu23) * sb);
    let dw = pre * (0.5 * mu43 / root.hi) / phi * (v * (sc / mu43) - vp * sd);
    (mul_exp(w, e.hi), mul_exp(if reflect { -dw } else { dw }, e.hi))
}

/// Elementary oscillatory expansions (DLMF 12.14.25-27 and 12.14.34-36).
fn pbwa_elementary(a: f64, x: f64, root: Dd, t: Dd, inv: f64, l: f64) -> (f64, f64) {
    // A double-double phase loses half the f64 digits at ε^(-3/2).
    const PHASE_LIMIT: f64 = 1.0 / (f64::EPSILON * SQRT_EPSILON);
    // Beyond the turning point even f64::MAX * exp(-π a / 2) rounds to zero at the cap.
    if x > 0.0 && a >= f64::from(f64::MAX_EXP) {
        return (0.0, 0.0);
    }
    let ax = x.abs();
    let y = 0.5 * ax;
    let (momentum, phase_x, delta) = if t.hi < 0.5 {
        // Integrate the binomial series of √(1+t^2) from zero, with term ratio below 1/4.
        let t2 = t * t;
        let mut term = Dd::ONE;
        let mut sum = term;
        for k in 1..=f64::MANTISSA_DIGITS {
            let k = f64::from(k);
            term = term * t2 * (1.5 - k) / k;
            sum = sum + term / (2.0 * k + 1.0);
            if term.hi.abs() <= EPSILON_SQ {
                break;
            }
        }
        (y.hypot(root.hi), 0.0, root * ax * sum)
    } else {
        // y p = y^2 - a y/(y+p). Separate the square before reducing the phase.
        let p = (1.0 - a.signum() / t / t).sqrt();
        let d = p + 1.0;
        (y * p.hi, y, (1.0 / d + ln_dd(t * d)) * -a)
    };
    if delta.hi.abs() > PHASE_LIMIT {
        return (f64::NAN, f64::NAN);
    }
    let osc = pbwa_phase(phase_x, delta);
    // The scaled polynomials tend to their limits with an O(1/t^2) remainder.
    let u = t.hi.min(1.0 / SQRT_EPSILON);
    let q = u * u - a.signum();
    let r = c64(0.0, inv / (q * q.sqrt()));
    let sum = |coeff: &[&[f64]]| {
        coeff
            .iter()
            .enumerate()
            .rev()
            .fold(C64::ZERO, |s, (i, p)| s * r + uv_poly(p, i, u, a < 0.0))
    };
    let w = osc * sum(&U_POLY);
    let dw = C64::I * osc * sum(&V_POLY);
    let e = if a > 0.0 {
        pbwa_osc_exp(a) - Dd::LN_2 * 0.5
    } else {
        Dd::ZERO
    };
    let reflect = x < 0.0;
    let (w, dw) = pbwa_components(reflect, w, dw);
    let e = if reflect { -e } else { e };
    let amp = momentum.sqrt();
    let l = l * (1.0 + e.lo);
    (mul_exp(l * w / amp, e.hi), mul_exp(l * dw * amp, e.hi))
}

/// `|v|` from which `pbdv` uses only its uniform asymptotic expansions (for finite `x`)
const LARGE_V: f64 = 1000.0;

/// The `dv`/`dp` (or `vv`/`vp`) buffer of length `2 * num` with `num = std::abs((int) v) + 3`,
/// or `None` for `|v| >= LARGE_V`, or if the allocation fails (like the C++ `malloc`)
fn alloc_buf(v: f64) -> Option<(Vec<f64>, usize)> {
    if v.abs() >= LARGE_V {
        return None;
    }
    // NB. Indexing of DV/DP in specfun.f:PBDV starts from 0 and |v| + 1 can round up, hence +3
    let num = (v as i32).unsigned_abs() as usize + 3;
    let len = num.checked_mul(2)?;
    let mut buf = Vec::new();
    buf.try_reserve_exact(len).ok()?;
    buf.resize(len, 0.0);
    Some((buf, num))
}

/// `(v0, n)` for the orders `v0 + k`, `k = 0..=n`, of `pbdv_seq` and `pbvv_seq`
fn seq_orders(v: f64) -> (f64, usize) {
    assert!(v >= 0.0, "v must be non-negative");
    let n = v.to_i32().expect("v is too large");
    (v - f64::from(n), n.max(1) as usize)
}

/// `f(w)` for `w = v0 + k`, `k = 0..=n`, or from the finite values `recur` returns by
/// `y_w' = x / 2 y_w - c y_{w+1}`, where `recur` runs only on an exact order lattice
fn pb_seq<F: FnMut(f64) -> (f64, f64)>(
    (v0, n): (f64, usize),
    x: f64,
    mut f: F,
    ca: impl Fn(f64) -> (f64, f64),
    recur: impl FnOnce() -> Option<Vec<f64>>,
    recover: impl FnOnce(&mut F) -> Option<(Vec<f64>, Vec<f64>)>,
) -> (Vec<f64>, Vec<f64>) {
    let w = |k: usize| v0 + k as f64;
    // `recur` steps w by exactly 1, so it is unusable if v0 + 1 rounds off v0 (only if v < 1, since
    // v0 + k is exact for k <= n otherwise, and rounding v0 + n + 1 only shifts it by ulp(n))
    let exact = v0 + 1.0 - 1.0 == v0;
    // Unlike in xsf, use scalar evaluations if the order lattice or the recurrence fails.
    // Retry with scaled seeds in the outer region before evaluating each order.
    let Some(mut y) = exact
        .then(recur)
        .flatten()
        .filter(|y| y.iter().all(|t| t.is_finite()))
    else {
        return recover(&mut f).unwrap_or_else(|| (0..=n).map(|k| f(w(k))).unzip());
    };
    let dy = (0..=n)
        .map(|k| {
            let dy = 0.5 * x * y[k] - ca(w(k)).0 * y[k + 1];
            // its terms can overflow where y_w' does not
            if dy.is_finite() { dy } else { f(w(k)).1 }
        })
        .collect();
    y.truncate(n + 1);
    (y, dy)
}

/// Seed values at `w` and `next`, with the second needed only if the first is normal.
fn pb_seeds(w: f64, next: f64, f: impl Fn(f64) -> f64) -> (f64, f64) {
    let first = f(w);
    // A rejected first seed makes the second seed unnecessary.
    (first, if first.is_normal() { f(next) } else { first })
}

/// The two scalar V values used to start the sequence, sharing the small-argument series work.
fn pbvv_seeds(w: f64, next: f64, x: f64) -> (f64, f64) {
    if x > 0.0 && next < UNIFORM_V && pbvv_impl_uses_series(x, next + 1.0) {
        if next - 1.0 != w {
            // Unlike in xsf, call `vvsa` directly for the two seeds on an inexact gap.
            return pb_seeds(w, next, |v| vvsa(x, v));
        }
        // Unlike in xsf, evaluate just the two needed series and reuse their common gamma factors
        // when the gap is exact.
        // An exact gap of 1 shifts the gamma factor by one term.
        let mut gs = [0.0; VVSA_TERMS + 1];
        let mut last_term = 0;
        let mut gamma = series_gamma(next);
        let high = vvsa_with_gamma(x, next, |m, z| {
            last_term = m;
            gs[m] = gamma(m, z);
            gs[m]
        });
        let low = vvsa_with_gamma(x, w, |m, z| if m < last_term { gs[m + 1] } else { gamma2(z) });
        return (low, high);
    }
    pb_seeds(w, next, |v| pbvv(v, x).0)
}

/// The two scalar values `D_w(y) / Gamma(w + 1)` used to start the reflected V sequence.
fn pbdv_seeds(w: f64, next: f64, y: f64) -> (f64, f64) {
    if (0.0..=D_X_SMALL).contains(&y) && next < 2.0 && !near_int(w) && !near_int(next) {
        // Unlike in xsf, evaluate just the needed series: for 0 <= v < 2, `pbdv_impl` returns
        // `dvsa` at v0 + n - 1, with n = floor(v + 1) and v0 = v + 1 - n.
        // The caller guarantees 0 <= w <= next, and this branch requires next < 2.
        return pb_seeds(w, next, |v| {
            let u = v + 1.0;
            let n = u.trunc();
            dvsa(y, (u - n) + (n - 1.0)) * rgamma(u)
        });
    }
    pb_seeds(w, next, |v| pbdv(v, y).0 * rgamma(v + 1.0))
}

/// `c y_{w+1} = x y_w - a y_{w-1}` for `k = 0..=n + 1`, in both directions from seeds near `start`
fn pb_recur(
    (v0, n): (f64, usize),
    x: f64,
    seeds: impl FnOnce(f64, f64) -> (f64, f64),
    ca: impl Fn(f64) -> (f64, f64),
    start: f64,
) -> Option<Vec<f64>> {
    let w = |k: usize| v0 + k as f64;
    let s = ((start - v0).ceil().max(0.0) as usize).min(n);
    let (first, second) = seeds(w(s), w(s + 1));
    if !(first.is_normal() && second.is_normal()) {
        return None;
    }
    let mut y = vec![0.0; n + 2];
    (y[s], y[s + 1]) = (first, second);
    for k in s + 1..=n {
        let (c, a) = ca(w(k));
        y[k + 1] = (x * y[k] - a * y[k - 1]) / c;
    }
    for k in (1..=s).rev() {
        let (c, a) = ca(w(k));
        y[k - 1] = (x * y[k] - c * y[k + 1]) / a;
    }
    Some(y)
}

/// `c cos(pi w) a_w + s sin(pi w) b(k)` for `w = v0 + k`, `k < a.len()`
fn pb_reflect(v0: f64, (c, s): (f64, f64), mut a: Vec<f64>, b: impl Fn(usize) -> f64) -> Vec<f64> {
    let (c, s) = (c * cospi(v0), s * sinpi(v0));
    // cos(π w) and sin(π w) alternate in sign
    for (k, ak) in a.iter_mut().enumerate() {
        *ak = (c * *ak + s * b(k)) * neg_one_pow(k);
    }
    a
}

// Uniform asymptotic expansions of D_v(x) = U(-v - 1/2, x) for large |v| (not in xsf), following
// Gil, Segura & Temme, "Computing the real parabolic cylinder functions U(a, x), V(a, x)", ACM TOMS
// 32(1), 2006, and DLMF 12.10. The tables are generated by `tools/coeffs/pbdv_tables.py`.

/// `u_s(t)`, `v_s(t)` (DLMF 12.10.9-13) for `s <= 10` as polynomials in `t^2` (highest degree
/// first), times `t` for odd `s`
#[rustfmt::skip]
const U_POLY: [&[f64]; 11] = [
    &[1.0],
    &[0.041666666666666664, -0.25],
    &[-0.0078125, 0.21614583333333334, 0.12586805555555555],
    &[-0.00974633487654321, 0.043858506944444445, -0.06820746527777778, -0.36650028935185186, -0.6252170138888888],
    &[0.0018274377893518518, -0.008071183569637345, -0.0038927368666409464, 1.2794328854407793, 3.079461293161651, 0.3208267274707433],
    &[0.012318482904510828, -0.0923886217838312, 0.29826426071534784, -0.542734630000888, 0.662854925623226, -5.587159132466885, -17.878599503337927, -5.084628339853797],
    &[-0.00230971554459578, 0.01713039028908537, -0.05076538089737496, 0.08601473529456106, -0.31866684067606715, 25.84962798338368, 121.71794608208658, 62.6892089202155, 2.5819438650657536],
    &[-0.03782293391770554, 0.3971408061359082, -1.8838925777686621, 5.32748236358745, -9.984394948940045, 12.980388793646037, -10.763440603293342, -146.84264579558297, -935.8851202729279, -746.193167477272, -86.57218967207372],
    &[0.007091800109569789, -0.07387291780801863, 0.34238630912780404, -0.9419515992002291, 1.7788360915042798, -2.2979420815767244, -4.788210716342768, 1078.6792540360673, 8021.524976664292, 9074.99256761248, 1991.4138217756224, 43.654373991872866],
    &[0.21514326767209896, -2.904434113573336, 18.14495655346351, -69.50879442192759, 182.34147186902612, -346.28371993293325, 490.1463712256148, -525.2468475857339, 475.3016575782134, -8889.45239528473, -76544.54715265075, -115048.85360754158, -40132.360646338035, -2526.179903176065],
    &[-0.04033936268851856, 0.541219782737624, -3.3428141089826, 12.62556001235141, -32.70922102548275, 61.506660792247686, -84.5530900042066, 92.36856692836709, -462.26787698400136, 77596.02387797361, 806760.5279375684, 1535600.7752102665, 770397.6550705286, 93261.43808375314, 1269.3042259173505],
];

#[rustfmt::skip]
const V_POLY: [&[f64]; 11] = [
    &[1.0],
    &[0.041666666666666664, 0.25],
    &[0.013020833333333334, -0.2838541666666667, -0.12413194444444445],
    &[-0.00974633487654321, 0.043858506944444445, -0.08773871527777778, 0.5749059606481481, 0.6252170138888888],
    &[-0.003045729648919753, 0.013858069902584877, -0.0038167820055298356, -1.4438563217351466, -3.33438419294946, -0.3043902864181456],
    &[0.012318482904510828, -0.0923886217838312, 0.30283285518872743, -0.5607805781707375, 0.5729826674329611, 5.264663972579894, 19.573475616622527, 5.084628339853797],
    &[0.0038495259076596336, -0.029063920602830234, 0.0903717091318846, -0.16085349184238465, 0.4309883571133622, -28.175558428156034, -129.70034337197194, -64.67370051767834, -2.5026844747880435],
    &[-0.03782293391770554, 0.3971408061359082, -1.8896668666301517, 5.3676136711748015, -10.074544460725786, 13.102329472881307, -13.249295077446435, 173.7283692713045, 984.1228658176296, 775.05056403463, 86.57218967207372],
    &[-0.011819666849282982, 0.12469748525993544, -0.5894549742489205, 1.660509942050939, -3.176285520674347, 4.199005915486087, 3.4530584725968723, -1147.4100754295257, -8448.478028408099, -9409.006632081693, -2021.895568933705, -42.91781568020086],
    &[0.21514326767209896, -2.904434113573336, 18.16268605373743, -69.68520294965315, 183.08952452219646, -348.1273549618347, 493.7529245992061, -529.0674183243831, 378.2972972123226, 8860.87318914695, 80483.0989479272, 119117.64388850002, 40974.42061406339, 2526.179903176065],
    &[0.06723227114753093, -0.9109972740490441, 5.698637542269786, -21.84760300051726, 57.50860700075974, -109.9844329920553, 155.45331145611354, -171.51515468055277, 552.0004544419786, -81630.52720143358, -842407.7602493344, -1588810.2610279743, -788089.4488024611, -94079.4112894267, -1256.8756772587144],
];

/// Taylor series in `t - 1` (highest degree first) of `zeta / (2^(1/3) (t - 1))`, `phi(zeta)`,
/// `A_1..3`, `B_0..3`, `C_0..3`, and `D_1..3` (DLMF 12.10.39-46), near the turning point `t = 1`
#[rustfmt::skip]
const TURNING_POINT: [[f64; 12]; 16] = [
    [4.122029906918741e-7, -1.0446999487501535e-6, 2.7122497343725224e-6, -7.251362109543162e-6, 2.0109234639206627e-5, -5.844030094370231e-5, 0.00018073862645291217, -0.000609853638425067, 0.002349206349206349, -0.011428571428571429, 0.1, 1.0],
    [-1.7603058148888408e-5, 3.768165559857385e-5, -8.120928973083745e-5, 0.00017646983367092497, -0.000387465244610215, 0.0008622023436729332, -0.001953542999683359, 0.004541969615373768, -0.01099482148181133, 0.02863603022593948, -0.08908987181403392, 0.8908987181403393],
    [0.00021621432944234035, -0.0003684168733650523, 0.0006190218606284738, -0.0010228417370837278, 0.0016561154879748186, -0.002614736703610845, 0.003997656268450358, -0.005857619657808733, 0.008090311998407236, -0.01022661088911089, 0.011118506493506493, -0.008645833333333333],
    [-0.0035864894779143227, 0.005070715974858761, -0.0069823771333452425, 0.00932252492324728, -0.011999636254880337, 0.014778094121550652, -0.017234566168666303, 0.01875554257408971, -0.018627521769155247, 0.016274206365427406, -0.01164729185566272, 0.005626622430831725],
    [0.06850951765253314, -0.08358431365651951, 0.09856853367739032, -0.11176315753861145, 0.12103188168616304, -0.12409849490076756, 0.11908018926746923, -0.10520923089101666, 0.08355275075441959, -0.05737133102096258, 0.0316618870574479, -0.011580906180050927],
    [3.765345480833658e-5, -7.220721948166304e-5, 0.00013796313404702427, -0.00026246489488324657, 0.0004967681809161184, -0.0009344827722691205, 0.0017449535036504898, -0.003229773415524117, 0.0059184303337401906, -0.010746859039899003, 0.019598771887253584, -0.040497462318049494],
    [-0.0007156487654069487, 0.001114491043223882, -0.0017028218574990867, 0.0025446254816655716, -0.0037045212360145886, 0.0052275940049471455, -0.0071035099177698445, 0.009214337195030392, -0.011279683854800649, 0.012851244720281004, -0.01352990226943992, 0.014635700675355903],
    [0.013287509432718636, -0.017631523436721152, 0.02274979801728682, -0.028424955166245974, 0.03421461865921327, -0.03941666392749874, 0.043099158278634614, -0.044243440711976195, 0.042040804437945556, -0.03634804543470931, 0.028298757152742497, -0.022199545918327485],
    [-0.2968177906846001, 0.3457754388127816, -0.38941339246402795, 0.4219882685412556, -0.43747386736451005, 0.4307527650287771, -0.3991549861960925, 0.34399761780737725, -0.27154671168661254, 0.19275485283032512, -0.12163465137120104, 0.07674149272374023],
    [8.743196765054662e-5, -0.00016651173062195388, 0.0003154438112200702, -0.0005936697065709325, 0.001107958505650478, -0.002044931594127975, 0.0037163840403811187, -0.006598836468245009, 0.01125611655031996, -0.017448813150602826, 0.007937005259840998, -0.07937005259840997],
    [-0.0011816571586011687, 0.0018035408082183709, -0.0026890853037427613, 0.0038987732568562293, -0.005462706553500596, 0.00733303456810808, -0.009311062666164658, 0.010955621609779732, -0.011498796954374599, 0.009751005926637022, -0.0009510984698477485, 0.009510984698477486],
    [0.018623631003904302, -0.023995351139765336, 0.029894554395694422, -0.03580012769366694, 0.04089012793287656, -0.044072926605810255, 0.04414661390145871, -0.040126484276724765, 0.031703783340347354, -0.019537081610309787, 0.0009691046990416329, -0.009691046990416329],
    [-0.36725985493893504, 0.4127352626244065, -0.4455853158679972, 0.45908216624632525, -0.44753912868448986, 0.40807289075239456, -0.34236410935742323, 0.25769967550324385, -0.16636802864431094, 0.08229673672622904, -0.002604923354379345, 0.026049233543793453],
    [-0.0002527431991470788, 0.00043053351551110183, -0.0007231793205165157, 0.001194604697365748, -0.0019337049379520828, 0.0030522984785932177, -0.004665858744642401, 0.006836303683533575, -0.0094431754665088, 0.011941777864992151, -0.01299549062049062, 0.010124007936507936],
    [0.0038828193069043717, -0.005490929386098703, 0.0075633500449262675, -0.010102459405287527, 0.013011034513137808, -0.016036486431530286, 0.018723268805834862, -0.020409037198499923, 0.02031967935018286, -0.017821446057856783, 0.01283732454368127, -0.006273704449353786],
    [-0.07230977746280635, 0.08824887926666419, -0.10411118040258356, 0.11810853717739263, -0.1279892604151968, 0.1313493268931241, -0.12619202490024678, 0.11168675305445423, -0.08892784364278655, 0.06131610707697965, -0.03408415881385055, 0.012641811383975566],
];

/// `u_s(t)` (or `v_s(t)`) from its `U_POLY` (or `V_POLY`) entry, or `i^s u_s(-i t)` if `bar`
/// (DLMF 12.10.27)
fn uv_poly(p: &[f64], s: usize, t: f64, bar: bool) -> f64 {
    let r = if bar {
        polevl(-t * t, p) * neg_one_pow(s / 2)
    } else {
        polevl(t * t, p)
    };
    if s % 2 == 1 { r * t } else { r }
}

/// `sinh(u) - u` (`hyperbolic`) or `u - sin(u)`, without cancellation for small `u >= 0`
fn sin_tail(u: f64, hyperbolic: bool) -> f64 {
    if u >= 2.0 {
        return if hyperbolic {
            u.sinh() - u
        } else {
            u - u.sin()
        };
    }
    let sign = if hyperbolic { 1.0 } else { -1.0 };
    let (mut term, mut sum) = (u, 0.0);
    for k in 1..20 {
        let k = f64::from(k);
        term *= sign * u * u / ((2.0 * k) * (2.0 * k + 1.0));
        sum += term;
    }
    sign * sum
}

/// `ln(Gamma(z + 1/2) / (sqrt(2 pi) z^z e^-z))`, for `z >= 20`; cf. DLMF 12.10.16
fn ln_gamma_ratio(z: f64) -> f64 {
    z * log1pmx(0.5 / z) + lgam_stirling_corr(z + 0.5)
}

/// `zeta`, `phi(zeta)`, and the coefficients `A_s`, `B_s`, `C_s`, `D_s` (DLMF 12.10.39-46) for
/// `s <= 4`
#[allow(clippy::needless_range_loop)]
fn airy_coefs(t: f64, eps: f64) -> (f64, f64, [[f64; 5]; 4]) {
    let mut c = [[0.0; 5]; 4];
    if eps.abs() < 0.08 {
        c[0][0] = 1.0;
        c[3][0] = 1.0;
        let zeta = 2.0_f64.cbrt() * eps * polevl(eps, &TURNING_POINT[0]);
        let phi = polevl(eps, &TURNING_POINT[1]);
        let mut series = TURNING_POINT[2..].iter().map(|p| polevl(eps, p));
        for (i, row) in c.iter_mut().enumerate() {
            // A_1..3, B_0..3, C_0..3, D_1..3
            for cs in &mut row[usize::from(i % 3 == 0)..4] {
                *cs = series.next().unwrap();
            }
        }
        return (zeta, phi, c);
    }

    // 12.10.7, 12.10.23, 12.10.39, with t = cosh(θ) or cos(θ)
    let zeta = if eps > 0.0 {
        let theta = (eps + (eps * (t + 1.0)).sqrt()).ln_1p();
        (0.375 * sin_tail(2.0 * theta, true)).powf(2.0 / 3.0)
    } else {
        -(0.375 * sin_tail(2.0 * t.acos(), false)).powf(2.0 / 3.0)
    };
    let r = zeta / (eps * (t + 1.0));
    let p6 = r * r.sqrt(); // phi^6, 12.10.40

    // Fewer terms near the turning point, where 12.10.42 and 12.10.46 lose precision
    let n = if eps.abs() < 0.3 { 3 } else { 4 };
    let u: [f64; 10] = array::from_fn(|k| uv_poly(U_POLY[k], k, t, false));
    let v: [f64; 10] = array::from_fn(|k| uv_poly(V_POLY[k], k, t, false));
    // alpha_m and beta_m of 12.10.43, and φ^6m
    let (mut alpha, mut beta, mut p6k) = ([1.0; 10], [1.0; 10], [1.0; 10]);
    let mut mf = 0.0;
    for m in 1..10 {
        mf += 1.0;
        alpha[m] = alpha[m - 1] * (6.0 * mf - 5.0) * (6.0 * mf - 3.0) * (6.0 * mf - 1.0)
            / ((2.0 * mf - 1.0) * mf * 144.0);
        beta[m] = -(6.0 * mf + 1.0) / (6.0 * mf - 1.0) * alpha[m];
        p6k[m] = p6k[m - 1] * p6;
    }
    // 12.10.42, 12.10.46
    let z3 = zeta.powi(-3);
    let mut z3s = 1.0;
    for s in 0..=n {
        let mut sum = [0.0; 4];
        for m in 0..=2 * s + 1 {
            let k = 2 * s + 1 - m;
            sum[1] -= alpha[m] * p6k[k] * u[k];
            sum[2] -= beta[m] * p6k[k] * v[k];
            if m <= 2 * s {
                sum[0] += beta[m] * p6k[k - 1] * u[k - 1];
                sum[3] += alpha[m] * p6k[k - 1] * v[k - 1];
            }
        }
        c[0][s] = z3s * sum[0];
        c[1][s] = z3s * sum[1] / (zeta * zeta);
        c[2][s] = z3s * sum[2] / zeta;
        c[3][s] = z3s * sum[3];
        z3s *= z3;
    }
    (zeta, r.sqrt().sqrt(), c)
}

/// `|l|` beyond which a mantissa of moderate size times `e^l` under- or overflows
const HUGE_EXP: f64 = 1000.0;

fn pbdv_outer_exp<T>(p: f64, s: T, m: f64, l4: f64, log: T) -> T
where
    T: Mul<f64, Output = T> + Add<Output = T> + Sub<f64, Output = T>,
{
    s * -p + log * m - 0.5 * m - l4
}

/// `D_v(y)`, `D_v'(y)`, `Gamma(v + 1) V(-v - 1/2, y)` and its derivative, for `v >= 20`, `y >= 0`,
/// as mantissas (with exponents `ea` for `D_v`, and `eb`), by 12.10.35-38
fn pbdv_airy(v: f64, y: f64) -> ([f64; 4], f64, f64) {
    let m = v + 0.5; // -a = mu^2 / 2
    let mu2 = 2.0 * m;
    let rm = m.sqrt();
    let y = y.min(1e100); // far beyond the turning point, where D_v(y) underflows anyway
    let t = 0.5 * y / rm;
    // ln h(μ) (12.10.15), and for t > 1 also ln h -+ μ^2 ξ, with
    // μ^2 ξ = (y / 2) s - m ln((y / 2 + s) / √m) and s = √(y^2 / 4 - m) (12.10.7)
    let l4 = 0.25 * (2.0 * mu2).ln();
    let lh = 0.5 * m * (m.ln() - 1.0) - l4;
    let (ea, eb) = if t > 1.0 {
        let s = ((0.5 * y - rm) * (0.5 * y + rm)).sqrt();
        let ea = pbdv_outer_exp(0.5 * y, s, m, l4, (0.5 * y + s).ln());
        (ea, 2.0 * lh - ea)
    } else {
        (lh, lh)
    };
    if t > 1.0 && ea.abs() > HUGE_EXP {
        // D_v(y) and Ubar_v(y) under- or overflow, so only their signs matter
        return ([1.0, -1.0, 1.0, 1.0], ea, eb);
    }

    let (zeta, phi, c) = airy_coefs(t, t - 1.0);
    let m4 = 1.0 / (mu2 * mu2);
    let [sa, sb, sc, sd] = c.map(|cs| cs.iter().rev().fold(0.0, |acc, &c| acc * m4 + c));
    let mu23 = mu2.cbrt(); // mu^(2/3)
    let mu43 = mu23 * mu23;
    let z = mu43 * zeta;
    let [ai, aip, bi, bip] = if t > 1.0 { airy_scaled(z) } else { airy(z) };
    // g(μ) / h(μ) = (1 + r) / 2 (12.10.14, 12.10.16)
    let g = 1.0 + 0.5 * ln_gamma_ratio(m).exp_m1();
    let pre = 2.0 * SQRT_PI * mu23.sqrt() * g * phi;
    let pre_d = SQRT_TAU * mu23 * g / phi;
    let mu83 = mu43 * mu23 * mu23;
    let parts = [
        pre * (ai * sa + aip / mu83 * sb),
        pre_d * (ai / mu43 * sc + aip * sd),
        pre * (bi * sa + bip / mu83 * sb),
        pre_d * (bi / mu43 * sc + bip * sd),
    ];
    (parts, ea, eb)
}

/// `D_v(x)`, `D_v'(x)` for `v <= -20` as mantissas with exponent `l`, by 12.10.25 and 12.10.29,
/// with `a = -v - 1/2`
fn pbdv_elementary(v: f64, x: f64) -> ([f64; 2], f64) {
    let a = -v - 0.5;
    let x = x.clamp(-1e9, 1e9); // far beyond, the result under/overflows, and so would u_s(t)
    let s = (0.25 * x * x + a).sqrt();
    // gbar(μ) = (1 + 1/r) / (2 √2 μ h(μ)) (12.10.28, with r as in `ln_gamma_ratio`), and
    // e^(-μ^2 xibar) / (√2 μ h(μ) (t^2 + 1)^(1/4)) = e^l / √(2 s) (12.10.15, 12.10.26)
    let ln_xs = if x >= 0.0 {
        (0.5 * x + s).ln()
    } else {
        a.ln() - (s - 0.5 * x).ln()
    };
    let l = -0.5 * x * s - a * ln_xs + 0.5 * a;
    (pbdv_elementary_parts(a, 0.5 * x / a.sqrt(), s), l)
}

fn pbdv_elementary_parts(a: f64, t: f64, s: f64) -> [f64; 2] {
    let q = t * t + 1.0;
    let w = 1.0 / (q * q.sqrt() * (2.0 * a));
    let (mut su, mut sv) = (0.0, 0.0);
    for k in (0..=10).rev() {
        su = su * w + uv_poly(U_POLY[k], k, t, true);
        sv = sv * w + uv_poly(V_POLY[k], k, t, true);
    }
    let g = 1.0 + 0.5 * (-ln_gamma_ratio(a)).exp_m1();
    [g * su / (2.0 * s).sqrt(), -g * sv * (0.5 * s).sqrt()]
}

// Combine the exponential scales before evaluating D_n for negative n and x.
#[cold]
pub(crate) fn hermite_from_pbdv(n: f64, x: f64, scale: f64) -> Option<f64> {
    if n > -UNIFORM_V {
        return None;
    }
    let a = Dd::new(-n) - 0.5;
    let root_a = a.sqrt();
    let t = Dd::new(-x) * Dd::new(0.5 * scale).sqrt() / root_a;
    let h = (t * t + 1.0).sqrt();
    let r = t + h;
    let l = t * r + ln_dd(r) - 0.5 * ln_dd(a) + 0.5 + Dd::LN_2 * ((scale - 0.5) * n) / a;
    let [d, _] = pbdv_elementary_parts(a.hi, -t.hi, root_a.hi * h.hi);
    let e = l.hi * a.hi;
    Some(if e.abs() > 2.0 * MAXLOG {
        mul_exp(d, e)
    } else {
        exp_rounded(l * a + ln_dd(d))
    })
}

/// `D_{w+n}(x)`, `D_{w+n}'(x)` from `d0 = D_w(x)` and `d1 = D_{w+1}(x)`, by
/// `D_{w+1} = x D_w - w D_{w-1}` (12.8.1) and 12.8.3
fn pbdv_up(w: f64, x: f64, n: f64, mut d0: f64, mut d1: f64) -> (f64, f64) {
    for k in 1..=n as i32 {
        (d0, d1) = (d1, x * d1 - (w + f64::from(k)) * d0);
    }
    (d0, 0.5 * x * d0 - d1)
}

/// `D_v(x)`, `D_v'(x)` for `v >= 300` and `|x| sqrt(v) < 1`, by `pb_maclaurin` with the values at
/// `x = 0` (12.2.6, 12.2.7, and 5.5.3), so that its zeros are exact
fn pbdv_maclaurin(v: f64, x: f64) -> (f64, f64) {
    let lg = lgam(0.5 * v + 1.0);
    let e = 0.5 * v * LN_2 + lg; // with mantissas c0 and c1
    let c0 = cospi(0.5 * v) / SQRT_PI * (lgam(0.5 * v + 0.5) - lg).exp();
    let c1 = SQRT_2 * sinpi(0.5 * v) / SQRT_PI;
    pb_maclaurin(-v - 0.5, x, c0, c1, e)
}

/// `w(x)`, `w'(x)` for `|x| sqrt|a| < 1`, by the Maclaurin series of `w'' = (x^2 / 4 + a) w`
/// (12.2.2), with `w(0)` and `w'(0)` as the mantissas `c0` and `c1` with exponent `e`
fn pb_maclaurin(a: f64, x: f64, c0: f64, c1: f64, e: f64) -> (f64, f64) {
    // Scale by 2^600 at a tiny x to keep it out of the subnormals
    let (k, e) = if x.abs() < PB_TINY_X {
        (const { pow2(600) }, e - 600.0 * LN_2)
    } else {
        (1.0, e)
    };
    let (w, wp) = pb_maclaurin_sum(a, x, c0 * k, c1 * k);
    (mul_exp(w, e), mul_exp(wp, e))
}

/// The term limit of `pb_maclaurin_sum`, which needs about 100 terms for `-20 < v < 0`, `x = VVLA_X`
const PB_MACLAURIN_TERMS: usize = 250;

/// `1 / (n (n + 1))` for `n >= 1`, tabulated as these divisions dominate `pb_maclaurin_sum`
const PB_MACLAURIN_RECIPS: [f64; PB_MACLAURIN_TERMS] = {
    let mut r = [f64::INFINITY; PB_MACLAURIN_TERMS];
    let mut n = 1;
    while n < r.len() {
        r[n] = 1.0 / (n * (n + 1)) as f64;
        n += 1;
    }
    r
};

/// The argument below which `pb_maclaurin` rescales, to avoid subnormals
const PB_TINY_X: f64 = 1e-150;

/// `pb_maclaurin` with `w(0) = c0` and `w'(0) = c1`, for any `x` where the series does not cancel
fn pb_maclaurin_sum(a: f64, x: f64, c0: f64, c1: f64) -> (f64, f64) {
    // only the linear terms matter at a tiny x, where the others would also be slow subnormals
    if (a.abs() + 1.0) * x * x < f64::EPSILON {
        return (c0 + c1 * x, c1 + a * c0 * x);
    }
    // w = c0 + x sum s_n with s_n = c_n x^(n-1) and c_{n+2} = (a c_n + c_{n-2} / 4) / ((n + 1) (n + 2)),
    // in pairs (s_n, s_{n+1}), after (t0, t1) and (s0, s1)
    let (p, q) = (a * x * x, 0.25 * x.powi(4));
    let (mut t0, mut t1, mut s0, mut s1) = (0.0, 0.0, c0 / x, c1);
    let (mut sum, mut wp) = (c1, c1);
    let mut prev = f64::INFINITY;
    for n in (2..PB_MACLAURIN_TERMS).step_by(2) {
        let (r0, r1) = (PB_MACLAURIN_RECIPS[n - 1], PB_MACLAURIN_RECIPS[n]);
        let n = n as f64;
        let next = (p * r0 * s0 + q * r0 * t0, p * r1 * s1 + q * r1 * t1);
        (t0, t1) = (s0, s1);
        (s0, s1) = next;
        sum += s0 + s1;
        let (d0, d1) = (n * s0, (n + 1.0) * s1);
        wp += d0 + d1;
        // two pairs, since the even or odd terms vanish for integer v, and every other pair if a = 0
        let size = d0.abs() + d1.abs();
        let converged = |y: f64| size + prev <= 1e-17 * y.abs();
        if converged(wp) && converged(c0 / x + sum) {
            break;
        }
        prev = size;
    }
    (c0 + x * sum, wp)
}

/// Whether `v` is within `1e-3` of an integer `n >= 0`, where `dvsa` and `dvla` lose more than
/// 1e-13 (empirically `1e-16 / |v - n|`) to the poles of `gamma2`, and `v + 1` rounds off `v - n`
fn near_int(v: f64) -> bool {
    v.round() >= 0.0 && integer_distance(v) <= 1e-3
}

/// `D_v(x)`, `D_v'(x)` by the methods for large `|v|` or by reflection (see the map in `pbdv`), or
/// `None` where neither applies
fn pbdv_uniform(v: f64, x: f64) -> Option<(f64, f64)> {
    if !(v.abs() < INT_OVERFLOW && x.is_finite()) {
        return None;
    }
    if v <= -20.0 {
        // Unlike in xsf, also for -10 <= x < -5.8, where `dvla` is inaccurate, and for all x if
        // v <= -LARGE_V, where D_v(x) underflows for x >= -50.
        return (x >= 0.0 || x < -50.0 || (-10.0..-5.8).contains(&x) || v <= -LARGE_V).then(|| {
            let ([d, dp], l) = pbdv_elementary(v, x);
            (mul_exp(d, l), mul_exp(dp, l))
        });
    }
    if v >= 300.0 && x.abs() * (v + 0.5).sqrt() < 1.0 {
        return Some(pbdv_maclaurin(v, x));
    }
    if x >= 0.0 {
        return (v >= 20.0 && (x >= D_X_MIN || v >= 300.0)).then(|| {
            let ([d, dp, ..], ea, _) = pbdv_airy(v, x);
            (mul_exp(d, ea), mul_exp(dp, ea))
        });
    }
    // Unlike in xsf, D_v(x) for x < -4 (the remaining x < 0 if v >= 300) is computed by
    // reflection if v >= 2 or v is near an integer (see `near_int`), where `pbdv_impl` loses
    // accuracy.
    (v >= 300.0 || (x < -4.0 && (v >= 2.0 || near_int(v)))).then(|| pbdv_reflect(v, -x))
}

/// `D_v(-y)`, `D_v'(-y)` for `y > 0`, by `D_v(-y) = cos(pi v) D_v(y) - sin(pi v) Ubar_v(y)` with
/// `Ubar_v(y) = Gamma(v + 1) V(-v - 1/2, y)` (12.2.15, 12.2.21)
fn pbdv_reflect(v: f64, y: f64) -> (f64, f64) {
    let (c, s) = (cospi(v), sinpi(v));
    if s == 0.0 {
        let (d, dp) = pbdv(v, y);
        return (c * d, -c * dp);
    }
    if v >= 20.0 {
        let ([d, dp, ub, ubp], ea, eb) = pbdv_airy(v, y);
        let r = (ea - eb).exp(); // <= 1
        return (mul_exp(c * d * r - s * ub, eb), mul_exp(s * ubp - c * dp * r, eb));
    }

    let (ub, ea, eb) = pbdv_ubar(v, (20.0 - v).ceil() as usize, y);
    pbdv_reflect_from_ubar(v, y, (c, s), (ub[0], ub[1]), (ea, eb))
}

/// `pbdv_reflect` from `Ubar_v(y)`, `Ubar_{v+1}(y)` and their exponents `(ea, eb)`
fn pbdv_reflect_from_ubar(
    v: f64,
    y: f64,
    (c, s): (f64, f64),
    (u0, u1): (f64, f64),
    (ea, eb): (f64, f64),
) -> (f64, f64) {
    if ea < -HUGE_EXP {
        // D_v(y) underflows, and sin(π v) Ubar_v(y) overflows unless v is tiny
        let ub = mul_exp(s, eb);
        return if ub.is_infinite() {
            (-ub, ub)
        } else {
            pbdv_large_neg_x(v, y)
        };
    }
    let (dy, dpy) = pbdv(v, y);
    // sin(π v) = π v loses precision for subnormal v, so then ln|v| moves to the exponent
    let (s, eb) = if v.is_subnormal() {
        (PI.copysign(v), eb + v.abs().ln())
    } else {
        (s, eb)
    };
    // Ubar_v'(y) = y / 2 Ubar_v(y) - Ubar_{v+1}(y) (12.8.6)
    (c * dy - mul_exp(s * u0, eb), mul_exp(s * (0.5 * y * u0 - u1), eb) - c * dpy)
}

/// `Ubar_{v+k}(y)` for `k = 0..=n + 1` and `v + n >= 20` as mantissas with the exponents `ea`, `eb`
/// of `pbdv_airy(v + n, y)`, by `Ubar_{w-1} = (y Ubar_w - Ubar_{w+1}) / w` (12.8.5), which is
/// stable for decreasing w
fn pbdv_ubar(v: f64, n: usize, y: f64) -> (Vec<f64>, f64, f64) {
    let w = v + n as f64;
    let ([.., u0, _], ea, eb) = pbdv_airy(w, y);
    let ([.., u1, _], _, eb1) = pbdv_airy(w + 1.0, y);
    let mut ub = vec![0.0; n + 2];
    (ub[n], ub[n + 1]) = (u0, mul_exp(u1, eb1 - eb));
    for k in (1..=n).rev() {
        ub[k - 1] = (y * ub[k] - ub[k + 1]) / (v + k as f64);
    }
    (ub, ea, eb)
}

/// `D_v(-y)`, `D_v'(-y)` for `|v| < 20` and `y > 50`, by `D_v(-y) = pi / Gamma(-v) V_v(y)`, i.e.
/// `dvla` without the exponentially small `D_v(y)`
fn pbdv_large_neg_x(v: f64, y: f64) -> (f64, f64) {
    let y = y.min(100.0); // D_v(-y) overflows for y > 77 anyway
    // half of e^(y^2 / 4) is applied first, since 1 / Γ(-v) ~ -v can be subnormal
    let e = 0.125 * y * y;
    let r = mul_exp(rgamma(-v), e) * PI;
    let w = vvla_qe(y, v, 1.0);
    // D_v' = v D_{v-1} - x / 2 D_v (12.8.2), with v / Γ(1 - v) = -1 / Γ(-v)
    let wp = 0.5 * y * w - vvla_qe(y, v - 1.0, 1.0);
    (mul_exp(r * w, e), mul_exp(r * wp, e))
}

fn pbvv_log_norm(m: f64) -> f64 {
    -0.5 * (4.0 * TAU * m).ln() - ln_gamma_ratio(m)
}

/// `V_v(x)`, `V_v'(x)` for `v >= 20`, by 12.10.37 with `V_v = Ubar_v / Gamma(v + 1)` (see
/// `pbdv_airy`), and by `V_v(-y) = -sin(pi v) / Gamma(v + 1) D_v(y) - cos(pi v) V_v(y)` (12.2.16)
fn pbvv_airy(v: f64, x: f64) -> (f64, f64) {
    let ([d, dp, ub, ubp], ea, eb) = pbdv_airy(v, x.abs());
    let m = v + 0.5;
    // e^l = e^eb / Γ(v + 1), with ea + eb = 2 ln h(μ) (see `pbdv_airy`) and
    // Gamma(v + 1) = sqrt(2 pi) (m / e)^m e^(ln_gamma_ratio(m))
    let g = pbvv_log_norm(m);
    let l = g - ea;
    if x >= 0.0 {
        return (mul_exp(ub, l), mul_exp(ubp, l));
    }
    let (c, s) = (cospi(v), sinpi(v));
    // only D_v(y) remains at a half-integer v
    let (r, l) = if c == 0.0 {
        (1.0, g - eb)
    } else {
        ((ea - eb).exp(), l)
    };
    (mul_exp(-s * d * r - c * ub, l), mul_exp(s * dp * r + c * ubp, l))
}

/// `V_v(x)`, `V_v'(x)` for `0 <= v < 20`, `x >= 0`, by `V_v = Ubar_v / Gamma(v + 1)` (see
/// `pbdv_ubar`) and `V_v' = x / 2 V_v - (v + 1) V_{v+1}`
fn pbvv_recur(v: f64, x: f64) -> (f64, f64) {
    let (x, ub, eb) = pbvv_ubar(v, x);
    pbvv_from_ubar(v, x, (ub[0], ub[1]), eb)
}

/// `min(x, 100)`, `Ubar_v`, `Ubar_{v+1}` there and their exponent, for `pbvv_recur`
#[inline]
fn pbvv_ubar(v: f64, x: f64) -> (f64, Vec<f64>, f64) {
    let x = x.min(100.0); // V_v(x) overflows for x > 57 anyway
    let (ub, _, eb) = pbdv_ubar(v, (20.0 - v).ceil() as usize, x);
    (x, ub, eb)
}

/// `pbvv_recur` from `Ubar_v(x)`, `Ubar_{v+1}(x)` and their exponent `eb`
fn pbvv_from_ubar(v: f64, x: f64, (u0, u1): (f64, f64), eb: f64) -> (f64, f64) {
    let r = rgamma(v + 1.0);
    (mul_exp(r * u0, eb), mul_exp(r * (0.5 * x * u0 - u1), eb))
}

/// `pbvv_recur` from `Ubar_v(x)`, `Ubar_{v+1}(x)` and their exponent `eb`, times `c`
fn pbvv_weighted_from_ubar(v: f64, x: f64, (u0, u1): (f64, f64), eb: f64, c: f64) -> (f64, f64) {
    let r = rgamma(v + 1.0);
    let weighted = |u: f64| {
        let w = c * mul_exp(r * u, eb);
        if !w.is_infinite() || c.abs() >= 1.0 {
            return w;
        }
        let m = (c * r) * u;
        // A normal m has |m| >= 2^k. Leave one bit of slack above overflow for rounding.
        let k = (m.abs().to_bits() >> (f64::MANTISSA_DIGITS - 1)) as i32 - (f64::MAX_EXP - 1);
        if m.is_normal() && eb >= f64::from(f64::MAX_EXP + 1 - k) * LN_2 {
            return w;
        }
        mul_exp(m, eb)
    };
    (weighted(u0), weighted(0.5 * x * u0 - u1))
}

/// `V_v(-y)`, `V_v'(-y)` by 12.2.16 from `positive(c)` = `c V_v(y)`, `c V_v'(y)`
fn pbvv_reflect(
    v: f64,
    y: f64,
    (c, s): (f64, f64),
    positive: impl FnOnce(f64) -> (f64, f64),
) -> (f64, f64) {
    // V_v(y) can overflow, so skip it if c = 0
    let (w, wp) = if c == 0.0 { (c, c) } else { positive(c) };
    let (d, dp) = pbdv(v, y);
    (-s * d - w, s * dp + wp)
}

/// `V_v(x)`, `V_v'(x)` for `v <= -20`, by `V_v(x) = Gamma(-v) / pi (D_v(-x) - cos(pi v) D_v(x))`
/// (12.2.15) with `pbdv_elementary`
fn pbvv_elementary(v: f64, x: f64) -> (f64, f64) {
    let y = x.abs();
    let ([d, dp], l) = pbdv_elementary(v, y);
    let ([e, ep], l2) = pbdv_elementary(v, -y);
    let c = cospi(v);
    // Γ(-v) = √(2π) e^(lg - l - l2)
    let lg = ln_gamma_ratio(-v - 0.5);
    // only D_v(y) remains for x < 0 at a half-integer v
    let (q, lv) = if x < 0.0 && c == 0.0 {
        (1.0, lg - l2)
    } else {
        ((l - l2).exp(), lg - l)
    };
    let (w, wp) = if x >= 0.0 {
        (e - c * d * q, -ep - c * dp * q)
    } else {
        (d * q - c * e, -dp * q - c * ep)
    };
    (mul_exp(SQRT_FRAC_2_PI * w, lv), mul_exp(SQRT_FRAC_2_PI * wp, lv))
}

/// Half of `ln(D_v(-x) / D_v(x)) ~ 2 x √(x^2 / 4 - v)`, or NaN where `D_v` oscillates
fn ln_growth(v: f64, x: f64) -> f64 {
    x * (0.25 * x * x - v).sqrt()
}

/// `V_v(0)`, `V_v'(0)` for `|v| < 20` (DLMF 12.2.8 and 12.2.9)
fn pbvv_zero(v: f64) -> (f64, f64) {
    // Use the original order to preserve the parity zeros and their nearby values. Avoid losing
    // bits to subnormal rounding in v / 2.
    if v.abs() < 2.0 * f64::MIN_POSITIVE {
        return (0.0 - FRAC_PI_2 * v, SQRT_FRAC_2_PI);
    }
    let h = 0.5 * v;
    let w = -(-h).exp2() * sinpi(h) * rgamma(1.0 + h);
    let wp = (0.5 - h).exp2() * cospi(h) * rgamma(0.5 + h);
    (w, wp)
}

/// `V_v(x)`, `V_v'(x)` for `|v| >= 20` and `|x| sqrt|v| < 1`, by `pb_maclaurin` with the values
/// at `x = 0` (12.2.8, 12.2.9, and 5.5.3), so that its zeros are exact
fn pbvv_maclaurin(v: f64, x: f64) -> (f64, f64) {
    let h = 0.5 * v;
    let (s, c) = (sinpi(h), cospi(h));
    // V_v(0) = -2^(-v / 2) s / Gamma(v / 2 + 1), V_v'(0) = 2^((1 - v) / 2) c / Gamma((v + 1) / 2),
    // and for v < 0, 1 / Gamma(v / 2 + 1) = -s Gamma(-v / 2) / pi and
    // 1 / Gamma((v + 1) / 2) = c Gamma((1 - v) / 2) / pi
    let (lg, lg1, c0, c1) = if v < 0.0 {
        (lgam(-h), lgam(0.5 - h), s * s / PI, c * c / PI)
    } else {
        (-lgam(h + 1.0), -lgam(h + 0.5), -s, c)
    };
    let e = -h * LN_2 + lg; // with mantissas c0 and c1
    pb_maclaurin(-v - 0.5, x, c0, SQRT_2 * c1 * (lg1 - lg).exp(), e)
}

/// Parabolic cylinder function $W(a, x)$ and its derivative
///
/// Corresponds to [`scipy.special.pbwa`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.pbwa.html
///
/// # Definition
///
/// $$
/// \frac{\dd^2 w}{\dd x^2} + \left(\frac{x^2}{4} - a\right) w = 0,
/// $$
///
/// where $W(a, x)$ is the solution [^DLMF] with the initial values [^DLMF-init]:
///
/// $$
/// W(a, 0) = 2^{-3/4}
/// \abs{\frac{\Gamma(\frac{1}{4} + \frac{i a}{2})}{\Gamma(\frac{3}{4} + \frac{i a}{2})}}^{1/2},
/// \quad
/// W\'(a, 0) = -2^{-1/4}
/// \abs{\frac{\Gamma(\frac{3}{4} + \frac{i a}{2})}{\Gamma(\frac{1}{4} + \frac{i a}{2})}}^{1/2}.
/// $$
///
/// - Returns `NaN` if $a$ or $x$ is not finite.
///
/// # Arguments
/// - `a` - Real parameter
/// - `x` - Real argument
///
/// # Returns
/// - *w*: Value of the function
/// - *wp*: Value of the derivative in `x`
///
/// # See also
/// - [`pbdv`]: parabolic cylinder function $D_v(x)$
/// - [`pbvv`]: parabolic cylinder function $V_v(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/12.2.E3>.
/// [^DLMF-init]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/12.14.E1>
///   and <https://dlmf.nist.gov/12.14.E2>.
#[must_use]
#[inline]
pub fn pbwa(a: f64, mut x: f64) -> (f64, f64) {
    /*
     * If x > 0 return w1f and w1d. Otherwise set x = abs(x) and return
     * w2f and -w2d.
     */
    if !x.is_finite() || !a.is_finite() {
        return (f64::NAN, f64::NAN);
    }
    // Unlike in xsf, which returns NaN outside [-5, 5]^2, use large-x or large-order expansions.
    // Below |a| = 64 keep `pbwa_ode` at |x| >= ceil(|a|), where it needs no Taylor steps.
    if a.abs() >= 64.0 || (a.abs() >= PBWA_UNIFORM && x.abs() < a.abs().ceil()) {
        return pbwa_uniform(a, x);
    }
    if x.abs() > 0.5 || a.abs() > PBWA_BOX {
        return pbwa_ode(a, x);
    }
    let mut flag = false;
    if x < 0.0 {
        x = -x;
        flag = true;
    }
    let [w1f, w1d, w2f, w2d] = pbwa_impl(a, x);
    if flag { (w2f, -w2d) } else { (w1f, w1d) }
}

/// Parabolic cylinder function $D_v(x)$ and its derivative
///
/// Corresponds to [`scipy.special.pbdv`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.pbdv.html
///
/// # Definition
///
/// $$
/// \frac{\dd^2 w}{\dd x^2} + \left(v + \frac{1}{2} - \frac{x^2}{4}\right) w = 0,
/// $$
///
/// where $D_v(x) = U(-v - \frac{1}{2}, x)$ is the solution [^DLMF] with $D_v(x) \sim x^v
/// e^{-x^2/4}$ as $x \to +\infty$ [^DLMF-asymp].
///
/// # Arguments
/// - `v` - Real parameter
/// - `x` - Real argument
///
/// # Returns
/// - *d*: Value of the function
/// - *dp*: Value of the derivative in `x`
///
/// # See also
/// - [`pbdv_seq`]: $D_v(x)$ for a sequence of orders
/// - [`pbdn_seq`]: $D_n(z)$ for a sequence of integer orders and complex $z$
/// - [`pbvv`]: parabolic cylinder function $V_v(x)$
/// - [`pbwa`]: parabolic cylinder function $W(a, x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/12.2.E4> and
///   <https://dlmf.nist.gov/12.2.E5>.
/// [^DLMF-asymp]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/12.9.E1>.
#[must_use]
#[inline]
pub fn pbdv(v: f64, x: f64) -> (f64, f64) {
    if v.is_nan() || x.is_nan() {
        return (f64::NAN, f64::NAN);
    }
    // The methods by (v, x): the first match wins, and xsf always uses the last one. "Near an
    // integer" is `near_int`.
    //
    //   -10 <= x < -5.8 and 0 < v < 2, not near an integer    `dvsa` at v and v + 1
    //   -10 <= x < -5.8 and -30 <= v < -1e-15                 `dvsa` at v and v - 1
    //   in `pbdv_uniform`, for finite x and |v| < 2^31:
    //     v <= -20 and (x >= 0, x < -50, -10 <= x < -5.8      `pbdv_elementary`
    //       or v <= -LARGE_V)
    //     v ≥ 300 and |x| √(v + 1/2) < 1                  `pbdv_maclaurin`
    //     x >= 0 and (v >= 300, or v >= 20 and x >= 53)       `pbdv_airy`
    //     x < 0 and (v >= 300, or x < -4 and (v >= 2 or       `pbdv_reflect`
    //       near an integer))
    //   |v| < 20 and (x √(x^2 / 4 - v) > ln(10) and x < 12, or  `pbdv_elementary` at an order near
    //     36.5 <= x < 60; for v >= 0: 4.5 < x < 12 or           -20, then `pbdv_up`
    //     53 <= x < 60)
    //   |v| < 20 and finite x < -50                           `pbdv_large_neg_x`
    //   v < 300 near an integer n != v, and |x| <= 5.8        `dvsa` at orders near 0 and -1,
    //                                                         then `pbdv_up`
    //   otherwise                                             `pbdv_impl`, or NaN (see `alloc_buf`)
    if (-10.0..-5.8).contains(&x) {
        // Unlike in xsf (scipy/xsf#374), D_v(x) and D_{v+1}(x) are computed directly with the
        // series `dvsa`, since `dvla` loses accuracy here.
        if v > 0.0 && v < 2.0 && !near_int(v) {
            let pdf = dvsa(x, v);
            return (pdf, 0.5 * x * pdf - dvsa(x, v + 1.0));
        }
        // Unlike in xsf, the same is done for -30 <= v < 0, where `dvla` also loses accuracy (not
        // for tiny |v|, where `dvsa` stops too early), with D_v' = v D_{v-1} - x / 2 D_v (12.8.2)
        // to avoid the poles of `gamma2` in `dvsa(x, v + 1)`.
        if (-30.0..-1e-15).contains(&v) {
            let pdf = dvsa(x, v);
            return (pdf, v * dvsa(x, v - 1.0) - 0.5 * x * pdf);
        }
    }
    // Unlike in xsf (scipy/xsf#382), large |v|, and x < -4 for some v, have their own methods.
    if let Some(r) = pbdv_uniform(v, x) {
        return r;
    }
    if v.abs() < 20.0 {
        // Unlike in xsf, for x < 12 where `dvsa` cancels (4.5 < x for v >= 0) and `dvla` loses up
        // to 2e-8, and for 36.5 <= x < 60 (53 <= x for v >= 0), where xsf underflows prematurely,
        // D_v(x) is computed by recurrence from D_{v-n}(x) with v - n <= -20.
        let (cancels, hi) = if v < 0.0 {
            // `dvsa` cancels by about D_v(-x) / D_v(x) ~ e^(2 x √(x^2 / 4 - v)), and the recurrence
            // is more accurate where that is over two digits
            (ln_growth(v, x) > LN_10, 36.5)
        } else {
            (x > D_X_SMALL, D_X_MIN)
        };
        if (cancels && x < D_X_LARGE) || (hi..D_X_MAX).contains(&x) {
            let n = (v + 20.0).ceil();
            let w = v - n;
            let ([d, dp], l) = pbdv_elementary(w, x);
            // D_{w+1} = x / 2 D_w - D_w' (12.8.3), and the recurrence is stable for increasing w
            let (d, dp) = pbdv_up(w, x, n, d, 0.5 * x * d - dp);
            return (mul_exp(d, l), mul_exp(dp, l));
        }
        // Unlike in xsf, for x < -50, since `dvla` overflows prematurely, and `pbdv_impl` returns
        // D_0(x) for tiny |v| (where v +- 1 rounds to an integer).
        if x < -50.0 && x.is_finite() {
            return pbdv_large_neg_x(v, -x);
        }
    }
    // Unlike in xsf, near an integer n (see `near_int`), D_v(x) is computed by recurrence from
    // D_w(x) and D_{w-1}(x) with w = v - n.
    let (n, w) = (v.round(), v - v.round());
    if near_int(v) && w != 0.0 && v < 300.0 && x.abs() <= 5.8 {
        // D_w = D_0 to double precision for |w| ≤ ε^2, where `dvsa` can overflow
        let tiny = w.abs() <= EPSILON_SQ;
        let d0 = dvsa(x, if tiny { 0.0 } else { w });
        // D_{w+1} = x D_w - w D_{w-1} (12.8.1)
        return pbdv_up(w, x, n, d0, x * d0 - w * dvsa(x, w - 1.0));
    }
    let Some((mut buf, num)) = alloc_buf(v) else {
        return (f64::NAN, f64::NAN);
    };
    pbdv_impl(x, v, &mut buf, num)
}

/// Parabolic cylinder function $V_v(x)$ and its derivative
///
/// Corresponds to [`scipy.special.pbvv`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.pbvv.html
///
/// # Definition
///
/// $$
/// V_v(x) = \frac{\Gamma(-v)}{\pi} \left(D_v(-x) - \cos(\pi v) D_v(x)\right),
/// $$
///
/// where $V_v(x) = V(-v - \frac{1}{2}, x)$, $D_v(x) = U(-v - \frac{1}{2}, x)$ is [`pbdv`], and the
/// limit is taken if $v$ is a nonnegative integer [^DLMF].
///
/// # Arguments
/// - `v` - Real parameter
/// - `x` - Real argument
///
/// # Returns
/// - *v*: Value of the function
/// - *vp*: Value of the derivative in `x`
///
/// # See also
/// - [`pbvv_seq`]: $V_v(x)$ for a sequence of orders
/// - [`pbdv`]: parabolic cylinder function $D_v(x)$
/// - [`pbwa`]: parabolic cylinder function $W(a, x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/12.2.E5> and
///   <https://dlmf.nist.gov/12.2.E15>.
#[must_use]
#[inline]
pub fn pbvv(v: f64, x: f64) -> (f64, f64) {
    if v.is_nan() || x.is_nan() {
        return (f64::NAN, f64::NAN);
    }
    // Unlike in xsf, V_v(x) for |v| >= 20 is computed from the uniform asymptotic expansions of
    // `pbdv`, or from its Maclaurin series near x = 0, and V_v(x) for 0 <= v < 20 and x > 0 by
    // recurrence from an order w >= 20 if x > 10 or `vvsa` cancels. `pbvv_impl` is inaccurate
    //
    //   - for v >= 20,
    //   - for x > 10 if v > x^2 / 4 - 25 or so, where its backward recurrence has not converged,
    //   - for 0 <= v < 20 where the series or forward recurrence loses accuracy,
    //   - for v <= -20 if x < 0 and v is near a half-integer, or |x| is tiny and v is near an
    //     integer,
    //
    // and its V_v'(x) is NaN where it overflows.
    if (UNIFORM_V..INT_OVERFLOW).contains(&v.abs()) {
        return if x.abs() * (v + 0.5).abs().sqrt() < 1.0 {
            pbvv_maclaurin(v, x)
        } else if v > 0.0 {
            pbvv_airy(v, x)
        } else {
            pbvv_elementary(v, x)
        };
    }
    if x == 0.0 && v.abs() < UNIFORM_V {
        return pbvv_zero(v);
    }
    let recur = (0.0..UNIFORM_V).contains(&v) && (x.abs() > 10.0 || pbvv_impl_loses_accuracy(v, x));
    if recur && x > 0.0 {
        return pbvv_recur(v, x);
    }
    if x < 0.0 {
        // Unlike in xsf (scipy/xsf#374), if x < -10 or `pbvv_impl` loses accuracy, compute V_v(x)
        // for 0 <= v < 20 from V_v(-x) and D_v(-x) (DLMF 12.2.16):
        //
        //   V_v(x) = -s D_v(-x) - c V_v(-x),   c = cos(π v),   s = sin(π v) / Γ(v + 1)
        //
        // If |c| < 1, retry an overflowing value or derivative term with c before the exponential.
        //
        // Unlike in xsf (scipy/xsf#520), so is V_v(x) for any x < 0 near a half-integer v, if s is
        // normal (-172 < v < 170): `vvsa`, `vvla` and the Maclaurin series lose about 1 / |c|, as
        // the terms of the growing V_v(-x) cancel to c V_v(-x).
        let (c, s) = (cospi(v), sinpi(v) * rgamma(v + 1.0));
        let cancels = c == 0.0 || (c.abs() < 0.1 && ln_growth(v, -x) > LN_10);
        if (cancels && s.is_normal()) || recur {
            return pbvv_reflect(v, -x, (c, s), |c| {
                let (y, ub, eb) = pbvv_ubar(v, -x);
                pbvv_weighted_from_ubar(v, y, (ub[0], ub[1]), eb, c)
            });
        }
    }
    if (-UNIFORM_V..0.0).contains(&v) && x.abs() <= VVLA_X {
        // Unlike in xsf, the Maclaurin series is used here, whose terms do not cancel for x > 0.
        let (w, wp) = pbvv_zero(v);
        return pb_maclaurin_sum(-v - 0.5, x, w, wp);
    }
    let Some((mut buf, num)) = alloc_buf(v) else {
        return (f64::NAN, f64::NAN);
    };
    pbvv_impl(x, v, &mut buf, num)
}

fn pb_scaled_outer(w: f64, y: f64) -> bool {
    let extra = 1.0 + 0.5; // next order plus the half-order offset
    // t = y / (2 √(w + extra)) ≥ √2, even at the extra order.
    w >= UNIFORM_V
        && (D_X_MIN..D_X_MAX).contains(&y)
        && w + extra <= y * y / (4.0 * 2.0)
        && w + extra - extra == w
}

fn pb_scaled_gaussian(w: f64, y: f64) -> Option<f64> {
    let scale = PB_GAUSSIAN_SCALE * y * y;
    // The D ratios are at most y. Bound the last y * D product in the scaled recurrence.
    let log_bound = (w + 2.0) * y.ln() - 3.0 * scale;
    (log_bound < f64::from(f64::MAX_EXP - 1) * LN_2).then_some(scale)
}

#[cold]
#[inline(never)]
fn pb_scaled_d(orders @ (v0, n): (f64, usize), x: f64) -> Option<(Vec<f64>, Vec<f64>)> {
    let y = x.abs();
    let w = v0 + n as f64;
    if (x < 0.0 && v0 != 0.0) || !pb_scaled_outer(w, y) {
        return None;
    }
    pb_scaled_gaussian(w, y)?;
    // Unlike in xsf, split the Gaussian and truncate the seed series at epsilon.
    let h = mul_exp_sq(1.0, -0.5 * PB_GAUSSIAN_SCALE, y);
    let q = h * h;
    let f = |v| (y.powf(v) * dvla_series(y, v)) * (q * q * q);
    let ca = |w| (1.0, w);
    let ys = pb_recur(orders, y, |a, b| (f(a), f(b)), ca, 0.0)?;
    pb_scaled_finish(orders, x, ys, (h, 1.0), ca, f64::from(DVLA_TERMS) * f64::EPSILON, |v| {
        pb_scaled_d_cutoff(v, x)
    })
}

fn pb_scaled_d_cutoff(v: f64, x: f64) -> (f64, f64) {
    // DLMF 12.9.1 with the Gaussian and the final rounding evaluated in double-double.
    // Unlike in xsf, recompute cutoff-adjacent components before rounding.
    let y = x.abs();
    let p = 0.5 * y;
    let yy = Dd::new(y) * y;
    let (mut term, mut sum, mut weighted) = (Dd::ONE, Dd::ONE, Dd::ZERO);
    for k in 1..=DVLA_TERMS {
        let k = f64::from(k);
        term = term * (2.0 * k - v - 1.0) * (2.0 * k - v - 2.0) / (yy * -2.0 * k);
        sum = sum + term;
        weighted = weighted + term * (2.0 * k);
        if term.hi.abs() <= EPSILON_SQ {
            break;
        }
    }
    let e = ln_dd(y) * v - Dd::new(p) * p;
    let dp = (p - Dd::new(v) / y) * sum + weighted / y;
    let t = if x < 0.0 {
        neg_one_pow(v as usize)
    } else {
        1.0
    };
    (t * exp_rounded(e + ln_dd(sum)), -x.signum() * t * exp_rounded(e + ln_dd(dp)))
}

fn pb_scaled_finish(
    (v0, n): (f64, usize),
    x: f64,
    mut ys: Vec<f64>,
    (h, sign): (f64, f64),
    ca: impl Fn(f64) -> (f64, f64),
    seed_error: f64,
    mut resolve: impl FnMut(f64) -> (f64, f64),
) -> Option<(Vec<f64>, Vec<f64>)> {
    // At t ≥ √2, ratio errors contract by at least 1/2. Allow 4 ε per step
    // after summing the geometric series. The derivative subtraction amplifies by at most 5.
    let error = 5.0 * (seed_error + 4.0 * (n + 2) as f64 * f64::EPSILON);
    let cutoff = if h < 1.0 {
        (DENORM_MIN / h) * 0.5
    } else {
        f64::MAX / h
    };
    let band = cutoff * (1.0 - error)..=cutoff * (1.0 + error);
    let mut dy = Vec::with_capacity(n + 1);
    let y = x.abs();
    let th = sign * h;
    for k in 0..=n {
        let w = v0 + k as f64;
        let d = ys[k];
        let dp = 0.5 * y * d - ca(w).0 * ys[k + 1];
        if !(d.is_finite() && dp.is_finite()) {
            return None;
        }
        let t = if x < 0.0 { th * neg_one_pow(k) } else { th };
        // Apply the reflection with the first scale factor to keep small products normal.
        let (d, dp) = (t * d, x.signum() * t * dp);
        let (bd, bdp) = (band.contains(&d.abs()), band.contains(&dp.abs()));
        let (mut d, mut dp) = (d * h, dp * h);
        if bd || bdp {
            // Resolve just the components whose rounding at the cutoff is uncertain.
            let (value, deriv) = resolve(w);
            if bd {
                d = value;
            }
            if bdp {
                dp = deriv;
            }
        }
        ys[k] = d;
        dy.push(dp);
    }
    ys.truncate(n + 1);
    Some((ys, dy))
}

fn pb_scaled_airy<const D: bool>(v: f64, y: f64) -> (f64, Dd) {
    let ([.., ub, _], _, _) = pbdv_airy(v, y);
    let m = v + 0.5;
    let p = 0.5 * y;
    let s = (Dd::new(p) * p - m).sqrt();
    // The exponent error at each seed propagates through the sweep.
    let l4 = 0.25 * (4.0 * m).ln();
    let ea = pbdv_outer_exp(p, s, m, l4, ln_dd(s + p));
    let g = if D {
        (ln_dd(m) - 1.0) * m - 2.0 * l4
    } else {
        Dd::new(pbvv_log_norm(m))
    };
    (ub, g - ea)
}

#[cold]
#[inline(never)]
fn pb_scaled_backward<const D: bool>(
    orders @ (v0, n): (f64, usize),
    x: f64,
    scalar: impl FnMut(f64) -> (f64, f64),
) -> Option<(Vec<f64>, Vec<f64>)> {
    let y = x.abs();
    let w = v0 + n as f64;
    if !pb_scaled_outer(w, y) {
        return None;
    }
    let scale = if D {
        0.0
    } else {
        // The extra power of y covers the Airy normalization in the reciprocal D bound.
        pb_scaled_gaussian(w + 1.0, y)?
    };
    let sign = if D {
        -sinpi(v0)
    } else if x < 0.0 {
        -cospi(v0)
    } else {
        1.0
    };
    if sign == 0.0 {
        return None;
    }
    // At t ≥ √2 the other reflection term is below roundoff.
    // Unlike in xsf, seed the backward recurrence at the two largest orders.
    let (a, ea) = pb_scaled_airy::<D>(w, y);
    let (b, eb) = pb_scaled_airy::<D>(w + 1.0, y);
    let scale = if D { ea.hi } else { scale };
    let seed = |u, e: Dd| mul_exp(u * (1.0 + e.lo), e.hi);
    let seeds = |_, _| (seed(a, ea - scale), seed(b, eb - scale));
    let ca = |w| if D { (1.0, w) } else { (w + 1.0, 1.0) };
    let ys = pb_recur(orders, y, seeds, ca, w)?;
    // Use the leading A and B corrections as a margin for the omitted terms (DLMF 12.10.37).
    // Bi'/Bi is at most √z here, so B starts at μ^-2, and A_1 at μ^-4.
    // At t >= sqrt(2), |sqrt(zeta) B_0| < 1 and |A_1| < 2 (12.10.42).
    // Allow eight eps for the rounded Airy mantissa, normalization and split exponential.
    let inv_mu2 = (2.0 * (w + 0.5)).recip();
    let seed_error = inv_mu2 * (1.0 + 2.0 * inv_mu2) + 8.0 * f64::EPSILON;
    // Unlike in xsf, use the scalar fallback only for cutoff-adjacent components.
    pb_scaled_finish(orders, x, ys, ((0.5 * scale).exp(), sign), ca, seed_error, scalar)
}

/// Parabolic cylinder functions $D_v(x)$ and their derivatives for a sequence of orders
///
/// Corresponds to [`scipy.special.pbdv_seq`][scipy]. Unlike in SciPy, which can lose all accuracy
/// for $x < -5.8$ (scipy/xsf#374), this is about as accurate as [`pbdv`].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.pbdv_seq.html
///
/// # Definition
///
/// $$
/// D_{v_0 + k}(x) \qquad (k = 0, \dots, n),
/// $$
///
/// the values of [`pbdv`] at the orders $v_0 + k$, with $v_0 = v - \lfloor v\rfloor$ and $n =
/// \max(\lfloor v\rfloor, 1)$ [^DLMF].
///
/// - Like in SciPy, both vectors also contain $D_{v+1}(x)$ if $v < 1$.
///
/// # Arguments
/// - `v`: Order as a non-negative real number
/// - `x`: Real argument
///
/// # Returns
/// - `dv`: Values $D_{v_0 + k}(x)$
/// - `dp`: Derivatives $D_{v_0 + k}\'(x)$
///
/// # Panics
/// - Panics if `v` is negative (where SciPy returns other orders) or NaN
/// - Panics if `v` is too large to convert to `c_int`
///
/// # See also
/// - [`pbdv`]: $D_v(x)$ at a single order
/// - [`pbvv_seq`]: $V_v(x)$ for a sequence of orders
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/12.2.E5>.
#[must_use]
pub fn pbdv_seq(v: f64, x: f64) -> (Vec<f64>, Vec<f64>) {
    let orders @ (v0, n) = seq_orders(v);
    let ca = |w| (1.0, w);
    let recur = |y| pb_recur(orders, y, |w, next| pb_seeds(w, next, |v| pbdv(v, y).0), ca, 0.0);
    // D_{w+1} = x D_w - w D_{w-1} (DLMF 12.8.1) is stable upwards for x >= 0, and for -4 <= x < 0
    // only unstable for the orders below x^2 / 4 <= 4
    let ys = || {
        if x >= -4.0 {
            return recur(x);
        }
        // D_w(x) = cos(π w) D_w(-x) - sin(π w) Ubar_w(-x) (DLMF 12.2.15, 12.2.21), like in
        // `pbdv_reflect`
        let d = recur(-x)?;
        if v0 == 0.0 {
            Some(pb_reflect(v0, (1.0, 0.0), d, |_| 0.0))
        } else {
            let (ub, _, eb) = pbdv_ubar(v0, (n + 1).max(20), -x);
            Some(pb_reflect(v0, (1.0, -1.0), d, |k| mul_exp(ub[k], eb)))
        }
    };
    // For n >= 20, w + ceil(20 - w) is exactly v0 + 20 for each w < 20.
    let share = n >= 20 && v0 != 0.0 && x < -4.0 && x.is_finite();
    let mut ubar = None;
    let scalar = |w: f64| {
        if share && (2.0..20.0).contains(&w) {
            // Unlike in xsf, use one Ubar sweep for the low-order scalar fallback.
            let (ub, ea, eb) = ubar.get_or_insert_with(|| pbdv_ubar(v0, 20, -x));
            let k = w as usize;
            return pbdv_reflect_from_ubar(
                w,
                -x,
                (cospi(w), sinpi(w)),
                (ub[k], ub[k + 1]),
                (*ea, *eb),
            );
        }
        pbdv(w, x)
    };
    pb_seq(orders, x, scalar, ca, ys, |scalar| {
        if x >= 0.0 || v0 == 0.0 {
            pb_scaled_d(orders, x)
        } else {
            pb_scaled_backward::<true>(orders, x, scalar)
        }
    })
}

/// Parabolic cylinder functions $V_v(x)$ and their derivatives for a sequence of orders
///
/// Corresponds to [`scipy.special.pbvv_seq`][scipy]. Unlike in SciPy, which can lose all accuracy
/// for $|x| > 7.5$ (scipy/xsf#374), this is about as accurate as [`pbvv`].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.pbvv_seq.html
///
/// # Definition
///
/// $$
/// V_{v_0 + k}(x) \qquad (k = 0, \dots, n),
/// $$
///
/// the values of [`pbvv`] at the orders $v_0 + k$, with $v_0 = v - \lfloor v\rfloor$ and $n =
/// \max(\lfloor v\rfloor, 1)$ [^DLMF].
///
/// - Like in SciPy, both vectors also contain $V_{v+1}(x)$ if $v < 1$.
///
/// # Arguments
/// - `v`: Order as a non-negative real number
/// - `x`: Real argument
///
/// # Returns
/// - `vv`: Values $V_{v_0 + k}(x)$
/// - `vp`: Derivatives $V_{v_0 + k}\'(x)$
///
/// # Panics
/// - Panics if `v` is negative (where SciPy returns other orders) or NaN
/// - Panics if `v` is too large to convert to `c_int`
///
/// # See also
/// - [`pbvv`]: $V_v(x)$ at a single order
/// - [`pbdv_seq`]: $D_v(x)$ for a sequence of orders
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/12.2.E5> and
///   <https://dlmf.nist.gov/12.2.E15>.
#[must_use]
pub fn pbvv_seq(v: f64, x: f64) -> (Vec<f64>, Vec<f64>) {
    let orders @ (v0, n) = seq_orders(v);
    let ca = |w| (w + 1.0, 1.0);
    // (w + 1) V_{w+1} = x V_w - V_{w-1} is only stable for x >= 0, away from w = x^2 / 4
    let y = x.abs();
    let ys = || {
        let vy = pb_recur(orders, y, |w, next| pbvv_seeds(w, next, y), ca, 0.25 * y * y)?;
        if x < 0.0 {
            // V_w(x) = -sin(π w) D_w(-x) / Γ(w + 1) - cos(π w) V_w(-x) (DLMF 12.2.16), with
            // D_w(-x) / Γ(w + 1) by the recurrence of V_w, since D_w(-x) can overflow
            let e = pb_recur(orders, y, |w, next| pbdv_seeds(w, next, y), ca, 0.0)?;
            Some(pb_reflect(v0, (-1.0, -1.0), vy, |k| e[k]))
        } else {
            Some(vy)
        }
    };
    // For n >= 20, w + ceil(20 - w) is exactly v0 + 20 for each w < 20.
    let share = n >= 20 && y > 10.0;
    let mut ubar = None;
    let scalar = |w: f64| {
        if share && w < 20.0 {
            // Unlike in xsf, use one Ubar sweep for the low-order scalar fallback.
            let z = y.min(100.0);
            let k = w as usize;
            let mut ubar_pair = || {
                let (ub, _, eb) = ubar.get_or_insert_with(|| pbdv_ubar(v0, 20, z));
                ((ub[k], ub[k + 1]), *eb)
            };
            if x > 0.0 {
                let (u, eb) = ubar_pair();
                return pbvv_from_ubar(w, z, u, eb);
            }
            let (c, s) = (cospi(w), sinpi(w) * rgamma(w + 1.0));
            return pbvv_reflect(w, y, (c, s), |c| {
                let (u, eb) = ubar_pair();
                pbvv_weighted_from_ubar(w, z, u, eb, c)
            });
        }
        pbvv(w, x)
    };
    pb_seq(orders, x, scalar, ca, ys, |scalar| pb_scaled_backward::<false>(orders, x, scalar))
}

/// Parabolic cylinder functions $D_n(z)$ and their derivatives for the orders $0, \ldots, n$
///
/// Corresponds to [`scipy.special.pbdn_seq`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.pbdn_seq.html
///
/// # Definition
///
/// $$
/// D_k(z) = U(-k - \tfrac{1}{2}, z) \qquad (k = 0, \dots, n),
/// $$
///
/// or $k = 0, -1, \dots, n$ if $n < 0$, the parabolic cylinder function of integer order $k$
/// [^DLMF].
///
/// - Like in SciPy, both vectors also contain $D_1(z)$ if $n = 0$.
/// - Unlike in SciPy, the results are also correct for non-real $z$, and both vectors have length
///   $|n| + 1$ if $n < 0$, where SciPy returns $D_1(z)$ in place of $D_{-1}(z)$ for $n = -1$, and 3
///   values for $n < -1$.
///
/// # Arguments
/// - `n`: Integer order
/// - `z`: Complex argument
///
/// # Returns
/// - `dv`: Values $D_k(z)$
/// - `dp`: Derivatives $D_k\'(z)$
///
/// # Panics
/// - Panics if $n \le -2^{31} + 100$
///
/// # See also
/// - [`pbdv_seq`]: $D_v(x)$ for a sequence of real orders and real $x$
/// - [`pbdv`]: $D_v(x)$ at a single real order
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/12.2.E5>.
#[must_use]
pub fn pbdn_seq(n: i32, z: Complex64) -> (Vec<Complex64>, Vec<Complex64>) {
    // Uses a translation of `xsf::specfun::cpbdn`.
    //
    // `cpbdn` computes `100 + abs(n)` as an `int`
    assert!(n > i32::MIN + 100, "n is too small");
    // like in SciPy, at least D_0 and D_1 if n >= 0
    let m = if n < 0 { n } else { n.max(1) };
    let mut cpb = vec![C64::ZERO; m.unsigned_abs() as usize + 2];
    let mut cpd = cpb.clone();
    cpbdn(m, z.into(), &mut cpb, &mut cpd);

    let len = n.unsigned_abs().max(1) as usize + 1;
    let to_vec = |c: Vec<C64>| c[..len].iter().map(|&w| w.into()).collect();
    (to_vec(cpb), to_vec(cpd))
}
