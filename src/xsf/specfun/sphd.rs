//! Spheroidal wave functions, translated into pure Rust from `xsf/specfun/specfun.h`
//! (scipy/xsf@370171f).

use core::f64::consts::{E, FRAC_PI_2};

use num_complex::Complex64;

use super::{SPECFUN_INF, SPHJ_TINY, Status, lpmns, lqmns, sphj, sphy, try_zeroed};
use crate::utils::{neg_one_pow, pow2};
use crate::xsf::c64::C64;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::tools::int_x86;

pub(crate) fn aswfa(
    x: f64,
    m: i32,
    n: i32,
    c: f64,
    kd: i32,
    cv: f64,
    s1f: &mut f64,
    s1d: &mut f64,
) -> Status {
    // ===========================================================
    // Purpose: Compute the prolate and oblate spheroidal angular
    //          functions of the first kind and their derivatives
    // Input :  m  --- Mode parameter,  m = 0,1,2,...
    //          n  --- Mode parameter,  n = m,m+1,...
    //          c  --- Spheroidal parameter
    //          x  --- Argument of angular function, |x| < 1.0
    //          KD --- Function code
    //                 KD=1 for prolate;  KD=-1 for oblate
    //          cv --- Characteristic value
    // Output:  S1F --- Angular function of the first kind
    //          S1D --- Derivative of the angular function of
    //                  the first kind
    // Return value:
    //          Status::OK
    //              Normal return.
    //          Status::NoMemory
    //              An internal memory allocation failed.
    //
    // Routine called:
    //          SDMN for computing expansion coefficients df
    //          SCKB for computing expansion coefficients ck
    // ===========================================================

    const N: i32 = 200;
    let Some(mut df) = try_zeroed(N as usize) else {
        return Status::NoMemory;
    };
    let eps = 1e-14;
    let x0 = x;
    let x = x.abs();
    let ip = i32::from((n - m) % 2 != 0);
    let nm = 40 + (f64::from((n - m) / 2) + c) as i32;
    let nm2 = nm / 2 - 2;
    // Unlike in xsf, expand directly up to cv = kd c^2 x^2 (DLMF 30.2.1). For c < 1e-10, sdmn
    // ignores cv.
    let can_expand = m < N && c >= 1e-10;
    let oblate_expand = can_expand && kd == -1 && cv < 0.0;
    let status = sdmn(m, n, c, cv, kd, &mut df, oblate_expand);
    if status == Status::NoMemory {
        return Status::NoMemory;
    }
    // Unlike in xsf, keep the digits of 1 - x next to x = 1.
    let x1 = (1.0 - x) * (1.0 + x);
    // Unlike in xsf, sum phase-free Ferrers functions (DLMF 30.8.1). For m < N the degree is < 3N.
    let last = (0..N).rfind(|&k| df[k as usize] != 0.0).unwrap_or(0);
    let sum = |df: &[f64], t| {
        let mut pm = [0.0; 3 * N as usize];
        let mut pd = [0.0; 3 * N as usize];
        let degree = |k| m + ip + 2 * k;
        lpmns(m, degree(last), t, &mut pm, &mut pd);
        (0..=last).fold((0.0, 0.0, 0.0, 0.0), |(f, d, af, ad), k| {
            let (a, l) = (df[k as usize], degree(k) as usize);
            let (v, dv) = (a * pm[l], a * pd[l]);
            (f + v, d + dv, af + v.abs(), ad + dv.abs())
        })
    };
    if oblate_expand {
        let t = x.min((-cv).sqrt() / c).copysign(x0);
        let series = aswfa_series(m, n, c, cv, kd, t, nm, eps, None);
        if let Some((f, d)) = series
            && t == x0
        {
            // Keep the parity zero positive at the origin.
            *s1f = f + 0.0;
            *s1d = d + 0.0;
            return Status::Ok;
        }
        // Unlike in xsf, match at cv + c^2 t^2 = 0 to avoid cancellation at the origin.
        let scale = series.map_or(f64::NAN, |(f, _)| f / sum(&df, t).0);
        // If the sum at zero cancelled completely, `df` has no other normalization.
        if scale.is_normal() || status == Status::Other {
            for a in &mut df[..=last as usize] {
                *a *= scale;
            }
        }
    }
    // DLMF 14.10.5 divides by x1. Compare EPSILON / x1 per term with the series tolerance, then
    // with its estimated roundoff if larger. Also compare near the endpoint if the linear term
    // cancels the constant (DLMF 30.2.1).
    let l = f64::from(m) + f64::from(ip);
    let cancels = (cv - f64::from(kd) * c * c - l * (l + 1.0)) * x1 >= 4.0 * (f64::from(m) + 1.0);
    let ferrers = (m < N && (x1 >= f64::EPSILON / eps || cancels))
        .then(|| sum(&df, x0))
        .filter(|&(_, _, af, ad)| af.is_finite() && ad.is_finite() && af + ad > 0.0);
    let fits = |(f, d, af, ad): (f64, f64, f64, f64), b, db| {
        let tol = eps * x1 / f64::EPSILON;
        af <= (tol * f.abs()).max(x1 * b) && ad <= (tol * d.abs()).max(x1 * db)
    };
    if let Some((f, d, ..)) = ferrers.filter(|&s| fits(s, 0.0, 0.0)) {
        (*s1f, *s1d) = (f, d);
        return Status::Ok;
    }
    // Both outputs share the prolate normalization. Allow the smaller Ferrers loss over nm steps.
    let tol = ferrers.map_or(eps, |(f, d, af, ad)| {
        eps.max(f64::EPSILON * (af / f.abs()).min(ad / d.abs()) / f64::from(nm))
    });
    let series = |join| aswfa_series(m, n, c, cv, kd, x0, nm, tol, join);
    // Unlike in xsf, if normalization at zero cancels, match the Ferrers sum at cv = c^2 t^2 (DLMF
    // 30.2.1, 30.8.1).
    let matched = || {
        let t = cv.sqrt() / c;
        let (f, _, af, _) = sum(&df, t);
        if f.is_normal() && af * f64::EPSILON <= eps * f.abs() {
            series(Some((t, f)))
        } else {
            None
        }
    };
    if can_expand
        && kd == 1
        && cv < (c * x).powi(2)
        && let Some(pair) = series(None).or_else(matched)
    {
        (*s1f, *s1d) = pair;
        return Status::Ok;
    }
    // Unlike in xsf, keep ck on the stack.
    let mut ck = [0.0; N as usize];
    let mut abs_ck = [0.0; N as usize];
    sckb(m, n, c, &df, &mut ck, Some(&mut abs_ck));
    let a0 = if (m == 0) && (x1 == 0.0) {
        1.0
    } else {
        x1.powf(0.5 * f64::from(m))
    };
    let scale = a0 * x.powf(f64::from(ip));
    let mut su1 = ck[0];
    let mut b = abs_ck[0];
    // NOTE: ck has 200 elements, so ck[k] (here and in the su2 loop below) is out of bounds (UB in
    // C++) if nm2 >= 200, i.e. if (n - m) / 2 + c >= 364 (only if the loop doesn't break before
    // that); but sdmn and sckb already go out of bounds for much smaller c (see there).
    for k in 1..=nm2 {
        let power = x1.powf(f64::from(k));
        let r = ck[k as usize] * power;
        b += abs_ck[k as usize] * power;
        su1 += r;
        if (k >= 10) && ((r / su1).abs() < eps) {
            break;
        }
    }
    *s1f = scale * su1;
    if x == 1.0 {
        if m == 0 {
            *s1d = f64::from(ip) * ck[0] - 2.0 * ck[1];
        } else if m == 1 {
            *s1d = -1e100;
        } else if m == 2 {
            *s1d = -2.0 * ck[0];
        } else if m >= 3 {
            *s1d = 0.0;
        }
    } else {
        let d0 = f64::from(ip) - f64::from(m) / x1 * x.powf(f64::from(ip) + 1.0);
        let d1 = -2.0 * a0 * x.powf(f64::from(ip) + 1.0);
        let mut su2 = ck[1];
        let mut db = abs_ck[1];
        for k in 2..=nm2 {
            let power = x1.powf(f64::from(k) - 1.0);
            let r = f64::from(k) * ck[k as usize] * power;
            db += f64::from(k) * abs_ck[k as usize] * power;
            su2 += r;
            if (k >= 10) && ((r / su2).abs() < eps) {
                break;
            }
        }
        *s1d = d0 * a0 * su1 + d1 * su2;
        if let Some((f, d, ..)) = ferrers.filter(|&s| {
            !s1f.is_finite()
                || !s1d.is_finite()
                || fits(s, scale * b, d0.abs() * a0 * b + d1.abs() * db)
        }) {
            (*s1f, *s1d) = (f, d);
            return Status::Ok;
        }
    }
    if (x0 < 0.0) && (ip == 0) {
        *s1d = -*s1d;
    }
    if (x0 < 0.0) && (ip == 1) {
        *s1f = -*s1f;
    }
    // x = x0;  (dead store in C++)
    Status::Ok
}

/// g = S / (1 - x^2)^(m/2) and its derivative from the prolate power series in 1 - x^2 with
/// constant term 1.
fn prolate_endpoint_series(m: i32, n: i32, c: f64, cv: f64, x: f64) -> (f64, f64) {
    let p = (n - m) % 2;
    let z = (1.0 - x) * (1.0 + x);
    let lambda = cv - c * c;
    let (mut prev, mut term) = (0.0_f64, 1.0_f64);
    let (mut sum, mut deriv) = (1.0, 0.0);
    // Equate powers in S = (1-x^2)^(m/2) x^p sum a_k z^k (DLMF 30.2.1). The callers have |z| <=
    // 1/2, so the late terms at least halve.
    for k in 1..=f64::MANTISSA_DIGITS.cast_signed() + (n - m) / 2 + c as i32 {
        let l = f64::from(m + p + 2 * k - 2);
        let next = (l * (l + 1.0) - lambda) * z * term - (c * z).powi(2) * prev;
        (prev, term) = (term, next / (4.0 * f64::from(k) * f64::from(k + m)));
        sum += term;
        deriv += f64::from(k) * term / z;
        if f64::from(k) * prev.abs().max(term.abs()) <= f64::EPSILON * sum.abs() {
            break;
        }
    }
    let v = x.powi(p);
    let dg = f64::from(p) * sum - 2.0 * x * v * deriv;
    (v * sum, dg)
}

/// Power series from the regular endpoint (prolate) or the origin (oblate).
///
/// `join = Some((t, S(t)))` normalizes the prolate series to match S at t instead of at zero.
fn aswfa_series(
    m: i32,
    n: i32,
    c: f64,
    cv: f64,
    kd: i32,
    x: f64,
    nm: i32,
    eps: f64,
    join: Option<(f64, f64)>,
) -> Option<(f64, f64)> {
    let ip = (n - m) % 2;
    let x1 = (1.0 - x) * (1.0 + x);
    let prolate = kd == 1;
    let z = if prolate { x1 } else { x * x };
    // Equate powers in S = (1-x^2)^(m/2) x^ip sum a_k z^k (DLMF 30.2.1). With a_0 = 1, only the
    // prolate series needs a sum at the normalization point.
    let c2 = c * c;
    let lambda = if prolate { cv - c2 } else { cv };
    let (mut prev, mut a) = (0.0, 1.0);
    let (mut sum, mut deriv, mut power) = (1.0, 0.0, 1.0);
    // Use the same 1 - t^2 as lpmns so its factor (1 - t^2)^(m/2) cancels even near t = 1.
    let z0 = join.map_or(1.0, |(t, _)| (1.0 - t) * (1.0 + t));
    let (mut norm, mut abs_norm, mut weight) = (1.0, 1.0, 1.0);
    for k in 1..=nm {
        let j = 2 * k + ip;
        let l = f64::from(m + j - 2);
        let den = if prolate {
            4 * k * (k + m)
        } else {
            j * (j - 1)
        };
        (prev, a) = (a, ((l * (l + 1.0) - lambda) * a - c2 * prev) / f64::from(den));
        deriv += f64::from(k) * a * power;
        power *= z;
        sum += a * power;
        if prolate {
            weight *= z0;
            let term = a * weight;
            norm += term;
            abs_norm += term.abs();
        }
    }
    let value = if let Some((t, f)) = join {
        f / (t.powi(ip) * z0.powf(0.5 * f64::from(m)))
    } else {
        // The value or slope at zero is that of the phase-free Ferrers function (DLMF 14.5.1-2).
        let origin = (1..n + m + ip).step_by(2).map(f64::from).product::<f64>()
            / (2..=n - m).step_by(2).map(f64::from).product::<f64>();
        neg_one_pow((n - m) / 2) * origin
    };
    let scale = value / norm * x1.powf(0.5 * f64::from(m));
    let v = x.powi(ip);
    let f = scale * v * sum;
    let d = scale
        * (f64::from(ip) * sum - x * v * (f64::from(m) / x1 * sum + 2.0 * f64::from(kd) * deriv));
    (abs_norm * f64::EPSILON <= eps * norm.abs() && f.is_finite() && d.is_finite())
        .then_some((f, d))
}

fn cbk(m: i32, n: i32, c: f64, cv: f64, qt: f64, ck: &[f64], bk: &mut [f64]) -> Status {
    // ==========================================================
    // Return value:
    //          Status::OK
    //              Normal return.
    //          Status::NoMemory
    //              An internal memory allocation failed.
    // ==========================================================

    let eps = 1.0e-14;

    let ip = i32::from((n - m) % 2 != 0);
    let nm = 25 + (0.5 * f64::from(n - m) + c) as i32;

    let u = try_zeroed(200);
    let v = try_zeroed(200);
    let w = try_zeroed(200);
    let (Some(mut u), Some(mut v), Some(mut w)) = (u, v, w) else {
        return Status::NoMemory;
    };

    // NOTE: u, v, w (and, in the caller rmn2so, ck and bk) have 200 elements. With
    // nm = 25 + (int)(0.5 * (n - m) + c), the accesses below are out of bounds (UB in C++) if
    // nm >= 200 (ck[i] with i <= nm; only if the inner loop doesn't break before), nm >= 202
    // (u[j] with j <= nm - 2, w[j - 1] with j <= nm - 1), or nm >= 203 (v[j - 1], bk[k] with
    // k <= nm - 3), i.e. for 0.5 * (n - m) + c >= 175.
    u[0] = 0.0;
    let n2 = nm - 2;

    for j in 1..=n2 {
        u[j as usize] = c * c;
    }
    for j in 1..=n2 {
        v[(j - 1) as usize] = (2.0 * f64::from(j) - 1.0 - f64::from(ip))
            * (2.0 * f64::from(j - m) - f64::from(ip))
            + f64::from(m) * (f64::from(m) - 1.0)
            - cv;
    }
    for j in 1..nm {
        w[(j - 1) as usize] =
            (2.0 * f64::from(j) - f64::from(ip)) * (2.0 * f64::from(j) + 1.0 - f64::from(ip));
    }

    if ip == 0 {
        let mut sw = 0.0;
        for k in 0..n2 {
            let mut s1 = 0.0;
            let i1 = k - m + 1;

            for i in i1..=nm {
                if i < 0 {
                    continue;
                }
                let mut r1 = 1.0;
                for j in 1..=k {
                    r1 = r1 * f64::from(i + m - j) / (1.0 * f64::from(j));
                }
                s1 += ck[i as usize] * (2.0 * f64::from(i) + f64::from(m)) * r1;
                if (s1 - sw).abs() < s1.abs() * eps {
                    break;
                }
                sw = s1;
            }
            bk[k as usize] = qt * s1;
        }
    } else if ip == 1 {
        let mut sw = 0.0;
        for k in 0..n2 {
            let mut s1 = 0.0;
            let i1 = k - m + 1;

            for i in i1..=nm {
                if i < 0 {
                    continue;
                }
                let mut r1 = 1.0;
                for j in 1..=k {
                    r1 = r1 * f64::from(i + m - j) / (1.0 * f64::from(j));
                }
                if i > 0 {
                    s1 += ck[(i - 1) as usize] * (2.0 * f64::from(i) + f64::from(m) - 1.0) * r1;
                }
                s1 -= ck[i as usize] * (2.0 * f64::from(i) + f64::from(m)) * r1;

                if (s1 - sw).abs() < s1.abs() * eps {
                    break;
                }
                sw = s1;
            }
            bk[k as usize] = qt * s1;
        }
    }

    w[0] /= v[0];
    bk[0] /= v[0];

    for k in 2..=n2 {
        let t = v[(k - 1) as usize] - w[(k - 2) as usize] * u[(k - 1) as usize];
        w[(k - 1) as usize] /= t;
        bk[(k - 1) as usize] =
            (bk[(k - 1) as usize] - bk[(k - 2) as usize] * u[(k - 1) as usize]) / t;
    }

    for k in (1..n2).rev() {
        bk[(k - 1) as usize] -= w[(k - 1) as usize] * bk[k as usize];
    }
    Status::Ok
}

fn gmn(m: i32, n: i32, c: f64, x: f64, bk: &[f64], gf: &mut f64, gd: &mut f64) {
    // ===========================================================
    // Purpose: Compute gmn(-ic,ix) and its derivative for oblate
    //          radial functions with a small argument
    // ===========================================================

    let eps = 1.0e-14;
    let ip = i32::from((n - m) % 2 != 0);
    let nm = 25 + (0.5 * f64::from(n - m) + c) as i32;
    let xm = (1.0 + x * x).powf(-0.5 * f64::from(m));
    let mut gf0 = 0.0;
    let mut gw = 0.0;

    // NOTE: bk has 200 elements in the caller (rmn2so), so bk[k - 1] is out of bounds (UB in C++)
    // if nm > 200, i.e. 0.5 * (n - m) + c >= 176 (only if the loops don't break before that).
    for k in 1..=nm {
        gf0 += bk[(k - 1) as usize] * x.powf(2.0 * f64::from(k) - 2.0);
        if (((gf0 - gw) / gf0).abs() < eps) && (k >= 10) {
            break;
        }
        gw = gf0;
    }

    *gf = xm * gf0 * x.powf(f64::from(1 - ip));
    let gd1 = f64::from(-m) * x / (1.0 + x * x) * (*gf);
    let mut gd0 = 0.0;

    // NOTE: gw is not reset here, so the first convergence check compares against gf0
    for k in 1..nm {
        if ip == 0 {
            gd0 += (2.0 * f64::from(k) - 1.0)
                * bk[(k - 1) as usize]
                * x.powf(2.0 * f64::from(k) - 2.0);
        } else {
            gd0 += 2.0 * f64::from(k) * bk[k as usize] * x.powf(2.0 * f64::from(k) - 1.0);
        }
        if (((gd0 - gw) / gd0).abs() < eps) && (k >= 10) {
            break;
        }
        gw = gd0;
    }
    *gd = gd1 + xm * gd0;
}

fn kmn(
    m: i32,
    n: i32,
    c: f64,
    cv: f64,
    kd: i32,
    df: &[f64],
    dn: &mut [f64],
    ck1: &mut f64,
    ck2: &mut f64,
) -> Status {
    // ===================================================
    // Purpose: Compute the expansion coefficients of the
    //          prolate and oblate spheroidal functions
    //          and joining factors
    //
    // Return value:
    //          Status::OK
    //              Normal return.
    //          Status::NoMemory
    //              An internal memory allocation failed.
    //          Status::Other (unlike in xsf)
    //              Estimated loss of precision in the prolate joining factor.
    // ===================================================

    // NOTE: out-of-bounds indexing (C++ UB; panics in Rust), where
    // nm = 25 + (int)(0.5 * (n - m) + c) and nn = nm + m:
    // - `dn[0..nn]` is written, but rmn2so allocates `dn` with 200 elements, e.g.
    //   oblate_radial2_nocv(180, 180, 0.5, 0.1) (nn = 205, confirmed with ASan).
    // - `df[k - 1]` is read for k up to nm (unless the sum converges earlier), which overflows the
    //   200-element `df` of rswfo if nm > 200; sdmn has already overflowed `df` in that case.
    //
    // NOTE: `rk[nn - 1]` is never written (the second loop only writes rk[m + 1..=nn - 2]) but is
    // read in the `dn` loop, so `dn[nn - 1]` is computed from uninitialized memory in C++ (here it
    // is 0 * dn[nn - 2], i.e. +-0, or NaN if dn[nn - 2] is +-inf/NaN). kmn itself never reads
    // `dn[nn - 1]` (only dn[m - 1]), but rmn2sp may read it in its `su2` / `sd2` loops. The
    // Fortran original has the same bug (RK(NN) is read but never set).
    let nm: i32 = 25 + (0.5 * f64::from(n - m) + c) as i32;
    let nn: i32 = nm + m;
    let u = try_zeroed((nn + 4) as usize);
    let v = try_zeroed((nn + 4) as usize);
    let w = try_zeroed((nn + 4) as usize);
    let tp = try_zeroed((nn + 4) as usize);
    let rk = try_zeroed((nn + 4) as usize);
    let (Some(mut u), Some(mut v), Some(mut w), Some(mut tp), Some(mut rk)) = (u, v, w, tp, rk)
    else {
        return Status::NoMemory;
    };

    let eps = 1.0e-14;

    let cs = c * c * f64::from(kd);
    *ck1 = 0.0;
    *ck2 = 0.0;

    let ip: i32 = i32::from((n - m) % 2 != 0);

    for i in 1..=nn + 3 {
        let k: i32 = if ip == 0 { -2 * (i - 1) } else { -(2 * i - 3) };
        let gk0 = 2.0 * f64::from(m) + f64::from(k);
        let gk1 = f64::from(m + k) * (f64::from(m + k) + 1.0);
        let gk2 = 2.0 * f64::from(m + k) - 1.0;
        let gk3 = 2.0 * f64::from(m + k) + 3.0;

        u[(i - 1) as usize] = gk0 * (gk0 - 1.0) * cs / (gk2 * (gk2 + 2.0));
        v[(i - 1) as usize] = gk1 - cv + (2.0 * (gk1 - f64::from(m * m)) - 1.0) * cs / (gk2 * gk3);
        w[(i - 1) as usize] =
            (f64::from(k) + 1.0) * (f64::from(k) + 2.0) * cs / ((gk2 + 2.0) * gk3);
    }

    // Unlike in xsf, evaluate the continued fraction for the recurrence (DLMF 30.8.4) once and
    // estimate the relative error in the product of ratios.
    //
    // To first order, t = v - b inherits |b/t| times the previous denominator's relative error. It
    // counts one rounding of v but omits the errors in forming v, w*u/t, the subtraction, the ratio
    // divisions and the product.
    let mut t = 1.0; // u[m] = 0
    let mut denominator_error = 0.0;
    let mut product_error = 0.0;
    for k in (1..=m as usize).rev() {
        let b = w[k + 1] * u[k] / t;
        t = v[k] - b;
        denominator_error = (f64::EPSILON * v[k].abs() + b.abs() * denominator_error) / t.abs();
        product_error += denominator_error;
        rk[k - 1] = -u[k - 1] / t;
    }

    let mut r = 1.0;
    for k in 1..=m {
        r *= rk[(k - 1) as usize];
        dn[(k - 1) as usize] = df[0] * r;
    }

    tp[(nn - 1) as usize] = v[nn as usize];

    for k in (m + 1..nn).rev() {
        tp[(k - 1) as usize] = v[k as usize] - w[(k + 1) as usize] * u[k as usize] / tp[k as usize];

        if k > m + 1 {
            rk[(k - 1) as usize] = -u[(k - 1) as usize] / tp[(k - 1) as usize];
        }
    }

    let dnp = if m == 0 { df[0] } else { dn[(m - 1) as usize] };
    dn[m as usize] = neg_one_pow(ip) * dnp * cs
        / ((2.0 * f64::from(m) - 1.0)
            * (2.0 * f64::from(m) + 1.0 - 4.0 * f64::from(ip))
            * tp[m as usize]);

    for k in m + 2..=nn {
        dn[(k - 1) as usize] = rk[(k - 1) as usize] * dn[(k - 2) as usize];
    }

    let mut r1 = 1.0;
    for j in 1..=(n + m + ip) / 2 {
        r1 *= f64::from(j) + 0.5 * f64::from(n + m + ip);
    }
    r = 1.0;
    for j in 1..=2 * m + ip {
        r *= f64::from(j);
    }
    let mut su0 = r * df[0];
    let mut sw = [0.0; 2];

    for k in 2..=nm {
        r = r * (f64::from(m + k) - 1.0) * (f64::from(m + k + ip) - 1.5)
            / (f64::from(k) - 1.0)
            / (f64::from(k + ip) - 1.5);
        let term = r * df[(k - 1) as usize];
        if overflows_late(term, su0, sw) {
            break;
        }
        su0 += term;
        if k > (n - m) / 2 && last_terms(su0, sw) < su0.abs() * eps {
            break;
        }
        sw = [sw[1], su0];
    }

    if kd != 1 {
        let mut r2 = 1.0;

        for j in 1..=m {
            r2 = 2.0 * c * r2 * f64::from(j);
        }

        let mut r3 = 1.0;

        for j in 1..=(n - m - ip) / 2 {
            r3 *= f64::from(j);
        }

        let sa0 = (2.0 * f64::from(m + ip) + 1.0) * r1
            / (f64::from(n).exp2() * c.powf(f64::from(ip)) * r2 * r3 * df[0]);
        *ck1 = sa0 * su0;

        if kd == -1 {
            return Status::Ok;
        }
    }

    let mut r4 = 1.0;
    for j in 1..=(n - m - ip) / 2 {
        r4 *= 4.0 * f64::from(j);
    }
    let mut r5 = 1.0;
    for j in 1..=m {
        r5 = r5 * f64::from(j + m) / c;
    }

    let g0 = if m == 0 { df[0] } else { dn[(m - 1) as usize] };

    let sb0 = (f64::from(ip) + 1.0) * c.powf(f64::from(ip + 1))
        / (2.0 * f64::from(ip) * (f64::from(m) - 2.0) + 1.0)
        / (2.0 * f64::from(m) - 1.0);
    *ck2 = neg_one_pow(ip) * sb0 * r4 * r5 * g0 / r1 * su0;

    // Unlike in xsf, flag a loss exceeding the continuation tolerance.
    if product_error > R2_CONTINUE_TOL {
        Status::Other
    } else {
        Status::Ok
    }
}

fn qstar(
    m: i32,
    n: i32,
    c: f64,
    ck1: f64,
    ck: &[f64],
    qs: &mut f64,
    qt: &mut f64,
    scale: &mut f64,
) -> Status {
    // ==========================================================
    // Return value:
    //          Status::OK
    //              Normal return.
    //          Status::NoMemory
    //              An internal memory allocation failed.
    // ==========================================================

    let Some(mut ap) = try_zeroed(200) else {
        return Status::NoMemory;
    };
    let ip = i32::from((n - m) != 2 * ((n - m) / 2));
    let mut r = 1.0 / (ck[0] * ck[0]);
    ap[0] = r;

    // NOTE: ap and ck (in the caller rmn2so) have 200 elements, so ap[i] and ck[k] (k <= m) are
    // out of bounds (UB in C++) if m >= 200.
    for i in 1..=m {
        let mut s = 0.0;
        for l in 1..=i {
            let mut sk = 0.0;
            for k in 0..=l {
                sk += ck[k as usize] * ck[(l - k) as usize];
            }
            s += sk * ap[(i - l) as usize];
        }
        ap[i as usize] = -r * s;
    }
    let mut qs0 = ap[m as usize];

    for l in 1..=m {
        r = 1.0;
        for k in 1..=l {
            r = r
                * (2.0 * f64::from(k) + f64::from(ip))
                * (2.0 * f64::from(k) - 1.0 + f64::from(ip))
                / ((2.0 * f64::from(k)) * (2.0 * f64::from(k)));
        }
        qs0 += ap[(m - l) as usize] * r;
    }
    *qs = neg_one_pow(ip) * ck1 * (ck1 * qs0) / c;
    *qt = -2.0 / ck1 * (*qs);
    // Unlike in xsf, if qs is not finite (it overflows at small c, where the radial function
    // need not), it is divided by `scale = ck1`, by which the caller multiplies R1 instead.
    *scale = 1.0;
    if !qs.is_finite() {
        *qs = neg_one_pow(ip) * (ck1 * qs0) / c;
        *qt = -2.0 * (*qs);
        *scale = ck1;
    }
    Status::Ok
}

const HALF_PRECISION: f64 = pow2(-26); // sqrt(EPSILON)

/// Prolate radial function and derivative from the equatorial expansion, if its sums keep at least
/// the fraction `least_kept` of their terms.
fn rmn_equator(
    m: i32,
    n: i32,
    c: f64,
    x: f64,
    second: bool,
    least_kept: f64,
    df: &[f64],
) -> Option<(f64, f64)> {
    let p = (n - m) % 2;
    let nm = i32::try_from(df.len()).ok()?;
    let order = 2 * nm + m;
    let (mut sj, mut dj) = (try_zeroed(order as usize + 1)?, try_zeroed(order as usize + 1)?);
    // The Bessel functions oscillate in z, so keep its rounding error.
    let rho = (Dd::from(x) * x - 1.0).sqrt();
    let phase = rho * c;
    let (rho, z) = (rho.hi, phase.hi);
    if !(z >= SPHJ_TINY && z * HALF_PRECISION < 1.0) {
        return None;
    }
    let mut last = order;
    if second {
        // Unlike in xsf, seed R2 at the equator. The omitted-order bound below only holds for J.
        sphy(phase, order, &mut last, &mut sj, &mut dj);
        if last < order {
            return None;
        }
    } else {
        sphj(phase, order, &mut last, &mut sj, &mut dj);
    }

    let (mut w, mut norm, mut sum, mut deriv) = (1.0, 0.0, 0.0, 0.0);
    let (mut abs_norm, mut abs_sum, mut abs_deriv) = (0.0, 0.0, 0.0);
    let mut omitted = 0.0;
    for (k, &d) in (0..nm).zip(df) {
        let l = m + p + 2 * k;
        let t = w * d;
        w *= f64::from(l + m + 1 + p) / f64::from(l - m + 2 - p);

        // Higher modes can cancel even at the equator (DLMF 30.8.1).
        norm += t * neg_one_pow(k);
        abs_norm += t.abs();
        if l >= last {
            omitted += t.abs();
            continue;
        }
        let j = sj[l as usize];
        let j1 = sj[l as usize + 1];
        // Differentiate j_l or y_l (DLMF 10.51.2) together with ρ^(-p).
        let slope = f64::from(l - p) / z * j;
        sum += t * j;
        deriv += t * (slope - j1);
        abs_sum += (t * j).abs();
        abs_deriv += (t * slope).abs() + (t * j1).abs();
    }

    let slope_scale = c * x / rho;
    let parity = f64::from(p) * sum / x;
    let derivative = slope_scale * deriv + parity;
    // Use one joint amplitude even near a zero, dividing out c from the derivative.
    let amplitude = sum.abs().max(derivative.abs() / c);
    let abs_amplitude = abs_sum.max((slope_scale * abs_deriv + parity.abs()) / c);
    if omitted != 0.0 {
        // |j_l(z)| <= (e*z/(2l))^l. When decreasing, this bounds both
        // j_l and j_(l+1) beyond the first omitted order.
        let first = last + i32::from((last - m - p) % 2 != 0);
        let ratio = E * z / (2.0 * f64::from(first));
        let scale = ((slope_scale * (f64::from(order) / z + 1.0) + 1.0 / x) / c).max(1.0);
        let tail = omitted * ratio.powi(first).max(f64::MIN_POSITIVE);
        if !(ratio < 1.0 && tail * scale <= f64::EPSILON * amplitude) {
            return None;
        }
    }

    let pref = neg_one_pow((n - m) / 2) * if p == 0 { 1.0 } else { x / rho } / norm;
    let (r, d) = (pref * sum, pref * derivative);
    let stable = least_kept * abs_norm <= norm.abs() && least_kept * abs_amplitude <= amplitude;
    (r.is_normal() && d.is_normal() && stable).then_some((r, d))
}

/// First weight of the Bessel sums, up to a factor that drops out: `(2m + ip)!`.
fn bessel_weight(m: i32, ip: i32, reg: f64, kd: i32) -> f64 {
    // Unlike in xsf, leave out the factorial of the prolate functions, since it can overflow.
    let last = if kd == 1 { 0 } else { 2 * m + ip };
    (1..=last).fold(reg, |r, j| r * f64::from(j))
}

/// Number of terms of the Bessel and Legendre sums, less than the length of `df`.
fn term_count(m: i32, n: i32, c: f64) -> i32 {
    // NOTE: `(int)c` is UB in C++ for NaN or |c| >= 2^31 (g++ on x86-64 gives INT_MIN, so the count
    // is negative and all sums are empty); `as i32` saturates (NaN -> 0, +inf -> i32::MAX, after
    // which the addition overflows).
    25 + (n - m) / 2 + c as i32
}

/// Size of the last two terms of a sum, from the partial sums before them.
// Unlike in xsf, a sum doesn't end at one negligible term, since its Bessel function or expansion
// coefficient can be next to a zero. The next term isn't then (DLMF 10.51.1, 30.8.4).
fn last_terms(sum: f64, before: [f64; 2]) -> f64 {
    (sum - before[0]).abs().max((sum - before[1]).abs())
}

/// Whether the factor of an expansion coefficient overflows after the last term that matters.
fn overflows_late(term: f64, sum: f64, before: [f64; 2]) -> bool {
    !term.is_finite() && (sum - before[0]).abs() < sum.abs() * 1.0e-14
}

/// Bessel series normalization and `|sum| / sum |term|`.
fn rmn_norm(m: i32, n: i32, nm: i32, df: &[f64], mut r: f64) -> (f64, f64) {
    let nm1 = (n - m) / 2;
    let ip = (n - m) % 2;
    let mut suc = r * df[0];
    let mut abs_sum = suc.abs();
    let mut sw = [0.0; 2];
    for k in 2..=nm {
        r = r * (f64::from(m + k) - 1.0) * (f64::from(m + k + ip) - 1.5)
            / (f64::from(k) - 1.0)
            / (f64::from(k + ip) - 1.5);
        let term = r * df[(k - 1) as usize];
        suc += term;
        abs_sum += term.abs();
        if k > nm1 && last_terms(suc, sw) < suc.abs() * R2_SERIES_EPS {
            break;
        }
        sw = [sw[1], suc];
    }
    (suc, suc.abs() / abs_sum)
}

/// Sensitivity to cv of the backward recurrence at the estimated sdmn match for even modes.
fn rmn_cv_sensitivity(m: f64, df: &[f64]) -> f64 {
    // Eliminating row i gives p[i-1] = d[i-1] - cv - a[i-1]*g[i]/p[i] (DLMF 30.8.3-4).
    // Differentiate using df[i]/df[i-1] = -g[i]/p[i] and stop where the coefficients stop growing
    // backward.
    let mut sensitivity = 1.0;
    for (i, pair) in df.windows(2).enumerate().rev() {
        if pair[1] == 0.0 {
            continue;
        }
        if pair[0].abs() <= pair[1].abs() {
            break;
        }
        let k = 2.0 * (i + 1) as f64;
        let l = m + k;
        let a_over_g =
            (l + m) * (l + m - 1.0) * (2.0 * l - 3.0) / (k * (k - 1.0) * (2.0 * l + 1.0));
        sensitivity = 1.0 + a_over_g * (pair[1] / pair[0]).powi(2) * sensitivity;
    }
    sensitivity
}

/// `1 - kd / x^2`
fn one_minus_inv_square(kd: i32, x: f64) -> f64 {
    // Unlike in xsf, keep the digits of x - 1 next to x = 1.
    if kd == 1 {
        (x - 1.0) / x * ((x + 1.0) / x)
    } else {
        1.0 + 1.0 / (x * x)
    }
}

fn rmn1(
    m: i32,
    n: i32,
    c: f64,
    x: f64,
    kd: i32,
    first_kind_only: bool,
    df: &[f64],
    r1f: &mut f64,
    r1d: &mut f64,
) -> Status {
    // =======================================================
    // Purpose: Compute prolate and oblate spheroidal radial
    //          functions of the first kind for given m, n,
    //          c and x
    //
    // Return value:
    //          Status::OK
    //              Normal return.
    //          Status::NoMemory
    //              An internal memory allocation failed.
    //          Status::Other (unlike in xsf)
    //              The Bessel sequence ends below order n, or a
    //              prolate sum loses digits.
    //
    // Routines called:
    //      (1) SCKB for computing expansion coefficients c2k
    //      (2) SPHJ for computing the spherical Bessel
    //          functions of the first kind
    // =======================================================

    let eps = 1.0e-14;

    let nm1 = (n - m) / 2;
    let ip = i32::from(n - m != 2 * nm1);
    let nm = term_count(m, n, c);
    let nm2 = 2 * nm + m;
    // Unlike in xsf, size the buffers by what sckb and sphj write.
    let (Some(mut ck), Some(mut dj), Some(mut sj)) =
        (try_zeroed(df.len()), try_zeroed(nm2 as usize + 1), try_zeroed(nm2 as usize + 1))
    else {
        return Status::NoMemory;
    };
    let reg = if m + nm > 80 { 1.0e-200 } else { 1.0 };
    let mut r0 = bessel_weight(m, ip, reg, kd);
    let mut r = r0;
    // NOTE: here and below, `df[k - 1]` for k <= nm is out of bounds if nm > df.len() (200 in
    // rswfo) and the sum hasn't converged yet; from rswfo, sdmn already indexes out of bounds
    // (df[nm] with an nm that is >= this nm) in that case.
    let (suc, norm_kept) = rmn_norm(m, n, nm, df, r);

    if x == 0.0 {
        sckb(m, n, c, df, &mut ck, None);

        let mut sum = 0.0;
        let mut sw1 = [0.0; 2];
        // NOTE: `ck[j - 1]` is out of bounds if nm > ck.len() (sckb, which writes ck[0..nm'] with
        // nm' >= nm for c >= 0, already does that first).
        for j in 1..=nm {
            sum += ck[(j - 1) as usize];
            if last_terms(sum, sw1) < sum.abs() * eps {
                break;
            }
            sw1 = [sw1[1], sum];
        }

        let mut r1 = 1.0;
        for j in 1..=(n + m + ip) / 2 {
            r1 *= f64::from(j) + 0.5 * f64::from(n + m + ip);
        }

        let mut r2 = 1.0;
        for j in 1..=m {
            r2 *= 2.0 * c * f64::from(j);
        }

        let mut r3 = 1.0;
        for j in 1..=(n - m - ip) / 2 {
            r3 *= f64::from(j);
        }
        let sa0 = (2.0 * f64::from(m + ip) + 1.0) * r1
            / (f64::from(n).exp2() * c.powf(f64::from(ip)) * r2 * r3);

        if ip == 0 {
            *r1f = sum / (sa0 * suc) * df[0] * reg;
            *r1d = 0.0;
        } else if ip == 1 {
            *r1f = 0.0;
            *r1d = sum / (sa0 * suc) * df[0] * reg;
        }
        return Status::Ok;
    }

    let cx = c * x;
    let mut last = nm2;
    // Unlike in xsf, recover missing Bessel orders when sphj truncates below the leading term
    // or uses its values at zero for nonzero cx.
    if cx > 0.0 && cx < SPHJ_TINY {
        last = -1;
    } else {
        sphj(Dd::from(c) * x, nm2, &mut last, &mut sj, &mut dj);
    }
    // Unlike in xsf, drop the orders without half the digits below where sphj truncates.
    if kd == 1 && last < nm2 {
        let end = sj[last.max(0) as usize].abs();
        last = (0..=last)
            .rfind(|&l| end <= HALF_PRECISION * sj[l as usize].abs())
            .unwrap_or(-1);
    }
    let even_oblate = kd == -1 && ip == 0 && m > 0 && cx > 0.0;
    let tiny = even_oblate && 1.0 + x * x == 1.0;
    // The difference m/x - m/(x*(1+x^2)) loses half the mantissa when x^2 < sqrt(EPSILON).
    let r2_cancels = even_oblate && !first_kind_only && x * x < HALF_PRECISION;
    // Unlike in xsf, recover missing orders for the termwise derivative in the R2 check.
    let needed = if r2_cancels { n + 3 } else { n };
    if tiny || (last < needed && cx > 0.0) {
        for l in last + 1..=nm2 {
            sj[l as usize] = crate::sph_bessel_j(i64::from(l), cx);
            if !tiny {
                dj[l as usize] = crate::sph_bessel_j_prime(i64::from(l), cx);
            }
            if sj[l as usize] == 0.0 {
                break;
            }
            last = l;
        }
    }
    let status = if last < n { Status::Other } else { Status::Ok };

    // Unlike in xsf, scale the prolate normalization by a power of 2 to about 1, so that the terms
    // don't underflow before R1 does.
    let unit = if kd == 1 {
        pow2(-suc.abs().log2().clamp(-1000.0, 1000.0) as i32)
    } else {
        1.0
    };
    r0 *= unit;
    let a0 = one_minus_inv_square(kd, x).powf(0.5 * f64::from(m)) / (suc * unit);
    let mut magnitude = 0.0;
    let mut term = |v: f64| {
        magnitude += v.abs();
        v
    };
    *r1f = 0.0;
    let mut sw = [0.0; 2];
    // lg = 0;  (dead store in the C++)

    for k in 1..=nm {
        let l = 2 * k + m - n - 2 + ip;
        let lg = neg_one_pow(l / 2);

        if k == 1 {
            r = r0;
        } else {
            r = r * (f64::from(m + k) - 1.0) * (f64::from(m + k + ip) - 1.5)
                / (f64::from(k) - 1.0)
                / (f64::from(k + ip) - 1.5);
        }

        let np = m + 2 * k - 2 + ip;
        *r1f += term(lg * r * df[(k - 1) as usize] * sj[np as usize]);

        if (k > nm1) && (last_terms(*r1f, sw) < r1f.abs() * eps) {
            break;
        }
        sw = [sw[1], *r1f];
    }

    let sum = *r1f;
    *r1f *= a0;
    // R1'/R1 = (cv - m^2)x + O(x^3) for even oblate modes (DLMF 30.14.7). Bound |cv - m^2| and |cv|
    // (DLMF 30.3.3-4) and require roundoff in m/x to exceed both the series tolerance and the
    // amplified segv tolerance.
    let slope_bound = f64::from(n * (n + 1) - m * m).max(c * c);
    let cv_bound = f64::from(n * (n + 1)).max(c * c);
    let roundoff = f64::from(m) * f64::EPSILON;
    let termwise = even_oblate
        && (first_kind_only || r2_cancels)
        && last >= n + 3
        && x * x * slope_bound * f64::from(nm) * eps < roundoff
        && x * x * cv_bound * rmn_cv_sensitivity(f64::from(m), &df[..nm as usize]) * eps < roundoff;
    // Unlike in xsf, cancel -m/x termwise and retain m*x/(1 + x^2) (DLMF 30.11.3, 10.51.2). Outside
    // the tiny-x limit, require j_(n+3) for the derivative of j_(n+2).
    let b0 = if tiny || termwise {
        for (l, pair) in (m..=last).zip(sj.windows(2).skip(m as usize)) {
            dj[l as usize] = f64::from(l - m) * pair[0] / cx - pair[1];
        }
        f64::from(m) * x * *r1f / (1.0 + x * x)
    } else {
        f64::from(kd * m) / x.powf(3.0) / one_minus_inv_square(kd, x) * (*r1f)
    };

    let mut sud = 0.0;
    sw = [0.0; 2];

    for k in 1..=nm {
        let l = 2 * k + m - n - 2 + ip;
        let lg = neg_one_pow(l / 2);

        if k == 1 {
            r = r0;
        } else {
            r = r * (f64::from(m + k) - 1.0) * (f64::from(m + k + ip) - 1.5)
                / (f64::from(k) - 1.0)
                / (f64::from(k + ip) - 1.5);
        }

        let np = m + 2 * k - 2 + ip;
        sud += term(lg * r * df[(k - 1) as usize] * dj[np as usize]);

        if (k > nm1) && (last_terms(sud, sw) < sud.abs() * eps) {
            break;
        }
        sw = [sw[1], sud];
    }
    let kept = (sum.abs() + sud.abs()) / magnitude;
    // Unlike in xsf, report a prolate sum that loses digits, unless R1 and its slope underflow.
    // They have at most the size of (1 - 1/x^2)^(m/2 - 1) times the terms.
    let power = one_minus_inv_square(kd, x).powf(0.5 * f64::from(m) - 1.0);
    let underflows = power * magnitude == 0.0;
    let accurate =
        norm_kept >= R_LEAST_KEPT && kept >= R_LEAST_KEPT && (a0.is_normal() || underflows);
    let status = if kd == 1 && !accurate {
        Status::Other
    } else {
        status
    };
    *r1d = b0 + a0 * c * sud;
    status
}

// One decimal digit of slack when comparing independent expansions at series precision.
const R2_SERIES_EPS: f64 = 1e-14;
const R2_CONTINUE_TOL: f64 = 10.0 * R2_SERIES_EPS;
// Fraction of its terms that a sum must keep for that precision.
const R_LEAST_KEPT: f64 = f64::EPSILON / R2_SERIES_EPS;

fn rmn2l(
    m: i32,
    n: i32,
    c: f64,
    x: f64,
    kd: i32,
    df: &[f64],
    r2f: &mut f64,
    r2d: &mut f64,
    id: &mut i32,
    cancels: &mut bool,
) -> Status {
    // ========================================================
    // Purpose: Compute prolate and oblate spheroidal radial
    //          functions of the second kind for given m, n,
    //          c and a large cx
    //
    // Return value:
    //          Status::OK
    //              Normal return.
    //          Status::NoMemory
    //              An internal memory allocation failed.
    //          Status::Other
    //              An internal convergence check failed.  When
    //              this happens, *Id is set to 10 on return.
    //
    // Routine called:
    //          SPHY for computing the spherical Bessel
    //          functions of the second kind
    // ========================================================

    let eps = R2_SERIES_EPS;

    let mut ip = 1;
    let nm1 = (n - m) / 2;
    if n - m == 2 * nm1 {
        ip = 0;
    }
    let nm = term_count(m, n, c);
    let mut reg = 1.0;
    if m + nm > 80 {
        reg = 1.0e-200;
    }
    let mut nm2 = 2 * nm + m;
    // Unlike in xsf, size the buffers by what sphy writes.
    let (Some(mut sy), Some(mut dy)) = (try_zeroed(nm2 as usize + 1), try_zeroed(nm2 as usize + 1))
    else {
        return Status::NoMemory;
    };
    sphy(Dd::from(c) * x, nm2, &mut nm2, &mut sy, &mut dy);
    let r0 = bessel_weight(m, ip, reg, kd);
    let mut r = r0;
    // NOTE: `df[k - 1]` for k <= nm is out of bounds if nm > df.len() (200 in rswfo) before
    // convergence (sdmn already indexes out of bounds in that case).
    let (suc, kept) = rmn_norm(m, n, nm, df, r);
    // Unlike in xsf, report severe cancellation in the normalization shared with kmn.
    *cancels = kept < f64::EPSILON / R2_CONTINUE_TOL;

    let a0 = one_minus_inv_square(kd, x).powf(0.5 * f64::from(m)) / suc;
    // Unlike in xsf, don't return zero if the factor underflows, since R2 can overflow then.
    let a0 = if kd == 1 && !a0.is_normal() {
        f64::NAN
    } else {
        a0
    };
    *r2f = 0.0;
    let mut eps1 = 0.0;
    let mut np = 0;
    let mut sw = [0.0; 2];

    for k in 1..=nm {
        let l = 2 * k + m - n - 2 + ip;
        let lg = neg_one_pow(l / 2);

        if k == 1 {
            r = r0;
        } else {
            r = r * (f64::from(m + k) - 1.0) * (f64::from(m + k + ip) - 1.5)
                / (f64::from(k) - 1.0)
                / (f64::from(k + ip) - 1.5);
        }

        np = m + 2 * k - 2 + ip;
        // Unlike in xsf, stop at the highest order nm2 that sphy computed without overflow,
        // instead of summing higher orders.
        if np > nm2 {
            break;
        }
        *r2f += lg * r * (df[(k - 1) as usize] * sy[np as usize]);
        eps1 = last_terms(*r2f, sw);
        if k > nm1 && eps1 < r2f.abs() * eps {
            break;
        }
        sw = [sw[1], *r2f];
    }

    // NOTE: `(int)` of NaN or +-inf is UB (see `int_x86`), and reachable here, e.g. when `*R2f`
    // overflows, as for `c == 0`, so that in xsf rswfp/rswfo skip rmn2sp/rmn2so, which would
    // otherwise return NaN or 1e300. Here, rswfp compares their Wronskians instead, as rswfo does
    // for x > 0 with angular normalization.
    let id1 = int_x86((eps1 / r2f.abs() + eps).log10());
    *r2f *= a0;

    // On page 584 of "Computation of Special functions" by Shanjie Zhang
    // and Jian-Ming Jin, there is a comment next to this code that says
    // this condition indicates that convergence is not achieved, so we
    // return Status::Other in addition to setting *Id = 10.  But the
    // functions that call rmn2l (namely rswfp and rswfo) will actually
    // look at the value of Id to check for convergence; the returned
    // Status value is only checked for the occurrence of Status::NoMemory.
    //
    // Unlike in xsf, r2d is also computed in this case. With angular normalization, rswfo compares
    // the truncated series with rmn2so by the Wronskian.
    let truncated = np >= nm2;

    let b0 = f64::from(kd * m) / x.powf(3.0) / one_minus_inv_square(kd, x) * (*r2f);
    let mut sud = 0.0;
    let mut eps2 = 0.0;
    sw = [0.0; 2];

    for k in 1..=nm {
        let l = 2 * k + m - n - 2 + ip;
        let lg = neg_one_pow(l / 2);

        if k == 1 {
            r = r0;
        } else {
            r = r * (f64::from(m + k) - 1.0) * (f64::from(m + k + ip) - 1.5)
                / (f64::from(k) - 1.0)
                / (f64::from(k + ip) - 1.5);
        }

        np = m + 2 * k - 2 + ip;
        // Unlike in xsf, likewise stop the truncated series, but below nm2, since dy[nm2] can
        // overflow.
        if truncated && np >= nm2 {
            break;
        }
        sud += lg * r * (df[(k - 1) as usize] * dy[np as usize]);
        eps2 = last_terms(sud, sw);
        if (k > nm1) && (eps2 < sud.abs() * eps) {
            break;
        }
        sw = [sw[1], sud];
    }

    *r2d = b0 + a0 * c * sud;
    if truncated {
        // Unlike in xsf, a series truncated below the order n (e.g. an empty sum) is NaN, so that
        // rswfo does not select it.
        if nm2 < n {
            (*r2f, *r2d) = (f64::NAN, f64::NAN);
        }
        *id = 10;
        return Status::Other;
    }
    // NOTE: same `(int)` of NaN or +-inf as for id1 above
    let id2 = int_x86((eps2 / sud.abs() + eps).log10());
    *id = if id1 > id2 { id1 } else { id2 };
    Status::Ok
}

fn rmn2so(
    m: i32,
    n: i32,
    c: f64,
    x: f64,
    cv: f64,
    kd: i32,
    df: &[f64],
    r2f: &mut f64,
    r2d: &mut f64,
    roundoff: &mut Option<f64>,
) -> Status {
    // =============================================================
    // Purpose: Compute oblate radial functions of the second kind
    //          with a small argument, Rmn(-ic,ix) & Rmn'(-ic,ix)
    //
    // Return value:
    //          Status::OK
    //              Normal return.
    //          Status::NoMemory
    //              An internal memory allocation failed.
    //
    // Routines called:
    //      (1) SCKB for computing the expansion coefficients c2k
    //      (2) KMN for computing the joining factors
    //      (3) QSTAR for computing the factor defined in (15.7.3)
    //      (4) CBK for computing the expansion coefficient
    //          defined in (15.7.6)
    //      (5) GMN for computing the function defined in (15.7.4)
    //      (6) RMN1 for computing the radial function of the first
    //          kind
    // =============================================================

    let mut ck1 = 0.0;
    let mut ck2 = 0.0;
    let mut qs = 0.0;
    let mut qt = 0.0;
    let mut scale = 1.0;

    if df[0].abs() <= 1.0e-280 {
        *r2f = SPECFUN_INF;
        *r2d = SPECFUN_INF;
        return Status::Ok;
    }

    let (Some(mut bk), Some(mut ck), Some(mut dn)) =
        (try_zeroed(200), try_zeroed(200), try_zeroed(200))
    else {
        return Status::NoMemory;
    };

    let ip = (n - m) % 2;
    // NOTE: out of bounds (C++ UB, panics here) for the 200-element buffers: sckb writes ck[0..nm']
    // with nm' = 25 + (int)(0.5 * (n - m) + max(c, 1e-10)) (OOB if nm' > 200); kmn writes
    // dn[0..nn] with nn = 25 + (int)(0.5 * (n - m) + c) + m (OOB if nn > 200, e.g. m >= 176 for
    // n == m, c < 1); qstar reads ck[0..=m] (OOB if m >= 200; ck[nm'..] read as 0); cbk reads ck up
    // to index nm' (OOB if nm' >= 200; ck[nm'] is the zero from the zero-initialization) and writes
    // bk[0..nm' - 2]; gmn reads bk[nm' - 2] and bk[nm' - 1], which cbk never writes (zeros here as
    // in the C++).
    sckb(m, n, c, df, &mut ck, None);
    if kmn(m, n, c, cv, kd, df, &mut dn, &mut ck1, &mut ck2) == Status::NoMemory {
        return Status::NoMemory;
    }
    if qstar(m, n, c, ck1, &ck, &mut qs, &mut qt, &mut scale) == Status::NoMemory {
        return Status::NoMemory;
    }

    // Unlike in xsf, use the sdmn normalization and the Wronskian at zero. sdmn fixes the value or
    // slope to the phase-free Ferrers value (DLMF 14.5.1-2). The opposite parity follows from R1
    // R2' - R1' R2 = 1 / c (DLMF 30.11.7).
    let mut origin = neg_one_pow((n - m) / 2);
    for k in 1..=(n + m + ip) / 2 {
        origin *= f64::from(2 * k - 1);
        if 2 * k <= n - m {
            origin /= f64::from(2 * k);
        }
    }
    let r1 = if scale == 1.0 { origin / ck1 } else { origin };
    // R2 at zero with the parity of n - m, and with the opposite parity.
    let same = -FRAC_PI_2 * qs * r1;
    let opp = neg_one_pow(ip) * ck1 / (c * origin);
    // Unlike in xsf, give up if the power series loses at least the continuation tolerance, or if
    // only `opp` overflows: cbk amplifies the rounding of qt, a multiple of `same`, up to the size
    // of `opp`. For large c, `same` is exponentially small.
    let accurate = f64::EPSILON * opp.abs() <= R2_CONTINUE_TOL * same.abs();
    if x == 0.0 {
        *roundoff = accurate.then_some(0.0);
        (*r2f, *r2d) = if ip == 0 { (same, opp) } else { (opp, same) };
    } else if !accurate {
        (*r2f, *r2d) = (f64::NAN, f64::NAN);
    } else {
        if cbk(m, n, c, cv, qt, &ck, &mut bk) == Status::NoMemory {
            return Status::NoMemory;
        }
        // Unlike in xsf, r1f and r1d are multiplied by the scale of qs (see qstar).
        let (mut r1f, mut r1d, mut gf, mut gd) = (0.0, 0.0, 0.0, 0.0);
        gmn(m, n, c, x, &bk, &mut gf, &mut gd);
        if rmn1(m, n, c, x, kd, false, df, &mut r1f, &mut r1d) == Status::NoMemory {
            return Status::NoMemory;
        }
        let (r1f, r1d) = (scale * r1f, scale * r1d);
        let h0 = x.atan() - FRAC_PI_2;
        let f = qs * r1f * h0;
        let d = qs * (r1d * h0 + r1f / (1.0 + x * x));
        *r2f = f + gf;
        *r2d = d + gd;
        let lost = ((f.abs() + gf.abs()) / r2f.abs()).max((d.abs() + gd.abs()) / r2d.abs());
        *roundoff = Some(f64::EPSILON * lost);
    }
    Status::Ok
}

// The limiting term ratio -1/(x^2 - 1) has magnitude at most 1/3 for x >= 2 (DLMF 30.8.7, 10.51.1).
const R2_EQUATOR_MIN_X: f64 = 2.0;

/// Least x for the equatorial Y series.
fn r2_equator_start(n: i32, c: f64) -> f64 {
    // Unlike in xsf, seed the equatorial Y series with argument at least n + 1/2 to avoid
    // exponential growth of y_n (DLMF 10.47.4, 10.19.3).
    ((f64::from(n) + 0.5) / c).hypot(1.0).max(R2_EQUATOR_MIN_X)
}

/// Prolate R2 and its derivative from the equatorial Y series, continued inward if needed.
fn rmn2_equator(m: i32, n: i32, c: f64, x: f64, cv: f64, df: &[f64]) -> Option<(f64, f64)> {
    rmn2_equator_scaled(m, n, c, x, cv, df)
        .map(|(f, d)| (f / R2_SCALE, d / R2_SCALE))
        .filter(|(f, _)| f.is_finite())
}

// Scale of both factors of R2 in the continuation, since they can overflow before R1 underflows.
const R2_UNIT: f64 = pow2(-200);
const R2_SCALE: f64 = R2_UNIT * R2_UNIT;

/// `rmn2_equator` multiplied by `R2_SCALE`, without a check for overflow.
fn rmn2_equator_scaled(m: i32, n: i32, c: f64, x: f64, cv: f64, df: &[f64]) -> Option<(f64, f64)> {
    let nm = term_count(m, n, c);
    let start = r2_equator_start(n, c);
    let (y, dy) = rmn_equator(m, n, c, x.max(start), true, HALF_PRECISION, &df[..nm as usize])?;
    if x >= start {
        return Some((R2_SCALE * y, R2_SCALE * dy));
    }
    let (y, dy) = (R2_UNIT * y, R2_UNIT * dy);
    rmn2_taylor(m, c, cv, x - 1.0, start - 1.0, y, dy, 1, |t| offset_geometry(t, n, c))
}

/// x, x^2 - 1 and the step limit of `spheroidal_taylor` at the offset `t = x - 1`.
fn offset_geometry(t: f64, n: i32, c: f64) -> (f64, f64, f64) {
    // Step at most (x - 1)/8 and one radian at the local wavenumber (DLMF 30.13.9). Without
    // oscillation, step at most four decay lengths, since cv <= n(n + 1) + c^2 (DLMF 30.3.3-4).
    let p = t * (2.0 + t);
    let x = 1.0 + t;
    let step = p.sqrt() * (1.0 / (c * x)).min(4.0 / c.hypot(f64::from(n) + 1.0));
    (x, p, (t / 8.0).min(step))
}

fn rmn2sp(
    m: i32,
    n: i32,
    c: f64,
    x: f64,
    cv: f64,
    can_retry: bool,
    y_inaccurate: bool,
    df: &[f64],
    r2f: &mut f64,
    r2d: &mut f64,
) -> Status {
    // ======================================================
    // Purpose: Compute prolate spheroidal radial function
    //          of the second kind with a small argument
    //
    // Return value:
    //          Status::OK
    //              Normal return.
    //          Status::NoMemory
    //              An internal memory allocation failed.
    //
    // Routines called:
    //      (1) LPMNS for computing the associated Legendre
    //          functions of the first kind
    //      (2) LQMNS for computing the associated Legendre
    //          functions of the second kind
    //      (3) KMN for computing expansion coefficients
    //          and joining factors
    // ======================================================

    let mut ck1 = 0.0;
    let mut ck2 = 0.0;
    // NOTE: `gb` is uninitialized in the C++, but always assigned before it's read.
    let mut gb = 0.0;

    let eps = 1.0e-14;

    // Unlike in xsf, these are integers, since rounding 25 + nm1 + c up to one adds a term that the
    // coefficients don't have.
    let nm1 = (n - m) / 2;
    let nm = term_count(m, n, c);
    let nm2 = 2 * nm + m;
    // NOTE: these buffers are uninitialized in the C++ (`new T[n]` without `()`); see the NOTEs
    // at the `su2` loop below for the elements that can be read before being written.
    //
    // Unlike in xsf, size them by what kmn, lpmns, lqmns and that loop index.
    //
    // fortran index start from 0
    let len = nm2 as usize + 2;
    let (Some(mut pm), Some(mut pd), Some(mut qm), Some(mut qd), Some(mut dn)) = (
        try_zeroed(len),
        try_zeroed(len),
        try_zeroed(len),
        try_zeroed(len),
        // fortran index start from 1
        try_zeroed(df.len() + m as usize),
    ) else {
        return Status::NoMemory;
    };
    let ip = (n - m) % 2;

    let status = kmn(m, n, c, cv, 1, df, &mut dn, &mut ck1, &mut ck2);
    if status == Status::NoMemory {
        return Status::NoMemory;
    }
    lpmns(m, nm2, x, &mut pm, &mut pd);
    lqmns(m, nm2, x, &mut qm, &mut qd);

    // Unlike in xsf, estimate cancellation across all three Legendre sums.
    let mut magnitude = 0.0;
    let mut term = |v: f64| {
        magnitude += v.abs();
        v
    };
    let mut su0 = 0.0;
    let mut sw = [0.0; 2];
    for k in 1..=nm {
        let j = 2 * k - 2 + m + ip;
        su0 += term(df[(k - 1) as usize] * qm[j as usize]);
        if k > nm1 && last_terms(su0, sw) < su0.abs() * eps {
            break;
        }
        sw = [sw[1], su0];
    }

    let mut sd0 = 0.0;
    sw = [0.0; 2];
    for k in 1..=nm {
        let j = 2 * k - 2 + m + ip;
        sd0 += term(df[(k - 1) as usize] * qd[j as usize]);
        if k > nm1 && last_terms(sd0, sw) < sd0.abs() * eps {
            break;
        }
        sw = [sw[1], sd0];
    }

    let mut su1 = 0.0;
    let mut sd1 = 0.0;
    for k in 1..=m {
        let mut j = m - 2 * k + ip;
        if j < 0 {
            j = -j - 1;
        }
        su1 += term(dn[(k - 1) as usize] * qm[j as usize]);
        sd1 += term(dn[(k - 1) as usize] * qd[j as usize]);
    }

    let ga = ((x - 1.0) / (x + 1.0)).powf(0.5 * f64::from(m));
    for k in 1..=m {
        let mut j = m - 2 * k + ip;
        if j >= 0 {
            continue;
        }
        if j < 0 {
            j = -j - 1;
        }
        // Unlike in xsf, this is (m + 1) ... (m + j), as in the Fortran original
        let mut r1 = 1.0;
        for j1 in 1..=j {
            r1 *= f64::from(m + j1);
        }
        let mut r2 = 1.0;
        for j2 in 1..=(m - j - 2) {
            r2 *= f64::from(j2);
        }
        let mut r3 = 1.0;
        let mut sf = 1.0;
        for l1 in 1..=j {
            r3 = 0.5 * r3 * (f64::from(-j + l1) - 1.0) * f64::from(j + l1)
                / f64::from((m + l1) * l1)
                * (1.0 - x);
            sf += r3;
        }
        if m - j >= 2 {
            gb = (f64::from(m - j) - 1.0) * r2;
        }
        if m - j <= 1 {
            gb = 1.0;
        }
        let spl = r1 * ga * gb * sf;
        su1 += term(neg_one_pow(j + m) * dn[(k - 1) as usize] * spl);
        // Unlike in xsf, keep the digits of x - 1 next to x = 1.
        let spd1 = f64::from(m) / ((x - 1.0) * (x + 1.0)) * spl;
        let gc = 0.5 * f64::from(j) * (f64::from(j) + 1.0) / (f64::from(m) + 1.0);
        let mut sd = 1.0;
        let mut r4 = 1.0;
        // for (l1 = 1; l1 <= j - 1; l1++)
        for l1 in 1..j {
            r4 = 0.5 * r4 * f64::from(-j + l1) * (f64::from(j + l1) + 1.0)
                / ((f64::from(m + l1) + 1.0) * f64::from(l1))
                * (1.0 - x);
            sd += r4;
        }
        let spd2 = r1 * ga * gb * gc * sd;
        sd1 += term(neg_one_pow(j + m) * dn[(k - 1) as usize] * (spd1 + spd2));
    }
    let mut su2 = 0.0;
    let ki = (m + ip).max(1);
    let nm3 = nm + ki;
    // NOTE: if this loop doesn't break early (e.g. when all terms vanish, as for c == 0), it reads
    // dn[nm3 - 1] == dn[nn] (kmn writes only dn[0..nn]) for (ip == 0, m == 0) and for (ip == 1,
    // frac(c) < 0.5), and pm[nm2 + 1] (lpmns writes only pm[0..=nm2]) for (ip == 0, m == 0). These
    // are uninitialized reads in the C++ (here they read 0).
    sw = [0.0; 2];
    for k in ki..=nm3 {
        let j = 2 * k - 1 - m - ip;
        su2 += term(dn[(k - 1) as usize] * pm[j as usize]);
        if (j > m) && (last_terms(su2, sw) < su2.abs() * eps) {
            break;
        }
        sw = [sw[1], su2];
    }
    let mut sd2 = 0.0;
    sw = [0.0; 2];
    for k in ki..nm3 {
        let j = 2 * k - 1 - m - ip;
        sd2 += term(dn[(k - 1) as usize] * pd[j as usize]);
        if j > m && last_terms(sd2, sw) < sd2.abs() * eps {
            break;
        }
        sw = [sw[1], sd2];
    }
    let sum = su0 + su1 + su2;
    let sdm = sd0 + sd1 + sd2;
    *r2f = sum / ck2;
    *r2d = sdm / ck2;
    // Unlike in xsf, retry a poorly conditioned joining factor even for a converged Y series.
    let cancels = !(f64::EPSILON * magnitude <= R2_CONTINUE_TOL * (sum.abs() + sdm.abs()));
    let joining_factor_cancels = status == Status::Other && x <= R2_EQUATOR_MIN_X;
    if can_retry
        && (joining_factor_cancels || y_inaccurate && cancels && x < R2_EQUATOR_MIN_X)
        && let Some(pair) = rmn2_equator(m, n, c, x, cv, df)
    {
        (*r2f, *r2d) = pair;
    }
    Status::Ok
}

pub(crate) fn rswfp(
    m: i32,
    n: i32,
    c: f64,
    x: f64,
    cv: f64,
    kf: i32,
    r1f: &mut f64,
    r1d: &mut f64,
    r2f: &mut f64,
    r2d: &mut f64,
) -> Status {
    // ==============================================================
    // Purpose: Compute prolate spheriodal radial functions of the
    //          first and second kinds, and their derivatives
    // Input :  m  --- Mode parameter, m = 0,1,2,...
    //          n  --- Mode parameter, n = m,m+1,m+2,...
    //          c  --- Spheroidal parameter
    //          x  --- Argument of radial function ( x > 1.0 )
    //          cv --- Characteristic value
    //          KF --- Function code
    //                 KF=1 for the first kind
    //                 KF=2 for the second kind
    //                 KF=3 for both the first and second kinds
    // Output:  R1F --- Radial function of the first kind
    //          R1D --- Derivative of the radial function of
    //                  the first kind
    //          R2F --- Radial function of the second kind
    //          R2D --- Derivative of the radial function of
    //                  the second kind
    // Return value:
    //          Status::OK
    //              Normal return.
    //          Status::NoMemory
    //              An internal memory allocation failed.
    //
    // Routines called:
    //      (1) SDMN for computing expansion coefficients dk
    //      (2) RMN1 for computing prolate and oblate radial
    //          functions of the first kind
    //      (3) RMN2L for computing prolate and oblate radial
    //          functions of the second kind for a large argument
    //      (4) RMN2SP for computing the prolate radial function
    //          of the second kind for a small argument
    // ==============================================================

    // NOTE: `df` is uninitialized in the C++ (`new T[200]` without `()`). sdmn writes df[0..=nm]
    // (nm = 25 + (int)(0.5 * (n - m) + c)), but for c < 1e-10 only df[0..nm]; then df[nm] can be
    // read uninitialized by sckb (only reached via rmn1 with x == 0, i.e. not from here) and, for
    // negative c, by rmn1/rmn2l/rmn2sp.
    //
    // Unlike in xsf, size it by what sdmn writes.
    let Some(mut df) = try_zeroed(26 + (0.5 * f64::from(n - m) + c.max(0.0)) as usize) else {
        return Status::NoMemory;
    };
    // Unlike in xsf, allow unit amplitude, since the scale drops out.
    if sdmn(m, n, c, cv, 1, &mut df, true) == Status::NoMemory {
        return Status::NoMemory;
    }

    if kf != 2 {
        match prolate_r1(m, n, c, x, &df, r1f, r1d) {
            Status::NoMemory => return Status::NoMemory,
            // Unlike in xsf, use the Wronskian where the sums lose digits.
            Status::Other => {
                if let Some(pair) = rmn1_by_wronskian(m, n, c, x, cv, &df) {
                    (*r1f, *r1d) = pair;
                }
            },
            Status::Ok => {},
        }
    }
    if kf > 1 {
        return prolate_r2(m, n, c, x, cv, &df, r2f, r2d);
    }
    Status::Ok
}

/// Prolate R2 and its derivative.
fn prolate_r2(
    m: i32,
    n: i32,
    c: f64,
    x: f64,
    cv: f64,
    df: &[f64],
    r2f: &mut f64,
    r2d: &mut f64,
) -> Status {
    // NOTE: `id` is uninitialized in the C++, but always written by rmn2l before it's read.
    let mut id = 0;
    let mut cancels = false;
    if rmn2l(m, n, c, x, 1, df, r2f, r2d, &mut id, &mut cancels) == Status::NoMemory {
        return Status::NoMemory;
    }
    // Unlike in xsf, try the equator even for a converged series if its normalization cancels.
    if cancels && let Some(pair) = rmn2_equator(m, n, c, x, cv, df) {
        (*r2f, *r2d) = pair;
        return Status::Ok;
    }
    let (mut r1f, mut r1d) = (0.0, 0.0);
    let r1 = prolate_r1(m, n, c, x, df, &mut r1f, &mut r1d);
    if r1 == Status::NoMemory {
        return Status::NoMemory;
    }
    let can_retry = !cancels;
    // Unlike in xsf, retry a cancelling Legendre sum if the Y series misses the accuracy of inward
    // continuation.
    let y_inaccurate = f64::from(id) > R2_CONTINUE_TOL.log10();
    let small =
        |f: &mut f64, d: &mut f64| rmn2sp(m, n, c, x, cv, can_retry, y_inaccurate, df, f, d);
    let unconverged = id > -8;
    let status = if unconverged {
        small(r2f, r2d)
    } else {
        r2_by_wronskian(m, n, c, x, 1, df, false, &mut r1f, &mut r1d, r2f, r2d, small)
    };
    if status == Status::NoMemory {
        return Status::NoMemory;
    }
    // Unlike in xsf, check the result by the Wronskian, and else continue R2 inward.
    let w = c * (x - 1.0) * (x + 1.0);
    let err = |f: f64, d: f64| wronskian_residual(w, r1f, r1d, f, d);
    let err_sums = err(*r2f, *r2d);
    if !(err_sums <= rmn2_tolerance(m, n, c))
        && let Some((f, d)) = rmn2_equator(m, n, c, x, cv, df)
        && (r1 == Status::Other || !(err_sums <= err(f, d)))
    {
        (*r2f, *r2d) = (f, d);
    }
    Status::Ok
}

/// Prolate R1 and its derivative from the Bessel sums of `rmn1` or at the equator. `Status::Other`
/// if both lose digits.
fn prolate_r1(m: i32, n: i32, c: f64, x: f64, df: &[f64], r1f: &mut f64, r1d: &mut f64) -> Status {
    let status = rmn1(m, n, c, x, 1, true, df, r1f, r1d);
    let nm = term_count(m, n, c);
    // Unlike in xsf, expand at the equator then.
    if status == Status::Other
        && let Some(pair) = rmn_equator(m, n, c, x, false, R_LEAST_KEPT, &df[..nm as usize])
    {
        (*r1f, *r1d) = pair;
        return Status::Ok;
    }
    status
}

/// Prolate R1 and its derivative from R2, the logarithmic derivative of the expansion at x = 1 and
/// the Wronskian (DLMF 30.11.7).
fn rmn1_by_wronskian(m: i32, n: i32, c: f64, x: f64, cv: f64, df: &[f64]) -> Option<(f64, f64)> {
    let (y, dy) = (x < r2_equator_start(n, c))
        .then(|| rmn2_equator_scaled(m, n, c, x, cv, df))
        .flatten()
        .filter(|(y, _)| y.is_finite())?;
    let s = f64::from(m);
    let p = (x - 1.0) * (x + 1.0);
    // Expand up to where the ratio of the first terms is about 1/4 and x^2 - 1 is far inside the
    // radius of convergence (1, for a rounded cv).
    let near = ((s + 1.0) / (c * c - cv).abs()).min(0.5);
    let start = x.min((1.0 + near).sqrt());
    let at_start = prolate_endpoint_series(m, n, c, cv, start);
    let (g, dg) = spheroidal_taylor(s, c, cv, x - 1.0, start - 1.0, at_start, 1, |t| {
        offset_geometry(t, n, c)
    })?;
    let slope = dg / g + s * x / p;
    let r1 = R2_SCALE / (c * p * (dy - slope * y));
    r1.is_finite().then_some((r1, slope * r1))
}

/// Replaces the rmn2l result `(r2f, r2d)` with that of `small` (rmn2sp or rmn2so) if the latter
/// satisfies the Wronskian `R1 R2' - R1' R2 = 1 / (c (x^2 - kd))` (DLMF 30.11.7) more closely, or
/// if only that of rmn2l is NaN. Computes `(r1f, r1d)` with rmn1 if `compute_r1`, and returns its
/// status.
//
// Unlike in xsf, rmn2l is not simply accepted when `id` is small enough: `id` only estimates the
// convergence of its series, not the cancellation for small `c x`, so it can be far less accurate
// than the small-argument method.
fn r2_by_wronskian(
    m: i32,
    n: i32,
    c: f64,
    x: f64,
    kd: i32,
    df: &[f64],
    compute_r1: bool,
    r1f: &mut f64,
    r1d: &mut f64,
    r2f: &mut f64,
    r2d: &mut f64,
    small: impl FnOnce(&mut f64, &mut f64) -> Status,
) -> Status {
    let (mut f, mut d) = (0.0, 0.0);
    let r1 = if compute_r1 {
        rmn1(m, n, c, x, kd, false, df, r1f, r1d)
    } else {
        Status::Ok
    };
    if r1 == Status::NoMemory || small(&mut f, &mut d) == Status::NoMemory {
        return Status::NoMemory;
    }
    let w = if kd == 1 {
        // Keep the digits of x - 1 next to x = 1.
        c * (x - 1.0) * (x + 1.0)
    } else {
        c * (x * x + 1.0)
    };
    let err = |f: f64, d: f64| wronskian_residual(w, *r1f, *r1d, f, d);
    let (err_large, err_small) = (err(*r2f, *r2d), err(f, d));
    if err_small < err_large || err_large.is_nan() && !err_small.is_nan() {
        (*r2f, *r2d) = (f, d);
    }
    r1
}

/// The residual `|w (R1 R2' - R1' R2) - 1|` of the Wronskian `1 / w`, with `w = c (x^2 - kd)`
/// (DLMF 30.11.7)
fn wronskian_residual(w: f64, r1f: f64, r1d: f64, r2f: f64, r2d: f64) -> f64 {
    ((r1f * r2d - r1d * r2f) * w - 1.0).abs()
}

/// The oblate R2 and R2' from the expansion `sum_k d_k Q_(m+2k+ip)^m(i x)` in Legendre functions
/// of the second kind (su0 in rmn2sp for the prolate ones), normalized by the Wronskian with
/// `(r1f, r1d)`; and an estimate of the relative error from the terms it omits, infinite if the
/// sums underflow.
fn rmn2_legendre(m: i32, n: i32, c: f64, x: f64, df: &[f64], r1f: f64, r1d: f64) -> [f64; 3] {
    let ip = (n - m) % 2;
    let nm1 = (n - m) / 2;
    let nm = term_count(m, n, c);
    let degree = |k: i32| (m + 2 * k + ip) as usize;
    let (q, qd) = crate::assoc_legendre_q_all(degree(nm - 1), m as usize, Complex64::new(0.0, x));
    let order = m as isize;
    let (q, qd) = (|k| C64::from(q[(degree(k), order)]), |k| C64::from(qd[(degree(k), order)]));
    let (mut s, mut sd) = (C64::ZERO, C64::ZERO);
    for k in 0..nm {
        let t = df[k as usize] * q(k);
        s += t;
        sd += df[k as usize] * qd(k);
        if k > nm1 && t.norm() < s.norm() * f64::EPSILON {
            break;
        }
    }
    // d/dx Q(i x) = i Q'(i x)
    let ratio = C64::I * sd / s;
    // c x^2 + c, since x^2 alone can overflow
    let r2 = 1.0 / ((c * x * x + c) * (r1f * ratio - r1d));
    // the omitted terms start at about (c x)^2 times the first nonzero one
    let first = (0..nm)
        .map(|k| (df[k as usize] * q(k)).norm())
        .find(|&t| t > 0.0);
    // the sums lose their digits where the Legendre functions underflow
    let est = if s.norm().is_normal() && sd.norm().is_normal() {
        (c * x).powi(2) * first.unwrap_or(0.0) / s.norm()
    } else {
        f64::INFINITY
    };
    [r2.re, (ratio * r2).re, est]
}

/// Wronskian residual (DLMF 30.11.7) of the oblate Y series, since one small term can fool `id`.
/// Infinite if the series does not converge or R1 is missing.
fn rmn2_residual(m: i32, n: i32, c: f64, x: f64, df: &[f64], id: i32, y: f64, dy: f64) -> f64 {
    let (mut f, mut d) = (0.0, 0.0);
    if f64::from(id) <= R2_CONTINUE_TOL.log10()
        && rmn1(m, n, c, x, -1, false, df, &mut f, &mut d) == Status::Ok
    {
        wronskian_residual(c * (1.0 + x * x), f, d, y, dy)
    } else {
        f64::INFINITY
    }
}

/// The error that a Y series may have as a seed: one series tolerance per term.
fn rmn2_tolerance(m: i32, n: i32, c: f64) -> f64 {
    R2_SERIES_EPS * (f64::from(25 + (n - m) / 2) + c)
}

/// The oblate R2 and its derivative from the `rmn2l` result `(y, dy)` if it is accurate, or else
/// continued inward if possible. For x = 0, `(y, dy)` is the `rmn2so` result.
fn rmn2_checked(
    m: i32,
    n: i32,
    c: f64,
    x: f64,
    cv: f64,
    df: &[f64],
    id: i32,
    y: f64,
    dy: f64,
) -> Option<(f64, f64)> {
    if rmn2_residual(m, n, c, x, df, id, y, dy) <= R2_CONTINUE_TOL {
        Some((y, dy))
    } else {
        let (f, d) = rmn2_continue(m, n, c, x, cv, df)?;
        // At x = 0, usually only rmn2so has the digits of the part that is exponentially small for
        // large c. Keep what agrees within the error of the seed, unless its scale overflows (d / c
        // for small c).
        let keep = |a: f64, b: f64, larger: f64| {
            if x == 0.0
                && larger.is_finite()
                && (a - b).abs() <= rmn2_tolerance(m, n, c) * larger.abs()
            {
                a
            } else {
                b
            }
        };
        Some((keep(y, f, d / c), keep(dy, d, c * f)))
    }
}

/// R2 and its derivative continued inward from the `rmn2l` seed with the smallest residual.
fn rmn2_continue(m: i32, n: i32, c: f64, x: f64, cv: f64, df: &[f64]) -> Option<(f64, f64)> {
    let seed = |at: f64| {
        let (mut y, mut dy, mut id) = (0.0, 0.0, 10);
        rmn2l(m, n, c, at, -1, df, &mut y, &mut dy, &mut id, &mut false);
        (rmn2_residual(m, n, c, at, df, id, y, dy), at, y, dy)
    };
    // Oscillatory seeds are fine while the phase error from rounding the Bessel argument stays
    // within the continuation tolerance (DLMF 30.11.6). The Y series diverges for x <= 1, so always
    // try the first seed there.
    let allowed =
        |at: f64| (at * at).is_finite() && (at <= 2.0 || c * at * f64::EPSILON <= R2_CONTINUE_TOL);
    // The Y series converges for x > 1 (DLMF 30.11.3). Doubling cuts its asymptotic
    // term ratio by four and makes more Bessel orders representable.
    let mut at = 2.0 * x.max(1.0);
    let mut best = (f64::INFINITY, at, 0.0, 0.0);
    while c > 0.0 && best.0 > R2_SERIES_EPS && allowed(at) {
        let next = seed(at);
        if next.0 < best.0 {
            best = next;
        }
        at *= 2.0;
    }
    let (_, at, y, dy) = Some(best).filter(|seed| seed.0 <= rmn2_tolerance(m, n, c))?;
    rmn2_taylor(m, c, cv, x, at, y, dy, -1, |at| {
        let p = 1.0 + at * at;
        // Step at most one radian at the local wavenumber sqrt(wave/p) to avoid Taylor cancellation
        // (DLMF 30.14.7). A valid cv >= m^2 - c^2 (DLMF 30.3.3-4) gives wave <= z^2 + c^2; the min
        // keeps that for any supplied cv. At an eighth of the radius to +/-i the geometric tail
        // loses three bits per term. Allow a full mantissa of terms for the algebraic factors and
        // the derivative.
        let z2 = (c * at).powi(2);
        let wave = (z2 + f64::from(m).powi(2) / p - cv).min(z2 + c * c);
        (at, p, p.sqrt() / wave.max(8.0 * 8.0).sqrt())
    })
}

/// Continue R2 inward with `spheroidal_taylor` for `s = -m`, and multiply it by `R2_UNIT` if
/// prolate.
fn rmn2_taylor(
    m: i32,
    c: f64,
    cv: f64,
    target: f64,
    start: f64,
    y: f64,
    dy: f64,
    kd: i32,
    geometry: impl Fn(f64) -> (f64, f64, f64),
) -> Option<(f64, f64)> {
    let s = -f64::from(m);
    let (at, p0, _) = geometry(start);
    let slope = dy / y - s * at / p0;
    let unit = if kd == 1 { R2_UNIT } else { 1.0 };
    let (g, dg) = spheroidal_taylor(s, c, cv, target, start, (unit, unit * slope), kd, &geometry)?;
    let (x, p, _) = geometry(target);
    let ratio = p / p0;
    let power = ratio.powf(s / 2.0);
    let dg = dg + s * x / p * g;
    Some(if power.is_infinite() {
        let half = ratio.powf(s / 4.0);
        (y * half * g * half, y * half * dg * half)
    } else {
        (y * power * g, y * power * dg)
    })
}

/// Continue g = w / |p|^(s/2) and its derivative, for a solution w of the spheroidal equation,
/// where p is x^2 - kd and s is m or -m (DLMF 30.2.1, 30.13.9, 30.14.7):
///
/// `p g'' + 2(s+1)x g' + (c^2 x^2 + s(s+1) - cv) g = 0`.
///
/// `geometry` maps the integration coordinate, which differs from x by a constant, to x, p and the
/// step limit.
fn spheroidal_taylor(
    s: f64,
    c: f64,
    cv: f64,
    target: f64,
    mut start: f64,
    (mut g, mut dg): (f64, f64),
    kd: i32,
    geometry: impl Fn(f64) -> (f64, f64, f64),
) -> Option<(f64, f64)> {
    // The roundoff in v excites the other solution |p|^-s, whose terms grow up to order |s|. The
    // oblate continuation is only checked without the extra terms.
    let orders = f64::MANTISSA_DIGITS + if kd == 1 { s.abs() as u32 } else { 0 };
    while start != target {
        let (at, p, step) = geometry(start);
        let end = target.clamp(start - step, start + step);
        let h = end - start;
        let h1 = 2.0 * at * h / p;
        let h2 = h * h / p;
        let q = (c * at).powi(2) + s * (s + 1.0) - cv;
        // Four consecutive Taylor terms, including their powers of h.
        let (mut a, mut b, mut u, mut v) = (0.0, 0.0, g, h * dg);
        (g, dg) = (u + v, v);
        let mut orders = (0..orders).map(f64::from);
        loop {
            let k = orders.next()?;
            let t = -((k + 1.0) * (k + s + 1.0) * h1 * v
                + (k * (k + 2.0 * s + 1.0) + q) * h2 * u
                + (c * h).powi(2) * (h1 * b + h2 * a))
                / ((k + 2.0) * (k + 1.0));
            (a, b, u, v) = (b, u, v, t);
            g += t;
            dg += (k + 2.0) * t;
            if a.abs().max(b.abs()).max(u.abs()).max(v.abs()) * (k + 2.0)
                <= f64::EPSILON * g.abs().min(dg.abs())
            {
                break;
            }
        }
        dg /= h;
        start = end;
    }
    Some((g, dg))
}

pub(crate) fn rswfo(
    m: i32,
    n: i32,
    c: f64,
    x: f64,
    cv: f64,
    kf: i32,
    r1f: &mut f64,
    r1d: &mut f64,
    r2f: &mut f64,
    r2d: &mut f64,
) -> Status {
    // ==========================================================
    // Purpose: Compute oblate radial functions of the first
    //          and second kinds, and their derivatives
    // Input :  m  --- Mode parameter,  m = 0,1,2,...
    //          n  --- Mode parameter,  n = m,m+1,m+2,...
    //          c  --- Spheroidal parameter
    //          x  --- Argument (x ≥ 0)
    //          cv --- Characteristic value
    //          KF --- Function code
    //                 KF=1 for the first kind
    //                 KF=2 for the second kind
    //                 KF=3 for both the first and second kinds
    // Output:  R1F --- Radial function of the first kind
    //          R1D --- Derivative of the radial function of
    //                  the first kind
    //          R2F --- Radial function of the second kind
    //          R2D --- Derivative of the radial function of
    //                  the second kind
    // Return value:
    //          Status::OK
    //              Normal return.
    //          Status::NoMemory
    //              An internal memory allocation failed.
    //
    // Routines called:
    //      (1) SDMN for computing expansion coefficients dk
    //      (2) RMN1 for computing prolate or oblate radial
    //          function of the first kind
    //      (3) RMN2L for computing prolate or oblate radial
    //          function of the second kind for a large argument
    //      (4) RMN2SO for computing oblate radial functions of
    //          the second kind for a small argument
    // ==========================================================

    // NOTE: `df` is uninitialized in the C++ (`new T[200]` without `()`). sdmn writes df[0..=nm]
    // (nm = 25 + (int)(0.5 * (n - m) + c); out of bounds if nm >= 200, e.g. n - m = 198 with
    // c >= 76), but for c < 1e-10 only df[0..nm]. In that case sckb (called by rmn2so, and by rmn1
    // when x == 0) reads df[nm] uninitialized if its inner sum doesn't converge, e.g. for m = n,
    // c = 0, kf >= 2; here it reads 0.
    let Some(mut df) = try_zeroed(200) else {
        return Status::NoMemory;
    };
    let mut id;
    let kd = -1;

    // Unlike in xsf, match at unit amplitude if the equatorial sum cancels. The common scale drops
    // out of both Bessel expansions (DLMF 30.11.3-4), but R1 at zero needs the angular scale.
    let status = sdmn(m, n, c, cv, kd, &mut df, kf == 2 || x > 0.0);
    if status == Status::NoMemory {
        return Status::NoMemory;
    }

    let r1 = if kf != 2 {
        rmn1(m, n, c, x, kd, kf == 1, &df, r1f, r1d)
    } else {
        Status::Ok
    };
    if r1 == Status::NoMemory {
        return Status::NoMemory;
    }
    if kf > 1 {
        id = 10;
        // Unlike in xsf, also try the Y series at 0 < x <= 1e-8.
        if x > 0.0 && rmn2l(m, n, c, x, kd, &df, r2f, r2d, &mut id, &mut false) == Status::NoMemory
        {
            return Status::NoMemory;
        }
        let mut roundoff = None;
        let mut small =
            |f: &mut f64, d: &mut f64| rmn2so(m, n, c, x, cv, kd, &df, f, d, &mut roundoff);
        // Unlike in xsf, rmn2so replaces rmn2l only if it satisfies the Wronskian more closely
        // or only the residual of rmn2l is NaN, also if id > -1 (e.g. for a series truncated
        // where sphy overflows at small c): rmn2l can still be more accurate than rmn2so, which
        // cancels for x > 1. Without angular normalization, bypass rmn2so.
        let r2 = if status == Status::Other {
            Status::Ok
        } else if x == 0.0 {
            small(r2f, r2d)
        } else {
            r2_by_wronskian(m, n, c, x, kd, &df, kf == 2, r1f, r1d, r2f, r2d, small)
        };
        if r2 == Status::NoMemory {
            return Status::NoMemory;
        }
        // Unlike in xsf, use the Y series or its continuation if rmn2so was bypassed or gave up,
        // and NaN if neither is accurate at zero or without angular normalization.
        let nan = (x == 0.0 || status == Status::Other).then_some((f64::NAN, f64::NAN));
        if roundoff.is_none()
            && let Some(pair) = rmn2_checked(m, n, c, x, cv, &df, id, *r2f, *r2d).or(nan)
        {
            (*r2f, *r2d) = pair;
            return Status::Ok;
        }
        // Unlike in xsf, for x > 1, where the power series of rmn2so diverges and rmn2l can
        // converge slowly or stop where sphy overflows, the expansion in Legendre functions
        // replaces their result if it fails the Wronskian check by more than the tolerance of
        // their series and the estimated error of the expansion, unless R1 lacks its leading
        // term, or the expansion underflows or is not finite. If the check is NaN, the estimated
        // error of the expansion must be within that tolerance.
        if r1 != Status::Other && r2 != Status::Other {
            let eps = R2_SERIES_EPS;
            let residual = |f, d| wronskian_residual(c * x * x + c, *r1f, *r1d, f, d);
            let mut err = residual(*r2f, *r2d);
            // The Legendre pair is normalized by the Wronskian, so the continuation must also be
            // within one digit of series accuracy to replace it.
            let mut bound = err;
            if x > 1.0 && (err > eps || err.is_nan()) {
                let [f, d, est] = rmn2_legendre(m, n, c, x, &df, *r1f, *r1d);
                if (est <= eps || est < err) && f.is_finite() && d.is_finite() {
                    (*r2f, *r2d) = (f, d);
                    (err, bound) = (est, est.min(R2_CONTINUE_TOL));
                }
            }
            // Unlike in xsf, continue inward when the expansions lose a digit of series accuracy.
            // With no roundoff estimate, rmn2_checked already tried the same continuation.
            if err > eps
                && roundoff.is_some_and(|loss| err.max(loss) > R2_CONTINUE_TOL)
                && let Some((f, d)) = rmn2_continue(m, n, c, x, cv, &df)
                && residual(f, d) < bound
            {
                (*r2f, *r2d) = (f, d);
            }
        }
    }
    Status::Ok
}

fn sckb(m: i32, n: i32, mut c: f64, df: &[f64], ck: &mut [f64], mut abs_ck: Option<&mut [f64]>) {
    // ======================================================
    // Purpose: Compute the expansion coefficients of the
    //          prolate and oblate spheroidal functions
    // Input :  m  --- Mode parameter
    //          n  --- Mode parameter
    //          c  --- Spheroidal parameter
    //          DF(k) --- Expansion coefficients dk
    // Output:  CK(k) --- Expansion coefficients ck;
    //                    CK(1), CK(2), ... correspond to
    //                    c0, c2, ...
    // ======================================================

    if c <= 1.0e-10 {
        c = 1.0e-10;
    }
    let nm = 25 + (0.5 * f64::from(n - m) + c) as i32;
    let ip = (n - m) % 2;
    let reg = if (m + nm) > 80 { 1.0e-200 } else { 1.0 };
    let mut fac = -(0.5_f64.powf(f64::from(m)));

    // NOTE: df and ck have 200 elements in all callers but rmn1, so ck[k] (k <= nm - 1) is out of
    // bounds (UB in C++) if nm > 200, and df[i] (i <= nm, only if the inner loop doesn't break
    // before) if nm >= 200, i.e. for 0.5 * (n - m) + c >= 175.
    for k in 0..nm {
        fac = -fac;
        let i1 = 2 * k + ip + 1;
        let mut r = reg;

        for i in i1..i1 + 2 * m {
            r *= f64::from(i);
        }
        let i2 = k + m + ip;
        for i in i2..i2 + k {
            r *= f64::from(i) + 0.5;
        }
        let mut sum = r * df[k as usize];
        // Unlike in xsf, track the absolute terms for the roundoff estimate in aswfa.
        let mut abs_sum = sum.abs();
        let mut sw = [0.0; 2];
        for i in k + 1..=nm {
            let d1 = 2.0 * f64::from(i) + f64::from(ip);
            let d2 = 2.0 * f64::from(m) + d1;
            let d3 = f64::from(i + m + ip) - 0.5;
            r = r * d2 * (d2 - 1.0) * f64::from(i) * (d3 + f64::from(k))
                / (d1 * (d1 - 1.0) * f64::from(i - k) * d3);
            let term = r * df[i as usize];
            if overflows_late(term, sum, sw) {
                break;
            }
            sum += term;
            abs_sum += term.abs();
            if last_terms(sum, sw) < sum.abs() * 1.0e-14 {
                break;
            }
            sw = [sw[1], sum];
        }
        let mut r1 = reg;
        for i in 2..=m + k {
            r1 *= f64::from(i);
        }
        ck[k as usize] = fac * sum / r1;
        if let Some(ref mut terms) = abs_ck {
            terms[k as usize] = fac.abs() * abs_sum / r1;
        }
    }
}

fn sdmn(m: i32, n: i32, c: f64, cv: f64, kd: i32, df: &mut [f64], allow_unit: bool) -> Status {
    // =====================================================
    // Purpose: Compute the expansion coefficients of the
    //          prolate and oblate spheroidal functions, dk
    // Input :  m  --- Mode parameter
    //          n  --- Mode parameter
    //          c  --- Spheroidal parameter
    //          cv --- Characteristic value
    //          KD --- Function code
    //                 KD=1 for prolate; KD=-1 for oblate
    // Output:  DF(k) --- Expansion coefficients dk;
    //                    DF(1), DF(2), ... correspond to
    //                    d0, d2, ... for even n-m and d1,
    //                    d3, ... for odd n-m
    // Return value:
    //          Status::OK
    //              Normal return.
    //          Status::NoMemory
    //              An internal memory allocation failed.
    //          Status::Other (unlike in xsf)
    //              Angular normalization failed. The coefficients have unit amplitude.
    // =====================================================

    // NOTE: `(int)` is UB in C++ if `0.5 * (n - m) + c` is NaN or out of the int range (g++ on
    // x86-64 gives INT_MIN, so nm + 2 < 0 and the allocations below fail with Status::NoMemory).
    // Here `as i32` saturates: NaN -> 0 (nm = 25, so it computes NaNs with Status::Ok), and
    // c >= 2^31 -> i32::MAX, so `25 + ...` overflows (panics in debug; wraps in release, after
    // which nm + 2 < 0 and the allocations fail with Status::NoMemory, like in C++).
    let nm = 25 + (0.5 * f64::from(n - m) + c) as i32;

    if c < 1e-10 {
        // NOTE: df[nm] is not written in this branch (it is in the other one), and sckb can read
        // it; the callers rswfp and rswfo pass an uninitialized `new T[200]` buffer.
        for i in 1..=nm {
            df[(i - 1) as usize] = 0.0;
        }
        df[((n - m) / 2) as usize] = 1.0;
        return Status::Ok;
    }

    let a = try_zeroed((nm + 2) as usize);
    let d = try_zeroed((nm + 2) as usize);
    let g = try_zeroed((nm + 2) as usize);
    let (Some(mut a), Some(mut d), Some(mut g)) = (a, d, g) else {
        return Status::NoMemory;
    };
    let cs = c * c * f64::from(kd);
    let ip = (n - m) % 2;

    for i in 1..=nm + 2 {
        let k = if ip == 0 { 2 * (i - 1) } else { 2 * i - 1 };

        let dk0 = f64::from(m + k);
        let dk1 = f64::from(m + k + 1);
        let dk2 = f64::from(2 * (m + k));
        let d2k = f64::from(2 * m + k);

        a[(i - 1) as usize] = (d2k + 2.0) * (d2k + 1.0) / ((dk2 + 3.0) * (dk2 + 5.0)) * cs;
        d[(i - 1) as usize] = dk0 * dk1
            + (2.0 * dk0 * dk1 - 2.0 * f64::from(m) * f64::from(m) - 1.0)
                / ((dk2 - 1.0) * (dk2 + 3.0))
                * cs;
        g[(i - 1) as usize] =
            f64::from(k) * (f64::from(k) - 1.0) / ((dk2 - 3.0) * (dk2 - 1.0)) * cs;
    }

    let mut fs = 1.0;
    let mut f1 = 0.0;
    let mut f0 = 1.0e-100;
    let mut kb = 0;
    // NOTE: df has 200 elements in aswfa and rswfo, so df[nm] is out of bounds (UB in C++) if nm >=
    // 200, i.e. for 0.5 * (n - m) + c >= 175. (Can't happen for c < 1e-10 above, as long as n - m
    // <= 198; but the `*_cv` public functions don't check n - m.)
    df[nm as usize] = 0.0;
    let mut fl = 0.0;

    for k in (1..=nm).rev() {
        let mut f = -((d[k as usize] - cv) * f0 + a[k as usize] * f1) / g[k as usize];
        // Unlike in xsf, compare the radial coefficients scaled such that the recurrence is
        // symmetric. For large m, the unscaled ones can grow on where it is unstable. The scaled
        // ones change sign (n - m)/2 times, apart from an alternating factor, and hardly ever above
        // the largest one, so for a rounded cv they may not grow on past that index.
        let (least, ratio) = if kd == 1 && allow_unit {
            ((n - m) / 2, (a[(k - 1) as usize] / g[k as usize]).sqrt())
        } else {
            (0, 1.0)
        };

        if k > least && f.abs() > ratio * df[k as usize].abs() {
            df[(k - 1) as usize] = f;
            f1 = f0;
            f0 = f;

            if f.abs() > 1.0e+100 {
                for k1 in k..=nm {
                    df[(k1 - 1) as usize] *= 1.0e-100;
                }
                f1 *= 1.0e-100;
                f0 *= 1.0e-100;
            }
        } else {
            kb = k;
            fl = df[k as usize];
            f1 = 1.0e-100;
            let mut f2 = -((d[0] - cv) / a[0]) * f1;
            df[0] = f1;

            if kb == 1 {
                fs = f2;
            } else if kb == 2 {
                df[1] = f2;
                fs = -((d[1] - cv) * f2 + g[1] * f1) / a[1];
            } else {
                df[1] = f2;

                for j in 3..=kb + 1 {
                    f = -((d[(j - 2) as usize] - cv) * f2 + g[(j - 2) as usize] * f1)
                        / a[(j - 2) as usize];
                    if j <= kb {
                        df[(j - 1) as usize] = f;
                    }
                    if f.abs() > 1.0e+100 {
                        // Unlike in xsf, keep the backward coefficient at kb on its
                        // original scale when the last forward term is held only in f.
                        for value in &mut df[..j.min(kb) as usize] {
                            *value *= 1.0e-100;
                        }
                        f *= 1.0e-100;
                        f2 *= 1.0e-100;
                    }
                    f1 = f2;
                    f2 = f;
                }
                fs = f;
            }
            break;
        }
    }

    // su1 = 0.0;  (dead store in C++)
    let mut r1 = 1.0;

    for j in m + ip + 1..=2 * (m + ip) {
        r1 *= f64::from(j);
    }
    let mut su1 = df[0] * r1;

    for k in 2..=kb {
        r1 = -r1 * (f64::from(k + m + ip) - 1.5) / (f64::from(k) - 1.0);
        su1 += r1 * df[(k - 1) as usize];
    }

    let mut su2 = 0.0;
    let mut sw = [0.0; 2];

    for k in kb + 1..=nm {
        if k != 1 {
            r1 = -r1 * (f64::from(k + m + ip) - 1.5) / (f64::from(k) - 1.0);
        }
        let term = r1 * df[(k - 1) as usize];
        if overflows_late(term, su2, sw) {
            break;
        }
        su2 += term;

        if last_terms(su2, sw) < su2.abs() * 1.0e-14 {
            break;
        }
        sw = [sw[1], su2];
    }
    let mut r3 = 1.0;

    for j in 1..=(m + n + ip) / 2 {
        r3 *= f64::from(j) + 0.5 * f64::from(n + m + ip);
    }
    let mut r4 = 1.0;

    for j in 1..=(n - m - ip) / 2 {
        r4 *= -4.0 * f64::from(j);
    }
    // Unlike in xsf, allow unit amplitude (Status::Other) if angular normalization fails.
    let den = fl * (su1 / fs) + su2;
    let scale = r3 / den / r4;
    let (s0, status) = if allow_unit && (den == 0.0 || kd == 1 && !scale.is_normal()) {
        (df[kb as usize].recip(), Status::Other)
    } else {
        (scale, Status::Ok)
    };

    for k in 1..=kb {
        df[(k - 1) as usize] *= fl / fs * s0;
    }
    for k in kb + 1..=nm {
        df[(k - 1) as usize] *= s0;
    }
    status
}

pub(crate) fn segv(m: i32, n: i32, c: f64, kd: i32, cv: &mut f64, eg: &mut [f64]) -> Status {
    // =========================================================
    // Purpose: Compute the characteristic values of spheroidal
    //          wave functions
    // Input :  m  --- Mode parameter
    //          n  --- Mode parameter
    //          c  --- Spheroidal parameter
    //          KD --- Function code
    //                 KD=1 for Prolate; KD=-1 for Oblate
    // Output:  CV --- Characteristic value for given m, n and c
    //          EG(L) --- Characteristic value for mode m and n'
    //                    ( L = n' - m + 1 )
    // Return value:
    //          Status::OK
    //              Normal return.
    //          Status::NoMemory
    //              An internal memory allocation failed.
    // =========================================================

    // eg[<=200] is supplied by the caller

    if c < 1e-10 {
        for i in 1..=(n - m + 1) {
            eg[(i - 1) as usize] = f64::from(i + m) * f64::from(i + m - 1);
        }
        *cv = eg[(n - m) as usize];
        return Status::Ok;
    }

    // Unlike in xsf, size the expansion buffers by the required term count.
    let nm = 10 + (0.5 * f64::from(n - m) + c) as i32;
    let a = try_zeroed(nm as usize);
    let b = try_zeroed(100);
    let cv0 = try_zeroed(100);
    let d = try_zeroed(nm as usize);
    let e = try_zeroed(nm as usize);
    let f = try_zeroed(nm as usize);
    let g = try_zeroed(nm as usize);
    let h = try_zeroed(100);

    let (
        Some(mut a),
        Some(mut b),
        Some(mut cv0),
        Some(mut d),
        Some(mut e),
        Some(mut f),
        Some(mut g),
        Some(mut h),
    ) = (a, b, cv0, d, e, f, g, h)
    else {
        return Status::NoMemory;
    };
    // NOTE: b, cv0 and h have 100 elements, so b[icm - 1] etc. are out of bounds (UB in C++) if
    // icm > 100, i.e. n - m >= 200 (the public callers require n - m <= 199).
    let icm = (n - m + 2) / 2;
    let cs = c * c * f64::from(kd);
    // k = 0;  (dead store in C++)
    for l in 0..=1 {
        for i in 1..=nm {
            let k = if l == 0 { 2 * (i - 1) } else { 2 * i - 1 };
            let dk0 = f64::from(m + k);
            let dk1 = f64::from(m + k + 1);
            let dk2 = f64::from(2 * (m + k));
            let d2k = f64::from(2 * m + k);
            a[(i - 1) as usize] = (d2k + 2.0) * (d2k + 1.0) / ((dk2 + 3.0) * (dk2 + 5.0)) * cs;
            d[(i - 1) as usize] = dk0 * dk1
                + (2.0 * dk0 * dk1 - 2.0 * f64::from(m) * f64::from(m) - 1.0)
                    / ((dk2 - 1.0) * (dk2 + 3.0))
                    * cs;
            g[(i - 1) as usize] =
                f64::from(k) * (f64::from(k) - 1.0) / ((dk2 - 3.0) * (dk2 - 1.0)) * cs;
        }
        for k in 2..=nm {
            e[(k - 1) as usize] = (a[(k - 2) as usize] * g[(k - 1) as usize]).sqrt();
            f[(k - 1) as usize] = e[(k - 1) as usize] * e[(k - 1) as usize];
        }
        f[0] = 0.0;
        e[0] = 0.0;
        let mut xa = d[(nm - 1) as usize] + e[(nm - 1) as usize].abs();
        let mut xb = d[(nm - 1) as usize] - e[(nm - 1) as usize].abs();
        let nm1 = nm - 1;
        for i in 1..=nm1 {
            let t = e[(i - 1) as usize].abs() + e[i as usize].abs();
            let mut t1 = d[(i - 1) as usize] + t;
            if xa < t1 {
                xa = t1;
            }
            t1 = d[(i - 1) as usize] - t;
            if t1 < xb {
                xb = t1;
            }
        }
        for i in 1..=icm {
            b[(i - 1) as usize] = xa;
            h[(i - 1) as usize] = xb;
        }
        for k in 1..=icm {
            for k1 in k..=icm {
                if b[(k1 - 1) as usize] < b[(k - 1) as usize] {
                    b[(k - 1) as usize] = b[(k1 - 1) as usize];
                    break;
                }
            }
            if k != 1 && h[(k - 1) as usize] < h[(k - 2) as usize] {
                h[(k - 1) as usize] = h[(k - 2) as usize];
            }
            let mut x1;
            loop {
                x1 = b[(k - 1) as usize].midpoint(h[(k - 1) as usize]);
                cv0[(k - 1) as usize] = x1;
                if ((b[(k - 1) as usize] - h[(k - 1) as usize]) / x1).abs() < 1e-14 {
                    break;
                }
                let mut j = 0;
                let mut s = 1.0;
                for i in 1..=nm {
                    if s == 0.0 {
                        s += 1e-30;
                    }
                    let t = f[(i - 1) as usize] / s;
                    s = d[(i - 1) as usize] - t - x1;
                    if s < 0.0 {
                        j += 1;
                    }
                }
                if j < k {
                    h[(k - 1) as usize] = x1;
                } else {
                    b[(k - 1) as usize] = x1;
                    if j >= icm {
                        b[(icm - 1) as usize] = x1;
                    } else {
                        if h[j as usize] < x1 {
                            h[j as usize] = x1;
                        }
                        if x1 < b[(j - 1) as usize] {
                            b[(j - 1) as usize] = x1;
                        }
                    }
                }
            }
            // Unlike in xsf, take the diagonal entry, the approximation of cv through c^2
            // (DLMF 30.3.8), which the omitted O(c^4) term changes by at most one ulp: the
            // bisection only resolves cv to a relative 1e-14, which sdmn amplifies by dividing
            // `d[k] - cv` by O(c^2).
            let dk = d[(k - 1) as usize];
            if cs * cs < f64::EPSILON * dk.abs() {
                x1 = dk;
            }
            cv0[(k - 1) as usize] = x1;
            let mut index = 0;
            if l == 0 {
                index = 2 * k - 2;
            }
            if l == 1 {
                index = 2 * k - 1;
            }
            // boundary check
            if index > n - m {
                break;
            }
            eg[index as usize] = cv0[(k - 1) as usize];
        }
    }
    *cv = eg[(n - m) as usize];
    Status::Ok
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn oblate_derivative_sensitive_to_cv() {
        let c = 11.002_875_715_494_156;
        let x = 0.004_807_324_151_057_278;
        let mut df = [0.0; 200];
        sdmn(11, 15, c, crate::oblate_segv(11, 15, c), -1, &mut df, true);
        let derivative = |x, first_kind_only| {
            let mut d = 0.0;
            rmn1(11, 15, c, x, -1, first_kind_only, &df, &mut 0.0, &mut d);
            d
        };
        // Sensitivity to cv rules out the termwise derivative at x. Only R1 switches at the R2
        // cutoff, and both switch just below it.
        assert_eq!(derivative(x, true), derivative(x, false));
        let cutoff = f64::EPSILON.sqrt().sqrt();
        assert_ne!(derivative(cutoff, true), derivative(cutoff, false));
        assert_eq!(derivative(cutoff.next_down(), true), derivative(cutoff.next_down(), false));
    }

    #[test]
    fn cancelling_equatorial_norm() {
        // P_0(0) = 1 and P_2(0) = -1/2 leave only 5e-11 in the denominator.
        let df = [1.0, 2.0 + 1e-10];
        let seed = rmn_equator(0, 2, 1.0, 2.0, true, HALF_PRECISION, &df);
        assert!(seed.is_none());
    }

    #[test]
    fn truncated_equatorial_y() {
        let mut df = [0.0; 200];
        sdmn(40, 40, 0.01, crate::prolate_segv(40, 40, 0.01), 1, &mut df, false);
        let seed = rmn_equator(40, 40, 0.01, 2.0, true, HALF_PRECISION, &df[..25]);
        assert!(seed.is_none());
    }
}
