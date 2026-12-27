//! Spheroidal wave functions, translated into pure Rust from `xsf/specfun/specfun.h`
//! (scipy/xsf@370171f).

use core::array::from_fn;
use core::f64::consts::{E, FRAC_PI_2};
use core::slice::from_mut;

use super::{SPHJ_TINY, Status, lpmns, lqmns, sphj, sphy, try_zeroed};
use crate::utils::{neg_one_pow, pow2};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, ldexp_f64};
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
    //          x  --- Argument of angular function, 0 <= x < 1.0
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
    // ===========================================================

    const N: i32 = 200;
    // Unlike in xsf, size df by what sdmn writes.
    let Some(mut df) = try_zeroed(coefficient_count(m, n, c)) else {
        return Status::NoMemory;
    };
    let ip = (n - m) % 2;
    // For c < 1e-10, sdmn ignores cv.
    let can_expand = m < N && c >= 1e-10 && kd == -1;
    let status = sdmn(m, n, c, cv, kd, &mut df, kd == 1 || can_expand);
    if status == Status::NoMemory {
        return Status::NoMemory;
    }
    // Unlike in xsf, don't sum the coefficients of sckb next to x = 1. They cancel for large c.
    if kd == 1 {
        let df = (status == Status::Ok).then_some(&*df);
        (*s1f, *s1d) = aswfa_prolate(m, n, c, cv, df, x);
        return Status::Ok;
    }
    // Unlike in xsf, if S grows from zero, expand it there up to where it stops growing, and match
    // the Ferrers sum there, since the sum that normalizes df at zero can cancel or overflow.
    let grows = can_expand && cv < f64::from(m * m);
    let unit = if status == Status::Other || grows {
        let t = x.min(oblate_growth_end(m, c, cv));
        let unit = growth_unit(x);
        let grown = aswfa_from_zero(m, n, -c, cv, t, unit);
        if let Some((f, d)) = grown
            && t == x
        {
            // Keep the parity zero positive at the origin.
            (*s1f, *s1d) = (f / unit + 0.0, d / unit + 0.0);
            return Status::Ok;
        }
        match_ferrers(m, ip, &mut df, t, grown, unit)
    } else {
        1.0
    };
    // Unlike in xsf, sum phase-free Ferrers functions.
    (*s1f, *s1d, ..) = ferrers_sum(m, ip, &df, x, 1.0 / unit);
    Status::Ok
}

/// Number of expansion coefficients from `sdmn` and `sckb`.
fn coefficient_count(m: i32, n: i32, c: f64) -> usize {
    26 + (0.5 * f64::from(n - m) + c.max(0.0)) as usize
}

/// Sums of the Ferrers functions without phase (DLMF 30.8.1) times the power of two `scale`: S, its
/// derivative, and the sums of their absolute terms. NaN if all coefficients underflow or an
/// allocation fails.
fn ferrers_sum(m: i32, ip: i32, df: &[f64], x: f64, scale: f64) -> (f64, f64, f64, f64) {
    let terms = (m + ip..).step_by(2).zip(df);
    let last = terms.clone().filter(|(_, a)| **a != 0.0).last();
    let buffers = last.and_then(|(l, _)| {
        let len = l as usize + 2;
        Some((l, try_zeroed(len)?, try_zeroed(len)?))
    });
    let Some((last, mut pm, mut pd)) = buffers else {
        return (f64::NAN, f64::NAN, f64::NAN, f64::NAN);
    };
    let exponent = lpmns(m, last, x, &mut pm, &mut pd);
    let (f, d, af, ad) = terms.take_while(|&(l, _)| l <= last).fold(
        (0.0, 0.0, 0.0, 0.0),
        |(f, d, af, ad), (l, a)| {
            let (v, dv) = (a * pm[l as usize], a * pd[l as usize]);
            (f + v, d + dv, af + v.abs(), ad + dv.abs())
        },
    );
    // Combine the powers of two, since each could overflow or underflow.
    let exponent = exponent + scale.log2() as i32;
    let rescale = |v| ldexp_f64(v, exponent);
    (rescale(f), rescale(d), rescale(af), rescale(ad))
}

/// Prolate S and its derivative for `0 <= x < 1`, from the expansion coefficients of `sdmn`, if it
/// could normalize them.
fn aswfa_prolate(m: i32, n: i32, c: f64, cv: f64, df: Option<&[f64]>, x: f64) -> (f64, f64) {
    // sdmn ignores cv for c < 1e-10.
    let (c, cv) = if c < 1e-10 {
        (0.0, f64::from(n) * f64::from(n + 1))
    } else {
        (c, cv)
    };
    let odd = (n - m) % 2;
    let sum = |x| {
        let (f, d, af, ad) = ferrers_sum(m, odd, df?, x, 1.0);
        (f.is_finite() && d.is_finite()).then_some((f, d, af, ad))
    };
    let t = prolate_decay_start(m, c, cv);
    // The sums cancel where S decays.
    if let Some((f, d, af, ad)) = sum(x)
        && (x <= t || keeps(f, af) && keeps(d, ad))
    {
        return (f, d);
    }
    // The Ferrers functions or their coefficients can overflow for large m, unlike S at zero.
    let from_zero = |x| aswfa_from_zero(m, n, c, cv, x, 1.0);
    let pair = if x <= t {
        from_zero(x)
    } else {
        sum(t)
            .map(|(f, ..)| f)
            .or_else(|| from_zero(t).map(|(f, _)| f))
            .and_then(|f_t| prolate_aswfa_continued(m, n, c, cv, x, t, f_t))
    };
    pair.unwrap_or((f64::NAN, f64::NAN))
}

/// S and its derivative times `unit` at `0 <= x < 1`, continued from zero. The oblate one has a
/// negative `c`.
fn aswfa_from_zero(m: i32, n: i32, c: f64, cv: f64, x: f64, unit: f64) -> Option<(f64, f64)> {
    let s = f64::from(m);
    // Both S(0) and g(x) / g(0) can be close to overflow, so include the factor (1 - x^2)^(m/2).
    let half = ((1.0 - x) * (1.0 + x)).powf(0.25 * s);
    let start = unit * ferrers_origin(m, n) * half * half;
    let at_zero = [(start, 0.0), (0.0, start)][((n - m) % 2) as usize];
    let g = spheroidal_taylor(s, c, cv, x, 0.0, at_zero, 1, |x| {
        // Step at most 1/8 of the radius of convergence, and one radian where S oscillates, since
        // |cv| <= n(n + 1) + c^2 (DLMF 30.3.2-4), but always move next to 1.
        let p = (x - 1.0) * (x + 1.0);
        let step = ((1.0 - x) / 8.0).min((-p).sqrt() / c.hypot(f64::from(n) + 1.0));
        (x, p, step.max(f64::EPSILON))
    })?;
    angular_pair(m, x, x, 1.0, g)
}

/// S = norm ((1 - x^2) / (1 - t^2))^(m/2) g and its derivative, from g and its derivative.
fn angular_pair(m: i32, x: f64, t: f64, norm: f64, (g, dg): (f64, f64)) -> Option<(f64, f64)> {
    let s = f64::from(m);
    let z = (1.0 - x) * (1.0 + x);
    let half = (z / ((1.0 - t) * (1.0 + t))).powf(0.25 * s);
    let scaled = |g: f64| norm * (g * half) * half;
    let (f, d) = (scaled(g), scaled(dg - s * x / z * g));
    (f.is_finite() && d.is_finite()).then_some((f, d))
}

/// The point after which the prolate S decays towards x = 1: the root t of (cv - c^2 t^2) (1 - t^2)
/// = (m + 1)^2, or a point up to which it only decays by a small factor.
fn prolate_decay_start(m: i32, c: f64, cv: f64) -> f64 {
    // With m^2 it is the turning point of DLMF 30.2.1. For m = 0, S next to 1 is like J0, whose
    // argument is 1 here.
    let m1 = f64::from(m) + 1.0;
    let q = cv - m1 * m1;
    let c2 = c * c;
    if q > 0.0 {
        (2.0 * q / (c2 + cv + (c2 - cv).hypot(2.0 * c * m1))).sqrt()
    } else {
        // S is about exp(-(m^2 + c^2)^(1/2) x^2 / 2) there.
        (m1 + c).sqrt().recip()
    }
}

/// Prolate S and its derivative at `t <= x < 1`, given S at t.
fn prolate_aswfa_continued(
    m: i32,
    n: i32,
    c: f64,
    cv: f64,
    x: f64,
    t: f64,
    f_t: f64,
) -> Option<(f64, f64)> {
    let s = f64::from(m);
    let series = |x| prolate_endpoint_series(m, n, c, cv, x);
    let (.., reaches_t) = series(t);
    // If the series cancels at t, use it up to where the ratio of its first terms is about 1/4 for
    // either coefficient of its recurrence, and continue it from there, since it grows towards t.
    // For cv < c^2 the terms keep their sign up to k = (c^2 - cv) / (4 c), which covers the largest
    // ones at k = c z / 2 up to twice the z used here.
    let near = ((s + 1.0).sqrt() / c)
        .max((1.0 - cv / (c * c)) / 4.0)
        .min((s + 1.0) / (cv - c * c).max(0.0));
    let join = if reaches_t {
        t
    } else {
        t.max((1.0 - near.min(1.0)).sqrt())
    };
    // g grows by at most e^c, which overflows for c > 709. S(t) / g(t) can overflow for smaller c.
    let scale = (600.0 - c).exp();
    let start = |x| {
        let (g, dg, _) = series(x);
        (scale * g, scale * dg)
    };
    let inward = |from, to, at| {
        spheroidal_taylor(s, c, cv, to - 1.0, from - 1.0, at, 1, |u| offset_geometry(u, n, c))
    };
    // Pass x on the way to t if it is inside.
    let inner = x.min(join);
    let at_inner = inward(join, inner, start(join))?;
    let (g_t, _) = inward(inner, t, at_inner)?;
    let (g, dg) = if x > join { start(x) } else { at_inner };
    angular_pair(m, x, t, f_t / g_t, (g, dg))
}

/// g = S / (1 - x^2)^(m/2) and its derivative from the prolate power series in 1 - x^2 with
/// constant term 1, and whether its terms don't cancel.
fn prolate_endpoint_series(m: i32, n: i32, c: f64, cv: f64, x: f64) -> (f64, f64, bool) {
    let p = (n - m) % 2;
    let z = (1.0 - x) * (1.0 + x);
    let lambda = cv - c * c;
    let (mut prev, mut term) = (0.0_f64, 1.0_f64);
    let (mut sum, mut deriv, mut abs) = (1.0, 0.0, 1.0);
    // Equate powers in S = (1-x^2)^(m/2) x^p sum a_k z^k (DLMF 30.2.1). For the exact cv the sum is
    // entire in z, and for a rounded one the late terms shrink at least like z^k.
    for k in 1..=f64::MANTISSA_DIGITS.cast_signed() + (n - m) / 2 + c as i32 {
        let l = f64::from(m + p + 2 * k - 2);
        let next = (l * (l + 1.0) - lambda) * z * term - (c * z).powi(2) * prev;
        (prev, term) = (term, next / (4.0 * f64::from(k) * f64::from(k + m)));
        sum += term;
        abs += term.abs();
        deriv += f64::from(k) * term / z;
        if f64::from(k) * prev.abs().max(term.abs()) <= f64::EPSILON * sum.abs() {
            break;
        }
    }
    let v = x.powi(p);
    let dg = f64::from(p) * sum - 2.0 * x * v * deriv;
    (v * sum, dg, keeps(sum, abs))
}

/// Scale of the oblate functions continued from zero to `x >= 0`, since S grows by up to e^(c x)
/// for c up to 1100, and the radial functions can grow by more than the f64 range.
fn growth_unit(x: f64) -> f64 {
    pow2((-700.0 * x.min(1.0)) as i32)
}

/// Scale df such that the Ferrers sum at t matches `grown`, which is `unit` times S and its
/// derivative there. Returns the resulting scale of S: 1, or `unit` if S(t) is too large.
fn match_ferrers(
    m: i32,
    ip: i32,
    df: &mut [f64],
    t: f64,
    grown: Option<(f64, f64)>,
    unit: f64,
) -> f64 {
    let (g, dg, ..) = ferrers_sum(m, ip, df, t, 1.0);
    let ratio = grown.map_or(f64::NAN, |(f, d)| if f == 0.0 { d / dg } else { f / g });
    let (scale, unit) = if ratio.abs() < 1.0 {
        (ratio / unit, 1.0)
    } else {
        (ratio, unit)
    };
    for a in df {
        *a *= scale;
    }
    unit
}

/// Oblate S and its derivative times `unit`, from the power series at zero, or continued from there
/// if that cancels.
fn aswfa_growing(m: i32, n: i32, c: f64, cv: f64, x: f64, unit: f64) -> Option<(f64, f64)> {
    let ip = (n - m) % 2;
    let x1 = (1.0 - x) * (1.0 + x);
    let z = x * x;
    // Equate powers in S = (1-x^2)^(m/2) x^ip sum a_k z^k (DLMF 30.2.1).
    let c2z = c * c * z;
    let nm = 40 + (n - m) / 2 + c as i32;
    let (mut prev, mut term) = (0.0_f64, unit);
    let (mut sum, mut deriv, mut abs) = (term, 0.0, term);
    for k in 1..=nm {
        let j = 2 * k + ip;
        let l = f64::from(m + j - 2);
        // a_k z^(k - 1)
        let next = ((l * (l + 1.0) - cv) * term - c2z * prev) / f64::from(j * (j - 1));
        deriv += f64::from(k) * next;
        (prev, term) = (term, next * z);
        sum += term;
        abs += term.abs();
        if f64::from(k) * prev.abs().max(term.abs()) <= f64::EPSILON * sum.abs() {
            break;
        }
    }
    let v = x.powi(ip);
    let (mut g, mut dg) = (v * sum, f64::from(ip) * sum + 2.0 * x * v * deriv);
    // An eigenvalue is at least m (m + 1) - c^2 (DLMF 30.3.2), and for smaller cv the steps have no
    // lower limit.
    if !keeps(sum, abs) && cv >= -c * c {
        // Step at most 1/8 of the radius of convergence and one radian at the local wavenumber.
        let start = if ip == 0 { (unit, 0.0) } else { (0.0, unit) };
        let m = f64::from(m);
        (g, dg) = spheroidal_taylor(m, -c, cv, x, 0.0, start, 1, |at| {
            let p = (at - 1.0) * (at + 1.0);
            let wave = cv + (c * at).powi(2) + m * m / p;
            (at, p, ((1.0 - at) / 8.0).min((-p / wave.abs()).sqrt()))
        })?;
    }
    let scale = ferrers_origin(m, n) * x1.powf(0.5 * f64::from(m));
    let (f, d) = (scale * g, scale * (dg - f64::from(m) * x / x1 * g));
    (f.is_finite() && d.is_finite()).then_some((f, d))
}

/// The value (n - m even) or slope at zero of the Ferrers function without phase (DLMF 14.5.1-2).
fn ferrers_origin(m: i32, n: i32) -> f64 {
    let mut origin = neg_one_pow((n - m) / 2);
    for k in 1..=(n + m + (n - m) % 2) / 2 {
        origin *= f64::from(2 * k - 1);
        if 2 * k <= n - m {
            origin /= f64::from(2 * k);
        }
    }
    origin
}

/// Where the oblate S stops growing from zero: the first root t of (cv + c^2 t^2) (1 - t^2) = m^2
/// (DLMF 30.2.1), or the maximum of the left side.
fn oblate_growth_end(m: i32, c: f64, cv: f64) -> f64 {
    let c2 = c * c;
    let gap = f64::from(m * m) - cv;
    let sum = c2 - cv;
    let root = (sum * sum - 4.0 * c2 * gap).max(0.0).sqrt();
    (2.0 * gap / (sum + root))
        .min(0.5 * sum / c2)
        .max(0.0)
        .sqrt()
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
    let (su0, _) = rmn_norm(m, n, nm, df, r);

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

// Unlike in xsf, return only the sum qs0, and the factor by which it amplifies rounding errors.
fn qstar(m: i32, n: i32, ck: &[f64]) -> Option<(f64, f64)> {
    let len = m as usize + 1;
    let (mut ap, mut magnitude) = (try_zeroed(len)?, try_zeroed(len)?);
    let ip = i32::from((n - m) != 2 * ((n - m) / 2));
    let mut r = 1.0 / (ck[0] * ck[0]);
    ap[0] = r;

    // Unlike in xsf, square the series of ck once.
    let square = |l: usize| (0..=l).fold(0.0, |sk, k| sk + ck[k] * ck[l - k]);
    let squares: Vec<f64> = (0..len).map(square).collect();
    for i in 1..len {
        let mut s = 0.0;
        for l in 1..=i {
            let term = squares[l] * ap[i - l];
            s += term;
            magnitude[i] += term.abs();
        }
        ap[i] = -r * s;
    }
    let mut qs0 = ap[m as usize];

    // Unlike in xsf, update the product r for each l.
    r = 1.0;
    for l in 1..=m {
        r = r * (2.0 * f64::from(l) + f64::from(ip)) * (2.0 * f64::from(l) - 1.0 + f64::from(ip))
            / ((2.0 * f64::from(l)) * (2.0 * f64::from(l)));
        qs0 += ap[(m - l) as usize] * r;
    }
    // ap has the coefficients of 1 / (sum_k ck x^k)^2, so rounding errors in s add their
    // convolution with ap.
    let error = |i: i32| ap[(m - i) as usize].abs() * magnitude[i as usize];
    let amplification = 1.0 + (1..=m).map(error).sum::<f64>() / qs0.abs();
    Some((qs0, amplification))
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

/// The power of 2 that scales `v` to about 1.
fn scale_to_one(v: f64) -> f64 {
    pow2(-v.abs().log2().clamp(-1000.0, 1000.0) as i32)
}

/// First weight of the Bessel sums, up to a factor that drops out: `(2m + ip)!`.
fn bessel_weight(m: i32, ip: i32, nm: i32, df: &[f64], kd: i32) -> f64 {
    let reg = if m + nm > 80 { 1.0e-200 } else { 1.0 };
    if kd == 1 {
        // Unlike in xsf, leave out the factorial, since it can overflow.
        return reg;
    }
    // Unlike in xsf, scale by a power of 2 so that the coefficients can't make a term overflow, and
    // leave out the factorial if it could with the largest weight.
    let largest = df.iter().fold(f64::MIN_POSITIVE, |max, d| max.max(d.abs()));
    let reg = reg * scale_to_one(largest);
    // The weight of degree l is (l + m)! / (l - m)!.
    let weight = |l: i32| (l - m + 1..=l + m).fold(reg, |r, j| r * f64::from(j));
    if weight(m + ip + 2 * nm).is_finite() {
        weight(m + ip)
    } else {
        reg
    }
}

/// Number of terms of the Bessel and Legendre sums, less than the length of `df`.
fn term_count(m: i32, n: i32, c: f64) -> i32 {
    // NOTE: `(int)c` is UB in C++ for NaN or |c| >= 2^31 (g++ on x86-64 gives INT_MIN, so the count
    // is negative and all sums are empty); `as i32` saturates (NaN -> 0, +inf -> i32::MAX, after
    // which the addition overflows).
    25 + (n - m) / 2 + c as i32
}

/// Size of the last two terms of a sum, from the partial sums before them.
// Unlike in xsf, a sum doesn't end at one negligible term, since its expansion coefficient can be
// next to a zero. The next one isn't then (DLMF 30.8.4).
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
        if overflows_late(term, suc, sw) {
            break;
        }
        suc += term;
        abs_sum += term.abs();
        if k > nm1 && last_terms(suc, sw) < suc.abs() * R2_SERIES_EPS {
            break;
        }
        sw = [sw[1], suc];
    }
    (suc, suc.abs() / abs_sum)
}

/// Sum of `df` times Bessel functions or their derivatives `bessel(l)` up to order `last`, for the
/// first weight `r`; the sum of its absolute terms; and a bound on its last term.
fn bessel_sum(
    m: i32,
    n: i32,
    df: &[f64],
    mut r: f64,
    last: i32,
    bessel: impl Fn(i32) -> f64,
) -> (f64, f64, f64) {
    let nm1 = (n - m) / 2;
    let ip = (n - m) % 2;
    r *= neg_one_pow(nm1);
    let (mut sum, mut abs_sum, mut bound) = (0.0, 0.0, 0.0);
    let (mut d0, mut f0) = (0.0_f64, 0.0_f64);
    for (k, &d) in (1..).zip(df) {
        let l = m + 2 * k - 2 + ip;
        if l > last {
            break;
        }
        if k > 1 {
            r = -r * (f64::from(m + k) - 1.0) * (f64::from(m + k + ip) - 1.5)
                / (f64::from(k) - 1.0)
                / (f64::from(k + ip) - 1.5);
        }
        // `r * d` can underflow where a function of the second kind is large.
        let product = |d: f64, f: f64| {
            if f.abs() > 1.0 {
                r * (d * f)
            } else {
                r * d * f
            }
        };
        let f = bessel(l);
        let term = product(d, f);
        sum += term;
        abs_sum += term.abs();
        // Unlike in xsf, don't stop at a negligible term, since each of its factors can be next to
        // a zero. The factor before it isn't then (DLMF 30.8.4, 10.51.1).
        bound = product(d0.max(d.abs()), f0.max(f.abs())).abs();
        if k > nm1 && bound < sum.abs() * R2_SERIES_EPS {
            break;
        }
        (d0, f0) = (d.abs(), f.abs());
    }
    (sum, abs_sum, bound)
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

fn rmn1(m: i32, n: i32, c: f64, x: f64, kd: i32, df: &[f64]) -> (f64, f64, bool) {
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
    //              j_n(c x) underflows, or a sum loses digits.
    //
    // Routine called:
    //          SPHJ for computing the spherical Bessel
    //          functions of the first kind
    // =======================================================

    let ip = (n - m) % 2;
    let nm = term_count(m, n, c);
    let nm2 = 2 * nm + m;
    // Unlike in xsf, size the buffers by what sphj writes.
    let (Some(mut dj), Some(mut sj)) = (try_zeroed(nm2 as usize + 1), try_zeroed(nm2 as usize + 1))
    else {
        return (f64::NAN, f64::NAN, false);
    };
    let mut r0 = bessel_weight(m, ip, nm, df, kd);
    let (suc, norm_kept) = rmn_norm(m, n, nm, df, r0);
    // Unlike in xsf, don't return zero if the normalization overflows.
    let suc = if suc.is_finite() { suc } else { f64::NAN };

    // Unlike in xsf, scale the normalization by a power of 2 to about 1, so that the terms don't
    // underflow before R1 does.
    let unit = scale_to_one(suc);
    r0 *= unit;
    if x == 0.0 {
        // Unlike in xsf, take the limit of the Bessel sum, where only j_(m+ip) contributes (DLMF
        // 10.52.1), instead of its ratio to S(0), which cancels for large c.
        let first = (0..m + ip)
            .fold(neg_one_pow((n - m) / 2) * r0 * df[0], |v, j| v * (c / f64::from(2 * j + 3)))
            / (suc * unit);
        (*r1f, *r1d) = if ip == 0 { (first, 0.0) } else { (0.0, first) };
        return if norm_kept >= CONTINUE_LEAST_KEPT {
            Status::Ok
        } else {
            Status::Other
        };
    }

    let cx = c * x;
    let mut last = nm2;
    // Unlike in xsf, don't use sphj for a tiny nonzero cx, where it returns its values at zero.
    if cx > 0.0 && cx < SPHJ_TINY {
        last = -1;
    } else {
        sphj(Dd::from(c) * x, nm2, &mut last, &mut sj, &mut dj);
    }
    // Unlike in xsf, compute the orders without half the digits below where sphj truncates, and the
    // truncated ones, one by one.
    if last < nm2 {
        let end = sj[last.max(0) as usize].abs();
        last = (0..=last)
            .rfind(|&l| end <= HALF_PRECISION * sj[l as usize].abs())
            .unwrap_or(-1);
    }
    let bessel = |l: i32| {
        if l <= last {
            sj[l as usize]
        } else {
            crate::sph_bessel_j(i64::from(l), cx)
        }
    };
    let even_oblate = kd == -1 && ip == 0 && cx > 0.0;
    // Unlike in xsf, cancel -m/x termwise and retain m*x/(1 + x^2) (DLMF 30.11.3, 10.51.2), since
    // R1' = O(x) for even oblate modes (DLMF 30.14.7).
    let bessel_prime = |l: i32| {
        if even_oblate {
            f64::from(l - m) * bessel(l) / cx - bessel(l + 1)
        } else if l <= last {
            dj[l as usize]
        } else {
            crate::sph_bessel_j_prime(i64::from(l), cx)
        }
    };
    let a0 = one_minus_inv_square(kd, x).powf(0.5 * f64::from(m)) / (suc * unit);
    let df = &df[..nm as usize];
    let (sum, abs_sum, _) = bessel_sum(m, n, df, r0, nm2, bessel);
    *r1f = sum * a0;
    let b0 = if even_oblate {
        f64::from(m) * x * *r1f / (1.0 + x * x)
    } else {
        f64::from(kd * m) / x.powf(3.0) / one_minus_inv_square(kd, x) * r1f
    };

    let (sud, abs_sud, _) = bessel_sum(m, n, df, r0, nm2, bessel_prime);
    let magnitude = abs_sum + abs_sud;
    let kept = (sum.abs() + sud.abs()) / magnitude;
    *r1d = b0 + a0 * c * sud;
    // Unlike in xsf, report a sum that loses digits, also by underflow. The oblate one may lose one
    // more digit, since continuing R1 takes longer.
    let least_kept = if kd == 1 {
        SERIES_LEAST_KEPT
    } else {
        CONTINUE_LEAST_KEPT
    };
    // The prolate R1 and its slope have at most the size of (1 - 1/x^2)^(m/2 - 1) times the terms.
    let power = one_minus_inv_square(kd, x).powf(0.5 * f64::from(m) - 1.0);
    let underflows = kd == 1 && power * magnitude == 0.0;
    let accurate = (last >= n || bessel(n) != 0.0)
        && norm_kept >= least_kept
        && kept >= least_kept
        && ((f64::EPSILON * magnitude).is_normal() && a0.is_normal() || underflows);
    if accurate { Status::Ok } else { Status::Other }
}

// One decimal digit of slack when comparing independent expansions at series precision.
const R2_SERIES_EPS: f64 = 1e-14;
const R2_CONTINUE_TOL: f64 = 10.0 * R2_SERIES_EPS;
// Fraction of its terms that a sum must keep for these precisions.
const SERIES_LEAST_KEPT: f64 = f64::EPSILON / R2_SERIES_EPS;
const CONTINUE_LEAST_KEPT: f64 = f64::EPSILON / R2_CONTINUE_TOL;

/// Whether a sum with the given sum of absolute terms keeps the series precision.
fn keeps(sum: f64, abs_sum: f64) -> bool {
    abs_sum * SERIES_LEAST_KEPT < sum.abs()
}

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

    let ip = (n - m) % 2;
    let nm = term_count(m, n, c);
    let order = 2 * nm + m;
    let mut nm2 = order;
    // Unlike in xsf, size the buffers by what sphy writes.
    let (Some(mut sy), Some(mut dy)) = (try_zeroed(nm2 as usize + 1), try_zeroed(nm2 as usize + 1))
    else {
        return Status::NoMemory;
    };
    sphy(Dd::from(c) * x, order, &mut nm2, &mut sy, &mut dy);
    let r0 = bessel_weight(m, ip, nm, df, kd);
    let (suc, kept) = rmn_norm(m, n, nm, df, r0);
    // Unlike in xsf, report severe cancellation in the normalization shared with kmn.
    *cancels = kept < CONTINUE_LEAST_KEPT;

    let a0 = one_minus_inv_square(kd, x).powf(0.5 * f64::from(m)) / suc;
    // Unlike in xsf, don't return zero if the factor underflows, since R2 can overflow then.
    let a0 = if kd == 1 && !a0.is_normal() {
        f64::NAN
    } else {
        a0
    };
    let df = &df[..nm as usize];
    // Unlike in xsf, stop at the highest order nm2 that sphy computed without overflow, instead of
    // summing higher orders.
    let (sum, _, eps1) = bessel_sum(m, n, df, r0, nm2, |l| sy[l as usize]);

    // NOTE: `(int)` of NaN or +-inf is UB (see `int_x86`), and reachable here, e.g. when `*R2f`
    // overflows, as for `c == 0`, so that in xsf rswfp/rswfo skip rmn2sp/rmn2so, which would
    // otherwise return NaN or 1e300. Here, rswfp and rswfo check the Wronskian instead.
    let id1 = int_x86((eps1 / sum.abs() + eps).log10());
    *r2f = sum * a0;

    // On page 584 of "Computation of Special functions" by Shanjie Zhang
    // and Jian-Ming Jin, there is a comment next to this code that says
    // this condition indicates that convergence is not achieved, so we
    // return Status::Other in addition to setting *Id = 10.  But the
    // functions that call rmn2l (namely rswfp and rswfo) will actually
    // look at the value of Id to check for convergence; the returned
    // Status value is only checked for the occurrence of Status::NoMemory.
    if nm2 < order && !(eps1 < sum.abs() * eps) {
        *id = 10;
        return Status::Other;
    }

    let b0 = f64::from(kd * m) / x.powf(3.0) / one_minus_inv_square(kd, x) * (*r2f);
    // Unlike in xsf, stop below a truncated nm2, since dy[nm2] can overflow.
    let last = if nm2 < order { nm2 - 1 } else { nm2 };
    let (sud, _, eps2) = bessel_sum(m, n, df, r0, last, |l| dy[l as usize]);

    *r2d = b0 + a0 * c * sud;
    // NOTE: same `(int)` of NaN or +-inf as for id1 above
    let id2 = int_x86((eps2 / sud.abs() + eps).log10());
    *id = if id1 > id2 { id1 } else { id2 };
    Status::Ok
}

/// Oblate R2' at zero if n - m is even, or else R2; the ratio of the other part to it; and the
/// factor by which that ratio amplifies rounding errors.
fn rmn2so(m: i32, n: i32, c: f64, cv: f64, df: &[f64]) -> Option<(f64, f64, f64)> {
    let mut ck1 = 0.0;
    // Unlike in xsf, size the buffers by what qstar reads and kmn writes.
    let (mut ck, mut dn) = (try_zeroed(m as usize + 1)?, try_zeroed(df.len() + m as usize)?);
    sckb(m, n, c, df, &mut ck);
    let status = kmn(m, n, c, cv, -1, df, &mut dn, &mut ck1, &mut 0.0);
    (status == Status::Ok).then_some(())?;
    let (qs0, amplification) = qstar(m, n, &ck)?;

    // Unlike in xsf, use the sdmn normalization and the Wronskian at zero. sdmn fixes the angular
    // value or slope to the phase-free Ferrers value (DLMF 14.5.1-2). The part of R2 with the
    // parity opposite to n - m follows from R1 R2' - R1' R2 = 1 / c (DLMF 30.11.7).
    let origin = ferrers_origin(m, n);
    let other = neg_one_pow(n - m) * ck1 / (c * origin);
    Some((other, -FRAC_PI_2 * origin * qs0 * origin, amplification))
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
    rmn_taylor(m, c, cv, x - 1.0, start - 1.0, y, dy, 1, |t| offset_geometry(t, n, c))
}

/// x, x^2 - 1 and the step limit of `spheroidal_taylor` at the offset `t = x - 1`.
fn offset_geometry(t: f64, n: i32, c: f64) -> (f64, f64, f64) {
    // Step at most |x - 1|/8 and one radian at the local wavenumber (DLMF 30.13.9). Without
    // oscillation, step at most four decay lengths, since cv <= n(n + 1) + c^2 (DLMF 30.3.3-4).
    let p = t * (2.0 + t);
    let x = 1.0 + t;
    let step = p.abs().sqrt() * (1.0 / (c * x)).min(4.0 / c.hypot(f64::from(n) + 1.0));
    (x, p, (t.abs() / 8.0).min(step))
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

pub(crate) fn rswfp(m: i32, n: i32, c: f64, x: f64, cv: f64, kf: i32) -> Option<(f64, f64)> {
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
    // Return value (unlike in xsf):
    //          The radial function and its derivative, or None if an
    //          internal memory allocation failed.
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
    let mut df = try_zeroed(coefficient_count(m, n, c))?;
    // Unlike in xsf, allow unit amplitude, since the scale drops out.
    if sdmn(m, n, c, cv, 1, &mut df, true) == Status::NoMemory {
        return None;
    }

    if kf != 2 {
        match prolate_r1(m, n, c, x, &df, r1f, r1d) {
            Status::NoMemory => return Status::NoMemory,
            // Unlike in xsf, continue R1 from zero where the sums lose digits.
            Status::Other => {
                if let Some(pair) = rmn1_by_wronskian(m, n, c, x, cv, &df) {
                    (*r1f, *r1d) = pair;
                }
            },
            Status::Ok => {},
        }
    }
    let (f, d, accurate) = prolate_r1(m, n, c, x, &df);
    // Unlike in xsf, use the Wronskian where the sums lose digits.
    if !accurate && let Some(pair) = rmn1_by_wronskian(m, n, c, x, cv, &df) {
        return Some(pair);
    }
    Some((f, d))
}

/// Prolate R2 and its derivative. `None` if an allocation fails.
fn prolate_r2(m: i32, n: i32, c: f64, x: f64, cv: f64, df: &[f64]) -> Option<(f64, f64)> {
    let (mut r2f, mut r2d) = (f64::NAN, f64::NAN);
    // NOTE: `id` is uninitialized in the C++, but always written by rmn2l before it's read.
    let mut id = 0;
    let mut cancels = false;
    if rmn2l(m, n, c, x, 1, df, &mut r2f, &mut r2d, &mut id, &mut cancels) == Status::NoMemory {
        return None;
    }
    // Unlike in xsf, try the equator even for a converged series if its normalization cancels.
    if cancels && let Some(pair) = rmn2_equator(m, n, c, x, cv, df) {
        return Some(pair);
    }
    let (r1f, r1d, r1_accurate) = prolate_r1(m, n, c, x, df);
    // Unlike in xsf, retry a cancelling Legendre sum if the Y series misses the accuracy of inward
    // continuation.
    let y_inaccurate = f64::from(id) > R2_CONTINUE_TOL.log10();
    let (mut f, mut d) = (0.0, 0.0);
    if rmn2sp(m, n, c, x, cv, !cancels, y_inaccurate, df, &mut f, &mut d) == Status::NoMemory {
        return None;
    }
    // Keep the digits of x - 1 next to x = 1.
    let w = c * (x - 1.0) * (x + 1.0);
    let err = |f: f64, d: f64| wronskian_residual(w, r1f, r1d, f, d);
    let (err_large, err_small) = (err(r2f, r2d), err(f, d));
    // Unlike in xsf, a converged Y series is not simply accepted: `id` only estimates its
    // convergence, not the cancellation for small `c x`, so it can be far less accurate than the
    // Legendre sums.
    let unconverged = id > -8;
    if unconverged || err_small < err_large || err_large.is_nan() && !err_small.is_nan() {
        (r2f, r2d) = (f, d);
    }
    // Unlike in xsf, check the result by the Wronskian, with one series tolerance per term, and
    // else continue R2 inward.
    let err_sums = err(r2f, r2d);
    if !(err_sums <= R2_SERIES_EPS * (f64::from(25 + (n - m) / 2) + c))
        && let Some((f, d)) = rmn2_equator(m, n, c, x, cv, df)
        && (!r1_accurate || !(err_sums <= err(f, d)))
    {
        return Some((f, d));
    }
    Some((r2f, r2d))
}

/// Prolate R1 and its derivative from the Bessel sums of `rmn1` or at the equator. `Status::Other`
/// if both lose digits.
fn prolate_r1(m: i32, n: i32, c: f64, x: f64, df: &[f64], r1f: &mut f64, r1d: &mut f64) -> Status {
    let status = rmn1(m, n, c, x, 1, df, r1f, r1d);
    let nm = term_count(m, n, c);
    // Unlike in xsf, expand at the equator then.
    if status == Status::Other
        && let Some(pair) = rmn_equator(m, n, c, x, false, SERIES_LEAST_KEPT, &df[..nm as usize])
    {
        (*r1f, *r1d) = pair;
        return Status::Ok;
    }
    // Unlike in xsf, expand at the equator if the sums lose digits.
    let df = &df[..term_count(m, n, c) as usize];
    rmn_equator(m, n, c, x, false, R_LEAST_KEPT, df).map_or(sums, |(f, d)| (f, d, true))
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
    let (g, dg, _) = prolate_endpoint_series(m, n, c, cv, start);
    let (g, dg) = spheroidal_taylor(s, c, cv, x - 1.0, start - 1.0, (g, dg), 1, |t| {
        offset_geometry(t, n, c)
    })?;
    let slope = dg / g + s * x / p;
    let r1 = R2_SCALE / (c * p * (dy - slope * y));
    r1.is_finite().then_some((r1, slope * r1))
}

/// The residual `|w (R1 R2' - R1' R2) - 1|` of the Wronskian `1 / w`, with `w = c (x^2 - kd)`
/// (DLMF 30.11.7)
fn wronskian_residual(w: f64, r1f: f64, r1d: f64, r2f: f64, r2d: f64) -> f64 {
    ((r1f * r2d - r1d * r2f) * w - 1.0).abs()
}

/// The Wronskian residual (DLMF 30.11.7) of the oblate Y series, since one small term can fool
/// `id`, and the series. The residual is infinite if the series does not converge or R1 is missing.
fn rmn2o_checked(m: i32, n: i32, c: f64, x: f64, df: &[f64]) -> (f64, f64, f64) {
    let (mut y, mut dy, mut id) = (0.0, 0.0, 10);
    rmn2l(m, n, c, x, -1, df, &mut y, &mut dy, &mut id, &mut false);
    let residual = if f64::from(id) <= R2_CONTINUE_TOL.log10()
        && let (f, d, true) = rmn1(m, n, c, x, -1, df)
    {
        // c x^2 + c, since x^2 alone can overflow
        wronskian_residual(c * x * x + c, f, d, y, dy)
    } else {
        f64::INFINITY
    };
    (residual, y, dy)
}

/// Oblate R2 and its derivative, and whether they are accurate: from the Y series, or else NaN.
fn rmn2o_series(m: i32, n: i32, c: f64, x: f64, df: &[f64]) -> (f64, f64, bool) {
    // The Y series has no limit at zero. Rounding its Bessel argument c x adds to the residual.
    if x > 0.0
        && let (residual, y, dy) = rmn2o_checked(m, n, c, x, df)
        && residual <= R2_CONTINUE_TOL.max(c * x * f64::EPSILON)
    {
        return (y, dy, true);
    }
    (f64::NAN, f64::NAN, false)
}

/// Oblate R2 and its derivative, continued from where they are known. `angular` is whether `df` has
/// the normalization of the angular function.
fn rmn2o(m: i32, n: i32, c: f64, x: f64, cv: f64, df: &[f64], angular: bool) -> Option<(f64, f64)> {
    // R2 is the same as at zero, but a Taylor step can underflow.
    let x = if x * x == 0.0 { 0.0 } else { x };
    // The Y series has no limit at zero.
    let series = (x > 0.0).then(|| rmn2o_series(m, n, c, x, df)).flatten();
    if series.is_some() {
        series
    } else if cv.is_finite() {
        rmn2o_continued(m, n, c, x, df)
    } else {
        None
    }
}

/// Oblate R2 and its derivative, continued from where they are known.
fn rmn2o_continued(m: i32, n: i32, c: f64, x: f64, df: &mut [f64]) -> Option<(f64, f64)> {
    // Unlike in xsf, use the exact cv, since the error of a supplied one would grow, and would need
    // a seed far away.
    let cv = oblate_cv(m, n, c);
    let angular = sdmn(m, n, c, cv, -1, df, true) == Status::Ok;
    // The series at x may only fail for the supplied cv, and continuing takes O(c x) steps.
    let series = if x > 1.0 {
        rmn2o_series(m, n, c, x, df)
    } else {
        None
    };
    series.or_else(|| rmn2o_exact(m, n, c, x, cv, df, angular))
}

/// Oblate R2 and its derivative for the exact cv and its df, continued from zero or from the Y
/// series farther out. `angular` is whether df is normalized at zero.
fn rmn2o_exact(
    m: i32,
    n: i32,
    c: f64,
    x: f64,
    cv: f64,
    df: &[f64],
    angular: bool,
) -> Option<(f64, f64)> {
    // R'' = -k^2 R at zero (DLMF 30.14.7). If R oscillates there, R or R' can be exponentially
    // small and lose its digits when continued inward, so continue outward from zero.
    let k2 = f64::from(m * m) - cv;
    if x == 0.0 || k2 >= 0.0 && k2.max(1.0) * x * x <= 1.0 {
        let (y, dy) = rmn2o_origin(m, n, c, cv, df, angular)?;
        rmno_taylor(m, c, cv, x, 0.0, y, dy)
    } else {
        rmn2o_continue(m, n, c, x, cv, df)
    }
}

/// Oblate R2 and its derivative at zero.
fn rmn2o_origin(m: i32, n: i32, c: f64, cv: f64, df: &[f64], angular: bool) -> Option<(f64, f64)> {
    let origin = if angular {
        rmn2so(m, n, c, cv, df)
    } else {
        None
    };
    let Some((other, ratio, amplification)) = origin else {
        return rmn2o_continue(m, n, c, 0.0, cv, df);
    };
    let even = (n - m) % 2 == 0;
    let pair = |other: f64| {
        if even {
            (ratio * other, other)
        } else {
            (other, ratio * other)
        }
    };
    // The size of the part with this ratio relative to the other one, on the scale of R'' / R at
    // zero. It is exponentially small for large c, where the sum in kmn also cancels.
    let scale = (f64::from(m * m) - cv).abs().max(1.0).sqrt();
    let size = (if even { ratio * scale } else { ratio / scale }).abs();
    if other.is_normal() && f64::EPSILON * amplification <= R2_CONTINUE_TOL * size {
        return Some(pair(other));
    }
    // Both continued parts have the error of the larger one, which is about that of the seed.
    let (y, dy) = rmn2o_continue(m, n, c, 0.0, cv, df)?;
    Some(if f64::EPSILON * amplification * size <= R2_SERIES_EPS {
        pair(if even { dy } else { y })
    } else {
        (y, dy)
    })
}

/// R2 and its derivative continued inward from the `rmn2l` seed with the smallest residual.
fn rmn2o_continue(m: i32, n: i32, c: f64, x: f64, cv: f64, df: &[f64]) -> Option<(f64, f64)> {
    // The Y series converges for x > 1 (DLMF 30.11.3). Doubling cuts its asymptotic
    // term ratio by four and makes more Bessel orders representable.
    let mut at = 2.0 * x.max(1.0);
    let mut best = (f64::INFINITY, at, 0.0, 0.0);
    // Rounding the Bessel argument c x gives a phase error that the residual does not show.
    while c > 0.0 && best.0 > R2_SERIES_EPS.max(c * at * f64::EPSILON) && (at * at).is_finite() {
        let (residual, y, dy) = rmn2o_checked(m, n, c, at, df);
        if residual < best.0 {
            best = (residual, at, y, dy);
        }
        at *= 2.0;
    }
    let (residual, at, y, dy) = best;
    // The search ends at the rounding level of its seeds, unless none of them converged.
    if residual <= HALF_PRECISION {
        rmno_taylor(m, c, cv, x, at, y, dy)
    } else {
        None
    }
}

/// Continue an oblate radial function and its derivative from `at` to `x`.
fn rmno_taylor(m: i32, c: f64, cv: f64, x: f64, at: f64, y: f64, dy: f64) -> Option<(f64, f64)> {
    rmn_taylor(m, c, cv, x, at, y, dy, -1, |at| oblate_geometry(at, m, c, cv))
}

/// x, x^2 + 1 and the step limit of `spheroidal_taylor` at `x = at`.
fn oblate_geometry(at: f64, m: i32, c: f64, cv: f64) -> (f64, f64, f64) {
    let p = 1.0 + at * at;
    // Step at most one radian at the local wavenumber sqrt(wave/p) to avoid Taylor cancellation
    // (DLMF 30.14.7). At an eighth of the radius to +/-i the geometric tail loses three bits per
    // term.
    let wave = (c * at).powi(2) + f64::from(m).powi(2) / p - cv;
    // The Taylor terms of the factor p^(m/2) cancel, so let it change by at most e^4.
    let step = (p / wave.max(8.0 * 8.0))
        .sqrt()
        .min(4.0 * p / (f64::from(m) * at));
    (at, p, step)
}

fn oblate_cv(m: i32, n: i32, c: f64) -> f64 {
    let mut cv = [0.0];
    segv(m, n, c, -1, &mut cv);
    cv[0]
}

/// Oblate R1 and its derivative where the sums of `rmn1` lose digits. `exact` is as for `rswfo`.
fn rmn1o(
    m: i32,
    n: i32,
    c: f64,
    x: f64,
    cv: f64,
    exact: bool,
    df: &mut [f64],
) -> Option<(f64, f64)> {
    if !cv.is_finite() {
        return None;
    }
    // As for R2, the sums at x may only fail for the supplied cv, and continuing takes O(c x)
    // steps.
    let cv = if exact { cv } else { oblate_cv(m, n, c) };
    let angular = sdmn(m, n, c, cv, -1, df, true) == Status::Ok;
    let (mut f, mut d) = (0.0, 0.0);
    if x > 1.0 && rmn1(m, n, c, x, -1, df, &mut f, &mut d) == Status::Ok {
        return Some((f, d));
    }
    // Continue R1 from zero, unless the sums lose digits there too or `rmn_taylor` underflows.
    let power = (1.0 + x * x).powf(-0.5 * f64::from(m));
    if rmn1(m, n, c, 0.0, -1, df, &mut f, &mut d) == Status::Ok
        && ((f + d) * power).is_normal()
        && let Some(pair) = rmno_taylor(m, c, cv, x, 0.0, f, d)
    {
        return Some(pair);
    }
    let r2 = rmn2o_exact(m, n, c, x, cv, df, angular)?;
    rmn1o_by_wronskian(m, n, c, x, cv, r2)
}

/// Oblate R1 and its derivative from R2, the solution with the parity of n - m at zero, and the
/// Wronskian (DLMF 30.11.7).
fn rmn1o_by_wronskian(
    m: i32,
    n: i32,
    c: f64,
    x: f64,
    cv: f64,
    (y, dy): (f64, f64),
) -> Option<(f64, f64)> {
    let s = -f64::from(m);
    let unit = growth_unit(x);
    let start = if (n - m) % 2 == 0 {
        (unit, 0.0)
    } else {
        (0.0, unit)
    };
    let geometry = |at| oblate_geometry(at, m, c, cv);
    let (g, dg) = spheroidal_taylor(s, c, cv, x, 0.0, start, -1, geometry)?;
    let p = 1.0 + x * x;
    let dg = dg + s * x / p * g;
    let size = g.abs().max(dg.abs());
    let (g, dg) = (g / size, dg / size);
    let scale = c * p * (g * dy - dg * y);
    // If only R2' overflows, R1' can be normal.
    let known = scale.abs() > 0.0 && (dy.is_finite() || y.is_infinite());
    known.then_some((g / scale, dg / scale))
}

/// Continue a radial function with `spheroidal_taylor` for `s = -m`, and multiply it by `R2_UNIT`
/// if prolate.
fn rmn_taylor(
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
    let (size, g) = if y == 0.0 { (dy, 0.0) } else { (y, 1.0) };
    let slope = dy / size - s * at / p0 * g;
    let unit = if kd == 1 { R2_UNIT } else { 1.0 };
    let (g, dg) =
        spheroidal_taylor(s, c, cv, target, start, (unit * g, unit * slope), kd, &geometry)?;
    let (x, p, _) = geometry(target);
    let ratio = p / p0;
    let power = ratio.powf(s / 2.0);
    let dg = dg + s * x / p * g;
    Some(if power.is_infinite() {
        let half = ratio.powf(s / 4.0);
        (size * half * g * half, size * half * dg * half)
    } else {
        (size * power * g, size * power * dg)
    })
}

/// Continue g = w / |p|^(s/2) and its derivative, for a solution w of the spheroidal equation,
/// where p is x^2 - kd and s is m or -m (DLMF 30.2.1, 30.13.9, 30.14.7):
///
/// `p g'' + 2(s+1)x g' + (sign(c) c^2 x^2 + s(s+1) - cv) g = 0`.
///
/// Pass a negative `c` only for the oblate S (with `kd = 1`).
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
    // oblate R2 can grow by up to e^(n/8) per step, where cv is about n^2, so allow about n extra
    // terms.
    let extra = if kd == 1 {
        s.abs()
    } else {
        cv.abs().sqrt().max(f64::from(f64::MANTISSA_DIGITS))
    };
    let orders = f64::MANTISSA_DIGITS.saturating_add(extra as u32);
    while start != target {
        let (at, p, step) = geometry(start);
        let end = target.max(start - step).min(start + step);
        let h = end - start;
        let p1 = 2.0 * at / p;
        let p2 = h / p;
        let q = (c * at).powi(2).copysign(c) + s * (s + 1.0) - cv;
        // Four consecutive Taylor terms, including their powers of h.
        let (mut a, mut b, mut u, mut v) = (0.0, 0.0, g, h * dg);
        g += v;
        let mut orders = (0..orders).map(f64::from);
        loop {
            let k = orders.next()?;
            // Divide the next term by h, since h^2 can underflow.
            let t = -((k + 1.0) * (k + s + 1.0) * p1 * v
                + (k * (k + 2.0 * s + 1.0) + q) * p2 * u
                + (c * h).powi(2).copysign(c) * (p1 * b + p2 * a))
                / ((k + 2.0) * (k + 1.0));
            if t.is_nan() {
                return None;
            }
            (a, b, u, v) = (b, u, v, h * t);
            g += v;
            dg += (k + 2.0) * t;
            if a.abs().max(b.abs()).max(u.abs()).max(v.abs()) * (k + 2.0)
                <= f64::EPSILON * g.abs().min((h * dg).abs())
            {
                break;
            }
        }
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
    exact: bool,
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
    //          exact --- Whether cv is from segv (unlike in xsf)
    //          KF --- Function code
    //                 KF=1 for the first kind
    //                 KF=2 for the second kind
    // Return value (unlike in xsf):
    //          The radial function and its derivative, or None
    //          if an internal memory allocation failed.
    //
    // Routines called:
    //      (1) SDMN for computing expansion coefficients dk
    //      (2) RMN1 for computing prolate or oblate radial
    //          function of the first kind
    //      (3) RMN2L for computing prolate or oblate radial
    //          function of the second kind for a large argument
    //      (4) RMN2SO for computing oblate radial functions of
    //          the second kind for x = 0
    // ==========================================================

    // NOTE: `df` is uninitialized in the C++ (`new T[200]` without `()`). For c < 1e-10, sdmn
    // writes only df[0..nm], and sckb (called by rmn2so) reads df[nm] if its inner sum doesn't
    // converge, e.g. for m = n, c = 0, kf >= 2; here it reads 0.
    //
    // Unlike in xsf, size it by what sdmn writes.
    let Some(mut df) = try_zeroed(coefficient_count(m, n, c)) else {
        return Status::NoMemory;
    };
    let kd = -1;

    // Unlike in xsf, match at unit amplitude if the equatorial sum cancels, or if the normalization
    // under- or overflows. The common scale drops out of both Bessel expansions (DLMF 30.11.3-4).
    if sdmn(m, n, c, cv, kd, &mut df, true) == Status::NoMemory {
        return Status::NoMemory;
    }

    if kf != 2 {
        match rmn1(m, n, c, x, kd, &df, r1f, r1d) {
            Status::NoMemory => return Status::NoMemory,
            // Unlike in xsf, continue R1 from zero where the sums lose digits.
            Status::Other => {
                if let Some(pair) = rmn1o(m, n, c, x, cv, exact, &mut df) {
                    (*r1f, *r1d) = pair;
                }
            },
            Status::Ok => {},
        }
    }
    // Unlike in xsf, try rmn2l at every x and check it with the Wronskian, use rmn2so only for the
    // values at zero, since elsewhere its cancellation can go unnoticed, and return NaN if nothing
    // is accurate.
    let (f, d, accurate) = rmn2o_series(m, n, c, x, &df);
    if accurate || !cv.is_finite() {
        return Some((f, d));
    }
    // Unlike in xsf, use the exact cv, since the error of a supplied one would grow, and would need
    // a seed far away.
    segv(m, n, c, -1, from_mut(&mut cv));
    let angular = sdmn(m, n, c, cv, -1, &mut df, true) == Status::Ok;
    // The series at x may only fail for the supplied cv, and continuing takes O(c x) steps.
    if x > 1.0
        && let (f, d, true) = rmn2o_series(m, n, c, x, &df)
    {
        return Some((f, d));
    }
    let (f, d) = rmn2o(m, n, c, x, cv, &df, angular).unwrap_or((f64::NAN, f64::NAN));
    // Unlike in xsf, |R2| decreases with x where it overflows, so R2' has the other sign.
    Some(if f.is_infinite() && !d.is_finite() {
        (f, -f)
    } else {
        (f, d)
    })
}

fn sckb(m: i32, n: i32, mut c: f64, df: &[f64], ck: &mut [f64]) {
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

    // Unlike in xsf, only compute the coefficients that fit in ck.
    for k in (0..nm).take(ck.len()) {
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
    df[nm as usize] = 0.0;
    let mut fl = 0.0;

    for k in (1..=nm).rev() {
        let mut f = -((d[k as usize] - cv) * f0 + a[k as usize] * f1) / g[k as usize];
        // Unlike in xsf, compare the coefficients scaled such that the recurrence is symmetric. For
        // large m, the unscaled ones can grow on where it is unstable. The scaled ones change sign
        // (n - m)/2 times, apart from an alternating factor, and hardly ever above the largest one,
        // so for a rounded cv they may not grow on past that index.
        let ratio = (a[(k - 1) as usize] / g[k as usize]).sqrt();

        if k > (n - m) / 2 && f.abs() > ratio * df[k as usize].abs() {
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

    // Unlike in xsf, take a power of two out of r1 and r3, which overflow for large m.
    let unit = pow2(-(4 * m).min(1000));
    // su1 = 0.0;  (dead store in C++)
    let mut r1 = unit;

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
    let mut r3 = unit;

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
    let (s0, status) = if allow_unit && (den == 0.0 || !(scale * df[kb as usize]).is_normal()) {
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

/// A row of a symmetric tridiagonal matrix: its diagonal entry, and the one that couples it to the
/// previous row.
type Row = (Dd, Dd);

/// The matrix (DLMF 30.8.3) of the modes with `n - m` of parity `p`, made symmetric, plus `cs`.
fn segv_rows(m: i32, p: i32, cs: Dd, nm: i32) -> Vec<Row> {
    let m = f64::from(m);
    let row = |i| {
        let k = f64::from(p + 2 * i);
        let l = m + k;
        let l2 = Dd::from(l) * (l + 1.0);
        let d = l2
            + cs * ((l2 - Dd::from(m) * m) * 2.0 - 1.0)
                / (Dd::from(2.0 * l - 1.0) * (2.0 * l + 3.0));
        let e = if i == 0 {
            Dd::ZERO
        } else {
            let num = Dd::from(k * (k - 1.0)) * (l + m) * (l + m - 1.0);
            cs * (num / (Dd::from(2.0 * l - 3.0) * (2.0 * l + 1.0))).sqrt() / (2.0 * l - 1.0)
        };
        (d, e)
    };
    (0..nm).map(row).collect()
}

/// The next pivot of the elimination of `rows - x`, from the previous one and the entry `e` between
/// them.
fn segv_pivot(d: Dd, e: Dd, x: f64, previous: f64) -> f64 {
    // Unlike in xsf, always add 1e-30, not only to a zero pivot, which would be the next divisor.
    d.hi - x - e.hi * e.hi / previous + 1e-30
}

/// The entry that couples row `i` to the next one.
fn segv_next(rows: &[Row], i: usize) -> Dd {
    rows.get(i + 1).map_or(Dd::ZERO, |row| row.1)
}

/// An `x` next to the eigenvalue `k = 0, 1, ...` of `rows`, by bisection with Sturm sequences.
fn segv_bisect(rows: &[Row], k: usize) -> f64 {
    // Gershgorin's circles. Eigenvalue k is at most the largest one of the first k + 1 rows.
    let radius = |i: usize| rows[i].1.hi.abs() + segv_next(rows, i).hi.abs();
    let mut lo = (0..rows.len())
        .map(|i| rows[i].0.hi - radius(i))
        .fold(f64::INFINITY, f64::min);
    let hi = (0..=k).map(|i| rows[i].0.hi + radius(i)).fold(lo, f64::max);
    let mut width = hi - lo;
    // Unlike in xsf, split into 8 parts at once, until the square of the error, which
    // `segv_correction` leaves, is negligible: eigenvalues of one parity are more than 1 apart.
    while width * width > f64::EPSILON * lo.abs() {
        width /= 8.0;
        let x: [f64; 7] = from_fn(|i| lo + width * (i + 1) as f64);
        let (mut pivot, mut below) = ([1.0; 7], [0; 7]);
        for &(d, e) in rows {
            for i in 0..7 {
                pivot[i] = segv_pivot(d, e, x[i], pivot[i]);
                below[i] += usize::from(pivot[i] < 0.0);
            }
        }
        lo += width * below.iter().filter(|&&count| count <= k).count() as f64;
    }
    lo
}

/// The Rayleigh quotient, minus `x`, of the vector `z` that solves all rows of `(rows - x) z = 0`
/// but one, by eliminating from both ends up to that row (Dhillon & Parlett, 2004).
fn segv_correction(rows: &[Row], x: f64) -> f64 {
    let nm = rows.len();
    // The pivots of row i: down[i + 1] and up[i]
    let (mut down, mut up) = (vec![1.0; nm + 1], vec![1.0; nm + 1]);
    for i in 0..nm {
        down[i + 1] = segv_pivot(rows[i].0, rows[i].1, x, down[i]);
    }
    for i in (0..nm).rev() {
        up[i] = segv_pivot(rows[i].0, segv_next(rows, i), x, up[i + 1]);
    }
    let residual = |i: usize| (down[i + 1] + up[i] - (rows[i].0.hi - x)).abs();
    let r = (0..nm)
        .min_by(|&i, &j| residual(i).total_cmp(&residual(j)))
        .unwrap_or(0);

    // z^T (rows - x) z and z^T z, from row r, where z = 1, to both ends
    let add = |(z, sum, norm): (f64, Dd, f64), (d, e, pivot): (Dd, Dd, f64)| {
        let next = -e.hi / pivot * z;
        (next, sum + ((d - x) * next + e * (2.0 * z)) * next, norm + next * next)
    };
    let above = (0..r)
        .rev()
        .map(|i| (rows[i].0, segv_next(rows, i), down[i + 1]));
    let below = (r + 1..nm).map(|i| (rows[i].0, rows[i].1, up[i]));
    let (_, sum, norm) = above.fold((1.0, rows[r].0 - x, 1.0), add);
    let (_, sum, norm) = below.fold((1.0, sum, norm), add);
    sum.hi / norm
}

/// Characteristic values of the prolate (`kd = 1`) or oblate (`kd = -1`) spheroidal wave functions
/// for the last `eg.len()` degrees up to `n`.
// Unlike in xsf, correct the bisected values with double-double entries, and don't compute those of
// lower degrees that aren't needed. This leaves an error of about 1 ulp, or of up to about 2^-102
// (c^2 + n(n + 1)) if that is larger, next to where the eigenvalue is zero.
pub(crate) fn segv(m: i32, n: i32, c: f64, kd: i32, eg: &mut [f64]) {
    // Unlike in xsf, size the expansion by the required term count.
    let nm = 10 + (0.5 * f64::from(n - m) + c) as i32;
    let cs = Dd::from(c) * c * f64::from(kd);
    if c < 1e-10 {
        // Unlike in xsf, add the c^2 term (DLMF 30.3.9), which only matters for n = 0.
        for (l, cv) in (m..=n).rev().map(f64::from).zip(eg.iter_mut().rev()) {
            *cv = l * (l + 1.0) + cs.hi / 3.0;
        }
        return;
    }
    // The degrees n, n - 2, ... and n - 1, n - 3, ... have separate matrices.
    for (first, last) in (m..=n).rev().take(eg.len().min(2)).enumerate() {
        let rows = segv_rows(m, (last - m) % 2, cs, nm);
        let ks = (0..=(last - m) as usize / 2).rev();
        for (k, cv) in ks.zip(eg.iter_mut().rev().skip(first).step_by(2)) {
            let x = segv_bisect(&rows, k);
            *cv = x + segv_correction(&rows, x);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
