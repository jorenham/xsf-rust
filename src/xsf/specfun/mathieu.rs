//! Mathieu functions, translated into pure Rust from `xsf/cpu/specfun/specfun.h` (scipy/xsf@0e03761).
//!
//! The `cv0` polynomials in `q` are stored as a coefficient table (highest degree first) and
//! evaluated with `polevl`, instead of the unrolled `if` branches in the C++ code, which evaluates
//! them in the same order.

#![allow(clippy::let_and_return)]

use core::array;

use super::{JYNB_TINY, Status, jynb, msta2, try_zeroed};
use crate::consts::{DENORM_MIN, SQRT_EPSILON};
use crate::utils::{neg_if_odd, neg_one_pow, pow2};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, dd};
use crate::xsf::cephes::polevl::polevl;
use crate::xsf::cephes::{lgam, y0, y1};

/// The `cv0` polynomials in `q` (highest degree first), as `(m, kd, q_max, coefficients)`
#[rustfmt::skip]
const CV0_POLY: [(f64, f64, f64, &[f64]); 25] = [
    (0.0, 1.0, 10.0, &[3.999267e-3, -9.638957e-2, -0.88297, 0.5542818]),
    (1.0, 2.0, 10.0, &[-4.94603e-4, 1.92917e-2, -0.3089229, 1.33372, 0.811752]),
    (1.0, 3.0, 10.0, &[1.971096e-3, -5.482465e-2, -1.152218, 1.10427]),
    (2.0, 1.0, 15.0, &[3.200972e-4, -8.667445e-3, -1.829032e-4, 0.9919999, 3.3290504]),
    (2.0, 4.0, 10.0, &[2.38446e-3, -0.08725329, -4.732542e-3, 4.00909]),
    (3.0, 2.0, 20.0, &[3.035731e-4, -1.453021e-2, 0.19069602, -0.1039356, 8.9449274]),
    (3.0, 3.0, 15.0, &[9.369364e-5, -0.03569325, 0.2689874, 8.771735]),
    (4.0, 1.0, 25.0, &[1.076676e-4, -7.9684875e-3, 0.17344854, -0.5924058, 16.620847]),
    (4.0, 4.0, 20.0, &[-7.08719e-4, 3.8216144e-3, 0.1907493, 15.744]),
    (5.0, 2.0, 35.0, &[2.238231e-5, -2.983416e-3, 0.10706975, -0.600205, 25.93515]),
    (5.0, 3.0, 25.0, &[-7.425364e-4, 2.18225e-2, 4.16399e-2, 24.897]),
    (6.0, 1.0, 40.0, &[-1.66846e-5, 4.80263e-4, 2.53998e-2, -0.181233, 36.423]),
    (6.0, 4.0, 35.0, &[-4.57146e-4, 2.16609e-2, -2.349616e-2, 35.99251]),
    (7.0, 2.0, 50.0, &[-1.411114e-5, 9.730514e-4, -3.097887e-3, 3.533597e-2, 49.0547]),
    (7.0, 3.0, 40.0, &[-3.043872e-4, 2.05511e-2, -9.16292e-2, 49.19035]),
    // for m >= 8, q_max is m*m
    (8.0, 1.0, 64.0, &[8.634308e-6, -2.100289e-3, 0.169072, -4.64336, 109.4211]),
    (8.0, 4.0, 64.0, &[-6.7842e-5, 2.2057e-3, 0.48296, 56.59]),
    (9.0, 2.0, 81.0, &[2.906435e-6, -1.019893e-3, 0.1101965, -3.821851, 127.6098]),
    (9.0, 3.0, 81.0, &[-9.577289e-5, 0.01043839, 0.06588934, 78.0198]),
    (10.0, 1.0, 100.0, &[5.44927e-7, -3.926119e-4, 0.0612099, -2.600805, 138.1923]),
    (10.0, 4.0, 100.0, &[-7.660143e-5, 0.01132506, -0.09746023, 99.29494]),
    (11.0, 2.0, 121.0, &[-5.67615e-7, 7.152722e-6, 0.01920291, -1.081583, 140.88]),
    (11.0, 3.0, 121.0, &[-6.310551e-5, 0.0119247, -0.2681195, 123.667]),
    (12.0, 1.0, 144.0, &[-2.38351e-7, -2.90139e-5, 0.02023088, -1.289, 171.2723]),
    (12.0, 4.0, 144.0, &[3.08902e-7, -1.577869e-4, 0.0247911, -1.05454, 161.471]),
];

const LOW_MODE_SMALL_Q: f64 = 2.0e-3;

fn cv0(kd: f64, m: f64, q: f64) -> f64 {
    // =====================================================
    // Purpose: Compute the initial characteristic value of
    //          Mathieu functions for m ≤ 12  or q ≤ 300 or
    //          q ≥ m*m
    // Input :  m  --- Order of Mathieu functions
    //          q  --- Parameter of Mathieu functions
    // Output:  A0 --- Characteristic value
    // Routines called:
    //       (1) CVQM for computing initial characteristic
    //           value for q ≤ 3*m
    //       (2) CVQL for computing initial characteristic
    //           value for q ≥ m*m
    // ====================================================

    // NOTE: `kd` and `m` are `double` here (the only caller, `cva2`, passes `int`s), so the calls
    // to `cvql` and `cvqm` (which take `int`) implicitly convert them back with `(int)`, exactly.
    let q2 = q * q;
    let poly = CV0_POLY.iter().find(|&&(pm, pkd, ..)| pm == m && pkd == kd);

    if m < 8.0 {
        let a0 = match (m as i32, kd as i32) {
            (0, _) if q <= 1.0 => (((0.0036392 * q2 - 0.0125868) * q2 + 0.0546875) * q2 - 0.5) * q2,
            (1, 2) if q <= 1.0 => (((-6.51e-4 * q - 0.015625) * q - 0.125) * q + 1.0) * q + 1.0,
            (1, 3) if q <= 1.0 => (((-6.51e-4 * q + 0.015625) * q - 0.125) * q - 1.0) * q + 1.0,
            // Unlike in xsf, use the exact small-q coefficients of a₂ and b₂ (DLMF 28.6.4–5).
            (2, 1) if q <= LOW_MODE_SMALL_Q => {
                ((1_002_401.0 / 79_626_240.0 * q2 - 763.0 / 13_824.0) * q2 + 5.0 / 12.0)
                    .mul_add(q2, 4.0)
            },
            (2, 4) if q <= LOW_MODE_SMALL_Q => {
                ((-289.0 / 79_626_240.0 * q2 + 5.0 / 13_824.0) * q2 - 1.0 / 12.0).mul_add(q2, 4.0)
            },
            (2, 1) if q <= 1.0 => {
                (((-0.0036391 * q2 + 0.0125888) * q2 - 0.0551939) * q2 + 0.416667) * q2 + 4.0
            },
            (2, 4) if q <= 1.0 => (0.0003617 * q2 - 0.0833333) * q2 + 4.0,
            (3, 2) if q <= 1.0 => ((6.348e-4 * q + 0.015625) * q + 0.0625) * q2 + 9.0,
            (3, 3) if q <= 1.0 => ((6.348e-4 * q - 0.015625) * q + 0.0625) * q2 + 9.0,
            (4, 1) if q <= 1.0 => ((-2.1e-6 * q2 + 5.012e-4) * q2 + 0.0333333) * q2 + 16.0,
            (4, 4) if q <= 1.0 => ((3.7e-6 * q2 - 3.669e-4) * q2 + 0.0333333) * q2 + 16.0,
            (5, 2) if q <= 1.0 => ((6.8e-6 * q + 1.42e-5) * q2 + 0.0208333) * q2 + 25.0,
            (5, 3) if q <= 1.0 => ((-6.8e-6 * q + 1.42e-5) * q2 + 0.0208333) * q2 + 25.0,
            (6, _) if q <= 1.0 => (4e-6 * q2 + 0.0142857) * q2 + 36.0,
            (7, _) if q <= 10.0 => cvqm(m as i32, q),
            _ => match poly {
                Some(&(.., q_max, c)) if q <= q_max => polevl(q, c),
                _ => cvql(kd as i32, m as i32, q),
            },
        };
        return a0;
    }
    if q <= 3.0 * m {
        cvqm(m as i32, q)
    } else if q > m * m {
        cvql(kd as i32, m as i32, q)
    } else if let Some(&(.., c)) = poly {
        polevl(q, c)
    } else {
        // NOTE: for `m > 12` (unreachable from `cva2`), or a `kd` that doesn't match the parity of
        // `m`, `a0` stays `0.0`
        0.0
    }
}

pub(crate) fn cva2(kd: i32, m: i32, q: f64) -> f64 {
    // ======================================================
    // Purpose: Calculate a specific characteristic value of
    //          Mathieu functions
    // Input :  m  --- Order of Mathieu functions
    //          q  --- Parameter of Mathieu functions
    //          KD --- Case code
    //                 KD=1 for cem(x,q)  ( m = 0,2,4,...)
    //                 KD=2 for cem(x,q)  ( m = 1,3,5,...)
    //                 KD=3 for sem(x,q)  ( m = 1,3,5,...)
    //                 KD=4 for sem(x,q)  ( m = 2,4,6,...)
    // Output:  A  --- Characteristic value
    // Routines called:
    //       (1) REFINE for finding accurate characteristic
    //           value using an iteration method
    //       (2) CV0 for finding initial characteristic
    //           values using polynomial approximation
    //       (3) CVQM for computing initial characteristic
    //           values for q ≤ 3*m
    //       (3) CVQL for computing initial characteristic
    //           values for q ≥ m*m
    // ======================================================

    const TINY_Q: f64 = 1e-160;

    if m == 0 && q.abs() < TINY_Q {
        // DLMF 28.6.1. The secant starting points in refine can coincide here.
        return (-0.5 * q) * q;
    }
    let mut a = 0.0;
    let m2 = f64::from(m) * f64::from(m);
    if (m <= 12) || (q <= 3.0 * f64::from(m)) || (q > m2) {
        a = cv0(f64::from(kd), f64::from(m), q);
        // Unlike in xsf, return the expansion of `cvql` (used by `cv0` for large q) once its last
        // term is below the rounding error: `refine` can't improve it, and the Sturm counts of
        // `indexed_cv` need about q^(1/4) rows there.
        if q > m2 && cvql_last_term(kd, m, q) <= f64::EPSILON * a.abs() {
            return a;
        }
        if (q != 0.0) && (m != 2) {
            a = refine(kd, m, q, a);
        }
        if (q > LOW_MODE_SMALL_Q) && (m == 2) {
            a = refine(kd, m, q, a);
        }
    } else {
        let ndiv = 10;
        let mut delta = (f64::from(m) - 3.0) * f64::from(m) / f64::from(ndiv);

        if (q - 3.0 * f64::from(m)) <= (m2 - q) {
            let nn = ((q - 3.0 * f64::from(m)) / delta) as i32 + 1;
            delta = (q - 3.0 * f64::from(m)) / f64::from(nn);
            let mut q1 = 2.0 * f64::from(m);
            let mut a1 = cvqm(m, q1);
            let mut q2 = 3.0 * f64::from(m);
            let mut a2 = cvqm(m, q2);
            let mut qq = 3.0 * f64::from(m);
            for _i in 1..=nn {
                qq += delta;
                a = (a1 * q2 - a2 * q1 + (a2 - a1) * qq) / (q2 - q1);
                a = refine(kd, m, qq, a);
                q1 = q2;
                q2 = qq;
                a1 = a2;
                a2 = a;
            }
        } else {
            // Unlike in xsf, a NaN `q` (with `m > 12`) results in NaN instead of 0, since
            // `NaN as i32` is 0 (so the loop runs once), whereas `(int)NaN` is UB in C++ (INT_MIN).
            let nn = ((m2 - q) / delta) as i32 + 1;
            delta = (m2 - q) / f64::from(nn);
            let mut q1 = f64::from(m) * (f64::from(m) - 1.0);
            let mut a1 = cvql(kd, m, q1);
            let mut q2 = m2;
            let mut a2 = cvql(kd, m, q2);
            let mut qq = m2;
            for _i in 1..=nn {
                qq -= delta;
                a = (a1 * q2 - a2 * q1 + (a2 - a1) * qq) / (q2 - q1);
                a = refine(kd, m, qq, a);
                q1 = q2;
                q2 = qq;
                a1 = a2;
                a2 = a;
            }
        }
    }
    // Unlike in xsf, make sure that the result has the requested index.
    indexed_cv(kd, m, q, a)
}

/// `a` if it is the characteristic value of index `(m - start) / 2` of the symmetric Fourier matrix
/// (DLMF 28.4.5-28.4.8), else that one by bisection
fn indexed_cv(kd: i32, m: i32, q: f64, a: f64) -> f64 {
    // `a` is exact for q = 0, and there are no finite pivots for an infinite or NaN q.
    if !(q > 0.0 && q.is_finite()) {
        return a;
    }
    let start = match kd {
        1 => 0,
        4 => 2,
        _ => 1,
    };
    let index = (m - start) / 2;
    let square = |j: i64| (2.0 * j as f64 + f64::from(start)).powi(2);
    let first_diag = square(0)
        + match kd {
            2 => q,
            3 => -q,
            _ => 0.0,
        };
    let q2 = q * q;
    let first_edge2 = if kd == 1 { 2.0 * q2 } else { q2 };
    // Whether more than `index` characteristic values lie below `x`: the negative pivots of the
    // matrix minus `x`, counted until they exceed `index`
    let above = |x: f64| {
        let signed_pivot = |p: f64| if p == 0.0 { -1e-100 } else { p };
        let mut pivot = signed_pivot(first_diag - x);
        let mut neg = i32::from(pivot < 0.0);
        pivot = signed_pivot(square(1) - x - first_edge2 / pivot);
        neg += i32::from(pivot < 0.0);
        for j in 2.. {
            if neg > index {
                return true;
            }
            let diag = square(j) - x;
            // Since the diagonal increases, `diag > 2q` and a last pivot `> q` imply that every
            // later pivot is `> diag - q > q`. This also stops at a NaN.
            if !(diag <= 2.0 * q || pivot <= q) {
                break;
            }
            pivot = signed_pivot(diag - q2 / pivot);
            neg += i32::from(pivot < 0.0);
        }
        neg > index
    };
    let m2 = square(i64::from(index));
    let tol = 64.0 * f64::EPSILON * (m2 + 2.0 * q);
    // The potential has operator norm at most 2q.
    let (mut lo, mut hi) = (m2 - 2.0 * q, m2 + 2.0 * q);
    if a.is_finite() {
        if !above(a + tol) {
            lo = lo.max(a + tol);
        } else if above(a - tol) {
            hi = hi.min(a - tol);
        } else {
            return a;
        }
    }
    loop {
        let mid = lo.midpoint(hi);
        if mid == lo || mid == hi {
            return mid;
        }
        if above(mid) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
}

fn cvf(kd: i32, m: i32, q: f64, a: f64, mj: i32) -> f64 {
    // ======================================================
    // Purpose: Compute the value of F for characteristic
    //          equation of Mathieu functions
    // Input :  m --- Order of Mathieu functions
    //          q --- Parameter of Mathieu functions
    //          A --- Characteristic value
    // Output:  F --- Value of F for characteristic equation
    // ======================================================

    let ic = m / 2;
    let mut l = 0;
    let mut l0 = 0;
    let mut j0 = 2;
    let mut jf = ic;
    let mut t0 = 0.0;
    let mut t1 = 0.0;
    let mut t2 = 0.0;
    let b = a;

    if kd == 1 {
        j0 = 3;
        l0 = 2;
    }
    if (kd == 2) || (kd == 3) {
        l = 1;
    }
    if kd == 4 {
        jf = ic - 1;
    }

    for j in (ic + 1..=mj).rev() {
        // `pow(2.0 * j + l, 2)`
        let p = 2.0 * f64::from(j) + f64::from(l);
        t1 = -q * q / (p * p - b + t1);
    }

    if m <= 2 {
        if (kd == 1) && (m == 0) {
            t1 += t1;
        }
        if (kd == 1) && (m == 2) {
            t1 = -2.0 * q * q / (4.0 - b + t1) - 4.0;
        }
        if (kd == 2) && (m == 1) {
            t1 += q;
        }
        if (kd == 3) && (m == 1) {
            t1 -= q;
        }
    } else {
        if kd == 1 {
            t0 = 4.0 - b + 2.0 * q * q / b;
        }
        if kd == 2 {
            t0 = 1.0 - b + q;
        }
        if kd == 3 {
            t0 = 1.0 - b - q;
        }
        if kd == 4 {
            t0 = 4.0 - b;
        }
        t2 = -q * q / t0;
        for j in j0..=jf {
            // `pow(2.0 * j - l - l0, 2.0)`
            let p = 2.0 * f64::from(j) - f64::from(l) - f64::from(l0);
            t2 = -q * q / (p * p - b + t2);
        }
    }
    // `pow(2.0 * ic + l, 2)`
    let p = 2.0 * f64::from(ic) + f64::from(l);
    let f = p * p + t1 + t2 - b;
    f
}

fn cvql(kd: i32, m: i32, q: f64) -> f64 {
    // ========================================================
    // Purpose: Compute the characteristic value of Mathieu
    //          functions  for q ≥ 3m
    // Input :  m  --- Order of Mathieu functions
    //          q  --- Parameter of Mathieu functions
    // Output:  A0 --- Initial characteristic value
    // ========================================================

    let mut w = 0.0;
    if (kd == 1) || (kd == 2) {
        w = 2.0 * f64::from(m) + 1.0;
    }
    if (kd == 3) || (kd == 4) {
        w = 2.0 * f64::from(m) - 1.0;
    }
    let w2 = w * w;
    let w3 = w * w2;
    let w4 = w2 * w2;
    let w6 = w2 * w4;
    let d1 = 5.0 + 34.0 / w2 + 9.0 / w4;
    let d2 = (33.0 + 410.0 / w2 + 405.0 / w4) / w;
    let d3 = (63.0 + 1260.0 / w2 + 2943.0 / w4 + 486.0 / w6) / w2;
    let d4 = (527.0 + 15617.0 / w2 + 69001.0 / w4 + 41607.0 / w6) / w3;
    let c1 = 128.0;
    let p2 = q / w4;
    let p1 = p2.sqrt();
    let cv1 = -2.0 * q + 2.0 * w * q.sqrt() - (w2 + 1.0) / 8.0;
    let mut cv2 = (w + 3.0 / w) + d1 / (32.0 * p1) + d2 / (8.0 * c1 * p2);
    cv2 = cv2 + d3 / (64.0 * c1 * p1 * p2) + d4 / (16.0 * c1 * c1 * p2 * p2);
    let a0 = cv1 - cv2 / (c1 * p1);
    a0
}

/// The last term of `cvql`, as in DLMF 28.8.1 with `s = w`
fn cvql_last_term(kd: i32, m: i32, q: f64) -> f64 {
    let w = 2.0 * f64::from(m) + if kd <= 2 { 1.0 } else { -1.0 };
    let w2 = w * w;
    (((527.0 * w2 + 15617.0) * w2 + 69001.0) * w2 + 41607.0) * w / (pow2(25) * q.powf(2.5))
}

fn cvqm(m: i32, q: f64) -> f64 {
    // =====================================================
    // Purpose: Compute the characteristic value of Mathieu
    //          functions for q ≤ m*m
    // Input :  m  --- Order of Mathieu functions
    //          q  --- Parameter of Mathieu functions
    // Output:  A0 --- Initial characteristic value
    // =====================================================

    // Unlike in xsf, `m * m` is computed in `double` (see `cva2`)
    let m2 = f64::from(m) * f64::from(m);
    let hm1 = 0.5 * q / (m2 - 1.0);
    let hm3 = 0.25 * hm1.powf(3.0) / (m2 - 4.0);
    let hm5 = hm1 * hm3 * q / ((m2 - 1.0) * (m2 - 9.0));
    let a0 = m2
        + q * (hm1
            + (5.0 * f64::from(m) * f64::from(m) + 7.0) * hm3
            + (9.0 * f64::from(m).powf(4.0) + 58.0 * f64::from(m) * f64::from(m) + 29.0) * hm5);
    a0
}

/// The `q` part of the estimate `qm + m / 2` of the number of expansion coefficients `km`
fn qm(q: f64) -> f64 {
    if q <= 1.0 {
        7.5 + 56.1 * q.sqrt() - 134.7 * q + 90.7 * q.sqrt() * q
    } else {
        17.0 + 3.1 * q.sqrt() - 0.126 * q + 0.0037 * q.sqrt() * q
    }
}

/// The case code `kd` of `cva2` and `fcoef` for `Mcm` (`kf = 1`) or `Msm` (`kf = 2`) of order `m`,
/// else 0
///
/// Unlike in xsf, where `mtu12` leaves `kd` uninitialized for other `kf`.
fn kd(kf: i32, m: i32) -> i32 {
    match (kf, m % 2 == 0) {
        (1, true) => 1,
        (1, false) => 2,
        (2, false) => 3,
        (2, true) => 4,
        _ => 0,
    }
}

#[allow(clippy::needless_range_loop, unused_assignments)]
pub(crate) fn fcoef(kd: i32, m: i32, q: f64, a: f64, fc: &mut [f64]) {
    // =====================================================
    // Purpose: Compute expansion coefficients for Mathieu
    //          functions and modified Mathieu functions
    // Input :  m  --- Order of Mathieu functions
    //          q  --- Parameter of Mathieu functions
    //          KD --- Case code
    //                 KD=1 for cem(x,q)  ( m = 0,2,4,...)
    //                 KD=2 for cem(x,q)  ( m = 1,3,5,...)
    //                 KD=3 for sem(x,q)  ( m = 1,3,5,...)
    //                 KD=4 for sem(x,q)  ( m = 2,4,6,...)
    //          A  --- Characteristic value of Mathieu
    //                 functions for given m and q
    // Output:  FC(k) --- Expansion coefficients of Mathieu
    //                 functions ( k= 1,2,...,KM )
    //                 FC(1),FC(2),FC(3),... correspond to
    //                 A0,A2,A4,... for KD=1 case, A1,A3,
    //                 A5,... for KD=2 case, B1,B3,B5,...
    //                 for KD=3 case and B2,B4,B6,... for
    //                 KD=4 case
    // =====================================================

    let mut kb: i32;
    let mut f1: f64;
    let mut s: f64;
    let mut f: f64;
    let mut u: f64;
    let mut v: f64;
    let mut f2: f64;
    let f3: f64;
    let mut sp: f64;
    let ss: f64;
    let s0: f64;

    fc.fill(0.0);

    let qm = qm(q);

    // NOTE: if `qm` is NaN (q < 0 or q NaN) or +inf (q == +inf), the C++ `(int)` cast is UB (x86-64
    // yields INT_MIN, after which `fc[km - 1]` is out of bounds); `as i32` gives 0 (a panic below)
    // resp. i32::MAX (the NaN branch below). For finite q >= 0, qm >= 7.5.
    let km = (qm + 0.5 * f64::from(m)) as i32;

    if km as usize >= fc.len() {
        // Overflow, generate NaNs
        fc.fill(f64::NAN);
        return;
    }

    // Unlike in xsf, solve the Fourier recurrences (DLMF 28.4.5-8) by continued fractions anchored
    // at the dominant harmonic m for q <= 1e-7, where xsf takes the first-order expansion (A&S
    // 20.2.27-28), and for m <= 2 up to q = 1, where xsf's recurrence divides by a pivot that is
    // O(q²).
    if q <= 1.0e-7 || m <= 2 && q <= 1.0 {
        let f = &mut fc[..km as usize];
        let p = ((m - kd / 2) / 2) as usize;
        let gap = |j: usize| {
            let h = f64::from(2 * j as u32) + f64::from(kd / 2);
            a - h * h
        };
        // A_0 counts twice in the row of A_2 (DLMF 28.4.5) and in the normalization (28.4.9).
        let weight = |j| if kd == 1 && j == 0 { 2.0 } else { 1.0 };
        let mut ratio = q / gap(f.len());
        for j in (p + 1..f.len()).rev() {
            ratio = weight(j - 1) * q / (gap(j) - q * ratio);
            f[j] = ratio;
        }
        // The rows of A_1 and B_1 start with (a - 1 - q) A_1 and (a - 1 + q) B_1 (DLMF 28.4.6-7).
        let mut coupling = if kd == 2 || kd == 3 {
            neg_one_pow(kd) * q
        } else {
            0.0
        };
        for j in 0..p {
            f[j] = q / (gap(j) - coupling);
            coupling = weight(j) * q * f[j];
        }
        f[p] = 1.0;
        let mut norm = weight(p);
        for j in (0..p).rev() {
            f[j] *= f[j + 1];
            norm += weight(j) * f[j] * f[j];
        }
        for j in p + 1..f.len() {
            f[j] *= f[j - 1];
            norm += f[j] * f[j];
        }
        let scale = norm.sqrt().recip();
        for v in f {
            *v *= scale;
        }
        return;
    }

    kb = 0;
    s = 0.0;
    // `rescale` keeps the backward sum `s` below this, so that `s + sp * (f3 / f2)^2` can't overflow
    let s_max = f64::MAX.sqrt();
    f = 1.0e-100;
    u = 0.0;
    fc[(km - 1) as usize] = 0.0;
    f2 = 0.0;

    if kd == 1 {
        for k in (3..=km).rev() {
            v = u;
            u = f;
            f = (a - 4.0 * f64::from(k) * f64::from(k)) * u / q - v;
            rescale(&mut fc[k as usize..], &mut u, &mut f, &mut s, s_max);

            // NOTE: reads `fc[251]` when km == 251 (the first iteration): out of bounds for the
            // 251-element buffers that the C++ callers (`mtu0`, `mtu12`) pass (C++ UB; panics here
            // if `fc.len() == 251`).
            if f.abs() < fc[k as usize].abs() {
                kb = k;
                fc[0] = 1.0e-100;
                sp = 0.0;
                f3 = fc[k as usize];
                fc[1] = a / q * fc[0];
                fc[2] = (a - 4.0) * fc[1] / q - 2.0 * fc[0];
                u = fc[1];
                f1 = fc[2];

                for i in 3..=kb {
                    v = u;
                    u = f1;
                    f1 = (a - 4.0 * (f64::from(i) - 1.0) * (f64::from(i) - 1.0)) * u / q - v;
                    rescale(&mut fc[..i as usize], &mut u, &mut f1, &mut sp, f64::MAX);
                    fc[i as usize] = f1;

                    if i == kb {
                        f2 = f1;
                    }
                    if i != kb {
                        sp += f1 * f1;
                    }
                }

                sp += 2.0 * fc[0] * fc[0] + fc[1] * fc[1] + fc[2] * fc[2];
                ss = s + sp * (f3 / f2) * (f3 / f2);
                s0 = (1.0 / ss).sqrt();

                for j in 1..=km {
                    if j <= kb + 1 {
                        let coefficient = &mut fc[(j - 1) as usize];
                        let scaled = s0 * *coefficient;
                        // Unlike in xsf, apply the matching scale first if this product underflows.
                        if scaled.abs() < f64::MIN_POSITIVE && *coefficient != 0.0 {
                            let matched = s0 * f3;
                            let factor = matched / f2;
                            let restored = *coefficient * factor;
                            if matched.is_normal() && factor.is_normal() && restored.is_normal() {
                                *coefficient = restored;
                                continue;
                            }
                        }
                        *coefficient = scaled * f3 / f2;
                    } else {
                        fc[(j - 1) as usize] *= s0;
                    }
                }
                flip_sign(&mut fc[..km as usize]);
                return;
            }
            fc[(k - 1) as usize] = f;
            s += f * f;
        }

        fc[1] = q * fc[2] / (a - 4.0 - 2.0 * q * q / a);
        fc[0] = q / a * fc[1];
        s += 2.0 * fc[0] * fc[0] + fc[1] * fc[1];
        s0 = (1.0 / s).sqrt();

        for k in 1..=km {
            fc[(k - 1) as usize] *= s0;
        }
    } else if (kd == 2) || (kd == 3) {
        'l45: {
            for k in (3..=km).rev() {
                v = u;
                u = f;
                f = (a - (2.0 * f64::from(k) - 1.0) * (2.0 * f64::from(k) - 1.0)) * u / q - v;
                rescale(&mut fc[(k - 1) as usize..], &mut u, &mut f, &mut s, s_max);

                if f.abs() >= fc[(k - 1) as usize].abs() {
                    fc[(k - 2) as usize] = f;
                    s += f * f;
                } else {
                    kb = k;
                    f3 = fc[(k - 1) as usize];
                    break 'l45;
                }
            }

            fc[0] = q / (a - 1.0 - neg_one_pow(kd) * q) * fc[1];
            s += fc[0] * fc[0];
            s0 = (1.0 / s).sqrt();

            for k in 1..=km {
                fc[(k - 1) as usize] *= s0;
            }
            flip_sign(&mut fc[..km as usize]);
            return;
        }
        // L45:
        fc[0] = 1.0e-100;
        fc[1] = (a - 1.0 - neg_one_pow(kd) * q) / q * fc[0];
        sp = 0.0;
        u = fc[0];
        f1 = fc[1];

        for i in 2..kb {
            v = u;
            u = f1;
            f1 = (a - (2.0 * f64::from(i) - 1.0) * (2.0 * f64::from(i) - 1.0)) * u / q - v;
            rescale(&mut fc[..i as usize], &mut u, &mut f1, &mut sp, f64::MAX);

            if i != kb - 1 {
                fc[i as usize] = f1;
                sp += f1 * f1;
            } else {
                f2 = f1;
            }
        }

        sp += fc[0] * fc[0] + fc[1] * fc[1];
        ss = s + sp * (f3 / f2) * (f3 / f2);
        s0 = (1.0 / ss).sqrt();

        for j in 1..=km {
            if j < kb {
                fc[(j - 1) as usize] *= s0 * f3 / f2;
            }

            if j >= kb {
                fc[(j - 1) as usize] *= s0;
            }
        }
    } else if kd == 4 {
        'l70: {
            for k in (3..=km).rev() {
                v = u;
                u = f;
                f = (a - 4.0 * f64::from(k) * f64::from(k)) * u / q - v;
                rescale(&mut fc[(k - 1) as usize..], &mut u, &mut f, &mut s, s_max);

                // Unlike in xsf (scipy/xsf#343), this compares against `fc[k - 1]` instead of
                // `fc[k]`, like the Fortran original (FC(K)) and the KD=2,3 case do
                if f.abs() >= fc[(k - 1) as usize].abs() {
                    fc[(k - 2) as usize] = f;
                    s += f * f;
                } else {
                    kb = k;
                    f3 = fc[(k - 1) as usize];
                    break 'l70;
                }
            }

            fc[0] = q / (a - 4.0) * fc[1];
            s += fc[0] * fc[0];
            s0 = (1.0 / s).sqrt();

            for k in 1..=km {
                fc[(k - 1) as usize] *= s0;
            }
            flip_sign(&mut fc[..km as usize]);
            return;
        }
        // L70:
        fc[0] = 1.0e-100;
        fc[1] = (a - 4.0) / q * fc[0];
        sp = 0.0;
        u = fc[0];
        f1 = fc[1];

        for i in 2..kb {
            v = u;
            u = f1;
            f1 = (a - 4.0 * f64::from(i) * f64::from(i)) * u / q - v;
            rescale(&mut fc[..i as usize], &mut u, &mut f1, &mut sp, f64::MAX);

            if i != kb - 1 {
                fc[i as usize] = f1;
                sp += f1 * f1;
            } else {
                f2 = f1;
            }
        }

        sp += fc[0] * fc[0] + fc[1] * fc[1];
        ss = s + sp * (f3 / f2) * (f3 / f2);
        s0 = (1.0 / ss).sqrt();

        for j in 1..=km {
            if j < kb {
                fc[(j - 1) as usize] *= s0 * f3 / f2;
            } else {
                fc[(j - 1) as usize] *= s0;
            }
        }
    }
    flip_sign(&mut fc[..km as usize]);
}

/// Negates `fc` if `fc[0] < 0`.
///
/// Unlike in xsf, also if `fc[0]` is -0, i.e. if it underflowed after `rescale`.
fn flip_sign(fc: &mut [f64]) {
    if fc[0] <= 0.0 && fc[0].is_sign_negative() {
        for c in fc {
            *c = -*c;
        }
    }
}

/// Unlike in xsf (scipy/xsf#344), `fcoef` rescales its forward and backward recurrences `fc`,
/// `u`, `f1` and their sum of squares `sp` if `sp` would exceed `sp_max`. Otherwise the
/// coefficients are all 0 (e.g. for `m = 92, q = 0.01`, or `m = 170, q = 1500`), or all NaN if `fc`
/// itself overflows (e.g. for `m = 200, q = 1`).
fn rescale(fc: &mut [f64], u: &mut f64, f1: &mut f64, sp: &mut f64, sp_max: f64) {
    if !(*sp + *f1 * *f1 <= sp_max) {
        let scale = f1.abs().recip();
        for c in fc.iter_mut().chain([u, f1]) {
            *c *= scale;
        }
        *sp = *sp * scale * scale;
    }
}

/// Unlike in xsf, `xr` is the argument in radians, as `cem` and `sem` also take radians.
pub(crate) fn mtu0(kf: i32, m: i32, q: f64, xr: f64, csf: &mut f64, csd: &mut f64) -> Status {
    // ===============================================================
    // Purpose: Compute Mathieu functions cem(x,q) and sem(x,q)
    //          and their derivatives ( q ≥ 0 )
    // Input :  KF  --- Function code
    //                  KF=1 for computing cem(x,q) and cem'(x,q)
    //                  KF=2 for computing sem(x,q) and sem'(x,q)
    //          m   --- Order of Mathieu functions
    //          q   --- Parameter of Mathieu functions
    //          xr  --- Argument of Mathieu functions (in radians)
    // Output:  CSF --- cem(x,q) or sem(x,q)
    //          CSD --- cem'x,q) or sem'x,q)
    // Return value:
    //          Status::OK
    //              Normal return.
    //          Status::NoMemory
    //              An internal memory allocation failed. The output
    //              values will be set to nan.
    //          Status::Other
    //              An internal check failed. For mtu0, this occurs
    //              when km (see the code) is too big.  km is a
    //              function of q and m.  The output values will be
    //              set to nan.
    //
    // Routines called:
    //      (1) CVA2 for computing the characteristic values
    //      (2) FCOEF for computing the expansion coefficients
    // ===============================================================

    let kd = kd(kf, m);
    let a = cva2(kd, m, q);

    let qm = qm(q);

    // NOTE: `(int)` is UB in C++ if `qm + 0.5 * m` is out of the int range or NaN (e.g. q >~ 7e7);
    // g++ on x86-64 gives km = INT_MIN, i.e. csf = csd = 0 with Status::OK.
    let km = (qm + 0.5 * f64::from(m)) as i32;

    // Unlike in xsf (scipy/xsf#312), `fg` has `km + 1` elements, instead of 251 with NaN results for
    // `km > 251`, since `fcoef` reads `fc[km]`. The callers bound `m` and `q` instead.
    let Some(mut fg) = try_zeroed(km as usize + 1) else {
        *csf = f64::NAN;
        *csd = f64::NAN;
        return Status::NoMemory;
    };
    fcoef(kd, m, q, a, &mut fg);

    // Unlike in xsf, use a power series before the turning point 2q cos(2x) = a, where the Fourier
    // terms, of order 1, cancel. Scale it to the Fourier series at the turning point.
    (*csf, *csd) = if a < 2.0 * q * (2.0 * xr).cos() {
        let turning_point = (0.5 - a / (4.0 * q)).sqrt().asin();
        let (edge, _) = fourier_series(kd, m, km, &fg, turning_point, f64::EPSILON);
        let scale = edge / sine_series(kd, km, q, a, turning_point).0;
        let (y, dy) = sine_series(kd, km, q, a, xr);
        (scale * y, scale * dy)
    } else {
        fourier_series(kd, m, km, &fg, xr, 1.0e-14)
    };
    Status::Ok
}

/// The even (`kd <= 2`) or odd solution of `y'' = (2q cos(2x) - a) y` (DLMF 28.2.1) and its
/// derivative, up to a constant factor
///
/// Sums the series `w = c_p s^p + c_(p+2) s^(p+2) + ...` in `s = sin(x)`, where `p = 0` if `y` is
/// even, else 1. For `kd` 1 and 3, `y = w`, else `y = cos(x) w`. With `e = 0` or 1, respectively,
/// `(k + 1) (k + 2) c_(k+2) = ((k + e)^2 + 2q - a) c_k - 4q c_(k-2)`.
///
/// The terms decrease like `q^j / j!^2`, so that the `km` terms of the Fourier series suffice.
fn sine_series(kd: i32, km: i32, q: f64, a: f64, x: f64) -> (f64, f64) {
    let (sin, cos) = x.sin_cos();
    let odd = i32::from(kd >= 3);
    let (mut power, mut prev, mut c) = (sin.powi(odd), 0.0, 1.0);
    let (mut w, mut dw) = (power, f64::from(odd));
    for j in 0..km {
        // `degree` is k + e.
        let (k, degree) = (f64::from(2 * j + odd), f64::from(2 * j + kd / 2));
        let next = ((degree * degree + 2.0 * q - a) * c - 4.0 * q * prev) / ((k + 1.0) * (k + 2.0));
        (prev, c) = (c, next);
        dw += (k + 2.0) * c * (power * sin);
        power *= sin * sin;
        w += c * power;
    }
    if kd % 2 == 0 {
        (cos * w, cos * cos * dw - sin * w)
    } else {
        (w, cos * dw)
    }
}

/// The Fourier series of `cem` or `sem` and its derivative (DLMF 28.4.1-4), up to coefficients
/// below `eps` relative to the sum
fn fourier_series(kd: i32, m: i32, km: i32, fg: &[f64], xr: f64, eps: f64) -> (f64, f64) {
    let ic = m / 2 + 1;
    let mut csf = 0.0;
    for k in 1..=km {
        if kd == 1 {
            csf += fg[(k - 1) as usize] * (f64::from(2 * k - 2) * xr).cos();
        } else if kd == 2 {
            csf += fg[(k - 1) as usize] * (f64::from(2 * k - 1) * xr).cos();
        } else if kd == 3 {
            csf += fg[(k - 1) as usize] * (f64::from(2 * k - 1) * xr).sin();
        } else if kd == 4 {
            csf += fg[(k - 1) as usize] * (f64::from(2 * k) * xr).sin();
        }
        // NOTE: this reads fg[k] (not fg[k - 1] as in the csd loop below); for k == km == 251 that
        // is fg[251], out of bounds of the 251-element buffer in C++.
        if (k >= ic) && (fg[k as usize].abs() < csf.abs() * eps) {
            break;
        }
    }

    let mut csd = 0.0;
    for k in 1..=km {
        if kd == 1 {
            csd -= f64::from(2 * k - 2) * fg[(k - 1) as usize] * (f64::from(2 * k - 2) * xr).sin();
        } else if kd == 2 {
            csd -= f64::from(2 * k - 1) * fg[(k - 1) as usize] * (f64::from(2 * k - 1) * xr).sin();
        } else if kd == 3 {
            csd += f64::from(2 * k - 1) * fg[(k - 1) as usize] * (f64::from(2 * k - 1) * xr).cos();
        } else if kd == 4 {
            csd += 2.0 * f64::from(k) * fg[(k - 1) as usize] * (f64::from(2 * k) * xr).cos();
        }
        if (k >= ic) && (fg[(k - 1) as usize].abs() < csd.abs() * eps) {
            break;
        }
    }
    (csf, csd)
}

/// First-kind value and derivative continued from the origin, each with its condition estimate.
fn first_kind_near_origin(
    kd: i32,
    m: i32,
    q: f64,
    a: f64,
    x: f64,
    fg: &[f64],
    taylor: bool,
) -> Option<[(f64, f64); 2]> {
    // Unlike in xsf, normalize at zero via the single-Bessel series (DLMF 28.23.7, 9, 11, 13).
    let (norm, abs_sum) = fg
        .iter()
        .enumerate()
        .fold((0.0, 0.0), |(sum, abs_sum), (k, &c)| {
            let weight = if kd % 2 == 0 {
                f64::from(2 * k as u32) + 0.5 * f64::from(kd)
            } else {
                1.0
            };
            let term = weight * c;
            (sum + neg_if_odd(k, term), abs_sum + term.abs())
        });
    let cond = abs_sum / norm.abs();
    let scale = match kd {
        1 => 1.0,
        4 => -q,
        _ => q.sqrt(),
    };
    let anchor = neg_one_pow(m / 2) * (scale * fg[0]) / norm;
    if !anchor.is_normal() {
        return None;
    }

    // Unlike in xsf, continue the origin-normalized Fourier series to i*x.
    //
    // Mc1 and Ms1 are multiples of Ce(x) = ce(ix) and Se(x) = -i se(ix) (DLMF 28.22.1-28.22.2,
    // 28.20.3-28.20.4), so the cos/sin series 28.4.1-28.4.4 become cosh/sinh sums.
    if !taylor {
        let (mut norm0, mut y, mut dy, mut abs_y, mut abs_dy) = (0.0, 0.0, 0.0, 0.0, 0.0);
        let (mut tail, mut tail_d) = (0.0, 0.0);
        // Skip zero coefficients and split exp(|z|) if cosh(z) overflows.
        for (k, &c) in fg.iter().enumerate().filter(|&(_, &c)| c != 0.0) {
            let n = f64::from(2 * k as u32) + f64::from(kd / 2);
            let z = n * x;
            let ch = z.cosh();
            let (w, sh, ch) = if ch.is_finite() {
                (c, z.sinh(), ch)
            } else {
                let h = (0.5 * z.abs()).exp();
                (c * (0.5 * h), h.copysign(z), h)
            };
            let (v, d) = if kd >= 3 { (sh, ch) } else { (ch, sh) };
            norm0 += if kd >= 3 { n * c } else { c };
            let (v, d) = (w * v, n * w * d);
            y += v;
            dy += d;
            abs_y += v.abs();
            abs_dy += d.abs();
            (tail, tail_d) = (v.abs(), d.abs());
        }
        // Estimate the truncated tail by the last nonzero coefficient's contribution.
        let estimate = |sum: f64, abs_sum: f64, tail: f64| {
            (anchor * (sum / norm0), cond + (abs_sum + tail / f64::EPSILON) / sum.abs())
        };
        return Some([estimate(y, abs_y, tail), estimate(dy, abs_dy, tail_d)]);
    }

    // Power series of y'' = (a - 2q cosh(2x)) y (DLMF 28.20.1), with exact parity.
    let odd = u32::from(kd >= 3);
    let p1 = -4.0 * q;
    let p2 = p1 / 3.0;
    let p3 = 2.0 * p2 / 15.0;
    let potential = [a - 2.0 * q, p1, p2, p3, p3 / 14.0];
    let mut coeff = [0.0, 0.0, 0.0, 0.0, 0.0, 1.0];
    let mut diff = [0.0; 5];
    for (i, d) in diff.iter_mut().enumerate().rev() {
        let j = f64::from(2 * (5 - i as u32) + odd);
        coeff[i] = potential
            .iter()
            .zip(&coeff[i + 1..])
            .map(|(p, b)| p * b)
            .sum::<f64>()
            / (j * (j - 1.0));
        *d = j * coeff[i];
    }
    let xx = x * x;
    let value = anchor * (1.0 + xx * polevl(xx, &coeff[..5]));
    let d = polevl(xx, &diff);
    let (value, derivative) = if odd != 0 {
        (value * x, anchor * (1.0 + xx * d))
    } else {
        (value, anchor * d * x)
    };
    Some([(value, cond), (derivative, cond)])
}

/// The index of the largest Fourier coefficient
fn largest(fg: &[f64]) -> i32 {
    fg.iter()
        .zip(0..)
        .max_by(|a, b| a.0.abs().total_cmp(&b.0.abs()))
        .map_or(0, |(_, k)| k)
}

/// Extends `J_k(t)` and `J_k'(t)` from the orders up to `nm` to those up to `n`. Matches halfway
/// between `t` and `nm` to avoid the inaccurate last orders of the backward recurrence.
fn extend_j(t: f64, nm: i32, n: i32, b: &mut [f64], db: &mut [f64]) {
    if nm < n {
        // J_k / J_(k-1) by continued fraction, then J_k and J_k' (DLMF 10.10.1, 10.6.2).
        let start = (nm + t as i32) / 2 + 1;
        let mut r = 0.0;
        for k in (start..=msta2(t, n, 15)).rev() {
            r = t / (2.0 * f64::from(k) - t * r);
            if k <= n {
                b[k as usize] = r;
            }
        }
        for k in start as usize..=n as usize {
            db[k] = b[k - 1] * (1.0 - k as f64 * b[k] / t);
            b[k] *= b[k - 1];
        }
    }
}

/// The values and condition estimates of `w(x + step)` and `w'(x + step)` to first order from those
/// at `x`, where `w'' = gap w` (DLMF 28.20.1)
fn step_x([(w, cond), (dw, d_cond)]: [(f64, f64); 2], step: f64, gap: f64) -> [(f64, f64); 2] {
    [(w + step * dw, cond), (dw + step * gap * w, d_cond)]
}

/// `Y_k(t)` and `Y_k'(t)` times `scale`, but at most 2^1000 to keep their sums finite
fn scaled_y(t: f64, scale: f64, y: &mut [f64], dy: &mut [f64]) {
    let limit = |v: f64| v.clamp(-pow2(1000), pow2(1000));
    (y[0], y[1]) = (scale * y0(t), scale * y1(t));
    (dy[0], dy[1]) = (-y[1], y[0] - y[1] / t);
    for k in 2..y.len() {
        let n = k as f64;
        // DLMF 10.6.1 and 10.6.2
        y[k] = limit(2.0 * (n - 1.0) / t * y[k - 1] - y[k - 2]);
        dy[k] = limit(y[k - 1] - n / t * y[k]);
    }
}

/// Whether `x` lies past the turning point `2 q cosh(2x) = a` of the modified Mathieu functions
/// with characteristic value `a`
pub(crate) fn past_turning_point(q: f64, a: f64, x: f64) -> bool {
    let u = q.sqrt() * x.exp();
    // `2 q cosh(2x) = u^2 + (q / u)^2`; if `u^2` overflows, it passes the gate for finite `a`
    u * u + (q / u).powi(2) > a
}

/// Relative error estimates for the value and derivative used in reflection.
pub(crate) enum MathieuEstimate {
    First([f64; 2]),
    Second { tail: [f64; 2], roundoff: [f64; 2] },
    Cancellation,
}

pub(crate) fn mtu12(
    kf: i32,
    kc: i32,
    m: i32,
    q: f64,
    x: f64,
    f1r: &mut f64,
    d1r: &mut f64,
    f2r: &mut f64,
    d2r: &mut f64,
) -> Option<MathieuEstimate> {
    // ==============================================================
    // Purpose: Compute modified Mathieu functions of the first and
    //          second kinds, Mcm(1)(2)(x,q) and Msm(1)(2)(x,q),
    //          and their derivatives
    // Input:   KF --- Function code
    //                 KF=1 for computing Mcm(x,q)
    //                 KF=2 for computing Msm(x,q)
    //          KC --- Function Code
    //                 KC=1 for computing the first kind
    //                 KC=2 for computing the second kind
    //                      or Msm(2)(x,q) and Msm(2)'(x,q)
    //                 KC=3 for computing both the first
    //                      and second kinds
    //          m  --- Order of Mathieu functions
    //          q  --- Parameter of Mathieu functions ( q ≥ 0 )
    //          x  --- Argument of Mathieu functions
    // Output:  F1R --- Mcm(1)(x,q) or Msm(1)(x,q)
    //          D1R --- Derivative of Mcm(1)(x,q) or Msm(1)(x,q)
    //          F2R --- Mcm(2)(x,q) or Msm(2)(x,q)
    //          D2R --- Derivative of Mcm(2)(x,q) or Msm(2)(x,q)
    // Return value:
    //          Unlike in xsf, return error estimates for reflection
    //          instead of Status: Some where the outputs can err
    //          beyond rounding, None where they need no estimate or
    //          on failure. On allocation failure or excessive km,
    //          set all outputs to NaN.
    // Routines called:
    //      (1) CVA2 for computing the characteristic values
    //      (2) FCOEF for computing expansion coefficients
    //      (3) JYNB for computing Jn(x), Yn(x) and their
    //          derivatives
    // ==============================================================

    let qm = qm(q);

    // NOTE: `(int)` is UB in C++ if `qm + 0.5 * m` is out of the int range or NaN (e.g. q >~ 7e7).
    // Rust's `as i32` saturates (NaN -> 0), so a huge qm returns NaNs (km >= 251), whereas g++ on
    // x86-64 gives km = INT_MIN (then jynb(INT_MIN + 1, ...)).
    let km = (qm + 0.5 * f64::from(m)) as i32;

    // Unlike in xsf, a huge km and an allocation failure share one NaN return. Allow Bessel orders
    // up to two Fourier indices plus their offset.
    let arrays = (km < 251).then(|| {
        let fg = try_zeroed(251);
        let bessel: [_; 8] = array::from_fn(|_| try_zeroed(2 * km as usize + 2));
        (fg, bessel)
    });
    let Some((
        Some(mut fg),
        [
            Some(mut bj1),
            Some(mut dj1),
            Some(mut bj2),
            Some(mut dj2),
            Some(mut by1),
            Some(mut dy1),
            Some(mut by2),
            Some(mut dy2),
        ],
    )) = arrays
    else {
        *f1r = f64::NAN;
        *d1r = f64::NAN;
        *f2r = f64::NAN;
        *d2r = f64::NAN;
        return None;
    };

    let kd = kd(kf, m);
    let a = cva2(kd, m, q);
    fcoef(kd, m, q, a, &mut fg);
    let mut ic = m / 2 + 1;
    if kd == 4 {
        ic = m / 2;
    }

    let c1 = (-x).exp();
    let c2 = x.exp();
    let u1 = q.sqrt() * c1;
    let u2 = q.sqrt() * c2;
    let fg = &fg[..km as usize];
    let offset = (kd / 2) as usize;
    // Unlike in xsf, divide by the largest Fourier coefficient (DLMF 28.24.2-5), as the products
    // cancel by up to its ratio to the first one. Retain three quarters of the bits in the phases,
    // as the double-double arguments err by about ε² u.
    //
    // For the second kind, shift only for x >= 0 or small u1, as the products relative to the
    // largest are about (-u1²/4)^j / j!² (DLMF 10.7.3-4, 28.4.22). For larger u1, shift only where
    // that cancels less.
    let gap = a - (u1 * u1 + u2 * u2);
    // Unlike in xsf, return signed infinities if the first Fourier coefficient underflows.
    //
    // Both outputs overflow for x <= 0 before the turning point (DLMF 28.24.2-5).
    if kc == 2 && x <= 0.0 && gap >= 0.0 && fg[0] == 0.0 && q > 0.0 {
        *f2r = f64::NEG_INFINITY;
        *d2r = f64::INFINITY;
        return None;
    }
    // Unlike in xsf, also shift if the origin normalization underflows. Its denominator is at most
    // 2 + 4 + ... + 2 km since |fg[k]| <= 1 (DLMF 28.4.9-12, 28.23.7, 9, 11, 13).
    let tiny = kc == 1
        && q > 0.0
        && q.min(1.0) * fg[0] < f64::MIN_POSITIVE * f64::from(km * (km + 1))
        && first_kind_near_origin(kd, m, q, a, 0.0, fg, true).is_none();
    let converges = q > 0.0 && x >= -1.0 && u1 <= u2.max(1.0);
    // Below `JYNB_TINY`, `jynb` returns placeholders for the orders of J to shift to.
    let can_shift = if kc == 1 {
        u1.max(u2) >= JYNB_TINY || tiny
    } else {
        converges
    };
    let resolved = u1.max(u2) * f64::EPSILON * SQRT_EPSILON.sqrt() < 1.0;
    let shift = if a > 2.0 * q && resolved && can_shift {
        largest(fg)
    } else {
        0
    };
    let n = km + shift + 1;
    let (mut nm1, mut nm2) = (0, 0);
    // Unlike in xsf, keep the rounding error of a Bessel argument, as it shifts the phase of the
    // Hankel expansion, which `jynb` only uses above 300. Square exp(x/2), since the double-double
    // exp overflows before the f64 one. Above the limit of `resolved`, keep the rounded phase and
    // so the signs of xsf.
    let rounding = |u: f64, x: f64| -> f64 {
        let half = Dd::from(0.5 * x).exp();
        (Dd::from(q).sqrt() * half * half - u).into()
    };
    let with_error = |u: f64, x: f64| {
        if u > 300.0 && resolved {
            dd(u, rounding(u, x))
        } else {
            u.into()
        }
    };
    jynb(n, with_error(u1, -x), &mut nm1, &mut bj1, &mut dj1, &mut by1, &mut dy1);
    jynb(n, with_error(u2, x), &mut nm2, &mut bj2, &mut dj2, &mut by2, &mut dy2);

    // Unlike in xsf, try continuation from the origin. Bound x², |a|x² and 2qx² by 2^-12 for the
    // five Taylor terms in x² (DLMF 28.20.1), so their fifth powers are at most 2^-60.
    let scale = a.abs().max(2.0 * q);
    let step = 64.0 * x.abs() * scale.max(1.0).sqrt();
    // Unlike in xsf, limit cancellation in a - 2q to half the bits, as Mc1''(0) = (a - 2q) Mc1(0).
    let taylor = kc == 1 && step <= 1.0 && (kf != 1 || (a - 2.0 * q).abs() > SQRT_EPSILON * scale);
    let try_origin = kc == 1
        && q <= 3.0 * f64::from(m)
        && a >= 1.0
        && a - 2.0 * q >= a / 32.0
        && (taylor || 2.0 * q * (2.0 * x).cosh() < a);
    // Unlike in xsf, estimate first-kind errors for continuation and reflection. Use the same
    // turning-point test as mathieu_mod even if the cosh test rounds the other way.
    let continue_first = try_origin || taylor && x != 0.0;
    let estimate = continue_first || kc == 1 && x > 1.0 && !past_turning_point(q, a, x);
    let prefer_origin = |out: [&mut f64; 2], mut conds: [f64; 2]| {
        // The origin condition numbers are at least 1.
        if conds.iter().all(|&c| c <= 2.0) {
            return None;
        }
        if continue_first && let Some(origin) = first_kind_near_origin(kd, m, q, a, x, fg, taylor) {
            // Unlike in xsf, also recover the cancelling odd component. Blend back to the product
            // sum at the cutoff using the first omitted power in Mc1'(x)/x.
            if !try_origin {
                let i = usize::from(kf == 1);
                let (new, _) = origin[i];
                *out[i] = new + step.powi(10) * (*out[i] - new);
                return None;
            }
            // Unlike in xsf, allow a subnormal continuation to replace a normal sum or a zero more
            // than one subnormal step away. The anchor cannot resolve rounding midpoints.
            for ((out, sum_cond), (new, cond)) in out.into_iter().zip(&mut conds).zip(origin) {
                let missed = taylor && *out == 0.0 && new.abs() > DENORM_MIN;
                let resolved =
                    new.is_normal() || x == 0.0 || new.is_finite() && (out.is_normal() || missed);
                if resolved && 2.0 * cond < *sum_cond {
                    (*out, *sum_cond) = (new, cond);
                }
            }
        }
        Some(MathieuEstimate::First(conds.map(|c| c * f64::EPSILON)))
    };

    let sign = neg_one_pow(kf - 1);
    // The values and derivatives with their condition estimates
    let sum = |shift: usize, bj1: &[f64], dj1: &[f64], b: &[f64], db: &[f64]| {
        // DLMF 28.24.2 halves the products for s = 0.
        let eps_s = if shift + offset == 0 { 2.0 } else { 1.0 };
        let scale = neg_one_pow(ic - 1) / (eps_s * fg[shift]);
        let (mut y, mut dy, mut ay, mut ady) = (0.0, 0.0, 0.0, 0.0);
        for (k, &c) in fg.iter().enumerate() {
            let lo = k.abs_diff(shift);
            let hi = k + shift + offset;
            let cross = |p: &[f64], q: &[f64]| {
                let a = p[lo] * q[hi];
                let b = p[hi] * q[lo];
                (a + sign * b, a.abs() + b.abs())
            };
            // J_(-n) = (-1)^n J_n, and likewise for Y and their derivatives.
            let t = neg_if_odd(k.max(shift), scale * c);
            let (v, av) = cross(bj1, b);
            let (d2, ad2) = cross(bj1, db);
            let (d1, ad1) = cross(dj1, b);
            y += t * v;
            dy += t * (u2 * d2 - u1 * d1);
            ay += t.abs() * av;
            ady += t.abs() * (u2 * ad2 + u1 * ad1);
        }
        [(y, ay / y.abs()), (dy, ady / dy.abs())]
    };
    let shift = shift as usize;
    let mut first = (kc == 3 || kc == 1 && shift != 0).then(|| sum(shift, &bj1, &dj1, &bj2, &dj2));
    // DLMF 10.14.4 and 10.6.1 bound the orders k > nm > t/2 that `jynb` zeroes: |J_k(t)| and
    // |J_k'(t)| are at most (t/2)^nm / nm!. Their partners are at most 1 (DLMF 10.14.1), and so are
    // the coefficients relative to the largest one, which the shift divides by.
    let zeroed = |t: f64, nm: i32| {
        let k = f64::from(nm);
        if nm < n {
            (k * (0.5 * t).ln() - lgam(k + 1.0)).exp()
        } else {
            0.0
        }
    };
    let mut first_kept = first.is_some_and(|[(y, _), (dy, _)]| {
        let bound = 2.0 * f64::from(km) * zeroed(u1, nm1).max(zeroed(u2, nm2));
        bound <= f64::EPSILON * y.abs() && (u1 + u2) * bound <= f64::EPSILON * dy.abs()
    });

    // Unlike in xsf, recover truncated J orders when continuation is unavailable.
    if kc == 1 && shift != 0 && !first_kept && (tiny || !try_origin) {
        extend_j(u1, nm1, n, &mut bj1, &mut dj1);
        extend_j(u2, nm2, n, &mut bj2, &mut dj2);
        first = Some(sum(shift, &bj1, &dj1, &bj2, &dj2));
        first_kept = true;
    }

    // Unlike in xsf, divide by a later coefficient where the products cancel by more than their
    // number before the turning point. Past it, they only do so next to the zeros of the function.
    //
    // The products with the coefficients up to the largest one, which mostly share a sign, then add
    // up: the factors of the dominant ones are positive, as J_k(u) > 0 for k >= u (DLMF 10.21.3).
    let terms = f64::from(km);
    if kc == 1
        && gap > 0.0
        && !try_origin
        && let Some(first) = &mut first
        && first.iter().any(|&(_, cond)| cond > terms)
    {
        let further = u1.min(u2).ceil() as i32;
        extend_j(u1, nm1, n + further, &mut bj1, &mut dj1);
        extend_j(u2, nm2, n + further, &mut bj2, &mut dj2);
        let later = shift + further as usize;
        // The rounding of u1 and u2 is a small step in x, which matters for the output that is zero
        // at x = 0.
        let step = 0.5 * (rounding(u2, x) / u2 - rounding(u1, -x) / u1);
        let later = step_x(sum(later, &bj1, &dj1, &bj2, &dj2), step, gap);
        for (out, new) in first.iter_mut().zip(later) {
            // The later sum cancels as well where the output is close to a zero.
            if terms * new.1 < out.1 {
                *out = new;
            }
        }
    }

    // Unlike in xsf, continue the orders of Y that `jynb` leaves out: where J_n(u2) < 10^-200, Y_m
    // can still be finite.
    let continued = kc != 1 && converges && (u2 < JYNB_TINY || nm2 < n);
    let continued_sum = |by: &mut [f64], dby: &mut [f64]| {
        // Leave room for Y_k'(u2) ~ k Y_k(u2) / u2 and for the orders above m.
        let scale = pow2(-200) * u2.min(1.0);
        scaled_y(u2, scale, &mut by[..=n as usize], dby);
        // Rounding u2 is a small step in x, amplified by about m.
        let step = rounding(u2, x) / u2;
        let [(y, cond), (dy, d_cond)] = step_x(sum(shift, &bj1, &dj1, by, dby), step, gap);
        // The clamped orders can lose the sign of an overflowing derivative.
        if (y / scale).is_infinite() {
            [(f64::NEG_INFINITY, cond), (f64::INFINITY, d_cond)]
        } else {
            [(y / scale, cond), (dy / scale, d_cond)]
        }
    };
    // Unlike in xsf, drop the shift for the first kind well below the turning point if the zeroed
    // orders can exceed its rounding error.
    if continued || shift != 0 && (kc != 1 || first_kept) {
        if let Some([(y, cond), (dy, d_cond)]) = first {
            (*f1r, *d1r) = (y, dy);
            if estimate {
                return prefer_origin([f1r, d1r], [cond, d_cond]);
            }
        }
        if kc != 1 {
            let mut out = if continued {
                continued_sum(&mut by1, &mut dy1)
            } else {
                sum(shift, &bj1, &dj1, &by2, &dy2)
            };
            if u1 > 1.0 {
                // Keep the unshifted sum where its condition estimate is smaller.
                for (out, unshifted) in out.iter_mut().zip(sum(0, &bj1, &dj1, &by2, &dy2)) {
                    if unshifted.1 < out.1 {
                        *out = unshifted;
                    }
                }
            }
            [(*f2r, _), (*d2r, _)] = out;
        }
        return None;
    }
    // Unlike in xsf, the four series below sum all km terms rather than stop at the first
    // negligible term from the fifth on: a product of Bessel functions can nearly vanish before the
    // largest terms.
    if kc != 2 {
        *f1r = 0.0;
        for k in 1..=km {
            let k_ = k as usize;
            if kd == 1 {
                *f1r += neg_one_pow(ic + k) * fg[k_ - 1] * bj1[k_ - 1] * bj2[k_ - 1];
            } else if kd == 2 || kd == 3 {
                *f1r += neg_one_pow(ic + k)
                    * fg[k_ - 1]
                    * (bj1[k_ - 1] * bj2[k_] + neg_one_pow(kd) * bj1[k_] * bj2[k_ - 1]);
            } else {
                *f1r += neg_one_pow(ic + k)
                    * fg[k_ - 1]
                    * (bj1[k_ - 1] * bj2[k_ + 1] - bj1[k_ + 1] * bj2[k_ - 1]);
            }
        }

        let value_sum = *f1r;
        *f1r /= fg[0];

        *d1r = 0.0;
        for k in 1..=km {
            let k_ = k as usize;
            if kd == 1 {
                *d1r += neg_one_pow(ic + k)
                    * fg[k_ - 1]
                    * (c2 * bj1[k_ - 1] * dj2[k_ - 1] - c1 * dj1[k_ - 1] * bj2[k_ - 1]);
            } else if kd == 2 || kd == 3 {
                *d1r += neg_one_pow(ic + k)
                    * fg[k_ - 1]
                    * (c2 * (bj1[k_ - 1] * dj2[k_] + neg_one_pow(kd) * bj1[k_] * dj2[k_ - 1])
                        - c1 * (dj1[k_ - 1] * bj2[k_] + neg_one_pow(kd) * dj1[k_] * bj2[k_ - 1]));
            } else {
                *d1r += neg_one_pow(ic + k)
                    * fg[k_ - 1]
                    * (c2 * (bj1[k_ - 1] * dj2[k_ + 1] - bj1[k_ + 1] * dj2[k_ - 1])
                        - c1 * (dj1[k_ - 1] * bj2[k_ + 1] - dj1[k_ + 1] * bj2[k_ - 1]));
            }
        }
        let derivative_sum = *d1r;
        *d1r *= q.sqrt() / fg[0];
        if estimate {
            // Unlike in xsf, count orders beyond `jynb`'s cutoff `nm` as truncation error, and all
            // orders above 0 below `JYNB_TINY`, where `jynb` returns the values at t = 0.
            //
            // DLMF 10.14.4 and 10.6.1 bound the zeroed orders: |J_k(t)| <= (t/2)^k / k! and
            // |J_k'(t)| <= (t/2)^(k-1) / (k-1)!.
            let cutoff = |t: f64, nm: i32| if t < JYNB_TINY { 0 } else { nm as usize };
            let (nm1, nm2) = (cutoff(u1, nm1), cutoff(u2, nm2));
            let top = fg.len() - 1 + offset;
            for (t, nm, b, db) in [(u1, nm1, &mut bj1, &mut dj1), (u2, nm2, &mut bj2, &mut dj2)] {
                if nm >= top {
                    continue;
                }
                let mut bound = 1.0;
                for k in 1..=top {
                    let next = bound * (0.5 * t / k as f64);
                    if k > nm {
                        (b[k], db[k]) = (next, bound);
                    }
                    bound = next;
                }
            }
            let truncated = |k, l| usize::from(k > nm1 || l > nm2);
            let [mut value, mut derivative] = [[0.0; 2]; 2];
            for (n, &c) in fg.iter().enumerate() {
                let j = n + offset;
                let pair = |u: &[f64], v: &[f64]| {
                    let mut p = [0.0; 2];
                    p[truncated(n, j)] = (u[n] * v[j]).abs();
                    if j != n {
                        p[truncated(j, n)] += (u[j] * v[n]).abs();
                    }
                    p
                };
                let (bb, bd, db) = (pair(&bj1, &bj2), pair(&bj1, &dj2), pair(&dj1, &bj2));
                for i in 0..2 {
                    value[i] += c.abs() * bb[i];
                    derivative[i] += c.abs() * (c2 * bd[i] + c1 * db[i]);
                }
            }
            // The truncated terms add to the error and can hide that much of the true sum.
            let cond = |[kept, truncated]: [f64; 2], sum: f64| {
                (kept + truncated / f64::EPSILON) / (sum.abs() - truncated).max(0.0)
            };
            let conds = [cond(value, value_sum), cond(derivative, derivative_sum)];
            return prefer_origin([f1r, d1r], conds);
        }
        if kc == 1 {
            return None;
        }
    }

    // Unlike in xsf, sum both outputs together and check the last nonzero coefficient. A zero of J
    // need not suppress its derivative, and fcoef can leave the top coefficient zero.
    let eps = 1.0e-14;
    let top = fg.iter().rposition(|&c| c != 0.0).unwrap_or(0);
    let (mut value, mut deriv) = (0.0, 0.0);
    let (mut abs_sum, mut prev, mut step) = ([0.0; 2], [0.0; 2], [0.0; 2]);
    for (k, &c) in fg.iter().enumerate() {
        let t = neg_if_odd(ic as usize + k + 1, c);
        let (v, d) = if kd == 1 {
            (t * bj1[k] * by2[k], t * (c2 * bj1[k] * dy2[k] - c1 * dj1[k] * by2[k]))
        } else {
            let j = k + offset;
            let cross = |b: &[f64], y: &[f64]| b[k] * y[j] + sign * b[j] * y[k];
            (t * cross(&bj1, &by2), t * (c2 * cross(&bj1, &dy2) - c1 * cross(&dj1, &by2)))
        };
        let (w1, w2) = (value, deriv);
        value += v;
        deriv += d;
        abs_sum[0] += v.abs();
        abs_sum[1] += d.abs();
        if k <= top {
            prev = step;
            step = [value - w1, deriv - w2];
        }
    }

    *f2r = value / fg[0];
    *d2r = deriv * q.sqrt() / fg[0];
    let sums = [value, deriv];
    // Unlike in xsf, flag cancellation past the turning point for -1 <= x < 0.
    if (-1.0..0.0).contains(&x)
        && gap < 0.0
        && (0..2).any(|i| sums[i].abs() < SQRT_EPSILON * f64::from(km) * abs_sum[i])
    {
        return Some(MathieuEstimate::Cancellation);
    }
    let computed = u2 >= JYNB_TINY && top + offset <= nm2 as usize;
    if computed && (0..2).all(|i| step[i].abs() < sums[i].abs() * eps) {
        return None;
    }
    // Unlike in xsf, estimate the omitted geometric tail |step| r / (1 - r), r = |step / prev|.
    let tail = array::from_fn(|i| {
        if computed {
            step[i] * step[i] / (prev[i].abs() - step[i].abs()).max(0.0) / sums[i].abs()
        } else {
            f64::INFINITY
        }
    });
    // First-order summation error plus one rounding for division by fg[0] (Higham 1993, (3.5)). Use
    // the tail's direction only for like signs with both J orders above their argument.
    let roundoff = array::from_fn(|i| {
        if u1 + 1.0 < top as f64
            && step[i].signum() == sums[i].signum()
            && prev[i].signum() == step[i].signum()
        {
            0.5 * f64::EPSILON * f64::from(km) * (abs_sum[i] / sums[i].abs())
        } else {
            f64::INFINITY
        }
    });
    Some(MathieuEstimate::Second { tail, roundoff })
}

/// The maximum number of secant iterations of `refine`
const MAX_ITERATIONS: i32 = 100;

/// The maximum number of terms that `extended_depth` adds to the m + 10 of `cvf`. Each costs a
/// division per `cvf` call, and 2^11 of them cover m <= 44 up to the `cvql` shortcut of `cva2`.
const MAX_EXTRA_TERMS: i32 = 2048;

/// The depth of `cvf` at which its backward tail from the first j with (2j)^2 >= a + 4|q| has
/// contracted below the rounding error, if that j exceeds m + 10 and the depth exceeds m + 10 by at
/// most `MAX_EXTRA_TERMS`
fn extended_depth(m: i32, q: f64, a: f64) -> Option<i32> {
    let base = f64::from(m) + 10.0;
    let r = a + 4.0 * q.abs();
    if r > 4.0 * base * base {
        let depth = (r.sqrt() / 2.0).ceil() + f64::EPSILON.log(1.0 / 9.0).ceil();
        let max_depth =
            (base + f64::from(MAX_EXTRA_TERMS)).min(f64::from(i32::MAX - MAX_ITERATIONS));
        (depth <= max_depth).then_some(depth as i32)
    } else {
        None
    }
}

// Outlining `refine` slows `mathieu_a(2, 1)` by about 10%.
#[allow(clippy::inline_always)]
#[inline(always)]
fn refine(kd: i32, m: i32, q: f64, a: f64) -> f64 {
    // =====================================================
    // Purpose: calculate the accurate characteristic value
    //          by the secant method
    // Input :  m --- Order of Mathieu functions
    //          q --- Parameter of Mathieu functions
    //          A --- Initial characteristic value
    // Output:  A --- Refineed characteristic value
    // Routine called:  CVF for computing the value of F for
    //                  characteristic equation
    // ========================================================

    const EPS: f64 = 1e-14;

    // Unlike in xsf, continue `cvf` past m + 10 terms that end before (2j)^2 >= a + 4|q|. From
    // there on, the backward tail for a fixed trial `a` contracts by a factor 9 or more per term,
    // since the Fourier coefficients (DLMF 28.4.5-28.4.8) decrease by a factor 3 or more.
    let depth = extended_depth(m, q, a);
    // NOTE: the `int` sums `10 + m` and `mj++` overflow for `m > INT_MAX - 110`, which is UB in C++
    // (wrapping on x86-64)
    let mut mj = depth.unwrap_or(m.wrapping_add(10));
    let mut x0 = a;
    let mut f0 = cvf(kd, m, q, x0, mj);
    // Unlike in xsf, at the extended depth the second trial value and the final step are relative
    // to the Fourier matrix scale |a| + 2|q|, since from 1.002 a the secant can stop too early.
    let scale = a.abs() + 2.0 * q.abs();
    let mut x1 = if depth.is_some() {
        a + f64::EPSILON.sqrt() * scale
    } else {
        1.002 * a
    };
    let mut f1 = cvf(kd, m, q, x1, mj);
    // `x` is uninitialized in C++, but always assigned in the loop body before it's returned
    let mut x = 0.0;
    // (|f|, x) with the smallest residual at the extended depth
    let mut best = (f64::INFINITY, f64::NAN);
    for _it in 1..=MAX_ITERATIONS {
        mj = mj.wrapping_add(1);
        x = x1 - (x1 - x0) / (1.0 - f0 / f1);
        let f = cvf(kd, m, q, x, mj);
        let converged = if depth.is_some() {
            // Unlike in xsf, the iterate with the smallest residual wins
            if f.abs() < best.0 {
                best = (f.abs(), x);
            }
            (x - x1).abs() < EPS * scale
        } else {
            (1.0 - x1 / x).abs() < EPS
        };
        if converged || (f == 0.0) {
            break;
        }
        x0 = x1;
        f0 = f1;
        x1 = x;
        f1 = f;
    }
    if depth.is_some() { best.1 } else { x }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn refine_large_q() {
        // m + 10 terms of `cvf` lead to other characteristic values here; the expected values are
        // from Sturm counts of the Fourier matrix (DLMF 28.4.5-28.4.8) in Arb
        xsref::assert_cases(
            |(kd, m, q)| refine(kd, m, q, cvql(kd, m, q)),
            f64::EPSILON,
            &[
                ((2, 1, 4000.0), -7_621.781_172_301_028),
                ((4, 2, 8000.0), -15_464.596_852_062_434),
                ((1, 6, 18_874.530_216_113_384), -34_198.439_765_966_476),
            ],
        );
    }

    #[test]
    fn extended_depth_budget() {
        let depth = |kd, m, q| extended_depth(m, q, cvql(kd, m, q));
        assert_eq!(depth(2, 1, 4000.0), Some(63));
        // more than `MAX_EXTRA_TERMS` extra terms, or none
        assert_eq!(depth(1, 500_000_000, 6e18), None);
        assert_eq!(depth(1, 2, 1.0), None);
    }

    #[test]
    fn mtu12_huge_q() {
        let mut out = [0.0; 4];
        let [f1r, d1r, f2r, d2r] = &mut out;
        assert!(mtu12(1, 2, 1, 1e10, 1.0, f1r, d1r, f2r, d2r).is_none());
        assert!(out.iter().all(|v| v.is_nan()));
    }
}
