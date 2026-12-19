//! Translated into pure Rust from `xsf/cephes/zeta.h` (scipy/xsf@6b236b8).
//!
//! Cephes Math Library Release 2.0:  April, 1987
//! Copyright 1984, 1987 by Stephen L. Moshier
//! Direct inquiries to 30 Frost Street, Cambridge, MA 02140
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.

use std::f64::consts::LN_2;

use crate::consts::{MIN_SUBNORMAL_EXP, SQRT_EPSILON};
use crate::ext::{exp_rounded_times, ln_dd};
use crate::xsf::cephes::consts::MACHEP;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;

/// Above this q, use the large-q asymptotic expansion.
pub(crate) const ZETA_ASYMPTOTIC_Q: f64 = 1e8;

/// Whether the integral bound guarantees that `zeta(x, q)` rounds to zero for `q > 1`: for finite
/// `q`, `(x - 1) ln q > (1076 ln 2)` with `ln q <= ln(f64::MAX) < 1076 ln 2` implies `x > 2`, so by
/// DLMF 25.11.1, `zeta(x, q) <= q^(1 - x) (1/q + 1/(x - 1)) < 2 q^(1 - x) < DENORM_MIN / 2`.
fn zeta_underflows(x: f64, q: f64) -> bool {
    const UNDERFLOW_LOG: f64 = (2 - MIN_SUBNORMAL_EXP) as f64 * LN_2;
    (x - 1.0) * q.ln() > UNDERFLOW_LOG
}

/// Expansion coefficients
/// for Euler-Maclaurin summation formula
/// (2k)! / B2k
/// where B2k are Bernoulli numbers
pub(crate) const ZETA_A: [f64; 12] = [
    12.0,
    -720.0,
    30_240.0,
    -1_209_600.0,
    47_900_160.0,
    -1.892_437_580_318_379_2e9, /*1.307674368e12/691 */
    7.472_424_96e10,
    -2.950_130_727_918_164e12,  /*1.067062284288e16/3617 */
    1.164_678_281_435_006_7e14, /*5.109094217170944e18/43867 */
    -4.597_978_722_407_473e15,  /*8.028576626982912e20/174611 */
    1.815_210_540_194_354_6e17, /*1.5511210043330985984e23/854513 */
    -7.166_165_256_175_667e18,  /*1.6938241367317436694528e27/236364091 */
];

/* 30 Nov 86 -- error in third coefficient fixed */

/// Riemann zeta function of two arguments
///
/// ```text
///                 inf.
///                  -        -x
///   zeta(x,q)  =   >   (k+q)
///                  -
///                 k=0
/// ```
///
/// where x > 1 and q is not a negative integer or zero.
/// The Euler-Maclaurin summation formula is used to obtain
/// the expansion
///
/// ```text
///                n
///                -       -x
/// zeta(x,q)  =   >  (k+q)
///                -
///               k=1
///
///           1-x                 inf.  B   x(x+1)...(x+2j)
///      (n+q)           1         -     2j
///  +  ---------  -  -------  +   >    --------------------
///        x-1              x      -                   x+2j+1
///                   2(n+q)      j=1       (2j)! (n+q)
/// ```
///
/// where the B2j are Bernoulli numbers.  Note that (see zetac.c)
/// zeta(x,1) = zetac(x) + 1.
///
/// REFERENCE:
///
/// Gradshteyn, I. S., and I. M. Ryzhik, Tables of Integrals,
/// Series, and Products, p. 1073; Academic Press, 1980.
pub(crate) fn zeta(x: f64, q: f64) -> f64 {
    if x == 1.0 {
        // retinf
        return f64::INFINITY;
    }

    if x < 1.0 {
        // domerr
        return f64::NAN;
    }

    if q <= 0.0 {
        if q == q.floor() {
            // retinf
            return f64::INFINITY;
        }
        if x != x.floor() {
            // domerr
            return f64::NAN; /* because q^-x not defined */
        }

        // Unlike in xsf (scipy/xsf#370), the terms (q + k)^-x for q + k < 0 are summed in closed
        // form, instead of in the loop below. With r = q - floor(q):
        //
        //   zeta(x, q) = zeta(x, r) + (-1)^x (zeta(x, 1 - r) - zeta(x, 1 - q))
        //
        // The leading powers r^-x and (1 - r)^-x are summed first, so that they can cancel.
        let sign = if x % 2.0 == 1.0 { -1.0 } else { 1.0 };
        let (r, s) = (q - q.floor(), q.ceil() - q);
        let lead = r.powf(-x) + sign * s.powf(-x);
        let tail = zeta(x, r + 1.0) + sign * zeta(x, s + 1.0);
        return (lead + tail) - sign * zeta(x, 1.0 - q);
    }

    /* Asymptotic expansion
     * https://dlmf.nist.gov/25.11#E43
     */
    if q > ZETA_ASYMPTOTIC_Q {
        // 1 / (2 q) + x / (12 q^2), without overflowing q^2, or inf * 0 for x = inf
        let xq = if x.is_infinite() { 0.0 } else { x / q };
        let coeff = 1.0 / (x - 1.0) + (6.0 + xq) / q / 12.0;
        let lead = q.powf(1.0 - x);
        // Unlike in xsf, round once from double-double when q^(1 - x) is subnormal.
        return if lead < f64::MIN_POSITIVE {
            if zeta_underflows(x, q) {
                0.0
            } else {
                exp_rounded_times((Dd::ONE - x) * ln_dd(q), coeff.into())
            }
        } else {
            coeff * lead
        };
    }

    let lead = q.powf(-x);
    // Unlike in xsf, rescale by q^x when a significant term could become subnormal: for q > 1, any
    // term >= MACHEP * s stays normal once q^-x >= MIN_POSITIVE / MACHEP.
    if q > 1.0 && lead < f64::MIN_POSITIVE / MACHEP {
        if zeta_underflows(x, q) {
            0.0
        } else {
            exp_rounded_times(-x * ln_dd(q), zeta_normalized(x, q).into())
        }
    } else {
        zeta_sum(x, q, lead, |_, a| a.powf(-x))
    }
}

/// Hurwitz zeta scaled by q^x for finite x > 1 and q > 1.
pub(crate) fn zeta_normalized(x: f64, q: f64) -> f64 {
    // Relative to the leading q / (x - 1), the next term is about (x / q)^4 / 720 < EPSILON.
    if q > ZETA_ASYMPTOTIC_Q && x / q < SQRT_EPSILON.sqrt() {
        return q / (x - 1.0) + 0.5 + x / q / 12.0;
    }
    zeta_sum(x, q, 1.0, |k, _| (-x * (f64::from(k) / q).ln_1p()).exp())
}

#[inline]
fn zeta_sum(x: f64, q: f64, lead: f64, power: impl Fn(i32, f64) -> f64) -> f64 {
    /* Euler-Maclaurin summation formula */
    /* Permit negative q but continue sum until n+q > +9 .
     * This case should be handled by a reflection formula.
     * If q<0 and x is an integer, there is a relation to
     * the polyGamma function.
     */
    let mut s = lead;
    let mut a = q;
    let mut i = 0;
    let mut b = 0.0;
    while (i < 9) || (a <= 9.0) {
        i += 1;
        a += 1.0;
        b = power(i, a);
        s += b;
        // stop only if the corrections below, b * a / (x - 1) and -b / 2, are negligible
        //
        // Unlike in xsf (scipy/xsf#370), this also stops if `b` underflows.
        if b == 0.0 || (b / s).abs() < MACHEP && (b * a / ((x - 1.0) * s)).abs() < MACHEP {
            return s;
        }
    }

    let w = a;
    s += b * w / (x - 1.0);
    s -= 0.5 * b;
    let mut k = 0.0;
    for zeta_a in ZETA_A {
        // Unlike in xsf, multiply by (x + k) / w together so `b` cannot underflow (nor the rising
        // factorial overflow) while their product is still significant.
        b *= (x + k) / w;
        let t = b / zeta_a;
        s += t;
        if (t / s).abs() < MACHEP {
            return s;
        }
        k += 1.0;
        b *= (x + k) / w;
        k += 1.0;
    }
    s
}
