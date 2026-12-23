//! Translated into pure Rust from `xsf/cephes/gamma.h` (scipy/xsf@7fe05ab).
//!
//! From the Cephes Math Library Release 2.2 (July, 1992), Copyright 1984, 1987, 1989, 1992 by
//! Stephen L. Moshier.
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.
//!
//! Unlike in xsf, the parity of `floor(|x|)` is determined with an `i64` instead of an `int`, which
//! overflows (UB) for `|x| > 2^31`.

use core::ops::Mul;

use crate::consts::{EGAMMA, LN_PI, LN_SQRT_TAU, SQRT_TAU};
use crate::ext::ln_dd_series;
use crate::utils::{neg_one_pow, pow2};
use crate::xsf::cephes::consts::MAXGAM;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, quick_two_sum, two_prod_split, two_sum};
use crate::xsf::cephes::polevl::{p1evl, polevl};
use crate::xsf::cephes::psi;
use crate::xsf::cephes::rgamma::rgamma_stirling;
use crate::xsf::loggamma::{LOGGAMMA_TAYLOR_RADIUS, loggamma_taylor};
use crate::xsf::trig::cephes_sinpi;

use core::f64::consts::PI;

mod table;

// cephes/gamma.h

/// Inclusive upper bound on `|x|` for the Gamma recurrence.
pub(super) const GAMMA_STIRLING_CUTOFF: f64 = 33.0;

const GAMMA_P: [f64; 7] = [
    1.601_195_224_767_518_5e-4,
    1.191_351_470_065_863_8e-3,
    1.042_137_975_617_615_8e-2,
    4.763_678_004_571_372e-2,
    0.207_448_227_648_435_98,
    0.494_214_826_801_497_1,
    1.0,
];

const GAMMA_Q: [f64; 8] = [
    -2.315_818_733_241_201_4e-5,
    5.396_055_804_933_034e-4,
    -4.456_419_138_517_973e-3,
    1.181_397_852_220_604_3e-2,
    3.582_363_986_054_986_5e-2,
    -0.234_591_795_718_243_35,
    7.143_049_170_302_73e-2,
    1.0,
];

/* Stirling's formula for the Gamma function */
const GAMMA_STIR: [f64; 5] = [
    7.873_113_957_930_937e-4,
    -2.295_499_616_133_781_3e-4,
    -2.681_326_178_057_812_4e-3,
    3.472_222_216_054_586_6e-3,
    8.333_333_333_334_822e-2,
];

const MAXSTIR: f64 = 143.016_08;

/* Gamma function computed by Stirling's formula.
 * The polynomial STIR is valid for 33 <= x <= 172.
 */
fn stirf(x: f64) -> f64 {
    // Unlike in xsf, which returns inf at `MAXGAM` itself, where Gamma is finite
    if x > MAXGAM {
        return f64::INFINITY;
    }
    let w = stirf_series(x);
    let mut y = x.exp();
    if x > MAXSTIR {
        /* Avoid overflow in pow() */
        let v = x.powf(0.5 * x - 0.25);
        y = v * (v / y);
    } else {
        y = x.powf(x - 0.5) / y;
    }
    SQRT_TAU * y * w
}

/// The series factor `1 + O(1/x)` of `stirf`
fn stirf_series(x: f64) -> f64 {
    let w = 1.0 / x;
    1.0 + w * polevl(w, &GAMMA_STIR)
}

/// From here on, `Gamma(-q)` rounds to zero even next to a pole, as `sin(pi d) >= 2 d` for the
/// distance `d >= ulp(q)` to it: `pi / (2 ulp(q) Gamma(q + 1)) < 2^-1078`
const MAX_REFLECT: f64 = 184.0;

/// `pi / (z Gamma(q))` for `q > MAXSTIR`, dividing by the halves of Stirling's power, as
/// `z Gamma(q)` overflows before the reflected Gamma underflows
#[cold]
fn reflect_stirf_halves(z: f64, q: f64) -> f64 {
    if q >= MAX_REFLECT {
        0.0
    } else {
        let v = q.powf(0.5 * q - 0.25);
        PI / (z * SQRT_TAU * stirf_series(q)) / v / (v / q.exp())
    }
}

/// Gamma function
///
/// Returns Gamma function of the argument.  The result is
/// correctly signed.
///
/// Arguments |x| <= 33 are reduced by recurrence and the function
/// approximated by a rational function of degree 6/7 in the
/// interval (2,3).  Large arguments are handled by Stirling's
/// formula. Large negative arguments are made positive using
/// a reflection formula.
///
/// ACCURACY:
///
/// ```text
///                      Relative error:
/// arithmetic   domain     # trials      peak         rms
///    IEEE    -170, -33     20000       7.5e-16     1.9e-16
///    IEEE     -33,  33     20000       1.1e-15     2.1e-16
///    IEEE      33, 171.6   20000       5.7e-16     1.5e-16
/// ```
///
/// Error for arguments outside the test range will be larger
/// owing to error amplification by the exponential function.
pub(crate) fn gamma(mut x: f64) -> f64 {
    let mut sgngam = 1;

    if !x.is_finite() {
        if x > 0.0 {
            // gamma(+inf) = +inf
            return x;
        }
        // gamma(NaN) and gamma(-inf) both should equal NaN.
        return f64::NAN;
    }

    if x == 0.0 {
        /* For pole at zero, value depends on sign of zero.
         * +inf when approaching from right, -inf when approaching
         * from left. */
        return f64::INFINITY.copysign(x);
    }

    let q = x.abs();

    if q > GAMMA_STIRLING_CUTOFF {
        let mut z;
        if x < 0.0 {
            let mut p = q.floor();
            if p == q {
                // x is a negative integer. This is a pole.
                return f64::NAN;
            }
            let i = p as i64;
            if (i & 1) == 0 {
                sgngam = -1;
            }
            z = q - p;
            if z > 0.5 {
                p += 1.0;
                z = q - p;
            }
            z = q * cephes_sinpi(z);
            if z == 0.0 {
                return f64::from(sgngam) * f64::INFINITY;
            }
            z = z.abs();
            let d = z * stirf(q);
            // Unlike in xsf, which returns a signed zero when `d` is infinite
            z = if d.is_finite() {
                PI / d
            } else {
                reflect_stirf_halves(z, q)
            };
        } else {
            z = stirf(x);
        }
        return f64::from(sgngam) * z;
    }

    let mut z = 1.0;
    // Unlike in xsf, count the steps to [2, 3) once. Each subtraction is exact for 3 <= x <= 33.
    for _ in 2..x as i32 {
        x -= 1.0;
        z *= x;
    }

    while x < 0.0 {
        if x > -1.0e-9 {
            return gamma_small(x, z);
        }
        z /= x;
        x += 1.0;
    }

    while x < 2.0 {
        if x < 1.0e-9 {
            return gamma_small(x, z);
        }
        z /= x;
        x += 1.0;
    }

    if x == 2.0 {
        return z;
    }

    x -= 2.0;
    let p = polevl(x, &GAMMA_P);
    let q = polevl(x, &GAMMA_Q);
    z * p / q
}

/// The `small:` label of `Gamma`
fn gamma_small(x: f64, z: f64) -> f64 {
    if x == 0.0 {
        /* For this to have happened, x must have started as a negative integer. */
        f64::NAN
    } else {
        z / ((1.0 + EGAMMA * x) * x)
    }
}

/// Real Gamma for the public entry point.
pub(crate) fn gamma_interpolated(x: f64) -> f64 {
    const SMALL: f64 = 1.0e-9;

    // Unlike in xsf, interpolate about the nearest multiple of 1/2 to avoid rounding at each shift.
    let q = x.abs();
    if !(q <= GAMMA_STIRLING_CUTOFF) {
        return gamma(x);
    }
    // Unlike in xsf, expand Gamma itself near zero, starting with 1/x (DLMF 5.7.1).
    if q < 0.25 * f64::EPSILON {
        // The constant term is less than a quarter ulp of 1/x. Avoid subnormal split products.
        return 1.0 / x;
    }
    if q < SMALL {
        const C1: f64 = EGAMMA * EGAMMA / 2.0 + PI * PI / 12.0;
        let y = 1.0 / x;
        let (p, p_err) = two_prod_split(y, x);
        let y_err = y * ((1.0 - p) - p_err);
        return y + (y_err + (C1 * x - EGAMMA));
    }

    // Adding -0.0 compiles to nothing, unlike 0.0.
    let (p, q) = gamma_quotient(x, -0.0);
    if q == 1.0 {
        p
    } else if q == 0.0 {
        f64::NAN
    } else {
        1.0 / q
    }
}

/// Relative to 1, a term below this is lost even in a double-double. Its products may be subnormal,
/// which are slow.
const NEGLIGIBLE: f64 = f64::EPSILON * f64::EPSILON;

/// `x + m` and its rounding error, or 0 instead if `x` or `m` is [`NEGLIGIBLE`]
pub(super) fn gamma_two_sum(x: f64, m: f64) -> (f64, f64) {
    if x.abs().min(m.abs()) < NEGLIGIBLE {
        (x + m, 0.0)
    } else {
        two_sum(x, m)
    }
}

/// `(p, q)` with `Γ(x + e) = p / q` for `|x| <= GAMMA_STIRLING_CUTOFF` and a rounding error `e` of
/// `x`, where one of `p` and `q` is 1, and `q` is 0 at a pole
// Outlining it slows `gamma` by ~10%.
#[allow(clippy::inline_always)]
#[inline(always)]
pub(super) fn gamma_quotient(x: f64, e: f64) -> (f64, f64) {
    gamma_quotient_as(x, e, |hi, lo| hi + lo)
}

/// [`gamma_quotient`] with a relative error mostly below 2^-56 and at most 2^-52
pub(crate) fn gamma_quotient_dd(x: Dd) -> Option<(Dd, Dd)> {
    let in_table = x.hi.abs() <= GAMMA_STIRLING_CUTOFF;
    in_table.then(|| gamma_quotient_as(x.hi, x.lo, |hi, lo| Dd::new(hi) + lo))
}

/// [`gamma_quotient`] with the last `sum` of two parts in the precision of `T`
#[allow(clippy::inline_always)]
#[inline(always)]
fn gamma_quotient_as<T>(x: f64, e: f64, sum: impl Fn(f64, f64) -> T) -> (T, T)
where
    T: From<f64> + Mul<Output = T>,
{
    // The spacing about SHIFT is one. Its low 32 bits are zero, so adding 2x gives the signed row
    // offset in those bits and the rounded center without an integer conversion.
    const SHIFT: f64 = 1.5 * pow2(52);
    // The spacing about GRID is 2^-10.
    const GRID: f64 = 1.5 * pow2(42);

    let shifted = 2.0 * x + SHIFT;
    let m = shifted.to_bits() as i32;
    let r = x - 0.5 * (shifted - SHIFT);
    let u = r + e;
    let i = (m + 2 * GAMMA_STIRLING_CUTOFF as i32) as usize;
    let [high @ .., c2, c1, c0] = &table::COEFF[i];
    let [e2, e1, e0] = table::COEFF_LO[i];
    let v = if u.abs() < NEGLIGIBLE {
        // As |c1 / c0| < 4
        T::from(*c0)
    } else {
        // Split u = a + b with a on the grid. The table rounds c1 and c2 so that c1 a and c2 a^2
        // are exact. As |c1 / c0| < 4 and |a| <= 1/4, the constant dominates the first sum.
        let a = (u + GRID) - GRID;
        let b = (r - a) + e;
        let (s, s_err) = quick_two_sum(*c0, c1 * a);
        let low = s_err + e0 + (e2 * u + e1) * u + b * (c1 + c2 * (u + a));
        let u2 = u * u;
        sum(s, c2 * (a * a) + (low + polevl_pairs(u, u2, high) * (u2 * u)))
    };
    if m > 2 {
        (v, T::from(1.0))
    } else if m <= 0 && m % 2 == 0 {
        // At a pole the row interpolates 1 / (u Gamma(x)). Restore the zero.
        (T::from(1.0), sum(r, e) * v)
    } else {
        (T::from(1.0), v)
    }
}

/// The bound of [`gamma_quotient_wide`], where `NEGLIGIBLE / Γ(x)` is still normal
pub(super) const GAMMA_QUOTIENT_MAX: f64 = 157.0;

/// `(p, q)` with `Γ(x + e) = p / q` for `|x| <= GAMMA_QUOTIENT_MAX` and `e` from [`gamma_two_sum`]
pub(super) fn gamma_quotient_wide(x: f64, e: f64) -> (f64, f64) {
    let q = x.abs();
    if q <= GAMMA_STIRLING_CUTOFF {
        return gamma_quotient(x, e);
    }
    // 1 / Γ(|x + e|) to first order in e, with ψ(q) ~ ln(q - 1/2)
    let r = rgamma_stirling(q);
    let r = r - r * (x.signum() * e * (q - 0.5).ln());
    if x > 0.0 {
        (1.0, r)
    } else {
        // Reflect about zero (DLMF 5.5.1, 5.5.3).
        let n = x.round();
        (-PI * r, neg_one_pow(n) * x * cephes_sinpi((x - n) + e))
    }
}

/// Whether the first omitted term of [`gamma_ratio_series`] is below 2^-54, where it is about
/// `(|m|^3 / (24 w^2))^5 / 5!`
pub(super) fn is_small_gamma_step(x: f64, m: f64) -> bool {
    // Any |m| < 1 passes. Its cube may be subnormal.
    let k = m.abs().max(1.0);
    x >= GAMMA_STIRLING_CUTOFF - 1.0 && 32.0 * k * k * k < x.min(x + m).powi(2)
}

/// `Γ(x + m) / Γ(x)` by the expansion in even powers of `1 / w` (DLMF 5.11.14), for steps with
/// [`is_small_gamma_step`]
pub(super) fn gamma_ratio_series(x: f64, m: f64) -> f64 {
    let (w, e) = two_sum(x, 0.5 * (m - 1.0));
    if m.abs() < NEGLIGIBLE * w {
        // The corrections are O(m / w).
        return w.powf(m);
    }
    let r = 1.0 / w;
    let v = r * r;
    // The series of the reciprocal ratio for a negative m, with the same w
    let k = m.abs();
    let n = k + 1.0;
    // With C(k, 2j) as a running product and B_2j^(n)(n / 2) / n, for j = 4, ..., 1
    let s = (((175.0 * n + 420.0) * n + 404.0) * n + 144.0) * (1.0 / 34560.0);
    let s = v * (k - 6.0) * (k - 7.0) * (1.0 / 56.0) * s;
    let s = s - ((35.0 * n + 42.0) * n + 16.0) * (1.0 / 4032.0);
    let s = v * (k - 4.0) * (k - 5.0) * (1.0 / 30.0) * s + (5.0 * n + 2.0) * (1.0 / 240.0);
    let s = v * (k - 2.0) * (k - 3.0) * (1.0 / 12.0) * s - 1.0 / 12.0;
    let s = v * k * (k - 1.0) * 0.5 * n * s;
    let s = if m < 0.0 { -s / (1.0 + s) } else { s } + m * e * r;
    let p = w.powf(m);
    if s.abs() < f64::EPSILON / 16.0 {
        // Also where p * s would be infinite or subnormal
        p
    } else if p.is_infinite() {
        let p = w.powf(0.5 * m);
        p * (1.0 + s) * p
    } else {
        p + p * s
    }
}

/// `polevl(x, c)` by Horner's scheme in `x2 = x^2` on the odd and even powers at once
fn polevl_pairs(x: f64, x2: f64, c: &[f64; 14]) -> f64 {
    let (pairs, _) = c.as_chunks::<2>();
    let [odd, even] = pairs[1..]
        .iter()
        .fold(pairs[0], |[odd, even], [c1, c0]| [odd * x2 + c1, even * x2 + c0]);
    odd * x + even
}

/* A[]: Stirling's formula expansion of log Gamma
 * B[], C[]: log Gamma function between 2 and 3
 */
const GAMMA_A: [f64; 5] = [
    8.116_141_674_705_085e-4,
    -5.950_619_042_843_014e-4,
    7.936_503_404_577_169e-4,
    -2.777_777_777_300_997e-3,
    8.333_333_333_333_319e-2,
];

const GAMMA_B: [f64; 6] = [
    -1_378.251_525_691_208_6,
    -38_801.631_513_463_784,
    -331_612.992_738_871_2,
    -1_162_370.974_927_623,
    -1_721_737.008_208_396_6,
    -853_555.664_245_765_4,
];

const GAMMA_C: [f64; 6] = [
    /* 1.00000000000000000000E0, */
    -351.815_701_436_523_45,
    -17_064.210_665_188_115,
    -220_528.590_553_854_45,
    -1_139_334.443_679_825_2,
    -2_532_523.071_775_829_4,
    -2_018_891.414_335_327_7,
];

pub(super) const MAXLGM: f64 = 2.556_348e305;

/* In xsf, optimizations for this function are disabled for GCC on 32-bit systems, since they can
 * degrade its precision. Rust never reassociates or contracts floating point operations. */
fn lgam_large_x(x: f64) -> f64 {
    let q = (x - 0.5) * x.ln() - x + LN_SQRT_TAU;
    if x > 1.0e8 {
        return q;
    }
    let mut p = 1.0 / (x * x);
    p = ((7.936_507_936_507_937e-4 * p - 2.777_777_777_777_778e-3) * p + 8.333_333_333_333_333e-2)
        / x;
    q + p
}

pub(crate) const LGAM_STIRLING_MIN: f64 = 13.0;

/// [`lgam`] and the sign of the Gamma function, returned as `(lgam(x), sign)` instead of through
/// the `int *sign` out-parameter
pub(crate) fn lgam_sgn(mut x: f64) -> (f64, i32) {
    let mut sign = 1;

    if !x.is_finite() {
        return (x, sign);
    }

    if x < -34.0 {
        let q = -x;
        let w;
        (w, sign) = lgam_sgn(q);
        let mut p = q.floor();
        if p == q {
            // lgsing:
            return (f64::INFINITY, sign);
        }
        let i = p as i64;
        if (i & 1) == 0 {
            sign = -1;
        } else {
            sign = 1;
        }
        let mut z = q - p;
        if z > 0.5 {
            p += 1.0;
            z = p - q;
        }
        z = q * cephes_sinpi(z);
        if z == 0.0 {
            // goto lgsing;
            return (f64::INFINITY, sign);
        }
        /*     z = log(M_PI) - log( z ) - w; */
        z = LN_PI - z.ln() - w;
        return (z, sign);
    }

    // Unlike in xsf, which only does this in `gammaln` and the real `loggamma` (scipy/xsf#531), the
    // Taylor series of `loggamma` around 1 is used near the zeros at 1 and 2, where the recurrence
    // below only has a small absolute error. Above 2 it has a small relative error already.
    if (x - 1.0).abs() < LOGGAMMA_TAYLOR_RADIUS {
        // (`+ 0.0` keeps lgam(1) = +0)
        return (loggamma_taylor(x) + 0.0, 1);
    }
    if x < 2.0 && x > 2.0 - LOGGAMMA_TAYLOR_RADIUS {
        return ((x - 1.0).ln() + loggamma_taylor(x - 1.0), 1);
    }

    // DLMF 5.7.3: ln|Gamma(x)| = -ln|x| - gamma*x + ..., and gamma*x < eps
    if x != 0.0 && x.abs() < f64::MIN_POSITIVE {
        return (-x.abs().ln(), if x < 0.0 { -1 } else { 1 });
    }
    if x < LGAM_STIRLING_MIN {
        let mut z = 1.0;
        let mut p = 0.0;
        let mut u = x;
        while u >= 3.0 {
            p -= 1.0;
            u = x + p;
            z *= u;
        }
        while u < 2.0 {
            if u == 0.0 {
                // goto lgsing;
                return (f64::INFINITY, sign);
            }
            z /= u;
            p += 1.0;
            u = x + p;
        }
        if z < 0.0 {
            sign = -1;
            z = -z;
        } else {
            sign = 1;
        }
        if u == 2.0 {
            return (z.ln(), sign);
        }
        p -= 2.0;
        x += p;
        p = x * polevl(x, &GAMMA_B) / p1evl(x, &GAMMA_C);
        return (z.ln() + p, sign);
    }

    if x > MAXLGM {
        // Unlike in xsf, factor out x before x ln(x) overflows (DLMF 5.11.1).
        return (x * (x.ln() - 1.0), sign);
    }

    if x >= 1000.0 {
        return (lgam_large_x(x), sign);
    }

    let q = (x - 0.5) * x.ln() - x + LN_SQRT_TAU;
    (q + lgam_stirling_corr(x), sign)
}

/// Below this, `lgam_stirling_corr` subtracts Stirling's formula from `lgam`, which loses
/// `|lgam(x)| eps` (measured: up to ~1e-15 relative to `Gamma`), and above it, until 13, it uses a
/// recurrence, whose steps converge slowly for small `x`
const STIRLING_CORR_RECUR_MIN: f64 = 5.0;

/// The correction `lgam(x) - ((x - 1/2) ln(x) - x + ln(2 pi) / 2)` to Stirling's formula, for
/// `x > 0`
pub(crate) fn lgam_stirling_corr(mut x: f64) -> f64 {
    if x < STIRLING_CORR_RECUR_MIN {
        // where `lgam` doesn't use Stirling's formula
        return lgam(x) - ((x - 0.5) * x.ln() - x + LN_SQRT_TAU);
    }
    // Unlike in xsf, `corr(x) = corr(x + 1) + (x + 1/2) ln(1 + 1/x) - 1` up to `x >= 13`, as
    // `lgam(x) - ...` above loses `|lgam(x)| eps` against `corr(x) ~ 1 / (12 x)`
    let mut s = 0.0;
    while x < LGAM_STIRLING_MIN {
        s += stirling_corr_step(x);
        x += 1.0;
    }
    let p = 1.0 / (x * x);
    s + polevl(p, &GAMMA_A) / x
}

/// Stirling correction without subtracting large logs or recurring up to 13. Below 1/2, shift by
/// one via Γ(x + 1) = x Γ(x). Above 1/2, tools/coeffs/stirling_tables.py interpolates x corr(x) at
/// 28 Chebyshev nodes in u = 3/(x + 1) - 1. Estimated absolute error below 2e-19 before rounding,
/// relative error below 0.4 ε on [1/2, 13] for the coefficients as rounded, excluding evaluation
/// error.
pub(crate) fn lgam_stirling_corr_fit(x: f64) -> f64 {
    // Unlike in xsf, use a Chebyshev fit for the Stirling correction below 13.
    #[rustfmt::skip]
    const ODD: [f64; 14] = [
        -1.6444496868135806e-11, 4.0403914320209914e-11,
        -1.7956104913668317e-10, -1.6357788472475186e-10,
        -1.623978251622297e-9, -7.234840675896052e-9,
        -3.6684109461368514e-8, -1.8908123910272693e-7,
        -0.0000010072396530312733, -0.0000055965135029252825,
        -0.00003323833086378632, -0.00021232647474679327,
        -0.001212645637187424, -0.001845015097358862,
    ];
    #[rustfmt::skip]
    const EVEN: [f64; 14] = [
        -3.4987472717891876e-11, 8.49125547285368e-11,
        -3.8331964001040797e-10, -3.666235462995495e-10,
        -3.575603682568136e-9, -1.6194702805477995e-8,
        -8.290932764596732e-8, -4.330449015483662e-7,
        -0.000002364939713643206, -0.00001357389801364021,
        -0.00008216439665108448, -0.0005454907333061683,
        -0.002013992421906762, 0.0826813919108186,
    ];
    if x < 0.5 {
        let l = ln_dd_series::<1>((Dd::ONE + x).div_corrected(Dd::new(x)));
        (l * (Dd::new(x) + 0.5) - 1.0 + lgam_stirling_corr_fit(x + 1.0)).hi
    } else if x < LGAM_STIRLING_MIN {
        let u = 3.0 / (x + 1.0) - 1.0;
        (polevl(u * u, &EVEN) + u * polevl(u * u, &ODD)) / x
    } else {
        lgam_stirling_corr(x)
    }
}

// Log Gamma difference by four-point Gauss-Legendre on [x, x + d], for a short step.
pub(crate) fn lgam_ratio_integrate(x: f64, d: f64) -> f64 {
    const OUTER_NODE: f64 = 0.861_136_311_594_052_6 / 2.0;
    const INNER_NODE: f64 = 0.339_981_043_584_856_26 / 2.0;
    const OUTER_WEIGHT: f64 = 0.347_854_845_137_453_85 / 2.0;
    const INNER_WEIGHT: f64 = 0.652_145_154_862_546_1 / 2.0;
    let m = x + 0.5 * d;
    d * (OUTER_WEIGHT * (psi(m - d * OUTER_NODE) + psi(m + d * OUTER_NODE))
        + INNER_WEIGHT * (psi(m - d * INNER_NODE) + psi(m + d * INNER_NODE)))
}

/// `(x + 1/2) ln(1 + 1/x) - 1 = sum_(j >= 1) u^(2j) / (2j + 1)`, with `u = 1 / (2x + 1)`, the
/// series of `atanh(u) / u - 1`, without the cancellation
fn stirling_corr_step(x: f64) -> f64 {
    let u2 = (2.0 * x + 1.0).powi(-2);
    let (mut t, mut k, mut s) = (u2, 3.0, 0.0);
    loop {
        let term = t / k;
        s += term;
        if term <= f64::EPSILON * s {
            return s;
        }
        t *= u2;
        k += 2.0;
    }
}

/// Natural logarithm of Gamma function
///
/// Returns the base e (2.718...) logarithm of the absolute
/// value of the Gamma function of the argument.
///
/// For arguments greater than 13, the logarithm of the Gamma
/// function is approximated by the logarithmic version of
/// Stirling's formula using a polynomial approximation of
/// degree 4. Arguments between -33 and +33 are reduced by
/// recurrence to the interval \[2,3\] of a rational approximation.
/// The cosecant reflection formula is employed for arguments
/// less than -33.
///
/// Arguments whose result overflows return INFINITY.
///
/// ACCURACY:
///
/// ```text
/// arithmetic      domain        # trials     peak         rms
///    IEEE    0, 3                 28000     4.2e-16     7.7e-17
///    IEEE    2.718, 2.556e305     40000     3.4e-16     6.8e-17
/// ```
///
/// The error criterion was relative when the function magnitude
/// was greater than one but absolute when it was less than one.
///
/// The following test used the relative error criterion, though
/// at certain points the relative error could be much higher than
/// indicated.
///
/// ```text
///    IEEE    -200, -4             10000     7.7e-16     1.3e-16
/// ```
#[inline]
pub(crate) fn lgam(x: f64) -> f64 {
    lgam_sgn(x).0
}

/// Sign of the Gamma function
pub(crate) fn gammasgn(x: f64) -> f64 {
    if x.is_nan() {
        x
    } else if x > 0.0 {
        1.0
    } else if x == 0.0 {
        1.0_f64.copysign(x)
    } else if x.is_infinite() {
        // x > 0 case handled, so x must be negative infinity.
        f64::NAN
    } else if x - x.floor() == 0.0 {
        f64::NAN
    } else {
        // sign of gamma for x in (-n, -n+1) for positive integer n is (-1)^n.
        neg_one_pow(x.floor() as i64)
    }
}

#[cfg(test)]
mod tests {
    /// Unlike in xsf, the sign is also correct for `x < -2^31`
    #[test]
    fn test_lgam_sgn_large_negative() {
        // floor(x) = -2^31 - 1 is odd, so Γ(x) < 0, and floor(x) = -2^31 - 2 is even
        assert_eq!(super::lgam_sgn(-2_147_483_648.5).1, -1);
        assert_eq!(super::lgam_sgn(-2_147_483_649.5).1, 1);
    }

    /// Unlike in xsf, without the cancellation of `lgam(x) - ...` for `5 <= x < 13` (Arb)
    #[test]
    fn test_lgam_stirling_corr() {
        for (x, expected) in [
            (5.0, 0.016_644_691_189_821_193),
            (7.3, 0.011_408_422_368_027_265),
            (11.889_677_178_871_672, 0.007_007_231_720_446_712),
            (12.999_999_999_999_998, 0.006_408_994_188_004_208),
        ] {
            let actual = super::lgam_stirling_corr(x);
            assert!((actual / expected - 1.0).abs() < 4e-16, "{x}: {actual:e} != {expected:e}");
        }
    }
}
