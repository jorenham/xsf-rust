//! Translated into pure Rust from `xsf/cephes/gamma.h` (scipy/xsf@7fe05ab).
//!
//! From the Cephes Math Library Release 2.2 (July, 1992), Copyright 1984, 1987, 1989, 1992 by
//! Stephen L. Moshier.
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.
//!
//! Unlike in xsf, the parity of `floor(|x|)` is determined with an `i64` instead of an `int`, which
//! overflows (UB) for `|x| > 2^31`.

use crate::utils::{EGAMMA, LN_PI, LN_SQRT_TAU, SQRT_TAU, neg_one_pow};
use crate::xsf::cephes::consts::MAXGAM;
use crate::xsf::cephes::dd_real::{LOG2, frexp_f64};
use crate::xsf::cephes::polevl::{p1evl, polevl};
use crate::xsf::cephes::psi;
use crate::xsf::loggamma::{LOGGAMMA_TAYLOR_RADIUS, loggamma_taylor};
use crate::xsf::trig::cephes_sinpi;

use core::f64::consts::{FRAC_1_SQRT_2, PI};

// cephes/gamma.h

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
    if x >= MAXGAM {
        return f64::INFINITY;
    }
    let mut w = 1.0 / x;
    w = 1.0 + w * polevl(w, &GAMMA_STIR);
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

/// Gamma function
///
/// Returns Gamma function of the argument.  The result is
/// correctly signed.
///
/// Arguments |x| <= 34 are reduced by recurrence and the function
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

    if q > 33.0 {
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
            z = PI / (z * stirf(q));
        } else {
            z = stirf(x);
        }
        return f64::from(sgngam) * z;
    }

    let mut z = 1.0;
    while x >= 3.0 {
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

const MAXLGM: f64 = 2.556_348e305;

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
        return (f64::from(sign) * f64::INFINITY, sign);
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

/// Stirling's log Gamma difference for x and x + m, with the latter split into (y, dy).
/// Both endpoints must be at least `LGAM_STIRLING_MIN`.
pub(super) fn lgam_stirling_ratio(x: f64, m: f64, y: f64, dy: f64) -> f64 {
    // Split ln(2) so that multiplying the high part by the binary exponent is exact.
    const LN_2_HI: f64 = f64::from_bits(LOG2.hi.to_bits() & !0xffff_ffff);
    const LN_2_LO: f64 = (LOG2.hi - LN_2_HI) + LOG2.lo;
    let (z, k) = frexp_f64(y);
    let (z, k) = if z < FRAC_1_SQRT_2 {
        (2.0 * z, k - 1)
    } else {
        (z, k)
    };
    let k = f64::from(k);
    let ln_y_lo = z.ln() + (k * LN_2_LO + dy / y);

    let r = m / x;
    let dr = (-r).mul_add(x, m);
    let h = x - 0.5;
    let corr = lgam_stirling_corr(y) - lgam_stirling_corr(x);
    // Fuse the subtraction of m and correct the rounding of r in ln(1 + r).
    let rest = h.mul_add(r.ln_1p(), -m) + (corr + h * (dr / y));
    m.mul_add(k * LN_2_HI, m.mul_add(ln_y_lo, rest))
}

/// Log Gamma difference by four-point Gauss-Legendre on [x, x + d], for a short step.
pub(crate) fn lgam_ratio_integrate(x: f64, d: f64) -> f64 {
    let m = x + 0.5 * d;
    lgam_integrate(d, |t| psi(m - d * t) + psi(m + d * t))
}

pub(super) fn lgam_integrate<T>(d: f64, pair: impl Fn(f64) -> T) -> T
where
    T: core::ops::Add<Output = T>,
    f64: core::ops::Mul<T, Output = T>,
{
    const OUTER_NODE: f64 = 0.861_136_311_594_052_6 / 2.0;
    const INNER_NODE: f64 = 0.339_981_043_584_856_26 / 2.0;
    const OUTER_WEIGHT: f64 = 0.347_854_845_137_453_85 / 2.0;
    const INNER_WEIGHT: f64 = 0.652_145_154_862_546_1 / 2.0;
    d * (OUTER_WEIGHT * pair(OUTER_NODE) + INNER_WEIGHT * pair(INNER_NODE))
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
/// Arguments greater than MAXLGM return INFINITY and an error
/// message.  MAXLGM = 2.556348e305 for IEEE arithmetic.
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
        return x;
    }
    if x > 0.0 {
        return 1.0;
    }
    if x == 0.0 {
        return 1.0_f64.copysign(x);
    }
    if x.is_infinite() {
        // x > 0 case handled, so x must be negative infinity.
        return f64::NAN;
    }
    let fx = x.floor();
    if x - fx == 0.0 {
        return f64::NAN;
    }
    // sign of gamma for x in (-n, -n+1) for positive integer n is (-1)^n.
    neg_one_pow(fx as i64)
}

#[cfg(test)]
mod tests {
    /// Unlike in xsf, the sign is also correct for `x < -2^31`
    #[test]
    fn test_lgam_sgn_large_negative() {
        // floor(x) = -2^31 - 1 is odd, so Gamma(x) < 0, and floor(x) = -2^31 - 2 is even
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
