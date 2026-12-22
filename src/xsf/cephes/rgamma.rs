//! Translated into pure Rust from `xsf/cephes/rgamma.h` (scipy/xsf@d37e4ee).
//!
//! Cephes Math Library Release 2.0:  April, 1987,
//! Copyright 1985, 1987 by Stephen L. Moshier.

use crate::utils::is_neg_int;
use crate::xsf::cephes::chbevl::chbevl;
use crate::xsf::cephes::consts::MAXGAM;
use crate::xsf::cephes::dd_real::{
    DoubleDouble as Dd, INV_FACT, dd, quick_two_sum, two_prod, two_prod_split,
};
use crate::xsf::cephes::gamma;
use crate::xsf::cephes::polevl::polevl;
use crate::xsf::loggamma::STIRLING_COEFFS;
use crate::xsf::phase::sinpi_with;
use crate::xsf::specfun::gamma2_poly;

/* Chebyshev coefficients for reciprocal Gamma function
 * in interval 0 to 1.  Function is 1/(x Gamma(x)) - 1
 */
const RGAMMA_R: [f64; 16] = [
    3.131_734_582_312_3e-17,
    -6.707_186_064_779_08e-16,
    2.200_390_781_722_595_4e-15,
    2.476_916_303_482_541_4e-13,
    -6.600_741_004_112_952e-12,
    5.138_501_863_242_27e-11,
    1.089_653_864_544_186_7e-9,
    -3.339_646_306_868_369_4e-8,
    2.689_759_964_405_954_6e-7,
    2.960_011_775_188_017e-6,
    -8.048_141_249_784_711e-5,
    4.166_091_387_096_889e-4,
    5.065_798_640_286_087e-3,
    -6.419_254_361_091_582e-2,
    -4.985_587_286_840_036e-3,
    0.127_546_015_610_523_95,
];

/// From here on, `1/Gamma(x) < 2^-1075` rounds to zero (`ln Gamma(178.47) ≈ 1075 ln 2`)
const MAX_RGAMMA: f64 = 178.5;

/// Reciprocal Gamma function
///
/// Returns one divided by the Gamma function of the argument.
///
/// The function is approximated by a Chebyshev expansion in
/// the interval \[0,1\].  Range reduction is by recurrence
/// for arguments between -4 and +4.  Outside this range,
/// 1 / Gamma(x) is returned.  (The original Cephes version
/// used the recurrence between -34.034 and +34.84425627277176174,
/// and the cosecant reflection formula below -34.034.)
///
/// The reciprocal Gamma function has no singularities,
/// but overflow and underflow may occur for large arguments.
/// These conditions return either INFINITY or 0 with
/// appropriate sign.
///
/// ACCURACY:
///
/// ```text
///                      Relative error:
/// arithmetic   domain     # trials      peak         rms
///    IEEE     -30,+30      30000       9.7e-16     2.1e-16
/// ```
///
/// For arguments less than -34.034 the peak error is 6.9e-16
/// (IEEE, -170,-34.034, 10000 trials), excepting overflow or underflow.
pub(crate) fn rgamma(x: f64) -> f64 {
    rgamma_impl::<false>(x)
}

/// Reciprocal Gamma, with `COMPENSATE` selecting the compensated path for standalone values.
fn rgamma_impl<const COMPENSATE: bool>(x: f64) -> f64 {
    if x.abs() < f64::MIN_POSITIVE {
        // 1/Gamma(x) = x + gamma x^2 + ... rounds to x (DLMF 5.7.1), with the sign of zero.
        return x;
    }

    // Unlike in xsf, compensate standalone values. Keep the Cephes rounding for products that
    // cancel in hyp2f1 and Struve H and for the last unit interval used by subnormal reduction.
    if COMPENSATE && x.abs() <= 13.0 {
        return rgamma_compensated(x);
    }

    // Unlike in xsf, skip the pole and underflow checks together for positive arguments.
    if x < 0.0 {
        if is_neg_int(x) {
            // Gamma poles.
            return 0.0;
        }
        if -178.0 < x && x < -170.0 {
            // Gamma(x) underflows here, so use 1/Gamma(x) = x/Gamma(x + 1).
            return x * rgamma_impl::<COMPENSATE>(x + 1.0);
        }
    }

    if COMPENSATE && (-170.0..=MAXGAM - 1.0).contains(&x) {
        // Unlike in xsf, form the reciprocal directly from the scaled Stirling factors.
        return rgamma_stirling(x);
    }

    if x.abs() > 4.0 {
        return 1.0 / gamma(x);
    }

    let mut z = 1.0;
    let mut w = x;

    while w > 1.0 {
        /* Downward recurrence */
        w -= 1.0;
        z *= w;
    }
    while w < 0.0 {
        /* Upward recurrence */
        z /= w;
        w += 1.0;
    }
    if w == 0.0 {
        /* Nonpositive integer */
        return 0.0;
    }
    if w == 1.0 {
        /* Other integer */
        return 1.0 / z;
    }

    w * (1.0 + chbevl(4.0 * w - 2.0, &RGAMMA_R)) / z
}

/// Unlike in xsf, reduce to the series for 1/Γ(1 + d) with |d| <= 1/2 and carry the product
/// residuals through the shifts (DLMF 5.5.1).
fn rgamma_compensated(x: f64) -> f64 {
    let n = x.round();
    if x == n && n < 0.0 {
        return 0.0;
    }
    let c = Dd::new(gamma2_poly(x - n, None));
    if n == 1.0 {
        return c.hi;
    }

    // The first factor and the unit steps toward the reduced argument are exact.
    let (mut t, step) = if n <= 0.0 { (x, 1.0) } else { (x - 1.0, -1.0) };
    let product = (1..(n - 1.0).abs() as i32).fold(Dd::new(t), |p, _| {
        t += step;
        let (hi, err) = two_prod_split(p.hi, t);
        dd(hi, p.lo * t + err)
    });
    if n <= 0.0 {
        (product * c).hi
    } else {
        c.div_corrected(product).hi
    }
}

/// Stirling for q = |x| > 13, where the first omitted log term is below 1e-19 (DLMF 5.11.1).
pub(super) fn rgamma_stirling(x: f64) -> f64 {
    // Unlike in xsf, evaluate the reflection sine with reduced sinc and cosine series. Only sinc
    // keeps `r.lo`, through its final multiplication. On |r| <= π/4 the omitted cosine term
    // r^20/20! is below 4e-21.
    let sin = (x < 0.0).then(|| {
        sinpi_with(x, |r, odd| {
            let s = -r.hi * r.hi;
            let z = (1..=9)
                .rev()
                .fold(0.0, |a, k| a * s + INV_FACT[2 * k + odd as usize].hi);
            let (hi, lo) = quick_two_sum(1.0, s * z);
            dd(hi, lo)
        })
    });

    // Split q^(q - 1/2) into (q/4)^(q - 1/2) and exp(q ln 4)/2 to avoid overflow. Reflection
    // multiplies Γ(q) by q sin(πx)/π (DLMF 5.5.3).
    let q = x.abs();
    let r = q.recip();
    let tail = r * polevl(r * r, &STIRLING_COEFFS);
    let scale = Dd::LN_2.mul_pwr2(2.0) - 1.0;
    let (a, b) = two_prod_split(scale.hi, -x);
    let offset = if x < 0.0 {
        -Dd::LN_SQRT_TAU
    } else {
        Dd::LN_2 - Dd::LN_SQRT_TAU
    };
    // |a| > 5 dominates both corrections. Only their sum needs the product residual.
    let (h, e) = quick_two_sum(a, offset.hi);
    let (h, f) = quick_two_sum(h, tail.copysign(-x));
    let correction = (b - scale.lo * x) + offset.lo + e + f;
    let p = (0.25 * q).powf((q - 0.5).copysign(-x));
    let (v, err) = two_prod(p, h.exp());
    let lo = err + v * correction;
    if let Some(sin) = sin {
        (dd(v, lo) * (sin * Dd::new(q))).hi
    } else {
        v + lo
    }
}

/// Unlike in xsf, preserve subnormal reciprocals past Gamma overflow. Products that rely on zero to
/// trigger a fallback use `rgamma` directly.
pub(crate) fn rgamma_with_subnormals(x: f64) -> f64 {
    if x >= MAX_RGAMMA {
        0.0
    } else if x > MAXGAM {
        // Reduce x by DLMF 5.5.1. Divide once to avoid repeatedly rounding subnormal results.
        let mut w = x;
        let mut z = 1.0;
        while w > MAXGAM {
            w -= 1.0;
            z *= w;
        }
        rgamma(w) / z
    } else {
        rgamma_impl::<true>(x)
    }
}

/// `h^(v+k) / Gamma(g) / exp(scale)`, unless it over- or underflows
///
/// Unlike in xsf, this is used instead of `exp(-lgam(g) + (v+k) ln(h) - scale)`, whose relative
/// error is about `eps` times the (often large) exponent. Splitting off `h^k` avoids rounding
/// `v + k`.
pub(crate) fn pow_rgamma(h: f64, v: f64, k: i32, g: f64, scale: f64) -> Option<f64> {
    let p = h.powf(v / 2.0) * (-scale / 2.0).exp();
    let t = p * rgamma(g) * h.powi(k) * p;
    (p.is_normal() && t.is_normal()).then_some(t)
}
