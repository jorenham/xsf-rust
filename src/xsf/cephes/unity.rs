//! Translated into pure Rust from `xsf/cephes/unity.h` (scipy/xsf@e58388a).
//!
//! Relative error approximations for function arguments near
//! unity.
//!
//!    lgam1p(x) = lgam(1+x)
//!
//! Scipy changes:
//! - 06-10-2016: added lgam1p
//!
//! The other functions in `unity.h` are translated in `xsf/log.rs` (`log1pmx`) and `xsf/trig.rs`
//! (`cosm1`), or replaced by `f64::ln_1p` and `f64::exp_m1` from the Rust standard library.

use core::array;
use std::sync::LazyLock;

use crate::consts::{EGAMMA, LN_EPSILON};
use crate::xsf::cephes::consts::MACHEP;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, dd};
use crate::xsf::cephes::{lgam, zeta};

// cephes/const.h
const MAXITER: u32 = 500;

/// Integer Hurwitz zeta values `zeta(k, 1)` starting at `k = 2`.
// Unlike in xsf, reuse the integer Hurwitz zeta evaluations across calls.
pub(crate) static ZETA: LazyLock<[f64; 56]> =
    LazyLock::new(|| array::from_fn(|i| zeta(f64::from(i as u32 + 2), 1.0)));

/// Compute lgam(x + 1) around x = 0 using its Taylor series.
fn lgam1p_taylor(x: f64) -> f64 {
    if x == 0.0 {
        return 0.0;
    }
    let zetas = &*ZETA;
    let mut res = -EGAMMA * x;
    let mut xfac = -x;
    for n in 2..MAXITER {
        xfac *= -x;
        let n_f = f64::from(n);
        let z = zetas
            .get((n - 2) as usize)
            .copied()
            .unwrap_or_else(|| zeta(n_f, 1.0));
        let coeff = z * xfac / n_f;
        res += coeff;
        if coeff.abs() <= MACHEP * res.abs() {
            break;
        }
    }

    res
}

/// Extended-precision `lgam1p_taylor` for `0 <= x <= 0.5`.
pub(crate) fn lgam1p_taylor_dd(x: f64) -> Dd {
    // Unlike in xsf, use Horner's rule in -x with γ and ζ(k)/k in double-double through k = 10. The
    // first f64 term is below 2^-14. Stop when x^(k-1) falls below eps^1.5 or at the end of ZETA,
    // where the first omitted term (k = 58) is below 2^-63.
    const COEFFS: [Dd; 10] = [
        dd(EGAMMA, -4.942_915_152_430_645e-18),
        dd(0.822_467_033_424_113_2, 1.520_336_175_199_238e-17),
        dd(0.400_685_634_386_531_43, -2.250_747_042_487_504e-18),
        dd(0.270_580_808_427_784_54, 1.187_128_010_713_841_2e-17),
        dd(0.207_385_551_028_673_98, 4.099_767_328_621_813e-18),
        dd(0.169_557_176_997_408_2, 2.239_385_133_016_723_8e-18),
        dd(0.144_049_896_768_846_1, 9.623_140_085_232_555e-18),
        dd(0.125_509_669_524_743_04, -2.521_468_538_467_230_5e-18),
        dd(0.111_334_265_869_564_69, 4.643_990_572_582_924e-18),
        dd(0.100_099_457_512_781_8, 2.610_240_485_958_328_3e-18),
    ];
    let tail = ZETA
        .iter()
        .take((1.5 * LN_EPSILON / x.ln()) as usize)
        .enumerate()
        .skip(COEFFS.len() - 1)
        .rev()
        .fold(0.0, |s, (i, z)| z / (i + 2) as f64 - x * s);
    -x * COEFFS.iter().rev().fold(Dd::new(tail), |s, &c| c - x * s)
}

/// Compute lgam(x + 1).
///
/// see `scipy.special._ufuncs._lgam1p`
#[doc(hidden)]
#[must_use]
#[inline]
pub fn lgam1p(x: f64) -> f64 {
    if x.abs() <= 0.5 {
        lgam1p_taylor(x)
    } else if (x - 1.0).abs() < 0.5 {
        x.ln() + lgam1p_taylor(x - 1.0)
    } else {
        lgam(x + 1.0)
    }
}
