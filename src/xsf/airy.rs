mod integrals;

use core::array;
use core::f64::consts::{PI, SQRT_2};

use num_complex::Complex64;

use crate::consts::SQRT_3;
use crate::utils::{mul_exp, pow2};
use crate::xsf::amos::{self, ierr_to_sferr, set_error_and_nan};
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::{self, TWO_THIRDS};
use crate::xsf::phase::ReducedPhase;

const AIRY_REAL_UNSCALING_START: f64 = 103.892;
const AIRY_REAL_UNDERFLOW_BOUND: f64 = 108.0;

pub trait AiryArg: crate::sealed::Sealed + Sized {
    fn airy(self) -> [Self; 4];
    fn airye(self) -> [Self; 4];
}

impl AiryArg for f64 {
    #[inline]
    fn airy(self) -> [Self; 4] {
        airy_f64(self)
    }

    #[inline]
    fn airye(self) -> [Self; 4] {
        airye_f64(self)
    }
}

impl AiryArg for Complex64 {
    #[inline]
    fn airy(self) -> [Self; 4] {
        let z = C64::from(self);
        if z.re < AIRY_REAL_UNSCALING_START && is_next_to_real_axis(z) {
            taylor_in_y(z, airy_f64(z.re))
        } else {
            recover_overflow(z, airy_c64(z, 1, None))
        }
        .map(Into::into)
    }

    #[inline]
    fn airye(self) -> [Self; 4] {
        let z = C64::from(self);
        if is_next_to_real_axis(z) {
            // AMOS keeps both parts of `e^ζ Ai(z)`, but not of the sum of rotated terms for Bi.
            let [ai, aip, ..] = airy_c64(z, 2, Some(false));
            // `e^(|Re ζ(x)| - |Re ζ(z)|)`
            let scale = if z.re > 0.0 {
                1.0 + z.im * z.im / (4.0 * z.re.sqrt())
            } else {
                (-2.0 / 3.0 * (z * z.sqrt()).re.abs()).exp()
            };
            let [_, _, bi, bip] = taylor_in_y(z, airye_f64(z.re));
            [ai, aip, bi * scale, bip * scale]
        } else {
            airy_c64(z, 2, None)
        }
        .map(Into::into)
    }
}

/// Whether to use [`taylor_in_y`] (unlike in xsf), as AMOS can lose the small part here
///
/// The nth derivative at `x` is at most about `|x|^(n / 2) (|w| + |w'| / sqrt(|x|))`, so that the
/// terms after `y^3` are negligible. For `|z| <= 1`, AMOS uses the power series, which keeps both
/// parts.
fn is_next_to_real_axis(z: C64) -> bool {
    z.im != 0.0 && z.re.abs() >= 1.0 && z.im * z.im * z.re.abs() <= f64::EPSILON.sqrt()
}

/// `[ai, aip, bi, bip]` at `x + iy` up to `y^3` from their values at `x`, using `w'' = x w` (DLMF
/// 9.2.1)
fn taylor_in_y(z: C64, [ai, aip, bi, bip]: [f64; 4]) -> [C64; 4] {
    let (x, y, y_sq) = (z.re, z.im, z.im * z.im);
    let (c2, c3) = (1.0 - x * y_sq / 2.0, 1.0 - x * y_sq / 6.0);
    let value = |w: f64, wp: f64| c64(w * c2, y * (wp * c3 - w * (y_sq / 6.0)));
    let slope =
        |w: f64, wp: f64| c64(wp * c2 - w * (y_sq / 2.0), y * (x * w * c3 - wp * (y_sq / 3.0)));
    [value(ai, aip), slope(ai, aip), value(bi, bip), slope(bi, bip)]
}

// Translated from `xsf/airy.h` (scipy/xsf@76d55c4); returns `[ai, aip, bi, bip]`

/// Unlike in xsf, `airy` and `airye` share this implementation (xsf duplicates it), with `kode = 2`
/// for exponential scaling. For speed, `only_bi` limits AMOS to Bi and Bi' (`true`) or Ai and Ai'
/// (`false`), with NaN for the two it skips.
fn airy_c64(z: C64, kode: i32, only_bi: Option<bool>) -> [C64; 4] {
    // as AMOS, with -0 as +0 for real `z`
    let z = c64(z.re, z.im + 0.0);
    // Unlike in xsf, use `airy_f64` and `airye_f64` on the positive real axis from where Bi' nears
    // overflow.
    if z.is_real() && z.re > AIRY_REAL_UNSCALING_START && z.re.is_finite() {
        let real = if kode == 1 { airy_f64 } else { airye_f64 };
        let [ai, aip, bi, bip] = real(z.re);
        return [c64(ai, 0.0), c64(-aip.abs(), -0.0), c64(bi, 0.0), c64(bip, 0.0)];
    }
    // Unlike in xsf, use the real Airy functions on the negative real axis beyond the power
    // series of AMOS (|z| > 1), as their phase is more accurate.
    if z.is_real() && (f64::MIN..-1.0).contains(&z.re) {
        let ([ai, aip, bi, bip], phase) = airy_cephes(z.re);
        let [ai, aip] = if kode == 2 {
            // Unlike in xsf, apply exp(-i 2/3 |x|^(3/2)) directly to real Ai and Ai'.
            let (cos, sin) = if let Some(phase) = phase {
                phase.cos_sin()
            } else {
                let x = -z.re;
                let (s, c) = cephes::zeta_dd(x, x.sqrt()).sin_cos();
                (c, s)
            };
            let scale = c64(cos, -sin);
            [ai * scale, aip * scale]
        } else {
            [ai.into(), aip.into()]
        };
        return [ai, aip, bi.into(), bip.into()];
    }
    let amos = |bi, id, kode| match only_bi {
        Some(wanted) if wanted != bi => C64::NAN,
        _ => amos_airy_or_biry(bi, z, id, kode),
    };
    let zeta = zeta_err(z);
    // whether Ai decays: AMOS evaluates it as √z K(zta) for |ph z| ≤ π/3, and continues K
    // from -zta beyond that
    let decays = zeta.is_some_and(|(zta, _)| z.re > 0.0 && zta.re >= 0.0);
    // Unlike in xsf, use a Taylor expansion where the series for K(1/3, ζ)
    // and K(2/3, ζ) lose digits by cancellation.
    let taylor = zeta.filter(|(zta, _)| decays && z.re >= 1.0 && zta.norm() <= 2.0);
    let (ai, aip) = if let Some((zta, d)) = taylor {
        let (value, derivative) = ai_taylor(z);
        let (ai, aip) = if kode == 2 {
            let scale = zta.exp() * (1.0 + d);
            (value * scale, derivative * scale)
        } else {
            (value, derivative)
        };
        if z.is_real() {
            (c64(ai.re, 0.0), c64(aip.re, -0.0))
        } else {
            (ai, aip)
        }
    } else {
        // Unlike in xsf, unscale a decaying Ai from `airye` below. AMOS loses up to |ζ| ε
        // in e^-ζ and flushes Ai to 0 below ~1e-305.
        let ai_kode = if decays { 2 } else { kode };
        (amos(false, 0, ai_kode), amos(false, 1, ai_kode))
    };
    let bi = amos(true, 0, kode);
    let bip = amos(true, 1, kode);
    let Some((zta, d)) = zeta else {
        let y = z.im;
        if kode == 1 && z.re == 0.0 && y != 0.0 && y.abs() < f64::EPSILON {
            // Unlike in xsf, compute Im w'(iy) = -w'(0) y^3 / 3 (DLMF 9.4.2, 9.4.4) here, as terms
            // of the AMOS series underflow.
            let slope = |wp: C64| c64(wp.re, -wp.re * y * (y * y) / 3.0);
            return [ai, slope(aip), bi, slope(bip)];
        }
        return [ai, aip, bi, bip];
    };
    // Unlike in xsf, correct w and w' for the rounding error d of ζ = zta + d. By DLMF 10.25.1,
    // transporting along d multiplies w by cosh d + r sinh d with r = (w' - w / (2 z)) / (√z w),
    // and w' with r = (z w - w' / z) / (√z w'). These are applied as factors of q = w' / w, as
    // `z w` can overflow. If w' does, q ~ ±√z, as w ~ e^(±ζ) there (+ where Ai decays).
    //
    // A w that AMOS scaled by e^zta is also off by e^d, and e^d (cosh d + r sinh d) is
    // 1 + e^d sinh d (r + 1), where r + 1 adds c = √z to q.
    let s = z.sqrt();
    let q_inf = if decays { s } else { -s };
    // cosh d and sinh d, from the same real functions
    let ((sb, cb), (cha, sha)) = (d.im.sin_cos(), (d.re.cosh(), d.re.sinh()));
    let (ch, sh) = (c64(cha * cb, sha * sb), c64(sha * cb, cha * sb));
    let undo = |w: C64, wp: C64, (a, b, c): (C64, C64, C64)| {
        let q = Some(wp / w)
            .filter(|q| q.is_finite() && *q != C64::ZERO)
            .unwrap_or(q_inf);
        (w * (a + b * (q - 0.5 / z + c) / s), wp * (a + b * (z / q - 1.0 / z + c) / s))
    };
    let transport = (ch, sh, C64::ZERO);
    let (bi, bip) = undo(bi, bip, transport);
    // (a decaying Ai is its `airye` here, which varies slowly)
    let (ai, aip) = match (decays, kode) {
        (true, _) => (ai, aip),
        (false, 2) => undo(ai, aip, (C64::ONE, d.exp() * sh, s)),
        _ => undo(ai, aip, transport),
    };
    if kode == 2 {
        // Unlike in xsf, correct the scaling of Bi by AMOS, which is off by
        // e^-(|Re ζ| - |Re zta|), where Re ζ can be just across 0 from Re zta.
        let (a, e) = (zta.re.abs(), d.re * zta.re.signum());
        let fb = (-if e < -a { -2.0 * a - e } else { e }).exp();
        return [ai, aip, bi * fb, bip * fb];
    }
    if !decays || taylor.is_some() {
        return [ai, aip, bi, bip];
    }
    // Ai is unscaled from its `airye` by e^-ζ = e^-zta e^-d.
    let (fa, ez) = (ai_unscaling_factor(zta, d), (-zta.re).exp());
    // by component if `e^-zta.re` underflows, as `w fa e^-zta.re` may not
    let unscale = |w: C64| {
        let w = w * fa;
        if ez.is_normal() {
            w * ez
        } else {
            c64(mul_exp(w.re, -zta.re), mul_exp(w.im, -zta.re))
        }
    };
    [unscale(ai), unscale(aip), bi, bip]
}

/// e^-ζ e^(Re zta) for ζ = zta + d (with 0 - d, as -d would flip the sign of Im Ai' = 0 for real z)
fn ai_unscaling_factor(zta: C64, d: C64) -> C64 {
    (C64::ZERO - d).exp() * C64::cis(-zta.im)
}

/// `out = airy_c64(z, 1)`, with its NaN outputs replaced by unscaled `airye`. Unlike in xsf, which
/// leaves NaN where AMOS overflows. An output stays NaN if its `airye` is NaN, i.e. where |z| is so
/// large that AMOS has no significant digits of the phase left.
fn recover_overflow(z: C64, out: [C64; 4]) -> [C64; 4] {
    let overflowed = out.iter().any(|w| w.is_nan());
    let Some((zta, d)) = overflowed.then(|| zeta_err(z)).flatten() else {
        return out;
    };
    // For speed, evaluate only one pair. Where Ai decays only Bi can overflow. Elsewhere Bi = ±i Ai
    // by the half-plane of z, up to e^(-2 |Re ζ|), which is negligible at overflow (DLMF 9.2.11).
    let decays = zta.re > 0.0;
    let [ai, aip, bi, bip] = airy_c64(z, 2, Some(decays));
    // e^-ζ for Ai and Ai', and e^|Re ζ| for Bi and Bi', with ζ = zta + d
    let fa = ai_unscaling_factor(zta, d);
    let [ai, aip] = [ai, aip].map(|w| w * fa);
    let [bi, bip] = if decays {
        [bi, bip].map(|w| w * d.re.exp())
    } else {
        [ai, aip].map(|w| w * c64(0.0, z.im.signum()))
    };
    // (where Ai decays, its two are NaN here, and elsewhere -Re zta = |Re zta|)
    let unscaled = [ai, aip, bi, bip].map(|w| w.mul_exp(zta.re.abs()));
    array::from_fn(|i| if out[i].is_nan() { unscaled[i] } else { out[i] })
}

/// Ai and Ai' from the Taylor series at 2, where Ai''(z) = z Ai(z) (DLMF 9.2.1) gives
/// n(n - 1) c_n = 2 c_(n - 2) + c_(n - 3).
fn ai_taylor(z: C64) -> (C64, C64) {
    // Re z ≥ 1 gives |z - 2| ≤ |z|. For |ζ| ≤ 2, |z| < 2.081, and
    // the omitted terms for Ai and Ai' are below 4e-18 in absolute value.
    // The first two coefficients are Ai(2) and Ai'(2), rounded from Arb. The rest use the recurrence above in f64.
    const COEFFS: [f64; 36] = [
        0.034_924_130_423_274_38,
        -0.053_090_384_433_653_63,
        0.034_924_130_423_274_38,
        -0.011_876_106_407_338_813,
        0.001_396_489_701_074_593_9,
        0.000_558_595_880_429_837_6,
        -0.000_302_770_900_172_987_5,
        5.984_955_861_748_259e-5,
        -8.383_199_985_024_528e-7,
        -2.542_663_651_916_976e-6,
        6.463_657_624_497_52e-7,
        -5.385_133_911_214_913_7e-8,
        -9.469_182_780_435_394e-9,
        3.452_968_488_624_703_5e-9,
        -3.999_434_322_693_402e-10,
        -1.220_593_239_612_374_8e-11,
        1.105_450_676_702_509_6e-11,
        -1.560_129_768_608_778_3e-12,
        3.236_301_025_466_159e-14,
        2.319_955_330_353_081_8e-14,
        -3.935_273_021_314_356e-15,
        1.875_288_496_707_696e-16,
        3.317_966_939_589_2e-17,
        -7.035_998_660_025_33e-18,
        4.599_423_704_031_768e-19,
        3.184_612_012_640_224e-20,
        -9.409_406_029_567_656e-21,
        7.459_182_487_976_941e-22,
        1.723_188_897_786_630_7e-23,
        -9.750_701_394_054_517e-24,
        8.969_908_353_487_663e-25,
        -2.440_337_430_368_524_5e-27,
        -8.020_886_817_900_186e-27,
        8.448_012_883_409_369e-28,
        -1.647_246_975_594_376e-29,
        -5.320_406_925_393_54e-30,
    ];

    let h = z - 2.0;
    COEFFS
        .iter()
        .rfold((C64::ZERO, C64::ZERO), |(ai, aip), &coefficient| {
            let derivative = aip * h + ai;
            (ai * h + coefficient, derivative)
        })
}

/// AMOS' `zta = 2/3 z sqrt(z)` in double, and `zeta - zta` for the exact `zeta = 2/3 z^(3/2)`
///
/// This is `None` where AMOS doesn't evaluate Ai and Bi as functions of `zta`, i.e. for
/// `|z| <= 1`.
fn zeta_err(z: C64) -> Option<(C64, C64)> {
    if z.norm() <= 1.0 {
        return None;
    }
    let s = z.sqrt();
    // (for real z < 0, AMOS also drops the sign of Re zta = -0)
    let zta = z * s * (2.0 / 3.0);
    let dd = Dd::new;
    let (zr, zi, sr, si) = (dd(z.re), dd(z.im), dd(s.re), dd(s.im));
    // sqrt(z) = s + (z - s^2) / (2 s)
    let e = c64((zr - sr * sr + si * si).hi, (zi - sr * si * 2.0).hi) / (2.0 * s);
    let ze = z * e;
    let zeta_re = (zr * sr - zi * si + ze.re) * TWO_THIRDS;
    let zeta_im = (zr * si + zi * sr + ze.im) * TWO_THIRDS;
    Some((zta, c64((zeta_re - zta.re).hi, (zeta_im - zta.im).hi)))
}

/// `amos::airy` (Ai) or, for `bi`, `amos::biry` (Bi), or their derivative for `id = 1`, with its
/// error reported and NaN where it fails
fn amos_airy_or_biry(bi: bool, z: C64, id: i32, kode: i32) -> C64 {
    let (mut nz, mut ierr) = (0, 0);
    let mut out = if bi {
        amos::biry(z, id, kode, &mut ierr)
    } else {
        amos::airy(z, id, kode, &mut nz, &mut ierr)
    };
    set_error_and_nan(ierr_to_sferr(nz, ierr), &mut out);
    out
}

fn airye_f64(z: f64) -> [f64; 4] {
    // Unlike in xsf, Cephes is used for z >= 0: it is faster than AMOS, whose series cancel for
    // Ai and Ai' at z < 2.09, and it has no upper limit.
    if z >= 0.0 {
        cephes::airye(z)
    } else if z < -1.0 {
        // Unlike in xsf, Bi and Bi' are those of `airy` beyond the power series of AMOS (z < -1),
        // as their scaling e^-|Re ζ| is 1 for z < 0.
        let [_, _, bi, bip] = airy_f64(z);
        [f64::NAN, f64::NAN, bi, bip]
    } else {
        // exponentially scaled
        let bi = |id| amos_airy_or_biry(true, c64(z, 0.0), id, 2).re;
        [f64::NAN, f64::NAN, bi(0), bi(1)]
    }
}

// Translated into pure Rust from `xsf/cpu/airy.h` (scipy/xsf@313be90).
fn airy_f64(x: f64) -> [f64; 4] {
    // Unlike in xsf, Cephes is used instead of AMOS for x > 10, as
    // its double-double zeta makes it more accurate.
    if x > AIRY_REAL_UNSCALING_START && x < AIRY_REAL_UNDERFLOW_BOUND {
        // Unlike in xsf (scipy/xsf#614), `airye` is unscaled here, as Cephes returns
        // (0, 0, inf, inf) for x > 103.892, while Bi(x) only overflows at x = 104.44 and Ai(x)
        // underflows at x = 107.47.
        let [ai, aip, bi, bip] = airye_f64(x);
        let zeta = cephes::zeta_dd(x, x.sqrt());
        // e^(±ζ.lo) = 1 ± ζ.lo
        let (ai, aip) = (ai * (1.0 - zeta.lo), aip * (1.0 - zeta.lo));
        let (bi, bip) = (bi * (1.0 + zeta.lo), bip * (1.0 + zeta.lo));
        [
            mul_exp(ai, -zeta.hi),
            mul_exp(aip, -zeta.hi),
            mul_exp(bi, zeta.hi),
            mul_exp(bip, zeta.hi),
        ]
    } else {
        airy_cephes(x).0
    }
}

fn airy_cephes(x: f64) -> ([f64; 4], Option<ReducedPhase>) {
    // Unlike in xsf, reduce the phase exactly for a large negative x, with Cephes where that
    // declines. xsf uses AMOS for x < -2^34.
    if x < cephes::AIRY_WIDE_NEGATIVE
        && let Some((values, phase)) = cephes::airy_wide_negative(-x)
    {
        (values, Some(phase))
    } else {
        let (_, ai, aip, bi, bip) = cephes::airy(x);
        ([ai, aip, bi, bip], None)
    }
}

/// Airy functions and derivatives
///
/// This corresponds to [`scipy.special.airy`][airy] in SciPy.
///
/// [airy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.airy.html
///
/// # Definition
///
/// $$
/// \frac{\dd^2 w}{\dd z^2} = z w
/// $$
///
/// where $\Ai(z)$ and $\Bi(z)$ are the linearly independent standard solutions of Airy's
/// differential equation [^DLMF], determined by their initial values at $z = 0$ [^DLMF-init]:
///
/// $$
/// \Ai(0) = \frac{1}{3^{2/3} \Gamma(2/3)}, \quad
/// \Ai\'(0) = -\frac{1}{3^{1/3} \Gamma(1/3)}, \quad
/// \Bi(0) = \frac{1}{3^{1/6} \Gamma(2/3)}, \quad
/// \Bi\'(0) = \frac{3^{1/6}}{\Gamma(1/3)}
/// $$
///
/// # Arguments
///
/// - `z: T`, where `T` is either
///   - [`f64`], or
///   - [`Complex<f64>`](num_complex::Complex).
///
/// # Returns
/// - $\Ai(z)$
/// - $\Ai\'(z)$
/// - $\Bi(z)$
/// - $\Bi\'(z)$
///
/// # See also
/// - [`airy_scaled`]: exponentially scaled Airy functions and derivatives
/// - [`airy_integrals`]: integrals of $\Ai(\pm t)$ and $\Bi(\pm t)$
/// - [`airy_ai_zeros`]: zeros and values of $\Ai$ and $\Ai\'$
/// - [`airy_bi_zeros`]: zeros and values of $\Bi$ and $\Bi\'$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/9.2.E1> and
///   <https://dlmf.nist.gov/9.2.E2>.
/// [^DLMF-init]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/9.2.ii>.
#[inline]
pub fn airy<T: AiryArg>(z: T) -> [T; 4] {
    z.airy()
}

/// Exponentially scaled Airy functions and derivatives
///
/// This corresponds to [`scipy.special.airye`][airye] in SciPy.
///
/// [airye]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.airye.html
///
/// # Definition
///
/// $$
/// e^{\zeta} \Ai(z), \quad e^{\zeta} \Ai\'(z), \quad
/// e^{-\abs{\Re(\zeta)}} \Bi(z), \quad e^{-\abs{\Re(\zeta)}} \Bi\'(z)
/// $$
///
/// where $\zeta = \frac{2}{3} z^{3/2}$ [^DLMF].
///
/// - For `f64` $z < 0$, the $\Ai$ and $\Ai\'$ entries are `NaN`, and the $\Bi$ and $\Bi\'$ entries
///   equal those of [`airy`].
///
/// # Arguments
/// - `z`: Real ([`f64`]) or complex ([`Complex<f64>`](num_complex::Complex)) argument
///
/// # Returns
/// - $e^{\zeta} \Ai(z)$
/// - $e^{\zeta} \Ai\'(z)$
/// - $e^{-\abs{\Re(\zeta)}} \Bi(z)$
/// - $e^{-\abs{\Re(\zeta)}} \Bi\'(z)$
///
/// # See also
/// - [`airy`]: Airy functions and derivatives
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/9.7.E1> and
///   <https://dlmf.nist.gov/9.7.ii>.
#[doc(alias = "airye")]
#[inline]
pub fn airy_scaled<T: AiryArg>(z: T) -> [T; 4] {
    z.airye()
}

/// Base-2 exponent below which `x^3 <= 2^-54` in `itairy_impl`.
#[expect(
    clippy::cast_possible_wrap,
    reason = "the binary64 mantissa width fits i32"
)]
const ITAIRY_TINY_EXP: i32 = -(f64::MANTISSA_DIGITS.div_ceil(3) as i32);

// Translated from `xsf/cpu/airy.h` (scipy/xsf@fcd7645)
fn itairy_impl(x: f64) -> [f64; 4] {
    // ======================================================
    // Purpose: Compute the integrals of Airy fnctions with
    //          respect to t from 0 and x ( x ≥ 0 )
    // Input  : x   --- Upper limit of the integral
    // Output : APT --- Integration of Ai(t) from 0 and x
    //          BPT --- Integration of Bi(t) from 0 and x
    //          ANT --- Integration of Ai(-t) from 0 and x
    //          BNT --- Integration of Bi(-t) from 0 and x
    // ======================================================

    const A: [f64; 16] = [
        0.569444444444444,
        0.891300154320988,
        0.226624344493027e+01,
        0.798950124766861e+01,
        0.360688546785343e+02,
        0.198670292131169e+03,
        0.129223456582211e+04,
        0.969483869669600e+04,
        0.824184704952483e+05,
        0.783031092490225e+06,
        0.822210493622814e+07,
        0.945557399360556e+08,
        0.118195595640730e+10,
        0.159564653040121e+11,
        0.231369166433050e+12,
        0.358622522796969e+13,
    ];
    let (c1, c2, sr3) = (cephes::C1, cephes::C2, SQRT_3);
    let q0 = 1.0 / 3.0;
    let q1 = 2.0 / 3.0;
    let q2 = SQRT_2;
    let eps = 1e-15;

    let mut apt = 0.0;
    let mut bpt = 0.0;
    let mut ant = 0.0;
    let mut bnt = 0.0;

    if x == 0.0 {
        return [apt, bpt, ant, bnt];
    }
    // Unlike in xsf, keep just the leading terms when x^3 <= 2^-54.
    if x <= pow2(ITAIRY_TINY_EXP) {
        let f = c1 * x;
        let g = c2 * (0.5 * x * x);
        let sum = f + g;
        return [f - g, sr3 * sum, sum, -(sr3 * (g - f))];
    }
    // the power series of int_0^x of f and g (DLMF 9.4.1-9.4.3), whose term ratios are
    // (3k + o0) / (3k + o1) x^3 / (3k (3k + o2)) with the offsets `o`
    let series = |x: f64| {
        let sum = |mut r: f64, o: [f64; 3]| {
            let mut sum = r;
            for k in 1..41 {
                let k = 3.0 * f64::from(k);
                r = r * (k + o[0]) / (k + o[1]) * x / k * x / (k + o[2]) * x;
                sum += r;
                if r.abs() < sum.abs() * eps {
                    break;
                }
            }
            sum
        };
        let (fx, gx) = (sum(x, [-2.0, 1.0, -1.0]), sum(0.5 * x * x, [-1.0, 2.0, 1.0]));
        (c1 * fx - c2 * gx, sr3 * (c1 * fx + c2 * gx))
    };

    let xe = x * x.sqrt() / 1.5;
    if x <= integrals::FIRST_ANCHOR {
        (apt, bpt) = series(x);
        (ant, bnt) = series(-x);
        ant = -ant;
        bnt = -bnt;
    } else if x <= integrals::LAST_ENDPOINT {
        // Unlike in xsf (scipy/xsf#448), use local Airy Taylor series for all four integrals here.
        return integrals::airy_integrals_taylor(x);
    } else {
        let xp6 = 1.0 / (6.0 * PI * xe).sqrt();
        if xp6 == 0.0 {
            // 6 pi xe overflows: the limits as x -> inf (DLMF 9.10.11, 9.7.7, 9.10.12)
            return [q0, f64::INFINITY, q1, 0.0];
        }
        let mut su1 = 1.0;
        let mut su2 = 1.0;
        let mut r = 1.0;
        let xr1 = 1.0 / xe;
        // Unlike in xsf, share the powers of 1/xe between the two nonoscillating expansions.
        for pair in A.as_chunks::<2>().0 {
            r *= xr1;
            let odd = pair[0] * r;
            r *= xr1;
            let even = pair[1] * r;
            su1 = (su1 - odd) + even;
            su2 = (su2 + odd) + even;
        }
        apt = q0 - (-xe).exp() * xp6 * su1;
        bpt = 2.0 * xe.exp() * xp6 * su2;
        if bpt.is_infinite() {
            // exp(xe) may overflow before bpt does
            let g = (0.5 * xe).exp();
            bpt = 2.0 * g * xp6 * su2 * g;
        }
        let mut su3 = 1.0;
        r = 1.0;
        let xr2 = 1.0 / (xe * xe);
        for k in 1..9 {
            r = -r * xr2;
            su3 += A[2 * k - 1] * r;
        }
        let mut su4 = A[0] * xr1;
        r = xr1;
        for k in 1..8 {
            r = -r * xr2;
            su4 += A[2 * k] * r;
        }
        let su5 = su3 + su4;
        let su6 = su3 - su4;
        ant = q1 - q2 * xp6 * (su5 * xe.cos() - su6 * xe.sin());
        bnt = q2 * xp6 * (su5 * xe.sin() + su6 * xe.cos());
    }
    [apt, bpt, ant, bnt]
}

/// Integrals of Airy functions
///
/// This corresponds to [`scipy.special.itairy`][itairy] in SciPy.
///
/// [itairy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.itairy.html
///
/// # Definition
///
/// $$
/// \left[
///   \int_0^x \Ai(t) \dd t, \\;
///   \int_0^x \Bi(t) \dd t, \\;
///   \int_0^x \Ai(-t) \dd t, \\;
///   \int_0^x \Bi(-t) \dd t
/// \right]
/// $$
///
/// for real $x$ [^DLMF].
///
/// - As $x \to +\infty$, the four integrals tend to $\left[\tfrac{1}{3}, +\infty, \tfrac{2}{3},
///   0\right]$ [^DLMF-lim].
///
/// # Arguments
/// - `x`: Upper limit of the integral
///
/// # Returns
/// - $\int_0^x \Ai(t) \dd t$
/// - $\int_0^x \Bi(t) \dd t$
/// - $\int_0^x \Ai(-t) \dd t$
/// - $\int_0^x \Bi(-t) \dd t$
///
/// # See also
/// - [`airy`]: Airy functions and derivatives
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/9.10.i>.
/// [^DLMF-lim]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/9.10.E11>
///   and <https://dlmf.nist.gov/9.10.E12>.
#[doc(alias = "itairy")]
#[must_use]
#[inline]
pub fn airy_integrals(mut x: f64) -> [f64; 4] {
    let x_signbit = x.is_sign_negative();
    if x_signbit {
        x = -x;
    }

    let [mut apt, mut bpt, mut ant, mut bnt] = itairy_impl(x);
    if x_signbit {
        /* negative limit -- switch signs and roles */
        let mut tmp = apt;
        apt = -ant;
        ant = -tmp;

        tmp = bpt;
        bpt = -bnt;
        bnt = -tmp;
    }
    [apt, bpt, ant, bnt]
}

fn airyzo(nt: i32, kf: i32, xa: &mut [f64], xb: &mut [f64], xc: &mut [f64], xd: &mut [f64]) {
    // ========================================================
    // Purpose: Compute the first NT zeros of Airy functions
    //          Ai(x) and Ai'(x), a and a', and the associated
    //          values of Ai(a') and Ai'(a); and the first NT
    //          zeros of Airy functions Bi(x) and Bi'(x), b and
    //          b', and the associated values of Bi(b') and
    //          Bi'(b)
    // Input :  NT    --- Total number of zeros
    //          KF    --- Function code
    //                    KF=1 for Ai(x) and Ai'(x)
    //                    KF=2 for Bi(x) and Bi'(x)
    // Output:  XA(m) --- a, the m-th zero of Ai(x) or
    //                    b, the m-th zero of Bi(x)
    //          XB(m) --- a', the m-th zero of Ai'(x) or
    //                    b', the m-th zero of Bi'(x)
    //          XC(m) --- Ai(a') or Bi(b')
    //          XD(m) --- Ai'(a) or Bi'(b)
    //                    ( m --- Serial number of zeros )
    // Routine called: CEPHES::AIRY for computing Airy functions and
    //                 their derivatives
    // =======================================================

    // NOTE: for `kf` other than 1 or 2 (not reachable from the public API), `rt` stays 0, so
    // `err` is NaN and the Newton loops never terminate (in C++ as well).
    let mut rt = 0.0;
    let mut rt0: f64;
    let mut u = 0.0;
    let mut u1 = 0.0;
    let mut x: f64;
    let (mut ai, mut bi, mut ad, mut bd): (f64, f64, f64, f64);
    let mut err: f64;

    for i in 1..=nt {
        rt0 = 0.0;
        if kf == 1 {
            u = 3.0 * PI * (4.0 * f64::from(i) - 1.0) / 8.0;
            u1 = 1.0 / (u * u);
        } else if kf == 2 {
            if i == 1 {
                rt0 = -1.17371;
            } else {
                u = 3.0 * PI * (4.0 * f64::from(i) - 3.0) / 8.0;
                u1 = 1.0 / (u * u);
            }
        }

        if rt0 == 0.0 {
            // DLMF 9.9.18
            rt0 = -(u * u).powf(1.0 / 3.0)
                * (1.0
                    + u1 * (5.0 / 48.0
                        + u1 * (-5.0 / 36.0
                            + u1 * (77125.0 / 82944.0 + u1 * (-108056875.0 / 6967296.0)))));
        }

        loop {
            x = rt0;
            (_, ai, ad, bi, bd) = cephes::airy(x);

            if kf == 1 {
                rt = rt0 - ai / ad;
            } else if kf == 2 {
                rt = rt0 - bi / bd;
            }

            err = ((rt - rt0) / rt).abs();
            if err <= 1.0e-12 {
                break;
            }
            rt0 = rt;
        }

        xa[(i - 1) as usize] = rt;
        if err > 1.0e-14 {
            (_, _, ad, _, bd) = cephes::airy(rt);
        }

        if kf == 1 {
            xd[(i - 1) as usize] = ad;
        } else if kf == 2 {
            xd[(i - 1) as usize] = bd;
        }
    }

    for i in 1..=nt {
        rt0 = 0.0;

        if kf == 1 {
            if i == 1 {
                rt0 = -1.01879;
            } else {
                u = 3.0 * PI * (4.0 * f64::from(i) - 3.0) / 8.0;
                u1 = 1.0 / (u * u);
            }
        } else if kf == 2 {
            if i == 1 {
                rt0 = -2.29444;
            } else {
                u = 3.0 * PI * (4.0 * f64::from(i) - 1.0) / 8.0;
                u1 = 1.0 / (u * u);
            }
        }

        if rt0 == 0.0 {
            // DLMF 9.9.19
            rt0 = -(u * u).powf(1.0 / 3.0)
                * (1.0
                    + u1 * (-7.0 / 48.0
                        + u1 * (35.0 / 288.0
                            + u1 * (-181223.0 / 207360.0 + u1 * (18683371.0 / 1244160.0)))));
        }

        loop {
            x = rt0;
            (_, ai, ad, bi, bd) = cephes::airy(x);

            if kf == 1 {
                rt = rt0 - ad / (ai * x);
            } else if kf == 2 {
                rt = rt0 - bd / (bi * x);
            }

            err = ((rt - rt0) / rt).abs();
            if err <= 1.0e-12 {
                break;
            }
            rt0 = rt;
        }
        xb[(i - 1) as usize] = rt;

        if err > 1.0e-14 {
            (_, ai, _, bi, _) = cephes::airy(rt);
        }

        if kf == 1 {
            xc[(i - 1) as usize] = ai;
        } else if kf == 2 {
            xc[(i - 1) as usize] = bi;
        }
    }
}

#[inline]
fn airy_zeros<const NT: usize, const KF: i32>() -> [[f64; NT]; 4] {
    let [mut x, mut xp, mut ai_xp, mut aip_x] =
        [[f64::NAN; NT], [f64::NAN; NT], [f64::NAN; NT], [f64::NAN; NT]];
    if NT > 0 {
        airyzo(NT.try_into().unwrap(), KF, &mut x, &mut xp, &mut ai_xp, &mut aip_x);
    }
    [x, xp, ai_xp, aip_x]
}

/// Zeros and values of the Airy function $\Ai$ and its derivative
///
/// This corresponds to [`scipy.special.ai_zeros`][ai_zeros] in SciPy.
///
/// [ai_zeros]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ai_zeros.html
///
/// # Definition
///
/// $$
/// \Ai(a_k) = 0, \qquad \Ai\'(a\'\_k) = 0, \qquad k = 1, \dots, N
/// $$
///
/// where $a_k$ and $a\'\_k$ are the first $N = \text{NT}$ negative real zeros of $\Ai(x)$ and
/// $\Ai\'(x)$, arranged in ascending order of absolute value ($0 > a_1 > a_2 > \dots$ and $0 >
/// a\'\_1 > a\'\_2 > \dots$), returned alongside $\Ai(a\'\_k)$ and $\Ai\'(a_k)$ [^DLMF].
///
/// # Returns
///
/// - Roots $a_k$ such that $\Ai(a_k) = 0$
/// - Roots $a\'\_k$ such that $\Ai\'(a\'\_k) = 0$
/// - Critical values $\Ai(a\'\_k)$, i.e. the values of $\Ai$ where $\Ai\'$ is zero
/// - Slopes $\Ai\'(a_k)$ at roots $a_k$, i.e. the values of $\Ai\'$ where $\Ai$ is zero
///
/// # Panics
/// - if `NT` is greater than [`i32::MAX`]
///
/// # See also
/// - [`airy`]: Airy functions and derivatives
/// - [`airy_bi_zeros`]: zeros and values of $\Bi$ and $\Bi\'$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/9.9.i>.
#[doc(alias = "airyzo", alias = "ai_zeros")]
#[must_use]
#[inline]
pub fn airy_ai_zeros<const NT: usize>() -> [[f64; NT]; 4] {
    airy_zeros::<NT, 1>()
}

/// Zeros and values of the Airy function $\Bi$ and its derivative
///
/// This corresponds to [`scipy.special.bi_zeros`][bi_zeros] in SciPy.
///
/// [bi_zeros]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.bi_zeros.html
///
/// # Definition
///
/// $$
/// \Bi(b_k) = 0, \qquad \Bi\'(b\'\_k) = 0, \qquad k = 1, \dots, N
/// $$
///
/// where $b_k$ and $b\'\_k$ are the first $N = \text{NT}$ negative real zeros of $\Bi(x)$ and
/// $\Bi\'(x)$, arranged in ascending order of absolute value ($0 > b_1 > b_2 > \dots$ and $0 >
/// b\'\_1 > b\'\_2 > \dots$), returned alongside $\Bi(b\'\_k)$ and $\Bi\'(b_k)$ [^DLMF].
///
/// # Returns
///
/// - Roots $b_k$ such that $\Bi(b_k) = 0$
/// - Roots $b\'\_k$ such that $\Bi\'(b\'\_k) = 0$
/// - Critical values $\Bi(b\'\_k)$, i.e. the values of $\Bi$ where $\Bi\'$ is zero
/// - Slopes $\Bi\'(b_k)$ at roots $b_k$, i.e. the values of $\Bi\'$ where $\Bi$ is zero
///
/// # Panics
/// - if `NT` is greater than [`i32::MAX`]
///
/// # See also
/// - [`airy`]: Airy functions and derivatives
/// - [`airy_ai_zeros`]: zeros and values of $\Ai$ and $\Ai\'$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/9.9.i>.
#[doc(alias = "airyzo", alias = "bi_zeros")]
#[must_use]
#[inline]
pub fn airy_bi_zeros<const NT: usize>() -> [[f64; NT]; 4] {
    airy_zeros::<NT, 2>()
}
