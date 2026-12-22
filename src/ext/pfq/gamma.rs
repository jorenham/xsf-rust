//! Stirling double-double log-gamma and scaled Gamma-product helpers for `pFq`.

use super::asymptotic::Alg;
use super::{Dd, Scaled, SeriesReal, ln_dd, ln_gamma};
use crate::ext::exp_rounded;
use crate::xsf::ComplexDd;
use crate::xsf::c64::C64;
use crate::xsf::cephes::dd_real::{dd, frexp_f64};
use crate::xsf::reflection_cos_sin;

/// The `|x|` below which `ln_gamma` is by `lgam`, so that `mul_gammas` shifts `x` to Stirling's
/// formula
const PFQ_GAMMA_MAX: f64 = 13.0;

/// The coefficients `B_2k / (2k (2k - 1))` of Stirling's series (DLMF 5.11.1) in double-double,
/// for `k = 16, ..., 1`
#[rustfmt::skip]
const STIRLING_DD: [Dd; 16] = [
    dd(-15_238_221.539_407_415, -8.767_745_224_906_25e-10),
    dd(691_472.268_851_313, 2.558_529_630_515_8e-11),
    dd(-36_108.771_253_724_99, 5.897_583_353_514_365e-13),
    dd(2_193.103_333_333_333_5, -1.333_925_562_600_294_8e-13),
    dd(-156.848_284_626_002_03, 9.391_823_141_715_389e-15),
    dd(13.402_864_044_168_393, -6.154_114_101_993_966e-16),
    dd(-1.392_432_216_905_901_1, 1.583_705_698_923_030_3e-17),
    dd(0.179_644_372_368_830_57, -6.401_600_482_710_946e-19),
    dd(-0.029_550_653_594_771_242, 4.861_760_957_508_855e-19),
    dd(0.006_410_256_410_256_41, 2.224_004_456_380_521_7e-19),
    dd(-0.001_917_526_917_526_917_6, 1.067_570_277_687_247_5e-19),
    dd(0.000_841_750_841_750_841_7, 3.687_017_488_923_769_4e-20),
    dd(-0.000_595_238_095_238_095_3, 5.369_382_187_547_26e-20),
    dd(0.000_793_650_793_650_793_7, 6.883_823_317_368_282e-22),
    dd(-0.002_777_777_777_777_778, 1.060_108_790_874_715_4e-19),
    dd(0.083_333_333_333_333_33, 4.625_929_269_271_485e-18),
];

/// The term `k = 17` of Stirling's series at `PFQ_GAMMA_MAX`, which bounds the sum of the terms
/// after those of `STIRLING_DD` from there on
const STIRLING_DD_REST: f64 = 6.7e-29;

/// The `g < 0` down to which `mul_gammas_in` shifts `g` to `ln_gamma_stirling`, in about `|g|`
/// steps
const PFQ_GAMMA_DD_MIN: f64 = -1024.0;

/// `ln Gamma(g)` for `g >= PFQ_GAMMA_MAX` by Stirling's series (DLMF 5.11.1) in double-double,
/// its sign, and a bound on its absolute error
fn ln_gamma_stirling(g: Dd) -> (Dd, f64, f64) {
    let w = Dd::ONE / (g * g);
    let corr = STIRLING_DD.iter().fold(Dd::ZERO, |s, &c| s * w + c) / g;
    let v = (g - 0.5) * ln_dd(g) - g + Dd::LN_SQRT_TAU + corr;
    (v, 1.0, STIRLING_DD_REST + Dd::EPSILON * v.hi.abs())
}

/// `(l, p, size)` with `Gamma(x + iy) = exp(l) / p`, where `size` times `Dd::EPSILON` bounds their
/// rounding errors
///
/// `p` is the scaled rising factorial up to a real part of at least `PFQ_GAMMA_MAX` (DLMF 5.2.5),
/// or `sin(pi (x + iy))` for `x <= -PFQ_GAMMA_MAX` (DLMF 5.5.3).
pub(super) fn gamma_complex_dd(x: Dd, y: f64) -> (ComplexDd, ComplexDd, f64) {
    if x.hi <= -PFQ_GAMMA_MAX {
        let (l, _, size) = gamma_complex_dd(1.0 - x, -y);
        let (cos, sin) = reflection_cos_sin(2.0 * x);
        // sin(π (x + iy)) = e^t / 2 (sin(π x) (1 + e^-2t) ± i cos(π x) (1 - e^-2t)) for t = |π y|
        let t = 2.0 * Dd::FRAC_PI_2 * y.abs();
        let decay = (-2.0 * t).exp();
        let p = ComplexDd(sin * (decay + 1.0), cos * (1.0 - decay) * y.signum());
        return (ComplexDd(Dd::LN_PI + Dd::LN_2 - t - l.0, -l.1), p, size + t.hi);
    }
    let n = ((PFQ_GAMMA_MAX - x.hi).floor() + 1.0).max(0.0);
    let one = ComplexDd(Dd::ONE, Dd::ZERO);
    let (p, e) = (0..n as u32).fold((one, 0), |(p, e), k| {
        let p = p * ComplexDd(x + f64::from(k), Dd::new(y));
        let (_, j) = frexp_f64(p.0.hi.abs().max(p.1.hi.abs()));
        (p.ldexp(-j), e + j)
    });
    let x = x + n;
    let norm_sqr = x * x + Dd::new(y) * y;
    let (log, arg) = (norm_sqr.log().mul_pwr2(0.5), Dd::new(y).atan2(x));
    let r = ComplexDd(x / norm_sqr, Dd::new(-y) / norm_sqr);
    let w = r * r;
    // `STIRLING_DD_REST` holds at any angle θ = arg(s): the bound of DLMF 5.11(ii) on the remainder
    // grows by sec(θ/2)^34, and x / |s| = cos(θ) <= cos(θ/2)^2 reduces it by cos(θ)^33. The terms
    // from k = 6 on are below 2e-15, and so in `f64`.
    let (tail, head) = STIRLING_DD.split_at(STIRLING_DD.len() - 5);
    let w_f64 = C64::from(w);
    let tail = tail.iter().fold(C64::ZERO, |s, c| s * w_f64 + c.hi);
    let tail = ComplexDd(tail.re.into(), tail.im.into());
    let corr = head
        .iter()
        .fold(tail, |s, &c| s * w + ComplexDd(c, Dd::ZERO))
        * r;
    let xm = x - 0.5;
    let l = ComplexDd(
        xm * log - arg * y - x + Dd::LN_SQRT_TAU + corr.0 - Dd::LN_2 * f64::from(e),
        xm * arg + log * y - y + corr.1,
    );
    let size = (x.hi + y.abs()) * (1.0 + log.hi.abs() + arg.hi.abs()) + n + f64::from(e.abs());
    (l, p, size)
}

/// Digamma with the singular term omitted at a pole, and its absolute error.
pub(super) fn digamma_regular(g: Dd) -> Option<(Dd, f64)> {
    (g.hi > PFQ_GAMMA_DD_MIN).then_some(())?;
    let n = ((PFQ_GAMMA_MAX - g.hi).floor() + 1.0).max(0.0);
    let x = g + n;
    // DLMF 5.11.2 and 5.11(ii): multiply the log-Gamma term k by -(2k - 1) / x.
    let w = Dd::ONE / (x * x);
    let terms = STIRLING_DD.len();
    let coeffs = (1..=terms).rev().zip(&STIRLING_DD);
    let corr = coeffs.fold(Dd::ZERO, |s, (k, &c)| s * w + c * (2 * k - 1) as f64);
    let mut v = ln_dd(x) - 0.5 / x - w * corr;
    let mut size = 1.0 + v.abs_up();
    // DLMF 5.5.2: a zero denominator contributes only the singular term.
    for k in 0..n as u32 {
        let d = g + f64::from(k);
        if d != 0.0 {
            let r = Dd::ONE / d;
            v = v - r;
            size += r.abs_up();
        }
    }
    // Three operations per shift and Horner step, plus x, w, log and the final combination.
    let rounds = 3.0 * (n + terms as f64) + 8.0;
    let rest = (2 * terms + 1) as f64 * STIRLING_DD_REST / PFQ_GAMMA_MAX;
    size.is_finite()
        .then_some((v, rest + rounds * Dd::EPSILON * size))
}

/// `y` times `v`, with the low part of the mantissa in the logarithm
fn mul_dd(mut y: Scaled, v: Dd) -> Scaled {
    let p = v * y.m;
    y.m = p.hi;
    y.mul_exp(Dd::new(p.lo / p.hi))
}

type LogGamma = (Dd, f64, f64);
pub(super) type LogGammaCache<'a> = &'a mut [Option<(Dd, LogGamma)>];

// The Gamma product still applies every sign, error, and scale update in its original order.
fn cached_ln_gamma(g: Dd, cache: LogGammaCache<'_>) -> Option<LogGamma> {
    for slot in cache {
        if let Some((key, value)) = *slot {
            if key.hi.to_bits() == g.hi.to_bits() && key.lo.to_bits() == g.lo.to_bits() {
                return Some(value);
            }
        } else {
            let value = ln_gamma(g)?;
            *slot = Some((g, value));
            return Some(value);
        }
    }
    ln_gamma(g)
}

/// `y` times `Gamma(num_0) ... / (Gamma(den_0) ...)`, with the error bounds of the factors
/// added, or `None` at a pole (or if the result is far out of range)
///
/// Each factor is by `ln_gamma`, which for `|g| < PFQ_GAMMA_MAX` is at `g + n >= PFQ_GAMMA_MAX`
/// instead, divided by the rising factorial `(g)_n` (DLMF 5.2.5). There it is Stirling's formula
/// in double-double, whose error is smaller than that of `lgam` at `g`. The `(g)_n` are multiplied
/// in double-double, and rounded once.
#[cfg(test)]
fn mul_gammas(
    num: impl IntoIterator<Item = Dd>,
    den: impl IntoIterator<Item = Dd>,
    y: Scaled,
) -> Option<Scaled> {
    mul_gammas_in(num, den, y, false, &mut [])
}

/// `mul_gammas` if not `dd`. Otherwise each factor is by `ln_gamma_stirling` at `g + n`, also for
/// `PFQ_GAMMA_DD_MIN < g <= -PFQ_GAMMA_MAX`, where `ln_gamma` reflects `g` in `f64`, and the
/// `(g)_n` are not rounded, so that the factors are as exact as double-double arithmetic.
fn mul_gammas_in(
    num: impl IntoIterator<Item = Dd>,
    den: impl IntoIterator<Item = Dd>,
    mut y: Scaled,
    dd: bool,
    cache: LogGammaCache<'_>,
) -> Option<Scaled> {
    // the product of the `(g)_n^-power`, as a mantissa and an exponent
    // (`rising_e` is an `f64`, which sums exactly, as many tiny factors can take it out of the
    // range of `i32`)
    let (mut rising, mut rising_e) = (Dd::ONE, 0.0);
    let gammas = num.into_iter().map(|g| (g, 1.0));
    for (mut g, power) in gammas.chain(den.into_iter().map(|g| (g, -1.0))) {
        let min = if dd { PFQ_GAMMA_DD_MIN } else { -PFQ_GAMMA_MAX };
        if min < g.hi && g.hi < PFQ_GAMMA_MAX {
            // (not the ceiling, which can give `g + n < PFQ_GAMMA_MAX` as the difference rounds)
            let n = (PFQ_GAMMA_MAX - g.hi).floor() + 1.0;
            let ks = (0_u32..).map(f64::from).take_while(|&k| k < n);
            // `(g)_n` as a product of mantissas and an exponent, so that it is normal also for
            // a tiny factor (the product is at least `2^-n`)
            let (r, r_e) = ks.fold((Dd::ONE, 0), |(p, e), k| {
                let (f, j) = (g + k).frexp();
                (p * f, e + j)
            });
            // (else a factor is 0: `g` is a pole, where `ln_gamma` is `None`)
            if r != 0.0 {
                let (q, s) = if power > 0.0 {
                    (rising / r, -r_e)
                } else {
                    (rising * r, r_e)
                };
                let (m, e) = q.frexp();
                (rising, rising_e, g) = (m, rising_e + f64::from(e + s), g + n);
                if dd {
                    // (the rounding of each factor of `(g)_n`)
                    y.err += n * Dd::EPSILON;
                }
            }
        }
        let (v, sign, v_err) = if dd && g.hi >= PFQ_GAMMA_MAX {
            ln_gamma_stirling(g)
        } else {
            cached_ln_gamma(g, cache)?
        };
        (y.m, y.err) = (sign * y.m, y.err + v_err);
        y = y.mul_exp(v * power);
    }
    if rising != 1.0 {
        // (one eps bounds the rounding of `rising` to `rising.hi` and of the product of the
        // mantissas, which can't overflow or underflow; `None` for an exponent beyond the range
        // that `fold_exp` takes, which needs about a million tiny Gamma arguments)
        let ((m, e), (r, k)) = (frexp_f64(y.m), frexp_f64(rising.hi));
        let e = f64::from(y.e + e + k) + rising_e;
        y.e = (e.abs() <= 1e9).then_some(e as i32)?;
        if dd {
            (y.m, y.err) = (m, y.err + Dd::EPSILON);
            y = mul_dd(y, rising.ldexp(-k));
        } else {
            (y.m, y.err) = (m * r, y.err + f64::EPSILON);
        }
    }
    Some(y)
}

/// The absolute Gamma ratio if its estimated relative error before rounding fits in one unit
/// roundoff. Subtracting large log-Gamma values can lose precision even in double-double.
pub(crate) fn abs_gamma_ratio_dd(
    num: impl IntoIterator<Item = Dd>,
    den: impl IntoIterator<Item = Dd>,
) -> Option<f64> {
    ln_abs_gamma_ratio_dd(num, den).map(exp_rounded)
}

/// The signed Gamma ratio in double-double, at a separate scale and with its error estimate
pub(crate) fn scaled_gamma_ratio_dd(
    numerator: impl IntoIterator<Item = Dd>,
    denominator: impl IntoIterator<Item = Dd>,
) -> Option<Scaled> {
    mul_gammas_in(numerator, denominator, Scaled::new(1.0, 0, 0.0)?, true, &mut [])
}

/// Logarithm of the absolute Gamma ratio before rounding.
pub(crate) fn ln_abs_gamma_ratio_dd(
    numerator: impl IntoIterator<Item = Dd>,
    denominator: impl IntoIterator<Item = Dd>,
) -> Option<Dd> {
    let scaled_ratio = scaled_gamma_ratio_dd(numerator, denominator)?;
    (scaled_ratio.err <= 0.5 * f64::EPSILON).then(|| {
        scaled_ratio.l + ln_dd(scaled_ratio.m.abs()) + Dd::LN_2 * f64::from(scaled_ratio.e)
    })
}

/// `exp(l) sum` times `Gamma(num_0) ... / (Gamma(den_0) ...)`, where `rel` is the relative
/// error of `sum`
pub(crate) fn gamma_series(
    num: impl IntoIterator<Item = Dd>,
    den: impl IntoIterator<Item = Dd>,
    (sum, rel): (Dd, f64),
    l: Dd,
    cache: LogGammaCache<'_>,
    dd: bool,
) -> Option<Scaled> {
    let y = if dd {
        mul_dd(Scaled::new(1.0, 0, rel)?.with_l(l), sum)
    } else {
        Scaled::new(sum.hi, 0, rel)?.with_l(l)
    };
    mul_gammas_in(num, den, y, dd, cache)
}

/// Appends `exp(l) sum` times `Gamma(num_0) ... / (Gamma(den_0) ...)` to `terms` for a term of
/// `pfq_alg`, skipping it if `(sum, err) == (0, 0)`, or returns `None` if `err` is not finite or
/// a Gamma factor fails.
///
/// If `sum` vanishes (or `err / |sum|` overflows) with a finite `err > 0`, pushes a zero term
/// carrying the scaled absolute error (or the scaled bound itself when `sizes` is set).
pub(super) fn gamma_alg_term(
    num: impl IntoIterator<Item = Dd>,
    den: impl IntoIterator<Item = Dd>,
    (sum, err): (Dd, f64),
    l: Dd,
    mode: Alg,
    terms: &mut Vec<Scaled>,
    cache: LogGammaCache<'_>,
) -> Option<()> {
    let dd = matches!(mode, Alg::Dd | Alg::DdClasses | Alg::Paired);
    let sizes = mode == Alg::Sizes;
    err.is_finite().then_some(())?;
    let rel = err / sum.hi.abs();
    let error_only = sum.hi == 0.0 || !rel.is_finite();
    let mut term = if error_only {
        let abs_err = err + sum.hi.abs();
        if abs_err == 0.0 {
            return Some(());
        }
        mul_gammas_in(num, den, Scaled::new(abs_err, 0, 0.0)?.with_l(l), dd, cache)?
    } else {
        gamma_series(num, den, (sum, rel), l, cache, dd)?
    };
    if sizes {
        term.m = term.m.abs();
    } else if error_only {
        term = term.into_zero_err();
    }
    terms.push(term);
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utils::pow2;
    use crate::xsf::c64::c64;

    #[test]
    fn test_gamma_complex_dd() {
        // by the rising factorial, the reflection, and directly (Arb)
        for (x, y, re, im) in [
            (0.3, 2.5, 0.035_831_884_984_150_13, -0.020_264_814_365_175_003),
            (-7.6, 0.4, 8.257_001_199_234_721e-5, 5.265_209_989_638_769e-5),
            (-40.3, 1.7, -1.001_317_519_908_126e-50, -7.618_461_303_588_423e-51),
            (25.4, -30.6, -324_050_823_644_295_660.0, 96_610_490_983_045_490.0),
        ] {
            let (l, p, size) = gamma_complex_dd(Dd::new(x), y);
            let phase = ComplexDd::cis(l.1.hi) * ComplexDd::cis(l.1.lo);
            let g = C64::from(phase.scale(l.0.exp())) / C64::from(p);
            let expected = c64(re, im);
            assert!((g - expected).norm() <= 4.0 * f64::EPSILON * expected.norm(), "{x} {y}");
            assert!(size < 1e3, "{size}");
        }
    }

    #[test]
    fn test_mul_gammas() {
        // Γ(g) Γ(180.5) / (Γ(178.25) Γ(1.5)) for g = -3 + 2^-40 + lo, where the
        // large arguments are by `ln_gamma`, and where (lo 2^40)^2 is negligible or not (mpmath)
        let one = Scaled::new(1.0, 0, 0.0).unwrap();
        let (num, den) = ([Dd::new(180.5)], [178.25, 1.5].map(Dd::new));
        let check = |y: Option<Scaled>, expected: f64, tol: f64| {
            let (y, err) = y.unwrap().to_f64();
            assert!(err <= tol && (y / expected - 1.0).abs() <= err, "{y} != {expected}");
        };
        for (e, expected, tol) in
            [(-75, -2.419_553_175_200_6e16, 1e-14), (-60, -2.419_550_867_807_498_4e16, 1e-12)]
        {
            let g = Dd::new(-3.0 + pow2(-40)) + pow2(e);
            check(mul_gammas(num.into_iter().chain([g]), den, one), expected, tol);
        }
        // equal factors, whose errors are equal too
        let g = Dd::new(-8.000_005_264_759_276);
        check(mul_gammas([g; 3], [], one), -104.541_370_932_890_13, 1e-14);
        // the mantissa of `y` times `Gamma(g)` overflows
        let (g, big) = (Dd::new(-3.0 + pow2(-40)), Scaled::new(1e300, 0, 0.0));
        check(mul_gammas([g], [g], big.unwrap()), 1e300, 1e-14);
        // `PFQ_GAMMA_MAX - g` rounds to an integer, and `(g)_n` is below the normal range
        check(
            mul_gammas([Dd::new(-8.000_000_000_000_002)], [], one),
            -13_962_052_416.203_12,
            1e-15,
        );
        check(mul_gammas([Dd::new(1e-290)], [], one), 9.999_999_999_999_999e289, 1e-15);
        check(mul_gammas([], [Dd::new(-1e-290)], one), -1e-290, 1e-15);
        // a pole
        assert!(mul_gammas([Dd::new(-2.0)], den, one).is_none());
        assert!(mul_gammas(num, [Dd::new(-2.0)], one).is_none());
        // in double-double, below `-PFQ_GAMMA_MAX`: Γ(-30.5) / Γ(-28.5)
        let y = mul_gammas_in([Dd::new(-30.5)], [Dd::new(-28.5)], one, true, &mut []);
        check(y, 1.0 / (30.5 * 29.5), 1e-15);
    }

    #[test]
    fn test_ln_gamma_stirling() {
        // where its error is the largest: Γ(13) = 12!
        let (v, sign, err) = ln_gamma_stirling(Dd::new(PFQ_GAMMA_MAX));
        assert!(sign == 1.0 && err <= 1e-28);
        assert!((v - ln_dd(479_001_600.0)).hi.abs() <= err);
    }
}
