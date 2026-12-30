//! Translated into pure Rust from `xsf/cephes/airy.h` (scipy/xsf@313be90).
//!
//! Cephes Math Library Release 2.8:  June, 2000
//! Copyright 1984, 1987, 1989, 2000 by Stephen L. Moshier
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.
//!
//! Unlike in xsf, `(status, ai, aip, bi, bip)` is returned instead of written to output pointers.

use crate::consts::{FRAC_1_SQRT_PI, SQRT_3};
use crate::utils::pow2;
use crate::xsf::cephes::consts::MACHEP;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, dd, two_prod};
use crate::xsf::cephes::polevl::{p1evl, polevl};
use crate::xsf::phase::{self, ReducedPhase};
use core::f64::consts::FRAC_PI_4;

/// `Ai(0) = 1 / (3^(2/3) Γ(2/3))`
pub(crate) const C1: f64 = 0.35502805388781723926;
/// `-Ai'(0) = 1 / (3^(1/3) Γ(1/3))`
pub(crate) const C2: f64 = 0.258819403792806798405;
const MAXAIRY: f64 = 103.892;
/// The `|x|` from which the asymptotic expansions are used
const AIRY_ASYMP_MIN: f64 = 2.09;
/// From here to `AIRY_ASYMP_MIN`, `Ai` and `Ai'` are summed by `ai_taylor`, as the two Maclaurin
/// series of `Ai` are 2 to 36 times larger than `Ai` there, and cancel
const AI_TAYLOR_MIN: f64 = 0.75;
/// `Ai(AIRY_ASYMP_MIN)` and `Ai'(AIRY_ASYMP_MIN)`
const AI_ASYMP_MIN: (f64, f64) = (0.03042031836319838, -0.04708838543657824);
/// Below this, the phase error of `sin_cos_theta`, ~ `theta` 2^-106, is ~ sqrt(eps)
const MINAIRY: f64 = -1e16;
/// Below this, where the phase error of `sin_cos_theta` reaches eps, the phase is reduced exactly
pub(in crate::xsf) const AIRY_WIDE_NEGATIVE: f64 = -pow2(36);
/// 2/3 in double-double, as 2/3 - fl(2/3) = 2^-53 / 3
pub(crate) const TWO_THIRDS: Dd = dd(2.0 / 3.0, pow2(-53) / 3.0);

const AN: [f64; 8] = [
    3.46538101525629032477E-1,
    1.20075952739645805542E1,
    7.62796053615234516538E1,
    1.68089224934630576269E2,
    1.59756391350164413639E2,
    7.05360906840444183113E1,
    1.40264691163389668864E1,
    9.99999999999999995305E-1,
];

const AD: [f64; 8] = [
    5.67594532638770212846E-1,
    1.47562562584847203173E1,
    8.45138970141474626562E1,
    1.77318088145400459522E2,
    1.64234692871529701831E2,
    7.14778400825575695274E1,
    1.40959135607834029598E1,
    1.00000000000000000470E0,
];

const APN: [f64; 8] = [
    6.13759184814035759225E-1,
    1.47454670787755323881E1,
    8.20584123476060982430E1,
    1.71184781360976385540E2,
    1.59317847137141783523E2,
    6.99778599330103016170E1,
    1.39470856980481566958E1,
    1.00000000000000000550E0,
];

const APD: [f64; 8] = [
    3.34203677749736953049E-1,
    1.11810297306158156705E1,
    7.11727352147859965283E1,
    1.58778084372838313640E2,
    1.53206427475809220834E2,
    6.86752304592780337944E1,
    1.38498634758259442477E1,
    9.99999999999999994502E-1,
];

const BN16: [f64; 5] = [
    -2.53240795869364152689E-1,
    5.75285167332467384228E-1,
    -3.29907036873225371650E-1,
    6.44404068948199951727E-2,
    -3.82519546641336734394E-3,
];

const BD16: [f64; 5] = [
    /* 1.00000000000000000000E0, */
    -7.15685095054035237902E0,
    1.06039580715664694291E1,
    -5.23246636471251500874E0,
    9.57395864378383833152E-1,
    -5.50828147163549611107E-2,
];

const BPPN: [f64; 5] = [
    4.65461162774651610328E-1,
    -1.08992173800493920734E0,
    6.38800117371827987759E-1,
    -1.26844349553102907034E-1,
    7.62487844342109852105E-3,
];

const BPPD: [f64; 5] = [
    /* 1.00000000000000000000E0, */
    -8.70622787633159124240E0,
    1.38993162704553213172E1,
    -7.14116144616431159572E0,
    1.34008595960680518666E0,
    -7.84273211323341930448E-2,
];

const AFN: [f64; 9] = [
    -1.31696323418331795333E-1,
    -6.26456544431912369773E-1,
    -6.93158036036933542233E-1,
    -2.79779981545119124951E-1,
    -4.91900132609500318020E-2,
    -4.06265923594885404393E-3,
    -1.59276496239262096340E-4,
    -2.77649108155232920844E-6,
    -1.67787698489114633780E-8,
];

const AFD: [f64; 9] = [
    /* 1.00000000000000000000E0, */
    1.33560420706553243746E1,
    3.26825032795224613948E1,
    2.67367040941499554804E1,
    9.18707402907259625840E0,
    1.47529146771666414581E0,
    1.15687173795188044134E-1,
    4.40291641615211203805E-3,
    7.54720348287414296618E-5,
    4.51850092970580378464E-7,
];

const AGN: [f64; 11] = [
    1.97339932091685679179E-2,
    3.91103029615688277255E-1,
    1.06579897599595591108E0,
    9.39169229816650230044E-1,
    3.51465656105547619242E-1,
    6.33888919628925490927E-2,
    5.85804113048388458567E-3,
    2.82851600836737019778E-4,
    6.98793669997260967291E-6,
    8.11789239554389293311E-8,
    3.41551784765923618484E-10,
];

const AGD: [f64; 10] = [
    /*  1.00000000000000000000E0, */
    9.30892908077441974853E0,
    1.98352928718312140417E1,
    1.55646628932864612953E1,
    5.47686069422975497931E0,
    9.54293611618961883998E-1,
    8.64580826352392193095E-2,
    4.12656523824222607191E-3,
    1.01259085116509135510E-4,
    1.17166733214413521882E-6,
    4.91834570062930015649E-9,
];

const APFN: [f64; 9] = [
    1.85365624022535566142E-1,
    8.86712188052584095637E-1,
    9.87391981747398547272E-1,
    4.01241082318003734092E-1,
    7.10304926289631174579E-2,
    5.90618657995661810071E-3,
    2.33051409401776799569E-4,
    4.08718778289035454598E-6,
    2.48379932900442457853E-8,
];

const APFD: [f64; 9] = [
    /*  1.00000000000000000000E0, */
    1.47345854687502542552E1,
    3.75423933435489594466E1,
    3.14657751203046424330E1,
    1.09969125207298778536E1,
    1.78885054766999417817E0,
    1.41733275753662636873E-1,
    5.44066067017226003627E-3,
    9.39421290654511171663E-5,
    5.65978713036027009243E-7,
];

const APGN: [f64; 11] = [
    -3.55615429033082288335E-2,
    -6.37311518129435504426E-1,
    -1.70856738884312371053E0,
    -1.50221872117316635393E0,
    -5.63606665822102676611E-1,
    -1.02101031120216891789E-1,
    -9.48396695961445269093E-3,
    -4.60325307486780994357E-4,
    -1.14300836484517375919E-5,
    -1.33415518685547420648E-7,
    -5.63803833958893494476E-10,
];

// NOTE: In C++ this is declared as `double[11]` with only 10 initializers (so the last element is
// an implicit 0.0), but `p1evl(zz, airy_APGD, 10)` only reads the first 10.
const APGD: [f64; 10] = [
    /*  1.00000000000000000000E0, */
    9.85865801696130355144E0,
    2.16401867356585941885E1,
    1.73130776389749389525E1,
    6.17872175280828766327E0,
    1.08848694396321495475E0,
    9.95005543440888479402E-2,
    4.78468199683886610842E-3,
    1.18159633322838625562E-4,
    1.37480673554219441465E-6,
    5.79912514929147598821E-9,
];

/// `zeta = 2/3 a^(3/2)` in double-double, given `t = sqrt(a)`
pub(crate) fn zeta_dd(a: f64, t: f64) -> Dd {
    // sqrt(a) = t + (a - t^2) / (2 t)
    let (tt, e) = two_prod(t, t);
    let t = dd(t, ((a - tt) - e) / (2.0 * t));
    t * a * TWO_THIRDS
}

/// `e^zeta` for `zeta = 2/3 x^(3/2)`, given `t = sqrt(x)`
///
/// `zeta` is in double-double, as its rounding error (~ `zeta` eps) is the relative error of
/// `e^zeta`.
fn exp_zeta(x: f64, t: f64) -> f64 {
    let zeta = zeta_dd(x, t);
    zeta.hi.exp() * (1.0 + zeta.lo)
}

/// `sin` and `cos` of `theta = 2/3 a^(3/2) + pi/4`, given `t = sqrt(a)`
///
/// `theta` is computed in double-double, since its rounding error
/// (~ `theta` eps) is the error of Ai, Bi, Ai', Bi' relative to their amplitude.
fn sin_cos_theta(a: f64, t: f64) -> (f64, f64) {
    (zeta_dd(a, t) + FRAC_PI_4).sin_cos()
}

/// `(Ai(x), Ai'(x))` by the Taylor series of `Ai` at `x0 = AIRY_ASYMP_MIN`, for `x < x0`
///
/// As `Ai'' = x Ai`, its terms `a_n = Ai^(n)(x0) h^n / n!` with `h = x - x0` satisfy
/// `n (n - 1) a_n = h^2 (x0 a_(n-2) + h a_(n-3))`. For `h < 0` the `Ai(x0)` and `Ai'(x0)` parts
/// of the sum are both positive, so that they don't cancel.
fn ai_taylor(x: f64) -> (f64, f64) {
    let h = x - AIRY_ASYMP_MIN;
    let (mut a2, mut a1, mut a) = (0.0, AI_ASYMP_MIN.0, AI_ASYMP_MIN.1 * h);
    let (mut ai, mut aip) = (a1 + a, a);
    let mut n = 2.0;
    // a single term can be small
    while a1.abs().max(a.abs()) > MACHEP * ai {
        let next = h * h * (AIRY_ASYMP_MIN * a1 + h * a2) / (n * (n - 1.0));
        (a2, a1, a) = (a1, a, next);
        ai += a;
        aip += n * a;
        n += 1.0;
    }
    (ai, aip / h)
}

/// Airy function
///
/// Solution of the differential equation
///
/// ```text
///     y"(x) = xy.
/// ```
///
/// The function returns the two independent solutions Ai, Bi
/// and their first derivatives Ai'(x), Bi'(x).
///
/// Evaluation is by power series summation for small x,
/// by rational minimax approximations for large x.
///
/// ACCURACY:
///
/// Error criterion is absolute when function <= 1, relative
/// when function > 1, except * denotes relative error criterion.
/// For large positive x, the relative error increases as x^1.5.
///
/// ```text
/// Arithmetic  domain   function  # trials      peak         rms
/// IEEE        -10, 0     Ai        10000       2.5e-16     3.8e-17
/// IEEE          0, 10    Ai        10000       3.8e-15*    8.6e-16*
/// IEEE        -10, 0     Ai'       10000       3.8e-16     7.7e-17
/// IEEE          0, 10    Ai'       10000       3.8e-15*    8.4e-16*
/// IEEE        -10, 10    Bi        30000       3.9e-15     4.6e-16
/// IEEE        -10, 10    Bi'       30000       3.8e-15     4.7e-16
/// ```
///
/// Returns `(status, ai, aip, bi, bip)`, where `status` is `-1` if `x > 103.892` (in which case
/// `(ai, aip, bi, bip) = (0, 0, inf, inf)`) or `x < -1e16` (all NaN), and `0` otherwise. NaN
/// input gives NaN outputs.
pub(crate) fn airy(x: f64) -> (i32, f64, f64, f64, f64) {
    airy_impl(x, false)
}

/// `airy(x)` for `x >= 0`, with `Ai` and `Ai'` times `e^zeta`, and `Bi` and `Bi'` times
/// `e^-zeta`, where `zeta = 2/3 x^(3/2)`. This doesn't over- or underflow for a large `x`.
pub(crate) fn airye(x: f64) -> [f64; 4] {
    let (_, ai, aip, bi, bip) = airy_impl(x, true);
    [ai, aip, bi, bip]
}

// Outlining this pair slows ordinary negative real inputs.
#[allow(clippy::inline_always)]
#[inline(always)]
fn airy_negative_pair(
    z: f64,
    (f, g): (f64, f64),
    (f_num, f_den): (&[f64; 9], &[f64; 9]),
    (g_num, g_den): (&[f64; 11], &[f64; 10]),
) -> (f64, f64) {
    let zz = z * z;
    let uf = 1.0 + zz * polevl(zz, f_num) / p1evl(zz, f_den);
    let ug = z * polevl(zz, g_num) / p1evl(zz, g_den);
    (f * uf - g * ug, g * uf + f * ug)
}

/// Oscillatory value and derivative expansions (DLMF 9.7.9-12) at `-t^2`, given `z = 1 / zeta` and
/// `(f, g) = (sin, cos)(zeta + pi/4)` for `zeta = 2/3 t^3 > 2/3 (2.09)^(3/2)`
///
/// `t` itself is only used in the amplitudes.
#[inline]
pub(in crate::xsf) fn airy_negative_asymptotic(t: f64, f: f64, g: f64, z: f64) -> [f64; 4] {
    let t = t.sqrt();
    let (ai, bi) = airy_negative_pair(z, (f, g), (&AFN, &AFD), (&AGN, &AGD));
    let (bip, aip) = airy_negative_pair(z, (f, g), (&APFN, &APFD), (&APGN, &APGD));
    let k = FRAC_1_SQRT_PI / t;
    let kp = FRAC_1_SQRT_PI * t;
    [k * ai, -kp * aip, k * bi, kp * bip]
}

#[cold]
pub(in crate::xsf) fn airy_wide_negative(a: f64) -> Option<([f64; 4], ReducedPhase)> {
    let [ReducedPhase { quadrant, angle }, scale_phase] = phase::reduce_airy_phase(a)?;
    let t = a.sqrt();
    // Unlike in xsf, compute the reciprocal without forming an overflowing zeta.
    let z = (1.5 / a) / t;
    // The odd asymptotic corrections are small compared with both trigonometric factors.
    if angle.abs() < 8.0 * z {
        return None;
    }
    let (sin, cos) = angle.sin_cos();
    let (g, f) = quadrant.rotate(sin.abs().copysign(angle), cos.abs());
    Some((airy_negative_asymptotic(t, f, g, z), scale_phase))
}

/// Unlike in xsf, `scaled` leaves out the exponentials of `airy(x)`, for `airye`.
fn airy_impl(x: f64, scaled: bool) -> (i32, f64, f64, f64, f64) {
    // Written on every path before returning, so these initial NaNs are never observed
    let mut ai = f64::NAN;
    let mut aip = f64::NAN;
    let mut bi = f64::NAN;
    let mut bip = f64::NAN;

    let mut domflg: i32 = 0;
    if x > MAXAIRY && !scaled {
        return (-1, 0.0, 0.0, f64::INFINITY, f64::INFINITY);
    }
    // Unlike in xsf, NaN for x < MINAIRY, since the result has lost over half of its digits.
    if x < MINAIRY {
        return (-1, f64::NAN, f64::NAN, f64::NAN, f64::NAN);
    }

    if x < -AIRY_ASYMP_MIN {
        // domflg = 15; (unused, since this branch always returns)
        let t = (-x).sqrt();
        let zeta = -2.0 * x * t / 3.0;
        let (f, g) = sin_cos_theta(-x, t);
        let [ai, aip, bi, bip] = airy_negative_asymptotic(t, f, g, 1.0 / zeta);
        return (0, ai, aip, bi, bip);
    }

    // Unlike in xsf, Ai and Ai' are summed by `ai_taylor` where their Maclaurin series cancel.
    if (AI_TAYLOR_MIN..AIRY_ASYMP_MIN).contains(&x) {
        domflg = 5;
        (ai, aip) = ai_taylor(x);
    }

    if x >= AIRY_ASYMP_MIN {
        /* cbrt(9) */
        domflg = 5;
        let t = x.sqrt();
        let zeta = 2.0 * x * t / 3.0;
        // Unlike in xsf, ζ is in double-double for e^ζ.
        let g = if scaled { 1.0 } else { exp_zeta(x, t) };
        let t = t.sqrt();
        let k = 2.0 * t * g;
        let z = 1.0 / zeta;
        let f = polevl(z, &AN) / polevl(z, &AD);
        ai = FRAC_1_SQRT_PI * f / k;
        let k = -0.5 * FRAC_1_SQRT_PI * t / g;
        let f = polevl(z, &APN) / polevl(z, &APD);
        aip = f * k;

        if x > 8.3203353 {
            /* zeta > 16 */
            let f = z * polevl(z, &BN16) / p1evl(z, &BD16);
            let k = FRAC_1_SQRT_PI * g;
            bi = k * (1.0 + f) / t;
            let f = z * polevl(z, &BPPN) / p1evl(z, &BPPD);
            bip = k * t * (1.0 + f);
            return (0, ai, aip, bi, bip);
        }
    }

    let mut f = 1.0;
    let mut g = x;
    let mut t = 1.0;
    let mut uf = 1.0;
    let mut ug = x;
    let mut k = 1.0;
    let z = x * x * x;
    while t > MACHEP {
        uf *= z;
        k += 1.0;
        uf /= k;
        ug *= z;
        k += 1.0;
        ug /= k;
        uf /= k;
        f += uf;
        k += 1.0;
        ug /= k;
        g += ug;
        t = (uf / f).abs();
    }
    uf = C1 * f;
    ug = C2 * g;
    if (domflg & 1) == 0 {
        ai = uf - ug;
    }
    if (domflg & 2) == 0 {
        bi = SQRT_3 * (uf + ug);
    }

    /* the deriviative of ai */
    k = 4.0;
    uf = x * x / 2.0;
    ug = z / 3.0;
    f = uf;
    g = 1.0 + ug;
    uf /= 3.0;
    t = 1.0;

    while t > MACHEP {
        uf *= z;
        ug /= k;
        k += 1.0;
        ug *= z;
        uf /= k;
        f += uf;
        k += 1.0;
        ug /= k;
        uf /= k;
        g += ug;
        k += 1.0;
        t = (ug / g).abs();
    }

    uf = C1 * f;
    ug = C2 * g;
    if (domflg & 4) == 0 {
        aip = uf - ug;
    }
    if (domflg & 8) == 0 {
        bip = SQRT_3 * (uf + ug);
    }
    if scaled && x > 0.0 {
        // The series aren't scaled.
        let g = exp_zeta(x, x.sqrt());
        if x < AIRY_ASYMP_MIN {
            (ai, aip) = (ai * g, aip * g);
        }
        (bi, bip) = (bi / g, bip / g);
    }
    (0, ai, aip, bi, bip)
}
