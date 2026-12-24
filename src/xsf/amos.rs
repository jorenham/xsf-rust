//! Translated into pure Rust from `xsf/cpu/amos/amos.h` (scipy/xsf@b843e26).
//!
//! ```text
//!
//! This file is a C++ translation of the Fortran code written by
//! D.E. Amos with the following original description:
//!
//!
//! A Portable Package for Bessel Functions of a Complex Argument
//! and Nonnegative Order
//!
//! This algorithm is a package of subroutines for computing Bessel
//! functions and Airy functions.  The routines are updated
//! versions of those routines found in TOMS algorithm 644.
//!
//! Disclaimer:
//!
//! * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
//!                 ISSUED BY SANDIA LABORATORIES,
//!                   A PRIME CONTRACTOR TO THE
//!               UNITED STATES DEPARTMENT OF ENERGY
//! * * * * * * * * * * * * *  NOTICE   * * * * * * * * * * * * * * *
//! THIS REPORT WAS PREPARED AS AN ACCOUNT OF WORK SPONSORED BY THE
//! UNITED STATES GOVERNMENT.  NEITHER THE UNITED STATES NOR THE
//! UNITED STATES DEPARTMENT OF ENERGY, NOR ANY OF THEIR
//! EMPLOYEES, NOR ANY OF THEIR CONTRACTORS, SUBCONTRACTORS, OR THEIR
//! EMPLOYEES, MAKES ANY WARRANTY, EXPRESS OR IMPLIED, OR ASSUMES ANY
//! LEGAL LIABILITY OR RESPONSIBILITY FOR THE ACCURACY, COMPLETENESS
//! OR USEFULNESS OF ANY INFORMATION, APPARATUS, PRODUCT OR PROCESS
//! DISCLOSED, OR REPRESENTS THAT ITS USE WOULD NOT INFRINGE
//! PRIVATELY OWNED RIGHTS.
//! * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
//! * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
//! THIS CODE HAS BEEN APPROVED FOR UNLIMITED RELEASE.
//! * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
//!
//!
//!
//! The original Fortran code can be found at https://www.netlib.org/amos/
//!
//! References:
//!
//! [1]: Abramowitz, M. and Stegun, I. A., Handbook of Mathematical
//!      Functions, NBS Applied Math Series 55, U.S. Dept. of Commerce,
//!      Washington, D.C., 1955
//!
//! [2]: Amos, D. E., Algorithm 644, A Portable Package For Bessel
//!      Functions of a Complex Argument and Nonnegative Order, ACM
//!      Transactions on Mathematical Software, Vol. 12, No. 3,
//!      September 1986, Pages 265-273, DOI:10.1145/7921.214331
//!
//! [3]: Amos, D. E., Remark on Algorithm 644, ACM Transactions on
//!      Mathematical Software, Vol. 16, No. 4, December 1990, Page
//!      404, DOI:10.1145/98267.98299
//!
//! [4]: Amos, D. E., A remark on Algorithm 644: "A portable package
//!      for Bessel functions of a complex argument and nonnegative order",
//!      ACM Transactions on Mathematical Software, Vol. 21, No. 4,
//!      December 1995, Pages 388-393, DOI:10.1145/212066.212078
//!
//! [5]: Cody, W. J., Algorithm 665, MACHAR: A Subroutine to
//!      Dynamically Determine Machine Parameters, ACM Transactions on
//!      Mathematical Software, Vol. 14, No. 4, December 1988, Pages
//!      303-311, DOI:10.1145/50063.51907
//!
//!
//! Copyright (C) 2024 SciPy developers
//!
//! Redistribution and use in source and binary forms, with or without
//! modification, are permitted provided that the following conditions are met:
//!
//! a. Redistributions of source code must retain the above copyright notice,
//!    this list of conditions and the following disclaimer.
//! b. Redistributions in binary form must reproduce the above copyright
//!    notice, this list of conditions and the following disclaimer in the
//!    documentation and/or other materials provided with the distribution.
//! c. Names of the SciPy Developers may not be used to endorse or promote
//!    products derived from this software without specific prior written
//!    permission.
//!
//! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
//! AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
//! IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
//! ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDERS OR CONTRIBUTORS
//! BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY,
//! OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
//! SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
//! INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
//! CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
//! ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF
//! THE POSSIBILITY OF SUCH DAMAGE.
//! ```
//!
//! The remaining differences with the Fortran are marked with `NOTE:` comments.
//!
//! Unlike in xsf:
//! - The out-of-bounds read of `csr[-1]` in `unk1` and `unk2` (undefined behavior in C++) uses `1`
//!   instead.
//! - The complex `sqrt`, `exp`, and `log` are computed with the crate's `csqrt` (from FreeBSD),
//!   `cexp`, and `clog`, which can differ from glibc's in the last bit.
//! - Overflow threshold: a result overflows past `f64::MAX` instead of `exp(elim)`, as `asyi`
//!   computes the exponential itself, and `bknu`, `uni1`, and `uni2` scale the result near it,
//!   see `on_scale`; for I, by the evaluated values of the uniform expansions, see `i_max_log`.
//! - K underflow: an underflow of K in the continuation to `Re(z) < 0` isn't an overflow, as the
//!   I term dominates there.
//! - pi I overflow: an overflow of the pi I term of that continuation is reported, as I is
//!   computed up to `f64::MAX`.
//! - Tiny z: `besh` and `besk` only reject `z = 0` for its magnitude alone, as `bknu` and `seri`
//!   compute K and I for any tiny z.
//! - Underflow check: `uchk` tests the modulus against `D1MACH[0] / tol` instead of rejecting a
//!   tiny component below `ascle`, `s1s2` tests against `D1MACH[0]` instead of `ascle` and
//!   `exp(-alim)`, `unk1` and `unk2` lower the I-term exponent-estimate bound from `-elim` to
//!   `-ilim` so `uchk` checks the evaluated term, and `uoik` uses `cis(ay)` as in the Fortran.

// The C++ literals and the control flow of the line-by-line Fortran translation are kept verbatim.
// E.g. `t1.max(12.0).min(60.0)` maps NaN to 12, `t1.clamp(12.0, 60.0)` would not.
#![allow(
    clippy::approx_constant,
    clippy::manual_clamp,
    clippy::match_same_arms,
    unused_assignments
)]

use core::f64::consts::{FRAC_PI_2, LN_2, LN_10};

use crate::consts::SQRT_3;
use crate::utils::neg_if_odd;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::consts::MAXLOG;
use crate::xsf::cephes::{gamma, lgam, poch, rgamma};

#[rustfmt::skip]
const D1MACH: [f64; 5] = [
    2.2250738585072014e-308, // np.finfo(np.float64).tiny
    1.7976931348623157e+308, // np.finfo(np.float64).max
    1.1102230246251565e-16,  // 0.5 * np.finfo(np.float64).eps
    2.220446049250313e-16,   // np.finfo(np.float64).eps
    0.3010299956639812,      // np.log10(2)
];

#[rustfmt::skip]
const I1MACH: [f64; 16] = [
    5.0,          // standard input
    6.0,          // standard output
    7.0,          // standard punch
    0.0,          // standard error
    32.0,         // bits per integer
    4.0,          // sizeof(int);
    2.0,          // base for integers
    31.0,         // digits of integer base
    2147483647.0, // LONG MAX 2**31 - 1
    2.0,          // FLT_RADIX;
    24.0,         // FLT_MANT_DIG;
    -126.0,       // FLT_MIN_EXP;
    128.0,        // FLT_MAX_EXP;
    53.0,         // DBL_MANT_DIG;
    -1021.0,      // DBL_MIN_EXP;
    1024.0,       // DBL_MAX_EXP;
];

/// The machine constants `(tol, elim, alim, rl, fnul)` of the AMOS drivers (`airy`, `besh`,
/// `besi`, `besj`, `besk`, `besy`, and `biry`).
///
/// Unlike in xsf, these are computed once here (xsf computes them in every driver).
///
/// TOL IS THE APPROXIMATE UNIT ROUNDOFF LIMITED TO 1.0E-18.
/// ELIM IS THE APPROXIMATE EXPONENTIAL OVER- AND UNDERFLOW LIMIT.
/// EXP(-ELIM) < EXP(-ALIM)=EXP(-ELIM)/TOL    AND
/// EXP(ELIM) > EXP(ALIM)=EXP(ELIM)*TOL       ARE INTERVALS NEAR
/// UNDERFLOW AND OVERFLOW LIMITS WHERE SCALED ARITHMETIC IS DONE.
/// RL IS THE LOWER BOUNDARY OF THE ASYMPTOTIC EXPANSION FOR LARGE Z.
/// DIG = NUMBER OF BASE 10 DIGITS IN TOL = 10**(-DIG).
/// FNUL IS THE LOWER BOUNDARY OF THE ASYMPTOTIC SERIES FOR LARGE FNU.
pub(crate) const MACH: (f64, f64, f64, f64, f64) = {
    let mut k1 = I1MACH[14] as i32;
    let k2 = I1MACH[15] as i32;
    let r1m5 = D1MACH[4];
    let k = if k1.abs() > k2.abs() {
        k2.abs()
    } else {
        k1.abs()
    };
    let elim = 2.303 * (k as f64 * r1m5 - 3.0);
    k1 = (I1MACH[13] - 1.0) as i32;
    let mut aa = r1m5 * k1 as f64;
    let dig = aa.min(18.0);
    aa *= 2.303;
    let tol = D1MACH[3].max(1e-18);
    let alim = elim + (-aa).max(-41.45);
    let rl = 1.2 * dig + 3.0;
    let fnul = 10.0 + 6.0 * (dig - 3.0);
    (tol, elim, alim, rl, fnul)
};

/// Whether `K_fnu(z) ~ gamma(fnu) / 2 (2 / |z|)^fnu` overflows, for `|z| <= tol` and `fnu > 1/2`
/// (only `fnu > 0.95` can overflow as `|z| >= 5e-324`, and the estimate is too large for tiny fnu).
///
/// Unlike in xsf, this uses the overflow threshold of the module docs, and doesn't round a
/// subnormal `|z|` or `|z| / 2`.
fn small_z_k_overflows(z: C64, fnu: f64) -> bool {
    fnu * (LN_2 - z.ln().re) + gamln(fnu) - LN_2 > MAXLOG
}

/// The natural log of `f64::MIN_POSITIVE`.
const MIN_NORMAL_LOG: f64 = (f64::MIN_EXP - 1) as f64 * LN_2;

/// Whether `exp(e)` is on scale, i.e. neither underflows past `exp(-elim)` nor overflows.
///
/// Unlike in xsf, the upper bound is `ln(f64::MAX)` instead of `elim` (overflow threshold).
fn on_scale(e: f64, elim: f64) -> bool {
    (-elim..=MAXLOG).contains(&e)
}

/// The largest estimate of the log of a uniform expansion of I of order `fnu` at `z` that is on
/// scale: that of a value that, times `tol`, doesn't overflow.
///
/// Unlike in xsf, the value then overflows only if it isn't finite once evaluated, as the
/// estimates omit factors (the series, and in the coarse ones about `(2 pi |z|)^(-1/2)`) that can
/// bring it back below `f64::MAX`. That's unless AMOS reports a loss of significance there
/// (`ierr = 3`), as the rounding error of the estimate, about `max(fnu, |z|) eps`, can then
/// reach 1. K keeps `on_scale`, as its refined estimate can miss an overflow, such as of
/// `K_10(-1e-30 i) = -1.9e308`.
fn i_max_log(fnu: f64, z: C64, tol: f64) -> f64 {
    if i_loses_significance(z.norm(), fnu, tol) {
        MAXLOG
    } else {
        MAXLOG - tol.ln()
    }
}

/// The argument-reduction limit used by `besi` and by the I expansion's overflow screen.
pub(super) fn i_loses_significance(az: f64, v: f64, tol: f64) -> bool {
    az.max(v) > (0.5 / tol).min(I1MACH[8] * 0.5).sqrt()
}

/// Whether `exp(e)` is on scale for I, i.e. within `[exp(-elim), exp(emax)]`, where `elim` is
/// the underflow-bound magnitude and `emax` is from `i_max_log`.
fn i_on_scale(e: f64, elim: f64, emax: f64) -> bool {
    (-elim..=emax).contains(&e)
}

/// `exp(e) * css`, for the scale factor `css` of a uniform expansion near the exponent extremes.
///
/// Unlike in xsf, `e` can exceed `ln(f64::MAX)` here (see `i_max_log`), so then it's scaled
/// first.
fn scaled_exp(e: f64, css: f64) -> f64 {
    if e > MAXLOG {
        (e + css.ln()).exp()
    } else {
        e.exp() * css
    }
}

#[rustfmt::skip]
const ZUNHJ_AR: [f64; 14] = [
    1.00000000000000000e+00, 1.04166666666666667e-01, 8.35503472222222222e-02, 1.28226574556327160e-01, //  0
    2.91849026464140464e-01, 8.81627267443757652e-01, 3.32140828186276754e+00, 1.49957629868625547e+01, //  4
    7.89230130115865181e+01, 4.74451538868264323e+02, 3.20749009089066193e+03, 2.40865496408740049e+04, //  8
    1.98923119169509794e+05, 1.79190200777534383e+06,                                                   // 12
];

#[rustfmt::skip]
const ZUNHJ_BR: [f64; 14] = [
    1.00000000000000000e+00,  -1.45833333333333333e-01, -9.87413194444444444e-02, -1.43312053915895062e-01, //  0
    -3.17227202678413548e-01, -9.42429147957120249e-01, -3.51120304082635426e+00, -1.57272636203680451e+01, //  4
    -8.22814390971859444e+01, -4.92355370523670524e+02, -3.31621856854797251e+03, -2.48276742452085896e+04, //  8
    -2.04526587315129788e+05, -1.83844491706820990e+06,                                                     // 12
];

/// Unlike in xsf, this reuses the first 105 coefficients of [`ZUNIK_C`] instead of a copy.
const ZUNHJ_C: &[f64] = ZUNIK_C.split_at(105).0;

#[rustfmt::skip]
const ZUNHJ_ALFA: [f64; 180] = [
    -4.44444444444444444e-03, -9.22077922077922078e-04, -8.84892884892884893e-05, 1.65927687832449737e-04,  //   0
    2.46691372741792910e-04,  2.65995589346254780e-04,  2.61824297061500945e-04,  2.48730437344655609e-04,  //   4
    2.32721040083232098e-04,  2.16362485712365082e-04,  2.00738858762752355e-04,  1.86267636637545172e-04,  //   8
    1.73060775917876493e-04,  1.61091705929015752e-04,  1.50274774160908134e-04,  1.40503497391269794e-04,  //  12
    1.31668816545922806e-04,  1.23667445598253261e-04,  1.16405271474737902e-04,  1.09798298372713369e-04,  //  16
    1.03772410422992823e-04,  9.82626078369363448e-05,  9.32120517249503256e-05,  8.85710852478711718e-05,  //  20
    8.42963105715700223e-05,  8.03497548407791151e-05,  7.66981345359207388e-05,  7.33122157481777809e-05,  //  24
    7.01662625163141333e-05,  6.72375633790160292e-05,  6.93735541354588974e-04,  2.32241745182921654e-04,  //  28
    -1.41986273556691197e-05, -1.16444931672048640e-04, -1.50803558053048762e-04, -1.55121924918096223e-04, //  32
    -1.46809756646465549e-04, -1.33815503867491367e-04, -1.19744975684254051e-04, -1.06184319207974020e-04, //  36
    -9.37699549891194492e-05, -8.26923045588193274e-05, -7.29374348155221211e-05, -6.44042357721016283e-05, //  40
    -5.69611566009369048e-05, -5.04731044303561628e-05, -4.48134868008882786e-05, -3.98688727717598864e-05, //  44
    -3.55400532972042498e-05, -3.17414256609022480e-05, -2.83996793904174811e-05, -2.54522720634870566e-05, //  48
    -2.28459297164724555e-05, -2.05352753106480604e-05, -1.84816217627666085e-05, -1.66519330021393806e-05, //  52
    -1.50179412980119482e-05, -1.35554031379040526e-05, -1.22434746473858131e-05, -1.10641884811308169e-05, //  56
    -3.54211971457743841e-04, -1.56161263945159416e-04, 3.04465503594936410e-05,  1.30198655773242693e-04,  //  60
    1.67471106699712269e-04,  1.70222587683592569e-04,  1.56501427608594704e-04,  1.36339170977445120e-04,  //  64
    1.14886692029825128e-04,  9.45869093034688111e-05,  7.64498419250898258e-05,  6.07570334965197354e-05,  //  68
    4.74394299290508799e-05,  3.62757512005344297e-05,  2.69939714979224901e-05,  1.93210938247939253e-05,  //  72
    1.30056674793963203e-05,  7.82620866744496661e-06,  3.59257485819351583e-06,  1.44040049814251817e-07,  //  76
    -2.65396769697939116e-06, -4.91346867098485910e-06, -6.72739296091248287e-06, -8.17269379678657923e-06, //  80
    -9.31304715093561232e-06, -1.02011418798016441e-05, -1.08805962510592880e-05, -1.13875481509603555e-05, //  84
    -1.17519675674556414e-05, -1.19987364870944141e-05, 3.78194199201772914e-04,  2.02471952761816167e-04,  //  88
    -6.37938506318862408e-05, -2.38598230603005903e-04, -3.10916256027361568e-04, -3.13680115247576316e-04, //  92
    -2.78950273791323387e-04, -2.28564082619141374e-04, -1.75245280340846749e-04, -1.25544063060690348e-04, //  96
    -8.22982872820208365e-05, -4.62860730588116458e-05, -1.72334302366962267e-05, 5.60690482304602267e-06,  // 100
    2.31395443148286800e-05,  3.62642745856793957e-05,  4.58006124490188752e-05,  5.24595294959114050e-05,  // 104
    5.68396208545815266e-05,  5.94349820393104052e-05,  6.06478527578421742e-05,  6.08023907788436497e-05,  // 108
    6.01577894539460388e-05,  5.89199657344698500e-05,  5.72515823777593053e-05,  5.52804375585852577e-05,  // 112
    5.31063773802880170e-05,  5.08069302012325706e-05,  4.84418647620094842e-05,  4.60568581607475370e-05,  // 116
    -6.91141397288294174e-04, -4.29976633058871912e-04, 1.83067735980039018e-04,  6.60088147542014144e-04,  // 120
    8.75964969951185931e-04,  8.77335235958235514e-04,  7.49369585378990637e-04,  5.63832329756980918e-04,  // 124
    3.68059319971443156e-04,  1.88464535514455599e-04,  3.70663057664904149e-05,  -8.28520220232137023e-05, // 128
    -1.72751952869172998e-04, -2.36314873605872983e-04, -2.77966150694906658e-04, -3.02079514155456919e-04, // 132
    -3.12594712643820127e-04, -3.12872558758067163e-04, -3.05678038466324377e-04, -2.93226470614557331e-04, // 136
    -2.77255655582934777e-04, -2.59103928467031709e-04, -2.39784014396480342e-04, -2.20048260045422848e-04, // 140
    -2.00443911094971498e-04, -1.81358692210970687e-04, -1.63057674478657464e-04, -1.45712672175205844e-04, // 144
    -1.29425421983924587e-04, -1.14245691942445952e-04, 1.92821964248775885e-03,  1.35592576302022234e-03,  // 148
    -7.17858090421302995e-04, -2.58084802575270346e-03, -3.49271130826168475e-03, -3.46986299340960628e-03, // 152
    -2.82285233351310182e-03, -1.88103076404891354e-03, -8.89531718383947600e-04, 3.87912102631035228e-06,  // 156
    7.28688540119691412e-04,  1.26566373053457758e-03,  1.62518158372674427e-03,  1.83203153216373172e-03,  // 160
    1.91588388990527909e-03,  1.90588846755546138e-03,  1.82798982421825727e-03,  1.70389506421121530e-03,  // 164
    1.55097127171097686e-03,  1.38261421852276159e-03,  1.20881424230064774e-03,  1.03676532638344962e-03,  // 168
    8.71437918068619115e-04,  7.16080155297701002e-04,  5.72637002558129372e-04,  4.42089819465802277e-04,  // 172
    3.24724948503090564e-04,  2.20342042730246599e-04,  1.28412898401353882e-04,  4.82005924552095464e-05,  // 176
];

#[rustfmt::skip]
const ZUNHJ_BETA: [f64; 210] = [
    1.79988721413553309e-02,  5.59964911064388073e-03,  2.88501402231132779e-03,  1.80096606761053941e-03,  //   0
    1.24753110589199202e-03,  9.22878876572938311e-04,  7.14430421727287357e-04,  5.71787281789704872e-04,  //   4
    4.69431007606481533e-04,  3.93232835462916638e-04,  3.34818889318297664e-04,  2.88952148495751517e-04,  //   8
    2.52211615549573284e-04,  2.22280580798883327e-04,  1.97541838033062524e-04,  1.76836855019718004e-04,  //  12
    1.59316899661821081e-04,  1.44347930197333986e-04,  1.31448068119965379e-04,  1.20245444949302884e-04,  //  16
    1.10449144504599392e-04,  1.01828770740567258e-04,  9.41998224204237509e-05,  8.74130545753834437e-05,  //  20
    8.13466262162801467e-05,  7.59002269646219339e-05,  7.09906300634153481e-05,  6.65482874842468183e-05,  //  24
    6.25146958969275078e-05,  5.88403394426251749e-05,  -1.49282953213429172e-03, -8.78204709546389328e-04, //  28
    -5.02916549572034614e-04, -2.94822138512746025e-04, -1.75463996970782828e-04, -1.04008550460816434e-04, //  32
    -5.96141953046457895e-05, -3.12038929076098340e-05, -1.26089735980230047e-05, -2.42892608575730389e-07, //  36
    8.05996165414273571e-06,  1.36507009262147391e-05,  1.73964125472926261e-05,  1.98672978842133780e-05,  //  40
    2.14463263790822639e-05,  2.23954659232456514e-05,  2.28967783814712629e-05,  2.30785389811177817e-05,  //  44
    2.30321976080909144e-05,  2.28236073720348722e-05,  2.25005881105292418e-05,  2.20981015361991429e-05,  //  48
    2.16418427448103905e-05,  2.11507649256220843e-05,  2.06388749782170737e-05,  2.01165241997081666e-05,  //  52
    1.95913450141179244e-05,  1.90689367910436740e-05,  1.85533719641636667e-05,  1.80475722259674218e-05,  //  56
    5.52213076721292790e-04,  4.47932581552384646e-04,  2.79520653992020589e-04,  1.52468156198446602e-04,  //  60
    6.93271105657043598e-05,  1.76258683069991397e-05,  -1.35744996343269136e-05, -3.17972413350427135e-05, //  64
    -4.18861861696693365e-05, -4.69004889379141029e-05, -4.87665447413787352e-05, -4.87010031186735069e-05, //  68
    -4.74755620890086638e-05, -4.55813058138628452e-05, -4.33309644511266036e-05, -4.09230193157750364e-05, //  72
    -3.84822638603221274e-05, -3.60857167535410501e-05, -3.37793306123367417e-05, -3.15888560772109621e-05, //  76
    -2.95269561750807315e-05, -2.75978914828335759e-05, -2.58006174666883713e-05, -2.41308356761280200e-05, //  80
    -2.25823509518346033e-05, -2.11479656768912971e-05, -1.98200638885294927e-05, -1.85909870801065077e-05, //  84
    -1.74532699844210224e-05, -1.63997823854497997e-05, -4.74617796559959808e-04, -4.77864567147321487e-04, //  88
    -3.20390228067037603e-04, -1.61105016119962282e-04, -4.25778101285435204e-05, 3.44571294294967503e-05,  //  92
    7.97092684075674924e-05,  1.03138236708272200e-04,  1.12466775262204158e-04,  1.13103642108481389e-04,  //  96
    1.08651634848774268e-04,  1.01437951597661973e-04,  9.29298396593363896e-05,  8.40293133016089978e-05,  // 100
    7.52727991349134062e-05,  6.69632521975730872e-05,  5.92564547323194704e-05,  5.22169308826975567e-05,  // 104
    4.58539485165360646e-05,  4.01445513891486808e-05,  3.50481730031328081e-05,  3.05157995034346659e-05,  // 108
    2.64956119950516039e-05,  2.29363633690998152e-05,  1.97893056664021636e-05,  1.70091984636412623e-05,  // 112
    1.45547428261524004e-05,  1.23886640995878413e-05,  1.04775876076583236e-05,  8.79179954978479373e-06,  // 116
    7.36465810572578444e-04,  8.72790805146193976e-04,  6.22614862573135066e-04,  2.85998154194304147e-04,  // 120
    3.84737672879366102e-06,  -1.87906003636971558e-04, -2.97603646594554535e-04, -3.45998126832656348e-04, // 124
    -3.53382470916037712e-04, -3.35715635775048757e-04, -3.04321124789039809e-04, -2.66722723047612821e-04, // 128
    -2.27654214122819527e-04, -1.89922611854562356e-04, -1.55058918599093870e-04, -1.23778240761873630e-04, // 132
    -9.62926147717644187e-05, -7.25178327714425337e-05, -5.22070028895633801e-05, -3.50347750511900522e-05, // 136
    -2.06489761035551757e-05, -8.70106096849767054e-06, 1.13698686675100290e-06,  9.16426474122778849e-06,  // 140
    1.56477785428872620e-05,  2.08223629482466847e-05,  2.48923381004595156e-05,  2.80340509574146325e-05,  // 144
    3.03987774629861915e-05,  3.21156731406700616e-05,  -1.80182191963885708e-03, -2.43402962938042533e-03, // 148
    -1.83422663549856802e-03, -7.62204596354009765e-04, 2.39079475256927218e-04,  9.49266117176881141e-04,  // 152
    1.34467449701540359e-03,  1.48457495259449178e-03,  1.44732339830617591e-03,  1.30268261285657186e-03,  // 156
    1.10351597375642682e-03,  8.86047440419791759e-04,  6.73073208165665473e-04,  4.77603872856582378e-04,  // 160
    3.05991926358789362e-04,  1.60315694594721630e-04,  4.00749555270613286e-05,  -5.66607461635251611e-05, // 164
    -1.32506186772982638e-04, -1.90296187989614057e-04, -2.32811450376937408e-04, -2.62628811464668841e-04, // 168
    -2.82050469867598672e-04, -2.93081563192861167e-04, -2.97435962176316616e-04, -2.96557334239348078e-04, // 172
    -2.91647363312090861e-04, -2.83696203837734166e-04, -2.73512317095673346e-04, -2.61750155806768580e-04, // 176
    6.38585891212050914e-03,  9.62374215806377941e-03,  7.61878061207001043e-03,  2.83219055545628054e-03,  // 180
    -2.09841352012720090e-03, -5.73826764216626498e-03, -7.70804244495414620e-03, -8.21011692264844401e-03, // 184
    -7.65824520346905413e-03, -6.47209729391045177e-03, -4.99132412004966473e-03, -3.45612289713133280e-03, // 188
    -2.01785580014170775e-03, -7.59430686781961401e-04, 2.84173631523859138e-04,  1.10891667586337403e-03,  // 192
    1.72901493872728771e-03,  2.16812590802684701e-03,  2.45357710494539735e-03,  2.61281821058334862e-03,  // 196
    2.67141039656276912e-03,  2.65203073395980430e-03,  2.57411652877287315e-03,  2.45389126236094427e-03,  // 200
    2.30460058071795494e-03,  2.13684837686712662e-03,  1.95896528478870911e-03,  1.77737008679454412e-03,  // 204
    1.59690280765839059e-03,  1.42111975664438546e-03,                                                      // 208
];

#[rustfmt::skip]
const ZUNHJ_GAMA: [f64; 30] = [
    6.29960524947436582e-01, 2.51984209978974633e-01, 1.54790300415655846e-01, 1.10713062416159013e-01, //  0
    8.57309395527394825e-02, 6.97161316958684292e-02, 5.86085671893713576e-02, 5.04698873536310685e-02, //  4
    4.42600580689154809e-02, 3.93720661543509966e-02, 3.54283195924455368e-02, 3.21818857502098231e-02, //  8
    2.94646240791157679e-02, 2.71581677112934479e-02, 2.51768272973861779e-02, 2.34570755306078891e-02, // 12
    2.19508390134907203e-02, 2.06210828235646240e-02, 1.94388240897880846e-02, 1.83810633800683158e-02, // 16
    1.74293213231963172e-02, 1.65685837786612353e-02, 1.57865285987918445e-02, 1.50729501494095594e-02, // 20
    1.44193250839954639e-02, 1.38184805735341786e-02, 1.32643378994276568e-02, 1.27517121970498651e-02, // 24
    1.22761545318762767e-02, 1.18338262398482403e-02,                                                   // 28
];

#[rustfmt::skip]
const ZUNIK_C: [f64; 120] = [
    1.00000000000000000e+00,  -2.08333333333333333e-01, 1.25000000000000000e-01,  3.34201388888888889e-01,  //   0
    -4.01041666666666667e-01, 7.03125000000000000e-02,  -1.02581259645061728e+00, 1.84646267361111111e+00,  //   4
    -8.91210937500000000e-01, 7.32421875000000000e-02,  4.66958442342624743e+00,  -1.12070026162229938e+01, //   8
    8.78912353515625000e+00,  -2.36408691406250000e+00, 1.12152099609375000e-01,  -2.82120725582002449e+01, //  12
    8.46362176746007346e+01,  -9.18182415432400174e+01, 4.25349987453884549e+01,  -7.36879435947963170e+00, //  16
    2.27108001708984375e-01,  2.12570130039217123e+02,  -7.65252468141181642e+02, 1.05999045252799988e+03,  //  20
    -6.99579627376132541e+02, 2.18190511744211590e+02,  -2.64914304869515555e+01, 5.72501420974731445e-01,  //  24
    -1.91945766231840700e+03, 8.06172218173730938e+03,  -1.35865500064341374e+04, 1.16553933368645332e+04,  //  28
    -5.30564697861340311e+03, 1.20090291321635246e+03,  -1.08090919788394656e+02, 1.72772750258445740e+00,  //  32
    2.02042913309661486e+04,  -9.69805983886375135e+04, 1.92547001232531532e+05,  -2.03400177280415534e+05, //  36
    1.22200464983017460e+05,  -4.11926549688975513e+04, 7.10951430248936372e+03,  -4.93915304773088012e+02, //  40
    6.07404200127348304e+00,  -2.42919187900551333e+05, 1.31176361466297720e+06,  -2.99801591853810675e+06, //  44
    3.76327129765640400e+06,  -2.81356322658653411e+06, 1.26836527332162478e+06,  -3.31645172484563578e+05, //  48
    4.52187689813627263e+04,  -2.49983048181120962e+03, 2.43805296995560639e+01,  3.28446985307203782e+06,  //  52
    -1.97068191184322269e+07, 5.09526024926646422e+07,  -7.41051482115326577e+07, 6.63445122747290267e+07,  //  56
    -3.75671766607633513e+07, 1.32887671664218183e+07,  -2.78561812808645469e+06, 3.08186404612662398e+05,  //  60
    -1.38860897537170405e+04, 1.10017140269246738e+02,  -4.93292536645099620e+07, 3.25573074185765749e+08,  //  64
    -9.39462359681578403e+08, 1.55359689957058006e+09,  -1.62108055210833708e+09, 1.10684281682301447e+09,  //  68
    -4.95889784275030309e+08, 1.42062907797533095e+08,  -2.44740627257387285e+07, 2.24376817792244943e+06,  //  72
    -8.40054336030240853e+04, 5.51335896122020586e+02,  8.14789096118312115e+08,  -5.86648149205184723e+09, //  76
    1.86882075092958249e+10,  -3.46320433881587779e+10, 4.12801855797539740e+10,  -3.30265997498007231e+10, //  80
    1.79542137311556001e+10,  -6.56329379261928433e+09, 1.55927986487925751e+09,  -2.25105661889415278e+08, //  84
    1.73951075539781645e+07,  -5.49842327572288687e+05, 3.03809051092238427e+03,  -1.46792612476956167e+10, //  88
    1.14498237732025810e+11,  -3.99096175224466498e+11, 8.19218669548577329e+11,  -1.09837515608122331e+12, //  92
    1.00815810686538209e+12,  -6.45364869245376503e+11, 2.87900649906150589e+11,  -8.78670721780232657e+10, //  96
    1.76347306068349694e+10,  -2.16716498322379509e+09, 1.43157876718888981e+08,  -3.87183344257261262e+06, // 100
    1.82577554742931747e+04,  2.86464035717679043e+11,  -2.40629790002850396e+12, 9.10934118523989896e+12,  // 104
    -2.05168994109344374e+13, 3.05651255199353206e+13,  -3.16670885847851584e+13, 2.33483640445818409e+13,  // 108
    -1.23204913055982872e+13, 4.61272578084913197e+12,  -1.19655288019618160e+12, 2.05914503232410016e+11,  // 112
    -2.18229277575292237e+10, 1.24700929351271032e+09,  -2.91883881222208134e+07, 1.18838426256783253e+05,  // 116
];

#[rustfmt::skip]
const DGAMLN_GLN: [f64; 100] = [
    0.00000000000000000e+00, 0.00000000000000000e+00, 6.93147180559945309e-01, 1.79175946922805500e+00, //   0
    3.17805383034794562e+00, 4.78749174278204599e+00, 6.57925121201010100e+00, 8.52516136106541430e+00, //   4
    1.06046029027452502e+01, 1.28018274800814696e+01, 1.51044125730755153e+01, 1.75023078458738858e+01, //   8
    1.99872144956618861e+01, 2.25521638531234229e+01, 2.51912211827386815e+01, 2.78992713838408916e+01, //  12
    3.06718601060806728e+01, 3.35050734501368889e+01, 3.63954452080330536e+01, 3.93398841871994940e+01, //  16
    4.23356164607534850e+01, 4.53801388984769080e+01, 4.84711813518352239e+01, 5.16066755677643736e+01, //  20
    5.47847293981123192e+01, 5.80036052229805199e+01, 6.12617017610020020e+01, 6.45575386270063311e+01, //  24
    6.78897431371815350e+01, 7.12570389671680090e+01, 7.46582363488301644e+01, 7.80922235533153106e+01, //  28
    8.15579594561150372e+01, 8.50544670175815174e+01, 8.85808275421976788e+01, 9.21361756036870925e+01, //  32
    9.57196945421432025e+01, 9.93306124547874269e+01, 1.02968198614513813e+02, 1.06631760260643459e+02, //  36
    1.10320639714757395e+02, 1.14034211781461703e+02, 1.17771881399745072e+02, 1.21533081515438634e+02, //  40
    1.25317271149356895e+02, 1.29123933639127215e+02, 1.32952575035616310e+02, 1.36802722637326368e+02, //  44
    1.40673923648234259e+02, 1.44565743946344886e+02, 1.48477766951773032e+02, 1.52409592584497358e+02, //  48
    1.56360836303078785e+02, 1.60331128216630907e+02, 1.64320112263195181e+02, 1.68327445448427652e+02, //  52
    1.72352797139162802e+02, 1.76395848406997352e+02, 1.80456291417543771e+02, 1.84533828861449491e+02, //  56
    1.88628173423671591e+02, 1.92739047287844902e+02, 1.96866181672889994e+02, 2.01009316399281527e+02, //  60
    2.05168199482641199e+02, 2.09342586752536836e+02, 2.13532241494563261e+02, 2.17736934113954227e+02, //  64
    2.21956441819130334e+02, 2.26190548323727593e+02, 2.30439043565776952e+02, 2.34701723442818268e+02, //  68
    2.38978389561834323e+02, 2.43268849002982714e+02, 2.47572914096186884e+02, 2.51890402209723194e+02, //  72
    2.56221135550009525e+02, 2.60564940971863209e+02, 2.64921649798552801e+02, 2.69291097651019823e+02, //  76
    2.73673124285693704e+02, 2.78067573440366143e+02, 2.82474292687630396e+02, 2.86893133295426994e+02, //  80
    2.91323950094270308e+02, 2.95766601350760624e+02, 3.00220948647014132e+02, 3.04686856765668715e+02, //  84
    3.09164193580146922e+02, 3.13652829949879062e+02, 3.18152639620209327e+02, 3.22663499126726177e+02, //  88
    3.27185287703775217e+02, 3.31717887196928473e+02, 3.36261181979198477e+02, 3.40815058870799018e+02, //  92
    3.45379407062266854e+02, 3.49954118040770237e+02, 3.54539085519440809e+02, 3.59134205369575399e+02, //  96
];

#[rustfmt::skip]
const DGAMLN_CF: [f64; 22] = [
    8.33333333333333333e-02, -2.77777777777777778e-03, 7.93650793650793651e-04, -5.95238095238095238e-04, //  0
    8.41750841750841751e-04, -1.91752691752691753e-03, 6.41025641025641026e-03, -2.95506535947712418e-02, //  4
    1.79644372368830573e-01, -1.39243221690590112e+00, 1.34028640441683920e+01, -1.56848284626002017e+02, //  8
    2.19310333333333333e+03, -3.61087712537249894e+04, 6.91472268851313067e+05, -1.52382215394074162e+07, // 12
    3.82900751391414141e+08, -1.08822660357843911e+10, 3.47320283765002252e+11, -1.23696021422692745e+13, // 16
    4.88788064793079335e+14, -2.13203339609193739e+16,                                                    // 20
];

fn acai(
    z: C64,
    fnu: f64,
    kode: i32,
    mr: i32,
    n: i32,
    y: &mut [C64],
    rl: f64,
    tol: f64,
    elim: f64,
    alim: f64,
) -> i32 {
    //***BEGIN PROLOGUE  ZACAI
    //***REFER TO  ZAIRY
    //
    //     ZACAI APPLIES THE ANALYTIC CONTINUATION FORMULA
    //
    //         K(FNU,ZN*EXP(MP))=K(FNU,ZN)*EXP(-MP*FNU) - MP*I(FNU,ZN)
    //                 MP=PI*MR*std::complex<double>(0.0,1.0)
    //
    //     TO CONTINUE THE K FUNCTION FROM THE RIGHT HALF TO THE LEFT
    //     HALF Z PLANE FOR USE WITH ZAIRY WHERE FNU=1/3 OR 2/3 AND N=1.
    //     ZACAI IS THE SAME AS ZACON WITH THE PARTS FOR LARGER ORDERS AND
    //     RECURRENCE REMOVED. A RECURSIVE CALL TO ZACON CAN RESULT IF ZACON
    //     IS CALLED FROM ZAIRY.
    //
    //***ROUTINES CALLED  ZASYI,ZBKNU,ZMLRI,ZSERI,ZS1S2,D1MACH,AZABS
    //***END PROLOGUE  ZACAI

    let mut cy = [C64::ZERO; 2];
    let mut cpn: f64;
    let mut spn: f64;
    let mut nw: i32;
    let pi: f64 = 3.14159265358979324;
    let mut nz: i32 = 0;
    let zn = -z;
    let az = z.norm();
    let nn = n;
    let dfnu = fnu + f64::from(n - 1);
    if (az > 2.0) && (az * az * 0.25 > dfnu + 1.0) {
        /* 20 */
        if az >= rl {
            //
            // ASYMPTOTIC EXPANSION FOR LARGE Z FOR THE I FUNCTION
            //
            nw = asyi(zn, fnu, kode, nn, y, rl, tol, elim, alim);
        } else {
            //
            // MILLER ALGORITHM NORMALIZED BY THE SERIES FOR THE I FUNCTION
            //
            nw = mlri(zn, fnu, kode, nn, y, tol);
        }
        if nw < 0 {
            nz = -1;
            if nw == -2 {
                nz = -2;
            }
            return nz;
        }
    } else {
        //
        // POWER SERIES FOR THE I FUNCTION
        //
        seri(zn, fnu, kode, nn, y, tol, elim, alim);
    }
    /* 40 */
    //
    // ANALYTIC CONTINUATION TO THE LEFT HALF PLANE FOR THE K FUNCTION
    //
    nw = bknu(zn, fnu, kode, 1, &mut cy, tol, elim, alim);
    // Unlike in xsf: K underflow (see the module docs).
    if nw < 0 {
        nz = -1;
        if nw == -2 {
            nz = -2;
        }
        return nz;
    }
    let fmr = f64::from(mr);
    let sgn = if fmr < 0.0 { pi } else { -pi };
    let mut csgn = c64(0.0, sgn);
    if kode != 1 {
        let yy = -zn.im;
        cpn = yy.cos();
        spn = yy.sin();
        csgn *= c64(cpn, spn);
    }
    //
    // CALCULATE CSPN=EXP(FNU*PI*I) TO MINIMIZE LOSSES OF SIGNIFICANCE
    // WHEN FNU IS LARGE
    //
    let inu = fnu as i32;
    let arg = (fnu - f64::from(inu)) * sgn;
    cpn = arg.cos();
    spn = arg.sin();
    let mut cspn = c64(cpn, spn);
    cspn = neg_if_odd(inu, cspn);
    let mut c1 = cy[0];
    let mut c2 = y[0];
    if kode != 1 {
        let mut iuf = 0;
        nw = s1s2(zn, &mut c1, &mut c2, &mut iuf);
        nz += nw;
    }
    // Unlike in xsf: pi I overflow (see the module docs).
    let ci = csgn * c2;
    if !ci.is_finite() {
        return -1;
    }
    y[0] = cspn * c1 + ci;
    nz
}

fn acon(
    z: C64,
    fnu: f64,
    kode: i32,
    mr: i32,
    n: i32,
    y: &mut [C64],
    rl: f64,
    fnul: f64,
    tol: f64,
    elim: f64,
    alim: f64,
) -> i32 {
    //***BEGIN PROLOGUE  ZACON
    //***REFER TO  ZBESK,ZBESH
    //
    //     ZACON APPLIES THE ANALYTIC CONTINUATION FORMULA
    //
    //         K(FNU,ZN*EXP(MP))=K(FNU,ZN)*EXP(-MP*FNU) - MP*I(FNU,ZN)
    //                 MP=PI*MR*std::complex<double>(0.0,1.0)
    //
    //     TO CONTINUE THE K FUNCTION FROM THE RIGHT HALF TO THE LEFT
    //     HALF Z PLANE
    //
    //***ROUTINES CALLED  ZBINU,ZBKNU,ZS1S2,D1MACH,AZABS,ZMLT
    //***END PROLOGUE  ZACON

    let mut sc1: C64;
    let mut sc2 = C64::ZERO;
    let mut st: C64;
    let mut nw: i32;
    let mut nz: i32;
    let pi: f64 = 3.14159265358979324;
    let mut cy = [C64::ZERO; 2];
    let mut css = [C64::ZERO; 3];
    let mut csr = [C64::ZERO; 3];
    let mut bry = [0.0_f64; 3];

    nz = 0;
    let zn = -z;
    let mut nn = n;
    nw = binu(zn, fnu, kode, nn, y, rl, fnul, tol, elim, alim);
    if nw >= 0 {
        //
        // ANALYTIC CONTINUATION TO THE LEFT HALF PLANE FOR THE K FUNCTION
        //
        nn = if n > 2 { 2 } else { n };
        nw = bknu(zn, fnu, kode, nn, &mut cy, tol, elim, alim);
        // Unlike in xsf: K underflow for n <= 2 (see the module docs), as the recurrence below
        // needs K for n > 2.
        if nw == 0 || (nw > 0 && n <= 2) {
            let mut s1 = cy[0];
            let fmr = f64::from(mr);
            let sgn = if fmr < 0.0 { pi } else { -pi };
            let mut csgn = c64(0.0, sgn);
            if kode != 1 {
                let yy = -zn.im;
                csgn *= C64::cis(yy);
            }
            let inu = fnu as i32;
            let arg = (fnu - f64::from(inu)) * sgn;
            let mut cspn = C64::cis(arg);
            cspn = neg_if_odd(inu, cspn);
            let mut iuf = 0;
            let mut c1 = s1;
            let mut c2 = y[0];
            let ascle = 1e3 * D1MACH[0] / tol;
            if kode != 1 {
                nw = s1s2(zn, &mut c1, &mut c2, &mut iuf);
                nz += nw;
                sc1 = c1;
            }
            // Unlike in xsf: pi I overflow (see the module docs).
            let ci = csgn * c2;
            if !ci.is_finite() {
                return -1;
            }
            y[0] = cspn * c1 + ci;
            if n == 1 {
                return nz;
            }
            cspn = -cspn;
            let mut s2 = cy[1];
            c1 = s2;
            c2 = y[1];
            if kode != 1 {
                nw = s1s2(zn, &mut c1, &mut c2, &mut iuf);
                nz += nw;
                sc2 = c1;
            }
            let ci = csgn * c2;
            if !ci.is_finite() {
                return -1;
            }
            y[1] = cspn * c1 + ci;
            if n == 2 {
                return nz;
            }
            cspn = -cspn;
            let rz = 2.0 / zn;
            let mut ck = (fnu + 1.0) * rz;
            //
            // SCALE NEAR EXPONENT EXTREMES DURING RECURRENCE ON K FUNCTIONS
            //
            let cscl = c64(1.0 / tol, 0.0);
            let cscr = c64(tol, 0.0);
            css[0] = cscl;
            css[1] = C64::ONE;
            css[2] = cscr;
            csr[0] = cscr;
            csr[1] = C64::ONE;
            csr[2] = cscl;
            bry[0] = ascle;
            bry[1] = 1.0 / ascle;
            bry[2] = D1MACH[1];
            let as2 = s2.norm();
            let mut kflag: i32 = 2;
            if as2 <= bry[0] {
                kflag = 1;
            } else if as2 >= bry[1] {
                kflag = 3;
            }
            let mut bscle = bry[(kflag - 1) as usize];
            s1 *= css[(kflag - 1) as usize];
            s2 *= css[(kflag - 1) as usize];
            let mut cs = csr[(kflag - 1) as usize];
            for i in 3..=n {
                st = s2;
                s2 = ck * s2 + s1;
                s1 = st;
                c1 = s2 * cs;
                st = c1;
                c2 = y[(i - 1) as usize];
                if kode != 1 && iuf >= 0 {
                    nw = s1s2(zn, &mut c1, &mut c2, &mut iuf);
                    nz += nw;
                    sc1 = sc2;
                    sc2 = c1;
                    if iuf == 3 {
                        iuf = -4;
                        s1 = sc1 * css[(kflag - 1) as usize];
                        s2 = sc2 * css[(kflag - 1) as usize];
                        st = sc2;
                    }
                }
                y[(i - 1) as usize] = cspn * c1 + csgn * c2;
                ck += rz;
                cspn = -cspn;
                if kflag < 3 {
                    let c1r = c1.re.abs();
                    let c1i = c1.im.abs();
                    let c1m = c1r.max(c1i);
                    if c1m > bscle {
                        kflag += 1;
                        bscle = bry[(kflag - 1) as usize];
                        s1 *= cs;
                        s2 = st;
                        s1 *= css[(kflag - 1) as usize];
                        s2 *= css[(kflag - 1) as usize];
                        cs = csr[(kflag - 1) as usize];
                    }
                }
            }
            return nz;
        }
    }
    nz = -1;
    if nw == -2 {
        nz = -2;
    }
    nz
}

pub(crate) fn airy(mut z: C64, id: i32, kode: i32, nz: &mut i32, ierr: &mut i32) -> C64 {
    //***BEGIN PROLOGUE  ZAIRY
    //***DATE WRITTEN   830501   (YYMMDD)
    //***REVISION DATE  890801   (YYMMDD)
    //***CATEGORY NO.  B5K
    //***KEYWORDS  AIRY FUNCTION,BESSEL FUNCTIONS OF ORDER ONE THIRD
    //***AUTHOR  AMOS, DONALD E., SANDIA NATIONAL LABORATORIES
    //***PURPOSE  TO COMPUTE AIRY FUNCTIONS AI(Z) AND DAI(Z) FOR COMPLEX Z
    //***DESCRIPTION
    //
    //                      ***A DOUBLE PRECISION ROUTINE***
    //         ON KODE=1, ZAIRY COMPUTES THE COMPLEX AIRY FUNCTION AI(Z) OR
    //         ITS DERIVATIVE DAI(Z)/DZ ON ID=0 OR ID=1 RESPECTIVELY. ON
    //         KODE=2, A SCALING OPTION CEXP(ZTA)*AI(Z) OR CEXP(ZTA)*
    //         DAI(Z)/DZ IS PROVIDED TO REMOVE THE EXPONENTIAL DECAY IN
    //         -PI/3.LT.ARG(Z).LT.PI/3 AND THE EXPONENTIAL GROWTH IN
    //         PI/3.LT.ABS(ARG(Z)).LT.PI WHERE ZTA=(2/3)*Z*CSQRT(Z).
    //
    //         WHILE THE AIRY FUNCTIONS AI(Z) AND DAI(Z)/DZ ARE ANALYTIC IN
    //         THE WHOLE Z PLANE, THE CORRESPONDING SCALED FUNCTIONS DEFINED
    //         FOR KODE=2 HAVE A CUT ALONG THE NEGATIVE REAL AXIS.
    //         DEFINITIONS AND NOTATION ARE FOUND IN THE NBS HANDBOOK OF
    //         MATHEMATICAL FUNCTIONS (REF. 1).
    //
    //         INPUT      ZR,ZI ARE DOUBLE PRECISION
    //           ZR,ZI  - Z=std::complex<double>(ZR,ZI)
    //           ID     - ORDER OF DERIVATIVE, ID=0 OR ID=1
    //           KODE   - A PARAMETER TO INDICATE THE SCALING OPTION
    //                    KODE= 1  RETURNS
    //                             AI=AI(Z)                ON ID=0 OR
    //                             AI=DAI(Z)/DZ            ON ID=1
    //                        = 2  RETURNS
    //                             AI=CEXP(ZTA)*AI(Z)       ON ID=0 OR
    //                             AI=CEXP(ZTA)*DAI(Z)/DZ   ON ID=1 WHERE
    //                             ZTA=(2/3)*Z*CSQRT(Z)
    //
    //         OUTPUT     AIR,AII ARE DOUBLE PRECISION
    //           AIR,AII- COMPLEX ANSWER DEPENDING ON THE CHOICES FOR ID AND
    //                    KODE
    //           NZ     - UNDERFLOW INDICATOR
    //                    NZ= 0   , NORMAL RETURN
    //                    NZ= 1   , AI=std::complex<double>(0.0D0,0.0D0) DUE TO UNDERFLOW IN
    //                              -PI/3.LT.ARG(Z).LT.PI/3 ON KODE=1
    //           IERR   - ERROR FLAG
    //                    IERR=0, NORMAL RETURN - COMPUTATION COMPLETED
    //                    IERR=1, INPUT ERROR   - NO COMPUTATION
    //                    IERR=2, OVERFLOW      - NO COMPUTATION, REAL(ZTA)
    //                            TOO LARGE ON KODE=1
    //                    IERR=3, CABS(Z) LARGE      - COMPUTATION COMPLETED
    //                            LOSSES OF SIGNIFCANCE BY ARGUMENT REDUCTION
    //                            PRODUCE LESS THAN HALF OF MACHINE ACCURACY
    //                    IERR=4, CABS(Z) TOO LARGE  - NO COMPUTATION
    //                            COMPLETE LOSS OF ACCURACY BY ARGUMENT
    //                            REDUCTION
    //                    IERR=5, ERROR              - NO COMPUTATION,
    //                            ALGORITHM TERMINATION CONDITION NOT MET
    //
    //***LONG DESCRIPTION
    //
    //         AI AND DAI ARE COMPUTED FOR CABS(Z).GT.1.0 FROM THE K BESSEL
    //         FUNCTIONS BY
    //
    //            AI(Z)=C*SQRT(Z)*K(1/3,ZTA) , DAI(Z)=-C*Z*K(2/3,ZTA)
    //                           C=1.0/(PI*SQRT(3.0))
    //                            ZTA=(2/3)*Z**(3/2)
    //
    //         WITH THE POWER SERIES FOR CABS(Z).LE.1.0.
    //
    //         IN MOST COMPLEX VARIABLE COMPUTATION, ONE MUST EVALUATE ELE-
    //         MENTARY FUNCTIONS. WHEN THE MAGNITUDE OF Z IS LARGE, LOSSES
    //         OF SIGNIFICANCE BY ARGUMENT REDUCTION OCCUR. CONSEQUENTLY, IF
    //         THE MAGNITUDE OF ZETA=(2/3)*Z**1.5 EXCEEDS U1=SQRT(0.5/UR),
    //         THEN LOSSES EXCEEDING HALF PRECISION ARE LIKELY AND AN ERROR
    //         FLAG IERR=3 IS TRIGGERED WHERE UR=DMAX1(D1MACH(4),1.0D-18) IS
    //         DOUBLE PRECISION UNIT ROUNDOFF LIMITED TO 18 DIGITS PRECISION.
    //         ALSO, IF THE MAGNITUDE OF ZETA IS LARGER THAN U2=0.5/UR, THEN
    //         ALL SIGNIFICANCE IS LOST AND IERR=4. IN ORDER TO USE THE INT
    //         FUNCTION, ZETA MUST BE FURTHER RESTRICTED NOT TO EXCEED THE
    //         LARGEST INTEGER, U3=I1MACH(9). THUS, THE MAGNITUDE OF ZETA
    //         MUST BE RESTRICTED BY MIN(U2,U3). ON 32 BIT MACHINES, U1,U2,
    //         AND U3 ARE APPROXIMATELY 2.0E+3, 4.2E+6, 2.1E+9 IN SINGLE
    //         PRECISION ARITHMETIC AND 1.3E+8, 1.8E+16, 2.1E+9 IN DOUBLE
    //         PRECISION ARITHMETIC RESPECTIVELY. THIS MAKES U2 AND U3 LIMIT-
    //         ING IN THEIR RESPECTIVE ARITHMETICS. THIS MEANS THAT THE MAG-
    //         NITUDE OF Z CANNOT EXCEED 3.1E+4 IN SINGLE AND 2.1E+6 IN
    //         DOUBLE PRECISION ARITHMETIC. THIS ALSO MEANS THAT ONE CAN
    //         EXPECT TO RETAIN, IN THE WORST CASES ON 32 BIT MACHINES,
    //         NO DIGITS IN SINGLE PRECISION AND ONLY 7 DIGITS IN DOUBLE
    //         PRECISION ARITHMETIC. SIMILAR CONSIDERATIONS HOLD FOR OTHER
    //         MACHINES.
    //
    //         THE APPROXIMATE RELATIVE ERROR IN THE MAGNITUDE OF A COMPLEX
    //         BESSEL FUNCTION CAN BE EXPRESSED BY P*10**S WHERE P=MAX(UNIT
    //         ROUNDOFF,1.0E-18) IS THE NOMINAL PRECISION AND 10**S REPRE-
    //         SENTS THE INCREASE IN ERROR DUE TO ARGUMENT REDUCTION IN THE
    //         ELEMENTARY FUNCTIONS. HERE, S=MAX(1,ABS(LOG10(CABS(Z))),
    //         ABS(LOG10(FNU))) APPROXIMATELY (I.E. S=MAX(1,ABS(EXPONENT OF
    //         CABS(Z),ABS(EXPONENT OF FNU)) ). HOWEVER, THE PHASE ANGLE MAY
    //         HAVE ONLY ABSOLUTE ACCURACY. THIS IS MOST LIKELY TO OCCUR WHEN
    //         ONE COMPONENT (IN ABSOLUTE VALUE) IS LARGER THAN THE OTHER BY
    //         SEVERAL ORDERS OF MAGNITUDE. IF ONE COMPONENT IS 10**K LARGER
    //         THAN THE OTHER, THEN ONE CAN EXPECT ONLY MAX(ABS(LOG10(P))-K,
    //         0) SIGNIFICANT DIGITS; OR, STATED ANOTHER WAY, WHEN K EXCEEDS
    //         THE EXPONENT OF P, NO SIGNIFICANT DIGITS REMAIN IN THE SMALLER
    //         COMPONENT. HOWEVER, THE PHASE ANGLE RETAINS ABSOLUTE ACCURACY
    //         BECAUSE, IN COMPLEX ARITHMETIC WITH PRECISION P, THE SMALLER
    //         COMPONENT WILL NOT (AS A RULE) DECREASE BELOW P TIMES THE
    //         MAGNITUDE OF THE LARGER COMPONENT. IN THESE EXTREME CASES,
    //         THE PRINCIPAL PHASE ANGLE IS ON THE ORDER OF +P, -P, PI/2-P,
    //         OR -PI/2+P.
    //
    //***REFERENCES  HANDBOOK OF MATHEMATICAL FUNCTIONS BY M. ABRAMOWITZ
    //                 AND I. A. STEGUN, NBS AMS SERIES 55, U.S. DEPT. OF
    //                 COMMERCE, 1955.
    //
    //               COMPUTATION OF BESSEL FUNCTIONS OF COMPLEX ARGUMENT
    //                 AND LARGE ORDER BY D. E. AMOS, SAND83-0643, MAY, 1983
    //
    //               A SUBROUTINE PACKAGE FOR BESSEL FUNCTIONS OF A COMPLEX
    //                 ARGUMENT AND NONNEGATIVE ORDER BY D. E. AMOS, SAND85-
    //                 1018, MAY, 1985
    //
    //               A PORTABLE PACKAGE FOR BESSEL FUNCTIONS OF A COMPLEX
    //                 ARGUMENT AND NONNEGATIVE ORDER BY D. E. AMOS, TRANS.
    //                 MATH. SOFTWARE, 1986
    //
    //***ROUTINES CALLED  ZACAI,ZBKNU,AZEXP,AZSQRT,I1MACH,D1MACH
    //***END PROLOGUE  ZAIRY

    let mut ai: C64;
    let mut cy = [C64::ZERO; 1];
    let mut s1: C64;
    let mut s2: C64;
    let mut zta: C64;
    let mut aa: f64;
    let mut ak: f64;
    let mut bk: f64;
    let ck: f64;
    let tth: f64 = 2.0 / 3.0;
    let c1: f64 = 0.35502805388781723926; /* 1/(Gamma(2/3) * 3**(2/3)) */
    let c2: f64 = 0.25881940379280679841; /* 1/(Gamma(1/3) * 3**(1/3)) */
    let coef: f64 = 0.18377629847393068317; /* 1 / (sqrt(3) * PI)        */

    *ierr = 0;
    *nz = 0;
    ai = C64::ZERO;
    if !(0..=1).contains(&id) {
        *ierr = 1;
    }
    if !(1..=2).contains(&kode) {
        *ierr = 1;
    }
    if *ierr != 0 {
        return C64::ZERO;
    }
    if z.is_real() {
        z = c64(z.re, 0.0);
    }
    let az = z.norm();
    let tol = D1MACH[3];
    let fid = f64::from(id);

    if az <= 1.0 {
        //
        // POWER SERIES FOR ABS(Z) <= 1.
        //
        s1 = C64::ONE;
        s2 = C64::ONE;
        if az < tol {
            aa = 1e3 * D1MACH[0];
            s1 = C64::ZERO;
            if id != 1 {
                if az > aa {
                    s1 = c2 * z;
                }
                ai = c1 - s1;
                return ai;
            }
            ai = c64(-c2, 0.0);
            aa = aa.sqrt();
            if az > aa {
                s1 = z * z * 0.5;
            }
            ai += s1 * c1;
            return ai;
        }
        aa = az * az;
        if aa >= tol / az {
            let mut trm1 = C64::ONE;
            let mut trm2 = C64::ONE;
            let mut atrm: f64 = 1.0;
            let z3 = z * z * z;
            let az3 = az * aa;
            ak = 2.0 + fid;
            bk = 3.0 - fid - fid;
            ck = 4.0 - fid;
            let dk = 3.0 + fid + fid;
            let mut d1 = ak * dk;
            let mut d2 = bk * ck;
            let mut ad = if d1 > d2 { d2 } else { d1 };
            ak = 24.0 + 9.0 * fid;
            bk = 30.0 - 9.0 * fid;
            for _k in 1..26 {
                trm1 *= z3 / d1;
                s1 += trm1;
                trm2 *= z3 / d2;
                s2 += trm2;
                atrm *= az3 / ad;
                d1 += ak;
                d2 += bk;
                ad = if d1 > d2 { d2 } else { d1 };
                if atrm < tol * ad {
                    break;
                }
                ak += 18.0;
                bk += 18.0;
            }
        }
        if id != 1 {
            ai = s1 * c1 - z * s2 * c2;
            if kode == 1 {
                return ai;
            }
            zta = z * z.sqrt() * tth;
            ai *= zta.exp();
            return ai;
        }
        ai = -s2 * c2;
        if az > tol {
            ai += z * z * s1 * c1 / (1.0 + fid);
        }
        if kode == 1 {
            return ai;
        }
        zta = z * z.sqrt() * tth;
        return ai * zta.exp();
    }
    //
    // CASE FOR ABS(Z) > 1.0
    //
    let fnu = (1.0 + fid) / 3.0;
    let (_, elim, alim, rl, _) = MACH;
    let alaz = az.ln();
    //
    // TEST FOR RANGE
    //
    aa = 0.5 / tol;
    let bb = I1MACH[8] * 0.5;
    aa = if aa > bb { bb } else { aa };
    aa = aa.powf(tth);
    // As in besj and besh: for abs(zeta) > 0.5 / tol, with zeta = 2/3 z**1.5, all significance is
    // lost by argument reduction. The INT_MAX / 2 in aa is not needed here, since z is never
    // converted to int.
    if az > (0.5 / tol).powf(tth) {
        *ierr = 4;
        *nz = 0;
        return C64::ZERO;
    }
    aa = aa.sqrt();
    if az > aa {
        *ierr = 3;
    }
    let csq = z.sqrt();
    zta = z * csq * tth;
    //
    // RE(ZTA) <= 0 WHEN RE(Z) < 0, ESPECIALLY WHEN IM(Z) IS SMALL
    //
    let mut iflag = 0;
    let mut sfac = 1.0;
    let zi = z.im;
    let zr = z.re;
    ak = zta.im;
    if zr < 0.0 {
        bk = zta.re;
        ck = -bk.abs();
        zta = c64(ck, ak);
    }
    if (zi == 0.0) && (zr <= 0.0) {
        zta = c64(0.0, ak);
    }
    aa = zta.re;
    if (aa < 0.0) || (zr <= 0.0) {
        if kode != 2 {
            //
            // OVERFLOW TEST
            //
            if aa <= -alim {
                // Unlike in xsf: overflow threshold (see the module docs), as the result is scaled
                // by sfac, of ln|2 √π Ai(z)| ~ -Re(zta) - ln|z| / 4 (+ ln|z| / 4 for Ai').
                aa = -aa + if id == 1 { 0.25 } else { -0.25 } * alaz;
                iflag = 1;
                sfac = tol;
                if aa > MAXLOG {
                    /* 270 */
                    *nz = 0;
                    *ierr = 2;
                    return ai;
                }
            }
        }
        //
        // CBKNU AND CACAI RETURN EXP(ZTA)*K(FNU,ZTA) ON KODE=2
        //
        let mut mr = 1;
        if zi < 0.0 {
            mr = -1;
        }
        let nn = acai(zta, fnu, kode, mr, 1, &mut cy, rl, tol, elim, alim);
        if nn < 0 {
            if nn == -1 {
                *nz = 0;
                *ierr = 2;
                return C64::ZERO;
            }
            *nz = 0;
            *ierr = 5;
            return C64::ZERO;
        }
        *nz += nn;
    } else {
        if kode != 2 {
            //
            // UNDERFLOW TEST
            //
            if aa >= alim {
                aa = -aa - 0.25 * alaz;
                iflag = 2;
                sfac = 1.0 / tol;
                if aa < -elim {
                    *nz = 1;
                    return C64::ZERO;
                }
            }
        }
        *nz = bknu(zta, fnu, kode, 1, &mut cy, tol, elim, alim);
    }
    s1 = cy[0] * coef;

    if iflag == 0 {
        if id != 1 {
            return csq * s1;
        }
        return -z * s1;
    }
    s1 *= sfac;
    if id != 1 {
        s1 *= csq;
        return s1 / sfac;
    }
    s1 *= -z;
    s1 / sfac
}

/// The sums `(Σ (-1)^k a_k(v) / z^k, Σ a_k(v) / z^k)` of the large-argument expansions of I and K
/// (DLMF 10.40.1, 10.40.2), for `fdn = 4 v^2`, or `None` if they don't converge.
fn large_argument_sums(fdn: f64, z: C64, rl: f64, tol: f64) -> Option<(C64, C64)> {
    // WHEN Z IS IMAGINARY, THE ERROR TEST MUST BE MADE RELATIVE TO THE FIRST RECIPROCAL POWER SINCE
    // THIS IS THE LEADING TERM OF THE EXPANSION FOR THE IMAGINARY PART.
    let ez = z * 8.0;
    let aez = 8.0 * z.norm();
    let s = tol / aez;
    let jl = (rl + rl) as i32 + 2;
    let mut sqk = fdn - 1.0;
    let atol = s * sqk.abs();
    let mut sgn: f64 = 1.0;
    let mut cs1 = C64::ONE;
    let mut cs2 = C64::ONE;
    let mut ck = C64::ONE;
    let mut ak: f64 = 0.0;
    let mut aa: f64 = 1.0;
    let mut bb = aez;
    let mut dk = ez;
    // C++: `j = 1; for (j = 1; j < (jl + 1); j++) { ... }` (j is used after the loop)
    let mut j = 1;
    while j < (jl + 1) {
        // Unlike in xsf, use real division on the imaginary axis.
        ck *= if z.re == 0.0 {
            c64(0.0, -sqk / dk.im)
        } else {
            sqk / dk
        };
        cs2 += ck;
        sgn = -sgn;
        cs1 += ck * sgn;
        dk += ez;
        aa *= sqk.abs() / bb;
        bb += aez;
        ak += 8.0;
        sqk -= ak;
        if aa <= atol {
            break;
        }
        j += 1;
    }
    (j != (jl + 1) || !(aa > atol)).then_some((cs1, cs2))
}

fn asyi(
    z: C64,
    fnu: f64,
    kode: i32,
    n: i32,
    y: &mut [C64],
    rl: f64,
    tol: f64,
    elim: f64,
    alim: f64,
) -> i32 {
    //***BEGIN PROLOGUE  ZASYI
    //***REFER TO  ZBESI,ZBESK
    //
    //     ZASYI COMPUTES THE I BESSEL FUNCTION FOR REAL(Z).GE.0.0 BY
    //     MEANS OF THE ASYMPTOTIC EXPANSION FOR LARGE CABS(Z) IN THE
    //     REGION CABS(Z).GT.MAX(RL,FNU*FNU/2). NZ=0 IS A NORMAL RETURN.
    //     NZ.LT.0 INDICATES AN OVERFLOW ON KODE=1.
    //
    //***ROUTINES CALLED  D1MACH,AZABS,ZDIV,AZEXP,ZMLT,AZSQRT
    //***END PROLOGUE  ZASYI

    let mut ak: f64;
    let pi: f64 = 3.14159265358979324;
    let rpi: f64 = 0.159154943091895336; /* (1 / pi) */
    let nz = 0;
    let x = z.re;
    let arm = 1e3 * D1MACH[0];
    let rtr1 = arm.sqrt();
    let il = if n > 2 { 2 } else { n };
    let dfnu = fnu + f64::from(n - il);
    // OVERFLOW TEST
    let mut ak1 = (rpi / z).sqrt();
    let mut cz = z;
    if kode == 2 {
        cz = c64(0.0, z.im);
    }
    let acz = cz.re;
    // Unlike in xsf, there's no overflow test for n <= 2, as exp(cz) is then applied last if it
    // overflows (below), so that only an overflow of I_fnu(z) is reported.
    if n <= 2 || on_scale(acz, elim) {
        let dnu2 = dfnu + dfnu;
        let mut koded = 1;
        if !((acz.abs() > alim) && (n > 2)) {
            koded = 0;
            if acz <= MAXLOG {
                ak1 *= cz.exp();
            }
        }
        let mut fdn: f64 = 0.0;
        if dnu2 > rtr1 {
            fdn = dnu2 * dnu2;
        }
        let yy = z.im;
        let mut p1 = C64::ZERO;
        if yy != 0.0 {
            let mut inu = fnu as i32;
            let arg = (fnu - f64::from(inu)) * pi;
            inu += n - il;
            ak = -arg.sin();
            let mut bk = arg.cos();
            if yy < 0.0 {
                bk = -bk;
            }
            p1 = c64(ak, bk);
            p1 = neg_if_odd(inu, p1);
        }
        for k in 1..=il {
            let Some((cs1, cs2)) = large_argument_sums(fdn, z, rl, tol) else {
                return -2;
            };

            /* 50 */
            let mut s2 = cs1;
            if x + x < elim {
                s2 += p1 * cs2 * (-z - z).exp();
            }
            fdn += 8.0 * dfnu + 4.0;
            p1 = -p1;
            let m = n - il + k;
            s2 *= ak1;
            if acz > MAXLOG {
                // s2 exp(cz), without overflowing prematurely
                s2 = (s2 * c64(0.0, cz.im).exp()).mul_exp(acz);
                if !s2.is_finite() {
                    return -1;
                }
            }
            y[(m - 1) as usize] = s2;
        }
        if n <= 2 {
            return nz;
        }
        let nn = n;
        let mut k = nn - 2;
        ak = f64::from(k);
        let rz = 2.0 / z;
        let ib = 3;
        for _i in ib..=nn {
            y[(k - 1) as usize] = (ak + fnu) * rz * y[k as usize] + y[(k + 1) as usize];
            ak -= 1.0;
            k -= 1;
        }
        if koded == 0 {
            return nz;
        }
        let ck = cz.exp();
        for i in 0..nn {
            y[i as usize] *= ck;
        }
        /* 90 */
        return nz;
    }
    /* 100 */
    -1
}

pub(crate) fn besh(
    z: C64,
    fnu: f64,
    kode: i32,
    m: i32,
    n: i32,
    cy: &mut [C64],
    ierr: &mut i32,
) -> i32 {
    //***BEGIN PROLOGUE  ZBESH
    //***DATE WRITTEN   830501   (YYMMDD)
    //***REVISION DATE  890801   (YYMMDD)
    //***CATEGORY NO.  B5K
    //***KEYWORDS  H-BESSEL FUNCTIONS,BESSEL FUNCTIONS OF COMPLEX ARGUMENT,
    //             BESSEL FUNCTIONS OF THIRD KIND,HANKEL FUNCTIONS
    //***AUTHOR  AMOS, DONALD E., SANDIA NATIONAL LABORATORIES
    //***PURPOSE  TO COMPUTE THE H-BESSEL FUNCTIONS OF A COMPLEX ARGUMENT
    //***DESCRIPTION
    //
    //                      ***A DOUBLE PRECISION ROUTINE***
    //         ON KODE=1, ZBESH COMPUTES AN N MEMBER SEQUENCE OF COMPLEX
    //         HANKEL (BESSEL) FUNCTIONS CY(J)=H(M,FNU+J-1,Z) FOR KINDS M=1
    //         OR 2, REAL, NONNEGATIVE ORDERS FNU+J-1, J=1,...,N, AND COMPLEX
    //         Z.NE.std::complex<double>(0.0,0.0) IN THE CUT PLANE -PI.LT.ARG(Z).LE.PI.
    //         ON KODE=2, ZBESH RETURNS THE SCALED HANKEL FUNCTIONS
    //
    //         CY(I)=EXP(-MM*Z*I)*H(M,FNU+J-1,Z)       MM=3-2*M,   I**2=-1.
    //
    //         WHICH REMOVES THE EXPONENTIAL BEHAVIOR IN BOTH THE UPPER AND
    //         LOWER HALF PLANES. DEFINITIONS AND NOTATION ARE FOUND IN THE
    //         NBS HANDBOOK OF MATHEMATICAL FUNCTIONS (REF. 1).
    //
    //         INPUT      ZR,ZI,FNU ARE DOUBLE PRECISION
    //           ZR,ZI  - Z=std::complex<double>(ZR,ZI), Z.NE.std::complex<double>(0.0D0,0.0D0),
    //                    -PT.LT.ARG(Z).LE.PI
    //           FNU    - ORDER OF INITIAL H FUNCTION, FNU.GE.0.0D0
    //           KODE   - A PARAMETER TO INDICATE THE SCALING OPTION
    //                    KODE= 1  RETURNS
    //                             CY(J)=H(M,FNU+J-1,Z),   J=1,...,N
    //                        = 2  RETURNS
    //                             CY(J)=H(M,FNU+J-1,Z)*EXP(-I*Z*(3-2M))
    //                                  J=1,...,N  ,  I**2=-1
    //           M      - KIND OF HANKEL FUNCTION, M=1 OR 2
    //           N      - NUMBER OF MEMBERS IN THE SEQUENCE, N.GE.1
    //
    //         OUTPUT     CYR,CYI ARE DOUBLE PRECISION
    //           CYR,CYI- DOUBLE PRECISION VECTORS WHOSE FIRST N COMPONENTS
    //                    CONTAIN REAL AND IMAGINARY PARTS FOR THE SEQUENCE
    //                    CY(J)=H(M,FNU+J-1,Z)  OR
    //                    CY(J)=H(M,FNU+J-1,Z)*EXP(-I*Z*(3-2M))  J=1,...,N
    //                    DEPENDING ON KODE, I**2=-1.
    //           NZ     - NUMBER OF COMPONENTS SET TO ZERO DUE TO UNDERFLOW,
    //                    NZ= 0   , NORMAL RETURN
    //                    NZ.GT.0 , FIRST NZ COMPONENTS OF CY SET TO ZERO DUE
    //                              TO UNDERFLOW, CY(J)=std::complex<double>(0.0D0,0.0D0)
    //                              J=1,...,NZ WHEN Y.GT.0.0 AND M=1 OR
    //                              Y.LT.0.0 AND M=2. FOR THE COMPLMENTARY
    //                              HALF PLANES, NZ STATES ONLY THE NUMBER
    //                              OF UNDERFLOWS.
    //           IERR   - ERROR FLAG
    //                    IERR=0, NORMAL RETURN - COMPUTATION COMPLETED
    //                    IERR=1, INPUT ERROR   - NO COMPUTATION
    //                    IERR=2, OVERFLOW      - NO COMPUTATION, FNU TOO
    //                            LARGE OR CABS(Z) TOO SMALL OR BOTH
    //                    IERR=3, CABS(Z) OR FNU+N-1 LARGE - COMPUTATION DONE
    //                            BUT LOSSES OF SIGNIFCANCE BY ARGUMENT
    //                            REDUCTION PRODUCE LESS THAN HALF OF MACHINE
    //                            ACCURACY
    //                    IERR=4, CABS(Z) OR FNU+N-1 TOO LARGE - NO COMPUTA-
    //                            TION BECAUSE OF COMPLETE LOSSES OF SIGNIFI-
    //                            CANCE BY ARGUMENT REDUCTION
    //                    IERR=5, ERROR              - NO COMPUTATION,
    //                            ALGORITHM TERMINATION CONDITION NOT MET
    //
    //***LONG DESCRIPTION
    //
    //         THE COMPUTATION IS CARRIED OUT BY THE RELATION
    //
    //         H(M,FNU,Z)=(1/MP)*EXP(-MP*FNU)*K(FNU,Z*EXP(-MP))
    //             MP=MM*HPI*I,  MM=3-2*M,  HPI=PI/2,  I**2=-1
    //
    //         FOR M=1 OR 2 WHERE THE K BESSEL FUNCTION IS COMPUTED FOR THE
    //         RIGHT HALF PLANE RE(Z).GE.0.0. THE K FUNCTION IS CONTINUED
    //         TO THE LEFT HALF PLANE BY THE RELATION
    //
    //         K(FNU,Z*EXP(MP)) = EXP(-MP*FNU)*K(FNU,Z)-MP*I(FNU,Z)
    //         MP=MR*PI*I, MR=+1 OR -1, RE(Z).GT.0, I**2=-1
    //
    //         WHERE I(FNU,Z) IS THE I BESSEL FUNCTION.
    //
    //         EXPONENTIAL DECAY OF H(M,FNU,Z) OCCURS IN THE UPPER HALF Z
    //         PLANE FOR M=1 AND THE LOWER HALF Z PLANE FOR M=2.  EXPONENTIAL
    //         GROWTH OCCURS IN THE COMPLEMENTARY HALF PLANES.  SCALING
    //         BY EXP(-MM*Z*I) REMOVES THE EXPONENTIAL BEHAVIOR IN THE
    //         WHOLE Z PLANE FOR Z TO INFINITY.
    //
    //         FOR NEGATIVE ORDERS,THE FORMULAE
    //
    //               H(1,-FNU,Z) = H(1,FNU,Z)*CEXP( PI*FNU*I)
    //               H(2,-FNU,Z) = H(2,FNU,Z)*CEXP(-PI*FNU*I)
    //                         I**2=-1
    //
    //         CAN BE USED.
    //
    //         IN MOST COMPLEX VARIABLE COMPUTATION, ONE MUST EVALUATE ELE-
    //         MENTARY FUNCTIONS. WHEN THE MAGNITUDE OF Z OR FNU+N-1 IS
    //         LARGE, LOSSES OF SIGNIFICANCE BY ARGUMENT REDUCTION OCCUR.
    //         CONSEQUENTLY, IF EITHER ONE EXCEEDS U1=SQRT(0.5/UR), THEN
    //         LOSSES EXCEEDING HALF PRECISION ARE LIKELY AND AN ERROR FLAG
    //         IERR=3 IS TRIGGERED WHERE UR=DMAX1(D1MACH(4),1.0D-18) IS
    //         DOUBLE PRECISION UNIT ROUNDOFF LIMITED TO 18 DIGITS PRECISION.
    //         IF EITHER IS LARGER THAN U2=0.5/UR, THEN ALL SIGNIFICANCE IS
    //         LOST AND IERR=4. IN ORDER TO USE THE INT FUNCTION, ARGUMENTS
    //         MUST BE FURTHER RESTRICTED NOT TO EXCEED THE LARGEST MACHINE
    //         INTEGER, U3=I1MACH(9). THUS, THE MAGNITUDE OF Z AND FNU+N-1 IS
    //         RESTRICTED BY MIN(U2,U3). ON 32 BIT MACHINES, U1,U2, AND U3
    //         ARE APPROXIMATELY 2.0E+3, 4.2E+6, 2.1E+9 IN SINGLE PRECISION
    //         ARITHMETIC AND 1.3E+8, 1.8E+16, 2.1E+9 IN DOUBLE PRECISION
    //         ARITHMETIC RESPECTIVELY. THIS MAKES U2 AND U3 LIMITING IN
    //         THEIR RESPECTIVE ARITHMETICS. THIS MEANS THAT ONE CAN EXPECT
    //         TO RETAIN, IN THE WORST CASES ON 32 BIT MACHINES, NO DIGITS
    //         IN SINGLE AND ONLY 7 DIGITS IN DOUBLE PRECISION ARITHMETIC.
    //         SIMILAR CONSIDERATIONS HOLD FOR OTHER MACHINES.
    //
    //         THE APPROXIMATE RELATIVE ERROR IN THE MAGNITUDE OF A COMPLEX
    //         BESSEL FUNCTION CAN BE EXPRESSED BY P*10**S WHERE P=MAX(UNIT
    //         ROUNDOFF,1.0D-18) IS THE NOMINAL PRECISION AND 10**S REPRE-
    //         SENTS THE INCREASE IN ERROR DUE TO ARGUMENT REDUCTION IN THE
    //         ELEMENTARY FUNCTIONS. HERE, S=MAX(1,ABS(LOG10(CABS(Z))),
    //         ABS(LOG10(FNU))) APPROXIMATELY (I.E. S=MAX(1,ABS(EXPONENT OF
    //         CABS(Z),ABS(EXPONENT OF FNU)) ). HOWEVER, THE PHASE ANGLE MAY
    //         HAVE ONLY ABSOLUTE ACCURACY. THIS IS MOST LIKELY TO OCCUR WHEN
    //         ONE COMPONENT (IN ABSOLUTE VALUE) IS LARGER THAN THE OTHER BY
    //         SEVERAL ORDERS OF MAGNITUDE. IF ONE COMPONENT IS 10**K LARGER
    //         THAN THE OTHER, THEN ONE CAN EXPECT ONLY MAX(ABS(LOG10(P))-K,
    //         0) SIGNIFICANT DIGITS; OR, STATED ANOTHER WAY, WHEN K EXCEEDS
    //         THE EXPONENT OF P, NO SIGNIFICANT DIGITS REMAIN IN THE SMALLER
    //         COMPONENT. HOWEVER, THE PHASE ANGLE RETAINS ABSOLUTE ACCURACY
    //         BECAUSE, IN COMPLEX ARITHMETIC WITH PRECISION P, THE SMALLER
    //         COMPONENT WILL NOT (AS A RULE) DECREASE BELOW P TIMES THE
    //         MAGNITUDE OF THE LARGER COMPONENT. IN THESE EXTREME CASES,
    //         THE PRINCIPAL PHASE ANGLE IS ON THE ORDER OF +P, -P, PI/2-P,
    //         OR -PI/2+P.
    //
    //***REFERENCES  HANDBOOK OF MATHEMATICAL FUNCTIONS BY M. ABRAMOWITZ
    //                 AND I. A. STEGUN, NBS AMS SERIES 55, U.S. DEPT. OF
    //                 COMMERCE, 1955.
    //
    //               COMPUTATION OF BESSEL FUNCTIONS OF COMPLEX ARGUMENT
    //                 BY D. E. AMOS, SAND83-0083, MAY, 1983.
    //
    //               COMPUTATION OF BESSEL FUNCTIONS OF COMPLEX ARGUMENT
    //                 AND LARGE ORDER BY D. E. AMOS, SAND83-0643, MAY, 1983
    //
    //               A SUBROUTINE PACKAGE FOR BESSEL FUNCTIONS OF A COMPLEX
    //                 ARGUMENT AND NONNEGATIVE ORDER BY D. E. AMOS, SAND85-
    //                 1018, MAY, 1985
    //
    //               A PORTABLE PACKAGE FOR BESSEL FUNCTIONS OF A COMPLEX
    //                 ARGUMENT AND NONNEGATIVE ORDER BY D. E. AMOS, TRANS.
    //                 MATH. SOFTWARE, 1986
    //
    //***ROUTINES CALLED  ZACON,ZBKNU,ZBUNK,ZUOIK,AZABS,I1MACH,D1MACH
    //***END PROLOGUE  ZBESH

    let mut aa: f64;
    let mut nz: i32;

    let hpi = 1.57079632679489662; /* 0.5 PI */

    nz = 0;
    let xx = z.re;
    let yy = z.im;
    *ierr = 0;

    if (xx == 0.0) && (yy == 0.0) {
        *ierr = 1;
    }
    if fnu < 0.0 {
        *ierr = 1;
    }
    if !(1..=2).contains(&m) {
        *ierr = 1;
    }
    if !(1..=2).contains(&kode) {
        *ierr = 1;
    }
    if n < 1 {
        *ierr = 1;
    }
    if *ierr != 0 {
        return nz;
    }
    let nn = n;
    let (tol, elim, alim, rl, fnul) = MACH;
    let fn_ = fnu + f64::from(nn - 1); // `fn` in C++
    let mm = 3 - m - m;
    let fmm = f64::from(mm);
    let mut zn = z * c64(0.0, -fmm);
    let xn = zn.re;
    let yn = zn.im;
    //
    // TEST FOR PROPER RANGE
    //
    let az = z.norm();
    let bb = D1MACH[1] * 0.5;
    aa = (0.5 / tol).min(bb);
    if (az > aa) || (fn_ > aa) {
        *ierr = 4;
        return 0;
    } /* GO TO 260 */
    aa = aa.sqrt();
    if az > aa {
        *ierr = 3;
    }
    if fn_ > aa {
        *ierr = 3;
    }
    //
    // OVERFLOW TEST ON THE LAST MEMBER OF THE SEQUENCE
    //
    let ufl = D1MACH[0] * 1.0e3;
    // Unlike in xsf: tiny z (see the module docs).
    if az == 0.0 {
        *ierr = 2;
        return 0;
    } /* GO TO 230 */
    if !k_uses_uniform(az, fnu, fn_) {
        //
        // Untangling GOTOs with explicit conditions
        //
        if (fn_ > 0.5) && (fn_ <= 2.0) && (az <= tol) {
            /* Failed through all checks */
            if small_z_k_overflows(z, fn_) {
                *ierr = 2;
                return 0; /* GO TO 230 */
            }
            /* GO TO 70 */
        } else if (fn_ > 1.0) && (fn_ <= 2.0) && (az > tol) {
            /* Failed all but the az > tol hence do nothing and GO TO 70 */
        } else if fn_ > 2.0 {
            /* GO TO 60 */
            let nuf = uoik(zn, fnu, kode, 2, nn, cy, tol, elim, alim);
            if nuf < 0 {
                *ierr = 2;
                return 0;
            } /* GO TO 230 */
            //
            // HERE NN=N OR NN=0 SINCE NUF=0,NN, OR -1 ON RETURN FROM CUOIK
            // IF NUF=NN, THEN CY(I)=CZERO FOR ALL I
            //
            // Unlike in xsf: K underflow (see the module docs), left to `acon` if xn < 0.
            if nuf == nn && xn >= 0.0 {
                /* GO TO 140 */
                return nuf;
            }
            /* GO TO 70 */
        } else {
            /* Passed the first hence GO TO 70 */
        }

        /* GO TO 70 */
        //
        // More GOTOs untangling
        //
        if (xn < 0.0) || ((xn == 0.0) && (yn < 0.0) && (m == 2)) {
            /* GO TO 80 */
            let mr = -mm;
            let nw = acon(zn, fnu, kode, mr, nn, cy, rl, fnul, tol, elim, alim);
            if nw < 0 {
                /* GO TO 240 */
                if nw == -1 {
                    *ierr = 2;
                    return 0;
                } /* GO TO 230 */
                *ierr = 5;
                return 0;
            }
            nz = nw;
            /* GO TO 110 */
        } else {
            //
            // RIGHT HALF PLANE COMPUTATION, XN >= 0.  .AND.  (XN.NE.0.  .OR.
            // YN >= 0.  .OR.  M=1)
            //
            nz = bknu(zn, fnu, kode, nn, cy, tol, elim, alim);
            /* GO TO 110 */
        }
    } else {
        /* GO TO 90 */
        //
        // UNIFORM ASYMPTOTIC EXPANSIONS FOR FNU > FNUL
        //
        let mut mr = 0;
        if !((xn >= 0.0) && ((xn != 0.0) || (yn >= 0.0) || (m != 2))) {
            mr = -mm;
            if (xn == 0.0) && (yn < 0.0) {
                zn = -zn;
            }
        }
        /* GO TO 100 */
        let nw = bunk(zn, fnu, kode, mr, nn, cy, tol, elim, alim);
        if nw < 0 {
            /* GO TO 240 */
            if nw == -1 {
                *ierr = 2;
                return 0;
            } /* GO TO 230 */
            *ierr = 5;
            return 0;
        }
        nz += nw;
    }
    /* 110 */
    //
    // H(M,FNU,Z) = -FMM*(I/HPI)*(ZT**FNU)*K(FNU,-Z*ZT)
    // ZT=EXP(-FMM*HPI*I) = std::complex<double>(0.0,-FMM), FMM=3-2*M, M=1,2
    //
    let sgn = if -fmm < 0.0 { -hpi } else { hpi };
    //
    // CALCULATE EXP(FNU*HPI*I) TO MINIMIZE LOSSES OF SIGNIFICANCE
    // WHEN FNU IS LARGE
    //
    let inu = fnu as i64;
    let inuh = inu / 2;
    let ir = inu - 2 * inuh;
    let arg = (fnu - (inu - ir) as f64) * sgn;
    let rhpi = 1.0 / sgn;
    let cpn = rhpi * arg.cos();
    let spn = -rhpi * arg.sin();
    let mut csgn = c64(spn, cpn);
    csgn = neg_if_odd(inuh, csgn);
    let zt = c64(0.0, -fmm);
    let rtol = 1.0 / tol;
    let ascle = ufl * rtol;
    for i in 1..=nn {
        zn = cy[(i - 1) as usize];
        let mut atol = 1.0;
        if zn.linf_norm() <= ascle {
            zn *= rtol;
            atol = tol;
        }
        zn *= csgn;
        cy[(i - 1) as usize] = zn * atol;
        csgn *= zt;
    }
    nz
}

pub(crate) fn besi(z: C64, fnu: f64, kode: i32, n: i32, cy: &mut [C64], ierr: &mut i32) -> i32 {
    //***BEGIN PROLOGUE  ZBESI
    //***DATE WRITTEN   830501   (YYMMDD)
    //***REVISION DATE  890801   (YYMMDD)
    //***CATEGORY NO.  B5K
    //***KEYWORDS  I-BESSEL FUNCTION,COMPLEX BESSEL FUNCTION,
    //             MODIFIED BESSEL FUNCTION OF THE FIRST KIND
    //***AUTHOR  AMOS, DONALD E., SANDIA NATIONAL LABORATORIES
    //***PURPOSE  TO COMPUTE I-BESSEL FUNCTIONS OF COMPLEX ARGUMENT
    //***DESCRIPTION
    //
    //                    ***A DOUBLE PRECISION ROUTINE***
    //         ON KODE=1, ZBESI COMPUTES AN N MEMBER SEQUENCE OF COMPLEX
    //         BESSEL FUNCTIONS CY(J)=I(FNU+J-1,Z) FOR REAL, NONNEGATIVE
    //         ORDERS FNU+J-1, J=1,...,N AND COMPLEX Z IN THE CUT PLANE
    //         -PI.LT.ARG(Z).LE.PI. ON KODE=2, ZBESI RETURNS THE SCALED
    //         FUNCTIONS
    //
    //         CY(J)=EXP(-ABS(X))*I(FNU+J-1,Z)   J = 1,...,N , X=REAL(Z)
    //
    //         WITH THE EXPONENTIAL GROWTH REMOVED IN BOTH THE LEFT AND
    //         RIGHT HALF PLANES FOR Z TO INFINITY. DEFINITIONS AND NOTATION
    //         ARE FOUND IN THE NBS HANDBOOK OF MATHEMATICAL FUNCTIONS
    //         (REF. 1).
    //
    //         INPUT      ZR,ZI,FNU ARE DOUBLE PRECISION
    //           ZR,ZI  - Z=std::complex<double>(ZR,ZI),  -PI.LT.ARG(Z).LE.PI
    //           FNU    - ORDER OF INITIAL I FUNCTION, FNU.GE.0.0D0
    //           KODE   - A PARAMETER TO INDICATE THE SCALING OPTION
    //                    KODE= 1  RETURNS
    //                             CY(J)=I(FNU+J-1,Z), J=1,...,N
    //                        = 2  RETURNS
    //                             CY(J)=I(FNU+J-1,Z)*EXP(-ABS(X)), J=1,...,N
    //           N      - NUMBER OF MEMBERS OF THE SEQUENCE, N.GE.1
    //
    //         OUTPUT     CYR,CYI ARE DOUBLE PRECISION
    //           CYR,CYI- DOUBLE PRECISION VECTORS WHOSE FIRST N COMPONENTS
    //                    CONTAIN REAL AND IMAGINARY PARTS FOR THE SEQUENCE
    //                    CY(J)=I(FNU+J-1,Z)  OR
    //                    CY(J)=I(FNU+J-1,Z)*EXP(-ABS(X))  J=1,...,N
    //                    DEPENDING ON KODE, X=REAL(Z)
    //           NZ     - NUMBER OF COMPONENTS SET TO ZERO DUE TO UNDERFLOW,
    //                    NZ= 0   , NORMAL RETURN
    //                    NZ.GT.0 , LAST NZ COMPONENTS OF CY SET TO ZERO
    //                              TO UNDERFLOW, CY(J)=std::complex<double>(0.0D0,0.0D0)
    //                              J = N-NZ+1,...,N
    //           IERR   - ERROR FLAG
    //                    IERR=0, NORMAL RETURN - COMPUTATION COMPLETED
    //                    IERR=1, INPUT ERROR   - NO COMPUTATION
    //                    IERR=2, OVERFLOW      - NO COMPUTATION, REAL(Z) TOO
    //                            LARGE ON KODE=1
    //                    IERR=3, CABS(Z) OR FNU+N-1 LARGE - COMPUTATION DONE
    //                            BUT LOSSES OF SIGNIFCANCE BY ARGUMENT
    //                            REDUCTION PRODUCE LESS THAN HALF OF MACHINE
    //                            ACCURACY
    //                    IERR=4, CABS(Z) OR FNU+N-1 TOO LARGE - NO COMPUTA-
    //                            TION BECAUSE OF COMPLETE LOSSES OF SIGNIFI-
    //                            CANCE BY ARGUMENT REDUCTION
    //                    IERR=5, ERROR              - NO COMPUTATION,
    //                            ALGORITHM TERMINATION CONDITION NOT MET
    //
    //***LONG DESCRIPTION
    //
    //         THE COMPUTATION IS CARRIED OUT BY THE POWER SERIES FOR
    //         SMALL CABS(Z), THE ASYMPTOTIC EXPANSION FOR LARGE CABS(Z),
    //         THE MILLER ALGORITHM NORMALIZED BY THE WRONSKIAN AND A
    //         NEUMANN SERIES FOR IMTERMEDIATE MAGNITUDES, AND THE
    //         UNIFORM ASYMPTOTIC EXPANSIONS FOR I(FNU,Z) AND J(FNU,Z)
    //         FOR LARGE ORDERS. BACKWARD RECURRENCE IS USED TO GENERATE
    //         SEQUENCES OR REDUCE ORDERS WHEN NECESSARY.
    //
    //         THE CALCULATIONS ABOVE ARE DONE IN THE RIGHT HALF PLANE AND
    //         CONTINUED INTO THE LEFT HALF PLANE BY THE FORMULA
    //
    //         I(FNU,Z*EXP(M*PI)) = EXP(M*PI*FNU)*I(FNU,Z)  REAL(Z).GT.0.0
    //                       M = +I OR -I,  I**2=-1
    //
    //         FOR NEGATIVE ORDERS,THE FORMULA
    //
    //              I(-FNU,Z) = I(FNU,Z) + (2/PI)*SIN(PI*FNU)*K(FNU,Z)
    //
    //         CAN BE USED. HOWEVER,FOR LARGE ORDERS CLOSE TO INTEGERS, THE
    //         THE FUNCTION CHANGES RADICALLY. WHEN FNU IS A LARGE POSITIVE
    //         INTEGER,THE MAGNITUDE OF I(-FNU,Z)=I(FNU,Z) IS A LARGE
    //         NEGATIVE POWER OF TEN. BUT WHEN FNU IS NOT AN INTEGER,
    //         K(FNU,Z) DOMINATES IN MAGNITUDE WITH A LARGE POSITIVE POWER OF
    //         TEN AND THE MOST THAT THE SECOND TERM CAN BE REDUCED IS BY
    //         UNIT ROUNDOFF FROM THE COEFFICIENT. THUS, WIDE CHANGES CAN
    //         OCCUR WITHIN UNIT ROUNDOFF OF A LARGE INTEGER FOR FNU. HERE,
    //         LARGE MEANS FNU.GT.CABS(Z).
    //
    //         IN MOST COMPLEX VARIABLE COMPUTATION, ONE MUST EVALUATE ELE-
    //         MENTARY FUNCTIONS. WHEN THE MAGNITUDE OF Z OR FNU+N-1 IS
    //         LARGE, LOSSES OF SIGNIFICANCE BY ARGUMENT REDUCTION OCCUR.
    //         CONSEQUENTLY, IF EITHER ONE EXCEEDS U1=SQRT(0.5/UR), THEN
    //         LOSSES EXCEEDING HALF PRECISION ARE LIKELY AND AN ERROR FLAG
    //         IERR=3 IS TRIGGERED WHERE UR=DMAX1(D1MACH(4),1.0D-18) IS
    //         DOUBLE PRECISION UNIT ROUNDOFF LIMITED TO 18 DIGITS PRECISION.
    //         IF EITHER IS LARGER THAN U2=0.5/UR, THEN ALL SIGNIFICANCE IS
    //         LOST AND IERR=4. IN ORDER TO USE THE INT FUNCTION, ARGUMENTS
    //         MUST BE FURTHER RESTRICTED NOT TO EXCEED THE LARGEST MACHINE
    //         INTEGER, U3=I1MACH(9). THUS, THE MAGNITUDE OF Z AND FNU+N-1 IS
    //         RESTRICTED BY MIN(U2,U3). ON 32 BIT MACHINES, U1,U2, AND U3
    //         ARE APPROXIMATELY 2.0E+3, 4.2E+6, 2.1E+9 IN SINGLE PRECISION
    //         ARITHMETIC AND 1.3E+8, 1.8E+16, 2.1E+9 IN DOUBLE PRECISION
    //         ARITHMETIC RESPECTIVELY. THIS MAKES U2 AND U3 LIMITING IN
    //         THEIR RESPECTIVE ARITHMETICS. THIS MEANS THAT ONE CAN EXPECT
    //         TO RETAIN, IN THE WORST CASES ON 32 BIT MACHINES, NO DIGITS
    //         IN SINGLE AND ONLY 7 DIGITS IN DOUBLE PRECISION ARITHMETIC.
    //         SIMILAR CONSIDERATIONS HOLD FOR OTHER MACHINES.
    //
    //         THE APPROXIMATE RELATIVE ERROR IN THE MAGNITUDE OF A COMPLEX
    //         BESSEL FUNCTION CAN BE EXPRESSED BY P*10**S WHERE P=MAX(UNIT
    //         ROUNDOFF,1.0E-18) IS THE NOMINAL PRECISION AND 10**S REPRE-
    //         SENTS THE INCREASE IN ERROR DUE TO ARGUMENT REDUCTION IN THE
    //         ELEMENTARY FUNCTIONS. HERE, S=MAX(1,ABS(LOG10(CABS(Z))),
    //         ABS(LOG10(FNU))) APPROXIMATELY (I.E. S=MAX(1,ABS(EXPONENT OF
    //         CABS(Z),ABS(EXPONENT OF FNU)) ). HOWEVER, THE PHASE ANGLE MAY
    //         HAVE ONLY ABSOLUTE ACCURACY. THIS IS MOST LIKELY TO OCCUR WHEN
    //         ONE COMPONENT (IN ABSOLUTE VALUE) IS LARGER THAN THE OTHER BY
    //         SEVERAL ORDERS OF MAGNITUDE. IF ONE COMPONENT IS 10**K LARGER
    //         THAN THE OTHER, THEN ONE CAN EXPECT ONLY MAX(ABS(LOG10(P))-K,
    //         0) SIGNIFICANT DIGITS; OR, STATED ANOTHER WAY, WHEN K EXCEEDS
    //         THE EXPONENT OF P, NO SIGNIFICANT DIGITS REMAIN IN THE SMALLER
    //         COMPONENT. HOWEVER, THE PHASE ANGLE RETAINS ABSOLUTE ACCURACY
    //         BECAUSE, IN COMPLEX ARITHMETIC WITH PRECISION P, THE SMALLER
    //         COMPONENT WILL NOT (AS A RULE) DECREASE BELOW P TIMES THE
    //         MAGNITUDE OF THE LARGER COMPONENT. IN THESE EXTREME CASES,
    //         THE PRINCIPAL PHASE ANGLE IS ON THE ORDER OF +P, -P, PI/2-P,
    //         OR -PI/2+P.
    //
    //***REFERENCES  HANDBOOK OF MATHEMATICAL FUNCTIONS BY M. ABRAMOWITZ
    //                 AND I. A. STEGUN, NBS AMS SERIES 55, U.S. DEPT. OF
    //                 COMMERCE, 1955.
    //
    //               COMPUTATION OF BESSEL FUNCTIONS OF COMPLEX ARGUMENT
    //                 BY D. E. AMOS, SAND83-0083, MAY, 1983.
    //
    //               COMPUTATION OF BESSEL FUNCTIONS OF COMPLEX ARGUMENT
    //                 AND LARGE ORDER BY D. E. AMOS, SAND83-0643, MAY, 1983
    //
    //               A SUBROUTINE PACKAGE FOR BESSEL FUNCTIONS OF A COMPLEX
    //                 ARGUMENT AND NONNEGATIVE ORDER BY D. E. AMOS, SAND85-
    //                 1018, MAY, 1985
    //
    //               A PORTABLE PACKAGE FOR BESSEL FUNCTIONS OF A COMPLEX
    //                 ARGUMENT AND NONNEGATIVE ORDER BY D. E. AMOS, TRANS.
    //                 MATH. SOFTWARE, 1986
    //
    //***ROUTINES CALLED  ZBINU,I1MACH,D1MACH
    //***END PROLOGUE  ZBESI

    let mut aa: f64;
    let mut nz: i32;
    let pi: f64 = 3.14159265358979324;

    *ierr = 0;
    nz = 0;
    if fnu < 0.0 {
        *ierr = 1;
    }
    if !(1..=2).contains(&kode) {
        *ierr = 1;
    }
    if n < 1 {
        *ierr = 1;
    }
    if *ierr != 0 {
        return nz;
    }
    let xx = z.re;
    let yy = z.im;
    let (tol, elim, alim, rl, fnul) = MACH;
    //
    // TEST FOR PROPER RANGE
    //
    let az = z.norm();
    let fn_ = fnu + f64::from(n - 1); // `fn` in C++
    aa = 0.5 / tol;
    let bb = I1MACH[8] * 0.5;
    aa = aa.min(bb);
    // As in besj and besh: for abs(z) or fn above 0.5 / tol all significance is lost by argument
    // reduction.
    if (az > 0.5 / tol) || (fn_ > 0.5 / tol) {
        *ierr = 4;
        return 0;
    }
    aa = aa.sqrt();
    if az > aa {
        *ierr = 3;
    }
    if fn_ > aa {
        *ierr = 3;
    }
    let mut zn = z;
    let mut csgn = C64::ONE;
    if xx < 0.0 {
        zn = -z;
        //
        // CALCULATE CSGN=EXP(FNU*PI*I) TO MINIMIZE LOSSES OF SIGNIFICANCE
        // WHEN FNU IS LARGE
        //
        let inu = fnu as i64;
        let mut arg = (fnu - inu as f64) * pi;
        if yy < 0.0 {
            arg = -arg;
        }
        csgn = C64::cis(arg);
        csgn = neg_if_odd(inu, csgn);
    }
    /* 40 */
    nz = binu(zn, fnu, kode, n, cy, rl, fnul, tol, elim, alim);
    if nz < 0 {
        if nz == -2 {
            *ierr = 5;
            return 0;
        }
        *ierr = 2;
        return 0;
    }
    if xx >= 0.0 {
        return nz;
    }
    //
    // ANALYTIC CONTINUATION TO THE LEFT HALF PLANE
    //
    let nn = n - nz;
    if nn == 0 {
        return nz;
    }
    let rtol = 1.0 / tol;
    let ascle = D1MACH[0] * rtol * 1e3;
    for i in 1..=nn {
        zn = cy[(i - 1) as usize];
        let mut atol = 1.0;
        if zn.linf_norm() <= ascle {
            zn *= rtol;
            atol = tol;
        }
        cy[(i - 1) as usize] = atol * (zn * csgn);
        csgn = -csgn;
    }
    nz
}

/// Scalar rotation from I to J in the upper half-plane (DLMF 10.27.6).
pub(super) fn besj_phase(fnu: f64) -> C64 {
    let inuh = fnu as i64 / 2;
    let arg = (fnu - (2 * inuh) as f64) * FRAC_PI_2;
    neg_if_odd(inuh, C64::cis(arg))
}

pub(crate) fn besj(z: C64, fnu: f64, kode: i32, n: i32, cy: &mut [C64], ierr: &mut i32) -> i32 {
    //***BEGIN PROLOGUE  ZBESJ
    //***DATE WRITTEN   830501   (YYMMDD)
    //***REVISION DATE  890801   (YYMMDD)
    //***CATEGORY NO.  B5K
    //***KEYWORDS  J-BESSEL FUNCTION,BESSEL FUNCTION OF COMPLEX ARGUMENT,
    //             BESSEL FUNCTION OF FIRST KIND
    //***AUTHOR  AMOS, DONALD E., SANDIA NATIONAL LABORATORIES
    //***PURPOSE  TO COMPUTE THE J-BESSEL FUNCTION OF A COMPLEX ARGUMENT
    //***DESCRIPTION
    //
    //                      ***A DOUBLE PRECISION ROUTINE***
    //         ON KODE=1, CBESJ COMPUTES AN N MEMBER  SEQUENCE OF COMPLEX
    //         BESSEL FUNCTIONS CY(I)=J(FNU+I-1,Z) FOR REAL, NONNEGATIVE
    //         ORDERS FNU+I-1, I=1,...,N AND COMPLEX Z IN THE CUT PLANE
    //         -PI.LT.ARG(Z).LE.PI. ON KODE=2, CBESJ RETURNS THE SCALED
    //         FUNCTIONS
    //
    //         CY(I)=EXP(-ABS(Y))*J(FNU+I-1,Z)   I = 1,...,N , Y=AIMAG(Z)
    //
    //         WHICH REMOVE THE EXPONENTIAL GROWTH IN BOTH THE UPPER AND
    //         LOWER HALF PLANES FOR Z TO INFINITY. DEFINITIONS AND NOTATION
    //         ARE FOUND IN THE NBS HANDBOOK OF MATHEMATICAL FUNCTIONS
    //         (REF. 1).
    //
    //         INPUT      ZR,ZI,FNU ARE DOUBLE PRECISION
    //           ZR,ZI  - Z=std::complex<double>(ZR,ZI),  -PI.LT.ARG(Z).LE.PI
    //           FNU    - ORDER OF INITIAL J FUNCTION, FNU.GE.0.0D0
    //           KODE   - A PARAMETER TO INDICATE THE SCALING OPTION
    //                    KODE= 1  RETURNS
    //                             CY(I)=J(FNU+I-1,Z), I=1,...,N
    //                        = 2  RETURNS
    //                             CY(I)=J(FNU+I-1,Z)EXP(-ABS(Y)), I=1,...,N
    //           N      - NUMBER OF MEMBERS OF THE SEQUENCE, N.GE.1
    //
    //         OUTPUT     CYR,CYI ARE DOUBLE PRECISION
    //           CYR,CYI- DOUBLE PRECISION VECTORS WHOSE FIRST N COMPONENTS
    //                    CONTAIN REAL AND IMAGINARY PARTS FOR THE SEQUENCE
    //                    CY(I)=J(FNU+I-1,Z)  OR
    //                    CY(I)=J(FNU+I-1,Z)EXP(-ABS(Y))  I=1,...,N
    //                    DEPENDING ON KODE, Y=AIMAG(Z).
    //           NZ     - NUMBER OF COMPONENTS SET TO ZERO DUE TO UNDERFLOW,
    //                    NZ= 0   , NORMAL RETURN
    //                    NZ.GT.0 , LAST NZ COMPONENTS OF CY SET  ZERO DUE
    //                              TO UNDERFLOW, CY(I)=std::complex<double>(0.0D0,0.0D0),
    //                              I = N-NZ+1,...,N
    //           IERR   - ERROR FLAG
    //                    IERR=0, NORMAL RETURN - COMPUTATION COMPLETED
    //                    IERR=1, INPUT ERROR   - NO COMPUTATION
    //                    IERR=2, OVERFLOW      - NO COMPUTATION, AIMAG(Z)
    //                            TOO LARGE ON KODE=1
    //                    IERR=3, CABS(Z) OR FNU+N-1 LARGE - COMPUTATION DONE
    //                            BUT LOSSES OF SIGNIFCANCE BY ARGUMENT
    //                            REDUCTION PRODUCE LESS THAN HALF OF MACHINE
    //                            ACCURACY
    //                    IERR=4, CABS(Z) OR FNU+N-1 TOO LARGE - NO COMPUTA-
    //                            TION BECAUSE OF COMPLETE LOSSES OF SIGNIFI-
    //                            CANCE BY ARGUMENT REDUCTION
    //                    IERR=5, ERROR              - NO COMPUTATION,
    //                            ALGORITHM TERMINATION CONDITION NOT MET
    //
    //***LONG DESCRIPTION
    //
    //         THE COMPUTATION IS CARRIED OUT BY THE FORMULA
    //
    //         J(FNU,Z)=EXP( FNU*PI*I/2)*I(FNU,-I*Z)    AIMAG(Z).GE.0.0
    //
    //         J(FNU,Z)=EXP(-FNU*PI*I/2)*I(FNU, I*Z)    AIMAG(Z).LT.0.0
    //
    //         WHERE I**2 = -1 AND I(FNU,Z) IS THE I BESSEL FUNCTION.
    //
    //         FOR NEGATIVE ORDERS,THE FORMULA
    //
    //              J(-FNU,Z) = J(FNU,Z)*COS(PI*FNU) - Y(FNU,Z)*SIN(PI*FNU)
    //
    //         CAN BE USED. HOWEVER,FOR LARGE ORDERS CLOSE TO INTEGERS, THE
    //         THE FUNCTION CHANGES RADICALLY. WHEN FNU IS A LARGE POSITIVE
    //         INTEGER,THE MAGNITUDE OF J(-FNU,Z)=J(FNU,Z)*COS(PI*FNU) IS A
    //         LARGE NEGATIVE POWER OF TEN. BUT WHEN FNU IS NOT AN INTEGER,
    //         Y(FNU,Z) DOMINATES IN MAGNITUDE WITH A LARGE POSITIVE POWER OF
    //         TEN AND THE MOST THAT THE SECOND TERM CAN BE REDUCED IS BY
    //         UNIT ROUNDOFF FROM THE COEFFICIENT. THUS, WIDE CHANGES CAN
    //         OCCUR WITHIN UNIT ROUNDOFF OF A LARGE INTEGER FOR FNU. HERE,
    //         LARGE MEANS FNU.GT.CABS(Z).
    //
    //         IN MOST COMPLEX VARIABLE COMPUTATION, ONE MUST EVALUATE ELE-
    //         MENTARY FUNCTIONS. WHEN THE MAGNITUDE OF Z OR FNU+N-1 IS
    //         LARGE, LOSSES OF SIGNIFICANCE BY ARGUMENT REDUCTION OCCUR.
    //         CONSEQUENTLY, IF EITHER ONE EXCEEDS U1=SQRT(0.5/UR), THEN
    //         LOSSES EXCEEDING HALF PRECISION ARE LIKELY AND AN ERROR FLAG
    //         IERR=3 IS TRIGGERED WHERE UR=DMAX1(D1MACH(4),1.0D-18) IS
    //         DOUBLE PRECISION UNIT ROUNDOFF LIMITED TO 18 DIGITS PRECISION.
    //         IF EITHER IS LARGER THAN U2=0.5/UR, THEN ALL SIGNIFICANCE IS
    //         LOST AND IERR=4. IN ORDER TO USE THE INT FUNCTION, ARGUMENTS
    //         MUST BE FURTHER RESTRICTED NOT TO EXCEED THE LARGEST MACHINE
    //         INTEGER, U3=I1MACH(9). THUS, THE MAGNITUDE OF Z AND FNU+N-1 IS
    //         RESTRICTED BY MIN(U2,U3). ON 32 BIT MACHINES, U1,U2, AND U3
    //         ARE APPROXIMATELY 2.0E+3, 4.2E+6, 2.1E+9 IN SINGLE PRECISION
    //         ARITHMETIC AND 1.3E+8, 1.8E+16, 2.1E+9 IN DOUBLE PRECISION
    //         ARITHMETIC RESPECTIVELY. THIS MAKES U2 AND U3 LIMITING IN
    //         THEIR RESPECTIVE ARITHMETICS. THIS MEANS THAT ONE CAN EXPECT
    //         TO RETAIN, IN THE WORST CASES ON 32 BIT MACHINES, NO DIGITS
    //         IN SINGLE AND ONLY 7 DIGITS IN DOUBLE PRECISION ARITHMETIC.
    //         SIMILAR CONSIDERATIONS HOLD FOR OTHER MACHINES.
    //
    //         THE APPROXIMATE RELATIVE ERROR IN THE MAGNITUDE OF A COMPLEX
    //         BESSEL FUNCTION CAN BE EXPRESSED BY P*10**S WHERE P=MAX(UNIT
    //         ROUNDOFF,1.0E-18) IS THE NOMINAL PRECISION AND 10**S REPRE-
    //         SENTS THE INCREASE IN ERROR DUE TO ARGUMENT REDUCTION IN THE
    //         ELEMENTARY FUNCTIONS. HERE, S=MAX(1,ABS(LOG10(CABS(Z))),
    //         ABS(LOG10(FNU))) APPROXIMATELY (I.E. S=MAX(1,ABS(EXPONENT OF
    //         CABS(Z),ABS(EXPONENT OF FNU)) ). HOWEVER, THE PHASE ANGLE MAY
    //         HAVE ONLY ABSOLUTE ACCURACY. THIS IS MOST LIKELY TO OCCUR WHEN
    //         ONE COMPONENT (IN ABSOLUTE VALUE) IS LARGER THAN THE OTHER BY
    //         SEVERAL ORDERS OF MAGNITUDE. IF ONE COMPONENT IS 10**K LARGER
    //         THAN THE OTHER, THEN ONE CAN EXPECT ONLY MAX(ABS(LOG10(P))-K,
    //         0) SIGNIFICANT DIGITS; OR, STATED ANOTHER WAY, WHEN K EXCEEDS
    //         THE EXPONENT OF P, NO SIGNIFICANT DIGITS REMAIN IN THE SMALLER
    //         COMPONENT. HOWEVER, THE PHASE ANGLE RETAINS ABSOLUTE ACCURACY
    //         BECAUSE, IN COMPLEX ARITHMETIC WITH PRECISION P, THE SMALLER
    //         COMPONENT WILL NOT (AS A RULE) DECREASE BELOW P TIMES THE
    //         MAGNITUDE OF THE LARGER COMPONENT. IN THESE EXTREME CASES,
    //         THE PRINCIPAL PHASE ANGLE IS ON THE ORDER OF +P, -P, PI/2-P,
    //         OR -PI/2+P.
    //
    //***REFERENCES  HANDBOOK OF MATHEMATICAL FUNCTIONS BY M. ABRAMOWITZ
    //                 AND I. A. STEGUN, NBS AMS SERIES 55, U.S. DEPT. OF
    //                 COMMERCE, 1955.
    //
    //               COMPUTATION OF BESSEL FUNCTIONS OF COMPLEX ARGUMENT
    //                 BY D. E. AMOS, SAND83-0083, MAY, 1983.
    //
    //               COMPUTATION OF BESSEL FUNCTIONS OF COMPLEX ARGUMENT
    //                 AND LARGE ORDER BY D. E. AMOS, SAND83-0643, MAY, 1983
    //
    //               A SUBROUTINE PACKAGE FOR BESSEL FUNCTIONS OF A COMPLEX
    //                 ARGUMENT AND NONNEGATIVE ORDER BY D. E. AMOS, SAND85-
    //                 1018, MAY, 1985
    //
    //               A PORTABLE PACKAGE FOR BESSEL FUNCTIONS OF A COMPLEX
    //                 ARGUMENT AND NONNEGATIVE ORDER BY D. E. AMOS, TRANS.
    //                 MATH. SOFTWARE, 1986
    //
    //***ROUTINES CALLED  ZBINU,I1MACH,D1MACH
    //***END PROLOGUE  ZBESJ

    let mut ci = C64::ZERO;
    let mut aa: f64;
    let mut bb: f64;
    let mut nz: i32;

    *ierr = 0;
    nz = 0;
    if fnu < 0.0 {
        *ierr = 1;
    }
    if !(1..=2).contains(&kode) {
        *ierr = 1;
    }
    if n < 1 {
        *ierr = 1;
    }
    if *ierr != 0 {
        return nz;
    }
    let (tol, elim, alim, rl, fnul) = MACH;
    //
    // TEST FOR PROPER RANGE
    //
    let yy = z.im;
    let az = z.norm();
    let fn_ = fnu + f64::from(n - 1); // `fn` in C++

    aa = 0.5 / tol;
    bb = D1MACH[1] * 0.5;
    aa = aa.min(bb);
    if (az > aa) || (fn_ > aa) {
        *ierr = 4;
        return 0;
    }
    aa = aa.sqrt();
    if az > aa {
        *ierr = 3;
    }
    if fn_ > aa {
        *ierr = 3;
    }
    //
    // CALCULATE CSGN = EXP(FNU*HPI*I) TO MINIMIZE LOSSES OF SIGNIFICANCE
    // WHEN FNU IS LARGE
    //
    ci.im = 1.0;
    let mut csgn = besj_phase(fnu);
    //
    // ZN IS IN THE RIGHT HALF PLANE
    //
    let mut zn = -z * ci;
    if yy < 0.0 {
        zn = -zn;
        csgn = csgn.conj();
        ci = ci.conj();
    }
    nz = binu(zn, fnu, kode, n, cy, rl, fnul, tol, elim, alim);
    if nz < 0 {
        if nz == -2 {
            *ierr = 5;
            return 0;
        }
        *ierr = 2;
        return 0;
    }
    let nl = n - nz;
    if nl == 0 {
        return nz;
    }
    let rtol = 1.0 / tol;
    let ascle = D1MACH[0] * rtol * 1e3;
    for i in 1..=nl {
        zn = cy[(i - 1) as usize];
        aa = zn.re;
        bb = zn.im;
        let mut atol = 1.0;
        if aa.abs().max(bb.abs()) <= ascle {
            zn *= rtol;
            atol = tol;
        }
        cy[(i - 1) as usize] = atol * (zn * csgn);
        csgn *= ci;
    }
    nz
}

pub(crate) fn besk(z: C64, fnu: f64, kode: i32, n: i32, cy: &mut [C64], ierr: &mut i32) -> i32 {
    //***BEGIN PROLOGUE  ZBESK
    //***DATE WRITTEN   830501   (YYMMDD)
    //***REVISION DATE  890801   (YYMMDD)
    //***CATEGORY NO.  B5K
    //***KEYWORDS  K-BESSEL FUNCTION,COMPLEX BESSEL FUNCTION,
    //             MODIFIED BESSEL FUNCTION OF THE SECOND KIND,
    //             BESSEL FUNCTION OF THE THIRD KIND
    //***AUTHOR  AMOS, DONALD E., SANDIA NATIONAL LABORATORIES
    //***PURPOSE  TO COMPUTE K-BESSEL FUNCTIONS OF COMPLEX ARGUMENT
    //***DESCRIPTION
    //
    //                      ***A DOUBLE PRECISION ROUTINE***
    //
    //         ON KODE=1, CBESK COMPUTES AN N MEMBER SEQUENCE OF COMPLEX
    //         BESSEL FUNCTIONS CY(J)=K(FNU+J-1,Z) FOR REAL, NONNEGATIVE
    //         ORDERS FNU+J-1, J=1,...,N AND COMPLEX Z.NE.std::complex<double>(0.0,0.0)
    //         IN THE CUT PLANE -PI.LT.ARG(Z).LE.PI. ON KODE=2, CBESK
    //         RETURNS THE SCALED K FUNCTIONS,
    //
    //         CY(J)=EXP(Z)*K(FNU+J-1,Z) , J=1,...,N,
    //
    //         WHICH REMOVE THE EXPONENTIAL BEHAVIOR IN BOTH THE LEFT AND
    //         RIGHT HALF PLANES FOR Z TO INFINITY. DEFINITIONS AND
    //         NOTATION ARE FOUND IN THE NBS HANDBOOK OF MATHEMATICAL
    //         FUNCTIONS (REF. 1).
    //
    //         INPUT      ZR,ZI,FNU ARE DOUBLE PRECISION
    //           ZR,ZI  - Z=std::complex<double>(ZR,ZI), Z.NE.std::complex<double>(0.0D0,0.0D0),
    //                    -PI.LT.ARG(Z).LE.PI
    //           FNU    - ORDER OF INITIAL K FUNCTION, FNU.GE.0.0D0
    //           N      - NUMBER OF MEMBERS OF THE SEQUENCE, N.GE.1
    //           KODE   - A PARAMETER TO INDICATE THE SCALING OPTION
    //                    KODE= 1  RETURNS
    //                             CY(I)=K(FNU+I-1,Z), I=1,...,N
    //                        = 2  RETURNS
    //                             CY(I)=K(FNU+I-1,Z)*EXP(Z), I=1,...,N
    //
    //         OUTPUT     CYR,CYI ARE DOUBLE PRECISION
    //           CYR,CYI- DOUBLE PRECISION VECTORS WHOSE FIRST N COMPONENTS
    //                    CONTAIN REAL AND IMAGINARY PARTS FOR THE SEQUENCE
    //                    CY(I)=K(FNU+I-1,Z), I=1,...,N OR
    //                    CY(I)=K(FNU+I-1,Z)*EXP(Z), I=1,...,N
    //                    DEPENDING ON KODE
    //           NZ     - NUMBER OF COMPONENTS SET TO ZERO DUE TO UNDERFLOW.
    //                    NZ= 0   , NORMAL RETURN
    //                    NZ.GT.0 , FIRST NZ COMPONENTS OF CY SET TO ZERO DUE
    //                              TO UNDERFLOW, CY(I)=std::complex<double>(0.0D0,0.0D0),
    //                              I=1,...,N WHEN X.GE.0.0. WHEN X.LT.0.0
    //                              NZ STATES ONLY THE NUMBER OF UNDERFLOWS
    //                              IN THE SEQUENCE.
    //
    //           IERR   - ERROR FLAG
    //                    IERR=0, NORMAL RETURN - COMPUTATION COMPLETED
    //                    IERR=1, INPUT ERROR   - NO COMPUTATION
    //                    IERR=2, OVERFLOW      - NO COMPUTATION, FNU IS
    //                            TOO LARGE OR CABS(Z) IS TOO SMALL OR BOTH
    //                    IERR=3, CABS(Z) OR FNU+N-1 LARGE - COMPUTATION DONE
    //                            BUT LOSSES OF SIGNIFCANCE BY ARGUMENT
    //                            REDUCTION PRODUCE LESS THAN HALF OF MACHINE
    //                            ACCURACY
    //                    IERR=4, CABS(Z) OR FNU+N-1 TOO LARGE - NO COMPUTA-
    //                            TION BECAUSE OF COMPLETE LOSSES OF SIGNIFI-
    //                            CANCE BY ARGUMENT REDUCTION
    //                    IERR=5, ERROR              - NO COMPUTATION,
    //                            ALGORITHM TERMINATION CONDITION NOT MET
    //
    //***LONG DESCRIPTION
    //
    //         EQUATIONS OF THE REFERENCE ARE IMPLEMENTED FOR SMALL ORDERS
    //         DNU AND DNU+1.0 IN THE RIGHT HALF PLANE X.GE.0.0. FORWARD
    //         RECURRENCE GENERATES HIGHER ORDERS. K IS CONTINUED TO THE LEFT
    //         HALF PLANE BY THE RELATION
    //
    //         K(FNU,Z*EXP(MP)) = EXP(-MP*FNU)*K(FNU,Z)-MP*I(FNU,Z)
    //         MP=MR*PI*I, MR=+1 OR -1, RE(Z).GT.0, I**2=-1
    //
    //         WHERE I(FNU,Z) IS THE I BESSEL FUNCTION.
    //
    //         FOR LARGE ORDERS, FNU.GT.FNUL, THE K FUNCTION IS COMPUTED
    //         BY MEANS OF ITS UNIFORM ASYMPTOTIC EXPANSIONS.
    //
    //         FOR NEGATIVE ORDERS, THE FORMULA
    //
    //                       K(-FNU,Z) = K(FNU,Z)
    //
    //         CAN BE USED.
    //
    //         CBESK ASSUMES THAT A SIGNIFICANT DIGIT SINH(X) FUNCTION IS
    //         AVAILABLE.
    //
    //         IN MOST COMPLEX VARIABLE COMPUTATION, ONE MUST EVALUATE ELE-
    //         MENTARY FUNCTIONS. WHEN THE MAGNITUDE OF Z OR FNU+N-1 IS
    //         LARGE, LOSSES OF SIGNIFICANCE BY ARGUMENT REDUCTION OCCUR.
    //         CONSEQUENTLY, IF EITHER ONE EXCEEDS U1=SQRT(0.5/UR), THEN
    //         LOSSES EXCEEDING HALF PRECISION ARE LIKELY AND AN ERROR FLAG
    //         IERR=3 IS TRIGGERED WHERE UR=DMAX1(D1MACH(4),1.0D-18) IS
    //         DOUBLE PRECISION UNIT ROUNDOFF LIMITED TO 18 DIGITS PRECISION.
    //         IF EITHER IS LARGER THAN U2=0.5/UR, THEN ALL SIGNIFICANCE IS
    //         LOST AND IERR=4. IN ORDER TO USE THE INT FUNCTION, ARGUMENTS
    //         MUST BE FURTHER RESTRICTED NOT TO EXCEED THE LARGEST MACHINE
    //         INTEGER, U3=I1MACH(9). THUS, THE MAGNITUDE OF Z AND FNU+N-1 IS
    //         RESTRICTED BY MIN(U2,U3). ON 32 BIT MACHINES, U1,U2, AND U3
    //         ARE APPROXIMATELY 2.0E+3, 4.2E+6, 2.1E+9 IN SINGLE PRECISION
    //         ARITHMETIC AND 1.3E+8, 1.8E+16, 2.1E+9 IN DOUBLE PRECISION
    //         ARITHMETIC RESPECTIVELY. THIS MAKES U2 AND U3 LIMITING IN
    //         THEIR RESPECTIVE ARITHMETICS. THIS MEANS THAT ONE CAN EXPECT
    //         TO RETAIN, IN THE WORST CASES ON 32 BIT MACHINES, NO DIGITS
    //         IN SINGLE AND ONLY 7 DIGITS IN DOUBLE PRECISION ARITHMETIC.
    //         SIMILAR CONSIDERATIONS HOLD FOR OTHER MACHINES.
    //
    //         THE APPROXIMATE RELATIVE ERROR IN THE MAGNITUDE OF A COMPLEX
    //         BESSEL FUNCTION CAN BE EXPRESSED BY P*10**S WHERE P=MAX(UNIT
    //         ROUNDOFF,1.0E-18) IS THE NOMINAL PRECISION AND 10**S REPRE-
    //         SENTS THE INCREASE IN ERROR DUE TO ARGUMENT REDUCTION IN THE
    //         ELEMENTARY FUNCTIONS. HERE, S=MAX(1,ABS(LOG10(CABS(Z))),
    //         ABS(LOG10(FNU))) APPROXIMATELY (I.E. S=MAX(1,ABS(EXPONENT OF
    //         CABS(Z),ABS(EXPONENT OF FNU)) ). HOWEVER, THE PHASE ANGLE MAY
    //         HAVE ONLY ABSOLUTE ACCURACY. THIS IS MOST LIKELY TO OCCUR WHEN
    //         ONE COMPONENT (IN ABSOLUTE VALUE) IS LARGER THAN THE OTHER BY
    //         SEVERAL ORDERS OF MAGNITUDE. IF ONE COMPONENT IS 10**K LARGER
    //         THAN THE OTHER, THEN ONE CAN EXPECT ONLY MAX(ABS(LOG10(P))-K,
    //         0) SIGNIFICANT DIGITS; OR, STATED ANOTHER WAY, WHEN K EXCEEDS
    //         THE EXPONENT OF P, NO SIGNIFICANT DIGITS REMAIN IN THE SMALLER
    //         COMPONENT. HOWEVER, THE PHASE ANGLE RETAINS ABSOLUTE ACCURACY
    //         BECAUSE, IN COMPLEX ARITHMETIC WITH PRECISION P, THE SMALLER
    //         COMPONENT WILL NOT (AS A RULE) DECREASE BELOW P TIMES THE
    //         MAGNITUDE OF THE LARGER COMPONENT. IN THESE EXTREME CASES,
    //         THE PRINCIPAL PHASE ANGLE IS ON THE ORDER OF +P, -P, PI/2-P,
    //         OR -PI/2+P.
    //
    //***REFERENCES  HANDBOOK OF MATHEMATICAL FUNCTIONS BY M. ABRAMOWITZ
    //                 AND I. A. STEGUN, NBS AMS SERIES 55, U.S. DEPT. OF
    //                 COMMERCE, 1955.
    //
    //               COMPUTATION OF BESSEL FUNCTIONS OF COMPLEX ARGUMENT
    //                 BY D. E. AMOS, SAND83-0083, MAY, 1983.
    //
    //               COMPUTATION OF BESSEL FUNCTIONS OF COMPLEX ARGUMENT
    //                 AND LARGE ORDER BY D. E. AMOS, SAND83-0643, MAY, 1983.
    //
    //               A SUBROUTINE PACKAGE FOR BESSEL FUNCTIONS OF A COMPLEX
    //                 ARGUMENT AND NONNEGATIVE ORDER BY D. E. AMOS, SAND85-
    //                 1018, MAY, 1985
    //
    //               A PORTABLE PACKAGE FOR BESSEL FUNCTIONS OF A COMPLEX
    //                 ARGUMENT AND NONNEGATIVE ORDER BY D. E. AMOS, TRANS.
    //                 MATH. SOFTWARE, 1986
    //
    //***ROUTINES CALLED  ZACON,ZBKNU,ZBUNK,ZUOIK,AZABS,I1MACH,D1MACH
    //***END PROLOGUE  ZBESK

    let xx = z.re;
    let yy = z.im;
    let mut aa: f64;
    let mut mr: i32;
    let nw: i32;
    let mut nz: i32;

    *ierr = 0;
    nz = 0;

    if (yy == 0.0) && (xx == 0.0) {
        *ierr = 1;
    }
    if fnu < 0.0 {
        *ierr = 1;
    }
    if !(1..=2).contains(&kode) {
        *ierr = 1;
    }
    if n < 1 {
        *ierr = 1;
    }
    if *ierr != 0 {
        return nz;
    }

    let nn = n;
    let (tol, elim, alim, rl, fnul) = MACH;
    //
    // TEST FOR PROPER RANGE
    //
    let az = z.norm();
    let fn_ = fnu + f64::from(nn - 1); // `fn` in C++
    aa = 0.5 / tol;
    let bb = I1MACH[8] * 0.5;
    aa = aa.min(bb);
    // As in besj and besh: for abs(z) or fn above 0.5 / tol all significance is lost by argument
    // reduction.
    if (az > 0.5 / tol) || (fn_ > 0.5 / tol) {
        *ierr = 4;
        return 0;
    }
    aa = aa.sqrt();
    if az > aa {
        *ierr = 3;
    }
    if fn_ > aa {
        *ierr = 3;
    }
    //
    // OVERFLOW TEST ON THE LAST MEMBER OF THE SEQUENCE
    //
    // Unlike in xsf: tiny z (see the module docs).
    if az == 0.0 {
        *ierr = 2;
        return 0;
    }
    if !k_uses_uniform(az, fnu, fn_) {
        if fn_ > 0.5 {
            if fn_ <= 2.0 {
                if az <= tol && small_z_k_overflows(z, fn_) {
                    *ierr = 2;
                    return 0;
                }
                /* GO TO 60 */
            } else {
                let nuf = uoik(z, fnu, kode, 2, nn, cy, tol, elim, alim);
                if nuf < 0 {
                    *ierr = 2;
                    return 0;
                }
                //
                // HERE NN=N OR NN=0 SINCE NUF=0,NN, OR -1 ON RETURN FROM CUOIK
                // IF NUF=NN, THEN CY(I)=CZERO FOR ALL I
                //
                // Unlike in xsf: K underflow (see the module docs), left to `acon` if xx < 0.
                if nuf == nn && xx >= 0.0 {
                    return nuf;
                }
            }
        }

        /* 60 */
        if xx >= 0.0 {
            //
            // RIGHT HALF PLANE COMPUTATION, REAL(Z) >= 0.
            //
            nw = bknu(z, fnu, kode, nn, cy, tol, elim, alim);
            if nw < 0 {
                if nw == -1 {
                    *ierr = 2;
                } else {
                    *ierr = 5;
                }
                return 0;
            }
            return nw;
        }
        /* 70 */
        //
        // LEFT HALF PLANE COMPUTATION
        // PI/2 < ARG(Z) <= PI AND -PI < ARG(Z) < -PI/2.
        //
        if nz != 0 {
            *ierr = 2;
            return 0;
        }
        mr = 1;
        if yy < 0.0 {
            mr = -1;
        }
        nw = acon(z, fnu, kode, mr, nn, cy, rl, fnul, tol, elim, alim);
        if nw < 0 {
            if nw == -1 {
                *ierr = 2;
            } else {
                *ierr = 5;
            }
            return 0;
        }
        return nw;
    }

    /* 80 */
    //
    // UNIFORM ASYMPTOTIC EXPANSIONS FOR FNU > FNUL
    //
    mr = 0;
    if xx < 0.0 {
        mr = 1;
        if yy < 0.0 {
            mr = -1;
        }
    }
    nw = bunk(z, fnu, kode, mr, nn, cy, tol, elim, alim);
    if nw < 0 {
        if nw == -1 {
            *ierr = 2;
        } else {
            *ierr = 5;
        }
        return 0;
    }
    nz += nw;
    nz
}

pub(crate) fn besy(z: C64, fnu: f64, kode: i32, n: i32, cy: &mut [C64], ierr: &mut i32) -> i32 {
    //***BEGIN PROLOGUE  ZBESY
    //***DATE WRITTEN   830501   (YYMMDD)
    //***REVISION DATE  890801   (YYMMDD)
    //***CATEGORY NO.  B5K
    //***KEYWORDS  Y-BESSEL FUNCTION,BESSEL FUNCTION OF COMPLEX ARGUMENT,
    //             BESSEL FUNCTION OF SECOND KIND
    //***AUTHOR  AMOS, DONALD E., SANDIA NATIONAL LABORATORIES
    //***PURPOSE  TO COMPUTE THE Y-BESSEL FUNCTION OF A COMPLEX ARGUMENT
    //***DESCRIPTION
    //
    //                      ***A DOUBLE PRECISION ROUTINE***
    //
    //         ON KODE=1, CBESY COMPUTES AN N MEMBER SEQUENCE OF COMPLEX
    //         BESSEL FUNCTIONS CY(I)=Y(FNU+I-1,Z) FOR REAL, NONNEGATIVE
    //         ORDERS FNU+I-1, I=1,...,N AND COMPLEX Z IN THE CUT PLANE
    //         -PI.LT.ARG(Z).LE.PI. ON KODE=2, CBESY RETURNS THE SCALED
    //         FUNCTIONS
    //
    //         CY(I)=EXP(-ABS(Y))*Y(FNU+I-1,Z)   I = 1,...,N , Y=AIMAG(Z)
    //
    //         WHICH REMOVE THE EXPONENTIAL GROWTH IN BOTH THE UPPER AND
    //         LOWER HALF PLANES FOR Z TO INFINITY. DEFINITIONS AND NOTATION
    //         ARE FOUND IN THE NBS HANDBOOK OF MATHEMATICAL FUNCTIONS
    //         (REF. 1).
    //
    //         INPUT      ZR,ZI,FNU ARE DOUBLE PRECISION
    //           ZR,ZI  - Z=std::complex<double>(ZR,ZI), Z.NE.std::complex<double>(0.0D0,0.0D0),
    //                    -PI.LT.ARG(Z).LE.PI
    //           FNU    - ORDER OF INITIAL Y FUNCTION, FNU.GE.0.0D0
    //           KODE   - A PARAMETER TO INDICATE THE SCALING OPTION
    //                    KODE= 1  RETURNS
    //                             CY(I)=Y(FNU+I-1,Z), I=1,...,N
    //                        = 2  RETURNS
    //                             CY(I)=Y(FNU+I-1,Z)*EXP(-ABS(Y)), I=1,...,N
    //                             WHERE Y=AIMAG(Z)
    //           N      - NUMBER OF MEMBERS OF THE SEQUENCE, N.GE.1
    //           CWRKR, - DOUBLE PRECISION WORK VECTORS OF DIMENSION AT
    //           CWRKI    AT LEAST N
    //
    //         OUTPUT     CYR,CYI ARE DOUBLE PRECISION
    //           CYR,CYI- DOUBLE PRECISION VECTORS WHOSE FIRST N COMPONENTS
    //                    CONTAIN REAL AND IMAGINARY PARTS FOR THE SEQUENCE
    //                    CY(I)=Y(FNU+I-1,Z)  OR
    //                    CY(I)=Y(FNU+I-1,Z)*EXP(-ABS(Y))  I=1,...,N
    //                    DEPENDING ON KODE.
    //           NZ     - NZ=0 , A NORMAL RETURN
    //                    NZ.GT.0 , NZ COMPONENTS OF CY SET TO ZERO DUE TO
    //                    UNDERFLOW (GENERALLY ON KODE=2)
    //           IERR   - ERROR FLAG
    //                    IERR=0, NORMAL RETURN - COMPUTATION COMPLETED
    //                    IERR=1, INPUT ERROR   - NO COMPUTATION
    //                    IERR=2, OVERFLOW      - NO COMPUTATION, FNU IS
    //                            TOO LARGE OR CABS(Z) IS TOO SMALL OR BOTH
    //                    IERR=3, CABS(Z) OR FNU+N-1 LARGE - COMPUTATION DONE
    //                            BUT LOSSES OF SIGNIFCANCE BY ARGUMENT
    //                            REDUCTION PRODUCE LESS THAN HALF OF MACHINE
    //                            ACCURACY
    //                    IERR=4, CABS(Z) OR FNU+N-1 TOO LARGE - NO COMPUTA-
    //                            TION BECAUSE OF COMPLETE LOSSES OF SIGNIFI-
    //                            CANCE BY ARGUMENT REDUCTION
    //                    IERR=5, ERROR              - NO COMPUTATION,
    //                            ALGORITHM TERMINATION CONDITION NOT MET
    //                    IERR=6, Memory allocation failed.
    //
    //***LONG DESCRIPTION
    //
    //         THE COMPUTATION IS CARRIED OUT BY THE FORMULA
    //
    //         Y(FNU,Z)=0.5*(H(1,FNU,Z)-H(2,FNU,Z))/I
    //
    //         WHERE I**2 = -1 AND THE HANKEL BESSEL FUNCTIONS H(1,FNU,Z)
    //         AND H(2,FNU,Z) ARE CALCULATED IN CBESH.
    //
    //         FOR NEGATIVE ORDERS,THE FORMULA
    //
    //              Y(-FNU,Z) = Y(FNU,Z)*COS(PI*FNU) + J(FNU,Z)*SIN(PI*FNU)
    //
    //         CAN BE USED. HOWEVER,FOR LARGE ORDERS CLOSE TO HALF ODD
    //         INTEGERS THE FUNCTION CHANGES RADICALLY. WHEN FNU IS A LARGE
    //         POSITIVE HALF ODD INTEGER,THE MAGNITUDE OF Y(-FNU,Z)=J(FNU,Z)*
    //         SIN(PI*FNU) IS A LARGE NEGATIVE POWER OF TEN. BUT WHEN FNU IS
    //         NOT A HALF ODD INTEGER, Y(FNU,Z) DOMINATES IN MAGNITUDE WITH A
    //         LARGE POSITIVE POWER OF TEN AND THE MOST THAT THE SECOND TERM
    //         CAN BE REDUCED IS BY UNIT ROUNDOFF FROM THE COEFFICIENT. THUS,
    //         WIDE CHANGES CAN OCCUR WITHIN UNIT ROUNDOFF OF A LARGE HALF
    //         ODD INTEGER. HERE, LARGE MEANS FNU.GT.CABS(Z).
    //
    //         IN MOST COMPLEX VARIABLE COMPUTATION, ONE MUST EVALUATE ELE-
    //         MENTARY FUNCTIONS. WHEN THE MAGNITUDE OF Z OR FNU+N-1 IS
    //         LARGE, LOSSES OF SIGNIFICANCE BY ARGUMENT REDUCTION OCCUR.
    //         CONSEQUENTLY, IF EITHER ONE EXCEEDS U1=SQRT(0.5/UR), THEN
    //         LOSSES EXCEEDING HALF PRECISION ARE LIKELY AND AN ERROR FLAG
    //         IERR=3 IS TRIGGERED WHERE UR=DMAX1(D1MACH(4),1.0D-18) IS
    //         DOUBLE PRECISION UNIT ROUNDOFF LIMITED TO 18 DIGITS PRECISION.
    //         IF EITHER IS LARGER THAN U2=0.5/UR, THEN ALL SIGNIFICANCE IS
    //         LOST AND IERR=4. IN ORDER TO USE THE INT FUNCTION, ARGUMENTS
    //         MUST BE FURTHER RESTRICTED NOT TO EXCEED THE LARGEST MACHINE
    //         INTEGER, U3=I1MACH(9). THUS, THE MAGNITUDE OF Z AND FNU+N-1 IS
    //         RESTRICTED BY MIN(U2,U3). ON 32 BIT MACHINES, U1,U2, AND U3
    //         ARE APPROXIMATELY 2.0E+3, 4.2E+6, 2.1E+9 IN SINGLE PRECISION
    //         ARITHMETIC AND 1.3E+8, 1.8E+16, 2.1E+9 IN DOUBLE PRECISION
    //         ARITHMETIC RESPECTIVELY. THIS MAKES U2 AND U3 LIMITING IN
    //         THEIR RESPECTIVE ARITHMETICS. THIS MEANS THAT ONE CAN EXPECT
    //         TO RETAIN, IN THE WORST CASES ON 32 BIT MACHINES, NO DIGITS
    //         IN SINGLE AND ONLY 7 DIGITS IN DOUBLE PRECISION ARITHMETIC.
    //         SIMILAR CONSIDERATIONS HOLD FOR OTHER MACHINES.
    //
    //         THE APPROXIMATE RELATIVE ERROR IN THE MAGNITUDE OF A COMPLEX
    //         BESSEL FUNCTION CAN BE EXPRESSED BY P*10**S WHERE P=MAX(UNIT
    //         ROUNDOFF,1.0E-18) IS THE NOMINAL PRECISION AND 10**S REPRE-
    //         SENTS THE INCREASE IN ERROR DUE TO ARGUMENT REDUCTION IN THE
    //         ELEMENTARY FUNCTIONS. HERE, S=MAX(1,ABS(LOG10(CABS(Z))),
    //         ABS(LOG10(FNU))) APPROXIMATELY (I.E. S=MAX(1,ABS(EXPONENT OF
    //         CABS(Z),ABS(EXPONENT OF FNU)) ). HOWEVER, THE PHASE ANGLE MAY
    //         HAVE ONLY ABSOLUTE ACCURACY. THIS IS MOST LIKELY TO OCCUR WHEN
    //         ONE COMPONENT (IN ABSOLUTE VALUE) IS LARGER THAN THE OTHER BY
    //         SEVERAL ORDERS OF MAGNITUDE. IF ONE COMPONENT IS 10**K LARGER
    //         THAN THE OTHER, THEN ONE CAN EXPECT ONLY MAX(ABS(LOG10(P))-K,
    //         0) SIGNIFICANT DIGITS; OR, STATED ANOTHER WAY, WHEN K EXCEEDS
    //         THE EXPONENT OF P, NO SIGNIFICANT DIGITS REMAIN IN THE SMALLER
    //         COMPONENT. HOWEVER, THE PHASE ANGLE RETAINS ABSOLUTE ACCURACY
    //         BECAUSE, IN COMPLEX ARITHMETIC WITH PRECISION P, THE SMALLER
    //         COMPONENT WILL NOT (AS A RULE) DECREASE BELOW P TIMES THE
    //         MAGNITUDE OF THE LARGER COMPONENT. IN THESE EXTREME CASES,
    //         THE PRINCIPAL PHASE ANGLE IS ON THE ORDER OF +P, -P, PI/2-P,
    //         OR -PI/2+P.
    //
    //***REFERENCES  HANDBOOK OF MATHEMATICAL FUNCTIONS BY M. ABRAMOWITZ
    //                 AND I. A. STEGUN, NBS AMS SERIES 55, U.S. DEPT. OF
    //                 COMMERCE, 1955.
    //
    //               COMPUTATION OF BESSEL FUNCTIONS OF COMPLEX ARGUMENT
    //                 BY D. E. AMOS, SAND83-0083, MAY, 1983.
    //
    //               COMPUTATION OF BESSEL FUNCTIONS OF COMPLEX ARGUMENT
    //                 AND LARGE ORDER BY D. E. AMOS, SAND83-0643, MAY, 1983
    //
    //               A SUBROUTINE PACKAGE FOR BESSEL FUNCTIONS OF A COMPLEX
    //                 ARGUMENT AND NONNEGATIVE ORDER BY D. E. AMOS, SAND85-
    //                 1018, MAY, 1985
    //
    //               A PORTABLE PACKAGE FOR BESSEL FUNCTIONS OF A COMPLEX
    //                 ARGUMENT AND NONNEGATIVE ORDER BY D. E. AMOS, TRANS.
    //                 MATH. SOFTWARE, 1986
    //
    //***ROUTINES CALLED  ZBESH,I1MACH,D1MACH
    //***END PROLOGUE  ZBESY

    let c1: C64;
    let c2: C64;
    let mut aa: f64;
    let mut bb: f64;
    let mut atol: f64;
    let mut nz: i32;

    let xx = z.re;
    let yy = z.im;
    *ierr = 0;
    nz = 0;

    if (xx == 0.0) && (yy == 0.0) {
        *ierr = 1;
    }
    if fnu < 0.0 {
        *ierr = 1;
    }
    if !(1..=2).contains(&kode) {
        *ierr = 1;
    }
    if n < 1 {
        *ierr = 1;
    }
    if *ierr != 0 {
        return nz;
    }

    let hci = c64(0.0, 0.5);
    let nz1 = besh(z, fnu, kode, 1, n, cy, ierr);
    if (*ierr != 0) && (*ierr != 3) {
        return 0;
    }

    // NOTE: if this allocation fails, the C++ sets `*ierr = 6` ("Memory allocation failed.") and
    // returns 0, whereas Rust aborts.
    let mut cwrk = vec![C64::ZERO; n as usize];

    let nz2 = besh(z, fnu, kode, 2, n, &mut cwrk, ierr);
    if (*ierr != 0) && (*ierr != 3) {
        return 0;
    }

    nz = if nz1 > nz2 { nz2 } else { nz1 };
    if kode != 2 {
        for i in 1..=n {
            cy[(i - 1) as usize] = hci * (cwrk[(i - 1) as usize] - cy[(i - 1) as usize]);
        }
        return nz;
    }

    let (tol, elim, ..) = MACH;
    let exr = xx.cos();
    let exi = xx.sin();
    let tay = (yy + yy).abs();
    let cut = tay >= elim;
    let ey = if !cut {
        (-tay).exp()
    } else {
        // Unlike in xsf, split e^-2|y| at the AMOS cutoff, as for |z| < fnu the scaled H that
        // grows with |y| can be large enough for its product with it to be representable.
        let ey = (-yy.abs()).exp();
        let h = if yy < 0.0 {
            &mut cwrk[..]
        } else {
            &mut cy[..n as usize]
        };
        for h in h {
            *h *= ey;
        }
        ey
    };
    if yy < 0.0 {
        /* 90 */
        c1 = c64(exr, exi);
        c2 = ey * c64(exr, -exi);
    } else {
        c1 = ey * c64(exr, exi);
        c2 = c64(exr, -exi);
    }

    nz = 0;
    let rtol = 1.0 / tol;
    let ascle = 1e3 * D1MACH[0] * rtol;
    for i in 1..=n {
        aa = cwrk[(i - 1) as usize].re;
        bb = cwrk[(i - 1) as usize].im;
        atol = 1.0;
        if aa.abs().max(bb.abs()) <= ascle {
            aa *= rtol;
            bb *= rtol;
            atol = tol;
        }

        let mut st = c64(aa, bb) * c2 * atol;
        aa = cy[(i - 1) as usize].re;
        bb = cy[(i - 1) as usize].im;
        atol = 1.0;
        if aa.abs().max(bb.abs()) <= ascle {
            aa *= rtol;
            bb *= rtol;
            atol = tol;
        }

        st -= c64(aa, bb) * c1 * atol;
        cy[(i - 1) as usize] = st * hci;
        if (st == C64::ZERO) && cut {
            nz += 1;
        }
    }

    nz
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum IMethod {
    Series,
    LargeArgument,
    MillerSeries,
    MillerWronskian,
    RaisedUniform,
    Uniform,
}

/// The initial `binu` evaluator for one order.
#[inline]
pub(super) fn i_sequence_method(az: f64, v: f64) -> IMethod {
    let (.., rl, fnul) = MACH;
    let dfnu = v + 1.0 - 1.0;
    if binu_uses_series(az, dfnu) {
        IMethod::Series
    } else if binu_uses_large_argument(az, dfnu, rl) {
        IMethod::LargeArgument
    } else if v > fnul || az > fnul {
        if uniform_order_increment(v, fnul) == 0 {
            IMethod::Uniform
        } else {
            IMethod::RaisedUniform
        }
    } else if az <= rl {
        IMethod::MillerSeries
    } else {
        IMethod::MillerWronskian
    }
}

/// Retry the uniform expansion of I in the right half-plane with an extra factor of `exp(shift)`.
///
/// Unlike in xsf, evaluate just the requested order, bypassing the unshifted `uoik` screen.
#[cold]
pub(super) fn tiny_uniform_i(z: C64, v: f64, kode: i32, shift: f64) -> C64 {
    let (tol, elim, alim, _, fnul) = MACH;
    let mut y = [C64::ZERO];
    let uni = if uses_uni2(z) { uni2 } else { uni1 };
    uni(z, v, kode, 1, &mut y, &mut 0, &mut 0, fnul, tol, elim, alim, shift);
    y[0]
}

/// Whether `binu` starts with the power series.
fn binu_uses_series(az: f64, dfnu: f64) -> bool {
    az <= 2.0 || az * az * 0.25 <= dfnu + 1.0
}

/// Whether `binu` uses the large-argument asymptotic expansion after the series gate.
fn binu_uses_large_argument(az: f64, dfnu: f64, rl: f64) -> bool {
    if az < rl {
        return false;
    }
    dfnu <= 1.0 || az + az >= dfnu * dfnu
}

/// Whether `besh` and `besk` use the uniform expansions for the orders `fnu` to `fn_`.
pub(super) fn k_uses_uniform(az: f64, fnu: f64, fn_: f64) -> bool {
    let (.., rl, fnul) = MACH;
    // Unlike in xsf, use bknu where binu uses its large-argument expansion, as the uniform
    // expansions lose about eps |z| there.
    fnu > fnul && !binu_uses_large_argument(az, fn_, rl)
}

/// Whether `besj` and `besi` use the power series or the large-argument expansion for the order
/// `fnu`.
pub(super) fn ji_uses_series_or_large_argument(az: f64, fnu: f64) -> bool {
    let (.., rl, _) = MACH;
    binu_uses_series(az, fnu) || binu_uses_large_argument(az, fnu, rl)
}

/// The increment `binu` uses to raise the top order before calling `buni`.
fn uniform_order_increment(v: f64, fnul: f64) -> i32 {
    (fnul - v).max(-1.0) as i32 + 1
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum KMethod {
    Ordinary(Option<IMethod>),
    SmallArgumentCheck(Option<IMethod>),
    Screened(Option<IMethod>),
    Uniform,
}

/// The `besk`/`besh` method for one order, including the I dispatch in `acon`.
#[inline]
pub(super) fn k_sequence_method(az: f64, v: f64, continues: bool) -> KMethod {
    let (tol, ..) = MACH;
    if k_uses_uniform(az, v, v) {
        return KMethod::Uniform;
    }
    let i = continues.then(|| i_sequence_method(az, v));
    if v > 2.0 {
        KMethod::Screened(i)
    } else if v > 0.5 && az <= tol {
        KMethod::SmallArgumentCheck(i)
    } else {
        KMethod::Ordinary(i)
    }
}

fn binu(
    z: C64,
    fnu: f64,
    kode: i32,
    n: i32,
    cy: &mut [C64],
    rl: f64,
    fnul: f64,
    tol: f64,
    elim: f64,
    alim: f64,
) -> i32 {
    //***BEGIN PROLOGUE  ZBINU
    //***REFER TO  ZBESH,ZBESI,ZBESJ,ZBESK,ZAIRY,ZBIRY
    //
    //     ZBINU COMPUTES THE I FUNCTION IN THE RIGHT HALF Z PLANE
    //
    //***ROUTINES CALLED  AZABS,ZASYI,ZBUNI,ZMLRI,ZSERI,ZUOIK,ZWRSK
    //***END PROLOGUE  ZBINU

    let mut cw = [C64::ZERO; 2];
    let mut dfnu: f64;
    let inw: i32;
    let mut nlast: i32 = 0;
    let mut nn: i32;
    let mut nw: i32;
    let mut nz: i32;

    nz = 0;
    let az: f64 = z.norm();
    nn = n;
    dfnu = fnu + f64::from(n) - 1.0;
    if binu_uses_series(az, dfnu) {
        /* GOTO 10 */
        nw = seri(z, fnu, kode, nn, cy, tol, elim, alim);
        inw = nw.abs();
        nz += inw;
        nn -= inw;
        if nn == 0 {
            return nz;
        }
        if nw >= 0 {
            return nz;
        }
        dfnu = fnu + f64::from(nn) - 1.0;
    }
    // Miller algorithm normalized by the series.
    if az < rl && dfnu <= 1.0 {
        nw = mlri(z, fnu, kode, nn, cy, tol);
        if nw < 0 {
            nz = -1;
            if nw == -2 {
                nz = -2;
            }
        }
        return nz;
    }
    // Asymptotic expansion for large z.
    if binu_uses_large_argument(az, dfnu, rl) {
        nw = asyi(z, fnu, kode, nn, cy, rl, tol, elim, alim);
        if nw < 0 {
            nz = -1;
            if nw == -2 {
                nz = -2;
            }
        }
        return nz;
    }
    /* 50 */
    //
    // OVERFLOW AND UNDERFLOW TEST ON I SEQUENCE FOR MILLER ALGORITHM
    //
    nw = uoik(z, fnu, kode, 1, nn, cy, tol, elim, alim);
    if nw < 0 {
        nz = -1;
        if nw == -2 {
            nz = -2;
        }
        return nz;
    }
    nz += nw;
    nn -= nw;
    if nn == 0 {
        return nz;
    }
    dfnu = fnu + f64::from(nn - 1);
    /* GOTO 110s handled here */
    if (dfnu > fnul) || (az > fnul) {
        //
        // INCREMENT FNU+NN-1 UP TO FNUL, COMPUTE AND RECUR BACKWARD
        //
        let nui = uniform_order_increment(dfnu, fnul);
        nw = buni(z, fnu, kode, nn, cy, nui, &mut nlast, fnul, tol, elim, alim);
        if nw < 0 {
            nz = -1;
            if nw == -2 {
                nz = -2;
            }
            return nz;
        }
        nz += nw;
        if nlast == 0 {
            return nz;
        }
        nn = nlast;
    }
    /* 60 */
    if az <= rl {
        /* 70 */
        nw = mlri(z, fnu, kode, nn, cy, tol);
        if nw < 0 {
            nz = -1;
            if nw == -2 {
                nz = -2;
            }
            return nz;
        }
        return nz;
    }
    /* 80 */
    //
    // MILLER ALGORITHM NORMALIZED BY THE WRONSKIAN
    //
    //
    // OVERFLOW TEST ON K FUNCTIONS USED IN WRONSKIAN
    //
    nw = uoik(z, fnu, kode, 2, 2, &mut cw, tol, elim, alim);
    if nw < 0 {
        nz = nn;
        /* 90 */
        for i in 0..nn {
            cy[i as usize] = C64::ZERO;
        }
        return nz;
    }
    /* 100 */
    if nw > 0 {
        return -1;
    }
    nw = wrsk(z, fnu, kode, nn, cy, &mut cw, tol, elim, alim);
    if nw < 0 {
        nz = -1;
        if nw == -2 {
            nz = -2;
        }
        return nz;
    }
    nz
}

pub(crate) fn biry(mut z: C64, id: i32, kode: i32, ierr: &mut i32) -> C64 {
    //***BEGIN PROLOGUE  ZBIRY
    //***DATE WRITTEN   830501   (YYMMDD)
    //***REVISION DATE  890801   (YYMMDD)
    //***CATEGORY NO.  B5K
    //***KEYWORDS  AIRY FUNCTION,BESSEL FUNCTIONS OF ORDER ONE THIRD
    //***AUTHOR  AMOS, DONALD E., SANDIA NATIONAL LABORATORIES
    //***PURPOSE  TO COMPUTE AIRY FUNCTIONS BI(Z) AND DBI(Z) FOR COMPLEX Z
    //***DESCRIPTION
    //
    //                      ***A DOUBLE PRECISION ROUTINE***
    //         ON KODE=1, CBIRY COMPUTES THE COMPLEX AIRY FUNCTION BI(Z) OR
    //         ITS DERIVATIVE DBI(Z)/DZ ON ID=0 OR ID=1 RESPECTIVELY. ON
    //         KODE=2, A SCALING OPTION CEXP(-AXZTA)*BI(Z) OR CEXP(-AXZTA)*
    //         DBI(Z)/DZ IS PROVIDED TO REMOVE THE EXPONENTIAL BEHAVIOR IN
    //         BOTH THE LEFT AND RIGHT HALF PLANES WHERE
    //         ZTA=(2/3)*Z*CSQRT(Z)=std::complex<double>(XZTA,YZTA) AND AXZTA=ABS(XZTA).
    //         DEFINITIONS AND NOTATION ARE FOUND IN THE NBS HANDBOOK OF
    //         MATHEMATICAL FUNCTIONS (REF. 1).
    //
    //         INPUT      ZR,ZI ARE DOUBLE PRECISION
    //           ZR,ZI  - Z=std::complex<double>(ZR,ZI)
    //           ID     - ORDER OF DERIVATIVE, ID=0 OR ID=1
    //           KODE   - A PARAMETER TO INDICATE THE SCALING OPTION
    //                    KODE= 1  RETURNS
    //                             BI=BI(Z)                 ON ID=0 OR
    //                             BI=DBI(Z)/DZ             ON ID=1
    //                        = 2  RETURNS
    //                             BI=CEXP(-AXZTA)*BI(Z)     ON ID=0 OR
    //                             BI=CEXP(-AXZTA)*DBI(Z)/DZ ON ID=1 WHERE
    //                             ZTA=(2/3)*Z*CSQRT(Z)=std::complex<double>(XZTA,YZTA)
    //                             AND AXZTA=ABS(XZTA)
    //
    //         OUTPUT     BIR,BII ARE DOUBLE PRECISION
    //           BIR,BII- COMPLEX ANSWER DEPENDING ON THE CHOICES FOR ID AND
    //                    KODE
    //           IERR   - ERROR FLAG
    //                    IERR=0, NORMAL RETURN - COMPUTATION COMPLETED
    //                    IERR=1, INPUT ERROR   - NO COMPUTATION
    //                    IERR=2, OVERFLOW      - NO COMPUTATION, REAL(Z)
    //                            TOO LARGE ON KODE=1
    //                    IERR=3, CABS(Z) LARGE      - COMPUTATION COMPLETED
    //                            LOSSES OF SIGNIFCANCE BY ARGUMENT REDUCTION
    //                            PRODUCE LESS THAN HALF OF MACHINE ACCURACY
    //                    IERR=4, CABS(Z) TOO LARGE  - NO COMPUTATION
    //                            COMPLETE LOSS OF ACCURACY BY ARGUMENT
    //                            REDUCTION
    //                    IERR=5, ERROR              - NO COMPUTATION,
    //                            ALGORITHM TERMINATION CONDITION NOT MET
    //
    //***LONG DESCRIPTION
    //
    //         BI AND DBI ARE COMPUTED FOR CABS(Z).GT.1.0 FROM THE I BESSEL
    //         FUNCTIONS BY
    //
    //                BI(Z)=C*SQRT(Z)*( I(-1/3,ZTA) + I(1/3,ZTA) )
    //               DBI(Z)=C *  Z  * ( I(-2/3,ZTA) + I(2/3,ZTA) )
    //                               C=1.0/SQRT(3.0)
    //                             ZTA=(2/3)*Z**(3/2)
    //
    //         WITH THE POWER SERIES FOR CABS(Z).LE.1.0.
    //
    //         IN MOST COMPLEX VARIABLE COMPUTATION, ONE MUST EVALUATE ELE-
    //         MENTARY FUNCTIONS. WHEN THE MAGNITUDE OF Z IS LARGE, LOSSES
    //         OF SIGNIFICANCE BY ARGUMENT REDUCTION OCCUR. CONSEQUENTLY, IF
    //         THE MAGNITUDE OF ZETA=(2/3)*Z**1.5 EXCEEDS U1=SQRT(0.5/UR),
    //         THEN LOSSES EXCEEDING HALF PRECISION ARE LIKELY AND AN ERROR
    //         FLAG IERR=3 IS TRIGGERED WHERE UR=DMAX1(D1MACH(4),1.0D-18) IS
    //         DOUBLE PRECISION UNIT ROUNDOFF LIMITED TO 18 DIGITS PRECISION.
    //         ALSO, IF THE MAGNITUDE OF ZETA IS LARGER THAN U2=0.5/UR, THEN
    //         ALL SIGNIFICANCE IS LOST AND IERR=4. IN ORDER TO USE THE INT
    //         FUNCTION, ZETA MUST BE FURTHER RESTRICTED NOT TO EXCEED THE
    //         LARGEST INTEGER, U3=I1MACH(9). THUS, THE MAGNITUDE OF ZETA
    //         MUST BE RESTRICTED BY MIN(U2,U3). ON 32 BIT MACHINES, U1,U2,
    //         AND U3 ARE APPROXIMATELY 2.0E+3, 4.2E+6, 2.1E+9 IN SINGLE
    //         PRECISION ARITHMETIC AND 1.3E+8, 1.8E+16, 2.1E+9 IN DOUBLE
    //         PRECISION ARITHMETIC RESPECTIVELY. THIS MAKES U2 AND U3 LIMIT-
    //         ING IN THEIR RESPECTIVE ARITHMETICS. THIS MEANS THAT THE MAG-
    //         NITUDE OF Z CANNOT EXCEED 3.1E+4 IN SINGLE AND 2.1E+6 IN
    //         DOUBLE PRECISION ARITHMETIC. THIS ALSO MEANS THAT ONE CAN
    //         EXPECT TO RETAIN, IN THE WORST CASES ON 32 BIT MACHINES,
    //         NO DIGITS IN SINGLE PRECISION AND ONLY 7 DIGITS IN DOUBLE
    //         PRECISION ARITHMETIC. SIMILAR CONSIDERATIONS HOLD FOR OTHER
    //         MACHINES.
    //
    //         THE APPROXIMATE RELATIVE ERROR IN THE MAGNITUDE OF A COMPLEX
    //         BESSEL FUNCTION CAN BE EXPRESSED BY P*10**S WHERE P=MAX(UNIT
    //         ROUNDOFF,1.0E-18) IS THE NOMINAL PRECISION AND 10**S REPRE-
    //         SENTS THE INCREASE IN ERROR DUE TO ARGUMENT REDUCTION IN THE
    //         ELEMENTARY FUNCTIONS. HERE, S=MAX(1,ABS(LOG10(CABS(Z))),
    //         ABS(LOG10(FNU))) APPROXIMATELY (I.E. S=MAX(1,ABS(EXPONENT OF
    //         CABS(Z),ABS(EXPONENT OF FNU)) ). HOWEVER, THE PHASE ANGLE MAY
    //         HAVE ONLY ABSOLUTE ACCURACY. THIS IS MOST LIKELY TO OCCUR WHEN
    //         ONE COMPONENT (IN ABSOLUTE VALUE) IS LARGER THAN THE OTHER BY
    //         SEVERAL ORDERS OF MAGNITUDE. IF ONE COMPONENT IS 10**K LARGER
    //         THAN THE OTHER, THEN ONE CAN EXPECT ONLY MAX(ABS(LOG10(P))-K,
    //         0) SIGNIFICANT DIGITS; OR, STATED ANOTHER WAY, WHEN K EXCEEDS
    //         THE EXPONENT OF P, NO SIGNIFICANT DIGITS REMAIN IN THE SMALLER
    //         COMPONENT. HOWEVER, THE PHASE ANGLE RETAINS ABSOLUTE ACCURACY
    //         BECAUSE, IN COMPLEX ARITHMETIC WITH PRECISION P, THE SMALLER
    //         COMPONENT WILL NOT (AS A RULE) DECREASE BELOW P TIMES THE
    //         MAGNITUDE OF THE LARGER COMPONENT. IN THESE EXTREME CASES,
    //         THE PRINCIPAL PHASE ANGLE IS ON THE ORDER OF +P, -P, PI/2-P,
    //         OR -PI/2+P.
    //
    //***REFERENCES  HANDBOOK OF MATHEMATICAL FUNCTIONS BY M. ABRAMOWITZ
    //                 AND I. A. STEGUN, NBS AMS SERIES 55, U.S. DEPT. OF
    //                 COMMERCE, 1955.
    //
    //               COMPUTATION OF BESSEL FUNCTIONS OF COMPLEX ARGUMENT
    //                 AND LARGE ORDER BY D. E. AMOS, SAND83-0643, MAY, 1983
    //
    //               A SUBROUTINE PACKAGE FOR BESSEL FUNCTIONS OF A COMPLEX
    //                 ARGUMENT AND NONNEGATIVE ORDER BY D. E. AMOS, SAND85-
    //                 1018, MAY, 1985
    //
    //               A PORTABLE PACKAGE FOR BESSEL FUNCTIONS OF A COMPLEX
    //                 ARGUMENT AND NONNEGATIVE ORDER BY D. E. AMOS, TRANS.
    //                 MATH. SOFTWARE, 1986
    //
    //***ROUTINES CALLED  ZBINU,AZABS,ZDIV,AZSQRT,D1MACH,I1MACH
    //***END PROLOGUE  ZBIRY

    let mut bi: C64;
    let mut s1: C64;
    let mut s2: C64;
    let mut zta: C64;
    let mut aa: f64;
    let mut ak: f64;
    let mut bk: f64;
    let ck: f64;
    let mut bb: f64;
    let mut nz: i32;
    let mut cy = [C64::ZERO; 2];
    let tth: f64 = 2. / 3.;
    let c1: f64 = 0.614926627446000735150922369; /* 1/( 3**(1/6) Gamma(2/3)) */
    let c2: f64 = 0.448288357353826357914823710; /* 3**(1/6) / Gamma(1/3)    */
    let coef: f64 = 0.577350269189625764509148780; /* sqrt( 1 / 3)             */
    let pi: f64 = 3.141592653589793238462643383;

    *ierr = 0;
    nz = 0;
    if !(0..=1).contains(&id) {
        *ierr = 1;
    }
    if !(1..=2).contains(&kode) {
        *ierr = 1;
    }
    if *ierr != 0 {
        return C64::ZERO;
    }
    if z.is_real() {
        z = c64(z.re, 0.0);
    }
    let az = z.norm();
    let tol = D1MACH[3].max(1e-18);
    let fid = f64::from(id);
    if az <= 1.0 {
        //
        // POWER SERIES FOR ABS(Z) <= 1.
        //
        s1 = C64::ONE;
        s2 = C64::ONE;
        if az < tol {
            aa = c1 * (1.0 - fid) + fid * c2;
            return c64(aa, 0.0);
        }
        aa = az * az;
        if aa >= tol / az {
            let mut trm1 = C64::ONE;
            let mut trm2 = C64::ONE;
            let mut atrm: f64 = 1.0;
            let z3 = z * z * z;
            let az3 = az * aa;
            ak = 2.0 + fid;
            bk = 3.0 - fid - fid;
            ck = 4.0 - fid;
            let dk = 3.0 + fid + fid;
            let mut d1 = ak * dk;
            let mut d2 = bk * ck;
            let mut ad = d1.min(d2);
            ak = 24.0 + 9.0 * fid;
            bk = 30.0 - 9.0 * fid;
            for _k in 1..26 {
                trm1 *= z3 / d1;
                s1 += trm1;
                trm2 *= z3 / d2;
                s2 += trm2;
                atrm *= az3 / ad;
                d1 += ak;
                d2 += bk;
                ad = d1.min(d2);
                if atrm < tol * ad {
                    break;
                }
                ak += 18.0;
                bk += 18.0;
            }
            /* 30 */
        }
        /* 40 */
        if id != 1 {
            bi = s1 * c1 + z * s2 * c2;
            if kode == 1 {
                return bi;
            }
            zta = z * z.sqrt() * tth;
            aa = -zta.re.abs();
            bi *= aa.exp();
            return bi;
        }
        /* 50 */
        bi = s2 * c2;
        if az > tol {
            bi += z * z * s1 * c1 / (1.0 + fid);
        }
        if kode == 1 {
            return bi;
        }
        zta = z * z.sqrt() * tth;
        aa = -zta.re.abs();
        bi *= aa.exp();
        return bi;
    }
    /* 70 */
    //
    // CASE FOR ABS(Z) > 1.0
    //
    let mut fnu = (1.0 + fid) / 3.0;
    let (_, elim, alim, rl, fnul) = MACH;
    //
    // TEST FOR RANGE
    //
    aa = 0.5 / tol;
    bb = I1MACH[8] * 0.5;
    aa = aa.min(bb);
    aa = aa.powf(tth);
    // As in besj and besh: for abs(zeta) > 0.5 / tol, with zeta = 2/3 z**1.5, all significance is
    // lost by argument reduction. The INT_MAX / 2 in aa is not needed here, since z is never
    // converted to int.
    if az > (0.5 / tol).powf(tth) {
        *ierr = 4;
        return C64::ZERO;
    }
    aa = aa.sqrt();
    if az > aa {
        *ierr = 3;
    }
    let csq = z.sqrt();
    zta = z * csq * tth;
    //
    // RE(ZTA) <= 0 WHEN RE(Z) < 0, ESPECIALLY WHEN IM(Z) IS SMALL
    //
    let mut sfac = 1.0;
    let zi = z.im;
    let zr = z.re;
    ak = zta.im;
    if zr < 0.0 {
        bk = zta.re;
        ck = -bk.abs();
        zta = c64(ck, ak);
    }
    /* 80 */
    if (zi == 0.0) && (zr <= 0.0) {
        zta = c64(0.0, ak);
    }
    /* 90 */
    aa = zta.re;
    if kode != 2 {
        //
        // OVERFLOW TEST
        //
        bb = aa.abs();
        if bb >= alim {
            // Unlike in xsf: overflow threshold (see the module docs), as the result is scaled by
            // sfac, of ln|√π Bi(z)| ~ |Re(zta)| - ln|z| / 4 (+ ln|z| / 4 for Bi').
            bb += if id == 1 { 0.25 } else { -0.25 } * az.ln();
            sfac = tol;
            if bb > MAXLOG {
                *ierr = 2;
                return C64::ZERO;
            }
        }
    }
    /* 100 */
    let mut fmr = 0.0;
    if (aa < 0.0) || (zr <= 0.0) {
        fmr = pi;
        if zi < 0.0 {
            fmr = -pi;
        }
        zta = -zta;
    }
    /* 110 */
    //
    // AA=FACTOR FOR ANALYTIC CONTINUATION OF I(FNU,ZTA)
    // KODE=2 RETURNS EXP(-ABS(XZTA))*I(FNU,ZTA) FROM CBINU
    //
    nz = binu(zta, fnu, kode, 1, &mut cy, rl, fnul, tol, elim, alim);
    if nz < 0 {
        if nz == -1 {
            *ierr = 2;
        } else {
            *ierr = 5;
        }
        return C64::ZERO;
    }
    aa = fmr * fnu;
    let z3 = c64(sfac, 0.0);
    s1 = cy[0] * C64::cis(aa) * z3;
    fnu = (2.0 - fid) / 3.0;
    // NOTE: as in C++, the returned nz of this second binu call is never checked
    nz = binu(zta, fnu, kode, 2, &mut cy, rl, fnul, tol, elim, alim);
    cy[0] *= z3;
    cy[1] *= z3;
    //
    // BACKWARD RECUR ONE STEP FOR ORDERS -1/3 OR -2/3
    //
    s2 = cy[0] * (fnu + fnu) / zta + cy[1];
    aa = fmr * (fnu - 1.0);
    s1 = (s1 + s2 * C64::cis(aa)) * coef;
    if id != 1 {
        s1 *= csq;
        bi = s1 / sfac;
        return bi;
    }
    /* 120 */
    s1 *= z;
    bi = s1 / sfac;
    bi
}

fn bknu(z: C64, fnu: f64, kode: i32, n: i32, y: &mut [C64], tol: f64, elim: f64, alim: f64) -> i32 {
    //***BEGIN PROLOGUE  ZBKNU
    //***REFER TO  ZBESI,ZBESK,ZAIRY,ZBESH
    //
    //     ZBKNU COMPUTES THE K BESSEL FUNCTION IN THE RIGHT HALF Z PLANE.
    //
    //***ROUTINES CALLED  DGAMLN,I1MACH,D1MACH,ZKSCL,ZSHCH,ZUCHK,AZABS,ZDIV,
    //                    AZEXP,AZLOG,ZMLT,AZSQRT
    //***END PROLOGUE  ZBKNU

    // the C++ `goto` targets that are reachable from more than one place
    enum Goto {
        L100,
        L110,
        L130,
        L140,
        L160,
        L180,
        L190,
    }

    let cch: C64;
    let mut ck: C64;
    let mut coef: C64;
    let mut cs: C64;
    let csh: C64;
    let cz: C64;
    let mut f: C64;
    let fmu: C64;
    let mut p: C64;
    let mut pt: C64;
    let mut p1: C64;
    let mut p2: C64;
    let mut q: C64;
    let mut smu: C64;
    let mut st: C64;
    let mut s1: C64;
    let mut s2: C64;
    let mut zd: C64 = C64::ZERO; // uninitialized in C++; required by Rust (goto paths)
    let aa: f64;
    let mut ak: f64;
    let mut ascle: f64;
    let mut a1: f64;
    let mut a2: f64;
    let bb: f64;
    let mut bk: f64;
    let mut dnu2: f64;
    let etest: f64;
    let mut fc: f64;
    let mut fhs: f64;
    let mut fk: f64;
    let mut fks: f64;
    let g1: f64;
    let g2: f64;
    let mut p2i: f64;
    let mut p2m: f64;
    let mut p2r: f64;
    let mut rk: f64;
    let mut s: f64;
    let mut tm: f64;
    let mut t1: f64;
    let mut t2: f64;
    let mut elm: f64;
    let mut xd: f64;
    let mut yd: f64;
    let mut alas: f64;
    let mut as_: f64; // NOTE: C++ `as` is a Rust keyword
    let mut iflag: i32;
    let mut inu: i32;
    let k: i32;
    let mut kflag: i32;
    let mut koded: i32;
    let mut ic: i32;
    // uninitialized in C++; required by Rust because they're only assigned in some goto paths
    let mut kk: i32 = 0;
    let mut j: i32 = 0;
    let mut inub: i32 = 0;
    let mut i: i32 = 1;
    let mut cy = [C64::ZERO; 2];

    let kmax = 30;
    let r1 = 2.;
    let pi = 3.14159265358979324;
    let rthpi = 1.25331413731550025;
    let spi = 1.90985931710274403;
    let fpi = 1.89769999331517738;
    let tth = 2. / 3.;
    let cc: [f64; 8] = [
        5.77215664901532861e-01,
        -4.20026350340952355e-02,
        -4.21977345555443367e-02,
        7.21894324666309954e-03,
        -2.15241674114950973e-04,
        -2.01348547807882387e-05,
        1.13302723198169588e-06,
        6.11609510448141582e-09,
    ];
    let xx: f64 = z.re;
    let yy: f64 = z.im;
    let caz: f64 = z.norm();
    let cscl: C64 = c64(1. / tol, 0.0);
    let crsc: C64 = c64(tol, 0.0);
    let css: [C64; 3] = [cscl, C64::ONE, crsc];
    let csr: [C64; 3] = [crsc, C64::ONE, cscl];
    let bry: [f64; 3] = [1e3 * D1MACH[0] / tol, tol / (1e3 * D1MACH[0]), D1MACH[1]];
    let mut nz = 0;
    iflag = 0;
    koded = kode;
    let rz: C64 = 2.0 / z;
    inu = (fnu + 0.5) as i32;
    let dnu: f64 = fnu - f64::from(inu);
    // Definitions for silencing initialization warnings.
    s1 = C64::ZERO;
    s2 = C64::ZERO;
    ck = C64::ZERO;
    dnu2 = 0.0;
    let mut goto: Goto = 'pre: {
        if dnu.abs() != 0.5 {
            if dnu.abs() > tol {
                dnu2 = dnu * dnu;
            }
            if caz <= r1 {
                //
                //    SERIES FOR ABS(Z) <= R1
                //
                fc = 1.;
                // Unlike in xsf, ln(2/z) and p2 (2/z) below don't use `rz = 2/z` if it overflows.
                smu = if rz.is_finite() {
                    rz.ln()
                } else {
                    LN_2 - z.ln()
                };
                fmu = smu * dnu;
                csh = fmu.sinh();
                cch = fmu.cosh();
                // Unlike in xsf, `fc` and `smu` keep their limits for `dnu -> 0` if `|dnu| <= tol`
                // instead of only if `dnu = 0`, as `1 / sin(fc)` overflows for a subnormal `dnu`.
                if dnu.abs() > tol {
                    fc = dnu * pi;
                    fc *= 1. / fc.sin();
                    smu = csh / dnu;
                }
                a2 = 1. + dnu;
                //
                // GAM(1-Z)*GAM(1+Z)=PI*Z/SIN(PI*Z), T1=1/GAM(1-DNU), T2=1/GAM(1+DNU)
                //
                // Unlike in xsf, `t1` and `t2` come from `rgamma`, as the series amplifies the
                // rounding errors of `exp(-gamln(a2))` and `1 / (t2 * fc)`.
                t2 = rgamma(a2);
                t1 = rgamma(1. - dnu);
                if dnu.abs() <= 0.1 {
                    //
                    // SERIES FOR F0 TO RESOLVE INDETERMINACY FOR SMALL ABS(DNU)
                    //
                    ak = 1.;
                    s = cc[0];
                    for k in 2..9_usize {
                        ak *= dnu2;
                        tm = cc[k - 1] * ak;
                        s += tm;
                        if tm.abs() < tol {
                            break;
                        }
                    }
                    g1 = -s;
                } else {
                    g1 = (t1 - t2) / (dnu + dnu);
                }
                g2 = 0.5 * (t1 + t2);
                f = fc * (g1 * cch + smu * g2);
                pt = fmu.exp();
                p = (0.5 / t2) * pt;
                q = 0.5 / t1 / pt;
                s1 = f;
                s2 = p;
                ak = 1.0;
                a1 = 1.0;
                ck = C64::ONE;
                bk = 1.0 - dnu2;
                if (inu <= 0) && (n <= 1) {
                    //
                    // GENERATE K(FNU,Z), 0.0D0  <=  FNU  <  0.5D0 AND N=1
                    //
                    if caz >= tol {
                        cz = z * z * 0.25;
                        t1 = 0.25 * caz * caz;
                        loop {
                            f = (f * ak + p + q) / bk;
                            p /= ak - dnu;
                            q /= ak + dnu;
                            rk = 1.0 / ak;
                            ck *= cz * rk;
                            s1 += ck * f;
                            a1 *= t1 * rk;
                            bk += ak + ak + 1.0;
                            ak += 1.0;
                            if !(a1 > tol) {
                                break;
                            }
                        }
                    }
                    y[0] = s1;
                    if koded == 1 {
                        return nz;
                    }
                    y[0] = s1 * z.exp();
                    return nz;
                }
                //
                // GENERATE K(DNU,Z) AND K(DNU+1,Z) FOR FORWARD RECURRENCE
                //
                if caz >= tol {
                    cz = z * z * 0.25;
                    t1 = 0.25 * caz * caz;
                    loop {
                        f = (f * ak + p + q) / bk;
                        p *= 1.0 / (ak - dnu);
                        q *= 1.0 / (ak + dnu);
                        rk = 1. / ak;
                        ck *= cz * rk;
                        s1 += ck * f;
                        s2 += ck * (p - f * ak);
                        a1 *= t1 * rk;
                        bk += ak + ak + 1.0;
                        ak += 1.0;
                        if !(a1 > tol) {
                            break;
                        }
                    }
                }
                kflag = 2;
                bk = smu.re;
                a1 = fnu + 1.;
                ak = a1 * bk.abs();
                if ak > alim {
                    kflag = 3;
                }
                p2 = s2 * css[(kflag - 1) as usize];
                s2 = if rz.is_finite() {
                    p2 * rz
                } else {
                    2.0 * p2 / z
                };
                s1 *= css[(kflag - 1) as usize];
                if koded != 1 {
                    f = z.exp();
                    s1 *= f;
                    s2 *= f;
                }
                break 'pre Goto::L100;
            }
        }
        //
        // IFLAG=0 MEANS NO UNDERFLOW OCCURRED
        // IFLAG=1 MEANS AN UNDERFLOW OCCURRED- COMPUTATION PROCEEDS WITH
        // KODED=2 AND A TEST FOR ON SCALE VALUES IS MADE DURING FORWARD
        // RECURSION
        //
        coef = rthpi / z.sqrt();
        kflag = 2;
        if koded != 2 {
            if xx > alim {
                koded = 2;
                iflag = 1;
                kflag = 2;
            } else {
                a1 = (-xx).exp() * css[(kflag - 1) as usize].re;
                pt = a1 * C64::cis(yy).conj();
                coef *= pt;
            }
        }

        // Unlike in xsf, take K_fnu and K_(fnu+1) from the large-argument expansion where binu uses
        // it for I above fnul, as the forward recurrence from dnu takes fnu steps.
        let (.., rl, fnul) = MACH;
        if fnu > fnul && !k_uses_uniform(caz, fnu, fnu + f64::from(n - 1)) {
            // DLMF 10.40.2, for |z| >= fnu^2 / 2 and Re(z) >= 0, where the remainder is at most
            // 2e^2 times the first omitted term (DLMF 10.40.10-12).
            if iflag == 1 {
                // kscl would round Im(z) together with the argument of the sum
                coef *= C64::cis(yy).conj();
            }
            let k =
                |v: f64| large_argument_sums(4.0 * v * v, z, rl, tol).map(|(_, sum)| coef * sum);
            let Some(first) = k(fnu) else { return -2 };
            s1 = first;
            if n > 1 {
                let Some(second) = k(fnu + 1.0) else {
                    return -2;
                };
                s2 = second;
            }
            ck = (fnu + 1.0) * rz;
            zd = c64(xx, 0.0);
            break 'pre if iflag == 1 { Goto::L190 } else { Goto::L130 };
        }

        if dnu.abs() == 0.5 {
            s1 = coef;
            s2 = coef;
            break 'pre Goto::L100;
        }
        //
        //    MILLER ALGORITHM FOR ABS(Z) > R1
        //
        ak = (pi * dnu).cos().abs();
        if ak == 0. {
            s1 = coef;
            s2 = coef;
            break 'pre Goto::L100;
        }
        fhs = (0.25 - dnu2).abs();
        if fhs == 0. {
            s1 = coef;
            s2 = coef;
            break 'pre Goto::L100;
        }
        //
        // COMPUTE R2=F(E). IF ABS(Z) >= R2, USE FORWARD RECURRENCE TO
        // DETERMINE THE BACKWARD INDEX K. R2=F(E) IS A STRAIGHT LINE ON
        // 12 <= E <= 60. E IS COMPUTED FROM 2**(-E)=B**(1-DIGITS(0.0_dp))=
        // TOL WHERE B IS THE BASE OF THE ARITHMETIC.
        //
        t1 = (I1MACH[13] - 1.0) * D1MACH[4] * (LN_10 / LN_2);
        t1 = t1.max(12.0).min(60.0);
        t2 = tth * t1 - 6.0;
        t1 = yy.atan2(xx).abs();
        'l80: {
            if t2 <= caz {
                //
                // FORWARD RECURRENCE LOOP WHEN ABS(Z) >= R2
                //
                etest = ak / (pi * caz * tol);
                fk = 1.0;
                if etest < 1.0 {
                    break 'l80;
                }
                fks = 2.0;
                rk = caz + caz + 2.0;
                a1 = 0.0;
                a2 = 1.0;
                for i in 1..=kmax {
                    ak = fhs / fks;
                    bk = rk / (fk + 1.0);
                    tm = a2;
                    a2 = bk * a2 - ak * a1;
                    a1 = tm;
                    rk += 2.;
                    fks += fk + fk + 2.0;
                    fhs += fk + fk;
                    fk += 1.0;
                    tm = a2.abs() * fk;
                    if etest < tm {
                        /* goto 160 */
                        break;
                    }
                    if i == kmax {
                        /* Didn't break so goes to 310 */
                        return -2;
                    }
                }

                /* 160 */
                fk += spi * t1 * (t2 / caz).sqrt();
                fhs = (0.25 - dnu2).abs();
            } else {
                //
                // COMPUTE BACKWARD INDEX K FOR ABS(Z) < R2
                //
                a2 = caz.sqrt();
                ak *= fpi / (tol * a2.sqrt());
                aa = 3.0 * t1 / (1.0 + caz);
                bb = 14.7 * t1 / (28.0 + caz);
                ak = (ak.ln() + caz * aa.cos() / (1.0 + 0.008 * caz)) / bb.cos();
                fk = 0.12125 * ak * ak / caz + 1.5;
            }
        }
        // L80:
        //
        // BACKWARD RECURRENCE LOOP FOR MILLER ALGORITHM
        //
        k = fk as i32;
        fk = f64::from(k);
        fks = fk * fk;
        p1 = C64::ZERO;
        p2 = c64(tol, 0.0);
        cs = p2;
        for _ in 1..=k {
            a1 = fks - fk;
            a2 = (fks + fk) / (a1 + fhs);
            rk = 2.0 / (fk + 1.);
            t1 = (fk + xx) * rk;
            t2 = yy * rk;
            pt = p2;
            p2 = (p2 * c64(t1, t2) - p1) * a2;
            p1 = pt;
            cs += p2;
            fks = a1 - fk + 1.0;
            fk -= 1.0;
        }

        //
        // COMPUTE (P2/CS)=(P2/ABS(CS))*(CONJG(CS)/ABS(CS)) FOR BETTER SCALING
        //
        tm = cs.norm();
        pt = c64(1.0 / tm, 0.0);
        s1 = pt * p2;
        cs = cs.conj() * pt;
        s1 *= coef * cs;
        if (inu <= 0) && (n <= 1) {
            zd = z;
            if iflag == 1 {
                break 'pre Goto::L190;
            }
            break 'pre Goto::L130;
        }
        //
        // COMPUTE P1/P2=(P1/ABS(P2)*CONJG(P2)/ABS(P2) FOR SCALING
        //
        tm = p2.norm();
        pt = c64(1.0 / tm, 0.0);
        p1 = pt * p1;
        p2 = p2.conj() * pt;
        pt = p1 * p2;
        s2 = s1 * (1. + (dnu + 0.5 - pt) / z);
        //
        // FORWARD RECURSION ON THE THREE TERM RECURSION RELATION WITH
        // SCALING NEAR EXPONENT EXTREMES ON KFLAG=1 OR KFLAG=3
        //
        Goto::L100
    };
    loop {
        match goto {
            Goto::L100 => {
                ck = (dnu + 1.) * rz;
                if n == 1 {
                    inu -= 1;
                }
                if inu <= 0 {
                    if n <= 1 {
                        s1 = s2;
                    }
                    zd = z;
                    if iflag == 1 {
                        goto = Goto::L190;
                        continue;
                    }
                    goto = Goto::L130;
                    continue;
                }
                inub = 1;
                if iflag == 1 {
                    goto = Goto::L160;
                    continue;
                }
                goto = Goto::L110;
            },
            Goto::L110 => {
                p1 = csr[(kflag - 1) as usize];
                ascle = bry[(kflag - 1) as usize];
                for _ in inub..=inu {
                    st = s2;
                    s2 = ck * s2 + s1;
                    s1 = st;
                    ck += rz;
                    if kflag < 3 {
                        p2 = s2 * p1;
                        p2m = p2.linf_norm();
                        if p2m > ascle {
                            kflag += 1;
                            ascle = bry[(kflag - 1) as usize];
                            s1 *= p1;
                            s2 = p2;
                            s1 *= css[(kflag - 1) as usize];
                            s2 *= css[(kflag - 1) as usize];
                            p1 = csr[(kflag - 1) as usize];
                        }
                    }
                }
                if n == 1 {
                    s1 = s2;
                }
                goto = Goto::L130;
            },
            Goto::L130 => {
                y[0] = s1 * csr[(kflag - 1) as usize];
                if n == 1 {
                    return nz;
                }
                y[1] = s2 * csr[(kflag - 1) as usize];
                if n == 2 {
                    return nz;
                }
                kk = 2;
                goto = Goto::L140;
            },
            Goto::L140 => {
                kk += 1;
                if kk > n {
                    return nz;
                }
                p1 = csr[(kflag - 1) as usize];
                ascle = bry[(kflag - 1) as usize];
                for i in kk..=n {
                    p2 = s2;
                    s2 = ck * s2 + s1;
                    s1 = p2;
                    ck += rz;
                    p2 = s2 * p1;
                    y[(i - 1) as usize] = p2;
                    if kflag < 3 {
                        p2m = p2.linf_norm();
                        if p2m > ascle {
                            kflag += 1;
                            ascle = bry[(kflag - 1) as usize];
                            s1 *= p1;
                            s2 = p2;
                            s1 *= css[(kflag - 1) as usize];
                            s2 *= css[(kflag - 1) as usize];
                            p1 = csr[(kflag - 1) as usize];
                        }
                    }
                }
                return nz;
            },
            //
            // IFLAG=1 CASES, FORWARD RECURRENCE ON SCALED VALUES ON UNDERFLOW
            //
            Goto::L160 => {
                elm = (-elim).exp();
                zd = z;
                xd = xx;
                yd = yy;
                ic = -1;
                j = 2;
                goto = 'l160: {
                    i = 1;
                    while i < (inu + 1) {
                        st = s2;
                        s2 = ck * s2 + s1;
                        s1 = st;
                        ck += rz;
                        as_ = s2.norm();
                        alas = as_.ln();
                        p2r = alas - xd;
                        if p2r >= -elim {
                            p2 = -zd + s2.ln();
                            p2r = p2.re;
                            p2i = p2.im;
                            p2m = p2r.exp() / tol;
                            p1 = p2m * C64::cis(p2i);
                            if uchk(p1, tol) == 0 {
                                j = 3 - j;
                                cy[(j - 1) as usize] = p1;
                                if ic == i - 1 {
                                    break 'l160 Goto::L180;
                                }
                                ic = i;
                                i += 1;
                                continue;
                            }
                        }
                        if alas >= 0.5 * elim {
                            xd -= elim;
                            s1 *= elm;
                            s2 *= elm;
                            zd = c64(xd, yd);
                        }
                        i += 1;
                    }
                    if n == 1 {
                        s1 = s2;
                    }
                    Goto::L190
                };
            },
            Goto::L180 => {
                kflag = 1;
                inub = i + 1;
                s2 = cy[(j - 1) as usize];
                j = 3 - j;
                s1 = cy[(j - 1) as usize];
                if inub <= inu {
                    goto = Goto::L110;
                    continue;
                }
                if n == 1 {
                    s1 = s2;
                }
                goto = Goto::L130;
            },
            Goto::L190 => {
                y[0] = s1;
                if n != 1 {
                    y[1] = s2;
                }
                nz = kscl(zd, fnu, n, y, rz, tol, elim);
                inu = n - nz;
                if inu <= 0 {
                    return nz;
                }
                kk = nz + 1;
                s1 = y[(kk - 1) as usize];
                y[(kk - 1) as usize] = s1 * csr[0];
                if inu == 1 {
                    return nz;
                }
                kk = nz + 2;
                s2 = y[(kk - 1) as usize];
                y[(kk - 1) as usize] = s2 * csr[0];
                if inu == 2 {
                    return nz;
                }
                t2 = fnu + f64::from(kk - 1);
                ck = t2 * rz;
                kflag = 1;
                goto = Goto::L140;
            },
        }
    }
}

/// Whether the uniform I expansion uses the rotated J expansion in `uni2`.
#[inline]
pub(super) fn uses_uni2(z: C64) -> bool {
    z.im.abs() > z.re.abs() * SQRT_3
}

fn buni(
    z: C64,
    fnu: f64,
    kode: i32,
    n: i32,
    y: &mut [C64],
    nui: i32,
    nlast: &mut i32,
    fnul: f64,
    tol: f64,
    elim: f64,
    alim: f64,
) -> i32 {
    //***BEGIN PROLOGUE  ZBUNI
    //***REFER TO  ZBESI,ZBESK
    //
    //     ZBUNI COMPUTES THE I BESSEL FUNCTION FOR LARGE CABS(Z).GT.
    //     FNUL AND FNU+N-1.LT.FNUL. THE ORDER IS INCREASED FROM
    //     FNU+N-1 GREATER THAN FNUL BY ADDING NUI AND COMPUTING
    //     ACCORDING TO THE UNIFORM ASYMPTOTIC EXPANSION FOR I(FNU,Z)
    //     ON IFORM=1 AND THE EXPANSION FOR J(FNU,Z) ON IFORM=2
    //
    //***ROUTINES CALLED  ZUNI1,ZUNI2,AZABS,D1MACH
    //***END PROLOGUE  ZBUNI

    let mut cscl: C64;
    let mut cscr: C64;
    let rz: C64;
    let mut st: C64;
    let mut s1: C64;
    let mut s2: C64;
    let mut ax: f64;
    let mut ay: f64;
    let mut fnui: f64;
    let mut ascle: f64;
    let mut str: f64;
    let mut sti: f64;
    let mut stm: f64;
    let mut iflag: i32;
    let mut k: i32;
    let nl: i32;
    let mut nz: i32;
    let mut nw: i32 = 0; // uninitialized in C++
    let mut cy = [C64::ZERO; 2];
    let mut bry = [0.0_f64; 3];

    nz = 0;
    let uni = if uses_uni2(z) { uni2 } else { uni1 };
    if nui == 0 {
        uni(z, fnu, kode, n, y, &mut nw, nlast, fnul, tol, elim, alim, 0.0);
        if nw < 0 {
            nz = -1;
            if nw == -2 {
                nz = -2;
            }
            return nz;
        }
        return nw;
    }

    fnui = f64::from(nui);
    let dfnu: f64 = fnu + f64::from(n - 1);
    let gnu: f64 = dfnu + fnui;
    //
    // ASYMPTOTIC EXPANSION FOR I(FNU,Z) FOR LARGE FNU, UNI1 IN |ARG(Z)| <= PI/3, ELSE UNI2
    //
    uni(z, gnu, kode, 2, &mut cy, &mut nw, nlast, fnul, tol, elim, alim, 0.0);
    if nw >= 0 {
        if nw != 0 {
            *nlast = n;
            return nz;
        }
        ay = cy[0].norm();
        //
        // SCALE BACKWARD RECURRENCE, BRY(3) IS DEFINED BUT NEVER USED
        //
        bry[0] = 1e3 * D1MACH[0] / tol;
        bry[1] = tol / (1e3 * D1MACH[0]);
        bry[2] = bry[1];
        iflag = 2;
        ascle = bry[1];
        ax = 1.0;
        cscl = c64(ax, 0.0);
        if ay <= bry[0] {
            iflag = 1;
            ascle = bry[0];
            ax = 1.0 / tol;
            cscl = c64(ax, 0.0);
        } else if ay >= bry[1] {
            iflag = 3;
            ascle = bry[2];
            ax = tol;
            cscl = c64(ax, 0.0);
        }
        ay = 1.0 / ax;
        cscr = c64(ay, 0.0);
        s1 = cy[1] * cscl;
        s2 = cy[0] * cscl;
        rz = 2.0 / z;
        for _ in 1..=nui {
            st = s2;
            s2 = (dfnu + fnui) * rz * st + s1;
            s1 = st;
            fnui -= 1.0;
            if iflag < 3 {
                st = s2 * cscr;
                str = st.re.abs();
                sti = st.im.abs();
                stm = str.max(sti);
                if stm > ascle {
                    iflag += 1;
                    ascle = bry[(iflag - 1) as usize];
                    s1 *= cscr;
                    s2 = st;
                    ax *= tol;
                    ay = 1.0 / ax;
                    cscl = c64(ax, 0.0);
                    cscr = c64(ay, 0.0);
                    s1 *= cscl;
                    s2 *= cscl;
                }
            }
        }
        y[(n - 1) as usize] = s2 * cscr;
        // Unlike in xsf (see `i_max_log`)
        if !y[(n - 1) as usize].is_finite() {
            return -1;
        }
        if n == 1 {
            return nz;
        }
        nl = n - 1;
        fnui = f64::from(nl);
        k = nl;
        for _ in 0..nl {
            st = s2;
            s2 = (fnu + fnui) * rz * s2 + s1;
            s1 = st;
            st = s2 * cscr;
            if !st.is_finite() {
                return -1;
            }
            y[(k - 1) as usize] = st;
            fnui -= 1.0;
            k -= 1;
            if iflag < 3 {
                str = st.re.abs();
                sti = st.im.abs();
                stm = str.max(sti);
                if stm > ascle {
                    iflag += 1;
                    ascle = bry[(iflag - 1) as usize];
                    s1 *= cscr;
                    s2 = st;
                    ax *= tol;
                    ay = 1.0 / ax;
                    cscl = c64(ax, 0.0);
                    cscr = c64(ay, 0.0);
                    s1 *= cscl;
                    s2 *= cscl;
                }
            }
        }
        return nz;
    }
    nz = -1;
    if nw == -2 {
        nz = -2;
    }
    nz
}

fn bunk(
    z: C64,
    fnu: f64,
    kode: i32,
    mr: i32,
    n: i32,
    y: &mut [C64],
    tol: f64,
    elim: f64,
    alim: f64,
) -> i32 {
    //***BEGIN PROLOGUE  ZBUNK
    //***REFER TO  ZBESK,ZBESH
    //
    //     ZBUNK COMPUTES THE K BESSEL FUNCTION FOR FNU.GT.FNUL.
    //     ACCORDING TO THE UNIFORM ASYMPTOTIC EXPANSION FOR K(FNU,Z)
    //     IN ZUNK1 AND THE EXPANSION FOR H(2,FNU,Z) IN ZUNK2
    //
    //***ROUTINES CALLED  ZUNK1,ZUNK2
    //***END PROLOGUE  ZBUNK

    let mut nz = 0;
    let ax: f64 = z.re.abs() * 1.7321;
    let ay: f64 = z.im.abs();

    if ay <= ax {
        //
        // Asymptotic expansion for K(FNU,Z) for large FNU applied in
        // -PI/3 <= ARG(Z) <= PI/3
        //
        nz = unk1(z, fnu, kode, mr, n, y, tol, elim, alim);
    } else {
        //
        // Asymptotic expansion for H(2, FNU, Z*EXP(M*HPI)) for large FNU
        // applied in PI/3 < ABS(ARG(Z)) <= PI/2 where M = +I or -I and HPI = PI/2
        //
        nz = unk2(z, fnu, kode, mr, n, y, tol, elim, alim);
    }
    nz
}

fn gamln(z: f64) -> f64 {
    //***BEGIN PROLOGUE  DGAMLN
    //***DATE WRITTEN   830501   (YYMMDD)
    //***REVISION DATE  830501   (YYMMDD)
    //***CATEGORY NO.  B5F
    //***KEYWORDS  GAMMA FUNCTION,LOGARITHM OF GAMMA FUNCTION
    //***AUTHOR  AMOS, DONALD E., SANDIA NATIONAL LABORATORIES
    //***PURPOSE  TO COMPUTE THE LOGARITHM OF THE GAMMA FUNCTION
    //***DESCRIPTION
    //
    //               **** A DOUBLE PRECISION ROUTINE ****
    //         DGAMLN COMPUTES THE NATURAL LOG OF THE GAMMA FUNCTION FOR
    //         Z.GT.0.  THE ASYMPTOTIC EXPANSION IS USED TO GENERATE VALUES
    //         GREATER THAN ZMIN WHICH ARE ADJUSTED BY THE RECURSION
    //         G(Z+1)=Z*G(Z) FOR Z.LE.ZMIN.  THE FUNCTION WAS MADE AS
    //         PORTABLE AS POSSIBLE BY COMPUTIMG ZMIN FROM THE NUMBER OF BASE
    //         10 DIGITS IN A WORD, RLN=AMAX1(-ALOG10(R1MACH(4)),0.5E-18)
    //         LIMITED TO 18 DIGITS OF (RELATIVE) ACCURACY.
    //
    //         SINCE INTEGER ARGUMENTS ARE COMMON, A TABLE LOOK UP ON 100
    //         VALUES IS USED FOR SPEED OF EXECUTION.
    //
    //     DESCRIPTION OF ARGUMENTS
    //
    //         INPUT      Z IS D0UBLE PRECISION
    //           Z      - ARGUMENT, Z.GT.0.0D0
    //
    //         OUTPUT      DGAMLN IS DOUBLE PRECISION
    //           DGAMLN  - NATURAL LOG OF THE GAMMA FUNCTION AT Z.NE.0.0D0
    //           IERR    - ERROR FLAG
    //                     IERR=0, NORMAL RETURN, COMPUTATION COMPLETED
    //                     IERR=1, Z.LE.0.0D0,    NO COMPUTATION
    //
    //
    //***REFERENCES  COMPUTATION OF BESSEL FUNCTIONS OF COMPLEX ARGUMENT
    //                 BY D. E. AMOS, SAND83-0083, MAY, 1983.
    //***ROUTINES CALLED  I1MACH,D1MACH
    //***END PROLOGUE  DGAMLN

    let i1m: i32;
    let mz: i32;
    let fln: f64;
    let fz: f64;
    let rln: f64;
    let mut s: f64;
    let tlg: f64;
    let mut trm: f64;
    let tst: f64;
    let t1: f64;
    let wdtol: f64;
    let zm: f64;
    let zmin: f64;
    let mut zp: f64;
    let zsq: f64;
    let con: f64 = 1.83787706640934548; /* LN(2*PI) */
    if z > 0.0 {
        if z <= 101.0 {
            let nz = z as i32;
            fz = z - f64::from(nz);
            if fz <= 0.0 && nz <= 100 {
                return DGAMLN_GLN[(nz - 1) as usize];
            }
        }
        wdtol = D1MACH[3].max(1e-18);
        i1m = I1MACH[13] as i32;
        rln = D1MACH[4] * f64::from(i1m);
        fln = rln.min(20.).max(3.0) - 3.0;
        zm = 1.8 + 0.3875 * fln;
        mz = (zm as i32) + 1;
        zmin = f64::from(mz);
        // Unlike in xsf, `z < zmin` uses `lgam` instead of the asymptotic expansion at `z + zinc`,
        // as subtracting the log of the shift product cancels.
        if z < zmin {
            return lgam(z);
        }
        zp = 1. / z;
        t1 = DGAMLN_CF[0] * zp;
        s = t1;
        if zp >= wdtol {
            zsq = zp * zp;
            tst = t1 * wdtol;
            for i in 2..23_usize {
                zp *= zsq;
                trm = DGAMLN_CF[i - 1] * zp;
                if trm.abs() < tst {
                    break;
                }
                s += trm;
            }
        }

        tlg = z.ln();
        return z * (tlg - 1.0) + 0.5 * (con - tlg) + s;
    }
    // Zero or negative argument
    f64::NAN
}

fn mlri(z: C64, fnu: f64, kode: i32, n: i32, y: &mut [C64], tol: f64) -> i32 {
    //***BEGIN PROLOGUE  ZMLRI
    //***REFER TO  ZBESI,ZBESK
    //
    //     ZMLRI COMPUTES THE I BESSEL FUNCTION FOR RE(Z).GE.0.0 BY THE
    //     MILLER ALGORITHM NORMALIZED BY A NEUMANN SERIES.
    //
    //***ROUTINES CALLED  DGAMLN,D1MACH,AZABS,AZEXP,AZLOG,ZMLT
    //***END PROLOGUE  ZMLRI

    let mut ck: C64;
    let mut pt: C64;
    let mut p1: C64;
    let mut p2: C64;
    let mut sum: C64;
    let mut ack: f64;
    let mut ak: f64;
    let mut ap: f64;
    let mut at: f64;
    let mut bk: f64;
    let mut fkap: f64;
    let mut fkk: f64;
    let mut flam: f64;
    let mut rho: f64;
    let mut tst: f64;
    let mut i: i32;
    let mut itime: i32;
    let mut k: i32;
    let mut m: i32;
    let scle: f64 = D1MACH[0] / tol;
    let nz: i32 = 0;
    let az: f64 = z.norm();
    let x: f64 = z.re;
    let iaz: i32 = az as i32;
    let ifnu: i32 = fnu as i32;
    let inu: i32 = ifnu + n - 1;
    at = f64::from(iaz + 1);
    ck = at / z;
    let rz: C64 = 2.0 / z;
    p1 = C64::ZERO;
    p2 = C64::ONE;
    ack = (at + 1.0) / az;
    rho = ack + (ack * ack - 1.).sqrt();
    let rho2: f64 = rho * rho;
    tst = (rho2 + rho2) / ((rho2 - 1.0) * (rho - 1.0));
    tst /= tol;
    //
    // COMPUTE RELATIVE TRUNCATION ERROR INDEX FOR SERIES
    //
    ak = at;
    i = 1;
    while i < 81 {
        pt = p2;
        p2 = p1 - ck * p2;
        p1 = pt;
        ck += rz;
        ap = p2.norm();
        if ap > tst * ak * ak {
            break;
        }
        ak += 1.0;
        if i == 80 {
            /* Exhausted loop without break */
            return -2;
        }
        i += 1;
    }
    i += 1;
    k = 0;
    if inu >= iaz {
        //
        // COMPUTE RELATIVE TRUNCATION ERROR FOR RATIOS
        //
        p1 = C64::ZERO;
        p2 = C64::ONE;
        at = f64::from(inu + 1);
        ck = at / z;
        ack = at / az;
        tst = (ack / tol).sqrt();
        itime = 1;
        k = 1;
        while k < 81 {
            pt = p2;
            p2 = p1 - ck * p2;
            p1 = pt;
            ck += rz;
            ap = p2.norm();
            if ap >= tst {
                if itime == 2 {
                    break;
                }
                ack = ck.norm();
                flam = ack + (ack * ack - 1.0).sqrt();
                fkap = ap / p1.norm();
                rho = flam.min(fkap);
                tst *= (rho / (rho * rho - 1.0)).sqrt();
                itime = 2;
            }
            if k == 80 {
                /* Exhausted loop without break */
                return -2;
            }
            k += 1;
        }
    }
    //
    // BACKWARD RECURRENCE AND SUM NORMALIZING RELATION
    //
    k += 1;
    let kk: i32 = f64::from(i + iaz).max(f64::from(k + inu)) as i32;
    fkk = f64::from(kk);
    p1 = C64::ZERO;
    //
    // SCALE P2 AND SUM BY SCLE
    //
    p2 = c64(scle, 0.0);
    let fnf: f64 = fnu - f64::from(ifnu);
    let tfnf: f64 = fnf + fnf;
    // Unlike in xsf, this binomial coefficient isn't `exp` of a difference of `gamln`s, which
    // loses up to ~250 eps for `|z|` near `rl`
    bk = poch(fkk + 1.0, tfnf) / gamma(tfnf + 1.0);
    sum = C64::ZERO;
    let km: i32 = kk - inu;
    for _ in 1..=km {
        pt = p2;
        p2 = p1 + (fkk + fnf) * rz * p2;
        p1 = pt;
        ak = 1. - tfnf / (fkk + tfnf);
        ack = bk * ak;
        sum += (ack + bk) * p1;
        bk = ack;
        fkk -= 1.;
    }
    y[(n - 1) as usize] = p2;
    if n != 1 {
        for i in 2..=n {
            pt = p2;
            p2 = p1 + (fkk + fnf) * rz * p2;
            p1 = pt;
            ak = 1. - tfnf / (fkk + tfnf);
            ack = bk * ak;
            sum += (ack + bk) * p1;
            bk = ack;
            fkk -= 1.;
            m = n - i + 1;
            y[(m - 1) as usize] = p2;
        }
    }
    if ifnu > 0 {
        for _ in 1..=ifnu {
            pt = p2;
            p2 = p1 + (fkk + fnf) * rz * p2;
            p1 = pt;
            ak = 1. - tfnf / (fkk + tfnf);
            ack = bk * ak;
            sum += (ack + bk) * p1;
            bk = ack;
            fkk -= 1.;
        }
    }
    pt = z;
    if kode == 2 {
        pt -= x;
    }
    // Unlike in xsf, `exp(z)` is a separate factor, as the rounding of the sum in its argument
    // loses ~|z| ε
    p1 = -fnf * rz.ln();
    ap = gamln(1. + fnf);
    let ez = pt.exp();
    pt = p1 - ap;
    //
    // THE DIVISION EXP(PT)/(SUM+P2) IS ALTERED TO AVOID OVERFLOW
    // IN THE DENOMINATOR BY SQUARING LARGE QUANTITIES
    //
    p2 += sum;
    ap = p2.norm();
    p1 = c64(1. / ap, 0.0);
    ck = ez * pt.exp() * p1;
    pt = p2.conj() * p1;
    let cnorm: C64 = ck * pt;
    for i in 0..n {
        y[i as usize] *= cnorm;
    }
    nz
}

fn kscl(zr: C64, fnu: f64, n: i32, y: &mut [C64], rz: C64, tol: f64, elim: f64) -> i32 {
    //***BEGIN PROLOGUE  ZKSCL
    //***REFER TO  ZBESK
    //
    //     SET K FUNCTIONS TO ZERO ON UNDERFLOW, CONTINUE RECURRENCE
    //     ON SCALED FUNCTIONS UNTIL TWO MEMBERS COME ON SCALE, THEN
    //     RETURN WITH MIN(NZ+2,N) VALUES SCALED BY 1/TOL.
    //
    //***ROUTINES CALLED  ZUCHK,AZABS,AZLOG
    //***END PROLOGUE  ZKSCL

    let mut cy = [C64::ZERO; 2];
    // NOTE: C++ `as` and `fn` are Rust keywords, renamed to `as_` and `fn_`
    let mut as_: f64;
    let mut acs: f64;
    let mut alas: f64;
    let mut xx: f64;
    let mut s1: C64;
    let mut s2: C64;
    let mut cs: C64;
    let mut ck: C64;
    let mut zd: C64;
    let mut nz = 0;
    let mut ic = 0;
    let nn = if n > 2 { 2 } else { n };
    let mut kk;
    let elm = (-elim).exp();
    xx = zr.re;

    for i in 1..=nn {
        s1 = y[(i - 1) as usize];
        cy[(i - 1) as usize] = s1;
        as_ = s1.norm();
        acs = -zr.re + as_.ln();
        nz += 1;
        y[(i - 1) as usize] = C64::ZERO;
        if acs < -elim {
            continue;
        }
        cs = -zr + s1.ln();
        cs = (cs.re.exp() / tol) * C64::cis(cs.im);
        if uchk(cs, tol) == 0 {
            y[(i - 1) as usize] = cs;
            nz -= 1;
            ic = i;
        }
    }
    if n == 1 {
        return nz;
    }
    if ic <= 1 {
        y[0] = C64::ZERO;
        nz = 2;
    }
    if n == 2 {
        return nz;
    }
    if nz == 0 {
        return nz;
    }

    let fn_: f64 = fnu + 1.;
    ck = fn_ * rz;
    s1 = cy[0];
    s2 = cy[1];
    let zri: f64 = zr.im;
    zd = zr;
    for i in 3..=n {
        kk = i;
        cs = s2;
        s2 *= ck;
        s2 += s1;
        s1 = cs;
        ck += rz;
        as_ = s2.norm();
        alas = as_.ln();
        acs = alas - xx;
        nz += 1;
        y[(i - 1) as usize] = C64::ZERO;
        if acs >= -elim {
            cs = s2.ln();
            cs -= zd;
            cs = (cs.re.exp() / tol) * C64::cis(cs.im);
            if uchk(cs, tol) == 0 {
                y[(i - 1) as usize] = cs;
                nz -= 1;
                if ic == kk - 1 {
                    nz = kk - 2;
                    for i in 0..nz {
                        y[i as usize] = C64::ZERO;
                    }
                    return nz;
                }
                ic = kk;
                continue;
            }
        }
        if alas >= 0.5 * elim {
            xx -= elim;
            zd = c64(xx, zri);
            s1 *= elm;
            s2 *= elm;
        }
    }
    nz = n;
    if ic == n {
        nz = n - 1;
    }

    for i in 0..nz {
        y[i as usize] = C64::ZERO;
    }
    nz
}

fn rati(z: C64, fnu: f64, n: i32, cy: &mut [C64], tol: f64) {
    //***BEGIN PROLOGUE  ZRATI
    //***REFER TO  ZBESI,ZBESK,ZBESH
    //
    //     ZRATI COMPUTES RATIOS OF I BESSEL FUNCTIONS BY BACKWARD
    //     RECURRENCE.  THE STARTING INDEX IS DETERMINED BY FORWARD
    //     RECURRENCE AS DESCRIBED IN J. RES. OF NAT. BUR. OF STANDARDS-B,
    //     MATHEMATICAL SCIENCES, VOL 77B, P111-114, SEPTEMBER, 1973,
    //     BESSEL FUNCTIONS I AND J OF COMPLEX ARGUMENT AND INTEGER ORDER,
    //     BY D. J. SOOKNE.
    //
    //***ROUTINES CALLED  AZABS,ZDIV
    //***END PROLOGUE  ZRATI

    let mut cdfnu: C64;
    let mut pt: C64;
    let mut p1: C64;
    let mut p2: C64;
    let mut t1: C64;
    let mut ak: f64;
    let mut ap1: f64;
    let mut ap2: f64;
    let mut flam: f64;
    let mut rho: f64;
    let mut test: f64;
    let mut id: i32;
    let mut itime: i32;
    let mut k: i32;

    let az: f64 = z.norm();
    let inu: i32 = fnu as i32;
    let idnu: i32 = inu + n - 1;
    let fdnu: f64 = f64::from(idnu);
    let magz: i32 = az as i32;
    let amagz: f64 = f64::from(magz + 1);
    let fnup: f64 = amagz.max(fdnu);
    id = idnu - magz - 1;
    itime = 1;
    k = 1;
    let rz: C64 = 2.0 / z;
    t1 = fnup * rz;
    p2 = -t1;
    p1 = C64::ONE;
    t1 += rz;
    if id > 0 {
        id = 0;
    }
    ap2 = p2.norm();
    ap1 = p1.norm();

    //
    // THE OVERFLOW TEST ON K(FNU+I-1,Z) BEFORE THE CALL TO CBKNX
    // GUARANTEES THAT P2 IS ON SCALE. SCALE TEST1 AND ALL SUBSEQUENT P2
    // VALUES BY AP1 TO ENSURE THAT AN OVERFLOW DOES NOT OCCUR PREMATURELY.
    //
    let arg: f64 = (ap2 + ap2) / (ap1 * tol);
    let test1: f64 = arg.sqrt();
    test = test1;
    let rap1: f64 = 1.0 / ap1;
    p1 *= rap1;
    p2 *= rap1;
    ap2 *= rap1;

    loop {
        k += 1;
        ap1 = ap2;
        pt = p2;
        p2 = p1 - t1 * p2;
        p1 = pt;
        t1 += rz;
        ap2 = p2.norm();
        if ap1 > test {
            break;
        }
        if itime != 2 {
            ak = t1.norm() * 0.5;
            flam = ak + (ak * ak - 1.0).sqrt();
            rho = (ap2 / ap1).min(flam);
            test = test1 * (rho / (rho * rho - 1.0)).sqrt();
            itime = 2;
        }
    }
    let kk: i32 = k + 1 - id;
    ak = f64::from(kk);
    let dfnu: f64 = fnu + f64::from(n) - 1.0;
    cdfnu = c64(dfnu, 0.0);
    t1 = c64(ak, 0.0);
    p1 = c64(1.0 / ap2, 0.0);
    p2 = C64::ZERO;

    for _i in 1..=kk {
        pt = p1;
        p1 = rz * (cdfnu + t1) * p1 + p2;
        p2 = pt;
        t1 -= 1.0;
    }

    if p1.re == 0. && p1.im == 0. {
        p1 = c64(tol, tol);
    }

    cy[(n - 1) as usize] = p2 / p1;
    if n == 1 {
        return;
    }
    k = n - 1;
    ak = f64::from(k);
    t1 = c64(ak, 0.0);
    cdfnu = fnu * rz;

    for _i in 2..=n {
        pt = cdfnu + t1 * rz + cy[k as usize];
        if pt == C64::ZERO {
            pt = c64(tol, tol);
        }
        cy[(k - 1) as usize] = 1.0 / pt;
        t1 -= 1.0;
        k -= 1;
    }
}

fn seri(z: C64, fnu: f64, kode: i32, n: i32, y: &mut [C64], tol: f64, elim: f64, alim: f64) -> i32 {
    //***BEGIN PROLOGUE  ZSERI
    //***REFER TO  ZBESI,ZBESK
    //
    //     ZSERI COMPUTES THE I BESSEL FUNCTION FOR REAL(Z).GE.0.0 BY
    //     MEANS OF THE POWER SERIES FOR LARGE CABS(Z) IN THE
    //     REGION CABS(Z).LE.2*SQRT(FNU+1). NZ=0 IS A NORMAL RETURN.
    //     NZ.GT.0 MEANS THAT THE LAST NZ COMPONENTS WERE SET TO ZERO
    //     DUE TO UNDERFLOW. NZ.LT.0 MEANS UNDERFLOW OCCURRED, BUT THE
    //     CONDITION CABS(Z).LE.2*SQRT(FNU+1) WAS VIOLATED AND THE
    //     COMPUTATION MUST BE COMPLETED IN ANOTHER ROUTINE WITH N=N-ABS(NZ).
    //
    //***ROUTINES CALLED  DGAMLN,D1MACH,ZUCHK,AZABS,ZDIV,AZLOG,ZMLT
    //***END PROLOGUE  ZSERI

    let mut ak1: C64;
    let mut ck: C64;
    let mut coef: C64;
    let mut crsc: C64;
    let mut cz: C64;
    let half_z: C64;
    let rz: C64;
    let mut s1: C64;
    let mut s2: C64;
    let mut w = [C64::ZERO; 2];
    let mut aa: f64;
    let acz: f64;
    let mut ak: f64;
    // NOTE: `ascle` and `ss` are uninitialized in C++; they are only read (if `iflag == 1`) after
    // they were set
    let mut ascle: f64 = 0.0;
    let mut atol: f64;
    let mut dfnu: f64;
    let mut fnup: f64;
    let mut rak1: f64;
    let mut rs: f64;
    let mut s: f64;
    let mut ss: f64 = 0.0;
    let ib: i32;
    let mut iflag: i32;
    let mut il: i32;
    let mut k: i32;
    let mut l: i32;
    let mut m: i32;
    let mut nn: i32;

    let mut nz = 0;
    let az: f64 = z.norm();
    if az == 0.0 {
        y[0] = C64::ZERO;
        if fnu == 0. {
            y[0] = C64::ONE;
        }
        if n == 1 {
            return nz;
        }
        for i in 1..n {
            y[i as usize] = C64::ZERO;
        }
        return nz;
    }
    let x: f64 = z.re;
    let arm: f64 = 1e3 * D1MACH[0];
    let rtr1: f64 = arm.sqrt();
    crsc = C64::ONE;
    iflag = 0;
    // Unlike in xsf, also sum the series for 0 < |z| < arm (where I_fnu(z) can be normal), with
    // ln(z/2) = ln(z) - ln(2) if z/2 can be subnormal.
    if az > 0.0 {
        half_z = 0.5 * z;
        cz = C64::ZERO;
        if az > rtr1 {
            cz = half_z * half_z;
        }
        acz = cz.norm();
        nn = n;
        ck = if az < 2.0 * D1MACH[0] {
            z.ln() - LN_2
        } else {
            half_z.ln()
        };
        loop {
            // L10:
            dfnu = fnu + f64::from(nn - 1);
            fnup = dfnu + 1.0;
            //
            // UNDERFLOW TEST
            //
            ak1 = ck * dfnu;
            ak = gamln(fnup);
            ak1 -= ak;
            if kode == 2 {
                ak1 -= x;
            }
            rak1 = ak1.re;
            'l20: {
                if !(rak1 > -elim) {
                    break 'l20;
                }
                // goto L30;
                // L30:
                if rak1 <= -alim {
                    iflag = 1;
                    ss = 1.0 / tol;
                    crsc = c64(tol, 0.0);
                    ascle = arm * ss;
                }
                ak = ak1.im;
                aa = rak1.exp();
                if iflag == 1 {
                    aa *= ss;
                }
                coef = aa * C64::cis(ak);
                atol = tol * acz / fnup;
                il = if nn > 2 { 2 } else { nn };
                for i in 1..=il {
                    dfnu = fnu + f64::from(nn - i);
                    fnup = dfnu + 1.0;
                    s1 = C64::ONE;
                    if acz >= tol * fnup {
                        ak1 = C64::ONE;
                        ak = fnup + 2.0;
                        s = fnup;
                        aa = 2.0;
                        loop {
                            rs = 1.0 / s;
                            ak1 *= cz;
                            ak1 *= rs;
                            s1 += ak1;
                            s += ak;
                            ak += 2.0;
                            aa *= acz;
                            aa *= rs;
                            if aa <= atol {
                                break;
                            }
                        }
                    }
                    s2 = s1 * coef;
                    w[(i - 1) as usize] = s2;
                    if iflag != 0 && uchk(s2, tol) != 0 {
                        break 'l20; // goto L20;
                    }
                    m = nn - i + 1;
                    y[(m - 1) as usize] = s2 * crsc;
                    if i != il {
                        coef *= dfnu / half_z;
                    }
                }
                if nn <= 2 {
                    return nz;
                }
                k = nn - 2;
                ak = f64::from(k);
                rz = 2.0 / z;
                'l60: {
                    if iflag != 1 {
                        ib = 3;
                        break 'l60;
                    }
                    // goto L80;
                    // L80:
                    //
                    // RECUR BACKWARD WITH SCALED VALUES
                    //
                    //
                    // EXP(-ALIM)=EXP(-ELIM)/TOL=APPROX. ONE PRECISION ABOVE THE
                    // UNDERFLOW LIMIT = ASCLE = D1MACH(1)*SS*1000
                    //
                    s1 = w[0];
                    s2 = w[1];
                    'l100: {
                        for l_ in 3..=nn {
                            l = l_;
                            ck = s2;
                            s2 = s1 + (ak + fnu) * rz * s2;
                            s1 = ck;
                            ck = s2 * crsc;
                            y[(k - 1) as usize] = ck;
                            ak -= 1.0;
                            k -= 1;
                            if ck.norm() > ascle {
                                break 'l100; // goto L100;
                            }
                        }
                        return nz;
                    }
                    // L100:
                    ib = l + 1;
                    if ib > nn {
                        return nz;
                    }
                    // goto L60;
                }
                // L60:
                for _i in ib..=nn {
                    y[(k - 1) as usize] = (ak + fnu) * rz * y[k as usize] + y[(k + 1) as usize];
                    ak -= 1.0;
                    k -= 1;
                }
                return nz;
            }
            // L20:
            nz += 1;
            y[(nn - 1) as usize] = C64::ZERO;
            //
            // RETURN WITH NZ < 0 IF ABS(Z*Z/4) > FNU+N-NZ-1 COMPLETE
            // THE CALCULATION IN CBINU WITH N=N-ABS(NZ)
            //
            if acz > dfnu {
                return -nz;
            }
            nn -= 1;
            if nn == 0 {
                return nz;
            }
            // goto L10;
        }
    }
    nz = n;
    if fnu == 0.0 {
        nz -= 1;
    }
    y[0] = C64::ZERO;
    if fnu == 0. {
        y[0] = C64::ONE;
    }
    if n == 1 {
        return nz;
    }
    for i in 1..n {
        y[i as usize] = C64::ZERO;
    }
    nz
}

fn s1s2(zr: C64, s1: &mut C64, s2: &mut C64, iuf: &mut i32) -> i32 {
    // Original AMOS prologue:
    //***BEGIN PROLOGUE  ZS1S2
    //***REFER TO  ZBESK,ZAIRY
    //
    //     ZS1S2 TESTS FOR A POSSIBLE UNDERFLOW RESULTING FROM THE
    //     ADDITION OF THE I AND K FUNCTIONS IN THE ANALYTIC CON-
    //     TINUATION FORMULA WHERE S1=K FUNCTION AND S2=I FUNCTION.
    //     ON KODE=1 THE I AND K FUNCTIONS ARE DIFFERENT ORDERS OF
    //     MAGNITUDE, BUT FOR KODE=2 THEY CAN BE OF THE SAME ORDER
    //     OF MAGNITUDE AND THE MAXIMUM MUST BE AT LEAST ONE
    //     PRECISION ABOVE THE UNDERFLOW LIMIT.
    //
    //***ROUTINES CALLED  AZABS,AZEXP,AZLOG
    //***END PROLOGUE  ZS1S2

    let c1: C64;
    let s1d: C64;
    let mut aa: f64;
    let mut aln: f64;
    let mut as1: f64;
    let xx: f64;
    let nz = 0;
    as1 = s1.norm();
    let as2: f64 = s2.norm();
    aa = s1.re;
    aln = s1.im;

    if ((aa != 0.) || (aln != 0.)) && as1 != 0. {
        xx = zr.re;
        aln = -xx - xx + as1.ln();
        s1d = *s1;
        *s1 = C64::ZERO;
        as1 = 0.;
        // Unlike in xsf, keep normal values down to `DBL_MIN` instead of `exp(-alim)`.
        if aln >= MIN_NORMAL_LOG {
            c1 = s1d.ln() - xx - xx;
            *s1 = c1.exp() * C64::cis(-2.0 * zr.im);
            as1 = s1.norm();
            *iuf += 1;
        }
    }
    aa = as1.max(as2);
    // Unlike in xsf, test against `DBL_MIN` instead of `ascle` (matching `uchk`).
    if aa >= D1MACH[0] {
        return nz;
    }
    *s1 = C64::ZERO;
    *s2 = C64::ZERO;
    *iuf = 0;
    1
}

fn uchk(y: C64, tol: f64) -> i32 {
    //***BEGIN PROLOGUE  ZUCHK
    //***REFER TO ZSERI,ZUOIK,ZUNK1,ZUNK2,ZUNI1,ZUNI2,ZKSCL
    //
    //      Y enters scaled by 1/tol; flags underflow when |y * tol| < DBL_MIN.
    //
    //***ROUTINES CALLED  (NONE)
    //***END PROLOGUE  ZUCHK

    // Unlike in xsf, test the modulus `|y tol| < DBL_MIN` instead of each component against `ascle`
    i32::from(y.norm() < D1MACH[0] / tol)
}

pub(crate) fn unhj(
    z: C64,
    fnu: f64,
    ipmtr: i32,
    tol: f64,
    phi: &mut C64,
    arg: &mut C64,
    zeta1: &mut C64,
    zeta2: &mut C64,
    asum: &mut C64,
    bsum: &mut C64,
) {
    //***BEGIN PROLOGUE  ZUNHJ
    //***REFER TO  ZBESI,ZBESK
    //
    //     REFERENCES
    //         HANDBOOK OF MATHEMATICAL FUNCTIONS BY M. ABRAMOWITZ AND I.A.
    //         STEGUN, AMS55, NATIONAL BUREAU OF STANDARDS, 1965, CHAPTER 9.
    //
    //         ASYMPTOTICS AND SPECIAL FUNCTIONS BY F.W.J. OLVER, ACADEMIC
    //         PRESS, N.Y., 1974, PAGE 420
    //
    //     ABSTRACT
    //         ZUNHJ COMPUTES PARAMETERS FOR BESSEL FUNCTIONS C(FNU,Z) =
    //         J(FNU,Z), Y(FNU,Z) OR H(I,FNU,Z) I=1,2 FOR LARGE ORDERS FNU
    //         BY MEANS OF THE UNIFORM ASYMPTOTIC EXPANSION
    //
    //         C(FNU,Z)=C1*PHI*( ASUM*AIRY(ARG) + C2*BSUM*DAIRY(ARG) )
    //
    //         FOR PROPER CHOICES OF C1, C2, AIRY AND DAIRY WHERE AIRY IS
    //         AN AIRY FUNCTION AND DAIRY IS ITS DERIVATIVE.
    //
    //               (2/3)*FNU*ZETA**1.5 = ZETA1-ZETA2,
    //
    //         ZETA1=0.5*FNU*CLOG((1+W)/(1-W)), ZETA2=FNU*W FOR SCALING
    //         PURPOSES IN AIRY FUNCTIONS FROM CAIRY OR CBIRY.
    //
    //         MCONJ=SIGN OF AIMAG(Z), BUT IS AMBIGUOUS WHEN Z IS REAL AND
    //         MUST BE SPECIFIED. IPMTR=0 RETURNS ALL PARAMETERS. IPMTR=
    //         1 COMPUTES ALL EXCEPT ASUM AND BSUM.
    //
    //***ROUTINES CALLED  AZABS,ZDIV,AZLOG,AZSQRT,D1MACH
    //***END PROLOGUE  ZUNHJ

    let cfnu: C64;
    let mut przth: C64;
    let mut ptfn: C64;
    let rtzta: C64;
    let rzth: C64;
    let mut suma: C64;
    let mut sumb: C64;
    let tfn: C64;
    let t2: C64;
    let w: C64;
    let mut w2: C64;
    let mut za: C64;
    let mut zc: C64;
    let zeta: C64;
    let zth: C64;
    let mut ang: f64;
    let mut atol: f64;
    let azth: f64;
    let btol: f64;
    let mut pp: f64;
    let mut wi: f64;
    let mut wr: f64;
    let mut zci: f64;
    let mut zcr: f64;
    let mut zetai: f64;
    let zetar: f64;
    let zthi: f64;
    let zthr: f64;
    let mut asumr: f64;
    let mut asumi: f64;
    let mut bsumr: f64;
    let mut bsumi: f64;
    let mut test: f64;
    let ex2 = 2. / 3.;
    let hpi = 1.57079632679489662;
    let pi = 3.14159265358979324;
    let thpi = 4.71238898038468986;
    let mut ias: i32;
    let mut ibs: i32;
    let mut ju: i32;
    let mut k: i32;
    let kmax: i32;
    let mut kp1: i32;
    let mut ks: i32;
    let mut l: i32;
    let mut lrp1: i32;
    let mut l1: i32;
    let mut l2: i32;
    let mut m: i32;
    /* array vars */
    let mut cr = [C64::ZERO; 14];
    let mut dr = [C64::ZERO; 14];
    let mut up = [C64::ZERO; 14];
    let mut p = [C64::ZERO; 30];
    let mut ap = [0.0_f64; 30];

    let rfnu: f64 = 1. / fnu;
    //
    // OVERFLOW TEST (Z/FNU TOO SMALL)
    //
    test = D1MACH[0] * 1e3;
    let ac: f64 = fnu * test;
    if (z.re.abs() <= ac) && (z.im.abs() <= ac) {
        *zeta1 = c64(2.0 * test.ln().abs() + fnu, 0.0);
        *zeta2 = c64(fnu, 0.0);
        *phi = C64::ONE;
        *arg = C64::ONE;
        return;
    }
    let zb: C64 = z * rfnu;
    let rfnu2: f64 = rfnu * rfnu;
    //
    // COMPUTE IN THE FOURTH QUADRANT
    //
    // Unlike in xsf, cbrt instead of pow, whose rounded exponent 1/3 loses eps ln(fnu) / 12.
    let fn13: f64 = fnu.cbrt();
    let fn23: f64 = fn13 * fn13;
    let rfn13: f64 = 1.0 / fn13;
    w2 = 1.0 - zb * zb;
    /* AMOS AZSQRT and C CSQRT differs when imaginary 0.0 swaps sign */
    w2 = 1.0 - zb * zb;
    if w2.is_real() {
        w2 = c64(w2.re, 0.0);
    }
    let aw2: f64 = w2.norm();
    if aw2 <= 0.25 {
        //
        // POWER SERIES FOR ABS(W2) <= 0.25
        //
        k = 1;
        p[0] = C64::ONE;
        suma = c64(ZUNHJ_GAMA[0], 0.0);
        ap[0] = 1.;
        if aw2 >= tol {
            k = 2;
            while k < 31 {
                p[(k - 1) as usize] = p[(k - 2) as usize] * w2;
                suma += p[(k - 1) as usize] * ZUNHJ_GAMA[(k - 1) as usize];
                ap[(k - 1) as usize] = ap[(k - 2) as usize] * aw2;
                if ap[(k - 1) as usize] < tol {
                    break;
                }
                k += 1;
            }
        }
        /* Check for exhausted loop */
        if k == 31 {
            k = 30;
        }

        kmax = k;
        zeta = w2 * suma;
        *arg = zeta * fn23;
        za = suma.sqrt();
        *zeta2 = w2.sqrt() * fnu;
        *zeta1 = *zeta2 * (1. + zeta * za * ex2);
        za = za + za;
        *phi = za.sqrt() * rfn13;
        if ipmtr == 1 {
            return;
        }
        //
        // SUM SERIES FOR ASUM AND BSUM
        //
        sumb = C64::ZERO;
        for k in 1..=kmax {
            sumb += p[(k - 1) as usize] * ZUNHJ_BETA[(k - 1) as usize];
        }
        *asum = C64::ZERO;
        *bsum = sumb;
        l1 = 0;
        l2 = 30;
        btol = tol * bsum.l1_norm();
        atol = tol;
        pp = 1.0;
        ias = 0;
        ibs = 0;
        if rfnu2 < tol {
            /* 110 */
            *asum += 1.;
            *bsum *= rfnu * rfn13;
            /* 120 */
            return;
        }
        for _is in 2..8 {
            atol /= rfnu2;
            pp *= rfnu2;
            if ias != 1 {
                suma = C64::ZERO;
                for k in 1..=kmax {
                    m = l1 + k;
                    suma += p[(k - 1) as usize] * ZUNHJ_ALFA[(m - 1) as usize];
                    if ap[(k - 1) as usize] < atol {
                        break;
                    }
                }
                *asum += suma * pp;
                if pp < tol {
                    ias = 1;
                }
            }
            if ibs != 1 {
                sumb = C64::ZERO;
                for k in 1..=kmax {
                    m = l2 + k;
                    sumb += p[(k - 1) as usize] * ZUNHJ_BETA[(m - 1) as usize];
                    if ap[(k - 1) as usize] < atol {
                        break;
                    }
                }
                *bsum += sumb * pp;
                if pp < btol {
                    ibs = 1;
                }
            }
            if (ias == 1) && (ibs == 1) {
                break;
            }
            l1 += 30;
            l2 += 30;
        }
        *asum += 1.;
        *bsum *= rfnu * rfn13;
    } else {
        //
        // ABS(W2) > 0.25
        w = w2.sqrt();
        wr = w.re;
        wi = w.im;
        if wr < 0. {
            wr = 0.;
        }
        if wi < 0. {
            wi = 0.;
        }
        // NOTE: like in C++, the clamped `wr` and `wi` are never used; `w` itself is used below
        // (the Fortran uses the clamped `WR`, `WI` for `ZA`, `ZTH`, and `ZETA2`)
        za = (1. + w) / zb;
        zc = za.ln();
        zcr = zc.re;
        zci = zc.im;
        if zci < 0. {
            zci = 0.;
        }
        if zci > hpi {
            zci = hpi;
        }
        if zcr < 0. {
            zcr = 0.;
        }
        zc = c64(zcr, zci);
        zth = (zc - w) * 1.5;
        cfnu = c64(fnu, 0.0);
        *zeta1 = zc * cfnu;
        *zeta2 = w * cfnu;
        azth = zth.norm();
        zthr = zth.re;
        zthi = zth.im;
        ang = thpi;
        if (zthr < 0.) || (zthi >= 0.) {
            ang = hpi;
            if zthr != 0. {
                ang = (zthi / zthr).atan();
                if zthr < 0. {
                    ang += pi;
                }
            }
        }
        pp = azth.powf(ex2);
        ang *= ex2;
        zetar = pp * ang.cos();
        zetai = pp * ang.sin();
        if zetai < 0. {
            zetai = 0.;
        }
        zeta = c64(zetar, zetai);
        *arg = zeta * fn23;
        rtzta = zth / zeta;
        za = rtzta / w;
        *phi = (za + za).sqrt() * rfn13;
        if ipmtr == 1 {
            return;
        }
        tfn = rfnu / w;
        rzth = rfnu / zth;
        zc = rzth * ZUNHJ_AR[1];
        t2 = 1.0 / w2;
        up[1] = (t2 * ZUNHJ_C[1] + ZUNHJ_C[2]) * tfn;
        *bsum = up[1] + zc;
        *asum = C64::ZERO;

        if rfnu < tol {
            *asum += 1.;
            *bsum *= -rfn13 / rtzta;
            return;
        }

        przth = rzth;
        ptfn = tfn;
        up[0] = C64::ONE;
        pp = 1.0;
        bsumr = bsum.re;
        bsumi = bsum.im;
        btol = tol * (bsumr.abs() + bsumi.abs());
        ks = 0;
        kp1 = 2;
        l = 3;
        ias = 0;
        ibs = 0;

        for lr in (2_i32..13).step_by(2) {
            lrp1 = lr + 1;
            //
            // COMPUTE TWO ADDITIONAL CR, DR, AND UP FOR TWO MORE TERMS IN
            // NEXT SUMA AND SUMB
            //
            for _k in lr..=lrp1 {
                ks += 1;
                kp1 += 1;
                l += 1;
                za = c64(ZUNHJ_C[(l - 1) as usize], 0.0);
                for _j in 2..=kp1 {
                    l += 1;
                    za = za * t2 + ZUNHJ_C[(l - 1) as usize];
                }
                ptfn *= tfn;
                up[(kp1 - 1) as usize] = ptfn * za;
                cr[(ks - 1) as usize] = przth * ZUNHJ_BR[ks as usize];
                przth *= rzth;
                dr[(ks - 1) as usize] = przth * ZUNHJ_AR[(ks + 1) as usize];
            }
            pp *= rfnu2;
            if ias != 1 {
                suma = up[lr as usize];
                ju = lrp1;
                for jr in 1..lrp1 {
                    ju -= 1;
                    suma += cr[(jr - 1) as usize] * up[(ju - 1) as usize];
                }
                *asum += suma;
                asumr = asum.re;
                asumi = asum.im;
                test = asumr.abs() + asumi.abs();
                if (pp < tol) && (test < tol) {
                    ias = 1;
                }
            }
            if ibs != 1 {
                sumb = up[(lr + 1) as usize] + up[lr as usize] * zc;
                ju = lrp1;
                for jr in 1..lrp1 {
                    ju -= 1;
                    sumb += dr[(jr - 1) as usize] * up[(ju - 1) as usize];
                }
                *bsum += sumb;
                bsumr = bsum.re;
                bsumi = bsum.im;
                test = bsumr.abs() + bsumi.abs();
                if (pp < tol) && (test < tol) {
                    ibs = 1;
                }
            }
            if (ias == 1) && (ibs == 1) {
                break;
            }
        }
        *asum += 1.;
        *bsum *= -rfn13 / rtzta;
    }
}

fn uni1(
    z: C64,
    fnu: f64,
    kode: i32,
    n: i32,
    y: &mut [C64],
    nz: &mut i32,
    nlast: &mut i32,
    fnul: f64,
    tol: f64,
    elim: f64,
    alim: f64,
    shift: f64,
) {
    //***BEGIN PROLOGUE  ZUNI1
    //***REFER TO  ZBESI,ZBESK
    //
    //     ZUNI1 COMPUTES I(FNU,Z)  BY MEANS OF THE UNIFORM ASYMPTOTIC
    //     EXPANSION FOR I(FNU,Z) IN -PI/3.LE.ARG Z.LE.PI/3.
    //
    //     FNUL IS THE SMALLEST ORDER PERMITTED FOR THE ASYMPTOTIC
    //     EXPANSION. NLAST=0 MEANS ALL OF THE Y VALUES WERE SET.
    //     NLAST.NE.0 IS THE NUMBER LEFT TO BE COMPUTED BY ANOTHER
    //     FORMULA FOR ORDERS FNU TO FNU+NLAST-1 BECAUSE FNU+NLAST-1.LT.FNUL.
    //     Y(I)=CZERO FOR I=NLAST+1,N
    //
    //***ROUTINES CALLED  ZUCHK,ZUNIK,ZUOIK,D1MACH,AZABS
    //***END PROLOGUE  ZUNI1

    let mut c2: C64;
    let mut phi = C64::ZERO;
    let rz: C64;
    let mut sum = C64::ZERO;
    let mut s1: C64;
    let mut s2: C64;
    let mut zeta1 = C64::ZERO;
    let mut zeta2 = C64::ZERO;
    let mut aphi: f64;
    let mut ascle: f64;
    let mut c1r: f64;
    let mut fn_: f64;
    let mut rs1: f64;
    // NOTE: `iflag` is uninitialized in C++; it is always set (at `i == 1`) before it is read
    let mut iflag: i32 = 0;
    let mut init: i32;
    let mut k: i32;
    let mut m: i32;
    let mut nd: i32;
    let mut nn: i32;
    let mut nuf: i32;
    let mut cwrk = [C64::ZERO; 16];
    let mut cy = [C64::ZERO; 2];
    *nz = 0;
    nd = n;
    *nlast = 0;
    //
    // COMPUTED VALUES WITH EXPONENTS BETWEEN ALIM AND ELIM IN
    // MAGNITUDE ARE SCALED TO KEEP INTERMEDIATE ARITHMETIC ON SCALE,
    // EXP(ALIM)=EXP(ELIM)*TOL
    //
    let cscl: f64 = 1.0 / tol;
    let crsc: f64 = tol;
    let css: [f64; 3] = [cscl, 1., crsc];
    let csr: [f64; 3] = [crsc, 1., cscl];
    let mut bry: [f64; 3] = [1e3 * D1MACH[0] / tol, 0., 0.];
    bry[1] = 1.0 / bry[0];
    bry[2] = D1MACH[1];
    let emax = i_max_log(fnu, z, tol);
    //
    // CHECK FOR UNDERFLOW AND OVERFLOW ON FIRST MEMBER
    //
    fn_ = fnu.max(1.0);
    init = 0;
    unik(z, fn_, 1, 1, tol, &mut init, &mut phi, &mut zeta1, &mut zeta2, &mut sum, &mut cwrk);
    if kode != 1 {
        s1 = -zeta1 + fn_ * (fn_ / (z + zeta2));
    } else {
        s1 = -zeta1 + zeta2;
    }

    // Unlike in xsf, shift both the estimate and the exponent on retry.
    rs1 = s1.re + shift;
    if !i_on_scale(rs1, elim, emax) {
        if rs1 > 0. {
            *nz = -1;
            return;
        }
        *nz = n;
        for i in 0..n {
            y[i as usize] = C64::ZERO;
        }
        // NOTE: like in C++, there's no `return` here (the Fortran returns), so it continues at L30
    }
    'l30: loop {
        // L30:
        'l110: {
            nn = if nd > 2 { 2 } else { nd };
            for i in 1..=nn {
                fn_ = fnu + f64::from(nd) - f64::from(i);
                init = 0;
                unik(
                    z, fn_, 1, 0, tol, &mut init, &mut phi, &mut zeta1, &mut zeta2, &mut sum,
                    &mut cwrk,
                );
                if kode != 1 {
                    s1 = -zeta1 + fn_ * (fn_ / (z + zeta2)) + c64(0.0, z.im);
                } else {
                    s1 = -zeta1 + zeta2;
                }
                //
                // TEST FOR UNDERFLOW AND OVERFLOW
                //
                s1.re += shift;
                rs1 = s1.re;
                if !i_on_scale(rs1, elim, emax) {
                    break 'l110; // goto L110;
                }
                if i == 1 {
                    iflag = 2;
                }
                if rs1.abs() >= alim {
                    //
                    // REFINE TEST AND SCALE
                    //
                    aphi = phi.norm();
                    rs1 += aphi.ln();
                    if !i_on_scale(rs1, elim, emax) {
                        break 'l110; // goto L110;
                    }
                    if i == 1 {
                        iflag = 1;
                    }
                    if rs1 >= 0.0 && i == 1 {
                        iflag = 3;
                    }
                }
                /* 60 */
                //
                // SCALE S1 IF CABS(S1) < ASCLE
                //
                s2 = phi * sum;
                s1 = scaled_exp(s1.re, css[(iflag - 1) as usize]) * C64::cis(s1.im);
                s2 *= s1;
                if iflag == 1 && uchk(s2, tol) != 0 {
                    break 'l110; // goto L110;
                }
                /* 70 */
                cy[(i - 1) as usize] = s2;
                m = nd - i + 1;
                y[(m - 1) as usize] = s2 * csr[(iflag - 1) as usize];
                // Unlike in xsf (see `i_max_log`)
                if !y[(m - 1) as usize].is_finite() {
                    *nz = -1;
                    return;
                }
            }
            /* 80 */
            // No overflow check here, as the callers ask for at most 2 orders.
            if nd > 2 {
                rz = 2.0 / z;
                s1 = cy[0];
                s2 = cy[1];
                c1r = csr[(iflag - 1) as usize];
                ascle = bry[(iflag - 1) as usize];
                k = nd - 2;
                fn_ = f64::from(k);
                for _i in 3..=nd {
                    c2 = s2;
                    s2 = s1 + (fnu + fn_) * rz * c2;
                    s1 = c2;
                    c2 = s2 * c1r;
                    y[(k - 1) as usize] = c2;
                    k -= 1;
                    fn_ -= 1.0;
                    if iflag >= 3 {
                        continue;
                    }
                    if c2.linf_norm() <= ascle {
                        continue;
                    }
                    iflag += 1;
                    ascle = bry[(iflag - 1) as usize];
                    s1 *= c1r;
                    s2 = c2;
                    s1 *= css[(iflag - 1) as usize];
                    s2 *= css[(iflag - 1) as usize];
                    c1r = csr[(iflag - 1) as usize];
                }
                /* 90 */
            }
            /* 100 */
            return;
        }
        // L110:
        if rs1 > 0.0 {
            *nz = -1;
            return;
        }
        y[(nd - 1) as usize] = C64::ZERO;
        *nz += 1;
        nd -= 1;
        if nd == 0 {
            return;
        }
        nuf = uoik(z, fnu, kode, 1, nd, y, tol, elim, alim);
        if nuf < 0 {
            *nz = -1;
            return;
        }
        nd -= nuf;
        *nz += nuf;
        if nd == 0 {
            return;
        }
        fn_ = fnu + f64::from(nd) - 1.0;
        if fn_ >= fnul {
            continue 'l30; // goto L30;
        }
        *nlast = nd;
        return;
    }
}

fn uni2(
    z: C64,
    fnu: f64,
    kode: i32,
    n: i32,
    y: &mut [C64],
    nz: &mut i32,
    nlast: &mut i32,
    fnul: f64,
    tol: f64,
    elim: f64,
    alim: f64,
    shift: f64,
) {
    //***BEGIN PROLOGUE  ZUNI2
    //***REFER TO  ZBESI,ZBESK
    //
    //     ZUNI2 COMPUTES I(FNU,Z) IN THE RIGHT HALF PLANE BY MEANS OF
    //     UNIFORM ASYMPTOTIC EXPANSION FOR J(FNU,ZN) WHERE ZN IS Z*I
    //     OR -Z*I AND ZN IS IN THE RIGHT HALF PLANE ALSO.
    //
    //     FNUL IS THE SMALLEST ORDER PERMITTED FOR THE ASYMPTOTIC
    //     EXPANSION. NLAST=0 MEANS ALL OF THE Y VALUES WERE SET.
    //     NLAST.NE.0 IS THE NUMBER LEFT TO BE COMPUTED BY ANOTHER
    //     FORMULA FOR ORDERS FNU TO FNU+NLAST-1 BECAUSE FNU+NLAST-1.LT.FNUL.
    //     Y(I)=CZERO FOR I=NLAST+1,N
    //
    //***ROUTINES CALLED  ZAIRY,ZUCHK,ZUNHJ,ZUOIK,D1MACH,AZABS
    //***END PROLOGUE  ZUNI2

    let mut ai: C64;
    let mut arg = C64::ZERO;
    let mut asum = C64::ZERO;
    let mut bsum = C64::ZERO;
    let mut cfn: C64;
    let mut cid: C64;
    let mut c1: C64;
    let mut c2: C64;
    let mut dai: C64;
    let mut phi = C64::ZERO;
    let rz: C64;
    let mut s1: C64;
    let mut s2: C64;
    let mut zb: C64;
    let mut zeta1 = C64::ZERO;
    let mut zeta2 = C64::ZERO;
    let mut zn: C64;
    let mut aarg: f64;
    let mut aphi: f64;
    let mut ascle: f64;
    let mut ay: f64;
    let mut c2i: f64;
    let mut c2m: f64;
    let mut c2r: f64;
    let mut fn_: f64;
    let mut rs1: f64;
    // NOTE: `iflag` is uninitialized in C++; it is always set (at `i == 1`) before it is read
    let mut iflag: i32 = 0;
    let mut in_: i32;
    let mut j: i32;
    let mut k: i32;
    let mut nai: i32 = 0;
    let mut nd: i32;
    let mut ndai: i32 = 0;
    let mut nn: i32;
    let mut nuf: i32;
    let mut idum: i32 = 0;
    let hpi = 1.57079632679489662; /* 0.5 pi */
    let aic = 1.265512123484645396; /* log(2 sqrt(pi)) */
    let cip: [C64; 4] = [C64::ONE, C64::I, c64(-1.0, 0.0), -C64::I];
    let ci = C64::I;
    //
    // COMPUTED VALUES WITH EXPONENTS BETWEEN ALIM AND ELIM IN MAGNITUDE
    // ARE SCALED TO KEEP INTERMEDIATE ARITHMETIC ON SCALE,
    // EXP(ALIM) = EXP(ELIM)*TOL
    //
    let cscl: C64 = c64(1.0 / tol, 0.0);
    let crsc: C64 = c64(tol, 0.0);
    let csr: [C64; 3] = [crsc, C64::ONE, cscl];
    let css: [C64; 3] = [cscl, C64::ONE, crsc];
    let mut bry: [f64; 3] = [1e3 * D1MACH[0] / tol, 0.0, 0.0];
    let mut cy = [C64::ZERO; 2];
    let yy: f64 = z.im;
    *nz = 0;
    nd = n;
    *nlast = 0;
    //
    // ZN IS IN THE RIGHT HALF PLANE AFTER ROTATION BY CI OR -CI
    //
    zn = -z * ci;
    zb = z;
    cid = -ci;
    let inu = fnu as i64;
    let ang: f64 = hpi * (fnu - inu as f64);
    c2 = C64::cis(ang);
    let zar: C64 = c2;
    in_ = ((inu + i64::from(n) - 1) % 4) as i32;
    c2 *= cip[in_ as usize];
    if yy <= 0.0 {
        zn = (-zn).conj();
        zb = zb.conj();
        cid = -cid;
        c2 = c2.conj();
    }
    let emax = i_max_log(fnu, z, tol);
    //
    // CHECK FOR UNDERFLOW AND OVERFLOW ON FIRST MEMBER
    //
    fn_ = fnu.max(1.0);
    unhj(zn, fn_, 0, tol, &mut phi, &mut arg, &mut zeta1, &mut zeta2, &mut asum, &mut bsum);
    if kode != 1 {
        cfn = c64(fnu, 0.0);
        s1 = -zeta1 + cfn * (cfn / (zb + zeta2));
    } else {
        s1 = -zeta1 + zeta2;
    }
    // Unlike in xsf, shift both the estimate and the exponent on retry.
    rs1 = s1.re + shift;
    if !i_on_scale(rs1, elim, emax) {
        if rs1 > 0. {
            *nz = -1;
            return;
        }
        for i in 0..n {
            y[i as usize] = C64::ZERO;
        }
        return;
    }
    'l10: loop {
        // L10:
        'l50: {
            nn = if nd > 2 { 2 } else { nd };
            // i = 1;
            for i in 1..=nn {
                fn_ = fnu + f64::from(nd - i);
                unhj(
                    zn, fn_, 0, tol, &mut phi, &mut arg, &mut zeta1, &mut zeta2, &mut asum,
                    &mut bsum,
                );
                if kode != 1 {
                    cfn = c64(fn_, 0.0);
                    ay = yy.abs();
                    s1 = -zeta1 + cfn * (cfn / (zb + zeta2)) + ay * C64::I;
                } else {
                    s1 = -zeta1 + zeta2;
                }
                //
                // TEST FOR UNDERFLOW AND OVERFLOW
                //
                s1.re += shift;
                rs1 = s1.re;
                if !i_on_scale(rs1, elim, emax) {
                    break 'l50; // goto L50;
                }
                if i == 1 {
                    iflag = 2;
                }
                if rs1.abs() >= alim {
                    //
                    // REFINE TEST AND SCALE
                    //
                    aphi = phi.norm();
                    aarg = arg.norm();
                    rs1 += aphi.ln() - 0.25 * aarg.ln() - aic;
                    if !i_on_scale(rs1, elim, emax) {
                        break 'l50; // goto L50;
                    }
                    if i == 1 {
                        iflag = 1;
                    }
                    if rs1 >= 0.0 && i == 1 {
                        iflag = 3;
                    }
                }
                //
                // SCALE S1 TO KEEP INTERMEDIATE ARITHMETIC ON SCALE NEAR
                // EXPONENT EXTREMES
                //
                ai = airy(arg, 0, 2, &mut nai, &mut idum);
                dai = airy(arg, 1, 2, &mut ndai, &mut idum);
                // Unlike in xsf, also propagate other hard failures from airy.
                if !matches!(idum, 0 | 3) {
                    *nz = -2;
                    return;
                }
                s2 = phi * (ai * asum + dai * bsum);
                c2r = scaled_exp(s1.re, css[(iflag - 1) as usize].re);
                c2i = s1.im;
                s1 = c2r * C64::cis(c2i);
                s2 *= s1;
                if iflag == 1 && uchk(s2, tol) != 0 {
                    break 'l50; // goto L50;
                }
                if yy <= 0.0 {
                    s2 = s2.conj();
                }
                j = nd - i + 1;
                s2 *= c2;
                cy[(i - 1) as usize] = s2;
                y[(j - 1) as usize] = s2 * csr[(iflag - 1) as usize];
                // Unlike in xsf (see `i_max_log`)
                if !y[(j - 1) as usize].is_finite() {
                    *nz = -1;
                    return;
                }
                c2 *= cid;
            }
            // No overflow check here, as the callers ask for at most 2 orders.
            if nd > 2 {
                rz = 2.0 / z;
                bry[1] = 1.0 / bry[0];
                bry[2] = D1MACH[1];
                s1 = cy[0];
                s2 = cy[1];
                c1 = csr[(iflag - 1) as usize];
                ascle = bry[(iflag - 1) as usize];
                k = nd - 2;
                fn_ = f64::from(k);
                for _i in 3..=nd {
                    c2 = s2;
                    s2 = s1 + (fnu + fn_) * rz * s2;
                    s1 = c2;
                    c2 = s2 * c1;
                    y[(k - 1) as usize] = c2;
                    k -= 1;
                    fn_ -= 1.0;
                    if iflag < 3 {
                        c2r = c2.re.abs();
                        c2i = c2.im.abs();
                        c2m = c2r.max(c2i);
                        if c2m > ascle {
                            iflag += 1;
                            ascle = bry[(iflag - 1) as usize];
                            s1 *= c1;
                            s2 = c2;
                            s1 *= css[(iflag - 1) as usize];
                            s2 *= css[(iflag - 1) as usize];
                            c1 = csr[(iflag - 1) as usize];
                        }
                    }
                }
            }
            return;
        }
        // L50:
        if rs1 <= 0.0 {
            //
            // SET UNDERFLOW AND UPDATE PARAMETERS
            //
            y[(nd - 1) as usize] = C64::ZERO;
            *nz += 1;
            nd -= 1;
            if nd == 0 {
                return;
            }
            nuf = uoik(z, fnu, kode, 1, nd, y, tol, elim, alim);
            if nuf >= 0 {
                nd -= nuf;
                *nz += nuf;
                if nd == 0 {
                    return;
                }
                fn_ = fnu + f64::from(nd) - 1.0;
                if fn_ >= fnul {
                    // The following was commented out in the original F77 code
                    // C      FN = CIDI
                    // C      J = NUF + 1
                    // C      K = MOD(J,4) + 1
                    // C      S1R = CIPR(K)
                    // C      S1I = CIPI(K)
                    // C      IF (FN.LT.0.0D0) S1I = -S1I
                    // C      STR = C2R*S1R - C2I*S1I
                    // C      C2I = C2R*S1I + C2I*S1R
                    // C      C2R = STR
                    in_ = ((inu + i64::from(nd) - 1) % 4) as i32;
                    c2 = zar * cip[in_ as usize];
                    if yy <= 0.0 {
                        c2 = c2.conj();
                    }
                    continue 'l10; // goto L10;
                }
                *nlast = nd;
                return;
            }
        }
        *nz = -1;
        return;
    }
}

fn unik(
    zr: C64,
    fnu: f64,
    ikflg: i32,
    ipmtr: i32,
    tol: f64,
    init: &mut i32,
    phi: &mut C64,
    zeta1: &mut C64,
    zeta2: &mut C64,
    total: &mut C64,
    cwrk: &mut [C64],
) {
    //***BEGIN PROLOGUE  ZUNIK
    //***REFER TO  ZBESI,ZBESK
    //
    //        ZUNIK COMPUTES PARAMETERS FOR THE UNIFORM ASYMPTOTIC
    //        EXPANSIONS OF THE I AND K FUNCTIONS ON IKFLG= 1 OR 2
    //        RESPECTIVELY BY
    //
    //        W(FNU,ZR) = PHI*EXP(ZETA)*SUM
    //
    //        WHERE       ZETA=-ZETA1 + ZETA2       OR
    //                          ZETA1 - ZETA2
    //
    //        THE FIRST CALL MUST HAVE INIT=0. SUBSEQUENT CALLS WITH THE
    //        SAME ZR AND FNU WILL RETURN THE I OR K FUNCTION ON IKFLG=
    //        1 OR 2 WITH NO CHANGE IN INIT. CWRK IS A COMPLEX WORK
    //        ARRAY. IPMTR=0 COMPUTES ALL PARAMETERS. IPMTR=1 COMPUTES PHI,
    //        ZETA1,ZETA2.
    //
    //***ROUTINES CALLED  ZDIV,AZLOG,AZSQRT,D1MACH
    //***END PROLOGUE  ZUNIK

    let cfn: C64;
    let mut crfn: C64;
    let mut s: C64;
    let mut sr: C64;
    let mut t: C64;
    let t2: C64;
    let zn: C64;
    let mut ac: f64;
    let rfn: f64;
    let mut test: f64;
    let mut tstr: f64;
    let mut tsti: f64;
    let mut k: i32;
    let mut l: i32;
    /* ( 1/sqrt(2 PI), sqrt(PI/2) ) */
    let con: [f64; 2] = [3.98942280401432678e-01, 1.25331413731550025];

    if *init == 0 {
        rfn = 1. / fnu;
        crfn = c64(rfn, 0.0);

        tstr = zr.re;
        tsti = zr.im;
        test = D1MACH[0] * 1e3;
        ac = fnu * test;
        if (tstr.abs() <= ac) && (tsti.abs() <= ac) {
            ac = 2.0 * test.ln().abs() + fnu;
            *zeta1 = c64(ac, 0.0);
            *zeta2 = c64(fnu, 0.0);
            *phi = C64::ONE;
            // NOTE: like in C++, there's no `return` here (the Fortran returns), so these are
            // overwritten below
        }
        t = zr * crfn;
        s = 1.0 + t * t;
        sr = s.sqrt();
        cfn = c64(fnu, 0.0);
        zn = (1. + sr) / t;
        *zeta1 = cfn * zn.ln();
        *zeta2 = cfn * sr;
        t = 1.0 / sr;
        sr = t * crfn;
        cwrk[15] = sr.sqrt();
        *phi = cwrk[15] * con[(ikflg - 1) as usize];
        if ipmtr != 0 {
            return;
        }
        t2 = 1.0 / s;
        cwrk[0] = C64::ONE;
        crfn = C64::ONE;
        ac = 1.;
        l = 1;
        k = 2;
        while k < 16 {
            s = C64::ZERO;
            for _j in 1..=k {
                l += 1;
                s = s * t2 + ZUNIK_C[(l - 1) as usize];
            }
            crfn *= sr;
            cwrk[(k - 1) as usize] = crfn * s;
            ac *= rfn;
            tstr = cwrk[(k - 1) as usize].re;
            tsti = cwrk[(k - 1) as usize].im;
            test = tstr.abs() + tsti.abs();
            if (ac < tol) && (test < tol) {
                break;
            }
            k += 1;
        }
        /* Guard against exhausted loop */
        if k == 16 {
            k -= 1;
        }
        *init = k;
    }

    *total = C64::ZERO;
    t = C64::ONE;
    if ikflg != 2 {
        for i in 0..*init {
            *total += cwrk[i as usize];
        }
        *phi = cwrk[15] * con[0];
    } else {
        for i in 1..=*init {
            *total += t * cwrk[(i - 1) as usize];
            t = -t;
        }
        *phi = cwrk[15] * con[1];
    }
}

// Unlike in xsf, expose the Debye I or K prefactor and the K exponent (DLMF 10.41.3-4)
// before applying the scaling.
pub(super) fn debye_parts(v: f64, w: C64, ikflg: i32) -> Option<(C64, C64)> {
    let tol = MACH.0;
    if w.re <= 0.0 {
        return None;
    }
    let (mut phi, mut zeta1, mut zeta2, mut sum) = (C64::ZERO, C64::ZERO, C64::ZERO, C64::ZERO);
    let (mut init, mut cwrk) = (0, [C64::ZERO; 16]);
    unik(w, v, ikflg, 0, tol, &mut init, &mut phi, &mut zeta1, &mut zeta2, &mut sum, &mut cwrk);
    // Unlike in xsf, use the expansion beyond the unk1 sector wherever its last term is below tol.
    (cwrk[init as usize - 1].l1_norm() < tol).then_some((phi * sum, zeta1 - zeta2))
}

fn unk1(
    z: C64,
    fnu: f64,
    kode: i32,
    mr: i32,
    n: i32,
    y: &mut [C64],
    tol: f64,
    elim: f64,
    alim: f64,
) -> i32 {
    //***BEGIN PROLOGUE  ZUNK1
    //***REFER TO  ZBESK
    //
    //     ZUNK1 COMPUTES K(FNU,Z) AND ITS ANALYTIC CONTINUATION FROM THE
    //     RIGHT HALF PLANE TO THE LEFT HALF PLANE BY MEANS OF THE
    //     UNIFORM ASYMPTOTIC EXPANSION.
    //     MR INDICATES THE DIRECTION OF ROTATION FOR ANALYTIC CONTINUATION.
    //     NZ=-1 MEANS AN OVERFLOW WILL OCCUR
    //
    //***ROUTINES CALLED  ZKSCL,ZS1S2,ZUCHK,ZUNIK,D1MACH,AZABS
    //***END PROLOGUE  ZUNK1

    let mut cfn: C64;
    let mut ck: C64;
    let mut cs: C64;
    let mut cspn: C64;
    let mut c1: C64;
    let mut c2: C64;
    let mut s1: C64;
    let mut s2: C64;
    let mut zr: C64;
    let mut phid = C64::ZERO;
    let mut zeta1d = C64::ZERO;
    let mut zeta2d = C64::ZERO;
    let mut sumd = C64::ZERO;
    let mut aphi: f64;
    let mut ascle: f64;
    let mut c2i: f64;
    let mut c2m: f64;
    let mut c2r: f64;
    let mut fn_: f64;
    let mut rs1: f64;
    let mut i: i32;
    let mut ib: i32;
    let mut iflag: i32 = 0;
    let mut iuf: i32;
    let mut k: i32;
    let mut kdflg: i32;
    let mut kflag: i32;
    let mut kk: i32;
    let mut m: i32;
    let mut nw: i32;
    let mut nz: i32;
    let mut j: i32;
    let mut jc: i32;
    let mut ipard: i32;
    let mut initd: i32 = 0;

    let cscl: C64 = c64(1.0 / tol, 0.0);
    let crsc: C64 = c64(tol, 0.0);
    let css: [C64; 3] = [cscl, C64::ONE, crsc];
    let csr: [C64; 3] = [crsc, C64::ONE, cscl];
    let mut cwrk = [[C64::ZERO; 16]; 3];
    let mut phi = [C64::ZERO; 2];
    let mut sum = [C64::ZERO; 2];
    let mut zeta1 = [C64::ZERO; 2];
    let mut zeta2 = [C64::ZERO; 2];
    let mut cy = [C64::ZERO; 2];
    let bry: [f64; 3] = [1e3 * D1MACH[0] / tol, tol / (1e3 * D1MACH[0]), D1MACH[1]];
    let mut init = [0_i32; 2];
    let pi: f64 = 3.14159265358979324;

    kdflg = 1;
    kflag = 1;
    fn_ = fnu;
    nz = 0;
    let x: f64 = z.re;
    let emax = i_max_log(fnu, z, tol);
    zr = z;
    if x < 0.0 {
        zr = -z;
    }
    j = 2;
    i = 1;
    'for_i: while i < (n + 1) {
        j = 3 - j; /* j flip flops between 1, 2 */
        jc = j - 1; /* dummy index for 0-indexing */
        fn_ = fnu + f64::from(i - 1);
        init[jc as usize] = 0;
        unik(
            zr,
            fn_,
            2,
            0,
            tol,
            &mut init[jc as usize],
            &mut phi[jc as usize],
            &mut zeta1[jc as usize],
            &mut zeta2[jc as usize],
            &mut sum[jc as usize],
            &mut cwrk[jc as usize],
        );
        if kode != 1 {
            cfn = c64(fn_, 0.0);
            s1 = zeta1[jc as usize] - cfn * (cfn / (zr + zeta2[jc as usize]));
        } else {
            s1 = zeta1[jc as usize] - zeta2[jc as usize];
        }
        //
        // TEST FOR UNDERFLOW AND OVERFLOW
        //
        rs1 = s1.re;
        'l10: {
            if on_scale(rs1, elim) {
                if kdflg == 1 {
                    kflag = 2;
                }
                if rs1.abs() >= alim {
                    //
                    // REFINE TEST AND SCALE
                    //
                    aphi = phi[jc as usize].norm();
                    rs1 += aphi.ln();
                    if !on_scale(rs1, elim) {
                        break 'l10; // goto L10;
                    }
                    if kdflg == 1 {
                        kflag = 1;
                    }
                    if rs1 >= 0.0 && kdflg == 1 {
                        kflag = 3;
                    }
                }

                //
                // SCALE S1 TO KEEP INTERMEDIATE ARITHMETIC ON SCALE NEAR
                // EXPONENT EXTREMES
                //
                s2 = phi[jc as usize] * sum[jc as usize];
                c2r = s1.re;
                c2i = s1.im;
                c2m = c2r.exp() * css[(kflag - 1) as usize].re;
                s1 = c2m * C64::cis(c2i);
                s2 *= s1;
                if !((kflag == 1) && (uchk(s2, tol) != 0)) {
                    cy[(kdflg - 1) as usize] = s2;
                    y[(i - 1) as usize] = s2 * csr[(kflag - 1) as usize];
                    if kdflg == 2 {
                        break 'for_i;
                    }
                    kdflg = 2;
                    i += 1;
                    continue 'for_i;
                }
            }
        }
        // L10:
        if rs1 > 0.0 {
            return -1;
        }
        // Unlike in xsf: K underflow if x < 0 (see the module docs).
        kdflg = 1;
        y[(i - 1) as usize] = C64::ZERO;
        nz += 1;
        if i > 1 && y[(i - 2) as usize] != C64::ZERO {
            y[(i - 2) as usize] = C64::ZERO;
            nz += 1;
        }
        i += 1;
    }
    /* Check for exhausted loop */
    if i == (n + 1) {
        i = n;
    }

    let rz: C64 = 2.0 / zr;
    ck = fn_ * rz;
    ib = i + 1;
    if n >= ib {
        //
        // TEST LAST MEMBER FOR UNDERFLOW AND OVERFLOW, SET SEQUENCE TO ZERO
        // ON UNDERFLOW
        //
        fn_ = fnu + f64::from(n - 1);
        ipard = 1;
        if mr != 0 {
            ipard = 0;
        }
        initd = 0;
        unik(
            zr,
            fn_,
            2,
            ipard,
            tol,
            &mut initd,
            &mut phid,
            &mut zeta1d,
            &mut zeta2d,
            &mut sumd,
            &mut cwrk[2],
        );
        if kode != 1 {
            cfn = c64(fn_, 0.0);
            s1 = zeta1d - cfn * (cfn / (zr + zeta2d));
        } else {
            s1 = zeta1d - zeta2d;
        }
        rs1 = s1.re;
        'l50: {
            if rs1.abs() <= elim {
                if rs1.abs() < alim {
                    break 'l50; // goto L50;
                }
                //
                // REFINE ESTIMATE AND TEST
                //
                aphi = phid.norm();
                rs1 += aphi.ln();
                if rs1.abs() < elim {
                    break 'l50; // goto L50;
                }
            }
            if rs1 > 0.0 {
                return -1;
            }
            //
            // FOR X < 0.0, THE I FUNCTION TO BE ADDED WILL OVERFLOW
            //
            if x < 0.0 {
                return -1;
            }
            nz = n;
            for i in 0..n {
                y[i as usize] = C64::ZERO;
            }
            return nz;
        }
        // L50:
        //
        // RECUR FORWARD FOR REMAINDER OF THE SEQUENCE
        //
        s1 = cy[0];
        s2 = cy[1];
        c1 = csr[(kflag - 1) as usize];
        ascle = bry[(kflag - 1) as usize];
        for i in ib..=n {
            c2 = s2;
            s2 = ck * s2 + s1;
            s1 = c2;
            ck += rz;
            c2 = s2 * c1;
            y[(i - 1) as usize] = c2;
            if kflag < 3 {
                c2m = c2.linf_norm();
                if c2m > ascle {
                    kflag += 1;
                    ascle = bry[(kflag - 1) as usize];
                    s1 *= c1;
                    s2 = c2;
                    s1 *= css[(kflag - 1) as usize];
                    s2 *= css[(kflag - 1) as usize];
                    c1 = csr[(kflag - 1) as usize];
                }
            }
        }
    }
    if mr == 0 {
        return nz;
    }
    //
    // ANALYTIC CONTINUATION FOR RE(Z) < 0.0
    //
    nz = 0;
    let fmr: f64 = f64::from(mr);
    let sgn: f64 = if fmr < 0.0 { pi } else { -pi };
    //
    // CSPN AND CSGN ARE COEFF OF K AND I FUNCIONS RESP.
    //
    let csgn: C64 = c64(0.0, sgn);
    let inu = fnu as i64;
    let fnf: f64 = fnu - inu as f64;
    let ifn: i64 = inu + i64::from(n) - 1;
    let ang: f64 = fnf * sgn;
    cspn = C64::cis(ang);
    cspn = neg_if_odd(ifn, cspn);
    kk = n;
    iuf = 0;
    kdflg = 1;
    ib -= 1;
    let ic: i32 = ib - 1;
    // Unlike in xsf, lower the exponent-estimate underflow bound from `-elim` to `-ilim`
    // (`exp(rs1) / tol >= f64::MIN_POSITIVE`) and let `uchk` check the evaluated I term.
    let ilim = -(MIN_NORMAL_LOG + tol.ln());
    // k = 1;  (redundant: the loop below sets `k = 1`)
    'l130: {
        k = 1;
        'for_k: while k < (n + 1) {
            fn_ = fnu + f64::from(kk - 1);
            //
            // LOGIC TO SORT OUT CASES WHOSE PARAMETERS WERE SET FOR THE K
            // FUNCTION ABOVE
            //
            m = 3;
            'l90: {
                'l70: {
                    if n > 2 {
                        // goto L80;
                        // L80:
                        if !((kk == n) && (ib < n)) {
                            if (kk == ib) || (kk == ic) {
                                break 'l70; // goto L70;
                            }
                            initd = 0;
                        }
                        break 'l90; // (fall through to L90)
                    }
                }
                // L70:
                initd = init[(j - 1) as usize];
                phid = phi[(j - 1) as usize];
                zeta1d = zeta1[(j - 1) as usize];
                zeta2d = zeta2[(j - 1) as usize];
                sumd = sum[(j - 1) as usize];
                m = j;
                j = 3 - j;
                // goto L90;
            }
            // L90:
            unik(
                zr,
                fn_,
                1,
                0,
                tol,
                &mut initd,
                &mut phid,
                &mut zeta1d,
                &mut zeta2d,
                &mut sumd,
                &mut cwrk[(m - 1) as usize],
            );
            if kode != 1 {
                cfn = c64(fn_, 0.0);
                s1 = -zeta1d + cfn * (cfn / (zr + zeta2d));
            } else {
                s1 = -zeta1d + zeta2d;
            }
            //
            // TEST FOR UNDERFLOW AND OVERFLOW
            //
            rs1 = s1.re;
            'l100: {
                'l110: {
                    if !i_on_scale(rs1, ilim, emax) {
                        break 'l110; // goto L110;
                    }
                    if kdflg == 1 {
                        iflag = 2;
                    }
                    if rs1.abs() >= alim {
                        //
                        // REFINE TEST AND SCALE
                        //
                        aphi = phid.norm();
                        rs1 += aphi.ln();
                        if !i_on_scale(rs1, ilim, emax) {
                            break 'l110; // goto L110;
                        }
                        if kdflg == 1 {
                            iflag = 1;
                        }
                        if rs1 >= 0.0 && kdflg == 1 {
                            iflag = 3;
                        }
                    }

                    s2 = csgn * phid * sumd;
                    c2r = s1.re;
                    c2i = s1.im;
                    c2m = scaled_exp(c2r, css[(iflag - 1) as usize].re);
                    s1 = c2m * C64::cis(c2i);
                    s2 *= s1;
                    if iflag == 1 && uchk(s2, tol) != 0 {
                        s2 = C64::ZERO;
                    }
                    break 'l100; // (fall through to L100)
                }
                // L110:
                if rs1 > 0.0 {
                    return -1;
                }
                s2 = C64::ZERO;
                // goto L100;
            }
            // L100:
            cy[(kdflg - 1) as usize] = s2;
            c2 = s2;
            // NOTE: `iflag` is still 0 here if all terms so far went through L110 (so `s2 == 0`),
            // in which case the C++ reads `csr[-1]` (UB); that factor is replaced by 1 here
            // (equivalent for any positive real factor).
            s2 *= if iflag == 0 {
                C64::ONE
            } else {
                csr[(iflag - 1) as usize]
            };
            // Unlike in xsf: pi I overflow (see the module docs).
            if !s2.is_finite() {
                return -1;
            }
            //
            // ADD I AND K FUNCTIONS, K SEQUENCE IN Y(I), I=1,N
            //
            s1 = y[(kk - 1) as usize];
            if kode != 1 {
                nw = s1s2(zr, &mut s1, &mut s2, &mut iuf);
                nz += nw;
            }
            y[(kk - 1) as usize] = s1 * cspn + s2;
            kk -= 1;
            cspn = -cspn;
            if c2 == C64::ZERO {
                kdflg = 1;
                k += 1;
                continue 'for_k;
            }
            if kdflg == 2 {
                break 'l130; // goto L130;
            }
            kdflg = 2;
            k += 1;
            // continue;
        }
        /* If loop is exhausted */
        if k == n + 1 {
            k -= 1;
        }
    }
    // L130:
    let il: i32 = n - k;
    if il == 0 {
        return nz;
    }
    s1 = cy[0];
    s2 = cy[1];
    cs = csr[(iflag - 1) as usize];
    ascle = bry[(iflag - 1) as usize];
    fn_ = (inu + i64::from(il)) as f64;
    for _i in 1..=il {
        // (`i` in the C++)
        c2 = s2;
        s2 = s1 + (fn_ + fnf) * rz * s2;
        s1 = c2;
        fn_ -= 1.0;
        c2 = s2 * cs;
        // Unlike in xsf: pi I overflow (see the module docs).
        if !c2.is_finite() {
            return -1;
        }
        ck = c2;
        c1 = y[(kk - 1) as usize];
        if kode != 1 {
            nw = s1s2(zr, &mut c1, &mut c2, &mut iuf);
            nz += nw;
        }
        y[(kk - 1) as usize] = c1 * cspn + c2;
        kk -= 1;
        cspn = -cspn;
        if iflag < 3 {
            c2m = c2.linf_norm();
            if c2m > ascle {
                iflag += 1;
                ascle = bry[(iflag - 1) as usize];
                s1 *= cs;
                s2 = ck;
                s1 *= css[(iflag - 1) as usize];
                s2 *= css[(iflag - 1) as usize];
                cs = csr[(iflag - 1) as usize];
            }
        }
    }
    nz
}

fn unk2(
    z: C64,
    fnu: f64,
    kode: i32,
    mr: i32,
    n: i32,
    y: &mut [C64],
    tol: f64,
    elim: f64,
    alim: f64,
) -> i32 {
    //***BEGIN PROLOGUE  ZUNK2
    //***REFER TO  ZBESK
    //
    //     ZUNK2 COMPUTES K(FNU,Z) AND ITS ANALYTIC CONTINUATION FROM THE
    //     RIGHT HALF PLANE TO THE LEFT HALF PLANE BY MEANS OF THE
    //     UNIFORM ASYMPTOTIC EXPANSIONS FOR H(KIND,FNU,ZN) AND J(FNU,ZN)
    //     WHERE ZN IS IN THE RIGHT HALF PLANE, KIND=(3-MR)/2, MR=+1 OR
    //     -1. HERE ZN=ZR*I OR -ZR*I WHERE ZR=Z IF Z IS IN THE RIGHT
    //     HALF PLANE OR ZR=-Z IF Z IS IN THE LEFT HALF PLANE. MR INDIC-
    //     ATES THE DIRECTION OF ROTATION FOR ANALYTIC CONTINUATION.
    //     NZ=-1 MEANS AN OVERFLOW WILL OCCUR
    //
    //***ROUTINES CALLED  ZAIRY,ZKSCL,ZS1S2,ZUCHK,ZUNHJ,D1MACH,AZABS
    //***END PROLOGUE  ZUNK2

    let mut ai: C64;
    let mut cfn: C64;
    let mut ck: C64;
    let mut cs: C64;
    let mut csgn: C64;
    let mut cspn: C64;
    let mut c1: C64;
    let mut c2: C64;
    let mut dai: C64;
    let mut s1: C64;
    let mut s2: C64;
    let mut zb: C64;
    let mut zn: C64;
    let mut zr: C64;
    let mut phid = C64::ZERO;
    let mut argd = C64::ZERO;
    let mut zeta1d = C64::ZERO;
    let mut zeta2d = C64::ZERO;
    let mut asumd = C64::ZERO;
    let mut bsumd = C64::ZERO;
    let mut aarg: f64;
    let mut ang: f64;
    let mut aphi: f64;
    let mut ascle: f64;
    let mut c2i: f64;
    let mut c2m: f64;
    let mut c2r: f64;
    let mut fn_: f64;
    let mut rs1: f64;
    let mut i: i32;
    let mut ib: i32;
    let mut iflag: i32 = 0;
    let mut iuf: i32;
    let mut k: i32;
    let mut kdflg: i32;
    let mut kflag: i32;
    let mut kk: i32;
    let mut nai: i32 = 0;
    let mut ndai: i32 = 0;
    let mut nw: i32;
    let mut nz: i32;
    let mut idum: i32 = 0;
    let mut j: i32;
    let mut ipard: i32;

    let cr1: C64 = c64(1.0, 1.73205080756887729); /*   1 + sqrt(3)i  */
    let cr2: C64 = c64(-0.5, -8.66025403784438647e-1); /*      0.5 cr1    */
    let hpi: f64 = 1.57079632679489662; /*      0.5 pi     */
    let pi: f64 = 3.14159265358979324;
    let aic: f64 = 1.26551212348464539; /* log(2 sqrt(pi)) */
    let cip: [C64; 4] = [C64::ONE, -C64::I, c64(-1.0, 0.0), C64::I];
    let cscl: f64 = 1.0 / tol;
    let crsc: f64 = tol;
    let css: [C64; 3] = [c64(cscl, 0.0), C64::ONE, c64(crsc, 0.0)];
    let csr: [C64; 3] = [c64(crsc, 0.0), C64::ONE, c64(cscl, 0.0)];
    let mut phi = [C64::ZERO; 2];
    let mut arg = [C64::ZERO; 2];
    let mut zeta1 = [C64::ZERO; 2];
    let mut zeta2 = [C64::ZERO; 2];
    let mut asum = [C64::ZERO; 2];
    let mut bsum = [C64::ZERO; 2];
    let mut cy = [C64::ZERO; 2];
    let bry: [f64; 3] = [1e3 * D1MACH[0] / tol, tol / (1e3 * D1MACH[0]), D1MACH[1]];

    kdflg = 1;
    kflag = 1;
    fn_ = fnu;
    nz = 0;
    //
    // EXP(-ALIM)=EXP(-ELIM)/TOL=APPROX. ONE PRECISION GREATER THAN
    // THE UNDERFLOW LIMIT
    //
    let x: f64 = z.re;
    let emax = i_max_log(fnu, z, tol);
    zr = z;
    if x < 0.0 {
        zr = -z;
    }
    let yy: f64 = zr.im;
    zn = -zr * C64::I;
    zb = zr;
    let inu = fnu as i64;
    let fnf: f64 = fnu - inu as f64;
    ang = -hpi * fnf;
    let car: f64 = ang.cos();
    let sar: f64 = ang.sin();
    let cpn: f64 = hpi * car;
    let spn: f64 = hpi * sar;
    c2 = c64(spn, -cpn);
    kk = (inu % 4) as i32 + 1;
    cs = cr1 * c2 * cip[(kk - 1) as usize];
    if yy <= 0.0 {
        zn = (-zn).conj();
        zb = zb.conj();
    }
    //
    // K(FNU,Z) IS COMPUTED FROM H(2,FNU,-I*Z) WHERE Z IS IN THE FIRST
    // QUADRANT.  FOURTH QUADRANT VALUES (YY <= 0.0_dp) ARE COMPUTED BY
    // CONJUGATION SINCE THE K FUNCTION IS REAL ON THE POSITIVE REAL AXIS
    //
    j = 2;
    i = 1;
    'for_i: while i < (n + 1) {
        j = 3 - j;
        fn_ = fnu + f64::from(i - 1);
        unhj(
            zn,
            fn_,
            0,
            tol,
            &mut phi[(j - 1) as usize],
            &mut arg[(j - 1) as usize],
            &mut zeta1[(j - 1) as usize],
            &mut zeta2[(j - 1) as usize],
            &mut asum[(j - 1) as usize],
            &mut bsum[(j - 1) as usize],
        );
        if kode != 1 {
            cfn = c64(fn_, 0.0);
            s1 = zeta1[(j - 1) as usize] - cfn * (cfn / (zb + zeta2[(j - 1) as usize]));
        } else {
            s1 = zeta1[(j - 1) as usize] - zeta2[(j - 1) as usize];
        }
        //
        // TEST FOR UNDERFLOW AND OVERFLOW
        //
        rs1 = s1.re;
        if on_scale(rs1, elim) {
            if kdflg == 1 {
                kflag = 2;
            }
            if rs1.abs() >= alim {
                //
                // REFINE TEST AND SCALE
                //
                aphi = phi[(j - 1) as usize].norm();
                aarg = arg[(j - 1) as usize].norm();
                rs1 += aphi.ln() - 0.25 * aarg.ln() - aic;
                if !on_scale(rs1, elim) {
                    /* GO TO 70 */
                    if rs1 > 0.0 {
                        return -1;
                    }
                    // Unlike in xsf: K underflow if x < 0 (see the module docs).
                    kdflg = 1;
                    y[(i - 1) as usize] = C64::ZERO;
                    cs *= -C64::I;
                    nz += 1;
                    if i != 1 && y[(i - 2) as usize] != C64::ZERO {
                        y[(i - 2) as usize] = C64::ZERO;
                        nz += 1;
                    }
                    i += 1;
                    continue 'for_i;
                }
                if kdflg == 1 {
                    kflag = 1;
                }
                if rs1 >= 0.0 && kdflg == 1 {
                    kflag = 3;
                }
            }
            //
            // SCALE S1 TO KEEP INTERMEDIATE ARITHMETIC ON SCALE NEAR
            // EXPONENT EXTREMES
            //
            c2 = arg[(j - 1) as usize] * cr2;
            ai = airy(c2, 0, 2, &mut nai, &mut idum);
            dai = airy(c2, 1, 2, &mut ndai, &mut idum);
            if idum == 4 {
                // abs(arg) too large for airy
                return -2;
            }
            s2 = cs
                * phi[(j - 1) as usize]
                * (ai * asum[(j - 1) as usize] + cr2 * dai * bsum[(j - 1) as usize]);
            c2r = s1.re;
            c2i = s1.im;
            c2m = c2r.exp() * css[(kflag - 1) as usize].re;
            s1 = c2m * C64::cis(c2i);
            s2 *= s1;
            if kflag == 1 && uchk(s2, tol) != 0 {
                /* GO TO 70 */
                if rs1 > 0.0 {
                    return -1;
                }
                // Unlike in xsf: K underflow if x < 0 (see the module docs).
                kdflg = 1;
                y[(i - 1) as usize] = C64::ZERO;
                cs *= -C64::I;
                nz += 1;
                if i != 1 && y[(i - 2) as usize] != C64::ZERO {
                    y[(i - 2) as usize] = C64::ZERO;
                    nz += 1;
                }
                i += 1;
                continue 'for_i;
            }
            if yy <= 0.0 {
                s2 = s2.conj();
            }
            cy[(kdflg - 1) as usize] = s2;
            y[(i - 1) as usize] = s2 * csr[(kflag - 1) as usize];
            cs *= -C64::I;
            if kdflg == 2 {
                break 'for_i;
            }
            kdflg = 2;
            i += 1;
            continue 'for_i;
        }
        /* GO TO 70 */
        if rs1 > 0.0 {
            return -1;
        }
        // Unlike in xsf: K underflow if x < 0 (see the module docs).
        kdflg = 1;
        y[(i - 1) as usize] = C64::ZERO;
        cs *= -C64::I;
        nz += 1;
        if i != 1 && y[(i - 2) as usize] != C64::ZERO {
            y[(i - 2) as usize] = C64::ZERO;
            nz += 1;
        }
        i += 1;
        // continue;
    }
    /* Check for exhausted loop */
    if i == n + 1 {
        i = n;
    }

    let rz: C64 = 2.0 / zr;
    ck = fn_ * rz;
    ib = i + 1;
    if n >= ib {
        fn_ = fnu + f64::from(n - 1);
        ipard = 1;
        if mr != 0 {
            ipard = 0;
        }
        unhj(
            zn,
            fn_,
            ipard,
            tol,
            &mut phid,
            &mut argd,
            &mut zeta1d,
            &mut zeta2d,
            &mut asumd,
            &mut bsumd,
        );
        if kode != 1 {
            cfn = c64(fn_, 0.0);
            s1 = zeta1d - cfn * (cfn / (zb + zeta2d));
        } else {
            s1 = zeta1d - zeta2d;
        }
        rs1 = s1.re;
        'l120: {
            if rs1.abs() <= elim {
                if rs1.abs() < alim {
                    break 'l120; // goto L120;
                }
                //
                // REFINE ESTIMATE AND TEST
                //
                aphi = phid.norm();
                rs1 += aphi.ln();
                if rs1.abs() < elim {
                    break 'l120; // goto L120;
                }
            }
            if rs1 > 0.0 {
                return -1;
            }
            //
            //  FOR X < 0.0, THE I FUNCTION TO BE ADDED WILL OVERFLOW
            //
            if x < 0.0 {
                return -1;
            }
            nz = n;
            for i in 0..n {
                y[i as usize] = C64::ZERO;
            }
            return nz;
        }
        // L120:
        //
        // SCALED FORWARD RECURRENCE FOR REMAINDER OF THE SEQUENCE
        //
        s1 = cy[0];
        s2 = cy[1];
        c1 = csr[(kflag - 1) as usize];
        ascle = bry[(kflag - 1) as usize];
        for i in ib..=n {
            c2 = s2;
            s2 = ck * s2 + s1;
            s1 = c2;
            ck += rz;
            c2 = s2 * c1;
            y[(i - 1) as usize] = c2;
            if kflag < 3 {
                c2m = c2.linf_norm();
                if c2m > ascle {
                    kflag += 1;
                    ascle = bry[(kflag - 1) as usize];
                    s1 *= c1;
                    s2 = c2;
                    s1 *= css[(kflag - 1) as usize];
                    s2 *= css[(kflag - 1) as usize];
                    c1 = csr[(kflag - 1) as usize];
                }
            }
        }
    }
    if mr == 0 {
        return nz;
    }
    //
    // ANALYTIC CONTINUATION FOR RE(Z) < 0.0
    //
    nz = 0;
    let fmr: f64 = f64::from(mr);
    let sgn: f64 = if fmr < 0.0 { pi } else { -pi };
    //
    // CSPN AND CSGN ARE COEFF OF K AND I FUNCTIONS RESP.
    //
    csgn = c64(0.0, sgn);
    if yy <= 0.0 {
        csgn = -csgn;
    }
    let ifn: i64 = inu + i64::from(n) - 1;
    ang = fnf * sgn;
    cspn = C64::cis(ang);
    cspn = neg_if_odd(ifn, cspn);
    //
    // CS=COEFF OF THE J FUNCTION TO GET THE I FUNCTION.  I(FNU,Z) IS
    // COMPUTED FROM EXP(I*FNU*HPI)*J(FNU,-I*Z) WHERE Z IS IN THE FIRST
    // QUADRANT.  FOURTH QUADRANT VALUES (YY <= 0.0_dp) ARE COMPUTED BY
    // CONJUGATION SINCE THE I FUNCTION IS REAL ON THE POSITIVE REAL AXIS
    //
    cs = c64(car, -sar) * csgn;
    let in_: i32 = (ifn % 4) as i32 + 1;
    c2 = cip[(in_ - 1) as usize];
    cs *= c2.conj();
    iuf = 0;
    kk = n;
    kdflg = 1;
    ib -= 1;
    let ic: i32 = ib - 1;
    // Unlike in xsf, lower the exponent-estimate underflow bound from `-elim` to `-ilim`
    // (`exp(rs1) / tol >= f64::MIN_POSITIVE`) and let `uchk` check the evaluated I term.
    let ilim = -(MIN_NORMAL_LOG + tol.ln());
    k = 1;
    'for_k: while k < (n + 1) {
        fn_ = fnu + f64::from(kk - 1);
        'l210: {
            'l172: {
                if n > 2 {
                    // goto L175;
                    // L175:
                    if !((kk == n) && (ib < n)) {
                        if (kk == ib) || (kk == ic) {
                            break 'l172; // goto L172;
                        }
                        unhj(
                            zn,
                            fn_,
                            0,
                            tol,
                            &mut phid,
                            &mut argd,
                            &mut zeta1d,
                            &mut zeta2d,
                            &mut asumd,
                            &mut bsumd,
                        );
                    }
                    break 'l210; // (fall through to L210)
                }
            }
            // L172:
            phid = phi[(j - 1) as usize];
            argd = arg[(j - 1) as usize];
            zeta1d = zeta1[(j - 1) as usize];
            zeta2d = zeta2[(j - 1) as usize];
            asumd = asum[(j - 1) as usize];
            bsumd = bsum[(j - 1) as usize];
            j = 3 - j;
            // goto L210;
        }
        // L210:
        if kode != 1 {
            cfn = c64(fn_, 0.0);
            s1 = -zeta1d + cfn * (cfn / (zb + zeta2d));
        } else {
            s1 = -zeta1d + zeta2d;
        }
        //
        // TEST FOR UNDERFLOW AND OVERFLOW
        //
        rs1 = s1.re;
        'l250: {
            if !i_on_scale(rs1, ilim, emax) {
                if rs1 > 0.0 {
                    return -1;
                }
                s2 = C64::ZERO;
                break 'l250; // goto L250;
            }
            if kdflg == 1 {
                iflag = 2;
            }
            if rs1.abs() >= alim {
                //
                // REFINE  TEST AND SCALE
                //
                aphi = phid.norm();
                aarg = argd.norm();
                // NOTE: the C++ has `0.25f` here, which is exact, so it's the same as `0.25`
                rs1 += aphi.ln() - 0.25 * aarg.ln() - aic;
                if !i_on_scale(rs1, ilim, emax) {
                    if rs1 > 0.0 {
                        return -1;
                    }
                    s2 = C64::ZERO;
                    break 'l250; // goto L250;
                }
                if kdflg == 1 {
                    iflag = 1;
                }
                if rs1 >= 0.0 && kdflg == 1 {
                    iflag = 3;
                }
            }

            ai = airy(argd, 0, 2, &mut nai, &mut idum);
            dai = airy(argd, 1, 2, &mut ndai, &mut idum);
            // Unlike in xsf, also propagate other hard failures from airy.
            if !matches!(idum, 0 | 3) {
                return -2;
            }
            s2 = cs * phid * (ai * asumd + dai * bsumd);
            c2r = s1.re;
            c2i = s1.im;
            c2m = scaled_exp(c2r, css[(iflag - 1) as usize].re);
            s1 = c2m * C64::cis(c2i);
            s2 *= s1;
            if iflag == 1 && uchk(s2, tol) != 0 {
                s2 = C64::ZERO;
            }
        }
        // L250:
        if yy <= 0.0 {
            s2 = s2.conj();
        }
        cy[(kdflg - 1) as usize] = s2;
        c2 = s2;
        // NOTE: `iflag` is still 0 here if all terms so far went to L250 via the first
        // `rs1 < -ilim` branch (so `s2 == 0`), in which case the C++ reads `csr[-1]` (UB); that
        // factor is replaced by 1 here (equivalent for any positive real factor).
        s2 *= if iflag == 0 {
            C64::ONE
        } else {
            csr[(iflag - 1) as usize]
        };
        // Unlike in xsf: pi I overflow (see the module docs).
        if !s2.is_finite() {
            return -1;
        }
        //
        // ADD I AND K FUNCTIONS, K SEQUENCE IN Y(I), I=1,N
        //
        s1 = y[(kk - 1) as usize];
        if kode != 1 {
            nw = s1s2(zr, &mut s1, &mut s2, &mut iuf);
            nz += nw;
        }
        y[(kk - 1) as usize] = s1 * cspn + s2;
        kk -= 1;
        cspn = -cspn;
        cs *= -C64::I;
        if c2 == C64::ZERO {
            kdflg = 1;
            k += 1;
            continue 'for_k;
        }
        if kdflg == 2 {
            break 'for_k;
        }
        kdflg = 2;
        k += 1;
        // continue;
    }
    /* Check for exhausted loop */
    if k == n + 1 {
        k = n;
    }

    let il: i32 = n - k;
    if il == 0 {
        return nz;
    }
    //
    // RECUR BACKWARD FOR REMAINDER OF I SEQUENCE AND ADD IN THE
    // K FUNCTIONS, SCALING THE I SEQUENCE DURING RECURRENCE TO KEEP
    // INTERMEDIATE ARITHMETIC ON SCALE NEAR EXPONENT EXTREMES.
    //
    s1 = cy[0];
    s2 = cy[1];
    cs = csr[(iflag - 1) as usize];
    ascle = bry[(iflag - 1) as usize];
    fn_ = (inu + i64::from(il)) as f64;
    for _i in 1..=il {
        // (`i` in the C++)
        c2 = s2;
        s2 = s1 + (fn_ + fnf) * rz * c2;
        s1 = c2;
        fn_ -= 1.0;
        c2 = s2 * cs;
        // Unlike in xsf: pi I overflow (see the module docs).
        if !c2.is_finite() {
            return -1;
        }
        ck = c2;
        c1 = y[(kk - 1) as usize];
        if kode != 1 {
            nw = s1s2(zr, &mut c1, &mut c2, &mut iuf);
            nz += nw;
        }
        y[(kk - 1) as usize] = c1 * cspn + c2;
        kk -= 1;
        cspn = -cspn;
        if iflag < 3 {
            c2m = ck.linf_norm();
            if c2m > ascle {
                iflag += 1;
                ascle = bry[(iflag - 1) as usize];
                s1 *= cs;
                s2 = ck;
                s1 *= css[(iflag - 1) as usize];
                s2 *= css[(iflag - 1) as usize];
                cs = csr[(iflag - 1) as usize];
            }
        }
    }
    nz
}

fn uoik(
    z: C64,
    fnu: f64,
    kode: i32,
    ikflg: i32,
    n: i32,
    y: &mut [C64],
    tol: f64,
    elim: f64,
    alim: f64,
) -> i32 {
    //***BEGIN PROLOGUE  ZUOIK
    //***REFER TO  ZBESI,ZBESK,ZBESH
    //
    //     ZUOIK COMPUTES THE LEADING TERMS OF THE UNIFORM ASYMPTOTIC
    //     EXPANSIONS FOR THE I AND K FUNCTIONS AND COMPARES THEM
    //     (IN LOGARITHMIC FORM) TO ALIM AND ELIM FOR OVER AND UNDERFLOW
    //     WHERE ALIM.LT.ELIM. IF THE MAGNITUDE, BASED ON THE LEADING
    //     EXPONENTIAL, IS LESS THAN ALIM OR GREATER THAN -ALIM, THEN
    //     THE RESULT IS ON SCALE. IF NOT, THEN A REFINED TEST USING OTHER
    //     MULTIPLIERS (IN LOGARITHMIC FORM) IS MADE BASED ON ELIM. HERE
    //     EXP(-ELIM)=SMALLEST MACHINE NUMBER*1.0E+3 AND EXP(-ALIM)=
    //     EXP(-ELIM)/TOL
    //
    //     IKFLG=1 MEANS THE I SEQUENCE IS TESTED
    //          =2 MEANS THE K SEQUENCE IS TESTED
    //     NUF = 0 MEANS THE LAST MEMBER OF THE SEQUENCE IS ON SCALE
    //         =-1 MEANS AN OVERFLOW WOULD OCCUR
    //     IKFLG=1 AND NUF.GT.0 MEANS THE LAST NUF Y VALUES WERE SET TO ZERO
    //             THE FIRST N-NUF VALUES MUST BE SET BY ANOTHER ROUTINE
    //     IKFLG=2 AND NUF.EQ.N MEANS ALL Y VALUES WERE SET TO ZERO
    //     IKFLG=2 AND 0.LT.NUF.LT.N NOT CONSIDERED. Y MUST BE SET BY
    //             ANOTHER ROUTINE
    //
    //***ROUTINES CALLED  ZUCHK,ZUNHJ,ZUNIK,D1MACH,AZABS,AZLOG
    //***END PROLOGUE  ZUOIK

    let mut arg = C64::ZERO;
    let mut asum = C64::ZERO;
    let mut bsum = C64::ZERO;
    let mut cz: C64;
    let mut phi = C64::ZERO;
    let mut sum = C64::ZERO;
    let mut zeta1 = C64::ZERO;
    let mut zeta2 = C64::ZERO;
    let mut zn = C64::ZERO;
    let mut zr: C64;
    // (uninitialized in the C++; only read if `iform == 2`, in which case it has been set)
    let mut aarg: f64 = 0.0;
    let mut aphi: f64;
    let mut ax: f64;
    let mut ay: f64;
    let fnn: f64;
    let gnn: f64;
    let mut gnu: f64;
    let mut rcz: f64;
    let mut iform: i32;
    let mut init: i32;
    let mut nn: i32;
    let aic: f64 = 1.265512123484645396;
    let mut cwrk = [C64::ZERO; 16];

    let mut nuf: i32 = 0;
    nn = n;
    let x: f64 = z.re;
    zr = z;
    if x < 0. {
        zr = -z;
    }
    let zb: C64 = zr;
    let yy: f64 = zr.im;
    ax = x.abs() * SQRT_3;
    ay = yy.abs();
    iform = 1;
    if ay > ax {
        iform = 2;
    }
    gnu = fnu.max(1.);
    if ikflg != 1 {
        fnn = f64::from(nn);
        gnn = fnu + fnn - 1.0;
        gnu = gnn.max(fnn);
    }

    if iform != 2 {
        init = 0;
        unik(
            zr, gnu, ikflg, 1, tol, &mut init, &mut phi, &mut zeta1, &mut zeta2, &mut sum,
            &mut cwrk,
        );
        cz = -zeta1 + zeta2;
    } else {
        zn = -zr * C64::I;
        if yy <= 0. {
            zn.re = -zn.re;
        }
        unhj(zn, gnu, 1, tol, &mut phi, &mut arg, &mut zeta1, &mut zeta2, &mut asum, &mut bsum);
        cz = zeta2 - zeta1;
        aarg = arg.norm();
    }
    if kode == 2 {
        cz -= zb;
    }
    if ikflg == 2 {
        cz = -cz;
    }
    aphi = phi.norm();
    rcz = cz.re;

    /*  OVERFLOW TEST  */
    // Unlike in xsf: overflow threshold (see the module docs).
    let rmax = if ikflg == 1 {
        i_max_log(fnu, z, tol)
    } else {
        MAXLOG
    };
    if rcz > rmax {
        return -1;
    }
    if rcz >= alim {
        rcz += aphi.ln();
        if iform == 2 {
            rcz -= 0.25 * aarg.ln() + aic;
        }
        if rcz > rmax {
            return -1;
        }
    } else {
        /*  UNDERFLOW TEST  */
        if rcz >= -elim {
            if rcz > -alim {
                /* pass */
            } else {
                rcz += aphi.ln();
                if iform == 2 {
                    rcz -= 0.25 * aarg.ln() + aic;
                }
                if rcz > -elim {
                    /* goto 30 */
                    cz += phi.ln();
                    if iform != 1 {
                        cz -= 0.25 * arg.ln() + aic;
                    }
                    ax = rcz.exp() / tol;
                    ay = cz.im;
                    // Unlike in xsf (real `exp(ay)`), use `cis(ay)` as in the Fortran
                    cz = ax * C64::cis(ay);
                    if uchk(cz, tol) != 0 {
                        for i in 0..nn {
                            y[i as usize] = C64::ZERO;
                        }
                        return nn;
                    }
                } else {
                    for i in 0..nn {
                        y[i as usize] = C64::ZERO;
                    }
                    return nn;
                }
            }
        } else {
            for i in 0..nn {
                y[i as usize] = C64::ZERO;
            }
            return nn;
        }
    }
    if (ikflg == 2) || (n == 1) {
        return nuf;
    }
    /* 140 */
    loop {
        gnu = fnu + f64::from(nn - 1);
        if iform != 2 {
            init = 0;
            unik(
                zr, gnu, ikflg, 1, tol, &mut init, &mut phi, &mut zeta1, &mut zeta2, &mut sum,
                &mut cwrk,
            );
            cz = zeta2 - zeta1;
        } else {
            unhj(zn, gnu, 1, tol, &mut phi, &mut arg, &mut zeta1, &mut zeta2, &mut asum, &mut bsum);
            cz = zeta2 - zeta1;
            // NOTE: `abs(phi)` (not `abs(arg)` as in the Fortran) in the C++; kept as in the C++
            aarg = phi.norm();
        }
        if kode == 2 {
            cz -= zb;
        }

        /* 170 */
        aphi = phi.norm();
        rcz = cz.re;

        if rcz >= -elim {
            if rcz > -alim {
                return nuf;
            }
            rcz += aphi.ln();
            if iform == 2 {
                rcz -= 0.25 * aarg.ln() + aic;
            }
            if rcz > -elim {
                cz += phi.ln();
                if iform != 1 {
                    cz -= 0.25 * arg.ln() + aic;
                }
                ax = rcz.exp() / tol;
                ay = cz.im;
                cz = ax * (ay.cos() + ay.sin() * C64::I);
                if uchk(cz, tol) == 0 {
                    return nuf;
                }
            }
        }

        y[(nn - 1) as usize] = C64::ZERO;
        nn -= 1;
        nuf += 1;
        if nn == 0 {
            return nuf;
        }
    }
    // return -1;  (unreachable)
}

fn wrsk(
    zr: C64,
    fnu: f64,
    kode: i32,
    n: i32,
    y: &mut [C64],
    cw: &mut [C64],
    tol: f64,
    elim: f64,
    alim: f64,
) -> i32 {
    //***BEGIN PROLOGUE  ZWRSK
    //***REFER TO  ZBESI,ZBESK
    //
    //     ZWRSK COMPUTES THE I BESSEL FUNCTION FOR RE(Z).GE.0.0 BY
    //     NORMALIZING THE I FUNCTION RATIOS FROM ZRATI BY THE WRONSKIAN
    //
    //***ROUTINES CALLED  D1MACH,ZBKNU,ZRATI,AZABS
    //***END PROLOGUE  ZWRSK

    let mut cinu: C64;
    let mut cscl: C64;
    let mut ct: C64;
    let mut st: C64;
    let mut ascle: f64;
    let yy: f64;
    let mut nz: i32;

    //
    // I(FNU+I-1,Z) BY BACKWARD RECURRENCE FOR RATIOS
    // Y(I)=I(FNU+I,Z)/I(FNU+I-1,Z) FROM CRATI NORMALIZED BY THE
    // WRONSKIAN WITH K(FNU,Z) AND K(FNU+1,Z) FROM CBKNU.
    //
    nz = 0;
    let nw: i32 = bknu(zr, fnu, kode, 2, cw, tol, elim, alim);
    if nw != 0 {
        /* 50 */
        nz = -1;
        if nw == -2 {
            nz = -2;
        }
        return nz;
    }
    rati(zr, fnu, n, y, tol);
    //
    // RECUR FORWARD ON I(FNU+1,Z) = R(FNU,Z)*I(FNU,Z),
    // R(FNU+J-1,Z)=Y(J),  J=1,...,N
    //
    cinu = C64::ONE;
    if kode != 1 {
        yy = zr.im;
        cinu = C64::cis(yy);
    }
    //
    // ON LOW EXPONENT MACHINES THE K FUNCTIONS CAN BE CLOSE TO BOTH THE
    // UNDER AND OVERFLOW LIMITS AND THE NORMALIZATION MUST BE SCALED TO
    // PREVENT OVER OR UNDERFLOW.  CUOIK HAS DETERMINED THAT THE RESULT
    // IS ON SCALE.
    //
    let acw: f64 = cw[1].norm();
    ascle = 1e3 * D1MACH[0] / tol;
    cscl = C64::ONE;

    if acw <= ascle {
        cscl = c64(1.0 / tol, 0.0);
    } else {
        ascle = 1.0 / ascle;
        if acw >= ascle {
            cscl = c64(tol, 0.0);
        }
    }

    let c1: C64 = cw[0] * cscl;
    let c2: C64 = cw[1] * cscl;
    st = y[0];
    //
    // CINU=CINU*(CONJG(CT)/ABS(CT))*(1.0_dp/ABS(CT) PREVENTS
    // UNDER- OR OVERFLOW PREMATURELY BY SQUARING ABS(CT)
    //
    ct = zr * (c2 + st * c1);
    let act: f64 = ct.norm();
    let rct: C64 = c64(1.0 / act, 0.0);
    ct = ct.conj() * rct;
    cinu *= ct * rct;
    y[0] = cinu * cscl;
    if n == 1 {
        return nz;
    }
    for i in 2..=n {
        cinu *= st;
        st = y[(i - 1) as usize];
        y[(i - 1) as usize] = cinu * cscl;
    }
    nz
}

// Translated from `xsf/amos.h` and `xsf/error.h` (scipy/xsf@b1eb270)

// amos.h

/// `sf_error_t` values that `ierr_to_sferr` can return (`set_error` itself is a no-op here)
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum SfError {
    Ok,
    Underflow,
    Domain,
    Overflow,
    Loss,
    NoResult,
    Memory,
}

//
// Return sf_error equivalents for AMOS ierr values.
// 'ierr' refers to the last parameter of the AMOS functions
// airy(), besh(), besi(), besj(), besk(), besy(), and biry().
//
pub(crate) fn ierr_to_sferr(nz: i32, ierr: i32) -> SfError {
    if nz != 0 {
        return SfError::Underflow;
    }

    match ierr {
        1 => SfError::Domain,
        2 => SfError::Overflow,
        3 => SfError::Loss,
        4 => SfError::NoResult,
        5 => SfError::NoResult, /* Algorithm termination condition not met */
        6 => SfError::Memory,   /* Memory allocation failed */
        _ => SfError::Ok,
    }
}

// error.h

pub(crate) fn set_error_and_nan(code: SfError, value: &mut C64) {
    if code != SfError::Ok
        && (code == SfError::Domain || code == SfError::Overflow || code == SfError::NoResult)
    {
        value.re = f64::NAN;
        value.im = f64::NAN;
    }
}

#[cfg(test)]
mod tests {
    use num_complex::Complex;

    use super::*;

    #[test]
    fn besi_keeps_loss_of_significance_for_negative_re_z() {
        // `|z| > 32768`, as in scipy/xsf#555; `e^-|Re z| I_0(z)` by mpmath at 40 digits
        let z = c64(-95381.943943023245, 4346.9032242895491);
        let expected = c64(0.000_604_213_545_988_240_9, 0.001_140_967_507_357_412_3);
        let mut cy = [C64::ZERO];
        let mut ierr = 0;
        besi(z, 0.0, 2, 1, &mut cy, &mut ierr);
        assert_eq!(ierr, 3);
        assert!((cy[0] - expected).norm() <= 5e-14 * expected.norm());
    }

    #[test]
    fn besy_counts_terms_that_underflow_past_the_cutoff() {
        let besy2 = |fnu| {
            let mut cy = [C64::ONE; 2];
            let mut ierr = 0;
            let nz = besy(c64(0.0, 740.0), fnu, 2, 2, &mut cy, &mut ierr);
            (nz, ierr, cy)
        };
        // `|e^-740 Y_v(740i)| < DBL_MIN` for v = 1088, 1089 by Arb
        assert_eq!(besy2(1088.0), (2, 0, [C64::ZERO; 2]));

        // `e^-740 Y_v(740i)` for v = 1060, 1061 by Arb
        let expected =
            [c64(0.0, 4.135_044_141_427_837e-295), c64(-1.299_662_530_724_682e-295, 0.0)];
        let (nz, ierr, cy) = besy2(1060.0);
        assert_eq!((nz, ierr), (0, 0));
        xsref::assert_close(cy.map(Complex::from), expected.map(Complex::from), 5e-13, 1060.0);
    }
}
