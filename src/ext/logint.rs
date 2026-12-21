use core::f64::consts::{LN_2, LOG2_E};

use crate::consts::EGAMMA;
use crate::expi;
use crate::xsf::cephes::chbevl::chbevl;
use crate::xsf::cephes::polevl::polevl;

// The upper endpoint of the R series has log2(1 + t / 16) = 3.
const ASYMPTOTIC: f64 = 112.0;

/// Logarithmic integral $\mathrm{li}(x)$ for real input
///
/// # Definition
///
/// $$
/// \mathrm{li}(x) = \int_0^x \frac{\dd t}{\ln t} = \mathrm{Ei}(\ln x)
/// $$
///
/// where $x > 0$ and the integral is a Cauchy principal value for $x > 1$ [^DLMF].
///
/// - Returns $-\infty$ at $x = 1$ and `NaN` for $x \le 0$.
/// - The zero at $x \approx 1.45137$ is the Ramanujan-Soldner constant.
///
/// # See also
/// - [`expi`]: exponential integral $\mathrm{Ei}(x)$
/// - [`offset_logint`]: offset logarithmic integral $\mathrm{Li}(x)$
/// - [`riemann_r`]: Riemann prime-counting function $R(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/6.2.E8>.
#[doc(alias = "li")]
#[must_use]
pub fn logint(x: f64) -> f64 {
    // Split the Ramanujan-Soldner constant to retain the distance to the zero even at MU.
    const MU: f64 = 1.451369234883381;
    const MU_LO: f64 = -4.82713642696033e-17;
    const LOG_MU: f64 = 0.3725074107813666;

    let t = x.ln();
    if !(x > 0.0) {
        f64::NAN
    } else if t.abs() >= ASYMPTOTIC {
        asymptotic::<13>(x, t)
    } else if t <= -64.0 || t >= 48.0 {
        asymptotic::<28>(x, t)
    } else if t < -0.5 {
        // (t - 1/2) li(x) / x stays close to one, including near t = -1/2.
        let z = 4.0 * ((-t).log2() + 1.0) / 7.0 - 2.0;
        x * (chbevl(z, &SMALL_LI) / (t - 0.5))
    } else if t < LOG_MU / 2.0 {
        expi(t)
    } else if t < 1.0 {
        li_difference(((x - MU) - MU_LO) / MU, LOG_MU, &AT_MU)
    } else {
        // DLMF 6.6.1 gives
        //
        // t Ei(t) - exp(t) = -1 + t (γ + log(t) - 1) + sum_{k>=2} t^k / ((k - 1) k!).
        //
        // Keep x exact in the leading term and scale the correction with exp(-t).
        //
        // Beyond n the ratio is below 1/2. Twice the first omitted term times exp(-t) is below
        // 1e-20 throughout [1, 48].
        let n = (2.0 * t) as i32 + 32;
        let s = (2..=n).rev().fold(0.0, |s, k| {
            let k = f64::from(k);
            (s + 1.0 / (k - 1.0)) * (t / k)
        });
        let correction = t * (EGAMMA + t.ln() - 1.0 + s) - 1.0;
        let leading = x / t;
        leading + leading * (correction * (-t).exp())
    }
}

/// Offset logarithmic integral $\mathrm{Li}(x)$ for real input
///
/// # Definition
///
/// $$
/// \mathrm{Li}(x) = \int_2^x \frac{\dd t}{\ln t} = \mathrm{li}(x) - \mathrm{li}(2)
/// $$
///
/// where $x \ge 2$ [^DLMF]. Returns `NaN` for $x < 2$.
///
/// # See also
/// - [`logint`]: logarithmic integral $\mathrm{li}(x)$
/// - [`riemann_r`]: Riemann prime-counting function $R(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/6.2.E8>.
#[doc(alias = "Li")]
#[must_use]
pub fn offset_logint(x: f64) -> f64 {
    const LI_TWO: f64 = 1.045163780117493;

    if x < 2.0 {
        f64::NAN
    } else if x < 4.0 {
        li_difference((x - 2.0) / 2.0, LN_2, &AT_TWO)
    } else {
        logint(x) - LI_TWO
    }
}

/// li(x) - li(b) for d = (x - b) / b and a = log(b). Split off the log term in Ei(a + h) so both
/// terms vanish with h = log(x / b) (DLMF 6.2.7).
fn li_difference(d: f64, a: f64, coefficients: &[f64]) -> f64 {
    let h = d.ln_1p();
    (h / a).ln_1p() + h * polevl(h, coefficients)
}

/// Riemann prime-counting function $R(x)$ for real input
///
/// # Definition
///
/// $$
/// R(x) = 1 + \sum\_{k=1}^\infty \frac{(\ln x)^k}{k \cdot k! \zeta(k + 1)}
/// $$
///
/// where $x > 0$ [^Gram]. This is a smooth approximation to the number of primes up to $x$.
///
/// - Returns $1$ at $x = 1$ and `NaN` for $x \le 0$.
///
/// # See also
/// - [`logint`]: logarithmic integral $\mathrm{li}(x)$
/// - [`riemann_zeta`](crate::riemann_zeta): Riemann zeta function $\zeta(s)$
///
/// [^Gram]: Wolfram MathWorld, <https://mathworld.wolfram.com/GramSeries.html>.
#[must_use]
pub fn riemann_r(x: f64) -> f64 {
    let t = x.ln();
    if !(x > 0.0) {
        f64::NAN
    } else if x < 1.0 {
        // Gram's series cancels below 1. Scale out the roughly cubic decay in |t|.
        let scale = 24.0 - t * (12.0 - t * (3.0 - t));
        (24.0 + r_correction(-t, 12.0, 6.0, &SMALL_R)) / scale
    } else if t < ASYMPTOTIC {
        x / (1.0 + t) * (1.0 + r_correction(t, 16.0, 3.0, &LARGE_R))
    } else {
        asymptotic::<13>(x, t)
    }
}

/// Factor u / (1 + u) out of the change in scaled R from its value at x = 1, where u = |log(x)|.
/// The log2 map covers [0, 756] below 1 and [0, 112] above 1.
fn r_correction(u: f64, shift: f64, span: f64, coefficients: &[f64]) -> f64 {
    let z = 4.0 * (1.0 + u / shift).log2() / span - 2.0;
    u * chbevl(z, coefficients) / (1.0 + u)
}

/// DLMF 6.12.1 and 6.12.2 with t = log(x). For t >= 112 the relative contribution of li(sqrt(x)) to
/// R is below machine precision.
fn asymptotic<const N: i32>(x: f64, t: f64) -> f64 {
    if x.is_infinite() {
        x
    } else {
        // The first omitted term (N + 1)! / |t|^(N + 1) is below 2e-18 in both ranges.
        let z = t.recip();
        let sum = (1..=N).rev().fold(1.0, |s, k| 1.0 + f64::from(k) * z * s);
        if t < 0.0 {
            // Scale by x last for subnormal results.
            x * (sum / t)
        } else {
            x / t * sum
        }
    }
}

// Generated by tools/accuracy/logint_coeffs.py. Taylor series for the regular part of Ei at log(mu)
// and log(2), then Chebyshev series for the scaled logarithmic integral and R corrections.

#[rustfmt::skip]
const AT_MU: [f64; 17] = [
    2.351554865570546e-16, 4.2424194903882885e-15, 7.230669961672798e-14,
    1.1603046814195214e-12, 1.746345479752011e-11, 2.454516516119882e-10,
    3.2056971517296526e-09, 3.868228477723948e-08, 4.283877949222866e-07,
    4.320007766390822e-06, 3.9299458146496575e-05, 0.00031888587136831017,
    0.0022764039044718323, 0.014058457874600975, 0.0736491178369258,
    0.3216900454331978, 1.2117053830864597,
];

#[rustfmt::skip]
const AT_TWO: [f64; 17] = [
    3.1847179845036144e-16, 5.739802096976526e-15, 9.771842027440679e-14,
    1.5661066059235568e-12, 2.3537175649192404e-11, 3.3027166227992126e-10,
    4.305190392049577e-09, 5.183209480774656e-08, 5.724656823346806e-07,
    5.753993480009515e-06, 5.213121170919508e-05, 0.0004208059268116604,
    0.0029833168032544328, 0.018248486294717186, 0.09424592867821775,
    0.4020105503861595, LOG2_E,
];

#[rustfmt::skip]
const SMALL_LI: [f64; 30] = [
    9.002027972249006e-21, -2.5252680545441586e-17, 1.1961934931613035e-18,
    4.1495836692090854e-16, -8.741709468854741e-17, -6.729210928915421e-15,
    3.3047882360678397e-15, 1.0748514765753584e-13, -9.695226161260363e-14,
    -1.6748422173014735e-12, 2.4614611130233445e-12, 2.5050093238880674e-11,
    -5.64311570676604e-11, -3.494444739136783e-10, 1.1872424487365444e-09,
    4.283489359324259e-09, -2.2923651210784766e-08, -3.8741534128469514e-08,
    3.996813932363891e-07, 1.5197097172471007e-08, -6.0178240887042346e-06,
    1.0232612193553976e-05, 6.873701958822327e-05, -0.0002972871872839246,
    -0.00025668675125613066, 0.0049785200272590095, -0.014546540822433092,
    0.008139122651600566, 0.04955271285732932, 1.8897852926738752,
];

#[rustfmt::skip]
const LARGE_R: [f64; 44] = [
    1.3566883730613904e-19, 1.449432402726871e-19, -2.1302169644695255e-18,
    1.6315337133341764e-18, 2.2954634557936924e-17, -5.787212965005792e-17,
    -1.4475214573391716e-16, 8.561654655274763e-16, -1.9847749447398662e-16,
    -7.625250315660913e-15, 1.740330538592158e-14, 2.7986694760561143e-14,
    -2.0671136550702936e-13, 2.804386025244454e-13, 8.450350060186049e-13,
    -4.538588592237581e-12, 8.042050631903187e-12, 8.408975679320423e-12,
    -1.0693581078625936e-10, 3.637686523004427e-10, -3.925335819797793e-10,
    -2.340519354302558e-09, 1.397086238450106e-08, -3.319602105305571e-08,
    -3.527566716380785e-09, 3.3980293632365724e-07, -1.437033608689473e-06,
    3.2606270451445855e-06, -1.9025483165294135e-06, -2.0990718975888175e-05,
    0.0001254735719926391, -0.0004730818133833189, 0.0014330222509776945,
    -0.0037122102724733517, 0.008382682871240938, -0.016518659342651117,
    0.028065260643881672, -0.03979502270719851, 0.04296230816001184,
    -0.02232850881646354, -0.04121251795861048, 0.16272169822985433,
    -0.33458454019742434, 0.4664373434932096,
];

#[rustfmt::skip]
const SMALL_R: [f64; 72] = [
    2.777866928205626e-17, -2.207445713196304e-17, 6.3646463618891305e-18,
    -1.5419137988187854e-17, -1.646168554272166e-16, 7.193124348056172e-16,
    -7.230134616021865e-17, -3.996367726995351e-15, 4.87550506202641e-15,
    1.0777275700411945e-14, -2.4919828004436698e-14, -7.910777814763109e-15,
    4.462081786507505e-14, -2.0279155809283445e-14, 1.4651712096591336e-13,
    -2.4003439993095405e-13, -1.154267446007441e-12, 2.7767809085167036e-12,
    2.6975405465558963e-12, -1.2361656940267871e-11, 1.7751552611092612e-12,
    2.646719341944096e-11, -2.1976876335652296e-11, -6.972744087584061e-12,
    3.680001294374745e-12, -2.4032068110200887e-11, 2.2667119188297687e-10,
    -7.300231372371375e-10, -3.044005924179073e-10, 5.243663834547852e-09,
    4.5232271003700374e-10, -2.162215449061283e-08, -3.4210190699165586e-08,
    1.0008017137548325e-07, 3.0411101211097096e-07, -5.003494052687634e-07,
    -1.2865219773695303e-06, 1.5830153872540298e-06, 3.117033246159779e-06,
    -1.06527539071659e-06, -5.425490507627959e-06, -8.813384820233532e-06,
    1.0748444126321033e-05, 1.624475830580891e-05, 2.986015122814645e-08,
    1.9627576835917072e-05, -9.90283641018036e-05, 6.809531767310968e-05,
    -7.830348899955843e-05, -3.548067047578391e-05, 0.0005898550940409141,
    -0.001432972037137061, 0.0031934524389734265, -0.005753936052883672,
    0.008709943726667802, -0.011541913449960646, 0.011275220563851057,
    -0.004982446687838822, -0.01305042462678569, 0.04795203522844977,
    -0.10249296550468853, 0.17356941368311637, -0.2438330739528034,
    0.28115970690667885, -0.23407944936257483, 0.05091041095426426,
    0.291588152447423, -0.7198022703272522, 0.9877725669492287,
    -0.6716112966700778, -0.4244006446933407, -2.8873483903536927,
];
