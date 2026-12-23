//! Tracy-Widom distributions, by the Hastings-McLeod solution of Painlevé II

use core::f64::consts::LN_2;

use crate::utils::mul_exp;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, dd, two_prod};
use crate::xsf::cephes::{TWO_THIRDS, zeta_dd};

/// The `|s|` beyond which the tail expansions are used
const EDGE: f64 = 6.0;

// The tables are from tools/coeffs/tracy_widom_tables.py.

/// q, q', and the other fields of `HastingsMcLeod`, at s = -EDGE, ..., EDGE
#[rustfmt::skip]
const CENTRAL: [[f64; 13]; 5] = [
    [1.7310249588317788, 1.579487087847008, 1.411176929362394, 1.2179531462532538, 0.9833913497278054, 0.6880603646051181, 0.3670615515480784, 0.13564354350447158, 0.03492814926459572, 0.006591159404919759, 0.0009515638989306587, 0.0001083444281942045, 9.947694360291132e-06],
    [-0.1447782842572886, -0.1589913778691818, -0.17890232996761865, -0.21022824898163311, -0.2631093114161744, -0.3231946136691825, -0.29537210544755005, -0.16055871475984101, -0.05311008678789598, -0.011913090649543762, -0.0019586412549620924, -0.0002474138912769155, -2.4765200397326338e-05],
    [9.020948130683266, 6.275251004205901, 4.03193243286129, 2.2939206841392807, 1.0681413704096603, 0.35374863744835555, 0.0690913807089234, 0.007041400501279357, 0.0003792417560265292, 1.1589694593594667e-05, 2.143793307641122e-07, 2.5210578553469452e-09, 1.9575412195332123e-11],
    [7.278816139236562, 5.622378711823955, 4.125394781131403, 2.8082358185088743, 1.703153383438643, 0.8622620912705434, 0.3369606979305514, 0.09709906851496333, 0.0208013720722183, 0.003412960779088439, 0.0004406879545696212, 4.574302742362835e-05, 3.881628094823914e-06],
    [18.360287043737966, 10.753991955511331, 5.642343052030466, 2.521742189048549, 0.8837651153091384, 0.21416616639263136, 0.031105985306312353, 0.0024976784541430822, 0.0001124526242501791, 2.9940478745085563e-06, 4.957912276235516e-08, 5.317793264746373e-10, 3.817232659016744e-12],
];

/// Polynomials in (EDGE / -s)^3 - 1/2, for `int_q` and `int_v`
#[rustfmt::skip]
const LEFT: [[f64; 16]; 2] = [
    [2.291191312713233e-08, -8.077597103583547e-09, -2.8288351256587966e-08, 1.6659276945145094e-08, 1.1698787492889785e-08, -1.5517607227900972e-08, 2.589755777801708e-09, 1.0149638097003572e-08, -8.356252728273698e-09, -1.0164209385529305e-08, 8.12182571366703e-09, 3.329992189498742e-08, 1.398787708322664e-07, 2.0934413116436783e-06, 0.0002748054615916147, 0.4715414158923896],
    [-2.6489344891169634e-07, -7.719363447533254e-08, 4.769396239517283e-07, -5.582470901025503e-08, -3.329198223203138e-07, 1.8217432610595304e-07, 9.562079729913421e-08, -1.8195949538582847e-07, 2.63805973845347e-08, 1.7414782626903318e-07, -8.485056204278555e-09, -2.7103503501330457e-07, -8.08922543022443e-07, -6.179267651567719e-06, -0.00022269889257725645, 0.1364301202175447],
];

/// Polynomials in (EDGE / s)^(3/2) - 1/2, for β = 1, 2, 4
#[rustfmt::skip]
const RIGHT: [[f64; 18]; 3] = [
    [-2.645924228569174e-07, 1.3802854413926875e-07, 3.344703471105579e-07, -1.7687681215590767e-07, -2.2187787585837656e-07, 1.3884898878096105e-07, 6.204437626673607e-08, 1.1902540767397048e-08, -1.6319558320006182e-07, 2.58045415054576e-07, -5.429126330331818e-07, 1.4118152958791976e-06, -3.89515471969853e-06, 1.2518267801459418e-05, -4.8442514222388e-05, 0.0002434339083846264, -0.0018507050711704764, 0.03579865263145803],
    [-2.217435612662645e-12, 4.522086823194747e-12, -6.560962641859309e-12, 1.3593846570626759e-11, -3.101750881661491e-11, 7.097800667073626e-11, -1.6987492961316745e-10, 4.2959746875841446e-10, -1.1526605008357421e-09, 3.304665413356511e-09, -1.0214728959133663e-08, 3.442397059932651e-08, -1.2832219566843268e-07, 5.394116701765658e-07, -2.626664266575761e-06, 1.542235024405759e-05, -0.00011660769989653952, 0.0012911141527170136],
    [-1.6799573447764086e-10, 2.45284836454713e-10, -1.545900453267623e-10, 2.1356159422295833e-10, -4.185118533130861e-10, 6.62884373549869e-10, -1.0564346576628586e-09, 1.7966543424980198e-09, -3.2066370323137274e-09, 6.014907920386811e-09, -1.1933789336810016e-08, 2.5193686935327496e-08, -5.695887843284325e-08, 1.3884193932910527e-07, -3.6711047315965304e-07, 1.0549275525000438e-06, -3.2434489129831115e-06, 9.570622489964351e-06],
];

/// The solution of q'' = s q + 2 q^3 with q(s) ~ Ai(s) for s -> ∞, and the integrals v of q^2,
/// `int_q` of q, and `int_v` of v over (s, ∞)
struct HastingsMcLeod {
    q: f64,
    v: f64,
    int_q: f64,
    int_v: Dd,
}

impl HastingsMcLeod {
    /// Taylor series at the nearest integer
    fn central(s: f64) -> Self {
        /// The poles of q are at least 2.8 away from any center, and (0.5 / 2.8)^22 < 2^-53.
        const N: usize = 22;

        let center = s.round();
        let h = s - center;
        let i = (center + EDGE) as usize;
        let cauchy = |a: &[f64], b: &[f64], k| (0..=k).map(|j| a[j] * b[k - j]).sum::<f64>();
        let integral = |terms: &[f64]| {
            let from_smallest = terms.iter().enumerate().rev();
            h * from_smallest.map(|(k, x)| x / (k + 1) as f64).sum::<f64>()
        };

        // The terms of q, v, and q'' / q = s + 2 q^2
        let (mut q, mut v, mut ratio) = ([0.0; N + 2], [0.0; N + 1], [0.0; N]);
        let [q0, dq0, v0, int_q, int_v] = CENTRAL.map(|row| row[i]);
        (q[0], q[1], v[0]) = (q0, dq0 * h, v0);
        (ratio[0], ratio[1]) = (center, h);
        for k in 0..N {
            let q2 = cauchy(&q, &q, k);
            v[k + 1] = -h * q2 / (k + 1) as f64;
            ratio[k] += 2.0 * q2;
            q[k + 2] = h * h * cauchy(&ratio, &q, k) / ((k + 1) * (k + 2)) as f64;
        }
        Self {
            q: q.iter().rev().sum(),
            v: v.iter().rev().sum(),
            int_q: int_q - integral(&q),
            int_v: Dd::new(int_v - integral(&v)),
        }
    }

    /// Corrections to the leading terms for s -> -∞ (DLMF 32.14.4)
    fn left(s: Dd) -> Self {
        let t = -s.hi;
        let root = t.sqrt();
        let w = (EDGE / t).powi(3);
        let (a, da) = polevl_diff(w - 0.5, &LEFT[0]);
        let (b, db) = polevl_diff(w - 0.5, &LEFT[1]);
        Self {
            q: root * (1.5 * a - 3.0 * w * da),
            v: 0.25 * t * t + (0.125 - 3.0 * w * db) / t,
            int_q: t * root * a + 0.5 * LN_2,
            int_v: (s * s * s * TWO_THIRDS).mul_pwr2(-0.125) + (0.125 * t.ln() + b),
        }
    }

    /// The CDF, SF and PDF of s, which is √2 x for β = 4
    fn distribution(&self, beta: u8) -> [f64; 3] {
        let &Self { q, v, int_q, int_v } = self;
        let from_ln = |ln, slope| [mul_exp_dd(1.0, ln), -ln.hi.exp_m1(), mul_exp_dd(slope, ln)];
        match beta {
            1 => from_ln((int_v + int_q).mul_pwr2(-0.5), 0.5 * (v + q)),
            2 => from_ln(-int_v, v),
            _ => {
                // F_4 = √F_2 cosh(y)
                let (ln, y) = (int_v.mul_pwr2(-0.5), 0.5 * int_q);
                let cosh_m1 = 2.0 * (0.5 * y).sinh().powi(2);
                [
                    mul_exp_dd(y.cosh(), ln),
                    -ln.hi.exp_m1() - mul_exp_dd(cosh_m1, ln),
                    mul_exp_dd(0.5 * (v * y.cosh() - q * y.sinh()), ln),
                ]
            },
        }
    }
}

/// `m * e^e`
fn mul_exp_dd(m: f64, e: Dd) -> f64 {
    mul_exp(m * (1.0 + e.lo), e.hi)
}

/// `(p(x), p'(x))` for the coefficients `coef` of p, from the highest degree down
fn polevl_diff(x: f64, coef: &[f64]) -> (f64, f64) {
    let step = |(p, dp): (f64, f64), c: &f64| (p * x + c, dp * x + p);
    coef.iter().fold((0.0, 0.0), step)
}

/// The CDF, SF and PDF of s > EDGE
///
/// With ζ = 2/3 s^(3/2) and w = (EDGE / s)^(3/2), SF(s) = exp(-a ζ) w^(β/2) p(w - 1/2).
fn right(Dd { hi: s, lo }: Dd, beta: u8) -> [f64; 3] {
    let a = f64::from(beta.min(2));
    let power = 0.5 * f64::from(beta);
    let root = s.sqrt();
    let w = (EDGE / s).powf(1.5);
    let (p, dp) = polevl_diff(w - 0.5, &RIGHT[usize::from(beta / 2)]);
    let slope = a * root * p + 1.5 / s * (power * p + w * dp);
    let exponent = (zeta_dd(s, root) + root * lo) * -a;
    let scale = w.powf(power);
    let sf = mul_exp_dd(scale * p, exponent);
    [1.0 - sf, sf, mul_exp_dd(scale * slope, exponent)]
}

/// The CDF, SF and PDF
fn tracy_widom<const BETA: u8>(x: f64) -> [f64; 3] {
    const { assert!(matches!(BETA, 1 | 2 | 4), "beta must be 1, 2, or 4") };
    let scale = if BETA == 4 { Dd::SQRT_2 } else { Dd::ONE };
    // The CDF underflows below this range, and the SF above it.
    let x = x.clamp(-32.0, 128.0);
    let (s, residual) = two_prod(scale.hi, x);
    let s_dd = dd(s, residual + scale.lo * x);
    let [cdf, sf, pdf] = if s > EDGE {
        right(s_dd, BETA)
    } else if s < -EDGE {
        HastingsMcLeod::left(s_dd).distribution(BETA)
    } else {
        HastingsMcLeod::central(s).distribution(BETA)
    };
    [cdf, sf, scale.hi * pdf]
}

/// Cumulative distribution function of the Tracy-Widom distribution
///
/// # Definition
///
/// $$
/// \begin{aligned}
/// F_1(x) &= \exp\left(-\tfrac{1}{2} \int_x^\infty q(t)\\, dt\right) \sqrt{F_2(x)} \\\\
/// F_2(x) &= \exp\left(-\int_x^\infty (t - x) q(t)^2\\, dt\right) \\\\
/// F_4(x) &= \cosh\left(\tfrac{1}{2} \int_{\sqrt{2} x}^\infty q(t)\\, dt\right)
///     \sqrt{F_2(\sqrt{2} x)}
/// \end{aligned}
/// $$
///
/// where $q\'\'(t) = t q(t) + 2 q(t)^3$ and $q(t) \sim \Ai(t)$ for $t \to \infty$ [^DLMF]. See eqs.
/// (2.10) and (2.32) of Bornemann for $F_1$ and $F_4$ [^Bornemann].
///
/// - Limit law of the centered and scaled largest eigenvalue of the Gaussian orthogonal
///   ($\beta = 1$), unitary ($\beta = 2$), and symplectic ($\beta = 4$) ensembles
/// - `ptw(x, beta = 4)` of the R package RMTstat is $F_4(x / \sqrt{2})$
/// - Values of $\beta$ = `BETA` other than 1, 2, and 4 fail to compile
///
/// # See also
///
/// - [`tracy_widom_sf`]: Survival function
/// - [`tracy_widom_pdf`]: Probability density function
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/32.14>
///
/// [^Bornemann]: Bornemann, [On the numerical evaluation of distributions in random matrix theory:
///     a review](https://arxiv.org/abs/0904.1581)
#[must_use]
pub fn tracy_widom_cdf<const BETA: u8>(x: f64) -> f64 {
    tracy_widom::<BETA>(x)[0]
}

/// Survival function of the Tracy-Widom distribution
///
/// # Definition
///
/// $$ 1 - F_\beta(x) $$
///
/// where $F_\beta$ is [`tracy_widom_cdf`].
///
/// - Limit law of the centered and scaled largest eigenvalue of the Gaussian orthogonal
///   ($\beta = 1$), unitary ($\beta = 2$), and symplectic ($\beta = 4$) ensembles
///
/// # See also
///
/// - [`tracy_widom_cdf`]: Cumulative distribution function
/// - [`tracy_widom_pdf`]: Probability density function
#[must_use]
pub fn tracy_widom_sf<const BETA: u8>(x: f64) -> f64 {
    tracy_widom::<BETA>(x)[1]
}

/// Probability density function of the Tracy-Widom distribution
///
/// # Definition
///
/// $$ F_\beta\'(x) $$
///
/// where $F_\beta$ is [`tracy_widom_cdf`].
///
/// - Limit law of the centered and scaled largest eigenvalue of the Gaussian orthogonal
///   ($\beta = 1$), unitary ($\beta = 2$), and symplectic ($\beta = 4$) ensembles
///
/// # See also
///
/// - [`tracy_widom_cdf`]: Cumulative distribution function
/// - [`tracy_widom_sf`]: Survival function
#[must_use]
pub fn tracy_widom_pdf<const BETA: u8>(x: f64) -> f64 {
    tracy_widom::<BETA>(x)[2]
}
