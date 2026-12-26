//! Expansion of the distribution of T = U/(mnN) - (4mn - 1)/(6N), with N = m + n, in powers of 1/N.

use core::array;
use core::f64::consts::{LN_2, PI};
use core::ops::Add;

use super::super::rank_distribution::SUBNORMAL_SHIFT;
use crate::consts::UNIT_ROUNDOFF;
use crate::utils::mul_exp;
use crate::xsf::c64::{C64, c64};

/// Angle between the asymptotes of the contour and the imaginary axis.
const ANGLE: f64 = PI / 5.0;
/// Largest number of nodes. The integrand is negligible before.
const NODES: u32 = 64;

/// A common denominator and the numerators of the coefficients of L_j for j = 1, 2, ... in
///
/// log E[exp(-sT)] = log(ω / sinh(ω)) / 2 + sum_j L_j / N^j, ω = sqrt(2s),
///
/// in powers of N^2 / (mn) - 1, then of ω tanh(ω/2), then of ω coth(ω/2), all from the constant
/// term up. They follow from the cumulants of T, which are polynomials in 1/N.
#[rustfmt::skip]
const LOG_TERMS: [(f64, &[&[&[f64]]]); 3] = [
    (1_152.0, &[
        &[&[], &[-96., -48.]],
        &[&[96., -30., -9.], &[2., 10.], &[-9.]],
    ]),
    (1_658_880.0, &[
        &[&[], &[], &[4_608.]],
        &[&[], &[0., 2_880., -1_440.], &[-7_104., -2_880.], &[4_320.]],
        &[&[0., 0., -2_610., 225., 540.], &[0., 540., 15., -540.], &[-754., 495.],
          &[-1_215., -540.], &[540.]],
    ]),
    (100_329_062_400.0, &[
        &[&[836_075_520., 0., 0., -75_932_640., -14_288_400.], &[0., 0., 78_109_920., 17_962_560.],
          &[0., -70_525_728., 28_649_376.], &[78_896_160., 17_962_560.], &[-14_288_400.]],
        &[&[836_075_520., 0., 0., -75_932_640., -14_288_400.], &[0., 0., 78_109_920., 17_962_560.],
          &[0., -56_010_528., 21_391_776.], &[92_305_440., 55_702_080.], &[-44_770_320.]],
        &[&[], &[0., 0., -6_350_400., -2_268_000., 2_721_600.],
          &[0., 12_096_000., 151_200., -4_536_000.], &[-30_306_240., -68_009_760., -6_350_400.],
          &[70_126_560., 29_937_600.], &[-21_772_800.]],
        &[&[-278_691_840., 0., 0., 6_477_030., 17_751_825., 3_827_250., -2_806_650.],
          &[0., 0., -14_888_790., -18_329_220., -5_131_350., 4_706_100.],
          &[0., -630_294., 1_718_598., 1_908_900., -1_729_350.],
          &[-7_848_410., -608_580., 2_513_700., -340_200.],
          &[-2_236_815., -14_203_350., -1_729_350.], &[11_084_850., 4_706_100.], &[-2_806_650.]],
    ]),
];

/// P(T <= t) and P(T > t) for p = mn and pool = m + n, with t halfway between two atoms at a
/// distance of `step`.
pub(super) fn tails(p: f64, pool: f64, t: f64, step: f64) -> (f64, f64) {
    let contour = Contour::new(t);
    let tail = if contour.log_scale < -((SUBNORMAL_SHIFT + 1) as f64) * LN_2 {
        0.0
    } else {
        let [x, a, b, c] = contour.integrate(p, pool, step);
        let sum = if contour.upper {
            // Sum the series of the logarithm, as the terms do not decrease in the far tail.
            let (a, b, c) = (a / x, b / x, c / x);
            -x * (a + b + c - a * (0.5 * a + b) + a * a * a / 3.0).exp()
        } else {
            x + a + b + c
        };
        mul_exp(sum, contour.log_scale).clamp(0.0, 1.0)
    };
    if contour.upper {
        (1.0 - tail, tail)
    } else {
        (tail, 1.0 - tail)
    }
}

/// Talbot's contour s = focus + scale (1 - sin(ANGLE - iu)) for the inverse Laplace transform.
///
/// It passes to the right of the pole at 0 for P(T <= t). For -P(T > t), it passes between the pole
/// and the branch point at -π^2/2.
struct Contour {
    t: f64,
    upper: bool,
    focus: f64,
    scale: f64,
    /// Exponent of the integrand on the real axis.
    log_scale: f64,
    /// Distance between the nodes in u.
    spacing: f64,
}

impl Contour {
    fn new(t: f64) -> Self {
        // The mean of the limiting distribution.
        let upper = t > 1.0 / 6.0;
        // With ω = sqrt(2s), the limit of the integrand is about exp(ω^2 t/2 - ω/2) ω^(-3/2).
        let w = (1.0 + (1.0 + 24.0 * t).sqrt()) / (4.0 * t);
        let branch = -0.5 * PI * PI;
        let (focus, dist, decay) = if upper {
            // At a distance d from the branch point, the terms are about d^(-q) exp(dt) for q from
            // 1/2 to 13/2. Take the saddle point d = q/t for the middle q, below half the distance
            // to the pole.
            (branch, 1.0 / (t / 3.5 - 2.0 / branch), 0.0)
        } else {
            (0.0, 0.5 * w * w, 0.5 * w)
        };
        Self {
            t,
            upper,
            focus,
            scale: dist / (1.0 - ANGLE.sin()),
            log_scale: (focus + dist) * t - decay,
            // The error is about exp(-2π ANGLE / spacing), or exp(-4 (π / spacing)^2 / ω) for large
            // ω, where the integrand is about exp(-ω u^2/4).
            spacing: 0.1_f64.min(1.0 / w.sqrt()),
        }
    }

    /// The terms of the tail, divided by the exponential of `log_scale`.
    fn integrate(&self, p: f64, pool: f64, step: f64) -> [f64; 4] {
        let logs = log_terms(pool * pool / p - 1.0);
        let mut sums = [0.0; 4];
        for j in 0..NODES {
            let terms = self.integrand(&logs, pool, step, self.spacing * (f64::from(j) + 0.5));
            sums = array::from_fn(|i| sums[i] + terms[i]);
            if terms
                .iter()
                .all(|x| x.abs() <= 0.1 * UNIT_ROUNDOFF * sums[0].abs())
            {
                break;
            }
        }
        sums.map(|sum| sum * self.scale * self.spacing / PI)
    }

    /// The terms of E[exp(-sT)] exp(st) step / (2 sinh(s step/2)) at one node.
    fn integrand(&self, logs: &LogTerms, pool: f64, step: f64, u: f64) -> [f64; 4] {
        let turn = c64(ANGLE, -u);
        let s = self.focus + self.scale * (1.0 - turn.sin());
        let w = (2.0 * s).sqrt();
        let decay = (-w).exp();
        let tanh = (1.0 - decay) / (1.0 + decay);
        // The limit of E[exp(-sT)] is sqrt(ω / sinh(ω)).
        let limit = (2.0 * w / (1.0 - decay * decay)).sqrt();
        let exp = (s * self.t - 0.5 * w - self.log_scale).exp();
        let pole = 0.5 * step / (0.5 * step * s).sinh();
        let value = limit * exp * pole * turn.cos();

        let (x, y) = (w * tanh, w / tanh);
        let [a, b, c] = array::from_fn(|j| {
            let size = 2 * j + 3;
            let row = |i: usize| horner(logs[j][i][..size - i].iter().copied(), y);
            horner((0..size).map(row), x)
        });
        // Expand the exponential of a/N + b/N^2 + c/N^3.
        let terms = [C64::ONE, a, b + 0.5 * a * a, c + a * b + a * a * a / 6.0];
        let terms = terms.map(|x| (value * x).re);
        [terms[0], terms[1] / pool, terms[2] / pool.powi(2), terms[3] / pool.powi(3)]
    }
}

/// The coefficients of L_j by the powers of ω tanh(ω/2) and ω coth(ω/2), with a degree of 2j.
type LogTerms = [[[f64; 7]; 7]; 3];

/// Evaluate the polynomials in `ratio` = N^2 / (mn) - 1.
fn log_terms(ratio: f64) -> LogTerms {
    LOG_TERMS.map(|(denominator, layers)| {
        let mut sums = [[0.0; 7]; 7];
        for (k, layer) in (0..).zip(layers) {
            let scale = ratio.powi(k) / denominator;
            for (sums, row) in sums.iter_mut().zip(*layer) {
                for (sum, c) in sums.iter_mut().zip(*row) {
                    *sum += scale * c;
                }
            }
        }
        sums
    })
}

/// Evaluate a polynomial with the coefficients from the constant term up.
fn horner<T>(coeffs: impl DoubleEndedIterator<Item = T>, x: C64) -> C64
where
    C64: Add<T, Output = C64>,
{
    coeffs.rev().fold(C64::ZERO, |sum, c| sum * x + c)
}
