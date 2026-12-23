//! Epstein zeta function of binary quadratic forms

use core::f64::consts::{PI, TAU};
use core::mem::swap;

use num_bigint::BigInt;
use num_traits::{Euclid, Num};

use super::fixed;
use super::hyp2f1_recur::{exp_rounded_times, ln_dd, ln_gamma_stirling};
use crate::consts::{LN_EPSILON, SQRT_PI};
use crate::utils::mul_exp_dd;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, dd, frexp_f64, ldexp_f64};
use crate::xsf::cephes::{LGAM_STIRLING_MIN, gamma, rgamma};
use crate::{bessel_k, cospi, exprel, riemann_zeta, sinpi};

/// The s from which the lattice sum takes fewer than 200 terms
const LATTICE_SUM_MIN: f64 = 10.0;

/// Taylor coefficients of ln(ξ(1 + 2 v) / ξ(1 - 2 v)) / v in v^2 for |v| < 1/2, with the Riemann ξ
/// function (DLMF 25.4.4), from tools/coeffs/epstein_zeta_table.py
#[rustfmt::skip]
const XI_RATIO: [Dd; 14] = [
    dd(-1.3969677174322343e-24, -3.713661786404952e-42),
    dd(7.148953363954721e-23, 2.841200417162157e-39),
    dd(-3.651368736356639e-21, 2.0797501447640416e-37),
    dd(1.8614893409506466e-19, -8.51500171570268e-36),
    dd(-9.473364759842647e-18, -6.684836914114235e-34),
    dd(4.813560244797215e-16, -2.1236019480612947e-32),
    dd(-2.4428926989202126e-14, 9.898485856392104e-31),
    dd(1.2392563647554152e-12, -6.809341607787835e-29),
    dd(-6.295510147292483e-11, 4.5531053194124194e-27),
    dd(3.216995163085809e-09, 1.4073105603497638e-25),
    dd(-1.6728470490348882e-07, 1.3189904618623539e-23),
    dd(9.15319495376138e-06, -7.870067443014438e-22),
    dd(-0.0005928439010778983, 3.849669717669201e-20),
    dd(0.09238283586448413, 1.7204850862011835e-18),
];

/// Epstein zeta function $Z_Q(s)$ of a binary quadratic form
///
/// # Definition
///
/// $$
/// Z_Q(s) = \sum_{(m,n) \ne (0,0)} \frac{1}{Q(m, n)^s}, \qquad Q(m, n) = a m^2 + b m n + c n^2,
/// $$
///
/// for $s > 1$ and a positive-definite form, i.e. $a > 0$ and $4 a c > b^2$. The sum is over all
/// pairs of integers except $(0, 0)$, and $Z_Q$ extends analytically to all real $s \ne 1$
/// [^Epstein].
///
/// - At the simple pole $s = 1$ the result is $+\infty$.
/// - $Z_Q(0) = -1$, and each negative integer is a zero.
/// - At $s = +\infty$ the result is the limit: $0$, $+\infty$, or the number of pairs with
///   $Q(m, n) = 1$ if that is the minimum.
/// - Returns NaN if the form is not positive definite, if a coefficient is not finite, or if $s$ is
///   NaN or $-\infty$.
///
/// # Notes
///
/// Equivalent forms, i.e. those related by an integer substitution of determinant $\pm 1$, have the
/// same zeta function. For example,
///
/// $$
/// Z_{m^2 + n^2}(s) = 4 \\, \zeta(s) \\, \beta(s), \qquad
/// Z_{m^2 + m n + n^2}(s) = 6 \\, \zeta(s) \\, L(s, \chi_{-3}).
/// $$
///
/// [^Epstein]: Epstein, P. (1903). Zur Theorie allgemeiner Zetafunctionen. *Mathematische Annalen*,
///     56, 615-644. <https://doi.org/10.1007/BF01444309>
///
/// # See also
/// - [`dedekind_zeta`](crate::dedekind_zeta): Dedekind zeta function $\zeta_K(s)$ of a quadratic
///   field
/// - [`riemann_zeta`]: Riemann zeta function $\zeta(s)$
/// - [`dirichlet_beta`](crate::dirichlet_beta): Dirichlet beta function $\beta(s)$
#[must_use]
pub fn epstein_zeta(s: f64, a: f64, b: f64, c: f64) -> f64 {
    match ReducedForm::new(a, b, c) {
        Some(form) if s > f64::NEG_INFINITY => form.zeta(s),
        _ => f64::NAN,
    }
}

/// An equivalent form with |b| <= a <= c
struct ReducedForm {
    ln_a: Dd,
    /// The logarithm of y = sqrt(4 a c - b^2) / (2 a) >= sqrt(3) / 2
    ln_y: Dd,
    /// 1 - |b| / a
    gap_b: f64,
    /// c / a - 1
    gap_c: f64,
}

impl ReducedForm {
    /// `None` if the form is not positive definite
    fn new(a: f64, b: f64, c: f64) -> Option<Self> {
        /// Coefficients below 2^61 have 4 a c below 2^124, which fits in i128.
        const SMALL_BITS: i32 = 61;

        let max = a.max(b.abs()).max(c);
        if !(a > 0.0 && c > 0.0 && b.is_finite() && max.is_finite()) {
            return None;
        }
        // Integer coefficients times 2^-shift
        let shift = SMALL_BITS - frexp_f64(max).1;
        let small = [a, b, c].map(|x| {
            let n = ldexp_f64(x, shift).trunc();
            (ldexp_f64(n, -shift) == x).then_some(n as i128)
        });
        if let [Some(a), Some(b), Some(c)] = small {
            let split = |n: &i128| Some((dd(*n as f64, (n - *n as f64 as i128) as f64), 0));
            return Self::reduce(a, b, c, shift, split);
        }
        let ((a, b, i), (c, _, j)) = (fixed::pair(a, b), fixed::pair(c, 0.0));
        let shift = i.max(j);
        let split = |n: &BigInt| {
            let bits = i32::try_from(n.bits()).ok()?;
            Some((fixed::to_dd(n, bits)?, bits))
        };
        Self::reduce(a << (shift - i), b << (shift - i), c << (shift - j), shift, split)
    }

    /// Reduce the form with integer coefficients times 2^-shift, where `split` gives (m, e) for an
    /// integer m 2^e.
    fn reduce<T: Clone + Euclid + From<i32> + Num + PartialOrd>(
        mut a: T,
        mut b: T,
        mut c: T,
        shift: i32,
        split: impl Fn(&T) -> Option<(Dd, i32)>,
    ) -> Option<Self> {
        let double = |x: &T| x.clone() + x.clone();
        let four_ac = double(&a) * double(&c);
        let b_sq = b.clone() * b.clone();
        if four_ac <= b_sq {
            return None;
        }
        let (disc, disc_exp) = split(&(four_ac - b_sq))?;
        // Gauss reduction. A ratio of coefficients is one of 53-bit integers times a power of two,
        // so there are at most about 80 steps, as in Euclid's algorithm.
        loop {
            let k = (a.clone() + b.clone()).div_euclid(&double(&a));
            let ka = k.clone() * a.clone();
            c = c + k * (ka.clone() - b.clone());
            b = b - double(&ka);
            if a <= c {
                break;
            }
            swap(&mut a, &mut c);
        }
        let (scale, exp) = split(&a)?;
        let gap = |x: T| split(&x).map(|(m, e)| (m / scale).ldexp(e - exp).hi);
        let ln_y_sq = ln_dd(disc / (scale * scale)) + Dd::LN_2 * f64::from(disc_exp - 2 * exp - 2);
        let (left, right) = (a.clone() + b.clone(), a.clone() - b);
        Some(Self {
            ln_a: ln_dd(scale.ldexp(exp - shift)),
            ln_y: 0.5 * ln_y_sq,
            gap_b: gap(if left < right { left } else { right })?,
            gap_c: gap(c - a)?,
        })
    }

    fn zeta(&self, s: f64) -> f64 {
        if s == 0.0 {
            return -1.0;
        } else if s == 1.0 {
            return f64::INFINITY;
        }
        // At larger s the result is that at infinity, unless ln(a) underflows.
        let s = s.min(1e300);
        if s >= -0.5 {
            let (m, log) = self.scaled(s);
            return exp_rounded_times(log - self.ln_a * s, m.into());
        }
        let sin = sinpi(s);
        if sin == 0.0 {
            return 0.0;
        }
        // The functional equation, with 1 / Γ(s) = Γ(1 - s) sin(π s) / π
        let t = Dd::ONE - s;
        let (gamma_sq, ln_gamma) = if t.hi < LGAM_STIRLING_MIN {
            (gamma(t.hi).powi(2), Dd::ZERO)
        } else {
            (1.0, ln_gamma_stirling(t))
        };
        let (m, log) = self.scaled(t.hi);
        let log = log - self.ln_a * s + 2.0 * ln_gamma + (t - s) * (self.ln_y - Dd::LN_PI);
        exp_rounded_times(log, (sin / PI * gamma_sq * m).into())
    }

    /// a^s Z(s) for s >= -1/2, as m exp(log)
    fn scaled(&self, s: f64) -> (f64, Dd) {
        if s >= LATTICE_SUM_MIN {
            (self.lattice_sum(s), Dd::ZERO)
        } else {
            self.chowla_selberg(s)
        }
    }

    /// The sum over |m|, |n| <= N, where (Q / a)^-s = (1 + q)^-s
    fn lattice_sum(&self, s: f64) -> f64 {
        // As Q / a >= 3/4 max(m, n)^2, the other terms are less than ε times the sum.
        let size = (4.0 / 3.0 * f64::EPSILON.powf(-1.0 / (s - 1.0)))
            .sqrt()
            .ceil() as i32;
        let term = |m: i32, n: i32| {
            // A sum without cancellation for m n > 0, where b < 0
            let gaps = f64::from(m) * self.gap_b + f64::from(n) * self.gap_c;
            let q = f64::from(m * (m - n) + n * n - 1) + f64::from(n) * gaps;
            (-s * q.ln_1p()).exp()
        };
        let row = |n| (-size..=size).map(|m| term(m, n)).sum::<f64>();
        2.0 * (riemann_zeta(2.0 * s) + (1..=size).rev().map(row).sum::<f64>())
    }

    /// The formula of Chowla and Selberg: the terms of n = 0, the mean over m of the others, and
    /// the Fourier series in the real part of the root of the form
    fn chowla_selberg(&self, s: f64) -> (f64, Dd) {
        // The mean relative to the terms of n = 0
        let power = (Dd::ONE - 2.0 * s) * self.ln_y;
        let log = if power > 0.0 { power } else { Dd::ZERO };
        let fourier = mul_exp_dd(self.fourier_series(s), -log);
        (self.leading_terms(s, power - log, -log) + fourier, log)
    }

    /// 2 ζ(2 s) exp(log) + 2 √π Γ(s - 1/2) ζ(2 s - 1) / Γ(s) exp(log_mean)
    fn leading_terms(&self, s: f64, log_mean: Dd, log: Dd) -> f64 {
        let v = s - 0.5;
        let gamma_zeta = if s < 0.25 {
            // The functional equation of ζ, as 2 s - 1 is inexact
            v * PI.powf(2.0 * v) * gamma(1.0 - s) * riemann_zeta(2.0 - 2.0 * s)
        } else {
            SQRT_PI * gamma(1.0 + v) * riemann_zeta(2.0 * v)
        };
        // The coefficient of the mean, times v
        let mean = 2.0 * rgamma(s) * gamma_zeta;
        // The poles at s = 1/2 cancel, and so do the terms at any other zero between 0 and 1.
        if 0.0 < s && s < 1.0 {
            let slope = self.ln_ratio_slope(s, v);
            let ln_ratio = (slope * v).hi;
            if ln_ratio.abs() < 1.0 {
                return -mean * mul_exp_dd(slope.hi * exprel(ln_ratio), log_mean);
            }
        }
        2.0 * mul_exp_dd(riemann_zeta(2.0 * s), log) + mul_exp_dd(mean / v, log_mean)
    }

    /// ln(-r) / v for the ratio r of the two leading terms, with v = s - 1/2 and 0 < s < 1
    fn ln_ratio_slope(&self, s: f64, v: f64) -> Dd {
        let v_sq = Dd::new(v) * v;
        let xi = XI_RATIO.iter().fold(Dd::ZERO, |sum, &c| sum * v_sq + c);
        let odds = if v == 0.0 {
            Dd::new(4.0)
        } else {
            ln_dd(s / (Dd::ONE - s)) / v
        };
        2.0 * self.ln_y + xi - odds
    }

    fn fourier_series(&self, s: f64) -> f64 {
        /// The last term is about exp(-DECAY).
        const DECAY: f64 = -1.5 * LN_EPSILON;

        let v = s - 0.5;
        let y = self.ln_y.exp().hi.min(f64::MAX);
        let term = |n: i32| {
            let x = f64::from(n);
            // n^v times the sum of d^(-2 v)
            let divisors = (1..=n).filter(|d| n % d == 0);
            let sum: f64 = divisors.map(|d| (x / f64::from(d * d)).powf(v)).sum();
            sum * bessel_k(v, TAU * y * x) * cospi(x * (1.0 - self.gap_b))
        };
        let terms = (DECAY / (TAU * y)).ceil() as i32;
        let sum: f64 = (1..=terms).rev().map(term).sum();
        8.0 * PI.powf(s) * rgamma(s) * sum * y.powf(-v)
    }
}
