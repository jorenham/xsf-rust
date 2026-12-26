use core::f64::consts::{LN_2, PI, TAU};
use core::ops::{Add, Div, Mul};
use core::{array, iter};

use std::sync::LazyLock;

use num_bigint::BigUint;
use num_traits::{Euclid, ToPrimitive};

use crate::consts::{MIN_SUBNORMAL_EXP, SQRT_FRAC_2_PI, UNIT_ROUNDOFF};
use crate::ndtr;
use crate::utils::mul_exp_dd;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::ZETA;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, ldexp_f64};
use crate::xsf::cexpm1;

/// Cap the number of coefficient slots weighted by integer word count.
pub(super) const EXACT_WORK_LIMIT: u64 = 600_000;

/// Binary shift of the least positive f64 subnormal.
pub(super) const SUBNORMAL_SHIFT: u64 = MIN_SUBNORMAL_EXP.unsigned_abs() as u64;

/// Bound the bit count for choosing m ranks from a pool of size s.
pub(super) fn binomial_bit_bound(s: u64, m: u64) -> u64 {
    // C(s,m) <= min(2^s, (e*s/m)^m) by the factorial bound in DLMF 5.6.1.
    s.min(m * u64::from((s / m).ilog2() + 3))
}

/// Normalize fixed-width counts, using native division when both integers fit in f64 exactly.
pub(super) fn exact_ratio(num: u128, denom: u128) -> f64 {
    if denom <= 1 << f64::MANTISSA_DIGITS {
        num as f64 / denom as f64
    } else {
        rounded_div(num.into(), &denom.into())
    }
}

/// Round num/denom to nearest, ties to even, including subnormal results.
pub(super) fn rounded_div(num: BigUint, denom: &BigUint) -> f64 {
    let diff = denom.bits() - num.bits();
    if diff > SUBNORMAL_SHIFT + 1 {
        return 0.0;
    }

    let below = (&num << diff) < *denom;
    let shift =
        (diff + u64::from(f64::MANTISSA_DIGITS - 1) + u64::from(below)).min(SUBNORMAL_SHIFT);
    let (quot, rem) = (num << shift).div_rem_euclid(denom);
    let mut quot = quot.to_u64().unwrap();
    let twice_rem = rem << 1u32;
    if twice_rem > *denom || (twice_rem == *denom && quot % 2 == 1) {
        quot += 1;
    }
    ldexp_f64(quot as f64, -(shift as i32))
}

/// Fewest nodes, including the setup, for the integral in `RankDistribution::lower_tail`.
const MIN_NODES: f64 = 20.0;

/// The number of nodes that take about as long as counting through k for `len` factors.
fn count_cost(len: u64, k: u64) -> f64 {
    // A node costs 16 counts for each factor, and 16 factors more.
    k as f64 / 16.0 * len as f64 / (len + 16) as f64
}

/// Whether to count through k for `len` factors without trying the integral.
pub(super) fn count_directly(len: u64, k: u64) -> bool {
    count_cost(len, k) <= MIN_NODES
}

/// Whether exp(-d^2 / (2 var)) rounds to zero.
pub(super) fn below_subnormal(d: f64, var: f64) -> bool {
    d * d / (2.0 * var) > (SUBNORMAL_SHIFT + 1) as f64 * LN_2
}

/// A real or complex number.
trait Scalar:
    Copy
    + From<f64>
    + Add<Output = Self>
    + Mul<Output = Self>
    + Mul<f64, Output = Self>
    + Div<Output = Self>
{
}
impl Scalar for f64 {}
impl Scalar for C64 {}

/// Terms in the power series of log M.
const SERIES_TERMS: usize = 28;

/// The symmetric distribution on 0, ..., degree whose probability generating function is
/// proportional to the product of (1 - q^a) / (1 - q^b) over a = offset + i and b = `den(i)`, for i
/// from 1 to len.
///
/// M(w) = E[exp(w (X - mean))] is its centered moment generating function.
pub(super) struct RankDistribution {
    pub(super) offset: u64,
    pub(super) len: u64,
    pub(super) den: fn(u64) -> u64,
    pub(super) degree: u64,
    pub(super) var: f64,
    /// Upper bound on a.
    pub(super) width: f64,
}

impl RankDistribution {
    /// P(X <= k) for k below the mean, or `None` if counting takes less work.
    ///
    /// `odd_sums` has the sums of (y / width)^(2j+1) for j = 1, 2, ... over signed numbers y such
    /// that the sum of cosh(a u) - cosh(b u) is that of sinh(y u) / (2 sinh(u/2)).
    pub(super) fn lower_tail(
        self,
        k: u64,
        odd_sums: impl Iterator<Item = f64> + Clone,
    ) -> Option<f64> {
        let d = (self.degree - 2 * k - 1) as f64 / 2.0;
        let even_sums = even_sums(self.width, odd_sums);
        self.edgeworth_tail(d, even_sums.clone()).or_else(|| {
            // log M(w) has the coefficients of log(sinhc(w/2)) times these sums.
            let mut coeffs: Vec<_> = iter::once(0.0)
                .chain(even_sums)
                .zip(LOG_SINHC.iter())
                .map(|(sum, c)| sum * c)
                .collect();
            coeffs.reverse();
            // The integrand falls monotonically if all b are 1, so that a few nodes are enough.
            let monotone = (self.den)(self.len) == 1;
            let limit = if monotone {
                u64::MAX
            } else {
                count_cost(self.len, k) as u64
            };
            let (scale, cutoff) = (self.width / TAU, k as f64 + 0.5);
            Contour {
                dist: self,
                scale,
                coeffs,
                cutoff,
                d,
                limit,
            }
            .lower_tail()
        })
    }

    /// Edgeworth expansion of the tail at d below the mean, `None` if it does not converge.
    fn edgeworth_tail(&self, d: f64, even_sums: impl Iterator<Item = f64>) -> Option<f64> {
        // The integrand M(w) exp(-w*d) / (2 sinh(w/2)) has the pole 1/w of a continuous
        // distribution with M(w) / sinhc(w/2). Expand that in powers of w^2 * var.
        let var = self.var - 1.0 / 12.0;
        let z = d / var.sqrt();
        let density = 0.5 * SQRT_FRAC_2_PI * (-0.5 * z * z).exp();
        let tail = ndtr(-z);
        // Cramer's bound sqrt(n!) exp(z^2/4) on the Hermite polynomials (DLMF 18.14.9).
        let target = (UNIT_ROUNDOFF * tail).powi(2) / (0.5 * SQRT_FRAC_2_PI * density);

        let unit = 1.0 / (TAU * TAU * var);
        let ratio = unit * self.width * self.width;
        let (mut unit_power, mut power) = (unit, ratio);
        let log_sinhc = &*LOG_SINHC;
        let mut logs = [0.0; SERIES_TERMS];
        let mut terms = [0.0; SERIES_TERMS];
        terms[0] = 1.0;
        let (mut hermite, mut factorial) = ([z, 1.0], 1.0);
        let mut sum = 0.0;
        for (j, sum_2j) in (2..SERIES_TERMS).zip(even_sums.skip(1)) {
            let n = (2 * j - 1) as f64;
            let even = z * hermite[0] - (n - 2.0) * hermite[1];
            hermite = [z * even - (n - 1.0) * hermite[0], even];
            factorial *= n * (n - 1.0);

            power *= ratio;
            unit_power *= unit;
            logs[j] = j as f64 * log_sinhc[j] * (sum_2j * power - unit_power);
            terms[j] = (2..=j).map(|i| logs[i] * terms[j - i]).sum::<f64>() / j as f64;
            sum += terms[j] * hermite[0];
            if terms[j] * terms[j] * factorial <= target {
                return Some(tail + density * sum);
            }
        }
        None
    }

    /// The numbers (1 - q^a) / (1 - q) and (1 - q^b) / (1 - q) for each i, after q - 1.
    fn factors<T: Scalar>(&self, log_q: T, expm1: fn(T) -> T) -> (T, impl Iterator<Item = (T, T)>) {
        let diff = expm1(log_q);
        let first = expm1(log_q * self.offset as f64) / diff;
        let power = T::from(1.0) + diff * first;
        let sums = power_sums(diff, self.len);
        let den = self.den;
        let factors =
            (1..=self.len).map(move |i| (first + power * sums[i as usize], sums[den(i) as usize]));
        (diff, factors)
    }
}

/// Cauchy's integral of M(w) exp(-w*d) / (2 sinh(w/2)) for P(X <= k).
struct Contour {
    dist: RankDistribution,
    scale: f64,
    /// Coefficients of log M(w) in powers of (scale * w)^2, from the highest down.
    coeffs: Vec<f64>,
    /// k + 1/2 and its distance to the mean.
    cutoff: f64,
    d: f64,
    /// Number of nodes at which to give up.
    limit: u64,
}

impl Contour {
    /// Trapezoidal rule on a vertical line, `None` if counting takes less work.
    fn lower_tail(&self) -> Option<f64> {
        let (t, (log_peak, slope, curvature)) = self.minimum();
        if log_peak.hi < -((SUBNORMAL_SHIFT + 1) as f64) * LN_2 {
            return Some(0.0);
        }

        // 2H nodes add the aliases P(X <= k + 2Hl) exp(-2Htl) with sign (-1)^l. Bound them by
        // Chernoff's inequality at t -+ shift. As (log M)'' decreases, use its value at t above t.
        let log_eps = -UNIT_ROUNDOFF.ln();
        let shift = (2.0 * log_eps / curvature).sqrt();
        let below = t - shift;
        let gain = self.log_integrand(below.abs(), below.signum() * self.d).0 - log_peak;
        let upper = (log_eps + gain.hi) / shift;
        let lower = (shift * curvature + slope).min(self.cutoff + 0.5);
        let half = (upper.max(lower) / 2.0).ceil();
        // For t < shift, Chernoff's inequality holds for 1 - P(X <= k + 2Hl). Add the rest.
        let rest = if below < 0.0 {
            1.0 / ((2.0 * half * t).exp() + 1.0)
        } else {
            0.0
        };

        let sum = match self.series(t.hypot(shift)) {
            Some(coeffs) => line_sum(t, half as u64, self.limit, self.series_ratio(coeffs, t)),
            None => line_sum(t, half as u64, self.limit, self.product_ratio(t)?),
        }?;
        Some(mul_exp_dd(sum / (2.0 * half * (t / 2.0).sinh()), log_peak) + rest)
    }

    /// Approximate minimum of the integrand at w = t > 0, with `log_integrand` there.
    fn minimum(&self) -> (f64, (Dd, f64, f64)) {
        // The mean of the distribution tilted by exp(-t*X), plus coth(t/2)/2 - 1/2, is k there. In
        // logarithms it is nearly linear or concave in t, which suits Newton's method. Half the
        // width of the minimum is close enough.
        let k = self.cutoff - 0.5;
        let sd = self.dist.var.sqrt();
        let z = self.d / sd;
        let mut t = (z + z.hypot(2.0)) / (2.0 * sd);
        loop {
            let (value, slope, curvature) = self.log_integrand(t, self.d);
            let excess = 0.5 / (t / 2.0).tanh() - slope;
            let precision = curvature + 0.25 / (t / 2.0).sinh().powi(2);
            if excess * excess <= 0.25 * precision {
                return (t, (value, slope, curvature));
            }
            let mean = k + excess;
            t *= (mean / k).powf(mean / (t * precision));
        }
    }

    /// The coefficients of log M(w) needed for |w| <= radius, `None` if there are too few.
    fn series(&self, radius: f64) -> Option<&[f64]> {
        let log_ratio = 2.0 * (radius * self.scale).ln();
        let terms = (UNIT_ROUNDOFF / self.dist.len as f64).ln() / log_ratio;
        (terms >= 0.0 && terms <= SERIES_TERMS as f64)
            .then(|| &self.coeffs[SERIES_TERMS - terms.ceil() as usize..])
    }

    /// Log(M(t) exp(-t*d)) and its first two derivatives for t > 0.
    fn log_integrand(&self, t: f64, d: f64) -> (Dd, f64, f64) {
        if let Some(coeffs) = self.series(t) {
            let v = self.scale * t;
            let x = v * v;
            let (f, df, half_ddf) = coeffs
                .iter()
                .fold((0.0, 0.0, 0.0), |(f, df, ddf), c| (f * x + c, df * x + f, ddf * x + df));
            let curvature = self.scale * self.scale * (2.0 * df + 8.0 * x * half_ddf);
            return (Dd::new(t) * -d + f, 2.0 * v * self.scale * df - d, curvature);
        }

        let cutoff = self.dist.degree as f64 / 2.0 - d;
        let (diff, factors) = self.dist.factors(-t, f64::exp_m1);
        // a |q|^a / (1 - |q|^a) and its derivative
        let mean = |a: f64, num: f64| {
            let x = -diff * num;
            let mean = a * (-t * a).exp() / x;
            (mean, -mean * a / x)
        };
        let start = (Dd::new(t) * cutoff, cutoff, 0.0);
        (1..)
            .zip(factors)
            .fold(start, |(f, df, ddf), (i, (num, den))| {
                let (a, b) = ((self.dist.offset + i) as f64, (self.dist.den)(i) as f64);
                let ((da, dda), (db, ddb)) = (mean(a, num), mean(b, den));
                (f + (num * b / (den * a)).ln(), df + (da - db), ddf + (dda - ddb))
            })
    }

    /// The ratio for `line_sum` from the power series.
    fn series_ratio(&self, coeffs: &[f64], t: f64) -> impl Fn(f64) -> (C64, f64) {
        let log_mgf = |w: C64| {
            let v = w * self.scale;
            (v * v).evalpoly(coeffs)
        };
        let peak = log_mgf(t.into());
        move |theta| {
            let ratio = (log_mgf(c64(t, theta)) - peak - C64::I * (theta * self.d)).exp();
            (ratio, ratio.norm())
        }
    }

    /// The ratio for `line_sum` from the product, `None` if it grows again near θ = π.
    fn product_ratio(&self, t: f64) -> Option<impl Fn(f64) -> (C64, f64)> {
        // Normalize the factors at θ = 0, and bound |1 - q^a| by 1 + |q|^a.
        let (diff, factors) = self.dist.factors(-t, f64::exp_m1);
        let norms: Vec<_> = factors
            .map(|(num, den)| (den / num, 2.0 + diff * num))
            .collect();
        let ratio = move |theta: f64| {
            let (diff, factors) = self.dist.factors(c64(-t, -theta), cexpm1);
            let unit = 1.0 / diff.norm_sqr();
            let mut ratio = C64::cis(theta * self.cutoff);
            let mut bound = 1.0;
            for (a, ((num, den), (norm, top))) in (self.dist.offset + 1..).zip(factors.zip(&norms))
            {
                let scale = norm / den.norm_sqr();
                ratio *= num * den.conj() * scale;
                let rising = a as f64 * theta < PI;
                bound *= norm
                    * scale
                    * if rising {
                        num.norm_sqr()
                    } else {
                        unit * top * top
                    };
            }
            (ratio, bound.sqrt())
        };
        // Past θ = π / b, |1 - q^b| can decrease. The highest peak there is at q = -|q|, where half
        // of these factors are small.
        let widest = (self.dist.den)(self.dist.len) as f64;
        if widest > 1.0 && ratio(PI).0.norm() * (t / 2.0).tanh() > UNIT_ROUNDOFF {
            return None;
        }
        Some(move |theta| {
            let (ratio, bound) = ratio(theta);
            (
                ratio,
                if widest * theta < PI {
                    bound
                } else {
                    ratio.norm()
                },
            )
        })
    }
}

/// Coefficients of log(sinhc(w/2)) in powers of (w/2π)^2 (DLMF 4.36.1 and 25.2.1).
static LOG_SINHC: LazyLock<[f64; SERIES_TERMS]> = LazyLock::new(|| {
    array::from_fn(|j| match j {
        0 => 0.0,
        _ => (if j % 2 == 1 { 1.0 } else { -1.0 }) * ZETA[2 * j - 2] / j as f64,
    })
});

/// Sums of (a / width)^(2j) - (b / width)^(2j) over the factors for j = 1, 2, ..., given the
/// `odd_sums` for `RankDistribution::lower_tail`.
fn even_sums(
    width: f64,
    odd_sums: impl Iterator<Item = f64> + Clone,
) -> impl Iterator<Item = f64> + Clone {
    // Divide the power series by sinhc(u/2). The next term has a relative size of width^-8.
    let h = 0.25 / (width * width);
    (1..)
        .zip(odd_sums)
        .scan([0.0; 3], move |sums, (j, odd_sum)| {
            let k = f64::from(2 * j);
            let [a, b, c] = sums.map(|sum| sum * h * k * (k - 1.0));
            let rest = a * (1.0 / 6.0) + b * (1.0 / 120.0) + c * (1.0 / 5040.0);
            let sum = width * odd_sum / (k + 1.0) - rest;
            *sums = [sum, a, b];
            Some(sum)
        })
}

/// The sums 1 + q + ... + q^(i-1) for i = 0, ..., len, where diff = q - 1.
fn power_sums<T: Scalar>(diff: T, len: u64) -> Vec<T> {
    let mut sums = vec![T::from(0.0), T::from(1.0)];
    for i in 2..=len as usize {
        // Halving i keeps the rounding errors from adding up.
        let (x, y) = (sums[i / 2], sums[i - i / 2]);
        sums.push(x + y + diff * x * y);
    }
    sums
}

/// Sum the real parts of ratio(θ) sinh(t/2) / sinh((t + iθ)/2) over θ = (j + 1/2) π / nodes until
/// they are negligible, or return `None` after `limit` nodes. `ratio` also returns a bound on its
/// modulus from θ to π.
fn line_sum(t: f64, nodes: u64, limit: u64, ratio: impl Fn(f64) -> (C64, f64)) -> Option<f64> {
    let coth = 1.0 / (t / 2.0).tanh();
    let mut sum = 0.0;
    for j in 0..nodes.min(limit) {
        let theta = (j as f64 + 0.5) * (PI / nodes as f64);
        let (sin, cos) = (theta / 2.0).sin_cos();
        let pole = 1.0 / c64(cos, coth * sin);
        let (value, bound) = ratio(theta);
        sum += (value * pole).re;
        // The bound falls at least like 1/θ^2, and the remaining terms add up to that.
        if bound * pole.norm() * (j + 1) as f64 <= UNIT_ROUNDOFF {
            return Some(sum);
        }
    }
    (nodes <= limit).then_some(sum)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rounded_div_subnormal_ties_to_even() {
        let mid = 1u64 << f64::MANTISSA_DIGITS;
        let normal = f64::MIN_POSITIVE.to_bits();
        for (num, shift, bits) in
            [(1, 1, 0), (3, 2, 1), (mid - 1, 1, normal), (2 * mid - 3, 2, normal - 1)]
        {
            let denom = BigUint::from(1u8) << (SUBNORMAL_SHIFT + shift);
            assert_eq!(rounded_div(num.into(), &denom).to_bits(), bits);
        }
    }
}
