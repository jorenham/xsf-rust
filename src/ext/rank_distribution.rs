use core::array;
use core::f64::consts::{LN_2, PI, TAU};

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

/// Whether exp(-d^2 / (2 var)) rounds to zero.
pub(super) fn below_subnormal(d: f64, var: f64) -> bool {
    d * d / (2.0 * var) > (SUBNORMAL_SHIFT + 1) as f64 * LN_2
}

/// Terms in the power series of log M. At 3/4 of its radius of convergence, the rest is about
/// (3/4)^128 = 2^-53.
const SERIES_TERMS: usize = 64;

/// The symmetric distribution on 0, 1, ... whose probability generating function is proportional to
/// the product of (1 - q^a) / (1 - q^b) over a = offset + i and b = `den(i)`, for i from 1 to len.
///
/// M(w) = E[exp(w (X - mean))] is its centered moment generating function.
pub(super) struct RankDistribution {
    pub(super) offset: u64,
    pub(super) len: u64,
    pub(super) den: fn(u64) -> u64,
    pub(super) var: f64,
    /// Cutoff below the mean.
    pub(super) k: u64,
    /// Distance from k + 1/2 to the mean.
    pub(super) d: f64,
}

impl RankDistribution {
    /// P(X <= k), or `None` if a second peak of the integrand requires counting.
    ///
    /// `odd_sums` has the sums of (y / width)^(2j+1) for j = 1, 2, ... over signed numbers y such
    /// that the sum of cosh(a u) - cosh(b u) is that of sinh(y u) / (2 sinh(u/2)).
    pub(super) fn lower_tail(&self, odd_sums: impl Iterator<Item = f64> + Clone) -> Option<f64> {
        let logs = log_coeffs(self.width(), odd_sums);
        self.central_tail(logs.clone()).or_else(|| {
            // Leave out the constant and first terms.
            let mut coeffs = vec![0.0, 0.0];
            coeffs.extend(logs.skip(1));
            coeffs.reverse();
            Contour { dist: self, coeffs }.lower_tail()
        })
    }

    /// The largest y.
    fn width(&self) -> f64 {
        (self.offset + self.len) as f64 + 0.5
    }

    fn factors(&self) -> impl Iterator<Item = (f64, f64)> {
        (1..=self.len).map(|i| ((self.offset + i) as f64, (self.den)(i) as f64))
    }

    /// Edgeworth expansion through the order len^-5, `None` if that is not enough.
    fn central_tail(&self, logs: impl Iterator<Item = f64>) -> Option<f64> {
        // The integrand M(w) exp(-w*d) / (2 sinh(w/2)) has the pole 1/w of a continuous
        // distribution with the generating function M(w) / sinhc(w/2). At this order, the sinhc
        // only changes the variance.
        let var = self.var - 1.0 / 12.0;
        let z = self.d / var.sqrt();
        let gaussian = (-0.5 * z * z).exp();
        // The next term is at most about 9 len^-6 exp(z^2/2) relative to the tail.
        if (self.len as f64).powi(6) * UNIT_ROUNDOFF * gaussian < 1.0 {
            return None;
        }

        let ratio = (self.width() / TAU).powi(2) / var;
        let mut power = 1.0;
        let mut scaled = logs.map(|log| {
            power *= ratio;
            log * power
        });
        let [_, logs @ ..]: [f64; 6] = array::from_fn(|_| scaled.next().unwrap());
        // The Hermite polynomials He_i(z) by recurrence.
        let (mut odd, mut even, mut sum) = (z, 1.0, 0.0);
        for (j, coeff) in exp_coeffs(logs).into_iter().enumerate() {
            let i = (2 * j + 1) as f64;
            even = z * odd - i * even;
            odd = z * even - (i + 1.0) * odd;
            sum += coeff * odd;
        }
        Some(ndtr(-z) + 0.5 * SQRT_FRAC_2_PI * gaussian * sum)
    }
}

/// Coefficients of x^2, x^3, ... in exp(a x^2 + b x^3 + ...). Those of x^(j+1) in the exponent are
/// of order len^-j. Omit products beyond len^-5.
fn exp_coeffs([a, b, c, d, e]: [f64; 5]) -> [f64; 9] {
    [
        a,
        b,
        c + a * a / 2.0,
        d + a * b,
        e + a * c + b * b / 2.0 + a.powi(3) / 6.0,
        a * d + b * c + a * a * b / 2.0,
        a * a * c / 2.0 + a * b * b / 2.0 + a.powi(4) / 24.0,
        a.powi(3) * b / 6.0,
        a.powi(5) / 120.0,
    ]
}

/// Cauchy's integral of M(w) exp(-w*d) / (2 sinh(w/2)) for P(X <= k).
struct Contour<'a> {
    dist: &'a RankDistribution,
    /// Coefficients for `log_mgf_rest` in powers of (width w / 2π)^2, from the highest down.
    coeffs: Vec<f64>,
}

impl Contour<'_> {
    /// Trapezoidal rule on the vertical line through the saddle point.
    fn lower_tail(&self) -> Option<f64> {
        let (t, slope, curvature) = self.saddle();
        let log_peak = self.log_integrand(t);
        if log_peak.hi < -((SUBNORMAL_SHIFT + 1) as f64) * LN_2 {
            return Some(0.0);
        }

        // With H nodes on either side of the real axis, the rule adds the aliases P(X <= k + 2Hl)
        // exp(-2Htl) with sign (-1)^l. Bound them by Chernoff's inequality at t -+ shift. (log M)''
        // decreases, so its value at t bounds it above t.
        let log_eps = -UNIT_ROUNDOFF.ln();
        let shift = (2.0 * log_eps / curvature).sqrt();
        let above = shift * curvature + slope;
        let gain = (self.log_integrand(t - shift) - log_peak).hi;
        // The bound P <= 1 is there for when M(t - shift) overflows and the gain is NaN.
        let below = ((log_eps + gain) / shift).min((log_eps - log_peak.hi) / t);
        let nodes = (below.max(above) / 2.0).ceil();
        // For t < shift, it holds for 1 - P(X <= k + 2Hl) instead. Then the aliases with l > 0 add
        // up to -1 / (exp(2Ht) + 1).
        let aliases = if t < shift {
            -1.0 / ((2.0 * nodes * t).exp() + 1.0)
        } else {
            0.0
        };

        let radius = t.hypot(shift);
        let sum = if self.converges(radius) {
            line_sum(t, nodes as u64, self.series_ratio(t))
        } else {
            let ratio = self.product_ratio(t);
            // The largest other peak should be at π, where the 1 - q^b with even b are small again.
            if ratio(PI).0.norm() * (t / 2.0).tanh() > UNIT_ROUNDOFF {
                return None;
            }
            line_sum(t, nodes as u64, ratio)
        };
        Some(mul_exp_dd(sum / (2.0 * nodes * (t / 2.0).sinh()), log_peak) - aliases)
    }

    /// Point t near the minimum of the integrand for w > 0, with the first two derivatives of
    /// log(M(t) exp(-t*d)).
    fn saddle(&self) -> (f64, f64, f64) {
        // Start from the upper bound var*t^2/2 on log M(t). The derivative of the log integrand is
        // increasing and concave, so Newton's method increases t up to the minimum. Half the width
        // of the minimum is close enough.
        let sd = self.dist.var.sqrt();
        let z = self.dist.d / sd;
        let mut t = (z + z.hypot(2.0)) / (2.0 * sd);
        loop {
            let (slope, curvature) = self.derivatives(t);
            let excess = 0.5 / (t / 2.0).tanh() - slope;
            let precision = curvature + 0.25 / (t / 2.0).sinh().powi(2);
            if excess * excess > 0.25 * precision {
                t += excess / precision;
            } else {
                return (t, slope, curvature);
            }
        }
    }

    /// First two derivatives of log(M(t) exp(-t*d)) for t > 0.
    fn derivatives(&self, t: f64) -> (f64, f64) {
        if self.converges(t) {
            // Rough values are enough.
            let theta = t / 32.0;
            let diff = self.log_mgf(c64(t, theta)) - self.log_mgf(t.into());
            return (diff.im / theta - self.dist.d, -2.0 * diff.re / (theta * theta));
        }
        // The derivative p of log(1 - exp(-a t)) has itself the derivative -p (p + a).
        let log_diff = |x: f64| x / (x * t).exp_m1();
        let start = (self.dist.k as f64 + 0.5, 0.0);
        let factors = self.dist.factors();
        factors.fold(start, |(slope, curvature), (a, b)| {
            let (p, q) = (log_diff(a), log_diff(b));
            (slope + (p - q), curvature + (q * (q + b) - p * (p + a)))
        })
    }

    /// Whether |w| <= radius is within 3/4 of the radius of convergence 2π / width of log M.
    fn converges(&self, radius: f64) -> bool {
        radius * self.dist.width() <= 0.75 * TAU
    }

    /// Log M(w) for w within the range of `converges`.
    fn log_mgf(&self, w: C64) -> C64 {
        0.5 * self.dist.var * w * w + self.log_mgf_rest(w)
    }

    /// The power series of log M(w) without its first term.
    fn log_mgf_rest(&self, w: C64) -> C64 {
        let v = w * (self.dist.width() / TAU);
        (v * v).evalpoly(&self.coeffs)
    }

    /// Log(M(t) exp(-t*d)) for real t, with the largest terms in double-double arithmetic.
    fn log_integrand(&self, t: f64) -> Dd {
        if self.converges(t.abs()) {
            let slope = Dd::new(self.dist.var) * (t / 2.0) - self.dist.d;
            return slope * t + self.log_mgf_rest(t.into()).re;
        }
        let start = Dd::new(t) * (self.dist.k as f64 + 0.5);
        let factors = self.dist.factors();
        factors
            .fold(start, |sum, (a, b)| sum + ((-t * a).exp_m1() * b / ((-t * b).exp_m1() * a)).ln())
    }

    /// The function of θ that gives M(t + iθ) exp(-iθd) / M(t) and a bound on its size, from the
    /// power series of log M.
    fn series_ratio(&self, t: f64) -> impl Fn(f64) -> (C64, f64) {
        let peak = self.log_mgf(t.into());
        move |theta| {
            let phase = C64::I * (theta * self.dist.d);
            let ratio = (self.log_mgf(c64(t, theta)) - peak - phase).exp();
            (ratio, ratio.norm())
        }
    }

    /// Same as `series_ratio`, from the factors of M.
    fn product_ratio(&self, t: f64) -> impl Fn(f64) -> (C64, f64) {
        // With q = exp(-t - iθ), 1 - q^a is 1 - |q|^a times 1 - (exp(-iaθ) - 1) / (exp(a t) - 1).
        let dist = self.dist;
        let scale = |x: f64| 1.0 / (x * t).exp_m1();
        let scales: Vec<_> = dist
            .factors()
            .map(|(a, b)| (a, scale(a), scale(b)))
            .collect();
        move |theta| {
            let first = cexpm1(c64(0.0, -theta * dist.offset as f64));
            let turns = turns(-theta, dist.len as usize);
            let mut ratio = C64::cis(theta * (dist.k as f64 + 0.5));
            let mut bound = 1.0;
            for (i, &(a, scale_a, scale_b)) in (1..).zip(&scales) {
                let x = -scale_a * (first + (1.0 + first) * turns[i as usize]);
                let y = -scale_b * turns[(dist.den)(i) as usize];
                let den = 1.0 + y;
                let inverse = 1.0 / den.norm_sqr();
                // Multiply by (1 + x) / (1 + y). For equal y, the rounding errors of 1 + y would
                // add up in a plain product.
                ratio += ratio * (x - y) * den.conj() * inverse;
                // The bound has |sin(aθ/2)| <= min(aθ/2, 1) in |1 + x|^2.
                let sin = (a * theta / 2.0).min(1.0);
                bound *= (1.0 + 4.0 * scale_a * (1.0 + scale_a) * sin * sin) * inverse;
            }
            (ratio, bound.sqrt())
        }
    }
}

/// Coefficients of log(sinhc(w/2)) in powers of (w/2π)^2 (DLMF 4.36.1 and 25.2.1).
static LOG_SINHC: LazyLock<[f64; SERIES_TERMS]> = LazyLock::new(|| {
    array::from_fn(|i| {
        let sign = if i % 2 == 0 { 1.0 } else { -1.0 };
        sign * ZETA.get(2 * i).unwrap_or(&1.0) / (i + 1) as f64
    })
});

/// Coefficients of log M(w) in powers of (width w / 2π)^2 from the first, given the `odd_sums` for
/// `RankDistribution::lower_tail`.
fn log_coeffs(
    width: f64,
    odd_sums: impl Iterator<Item = f64> + Clone,
) -> impl Iterator<Item = f64> + Clone {
    // The sums of a^(2j) - b^(2j), from the series of (u/2) / sinh(u/2) in powers of h. The next
    // term is of order width^-8.
    let h = 0.25 / (width * width);
    (1..)
        .zip(odd_sums)
        .scan([0.0; 3], move |[a, b, c], (j, odd_sum)| {
            let k = f64::from(2 * j);
            let (x, y) = (h * (k - 1.0) * (k - 2.0), h * (k - 3.0) * (k - 4.0));
            let rest = *a * (1.0 / 6.0) - x * (7.0 / 360.0 * *b - y * (31.0 / 15120.0) * *c);
            let sum = width * (odd_sum / (k + 1.0) - h * k * rest);
            (*a, *b, *c) = (odd_sum, *a, *b);
            Some(sum)
        })
        .zip(&*LOG_SINHC)
        .map(|(sum, log)| sum * log)
}

/// exp(ijy) - 1 for j = 0, ..., n.
fn turns(y: f64, n: usize) -> Vec<C64> {
    let mut turns = Vec::with_capacity(n + 1);
    turns.extend([C64::ZERO, cexpm1(c64(0.0, y))]);
    for j in 2..=n {
        // Halving j keeps the rounding errors from adding up.
        let (a, b) = (turns[j / 2], turns[j - j / 2]);
        turns.push(a + b + a * b);
    }
    turns
}

/// Sum the real parts of ratio(θ) sinh(t/2) / sinh((t + iθ)/2) over θ = (j + 1/2) π / nodes, up to
/// where the rest is negligible.
fn line_sum(t: f64, nodes: u64, ratio: impl Fn(f64) -> (C64, f64)) -> f64 {
    let coth = 1.0 / (t / 2.0).tanh();
    let mut sum = 0.0;
    for j in 0..nodes {
        let theta = (j as f64 + 0.5) * (PI / nodes as f64);
        let (sin, cos) = (theta / 2.0).sin_cos();
        let pole = 1.0 / c64(cos, coth * sin);
        let (value, bound) = ratio(theta);
        sum += (value * pole).re;
        // Not a proof, but an estimate of the rest by a 1/θ^2 tail.
        if bound * pole.norm() * (j + 1) as f64 <= UNIT_ROUNDOFF {
            break;
        }
    }
    sum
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
