//! The connections at 1/z and 1 - z (DLMF 15.8.2, 15.8.4) with guard bits until their last sum.

use core::f64::consts::PI;
use core::ops::{Add, Div, Mul, Sub};

use super::series::{HALF_EXPONENT_RANGE, growth_bounds, past_growth};
use super::{C64, CERT_FLOOR, HYP2F1_MAXITER, c64};
use crate::consts::LN_EPSILON;
use crate::ext::{ln_dd_series, split_exp};
use crate::utils::{neg_one_pow, pow2};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, INV_FACT, split};
use crate::xsf::cephes::gamma_quotient_dd;
use crate::xsf::specfun::ComplexDd;

/// The typical relative error of the weight of a series, which can reach about 2^-52
const WEIGHT_ERROR: f64 = f64::EPSILON / 32.0;

/// The relative error of tens of terms in [`Split`] arithmetic
const SPLIT_ERROR: f64 = pow2(-70);

/// The growth of the terms above which their sum takes long and mostly cancels
const MAX_GROWTH: f64 = pow2(10);

/// `[p, q, r]`, `[u, v]`, `[x, y]` and `s` of `Γ(u) Γ(v) / (Γ(x) Γ(y)) base^s F(p, q; r; w)`
type Solution = ([Dd; 3], [Dd; 2], [Dd; 2], Dd);

/// F(a, b; c; z) by its solutions at 1/z, unless z is real or the guard bits do not suffice
pub(super) fn inverse(params: [f64; 3], z: C64) -> Option<C64> {
    let [a, b, c] = params.map(Dd::new);
    let solution = |p: Dd, q: Dd| ([p, p - c + 1.0, p - q + 1.0], [c, q - p], [q, c - p], -p);
    let (x, y) = (Dd::new(z.re), Dd::new(z.im));
    let norm_sqr = x * x + y * y;
    let w = ComplexDd(x.div_corrected(norm_sqr), -y.div_corrected(norm_sqr));
    connection([solution(a, b), solution(b, a)], w, ComplexDd(-x, -y), WEIGHT_ERROR)
}

/// F(a, b; c; z) by its solutions at 1 - z, unless z is real or the guard bits do not suffice
pub(super) fn offset(params: [f64; 3], z: C64) -> Option<C64> {
    let [a, b, c] = params.map(Dd::new);
    let (ca, cb, d) = (c - a, c - b, c - a - b);
    let regular = ([a, b, 1.0 - d], [c, d], [ca, cb], Dd::ZERO);
    let singular = ([ca, cb, d + 1.0], [c, -d], [a, b], d);
    let w = ComplexDd(Dd::ONE - z.re, Dd::new(-z.im));
    // F - 1 is proportional to a small upper parameter (DLMF 15.2.1).
    let variation = a.hi.abs().min(b.hi.abs()).min(1.0);
    connection([regular, singular], w, w, WEIGHT_ERROR / variation)
}

/// The sum of both solutions, unless the relative `weight_error` leaves an error above an epsilon
fn connection(
    solutions: [Solution; 2],
    w: ComplexDd,
    ComplexDd(x, y): ComplexDd,
    weight_error: f64,
) -> Option<C64> {
    let radius = C64::from(w).norm();
    (w.1 != 0.0 && (CERT_FLOOR..1.0).contains(&radius)).then_some(())?;
    let params = solutions.map(|(params, ..)| params);
    let growth = growth_bounds((params.map(|p| p.map(f64::from)), radius));
    // Guarded terms are slow, so allow growth for half as many as the terms of a geometric series.
    past_growth(0.5 * LN_EPSILON / radius.ln(), growth).then_some(())?;
    let log = ln_dd_series::<1>(x * x + y * y).mul_pwr2(0.5);
    let angle = y.atan2_stirling(x);
    let [first, second] = solutions.map(|(_, num, den, s)| weight(num, den, s * log, s * angle));
    weighted_sum(params, [first?, second?], w, growth, weight_error)
}

/// `Γ(u) Γ(v) / (Γ(x) Γ(y)) exp(log + i angle)`, if the gamma table covers its arguments
fn weight([u, v]: [Dd; 2], [x, y]: [Dd; 2], log: Dd, angle: Dd) -> Option<ComplexDd> {
    let product = |(p, q): (Dd, Dd), (r, s): (Dd, Dd)| (p * r, q * s);
    let (p, q) = product(gamma_quotient_dd(u)?, gamma_quotient_dd(v)?);
    let (r, s) = product(gamma_quotient_dd(x)?, gamma_quotient_dd(y)?);
    let (log, e) = split_exp(log, 0);
    let half_turns = (angle.hi / PI).round();
    let angle = angle - Dd::FRAC_PI_2 * (2.0 * half_turns);
    let size = (p * s).div_corrected(q * r).ldexp(e) * neg_one_pow(half_turns as i64);
    HALF_EXPONENT_RANGE.contains(&size.hi.abs()).then_some(())?;
    let exp = Split::power_series(log, |k| [INV_FACT[k]; 2]);
    let cos_sinc = Split::power_series(-angle * angle, |k| [INV_FACT[2 * k], INV_FACT[2 * k + 1]]);
    let Split { hi, lo } = cos_sinc.times(exp).times(Split::pair([size, size * angle]));
    let [re, im] = [0, 1].map(|i| Dd::new(hi.0[i]) + lo.0[i]);
    Some(ComplexDd(re, im))
}

/// The sum of both weighted Gauss series (DLMF 15.2.1), unless its error exceeds an epsilon
fn weighted_sum(
    series: [[Dd; 3]; 2],
    weights: [ComplexDd; 2],
    w: ComplexDd,
    growth: [f64; 2],
    weight_error: f64,
) -> Option<C64> {
    // An `f64` recurrence has a relative error of about k epsilon at term k. Allow epsilon / 8.
    let suffices = |k: f64, size: f64, norm: f64| (k + 1.0) * size <= norm / 8.0;
    let params = [0, 1, 2].map(|i| Split::pair(series.map(|params| params[i])));
    let factor = [w.0, w.1, -w.1].map(|x| Split::pair([x; 2]));
    let [mut x, mut y] = [weights.map(|w| w.0), weights.map(|w| w.1)].map(Split::pair);
    let (mut re, mut im, mut k) = (x, y, 0.0);
    let mut peak = x.hi.max_abs(y.hi).sum();
    let largest = MAX_GROWTH * peak;
    let norm = loop {
        let size = x.hi.max_abs(y.hi).sum();
        peak = peak.max(size);
        let norm = re.sum().abs().max(im.sum().abs());
        let error = weight_error * re.hi.max_abs(im.hi).sum() + SPLIT_ERROR * peak;
        let resolved = error / f64::EPSILON;
        if suffices(k, size, norm.max(resolved)) {
            break (norm > resolved).then_some(norm)?;
        }
        (size <= largest).then_some(())?;
        let [a, b, c] = params.map(|x| x.plus(Split::pair([Dd::new(k); 2])));
        k += 1.0;
        let ratio = a.times(b).over(c.times(Split::pair([Dd::new(k); 2])));
        let [p, q, minus_q] = factor.map(|w| w.times(ratio));
        (x, y) = (x.times(p).plus(y.times(minus_q)), x.times(q).plus(y.times(p)));
        (re, im) = (re.plus(x), im.plus(y));
    };
    let [u, v, mut x, mut y] = [factor[0], factor[1], x, y].map(|x| x.hi + x.lo);
    let [mut re_tail, mut im_tail] = [Pair([0.0; 2]); 2];
    let negligible = WEIGHT_ERROR * (1.0 - C64::from(w).norm()) * norm;
    while k < HYP2F1_MAXITER as f64 {
        let [a, b, c] = params.map(|x| (x.hi + Pair([k; 2])) + x.lo);
        k += 1.0;
        let ratio = a * b / (c * Pair([k; 2]));
        let (p, q) = (u * ratio, v * ratio);
        (x, y) = (x * p - y * q, x * q + y * p);
        (re_tail, im_tail) = (re_tail + x, im_tail + y);
        let sizes = x.max_abs(y);
        if past_growth(k, growth) && sizes.sum() <= negligible {
            let part = |x: Split, tail: Pair| x.hi.sum() + (x.lo.sum() + tail.sum());
            return Some(c64(part(re, re_tail), part(im, im_tail)));
        }
        // The terms can grow again.
        suffices(k, sizes.sum(), norm).then_some(())?;
    }
    None
}

/// A value of each series, as the compiler vectorizes operations on both
#[derive(Clone, Copy)]
struct Pair([f64; 2]);

macro_rules! impl_pair {
    ($($Op:ident $op:ident),*) => {$(
        impl $Op for Pair {
            type Output = Self;
            fn $op(self, rhs: Self) -> Self {
                Self([self.0[0].$op(rhs.0[0]), self.0[1].$op(rhs.0[1])])
            }
        }
    )*};
}
impl_pair!(Add add, Sub sub, Mul mul, Div div);

impl Pair {
    fn sum(self) -> f64 {
        self.0[0] + self.0[1]
    }

    fn max_abs(self, rhs: Self) -> Self {
        Self([0, 1].map(|i| self.0[i].abs().max(rhs.0[i].abs())))
    }
}

/// `hi + lo` with 26 bits in `hi`, as the product of two of these is exact without an FMA. Each
/// result below has a relative error of about 2^-77.
#[derive(Clone, Copy)]
struct Split {
    hi: Pair,
    lo: Pair,
}

impl Split {
    fn pair([x, y]: [Dd; 2]) -> Self {
        Self::new(Pair([x.hi, y.hi]), Pair([x.lo, y.lo]))
    }

    fn new(x: Pair, lo: Pair) -> Self {
        let hi = Pair(x.0.map(|x| split(x).0));
        let lo = (x - hi) + lo;
        Self { hi, lo }
    }

    fn plus(self, rhs: Self) -> Self {
        let sum = self.hi + rhs.hi;
        let y = sum - self.hi;
        let error = (self.hi - (sum - y)) + (rhs.hi - y);
        Self::new(sum, error + (self.lo + rhs.lo))
    }

    fn times(self, rhs: Self) -> Self {
        Self::new(self.hi * rhs.hi, self.hi * rhs.lo + self.lo * (rhs.hi + rhs.lo))
    }

    fn over(self, rhs: Self) -> Self {
        let divisor = rhs.hi + rhs.lo;
        let hi = Self::new((self.hi + self.lo) / divisor, Pair([0.0; 2])).hi;
        let lo = ((self.hi - hi * rhs.hi) + (self.lo - hi * rhs.lo)) / divisor;
        Self { hi, lo }
    }

    /// `sum(coeff(k) x^k)` with the terms from x^4 on in `f64`, for two series of |x| < 2.5
    fn power_series(x: Dd, coeff: impl Fn(usize) -> [Dd; 2]) -> Self {
        let tail = (4..14)
            .rev()
            .fold(Pair([0.0; 2]), |sum, k| sum * Pair([x.hi; 2]) + Pair(coeff(k).map(f64::from)));
        let head = Self::new(tail, Pair([0.0; 2]));
        let x = Self::pair([x; 2]);
        (0..4)
            .rev()
            .fold(head, |sum, k| sum.times(x).plus(Self::pair(coeff(k))))
    }

    fn sum(self) -> f64 {
        self.hi.sum() + self.lo.sum()
    }
}
