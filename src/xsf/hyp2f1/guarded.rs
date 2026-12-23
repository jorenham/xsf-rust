//! The connections at 1/z and 1 - z (DLMF 15.8.2, 15.8.4) with guard bits until their last sum.

use core::ops::{Add, Div, Mul, Sub};

use super::series::{HALF_EXPONENT_RANGE, growth_bounds, past_growth};
use super::{C64, CERT_FLOOR, HYP2F1_MAXITER, c64};
use crate::ext::{ln_dd_series, split_exp};
use crate::utils::{neg_one_pow, pow2};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, INV_FACT, split};
use crate::xsf::cephes::gamma_quotient_dd;
use crate::xsf::specfun::ComplexDd;

/// The typical relative error of a weight, which its four gamma quotients can raise to 2^-50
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
    let w = ComplexDd(x, -y).scale(Dd::ONE.div_corrected(x * x + y * y));
    // Where both connections converge, a part of the sum can cancel in this one only.
    let by_part = (1.0 - z).norm() < 1.0;
    let solutions = [solution(a, b), solution(b, a)];
    connection(solutions, w, ComplexDd(-x, -y), weight_error(a, b), by_part)
}

/// F(a, b; c; z) by its solutions at 1 - z, unless z is real or the guard bits do not suffice
pub(super) fn offset(params: [f64; 3], z: C64) -> Option<C64> {
    let [a, b, c] = params.map(Dd::new);
    let (ca, cb, d) = (c - a, c - b, c - a - b);
    let regular = ([a, b, 1.0 - d], [c, d], [ca, cb], Dd::ZERO);
    let singular = ([ca, cb, d + 1.0], [c, -d], [a, b], d);
    let w = ComplexDd(Dd::ONE - z.re, Dd::new(-z.im));
    connection([regular, singular], w, w, weight_error(a, b), false)
}

/// [`WEIGHT_ERROR`], raised for a small upper parameter: F - 1 is proportional to it (DLMF 15.2.1),
/// so the imaginary part of F can cancel unseen beside F = 1
fn weight_error(a: Dd, b: Dd) -> f64 {
    WEIGHT_ERROR / a.hi.abs().min(b.hi.abs()).min(1.0)
}

/// Both solutions summed, only if the guard bits resolve the larger part, or `by_part` both parts
fn connection(
    solutions: [Solution; 2],
    w: ComplexDd,
    ComplexDd(x, y): ComplexDd,
    weight_error: f64,
    by_part: bool,
) -> Option<C64> {
    let radius = C64::from(w).norm();
    (w.1 != 0.0 && (CERT_FLOOR..1.0).contains(&radius)).then_some(())?;
    let growth = growth_bounds((solutions.map(|(params, ..)| params.map(f64::from)), radius));
    let log = ln_dd_series::<1>(x * x + y * y).mul_pwr2(0.5);
    let angle = y.atan2_stirling(x);
    let [first, second] = solutions.map(|(_, num, den, s)| weight(num, den, s * log, s * angle));
    let (first, second) = (first?, second?);
    let params = [0, 1, 2].map(|i| Split::pair(solutions.map(|(params, ..)| params[i])));
    let weights = [0, 1].map(|i| Split::pair([first[i], second[i]]));
    let (k, terms, head, resolved) = guarded_sum(params, weights, w, weight_error)?;
    let accurate = |sum: &C64| {
        let parts = sum.re.abs() > resolved.re && sum.im.abs() > resolved.im;
        parts || !by_part && sum.linf_norm() > resolved.linf_norm()
    };
    accurate(&c64(head[0].sum(), head[1].sum())).then_some(())?;
    tail_sum(k, params, terms, head, w, growth).filter(accurate)
}

/// `Γ(u) Γ(v) / (Γ(x) Γ(y)) exp(log + i angle)`, if the gamma table covers its arguments
fn weight([u, v]: [Dd; 2], [x, y]: [Dd; 2], log: Dd, angle: Dd) -> Option<[Dd; 2]> {
    let product = |(p, q): (Dd, Dd), (r, s): (Dd, Dd)| (p * r, q * s);
    let (p, q) = product(gamma_quotient_dd(u)?, gamma_quotient_dd(v)?);
    let (r, s) = product(gamma_quotient_dd(x)?, gamma_quotient_dd(y)?);
    let (log, e) = split_exp(log, 0);
    let half_turns = (0.5 * angle.hi / Dd::FRAC_PI_2.hi).round();
    let angle = angle - Dd::FRAC_PI_2 * (2.0 * half_turns);
    let size = (p * s).div_corrected(q * r).ldexp(e) * neg_one_pow(half_turns as i64);
    HALF_EXPONENT_RANGE.contains(&size.hi.abs()).then_some(())?;
    let exp = Split::power_series(log, |k| [INV_FACT[k]; 2]);
    let cos_sinc = Split::power_series(-angle * angle, |k| [INV_FACT[2 * k], INV_FACT[2 * k + 1]]);
    let Split { hi, lo } = cos_sinc.times(exp).times(Split::pair([size, size * angle]));
    Some([0, 1].map(|i| Dd::new(hi.0[i]) + lo.0[i]))
}

/// `(k, terms, sum, resolved)` of both Gauss series (DLMF 15.2.1) times `weights`, with the terms k
/// for which `f64` suffices, the sum up to them, and the least parts with errors below an epsilon
fn guarded_sum(
    params: [Split; 3],
    weights: [Split; 2],
    w: ComplexDd,
    weight_error: f64,
) -> Option<(f64, [Split; 2], [Split; 2], C64)> {
    let factor = [w.0, w.1, -w.1].map(|x| Split::pair([x; 2]));
    let ([mut x, mut y], [mut re, mut im], mut k) = (weights, weights, 0.0);
    let [first, mut peak] = [c64(x.hi.size(), y.hi.size()).linf_norm(); 2];
    loop {
        let size = c64(x.hi.size(), y.hi.size()).linf_norm();
        peak = peak.max(size);
        let error = |part: Split| weight_error * part.hi.size() + SPLIT_ERROR * peak;
        let resolved = c64(error(re), error(im)) / f64::EPSILON;
        let sum = c64(re.sum(), im.sum());
        // An `f64` recurrence has a relative error of about k epsilon at term k. Allow epsilon / 8.
        if (k + 1.0) * size <= sum.linf_norm().max(resolved.linf_norm()) / 8.0 {
            return Some((k, [x, y], [re, im], resolved));
        }
        (size <= MAX_GROWTH * first).then_some(())?;
        let [a, b, c] = params.map(|x| x.plus(Split::pair([Dd::new(k); 2])));
        k += 1.0;
        let ratio = a.times(b).over(c.times(Split::pair([Dd::new(k); 2])));
        let [p, q, minus_q] = factor.map(|w| w.times(ratio));
        (x, y) = (x.times(p).plus(y.times(minus_q)), x.times(q).plus(y.times(p)));
        (re, im) = (re.plus(x), im.plus(y));
    }
}

/// The whole sum after `head` with the rest in `f64`, unless its terms grow too large again
fn tail_sum(
    mut k: f64,
    params: [Split; 3],
    terms: [Split; 2],
    head: [Split; 2],
    w: ComplexDd,
    growth: [f64; 2],
) -> Option<C64> {
    let [mut x, mut y] = terms.map(|x| x.hi + x.lo);
    let [u, v] = [w.0, w.1].map(|x| Pair([x.hi; 2]));
    let [mut re, mut im] = head.map(|x| x.lo);
    let sum = c64(head[0].sum(), head[1].sum()).linf_norm();
    let negligible = WEIGHT_ERROR * (1.0 - C64::from(w).norm()) * sum;
    loop {
        let size = c64(x.size(), y.size()).linf_norm();
        if past_growth(k, growth) && size <= negligible {
            return Some(c64(head[0].hi.sum() + re.sum(), head[1].hi.sum() + im.sum()));
        }
        (k < HYP2F1_MAXITER as f64 && (k + 1.0) * size <= sum / 8.0).then_some(())?;
        let [a, b, c] = params.map(|x| (x.hi + Pair([k; 2])) + x.lo);
        k += 1.0;
        let ratio = a * b / (c * Pair([k; 2]));
        let (p, q) = (u * ratio, v * ratio);
        (x, y) = (x * p - y * q, x * q + y * p);
        (re, im) = (re + x, im + y);
    }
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

    fn size(self) -> f64 {
        self.0[0].abs() + self.0[1].abs()
    }
}

/// `hi + lo` with 26 bits in `hi` for exact products without an FMA. Results err by about 2^-77.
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

    fn sum(self) -> f64 {
        self.hi.sum() + self.lo.sum()
    }

    /// `sum(coeff(k) x^k)` with the terms from x^4 on in `f64`, for two series of |x| < 2.5
    fn power_series(x: Dd, coeff: impl Fn(usize) -> [Dd; 2]) -> Self {
        let low = |sum: Pair, k| sum * Pair([x.hi; 2]) + Pair(coeff(k).map(f64::from));
        let sum = (4..14).rev().fold(Pair([0.0; 2]), low);
        let x = Self::pair([x; 2]);
        let high = |sum: Self, k| sum.times(x).plus(Self::pair(coeff(k)));
        (0..4).rev().fold(Self::new(sum, Pair([0.0; 2])), high)
    }
}
