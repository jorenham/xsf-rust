//! Gauss series in binary fixed point, for sums that cancel beyond double-double.

use core::f64::consts::{LOG2_E, PI};

use num_bigint::BigInt;
use num_complex::Complex64;

use super::fixed_ode::{DIGITS, MAX_PREC};
use super::inverse::{polar_dd, power_factor};
use super::{C64, Estimate, HYP2F1_MAXITER, OUTWARD};
use crate::consts::EPSILON_SQ;
use crate::ext::{Scaled, fixed, scaled_gamma_ratio_dd};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::hyp2f1::HYP2F1_ETHRESH;
use crate::xsf::specfun::ComplexDd;

/// The argument (x + i y) 2^-shift / den of a Gauss series, with an upper bound of its modulus and
/// any limit of the grid bits per pass
struct Argument {
    w: (BigInt, BigInt, i32),
    den: BigInt,
    radius: f64,
    budget: Option<i32>,
}

impl Argument {
    /// F(p, q; r; w) (DLMF 15.2.1), also for a polynomial, with a relative error below 2^-105
    fn sum(&self, params @ [p, q, r]: [Dd; 3]) -> Option<ComplexDd> {
        let parts = params.map(|v| fixed::pair(v.hi, v.lo));
        let grid = parts.iter().map(|part| part.2).max()?;
        let [a, b, c] = parts.map(|(hi, lo, shift)| (hi + lo) << (grid - shift));
        let last_zero = (-p.hi).max(-q.hi).max(-r.hi);
        // Within a budget, start one word higher only when (r)_k exceeds k! and suppresses the sum.
        let mut goal = (2 + i32::from(r > 1.0 || self.budget.is_none())) * DIGITS;
        let excess = (p + q - r - 1.0).hi;
        let product = ((p - 1.0).hi * (q - 1.0).hi).max(0.0);
        let degree = [p, q]
            .into_iter()
            .filter(|v| v.hi <= 0.0 && v.is_integer())
            .fold(HYP2F1_MAXITER as f64, |n, v| n.min(-v.hi)) as i32;
        // The binary logarithms of bounds of the last term and of the sum of the moduli
        let (mut term, mut mass) = (0.0_f64, 0.0_f64);
        // Past the degree of a polynomial no terms remain, so only the goal of its sum can rise.
        for n in (1..=HYP2F1_MAXITER as i32).map(|n| n.min(degree + 1)) {
            let k = f64::from(n);
            if n <= degree {
                let [u, v, w] = params.map(|x| (x + (k - 1.0)).hi);
                term += (self.radius * (u / k) * (v / w)).abs().log2();
                term.is_finite().then_some(())?;
                mass += (term - mass).exp2().ln_1p() * LOG2_E;
                // (p + k)(q + k) / ((k + 1)(r + k))
                //     = 1 + (excess + (p - 1)(q - 1) / (k + 1)) / (r + k)
                // without its negative parts falls past the zeros, and so bounds the later ratios.
                let ratio = 1.0 + (excess + product / (k + 1.0)).max(0.0) / (r.hi + k);
                let gap = 1.0 - self.radius * ratio;
                if k <= last_zero || gap <= 0.0 || term >= gap.log2() - f64::from(goal) {
                    continue;
                }
            }
            // Each Horner step rounds by at most sqrt(2) grid units times its prefix.
            let prec = goal + mass.ceil() as i32 + 2;
            let affordable = self.budget.is_none_or(|bits| n * prec <= bits);
            (prec <= MAX_PREC && affordable).then_some(())?;
            let (x, y, shift) = self.w.clone();
            let (re, im) = fixed::horner(n, prec, (x, y, shift + grid), |j| {
                let k = BigInt::from(j - 1) << grid;
                ((&a + &k) * (&b + &k), &self.den * (&c + k) * j)
            });
            // The goal that resolves a sum of this size to two words
            let needed = prec - re.bits().max(im.bits()) as i32 + 2 * DIGITS + 1;
            if goal >= needed {
                return Some(ComplexDd(fixed::to_dd(&re, prec)?, fixed::to_dd(&im, prec)?));
            }
            goal = needed + 1;
        }
        None
    }

    /// `sum` times a gamma ratio and the power -p of the number with the given polar form
    fn part(
        &self,
        params: [Dd; 3],
        g: Scaled,
        p: Dd,
        polar: (Dd, Dd),
    ) -> Option<Estimate<ComplexDd>> {
        let (factor, scale, e) = power_factor(g, p, polar);
        scale.ldexp(e).hi.is_normal().then_some(())?;
        let value = (self.sum(params)? * factor).ldexp(e);
        let norm = C64::from(value).norm();
        let loss = 1.0 + g.l.hi.abs() + p.hi.abs() * (polar.0.hi.abs() + PI);
        let error = norm * (g.err + EPSILON_SQ * loss);
        norm.is_normal().then_some(Estimate { value, error })
    }
}

/// The rounded sum, if accurate
fn rounded(sum: Estimate<ComplexDd>) -> Option<Estimate> {
    let value = C64::from(sum.value);
    let error = sum.error + f64::EPSILON * value.norm();
    (value.is_finite() && error < HYP2F1_ETHRESH * value.norm())
        .then_some(Estimate { value, error })
}

/// F(a, b; c; z), if accurate, from the connection at 1 / z (DLMF 15.8.2) within any `budget` of
/// grid bits per pass
#[cold]
pub(super) fn inverse([a, b, c]: [Dd; 3], z: C64, budget: Option<i32>) -> Option<Estimate> {
    let (x, y, shift) = fixed::pair(z.re, z.im);
    let w = Argument {
        den: &x * &x + &y * &y,
        w: (x << shift, -y << shift, 0),
        radius: OUTWARD / z.norm(),
        budget,
    };
    let polar = polar_dd(Dd::new(-z.re), -z.im);
    let part = |p: Dd, q: Dd| {
        let g = scaled_gamma_ratio_dd([c, q - p], [q, c - p])?;
        w.part([p, p - c + 1.0, p - q + 1.0], g, p, polar)
    };
    rounded(part(a, b)? + part(b, a)?)
}

/// F(a, b; c; z), if accurate, from the Gauss series at z (DLMF 15.2.1)
#[cold]
pub(super) fn gauss(params: [Dd; 3], z: C64) -> Option<Estimate> {
    let w = Argument {
        w: fixed::pair(z.re, z.im),
        den: BigInt::ONE,
        radius: z.norm() * OUTWARD,
        budget: None,
    };
    let unit = Scaled::new(1.0, 0, 0.0)?;
    rounded(w.part(params, unit, Dd::ZERO, (Dd::ZERO, Dd::ZERO))?)
}

/// F(a, b; c; z), if accurate, from the Gauss series at z or z / (z - 1) (DLMF 15.8.1), or from the
/// connection at 1 - z (DLMF 15.8.4) or 1 / z, trying the smallest argument first
#[cold]
pub(super) fn evaluate(params @ [a, b, c]: [Dd; 3], z: C64) -> Option<Estimate> {
    let (a, b) = if a.hi <= b.hi { (a, b) } else { (b, a) };
    let (x, y, shift) = fixed::pair(z.re, z.im);
    let one = BigInt::ONE << shift;
    let u = &x - &one;
    let (r, r1) = (z.norm(), (1.0 - z).norm());
    let argument = |w, den, radius| Argument {
        w,
        den,
        radius: radius * OUTWARD,
        budget: None,
    };
    let unit = Scaled::new(1.0, 0, 0.0)?;
    let polar = || polar_dd(1.0 - Dd::new(z.re), -z.im);
    let gauss = || gauss([a, b, c], z);
    let pfaff = || {
        let yy = &y * &y;
        let w = argument((&x * &u + &yy, -&y << shift, 0), &u * &u + yy, r / r1);
        rounded(w.part([a, c - b, c], unit, a, polar())?)
    };
    let offset = || {
        let (w, d) = (argument((-&u, -&y, shift), BigInt::ONE, r1), c - a - b);
        let part = |p: Dd, q: Dd, d: Dd, power: Dd| {
            let g = scaled_gamma_ratio_dd([c, d], [c - p, c - q])?;
            w.part([p, q, 1.0 - d], g, power, polar())
        };
        rounded(part(a, b, d, Dd::ZERO)? + part(c - a, c - b, -d, -d)?)
    };
    let inverse = || inverse(params, z, None);
    let mut forms: [(f64, &dyn Fn() -> Option<Estimate>); 4] =
        [(r, &gauss), (r / r1, &pfaff), (r1, &offset), (r.recip(), &inverse)];
    forms.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut convergent = forms.into_iter().filter(|form| form.0 < 1.0);
    convergent.find_map(|(_, form)| form())
}

/// `evaluate` as a complex number
pub(crate) fn hyp2f1_fixed_c64(params: [Dd; 3], z: Complex64) -> Option<Complex64> {
    evaluate(params, z.into()).map(|f| f.value.into())
}
