//! Continuation of the hypergeometric equation in binary fixed point (DLMF 15.10.1).

use core::f64::consts::LN_2;
use core::iter;

use num_bigint::BigInt;

use super::continuation::{self, TAYLOR_MAX_TERMS, TAYLOR_STEP_RATIO};
use super::estimate::separated;
use super::gamma_ratio::gamma_ratio;
use super::power::{ScaledC64, ldexp_sat, neg_z_pow, one_minus_z_pow};
use super::{
    C64, Estimate, HYP2F1_MAXITER, SERIES_RETRY_MAXITER, c64, fixed_series, hyp2f1_at_offset,
};
use crate::consts::{EPSILON_SQ, MIN_SUBNORMAL_EXP};
use crate::ext::fixed;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64};
use crate::xsf::complex::Num;
use crate::xsf::specfun::ComplexDd;

pub(super) const DIGITS: i32 = f64::MANTISSA_DIGITS.cast_signed();
// Resolve two significands of a result anywhere in the binary64 range below a term near overflow.
pub(super) const MAX_PREC: i32 = f64::MAX_EXP - MIN_SUBNORMAL_EXP + 2 * DIGITS;

/// x 2^by, truncated toward zero so that the terms of a convergent sum reach zero
fn shift(x: BigInt, by: i32) -> BigInt {
    let (sign, magnitude) = x.into_parts();
    let magnitude = if by >= 0 {
        magnitude << by
    } else {
        magnitude >> -by
    };
    BigInt::from_biguint(sign, magnitude)
}

/// The complex number (re + i im) 2^-prec
#[derive(Clone)]
pub(super) struct Fix(pub(super) BigInt, pub(super) BigInt);

impl Fix {
    /// Truncate z to the grid.
    pub(super) fn point(z: C64, prec: i32) -> Self {
        let (x, y, s) = fixed::pair(z.re, z.im);
        Self(shift(x, prec - s), shift(y, prec - s))
    }

    /// Complex product on the grid
    pub(super) fn mul(&self, o: &Self, prec: i32) -> Self {
        let re = &self.0 * &o.0 - &self.1 * &o.1;
        let im = &self.0 * &o.1 + &self.1 * &o.0;
        Self(shift(re, -prec), shift(im, -prec))
    }

    /// Product with a real number on the same grid
    fn scale(&self, r: &BigInt, prec: i32) -> Self {
        Self(shift(&self.0 * r, -prec), shift(&self.1 * r, -prec))
    }

    /// Complex quotient on the grid for nonzero o
    pub(super) fn div(&self, o: &Self, prec: i32) -> Self {
        let n = &o.0 * &o.0 + &o.1 * &o.1;
        let re = &self.0 * &o.0 + &self.1 * &o.1;
        let im = &self.1 * &o.0 - &self.0 * &o.1;
        Self((re << prec) / &n, (im << prec) / n)
    }

    /// Add o exactly.
    pub(super) fn add(&mut self, o: &Self) {
        self.0 += &o.0;
        self.1 += &o.1;
    }

    /// Subtract o exactly.
    fn sub(&mut self, o: &Self) {
        self.0 -= &o.0;
        self.1 -= &o.1;
    }

    /// Exact product with an integer
    fn times(mut self, n: u64) -> Self {
        self.0 *= n;
        self.1 *= n;
        self
    }

    /// Scale by 2^by, truncating toward zero.
    fn shift(self, by: i32) -> Self {
        Self(shift(self.0, by), shift(self.1, by))
    }

    /// The rounded number, unless it is out of range
    pub(super) fn to_c64(&self, prec: i32) -> Option<C64> {
        Some(c64(fixed::to_f64(&self.0, prec)?, fixed::to_f64(&self.1, prec)?))
    }

    /// The number in double-double, unless it is out of range
    pub(super) fn to_dd(&self, prec: i32) -> Option<ComplexDd> {
        Some(ComplexDd(fixed::to_dd(&self.0, prec)?, fixed::to_dd(&self.1, prec)?))
    }

    /// Bit length of the larger component magnitude
    fn bits(&self) -> u64 {
        self.0.bits().max(self.1.bits())
    }
}

/// F and F' at 1/2 by the Maclaurin series
fn seed([a, b, c]: [f64; 3], grid: &[BigInt; 3], prec: i32, terms: &mut u64) -> Option<(Fix, Fix)> {
    let unit = BigInt::from(1) << prec;
    let [mut ak, mut bk, mut ck] = grid.clone();
    // The term is m 2^e on the grid, with m kept to prec bits so that terms below the grid can grow
    // again past the pole of c.
    let (mut m, mut e) = (unit.clone(), 0);
    let (mut f, mut d) = (unit.clone(), BigInt::ZERO);
    for k in 1..=HYP2F1_MAXITER {
        *terms = terms.checked_sub(1)?;
        // The ratio (a+k-1)(b+k-1)/((c+k-1)k) times z = 1/2
        let den = (&ck * k) << (prec + 1);
        (den.bits() > 0).then_some(())?;
        m = &m * &ak * &bk / den;
        let excess = m.bits() as i32 - prec;
        m = shift(m, -excess);
        e += excess;
        let t = shift(m.clone(), e);
        f += &t;
        d += &t * k;
        for x in [&mut ak, &mut bk, &mut ck] {
            *x += &unit;
        }
        // Once every factor is positive, the later term ratios for z F' are at most theta, which
        // bounds the tail by the rounding of the terms so far.
        let j = k as f64;
        let theta =
            0.5 * ((a + j) / (j + 1.0)).max(1.0) * ((b + j) / (c + j)).max(1.0) * (j + 1.0) / j;
        let tail = f64::from(prec + e) + (theta / (1.0 - theta)).log2();
        let positive = a + j > 0.0 && b + j > 0.0 && c + j > 0.0;
        if m.bits() == 0 || positive && theta < 1.0 && tail <= j.log2() {
            let zero = BigInt::ZERO;
            return Some((Fix(f, zero.clone()), Fix(d << 1u8, zero)));
        }
    }
    None
}

/// F and F' at q from those at p by the Taylor series of DLMF 15.10.1, as in
/// continuation::taylor_step
fn step(
    [a, b, c]: [f64; 3],
    [pa, pb, pc]: &[BigInt; 3],
    prec: i32,
    [p, q]: [C64; 2],
    (f, fp): (Fix, Fix),
    terms: &mut u64,
) -> Option<(Fix, Fix)> {
    let one = BigInt::from(1) << prec;
    let x = Fix::point(p, prec);
    let mut h = Fix::point(q, prec);
    h.sub(&x);
    (h.bits() > 0).then_some(())?;
    let g = h.div(&x.mul(&Fix(&one - &x.0, -&x.1), prec), prec);
    // e_(k+2) (k+1)(k+2) = (a+k)(b+k) u e_k - (k+1)(v k + s) e_(k+1), with u (a+k)(b+k) and v k + s
    // updated by exact additions.
    let u = g.mul(&h, prec);
    let v = g.mul(&Fix(&one - (&x.0 << 1u8), -(&x.1 << 1u8)), prec);
    let upper = pa + pb + &one;
    let t = x.scale(&upper, prec);
    let mut vk = g.mul(&Fix(pc - t.0, -t.1), prec);
    let mut uk = u.scale(&shift(pa * pb, -prec), prec);
    let mut du = u.scale(&upper, prec);
    let u2 = u.clone().times(2);
    // For k > -a, -b the bound theta below on the term ratios does not increase with k.
    let r = (q - p).norm() / (p * (1.0 - p)).norm();
    let (un, vn) = (r * (q - p).norm(), r * (1.0 - 2.0 * p).norm());
    let sn = r * (c - (a + b + 1.0) * p - 2.0 * (1.0 - 2.0 * p)).norm();
    let (mut e0, mut e1) = (f, fp.mul(&h, prec));
    // With partial sums S_j, the sum of j e_j up to j = k is k S_k - S_0 - ... - S_(k-1).
    let mut partials = e0.clone();
    let mut sum = e0.clone();
    sum.add(&e1);
    for k in 0..HYP2F1_MAXITER {
        *terms = terms.checked_sub(1)?;
        let next = k + 2;
        let n = (k + 1) * next;
        let re = &uk.0 * &e0.0 - &uk.1 * &e0.1 - (&vk.0 * &e1.0 - &vk.1 * &e1.1) * (k + 1);
        let im = &uk.0 * &e0.1 + &uk.1 * &e0.0 - (&vk.0 * &e1.1 + &vk.1 * &e1.0) * (k + 1);
        let e2 = Fix(shift(re, -prec) / n, shift(im, -prec) / n);
        partials.add(&sum);
        sum.add(&e2);
        uk.add(&du);
        du.add(&u2);
        vk.add(&v);
        (e0, e1) = (e1, e2);
        let k = k as f64;
        if e0.bits() != 0 || e1.bits() != 0 || a + k <= 0.0 || b + k <= 0.0 {
            continue;
        }
        let alpha = un * ((a + k) / (k + 1.0)).max(1.0) * ((b + k) / (k + 2.0)).max(1.0);
        let theta = alpha + vn + sn / (k + 2.0);
        if theta < 1.0 {
            let mut derivative = sum.clone().times(next);
            derivative.sub(&partials);
            return Some((sum, derivative.div(&h, prec)));
        }
    }
    None
}

/// The steps [p, q] of the path 1 - z = exp(L) from 1/2 to z, with L linear in the path parameter
fn path(z: C64) -> impl Iterator<Item = [C64; 2]> {
    // Take the argument of 1 - z on the lip of a real target.
    let delta = (1.0 - z).ln() + LN_2;
    let (mut s, mut p) = (0.0, c64(0.5, 0.0));
    iter::from_fn(move || {
        (s < 1.0).then(|| {
            // Bound |h| by TAYLOR_STEP_RATIO times the distance to 0 and 1, to first order.
            let distance = p.norm().min((1.0 - p).norm());
            s += TAYLOR_STEP_RATIO * distance / (delta.norm() * (1.0 - p).norm());
            let q = if s < 1.0 {
                1.0 - 0.5 * (delta * s).exp()
            } else {
                z
            };
            let step = [p, q];
            p = q;
            step
        })
    })
}

/// F at z by binary64 Taylor steps along `path`, from Maclaurin sums of F and F' (DLMF 15.5.1)
fn probe(params @ [a, b, c]: [f64; 3], z: C64) -> Option<C64> {
    let half = c64(0.5, 0.0);
    let (f, _) = continuation::maclaurin(params, half)?;
    let (g, _) = continuation::maclaurin([a + 1.0, b + 1.0, c + 1.0], half)?;
    let (mut x, mut scale) = continuation::normalized([f, g * (a * b / c)]);
    let mut terms = TAYLOR_MAX_TERMS;
    for [p, q] in path(z) {
        let ([next], _, left) = continuation::taylor_step(params, p, q - p, [x], terms)?;
        let (next, shift) = continuation::normalized(next);
        (x, scale, terms) = (next, scale + shift, left);
    }
    Some(x[0].ldexp(scale))
}

/// F at z, continued from 1/2 along `path`, with the bits of F on the grid
fn continue_from_half(params: [f64; 3], z: C64, prec: i32) -> Option<(ScaledC64, u64)> {
    let mut terms = TAYLOR_MAX_TERMS;
    let grid = params.map(|x| Fix::point(c64(x, 0.0), prec).0);
    let mut pair = seed(params, &grid, prec, &mut terms)?;
    let mut exponent = 0;
    for [p, q] in path(z) {
        // Rescale the larger of F and F' to one, so that the grid is relative to the solution.
        let scale = pair.0.bits().max(pair.1.bits()) as i32 - prec;
        exponent += scale;
        let pair_scaled = (pair.0.shift(-scale), pair.1.shift(-scale));
        pair = step(params, &grid, prec, [p, q], pair_scaled, &mut terms)?;
    }
    let f = pair.0;
    let bits = f.bits();
    let mantissa = f.to_c64(bits as i32)?;
    let exponent = f64::from(exponent + bits as i32 - prec);
    Some((ScaledC64 { mantissa, exponent }, bits))
}

/// F(a, b; c; z) by fixed-point continuation, at increasing precision until two runs agree, given
/// an approximation to estimate the loss of a binary64 run
#[cold]
fn evaluate(params @ [a, b, _]: [f64; 3], z: C64, estimate: Estimate) -> Option<ScaledC64> {
    // Both upper factors must be positive by the last Taylor iteration.
    (a.min(b) > 1.0 - HYP2F1_MAXITER as f64).then_some(())?;
    // Leave two significands on the grid for each parameter and for a*b, even if the product
    // underflows in binary64.
    let [da, db, dc] = params.map(|x| (1 - frexp_f64(x).1).max(0));
    let mut prec = (da + db).max(dc) + 2 * DIGITS;
    (prec + DIGITS <= MAX_PREC).then_some(())?;
    // A run lost about its precision plus log2 of its relative error. Start with two significands
    // beyond the loss of the binary64 run.
    if estimate.resolved()
        && let Some(f) = probe(params, z)
    {
        let lost = f64::from(DIGITS) + ((f - estimate.value) / estimate.value).norm().log2();
        if lost.is_finite() {
            prec = prec.max(lost as i32 + 2 * DIGITS);
        }
    }
    let mut last = None;
    while prec <= MAX_PREC {
        let (value, bits) = continue_from_half(params, z, prec)?;
        let Some((old, old_prec)) = last.replace((value, prec)) else {
            prec += DIGITS;
            continue;
        };
        // (at the scale of the value, as it can over- or underflow)
        let old = old.mantissa.ldexp((old.exponent - value.exponent) as i32);
        let error = ((value.mantissa - old) / value.mantissa).norm();
        if bits > u64::from(2 * f64::MANTISSA_DIGITS) && error <= f64::EPSILON {
            return Some(value);
        }
        // Rerun with one more significand, or with two beyond the loss of the last run, or at
        // double precision without a finite estimate.
        let lost = f64::from(old_prec) + error.log2();
        prec = if lost.is_finite() {
            (lost as i32 + 2 * DIGITS).max(prec + DIGITS)
        } else {
            2 * prec
        };
    }
    None
}

/// Whether a large term of F overflows: that in (1 - z)^(c - a - b) (DLMF 15.8.4) if |1 - z| < 1,
/// else the leading one for large z (15.8.2)
pub(super) fn leading_overflows([a, b, c]: [f64; 3], z: C64) -> bool {
    let term = if (1.0 - z).norm() < 1.0 {
        let d = Dd::new(c) - a - b;
        gamma_ratio([c.into(), -d], [a, b].map(Dd::new)) * one_minus_z_pow(z, d.hi)
    } else {
        let (lo, hi) = (a.min(b), a.max(b));
        // (Γ(hi - lo) is at least about 1 for hi - lo < 1, where the two terms can cancel. For
        // equal ones a logarithm replaces it, DLMF 15.8.8.)
        gamma_ratio([c, (hi - lo).max(1.0)].map(Dd::new), [hi, c - lo].map(Dd::new))
            * neg_z_pow(z, -lo)
    };
    term.to_c64().norm().is_infinite()
}

/// F(a, b; c; z) by fixed-point continuation, given an estimate that has lost half the significand
/// but does not underflow, for Re z >= 1/2, where `path` keeps its distance to 0
pub(super) fn continued(params: [f64; 3], z: C64, estimate: Estimate) -> Option<Estimate> {
    let lost = !(estimate.accurate() || estimate.value == C64::ZERO);
    let in_range = z != C64::ONE && z.re >= 0.5;
    // Larger parameters need too long a grid.
    let bounded = params.iter().all(|x| x.abs() < HYP2F1_MAXITER as f64);
    let value = (lost && in_range && bounded && !leading_overflows(params, z))
        .then(|| evaluate(params, z, estimate))??
        .to_c64();
    value.is_finite().then(|| Estimate::within_epsilon(value))
}

/// F(a, b; c; z) by the connection at 1 - z (DLMF 15.8.4) or 1/z (15.8.2), if its estimated
/// relative error is below 2 eps, of which one is for rounding the result
fn connection(params: [f64; 3], z: C64) -> Option<ScaledC64> {
    // Sums such as c - a - b + k of multiples of GRID below 4 HYP2F1_MAXITER are exact in
    // double-double, also next to a pole.
    const GRID: f64 = (4 * HYP2F1_MAXITER).next_power_of_two() as f64 * EPSILON_SQ;
    let exact = |x: f64| x.abs() < HYP2F1_MAXITER as f64 && (x / GRID).fract() == 0.0;
    params.into_iter().all(exact).then_some(())?;
    let [a, b, c] = params.map(Dd::new);
    let (w, r) = (1.0 - z, z.norm());
    // Try the smaller of 1 - z, which is exact here (Sterbenz), and 1/z first.
    if z.re >= 0.5
        && w.norm() < r.recip()
        && let Some((value, error)) = hyp2f1_at_offset([a, c - b, c], w)
        && error < 2.0 * f64::EPSILON
    {
        return Some(value.into());
    }
    // At the limiting ratio 1/r, expect double-double precision within the series retry budget.
    (r.powi(-(SERIES_RETRY_MAXITER as i32)) <= EPSILON_SQ).then_some(())?;
    // As in hyp2f1_inverse, allow one binary64 series' worth of grid bits per pass.
    let budget = HYP2F1_MAXITER as i32 * DIGITS;
    let check = fixed_series::inverse([a, b, c], z, Some(budget))?;
    (check.relative_error() < 2.0 * f64::EPSILON).then(|| check.value.into())
}

/// The estimate, but for finite parameters with 0 < |1 - z| < 1, if its relative error may exceed
/// HYP2F1_ETHRESH, a `connection` or the fixed-point continuation in each part that differs by more
/// than twice the estimated error. A part that overflows becomes infinite only if it exceeds that
/// error.
pub(super) fn replace_inaccurate(params: [f64; 3], z: C64, estimate: Estimate) -> Estimate {
    let value = estimate.value;
    let r = (1.0 - z).norm();
    // Unlike in xsf, check by a connection before continuing in fixed point.
    if r > 0.0 && r < 1.0 && params.iter().all(|x| x.is_finite()) && estimate.exceeds(1.0) {
        let check = connection(params, z).or_else(|| evaluate(params, z, estimate));
        check.map_or(estimate, |f| {
            let error = f64::EPSILON * f.mantissa.norm();
            // Compare at the scale of f, as its parts and their error can overflow.
            let part = |old: f64, m: f64| {
                let new = ldexp_sat(m, f.exponent);
                let resolved = new.is_finite() || m.abs() > error;
                if resolved && separated(ldexp_sat(old, -f.exponent), m, error) {
                    new
                } else {
                    old
                }
            };
            let value = c64(part(value.re, f.mantissa.re), part(value.im, f.mantissa.im));
            Estimate::within_epsilon(value)
        })
    } else {
        estimate
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_hyp2f1_fixed_ode_connection() {
        // Arb at the binary64 inputs, near an integer excess and at one (only 1/z applies).
        for (params, z, expected) in [
            (
                [-2.25, -3.5, -6.751],
                c64(0.95, 0.01),
                [0.186_242_630_127_427_9, 0.000_454_801_134_942_559_74],
            ),
            (
                [-53.25, -42.5, -96.75],
                c64(1.5, 0.125),
                [-1.154_990_255_066_005_4e-18, 9.565_600_134_876_181e-19],
            ),
        ] {
            let value = connection(params, z).unwrap().to_c64();
            xsref::assert_close([value.re, value.im], expected, 1e-15, (params, z));
        }
    }

    #[test]
    fn test_hyp2f1_fixed_ode_replace_inaccurate() {
        let missing = C64::NAN.into();
        let rough = Estimate {
            value: c64(-20.96, 0.0),
            error: 0.01,
        };
        let one = Estimate {
            value: C64::ONE,
            error: 0.001,
        };
        let accurate = Estimate {
            value: c64(0.5 + 1e-13, 0.0),
            error: 2e-13,
        };
        let h = crate::utils::pow2(-64);
        for (params, z, estimate, expected) in [
            // Arb references, with and without a usable estimate.
            (
                [5.2, -56.7, -168.6],
                c64(1.32, -0.91),
                missing,
                [-9.183_089_320_202_665, -6.869_935_003_220_387],
            ),
            ([1.0, 1.0, -0.5], c64(0.6, 0.0), rough, [-20.958_707_146_502_15, 0.0]),
            // Near a zero of 1 - 2z, two grids agree before enough bits remain.
            ([-1.0, -1.0, -0.5], c64(0.5, h), missing, [0.0, -2.0 * h]),
            // The probe agrees exactly for a constant solution.
            ([0.0, 1.0, -0.5], c64(0.6, 0.0), one, [1.0, 0.0]),
            // Keep the estimate at the Maclaurin, Taylor and precision limits.
            ([1.0, 1.0, -3000.5], c64(0.25, 0.0), one, [1.0, 0.0]),
            ([-1.0, 1.0, -16384.0], c64(0.5625, 0.0), one, [1.0, 0.0]),
            ([-1.0, -1.0, -0.5625], c64(0.5625, 0.0), Estimate { error: 1.0, ..one }, [1.0, 0.0]),
            // An accurate estimate needs no replacement.
            ([-1.0, -1.0, -0.5], c64(0.25, 0.0), accurate, [accurate.value.re, 0.0]),
        ] {
            let value = replace_inaccurate(params, z, estimate).value;
            xsref::assert_close([value.re, value.im], expected, 1e-15, (params, z));
        }
    }
}
