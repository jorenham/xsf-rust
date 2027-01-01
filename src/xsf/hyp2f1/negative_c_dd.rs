//! Double-double continuation and parameter shifts, with fixed-point Pfaff summation.

use core::f64::consts::{LN_2, SQRT_2};

use num_bigint::BigInt;

use super::{
    C64, HYP2F1_EPS, HYP2F1_MAXITER, OUTWARD,
    estimate::CONTINUED_ROUNDOFF,
    gamma_ratio::{difference_error, pole_rounding},
    inverse, power,
};
use crate::consts::{EPSILON_SQ, LN_EPSILON, SQRT_EPSILON};
use crate::ext::fixed;
use crate::utils::{integer_distance, pow2};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, ldexp_f64};
use crate::xsf::complex::Num;
use crate::xsf::exp::cexpm1;
use crate::xsf::log::clog1p;
use crate::xsf::phase::Quadrant;
use crate::xsf::specfun::ComplexDd as Z;

const ONE: Z = Z(Dd::ONE, Dd::ZERO);
// Allow one DD rounding unit per real operation in the complex seed update.
const TOL: f64 = 16.0 * EPSILON_SQ;
// Split the extra significand bits equally between truncation and cancellation. An exponential
// series of phase length L cancels by at most exp(2L), so allow 2L = -log(sqrt(epsilon)).
const PHASE: f64 = (f64::MANTISSA_DIGITS - 1) as f64 * LN_2 / 4.0;
// Leave a quarter of the binary exponent range for D and the Taylor coefficients near overflow.
const HALF: i32 = f64::MAX_EXP / 2;
const SCALE_EXP: i32 = HALF / 2;
const SCALE: f64 = pow2(SCALE_EXP);
// Use the DD series budget of near_one::gauss_dd for path increments.
const MAX_STEPS: usize = 4 * HYP2F1_MAXITER as usize;
// The bound on |w| in finish.
const FINISH_RADIUS: f64 = 3.0;

fn point(x: f64, y: f64) -> Z {
    Z(Dd::new(x), Dd::new(y))
}

fn inv(z: Z) -> Z {
    Z(z.0, -z.1).scale(Dd::ONE / (z.0 * z.0 + z.1 * z.1))
}

fn norm(z: Z) -> f64 {
    C64::from(z).l1_norm()
}

// Unlike in xsf, sum both F and D = z F' in DD (DLMF 15.2.1).
fn seed(a: f64, b: Dd, t: Dd, z: Z) -> Option<((Z, Z), f64, f64)> {
    // Subtracting ordinary F values to form D can erase the contribution of a tiny a.
    let start = ONE * SCALE.recip();
    let (mut f, mut d, mut term) = (start, Z::default(), start);
    let radius = C64::from(z).norm() * OUTWARD;
    let mut mass = 0.0;
    for j in 0..HYP2F1_MAXITER {
        let k = j as f64;
        let m = k + 1.0;
        let ab = (Dd::new(a) + k) * (b + k);
        term = (term * z).scale(ab.quick_div((t + k) * Dd::new(m)));
        f = f + term;
        d = d + term.scale(Dd::new(m));
        if !norm(f).is_finite() || !norm(term).is_normal() {
            break;
        }
        let last = norm(term) * m;
        mass += last;
        let tol = TOL * norm(d).min(norm(f));
        if last <= tol && t + m > 0.0 {
            // From m on, the ratio for D majorizes that for F. Bound the factors (a+m)/m and
            // (b+m)/(t+m) by their current values or their limits at infinity.
            let rho = radius * (1.0 + a.max(0.0) / m) * ((b + m).hi / (t + m).hi).abs().max(1.0);
            // The geometric bound uses Euclidean lengths. Convert the tail back to the L1 norm.
            if SQRT_2 * last * rho <= tol * (1.0 - rho) {
                return Some(((f, d), mass, m));
            }
        }
    }
    None
}

// Unlike in xsf, continue by the ODE in DD (DLMF 15.10.1). As in continuation::taylor_step, advance
// the terms F^(k)(p) h^k/k!, retaining the full displacement and parameters here.
fn step(a: f64, b: f64, t: Dd, p: Z, q: Z, (mut f, mut d): (Z, Z)) -> Option<(Z, Z)> {
    let h = q + p * -1.0;
    if norm(h) == 0.0 {
        return Some((f, d));
    }
    let g = h * inv(p * (ONE + p * -1.0));
    let u = g * h;
    let v = g * (ONE + p * -2.0);
    let s = g * (Z(t, Dd::ZERO) + p.scale(-(Dd::new(a) + b + 1.0)));
    // At negative t the solution proportional to z^(1-t) can amplify local errors on the way out.
    let tol = if t.hi < 0.0 {
        TOL
    } else {
        f64::EPSILON * SQRT_EPSILON
    };
    let mut prev = f;
    let mut term = d * h * inv(p);
    f = f + term;
    d = term;
    for i in 0..HYP2F1_MAXITER {
        let k = i as f64;
        let ab = (Dd::new(a) + k) * (Dd::new(b) + k);
        let vs = s + v.scale(Dd::new(k));
        let next = ((u * prev).scale(ab) + (vs * term).scale(Dd::new(-(k + 1.0))))
            .scale(Dd::ONE.quick_div(Dd::new((k + 1.0) * (k + 2.0))));
        f = f + next;
        d = d + next.scale(Dd::new(k + 2.0));
        if !norm(f).is_finite() {
            break;
        }
        if (norm(next) + norm(term)) * (k + 2.0) <= tol * norm(d).min(norm(f)) {
            return Some((f, d * q * inv(h)));
        }
        (prev, term) = (term, next);
    }
    None
}

// Follow 1 - (1-z)^s so that the exponential factor (1-z)^(-b) grows monotonically. Intermediate
// centers are arbitrary f64 points. Only the last one has to equal z. Return the pair with the
// binary exponent of its scale.
fn positive(a: f64, b: f64, t: Dd, z: Z) -> Option<((Z, Z), i32)> {
    // Both large uppers can give initial growth like sum (ab z)^k/(k!)^2, bounded in that model by
    // exp(2 sqrt(ab r)). Allow twice PHASE at the seed, which spans two increments. For t >= a,
    // |(a)_k/(t)_k| decreases from k = 1 on, leaving at most binomial growth.
    let mut rate = ((a + b + 1.0) / PHASE).max(4.0);
    if t < a {
        rate = rate.max(2.0 * a * b / (PHASE * PHASE));
    }
    if C64::from(z).norm() * rate <= 2.0 {
        return seed(a, b.into(), t, z).map(|s| (s.0, SCALE_EXP));
    }
    let log = clog1p(-C64::from(z));
    // For t >= a, exp(L) loses (|L| - Re L)/ln(2) bits with L = -b log(1-z). For t > 1, the arc
    // seed lies on |1-z| = 1, so Re L = 0 and no steps are saved. Keep each step small enough that
    // |h/(1-p)| <= exp(1/4)-1 < 1/2 and allow at least two increments after the seed.
    let length = log.norm();
    let steps = if t >= a && t <= 1.0 {
        ((length + log.re) * rate).max(4.0 * length)
    } else {
        length * rate
    };
    let steps = steps.ceil().max(4.0);
    if steps > MAX_STEPS as f64 {
        return None;
    }
    let path = |j| {
        let p = -cexpm1(log * (j / steps));
        point(p.re, p.im)
    };
    let mut j = 2.0;
    let mut p = path(j);
    let mut pair = seed(a, b.into(), t, p)?.0;
    let mut exponent = SCALE_EXP;
    let mut budget = MAX_STEPS;
    while j < steps {
        budget = budget.checked_sub(1)?;
        // Near zero the other solution behaves like p^(1-t). Limit the phase t |h/p| ~ t Δj/j to
        // control the growth of its Taylor coefficients in the first steps.
        j += (PHASE * j / t.hi).min(1.0);
        let q = if j >= steps { z } else { path(j) };
        pair = step(a, b, t, p, q, pair)?;
        // Keep the DD rounding units of F normal.
        if norm(pair.0) < f64::MIN_POSITIVE / EPSILON_SQ {
            pair = (pair.0.ldexp(SCALE_EXP), pair.1.ldexp(SCALE_EXP));
            exponent -= SCALE_EXP;
        }
        p = q;
    }
    Some((pair, exponent))
}

fn ratio(p: Z) -> Z {
    p * inv(ONE + p * -1.0)
}

/// Raise c-b at w = z/(z-1) for b < 0, or b at z otherwise. Seed both at w with the Pfaff power
/// factored out, starting within one of max(c, 0).
pub(super) fn shifted(a: f64, b: f64, c: f64, target: C64) -> Option<C64> {
    let upper = if b < 0.0 { Dd::new(c) - b } else { Dd::new(b) };
    let n = (upper - c.max(0.0)).hi.floor();
    let t = upper - n;
    let floor = f64::MIN_POSITIVE * SCALE;
    if n < 1.0 || t <= 0.0 || target.norm() < floor || correction(a, target).abs() < floor {
        return None;
    }
    let z = point(target.re, target.im);
    let base = ONE + z * -1.0;
    let h = inv(base);
    let w = z * h * -1.0;
    let q = if b < 0.0 { t } else { Dd::new(c) - t };
    let ((mut f, mut d), mut md, m) = seed(a, q, c.into(), w)?;
    // h = 1/(1-x), g = axh for x = w or z. Transform D = x F' by the chain rule at z.
    let (h, g) = if b < 0.0 { (base, z * -a) } else { (h, w * -a) };
    let (rh, rg) = (C64::from(h).norm(), C64::from(g).norm());
    let mut mf = SCALE.recip() + md;
    if b > 0.0 {
        d = h * d + g * f;
        md = rh * md + rg * mf;
    }
    // DLMF 15.2.1 gives F_(u+1) = F_u + D_u/u. Eliminate F'' by DLMF 15.10.1 for D_(u+1). Propagate
    // absolute sums for both, starting with the sum of k |term_k| for D.
    for j in 0..n as usize {
        let u = t + j as f64;
        let inv = Dd::ONE / u;
        let r = (u - c + 1.0) * inv;
        f = f + d.scale(inv);
        d = g * f + (h * d).scale(r);
        mf += md * inv.hi.abs();
        md = rg * mf + rh * r.hi.abs() * md;
    }
    // Budget one DD update per term and shift, resolving the correction to one too.
    let tol = f64::EPSILON * norm(f).min(norm(f + ONE * -SCALE.recip()));
    (TOL * (n + m) * mf <= tol).then_some(())?;
    Some(finish(base, a, f, f64::from(SCALE_EXP)))
}

/// Scale of the correction to one, or its imaginary part off the real axis.
fn correction(a: f64, z: C64) -> f64 {
    if z.is_real() { a } else { a * z.im }
}

/// Term count and fractional bits for the Pfaff series with a > -1 (DLMF 15.2.1).
fn series_grid(a: f64, b: f64, c: f64, z: C64) -> Option<(i32, i32)> {
    let limit = i32::try_from(MAX_STEPS).ok()?;
    // Keep two words at the scale of a small imaginary correction.
    let scale = correction(a, z);
    scale.is_normal().then_some(())?;
    let goal = 2.0 * f64::from(f64::MANTISSA_DIGITS) - scale.abs().log2().min(0.0);
    let r = (z / (z - 1.0)).norm() * OUTWARD;
    let q = Dd::new(c) - b;
    let (mut peak, mut term) = (0.0_f64, 0.0);
    for n in 1..=limit {
        let m = f64::from(n);
        let k = m - 1.0;
        // Beyond the pole, each ratio is bounded by its current magnitude or its limit of one.
        let upper = (q + k).hi;
        let ratio = upper / (c + k);
        let numerator = (a + k).abs();
        let factor = r * numerator / m * ratio.abs();
        (upper == 0.0 || factor.is_normal()).then_some(())?;
        term += factor.log2();
        let bound = r * (numerator / m).max(1.0) * ratio.abs().max(1.0);
        if upper == 0.0 || (c + k > 0.0 && bound < 1.0 && term < (1.0 - bound).log2() - goal) {
            // Each Horner rounding costs at most sqrt(2) grid units times its prefix magnitude. Two
            // guard bits cover sqrt(2) and rounding in the log estimate of n * max |term|.
            let prec = (goal + peak + m.log2()).ceil() as i32 + 2;
            return (prec <= limit).then_some((n, prec));
        }
        peak = peak.max(term);
    }
    None
}

/// Exact rational term ratios at w = z/(z-1), rounding only the Horner steps.
#[cold]
pub(super) fn fixed_sum(a: f64, b: f64, c: f64, z: C64) -> Option<C64> {
    let (n, prec) = series_grid(a, b, c, z)?;
    // For z = (x + i y)/2^e, give Horner the numerator of w and divide by |2^e - x - i y|^2 in the
    // coefficient ratio. The common shift of b and c cancels in (c-b+k)/(c+k).
    let (x, y, e) = fixed::pair(z.re, z.im);
    let d = (BigInt::ONE << e) - &x;
    let yy = &y * &y;
    let norm = &d * &d + &yy;
    let w = (yy - &x * &d, -(y << e), 0);
    let (numerator, _, ea) = fixed::pair(a, 0.0);
    let (b, c, ec) = fixed::pair(b, c);
    let (re, im) = fixed::horner(n, prec, w, |j| {
        let u = &c + (BigInt::from(j - 1) << ec);
        let v = &numerator + (BigInt::from(j - 1) << ea);
        (v * (&u - &b), (&norm * u * j) << ea)
    });
    // Allow one word of absolute accuracy to be lost to a small result.
    let bits = re.bits().max(im.bits()) as i32;
    let scale = bits - prec;
    (scale > -f64::MANTISSA_DIGITS.cast_signed()).then_some(())?;
    let sum = Z(fixed::to_dd(&re, bits)?, fixed::to_dd(&im, bits)?);
    Some(finish(ONE + point(-z.re, -z.im), a, sum, f64::from(scale))).filter(|v| v.is_finite())
}

// Unlike in xsf, lower c by F_u = F_(u+1) + D_(u+1)/u (DLMF 15.2.1).
fn lower(a: f64, b: f64, u: Dd, w: Z, (f, d): (Z, Z)) -> (Z, Z) {
    // Eliminating F'' by DLMF 15.10.1 gives D_u = w (ab F + (a+b-u) D) / u with w = p/(1-p).
    let h = Dd::ONE / u;
    (f + d.scale(h), (w * (f.scale(Dd::new(a) * b) + d.scale(Dd::new(a) + b - u))).scale(h))
}

// Unlike in xsf, keep b|p| proportional to the shift on the radial path.
fn radial(a: f64, b: f64, c: f64, z: Z, n: usize, start: usize) -> Option<C64> {
    // At fixed z the shifted F can grow and then decay by hundreds of digits.
    let center = |j| z * ((n + start - j) as f64 / (n + start) as f64);
    let mut p = center(n);
    let (mut pair, exponent) = positive(a, b, Dd::new(c) + n as f64, p)?;
    for j in (0..n).rev() {
        let u = Dd::new(c) + j as f64;
        let q = center(j);
        pair = step(a, b, u, p, q, lower(a, b, u, ratio(p), pair))?;
        p = q;
    }
    Some(C64::from(pair.0).ldexp(exponent))
}

/// Multiply a sum scaled by 2^scale by w^(-b) for 0 < |w| < FINISH_RADIUS off the negative axis.
fn finish(w: Z, b: f64, sum: Z, scale: f64) -> C64 {
    let n = b.round();
    let (power, exponent) = power::integer_power(w, -n);
    // Halving |w| < 3 keeps the atan2 coordinates within 2. With |arg w| < pi and |n-b| <= 1/2, the
    // halved angle is within pi/4.
    let half = w * 0.5;
    let frac = 0.5 * (n - b);
    let (cos, sin) = Quadrant::Zero.cos_sin_dd(half.1.atan2(half.0) * frac);
    let magnitude = ((w.0 * w.0 + w.1 * w.1).log() * frac).exp();
    let power = power * (Z(cos, sin) * Z(cos, sin)).scale(magnitude);
    C64::from(power * sum).ldexp((exponent + scale) as i32)
}

// Unlike in xsf, use F(a,b;a;z) = (1-z)^(-b) as an exact seed (DLMF 15.4.6). Keep it factored out
// throughout lowering so continuation cannot introduce a second solution.
fn terminating(a: f64, b: f64, c: f64, z: Z, degree: usize) -> C64 {
    let base = ONE + z * -1.0;
    let w = z * inv(base);
    let mut exponent = 0.0;
    let mut pair = (ONE, w * b);
    for j in (0..degree).rev() {
        if norm(pair.0).max(norm(pair.1)) > pow2(HALF) {
            pair = (pair.0.ldexp(-HALF), pair.1.ldexp(-HALF));
            exponent += f64::from(HALF);
        }
        pair = lower(a, b, Dd::new(c) + j as f64, w, pair);
    }
    finish(base, b, pair.0, exponent)
}

/// For r < 2, estimate roundoff in the base and logarithm of the Euler power and in recovering a
/// from c-a. As in continuation::check, model series growth by exp(b |z|). A tiny ordinate can also
/// disappear in a rotation. Outside the unit disk, rounding 1+b-c can swamp the distance to a pole
/// of c. For r >= 2, only count the rounding of c-a and a-b near poles of the 1/z connection, and
/// its growth for a small a.
pub(super) fn needed(a: f64, b: f64, c: f64, z: C64, r: f64) -> bool {
    if r >= 2.0 {
        // (DLMF 15.8.2, but `inverse_limit` keeps the rounding error of c-a, and has no pole at an
        // integer a-b)
        let gap = a - b;
        let complements = difference_error(c, a).max(difference_error(c, b));
        let poles = if integer_distance(gap) >= HYP2F1_EPS {
            difference_error(c, a) + pole_rounding(gap)
        } else if complements.is_infinite() {
            // Rounding would end the Euler series.
            complements
        } else {
            0.0
        };
        // The error estimate of the 1/z series does not resolve the part of F proportional to a
        // small a. Model its growth by the singular factor at 1/r, where both have excess c-a-b.
        let unresolved = f64::EPSILON * c.abs() > CONTINUED_ROUNDOFF * a.abs();
        let growth = (c - a - b) * (-r.recip()).ln_1p();
        return poles > CONTINUED_ROUNDOFF
            || unresolved && growth > (CONTINUED_ROUNDOFF / f64::EPSILON).ln();
    }
    let rounding = 2.0 * (a + b - c).abs() + ((a - c) / a).abs();
    f64::EPSILON * rounding > CONTINUED_ROUNDOFF
        || b * r > -LN_EPSILON
        || (r >= 1.0 && f64::EPSILON * (1.0 + b - c) > CONTINUED_ROUNDOFF * integer_distance(c))
        || (!z.is_real() && z.im.abs() < f64::EPSILON * r)
}

/// Whether the seed of [`evaluate`] has a + k > 0 for k >= 1 and a growing (1-z)^(-b)
pub(super) fn applies(a: f64, b: f64, c: f64) -> bool {
    c < 0.0 && a > -1.0 && b > 0.0
}

/// F(a, b; c; `target`) in double-double by lowering c, for a <= b that [`applies`] and r = |z|
pub(super) fn evaluate(a: f64, b: f64, c: f64, mut target: C64, r: f64) -> Option<C64> {
    let floor = f64::MIN_POSITIVE * SCALE;
    // The reciprocal in step squares |p (1-p)|, which grows like |p|^2.
    if a.abs() < floor
        || !(floor..SCALE).contains(&r)
        || -c >= HYP2F1_MAXITER as f64
        || !(a + b).is_finite()
    {
        return None;
    }
    // Only below the branch point does a real target imply a real result.
    if target.is_real() && target.re >= 1.0 {
        return None;
    }
    // Unlike in xsf, preserve the linear imaginary correction through the scaled seed. Limit the
    // enlarged displacement relative to both singularities, allowing for the local exponents.
    let tiny = target.re > 0.0 && !target.is_real() && target.im.abs() < floor;
    if tiny {
        target.im = ldexp_f64(target.im, HALF);
        if (a + b + 1.0 - c) * target.im.abs() > SQRT_EPSILON * target.re.min(1.0 - target.re) {
            return None;
        }
    }
    // Unlike in xsf, retry failed lowering with fixed-point Pfaff (DLMF 15.8.1).
    let mut value = transport(a, b, c, target, r).or_else(|| {
        // Re z < 1/2 gives |z/(z-1)| < 1. For |1-z| > 1, factoring out (1-z)^(-b) leaves the larger
        // sum. Keep both uppers within the series budget and |1-z| within the range of finish.
        let radius = (1.0 - target).norm();
        (a >= 1.0 && b < HYP2F1_MAXITER as f64 && target.re < 0.5 && radius < FINISH_RADIUS)
            .then_some(())?;
        fixed_sum(b, a, c, target)
    })?;
    if target.is_real() {
        value.im = 0.0;
    } else if tiny {
        value.im = ldexp_f64(value.im, -HALF);
    }
    value.is_finite().then_some(value)
}

fn transport(a: f64, b: f64, c: f64, target: C64, r: f64) -> Option<C64> {
    let z = point(target.re, target.im);
    let n = (-c).ceil();
    let from_cut = r >= 2.0;
    // Below the scale of the lower parameter the exponential solution can shrink again.
    let recessive = (a + b) * r < -c;
    // Compare the first two subdivisions with initial |h/p| = 1/start <= 1/2. Different seeds
    // change the amplification of errors in the second solution but can share a common error.
    let retry = || {
        if !recessive || from_cut {
            return None;
        }
        let f = radial(a, b, c, z, n as usize, 2)?;
        let g = radial(a, b, c, z, n as usize, 3)?;
        ((f - g).norm() <= f64::EPSILON * f.norm()).then_some(f)
    };
    let degree = Dd::new(a) - c;
    if !from_cut && degree.is_integer() && degree.hi <= HYP2F1_MAXITER as f64 {
        return if recessive {
            retry()
        } else {
            Some(terminating(a, b, c, z, degree.hi as usize))
        };
    }
    if super::is_neg_int(c - a) || super::is_neg_int(c - b) {
        return None;
    }
    // Unlike in xsf, interleave Taylor steps and lowering outside |1-z| = 1.
    let outside = from_cut || target.re < 0.5 * r * r;
    // Rotating back to a nearly real point can lose over half the bits of the imaginary part.
    if outside && recessive && !target.is_real() && target.im.abs() < SQRT_EPSILON * r {
        return retry();
    }
    // Start at |1-p| = 1 with t > 0 near 2a to balance (b|p|)^(-a) and (b|p|)^(a-t). This large-b
    // model requires b beyond the shifted parameters to avoid coalescing upper powers.
    let shifts = n + if outside && a > 0.0 {
        (2.0 * a).ceil()
    } else {
        0.0
    };
    let t = Dd::new(c) + shifts;
    if shifts > MAX_STEPS as f64 || outside && b <= t.hi {
        return None;
    }
    // Budget four seed updates per shift (two complex scales, product and division). Charging each
    // Taylor step the same four, whatever its number of terms, is a heuristic.
    //
    // At p = 2 allow for the ratio of the two seed powers above, a small tail coefficient a+1 near
    // termination and the largest 1/|u| in lowering.
    let unit = if from_cut {
        4.0 * TOL * (2.0 * b).max(1.0).powf(t.hi - 2.0 * a)
            / ((1.0 + a).min(1.0) * integer_distance(c))
    } else {
        4.0 * TOL
    };
    let mut rounding = unit * shifts;
    if rounding > f64::EPSILON {
        return None;
    }
    // Unlike in xsf, try the scaled DD connection before continuing from the cut.
    if from_cut && let Some(value) = inverse::direct_dd([a, b, c], target) {
        return Some(value);
    }
    // For r >= 2 start at 2 on the target lip and follow the cut to r before rotating. On the cut
    // use s = log((p-1)/(r-1)) and on the circle s = |arg p|, meeting at s = 0.
    let start = if from_cut {
        -(r - 1.0).ln()
    } else {
        (0.5 * r).acos()
    };
    let path = |s: f64| {
        if s < 0.0 {
            point(1.0 + (s - start).exp(), 0.0_f64.copysign(target.im))
        } else {
            let (sin, cos) = s.copysign(target.im).sin_cos();
            point(r * cos, r * sin)
        }
    };
    let end = if outside {
        target.im.atan2(target.re).abs()
    } else {
        start
    };
    let mut s = start;
    let mut p = if s == end { z } else { path(s) };
    let mut w = ratio(p);
    let ((mut f, mut d), exponent) = positive(a, b, t, p)?;
    let mut budget = MAX_STEPS;
    let distance = (1.0 - target.re).hypot(target.im);
    // On both legs |dp/p| <= ds and |dp/(1-p)| <= r ds / max(1, r-1).
    let speed = r / (r - 1.0).max(1.0);
    // Reject a path if peak roundoff could swamp F even if later shifts grow F again.
    let mut peak = norm(f);
    for j in (0..shifts as usize).rev() {
        let u = Dd::new(c) + j as f64;
        (f, d) = lower(a, b, u, w, (f, d));
        let size = norm(f);
        if !size.is_finite() {
            return None;
        }
        peak = peak.max(size);
        if outside && peak * rounding >= size {
            return retry();
        }
        if s == end {
            continue;
        }
        // Divide the lowering determinant by the squared change ((u-a)/u)^2 of the algebraic
        // solution's gamma coefficient. Offset this relative growth with the Wronskian's
        // |1-p|^(u-a-b-1) along the arc (DLMF 15.10.1).
        let radius = if s < 0.0 { p.0.hi } else { r };
        let factor = radius * (b - u.hi).abs() / (a - u.hi).abs();
        let modulus = (1.0 - p.0.hi).hypot(p.1.hi);
        let growth = (factor / modulus).max(1.0);
        let goal = if j == 0 {
            end
        } else if s < 0.0 {
            // On the cut include p^(1-u) from the determinant for (F, D) and divide by p^(-2a). The
            // negative log derivative in s uses d log(p)/ds = (p-1)/p.
            let rate = b - a + (1.0 + 2.0 * a - u.hi) / radius;
            (s + growth.ln() / rate).min(0.0)
        } else {
            let next = modulus * growth.powf(1.0 / (a + b + 1.0 - u.hi));
            if next >= distance {
                end
            } else {
                ((1.0 + r * r - next * next) / (2.0 * r))
                    .clamp(-1.0, 1.0)
                    .acos()
            }
        };
        let delta = goal - s;
        if delta == 0.0 {
            continue;
        }
        // Limit the phase at both singularities and stay within the Taylor disk (speed <= 2).
        let rate = (((a + b + 1.0) * speed + u.hi.abs()) / PHASE).max(4.0);
        let steps = (delta.abs() * rate).ceil() as usize;
        budget = budget.checked_sub(steps)?;
        rounding += unit * steps as f64;
        for k in 1..=steps {
            let q = if k == steps && goal == end {
                z
            } else {
                path(s + delta * (k as f64 / steps as f64))
            };
            (f, d) = step(a, b, u, p, q, (f, d))?;
            let size = norm(f);
            peak = peak.max(size);
            if peak * rounding >= size {
                return retry();
            }
            p = q;
        }
        w = ratio(p);
        s = goal;
    }
    // At the target we need a full binary64 significand.
    if peak * rounding > f64::EPSILON * norm(f) {
        return retry();
    }
    let mut value = C64::from(f).ldexp(exponent);
    // On rotating back to the negative real axis, use F' for ordinates so small that cancellation
    // in the arc would erase the imaginary part. Odd symmetry leaves a cubic remainder.
    if target.re < 0.0 && (a + b + 1.0 - c) * target.im.abs() < SQRT_EPSILON * r {
        value.im = ldexp_f64(d.0.hi, exponent) * (target.im / target.re);
    }
    Some(value)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::xsf::c64::c64;

    #[test]
    fn series_grid_gives_up_past_its_budget() {
        // |w| (c-b+k)/(c+k) stays above 1 for all MAX_STEPS terms, so no tail bound applies.
        assert_eq!(series_grid(0.5, -1e5, 0.5, c64(-0.5, 0.5)), None);
    }
}
