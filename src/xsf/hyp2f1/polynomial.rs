//! Terminating Gauss series, Euler polynomials, and the recurrence in an upper parameter.

use super::estimate::CONTINUED_ROUNDOFF;
use super::gamma_ratio::difference_rounding;
use super::inverse::{TRANSFORM2_POLE_OFFSET, pfaff_check};
use super::power::{self, ScaledC64, below_tilt, ldexp_sat, one_minus_z_pow, one_minus_z_pow_sqrt};
use super::series::{
    HYP2F1_MAX_FIXED_TERMS, TermMass, gauss_form, hypergeometric_series_generator,
    series_eval_settled,
};
use super::{
    C64, Estimate, HYP2F1_MAXITER, c64, fixed_series, integer_distance, near_one, negative_c,
};
use crate::consts::{DENORM_MIN, EPSILON_SQ, MIN_SUBNORMAL_EXP};
use crate::ext::{
    HYP2F1_RECUR_MAXITER, HYP2F1_RECUR_TOL, Scaled, chu_vandermonde, fold_exp, hyp2f1_poly_dd,
    ln_dd,
};
use crate::utils::{is_neg_int, neg_one_pow, pow2};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64, ldexp_f64, two_sum};
use crate::xsf::cephes::hyp2f1::HYP2F1_ETHRESH;
use crate::xsf::complex::cpow_integral;
use crate::xsf::specfun::ComplexDd;
use crate::xsf::tools::{self, series_eval_fixed_length};
use crate::{cospi, sinpi};

/// The double-double polynomial as an `f64` if `err` is small, and the interval of its error
/// bound if that holds more than one rounding of a (nearly) subnormal value
fn dd_candidate(y: Scaled) -> Option<(f64, Option<[f64; 2]>)> {
    let y = fold_exp(y);
    let [lo, v, hi] = [1.0 - y.err, 1.0, 1.0 + y.err].map(|f| ldexp_f64(y.m * f, y.e));
    let open = lo != hi && lo.abs().min(hi.abs()) < f64::MIN_POSITIVE;
    (v.is_finite() && y.err <= HYP2F1_ETHRESH).then_some((v, open.then_some([lo, hi])))
}

// Use the smaller degree when both upper parameters terminate the series, so that
// a denominator pole between them is never crossed.
fn degree_and_other(a: f64, b: f64) -> Option<(u64, f64)> {
    let (degree, other) = if is_neg_int(b) && (!is_neg_int(a) || b > a) {
        (-b, a)
    } else {
        (-a, b)
    };
    // Unlike in xsf, cap the number of terms in the finite series.
    (degree < HYP2F1_MAX_FIXED_TERMS as f64).then_some((degree as u64, other))
}

#[allow(clippy::inline_always)]
#[inline(always)] // Avoid an extra call on short terminating polynomials.
pub(super) fn terminating_direct(a: f64, b: f64, c: f64, z: C64, seed: bool) -> C64 {
    let Some((n, other)) = degree_and_other(a, b) else {
        return C64::NAN;
    };
    let sum = evaluate(a, b, c, z, n, other, true);
    if !sum.exceeds(1.0) {
        return sum.value;
    }
    // Unlike in xsf, sum a cancelled polynomial again in double-double, or else recur in the
    // degree. Sum it in fixed point if neither resolves both parts, unless one is zero: F(1 - z) =
    // (-1)^n F(z) for 2 c = 1 - n + b, up to rounding of the parameters.
    let retry = resum(n, other, c, z).or_else(|| polynomial_recurrence(n, other, c, z));
    let asymmetry = f64::from(Dd::new(other) + (1.0 - n as f64) - 2.0 * c);
    let symmetric = z.re == 0.5 && asymmetry.abs() <= f64::EPSILON * other.abs().max(c.abs());
    if let Some(f) = retry {
        let part = f.value.min_component_abs();
        let zero = symmetric && part <= CONTINUED_ROUNDOFF * f.value.norm();
        if z.is_real() || zero || f.error <= HYP2F1_ETHRESH * part {
            return f.value;
        }
    }
    if !seed
        && sum.value.is_finite()
        && let Some(f) = fixed_series::gauss([-(n as f64), other, c].map(Dd::new), z)
    {
        return f.value;
    }
    retry.map_or(sum.value, |f| f.value)
}

/// F(-n, b; c; z), if accurate, from the double-double polynomial at z or at z / (z - 1) (DLMF
/// 15.8.1)
#[cold]
fn resum(n: u64, b: f64, c: f64, z: C64) -> Option<Estimate> {
    let n = n as f64;
    let sum = horner_dd(n, b.into(), c, ComplexDd(z.re.into(), z.im.into()));
    let error = sum.relative_error() + f64::EPSILON;
    if error <= CONTINUED_ROUNDOFF {
        return Some(sum);
    }
    // (an infinite sum has a NaN relative error, which `min` ignores)
    pfaff_dd(n, Dd::new(c) - b, c, z, n, error.min(HYP2F1_ETHRESH))
        .or_else(|| (error <= HYP2F1_ETHRESH).then_some(sum))
}

// F(-k,b;c;z) from degrees zero and one by DLMF 15.5.11, if accurate.
#[cold]
#[inline(never)]
fn polynomial_recurrence(n: u64, b: f64, c: f64, z: C64) -> Option<Estimate> {
    let slope = b / c;
    // Four epsilons allow one each for division, scaling and subtraction, plus rounding the bound.
    let seed = (4.0 * f64::EPSILON) * (1.0 + z.norm() * slope.abs());
    let linear = Estimate {
        value: 1.0 - z * slope,
        error: seed,
    };
    degree_recurrence(b, c, z, 0.0, -(n as f64), [C64::ONE.into(), linear])
        .filter(Estimate::accurate)
}

// Unlike in xsf, check a large upper parameter by its recurrence (DLMF 15.5.11), as Cephes
// `hyp2f1ra` does for real z. By default, seed it with the Gauss series in z or, if smaller,
// z / (z - 1), as Cephes `hyp2f1` does for z < -0.5.
pub(super) fn upper_recurrence(
    [a, b, c]: [f64; 3],
    z: C64,
    z_abs: f64,
    value: C64,
) -> Option<Estimate> {
    let (a, b) = if b.abs() > a.abs() { (b, a) } else { (a, b) };
    // As a heuristic, the terms grow like |a x|^k / k!, so they may cancel beyond
    // `HYP2F1_ETHRESH` when e^|a x| does, and the series is practical for |x| < 0.9.
    // Sampled cases with c > 0 and a b < 0 showed no improvements.
    let cancels = |x_abs: f64| a.abs() * x_abs > (HYP2F1_ETHRESH / f64::EPSILON).ln();
    let recurrence = sorted_upper_recurrence([a, b, c], z, z_abs, value, cancels);
    // Unlike in xsf, also check both orders for a stop before the pole, keeping the smaller error.
    // The Pfaff forms of the 1/z connection converge for |1 - z| > 1.
    let mixed = a < 0.0 && b > 0.0 && c < 0.0 && !z.is_real();
    if !(mixed && (0.9..1.1).contains(&z_abs) && cancels(z_abs) && (1.0 - z).norm() > 1.0) {
        return recurrence;
    }
    let pfaff = || pfaff_check([a, b, c], z);
    // Near an integral a - b, where the 1/z series need pairing, they cancel.
    if integer_distance(a - b) < TRANSFORM2_POLE_OFFSET {
        return recurrence.or_else(pfaff);
    }
    [recurrence, pfaff()]
        .into_iter()
        .flatten()
        .min_by(|f, g| f.error.total_cmp(&g.error))
}

/// [`upper_recurrence`] for |a| >= |b|, with its cancellation heuristic
fn sorted_upper_recurrence(
    [a, b, c]: [f64; 3],
    z: C64,
    z_abs: f64,
    value: C64,
    cancels: impl Fn(f64) -> bool,
) -> Option<Estimate> {
    // Unlike in xsf, retry with the Gauss sum, degree recurrence and DD connection.
    let past_pole = near_one::is_past_pole([a, b, c]);
    // Keep a finite linear Euler polynomial (DLMF 15.8.1).
    let linear = || two_sum(c, -b) == (-1.0, 0.0) && value.is_finite();
    let near_circle = (0.9..1.0).contains(&z_abs) && !z.is_real();
    if past_pole && near_circle && cancels(z_abs) && -a < HYP2F1_MAXITER as f64 && !linear() {
        let seed = |t| near_one::gauss_dd(b, t, c, z);
        let usable = |f: &Estimate| f.accurate() && f.error < f.value.min_component_abs();
        let recur = || {
            // Halve the gap to c to reduce cancellation in the seeds (DLMF 15.5.11).
            let n = ((a - c) * 0.5).ceil();
            (n < -1.0).then_some(())?;
            let t = a - n;
            degree_recurrence(b, c, z, t, n, [seed(t)?, seed(t - 1.0)?])
        };
        let connection = || {
            // Only compare the 1 - z connection (DLMF 15.8.4) beyond the target tolerance.
            let (mut f, _) = near_one::offset_connection::<true>([a, b, c], 1.0 - z, true)?;
            f.error = f.error.max(HYP2F1_ETHRESH * f.value.norm());
            Some(f)
        };
        if let Some(check) = seed(a)
            .filter(usable)
            .or_else(|| recur().filter(usable))
            .or_else(|| connection().filter(usable))
        {
            return Some(check);
        }
    }
    // Unlike in xsf, seed the recurrence (DLMF 15.5.11) with the negative-c connection.
    // Near a = 0 its series cancel less and admit tighter bounds on the omitted terms.
    let connection = a < 0.0 && b < 0.0 && c < a + b && z_abs < 1.0 && z.re >= 0.0;
    // Check for cancellation at 1 - z in either upper order, or a terminating Euler transform.
    let needs_check = || cancels((1.0 - z).norm()) || is_neg_int(c - a) || is_neg_int(c - b);
    if connection && cancels(z_abs) && -a < HYP2F1_MAXITER as f64 && needs_check() {
        // The dispatcher excludes integral uppers, so -1 < t < 0. The cancellation gate
        // implies a < t - 1, keeping c below the sum of the upper parameters in both seeds.
        let n = a.ceil();
        let t = a - n;
        let seed = |x| negative_c::connection_estimate([x, b, c], z, z_abs);
        let seeds = [seed(t)?, seed(t - 1.0)?];
        // A tiny b can lose the entire imaginary part to cancellation.
        degree_recurrence(b, c, z, t, n, seeds)
            .filter(|f| f.accurate() && (z.is_real() || f.error < f.value.min_component_abs()))
    } else {
        let large = a.abs() > c.abs() + 1.0 && a.abs() < HYP2F1_MAX_FIXED_TERMS as f64;
        if !(large && cancels(0.9) && (c < 0.0 || a * b > 0.0)) {
            return None;
        }
        let w = z / (z - 1.0);
        let w_abs = w.norm();
        let pfaff = w_abs < z_abs;
        let x_abs = if pfaff { w_abs } else { z_abs };
        if !(x_abs < 0.9 && cancels(x_abs)) {
            return None;
        }
        let rounding = difference_rounding(c, b);
        let seed = |t| {
            // F(0, b; c; z) = 1 exactly; the conditioned series rejects its zero terms.
            if t == 0.0 {
                Some(C64::ONE.into())
            } else if pfaff {
                gauss_form([t, c - b, c], z, w, t, rounding)
            } else {
                gauss_form([t, b, c], z, z, 0.0, 0.0)
            }
        };
        // As in Cephes, start next to c if a is beyond it, else next to zero, to cross neither.
        let beyond = if c < 0.0 { a <= c } else { a >= c };
        let n = if beyond { (a - c).round() } else { a.round() };
        let t = a - n;
        let seeds = [seed(t)?, seed(t + n.signum())?];
        degree_recurrence(b, c, z, t, n, seeds).filter(Estimate::resolved)
    }
}

/// F(t + n, b; c; z) for an integer n != 0 from F(t) and F(t + sign(n)) by DLMF 15.5.11, with an
/// estimate of its absolute error that includes those of the seeds
fn degree_recurrence(
    b: f64,
    c: f64,
    z: C64,
    t: f64,
    n: f64,
    [first, second]: [Estimate; 2],
) -> Option<Estimate> {
    if !(first.error + second.error).is_finite() {
        return None;
    }
    let (mut prev, mut value) = (first.value, second.value);
    let radius = z.norm();
    let count = n.abs() as usize;
    let mut steps = Vec::with_capacity(count);
    for k in 1..count {
        let k = -(t + n.signum() * k as f64);
        let head = c + 2.0 * k - (b + k) * z;
        let tail = k * (z - 1.0);
        let d = c + k;
        // Allow three epsilons for coefficients, three for complex products, two for sum/division.
        let round = 8.0 * f64::EPSILON;
        let near = round * ((c + 2.0 * k).abs() + (b.abs() + k.abs()) * radius);
        // (from d F(-k - 1) = head F(-k) + tail F(-k + 1))
        let (next, step, far, den) = if n > 0.0 {
            let step = (-head / tail, d / tail);
            ((d * prev - head * value) / tail, step, round * d.abs(), tail.norm())
        } else {
            let step = (head / d, tail / d);
            ((head * value + tail * prev) / d, step, round * k * (1.0 + radius), d.abs())
        };
        let local = (near / den) * value.norm() + (far / den) * prev.norm() + DENORM_MIN;
        (prev, value) = (value, next);
        if !value.is_finite() || !local.is_finite() {
            return None;
        }
        steps.push((step, local));
    }
    // Weight each absolute rounding error by its complex sensitivity at the final degree.
    // Unlike relative errors in `recur_down`, these stay defined at intermediate zeros.
    let (u, v, error) = steps
        .into_iter()
        .rfold((C64::ONE, C64::ZERO, 0.0), |(u, v, error), ((p, q), local)| {
            (u * p + v, u * q, error + u.norm() * local)
        });
    // A seed without error adds none, even where its sensitivity overflows.
    let propagated = |norm: f64, seed: f64| if seed == 0.0 { 0.0 } else { norm * seed };
    Some(Estimate {
        value,
        error: error + propagated(u.norm(), second.error) + propagated(v.norm(), first.error),
    })
}

// The polynomial and the estimated absolute error of an origin or Pfaff sum (zero for other
// forms).
fn evaluate(a: f64, b: f64, c: f64, z: C64, n: u64, other: f64, accept_zero: bool) -> Estimate {
    // Unlike in xsf, evaluate the uniform beta-binomial polynomial as a geometric sum.
    if other == 1.0 && c == 2.0 && z.is_finite() {
        let mean = uniform_beta_binomial(n + 1, z);
        if mean.is_finite() {
            return Estimate::from(mean);
        }
    }
    // Unlike in xsf, use the double-double polynomial on the real axis (at z = 1 the
    // Chu-Vandermonde product, DLMF 15.4.24), as the terms of the series can cancel, or the
    // series if it lies within an open subnormal rounding of it.
    if z.is_real()
        && let Some((y, interval)) = hyp2f1_poly_dd(a, b, c, z.re).and_then(dd_candidate)
    {
        if let Some([lo, hi]) = interval {
            let sum = series(a, b, c, z, n, other, accept_zero).value;
            if sum.is_real() && (lo.min(hi)..=lo.max(hi)).contains(&sum.re) {
                return Estimate::from(sum);
            }
        }
        return Estimate::from(c64(y, 0.0));
    }
    series(a, b, c, z, n, other, accept_zero)
}

/// Whether to accept a centered sum whose value and error both round to zero.
fn rounded_zero(sum: &Estimate, accept_zero: bool) -> bool {
    // Unlike in xsf, accept underflow only without an Euler prefactor that could amplify the sum.
    accept_zero && sum.value == C64::ZERO && sum.error == 0.0
}

// The series as in `evaluate`, with `other` the upper parameter that is not `-n`.
fn series(a: f64, b: f64, c: f64, z: C64, n: u64, other: f64, accept_zero: bool) -> Estimate {
    // Unlike in xsf, try alternate forms when the origin sum cancels: the centered polynomial for
    // a positive beta or finite population, else the Pfaff transformation and then the centered
    // polynomial.
    let positive_beta = other > 0.0 && other < c && c.is_finite();
    let finite_population =
        is_neg_int(other) && n as f64 - 1.0 < -c && (-other).max(-c) <= pow2(53);
    let centerable = (z.re > 0.0 || z.im != 0.0)
        // Headroom for the squared ordinate in the centered recurrence.
        && z.linf_norm() <= pow2(256);
    let origin = estimated_sum(a, b, c, n, z, 0.0);
    let estimate = if (finite_population || positive_beta) && centerable {
        population(origin, other, c, n, z, accept_zero)
    } else if n == 1 || one_sign(other, c, n, z) || origin.accurate() {
        // A linear sum preserves exact roots. Terms of one sign cannot cancel.
        origin
    } else {
        let [re, im] = pfaff(two_sum(c, -other), c, n, z, origin);
        let pfaff = join([re, im]);
        (centerable && !pfaff.accurate())
            .then(|| centered(n, other, c, z))
            .filter(|sum| sum.resolved() || rounded_zero(sum, accept_zero))
            .map_or(pfaff, |Estimate { value, error }| {
                join([refine(re, value.re, error), refine(im, value.im, error)])
            })
    };
    // Unlike in xsf, recover a finite linear result when forming its
    // coefficient overflows for a subnormal denominator.
    if n == 1 && c.is_subnormal() && !estimate.value.is_finite() {
        let coefficient = -other;
        if coefficient.is_finite() && z.is_finite() && (coefficient / c).is_infinite() {
            let (p, ep) = frexp_f64(coefficient);
            let (q, eq) = frexp_f64(c);
            // Multiply mantissas before applying their exponents, and retain
            // the low word for cancellation against the constant term.
            let linear = |z| {
                let (w, ew) = frexp_f64(z);
                (Dd::new(p) * w / q).ldexp(ep + ew - eq)
            };
            let candidate = c64((linear(z.re) + 1.0).hi, 0.0 + linear(z.im).hi);
            if candidate.is_finite() {
                return Estimate::from(candidate);
            }
        }
    }
    estimate
}

// The centered component `value` with absolute error `error` where it refutes the incumbent, by
// differing from it by more than twice its error after the final rounding, or where it is more
// certain than an incumbent whose own error does not resolve it.
fn refine(old: Estimate<f64>, value: f64, error: f64) -> Estimate<f64> {
    let limit = error + f64::EPSILON * value.abs() + DENORM_MIN;
    let refuted = !((old.value - value).abs() <= 2.0 * limit);
    let unresolved = !(old.error < old.value.abs());
    if refuted || (unresolved && limit < old.error) {
        Estimate { value, error }
    } else {
        old
    }
}

// The complex estimate of two components, with the larger error.
fn join([re, im]: [Estimate<f64>; 2]) -> Estimate {
    Estimate {
        value: c64(re.value, im.value),
        error: re.error.max(im.error),
    }
}

// Mean of 1, w, ..., w^(count-1), with w = 1-z.
// Store each complex number as a + i*b*z.im to retain subnormal input ordinates.
fn uniform_beta_binomial(count: u64, z: C64) -> C64 {
    let multiply =
        |(a, b): (Dd, Dd), (c, d): (Dd, Dd)| (a * c - (b * z.im) * (d * z.im), a * d + b * c);
    let w = (Dd::ONE - z.re, -Dd::ONE);
    let mut power = w;
    let mut sum = (Dd::ONE, Dd::ZERO);
    for bit in (0..count.ilog2()).rev() {
        // S(2k) = S(k) (1 + w^k), and S(2k+1) = S(2k) + w^(2k).
        sum = multiply(sum, (power.0 + 1.0, power.1));
        power = multiply(power, power);
        if count >> bit & 1 != 0 {
            sum = (sum.0 + power.0, sum.1 + power.1);
            power = multiply(power, w);
        }
    }
    c64((sum.0 / count as f64).hi, ((sum.1 / count as f64) * z.im).hi)
}

// Unlike in xsf, advance the two positive beta moments on the real interval.
fn positive_beta_real(n: u64, b: f64, c: f64, x: f64) -> Option<Estimate> {
    // Keep the products and their double-word residuals away from either exponent limit.
    const MIN: f64 = pow2(-192);
    const MAX: f64 = pow2(384);
    let h = Dd::new(c) - b;
    if h.hi < MIN || b < MIN || c > pow2(256) {
        return None;
    }
    let w = Dd::ONE - x;
    let mut r = h;
    let b = Dd::new(b);
    let mut d = b;
    let c = Dd::new(c);
    let mut divisor = c;
    let mut scale = 0;
    // For T ~ Beta(b, c - b) and L = 1 - xT, r and d are proportional to
    // E[(1 - T)L^(j - 1)] and E[T L^(j - 1)] with the same scale.
    for j in 1..n {
        let j = j as f64;
        let dw = d * w;
        let sum = r + dw;
        (r, d) = (h * sum + r * j, b * sum + dw * j);
        divisor = divisor * (c + j);

        // Rescale the two moments together, independently of the normalizer.
        // Each holds at least min(b,h)/(c+j) of their total.
        let peak = r.hi.max(d.hi);
        if !(MIN..=MAX).contains(&peak) {
            let shift = if peak > MAX { -512 } else { 512 };
            let factor = pow2(shift);
            (r, d) = (r.mul_pwr2(factor), d.mul_pwr2(factor));
            scale -= shift;
        }
        if divisor.hi > MAX {
            divisor = divisor.mul_pwr2(pow2(-512));
            scale -= 512;
        }
    }
    let (m, e) = (r + w * d).frexp();
    let (divisor, divisor_exp) = divisor.frexp();
    let quotient = m / divisor;
    let exponent = scale + e - divisor_exp;
    // Positive sums propagate the largest relative input error without cancellation.
    let relative = (64.0 * n as f64 + 32.0) * pow2(-100);
    // Widen the estimate before projecting its endpoints to allow for DD rounding.
    let radius = 2.0 * quotient.hi * relative;
    let [lower, upper] = [quotient - radius, quotient + radius].map(|v| v.ldexp_rounded(exponent));
    (lower == upper && lower.is_finite()).then_some(Estimate {
        value: c64(lower, 0.0),
        error: lower * relative,
    })
}

// Whether the real terms share a sign: the factors of the term ratio
// (k - n)(b + k)z / ((k + 1)(c + k)) keep their signs for 0 <= k < n, and its sign is positive.
fn one_sign(b: f64, c: f64, n: u64, z: C64) -> bool {
    let last = (n - 1) as f64;
    let fixed = |p: f64| p >= 0.0 || p + last <= 0.0;
    z.is_real() && fixed(b) && fixed(c) && ((b < 0.0) == (c < 0.0)) == (z.re < 0.0)
}

/// The roundings that `estimated_sum` allows per unit of the terms of a polynomial of degree n
fn rounding_steps(n: f64) -> f64 {
    6.0 * n + 8.0
}

// The sum of the terms up to z^n, and its estimated absolute error, for terms with an extra
// relative uncertainty. The estimate is infinite where a coefficient denominator can overflow
// and silently drop a term.
fn estimated_sum(a: f64, b: f64, c: f64, n: u64, z: C64, relative: f64) -> Estimate {
    let mut stats = TermMass::default();
    let terms = stats.measure(hypergeometric_series_generator([a, b, c], z));
    let value = series_eval_fixed_length(terms, C64::ZERO, n + 1);
    let n = n as f64;
    let error = if (n * (c.abs() + n)).is_finite() {
        (rounding_steps(n) * f64::EPSILON + relative) * stats.mass
    } else {
        f64::INFINITY
    };
    Estimate { value, error }
}

/// `(1-z)^(c-a-b) F(c-a, c-b; c; z)` when the rounded `c - a` or `c - b` is a negative integer.
pub(super) fn euler(a: f64, b: f64, c: f64, z: C64, z_abs: f64, lost: &mut bool) -> C64 {
    let value = euler_polynomial(a, b, c, z, z_abs, lost);
    // Unlike in xsf, retry with the reversed polynomial.
    if !value.is_finite()
        && z.is_finite()
        && z != C64::ONE
        && let Some(reversed) = euler_reversed(a, b, c, z)
    {
        *lost = false;
        return reversed;
    }
    // Unlike in xsf, sum a cancelled polynomial again. A rounded degree drops the tail of the
    // series, which can dominate, so it refines a finite value, but never replaces NaN or infinity.
    let retried = lost
        .then(|| euler_dd(a, b, c, z, value.is_finite()))
        .flatten();
    // Unlike in xsf, let the caller resolve a sum that also cancels in double-double.
    *lost &= retried.is_none_or(|f| f.exceeds(1.0));
    retried.map_or(value, |f| f.keep_if_close(value))
}

fn euler_polynomial(a: f64, b: f64, c: f64, z: C64, z_abs: f64, lost: &mut bool) -> C64 {
    let degree_limit = u64::MAX as f64;
    let (small, large) = (a.min(b), a.max(b));
    // Unlike in xsf, take the upper of the degree that is summed below, the smaller one if both
    // terminate, except beside an oversized one, where either can be accurate.
    let (upper, other) = if is_neg_int(c - small) && large - c < degree_limit {
        (small, large)
    } else if is_neg_int(c - b) {
        (b, a)
    } else {
        (a, b)
    };
    let max_degree = (c - upper).abs();

    // A degree created by rounding can hide the oversized degree in the other order.
    let oversized =
        max_degree >= degree_limit || (other - c >= degree_limit && two_sum(c, -upper).1 != 0.0);
    // Unlike in xsf, try Maclaurin for an oversized Euler degree.
    // |small| <= 1 bounds the upper-factor ratio and |large*z| <= 1 caps the starting scale.
    if oversized && small.abs() <= 1.0 && z_abs * large <= 1.0 {
        let (mut term, bz) = (C64::ONE, z * large);
        let series = series_eval_settled(super::HYP2F1_MAXITER, |k| {
            let (current, d) = (term, c + k);
            term = term * (bz + z * k) * ((small + k) / (k + 1.0) / d);
            // A term ratio of at most 1/2 bounds the tail by the last term.
            (current, d > 0.0 && z_abs * (large + k) <= 0.5 * d)
        });
        if series.is_accurate() {
            return series.value;
        }
    }

    if a == 0.5
        && b == 0.5
        && c.fract() == -0.5
        && (2.0..=(HYP2F1_MAX_FIXED_TERMS - 2) as f64).contains(&max_degree)
        && z.is_finite()
    {
        let value = ferrers(max_degree as u64, z);
        if value.is_finite() {
            return value;
        }
    }

    if !(max_degree <= degree_limit) {
        return C64::NAN;
    }
    // Unlike in xsf, retain the exact cut phase for certified tiny ordinates.
    // The power term alone limits |Im z| to about ε^2 (Re z - 1).
    if z.re > 1.0
        && z.re.is_finite()
        && z.im.abs() <= EPSILON_SQ * (z.re - 1.0).min(1.0)
        && let Some(value) = euler_cut_lip(a, b, c, z)
    {
        return value;
    }

    let w = 1.0 - z;
    let regular = w.is_finite() && w != C64::ZERO;
    // Unlike in xsf, take c - a - b from the degree -max_degree = c - upper, as rounding c - other
    // first (e.g. to c) would make it depend on the order of a and b.
    let exponent = Dd::new(-max_degree) - other;
    // Unlike in xsf, retain the phase of exactly integral Euler powers across the cut.
    let integral = other.fract() == 0.0 && regular && two_sum(c, -upper).1 == 0.0;
    let prefactor = integral
        .then(|| cpow_integral(w, exponent))
        .filter(|power| power.is_finite())
        .unwrap_or_else(|| w.powf(exponent.hi));

    // Unlike in xsf, sum the polynomial like a directly terminating one.
    let estimate = degree_and_other(c - a, c - b).map_or(Estimate::from(C64::NAN), |(n, other)| {
        evaluate(c - a, c - b, c, z, n, other, false)
    });
    // Measured: exceeds(1.0) here doubles the slow retries of accurate sums and gains nothing.
    *lost = !(estimate.relative_error() <= rounding_steps(max_degree) * CONTINUED_ROUNDOFF);
    // Unlike in xsf, keep a small other parameter that c - other loses.
    let estimate = complement(other, c, max_degree as u64, z, estimate);
    let polynomial = estimate.value;
    let value = prefactor * polynomial;

    // Unlike in xsf, carry the scale of a prefactor or product that under- or overflows.
    let peak = prefactor.linf_norm();
    let in_range = peak.is_normal();
    // (a prefactor below the range needs a resolved polynomial, as the error of a
    // cancelled sum would surface instead of underflowing; otherwise a finite nonzero
    // one is rescaled when the prefactor overflows or the product is not finite)
    let scale = if peak < f64::MIN_POSITIVE {
        estimate.resolved()
    } else {
        !(value.is_finite() && in_range) && polynomial.is_finite() && polynomial != C64::ZERO
    };

    if regular && scale {
        // (with the exponent as the sum of two words, which keeps an integral one exact)
        let Dd { hi, lo } = exponent;
        let power = one_minus_z_pow_sqrt(z, hi) * one_minus_z_pow_sqrt(z, lo);
        let scaled = (power * polynomial).to_c64();

        // Keep a finite component of a product with the prefactor in range, and an
        // infinite one where the scaled power loses a component far below the other.
        let pick = |scaled: f64, value: f64| {
            if (in_range && value.is_finite()) || (scaled == 0.0 && value.is_infinite()) {
                value
            } else {
                scaled
            }
        };
        return c64(pick(scaled.re, value.re), pick(scaled.im, value.im));
    }

    value
}

/// (n, a, b) with the smallest integer n = a - c > 0 for either order of a and b, if at most
/// `HYP2F1_RECUR_MAXITER`, and exact unless `rounded`
fn euler_degree(a: f64, b: f64, c: f64, rounded: bool) -> Option<(f64, f64, f64)> {
    let (a, b) = (a.min(b), a.max(b)); // Avoid a zero Chu-Vandermonde factor.
    [(a, b), (b, a)].into_iter().find_map(|(a, b)| {
        let (p, tail) = two_sum(c, -a);
        (is_neg_int(p) && (rounded || tail == 0.0) && -p <= HYP2F1_RECUR_MAXITER)
            .then_some((-p, a, b))
    })
}

/// (1 - z)^(-b) F(-n, b; c; z / (z - 1)) or (1 - z)^(-n - b) F(-n, c - b; c; z) (DLMF 15.8.1) in
/// double-double, if accurate
#[cold]
fn euler_dd(a: f64, b: f64, c: f64, z: C64, rounded: bool) -> Option<Estimate> {
    let (n, _, b) = euler_degree(a, b, c, rounded)?;
    // The ratio at k = 0, -n b / c, needs both words of its double-double.
    ((b / c).abs() >= f64::MIN_POSITIVE / f64::EPSILON).then_some(())?;
    let pfaff = pfaff_dd(n, b.into(), c, z, -b, HYP2F1_RECUR_TOL);
    let tol = pfaff.map_or(HYP2F1_RECUR_TOL, Estimate::relative_error);
    if tol <= HYP2F1_ETHRESH {
        return pfaff;
    }
    // The sum at z only has to be more accurate than the one at z / (z - 1).
    let sum = horner_dd(n, Dd::new(c) - b, c, ComplexDd(z.re.into(), z.im.into()));
    let power = one_minus_z_pow_sqrt(z, -n) * one_minus_z_pow_sqrt(z, -b);
    scaled_dd(sum, power, tol).or(pfaff)
}

/// (1 - z)^p F(-n, b; c; z / (z - 1)) with the sum in double-double, if its relative error is at
/// most `tol`
fn pfaff_dd(n: f64, b: Dd, c: f64, z: C64, p: f64, tol: f64) -> Option<Estimate> {
    let (u, v) = (Dd::ONE - z.re, Dd::new(z.im));
    let norm = u * u + v * v;
    let sum = horner_dd(n, b, c, ComplexDd((v * v - u * z.re) / norm, -v / norm));
    scaled_dd(sum, one_minus_z_pow_sqrt(z, p), tol)
}

/// The `power` times a sum in double-double, if its relative error is at most `tol`
fn scaled_dd(sum: Estimate, power: ScaledC64, tol: f64) -> Option<Estimate> {
    let error = sum.relative_error() + f64::EPSILON;
    (error <= tol).then(|| {
        let value = (power * sum.value).to_c64();
        let error = error * value.norm();
        Estimate { value, error }
    })
}

/// F(-n, b; c; w) in double-double, with the error of its cancellation, not of its rounding
fn horner_dd(n: f64, b: Dd, c: f64, w: ComplexDd) -> Estimate {
    let radius = C64::from(w).norm();
    // The sum as a quotient, since a double-double division takes as long as the rest of a step
    let (mut num, mut den, mut mass) = (ComplexDd(Dd::ONE, Dd::ZERO), Dd::ONE, 1.0);
    // Scale both factors at k = 0 by a power of two to keep a tiny c from underflowing den * q.
    let inverse_c = pow2(-frexp_f64(c).1.clamp(-1022, 0));
    // Horner's rule overflows where terms would underflow and grow again. With f = w p / q, the
    // rounding error of s' = f s + 1 is at most |f| times that of s, plus EPSILON_SQ times a small
    // multiple of 1 + |s'|.
    for k in (0..n as u32).rev().map(f64::from) {
        let (p, q) = if k == 0.0 {
            (b * inverse_c * -n, Dd::new(c * inverse_c))
        } else {
            ((b + k) * (k - n), (Dd::new(c) + k) * (k + 1.0))
        };
        num = w.scale(p) * num;
        den = den * q;
        num.0 = num.0 + den;
        let size = C64::from(num).l1_norm() / den.hi.abs();
        mass = 1.0 + radius * (p.hi / q.hi).abs() * mass + size;
        // Rescale both parts of the quotient, as the product of the q over- or underflows.
        let peak = C64::from(num).linf_norm().max(den.hi.abs());
        if !(pow2(-128)..=pow2(128)).contains(&peak) {
            let (_, e) = frexp_f64(peak);
            (num, den) = (num.ldexp(-e), den.ldexp(-e));
        }
    }
    let value = C64::from(num.scale(Dd::ONE / den));
    let error = mass * EPSILON_SQ;
    Estimate { value, error }
}

// Pfaff and reversal about 1 give (1-z)^(-b) F(-n,b;c;1) F(-n,b;1+b-a;1/(1-z)).
#[cold]
fn euler_reversed(a: f64, b: f64, c: f64, z: C64) -> Option<C64> {
    let (n, a, b) = euler_degree(a, b, c, false)?;
    let w = 1.0 - z;
    let small = w.min_component_abs();
    if power::error(z, b) > HYP2F1_RECUR_TOL || small != 0.0 && below_tilt(b, small, w.linf_norm())
    {
        return None;
    }
    let d = Dd::new(b) - a + 1.0;
    let lead = chu_vandermonde(n, b.into(), c.into(), false).filter(|lead| lead.m != 0.0)?;
    let base = ScaledC64::from(w).normalized();
    let (mut term, mut value, mut mass) = (ScaledC64::ONE, C64::ONE, 1.0);
    for k in (0..n as u32).map(f64::from) {
        let ratio = (k - n) * (b + k) / ((k + 1.0) * (d + k).hi);
        let (m, e) = ratio.is_normal().then(|| frexp_f64(ratio))?;
        term.mantissa = term.mantissa / base.mantissa * m;
        term.exponent += f64::from(e) - base.exponent;
        term = term.normalized();
        let addend = term.to_c64();
        value += addend;
        mass += addend.l1_norm();
    }
    let error = rounding_steps(n) * f64::EPSILON * mass;
    let half = b.round() + ((b - b.round()) * 2.0).round() * 0.5; // Preserve the cut component.
    let power = one_minus_z_pow_sqrt(z, -half) * one_minus_z_pow(z, half - b);
    let mut product = power * c64(lead.m, 0.0) * value;
    product.exponent += f64::from(lead.e);
    let result = product.to_c64();
    ((Estimate { value, error }).accurate() && result.is_finite()).then_some(result)
}

/// `F(-n, c - a; c; z)`, given its `estimate` from the rounded `c - a`.
fn complement(a: f64, c: f64, n: u64, z: C64, estimate: Estimate) -> Estimate {
    // Where c - a rounds by more than the ulp scale of a, the double-double polynomial on the real
    // axis, or else the Pfaff form, uses the exact c - a instead of the rounded one.
    let (c_minus_a, rounding) = two_sum(c, -a);
    if rounding.abs() <= f64::EPSILON * a.abs() || n >= HYP2F1_MAX_FIXED_TERMS {
        return estimate;
    }
    let degree = n as f64;
    if z.is_real()
        && let Some((y, _)) =
            hyp2f1_poly_dd(-degree, Dd::new(c) - a, c, z.re).and_then(dd_candidate)
    {
        // (keeping an estimate that agrees within the accepted double-double error)
        return if (y - estimate.value.re).abs() <= HYP2F1_ETHRESH * y.abs() {
            estimate
        } else {
            Estimate::from(c64(y, 0.0))
        };
    }
    let relative = rounding_change(c_minus_a, rounding, n);
    let rounded = estimated_sum(-degree, c_minus_a, c, n, z, relative);
    let error = estimate.error.max(rounded.error);
    join(pfaff((a, 0.0), c, n, z, Estimate { error, ..estimate }))
}

// F(-n, b; c; z) = (1 - z)^n F(-n, c - b; c; z / (z - 1)) (DLMF 15.8.1), where the tuple is c - b
// rounded and its rounding error, by component
#[cold]
fn pfaff(
    (c_minus_b, rounding): (f64, f64),
    c: f64,
    n: u64,
    z: C64,
    origin: Estimate,
) -> [Estimate<f64>; 2] {
    let x = z / (z - 1.0);
    if !x.is_finite() {
        return [origin.value.re, origin.value.im].map(|value| Estimate {
            value,
            error: origin.error,
        });
    }
    let degree = n as f64;
    let relative = rounding_change(c_minus_b, rounding, n);
    let sum = estimated_sum(-degree, c_minus_b, c, n, x, relative);
    let power = one_minus_z_pow(z, degree);
    let value = (power * sum.value).to_c64();
    // The power and the product each round a component by at most ε |power| |sum|, and the
    // final scaling by less than the spacing of the subnormals.
    let product_error = 2.0 * f64::EPSILON * sum.value.norm();
    let pfaff_error =
        ldexp_sat(power.mantissa.norm() * (sum.error + product_error), power.exponent) + DENORM_MIN;
    // Take each finite component that the Pfaff estimate resolves, and that differs from a
    // less certain origin one by more than its error.
    let select = |new: f64, old: f64| {
        let differs = pfaff_error < origin.error && (new - old).abs() > pfaff_error;
        if new.is_finite() && pfaff_error < new.abs() && (differs || !old.is_finite()) {
            Estimate {
                value: new,
                error: pfaff_error,
            }
        } else {
            Estimate {
                value: old,
                error: origin.error,
            }
        }
    };
    [select(value.re, origin.value.re), select(value.im, origin.value.im)]
}

// Rounding p changes each term of F(-n, p; c; z) by a relative n |rounding| / min |p + j| for
// 0 <= j < n to first order, and by at most twice that while it is below one.
fn rounding_change(p: f64, rounding: f64, n: u64) -> f64 {
    let degree = n as f64;
    let change = degree * rounding.abs();
    let distance = (p + (-p).round().clamp(0.0, degree - 1.0)).abs();
    if change == 0.0 {
        0.0
    } else if change <= distance {
        2.0 * change / distance
    } else {
        f64::INFINITY
    }
}

/// Compare the origin and centered sums by their estimated absolute rounding errors.
#[cold]
fn population(origin: Estimate, other: f64, c: f64, n: u64, z: C64, accept_zero: bool) -> Estimate {
    if origin.accurate() {
        return origin;
    }
    let estimate = centered(n, other, c, z);
    let centered = estimate.value;
    if !centered.is_finite() {
        return origin;
    }
    if rounded_zero(&estimate, accept_zero) {
        return estimate;
    }
    if c > 0.0 {
        let value = select_positive_beta(origin.value, &estimate, n, z);
        return Estimate { value, ..estimate };
    }
    let magnitude = centered.linf_norm();
    // Replace a nonfinite origin result only when the centered estimate resolves a component.
    let limit = if origin.value.is_finite() {
        origin.error
    } else {
        magnitude
    };
    if estimate.error + f64::EPSILON * magnitude < limit {
        estimate
    } else {
        origin
    }
}

fn select_positive_beta(origin: C64, centered: &Estimate, n: u64, z: C64) -> C64 {
    let select = |old: f64, new: f64, uncertainty: f64| {
        let limit = uncertainty + f64::EPSILON * new.abs() + DENORM_MIN;
        if (old.is_finite() && (old - new).abs() > 4.0 * limit)
            || (!old.is_finite() && limit < new.abs())
        {
            new
        } else {
            old
        }
    };
    // |Im(F)| <= n |Im(z)| on the closed disk |1-z| <= 1.
    let imag_uncertainty = if z.re >= z.im.abs() && 2.0 - z.re >= z.im.abs() {
        centered
            .error
            .min(centered.value.im.abs() + (2.0 * n as f64) * z.im.abs())
    } else {
        centered.error
    };
    c64(
        select(origin.re, centered.value.re, centered.error),
        if z.is_real() {
            0.0
        } else {
            select(origin.im, centered.value.im, imag_uncertainty)
        },
    )
}

// The leading coefficient is (b)_n/(c)_n, as a mantissa and a binary scale.
fn leading_coefficient(n: u64, b: f64, c: f64) -> (Dd, i32) {
    let product = |p: f64| {
        let shift = if p.abs() > pow2(384) {
            frexp_f64(p).1
        } else {
            0
        };
        // Each rising factor p + j is exact as a double-double.
        (0..n).fold((Dd::ONE, 0), |(product, scale), j| {
            let product = product * (Dd::new(p) + j as f64).ldexp(-shift);
            let scale = scale + shift;
            if product.hi.abs() > pow2(384) {
                (product.ldexp(-512), scale + 512)
            } else if product.hi.abs() < pow2(-384) {
                let (mantissa, shift) = product.frexp();
                (mantissa, scale + shift)
            } else {
                (product, scale)
            }
        })
    };
    let (num, num_scale) = product(b);
    let (den, den_scale) = product(c);
    let (quotient, exponent) = (num / den).frexp();
    (quotient, num_scale - den_scale + exponent)
}

/// Polynomial in 1 - z and its absolute rounding estimate before the final projection to f64.
fn centered(n: u64, b: f64, c: f64, z: C64) -> Estimate {
    // At the scale floor, the smallest nonzero ordinate squares to a normal.
    // A lower floor shrinks Im(P) / Im(t) relative to Re(P).
    const MIN_EXPONENT: i32 = MIN_SUBNORMAL_EXP - (f64::MIN_EXP - 1) / 2;
    // Estimate double-double roundoff with ε^2 and charge one subnormal per Horner step.
    const UNDERFLOW: f64 = DENORM_MIN / EPSILON_SQ;
    const SCALE_LIMIT: i32 = 384;
    const SIGNIFICAND_BITS: i32 = f64::MANTISSA_DIGITS.cast_signed();
    // Leave two binary64 significands of exponent headroom for the quotient correction.
    const MIN_QUOTIENT: f64 = pow2(f64::MIN_EXP - 1 + 2 * SIGNIFICAND_BITS);
    if c > 0.0
        && z.is_real()
        && (0.0..=1.0).contains(&z.re)
        && let Some(result) = positive_beta_real(n, b, c, z.re)
    {
        return result;
    }
    let (leading, mut scale) = leading_coefficient(n, b, c);
    // Run Horner in t = (1 - z) / 2^exponent, with coefficients from DLMF 15.4.24.
    let w = Dd::ONE - z.re;
    let modulus = w.hi.hypot(z.im);
    let exponent = frexp_f64(modulus).1.max(MIN_EXPONENT);
    let radius = ldexp_f64(modulus, -exponent);
    let t = w.ldexp(-exponent);
    let ordinate = ldexp_f64(z.im, -exponent);
    let square = Dd::new(ordinate) * ordinate;
    let (mut coefficient, mut coefficient_scale) = (Dd::ONE, scale);
    let (mut re, mut im) = (Dd::ONE, Dd::ZERO);
    let mut mass = 1.0;
    let h = Dd::new(c) - b;
    let excess = -h - n as f64;
    // Use one quotient correction when the real centered sum cannot cancel.
    let nonnegative = z.is_real() && z.re <= 1.0 && ((0.0 < b && b < c) || excess >= -1.0);
    let divide = |numerator: Dd, denominator: Dd| {
        if nonnegative && denominator.lo == 0.0 {
            let d = denominator.hi;
            let q = numerator.hi / d;
            if q >= MIN_QUOTIENT {
                let residual = (-q).mul_add(d, numerator.hi) + numerator.lo;
                return Dd::new(q) + residual / d;
            }
        }
        numerator / denominator
    };
    let rescale = |re: Dd, im: Dd, mass, shift: i32| {
        (re.ldexp(-shift), im.ldexp(-shift), ldexp_f64(mass, -shift))
    };
    // Keep a separate scale for weights that can grow after underflow in the Horner scale.
    for j in (1..=n).rev() {
        let j = j as f64;
        let remaining = n as f64 - j;
        scale += exponent;
        let (u, ue) = (h + remaining).frexp();
        let (l, le) = (Dd::new(b) + (j - 1.0)).frexp();
        let (m, e) = divide(coefficient * u * j, l * (remaining + 1.0)).frexp();
        coefficient = m;
        coefficient_scale += e + ue - le;
        let delta = coefficient_scale - scale;
        // A zero coefficient keeps the scale, as it cannot outgrow the accumulators.
        let term = if delta > SCALE_LIMIT && coefficient.hi != 0.0 {
            (re, im, mass) = rescale(re, im, mass, delta);
            scale = coefficient_scale;
            coefficient
        } else {
            coefficient.ldexp(delta)
        };
        // Carry Im(P) divided by Im(t) so even a subnormal ordinate survives Horner.
        (re, im) = (re * t - im * square + term, re + im * t);
        mass = mass * radius + term.hi.abs() + UNDERFLOW;
        let size = mass.max(im.hi.abs());
        if !(pow2(-SCALE_LIMIT)..=pow2(SCALE_LIMIT)).contains(&size) {
            let (_, shift) = frexp_f64(size);
            (re, im, mass) = rescale(re, im, mass, shift);
            scale += shift;
        }
    }
    // Multiply mantissas so that no product underflows before the final scaling.
    let round = |v: Dd, scale: i32| {
        let (v, e) = v.frexp();
        let (v, scale) = (v * leading, scale + e);
        let x = ldexp_f64(v.hi, scale);
        if x.abs() < f64::MIN_POSITIVE {
            v.ldexp(scale - MIN_SUBNORMAL_EXP).round_subnormal_units()
        } else {
            x
        }
    };
    let imag = if z.is_real() {
        0.0
    } else {
        let (u, e) = Dd::new(-z.im).frexp();
        round(im * u, scale + e - exponent)
    };
    let rounding =
        ldexp_f64(mass * leading.hi.abs() * ((40.0 * n as f64 + 64.0) * EPSILON_SQ), scale);
    Estimate {
        value: c64(round(re, scale), imag),
        error: rounding,
    }
}

#[cold]
fn euler_cut_lip(a: f64, b: f64, c: f64, z: C64) -> Option<C64> {
    // Bound the cost of the extra compensated polynomial evaluation.
    const MAX_DEGREE: f64 = 32.0;
    let terminating = |a: f64, b: f64| {
        let (p, low) = two_sum(c, -b);
        let n = -p;
        ((1.0..=MAX_DEGREE).contains(&n) && n.fract() == 0.0 && low == 0.0 && 0.0 < a && a < c)
            .then_some((n, a))
    };
    let (n, a) = terminating(a, b).or_else(|| terminating(b, a))?;
    let d = Dd::new(-n) - a;
    let nearest = d.hi.round();
    let delta = (d - nearest).hi;
    if !(delta != 0.0 && delta.abs() < 0.5 && delta.abs() <= f64::EPSILON * d.hi.abs()) {
        return None;
    }
    let phase = c64(cospi(delta), -z.im.signum() * sinpi(delta));
    let polynomial = hyp2f1_poly_dd(-n, Dd::new(c) - a, c, z.re)?;
    let r = Dd::new(z.re) - 1.0;
    let certified_lip = z.im == 0.0 || {
        // For these ordinates, |1 - z*t| <= x on the vertical segment for 0 <= t <= 1.
        // The beta integral (DLMF 15.6.1) then bounds |P'| by n*x^(n-1).
        // The normalized power contributes |d P|/(x-1).
        let (p, _) = polynomial.to_f64();
        let shift = z.im.abs() * (n * z.re.powf(n - 1.0) + d.hi.abs() * p.abs() / r.hi);
        let limit = f64::EPSILON / 4.0 * p.abs() * phase.min_component_abs();
        p.is_normal() && limit.is_normal() && shift <= limit
    };
    let polynomial = certified_lip.then_some(polynomial)?;
    let (v, err) = polynomial.with_l(d * ln_dd(r)).to_f64();
    let value = phase * (neg_one_pow(nearest) * v);
    ([value.re.abs(), value.im.abs()]
        .into_iter()
        .all(|a| (2.0 * f64::MIN_POSITIVE..=0.5 * f64::MAX).contains(&a))
        && err <= 8.0 * f64::EPSILON)
        .then_some(value)
}

// Unlike in xsf, raise the Ferrers order for F(1/2,1/2;1/2-n;z) (DLMF 14.3.1,
// 14.10.1). This avoids cancellation in the Euler-transformed polynomial.
fn ferrers(n: u64, z: C64) -> C64 {
    let y = z.im;
    let tiny = f64::MIN_POSITIVE.sqrt() * (1.0 - z.re).abs().min(1.0);
    let tiny_phase = y != 0.0 && y.abs() < tiny;
    let z = if tiny_phase {
        c64(z.re, 0.0_f64.copysign(y))
    } else {
        z
    };
    let w = 1.0 - z;
    let ratio = z / w;
    let mut previous = 1.0 / w.sqrt();
    let n_f = n as f64;
    // Sum the differences when successive values can be nearly equal. On the real
    // axis below the equator this also preserves the difference needed for F'_n.
    let (mut value, diff) =
        if (1.0 - ratio).norm_sqr() >= 0.25 || (tiny_phase && (1.0 - 2.0 * z.re) * n_f > 1.0) {
            let mut diff = -ratio * previous;
            let mut value = previous;
            let mut comp = C64::ZERO;
            tools::kahan_step(&mut value, &mut comp, diff);
            for j in 1..n {
                let k = (2.0 * j as f64).powi(2);
                diff = ratio * (previous / (k - 1.0) - diff);
                previous = value;
                tools::kahan_step(&mut value, &mut comp, diff);
            }
            (value, diff)
        } else {
            // At the equator F_n vanishes for odd n. Form 1-r from 1-2z to retain
            // the distance to the root.
            let linear = (1.0 - 2.0 * z) / w;
            let mut value = linear * previous;
            for j in 1..n {
                let k = (2.0 * j as f64).powi(2);
                let next = linear * value + ratio * (previous + previous / (k - 1.0));
                (previous, value) = (value, next);
            }
            (value, value - previous)
        };
    if tiny_phase {
        // z F'_n = -(n+1/2)(F_(n+1)-F_n). Use the next difference divided by z
        // before scaling by Im(z), so even a subnormal ordinate retains its phase.
        let h = diff - previous / ((2.0 * n_f).powi(2) - 1.0);
        let factor = (n_f + 0.5) / w.re;
        let component = if z.re > 1.0 { -h.im } else { h.re };
        let derivative = factor * component;
        let offset = if derivative.is_infinite() {
            (y * component) * factor
        } else {
            y * derivative
        };
        if z.re > 1.0 {
            value.re = offset;
        } else {
            value.im = offset;
            // At the odd equatorial root the leading real part is quadratic.
            // The hypergeometric ODE gives F''(1/2) = (4n+2) F'(1/2).
            if z.re == 0.5 && n % 2 == 1 {
                value.re = -((2.0 * n_f + 1.0) * y) * offset;
            }
        }
    }
    value
}
