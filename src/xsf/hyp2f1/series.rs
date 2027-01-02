//! Gauss series terms, stopping rules, and estimates of the omitted tail.

use core::mem;
use core::ops::{Add, Div, Mul, Range};

use super::estimate::{CONFIRM_BAND, CONTINUED_ROUNDOFF};
use super::power::{self, ScaledC64};
use super::{C64, Cancelled, Estimate, HYP2F1_EPS, HYP2F1_MAXITER, SERIES_ROUNDOFF, c64};
use crate::consts::{DENORM_MIN, LN_EPSILON, SQRT_EPSILON};
use crate::utils::pow2;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::hyp2f1::{HYP2F1_ETHRESH, max_term_root};
use crate::xsf::cephes::lgam;
use crate::xsf::specfun::hypu_pair;
use crate::xsf::tools::{self, series_eval_fixed_length};

/// `tools::series_eval` with the tolerance and term limit of hyp2f1
pub(super) fn series_eval(g: impl FnMut() -> C64) -> C64 {
    tools::series_eval(g, C64::ZERO, HYP2F1_EPS, HYP2F1_MAXITER)
}

// Yield the current term and advance by one recurrence step. All series budgets fit
// in the exact integer range of binary64.
pub(super) fn recurrence(
    mut term: C64,
    mut k: u64,
    step: impl Fn(C64, f64) -> C64,
) -> impl FnMut() -> C64 {
    move || {
        let current = term;
        term = step(term, k as f64);
        k += 1;
        current
    }
}

// Unlike in xsf, also accept double-double parameters to retain pole offsets in the term ratios.
pub(super) fn hypergeometric_series_generator<T>(params: [T; 3], z: C64) -> impl FnMut() -> C64
where
    T: Copy + Add<f64, Output: Into<f64>>,
{
    recurrence(C64::ONE, 0, move |term, k| next_term(term, params, k, z))
}

/// The term k + 1 of the Maclaurin series (DLMF 15.2.1) from its term k
fn next_term<T, M>(term: M, [a, b, c]: [T; 3], k: f64, z: C64) -> M
where
    T: Copy + Add<f64, Output: Into<f64>>,
    M: Mul<f64, Output = M> + Div<f64, Output = M> + Mul<C64, Output = M>,
{
    term * (a + k).into() * (b + k).into() / ((k + 1.0) * (c + k).into()) * z
}

/// The large-c expansion (DLMF 15.12.2) for c >= 1024 |z| (|a| + 1) (|b| + 1)
//
// Unlike in xsf, sum this expansion where it holds, before trying the 1/z connection.
pub(super) fn very_large_c([a, b, c]: [f64; 3], z: C64, z_abs: f64) -> Option<C64> {
    let growth = z_abs * (a.abs() + 1.0) * (b.abs() + 1.0);
    // Next to the cut, the solution that the expansion leaves out, about exp(-c / |z|), has to be
    // below the binary64 range.
    (f64::from(f64::MAX_EXP) * growth <= c && c.is_finite()).then(|| {
        // The first omitted term is far below an epsilon of a b z / c.
        (0..8).rev().map(f64::from).fold(C64::ONE, |sum, k| {
            // Divide by c last, so that a small component does not underflow.
            1.0 + z * ((a + k) * (b + k) / (k + 1.0)) / (c + k) * sum
        })
    })
}

/// The large-c expansion (DLMF 15.12.2) with a tail proven to be below `tol` times the sum, also on
/// the cut.
//
// Let p <= q, P = max(1,p), N = n+q, M = c-q. For n+p > 0, matching coefficients gives the tail
// from n divided by term n as the beta(N,M) mean of F(1,n+p;n+1;zt). Bend t to s ± i s(1-s)/√(N+1)
// away from 1/z. Its angle gives |1-uzt| >= d = (1-s)/√(N+2) for 0 <= u <= 1, so |F| <= d^(-P) as
// in `large_c`. The Jacobian times |t/s|^(N-1) is at most exp(1/2). Since |1-t| <=
// (1-s)^(1-1/(2(N+1))), the exponent of 1-s drops by at most D = (M-1)/(2(N+1)) + P. Integrating
// ψ(x+N)-ψ(x) <= N/(x-1) gives B(N,M-D)/B(N,M) <= exp(ND/(M-1-D)) <= exp(3/4) for 4(N+1)P <= M-1.
// Removing the included term n costs one more unit, so (1 + exp(5/4)) (N+2)^(P/2) < 5 (N+2)^(P/2)
// bounds the rest in units of term n.
pub(super) fn large_c_bounded([a, b, c]: [f64; 3], z: C64, z_abs: f64, tol: f64) -> Option<C64> {
    // Lose at most one leading bit in the first addition, since |1 + abz/c| >= 1 - |abz/c| > 1/2.
    (c > 0.0 && (z_abs / c) * (a * b).abs() < 0.5).then_some(())?;
    let (p, q) = (a.min(b), a.max(b));
    let power = p.max(1.0);
    // N = n + q must meet the series budget and the condition on M, also for the first n + p > 0.
    let largest = (HYP2F1_MAXITER as f64 + q).min((c - q - 1.0) / (4.0 * power) - 1.0);
    ((1.0 - p).max(0.0).floor() + q <= largest).then_some(())?;
    let tol = (tol / 5.0) * (2.0 + largest).powf(-0.5 * power);
    // Form z/(c+k) first, as (k+1)(c+k) can overflow and term/(c+k) can underflow.
    let terms =
        recurrence(C64::ONE, 0, |term, k| term * (z / (c + k)) * ((p + k) * (q + k) / (k + 1.0)));
    let ends = |s: &SeriesStop, _, _, _| {
        s.terms > 1 && s.last >= s.previous || s.terms as f64 + q > largest
    };
    let stop = series_eval_until(terms, tol, ends);
    let n = stop.terms as f64 - 1.0;
    // Bound the ratios until n+p > 0. Halving each time costs at most one extra term in the sum of
    // norms and halves the bound above.
    let ratio = z_abs / c * (-p - n).max(0.0) * ((n + q).abs() / (n + 1.0)).max(1.0);
    (ratio <= 0.5 && stop.sum.value.is_finite()).then_some(stop.sum.value)
}

/// F(a + k, b + k; c + k; z) for c close to max(a, b), as `large_c_bounded` of its Pfaff transform
/// (1 - z)^(-p) F(p, c - q; c + k; z / (z - 1)) (DLMF 15.8.1), p = min(a, b) + k, q = max(a, b),
/// with a separate k so that c - q is not rounded
pub(super) fn large_c_pfaff([a, b, c]: [f64; 3], k: f64, z: C64) -> Option<C64> {
    let (p, q) = (a.min(b) + k, a.max(b));
    let w = z / (z - 1.0);
    // Im F is proportional to a small p, so the tail must be too.
    let tol = f64::EPSILON * p.abs().min(1.0);
    // (c - q is exact where the series is accepted, as c and q then differ by less than a factor 2)
    let sum = large_c_bounded([p, c - q, c + k], w, w.norm(), tol)?;
    Some((power::one_minus_z_pow_sqrt(z, -p) * sum).to_c64())
}

/// H_k = x^k G^(k)(x) for k <= 4 and the relative error of H_0, where G(x) = w^a U(a, 1+a-b, w) at
/// x = -1/w, for a <= b
fn confluent_derivatives(a: f64, b: f64, w: C64, rounding: f64) -> Option<([C64; 5], f64)> {
    let power = power::scaled_pow(w.re.into(), w.im, a);
    // `hypu_pair` needs 1 + a - b <= 1.
    let u = |k: f64| {
        let (u, error) = hypu_pair(Dd::new(a) + k, Dd::new(b) + k, 1.0 + (a - b), w);
        (error + rounding < CONTINUED_ROUNDOFF).then(|| ((power * u).to_c64(), error))
    };
    let (h0, relative) = u(0.0)?;
    h0.norm().is_normal().then_some(())?;
    let h1 = u(1.0)?.0 * (-a * b);
    // G solves the equation of 2F0(a, b; ; x), here differentiated k times.
    let next =
        |k: f64, prev: C64, h: C64| -(w + (a + b + 1.0 + 2.0 * k)) * h - prev * ((a + k) * (b + k));
    let h2 = next(0.0, h0, h1);
    let h3 = next(1.0, h1, h2);
    let h4 = next(2.0, h2, h3);
    Some(([h0, h1, h2, h3, h4], relative))
}

/// 2F1(a, b; c; z) for large c as sum d_k H_k about its confluent limit at x = z/c (DLMF 13.4.8)
//
// The d_k expand c^s Γ(c)/Γ(c+s) in s(s-1)...(s-k+1). Their generating function exp(-t) 0F1(;c;ct)
// gives (k+1)(c+k)d_(k+1) = -2k d_k - d_(k-1), d_0 = 1, d_1 = 0.
pub(super) fn confluent([a, b, c]: [f64; 3], z: C64) -> Option<Estimate> {
    let (a, b) = (a.min(b), a.max(b));
    let w = -c / z;
    // Keep the side of the cut.
    let w = c64(w.re, w.im.copysign(z.im));
    // The H recurrence gives |H_k| <= scale^k max(|H_0|, |H_1|/scale) through k = 6. The first
    // omitted pair is -(H_5/3 + H_6/48)/c^3.
    let scale = w.norm() + 1.0 + 1.5 * (a.abs() + b.abs() + 8.0);
    let q = scale * scale / c;
    let tail = q.powi(3) * (1.0 / (3.0 * scale) + 1.0 / 48.0);
    // Allow four unit roundoffs for the ratio, product, sum and division in -c/z.
    let rounding = 2.0 * scale * f64::EPSILON;
    (tail + rounding < CONTINUED_ROUNDOFF && w.norm().is_normal()).then_some(())?;
    let ([h0, h1, h2, h3, h4], relative) = confluent_derivatives(a, b, w, rounding)?;
    let second = (h3 * (2.0 / 3.0) + h4 * (0.125 * (c - 6.0) / (c + 3.0))) / (c + 2.0);
    let value = h0 + (second - 0.5 * h2) / (c + 1.0);
    // Rounding w by e changes H_0 by e |H_1|, which matters next to a zero.
    let error = relative * h0.norm() + (rounding + tail) * h0.norm().max(h1.norm() / scale);
    (value.is_finite() && error < CONTINUED_ROUNDOFF * value.norm())
        .then_some(Estimate { value, error })
}

/// Truncate the large-c expansion (DLMF 15.12.2) no later than its least term for |z| > 1.
pub(super) fn large_c(params @ [a, b, c]: [f64; 3], z: C64, z_abs: f64) -> Option<Estimate> {
    // In the beta integral (DLMF 15.6.1), the binomial tail divided by its first term is
    // F(1, n + p; n + 1; t z), p = min(a, b). Euler's transform (DLMF 15.8.1) for p > 1
    // bounds it by d^(-p), d <= |1 - t z|. For p <= 1 the integral gives 1/d directly.
    let d = if z.re > 0.0 { z.im.abs() / z_abs } else { 1.0 };
    let tol = f64::EPSILON * (SERIES_ROUNDOFF * d.powf(a.min(b).max(1.0))).min(1.0);
    // Leave room for the products in next_term and exclude the cut.
    (c < HALF_EXPONENT_RANGE.end && tol > 0.0).then_some(())?;
    let real = z.is_real();
    let mut terms = hypergeometric_series_generator(params, z);
    let mut sum = terms();
    let (mut previous, mut mass) = (f64::INFINITY, 1.0);
    for k in 1..=HYP2F1_MAXITER {
        let term = terms();
        let norm = term.norm();
        if norm >= previous {
            break;
        }
        previous = norm;
        let scale = if real {
            sum.re.abs()
        } else {
            sum.min_component_abs()
        };
        // Account for underflow in the division before multiplication by z.
        if norm.max(f64::MIN_POSITIVE * z_abs) < tol * scale {
            let error = SERIES_ROUNDOFF * f64::EPSILON * k as f64 * mass;
            return Some(Estimate { value: sum, error });
        }
        sum += term;
        mass += norm;
    }
    None
}

// Weight the two Gauss series separately. The inverse connection also inspects the
// unweighted terms for underflow.
pub(super) fn connection_terms(
    params: [[f64; 3]; 2],
    w: C64,
    [f, g]: [C64; 2],
    mut observe: impl FnMut(C64, C64),
) -> impl FnMut() -> (C64, C64) {
    let [mut left, mut right] = params.map(|p| hypergeometric_series_generator(p, w));
    move || {
        let (x, y) = (left(), right());
        observe(x, y);
        (f * x, g * y)
    }
}

// Unlike in xsf, bound the sum norm before evaluating it.
#[inline]
pub(super) fn series_term_small(term_norm: f64, sum: C64, tol: f64) -> bool {
    term_norm < series_stop_bound(sum, tol) && term_norm < sum.norm() * tol
}

#[inline]
fn series_stop_bound(sum: C64, tol: f64) -> f64 {
    // |sum| ≤ √2 * linf_norm(sum), so 4 * linf_norm(sum) also covers the factor-of-two
    // hypot allowance.
    (4.0 * sum.linf_norm()) * tol
}

// Keep the term count and last two magnitudes for estimates of the omitted terms.
pub(super) struct SeriesStop {
    pub(super) sum: Cancelled,
    pub(super) terms: u64,
    pub(super) last: f64,
    previous: f64,
}

impl SeriesStop {
    fn with_tail(&self, ratio: f64) -> (Cancelled, f64) {
        (self.sum, geometric_tail(self.last, ratio) / self.sum.value.norm())
    }

    pub(super) fn estimated_tail(&self) -> (Cancelled, f64) {
        self.with_tail(self.last / self.previous)
    }

    pub(super) fn bounded_tail(mut self, ratio_bound: impl FnOnce(f64) -> f64) -> (Cancelled, f64) {
        self.sum.cancellation *= SERIES_ROUNDOFF * self.terms as f64;
        self.with_tail(ratio_bound((self.terms - 1) as f64))
    }
}

/// Sum to relative tolerance `tol`, estimating cancellation as sum(|term|) / |sum|.
pub(super) fn series_eval_cancellation(g: impl FnMut() -> C64, tol: f64) -> SeriesStop {
    series_eval_until(g, tol, |_, _, _, _| false)
}

// The rejection check sees the accumulated mass after each unsuccessful convergence test.
fn series_eval_until(
    mut g: impl FnMut() -> C64,
    tol: f64,
    mut reject: impl FnMut(&SeriesStop, C64, C64, f64) -> bool,
) -> SeriesStop {
    let (mut value, mut abs_sum) = (C64::ZERO, 0.0);
    let mut stop = SeriesStop {
        sum: Cancelled::FAILED,
        terms: 0,
        last: 0.0,
        previous: 0.0,
    };
    for n in 1..=HYP2F1_MAXITER {
        let term = g();
        (stop.terms, stop.previous, stop.last) = (n, stop.last, term.norm());
        abs_sum += stop.last;
        value += term;
        if series_term_small(stop.last, value, tol) {
            stop.sum = Cancelled::from_sum(value, abs_sum);
            break;
        }
        if reject(&stop, term, value, abs_sum) {
            break;
        }
    }
    stop
}

/// The Gauss series (DLMF 15.2.1) up to a term before the lower pole that is below `tol` of the sum
/// without the first term, 1, if the terms only fall until then or may also `grow`
pub(super) fn truncated_series(
    params @ [a, b, c]: [f64; 3],
    z: C64,
    tol: f64,
    grow: bool,
) -> Option<Cancelled> {
    // Leave out the factor a b, as it can underflow.
    let mut last = f64::INFINITY;
    let terms = recurrence(z / c, 1, |term, k| next_term(term, params, k, z));
    let ends = |s: &SeriesStop, term: C64, _, _| {
        let previous = mem::replace(&mut last, term.norm_sqr());
        !(last <= previous || grow && term.is_finite()) || s.terms as f64 >= c.abs()
    };
    let rest = series_eval_until(terms, tol, ends).sum;
    let value = rest.value * a * b;
    let mass = 1.0 + rest.cancellation * value.norm();
    value
        .is_finite()
        .then(|| Cancelled::from_sum(1.0 + value, mass))
}

/// Maclaurin comparison for the near-one expansion, with an early rejection bound.
pub(super) fn series_eval_maclaurin_retry(params: [f64; 3], z: C64, limit: f64) -> Cancelled {
    let [_, _, c] = params;
    let g = hypergeometric_series_generator(params, z);
    let cap = HYP2F1_MAXITER as f64;
    let radius = z.norm_sqr().sqrt();
    // Assume repeatable hypot results with 0 <= hypot(v) <= 2 * |v| for the vectors bounded here.
    // The growth test also needs hypot(v) >= |v| / 2 when |v| >= floor.
    // The radius check keeps the exact norm strictly between one half and two.
    // The [0.75, 1.25] window leaves rounding slack and ensures upper >= 0.75.
    let can_bound =
        params.iter().all(|x| x.abs() <= cap) && c > 0.0 && (0.75..=1.25).contains(&radius);
    if !can_bound {
        return series_eval_cancellation(g, HYP2F1_EPS).sum;
    }

    series_eval_until(g, HYP2F1_EPS, |s, term, sum, abs_sum| {
        let n = s.terms;
        (n.is_power_of_two() || n % 32 == 0)
            && maclaurin_retry_cannot_win(params, radius, n, term, sum, abs_sum, limit)
    })
    .sum
}

/// Whether all remaining Maclaurin terms either lose the cancellation comparison or fail to stop.
fn maclaurin_retry_cannot_win(
    [a, b, c]: [f64; 3],
    radius: f64,
    n: u64,
    term: C64,
    sum: C64,
    abs_sum: f64,
    limit: f64,
) -> bool {
    let k = (n - 1) as f64;
    let (ak, bk) = (a + k, b + k);
    if !(k >= 1.0 && ak > 1.0 && bk > 1.0) {
        return false;
    }
    // Leave room for both upper factors, the complex multiply, and the sum of all terms.
    // Twice the cap bounds each shifted factor. Use a power of two for exact scaling.
    let scale = (2 * HYP2F1_MAXITER).next_power_of_two() as f64;
    // The denominator can shrink a term by scale^2.
    let floor = f64::MIN_POSITIVE * scale * scale;
    // Two products with coordinates below 2 cost a factor of 4. The extra scale covers the
    // sum and roundoff.
    let safe = f64::MAX / (4.0 * scale * scale * scale);
    let (term_upper, sum_upper) = (term.l1_norm().next_up(), sum.l1_norm().next_up());
    if !(term_upper <= safe && sum_upper <= safe) {
        return false;
    }

    // Each positive linear ratio stays between its current value and one. The padding bounds
    // rounding in the ratios and in one generator update, with a floor for underflow.
    let (ra, rb) = (ak / n as f64, bk / (c + k));
    // 64 * EPSILON = 128u covers <16u in the ratios, <40u in the update, and the padding roundoff.
    let pad = 64.0 * f64::EPSILON;
    let upper = radius * ra.max(1.0) * rb.max(1.0) * (1.0 + pad);
    let pending = (HYP2F1_MAXITER - n) as f64;
    if upper < 1.0 {
        // With upper >= 0.75, 1 - upper is exact by Sterbenz's lemma.
        let length = pending.min((upper / (1.0 - upper)).next_up());
        let tail = (term_upper.max(floor) * length).next_up();
        let tail = (tail + pending * floor).next_up();
        // The accumulated mass can only increase, while the rounded sum norm is bounded by
        // twice the magnitude bound, including the rounding of the remaining additions.
        // The factor of two covers hypot.
        let bound = 2.0 * ((sum_upper + tail).next_up() * (1.0 + pending * f64::EPSILON)).next_up();
        return abs_sum / bound >= limit;
    }

    let lower = radius * ra.min(1.0) * rb.min(1.0) * (1.0 - pad);
    let term_lower = term.linf_norm();
    if !(lower >= 1.0 && upper <= 2.0 && term_lower >= floor) {
        return false;
    }
    // All later terms must stay finite and at least as large as their predecessors.
    // Since ln(2) > 1/2, 2^ceil(2 m (upper - 1)) bounds upper^m.
    let exponent = (2.0 * ((upper - 1.0) * pending).next_up()).ceil();
    if exponent >= f64::from(f64::MAX_EXP) || (term_upper * pow2(exponent as i32)).next_up() > safe
    {
        return false;
    }
    // At a later stop test, the current term bounds those added since the check.
    // The factor of eight allows a factor of two each for
    // sum roundoff and for the upper sum and lower term norms in the stopping test.
    let relative_sum = ((sum_upper / term_lower).next_up() + pending).next_up();
    (8.0 * HYP2F1_EPS) * relative_sum < 1.0
}

/// Stop at a small term k >= `first`, returning its index. Weight each |term k| by k + 1 and
/// count |partial sum k| to include rounding in the term ratios, argument and additions.
pub(super) fn series_eval_conditioned(
    mut g: impl FnMut() -> C64,
    tol: f64,
    first: f64,
) -> (Cancelled, f64) {
    let (mut sum, mut bound) = (C64::ZERO, 0.0);
    for n in 1..=HYP2F1_MAXITER {
        let term = g();
        sum += term;
        let (term_norm, sum_norm) = (term.norm(), sum.norm());
        bound += n as f64 * term_norm + sum_norm;
        if term_norm < sum_norm * tol && (n - 1) as f64 >= first {
            return (Cancelled::from_sum(sum, bound), (n - 1) as f64);
        }
    }
    (Cancelled::FAILED, f64::INFINITY)
}

/// (1 - z)^(-e) F(p, q; c; x) if resolved, with the relative error `rounding` of later terms
pub(super) fn gauss_form(
    params: [f64; 3],
    z: C64,
    x: C64,
    e: f64,
    rounding: f64,
) -> Option<Estimate> {
    let x_abs = x.norm();
    let [zero, root] = growth_bounds(([params], x_abs));
    let first = zero.max(root) + 1.0;
    if !(x_abs < 1.0 && first < HYP2F1_MAXITER as f64) {
        return None;
    }
    let series = gauss_series_conditioned(params, x, HYP2F1_EPS, first)?;
    let value = power::pow_1mz(z, -e) * series.value;
    // A subnormal power or product has an absolute rounding error up to DENORM_MIN.
    let error = (f64::EPSILON * series.cancellation + rounding) * value.norm()
        + DENORM_MIN * (series.value.norm() + 1.0);
    let estimate = Estimate { value, error };
    estimate.resolved().then_some(estimate)
}

/// Whether a partial product that gives term `k + 1` of F(p, q; c; x) before `first` can underflow
pub(super) fn gauss_term_underflows([p, q, _]: [f64; 3], k: f64, first: f64, size: f64) -> bool {
    // (a lower bound of the partial products that give the next term)
    let smallest = size * (p + k).abs().min(1.0) * (q + k).abs().min(1.0);
    k < first && !(smallest >= f64::MIN_POSITIVE)
}

/// `series_eval_conditioned` of the Gauss series F(p, q; c; x), unless a product that gives one
/// of its terms before `first` underflows
pub(super) fn gauss_series_conditioned(
    params: [f64; 3],
    x: C64,
    tol: f64,
    first: f64,
) -> Option<Cancelled> {
    let mut generator = hypergeometric_series_generator(params, x);
    let (mut k, mut underflow) = (0.0, false);
    let terms = || {
        let term = generator();
        underflow |= gauss_term_underflows(params, k, first, term.norm());
        k += 1.0;
        term
    };
    let (series, _) = series_eval_conditioned(terms, tol, first);
    (!underflow).then_some(series)
}

/// |term|, by its cheaper squared norm where that is accurate
#[inline]
pub(super) fn cancellation_norm(term: C64) -> f64 {
    let square = term.norm_sqr();
    // A subnormal square of the smaller component has negligible error above this floor.
    if (f64::MIN_POSITIVE / f64::EPSILON..=f64::MAX).contains(&square) {
        square.sqrt()
    } else {
        term.norm()
    }
}

/// The parameters `[α, β, γ]` of two Gauss series F(α, β; γ; w) (DLMF 15.2.1), and |w| < 1
type Regrowth = ([[f64; 3]; 2], f64);

/// Whether term j lies past the growth of a series with the `growth_bounds` [zero, root]
pub(super) fn past_growth(j: f64, [zero, root]: [f64; 2]) -> bool {
    j > zero && (root.is_nan() || j - 1.0 >= root)
}

/// The bounds `[zero, root]` past which the terms of all series decrease: k > zero and
/// k - 1 >= root, unless root is NaN
pub(super) fn growth_bounds<const N: usize>((params, w_abs): ([[f64; 3]; N], f64)) -> [f64; 2] {
    // f64::max skips the NaN root of a negative discriminant.
    params
        .into_iter()
        .fold([0.0, f64::NAN], |[zero, root], [alpha, beta, gamma]| {
            let zero = zero.max(-alpha).max(-beta).max(-gamma);
            [zero, root.max(max_term_root(alpha, beta, gamma, w_abs))]
        })
}

/// ln |t| of the largest term t of F(p, q; r; w) (DLMF 15.2.1) for |w| = x past the first n and the
/// lower pole, or -inf
pub(super) fn ln_regrown_term([p, q, r]: [f64; 3], x: f64, n: f64) -> f64 {
    // The norm of the term ratio falls below one at the pole or where the ratio is 1 or -1.
    let [j, k] = [x, -x].map(|x| (-r).max(max_term_root(p, q, r, x)).ceil());
    let ln_ratio = |k: f64| lgam(p + k) + lgam(q + k) - lgam(r + k) - lgam(1.0 + k) + k * x.ln();
    // Evaluate a shared index once.
    [j, if k == j { f64::NAN } else { k }]
        .into_iter()
        .filter(|&k| r < 0.0 && k > n)
        .map(ln_ratio)
        .reduce(f64::max)
        .map_or(f64::NEG_INFINITY, |y| y + lgam(r) - lgam(p) - lgam(q))
}

/// F(p, q; r; z) for |z| < 1 by the Gauss series (DLMF 15.2.1), ended at a small term before the
/// lower pole, if accurate and the later terms are negligible
//
// Once small, the terms from max(0, -p, -q) on can only grow again up to the largest one past the
// pole: the norm of their ratio increases up to the pole if p < 1 or q < 1, and is 1 at most twice
// otherwise, where they start at 1. If that term is below EPSILON^2, even 1 / EPSILON such terms
// are negligible.
//
// Its index k is at most about (|p| + |q| + |r|) / (1 - |z|). Keep that below 1 / SQRT_EPSILON, as
// the logarithm of the term has a rounding error of about EPSILON k ln(k).
#[cold]
pub(super) fn gauss_before_pole(params @ [p, q, r]: [f64; 3], z: C64) -> Option<Estimate> {
    let x = z.norm();
    let first = (-p).max(-q).max(0.0).ceil();
    let reliable = SQRT_EPSILON * (p.abs() + q.abs() + r.abs()) < 1.0 - x;
    let negligible = ln_regrown_term(params, x, first) < 2.0 * LN_EPSILON;
    (reliable && first < (-r).min(HYP2F1_MAXITER as f64) && negligible)
        .then(|| gauss_series_conditioned(params, z, HYP2F1_EPS, first))
        .flatten()
        .map(Estimate::from)
        .filter(Estimate::accurate)
}

/// Whether the terms of F(p, q; r; w) (DLMF 15.2.1) after a small term `last`, `HYP2F1_EPS` times
/// the sum, can grow past the error estimates that a retry ignores (`CONFIRM_BAND`), unless they
/// seem to cancel to at most that small term
//
// Multiply the ratios, as `ln_max_growth` needs positive ones, and the gamma functions of
// `ln_regrown_term` can take longer than the sum. Each step is a small part of a term of the sum.
pub(super) fn regrows(params @ [p, q, r]: [f64; 3], w: C64, last: f64) -> bool {
    let w_abs = w.norm();
    let bounds @ [zero, root] = growth_bounds(([params], w_abs));
    let end = (zero.max(root) + 1.0).min(last + HYP2F1_MAXITER as f64);
    let ratio = |k: f64| w_abs * (p + k) * (q + k) / ((r + k) * (k + 1.0));
    let grow = |size: f64, from: f64, to: f64| {
        (from as i32..to as i32).fold(size, |size, k| size * ratio(k.into()))
    };
    // The first index past the pole, if in range
    let m = ((-r).floor() + 1.0).max(last).min(end);
    let grown = || {
        // Start where that growth overflows, which also leaves the most room for a decay before it.
        let start = f64::MAX * (HYP2F1_EPS / (CONFIRM_BAND * HYP2F1_ETHRESH));
        let term = grow(start, last, m);
        // The later terms can cancel. If the pole is still ahead and no factor changes sign after
        // it, their sum is usually about as large as term m / (r + m), which drives its equation
        // (DLMF 15.10.1), or as that times the solution (1 - w)^(r - p - q) at w = 1. It can be
        // larger, so only skip it if that is at most the small term. Try that before the slower
        // ratios.
        let past_signs = p + m > 0.0 && q + m > 0.0 && r + m > 0.0 && r + m <= 1.0;
        let growth = || (1.0 - w).norm().powf(r - p - q).max(1.0);
        let negligible = past_signs && term.abs() / (r + m) * growth() <= start;
        !(negligible || grow(term, m, end).is_finite())
    };
    !past_growth(last, bounds) && grown()
}

/// A bound on the sum of the norms of the terms after the terms k of both series
//
// 1 + |x - y| / |k + y| bounds each factor |k + x| / |k + y| of the later term ratios.
pub(super) fn tail_bound((params, w_abs): Regrowth, k: u64, terms: [C64; 2]) -> f64 {
    term_tail_bound(params[0], w_abs, k, terms[0]) + term_tail_bound(params[1], w_abs, k, terms[1])
}

pub(super) fn term_tail_bound(
    [alpha, beta, gamma]: [f64; 3],
    w_abs: f64,
    k: u64,
    term: C64,
) -> f64 {
    let k = k as f64;
    let factor = |x: f64, y: f64| 1.0 + (x - y).abs() / (k + y).max(super::integer_distance(y));
    let paired = factor(alpha, 1.0) * factor(beta, gamma);
    let ratio = w_abs * paired.min(factor(alpha, gamma) * factor(beta, 1.0));
    // (infinite or NaN unless the ratio is below 1)
    term.norm() * ratio / (1.0 - ratio).max(0.0)
}

/// How `series_eval_pairs` ended: at its last small term, at an earlier one (with its own sum and
/// cancellation), or at the term limit
pub(super) enum SumEnd {
    Converged { terms: u64, regrowth_error: f64 },
    Early(Cancelled, u64),
    Exhausted,
}

/// `series_eval_cancellation` of the sums of the pairs of terms, with both norms in the
/// cancellation if `pairs`, ended by a small term past the growth in `regrowth` or by a first one
/// that bounds a negligible tail. Keep an earlier sum with converged real and imaginary parts if
/// the later terms change it by at most twice their roundoff, else also return the recurrence
/// roundoff (k + 1) eps sum(|term|). On exhaustion, flagged, return the earlier sum or NaN. If
/// `minus_first`, also converge relative to the sum after the first pair and fail if that remainder
/// cancels past `CONTINUED_ROUNDOFF`.
#[inline]
pub(super) fn series_eval_pairs(
    mut g: impl FnMut() -> (C64, C64),
    pairs: bool,
    regrowth: Option<Regrowth>,
    minus_first: bool,
) -> (Cancelled, SumEnd) {
    let [zero, root] = regrowth.map_or([f64::NEG_INFINITY, f64::NAN], growth_bounds);
    let (mut sum, mut abs_sum, mut early) = (C64::ZERO, 0.0, None::<(Cancelled, u64)>);
    let mut settled = false;
    let (mut rest, mut rest_abs) = (C64::ZERO, 0.0);
    for k in 0..HYP2F1_MAXITER {
        let (first, second) = g();
        let term = first + second;
        sum += term;
        // Unlike in xsf, estimate cancellation from the term norms.
        let norm_estimate = cancellation_norm(term);
        let term_abs = if pairs {
            cancellation_norm(first) + cancellation_norm(second)
        } else {
            norm_estimate
        };
        abs_sum += term_abs;
        if minus_first && k > 0 {
            rest += term;
            rest_abs += term_abs;
        }
        // Assume hypot is at least half the estimated norm.
        if 0.5 * norm_estimate < series_stop_bound(sum, HYP2F1_EPS)
            && series_term_small(term.norm(), sum, HYP2F1_EPS)
            && (!minus_first || term.norm() <= rest.norm() * HYP2F1_EPS)
        {
            let mut result = if minus_first && Cancelled::from_sum(rest, rest_abs).is_continued() {
                Cancelled::FAILED
            } else {
                Cancelled::from_sum(sum, abs_sum)
            };
            // Unlike in xsf, sum past a small term while later terms can grow again.
            let bounded = |r| series_term_small(tail_bound(r, k, [first, second]), sum, HYP2F1_EPS);
            let past = past_growth(k as f64, [zero, root]);
            // Unlike in xsf, let the real and imaginary parts both converge, unless they overflow.
            let small = |part: f64, sum: f64| part.abs() <= sum.abs() * HYP2F1_EPS;
            let parts_small =
                !sum.is_finite() || (small(term.re, sum.re) && small(term.im, sum.im));
            if parts_small && (past || (!settled && regrowth.is_some_and(bounded))) {
                let mut regrowth_error = 0.0;
                if let Some((early, terms)) = early {
                    let roundoff = f64::EPSILON * abs_sum;
                    if (sum - early.value).norm() > 2.0 * roundoff {
                        regrowth_error = (k + 1) as f64 * roundoff;
                    } else if settled {
                        result.value = early.value;
                        return (result, SumEnd::Early(early, terms));
                    }
                }
                let end = SumEnd::Converged {
                    terms: k + 1,
                    regrowth_error,
                };
                return (result, end);
            }
            if !settled {
                early = Some((result, k + 1));
                settled = parts_small;
            }
        }
    }
    (early.map_or(Cancelled::FAILED, |(early, _)| early), SumEnd::Exhausted)
}

/// The sum of the terms after `last` of a geometric series in `ratio`, or infinity unless that is
/// below one
pub(super) fn geometric_tail(last: f64, ratio: f64) -> f64 {
    if ratio < 1.0 {
        let product = last * ratio;
        if product < f64::MIN_POSITIVE && last > 0.0 && ratio > 0.0 {
            // Round outward before division can magnify a subnormal product's rounding error.
            return (product.next_up() / (1.0 - ratio).next_down()).next_up();
        }
        product / (1.0 - ratio)
    } else {
        f64::INFINITY
    }
}

/// `series_eval_cancellation`, but converged only after three successive small terms
/// and when the generator allows stopping
//
// One term of the limit or paired series can vanish with its logarithmic coefficient.
pub(super) fn series_eval_settled<T: Copy + Default + Into<C64> + Add<Output = T>>(
    limit: u64,
    mut g: impl FnMut(f64) -> (T, bool),
) -> Cancelled {
    let (mut sum, mut abs_sum, mut small) = (T::default(), 0.0, 0);
    for k in 0..limit {
        let (term, can_stop) = g(k as f64);
        sum = sum + term;
        let (sum, term) = (sum.into(), term.into());
        let (term_norm, sum_norm) = (term.norm(), sum.norm());
        abs_sum += term_norm;
        if sum_norm.is_nan() {
            break;
        }
        small = if term_norm < sum_norm * HYP2F1_EPS {
            small + 1
        } else {
            0
        };
        if small >= 3 && can_stop {
            return Cancelled::from_sum(sum, abs_sum);
        }
    }
    Cancelled::FAILED
}

pub(super) const HYP2F1_MAX_FIXED_TERMS: u64 = 1 << 20;

/// `series_eval_fixed_length`, or NaN if that would sum more than `HYP2F1_MAX_FIXED_TERMS` terms
//
// Unlike in xsf (scipy/xsf#388), cap num_terms.
pub(super) fn series_eval_finite(g: impl FnMut() -> C64, num_terms: u64) -> C64 {
    if num_terms > HYP2F1_MAX_FIXED_TERMS {
        return C64::NAN;
    }
    series_eval_fixed_length(g, C64::ZERO, num_terms)
}

// Accumulate the term count and L1 mass used in the roundoff estimates of Gauss sums.
#[derive(Default)]
pub(super) struct TermMass {
    pub(super) count: f64,
    pub(super) mass: f64,
}

impl TermMass {
    pub(super) fn measure(&mut self, mut terms: impl FnMut() -> C64) -> impl FnMut() -> C64 {
        move || {
            let term = terms();
            self.count += 1.0;
            self.mass += term.l1_norm();
            term
        }
    }
}

/// The generator, adding the norm of its k-th term (from 1) times k to `abs_sum`
pub(super) fn weighted<'s>(
    mut g: impl FnMut() -> C64 + 's,
    abs_sum: &'s mut f64,
) -> impl FnMut() -> C64 + 's {
    let mut k = 0.0;
    move || {
        let term = g();
        k += 1.0;
        *abs_sum += k * term.norm();
        term
    }
}

/// The magnitudes that leave half the exponent range for another factor
pub(super) const HALF_EXPONENT_RANGE: Range<f64> = pow2(f64::MIN_EXP / 2)..pow2(f64::MAX_EXP / 2);

/// `factor` times the terms of `hypergeometric_series_generator`, but with a separate scale, so
/// that the terms can underflow and grow again, or with `UNDERFLOW_ONLY`, only until a rescaling
/// gives the scale a positive exponent
pub(super) fn scaled_series_generator<const UNDERFLOW_ONLY: bool, T, F>(
    params: [T; 3],
    w: C64,
    factor: F,
) -> impl FnMut() -> C64
where
    T: Copy + Add<f64, Output: Into<f64>>,
    F: Copy + Mul<C64, Output = C64>,
    ScaledC64: Mul<F, Output = ScaledC64>,
{
    let (mut term, mut k) = (ScaledC64::ONE, 0.0);
    move || {
        let output = if term.exponent == 0.0 {
            factor * term.mantissa
        } else {
            (term * factor).to_c64()
        };
        // Unlike in xsf, rescale past half the exponent range, and redo the update that left it,
        // or with `UNDERFLOW_ONLY`, only below it or while rescaled.
        let plain = next_term(term.mantissa, params, k, w);
        let norm = plain.linf_norm();
        let Range { start, end } = HALF_EXPONENT_RANGE;
        if norm >= start && (norm < end || UNDERFLOW_ONLY && term.exponent == 0.0) {
            term.mantissa = plain;
        } else {
            let scaled = next_term(term, params, k, w).normalized();
            term = if UNDERFLOW_ONLY && scaled.exponent > 0.0 {
                scaled.to_c64().into()
            } else {
                scaled
            };
        }
        k += 1.0;
        output
    }
}

#[cfg(test)]
mod tests {
    use super::super::power::ldexp_sat;
    use super::*;
    use crate::consts::DENORM_MIN;
    use crate::xsf::c64::c64;
    use crate::xsf::cephes::dd_real::DoubleDouble as Dd;

    #[test]
    fn scaled_series_generator_range() {
        for ([p, q, r], term) in
            [([300, 300, 99], 999), ([350, 350, 240], 917), ([-1074, 600, 60], 3)]
        {
            let params = [p, q, r].map(|n| Dd::new(ldexp_sat(1.0, n.into())));
            let mut terms = scaled_series_generator::<false, _, _>(params, c64(0.5, 0.0), 1.0);
            let [_, _, last] = [(); 3].map(|()| terms());
            assert_eq!(last, c64(pow2(term), 0.0));
        }
        let params = [300, 300, 80].map(|n| Dd::new(pow2(n)));
        let mut terms = scaled_series_generator::<false, _, _>(params, c64(0.5, DENORM_MIN), 1.0);
        let [_, term] = [(); 2].map(|()| terms());
        assert_eq!(term, c64(pow2(519), pow2(-554)));
    }

    #[test]
    fn test_ln_regrown_term_next_to_pole() {
        // The first term past the pole is the largest one.
        let (params, x) = ([-49.5, -49.999, -50.001], 0.014);
        let mut terms = hypergeometric_series_generator(params, c64(x, 0.0));
        let norms: Vec<f64> = (0..60).map(|_| terms().norm()).collect();
        let largest = norms[51..].iter().copied().fold(0.0, f64::max);
        assert_eq!(largest, norms[51]);
        assert!((ln_regrown_term(params, x, 50.0) - largest.ln()).abs() < 1e-9);
    }

    #[test]
    fn test_gauss_before_pole_near_unit_circle() {
        // The terms grow again up to an index above 1e19, so that the result is near -1e113 (Arb).
        let params = [(-1.0_f64).next_up(), -2.8, -3000.5];
        assert!(gauss_before_pole(params, c64(0.6, 0.8_f64.next_down())).is_none());
        assert!(gauss_before_pole(params, c64(0.06, 0.08)).is_some());
    }

    #[test]
    fn test_regrows_cancelling_terms() {
        // The later terms reach 4e9 times the sum, but add up to 1e-16 times it (Arb).
        assert!(!regrows([5.15, -122.8, -220.3], c64(0.8262, -0.2155), 54.0));
        // They make up nearly all of the sum.
        assert!(regrows([-33.35, 14.07, -57.42], c64(0.7832, -0.1827), 37.0));
    }
}
