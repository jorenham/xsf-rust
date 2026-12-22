//! Divergent `p > q + 1` Borel summation and `2F0` evaluation via `hypu`.

use core::cell::OnceCell;
use core::f64::consts::{FRAC_PI_2, LN_2, PI};
use core::iter::{once, successors};

use super::asymptotic::{Alg, asymptotic_sum, pfq_alg, pfq_alg_dd, pfq_continuation};
use super::gamma::{gamma_complex_dd, scaled_gamma_ratio_dd};
use super::series::{pfq_terms, pfq_weniger_dd};
use super::{
    Dd, Estimate, OrBetter, PFQ_DD_MAXITER, PFQ_INACCURATE, PFQ_MAXITER, PFQ_TOL, SeriesReal,
    add_exp, descending, ldexp_i64, ln_dd, pfq_settled, quad,
};
use crate::consts::{EPSILON_SQ, LN_EPSILON, SQRT_EPSILON};
use crate::ext::HYP2F1_RECUR_NEAR_INT;
use crate::ext::quadpack::quad_within;
use crate::utils::{integer_distance, is_nonpos_int, pow2};
use crate::xsf::ComplexDd;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::{frexp_f64, two_prod, two_sum};
use crate::xsf::cephes::hyp2f1::HYP2F1_RECUR_MIN;
use crate::xsf::cephes::{gamma, igam_fac};
use crate::xsf::cloggamma;
use crate::xsf::xsf_hypu_digits;
use crate::{bessel_k, digamma, gammaln, gammasgn};

/// Digits of U beyond those of `PFQ_TOL` that `chgu` must estimate for the Borel sum of 2F0 to be
/// taken before the other methods, as these are often more accurate (measured)
const CHGU_DIGITS_MARGIN: f64 = 1.0;
/// pFq for `p > q + 1` and `z < 0` by `pfq_alg_dd`, or `None` if it may or may not overflow
fn pfq_borel_dd(a: &[f64], b: &[f64], z: f64) -> Option<Estimate> {
    Estimate::scaled_certain(pfq_alg_dd(a, b, z)?)
}

/// pFq for `p > q + 1` and `z < 0`, where the series diverges: its Borel sum
///
/// That is the Meijer G function of DLMF 16.5.1, whose residues at the poles of the
/// `Gamma(a_i + s)` sum to `pfq_alg`. For small `|z|`, where those cancel, it is the series up
/// to its smallest term, as for 2F0, or else its Weniger transformation in double-double. The
/// residues come first, as the steps of Weniger can stall where some terms nearly vanish, e.g.
/// for an `a_i` near a non-positive integer. Where none of these is accurate, the residues are
/// in double-double, as for 2F0.
pub(super) fn pfq_borel(a: &[f64], b: &[f64], z: f64) -> Option<Estimate> {
    // the term ratios are about n^d |z|, so that the terms are smallest near n = |z|^(-1/d)
    let d = (a.len() - b.len() - 1) as f64;
    // (capped as for 2F0)
    let scale = z.abs().powf(-1.0 / d).min(f64::EPSILON.recip());
    let terms = once(1.0).chain(pfq_terms(a, b, z));
    let settled = pfq_settled(a, b).ceil();
    let series = || Some(Estimate::absolute(asymptotic_sum(terms, settled, scale, |_| 0.0)));
    let residues = || Some(Estimate::scaled(add_exp(pfq_alg(a, b, z, Alg::Value)?)?, None));
    series()
        .or_better(residues)
        .or_better(|| pfq_weniger_dd(a, b, z, settled))
        .or_better(|| pfq_borel_dd(a, b, z))
}

// The Laplace kernel (1 + |z| X Y)^(-a) lies in [0,1] and is symmetric in X,Y.
#[cold]
pub(super) fn hyp3f0_near_coincident(a: &[f64], b: &[f64], z: f64) -> Option<Estimate> {
    let mut upper: [f64; 3] = a.try_into().ok()?;
    upper.sort_unstable_by(f64::total_cmp);
    let [lo, mid, hi] = upper;
    let delta = mid - lo;
    // The symmetrized Gamma density ratio is cosh(delta*ln(X/Y))/M,
    // with M = Γ(lo)*Γ(hi)/Γ(mid)^2. The absolute error is at most
    // 1 - 1/M <= ln(M) <= delta² (1/lo² + 1/lo), using the trigamma series (DLMF 5.15.1).
    let ratio = delta / lo;
    let bound = 2.0 * ratio * (ratio + delta); // allow for rounding in the bound
    // The bound forces mid - lo < lo. Equal spacings then give exact subtractions by Sterbenz.
    if b.is_empty() && lo > 0.0 && delta > 0.0 && delta == hi - mid && bound <= PFQ_TOL {
        let mut centered = pfq_borel(&[mid; 3], &[], z).filter(|e| e.y.is_normal() && e.y > 0.0)?;
        centered.err += bound / centered.y;
        centered.is_accurate().then_some(centered)
    } else {
        None
    }
}

// The positive-shape 3F0 at -t is E[(1+tXY)^(-a)] for independent
// unit-scale Gamma variables X and Y with shapes b and c, respectively.
#[cold]
pub(super) fn hyp3f0_gamma_product(upper: &[f64], lower: &[f64], z: f64) -> Option<Estimate> {
    let [c, b, a] = descending(<[f64; 3]>::try_from(upper).ok()?);
    let s = b + c;
    // The density of 2 sqrt(XY) vanishes at zero for b >= 1. Keep its power and
    // gamma factors well within binary64 range on the finite integration interval.
    if !(lower.is_empty() && a > 0.0 && b >= 1.0 && s <= 64.0) {
        return None;
    }
    let root = (-z).sqrt() / 2.0;
    // U ≤ X+Y ~ Gamma(s), and E[exp((X+Y)/2)] = 2^s. At this endpoint
    // Markov's inequality bounds the omitted probability by less than epsilon^2.
    let end = 2.0 * LN_2 * (s + 106.0);
    // U = 2 √(XY) has density 2 (u/2)^(b+c-1) K_(b-c)(u)/(Γ(b) Γ(c)).
    // root*u = sinh(w) resolves the scale of (1+(root*u)^2)^(-a).
    let hi = (root * end).asinh();
    // Allow for the rounded abscissa in the powers, the Bessel value and normalization.
    let rounding = f64::EPSILON * (64.0 + 3.0 * s + (0.5 * s + a) * hi);
    if rounding >= PFQ_TOL {
        return None;
    }
    let f = |w: f64| {
        let u = w.sinh() / root;
        let k = if b == c {
            crate::bessel_k0(u)
        } else {
            bessel_k(c - b, u)
        };
        (u / 2.0).powf(s - 1.0) * k * w.cosh().powf(1.0 - 2.0 * a)
    };
    let (sum, error) = quad(f, 0.0, hi, 0.0, PFQ_TOL / 4.0);
    let norm = 2.0 / (root * gamma(b) * gamma(c));
    let value = norm * sum;
    let tail = f64::EPSILON.powi(2) * hi.cosh().powf(-2.0 * a);
    let result = Estimate::absolute((value, norm * error + tail + rounding * value));
    ((f64::MIN_POSITIVE..=1.0).contains(&value) && result.is_accurate()).then_some(result)
}

/// Integrate the Pfaff series of 2F1(a, u; b; zt) termwise (DLMF 15.8.1 and 16.5.3). For T ~
/// Gamma(c, 1) and w = -zT/(1-zT), let M_k = E[(1-w)^a w^k]. Averaging the negative binomial
/// probabilities gives p_k = (a)_k M_k / k! and 3F1 averages (b-u)_k / (b)_k under p.
fn hyp3f1_miller(a: f64, u: f64, c: f64, b: f64, z: f64) -> Option<Estimate> {
    // The r-th falling factorial moment of p is (a)_r (c)_r |z|^r. By AM-GM on each rising
    // factorial, this n gives P(k > n) <= 4^-r = epsilon^2.
    let r = f64::from(f64::MANTISSA_DIGITS - 1);
    let h = (r - 1.0) / 2.0;
    let n = r + (4.0 * (a + h) * (c + h) * -z).ceil();
    if !(a > 0.0 && n <= f64::from(PFQ_MAXITER) && b + n >= u) {
        return None;
    }
    // Match M_0 before normalizing. The missing moments then increase from zero to M_(n+1) by the
    // same recurrence forwards. Their weighted sum through n is at most (n+1) p_(n+1) / a. Allow
    // for both sums and the double-double operations per step.
    let tail = (1.0 + (n + 1.0) / a) * EPSILON_SQ;
    let error = 2.0 * (tail + 16.0 * n * Dd::EPSILON);
    // Predict rejection in f64 if the error radius alone exceeds a full ulp. This saves a long
    // double-double pass when quadrature only needs a short Pfaff polynomial.
    let n = n as u32;
    let (approx, bound) = hyp3f1_moments::<f64>(a, u, c, b, z, n)?;
    if !(error * bound <= f64::EPSILON * approx.abs()) {
        return None;
    }
    let (y, bound) = hyp3f1_moments::<Dd>(a, u, c, b, z, n)?;
    let err = error * bound;
    (y.hi.is_normal() && (y - err).hi == (y + err).hi).then(|| Estimate::new(y.hi, f64::EPSILON))
}

/// Integration by parts gives (c+k) D_k = M_(k+1)/|z| + (a+k+1) D_(k+1) for D_k = M_k - M_(k+1).
/// Recur backwards from M_n = 1, M_(n+1) = 0, accumulating both sums by Horner's rule.
fn hyp3f1_moments<T: SeriesReal>(
    a: f64,
    u: f64,
    c: f64,
    b: f64,
    z: f64,
    n: u32,
) -> Option<(T, f64)> {
    let [a, u, c, b, z, one] = [a, u, c, b, z, 1.0].map(T::from_f64);
    let x = one / -z;
    let [mut m, mut d, mut sum, mut norm] = [one; 4];
    let mut bound = 1.0;
    for k in (0..n).rev().map(f64::from) {
        let ak = a + k;
        d = (x * m + (ak + 1.0) * d) / (c + k);
        m = m + d;
        let p = ak / T::from_f64(k + 1.0);
        let bk = b + k;
        let q = (bk - u) / bk;
        norm = m + p * norm;
        sum = m + p * q * sum;
        // Bound every coefficient by the product of its growing factors (none past n).
        bound *= q.to_f64().abs().max(1.0);
        // Overflow of d or m also propagates to norm in this step.
        if !norm.to_f64().is_finite() || !sum.to_f64().is_finite() || !bound.is_finite() {
            return None;
        }
    }
    Some((sum / norm, bound))
}

/// 3F1 for `z < 0` as the Laplace transform of 2F1 in its largest upper parameter `c > 0`, the
/// Borel sum of its series (DLMF 16.5.3)
#[cold]
pub(super) fn hyp3f1_laplace(a: &[f64], b: &[f64], z: f64) -> Option<Estimate> {
    let [c, a1, a2] = descending(<[f64; 3]>::try_from(a).ok()?);
    let &[b1] = b else { return None };
    (c > 0.0 && z < 0.0).then_some(())?;
    if let Some(y) = hyp3f1_miller(a2, a1, c, b1, z) {
        return Some(y);
    }
    let f = |t: f64| crate::hyp2f1(a1, a2, b1, z * t);
    // As 2F1(zt) = O(t^max(0, -a2)) (DLMF 15.8.2), up to a log factor if a1 = a2 < 0, the integrand
    // is O(t^k e^(-t)) for t >= 1, and t^k e^(-t) <= (2k/e)^k e^(-t/2), so that its tail past `hi`
    // is at most C epsilon^2 in absolute terms, with an input-dependent C. The error estimate is
    // the quadrature error alone, trusting the selected 2F1 estimate.
    let k = (c - 1.0 - a2.min(0.0)).max(1.0);
    let hi = 2.0 * (k * ((2.0 * k).ln() - 1.0) + LN_2 - gammaln(c) - 2.0 * LN_EPSILON);
    let (sum, err) = if c >= 1.0 {
        // Unlike in xsf, try the inverse series in the tail for decaying 2F1 below the recurrence
        // threshold. The Pfaff series can take thousands of terms there as z*t tends to -infinity.
        // Near an integer gap, the two terms of DLMF 15.8.2 can grow like the reciprocal distance
        // to that integer and cancel. Leave them to hyp2f1, which can combine them analytically.
        let inverse = a2 > 0.0
            && b1 < 0.0
            && a1.max(-b1) < HYP2F1_RECUR_MIN
            && integer_distance(a1 - a2) > HYP2F1_RECUR_NEAR_INT;
        // Require decay from the start in the a1 series by bounding each ratio factor by its
        // initial value or its limit.
        let decay = a1.max(1.0) * (1.0 + a1 - b1) / (1.0 + a1 - a2);
        let g = |t: f64| {
            let weight = igam_fac(c, t) / t;
            let x = z * t;
            let y = (inverse && t > c && weight < SQRT_EPSILON && -x > decay.max(2.0))
                .then(|| pfq_continuation(&[a1, a2], b, x)?.accurate())
                .flatten();
            weight * y.unwrap_or_else(|| f(t))
        };
        quad_within(g, 0.0, hi, PFQ_TOL / 4.0, PFQ_TOL)
    } else {
        // t = u^(1/c) removes the singularity of t^(c - 1)
        let norm = gamma(c + 1.0).recip();
        let g = |u: f64| {
            let t = u.powf(c.recip());
            norm * (-t).exp() * f(t)
        };
        quad_within(g, 0.0, hi.powf(c), PFQ_TOL / 4.0, PFQ_TOL)
    };
    Some(Estimate::absolute((sum, err)))
}

/// pFq for `p > q + 1` and `z < 0`: its Mellin-Barnes integral (DLMF 16.5.1) on a line `Re s = σ`
/// right of the poles of all `Γ(a_i + s)`, plus the terms `t_n` for the poles `n < σ` of `Γ(-s)`
/// left of it
#[cold]
pub(super) fn pfq_mellin_barnes(a: &[f64], b: &[f64], z: f64) -> Option<Estimate> {
    let lo = a.iter().fold(f64::NEG_INFINITY, |m, &v| m.max(-v));
    // (not where the integrand underflows at τ = 0, as it can still peak later)
    let line = |sigma: f64, h: f64, tol: f64| {
        mellin_barnes_line(a, b, z, sigma, h, tol, f64::MIN_POSITIVE, PFQ_MAXITER)
    };
    // The line midway between the pole n of Γ(-s) and the next pole left of it, and its distance δ
    // to both (a gap of at least 1/2 for n >= n0)
    let gap = |n: f64| {
        let left = if n == 0.0 { lo } else { lo.max(n - 1.0) };
        ((left + n) / 2.0, (n - left) / 2.0)
    };
    let size = |n: f64| Some(line(gap(n).0, 0.5, SQRT_EPSILON)?.2);
    let terms = once(1.0).chain(pfq_terms(a, b, z));
    let (_, n, series, series_abs) = best_line(terms, lo + 0.5, size)?;
    // Steps 2h err by about e^(-2πδ/2h) = epsilon, steps h far less. δ is capped at 1/2, as the
    // integrand can grow away from the line.
    let (sigma, delta) = gap(n);
    let (integral, coarse, _, rounding, _) =
        line(sigma, PI * delta.min(0.5) / -LN_EPSILON, f64::EPSILON)?;
    // (each step of the terms rounds about p + q + 2 times)
    let steps = n * (a.len() + b.len() + 2) as f64;
    let error = (integral - coarse).abs() + f64::EPSILON * (rounding + steps * series_abs);
    Some(Estimate::absolute((series + integral, error)))
}

/// The least sum of `|t_k|` for `k < n` plus `size(n)`, the integral of the magnitude on the line
/// left of the pole `n`, with its `n` and the sums of `t_k` and `|t_k|`, up to where it stops
/// falling for `n >= n0`
fn best_line(
    terms: impl Iterator<Item = f64>,
    n0: f64,
    mut size: impl FnMut(f64) -> Option<f64>,
) -> Option<(f64, f64, f64, f64)> {
    let mut best: Option<(f64, f64, f64, f64)> = None;
    let (mut series, mut series_abs) = (0.0, 0.0);
    for (n, t) in (0..PFQ_MAXITER).map(f64::from).zip(terms) {
        if n >= n0 {
            let Some(abs) = size(n) else { break };
            let cost = series_abs + abs;
            if best.is_some_and(|(min, ..)| !(cost < min)) {
                break;
            }
            best = Some((cost, n, series, series_abs));
        }
        series += t;
        series_abs += t.abs();
    }
    best
}

/// The integral of `pfq_mellin_barnes` on the line `Re s = sigma` by the trapezoidal rule with
/// steps `h` and `2h`, that of its magnitude, its rounding error in `ε`, and the `τ` where it stops
/// as the integrand is at most `tol` times the integral of its magnitude
///
/// It is over `τ >= 0` by conjugate symmetry. As the integrand decays at least like `e^(-3πτ/2)`
/// (DLMF 5.11.9), it stops past its peak. `None` after `nodes` steps, or if the integral of the
/// magnitude is not finite, or below `min` already at `τ = 0`.
fn mellin_barnes_line(
    a: &[f64],
    b: &[f64],
    z: f64,
    sigma: f64,
    h: f64,
    tol: f64,
    min: f64,
    nodes: u32,
) -> Option<(f64, f64, f64, f64, f64)> {
    // ln|Π Γ(b_j) / Π Γ(a_i)|, the sum of the magnitudes of its terms, and its sign
    let (ln_norm, norm_rounding, sign) = (a.iter().map(|&v| (v, -1.0)))
        .chain(b.iter().map(|&v| (v, 1.0)))
        .fold((0.0, 0.0, 1.0), |(ln, l1, sign), (v, e)| {
            let g = gammaln(v);
            (ln + e * g, l1 + g.abs(), sign * gammasgn(v))
        });
    // f(s) = Γ(-s) Π Γ(a_i + s) / Π Γ(b_j + s) (-z)^s |Π Γ(b_j) / Π Γ(a_i)|, and l1, the sum of the
    // magnitudes of the s-dependent parts of its logarithm, which bounds its rounding error in ε
    let integrand = |s: C64| {
        let parts = (a.iter().map(|&v| cloggamma(s + v)))
            .chain([cloggamma(-s), s * (-z).ln()])
            .chain(b.iter().map(|&v| -cloggamma(s + v)));
        let (v, l1) = parts.fold((C64::from(ln_norm), 0.0), |(v, l1), u| (v + u, l1 + u.l1_norm()));
        (v.exp(), l1)
    };
    let (mut fine, mut coarse, mut abs, mut rounding) = (0.0, 0.0, 0.0, 0.0);
    let mut prev = f64::INFINITY;
    for k in 0..nodes {
        let (g, l1) = integrand(c64(sigma, f64::from(k) * h));
        let w = if k == 0 { 0.5 } else { 1.0 };
        let (re, m) = (w * g.re, w * g.norm());
        fine += re;
        coarse += if k % 2 == 0 { 2.0 * re } else { 0.0 };
        abs += m;
        rounding += m * l1;
        if !(min..=f64::MAX).contains(&abs) {
            break;
        }
        if m < prev && m <= tol * h * abs {
            let scale = sign * h / PI;
            let rounding = h / PI * rounding + norm_rounding * (scale * fine).abs();
            return Some((scale * fine, scale * coarse, h / PI * abs, rounding, f64::from(k) * h));
        }
        prev = m;
    }
    None
}

/// `pfq_mellin_barnes` in double-double, for where it cancels, on the line where it cancels least,
/// and with steps that the poles `k` of `Γ(-s)` on both sides of the line don't limit
#[cold]
pub(super) fn pfq_mellin_barnes_dd(a: &[f64], b: &[f64], z: f64) -> Option<Estimate> {
    const MIDDLE: f64 = 0.5 - pow2(-9);
    let lo = a.iter().fold(f64::NEG_INFINITY, |m, &v| m.max(-v));
    // (also where f underflows, if it doesn't grow later)
    let line = |sigma: f64, h: f64, tol: f64, nodes: u32| {
        let decays = mellin_barnes_decay(a, b, c64(sigma, 1.0)) > 0.0;
        let min = if decays { 0.0 } else { f64::MIN_POSITIVE };
        mellin_barnes_line(a, b, z, sigma, h, tol, min, nodes)
    };
    // (accurate enough to compare lines, and for the logarithm of M below, with steps by the width
    // of f on the last line)
    let mut wide = 1.0;
    let mut size = |sigma: f64| {
        let (.., abs, _, end) = line(sigma, wide, 1e-3, PFQ_DD_MAXITER)?;
        wide = f64::max(end / 32.0, 1.0);
        Some(abs)
    };
    // Left of all k, take the line near the saddle point, where |f| is smallest on the real axis,
    // as f oscillates least there: bisect for the zero of d/ds ln|f|, at least 1 from the poles, as
    // the steps are proportional to that distance. For b + s < 1/2, leave out the sine of the
    // reflection formula (DLMF 5.5.3), as its zeros are not saddle points.
    let slope = |s: f64| {
        let upper = a.iter().map(|&v| digamma(v + s)).sum::<f64>();
        let lower = b.iter().map(|&v| digamma((v + s).max(1.0 - v - s)));
        (-z).ln() - digamma(-s) + upper - lower.sum::<f64>()
    };
    let (saddle, _) = (0..8).fold((lo / 2.0, (-2.0 - lo).max(0.0) / 4.0), |(s, step), _| {
        (if slope(s) < 0.0 { s + step } else { s - step }, step / 2.0)
    });
    // Else take it about midway between two k, but not where 1 / Γ(b_j + s) = 0 for a simple b_j,
    // as `cloggamma` has no value there.
    let sigma = |n: f64| if n == 0.0 { saddle } else { n - MIDDLE };
    let mut iter = once(Dd::ONE).chain(pfq_terms(a, b, z));
    let mut terms = Vec::new();
    let sizes = iter.by_ref().inspect(|&t| terms.push(t)).map(|t| t.hi);
    let (cost, n, ..) = best_line(sizes, lo + 1.0, |n| size(sigma(n)))?;
    let sigma = sigma(n);
    // The sum with steps h errs by at most M / (e^(2πδ/h) - 1) for each side of the line, where M
    // is the integral of |f| on the line at a distance δ on that side, with no poles between them
    // other than the k (Trefethen and Weideman, SIAM Rev. 56 (2014) 385, theorem 5.1).
    let mut bounds =
        |lines: [f64; 3]| lines.map(|s| ((s - sigma).abs(), size(s).unwrap_or(f64::INFINITY)));
    // (nearer than 8 on the left, as those on the right don't allow larger steps)
    let left = bounds([0.25, 0.5, 0.875].map(|r| sigma - r * (sigma - lo).min(8.0)));
    let right = bounds([1.0, 2.0, 4.0].map(|r| sigma.ceil() + r - MIDDLE));
    let step = |side: [(f64, f64); 3], tol: f64| {
        let [u, v, w] = side.map(|(d, m)| (2.0 * PI * d / (4.0 * m / tol).ln_1p(), d));
        let max = |u: (f64, f64), v: (f64, f64)| if v.0 > u.0 { v } else { u };
        max(max(u, v), w)
    };
    // (up to the last of the lines on the right)
    terms.extend(iter.take(4));
    // Whether `mellin_barnes_integral` can end, by every 32nd of its steps
    let ends = |h: f64, tol: f64| {
        let end = h * f64::from(PFQ_DD_MAXITER);
        let tol = tol / cost * mellin_barnes_decay(a, b, c64(sigma, end)) / 2.0;
        line(sigma, 32.0 * h, tol, PFQ_DD_MAXITER / 32).is_some()
    };
    // The step, and the sum of the terms with its rounding error. By the residue theorem, each pole
    // k between the lines changes the sum with steps h by t_k / (1 - e^(2π(σ - k)/h)), so that t_k
    // / (1 - e^(-2π(σ - k)/h)) both adds the term and corrects this, on both sides. None if a term
    // overflows or is unknown, or if f needs too many steps.
    let rule = |tol: f64| {
        let ((h_left, d_left), (h_right, d_right)) = (step(left, tol), step(right, tol));
        // (rounded, so that its multiples are exact)
        let h = f64::from(h_left.min(h_right).min(1.0) as f32);
        (h > 0.0 && ends(h, tol)).then_some(())?;
        let step_roundings = (a.len() + b.len() + 2) as f64;
        let terms = terms.get(..(sigma + d_right).ceil() as usize)?;
        let sum = terms
            .iter()
            .enumerate()
            .fold((Dd::ZERO, 0.0), |(y, r), (k, &t)| {
                let k = k as f64;
                let (t, rounding) = if k > sigma - d_left {
                    let x = Dd::FRAC_PI_2 * (sigma - k) * -4.0 / h;
                    (t / (1.0 - x.exp()), x.hi.abs().min(1.0))
                } else {
                    (t, 0.0)
                };
                (y + t, r + (k * step_roundings + rounding) * t.abs_up())
            });
        Some((h, sum))
    };
    // First in `f64`, for the size of y. Where that is lost to cancellation, double-double would
    // seldom leave enough digits either, and is slow.
    let (h, (sum, _)) = rule(f64::EPSILON / 64.0 * cost)?;
    let (integral, .., rounding, _) = line(sigma, h, PFQ_TOL, PFQ_DD_MAXITER)?;
    let mut size = (integral + sum.hi).abs();
    (size > (PFQ_TOL * cost).max(f64::EPSILON * rounding)).then_some(())?;
    // Then to ε |y| / 64, again if |y| is less than half that size.
    loop {
        // (f may underflow, which must be negligible)
        (f64::MIN_POSITIVE <= PFQ_TOL * size).then_some(())?;
        let tol = f64::EPSILON / 64.0 * size;
        let (h, (sum, rounding)) = rule(tol)?;
        let (integral, roundoff) = mellin_barnes_integral(a, b, z, sigma, h, tol)?;
        let y = integral + sum;
        let roundoff = roundoff + Dd::EPSILON * rounding;
        size = y.abs_up();
        if tol <= f64::EPSILON / 32.0 * size || roundoff > PFQ_TOL * (size + tol) {
            let error = tol + roundoff + f64::EPSILON * size + f64::MIN_POSITIVE;
            return Some(Estimate::absolute((y.hi, error)));
        }
    }
}

/// A lower bound on `-d/dτ ln|f(s)|` from `s = σ + iτ` on, for the integrand `f` of
/// `mellin_barnes_line` and `τ >= 1`
///
/// It is the sum of the `±Im ψ`, about the angles of `s - 1/2` (DLMF 5.11.2), which tend to `π/2`
/// monotonically. Left of the origin, these miss up to `π (coth(πτ) - 1)` (DLMF 5.5.4), e.g. near a
/// zero of `1 / Γ(b_j + s)`, but from `τ = 1` on that only changes `|f|` by 0.2% per Γ.
fn mellin_barnes_decay(a: &[f64], b: &[f64], s: C64) -> f64 {
    let angle = |x: f64| s.im.atan2(x - 0.5);
    let upper = once(-s.re).chain(a.iter().map(|v| v + s.re));
    let lower = b.iter().map(|v| angle(v + s.re).max(FRAC_PI_2));
    upper.map(|x| angle(x).min(FRAC_PI_2)).sum::<f64>() - lower.sum::<f64>()
}

/// The integral of `pfq_mellin_barnes` on the line `Re s = sigma`, with its rounding error, by the
/// trapezoidal rule with steps `h` in double-double, up to a tail below `tol / 2`
fn mellin_barnes_integral(
    a: &[f64],
    b: &[f64],
    z: f64,
    sigma: f64,
    h: f64,
    tol: f64,
) -> Option<(Dd, f64)> {
    let pi = 2.0 * Dd::FRAC_PI_2;
    let norm =
        scaled_gamma_ratio_dd(b.iter().copied().map(Dd::new), a.iter().copied().map(Dd::new))?;
    let ln_z = ln_dd(-z);
    let ln_norm = norm.l + ln_dd(norm.m.abs()) + Dd::LN_2 * f64::from(norm.e) + ln_z * sigma;
    // the real part, the sign of the imaginary part, and the power of each Γ
    let gammas: Vec<_> = once((Dd::new(-sigma), -1.0, 1.0))
        .chain(a.iter().map(|&v| (Dd::new(v) + sigma, 1.0, 1.0)))
        .chain(b.iter().map(|&v| (Dd::new(v) + sigma, 1.0, -1.0)))
        .collect();
    // Re f and |f| at s = sigma + iτ, and the size of the rounding error of f
    let integrand = |tau: f64| {
        let one = ComplexDd(Dd::ONE, Dd::ZERO);
        let mut l = ComplexDd(ln_norm, ln_z * tau);
        let (mut num, mut den, mut size) = (one, one, l.0.hi.abs() + l.1.hi.abs());
        for &(x, sign, power) in &gammas {
            let (g, p, rounding) = gamma_complex_dd(x, sign * tau);
            l = l + g.scale(power);
            let factor = if power > 0.0 { &mut den } else { &mut num };
            *factor = *factor * p;
            size += rounding;
        }
        let norm_sqr = den.0 * den.0 + den.1 * den.1;
        let phase = ComplexDd::cis(l.1.hi) * ComplexDd::cis(l.1.lo);
        let f = (num * ComplexDd(den.0, -den.1) * phase).scale(l.0.exp() / norm_sqr);
        (f.0, C64::from(f).norm(), size)
    };
    let (mut integral, mut abs, mut rounding) = (Dd::ZERO, 0.0, 0.0);
    (0..PFQ_DD_MAXITER)
        .map(|k| f64::from(k) * h)
        .find_map(|tau| {
            let w = if tau == 0.0 { h / 2.0 } else { h };
            let (re, m, size) = integrand(tau);
            integral = integral + re * w;
            abs += w * m;
            rounding += w * m * size;
            // (the integral of |f| over the rest is at most m / decay)
            let tail = PI / 2.0 * tol * mellin_barnes_decay(a, b, c64(sigma, tau));
            (tau >= 1.0 && m <= tail).then(|| {
                let roundoff = (Dd::EPSILON * rounding + norm.err * abs) / PI;
                (integral / pi * norm.m.signum(), roundoff)
            })
        })
}

/// Cached evaluation of the Borel sum `x^a1 U(a1, a1 - a2 + 1, x)` for `2F0(a1, a2;; -1/x)`,
/// with its finite-difference rounding sensitivity and pole proximity flag
struct RawBorel {
    p: f64,
    u: f64,
    digits: f64,
    rounding: f64,
    near_pole: bool,
}

impl RawBorel {
    fn eval(a1: f64, a2: f64, x: f64, dx: f64) -> Option<Self> {
        const T: f64 = pow2(20);
        const POLE_SPACINGS: f64 = 8.0;
        let (d, e1) = two_sum(a1, -a2);
        let (b, e2) = two_sum(d, 1.0);
        // chgu takes U as a polynomial where its `a1 - b + 1` (that should be a2) rounds to
        // a non-positive integer
        let (s, f1) = two_sum(a1, -b);
        let (a2_rounded, f2) = two_sum(s, 1.0);
        if is_nonpos_int(a2_rounded) && a2_rounded != a2 {
            return None;
        }
        let (p, (u, _, digits)) = (x.powf(a1), xsf_hypu_digits(a1, b, x));
        if !(p.is_normal() && u.is_normal()) {
            return None;
        }
        // The rounding errors of b and x change y by about (y_t - y) / T, with b and x moved
        // by T times them (far enough to stand out from the error of U, and near enough to be
        // linear). That of chgu's `a1 - b + 1` adds to that of b, as chgu then returns about U
        // at `b = a1 - a2_rounded + 1`. A move that would round away is a spacing instead.
        let moved = |v: f64, dv: f64| {
            let v_t = v + T * dv;
            let spacing = (f64::EPSILON * v.abs()).max(f64::MIN_POSITIVE);
            if v_t == v && dv != 0.0 {
                v + spacing.copysign(dv)
            } else {
                v_t
            }
        };
        let db = ((e1 + e2).abs() + (f1 + f2).abs()).copysign(e1 + e2);
        let (b_t, x_t) = (moved(b, db), moved(x, dx));
        let (digits, rounding) = if b_t == b && x_t == x {
            (f64::from(digits), 0.0)
        } else {
            let (p_t, (u_t, _, digits_t)) = (x_t.powf(a1), xsf_hypu_digits(a1, b_t, x_t));
            if !(p_t.is_normal() && u_t.is_normal()) {
                return None;
            }
            // relative to y, also where it overflows
            let rounding = ((p_t / p) * u_t - u).abs() / u.abs() / T;
            (f64::from(digits.min(digits_t)), rounding)
        };
        // Within a few spacings of a non-positive integer n (also 0), the rounding of chgu's
        // a2 can move a cancellation in U, so only an accurate y is kept there (unless U is
        // the polynomial of a2 = n).
        let n = a2_rounded.round().min(0.0);
        let spacing = f64::EPSILON * a1.abs().max(b.abs()).max(1.0);
        let near = (a2 - n).abs().min((a2_rounded - n).abs()) <= POLE_SPACINGS * spacing;
        let near_pole = near && (a2 != n || a2_rounded != n);
        Some(Self {
            p,
            u,
            digits,
            rounding,
            near_pole,
        })
    }

    fn estimate(&self, margin: f64) -> Option<Estimate> {
        let y = self.p * self.u;
        let digits = self.digits - margin;
        // with the rounding doubled, as y can curve within the move, e.g. for an a1 near a
        // non-positive integer
        let err = 10.0_f64.powf(-digits) + 2.0 * self.rounding;
        // if accurate, U has the digits of `PFQ_TOL` plus the margin, and the rounding moves
        // y by at most `PFQ_TOL / 2`; an infinite y overflows by more than `err`
        let accurate = digits >= -PFQ_TOL.log10()
            && if y.is_infinite() {
                (self.p / (1.0 + err) * self.u).is_infinite()
            } else {
                self.rounding <= PFQ_TOL / 2.0
            };
        let err = if accurate {
            PFQ_TOL
        } else if self.near_pole {
            return None;
        } else if y.is_infinite() {
            f64::NAN
        } else {
            err.max(PFQ_INACCURATE)
        };
        // with the spacing of a subnormal y
        Some(Estimate::rounded(y, err))
    }
}

/// 2F0 for `z < 0` by Miller's algorithm (DLMF 13.29.5 to 13.29.7), or `None` if it would take
/// more than `PFQ_DD_MAXITER` steps
///
/// With `x = -1/z`, the `v_k = (a1)_k (a2)_k / k! U(a1 + k, a1 - a2 + 1, x)` are the minimal
/// solution of
///
/// `(a1 + k - 1) (a2 + k - 1) v_(k-1) = k ((a1 + a2 + 2 k - 1 + x) v_k - (k + 1) v_(k+1))`
///
/// and sum to `x^(-a1)`, so that 2F0 is `v_0 / sum_k v_k` (DLMF 13.6.21): without a gamma
/// function, a power, or the rounded `x` and `a1 - a2 + 1`. It is in double-double, with a
/// first-order estimate of its rounding errors. The estimate is not a bound: it propagates the
/// errors of the steps with one choice of signs.
///
/// As the sum cancels unless `a1, a2 > 0`, it is that of `a1 + shift` and `a2 + shift`, and the
/// `f_k = 2F0(a1 + k, a2 + k;; z)` then go down from `k = shift` by (DLMF 13.3.7)
///
/// `f_(k-1) = (1 - (a1 + a2 + 2 k - 1) z) f_k - (a1 + k) (a2 + k) z^2 f_(k+1)`
///
/// with the rounding errors of its steps and of `f_shift` and `f_(shift+1)`, each times the
/// sensitivity of `f_0` to it.
fn hyp2f0_miller(a1: f64, a2: f64, z: f64) -> Option<Estimate> {
    // the least for a1 + shift, a2 + shift > 0
    let shift = ((-a1).max(-a2).floor() + 1.0).max(0.0);
    let x = Dd::new(-1.0) / z;
    let sum = x + a1 + a2 + (2.0 * shift - 1.0);
    // v_0 / sum_k v_k from v_n = 1 and v_(n+1) = 0, and its relative rounding and truncation
    // errors (with the rounding of the quotient and of `y`)
    let ratio = |n: f64| {
        let (mut v, mut e) = ([Dd::ONE, Dd::ZERO], [0.0; 2]);
        let (mut total, mut e_total) = (v[0], 0.0);
        for k in (1..=n as u32).rev().map(f64::from) {
            let (p, q) = ((sum + 2.0 * k) * v[0], v[1] * (k + 1.0));
            let den = (Dd::new(a1) + (shift + k - 1.0)) * (Dd::new(a2) + (shift + k - 1.0)) / k;
            // the rounding error of this step, with the sign of the errors so far
            let rounding = Dd::EPSILON * (p.hi.abs() + q.hi.abs());
            let propagated = (sum.hi + 2.0 * k) * e[0] - (k + 1.0) * e[1];
            e = [(propagated + rounding.copysign(propagated)) / den.hi, e[0]];
            v = [(p - q) / den, v[0]];
            total = total + v[0];
            e_total += e[0].abs();
        }
        // f_shift and f_(shift+1) times sum_k v_k (DLMF 13.6.21)
        let den = (Dd::new(a1) + shift) * (Dd::new(a2) + shift) * -z;
        let mut f = [v[0], v[1] / den];
        // and their rounding errors
        let e_f1 = (e[1] / den.hi).abs() + Dd::EPSILON * f[1].hi.abs();
        let mut steps = Vec::with_capacity(shift as usize);
        for k in (1..=shift as u32).rev().map(f64::from) {
            let c = (Dd::new(a1) + a2 + (2.0 * k - 1.0)) * -z + 1.0;
            let d = (Dd::new(a1) + k) * (Dd::new(a2) + k) * z * z;
            let (p, q) = (c * f[0], d * f[1]);
            steps.push((c.hi, d.hi, Dd::EPSILON * (p.hi.abs() + q.hi.abs())));
            f = [p - q, f[0]];
        }
        // the sensitivities of f_0 to f_(k-1) and f_k, up from k = 1
        let (mut w, mut e_f) = ([1.0, 0.0], 0.0);
        for (c, d, rounding) in steps.into_iter().rev() {
            e_f += (w[0] * rounding).abs();
            w = [w[0] * c + w[1], -w[0] * d];
        }
        e_f += (w[0] * e[0]).abs() + (w[1] * e_f1).abs();
        let rounding = (e_f / f[0].hi).abs() + (e_total / total.hi).abs() + f64::EPSILON;
        // The sum lacks the v_k past n, and v_(n+1) = 0 adds some of the dominant solution to
        // those up to n. By the recurrence at k = n, the two solutions are locally as
        // `Γ(k + 1 - μ) / Γ(k + 1)` for the roots μ of
        //
        // `q(μ) = (μ + a1 - 1) (μ + a2 - 1) + (μ - n) x`
        //
        // which they are for x = 0, with μ = 1 - a_i. The sum of the one past n and that of
        // the other up to n are `q(n + 1) / -q(1)` in all for v_n = 1, or
        //
        // `(c1 c2 / x + 1) / (n - 1 - (c1 - n) (c2 - n) / x)` for `c_i = a_i + n`
        //
        // and infinite where the v_k don't decay faster than 1 / k yet. (Over x, as the
        // products may overflow.)
        let [c1, c2] = [a1, a2].map(|a| a + (shift + n));
        let decay = (n - 1.0 - (c1 - n) / x.hi * (c2 - n)).max(0.0);
        let truncation = (c1 / x.hi * c2 + 1.0) / decay / total.hi.abs();
        ((f[0] / total).hi, rounding, truncation)
    };
    // A heuristic: v_k is about k^((a1 + a2) / 2 - 1) K_(a1 - a2)(2 sqrt(k x)) for k >> a1, a2
    // (DLMF 13.8.11), which decays by exp(-m) once 2 sqrt(k x) is |a1 - a2| + m, but for the power
    // of k. So the steps double while the truncation error exceeds the rounding errors, and
    // there is no result if it still does at `PFQ_DD_MAXITER` steps.
    let (m, max) = (-LN_EPSILON, f64::from(PFQ_DD_MAXITER));
    let n = (m + ((a1 - a2).abs() + m).powi(2) / (4.0 * x.hi)).ceil();
    successors((shift <= max).then_some(n.min(max)), |&n| (n < max).then(|| (2.0 * n).min(max)))
        .map(ratio)
        .find(|&(_, rounding, truncation)| truncation <= rounding)
        .map(|(y, rounding, truncation)| Estimate::rounded(y, rounding + truncation))
}

/// Borel sum of `2F0(a1, a2;; z)` for `z < 0` (DLMF 13.6.21)
///
/// Tries `x^a1 U(a1, a1 - a2 + 1, x)` with `CHGU_DIGITS_MARGIN`, the truncated asymptotic
/// series, the swapped `U` orientation (DLMF 13.2.40), double-double Weniger and double-double
/// residues (`pfq_borel_dd`), Miller's algorithm (`hyp2f0_miller`) where the residues cancel,
/// e.g. for `a1, a2 < 0`, and finally the cached `U` evaluations at `margin = 0.0`.
/// For large arguments and nearly terminating series, prefer the residues.
pub(super) fn hyp2f0_borel(a1: f64, a2: f64, z: f64) -> Option<Estimate> {
    // the smaller |a_i| first, as x^a1 then overflows less often
    let (a1, a2) = if a1.abs() <= a2.abs() {
        (a1, a2)
    } else {
        (a2, a1)
    };
    let x = -1.0 / z;
    // the rounding error of x (as x z is near -1, x z + 1 is exact)
    let (xz, e) = two_prod(x, z);
    let dx = -((xz + 1.0) + e) / z;
    let raw1 = RawBorel::eval(a1, a2, x, dx);
    let raw2 = OnceCell::new();
    let eval2 = || {
        (a1 != a2)
            .then(|| raw2.get_or_init(|| RawBorel::eval(a2, a1, x, dx)).as_ref())
            .flatten()
    };
    let a = [a1, a2];
    // keep the 2-factor asymptotic terms split in `(mantissa, exponent)` so an underflowing or
    // subnormal term (e.g. tiny `a1 * a2 * z`) stays a conservative bound rather than ending the
    // series before `t_1`
    let (zm, ze) = frexp_f64(z);
    let series_terms = || {
        (0_u32..)
            .map(f64::from)
            .scan((1.0_f64, 0_i64), move |(m, e), n| {
                let t = ldexp_i64(*m, *e);
                let bound = if *m == 0.0 {
                    0.0
                } else if t.is_finite() {
                    t.abs().max(f64::MIN_POSITIVE)
                } else {
                    f64::INFINITY
                };
                let ((m1, e1), (m2, e2)) = (frexp_f64(a1 + n), frexp_f64(a2 + n));
                let (nm, ne) = frexp_f64(*m * m1 * m2 * zm / (n + 1.0));
                *m = nm;
                *e += i64::from(e1) + i64::from(e2) + i64::from(ze) + i64::from(ne);
                Some((t, bound))
            })
    };
    let settled = (-a1).max(-a2).max(0.0).ceil();
    // with x capped, as √(2 π x) in the error estimate could overflow; it stays above
    // 1e8, while past `settled` the terms alternate, so the first omitted one bounds the
    // remainder
    let scale = x.min(f64::EPSILON.recip());
    let series =
        || Some(Estimate::absolute(asymptotic_sum(series_terms(), settled, scale, |_| 0.0)));
    let residues = || pfq_borel_dd(&a, &[], z);
    let weniger_dd = || pfq_weniger_dd(&a, &[], z, settled);
    raw1.as_ref()
        .and_then(|r| r.estimate(CHGU_DIGITS_MARGIN))
        .or_better(series)
        .or_better(|| eval2()?.estimate(CHGU_DIGITS_MARGIN))
        .or_better(|| {
            // When |z| >= 1, a nearly vanishing Pochhammer factor can stall the delta
            // approximants even after the terms start alternating. Small steps alone do
            // not establish accuracy there, so keep Weniger as a nonstrict estimate.
            let near_integer = |v: f64| (v - v.round().min(0.0)).abs() <= SQRT_EPSILON;
            if x <= 1.0 && !a.into_iter().any(is_nonpos_int) && a.into_iter().any(near_integer) {
                residues().or_better(|| {
                    let mut e = weniger_dd()?;
                    e.err = e.err.max(PFQ_INACCURATE);
                    Some(e)
                })
            } else {
                weniger_dd().or_better(residues)
            }
        })
        .or_better(|| hyp2f0_miller(a1, a2, z))
        .or_better(|| raw1.as_ref()?.estimate(0.0))
        .or_better(|| eval2()?.estimate(0.0))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_hyp2f0_nearly_terminating_weniger_plateau() {
        // Arb at the exact binary64 inputs. The small-|z| control still accepts Weniger
        // when the residues cannot establish accuracy.
        for (a, z, expected) in [
            (
                [-2.552_159_512_381_629e-13, -58.999_999_998_911_83],
                -126.750_930_337_152_8,
                -7.172_705_902_498_113_5e189,
            ),
            (
                [-7.458_722_797_026_388e-12, -12.999_999_999_997_922],
                -1_363.858_526_276_311_5,
                -2.019_982_460_778_705_2e38,
            ),
            (
                [-90.000_000_000_000_53, -18.599_116_159_816_333],
                -0.002_618_368_943_112_718_4,
                0.005_619_573_644_285_804_5,
            ),
        ] {
            let y = crate::hyppfq(a, [], z).unwrap();
            assert!((y / expected - 1.0).abs() <= PFQ_TOL, "{y:e} != {expected:e}");
        }
    }

    #[test]
    fn test_hyp2f0_miller_err() {
        // the estimate covers the rounding of the result, that of the recurrence in a1 and a2
        // (1.7e-13), and the truncation at twice the steps, up to `PFQ_DD_MAXITER` (Arb)
        for (a1, a2, z, expected) in [
            (-36.5, -51.8, -0.026, -6.120_387_741_382_293e-9),
            (
                -50.999_999_999_699_924,
                -104.536_535_990_336_39,
                -0.056_613_881_920_597_09,
                2.794_502_416_895_517_4e22,
            ),
            (7.0, 9.0, -1.8, 6.911_864_984_250_697e-8),
        ] {
            let Estimate { y, err } = hyp2f0_miller(a1, a2, z).unwrap();
            assert!(err >= f64::EPSILON && (y / expected - 1.0).abs() <= err, "{y:e} {err:e}");
        }
        // and there is no result where those steps leave a truncation error (1.7e-11), or where
        // the v_k don't decay within them, or only as 1 / k
        assert!(hyp2f0_miller(7.6, 6.8, -3.3).is_none());
        assert!(hyp2f0_miller(760.0, 280.0, -0.014).is_none());
        assert!(hyp2f0_miller(2.2e-16, 300.0, -1e304).is_none());
        // the estimate has the spacing of a subnormal result, ~6.8e-324 (Arb)
        let y = hyp2f0_miller(600.0, 4600.0, -0.000_56).unwrap();
        assert!(!y.is_accurate(), "{y:?}");
    }

    #[test]
    fn test_hyp3f1_moments_overflow() {
        let a = 1e13;
        let (u, c, b, z) = (a + 1.25, a + 3.5, a + 0.25, -2.48697e-23);
        assert!(hyp3f1_moments::<f64>(a, u, c, b, z, PFQ_MAXITER).is_none());
        assert!(hyp3f1_moments::<Dd>(a, u, c, b, z, PFQ_MAXITER).is_none());
    }

    #[test]
    fn test_pfq_borel_dd() {
        // the Borel sum for p > q + 1, whose series are in -1 / z (2F0; Arb) or in 1 / z (3F0;
        // mpmath meijerg)
        for (a, z, expected) in [
            (vec![0.3, 1.7], -2.5, 0.651_478_922_494_888_7),
            (vec![0.3, 1.7, 0.6], -2.5, 0.790_728_400_803_319_9),
        ] {
            let y = pfq_borel_dd(&a, &[], z).unwrap();
            assert!(y.err < 8.0 * f64::EPSILON, "{y:?}");
            assert!((y.y / expected - 1.0).abs() <= y.err, "{y:?}");
        }
    }

    #[test]
    fn test_raw_borel_exact_and_margin() {
        // exact dyadic parameters (db == 0, dx == 0) skip perturbed evaluation with zero rounding
        let raw = RawBorel::eval(0.5, 1.5, 4.0, 0.0).unwrap();
        assert_eq!(raw.rounding, 0.0);
        assert!(raw.estimate(CHGU_DIGITS_MARGIN).unwrap().is_accurate());
        // 13-digit cached evaluation is inaccurate (still trusted) at margin 1, accurate at margin 0
        let raw13 = RawBorel {
            p: 1.0,
            u: 2.0,
            digits: 13.0,
            rounding: 0.0,
            near_pole: false,
        };
        let strict = raw13.estimate(CHGU_DIGITS_MARGIN).unwrap();
        assert!(!strict.is_accurate() && strict.trusted().is_some());
        assert!(raw13.estimate(0.0).unwrap().is_accurate());
        // near-pole gate rejects inaccurate estimates while keeping accurate ones
        let raw_pole = RawBorel {
            near_pole: true,
            ..raw13
        };
        assert!(raw_pole.estimate(CHGU_DIGITS_MARGIN).is_none());
        assert!(raw_pole.estimate(0.0).unwrap().is_accurate());
        // overflow gate: overflows comfortably vs barely past f64::MAX
        let raw_over = RawBorel {
            p: 1e200,
            u: 1e200,
            digits: 13.0,
            rounding: 0.0,
            near_pole: false,
        };
        assert!(
            raw_over
                .estimate(CHGU_DIGITS_MARGIN)
                .unwrap()
                .trusted()
                .is_none()
        );
        assert_eq!(raw_over.estimate(0.0).unwrap().accurate(), Some(f64::INFINITY));
        let raw_edge = RawBorel {
            p: f64::MAX,
            u: 1.0 + 1e-14,
            digits: 13.0,
            rounding: 0.0,
            near_pole: false,
        };
        assert!(raw_edge.estimate(0.0).unwrap().trusted().is_none());
    }
}
