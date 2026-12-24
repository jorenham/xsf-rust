//! Kummer's `M(a, b, z)` for large negative `b`.

use super::hyperg::{
    CCHG_DD_ROUNDOFF, CCHG_ROTATION_ROUNDOFF, CCHG_TRIAL_TERMS, CchgSum, ComplexDd, REPLAY_TOL,
    cchg_mul_exp, centered_coefficients, centered_step,
};
use crate::consts::LN_EPSILON;
use crate::ext::{Scaled, ln_dd_c64, mul_gamma_ratio};
use crate::utils::is_nonpos_int;
use crate::xsf::c64::C64;
use crate::xsf::cephes::consts::MAXLOG;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;

const ONE: ComplexDd = ComplexDd(Dd::ONE, Dd::ZERO);

/// A value and its error estimate
type CenteredSum = (ComplexDd, f64);

/// The series of `e^(-a z / b) M(a, b, z)` up to terms below `eps`, for `b < 0` before the pole
fn centered_sum(a: Dd, b: Dd, z: C64) -> Option<CenteredSum> {
    let (p, q) = centered_coefficients(a, b, z);
    // The ratio of the terms approaches p / (1 + n / b).
    if b.hi < 0.0 && p.norm() >= 1.0 {
        return None;
    }
    let mut sum = ONE;
    let (mut prev, mut term, mut mass) = (ONE, ComplexDd::default(), 1.0);
    for n in (1..CCHG_TRIAL_TERMS).map(f64::from) {
        if b.hi < 0.0 && n + 1.0 >= -b.hi {
            break;
        }
        (prev, term) = (term, centered_step(p, q, b, n, prev, term));
        sum = sum + term;
        mass += (n + 1.0) * term.norm();
        let last = prev.norm().max(term.norm());
        if last <= f64::EPSILON * sum.norm() {
            return Some((sum, 4.0 * last + CCHG_DD_ROUNDOFF * mass));
        }
    }
    None
}

/// `e^(x + i y) M(a, b, z)` from its `centered_sum`
fn uncentered((sum, err): CenteredSum, [a, b, x, y]: [Dd; 4], z: C64) -> Option<CchgSum> {
    let m = a / b;
    let value = cchg_mul_exp(sum, x + m * z.re, y + m * z.im)?;
    let rel_err = err / sum.norm() + CCHG_ROTATION_ROUNDOFF;
    Some((value, rel_err * value.norm()))
}

/// The term of `U(c, b, w)` in DLMF 13.2.42, for `U` about the truncated series of `M(c, b, w)`
fn first_solution(a: f64, b: f64, c: f64, z: C64) -> Option<CchgSum> {
    let (a, b) = (Dd::new(a), Dd::new(b));
    // For c > -1, the first term will do if the other solution dominates (by DLMF 13.4.4 for the
    // difference).
    let first_term = || (ONE, centered_coefficients(a, b, z).1.norm());
    let sum = centered_sum(a, b, z).or_else(|| (c > -1.0).then(first_term))?;
    uncentered(sum, [a, b, Dd::ZERO, Dd::ZERO], z)
}

/// The term of `w^n M(n + c, n + 1, w)` in DLMF 13.2.42 with `n = 1 - b`
fn second_solution(a: f64, b: f64, c: Dd, z: C64, w: C64) -> Option<CchgSum> {
    // At the poles of Γ(c), only the first solution is left.
    if c.lo == 0.0 && is_nonpos_int(c.hi) {
        return Some((C64::ZERO, 0.0));
    }
    let n = Dd::ONE - b;
    let factor = mul_gamma_ratio([n + c, -n], [n, c], || Scaled::new(-1.0, 0, 0.0))?;
    let (ln_r, theta) = ln_dd_c64(w);
    let (x, y) = (factor.l + n * ln_r, n * theta);
    // Skip the sum if the result overflows.
    if x.hi + ((n + a) / (n + 1.0)).hi * z.re >= MAXLOG {
        return None;
    }
    let sum = centered_sum(n + a, n + 1.0, z)?;
    let (value, err) = uncentered(sum, [n + a, n + 1.0, x, y], z)?;
    Some((factor.m * value, err + factor.err * value.norm()))
}

/// The sum of the two solutions in DLMF 13.2.42 for `M(a, b, z)` with `b < ln(eps)`, if it isn't a
/// polynomial and the error estimate is at most `REPLAY_TOL`
pub(super) fn hyp1f1_large_neg_b(a: f64, b: f64, z: C64) -> Option<CchgSum> {
    (!is_nonpos_int(a) && b < LN_EPSILON && b != b.trunc() && z.is_finite()).then_some(())?;
    // Reflect by DLMF 13.2.39 to c >= b / 2, which changes neither centered series.
    let (c, w) = if 2.0 * a < b {
        (Dd::new(b) - a, -z)
    } else {
        (Dd::new(a), z)
    };
    let (first, first_err) = first_solution(a, b, c.hi, z)?;
    // Near the negative axis, the factor of the second one is uncertain (the Stokes phenomenon).
    // The sector was measured.
    let certain = -w.re <= (1.0 - 2.0 * (c / b).hi).min(1.0) * w.im.abs();
    // If both errors are too large, so is that of the sum.
    if !(certain || first_err <= REPLAY_TOL * first.norm()) {
        return None;
    }
    let (second, second_err) = second_solution(a, b, c, z, w)?;
    let stokes = if certain { 0.0 } else { 2.0 * second.norm() };
    let (value, err) = (first + second, first_err + second_err + stokes);
    let norm = value.norm();
    (norm.is_normal() && err <= REPLAY_TOL * norm).then_some((value, err))
}
