//! Kummer's `M(a, b, z)` for large negative `b`.

use core::f64::consts::PI;

use super::hyperg::{
    CCHG_DD_ROUNDOFF, CCHG_ROTATION_ROUNDOFF, CCHG_TRIAL_TERMS, CchgSum, ComplexDd, REPLAY_TOL,
    cchg_mul_exp, centered_coefficients, centered_step,
};
use crate::consts::LN_EPSILON;
use crate::ext::ln_gamma;
use crate::sinpi;
use crate::xsf::c64::C64;
use crate::xsf::cephes::consts::MAXLOG;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::hyp2f1::polar_dd;
use crate::xsf::trig::sinpi_sub;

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

/// The two solutions in DLMF 13.2.42 for `M(a, b, z)` with `b < ln(eps)`, if the error estimate of
/// their sum is at most `REPLAY_TOL`
pub(super) fn hyp1f1_large_neg_b(a: f64, b: f64, z: C64) -> Option<CchgSum> {
    (b < LN_EPSILON && b != b.trunc() && z.is_finite()).then_some(())?;
    // Reflect by DLMF 13.2.39 to c >= b / 2, which changes neither centered series.
    let (c, w, sinpi_c) = if 2.0 * a < b {
        (Dd::new(b) - a, -z, sinpi_sub(b, a))
    } else {
        (Dd::new(a), z, sinpi(a))
    };
    let n = Dd::ONE - b;
    let (a, b_dd) = (Dd::new(a), Dd::new(b));

    // U(c, b, w) is about the truncated series of M(c, b, w). For c > -1, its first term will do if
    // the other solution dominates (by DLMF 13.4.4 for the difference).
    let first_term = || (ONE, centered_coefficients(a, b_dd, z).1.norm());
    let first = centered_sum(a, b_dd, z).or_else(|| (c.hi > -1.0).then(first_term))?;
    let (first, first_err) = uncentered(first, [a, b_dd, Dd::ZERO, Dd::ZERO], z)?;

    // The factor of w^n M(n + a, n + 1, z), with 1 / Γ(c) by reflection for c < 1/2
    let ln_g = |x: Dd| ln_gamma(x).map(|(value, _, _)| value);
    let (ln_rgamma_c, sign) = if c.hi > 0.5 {
        (-ln_g(c)?, PI)
    } else {
        (ln_g(Dd::ONE - c)?, sinpi_c)
    };
    let ln_factor = ln_g(n + c)? + ln_rgamma_c - ln_g(n)? - ln_g(n + 1.0)?;
    let factor = sign / sinpi(b);

    let (ln_r, turns) = polar_dd(Dd::new(w.re), w.im);
    let (x, y) = (ln_factor + n * ln_r, n * turns * Dd::FRAC_PI_2);
    // Skip the sum if the second solution overflows.
    (x.hi + ((n + a) / (n + 1.0)).hi * z.re < MAXLOG).then_some(())?;
    let second = centered_sum(n + a, n + 1.0, z)?;
    let (second, second_err) = uncentered(second, [n + a, n + 1.0, x, y], z)?;

    // Near the negative axis, `factor` changes by about 1 (the Stokes phenomenon). The other sector
    // is empirical.
    let certain = -w.re <= (1.0 - 2.0 * (c / b).hi) * w.im.abs();
    let stokes = if certain { 0.0 } else { second.norm() };
    let value = first + second * factor;
    let err = first_err + second_err * factor.abs() + 2.0 * stokes;
    let norm = value.norm();
    (norm.is_normal() && err <= REPLAY_TOL * norm).then_some((value, err))
}
