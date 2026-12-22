//! A series in the disk obtained by opening the cut at one.

use super::inverse::{polar_dd, power_factor};
use super::{C64, SERIES_RETRY_MAXITER, SERIES_ROUNDOFF};
use crate::consts::EPSILON_SQ;
use crate::ext::Scaled;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::specfun::ComplexDd;

/// F(a, b; c; z) = (1 + t)^(2p) (1 - z)^d G(t) within an epsilon at z = 4t/(1 + t)^2, |t| <= 1/2,
/// with p the first parameter of G
pub(super) fn evaluate(params: [f64; 3], z: C64) -> Option<C64> {
    let [one_minus_z, one_plus_t] = open_cut(z);
    let t = ComplexDd(one_plus_t.0 - 1.0, one_plus_t.1);
    // At least one bit per term asymptotically, or NaN on the cut
    (C64::from(t).norm() <= 0.5).then_some(())?;
    let (params @ [p, ..], d) = select_params(params);
    let sum = series(params, t)?;
    let (factor, exponent) = power_product([(one_plus_t, p + p), (one_minus_z, d)])?;
    let f = C64::from((sum * factor).ldexp(exponent));
    f.norm().is_normal().then_some(f)
}

/// 1 - z and 1 + t = 2/(1 + sqrt(1 - z))
fn open_cut(z: C64) -> [ComplexDd; 2] {
    let (x, y) = (Dd::ONE - z.re, Dd::new(-z.im));
    let re = ((x * x + y * y).sqrt() + x).mul_pwr2(0.5).sqrt();
    let im = y / re.mul_pwr2(2.0);
    let one_plus_re = re + 1.0;
    let scale = Dd::new(2.0) / (one_plus_re * one_plus_re + im * im);
    [ComplexDd(x, y), ComplexDd(one_plus_re * scale, -im * scale)]
}

/// The parameters of G and the exponent d of 1 - z, zero unless Euler's transformation helps
fn select_params([a, b, c]: [f64; 3]) -> ([Dd; 3], Dd) {
    let [a, b, c] = [a.max(b), a.min(b), c].map(Dd::new);
    // For a > 0 > b and c < 0, put c - a first after Euler's transformation (DLMF 15.8.1), so that
    // the factors n + (c - a) and n + 2(c - a) - c reduce to -a and -2a at n = -c.
    if c.hi < 0.0 && b.hi < 0.0 && a.hi > 0.0 {
        ([c - a, c - b, c], c - a - b)
    } else {
        ([a, b, c], Dd::ZERO)
    }
}

/// A term g_n t^n of G, with its size and a bound without cancellation in the recurrence
#[derive(Default)]
struct Term {
    g: Dd,
    size: f64,
    bound: f64,
}

/// G(t) = sum of g_n t^n, unless it does not converge or its rounding error may exceed an epsilon
//
// Write F = (1 + t)^(2a) G in the hypergeometric equation (DLMF 15.10.1). Equating powers of t
// gives a three-term recurrence for the real coefficients of G:
//
// (c + n) (n + 1) g_(n+1) = 2(2b - c) (a + n) g_n + (2a + n - 1) (2a - c + n) g_(n-1)
fn series([a, b, c]: [Dd; 3], t: ComplexDd) -> Option<ComplexDd> {
    let r = C64::from(t).norm();
    let slope = (b + b - c).mul_pwr2(2.0);
    let two_a = a + a;
    let two_a_minus_c = two_a - c;
    let mut power = ComplexDd(Dd::ONE, Dd::ZERO);
    let (mut sum, mut mass) = (power, 1.0);
    let (g, size, bound) = (Dd::ONE, 1.0, 1.0);
    let (mut prev, mut term) = (Term::default(), Term { g, size, bound });
    for k in 0..SERIES_RETRY_MAXITER {
        let n = k as f64;
        let p = (a + n) * slope;
        let q = (two_a + (n - 1.0)) * (two_a_minus_c + n);
        let den = (c + n) * Dd::new(n + 1.0);
        let g = (p * term.g + q * prev.g).div_corrected(den);
        power = power * t;
        let value = power.scale(g);
        sum = sum + value;
        let size = C64::from(value).linf_norm();
        let bound = r * (p.hi.abs() * term.bound + r * q.hi.abs() * prev.bound) / den.hi.abs();
        (prev, term) = (term, Term { g, size, bound });
        // Account for cancellation in the recurrence as well as in the final sum.
        mass += (n + 1.0) * bound;
        let (last, norm) = (size.max(prev.size), C64::from(sum).linf_norm());
        if last < f64::EPSILON * norm
            && n + c.hi > 0.0
            && let rho = pair_contraction([slope, a, two_a, two_a_minus_c, c].map(f64::from), n, r)
            && 4.0 * last * rho < f64::EPSILON * (1.0 - rho) * norm
        {
            let accurate = SERIES_ROUNDOFF * EPSILON_SQ * mass < f64::EPSILON * norm;
            return accurate.then_some(sum);
        }
    }
    None
}

/// The factor by which each pair of terms past n > -c contracts at |t| = r, if below one
fn pair_contraction([slope, a, two_a, two_a_minus_c, c]: [f64; 5], n: f64, r: f64) -> f64 {
    // Each factor varies monotonically towards one. If rho < 1, every pair of terms contracts by at
    // least this factor, including across a zero coefficient.
    let factor = |x: f64, y: f64| ((n + x) / (n + y)).abs().max(1.0);
    r * (slope.abs() * factor(a, 1.0) / (n + c)
        + r * factor(two_a - 1.0, 1.0) * factor(two_a_minus_c, c))
}

/// The product of the powers x^p as m 2^e
fn power_product(powers: [(ComplexDd, Dd); 2]) -> Option<(ComplexDd, i32)> {
    let [(r1, t1), (r2, t2)] = powers.map(|(x, p)| {
        let (log_r, turns) = polar_dd(x.0, x.1);
        (p * log_r, p * turns)
    });
    let (m, _, e) = power_factor(Scaled::new(1.0, 0, 0.0)?, -Dd::ONE, (r1 + r2, t1 + t2));
    Some((m, e))
}
