//! A series in the disk obtained by opening the cut at one.

use super::inverse::{polar_dd, power_factor};
use super::{C64, SERIES_RETRY_MAXITER, SERIES_ROUNDOFF};
use crate::consts::EPSILON_SQ;
use crate::ext::Scaled;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::specfun::ComplexDd;

/// F(a, b; c; z) at z = 4t/(1 + t)^2 within an epsilon, for |t| <= 1/2
//
// Write F = (1 + t)^(2a) G in the hypergeometric equation (DLMF 15.10.1). Equating powers of t
// gives a three-term recurrence for the real coefficients of G.
pub(super) fn evaluate([a, b, c]: [f64; 3], z: C64) -> Option<C64> {
    // sqrt(1 - z) = re + i im, and 1 + t = 2/(1 + sqrt(1 - z)) = u + i v
    let (x, y) = (Dd::ONE - z.re, Dd::new(-z.im));
    let re = ((x * x + y * y).sqrt() + x).mul_pwr2(0.5).sqrt();
    let im = y / re.mul_pwr2(2.0);
    let d = re + 1.0;
    let h = Dd::new(2.0) / (d * d + im * im);
    let (u, v) = (d * h, -im * h);
    let t = ComplexDd(u - 1.0, v);
    let r = C64::from(t).norm();
    // At least one bit per term asymptotically, or NaN on the cut
    (r <= 0.5).then_some(())?;
    let [a, b, c] = [a.max(b), a.min(b), c].map(Dd::new);
    // For a > 0 > b and c < 0, put c - a first after Euler's transformation (DLMF 15.8.1), so that
    // the factors n + (c - a) and n + 2(c - a) - c reduce to -a and -2a at n = -c.
    let (a, b, balance) = if c.hi < 0.0 && b.hi < 0.0 && a.hi > 0.0 {
        (c - a, c - b, c - a - b)
    } else {
        (a, b, Dd::ZERO)
    };
    let e = a + a;
    let ec = e - c;
    let l = (b + b - c).mul_pwr2(2.0);
    let mut power = ComplexDd(Dd::ONE, Dd::ZERO);
    let (mut sum, mut mass, mut last) = (power, 1.0, 1.0);
    let (mut prev_bound, mut bound) = (0.0, 1.0);
    let (mut prev, mut g) = (Dd::ZERO, Dd::ONE);
    for k in 0..SERIES_RETRY_MAXITER {
        let n = k as f64;
        let p = (a + n) * l;
        let q = (e + (n - 1.0)) * (ec + n);
        let den = (c + n) * Dd::new(n + 1.0);
        (prev, g) = (g, (p * g + q * prev).div_corrected(den));
        power = power * t;
        let term = power.scale(g);
        sum = sum + term;
        let (size, norm) = (C64::from(term).linf_norm(), C64::from(sum).linf_norm());
        // Account for cancellation in the recurrence as well as in the final sum.
        let next = r * (p.hi.abs() * bound + r * q.hi.abs() * prev_bound) / den.hi.abs();
        (prev_bound, bound) = (bound, next);
        mass += (n + 1.0) * bound;
        if size.max(last) < f64::EPSILON * norm && n + c.hi > 0.0 {
            // Each factor varies monotonically towards one. If rho < 1, every pair of terms
            // contracts by at least this factor, including across a zero coefficient.
            let factor = |x: f64, y: f64| ((n + x) / (n + y)).abs().max(1.0);
            let rho = r
                * (l.hi.abs() * factor(a.hi, 1.0) / (n + c.hi)
                    + r * factor(e.hi - 1.0, 1.0) * factor(ec.hi, c.hi));
            let tail = 4.0 * size.max(last) * rho;
            if tail < f64::EPSILON * (1.0 - rho) * norm {
                (SERIES_ROUNDOFF * EPSILON_SQ * mass < f64::EPSILON * norm).then_some(())?;
                // (1 + t)^(2a) (1 - z)^balance
                let [(r1, t1), (r2, t2)] = [polar_dd(u, v), polar_dd(x, y)];
                let polar = (e * r1 + balance * r2, e * t1 + balance * t2);
                let (factor, _, shift) = power_factor(Scaled::new(1.0, 0, 0.0)?, -Dd::ONE, polar);
                let f = C64::from((sum * factor).ldexp(shift));
                return f.norm().is_normal().then_some(f);
            }
        }
        last = size;
    }
    None
}
