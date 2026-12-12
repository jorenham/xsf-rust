//! The expansions of pFq in `1 / z` for `a_i` that differ by integers
//!
//! These expansions (DLMF 16.8.8 and 16.11.2) sum the residues of
//!
//! ```text
//! Gamma(-s) prod_i Gamma(a_i + s) / prod_j Gamma(b_j + s) (-z)^s
//! ```
//!
//! (DLMF 16.5.1) at its poles `s = -a_i - n`. The `a_i` that differ by integers, a class, share
//! poles of a higher order, where the terms of DLMF 16.8.8 and 16.11.2 are infinite. At
//! `s = -a_m - n + eps`, for the smallest `a_m` of a class, the integrand is `eps^-order`
//! times a power series in `eps`, whose coefficient of `eps^(order - 1)` is the residue.
//!
//! That series is `t_n u(eps)` with `u(0) = 1`, where `t_n` is the term of the expansion
//! without its zero factors. Each factor `x + n - eps` of the ratio of the integrands at `n + 1`
//! and at `n` is `(x + n) (1 - eps / (x + n))`, or `-eps` for `x + n = 0`, which changes the
//! order. So `u` follows from the one for `n = 0`, which is the exponential of the Taylor series
//! of the logarithms of the Gamma functions.

use core::f64::consts::PI;
use core::iter::{from_fn, once, repeat, zip};

use super::asymptotic::Term;
use super::gamma::digamma_regular;
use super::{Dd, SeriesReal, is_normal, ln_dd};
use crate::utils::neg_one_pow;
use crate::xsf::cephes::psi;
use crate::zeta;

/// `u (1 + r eps)^power` for `power = +-1`, where `u` is a power series in `eps`
fn mul_linear(u: &mut [f64], r: f64, power: i32) {
    if power > 0 {
        for i in (1..u.len()).rev() {
            u[i] += r * u[i - 1];
        }
    } else {
        for i in 1..u.len() {
            u[i] -= r * u[i - 1];
        }
    }
}

/// `mul_linear` for `u` and for the bounds on the sizes of the parts of its coefficients
fn mul_linear_sized(u: &mut [Vec<f64>; 2], r: f64, power: i32) {
    mul_linear(&mut u[0], r, power);
    mul_linear(&mut u[1], r.abs() * f64::from(power), power);
}

/// `exp(c_1 eps + c_2 eps^2 + ...)` as a power series in `eps` up to the degree of the sum
fn exp_series(c: &[f64]) -> Vec<f64> {
    let mut u = vec![1.0];
    for k in 1..=c.len() {
        // (by u' = u c')
        let sum: f64 = (1..=k).map(|j| j as f64 * c[j - 1] * u[k - j]).sum();
        u.push(sum / k as f64);
    }
    u
}

/// The distance `d` of `x` to the pole of the Gamma function nearest to it, for `x < 1/2`
fn pole_distance(x: Dd) -> Option<f64> {
    (x.hi < 0.5).then(|| f64::from(x - x.hi.round()))
}

/// The coefficient of `eps^j` of `ln Gamma(x + eps)`, or of `ln((d + eps) Gamma(x + eps))` if `x`
/// has a `pole_distance`, for `j >= 1`
fn ln_gamma_coef(j: u32, x: Dd) -> f64 {
    let (sign, power) = (neg_one_pow(j), f64::from(j));
    // ψ^(j-1)(x) / j!, which is (-1)^j ζ(j, x) / j for j > 1 (DLMF 25.11.12)
    // (by `psi`, as `digamma` is much slower near its negative root)
    let taylor = |x: f64| match j {
        1 => psi(x),
        _ => sign * zeta(power, x) / power,
    };
    let Some(d) = pole_distance(x) else {
        return taylor(x.hi);
    };
    // by the reflection formula (DLMF 5.5.3), for x and for d, (d + ε) Γ(x + ε) is
    // ±Γ(1 + d + ε) Γ(1 - d - ε) / Γ(1 - x - ε)
    taylor(1.0 + d) + sign * (taylor(1.0 - d) - taylor(1.0 - x.hi))
}

/// The parameters of the series of the term of `a_m` (DLMF 16.11.2) in double-double: `a_m` and
/// the `1 + a_m - b_j`, over the `1 + a_m - a_i`, where `b` is without the 1 of `n!`
pub(super) fn series_params(a: &[f64], b: &[f64], m: usize) -> [Vec<Dd>; 2] {
    let am = Dd::new(a[m]);
    let up = once(am)
        .chain(b.iter().map(|&bj| (am - bj) + 1.0))
        .collect();
    let low = a.iter().map(|&ai| (am - ai) + 1.0).collect();
    [up, low]
}

/// A residue, the majorant for the geometric tail and the seed's absolute error contribution.
impl Term for (Dd, f64, f64) {
    type Value = Dd;

    fn value(self) -> Dd {
        self.0
    }

    fn bound(self) -> f64 {
        self.1
    }

    fn error(self) -> f64 {
        self.2
    }
}

/// The residues of the class of `a_m` at `s = -a_m - n` for `n = 0, 1, ...`, without the factor
/// of the one at `n = 0` if that were a simple pole
///
/// Each comes with a bound on its size: `|t_n|` times the largest of the bounds on the
/// coefficients of `u` up to its own. They end before a `t_n` that is not normal.
pub(super) struct Residues {
    /// The parameters `x` of the factors `x + n - eps` of the numerator and of the denominator
    /// of the ratio of two integrands, in double-double as `x + n` is exact where it vanishes
    up: Vec<Dd>,
    low: Vec<Dd>,
    /// The other factor of that ratio: `+-1 / z`
    w: f64,
    n: f64,
    /// `t_n`
    term: f64,
    order: i32,
    /// `u`, and bounds on the sizes of the parts of its coefficients
    u: [Vec<f64>; 2],
}

impl Residues {
    /// For the class of `a_m`, where `b` is without the 1 of `n!`, and no `a_i` is a non-positive
    /// integer
    ///
    /// For `z > 0`, where `ln(-z)` is `ln|z| -+ pi i`, only the bounds are valid.
    pub(super) fn of_class(a: &[f64], b: &[f64], m: usize, z: f64) -> Self {
        let am = Dd::new(a[m]);
        let diffs = a.iter().map(|&ai| Dd::new(ai) - am);
        let degree = diffs.clone().filter(|d| d.is_integer()).count() - 1;
        // Γ(-s), the Γ(a_i + s), and the 1 / Γ(b_j + s), as the x, power and sign of
        // Γ(x + sign ε)^power
        let gammas = once((am, 1, -1.0))
            .chain(diffs.map(|d| (d, 1, 1.0)))
            .chain(b.iter().map(|&bj| (Dd::new(bj) - am, -1, 1.0)));
        // The logarithm of the integrand at n = 0 without the factors of the nearest poles, as
        // its coefficients of ε, ε^2, ..., and the sizes of their parts, from (-z)^ε on.
        let first = |l: f64| once(l).chain(repeat(0.0)).take(degree).collect::<Vec<_>>();
        let (ln_z, pi) = (z.abs().ln(), if z > 0.0 { PI } else { 0.0 });
        let mut coef = [ln_z, ln_z.abs() + pi].map(first);
        for (x, power, sign) in gammas.clone() {
            let mut signs = f64::from(power);
            for j in 0..degree {
                signs *= sign;
                let c = signs * ln_gamma_coef(j as u32 + 1, x);
                (coef[0][j], coef[1][j]) = (coef[0][j] + c, coef[1][j] + c.abs());
            }
        }
        // those factors (d + sign ε)^-power: ε^-power for d = 0, else times d^-power
        let (mut order, mut u) = (0, coef.map(|c| exp_series(&c)));
        for (x, power, sign) in gammas {
            match pole_distance(x) {
                Some(0.0) => order += power,
                Some(d) => mul_linear_sized(&mut u, sign / d, -power),
                None => {},
            }
        }
        let [up, low] = series_params(a, b, m);
        // (-1)^(p+q+1) / z
        let w = neg_one_pow(a.len() + b.len() + 1) / z;
        let (n, term) = (0.0, 1.0);
        Self {
            up,
            low,
            w,
            n,
            term,
            order,
            u,
        }
    }

    /// Let paired weights decay to the binary64 normal floor before reaching the double-double
    /// cutoff.
    pub(super) const SCALE: f64 = Dd::MIN_POSITIVE / f64::MIN_POSITIVE;

    /// Simple and double residues of a pair in DLMF 16.8.8 and 16.11.2. The linear coefficient of
    /// `u` is the logarithmic derivative of the regular factors in DLMF 16.5.1.
    pub(super) fn paired(
        self,
        a: &[f64],
        b: &[f64],
        z: f64,
    ) -> Option<impl Iterator<Item = (Dd, f64, f64)>> {
        (self.u[0].len() == 2).then_some(())?;
        let am = self.up[0];
        let mut u = ln_dd(-z);
        let mut size = 1.0 + u.abs_up();
        let mut err = Dd::EPSILON * size;
        let gammas = once((am, -1.0))
            .chain(a.iter().map(|&x| (x - am, 1.0)))
            .chain(b.iter().map(|&x| (x - am, -1.0)));
        for (x, sign) in gammas {
            let (v, e) = digamma_regular(x)?;
            u = u + sign * v;
            size = (size + v.abs_up() + e).next_up();
            err += e + Dd::EPSILON * size;
        }
        // DLMF 16.11.2: the inverse series argument is (-1)^(p + q + 1) / z.
        let divisor = neg_one_pow(a.len() + b.len() + 1) * z;
        let clamp = a.len() == b.len() + 1 || matches!((a.len(), b.len()), (2, 2) | (3, 3));
        let (mut t, mut order) = (Dd::new(Self::SCALE), self.order);
        let mut bound_only = false;
        Some((0_u32..).map(f64::from).map_while(move |n| {
            is_normal(t).then_some(())?;
            let value = match order {
                2 => t * u,
                1 => t,
                _ => Dd::ZERO,
            };
            // The majorant includes 1 even when the weight vanishes. It grows by at most
            // growth_bound per step, independently of cancellation in u.
            let scale = t.abs_up();
            let bound = (scale * size).next_up();
            let item = if bound_only {
                (Dd::ZERO, bound, bound)
            } else {
                (value, bound, scale * err + Dd::EPSILON * bound)
            };
            // The weight can underflow before the tail bound applies. Track a clamped
            // majorant through regrowth and charge omitted residues to the error. The emitted
            // bounds can then jump, but the tail ratio still holds from the current majorant.
            let mut bound_underflow = |t: Dd| {
                if clamp && t.hi.abs() < Dd::MIN_POSITIVE {
                    bound_only = true;
                    Dd::new(Dd::MIN_POSITIVE)
                } else {
                    t
                }
            };
            let factors = zip(&self.up, repeat(1)).chain(zip(&self.low, repeat(-1)));
            for (&param, power) in factors {
                let x = param + n;
                if x == 0.0 {
                    (t, order) = (-t, order - power);
                } else {
                    t = bound_underflow(if power > 0 { t * x } else { t / x });
                    is_normal(t).then_some(())?;
                    let r = f64::from(power) / x;
                    u = u - r;
                    size = (size + r.abs_up()).next_up();
                }
            }
            t = bound_underflow(t / divisor);
            Some(item)
        }))
    }

    /// Accumulate absolute weight errors and include them in the geometric tail bound.
    pub(super) fn with_weight_error(mut self, err: &mut f64) -> impl Iterator<Item = (f64, f64)> {
        let factors = (self.up.len() + self.low.len()) as f64;
        from_fn(move || {
            let degree = f64::from((self.order - 1).max(0));
            let n = self.n;
            let scale = self.term.abs();
            let (t, size) = self.next()?;
            // Each degree can carry one Taylor coefficient. Allow 4 eps per ln_gamma_coef
            // (also absolute near zeros), the coefficient and pole sums and exp_series products.
            let seed = 4.0 * (size + factors * scale) + (factors + degree + 2.0) * size;
            // Per degree and step, at most one addition per factor plus a shifted reciprocal,
            // product and addition in mul_linear. The constant coefficient stays exact.
            let step = 0.5 * (factors + 4.0) * size;
            let error = degree * f64::EPSILON * (seed + n * step);
            *err += error;
            Some((t, size + error))
        })
    }

    /// The parameters `up` and `low` in double-double, in descending order for ratio bounds
    pub(super) fn params(&self) -> [Vec<Dd>; 2] {
        let [mut up, mut low] = [self.up.clone(), self.low.clone()];
        super::sort_descending_dd(&mut up);
        super::sort_descending_dd(&mut low);
        [up, low]
    }

    /// Bound on the ratio of the bounds on two successive residues from term `n` on, relative
    /// to that on the ratio of their `t_n`, for the parameters `up` and `low` in double-double,
    /// which plus `n` must exceed 1
    ///
    /// It is the product of the sums of the sizes of the coefficients of `1 - eps / (x + n)`
    /// and of `1 / (1 - eps / (x + n))`, rounded upward so shifted low parts are preserved.
    pub(super) fn growth_bound(up: &[Dd], low: &[Dd], n: f64) -> f64 {
        let factor = |v: Dd| {
            let d = super::dd_hi_down(v);
            if d > 0.0 {
                1.0 + 1.0 / d
            } else {
                f64::INFINITY
            }
        };
        let up_f = up.iter().map(|&x| factor(x + n));
        let low_f = low.iter().map(|&x| factor((x + n) - 1.0));
        let slack = 1.0 + 2.0 * (up.len() + low.len()) as f64 * f64::EPSILON;
        up_f.chain(low_f).product::<f64>() * slack
    }
}

impl Iterator for Residues {
    type Item = (f64, f64);

    fn next(&mut self) -> Option<(f64, f64)> {
        if !self.term.is_normal() {
            return None;
        }
        // (there is no residue for an order below 1)
        let k = usize::try_from(self.order).unwrap_or(0);
        let weight = k.checked_sub(1).map_or(0.0, |i| self.u[0][i]);
        let size = self.u[1][..k].iter().copied().fold(0.0, f64::max);
        let item = (self.term * weight, self.term.abs() * size);
        let factors = zip(&self.up, repeat(1)).chain(zip(&self.low, repeat(-1)));
        for (&x, power) in factors {
            let c = f64::from(x + self.n);
            if c == 0.0 {
                (self.term, self.order) = (-self.term, self.order - power);
            } else {
                self.term = if power > 0 {
                    self.term * c
                } else {
                    self.term / c
                };
                mul_linear_sized(&mut self.u, -1.0 / c, power);
            }
        }
        self.term *= self.w;
        self.n += 1.0;
        Some(item)
    }
}

#[cfg(test)]
mod tests {
    use core::f64::consts::{LN_2, PI};

    use super::*;
    use crate::utils::EGAMMA;

    const ZETA_3: f64 = 1.202_056_903_159_594_2;

    #[test]
    fn test_linear() {
        // (1 + 2 ε + 3 ε^2) (1 - 4 ε), and back
        let mut u = [1.0, 2.0, 3.0];
        mul_linear(&mut u, -4.0, 1);
        assert_eq!(u, [1.0, -2.0, -5.0]);
        mul_linear(&mut u, -4.0, -1);
        assert_eq!(u, [1.0, 2.0, 3.0]);
    }

    #[test]
    fn test_exp_series() {
        assert_eq!(exp_series(&[]), [1.0]);
        // exp(2 ε) and exp(ε^2 - ε)
        assert_eq!(exp_series(&[2.0, 0.0, 0.0]), [1.0, 2.0, 2.0, 4.0 / 3.0]);
        assert_eq!(exp_series(&[-1.0, 1.0, 0.0]), [1.0, -1.0, 1.5, -7.0 / 6.0]);
    }

    #[test]
    fn test_pole_distance() {
        assert_eq!(pole_distance(Dd::new(0.5)), None);
        assert_eq!(pole_distance(Dd::new(0.25)), Some(0.25));
        assert_eq!(pole_distance(Dd::new(-2.0)), Some(0.0));
        // exact, unlike that of the rounded -0.9999999999
        assert_eq!(pole_distance(Dd::new(1e-10) - 1.0), Some(1e-10));
    }

    #[test]
    fn test_ln_gamma_coef() {
        let check = |j, x: Dd, expected: f64| {
            let c = ln_gamma_coef(j, x);
            let tol = 4.0 * f64::EPSILON * expected.abs().max(1.0);
            assert!((c - expected).abs() <= tol, "{j} {}: {c}", x.hi);
        };
        let zeta_2 = PI * PI / 6.0;
        for (j, x, expected) in [
            // ψ(x), ψ'(x) / 2, and ψ''(1) / 6
            (1, 1.0, -EGAMMA),
            (2, 1.0, zeta_2 / 2.0),
            (2, 3.0, (zeta_2 - 1.25) / 2.0),
            (3, 1.0, -ZETA_3 / 3.0),
            // at the poles 0 and -2: of Γ(1 + ε), over (ε - 1) (ε - 2) for the latter
            (1, 0.0, -EGAMMA),
            (2, 0.0, zeta_2 / 2.0),
            (1, -2.0, 1.5 - EGAMMA),
            (2, -2.0, (zeta_2 + 1.25) / 2.0),
            (3, -2.0, (1.125 - ZETA_3) / 3.0),
            // at a distance 1/2 from the pole -1: ψ(x) + 2
            (1, -0.5, 4.0 - EGAMMA - 2.0 * LN_2),
        ] {
            check(j, Dd::new(x), expected);
        }
        // x - k, where the low part of x is most of its distance to the nearest pole, or
        // a large part of it (Arb references)
        for (j, [x, k], expected) in [
            (1, [1e-10, 1.0], 0.422_784_335_362_960_56),
            (2, [1e-10, 1.0], 1.322_467_033_403_907_5),
            (3, [1e-10, 1.0], -0.067_352_300_844_965_77),
            (1, [-1e-10, 3.0], 1.256_117_668_131_195_9),
            (3, [-1e-10, 3.0], -0.013_339_955_589_902_641),
            // (the high part of x is a pole, unlike x)
            (1, [1e-20, 1.0], 1.0 - EGAMMA),
            (1, [-0.3, 40.0], 2.657_874_444_385_43),
            (2, [0.3, 40.0], 1.971_714_126_134_391_6),
            (3, [0.3, 40.0], 0.872_651_943_111_215_1),
            (1, [0.1, 1e9], 21.054_437_846_882_387),
            (4, [0.1, 1e9], 0.593_828_786_835_143_2),
        ] {
            check(j, Dd::new(x) - k, expected);
        }
    }

    /// Whether `y` is within a few ulp of an `expected` value of up to about 10
    fn close(y: f64, expected: f64) -> bool {
        (y - expected).abs() <= 1e-14
    }

    #[test]
    fn test_of_class() {
        // 2F1(1, 1; 2; z) = -ln(1 - z) / z = (ln(-z) + ln(1 - 1 / z)) / -z: a pole of order 2
        let residues = Residues::of_class(&[1.0; 2], &[2.0], 0, -3.0);
        assert_eq!(residues.order, 2);
        assert!(close(residues.u[0][1], 3.0_f64.ln()));
        // 3F2(1, 1, 1; 2, 2; z) = Li_2(z) / z, which is
        // (ln(-z)^2 / 2 + π^2 / 6 + Li_2(1 / z)) / -z: a pole of order 3
        let (l, zeta_2) = (40.0_f64.ln(), PI * PI / 6.0);
        let residues = Residues::of_class(&[1.0; 3], &[2.0; 2], 0, -40.0);
        assert_eq!(residues.order, 3);
        assert!(close(residues.u[0][2], l * l / 2.0 + zeta_2));
        // for z > 0, with ln(z) ∓ π i, the bound holds for (ln(z)^2 - π^2) / 2 + π^2 / 6
        let residues = Residues::of_class(&[1.0; 3], &[2.0; 2], 0, 40.0);
        assert!(residues.u[1][2] >= (l * l + PI * PI) / 2.0 + zeta_2);
    }

    #[test]
    fn test_residues() {
        // no other a_i differs from a_m by an integer: the term of a_1 = 1 of
        // 2F1(1, 1.5; 2; z), a series with the parameters 1 and 0 over 0.5
        let mut residues = Residues::of_class(&[1.0, 1.5], &[2.0], 0, -3.0);
        assert_eq!(residues.next(), Some((1.0, 1.0)));
        assert_eq!(residues.next(), Some((0.0, 0.0)));
        // 2F1(1, 1; 2; z): ln(-z), and the terms of ln(1 - 1 / z) from the simple poles after
        // the zero factor of b_1
        let mut residues = Residues::of_class(&[1.0; 2], &[2.0], 0, -3.0);
        for expected in [3.0_f64.ln(), 1.0 / 3.0, -1.0 / 18.0] {
            let (t, size) = residues.next().unwrap();
            assert!(close(t, expected) && size >= t.abs(), "{t} {size}");
        }
        // preserving parameter order avoids multiplying two tiny factors together to zero
        let tiny = crate::utils::pow2(-538);
        let mut residues = Residues::of_class(
            &[tiny; 2],
            &[4096.0, 4096.0, 4096.0, 4096.0, 4096.0, 1.0],
            0,
            -10.0,
        );
        assert!(residues.next().is_some());
        let (t1, size1) = residues.next().unwrap();
        assert!(t1.is_normal() && size1.is_normal(), "{t1}, {size1}");
    }
}
