//! Euler's expansion in w = z/(z-1), derived from the hypergeometric ODE (DLMF 16.8.3).

use core::mem::take;

use num_bigint::{BigInt, BigUint};

use super::{
    Dd, Estimate, OrBetter, PFQ_DD_MAXITER, PFQ_TOL, SeriesReal, ln_dd, pfq_settled,
    sort_descending,
};
use crate::ext::{Scaled, fixed};

// Limit the quadratic retry to 1 KiB of binary64 balls and eight column steps per term.
const MAX_COLUMNS: usize = 8;

// Cover up to 8 operations per bound update, with a factor of two for outward rounding.
const PAD: f64 = 1.0 + 16.0 * f64::EPSILON;
// Five coefficient operations, one multiply, one add, and one allowance for higher orders.
const STEP_ROUNDINGS: f64 = 5.0 + 1.0 + 1.0 + 1.0;

#[derive(Clone, Copy, Default)]
struct Ball<T>(T, f64);

impl<T: SeriesReal> Ball<T> {
    fn size(self) -> f64 {
        (self.0.abs_up() + self.1) * PAD
    }

    // Radius includes the coefficient's formation, multiplication and addition, and
    // an absolute allowance where the low word underflows.
    fn add_scaled(self, c: T, b: Self) -> Self {
        let term = c * b.0;
        let noise = STEP_ROUNDINGS * T::EPSILON * (self.0.abs_up() + term.abs_up());
        Self(self.0 + term, (self.1 + c.abs_up() * b.1 + noise + T::MIN_POSITIVE) * PAD)
    }
}

#[cold]
pub(super) fn estimate(
    a: &mut [f64],
    b: &mut [f64],
    z: f64,
    prefix: &mut Option<usize>,
) -> Option<Estimate> {
    // The padded geometric tail ratio is at least w * PAD.
    if !(1.0 / (1.0 - PAD)..=-0.5).contains(&z) || b.is_empty() || a.len() != b.len() + 1 {
        return None;
    }
    // Keep ratios of parameters and the residuals in their divisions representable.
    let safe = Dd::MIN_POSITIVE.sqrt();
    let range = safe..=1.0 / safe;
    let limit = PFQ_DD_MAXITER as usize / (2 * b.len());
    let settled = pfq_settled(a, b);
    if limit as f64 <= settled + 1.0 || !a.iter().chain(&*b).all(|x| range.contains(&x.abs())) {
        return None;
    }
    sort_descending(a);
    sort_descending(b);
    // The absolute majorant of the first two scaled terms is (1-z)^(-a1) times
    // 1+w(|a1|+|prod a/prod b|). It decreases with a1 since -ln(1-w) > w.
    sum::<f64>(a, b, z, settled, limit, prefix)
        .or_else(|| sum::<Dd>(a, b, z, settled, limit, prefix))
}

/// Retry the Euler prefix with a shared exact denominator.
#[cold]
pub(super) fn exact_prefix(a: &[f64], b: &[f64], z: f64) -> Option<Estimate> {
    (z < -1.0 && z.is_finite() && matches!((a.len(), b.len()), (3, 2) | (4, 3))).then_some(())?;
    let n = PFQ_DD_MAXITER / (2 * b.len() as u32);
    let settled = pfq_settled(a, b);
    (f64::from(n) > settled + 1.0).then_some(())?;
    let (&a1, u) = a.split_first()?;
    let w = -z / (1.0 - z);
    let euler = Euler { a1, u, b, w };
    // Keep early stops when the ordinary bound contracts. At the limit use the tighter bound.
    euler.tail_bound(f64::from(n), 1.0, true)?;
    let tight = euler.tail_bound(f64::from(n), 1.0, false).is_none();
    let (p, q, _) = fixed::pair(-z, 1.0);
    let (a, one, _) = fixed::pair(a1, 1.0);
    let divisor = (&p + q) * &one;
    let pairs: Vec<_> = euler.pairs().map(|(&u, &b)| fixed::pair(u, b)).collect();
    let mut state = vec![BigInt::ZERO; b.len()];
    let (mut sum, mut den, mut x) = (BigInt::ZERO, BigInt::ONE, BigInt::ONE);
    let mut y = None;
    for k in 0..n {
        sum += &x;
        let mut scale = &divisor * (k + 1);
        let r = (&a + &one * k) * &p;
        // Clear k + b in each forward_step increment before applying the weight ratio.
        for (i, (u, b, shift)) in pairs.iter().enumerate() {
            let next = ((take(&mut state[i]) * k) << shift) + (u - b) * &x;
            let factor = b + (BigInt::from(k) << shift);
            scale *= &factor;
            for d in &mut state {
                *d *= &factor;
            }
            if i + 1 < state.len() {
                x = x * factor + &next;
            }
            state[i] = next * &r;
        }
        x = -state.iter().sum::<BigInt>();
        den *= &scale;
        sum *= scale;
        if f64::from(k) <= settled {
            continue;
        }
        let Some(tail) = euler.tail_bound(f64::from(k + 1), 1.0, tight || k + 1 == n) else {
            continue;
        };
        let (s, d) = (sum.bits() as i32, den.bits() as i32);
        let m = fixed::to_f64(&sum, s)?;
        let norm = state.iter().map(BigInt::magnitude).sum::<BigUint>().into();
        let err = tail * fixed::to_f64(&norm, s)? / m.abs() * PAD;
        if k + 1 < n && !(err < f64::EPSILON) {
            continue;
        }
        let divisor = fixed::to_f64(&den, d)?;
        let l = -a1 * ln_dd(Dd::ONE - z);
        let scaled = |m, err| {
            // Two rounded mantissas and one division.
            let v = Scaled::new(m / divisor, s - d, err + 2.0 * f64::EPSILON)?;
            Estimate::scaled_certain(v.with_l(l))
        };
        y = scaled(m, err);
        if k + 1 == n {
            // Sum as many more terms without growing the exact denominator. Accumulate the
            // correction separately to avoid rounding the prefix at each step.
            y = y.or_better(|| {
                let balls: Option<Vec<_>> = state
                    .iter()
                    .map(|x| {
                        fixed::to_f64(x, s)
                            .map(|v| Ball(v, v.abs() * f64::EPSILON + f64::MIN_POSITIVE))
                    })
                    .collect();
                let mut balls = balls?;
                let mut correction = Ball::default();
                for j in n..2 * n {
                    euler.forward_step(f64::from(j), &mut balls, |x| {
                        correction = correction.add_scaled(1.0, x);
                    });
                }
                let norm = balls.iter().map(|x| x.size()).sum::<f64>() * PAD;
                let tail = euler.tail_bound(f64::from(2 * n), norm, true)?;
                let Ball(value, error) = Ball(m, 0.0).add_scaled(1.0, correction);
                scaled(value, (error + tail) / value.abs() * PAD)
            });
        }
        if y.is_some_and(|v| v.y.abs() * (1.0 - v.err) > f64::MIN_POSITIVE) {
            break;
        }
    }
    y.filter(|v| v.y.is_normal())
}

#[cold]
fn sum<T: SeriesReal + Default>(
    a: &[f64],
    b: &[f64],
    z: f64,
    settled: f64,
    limit: usize,
    prefix: &mut Option<usize>,
) -> Option<Estimate> {
    let (&a1, u) = a.split_first()?;
    let real = T::from_f64;
    let w = real(-z) / (real(1.0) + -z);
    let euler = Euler { a1, u, b, w };
    let mut state = vec![Ball::default(); b.len()];
    let (mut history, mut partial_sum) = (Vec::new(), 0.0);
    for k in 0..limit {
        let k = k as f64;
        let mag = euler.forward_step(k, &mut state, |x| partial_sum += x.0.to_f64());
        history.push(mag);
        let norm =
            state.iter().map(|d| d.size()).sum::<f64>() * (1.0 + b.len() as f64 * f64::EPSILON);
        norm.is_finite().then_some(())?;
        // Sum until the tail is below rounding, but at the work limit let the final error
        // check decide.
        let tail_tol = if k + 1.0 < limit as f64 {
            f64::EPSILON * partial_sum.abs()
        } else {
            f64::INFINITY
        };
        // The undivided norm is a cheap lower bound on the geometric tail bound below.
        if k <= settled || norm > tail_tol {
            continue;
        }
        let Some(tail) = euler.tail_bound(k + 1.0, norm, false) else {
            continue;
        };
        if tail > tail_tol {
            continue;
        }
        let (value, error) = euler.backward_sum(&history, tail);
        let (y, err) = scaled(a1, z, value.to_f64(), error)?;
        // Retry a rejected double-double bound with signed error columns.
        // Save the prefix length until the other continuation methods have declined.
        if T::EPSILON == Dd::EPSILON && err > PFQ_TOL && b.len() <= MAX_COLUMNS {
            *prefix = Some(history.len());
        }
        return checked(y, err);
    }
    None
}

/// Apply the prefactor (1-z)^(-a1) and return the relative error before output rounding.
fn scaled(a1: f64, z: f64, m: f64, error: f64) -> Option<(f64, f64)> {
    m.is_normal().then_some(())?;
    let y = crate::ext::exp_rounded_times(-a1 * ln_dd(Dd::ONE - z), Dd::new(m));
    // Allow one epsilon each for rounding the sum and applying the prefactor.
    Some((y, error / m.abs() + 2.0 * f64::EPSILON))
}

/// Round, then accept within the tolerance if the upper bound stays finite.
fn checked(y: f64, err: f64) -> Option<Estimate> {
    let y = Estimate::rounded(y, err);
    (y.is_accurate() && y.y.mul_add(y.err, y.y).is_finite()).then_some(y)
}

/// Tighten the bound on the same prefix. Only the error depends on the forward magnitudes.
#[cold]
#[inline(never)]
pub(super) fn columns(a: &[f64], b: &[f64], z: f64, n: usize) -> Option<Estimate> {
    let (&a1, u) = a.split_first()?;
    let q = b.len();
    let w = Dd::new(-z) / (Dd::ONE - z);
    let euler = Euler { a1, u, b, w };
    let map = Euler {
        a1,
        u,
        b,
        w: f64::from(w),
    };
    let mut state = vec![Ball::default(); q];
    let mut history = vec![0.0; n];
    history[0] = euler.forward_step(0.0, &mut state, |_| {});
    // For k > 0 the step is linear. Keep each incoming radius signed for two steps
    // to capture cancellation between its direct contribution and its share of x.
    for (i, block) in history[1..].chunks_mut(2).enumerate() {
        let mut columns = [[Ball::default(); MAX_COLUMNS]; MAX_COLUMNS];
        for (j, d) in state.iter_mut().enumerate() {
            columns[j][j].0 = take(&mut d.1);
        }
        for (j, mag) in block.iter_mut().enumerate() {
            let k = (2 * i + j + 1) as f64;
            *mag = euler.forward_step(k, &mut state, |_| {});
            for col in &mut columns[..q] {
                *mag = (*mag + map.forward_step(k, &mut col[..q], |_| {})).next_up();
            }
        }
        for col in &columns[..q] {
            for (d, c) in state.iter_mut().zip(col) {
                d.1 = (d.1 + c.size()).next_up();
            }
        }
    }
    let norm = state.iter().fold(0.0, |s, d| (s + d.size()).next_up());
    let tail = euler.tail_bound(n as f64, norm, false)?;
    let (value, error) = euler.backward_sum(&history, tail);
    let (y, err) = scaled(a1, z, f64::from(value), error)?;
    checked(y, err)
}

struct Euler<'a, T> {
    a1: f64,
    u: &'a [f64],
    b: &'a [f64],
    w: T,
}

impl<T: SeriesReal + Default> Euler<'_, T> {
    fn pairs(&self) -> impl DoubleEndedIterator<Item = (&f64, &f64)> + ExactSizeIterator {
        self.u.iter().zip(self.b).rev()
    }

    fn ratio(&self, k: f64) -> T {
        self.w * (T::from_f64(self.a1) + k) / T::from_f64(k + 1.0)
    }

    fn factors(k: f64, u: f64, b: f64) -> (T, T, T) {
        let real = T::from_f64;
        let inv = real(1.0) / (real(b) + k);
        (inv * real(k), inv * (real(u) + -b), inv * (real(u) + k))
    }

    // Write H(n) = prod (u)_n/(b)_n for the parameters other than a1. Successively multiply
    // H(n) by (n+u_i)/(n+b_i), ending at H(n+1). Under the signed binomial transform,
    // n becomes k(1-E⁻), and H(n+1) becomes f_k-f_{k+1}. Thus for each intermediate x
    // and its increment d, (k+b_i)d = k d_old + (u_i-b_i)x, and f_{k+1} = -sum d.
    // We include the weight (a1)_k w^k/k! in the states.
    #[inline]
    fn forward_step(&self, k: f64, state: &mut [Ball<T>], add: impl FnOnce(Ball<T>)) -> f64 {
        let real = T::from_f64;
        let zero = Ball::default();
        let mut x = state.iter().fold(zero, |s, &d| s.add_scaled(real(1.0), d));
        x.0 = if k == 0.0 { real(1.0) } else { -x.0 };
        add(x);
        let mut mag = x.size();
        let r = self.ratio(k);
        for ((&u, &b), d) in self.pairs().zip(state) {
            let (beta, h, alpha) = Self::factors(k, u, b);
            let old = zero.add_scaled(beta, *d);
            let y = old.add_scaled(h, x);
            mag = mag.max(d.size()).max(y.size());
            *d = zero.add_scaled(r, y);
            x = old.add_scaled(alpha, x);
            mag = mag.max(x.size());
        }
        mag
    }

    // In the unscaled step, |x| <= ||d_old||_1 + sum of the increments |d-d_old|
    // already made. Each factor grows that bound by at most 1+(|u-b|+|b|)/(k+b).
    fn tail_bound(&self, n: f64, norm: f64, tight: bool) -> Option<f64> {
        let max_ratio = self.w.to_f64() * 1.0_f64.max(((self.a1 + n) / (n + 1.0)).abs()) * PAD;
        let rho = self.pairs().fold(max_ratio, |t, (&u, &b)| {
            // For a tighter bound, replace each |d_old| + |d-d_old| by max(|d|, |d-d_old|).
            // In (k+b)(d-d_old) = -u*d_old + (u-b)(x+d_old), x+d_old sums only other
            // entries' increments or negatives. Their columns grow by 1+|u-b|/(k+b),
            // this one by max(|u|, |k+b-u|)/(k+b).
            let h = (u - b).abs();
            let growth = if tight { h.max(-u) } else { h + b.abs() };
            t * (1.0 + growth / (n + b)) * PAD
        });
        if rho >= 1.0 {
            return None;
        }
        Some(norm / (1.0 - rho))
    }

    // Sum the finite prefix backwards. A local adjoint residual contributes at most
    // its size times the enclosed magnitude of the corresponding forward state.
    fn backward_sum(&self, history: &[f64], mut error: f64) -> (T, f64) {
        let real = T::from_f64;
        let mut g = vec![real(0.0); self.b.len()];
        let min_noise = T::MIN_POSITIVE * self.b.len() as f64;
        let mut value = real(0.0);
        for (k, mag) in history.iter().enumerate().rev() {
            let k = k as f64;
            let r = self.ratio(k);
            let (mut h, mut noise) = (real(0.0), 0.0);
            for ((&u, &b), g) in self.pairs().zip(&mut g).rev() {
                let (beta, c, _) = Self::factors(k, u, b);
                let p = r * *g;
                let v = p + h;
                *g = beta * v;
                let t = c * v;
                noise += p.abs_up() + h.abs_up() + g.abs_up() + t.abs_up();
                h = h + t;
            }
            value = h + 1.0;
            noise += h.abs_up() + 1.0;
            for g in &mut g {
                noise += g.abs_up() + value.abs_up();
                *g = *g - value;
            }
            // Each adjoint residual has the same coefficient, multiply, and add budget.
            error = (error + mag * (STEP_ROUNDINGS * T::EPSILON * noise + min_noise)) * PAD;
        }
        (value, error)
    }
}
