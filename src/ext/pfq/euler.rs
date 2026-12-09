//! Euler's expansion in w = z/(z-1), derived from the hypergeometric ODE (DLMF 16.8.3).

use super::{Dd, Estimate, PFQ_DD_MAXITER, SeriesReal, ln_dd, pfq_settled, sort_descending};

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
pub(super) fn estimate(a: &mut [f64], b: &mut [f64], z: f64) -> Option<Estimate> {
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
    sum::<f64>(a, b, z, settled, limit).or_else(|| sum::<Dd>(a, b, z, settled, limit))
}

#[cold]
fn sum<T: SeriesReal + Default>(
    a: &[f64],
    b: &[f64],
    z: f64,
    settled: f64,
    limit: usize,
) -> Option<Estimate> {
    let (&a1, u) = a.split_first()?;
    let real = T::from_f64;
    let w = real(-z) / (real(1.0) + -z);
    let pairs = || u.iter().zip(b).rev();
    let ratio = |k: f64| w * (real(a1) + k) / real(k + 1.0);
    let factors = |k: f64, u: f64, b: f64| {
        let inv = real(1.0) / (real(b) + k);
        (inv * real(k), inv * (real(u) + -b), inv * (real(u) + k))
    };
    let zero = Ball::<T>::default();
    let mut state = vec![zero; b.len()];
    let (mut history, mut sum) = (Vec::new(), 0.0);
    // Write H(n) = prod (u)_n/(b)_n for the parameters other than a1. Successively multiply
    // H(n) by (n+u_i)/(n+b_i), ending at H(n+1). Under the signed binomial transform,
    // n becomes k(1-E⁻), and H(n+1) becomes f_k-f_{k+1}. Thus for each intermediate x
    // and its increment d, (k+b_i)d = k d_old + (u_i-b_i)x, and f_{k+1} = -sum d.
    // We include the weight (a1)_k w^k/k! in the states.
    for k in 0..limit {
        let k = k as f64;
        let mut x = state.iter().fold(zero, |s, &d| s.add_scaled(real(1.0), d));
        x.0 = if k == 0.0 { real(1.0) } else { -x.0 };
        sum += x.0.to_f64();
        let mut mag = x.size();
        let r = ratio(k);
        for ((&u, &b), d) in pairs().zip(&mut state) {
            let (beta, h, alpha) = factors(k, u, b);
            let old = zero.add_scaled(beta, *d);
            let y = old.add_scaled(h, x);
            mag = mag.max(d.size()).max(y.size());
            *d = zero.add_scaled(r, y);
            x = old.add_scaled(alpha, x);
            mag = mag.max(x.size());
        }
        history.push(mag);
        let norm =
            state.iter().map(|d| d.size()).sum::<f64>() * (1.0 + b.len() as f64 * f64::EPSILON);
        norm.is_finite().then_some(())?;
        // Sum until the tail is below rounding, but at the work limit let the final error
        // check decide.
        let tail_tol = if k + 1.0 < limit as f64 {
            f64::EPSILON * sum.abs()
        } else {
            f64::INFINITY
        };
        // The undivided norm is a cheap lower bound on the geometric tail bound below.
        if k <= settled || norm > tail_tol {
            continue;
        }
        // In the unscaled step, |x| <= ||d_old||_1 + sum of the increments |d-d_old|
        // already made. Each factor grows that bound by at most 1+(|u-b|+|b|)/(k+b).
        let n = k + 1.0;
        let max_ratio = w.to_f64() * (1.0_f64.max(((a1 + n) / (n + 1.0)).abs())) * PAD;
        let rho = pairs()
            .fold(max_ratio, |t, (&u, &b)| t * (1.0 + ((u - b).abs() + b.abs()) / (n + b)) * PAD);
        if rho >= 1.0 {
            continue;
        }
        let mut error = norm / (1.0 - rho);
        if error > tail_tol {
            continue;
        }
        // Sum the finite prefix backwards. A local adjoint residual contributes at most
        // its size times the enclosed magnitude of the corresponding forward state.
        let mut g = vec![real(0.0); b.len()];
        let mut value = real(0.0);
        for (k, mag) in history.iter().enumerate().rev() {
            let k = k as f64;
            let r = ratio(k);
            let (mut h, mut noise) = (real(0.0), 0.0);
            for ((&u, &b), g) in pairs().zip(&mut g).rev() {
                let (beta, c, _) = factors(k, u, b);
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
            error = (error
                + mag * (STEP_ROUNDINGS * T::EPSILON * noise + T::MIN_POSITIVE * b.len() as f64))
                * PAD;
        }
        let m = value.to_f64();
        m.is_normal().then_some(())?;
        let y = crate::ext::exp_rounded_times(-a1 * ln_dd(Dd::ONE - z), Dd::new(m));
        // Allow one epsilon each for rounding the sum and applying the prefactor.
        let y = Estimate::rounded(y, error / m.abs() + 2.0 * f64::EPSILON);
        return (y.is_accurate() && y.y.mul_add(y.err, y.y).is_finite()).then_some(y);
    }
    None
}
