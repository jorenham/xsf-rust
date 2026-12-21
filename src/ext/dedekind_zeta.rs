use core::f64::consts::{FRAC_PI_2, PI, TAU};
use core::iter::once;

use num_complex::Complex;

use super::dirichlet_l::{complex_series, hurwitz_terms};
use crate::consts::{EGAMMA, LN_EPSILON};
use crate::ext::{ln_dd, split_exp};
use crate::utils::is_neg_int;
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, ldexp_f64};
use crate::xsf::{
    cloggamma, hurwitz_power, kahan_step, lift_height, reflection_scale_phase,
    zeta_reflection_scaled,
};
use crate::{cospi, polylog, riemann_zeta, sinpi};

/// Argument type for [`dedekind_zeta`].
pub trait DedekindZetaArg: crate::sealed::Sealed + Sized {
    fn dedekind_zeta(self, d: i64) -> Option<Self>;
}

impl DedekindZetaArg for f64 {
    fn dedekind_zeta(self, d: i64) -> Option<Self> {
        evaluate(self.into(), d).map(|z| z.re)
    }
}

impl DedekindZetaArg for Complex<f64> {
    fn dedekind_zeta(self, d: i64) -> Option<Self> {
        evaluate(self.into(), d).map(Into::into)
    }
}

/// Dedekind zeta function $\zeta_K(s)$ of a quadratic field for real or complex $s$
///
/// # Definition
///
/// $$ \zeta_K(s) = \zeta(s) L(s, \chi_D), \qquad K = \mathbb{Q}(\sqrt{d}), $$
///
/// where `d` is any non-square integer and $D$ is the discriminant of $K$. The Kronecker symbol
/// $\chi_D(n) = (D/n)$ is a primitive Dirichlet character modulo $\abs{D}$ [^DLMF].
///
/// - At the simple pole $s = 1$ the result is $+\infty$. At $+\infty$ the result is $1$.
/// - For $D > 0$ there is a simple zero at zero and a double zero at each negative even integer.
/// - For $D < 0$ each negative integer is a simple zero and $\zeta_K(0) = -L(0,\chi_D)/2$.
/// - Returns `Some(NaN)` for nonfinite $s$ other than $+\infty$.
/// - Returns `None` if `d` is a perfect square or if the evaluation fails numerically.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/25.15>
/// and <https://dlmf.nist.gov/25.10.i>.
///
/// # Types
/// - `T`: [`f64`] or [`Complex<f64>`].
///
/// # See also
/// - [`riemann_zeta`]: Riemann zeta function $\zeta(s)$
/// - [`dirichlet_l`](crate::dirichlet_l): Dirichlet $L$-function $L(s, \chi)$
#[must_use]
pub fn dedekind_zeta<T: DedekindZetaArg>(s: T, d: i32) -> Option<T> {
    s.dedekind_zeta(discriminant(d)?)
}

/// Fundamental discriminant of Q(√d), or `None` if d is a square.
fn discriminant(d: i32) -> Option<i64> {
    // Both |d| and four times its squarefree part can exceed i32::MAX.
    let mut m = i64::from(d);
    for p in once(2).chain((3..).step_by(2)) {
        let square = p * p;
        if square > m.abs() {
            break;
        }
        while m % square == 0 {
            m /= square;
        }
    }
    if m == 0 || m == 1 {
        None
    } else if m.rem_euclid(4) == 1 {
        Some(m)
    } else {
        Some(4 * m)
    }
}

/// Kronecker symbol (D/n) for a quadratic discriminant and nonnegative n.
fn kronecker(d: i64, n: i32) -> f64 {
    // For odd D, reciprocity gives (n/|D|). Otherwise only odd n contribute.
    let (mut a, mut b) = if d % 2 != 0 {
        // Odd discriminants are squarefree parts of the input, so |D| fits in i32.
        (n, d.abs() as i32)
    } else if n % 2 == 0 {
        return 0.0;
    } else {
        (d.rem_euclid(i64::from(n)) as i32, n)
    };
    // Jacobi symbol by quadratic reciprocity (DLMF 27.9.2, 27.9.3).
    let mut sign = 1.0;
    while a != 0 {
        let twos = a.trailing_zeros();
        a >>= twos;
        if twos % 2 == 1 && matches!(b % 8, 3 | 5) {
            sign = -sign;
        }
        if a % 4 == 3 && b % 4 == 3 {
            sign = -sign;
        }
        (a, b) = (b % a, a);
    }
    if b == 1 { sign } else { 0.0 }
}

// At zero height the theta sum visits about 64 sqrt(q) character values.
const PERIOD_LIMIT: i64 = 64 * 64;

// With tan(phi) = Im(s)/6 the rotation leaves at most a factor exp(3) from Gamma decay.
const HEIGHT_SCALE: f64 = 6.0;

/// Quadratic L-function with the Kronecker symbol evaluated as needed.
fn quadratic_l(s: C64, d: i64) -> C64 {
    // DLMF 25.15.1. For sigma = Re(s) >= 3 the integral bound on the tail after n terms gives
    // n^(1-sigma) / (sigma-1) <= epsilon * 2^-sigma, as in zeta_reflection_scaled.
    if s.re >= 3.0 {
        let n = (2.0 * f64::EPSILON.powf(-1.0 / (s.re - 1.0))).ceil() as i32;
        if i64::from(n) <= d.abs().min(PERIOD_LIMIT) {
            return (2..=n).rev().fold(C64::ZERO, |sum, j| {
                sum + kronecker(d, j) * hurwitz_power(Dd::new(f64::from(j)), -s)
            }) + 1.0;
        }
    }
    if d.abs() > PERIOD_LIMIT {
        return theta_l(s, d);
    }
    let k = d.unsigned_abs() as usize;
    let q = k as f64;
    #[allow(clippy::cast_possible_wrap)] // a < k <= PERIOD_LIMIT
    let chi = |a: usize| kronecker(d, a as i32);
    if !s.is_real() {
        return complex_series(s, k, |a| chi(a).into());
    }
    if s.re == 0.0 {
        // DLMF 25.11.13. The character has zero mean, so only the first moment remains.
        let moment = (1..k).map(|a| a as f64 * chi(a)).sum::<f64>();
        return (-moment / q).into();
    }
    if s.re >= 2.0 {
        // Add the largest term last.
        return hurwitz_terms(s.re, k)
            .rev()
            .fold(0.0, |sum, (a, term)| sum + chi(a) * term)
            .into();
    }

    // DLMF 27.10.12. The Gauss sum is sqrt(q) for positive D and i sqrt(q) for negative D. Pair
    // conjugate frequencies as in dirichlet_l.
    let (mut sum, mut err) = (0.0, 0.0);
    for j in 1..=k / 2 {
        let c = chi(j);
        if c != 0.0 {
            let x = 2.0 * j as f64 / q;
            let li = polylog(s.re, Complex::new(cospi(x), sinpi(x)));
            kahan_step(&mut sum, &mut err, c * if d > 0 { li.re } else { li.im });
        }
    }
    (2.0 * sum / q.sqrt()).into()
}

/// Mellin integral of the quadratic theta series for large conductors.
fn theta_l(s: C64, d: i64) -> C64 {
    const DECAY: f64 = 64.0;

    // For theta(x) = sum chi(n) n^p exp(-π n² x/q), Poisson summation with the quadratic Gauss sum
    // gives theta(1/x) = x^(1/2+p) theta(x) (DLMF 1.8(iv), 27.10.12). Fold at |x| = 1.
    let p = f64::from(d < 0);
    let a = (s + p) * 0.5;
    let b = (1.0 - s + p) * 0.5;
    let rate = PI / d.abs() as f64;
    let log_norm = a * rate.ln() - cloggamma(a);
    // Integrate on x = exp(u + i phi). Trapezoidal aliases are 2π/h apart. The distance to the
    // nearer boundary |phi| = π/2 gives decay exp(-64) for the first alias. Use the same cutoff for
    // the Gaussian, leaving room for polynomial factors in both tails.
    let phi = (s.im / HEIGHT_SCALE).atan();
    let h = TAU * (FRAC_PI_2 - phi.abs()) / DECAY;
    let (mut sum, mut err) = (C64::ZERO, C64::ZERO);
    for j in 0.. {
        let u = c64(f64::from(j) * h, phi);
        let x = u.exp() * rate;
        let n = (DECAY / x.re).sqrt() as i32;
        if n == 0 {
            break;
        }
        let (mut theta, mut error) = (C64::ZERO, C64::ZERO);
        for i in 1..=n {
            let c = kronecker(d, i);
            if c != 0.0 {
                let t = f64::from(i);
                let weight = if d < 0 { c * t } else { c };
                kahan_step(&mut theta, &mut error, weight * (-x * (t * t)).exp());
            }
        }
        kahan_step(&mut sum, &mut err, theta * (a * u + log_norm).exp());
        if j != 0 {
            kahan_step(&mut sum, &mut err, theta.conj() * (b * u.conj() + log_norm).exp());
        }
    }
    sum * h
}

/// Handle special values and distinguish undefined arguments from numerical failures.
fn evaluate(s: C64, d: i64) -> Option<C64> {
    if s == C64::ONE {
        Some(C64::INFINITY)
    } else if s == C64::INFINITY {
        Some(C64::ONE)
    } else if !s.is_finite() {
        Some(C64::NAN)
    } else if d.abs() as f64 * (1.0 + s.im.abs() / HEIGHT_SCALE).powi(3) > 1e12 {
        // Bound the O(sqrt(q / cos(phi)) / h) theta sum to about 10^8 character evaluations.
        None
    } else {
        Some(product(s, d)).filter(|z| !z.is_nan())
    }
}

/// Product of the Riemann zeta and the quadratic L-function.
fn product(s: C64, d: i64) -> C64 {
    // Order of the zero on the real axis (DLMF 25.10(i), 25.15(ii)).
    let order = if d > 0 && s.re <= 0.0 && s.re % 2.0 == 0.0 {
        1 + i32::from(s.re < 0.0)
    } else {
        i32::from(d < 0 && is_neg_int(s.re))
    };
    if order != 0 && s.is_real() {
        return C64::ZERO;
    }
    if s.re == 1.0 && s.im.is_subnormal() {
        // DLMF 25.2.4. Divide L by s-1 directly when the pole term alone can overflow.
        let value = quadratic_l(s, d);
        return value / (s - 1.0) + EGAMMA * value;
    }
    // Only the leading power of the height matters this close to a trivial zero.
    let (s, lift) = if order == 0 { (s, 0) } else { lift_height(s) };
    let zeta = if lift != 0 && s.re < 0.0 {
        zeta_reflection_scaled(s)
    } else {
        C64::from(riemann_zeta(Complex::from(s)))
    };
    if s.re >= 0.5 || s == C64::ZERO {
        return zeta * quadratic_l(s, d);
    }
    if zeta.is_finite() && d.abs() <= PERIOD_LIMIT && s.im.abs() >= 0.5 {
        // On overflow use the scaled reflection below so inf - inf cannot erase a sign.
        let product = zeta * quadratic_l(s, d);
        if product.is_finite() {
            return product;
        }
    }

    // DLMF 25.15.5 with Gauss sum sqrt(D). Reflect L near its trivial zeros to avoid cancellation.
    // The factor shared with zeta is 2 Gamma(1-s) / (2 pi)^(1-s).
    let (mut scale, phase) = reflection_scale_phase(s);
    let half = s * 0.5;
    let large = PI * s.im.abs() > -LN_EPSILON;
    if large {
        // The smaller exponential in sin or cos is negligible.
        scale = scale + (Dd::FRAC_PI_2 * s.im.abs() - Dd::LN_2);
    }
    let trig = |even: bool| {
        if large {
            let x = sinpi(half.re);
            let y = cospi(half.re);
            if even {
                c64(x, y * s.im.signum())
            } else {
                c64(y, -x * s.im.signum())
            }
        } else if even {
            half.sinpi()
        } else {
            half.cospi()
        }
    };
    // If zeta itself overflowed, reflect both factors with a shared exponent before multiplying.
    let zeta = if zeta.is_finite() {
        zeta
    } else {
        scale = scale + scale;
        let (sin, cos) = phase.sin_cos();
        c64(cos, sin) * trig(true) * C64::from(riemann_zeta(Complex::from(1.0 - s)))
    };
    let log_q = ln_dd(d.abs() as f64);
    let (sin, cos) = (phase - log_q * s.im).sin_cos();
    // At Re(s) <= -1024 each reflection scale exceeds 2^6000 even at zero height. Every nonzero
    // component overflows after undoing the lift, even if the logarithm itself overflowed.
    let (r, e) = if s.re <= -f64::from(f64::MAX_EXP) {
        (Dd::ZERO, i32::MAX)
    } else {
        split_exp(scale + log_q * (Dd::new(0.5) - s.re), -order * lift)
    };
    let factor = trig(d > 0) * (c64(cos, sin) * quadratic_l(1.0 - s, d) * r.hi.exp());
    if s.is_real() {
        // Keep the imaginary part zero even when zeta overflows.
        ldexp_f64(zeta.re * factor.re, e).into()
    } else {
        // The smaller component starts one power of the height later.
        let v = zeta * factor;
        let re = if order == 1 { e - lift } else { e };
        let im = if order == 2 { e - lift } else { e };
        c64(ldexp_f64(v.re, re), ldexp_f64(v.im, im))
    }
}
