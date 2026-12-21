use num_complex::Complex;

use crate::consts::EGAMMA;
use crate::ext::{ln_dd, split_exp};
use crate::utils::is_neg_int;
use crate::xsf::c64::{C64, ViaC64, c64};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, ldexp_f64};
use crate::xsf::{lift_height, reflection_scale_phase, zeta_reflection_scaled};
use crate::{dirichlet_l, riemann_zeta};

/// Argument type for [`dedekind_zeta`].
pub trait DedekindZetaArg: crate::sealed::Sealed {
    fn dedekind_zeta(self, d: i32) -> Self;
}

impl DedekindZetaArg for f64 {
    fn dedekind_zeta(self, d: i32) -> Self {
        evaluate(self.into(), d).re
    }
}

impl DedekindZetaArg for Complex<f64> {
    fn dedekind_zeta(self, d: i32) -> Self {
        self.via(|s| evaluate(s, d))
    }
}

/// Dedekind zeta function $\zeta_K(s)$ of a quadratic field for real or complex $s$
///
/// # Definition
///
/// $$ \zeta_K(s) = \zeta(s) L(s, \chi_D), \qquad K = \mathbb{Q}(\sqrt{D}), $$
///
/// where `d` is the fundamental discriminant $D$ of $K$ and $\chi_D(n)$ is the Kronecker symbol
/// $(D/n)$, a primitive Dirichlet character modulo $\abs{D}$ [^DLMF].
///
/// - At the simple pole $s = 1$ the result is $+\infty$. At $+\infty$ the result is $1$.
/// - NaN and other nonfinite arguments give NaN.
/// - For $D > 0$ there is a simple zero at zero and a double zero at each negative even integer.
/// - For $D < 0$ each negative integer is a simple zero and $\zeta_K(0) = -L(0,\chi_D)/2$.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/25.15>
/// and <https://dlmf.nist.gov/25.10.i>.
///
/// # Types
/// - `T`: [`f64`] or [`Complex<f64>`].
///
/// # Panics
///
/// Panics if `d` is not a quadratic field discriminant. Either $D \ne 1$ is squarefree with $D
/// \equiv 1 \pmod 4$, or $D = 4m$ with $m$ squarefree and $m \equiv 2, 3 \pmod 4$.
///
/// # See also
/// - [`riemann_zeta`]: Riemann zeta function $\zeta(s)$
/// - [`dirichlet_l`]: Dirichlet $L$-function $L(s, \chi)$
#[must_use]
pub fn dedekind_zeta<T: DedekindZetaArg>(s: T, d: i32) -> T {
    assert!(is_fundamental(d), "d must be the discriminant of a quadratic field");
    s.dedekind_zeta(d)
}

/// Discriminants of quadratic fields exclude the trivial character of conductor 1.
fn is_fundamental(d: i32) -> bool {
    let m = if d != 1 && d.rem_euclid(4) == 1 {
        d
    } else if matches!(d.rem_euclid(16), 8 | 12) {
        d / 4
    } else {
        return false;
    };
    let n = m.unsigned_abs();
    (3..=n.isqrt()).step_by(2).all(|p| !n.is_multiple_of(p * p))
}

/// Kronecker symbol (D/n) for a quadratic discriminant and 0 <= n < |D|.
fn kronecker(d: i32, n: i32) -> f64 {
    // For odd D, reciprocity gives (n/|D|). Otherwise only odd n contribute.
    let (mut a, mut b) = if d % 2 != 0 {
        (n, d.abs())
    } else if n % 2 == 0 {
        return 0.0;
    } else {
        (d.rem_euclid(n), n)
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

/// Product of the Riemann zeta and the quadratic L-function.
fn evaluate(s: C64, d: i32) -> C64 {
    if s == C64::ONE {
        return C64::INFINITY;
    }
    if !s.is_finite() {
        return if s == C64::INFINITY {
            C64::ONE
        } else {
            C64::NAN
        };
    }
    // Order of the zero on the real axis (DLMF 25.10(i), 25.15(ii)).
    let order = if d > 0 && s.re <= 0.0 && s.re % 2.0 == 0.0 {
        1 + i32::from(s.re < 0.0)
    } else {
        i32::from(d < 0 && is_neg_int(s.re))
    };
    if order != 0 && s.is_real() {
        return C64::ZERO;
    }
    let chi: Vec<_> = (0..d.abs()).map(|n| kronecker(d, n)).collect();
    let l = |z: C64| C64::from(dirichlet_l(Complex::from(z), &chi));
    if s.re == 1.0 && s.im.is_subnormal() {
        // DLMF 25.2.4. Divide L by s-1 directly when the pole term alone can overflow.
        let value = l(s);
        return value / (s - 1.0) + EGAMMA * value;
    }
    // Only the leading power of the height matters this close to a trivial zero.
    let (s, lift) = if order == 0 { (s, 0) } else { lift_height(s) };
    let zeta = if lift != 0 && s.re < 0.0 {
        zeta_reflection_scaled(s)
    } else {
        C64::from(riemann_zeta(Complex::from(s)))
    };
    if s.re >= 0.5 || s.im.abs() >= 0.5 || s == C64::ZERO {
        return zeta * l(s);
    }

    // DLMF 25.15.5 with Gauss sum sqrt(D). Reflect L near its trivial zeros to avoid cancellation.
    // The factor shared with zeta is 2 Gamma(1-s) / (2 pi)^(1-s).
    let half = s * 0.5;
    let trig = if d > 0 { half.sinpi() } else { half.cospi() };
    let (scale, phase) = reflection_scale_phase(s);
    let log_q = ln_dd(f64::from(d.abs()));
    let (sin, cos) = (phase - log_q * s.im).sin_cos();
    let (r, e) = split_exp(scale + log_q * (Dd::new(0.5) - s.re), -order * lift);
    let factor = trig * (c64(cos, sin) * l(1.0 - s) * r.hi.exp());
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
