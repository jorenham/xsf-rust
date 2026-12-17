use crate::exp1;
use crate::utils::mul_exp;
use crate::xsf::cephes::consts::MACHEP;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::{
    IGAM_MAXITER, IGAM_SERIES_MAXITER, IGAMC_CF_MIN_X, igam_asymptotic_regime, igam_fac,
    igam_series_capped, igamc_asymptotic_da, ln_igam_fac, ln_sub_psi, rgamma,
};

/// Derivative of [`gammainc(a, x)`](crate::gammainc) w.r.t. `a`
///
/// # Definition
///
/// $$
/// \frac{\partial P(a, x)}{\partial a}
/// = \frac{1}{\Gamma(a)} \int_0^x t^{a-1} e^{-t} \left(\ln t - \psi(a)\right) \dd t,
/// $$
///
/// where $a > 0$, $x \ge 0$, $P$ is the regularized lower incomplete gamma function [^DLMF], and
/// $\psi$ is the digamma function.
///
/// - Equals $-\partial Q(a, x) / \partial a$, with $Q$ the regularized upper incomplete gamma
///   function.
/// - At $x = 0$ and $x = \infty$ it is 0.
/// - Returns NaN if $a \le 0$, $a$ is infinite, $x < 0$, or either argument is NaN.
///
/// # See also
/// - [`gammainc`](crate::gammainc): regularized lower incomplete gamma function $P(a, x)$
/// - [`gammaincc`](crate::gammaincc): regularized upper incomplete gamma function $Q(a, x)$
/// - [`digamma`](crate::digamma): digamma function $\psi(x)$
/// - [`betainc_da`](crate::betainc_da): derivative of $\I_x(a, b)$ w.r.t. `a`
/// - [`betainc_db`](crate::betainc_db): derivative of $\I_x(a, b)$ w.r.t. `b`
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.2.E4>.
#[must_use]
pub fn gammainc_da(a: f64, x: f64) -> f64 {
    if !(a > 0.0 && a < f64::INFINITY && x >= 0.0) {
        f64::NAN
    } else if x == 0.0 || x == f64::INFINITY {
        -0.0
    } else if a < f64::MIN_POSITIVE {
        // Q(a, x) = a E_1(x) + O(a²) (DLMF 8.4.4). The O(a) correction is negligible here.
        -exp1(x)
    } else if igam_asymptotic_regime(a, x) || igam_series_capped(a, x) {
        -igamc_asymptotic_da(a, x)
    } else if x <= a || x <= IGAMC_CF_MIN_X {
        // For x <= a, ln x < ψ(a + 1), so all series terms are negative.
        mul_igam_fac(a, x, lower_series_da(a, x), a)
    } else {
        // For x > a, ln x > ψ(a), so both contributions to ∂Q/∂a are positive.
        -mul_igam_fac(a, x, upper_cf_da(a, x), 1.0)
    }
}

/// `igam_fac(a, x) m / d`, also where `igam_fac` is subnormal or zero
fn mul_igam_fac(a: f64, x: f64, m: f64, d: f64) -> f64 {
    let fac = igam_fac(a, x);
    if fac >= f64::MIN_POSITIVE {
        fac / d * m
    } else if a < 1.0 {
        // As in `igam_fac`, with `e^-x` split, but with `m / d` applied before the final product
        let h = (-x / 2.0).exp();
        x.powf(a) * h * (rgamma(a) * m / d) * h
    } else {
        mul_exp(m, ln_igam_fac(a, x) - d.ln())
    }
}

/// `ln x - ψ(y)` for positive arguments, including large `x ≈ y`
fn ln_x_sub_psi(x: f64, y: f64) -> f64 {
    let r = x / y;
    let ln_ratio = if (0.5 * y..=2.0 * y).contains(&x) {
        // `x - y` is exact here (Sterbenz)
        ((x - y) / y).ln_1p()
    } else if r.is_normal() {
        r.ln()
    } else {
        // where x / y over- or underflows
        x.ln() - y.ln()
    };
    ln_ratio + ln_sub_psi(y)
}

/// `∂P/∂a` in units of `igam_fac(a, x) / a` from the differentiated series (DLMF 8.11.4)
///
/// `sum_k x^k / ((a + 1) ... (a + k)) (ln x - ψ(a + k + 1))`
fn lower_series_da(a: f64, x: f64) -> f64 {
    let mut r = a + 1.0;
    let mut l = ln_x_sub_psi(x, r);
    let mut t = 1.0;
    let mut sum = Dd::new(l);
    for _ in 0..IGAM_SERIES_MAXITER {
        // ψ(z + 1) = ψ(z) + 1/z (DLMF 5.5.2)
        l -= r.recip();
        t *= x / r;
        r += 1.0;
        let term = t * l;
        sum = sum + term;
        // Estimate the tail with ratio x / r < 1.
        if term.abs() <= MACHEP * (1.0 - x / r) * sum.hi.abs() {
            break;
        }
    }
    sum.hi
}

/// `∂Q/∂a` in units of `igam_fac(a, x)` from the differentiated continued fraction (DLMF 8.9.2)
fn upper_cf_da(a: f64, x: f64) -> f64 {
    // Q = igam_fac / h with h = b_0 + a_1 / (b_1 + a_2 / (b_2 + ...)).
    //
    // Sum successive differences as in igamc_cf (Steed's algorithm). For convergent denominators
    // q_k, keep (u, du, dv) = (q_(k-1), q_(k-1)', q_k') / q_k.
    let gap = x - a;
    let b1 = gap + 3.0;
    let mut u = b1.recip();
    let (mut du, mut dv) = (0.0, -u);
    let mut delta = (a - 1.0) / b1;
    let mut delta_da = (1.0 + delta) / b1;
    let mut h = Dd::new(gap + 1.0) + delta;
    let mut h_da = Dd::new(-1.0) + delta_da;
    for n in 2..=IGAM_MAXITER {
        let k = f64::from(n);
        let a_k = k * (a - k);
        let b_k = gap + (2.0 * k + 1.0);
        // q_k / q_(k-1) and q_k' / q_(k-1)
        let w = b_k + a_k * u;
        let dw = b_k * dv - 1.0 + a_k * du + k * u;
        let ratio = -a_k * u / w;
        let ratio_da = -(k * u + a_k * du + ratio * dw) / w;
        delta_da = delta_da * ratio + delta * ratio_da;
        delta *= ratio;
        (u, du, dv) = (w.recip(), dv / w, dw / w);
        h = h + delta;
        h_da = h_da + delta_da;
        let tol = MACHEP * (1.0 - ratio.abs());
        if delta.abs() <= tol * h.hi.abs() && delta_da.abs() <= tol * h_da.hi.abs() {
            break;
        }
    }
    (ln_x_sub_psi(x, a) - h_da.hi / h.hi) / h.hi
}
