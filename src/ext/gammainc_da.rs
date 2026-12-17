use crate::exp1;
use crate::utils::mul_exp;
use crate::xsf::cephes::consts::MACHEP;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::{
    IGAM_MAXITER, IGAM_SERIES_MAXITER, IGAMC_CF_MIN_X, igam_asymptotic_regime, igam_fac,
    igam_series_capped, igamc_asymptotic_da, igamc_ln_fac, ln_sub_psi, rgamma,
};

/// Compute the derivative of [`gammainc(a, x)`](crate::gammainc) w.r.t. `a`
///
/// # Definition
///
/// $$
/// \frac{\partial P(a, x)}{\partial a}
/// = \frac{1}{\Gamma(a)} \int_0^x t^{a-1} e^{-t} \left(\ln t - \psi(a)\right) \dd t,
/// $$
///
/// where $a > 0$, $x \ge 0$, and $\psi$ is the digamma function.
///
/// - The derivative of [`gammaincc`](crate::gammaincc) w.r.t. `a` is its negative.
/// - At $x = 0$ and $x = \infty$ it is 0.
/// - Returns NaN if $a \le 0$, $a$ is infinite, $x < 0$, or either argument is NaN.
///
/// # See also
/// - [`gammainc`](crate::gammainc): regularized lower incomplete gamma function $P(a, x)$
/// - [`gammaincc`](crate::gammaincc): regularized upper incomplete gamma function $Q(a, x)$
/// - [`digamma`](crate::digamma): digamma function $\psi(x)$
#[must_use]
pub fn gammainc_da(a: f64, x: f64) -> f64 {
    if !(a > 0.0 && a < f64::INFINITY && x >= 0.0) {
        f64::NAN
    } else if x == 0.0 || x == f64::INFINITY {
        -0.0
    } else if a < f64::MIN_POSITIVE {
        // Q(a, x) = a Γ(0, x) + O(a²) with Γ(0, x) = E_1(x) (DLMF 8.4.4), where the remainder is
        // below rounding.
        -exp1(x)
    } else if igam_asymptotic_regime(a, x) || igam_series_capped(a, x) {
        -igamc_asymptotic_da(a, x)
    } else if x <= a || x <= IGAMC_CF_MIN_X {
        // All series terms are negative for x <= a, since then ln x < ψ(a + 1).
        //
        // Both parts of the continued fraction form are positive for x > a, since ln x > ψ(a).
        mul_igam_fac(a, x, lower_series_da(a, x), a)
    } else {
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
        mul_exp(m, igamc_ln_fac(a, x) - d.ln())
    }
}

/// `ln(x / y)` for `x, y > 0`
fn ln_ratio(x: f64, y: f64) -> f64 {
    let r = x / y;
    if (0.5 * y..=2.0 * y).contains(&x) {
        // `x - y` is exact here (Sterbenz)
        ((x - y) / y).ln_1p()
    } else if r.is_normal() {
        r.ln()
    } else {
        // where x / y over- or underflows
        x.ln() - y.ln()
    }
}

/// `∂igam(a, x)/∂a / (igam_fac(a, x) / a)` for `x <= max(a, IGAMC_CF_MIN_X)`
///
/// The power series of DLMF 8.11.4 differentiated term by term:
///
/// `sum_k x^k / ((a + 1) ... (a + k)) (ln x - ψ(a + k + 1))`
fn lower_series_da(a: f64, x: f64) -> f64 {
    let mut r = a + 1.0;
    // ln x - ψ(a + k + 1), all negative for x <= a
    let mut l = ln_ratio(x, r) + ln_sub_psi(r);
    let mut t = 1.0;
    let mut sum = Dd::new(l);
    for _ in 0..IGAM_SERIES_MAXITER {
        // ψ(z + 1) = ψ(z) + 1/z (DLMF 5.5.2)
        l -= r.recip();
        t *= x / r;
        r += 1.0;
        let term = t * l;
        sum = sum + term;
        // The term ratio approaches x / r from above.
        let q = x / r;
        if q < 1.0 && term.abs() <= MACHEP * (1.0 - q) * sum.hi.abs() {
            break;
        }
    }
    sum.hi
}

/// `∂igamc(a, x)/∂a / igam_fac(a, x)` for `x > a`
///
/// Uses the continued fraction `f(a, x)` of DLMF 8.9.2, with `igamc = igam_fac f`, and its
/// derivative w.r.t. `a`.
fn upper_cf_da(a: f64, x: f64) -> f64 {
    // `f = 1 / h` with `h = b_0 + a_1 / (b_1 + a_2 / (b_2 + ...))`, where `a_k = k (a - k)` and
    // `b_k = x - a + 2k + 1`.
    //
    // Steed's algorithm sums `h` and `∂h/∂a` as in `igamc_cf`. The state is `u = q_(k-1) / q_k`,
    // `du = q_(k-1)' / q_k` and `dv = q_k' / q_k`, where `q_k` are the convergent denominators and
    // `'` is `∂/∂a`.
    let gap = x - a;
    let b1 = gap + 3.0;
    let (mut u, mut du, mut dv) = (b1.recip(), 0.0, -b1.recip());
    let mut dh = (a - 1.0) / b1;
    let mut ddh = (1.0 + dh) / b1;
    let mut h = Dd::new(gap + 1.0) + dh;
    let mut h_da = Dd::new(-1.0) + ddh;
    for n in 2..=IGAM_MAXITER {
        let k = f64::from(n);
        let a_k = k * (a - k);
        let b_k = gap + (2.0 * k + 1.0);
        // q_k / q_(k-1) and q_k' / q_(k-1)
        let w = b_k + a_k * u;
        let dw = b_k * dv - 1.0 + a_k * du + k * u;
        let ratio = -a_k * u / w;
        let ratio_da = -(k * u + a_k * du + ratio * dw) / w;
        ddh = ddh * ratio + dh * ratio_da;
        dh *= ratio;
        (u, du, dv) = (w.recip(), dv / w, dw / w);
        h = h + dh;
        h_da = h_da + ddh;
        let tol = MACHEP * (1.0 - ratio.abs());
        if dh.abs() <= tol * h.hi.abs() && ddh.abs() <= tol * h_da.hi.abs() {
            break;
        }
    }
    let (h, h_da) = (h.hi, h_da.hi);
    // f (ln x - ψ(a)) + f' with f' = -h' / h²
    (ln_ratio(x, a) + ln_sub_psi(a) - h_da / h) / h
}
