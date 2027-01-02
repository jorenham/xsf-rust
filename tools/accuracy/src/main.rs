//! Evaluates xsf-rust or Rust std functions for the accuracy table and the test tables (see
//! `accuracy.py` and `tools/tables/generate.py`).
//!
//! Usage: `xsf-accuracy {xsf|std} [time [N]] < INPUT > OUTPUT`
//!
//! Each input line is `<function> <arg>...`; each output line is the f64 result (or the real
//! and imaginary parts of a complex result), printed in the shortest form that round-trips. The
//! function names are those of `specs.py`, and must match the C++ harness `harness.cpp`. With
//! `time`, it reads all lines, and prints only the seconds that the calls took.
//! It resolves the function names before starting the timer.
//! The timed loop runs over the resolved calls `N` times (a positive integer, default 1).
//! `N` is written in decimal digits with an optional leading `+`.

use std::hint::black_box;
use std::io::{self, BufRead, BufWriter, Write};
use std::num::NonZeroUsize;
use std::time::Instant;

use num_complex::Complex;

/// The number of orders of `riccati_j` and `riccati_y`; must match `harness.cpp`
const RICCATI_N: usize = 101;

/// The last mode of `prolate_segv_seq` and `oblate_segv_seq`; must match `harness.cpp`
const SEGV_N: u64 = 20;

/// The number of orders for the Bessel and Hankel sequence domains in `specs.py`
const BESSEL_SEQ_N: usize = 100;

/// The entry at degree `n` and order `m` in `all(n, |m|)`.
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn nm<T: Copy>(all: impl FnOnce(usize, usize) -> xsf::LegendreTable<T>, n: f64, m: f64) -> T {
    let (n, m) = (n as usize, m as isize);
    all(n, m.unsigned_abs())[(n, m)]
}

/// The number of zeros or numbers of the functions with a const `N`; must match `harness.cpp`
const ZEROS_N: usize = 500;

/// Element `k` (from 1) of `zeros`
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn kth<T: Copy>(zeros: &[T], k: f64) -> T {
    zeros[k as usize - 1]
}

/// Component `i` (`x`, `n`, `m`, or `p` as 0 or 1) of zero `k` (from 1) of
/// `bessel_j_jprime_zeros::<N>()`, for `N` in `100, 200, ..., 1200`
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn jnjnp(nt: f64, k: f64, i: usize) -> f64 {
    macro_rules! by_nt {
        ($($n:literal)*) => {
            match nt as usize {
                $($n => {
                    let (x, n, m, p) = xsf::bessel_j_jprime_zeros::<$n>();
                    let j = k as usize - 1;
                    // J_0' = -J_1, so their shared zeros come in either order (by rounding); as
                    // in the reference, the zero of J_1 is first
                    let tie = |a: usize, b: usize| {
                        b < $n && (n[a], p[a], n[b], p[b]) == (0, true, 1, false) && m[a] == m[b]
                    };
                    let (mut nj, mut pj) = (n[j], p[j]);
                    if tie(j, j + 1) {
                        (nj, pj) = (1, false);
                    } else if j > 0 && tie(j - 1, j) {
                        (nj, pj) = (0, true);
                    }
                    [x[j], nj.into(), m[j].into(), u8::from(pj).into()][i]
                },)*
                _ => panic!("unsupported N = {nt}"),
            }
        };
    }
    by_nt!(100 200 300 400 500 600 700 800 900 1000 1100 1200)
}

/// The result of `f(args)`: a real number, or the real and imaginary parts of a complex one
///
/// Real results have a zero imaginary part. On x86-64 Linux, rustc returns both parts in registers.
type Value = Complex<f64>;
// Real calls leave the imaginary part zero, so reserve a nonzero part for `None`.
const UNSUPPORTED: Value = Value::new(f64::NAN, 1.0);
type Eval = fn(&str, &[f64]) -> Option<Call>;
type Invoke = fn(&[f64], usize) -> Value;

struct Call {
    eval: Invoke,
    index: usize,
    cplx: bool,
}

impl Call {
    fn run(&self, args: &[f64]) -> Value {
        (self.eval)(args, self.index)
    }
}

fn real(y: f64) -> Value {
    Value::from(y)
}

fn complex(z: Complex<f64>) -> Value {
    z
}

// Keep the full batch live in timing mode, which consumes only the projected lane.
macro_rules! batch_lane {
    ($eval:path, $slice:expr, $j:expr, $xs:expr, $($param:expr),+) => {{
        let j = $j as usize;
        if $slice != 0.0 {
            black_box($eval($($param,)+ $xs))[j]
        } else {
            match $xs.len() {
                3 => black_box($eval($($param,)+ <[f64; 3]>::try_from($xs).unwrap()))[j],
                4 => black_box($eval($($param,)+ <[f64; 4]>::try_from($xs).unwrap()))[j],
                5 => black_box($eval($($param,)+ <[f64; 5]>::try_from($xs).unwrap()))[j],
                128 => black_box($eval($($param,)+ <[f64; 128]>::try_from($xs).unwrap()))[j],
                _ => unreachable!("unsupported batch length"),
            }
        }
    }};
}

macro_rules! theta {
    ($f:ident, $j:expr, $z:expr, $q:expr) => {
        match $j as i32 {
            1 => xsf::$f::<1, _>($z, $q),
            2 => xsf::$f::<2, _>($z, $q),
            3 => xsf::$f::<3, _>($z, $q),
            4 => xsf::$f::<4, _>($z, $q),
            _ => unreachable!("Jacobi theta index must be in 1..=4"),
        }
    };
}

macro_rules! tracy_widom {
    ($f:ident, $beta:expr, $x:expr) => {
        match $beta as i32 {
            1 => xsf::$f::<1>($x),
            2 => xsf::$f::<2>($x),
            4 => xsf::$f::<4>($x),
            _ => unreachable!("beta must be 1, 2, or 4"),
        }
    };
}

// Match the name and argument shape now, then unpack the same arguments at the call site.
// The fallback handles additional resolution, such as parsing a suffix.
macro_rules! resolve {
    ($result:ident; match $input:tt {
        $(($name:pat, $args:pat) $(if $guard:expr)? => $body:expr,)*
        _ => $fallback:expr,
    }) => {
        #[allow(unused_variables)]
        match $input {
            $(($name, $args) $(if $guard)? => Some(Call {
                eval: |args, _| {
                    #[allow(irrefutable_let_patterns)]
                    let $args = args else { unreachable!() };
                    $result($body)
                },
                index: 0,
                cplx: resolve!(@cplx $result),
            }),)*
            _ => $fallback,
        }
    };
    (@cplx real) => { false };
    (@cplx complex) => { true };
}

#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn eval_bessel_seq<const N: usize>(f: &str, a: &[f64]) -> Option<Call> {
    resolve!(real; match (f, a) {
        ("bessel_j_seq", &[v, x, i]) => black_box(xsf::bessel_j_seq::<N, _>(v, x))[i as usize],
        ("bessel_je_seq", &[v, x, i]) => black_box(xsf::bessel_je_seq::<N, _>(v, x))[i as usize],
        ("bessel_y_seq", &[v, x, i]) => black_box(xsf::bessel_y_seq::<N, _>(v, x))[i as usize],
        ("bessel_ye_seq", &[v, x, i]) => black_box(xsf::bessel_ye_seq::<N, _>(v, x))[i as usize],
        ("bessel_i_seq", &[v, x, i]) => black_box(xsf::bessel_i_seq::<N, _>(v, x))[i as usize],
        ("bessel_ie_seq", &[v, x, i]) => black_box(xsf::bessel_ie_seq::<N, _>(v, x))[i as usize],
        ("bessel_k_seq", &[v, x, i]) => black_box(xsf::bessel_k_seq::<N, _>(v, x))[i as usize],
        ("bessel_ke_seq", &[v, x, i]) => black_box(xsf::bessel_ke_seq::<N, _>(v, x))[i as usize],
        _ => {
            resolve!(complex; match (f, a) {
                ("bessel_j_seq", &[v, x, y, i]) => black_box(xsf::bessel_j_seq::<N, _>(v, Complex::new(x, y)))[i as usize],
                ("bessel_je_seq", &[v, x, y, i]) => black_box(xsf::bessel_je_seq::<N, _>(v, Complex::new(x, y)))[i as usize],
                ("bessel_y_seq", &[v, x, y, i]) => black_box(xsf::bessel_y_seq::<N, _>(v, Complex::new(x, y)))[i as usize],
                ("bessel_ye_seq", &[v, x, y, i]) => black_box(xsf::bessel_ye_seq::<N, _>(v, Complex::new(x, y)))[i as usize],
                ("bessel_i_seq", &[v, x, y, i]) => black_box(xsf::bessel_i_seq::<N, _>(v, Complex::new(x, y)))[i as usize],
                ("bessel_ie_seq", &[v, x, y, i]) => black_box(xsf::bessel_ie_seq::<N, _>(v, Complex::new(x, y)))[i as usize],
                ("bessel_k_seq", &[v, x, y, i]) => black_box(xsf::bessel_k_seq::<N, _>(v, Complex::new(x, y)))[i as usize],
                ("bessel_ke_seq", &[v, x, y, i]) => black_box(xsf::bessel_ke_seq::<N, _>(v, Complex::new(x, y)))[i as usize],
                ("hankel_1_seq", &[v, x, y, i]) => black_box(xsf::hankel_1_seq::<N, _>(v, Complex::new(x, y)))[i as usize],
                ("hankel_1e_seq", &[v, x, y, i]) => black_box(xsf::hankel_1e_seq::<N, _>(v, Complex::new(x, y)))[i as usize],
                ("hankel_2_seq", &[v, x, y, i]) => black_box(xsf::hankel_2_seq::<N, _>(v, Complex::new(x, y)))[i as usize],
                ("hankel_2e_seq", &[v, x, y, i]) => black_box(xsf::hankel_2e_seq::<N, _>(v, Complex::new(x, y)))[i as usize],
                ("hankel_1_seq", &[v, x, i]) => black_box(xsf::hankel_1_seq::<N, _>(v, x))[i as usize],
                ("hankel_1e_seq", &[v, x, i]) => black_box(xsf::hankel_1e_seq::<N, _>(v, x))[i as usize],
                ("hankel_2_seq", &[v, x, i]) => black_box(xsf::hankel_2_seq::<N, _>(v, x))[i as usize],
                ("hankel_2e_seq", &[v, x, i]) => black_box(xsf::hankel_2e_seq::<N, _>(v, x))[i as usize],
                _ => None,
            })
        },
    })
}

fn resolve_bessel_seq(f: &str, a: &[f64]) -> Option<Call> {
    match f.rsplit_once('.') {
        Some((f, "1")) => eval_bessel_seq::<1>(f, a),
        Some((f, "8")) => eval_bessel_seq::<8>(f, a),
        _ => eval_bessel_seq::<BESSEL_SEQ_N>(f, a),
    }
}

#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn eval_xsf(f: &str, a: &[f64]) -> Option<Call> {
    resolve!(real; match (f, a) {
        // gamma and related
        ("gamma", &[x]) => xsf::gamma(x),
        ("gammaln", &[x]) => xsf::gammaln(x),
        ("barnes_g", &[x]) => xsf::barnes_g(x),
        ("log_barnes_g", &[x]) => xsf::log_barnes_g(x),
        ("rgamma", &[x]) => xsf::rgamma(x),
        ("digamma", &[x]) => xsf::digamma(x),
        ("ln_sub_digamma", &[x]) => xsf::ln_sub_digamma(x),
        ("digammainv", &[y]) => xsf::digammainv(y),
        ("trigamma", &[x]) => xsf::trigamma(x),
        ("beta", &[a, b]) => xsf::beta(a, b),
        ("betaln", &[a, b]) => xsf::betaln(a, b),
        ("multibetaln", alpha) => xsf::multibetaln(alpha),
        ("binom", &[n, k]) => xsf::binom(n, k),
        ("binomln", &[n, k]) => xsf::binomln(n, k),
        ("pow_rising_ln", &[x, d]) => xsf::pow_rising_ln(x, d),
        ("pow_falling_ln", &[x, m]) => xsf::pow_falling_ln(x, m),
        ("pow_rising", &[a, m]) => xsf::pow_rising(a, m),
        ("lanczos_sum_expg_scaled", &[x]) => xsf::lanczos_sum_expg_scaled(x),
        // error function and normal distribution
        ("erf", &[x]) => xsf::erf(x),
        ("erfdiff", &[a, b]) => xsf::erfdiff(a, b),
        ("erfdiff_ln", &[a, b]) => xsf::erfdiff_ln(a, b),
        ("erfc", &[x]) => xsf::erfc(x),
        ("erfcx", &[x]) => xsf::erfcx(x),
        ("erfinv", &[y]) => xsf::erfinv(y),
        ("erfcinv", &[y]) => xsf::erfcinv(y),
        ("ndtr", &[x]) => xsf::ndtr(x),
        ("ndtri", &[p]) => xsf::ndtri(p),
        ("log_ndtr", &[x]) => xsf::log_ndtr(x),
        // elementary functions
        ("expm1", &[x]) => xsf::expm1(x),
        ("log1p", &[x]) => xsf::log1p(x),
        ("cbrt", &[x]) => xsf::cbrt(x),
        ("exp2", &[x]) => xsf::exp2(x),
        ("exp10", &[x]) => xsf::exp10(x),
        ("sinpi", &[x]) => xsf::sinpi(x),
        ("cospi", &[x]) => xsf::cospi(x),
        ("cosine_cdf", &[x]) => xsf::cosine_cdf(x),
        ("cosine_invcdf", &[p]) => xsf::cosine_invcdf(p),
        // Bessel and Struve functions
        ("bessel_j0", &[x]) => xsf::bessel_j0(x),
        ("bessel_j1", &[x]) => xsf::bessel_j1(x),
        ("bessel_y0", &[x]) => xsf::bessel_y0(x),
        ("bessel_y1", &[x]) => xsf::bessel_y1(x),
        ("bessel_i0", &[x]) => xsf::bessel_i0(x),
        ("bessel_i1", &[x]) => xsf::bessel_i1(x),
        ("bessel_k0", &[x]) => xsf::bessel_k0(x),
        ("bessel_k1", &[x]) => xsf::bessel_k1(x),
        ("bessel_j", &[v, x]) => xsf::bessel_j(v, x),
        ("bessel_y", &[v, x]) => xsf::bessel_y(v, x),
        ("bessel_i", &[v, x]) => xsf::bessel_i(v, x),
        ("bessel_k", &[v, x]) => xsf::bessel_k(v, x),
        ("struve_h", &[v, x]) => xsf::struve_h(v, x),
        ("struve_l", &[v, x]) => xsf::struve_l(v, x),
        ("anger_j", &[v, x]) => xsf::anger_j(v, x),
        ("weber_e", &[v, x]) => xsf::weber_e(v, x),
        ("lommel_s1", &[mu, nu, x]) => xsf::lommel_s1(mu, nu, x).unwrap_or(f64::NAN),
        ("lommel_s2", &[mu, nu, x]) => xsf::lommel_s2(mu, nu, x).unwrap_or(f64::NAN),
        ("lommel_u", &[n, w, z]) => xsf::lommel_u(n as i32, w, z).unwrap_or(f64::NAN),
        ("lommel_v", &[n, w, z]) => xsf::lommel_v(n as i32, w, z).unwrap_or(f64::NAN),
        // Fermi-Dirac and Bose-Einstein integrals
        ("fermi_dirac_integral", &[j, x]) => xsf::fermi_dirac_integral(j, x),
        ("bose_einstein_integral", &[j, x]) => xsf::bose_einstein_integral(j, x),
        // zeta functions
        ("zeta", &[x, q]) => xsf::zeta(x, q),
        ("riemann_zeta", &[x]) => xsf::riemann_zeta(x),
        ("zetac", &[x]) => xsf::zetac(x),
        ("riemann_r", &[x]) => xsf::riemann_r(x),
        ("riemann_siegel_theta", &[t]) => xsf::riemann_siegel_theta(t),
        ("riemann_siegel_z", &[t]) => xsf::riemann_siegel_z(t).unwrap_or(f64::NAN),
        ("dirichlet_eta", &[s]) => xsf::dirichlet_eta(s),
        ("dirichlet_beta", &[s]) => xsf::dirichlet_beta(s),
        ("dirichlet_l", &[s, 3.0]) => xsf::dirichlet_l(s, &[0.0, 1.0, -1.0]),
        ("dedekind_zeta", &[s, d]) => xsf::dedekind_zeta(s, d as i32).unwrap_or(f64::NAN),
        ("epstein_zeta", &[s, a, b, c]) => xsf::epstein_zeta(s, a, b, c),
        ("lerch_phi", &[z, s, a]) => xsf::lerch_phi(z, s, a),
        // exponential integrals
        ("expi", &[x]) => xsf::expi(x),
        ("logint", &[x]) => xsf::logint(x),
        ("offset_logint", &[x]) => xsf::offset_logint(x),
        // NaN for n < 0, like in xsf
        ("expn", &[n, _]) if n < 0.0 => f64::NAN,
        ("expn", &[n, x]) => xsf::expn(n as u32, x),
        ("expn_real", &[nu, x]) => xsf::expn(nu, x),
        // incomplete gamma and beta functions
        ("gammainc", &[a, x]) => xsf::gammainc(a, x),
        ("gammaincc", &[a, x]) => xsf::gammaincc(a, x),
        ("gammainc_da", &[a, x]) => xsf::gammainc_da(a, x),
        ("log_gammainc", &[a, x]) => xsf::log_gammainc(a, x),
        ("log_gammaincc", &[a, x]) => xsf::log_gammaincc(a, x),
        ("betainc", &[a, b, x]) => xsf::betainc(a, b, x),
        ("betainc_da", &[a, b, x]) => xsf::betainc_da(a, b, x).unwrap_or(f64::NAN),
        ("betainc_db", &[a, b, x]) => xsf::betainc_db(a, b, x).unwrap_or(f64::NAN),
        ("betaincc", &[a, b, x]) => xsf::betaincc(a, b, x),
        ("log_betainc", &[a, b, x]) => xsf::log_betainc(a, b, x),
        ("log_betaincc", &[a, b, x]) => xsf::log_betaincc(a, b, x),
        ("fdtr", &[a, b, x]) => xsf::fdtr(a, b, x),
        ("fdtrc", &[a, b, x]) => xsf::fdtrc(a, b, x),
        // elliptic integrals
        ("jacobi_theta", &[j, z, q]) => theta!(jacobi_theta, j, z, q),
        ("jacobi_theta_ln", &[j, z, q]) => theta!(jacobi_theta_ln, j, z, q),
        ("ellipk", &[m]) => xsf::ellipk(m),
        ("ellipe", &[m]) => xsf::ellipe(m),
        ("ellipkinc", &[phi, m]) => xsf::ellipkinc(phi, m),
        ("ellipeinc", &[phi, m]) => xsf::ellipeinc(phi, m),
        // other
        ("lambertw", &[x]) => xsf::lambertw(Complex::new(x, 0.0), 0, 1e-8).re,
        ("lambertw_bp", &[delta, k]) => xsf::lambertw_bp(delta, k as isize),
        ("polylog", &[s, x]) => xsf::polylog(s, x),
        ("spence", &[x]) => xsf::spence(x),
        ("spence_real_axis", &[x]) => {
            if x < 0.0 {
                f64::NAN
            } else {
                xsf::spence(Complex::new(x, 0.0)).re
            }
        },
        ("round", &[x]) => xsf::round(x),
        ("wrightomega", &[x]) => xsf::wrightomega(x),
        ("stirling1", &[n, k]) => xsf::stirling1::<f64>(n as u32, k as u32),
        ("stirling2", &[n, k]) => xsf::stirling2::<f64>(n as u32, k as u32),
        _ => eval_xsf_integer(f, a).or_else(|| eval_xsf_2(f, a)),
    })
}

/// Integer functions, in `u64`; NaN for `None`
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::cast_sign_loss
)]
fn eval_xsf_integer(f: &str, a: &[f64]) -> Option<Call> {
    fn checked(y: Option<u64>) -> f64 {
        y.map_or(f64::NAN, |y| y as f64)
    }
    resolve!(real; match (f, a) {
        ("comb", &[n, k]) => xsf::comb(n as u64, k as u64) as f64,
        ("comb_rep", &[n, k]) => xsf::comb_rep(n as u64, k as u64) as f64,
        ("partition", &[n]) => xsf::partition(n as u64) as f64,
        ("bell", &[n]) => xsf::bell(n as u64) as f64,
        ("busy_beaver", &[n]) => xsf::busy_beaver(n as u32) as f64,
        ("catalan", &[n]) => xsf::catalan(n as u64) as f64,
        ("fibonacci", &[n]) => xsf::fibonacci(n as u64) as f64,
        ("lucas", &[n]) => xsf::lucas(n as u64) as f64,
        ("factorial", &[n]) => xsf::factorial(n as u64) as f64,
        ("factorial_checked", &[n]) => checked(xsf::factorial_checked(n as u64)),
        ("hyperfactorial", &[n]) => xsf::hyperfactorial(n as u64) as f64,
        ("multifactorial", &[n, k]) => xsf::multifactorial(n as u64, k as u64) as f64,
        ("multifactorial_checked", &[n, k]) => {
            checked(xsf::multifactorial_checked(n as u64, k as u64))
        },
        ("superfactorial", &[n]) => xsf::superfactorial(n as u64) as f64,
        _ => None,
    })
}

/// Break the conversion's false dependency on the previous call's return register.
#[allow(clippy::cast_possible_truncation)]
fn f32_arg(x: f64) -> f32 {
    black_box(x as f32)
}

#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::too_many_lines
)]
fn eval_xsf_2(f: &str, a: &[f64]) -> Option<Call> {
    resolve!(real; match (f, a) {
        // gamma and related
        ("loggamma", &[x]) => xsf::loggamma(x),
        ("gammasgn", &[x]) => xsf::gammasgn(x),
        ("lgam1p", &[x]) => xsf::lgam1p(x),
        ("polygamma", &[n, x]) => xsf::polygamma(n as u32, x),
        ("multigammaln", &[a, d]) => xsf::multigammaln(a, d as u32),
        ("pow_falling", &[x, m]) => xsf::pow_falling(x, m),
        ("perm", &[n, k]) => xsf::perm(n, k as u32),
        // error function and normal distribution
        ("erfi", &[x]) => xsf::erfi(x),
        ("dawsn", &[x]) => xsf::dawsn(x),
        ("voigt_profile", &[x, s, g]) => xsf::voigt_profile(x, s, g),
        ("ndtri_exp", &[y]) => xsf::ndtri_exp(y),
        ("owens_t", &[h, a]) => xsf::owens_t(h, a),
        ("bivariate_t_cdf", &[h, k, r, nu]) => xsf::bivariate_t_cdf(h, k, r, nu),
        ("trivariate_t_cdf", &[h, k, l, a, b, c, nu]) => xsf::trivariate_t_cdf(h, k, l, a, b, c, nu),
        ("bivariate_normal_cdf", &[h, k, r]) => xsf::bivariate_normal_cdf(h, k, r),
        ("trivariate_normal_cdf", &[h1, h2, h3, r12, r13, r23]) => {
            xsf::trivariate_normal_cdf(h1, h2, h3, r12, r13, r23, 1e-14)
        },
        (f, &[n, h, rho, ref df @ ..])
            if matches!((f, df), ("multivariate_normal_cdf", []) | ("multivariate_t_cdf", [_])) => {
            let n = n as usize;
            let mut cov = vec![rho; n * n];
            for entry in cov.iter_mut().step_by(n + 1) {
                *entry = 1.0;
            }
            let (lower, upper) = (vec![f64::NEG_INFINITY; n], vec![h; n]);
            match df.first() {
                Some(&df) => xsf::multivariate_t_cdf(&lower, &upper, &cov, df),
                None => xsf::multivariate_normal_cdf(&lower, &upper, &cov),
            }
        },
        ("multivariate_t_cdf_ar1", &[n, h, rho, df]) => {
            let n = n as usize;
            let lag: Vec<_> = std::iter::successors(Some(1.0), |x| Some(x * rho)).take(n).collect();
            let cov: Vec<_> = (0..n * n).map(|k| lag[(k / n).abs_diff(k % n)]).collect();
            let (mut lower, mut upper) = (vec![h - 1.0; n], vec![h + 1.0; n]);
            (lower[0], upper[0]) = (f64::NEG_INFINITY, h);
            (lower[n - 1], upper[n - 1]) = (-h, f64::INFINITY);
            xsf::multivariate_t_cdf(&lower, &upper, &cov, df)
        },
        ("levy_stable_pdf", &[x, a, b]) => xsf::levy_stable_pdf(x, a, b).unwrap_or(f64::NAN),
        ("levy_stable_cdf", &[x, a, b]) => xsf::levy_stable_cdf(x, a, b).unwrap_or(f64::NAN),
        ("levy_stable_sf", &[x, a, b]) => xsf::levy_stable_sf(x, a, b).unwrap_or(f64::NAN),
        ("studentized_range_cdf", &[q, k, df]) => {
            xsf::studentized_range_cdf(q, k, df).unwrap_or(f64::NAN)
        },
        ("studentized_range_sf", &[q, k, df]) => {
            xsf::studentized_range_sf(q, k, df).unwrap_or(f64::NAN)
        },
        ("studentized_range_icdf", &[p, k, df]) => {
            xsf::studentized_range_icdf(p, k, df).unwrap_or(f64::NAN)
        },
        ("studentized_range_isf", &[p, k, df]) => {
            xsf::studentized_range_isf(p, k, df).unwrap_or(f64::NAN)
        },
        ("nrdtrimn", &[p, s, x]) => xsf::nrdtrimn(p, s, x),
        ("nrdtrisd", &[m, p, x]) => xsf::nrdtrisd(m, p, x),
        // elementary functions
        ("cosm1", &[x]) => xsf::cosm1(x),
        ("powm1", &[x, y]) => xsf::powm1(x, y),
        ("sindg", &[x]) => xsf::sindg(x),
        ("cosdg", &[x]) => xsf::cosdg(x),
        ("tandg", &[x]) => xsf::tandg(x),
        ("cotdg", &[x]) => xsf::cotdg(x),
        ("radian", &[d, m, s]) => xsf::radian(d, m, s),
        ("sinc", &[x]) => xsf::sinc(x),
        ("clausen", &[n, x]) => xsf::clausen(n as u32, x),
        ("diric", &[n, x]) => xsf::diric(n as u32, x),
        ("agm", &[a, b]) => xsf::agm(a, b),
        // exponential and logarithmic functions
        ("expit", &[x]) => xsf::expit(x),
        ("logit", &[p]) => xsf::logit(p),
        ("log_expit", &[x]) => xsf::log_expit(x),
        // in f32, for the f32 test tables
        ("expit_f32", &[x]) => xsf::expit(f32_arg(x)).into(),
        ("logit_f32", &[p]) => xsf::logit(f32_arg(p)).into(),
        ("log_expit_f32", &[x]) => xsf::log_expit(f32_arg(x)).into(),
        ("exprel_f32", &[x]) => xsf::exprel(f32_arg(x)).into(),
        ("log1mexp_f32", &[x]) => xsf::log1mexp(f32_arg(x)).into(),
        ("softplus_f32", &[x]) => xsf::softplus(f32_arg(x)).into(),
        ("logaddexp_f32", &[x, y]) => xsf::logaddexp(f32_arg(x), f32_arg(y)).into(),
        ("logaddexp2_f32", &[x, y]) => xsf::logaddexp2(f32_arg(x), f32_arg(y)).into(),
        ("exprel", &[x]) => xsf::exprel(x),
        ("log1mexp", &[x]) => xsf::log1mexp(x),
        ("log1pmx", &[x]) => xsf::log1pmx(x),
        ("xlogy", &[x, y]) => xsf::xlogy(x, y),
        ("xlog1py", &[x, y]) => xsf::xlog1py(x, y),
        ("softplus", &[x]) => xsf::softplus(x),
        ("logaddexp", &[x, y]) => xsf::logaddexp(x, y),
        ("logaddexp2", &[x, y]) => xsf::logaddexp2(x, y),
        // Box-Cox transformations and convex analysis
        ("boxcox", &[x, l]) => xsf::boxcox(x, l),
        ("boxcox1p", &[x, l]) => xsf::boxcox1p(x, l),
        ("inv_boxcox", &[y, l]) => xsf::inv_boxcox(y, l),
        ("inv_boxcox1p", &[y, l]) => xsf::inv_boxcox1p(y, l),
        ("entr", &[x]) => xsf::entr(x),
        ("rel_entr", &[x, y]) => xsf::rel_entr(x, y),
        ("kl_div", &[x, y]) => xsf::kl_div(x, y),
        ("huber", &[d, r]) => xsf::huber(d, r),
        ("pseudo_huber", &[d, r]) => xsf::pseudo_huber(d, r),
        // scaled Bessel functions, derivatives, and ratios
        ("bessel_i0e", &[x]) => xsf::bessel_i0e(x),
        ("bessel_i1e", &[x]) => xsf::bessel_i1e(x),
        ("bessel_k0e", &[x]) => xsf::bessel_k0e(x),
        ("bessel_k1e", &[x]) => xsf::bessel_k1e(x),
        ("bessel_je", &[v, x]) => xsf::bessel_je(v, x),
        ("bessel_ye", &[v, x]) => xsf::bessel_ye(v, x),
        ("bessel_ie", &[v, x]) => xsf::bessel_ie(v, x),
        ("bessel_i_ln", &[v, x]) => xsf::bessel_i_ln(v, x),
        ("bessel_k_ln", &[v, x]) => xsf::bessel_k_ln(v, x),
        ("bessel_k_dv", &[v, x]) => xsf::bessel_k_dv(v, x),
        ("bessel_ke", &[v, x]) => xsf::bessel_ke(v, x),
        ("bessel_j_prime", &[v, x, n]) => xsf::bessel_j_prime(v, x, n as u32),
        ("bessel_y_prime", &[v, x, n]) => xsf::bessel_y_prime(v, x, n as u32),
        ("bessel_i_prime", &[v, x, n]) => xsf::bessel_i_prime(v, x, n as u32),
        ("bessel_k_prime", &[v, x, n]) => xsf::bessel_k_prime(v, x, n as u32),
        ("iv_ratio", &[v, x]) => xsf::iv_ratio(v, x),
        ("iv_ratio_c", &[v, x]) => xsf::iv_ratio_c(v, x),
        ("iv_ratioinv", &[v, r]) => xsf::iv_ratioinv(v, r),
        // spherical Bessel functions
        ("sph_bessel_j", &[n, x]) => xsf::sph_bessel_j(n as i64, x),
        ("sph_bessel_y", &[n, x]) => xsf::sph_bessel_y(n as i64, x),
        ("sph_bessel_i", &[n, x]) => xsf::sph_bessel_i(n as i64, x),
        ("sph_bessel_k", &[n, x]) => xsf::sph_bessel_k(n as i64, x),
        ("sph_bessel_j_prime", &[n, x]) => xsf::sph_bessel_j_prime(n as i64, x),
        ("sph_bessel_y_prime", &[n, x]) => xsf::sph_bessel_y_prime(n as i64, x),
        ("sph_bessel_i_prime", &[n, x]) => xsf::sph_bessel_i_prime(n as i64, x),
        ("sph_bessel_k_prime", &[n, x]) => xsf::sph_bessel_k_prime(n as i64, x),
        // Riccati-Bessel functions: order `n` of the orders `0..RICCATI_N`
        ("riccati_j.0", &[n, x]) => xsf::riccati_j::<RICCATI_N>(x).0[n as usize],
        ("riccati_j.1", &[n, x]) => xsf::riccati_j::<RICCATI_N>(x).1[n as usize],
        ("riccati_y.0", &[n, x]) => xsf::riccati_y::<RICCATI_N>(x).0[n as usize],
        ("riccati_y.1", &[n, x]) => xsf::riccati_y::<RICCATI_N>(x).1[n as usize],
        // the last order, `v`
        ("jahnke_emden_lambda.0", &[v, x]) => xsf::jahnke_emden_lambda(v, x).0[v as usize],
        ("jahnke_emden_lambda.1", &[v, x]) => xsf::jahnke_emden_lambda(v, x).1[v as usize],
        // integrals of Bessel and Struve functions
        ("it1j0y0.0", &[x]) => xsf::it1j0y0(x).0,
        ("it1j0y0.1", &[x]) => xsf::it1j0y0(x).1,
        ("it2j0y0.0", &[x]) => xsf::it2j0y0(x).0,
        ("it2j0y0.1", &[x]) => xsf::it2j0y0(x).1,
        ("it1i0k0.0", &[x]) => xsf::it1i0k0(x).0,
        ("it1i0k0.1", &[x]) => xsf::it1i0k0(x).1,
        ("it2i0k0.0", &[x]) => xsf::it2i0k0(x).0,
        ("it2i0k0.1", &[x]) => xsf::it2i0k0(x).1,
        ("besselpoly", &[a, l, v]) => xsf::besselpoly(a, l, v),
        ("itstruve0", &[x]) => xsf::itstruve0(x),
        ("it2struve0", &[x]) => xsf::it2struve0(x),
        ("itmodstruve0", &[x]) => xsf::itmodstruve0(x),
        // Kelvin functions
        ("ber", &[x]) => xsf::ber(x),
        ("bei", &[x]) => xsf::bei(x),
        ("ker", &[x]) => xsf::ker(x),
        ("kei", &[x]) => xsf::kei(x),
        ("berp", &[x]) => xsf::berp(x),
        ("beip", &[x]) => xsf::beip(x),
        ("kerp", &[x]) => xsf::kerp(x),
        ("keip", &[x]) => xsf::keip(x),
        // Airy functions
        ("airy[0]", &[x]) => xsf::airy(x)[0],
        ("airy[1]", &[x]) => xsf::airy(x)[1],
        ("airy[2]", &[x]) => xsf::airy(x)[2],
        ("airy[3]", &[x]) => xsf::airy(x)[3],
        ("airy_scaled[0]", &[x]) => xsf::airy_scaled(x)[0],
        ("airy_scaled[1]", &[x]) => xsf::airy_scaled(x)[1],
        ("airy_scaled[2]", &[x]) => xsf::airy_scaled(x)[2],
        ("airy_scaled[3]", &[x]) => xsf::airy_scaled(x)[3],
        ("airy_integrals[0]", &[x]) => xsf::airy_integrals(x)[0],
        ("airy_integrals[1]", &[x]) => xsf::airy_integrals(x)[1],
        ("airy_integrals[2]", &[x]) => xsf::airy_integrals(x)[2],
        ("airy_integrals[3]", &[x]) => xsf::airy_integrals(x)[3],
        // parabolic cylinder functions
        ("pbdv.0", &[v, x]) => xsf::pbdv(v, x).0,
        ("pbdv.1", &[v, x]) => xsf::pbdv(v, x).1,
        ("pbvv.0", &[v, x]) => xsf::pbvv(v, x).0,
        ("pbvv.1", &[v, x]) => xsf::pbvv(v, x).1,
        // order `v` of the orders `v - floor(v), ..., v` (and `v + 1` if `v < 1`)
        ("pbdv_seq.0", &[v, x]) => xsf::pbdv_seq(v, x).0[v as usize],
        ("pbdv_seq.1", &[v, x]) => xsf::pbdv_seq(v, x).1[v as usize],
        ("pbvv_seq.0", &[v, x]) => xsf::pbvv_seq(v, x).0[v as usize],
        ("pbvv_seq.1", &[v, x]) => xsf::pbvv_seq(v, x).1[v as usize],
        ("pbwa.0", &[a, x]) => xsf::pbwa(a, x).0,
        ("pbwa.1", &[a, x]) => xsf::pbwa(a, x).1,
        // zeta functions
        ("gen_harmonic", &[n, a]) => xsf::gen_harmonic(n as u64, a),
        ("normalized_gen_harmonic", &[j, k, n, a]) => {
            xsf::normalized_gen_harmonic(j as u64, k as u64, n as u64, a)
        },
        // exponential, sine, cosine, and Fresnel integrals
        ("exp1", &[x]) => xsf::exp1(x),
        ("scaled_exp1", &[x]) => xsf::scaled_exp1(x),
        ("scaled_expn", &[nu, x]) => xsf::scaled_expn(nu, x),
        ("scaled_expn_u32", &[n, x]) => xsf::scaled_expn(n as u32, x),
        ("sici.0", &[x]) => xsf::sici(x).0,
        ("sici.1", &[x]) => xsf::sici(x).1,
        ("shichi.0", &[x]) => xsf::shichi(x).0,
        ("shichi.1", &[x]) => xsf::shichi(x).1,
        ("fresnel.0", &[x]) => xsf::fresnel(x).0,
        ("fresnel.1", &[x]) => xsf::fresnel(x).1,
        // inverse incomplete gamma and beta functions
        ("gammaincinv", &[a, p]) => xsf::gammaincinv(a, p),
        ("gammainccinv", &[a, q]) => xsf::gammainccinv(a, q),
        ("betaincinv", &[a, b, y]) => xsf::betaincinv(a, b, y),
        ("betainccinv", &[a, b, y]) => xsf::betainccinv(a, b, y),
        // elliptic functions and integrals
        ("ellipkm1", &[p]) => xsf::ellipkm1(p),
        ("ellippi", &[n, m]) => xsf::ellippi(n, m),
        ("ellippiinc", &[n, phi, m]) => xsf::ellippiinc(n, phi, m),
        ("elliprc", &[x, y]) => xsf::elliprc(x, y),
        ("elliprd", &[x, y, z]) => xsf::elliprd(x, y, z),
        ("elliprf", &[x, y, z]) => xsf::elliprf(x, y, z),
        ("ellipcel", &[kc, p, a, b]) => xsf::ellipcel(kc, p, a, b),
        ("elliprg", &[x, y, z]) => xsf::elliprg(x, y, z),
        ("elliprj", &[x, y, z, p]) => xsf::elliprj(x, y, z, p),
        ("ellipj.0", &[u, m]) => xsf::ellipj(u, m).0,
        ("ellipj.1", &[u, m]) => xsf::ellipj(u, m).1,
        ("ellipj.2", &[u, m]) => xsf::ellipj(u, m).2,
        ("ellipj.3", &[u, m]) => xsf::ellipj(u, m).3,
        // ellipsoidal harmonics
        ("ellip_harm", &[h2, k2, n, p, s, signm, signn]) => {
            xsf::ellip_harm(h2, k2, n as u32, p as u32, s, signm, signn)
        },
        ("ellip_harm_2", &[h2, k2, n, p, s]) => xsf::ellip_harm_2(h2, k2, n as u32, p as u32, s),
        ("ellip_normal", &[h2, k2, n, p]) => xsf::ellip_normal(h2, k2, n as u32, p as u32),
        // hypergeometric functions
        ("hyp0f0", &[z]) => xsf::hyp0f0(z),
        ("mittag_leffler", &[a, b, z]) => xsf::mittag_leffler(a, b, z).unwrap_or(f64::NAN),
        ("hyp1f0", &[a, z]) => xsf::hyp1f0(a, z),
        ("hyp0f1", &[b, z]) => xsf::hyp0f1(b, z),
        ("hyp1f1", &[a, b, x]) => xsf::hyp1f1(a, b, x),
        ("hypu", &[a, b, x]) => xsf::hypu(a, b, x),
        ("whittaker_m", &[k, m, z]) => xsf::whittaker_m(k, m, z).unwrap_or(f64::NAN),
        ("whittaker_w", &[k, m, z]) => xsf::whittaker_w(k, m, z).unwrap_or(f64::NAN),
        ("coulomb_f", &[l, eta, rho]) => xsf::coulomb_f(l, eta, rho).unwrap_or(f64::NAN),
        ("coulomb_g", &[l, eta, rho]) => xsf::coulomb_g(l, eta, rho).unwrap_or(f64::NAN),
        ("coulomb_f_prime", &[l, eta, rho]) => xsf::coulomb_f_prime(l, eta, rho).unwrap_or(f64::NAN),
        ("coulomb_g_prime", &[l, eta, rho]) => xsf::coulomb_g_prime(l, eta, rho).unwrap_or(f64::NAN),
        ("hyp2f1", &[a, b, c, x]) => xsf::hyp2f1(a, b, c, x),
        ("appell_f1", &[a, b1, b2, c, x, y]) => xsf::appell_f1(a, b1, b2, c, x, y).unwrap_or(f64::NAN),
        ("lauricella_fd", &[a, ref b @ .., c, x1, x2, x3]) => {
            xsf::lauricella_fd(a, b, c, [x1, x2, x3]).unwrap_or(f64::NAN)
        },
        ("hyp3f2", &[a1, a2, a3, b1, b2, z]) => xsf::hyp3f2(a1, a2, a3, b1, b2, z),
        ("hyp2f2", &[a1, a2, b1, b2, z]) => xsf::hyp2f2(a1, a2, b1, b2, z),
        ("hyp1f2", &[a, b1, b2, z]) => xsf::hyp1f2(a, b1, b2, z),
        ("hyp0f2", &[b1, b2, z]) => xsf::hyp0f2(b1, b2, z),
        ("hyp2f0", &[a1, a2, z]) => xsf::hyp2f0(a1, a2, z),
        _ => {
            let (Some(p), [ab @ .., _]) = (f.strip_prefix("hyppfq"), a) else {
                return eval_xsf_3(f, a);
            };
            // p = q + 1, or the p after the name
            Some(Call {
                eval: |args, p| {
                    let (&z, ab) = args.split_last().unwrap();
                    let (a, b) = ab.split_at(p);
                    xsf::hyppfq(a, b, z).map_or(UNSUPPORTED, real)
                },
                index: p.parse().unwrap_or(ab.len() / 2 + 1),
                cplx: false,
            })
        },
    })
}

#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::too_many_lines
)]
fn eval_xsf_3(f: &str, a: &[f64]) -> Option<Call> {
    resolve!(real; match (f, a) {
        // orthogonal polynomials; the `_l` variants have an integer degree
        ("eval_jacobi", &[n, a, b, x]) => xsf::eval_jacobi(n, a, b, x),
        ("eval_jacobi_l", &[n, a, b, x]) => xsf::eval_jacobi(n as i32, a, b, x),
        ("eval_sh_jacobi", &[n, a, b, x]) => xsf::eval_sh_jacobi(n, a, b, x),
        ("eval_sh_jacobi_l", &[n, a, b, x]) => xsf::eval_sh_jacobi(n as i32, a, b, x),
        ("eval_gengegenbauer", &[n, p, q, x]) => xsf::eval_gengegenbauer(n, p, q, x),
        ("eval_gengegenbauer_l", &[n, p, q, x]) => xsf::eval_gengegenbauer(n as i32, p, q, x),
        ("eval_gegenbauer", &[n, a, x]) => xsf::eval_gegenbauer(n, a, x),
        ("eval_gegenbauer_l", &[n, a, x]) => xsf::eval_gegenbauer(n as i32, a, x),
        ("eval_chebyshev_t", &[n, x]) => xsf::eval_chebyshev_t(n, x),
        ("eval_chebyshev_t_l", &[n, x]) => xsf::eval_chebyshev_t(n as i32, x),
        ("eval_chebyshev_u", &[n, x]) => xsf::eval_chebyshev_u(n, x),
        ("eval_chebyshev_u_l", &[n, x]) => xsf::eval_chebyshev_u(n as i32, x),
        ("eval_chebyshev_c", &[n, x]) => xsf::eval_chebyshev_c(n, x),
        ("eval_chebyshev_c_l", &[n, x]) => xsf::eval_chebyshev_c(n as i32, x),
        ("eval_chebyshev_s", &[n, x]) => xsf::eval_chebyshev_s(n, x),
        ("eval_chebyshev_s_l", &[n, x]) => xsf::eval_chebyshev_s(n as i32, x),
        ("eval_sh_chebyshev_t", &[n, x]) => xsf::eval_sh_chebyshev_t(n, x),
        ("eval_sh_chebyshev_t_l", &[n, x]) => xsf::eval_sh_chebyshev_t(n as i32, x),
        ("eval_sh_chebyshev_u", &[n, x]) => xsf::eval_sh_chebyshev_u(n, x),
        ("eval_sh_chebyshev_u_l", &[n, x]) => xsf::eval_sh_chebyshev_u(n as i32, x),
        ("eval_bernoulli", &[n, x]) => xsf::eval_bernoulli(n as u32, x),
        ("eval_euler", &[n, x]) => xsf::eval_euler(n as u32, x),
        ("eval_legendre", &[n, x]) => xsf::eval_legendre(n, x),
        ("eval_legendre_l", &[n, x]) => xsf::eval_legendre(n as i32, x),
        ("eval_zernike_radial", &[n, m, rho]) => xsf::eval_zernike_radial(n as i32, m as i32, rho),
        ("eval_sh_legendre", &[n, x]) => xsf::eval_sh_legendre(n, x),
        ("eval_sh_legendre_l", &[n, x]) => xsf::eval_sh_legendre(n as i32, x),
        ("eval_genlaguerre", &[n, a, x]) => xsf::eval_genlaguerre(n, a, x),
        ("eval_genlaguerre_l", &[n, a, x]) => xsf::eval_genlaguerre(n as i32, a, x),
        ("eval_laguerre", &[n, x]) => xsf::eval_laguerre(n, x),
        ("eval_laguerre_l", &[n, x]) => xsf::eval_laguerre(n as i32, x),
        ("eval_hermite_h", &[n, x]) => xsf::eval_hermite_h(n, x),
        ("eval_hermite_h_l", &[n, x]) => xsf::eval_hermite_h(n as u32, x),
        ("eval_hermite_he", &[n, x]) => xsf::eval_hermite_he(n, x),
        ("eval_hermite_he_l", &[n, x]) => xsf::eval_hermite_he(n as u32, x),
        ("eval_hahn", &[n, big_n, a, b, x]) => xsf::eval_hahn(n as u32, big_n as u32, a, b, x),
        ("eval_assoc_jacobi", &[n, a, b, c, x]) => xsf::eval_assoc_jacobi(n as i32, a, b, c, x),
        ("eval_hahn_batch", &[slice, j, n, big_n, a, b, ref xs @ ..]) => {
            batch_lane!(xsf::eval_hahn, slice, j, xs, n as u32, big_n as u32, a, b)
        },
        ("eval_jacobi_batch", &[slice, j, n, a, b, ref xs @ ..]) => {
            batch_lane!(xsf::eval_jacobi, slice, j, xs, n as i32, a, b)
        },
        ("eval_legendre_batch", &[slice, j, n, ref xs @ ..]) => {
            batch_lane!(xsf::eval_legendre, slice, j, xs, n as i32)
        },
        ("eval_hermite_he_batch", &[slice, j, n, ref xs @ ..]) => {
            batch_lane!(xsf::eval_hermite_he, slice, j, xs, n as u32)
        },
        // Legendre functions
        ("legendre_p", &[n, x]) => xsf::legendre_p(n as i32, x),
        ("assoc_legendre_p", &[n, m, x]) => xsf::assoc_legendre_p(n as i32, m as i32, x),
        ("assoc_legendre_p_norm", &[n, m, x]) => xsf::assoc_legendre_p_norm(n as i32, m as i32, x),
        ("sph_legendre_p", &[n, m, t]) => xsf::sph_legendre_p(n as i32, m as i32, t),
        // NaN for a non-integer `m`, like xsf
        ("pmv", &[m, v, x]) => {
            if m.fract() == 0.0 { xsf::assoc_legendre_p(v, m as i32, x) } else { f64::NAN }
        },
        // the last degree `n` (and order `m`) of the `_all` functions up to `n` (and `|m|`)
        ("legendre_p_all", &[n, x]) => xsf::legendre_p_all(n as usize, x)[n as usize],
        ("assoc_legendre_p_all", &[n, m, x]) => nm(|n, m| xsf::assoc_legendre_p_all(n, m, x), n, m),
        ("assoc_legendre_p_norm_all", &[n, m, x]) => {
            nm(|n, m| xsf::assoc_legendre_p_norm_all(n, m, x), n, m)
        },
        ("sph_legendre_p_all", &[n, m, t]) => nm(|n, m| xsf::sph_legendre_p_all(n, m, t), n, m),
        ("legendre_q_all.0", &[n, x]) => xsf::legendre_q_all(n as usize, x).0[n as usize],
        ("legendre_q_all.1", &[n, x]) => xsf::legendre_q_all(n as usize, x).1[n as usize],
        ("assoc_legendre_q_all.0", &[n, m, x]) => {
            nm(|n, m| xsf::assoc_legendre_q_all(n, m, x).0, n, m.max(0.0))
        },
        ("assoc_legendre_q_all.1", &[n, m, x]) => {
            nm(|n, m| xsf::assoc_legendre_q_all(n, m, x).1, n, m.max(0.0))
        },
        // Mathieu functions; NaN for a negative or non-integer `m`, like the tests
        (f, &[m, ..]) if f.starts_with("mathieu_") && (m < 0.0 || m.fract() != 0.0) => f64::NAN,
        ("mathieu_a", &[m, q]) => xsf::mathieu_a(m as u32, q),
        ("mathieu_b", &[m, q]) => xsf::mathieu_b(m as u32, q),
        ("mathieu_cem.0", &[m, q, x]) => xsf::mathieu_cem(m as u32, q, x).0,
        ("mathieu_cem.1", &[m, q, x]) => xsf::mathieu_cem(m as u32, q, x).1,
        ("mathieu_sem.0", &[m, q, x]) => xsf::mathieu_sem(m as u32, q, x).0,
        ("mathieu_sem.1", &[m, q, x]) => xsf::mathieu_sem(m as u32, q, x).1,
        ("mathieu_ce.0", &[m, q, x]) => xsf::mathieu_ce(m as u32, q, x).0,
        ("mathieu_ce.1", &[m, q, x]) => xsf::mathieu_ce(m as u32, q, x).1,
        ("mathieu_se.0", &[m, q, x]) => xsf::mathieu_se(m as u32, q, x).0,
        ("mathieu_se.1", &[m, q, x]) => xsf::mathieu_se(m as u32, q, x).1,
        ("mathieu_modcem1.0", &[m, q, x]) => xsf::mathieu_modcem1(m as u32, q, x).0,
        ("mathieu_modcem1.1", &[m, q, x]) => xsf::mathieu_modcem1(m as u32, q, x).1,
        ("mathieu_modcem2.0", &[m, q, x]) => xsf::mathieu_modcem2(m as u32, q, x).0,
        ("mathieu_modcem2.1", &[m, q, x]) => xsf::mathieu_modcem2(m as u32, q, x).1,
        ("mathieu_modsem1.0", &[m, q, x]) => xsf::mathieu_modsem1(m as u32, q, x).0,
        ("mathieu_modsem1.1", &[m, q, x]) => xsf::mathieu_modsem1(m as u32, q, x).1,
        ("mathieu_modsem2.0", &[m, q, x]) => xsf::mathieu_modsem2(m as u32, q, x).0,
        ("mathieu_modsem2.1", &[m, q, x]) => xsf::mathieu_modsem2(m as u32, q, x).1,
        // coefficient `k`; NaN for `None`
        ("mathieu_even_coef", &[m, q, k]) => {
            xsf::mathieu_even_coef(m as u32, q).map_or(f64::NAN, |c| c[k as usize])
        },
        ("mathieu_odd_coef", &[m, q, k]) => {
            xsf::mathieu_odd_coef(m as u32, q).map_or(f64::NAN, |c| c[k as usize])
        },
        // discrete distributions
        ("bdtr", &[k, n, p]) => xsf::bdtr(k, n as i32, p),
        ("bdtrc", &[k, n, p]) => xsf::bdtrc(k, n as i32, p),
        ("bdtri", &[k, n, y]) => xsf::bdtri(k, n as i32, y),
        ("bdtrik", &[y, n, p]) => xsf::bdtrik(y, n, p),
        ("bdtrin", &[k, y, p]) => xsf::bdtrin(k, y, p),
        ("nbdtr", &[k, n, p]) => xsf::nbdtr(k as i32, n as i32, p),
        ("nbdtrc", &[k, n, p]) => xsf::nbdtrc(k as i32, n as i32, p),
        ("nbdtri", &[k, n, y]) => xsf::nbdtri(k as i32, n as i32, y),
        ("nbdtrik", &[y, n, p]) => xsf::nbdtrik(y, n, p),
        ("nbdtrin", &[k, y, p]) => xsf::nbdtrin(k, y, p),
        ("pdtr", &[k, m]) => xsf::pdtr(k, m),
        ("pdtrc", &[k, m]) => xsf::pdtrc(k, m),
        ("pdtri", &[k, y]) => xsf::pdtri(k as i32, y),
        ("pdtrik", &[p, m]) => xsf::pdtrik(p, m),
        // continuous distributions
        ("btdtria", &[p, b, x]) => xsf::btdtria(p, b, x),
        ("btdtrib", &[a, p, x]) => xsf::btdtrib(a, p, x),
        ("gdtr", &[a, b, x]) => xsf::gdtr(a, b, x),
        ("gdtrc", &[a, b, x]) => xsf::gdtrc(a, b, x),
        ("gdtria", &[p, b, x]) => xsf::gdtria(p, b, x),
        ("gdtrib", &[a, p, x]) => xsf::gdtrib(a, p, x),
        ("gdtrix", &[a, b, p]) => xsf::gdtrix(a, b, p),
        ("chdtr", &[v, x]) => xsf::chdtr(v, x),
        ("chdtrc", &[v, x]) => xsf::chdtrc(v, x),
        ("chdtri", &[v, y]) => xsf::chdtri(v, y),
        ("chdtriv", &[p, x]) => xsf::chdtriv(p, x),
        ("chndtr", &[x, v, nc]) => xsf::chndtr(x, v, nc),
        ("chndtri", &[p, v, nc]) => xsf::chndtri(p, v, nc),
        ("chndtridf", &[x, p, nc]) => xsf::chndtridf(x, p, nc),
        ("chndtrinc", &[x, v, p]) => xsf::chndtrinc(x, v, p),
        ("ncfdtr", &[a, b, nc, x]) => xsf::ncfdtr(a, b, nc, x),
        ("ncfdtri", &[a, b, nc, p]) => xsf::ncfdtri(a, b, nc, p),
        ("ncfdtridfd", &[a, p, nc, x]) => xsf::ncfdtridfd(a, p, nc, x),
        ("ncfdtridfn", &[p, b, nc, x]) => xsf::ncfdtridfn(p, b, nc, x),
        ("ncfdtrinc", &[a, b, p, x]) => xsf::ncfdtrinc(a, b, p, x),
        ("fdtri", &[a, b, y]) => xsf::fdtri(a, b, y),
        ("fdtridfd", &[a, p, x]) => xsf::fdtridfd(a, p, x),
        ("stdtr", &[v, t]) => xsf::stdtr(v, t),
        ("stdtri", &[v, p]) => xsf::stdtri(v, p),
        ("stdtridf", &[p, t]) => xsf::stdtridf(p, t),
        ("nctdtr", &[v, nc, t]) => xsf::nctdtr(v, nc, t),
        ("nctdtrit", &[v, nc, p]) => xsf::nctdtrit(v, nc, p),
        ("nctdtridf", &[p, nc, t]) => xsf::nctdtridf(p, nc, t),
        ("nctdtrinc", &[v, p, t]) => xsf::nctdtrinc(v, p, t),
        ("pearson_cdf", &[x, g, k]) => xsf::pearson_cdf(x, g, k).unwrap_or(f64::NAN),
        ("pearson_sf", &[x, g, k]) => xsf::pearson_sf(x, g, k).unwrap_or(f64::NAN),
        ("pearson_pdf", &[x, g, k]) => xsf::pearson_pdf(x, g, k).unwrap_or(f64::NAN),
        ("pearson_logpdf", &[x, g, k]) => xsf::pearson_logpdf(x, g, k).unwrap_or(f64::NAN),
        ("pearson4_cdf", &[x, m, nu]) => xsf::pearson4_cdf(x, m, nu).unwrap_or(f64::NAN),
        ("pearson4_sf", &[x, m, nu]) => xsf::pearson4_sf(x, m, nu).unwrap_or(f64::NAN),
        ("pearson4_pdf", &[x, m, nu]) => xsf::pearson4_pdf(x, m, nu).unwrap_or(f64::NAN),
        ("pearson4_logpdf", &[x, m, nu]) => xsf::pearson4_logpdf(x, m, nu).unwrap_or(f64::NAN),
        ("tracy_widom_cdf", &[beta, x]) => tracy_widom!(tracy_widom_cdf, beta, x),
        ("tracy_widom_sf", &[beta, x]) => tracy_widom!(tracy_widom_sf, beta, x),
        ("tracy_widom_pdf", &[beta, x]) => tracy_widom!(tracy_widom_pdf, beta, x),
        ("tukeylambdacdf", &[x, l]) => xsf::tukeylambdacdf(x, l),
        ("von_mises_cdf", &[k, x]) => xsf::von_mises_cdf(k, x),
        ("geninvgauss_cdf", &[x, p, b]) => xsf::geninvgauss_cdf(x, p, b).unwrap_or(f64::NAN),
        ("geninvgauss_sf", &[x, p, b]) => xsf::geninvgauss_sf(x, p, b).unwrap_or(f64::NAN),
        ("geninvgauss_pdf", &[x, p, b]) => xsf::geninvgauss_pdf(x, p, b),
        ("geninvgauss_logpdf", &[x, p, b]) => xsf::geninvgauss_logpdf(x, p, b),
        ("genhyperbolic_cdf", &[x, p, a, b]) => {
            xsf::genhyperbolic_cdf(x, p, a, b).unwrap_or(f64::NAN)
        },
        ("genhyperbolic_sf", &[x, p, a, b]) => {
            xsf::genhyperbolic_sf(x, p, a, b).unwrap_or(f64::NAN)
        },
        ("genhyperbolic_pdf", &[x, p, a, b]) => xsf::genhyperbolic_pdf(x, p, a, b),
        ("genhyperbolic_logpdf", &[x, p, a, b]) => xsf::genhyperbolic_logpdf(x, p, a, b),
        ("cdf_cvm_2samp", &[m, n, u]) => xsf::cdf_cvm_2samp(m as i32, n as i32, u),
        ("sf_cvm_2samp", &[m, n, u]) => xsf::sf_cvm_2samp(m as i32, n as i32, u),
        ("cdf_cvm_inf", &[x]) => xsf::cdf_cvm_inf(x),
        ("cdf_cvm", &[x, n]) => xsf::cdf_cvm(x, n as i32),
        ("ansari", &[m, n, w]) => xsf::ansari(m as i32, n as i32, w),
        ("ansaric", &[m, n, w]) => xsf::ansaric(m as i32, n as i32, w),
        ("mannwhitneyu", &[m, n, u]) => xsf::mannwhitneyu(m as i32, n as i32, u),
        ("mannwhitneyuc", &[m, n, u]) => xsf::mannwhitneyuc(m as i32, n as i32, u),
        ("kendalltau", &[n, d]) => xsf::kendalltau(n as i32, d),
        ("kendalltauc", &[n, d]) => xsf::kendalltauc(n as i32, d),
        ("nchypergeom_fisher_pmf", &[x, m, n, draws, odds]) => {
            xsf::nchypergeom_fisher_pmf(x, m, n, draws, odds)
        },
        ("nchypergeom_fisher_cdf", &[x, m, n, draws, odds]) => {
            xsf::nchypergeom_fisher_cdf(x, m, n, draws, odds)
        },
        ("nchypergeom_fisher_sf", &[x, m, n, draws, odds]) => {
            xsf::nchypergeom_fisher_sf(x, m, n, draws, odds)
        },
        ("nchypergeom_wallenius_pmf", &[x, m, n, draws, odds]) => {
            xsf::nchypergeom_wallenius_pmf(x, m, n, draws, odds)
        },
        ("nchypergeom_wallenius_cdf", &[x, m, n, draws, odds]) => {
            xsf::nchypergeom_wallenius_cdf(x, m, n, draws, odds)
        },
        ("nchypergeom_wallenius_sf", &[x, m, n, draws, odds]) => {
            xsf::nchypergeom_wallenius_sf(x, m, n, draws, odds)
        },
        // Kolmogorov-Smirnov distributions
        ("smirnov", &[n, x]) => xsf::smirnov(n as i32, x),
        ("smirnovc", &[n, x]) => xsf::smirnovc(n as i32, x),
        ("smirnovp", &[n, x]) => xsf::smirnovp(n as i32, x),
        ("smirnovi", &[n, q]) => xsf::smirnovi(n as i32, q),
        ("smirnovci", &[n, p]) => xsf::smirnovci(n as i32, p),
        ("kolmogn1", &[n, x]) => xsf::kolmogn1(n as i32, x),
        ("kolmogn1c", &[n, x]) => xsf::kolmogn1c(n as i32, x),
        ("kolmogn2", &[m, n, x]) => xsf::kolmogn2(m as i32, n as i32, x),
        ("kolmogn2c", &[m, n, x]) => xsf::kolmogn2c(m as i32, n as i32, x),
        ("kolmogorov", &[x]) => xsf::kolmogorov(x),
        ("kolmogc", &[x]) => xsf::kolmogc(x),
        ("kolmogp", &[x]) => xsf::kolmogp(x),
        ("kolmogi", &[q]) => xsf::kolmogi(q),
        ("kolmogci", &[p]) => xsf::kolmogci(p),
        // Wright's generalized Bessel function
        ("wright_bessel", &[a, b, x]) => xsf::wright_bessel(a, b, x),
        ("log_wright_bessel", &[a, b, x]) => xsf::log_wright_bessel(a, b, x),
        // functions of arrays: the scalar arguments, followed by the elements of the array
        ("logsumexp", xs) => xsf::logsumexp(xs),
        ("softmax", &[j, ref xs @ ..]) => xsf::softmax(xs)[j as usize],
        ("log_softmax", &[j, ref xs @ ..]) => xsf::log_softmax(xs)[j as usize],
        ("poisson_binom_cdf", &[k, ref p @ ..]) => xsf::poisson_binom_cdf(k as i64, p),
        ("poisson_binom_pmf_all", &[k, ref p @ ..]) => xsf::poisson_binom_pmf_all(p)[k as usize],
        ("poisson_binom_cdf_all", &[k, ref p @ ..]) => xsf::poisson_binom_cdf_all(p)[k as usize],
        ("wilcoxon_pmf_all", &[n, k]) => xsf::wilcoxon_pmf_all(n as usize)[k as usize],
        ("wilcoxon_cdf_all", &[n, k]) => xsf::wilcoxon_cdf_all(n as usize)[k as usize],
        ("wilcoxon_pmf", &[n, k]) => xsf::wilcoxon_pmf(k, xsf::wilcoxon_pmf_all(n as usize)),
        ("wilcoxon_cdf", &[n, k]) => xsf::wilcoxon_cdf(k, xsf::wilcoxon_cdf_all(n as usize)),
        ("wilcoxon_sf", &[n, k]) => xsf::wilcoxon_sf(k, xsf::wilcoxon_cdf_all(n as usize)),
        _ => eval_spheroidal(f, a)
            .or_else(|| eval_xsf_zeros(f, a))
            .or_else(|| resolve_bessel_seq(f, a)),
    })
}

/// Zeros, Gauss quadrature rules, and number sequences: element `k` (from 1), or `n` (from 0)
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn eval_xsf_zeros(f: &str, a: &[f64]) -> Option<Call> {
    const N: usize = ZEROS_N;
    const REAL_BESSEL_ZEROS_N: usize = 50;
    resolve!(real; match (f, a) {
        ("airy_ai_zeros.0", &[k]) => kth(&xsf::airy_ai_zeros::<N>()[0], k),
        ("airy_ai_zeros.1", &[k]) => kth(&xsf::airy_ai_zeros::<N>()[1], k),
        ("airy_ai_zeros.2", &[k]) => kth(&xsf::airy_ai_zeros::<N>()[2], k),
        ("airy_ai_zeros.3", &[k]) => kth(&xsf::airy_ai_zeros::<N>()[3], k),
        ("airy_bi_zeros.0", &[k]) => kth(&xsf::airy_bi_zeros::<N>()[0], k),
        ("airy_bi_zeros.1", &[k]) => kth(&xsf::airy_bi_zeros::<N>()[1], k),
        ("airy_bi_zeros.2", &[k]) => kth(&xsf::airy_bi_zeros::<N>()[2], k),
        ("airy_bi_zeros.3", &[k]) => kth(&xsf::airy_bi_zeros::<N>()[3], k),
        ("bessel_zeros.0", &[v, k]) => kth(&xsf::bessel_zeros::<N>(v as u32)[0], k),
        ("bessel_zeros.1", &[v, k]) => kth(&xsf::bessel_zeros::<N>(v as u32)[1], k),
        ("bessel_zeros.2", &[v, k]) => kth(&xsf::bessel_zeros::<N>(v as u32)[2], k),
        ("bessel_zeros.3", &[v, k]) => kth(&xsf::bessel_zeros::<N>(v as u32)[3], k),
        ("bessel_zeros_real.0", &[v, k]) => kth(&xsf::bessel_zeros::<REAL_BESSEL_ZEROS_N>(v)[0], k),
        ("bessel_zeros_real.1", &[v, k]) => kth(&xsf::bessel_zeros::<REAL_BESSEL_ZEROS_N>(v)[1], k),
        ("bessel_zeros_real.2", &[v, k]) => kth(&xsf::bessel_zeros::<REAL_BESSEL_ZEROS_N>(v)[2], k),
        ("bessel_zeros_real.3", &[v, k]) => kth(&xsf::bessel_zeros::<REAL_BESSEL_ZEROS_N>(v)[3], k),
        ("bessel_j_jprime_zeros.0", &[nt, k]) => jnjnp(nt, k, 0),
        ("bessel_j_jprime_zeros.1", &[nt, k]) => jnjnp(nt, k, 1),
        ("bessel_j_jprime_zeros.2", &[nt, k]) => jnjnp(nt, k, 2),
        ("bessel_j_jprime_zeros.3", &[nt, k]) => jnjnp(nt, k, 3),
        // zero `k` of the first `k` zeros
        ("ber_zeros", &[k]) => kth(&xsf::ber_zeros(k as usize), k),
        ("bei_zeros", &[k]) => kth(&xsf::bei_zeros(k as usize), k),
        ("ker_zeros", &[k]) => kth(&xsf::ker_zeros(k as usize), k),
        ("kei_zeros", &[k]) => kth(&xsf::kei_zeros(k as usize), k),
        ("berp_zeros", &[k]) => kth(&xsf::berp_zeros(k as usize), k),
        ("beip_zeros", &[k]) => kth(&xsf::beip_zeros(k as usize), k),
        ("kerp_zeros", &[k]) => kth(&xsf::kerp_zeros(k as usize), k),
        ("keip_zeros", &[k]) => kth(&xsf::keip_zeros(k as usize), k),
        // node or weight `k` of the rule of degree `n`
        ("roots_jacobi.0", &[n, k, a, b]) => kth(&xsf::roots_jacobi(n as usize, a, b).0, k),
        ("roots_jacobi.1", &[n, k, a, b]) => kth(&xsf::roots_jacobi(n as usize, a, b).1, k),
        ("roots_sh_jacobi.0", &[n, k, a, b]) => kth(&xsf::roots_sh_jacobi(n as usize, a, b).0, k),
        ("roots_sh_jacobi.1", &[n, k, a, b]) => kth(&xsf::roots_sh_jacobi(n as usize, a, b).1, k),
        ("roots_gengegenbauer.0", &[n, k, p, q]) => {
            kth(&xsf::roots_gengegenbauer(n as usize, p, q).0, k)
        },
        ("roots_gengegenbauer.1", &[n, k, p, q]) => {
            kth(&xsf::roots_gengegenbauer(n as usize, p, q).1, k)
        },
        ("roots_gegenbauer.0", &[n, k, a]) => kth(&xsf::roots_gegenbauer(n as usize, a).0, k),
        ("roots_gegenbauer.1", &[n, k, a]) => kth(&xsf::roots_gegenbauer(n as usize, a).1, k),
        ("roots_genlaguerre.0", &[n, k, a]) => kth(&xsf::roots_genlaguerre(n as usize, a).0, k),
        ("roots_genlaguerre.1", &[n, k, a]) => kth(&xsf::roots_genlaguerre(n as usize, a).1, k),
        // `n` from 0
        ("bernoulli", &[n]) => xsf::bernoulli::<N>()[n as usize],
        ("euler", &[n]) => xsf::euler::<N>()[n as usize],
        _ => {
            if a.len() != 2 || !f.starts_with("roots_") {
                return None;
            }
            macro_rules! root {
                ($roots:path) => {
                    |args: &[f64], index| {
                        let &[n, k] = args else { unreachable!() };
                        let (x, w) = $roots(n as usize);
                        real(kth(if index == 0 { &x } else { &w }, k))
                    }
                };
            }
            let (base, suffix) = f.rsplit_once('.')?;
            let eval: Invoke = match base {
                "roots_legendre" => root!(xsf::roots_legendre),
                "roots_legendre_lobatto" => root!(xsf::roots_legendre_lobatto),
                "roots_legendre_radau" => root!(xsf::roots_legendre_radau),
                "roots_sh_legendre" => root!(xsf::roots_sh_legendre),
                "roots_chebyshev_t" => root!(xsf::roots_chebyshev_t),
                "roots_chebyshev_u" => root!(xsf::roots_chebyshev_u),
                "roots_chebyshev_c" => root!(xsf::roots_chebyshev_c),
                "roots_chebyshev_s" => root!(xsf::roots_chebyshev_s),
                "roots_sh_chebyshev_t" => root!(xsf::roots_sh_chebyshev_t),
                "roots_sh_chebyshev_u" => root!(xsf::roots_sh_chebyshev_u),
                "roots_laguerre" => root!(xsf::roots_laguerre),
                "roots_hermite_h" => root!(xsf::roots_hermite_h),
                "roots_hermite_he" => root!(xsf::roots_hermite_he),
                _ => return None,
            };
            Some(Call {
                eval,
                index: usize::from(suffix != "0"),
                cplx: false,
            })
        },
    })
}

/// Spheroidal wave functions: the value (`.0`) or the derivative (`.1`) of the mode `(m, n)`
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn eval_spheroidal(f: &str, a: &[f64]) -> Option<Call> {
    let (name, derivative) = match f.rsplit_once('.') {
        Some((name, i)) => (name, i == "1"),
        None => (f, false),
    };
    macro_rules! sph {
        (seq $func:path) => {
            sph!(|m, n, c| ($func(m, SEGV_N, c)[(n - m) as usize], f64::NAN))
        };
        ($func:path, $($arg:ident),+) => {
            sph!(|m, n, $($arg),+| $func(m, n, $($arg),+))
        };
        (|$m:ident, $n:ident, $($arg:ident),+| $value:expr) => {
            |args: &[f64], index| {
                let &[$m, $n, $($arg),+] = args else { unreachable!() };
                let ($m, $n) = ($m as u64, $n as u64);
                let (y, dy) = $value;
                real(if index == 1 { dy } else { y })
            }
        };
    }
    let eval: Invoke = match (name, a.get(2..)?) {
        ("prolate_segv", &[_]) => sph!(|m, n, c| (xsf::prolate_segv(m, n, c), f64::NAN)),
        ("oblate_segv", &[_]) => sph!(|m, n, c| (xsf::oblate_segv(m, n, c), f64::NAN)),
        // mode `n` of the modes `m..=SEGV_N`
        ("prolate_segv_seq", &[_]) => sph!(seq xsf::prolate_segv_seq),
        ("oblate_segv_seq", &[_]) => sph!(seq xsf::oblate_segv_seq),
        ("prolate_aswfa_nocv", &[_, _]) => sph!(xsf::prolate_aswfa_nocv, c, x),
        ("oblate_aswfa_nocv", &[_, _]) => sph!(xsf::oblate_aswfa_nocv, c, x),
        ("prolate_radial1_nocv", &[_, _]) => sph!(xsf::prolate_radial1_nocv, c, x),
        ("oblate_radial1_nocv", &[_, _]) => sph!(xsf::oblate_radial1_nocv, c, x),
        ("prolate_radial2_nocv", &[_, _]) => sph!(xsf::prolate_radial2_nocv, c, x),
        ("oblate_radial2_nocv", &[_, _]) => sph!(xsf::oblate_radial2_nocv, c, x),
        ("prolate_aswfa", &[_, _, _]) => sph!(xsf::prolate_aswfa, c, cv, x),
        ("oblate_aswfa", &[_, _, _]) => sph!(xsf::oblate_aswfa, c, cv, x),
        ("prolate_radial1", &[_, _, _]) => sph!(xsf::prolate_radial1, c, cv, x),
        ("oblate_radial1", &[_, _, _]) => sph!(xsf::oblate_radial1, c, cv, x),
        ("prolate_radial2", &[_, _, _]) => sph!(xsf::prolate_radial2, c, cv, x),
        ("oblate_radial2", &[_, _, _]) => sph!(xsf::oblate_radial2, c, cv, x),
        _ => return None,
    };
    let valid_mode = |k: f64| k >= 0.0 && k.fract() == 0.0;
    // NaN for a negative or fractional m or n, like xsf
    if !valid_mode(a[0]) || !valid_mode(a[1]) {
        return Some(Call {
            eval: |_, _| real(f64::NAN),
            index: 0,
            cplx: false,
        });
    }
    Some(Call {
        eval,
        index: usize::from(derivative),
        cplx: false,
    })
}

/// Complex-valued functions; the complex arguments are passed as (real, imaginary) pairs.
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn eval_xsf_complex(f: &str, a: &[f64]) -> Option<Call> {
    fn c(x: f64, y: f64) -> Complex<f64> {
        Complex::new(x, y)
    }
    fn chi5() -> [Complex<f64>; 5] {
        let i = c(0.0, 1.0);
        [c(0.0, 0.0), c(1.0, 0.0), i, -i, c(-1.0, 0.0)]
    }
    resolve!(complex; match (f, a) {
        ("gamma", &[x, y]) => xsf::gamma(c(x, y)),
        ("loggamma", &[x, y]) => xsf::loggamma(c(x, y)),
        ("rgamma", &[x, y]) => xsf::rgamma(c(x, y)),
        ("digamma", &[x, y]) => xsf::digamma(c(x, y)),
        ("trigamma", &[x, y]) => xsf::trigamma(c(x, y)),
        ("erf", &[x, y]) => xsf::erf(c(x, y)),
        ("erfc", &[x, y]) => xsf::erfc(c(x, y)),
        ("wofz", &[x, y]) => xsf::wofz(c(x, y)),
        ("exp1", &[x, y]) => xsf::exp1(c(x, y)),
        ("expi", &[x, y]) => xsf::expi(c(x, y)),
        ("lambertw", &[x, y]) => xsf::lambertw(c(x, y), 0, 1e-8),
        ("lambertw", &[x, y, k, tol]) => xsf::lambertw(c(x, y), k as isize, tol),
        ("hyp1f1", &[a, b, x, y]) => xsf::hyp1f1(a, b, c(x, y)),
        ("whittaker_m", &[k, m, x, y]) => {
            xsf::whittaker_m(k, m, c(x, y)).unwrap_or(c(f64::NAN, f64::NAN))
        },
        ("whittaker_w", &[k, m, x, y]) => {
            xsf::whittaker_w(k, m, c(x, y)).unwrap_or(c(f64::NAN, f64::NAN))
        },
        ("hypu", &[a, b, x, y]) => xsf::hypu(a, b, c(x, y)),
        ("hyp2f1", &[a, b, cc, x, y]) => xsf::hyp2f1(a, b, cc, c(x, y)),
        ("bessel_j", &[v, x, y]) => xsf::bessel_j(v, c(x, y)),
        ("bessel_y", &[v, x, y]) => xsf::bessel_y(v, c(x, y)),
        ("bessel_i", &[v, x, y]) => xsf::bessel_i(v, c(x, y)),
        ("bessel_k", &[v, x, y]) => xsf::bessel_k(v, c(x, y)),
        ("hankel_1", &[v, x, y]) => xsf::hankel_1(v, c(x, y)),
        ("hankel_2", &[v, x, y]) => xsf::hankel_2(v, c(x, y)),
        ("hankel_1e", &[v, x, y]) => xsf::hankel_1e(v, c(x, y)),
        ("hankel_2e", &[v, x, y]) => xsf::hankel_2e(v, c(x, y)),
        ("hankel_1", &[v, x]) => xsf::hankel_1(v, x),
        ("hankel_2", &[v, x]) => xsf::hankel_2(v, x),
        ("hankel_1e", &[v, x]) => xsf::hankel_1e(v, x),
        ("hankel_2e", &[v, x]) => xsf::hankel_2e(v, x),
        ("bessel_je", &[v, x, y]) => xsf::bessel_je(v, c(x, y)),
        ("bessel_ye", &[v, x, y]) => xsf::bessel_ye(v, c(x, y)),
        ("bessel_ie", &[v, x, y]) => xsf::bessel_ie(v, c(x, y)),
        ("bessel_ke", &[v, x, y]) => xsf::bessel_ke(v, c(x, y)),
        ("bessel_j_prime", &[v, x, y, n]) => xsf::bessel_j_prime(v, c(x, y), n as u32),
        ("bessel_y_prime", &[v, x, y, n]) => xsf::bessel_y_prime(v, c(x, y), n as u32),
        ("bessel_i_prime", &[v, x, y, n]) => xsf::bessel_i_prime(v, c(x, y), n as u32),
        ("bessel_k_prime", &[v, x, y, n]) => xsf::bessel_k_prime(v, c(x, y), n as u32),
        ("hankel_1_prime", &[v, x, y, n]) => xsf::hankel_1_prime(v, c(x, y), n as u32),
        ("hankel_2_prime", &[v, x, y, n]) => xsf::hankel_2_prime(v, c(x, y), n as u32),
        ("hankel_1_prime", &[v, x, n]) => xsf::hankel_1_prime(v, x, n as u32),
        ("hankel_2_prime", &[v, x, n]) => xsf::hankel_2_prime(v, x, n as u32),
        ("airy[0]", &[x, y]) => xsf::airy(c(x, y))[0],
        ("airy[1]", &[x, y]) => xsf::airy(c(x, y))[1],
        ("airy[2]", &[x, y]) => xsf::airy(c(x, y))[2],
        ("airy[3]", &[x, y]) => xsf::airy(c(x, y))[3],
        ("airy_scaled[0]", &[x, y]) => xsf::airy_scaled(c(x, y))[0],
        ("airy_scaled[1]", &[x, y]) => xsf::airy_scaled(c(x, y))[1],
        ("airy_scaled[2]", &[x, y]) => xsf::airy_scaled(c(x, y))[2],
        ("airy_scaled[3]", &[x, y]) => xsf::airy_scaled(c(x, y))[3],
        ("erfcx", &[x, y]) => xsf::erfcx(c(x, y)),
        ("erfi", &[x, y]) => xsf::erfi(c(x, y)),
        ("dawsn", &[x, y]) => xsf::dawsn(c(x, y)),
        ("ndtr", &[x, y]) => xsf::ndtr(c(x, y)),
        ("log_ndtr", &[x, y]) => xsf::log_ndtr(c(x, y)),
        ("fresnel.0", &[x, y]) => xsf::fresnel(c(x, y)).0,
        ("fresnel.1", &[x, y]) => xsf::fresnel(c(x, y)).1,
        ("hyp0f0", &[x, y]) => xsf::hyp0f0(c(x, y)),
        ("mittag_leffler", &[a, b, x, y]) => xsf::mittag_leffler(a, b, c(x, y)).unwrap_or(c(f64::NAN, f64::NAN)),
        ("hyp1f0", &[a, x, y]) => xsf::hyp1f0(a, c(x, y)),
        ("hyp0f1", &[b, x, y]) => xsf::hyp0f1(b, c(x, y)),
        ("riemann_zeta", &[x, y]) => xsf::riemann_zeta(c(x, y)),
        ("dirichlet_l", &[x, y, 3.0]) => xsf::dirichlet_l(c(x, y), &[0.0, 1.0, -1.0]),
        ("dirichlet_l", &[x, y, 5.0]) => xsf::dirichlet_l(c(x, y), &chi5()),
        ("dirichlet_l", &[s, 5.0]) => xsf::dirichlet_l(s, &chi5()),
        ("dedekind_zeta", &[x, y, d]) => {
            xsf::dedekind_zeta(c(x, y), d as i32).unwrap_or(c(f64::NAN, f64::NAN))
        },
        ("zeta", &[x, y, q]) => xsf::zeta(c(x, y), q),
        ("ellipj.0", &[x, y, m]) => xsf::ellipj(c(x, y), m).0,
        ("ellipj.1", &[x, y, m]) => xsf::ellipj(c(x, y), m).1,
        ("ellipj.2", &[x, y, m]) => xsf::ellipj(c(x, y), m).2,
        ("ellipj.3", &[x, y, m]) => xsf::ellipj(c(x, y), m).3,
        ("sph_bessel_j", &[n, x, y]) => xsf::sph_bessel_j(n as i64, c(x, y)),
        ("sph_bessel_y", &[n, x, y]) => xsf::sph_bessel_y(n as i64, c(x, y)),
        ("sph_bessel_i", &[n, x, y]) => xsf::sph_bessel_i(n as i64, c(x, y)),
        ("sph_bessel_k", &[n, x, y]) => xsf::sph_bessel_k(n as i64, c(x, y)),
        ("sph_bessel_j_prime", &[n, x, y]) => xsf::sph_bessel_j_prime(n as i64, c(x, y)),
        ("sph_bessel_y_prime", &[n, x, y]) => xsf::sph_bessel_y_prime(n as i64, c(x, y)),
        ("sph_bessel_i_prime", &[n, x, y]) => xsf::sph_bessel_i_prime(n as i64, c(x, y)),
        ("sph_bessel_k_prime", &[n, x, y]) => xsf::sph_bessel_k_prime(n as i64, c(x, y)),
        // orthogonal polynomials, with an `f64` degree
        ("eval_jacobi", &[n, a, b, x, y]) => xsf::eval_jacobi(n, a, b, c(x, y)),
        ("eval_sh_jacobi", &[n, a, b, x, y]) => xsf::eval_sh_jacobi(n, a, b, c(x, y)),
        ("eval_gengegenbauer", &[n, p, q, x, y]) => xsf::eval_gengegenbauer(n, p, q, c(x, y)),
        ("eval_gegenbauer", &[n, a, x, y]) => xsf::eval_gegenbauer(n, a, c(x, y)),
        ("eval_chebyshev_t", &[n, x, y]) => xsf::eval_chebyshev_t(n, c(x, y)),
        ("eval_chebyshev_u", &[n, x, y]) => xsf::eval_chebyshev_u(n, c(x, y)),
        ("eval_chebyshev_c", &[n, x, y]) => xsf::eval_chebyshev_c(n, c(x, y)),
        ("eval_chebyshev_s", &[n, x, y]) => xsf::eval_chebyshev_s(n, c(x, y)),
        ("eval_sh_chebyshev_t", &[n, x, y]) => xsf::eval_sh_chebyshev_t(n, c(x, y)),
        ("eval_sh_chebyshev_u", &[n, x, y]) => xsf::eval_sh_chebyshev_u(n, c(x, y)),
        ("eval_legendre", &[n, x, y]) => xsf::eval_legendre(n, c(x, y)),
        ("eval_sh_legendre", &[n, x, y]) => xsf::eval_sh_legendre(n, c(x, y)),
        ("eval_genlaguerre", &[n, a, x, y]) => xsf::eval_genlaguerre(n, a, c(x, y)),
        ("eval_laguerre", &[n, x, y]) => xsf::eval_laguerre(n, c(x, y)),
        // Legendre functions, and the last degree `n` (and order `m`) of the `_all` functions
        ("legendre_p", &[n, x, y]) => xsf::legendre_p(n as i32, c(x, y)),
        ("assoc_legendre_p", &[n, m, x, y]) => xsf::assoc_legendre_p(n as i32, m as i32, c(x, y)),
        ("assoc_legendre_p_norm", &[n, m, x, y]) => {
            xsf::assoc_legendre_p_norm(n as i32, m as i32, c(x, y))
        },
        ("sph_legendre_p", &[n, m, x, y]) => xsf::sph_legendre_p(n as i32, m as i32, c(x, y)),
        ("legendre_p_all", &[n, x, y]) => xsf::legendre_p_all(n as usize, c(x, y))[n as usize],
        ("assoc_legendre_p_all", &[n, m, x, y]) => {
            nm(|n, m| xsf::assoc_legendre_p_all(n, m, c(x, y)), n, m)
        },
        ("assoc_legendre_p_norm_all", &[n, m, x, y]) => {
            nm(|n, m| xsf::assoc_legendre_p_norm_all(n, m, c(x, y)), n, m)
        },
        ("sph_legendre_p_all", &[n, m, x, y]) => {
            nm(|n, m| xsf::sph_legendre_p_all(n, m, c(x, y)), n, m)
        },
        ("legendre_q_all.0", &[n, x, y]) => xsf::legendre_q_all(n as usize, c(x, y)).0[n as usize],
        ("legendre_q_all.1", &[n, x, y]) => xsf::legendre_q_all(n as usize, c(x, y)).1[n as usize],
        ("assoc_legendre_q_all.0", &[n, m, x, y]) => {
            nm(|n, m| xsf::assoc_legendre_q_all(n, m, c(x, y)).0, n, m.max(0.0))
        },
        ("assoc_legendre_q_all.1", &[n, m, x, y]) => {
            nm(|n, m| xsf::assoc_legendre_q_all(n, m, c(x, y)).1, n, m.max(0.0))
        },
        ("sici.0", &[x, y]) => xsf::sici(c(x, y)).0,
        ("sici.1", &[x, y]) => xsf::sici(c(x, y)).1,
        ("shichi.0", &[x, y]) => xsf::shichi(c(x, y)).0,
        ("shichi.1", &[x, y]) => xsf::shichi(c(x, y)).1,
        ("dedekind_eta", &[x, y]) => xsf::dedekind_eta(c(x, y)),
        ("klein_invariant", &[x, y]) => xsf::klein_invariant(c(x, y)),
        ("weierstrass_half_periods.0", &[a, b, d, e]) => {
            xsf::weierstrass_half_periods(c(a, b), c(d, e)).0
        },
        ("weierstrass_half_periods.1", &[a, b, d, e]) => {
            xsf::weierstrass_half_periods(c(a, b), c(d, e)).1
        },
        ("weierstrass_invariants.0", &[a, b, d, e]) => {
            xsf::weierstrass_invariants(c(a, b), c(d, e)).0
        },
        ("weierstrass_invariants.1", &[a, b, d, e]) => {
            xsf::weierstrass_invariants(c(a, b), c(d, e)).1
        },
        ("weierstrass_p", &[x, y, a, b, d, e]) => {
            xsf::weierstrass_p(c(x, y), c(a, b), c(d, e)).unwrap_or(UNSUPPORTED)
        },
        ("weierstrass_p_prime", &[x, y, a, b, d, e]) => {
            xsf::weierstrass_p_prime(c(x, y), c(a, b), c(d, e)).unwrap_or(UNSUPPORTED)
        },
        ("weierstrass_sigma", &[x, y, a, b, d, e]) => {
            xsf::weierstrass_sigma(c(x, y), c(a, b), c(d, e)).unwrap_or(UNSUPPORTED)
        },
        ("weierstrass_zeta", &[x, y, a, b, d, e]) => {
            xsf::weierstrass_zeta(c(x, y), c(a, b), c(d, e)).unwrap_or(UNSUPPORTED)
        },
        ("jacobi_theta", &[j, x, y, qr, qi]) => theta!(jacobi_theta, j, c(x, y), c(qr, qi)),
        ("jacobi_theta_ln", &[j, x, y, qr, qi]) => {
            theta!(jacobi_theta_ln, j, c(x, y), c(qr, qi))
        },
        ("polylog", &[s, x, y]) => xsf::polylog(s, c(x, y)),
        ("spence", &[x, y]) => xsf::spence(c(x, y)),
        ("wrightomega", &[x, y]) => xsf::wrightomega(c(x, y)),
        ("elliprc", &[xr, xi, yr, yi]) => xsf::elliprc(c(xr, xi), c(yr, yi)),
        ("elliprd", &[xr, xi, yr, yi, zr, zi]) => xsf::elliprd(c(xr, xi), c(yr, yi), c(zr, zi)),
        ("elliprf", &[xr, xi, yr, yi, zr, zi]) => xsf::elliprf(c(xr, xi), c(yr, yi), c(zr, zi)),
        ("elliprg", &[xr, xi, yr, yi, zr, zi]) => xsf::elliprg(c(xr, xi), c(yr, yi), c(zr, zi)),
        ("elliprj", &[xr, xi, yr, yi, zr, zi, pr, pi]) => {
            xsf::elliprj(c(xr, xi), c(yr, yi), c(zr, zi), c(pr, pi))
        },
        ("sinpi", &[x, y]) => xsf::sinpi(c(x, y)),
        ("cospi", &[x, y]) => xsf::cospi(c(x, y)),
        ("log1p", &[x, y]) => xsf::log1p(c(x, y)),
        ("expm1", &[x, y]) => xsf::expm1(c(x, y)),
        ("xlogy", &[xr, xi, yr, yi]) => xsf::xlogy(c(xr, xi), c(yr, yi)),
        ("xlog1py", &[xr, xi, yr, yi]) => xsf::xlog1py(c(xr, xi), c(yr, yi)),
        ("modified_fresnel_plus.0", &[x]) => xsf::modified_fresnel_plus(x).0,
        ("modified_fresnel_plus.1", &[x]) => xsf::modified_fresnel_plus(x).1,
        ("modified_fresnel_minus.0", &[x]) => xsf::modified_fresnel_minus(x).0,
        ("modified_fresnel_minus.1", &[x]) => xsf::modified_fresnel_minus(x).1,
        ("spin_sph_harm_y", &[s, n, m, t, p]) => xsf::spin_sph_harm_y(s as isize, n as usize, m as isize, t, p),
        ("sph_harm_y", &[n, m, t, p]) => xsf::sph_harm_y(n as usize, m as isize, t, p),
        ("sph_harm_y_all", &[n, m, t, p]) => nm(|n, m| xsf::sph_harm_y_all(n, m, t, p), n, m),
        ("cevalpoly", &[x, y, ref coeffs @ ..]) => xsf::cevalpoly(coeffs, c(x, y)),
        // order `n` of the orders `0, ..., n` (at least 1 if `n >= 0`)
        ("pbdn_seq.0", &[n, x, y]) => xsf::pbdn_seq(n as i32, c(x, y)).0[n.abs() as usize],
        ("pbdn_seq.1", &[n, x, y]) => xsf::pbdn_seq(n as i32, c(x, y)).1[n.abs() as usize],
        ("kelvin.0", &[x]) => xsf::kelvin(x)[0],
        ("kelvin.1", &[x]) => xsf::kelvin(x)[1],
        ("kelvin.2", &[x]) => xsf::kelvin(x)[2],
        ("kelvin.3", &[x]) => xsf::kelvin(x)[3],
        _ => eval_xsf_zeros_complex(f, a),
    })
}

/// Complex zeros: element `k` (from 1); `c` is 1 for the complex zeros, and 0 for the real ones
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn eval_xsf_zeros_complex(f: &str, a: &[f64]) -> Option<Call> {
    const N: usize = ZEROS_N;
    resolve!(complex; match (f, a) {
        ("bessel_y0_zeros.0", &[c, k]) => kth(&xsf::bessel_y0_zeros::<N>(c != 0.0)[0], k),
        ("bessel_y0_zeros.1", &[c, k]) => kth(&xsf::bessel_y0_zeros::<N>(c != 0.0)[1], k),
        ("bessel_y1_zeros.0", &[c, k]) => kth(&xsf::bessel_y1_zeros::<N>(c != 0.0)[0], k),
        ("bessel_y1_zeros.1", &[c, k]) => kth(&xsf::bessel_y1_zeros::<N>(c != 0.0)[1], k),
        ("bessel_y1_prime_zeros.0", &[c, k]) => {
            kth(&xsf::bessel_y1_prime_zeros::<N>(c != 0.0)[0], k)
        },
        ("bessel_y1_prime_zeros.1", &[c, k]) => {
            kth(&xsf::bessel_y1_prime_zeros::<N>(c != 0.0)[1], k)
        },
        ("erf_zeros", &[k]) => kth(&xsf::erf_zeros::<N>(), k),
        // zero `k` of the first `k` zeros
        ("fresnel_zeros.0", &[k]) => kth(&xsf::fresnel_s_zeros(k as usize), k),
        ("fresnel_zeros.1", &[k]) => kth(&xsf::fresnel_c_zeros(k as usize), k),
        _ => None,
    })
}

fn eval_std(f: &str, a: &[f64]) -> Option<Call> {
    resolve!(real; match (f, a) {
        ("expm1", &[x]) => x.exp_m1(),
        ("log1p", &[x]) => x.ln_1p(),
        ("cbrt", &[x]) => x.cbrt(),
        ("exp2", &[x]) => x.exp2(),
        _ => None,
    })
}

fn main() {
    let mut argv = std::env::args().skip(1);
    let evals = match argv.next().as_deref() {
        Some("xsf") => (eval_xsf as Eval, Some(eval_xsf_complex as Eval)),
        Some("std") => (eval_std as Eval, None),
        _ => panic!("usage: xsf-accuracy {{xsf|std}} [time [N]] < INPUT > OUTPUT"),
    };
    let time = argv.next().as_deref() == Some("time");
    let repeat_arg = if time { argv.next() } else { None };
    let repeats = repeat_arg.map_or(1, |n| {
        n.parse::<NonZeroUsize>()
            .expect("N must be a positive integer")
            .get()
    });
    let mut out = BufWriter::new(io::stdout().lock());
    let mut calls = Vec::new();
    let mut args = Vec::new();
    for line in io::stdin().lock().lines() {
        let line = line.unwrap();
        let mut it = line.split_whitespace();
        let f = it.next().unwrap();
        args.clear();
        args.extend(it.map(|s| s.parse::<f64>().unwrap()));
        let call = (evals.0)(f, &args)
            .or_else(|| evals.1.and_then(|eval| eval(f, &args)))
            .unwrap_or_else(|| panic!("unknown function: {line}"));
        if time {
            calls.push((call, std::mem::take(&mut args)));
        } else {
            let Complex { re, im } = call.run(&args);
            if call.cplx {
                writeln!(out, "{re:?} {im:?}").unwrap();
            } else if im != 0.0 {
                writeln!(out, "None").unwrap();
            } else {
                writeln!(out, "{re:?}").unwrap();
            }
        }
    }
    if time {
        let start = Instant::now();
        for _ in 0..repeats {
            for (call, args) in &calls {
                let Complex { re, im } = call.run(args);
                // Match the C++ harness's scalar sink.
                black_box(re + im);
            }
        }
        writeln!(out, "{}", start.elapsed().as_secs_f64()).unwrap();
    }
}
