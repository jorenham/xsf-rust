//! Complex overloads on the real axis, e.g. Re gamma(x + 0i) = gamma(x) and Im gamma(x + 0i) = 0

use num_complex::{Complex64, c64};
use proptest::prelude::*;

use super::strategies::{moderate, nonnegative, unit};

/// Relative tolerance between the real and complex overloads
const TOL: f64 = 1e-12;

/// The real values that are checked, away from the overflow and underflow thresholds
const SIZES: std::ops::RangeInclusive<f64> = 1e-290..=1e300;

/// Relative step `sqrt(EPSILON)` of the central difference for `x f'(x)`
const STEP: f64 = 1.0 / (1_u64 << (f64::MANTISSA_DIGITS / 2)) as f64;

/// Values `f(x)`, `f(x + 0i)`, `f((1 - STEP) x)` and `f((1 + STEP) x)`, and the tolerance of the
/// imaginary parts
type Values<R, C> = (R, C, R, R, f64);

/// `Re c` within `TOL` relative to the larger of `|r|` and `|x f'(x)|`, so that the rounding of `x`
/// adds at most `TOL` next to a zero, but within `|r| / 2` next to a pole, and `Im c` within
/// `im_tol` relative to `r`, for `r` in `SIZES`
fn close<R: AsRef<[f64]>, C: AsRef<[Complex64]>>(
    (real, complex, lo, hi, im_tol): Values<R, C>,
) -> Result<(), TestCaseError> {
    let (real, complex) = (real.as_ref(), complex.as_ref());
    prop_assert_eq!(real.len(), complex.len());
    let neighbours = lo.as_ref().iter().zip(hi.as_ref());
    for ((&r, &c), (&lo, &hi)) in real.iter().zip(complex).zip(neighbours) {
        let size = r.abs();
        let slope = (hi - lo).abs() / (2.0 * STEP);
        // `f64::max` ignores a NaN difference across a cut
        let re_tol = (TOL * size.max(slope)).min(size / 2.0);
        if SIZES.contains(&size) {
            let close = (c.re - r).abs() <= re_tol && c.im.abs() <= im_tol * size;
            prop_assert!(close, "{r:e} != {c:e}");
        }
    }
    Ok(())
}

/// `property!(close, ...)` that evaluates `$call` with `$z(t)` as `t`, as `t + 0i`, and as `t`
/// scaled by `1 -+ STEP`, skips (rather than rejects) the inputs where `$skip` holds, and allows
/// imaginary parts up to `TOL` where `$inexact_im` holds, or else none
macro_rules! real_axis {
    ($name:ident($($arg:tt)+) $(unless $skip:expr)? => |$z:ident| $call:expr) => {
        real_axis!($name($($arg)+) $(unless $skip)?, inexact_im if false => |$z| $call);
    };
    (
        $name:ident($($arg:ident $(in $strategy:expr)?),+)
            $(unless $skip:expr)?, inexact_im if $inexact_im:expr => |$z:ident| $call:expr
    ) => {
        property!(close, $name($($arg $(in $strategy)?),+) => {
            $(if $skip {
                return Ok(());
            })?
            let real = |scale: f64| {
                let $z = |t: f64| t * scale;
                $call
            };
            let complex = {
                let $z = |t: f64| c64(t, 0.0);
                $call
            };
            let im_tol = if $inexact_im { TOL } else { 0.0 };
            (real(1.0), complex, real(1.0 - STEP), real(1.0 + STEP), im_tol)
        });
    };
}

real_axis!(airy(x) => |z| xsf::airy(z(x)));

real_axis!(gamma(x) => |z| [xsf::gamma(z(x))]);
real_axis!(loggamma(x) => |z| [xsf::loggamma(z(x))]);
real_axis!(rgamma(x) => |z| [xsf::rgamma(z(x))]);
real_axis!(digamma(x) => |z| [xsf::digamma(z(x))]);
real_axis!(trigamma(x) => |z| [xsf::trigamma(z(x))]);

real_axis!(erf(x) => |z| [xsf::erf(z(x))]);
real_axis!(erfc(x) => |z| [xsf::erfc(z(x))]);
real_axis!(erfcx(x) => |z| [xsf::erfcx(z(x))]);
real_axis!(erfi(x) => |z| [xsf::erfi(z(x))]);
real_axis!(dawsn(x) => |z| [xsf::dawsn(z(x))]);
real_axis!(ndtr(x) => |z| [xsf::ndtr(z(x))]);
real_axis!(log_ndtr(x) => |z| [xsf::log_ndtr(z(x))]);

/// The inaccurate series of the complex `exp1` on the real axis (#3598)
fn known_exp1(x: f64) -> bool {
    (2.97..5.0).contains(&x)
}

real_axis!(exp1(x) unless known_exp1(x) => |z| [xsf::exp1(z(x))]);
// expi(x) = -exp1(-x)
real_axis!(expi(x) unless known_exp1(-x) => |z| [xsf::expi(z(x))]);
real_axis!(expm1(x) => |z| [xsf::expm1(z(x))]);
real_axis!(log1p(x) => |z| [xsf::log1p(z(x))]);
real_axis!(xlogy(x, y) => |z| [xsf::xlogy(z(x), z(y))]);
real_axis!(xlog1py(x, y) => |z| [xsf::xlog1py(z(x), z(y))]);
real_axis!(sinpi(x) => |z| [xsf::sinpi(z(x))]);
real_axis!(cospi(x) => |z| [xsf::cospi(z(x))]);
// On the negative axis, the cut of Ci and Chi, the real overloads give the real part.
real_axis!(sici(x in nonnegative()) => |z| {
    let (si, ci) = xsf::sici(z(x));
    [si, ci]
});
real_axis!(shichi(x in nonnegative()) => |z| {
    let (shi, chi) = xsf::shichi(z(x));
    [shi, chi]
});
real_axis!(spence(x) => |z| [xsf::spence(z(x))]);
real_axis!(wrightomega(x) => |z| [xsf::wrightomega(z(x))]);

real_axis!(riemann_zeta(x) => |z| [xsf::riemann_zeta(z(x))]);
real_axis!(zeta(x, q) => |z| [xsf::zeta(z(x), q)]);
real_axis!(polylog(s in moderate(), x) => |z| [xsf::polylog(s, z(x))]);

real_axis!(hyp0f0(x) => |z| [xsf::hyp0f0(z(x))]);
// For x > 1, the complex (1 - x)^-a at an integer a has a rounding error in the imaginary part.
real_axis!(hyp1f0(a in moderate(), x), inexact_im if x > 1.0 => |z| [xsf::hyp1f0(a, z(x))]);

real_axis!(bessel_i(v in moderate(), x) => |z| [xsf::bessel_i(v, z(x))]);
// For x < 0, the complex reflection with exp(i pi v) at an integer v has a rounding error in the
// imaginary part.
real_axis!(
    bessel_i_seq(v in moderate(), x), inexact_im if x < 0.0
        => |z| xsf::bessel_i_seq::<8, _>(v, z(x))
);
real_axis!(bessel_k(v in moderate(), x) => |z| [xsf::bessel_k(v, z(x))]);
real_axis!(bessel_ke(v in moderate(), x) => |z| [xsf::bessel_ke(v, z(x))]);
real_axis!(
    bessel_k_prime(v in moderate(), x, n in 1..4_u32) => |z| [xsf::bessel_k_prime(v, z(x), n)]
);
real_axis!(bessel_k_seq(v in moderate(), x) => |z| xsf::bessel_k_seq::<8, _>(v, z(x)));
real_axis!(bessel_ke_seq(v in moderate(), x) => |z| xsf::bessel_ke_seq::<8, _>(v, z(x)));

real_axis!(sph_bessel_y(n in 0..200_i64, x) => |z| [xsf::sph_bessel_y(n, z(x))]);
real_axis!(sph_bessel_y_prime(n in 0..200_i64, x) => |z| [xsf::sph_bessel_y_prime(n, z(x))]);
real_axis!(sph_bessel_k(n in 0..200_i64, x) => |z| [xsf::sph_bessel_k(n, z(x))]);
real_axis!(sph_bessel_k_prime(n in 0..200_i64, x) => |z| [xsf::sph_bessel_k_prime(n, z(x))]);

real_axis!(elliprc(x, y) => |z| [xsf::elliprc(z(x), z(y))]);
real_axis!(elliprd(x, y, w) => |z| [xsf::elliprd(z(x), z(y), z(w))]);
real_axis!(elliprf(x, y, w) => |z| [xsf::elliprf(z(x), z(y), z(w))]);
real_axis!(elliprg(x, y, w) => |z| [xsf::elliprg(z(x), z(y), z(w))]);
real_axis!(elliprj(x, y, w, p) => |z| [xsf::elliprj(z(x), z(y), z(w), z(p))]);

real_axis!(jacobi_theta_1(x, q in unit()) => |z| [xsf::jacobi_theta::<1, _>(z(x), z(q))]);
real_axis!(jacobi_theta_2(x, q in unit()) => |z| [xsf::jacobi_theta::<2, _>(z(x), z(q))]);
real_axis!(
    jacobi_theta_3(x, q in prop_oneof![unit(), unit().prop_map(|q| -q)])
        => |z| [xsf::jacobi_theta::<3, _>(z(x), z(q))]
);
real_axis!(
    jacobi_theta_4(x, q in prop_oneof![unit(), unit().prop_map(|q| -q)])
        => |z| [xsf::jacobi_theta::<4, _>(z(x), z(q))]
);

real_axis!(legendre_p(n in 0..200_i32, x) => |z| [xsf::legendre_p(n, z(x))]);
real_axis!(legendre_p_all(n in 0..200_usize, x) => |z| xsf::legendre_p_all(n, z(x)));
real_axis!(
    sph_legendre_p_all(n in 0..50_usize, m in 0..50_usize, x)
        => |z| xsf::sph_legendre_p_all(n, m, z(x))
);
real_axis!(
    assoc_legendre_p_all(n in 0..50_usize, m in 0..50_usize, x)
        => |z| xsf::assoc_legendre_p_all(n, m, z(x))
);
real_axis!(
    assoc_legendre_p_norm(n in 0..200_i32, m in -200..200_i32, x)
        => |z| [xsf::assoc_legendre_p_norm(n, m, z(x))]
);
real_axis!(
    assoc_legendre_p_norm_all(n in 0..50_usize, m in 0..50_usize, x)
        => |z| xsf::assoc_legendre_p_norm_all(n, m, z(x))
);
real_axis!(assoc_legendre_q_all(n in 0..50_usize, m in 0..50_usize, x) => |z| {
    let (q, dq) = xsf::assoc_legendre_q_all(n, m, z(x));
    [q.as_ref(), dq.as_ref()].concat()
});
