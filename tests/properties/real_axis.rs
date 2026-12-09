//! Complex overloads on the real axis, e.g. Re gamma(x + 0i) = gamma(x) and Im gamma(x + 0i) = 0

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use num_complex::{Complex64, c64};
use proptest::prelude::*;

use super::strategies::{moderate, nonnegative, unit};

/// Relative tolerance between the real and complex overloads
const TOL: f64 = 1e-12;

/// The real values that are checked, away from the overflow and underflow thresholds
const SIZES: std::ops::RangeInclusive<f64> = 1e-290..=1e300;

/// Relative step `sqrt(EPSILON)` of the central difference for `x f'(x)`
const STEP: f64 = 1.0 / (1_u64 << (f64::MANTISSA_DIGITS / 2)) as f64;

/// The imaginary parts allowed on the real axis
#[derive(Clone, Copy)]
enum Im {
    /// None
    Zero,
    /// Within `TOL` relative to the real part
    Rounded,
    /// Within the tolerance of the real part, as for a rounded phase, whose error scales with the
    /// envelope `|x f'(x)|` next to the zeros of an oscillating function
    Phase,
}

/// Values `f(x)`, `f(x + 0i)`, `f((1 - STEP) x)` and `f((1 + STEP) x)`, and the imaginary parts
/// allowed
type Values<R, C> = (R, C, R, R, Im);

/// `Re c` within `TOL` relative to the larger of `|r|` and `|x f'(x)|`, so that the rounding of `x`
/// adds at most `TOL` next to a zero, but within `|r| / 2` next to a pole, and `Im c` as allowed by
/// `im`, for `r` in `SIZES`
fn close<R: AsRef<[f64]>, C: AsRef<[Complex64]>>(
    (real, complex, lo, hi, im): Values<R, C>,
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
            let im_tol = match im {
                Im::Zero => 0.0,
                Im::Rounded => TOL * size,
                Im::Phase => re_tol,
            };
            let close = (c.re - r).abs() <= re_tol && c.im.abs() <= im_tol;
            prop_assert!(close, "{r:e} != {c:e}");
        }
    }
    Ok(())
}

/// `property!(close, ...)` that evaluates `$call` with `$z(t)` as `t`, as `t + 0i`, and as `t`
/// scaled by `1 -+ STEP`, skips (rather than rejects) the inputs where `$skip` holds, and allows
/// the imaginary parts `Im::$im` where `$allowed` holds, or else none
macro_rules! real_axis {
    (
        $name:ident($($arg:ident $(in $strategy:expr)?),+)
            $(unless $skip:expr)? $(, $im:ident if $allowed:expr)? => |$z:ident| $call:expr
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
            let im = Im::Zero;
            $(let im = if $allowed { Im::$im } else { im };)?
            (real(1.0), complex, real(1.0 - STEP), real(1.0 + STEP), im)
        });
    };
}

/// `values` with NaN, which `close` skips, at the indices where `known` holds
fn hide<T: From<f64>, const N: usize>(mut values: [T; N], known: impl Fn(usize) -> bool) -> [T; N] {
    for (i, value) in values.iter_mut().enumerate() {
        if known(i) {
            *value = T::from(f64::NAN);
        }
    }
    values
}

/// The argument limit of AMOS, past which it returns NaN as all significance is lost
const AMOS_MAX: f64 = 0.5 / f64::EPSILON;

/// The underflow threshold of AMOS, below which it flushes results to 0
const AMOS_TINY: f64 = 1e3 * f64::MIN_POSITIVE / f64::EPSILON;

/// About the overflow threshold `exp(elim)` of AMOS, with `elim` about `ln(1e-3 2^1021)`
const AMOS_HUGE: f64 = 1e-3 / (2.0 * f64::MIN_POSITIVE);

real_axis!(airy(x) => |z| xsf::airy(z(x)));

// Past the limit `x = AMOS_MAX^(2/3)` of AMOS, all values are NaN, and past the loss of
// significance flagged by AMOS at `x = (i32::MAX / 2)^(1/3)`, the complex Bi and Bi' lose digits
// (#3617). The negative axis does not use AMOS.
real_axis!(airy_scaled(x) unless x > AMOS_MAX.powf(2.0 / 3.0) => |z| {
    let bi_loses_digits = x > f64::from(i32::MAX / 2).cbrt();
    hide(xsf::airy_scaled(z(x)), |i| i >= 2 && bi_loses_digits)
});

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

/// The complex `fresnel` rounds the phase `pi x^2 / 2` three times by `EPSILON / 2`, which moves
/// `C` and `S` near 1/2 by up to `1.5 |x| EPSILON` relative, so the error can exceed `TOL` from
/// `|x| = TOL / EPSILON` until even an arbitrary phase changes the asymptotic correction, below
/// `1 / (pi |x|)`, by at most `TOL / 2`, and is NaN once the phase overflows (#3616)
fn known_fresnel(x: f64) -> bool {
    let (real, complex) = (xsf::fresnel(x), xsf::fresnel(c64(x, 0.0)));
    let x = x.abs();
    if x > (f64::MAX / FRAC_PI_2).sqrt() {
        return complex.0.is_nan() && complex.1.is_nan();
    }
    // An arbitrary phase moves the asymptotic correction by at most `2 / (pi |x|)`.
    let rounded = |r: f64, c: Complex64| {
        let bound = (1.5 * x * f64::EPSILON * r.abs()).min(2.0 / (PI * x));
        c.im == 0.0 && (c.re - r).abs() <= bound + 4.0 * f64::EPSILON * r.abs()
    };
    (TOL / f64::EPSILON..4.0 / (PI * TOL)).contains(&x)
        && rounded(real.0, complex.0)
        && rounded(real.1, complex.1)
}

real_axis!(fresnel(x) unless known_fresnel(x) => |z| {
    let (s, c) = xsf::fresnel(z(x));
    [s, c]
});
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
real_axis!(hyp1f0(a in moderate(), x), Rounded if x > 1.0 => |z| [xsf::hyp1f0(a, z(x))]);
// For x < 0, the complex 0F1 is the AMOS J, see `bessel_j`.
real_axis!(hyp0f1(b in moderate(), x), Phase if x < 0.0 => |z| [xsf::hyp0f1(b, z(x))]);

/// A non-finite `c` at a non-integer `v < 0`, where the reflection from `-v` needs the `term(-v)`
/// that AMOS overflows (#3623)
fn known_reflection(c: Complex64, v: f64, term: impl FnOnce(f64) -> f64) -> bool {
    !c.is_finite() && v < 0.0 && v.fract() != 0.0 && term(-v).abs() > AMOS_HUGE
}

/// `c` from `J_v(x + 0i)` that needs `Y_-v(x)`
fn known_bessel_j(c: Complex64, v: f64, x: f64) -> bool {
    known_reflection(c, v, |v| xsf::bessel_y(v, x))
}

/// `known_bessel_j`, or a zero `c` where `J_v(x)` is below `AMOS_TINY`, which AMOS flushes to 0,
/// and only the unscaled `bessel_j` recovers (#3600)
fn known_bessel_je(c: Complex64, v: f64, x: f64) -> bool {
    known_bessel_j(c, v, x) || c == c64(0.0, 0.0) && xsf::bessel_je(v, x).abs() < AMOS_TINY
}

/// `c` from `e^-|x| I_v(x + 0i)` that needs `K_-v(x)` and the seed `K_(frac(-v) + 1)(x)` of its
/// recurrence
fn known_bessel_ie(c: Complex64, v: f64, x: f64) -> bool {
    known_reflection(c, v, |v| xsf::bessel_ke(v.min(v.fract() + 1.0), x))
}

/// The orders `v - n, v - n + 2, ..., v + n` of the `n`th derivative
fn prime_orders(v: f64, n: u32) -> impl Iterator<Item = f64> {
    (0..=n).map(move |k| v - (f64::from(n) - 2.0 * f64::from(k)))
}

// AMOS computes J_v(x) as exp(i pi v / 2) I_v(-ix), with a rounding error in the imaginary part.
real_axis!(
    bessel_j(v in moderate(), x)
        unless x.abs() > AMOS_MAX || known_bessel_j(xsf::bessel_j(v, c64(x, 0.0)), v, x),
        Phase if true
        => |z| [xsf::bessel_j(v, z(x))]
);
real_axis!(
    bessel_je(v in moderate(), x)
        unless x.abs() > AMOS_MAX || known_bessel_je(xsf::bessel_je(v, c64(x, 0.0)), v, x),
        Phase if true
        => |z| [xsf::bessel_je(v, z(x))]
);
// For v < 0, the reflection carries the rounding error in the imaginary part of J.
real_axis!(
    bessel_y(v in moderate(), x) unless x.abs() > AMOS_MAX, Phase if v < 0.0
        => |z| [xsf::bessel_y(v, z(x))]
);
real_axis!(
    bessel_ye(v in moderate(), x) unless x.abs() > AMOS_MAX, Phase if v < 0.0
        => |z| [xsf::bessel_ye(v, z(x))]
);
real_axis!(bessel_i(v in moderate(), x) => |z| [xsf::bessel_i(v, z(x))]);
real_axis!(
    bessel_ie(v in moderate(), x) unless known_bessel_ie(xsf::bessel_ie(v, c64(x, 0.0)), v, x)
        => |z| [xsf::bessel_ie(v, z(x))]
);
// For x < 0, the complex reflection with exp(i pi v) at an integer v has a rounding error in the
// imaginary part.
real_axis!(
    bessel_i_seq(v in moderate(), x), Rounded if x < 0.0
        => |z| xsf::bessel_i_seq::<8, _>(v, z(x))
);
// As for `bessel_i_seq`.
real_axis!(bessel_ie_seq(v in moderate(), x), Rounded if x < 0.0 => |z| {
    let c = xsf::bessel_ie_seq::<8, _>(v, c64(x, 0.0));
    hide(xsf::bessel_ie_seq::<8, _>(v, z(x)), |i| known_bessel_ie(c[i], v + i as f64, x))
});
real_axis!(bessel_k(v in moderate(), x) => |z| [xsf::bessel_k(v, z(x))]);
real_axis!(bessel_ke(v in moderate(), x) => |z| [xsf::bessel_ke(v, z(x))]);
// As for `bessel_j` and `bessel_y`, with the orders v - n to v + n.
real_axis!(
    bessel_j_prime(v in moderate(), x, n in 1..4_u32)
        unless x.abs() > AMOS_MAX || {
            let c = xsf::bessel_j_prime(v, c64(x, 0.0), n);
            prime_orders(v, n).any(|v| known_bessel_j(c, v, x))
        },
        Phase if true
        => |z| [xsf::bessel_j_prime(v, z(x), n)]
);
real_axis!(
    bessel_y_prime(v in moderate(), x, n in 1..4_u32)
        unless x.abs() > AMOS_MAX, Phase if v < f64::from(n)
        => |z| [xsf::bessel_y_prime(v, z(x), n)]
);
real_axis!(
    bessel_i_prime(v in moderate(), x, n in 1..4_u32)
        unless {
            let c = xsf::bessel_i_prime(v, c64(x, 0.0), n);
            prime_orders(v, n).any(|v| known_reflection(c, v, |v| xsf::bessel_k(v, x)))
        }
        => |z| [xsf::bessel_i_prime(v, z(x), n)]
);
real_axis!(
    bessel_k_prime(v in moderate(), x, n in 1..4_u32) => |z| [xsf::bessel_k_prime(v, z(x), n)]
);
// As for `bessel_j` and `bessel_y`.
real_axis!(bessel_j_seq(v in moderate(), x) unless x.abs() > AMOS_MAX, Phase if true => |z| {
    let c = xsf::bessel_j_seq::<8, _>(v, c64(x, 0.0));
    hide(xsf::bessel_j_seq::<8, _>(v, z(x)), |i| known_bessel_j(c[i], v + i as f64, x))
});
real_axis!(bessel_je_seq(v in moderate(), x) unless x.abs() > AMOS_MAX, Phase if true => |z| {
    let c = xsf::bessel_je_seq::<8, _>(v, c64(x, 0.0));
    hide(xsf::bessel_je_seq::<8, _>(v, z(x)), |i| known_bessel_je(c[i], v + i as f64, x))
});
real_axis!(
    bessel_y_seq(v in moderate(), x) unless x.abs() > AMOS_MAX, Phase if v < 0.0
        => |z| xsf::bessel_y_seq::<8, _>(v, z(x))
);
real_axis!(
    bessel_ye_seq(v in moderate(), x) unless x.abs() > AMOS_MAX, Phase if v < 0.0
        => |z| xsf::bessel_ye_seq::<8, _>(v, z(x))
);
real_axis!(bessel_k_seq(v in moderate(), x) => |z| xsf::bessel_k_seq::<8, _>(v, z(x)));
real_axis!(bessel_ke_seq(v in moderate(), x) => |z| xsf::bessel_ke_seq::<8, _>(v, z(x)));

/// A zero or non-finite `c` from the complex `j_n(x)` or `i_n(x)` whose real `value` is
/// `sqrt(pi / 2x)` times `J_(n + 1/2)(x)` or `I_(n + 1/2)(x)`, where that factor overflows, or AMOS
/// flushes the cylindrical function to 0 (#3622)
fn known_sph_bessel(c: Complex64, x: f64, value: f64) -> bool {
    let factor = FRAC_PI_2 / x.abs();
    x != 0.0
        && (c == c64(0.0, 0.0) || !c.is_finite())
        && (factor.is_infinite() || value.abs() / factor.sqrt() < AMOS_TINY)
}

real_axis!(
    sph_bessel_j(n in 0..200_i64, x)
        unless known_sph_bessel(xsf::sph_bessel_j(n, c64(x, 0.0)), x, xsf::sph_bessel_j(n, x))
        => |z| [xsf::sph_bessel_j(n, z(x))]
);
/// `known_sph_bessel` for `f_n'` from `f_(n - 1)` and `f_n`, which AMOS flushes first
/// (DLMF 10.51.2, 10.51.5), or `f_1` for `n = 0`, except for the series of `f_n'` at tiny `x`,
/// which bypasses AMOS
fn known_sph_bessel_prime(c: Complex64, n: i64, x: f64, value: f64) -> bool {
    let series = n >= 1 && x.abs() < 1.0 && x * x < (n as f64 + 0.5) * f64::EPSILON;
    !series && known_sph_bessel(c, x, value)
}

real_axis!(
    sph_bessel_j_prime(n in 0..200_i64, x)
        unless {
            let c = xsf::sph_bessel_j_prime(n, c64(x, 0.0));
            known_sph_bessel_prime(c, n, x, xsf::sph_bessel_j(n.max(1), x))
        }
        => |z| [xsf::sph_bessel_j_prime(n, z(x))]
);
real_axis!(sph_bessel_y(n in 0..200_i64, x) => |z| [xsf::sph_bessel_y(n, z(x))]);
real_axis!(sph_bessel_y_prime(n in 0..200_i64, x) => |z| [xsf::sph_bessel_y_prime(n, z(x))]);
real_axis!(
    sph_bessel_i(n in 0..200_i64, x)
        unless known_sph_bessel(xsf::sph_bessel_i(n, c64(x, 0.0)), x, xsf::sph_bessel_i(n, x))
        => |z| [xsf::sph_bessel_i(n, z(x))]
);
real_axis!(
    sph_bessel_i_prime(n in 0..200_i64, x)
        unless {
            let c = xsf::sph_bessel_i_prime(n, c64(x, 0.0));
            known_sph_bessel_prime(c, n, x, xsf::sph_bessel_i(n.max(1), x))
        }
        => |z| [xsf::sph_bessel_i_prime(n, z(x))]
);
real_axis!(sph_bessel_k(n in 0..200_i64, x) => |z| [xsf::sph_bessel_k(n, z(x))]);
real_axis!(sph_bessel_k_prime(n in 0..200_i64, x) => |z| [xsf::sph_bessel_k_prime(n, z(x))]);

/// The complex `ellipj` is all NaN where it cannot bound the error of its reduction of a large `u`
/// by quarter periods, which takes `|u| > 2 pi / EPSILON` and `0 < m < 1`
fn known_ellipj(u: f64, m: f64) -> bool {
    let (sn, cn, dn, ph) = xsf::ellipj(c64(u, 0.0), m);
    u.abs() > TAU / f64::EPSILON
        && 0.0 < m
        && m < 1.0
        && [sn, cn, dn, ph].iter().all(|c| c.is_nan())
}

real_axis!(ellipj(x, m in unit()) unless known_ellipj(x, m) => |z| {
    let (sn, cn, dn, ph) = xsf::ellipj(z(x), m);
    [sn, cn, dn, ph]
});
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

/// Large `n` and `m` near `x = 0`, where the real recurrence in the degree passes an overflowing
/// degree, and the complex one gives NaN (#3624)
fn known_assoc_legendre_p(n: i32, m: i32, x: f64) -> bool {
    xsf::assoc_legendre_p(n, m, c64(x, 0.0)).is_nan()
        && (m.abs()..=n).any(|k| xsf::assoc_legendre_p(k, m, x).is_infinite())
}

real_axis!(
    assoc_legendre_p(n in 0..200_i32, m in -200..200_i32, x)
        unless known_assoc_legendre_p(n, m, x)
        => |z| [xsf::assoc_legendre_p(n, m, z(x))]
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
