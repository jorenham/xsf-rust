//! The Mathieu functions are translated into pure Rust from `xsf/cpu/mathieu_legacy.h`
//! (scipy/xsf@b1eb270).
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.
//!
//! Unlike in xsf, the characteristic values are NaN instead of 0 if `q` is NaN and `m > 12`, as
//! the `double` -> `int` conversion saturates.
//!
//! `mathieu_ce` and `mathieu_se` are `mathieu_cem` and `mathieu_sem` of an angle in radians, unlike
//! in SciPy, which computes them with the newer `xsf/mathieu.h` (that needs an eigensolver).

use core::f64::consts::{FRAC_PI_2, PI};

use num_traits::ToPrimitive;

use crate::utils::{I32_MAX, neg_one_pow};
use crate::xsf::specfun::{Status, cva2, fcoef as specfun_fcoef, mtu0, mtu12};

/* Mathieu functions */
/* Characteristic values */
fn cem_cva(m: f64, q: f64) -> f64 {
    let mut kd = 1;

    // Unlike in xsf, also NaN if `m` doesn't fit in `int`
    if (m < 0.0) || (m != m.floor()) || (m > I32_MAX) {
        return f64::NAN;
    }
    let int_m = m as i32;
    if q < 0.0 {
        /* https://dlmf.nist.gov/28.2#E26 */
        if int_m % 2 == 0 {
            return cem_cva(m, -q);
        }
        return sem_cva(m, -q);
    }

    if int_m % 2 != 0 {
        kd = 2;
    }
    cva2(kd, int_m, q)
}

fn sem_cva(m: f64, q: f64) -> f64 {
    let mut kd = 4;

    // Unlike in xsf, also NaN if `m` doesn't fit in `int`
    if (m <= 0.0) || (m != m.floor()) || (m > I32_MAX) {
        return f64::NAN;
    }
    let int_m = m as i32;
    if q < 0.0 {
        /* https://dlmf.nist.gov/28.2#E26 */
        if int_m % 2 == 0 {
            return sem_cva(m, -q);
        }
        return cem_cva(m, -q);
    }
    if int_m % 2 != 0 {
        kd = 3;
    }
    cva2(kd, int_m, q)
}

/* Mathieu functions */
/// The unit of the angle `x` of `cem` and `sem`, as xsf's `AngleUnitPolicy`
#[derive(Clone, Copy)]
enum AngleUnit {
    Degrees,
    Radians,
}

impl AngleUnit {
    fn to_radians(self, x: f64) -> f64 {
        match self {
            // Unlike in xsf, the f64 π / 180 (xsf has 15 digits)
            Self::Degrees => x.to_radians(),
            Self::Radians => x,
        }
    }

    fn quarter_turn(self) -> f64 {
        match self {
            Self::Degrees => 90.0,
            Self::Radians => FRAC_PI_2,
        }
    }
}

fn cem(m: f64, q: f64, x: f64, unit: AngleUnit) -> (f64, f64) {
    let kf = 1;
    let (mut csf, mut csd) = (0.0, 0.0);
    if (m < 0.0) || (m != m.floor()) {
        return (f64::NAN, f64::NAN);
    }
    let int_m = m as i32;
    if q < 0.0 {
        /* https://dlmf.nist.gov/28.2#E34 */
        let sgn = neg_one_pow(int_m / 2);
        let (f, d) = if int_m % 2 == 0 {
            cem(m, -q, unit.quarter_turn() - x, unit)
        } else {
            sem(m, -q, unit.quarter_turn() - x, unit)
        };
        return (sgn * f, -sgn * d);
    }
    let status = mtu0(kf, int_m, q, unit.to_radians(x), &mut csf, &mut csd);
    if status != Status::Ok {
        return (f64::NAN, f64::NAN);
    }
    (csf, csd)
}

fn sem(m: f64, q: f64, x: f64, unit: AngleUnit) -> (f64, f64) {
    let kf = 2;
    let (mut csf, mut csd) = (0.0, 0.0);
    if (m < 0.0) || (m != m.floor()) {
        return (f64::NAN, f64::NAN);
    }
    let int_m = m as i32;
    if int_m == 0 {
        return (0.0, 0.0);
    }
    if q < 0.0 {
        /* https://dlmf.nist.gov/28.2#E34 */
        let (sgn, (f, d)) = if int_m % 2 == 0 {
            (-neg_one_pow(int_m / 2), sem(m, -q, unit.quarter_turn() - x, unit))
        } else {
            (neg_one_pow(int_m / 2), cem(m, -q, unit.quarter_turn() - x, unit))
        };
        return (sgn * f, -sgn * d);
    }
    let status = mtu0(kf, int_m, q, unit.to_radians(x), &mut csf, &mut csd);
    if status != Status::Ok {
        return (f64::NAN, f64::NAN);
    }
    (csf, csd)
}

/// Unlike in xsf, the modified Mathieu functions share this implementation (xsf duplicates it),
/// with `kf = 1` for `mcm` and `kf = 2` for `msm`, and `kc` the kind.
fn mathieu_mod(kf: i32, kc: i32, m: u32, q: f64, x: f64) -> (f64, f64) {
    if mathieu_km_too_large(m, q) {
        // Unlike in xsf (scipy/xsf#312), NaN instead of indexing out of bounds if `km` overflows
        // `int`
        return (f64::NAN, f64::NAN);
    }

    let m = f64::from(m);
    let (mut f1r, mut d1r, mut f2r, mut d2r) = (0.0, 0.0, 0.0, 0.0);

    let m_min = if kf == 1 { 0.0 } else { 1.0 };
    if (m < m_min) || (m != m.floor()) || (q < 0.0) {
        return (f64::NAN, f64::NAN);
    }
    let int_m = m as i32;
    // Unlike in xsf, reflect the second kind at `x < -1` where possible, as the series in
    // `Y_n(sqrt(q) exp(x))` loses accuracy fast as `x` decreases. Before the turning point, where
    // the first kind is less accurate, reflect only if that series does not converge, and only the
    // outputs whose estimated truncation error exceeds the estimated error of the reflection.
    let reflect = kc == 2 && x < -1.0 && q > 0.0;
    let past = reflect && past_turning_point(kf, int_m, q, -x);
    let reflected = || mathieu_mod2_reflected(kf, int_m, q, -x, past);
    if past && let Some((pair, _)) = reflected() {
        return pair;
    }
    let status = mtu12(kf, kc, int_m, q, x, &mut f1r, &mut d1r, &mut f2r, &mut d2r);
    if reflect
        && let Status::Inexact([f2_err, d2_err]) = status
        && let Some(((y, dy), [y_err, dy_err])) = reflected()
    {
        return (if y_err < f2_err { y } else { f2r }, if dy_err < d2_err { dy } else { d2r });
    }
    if matches!(status, Status::NoMemory | Status::Other) {
        return (f64::NAN, f64::NAN);
    }
    if kc == 1 { (f1r, d1r) } else { (f2r, d2r) }
}

/// Whether `x` lies past the turning point `2 q cosh(2x) = a` of the modified Mathieu functions of
/// order `m` (`kf` as in `mathieu_mod`)
fn past_turning_point(kf: i32, m: i32, q: f64, x: f64) -> bool {
    let u = q.sqrt() * x.exp();
    let cva = if kf == 1 { cem_cva } else { sem_cva };
    // `2 q cosh(2x) = u^2 + (q / u)^2`; if `u^2` overflows, it passes the gate for finite `a`
    u * u + (q / u).powi(2) > cva(f64::from(m), q)
}

/// The second kind `Y2` (`kf` as in `mathieu_mod`) and its derivative at `-x`, for `x > 1`.
///
/// The first kind `Y1` is even (`kf = 1`) or odd (`kf = 2`) (DLMF 28.22.1-2), so
/// `Y2(-x) = alpha Y1(x) - s Y2(x)`, with `s = 1` or `-1` from the Wronskian
/// `W{Y1, Y2} = 2/pi` (DLMF 28.20.21), which at `x = 0` also gives `alpha = pi Y2(0) Y2'(0)`.
/// `past` tells whether `x` lies past the turning point. Before it, also returns estimated relative
/// errors of the outputs. `Some` only when both outputs are finite.
fn mathieu_mod2_reflected(
    kf: i32,
    m: i32,
    q: f64,
    x: f64,
    past: bool,
) -> Option<((f64, f64), [f64; 2])> {
    // `mtu12` sets all outputs to NaN on failure
    let at = |kc, x| {
        let (mut f1r, mut d1r, mut f2r, mut d2r) = (0.0, 0.0, 0.0, 0.0);
        let status = mtu12(kf, kc, m, q, x, &mut f1r, &mut d1r, &mut f2r, &mut d2r);
        ((f1r, d1r, f2r, d2r), status)
    };
    let ((_, _, f2r, d2r), status) = at(2, 0.0);
    // If the series is unconverged at the origin, e.g. as `jynb` left out Y orders, alpha can be
    // off by orders of magnitude. Then require the Wronskian Y1(0) Y2'(0) - Y1'(0) Y2(0) = 2/pi
    // (DLMF 28.20.21) to hold within a factor 2.
    if matches!(status, Status::Inexact(_)) {
        let ((f1r, d1r, _, _), _) = at(1, 0.0);
        let w = FRAC_PI_2 * (f1r * d2r - d1r * f2r);
        if !(0.5..2.0).contains(&w) {
            return None;
        }
    }
    let alpha = PI * f2r * d2r;
    let s = if kf == 1 { 1.0 } else { -1.0 };
    // Before the turning point, the first kind needs a call of its own, as `mtu12` continues it
    // from the origin only for kc = 1.
    let ((f1r, d1r, f2r, d2r), first) = if past {
        (at(3, x).0, Status::Ok)
    } else {
        let ((f1r, d1r, _, _), first) = at(1, x);
        let ((_, _, f2r, d2r), _) = at(2, x);
        ((f1r, d1r, f2r, d2r), first)
    };
    let (y, dy) = (alpha * f1r - s * f2r, s * d2r - alpha * d1r);
    // The residual of the Wronskian misses errors in Y1 along Y2, which the estimates of `mtu12`
    // for Y1 cover.
    let residual = (FRAC_PI_2 * (f1r * d2r - d1r * f2r) - 1.0).abs();
    let first = match first {
        Status::Inexact(errors) => errors,
        _ => [0.0; 2],
    };
    (y.is_finite() && dy.is_finite()).then_some(((y, dy), first.map(|e| e + residual)))
}

/// Characteristic value of even Mathieu functions
///
/// Corresponds to [`scipy.special.mathieu_a`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_a.html
///
/// # See also
/// - [`mathieu_b`]: Characteristic value of odd Mathieu functions
/// - [`mathieu_cem`]: Even Mathieu function
#[doc(alias = "cem_cva")]
#[must_use]
#[inline]
pub fn mathieu_a(m: u32, q: f64) -> f64 {
    cem_cva(f64::from(m), q)
}

/// Characteristic value of odd Mathieu functions
///
/// Corresponds to [`scipy.special.mathieu_b`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_b.html
///
/// # See also
/// - [`mathieu_a`]: Characteristic value of even Mathieu functions
/// - [`mathieu_sem`]: Odd Mathieu function
#[doc(alias = "sem_cva")]
#[must_use]
#[inline]
pub fn mathieu_b(m: u32, q: f64) -> f64 {
    sem_cva(f64::from(m), q)
}

/// Even Mathieu function and its derivative
///
/// Returns the even Mathieu function, $\mathrm{ce}_m(x,q)$, of order $m$ and parameter $q$
/// evaluated at $x$ (given in degrees).
/// Also returns the derivative with respect to $x$ of $\mathrm{ce}_m(x,q)$.
///
/// Corresponds to [`scipy.special.mathieu_cem`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_cem.html
///
/// # Arguments
/// - `m`: The order of the function
/// - `q`: The parameter of the function.
/// - `x`: Argument of the function, *given in degrees, not radians*
///
/// # Returns
/// - `y`: value of the function
/// - `yp`: Value of the derivative w.r.t. $x$ in radians
///
/// Both are NaN for $\abs{q}$ above about 2103, or $m > 65536$.
///
/// # See also
/// - [`mathieu_sem`]: Odd Mathieu function
/// - [`mathieu_ce`]: The same, of an angle in radians
/// - [`mathieu_a`]: Characteristic value of even Mathieu functions
#[doc(alias = "cem")]
#[must_use]
#[inline]
pub fn mathieu_cem(m: u32, q: f64, x: f64) -> (f64, f64) {
    mathieu_cem_in(AngleUnit::Degrees, m, q, x)
}

/// Odd Mathieu function and its derivative
///
/// Returns the odd Mathieu function, $\mathrm{se}_m(x,q)$, of order $m$ and parameter $q$
/// evaluated at $x$ (given in degrees).
/// Also returns the derivative with respect to $x$ of $\mathrm{se}_m(x,q)$.
///
/// Corresponds to [`scipy.special.mathieu_sem`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_sem.html
///
/// # Arguments
/// - `m`: The order of the function
/// - `q`: The parameter of the function.
/// - `x`: Argument of the function, *given in degrees, not radians*
///
/// # Returns
/// - `y`: value of the function
/// - `yp`: Value of the derivative w.r.t. $x$ in radians
///
/// Both are NaN for $m > 0$ and $\abs{q}$ above about 2103, or $m > 65536$.
///
/// # See also
/// - [`mathieu_cem`]: Even Mathieu function
/// - [`mathieu_se`]: The same, of an angle in radians
/// - [`mathieu_b`]: Characteristic value of odd Mathieu functions
#[doc(alias = "sem")]
#[must_use]
#[inline]
pub fn mathieu_sem(m: u32, q: f64, x: f64) -> (f64, f64) {
    mathieu_sem_in(AngleUnit::Degrees, m, q, x)
}

/// Even Mathieu function and its derivative, of an angle in radians
///
/// Returns the even Mathieu function, $\mathrm{ce}_m(x,q)$, of order $m$ and parameter $q$
/// evaluated at $x$ (in radians), and its derivative with respect to $x$.
///
/// Corresponds to [`scipy.special.mathieu_ce`][scipy].
///
/// [scipy]: https://scipy.github.io/devdocs/reference/generated/scipy.special.mathieu_ce.html
///
/// Both are NaN for $\abs{q}$ above about 2103, or $m > 65536$.
///
/// # See also
/// - [`mathieu_se`]: Odd Mathieu function
/// - [`mathieu_cem`]: The same, of an angle in degrees
/// - [`mathieu_a`]: Characteristic value of even Mathieu functions
#[must_use]
#[inline]
pub fn mathieu_ce(m: u32, q: f64, x: f64) -> (f64, f64) {
    mathieu_cem_in(AngleUnit::Radians, m, q, x)
}

/// Odd Mathieu function and its derivative, of an angle in radians
///
/// Returns the odd Mathieu function, $\mathrm{se}_m(x,q)$, of order $m$ and parameter $q$
/// evaluated at $x$ (in radians), and its derivative with respect to $x$.
///
/// Corresponds to [`scipy.special.mathieu_se`][scipy].
///
/// [scipy]: https://scipy.github.io/devdocs/reference/generated/scipy.special.mathieu_se.html
///
/// Both are NaN for $m > 0$ and $\abs{q}$ above about 2103, or $m > 65536$, and for an
/// infinite $q$, also if $m = 0$.
///
/// # See also
/// - [`mathieu_ce`]: Even Mathieu function
/// - [`mathieu_sem`]: The same, of an angle in degrees
/// - [`mathieu_b`]: Characteristic value of odd Mathieu functions
#[must_use]
#[inline]
pub fn mathieu_se(m: u32, q: f64, x: f64) -> (f64, f64) {
    // unlike `mathieu_sem`, NaN for `m = 0` too, as in SciPy
    if !q.is_finite() || x.is_nan() {
        return (f64::NAN, f64::NAN);
    }
    mathieu_sem_in(AngleUnit::Radians, m, q, x)
}

/// `cem`, or NaN if `m` or `q` is unsupported
fn mathieu_cem_in(unit: AngleUnit, m: u32, q: f64, x: f64) -> (f64, f64) {
    if mathieu_cem_sem_unsupported(m, q) {
        return (f64::NAN, f64::NAN);
    }
    cem(f64::from(m), q, x, unit)
}

/// `sem`, or NaN if `m` or `q` is unsupported
fn mathieu_sem_in(unit: AngleUnit, m: u32, q: f64, x: f64) -> (f64, f64) {
    // `sem` is `(0, 0)` for `m = 0`, whatever `q`
    if m > 0 && mathieu_cem_sem_unsupported(m, q) {
        return (f64::NAN, f64::NAN);
    }
    sem(f64::from(m), q, x, unit)
}

/// Even modified Mathieu function of the first kind and its derivative
///
/// Evaluates the even modified Mathieu function of the first kind, $\mathrm{Mc1}_m(x, q)$,
/// and its derivative at $x$ for order $m$ and parameter $q$.
///
/// Corresponds to [`scipy.special.mathieu_modcem1`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_modcem1.html
///
/// # Arguments
/// - `m`: The order of the function
/// - `q`: The parameter of the function.
/// - `x`: Real radial argument
///
/// # Returns
/// - `y`: value of the function
/// - `yp`: Derivative with respect to the radial argument $x$
///
/// Both are NaN if more than 250 Fourier coefficients are needed, i.e. for large `|q|` or `m`.
///
/// # See also
/// - [`mathieu_cem`]: Even Mathieu function
/// - [`mathieu_modcem2`]: Even modified Mathieu function of the second kind
/// - [`mathieu_modsem1`]: Odd modified Mathieu function of the first kind
#[doc(alias = "mcm1")]
#[must_use]
#[inline]
pub fn mathieu_modcem1(m: u32, q: f64, x: f64) -> (f64, f64) {
    mathieu_mod(1, 1, m, q, x)
}

/// Odd modified Mathieu function of the first kind and its derivative
///
/// Evaluates the odd modified Mathieu function of the first kind, $\mathrm{Ms1}_m(x, q)$, and its
/// derivative at $x$ for order $m$ and parameter $q$.
///
/// Corresponds to [`scipy.special.mathieu_modsem1`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_modsem1.html
///
/// # Arguments
/// - `m`: The order of the function
/// - `q`: The parameter of the function.
/// - `x`: Real radial argument
///
/// # Returns
/// - `y`: value of the function
/// - `yp`: Derivative with respect to the radial argument $x$
///
/// Both are NaN if more than 250 Fourier coefficients are needed, i.e. for large `|q|` or `m`.
///
/// # See also
/// - [`mathieu_sem`]: Odd Mathieu function
/// - [`mathieu_modsem2`]: Odd modified Mathieu function of the second kind
/// - [`mathieu_modcem1`]: Even modified Mathieu function of the first kind
#[doc(alias = "msm1")]
#[must_use]
#[inline]
pub fn mathieu_modsem1(m: u32, q: f64, x: f64) -> (f64, f64) {
    mathieu_mod(2, 1, m, q, x)
}

/// Even modified Mathieu function of the second kind and its derivative
///
/// Evaluates the even modified Mathieu function of the second kind, $\mathrm{Mc2}_m(x, q)$, and
/// its derivative at $x$ for order $m$ and parameter $q$.
///
/// Corresponds to [`scipy.special.mathieu_modcem2`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_modcem2.html
///
/// # Arguments
/// - `m`: The order of the function
/// - `q`: The parameter of the function.
/// - `x`: Real radial argument
///
/// # Returns
/// - `y`: value of the function
/// - `yp`: Derivative with respect to the radial argument $x$
///
/// Both are NaN if more than 250 Fourier coefficients are needed, i.e. for large `|q|` or `m`.
///
/// # See also
/// - [`mathieu_cem`]: Even Mathieu function
/// - [`mathieu_modcem1`]: Even modified Mathieu function of the first kind
/// - [`mathieu_modsem2`]: Odd modified Mathieu function of the second kind
#[doc(alias = "mcm2")]
#[must_use]
#[inline]
pub fn mathieu_modcem2(m: u32, q: f64, x: f64) -> (f64, f64) {
    mathieu_mod(1, 2, m, q, x)
}

/// Odd modified Mathieu function of the second kind and its derivative
///
/// Evaluates the odd modified Mathieu function of the second kind, $\mathrm{Ms2}_m(x, q)$, and
/// its derivative at $x$ for order $m$ and parameter $q$.
///
/// Corresponds to [`scipy.special.mathieu_modsem2`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_modsem2.html
///
/// # Arguments
/// - `m`: The order of the function
/// - `q`: The parameter of the function.
/// - `x`: Real radial argument
///
/// # Returns
/// - `y`: value of the function
/// - `yp`: Derivative with respect to the radial argument $x$
///
/// Both are NaN if more than 250 Fourier coefficients are needed, i.e. for large `|q|` or `m`.
///
/// # See also
/// - [`mathieu_sem`]: Odd Mathieu function
/// - [`mathieu_modsem1`]: Odd modified Mathieu function of the first kind
/// - [`mathieu_modcem2`]: Even modified Mathieu function of the second kind
#[doc(alias = "msm2")]
#[must_use]
#[inline]
pub fn mathieu_modsem2(m: u32, q: f64, x: f64) -> (f64, f64) {
    mathieu_mod(2, 2, m, q, x)
}

/// `qm` in `mathieu_{even,odd}_coef`, and in `fcoef` and `mtu0` of `specfun.h`, where the number
/// of predicted Fourier coefficients is `km = int(qm + 0.5*m)`
fn mathieu_qm(q: f64) -> f64 {
    let q_sqrt = q.sqrt();
    if q <= 1.0 {
        7.5 + 56.1 * q_sqrt - 134.7 * q + 90.7 * q_sqrt * q
    } else {
        17.0 + 3.1 * q_sqrt - 0.126 * q + 0.0037 * q_sqrt * q
    }
}

/// Whether `km >= 251`, in which case `mtu12` (used by the modified Mathieu functions) would index
/// out of bounds, and `km` overflows `int` for huge or NaN `q`
fn mathieu_km_too_large(m: u32, q: f64) -> bool {
    // `q < 0` is reflected to `-q`, with the same `m`
    let km = mathieu_qm(q.abs()) + 0.5 * f64::from(m);
    km.is_nan() || km >= 251.0
}

/// Largest order `m` of [`mathieu_cem`] and [`mathieu_sem`], whose cost grows faster than `m`
/// (about 0.03 s per call at this `m`)
const CEM_SEM_M_MAX: u32 = 1 << 16;

/// Whether `cem` and `sem` don't support `m` and `q` (NaN): `qm >= 251` (`|q|` above about
/// 2102.92) or `m > CEM_SEM_M_MAX`.
///
/// Unlike in xsf (scipy/xsf#312), `mtu0` sizes its coefficients by `km`, so `cem` and `sem` aren't
/// NaN for every `km > 251`, and `km = 251` doesn't index out of bounds.
fn mathieu_cem_sem_unsupported(m: u32, q: f64) -> bool {
    m > CEM_SEM_M_MAX || mathieu_km_too_large(0, q)
}

#[inline]
fn fcoef<const KD: i32>(m: u32, q: f64) -> Option<([f64; 252], usize)> {
    // based on https://github.com/scipy/scipy/blob/51dfbcc/scipy/special/_basic.py#L1582-L1639

    // if (q < 0): raise ValueError("q >=0")
    assert!(q >= 0.0 || q.is_nan(), "q must be non-negative");

    let qm = mathieu_qm(q);
    // km = int(qm + 0.5*m)
    let km = (qm + 0.5 * f64::from(m)).floor();
    // if km > 251:
    // Unlike in SciPy, also for NaN `km` (e.g. if `q` is NaN), instead of raising in `int`
    if km.is_nan() || km > 251.0 {
        // warnings.warn("Too many predicted coefficients.", RuntimeWarning, stacklevel=2)
        return None;
    }
    let km = km.to_usize().unwrap();

    let m = m.try_into().unwrap();
    let cv = cva2(KD, m, q);

    // based on https://github.com/scipy/scipy/blob/51dfbcc/scipy/special/_specfun.pyx#L158-L171
    // Unlike in SciPy (scipy/xsf#312), 252 instead of 251, since `fcoef` reads `fc[km]`, and `km`
    // can be 251
    let mut fc = [f64::NAN; 252];
    specfun_fcoef(KD, m, q, cv, &mut fc);
    if fc[0].is_nan() {
        // only `fc[..km]`, since `fcoef` zeroes `fc[km..251]`
        assert!(fc[..km].iter().all(|c| c.is_nan()), "expected all NaN");
        None
    } else {
        Some((fc, km))
    }
}

/// Fourier coefficients for even Mathieu and modified Mathieu functions
///
/// See the SciPy documentation for `scipy.special.mathieu_even_coef` for details:
/// <https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_even_coef.html>
///
/// # Returns
/// - `None` if there are more than 251 coefficients (SciPy warns), or their computation fails
///
/// # Panics
/// - if `q < 0`
///
/// # See also
/// - [`mathieu_odd_coef`]: Fourier coefficients for odd Mathieu and modified Mathieu functions
#[inline]
#[must_use]
pub fn mathieu_even_coef(m: u32, q: f64) -> Option<Vec<f64>> {
    // based on https://github.com/scipy/scipy/blob/51dfbcc/scipy/special/_basic.py#L1582-L1639

    // kd = 1
    // m = int(floor(m))
    // if m % 2:
    //     kd = 2
    // fc = _specfun.fcoef(kd, m, q, a)
    let (fc, km) = if m.is_multiple_of(2) {
        fcoef::<1>(m, q)?
    } else {
        fcoef::<2>(m, q)?
    };

    // return fc[:km]
    Some(fc[..km].to_vec())
}

/// Fourier coefficients for odd Mathieu and modified Mathieu functions
///
/// See the SciPy documentation for `scipy.special.mathieu_odd_coef` for details:
/// <https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_odd_coef.html>
///
/// # Returns
/// - `None` if there are more than 251 coefficients (SciPy warns), or their computation fails
///
/// # Panics
/// - if `m == 0` or `q < 0`
///
/// # See also
/// - [`mathieu_even_coef`]: Fourier coefficients for even Mathieu and modified Mathieu functions
#[inline]
#[must_use]
pub fn mathieu_odd_coef(m: u32, q: f64) -> Option<Vec<f64>> {
    // based on https://github.com/scipy/scipy/blob/51dfbcc/scipy/special/_basic.py#L1642-L1698

    // if (m != floor(m)) or (m <= 0): raise ValueError("m must be an integer > 0")
    assert!(m > 0, "m must be positive");

    // kd = 4
    // m = int(floor(m))
    // if m % 2:
    //     kd = 3
    // fc = _specfun.fcoef(kd, m, q, b)
    let (fc, km) = if m.is_multiple_of(2) {
        fcoef::<4>(m, q)?
    } else {
        fcoef::<3>(m, q)?
    };

    // return fc[:km]
    Some(fc[..km].to_vec())
}
