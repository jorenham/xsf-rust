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

use crate::consts::{I32_MAX, SQRT_EPSILON};
use crate::utils::neg_one_pow;
use crate::xsf::specfun::{
    MathieuEstimate, Status, cva2, fcoef as specfun_fcoef, jynb_overflows, mtu0, mtu12,
    past_turning_point,
};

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
    // Unlike in xsf, reflect the second kind for x < -1. Before the turning point, compare error
    // estimates per output if the series in Y_n(sqrt(q) exp(x)) fails its stopping test.
    let reflect = kc == 2 && x < -1.0 && q > 0.0;
    let cva = if kf == 1 { cem_cva } else { sem_cva };
    let past = reflect && past_turning_point(q, cva(m, q), -x);
    let reflected = || mathieu_mod2_reflected(kf, int_m, q, -x, past);
    if past && let Some((pair, _)) = reflected() {
        return pair;
    }
    // mtu12 sets all outputs to NaN on failure.
    let estimate = mtu12(kf, kc, int_m, q, x, &mut f1r, &mut d1r, &mut f2r, &mut d2r);
    // Unlike in xsf, retry by reflection if the direct sum may lose half its bits to cancellation.
    if let Some(MathieuEstimate::Cancellation) = estimate
        && let Some((pair, _)) = mathieu_mod2_reflected(kf, int_m, q, -x, true)
    {
        return pair;
    }
    if reflect
        && !past
        && let Some(MathieuEstimate::Second { tail, roundoff }) = estimate
        && let Some(((y, dy), errors)) = reflected()
    {
        // The larger tail guards against zeros of J. For a one-sided tail, the direct sum is closer
        // throughout its estimated interval if the midpoint lies outside it.
        let worst = tail[0].max(tail[1]);
        let choose = |i: usize, direct: f64, other: f64| {
            let midpoint = 0.5 * ((other - direct) / direct);
            let outside = midpoint < -roundoff[i] || midpoint > tail[i] + roundoff[i];
            if errors[i] < worst && (!worst.is_finite() || !outside) {
                other
            } else {
                direct
            }
        };
        return (choose(0, f2r, y), choose(1, d2r, dy));
    }
    if kc == 1 { (f1r, d1r) } else { (f2r, d2r) }
}

/// The second kind `Y2` (`kf` as in `mathieu_mod`) and its derivative at `-x`, for `x > 1` before
/// the turning point and `x > 0` past it.
///
/// The first kind `Y1` is even (`kf = 1`) or odd (`kf = 2`) (DLMF 28.22.1-2), so
/// `Y2(-x) = alpha Y1(x) - s Y2(x)`, with `s = 1` or `-1` from the Wronskian
/// `W{Y1, Y2} = 2/pi` (DLMF 28.20.21), which at `x = 0` also gives `alpha = pi Y2(0) Y2'(0)`.
/// `past` tells whether `x` lies past the turning point. Before it, also returns estimated relative
/// errors of the outputs. Accept overflow from the origin or after a Wronskian check.
fn mathieu_mod2_reflected(
    kf: i32,
    m: i32,
    q: f64,
    x: f64,
    past: bool,
) -> Option<((f64, f64), [f64; 2])> {
    // Keep the direct sum when the origin needs the shorter Bessel start.
    if q < f64::EPSILON.powi(2)
        && jynb_overflows((mathieu_qm(q) + 0.5 * f64::from(m)) as i32 + 1, q.sqrt())
    {
        return None;
    }
    // `mtu12` sets all outputs to NaN on failure
    let at = |kc, x| {
        let (mut f1r, mut d1r, mut f2r, mut d2r) = (0.0, 0.0, 0.0, 0.0);
        let estimate = mtu12(kf, kc, m, q, x, &mut f1r, &mut d1r, &mut f2r, &mut d2r);
        ((f1r, d1r, f2r, d2r), estimate)
    };
    let ((_, _, f2r, d2r), estimate) = at(2, 0.0);
    // An overflow from the origin has the right signs, so it needs no estimate.
    let estimate = estimate.filter(|_| (f2r, d2r) != (f64::NEG_INFINITY, f64::INFINITY));
    // Unlike in xsf, propagate overflow from the origin before the turning point.
    //
    // For x > 1, both outputs overflow at -x if Y2(0) < 0 and Y2'(0) > f64::MAX (DLMF 28.20.1).
    if !past && f2r < 0.0 && d2r == f64::INFINITY {
        return Some(((f64::NEG_INFINITY, f64::INFINITY), [0.0; 2]));
    }
    let wronskian = |f1, d1, f2, d2| FRAC_PI_2 * (f1 * d2 - d1 * f2);
    // If the origin series fails its stopping test, use alpha only where the Wronskian holds within
    // a factor of two (DLMF 28.20.21).
    if estimate.is_some() {
        let ((f1r, d1r, _, _), _) = at(1, 0.0);
        let w = wronskian(f1r, d1r, f2r, d2r);
        if !(0.5..2.0).contains(&w) {
            return None;
        }
    }
    let alpha = PI * f2r * d2r;
    // Unlike in xsf, apply the origin factors separately if alpha overflows.
    let apply = |v| {
        if alpha.is_infinite() {
            f2r * (d2r * v) * PI
        } else {
            alpha * v
        }
    };
    let s = neg_one_pow(kf - 1);
    // Before the turning point, the first kind needs a call of its own, as `mtu12` continues it
    // from the origin only for kc = 1.
    let ((f1r, d1r, f2r, d2r), first) = if past {
        at(3, x)
    } else {
        let ((f1r, d1r, _, _), first) = at(1, x);
        let ((_, _, f2r, d2r), _) = at(2, x);
        ((f1r, d1r, f2r, d2r), first)
    };
    let (y, dy) = (apply(f1r) - s * f2r, s * d2r - apply(d1r));
    // The residual of the Wronskian misses errors in Y1 along Y2, which the estimates of `mtu12`
    // for Y1 cover.
    let residual = (wronskian(f1r, d1r, f2r, d2r) - 1.0).abs();
    let first = match first {
        Some(MathieuEstimate::First(errors)) => errors,
        _ => [0.0; 2],
    };
    // Unlike in xsf, check the Wronskian if the coefficient or either output overflows.
    let valid = (alpha.is_finite() && y.is_finite() && dy.is_finite())
        || (estimate.is_none() && residual <= SQRT_EPSILON && !y.is_nan() && !dy.is_nan());
    valid.then_some(((y, dy), first.map(|e| e + residual)))
}

/// Characteristic value $a_m(q)$ of the even Mathieu functions
///
/// Corresponds to [`scipy.special.mathieu_a`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_a.html
///
/// # Definition
///
/// $$
/// \frac{\dd^2 w}{\dd z^2} + (a - 2q \cos 2z) w = 0,
/// $$
///
/// where $a = a_m(q)$ is the eigenvalue of Mathieu's equation for the even solution
/// $\mathrm{ce}\_m(z, q)$, which has period $\pi$ if $m$ is even and antiperiod $\pi$ if $m$ is
/// odd, with $a_m(0) = m^2$ [^DLMF].
///
/// # See also
/// - [`mathieu_b`]: characteristic value $b_m(q)$ of the odd Mathieu functions
/// - [`mathieu_ce`]: even Mathieu function $\mathrm{ce}\_m(x, q)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/28.2.v>.
#[doc(alias = "cem_cva")]
#[must_use]
#[inline]
pub fn mathieu_a(m: u32, q: f64) -> f64 {
    cem_cva(f64::from(m), q)
}

/// Characteristic value $b_m(q)$ of the odd Mathieu functions
///
/// Corresponds to [`scipy.special.mathieu_b`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_b.html
///
/// # Definition
///
/// $$
/// \frac{\dd^2 w}{\dd z^2} + (b - 2q \cos 2z) w = 0,
/// $$
///
/// where $b = b_m(q)$, $m \ge 1$, is the eigenvalue of Mathieu's equation for the odd solution
/// $\mathrm{se}\_m(z, q)$, which has period $\pi$ if $m$ is even and antiperiod $\pi$ if $m$ is
/// odd, with $b_m(0) = m^2$ [^DLMF].
///
/// - Returns `NaN` if $m = 0$.
///
/// # See also
/// - [`mathieu_a`]: characteristic value $a_m(q)$ of the even Mathieu functions
/// - [`mathieu_se`]: odd Mathieu function $\mathrm{se}\_m(x, q)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/28.2.v>.
#[doc(alias = "sem_cva")]
#[must_use]
#[inline]
pub fn mathieu_b(m: u32, q: f64) -> f64 {
    sem_cva(f64::from(m), q)
}

/// Even Mathieu function $\mathrm{ce}\_m(x, q)$ and its derivative, of an angle in degrees
///
/// Corresponds to [`scipy.special.mathieu_cem`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_cem.html
///
/// # Definition
///
/// $$
/// \mathrm{ce}\_m\left(\frac{\pi x}{180}, q\right),
/// $$
///
/// where $\mathrm{ce}\_m(z, q)$ is the even Mathieu function [`mathieu_ce`] of an angle $z$ in
/// radians [^DLMF].
///
/// - Returns `NaN` if $\abs{q}$ is above about 2103, or $m > 65536$.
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
/// # See also
/// - [`mathieu_sem`]: odd Mathieu function $\mathrm{se}\_m(x, q)$, of an angle in degrees
/// - [`mathieu_ce`]: the same, of an angle in radians
/// - [`mathieu_a`]: characteristic value $a_m(q)$ of the even Mathieu functions
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/28.2.vi>.
#[doc(alias = "cem")]
#[must_use]
#[inline]
pub fn mathieu_cem(m: u32, q: f64, x: f64) -> (f64, f64) {
    mathieu_cem_in(AngleUnit::Degrees, m, q, x)
}

/// Odd Mathieu function $\mathrm{se}\_m(x, q)$ and its derivative, of an angle in degrees
///
/// Corresponds to [`scipy.special.mathieu_sem`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_sem.html
///
/// # Definition
///
/// $$
/// \mathrm{se}\_m\left(\frac{\pi x}{180}, q\right),
/// $$
///
/// where $\mathrm{se}\_m(z, q)$ is the odd Mathieu function [`mathieu_se`] of an angle $z$ in
/// radians [^DLMF].
///
/// - Returns `NaN` if $m > 0$ and $\abs{q}$ is above about 2103, or if $m > 65536$.
/// - Returns `(0, 0)` if $m = 0$.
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
/// # See also
/// - [`mathieu_cem`]: even Mathieu function $\mathrm{ce}\_m(x, q)$, of an angle in degrees
/// - [`mathieu_se`]: the same, of an angle in radians
/// - [`mathieu_b`]: characteristic value $b_m(q)$ of the odd Mathieu functions
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/28.2.vi>.
#[doc(alias = "sem")]
#[must_use]
#[inline]
pub fn mathieu_sem(m: u32, q: f64, x: f64) -> (f64, f64) {
    mathieu_sem_in(AngleUnit::Degrees, m, q, x)
}

/// Even Mathieu function $\mathrm{ce}\_m(x, q)$ and its derivative
///
/// Corresponds to [`scipy.special.mathieu_ce`][scipy].
///
/// [scipy]: https://scipy.github.io/devdocs/reference/generated/scipy.special.mathieu_ce.html
///
/// # Definition
///
/// $$
/// \frac{\dd^2 w}{\dd x^2} + (a_m(q) - 2q \cos 2x) w = 0,
/// $$
///
/// where $w = \mathrm{ce}\_m(x, q)$ is the even solution of Mathieu's equation with the
/// characteristic value $a_m(q)$ of [`mathieu_a`], normalized by $\int_0^{2\pi} \mathrm{ce}\_m(x,
/// q)^2 \dd x = \pi$ and with the sign that continues $\mathrm{ce}\_0(x, 0) = 1/\sqrt{2}$ and
/// $\mathrm{ce}\_m(x, 0) = \cos(m x)$ in $q$ [^DLMF].
///
/// - Returns `NaN` if $\abs{q}$ is above about 2103, or $m > 65536$.
///
/// # Returns
/// - `y`: value of the function
/// - `yp`: value of the derivative w.r.t. $x$
///
/// # See also
/// - [`mathieu_se`]: odd Mathieu function $\mathrm{se}\_m(x, q)$
/// - [`mathieu_cem`]: the same, of an angle in degrees
/// - [`mathieu_a`]: characteristic value $a_m(q)$ of the even Mathieu functions
/// - [`mathieu_even_coef`]: Fourier coefficients of $\mathrm{ce}\_m(x, q)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/28.2.vi>.
#[must_use]
#[inline]
pub fn mathieu_ce(m: u32, q: f64, x: f64) -> (f64, f64) {
    mathieu_cem_in(AngleUnit::Radians, m, q, x)
}

/// Odd Mathieu function $\mathrm{se}\_m(x, q)$ and its derivative
///
/// Corresponds to [`scipy.special.mathieu_se`][scipy].
///
/// [scipy]: https://scipy.github.io/devdocs/reference/generated/scipy.special.mathieu_se.html
///
/// # Definition
///
/// $$
/// \frac{\dd^2 w}{\dd x^2} + (b_m(q) - 2q \cos 2x) w = 0,
/// $$
///
/// where $w = \mathrm{se}\_m(x, q)$, $m \ge 1$, is the odd solution of Mathieu's equation with the
/// characteristic value $b_m(q)$ of [`mathieu_b`], normalized by $\int_0^{2\pi} \mathrm{se}\_m(x,
/// q)^2 \dd x = \pi$ and with the sign that continues $\mathrm{se}\_m(x, 0) = \sin(m x)$ in $q$
/// [^DLMF].
///
/// - Returns `NaN` if $m > 0$ and $\abs{q}$ is above about 2103, or if $m > 65536$.
/// - Returns `(0, 0)` if $m = 0$ and $q$ is finite.
///
/// # Returns
/// - `y`: value of the function
/// - `yp`: value of the derivative w.r.t. $x$
///
/// # See also
/// - [`mathieu_ce`]: even Mathieu function $\mathrm{ce}\_m(x, q)$
/// - [`mathieu_sem`]: the same, of an angle in degrees
/// - [`mathieu_b`]: characteristic value $b_m(q)$ of the odd Mathieu functions
/// - [`mathieu_odd_coef`]: Fourier coefficients of $\mathrm{se}\_m(x, q)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/28.2.vi>.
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
/// Corresponds to [`scipy.special.mathieu_modcem1`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_modcem1.html
///
/// # Definition
///
/// $$
/// \frac{\dd^2 w}{\dd x^2} - (a_m(q) - 2q \cosh 2x) w = 0,
/// $$
///
/// where $a_m(q)$ is the characteristic value of [`mathieu_a`], and $w = \mathrm{Mc}^{(1)}\_m(x,
/// h)$ with $h = \sqrt{q}$ is the radial Mathieu function, the solution with $w = J_m(2h \cosh x) +
/// O((\operatorname{sech} x)^{3/2})$ as $x \to \infty$, where $J_m$ is the Bessel function of the
/// first kind [^DLMF].
///
/// - Returns `NaN` if $q < 0$, and for large $q$ or $m$.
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
/// # See also
/// - [`mathieu_ce`]: even Mathieu function $\mathrm{ce}\_m(x, q)$
/// - [`mathieu_modcem2`]: even modified Mathieu function of the second kind
/// - [`mathieu_modsem1`]: odd modified Mathieu function of the first kind
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/28.20.iii> and
///   <https://dlmf.nist.gov/28.20.E15>.
#[doc(alias = "mcm1")]
#[must_use]
#[inline]
pub fn mathieu_modcem1(m: u32, q: f64, x: f64) -> (f64, f64) {
    mathieu_mod(1, 1, m, q, x)
}

/// Odd modified Mathieu function of the first kind and its derivative
///
/// Corresponds to [`scipy.special.mathieu_modsem1`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_modsem1.html
///
/// # Definition
///
/// $$
/// \frac{\dd^2 w}{\dd x^2} - (b_m(q) - 2q \cosh 2x) w = 0,
/// $$
///
/// where $b_m(q)$ is the characteristic value of [`mathieu_b`], and $w = \mathrm{Ms}^{(1)}\_m(x,
/// h)$ with $h = \sqrt{q}$ is the radial Mathieu function, the solution with $w = J_m(2h \cosh x) +
/// O((\operatorname{sech} x)^{3/2})$ as $x \to \infty$, where $J_m$ is the Bessel function of the
/// first kind [^DLMF].
///
/// - Returns `NaN` if $m = 0$ or $q < 0$, and for large $q$ or $m$.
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
/// # See also
/// - [`mathieu_se`]: odd Mathieu function $\mathrm{se}\_m(x, q)$
/// - [`mathieu_modsem2`]: odd modified Mathieu function of the second kind
/// - [`mathieu_modcem1`]: even modified Mathieu function of the first kind
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/28.20.iii> and
///   <https://dlmf.nist.gov/28.20.E16>.
#[doc(alias = "msm1")]
#[must_use]
#[inline]
pub fn mathieu_modsem1(m: u32, q: f64, x: f64) -> (f64, f64) {
    mathieu_mod(2, 1, m, q, x)
}

/// Even modified Mathieu function of the second kind and its derivative
///
/// Corresponds to [`scipy.special.mathieu_modcem2`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_modcem2.html
///
/// # Definition
///
/// $$
/// \frac{\dd^2 w}{\dd x^2} - (a_m(q) - 2q \cosh 2x) w = 0,
/// $$
///
/// where $a_m(q)$ is the characteristic value of [`mathieu_a`], and $w = \mathrm{Mc}^{(2)}\_m(x,
/// h)$ with $h = \sqrt{q}$ is the radial Mathieu function, the solution with $w = Y_m(2h \cosh x) +
/// O((\operatorname{sech} x)^{3/2})$ as $x \to \infty$, where $Y_m$ is the Bessel function of the
/// second kind [^DLMF].
///
/// - Returns `NaN` if $q < 0$, and for large $q$ or $m$.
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
/// # See also
/// - [`mathieu_ce`]: even Mathieu function $\mathrm{ce}\_m(x, q)$
/// - [`mathieu_modcem1`]: even modified Mathieu function of the first kind
/// - [`mathieu_modsem2`]: odd modified Mathieu function of the second kind
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/28.20.iii> and
///   <https://dlmf.nist.gov/28.20.E15>.
#[doc(alias = "mcm2")]
#[must_use]
#[inline]
pub fn mathieu_modcem2(m: u32, q: f64, x: f64) -> (f64, f64) {
    mathieu_mod(1, 2, m, q, x)
}

/// Odd modified Mathieu function of the second kind and its derivative
///
/// Corresponds to [`scipy.special.mathieu_modsem2`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_modsem2.html
///
/// # Definition
///
/// $$
/// \frac{\dd^2 w}{\dd x^2} - (b_m(q) - 2q \cosh 2x) w = 0,
/// $$
///
/// where $b_m(q)$ is the characteristic value of [`mathieu_b`], and $w = \mathrm{Ms}^{(2)}\_m(x,
/// h)$ with $h = \sqrt{q}$ is the radial Mathieu function, the solution with $w = Y_m(2h \cosh x) +
/// O((\operatorname{sech} x)^{3/2})$ as $x \to \infty$, where $Y_m$ is the Bessel function of the
/// second kind [^DLMF].
///
/// - Returns `NaN` if $m = 0$ or $q < 0$, and for large $q$ or $m$.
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
/// # See also
/// - [`mathieu_se`]: odd Mathieu function $\mathrm{se}\_m(x, q)$
/// - [`mathieu_modsem1`]: odd modified Mathieu function of the first kind
/// - [`mathieu_modcem2`]: even modified Mathieu function of the second kind
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/28.20.iii> and
///   <https://dlmf.nist.gov/28.20.E16>.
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
        // Unlike in xsf, recover the last coefficient for KD = 2, 3, 4 from its Fourier recurrence
        // (DLMF 28.4.6-8), approximating the next coefficient ratio by q / (a - h²).
        if KD != 1 && fc[km - 1] == 0.0 {
            let gap = |j: usize| cv - f64::from(2 * j as u32 + KD as u32 / 2).powi(2);
            fc[km - 1] = q * fc[km - 2] / (gap(km - 1) - q * q / gap(km));
        }
        Some((fc, km))
    }
}

/// Fourier coefficients of the even Mathieu functions
///
/// Corresponds to [`scipy.special.mathieu_even_coef`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_even_coef.html
///
/// # Definition
///
/// $$
/// \mathrm{ce}\_m(x, q) = \sum_{k=0}^\infty A^m_{2k+p}(q) \cos((2k + p) x),
/// $$
///
/// where $p = 0$ if $m$ is even and $p = 1$ if $m$ is odd, and $\mathrm{ce}\_m(x, q)$ is the even
/// Mathieu function [`mathieu_ce`] [^DLMF].
///
/// # Returns
/// - the leading coefficients $A^m_{2k+p}(q)$ for $k = 0, 1, \dots$
/// - `None` if there are more than 251 coefficients (SciPy warns), or their computation fails
///
/// # Panics
/// - if `q < 0`
///
/// # See also
/// - [`mathieu_odd_coef`]: Fourier coefficients of the odd Mathieu functions
/// - [`mathieu_ce`]: even Mathieu function $\mathrm{ce}\_m(x, q)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/28.4.E1> and
///   <https://dlmf.nist.gov/28.4.E2>.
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

/// Fourier coefficients of the odd Mathieu functions
///
/// Corresponds to [`scipy.special.mathieu_odd_coef`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.mathieu_odd_coef.html
///
/// # Definition
///
/// $$
/// \mathrm{se}\_m(x, q) = \sum_{k=0}^\infty B^m_{2k+p}(q) \sin((2k + p) x),
/// $$
///
/// where $p = 1$ if $m$ is odd and $p = 2$ if $m$ is even, and $\mathrm{se}\_m(x, q)$ is the odd
/// Mathieu function [`mathieu_se`] [^DLMF].
///
/// # Returns
/// - the leading coefficients $B^m_{2k+p}(q)$ for $k = 0, 1, \dots$
/// - `None` if there are more than 251 coefficients (SciPy warns), or their computation fails
///
/// # Panics
/// - if `m == 0` or `q < 0`
///
/// # See also
/// - [`mathieu_even_coef`]: Fourier coefficients of the even Mathieu functions
/// - [`mathieu_se`]: odd Mathieu function $\mathrm{se}\_m(x, q)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/28.4.E3> and
///   <https://dlmf.nist.gov/28.4.E4>.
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
