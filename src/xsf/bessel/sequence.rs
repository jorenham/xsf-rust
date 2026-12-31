use core::array;
use core::mem;

use super::{
    AMOS_MAX_ORDER, AmosBessel, BesselArg, C64, Complex, Dd, FRAC_2_PI, amos, amos_hankel,
    bessel_i, bessel_ie, bessel_j, bessel_j_ratio, bessel_je, bessel_jy_debye,
    bessel_jy_large_order, bessel_k, bessel_ke, bessel_y, bessel_y_may_overflow, bessel_ye, c64,
    cyl_bessel_j_f64, cyl_bessel_k_overflows, debye_is_accurate, hankel_1, hankel_1e, hankel_2,
    hankel_2e, hankel_axis_coefficients, hankel_corrects_real_part, hankel_from_axis_jy,
    hankel_from_jy, hankel_small_part_from_j, hankel_small_real_part, is_next_to_imaginary_axis,
    j_uses_hankel, jy_beyond_amos_range, keep_small_part_h, keep_small_part_i, keep_small_part_j,
    keep_small_part_k, keep_small_part_y, real_bessel_j_override, real_bessel_y_override,
    real_k_underflows, scaled_hankel_half, turned_batch,
};
use crate::utils::mul_exp;

/// Converts AMOS results to the sequence's output type.
pub trait SequenceArg {
    /// Whether the argument and result are real.
    const REAL: bool;
    /// Converts a complex AMOS value to the output type.
    fn from_amos(value: Complex<f64>) -> Self;
}

impl SequenceArg for f64 {
    const REAL: bool = true;

    fn from_amos(value: Complex<f64>) -> Self {
        value.re
    }
}

impl SequenceArg for Complex<f64> {
    const REAL: bool = false;

    fn from_amos(value: Complex<f64>) -> Self {
        value
    }
}

// Limit how far errors from the AMOS seeds propagate across the batch.
pub(super) const MAX_BATCH_LEN: usize = 50;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Kind {
    J,
    JViaHankel,
    Y,
    I,
    K,
    H1,
    H2,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Method {
    I(amos::IMethod),
    JUniformUni2,
    K(amos::KMethod),
    Turned,
}

impl Kind {
    /// The AMOS driver for this evaluation.
    fn kernel(self) -> AmosBessel {
        match self {
            Self::J => amos::besj,
            Self::Y => amos::besy,
            Self::I => amos::besi,
            Self::K => amos::besk,
            Self::H1 | Self::JViaHankel => amos_hankel::<1>,
            Self::H2 => amos_hankel::<2>,
        }
    }

    /// `w` of this kind, unlike in xsf with both parts accurate next to the real axis, except for
    /// the scaled Hankel functions of orders other than +-1/2
    fn keep_small_part(self, w: C64, v: f64, z: C64, kode: i32) -> C64 {
        match self {
            Self::J | Self::JViaHankel => keep_small_part_j(w, v, z, kode),
            Self::Y => keep_small_part_y(w, v, z, kode),
            Self::I => keep_small_part_i(w, v, z, kode),
            Self::K => keep_small_part_k(w, v, z, kode),
            Self::H1 if kode == 2 => scaled_hankel_half(v, z, 1).unwrap_or(w),
            Self::H2 if kode == 2 => scaled_hankel_half(v, z, 2).unwrap_or(w),
            Self::H1 => keep_small_part_h(w, v, z, 1),
            Self::H2 => keep_small_part_h(w, v, z, 2),
        }
    }

    /// The Hankel kind for scalar corrections.
    fn hankel_kind(self) -> Option<i32> {
        match self {
            Self::H1 => Some(1),
            Self::H2 => Some(2),
            _ => None,
        }
    }

    /// The single-order AMOS dispatch, including continuation after Hankel's rotation.
    fn method(self, z: C64, az: f64, v: f64) -> Method {
        let continues = match self {
            Self::J | Self::I => {
                let method = amos::i_sequence_method(az, v);
                // AMOS evaluates J via I at the argument rotated by ±π/2.
                if self == Self::J
                    && method == amos::IMethod::Uniform
                    && amos::uses_uni2(c64(z.im, -z.re))
                {
                    return Method::JUniformUni2;
                }
                return Method::I(method);
            },
            Self::K => z.re < 0.0,
            Self::JViaHankel | Self::H1 => z.im < 0.0,
            Self::H2 => z.im > 0.0 || z.im == 0.0 && z.re < 0.0,
            Self::Y => z.im != 0.0 || z.re < 0.0,
        };
        Method::K(amos::k_sequence_method(az, v, continues))
    }
}

/// The requested order, preserving the sign of the first order.
fn order(v: f64, i: usize) -> f64 {
    if i == 0 { v } else { v + i as f64 }
}

/// Evaluates orders handled outside the scalar wrapper's usual AMOS driver.
fn scalar_override<T: BesselArg>(
    kind: Kind,
    kode: i32,
    v: f64,
    z: C64,
    scalar: impl FnOnce() -> T,
) -> Option<T> {
    // The scalar wrappers handle reflection and AMOS range errors.
    if !(0.0..=AMOS_MAX_ORDER).contains(&v) {
        return Some(scalar());
    }

    let x = z.re;
    if T::REAL {
        let value = match kind {
            Kind::J => real_bessel_j_override(v, x),
            Kind::Y => real_bessel_y_override(v, x),
            Kind::I if x < 0.0 && v.fract() != 0.0 => return Some(scalar()),
            Kind::K if kode == 1 && real_k_underflows(v, x) => Some(0.0),
            _ => None,
        };
        if let Some(value) = value {
            return Some(T::from(value));
        }
    }

    let outside_range = match kind {
        Kind::J if z.is_real() => jy_beyond_amos_range(v, x.abs()),
        Kind::Y if z.is_real() => jy_beyond_amos_range(v, x),
        Kind::K => cyl_bessel_k_overflows(v, z, kode == 2),
        _ => false,
    };
    if outside_range {
        return Some(scalar());
    }

    let axis = hankel_axis_coefficients(v, z, kode, kind.hankel_kind()?, false)?;
    hankel_from_axis_jy(axis, bessel_jy_large_order(v, x.abs())?)
        .map(|value| T::from_amos(value.into()))
}

/// Unlike in xsf, seed real Hankel sequences with real J and Y when AMOS would use uniform
/// expansions, including the raised-uniform I that AMOS uses to continue H2 to the cut.
fn real_hankel_sequence<T: BesselArg>(
    kind: Kind,
    kode: i32,
    v: f64,
    z: C64,
    out: &mut [T],
) -> Option<()> {
    let m = kind.hankel_kind()?;
    let x = z.re.abs();
    let last = order(v, out.len() - 1);
    // A lone final order already goes through the scalar wrapper.
    let method = kind.method(z, x, order(v, out.len() - 2));
    if !matches!(
        method,
        Method::K(
            amos::KMethod::Uniform | amos::KMethod::Screened(Some(amos::IMethod::RaisedUniform))
        )
    ) {
        return None;
    }
    // The recurrence roots coalesce at the turning point. With r = min(v/x, x/v), bound the
    // condition number sqrt((1 + r)/(1 - r)) of the normalized eigenvectors at the seeds by 2.
    // Later orders may cross the turning point; J then runs downward from the last order.
    if v < 2.0
        || last.max(x) > AMOS_MAX_ORDER
        || 5.0 * v.min(x) > 3.0 * v.max(x)
        || hankel_corrects_real_part(last, z, kode)
        || bessel_y_may_overflow(last, x)
    {
        return None;
    }
    // v - 1 is exact even when v + 1 rounds. Use Debye's expansion also below the scalar crossover
    // where it is accurate, with both orders at least 1.
    let seed = |n: f64| {
        let (j, y) = if debye_is_accurate(n, x) {
            bessel_jy_debye(n, x)
        } else {
            bessel_jy_large_order(n, x)?
        };
        Some((Dd::new(j), Dd::new(y)))
    };
    let (mut j0, mut y0) = seed(v - 1.0)?;
    let (mut j, mut y) = seed(v)?;
    // A subnormal J loses precision that the Wronskian normalization spreads to every order.
    if !(j0.hi.is_normal() && j.hi.is_normal()) {
        return None;
    }
    let scale = C64::cis(f64::from(2 * m - 3) * z.re);
    let hankel = |i: usize, j, y| {
        // The cut coefficients are periodic in the order with period 2.
        let h = hankel_from_jy(v - (i % 2) as f64, m, z.re < 0.0, false, (j, y));
        T::from_amos(if kode == 2 { h * scale } else { h }.into())
    };
    // Keep the unnormalized seed at v. Only the recurrence depends on both seeds.
    let first = hankel(0, j.hi, y.hi);
    let step = Dd::new(2.0) / x;
    // Normalize by the Wronskian (DLMF 10.5.2) before recurring up (DLMF 10.6.1).
    let wr = step / Dd::FRAC_PI_2.mul_pwr2(2.0);
    let norm = (wr / (j * y0 - j0 * y)).sqrt();
    (j, y) = (j * norm, y * norm);
    (j0, y0) = (j0 * norm, y0 * norm);
    for (i, pair) in out.iter_mut().enumerate() {
        *pair = T::from_amos(Complex::new(j.hi, y.hi));
        let t = step * (Dd::new(v) + i as f64);
        (y0, y) = (y, t * y - y0);
        if order(v, i) <= x {
            (j0, j) = (j, t * j - j0);
        }
    }
    // Beyond the turning point only Y is stable upward. Recur J_(n+1)/J_n down and recover J_n from
    // the Wronskian. Leave overflow to the scalar retries.
    if !y.hi.is_finite() {
        return None;
    }
    let mut r = if last > x {
        bessel_j_ratio(last, step.hi)
    } else {
        0.0
    };
    let mut above = y.hi;
    out[0] = first;
    for (i, value) in out.iter_mut().enumerate().skip(1).rev() {
        let n = order(v, i);
        let Complex { re: mut j, im: y } = (*value).into();
        if n > x {
            j = (FRAC_2_PI / x) / (r * y - above);
            above = y;
            r = 1.0 / (2.0 * n / x - r);
        }
        *value = hankel(i, j, y);
    }
    Some(())
}

/// Evaluates scalar overrides and groups the remaining orders by their AMOS dispatch.
fn amos_sequence<const N: usize, T: BesselArg>(
    kind: Kind,
    kode: i32,
    v: f64,
    z: T,
    scalar: fn(f64, T) -> T,
) -> [T; N] {
    let evaluate = |i| scalar(order(v, i), z);
    let w = C64::from(z.into());
    // The unscaled real I uses Cephes.
    if N <= 1
        || !v.is_finite()
        || !w.is_finite()
        || w == C64::ZERO
        || T::REAL
            && (kind == Kind::I && kode == 1 || w.re < 0.0 && matches!(kind, Kind::Y | Kind::K))
    {
        return array::from_fn(evaluate);
    }

    let mut result = [T::from_amos(C64::NAN.into()); N];
    if w.is_real() && real_hankel_sequence(kind, kode, v, w, &mut result).is_some() {
        return result;
    }
    let az = w.norm();
    let classify = |i, out: &mut T| {
        let v = order(v, i);
        if let Some(value) = scalar_override(kind, kode, v, w, || evaluate(i)) {
            *out = value;
            return None;
        }
        // Unlike in xsf, see `turned_batch`, which the scaled K doesn't need.
        let can_turn = v == v.trunc() && (kind, kode) != (Kind::K, 2);
        if can_turn && is_next_to_imaginary_axis(v, w) {
            return Some((kind, Method::Turned, false));
        }
        let kernel = if kind == Kind::J && j_uses_hankel(v, w) {
            Kind::JViaHankel
        } else {
            kind
        };
        let method = kernel.method(w, az, v);
        Some((kernel, method, amos::i_loses_significance(az, v, amos::MACH.0)))
    };

    let (mut start, mut run) = (0, None);
    for i in 0..=N {
        let key = result.get_mut(i).and_then(|out| classify(i, out));
        if key != run || i - start == MAX_BATCH_LEN {
            if let Some((kernel, method, _)) = run {
                fill_batch((kernel, method), kode, v, w, start, &mut result[start..i], evaluate);
            }
            start = i;
            run = key;
        }
    }
    result
}

/// Fills one homogeneous batch, retrying scalar evaluation after AMOS range failures.
fn fill_batch<T: BesselArg>(
    (kind, method): (Kind, Method),
    kode: i32,
    v: f64,
    z: C64,
    start: usize,
    out: &mut [T],
    scalar: impl Fn(usize) -> T,
) {
    if out.len() == 1 {
        out[0] = scalar(start);
        return;
    }
    if method == Method::Turned {
        let turned = turned_batch(kind, kode, order(v, start), z, out.len());
        for (i, out) in (start..).zip(out) {
            *out = turned(order(v, i)).map_or_else(|| scalar(i), |w| T::from_amos(w.into()));
        }
        return;
    }
    let from_hankel = kind == Kind::JViaHankel;
    let kode = if from_hankel { 1 } else { kode };
    let kernel = kind.kernel();
    let first = order(v, start);
    let n = out.len();
    let x = z.re.abs();
    let real_hankel = z.is_real() && kind.hankel_kind().is_some();
    // Unlike in xsf, use scalar Hankel pairs above the AMOS recurrence limit, except for integer H2
    // on the cut. Our unk2 accepts larger seed exponents, losing precision near overflow.
    let second = first + 1.0;
    if n == 2
        && real_hankel
        && method == Method::K(amos::KMethod::Uniform)
        && x < second
        && !(kind == Kind::H2 && z.re < 0.0 && first.fract() == 0.0)
    {
        let w = ((second - x) * (second + x)).sqrt();
        if second * (second / x).acosh() - w > amos::MACH.1 {
            out[0] = scalar(start);
            out[1] = scalar(start + 1);
            return;
        }
    }
    let mut scratch = [C64::NAN; MAX_BATCH_LEN];
    let values = &mut scratch[..n];
    let mut ierr = 0;
    // Damping unscaled uni2 seeds avoids cancellation near the real J axis.
    // Scaled uni1 instead applies the damping within its exponent.
    if kode == 2 && method == Method::JUniformUni2 {
        let nz = kernel(z, first, 1, n as i32, values, &mut ierr);
        if nz == 0
            && matches!(ierr, 0 | 3)
            && values
                .iter()
                .all(|value| value.is_finite() && value.linf_norm().is_normal())
        {
            let exponent = -z.im.abs();
            let factor = exponent.exp();
            for (i, (out, &value)) in out.iter_mut().zip(values.iter()).enumerate() {
                let scaled = if factor.is_normal() {
                    value * factor
                } else {
                    c64(mul_exp(value.re, exponent), mul_exp(value.im, exponent))
                };
                let scaled = kind.keep_small_part(scaled, order(v, start + i), z, kode);
                *out = if scaled == C64::ZERO {
                    scalar(start + i)
                } else {
                    T::from_amos(scaled.into())
                };
            }
            return;
        }
    }

    let nz = kernel(z, first, kode, n as i32, values, &mut ierr);
    // J at the next two higher orders, where computed
    let mut j_above = [f64::NAN; 2];
    for (i, (out, &value)) in out.iter_mut().zip(values.iter()).enumerate().rev() {
        let [j1, j2] = mem::replace(&mut j_above, [f64::NAN; 2]);
        let value = if from_hankel {
            c64(value.re, 0.0)
        } else {
            value
        };
        let real_underflow =
            T::REAL && matches!(kind, Kind::J | Kind::JViaHankel | Kind::I) && value.re == 0.0;
        let v = order(v, start + i);
        let keep_small_part = |w| T::from_amos(kind.keep_small_part(w, v, z, kode).into());
        let hankel_correction =
            real_hankel && hankel_corrects_real_part(v, z, kode) && hankel_small_real_part(value);
        *out = if !matches!(ierr, 0 | 3)
            || nz != 0
            || !value.is_finite()
            || value == C64::ZERO
            || real_underflow
            || hankel_correction
        {
            scalar(start + i)
        } else if let Some(m) = kind.hankel_kind() {
            let h = |j, y| hankel_from_jy(v, m, z.re < 0.0, false, (j, y));
            // Recur J down (DLMF 10.6.1), stable up to the turning point, if the two orders above
            // are exactly v + 1 and v + 2.
            let j = || {
                let j = if j1.is_normal() && j2.is_normal() && v + 2.0 - v == 2.0 {
                    2.0 * (v + 1.0) / x * j1 - j2
                } else {
                    cyl_bessel_j_f64(v, x)
                };
                j_above = [j, j1];
                j
            };
            keep_small_part(hankel_small_part_from_j(v, z, kode, value, h, j))
        } else {
            keep_small_part(value)
        };
    }
}

/// Bessel function of the first kind, $J_v(z)$, at $N$ consecutive orders
///
/// # Definition
///
/// $$
/// J_{v+k}(z) \qquad (k = 0, \dots, N - 1),
/// $$
///
/// the values of [`bessel_j`] at the orders $v + k$ [^DLMF].
///
/// - Returns `NaN` for `f64` $z < 0$ at noninteger orders.
///
/// # Types
/// - `T` is [`f64`] or [`Complex<f64>`](num_complex::Complex).
///
/// # See also
/// - [`bessel_j`] for $J_v(z)$ at a single order.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.2.E2>.
#[must_use]
pub fn bessel_j_seq<const N: usize, T: BesselArg>(v: f64, z: T) -> [T; N] {
    amos_sequence(Kind::J, 1, v, z, bessel_j)
}

/// Scaled Bessel function $e^{-\abs{\mathrm{Im}(z)}} J_v(z)$ at $N$ consecutive orders
///
/// # Definition
///
/// $$
/// e^{-\abs{\mathrm{Im}(z)}} J_{v+k}(z) \qquad (k = 0, \dots, N - 1),
/// $$
///
/// the values of [`bessel_je`] at the orders $v + k$ [^DLMF].
///
/// - Returns `NaN` for `f64` $z < 0$ at noninteger orders.
///
/// # Types
/// - `T` is [`f64`] or [`Complex<f64>`](num_complex::Complex).
///
/// # See also
/// - [`bessel_je`] for scaled $J_v(z)$ at a single order.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.2.E2>.
#[must_use]
pub fn bessel_je_seq<const N: usize, T: BesselArg>(v: f64, z: T) -> [T; N] {
    amos_sequence(Kind::J, 2, v, z, bessel_je)
}

/// Bessel function of the second kind, $Y_v(z)$, at $N$ consecutive orders
///
/// # Definition
///
/// $$
/// Y_{v+k}(z) \qquad (k = 0, \dots, N - 1),
/// $$
///
/// the values of [`bessel_y`] at the orders $v + k$ [^DLMF].
///
/// - Returns `NaN` for `f64` $z < 0$.
///
/// # Types
/// - `T` is [`f64`] or [`Complex<f64>`](num_complex::Complex).
///
/// # See also
/// - [`bessel_y`] for $Y_v(z)$ at a single order.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.2.E3>.
#[must_use]
pub fn bessel_y_seq<const N: usize, T: BesselArg>(v: f64, z: T) -> [T; N] {
    amos_sequence(Kind::Y, 1, v, z, bessel_y)
}

/// Scaled Bessel function $e^{-\abs{\mathrm{Im}(z)}} Y_v(z)$ at $N$ consecutive orders
///
/// # Definition
///
/// $$
/// e^{-\abs{\mathrm{Im}(z)}} Y_{v+k}(z) \qquad (k = 0, \dots, N - 1),
/// $$
///
/// the values of [`bessel_ye`] at the orders $v + k$ [^DLMF].
///
/// - Returns `NaN` for `f64` $z < 0$.
///
/// # Types
/// - `T` is [`f64`] or [`Complex<f64>`](num_complex::Complex).
///
/// # See also
/// - [`bessel_ye`] for scaled $Y_v(z)$ at a single order.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.2.E3>.
#[must_use]
pub fn bessel_ye_seq<const N: usize, T: BesselArg>(v: f64, z: T) -> [T; N] {
    amos_sequence(Kind::Y, 2, v, z, bessel_ye)
}

/// Modified Bessel function of the first kind, $I_v(z)$, at $N$ consecutive orders
///
/// # Definition
///
/// $$
/// I_{v+k}(z) \qquad (k = 0, \dots, N - 1),
/// $$
///
/// the values of [`bessel_i`] at the orders $v + k$ [^DLMF].
///
/// - Returns `NaN` for `f64` $z < 0$ at noninteger orders.
///
/// # Types
/// - `T` is [`f64`] or [`Complex<f64>`](num_complex::Complex).
///
/// # See also
/// - [`bessel_i`] for $I_v(z)$ at a single order.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.25.E2>.
#[must_use]
pub fn bessel_i_seq<const N: usize, T: BesselArg>(v: f64, z: T) -> [T; N] {
    amos_sequence(Kind::I, 1, v, z, bessel_i)
}

/// Scaled modified Bessel function $e^{-\abs{\mathrm{Re}(z)}} I_v(z)$ at $N$ consecutive orders
///
/// # Definition
///
/// $$
/// e^{-\abs{\mathrm{Re}(z)}} I_{v+k}(z) \qquad (k = 0, \dots, N - 1),
/// $$
///
/// the values of [`bessel_ie`] at the orders $v + k$ [^DLMF].
///
/// - Returns `NaN` for `f64` $z < 0$ at noninteger orders.
///
/// # Types
/// - `T` is [`f64`] or [`Complex<f64>`](num_complex::Complex).
///
/// # See also
/// - [`bessel_ie`] for scaled $I_v(z)$ at a single order.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.25.E2>.
#[must_use]
pub fn bessel_ie_seq<const N: usize, T: BesselArg>(v: f64, z: T) -> [T; N] {
    amos_sequence(Kind::I, 2, v, z, bessel_ie)
}

/// Modified Bessel function of the second kind, $K_v(z)$, at $N$ consecutive orders
///
/// # Definition
///
/// $$
/// K_{v+k}(z) \qquad (k = 0, \dots, N - 1),
/// $$
///
/// the values of [`bessel_k`] at the orders $v + k$ [^DLMF].
///
/// - Returns $+\infty$ for `f64` $z = 0$ and `NaN` for `f64` $z < 0$.
///
/// # Types
/// - `T` is [`f64`] or [`Complex<f64>`](num_complex::Complex).
///
/// # See also
/// - [`bessel_k`] for $K_v(z)$ at a single order.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.27.E4>.
#[must_use]
pub fn bessel_k_seq<const N: usize, T: BesselArg>(v: f64, z: T) -> [T; N] {
    amos_sequence(Kind::K, 1, v, z, bessel_k)
}

/// Scaled modified Bessel function $e^z K_v(z)$ at $N$ consecutive orders
///
/// # Definition
///
/// $$
/// e^z K_{v+k}(z) \qquad (k = 0, \dots, N - 1),
/// $$
///
/// the values of [`bessel_ke`] at the orders $v + k$ [^DLMF].
///
/// - Returns $+\infty$ for `f64` $z = 0$ and `NaN` for `f64` $z < 0$.
///
/// # Types
/// - `T` is [`f64`] or [`Complex<f64>`](num_complex::Complex).
///
/// # See also
/// - [`bessel_ke`] for scaled $K_v(z)$ at a single order.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.27.E4>.
#[must_use]
pub fn bessel_ke_seq<const N: usize, T: BesselArg>(v: f64, z: T) -> [T; N] {
    amos_sequence(Kind::K, 2, v, z, bessel_ke)
}

/// Hankel function of the first kind, $H_v^{(1)}(z)$, at $N$ consecutive orders
///
/// # Definition
///
/// $$
/// H_{v+k}^{(1)}(z) \qquad (k = 0, \dots, N - 1),
/// $$
///
/// the values of [`hankel_1`] at the orders $v + k$ [^DLMF].
///
/// # Types
/// - `T` is [`f64`] or [`Complex<f64>`](num_complex::Complex).
///
/// # See also
/// - [`hankel_1`] for $H_v^{(1)}(z)$ at a single order.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.4.E3>.
#[must_use]
pub fn hankel_1_seq<const N: usize, T: BesselArg>(v: f64, z: T) -> [Complex<f64>; N] {
    amos_sequence(Kind::H1, 1, v, z.into(), hankel_1)
}

/// Scaled Hankel function $e^{-iz} H_v^{(1)}(z)$ at $N$ consecutive orders
///
/// # Definition
///
/// $$
/// e^{-iz} H_{v+k}^{(1)}(z) \qquad (k = 0, \dots, N - 1),
/// $$
///
/// the values of [`hankel_1e`] at the orders $v + k$ [^DLMF].
///
/// # Types
/// - `T` is [`f64`] or [`Complex<f64>`](num_complex::Complex).
///
/// # See also
/// - [`hankel_1e`] for scaled $H_v^{(1)}(z)$ at a single order.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.4.E3>.
#[must_use]
pub fn hankel_1e_seq<const N: usize, T: BesselArg>(v: f64, z: T) -> [Complex<f64>; N] {
    amos_sequence(Kind::H1, 2, v, z.into(), hankel_1e)
}

/// Hankel function of the second kind, $H_v^{(2)}(z)$, at $N$ consecutive orders
///
/// # Definition
///
/// $$
/// H_{v+k}^{(2)}(z) \qquad (k = 0, \dots, N - 1),
/// $$
///
/// the values of [`hankel_2`] at the orders $v + k$ [^DLMF].
///
/// # Types
/// - `T` is [`f64`] or [`Complex<f64>`](num_complex::Complex).
///
/// # See also
/// - [`hankel_2`] for $H_v^{(2)}(z)$ at a single order.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.4.E3>.
#[must_use]
pub fn hankel_2_seq<const N: usize, T: BesselArg>(v: f64, z: T) -> [Complex<f64>; N] {
    amos_sequence(Kind::H2, 1, v, z.into(), hankel_2)
}

/// Scaled Hankel function $e^{iz} H_v^{(2)}(z)$ at $N$ consecutive orders
///
/// # Definition
///
/// $$
/// e^{iz} H_{v+k}^{(2)}(z) \qquad (k = 0, \dots, N - 1),
/// $$
///
/// the values of [`hankel_2e`] at the orders $v + k$ [^DLMF].
///
/// # Types
/// - `T` is [`f64`] or [`Complex<f64>`](num_complex::Complex).
///
/// # See also
/// - [`hankel_2e`] for scaled $H_v^{(2)}(z)$ at a single order.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/10.4.E3>.
#[must_use]
pub fn hankel_2e_seq<const N: usize, T: BesselArg>(v: f64, z: T) -> [Complex<f64>; N] {
    amos_sequence(Kind::H2, 2, v, z.into(), hankel_2e)
}
