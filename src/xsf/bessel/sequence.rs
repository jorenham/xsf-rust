use super::{
    AMOS_MAX_ORDER, AmosBessel, BesselArg, C64, Complex, amos, amos_hankel, bessel_i, bessel_ie,
    bessel_j, bessel_je, bessel_jy_large_order, bessel_k, bessel_ke, bessel_y, bessel_ye, c64,
    cyl_bessel_j_f64, cyl_bessel_k_overflows, hankel_1, hankel_1e, hankel_2, hankel_2e,
    hankel_axis_coefficients, hankel_corrects_real_part, hankel_from_axis_jy, hankel_from_jy,
    hankel_small_part_from_j, hankel_small_real_part, j_uses_hankel, jy_beyond_amos_range,
    real_bessel_j_override, real_bessel_y_override, real_k_underflows, scaled_hankel_axis,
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
const MAX_BATCH_LEN: usize = 50;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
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

    let m = kind.hankel_kind()?;
    let value = if kode == 1 {
        hankel_axis_coefficients(v, z, kode, m, false)
            .and_then(|axis| hankel_from_axis_jy(axis, bessel_jy_large_order(v, x.abs())?))
    } else {
        scaled_hankel_axis(v, z, m)
    };
    value.map(|value| T::from_amos(value.into()))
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
        return core::array::from_fn(evaluate);
    }

    let mut result = [T::from_amos(C64::NAN.into()); N];
    let az = w.norm();
    let classify = |i, out: &mut T| {
        let v = order(v, i);
        if let Some(value) = scalar_override(kind, kode, v, w, || evaluate(i)) {
            *out = value;
            return None;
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
    let from_hankel = kind == Kind::JViaHankel;
    let kode = if from_hankel { 1 } else { kode };
    let kernel = kind.kernel();
    let first = order(v, start);
    let n = out.len();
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
    let real_hankel = kode == 1 && z.is_real() && kind.hankel_kind().is_some();
    let x = z.re.abs();
    // J at the next two higher orders, where computed
    let mut j_above = [f64::NAN; 2];
    for (i, (out, &value)) in out.iter_mut().zip(values.iter()).enumerate().rev() {
        let [j1, j2] = core::mem::replace(&mut j_above, [f64::NAN; 2]);
        let value = if from_hankel {
            c64(value.re, 0.0)
        } else {
            value
        };
        let real_underflow =
            T::REAL && matches!(kind, Kind::J | Kind::JViaHankel | Kind::I) && value.re == 0.0;
        let v = order(v, start + i);
        let hankel_correction =
            real_hankel && hankel_small_real_part(value) && hankel_corrects_real_part(v, z, kode);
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
            T::from_amos(hankel_small_part_from_j(v, z, kode, value, h, j).into())
        } else {
            T::from_amos(value.into())
        };
    }
}

macro_rules! sequence {
    (
        $name:ident, $scalar:ident, $kind:ident, $kode:literal,
        $meaning:literal, $term:literal, $description:literal $(, $hankel:ident)?
    ) => {
        #[doc = concat!(
            $meaning, " at $N$ consecutive orders\n\n",
            "# Definition\n\n$$\n", $term, " \\qquad (k = 0, \\dots, N - 1),\n$$\n\n",
            "the values of [`", stringify!($scalar), "`] at the orders $v + k$ [^DLMF].\n\n",
            sequence!(@domain $kind),
            "# Types\n- `T` is [`f64`] or [`Complex<f64>`](num_complex::Complex).\n\n",
            "# See also\n- [`", stringify!($scalar), "`] for ", $description,
            " at a single order.\n\n",
            "[^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/",
            sequence!(@dlmf $kind), ">.",
        )]
        #[must_use]
        pub fn $name<const N: usize, T: BesselArg>(v: f64, z: T) -> sequence!(@type $($hankel)?) {
            sequence!(@call $scalar, $kind, $kode, v, z $(, $hankel)?)
        }
    };
    (@domain J) => { "- Returns `NaN` for `f64` $z < 0$ at noninteger orders.\n\n" };
    (@domain I) => { "- Returns `NaN` for `f64` $z < 0$ at noninteger orders.\n\n" };
    (@domain Y) => { "- Returns `NaN` for `f64` $z < 0$.\n\n" };
    (@domain K) => { "- Returns $+\\infty$ for `f64` $z = 0$ and `NaN` for `f64` $z < 0$.\n\n" };
    (@domain $hankel:ident) => { "" };
    (@dlmf J) => { "10.2.E2" };
    (@dlmf Y) => { "10.2.E3" };
    (@dlmf I) => { "10.25.E2" };
    (@dlmf K) => { "10.27.E4" };
    (@dlmf $hankel:ident) => { "10.4.E3" };
    (@type) => { [T; N] };
    (@type hankel) => { [Complex<f64>; N] };
    (@call $scalar:ident, $kind:ident, $kode:literal, $v:ident, $z:ident) => {
        amos_sequence(Kind::$kind, $kode, $v, $z, $scalar)
    };
    (@call $scalar:ident, $kind:ident, $kode:literal, $v:ident, $z:ident, hankel) => {
        amos_sequence(Kind::$kind, $kode, $v, $z.into(), $scalar)
    };
}

sequence!(
    bessel_j_seq,
    bessel_j,
    J,
    1,
    "Bessel function of the first kind, $J_v(z)$,",
    "J_{v+k}(z)",
    "$J_v(z)$"
);
sequence!(
    bessel_je_seq,
    bessel_je,
    J,
    2,
    "Scaled Bessel function $e^{-\\abs{\\mathrm{Im}(z)}} J_v(z)$",
    "e^{-\\abs{\\mathrm{Im}(z)}} J_{v+k}(z)",
    "scaled $J_v(z)$"
);
sequence!(
    bessel_y_seq,
    bessel_y,
    Y,
    1,
    "Bessel function of the second kind, $Y_v(z)$,",
    "Y_{v+k}(z)",
    "$Y_v(z)$"
);
sequence!(
    bessel_ye_seq,
    bessel_ye,
    Y,
    2,
    "Scaled Bessel function $e^{-\\abs{\\mathrm{Im}(z)}} Y_v(z)$",
    "e^{-\\abs{\\mathrm{Im}(z)}} Y_{v+k}(z)",
    "scaled $Y_v(z)$"
);
sequence!(
    bessel_i_seq,
    bessel_i,
    I,
    1,
    "Modified Bessel function of the first kind, $I_v(z)$,",
    "I_{v+k}(z)",
    "$I_v(z)$"
);
sequence!(
    bessel_ie_seq,
    bessel_ie,
    I,
    2,
    "Scaled modified Bessel function $e^{-\\abs{\\mathrm{Re}(z)}} I_v(z)$",
    "e^{-\\abs{\\mathrm{Re}(z)}} I_{v+k}(z)",
    "scaled $I_v(z)$"
);
sequence!(
    bessel_k_seq,
    bessel_k,
    K,
    1,
    "Modified Bessel function of the second kind, $K_v(z)$,",
    "K_{v+k}(z)",
    "$K_v(z)$"
);
sequence!(
    bessel_ke_seq,
    bessel_ke,
    K,
    2,
    "Scaled modified Bessel function $e^z K_v(z)$",
    "e^z K_{v+k}(z)",
    "scaled $K_v(z)$"
);
sequence!(
    hankel_1_seq,
    hankel_1,
    H1,
    1,
    "Hankel function of the first kind, $H_v^{(1)}(z)$,",
    "H_{v+k}^{(1)}(z)",
    "$H_v^{(1)}(z)$",
    hankel
);
sequence!(
    hankel_1e_seq,
    hankel_1e,
    H1,
    2,
    "Scaled Hankel function $e^{-iz} H_v^{(1)}(z)$",
    "e^{-iz} H_{v+k}^{(1)}(z)",
    "scaled $H_v^{(1)}(z)$",
    hankel
);
sequence!(
    hankel_2_seq,
    hankel_2,
    H2,
    1,
    "Hankel function of the second kind, $H_v^{(2)}(z)$,",
    "H_{v+k}^{(2)}(z)",
    "$H_v^{(2)}(z)$",
    hankel
);
sequence!(
    hankel_2e_seq,
    hankel_2e,
    H2,
    2,
    "Scaled Hankel function $e^{iz} H_v^{(2)}(z)$",
    "e^{iz} H_{v+k}^{(2)}(z)",
    "scaled $H_v^{(2)}(z)$",
    hankel
);
