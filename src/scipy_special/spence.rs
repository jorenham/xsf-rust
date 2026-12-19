use num_complex::Complex64;

use crate::consts::FRAC_PI_SQ_6;
use crate::xsf::c64::{C64, ViaC64, c64};
use crate::xsf::cephes::polevl::polevl;

// Coefficients B_(2k)/(2k + 1)! for k = 10, ..., 1.
const BERNOULLI: [f64; 10] = [
    -174_611.0 / (330.0 * 51_090_942_171_709_440_000.0),
    43_867.0 / (798.0 * 121_645_100_408_832_000.0),
    -3617.0 / (510.0 * 355_687_428_096_000.0),
    7.0 / (6.0 * 1_307_674_368_000.0),
    -691.0 / (2730.0 * 6_227_020_800.0),
    5.0 / (66.0 * 39_916_800.0),
    -1.0 / (30.0 * 362_880.0),
    1.0 / (42.0 * 5040.0),
    -1.0 / (30.0 * 120.0),
    1.0 / (6.0 * 6.0),
];

// Li2(w) = sum B_n u^(n+1)/(n+1)!, u = -log(1 - w).
// For |w| ≤ 1 and Re(w) ≤ 1/2, 1/2 ≤ |1 - w| ≤ 2 and |arg(1 - w)| ≤ π/3.
// Thus q = |u/(2π)|^2 < 0.04. Since |B_(2k)|/(2k)! = 2*ζ(2k)/(2π)^(2k),
// the tail after k = 10 is bounded by |u| * 2*ζ(2)*q^11/(23*(1 - q)) < 2^-53 * |u|.
#[inline]
fn dilog_series(u: C64) -> C64 {
    let u2 = u * u;
    u + u2 * (u * polevl(u2, &BERNOULLI) - 0.25)
}

#[inline]
fn cspence(z: C64) -> C64 {
    if !z.is_finite() {
        return C64::NAN;
    }
    if z == C64::ZERO {
        return c64(FRAC_PI_SQ_6, 0.0);
    }

    // Unlike in xsf, reduce Li2(1 - z) to a Bernoulli series using DLMF 25.12.4 and 25.12.6.
    let (x, y) = (z.re, z.im);
    let y2 = y * y;
    if x < 0.5 && x * x + y2 <= 1.0 {
        // Reflection leaves Li2(z). Expand |1 - z|^2 - 1 before rounding 1 - x.
        let u = c64(-0.5 * (x * (x - 2.0) + y2).ln_1p(), y.atan2(1.0 - x));
        return FRAC_PI_SQ_6 + (z.ln() * u - dilog_series(u));
    }

    let v = z - 1.0;
    let r2 = v.re * v.re + y2;
    if r2 <= 1.0 {
        if v == C64::ZERO {
            return C64::ZERO;
        }
        // Here Re(z) >= 1/2. Keep |z|^2 - 1 accurate near z = 1.
        let u = c64(-0.5 * (v.re * (x + 1.0) + y2).ln_1p(), -y.atan2(x));
        return dilog_series(u);
    }

    let log_v = v.ln();
    let mut half_log_sq = 0.5 * (log_v * log_v);
    if log_v.im.abs() < f64::MIN_POSITIVE && y.is_normal() {
        // Unlike in xsf, keep a subnormal Im(log(v)^2/2) accurate: here Im(log(v)) ≈ y/Re(v), which
        // loses bits once rounded.
        half_log_sq.im = log_v.re * y / v.re;
    }
    if !r2.is_finite() {
        // If |v|^2 overflows, the reciprocal series is smaller than 2^-511.
        return -FRAC_PI_SQ_6 - half_log_sq;
    }

    // Inversion leaves Li2(-1/v). Its argument has real part <= 1/2 since |z| >= 1.
    // For u = -log(1 + 1/v), |1 + 1/v|^2 - 1 = (2*Re(z) - 1)/|v|^2.
    let inv_r2 = r2.recip();
    let u = c64(-0.5 * ((2.0 * x - 1.0) * inv_r2).ln_1p(), (y * inv_r2).atan2(1.0 + v.re * inv_r2));
    -FRAC_PI_SQ_6 - dilog_series(u) - half_log_sq
}

pub trait SpenceArg: crate::sealed::Sealed {
    fn spence(self) -> Self;
}

impl SpenceArg for f64 {
    #[inline]
    fn spence(self) -> Self {
        crate::xsf::cephes::spence(self)
    }
}

impl SpenceArg for Complex64 {
    #[inline]
    fn spence(self) -> Self {
        self.via(cspence)
    }
}

/// Spence's function for real or complex argument, also known as the dilogarithm
///
/// Corresponds to [`scipy.special.spence`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.spence.html
///
/// # Definition
///
/// $$
/// \mathrm{spence}(z) = \int_1^z \frac{\ln t}{1 - t} \dd t = \Li_2(1 - z)
/// $$
///
/// where $\Li_2$ is the dilogarithm [^DLMF], so that $\Li_2(z)$ is `spence(1 - z)`.
///
/// - Returns `NaN` for `f64` $x < 0$.
///
/// # See also
/// - [`polylog`](crate::polylog): polylogarithm $\Li_s(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/25.12.E2>.
#[doc(alias = "dilogarithm", alias = "li2")]
#[must_use]
#[inline]
pub fn spence<T: SpenceArg>(z: T) -> T {
    z.spence()
}
