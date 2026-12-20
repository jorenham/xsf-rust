//! Carlson symmetric elliptic integrals, translated into pure Rust from `xsf/cpu/ellint_carlson.h`
//! and `xsf/ellint_carlson/*.hh` (scipy/xsf@d5182c3).
//!
//! The C++ functions return an `ExitStatus` and write the result to an output argument; here they
//! return both as a tuple. `set_error` is a no-op in our build of xsf, so the status is discarded.

mod argcheck;
mod arith_aux;
mod arithmetic;
mod common;
mod component;
mod rc;
mod rd;
mod rf;
mod rg;
mod rj;
mod typing;

use num_complex::Complex64;

use self::typing::Num as _;
use crate::xsf::c64::C64;

const ELLINT_CARLSON_RERR: f64 = 5e-16;

pub trait CarlsonArg: crate::sealed::Sealed + Sized {
    fn elliprc(self, y: Self) -> Self;
    fn elliprd(self, y: Self, z: Self) -> Self;
    fn elliprf(self, y: Self, z: Self) -> Self;
    fn elliprg(self, y: Self, z: Self) -> Self;
    fn elliprj(self, y: Self, z: Self, p: Self) -> Self;
}

/// `CarlsonArg` for the public type `$T`, computed with the type `$U`
macro_rules! impl_carlson_arg {
    ($T:ty, $U:ty, $rc:path, $rj:path) => {
        impl CarlsonArg for $T {
            #[inline]
            fn elliprc(self, y: Self) -> Self {
                let [x, y] = [self, y].map(Into::into);
                $rc(x, y, ELLINT_CARLSON_RERR).1.into()
            }
            #[inline]
            fn elliprd(self, y: Self, z: Self) -> Self {
                let [x, y, z] = [self, y, z].map(Into::into);
                let value = rd::rd::<$U>(x, y, z, ELLINT_CARLSON_RERR).1;
                // Unlike in xsf, check the small component as R_J with p = z (DLMF 19.16.5).
                value.refine([x, y, z], Some(z)).into()
            }
            #[inline]
            fn elliprf(self, y: Self, z: Self) -> Self {
                let [x, y, z] = [self, y, z].map(Into::into);
                rf::rf::<$U>(x, y, z, ELLINT_CARLSON_RERR).1.into()
            }
            #[inline]
            fn elliprg(self, y: Self, z: Self) -> Self {
                let [x, y, z] = [self, y, z].map(Into::into);
                let value = rg::rg::<$U>(x, y, z, ELLINT_CARLSON_RERR).1;
                // Unlike in xsf, refine a small component lost to cancellation or small arguments.
                value.refine([x, y, z], None).into()
            }
            #[inline]
            fn elliprj(self, y: Self, z: Self, p: Self) -> Self {
                let [x, y, z, p] = [self, y, z, p].map(Into::into);
                // Unlike in xsf, check the small component after rescaling.
                $rj(x, y, z, p).refine([x, y, z], Some(p)).into()
            }
        }
    };
}

impl_carlson_arg!(f64, f64, rc::rc_real, rj::rj::<f64>);
impl_carlson_arg!(Complex64, C64, rc::rc::<C64>, rj::rj_cplx);

/// Real R_C by duplication as in xsf, so that `ellipcel` and `ellippiinc` keep their rounding.
#[inline]
pub(super) fn elliprc_duplication(x: f64, y: f64) -> f64 {
    rc::rc(x, y, ELLINT_CARLSON_RERR).1
}

/// Degenerate symmetric elliptic integral $R_C(x, y)$ for real or complex input
///
/// Corresponds to [`scipy.special.elliprc`][elliprc].
///
/// [elliprc]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.elliprc.html
///
/// # Definition
///
/// $$
/// R_C(x, y) = \frac{1}{2} \int_0^\infty \frac{\dd t}{\sqrt{t + x} (t + y)} = R_F(x, y, y)
/// $$
///
/// where the square root is principal, and the Cauchy principal value is taken for $y < 0$ [^DLMF].
///
/// # See also
/// - [`elliprf`]: Completely-symmetric elliptic integral of the first kind
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.2.E17> and
///   <https://dlmf.nist.gov/19.16.E6>.
#[must_use]
#[inline]
pub fn elliprc<T: CarlsonArg>(x: T, y: T) -> T {
    x.elliprc(y)
}

/// Symmetric elliptic integral of the second kind $R_D(x, y, z)$ for real or complex input
///
/// Corresponds to [`scipy.special.elliprd`][elliprd].
///
/// [elliprd]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.elliprd.html
///
/// # Definition
///
/// $$
/// R_D(x, y, z) = \frac{3}{2} \int_0^\infty
/// \frac{\dd t}{\sqrt{t + x} \sqrt{t + y} \sqrt{t + z} (t + z)} = R_J(x, y, z, z)
/// $$
///
/// where each square root is principal [^DLMF].
///
/// # See also
/// - [`elliprj`]: Symmetric elliptic integral of the third kind
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.16.E5>.
#[must_use]
#[inline]
pub fn elliprd<T: CarlsonArg>(x: T, y: T, z: T) -> T {
    x.elliprd(y, z)
}

/// Completely-symmetric elliptic integral of the first kind $R_F(x, y, z)$ for real or complex
/// input
///
/// Corresponds to [`scipy.special.elliprf`][elliprf].
///
/// [elliprf]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.elliprf.html
///
/// # Definition
///
/// $$
/// R_F(x, y, z) = \frac{1}{2} \int_0^\infty \frac{\dd t}{\sqrt{t + x} \sqrt{t + y} \sqrt{t + z}}
/// $$
///
/// where each square root is principal [^DLMF].
///
/// # See also
/// - [`elliprg`]: Completely-symmetric elliptic integral of the second kind
/// - [`ellipk`](crate::ellipk): Complete elliptic integral of the first kind, $K(m) = R_F(0, 1 - m,
///   1)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.16.E1>.
#[must_use]
#[inline]
pub fn elliprf<T: CarlsonArg>(x: T, y: T, z: T) -> T {
    x.elliprf(y, z)
}

/// Completely-symmetric elliptic integral of the second kind $R_G(x, y, z)$ for real or complex
/// input
///
/// Corresponds to [`scipy.special.elliprg`][elliprg].
///
/// [elliprg]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.elliprg.html
///
/// # Definition
///
/// $$
/// R_G(x, y, z) = \frac{1}{4} \int_0^\infty \frac{t}{\sqrt{t + x} \sqrt{t + y} \sqrt{t + z}}
/// \left(\frac{x}{t + x} + \frac{y}{t + y} + \frac{z}{t + z}\right) \dd t
/// $$
///
/// where each square root is principal [^DLMF].
///
/// # See also
/// - [`elliprf`]: Completely-symmetric elliptic integral of the first kind
/// - [`ellipe`](crate::ellipe): Complete elliptic integral of the second kind,
///   $E(m) = 2 R_G(0, 1 - m, 1)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.16.E2_5>.
#[must_use]
#[inline]
pub fn elliprg<T: CarlsonArg>(x: T, y: T, z: T) -> T {
    x.elliprg(y, z)
}

/// Symmetric elliptic integral of the third kind $R_J(x, y, z, p)$ for real or complex input
///
/// Corresponds to [`scipy.special.elliprj`][elliprj].
///
/// [elliprj]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.elliprj.html
///
/// # Definition
///
/// $$
/// R_J(x, y, z, p) = \frac{3}{2} \int_0^\infty
/// \frac{\dd t}{\sqrt{t + x} \sqrt{t + y} \sqrt{t + z} (t + p)}
/// $$
///
/// where each square root is principal, and the Cauchy principal value is taken for real $x, y, z
/// \ge 0$ and $p < 0$ [^DLMF].
///
/// - For complex arguments near the negative real cut, one component of the result may be `NaN`
///   while the other is finite.
///
/// # See also
/// - [`elliprd`]: Symmetric elliptic integral of the second kind
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/19.16.E2>.
#[must_use]
#[inline]
pub fn elliprj<T: CarlsonArg>(x: T, y: T, z: T, p: T) -> T {
    x.elliprj(y, z, p)
}

#[cfg(test)]
mod tests {
    use num_complex::{Complex64, c64};

    use super::{C64, ELLINT_CARLSON_RERR, elliprd, elliprj, rd, rj};

    fn check_rd(x: Complex64, y: Complex64, z: Complex64, expected: f64) {
        let raw = rd::rd::<C64>(x.into(), y.into(), z.into(), ELLINT_CARLSON_RERR).1;
        let v = elliprd(x, y, z);
        assert!((v.im - expected).abs() <= (raw.im - expected).abs(), "{v:?} vs {raw:?}");
    }

    fn check_rj(x: Complex64, y: Complex64, z: Complex64, p: Complex64, expected: f64) {
        let raw = rj::rj_cplx(x.into(), y.into(), z.into(), p.into());
        let v = elliprj(x, y, z, p);
        assert!((v.im - expected).abs() <= (raw.im - expected).abs(), "{v:?} vs {raw:?}");
    }

    #[test]
    fn refine_preserves_small_rd_components() {
        // Cancellation makes the duplication error depend on libm. Refinement must not increase it.
        // The references are from Arb at the exact binary64 inputs.
        let x = c64(1.000_000_001, 3e-7);
        let z = c64(1.0, -1e-7);
        check_rd(x, c64(0.0, 1e-40), z, 2.208_771_924_143_971_2e-16);
        let x = c64(1.000_000_001, 5e-8);
        let z = c64(1.0, -1.6e-8);
        check_rd(x, c64(0.0, 2e-75), z, -1.767_145_830_092_376e-9);
    }

    #[test]
    fn refine_preserves_small_rj_components() {
        // The references are from Arb at the exact binary64 inputs.
        let x = c64(1.000_000_000_000_001, 3e-5);
        let z = c64(1.0, -1e-5);
        check_rj(x, c64(1e-20, -3e-20), z, z, 3.119_386_320_185_248_6e-10);
        let x = c64(1.000_000_001, 1.8e-7);
        let z = c64(1.0, -6e-8);
        check_rj(x, c64(5e-42, -6e-42), z, z, 1.325_406_086_121_912e-16);
        let x = c64(0.253_279_9, 0.6832);
        let p = c64(8.845e-5, -0.6957);
        check_rj(x, c64(0.1819, 0.4423), c64(1.29, 1.097), p, 2.626_819_415_474_921_7e-8);
        let x = c64(0.5701, -1.113_357_16);
        let z = c64(0.2207, 0.3981);
        check_rj(x, c64(0.000_641_7, -0.5915), z, z, 2.416_033_919_837_483_3e-8);
    }
}
