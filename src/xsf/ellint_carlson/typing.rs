//! Translated into pure Rust from `xsf/ellint_carlson/ellint_typing.hh` (scipy/xsf@d5182c3).
//!
//! The C++ templates are generic over the real or complex floating-point type `T`, with
//! `RT = typing::decplx_t<T>` the underlying real type. Here `T` is generic over [`Num`], which
//! is implemented for `f64` and `C64`, and `RT` is always `f64`. The C++ overloads that are
//! selected by template matching on real or complex `T` (`typing::real_only` and
//! `typing::cplx_only`) are the methods of [`Num`].

use core::ops::Add;

use super::{argcheck, arithmetic, rg, rj};
use crate::consts::SQRT_EPSILON;
use crate::xsf::c64::C64;
use crate::xsf::complex;

/// The arithmetic of `T` in C++ ([`complex::Num`]), extended with `ellint_carlson` specifics
///
/// Note that `T + RT` and `T * RT` are component-wise in C++, which differs from `T + T(RT)` if
/// the imaginary part is `-0.0`.
pub(crate) trait Num: complex::Num + PartialEq + Add<f64, Output = Self> {
    /// `typing::nan<T>()`
    const NAN: Self;
    /// `typing::huge<T>()`
    const HUGE: Self;

    /// `argcheck::too_small(x)`
    fn too_small(self) -> bool;
    /// `argcheck::ph_good(x)`
    fn ph_good(self) -> bool;
    /// `argcheck::isinf(x)`
    fn isinf(self) -> bool;
    /// `argcheck::isconj(x, y)`
    fn isconj(self, y: Self) -> bool;

    /// `arithmetic::ndot2(x, y, n)`
    fn ndot2(x: &[Self], y: &[Self], n: usize) -> Self;
    /// `arithmetic::dcomp_horner(x, poly, degree)`
    fn dcomp_horner(self, poly: &[f64], degree: usize) -> Self;
    /// `arithmetic::aux::rg_dot2_acc(fac, term, acc, cor)`
    fn rg_dot2_acc(fac: f64, term: Self, acc: &mut Self, cor: &mut Self);
    /// `rjimpl::safe_atan_sqrt_div(x)`
    fn safe_atan_sqrt_div(self) -> Self;

    /// Recover a tiny component of R_J (including R_D) or, for `None`, R_G.
    fn refine(self, _xyz: [Self; 3], _p: Option<Self>) -> Self {
        self
    }

    /// The max norm `max(|Re x|, |Im x|)`
    #[inline]
    fn max_norm(self) -> f64 {
        self.real().abs().max(self.imag().abs())
    }
}

impl Num for f64 {
    const NAN: Self = f64::NAN;
    const HUGE: Self = f64::INFINITY;

    #[inline]
    fn too_small(self) -> bool {
        argcheck::too_small(self)
    }
    #[inline]
    fn ph_good(self) -> bool {
        argcheck::ph_good(self)
    }
    #[inline]
    fn isinf(self) -> bool {
        self.is_infinite()
    }
    #[inline]
    fn isconj(self, y: Self) -> bool {
        // `std::conj(y)` is `std::complex<double>(y, -0.0)` for real `y`, so `x - std::conj(y)`
        // has a zero imaginary part
        argcheck::too_small(self - y)
    }

    #[inline]
    fn ndot2(x: &[Self], y: &[Self], n: usize) -> Self {
        arithmetic::ndot2_real(x, y, n)
    }
    #[inline]
    fn dcomp_horner(self, poly: &[f64], degree: usize) -> Self {
        arithmetic::dcomp_horner_real(self, poly, degree)
    }
    #[inline]
    fn rg_dot2_acc(fac: f64, term: Self, acc: &mut Self, cor: &mut Self) {
        arithmetic::fdot2_acc(fac, term, acc, cor);
    }
    #[inline]
    fn safe_atan_sqrt_div(self) -> Self {
        rj::safe_atan_sqrt_div(self)
    }
}

impl Num for C64 {
    /* Complexified specialisation, with the complex NaN and infinity as
     * return values. */
    const NAN: Self = C64::NAN;
    const HUGE: Self = C64::INFINITY;

    #[inline]
    fn refine(self, xyz: [Self; 3], p: Option<Self>) -> Self {
        // A normwise rounding error can cost at least half the bits of the smaller part.
        if self.min_component_abs() <= SQRT_EPSILON * self.linf_norm().max(f64::MIN_POSITIVE) {
            super::component::refine(self, xyz, p)
        } else {
            self
        }
    }

    #[inline]
    fn too_small(self) -> bool {
        argcheck::too_small_cplx(self)
    }
    #[inline]
    fn ph_good(self) -> bool {
        argcheck::ph_good_cplx(self)
    }
    #[inline]
    fn isinf(self) -> bool {
        self.re.is_infinite() || self.im.is_infinite()
    }
    #[inline]
    fn isconj(self, y: Self) -> bool {
        argcheck::too_small_cplx(self - y.conj())
    }

    #[inline]
    fn ndot2(x: &[Self], y: &[Self], n: usize) -> Self {
        arithmetic::ndot2_cplx(x, y, n)
    }
    #[inline]
    fn dcomp_horner(self, poly: &[f64], degree: usize) -> Self {
        arithmetic::dcomp_horner_cplx(self, poly, degree)
    }
    #[inline]
    fn rg_dot2_acc(fac: f64, term: Self, acc: &mut Self, cor: &mut Self) {
        rg::rg_dot2_acc_cplx(fac, term, acc, cor);
    }
    #[inline]
    fn safe_atan_sqrt_div(self) -> Self {
        rj::safe_atan_sqrt_div_cplx(self)
    }
}
