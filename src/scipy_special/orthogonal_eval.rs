//! Translated from `xsf/orthogonal_eval.h` (scipy/xsf@21e4d6e) and `xsf/cpu/orthogonal_eval.h`
//! (scipy/xsf@e1800e8).
//!
//! - <https://github.com/scipy/xsf/blob/21e4d6e/include/xsf/orthogonal_eval.h>
//! - <https://github.com/scipy/xsf/blob/e1800e8/include/xsf/cpu/orthogonal_eval.h>

use core::array;
use core::f64::consts::{FRAC_1_SQRT_2, LN_2, PI, SQRT_2};
use core::ops::{Add, Div, Mul, Range, RangeInclusive};
use num_bigint::BigInt;
use num_complex::Complex;
use num_traits::Zero;

use self::sealed::{PointBuffer, PointValues};

use crate::consts::{DENORM_MIN, EPSILON_SQ, LN_EPSILON, LN_PI, SQRT_EPSILON, SQRT_PI};
use crate::ext::fixed;
use crate::ext::{
    HYP2F1_RECUR_MAXITER, HYP2F1_RECUR_TOL, Scaled, abs_gamma_ratio_dd, chu_vandermonde,
    exp_rounded, exp_rounded_times, hyp1f1_dd, hyp2f1_poly_dd, hyp2f1_recur, jacobi_pfaff_dd,
    jacobi_pfaff_pair, jacobi_powers, jacobi_seed, jacobi_tail_ratio, legendre_pair_dd,
    legendre_seed, legendre_seeds_dd, legendre_series, ln_abs_gamma_ratio_dd, ln_dd,
    mul_gamma_ratio, scaled_gamma_ratio_dd,
};
use crate::utils::{integer_distance, is_neg_int, is_nonpos_int, neg_if_odd, neg_one_pow, pow2};
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::consts::{MACHEP, MAXGAM, MAXLOG, MINLOG};
use crate::xsf::cephes::dd_real::{
    DoubleDouble as Dd, dd, frexp_f64, ldexp_f64, quick_two_sum, two_prod, two_prod_split, two_sum,
};
use crate::xsf::cephes::hyp2f1::{
    HYP2F1_EPS, HYP2F1_ETHRESH, HYP2F1_MAXITER, HYP2F1_RECUR_MIN, HYP2F1_RECUR_NEAR1, near_poly,
};
use crate::xsf::cephes::{gamma, poch, psi};
use crate::xsf::{
    BINOM_PRODUCT_MAX, ComplexDd, Effort, MAX_SERIES_ITERATIONS, Real, hyp2f1_at_offset,
    hyp2f1_continued_c64, hyp2f1_fixed_c64, hyp2f1_near_divergence, hyp2f1_taylor_c64, kahan_step,
    laguerre_large_n, laguerre_large_x, laguerre_poly, laguerre_poly_from, laguerre_step,
    laguerre_tol, nonnegative_degree, offset_terms, reflection_cos_sin, sinpi, sinpi_sub,
    xsf_binom,
};

/// The degrees `n` with an exact `n - 1`
const EXACT_N_MINUS_1: RangeInclusive<f64> = 1.0..=2.0 / f64::EPSILON;

/// The `|x|` below which `hyp2f1_sh` uses `gegenbauer_hyp2f1_origin` for odd integer degrees
/// with real `x` and all integer degrees with complex `x`, and the shared cutoff of the other
/// near-origin series and recurrences of integer degrees
const ORIGIN_RADIUS: f64 = 1e-5;

/// Whether the integer degree `n` uses the origin methods at `|x|`: below `ORIGIN_RADIUS`, and for
/// odd `n` also where `n |x| < 1`, a heuristic for the region near the zero at the origin
#[inline]
#[expect(
    clippy::needless_bitwise_bool,
    reason = "a branch on the parity mispredicts"
)]
fn near_origin(n: i64, x: f64) -> bool {
    x < ORIGIN_RADIUS || (n % 2 == 1) & (n as f64 * x < 1.0)
}

// The cubic recurrence coefficient overflows if comparable parameters reach this size.
const JACOBI_QUADRATIC_MIN_PARAM: f64 = pow2(342);

// Rust 1.88 and older miss that associated type bounds reach `PointValues` and `PointBuffer`.
#[allow(unreachable_pub)]
mod sealed {
    use core::ops::{MulAssign, Neg};

    use super::{chebyshev_abscissa, map_points};

    pub trait PointInput: Sized {}

    impl<Z: OrthoPolyArg> PointInput for Z {}
    impl<const L: usize> PointInput for [f64; L] {}
    impl PointInput for &[f64] {}

    pub trait RealPointInput: PointInput {
        type Buffer: PointBuffer + From<Self>;

        #[inline]
        fn with_buffer(self, eval: impl FnOnce(&mut Self::Buffer)) -> Self::Buffer {
            let mut points = self.into();
            eval(&mut points);
            points
        }
    }

    impl<const L: usize> RealPointInput for [f64; L] {
        type Buffer = Self;
    }

    impl RealPointInput for &[f64] {
        type Buffer = Vec<f64>;
    }

    pub trait PointValues: Sized {
        fn scale(self, factor: f64) -> Self;
    }

    impl<Z: OrthoPolyArg> PointValues for Z {
        #[inline]
        fn scale(self, factor: f64) -> Self {
            self * factor
        }
    }

    impl<const L: usize> PointValues for [f64; L] {
        #[inline]
        fn scale(self, factor: f64) -> Self {
            self.map(|x| x * factor)
        }
    }

    impl PointValues for Vec<f64> {
        #[inline]
        fn scale(mut self, factor: f64) -> Self {
            map_points(&mut self, |x| x * factor);
            self
        }
    }

    // Carry the array length through the batch kernels so their loops can specialize.
    pub trait PointBuffer: PointValues + AsMut<[f64]> {}

    impl<const L: usize> PointBuffer for [f64; L] {}
    impl PointBuffer for Vec<f64> {}

    pub trait OrthoPolyArg:
        crate::xsf::Hyp2F1Arg
        + crate::xsf::Hyp1F1Arg
        + num_traits::NumOps<f64>
        + num_traits::NumOps
        + MulAssign
        + Neg<Output = Self>
        + num_traits::One
        + Into<num_complex::Complex64>
        + From<f64>
        + Copy
    {
        const ZERO: Self;

        fn is_finite(&self) -> bool;
        fn is_nan(&self) -> bool;

        /// The absolute value
        fn norm(&self) -> f64;

        /// `Some(x)` if `Self` is `f64`
        fn as_f64(&self) -> Option<f64>;

        /// Whether a real argument lies on the open cut for a fractional degree.
        #[inline]
        fn on_cut(&self, n: f64, left: f64) -> bool {
            // Check before the shift can round to the endpoint or hyp2f1 can treat a
            // near-integer upper parameter as terminating (DLMF 15.2.3).
            self.as_f64().is_some_and(|x| x < left) && n.fract() != 0.0
        }

        /// `Some(x)` if `x` is real
        fn as_real(&self) -> Option<f64>;

        /// The real part
        fn re(&self) -> f64;

        /// Assemble independently scaled components.
        fn from_parts(re: f64, _im: f64) -> Self {
            Self::from(re)
        }

        /// Multiply by the positive coefficient `1 + a` without rounding the coefficient.
        fn scale_by_one_plus(self, a: f64) -> Self;

        /// `self c` and its rounding error (each part, if complex)
        fn scale_rounding(self, c: f64) -> (Self, Self);

        /// `self z` and its rounding error, to first order if complex
        fn mul_rounding(self, z: Self) -> (Self, Self);

        /// `self` times `2^e` (each part, if complex)
        fn ldexp(self, e: i32) -> Self;

        fn chebyshev_fractional<const SECOND: bool, const SHIFTED: bool>(
            self,
            n: f64,
        ) -> Option<Self>;

        /// `2F1(-n, b; c; (1 - x) / 2)`, where `b` is `n + lam` (rounded), and `sym` says if
        /// `lam + 1 = 2c` (the Gegenbauer case), with an exact `lam` for real x
        #[inline]
        fn hyp2f1_sh(self, n: f64, b: f64, c: f64, lam: f64, sym: bool) -> Self {
            let shapes = [super::two_sum(c, -1.0), super::two_sum(lam, -c), (1.0, 0.0)];
            self.hyp2f1_sh_shapes(n, b, c, lam, sym, shapes, 0.0, false)
                .0
        }

        /// `hyp2f1_sh`, with the unrounded Jacobi shapes `[c - 1, lam - c]` and a normalization `s`
        /// (as high and low words) for its degree recurrence, and whether that gave the value,
        /// which it multiplies by (s)_n / Γ(n + 1), for a recurrence `seed` or a result. That
        /// recurrence can use the rounding error `lo` of `self`.
        #[inline]
        fn hyp2f1_sh_shapes(
            self,
            n: f64,
            b: f64,
            c: f64,
            lam: f64,
            sym: bool,
            shapes: [(f64, f64); 3],
            lo: f64,
            seed: bool,
        ) -> (Self, bool) {
            self.hyp2f1_sh_recurrence(n, b, c, lam, sym).map_or_else(
                || self.hyp2f1_sh_series(n, b, c, lam, shapes, lo, seed),
                |y| (y, false),
            )
        }

        /// `hyp2f1_sh` by the recurrence of the integer degrees of the Gegenbauer case, if it
        /// is used for `Self` and those parameters, and finite
        fn hyp2f1_sh_recurrence(self, n: f64, b: f64, c: f64, lam: f64, sym: bool) -> Option<Self>;

        /// `hyp2f1_sh_shapes` without `hyp2f1_sh_recurrence`
        fn hyp2f1_sh_series(
            self,
            n: f64,
            b: f64,
            c: f64,
            lam: f64,
            shapes: [(f64, f64); 3],
            lo: f64,
            seed: bool,
        ) -> (Self, bool);

        /// `2F1(a, b; c; (1 - x) / 2)` by Pfaff's transformation (DLMF 15.8.1) in the exact
        /// `t = (1 + x) / 2`, for complex x near -1 where that is more accurate
        #[inline]
        fn hyp2f1_left_pfaff(self, _a: f64, _b: f64, _c: f64) -> Option<Self> {
            None
        }
    }

    impl OrthoPolyArg for f64 {
        const ZERO: Self = 0.0;

        #[inline]
        fn is_finite(&self) -> bool {
            (*self).is_finite()
        }

        #[inline]
        fn is_nan(&self) -> bool {
            (*self).is_nan()
        }

        #[inline]
        fn norm(&self) -> f64 {
            self.abs()
        }

        #[inline]
        fn as_f64(&self) -> Option<f64> {
            Some(*self)
        }

        #[inline]
        fn as_real(&self) -> Option<f64> {
            Some(*self)
        }

        #[inline]
        fn re(&self) -> f64 {
            *self
        }

        #[inline]
        fn scale_by_one_plus(self, a: f64) -> Self {
            a.mul_add(self, self).copysign(self)
        }

        #[inline]
        fn scale_rounding(self, c: f64) -> (Self, Self) {
            super::two_prod_split(self, c)
        }

        #[inline]
        fn mul_rounding(self, z: Self) -> (Self, Self) {
            self.scale_rounding(z)
        }

        #[inline]
        fn ldexp(self, e: i32) -> Self {
            super::ldexp_f64(self, e)
        }

        #[inline]
        fn chebyshev_fractional<const SECOND: bool, const SHIFTED: bool>(
            self,
            n: f64,
        ) -> Option<Self> {
            let interior = if SHIFTED {
                0.0 < self && self < 1.0
            } else {
                self.abs() < 1.0
            };
            interior.then(|| {
                super::chebyshev_fractional::<SECOND>(n, chebyshev_abscissa::<SHIFTED>(self))
            })
        }

        #[inline]
        fn hyp2f1_sh_series(
            self,
            n: f64,
            b: f64,
            c: f64,
            lam: f64,
            shapes: [(f64, f64); 3],
            lo: f64,
            seed: bool,
        ) -> (Self, bool) {
            let [alpha, beta, _] = shapes.map(|(hi, lo)| super::dd(hi, lo));
            let w = super::half_1mx(self, lo);
            // Unlike in xsf, sum the series of a low degree directly.
            super::jacobi_low_degree(n, [alpha, beta], w, || {
                super::hyp2f1_sh_series(self, n, b, c, lam, shapes, lo, seed)
            })
        }

        #[inline]
        fn hyp2f1_sh_recurrence(self, n: f64, b: f64, c: f64, lam: f64, sym: bool) -> Option<Self> {
            // Unlike in xsf, odd integer degrees of the Gegenbauer case use the three-term
            // recurrence near the origin (as for complex z), where the series cancels
            // catastrophically to their small values (the even ones don't vanish there).
            // The candidate degree `-b` is used only if the supplied `n + lam` is exactly `b`, for
            // which `lam` must be exact as well (see `sym`), and infinite parameters are left to
            // the series.
            let nu = super::symmetric_degree(n, b, lam, 0.0);
            super::int_degree(nu, 0.0, 0.0)
                .filter(|&nu| nu % 2 == 1 && sym && c > 0.0 && lam.is_finite())
                .filter(|&n| super::near_origin(n.into(), self.abs()))
                .map(|n| super::gegenbauer_hyp2f1_origin(n, 0.5 * lam, self))
                .filter(OrthoPolyArg::is_finite)
        }
    }

    impl OrthoPolyArg for num_complex::Complex<f64> {
        const ZERO: Self = Self::ZERO;

        #[inline]
        fn is_finite(&self) -> bool {
            (*self).is_finite()
        }

        #[inline]
        fn is_nan(&self) -> bool {
            (*self).is_nan()
        }

        #[inline]
        fn norm(&self) -> f64 {
            Self::norm(*self)
        }

        #[inline]
        fn as_f64(&self) -> Option<f64> {
            None
        }

        #[inline]
        fn as_real(&self) -> Option<f64> {
            (self.im == 0.0).then_some(self.re)
        }

        #[inline]
        fn re(&self) -> f64 {
            self.re
        }

        fn from_parts(re: f64, im: f64) -> Self {
            Self::new(re, im)
        }

        #[inline]
        fn scale_by_one_plus(self, a: f64) -> Self {
            Self::new(self.re.scale_by_one_plus(a), self.im.scale_by_one_plus(a))
        }

        #[inline]
        fn scale_rounding(self, c: f64) -> (Self, Self) {
            let (re, re_err) = self.re.scale_rounding(c);
            let (im, im_err) = self.im.scale_rounding(c);
            (Self::new(re, im), Self::new(re_err, im_err))
        }

        #[inline]
        fn mul_rounding(self, z: Self) -> (Self, Self) {
            // the rounding errors of the four real products and the two sums
            let (rr, rr_err) = self.re.scale_rounding(z.re);
            let (ii, ii_err) = self.im.scale_rounding(z.im);
            let (ri, ri_err) = self.re.scale_rounding(z.im);
            let (ir, ir_err) = self.im.scale_rounding(z.re);
            let (re, re_err) = super::two_sum(rr, -ii);
            let (im, im_err) = super::two_sum(ri, ir);
            let err = Self::new(re_err + (rr_err - ii_err), im_err + (ri_err + ir_err));
            (Self::new(re, im), err)
        }

        #[inline]
        fn ldexp(self, e: i32) -> Self {
            Self::new(self.re.ldexp(e), self.im.ldexp(e))
        }

        #[inline]
        fn chebyshev_fractional<const SECOND: bool, const SHIFTED: bool>(
            self,
            n: f64,
        ) -> Option<Self> {
            // Unlike in xsf, use the real forms on the interior real axis.
            self.as_real()
                .and_then(|x| x.chebyshev_fractional::<SECOND, SHIFTED>(n))
                .map(Self::from)
                .or_else(|| super::chebyshev_fractional_complex::<SECOND, SHIFTED>(n, self))
        }

        #[inline]
        fn hyp2f1_sh_series(
            self,
            n: f64,
            b: f64,
            c: f64,
            lam: f64,
            shapes: [(f64, f64); 3],
            lo: f64,
            seed: bool,
        ) -> (Self, bool) {
            // Unlike in xsf, use `2F1(-n, n; 1/2; (1 - x) / 2) = cos(n acos(x))` (DLMF 15.4.12)
            // beyond the degrees of the recurrence, where the series cancels by more than the
            // `n eps` error of `n acos(x)`. At `x = -1`, `hyp2f1` uses Gauss's sum (DLMF 15.4.20).
            if b == n
                && c == 0.5
                && n >= super::MAX_RECURRENCE_DEGREE
                && self != Self::new(-1.0, 0.0)
                && super::series_loss(self, n) > n.ln()
            {
                // `acos(x) = -2i ln(sqrt((1 + x) / 2) + i sqrt((1 - x) / 2))`, without `1 - x^2`
                let i = Self::i();
                let w = ((self + 1.0) * 0.5).sqrt() + i * ((1.0 - self) * 0.5).sqrt();
                return ((w.ln() * (-2.0 * i) * n).cos(), false);
            }
            super::hyp2f1_sh_series(self, n, b, c, lam, shapes, lo, seed)
        }

        #[inline]
        fn hyp2f1_left_pfaff(self, a: f64, b: f64, c: f64) -> Option<Self> {
            // `1 + Re x` is exact by Sterbenz's lemma, and `|1 - 1/t| > 3` for `|t| < 1/4`
            let t = (self + 1.0) * 0.5;
            let r = t.norm();
            // heuristically, where rounding `w` costs more, about `ε / |t|`, than the `|a ln t| ε`
            // of the power
            (r < 0.25 && a.abs() * r * -r.ln() < 1.0)
                .then(|| t.powf(-a))
                .filter(|p| p.norm().is_normal())
                // (negated, so a zero `Im t` keeps its side of the cut)
                .map(|p| p * crate::hyp2f1(a, c - b, c, -(t.inv() - 1.0)))
                .filter(OrthoPolyArg::is_finite)
        }

        #[inline]
        fn hyp2f1_sh_recurrence(self, n: f64, b: f64, c: f64, lam: f64, sym: bool) -> Option<Self> {
            // Unlike in xsf, integer degrees of the Gegenbauer case `lam + 1 = 2c` use the
            // recurrence of `eval_gegenbauer`, since the complex series cancels catastrophically
            // for large degrees. Its `alpha = lam / 2` keeps the digits of a small `c`, which are
            // lost in `c - 1` in the Jacobi recurrence (so `c > 0` is checked directly).
            //
            // The candidate degree `-b` is used if `n + lam` is within `2 EPSILON |n|` of `b`
            // (the roundings of the sum that gives `b`, relative to `n`), not only if it is exact
            // as for real x, since the series cancels for large degrees.
            let nu = super::symmetric_degree(n, b, lam, 2.0 * f64::EPSILON);
            let p = super::int_degree(nu, 0.0, 0.0)
                .filter(|_| sym && c > 0.0)
                .map(|n| {
                    let z = if self.re < 0.0 { -self } else { self };
                    let mut p = if super::near_origin(n.into(), z.norm()) {
                        super::gegenbauer_hyp2f1_origin(n, 0.5 * lam, z)
                    } else {
                        super::gegenbauer_hyp2f1_l(i64::from(n), 0.5 * lam, z)
                    };
                    if self.re < 0.0 {
                        p = crate::utils::neg_if_odd(n, p);
                    } else if self.re == 0.0 {
                        // the parity (-1)^n makes Re (odd n) or Im (even n) zero
                        if n % 2 == 0 {
                            p.im = 0.0;
                        } else {
                            p.re = 0.0;
                        }
                    }
                    p
                });
            p.filter(OrthoPolyArg::is_finite)
        }
    }
}

/// The degree `n.max(-b)` of `2F1(-n, b; c; (1 - x) / 2)`, which is symmetric in `n` and
/// `-n - lam` for `b = n + lam`, if the rounded `b` is within `rtol |n|` of `n + lam`, else `n`
fn symmetric_degree(n: f64, b: f64, lam: f64, rtol: f64) -> f64 {
    let (s, e) = two_sum(n, lam);
    if ((s - b) + e).abs() <= rtol * n.abs() {
        n.max(-b)
    } else {
        n
    }
}

/// Pfaff's series with comparable negative upper parameters (DLMF 15.8.1).
fn right_pfaff(u: f64, lam: f64, c: f64, x: f64) -> Option<f64> {
    let v = Dd::new(u) + lam - c;
    // The terms add until k >= min(u, v), then the ratios have magnitude at most (x - 1)/(x + 1).
    let comparable = v >= 0.5 * u && v <= 2.0 * u;
    if !(comparable && (2.0..HYP2F1_MAXITER as f64).contains(&u) && c > 0.0 && c <= u) {
        return None;
    }
    let t = (Dd::new(x) + 1.0).mul_pwr2(0.5);
    let (sum, error) = jacobi_seed(u, -v, c, (t - 1.0) / t)?;
    // Correct the rounded base of t^u to first order.
    let y = t.hi.powf(u) * (sum + sum * (u * t.lo / t.hi));
    (error <= HYP2F1_ETHRESH * sum.abs() && y.is_normal()).then_some(y)
}

/// `hyp2f1_sh` without `hyp2f1_sh_recurrence`
fn hyp2f1_sh_series<Z: sealed::OrthoPolyArg>(
    x: Z,
    n: f64,
    b: f64,
    c: f64,
    lam: f64,
    shapes: [(f64, f64); 3],
    lo: f64,
    seed: bool,
) -> (Z, bool) {
    // Unlike in xsf, sum Pfaff's series directly with compensation for real 1 < x <= 7.
    if let Some(r) = x.as_f64()
        && r > 1.0
        && r <= 7.0
        && n.fract() != 0.0
        && let Some(y) = right_pfaff(symmetric_degree(n, b, lam, 0.0), lam, c, r)
    {
        return (Z::from(y), false);
    }
    // Unlike in xsf, try the recurrence in the degree where the hypergeometric series cancels
    // catastrophically for large non-integer degrees.
    let nu = n.max(-b); // the 2F1 is symmetric in n and -n - lam
    let w = x * -0.5 + 0.5;
    let mut y = None;
    let mut series = || *y.get_or_insert_with(|| hyp2f1_shifted([-n, b, c], x, w, seed));
    // the analytic continuation of the complex `hyp2f1` and its estimated error
    let continued = || match x.as_f64() {
        Some(_) => None,
        None => hyp2f1_continued_c64(-n, b, c, w.into()),
    };
    // Unlike in xsf, try the shared seeds alone off the real axis.
    let mut lossy = false;
    let mut recur = |shared_only| {
        let shapes = shapes.map(|(hi, lo)| dd(hi, lo));
        // the normalization (s)_n / Γ(n + 1) isn't symmetric in n and -n - lam
        let degrees = [nu, n];
        jacobi_hyp2f1_recurrence(
            x,
            degrees,
            [lam, c],
            shapes,
            lo,
            &mut series,
            continued,
            shared_only,
            &mut lossy,
        )
    };
    if w.into().im != 0.0
        && let Some(value) = recur(true)
    {
        return value;
    }
    let (y, normalized) = recur(false).unwrap_or_else(|| {
        let y = series().map_or_else(|| w.hyp2f1(-n, b, c, Effort::Quick), |(y, _)| y);
        (y, false)
    });
    // Unlike in xsf, check a lossy recurrence and its alternatives against one at a reduced beta.
    if lossy
        && let Some(r) = x.as_f64()
        && let Some((raised, error)) = jacobi_raised_recurrence(r, nu, lam, c)
        && !((y - raised).norm() <= (2.0 * error).max(HYP2F1_ETHRESH * raised.abs()))
    {
        return (Z::from(raised), false);
    }
    (y, normalized)
}

/// `g`, or the signed infinity of `2F1(-n, b; c; (1 - x) / 2)` where `g` is the NaN of an
/// overflowed recurrence in the degree
#[inline]
fn overflowed_hyp2f1<Z: sealed::OrthoPolyArg>(g: Z, [n, b, c]: [f64; 3], x: Z) -> Z {
    // Unlike in xsf. The Jacobi and Gegenbauer binomials are at least 1 for n >= 0 and c >= 1, so
    // there the product overflows too.
    if g.is_nan()
        && n >= 0.0
        && c >= 1.0
        && let Some(x) = x.as_f64()
        && let y = crate::hyp2f1(-n, b, c, 0.5 - 0.5 * x)
        && y.is_infinite()
    {
        Z::from(y)
    } else {
        g
    }
}

/// Whether the size `v` is finite, and didn't lose precision to underflow
fn in_range(v: f64) -> bool {
    (DENORM_MIN / HYP2F1_ETHRESH..=f64::MAX).contains(&v)
}

/// Whether the rounded product of `u` and `v` is that of the factors of these sizes, also where one
/// of those overflowed or lost precision to underflow
fn is_decided(u: f64, v: f64) -> bool {
    in_range(u) && in_range(v) || u >= 1.0 && v >= 1.0 || u < 1.0 && v < 1.0
}

/// `2F1(-n, c + n + b; c; w)` for `w < 1` at a separate scale
fn jacobi_hyp2f1_scaled(n: Dd, b: Dd, c: Dd, w: Dd) -> Option<Scaled> {
    let direct = || hyp2f1_recur(-n, c + n + b, c, w.hi);
    if w.hi == 0.0 {
        Some(Scaled::ONE)
    } else if w.hi <= 0.5 {
        direct()
    } else {
        // Rounding w perturbs (1 - w)^(-b), or ln(1 - w) for b near 0, so prefer Pfaff in 1 - w.
        let loss = b.hi.abs().max(1.0) * w.lo.abs() / (1.0 - w.hi);
        hyp2f1_left_pfaff_scaled(-n, -b - n, c, (Dd::ONE - w).hi)
            .filter(|f| f.err <= HYP2F1_RECUR_TOL)
            .or_else(|| {
                let f = direct()?;
                let err = f.err.max(loss);
                Some(Scaled { err, ..f })
            })
    }
}

/// `binom(n + a, n) 2F1(-n, c + n + b; c; (1 - x - lo) / 2)` for noninteger `n` with the 2F1 at a
/// separate scale, or `None` if it fails, or if the approximate 2F1 `g` shows an overflow
#[cold]
fn jacobi_scaled_product(g: f64, [n, a, b, c]: [Dd; 4], x: f64, lo: f64) -> Option<f64> {
    // Keep an overflow by more than a factor e, beyond the error of `g` except next to a zero,
    // where the infinity can have the wrong sign. (The scaled 2F1 fails at x = -1.)
    let ln_product = || g.abs().ln() + crate::binomln((n + a).hi, n.hi);
    if x == -1.0 || !(g.is_nan() || ln_product() < MAXLOG + 1.0) {
        return None;
    }
    let w = (Dd::ONE - x - lo) * 0.5;
    let f = jacobi_hyp2f1_scaled(n, b, c, w).filter(|f| f.err <= SQRT_EPSILON)?;
    mul_scaled(f.m, f.e, scaled_binom(n, a)?.mul_exp(f.l))
}

/// `y`, or `jacobi_rescaled` where that succeeds, if `y` is NaN or an infinite value of fractional
/// degree, or if `y` is out of range or lost digits of `lo` or of the distance to a pole, and lies
/// outside of the error bounds of `jacobi_rescaled`
#[inline]
fn jacobi_rescued<const MONIC: bool, Z: sealed::OrthoPolyArg>(
    y: Z,
    n: f64,
    shapes: [Dd; 2],
    x: Z,
    lo: f64,
) -> Z {
    // Unlike in xsf, also check values whose rounded parameters lose the distance to a pole, or
    // whose part (1 + x)^(-β) loses `lo` for α <= -1. (For a tiny n, `jacobi_rescaled` can lose n
    // next to c.)
    let [a, b] = shapes.map(|v| v.hi);
    let resolved = n.fract() != 0.0 && n.abs() * HYP2F1_RECUR_TOL > EPSILON_SQ * (1.0 + a.abs());
    let failed = y.is_nan() || resolved && !y.is_finite();
    let lost_lo = || a <= -1.0 && b * lo.abs() > HYP2F1_RECUR_TOL * (x + 1.0).norm();
    let lost_parameters = || loses_parameters::<MONIC>(n, shapes, keeps_alpha(n, a, &x));
    let lost = resolved && (!in_range(y.norm()) || lost_lo() || lost_parameters());
    // (the NaN on the real cut stays)
    retry_if((failed || lost) && !x.on_cut(n, -1.0), y, || {
        let (r, err) = jacobi_rescaled::<MONIC, _>(n, shapes, x, lo)?;
        // (then the error of y is larger than that of r)
        (failed || (y - r).norm() > 2.0 * err * r.norm()).then_some(r)
    })
}

/// Whether rounding the parameters `(-n, q; c)` of DLMF 18.5.7 to f64 loses the distance to a pole
/// of `Γ(c)`, `Γ(c + n)`, `Γ(q)`, or `Γ(c - q)` (DLMF 15.4.20), or of the normalization if `MONIC`
fn loses_parameters<const MONIC: bool>(n: f64, [a, b]: [Dd; 2], kept: bool) -> bool {
    let c = a + 1.0;
    let (v, q) = (c + n, c + b + n);
    let v_error = sum_error(n, a.hi);
    let q_error = if MONIC {
        // (the normalization takes q from q + n)
        sum_error(2.0 * n, a.hi + b.hi)
    } else {
        (q - (n + a.hi + b.hi + 1.0)).hi
    };
    let lost = |x: Dd, err: f64| loses_pole_offset(x.hi, err.abs() + a.lo.abs());
    // (unless `binom_alpha` kept it, the binomial takes α back from the rounded n + α)
    lost(c, if kept { 0.0 } else { v_error })
        || lost(v, v_error)
        || lost(q, q_error)
        // (for β >= 0, a larger term at x = -1 has no such factor (DLMF 15.8.4))
        || b.hi < 0.0 && lost(-b - n, q_error)
        || MONIC && lost(q + n, q_error)
}

/// `jacobi_rescued` at `x + lo = 2t - 1`
#[inline]
fn shifted_jacobi_rescued<const MONIC: bool, Z>(y: Z, n: f64, shapes: [Dd; 2], t: Z) -> Z
where
    Z: sealed::OrthoPolyArg,
{
    let lo = two_sum(2.0 * t.re(), -1.0).1;
    jacobi_rescued::<MONIC, _>(y, n, shapes, t * 2.0 - 1.0, lo)
}

/// `P_n^(α, β)(x + lo)`, divided by `binom(2n + α + β, n)` if `MONIC`, at a separate scale: by
/// `scaled_coeff` for integer degrees, and where that fails by `jacobi_scaled_2f1`; with its
/// relative error estimate
#[cold]
fn jacobi_rescaled<const MONIC: bool, Z: sealed::OrthoPolyArg>(
    n: f64,
    [a, b]: [Dd; 2],
    x: Z,
    lo: f64,
) -> Option<(Z, f64)> {
    let z = x.into();
    // (G is undefined at a negative integer degree and where its normalization vanishes)
    let undefined =
        || MONIC && n.fract() == 0.0 && (n < 0.0 || vanishing_binom(n, (a + b + 1.0).hi));
    if ![n, a.hi, b.hi, z.re, z.im].iter().all(|v| v.is_finite()) || undefined() {
        return None;
    }
    int_degree(n, 0.0, 0.0)
        .and_then(|_| jacobi_scaled_parts::<MONIC>(n, a, b, [z.re, lo, z.im]))
        .map(|parts| {
            let [re, im] = parts.map(|(v, e)| v.ldexp_rounded(e));
            (Z::from_parts(re, im), f64::EPSILON)
        })
        .or_else(|| jacobi_scaled_2f1::<MONIC, _>(n, [a, b], x, lo))
}

/// `jacobi_rescaled` by DLMF 18.5.7 in double-double parameters, with the 2F1 and the Gamma
/// functions at a separate scale
fn jacobi_scaled_2f1<const MONIC: bool, Z: sealed::OrthoPolyArg>(
    n: f64,
    [a, b]: [Dd; 2],
    x: Z,
    lo: f64,
) -> Option<(Z, f64)> {
    let c = a + 1.0;
    let q = c + b + n;
    // (the limit at an integer n depends on the path)
    let limit = n.fract() != 0.0 && is_neg_int(a.hi) && a.lo == 0.0;
    let (z, y) = if limit && -a.hi <= MAX_RECURRENCE_DEGREE {
        jacobi_neg_int_alpha::<MONIC, _>(n, -a.hi, b, q, x, lo)?
    } else {
        let (z, f) = jacobi_hyp2f1([n.into(), b, c], x, lo)?;
        let y = if MONIC {
            // binom(n + α, n) / binom(2n + α + β, n)
            mul_gamma_ratio([c + n, q], [c, q + n], || Some(f))
        } else {
            mul_gamma_ratio([c + n], [Dd::ONE + n, c], || Some(f))
        };
        (z, y)
    };
    let (y, err) = accurate_value(y)?;
    // (there z is real, and a complex product would make NaN of an infinite y)
    let real = x.as_real().is_some_and(|x| (x, lo) >= (-1.0, 0.0));
    let y = if real { Z::from(z.re() * y) } else { z * y };
    (real || y.is_finite()).then_some((y, err))
}

/// `jacobi_scaled_2f1` as a product in the limit `α -> -l` for an integer `l >= 1` (DLMF 15.2.5):
/// `(q)_l / l! (-w)^l 2F1(l - n, q + l; l + 1; w)` for `w = (1 - x) / 2`, `q = n + β + 1 - l`
fn jacobi_neg_int_alpha<const MONIC: bool, Z: sealed::OrthoPolyArg>(
    n: f64,
    l: f64,
    b: Dd,
    q: Dd,
    x: Z,
    lo: f64,
) -> Option<(Z, Option<Scaled>)> {
    let (top, m) = (q + l, Dd::new(l) + 1.0);
    let v = (x - 1.0) * 0.5;
    let r = v.norm();
    if r == 0.0 || !MONIC && q.is_integer() && q <= 0.0 && top > 0.0 {
        return Some((x * 0.0, Some(Scaled::ONE)));
    }
    let (z, f) = jacobi_hyp2f1([Dd::new(n) - l, b, m], x, lo)?;
    let f = || Some(f.mul_exp(ln_dd(r) * l));
    let y = if MONIC {
        mul_gamma_ratio([top, Dd::ONE + n], [m, q + n], f)
    } else if top > 0.0 {
        mul_gamma_ratio([top], [q, m], f)
    } else {
        mul_gamma_ratio([1.0 - q], [1.0 - top, m], f)
    };
    // (q)_l = (-1)^l (1 - q - l)_l
    let sign = if MONIC || top > 0.0 { 1.0 } else { -1.0 };
    let u = C64::from((v * (sign / r)).into()).powi(l as i32);
    Some((z * Z::from_parts(u.re, u.im), y))
}

/// `2F1(-n, c + n + b; c; (1 - x - lo) / 2)` as its phase and a real scaled value, or `None` if it
/// fails, and for an integer or tiny `n` or on the cut unless `x` is real and `x + lo > -1`
fn jacobi_hyp2f1<Z: sealed::OrthoPolyArg>(params: [Dd; 3], x: Z, lo: f64) -> Option<(Z, Scaled)> {
    let [n, b, c] = params;
    let t = C64::from(((x + 1.0 + lo) * 0.5).into());
    let fractional = !n.is_integer() && n.hi.abs() >= EPSILON_SQ;
    if fractional && t.norm() < f64::MIN_POSITIVE && b < 0.0 {
        // DLMF 15.4.20, up to terms in t and t^(-b)
        let f = || Scaled::new(1.0, 0, t.norm().powf((-b.hi).min(1.0)));
        Some((Z::one(), mul_gamma_ratio([c, -b], [c + n, -b - n], f)?))
    } else if let Some(x) = x.as_real().filter(|&x| (x, lo) > (-1.0, 0.0)) {
        // (w = (1 - x - lo) / 2 < 1, as `jacobi_hyp2f1_scaled` requires, also where x rounds to -1)
        Some((Z::one(), jacobi_hyp2f1_scaled(n, b, c, half_1mx(x, lo))?))
    } else {
        (fractional && x.as_f64().is_none()).then_some(())?;
        let w = C64::from(((-x + 1.0 - lo) * 0.5).into());
        let (f, err) = jacobi_hyp2f1_c64(params, w, t)?;
        let r = f.norm();
        Some((Z::from_parts(f.re / r, f.im / r), Scaled::new(r, 0, err)?))
    }
}

/// `2F1(-n, c + n + b; c; w)` for `w = 1 - t` and its error estimate, unless that is too large
fn jacobi_hyp2f1_c64([n, b, c]: [Dd; 3], w: C64, t: C64) -> Option<(C64, f64)> {
    let (q, c_minus_q, z) = (c + n + b, -b - n, 1.0 - 1.0 / t);
    let power = Some(t.powf(n.hi)).filter(|p| p.norm().is_normal());
    // Use Pfaff (DLMF 15.8.1) if rounding w perturbs (1 - w)^(-b), or ln(1 - w) for b near 0.
    let fixed = if b.hi.abs().max(1.0) * f64::EPSILON <= HYP2F1_ETHRESH * t.norm() {
        hyp2f1_fixed_c64([-n, q, c], w.into()).map(C64::from)
    } else {
        power.and_then(|p| Some(C64::from(hyp2f1_fixed_c64([-n, c_minus_q, c], z.into())?) * p))
    };
    // Where that fails, use rounded parameters if they keep the poles and both forms agree.
    let rounded = || {
        // (c - x is c, c + n, c - q or q)
        let lost = |x: Dd| loses_pole_offset((c - x).hi, (c - x - (c.hi - x.hi)).hi);
        if [Dd::ZERO, -n, q, c_minus_q].into_iter().any(lost) {
            return None;
        }
        let f = |b: Dd, z: C64| C64::from(crate::hyp2f1(-n.hi, b.hi, c.hi, Complex::from(z)));
        let (v, u) = (power? * f(c_minus_q, z), f(q, w));
        let err = 0.5 * HYP2F1_RECUR_TOL;
        ((u - v).norm() <= err * v.norm()).then_some((v, err))
    };
    let y = fixed.map(|f| (f, HYP2F1_ETHRESH)).or_else(rounded);
    y.filter(|(f, _)| f.norm().is_normal())
}

/// The value of `y` and its error estimate, if that is small enough
fn accurate_value(y: Option<Scaled>) -> Option<(f64, f64)> {
    // (an underflow to 0 needs no accurate digits)
    y.map(Scaled::to_f64)
        .filter(|y| y.1 <= HYP2F1_RECUR_TOL || y.0 == 0.0 && y.1 < 1.0)
}

/// `y`, or if it `failed`, the value of `retry` if that isn't NaN
// Unlike in xsf, which is NaN where a factor or a term overflows.
#[inline]
fn retry_if<Z: sealed::OrthoPolyArg>(failed: bool, y: Z, retry: impl FnOnce() -> Option<Z>) -> Z {
    // (a retry can end in NaN, which must not replace an infinite part of y)
    if failed {
        retry().filter(|r| !r.is_nan()).unwrap_or(y)
    } else {
        y
    }
}

/// `2F1(a, b; c; (1 - x) / 2)` and the rounding error of `w = (1 - x) / 2` that it leaves out, or
/// `None` to defer the series at `w` to the degree recurrence.
fn hyp2f1_shifted<Z: sealed::OrthoPolyArg>(
    params: [f64; 3],
    x: Z,
    w: Z,
    seed: bool,
) -> Option<(Z, f64)> {
    let [a, b, c] = params;
    let pfaff = || {
        x.as_real()
            .filter(|&x| -1.0 < x && x < -0.5)
            .and_then(|x| {
                hyp2f1_left_pfaff_real(a, Dd::new(c) - b, c.into(), x.midpoint(1.0)).map(Z::from)
            })
            .or_else(|| x.hyp2f1_left_pfaff(a, b, c))
    };
    // Unlike in xsf, prefer Pfaff near divergence, including for recurrence seeds. If it
    // fails, let the degree recurrence take precedence over the series at the rounded w.
    if w.as_f64().is_none()
        && w.as_real()
            .is_some_and(|r| r != 1.0 && hyp2f1_near_divergence(a, b, c, r))
        && ![a, b, c, c - a, c - b].into_iter().any(is_nonpos_int)
    {
        return pfaff().map(|y| (y, 0.0));
    }
    // Unlike in xsf, when `(1 - x) / 2` rounds, use Pfaff (DLMF 15.8.1) in the exact
    // `t = (1 + x) / 2`, as the 2F1's part `t^(c - a - b)` (DLMF 15.8.4) amplifies that rounding
    // for non-integer `a`.
    let shift = two_sum(0.5, -0.5 * x.re()).1;
    let pfaff_first = shift != 0.0 && a.fract() != 0.0;
    if pfaff_first && let Some(y) = pfaff() {
        // Unlike in xsf, past -1 when -(c - b) > |1 - 1/t|, prefer the connection at 1 - t (DLMF
        // 15.8.4) to nonterminating Pfaff, which rounds 1 - 1/t, if its relative error estimate e,
        // which includes cancellation in both series, accepts it.
        //
        // Use the same rounded upper parameter and the exact t in both evaluations.
        let t = C64::from(((x + 1.0) * 0.5).into());
        let (cb, r) = (c - b, t.norm());
        let large = a < 0.0 && c > 0.0 && -cb * r > (1.0 - t).norm();
        if !seed
            && t.re < 0.0
            && t.im != 0.0
            && large
            && !is_nonpos_int(cb)
            && (cb - a) * r.ln() <= MAXLOG
            && let Some((f, e)) = hyp2f1_at_offset([a, cb, c].map(Dd::new), t)
            && e < HYP2F1_ETHRESH
        {
            return Some((Z::from_parts(f.re, f.im), 0.0));
        }
        return Some((y, 0.0));
    }
    // Skip the resummation of polynomials: the callers have their own checks for some of them.
    let effort = if seed || is_neg_int(a) {
        Effort::Seed
    } else {
        Effort::Quick
    };
    let y = w.hyp2f1(a, b, c, effort);
    // Unlike in xsf, retry a nonfinite 2F1 with Pfaff.
    if y.is_finite() || pfaff_first {
        Some((y, shift))
    } else {
        Some((pfaff().unwrap_or(y), 0.0))
    }
}

/// `2F1(a, b; c; 1 - t)` by Pfaff's transformation (DLMF 15.8.1) in `t`, given `c - b`
fn hyp2f1_left_pfaff_real(a: f64, c_minus_b: Dd, c: Dd, t: f64) -> Option<f64> {
    let (y, err) = hyp2f1_left_pfaff_scaled(a.into(), c_minus_b, c, t)?.to_f64();
    // the 2F1 can overflow where the Jacobi function doesn't
    (y.is_finite() && err <= HYP2F1_RECUR_TOL).then_some(y)
}

/// Keep the scale of the Pfaff result for multiplication by the Jacobi binomial.
fn hyp2f1_left_pfaff_scaled(a: Dd, c_minus_b: Dd, c: Dd, t: f64) -> Option<Scaled> {
    let z = 1.0 - 1.0 / t;
    let y = hyp2f1_recur(a, c_minus_b, c, z)?;
    // Use the same rounded Pfaff argument for the recurrence and its scale.
    Some(y.mul_exp(ln_dd(Dd::ONE - z) * a))
}

/// A large-degree estimate of the cancellation `ln(sum |terms| / |G_n|)` in the series of
/// `G_n = 2F1(-n, n + lam; c; (1 - x) / 2)`: the terms add up to about `xi(1 + |1 - x|)^n`, and
/// `G_n` is about `|xi(x)|^n`, with `xi(x) = exp(acosh(x))`, so that `ln |xi(x)|` is the `acosh`
/// of `(|x + 1| + |x - 1|) / 2`.
fn series_loss<Z: sealed::OrthoPolyArg>(x: Z, n: f64) -> f64 {
    let (xp1, xm1) = ((x + 1.0).norm(), (x - 1.0).norm());
    n * ((1.0 + xm1).acosh() - (0.5 * (xp1 + xm1)).acosh())
}

/// The degree that bounds the cost of `jacobi_hyp2f1_recurrence`, `gengegenbauer_monic` and the
/// product for the normalization in `eval_gengegenbauer`, and the `beta` that bounds the cost of
/// `jacobi_raised_recurrence`
const MAX_RECURRENCE_DEGREE: f64 = 1e5;

/// A relative error of the starting values of `jacobi_hyp2f1_recurrence` that nearly solves the
/// recurrence, so that their residual can't show it. Fitted, not derived: the least power of two
/// times `EPSILON` that keeps `hyp2f1` at three inputs the recurrence amplifies by 2e4 to 2e6.
const HIDDEN_START_ERROR: f64 = 8.0 * f64::EPSILON;

/// `G_n = 2F1(-n, n + lam; c; (1 - x) / 2)` by forward recurrence in `n` from `n - m`, or
/// `None` if that isn't estimated to be more accurate than `series` (`G_n` itself), which
/// `continued` may give by another method, with an estimated error. For complex `x`, a stable
/// recurrence then instead corrects `series` for the rounding error of `(1 - x) / 2` next to it.
///
/// - With `alpha = c - 1` and `beta = lam - c`, this is the Jacobi recurrence (DLMF 18.9.2) of
///   `binom(n + alpha, n) G_n`, also for non-integer `n` (as a contiguous relation of 2F1).
/// - It needs positive denominators, `m >= 2` (at least one step), and
///   `n < MAX_RECURRENCE_DEGREE` (to bound its cost).
/// - For real `-1 < x < 1`, where `G_n` oscillates, it is always tried, first from seeds with an
///   error estimate `e < |G_n|` (see `jacobi_segment_recurrence`). It replaces `series` if that
///   isn't finite or differs from it by more than `e`, and without computing `series` if
///   `e <= HYP2F1_ETHRESH |G_n|`, `(1 - x) / 2 < HYP2F1_RECUR_NEAR1`, and `series` is estimated to
///   cancel as below. Before that, if `e > HYP2F1_ETHRESH |G_n|` near a zero, `jacobi_lowered_dd`
///   returns the value at `x + lo` where it applies.
/// - Elsewhere, it is tried only if `series` isn't finite or is estimated to cancel by more than
///   `HYP2F1_ETHRESH / EPSILON`, and if `x != -1`. There, `alpha, beta > -1` is checked as
///   `c, lam + 1 - c > -4 EPSILON`, which keeps the digits of a small `beta + 1` and admits the
///   rounding of `c` and `lam`, and `alpha, beta` a few ulps below -1 (the recurrence is
///   continuous in `alpha` and `beta`). `m` is `floor(n)`, or `floor(n + min(c, lam))` for
///   complex arguments and negative nonintegral `c`, to keep the denominators positive.
/// - With `shared_only`, skip `series` and `continued`. Try `jacobi_reduced` first. Require shared
///   seeds and an error estimate within both `HYP2F1_ETHRESH |G_n|` and `jacobi_series_error`.
/// - Otherwise, the recurrence replaces `series` if that isn't finite, or if they differ by
///   more than `min(estimate, tol * growth)`, where `tol * growth` estimates the effect of relative
///   errors `tol` in the two starting values.
///   Off `-1 < x < 1`, it also does if `estimate` is at most `HYP2F1_ETHRESH |G_n|`, and there,
///   where `series` can overflow, the recurrence must also be finite.
///   A finite `estimate` enables a check against `continued`, a `value` with an estimated `error`:
///   if `value == series`, the recurrence replaces `series` if `estimate < error`. If not, a
///   difference above `2 B` keeps `series`, where `B = error + |value - series|` estimates the
///   error of `series`: if `B` bounds it, the recurrence is off by more than `B`.
/// - `tol` is `HYP2F1_ETHRESH`. Off `-1 < x < 1`, it is `max(HYP2F1_ETHRESH, seed_error)` plus
///   `m EPSILON` for the rounding in the steps. The seed error is relative, twice the
///   relative residual at `G_{n - m + 2}` for seeds from `hyp2f1`, which can lose accuracy
///   for nearly degenerate parameters. `tol` is `max(1, seed_error)` if the seed error exceeds
///   `2 SQRT_EPSILON`, or if the recurrence is unstable (`growth * SQRT_EPSILON > |G_n|`, an
///   amplification beyond `1 / SQRT_EPSILON`). With the shorter `m`, the recurrence then gives
///   `None` instead.
/// - `estimate` is infinite on `-1 < x < 1` or if `tol >= 1`. Otherwise it is twice the estimated
///   error of the recurrence: that of the relative seed error in the starting values, and of twice
///   `HIDDEN_START_ERROR` beyond a shared one (by `growth - |G_n|`), plus that of a rounding error
///   in each step `G_k = (p G_{k-1} - q G_{k-2}) / r` of `EPSILON` times
///   `(|p G_{k-1}| + |q G_{k-2}|) / |r|` (by the derivatives of `G_n` in the intermediate values,
///   which can exceed those in the starting values). Within `HYP2F1_EPS` of an integer degree, it
///   adds `HYP2F1_ETHRESH |G_n|`, as the starting values, with `a` near a nonpositive integer, can
///   share a relative error of up to about `HYP2F1_ETHRESH` that the residual doesn't show.
/// - The flag says if the value includes the normalization (s)_k / Γ(k + 1) for the unrounded
///   `shapes = [alpha, beta, s]` and the degrees `[n, k]`, where `k` is `n` or `-n - lam` (`G_n` is
///   symmetric in them). Otherwise it is `G_n`.
/// - `lossy` is set on the segment if `e > HYP2F1_ETHRESH |G_n|`, and `lam` and `beta` bound the
///   cost of `jacobi_raised_recurrence`.
fn jacobi_hyp2f1_recurrence<Z: sealed::OrthoPolyArg>(
    x: Z,
    [n, norm_degree]: [f64; 2],
    [lam, c]: [f64; 2],
    shapes: [Dd; 3],
    lo: f64,
    mut series: impl FnMut() -> Option<(Z, f64)>,
    continued: impl FnOnce() -> Option<(num_complex::Complex64, f64)>,
    shared_only: bool,
    lossy: &mut bool,
) -> Option<(Z, bool)> {
    if !(n > 2.0 && n < MAX_RECURRENCE_DEGREE && n.fract() != 0.0) {
        return None;
    }
    let beta = lam - c;
    let segment_x = x.as_f64().filter(|x| x.abs() < 1.0);
    let segment = segment_x.is_some();
    let ln_tol = (HYP2F1_ETHRESH / f64::EPSILON).ln();
    let slack = 4.0 * f64::EPSILON;
    // Unlike in xsf, for complex x and negative nonintegral c, start at v = n - m with
    // v + c, v + lam >= 0 up to rounding, so the denominators in jacobi_pqr are positive.
    let shifted = c <= -slack && !is_neg_int(c) && x.as_f64().is_none();
    let m = if shifted {
        (n + c.min(lam)).floor()
    } else {
        n.floor()
    };
    let eligible = if segment {
        c > 0.0 && beta > -1.0
    } else {
        // at `x = -1`, `hyp2f1` uses Gauss's sum (DLMF 15.4.20)
        let valid = shifted && m >= 2.0 || c > -slack && lam + 1.0 - c > -slack;
        valid
            && (x + 1.0).norm() > 0.0
            && (shared_only
                || series_loss(x, n) > ln_tol
                || series().is_none_or(|(y, _)| !y.is_finite()))
    };
    if !eligible {
        return None;
    }
    // Unlike in xsf, on the segment, first recur from seeds with error estimates.
    let recurred = segment_x.and_then(|x| jacobi_segment_recurrence(x, n, lam, c));
    let resolved = recurred.filter(|&([_, rec], error)| error < rec.abs());
    let accurate = resolved.is_some_and(|([_, rec], error)| error <= HYP2F1_ETHRESH * rec.abs());
    // Unlike in xsf, retry near a zero in the unrounded parameters. Estimate the accumulated
    // roundoff of m steps on the scale of the preceding value, before cancellation in G_n.
    if !accurate
        && n < HYP2F1_MAXITER as f64
        && let Some(([prev, rec], error)) = recurred
        && let roundoff = JACOBI_STEP_ROUNDINGS * MACHEP * m * prev.abs()
        && roundoff > HYP2F1_RECUR_TOL * rec.abs()
        && let w = (Dd::ONE - x.re() - lo).mul_pwr2(0.5)
        && let tol = (roundoff.max(error) / rec.abs()).min(SQRT_EPSILON)
        && let Some(y) = jacobi_lowered_dd(norm_degree, shapes, w, tol)
    {
        return Some((Z::from(y), true));
    }
    // The seeds at a reduced beta take about `-ln(EPSILON) / (1 - w)` terms. Allow up to `lam`.
    let short_seeds = lam * (0.5 * (1.0 + x.re())) > -LN_EPSILON;
    let raisable = (1.0..MAX_RECURRENCE_DEGREE).contains(&beta) && short_seeds;
    *lossy = segment && raisable && !accurate;
    let w = x * -0.5 + 0.5;
    if let Some(([_, rec], error)) = resolved {
        // skip `series` where it cancels and the recurrence is accurate to `HYP2F1_ETHRESH`, but
        // not where `hyp2f1` can use `1 - w`, as `series_loss` is that of the series in `w`
        let near_left_endpoint = w.as_f64().is_some_and(|w| w >= HYP2F1_RECUR_NEAR1);
        if !near_left_endpoint && accurate && series_loss(x, n) > ln_tol {
            return Some((Z::from(rec), false));
        }
        let (series, _) = series()?;
        let better = !series.is_finite() || (Z::from(rec) - series).norm() > error;
        return better.then(|| (Z::from(rec), false));
    }
    let z = C64::from(x.into());
    // Unlike in xsf, reduce beta before the degree recurrence so the seeds stay small near -1.
    if shared_only && let Some(y) = jacobi_reduced(z, n, m as u32, lam, c) {
        return Some((Z::from_parts(y.re, y.im), false));
    }
    // Unlike in xsf, first recur in double-double from seeds in the unrounded shapes.
    if !shared_only && let Some(y) = jacobi_offset_recurrence(z, [n, norm_degree], m, shapes) {
        return Some((Z::from_parts(y.re, y.im), true));
    }
    let pqr = |v: f64| {
        let (p, q, r, _) = jacobi_pqr(x, v, lam, c);
        (p, q, r)
    };
    // Unlike in xsf, sum both seeds relative to the full 2F1, as the recurrence amplifies the
    // difference of their truncation errors.
    //
    // `lam` is passed separately, so that `c - a - b` is the same as in the caller's 2F1
    let g = |v: f64| Some(hyp2f1_shifted([-v, v + lam, c], x, w, true)?.0);
    // `n - j` is exact for integer `0 <= j <= n`
    let v = n - m;
    // Unlike in xsf, try a shared series for the two complex seeds.
    let seeds = jacobi_complex_seeds(w, v, lam, c, shared_only);
    let (g0, g1, seed_error) = if let Some(seeds) = seeds {
        seeds
    } else if shared_only {
        return None;
    } else {
        let (g0, g1) = (g(v)?, g(v + 1.0)?);
        let error = if segment {
            0.0
        } else if g0.is_finite() && g1.is_finite() {
            let (p, q, r) = pqr(v + 2.0);
            g(v + 2.0).map_or(f64::INFINITY, |g2| {
                let residual = ((p * g1 - g0 * q) / r - g2).norm() * r.abs()
                    / ((p * g1).norm() + (g0 * q).norm());
                2.0 * residual
            })
        } else {
            return None;
        };
        (g0, g1, error)
    };
    // the solution from (g0, g1), and those with starting values (1, 0) and (0, 1)
    let (one, zero) = (Z::ZERO + 1.0, Z::ZERO);
    let start = [(g0, g1), (one, zero), (zero, one)];
    // each step's `(p, q, r)` and term magnitudes, for the roundoff estimate below
    // Keep the products so the backward pass can bound or compute their norms.
    let mut steps = Vec::with_capacity(if segment { 0 } else { m as usize - 1 });
    let [(prev, rec), (_, rec10), (_, rec01)] = (0..m as u32 - 1).rev().fold(start, |sols, j| {
        let (p, q, r) = pqr(n - f64::from(j));
        let terms = sols.map(|(a, b)| (b, p * b, a * q));
        if !segment {
            let (_, pb, aq) = terms[0];
            steps.push((p, q, r, pb, aq));
        }
        terms.map(|(b, pb, aq)| (b, (pb - aq) / r))
    });
    let growth = (rec10 * g0).norm() + (rec01 * g1).norm();
    let rec_norm = rec.norm();
    let stable = growth * SQRT_EPSILON <= rec_norm;
    let trusted = stable && seed_error <= 2.0 * SQRT_EPSILON;
    // Unlike in xsf, replay for complex arguments, including the real axis, when the singular
    // solution at -1 amplifies seed errors too much. For positive c, keep the 1 - w continuation
    // until its series loses a full word.
    let euler = c != 0.0 && beta > 0.0 && v + beta < MAX_RECURRENCE_DEGREE;
    if !shared_only
        && x.as_f64().is_none()
        && euler
        && growth * seed_error.max(HIDDEN_START_ERROR) > HYP2F1_ETHRESH * rec_norm
        && (shifted || series_loss(-x, n) > -LN_EPSILON)
        && let scale = ((z + 1.0) * 0.5).powf(-beta)
        && scale.norm().is_normal()
        // Raising the first seed divides by v + c, so skip a zero there.
        && let steps = m as u32 - u32::from(v + c <= 0.0)
        && let Some(y) = jacobi_replay(n, lam, c, z, steps, Dd::ONE)
        && let y = y * scale
        && y.norm().is_normal()
    {
        let p = Z::from_parts(y.re, y.im);
        let close = |s: Z| (s - p).norm() <= 2.0 * HYP2F1_ETHRESH * y.norm();
        if !series().is_some_and(|(y, _)| close(y)) {
            return Some((if close(rec) { rec } else { p }, false));
        }
    }
    // Unlike in xsf, reject an unstable recurrence or inconsistent seeds after shifting.
    // At large negative c the seeds themselves can lose all precision.
    if shifted && !trusted {
        return None;
    }
    let tol = if trusted {
        seed_error.max(HYP2F1_ETHRESH) + if segment { 0.0 } else { m * f64::EPSILON }
    } else {
        seed_error.max(1.0)
    };
    let mut limit = HYP2F1_ETHRESH * rec_norm;
    if shared_only {
        limit = limit.min(jacobi_series_error(w.into().norm(), n, lam, c));
    }
    let estimate = if trusted && !segment {
        let near_int = integer_distance(n) < HYP2F1_EPS;
        let shared = if near_int { HYP2F1_ETHRESH } else { 0.0 };
        let start_error = (0.5 * seed_error) * growth + HIDDEN_START_ERROR * (growth - rec_norm);
        let roundoff =
            |step_error| 2.0 * (2.0 * start_error + f64::EPSILON * step_error) + shared * rec_norm;
        // the derivatives `(dG_n / dG_{k-1}, dG_n / dG_k)` from `k = n` down to `n - m + 1`, and
        // the effect on `G_n` of the rounding error in each step, `EPSILON` times the sum of its
        // two term magnitudes divided by `|r|`
        let estimate_with_norm = |norm: fn(Z) -> f64, bounded: bool| {
            let (mut d0, mut d1, mut step_error) = (zero, one, 0.0);
            for &(p, q, r, pb, aq) in steps.iter().rev() {
                step_error += norm(d1) * (norm(pb) + norm(aq)) / r.abs();
                // Nonnegative terms make the estimate monotone, so a failed partial fails overall.
                if bounded && !(roundoff(step_error) <= limit) {
                    return f64::INFINITY;
                }
                (d0, d1) = (d1 * (-q / r), d0 + d1 * (p / r));
            }
            roundoff(step_error)
        };
        if x.into().im != 0.0 && rec_norm.is_finite() && roundoff(0.0) <= limit {
            // Twice the l1 norm bounds hypot with a factor-of-two error allowance.
            let upper_norm = |v: Z| {
                let v: num_complex::Complex64 = v.into();
                2.0 * (v.re.abs() + v.im.abs())
            };
            if estimate_with_norm(upper_norm, true) <= limit {
                return Some((rec, false));
            }
        }
        estimate_with_norm(|v| v.norm(), false)
    } else {
        f64::INFINITY
    };
    // Unlike in xsf, also keep the recurrence where it agrees with `series`, if it is estimated to
    // be accurate to `HYP2F1_ETHRESH`, or more accurate than `series`.
    if !(segment || rec.is_finite()) {
        return None;
    }
    if estimate <= limit {
        return Some((rec, false));
    }
    if shared_only {
        return None;
    }
    let Some((series, shift)) = series().filter(|(y, _)| y.is_finite()) else {
        // (an untrusted one is left to the retries of the callers)
        return trusted.then_some((rec, false));
    };
    let gap = (rec - series).norm();
    let disagrees = gap > estimate.min(tol * growth);
    let better = match estimate.is_finite().then(continued).flatten() {
        Some((value, error)) if value == series.into() && estimate < error => true,
        // `estimate` can miss a shared error of seeds from `hyp2f1` near an integer `c - a - b`
        Some((value, error)) => {
            disagrees && !(gap > 2.0 * (error + (value - series.into()).norm()))
        },
        None => disagrees,
    };
    if better {
        return Some((rec, false));
    }
    // Unlike in xsf, correct the rounding of w to first order, unless that overflows or the
    // derivative is lost in the error of the recurrence, as it is next to x = -1.
    let slope = scaled_jacobi_derivative(x, [n, lam, c], [prev, rec]);
    if x.as_f64().is_some() || shift == 0.0 || !(slope.norm() > estimate) {
        return None;
    }
    let y = series + slope * (2.0 * n * shift) / ((-x + 1.0) * (x + 1.0));
    y.is_finite().then_some((y, false))
}

/// `(1 - x^2) / 2n` times `dG_n / dw` for `w = (1 - x) / 2` (DLMF 18.9.17), given `[n, lam, c]` and
/// `[G_{n-1}, G_n]`
fn scaled_jacobi_derivative<Z: sealed::OrthoPolyArg>(
    x: Z,
    [n, lam, c]: [f64; 3],
    [prev, g]: [Z; 2],
) -> Z {
    // (α - β) / (2n + α + β)
    let d = (2.0 * c - lam - 1.0) / (2.0 * n + lam - 1.0);
    (x - d) * g - prev * (1.0 - d)
}

/// Estimate the roundoff in `G_n` by `sqrt(n)` roundings of the first peak term (DLMF 15.2.1).
fn jacobi_series_error(w_norm: f64, n: f64, lam: f64, c: f64) -> f64 {
    let peak = (0..n as u32)
        .map(f64::from)
        .map(|k| ((n - k) * (k + n + lam) / ((k + 1.0) * (k + c))).abs() * w_norm)
        .take_while(|&ratio| !(ratio < 1.0))
        .product::<f64>();
    n.sqrt() * f64::EPSILON * peak
}

/// Sum H(t) = (1+t)^(2v) G_v and t H'(t), where w = 4t/(1+t)^2. Substitution in the hypergeometric
/// equation (DLMF 15.10.1) gives a three-term recurrence for the real coefficients.
fn jacobi_mapped_series(t: C64, v: f64, b: f64, c: f64) -> Option<(C64, C64, f64, f64)> {
    // At radius 3/4 the limiting ratio loses more than one bit per four terms.
    const TERMS: u32 = 4 * f64::MANTISSA_DIGITS;
    let radius = t.norm();
    if !(radius <= 0.75) {
        return None;
    }
    let d = 2.0 * v;
    let l = 2.0 * (2.0 * b - c);
    let (mut prev, mut h, mut power) = (0.0, 1.0, C64::ONE);
    let (mut f, mut m) = (C64::ONE, C64::ZERO);
    let (mut fl, mut ml) = (C64::ZERO, C64::ZERO);
    let (mut mass, mut moment, mut last) = (1.0, 0.0, 1.0);
    (0..TERMS).map(f64::from).find_map(|k| {
        let next = if k == 1.0 && c < 0.0 {
            // Factor h_2 to avoid cancellation before division by c + 1.
            v * (d - 1.0) + 8.0 * v * (v - 1.0) * b * (b - c) / (c * (c + 1.0))
        } else {
            (l * (k - v) * h + (k - 1.0 - d) * (k - c - d) * prev) / ((k + 1.0) * (k + c))
        };
        (prev, h) = (h, next);
        power *= t;
        let term = power * h;
        kahan_step(&mut f, &mut fl, term);
        kahan_step(&mut m, &mut ml, term * (k + 1.0));
        let size = term.l1_norm();
        let weighted = size * (k + 1.0);
        mass += size;
        moment += weighted;
        // For j > k, |j-v| and |j-c-d| are at most j+c, and |j-1-d| <= j. Bound the next pair of
        // weighted terms by 3/4 of the last pair's maximum. The tail costs at most 2 * (3/4) /
        // (1-3/4) = 6 such maxima.
        let done = last + weighted <= MACHEP * moment.min(mass) / 8.0
            && k >= (c + d).max(1.0 + d).max(1.0)
            && radius * (l.abs() / (k + 1.0) + radius * (1.0 + 1.0 / k)) <= 0.75;
        last = weighted;
        done.then_some((f, m, mass, moment))
    })
}

/// Recur first in the degree with -1 < beta < 1, then in beta at the target degree. This avoids
/// amplifying the singular solution at -1 in the low degrees only to cancel it at higher degrees.
fn jacobi_reduced(z: C64, n: f64, mut count: u32, lam: f64, c: f64) -> Option<C64> {
    // Keep the unscaled products in the error estimate for moderate degrees and shapes only.
    const MAX_STEPS: u32 = 128;
    const MAX_SHAPE: f64 = 16.0;
    // Estimate eight roundings per term from the coefficient recurrence and complex power.
    const ROUNDING: f64 = 8.0 * MACHEP;
    let beta = lam - c;
    // Stay off the oscillatory strip where the two solutions grow at comparable rates.
    if !(c > -1.0
        && c != 0.0
        && c <= MAX_SHAPE
        && beta > -1.0
        && beta <= MAX_SHAPE
        && count <= MAX_STEPS
        && z.linf_norm() <= 1.0
        && 2.0 * n * z.im.abs() >= 1.0
        && integer_distance(n) >= HYP2F1_EPS)
    {
        return None;
    }
    let steps = beta.max(0.0) as u32;
    let lambda = lam - f64::from(steps);
    // Center the seed degree about zero when both denominators allow it.
    let u = n - f64::from(count);
    if u > 0.5 && u + c.min(lambda) > 2.0 {
        count += 1;
    }
    let v = n - f64::from(count);
    let b = v + lambda;
    if !(b > 0.0 && v + c > 0.0) {
        return None;
    }
    let w = (1.0 - z) * 0.5;
    let one_minus_w = (z + 1.0) * 0.5;
    let root = one_minus_w.sqrt();
    let t = w / ((root + 1.0) * (root + 1.0));
    let (f, m, mass, moment) = jacobi_mapped_series(t, v, b, c)?;
    // w G'_v = (1+t)^(-2v) (t H' - d H) / sqrt(1-w). Defer the common power until the end.
    let s = (b + v + 1.0) / (v + c);
    let d = t * (2.0 * v) / (t + 1.0);
    let mut prev = f;
    let mut cur = f * (1.0 - w * s) + root * (m - f * d) * (s / b);
    let e1 = ROUNDING
        * (mass * (1.0 + w.norm() * s) + root.norm() * (moment + d.norm() * mass) * (s / b));
    let mut size = cur.norm();
    let mut error = e1 / size;
    let mut det = ROUNDING * mass * size + e1 * f.norm();
    // For a perturbation e, D_k = G_(k-1) e_k - G_k e_(k-1) satisfies D_k = q/r D_(k-1) plus the
    // local error times G_(k-1). Bound successive differences of e_k/G_k.
    let mut update = |y: C64, ratio: f64, terms: f64| {
        det = ratio.abs() * det + f64::EPSILON * size * terms;
        let next = y.norm_sqr().sqrt();
        error += det / (size * next);
        size = next;
    };
    for j in (0..count - 1).rev() {
        let (p, q, r, _) = jacobi_pqr(z, n - f64::from(j), lambda, c);
        let (a, b) = (p * cur, prev * q);
        (prev, cur) = (cur, (a - b) / r);
        update(cur, q / r, (a.l1_norm() + b.l1_norm()) / r);
    }
    // First use the derivative (DLMF 18.9.17), then DLMF 15.5.11 with the upper parameters swapped.
    let inv = C64::ONE / one_minus_w;
    let inv_norm = inv.norm();
    let mut diff = cur - prev;
    for j in 0..steps {
        let b = n + lambda + f64::from(j);
        let q = if j == 0 {
            n * (b - c) / (n + b - 1.0)
        } else {
            b - c
        };
        let (a, d) = (diff * q, w * n * cur);
        diff = (a - d) * inv / b;
        cur += diff;
        let scale = inv_norm / b;
        update(cur, q * scale, cur.l1_norm() + (a.l1_norm() + d.l1_norm()) * scale);
    }
    let y = cur * (t + 1.0).powf(-2.0 * v);
    let norm = y.norm();
    (norm.is_normal()
        && error <= HYP2F1_ETHRESH
        && error * norm <= jacobi_series_error(w.norm(), n, lam, c))
    .then_some(y)
}

/// The first two normalized Jacobi seeds and their estimated relative error for non-real `w`.
fn jacobi_complex_seeds<Z: sealed::OrthoPolyArg>(
    w: Z,
    v: f64,
    lam: f64,
    c: f64,
    shared_only: bool,
) -> Option<(Z, Z, f64)> {
    /// Three terms per precision bit, for the three evaluations this replaces.
    const TERMS: u32 = 3 * f64::MANTISSA_DIGITS;
    /// Leaves room for (k-1+b)(k-1-v) and k(k-1+c) throughout the loop.
    const MAX_PARAM: f64 = f64::MAX / (2.0 * TERMS as f64);
    /// Nine roundings per update, two for b and w, and one for higher orders.
    const TERM_ROUNDINGS: f64 = 12.0;
    let b = v + lam;
    let z = w.into();
    // The limiting ratio must lose at least one bit every three terms.
    let radius_ok = |r2: f64| r2.is_normal() && r2 * r2 * r2 <= 0.25;
    // Unlike in xsf, the first pass allows Taylor steps from w / 2 beyond the seed radius, and c in
    // (-1, 0) with v < 2, where the tail bound holds.
    let far = shared_only && !radius_ok(z.norm_sqr());
    let p = if far { w * 0.5 } else { w };
    let r2 = p.into().norm_sqr();
    let c_ok = c > 0.0 || shared_only && c > -1.0 && v < 2.0;
    let params_ok = b <= MAX_PARAM
        && v * b >= f64::MIN_POSITIVE
        && (f64::MIN_POSITIVE..=MAX_PARAM).contains(&c.abs())
        && c_ok;
    if !(z.im != 0.0 && radius_ok(r2) && params_ok) {
        return None;
    }
    let radius = r2.sqrt();
    // For k >= 1, (k-v)/k <= 1, so rho bounds the ratios of successive moduli in both sums.
    let rho = jacobi_tail_ratio(radius, b, c, TERMS)?;
    let l1 = |z: Z| z.into().l1_norm();

    let mut term = Z::one();
    let (mut value, mut moment) = (Z::one(), Z::ZERO);
    let (mut value_lo, mut moment_lo) = (Z::ZERO, Z::ZERO);
    let (mut mass, mut moment_mass, mut second_mass) = (1.0, 0.0, 0.0);
    let (k, tail) = 'sum: {
        for k in (1..=TERMS).map(f64::from) {
            let j = k - 1.0;
            term *= p * (((j - v) * (j + b)) / (k * (j + c)));
            let size = l1(term);
            if k == 1.0 && !size.is_normal() {
                return None;
            }
            kahan_step(&mut value, &mut value_lo, term);
            kahan_step(&mut moment, &mut moment_lo, term * k);
            let weighted_size = k * size;
            mass += size;
            moment_mass += weighted_size;
            second_mass += k * weighted_size;

            // ρ(k) ≥ radius, so the tail check fails whenever this cheaper one does.
            let moment_tol = MACHEP * moment_mass;
            if weighted_size * radius > moment_tol {
                continue;
            }
            let ratio = rho(k);
            // The last term's L1 norm bounds its modulus.
            let tail = size * ratio / (1.0 - ratio);
            if ratio < 1.0 && tail <= MACHEP * mass && k * tail <= moment_tol {
                break 'sum (k, tail);
            }
        }
        return None;
    };

    // Kahan adds at most 3u times the mass, plus u for weighting the moment.
    let mut value_error = MACHEP * (3.0 * mass + TERM_ROUNDINGS * moment_mass) + tail;
    let mut moment_error = MACHEP * (4.0 * moment_mass + TERM_ROUNDINGS * second_mass) + k * tail;
    if far {
        let p = p.into();
        let x = [value.into(), moment.into() / p];
        let errors = [value_error, moment_error / p.norm()];
        let ([f, df], [f_error, df_error]) = hyp2f1_taylor_c64([-v, b, c], p, z, x, errors)?;
        let moment_z = df * z;
        value = Z::from_parts(f.re, f.im);
        moment = Z::from_parts(moment_z.re, moment_z.im);
        (value_error, moment_error) = (f_error, df_error * z.norm());
    }

    let s = ((b + v) + 1.0) / (v + c);
    let d = s / b;
    let alpha = -(w * s) + 1.0;
    let beta = (-w + 1.0) * d;
    let raised = alpha * value + beta * moment;

    // s and d take 5 and 7 roundings. Include w's rounding and both products.
    let (a_norm, b_norm, w_norm) = (l1(alpha), l1(beta), z.l1_norm());
    let alpha_error = MACHEP * (7.0 * s * w_norm + 3.0 * a_norm) * l1(value);
    let beta_error = MACHEP * (d * w_norm + 11.0 * b_norm) * l1(moment);
    let raised_error = a_norm * value_error
        + b_norm * moment_error
        + alpha_error
        + beta_error
        + MACHEP * l1(raised);
    let (e0, e1) = (value_error / value.norm(), raised_error / raised.norm());
    (e0 <= HYP2F1_ETHRESH && e1 <= HYP2F1_ETHRESH).then_some((value, raised, e0.max(e1)))
}

/// `G_n` of `jacobi_hyp2f1_recurrence` in the unrounded shapes `[alpha, beta]`, times the
/// normalization (s)_k / Γ(k + 1), for complex x near -1 with `Re x < -1`, by the recurrence in
/// double-double from `n - m`, if the estimated error of its seeds, amplified by the recurrence,
/// stays below one rounding. Unless `k` is `n`, `n` rounds the reflected `-k - alpha - beta - 1`,
/// and the recurrence uses the unrounded degree.
fn jacobi_offset_recurrence(
    x: C64,
    [n, k]: [f64; 2],
    m: f64,
    [alpha, beta, s]: [Dd; 3],
) -> Option<C64> {
    // `1 + Re x` is exact by Sterbenz's lemma for `|t| < 1/4`, as in `hyp2f1_left_pfaff`
    let t = (x + 1.0) * 0.5;
    let r = t.norm();
    // `c - a - b = -beta` keeps `t^(-beta)` finite
    if !(t.re < 0.0 && t.im != 0.0 && r < 0.25 && alpha > -1.0 && -beta.hi * r.ln() <= MAXLOG) {
        return None;
    }
    let n = if n == k {
        Dd::new(n)
    } else {
        -(alpha + beta + 1.0 + k)
    };
    let (v, c) = (n - m, alpha + 1.0);
    let v1 = Dd::ONE + v;
    // G_v by the connection at `1 - t` (DLMF 15.8.4) in the exact t, with its θ = t d/dt, both
    // times (s)_k / Γ(k + 1) = (c)_v / Γ(v + 1) Γ(s + k) Γ(c) Γ(v + 1) / (Γ(s) Γ(k + 1) Γ(c + v))
    let k1 = Dd::ONE + k;
    let scale = if s == c {
        scaled_gamma_ratio_dd([c + k, v1], [k1, c + v])
    } else {
        scaled_gamma_ratio_dd([s + k, c, v1], [s, k1, c + v])
    }?;
    let [g, h] = jacobi_left_coefficients(v, beta, c, c)?.map(|y| {
        let (e, err) = (y.e + scale.e, y.err + scale.err);
        scaled_times(
            Scaled {
                e,
                err,
                ..y.mul_exp(scale.l)
            },
            Dd::new(scale.m),
        )
    });
    let [(g0, e0), (theta, theta_error)] = offset_terms::<true>([-v, -v - beta, c], t, [g?, h?])?;
    // G_{v + 1} by the derivative of the Jacobi function, with `λ = α + β + 1`,
    //     2 (v + λ) (v + c) G_{v + 1}
    //         = (v + λ) (α - β + (2 v + λ + 1) x) G_v - 2 (2 v + λ + 1) (1 - t) θ G_v
    let vl = c + beta + v;
    let (u, d) = (vl + v + 1.0, Dd::ONE / ((vl * (c + v)) * 2.0));
    let p = ComplexDd((alpha - beta + u * x.re) * vl, u * x.im * vl);
    let q = ComplexDd((Dd::ONE - t.re) * u * 2.0, u * -t.im * 2.0);
    let g1 = (p * g0 + (q * theta).scale(-1.0)).scale(d);
    let (p, q, d) = (C64::from(p).norm(), C64::from(q).norm(), d.hi.abs());
    let [r0, r1, r_theta] = [g0, g1, theta].map(|y| C64::from(y).norm());
    // (a few double-double roundings)
    let e1 = d * (p * e0 * r0 + q * theta_error) / r1
        + 4.0 * EPSILON_SQ * d * (p * r0 + q * r_theta) / r1;
    // `growth >= |y|` below, so each seed needs an error below one rounding
    (e0.max(e1) <= f64::EPSILON).then_some(())?;
    // the solution from (g0, g1), and those with starting values (1, 0) and (0, 1) for its growth
    let start = ((g0, g1), [(C64::ONE, C64::ZERO), (C64::ZERO, C64::ONE)]);
    let pqr = jacobi_pqr_dd(x, [alpha, beta]);
    let ((_, g), [(_, u), (_, s)]) = (0..m as u32 - 1).rev().fold(start, |(g, sols), j| {
        let (p, q, r) = pqr(n - f64::from(j));
        let next = (p * g.1 + g.0.scale(-q)).scale(Dd::ONE / r);
        let (p, q, r) = (C64::from(p), q.hi, r.hi);
        ((g.1, next), sols.map(|(a, b)| (b, (p * b - a * q) / r)))
    });
    let y = C64::from(g);
    let growth = (u * C64::from(g0)).norm() + (s * C64::from(g1)).norm();
    // with a rounding of double-double per step
    let error = e0.max(e1) + m * EPSILON_SQ;
    (y.is_finite() && error * growth <= f64::EPSILON * y.norm()).then_some(y)
}

/// `(p, q, r)` of the recurrence `G_v = (p G_{v-1} - q G_{v-2}) / r` of `jacobi_hyp2f1_recurrence`,
/// and a bound of the sum of the absolute values of the terms of `p` for `|x| <= 1`
fn jacobi_pqr<Z>(x: Z, v: f64, lam: f64, c: f64) -> (Z, f64, f64, f64)
where
    Z: Mul<f64, Output = Z> + Add<f64, Output = Z>,
{
    let (alpha, beta, ab) = (c - 1.0, lam - c, lam - 1.0);
    let t = 2.0 * v + ab;
    let (tt, ab_term) = (t * (t - 2.0), (alpha - beta) * ab);
    let p = (x * tt + ab_term) * (t - 1.0);
    let q = 2.0 * (v - 1.0) * (v + beta - 1.0) * t;
    let r = 2.0 * (v + ab) * (t - 2.0) * (v + alpha);
    (p, q, r, (tt.abs() + ab_term.abs()) * (t - 1.0).abs())
}

/// `jacobi_pqr` in double-double from the unrounded shapes `[alpha, beta]` as a function of the
/// degree, without the bound
fn jacobi_pqr_dd(x: C64, [alpha, beta]: [Dd; 2]) -> impl Fn(Dd) -> (ComplexDd, Dd, Dd) {
    let ab = alpha + beta;
    let ab_term = (alpha - beta) * ab;
    move |v| {
        let t = ab + v * 2.0;
        let tt = t * (t - 2.0);
        let p = ComplexDd((tt * x.re + ab_term) * (t - 1.0), tt * x.im * (t - 1.0));
        let q = (v - 1.0) * (beta + v - 1.0) * t * 2.0;
        let r = (ab + v) * (t - 2.0) * (alpha + v) * 2.0;
        (p, q, r)
    }
}

/// The rounding errors in a step of `jacobi_segment_recurrence`, relative to
/// `(|p_terms G_{k-1}| + |q G_{k-2}|) / |r|`: 11 in `p`, 6 in `r`, and 3 in the step
const JACOBI_STEP_ROUNDINGS: f64 = 20.0;

/// `G_{n-1}, G_n` of `jacobi_hyp2f1_recurrence` for `-1 < x < 1`, `c > 0` and `lam - c > -1`, from
/// the seeds of `jacobi_seed`, and a first-order estimate of the absolute error of `G_n`
fn jacobi_segment_recurrence(x: f64, n: f64, lam: f64, c: f64) -> Option<([f64; 2], f64)> {
    let (m, w) = (n.floor(), (Dd::ONE - x).mul_pwr2(0.5));
    // `n - m + 1` is exact, as `n - j` is for integer `0 <= j <= n`
    let (v, b) = (n - m, Dd::new(n - m) + lam);
    let ((g0, e0), (g1, e1)) = (jacobi_seed(v, b, c, w)?, jacobi_seed(v + 1.0, b + 1.0, c, w)?);
    // `U` and `S` from `(1, 0)` and `(0, 1)`, and their Casoratian `C_k = (q / r) C_{k-1}`
    let (mut g, mut u, mut s) = ((g0, g1), (1.0, 0.0), (0.0, 1.0));
    let (mut casoratian, mut u_error, mut s_error) = (1.0, e0, e1);
    for j in (0..m as u32 - 1).rev() {
        let (p, q, r, p_abs) = jacobi_pqr(x, n - f64::from(j), lam, c);
        // the square root of the count is an empirical scale: the roundings share intermediates
        let e =
            JACOBI_STEP_ROUNDINGS.sqrt() * MACHEP * (p_abs * g.1.abs() + (q * g.0).abs()) / r.abs();
        casoratian *= q / r;
        // an error `e` in `G_k` adds `e (U_{k-1} S_n - S_{k-1} U_n) / C_k` to `G_n`
        u_error += e * (s.1 / casoratian).abs();
        s_error += e * (u.1 / casoratian).abs();
        let step = |(a, b): (f64, f64)| (b, (p * b - q * a) / r);
        (g, u, s) = (step(g), step(u), step(s));
    }
    Some(([g.0, g.1], u.1.abs() * u_error + s.1.abs() * s_error))
}

/// `(s)_n / Γ(n + 1) 2F1(-n, α + n + β + 1; α + 1; w)` for `s > -1` and a degree `n` or
/// `-n - α - β - 1` above 1, by lowering c in double-double, if its relative error estimate is at
/// most `tol`
fn jacobi_lowered_dd(n: f64, [alpha, beta, s]: [Dd; 3], w: Dd, tol: f64) -> Option<f64> {
    let c = alpha + 1.0;
    let degree = if n > 0.0 { n.into() } else { -(c + n + beta) };
    let (g, err) = jacobi_pfaff_dd(degree, c + degree + beta, c, beta, w)?;
    (err <= tol).then_some(())?;
    let d = scaled_gamma_ratio_dd([s + n], [Dd::ONE + n, s])?;
    (d.err <= MACHEP).then(|| exp_rounded_times(d.l + Dd::LN_2 * f64::from(d.e), g * d.m))
}

/// As `jacobi_segment_recurrence` for `beta >= 1`, but recur in the degree at `beta mod 1` and then
/// raise `beta` at the degree `n`. For large `beta`, the singular solution at -1 dominates `G_k` at
/// low degrees, so the rounded seeds there lose the solution that dominates at higher degrees.
fn jacobi_raised_recurrence(x: f64, n: f64, lam: f64, c: f64) -> Option<(f64, f64)> {
    let (m, w, raise) = (n.floor(), (Dd::ONE - x).mul_pwr2(0.5), (lam - c).floor());
    let lam = lam - raise;
    let (v, b) = (n - m, Dd::new(n - m) + lam);
    let (mut g, e0) = jacobi_seed(v, b, c, w)?;
    let (mut g1, e1) = jacobi_seed(v + 1.0, b + 1.0, c, w)?;
    let degree_steps = (0..m as u32 - 1)
        .rev()
        .map(|j| jacobi_pqr(x, n - f64::from(j), lam, c));
    // DLMF 15.5.11 in the second upper parameter `b`, first from `G_{n-1}` (DLMF 18.9.17)
    let raising_steps = (0..raise as u32).map(|j| {
        let b = n + lam + f64::from(j);
        let q = (b - c) * if j == 0 { n / (n + b - 1.0) } else { 1.0 };
        let (r, nw) = (b * x.midpoint(1.0), n * w.hi);
        (r + (q - nw), q, r, r + q + nw)
    });
    let mut steps = Vec::with_capacity((m + raise) as usize);
    for (p, q, r, p_abs) in degree_steps.chain(raising_steps) {
        let terms = p_abs * g1.abs() + (q * g).abs();
        steps.push((p / r, q / r, JACOBI_STEP_ROUNDINGS.sqrt() * MACHEP * terms / r.abs()));
        (g, g1) = (g1, (p * g1 - q * g) / r);
    }
    // Sum the errors times the derivatives `(d0, d1)` of `G_n` in the two values before each step.
    let (d0, d1, error) = steps
        .iter()
        .rev()
        .fold((0.0, 1.0_f64, 0.0), |(d0, d1, error), &(p, q, e)| {
            (-q * d1, d0 + p * d1, error + (d1 * e).abs())
        });
    let error = error + (d0 * e0).abs() + (d1 * e1).abs();
    // (the estimate of a subnormal value can underflow to 0)
    (g1.is_normal() && error < g1.abs()).then_some((g1, error))
}

/// Point input for the orthogonal polynomial evaluators.
pub trait PolyArg<N>: sealed::PointInput {
    /// Polynomial value or values at the supplied points.
    type Output: PointValues + From<Self>;

    fn eval_jacobi(self, n: N, alpha: f64, beta: f64) -> Self::Output;
    fn eval_legendre(self, n: N) -> Self::Output;

    #[doc(hidden)]
    fn eval_sh_jacobi(self, n: N, alpha: f64, beta: f64) -> Self::Output;

    #[doc(hidden)]
    fn shifted_jacobi<const CHECKED: bool>(self, n: N, shapes: [(f64, f64); 2]) -> Self::Output {
        let [(a, _), (b, _)] = shapes;
        self.eval_sh_jacobi(n, a, b)
    }

    #[doc(hidden)]
    fn gengegenbauer(self, n: N, p: f64, q: f64, norm: f64) -> Self::Output;

    #[doc(hidden)]
    fn eval_sh_legendre(self, n: N) -> Self::Output;

    fn eval_gegenbauer(self, n: N, alpha: f64) -> Self::Output;

    #[doc(hidden)]
    fn eval_chebyshev<const SECOND: bool>(points: Self::Output, n: N) -> Self::Output;

    #[doc(hidden)]
    fn eval_sh_chebyshev<const SECOND: bool>(self, n: N) -> Self::Output;

    fn eval_genlaguerre(self, n: N, a: f64) -> Self::Output;
}

///////////////////////////////
// Jacobi
// Legendre
//

/// Fractional Jacobi value on the real cut, or `None` to evaluate a terminating series.
fn jacobi_cut(n: f64, a: f64, b: f64) -> Option<f64> {
    // Sum just the fractions so a large integer cannot absorb a tiny n.
    let terminates = n + a + b < 0.0 && (Dd::new(n.fract()) + a.fract() + b.fract()).is_integer();
    let c = a + 1.0;
    if !terminates {
        Some(f64::NAN)
    } else if c.abs() < HYP2F1_EPS && EXACT_N_MINUS_1.contains(&n) && n + b == -c {
        // Here n + b is exact by Sterbenz's lemma.
        // Unlike in xsf, evaluate the terminating constant through the endpoint Gamma ratio
        // (DLMF 18.5.7). xsf uses the binomial times hyp2f1.
        Some(jacobi_fractional_endpoint(n, a).unwrap_or_else(|| jacobi_binom(n, a)))
    } else {
        None
    }
}

/// Whether to use `binom_alpha`, which keeps the distance of `a + 1` to a pole, for a fractional
/// `n`. For real `x`, that's where rounding `n + a` loses it (unless Γ overflows or `n <= -1`).
// Unlike in xsf, which takes the binomial at the rounded n + a.
fn keeps_alpha<Z: sealed::OrthoPolyArg>(n: f64, a: f64, x: &Z) -> bool {
    let needed = match x.as_f64() {
        Some(_) => n > -1.0 && a > -MAXGAM && loses_pole_offset(a + 1.0, sum_error(n, a)),
        None => n > -a,
    };
    needed && n.fract() != 0.0 && a < -1.0 && !is_neg_int(a)
}

/// A bound for the rounding error of `(n + a) - n`, and for that of `n + a + 1` where it is < 1/2
fn sum_error(n: f64, a: f64) -> f64 {
    f64::EPSILON * (n.abs() + a.abs())
}

/// Whether an error `err` of `x` is too large next to its distance to a pole of `Γ(x)`
fn loses_pole_offset(x: f64, err: f64) -> bool {
    x < 0.5 && err.abs() > HYP2F1_ETHRESH * integer_distance(x)
}

trait Jacobi: sealed::OrthoPolyArg {
    /// Corresponds to `xsf::detail::eval_jacobi`. The scaled retry uses the argument residual `lo`.
    /// The coefficient retry also uses the low words of both shapes.
    #[inline]
    fn jacobi<const CONNECT: bool>(self, n: f64, alpha: Dd, beta: Dd, lo: f64) -> Self {
        self.eval::<CONNECT>(n, alpha, beta, lo, false)
    }

    #[inline]
    fn eval<const CONNECT: bool>(self, n: f64, alpha: Dd, beta: Dd, lo: f64, monic: bool) -> Self {
        let (a, b) = (alpha.hi, beta.hi);
        let z = self.into();
        let endpoint = z.im == 0.0 && is_jacobi_endpoint(z.re) && a.is_finite() && b.is_finite();
        // Unlike in xsf, integer degrees with `alpha, beta > -1` use the recurrence of the integer
        // degrees, since the series cancels catastrophically for large degrees, unless the
        // recurrence is nonfinite. At the endpoints the product below avoids recurrence drift.
        let degree = int_degree(n, a, b).filter(|_| !endpoint);
        let tried = degree.is_some();
        if let Some(p) = degree
            .and_then(|n| eval_jacobi_l_reflected::<_, true>(n, a, b, self, 0.0, !monic))
            .filter(sealed::OrthoPolyArg::is_finite)
        {
            return p;
        }
        if a == -1.0 && b.abs() == 1.0 {
            if n == 0.0 {
                return Self::ZERO + 1.0;
            } else if n == 1.0 {
                return (self - 1.0) * (0.5 * (1.0 + b));
            } else if n > 1.0 {
                let p = self.jacobi::<CONNECT>(n - 1.0, Dd::ONE, beta, lo);
                return (self - 1.0) * ((n + b) / (2.0 * n)) * p;
            }
        }
        // Unlike in xsf, use `P_n(-1) = (-1)^n (beta + 1)_n / n!` (DLMF Table 18.6.1) for the
        // other integer degrees, as `2F1(-n, -beta; 1; 1)` (DLMF 15.4.24) with exact parameters,
        // since the 2F1 below rounds `n + alpha + beta + 1`. Only for `n < 2^53`, where a degree
        // `n - 1` from the ported recursion above is exact.
        // At +1 the corresponding binomial uses alpha, without the parity factor.
        if endpoint && (0.0..2.0 / f64::EPSILON).contains(&n) && n.fract() == 0.0 {
            let shape = if z.re == 1.0 { a } else { b };
            let neg_int = shape != 0.0 && is_nonpos_int(shape);
            // (the zero factor `beta + 1 + k`, which the capped product misses for huge `n`)
            if neg_int && shape >= -n {
                return Self::ZERO;
            }
            let sign = neg_one_pow(if z.re < 0.0 { n } else { 0.0 });
            // From<f64> keeps the real component's signed zero.
            return Self::from(sign * jacobi_int_binom(n, shape));
        }
        // Unlike in xsf, use both local solutions near the left endpoint for fractional degrees.
        let t = self.as_f64().filter(|_| CONNECT).map(|x| x.midpoint(1.0));
        let connect = |n, a| t.and_then(|t| jacobi_left_connection::<false>(n, a, b, t));
        if let Some((p, _)) = connect(n, a) {
            return Self::from(p);
        }
        // Unlike in xsf, keep the low word of 2t - 1 in the complex left connection.
        if !monic
            && let c = alpha + 1.0
            && let Some(y) = jacobi_complex_left(n, b, (self + 1.0 + lo) * 0.5, c, c)
        {
            return y;
        }
        // Unlike in xsf (scipy/xsf#457), shift alpha up (DLMF 18.5.7) near -1, and for complex
        // z where |(1 + z) / 2|^(-beta) amplifies seed errors (DLMF 15.8.4).
        let shift = self.as_f64().is_none()
            && keeps_alpha(n, a, &self)
            && a > -2.0
            && n > 2.0
            && z.im != 0.0
            && b > 0.0
            && -b * (0.5 * (z + 1.0).norm()).ln() > (HYP2F1_ETHRESH / f64::EPSILON).ln();
        if ((a + 1.0).abs() < HYP2F1_EPS || shift) && EXACT_N_MINUS_1.contains(&n) {
            let c = a + 1.0;
            let d = n + c;
            let child = |n, alpha: Dd| match connect(n, alpha.hi) {
                Some((p, _)) => (Self::from(p), true),
                None => (self.jacobi::<false>(n, alpha, beta, lo), false),
            };
            let (p, p_connected) = child(n, alpha + 1.0);
            let (q, q_connected) = child(n - 1.0, alpha + 2.0);
            let (x, e) = (self - 1.0, 0.5 * (n + b));
            let y = if p_connected || q_connected {
                // Scale before multiplying a near-overflow connected child.
                p * (c / d) + q * (x * (e / d))
            } else {
                // Multiply by q first, so a huge complex x cannot make 0 * inf.
                (p * c + q * x * e) / d
            };
            if !shift || y.is_finite() {
                return y;
            }
        }
        // Unlike in xsf, for an integer α = -l with 2 <= l <= n, where the binomial vanishes at a
        // pole of the 2F1, use the factorization of `eval_jacobi_l_real`:
        // binom(n + β, l) / binom(n, l) ((x - 1) / 2)^l P_{n-l}^{(l, β)}.
        if n.fract() == 0.0 && n <= MAX_RECURRENCE_DEGREE && is_neg_int(a) && -a <= n {
            // (the polynomial vanishes identically where binom(n + β, l) has a zero factor)
            if b.fract() == 0.0 && (n + a + 1.0..=n).contains(&-b) {
                return if self.is_nan() { self } else { Self::ZERO };
            }
            let w = (self - 1.0) * 0.5;
            let p = self.jacobi::<CONNECT>(n + a, -alpha, beta, lo);
            let factor = || Self::endpoint_power(Self::one(), w, n, -a, b).norm();
            // Unlike in xsf, retry at a separate scale if `p` is out of range.
            if let Some(x) = self.as_f64()
                && !in_range(p.norm())
                && !is_decided(p.norm(), factor())
                && let Some(y) = jacobi_retry::<false>(n, [alpha, beta], x, lo)
            {
                return Self::from(y);
            }
            return Self::endpoint_power(p, w, n, -a, b);
        }
        // Unlike in xsf, where the binomial is NaN for an integer α < -n, use the checked product
        // of `jacobi_near_int_alpha` there on the real axis, and near an integer α < -1 for real
        // x, unless it is inaccurate.
        // (`w` is exact but for a subnormal low word)
        if let Some(y) = self.near_int_alpha(n, a, b, |x| half_1mx(x, lo)) {
            return y;
        }
        // Unlike in xsf, use the recurrence where the 2F1 in (1 - x)/2 > 1 cancels.
        if let Some(p) = self
            .as_f64()
            .and_then(|x| try_jacobi_recurrence(n, a, b, x, 0.0))
        {
            return Self::from(p);
        }
        // Unlike in xsf, reflect (DLMF Table 18.6.1) to factor the zero at x = -1 of an integer β.
        if n.fract() == 0.0
            && n <= MAX_RECURRENCE_DEGREE
            && is_neg_int(b)
            && -b <= n
            && let Some(x) = self.as_f64()
            && (x + 1.0).abs() < 1.0
        {
            if (lo, beta.lo) == (0.0, 0.0) {
                return (self * -1.0).jacobi::<CONNECT>(n, beta, alpha, -lo) * neg_one_pow(n);
            }
            // (a nearby zero or a large α amplifies `lo`)
            let w = half_1mx(-x, -lo);
            if let Some(y) = jacobi_bounded(n, [beta, alpha, w], Scaled::ONE) {
                return Self::from(y * neg_one_pow(n));
            }
        }
        // Unlike in xsf, for an integer α < -n off the real axis, factor the zero at x = -1 of an
        // integer β in the exact (x + 1) / 2.
        if let Some(p) = Self::int_alpha_left_zero(
            n,
            a,
            b,
            || (self + 1.0) * 0.5,
            |n| self.jacobi::<true>(n, alpha, -beta, lo),
        ) {
            return p;
        }
        // Unlike in xsf, use the binomial at the negative integer top.
        let d = if is_int_alpha_below_n(n, a) {
            jacobi_int_binom(n, a)
        } else if keeps_alpha(n, a, &self) {
            binom_alpha(n, a)
        } else {
            jacobi_binom(n, a)
        };
        // Unlike in xsf, use the real endpoint binomial directly.
        if endpoint && z.re == 1.0 && self.as_f64().is_some() {
            if !n.is_finite() || n.fract() == 0.0 {
                return Self::from(d);
            }
            if a < 0.0 && is_nonpos_int(a) {
                return Self::from(0.0_f64.copysign(d));
            }
            let retry = || jacobi_fractional_endpoint(n, a);
            return Self::from(retry_if(!d.is_normal(), d, retry));
        }
        // the Legendre case of `hyp2f1_sh` is the recurrence that failed above, and the real
        // one needs an exact `lam = 2a + 1`
        let exact_lam = self.as_f64().is_none() || two_sum(a + b, 1.0).1 == 0.0;
        // Unlike in xsf, use the symmetric recurrence only for finite parameters.
        let sym = a == b && a.is_finite() && !(tried && a == 0.0) && exact_lam;
        let shapes = [alpha, beta, alpha + 1.0].map(|s| (s.hi, s.lo));
        let (g, normalized) =
            self.hyp2f1_sh_shapes(n, n + a + b + 1.0, a + 1.0, a + b + 1.0, sym, shapes, lo, false);
        // (monic callers divide an infinity by their normalization, which can also be infinite)
        let g = if monic {
            g
        } else {
            overflowed_hyp2f1(g, [n, n + a + b + 1.0, a + 1.0], self)
        };
        // Unlike in xsf, a recurrence in the unrounded shapes includes the binomial.
        if normalized {
            return g;
        }
        // Unlike in xsf, retry at a separate scale if a factor that is out of range leaves the
        // product undecided.
        if n.fract() == 0.0
            && !is_decided(g.norm(), d.abs())
            && let Some(x) = self.as_f64()
            && let Some(y) = jacobi_retry::<false>(n, [alpha, beta], x, lo)
        {
            return Self::from(y);
        }
        // Unlike in xsf, retry with separate scales for noninteger n if either factor is nonfinite.
        let nonfinite = !d.is_finite() || !g.is_finite();
        if let Some(x) = self.as_f64()
            && nonfinite
            && n.fract() != 0.0
            && let shapes = [n.into(), alpha, beta, alpha + 1.0]
            && let Some(y) = jacobi_scaled_product(g.re(), shapes, x, lo)
            && (y.is_finite() || !monic)
        {
            return Self::from(y);
        }
        let p = g * d;
        // Unlike in xsf, check cancellation by the coefficient recurrence of DLMF 18.5.8.
        // Leave nonfinite real-axis values to the scaled retries, including gengegenbauer_point.
        let check = self.as_f64().is_none() && (z.im != 0.0 || p.is_finite());
        if check
            && !is_classical(a, b)
            && int_degree(n, 0.0, 0.0).is_some()
            && let Some(y) = self.coefficient_retry(n, alpha, beta, lo, p)
        {
            return y;
        }
        // Unlike in xsf, factor the left endpoint zero if the original evaluation loses digits.
        if b <= -1.0
            && a + 1.0 >= HYP2F1_EPS
            && let Some(p) = jacobi_left_zero(n, a, b, &self, &p)
        {
            return p;
        }
        p
    }

    /// Retry a discrepant complex Jacobi value, checking both coefficient components in Dd.
    fn coefficient_retry(self, n: f64, a: Dd, b: Dd, lo: f64, p: Self) -> Option<Self> {
        let z = self.into();
        let arg = [z.re, lo, z.im];
        let iy = self - z.re;
        let (r, i) = jacobi_coefficient(n, a.hi, b.hi, arg)?;
        if (p - r - iy * i).norm() <= HYP2F1_ETHRESH * r.abs() {
            return None;
        }
        let (u, v) = jacobi_coefficient(n, a, b, arg)
            .filter(|&(u, v)| agrees_with_dd(r, u) && (z.im == 0.0 || agrees_with_dd(i, v)))?;
        let y = iy * v + u;
        (y.is_finite() && !((p - y).norm() <= HYP2F1_ETHRESH * y.norm())).then_some(y)
    }

    #[inline]
    fn near_int_alpha(&self, n: f64, a: f64, b: f64, w: impl FnOnce(f64) -> Dd) -> Option<Self> {
        let int_below = is_int_alpha_below_n(n, a);
        let x = if int_below {
            self.as_real()
        } else {
            self.as_f64().filter(|_| is_near_int_alpha(n, a))
        }?;
        // Past the product's degree cap, a complex input continues to the other evaluators.
        let return_nan = int_below && (self.as_f64().is_some() || n <= HYP2F1_RECUR_MAXITER);
        let w = w(x);
        jacobi_near_int_alpha(n, a, b, w)
            .map(|(y, _)| Self::from(y))
            .or_else(|| jacobi_bounded(n, [a.into(), b.into(), w], Scaled::ONE).map(Self::from))
            .or_else(|| return_nan.then(|| *self * f64::NAN))
    }

    /// `P_n^(α, -l)` for an integer `α < -n` and `1 <= l <= n` as `binom(n + α, l) / binom(n, l)
    /// w^l P_{n-l}^(α, l)`, given `w = (x + 1) / 2` and `p(n - l) = P_{n-l}^(α, l)` at the same
    /// `x` (DLMF 18.5.8 and Table 18.6.1), if finite
    fn int_alpha_left_zero(
        n: f64,
        a: f64,
        b: f64,
        w: impl FnOnce() -> Self,
        p: impl FnOnce(f64) -> Self,
    ) -> Option<Self> {
        let zero =
            is_int_alpha_below_n(n, a) && n <= MAX_RECURRENCE_DEGREE && is_neg_int(b) && -b <= n;
        let w = zero.then(w).filter(|w| w.norm() < LEFT_ZERO_RADIUS)?;
        Some(Self::endpoint_power(p(n + b), w, n, -b, a)).filter(Self::is_finite)
    }

    /// `p w^l` times [`jacobi_endpoint_ratio`]`(n, l, c)`
    fn endpoint_power(p: Self, w: Self, n: f64, l: f64, c: f64) -> Self {
        // (one factor of the ratio and the power at a time, with the binary exponent split
        // off, so the magnitude stays in range until the final scaling; `p` itself can still
        // overflow for huge parameters)
        let split = |p: Self| {
            let e = frexp_f64(p.norm()).1;
            (p.ldexp(-e), e)
        };
        let (p, e) = jacobi_endpoint_factors(n as i32, l as i32, c).fold(split(p), |(p, e), r| {
            let (p, k) = split(p * (w * r));
            (p, e + k)
        });
        p.ldexp(e)
    }

    /// `eval_jacobi` at a real degree
    #[inline]
    fn jacobi_of_real_degree(self, n: f64, a: f64, b: f64) -> Self {
        // Unlike in xsf, continue from the real axis by Taylor expansion (DLMF 15.10.1).
        if let Some(y) = jacobi_near_axis(self, n, a, b) {
            return y;
        }
        // Unlike in xsf, return NaN on the real cut unless the series terminates.
        if self.on_cut(n, -1.0)
            && let Some(y) = jacobi_cut(n, a, b)
        {
            return Self::from(y);
        }
        // Unlike in xsf, lower c in double-double before trying the competing Pfaff forms near -1.
        // As in series_too_long, compare their estimated peak index n*w/(1-w) with the seed's decay
        // length -ln(eps^2)/(1-w). Only try it if that length fits the iteration limit.
        if let Some(x) = self.as_f64()
            && x < -0.5
            && n < HYP2F1_MAXITER as f64
            && is_classical(a, b)
            && n.fract() != 0.0
        {
            if let Some(y) = jacobi_large_left(n, a.into(), b.into(), x.midpoint(1.0)) {
                return Self::from(y.hi);
            }
            let w = (Dd::ONE - x).mul_pwr2(0.5);
            let decay = -EPSILON_SQ.ln();
            let c = Dd::ONE + a;
            if n * w.hi > decay
                && (1.0 - w.hi) * HYP2F1_MAXITER as f64 > decay
                && let Some(y) = jacobi_lowered_dd(n, [a.into(), b.into(), c], w, f64::EPSILON)
            {
                return Self::from(y);
            }
        }
        // Unlike in xsf, try a lower-parameter Pfaff recurrence for -2 < α < -1, also for
        // complex arguments on the real axis.
        let x = self.as_real().filter(|x| {
            -2.0 < a
                && a < -1.0
                && b > -1.0
                && x.abs() < 1.0
                && (1.0..HYP2F1_MAXITER as f64).contains(&n)
                && n.fract() != 0.0
        });
        if let Some(x) = x {
            let old = x.jacobi::<true>(n, a.into(), b.into(), 0.0);
            let candidate =
                jacobi_left_connection::<true>(n, a, b, x.midpoint(1.0)).or_else(|| {
                    let (g, err) = crate::ext::jacobi_pfaff(n, a, b, x, old / binom_alpha(n, a))?;
                    let y = jacobi_fractional_endpoint(n, a)? * g;
                    Some((y, (err + 4.0 * MACHEP) * y.abs()))
                });
            if let Some((y, error)) = candidate {
                let gap = (old.clamp(-f64::MAX, f64::MAX) - y).abs();
                if y.is_normal() && error.is_finite() && (old.is_nan() || gap > 2.0 * error) {
                    return Self::from(y);
                }
            }
            return Self::from(old);
        }
        self.jacobi::<true>(n, a.into(), b.into(), 0.0)
    }
}

impl<Z: sealed::OrthoPolyArg> Jacobi for Z {}

impl<Z: sealed::OrthoPolyArg> PolyArg<f64> for Z {
    type Output = Self;

    #[inline]
    fn eval_jacobi(self, n: f64, a: f64, b: f64) -> Self {
        let y = self.jacobi_of_real_degree(n, a, b);
        jacobi_rescued::<false, _>(y, n, [a.into(), b.into()], self, 0.0)
    }

    /// Corresponds to `xsf::detail::eval_legendre`
    #[inline]
    fn eval_legendre(self, n: f64) -> Self {
        if self.is_nan() {
            return self;
        }
        // Unlike in xsf, use the recurrence of the integer degrees for those (see above), for
        // complex z in `hyp2f1_sh`
        let p = int_degree(n, 0.0, 0.0)
            .zip(self.as_f64())
            .map(|(n, x)| Self::ZERO + x.eval_legendre(n));
        // Unlike in xsf, also for complex z on the real axis, use the real fractional degrees.
        p.filter(sealed::OrthoPolyArg::is_finite)
            .or_else(|| legendre_fractional(n, Dd::new(self.as_real()?)).map(Self::from))
            .unwrap_or_else(|| {
                // Unlike in xsf, return NaN on the real cut for noninteger degrees.
                if self.on_cut(n, -1.0) {
                    Self::from(f64::NAN)
                } else {
                    self.hyp2f1_sh(n, n + 1.0, 1.0, 1.0, true)
                }
            })
    }

    #[inline]
    fn eval_sh_jacobi(self, n: f64, a: f64, b: f64) -> Self {
        // Unlike in xsf, use the unrounded shifted argument in the left connection.
        if let Some(t) = self.as_f64()
            && let Some(y) = jacobi_large_left(n, a.into(), b.into(), t)
        {
            return Self::from(y.hi);
        }
        let y = self.shifted_jacobi::<true>(n, [(a, 0.0), (b, 0.0)]);
        shifted_jacobi_rescued::<false, _>(y, n, [a.into(), b.into()], self)
    }

    #[inline]
    fn gengegenbauer(self, n: f64, p: f64, q: f64, norm: f64) -> Self {
        // Unlike in xsf, return NaN on the cut even at (n + p)_n = 0 (DLMF 5.2.5).
        if self.on_cut(n, 0.0) {
            Self::from(f64::NAN)
        } else if let Some(t) = self.as_f64()
            && let Some(y) = jacobi_large_left(n, Dd::new(p) - q, Dd::new(q) - 1.0, t)
            && let s = Dd::new(n) + p
            && let Some(l) = ln_abs_gamma_ratio_dd([Dd::ONE + n, s], [s + n])
        {
            // Unlike in xsf, apply the monic normalization before rounding the left connection.
            Self::from(exp_rounded_times(l, y))
        } else {
            let g = gengegenbauer_point(self, n, p, q, norm);
            shifted_jacobi_rescued::<true, _>(g, n, [Dd::new(p) - q, Dd::new(q) - 1.0], self)
        }
    }

    #[inline]
    fn shifted_jacobi<const CHECKED: bool>(self, n: f64, shapes: [(f64, f64); 2]) -> Self {
        let [(a, da), (b, db)] = shapes;
        let alpha = dd(a, da);
        let beta = dd(b, db);
        // Only generalized Gegenbauer checks the cut itself and divides by a normalization.
        let monic = !CHECKED;
        // Unlike in xsf, check the Jacobi cut before shifting the argument.
        let on_cut = CHECKED && self.on_cut(n, 0.0);
        if on_cut && let Some(y) = jacobi_cut(n, a, b) {
            return Self::from(y);
        }
        // (complex z on the real axis only for fractional degrees: integer ones keep the complex
        // path, whose near-pole checks come after the endpoint)
        let t = self
            .as_f64()
            .or_else(|| self.as_real().filter(|_| n.fract() != 0.0));
        // Unlike in xsf, integer degrees keep the rounding error of Re(2z - 1) in the recurrence.
        let lo = two_sum(2.0 * self.re(), -1.0).1;
        let z = self * 2.0 - 1.0;
        if lo != 0.0
            && lo.is_finite()
            && let Some(p) = int_degree(n, a, b)
                .and_then(|n| eval_jacobi_l_reflected::<_, true>(n, a, b, z, lo, CHECKED))
                .filter(sealed::OrthoPolyArg::is_finite)
        {
            return p;
        }
        // Unlike in xsf, use the unrounded complement for the fractional left connection, also for
        // complex z on the real axis.
        if let Some((p, _)) = t.and_then(|t| jacobi_left_connection::<false>(n, a, b, t)) {
            return Self::from(p);
        }
        if lo != 0.0 {
            // Unlike in xsf, use the exact w = 1 - t in the checked product near an integer α < -1,
            // and for complex t where it fails, factor the zero at t = 0 in the exact t (see
            // `jacobi`).
            if let Some(p) = self
                .as_real()
                .and_then(|t| z.near_int_alpha(n, a, b, |_| Dd::ONE - t))
                .filter(|y| t.is_some() || !y.is_nan())
                .or_else(|| {
                    Self::int_alpha_left_zero(
                        n,
                        a,
                        b,
                        || self,
                        |n| self.shifted_jacobi::<true>(n, [(a, da), (-b, -db)]),
                    )
                })
            {
                return p;
            }
            // Unlike in xsf, sum the series of a low degree directly. For other fractional degrees
            // where `2t - 1` rounds near -1, use Pfaff's transformation in the exact `t` (see
            // `hyp2f1_shifted`), with the exact `c - b = -n - b`, which can vanish.
            let pfaff = |t| hyp2f1_left_pfaff_real(-n, Dd::new(-n) - b, Dd::ONE + a, t);
            if let Some(t) = t
                && (0.0..0.25).contains(&t)
                && n.fract() != 0.0
                && a > -1.0
                && let (y, _) = jacobi_low_degree(n, [alpha, beta], Dd::ONE - t, || {
                    (pfaff(t).unwrap_or(f64::NAN), false)
                })
                && let p = times_jacobi_binom(y, n, alpha)
                && !p.is_nan()
            {
                return Self::from(p);
            }
            // After an inexact shift, use the fallback without a connection at the rounded point.
            if let Some(x) = z.as_f64() {
                // Unlike in xsf, keep the low word of 2t - 1 for the recurrence and scaled retry.
                return try_jacobi_recurrence(n, a, b, x, lo)
                    .map_or_else(|| z.eval::<false>(n, alpha, beta, lo, monic), Self::from);
            }
        }
        // Unlike in xsf, keep the low word of 2z - 1 for integer degrees and the complex left
        // connection past -1.
        if CHECKED && !on_cut && n.fract() != 0.0 && (t.is_some() || self.re() >= 0.0) {
            z.jacobi_of_real_degree(n, a, b)
        } else {
            z.eval::<true>(n, alpha, beta, lo, monic)
        }
    }

    #[inline]
    fn eval_sh_legendre(self, n: f64) -> Self {
        // Unlike in xsf, keep the complementary argument when the shift rounds near -1.
        // For 1/4 <= t <= 1, Sterbenz's lemma makes 2*t - 1 exact.
        if let Some(p) = self
            .as_real()
            .filter(|&t| 0.0 < t && t < 0.25)
            .and_then(|t| legendre_fractional(n, Dd::new(2.0 * t) - 1.0))
        {
            return Self::from(p);
        }
        // Unlike in xsf, keep the rounding error of the shift for integer degrees on the real axis.
        if let Some(t) = self.as_real().filter(|&t| shifted_residual(t).is_some())
            && let Some(n) = int_degree(n.max(-1.0 - n), 0.0, 0.0)
        {
            return Self::from(t.eval_sh_legendre(n));
        }
        // Unlike in xsf, check the real cut before shifting the argument.
        if self.on_cut(n, 0.0) {
            Self::from(f64::NAN)
        } else {
            (self * 2.0 - 1.0).eval_legendre(n)
        }
    }

    #[inline]
    fn eval_gegenbauer(self, n: f64, alpha: f64) -> Self {
        let y = gegenbauer(n, alpha, self);
        retry_if(y.is_nan(), y, || gegenbauer_rescaled(n, alpha, self))
    }

    #[inline]
    fn eval_chebyshev<const SECOND: bool>(z: Self, n: f64) -> Self {
        chebyshev::<SECOND, false, _>(n, z)
    }

    #[inline]
    fn eval_sh_chebyshev<const SECOND: bool>(self, n: f64) -> Self {
        chebyshev::<SECOND, true, _>(n, self)
    }

    #[inline]
    fn eval_genlaguerre(self, n: f64, alpha: f64) -> Z {
        let y = genlaguerre(n, alpha, self);
        // (the NaN for an α that isn't above -1 is by definition, and returns at once)
        retry_if(y.is_nan(), y, || (alpha > -1.0).then(|| laguerre_rescaled(n, alpha, self))?)
    }
}

/// Legendre function of fractional degree on the open real segment.
fn legendre_fractional(n: f64, x: Dd) -> Option<f64> {
    // Unlike in xsf, reflect the degree first.
    let n = if n < -1.0 { -1.0 - n } else { n }; // P_n = P_(-n-1)
    if !(n <= MAX_RECURRENCE_DEGREE && n.fract() != 0.0 && x.abs() < Dd::ONE) {
        return None;
    }
    let (w, t) = ((Dd::ONE - x).mul_pwr2(0.5), (Dd::ONE + x).mul_pwr2(0.5));
    // Unlike in xsf, repeat in double-double next to a zero. The recurrence needs n >= 1/2, and is
    // skipped where the logarithmic series converges fast at the full degree.
    Some(legendre_fractional_f64(n, x, w, t).unwrap_or_else(|| {
        if n < 0.5 || t.hi * n * (n + 1.0) <= 0.25 {
            legendre_seeds_dd(n, w, t).0.hi
        } else {
            legendre_pair_dd(n, x, w, t).1.hi
        }
    }))
}

/// `P_n(x)` for fractional `n > -1`, with `w = (1-x)/2` and `t = (1+x)/2`, or `None` where binary64
/// is not accurate enough, e.g. next to a zero.
fn legendre_fractional_f64(n: f64, x: Dd, w: Dd, t: Dd) -> Option<f64> {
    // Unlike in xsf, use the power series only near x = 1 or for low degrees. Its term ratios after
    // the linear term, w |k(k + 1) - n(n + 1)| / (k + 1)^2 for k >= 1, are at most rho.
    let nn = n * (n + 1.0);
    let rho = w.hi * ((nn - 2.0) / 4.0).max(1.0);
    if rho < HYP2F1_RECUR_NEAR1 {
        return legendre_direct(n, w, rho);
    }
    // Near x = -1 the logarithmic series ratios are at most (n + 1)^2 * t <= 3/8 for n >= 2.
    if n < 2.0 || t.hi * nn <= 0.25 {
        return legendre_series(n, t)
            .filter(|&(_, err)| err <= HYP2F1_ETHRESH)
            .map(|(p, _)| p);
    }
    let m = n.floor();
    let a = n - m;
    // Unlike in xsf, recur up from two low-degree seeds.
    let ((p0, e0), (p1, e1)) = (legendre_seed(a, w, t)?, legendre_seed(a + 1.0, w, t)?);
    // DLMF 14.10.3, with integer offsets from n to keep its fractional part exact.
    let (mut prev, mut p, mut sum_abs) = (p0, p1, p0.abs() + p1.abs());
    for j in (0..m as u32 - 1).rev() {
        let v = n - f64::from(j);
        (prev, p) = (p, ((2.0 * v - 1.0) * x.hi).mul_add(p, -(v - 1.0) * prev) / v);
        sum_abs += p.abs();
    }
    // With s = √(1 - x^2) = 2 √(w t), a step scales q = (prev - x p)/s by r = (v - 1)/v and
    // rotates (p, r q), so the norm contracts and a local error in p costs at most its size over
    // s. That is five roundings per iterate, six with higher orders, plus 2|x.lo| for rounding
    // x since (2v - 1)/v < 2. Each seed error also costs its absolute error over s.
    let roundoff = (3.0 * f64::EPSILON + 2.0 * x.lo.abs()) * sum_abs;
    let seed_error = e0 + e1;
    let limit = HYP2F1_ETHRESH * p.abs() * (2.0 * (w.hi * t.hi).sqrt());
    (roundoff + seed_error <= limit).then_some(p)
}

/// `P_n(x)` for fractional `n > -1` from its power series in `w = (1-x)/2`, whose term ratios after
/// the linear term are at most `rho < 1`, or `None` if it cancels to below ε, next to a zero.
fn legendre_direct(n: f64, w: Dd, rho: f64) -> Option<f64> {
    let nn = Dd::new(n) * (Dd::new(n) + 1.0);
    let next =
        |term: Dd, k: f64| (term * w * (Dd::new((k - 1.0) * k) - nn)).quick_div(Dd::new(k * k));
    let ratio = |k: f64| (k - 1.0 - n) * (k + n) / (k * k) * w.hi;
    let first = -(nn * w);
    let p = direct_series(first, first + 1.0, next, ratio, |_| rho);
    (p.abs() >= f64::EPSILON).then_some(p)
}

/// The series `1 + first + ...` to about `ε`, or `ε^2` absolute next to a zero. Its term `k` is
/// `next(previous, k)`, or `ratio(k)` times the previous one in binary64, and the nonincreasing
/// `rho(k)` bounds the term ratios after it.
#[inline]
fn direct_series(
    mut term: Dd,
    mut sum: Dd,
    next: impl Fn(Dd, f64) -> Dd,
    ratio: impl Fn(f64) -> f64,
    rho: impl Fn(f64) -> f64,
) -> f64 {
    let mut k = 1.0;
    // Sum in double-double until the rest can be summed in binary64: with a relative error of 4 eps
    // per step, its error of 4 eps |term| rho / (1 - rho)^2 is then at most eps |sum|.
    while term.hi.abs() * rho(k) > sum.hi.abs() * (1.0 - rho(k)).max(0.0).powi(2) / 4.0 {
        k += 1.0;
        term = next(term, k);
        sum = sum + term;
    }
    // Stop when the remaining tail is below half a unit roundoff of the sum.
    let (mut term, mut tail) = (term.hi, 0.0);
    while term.abs() * rho(k) > sum.hi.abs() * (1.0 - rho(k)) * (f64::EPSILON / 4.0) {
        k += 1.0;
        term *= ratio(k);
        tail += term;
    }
    let sum = (sum + tail).hi;
    // Anything smaller is roundoff, e.g. at an exact zero.
    if sum.abs() < EPSILON_SQ { 0.0 } else { sum }
}

/// `2F1(-n, n + a + b + 1; a + 1; w)` by `direct_series`
fn jacobi_direct(n: f64, [a, b]: [Dd; 2], w: Dd, rho: impl Fn(f64) -> f64) -> f64 {
    let v = a + b + n;
    let next =
        |term: Dd, k: f64| (term * w * (Dd::new(k - 1.0) - n) * (v + k)).quick_div((a + k) * k);
    let ratio = |k: f64| (k - 1.0 - n) * (k + v.hi + v.lo) / (k * (k + a.hi)) * w.hi;
    let first = next(Dd::ONE, 1.0);
    // At equal shapes, separate the degree-one sum x to retain small x near n = 1.
    let sum = if a == b {
        Dd::ONE - w.mul_pwr2(2.0) - (w * (Dd::new(n) - 1.0) * (v + 2.0)).quick_div(a + 1.0)
    } else {
        first + 1.0
    };
    direct_series(first, sum, next, ratio, rho)
}

/// `2F1(-n, n + a + b + 1; a + 1; w)` by `jacobi_direct` if `n` or `-n - a - b - 1` is in `[0, 2]`,
/// else by `other`, which also says if it is normalized. Where the terms decay slowly, `other` is
/// tried first, and kept unless it cancels, as it does next to a zero.
fn jacobi_low_degree(
    n: f64,
    [a, b]: [Dd; 2],
    w: Dd,
    other: impl FnOnce() -> (f64, bool),
) -> (f64, bool) {
    let degree = n.max((-(a + b + 1.0) - n).hi);
    let (q, c) = (degree + a.hi + b.hi + 1.0, a.hi + 1.0);
    // The terms decay about as w^k, to ε^2 within the term limit of `hyp2f1`.
    let terms = HYP2F1_MAXITER as f64;
    let converges = 0.0 < w.hi && (1.0 - w.hi) * terms > -2.0 * LN_EPSILON;
    let applies = (0.0..=2.0).contains(&degree) && converges && is_classical(a.hi, b.hi);
    let rho = applies.then(|| jacobi_tail_ratio(w.hi, q, c, terms as u32));
    let Some(rho) = rho.flatten() else {
        return other();
    };
    // The terms after the linear one have the same sign, so the sizes of all terms, which scale the
    // roundoff, add up to at most this plus the size of the 2F1.
    let size = 2.0 * (degree * q * w.hi / c).max(1.0);
    let slow = rho(1.0) >= HYP2F1_RECUR_NEAR1;
    slow.then(other)
        .filter(|(y, _)| f64::EPSILON * size <= HYP2F1_ETHRESH * y.abs())
        .unwrap_or_else(|| (jacobi_direct(n, [a, b], w, rho), false))
}

/// `P_n^(alpha,-l)(x)` with the zero `((1 + x) / 2)^l` factored out (DLMF Table 18.6.1 and
/// 18.5.8), if it differs from the 2F1 form `value` by more than its error.
#[cold]
fn jacobi_left_zero<Z: sealed::OrthoPolyArg>(
    n: f64,
    a: f64,
    b: f64,
    x: &Z,
    value: &Z,
) -> Option<Z> {
    // Sterbenz's factor-of-two interval keeps the real subtraction exact.
    if !a.is_finite() || b < -n || b.fract() != 0.0 || !(0.5..=2.0).contains(&-x.re()) {
        return None;
    }
    let degree = int_degree(n, -b, a)?;
    let l = -b as i32;
    let m = degree - l;
    let t = (*x + 1.0) * 0.5;
    let distance = t.norm();
    let top = n + a + 1.0;
    let c = 1.0 - b;
    let rho = distance * f64::from(m) * (top / c);
    // Allow 8 ε per degree and 2 ε for scaling, with sum |terms| ≤ exp(ρ).
    let u = (8.0 * n + 2.0) * f64::EPSILON;
    let error = u / (1.0 - u) * rho.exp();
    if !(error <= SQRT_EPSILON) {
        return None;
    }
    let power = num_traits::pow(-t, l as usize);
    let power_magnitude = power.norm();
    if !power_magnitude.is_normal() {
        return None;
    }
    let factor = power * jacobi_endpoint_ratio(degree, l, a);
    if !factor.norm().is_normal() {
        return None;
    }
    let binom = jacobi_endpoint_binom(-b, f64::from(m));
    let series = crate::hyp2f1(-f64::from(m), top, c, t);
    let relative_error = error / series.norm();
    let p = series * binom;
    if !p.norm().is_normal() || !(relative_error <= SQRT_EPSILON) {
        return None;
    }
    let result = factor * p * neg_one_pow(degree);
    let magnitude = result.norm();
    if !magnitude.is_normal() {
        return None;
    }
    // Rounding the original argument perturbs the power by about l * (ε / 2) / |t|.
    let resolved_power =
        power_magnitude > HYP2F1_ETHRESH && HYP2F1_ETHRESH * distance > (-b) * (f64::EPSILON / 2.0);
    // Where it is resolved, switch only on a half-precision discrepancy.
    let threshold = if resolved_power {
        SQRT_EPSILON.max(2.0 * relative_error)
    } else {
        2.0 * relative_error
    };
    let discrepancy = (*value - result).norm();
    (!value.is_finite() || discrepancy / magnitude > threshold).then_some(result)
}

/// The binomial ratio in the factorization of P_n^(-l,beta)(x). See DLMF 18.5.8.
fn jacobi_endpoint_ratio(n: i32, l: i32, beta: f64) -> f64 {
    jacobi_endpoint_factors(n, l, beta).product()
}

/// The factors of [`jacobi_endpoint_ratio`].
fn jacobi_endpoint_factors(n: i32, l: i32, beta: f64) -> impl Iterator<Item = f64> {
    (n - l + 1..=n).map(move |k| (f64::from(k) + beta) / f64::from(k))
}

/// Log absolute Gamma ratios in the Jacobi connection at -1, with v = n + a + 1 (DLMF 15.8.4).
fn jacobi_left_logs(n: Dd, b: Dd, v: Dd) -> Option<[Dd; 2]> {
    let regular = ln_abs_gamma_ratio_dd([n + b + 1.0], [Dd::ONE + n, Dd::ONE + b])?;
    let singular = ln_abs_gamma_ratio_dd([b, v], [v + b])?;
    Some([regular, singular])
}

/// Jacobi (`s = c`) or Gegenbauer (`s = c + b`) at 2t - 1 normalized by (s)_n / Γ(n + 1), with
/// lower parameter c and second shape b.
fn jacobi_complex_left<Z: sealed::OrthoPolyArg>(n: f64, b: f64, t: Z, c: Dd, s: Dd) -> Option<Z> {
    let t = C64::from(t.into());
    // Use the Pfaff region of hyp2f1_shifted where even the first seed has β > |1 - 1/t|.
    (t.re < 0.0
        && t.im != 0.0
        && n > 0.0
        && n.fract() != 0.0
        && c > 0.0
        && n + b < HYP2F1_MAXITER as f64)
        .then_some(())?;
    let r = t.norm();
    (r < 0.25 && b * r > (1.0 - t).norm()).then_some(())?;
    // Unlike in xsf, form both terms of DLMF 15.8.4 before rounding n + β or the recurrence seeds.
    let coefficients = jacobi_left_coefficients(Dd::new(n), Dd::new(b), c, s)?;
    let [(y, e), _] = offset_terms::<false>([Dd::new(-n), Dd::new(-n) - b, c], t, coefficients)?;
    // Allow one epsilon for cancellation in addition to the final rounding.
    let y = C64::from(y);
    (e + f64::EPSILON <= 2.0 * f64::EPSILON).then(|| Z::from_parts(y.re, y.im))
}

/// The coefficients of both terms of DLMF 15.8.4 for `jacobi_complex_left` at degree n, each times
/// (s)_n / Γ(n + 1), unless β or n + β is an integer
fn jacobi_left_coefficients(n: Dd, b: Dd, c: Dd, s: Dd) -> Option<[Scaled; 2]> {
    // Integer β is a limit of DLMF 15.8.4 (DLMF 15.8.10). At an integer n + β its first term
    // vanishes and Pfaff's series terminates (DLMF 15.8.1).
    (!b.is_integer() && !(b + n).is_integer()).then_some(())?;
    // Times (s)_n / n!, the coefficients reflect (DLMF 5.5.3) the gamma functions at -n and -n - β.
    // They are sin π(n + β) / sin πβ (β + 1)_n / n! and -sin πn / π B(β, c + n), each multiplied by
    // (s)_n / (c)_n, which makes the second B(β, c) for Gegenbauer.
    let (n1, b1) = (Dd::ONE + n, Dd::ONE + b);
    let [g, h] = if s == c {
        [scaled_binom(n, b), scaled_gamma_ratio_dd([b, c + n], [c + n + b])]
    } else {
        [
            scaled_gamma_ratio_dd([b1 + n, c, s + n], [n1, b1, s, c + n]),
            scaled_gamma_ratio_dd([b, c], [s]),
        ]
    };
    let sin_pi = |x: Dd| reflection_cos_sin(x * 2.0).1;
    let g = scaled_times(g?, sin_pi(b + n) / sin_pi(b))?;
    let h = scaled_times(h?, sin_pi(n) * Dd::FRAC_2_PI * -0.5)?;
    Some([g, h])
}

/// `y` times `q`, with a few double-double roundings, if normal
fn scaled_times(y: Scaled, q: Dd) -> Option<Scaled> {
    let p = q * y.m;
    p.hi.is_normal().then(|| Scaled {
        m: p.hi,
        l: y.l + p.lo / p.hi,
        err: y.err + 2.0 * EPSILON_SQ,
        ..y
    })
}

/// Jacobi P_n^(a, b)(2t - 1) of fractional degree n near x = -1, from both terms of the left
/// connection (DLMF 15.8.4).
fn jacobi_large_left(n: f64, a: Dd, b: Dd, t: f64) -> Option<Dd> {
    // At integer b, balance O(step^2) interpolation against O(eps^2 / step) roundoff.
    const STEP: f64 = pow2(-34);
    // Start near the seed decay length, where t^k reaches double-double precision: after 106/6
    // terms if t <= 2^-6, else after 106/3.
    let bits_per_term = if t <= pow2(-6) { 6.0 } else { 3.0 };
    let decay = 2.0 * f64::from(f64::MANTISSA_DIGITS) / bits_per_term;
    let degrees = decay..HYP2F1_MAXITER as f64 - b.hi.max(0.0);
    // Keep both shapes below the degree and avoid the pole of Gamma(b) near -1.
    let shapes = a > -1.0 && b > -1.0 + SQRT_EPSILON && a < n && b < n;
    // The smallest positive midpoint of 1 and a binary64 x > -1 is 2^-54.
    let near = (0.5 * MACHEP..=pow2(-3)).contains(&t);
    if !(near && shapes && degrees.contains(&n) && n.fract() != 0.0) {
        return None;
    }
    // Allow 32 eps^2 per lowering step in each term (jacobi_pfaff_dd), relative to an eps target.
    let round = 2.0 * 32.0 * f64::EPSILON * n;
    let n = Dd::new(n);
    let v = n + a + 1.0;
    let log_t = ln_dd(t);
    let (_, sin_n) = reflection_cos_sin(n * 2.0);
    // Unlike in xsf, sum both series in t, lowering c by the Pfaff recurrence where they cancel.
    let hypergeom = |n: Dd, p: Dd, c: Dd| {
        // Skip lowering for short series. With max(n,p) sqrt(t) <= 1 and j >= max(4, -2c), the term
        // ratios are at most 2 * (1/4) * (1/4 + sqrt(t)) <= 3/16.
        let k0 = (-2.0 * c.hi).max(4.0);
        if n.hi.max(p.hi).powi(2) * t <= 1.0
            && k0 < n.hi
            && let Some(y) = jacobi_left_series::<true>(-n, p, c, t, k0)
        {
            return Some(y);
        }
        let (y, err) = jacobi_pfaff_dd(n, p, c, a, t.into())?;
        (err <= f64::EPSILON).then_some(y)
    };
    let connection = |b: Dd| {
        let s = n + b;
        let h = v + b;
        let f = hypergeom(n, h, Dd::ONE + b)?;
        let g = hypergeom(s, v, Dd::ONE - b)?;
        let [regular, singular] = jacobi_left_logs(n, b, v)?;
        let u = regular.exp() * f;
        let w = (singular - log_t * b).exp() * g;
        let u = u * reflection_cos_sin(s * 2.0).1 / reflection_cos_sin(b * 2.0).1;
        let y = u - w * sin_n * b.hi.signum() / (Dd::FRAC_PI_2 * 2.0);
        let resolved = round * u.hi.abs() < y.hi.abs();
        (resolved && w.hi.is_normal() && y.hi.is_normal()).then_some(y)
    };
    if integer_distance(b.hi) < 0.5 * STEP {
        // Near a zero the interpolation error can dominate even if both terms are resolved. Require
        // the relative half-spread to be small enough that its square is below eps.
        let left = connection(b - STEP)?.mul_pwr2(0.5);
        let right = connection(b + STEP)?.mul_pwr2(0.5);
        let y = left + right;
        ((right.hi - left.hi).abs() <= SQRT_EPSILON * y.hi.abs()).then_some(y)
    } else {
        connection(b)
    }
}

/// Sum F(p, q; c; t) where the term ratios after k0 are bounded by 3/8. `FULL` stops at an eps^2
/// tolerance and bounds the roundoff by the lowering budget, instead of eps and sqrt(eps).
fn jacobi_left_series<const FULL: bool>(p: Dd, q: Dd, c: Dd, t: f64, k0: f64) -> Option<Dd> {
    // Allow one term per mantissa bit to reach the geometric tail, then as many to sum it.
    if !(k0 <= f64::from(f64::MANTISSA_DIGITS)) {
        return None;
    }
    let tol = if FULL { EPSILON_SQ } else { MACHEP };
    let (mut term, mut sum, mut mass) = (Dd::ONE, Dd::ONE, 1.0);
    let k = (0..2 * f64::MANTISSA_DIGITS).map(f64::from).find(|&k| {
        term = term * (p + k) * (q + k) * t / ((c + k) * (k + 1.0));
        sum = sum + term;
        mass += term.hi.abs();
        k >= k0 && term.hi.abs() <= tol * sum.hi.abs()
    })?;
    // In the full-precision connection, keep roundoff within the lowering budget.
    let resolved = if FULL {
        (k + 1.0) * mass <= -p.hi * sum.hi.abs()
    } else {
        SQRT_EPSILON * mass <= sum.hi.abs()
    };
    resolved.then_some(sum)
}

/// Keep away from the coalescing solutions (and logarithmic limit) at integer beta.
const MIN_BETA_INTEGER_DISTANCE: f64 = 1e-3;

/// F(-n, p; c; w) and its derivative from the preceding Pfaff value (DLMF 15.2.1).
fn jacobi_axis_pair(n: Dd, p: Dd, c: Dd, beta: Dd, w: Dd) -> Option<[Dd; 2]> {
    let ([f, upper], relative) = jacobi_pfaff_pair(n, p, c, beta, w)?;
    // Comparing coefficients gives (1 - w) F' = -n (F + (p - c) upper / c).
    let term = upper * (beta + n) / c;
    let sum = f + term;
    let error = relative * (f.hi.abs() + term.hi.abs());
    (sum.hi.is_normal() && error <= MACHEP * sum.hi.abs()).then(|| [f, -n * sum / (Dd::ONE - w)])
}

/// Value and derivative in t from the two solutions at -1 (DLMF 15.8.4).
fn jacobi_axis_left(n: f64, a: f64, b: f64, t: Dd) -> Option<([f64; 2], [f64; 2])> {
    let v = Dd::ONE + a + n;
    let [f, df] = jacobi_axis_pair(n.into(), v + b, Dd::ONE + b, a.into(), t)?;
    let [g, dg] = jacobi_axis_pair(Dd::new(n) + b, v, Dd::ONE - b, a.into(), t)?;
    // Reject underflow before scaling by t^(-b).
    let [regular, singular] = jacobi_left_factors(n, b, v).filter(|[_, s]| s.is_normal())?;
    let power = singular * t.hi.powf(-b);
    let slope = g * b / t;
    let values = [f * regular - g * power, df * regular - (dg - slope) * power];
    // As in jacobi_left_connection, charge roundoff before cancellation.
    let mass = [
        (f.hi * regular).abs() + (g.hi * power).abs(),
        (df.hi * regular).abs() + (dg.hi.abs() + slope.hi.abs()) * power.abs(),
    ];
    Some((values.map(|y| y.hi), mass.map(|m| 16.0 * f64::EPSILON * m)))
}

/// One Taylor step in w or 1 - w from the real segment (DLMF 15.10.1).
fn jacobi_near_axis<Z: sealed::OrthoPolyArg>(x: Z, n: f64, a: f64, b: f64) -> Option<Z> {
    let z = x.into();
    let step = -0.5 * z.im;
    let limit = HYP2F1_MAXITER as f64;
    if !step.is_normal() || !(2.0..limit).contains(&n) || n.fract() == 0.0 {
        return None;
    }
    let w = (Dd::ONE - z.re).mul_pwr2(0.5);
    let t = Dd::ONE - w;
    let c = Dd::ONE + a;
    let p = c + n + b;
    // Require a small Taylor step, and large series loss and t^(-b) amplification (DLMF 15.8.4).
    if !(a > -1.0
        && b > 0.0
        && z.im.abs() <= w.hi.min(t.hi)
        && step.abs() * (c.hi / w.hi + (b + 1.0) / t.hi) < 1.0
        && n * p.hi * step * step < w.hi * t.hi
        && n * f64::EPSILON > HYP2F1_ETHRESH * t.hi.powf(b)
        && series_loss(-x, n) > -LN_EPSILON)
    {
        return None;
    }
    let advance = |lower, center: f64, step, values: [f64; 2], errors| {
        let target = Complex::new(center, step);
        let initial = values.map(Complex::from);
        let ([value, ..], [error, ..]) =
            hyp2f1_taylor_c64([-n, p.hi, lower], center.into(), target, initial, errors)?;
        (value.norm().is_normal() && error <= HYP2F1_ETHRESH * value.norm())
            .then(|| Z::from_parts(value.re, value.im))
    };
    // Estimate the seed length by summing log(jacobi_tail_ratio) over the allowed terms.
    if w.hi >= HYP2F1_RECUR_NEAR1
        && integer_distance(b) > MIN_BETA_INTEGER_DISTANCE
        && n + b < limit
        && limit * t.hi < (b + 1.0) * (limit / (n.floor() - 1.0)).ln_1p() - EPSILON_SQ.ln()
    {
        let (values, errors) = jacobi_axis_left(n, a, b, t)?;
        advance(b + 1.0, t.hi, -step, values, errors)
    } else {
        let pair = jacobi_axis_pair(n.into(), p, c, b.into(), w)?;
        let scale = ln_abs_gamma_ratio_dd([c + n], [Dd::ONE + n, c])?;
        let values = pair.map(|v| exp_rounded_times(scale, v));
        advance(c.hi, w.hi, step, values, values.map(|v| f64::EPSILON * v.abs()))
    }
}

/// Jacobi coefficients of the regular and singular solutions at -1 (DLMF 15.8.4 and 5.5.3).
fn jacobi_left_factors(n: f64, b: f64, v: Dd) -> Option<[f64; 2]> {
    let [regular, singular] = jacobi_left_logs(n.into(), b.into(), v)?;
    let u = exp_rounded(regular) * sinpi_sub(n, -b) / sinpi(b);
    let w = exp_rounded(singular).copysign(b) * (sinpi(n) / PI);
    Some([u, w])
}

/// DLMF 15.8.4 with Jacobi normalization in the two Gamma ratios, and its estimated absolute error.
fn jacobi_left_connection<const EXTEND: bool>(
    n: f64,
    a: f64,
    b: f64,
    t: f64,
) -> Option<(f64, f64)> {
    /// At this radius the eventual ratio of successive terms is bounded by 3/8.
    const MAX_COMPLEMENT: f64 = 1.0 / 16.0;
    /// Use the connection for the degrees that would otherwise try the recurrence in n.
    const MIN_DEGREE: f64 = 2.0;

    if !(t <= MAX_COMPLEMENT
        && n > MIN_DEGREE
        && (EXTEND || 0.0 < t && n.fract() != 0.0 && a > -1.0 && b > 0.0)
        && integer_distance(b) > MIN_BETA_INTEGER_DISTANCE)
    {
        return None;
    }
    let v = Dd::new(n) + a + 1.0;
    let h = v + b;
    let k0 = (0.5 * h.hi).max(2.0 * b);
    let s = Dd::new(n) + b;
    // At j > k0, |p+j| <= j, q+j <= 3j and c+j >= j/2, so the ratios are at most 6t <= 3/8.
    let f = jacobi_left_series::<false>(Dd::new(-n), h, Dd::ONE + b, t, k0)?.hi;
    let g = jacobi_left_series::<false>(-s, v, Dd::ONE - b, t, k0)?.hi;
    let [u, w] = jacobi_left_factors(n, b, v)?;
    let u = u * f;
    let w = w * g;
    let power = t.powf(-b);
    let w = if power.is_infinite() {
        let half_power = t.powf(-0.5 * b);
        w * half_power * half_power
    } else {
        w * power
    };
    let y = u - w;
    // Term rounding is amplified by (|u| + |w|) / |y|. Use floor(n) as a roundoff budget
    // on the scale of the alternative recurrence: two seeds and floor(n) - 1 steps.
    (y.is_normal() && (u / y).abs() + (w / y).abs() <= n.floor())
        .then_some((y, 16.0 * f64::EPSILON * (u.abs() + w.abs())))
}

/// `binom(n + α, n)`, if its error before rounding is estimated as at most one unit roundoff
#[cold]
#[inline(never)]
fn jacobi_fractional_endpoint(n: f64, a: f64) -> Option<f64> {
    let d = scaled_binom(n.into(), a.into())?;
    (d.err <= 0.5 * f64::EPSILON)
        .then(|| exp_rounded_times(d.l + Dd::LN_2 * f64::from(d.e), d.m.into()))
}

/// Whether `n >= 1` and `α < -n` are integers
fn is_int_alpha_below_n(n: f64, a: f64) -> bool {
    n >= 1.0 && n.fract() == 0.0 && a.fract() == 0.0 && a < -n
}

/// Whether [`is_int_alpha_below_n`], or `n >= 1` is an integer and `α < -1` is near an integer
fn is_near_int_alpha(n: f64, a: f64) -> bool {
    // (where a pole of c = α + 1 can amplify the rounding in the 2F1 by 1 / distance beyond
    // `HYP2F1_ETHRESH`)
    let near = integer_distance(a) < f64::EPSILON / HYP2F1_ETHRESH;
    is_int_alpha_below_n(n, a)
        || n >= 1.0 && n.fract() == 0.0 && a < -1.0 && a.fract() != 0.0 && near
}

/// `P_n^(alpha, beta)(x)` and its error bound for integer `n`, as `binom(n + alpha, n)` times the
/// terminating 2F1 (DLMF 15.2.4, or 15.2.5 for an integer `α < -n`) at the double-double
/// `w = (1 - x)/2` in scaled double-double, if that bound is at most `HYP2F1_RECUR_TOL`
fn jacobi_near_int_alpha(n: f64, a: f64, b: f64, w: Dd) -> Option<(f64, f64)> {
    // Unlike in xsf, keep even a subnormal binomial scaled until the multiplication. For a positive
    // integer α, the polynomial can terminate earlier at α.
    let binom = if a < 0.0 && n <= HYP2F1_RECUR_MAXITER {
        chu_vandermonde(n, (-a).into(), Dd::ONE, false)
    } else {
        hyp2f1_poly_dd(-n, -a, 1.0, 1.0)
    }?;
    let c = Dd::new(a) + 1.0;
    let q = c + n + b;
    let p = hyp2f1_poly_dd(-n, q, c, w)?;
    let (y, err) = binom.times(p).to_f64();
    (err <= HYP2F1_RECUR_TOL).then_some((y, err))
}

/// (1 - x - lo) / 2
fn half_1mx(x: f64, lo: f64) -> Dd {
    ((Dd::ONE - x) - lo) * 0.5
}

/// `P_n^(α, β)(x + lo)`, divided by `binom(2n + α + β, n)` if `MONIC`, for an integer `n` by
/// `jacobi_bounded` or `jacobi_rescaled`
fn jacobi_retry<const MONIC: bool>(n: f64, [a, b]: [Dd; 2], x: f64, lo: f64) -> Option<f64> {
    let finite = [a.hi, b.hi, x].iter().all(|v| v.is_finite());
    finite.then_some(())?;
    let factor = if MONIC {
        // n! / (s)_n
        let s = a + b + 1.0 + n;
        chu_vandermonde(n, s - 1.0, s, false)?
    } else {
        Scaled::ONE
    };
    jacobi_bounded(n, [a, b, half_1mx(x, lo)], factor)
        .or_else(|| jacobi_rescaled::<MONIC, _>(n, [a, b], x, lo).map(|y| y.0))
}

/// `factor P_n^(α, β)(1 - 2w)` for an integer `n`, if accurate or certain to overflow or underflow
#[cold]
fn jacobi_bounded(n: f64, [a, b, w]: [Dd; 3], factor: Scaled) -> Option<f64> {
    // (this bounds the cost of `ratio` as well)
    (n <= HYP2F1_RECUR_MAXITER).then_some(())?;
    let in_degree = |v: Dd| v.is_integer() && (-n..=-1.0).contains(&v.hi);
    let sign = |k: f64| Scaled {
        m: neg_one_pow(k),
        ..Scaled::ONE
    };
    // (m + b + 1)_l / (m + 1)_l
    let ratio = |l: f64, m: f64, b: Dd| chu_vandermonde(l, -b, Dd::new(m + 1.0), false);
    let s = a + b + 1.0 + n;
    if in_degree(a) {
        // (the factorization of `eval_jacobi_l_real`)
        let l = -a.hi;
        let power = if w.hi == 0.0 {
            Scaled::ZERO
        } else {
            sign(if w.hi > 0.0 { l } else { 0.0 }).with_l(ln_dd(w.abs()) * l)
        };
        let factor = factor.times(ratio(l, n - l, b)?).times(power);
        jacobi_bounded(n - l, [-a, b, w], factor)
    } else if in_degree(b) {
        // DLMF Table 18.6.1
        jacobi_bounded(n, [b, a, Dd::ONE - w], factor.times(sign(n)))
    } else if in_degree(s) && s != -n {
        // (the 2F1 of DLMF 18.5.7 is also that of degree m = -s)
        let m = -s.hi;
        jacobi_bounded(m, [a, b, w], factor.times(ratio(n - m, m, a)?))
    } else {
        jacobi_powers(n, [a, b, w], factor)
    }
}

/// `binom(k + b, k)` at a Jacobi endpoint, including the polynomial at a negative integer top.
fn jacobi_endpoint_binom(k: f64, b: f64) -> f64 {
    if k == 0.0 || b == 0.0 {
        1.0
    } else if k == 1.0 {
        b + 1.0
    } else {
        let integer = b.fract() == 0.0;
        // An integer b can terminate the product after only b factors.
        // After symmetry, an integer binomial with at least MAX_EXP factors is at least
        // binom(2 MAX_EXP, MAX_EXP) >= 2^MAX_EXP. Bound the noninteger product at the same cost.
        let limit = f64::from(f64::MAX_EXP);
        // Rounding k + b to an integer can lose the sign of an underflow.
        let sign = neg_one_pow((-b).floor().clamp(0.0, k));
        if k < limit || (integer && (0.0..limit).contains(&b)) {
            if let Some(p) = hyp2f1_poly_dd(-k, -b, 1.0, 1.0) {
                return p.to_f64().0;
            }
        } else if integer {
            return sign * f64::INFINITY;
        }
        // For noninteger b <= -k/2, k + b is exact (Sterbenz up to |b| = 2k, then k is a
        // smaller integer). Reflect to binom(-1 - b, k) to avoid large negative Gamma arguments.
        let top = k + b;
        let u = if b <= -0.5 * k {
            Dd::new(-top)
        } else {
            Dd::new(b) + 1.0
        };
        let numerator = u + k;
        if let Some(p) = abs_gamma_ratio_dd([numerator], [Dd::new(k + 1.0), u]) {
            return p.copysign(sign);
        }
        if numerator.lo != 0.0 {
            // 1 / (k B(k, b + 1)) avoids rounding k + b near a gamma pole.
            // The reflected numerator -b is exact. On the positive side this tests k + b + 1.
            let (x, y) = if k > b.abs() { (b, k) } else { (k, b) };
            let beta = crate::beta(x, y + 1.0);
            // A subnormal x can overflow the reciprocal even if beta is normal.
            let p = 1.0 / x / beta;
            if beta.is_normal() && p.is_finite() {
                return p;
            }
        }
        crate::binom(top, k).copysign(sign)
    }
}

/// The radius in w = `(x + 1) / 2` for [`Jacobi::int_alpha_left_zero`]: the largest disk around
/// x = -1 within Sterbenz's interval [-2, -1/2], where `x + 1` is exact
const LEFT_ZERO_RADIUS: f64 = 0.25;

/// `binom(n + b, n)` by [`jacobi_endpoint_binom`]
fn jacobi_int_binom(n: f64, b: f64) -> f64 {
    // (for an integer `b < -n`, it is `binom(-b - 1, n)` up to sign, which is symmetric in `n`
    // and `m = -b - 1 - n`, so with the shorter product)
    let m = -(n + b) - 1.0;
    if is_neg_int(b) && (0.0..n).contains(&m) {
        neg_one_pow(n - m) * jacobi_endpoint_binom(m, b)
    } else {
        jacobi_endpoint_binom(n, b)
    }
}

/// Whether the recurrence of `eval_jacobi_l` has positive denominators
fn is_classical(alpha: f64, beta: f64) -> bool {
    alpha > -1.0 && beta > -1.0
}

#[inline]
fn is_jacobi_endpoint(x: f64) -> bool {
    x.abs() == 1.0
}

#[inline]
fn has_large_jacobi_parameter(alpha: f64, beta: f64) -> bool {
    alpha >= JACOBI_QUADRATIC_MIN_PARAM || beta >= JACOBI_QUADRATIC_MIN_PARAM
}

/// `n` as `i32` if it is an integer in `1..=1e5` (to bound the cost of the recurrence) and
/// the parameters are classical
fn int_degree(n: f64, alpha: f64, beta: f64) -> Option<i32> {
    let int = n.fract() == 0.0 && (1.0..=1e5).contains(&n);
    (int && is_classical(alpha, beta)).then_some(n as i32)
}

/// Evaluate at `x + lo` (see `eval_jacobi_l`). For `α, β > -1`, recur directly in x near the origin
/// and optionally compensate the real recurrence elsewhere.
///
/// The difference recurrence starts at 1 and loses small values near -1. For `α, β > -1`, reflect
/// negative real parts (DLMF Table 18.6.1). Only one orientation may give a finite result.
fn eval_jacobi_l_reflected<Z: sealed::OrthoPolyArg, const REPLAY: bool>(
    n: i32,
    alpha: f64,
    beta: f64,
    x: Z,
    lo: f64,
    compensate: bool,
) -> Option<Z> {
    // Unlike in xsf, evaluate the symmetric degree-one polynomial as (1 + α) * x
    // without forming 2 * (1 + α) or subtracting a constant term.
    if n == 1 && alpha == beta && alpha > -1.0 && alpha.is_finite() && x.is_finite() {
        return Some(x.scale_by_one_plus(alpha));
    }
    // Unlike in xsf, evaluate the real-axis quadratic before its cubic recurrence overflows.
    if n == 2
        && has_large_jacobi_parameter(alpha, beta)
        && let Some(v) = jacobi_large_quadratic(alpha, beta, x.into())
    {
        return Some(Z::ZERO + v);
    }
    let classical = is_classical(alpha, beta);
    // Unlike in xsf, compensate the real recurrence away from the origin. The double-double replay
    // near roots can lose x in x - 1 near the origin.
    if compensate
        && n > 0
        && classical
        && let Some(t) = x.as_f64()
        && t.abs() >= ORIGIN_RADIUS
    {
        // Unlike in xsf, divide the coefficients early if their cubic products can overflow.
        if n > 2 && alpha + beta >= RECURRENCE_LIMIT {
            return Some(jacobi_three_term(n, alpha, beta, &(x + lo)).0);
        }
        let arg = RecurrenceDd { hi: t, lo };
        let [y] = jacobi_compensated(n, alpha, beta, [arg]);
        // Unlike in xsf, retry overflowing coefficients on the positive exterior, where the terms
        // of the difference recurrence have the same sign.
        if !y.is_nan() || t.abs() <= 1.0 {
            return Some(Z::from(y));
        }
        if t < 0.0 {
            return Some(eval_jacobi_l::<_, false>(n, beta, alpha, -x, -lo) * neg_one_pow(n));
        }
    }
    let y = if n > 0 && classical && x.re().abs() < ORIGIN_RADIUS && x.norm() < ORIGIN_RADIUS {
        // Unlike in xsf, factor out x when the constant term of 8 P_2 vanishes exactly (DLMF
        // 18.5.7). The replay in x - 1 can lose the entire linear term.
        if compensate
            && n == 2
            && let Some(t) = x.as_f64()
            && let (d, 0.0) = two_sum(alpha, -beta)
            && let (c, 0.0) = two_sum(alpha, beta)
            && two_prod(d, d) == two_sum(c, 4.0)
        {
            let p = (Dd::new(c) + 3.0) * ((Dd::new(c) + 4.0) * t + 2.0 * d) * 0.125;
            return Some(Z::from((p * t).hi));
        }
        // Unlike in xsf, recur in x itself near the origin, where x - 1 rounds x away.
        let (y, prev) = jacobi_three_term(n, alpha, beta, &(x + lo));
        // For odd symmetric polynomials below EPSILON the replay loses more of x.
        if REPLAY && (alpha != beta || n % 2 == 0 || x.re().abs() >= f64::EPSILON) {
            jacobi_pair_replay(n, alpha, beta, x, lo, prev, y)
        } else {
            y
        }
    } else if classical && x.re() < 0.0 {
        let sign = neg_one_pow(n);
        eval_jacobi_l::<_, REPLAY>(n, beta, alpha, x * -1.0, -lo) * sign
    } else {
        eval_jacobi_l::<_, REPLAY>(n, alpha, beta, x, lo)
    };
    y.is_finite().then_some(y)
}

/// `P_n^(α, β)(z)` and `P_{n-1}^(α, β)(z)` by the recurrence in DLMF 18.9.2 for `n >= 1` and both
/// parameters above -1.
fn jacobi_three_term<Z: sealed::OrthoPolyArg>(n: i32, alpha: f64, beta: f64, z: &Z) -> (Z, Z) {
    let ab2 = (alpha + 1.0) + (beta + 1.0);
    let (mut p0, mut p1) = (Z::one(), (*z * ab2 + (alpha - beta)) * 0.5);
    for k in 1..n {
        let k = f64::from(k);
        // 2k + α + β, and the coefficients divided early, so that they don't overflow
        let s = 2.0 * (k - 1.0) + ab2;
        let (r1, r2) = (2.0 * (k + 1.0), k - 1.0 + ab2);
        let a = (s + 1.0) / r2 * ((s + 2.0) / r1);
        let b = (alpha - beta) / r1 * ((alpha + beta) / r2) * ((s + 1.0) / s);
        let c = (k + alpha) / r2 * ((k + beta) / r1) * ((s + 2.0) / s * 2.0);
        let p2 = (*z * a + b) * p1 - p0 * c;
        (p0, p1) = (p1, p2);
    }
    (p1, p0)
}

/// Corresponds to `xsf::detail::eval_jacobi_l`, for `n >= 0`, at `x + lo` for a small real `lo`
fn eval_jacobi_l<Z: sealed::OrthoPolyArg, const REPLAY: bool>(
    n: i32,
    alpha: f64,
    beta: f64,
    x: Z,
    lo: f64,
) -> Z {
    // Unlike in xsf, `alpha + beta + 2` is `(alpha + 1) + (beta + 1)`, which doesn't cancel
    // for alpha and beta near -1.
    let ab2 = (alpha + 1.0) + (beta + 1.0);
    // Unlike in xsf, keep the residual of a rounded argument, which survives the reflection.
    let xm1 = x - 1.0 + lo;
    if n == 0 {
        Z::ZERO + 1.0
    } else if n == 1 {
        (xm1 * ab2 + 2.0 * (alpha + 1.0)) * 0.5
    } else if alpha == -1.0 {
        // Unlike in xsf, for every β (not only |β| = 1), since the recurrence below
        // divides by α + 1. This follows from DLMF 18.5.7 term by term.
        let n = f64::from(n);
        xm1 * ((n + beta) / (2.0 * n)) * x.jacobi_of_real_degree(n - 1.0, 1.0, beta)
    } else {
        let mut d = xm1 * ab2 / (2.0 * (alpha + 1.0));
        let mut p = d + 1.0;
        // Unlike in xsf, `binom(n + alpha, n)` is the product of `(k + alpha) / k` for
        // `alpha > -1`, without the rounding of `n + alpha` in `jacobi_binom`, which costs up to
        // about `ln(n) ulp(n)` (relative), e.g. for the weights of `roots_jacobi`.
        let mut binom = alpha + 1.0;
        // Unlike in xsf, take p_2 from DLMF 18.5.7 where the first step of the recurrence cancels.
        let first = i32::from(first_step_cancels(alpha, beta));
        if first == 1 {
            let h = xm1 * 0.5;
            let p2 =
                h * ((ab2 + 1.0) / (alpha + 1.0)) * (h * ((ab2 + 2.0) / (alpha + 2.0)) + 2.0) + 1.0;
            // p2 - p ~ p2 ~ h² at nonfinite p ~ h
            d = p2 - if p.norm().is_finite() { p } else { Z::ZERO };
            p = p2;
            binom *= 0.5 * (alpha + 2.0);
        }
        for kk in first..n - 1 {
            let k = f64::from(kk) + 1.0;
            let (a, b, denom) = jacobi_coefficients(k, alpha, beta, ab2);
            d = (xm1 * a * p + d * b) / denom;
            p = p + d;
            binom *= (k + 1.0 + alpha) / (k + 1.0);
        }
        if REPLAY {
            let value = x
                .as_f64()
                .filter(|_| jacobi_needs_replay(p.norm(), d.norm()))
                .and_then(|x| replay_jacobi_l(n, alpha, beta, x, lo, p.norm()));
            if let Some(value) = value {
                return Z::from(value);
            }
        }
        if alpha > -1.0 {
            p * binom
        } else {
            p * jacobi_binom(f64::from(n), alpha)
        }
    }
}

/// Whether the first step of the recurrence of `eval_jacobi_l` cancels, by a factor of about
/// 1 / |α + β + 2| where α + 1 and β + 1 have opposite signs (at most 3 for |α + β + 2| ≥ 1)
#[inline]
fn first_step_cancels(alpha: f64, beta: f64) -> bool {
    (alpha < -1.0) != (beta < -1.0) && ((alpha + 1.0) + (beta + 1.0)).abs() < 1.0
}

#[inline]
fn jacobi_coefficients(k: f64, alpha: f64, beta: f64, ab2: f64) -> (f64, f64, f64) {
    let t = 2.0 * (k - 1.0) + ab2;
    let a = t * (t + 1.0) * (t + 2.0);
    let b = 2.0 * k * (k + beta) * (t + 2.0);
    let denom = 2.0 * (k + alpha + 1.0) * ((k - 1.0) + ab2) * t;
    (a, b, denom)
}

#[inline]
fn jacobi_needs_replay(p_abs: f64, d_abs: f64) -> bool {
    // Unlike in xsf, replay where the last denominator and division alone can exceed the relative
    // error tolerance of the Jacobi 2F1 fallback (1e-12). With normal intermediates, the positive
    // denominator accumulates at most 10 roundings: 2 in k + α + 1, 3 in each of k - 1 + ab2 and t,
    // and 2 products (doubling is exact). The division adds one. Holding the numerator fixed, the
    // resulting error in p = p_prev + d is bounded by gamma_11 * |d|, where gamma_m = m*u/(1-m*u)
    // and u is the unit roundoff.
    const ROUNDOFF: f64 = 11.0 * (f64::EPSILON / 2.0);
    const REPLAY_RATIO: f64 = (ROUNDOFF / (1.0 - ROUNDOFF)) / HYP2F1_ETHRESH;
    p_abs < REPLAY_RATIO * d_abs
}

/// Retry in double-double if the last increment can swamp the result. Bound the increment using the
/// last two values after restoring the binomial.
fn jacobi_pair_replay<Z: sealed::OrthoPolyArg>(
    n: i32,
    alpha: f64,
    beta: f64,
    x: Z,
    lo: f64,
    prev: Z,
    cur: Z,
) -> Z {
    let nf = f64::from(n);
    if let Some(t) = x.as_f64()
        && let p_abs = cur.norm()
        && let increment = p_abs + prev.norm() * ((nf + alpha.max(beta)) / nf)
        && jacobi_needs_replay(p_abs, increment)
    {
        // Unlike in xsf, keep the exact zeros shared with U_n at ±1/2 (DLMF 18.7.4).
        let value = if alpha == 0.5 && beta == 0.5 && chebyshev_u_zero(nf, dd(t, lo)) {
            Some(0.0)
        } else if t < 0.0 {
            replay_jacobi_l(n, beta, alpha, -t, -lo, increment).map(|p| neg_if_odd(n, p))
        } else {
            replay_jacobi_l(n, alpha, beta, t, lo, increment)
        };
        value.map_or(cur, Z::from)
    } else {
        cur
    }
}

/// Retry an interior classical evaluation without replacing a zero by a rounding residual.
#[cold]
fn replay_jacobi_l(n: i32, alpha: f64, beta: f64, x: f64, lo: f64, p_abs: f64) -> Option<f64> {
    if p_abs == 0.0 || x.abs() >= 1.0 || !is_classical(alpha, beta) {
        None
    } else {
        let value = eval_jacobi_l_dd(n, alpha, beta, x, lo);
        value.is_finite().then_some(value)
    }
}

/// A real or complex recurrence value `hi + lo`. Unlike `Dd`, addition and multiplication carry
/// only first-order errors in `lo` and leave normalization to the caller.
#[derive(Clone, Copy)]
struct RecurrenceDd<Z> {
    hi: Z,
    lo: Z,
}

impl<Z: sealed::OrthoPolyArg> From<Z> for RecurrenceDd<Z> {
    #[inline]
    fn from(hi: Z) -> Self {
        Self { hi, lo: Z::ZERO }
    }
}

impl<Z: sealed::OrthoPolyArg> Add for RecurrenceDd<Z> {
    type Output = Self;

    #[inline]
    fn add(self, rhs: Self) -> Self {
        let s = Self::sum(self.hi, rhs.hi);
        Self {
            hi: s.hi,
            lo: s.lo + (self.lo + rhs.lo),
        }
    }
}

impl<Z: sealed::OrthoPolyArg> Mul<RecurrenceDd<f64>> for RecurrenceDd<Z> {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: RecurrenceDd<f64>) -> Self {
        let (hi, err) = self.hi.scale_rounding(rhs.hi);
        Self {
            hi,
            lo: err + (self.lo * rhs.hi + self.hi * rhs.lo),
        }
    }
}

impl<Z: sealed::OrthoPolyArg> Mul<f64> for RecurrenceDd<Z> {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: f64) -> Self {
        self * RecurrenceDd::from(rhs)
    }
}

impl<Z: sealed::OrthoPolyArg> RecurrenceDd<Z> {
    /// Apply a real error-free transformation to each component.
    #[inline]
    fn components(a: Z, b: Z, op: impl Fn(f64, f64) -> (f64, f64)) -> Self {
        let a = a.into();
        let b = b.into();
        let (re, re_err) = op(a.re, b.re);
        let (im, im_err) = op(a.im, b.im);
        Self {
            hi: Z::from_parts(re, im),
            lo: Z::from_parts(re_err, im_err),
        }
    }

    #[inline]
    fn sum(a: Z, b: Z) -> Self {
        Self::components(a, b, two_sum)
    }

    /// `self c` for a power of two `c`
    #[inline]
    fn mul_pwr2(self, c: f64) -> Self {
        Self {
            hi: self.hi * c,
            lo: self.lo * c,
        }
    }

    /// The same value with `|lo| <= ulp(hi) / 2`, so that the products, which drop `lo lo`, stay
    /// accurate after a sum cancels
    #[inline]
    fn normalized(self) -> Self {
        Self::sum(self.hi, self.lo)
    }

    /// `normalized` by Fast2Sum, for `|lo| <= |hi|`
    #[inline]
    fn quick_normalized(self) -> Self {
        Self::components(self.hi, self.lo, quick_two_sum)
    }

    /// The rounded value, or `hi` if the error is not finite, e.g. past an overflow
    #[inline]
    fn value(self) -> Z {
        if self.lo.is_finite() {
            self.hi + self.lo
        } else {
            self.hi
        }
    }
}

impl RecurrenceDd<f64> {
    /// `k + self` for an exactly representable `k`
    #[inline]
    fn shift(self, k: f64) -> Self {
        (Self::from(k) + self).normalized()
    }
}

/// Forward differences `[f(k), Δf(k), ..., Δ^(N-1) f(k)]` for a polynomial of degree below `N`
#[derive(Clone, Copy)]
struct ForwardDifferences<Z, const N: usize>([RecurrenceDd<Z>; N]);

impl<Z: sealed::OrthoPolyArg, const N: usize> ForwardDifferences<Z, N> {
    #[inline]
    fn value(&self) -> RecurrenceDd<Z> {
        self.0[0]
    }

    #[inline]
    fn mul_pwr2(self, factor: f64) -> Self {
        Self(self.0.map(|c| c.mul_pwr2(factor)))
    }

    /// From `k` to `k + 1`. Renormalize to keep rounding errors in the low parts from accumulating,
    /// e.g. to 1e-6 for P_n(1 + 1e-12) at n = 1e5.
    #[inline]
    fn advance(&mut self, ordered: bool) {
        for i in 1..N {
            let (u, v) = (self.0[i - 1], self.0[i]);
            let sum = if ordered && i == N - 1 {
                // Fast2Sum when the last difference is exact and no larger than its predecessor.
                let s = RecurrenceDd::components(u.hi, v.hi, quick_two_sum);
                RecurrenceDd {
                    hi: s.hi,
                    lo: s.lo + u.lo,
                }
            } else {
                u + v
            };
            self.0[i - 1] = sum.quick_normalized();
        }
    }
}

/// Leave one third of the exponent range each for the coefficient, the polynomial and growth.
const RECURRENCE_EXPONENT: i32 = f64::MAX_EXP / 3;
const RECURRENCE_LIMIT: f64 = pow2(RECURRENCE_EXPONENT);

/// Splitting a significand in two leaves this many bits for an exact integer multiplier.
const SHORT_BITS: u32 = f64::MANTISSA_DIGITS / 2;

/// The last pair after `steps` updates of `d_k y_{k+1} = a_k y_k - b_k y_{k-1}` from the two seeds
/// in each lane, with the rounding errors of the steps carried to first order
#[inline(never)]
fn compensated_recurrence<
    Z: sealed::OrthoPolyArg,
    const N: usize,
    const L: usize,
    const NORMALIZED: bool,
>(
    steps: i64,
    mut y: [[RecurrenceDd<Z>; 2]; L],
    mut a: [ForwardDifferences<Z, N>; L],
    mut b: ForwardDifferences<f64, N>,
    mut d: ForwardDifferences<f64, N>,
) -> [[Z; 2]; L] {
    // The lanes are rescaled by powers of two, so that the products neither overflow nor lose their
    // rounding errors to underflow.
    const LIMIT: f64 = RECURRENCE_LIMIT;
    // A common power of two cancels, leaving room for coefficient growth and the next product.
    let peak = a
        .iter()
        .map(|a| a.value().hi.into().l1_norm())
        .fold(b.value().hi.abs().max(d.value().hi.abs()), f64::max);
    // A tiny x can leave the highest difference with a subnormal low part.
    let tiny = a.iter().any(|a| {
        let last = a.0[N - 1].hi.into().l1_norm();
        last != 0.0 && last < f64::MIN_POSITIVE / EPSILON_SQ
    });
    let rescale = LIMIT < peak || tiny;
    // Retry each point separately. A scale chosen by another lane can round a tiny coefficient into
    // the subnormal range.
    if L > 1 && rescale {
        return [[Z::from(f64::NAN); 2]; L];
    }
    if rescale && peak > 0.0 && peak < f64::INFINITY {
        let factor = ldexp_f64(LIMIT, -frexp_f64(peak).1);
        a = a.map(|a| a.mul_pwr2(factor));
        b = b.mul_pwr2(factor);
        d = d.mul_pwr2(factor);
    }
    let mut exponents = [0_i64; L];
    let mut offset = 0.0;
    let unit = b.0[1].hi;
    let linear = N == 2;
    // For k >= 2 and alpha >= -1, |2 (k + alpha) x| >= |2 x| in each component.
    let increasing = linear && !NORMALIZED && b.value().hi >= -2.0 * unit;
    // At most 26 significant bits in k and k + 1. Legendre has both integer coefficients.
    let short = linear && steps < 1 << SHORT_BITS;
    let short_d = short && (!NORMALIZED || d.value().hi == 2.0 * unit && d.value().lo == 0.0);
    for k in 1..=steps {
        // Unlike in xsf, form the two linear Gegenbauer coefficients directly in the common
        // power-of-two scale. The integer coefficient needs no rounding correction.
        let (b_k, d_k) = if !linear {
            (b.value(), d.value())
        } else if NORMALIZED {
            ((offset + unit).into(), d.value() + offset.into())
        } else {
            (RecurrenceDd::sum(offset, b.value().hi), (offset + d.value().hi).into())
        };
        for ((y, a), exponent) in y.iter_mut().zip(&mut a).zip(&mut exponents) {
            let size = y.iter().map(|y| y.hi.into().l1_norm()).fold(0.0, f64::max);
            if size > LIMIT {
                *y = y.map(|y| y.mul_pwr2(1.0 / LIMIT));
                *exponent += i64::from(RECURRENCE_EXPONENT);
            } else if 0.0 < size && size < 1.0 / LIMIT {
                *y = y.map(|y| y.mul_pwr2(LIMIT));
                *exponent -= i64::from(RECURRENCE_EXPONENT);
            }
            let [prev, cur] = *y;
            let next =
                three_term_step::<_, NORMALIZED>(a.value(), b_k, d_k, prev, cur, short, short_d);
            *y = [cur, next];
            a.advance(increasing && k >= 2);
        }
        if linear {
            offset += unit;
        } else {
            // The second differences start at 12t + 32 and 12t + 40 and increase by 24.
            b.advance(true);
            d.advance(true);
        }
    }
    array::from_fn(|i| {
        let exponent = exponents[i].clamp(i64::from(i32::MIN), i64::from(i32::MAX));
        y[i].map(|v| v.value().ldexp(exponent as i32))
    })
}

/// `y_{k+1} = (a y_k - b y_{k-1}) / d` with the rounding errors carried to first order
// Specialize on NORMALIZED so the complex step inlines into the recurrence loop.
#[inline]
fn three_term_step<Z: sealed::OrthoPolyArg, const NORMALIZED: bool>(
    a: RecurrenceDd<Z>,
    b: RecurrenceDd<f64>,
    d: RecurrenceDd<f64>,
    prev: RecurrenceDd<Z>,
    cur: RecurrenceDd<Z>,
    short: bool,
    short_d: bool,
) -> RecurrenceDd<Z> {
    // With at most 26 significant bits in c, both halves of y multiply exactly.
    let scale = |y: Z, c: f64, short: bool| {
        if short {
            let head = |x: f64| f64::from_bits(x.to_bits() & !((1 << SHORT_BITS) - 1));
            let z = y.into();
            let h = Z::from_parts(head(z.re), head(z.im));
            let p = y * c;
            (p, (h * c - p) + (y - h) * c)
        } else {
            y.scale_rounding(c)
        }
    };
    let (ay, ay_err) = cur.hi.mul_rounding(a.hi);
    let (by, by_err) = scale(prev.hi, b.hi, NORMALIZED && short);
    let s = RecurrenceDd::sum(ay, -by);
    let inv = 1.0 / d.hi;
    let hi = s.hi * inv;
    let (dy, dy_err) = scale(hi, d.hi, short_d);
    // the rounding errors of this step, and its first-order terms in the errors of a, b and d
    let product_err = (ay_err + a.lo * cur.hi) - (by_err + prev.hi * b.lo);
    let division_err = (s.hi - dy) - (dy_err + hi * d.lo);
    let local = product_err + (s.lo + division_err);
    // the errors of the previous values propagate by the same recurrence
    let lo = ((a.hi * cur.lo - prev.lo * b.hi) + local) * inv;
    RecurrenceDd { hi, lo }
}

/// `P_n^(α, β)(x)` in each lane, for `n >= 1` and `α, β > -1`, by the three-term recurrence (DLMF
/// 18.9.2) in `t = 2k + c` with `c = α + β` and `δ = α - β`,
///
/// ```text
/// 2(k + 1)(k + c + 1) t P_{k+1} = (t + 1)(t (t + 2) x + c δ) P_k - 2(k + α)(k + β)(t + 2) P_{k-1}
/// ```
///
/// with the rounding errors of its steps and coefficients carried to first order
fn jacobi_compensated<const L: usize>(
    n: i32,
    alpha: f64,
    beta: f64,
    x: [RecurrenceDd<f64>; L],
) -> [f64; L] {
    let c = RecurrenceDd::sum(alpha, beta);
    let delta = RecurrenceDd::sum(alpha, -beta);
    let c2 = c.shift(2.0);
    // Unlike in xsf, center P_1 at the nearer endpoint within a factor of two (Sterbenz).
    let p1 = x.map(|x| {
        let re = x.hi;
        if (0.5..=2.0).contains(&re.abs()) {
            let end = if re < 0.0 {
                RecurrenceDd::sum(-1.0, -beta)
            } else {
                RecurrenceDd::sum(1.0, alpha)
            };
            let dx = x + (-re.signum()).into();
            dx * c2.mul_pwr2(0.5) + end
        } else {
            (x * c2 + delta).mul_pwr2(0.5)
        }
        .normalized()
    });
    if n == 1 {
        return p1.map(RecurrenceDd::value);
    }
    let c4 = c.shift(4.0);
    // Unlike in xsf, start with P_2 to avoid dividing by (c + 2)² when both parameters approach -1.
    // Keep the small factor x² - 1 separate near an endpoint (DLMF 18.5.7):
    //   2 P_2 = P_1 (P_1 + x) + (c + 4) (x² - 1) / 4.
    let y = array::from_fn(|i| {
        let p = p1[i];
        let h = x[i].mul_pwr2(0.5);
        let r = (h * h).shift(-0.25);
        let p2 = p.mul_pwr2(0.5) * (p + x[i]).normalized() + r * c4.mul_pwr2(0.5);
        [p, p2.normalized()]
    });
    let pairs = if n == 2 {
        y.map(|pair| pair.map(RecurrenceDd::value))
    } else {
        // At k = 2, t = c + 4. Form the differences analytically to avoid cancellation.
        let c3 = c.shift(3.0);
        let c5 = c.shift(5.0);
        let c6 = c.shift(6.0);
        let increment = (c * delta).mul_pwr2(2.0);
        let dq = c6 * c6 * 6.0;
        let ddq = c.shift(7.0) * 24.0;
        let a = array::from_fn(|i| {
            let x = x[i];
            // t(t + 2)x + cδ = 2c P_1 + 8(c + 3)x, avoiding cancellation of the cubic terms.
            let first = (p1[i] * c + x * c3.mul_pwr2(4.0)).normalized();
            ForwardDifferences([
                first * c5.mul_pwr2(2.0),
                (x * dq + increment).normalized(),
                x * ddq,
                x * 48.0,
            ])
        });
        let p = RecurrenceDd::sum(2.0, alpha) * RecurrenceDd::sum(2.0, beta);
        let second = c4 * 12.0;
        let b = ForwardDifferences([
            (p * c6).mul_pwr2(2.0),
            (p.mul_pwr2(4.0) + (c5 * c.shift(8.0)).mul_pwr2(2.0)).quick_normalized(),
            (second + 32.0.into()).quick_normalized(),
            24.0.into(),
        ]);
        let d = ForwardDifferences([
            c3 * c4 * 6.0,
            (c4 * c.shift(15.0)).mul_pwr2(2.0),
            (second + 40.0.into()).quick_normalized(),
            24.0.into(),
        ]);
        compensated_recurrence::<_, 4, L, false>(i64::from(n) - 2, y, a, b, d)
    };
    array::from_fn(|i| {
        let [prev, cur] = pairs[i];
        // Unlike in xsf, replay near roots in double-double, preserving exact zeros.
        if cur != 0.0 && x[i].hi.abs() < 1.0 {
            jacobi_pair_replay(n, alpha, beta, x[i].hi, x[i].lo, prev, cur)
        } else {
            cur
        }
    })
}

/// `C_n^(alpha)(x)` in each lane, for `n >= 1`, by the three-term recurrence (DLMF 18.9.1)
///
/// ```text
/// (k + 1) C_{k+1} = 2 (k + alpha) x C_k - (k + 2 alpha - 1) C_{k-1}
/// ```
///
/// with the rounding errors of its steps and coefficients carried to first order
fn gegenbauer_compensated<Z: sealed::OrthoPolyArg, const L: usize>(
    n: i64,
    alpha: f64,
    x: [Z; L],
) -> [Z; L] {
    let alpha2 = 2.0 * alpha;
    let y = x.map(|x| [RecurrenceDd::from(Z::one()), RecurrenceDd::from(x) * alpha2]);
    let b = ForwardDifferences([alpha2.into(), 1.0.into()]);
    let d = ForwardDifferences([2.0.into(), 1.0.into()]);
    compensated_recurrence::<_, 2, L, false>(n - 1, y, gegenbauer_x_coefficients(alpha, x), b, d)
        .map(|pair| pair[1])
}

/// Initial value and first difference of `2 (k + α) x` at `k = 1` for both Gegenbauer recurrences.
#[inline]
fn gegenbauer_x_coefficients<Z: sealed::OrthoPolyArg, const L: usize>(
    alpha: f64,
    x: [Z; L],
) -> [ForwardDifferences<Z, 2>; L] {
    let a = RecurrenceDd::sum(1.0, alpha);
    x.map(|x| {
        let x2 = RecurrenceDd::from(x * 2.0);
        ForwardDifferences([x2 * a, x2])
    })
}

// Unlike in xsf, use the quadratic only for comparable finite parameters, so the difference is exact.
#[cold]
fn jacobi_large_quadratic(a: f64, b: f64, z: num_complex::Complex64) -> Option<f64> {
    let x = z.re;
    if z.im != 0.0
        || !a.is_finite()
        || !b.is_finite()
        || !x.is_finite()
        || a.min(b) < 0.5 * a.max(b)
    {
        return None;
    }

    // Complete the square in DLMF 18.5.7 at n = 2, using q = (a - b + (a + b + 3)x)/2.
    let (sh, sl) = two_sum(0.5 * a, 0.5 * b);
    let q = (Dd::new(sh) * x + 0.5 * (a - b)) + Dd::new(sl) * x + 1.5 * x;
    // A lost intermediate here is possible only for large |x|, when
    // |a - b| / (a + b) <= 1/3 ensures that the square forces overflow.
    if !(q.hi.abs() < pow2(513)) {
        return Some(f64::INFINITY);
    }
    // Keep headroom for the square and round before restoring the exponent.
    let eighth = if a == b {
        // Center a*x² - 1/2 before adding the product residuals near a root.
        let (ax, ax_lo) = two_prod(a, x);
        let (axx, axx_lo) = two_prod(ax, x);
        let t = (Dd::new(axx) - 0.5 + axx_lo) + Dd::new(ax_lo) * x;
        t * (Dd::new(a / 16.0) + 7.0 / 32.0) + 3.0 / 64.0 + (3.0 / 16.0) * x * x
    } else {
        let delta = x.mul_add(x, -1.0);
        let correction = (Dd::new(sh / 32.0) + sl / 32.0 + 3.0 / 64.0) * delta - 1.0 / 64.0;
        q.mul_pwr2(1.0 / 16.0) * q + correction
    };
    Some(8.0 * eighth.hi)
}

/// The recurrence of `eval_jacobi_l` in double-double, for real x, `n >= 1` and `alpha != -1`,
/// rounded to `f64`, or NaN on range loss. For `α < -n` in the recurrence region, reject subnormal
/// normalized values unless β is a negative integer.
fn eval_jacobi_l_dd(n: i32, alpha: f64, beta: f64, x: f64, lo: f64) -> f64 {
    let nf = f64::from(n);
    let check_underflow =
        alpha < -nf && jacobi_recurrence_region(nf, alpha, beta, x) && !is_neg_int(beta);
    let (a1, b) = (Dd::new(alpha) + 1.0, Dd::new(beta));
    let (ab2, xm1) = (a1 + (b + 1.0), Dd::new(x) - 1.0 + lo);
    let mut d = xm1 * ab2 / (a1 * 2.0);
    let (mut p, mut binom) = (d + 1.0, a1);
    // Unlike in xsf, take p_2 as in `eval_jacobi_l`.
    let first = i32::from(n > 1 && first_step_cancels(alpha, beta));
    if first == 1 {
        let h = xm1 * 0.5;
        let p2 = h * (ab2 + 1.0) / a1 * (h * (ab2 + 2.0) / (a1 + 1.0) + 2.0) + 1.0;
        d = p2 - p;
        p = p2;
        binom = binom * (a1 + 1.0) * 0.5;
    }
    for kk in first..n - 1 {
        let k = f64::from(kk) + 1.0;
        let t = ab2 + 2.0 * (k - 1.0);
        d = (xm1 * (t * (t + 1.0) * (t + 2.0)) * p + d * ((b + k) * (t + 2.0) * (2.0 * k)))
            / ((a1 + k) * (ab2 + (k - 1.0)) * t * 2.0);
        p = p + d;
        // Unlike in xsf, reject subnormal normalized values.
        if check_underflow && p.hi.is_subnormal() {
            return f64::NAN;
        }
        binom = binom * ((a1 + k) / (k + 1.0));
        // Unlike in xsf, stop once the endpoint factor is unusable.
        if !binom.is_finite() {
            return f64::NAN;
        }
    }
    f64::from(p * binom)
}

/// Coefficient of t^n in F = (1 + u t)^(n + a) (1 + v t)^(n + b) (DLMF 18.5.8). Specialize
/// `scaled_coeff` to real x and the small integer divisors of `Dd::recip_small`, leaving range loss
/// to the caller's agreement check.
fn jacobi_real_coeff(n: i32, a: f64, b: f64, x: f64, lo: f64) -> Option<f64> {
    let x = dd(x, lo);
    let (u, v) = ((x + 1.0).mul_pwr2(0.5), (x - 1.0).mul_pwr2(0.5));
    let uv = u * v;
    let s = Dd::new(f64::from(n) + 1.0) + a + b;
    let (mut prev, mut cur) = (Dd::ZERO, Dd::ONE);
    for i in 0..n {
        let m = Dd::new(f64::from(n - i));
        let p = (m + a) * u + (m + b) * v;
        let q = (s + m.hi) * uv;
        let next = (p * cur + q * prev) * Dd::recip_small(i as u32 + 1);
        (prev, cur) = (cur, next);
    }
    // 2 F_x = t ((2n + a + b) F - t F_t), so P'_n = s [t^(n-1)] F / 2. Near a root, fall back if
    // the condition number in the distance to the nearer endpoint costs half the f64 bits.
    let slope = s.hi * prev.hi * 0.5;
    (cur.hi.abs() > SQRT_EPSILON * (1.0 - x.hi.abs()) * slope.abs()).then_some(cur.hi)
}

/// Integer degrees on the left exterior where the terminating 2F1 can cancel.
fn jacobi_recurrence_region(n: f64, a: f64, b: f64, x: f64) -> bool {
    x < -1.0
        && a < -1.0
        && n.fract() == 0.0
        && (1.0..=MAX_RECURRENCE_DEGREE).contains(&n)
        && (-n..0.0).contains(&(n + a + b + 1.0))
}

/// The coefficient of t^n in (1 + u t)^(n + a) (1 + v t)^(n + b) (DLMF 18.5.8), if normal.
/// Differentiate the product and clear both linear denominators to advance its coefficients.
/// For complex arguments carry the imaginary part divided by y, even for subnormal y.
fn jacobi_coefficient<T: Real>(n: f64, a: T, b: T, arg: [f64; 3]) -> Option<(f64, f64)> {
    let (next, im, exponent) = scaled_coeff::<_, false>(n, a, b, arg, 1.0);
    let y = ldexp_f64(next.to_f64(), exponent);
    let im = ldexp_f64(im.to_f64(), exponent);
    y.is_normal().then_some((y, im))
}

/// Jacobi coefficient and binary exponent, optionally divided by binom(2n + a + b, k) at step k,
/// with 1 and `arg` both scaled by `unit`
fn scaled_coeff<T: Real, const MONIC: bool>(
    n: f64,
    a: T,
    b: T,
    arg: [f64; 3],
    unit: f64,
) -> (T, T, i32) {
    let [x, lo, y] = arg;
    // Adding 1 loses a tiny x or, for a large x, the scaled 1, and both runs can agree without it.
    let split = x.abs().min(unit) < f64::EPSILON;
    let dy = if y == 0.0 { 0.0 } else { 0.5 };
    let y = y * unit;
    let [one, half, dy, x, lo, unit] = [1.0, 0.5, dy, x * unit, lo * unit, unit].map(T::from_f64);
    let (u, v) = ((x + unit + lo) * half, (x - unit + lo) * half);
    let (mut prev, mut next, mut exponent) = (T::from_f64(0.0), one, 0);
    let (mut prev_im, mut im) = (prev, prev);
    // (y^2 can underflow where its products do not)
    let (yy, y) = (T::from_f64(y) * T::from_f64(y), T::from_f64(y));
    let y2 = |w: T| {
        if yy.to_f64() < f64::MIN_POSITIVE {
            y * (y * w)
        } else {
            yy * w
        }
    };
    for i in 0..n as u32 {
        let k = f64::from(i);
        let m = T::from_f64(n - k);
        let p = if split {
            ((a - b) * unit + (m + m + a + b) * (x + lo)) * half
        } else {
            (m + a) * u + (m + b) * v
        };
        let t = T::from_f64(2.0 * n + 1.0 - k) + a + b;
        let d = T::from_f64(k + 1.0);
        let (t, d) = if MONIC { (d - one, t - one) } else { (t, d) };
        let q = t * u * v - y2(t) * half * half;
        let (pi, qi) = ((m + a + m + b) * dy, t * (x + lo) * dy);
        let re = (p * next + q * prev - y2(pi * im + qi * prev_im)) / d;
        let ni = (p * im + q * prev_im + pi * next + qi * prev) / d;
        let e = frexp_f64(re.to_f64().abs().max(ni.to_f64().abs())).1;
        let scale = T::from_f64(ldexp_f64(1.0, -e));
        (prev, next, exponent) = (next * scale, re * scale, exponent + e);
        (prev_im, im) = (im * scale, ni * scale);
    }
    (next, im, exponent)
}

/// `(re, im)` of `P_n^(α, β)(x + lo + iy)`, divided by `binom(2n + α + β, n)` if `MONIC`, each as
/// `(m, e)` for `m 2^e`, by `scaled_coeff` for an integer `n >= 1`, unless its double-double repeat
/// disagrees in a part
fn jacobi_scaled_parts<const MONIC: bool>(
    n: f64,
    a: Dd,
    b: Dd,
    arg: [f64; 3],
) -> Option<[(Dd, i32); 2]> {
    let [x, _, y] = arg;
    // P_n(x) = 2^(kn) [2^(-kn) P_n(x)]: scale a large argument by 2^-k to keep its square finite.
    let k = (frexp_f64(x.abs().max(y.abs())).1 - 1).max(0);
    let unit = ldexp_f64(1.0, -k);
    // The parts proportional to x are stored at its scale, so a subnormal scaled x can leave them
    // too few bits for the comparison below, in both runs alike.
    if x != 0.0 && (x * unit).abs() < f64::from_bits(1) / HYP2F1_ETHRESH {
        return None;
    }
    let (u, ui, e) = scaled_coeff::<f64, MONIC>(n, a.hi, b.hi, arg, unit);
    let (v, vi, ev) = scaled_coeff::<Dd, MONIC>(n, a, b, arg, unit);
    // (on the imaginary axis, a part of a symmetric polynomial vanishes by parity)
    let parity = x == 0.0 && a.hi == b.hi && a.lo == b.lo;
    let agrees =
        |u: f64, v: f64| agrees_with_dd(ldexp_f64(u, e - ev), v) || parity && u == 0.0 && v == 0.0;
    let (m, ey) = frexp_f64(y);
    let parts = [(v, 0), (vi * m, ey - k)].map(|(v, e)| (v, ev + k * n as i32 + e));
    (agrees(u, v.hi) && (y == 0.0 || agrees(ui, vi.hi))).then_some(parts)
}

/// `P_n^(α, β)(x + lo)` by the recurrence of `eval_jacobi_l_real`, if its double-double repeat
/// agrees, for an integer `n`, `x < -1`, `α < -1` and `-n <= n + α + β + 1 < 0`, where the 2F1
/// in (1 - x)/2 > 1 can cancel
fn try_jacobi_recurrence(n: f64, a: f64, b: f64, x: f64, lo: f64) -> Option<f64> {
    let k = n as i32;
    let p_dd = jacobi_recurrence_region(n, a, b, x).then(|| eval_jacobi_l_dd(k, a, b, x, lo))?;
    if p_dd.is_finite() {
        agrees_with_dd(eval_jacobi_l::<_, false>(k, a, b, x, lo), p_dd).then_some(p_dd)
    } else {
        jacobi_near_int_alpha(n, a, b, half_1mx(x, lo))
            .map(|(y, _)| y)
            .or_else(|| jacobi_retry::<false>(n, [a.into(), b.into()], x, lo))
    }
}

/// Whether the error of the double-double repeat `v` of `u`, about `EPSILON |u - v|`, is below
/// `tol`, relative to both
fn dd_error_below(u: f64, v: f64, tol: f64) -> bool {
    (u - v).abs() * f64::EPSILON < tol * u.abs().min(v.abs())
}

/// Whether the estimated error of the double-double repeat is below the 2F1 threshold
fn agrees_with_dd(u: f64, v: f64) -> bool {
    dd_error_below(u, v, HYP2F1_ETHRESH)
}

/// Real Jacobi function of integer degree at `x + lo` for a small `lo` (see `eval_jacobi_l`).
pub(super) fn eval_jacobi_l_real<const REPLAY: bool>(
    n: i32,
    alpha: f64,
    beta: f64,
    x: f64,
    lo: f64,
    compensate: bool,
) -> f64 {
    // Unlike in xsf, share the endpoint product with the real-degree evaluator.
    // At a rounded classical endpoint, try the recurrence with the residual.
    let endpoint = is_jacobi_endpoint(x) && alpha.is_finite() && beta.is_finite();
    // (these recursive calls, unlike `eval_jacobi`, leave the rescue of a NaN to the outer call)
    if n < 0 || endpoint && (lo == 0.0 || !is_classical(alpha, beta)) {
        return x.jacobi_of_real_degree(f64::from(n), alpha, beta);
    }
    let p = eval_jacobi_l_reflected::<_, REPLAY>(n, alpha, beta, x, lo, compensate)
        .unwrap_or_else(|| eval_jacobi_l::<_, REPLAY>(n, alpha, beta, x, lo));
    if is_classical(alpha, beta) {
        return if endpoint && !p.is_finite() {
            x.jacobi_of_real_degree(f64::from(n), alpha, beta)
        } else {
            p
        };
    }
    // Unlike in xsf, recompute in double-double for α < -1 or β < -1, where the recurrence can
    // cancel. Keep the repeat if its estimated error (about EPSILON times that of `p`) is below the
    // 2F1 threshold, unless the scaled 2F1 has an equal or tighter bound. An exact zero of either
    // gives no estimate. `p` is already the 2F1 of P_{n-1}^{(1, β)} for α = -1.
    let near = alpha != -1.0 && n > 0 && (alpha < -1.0 || beta < -1.0);
    if p.is_finite() {
        if !near {
            return p;
        }
        // Unlike in xsf, for -2 < β < -1 < α first try DLMF 18.5.8, whose divisors are at most n.
        if alpha > -1.0
            && beta > -2.0
            && x.abs() < 1.0
            && n.unsigned_abs() <= Dd::RECIP_SMALL_MAX
            && let Some(v) = jacobi_real_coeff(n, alpha, beta, x, lo)
            && agrees_with_dd(p, v)
        {
            return v;
        }
    }
    let p_dd = if alpha == -1.0 {
        // no p_dd for α = -1
        f64::NAN
    } else {
        eval_jacobi_l_dd(n, alpha, beta, x, lo)
    };
    // Unlike in xsf, compare the repeat with the scaled 2F1 of DLMF 18.5.7 from the nearer endpoint
    // (Table 18.6.1). Its bound includes rounding both factors and their product, so it cannot
    // improve an estimate below EPSILON. Leave negative integers to the limits below.
    if p.is_normal()
        && p_dd.is_normal()
        && !dd_error_below(p, p_dd, f64::EPSILON)
        && !is_neg_int(alpha)
        && !is_neg_int(beta)
    {
        let (a, b, w, sign) = if x < 0.0 {
            (beta, alpha, ((Dd::ONE + x) + lo) * 0.5, neg_one_pow(n))
        } else {
            (alpha, beta, half_1mx(x, lo), 1.0)
        };
        if let Some((y, err)) = jacobi_near_int_alpha(f64::from(n), a, b, w)
            && y.is_normal()
            && err < HYP2F1_ETHRESH
            && !dd_error_below(p, p_dd, err)
        {
            return sign * y;
        }
    }
    if agrees_with_dd(p, p_dd) {
        return p_dd;
    }
    // Unlike in xsf, retry at a separate scale where the recurrences disagree.
    if let Some(y) = jacobi_retry::<false>(n.into(), [alpha.into(), beta.into()], x, lo) {
        return y;
    }
    // Unlike in xsf, use the 2F1 where those are nonfinite or cancel. For an integer
    // α = -l with 1 ≤ l ≤ n, the terms below l of DLMF 18.5.7 vanish, so it is
    // binom(n + β, l) / binom(n, l) ((x - 1) / 2)^l P_m^{(l, β)} with m = n - l. For
    // such a beta, reflect (DLMF Table 18.6.1).
    let int_in_range = |t: f64| t.fract() == 0.0 && (-f64::from(n)..=-1.0).contains(&t);
    let reflect = || neg_one_pow(n) * eval_jacobi_l_real::<true>(n, beta, alpha, -x, 0.0, true);
    let f = if int_in_range(alpha) {
        let (l, m) = (-alpha as i32, n + alpha as i32);
        let c = jacobi_endpoint_ratio(n, l, beta);
        // the real degree is more accurate, but its recurrence stops at MAX_RECURRENCE_DEGREE
        let p_m = if f64::from(m) <= MAX_RECURRENCE_DEGREE {
            x.jacobi_of_real_degree(f64::from(m), -alpha, beta)
        } else {
            eval_jacobi_l_real::<true>(m, -alpha, beta, x, 0.0, true)
        };
        c * (0.5 * (x - 1.0)).powi(l) * p_m
    } else if int_in_range(beta) {
        reflect()
    } else if alpha > -1.0 && beta.fract() != 0.0 {
        // Unlike in xsf, reflect a noninteger β < -1 < α unless the term-ratio bound of the
        // 2F1 of DLMF 18.5.7, with the binary64 sum n + α + β + 1, is at most 1/4, which limits
        // the cancellation of its sum to a factor 2.
        let n = f64::from(n);
        let w = 0.5 * (1.0 - x);
        let c = alpha + 1.0;
        if n * w.abs() * ((n + alpha + beta + 1.0).abs() / c).max(1.0) <= 0.25 {
            // Unlike in xsf, form n + α + β + 1 in double-double before rounding it, and use the
            // endpoint binomial.
            let b = (Dd::new(n + 1.0) + beta + alpha).hi;
            jacobi_endpoint_binom(n, alpha) * crate::hyp2f1(-n, b, c, w)
        } else {
            reflect()
        }
    } else {
        x.jacobi::<true>(f64::from(n), alpha.into(), beta.into(), lo)
    };
    // At a root, the 2F1 can be NaN or noise where `p` is an exact zero, so keep that zero unless
    // the 2F1 is close to `p_dd`. Then use `p_dd` for x >= 0, nearer the start x = 1 of its
    // recurrence, and else the 2F1. Where the 2F1 is nonfinite, use a finite `p_dd` or `p`, and
    // else `p` where the 2F1 is NaN.
    //
    // Unlike in xsf, where `p_dd` is nonfinite, that zero can be an underflow, so for x >= -1 use
    // the 2F1 (below, it can cancel, see `try_jacobi_recurrence`).
    if p == 0.0 && (p_dd.is_finite() || x < -1.0) {
        if agrees_with_dd(f, p_dd) {
            return if x >= 0.0 { p_dd } else { f };
        }
        return p;
    }
    [f, p_dd, p]
        .into_iter()
        .find(|v| v.is_finite())
        .unwrap_or(if f.is_nan() { p } else { f })
}

impl PolyArg<i32> for f64 {
    type Output = Self;

    #[inline]
    fn eval_jacobi(self, n: i32, alpha: f64, beta: f64) -> Self {
        let y = eval_jacobi_l_real::<true>(n, alpha, beta, self, 0.0, true);
        jacobi_rescued::<false, _>(y, n.into(), [alpha.into(), beta.into()], self, 0.0)
    }

    #[inline]
    fn eval_sh_jacobi(self, n: i32, alpha: f64, beta: f64) -> Self {
        let y = self.shifted_jacobi::<true>(n, [(alpha, 0.0), (beta, 0.0)]);
        shifted_jacobi_rescued::<false, _>(y, n.into(), [alpha.into(), beta.into()], self)
    }

    fn shifted_jacobi<const CHECKED: bool>(self, n: i32, shapes: [(f64, f64); 2]) -> Self {
        let [(alpha, _), (beta, _)] = shapes;
        // Unlike in xsf, keep the rounding error of a finite 2x - 1.
        let (y, lo) = two_sum(2.0 * self, -1.0);
        let lo = if y.is_finite() { lo } else { 0.0 };
        // Unlike in xsf, keep the difference recurrence for the monic polynomial. Improving only
        // its numerator can expose the independent rounding of the shapes and normalization.
        eval_jacobi_l_real::<true>(n, alpha, beta, y, lo, CHECKED)
    }

    #[inline]
    fn gengegenbauer(self, n: i32, p: f64, q: f64, norm: f64) -> Self {
        let g = gengegenbauer_point(self, n, p, q, norm);
        shifted_jacobi_rescued::<true, _>(g, n.into(), [Dd::new(p) - q, Dd::new(q) - 1.0], self)
    }

    /// Corresponds to `xsf::detail::eval_legendre_l`
    // Integer-degree P_n(x) by forward recurrence on the values p_k = P_k(x) and their
    // differences d_k = p_k - p_{k-1}:
    //   d_{k+1} = ((2k + 1) (x - 1) p_k + k d_k) / (k + 1),  p_{k+1} = p_k + d_{k+1},
    // starting from p_1 = x, d_1 = x - 1. Near x = 0 an explicit power series is used instead.
    #[inline]
    fn eval_legendre(self, n: i32) -> Self {
        let x = self;
        if x.is_nan() {
            return x;
        }

        let n = nonnegative_degree(n);

        if n == 0 {
            1.0
        } else if n == 1 {
            x
        } else if x < 0.0 {
            // Unlike in xsf, use P_n(-x) = (-1)^n P_n(x), since the recurrence below starts at
            // x = 1 (as for `eval_jacobi_l`)
            let sign = neg_one_pow(n);
            sign * (-x).eval_legendre(n)
        } else if x.abs() < ORIGIN_RADIUS {
            // Power series rather than recurrence due to loss of precision
            // http://functions.wolfram.com/Polynomials/LegendreP/02/
            let a = n / 2;
            let mut d = neg_one_pow(a);
            if n % 2 == 0 {
                d *= -2.0 / crate::beta(f64::from(a) + 1.0, -0.5);
            } else {
                d *= 2.0 * x / crate::beta(f64::from(a) + 1.0, 0.5);
            }

            let mut p = 0.0;
            for kk in 0..=a {
                let (n, a, kk) = (f64::from(n), f64::from(a), f64::from(kk));
                p += d;
                d *= -2.0 * x * x * (a - kk) * (2.0 * n + 1.0 - 2.0 * a + 2.0 * kk)
                    / ((n + 1.0 - 2.0 * a + 2.0 * kk) * (n + 2.0 - 2.0 * a + 2.0 * kk));
                if d.abs() < 1e-20 * p.abs() {
                    // converged
                    break;
                }
            }
            p
        } else if near_origin(n.into(), x) {
            // Unlike in xsf, use the origin recurrence for odd degrees here.
            gegenbauer_hyp2f1_origin(n, 0.5, x)
        } else {
            legendre_recurrence(n, [x], [0.0])[0]
        }
    }

    #[inline]
    fn eval_sh_legendre(self, n: i32) -> Self {
        let x = self * 2.0 - 1.0;
        let n = nonnegative_degree(n);
        match shifted_residual(self) {
            // Unlike in xsf, keep the rounding error of 2t - 1 (here < -1/2) in the recurrence.
            Some(lo) if n >= 2 => neg_one_pow(n) * legendre_recurrence(n, [-x], [-lo])[0],
            _ => x.eval_legendre(n),
        }
    }

    #[inline]
    fn eval_gegenbauer(self, n: i32, alpha: f64) -> Self {
        let y = eval_gegenbauer_l::<true>(i64::from(n), alpha, self);
        retry_if(y.is_nan(), y, || gegenbauer_rescaled(n.into(), alpha, self))
    }

    #[inline]
    fn eval_chebyshev<const SECOND: bool>(x: Self, n: i32) -> Self {
        chebyshev_l::<SECOND, false>(n, x)
    }

    #[inline]
    fn eval_sh_chebyshev<const SECOND: bool>(self, n: i32) -> Self {
        chebyshev_l::<SECOND, true>(n, self)
    }

    #[inline]
    fn eval_genlaguerre(self, n: i32, alpha: f64) -> Self {
        genlaguerre_real(n, alpha, self)
    }
}

/// The rounding error of `2t - 1`, if nonzero and `|t| < 1/2`. The cutoff only routes inputs:
/// further out, `2t - 1` is far from -1, so its rounding error is small relative to `2t`.
#[inline]
fn shifted_residual(t: f64) -> Option<f64> {
    let lo = two_sum(2.0 * t, -1.0).1;
    (t.abs() < 0.5 && lo != 0.0).then_some(lo)
}

/// `P_n(x + lo)` for `n >= 1`, where `lo` is the rounding error of `x`
#[inline]
fn legendre_recurrence<const L: usize>(n: i32, x: [f64; L], lo: [f64; L]) -> [f64; L] {
    let delta: [f64; L] = array::from_fn(|i| x[i] - 1.0 + lo[i]);
    let (mut p, mut d) = (x, delta);
    for kk in 0..n - 1 {
        let k = f64::from(kk) + 1.0;
        let a = (2.0 * k + 1.0) / (k + 1.0);
        let b = k / (k + 1.0);
        d = array::from_fn(|i| a * delta[i] * p[i] + b * d[i]);
        p = array::from_fn(|i| p[i] + d[i]);
    }
    p
}

pub(crate) const POINT_BLOCK_LEN: usize = 4;

#[inline]
fn map_points(points: &mut [f64], f: impl Fn(f64) -> f64) {
    for point in points {
        *point = f(*point);
    }
}

#[inline]
pub(crate) fn eval_point_blocks(
    points: &mut [f64],
    block: impl Fn([f64; POINT_BLOCK_LEN]) -> Option<[f64; POINT_BLOCK_LEN]>,
    scalar: impl Fn(f64) -> f64,
) {
    let (mut blocks, tail) = points.split_at_mut(points.len() / POINT_BLOCK_LEN * POINT_BLOCK_LEN);
    while let Some((chunk, rest)) = blocks.split_first_chunk_mut() {
        *chunk = block(*chunk).unwrap_or_else(|| chunk.map(&scalar));
        blocks = rest;
    }
    map_points(tail, scalar);
}

/// `eval_legendre` at `points`, or `eval_sh_legendre` if `SHIFTED`
#[inline]
fn legendre_batch<const SHIFTED: bool>(n: i32, points: &mut [f64]) {
    let n = nonnegative_degree(n);
    let scalar = |t: f64| {
        if SHIFTED {
            t.eval_sh_legendre(n)
        } else {
            t.eval_legendre(n)
        }
    };
    if n < 2 {
        map_points(points, scalar);
        return;
    }
    let block = |t: [f64; POINT_BLOCK_LEN]| {
        let x = if SHIFTED { t.map(|t| t * 2.0 - 1.0) } else { t };
        let abs = x.map(f64::abs);
        let eligible = abs.iter().all(|&x| x <= 1.0 && !near_origin(n.into(), x));
        // A residual lane has 2t - 1 < -1/2, so it is reflected.
        let lo = t.map(|t| -shifted_residual(t).filter(|_| SHIFTED).unwrap_or(0.0));
        eligible.then(|| {
            let p = legendre_recurrence(n, abs, lo);
            let sign = neg_one_pow(n);
            array::from_fn(|i| if x[i] < 0.0 { sign * p[i] } else { p[i] })
        })
    };
    eval_point_blocks(points, block, scalar);
}

#[inline]
fn jacobi_batch<B: PointBuffer>(n: i32, alpha: f64, beta: f64, points: &mut B) {
    let points = points.as_mut();
    let scalar = |x: f64| x.eval_jacobi(n, alpha, beta);
    let block = |x: [f64; POINT_BLOCK_LEN]| {
        // Unlike in xsf, evaluate blocks with points near the origin pointwise.
        let eligible = x.iter().all(|&x| {
            (ORIGIN_RADIUS..=RECURRENCE_LIMIT).contains(&x.abs()) && !is_jacobi_endpoint(x)
        });
        eligible.then(|| {
            let p = jacobi_compensated(n, alpha, beta, x.map(RecurrenceDd::from));
            array::from_fn(|i| if p[i].is_finite() { p[i] } else { scalar(x[i]) })
        })
    };
    if n <= 2 || !is_classical(alpha, beta) || alpha + beta >= RECURRENCE_LIMIT {
        map_points(points, scalar);
    } else {
        eval_point_blocks(points, block, scalar);
    }
}

impl<Z: sealed::RealPointInput> PolyArg<i32> for Z {
    type Output = Z::Buffer;

    #[inline]
    fn eval_jacobi(self, n: i32, alpha: f64, beta: f64) -> Self::Output {
        self.with_buffer(|points| jacobi_batch(n, alpha, beta, points))
    }

    #[inline]
    fn eval_legendre(self, n: i32) -> Self::Output {
        self.with_buffer(|points| legendre_batch::<false>(n, points.as_mut()))
    }

    #[inline]
    fn eval_sh_jacobi(self, n: i32, alpha: f64, beta: f64) -> Self::Output {
        self.with_buffer(|points| map_points(points.as_mut(), |x| x.eval_sh_jacobi(n, alpha, beta)))
    }

    #[inline]
    fn gengegenbauer(self, n: i32, p: f64, q: f64, norm: f64) -> Self::Output {
        self.with_buffer(|points| map_points(points.as_mut(), |x| x.gengegenbauer(n, p, q, norm)))
    }

    #[inline]
    fn eval_sh_legendre(self, n: i32) -> Self::Output {
        self.with_buffer(|points| legendre_batch::<true>(n, points.as_mut()))
    }

    #[inline]
    fn eval_gegenbauer(self, n: i32, alpha: f64) -> Self::Output {
        self.with_buffer(|points| gegenbauer_batch(n, alpha, points))
    }

    #[inline]
    fn eval_chebyshev<const SECOND: bool>(mut points: Self::Output, n: i32) -> Self::Output {
        chebyshev_batch::<SECOND, false, _>(n, &mut points);
        points
    }

    #[inline]
    fn eval_sh_chebyshev<const SECOND: bool>(self, n: i32) -> Self::Output {
        self.with_buffer(|points| chebyshev_batch::<SECOND, true, _>(n, points))
    }

    #[inline]
    fn eval_genlaguerre(self, n: i32, alpha: f64) -> Self::Output {
        self.with_buffer(|points| genlaguerre_batch(n, alpha, points))
    }
}

/// Jacobi polynomial $P_n^{(\alpha,\beta)}(z)$
///
/// For `i32` degrees, accepts `[f64; L]` arrays and `&[f64]` slices, returning `[f64; L]` and
/// `Vec<f64>`, respectively, in input order.
///
/// Corresponds to [`scipy.special.eval_jacobi`][jaceval], and `xsf::eval_jacobi`.
///
/// [jaceval]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.eval_jacobi.html
///
/// # Definition
///
/// $$
/// P_n^{(\alpha,\beta)}(z) = {n + \alpha \choose n} \\,
///   \hyp{2}{1}{-n,\enspace n + \alpha + \beta + 1}{\alpha + 1}{\frac{1 - z}{2}}
/// $$
///
/// where $P_n^{(\alpha,\beta)}$ is a polynomial of degree at most $n$ when $n$ is a nonnegative
/// integer [^DLMF].
///
/// - Returns `NaN` for `f64` $z < -1$ and noninteger $n$, unless $n + \alpha + \beta + 1$ is a
///   nonpositive integer.
///
/// # See also
/// - [`eval_legendre`]: Legendre polynomial $P_n$
/// - [`hyp2f1`](crate::hyp2f1): Gauss' hypergeometric function $_2F_1$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.5.E7>.
#[inline]
pub fn eval_jacobi<N, Z: PolyArg<N>>(n: N, alpha: f64, beta: f64, z: Z) -> Z::Output {
    z.eval_jacobi(n, alpha, beta)
}

/// Legendre polynomial $P_n(z)$
///
/// For `i32` degrees, accepts `[f64; L]` arrays and `&[f64]` slices, returning `[f64; L]` and
/// `Vec<f64>`, respectively, in input order.
///
/// Corresponds to [`scipy.special.eval_legendre`][legeval], and `xsf::eval_legendre`.
///
/// [legeval]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.eval_legendre.html
///
/// # Definition
///
/// $$
/// P_n(z) = \hyp{2}{1}{-n,\enspace n + 1}{1}{\frac{1 - z}{2}}
/// $$
///
/// where $P_n$ is a polynomial of degree $n$ when $n$ is a nonnegative integer [^DLMF].
///
/// - Returns `NaN` for `f64` $z < -1$ and noninteger $n$.
///
/// # Examples
///
/// ```
/// use xsf::eval_legendre;
///
/// let points = [-0.75, -0.25, 0.25, 0.75];
/// let values: [f64; 4] = eval_legendre(3, points);
/// let slice_values: Vec<f64> = eval_legendre(3, points.as_slice());
/// assert_eq!(slice_values, values);
/// ```
///
/// # See also
/// - [`eval_jacobi`]: Jacobi polynomial $P_n^{(\alpha,\beta)}$
/// - [`hyp2f1`](crate::hyp2f1): Gauss' hypergeometric function $_2F_1$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/15.9.E7>.
#[inline]
pub fn eval_legendre<N, Z: PolyArg<N>>(n: N, z: Z) -> Z::Output {
    z.eval_legendre(n)
}

/// Shifted Jacobi polynomial $P_n^{*(\alpha,\beta)}(z)$
///
/// For `i32` degrees, accepts `[f64; L]` arrays and `&[f64]` slices, returning `[f64; L]` and
/// `Vec<f64>`, respectively, in input order.
///
/// # Definition
///
/// $$
/// P_n^{*(\alpha,\beta)}(z) = P_n^{(\alpha,\beta)}(2z - 1)
/// $$
///
/// where $P_n^{(\alpha,\beta)}$ is the Jacobi polynomial ([`eval_jacobi`]) [^DLMF].
///
/// - Returns `NaN` for `f64` $z < 0$ and noninteger $n$, unless $n + \alpha + \beta + 1$ is a
///   nonpositive integer.
///
/// # Notes
///
/// This differs from [`scipy.special.eval_sh_jacobi`][docs], which evaluates the generalized
/// Gegenbauer polynomial $G_n^{(p,q)}$ instead, i.e. [`eval_gengegenbauer`] (scipy/scipy#18988).
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.eval_sh_jacobi.html
///
/// # See also
/// - [`eval_jacobi`]: Jacobi polynomial $P_n^{(\alpha,\beta)}$
/// - [`eval_gengegenbauer`]: Generalized Gegenbauer polynomial $G_n^{(p,q)}$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.5.E7>.
#[inline]
pub fn eval_sh_jacobi<N, Z: PolyArg<N>>(n: N, alpha: f64, beta: f64, z: Z) -> Z::Output {
    z.eval_sh_jacobi(n, alpha, beta)
}

/// Generalized Gegenbauer polynomial $G_n^{(p,q)}(z)$
///
/// For `i32` degrees, accepts `[f64; L]` arrays and `&[f64]` slices, returning `[f64; L]` and
/// `Vec<f64>`, respectively, in input order.
///
/// Corresponds to [`scipy.special.eval_sh_jacobi`][docs] (and `xsf::eval_sh_jacobi`), which,
/// despite its name, isn't the shifted Jacobi polynomial [`eval_sh_jacobi`], see scipy/scipy#18988.
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.eval_sh_jacobi.html
///
/// # Definition
///
/// $$
/// G_n^{(p,q)}(z) = {2n + p - 1 \choose n}^{-1} P_n^{(p-q, q-1)}(2z - 1)
/// $$
///
/// where $P_n^{(\alpha,\beta)}$ is the Jacobi polynomial ([`eval_jacobi`]) [^AS].
///
/// - Returns `NaN` for `f64` $z < 0$ and noninteger $n$.
///
/// # See also
/// - [`eval_jacobi`]: Jacobi polynomial $P_n^{(\alpha,\beta)}$
/// - [`eval_sh_jacobi`]: Shifted Jacobi polynomial $P_n^{*(\alpha,\beta)}$
///
/// [^AS]: M. Abramowitz and I. A. Stegun, *Handbook of Mathematical Functions* (1964), eq. 22.5.2.
#[inline]
pub fn eval_gengegenbauer<N: Copy + Into<f64>, Z: PolyArg<N>>(
    n: N,
    p: f64,
    q: f64,
    z: Z,
) -> Z::Output {
    let nf: f64 = n.into();
    let top = 2.0 * nf + p - 1.0;
    let s = nf + p;
    // Unlike in xsf, the product (s)_n / n! starts from s = n + p near its zeros, where rounding
    // 2n + p - 1, or (i + top) - n in the small-degree loop of `binom`, loses a small factor.
    let product = (near_binom_zeros(nf, s) && nf.fract() == 0.0 && nf <= MAX_RECURRENCE_DEGREE)
        .then(|| {
            (0..nf as u32)
                .map(f64::from)
                .fold(1.0, |r, k| r * (s + k) / (k + 1.0))
        })
        .filter(|r| r.is_normal());
    let norm = product.unwrap_or_else(|| {
        // Unlike in xsf, use the polynomial binomial for a negative integer top and integer
        // n >= 0, unless it overflows.
        let norm = crate::binom(top, nf);
        if norm.is_finite() {
            norm
        } else {
            xsf_binom(top, nf)
        }
    });
    z.gengegenbauer(n, p, q, norm)
}

/// Whether binom(2n + p - 1, n) = 0 for an integer `n`, as for an integer 1 - 2n <= p <= -n
fn vanishing_binom(n: f64, p: f64) -> bool {
    p.fract() == 0.0 && (1.0 - 2.0 * n..=-n).contains(&p)
}

/// Whether s = n + p is a noninteger in (-n, 1), where (s)_n has a factor in (-1, 1)
fn near_binom_zeros(n: f64, s: f64) -> bool {
    (-n..1.0).contains(&s) && s.fract() != 0.0
}

/// Expand G as (4w)^(-n) sum c_k w^k, where w + 1/w = 2t, t = 2x - 1 and |w| <= 1/2. Substitution
/// into the Jacobi equation (DLMF Table 18.8.1) gives the recurrence below with d = α - β, c_0 = 1
/// by monicity and c_(2n-k) = c_k by symmetry under w -> 1/w.
fn gengegenbauer_exterior(n: f64, p: f64, d: Dd, t: Dd) -> f64 {
    // For these shapes the multipliers of c_(k-1) and c_(k-2) are at most 9/k and 1 + 8/k, so
    // induction gives |c_k| <= binom(k + 9, 9). With K the sum of the bit counts, the absolute tail
    // after m <= K is at most 2 binom(K + 10, 9) r^-m < 2^48 r^-m for r >= 2.
    const COEFFICIENT_BITS: f64 = 48.0;
    const TAIL_BITS: f64 = 96.0;

    let r = t.abs() + (t * t - 1.0).sqrt();
    let w = t.hi.signum() / r;
    let log_r = ln_dd(r);
    let terms = ((TAIL_BITS + COEFFICIENT_BITS) * LN_2 / log_r.hi).ceil() as i32;
    let p = Dd::new(p);
    let s = p + 2.0 * n;
    let (mut prev, mut term, mut sum) = (Dd::ZERO, Dd::ONE, Dd::ONE);
    for k in 1..=terms {
        let k = f64::from(k);
        let a = d * (2.0 * (n + 1.0 - k));
        let b = (p + (k - 2.0)) * (2.0 * n + 2.0 - k);
        (prev, term) = (term, ((a * term + b * w * prev) * w).quick_div((s - k) * k));
        sum = sum + term;
    }
    let y = exp_rounded_times((log_r - Dd::LN_2 * 2.0) * n, sum);
    if t.hi < 0.0 {
        neg_if_odd(n as i32, y)
    } else {
        y
    }
}

/// G_n^{(p,q)}(z) at a single point, given the normalization `norm`
fn gengegenbauer_point<N: Into<f64> + Copy, Z>(z: Z, degree: N, p: f64, q: f64, norm: f64) -> Z
where
    Z: sealed::OrthoPolyArg + PolyArg<N, Output = Z>,
{
    const MAX_SHAPE: f64 = 8.0;
    const MIN_R: f64 = 2.0;

    let n = degree.into();
    // Keep t^2 finite. At the clamp G already overflows with the sign of x^n.
    let max_x = f64::MAX.sqrt() / 2.0;
    // Unlike in xsf, expand the monic polynomial directly when the binomial overflows. The bound
    // 2^(2n + MAX_SHAPE - 1) implies n exceeds the term count on overflow.
    if norm.is_infinite()
        && let Some(x) = z.as_f64()
        && n <= MAX_RECURRENCE_DEGREE
        && n.fract() == 0.0
        && p.abs() <= MAX_SHAPE
        && let t = Dd::new(2.0 * x.clamp(-max_x, max_x)) - 1.0
        && t.abs() >= (MIN_R + 1.0 / MIN_R) / 2.0
        && let d = Dd::new(p) + 1.0 - 2.0 * q
        && d.abs() <= MAX_SHAPE
    {
        return Z::from(gengegenbauer_exterior(n, p, d, t));
    }
    // Unlike in xsf, keep both shape residuals for the double-double coefficient retry.
    let shapes = [two_sum(p, -q), two_sum(q, -1.0)];
    // The Jacobi error comparison precedes the rounding of this independent normalization.
    let jacobi = z.shifted_jacobi::<false>(degree, shapes);
    let g = jacobi / norm;
    // The retry below accepts a replacement of a nonfinite `g` only within this factor of its f64
    // run. Where the normalization overflows, G rounds to 0 if it stays below half the smallest
    // subnormal even with a classical nonzero `jacobi` off by that factor (with a margin of 2 for
    // the logarithms).
    let factor = 1.0 + HYP2F1_ETHRESH / f64::EPSILON;
    if norm.is_infinite()
        && jacobi.norm() > 0.0
        && is_classical(shapes[0].0, shapes[1].0)
        && (jacobi.norm() * factor).ln() - crate::binomln(2.0 * n + p - 1.0, n) < MINLOG - LN_2
    {
        return g;
    }
    // Unlike in xsf, divide a real value by an overflowing binomial in log form for fractional n.
    if norm.is_infinite()
        && n.fract() != 0.0
        && n > 0.0
        && n + p > 0.0
        && let Some(y) = jacobi.as_f64().filter(|y| y.is_normal())
        && let s = Dd::new(n) + p
        && let Some(l) = ln_abs_gamma_ratio_dd([Dd::ONE + n, s], [s + n])
    {
        return Z::from(exp_rounded_times(l, Dd::new(y)));
    }
    let settled = g.is_finite() && norm.is_finite();
    let t = if settled { z.as_f64() } else { Some(z.re()) };
    let decided = is_decided(jacobi.norm(), norm.recip().abs());
    // Unlike in xsf, retry a nonfinite quotient or normalization with a scaled recurrence, and
    // try it near the zeros of the normalization, where the Jacobi evaluations can fail.
    let t = t.filter(|_| {
        (!settled || !decided || near_binom_zeros(n, n + p))
            && !vanishing_binom(n, p)
            && n.fract() == 0.0
            && (1.0..=MAX_RECURRENCE_DEGREE).contains(&n)
    });
    let Some(t) = t else { return g };
    // Unlike in xsf, retry off the real axis too, checking both components separately.
    let y = z.into().im;
    // At removable poles p = -j the worst cancellation is of order 1/(p+j)^2 (s = 0), hidden
    // if the f64 terms round alike. For equal shapes k + a = k + b = s/2 cancels both divisors.
    // (s = 0 needs odd j; even j, with simple poles only, is excluded too, conservatively.)
    let eq = shapes[0] == shapes[1];
    let j = -p.round();
    // On the real axis switch as soon as the f64 comparison can lose the requested accuracy.
    let eps = if y == 0.0 { f64::EPSILON } else { EPSILON_SQ };
    // Unlike in xsf, the quotient at a separate scale, or NaN if it stays undecided
    let retry = || {
        let [a, b] = shapes.map(|(hi, lo)| dd(hi, lo));
        let (x, lo) = two_sum(2.0 * t, -1.0);
        jacobi_retry::<true>(n, [a, b], x, lo)
            .map_or(if decided { g } else { g * f64::NAN }, Z::from)
    };
    if !eq && (1.0..n).contains(&j) && HYP2F1_ETHRESH * (p + j).powi(2) <= eps {
        return if y == 0.0 { retry() } else { g };
    }
    let (u, ui, eu) = gengegenbauer_monic::<f64>(n, p, q, t, y, Div::div);
    // Skip the double-double run where every value it can be accepted as rounds to 0. Unlike in
    // xsf, return a signed zero rather than NaN.
    if y == 0.0
        && norm.is_infinite()
        && jacobi.norm() > 0.0
        && u != 0.0
        && ldexp_f64(u * factor, eu) == 0.0
    {
        return if g.is_nan() {
            Z::from_parts(ldexp_f64(u, eu), 0.0)
        } else {
            g
        };
    }
    let (v, vi, ev) = gengegenbauer_monic(n, p, q, t, y, Dd::quick_div);
    if y != 0.0 {
        // For equal shapes one component vanishes by parity at Re z = 1/2 (DLMF Table 18.6.1).
        let sym = t == 0.5 && eq;
        let agrees = |a, b| agrees_with_dd(ldexp_f64(a, eu - ev), b) || sym && a == 0.0 && b == 0.0;
        if !(agrees(u, v.hi) && agrees(ui, vi.hi)) {
            return g;
        }
        let (m, e) = frexp_f64(y);
        return Z::from_parts(v.ldexp_rounded(ev), (vi * m).ldexp_rounded(ev + e));
    }
    // The error of `v` is about `EPSILON |u - v|`, as in `eval_jacobi_l_real`. To replace a
    // finite `g`, it must stay below `EPSILON |v|`.
    let tolerance = if settled {
        f64::EPSILON
    } else {
        HYP2F1_ETHRESH
    };
    let u = ldexp_f64(u, eu - ev);
    if (u - v.hi).abs() * f64::EPSILON < tolerance * u.abs().min(v.hi.abs()) {
        Z::from_parts(v.ldexp_rounded(ev), 0.0)
    } else {
        retry()
    }
}

/// G_n^{(p,q)}(t + iy) for an integer `n >= 1` by the monic form of the Jacobi recurrence
/// (DLMF 18.9.2), in `T`, as `(Re G, Im G / y, e)` with both components scaled by `2^-e`.
/// The second component is unused when `y == 0`.
fn gengegenbauer_monic<T: Real>(
    n: f64,
    p: f64,
    q: f64,
    t: f64,
    y: f64,
    div: impl Fn(T, T) -> T,
) -> (T, T, i32) {
    let [one, two, p, q, t] = [1.0, 2.0, p, q, t].map(T::from_f64);
    let (a, b) = (p - q, q - one);
    let (mut prev, mut next, mut exponent) = (one, t - q / (p + one), 0);
    // As in jacobi_coefficient, factor out y from the imaginary part, even for subnormal y.
    let (complex, y) = (y != 0.0, T::from_f64(y));
    let (mut prev_im, mut im) = (T::from_f64(0.0), one);
    for i in 1..n as u32 {
        let k = T::from_f64(f64::from(i));
        let s = k + k + a + b;
        let center = (one + div(b - a, s) * div(a + b, s + two)) * T::from_f64(0.5);
        // (the last ratio is 1 at k = 1, also as a + b -> -1)
        let last = if i == 1 { one } else { div(k + a + b, s - one) };
        let c = div(k, s) * div(k + a, s + one) * div(k + b, s) * last;
        let x = t - center;
        (prev, next) = (next, x * next - c * prev);
        if complex {
            next = next - y * (y * im);
            (prev_im, im) = (im, x * im + prev - c * prev_im);
        }
        // (the values can pass far below the result, and the low words of `Dd` need normal ones)
        let (re, im_abs) = (next.to_f64(), im.abs().to_f64());
        let e = frexp_f64(if complex { re.abs().max(im_abs) } else { re }).1;
        let scale = T::from_f64(ldexp_f64(1.0, -e));
        (prev, next, exponent) = (prev * scale, next * scale, exponent + e);
        if complex {
            (prev_im, im) = (prev_im * scale, im * scale);
        }
    }
    (next, im, exponent)
}

/// Shifted Legendre polynomial $P_n^*(z)$
///
/// For `i32` degrees, accepts `[f64; L]` arrays and `&[f64]` slices, returning `[f64; L]` and
/// `Vec<f64>`, respectively, in input order.
///
/// Corresponds to [`scipy.special.eval_sh_legendre`][docs], and `xsf::eval_sh_legendre`.
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.eval_sh_legendre.html
///
/// # Definition
///
/// $$
/// P_n^*(z) = P_n(2z - 1)
/// $$
///
/// where $P_n$ is the Legendre polynomial ([`eval_legendre`]) [^DLMF].
///
/// - Returns `NaN` for `f64` $z < 0$ and noninteger $n$.
///
/// # See also
/// - [`eval_legendre`]: Legendre polynomial $P_n$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.7.E10>.
#[inline]
pub fn eval_sh_legendre<N, Z: PolyArg<N>>(n: N, z: Z) -> Z::Output {
    z.eval_sh_legendre(n)
}

/// Radial Zernike polynomial $R_n^m(\rho)$
///
/// # Definition
///
/// For integers $n \ge \abs m$ with $n - \abs m$ even [^DLMF],
///
/// $$
/// R_n^m(\rho) = \rho^{\abs m} P_k^{*(0,\abs m)}(\rho^2)
///   = \rho^{\abs m} P_k^{(0,\abs m)}(2\rho^2 - 1), \quad k = \frac{n - \abs m}{2}
/// $$
///
/// where $P_k^{*(\alpha,\beta)}$ is the shifted Jacobi polynomial ([`eval_sh_jacobi`]).
///
/// - Returns $0$ if $n < \abs m$ or $n - \abs m$ is odd, unless `rho` is `NaN`.
///
/// # See also
/// - [`eval_sh_jacobi`]: Shifted Jacobi polynomial $P_n^{*(\alpha,\beta)}$
/// - [`eval_jacobi`]: Jacobi polynomial $P_n^{(\alpha,\beta)}$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.37.E1> (disk
///   polynomial at $\alpha = 0$).
#[must_use]
pub fn eval_zernike_radial(n: i32, m: i32, rho: f64) -> f64 {
    let m = m.unsigned_abs();
    if rho.is_nan() {
        rho
    } else if n < 0 || m > n as u32 || !(n as u32 - m).is_multiple_of(2) {
        0.0
    } else {
        let k = (n as u32 - m) / 2;
        let mut sign = if m.is_multiple_of(2) {
            1.0
        } else {
            1.0_f64.copysign(rho)
        };
        let (radius, m) = (rho.abs(), f64::from(m));
        let seed = radius.powf(m);
        if k == 0 || radius == 1.0 {
            sign * seed
        } else if radius == 0.0 {
            sign * neg_one_pow(k) * seed
        } else if seed.is_infinite() || radius.is_infinite() {
            sign * f64::INFINITY
        } else {
            // Recover the seed's significand before it rounds to a subnormal or zero.
            let (mut p, mut exponent) = if seed < f64::MIN_POSITIVE {
                let log_seed = m * radius.log2();
                let exponent = log_seed.floor();
                ((log_seed - exponent).exp2(), exponent as i64)
            } else {
                (seed, 0)
            };

            // Choose the closer Jacobi endpoint (DLMF 18.6.1) and form x - 1 directly.
            let (a, b, delta) = if radius < FRAC_1_SQRT_2 {
                sign *= neg_one_pow(k);
                (m, 0.0, -2.0 * radius * radius)
            } else {
                (0.0, m, 2.0 * (radius - 1.0) * (radius + 1.0))
            };

            // DLMF 18.9.1 on weighted values, with d_j = p_j - (1 + a/j) p_{j-1}.
            let mut d = (1.0 + m * 0.5) * delta * p;
            p = (a + 1.0) * p + d;
            for j in 1..k {
                const SHIFT: i32 = 512;
                if exponent < 0 && p.abs().max(d.abs()) > const { pow2(SHIFT) } {
                    p *= const { pow2(-SHIFT) };
                    d *= const { pow2(-SHIFT) };
                    exponent += i64::from(SHIFT);
                }
                let j = f64::from(j);
                let s = 2.0 * j + m;
                let factor = (s + 2.0) / ((j + 1.0) * (j + m + 1.0));
                let a1 = 0.5 * (s + 1.0) * factor;
                let c = j * (j + b) / s * factor;
                d = (a1 * delta) * p + c * d;
                p = ((j + a + 1.0) / (j + 1.0)) * p + d;
            }
            sign * ldexp_f64(p, exponent.clamp(i32::MIN.into(), i32::MAX.into()) as i32)
        }
    }
}

///////////////////////////////
// Gegenbauer (Ultraspherical)
//

/// The degree that bounds the cost of the real path for complex z in `gegenbauer`, which can grow
/// linearly in the degree where that of the complex 2F1 doesn't
const GEGENBAUER_REAL_AXIS_MAX_DEGREE: f64 = 64.0;

/// The degree that bounds the linear cost of the double-double recurrence for α < -1/2
const GEGENBAUER_SHORT_DEGREE: f64 = 64.0;

/// Corresponds to `xsf::detail::eval_gegenbauer`
#[inline]
fn gegenbauer<Z: sealed::OrthoPolyArg>(n: f64, alpha: f64, z: Z) -> Z {
    // Unlike in xsf, scale the Jacobi connection by (2α)_n / (α + 1/2)_n (DLMF 18.7.1).
    let two_a = Dd::new(2.0 * alpha);
    let c = Dd::new(alpha) + 0.5;
    // Unlike in xsf, use the same complex left connection with the Gegenbauer normalization.
    if let Some(y) = jacobi_complex_left(n, alpha - 0.5, (z + 1.0) * 0.5, c, two_a) {
        return y;
    }
    let jacobi_scale = || ln_abs_gamma_ratio_dd([two_a + n, c], [two_a, c + n]);
    if let Some(x) = z.as_f64()
        && let shape = Dd::new(alpha) - 0.5
        && let Some(y) = jacobi_large_left(n, shape, shape, x.midpoint(1.0))
        && let Some(l) = jacobi_scale()
    {
        return Z::from(exp_rounded_times(l, y * alpha.signum()));
    }
    // Unlike in xsf, continue the corresponding Jacobi function near the real axis (DLMF 18.7.1).
    let shape = alpha - 0.5;
    if let Some(y) = jacobi_near_axis(z, n, shape, shape)
        && let Some(l) = jacobi_scale()
        && let value = y * exp_rounded(l)
        && value.norm().is_normal()
    {
        return value;
    }
    // If n is an integer, use more stable `eval_gegenbauer_l`
    if let Some(x) = z.as_f64()
        && (0.0..1e10).contains(&n)
        && n.fract() == 0.0
    {
        return Z::from(eval_gegenbauer_l::<true>(n as i64, alpha, x));
    }
    // Unlike in xsf, recur directly on C_n for complex arguments to avoid rounding the binomial.
    // Below α = -1/2, the recurrence cancels near integer α.
    if (1.0..=MAX_RECURRENCE_DEGREE).contains(&n)
        && n.fract() == 0.0
        && alpha >= -0.5
        && alpha.is_finite()
    {
        // Near the origin the normalized 2F1 can underflow for odd n.
        if z.re().abs() < ORIGIN_RADIUS && z.norm() < ORIGIN_RADIUS {
            return gegenbauer_three_term(n as i64, alpha, z);
        }
        if alpha > -0.5
            && alpha.is_normal()
            && z.as_real().is_none()
            && !gegenbauer_near_endpoint(n, alpha, z)
        {
            let [y] = gegenbauer_compensated(n as i64, alpha, [z]);
            if y.is_finite() {
                return y;
            }
        }
    }
    // Unlike in xsf, near the origin for alpha < -1/2, where the 2F1 below can cancel to the small
    // values near the zero of odd degrees, sum the even and odd solutions in x^2 of the Gegenbauer
    // equation, from C_n(0) = cos(πn/2) (α)_{n/2} / (n/2)! (DLMF 15.4.28) and
    // C'_n(0) = 2α C_{n-1}^(α+1)(0) (DLMF 18.9.19), if their first terms are below 1/2.
    if let Some(x) = z.as_real()
        && alpha < -0.5
        && x.abs() < ORIGIN_RADIUS
        && (n.abs() + 1.0) * (n.abs() + 1.0 - 2.0 * alpha) * x * x < 1.0
    {
        let (h, x2) = (0.5 * n, x * x);
        let p @ [p0, q0, p1, q1] =
            [(alpha, h), (1.0, h), (alpha + 1.0, h - 0.5), (1.0, h - 0.5)].map(|(a, m)| poch(a, m));
        let y = crate::cospi(h) * p0 / q0 * crate::hyp2f1(-h, h + alpha, 0.5, x2)
            + 2.0 * alpha * x * sinpi(h) * p1 / q1
                * crate::hyp2f1(0.5 - h, h + alpha + 0.5, 1.5, x2);
        // (not if a Pochhammer symbol isn't normal, as an underflow can lose all digits)
        if p.into_iter().chain([y]).all(f64::is_normal) {
            return Z::from(y);
        }
    }
    // Unlike in xsf, use the real path, if finite, for complex z in (-1, 1) and alpha < -1/2, where
    // the complex 2F1 with c = alpha + 1/2 < 0 can lose all digits. Not if the real 2F1 is a
    // polynomial only up to `HYP2F1_EPS`, as it doesn't reject that result when inaccurate.
    // Integer degrees, where the cost of the complex 2F1 can also grow linearly, go up to
    // `MAX_RECURRENCE_DEGREE`.
    if alpha < -0.5
        && z.as_f64().is_none()
        && let Some(x) = z.as_real()
        && x.abs() < 1.0
        && (n.abs() <= GEGENBAUER_REAL_AXIS_MAX_DEGREE
            || n.fract() == 0.0 && (0.0..=MAX_RECURRENCE_DEGREE).contains(&n))
        && !near_poly(-n, n + 2.0 * alpha, alpha + 0.5)
        && let y = gegenbauer(n, alpha, x)
        && y.is_finite()
    {
        return Z::from(y);
    }
    // Unlike in xsf, recur in the degree for complex z and alpha < -1/2, where c = alpha + 1/2 < 0
    // can make the 2F1 cancel even after trying the Jacobi recurrence of `hyp2f1_sh`.
    let steps = gegenbauer_recurrence_steps(n, alpha, z);
    let y = gegenbauer_from_hyp2f1(n, alpha, z, steps.is_some());
    gegenbauer_degree_recurrence(n, alpha, z, steps, &y).unwrap_or(y)
}

/// The steps of `gegenbauer_degree_recurrence` from its first `k0` with `k0 + 2 alpha > 1`, if the
/// 2F1 cancels
fn gegenbauer_recurrence_steps<Z: sealed::OrthoPolyArg>(n: f64, alpha: f64, z: Z) -> Option<f64> {
    let alpha2 = 2.0 * alpha;
    let steps = (n + alpha2 - 1.0).ceil() - 1.0;
    let eligible = z.as_f64().is_none()
        && alpha < -0.5
        && alpha2 != alpha2.floor()
        && n <= MAX_RECURRENCE_DEGREE
        && steps >= 3.0;
    let ln_tol = (HYP2F1_ETHRESH / f64::EPSILON).ln();
    (eligible && series_loss(z, n).min(series_loss(-z, n)) > ln_tol).then_some(steps)
}

/// `C_n^(alpha)(z)` for complex `z` by the degree recurrence (DLMF 18.9.1) in two regions:
/// - For integer `n >= 1` and noninteger `alpha <= 1 - n`, start at zero off the imaginary axis
///   when the argument sensitivity is small.
/// - For `alpha < -1/2` and noninteger `2 alpha`, start at the first `k0` on the `n - j` ladder
///   with `k0 + 2 alpha > 1`, `steps` below `n`, when the 2F1 cancels and the recurrence is well
///   conditioned.
fn gegenbauer_degree_recurrence<Z: sealed::OrthoPolyArg>(
    n: f64,
    alpha: f64,
    z: Z,
    steps: Option<f64>,
    series: &Z,
) -> Option<Z> {
    // Unlike in xsf, before k + alpha changes sign the zeros are imaginary (DLMF 18.9.1
    // at i x). Each linear factor amplifies relative errors by at most |z| / |Re z|.
    let low = alpha <= 1.0 - n && alpha.fract() < 0.0 && z.as_real().is_none();
    let stable = low && n * (f64::EPSILON / HYP2F1_ETHRESH) * z.into().l1_norm() < z.re().abs();
    if stable && int_degree(n, 0.0, 0.0).is_some() {
        let p = gegenbauer_three_term(n as i64, alpha, z);
        let close = (p - *series).norm() <= HYP2F1_ETHRESH * p.norm();
        return (p.is_finite() && !close).then_some(p);
    }
    let (steps, alpha2) = (steps?, 2.0 * alpha);
    let k1 = n - (steps - 1.0);
    let [g0, g1, g2] =
        [n - steps, k1, n - (steps - 2.0)].map(|k| gegenbauer_from_hyp2f1(k, alpha, z, true));
    let z2 = z * 2.0;
    let pqr = |k: f64| (z2 * (k + alpha), k + alpha2 - 1.0, k + 1.0);
    let (p1, q1, r1) = pqr(k1);
    let (pg1, qg0) = (p1 * g1, g0 * q1);
    let denom = pg1.norm() + qg0.norm();
    let residual = 2.0 * ((pg1 - qg0) / r1 - g2).norm() * r1;
    let seed_error = residual / denom;
    // Replay in fixed point if the seeds fail the residual check or the recurrence amplifies their
    // errors beyond tolerance. If that fails and half the significand is lost, sum the 2F1 of `n`.
    let replay = |lost: bool| {
        gegenbauer_replay(n, alpha2, z.into(), steps as u32)
            .map(|p| Z::from_parts(p.re, p.im))
            .or_else(|| lost.then(|| gegenbauer_fixed(n, alpha, z)).flatten())
    };
    if !(denom.is_finite() && seed_error <= 2.0 * SQRT_EPSILON) {
        return replay(true);
    }
    let (one, zero) = (Z::one(), Z::ZERO);
    // the solution from (g0, g1), and those with starting values (1, 0) and (0, 1)
    let start = [(g0, g1), (one, zero), (zero, one)];
    // `n - j` is exact for integer `0 <= j <= n`
    let [(_, y), (_, y10), (_, y01)] = (1..steps as u32).rev().fold(start, |sols, j| {
        let (p, q, r) = pqr(n - f64::from(j));
        sols.map(|(c0, c1)| (c1, (p * c1 - c0 * q) / r))
    });
    // the residual weighs g1 by p1 = O(z), so for odd k1, where C_k1 vanishes at the origin, it
    // estimates the error of g1 only as |residual / p1|, with the residual at least its rounding
    let g1_error = if k1 % 2.0 == 1.0 {
        (residual + f64::EPSILON * denom) / p1.norm() * y01.norm()
    } else {
        0.0
    };
    let growth = (y10 * g0).norm() + (y01 * g1).norm();
    let c = alpha + 0.5;
    // relative seed error (residual plus 2F1 pole cancellation near integer c = alpha + 1/2) and
    // ~8 roundings per step, amplified as the seeds
    let pole_error = f64::EPSILON / integer_distance(c);
    let error = (seed_error + pole_error + 8.0 * steps * f64::EPSILON) * growth + g1_error;
    let (gap, size) = ((y - *series).norm(), y.norm());
    // The residual misses an error that the seeds share. That shows if the series agrees to half
    // the significand, but not within the estimate.
    let hidden = gap > 2.0 * error && gap <= SQRT_EPSILON * size;
    let lost = hidden || error > SQRT_EPSILON * size;
    if (lost || error > HYP2F1_ETHRESH * size)
        && let Some(p) = replay(lost)
    {
        return Some(p);
    }
    (y.is_finite() && error < 0.5 * size && !(gap <= 2.0 * error)).then_some(y)
}

/// `C_n^(alpha)(z)` for noninteger `n` as the product of its Gamma ratio in double-double and 2F1
/// in fixed point, if both are accurate
fn gegenbauer_fixed<Z: sealed::OrthoPolyArg>(n: f64, alpha: f64, z: Z) -> Option<Z> {
    let (n, a, w) = (Dd::new(n), Dd::new(alpha), z * -0.5 + 0.5);
    let b = n + 2.0 * alpha;
    let (ratio, error) = scaled_gamma_ratio_dd([b], [n + 1.0, (2.0 * alpha).into()])?.to_f64();
    // Integer degrees keep their polynomial paths.
    (!n.is_integer() && ratio.is_normal() && error <= HYP2F1_ETHRESH).then_some(())?;
    let y = hyp2f1_fixed_c64([-n, b, a + 0.5], w.into())? * ratio;
    y.norm().is_normal().then(|| Z::from_parts(y.re, y.im))
}

/// Replay for G_k = C_k(z) / C_k(1) so the Gamma ratio only enters after cancellation. With a = 2α,
/// (k + a) G_{k+1} = (2k + a) z G_k - k G_{k-1} (DLMF 18.9.1).
fn gegenbauer_replay(n: f64, a: f64, z: num_complex::Complex64, steps: u32) -> Option<C64> {
    if n.fract() == 0.0 {
        return None;
    }
    let log = ln_abs_gamma_ratio_dd([Dd::new(n) + a], [Dd::new(n) + 1.0, Dd::new(a)])?;
    let d = log.exp().mul_pwr2(crate::gammasgn(a));
    if !d.hi.is_normal() {
        return None;
    }
    jacobi_replay(n, a, 0.5 * (a + 1.0), z.into(), steps, d)
}

/// Replay d G_n with the seeds of `jacobi_complex_seeds` and the normalized Jacobi recurrence in
/// first differences (subtract G_k from both sides of `jacobi_pqr`). For positive beta the result
/// lacks the Euler factor (1 - w)^(-beta).
fn jacobi_replay(n: f64, a: f64, c: f64, z: C64, steps: u32, d: Dd) -> Option<C64> {
    let (x, y, e) = fixed::pair(z.re, z.im);
    let z = Complex::new(x, y);
    let unit = BigInt::ONE << e;
    let w = -&z + &unit;
    // The seed series needs |w| = |1 - z|/2 < 1 for its tail to contract geometrically.
    if w.norm_sqr() >= BigInt::ONE << (2 * (e + 1)) {
        return None;
    }
    let (hi, lo, scale) = fixed::pair(d.hi, d.lo);
    let d = hi + lo;
    let (v, a, i) = fixed::pair(n - f64::from(steps), a);
    let (c, _, h) = fixed::pair(c, 0.0);
    let shift = i.max(h);
    let (v, a, c) = (v << (shift - i), a << (shift - i), c << (shift - h));
    // Euler (DLMF 15.8.1) makes beta nonpositive so the tail contracts past v. The caller restores
    // (1 - w)^(-beta) for positive beta.
    let beta = (&a - &c).max(BigInt::ZERO);
    let (v, a) = (v + &beta, a - beta * 2_u32);
    let one = BigInt::ONE << shift;
    let b = &v + &a;
    let mut previous = None;
    // Double from two words to the width of the binary64 exponent range.
    let mut widths = [128_i32, 256, 512, 1024, 2048].into_iter();
    let mut retry = None;
    'precision: while let Some(bits) = retry.as_mut().map_or_else(|| widths.next(), Iterator::next)
    {
        // G_v and w dG_v/dw as in jacobi_complex_seeds, w = (1 - z)/2.
        let mut term = Complex::from(BigInt::ONE << bits);
        let (mut p, mut moment) = (term.clone(), Complex::zero());
        for j in 1_u32.. {
            if j > MAX_RECURRENCE_DEGREE as u32 {
                if retry.is_some() || previous.is_none() {
                    return None;
                }
                // Unlike in xsf, if doubling exhausts the seed series budget, drop bits until both
                // components of the last term vanish, then check 53 bits lower.
                let used = i32::try_from(term.re.bits().max(term.im.bits())).ok()?;
                let high = bits - used - 1;
                let low = high - f64::MANTISSA_DIGITS.cast_signed();
                if low <= bits / 2 {
                    return None;
                }
                retry = Some([low, high].into_iter());
                previous = None;
                continue 'precision;
            }
            let k = &one * (j - 1);
            let num = (&k - &v) * (&k + &b);
            let den = ((&k + &c) * j) << (shift + e + 1);
            term = term * &w * num / den;
            if term.is_zero() {
                if k < v {
                    continue 'precision;
                }
                break;
            }
            p += &term;
            moment += &term * BigInt::from(j);
        }
        let diff = (&z + &unit) * moment * &one - &w * &p * &b;
        let mut q = &p + diff * (&b + &v + &one) / ((&b * (&v + &c)) << (e + 1));
        for j in 1..steps {
            let k = &v + &one * j;
            let l = &k + &a;
            let t = &k + &l;
            let diff = (&q - p) * ((&k * (&l - &c)) << (e + 1)) - &w * &q * (&t * (&t - &one));
            let next = &q + diff * (&t + &one) / ((l * (&k + &c) * (&t - &one)) << (e + 1));
            (p, q) = (q, next);
        }
        let value = |x: BigInt| fixed::to_f64(&(x * &d), bits + scale);
        let y = c64(value(q.re)?, value(q.im)?);
        if previous == Some(y) && y.norm().is_normal() {
            // Both shorter sums can round away a tiny imaginary part before the Euler factor.
            return (retry.is_none() || z.im.is_zero() || y.im != 0.0).then_some(y);
        }
        previous = Some(y);
    }
    None
}

/// `gegenbauer` without the `eval_gegenbauer_l` dispatch for integer degrees and real x, for a
/// recurrence `seed` or a result
fn gegenbauer_from_hyp2f1<Z: sealed::OrthoPolyArg>(n: f64, alpha: f64, z: Z, seed: bool) -> Z {
    // Unlike in xsf, skip the 2F1 for noninteger n and integers alpha <= 0, where the reciprocal of
    // Gamma(2 alpha) is zero (DLMF 18.5.9), also on the cut, which gives NaN otherwise.
    let finite = n.is_finite() && alpha.is_finite() && z.is_finite();
    if finite && n.fract() != 0.0 && is_nonpos_int(alpha) {
        return Z::ZERO;
    }
    if z.on_cut(n, -1.0) {
        return Z::from(f64::NAN);
    }
    // Unlike in xsf, complex x with n = α = 0 gives 0, like `eval_gegenbauer_l`, instead
    // of the NaN of the Gamma ratio below (inf / inf).
    if n == 0.0 && alpha == 0.0 && !z.is_nan() {
        return Z::ZERO;
    }

    // Unlike in xsf, at α = -h for integers h >= 1 and n, recur to the lower degree of
    // C_n = C_{2h-n} (0 for n < 0 or n > 2h, DLMF 18.12.4), as the prefactor has poles there.
    if alpha < 0.0 && alpha.fract() == 0.0 && n.fract() == 0.0 && !z.is_nan() {
        return gegenbauer_three_term(n.min(-2.0 * alpha - n) as i64, alpha, z);
    }

    // Unlike in xsf, take the limit at c = α + 1/2 = 1 - h for integers h >= 1, where the 2F1 has
    // poles. With w = (1 - z) / 2, the regularized 2F1 (DLMF 15.2.2) contributes F_n = binom(2h, h)
    // w^h 2F1(h - n, n - h + 1; h + 1; w), which is C_n unless n is an integer in [0, 2h), where it
    // is C_n + C_{2h-1-n}. The recurrences give C_k for integers 1 <= k < 2h, where they divide by
    // k + 2α != 0.
    if alpha.fract() == -0.5 && !z.is_nan() {
        let h = 0.5 - alpha;
        let int_n = n.fract() == 0.0;
        // Unlike in xsf, use C_n(z) = (-1)^n C_n(-z) (DLMF Table 18.6.1) for Re z < 0, where the
        // 2F1 in w loses accuracy
        if int_n && n >= 0.0 && z.re() < 0.0 {
            return crate::utils::neg_if_odd(n, gegenbauer_from_hyp2f1(n, alpha, -z, seed));
        }
        let origin = z.norm() < ORIGIN_RADIUS;
        let low = |k: i64| match k {
            ..0 => Z::ZERO,
            0 => Z::one(),
            // Unlike in xsf, bound the cost, keeping the zeros of odd degrees at the origin
            // (DLMF Table 18.6.1).
            _ if k % 2 == 1 && z.norm() == 0.0 => Z::ZERO,
            _ if k as f64 > MAX_RECURRENCE_DEGREE => Z::ZERO * f64::NAN,
            _ => {
                let p = if origin {
                    gegenbauer_hyp2f1_origin(k as i32, alpha, z)
                } else {
                    gegenbauer_hyp2f1_l(k, alpha, z)
                };
                p * crate::binom(k as f64 + 2.0 * alpha - 1.0, k as f64)
            },
        };
        if int_n && (n < h || (n < 2.0 * h && origin)) {
            return low(n as i64);
        }
        // For n >= 2h, Euler's form (DLMF 15.8.1) terminates for integer n and can reduce
        // cancellation for noninteger n when Re z < 0. Keep the original form when Cephes tries
        // `hyp2f1_recur` first or when the estimated relative error in (1 - w)^(-h) from rounding w
        // exceeds HYP2F1_ETHRESH (DLMF 15.4.23). The transformed 2F1 can also overflow.
        let euler = n >= 2.0 * h
            && (int_n
                || 0.5 * (z + 1.0).norm() >= h * (f64::EPSILON / HYP2F1_ETHRESH)
                    && (z.as_f64().is_none() || n - h + 1.0 < HYP2F1_RECUR_MIN));
        let (u, g) = if euler
            && let g = z.hyp2f1_sh(n - 2.0 * h, n + 1.0, h + 1.0, 2.0 * h + 1.0, true)
            && (int_n || g.is_finite())
        {
            ((Z::one() - z) * (z + 1.0), g)
        } else {
            let g = z.hyp2f1_sh(n - h, n - h + 1.0, h + 1.0, 1.0, false);
            ((Z::one() - z) * 2.0, g)
        };
        // Use binom(2h, h) = binom(h - 1/2, h) 4^h (DLMF 5.5.5). Split u^h into two factors to
        // avoid underflow when g is large.
        let half = num_traits::pow(u, h as usize / 2) * crate::binom(h - 0.5, h);
        let f = g * half * num_traits::pow(u, h as usize - h as usize / 2);
        let reflected = (2.0 * h - 1.0 - n) as i64;
        return if int_n { f - low(reflected) } else { f };
    }

    let alpha2 = 2.0 * alpha;
    let b = n + alpha2;
    let c = alpha + 0.5;
    let shape = two_sum(alpha, -0.5);
    let shapes = [shape, shape, (alpha2, 0.0)];
    let (g, normalized) = z.hyp2f1_sh_shapes(n, b, c, alpha2, true, shapes, 0.0, seed);
    let g = overflowed_hyp2f1(g, [n, b, c], z);
    // Unlike in xsf, a recurrence in the unrounded shapes includes the binomial.
    if normalized {
        return g;
    }

    // Gamma(n + 2 alpha) / Gamma(n + 1) / Gamma(2 alpha) = 1 / (n B(2 alpha, n))
    // (DLMF 5.12.1), avoiding overflow of the Gamma factors. At the poles of Gamma(2 alpha)
    // (2 alpha = 0, -1, ...) the Gamma form is kept.
    let d = if n >= 1.0 && (alpha2 > 0.0 || alpha2 != alpha2.floor())
        // Unlike in xsf, retain the Gamma form when n + 2 α < 1, where beta loses accuracy.
        && b >= 1.0
    {
        gegenbauer_binom(n, alpha2)
    } else {
        let gamma_alpha2 = gamma(alpha2);
        let d = gamma(b) / gamma(1.0 + n) / gamma_alpha2;
        // Unlike in xsf, fall back to the equivalent binomial if a Gamma function overflows, or if
        // Gamma(2 α), the least of them for integer n >= 0, underflows.
        let d = if !d.is_finite()
            || (1.0 + n).max(alpha2) >= MAXGAM
            || (n >= 0.0 && n.fract() == 0.0 && gamma_alpha2.abs() < f64::MIN_POSITIVE)
        {
            xsf_binom(b - 1.0, n)
        } else {
            d
        };
        // Unlike in xsf, scale the Gamma functions if that fails, as it can near the poles of
        // Gamma(n + 2 α). Rounding n + 2 α can spoil the 2F1 there, so sum that in fixed point.
        if !d.is_finite() {
            return gegenbauer_fixed(n, alpha, z).unwrap_or(g * d);
        }
        // Unlike in xsf, also scale them if d is from a subnormal Gamma(2 α). Shift 2 α and b by
        // the least m with |Γ(2 α + m)| >= π / Γ(1 - 2 α - m) >= π / Γ(MAXGAM - 1) (DLMF 5.5.1,
        // 5.5.3), and correct the rounding of b to first order where the second order rounds away.
        let rounding = two_sum(n, alpha2).1;
        if n.fract() == 0.0 || 1.0 + n >= MAXGAM || !gamma_alpha2.is_subnormal() {
            d
        } else if n >= f64::MIN_POSITIVE && rounding.abs() <= SQRT_EPSILON * integer_distance(b) {
            let m = (2.0 - MAXGAM - alpha2).ceil();
            let shifted = poch(alpha2, m) * gamma(b + m) / (n * gamma(n)) / gamma(alpha2 + m);
            shifted / poch(b, m) * (1.0 + rounding * psi(b))
        } else {
            let n = Dd::new(n);
            scaled_gamma_ratio_dd([n + alpha2], [n + 1.0, alpha2.into()])
                .map_or(d, |ratio| ratio.to_f64().0)
        }
    };

    // Unlike in xsf, scale a finite 2F1 by 2 alpha first for subnormal prefactors.
    if n > 0.0 && alpha2 != 0.0 && alpha < 0.25 && d.abs() < f64::MIN_POSITIVE {
        let inv_beta = 1.0 / (b * crate::beta(alpha2 + 1.0, n));
        let y = g * alpha2 * (inv_beta / n);
        if inv_beta.is_normal() && y.is_finite() {
            return y;
        }
    }
    // Unlike in xsf, scale both real factors separately if one is nonfinite.
    if n.fract() != 0.0
        && !(g.is_finite() && d.is_finite())
        && let Some(x) = z.as_f64()
        && let [a, b] = [Dd::new(alpha2) - 1.0, Dd::new(alpha) - 0.5]
        && let Some(y) = jacobi_scaled_product(g.re(), [n.into(), a, b, b + 1.0], x, 0.0)
    {
        return Z::from(y);
    }
    g * d
}

/// `C_n^(alpha)(z)` at a separate scale: for integer degrees by the recurrence of
/// `jacobi_scaled_parts`, else for real `z > -1` by DLMF 18.5.9
#[cold]
fn gegenbauer_rescaled<Z: sealed::OrthoPolyArg>(n: f64, alpha: f64, z: Z) -> Option<Z> {
    (alpha.is_finite() && z.is_finite()).then_some(())?;
    let a = Dd::new(alpha);
    if n.fract() == 0.0 {
        // (above its limit, the 2F1 takes up to seconds)
        int_degree(n, 0.0, 0.0).and_then(|_| gegenbauer_scaled_recurrence(n, a, z))
    } else {
        gegenbauer_scaled_2f1(n, a, z.as_real()?).map(Z::from)
    }
}

/// `C_n^(a)(z) = 4^n (a)_n / n! P_n^(a-1/2, a-1/2)(z) / binom(2n + 2a - 1, n)` (DLMF 18.7.1 and
/// 18.5.7) for an integer `n >= 1`, unless that binomial vanishes
fn gegenbauer_scaled_recurrence<Z: sealed::OrthoPolyArg>(n: f64, a: Dd, z: Z) -> Option<Z> {
    (!vanishing_binom(n, 2.0 * a.hi)).then_some(())?;
    let (z, shape) = (z.into(), a - 0.5);
    let parts = jacobi_scaled_parts::<true>(n, shape, shape, [z.re, 0.0, z.im])?;
    let (m, k) = rising_ratio(a, n as u32);
    let [re, im] = parts.map(|(v, e)| (v * m).ldexp_rounded(e + k + 2 * n as i32));
    Some(Z::from_parts(re, im))
}

/// `(m, e)` with `m 2^e = (a)_n / n!`, also for a huge `a` or `a <= 0`, where the Gamma functions
/// of `scaled_binom` lose digits or have poles
fn rising_ratio(a: Dd, n: u32) -> (Dd, i32) {
    (0..n).map(f64::from).fold((Dd::ONE, 0), |(m, e), k| {
        let (m, shift) = (m * (a + k) / (k + 1.0)).frexp();
        (m, e + shift)
    })
}

/// `C_n^(a)(x)` for `x > -1` by DLMF 18.5.9, with the 2F1 and the Gamma functions at a separate
/// scale
fn gegenbauer_scaled_2f1(n: f64, a: Dd, x: f64) -> Option<f64> {
    // (w = (1 - x) / 2 < 1, as `jacobi_hyp2f1_scaled` requires)
    (x > -1.0).then_some(())?;
    let two_a = a.mul_pwr2(2.0);
    let f = || jacobi_hyp2f1_scaled(n.into(), a - 0.5, a + 0.5, (Dd::ONE - x) * 0.5);
    accurate_value(mul_gamma_ratio([two_a + n], [Dd::ONE + n, two_a], f)).map(|y| y.0)
}

/// `binom(n + 2 alpha - 1, n) = 1 / (n B(2 alpha, n))` (DLMF 5.12.1) for `n >= 1`
fn gegenbauer_binom(n: f64, alpha2: f64) -> f64 {
    let beta = crate::beta(alpha2, n);
    // Unlike in xsf, the binomial can retain its digits where it is subnormal and beta overflows,
    // or where it nearly overflows and beta is subnormal.
    if beta.is_infinite() || beta.is_subnormal() {
        xsf_binom(n + alpha2 - 1.0, n)
    } else {
        1.0 / n / beta
    }
}

#[inline]
fn gegenbauer_batch<B: PointBuffer>(n: i32, alpha: f64, points: &mut B) {
    let scalar = |x: f64| x.eval_gegenbauer(n, alpha);
    let degree = f64::from(n);
    let block = |x: [f64; POINT_BLOCK_LEN]| {
        // Unlike in xsf, keep the scalar endpoint binomial for both signs.
        let eligible = x.iter().all(|&x| {
            x.abs() <= RECURRENCE_LIMIT
                && !is_jacobi_endpoint(x)
                && !near_origin(n.into(), x.abs())
                && !gegenbauer_near_endpoint(degree, alpha, x)
        });
        eligible.then(|| {
            let p = gegenbauer_compensated(n.into(), alpha, x.map(f64::abs));
            array::from_fn(|i| {
                if p[i].is_nan() {
                    scalar(x[i])
                } else if x[i] < 0.0 {
                    neg_if_odd(n, p[i])
                } else {
                    p[i]
                }
            })
        })
    };
    if n < 2 || !alpha.is_normal() || gegenbauer_rounds_to_pole(degree, alpha) || alpha < -0.5 {
        map_points(points.as_mut(), scalar);
    } else {
        eval_point_blocks(points.as_mut(), block, scalar);
    }
}

/// Corresponds to `xsf::detail::eval_gegenbauer_l`
///
/// Integer-degree `C_n^(α)(x)` by a power series near the origin and forward recurrence elsewhere.
pub(super) fn eval_gegenbauer_l<const COMPENSATE: bool>(n: i64, alpha: f64, x: f64) -> f64 {
    if alpha.is_nan() || x.is_nan() {
        return f64::NAN;
    }

    if alpha == 0.0 {
        return 0.0;
    }
    if n < 0 {
        return 0.0;
    } else if n == 0 {
        return 1.0;
    } else if n == 1 {
        return 2.0 * alpha * x;
    }
    // Unlike in xsf, α = -1, -2, ... take the reflected recurrence of `gegenbauer_from_hyp2f1`,
    // except in the power series below at n < -2α, short of its pole.
    if alpha < 0.0 && alpha.fract() == 0.0 && (x.abs() >= ORIGIN_RADIUS || n as f64 >= -2.0 * alpha)
    {
        return gegenbauer_from_hyp2f1(n as f64, alpha, x, false);
    }

    // Symmetry property: C_n^alpha(-x) = (-1)^n C_n^alpha(x) for integer n
    let sign = if x < 0.0 && n % 2 != 0 { -1.0 } else { 1.0 };
    let x = x.abs();

    if x < ORIGIN_RADIUS {
        // Unlike in xsf, return the zero of odd degrees at the origin without summing.
        if x == 0.0 && n % 2 != 0 && alpha.is_finite() {
            return 0.0;
        }
        // Power series rather than recurrence due to loss of precision
        // http://functions.wolfram.com/Polynomials/GegenbauerC3/02/
        let a = n / 2;

        let b = crate::beta(alpha, 1.0 + a as f64);
        // Unlike in xsf, use binom for the seed when B(α, 1 + a) is non-normal.
        let mut d = if b.is_normal() {
            let d = neg_one_pow(a) / b;
            if n == 2 * a {
                d / (a as f64 + alpha)
            } else {
                d * (2.0 * x)
            }
        } else {
            let d = crate::binom(-alpha, a as f64);
            if n == 2 * a {
                d
            } else {
                d * (2.0 * x * (a as f64 + alpha))
            }
        };

        let mut p = 0.0;
        for kk in 0..=a {
            let (n, a, kk) = (n as f64, a as f64, kk as f64);
            p += d;
            d *= -4.0 * x * x * (a - kk) * (alpha - a + kk + n)
                / ((n + 1.0 - 2.0 * a + 2.0 * kk) * (n + 2.0 - 2.0 * a + 2.0 * kk));
            if d.abs() < 1e-20 * p.abs() {
                // converged
                break;
            }
        }
        return sign * p;
    }

    // Unlike in xsf, cancel the common zero in the recurrence and normalization on |x| <= 1. This
    // also helps for -3/4 < α < -1/2, where the next denominator 2 + 2α exceeds |1 + 2α|.
    if x <= 1.0 && (gegenbauer_rounds_to_pole(n as f64, alpha) || (-0.75 < alpha && alpha < -0.5)) {
        return sign * gegenbauer_near_minus_half(n, alpha, x);
    }
    // Odd degrees near the origin, where p_n cancels, skip this.
    if x <= 1.0 && n > 2 && -1.0 < alpha && alpha <= -0.75 && !near_origin(n, x) {
        return sign * gegenbauer_near_minus_one(n, alpha, x);
    }
    // Unlike in xsf, try the unnormalized recurrence in double-double for short polynomials. Keep
    // the limiting formulas at half-integers.
    if x <= 1.0
        && alpha < -0.5
        && alpha.fract() != -0.5
        && n as f64 <= GEGENBAUER_SHORT_DEGREE
        && let Some(y) = gegenbauer_short(n, alpha, x)
    {
        return sign * y;
    }
    // Unlike in xsf, use the 2F1 for α < -1/2 unless it is NaN, as the recurrence denominators
    // k + 2α start negative there and can amplify rounding errors, and for α = -1/2, where the
    // first is zero.
    if alpha <= -0.5 {
        let y = gegenbauer_from_hyp2f1(n as f64, alpha, x, false);
        if !y.is_nan() {
            return sign * y;
        }
    }
    if near_origin(n, x) {
        // Unlike in xsf, use a normal result from the unnormalized recurrence near x = 0.
        let y = gegenbauer_three_term(n, alpha, x);
        if y.is_normal() {
            return sign * y;
        }
    }
    // Unlike in xsf, approximate the binomial by 2α/n only when α is subnormal.
    if alpha.is_subnormal() {
        // avoid loss of precision
        return sign * 2.0 * alpha / n as f64 * gegenbauer_hyp2f1_l(n, alpha, x);
    }
    // Unlike in xsf, use the endpoint binomial directly at x = 1 (DLMF 18.5.9).
    if x == 1.0 && alpha > -0.5 {
        return sign * gegenbauer_binom(n as f64, 2.0 * alpha);
    }
    // Unlike in xsf, disable compensation during Newton refinement and weight evaluation.
    if !COMPENSATE || gegenbauer_near_endpoint(n as f64, alpha, x) {
        return sign * gegenbauer_binom(n as f64, 2.0 * alpha) * gegenbauer_normalized(n, alpha, x);
    }
    // Unlike in xsf, compensate the recurrence on C_n itself.
    let value = gegenbauer_compensated(n, alpha, [x])[0];
    // Unlike in xsf, recover the sign beyond the last zero if consecutive terms overflow.
    if value.is_nan() && x > 1.0 && alpha > -0.5 && alpha.is_finite() {
        sign * f64::INFINITY.copysign(alpha)
    } else {
        sign * value
    }
}

/// Three-term recurrence (DLMF 18.9.1) with a cancellation check for negative α.
fn gegenbauer_short(n: i64, alpha: f64, x: f64) -> Option<f64> {
    let a = Dd::new(alpha);
    let (mut prev, mut cur) = (Dd::ONE, a * (2.0 * x));
    let mut peak = 1.0_f64.max(cur.hi.abs());
    for j in 1..n {
        let k = j as f64;
        let next = ((a + k) * (2.0 * x) * cur - (Dd::new(2.0 * alpha) + (k - 1.0)) * prev)
            .quick_div(Dd::new(k + 1.0));
        (prev, cur) = (cur, next);
        peak = peak.max(cur.hi.abs());
    }
    // Heuristically reserve n² for accumulated rounding, as the characteristic roots of the
    // recurrence coincide at |x| = 1.
    (cur.hi.abs() > peak * (n * n) as f64 * f64::EPSILON).then_some(cur.hi)
}

// Whether the top of binom(n + 2α - 1, n) rounds to n - 2.
#[inline]
pub(super) fn gegenbauer_rounds_to_pole(n: f64, alpha: f64) -> bool {
    n + 2.0 * alpha - 1.0 == n - 2.0
}

/// For negative α the endpoint binomial decays faster than 1/n. Keep the factor `1 + 2α` separate
/// until the first correction in DLMF 18.5.9 exceeds 1 / |1 + 2α|.
fn gegenbauer_near_endpoint<Z: sealed::OrthoPolyArg>(n: f64, alpha: f64, x: Z) -> bool {
    let z = x.into();
    alpha < 0.0 && n * (n + 2.0 * alpha) * (z.re.abs() - 1.0).hypot(z.im) <= 1.0
}

// Cancel the factor δ=2α+1 in the prefactor and the first recurrence division.
#[cold]
fn gegenbauer_near_minus_half(n: i64, alpha: f64, x: f64) -> f64 {
    let alpha2 = 2.0 * alpha;
    let delta = alpha2 + 1.0;
    let n1 = (n - 1) as f64;
    // Prefactor / δ = α₂ Γ(n−1+δ) / (n(n−1) Γ(n−1) Γ(1+δ)).
    let scale = alpha2 / n as f64 / n1
        * crate::xsf::cephes::lgam_ratio(n1, delta).exp()
        * crate::rgamma(1.0 + delta);
    let xm1 = x - 1.0;
    let d = (scale * xm1) * (1.0 + delta).mul_add(x, 1.0);
    let p = (scale * delta).mul_add(x, d);
    gegenbauer_difference(2..n, alpha, &xm1, d, p)
}

/// `C_n^(alpha)(x) = binom(n + 2 alpha - 1, n) 2F1(-n, n + 2 alpha; alpha + 1/2; w)` (DLMF 18.5.9)
/// for w = (1 - x) / 2, -1 < alpha <= -3/4, n > 2 and x <= 1
fn gegenbauer_near_minus_one(n: i64, alpha: f64, x: f64) -> f64 {
    let nf = n as f64;
    // (exact in double-double)
    let w = (Dd::ONE - x).mul_pwr2(0.5);
    let b = Dd::new(nf) + 2.0 * alpha;
    // Unlike in xsf, sum the 2F1 in double-double near x = 1, where the recurrence amplifies
    // rounding errors, and at small n. With y = n(n + 2α)w, the terms cancel by about e^(2√y) away
    // from roots, which double-double absorbs while 2√y <= ln(1 / ε).
    let p = if 4.0 * nf * b.hi * w.hi <= LN_EPSILON.powi(2) {
        let c = Dd::new(alpha + 0.5);
        let (mut term, mut sum) = (Dd::ONE, Dd::ONE);
        for k in (0..n).map(|k| k as f64) {
            term = term * ((b + k) * (k - nf)) * w / ((c + k) * (k + 1.0));
            sum = sum + term;
            if term.hi.abs() <= 0.5 * f64::EPSILON * sum.hi.abs() {
                break;
            }
        }
        sum.hi
    } else {
        // Unlike in xsf, take the step k = 2 in closed form, as its division by 2 + 2α cancels.
        // With δ = 2α + 1, p_2 = (2(α + 1)x^2 - 1) / δ and d_3 = (x - 1)(2(α + 2)x^2 + 2x - 1) / δ.
        let delta = 2.0 * alpha + 1.0;
        let xm1 = x - 1.0;
        let p = (2.0 * (alpha + 1.0) * x * x - 1.0) / delta;
        let d = xm1 * ((2.0 * (alpha + 2.0) * x + 2.0) * x - 1.0) / delta;
        gegenbauer_difference(3..n, alpha, &xm1, d, p + d)
    };
    gegenbauer_binom(nf, 2.0 * alpha) * p
}

/// For integer `n >= 1`, compute `C_n^(α)(x) / binom(n + 2α - 1, n) = 2F1(-n, n + 2α; α + 1/2; z)`
/// with `z = (1 - x) / 2` by the three-term recurrence (DLMF 18.9.1)
///
/// ```text
/// (k + 2 alpha) g_{k+1} = 2 (k + alpha) x g_k - k g_{k-1}
/// ```
///
/// with the rounding errors of its steps and coefficients carried to first order
fn gegenbauer_hyp2f1_l<Z: sealed::OrthoPolyArg>(n: i64, alpha: f64, x: Z) -> Z {
    if gegenbauer_near_endpoint(n as f64, alpha, x) {
        gegenbauer_normalized(n, alpha, x)
    } else {
        // Unlike in xsf, compensate the recurrence in x to retain the digits lost in x - 1.
        let one = RecurrenceDd::from(1.0);
        let b = ForwardDifferences([one, one]);
        let d = ForwardDifferences([RecurrenceDd::sum(1.0, 2.0 * alpha), one]);
        let y = [[RecurrenceDd::from(Z::one()), RecurrenceDd::from(x)]];
        let [[_, value]] = compensated_recurrence::<_, 2, 1, true>(
            n - 1,
            y,
            gegenbauer_x_coefficients(alpha, [x]),
            b,
            d,
        );
        value
    }
}

/// Normalized Gegenbauer polynomial by first differences.
pub(super) fn gegenbauer_normalized<Z: sealed::OrthoPolyArg>(n: i64, alpha: f64, x: Z) -> Z {
    let xm1 = x - 1.0;
    gegenbauer_difference(1..n, alpha, &xm1, xm1, x)
}

#[inline]
fn gegenbauer_difference<Z: sealed::OrthoPolyArg>(
    ks: Range<i64>,
    alpha: f64,
    xm1: &Z,
    mut d: Z,
    mut p: Z,
) -> Z {
    for k in ks {
        let (a, b) = gegenbauer_coefficients(k as f64, alpha);
        d = *xm1 * a * p + d * b;
        p = p + d;
    }
    p
}

#[inline]
fn gegenbauer_coefficients(k: f64, alpha: f64) -> (f64, f64) {
    let denom = k + 2.0 * alpha;
    (2.0 * (k + alpha) / denom, k / denom)
}

/// `C_k^(alpha)(z)` by the three-term recurrence (DLMF 18.9.1), 0 for `k < 0`, or NaN if
/// `k > MAX_RECURRENCE_DEGREE`:
///   (j + 1) C_{j+1} = 2 (j + alpha) z C_j - (j + 2 alpha - 1) C_{j-1}
fn gegenbauer_three_term<Z: sealed::OrthoPolyArg>(k: i64, alpha: f64, z: Z) -> Z {
    match k {
        ..0 => Z::ZERO,
        0 => Z::one(),
        _ if k as f64 > MAX_RECURRENCE_DEGREE => Z::ZERO * f64::NAN,
        _ => {
            let z2 = z * 2.0;
            let (mut c0, mut c1) = (Z::one(), z2 * alpha);
            for j in 1..k {
                let j = j as f64;
                let c2 = z2 * ((j + alpha) / (j + 1.0)) * c1
                    - c0 * (((j - 1.0) + 2.0 * alpha) / (j + 1.0));
                (c0, c1) = (c1, c2);
            }
            c1
        },
    }
}

/// `gegenbauer_hyp2f1_l` by the three-term recurrence (DLMF 18.9.1) of the normalized values
/// `g_k = C_k^(alpha)(x) / binom(k + 2 alpha - 1, k)`, for `n >= 1` and `k + 2 alpha != 0` at
/// `1 <= k < n`:
///   (k + 2 alpha) g_{k+1} = 2 (k + alpha) x g_k - k g_{k-1},  g_0 = 1,  g_1 = x
// cold: used only near the origin, so it stays out of the callers' common paths
#[cold]
fn gegenbauer_hyp2f1_origin<Z: sealed::OrthoPolyArg>(n: i32, alpha: f64, x: Z) -> Z {
    let (mut g0, mut g1) = (Z::ZERO + 1.0, x);
    let x2 = x * 2.0;
    for k in 1..n {
        let k = f64::from(k);
        let g2 = (x2 * (k + alpha) * g1 - g0 * k) / (k + 2.0 * alpha);
        (g0, g1) = (g1, g2);
    }
    g1
}

/// Gegenbauer (ultraspherical) polynomial $C_n^{(\alpha)}(z)$
///
/// For `i32` degrees, accepts `[f64; L]` arrays and `&[f64]` slices, returning `[f64; L]` and
/// `Vec<f64>`, respectively, in input order.
///
/// Corresponds to [`scipy.special.eval_gegenbauer`][docs], and `xsf::eval_gegenbauer`.
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.eval_gegenbauer.html
///
/// # Definition
///
/// $$
/// C_n^{(\alpha)}(z) = {n + 2\alpha - 1 \choose n} \\,
///   \hyp{2}{1}{-n,\enspace n + 2\alpha}{\frac{1}{2} + \alpha}{\frac{1 - z}{2}}
/// $$
///
/// where $C_n^{(\alpha)}$ is a polynomial of degree at most $n$ when $n$ is a nonnegative integer
/// [^DLMF]. At $\alpha = -\frac{1}{2}, -\frac{3}{2}, \ldots$, it is the limit in $\alpha$.
///
/// - Returns `NaN` for `f64` $z < -1$ and noninteger $n$, except $0$ for finite $n$, $z$ and
///   $\alpha = 0, -1, \ldots$.
///
/// # See also
/// - [`eval_jacobi`]: Jacobi polynomial $P_n^{(\alpha,\beta)}$
/// - [`hyp2f1`](crate::hyp2f1): Gauss' hypergeometric function $_2F_1$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.5.E9>.
#[doc(alias = "eval_ultraspherical")]
#[inline]
pub fn eval_gegenbauer<N, Z: PolyArg<N>>(n: N, alpha: f64, z: Z) -> Z::Output {
    z.eval_gegenbauer(n, alpha)
}

///////////////////////////////
// Chebyshev T (first kind)
// Chebyshev U (second kind)
//

#[inline]
fn chebyshev<const SECOND: bool, const SHIFTED: bool, Z: sealed::OrthoPolyArg>(n: f64, z: Z) -> Z {
    // Unlike in xsf, use the trigonometric forms (DLMF 18.5.1-2) for fractional degrees.
    // Both parts of acos are bounded by π here, so (|n| + 1) π ≤ 1/√ε
    // keeps the double-double phase error O(ε^1.5).
    const MAX_DEGREE: f64 = 1.0 / (PI * SQRT_EPSILON) - 1.0;
    if n != f64::from(n as i32)
        && n.abs() <= MAX_DEGREE
        && let Some(value) = z.chebyshev_fractional::<SECOND, SHIFTED>(n)
    {
        return value;
    }
    // Unlike in xsf, U_{-1} = 0 also left of the interval, where (n + 1) 2F1 is 0 · inf.
    if SECOND && n == -1.0 && z.as_f64().is_some_and(|x| !x.is_nan()) {
        return Z::ZERO;
    }
    // Unlike in xsf, also use the trigonometric forms for integer degrees on the real [-1, 1].
    if let Some(t) = z.as_f64().map(chebyshev_abscissa::<SHIFTED>)
        && t.is_finite()
        && t.abs() <= Dd::ONE
        && n.fract() == 0.0
        && n.abs() <= MAX_DEGREE
    {
        return Z::from(chebyshev_integer::<SECOND>(n, t));
    }
    // Unlike in xsf, check the real cut using the original argument.
    if z.on_cut(n, if SHIFTED { 0.0 } else { -1.0 }) {
        return Z::from(f64::NAN);
    }
    let x = if SHIFTED { z * 2.0 - 1.0 } else { z };
    if SECOND {
        x.hyp2f1_sh(n, n + 2.0, 1.5, 2.0, true) * (n + 1.0)
    } else {
        x.hyp2f1_sh(n, n, 0.5, 0.0, true)
    }
}

/// The two-word real argument after shifting.
#[inline]
fn chebyshev_abscissa<const SHIFTED: bool>(x: f64) -> Dd {
    // Unlike in xsf, keep the shifted argument exact near -1.
    if SHIFTED {
        Dd::new(2.0 * x) - 1.0
    } else {
        Dd::new(x)
    }
}

#[inline]
fn chebyshev_frequency<const SECOND: bool>(n: f64) -> Dd {
    if SECOND { Dd::new(n) + 1.0 } else { Dd::new(n) }
}

/// The trigonometric numerator and its derivative at a real phase.
#[inline]
fn chebyshev_trig<const SECOND: bool>(phase: Dd) -> (f64, f64) {
    let (sin, cos) = phase.sin_cos();
    if SECOND { (sin, cos) } else { (cos, -sin) }
}

/// Real Chebyshev T or U of fractional degree at an interior point.
fn chebyshev_fractional<const SECOND: bool>(n: f64, x: Dd) -> f64 {
    let frequency = chebyshev_frequency::<SECOND>(n);
    // Unlike in xsf, return exact zeros at roots. By Niven's theorem, for a fractional degree
    // these need x = +/-1/2.
    if x.lo == 0.0 && x.hi.abs() == 0.5 {
        // π/θ for θ = 2π/3 or π/3.
        let period = if x.hi < 0.0 { 1.5 } else { 3.0 };
        let exact = if SECOND {
            frequency.lo == 0.0 && frequency.hi % period == 0.0
        } else {
            n.abs() % period == period * 0.5
        };
        if exact {
            return if SECOND {
                0.0_f64.copysign(frequency.hi)
            } else {
                0.0
            };
        }
    }

    let sin_theta = ((1.0 - x) * (x + 1.0)).sqrt();
    let numerator = if x.hi < 0.0 {
        // Unlike in xsf, use θ = π - atan2(sin(θ), -x) to keep the small endpoint phase,
        // reduced at k π for U and (k + 1/2) π for T.
        let k = if SECOND {
            frequency.hi.round()
        } else {
            n.floor()
        };
        let zero = if SECOND { k } else { k + 0.5 };
        let angle = sin_theta.atan2(-x);
        let phase = (frequency - zero) * (2.0 * Dd::FRAC_PI_2) - frequency * angle;
        neg_one_pow(k as i32 + i32::from(!SECOND)) * phase.sin_cos().0
    } else {
        chebyshev_trig::<SECOND>(sin_theta.atan2(x) * frequency).0
    };

    if SECOND {
        Dd::new(numerator).quick_div(sin_theta).hi
    } else {
        numerator
    }
}

/// U_n(±1/2) = sin((n + 1)θ) / sin(θ) = 0 for θ = π/3 or 2π/3 if 3 | n + 1.
fn chebyshev_u_zero(n: f64, t: Dd) -> bool {
    t.abs() == Dd::new(0.5) && (n + 1.0) % 3.0 == 0.0
}

/// Real Chebyshev T or U of integer degree on [-1, 1].
fn chebyshev_integer<const SECOND: bool>(n: f64, t: Dd) -> f64 {
    // the degree of U_n is -n - 2 for n < -1
    let degree = if SECOND && n < -1.0 {
        -n - 2.0
    } else {
        n.abs()
    };
    if SECOND && chebyshev_u_zero(n, t) {
        0.0
    } else if degree <= 1.0 {
        // (1, t or 2t up to sign, exact for an exact t)
        chebyshev_l::<SECOND, false>(n as i32, t.hi)
    } else if t.abs() == Dd::ONE {
        t.hi.powi(n as i32) * if SECOND { n + 1.0 } else { 1.0 }
    } else {
        // Use the smaller of |α| for α = asin(t) and the angle θ' = acos(|t|) to the nearer end.
        // Near 0, T_n = cos(nπ/2 - nα) and U_n sin(θ) = cos(nπ/2 - (n + 1)α) keep the small values.
        // Near ±1, T_n(±cos θ') = (±1)^n cos(nθ') and U_n(±cos θ') sin(θ') = (±1)^n sin((n + 1)θ')
        // keep the small phase.
        let sin_theta = ((1.0 - t) * (t + 1.0)).sqrt();
        let frequency = chebyshev_frequency::<SECOND>(n);
        let numerator = if t.abs() <= sin_theta {
            let (sin, cos) = (frequency * t.atan2(sin_theta)).sin_cos();
            neg_one_pow((0.5 * n).floor() as i32) * if n % 2.0 == 0.0 { cos } else { sin }
        } else {
            let value = chebyshev_trig::<SECOND>(frequency * sin_theta.atan2(t.abs())).0;
            if t.hi < 0.0 {
                neg_if_odd(n as i32, value)
            } else {
                value
            }
        };
        if SECOND {
            Dd::new(numerator).quick_div(sin_theta).hi
        } else {
            numerator
        }
    }
}

/// Complex Chebyshev T or U of fractional degree.
fn chebyshev_fractional_complex<const SECOND: bool, const SHIFTED: bool>(
    n: f64,
    z: num_complex::Complex64,
) -> Option<num_complex::Complex64> {
    use num_complex::Complex64;

    // sinh(π) rounded to binary64.
    const SINH_PI: f64 = 11.548_739_357_257_748;
    let y = if SHIFTED { 2.0 * z.im } else { z.im };
    let y_abs = y.abs();
    // |y| ≥ √ε bounds phase-error amplification near real roots.
    if !(SQRT_EPSILON..=SINH_PI).contains(&y_abs) {
        return None;
    }
    let x = chebyshev_abscissa::<SHIFTED>(z.re);
    // |z| ≤ sinh(π) implies |Im(acos(z))| ≤ π.
    if !(x.abs() + y_abs <= SINH_PI) {
        return None;
    }
    // Near z = 1, U_n(z) / (n + 1) = 1 - n(n + 2)(1 - z) / 3 + ..., and the division can lose
    // digits of that imaginary part, so use 2F1 while it is below √ε.
    if SECOND && x.hi > 0.0 && (n * (n + 2.0)).abs() * y_abs <= 3.0 * SQRT_EPSILON {
        return None;
    }

    // acos(x + iy) = u - i sign(y) v. Solve for sinh^2(v) using
    // x = cos(u) cosh(v) and |y| = sin(u) sinh(v).
    let yy = Dd::new(y) * y;
    let b = x * x + yy - 1.0;
    let disc = (b * b + 4.0 * yy).sqrt();
    let sinh_v_squared = if b.hi < 0.0 {
        2.0 * yy / (disc - b)
    } else {
        (disc + b) * 0.5
    };
    let (sinh_v, cosh_v) = (sinh_v_squared.sqrt(), (sinh_v_squared + 1.0).sqrt());
    let (sin_u, cos_u) = (Dd::new(y_abs) / sinh_v, x / cosh_v);
    let frequency = chebyshev_frequency::<SECOND>(n);
    let (value, derivative) = chebyshev_trig::<SECOND>(frequency * sin_u.atan2(cos_u));

    let sign = 1.0_f64.copysign(y);
    let t = (frequency * ln_dd(sinh_v + cosh_v)).mul_pwr2(sign);
    let (sinh, cosh) = (t.hi.sinh(), t.hi.cosh());
    let (sinh, cosh) = (t.lo * cosh + sinh, t.lo * sinh + cosh);
    let numerator = Complex64::new(value * cosh, -derivative * sinh);
    let result = if SECOND {
        let denominator = Complex64::new((sin_u * cosh_v).hi, -sign * (cos_u * sinh_v).hi);
        numerator / denominator
    } else {
        numerator
    };
    // Leave headroom for eval_chebyshev_c's factor of 2.
    let headroom = if SECOND || SHIFTED { 1.0 } else { 2.0 };
    (result * headroom).is_finite().then_some(result)
}

/// Corresponds to `xsf::detail::eval_chebyt_l`
// Use the Chebyshev T recurrence directly, see Mason & Handscomb, Chebyshev Polynomials, CRC Press (2003).
#[inline]
fn chebyshev_t(k: i32, x: f64) -> f64 {
    if x.is_nan() {
        return x;
    }

    // symmetry: T_{-k}(x) = T_k(x)
    let k = k.unsigned_abs();

    let mut b2 = 0.0;
    let mut b1 = -1.0;
    let mut b0 = 0.0;
    let x = 2.0 * x;
    for _ in 0..=k {
        b2 = b1;
        b1 = b0;
        b0 = x * b1 - b2;
    }
    (b0 - b2) / 2.0
}

/// Whether `chebyshev_integer` replaces the recurrence for degree `n` at `x`.
#[inline]
fn chebyshev_needs_trig(n: i32, x: f64) -> bool {
    // The trigonometric forms cost about as much as this many recurrence steps.
    const N: f64 = 256.0;
    // For x = cos(θ), the recurrence error is about |n| min(|n|, 1/sin(θ)) ε. Keep it below N ε,
    // its interior error at the most costly degree it is used for.
    let n2 = f64::from(n) * f64::from(n);
    n2 > N && n2 > N * N * (1.0 - x) * (1.0 + x) && x.abs() <= 1.0
}

/// Real Chebyshev T or U of integer degree.
#[inline]
fn chebyshev_l<const SECOND: bool, const SHIFTED: bool>(n: i32, x: f64) -> f64 {
    let y = if SHIFTED { 2.0 * x - 1.0 } else { x };
    // The exact shifted argument lies in [-1, 1] only for x in [0, 1], even where y rounds to ±1.
    let inside = !SHIFTED || (0.0..=1.0).contains(&x);
    // Unlike in xsf, use the trigonometric forms on [-1, 1] at high degrees and near ±1.
    if inside && chebyshev_needs_trig(n, y) {
        return chebyshev_integer::<SECOND>(f64::from(n), chebyshev_abscissa::<SHIFTED>(x));
    }
    let p = if SECOND {
        chebyshev_u(n, y)
    } else {
        chebyshev_t(n, y)
    };
    if p.is_nan() {
        chebyshev_rescaled::<SECOND, SHIFTED>(n, x)
    } else {
        p
    }
}

/// `chebyshev_l` where the recurrence gives NaN
#[cold]
#[inline(never)]
fn chebyshev_rescaled<const SECOND: bool, const SHIFTED: bool>(n: i32, x: f64) -> f64 {
    // U_{-n} = -U_{n-2} and T_{-n} = T_n, with U_{-1} = 0 and T_{-1} = T_1 = t
    let (sign, degree, s) = if SECOND {
        let degree = n.wrapping_add(1).unsigned_abs().saturating_sub(1);
        (n.saturating_add(1).signum(), degree, 0.0)
    } else {
        (1, n.unsigned_abs(), 1.0)
    };
    let y = if SHIFTED { 2.0 * x } else { x };
    let t = if y.is_finite() {
        chebyshev_abscissa::<SHIFTED>(x)
    } else {
        Dd::new(y)
    };
    f64::from(sign) * rescaled_recurrence(t, degree, s, |_| 1.0)
}

/// `y_n` of `y_(j+1) = 2t y_j - c(j) y_(j-1)` with `y_0 = 1` and `y_(-1) = s t`
// Unlike in xsf, rescale each term to [1/2, 1), so that a recurrence that overflows doesn't end in
// inf - inf, and use double-double for its sign near a root.
fn rescaled_recurrence(t: Dd, n: u32, s: f64, c: impl Fn(f64) -> f64) -> f64 {
    if t.hi.is_nan() {
        return f64::NAN;
    } else if t.hi.is_infinite() {
        return t.hi.powf(f64::from(n));
    }
    let (mut y1, mut y2, mut e) = (Dd::ONE, t * s, 0_i32);
    for j in 0..n {
        let (y, k) = (t * y1 - y2 * (0.5 * c(f64::from(j)))).frexp();
        (y1, y2) = (y, y1.ldexp(-k - 1));
        e = e.saturating_add(k + 1);
    }
    ldexp_f64(y1.hi, e)
}

#[inline]
fn chebyshev_u(n: i32, x: f64) -> f64 {
    if x.is_nan() {
        x
    } else if n < -1 {
        -chebyshev_recurrence(x, 0.0, -1.0, -1..-(n + 2))
    } else {
        chebyshev_recurrence(x, 0.0, -1.0, -1..n)
    }
}

#[inline]
fn chebyshev_recurrence(x: f64, p1: f64, p2: f64, range: Range<i32>) -> f64 {
    let x2 = x * 2.0;
    range.fold((p1, p2), |(p1, p2), _| (x2 * p1 - p2, p1)).0
}

#[inline]
fn chebyshev_batch<const SECOND: bool, const SHIFTED: bool, B: PointBuffer>(
    n: i32,
    points: &mut B,
) {
    let scalar = |x: f64| chebyshev_l::<SECOND, SHIFTED>(n, x);
    let block = |x: [f64; POINT_BLOCK_LEN]| {
        let x = if SHIFTED { x.map(|x| x * 2.0 - 1.0) } else { x };
        let eligible = x
            .iter()
            .all(|&x| x.abs() <= 1.0 && !chebyshev_needs_trig(n, x));
        eligible.then(|| {
            let x2 = x.map(|x| 2.0 * x);
            let one = [1.0; POINT_BLOCK_LEN];
            // Start at U_0 or U_1 so paired steps end at (U_{n-1}, U_{n-2}).
            let (mut p, mut prev) = if n % 2 == 0 {
                (x2, one)
            } else {
                (one, [0.0; POINT_BLOCK_LEN])
            };
            for _ in 0..(n - 1) / 2 {
                prev = array::from_fn(|i| x2[i] * p[i] - prev[i]);
                p = array::from_fn(|i| x2[i] * prev[i] - p[i]);
            }
            array::from_fn(|i| {
                let next = x2[i] * p[i] - prev[i];
                if SECOND { next } else { (next - prev[i]) / 2.0 }
            })
        })
    };
    if n <= 0 {
        map_points(points.as_mut(), scalar);
    } else {
        eval_point_blocks(points.as_mut(), block, scalar);
    }
}

/// Chebyshev polynomial of the first kind $T_n(z)$
///
/// For `i32` degrees, accepts `[f64; L]` arrays and `&[f64]` slices, returning `[f64; L]` and
/// `Vec<f64>`, respectively, in input order.
///
/// Corresponds to [`scipy.special.eval_chebyt`][docs].
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.eval_chebyt.html
///
/// # Definition
///
/// $$
/// T_n(z) = \hyp{2}{1}{-n,\enspace n}{\frac{1}{2}}{\frac{1 - z}{2}}
/// $$
///
/// where $T_n$ is an orthogonal polynomial of degree $\abs n$ when $n$ is an integer [^DLMF].
///
/// - Returns `NaN` for `f64` $z < -1$ and noninteger $n$.
///
/// # See also
/// - [`eval_chebyshev_u`]: Chebyshev polynomial of the second kind $U_n$
/// - [`hyp2f1`](crate::hyp2f1): Gauss' hypergeometric function $_2F_1$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/15.9.E5>.
#[doc(alias = "eval_chebyt")]
#[inline]
pub fn eval_chebyshev_t<N, Z: PolyArg<N>>(n: N, z: Z) -> Z::Output {
    Z::eval_chebyshev::<false>(z.into(), n)
}

/// Chebyshev polynomial of the second kind $U_n(z)$
///
/// For `i32` degrees, accepts `[f64; L]` arrays and `&[f64]` slices, returning `[f64; L]` and
/// `Vec<f64>`, respectively, in input order.
///
/// Corresponds to [`scipy.special.eval_chebyu`][docs].
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.eval_chebyu.html
///
/// # Definition
///
/// $$
/// U_n(z) = (n + 1) \\, \hyp{2}{1}{-n,\enspace n + 2}{\frac{3}{2}}{\frac{1 - z}{2}}
/// $$
///
/// where $U_n$ is an orthogonal polynomial of degree $n$ when $n$ is a nonnegative integer [^DLMF].
///
/// - Returns `NaN` for `f64` $z < -1$ and noninteger $n$.
///
/// # See also
/// - [`eval_chebyshev_t`]: Chebyshev polynomial of the first kind $T_n$
/// - [`hyp2f1`](crate::hyp2f1): Gauss' hypergeometric function $_2F_1$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/15.9.E6>.
#[doc(alias = "eval_chebyu")]
#[inline]
pub fn eval_chebyshev_u<N, Z: PolyArg<N>>(n: N, z: Z) -> Z::Output {
    Z::eval_chebyshev::<true>(z.into(), n)
}

/// Chebyshev polynomial of the first kind $C_n(z)$ on $[-2, 2]$
///
/// For `i32` degrees, accepts `[f64; L]` arrays and `&[f64]` slices, returning `[f64; L]` and
/// `Vec<f64>`, respectively, in input order.
///
/// Corresponds to [`scipy.special.eval_chebyc`][docs], and `xsf::eval_chebyc`.
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.eval_chebyc.html
///
/// # Definition
///
/// $$
/// C_n(z) = 2 T_n(z / 2)
/// $$
///
/// where $T_n$ is the Chebyshev polynomial of the first kind ([`eval_chebyshev_t`]) [^AS].
///
/// - Returns `NaN` for `f64` $z < -2$ and noninteger $n$.
///
/// # See also
/// - [`eval_chebyshev_t`]: Chebyshev polynomial of the first kind $T_n$
///
/// [^AS]: M. Abramowitz and I. A. Stegun, *Handbook of Mathematical Functions* (1964), eq. 22.5.11.
#[doc(alias = "eval_chebyc")]
#[inline]
pub fn eval_chebyshev_c<N, Z: PolyArg<N>>(n: N, z: Z) -> Z::Output {
    Z::eval_chebyshev::<false>(Z::Output::from(z).scale(0.5), n).scale(2.0)
}

/// Chebyshev polynomial of the second kind $S_n(z)$ on $[-2, 2]$
///
/// For `i32` degrees, accepts `[f64; L]` arrays and `&[f64]` slices, returning `[f64; L]` and
/// `Vec<f64>`, respectively, in input order.
///
/// Corresponds to [`scipy.special.eval_chebys`][docs], and `xsf::eval_chebys`.
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.eval_chebys.html
///
/// # Definition
///
/// $$
/// S_n(z) = U_n(z / 2)
/// $$
///
/// where $U_n$ is the Chebyshev polynomial of the second kind ([`eval_chebyshev_u`]) [^AS].
///
/// - Returns `NaN` for `f64` $z < -2$ and noninteger $n$.
///
/// # See also
/// - [`eval_chebyshev_u`]: Chebyshev polynomial of the second kind $U_n$
///
/// [^AS]: M. Abramowitz and I. A. Stegun, *Handbook of Mathematical Functions* (1964), eq. 22.5.13.
#[doc(alias = "eval_chebys")]
#[inline]
pub fn eval_chebyshev_s<N, Z: PolyArg<N>>(n: N, z: Z) -> Z::Output {
    Z::eval_chebyshev::<true>(Z::Output::from(z).scale(0.5), n)
}

/// Shifted Chebyshev polynomial of the first kind $T_n^*(z)$
///
/// For `i32` degrees, accepts `[f64; L]` arrays and `&[f64]` slices, returning `[f64; L]` and
/// `Vec<f64>`, respectively, in input order.
///
/// Corresponds to [`scipy.special.eval_sh_chebyt`][docs], and `xsf::eval_sh_chebyt`.
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.eval_sh_chebyt.html
///
/// # Definition
///
/// $$
/// T_n^*(z) = T_n(2z - 1)
/// $$
///
/// where $T_n$ is the Chebyshev polynomial of the first kind ([`eval_chebyshev_t`]) [^DLMF].
///
/// - Returns `NaN` for `f64` $z < 0$ and noninteger $n$.
///
/// # See also
/// - [`eval_chebyshev_t`]: Chebyshev polynomial of the first kind $T_n$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.7.E7>.
#[doc(alias = "eval_sh_chebyt")]
#[inline]
pub fn eval_sh_chebyshev_t<N, Z: PolyArg<N>>(n: N, z: Z) -> Z::Output {
    z.eval_sh_chebyshev::<false>(n)
}

/// Shifted Chebyshev polynomial of the second kind $U_n^*(z)$
///
/// For `i32` degrees, accepts `[f64; L]` arrays and `&[f64]` slices, returning `[f64; L]` and
/// `Vec<f64>`, respectively, in input order.
///
/// Corresponds to [`scipy.special.eval_sh_chebyu`][docs], and `xsf::eval_sh_chebyu`.
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.eval_sh_chebyu.html
///
/// # Definition
///
/// $$
/// U_n^*(z) = U_n(2z - 1)
/// $$
///
/// where $U_n$ is the Chebyshev polynomial of the second kind ([`eval_chebyshev_u`]) [^DLMF].
///
/// - Returns `NaN` for `f64` $z < 0$ and noninteger $n$.
///
/// # See also
/// - [`eval_chebyshev_u`]: Chebyshev polynomial of the second kind $U_n$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.7.E8>.
#[doc(alias = "eval_sh_chebyu")]
#[inline]
pub fn eval_sh_chebyshev_u<N, Z: PolyArg<N>>(n: N, z: Z) -> Z::Output {
    z.eval_sh_chebyshev::<true>(n)
}

///////////////////////////////
// Generalized Laguerre
// Laguerre
//

/// `binom(n + alpha, n)`, for `eval_jacobi`
///
/// Unlike in xsf (scipy/xsf#457), this is `binom(n + alpha, n - 1) * b / n` with `b = alpha + 1` if
/// `alpha < 0` and `1 <= n <= 2^53` (so `n - 1` is exact), and `binom_alpha` otherwise, since
/// rounding `n + alpha` loses the digits of a small `b`. `binom_alpha` is more accurate, but near
/// `alpha = -2, -3, ...` it exposes the cancellation of the `eval_jacobi` recurrence for
/// `beta = +-1`.
fn jacobi_binom(n: f64, alpha: f64) -> f64 {
    if alpha < 0.0 && EXACT_N_MINUS_1.contains(&n) {
        // Unlike in xsf, for integer n and noninteger α < -1, keep small k + α factors
        // in the product for binom(n + alpha, n).
        if alpha < -1.0 && n.fract() == 0.0 && !is_nonpos_int(alpha) {
            jacobi_endpoint_binom(n, alpha)
        } else {
            xsf_binom(n + alpha, n - 1.0) * (alpha + 1.0) / n
        }
    } else if n == 0.0 && alpha.fract() == 0.0 {
        // Unlike in xsf, where it is NaN for an integer α <= -1
        1.0
    } else {
        binom_alpha(n, alpha)
    }
}

/// `y binom(n + alpha, n)`
fn times_jacobi_binom(y: f64, n: f64, alpha: Dd) -> f64 {
    let p = y * jacobi_binom(n, alpha.hi);
    // Unlike in xsf, multiply at separate scales if the binomial overflows.
    let scaled = || mul_scaled(y, 0, scaled_binom(n.into(), alpha)?);
    if p.is_infinite() && y.is_normal() {
        scaled().unwrap_or(p)
    } else {
        p
    }
}

// binom(n + alpha, n) = 1 / (n B(alpha + 1, n)) (DLMF 5.12.1) for finite alpha < -0.5 and n > -1,
// keeping the digits of a small α + 1 or n + α + 1, unless that isn't finite (for n = 0,
// subnormal n, or at a pole)
fn binom_alpha(n: f64, alpha: f64) -> f64 {
    // Unlike in xsf, also for `-1 < n < 1` (xsf: `n >= 1`), where rounding `n + alpha` loses the
    // digits of a small `n + alpha + 1`
    if alpha > f64::NEG_INFINITY && alpha < -0.5 && n > -1.0 {
        let b = 1.0 / n / crate::beta(alpha + 1.0, n);
        if b.is_finite() {
            return b;
        }
    }
    xsf_binom(n + alpha, n)
}

/// `binom(n + alpha, n)` for `alpha > -1`
// Unlike in xsf, without rounding `n + alpha` for `n >= 1`, which loses digits of `alpha` that
// matter for a large `n`
fn laguerre_binom(n: f64, alpha: f64) -> f64 {
    let rounds = n >= 1.0 && (n + alpha) - n != alpha;
    if rounds && n < BINOM_PRODUCT_MAX && n.fract() == 0.0 {
        // the product of `xsf_binom`
        (1..=n as i32).map(|k| 1.0 + alpha / f64::from(k)).product()
    } else if rounds
        && let beta = crate::beta(alpha + 1.0, n)
        && beta.is_normal()
    {
        1.0 / n / beta // (DLMF 5.12.1)
    } else {
        binom_alpha(n, alpha)
    }
}

/// Corresponds to `xsf::detail::eval_genlaguerre` in `xsf/cpu/orthogonal_eval.h`
#[inline]
fn genlaguerre<Z: sealed::OrthoPolyArg>(n: f64, alpha: f64, z: Z) -> Z {
    // At most 88 recurrence steps with b + j + k <= 128 keep the products in range.
    const LIMIT: f64 = 64.0;

    if alpha <= -1.0 {
        // polynomial defined only for alpha > -1
        return Z::ZERO + f64::NAN;
    }
    // Unlike in xsf, complex z with an integer degree uses the recurrence of the `i32` degrees,
    // since the complex series cancels catastrophically for large degrees.
    let int_n = int_degree(n, alpha, 0.0);
    if let Some(degree) = int_n.filter(|_| z.as_f64().is_none()) {
        let (l, e) = eval_genlaguerre_l(degree, alpha, z);
        // Unlike in xsf, after the recurrence overflows, keep hyp1f1 unless it is NaN or the
        // recurrence recovers more finite components of L. Its recurrence divides after the
        // subtraction and can accumulate less roundoff. Scaling down here can also underflow a
        // small imaginary part.
        if e != 0 || !l.is_finite() {
            let y = z.hyp1f1(-n, alpha + 1.0) * laguerre_binom(n, alpha);
            let finite_parts = |v: Z| {
                let v = v.into();
                u8::from(v.re.is_finite()) + u8::from(v.im.is_finite())
            };
            if l.is_nan() || (!y.is_nan() && finite_parts(y) >= finite_parts(l)) {
                return y;
            }
        }
        return l;
    }

    let b = alpha + 1.0;
    let fractional = n.fract() != 0.0;
    // Unlike in xsf, extend the beta prefactor (DLMF 5.12.1) to other positive shapes to avoid
    // rounding n + alpha.
    let prefactor = || 1.0 / n / crate::beta(b, n);
    // Unlike in xsf, recur from one short series for bounded real fractional degrees.
    if fractional
        && let Some(x) = z.as_f64()
        && x.abs() <= LIMIT
        && n.abs() <= LIMIT
        && b <= LIMIT
    {
        if n >= f64::MIN_POSITIVE && x > 0.0 {
            let scale = if alpha == 0.0 { 1.0 } else { prefactor() };
            return Z::from(laguerre_fractional(n, alpha, x, scale));
        }
        if alpha == 0.0 && n < -1.0 && x < 0.0 {
            // Kummer's transformation (DLMF 13.2.39).
            return Z::from(laguerre_fractional(-n - 1.0, 0.0, -x, x.exp()));
        }
    }
    // Unlike in xsf, large real degrees need no recurrence.
    let large_n = laguerre_large_n(n, alpha, laguerre_tol(n.into()));
    if let Some(l) = z.as_f64().and_then(large_n) {
        return Z::from(l);
    }
    // Unlike in xsf, use the large-x expansion for real fractional degrees.
    if fractional
        && n > 0.0
        && let Some(x) = z.as_f64().filter(|&x| x > 0.0)
        && let Some(l) = laguerre_large_x(n, Dd::new(alpha) + 1.0, x)
    {
        return Z::from(l);
    }
    // Unlike in xsf, keep the distance of n + α + 1 to a pole of its Γ if rounding can lose it,
    // which it doesn't for α = 0.
    if fractional
        && alpha != 0.0
        && loses_pole_offset(n + b, sum_error(n, alpha))
        && let Some(l) = laguerre_near_pole(n, alpha, z)
    {
        return l;
    }
    let d = if n >= 1.0 && fractional && b > 1.0 && n + b < MAXGAM {
        prefactor()
    } else {
        laguerre_binom(n, alpha)
    };
    let m = z.hyp1f1(-n, b);
    let y = m * d;
    // Unlike in xsf, retry a nonfinite real value by the recurrence.
    match int_n {
        Some(n) if !y.is_finite() => eval_genlaguerre_l(n, alpha, z).0,
        // Unlike in xsf, scale an overflowing binomial separately. A subnormal or zero `m` has lost
        // its digits.
        None if d.is_infinite() && m.norm().is_normal() => {
            let d = scaled_binom(n.into(), alpha.into());
            d.and_then(|d| mul_scaled(m, 0, d)).unwrap_or(y)
        },
        _ => y,
    }
}

/// `L_n^(alpha)(z)` from the exact `q = n + alpha + 1 < 1/2`, for `q` next to a pole of `Γ(q)`, or
/// `None` on failure
fn laguerre_near_pole<Z: sealed::OrthoPolyArg>(n: f64, alpha: f64, z: Z) -> Option<Z> {
    let (b, err) = two_sum(alpha, 1.0);
    // binom(n + α, n) = sin(π n) / (n sin(π q) B(b, 1 - q)) (DLMF 5.5.3 and 5.12.1)
    let beta = crate::beta(b, -n - alpha);
    let d = if beta.is_normal() {
        -sinpi(n) / (n * sinpi_sub(n, -alpha)) / beta
    } else {
        scaled_binom(n.into(), alpha.into()).and_then(|d| mul_scaled(1.0, 0, d))?
    };
    d.is_normal().then_some(())?;
    // For Re z < 0, the part (-z)^n of L has a factor 1 / Γ(q) in M (DLMF 13.7.2), so there take
    // `a` from the exact q and the rounded b.
    let a = Dd::new(-n) - if z.re() < 0.0 { err } else { 0.0 };
    let m = hyp1f1_dd(a, b, |a| C64::from(z.hyp1f1(a, b).into()));
    // (a subnormal or zero m has lost its digits, and for |d| < 1, m d can be finite if m isn't)
    let r = m.norm();
    (r.is_normal() || r.is_infinite() && d.abs() >= 1.0).then(|| Z::from_parts(m.re, m.im) * d)
}

/// `binom(n + alpha, n) = (alpha + 1)_n / n!` (DLMF 5.2.5) at a separate scale
fn scaled_binom(n: Dd, alpha: Dd) -> Option<Scaled> {
    let b = Dd::ONE + alpha;
    scaled_gamma_ratio_dd([b + n], [Dd::ONE + n, b])
}

/// `m 2^e d`, by parts if complex, unless `d` is inaccurate (e.g. for a huge `alpha`)
fn mul_scaled<Z: sealed::OrthoPolyArg>(m: Z, e: i32, d: Scaled) -> Option<Z> {
    let e = e.saturating_add(d.e);
    let mul = |m: f64| Scaled::new(d.m * m, e, d.err).map_or(m, |y| y.with_l(d.l).to_f64().0);
    let m = m.into();
    (d.err <= f64::EPSILON).then(|| Z::from_parts(mul(m.re), mul(m.im)))
}

/// `L_n^(alpha)(x)` where `binom(n + alpha, n)` overflows, for `(p, d, e)` of
/// `laguerre_normalized`, or `None` if that certainly overflows, or on failure
// Unlike in xsf, where this is infinite, also if the value is representable
#[cold]
fn laguerre_large_binom<Z: sealed::OrthoPolyArg>(
    n: i32,
    alpha: f64,
    x: Z,
    (p, d, e): (Z, Z, i32),
) -> Option<Z> {
    let binom = scaled_binom(f64::from(n).into(), alpha.into())?;
    // Next to a zero of L, `p` is all roundoff, of up to 1e-12 times its last step `d` (measured).
    // Elsewhere half of `p` is a safe lower bound.
    let sure = |half: f64, p: f64, d: f64| {
        half.is_infinite() && p.is_normal() && p.abs() >= SQRT_EPSILON * d.abs()
    };
    let half = mul_scaled(p, e.saturating_sub(1), binom)?.into();
    let (p, d) = (p.into(), d.into());
    let overflows =
        sure(half.re, p.re, d.re) && (x.as_f64().is_some() || sure(half.im, p.im, d.im));
    // Keep the scale exponent of `laguerre_poly`, at most 512 n, in range.
    (!overflows && f64::from(n) <= MAX_SERIES_ITERATIONS).then_some(())?;
    // `p` can underflow; `laguerre_poly` rescales.
    let (m, e) = if let Some(x) = x.as_f64() {
        let (p, _, e) = laguerre_poly(n, Dd::new(alpha) + 1.0, Dd::new(x));
        (Z::from(p.hi), e)
    } else {
        let (p, _, e) = laguerre_poly(n, alpha + 1.0, C64::from(x.into()));
        (Z::from_parts(p.re, p.im), e)
    };
    mul_scaled(m, -e, binom).filter(|y| !y.is_nan())
}

/// `L_n^(alpha)(z)` where `genlaguerre` is NaN: at a separate scale for real `x < 0`, and as for
/// real `x` for complex `z` on the real axis
#[cold]
fn laguerre_rescaled<Z: sealed::OrthoPolyArg>(n: f64, alpha: f64, z: Z) -> Option<Z> {
    match z.as_f64() {
        Some(x) => laguerre_negative(n, alpha, x).map(Z::from),
        None => z.as_real().map(|x| Z::from(x.eval_genlaguerre(n, alpha))),
    }
}

/// `L_n^(alpha)(x)` for `alpha > -1`, `x < 0` and `n >= 0` by the recurrence in the degree from
/// `n.fract()`, whose terms are all positive
fn laguerre_negative(n: f64, alpha: f64, x: f64) -> Option<f64> {
    let in_range = x < 0.0 && (0.0..=MAX_SERIES_ITERATIONS).contains(&n);
    in_range.then_some(())?;
    let (k0, b) = (n.fract(), alpha + 1.0);
    let p = crate::hyp1f1(-k0, b, x);
    // (M(-k0, b, x) >= 1 for x < 0, but hyp1f1 can fail for a huge b)
    (p >= 1.0).then_some(())?;
    // M(-k0, b, x) - M(1 - k0, b, x) (DLMF 13.3.4)
    let d = -x / b * crate::hyp1f1(1.0 - k0, b + 1.0, x);
    let (p, _, e) = laguerre_poly_from(k0, n as i32, b, x, d, p);
    mul_scaled(p, -e, scaled_binom(n.into(), alpha.into())?)
}

/// `scale * M(-n, 1 + alpha, x)` from `M(a, c, x)` and its derivative, for positive n and x.
fn laguerre_fractional(n: f64, alpha: f64, x: f64, scale: f64) -> f64 {
    // Center a at zero. Shift c past x by 3 sqrt(x) to damp seed errors near the zeros.
    let k = n.round();
    let b = Dd::new(alpha) + 1.0;
    let j = (x + 3.0 * x.sqrt() - b.hi - k).ceil().max(0.0);
    let (a, c) = (k - n, b + (j + k));
    let (s, d) = laguerre_seed(a, c.hi, x, MACHEP);

    // Raise c, then a and c together (DLMF 13.2.1, 13.3.15 and 13.3.18). Recur on the coefficients
    // of M and x M' to measure cancellation between the seeds.
    let (mut u, mut v, mut den) = (Dd::ONE, Dd::ZERO, Dd::ONE);
    let x = Dd::new(x);
    let neg_nx = Dd::new(-n) * x;
    for i in 0..j as i32 {
        let z = b + f64::from(i);
        den = den * z;
        (u, v) = (Dd::dot([(z, u), (neg_nx, v)]), Dd::dot([(Dd::ONE, u), (x, v)]));
    }
    for i in 0..k as i32 {
        let i = f64::from(i);
        let z = b + (j + i);
        den = den * z;
        (u, v) = (Dd::dot([(z - x.hi, u), (Dd::new(i - n) * x, v)]), u);
    }

    let sum = Dd::dot([(u, s), (v, d)]);
    // Retry if cancellation between the seeds costs more than two bits.
    let sum = if (u.hi * s.hi).abs() + (v.hi * d.hi).abs() > 4.0 * sum.hi.abs() {
        let (s, d) = laguerre_seed(a, c, x.hi, MACHEP * MACHEP);
        Dd::dot([(u, s), (v, d)])
    } else {
        sum
    };
    (sum * Dd::new(scale)).quick_div(den).hi
}

/// `M(a, c, x)` and `x M'(a, c, x)` from the same series (DLMF 13.2.2).
fn laguerre_seed<T: Real + Into<Dd>>(a: f64, c: T, x: f64, tol: f64) -> (Dd, Dd) {
    let (a, x) = (T::from_f64(a), T::from_f64(x));
    let [mut s, mut sc, mut d, mut dc] = [T::from_f64(0.0); 4];
    let mut term = T::from_f64(1.0);
    // The ratio for M is <= x/c <= 8/11, so the tail for M' is bounded by the last term times
    // sum_{j>=1} (1 + j) (8/11)^j < 13. After 64 terms the ratio is <= 1/2, so 128 more suffice
    // even in double-double.
    for i in 1..=64 + 128 {
        let r = T::from_f64(f64::from(i - 1));
        let i = T::from_f64(f64::from(i));
        term = term * ((a + r) * x / ((c + r) * i));
        let derivative = i * term;
        kahan_step(&mut s, &mut sc, term);
        kahan_step(&mut d, &mut dc, derivative);
        if derivative.to_f64().abs() <= tol / 13.0 * d.to_f64().abs() {
            break;
        }
    }
    (s.into() - sc.into() + 1.0, d.into() - dc.into())
}

#[inline]
fn genlaguerre_real(n: i32, alpha: f64, x: f64) -> f64 {
    if alpha <= -1.0 || alpha.is_nan() || x.is_nan() {
        // polynomial defined only for alpha > -1
        f64::NAN
    } else if n == 1 {
        // as in xsf, unlike `eval_genlaguerre_l`
        -x + alpha + 1.0
    } else {
        // Unlike in xsf, large degrees need no recurrence.
        laguerre_large_n(f64::from(n), alpha, f64::INFINITY)(x)
            .unwrap_or_else(|| eval_genlaguerre_l(n, alpha, x).0)
    }
}

/// Corresponds to `xsf::detail::eval_genlaguerre_l`, for `alpha > -1`
// Unlike in xsf, also return the exponent used to recover from overflow (zero without overflow).
//
// Integer-degree L_n^(alpha)(x) by forward recurrence on the normalized values
// p_k = L_k^(alpha)(x) / binom(k + alpha, k) and their differences d_k = p_k - p_{k-1}:
//   d_{k+1} = (k d_k - x p_k) / (k + alpha + 1),  p_{k+1} = p_k + d_{k+1},
// starting from p_0 = 1, d_0 = 0 (see `laguerre_step`).
#[inline]
fn eval_genlaguerre_l<Z: sealed::OrthoPolyArg>(n: i32, alpha: f64, x: Z) -> (Z, i32) {
    if n < 0 {
        return (Z::ZERO, 0);
    } else if n == 0 {
        return (Z::ZERO + 1.0, 0);
    } else if n == 1 {
        // Unlike in xsf, `alpha + 1` first, which keeps its digits for alpha near -1
        return (-x + (alpha + 1.0), 0);
    }

    let ([p], [d], [e]) = laguerre_normalized(n, alpha, [x]);
    let binom = laguerre_binom(f64::from(n), alpha);
    let l = (p * binom).ldexp(e);
    if binom.is_infinite() {
        (laguerre_large_binom(n, alpha, x, (p, d, e)).unwrap_or(l), e)
    } else {
        (l, e)
    }
}

/// `(p_n, d_n, e)` with `p_n 2^e = L_n^(alpha)(x) / binom(n + alpha, n)` per point, for `n >= 1`
#[inline]
fn laguerre_normalized<Z: sealed::OrthoPolyArg, const N: usize>(
    n: i32,
    alpha: f64,
    x: [Z; N],
) -> ([Z; N], [Z; N], [i32; N]) {
    // Amortize the overflow checks while bounding the number of steps to redo.
    const CHUNK: i32 = 16;

    let b = alpha + 1.0;
    let d = x.map(|x| -x / b);
    let p = d.map(|d| d + 1.0);
    let mut state = [p, d, array::from_fn(|i| (p[i] - 1.0) - d[i]), [Z::ZERO; N]];
    let (mut e, mut k) = ([0; N], 1);
    while k < n {
        let (ks, start) = (k..n.min(k.saturating_add(CHUNK)), state);
        k = ks.end;
        let large_k = f64::from(ks.start) > b;
        let [p, d, dp, dd] = &mut state;
        for k in ks.clone() {
            for i in 0..N {
                [p[i], d[i], dp[i], dd[i]] =
                    laguerre_step(k.into(), large_k, b, x[i], [p[i], d[i], dp[i], dd[i]]);
            }
        }
        // (LLVM vectorizes the steps only with a single check here)
        if state[0].iter().all(Z::is_finite) {
            continue;
        }
        // Unlike in xsf, a chunk that overflows is redone with rescaling.
        for i in 0..N {
            if !state[0][i].is_finite() {
                let one = start.map(|v| v[i]);
                let one = laguerre_steps_rescaled(ks.clone(), b, x[i], one, &mut e[i]);
                (0..4).for_each(|j| state[j][i] = one[j]);
            }
        }
    }
    (state[0], state[1], e)
}

/// The steps `ks` from `state`, where a step that overflows is redone with `state` scaled down by a
/// power of two, whose exponent is added to `e`
#[cold]
fn laguerre_steps_rescaled<Z: sealed::OrthoPolyArg>(
    ks: Range<i32>,
    b: f64,
    x: Z,
    state: [Z; 4],
    e: &mut i32,
) -> [Z; 4] {
    ks.fold(state, |state, k| {
        let (k, [p, d, ..]) = (f64::from(k), state);
        let next = laguerre_step(k, k > b, b, x, state);
        if next[0].is_finite() {
            next
        } else if p.is_finite() {
            // (a complex norm can overflow with finite parts)
            let s = frexp_f64(p.norm().max(d.norm()).min(f64::MAX)).1;
            *e = s.saturating_add(*e);
            laguerre_step(k, k > b, b, x, state.map(|v| v.ldexp(-s)))
        } else {
            // keeps an infinite `p` for `x < 0`, where the compensations are NaN
            laguerre_step(k, false, b, x, [p, d, Z::ZERO, Z::ZERO])
        }
    })
}

#[inline]
fn genlaguerre_batch<B: PointBuffer>(n: i32, alpha: f64, points: &mut B) {
    let scalar = |x: f64| x.eval_genlaguerre(n, alpha);
    if points.as_mut().len() < POINT_BLOCK_LEN || n < 2 || alpha <= -1.0 || !alpha.is_finite() {
        map_points(points.as_mut(), scalar);
        return;
    }
    let scale = laguerre_binom(f64::from(n), alpha);
    let large_n = laguerre_large_n(f64::from(n), alpha, f64::INFINITY);
    let block = |x: [f64; POINT_BLOCK_LEN]| {
        let large_n = x.map(&large_n);
        if let [Some(a), Some(b), Some(c), Some(d)] = large_n {
            return Some([a, b, c, d]);
        }
        let eligible = scale.is_finite() && x.iter().all(|x| x.is_finite());
        eligible.then(|| {
            let (p, _, e) = laguerre_normalized(n, alpha, x);
            array::from_fn(|i| large_n[i].unwrap_or_else(|| ldexp_f64(p[i] * scale, e[i])))
        })
    };
    eval_point_blocks(points.as_mut(), block, scalar);
}

/// Generalized Laguerre polynomial $L_n^{(\alpha)}(z)$
///
/// For `i32` degrees, accepts `[f64; L]` arrays and `&[f64]` slices, returning `[f64; L]` and
/// `Vec<f64>`, respectively, in input order.
///
/// Corresponds to [`scipy.special.eval_genlaguerre`][glag], and `xsf::eval_genlaguerre`.
///
/// [glag]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.eval_genlaguerre.html
///
/// # Definition
///
/// $$
/// L_n^{(\alpha)}(z) = {n + \alpha \choose n} \\, \hyp 1 1 {-n} {1 + \alpha} z
/// $$
///
/// where $\alpha > -1$, and $L_n^{(\alpha)}$ is a polynomial of degree $n$ when $n$ is a
/// nonnegative integer [^DLMF]. The Laguerre polynomials $L_n = L_n^{(0)}$ are the special case
/// $\alpha = 0$.
///
/// - Returns `NaN` if $\alpha \le -1$.
///
/// # See also
/// - [`eval_laguerre`]: Laguerre polynomial $L_n = L_n^{(0)}$
/// - [`hyp1f1`](crate::hyp1f1): Confluent hypergeometric function $_1F_1$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.5.E12>.
#[inline]
pub fn eval_genlaguerre<N, Z: PolyArg<N>>(n: N, alpha: f64, z: Z) -> Z::Output {
    z.eval_genlaguerre(n, alpha)
}

/// Laguerre polynomial $L_n(z)$
///
/// For `i32` degrees, accepts `[f64; L]` arrays and `&[f64]` slices, returning `[f64; L]` and
/// `Vec<f64>`, respectively, in input order.
///
/// Corresponds to [`scipy.special.eval_laguerre`][lag], and `xsf::eval_laguerre`.
///
/// [lag]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.eval_laguerre.html
///
/// # Definition
///
/// $$
/// L_n(z) = \hyp 1 1 {-n} 1 z
/// $$
///
/// where $L_n = L_n^{(0)}$ is a polynomial of degree $n$ when $n$ is a nonnegative integer [^DLMF].
///
/// # See also
/// - [`eval_genlaguerre`]: Generalized Laguerre polynomial $L_n^{(\alpha)}$
/// - [`hyp1f1`](crate::hyp1f1): Confluent hypergeometric function $_1F_1$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.5.E12>.
#[inline]
pub fn eval_laguerre<N, Z: PolyArg<N>>(n: N, z: Z) -> Z::Output {
    z.eval_genlaguerre(n, 0.0)
}

///////////////////////////////
// Hermite H  (physicists')
// Hermite He (probabilists')
//

/// `H_n(x)` (`scale = 1`) or `He_n(x)` (`scale = 1/2`), for `x > 0` and non-integer `n > 0`:
///
/// - start at `v = n - ceil(n) - 3` and `v + 1`, with the integral of DLMF 12.5.1
///   `y_v(x) = 1/Gamma(-v) int_0^inf t^(-v-1) exp(-scale t^2 - 2 scale x t) dt`
/// - evaluate it by the trapezoidal rule in `u = ln(t / t0)`, with `t0` the peak of the integrand
/// - recur forward to `n` with `y_{v+1} = 2 scale (x y_v - v y_{v-1})` (DLMF 12.8.1)
fn hermite_rec(x: f64, n: f64, scale: f64) -> f64 {
    const H: f64 = 0.1;
    // the terms for u < 0 only shrink by exp(-k H) < 0.75 per step, so their tail is < 4x the last
    const TOL: f64 = f64::EPSILON / 16.0;

    let m = n.ceil() + 3.0;
    let k = m - n;
    let sx = scale * x;
    let t0 = k / (sx + (sx * sx + 2.0 * scale * k).sqrt());
    let (a, b) = (scale * t0 * t0, 2.0 * sx * t0);

    // the integrands for v and v + 1, relative to those at t0
    let integrands = |u: f64| {
        let e = u.exp();
        let g = (k * u - a * (e * e - 1.0) - b * (e - 1.0)).exp();
        (g, g / e)
    };

    // their sums over u = 0, H, 2H, ... and u = -H, -2H, ..., each until the terms are negligible
    let mut s = (0.0, 0.0);
    for (i0, du) in [(0, H), (1, -H)] {
        for i in i0.. {
            let (g0, g1) = integrands(f64::from(i) * du);
            s = (s.0 + g0, s.1 + g1);
            if g0 < TOL * s.0 && g1 < TOL * s.1 {
                break;
            }
        }
    }

    // y_v and y_{v+1} for v = -k, and then the recurrence up to v = n
    let c = H * t0.powf(k) * (-a - b).exp() / gamma(k);
    let y = (c * s.0, c * s.1 * (k - 1.0) / t0);
    let (_, yn) = (1..m as u32).rev().fold(y, |(y0, y1), j| {
        let v = n - f64::from(j);
        (y1, 2.0 * scale * (x * y1 - v * y0))
    });
    yn
}

const MAX_HERMITE_RETRY_DEGREE: u32 = 1024;

// Sum the fractional-degree Kummer series (DLMF 13.2.42) in double-double.
#[cold]
fn hermite_series(x: f64, n: f64, scale: f64) -> Option<f64> {
    let z = Dd::new(2.0 * scale * x) * x;
    // The forward recurrence is well conditioned beyond the positive turning point.
    if x > 0.0 && z.hi >= 4.0 * n + 2.0 {
        return None;
    }

    let a = Dd::new(-0.5 * n);
    let rgamma = |g: Dd| Some(ln_abs_gamma_ratio_dd([], [g])?.exp() * crate::gammasgn(g.hi));
    let mut term = rgamma(a + 0.5)?;
    let mut next = rgamma(a)? * Dd::new(4.0 * scale).sqrt() * -x;
    let mut sum = Dd::ZERO;
    let mut total = 0.0;
    let mut k = 0.0;
    let tail_start = n.max(z.hi);
    loop {
        sum = sum + term;
        total += term.hi.abs();
        if !total.is_finite() {
            return None;
        }
        // Bound both tails by a geometric series once their ratios are below z / (k + 2).
        let roundoff = (k + 1.0) * EPSILON_SQ * total;
        let tolerance = f64::EPSILON * sum.hi.abs();
        if k >= tail_start
            && (term.hi.abs() + next.hi.abs()) * (k + 2.0)
                <= (k + 2.0 - z.hi) * tolerance.max(roundoff)
        {
            return (roundoff <= 16.0 * tolerance).then(|| SQRT_PI * (scale * n).exp2() * sum.hi);
        }
        // The divisor is an exact integer. One quotient correction suffices.
        let num = term * (Dd::new(k) - n) * z;
        let den = (k + 1.0) * (k + 2.0);
        let q = num.hi / den;
        let (p, err) = two_prod(q, den);
        let (hi, lo) = quick_two_sum(q, ((num.hi - p) + (num.lo - err)) / den);
        (term, next) = (next, dd(hi, lo));
        k += 1.0;
    }
}

// Recur in negative integer degree at -x using the parabolic cylinder U
// recurrence (DLMF 12.8.1) and its degree -1 seed (DLMF 12.7.5). Both Hermite
// seeds share exp(scale*x²), and powers of two keep the recurrence away from underflow.
#[cold]
fn hermite_negative_integer(x: f64, degree: u32, scale: f64) -> f64 {
    const OVERFLOW_X: f64 = 128.0;
    const SHIFT: i32 = 512;
    const RESCALE: f64 = pow2(SHIFT);

    if x >= OVERFLOW_X {
        // Degree -1 exceeds 0.8 exp(x²/2); each further step retains at least
        // x/k >= 1/8 of the latest value. Even 1023 such steps force overflow.
        return f64::INFINITY;
    }
    // Below OVERFLOW_X, the recurrence can grow by at most exp(x+1) between
    // rescalings: each step grows the larger term by at most max(1, (x+1)/k).
    let exponent = Dd::new(scale * x) * x;
    let power = (exponent.hi / LN_2).round();
    let (mut previous, mut current) =
        ((-exponent.hi).exp(), (0.5 * SQRT_PI / scale.sqrt()) * crate::erfc(-scale.sqrt() * x));
    let mut shift = 0;
    for k in 1..degree {
        let k = f64::from(k);
        let next = (x / k).mul_add(current, previous / (2.0 * scale * k));
        (previous, current) = (current, next);
        if previous.max(current) < 1.0 / RESCALE {
            previous *= RESCALE;
            current *= RESCALE;
            shift -= SHIFT;
        }
    }
    let residual = f64::from(exponent - Dd::LN_2 * power);
    ldexp_f64(current * residual.exp(), power as i32 + shift)
}

// Unlike in xsf, evaluate the negative fractional degree using its odd Kummer term.
#[cold]
fn hermite_negative_fractional(x: f64, p: f64, scale: f64) -> Option<f64> {
    // The Kummer estimate allows 128 eps of relative error. Reserve additional
    // room for rounding the parameters, gamma prefactor and final arithmetic.
    const OVERFLOW_MARGIN: f64 = 256.0 * f64::EPSILON;

    let exponent = Dd::new(scale * x) * x;
    if exponent.hi >= 1500.0 {
        // The beta integral on [0, 1/z] bounds the correction below by
        // p exp(z)/(e π √z), which overflows even for p = 2^-1074.
        return Some(f64::INFINITY);
    }
    let z = exponent.hi;
    let power = (z / LN_2).round() as i32;
    let residual = f64::from(exponent - Dd::LN_2 * f64::from(power));
    let factor = crate::xsf::chgm_neg_x_asymptotic(-z, 1.0 - 0.5 * p, 1.5)?;
    let (mantissa, exponent_p) = frexp_f64(p);
    let w = 2.0 * scale.sqrt() * x;
    let coefficient = SQRT_PI * (-scale * p).exp2() * w * crate::rgamma(1.0 + 0.5 * p) * factor;
    let mantissa = mantissa * coefficient * residual.exp();
    let exp2 = exponent_p + power;
    let [lo, hi] =
        [1.0 - OVERFLOW_MARGIN, 1.0 + OVERFLOW_MARGIN].map(|f| ldexp_f64(mantissa * f, exp2));
    if lo.is_finite() != hi.is_finite() {
        return None;
    }
    let odd = ldexp_f64(mantissa, exp2);
    // The same lower bound forces p < 2^-670 if odd < 2^54, so the positive
    // side rounds to 1. For larger odd, adding any value in [0, 1] rounds away.
    Some(1.0 + odd)
}

#[inline]
fn eval_hermite_impl(x: f64, n: f64, scale: f64) -> f64 {
    if x.is_nan() || n.is_nan() {
        f64::NAN
    } else if n == 0.0 {
        1.0
    } else if x.is_zero() {
        if n < 0.0 || (n.is_finite() && n % 2.0 != 1.0) {
            SQRT_PI * (scale * n).exp2() / gamma(0.5 - 0.5 * n)
        } else {
            0.0
        }
    } else if (0.0..MAXGAM).contains(&n)
        && n.fract() != 0.0
        && scale * x * x <= MAXLOG / 2.0
        && let Some(h) = hermite_series(x, n, scale)
    {
        h
    } else if x.is_sign_negative() && n.is_finite() && (n < 0.0 || n.fract() != 0.0) {
        // For x < 0, the `hypu` formula below only holds for integer n >= 0, where H_n has the
        // parity (-1)^n, so otherwise use the two Kummer M terms of U(-n/2, 1/2, x^2)
        // (DLMF 13.2.42), with |x| -> x:
        //
        // H_n(x) = 2^n sqrt(pi) [M(-n/2, 1/2, x^2) / Gamma((1-n)/2)
        //                        - 2x M((1-n)/2, 3/2, x^2) / Gamma(-n/2)]
        //
        // For x > 0 these terms cancel (H_n(x) ~ (2x)^n, while both terms grow like e^(x^2)),
        // which is why `hypu` is used there.
        let z = scale * x * x;
        if z.is_infinite() && n.abs() <= x.abs() {
            // Both terms are infinite where x^2 overflows, so use the sign of their sum for
            // x -> -inf, which requires |n| << x^2 (DLMF 13.7.1):
            //
            // H_n(x) ~ sqrt(pi) e^(x^2) |x|^(-n-1) / Gamma(-n)
            return crate::gammasgn(-n) * f64::INFINITY;
        }
        if n <= -1.0 {
            // Both terms are positive and can overflow before the 1 / Γ factors bring them
            // back, so use Kummer's M(a, b, z) = e^z M(b - a, b, -z) (DLMF 13.2.39), and apply
            // e^z last, in two halves since it can overflow while the result does not. Only for
            // n <= -1, since a = (1 + n) / 2 would round away a tiny n.
            let (g0, g1) = (0.5 - 0.5 * n, -0.5 * n);
            let (k0, k1) =
                (crate::hyp1f1(0.5 + 0.5 * n, 0.5, -z), crate::hyp1f1(1.0 + 0.5 * n, 1.5, -z));
            let w = 2.0 * scale.sqrt() * x.abs();
            if g0 < MAXGAM {
                let e = (0.5 * z).exp();
                let c = SQRT_PI * (k0 * crate::rgamma(g0) + w * k1 * crate::rgamma(g1));
                let f = (scale * n).exp2() * e;
                let h = c * f;
                let h = if h < f64::MIN_POSITIVE {
                    c * (f * e)
                } else {
                    h * e
                };
                if h.is_finite() && h > f64::MIN_POSITIVE {
                    return h;
                }
            }
            // 1 / Γ or e^z would over- or underflow, so use logarithms, at the cost of a
            // relative error of about eps times the exponent
            let l0 = k0.ln() - crate::gammaln(g0);
            let l1 = w.ln() + k1.ln() - crate::gammaln(g1);
            let l = l0.max(l1);
            let sum = (l0 - l).exp() + (l1 - l).exp();
            let h = (0.5 * LN_PI + scale * n * LN_2 + z + l + sum.ln()).exp();
            // Unlike in xsf, retry an indeterminate Kummer result: at negative integer
            // degrees with a bounded positive recurrence, else by the scaled parabolic
            // cylinder function.
            if !h.is_nan() {
                return h;
            }
            if n >= -f64::from(MAX_HERMITE_RETRY_DEGREE) && n.fract() == 0.0 {
                return hermite_negative_integer(-x, (-n) as u32, scale);
            }
            let p = -n;
            // It overflows where the integral over [√z, √z + 1] bounds it from
            // below, with Γ(p) ≤ p^p; half of z pays for the normalization.
            return if 0.5 * (scale * x) * (x / p) > p.ln().max((MAXLOG + 1.0) / p) {
                f64::INFINITY
            } else {
                crate::xsf::hermite_from_pbdv(n, x, scale).unwrap_or(h)
            };
        }
        let m0 = crate::hyp1f1(-0.5 * n, 0.5, z) * crate::rgamma(0.5 - 0.5 * n);
        let m1 = crate::hyp1f1(0.5 - 0.5 * n, 1.5, z) * crate::rgamma(-0.5 * n);
        let h = SQRT_PI * (scale * n).exp2() * (m0 - 2.0 * scale.sqrt() * x * m1);
        // Unlike in xsf, retry when the Kummer terms overflow before their coefficients.
        if n < 0.0 && !h.is_finite() && z >= 512.0 {
            return hermite_negative_fractional(-x, -n, scale).unwrap_or(h);
        }
        h
    } else {
        // For non-integer n > 0 and x > 0 (which xsf and SciPy don't support), use `hermite_rec`,
        // since `hypu` below has relative errors of up to 1e-6 there.
        if (0.0..1e4).contains(&x) && (0.0..1e3).contains(&n) && n.fract() != 0.0 {
            let h = hermite_rec(x, n, scale);
            if h.is_finite() {
                return h;
            }
        }
        let c = if x.is_sign_positive() {
            (scale * n).exp2()
        } else {
            // only for integer n >= 0, where H_n(-x) = (-1)^n H_n(x), or infinite n
            (-2.0 * scale.sqrt()).powf(n)
        };
        c * crate::hypu(-0.5 * n, 0.5, scale * x * x)
    }
}

/// Real point input for the Hermite polynomial evaluators.
pub trait HermiteArg<N>: sealed::PointInput {
    /// Polynomial value or values at the supplied points.
    type Output;

    fn eval_hermite_he(self, n: N) -> Self::Output;
    fn eval_hermite_h(self, n: N) -> Self::Output;
}

impl HermiteArg<f64> for f64 {
    type Output = Self;

    #[inline]
    fn eval_hermite_he(self, n: f64) -> f64 {
        eval_hermite_impl(self, n, 0.5)
    }

    #[inline]
    fn eval_hermite_h(self, n: f64) -> f64 {
        eval_hermite_impl(self, n, 1.0)
    }
}

impl HermiteArg<u32> for f64 {
    type Output = Self;

    /// Corresponds to `xsf::detail::eval_hermitenorm`
    #[inline]
    fn eval_hermite_he(self, n: u32) -> f64 {
        hermite_integer::<false>(n, self)
    }

    /// Corresponds to `xsf::detail::eval_hermite`
    #[inline]
    fn eval_hermite_h(self, n: u32) -> f64 {
        hermite_integer::<true>(n, self)
    }
}

/// `scale He_n(sqrt(2) x)` if `PHYSICISTS`, else `He_n(x)`, or `None` if one is NaN, e.g. by
/// overflow
#[inline]
fn hermite_recurrence<const PHYSICISTS: bool, const L: usize>(
    n: u32,
    scale: f64,
    x: [f64; L],
) -> Option<[f64; L]> {
    // A NaN bypasses the recurrence, except where a few steps pass it on.
    let bypass = !(1..=32).contains(&n) && x.iter().any(|x| x.is_nan());
    let steps = if bypass { 0 } else { n };
    let y = if PHYSICISTS { x.map(|x| SQRT_2 * x) } else { x };
    let (mut y1, mut y2) = ([1.0; L], [0.0; L]);
    for k in (1..=steps).rev() {
        let k = f64::from(k);
        (y1, y2) = (array::from_fn(|i| y[i] * y1[i] - k * y2[i]), y1);
    }
    let p = if PHYSICISTS {
        y1.map(|y| scale * y)
    } else {
        y1
    };
    let nan = p.iter().fold(bypass, |nan, p| nan | p.is_nan());
    (!nan).then_some(p)
}

#[inline]
fn hermite_integer<const PHYSICISTS: bool>(n: u32, x: f64) -> f64 {
    let scale = (f64::from(n) / 2.0).exp2();
    match hermite_recurrence::<PHYSICISTS, 1>(n, scale, [x]) {
        Some([p]) => p,
        None => hermite_rescaled::<PHYSICISTS>(n, x),
    }
}

/// `hermite_integer` where the recurrence gives NaN, by `H_(k+1) = 2x H_k - 2k H_(k-1)` and
/// `He_(k+1) = x He_k - k He_(k-1)` (DLMF 18.9.1-2)
#[cold]
#[inline(never)]
fn hermite_rescaled<const PHYSICISTS: bool>(n: u32, x: f64) -> f64 {
    let scale = if PHYSICISTS { 1.0 } else { 0.5 };
    let t = scale * x;
    // x / 2 underflows, while the values at large odd degrees don't
    if t == 0.0 && x != 0.0 {
        return f64::NAN;
    }
    rescaled_recurrence(Dd::new(t), n, 0.0, |k| 2.0 * scale * k)
}

#[inline]
fn hermite_batch<const PHYSICISTS: bool, B: PointBuffer>(n: u32, points: &mut B) {
    let scale = (f64::from(n) / 2.0).exp2();
    let block = |x| hermite_recurrence::<PHYSICISTS, POINT_BLOCK_LEN>(n, scale, x);
    eval_point_blocks(points.as_mut(), block, |x| hermite_integer::<PHYSICISTS>(n, x));
}

impl<Z: sealed::RealPointInput> HermiteArg<u32> for Z {
    type Output = Z::Buffer;

    #[inline]
    fn eval_hermite_he(self, n: u32) -> Self::Output {
        self.with_buffer(|points| hermite_batch::<false, _>(n, points))
    }

    #[inline]
    fn eval_hermite_h(self, n: u32) -> Self::Output {
        self.with_buffer(|points| hermite_batch::<true, _>(n, points))
    }
}

/// Probabilists' (normalized) Hermite polynomial $He_n(x)$
///
/// For `u32` degrees, accepts `[f64; L]` arrays and `&[f64]` slices, returning `[f64; L]` and
/// `Vec<f64>`, respectively, in input order.
///
/// Corresponds to [`scipy.special.eval_hermitenorm`][docs], and `xsf::eval_hermitenorm`, but also
/// supports negative and non-integer $n$.
///
/// `n` can be either `u32` or `f64`.
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.eval_hermitenorm.html
///
/// # Definition
///
/// For nonnegative integer $n$ [^DLMF-he] [^DLMF-h],
///
/// $$
/// He_n(x) = 2^{-n/2} H_n(x / \sqrt{2})
///   = x^n \\, {}_2F_0\left[-\frac{n}{2}, -\frac{n - 1}{2} \middle| -\frac{2}{x^2}\right]
/// $$
///
/// extended to other real $n$ by $He_n(x) = e^{x^2 / 4} D_n(x)$ with the parabolic cylinder
/// function $D_n$ [^DLMF-pc].
///
/// # See also
/// - [`eval_hermite_h`]: Physicists' Hermite polynomial $H_n$
///
/// [^DLMF-he]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.7.E11>.
///
/// [^DLMF-h]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.5.E13>.
///
/// [^DLMF-pc]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/12.7.E2>.
#[doc(alias = "eval_hermitenorm")]
#[inline]
pub fn eval_hermite_he<N, Z: HermiteArg<N>>(n: N, x: Z) -> Z::Output {
    x.eval_hermite_he(n)
}

/// Physicists' Hermite polynomial $H_n(x)$
///
/// For `u32` degrees, accepts `[f64; L]` arrays and `&[f64]` slices, returning `[f64; L]` and
/// `Vec<f64>`, respectively, in input order.
///
/// Corresponds to [`scipy.special.eval_hermite`][docs], and `xsf::eval_hermite`, but also supports
/// negative and non-integer $n$.
///
/// `n` can be either `u32` or `f64`.
///
/// [docs]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.eval_hermite.html
///
/// # Definition
///
/// For nonnegative integer $n$ [^DLMF-h],
///
/// $$
/// H_n(x) = (2x)^n \\,
///   {}_2F_0\left[-\frac{n}{2}, -\frac{n - 1}{2} \middle| -\frac{1}{x^2}\right]
/// $$
///
/// extended to other real $n$ by $H_n(x) = 2^{n/2} e^{x^2 / 2} D_n(\sqrt{2} x)$ with the parabolic
/// cylinder function $D_n$ [^DLMF-pc].
///
/// # See also
/// - [`eval_hermite_he`]: Probabilists' (normalized) Hermite polynomial $He_n$
///
/// [^DLMF-h]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.5.E13>.
///
/// [^DLMF-pc]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/12.7.E2>.
#[doc(alias = "eval_hermite")]
#[inline]
pub fn eval_hermite_h<N, Z: HermiteArg<N>>(n: N, x: Z) -> Z::Output {
    x.eval_hermite_h(n)
}
