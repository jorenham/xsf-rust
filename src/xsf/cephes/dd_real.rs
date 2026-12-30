//! The subset of `xsf/cephes/dd_real.h` (scipy/xsf@313be90) that is needed by the complex `log1p`,
//! `smirnov`, and `iv_ratio_c`.
//!
//! The parts of the qd double-double floating point package used in SciPy have been reworked in a
//! more modern C++ style using operator overloading. Original header:
//!
//! > This work was supported by the Director, Office of Science, Division of Mathematical,
//! > Information, and Computational Sciences of the U.S. Department of Energy under contract
//! > numbers DE-AC03-76SF00098 and DE-AC02-05CH11231.
//! >
//! > Copyright (c) 2003-2009, The Regents of the University of California, through Lawrence
//! > Berkeley National Laboratory (subject to receipt of any required approvals from U.S. Dept.
//! > of Energy) All rights reserved.
//! >
//! > By downloading or using this software you are agreeing to the modified BSD license
//! > "BSD-LBNL-License.doc" (see LICENSE.txt).
//!
//! Double-double precision (>= 106-bit significand) floating point arithmetic package based on
//! David Bailey's Fortran-90 double-double package, with some changes, by Yozo Hida. This code was
//! taken from v2.3.18 of the qd package.
//!
//! The C++ code uses `volatile` to prevent compilers from reassociating these error-free
//! transformations; Rust never reassociates or contracts floating point operations, so that's not
//! needed here. Note that the error terms of the products are only exact if they don't underflow.

use core::cmp::Ordering;
use core::f64::consts::{E as E_HI, FRAC_2_PI, FRAC_PI_2, FRAC_PI_4, LN_2, SQRT_2};
use core::ops::{Add, Div, Mul, Neg, Sub};

use crate::consts::{DENORM_MIN, EGAMMA, LN_PI, LN_SQRT_TAU, MIN_SUBNORMAL_EXP};
use crate::utils::pow2;

/*************************************************************************
 * The basic routines taking double arguments, returning 1 (or 2) doubles
 *************************************************************************/

/// Computes fl(a+b) and err(a+b).  Assumes |a| >= |b|.
#[inline]
pub(crate) fn quick_two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let c = s - a;
    (s, b - c)
}

/// Computes fl(a+b) and err(a+b).
#[inline]
pub(crate) fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let c = s - a;
    let d = b - c;
    let e = s - c;
    (s, (a - e) + d)
}

/// Computes fl(a*b) and err(a*b).
#[inline]
pub(crate) fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    (p, a.mul_add(b, -p))
}

/// Splits a finite value below 2^1023 into its leading 26 bits and the exact remainder.
#[inline]
pub(crate) fn split(x: f64) -> (f64, f64) {
    // Round away the low ceil(53/2) bits, leaving an exact low part.
    const LOW: u64 = (1 << 27) - 1;
    let hi = f64::from_bits((x.to_bits() + (1 << 26)) & !LOW);
    (hi, x - hi)
}

/// Returns the rounded product and exact residual for zero or normal operands of magnitude
/// below 2^1023, with each nonzero exact product in [2^-968, 2^1022) in magnitude.
#[inline]
pub(crate) fn two_prod_split(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    let (ah, al) = split(a);
    let (bh, bl) = split(b);
    (p, al * bl - (((p - ah * bh) - al * bh) - ah * bl))
}

/// Computes fl(a*a) and err(a*a).  Faster than the above method.
#[inline]
fn two_sqr(a: f64) -> (f64, f64) {
    let p = a * a;
    (p, a.mul_add(a, -p))
}

/// `std::ldexp`, i.e. `x * 2^n` without intermediate overflow or double rounding (as in musl).
pub(crate) fn ldexp_f64(x: f64, mut n: i32) -> f64 {
    const P1023: f64 = pow2(1023);
    const M969: f64 = pow2(53 - 1022);

    let mut y = x;
    if n > 1023 {
        y *= P1023;
        n -= 1023;
        if n > 1023 {
            y *= P1023;
            n -= 1023;
            n = n.min(1023);
        }
    } else if n < -1022 {
        // make sure the final n < -53 to avoid double rounding in the subnormal range
        y *= M969;
        n += 1022 - 53;
        if n < -1022 {
            y *= M969;
            n += 1022 - 53;
            n = n.max(-1022);
        }
    }
    y * f64::from_bits(((0x3ff + n) as u64) << 52)
}

/// `std::frexp`, i.e. `(m, e)` such that `x = m * 2^e` with `0.5 <= |m| < 1` (as in glibc).
pub(crate) fn frexp_f64(x: f64) -> (f64, i32) {
    let bits = x.to_bits();
    let ee = ((bits >> 52) & 0x7ff) as i32;
    if ee == 0 {
        if x == 0.0 {
            return (x, 0);
        }
        // subnormal
        let (m, e) = frexp_f64(x * const { pow2(64) });
        return (m, e - 64);
    }
    if ee == 0x7ff {
        // inf or nan
        return (x, 0);
    }
    let m = f64::from_bits((bits & 0x800f_ffff_ffff_ffff) | 0x3fe0_0000_0000_0000);
    (m, ee - 0x3fe)
}

#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct DoubleDouble {
    pub(crate) hi: f64,
    pub(crate) lo: f64,
}

#[inline]
pub(crate) const fn dd(hi: f64, lo: f64) -> DoubleDouble {
    DoubleDouble { hi, lo }
}

impl DoubleDouble {
    /// Scale by 2^e and round once, using the low word for subnormal rounding.
    pub(crate) fn ldexp_rounded(self, e: i32) -> f64 {
        let v = ldexp_f64(self.hi, e);
        if v.abs() <= f64::MIN_POSITIVE {
            self.ldexp(e - MIN_SUBNORMAL_EXP).round_subnormal_units()
        } else {
            v
        }
    }

    /// Scale by the smallest subnormal, using the low part at halfway points.
    pub(crate) fn round_subnormal_units(self) -> f64 {
        let high = self.hi;
        let rounded = if high.fract().abs() == 0.5 && self.lo != 0.0 {
            (high + 0.5_f64.copysign(self.lo)).copysign(high)
        } else {
            high
        };
        rounded * DENORM_MIN
    }

    pub(crate) const ONE: Self = Self::new(1.0);
    pub(crate) const ZERO: Self = Self::new(0.0);

    #[inline]
    pub(crate) const fn new(high: f64) -> Self {
        dd(high, 0.0)
    }

    /// The largest `k` that [`Self::recip_small`] accepts
    pub(crate) const RECIP_SMALL_MAX: u32 = 1024;

    /// `1/k` for small positive integers. Through `RECIP_SMALL_MAX`, `hi` is a multiple of `2^-62`,
    /// so the residual of `k * hi` is exact in integer arithmetic.
    pub(crate) const fn recip_small(k: u32) -> Self {
        const SCALE: i64 = 1 << 62;
        assert!(k > 0 && k <= Self::RECIP_SMALL_MAX);
        let hi = 1.0 / k as f64;
        let rem = SCALE - (hi * SCALE as f64) as i64 * k as i64;
        dd(hi, rem as f64 / SCALE as f64 * hi)
    }
}

impl From<f64> for DoubleDouble {
    #[inline]
    fn from(x: f64) -> Self {
        Self::new(x)
    }
}

impl From<DoubleDouble> for f64 {
    #[inline]
    fn from(x: DoubleDouble) -> Self {
        x.hi
    }
}

// Arithmetic operations

impl Neg for DoubleDouble {
    type Output = Self;

    #[inline]
    fn neg(self) -> Self {
        dd(-self.hi, -self.lo)
    }
}

impl Add for DoubleDouble {
    type Output = Self;

    #[inline]
    fn add(self, rhs: Self) -> Self {
        /* This one satisfies IEEE style error bound,
        due to K. Briggs and W. Kahan.                   */
        let (mut s1, mut s2) = two_sum(self.hi, rhs.hi);
        let (t1, t2) = two_sum(self.lo, rhs.lo);
        s2 += t1;
        (s1, s2) = quick_two_sum(s1, s2);
        s2 += t2;
        (s1, s2) = quick_two_sum(s1, s2);
        dd(s1, s2)
    }
}

impl Add<f64> for DoubleDouble {
    type Output = Self;

    #[inline]
    fn add(self, rhs: f64) -> Self {
        let (mut s1, mut s2) = two_sum(self.hi, rhs);
        s2 += self.lo;
        (s1, s2) = quick_two_sum(s1, s2);
        dd(s1, s2)
    }
}

impl Sub for DoubleDouble {
    type Output = Self;

    #[inline]
    fn sub(self, rhs: Self) -> Self {
        self + (-rhs)
    }
}

impl Sub<f64> for DoubleDouble {
    type Output = Self;

    #[inline]
    fn sub(self, rhs: f64) -> Self {
        let (mut s1, mut s2) = two_sum(self.hi, -rhs);
        s2 += self.lo;
        (s1, s2) = quick_two_sum(s1, s2);
        dd(s1, s2)
    }
}

impl Sub<DoubleDouble> for f64 {
    type Output = DoubleDouble;

    #[inline]
    fn sub(self, rhs: DoubleDouble) -> DoubleDouble {
        let (mut s1, mut s2) = two_sum(self, -rhs.hi);
        s2 -= rhs.lo;
        (s1, s2) = quick_two_sum(s1, s2);
        dd(s1, s2)
    }
}

impl Mul for DoubleDouble {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: Self) -> Self {
        let (mut p1, mut p2) = two_prod(self.hi, rhs.hi);
        p2 += self.hi * rhs.lo + self.lo * rhs.hi;
        (p1, p2) = quick_two_sum(p1, p2);
        dd(p1, p2)
    }
}

impl Mul<f64> for DoubleDouble {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: f64) -> Self {
        let (p1, e1) = two_prod(self.hi, rhs);
        let (p2, e2) = two_prod(self.lo, rhs);
        let (p1, e1) = quick_two_sum(p1, e2 + p2 + e1);
        dd(p1, e1)
    }
}

impl Mul<DoubleDouble> for f64 {
    type Output = DoubleDouble;

    #[inline]
    fn mul(self, rhs: DoubleDouble) -> DoubleDouble {
        let (p1, e1) = two_prod(self, rhs.hi);
        let (p2, e2) = two_prod(self, rhs.lo);
        let (p1, e1) = quick_two_sum(p1, e2 + p2 + e1);
        dd(p1, e1)
    }
}

impl Div for DoubleDouble {
    type Output = Self;

    #[inline]
    fn div(self, rhs: Self) -> Self {
        let mut q1 = self.hi / rhs.hi; /* approximate quotient */

        let mut r = self - rhs * q1;

        let mut q2 = r.hi / rhs.hi;
        r = r - rhs * q2;

        let q3 = r.hi / rhs.hi;

        (q1, q2) = quick_two_sum(q1, q2);
        dd(q1, q2) + q3
    }
}

impl Div<f64> for DoubleDouble {
    type Output = Self;

    #[inline]
    fn div(self, rhs: f64) -> Self {
        self / Self::new(rhs)
    }
}

impl Div<DoubleDouble> for f64 {
    type Output = DoubleDouble;

    #[inline]
    fn div(self, rhs: DoubleDouble) -> DoubleDouble {
        DoubleDouble::new(self) / rhs
    }
}

impl PartialEq for DoubleDouble {
    #[inline]
    fn eq(&self, rhs: &Self) -> bool {
        self.hi == rhs.hi && self.lo == rhs.lo
    }
}

impl PartialEq<f64> for DoubleDouble {
    #[inline]
    fn eq(&self, rhs: &f64) -> bool {
        self.hi == *rhs && self.lo == 0.0
    }
}

// Like the C++ `operator<` and `operator<=`, the low words are compared if the high words are
// neither `<` nor `>`, i.e. also if one of them is NaN.

impl PartialOrd for DoubleDouble {
    #[inline]
    fn partial_cmp(&self, rhs: &Self) -> Option<Ordering> {
        if self.hi < rhs.hi {
            Some(Ordering::Less)
        } else if self.hi > rhs.hi {
            Some(Ordering::Greater)
        } else {
            self.lo.partial_cmp(&rhs.lo)
        }
    }
}

impl PartialOrd<f64> for DoubleDouble {
    #[inline]
    fn partial_cmp(&self, rhs: &f64) -> Option<Ordering> {
        if self.hi < *rhs {
            Some(Ordering::Less)
        } else if self.hi > *rhs {
            Some(Ordering::Greater)
        } else {
            self.lo.partial_cmp(&0.0)
        }
    }
}

// Math functions

impl DoubleDouble {
    #[inline]
    pub(crate) const fn mul_pwr2(self, rhs: f64) -> Self {
        /* double-double * double,  where double is a power of 2. */
        dd(self.hi * rhs, self.lo * rhs)
    }

    #[inline]
    pub(crate) fn is_finite(self) -> bool {
        self.hi.is_finite()
    }

    /// Whether `self` is an integer
    #[inline]
    pub(crate) fn is_integer(self) -> bool {
        self.hi.fract() == 0.0 && self.lo.fract() == 0.0
    }

    /// Euclidean remainder of an integer-valued double-double for a positive modulus.
    pub(crate) fn integer_mod(self, modulus: i32) -> i32 {
        let m = f64::from(modulus);
        (self.hi % m + self.lo % m).rem_euclid(m) as i32
    }

    pub(crate) fn floor(self) -> Self {
        let mut hi = self.hi.floor();
        let mut lo = 0.0;

        if hi == self.hi {
            /* High word is integer already.  Round the low word. */
            lo = self.lo.floor();
            (hi, lo) = quick_two_sum(hi, lo);
        }

        dd(hi, lo)
    }

    #[inline]
    pub(crate) fn abs(self) -> Self {
        if self.hi < 0.0 { -self } else { self }
    }

    #[inline]
    pub(crate) fn fma(self, b: Self, c: Self) -> Self {
        // TODO: make an accurate fma
        self * b + c
    }

    /// The sum of the products of the pairs
    ///
    /// The products are accumulated by error-free transforms, with their corrections summed in
    /// `f64`, which takes fewer operations than adding the double-double products.
    pub(crate) fn dot(pairs: impl IntoIterator<Item = (Self, Self)>) -> Self {
        let (mut sum, mut low) = (0.0, 0.0);
        for (x, y) in pairs {
            let (p, e) = two_prod(x.hi, y.hi);
            let t;
            (sum, t) = two_sum(sum, p);
            low += t + (e + (x.hi * y.lo + x.lo * y.hi));
        }
        let (hi, lo) = two_sum(sum, low);
        dd(hi, lo)
    }

    #[inline]
    fn square(self) -> Self {
        let (p1, mut p2) = two_sqr(self.hi);
        p2 += 2.0 * self.hi * self.lo;
        p2 += self.lo * self.lo;
        let (s1, s2) = quick_two_sum(p1, p2);
        dd(s1, s2)
    }

    /// `sqrt(self)` for `self > 0`
    #[inline]
    pub(crate) fn sqrt(self) -> Self {
        let s = self.hi.sqrt();
        // (one Newton step)
        Self::new(s) + (self - Self::new(s) * s) / (2.0 * s)
    }

    /// `sqrt(self)` for `self > 0`, with one residual correction in binary64
    #[inline]
    pub(crate) fn quick_sqrt(self) -> Self {
        let s = self.hi.sqrt();
        let (p, err) = two_sqr(s);
        Self::new(s) + ((self.hi - p) - err + self.lo) / (2.0 * s)
    }

    /// `atan(self)` for `self >= 0`
    pub(crate) fn atan(self) -> Self {
        if self > 1.0 {
            Self::FRAC_PI_2 - (1.0 / self).atan()
        } else {
            // atan(t) = atan(t0) + atan(r), with t0 = j / 8 the multiple of 1/8 nearest to t
            let j = (8.0 * self.hi).round();
            let t0 = j / 8.0;
            let r = (self - t0) / (self * t0 + 1.0);
            let r2 = -r.square();
            let sum = Self::atan_tail(r2) * r2 + ATAN_LCM;
            ATAN_EIGHTHS[j as usize] + sum * r / ATAN_LCM
        }
    }

    #[inline]
    fn atan_tail(r2: Self) -> Self {
        // The tail of atan(r) / r through r^26 / 27, scaled by ATAN_LCM for exact coefficients.
        let mut sum = Self::ZERO;
        for n in (1..14).rev() {
            sum = sum * r2 + ATAN_LCM / f64::from(2 * n + 1);
        }
        sum
    }

    /// `self - atan(self)` for `|self| <= 1/16`.
    pub(crate) fn minus_atan_small(self) -> Self {
        let r2 = self.square();
        Self::atan_tail(-r2) * r2 * self / ATAN_LCM
    }

    /// `atan2(self, x)` for finite, scaled coordinates with magnitude at most 2.
    /// The larger magnitude must be normal unless both coordinates are zero.
    pub(crate) fn atan2(self, x: Self) -> Self {
        self.atan2_with(x, |n, d| (n / d).atan())
    }

    #[inline]
    fn atan2_with(self, x: Self, atan_ratio: impl Fn(Self, Self) -> Self) -> Self {
        let (a, b) = (x.abs(), self.abs());
        let angle = if b.hi == 0.0 {
            Self::ZERO
        } else if a.hi == 0.0 {
            Self::FRAC_PI_2
        } else if b > a {
            Self::FRAC_PI_2 - atan_ratio(a, b)
        } else {
            atan_ratio(b, a)
        };
        let angle = if x.hi.is_sign_negative() {
            2.0 * Self::FRAC_PI_2 - angle
        } else {
            angle
        };
        if self.hi.is_sign_negative() {
            -angle
        } else {
            angle
        }
    }

    /// `atan(self)` for `0 <= self <= 1`.
    fn atan_reduced(self) -> Self {
        const NEG_ONE_THIRD: DoubleDouble = dd(-1.0 / 3.0, -pow2(-54) / 3.0);
        let j = (8.0 * self.hi).round();
        let t0 = j / 8.0;
        let r = (self - t0).quick_div(self * Self::new(t0) + 1.0);
        let r2 = r.square();
        // For |r| <= 1/16, the f64 tail starts below 2^-22 and the remainder is below 2^-80.
        let tail = (2..=8)
            .rev()
            .fold(0.0, |s, k| 1.0 / f64::from(2 * k + 1) - r2.hi * s);
        let correction = r * r2 * NEG_ONE_THIRD + r.hi * r2.hi * r2.hi * tail;
        ATAN_EIGHTHS[j as usize] + (r + correction)
    }

    /// Unlike in xsf, return the rounded quotient and the residual before dividing again.
    #[inline]
    fn quotient_residual(self, rhs: Self) -> (f64, f64) {
        let q = self.hi / rhs.hi;
        let (p, err) = two_prod(q, rhs.hi);
        (q, (self.hi - p) + (self.lo - err - q * rhs.lo))
    }

    /// `self / rhs`, with one residual correction in binary64
    #[inline]
    pub(crate) fn quick_div(self, rhs: Self) -> Self {
        let (q, rem) = self.quotient_residual(rhs);
        Self::new(q) + rem / rhs.hi
    }

    /// `atan2(self, x)` for bounded finite inputs whose larger magnitude is normal.
    pub(crate) fn atan2_stirling(self, x: Self) -> Self {
        self.atan2_with(x, |n, d| n.quick_div(d).atan_reduced())
    }

    /// Unlike in xsf, reuse 1/|z|² from the bounded reciprocal Gamma expansion to correct atan2.
    #[inline]
    pub(crate) fn atan2_small(self, x: Self, inv_norm_sqr: f64) -> Self {
        self.atan2_with(x, |n, d| {
            // For q near n/d, atan(n/d) - atan(q) = (n - qd) d/|z|² + O((n/d - q)²).
            let (q, rem) = n.quotient_residual(d);
            let correction = rem * (d.hi * inv_norm_sqr);
            let j = (8.0 * q).round();
            let t0 = j / 8.0;
            // At |r| <= 1/16 the omitted term r^17/17 is below 3e-22 (DLMF 4.24.3).
            let r = (q - t0) / (1.0 + t0 * q);
            let square = r * r;
            let tail = (1..=7)
                .rev()
                .fold(0.0, |s, k| -s * square - 1.0 / f64::from(2 * k + 1));
            ATAN_EIGHTHS[j as usize] + dd(r, correction + r * square * tail)
        })
    }

    /// `(sin(self), cos(self))`
    pub(crate) fn sin_cos(self) -> (f64, f64) {
        let (s, c) = self.hi.sin_cos();
        let (sl, cl) = self.lo.sin_cos();
        (s * cl + c * sl, c * cl - s * sl)
    }

    #[inline]
    pub(crate) fn ldexp(self, expt: i32) -> Self {
        // float128 * (2.0 ^ expt)
        dd(ldexp_f64(self.hi, expt), ldexp_f64(self.lo, expt))
    }

    pub(crate) fn frexp(self) -> (Self, i32) {
        //    r"""return b and l s.t. 0.5<=|b|<1 and 2^l == a
        //    0.5<=|b[0]|<1.0 or |b[0]| == 1.0 and b[0]*b[1]<0
        //    """
        let (mut man, mut exponent) = frexp_f64(self.hi);
        let mut b1 = ldexp_f64(self.lo, -exponent);
        if man.abs() == 0.5 && man * b1 < 0.0 {
            man *= 2.0;
            b1 *= 2.0;
            exponent -= 1;
        }
        (dd(man, b1), exponent)
    }

    // Numeric limits

    pub(crate) const NAN: Self = dd(f64::NAN, f64::NAN);

    pub(crate) const INFINITY: Self = dd(f64::INFINITY, f64::INFINITY);

    // Math constants

    pub(crate) const E: Self = dd(E_HI, 1.445_646_891_729_250_2e-16);

    /// Euler's constant in double-double precision
    pub(crate) const EULER_GAMMA: Self = dd(EGAMMA, -4.942_915_152_430_645e-18);

    /// `ln(2)` in double-double precision
    pub(crate) const LN_2: Self = dd(LN_2, 2.319_046_813_846_299_6e-17);

    /// `sqrt(2)` in double-double precision
    pub(crate) const SQRT_2: Self = dd(SQRT_2, -9.667_293_313_452_913e-17);

    /// `ln(pi)` in double-double precision
    pub(crate) const LN_PI: Self = dd(LN_PI, 1.026_595_116_270_782_6e-17);

    /// `2 / pi` in double-double precision
    pub(crate) const FRAC_2_PI: Self = dd(FRAC_2_PI, -3.935_735_335_036_497e-17);

    /// `ln(2 pi) / 2` in double-double precision
    pub(crate) const LN_SQRT_TAU: Self = dd(LN_SQRT_TAU, -3.878_294_158_067_241_4e-17);

    /// `pi / 2` in double-double precision
    pub(crate) const FRAC_PI_2: Self = dd(FRAC_PI_2, 6.123_233_995_736_766e-17);

    /// `2 pi e` in double-double precision
    pub(crate) const TAU_E: Self = dd(17.079_468_445_347_135, -1.354_763_058_100_484_9e-15);
}

// Unlike in xsf, include 1/0! through 1/27! to share the table with the phase series.
/// 1/n! rounded to binary64, then the exact residual rounded to binary64.
#[rustfmt::skip]
pub(crate) const INV_FACT: [DoubleDouble; 28] = [
    DoubleDouble::ONE,
    DoubleDouble::ONE,
    DoubleDouble::new(0.5),
    dd(1.666_666_666_666_666_6e-1, 9.251_858_538_542_97e-18),
    dd(4.166_666_666_666_666_4e-2, 2.312_964_634_635_742_7e-18),
    dd(8.333_333_333_333_333e-3, 1.156_482_317_317_871_4e-19),
    dd(1.388_888_888_888_889e-3, -5.300_543_954_373_577e-20),
    dd(1.984_126_984_126_984e-4, 1.720_955_829_342_070_5e-22),
    dd(2.480_158_730_158_73e-5, 2.151_194_786_677_588_2e-23),
    dd(2.755_731_922_398_589_3e-6, -1.858_393_274_046_472e-22),
    dd(2.755_731_922_398_589e-7, 2.376_771_462_225_029_7e-23),
    dd(2.505_210_838_544_172e-8, -1.448_814_070_935_912e-24),
    dd(2.087_675_698_786_81e-9, -1.207_345_059_113_26e-25),
    dd(1.605_904_383_682_161_3e-10, 1.258_529_458_875_209_8e-26),
    dd(1.147_074_559_772_972_5e-11, 2.065_551_275_283_074_5e-28),
    dd(7.647_163_731_819_816e-13, 7.038_728_777_334_53e-30),
    dd(4.779_477_332_387_385e-14, 4.399_205_485_834_081e-31),
    dd(2.811_457_254_345_520_6e-15, 1.650_884_273_086_143_3e-31),
    dd(1.561_920_696_858_622_5e-16, 1.191_067_966_027_375_4e-32),
    dd(8.220_635_246_624_33e-18, 2.214_189_411_960_426_5e-34),
    dd(4.110_317_623_312_165e-19, 1.441_297_337_865_952_7e-36),
    dd(1.957_294_106_339_126_3e-20, -1.364_350_383_008_790_8e-36),
    dd(8.896_791_392_450_574e-22, -7.911_402_614_872_376e-38),
    dd(3.868_170_170_630_684e-23, -8.843_177_655_482_344e-40),
    dd(1.611_737_571_096_118_4e-24, -3.684_657_356_450_976_6e-41),
    dd(6.446_950_284_384_474e-26, -1.933_040_423_370_346_5e-42),
    dd(2.479_596_263_224_797_6e-27, -1.295_373_096_476_522_9e-43),
    dd(9.183_689_863_795_546e-29, 1.430_315_039_678_732_2e-45),
];

/// `atan(j / 8)` in double-double precision
#[rustfmt::skip]
const ATAN_EIGHTHS: [DoubleDouble; 9] = [
    dd(0.0, 0.0),
    dd(0.124_354_994_546_761_44, -3.125_324_142_453_938_3e-18),
    dd(0.244_978_663_126_864_14, 1.069_875_561_873_445_1e-17),
    dd(0.358_770_670_270_572_25, -2.462_381_558_263_863_5e-17),
    dd(0.463_647_609_000_806_1, 2.269_877_745_296_168_7e-17),
    dd(0.558_599_315_343_562_4, -5.455_630_548_591_626_4e-18),
    dd(0.643_501_108_793_284_4, 1.583_478_505_144_428_6e-17),
    dd(0.718_829_999_621_624_5, -2.147_838_844_445_698_3e-17),
    dd(FRAC_PI_4, 3.061_616_997_868_383e-17),
];
/// `lcm(1, 3, ..., 27)`
const ATAN_LCM: f64 = 5_019_589_575.0;
const EPS: f64 = 4.930_380_657_631_32e-32; // 2^-104

impl DoubleDouble {
    /// Mixed-precision exponential for `|self| <= ln(2)/2`. The first f64 term is below `2^-18` and
    /// the first omitted term below `2^-79` (DLMF 4.2.19).
    pub(crate) fn exp_reduced(self) -> Self {
        let tail = (6..18).rev().fold(0.0, |s, k| s * self.hi + INV_FACT[k].hi);
        (0..6)
            .rev()
            .fold(Self::new(tail), |s, k| s * self + INV_FACT[k])
    }

    /// Exponential.  Computes exp(x) in double-double precision.
    pub(crate) fn exp(self) -> Self {
        /* Strategy:  We first reduce the size of x by noting that

        exp(kr + m * log(2)) = 2^m * exp(r)^k

        where m and k are integers.  By choosing m appropriately
        we can make |kr| <= log(2) / 2 = 0.347.  Then exp(r) is
        evaluated using the familiar Taylor series.  Reducing the
        argument substantially speeds up the convergence.       */

        const K: f64 = 512.0;
        const INV_K: f64 = 1.0 / K;
        let mut i = 0;

        if self.hi <= -709.0 {
            return Self::ZERO;
        }

        if self.hi >= 709.0 {
            return Self::INFINITY;
        }

        if self == 0.0 {
            return Self::ONE;
        }

        if self == 1.0 {
            return Self::E;
        }

        let m = (self.hi / Self::LN_2.hi + 0.5).floor();
        let r = (self - Self::LN_2 * m).mul_pwr2(INV_K);

        let mut p = r.square();
        let mut s = r + p.mul_pwr2(0.5);
        p = p * r;
        let inv_fact = &INV_FACT[3..];
        let mut t = p * inv_fact[0];
        loop {
            s = s + t;
            p = p * r;
            i += 1;
            t = p * inv_fact[i];
            if !(f64::from(t).abs() > INV_K * EPS && i < 5) {
                break;
            }
        }

        s = s + t;

        for _ in 0..9 {
            s = s.mul_pwr2(2.0) + s.square();
        }
        s = s + 1.0;

        s.ldexp(m as i32)
    }

    /// Logarithm.  Computes log(x) in double-double precision.
    /// This is a natural logarithm (i.e., base e).
    pub(crate) fn log(self) -> Self {
        /* Strategy.  The Taylor series for log converges much more
        slowly than that of exp, due to the lack of the factorial
        term in the denominator.  Hence this routine instead tries
        to determine the root of the function

        f(x) = exp(x) - a

        using Newton iteration.  The iteration is given by

        x' = x - f(x)/f'(x)
        = x - (1 - a * exp(-x))
        = x + a * exp(-x) - 1.

        Only one iteration is needed, since Newton's iteration
        approximately doubles the number of digits per iteration. */

        if self == 1.0 {
            return Self::ZERO;
        }

        if self.hi <= 0.0 {
            return Self::NAN;
        }

        let mut x = Self::new(self.hi.ln()); /* Initial approximation */

        /* x = x + a * exp(-x) - 1.0; */
        x = x + self * (-x).exp() - 1.0;
        x
    }

    pub(crate) fn log1p(self) -> Self {
        if self.hi <= -1.0 {
            return -Self::INFINITY;
        }
        let la = self.hi.ln_1p();
        let elam1 = la.exp_m1();
        let mut ll = (self.lo / (1.0 + self.hi)).ln_1p();
        if self.hi > 0.0 {
            ll -= (elam1 - self.hi) / (elam1 + 1.0);
        }
        Self::new(la) + ll
    }
}

#[cfg(test)]
mod tests {
    use super::{DoubleDouble, dd};
    use crate::utils::pow2;

    #[test]
    fn test_tau_e() {
        // the product is accurate to a few units of 2^-104
        let tau_e = DoubleDouble::FRAC_PI_2.mul_pwr2(4.0) * DoubleDouble::E;
        assert_eq!(tau_e.hi, DoubleDouble::TAU_E.hi);
        assert!(
            (tau_e.lo - DoubleDouble::TAU_E.lo).abs()
                <= f64::EPSILON * DoubleDouble::TAU_E.lo.abs()
        );
    }

    #[test]
    fn test_dot() {
        let one = DoubleDouble::ONE;
        let third = one / 3.0;
        // exact where the high parts of the products cancel
        let x = dd(1.0, pow2(-80));
        let y = DoubleDouble::dot([(x, one), (-one, one)]);
        assert_eq!((y.hi, y.lo), (pow2(-80), 0.0));
        // as accurate as the sum of the products
        let pairs = [(third, third), (third * 7.0, -third), (x, third)];
        let sum = pairs
            .iter()
            .fold(DoubleDouble::ZERO, |s, &(a, b)| s + a * b);
        let y = DoubleDouble::dot(pairs);
        assert_eq!(y.hi, sum.hi);
        assert!((y - sum).hi.abs() <= pow2(-100) * sum.hi.abs());
    }

    #[test]
    fn test_quick_sqrt() {
        for (hi, lo) in [(2.0, 0.0), (3.0, 0.0), (1e-10, 0.0), (7e20, 0.0), (1.0, pow2(-54))] {
            let x = dd(hi, lo);
            let y = x.quick_sqrt();
            assert!((y * y - x).hi.abs() <= pow2(-103) * hi);
        }
    }

    #[test]
    fn test_atan() {
        let atan = |p: f64, q: f64| (DoubleDouble::new(p) / q).atan();
        // Machin-like formulas for π / 4
        for y in [
            atan(1.0, 1.0),
            atan(1.0, 2.0) + atan(1.0, 3.0),
            atan(3.0, 1.0) - atan(1.0, 2.0),
            atan(1.0, 3.0) * 2.0 + atan(1.0, 7.0),
            atan(1.0, 5.0) * 4.0 - atan(1.0, 239.0),
        ] {
            assert!((y * 2.0 - DoubleDouble::FRAC_PI_2).hi.abs() <= pow2(-104));
        }
        // references from mpmath
        for (p, q, hi, lo) in [
            (1.0, 1e3, 9.999_996_666_668_666e-4, 9.354_834_016_115_978e-20),
            (7.0, 10.0, 0.610_725_964_389_208_6, 5.222_355_941_934_75e-17),
        ] {
            let err = atan(p, q) - dd(hi, lo);
            assert!(err.hi.abs() <= pow2(-104) * hi);
        }
    }

    #[test]
    fn test_atan2() {
        let atan2 = |y, x| DoubleDouble::new(y).atan2(DoubleDouble::new(x));
        for (y, x, quadrant) in
            [(1.0, 1.0, 0.5), (1.0, -1.0, 1.5), (-1.0, -1.0, -1.5), (-1.0, 1.0, -0.5)]
        {
            let err = atan2(y, x) - quadrant * DoubleDouble::FRAC_PI_2;
            assert!(err.hi.abs() <= pow2(-103));
        }
        for y in [0.0_f64, -0.0] {
            for x in [1.0, 0.0, -0.0, -1.0] {
                assert_eq!(atan2(y, x).hi.to_bits(), y.atan2(x).to_bits());
            }
        }
        assert_eq!(atan2(1.0, -0.0), DoubleDouble::FRAC_PI_2);
        assert_eq!(atan2(-1.0, 0.0), -DoubleDouble::FRAC_PI_2);
    }

    #[test]
    fn test_recip_small() {
        for k in 1..=DoubleDouble::RECIP_SMALL_MAX {
            let err = DoubleDouble::recip_small(k) * f64::from(k) - DoubleDouble::ONE;
            assert!(err.hi.abs() <= pow2(-104), "{k}");
        }
    }

    #[test]
    fn test_cmp_nan_hi() {
        // like in C++, the low words are compared if the high words are unordered
        let nan = dd(f64::NAN, 0.0);
        assert!(nan <= DoubleDouble::ZERO);
        assert!(nan <= 0.0);
    }
}
