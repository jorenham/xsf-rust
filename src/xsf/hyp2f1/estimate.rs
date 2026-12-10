//! Cancellation and absolute error estimates for competing evaluations.

use super::HYP2F1_EPS;
use crate::utils::pow2;
use crate::xsf::c64::C64;
use crate::xsf::cephes::hyp2f1::HYP2F1_ETHRESH;
use core::ops::{Add, Sub};

/// The estimated cancellation `abs_sum / |sum|`, or infinity if NaN (e.g. if `sum` is NaN)
pub(super) fn cancellation(abs_sum: f64, sum: C64) -> f64 {
    let ratio = abs_sum / sum.norm();
    if ratio.is_nan() { f64::INFINITY } else { ratio }
}

/// A value with its estimated absolute error
#[derive(Clone, Copy)]
pub(super) struct Estimate<T = C64> {
    pub(super) value: T,
    pub(super) error: f64,
}

// A value whose only error is its final rounding to f64
impl From<C64> for Estimate<C64> {
    fn from(value: C64) -> Self {
        Self { value, error: 0.0 }
    }
}

/// The value with the error of its estimated roundoff
impl From<Cancelled> for Estimate<C64> {
    fn from(series: Cancelled) -> Self {
        Self {
            value: series.value,
            error: f64::EPSILON * series.cancellation * series.value.norm(),
        }
    }
}

impl<T: Add<Output = T>> Add for Estimate<T> {
    type Output = Self;

    fn add(self, other: Self) -> Self {
        Self {
            value: self.value + other.value,
            error: self.error + other.error,
        }
    }
}

impl<T: Sub<Output = T>> Sub for Estimate<T> {
    type Output = Self;

    fn sub(self, other: Self) -> Self {
        Self {
            value: self.value - other.value,
            error: self.error + other.error,
        }
    }
}

impl Estimate<f64> {
    // The value with an estimated absolute error of rel_error |value|
    pub(super) fn from_relative(value: f64, rel_error: f64) -> Self {
        Self {
            value,
            error: rel_error * value.abs(),
        }
    }
}

// Twice the error separates the candidates by the triangle inequality.
pub(super) fn separated(old: f64, new: f64, error: f64) -> bool {
    !old.is_finite() || (new - old).abs() > 2.0 * error.next_up()
}

pub(super) fn keep_close_component(old: f64, new: f64, error: f64) -> f64 {
    if separated(old, new, error) { new } else { old }
}

impl Estimate<C64> {
    pub(super) fn exceeds_endpoint_tolerance(self) -> bool {
        self.error > HYP2F1_ETHRESH * self.value.linf_norm()
    }

    // By the triangle inequality, the estimate is closer beyond twice its error.
    pub(super) fn keep_if_close(self, other: C64) -> C64 {
        if (self.value - other).norm() <= 2.0 * self.error {
            other
        } else {
            self.value
        }
    }

    // Transfer the bound to the returned value when a comparison keeps an earlier sum.
    pub(super) fn with_value(self, value: C64) -> Self {
        Self {
            value,
            error: self.error + (value - self.value).norm(),
        }
    }

    // Whether the estimate is finite with an estimated error below its magnitude.
    pub(super) fn resolved(&self) -> bool {
        self.value.is_finite() && self.error < self.value.linf_norm()
    }

    // Whether the estimate leaves at least half the significand.
    pub(super) fn accurate(&self) -> bool {
        self.value.is_finite() && self.error <= pow2(-26) * self.value.linf_norm()
    }
}

/// A `Cancelled` sum with its estimated absolute error
pub(super) struct Bounded {
    pub(super) series: Cancelled,
    pub(super) error: f64,
}

/// A value with its estimated cancellation
#[derive(Clone, Copy)]
pub(super) struct Cancelled {
    pub(super) value: C64,
    pub(super) cancellation: f64,
}

impl Cancelled {
    pub(super) fn exceeds_endpoint_tolerance(self) -> bool {
        self.cancellation * f64::EPSILON > HYP2F1_ETHRESH
    }

    /// Whether the estimated relative roundoff exceeds `HYP2F1_EPS`
    pub(super) fn is_lossy(self) -> bool {
        self.cancellation * f64::EPSILON > HYP2F1_EPS
    }

    /// Whether the estimated relative roundoff exceeds `CONTINUED_ROUNDOFF`
    pub(super) fn is_continued(self) -> bool {
        self.cancellation * f64::EPSILON > CONTINUED_ROUNDOFF
    }

    /// Whether to try `hyp2f1_continuation` for a 1/z sum: if lossy, but for the Pfaff transform
    /// (|1 - z| > 1) with Re z >= 1 only if `is_continued`
    pub(super) fn worth_continuing(self, z: C64) -> bool {
        self.is_lossy() && (self.is_continued() || z.re < 1.0 || (1.0 - z).norm() <= 1.0)
    }

    /// Whether the estimated relative roundoff is below sqrt(EPSILON)
    pub(super) fn is_accurate(self) -> bool {
        self.cancellation * f64::EPSILON < f64::EPSILON.sqrt()
    }

    /// Whether the estimated relative roundoff is at most `USABLE_ERROR`
    pub(super) fn is_usable(self) -> bool {
        self.cancellation * f64::EPSILON <= USABLE_ERROR
    }
}

/// The estimated relative roundoff of a series above which to try `hyp2f1_continuation`; below
/// it the continuation gains little accuracy at much more cost
pub(super) const CONTINUED_ROUNDOFF: f64 = 100.0 * HYP2F1_EPS;

/// The largest estimated relative error of a usable sum
pub(super) const USABLE_ERROR: f64 = 0.125;
