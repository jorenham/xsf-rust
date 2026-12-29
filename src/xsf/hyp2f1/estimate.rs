//! Cancellation and absolute error estimates for competing evaluations.

use core::ops::{Add, Sub};

use super::{C64, HYP2F1_EPS, c64, power};
use crate::consts::SQRT_EPSILON;
use crate::xsf::cephes::hyp2f1::HYP2F1_ETHRESH;
use crate::xsf::complex::Num;

/// The estimated cancellation `abs_sum / |sum|`, or infinity if NaN (e.g. if `sum` is NaN)
pub(super) fn cancellation(abs_sum: f64, sum: C64) -> f64 {
    let ratio = abs_sum / sum.norm();
    if ratio.is_nan() { f64::INFINITY } else { ratio }
}

/// A value with its estimated absolute error
#[derive(Clone, Copy, Default)]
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
    pub(super) fn ldexp(self, exponent: f64) -> Self {
        Self {
            value: self.value.ldexp(exponent as i32),
            error: power::ldexp_sat(self.error, exponent),
        }
    }

    pub(super) fn within_epsilon(value: C64) -> Self {
        let error = f64::EPSILON * value.norm();
        Self { value, error }
    }

    pub(super) fn relative_error(self) -> f64 {
        self.error / self.value.norm()
    }

    pub(super) fn exceeds_endpoint_tolerance(self) -> bool {
        self.error > HYP2F1_ETHRESH * self.value.linf_norm()
    }

    /// Whether the relative error may exceed `factor` times HYP2F1_ETHRESH, or is NaN
    pub(super) fn exceeds(self, factor: f64) -> bool {
        !(self.error <= factor * HYP2F1_ETHRESH * self.value.norm())
    }

    // By the triangle inequality, the estimate is closer beyond twice its error.
    pub(super) fn keep_if_close(self, other: C64) -> C64 {
        if (self.value - other).norm() <= 2.0 * self.error {
            other
        } else {
            self.value
        }
    }

    pub(super) fn keep_close_components(self, old: C64) -> C64 {
        c64(
            keep_close_component(old.re, self.value.re, self.error),
            keep_close_component(old.im, self.value.im, self.error),
        )
    }

    pub(super) fn with_close_components(self, old: C64) -> Self {
        self.with_value(self.keep_close_components(old))
    }

    /// The estimate, with the components of `old` within its error, or only those within rounding
    /// if the error of `old` is unknown
    pub(super) fn with_close(self, old: Self) -> Self {
        let error = if old.error.is_finite() {
            self.error
        } else {
            self.error.min(HYP2F1_EPS * self.value.norm())
        };
        self.with_value(Self { error, ..self }.keep_close_components(old.value))
    }

    pub(super) fn with_close_value(self, old: C64) -> Self {
        self.with_value(self.keep_if_close(old))
    }

    // Transfer the bound to the returned value when a comparison keeps an earlier sum.
    fn with_value(self, value: C64) -> Self {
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
        self.value.is_finite() && self.error <= SQRT_EPSILON * self.value.linf_norm()
    }
}

/// A form of F to sum again in double-double
#[derive(Clone, Copy)]
pub(super) enum Retry {
    Gauss,
    Euler,
    PfaffA,
    PfaffB,
    Connection,
}

/// What an evaluation leaves for its caller to check or retry
#[derive(Default)]
pub(super) struct Recheck {
    /// An independent estimate to compare the result with
    pub(super) estimate: Option<Estimate>,
    /// Whether the result has lost half the significand
    pub(super) lost: bool,
    /// The estimated relative error of the result, or zero if unknown
    pub(super) error: f64,
    /// Unlike in xsf, the form whose sum lost digits, if known
    pub(super) retry: Option<Retry>,
    /// Whether the 1/z connection resolves F in double-double
    pub(super) inverse_dd: bool,
}

impl Recheck {
    /// The value of a connection, with its relative error left for the caller
    pub(super) fn with_error(&mut self, connection: Estimate) -> C64 {
        self.error = connection.relative_error();
        connection.value
    }
}

/// A `Cancelled` sum with its estimated absolute error
pub(super) struct Bounded {
    pub(super) series: Cancelled,
    /// The cancellation between its parts, without that within a finite sum
    pub(super) between: f64,
    pub(super) error: f64,
}

impl From<Bounded> for Estimate {
    fn from(bounded: Bounded) -> Self {
        Self {
            value: bounded.series.value,
            error: bounded.error,
        }
    }
}

/// A value with its estimated cancellation
#[derive(Clone, Copy)]
pub(super) struct Cancelled {
    pub(super) value: C64,
    pub(super) cancellation: f64,
}

impl Cancelled {
    pub(super) const FAILED: Self = Self {
        value: C64::NAN,
        cancellation: f64::INFINITY,
    };

    pub(super) fn from_sum(value: C64, abs_sum: f64) -> Self {
        Self {
            value,
            cancellation: cancellation(abs_sum, value),
        }
    }

    // A connection prefactor scales the value while preserving its series cancellation.
    pub(super) fn times(self, prefactor: C64) -> Self {
        Self {
            value: prefactor * self.value,
            ..self
        }
    }

    pub(super) fn relative_roundoff(self) -> f64 {
        self.cancellation * f64::EPSILON
    }

    pub(super) fn exceeds_endpoint_tolerance(self) -> bool {
        self.relative_roundoff() > HYP2F1_ETHRESH
    }

    pub(super) fn is_lossy(self) -> bool {
        self.relative_roundoff() > HYP2F1_EPS
    }

    pub(super) fn is_continued(self) -> bool {
        self.relative_roundoff() > CONTINUED_ROUNDOFF
    }

    /// Try continuation for a lossy 1/z sum. On the Pfaff path (|1 - z| > 1) with
    /// Re z >= 1, require the higher continuation threshold.
    pub(super) fn worth_continuing(self, z: C64) -> bool {
        self.is_lossy() && (self.is_continued() || z.re < 1.0 || (1.0 - z).norm() <= 1.0)
    }

    pub(super) fn is_accurate(self) -> bool {
        self.relative_roundoff() < SQRT_EPSILON
    }

    pub(super) fn is_usable(self) -> bool {
        self.relative_roundoff() <= USABLE_ERROR
    }
}

/// Largest relative error estimate, in units of `HYP2F1_ETHRESH`, that often overstates the error.
/// Above it, most measured sums were inaccurate.
pub(super) const CONFIRM_BAND: f64 = 32.0;

/// Relative roundoff above which continuation can justify its cost.
pub(super) const CONTINUED_ROUNDOFF: f64 = 100.0 * HYP2F1_EPS;

/// The largest estimated relative error of a usable sum
pub(super) const USABLE_ERROR: f64 = 0.125;
