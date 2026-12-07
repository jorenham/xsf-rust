//! Bounds on function values and checks for valid input domains

use std::fmt::Debug;

use num_traits::Float;
use proptest::num::f32::ANY as ANY_F32;
use proptest::prelude::*;

use super::strategies::{nonnegative, positive, real, unit};

// Known: `betainc` and `fdtr` can be NaN if `a + b` overflows

fn in_unit_interval(f: impl Into<f64>) -> Result<(), TestCaseError> {
    let f = f.into();
    prop_assert!((0.0..=1.0).contains(&f), "{f:e}");
    Ok(())
}

property!(in_unit_interval, gammainc(a in positive(), x in nonnegative()));
property!(in_unit_interval, gammaincc(a in positive(), x in nonnegative()));
property!(
    in_unit_interval,
    betainc(a in positive(), b in positive(), x in unit()) if (a + b).is_finite()
);

property!(
    in_unit_interval,
    fdtr(a in positive(), b in positive(), x in nonnegative()) if (a + b).is_finite()
);
property!(in_unit_interval, stdtr(nu in positive(), x in real()));
property!(in_unit_interval, chdtr(nu in positive(), x in nonnegative()));
property!(in_unit_interval, gdtr(a in positive(), b in positive(), x in nonnegative()));
// pdtr(inf, inf) is inf / inf
property!(
    in_unit_interval,
    pdtr(k in nonnegative(), m in nonnegative()) if k.is_finite() || m.is_finite()
);
property!(
    in_unit_interval,
    bdtr(k in 0..1000_i32, n in 0..1000_i32, p in unit()) => xsf::bdtr(f64::from(k.min(n)), n, p)
);
property!(in_unit_interval, nbdtr(k in 0..1000_i32, n in 1..1000_i32, p in unit()));

property!(in_unit_interval, kolmogorov(x in nonnegative()));
property!(in_unit_interval, smirnov(n in 1..i32::MAX, x in unit()));
property!(in_unit_interval, ndtr(x in real()));

fn logit_range<T: Float + Debug>((x, value): (T, T)) -> Result<(), TestCaseError> {
    let zero = T::zero();
    let one = T::one();
    let valid = if zero < x && x < one {
        value.is_finite()
    } else if x.is_zero() {
        value.is_infinite() && value.is_sign_negative()
    } else if x == one {
        value.is_infinite() && value.is_sign_positive()
    } else {
        value.is_nan()
    };
    prop_assert!(valid, "logit({x:?}) = {value:?}");
    Ok(())
}

fn nonpositive<T: Float + Debug>(value: T) -> Result<(), TestCaseError> {
    prop_assert!(value <= T::zero(), "{value:?}");
    Ok(())
}

fn strictly_positive<T: Float + Debug>(value: T) -> Result<(), TestCaseError> {
    prop_assert!(value > T::zero(), "{value:?}");
    Ok(())
}

fn at_least<T: PartialOrd + Debug>((value, lower): (T, T)) -> Result<(), TestCaseError> {
    prop_assert!(value >= lower, "{value:?} < {lower:?}");
    Ok(())
}

fn log1mexp_range<T: Float + Debug>((x, value): (T, T)) -> Result<(), TestCaseError> {
    if x <= T::zero() {
        nonpositive(value)
    } else {
        prop_assert!(value.is_nan(), "log1mexp({x:?}) = {value:?}");
        Ok(())
    }
}

property!(in_unit_interval, expit(x in real()));
property!(in_unit_interval, expit_f32(x in ANY_F32) if !x.is_nan() => xsf::expit(x));

property!(logit_range, logit(x) => (x, xsf::logit(x)));
property!(logit_range, logit_f32(x in ANY_F32) => (x, xsf::logit(x)));

property!(nonpositive, log_expit(x in real()));
property!(nonpositive, log_expit_f32(x in ANY_F32) if !x.is_nan() => xsf::log_expit(x));

// exprel tends to zero at negative infinity. At finite x its negative tail is about -1/x.
property!(strictly_positive, exprel(x in real()) if x > f64::NEG_INFINITY);
property!(strictly_positive, exprel_f32(x in ANY_F32) if x > f32::NEG_INFINITY => xsf::exprel(x));

property!(at_least, logaddexp(x in real(), y in real()) => (xsf::logaddexp(x, y), x.max(y)));
property!(
    at_least,
    logaddexp_f32(x in ANY_F32, y in ANY_F32) if !x.is_nan() && !y.is_nan()
        => (xsf::logaddexp(x, y), x.max(y))
);

property!(at_least, logaddexp2(x in real(), y in real()) => (xsf::logaddexp2(x, y), x.max(y)));
property!(
    at_least,
    logaddexp2_f32(x in ANY_F32, y in ANY_F32) if !x.is_nan() && !y.is_nan()
        => (xsf::logaddexp2(x, y), x.max(y))
);

property!(at_least, softplus(x in real()) => (xsf::softplus(x), 0.0));
property!(at_least, softplus_f32(x in ANY_F32) if !x.is_nan() => (xsf::softplus(x), 0.0));

property!(log1mexp_range, log1mexp(x) => (x, xsf::log1mexp(x)));
property!(log1mexp_range, log1mexp_f32(x in ANY_F32) => (x, xsf::log1mexp(x)));
