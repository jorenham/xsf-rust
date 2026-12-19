//! Translated into pure Rust from `xsf/cephes/yv.h` (scipy/xsf@0acbe5c).
//!
//! Cephes Math Library Release 2.8:  June, 2000
//! Copyright 1984, 1987, 2000 by Stephen L. Moshier
//!
//! `set_error` is a no-op in our build of xsf, so the calls to it are omitted.

use core::f64::consts::PI;

use crate::consts::I32_MAX;
use crate::xsf::cephes::{jv, yn};

/*
 * Bessel function of noninteger order
 */
pub(crate) fn yv(v: f64, x: f64) -> f64 {
    if v == v.floor() && v.abs() <= I32_MAX {
        let y = yn(v as i32, x);
        return y;
    } else if v == v.floor() {
        /* Zero in denominator. */
        return f64::NAN;
    }

    let t = PI * v;
    let y = (t.cos() * jv(v, x) - jv(-v, x)) / t.sin();

    if y.is_infinite() {
        if v > 0.0 {
            return f64::NEG_INFINITY;
        } else if v < -1e10 {
            /* Whether it's +inf or -inf is numerically ill-defined. */
            return f64::NAN;
        }
    }

    y
}
