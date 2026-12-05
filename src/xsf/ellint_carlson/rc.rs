//! Translated into pure Rust from `xsf/ellint_carlson/_rc.hh` (scipy/xsf@d5182c3).
//!
//! ```text
//! References:
//! [1] B. C. Carlson, ed., Chapter 19 in "Digital Library of Mathematical
//!     Functions," NIST, US Dept. of Commerce.
//!     https://dlmf.nist.gov/19.16.E6
//! [2] B. C. Carlson, "Numerical computation of real or complex elliptic
//!     integrals," Numer. Algorithm, vol. 10, no. 1, pp. 13-26, 1995.
//!     https://arxiv.org/abs/math/9409227
//!     https://doi.org/10.1007/BF02198293
//! ```

use super::arithmetic::{comp_horner, ocrt};
use super::common::{ExitStatus, config, constants, is_horrible};
use super::typing::Num;
use super::{argcheck, common};

pub(super) fn rc_real(x: f64, y: f64, rerr: f64) -> (ExitStatus, f64) {
    if !(x >= 0.0 && y > 0.0 && x.is_finite() && y.is_finite()) {
        return rc(x, y, rerr);
    }

    // Unlike in xsf, use the elementary formulas for real R_C (DLMF 19.2.18-19).
    let value = if x < y {
        let d = (y - x).sqrt();
        d.atan2(x.sqrt()) / d
    } else if x > y {
        let d = (x - y).sqrt();
        let sy = y.sqrt();
        let z = d / sy;
        // Use the logarithmic limit where asinh(z) may compute 2 z and overflow.
        let angle = if z < 0.5 * f64::MAX {
            z.asinh()
        } else {
            (2.0 * d).ln() - sy.ln()
        };
        angle / d
    } else {
        x.sqrt().recip()
    };
    (ExitStatus::Success, value)
}

pub(super) fn rc<T: Num>(x: T, y: T, rerr: f64) -> (ExitStatus, T) {
    let mut status = ExitStatus::Success;
    if argcheck::invalid_rerr(rerr, 2.0e-4) {
        return (ExitStatus::BadRerr, T::NAN);
    }

    /* Cauchy principal value with real negative y */
    if argcheck::too_small(y.imag()) && (y.real() < 0.0) {
        /* Ref[2], Eq. 2.14 or Eq. (21) in the arXiv preprint */
        let (status, tmpres) = rc(x - y, -y, rerr);
        let res = if is_horrible(status) {
            T::NAN
        } else {
            tmpres * (x / (x - y)).sqrt()
        };
        return (status, res);
    }

    // Unlike in xsf (scipy/xsf#376), huge or tiny arguments are rescaled
    if let Some(f) = common::scale_factor(&[x, y], f64::MIN_POSITIVE) {
        let (status, res) = rc(x * f * f, y * f * f, rerr);
        return (status, res * f);
    }

    // Unlike in xsf, a subnormal y is not treated as 0
    if y == T::from(0.0) || !x.ph_good() {
        return (ExitStatus::BadArgs, T::NAN);
    } else if x.isinf() || y.isinf() {
        return (ExitStatus::Success, T::from(0.0));
    }

    // Unlike in xsf (scipy/xsf#376), if a tiny argument prevents the downscaling of a huge one, a
    // duplication step of R_C(x, y) = R_F(x, y, y) first raises the tiny one
    if common::needs_duplication(&[x, y], f64::MIN_POSITIVE) {
        let ([x, y, _], _) = common::duplicate([x, y, y]);
        return rc(x, y, rerr);
    }

    let mut am = (x + y * 2.0) / 3.0;
    let mut fterm = (am - x).abs() / ocrt(3.0 * rerr);

    let mut xm = x;
    let mut ym = y;
    let mut sm = y - am;

    let mut m = 0; /* loop variable */
    while common::max(&[(xm - ym).abs(), fterm]) >= am.abs() {
        if m > config::MAX_ITER {
            status = ExitStatus::NIter;
            break;
        }

        let lam = xm.sqrt() * 2.0 * ym.sqrt() + ym;
        am = (am + lam) * 0.25;
        xm = (xm + lam) * 0.25;
        ym = (ym + lam) * 0.25;
        sm = sm * 0.25;
        fterm *= 0.25;

        m += 1;
    }
    am = (xm + ym + ym) / 3.0;
    sm = sm / am;
    /* Eq. (20) of Ref[2] */
    let res = comp_horner(sm, &constants::RC_C) / (am.sqrt() * constants::RC_C[0]);
    (status, res)
}
