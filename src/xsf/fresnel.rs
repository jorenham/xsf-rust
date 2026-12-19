//! Translated into pure Rust from `xsf/cpu/fresnel.h` (scipy/xsf@1cf3a69).

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, PI};

use core::ffi::c_int;
use num_complex::Complex;

use crate::consts::{FRAC_1_SQRT_PI, SQRT_FRAC_2_PI, SQRT_TAU};
use crate::utils::{neg_one_pow, pow2};
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::consts::{MAXLOG, MINLOG};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, FRAC_PI_2_DD, two_prod_split};
use crate::xsf::cephes::fresnl_aux;
use crate::xsf::complex::mul_cosh_sinh;
use crate::xsf::faddeeva;
use crate::xsf::specfun::deflated_newton_step;
use crate::xsf::trig::{cephes_cospi, cephes_sinpi};

// Unlike in xsf, apply the growing exponential after the asymptotic factor.
#[cold]
fn fresnel_scaled(z: C64, zp_im: f64, cos_coeff: C64, sin_coeff: C64, term: C64) -> C64 {
    let exponent = zp_im.abs();
    if !(exponent > MAXLOG - 1.0 && exponent.is_finite()) {
        return term;
    }
    let (sin, cos) = sin_cos_re_zp(z);
    let sign = 1.0_f64.copysign(zp_im);
    let cis = c64(cos, -sign * sin);
    // At this magnitude, sin(zp) is i * sign * cos(zp) to working precision.
    let factor = (cos_coeff + c64(0.0, sign) * sin_coeff) * cis * 0.5 / (PI * z);

    let scaled = if exponent <= MAXLOG - MINLOG {
        // Recover the low part of π * |Re(z) Im(z)| near the overflow threshold.
        let (xy, xy_lo) = two_prod_split(z.re.abs(), z.im.abs());
        let (x, x_lo) = two_prod_split(PI, xy);
        (factor * (x_lo + PI * xy_lo + 2.0 * FRAC_PI_2_DD.lo * xy).exp()).mul_exp(x)
    } else {
        factor.mul_exp(exponent)
    };
    // Keep `term` where a component is within the rounding of `factor` and that rounding
    // overflows, so that its sign is undetermined.
    let noise = 4.0 * f64::EPSILON * factor.norm();
    if exponent + noise.ln() <= MAXLOG {
        return scaled;
    }
    let pick =
        |scaled: f64, factor: f64, term: f64| if factor.abs() > noise { scaled } else { term };
    c64(pick(scaled.re, factor.re, term.re), pick(scaled.im, factor.im, term.im))
}

/// x^2 mod 4
fn square_mod_4(x: f64) -> Dd {
    // x % m for a power of two m, exact up to the sign of zero and without calling `fmod`
    let rem = |x: f64, m: f64| x - m * (x / m).trunc();
    // Multiples of 2^53 do not contribute to x^2 mod 4.
    let x = rem(x, pow2(53));
    let (hi, lo) = two_prod_split(x, x);
    Dd::new(rem(hi, 4.0)) + rem(lo, 4.0)
}

/// sin and cos of π t
fn sin_cos_pi(t: Dd) -> (f64, f64) {
    let (sin, cos) = (cephes_sinpi(t.hi), cephes_cospi(t.hi));
    let correction = PI * t.lo;
    (sin + cos * correction, cos - sin * correction)
}

/// sin and cos of π x^2 / 2
pub(super) fn sin_cos_half_pi_square(x: f64) -> (f64, f64) {
    sin_cos_pi(square_mod_4(x).ldexp(-1))
}

/// sin and cos of Re(zp) = π (Re(z)^2 - Im(z)^2) / 2
fn sin_cos_re_zp(z: C64) -> (f64, f64) {
    // Reduce the squared components modulo 4 before rounding their difference.
    sin_cos_pi((square_mod_4(z.re) - square_mod_4(z.im)).ldexp(-1))
}

// sin(zp) and cos(zp), as `csin` and `ccos` but with the phase of `sin_cos_re_zp`
fn sin_cos_zp(z: C64) -> (C64, C64) {
    let zp_im = (FRAC_PI_2 * z * z).im;
    let (sin, cos) = sin_cos_re_zp(z);
    (mul_cosh_sinh(zp_im, sin, cos), mul_cosh_sinh(-zp_im, cos, sin))
}

// The normalization 2 / (π z) * sin(zp) / cf of the backward recurrence for C(z) and S(z).
// Unlike in xsf, normalize with j_1(zp) where |cf1| >= |cf|, because j_0(zp) vanishes on the axes.
fn miller_scale(z: C64, zp: C64, cf: C64, cf1: C64) -> C64 {
    // zp j_0(zp) or zp j_1(zp)
    let (j, cf) = if cf.norm() > cf1.norm() {
        (zp.sin(), cf)
    } else {
        (zp.sin() / zp - zp.cos(), cf1)
    };
    2.0 / (PI * z) * j / cf
}

fn cfc(z: C64, sin_cos: Option<(C64, C64)>) -> (C64, C64) {
    // =========================================================
    // Purpose: Compute complex Fresnel integral C(z) and C'(z)
    // Input :  z --- Argument of C(z)
    // Output:  ZF --- C(z)
    //          ZD --- C'(z)
    // =========================================================

    const EPS: f64 = 1.0e-14;

    let w0 = z.norm();
    let zp = FRAC_PI_2 * z * z;
    let zp2 = zp * zp;
    let z0 = C64::ZERO;

    let c = if z == z0 {
        z0
    } else if w0 <= 2.5 {
        let mut cr = z;
        let mut c = cr;
        let mut wa0 = 0.0;
        for k in 1..=80 {
            let k = f64::from(k);
            cr = -0.5 * cr * (4.0 * k - 3.0) / k / (2.0 * k - 1.0) / (4.0 * k + 1.0) * zp2;
            c += cr;
            let wa = c.norm();
            if (((wa - wa0) / wa).abs() < EPS) && (k > 10.0) {
                return (c, (FRAC_PI_2 * z * z).cos());
            }
            wa0 = wa;
        }
        c
    } else if (w0 > 2.5) && (w0 < 4.5) {
        let m = 85;
        let mut c = z0;
        let mut cf = z0;
        let mut cf1 = z0;
        let mut cf0 = c64(1.0e-100, 0.0);
        for k in (0..=m).rev() {
            cf = (2.0 * f64::from(k) + 3.0) * cf0 / zp - cf1;
            if k % 2 == 0 {
                c += cf;
            }
            cf1 = cf0;
            cf0 = cf;
        }
        c *= miller_scale(z, zp, cf, cf1);
        c
    } else {
        // See comment at CFS(), use C(z) = iC(-iz)
        let d = if (z.im > -z.re) && (z.im <= z.re) {
            // right quadrant
            c64(0.5, 0.0)
        } else if (z.im > z.re) && (z.im >= -z.re) {
            // upper quadrant
            c64(0.0, 0.5)
        } else if (z.im < -z.re) && (z.im >= z.re) {
            // left quadrant
            c64(-0.5, 0.0)
        } else {
            c64(0.0, -0.5)
        };
        let mut cr = C64::ONE;
        let mut cf = C64::ONE;
        for k in 1..=20 {
            let k = f64::from(k);
            cr = -0.25 * cr * (4.0 * k - 1.0) * (4.0 * k - 3.0) / zp2;
            cf += cr;
        }
        cr = 1.0 / (PI * z * z);
        let mut cg = cr;
        for k in 1..=12 {
            let k = f64::from(k);
            cr = -0.25 * cr * (4.0 * k + 1.0) * (4.0 * k - 1.0) / zp2;
            cg += cr;
        }
        // Unlike in xsf, reduce Re(zp) modulo 2π before rounding it.
        let (sin, cos) = sin_cos.unwrap_or_else(|| sin_cos_zp(z));
        let term = (cf * sin - cg * cos) / (PI * z);
        if term.is_finite() {
            d + term
        } else {
            d + fresnel_scaled(z, zp.im, -cg, cf, term)
        }
    };
    (c, (FRAC_PI_2 * z * z).cos())
}

fn cfs(z: C64, sin_cos: Option<(C64, C64)>) -> (C64, C64) {
    // =========================================================
    // Purpose: Compute complex Fresnel Integral S(z) and S'(z)
    // Input :  z  --- Argument of S(z)
    // Output:  ZF --- S(z)
    //          ZD --- S'(z)
    // =========================================================

    const EPS: f64 = 1.0e-14;

    let w0 = z.norm();
    let zp = FRAC_PI_2 * z * z;
    let zp2 = zp * zp;
    let z0 = C64::ZERO;

    let s = if z == z0 {
        z0
    } else if w0 <= 2.5 {
        let mut s = z * zp / 3.0;
        let mut cr = s;
        let mut wb0 = 0.0;
        for k in 1..=80 {
            let k = f64::from(k);
            cr = -0.5 * cr * (4.0 * k - 1.0) / k / (2.0 * k + 1.0) / (4.0 * k + 3.0) * zp2;
            s += cr;
            let wb = s.norm();
            if ((wb - wb0).abs() < EPS) && (k > 10.0) {
                return (s, (FRAC_PI_2 * z * z).sin());
            }
            wb0 = wb;
        }
        s
    } else if (w0 > 2.5) && (w0 < 4.5) {
        let m = 85;
        let mut s = z0;
        let mut cf = z0;
        let mut cf1 = z0;
        let mut cf0 = c64(1.0e-100, 0.0);
        for k in (0..=m).rev() {
            cf = (2.0 * f64::from(k) + 3.0) * cf0 / zp - cf1;
            if k % 2 == 1 {
                s += cf;
            }
            cf1 = cf0;
            cf0 = cf;
        }
        miller_scale(z, zp, cf, cf1) * s
    } else {
        // Auxiliary functions f(z) and g(z) can be computed using an
        // asymptotic expansion in the right quadrant |arg(z)| <= pi/4, not pi/2
        // as sometimes suggested. Use the symmetry S(z) = -iS(-iz).
        // Interestingly, most of the expansion code is the same across
        // the quadrants. (The forth power in Z is the equalizer here.)
        // Only one constant has to be adapted.
        let d = if (z.im > -z.re) && (z.im <= z.re) {
            // right quadrant
            c64(0.5, 0.0)
        } else if (z.im > z.re) && (z.im >= -z.re) {
            // upper quadrant
            c64(0.0, -0.5)
        } else if (z.im < -z.re) && (z.im >= z.re) {
            // left quadrant
            c64(-0.5, 0.0)
        } else {
            c64(0.0, 0.5)
        };
        let mut cr = C64::ONE;
        let mut cf = C64::ONE;
        for k in 1..=20 {
            let k = f64::from(k);
            cr = -0.25 * cr * (4.0 * k - 1.0) * (4.0 * k - 3.0) / zp2;
            cf += cr;
        }
        cr = C64::ONE;
        let mut cg = C64::ONE;
        for k in 1..=12 {
            let k = f64::from(k);
            cr = -0.25 * cr * (4.0 * k + 1.0) * (4.0 * k - 1.0) / zp2;
            cg += cr;
        }
        cg /= PI * z * z;
        // Unlike in xsf, reduce Re(zp) modulo 2π before rounding it.
        let (sin, cos) = sin_cos.unwrap_or_else(|| sin_cos_zp(z));
        let term = (cf * cos + cg * sin) / (PI * z);
        if term.is_finite() {
            d - term
        } else {
            d - fresnel_scaled(z, zp.im, cf, cg, term)
        }
    };
    (s, (FRAC_PI_2 * z * z).sin())
}

fn ffk(ks: i32, x: f64) -> (C64, C64) {
    // =======================================================
    // Purpose: Compute modified Fresnel integrals F±(x)
    //          and K±(x)
    // Input :  x   --- Argument of F±(x) and K±(x)
    //          KS  --- Sign code
    //                  KS=0 for calculating F+(x) and K+(x)
    //                  KS=1 for calculating F_(x) and K_(x)
    // Output:  FR  --- Re[F±(x)]
    //          FI  --- Im[F±(x)]
    //          GR  --- Re[K±(x)]
    //          GI  --- Im[K±(x)]
    // ======================================================

    const EPS: f64 = 1.0e-15;
    // Unlike in xsf, use sqrt(pi/2) correctly rounded (xsf truncates it to 14 digits).
    const PP2: f64 = 0.5 * SQRT_TAU;
    // 1 / (2 sqrt(2 pi))
    const FRAC_1_2_SQRT_TAU: f64 = 0.25 * SQRT_FRAC_2_PI;

    let mut f = C64::ZERO;
    let mut g = C64::ZERO;

    let xa = x.abs();
    let x2 = x * x;
    let x4 = x2 * x2;
    let sgn = neg_one_pow(ks);

    if x == 0.0 {
        // Unlike in xsf, use the correctly rounded sqrt(pi/2) instead of sqrt(0.5 * pi).
        f.re = 0.5 * PP2;
        f.im = sgn * f.re;
        g = c64(0.5, 0.0);
    } else {
        let mut phase = None;
        let fi0;
        // Unlike in xsf, sum the series only for x < 1 instead of x <= 2.5, where the cancellation
        // in 1/2 - C and 1/2 - S stays within about 2 ulp.
        if xa < 1.0 {
            let mut xr = SQRT_FRAC_2_PI * xa;
            let mut c = xr;

            for k in 1..=50 {
                let k = f64::from(k);
                xr = -0.5 * xr * (4.0 * k - 3.0) / k / (2.0 * k - 1.0) / (4.0 * k + 1.0) * x4;
                c += xr;
                if (xr / c).abs() < EPS {
                    break;
                }
            }

            let mut s = SQRT_FRAC_2_PI * xa * xa * xa / 3.0;
            xr = s;

            for k in 1..=50 {
                let k = f64::from(k);
                xr = -0.5 * xr * (4.0 * k - 1.0) / k / (2.0 * k + 1.0) / (4.0 * k + 3.0) * x4;
                s += xr;
                if (xr / s).abs() < EPS {
                    break;
                }
            }

            f.re = PP2 * (0.5 - c);
            fi0 = PP2 * (0.5 - s);
        } else if xa < 2.0 {
            // Unlike in xsf, use the Faddeeva function w for 1 <= x < 2 to avoid the cancellation
            // in 1/2 - C and 1/2 - S.
            //
            // K+(x) = w(x e^(i pi/4)) / 2 and F+(x) = sqrt(pi) e^(i (x^2 + pi/4)) K+(x)
            let t = FRAC_1_SQRT_2 * xa;
            let k = 0.5 * faddeeva::w(c64(t, t));
            let (sin, cos) = (Dd::new(xa) * xa).sin_cos();
            phase = Some((sin, cos));
            f = c64(PP2, PP2) * c64(cos, sin) * k;
            fi0 = f.im;
            g = c64(k.re, sgn * k.im);
        } else {
            // Unlike in xsf, use the auxiliary functions of cephes `fresnl` for 2 <= x < 6.5 (they
            // need 2 x^2 >= 2.5625, checked down to x = 2; the asymptotic series below loses
            // accuracy for x < 6.5), and reduce the exact square and form F directly to avoid the
            // cancellation in 1/2 - C and 1/2 - S.
            let (xf, xg, (sin, cos)) = if xa < 6.5 {
                let (xf, xg) = fresnl_aux(2.0 * x2);
                (xf, xg, (Dd::new(xa) * xa).sin_cos())
            } else {
                let mut xr = 1.0;
                let mut xf = 1.0;

                for k in 1..=12 {
                    let k = f64::from(k);
                    xr = -0.25 * xr * (4.0 * k - 1.0) * (4.0 * k - 3.0) / x4;
                    xf += xr;
                }

                xr = 1.0 / (2.0 * xa * xa);
                let mut xg = xr;

                for k in 1..=12 {
                    let k = f64::from(k);
                    xr = -0.25 * xr * (4.0 * k + 1.0) * (4.0 * k - 1.0) / x4;
                    xg += xr;
                }

                let phase = if xa.is_finite() {
                    let (cos, sin) = super::phase::reduce_square_phase(xa).cos_sin();
                    (sin, cos)
                } else {
                    (f64::NAN, f64::NAN)
                };
                (xf, xg, phase)
            };

            phase = Some((sin, cos));
            f.re = 0.5 * (xg * cos - xf * sin) / xa;
            fi0 = 0.5 * (xf * cos + xg * sin) / xa;

            // K+-(x) = (xg +- i xf) e^(-+i pi/4) / (2 sqrt(pi) x), DLMF 7.5.10, 7.12.2, 7.12.3;
            // avoids the rounding error of the phase x^2 + pi/4 below
            //
            // Unlike in xsf, multiply by 1 / (2 sqrt(2 pi)) instead of dividing by 2 sqrt(2 pi).
            g.re = FRAC_1_2_SQRT_TAU * (xf + xg) / xa;
            g.im = sgn * FRAC_1_2_SQRT_TAU * (xf - xg) / xa;
        }
        f.im = sgn * fi0;

        if xa < 1.0 {
            let (ss, cs) = (x2 + FRAC_PI_4).sin_cos();
            let xq2 = FRAC_1_SQRT_PI;

            g.re = xq2 * (f.re * cs + fi0 * ss);
            g.im = sgn * xq2 * (fi0 * cs - f.re * ss);
        }

        if x < 0.0 {
            f.re = PP2 - f.re;
            // Unlike in xsf (scipy/xsf#367), this subtracts `f.im` instead of the updated `f.re`
            f.im = sgn * PP2 - f.im;
            // Unlike in xsf, reuse the reduced phase for negative arguments.
            let (sin, cos) = phase.unwrap_or_else(|| x2.sin_cos());
            g.re = cos - g.re;
            g.im = -sgn * sin - g.im;
        }
    }
    (f, g)
}

fn fcszo(kf: i32, nt: usize, zo: &mut [C64]) {
    // ===============================================================
    // Purpose: Compute the complex zeros of Fresnel integral C(z)
    //          or S(z) using modified Newton's iteration method
    // Input :  KF  --- Function code
    //                  KF=1 for C(z) or KF=2 for S(z)
    //          NT  --- Total number of zeros
    // Output:  ZO(L) --- L-th zero of C(z) or S(z)
    // Routines called:
    //      (1) CFC for computing Fresnel integral C(z)
    //      (2) CFS for computing Fresnel integral S(z)
    // ==============================================================

    let mut psq = 0.0;
    let mut w = 0.0;

    for nr in 1..=nt {
        if kf == 1 {
            psq = (4.0 * nr as f64 - 1.0).sqrt();
        }
        if kf == 2 {
            psq = 2.0 * (nr as f64).sqrt();
        }

        let px = psq - (PI * psq).ln() / (PI * PI * psq * psq * psq);
        let py = (PI * psq).ln() / (PI * psq);
        let mut z = c64(px, py);

        if kf == 2 {
            if nr == 2 {
                z = c64(2.8334, 0.2443);
            }
            if nr == 3 {
                z = c64(3.4674, 0.2185);
            }
            if nr == 4 {
                z = c64(4.0025, 0.2008);
            }
        }

        let mut it = 0;
        loop {
            it += 1;
            let (zf, zd) = if kf == 1 { cfc(z, None) } else { cfs(z, None) };

            z -= deflated_newton_step(z, zf, zd, &zo[..nr - 1]);
            let w0 = w;
            w = z.norm();
            if !((it <= 50) && (((w - w0) / w).abs() > 1.0e-12)) {
                break;
            }
        }
        zo[nr - 1] = z;
    }
}

/// The first `nt` first-quadrant zeros of C(z) (`kf = 1`) or S(z) (`kf = 2`), see [`fcszo`].
fn fcszo_vec(kf: i32, nt: usize) -> Vec<Complex<f64>> {
    assert!(nt <= c_int::MAX as usize);

    let mut zo = vec![C64::NAN_RE; nt];
    fcszo(kf, nt, &mut zo);
    zo.into_iter().map(Into::into).collect()
}

pub trait FresnelArg: crate::sealed::Sealed + Sized {
    fn fresnel(self) -> (Self, Self);
}

impl FresnelArg for f64 {
    #[inline]
    fn fresnel(self) -> (Self, Self) {
        crate::xsf::cephes::fresnl(self)
    }
}

impl FresnelArg for Complex<f64> {
    #[inline]
    fn fresnel(self) -> (Self, Self) {
        let z = C64::from(self);
        // Unlike in xsf, share sin(zp) and cos(zp) of the asymptotic branch of `cfs` and `cfc`.
        let sin_cos = (z.norm() >= 4.5).then(|| sin_cos_zp(z));
        (cfs(z, sin_cos).0.into(), cfc(z, sin_cos).0.into())
    }
}

/// Fresnel integrals $S(z)$ and $C(z)$ for real or complex argument
///
/// Corresponds to [`scipy.special.fresnel`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.fresnel.html
///
/// # Definition
///
/// $$
/// S(z) = \int_0^z \sin\\!\left(\frac{\pi}{2} t^2\right) \dd t, \qquad
/// C(z) = \int_0^z \cos\\!\left(\frac{\pi}{2} t^2\right) \dd t
/// $$
///
/// for real or complex $z$, returned as `(S(z), C(z))` [^DLMF].
///
/// - $S(0) = C(0) = 0$, and for real $x \to \pm\infty$, $(S(x), C(x)) \to (\pm\tfrac{1}{2},
///   \pm\tfrac{1}{2})$ [^DLMF-lim].
///
/// # See also
/// - [`fresnel_zeros`]: complex zeros of $S(z)$ and $C(z)$
/// - [`fresnel_s_zeros`]: complex zeros of $S(z)$
/// - [`fresnel_c_zeros`]: complex zeros of $C(z)$
/// - [`modified_fresnel_plus`]: modified Fresnel positive integrals $F_+(x)$ and $K_+(x)$
/// - [`modified_fresnel_minus`]: modified Fresnel negative integrals $F_-(x)$ and $K_-(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/7.2.E7> and
///   <https://dlmf.nist.gov/7.2.E8>.
/// [^DLMF-lim]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/7.2.E9>.
#[must_use]
#[inline]
pub fn fresnel<T: FresnelArg>(z: T) -> (T, T) {
    z.fresnel()
}

/// Modified Fresnel positive integrals $F_+(x)$ and $K_+(x)$
///
/// Corresponds to [`scipy.special.modfresnelp`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.modfresnelp.html
///
/// # Definition
///
/// $$
/// F_+(x) = \int_x^\infty e^{i t^2} \dd t, \qquad
/// K_+(x) = \frac{1}{\sqrt{\pi}} e^{-i(x^2 + \pi/4)} F_+(x)
/// $$
///
/// for real $x$, returned as `(F_+(x), K_+(x))`, where $F_+(x) = \sqrt{\pi/2} \\,
/// \mathcal{F}(\sqrt{2/\pi} \\, x)$ with the complex Fresnel integral $\mathcal{F}$ [^DLMF].
///
/// # See also
/// - [`fresnel`]: standard Fresnel integrals $S(z)$ and $C(z)$
/// - [`modified_fresnel_minus`]: modified Fresnel negative integrals $F_-(x)$ and $K_-(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/7.2.E6>.
#[doc(alias = "modfresnelp")]
#[must_use]
#[inline]
pub fn modified_fresnel_plus(x: f64) -> (Complex<f64>, Complex<f64>) {
    let (f, k) = ffk(0, x);
    (f.into(), k.into())
}

/// Modified Fresnel negative integrals $F_-(x)$ and $K_-(x)$
///
/// Corresponds to [`scipy.special.modfresnelm`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.modfresnelm.html
///
/// # Definition
///
/// $$
/// F_-(x) = \int_x^\infty e^{-i t^2} \dd t, \qquad
/// K_-(x) = \frac{1}{\sqrt{\pi}} e^{i(x^2 + \pi/4)} F_-(x)
/// $$
///
/// for real $x$, returned as `(F_-(x), K_-(x))`, the complex conjugates of
/// [`modified_fresnel_plus`] [^DLMF].
///
/// # See also
/// - [`fresnel`]: standard Fresnel integrals $S(z)$ and $C(z)$
/// - [`modified_fresnel_plus`]: modified Fresnel positive integrals $F_+(x)$ and $K_+(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/7.2.E6>.
#[doc(alias = "modfresnelm")]
#[must_use]
#[inline]
pub fn modified_fresnel_minus(x: f64) -> (Complex<f64>, Complex<f64>) {
    let (f, k) = ffk(1, x);
    (f.into(), k.into())
}

/// Complex zeros of the Fresnel integrals $S(z)$ and $C(z)$
///
/// Corresponds to [`scipy.special.fresnel_zeros`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.fresnel_zeros.html
///
/// # Definition
///
/// $$
/// S(s_k) = 0, \qquad C(c_k) = 0, \qquad k = 1, \dots, n_t
/// $$
///
/// where $s_k$ and $c_k$ are the first `nt` nonzero complex zeros of $S(z)$ and $C(z)$ in the first
/// quadrant ($\Re z > 0, \Im z > 0$), arranged in order of increasing modulus, returned as
/// `(s_zeros, c_zeros)` [^DLMF].
///
/// # Panics
/// - if `nt` is greater than [`c_int::MAX`](core::ffi::c_int::MAX)
///
/// # See also
/// - [`fresnel`]: Fresnel integrals $S(z)$ and $C(z)$
/// - [`fresnel_s_zeros`]: complex zeros of $S(z)$
/// - [`fresnel_c_zeros`]: complex zeros of $C(z)$
/// - [`modified_fresnel_plus`]: modified Fresnel positive integrals $F_+(x)$ and $K_+(x)$
/// - [`modified_fresnel_minus`]: modified Fresnel negative integrals $F_-(x)$ and $K_-(x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/7.13.iii>.
#[must_use]
#[inline]
pub fn fresnel_zeros(nt: usize) -> (Vec<Complex<f64>>, Vec<Complex<f64>>) {
    (fresnel_s_zeros(nt), fresnel_c_zeros(nt))
}

/// Complex zeros of the Fresnel integral $S(z)$
///
/// Corresponds to [`scipy.special.fresnels_zeros`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.fresnels_zeros.html
///
/// # Definition
///
/// $$
/// S(z_k) = 0, \qquad k = 1, \dots, n_t
/// $$
///
/// where $z_k$ are the first `nt` nonzero complex zeros of $S(z)$ in the first quadrant ($\Re z_k >
/// 0, \Im z_k > 0$), arranged in order of increasing modulus [^DLMF].
///
/// # Panics
/// - if `nt` is greater than [`c_int::MAX`](core::ffi::c_int::MAX)
///
/// # See also
/// - [`fresnel`]: Fresnel integrals $S(z)$ and $C(z)$
/// - [`fresnel_zeros`]: complex zeros of $S(z)$ and $C(z)$
/// - [`fresnel_c_zeros`]: complex zeros of $C(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/7.13.iii>.
#[doc(alias = "fresnels_zeros")]
#[must_use]
#[inline]
pub fn fresnel_s_zeros(nt: usize) -> Vec<Complex<f64>> {
    fcszo_vec(2, nt)
}

/// Complex zeros of the Fresnel integral $C(z)$
///
/// Corresponds to [`scipy.special.fresnelc_zeros`][scipy].
///
/// [scipy]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.fresnelc_zeros.html
///
/// # Definition
///
/// $$
/// C(z_k) = 0, \qquad k = 1, \dots, n_t
/// $$
///
/// where $z_k$ are the first `nt` nonzero complex zeros of $C(z)$ in the first quadrant ($\Re z_k >
/// 0, \Im z_k > 0$), arranged in order of increasing modulus [^DLMF].
///
/// # Panics
/// - if `nt` is greater than [`c_int::MAX`](core::ffi::c_int::MAX)
///
/// # See also
/// - [`fresnel`]: Fresnel integrals $S(z)$ and $C(z)$
/// - [`fresnel_zeros`]: complex zeros of $S(z)$ and $C(z)$
/// - [`fresnel_s_zeros`]: complex zeros of $S(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/7.13.iii>.
#[doc(alias = "fresnelc_zeros")]
#[must_use]
#[inline]
pub fn fresnel_c_zeros(nt: usize) -> Vec<Complex<f64>> {
    fcszo_vec(1, nt)
}
