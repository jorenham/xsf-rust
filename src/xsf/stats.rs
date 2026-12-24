//! The complex `ndtr`, `log_ndtr`, `poisson_binom_{pmf,cdf}_all`, `cdf_cvm_inf`, and `cdf_cvm` are
//! translated into pure Rust from `xsf/stats.h` (scipy/xsf@85437bc), and `poisson_binom_cdf` from
//! SciPy's `_poisson_binom_cdf_kernel` in `scipy/special/_gufuncs.cpp`.
//!
//! The `wilcoxon_{pmf,cdf}_all` and `wilcoxon_{pmf,cdf,sf}` functions are translated from
//! `xsf/stats.h` (scipy/xsf@49c6398). Unlike in xsf, a `k` that is out of range for `i64` (e.g.
//! `inf`) saturates, instead of being undefined behavior in the cast to `long long`.

#![allow(clippy::needless_range_loop, non_snake_case)]

use core::array;
use core::f64::consts::{FRAC_1_PI, FRAC_1_SQRT_2, FRAC_PI_4, LN_2, LOG2_E, PI, SQRT_2, TAU};
use core::ops::Add;

use std::cell::LazyCell;
use std::sync::LazyLock;

use num_complex::Complex64;

use crate::consts::{DENORM_MIN, LN_PI, LN_TAU, SQRT_PI, SQRT_TAU};
use crate::ext::{exp_rounded_times, ln_dd};
use crate::utils::pow2;
use crate::xsf::bessel::{
    MIN_DEBYE_ORDER, bessel_k_debye_factor, bessel_k_ln, bessel_ke_extended, cyl_bessel_k_f64,
    hypot_dd,
};
use crate::xsf::c64::{C64, ViaC64, c64};
use crate::xsf::cephes::consts::MINLOG;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, dd, frexp_f64, two_prod_split, two_sum};
use crate::xsf::cephes::polevl::polevl;
use crate::xsf::cephes::{
    ZETA, betainc_xy, gamma, incbet_cf_factor, incbet_pseries_sum, incbet_pseries_sum_to, lgam,
    lgam1p, mul_exp_sq,
};
use crate::xsf::log::log1pmx;
use crate::xsf::multivariate_normal::{LAGUERRE_W20, LAGUERRE_X20};
use crate::xsf::specfun::ComplexDd;
use crate::xsf::tools::kahan_step;
use crate::xsf::trig::{cephes_cospi, cephes_sinpi};

mod tukey;

pub trait StatsArg: crate::sealed::Sealed {
    fn ndtr(self) -> Self;
    fn log_ndtr(self) -> Self;
}

impl StatsArg for f64 {
    #[inline]
    fn ndtr(self) -> Self {
        crate::xsf::cephes::ndtr(self)
    }

    #[inline]
    fn log_ndtr(self) -> Self {
        log_ndtr_f64(self)
    }
}

impl StatsArg for Complex64 {
    #[inline]
    fn ndtr(self) -> Self {
        self.via(ndtr_c64)
    }

    #[inline]
    fn log_ndtr(self) -> Self {
        self.via(log_ndtr_c64)
    }
}

fn ndtr_c64(z: C64) -> C64 {
    // Unlike in xsf, use the phase of the unscaled argument to recover overflow and zero signs.
    crate::xsf::erf::gaussian_tail::<false>(-z)
}

// Degree-11 Chebyshev interpolants of log(Phi(x)). Each row ends with the low and high
// parts of its constant. The remaining coefficients are in descending degree order.
#[rustfmt::skip]
const LOG_NDTR_COEFFS: [[f64; 13]; 20] = [
    [3.631344905361049e-08, 3.294165349324528e-08, -6.60770391652688e-07, -4.87433332657738e-06, -1.7555111241870384e-05, -6.7471319230369925e-06, 0.00041016720733657116, 0.003683399494719374, 0.02210669185381827, -0.38876603734968684, 1.377111028777741, -5.984688734462156e-17, -1.5690045056213469],
    [7.761914977287205e-08, 2.1491994100887115e-07, -3.6936957958180765e-07, -6.117990602151194e-06, -2.8654826193012073e-05, -4.681311743517466e-05, 0.00037242974540619653, 0.004178771342680126, 0.02604165753490812, -0.3707414451167032, 1.1871111663678968, -8.803362497150617e-17, -1.2486644226634402],
    [1.2141115354766212e-07, 5.217043278475353e-07, 5.354837336074377e-07, -6.074196402990288e-06, -4.1184549614320876e-05, -0.00010792694687004003, 0.00025913030836934367, 0.004583045436090062, 0.030434310409017406, -0.34958834363160957, 1.0068913755297935, -1.2990167965369384e-17, -0.9746343967382626],
    [1.2016360842720202e-07, 8.718359457819725e-07, 2.2888364679534807e-06, -3.0605226192193453e-06, -5.0977473216737405e-05, -0.0001894381089568366, 3.827753120325792e-05, 0.004781688494463127, 0.03513963738509187, -0.3250106880839204, 0.8380944327550639, -4.529650269655378e-17, -0.7442671616076408],
    [-1.2372798248162237e-08, 9.693613433182687e-07, 4.667506497917181e-06, 4.7187849290594315e-06, -5.02183052493029e-05, -0.0002802506901324131, -0.0003141156606752603, 0.004623549914276455, 0.03987896649779615, -0.29686900659880544, 0.6824761756070913, -1.3620968113741283e-17, -0.5544889981369708],
    [-3.368343175598413e-07, 3.0687548126200357e-07, 6.4181561977932515e-06, 1.7497296228366603e-05, -2.8674089964388478e-05, -0.0003530267379862381, -0.0007937568388682398, 0.003942618140977765, 0.04421211044634443, -0.2652924387446745, 0.5418000903881013, 1.0652945437023901e-17, -0.40178347570279166],
    [-7.173684270839288e-07, -1.431020252439944e-06, 5.1517954548176614e-06, 3.132228620137093e-05, 2.0604906786587348e-05, -0.0003641671914708895, -0.0013424518793216733, 0.0026093565261287865, 0.04754547868036405, -0.2308000380200162, 0.41767244420560157, 1.3078454368886837e-17, -0.2822088782493176],
    [-6.977529292373816e-07, -3.520260181857453e-06, -1.1381973398780381e-06, 3.681241766867083e-05, 9.110459898071084e-05, -0.00026807990181357873, -0.0018321626189580081, 0.000610261424578397, 0.04920662356328081, -0.1943928695058759, 0.3113219848268824, 4.8145069216235596e-18, -0.19146407681338665],
    [1.5944377086906787e-07, -3.865773360981753e-06, -1.0836267699947744e-05, 2.3507487820890108e-05, 0.00015510488801694634, -4.8775315451873796e-05, -0.002083965965470493, -0.0018717061361360127, 0.04860242721257854, -0.15755892200538657, 0.22335275150116413, 1.1619295688337246e-17, -0.12501374617990255],
    [1.4309900337073565e-06, -7.596504196691856e-07, -1.7109493724955046e-05, -9.370149434978206e-06, 0.0001716478557503254, 0.00024680796342025, -0.0019391664929963312, -0.004432652293317688, 0.04543524327718234, -0.12213415370304435, 0.15352855063969603, -3.815582076238431e-18, -0.07827292660711148],
    [1.7171093969363994e-06, 4.146611407083269e-06, -1.2759700458787408e-05, -4.52538259845752e-05, 0.00011539187665561894, 0.00050856804702084, -0.0013602570081152397, -0.006536025061813302, 0.03989034302518003, -0.09000508083845005, 0.1006673993404082, 2.6464987746713717e-18, -0.04683338611878515],
    [3.1142794142929856e-07, 6.278462740043693e-06, 1.037370611603196e-06, -5.944353639540834e-05, 5.449508098207197e-06, 0.0006185006777400962, -0.0004906747097814471, -0.0077101662682025306, 0.032676157953479834, -0.06271904207605737, 0.06271238256764104, 1.3222079838017722e-19, -0.02669529648008422],
    [-1.4252383052420692e-06, 3.3766725254382607e-06, 1.3705210010226687e-05, -4.152727312598014e-05, -0.00010034031609892475, 0.0005301658520986906, 0.0003941788033158678, -0.007756507018066892, 0.02485016063621918, -0.04114395182014048, 0.036991776950104964, 1.0447039753624748e-19, -0.014457022575013457],
    [-1.6822630530002049e-06, -1.4955264485242712e-06, 1.5892879799449436e-05, -5.971632331455476e-06, -0.000148656114763447, 0.00030179066785379356, 0.0010287508719811099, -0.00683116233076102, 0.017490003457116557, -0.02532467627188082, 0.02060503994769863, 4.523241914760346e-20, -0.0074220827495408105],
    [-5.441559069593941e-07, -3.937507784931811e-06, 8.532101058090912e-06, 2.2655246969001377e-05, -0.00012915773364267384, 5.028781575543658e-05, 0.0012884202627580145, -0.005343369176075723, 0.011375781370304365, -0.01459348996495936, 0.010816736056189578, -8.281935738558521e-20, -0.0036059487399958327],
    [5.476169971773322e-07, -3.02530759728961e-06, -5.146405300014442e-07, 3.127047996032512e-05, -7.179795133902065e-05, -0.00012803615957450023, 0.0012174105597170834, -0.0037492843930048082, 0.006837117332353057, -0.00786363292050279, 0.005344239979590178, -5.719969107175588e-20, -0.0016557208090573325],
    [7.800264947294705e-07, -8.451891225360614e-07, -5.31969635564822e-06, 2.3700665982057998e-05, -1.5021562295362835e-05, -0.00020173602568674662, 0.0009575825793381656, -0.0023784697267715295, 0.0038005667849531606, -0.003960319956363859, 0.0024829724738578128, 5.59850581537031e-22, -0.0007177998465258855],
    [4.3017739104851483e-07, 6.413828173992878e-07, -5.390577715829923e-06, 1.095460658590321e-05, 1.9643129306055116e-05, -0.00019393410820488436, 0.0006532470002120512, -0.0013730382688144323, 0.001956672387735183, -0.0018641773862171187, 0.0010842702924704264, -1.661556649750429e-20, -0.00029359845556080073],
    [4.475232793421021e-08, 9.941956634275117e-07, -3.2129653781418966e-06, 1.102684031100839e-06, 3.086845820911807e-05, -0.00014685336041401172, 0.0003952375386668786, -0.0007251820221845617, 0.000934488291917026, -0.0008203895806682714, 0.00044490338232323575, 3.960617581657959e-21, -0.00011324045828118859],
    [-1.326912836521294e-07, 7.010731691099301e-07, -1.0553512401491382e-06, -3.5677780705502303e-06, 2.75883347786904e-05, -9.434939475773005e-05, 0.0002150887587846641, -0.00035197404363620464, 0.00041465974372911595, -0.00033768126567519733, 0.00017151317195739373, 4.250845677427533e-22, -4.116831337498366e-05],
];

/*
 * Log of the CDF of the normal distribution for double x.
 *
 * Let F(x) be the CDF of the standard normal distribution.
 * This implementation of log(F(x)) is based on the identities
 *
 *   F(x) = erfc(-x/√2)/2
 *        = 1 - erfc(x/√2)/2
 *
 * We use the first formula for x < -1, with erfc(z) replaced
 * by erfcx(z)*exp(-z**2) to ensure high precision for large
 * negative values when we take the logarithm:
 *
 *   log F(x) = log(erfc(-x/√2)/2)
 *            = log(erfcx(-x/√2)/2)*exp(-x**2/2))
 *            = log(erfcx(-x/√2)/2) - x**2/2
 *
 * For x >= -1, we use the second formula for F(x):
 *
 *   log F(x) = log(1 - erfc(x/√2)/2)
 *            = log1p(-erfc(x/√2)/2)
 */
fn log_ndtr_f64(x: f64) -> f64 {
    if x < -1.0 {
        let t = -x * FRAC_1_SQRT_2;
        (crate::xsf::faddeeva::erfcx_nonneg(t) / 2.0).ln() - t * t
    } else if x.abs() <= const { pow2(-55) } {
        // Unlike in xsf, return log(1/2) where it is the correctly rounded result.
        -LN_2
    } else if x < 4.0 {
        // Unlike in xsf, approximate log(Phi(x)) directly on equal-width intervals.
        // Expand three quarters into each interval to limit cancellation on the right.
        let i = ((4.0 * x).floor() + 4.0) as usize;
        let d = x - ((i as f64 + 0.75) / 4.0 - 1.0);
        let c = &LOG_NDTR_COEFFS[i];
        c[12] + (d * polevl(d, &c[..11]) + c[11])
    } else {
        // Unlike in xsf, erfc(t) / 2 is ndtr(-x), which avoids the rounding error of t
        (-crate::xsf::cephes::ndtr(-x)).ln_1p()
    }
}

/// Sign of Im Φ(z) near the log cut. Reflection leaves it unchanged (DLMF 7.4.2).
#[cold]
fn ndtr_im_sign(z: C64) -> f64 {
    let (x, y) = (z.re.abs(), z.im);
    let theta = Dd::new(x) * Dd::new(y);
    let ComplexDd(cos, sin) = ComplexDd::cis(theta.hi) * ComplexDd::cis(theta.lo);
    // Conjugate denominator of the Laplace fraction, divided by x (DLMF 7.9.1). For |xy| > 84 the
    // Hermite remainder factor n! / |2xy|^n is below ε² at n = 27.
    let t = Dd::new(y) / x;
    let inv = Dd::ONE / x / x;
    let (mut u, mut v) = (Dd::ONE, t);
    for k in (1..27).rev() {
        let q = inv * f64::from(k) / (u * u + v * v);
        (u, v) = (Dd::ONE + q * u, t - q * v);
    }
    (sin * u + cos * v).hi
}

/*
 * Log of the normal CDF for complex arguments.
 *
 * This is equivalent to log(ndtr(z)), but is more robust to overflow at $z\to\infty$.
 * This implementation uses $\erfc(z) = \exp(-z^2) w(iz)$ taking special care to select
 * the principal branch of the log function log( exp(-z^2) w(i z) )
 */
fn log_ndtr_c64(mut z: C64) -> C64 {
    // Unlike in xsf, take the log of the compensated tail where representable (DLMF 7.2.3).
    let phase = (z.re * z.im).abs();
    let large_phase = phase > crate::xsf::faddeeva::SERIES_MAX_PHASE;
    // Unlike in xsf, recover the side of the cut if rotation loses half the bits of Im Φ.
    let guard_cut = |mut tail: C64, offset: f64| {
        let cancelled = tail.im.abs() <= f64::EPSILON.sqrt() * tail.re.abs();
        if tail.re < -offset && cancelled && phase.is_finite() {
            tail.im = tail.im.copysign(ndtr_im_sign(z));
        }
        tail
    };
    if z.re > 0.0 {
        // Where `ndtr(-z)` is small, the sum below cancels; use `log(1 + w)` with `w = -ndtr(-z)`
        let w = crate::xsf::faddeeva::erfc_c64(z, 0.5) * -0.5;
        if w.norm() < 0.5 || (large_phase && w.is_finite()) {
            return crate::xsf::log::clog1p(guard_cut(w, 1.0));
        }
    } else if large_phase {
        let p = ndtr_c64(z);
        if p.linf_norm().is_normal() {
            return guard_cut(p, 0.0).ln();
        }
    }

    z *= -FRAC_1_SQRT_2;
    let x = z.re;
    let y = z.im;

    /* Compute the principal branch of $log(exp(-z^2))$, using the fact that
     * $log(e^t) = log|e^t| + i Arg(e^t)$, and that if $t = r + is$, then
     * $e^t = e^r (\cos(s) + i \sin(s))$.
     */
    let mRe_z2 = (y - x) * (x + y); // Re(-z^2), being careful of overflow
    let mIm_z2 = -2.0 * x * y; // Im(-z^2)

    let mut im = mIm_z2 % TAU;
    if im > PI {
        im -= TAU;
    }

    let val1 = c64(mRe_z2, im);

    let val2 = crate::xsf::faddeeva::w(c64(-y, x)).ln();
    let result = val1 + val2 - LN_2;

    /* Again, select the principal branch: log(z) = log|z| + i arg(z), thus
     * the imaginary part of the result should belong to [-pi, pi].
     */
    im = result.im;
    if im >= PI {
        im -= TAU;
    }
    if im < -PI {
        im += TAU;
    }

    c64(result.re, im)
}

// Student's t

/// Cumulative distribution function of Student's t distribution
///
/// Corresponds to [`scipy.special.stdtr`][stdtr].
///
/// [stdtr]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.stdtr.html
///
/// # Definition
///
/// $$
/// F_\nu(x) = \frac{1}{\sqrt{\nu} \B\left(\frac{\nu}{2}, \frac{1}{2}\right)}
/// \int_{-\infty}^x \left(1 + \frac{t^2}{\nu}\right)^{-(\nu+1)/2} \dd t
/// = 1 - \frac{1}{2} \I_{\nu/(\nu+x^2)}\left(\frac{\nu}{2}, \frac{1}{2}\right),
/// $$
///
/// where $\nu > 0$ and $x \ge 0$, with $F_\nu(-x) = 1 - F_\nu(x)$, $\B$ the beta function, and $\I$
/// the regularized incomplete beta function [^DLMF].
///
/// # See also
/// - [`stdtri`]: inverse of [`stdtr`] with respect to `x`
/// - [`stdtridf`](crate::stdtridf): inverse of [`stdtr`] with respect to `nu`
/// - [`nctdtr`](crate::nctdtr): cumulative distribution function of the noncentral t distribution
/// - [`betainc`](crate::betainc): regularized incomplete beta function $\I_x(a, b)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E2>.
#[must_use]
#[inline]
pub fn stdtr(nu: f64, x: f64) -> f64 {
    stdtr_impl(nu, x, stdtri_density_at_zero)
}

/// Allow Newton to reuse the density at zero across CDF and derivative evaluations.
#[inline]
fn stdtr_impl(nu: f64, x: f64, density: impl FnOnce(f64) -> Dd) -> f64 {
    if nu <= 0.0 || nu.is_nan() {
        f64::NAN
    } else if x == 0.0 {
        0.5
    } else if nu > 1e9 {
        // At -39 this tail is below exp(-760). At -38 even the normal term exceeds 1e-316.
        if x > -39.0 && x < -38.0 {
            stdtr_huge_tail(nu, x)
        } else {
            stdtr_huge_approx(nu, x).0
        }
    } else if nu > STDTR_TAIL_NU && x < -STDTR_TAIL_X {
        stdtr_tail(nu, x)
    } else if nu == 1.0 {
        // The reciprocal form avoids cancellation in the lower Cauchy tail.
        if x < -1.0 {
            FRAC_1_PI * (-x).recip().atan()
        } else {
            0.5 + FRAC_1_PI * x.atan()
        }
    } else if nu == 2.0 {
        // At |x| = 2^510, the upper bound 1/(2x²) is twice MIN_POSITIVE.
        if x <= -const { pow2(510) } {
            stdtr_two_tiny_tail(x)
        } else if x < 0.0 {
            // (1 + x / s) / 2 = 1 / (s (s - x)) with s = √(2 + x^2) avoids the cancellation, and
            // hypot the overflow
            let s = x.hypot(SQRT_2);
            s.recip() / (s - x)
        } else if x * x == f64::INFINITY {
            // x / sqrt(2 + x^2) would be NaN or 0
            1.0
        } else {
            f64::midpoint(1.0, x / (2.0 + x * x).sqrt())
        }
    } else {
        let t2 = x * x;
        let w = nu / (nu + t2);
        // Retain the beta argument residual for the Student t lower tail.
        // The beta path suffices near zero: the cubic CDF term is below 2^-78 for
        // |x| ≤ 2^-26 and ν ≥ 1.
        if x <= -const { pow2(-26) } && (1.0..=STDTRI_NEWTON_NU).contains(&nu) && w.is_normal() {
            let a = 0.5 * nu;
            let sum = Dd::new(x) * x + nu;
            if x > -1.5 {
                // Here a*x^2/(ν+x^2) < 9/8 and subtracting the centered series costs < 4 bits.
                let s = incbet_pseries_sum(0.5, a, t2 / sum.hi);
                let root = w.sqrt();
                let dr = (nu - sum * (Dd::new(root) * root)).hi / (2.0 * nu);
                let center = density(a) * x * (Dd::new(root) + root * dr);
                return (center * (Dd::ONE + 0.5 * s) + 0.5).hi;
            }
            if let Some(loss) = stdtri_fraction_rest(a, nu / t2, 1, a.recip(), 1.0) {
                let b = a - 0.5;
                // F = pdf(0) w^b (1-loss)/|x|. Correct the power for the quotient residual.
                let power_over_t = w.powf(b) / -x;
                if power_over_t == 0.0 {
                    // The remaining factor is below pdf(0) < 0.4 even after power rounding.
                    return 0.0;
                }
                let norm = density(a) * (Dd::ONE - loss);
                let tail = norm * power_over_t;
                let dw = (nu - sum * w).hi / nu;
                if tail.hi < f64::MIN_POSITIVE {
                    return exp_rounded_times((ln_dd(w) + dw) * b, norm / -x);
                }
                return (tail + tail.hi * (b * dw)).hi;
            }
        }
        let p = 0.5
            * if w < f64::MIN_POSITIVE && nu < 2.0 && x.is_finite() {
                // `w` underflows (and `t2` may overflow), so use the leading term of the power
                // series I_w(a, 1/2) ~ w^a / (a B(a, 1/2)) in log space, with w ~ ν / t^2 and
                // a B(a, 1/2) = Gamma(a + 1) sqrt(pi) / Gamma(a + 1/2). For nu >= 2 the tail
                // probability is subnormal at most.
                let a = 0.5 * nu;
                let lnw = nu.ln() - 2.0 * x.abs().ln();
                (a * lnw - lgam1p(a) + lgam(a + 0.5) - 0.5 * LN_PI).exp()
            } else {
                // `1 - w` is passed as well (see `betainc_xy`)
                betainc_xy(0.5 * nu, 0.5, w, t2 / (nu + t2))
            };
        if x >= 0.0 { 1.0 - p } else { p }
    }
}

#[cold]
#[inline(never)]
fn stdtr_two_tiny_tail(x: f64) -> f64 {
    // With w = 2/(2 + x²), the exact tail I_w(1, 1/2)/2 (DLMF 8.17.1–2)
    // is below 1/(2x²), which is half a minsubnormal at |x| = 2^537.
    if x <= -const { pow2(537) } {
        return 0.0;
    }
    // The next term is negligible. With t = |x| 2^-512, 1/(2x²) is 2^49/t²
    // in units of the smallest subnormal.
    let t = Dd::new(-x * const { pow2(-512) });
    (Dd::ONE / (t * t)).ldexp(49).round_subnormal_units()
}

/// Above this `nu`, `stdtr` underflows below `x = -40`, where `stdtr_tail` clamps `x`
const STDTR_TAIL_NU: f64 = 3e4;
/// Above this `nu`, `stdtri` runs Newton on `stdtr`, which then skips its lower-tail residual path
const STDTRI_NEWTON_NU: f64 = 1e3;

/// Below `-STDTR_TAIL_X`, the exponent `x^2 / 2` costs `incbet` more than the continued fractions
/// lose near their mean at `|x| = 1`
const STDTR_TAIL_X: f64 = 2.0;

/// The terms `(-u)^(k - 3) / k` of `(log1pmx(u) + u^2 / 2) / u^3` up to this `k`: as
/// `u = x^2 / nu < 40^2 / STDTR_TAIL_NU`, the next is below 1e-18 of their sum
const STDTR_TAIL_LOG_TERMS: i32 = 16;

/// `Gamma(a + 1/2) / (Gamma(a) sqrt(a)) - 1` with `a = nu / 2`, as a polynomial in `1 / nu`
/// without a constant term, from the highest power down. The next term, `-399 / (8192 nu^5)`, is
/// negligible if `nu > STDTR_TAIL_NU`.
const STDTR_GAMMA_RATIO: [f64; 4] = [-21.0 / 2048.0, 5.0 / 128.0, 1.0 / 32.0, -1.0 / 4.0];

/// The lower tail of `stdtr(nu, x)` for `nu > STDTR_TAIL_NU` and `x < -STDTR_TAIL_X`
///
/// Unlike `incbet` of `w = nu / (nu + x^2)`, where the rounding of the exponent
/// `nu / 2 ln(w) ~ -x^2 / 2` costs ~`x^2 / 4` eps, this forms the exponent from the exact `x`:
/// with `a = nu / 2` and `cf` from `incbet_cf_factor`, `I_w(a, 1/2) = cf w^a sqrt(1 - w) /
/// (a B(a, 1/2))`, where `w^a = exp(-x^2 / 2 - a log1pmx(x^2 / nu))` and
/// `sqrt(a) B(a, 1/2) = Gamma(a) sqrt(a pi) / Gamma(a + 1/2)`.
fn stdtr_tail(nu: f64, x: f64) -> f64 {
    // F underflows below -40 if ν > STDTR_TAIL_NU, and x^2 can overflow
    let t = x.max(-40.0);
    let a = 0.5 * nu;
    let t2 = Dd::new(t) * t;
    let xc = t2.hi / (nu + t2.hi);
    let (cf, _) = incbet_cf_factor(a, 0.5, nu / (nu + t2.hi), xc);
    let g = 1.0 + STDTR_GAMMA_RATIO.iter().fold(0.0, |s, &c| (s + c) / nu);
    // `a log1pmx(u)` with `u = t^2 / nu`, whose f64 rounding would cost its size (up to ~20) in
    // eps: its leading term `-a u^2 / 2` in double-double, and the rest in f64
    let u = t2 / nu;
    let rest = (3..=STDTR_TAIL_LOG_TERMS)
        .rev()
        .fold(0.0, |s, k| 1.0 / f64::from(k) - u.hi * s);
    let e = u * u * (-0.5 * a) + a * u.hi.powi(3) * rest;
    let m = 0.5 * cf * (xc / a).sqrt() / SQRT_PI * g * (-e.hi).exp() * (1.0 - e.lo);
    mul_exp_sq(m, -0.5, t)
}

#[inline]
fn stdtr_huge_approx(nu: f64, x: f64) -> (f64, f64) {
    // The normal limit with its 1/ν series, where 4 terms suffice: `incbet` loses up to ~300
    // ε for huge ν (and its continued fraction terms ~ν^2 overflow).
    //
    // F(x) = Φ(x) - φ(x) (g_1(x) / ν + g_2(x) / ν^2 + ...)
    // g_1(x) = (x^3 + x) / 4, g_2(x) = (3x^7 - 7x^5 - 5x^3 - 3x) / 96, ...
    //
    // `G` holds g_k(x) / x as polynomials in x^2, and their denominators. Where ndtr(x) doesn't
    // underflow (|x| < 38.5), the first neglected term φ g_5 / ν^5 is relatively below
    // 4.1e26 / ν^5 < 0.002 ε. Rounding x^2 costs φ(x) up to x^2 ε / 4, but the whole sum
    // is relatively below 5.6e5 / ν, so F loses < 0.25 ε. Clamping x at ±40, where φ(x)
    // underflows, keeps x^15 finite.
    const G: [(&[f64], f64); 4] = [
        (&[1.0, 1.0], 4.0),
        (&[3.0, -7.0, -5.0, -3.0], 96.0),
        (&[1.0, -11.0, 14.0, 6.0, -3.0, -15.0], 384.0),
        (&[15.0, -375.0, 2225.0, -2141.0, -939.0, -213.0, 915.0, 945.0], 92160.0),
    ];
    let t = x.clamp(-40.0, 40.0);
    let s = G
        .iter()
        .rev()
        .fold(0.0, |s, &(p, d)| (s + polevl(t * t, p) / d) / nu);
    let p = ndtr(x) - (-0.5 * t * t).exp() / SQRT_TAU * t * s;
    (p, s)
}

#[cold]
#[inline(never)]
fn stdtr_huge_tail(nu: f64, t: f64) -> f64 {
    let (p, s) = stdtr_huge_approx(nu, t);
    if p == 0.0 && s > 0.0 {
        // Combine the terms before applying their shared exponential. Compare with
        // half the smallest subnormal in units of MIN_POSITIVE, with room for rounding.
        let m = 0.5 * crate::xsf::faddeeva::erfcx(-t * FRAC_1_SQRT_2) - t * s / SQRT_TAU;
        let scaled = mul_exp_sq(m / f64::MIN_POSITIVE, -0.5, t);
        if scaled > 0.5 * f64::EPSILON * (1.0 + 12.0 * f64::EPSILON) {
            return DENORM_MIN;
        }
    }
    p
}

/// Inverse of [`stdtr`] with respect to `x`
///
/// Corresponds to [`scipy.special.stdtrit`][stdtrit], with comparable or better accuracy.
///
/// [stdtrit]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.stdtrit.html
///
/// # Definition
///
/// The $x$ with
///
/// $$
/// F_\nu(x) = \frac{1}{\sqrt{\nu} \B\left(\frac{\nu}{2}, \frac{1}{2}\right)}
/// \int_{-\infty}^x \left(1 + \frac{t^2}{\nu}\right)^{-(\nu+1)/2} \dd t = p,
/// $$
///
/// where $\nu > 0$, $0 \le p \le 1$, and $\B$ is the beta function.
///
/// - Returns $-\infty$ at $p = 0$, $\infty$ at $p = 1$, and `NaN` if $\nu \le 0$ or
///   $p \notin [0, 1]$.
///
/// # See also
/// - [`stdtr`]: cumulative distribution function of Student's t distribution
/// - [`stdtridf`](crate::stdtridf): inverse of [`stdtr`] with respect to `nu`
/// - [`nctdtrit`](crate::nctdtrit): inverse of [`nctdtr`](crate::nctdtr) with respect to `t`
#[must_use]
#[inline]
pub fn stdtri(nu: f64, p: f64) -> f64 {
    let q = p.min(1.0 - p);
    if nu <= 0.0 || !(0.0..=1.0).contains(&p) {
        f64::NAN
    } else if p == 0.0 {
        f64::NEG_INFINITY
    } else if p == 1.0 {
        f64::INFINITY
    } else if p == 0.5 {
        0.0
    } else if nu < 1e-19 {
        // |t| ~ √ν / 2 (2q)^(-1/ν) (the leading term below) overflows, since 1 - 2q ≥ 2^-53
        // gives |t| > e^1000, and that term is NaN if nu is subnormal
        f64::INFINITY.copysign(p - 0.5)
    } else if nu.is_infinite() {
        ndtri(p)
    } else if nu == 1.0 {
        // |tan(π (p - 1/2))| = cot(π q), since p - 1/2 rounds off the digits of a tiny q
        let t = cephes_cospi(q) / cephes_sinpi(q);
        if p < 0.5 { -t } else { t }
    } else if nu == 2.0 {
        // (p - 1/2) sqrt(2 / (p (1 - p))), rearranged so that it doesn't overflow for tiny p
        (2.0 * p - 1.0) / (2.0 * p * (1.0 - p)).sqrt()
    } else if nu > STDTRI_NEWTON_NU || stdtri_newton_tail(nu, q) {
        // For ν > STDTRI_NEWTON_NU and a = ν / 2, I_w(a, 1/2) ≤ w^a / √(1 - w) puts the beta
        // root w above 1/8 even for the smallest positive q, so t is finite and Newton can
        // start at Cornish-Fisher.
        // For smaller ν, stdtri_newton_tail bounds the seed and the inverse sensitivity.
        let t = stdtri_newton(nu, q, None);
        if p < 0.5 { -t } else { t }
    } else {
        // For 4 ≤ ν < 16, q ≥ 1e-6 keeps the Halley seed in |z| < 4.754 and |t| < 42.
        const HALLEY_MIN_Q: f64 = 1e-6;
        let try_power_tail = nu >= 4.0 && q < HALLEY_MIN_Q;
        if try_power_tail {
            // Positive terms give w <= w0. Cap the successive term ratios at 7/8
            // by requiring ln(w0) <= ln(7/8).
            const LN_MAX_TERM_RATIO: f64 = -0.133_531_392_624_522_63;
            let a = 0.5 * nu;
            let sn = Dd::new(nu).sqrt();
            let ln_w0 = stdtri_log_beta_root(nu, q, || sn / stdtri_density_at_zero(a));
            if ln_w0.hi <= LN_MAX_TERM_RATIO {
                let t = stdtri_power_tail(a, sn, ln_w0, true);
                return if p < 0.5 { -t } else { t };
            }
        }
        // For ν ≥ 16, also try Halley down to q = 1e-12 if the power series was skipped.
        if nu <= STDTRI_NEWTON_NU && (!try_power_tail || nu >= 16.0 && q >= 1e-12) {
            // This rejects a NaN nu. For small nu, select series inversion or centered Halley.
            if let Some(t) = stdtri_halley(nu, q) {
                return if p < 0.5 { -t } else { t };
            }
        }
        let a = 0.5 * nu;
        let y = 2.0 * q;
        let subnormal = q < f64::MIN_POSITIVE;
        if p > 0.25 && p < 0.75 {
            // Solve I_x(1/2, a) = |1 - 2p| (exact) for x = t^2 / (ν + t^2) = 1 - w, which is more
            // accurate than computing `1 - w` if x < 1/2
            let x = crate::betaincinv(0.5, a, (1.0 - 2.0 * p).abs());
            if x < 0.5 {
                let t = (nu * x / (1.0 - x)).sqrt();
                return if p < 0.5 { -t } else { t };
            }
        }
        let w = crate::betaincinv(a, 0.5, y);
        let mut t = (nu * (1.0 - w) / w).sqrt();
        if t.is_infinite() || subnormal && w < f64::EPSILON {
            // For small nu, `w` can underflow (or `nu / w` overflow), so invert the leading term
            // of the power series I_w(a, 1/2) ~ w^a / (a B(a, 1/2)) (see `stdtr`) instead. It is
            // exact if w < ε, so it's also used then if q is subnormal, where `betaincinv` is
            // inaccurate:
            //
            // - t = √(ν / w) = (y c)^(-1/2a), with c = a B(a, 1/2) / ν^a
            // - computed as a square, since y^(-1/4a) can't overflow if t doesn't
            let e = -0.25 / a;
            let c = a * crate::beta(a, 0.5) / nu.powf(a);
            t = (y.powf(e) * c.powf(e)).powi(2);
        } else if w > 0.5 || subnormal {
            // `1 - w` amplifies the rounding error of w > 1/2, and `betaincinv` is inaccurate for
            // subnormal q.
            t = stdtri_newton(nu, q, Some(t));
        }
        if p < 0.5 { -t } else { t }
    }
}

/// When the lower tail of `stdtr` suffices for Newton from the normal quantile z.
fn stdtri_newton_tail(nu: f64, q: f64) -> bool {
    // Keep z²/ν ≤ 1 in Cornish-Fisher. Integrating pdf(u) u/t above t ≥ |z| gives
    // t pdf(t)/Q(t) ≥ (ν-1) z²/(ν+z²). Require three bits of attenuation for power,
    // quotient and CDF rounding. With z² ≤ ν this requires ν ≥ 17.
    nu >= 17.0 && {
        let z2 = ndtri(q).powi(2);
        z2 <= nu && (nu - 1.0) * z2 >= 8.0 * (nu + z2)
    }
}

/// Log of the leading beta root, using `sqrt(nu) / pdf(0)` in the normalization.
fn stdtri_log_beta_root(nu: f64, q: f64, norm: impl FnOnce() -> Dd) -> Dd {
    let a = 0.5 * nu;
    if nu <= 0.125 {
        // Gamma duplication gives ln(a B(a, 1/2)) / a = 2 ln(2) + (2 lgam1p(a) -
        // lgam1p(2a)) / a. Cancel the linear terms in the Taylor series before dividing by a.
        // At ν ≤ 1/8 the first omitted term is below 1e-19.
        static COEFFS: LazyLock<[f64; 19]> = LazyLock::new(|| {
            array::from_fn(|i| {
                let k = i32::try_from(i).unwrap() + 2;
                (1.0 - pow2(1 - k)) * ZETA[i] / f64::from(k)
            })
        });
        let s = COEFFS.iter().rev().fold(0.0, |s, &c| -nu * (s + c));
        ln_dd(2.0 * q) / a + 2.0 * (Dd::LN_2 + s)
    } else {
        // Combine the logarithms after scaling q, including subnormal probabilities.
        let (m, e) = frexp_f64(q);
        (ln_dd(m * norm()) + Dd::LN_2 * f64::from(e)) / a
    }
}

/// Invert the beta power series from the leading root `w0` and scale by `sn = sqrt(nu)`.
fn stdtri_power_tail(a: f64, sn: Dd, ln_w0: Dd, precise_complement: bool) -> f64 {
    /// Maximum Halley steps after the quadratic correction in the power tail.
    const POWER_TAIL_MAX_STEPS: usize = 7;

    let w0 = ln_w0.hi.exp();
    let ln_t0 = -0.5 * ln_w0;
    // Solve w^a (1 + a s(w)) = w0^a with the beta power series.
    let ln_t = if w0 <= const { pow2(-28) } {
        // The linear correction to ln(t) has error O(w0^2).
        ln_t0 + (0.25 / (a + 1.0) - 0.5) * w0
    } else {
        // Above the small-ν bound of 1/2, the omitted terms decay more slowly
        // and 1 - w amplifies the root error.
        let term_tol = if ln_w0.hi > -LN_2 {
            f64::EPSILON / 128.0
        } else {
            f64::EPSILON / 16.0
        };
        // Halley on l = ln(w / w0), where F(l) = l + ln(1 + a s(w)) / a.
        // Revert through the quadratic term in w0.
        let u = a + 1.0;
        let mut l = -0.5 * w0 / u + (1.0 - 2.0 * a * u) * w0 * w0 / (8.0 * u * u * (a + 2.0));
        for _ in 0..POWER_TAIL_MAX_STEPS {
            let w = w0 * l.exp();
            let s = a * incbet_pseries_sum_to(a, 0.5, w, term_tol);
            let g = (1.0 + s) * (1.0 - w).sqrt();
            let d = (l + s.ln_1p() / a) * g;
            let k = 0.5 * w / (1.0 - w) + a * (1.0 - g.recip());
            let dl = d / (1.0 - 0.5 * d * k);
            l -= dl;
            if dl.abs() <= f64::EPSILON / 16.0 {
                break;
            }
        }
        if precise_complement {
            // Form 1 - w in double-double to preserve accuracy near 7/8.
            let ln_w = ln_w0 + l;
            let ln_x = ln_dd(1.0 - ln_w.exp());
            0.5 * (ln_x - ln_w)
        } else {
            ln_t0 + 0.5 * ((-w0 * l.exp()).ln_1p() - l)
        }
    };
    exp_rounded_times(ln_t, sn)
}

fn stdtri_halley(nu: f64, q: f64) -> Option<f64> {
    let a = 0.5 * nu;
    let small_nu = nu < 4.0;
    let center = Dd::new(0.5) - q;
    // The duplication formula can dispatch directly to the tail before computing the density.
    let pdf0 = LazyCell::new(|| stdtri_density_at_zero(a));
    let sn = LazyCell::new(|| Dd::new(nu).sqrt());
    let (mut t, err) = if small_nu {
        let ln_w0 = stdtri_log_beta_root(nu, q, || *sn / *pdf0);
        if ln_w0.hi <= -LN_2 {
            return Some(stdtri_power_tail(a, *sn, ln_w0, false));
        }
        (center.hi / pdf0.hi, 0.0)
    } else {
        let (t, err) = stdtri_cornish_fisher(nu, ndtri(q));
        (-t, err)
    };
    let pdf0 = *pdf0;
    let t2 = t * t;
    let sum = nu + t2;
    let v = t / sum.sqrt();
    if small_nu || a * v * v <= 1.0 {
        if let Some(t) = stdtri_center(a, center, *sn * pdf0, *sn, v) {
            return Some(t);
        }
    } else if err > 3e-6 * nu {
        // The seed is off by about err / ν. Past this empirical cutoff, an f64 Halley step
        // first usually saves a double-double step.
        let (cf, cut_off) = incbet_cf_factor(a, 0.5, nu / sum, t2 / sum);
        let pdf = stdtri_density_factor(a, t2 / nu) * pdf0.hi;
        if !cut_off {
            t = stdtri_halley_update(t, cf * t / nu - q / pdf, a, sum).map_or(t, |(next, ..)| next);
        }
    }
    for remaining in (0..8).rev() {
        let t2 = Dd::new(t) * t;
        let sum = t2 + nu;
        let x = t2 / sum;
        let w = Dd::ONE - x;
        let centered = small_nu || a * x.hi <= 1.0;
        let (residual, pdf) = if centered {
            // Centered beta series (DLMF 8.17.7), with √x = t √(w / ν).
            // The w0 > 1/2 dispatch bounds the small-ν root by x < 2/3, so use the series.
            let sum = if small_nu {
                incbet_pseries_sum_to(0.5, a, x.hi, f64::EPSILON / 16.0)
            } else {
                incbet_pseries_sum(0.5, a, x.hi)
            };
            let s = Dd::ONE + 0.5 * sum;
            let pdf = stdtri_density_factor(a, t2.hi / nu) * pdf0.hi;
            ((center - s * pdf0 * t * w.sqrt()).hi, pdf)
        } else {
            let cf = stdtri_tail_fraction(a, w, x)?;
            // For Q = I_w(a, 1/2) / 2, Q / pdf = cf t / ν.
            let pdf = (ln_dd(w) * (Dd::new(a) + 0.5)).exp() * pdf0;
            ((pdf * cf * t / nu - q).hi, pdf.hi)
        };
        let (next, dt, rounding) = stdtri_halley_update(t, residual / pdf, a, sum.hi)?;
        let d = dt.abs();
        if d <= f64::EPSILON * t {
            return Some(next);
        }
        // Keep both residual evaluations on the tail fraction, where convergents bound the error.
        // The 8 eps slack covers rewriting the a * x > 1 dispatch in t.
        let tail = !centered && (a - 1.0) * t.min(next).powi(2) > nu * (1.0 + 8.0 * f64::EPSILON);
        if tail && remaining > 0 {
            // Bound exact-arithmetic Halley truncation using the derivatives of log(pdf).
            let k = (a + 0.5) / sum.hi;
            let remainder = 4.0 * k * (1.0 + k * t2.hi) * d * d * d;
            // The convergent gap bounds each fraction's relative truncation by ε/64. Allow for
            // both steps and their roundoff. Both share the approximate pdf0, which cancels.
            let step_error = f64::EPSILON * (q / (16.0 * pdf) + 8.0 * d);
            // Half the smaller adjacent spacing.
            let half_ulp = 0.5 * (next - next.next_down());
            if rounding.abs() + remainder + step_error < half_ulp {
                return Some(next);
            }
        }
        t = next;
    }
    None
}

#[inline]
fn stdtri_halley_update(t: f64, step: f64, a: f64, sum: f64) -> Option<(f64, f64, f64)> {
    // Preserve the Newton direction and limit the displacement to twice the Newton step.
    let correction = 1.0 - step * (a + 0.5) * t / sum;
    let dt = step / correction;
    let (next, rounding) = two_sum(t, dt);
    (correction >= 0.5 && next > 0.0 && next.is_finite()).then_some((next, dt, rounding))
}

/// Invert the centered beta series in `v = t / sqrt(nu + t²)`.
/// The centered probability is `c v S(v²)` and its derivative is `c (1 - v²)^(a - 1)`.
fn stdtri_center(a: f64, center: Dd, c: Dd, sn: Dd, mut v: f64) -> Option<f64> {
    /// Match the Halley iteration budget in `stdtri_halley` before falling back to it.
    const CENTER_MAX_STEPS: usize = 8;
    /// A step this short keeps the second derivative of log(pdf) nearly constant.
    const STEP_FRACTION: f64 = 1.0 / 64.0;
    for _ in 0..CENTER_MAX_STEPS {
        let x = Dd::new(v) * v;
        let w = 1.0 - x.hi;
        if !(v > 0.0 && x.hi < 2.0 / 3.0 && (a < 2.0 || a * x.hi <= 1.0)) {
            break;
        }
        // The terms shrink by at least 1/3, bounding the omitted residual by c * v * ε / 32.
        let s = 0.5 * incbet_pseries_sum_to(0.5, a, x.hi, f64::EPSILON / 32.0);
        let pdf = ((a - 1.0) * (-x.hi).ln_1p()).exp();
        // `2 x S'(x) = pdf - S(x)` for the centered series `S(x) = 1 + s`.
        let ds = 0.5 * x.lo / x.hi * (pdf - 1.0 - s);
        let yv = Dd::new(v) + Dd::new(s) * v + ds * v;
        let f = (center - c * yv).hi;
        let d = f / (c.hi * pdf);
        let dv = d / (1.0 - d * (a - 1.0) * v / w);
        let h = dv.abs();
        let k = a * x.hi;
        // Limit the step to min(v, w/v)/64 and the cubic remainder to relative ε/128 in t.
        // The inverse change of variable to t amplifies a relative error in v by 1/w.
        let truncation = 16.0 * (a - 1.0).abs() * (1.0 + k) * h * h * h / (w * w);
        if h <= STEP_FRACTION * v.min(w / v) && truncation <= (f64::EPSILON / 128.0) * v * w {
            let v = Dd::new(v) + dv;
            return Some((sn * v / (Dd::ONE - v * v).sqrt()).hi);
        }
        v += dv;
    }
    None
}

/// Maximum pairs of continued-fraction convergents in the Halley search window.
const STDTRI_FRACTION_PAIRS: u32 = 128;

/// The second Cephes beta fraction with b = 1/2, from the Pfaff transformation of
/// 2F1(a + 1/2, 1; a + 1; w). Its coefficients are positive for b = 1/2.
fn stdtri_tail_fraction(a: f64, w: Dd, x: Dd) -> Option<Dd> {
    let z = w / x;
    let a = Dd::new(a);
    // Scale convergent j by a * (a + 1) * ... * (a + j) to cancel the divisions.
    let (mut prev_num, mut prev_den) = (Dd::ZERO, Dd::ONE);
    let (mut num, mut den) = (a, a);
    for m in 0..STDTRI_FRACTION_PAIRS {
        let k = 2 * m + 1;
        let (odd, odd_scale) = stdtri_fraction_coeff(a, k, |b, c| z * c * b);
        prev_num = odd_scale * num + odd * prev_num;
        prev_den = odd_scale * den + odd * prev_den;
        let (even, even_scale) = stdtri_fraction_coeff(a, k + 1, |b, c| z * b * c);
        let next_num = even_scale * prev_num + even * num;
        let next_den = even_scale * prev_den + even * den;

        // Adjacent convergents bracket the fraction. Compare cross products to bound the
        // relative truncation error before dividing. Retain the low bits for the residual. A gap
        // below ε / 64 is negligible in the step, and 128 pairs close it in this window.
        let product = next_num * prev_den;
        let gap = (prev_num * next_den - product).abs().hi / product.hi;
        if gap <= f64::EPSILON / 64.0 {
            return Some(next_num / (next_den * x));
        }
        // The initial gap bounds the remaining loss. At 8 eps per pair over 128 pairs,
        // a gap of 2^-17 budgets ε/128 for roundoff and leaves ε/128 for truncation.
        if gap <= const { pow2(-17) }
            && let Some(loss) =
                stdtri_fraction_rest(a.hi, z.hi, k + 2, prev_den.hi / next_den.hi, gap)
        {
            return Some((next_num - loss * next_num) / (next_den * x));
        }
        (num, den) = (next_num, next_den);
        // Keep the cross products in range with a common, exact scale.
        if den.hi > pow2(256) {
            let scale = pow2(-256);
            (prev_num, prev_den) = (prev_num.mul_pwr2(scale), prev_den.mul_pwr2(scale));
            (num, den) = (num.mul_pwr2(scale), den.mul_pwr2(scale));
        }
    }
    None
}

/// Numerator and denominator coefficient of the Student t tail fraction, at index `k >= 1`.
/// The caller controls the numerator's multiplication order.
#[inline]
fn stdtri_fraction_coeff<T: Copy + Add<f64, Output = T>>(
    a: T,
    k: u32,
    num: impl FnOnce(f64, T) -> T,
) -> (T, T) {
    let m = f64::from((k - 1) / 2);
    let b = a + m;
    let n = if k.is_multiple_of(2) {
        num(m + 1.0, b + 0.5)
    } else {
        num(m + 0.5, b)
    };
    (n, a + f64::from(k))
}

/// Relative decrease from the remaining even convergents.
fn stdtri_fraction_rest(a: f64, z: f64, first: u32, mut r: f64, gap: f64) -> Option<f64> {
    let tol = f64::EPSILON / 128.0;
    // Track the gap scaled by r = D_odd / D_even, so a pair needs one division.
    let mut g = gap * r;
    let mut sum = 0.0;
    let numerator = |b, c| z * b * c;
    for k in (first..2 * STDTRI_FRACTION_PAIRS).step_by(2) {
        let (odd, d_odd) = stdtri_fraction_coeff(a, k, numerator);
        let (even, d_even) = stdtri_fraction_coeff(a, k + 1, numerator);
        let u = d_odd + odd * r;
        let inv = (d_even * u + even).recip();
        r = u * inv;
        let h = g * odd * inv;
        sum += h * d_even;
        g = h * (even * inv);
        if g <= tol * r {
            return Some(sum);
        }
    }
    None
}

/// Standard normal density at zero.
pub(crate) const INV_SQRT_TAU: Dd = dd(0.398_942_280_401_432_7, -2.492_327_202_277_73e-17);

/// Scale a normal integral by its leading exponential, retaining the low part of the exponent.
pub(super) fn scale_normal(m: Dd, exponent: Dd) -> f64 {
    // Adding 1.5 * 2^52 rounds to an integer. Split ln 2 so that k times its high part (21 bits) or
    // its middle part (32 bits) is exact.
    const ROUND: f64 = 1.5 * pow2(52);
    const LN_2_HI: f64 = f64::from_bits(LN_2.to_bits() & !((1 << 32) - 1));
    const LN_2_MID: f64 = LN_2 - LN_2_HI;
    let y = exponent.hi * LOG2_E;
    if y < -1022.0 {
        return m.hi * exponent.hi.exp();
    }
    let k = (y + ROUND) - ROUND;
    // Reduce the exponent before rounding. Add the small correction to m last, splitting m.hi x
    // without FMA.
    let r = (exponent.hi - k * LN_2_HI - k * LN_2_MID) + (exponent.lo - k * Dd::LN_2.lo);
    let x = r.exp_m1();
    let (p, p_lo) = two_prod_split(m.hi, x);
    (m.hi + (p + (p_lo + m.lo * (1.0 + x)))) * pow2(k as i32)
}

fn stdtri_density_at_zero(a: f64) -> Dd {
    // Interpolate (Γ(x+1/2)/(√x Γ(x))-1)/u in 6u-1, with u = 1/(1+2x), x ≥ 1.
    // mpmath.chebyfit at 75 digits, 24 Chebyshev roots on [-1, 1], constant split into two words.
    #[rustfmt::skip]
    const COEFFS: [f64; 23] = [
        6.853724700866551e-13, -9.54661268967312e-13, -3.710906180090384e-12,
        8.058298378493185e-12, -1.971900623344862e-13, -1.2266508173105708e-11,
        2.622713104243982e-11, -6.754351598970776e-11, 1.1481212360889771e-10,
        -5.089726471408388e-13, -6.741341062216875e-10, 2.340917112752596e-09,
        -4.3898583596024124e-09, -2.4520039322847144e-09, 3.3589367859731214e-08,
        -1.7297097127110766e-07, -5.621542813971545e-08, -1.8603027103562034e-07,
        -1.5097362173625986e-05, -4.540241146239433e-05, -0.0002721822402271871,
        -0.004811021912723666, -0.04537230466622595,
    ];
    const C0: Dd = dd(-0.2908028283111324, -2.2616781634960345e-17);
    let x = if a < 1.0 { Dd::ONE + a } else { Dd::new(a) };
    let den = x.mul_pwr2(2.0) + 1.0;
    let r = den.hi.recip();
    let u = Dd::new(r) + r * (1.0 - den * r).hi;
    let y = u * 6.0 - 1.0;
    let f = INV_SQRT_TAU * (Dd::ONE + u * (C0 + y * polevl(y.hi, &COEFFS)));
    if a >= 1.0 {
        return f;
    }
    f * (x * a).sqrt() / (Dd::new(a) + 0.5)
}

// Student t density divided by its value at zero (differentiate DLMF 8.17.1-2).
fn stdtri_density_factor(a: f64, t2_over_nu: f64) -> f64 {
    (-(a + 0.5) * t2_over_nu.ln_1p()).exp()
}

/// The `t > 0` with `stdtr(nu, -t) = q`, by Newton's method on `ln(stdtr)`
///
/// It starts from `start` or from the Cornish-Fisher expansion.
fn stdtri_newton(nu: f64, q: f64, start: Option<f64>) -> f64 {
    let a = 0.5 * nu;
    let subnormal = q < f64::MIN_POSITIVE;
    let (mut t, err) = start.map_or_else(
        || {
            let (t, err) = stdtri_cornish_fisher(nu, ndtri(q));
            (-t, err)
        },
        |t| (t, 1.0),
    );
    // Accept an accurate Cornish-Fisher seed before computing the beta normalization.
    let tol = 4.0 * f64::EPSILON;
    if err <= tol * t {
        return t;
    }
    let pdf0 = LazyCell::new(|| stdtri_density_at_zero(a));
    // Both are 1 / pdf(0). The tail start shares pdf(0) with `stdtr`, the other starts keep
    // the beta form they were measured with.
    let c = if nu <= STDTRI_NEWTON_NU && start.is_none() {
        pdf0.hi.recip()
    } else {
        nu.sqrt() * crate::beta(a, 0.5)
    };
    for _ in 0..20 {
        let (ln_fq, f_pdf) = if subnormal && nu <= 3e5 {
            // A subnormal `stdtr` has too few digits, so use ln(stdtr(ν, -t)) =
            // ln(w^a s / (ν B(a, 1/2))) with s = 2F1(a, 1/2; a + 1; w) (DLMF 8.17.7), from the
            // power series of `incbet`, and stdtr / pdf = s / √(ν w). For ν > 3e5 its ~ν / 40
            // terms are too many, but then the Cornish-Fisher start is accurate to ~eps.
            let r = t * t / nu;
            let w = (1.0 + r).recip();
            let s = 1.0 + a * incbet_pseries_sum(a, 0.5, w);
            let ln_f = (s / (nu.sqrt() * c)).ln() - a * r.ln_1p();
            (ln_f - q.ln(), s / (nu * w).sqrt())
        } else {
            let f = stdtr_impl(nu, -t, |_| *pdf0);
            let pdf = stdtri_density_factor(a, t * t / nu) / c;
            ((f / q).ln(), f / pdf)
        };
        let dt = ln_fq * f_pdf;
        t += dt;
        if dt.abs() <= tol * t {
            break;
        }
    }
    t
}

/// Cornish-Fisher expansion of the Student t quantile in terms of the normal quantile `z`, up to
/// order 1 / nu^4 (A&S 26.7.5), and the magnitude of that last term
fn stdtri_cornish_fisher(nu: f64, z: f64) -> (f64, f64) {
    let z2 = z * z;
    let g1 = (z2 + 1.0) / 4.0;
    let g2 = ((5.0 * z2 + 16.0) * z2 + 3.0) / 96.0;
    let g3 = (((3.0 * z2 + 19.0) * z2 + 17.0) * z2 - 15.0) / 384.0;
    let g4 = ((((79.0 * z2 + 776.0) * z2 + 1482.0) * z2 - 1920.0) * z2 - 945.0) / 92160.0;
    let t = z * (1.0 + (g1 + (g2 + (g3 + g4 / nu) / nu) / nu) / nu);
    (t, (z * g4 / nu.powi(4)).abs())
}

// Normal

/// Cumulative distribution function of the standard normal distribution, $\Phi(z)$
///
/// Corresponds to [`scipy.special.ndtr`][ndtr].
///
/// [ndtr]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ndtr.html
///
/// # Definition
///
/// $$
/// \Phi(z) = \frac{1}{\sqrt{2\pi}} \int_{-\infty}^z e^{-t^2/2} \dd t
/// = \frac{1}{2} \erfc\left(-\frac{z}{\sqrt{2}}\right),
/// $$
///
/// where $z$ is real or complex, and $\erfc$ is the complementary error function [^DLMF].
///
/// # See also
/// - [`log_ndtr`]: logarithm of $\Phi(z)$
/// - [`ndtri`]: inverse of $\Phi$, the probit function
/// - [`erfc`](crate::erfc): complementary error function $\erfc(z)$
/// - [`erf`](crate::erf): error function $\erf(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/7.2.E2>.
#[must_use]
#[inline]
pub fn ndtr<T: StatsArg>(z: T) -> T {
    z.ndtr()
}

/// Logarithm of [`ndtr`], $\ln \Phi(z)$
///
/// Corresponds to [`scipy.special.log_ndtr`][log_ndtr].
///
/// [log_ndtr]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.log_ndtr.html
///
/// # Definition
///
/// $$
/// \ln \Phi(z), \qquad
/// \Phi(z) = \frac{1}{\sqrt{2\pi}} \int_{-\infty}^z e^{-t^2/2} \dd t
/// = \frac{1}{2} \erfc\left(-\frac{z}{\sqrt{2}}\right),
/// $$
///
/// where $z$ is real or complex, and $\erfc$ is the complementary error function [^DLMF].
///
/// # See also
/// - [`ndtr`]: cumulative distribution function of the standard normal distribution, $\Phi(z)$
/// - [`ndtri_exp`](crate::ndtri_exp): inverse of [`log_ndtr`]
/// - [`erf`](crate::erf): error function $\erf(z)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/7.2.E2>.
#[must_use]
#[inline]
pub fn log_ndtr<T: StatsArg>(z: T) -> T {
    z.log_ndtr()
}

/// Inverse of [`ndtr`], the probit function $\Phi^{-1}(x)$
///
/// Corresponds to [`scipy.special.ndtri`][ndtri].
///
/// [ndtri]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ndtri.html
///
/// # Definition
///
/// The $y$ with
///
/// $$
/// \Phi(y) = \frac{1}{\sqrt{2\pi}} \int_{-\infty}^y e^{-t^2/2} \dd t = x,
/// $$
///
/// where $0 \le x \le 1$.
///
/// - Returns $-\infty$ at $x = 0$, $\infty$ at $x = 1$, and `NaN` if $x \notin [0, 1]$.
///
/// # See also
/// - [`ndtr`]: cumulative distribution function of the standard normal distribution, $\Phi(z)$
/// - [`nrdtrimn`]: inverse of the normal distribution function with respect to the mean
/// - [`nrdtrisd`]: inverse of the normal distribution function with respect to the standard
///   deviation
/// - [`erfinv`](crate::erfinv): inverse error function $\erf^{-1}(z)$
#[doc(alias = "probit")]
#[must_use]
#[inline]
pub fn ndtri(x: f64) -> f64 {
    crate::xsf::cephes::ndtri(x)
}

/// Inverse of the normal distribution function with respect to the mean
///
/// Corresponds to [`scipy.special.nrdtrimn`][nrdtrimn], and `xsf::nrdtrimn`.
///
/// [nrdtrimn]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.nrdtrimn.html
///
/// # Definition
///
/// The $\mu$ with
///
/// $$
/// \Phi\left(\frac{x - \mu}{\sigma}\right) = p,
/// $$
///
/// where $\sigma > 0$ is `std`, $0 < p < 1$, and $\Phi$ is the standard normal distribution
/// function [`ndtr`].
///
/// - Returns `NaN` if $\sigma \le 0$ or $p \notin (0, 1)$.
///
/// # See also
/// - [`nrdtrisd`]: inverse of the normal distribution function with respect to the standard
///   deviation
/// - [`ndtri`]: inverse of [`ndtr`], the probit function $\Phi^{-1}(x)$
#[must_use]
#[inline]
pub fn nrdtrimn(p: f64, std: f64, x: f64) -> f64 {
    if std.is_nan() || std <= 0.0 || p.is_nan() || p <= 0.0 || p >= 1.0 || x.is_nan() {
        f64::NAN
    } else {
        x - std * crate::xsf::cephes::ndtri(p)
    }
}

/// Inverse of the normal distribution function with respect to the standard deviation
///
/// Corresponds to [`scipy.special.nrdtrisd`][nrdtrisd], and `xsf::nrdtrisd`.
///
/// [nrdtrisd]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.nrdtrisd.html
///
/// # Definition
///
/// The $\sigma$ with
///
/// $$
/// \Phi\left(\frac{x - \mu}{\sigma}\right) = p,
/// $$
///
/// where $\mu$ is `mean`, $0 < p < 1$, and $\Phi$ is the standard normal distribution function
/// [`ndtr`].
///
/// - Returns `NaN` if $p \notin (0, 1)$.
///
/// # See also
/// - [`nrdtrimn`]: inverse of the normal distribution function with respect to the mean
/// - [`ndtri`]: inverse of [`ndtr`], the probit function $\Phi^{-1}(x)$
#[must_use]
#[inline]
pub fn nrdtrisd(mean: f64, p: f64, x: f64) -> f64 {
    if mean.is_nan() || p.is_nan() || x.is_nan() || p <= 0.0 || p >= 1.0 {
        f64::NAN
    } else {
        (x - mean) / crate::xsf::cephes::ndtri(p)
    }
}

// Positive nodes and weights of Gauss-Legendre rules on [-1, 1].
const VM_GL24: [(f64, f64); 12] = [
    (0.995_187_219_997_021_3, 0.012_341_229_799_987_2),
    (0.974_728_555_971_309_5, 0.028_531_388_628_933_663),
    (0.938_274_552_002_732_8, 0.044_277_438_817_419_81),
    (0.886_415_527_004_401_1, 0.059_298_584_915_436_78),
    (0.820_001_985_973_903, 0.073_346_481_411_080_3),
    (0.740_124_191_578_554_4, 0.086_190_161_531_953_27),
    (0.648_093_651_936_975_5, 0.097_618_652_104_113_88),
    (0.545_421_471_388_839_6, 0.107_444_270_115_965_63),
    (0.433_793_507_626_045_1, 0.115_505_668_053_725_6),
    (0.315_042_679_696_163_4, 0.121_670_472_927_803_39),
    (0.191_118_867_473_616_3, 0.125_837_456_346_828_3),
    (0.064_056_892_862_605_63, 0.127_938_195_346_752_16),
];
// Empirical upper limit for the shorter 28-point rule.
const VM_GL28_MAX_K: f64 = 10.0;
const VM_GL28: [(f64, f64); 14] = [
    (0.996_442_497_573_954_4, 0.009_124_282_593_094_517),
    (0.981_303_165_370_872_7, 0.021_132_112_592_771_26),
    (0.954_259_280_628_938_2, 0.032_901_427_782_304_38),
    (0.915_633_026_392_132_1, 0.044_272_934_759_004_23),
    (0.865_892_522_574_395_1, 0.055_107_345_675_716_75),
    (0.805_641_370_917_179_1, 0.065_272_923_966_999_6),
    (0.735_610_878_013_631_8, 0.074_646_214_234_568_78),
    (0.656_651_094_038_865, 0.083_113_417_228_901_21),
    (0.569_720_471_811_401_7, 0.090_571_744_393_032_84),
    (0.475_874_224_955_118_3, 0.096_930_657_997_929_92),
    (0.376_251_516_089_078_7, 0.102_112_967_578_060_76),
    (0.272_061_627_635_178_1, 0.106_055_765_922_846_42),
    (0.164_569_282_133_380_76, 0.108_711_192_258_294_13),
    (0.055_079_289_884_034_27, 0.110_047_013_016_475_2),
];
const VM_GL40: [(f64, f64); 20] = [
    (0.998_237_709_710_559_3, 0.004_521_277_098_533_191),
    (0.990_726_238_699_457, 0.010_498_284_531_152_813),
    (0.977_259_949_983_774_3, 0.016_421_058_381_907_89),
    (0.957_916_819_213_791_7, 0.022_245_849_194_166_96),
    (0.932_812_808_278_676_5, 0.027_937_006_980_023_4),
    (0.902_098_806_968_874_3, 0.033_460_195_282_547_844),
    (0.865_959_503_212_259_5, 0.038_782_167_974_472_016),
    (0.824_612_230_833_311_7, 0.043_870_908_185_673_27),
    (0.778_305_651_426_519_4, 0.048_695_807_635_072_23),
    (0.727_318_255_189_927_1, 0.053_227_846_983_936_82),
    (0.671_956_684_614_179_6, 0.057_439_769_099_391_55),
    (0.612_553_889_667_980_2, 0.061_306_242_492_928_94),
    (0.549_467_125_095_128_2, 0.064_804_013_456_601_04),
    (0.483_075_801_686_178_7, 0.067_912_045_815_233_9),
    (0.413_779_204_371_605, 0.070_611_647_391_286_78),
    (0.341_994_090_825_758_5, 0.072_886_582_395_804_06),
    (0.268_152_185_007_253_7, 0.074_723_169_057_968_26),
    (0.192_697_580_701_371_1, 0.076_110_361_900_626_24),
    (0.116_084_070_675_255_21, 0.077_039_818_164_247_97),
    (0.038_772_417_506_050_82, 0.077_505_947_978_424_8),
];

/// Fourier CDF using I_n(k) / scale^n, with step = 2*scale/k (one at k = 0).
// Unlike in xsf, combine Miller recurrence with Clenshaw summation and normalize once by I_0.
fn von_mises_cdf_series<const N: usize>(x: f64, scale: f64, step: f64) -> f64 {
    let (sin, cos) = x.abs().sin_cos();
    let cos_step = 2.0 * scale * cos;
    let scale_sq = scale * scale;
    let (mut bessel, mut next_bessel) = (1.0, 0.0);
    let (mut sum, mut next_sum) = (0.0, 0.0);
    for n in (1..=N).rev() {
        let n = n as f64;
        (sum, next_sum) = (bessel / n + (cos_step * sum - scale_sq * next_sum), sum);
        (bessel, next_bessel) = (n * step * bessel + scale_sq * next_bessel, bessel);
    }

    let (area, lo) = two_sum(0.5 * x.abs(), (scale * sin) * (sum / bessel));
    if area <= FRAC_PI_4 {
        return 0.5 + (area / PI).copysign(x);
    }
    // Unlike in xsf, subtract from split π/2 where the leading subtraction is exact.
    let tail = ((Dd::FRAC_PI_2.hi - area) + (Dd::FRAC_PI_2.lo - lo)) / PI;
    if x > 0.0 { 1.0 - tail } else { tail }
}

/// `von_mises_cdf(k, x)` for `-pi <= x <= 0`, with `a = 2k s^2`.
///
/// With `u = sin(-theta/2)` or `w = cos(theta/2)`, the integral of the density over `[-pi, x]` is
/// `int_s^1 exp(-2k u^2) / sqrt(1 - u^2) du = int_0^c exp(-2k (1 - w^2)) / sqrt(1 - w^2) dw`,
/// divided by `pi i0e(k)`, where `s = sin(-x/2)` and `c = cos(x/2)`.
// Unlike in xsf, use Gauss quadrature outside the Fourier series region.
fn von_mises_cdf_left(k: f64, s: f64, c: f64, a: f64) -> f64 {
    // Round -MINLOG up to an integer so exp(-a) and exp(-k) round to zero at the cutoff.
    const EXP_ZERO_CUTOFF: f64 = ((-MINLOG) as u32 + 1) as f64;

    if a >= EXP_ZERO_CUTOFF && k >= EXP_ZERO_CUTOFF {
        return 0.0;
    }
    let t = k * (2.0 * c * c);
    let norm = PI * crate::xsf::cephes::i0e(k);

    if a >= 10.0 && t >= 40.0 {
        // Gauss-Laguerre in `tau = 2k (u^2 - s^2)`, from 0 to `t` (at u = 1), without the nodes
        // near the singularity at `t`, and with `sqrt(t)` (which can overflow) factored out
        let g: f64 = LAGUERRE_X20
            .iter()
            .zip(&LAGUERRE_W20)
            .filter(|&(&z, _)| z < t - 1.0)
            .map(|(&z, &w)| w / ((a + z).sqrt() * (1.0 - z / t).sqrt()))
            .sum();
        return (-a).exp() * (g / (2.0 * norm * k.sqrt() * (SQRT_2 * c)));
    }

    // `exp(-2k |v^2 - v0^2|) / sqrt(1 - v^2)`, with `dv = |v - v0|`
    let f = |v: f64, dv: f64, v0: f64| {
        (-k * (2.0 * dv * (v + v0))).exp() / ((1.0 - v) * (1.0 + v)).sqrt()
    };
    let mut sum = 0.0;
    if s < FRAC_1_SQRT_2 {
        // the `u` integral over `[s, 1/sqrt(2)]`, cut off where the integrand drops below e^-40
        let r = (FRAC_1_SQRT_2.min((s * s + 20.0 / k).sqrt()) - s) / 2.0;
        let mut g = 0.0;
        for &(z, w) in &VM_GL24 {
            let (d1, d2) = (r * (1.0 - z), r * (1.0 + z));
            g += w * (f(s + d1, d1, s) + f(s + d2, d2, s));
        }
        sum += (-a).exp() * (r * g / norm);
    }
    // the `w` integral over `[0, min(c, 1/sqrt(2))]`, with an even integrand, unless negligible
    let full_w_interval = c <= FRAC_1_SQRT_2;
    let (h, e) = if full_w_interval {
        (c, a)
    } else {
        (FRAC_1_SQRT_2, k)
    };
    if e - a < 40.0 {
        let use_gl28 = k <= VM_GL28_MAX_K;
        let nodes = if use_gl28 { &VM_GL28[..] } else { &VM_GL40[..] };
        let g: f64 = nodes
            .iter()
            .map(|&(z, w)| w * f(h * z, h * (1.0 - z), h))
            .sum();
        let scale = if use_gl28 && full_w_interval {
            // First-order correction from e to 2k - t. For capped h the exponent is exactly k.
            (-e).exp() * (1.0 + ((e - 2.0 * k) + t))
        } else {
            (-e).exp()
        };
        sum += scale * (h * g / norm);
    }
    // The left half has probability 1/2.
    sum.min(0.5)
}

/// Cumulative distribution function of the von Mises distribution
///
/// Corresponds to `xsf::von_mises_cdf`, which is used by
/// [`scipy.stats.vonmises`][vonmises].
///
/// [vonmises]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.vonmises.html
///
/// # Definition
///
/// $$
/// F_\kappa(x) = \frac{1}{2\pi I_0(\kappa)} \int_{-\pi}^x e^{\kappa \cos t} \dd t,
/// $$
///
/// where $\kappa \ge 0$ is `k`, $-\pi \le x \le \pi$, and $I_0$ is the modified Bessel function of
/// the first kind. Periodicity, $F_\kappa(x + 2\pi) = F_\kappa(x) + 1$, extends it to all real $x$.
///
/// - Returns `NaN` if $\kappa < 0$.
///
/// # See also
/// - [`bessel_i0`](crate::bessel_i0): modified Bessel function of the first kind of order 0,
///   $I_0(x)$
#[must_use]
pub fn von_mises_cdf(k: f64, x: f64) -> f64 {
    // For each (max k, N) pair, the density bound 2*(N+2)*(k/2)^(N+1)/(N+1)! is below EPSILON.
    const SHORTEST_SERIES_MAX_K: f64 = 0.5;
    const SHORTEST_SERIES_TERMS: usize = 12;
    const SHORT_SERIES_MAX_K: f64 = 2.0;
    const SHORT_SERIES_TERMS: usize = 20;
    const SERIES_MAX_K: f64 = 12.0;
    const SERIES_TERMS: usize = 40;
    // Empirical center limit for negative x: with k <= 2, it keeps the added error below 2 ulps.
    const SERIES_MAX_K_X_SQ: f64 = 0.5;
    // Leave one bit of margin in the tail bound 2*exp(-5*a/6) <= EPSILON/4.
    const UPPER_TAIL_EXP_CUTOFF: f64 = (6.0 / 5.0) * (f64::MANTISSA_DIGITS + 3) as f64 * LN_2;

    if k.is_nan() || k < 0.0 {
        return f64::NAN;
    }
    if x.is_infinite() {
        // the limit of the periodic extension
        return x;
    }
    // `k = inf` (with `i0e(k) = 0`) as the largest finite `k`, for which this is a step at 0
    let k = k.min(f64::MAX);

    let ix = (x / TAU).round();
    let x = x - ix * TAU;
    let result = if x == 0.0 {
        0.5
    } else if ix == 0.0
        && k <= SERIES_MAX_K
        && (x > 0.0
            || k <= SHORTEST_SERIES_MAX_K
            || (k <= SHORT_SERIES_MAX_K && k * (x * x) <= SERIES_MAX_K_X_SQ))
    {
        // Unlike in xsf, use fixed truncations in the principal period and guard the left tail.
        // Scaling by k/2 keeps the recurrence finite down to k = 0.
        if k <= SHORTEST_SERIES_MAX_K {
            von_mises_cdf_series::<SHORTEST_SERIES_TERMS>(x, 0.5 * k, 1.0)
        } else if k <= SHORT_SERIES_MAX_K {
            von_mises_cdf_series::<SHORT_SERIES_TERMS>(x, 0.5 * k, 1.0)
        } else {
            von_mises_cdf_series::<SERIES_TERMS>(x, 1.0, 2.0 / k)
        }
    } else {
        let (s, c) = (x.abs() / 2.0).sin_cos();
        let a = k * (2.0 * s * s);
        let upper = x > 0.0;
        // Unlike in xsf, skip the upper tail once reflection rounds to one.
        if upper && x <= PI && a >= UPPER_TAIL_EXP_CUTOFF {
            1.0
        } else {
            let left = von_mises_cdf_left(k, s, c, a);
            if upper { 1.0 - left } else { left }
        }
    };
    result + ix
}

/// Owen's T function, $T(h, a)$
///
/// The function $T(h, a)$ gives the probability of the event $(X > h \wedge 0 < Y < a X)$ where
/// $X$ and $Y$ are independent standard normal random variables.
///
/// Corresponds to [`scipy.special.owens_t`][owens_t].
///
/// [owens_t]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.owens_t.html
///
/// # Definition
///
/// $$
/// T(h, a) = \frac{1}{2\pi} \int_0^a \frac{e^{-h^2 (1+x^2) / 2}}{1+x^2} \dd x,
/// $$
///
/// where $h$ and $a$ are real.
///
/// # See also
/// - [`ndtr`]: cumulative distribution function of the standard normal distribution, $\Phi(z)$
#[must_use]
#[inline]
pub fn owens_t(h: f64, a: f64) -> f64 {
    crate::xsf::cephes::owens_t(h, a)
}

// Kolmogorov

/// Survival function of the Kolmogorov distribution
///
/// Corresponds to [`scipy.special.kolmogorov`][kolmogorov].
///
/// [kolmogorov]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.kolmogorov.html
///
/// # Definition
///
/// $$
/// 1 - K(x) = 2 \sum_{k=1}^\infty (-1)^{k-1} e^{-2 k^2 x^2},
/// $$
///
/// where $x > 0$, and $K$ is the limiting distribution function of $\sqrt{n} D_n$ as $n \to
/// \infty$, with $D_n$ the two-sided Kolmogorov-Smirnov statistic of $n$ samples.
///
/// - Returns 1 for $x \le 0$.
///
/// # See also
/// - [`kolmogi`]: inverse of [`kolmogorov`]
/// - [`kolmogc`]: cumulative distribution function of the Kolmogorov distribution
/// - [`kolmogci`]: inverse of [`kolmogc`]
/// - [`kolmogp`]: derivative of [`kolmogorov`]
#[must_use]
#[inline]
pub fn kolmogorov(x: f64) -> f64 {
    crate::xsf::cephes::kolmogorov(x)
}

/// Inverse of [`kolmogorov`]
///
/// Corresponds to [`scipy.special.kolmogi`][kolmogi].
///
/// [kolmogi]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.kolmogi.html
///
/// # Definition
///
/// The $y$ with
///
/// $$
/// 1 - K(y) = 2 \sum_{k=1}^\infty (-1)^{k-1} e^{-2 k^2 y^2} = x,
/// $$
///
/// where $0 \le x \le 1$, and $K$ is the Kolmogorov distribution function [`kolmogc`].
///
/// - Returns `NaN` if $x \notin [0, 1]$.
///
/// # See also
/// - [`kolmogorov`]: survival function of the Kolmogorov distribution
/// - [`kolmogc`]: cumulative distribution function of the Kolmogorov distribution
/// - [`kolmogci`]: inverse of [`kolmogc`]
/// - [`kolmogp`]: derivative of [`kolmogorov`]
#[must_use]
#[inline]
pub fn kolmogi(x: f64) -> f64 {
    crate::xsf::cephes::kolmogi(x)
}

/// Cumulative distribution function of the Kolmogorov distribution
///
/// Does not have a direct counterpart in SciPy.
///
/// # Definition
///
/// $$
/// K(x) = 1 - 2 \sum_{k=1}^\infty (-1)^{k-1} e^{-2 k^2 x^2},
/// $$
///
/// where $x > 0$, and $K$ is the limiting distribution function of $\sqrt{n} D_n$ as $n \to
/// \infty$, with $D_n$ the two-sided Kolmogorov-Smirnov statistic of $n$ samples.
///
/// - Returns 0 for $x \le 0$.
///
/// # See also
/// - [`kolmogorov`]: survival function of the Kolmogorov distribution
/// - [`kolmogi`]: inverse of [`kolmogorov`]
/// - [`kolmogci`]: inverse of [`kolmogc`]
/// - [`kolmogp`]: derivative of [`kolmogorov`]
#[must_use]
#[inline]
pub fn kolmogc(x: f64) -> f64 {
    crate::xsf::cephes::kolmogc(x)
}

/// Inverse of [`kolmogc`], the quantile function of the Kolmogorov distribution
///
/// Does not have a direct counterpart in SciPy.
///
/// # Definition
///
/// The $y$ with
///
/// $$
/// K(y) = 1 - 2 \sum_{k=1}^\infty (-1)^{k-1} e^{-2 k^2 y^2} = x,
/// $$
///
/// where $0 \le x \le 1$.
///
/// - Returns `NaN` if $x \notin [0, 1]$.
///
/// # See also
/// - [`kolmogorov`]: survival function of the Kolmogorov distribution
/// - [`kolmogi`]: inverse of [`kolmogorov`]
/// - [`kolmogc`]: cumulative distribution function of the Kolmogorov distribution
/// - [`kolmogp`]: derivative of [`kolmogorov`]
#[must_use]
#[inline]
pub fn kolmogci(x: f64) -> f64 {
    crate::xsf::cephes::kolmogci(x)
}

/// Derivative of [`kolmogorov`]
///
/// Does not have a direct counterpart in SciPy.
///
/// # Definition
///
/// $$
/// -K\'(x) = -8 x \sum_{k=1}^\infty (-1)^{k-1} k^2 e^{-2 k^2 x^2},
/// $$
///
/// where $x > 0$, and $K$ is the Kolmogorov distribution function [`kolmogc`].
///
/// - Returns 0 for $x \le 0$.
///
/// # See also
/// - [`kolmogorov`]: survival function of the Kolmogorov distribution
/// - [`kolmogi`]: inverse of [`kolmogorov`]
/// - [`kolmogc`]: cumulative distribution function of the Kolmogorov distribution
/// - [`kolmogci`]: inverse of [`kolmogc`]
#[must_use]
#[inline]
pub fn kolmogp(x: f64) -> f64 {
    crate::xsf::cephes::kolmogp(x)
}

// Kolmogorov-Smirnov

/// Survival function of the one-sided Kolmogorov-Smirnov distribution
///
/// Corresponds to [`scipy.special.smirnov`][smirnov].
///
/// [smirnov]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.smirnov.html
///
/// # Definition
///
/// $$
/// \Pr(D_n^+ \ge d) = d \sum_{j=0}^{\lfloor n (1 - d) \rfloor} \binom{n}{j}
/// \left(d + \frac{j}{n}\right)^{j-1} \left(1 - d - \frac{j}{n}\right)^{n-j},
/// $$
///
/// where $n \ge 1$, $0 < d \le 1$ is `x`, and $D_n^+ = \sup_x (F_n(x) - F(x))$ for the empirical
/// distribution function $F_n$ of $n$ samples from a continuous distribution function $F$.
///
/// - Returns 1 at $d = 0$, and `NaN` if $n \le 0$ or $d \notin [0, 1]$.
///
/// # See also
/// - [`smirnovi`]: inverse of [`smirnov`]
/// - [`smirnovc`]: cumulative distribution function of the one-sided Kolmogorov-Smirnov
///   distribution
/// - [`smirnovci`]: inverse of [`smirnovc`]
/// - [`smirnovp`]: derivative of [`smirnov`]
#[must_use]
#[inline]
pub fn smirnov(n: i32, x: f64) -> f64 {
    crate::xsf::cephes::smirnov(n, x)
}

/// Inverse of [`smirnov`]
///
/// Corresponds to [`scipy.special.smirnovi`][smirnovi].
///
/// [smirnovi]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.smirnovi.html
///
/// # Definition
///
/// The $d$ with $\Pr(D_n^+ \ge d) = q$, where $n \ge 1$, $0 \le q \le 1$, and $D_n^+$ is the
/// one-sided Kolmogorov-Smirnov statistic of [`smirnov`].
///
/// - Returns `NaN` if $n \le 0$ or $q \notin [0, 1]$.
///
/// # See also
/// - [`smirnov`]: survival function of the one-sided Kolmogorov-Smirnov distribution
/// - [`smirnovc`]: cumulative distribution function of the one-sided Kolmogorov-Smirnov
///   distribution
/// - [`smirnovci`]: inverse of [`smirnovc`]
/// - [`smirnovp`]: derivative of [`smirnov`]
#[must_use]
#[inline]
pub fn smirnovi(n: i32, q: f64) -> f64 {
    crate::xsf::cephes::smirnovi(n, q)
}

/// Cumulative distribution function of the one-sided Kolmogorov-Smirnov distribution
///
/// Does not have a direct counterpart in SciPy.
///
/// # Definition
///
/// $$
/// \Pr(D_n^+ < d) = 1 - d \sum_{j=0}^{\lfloor n (1 - d) \rfloor} \binom{n}{j}
/// \left(d + \frac{j}{n}\right)^{j-1} \left(1 - d - \frac{j}{n}\right)^{n-j},
/// $$
///
/// where $n \ge 1$, $0 < d \le 1$ is `x`, and $D_n^+$ is the one-sided Kolmogorov-Smirnov statistic
/// of [`smirnov`].
///
/// - Returns 0 at $d = 0$, and `NaN` if $n \le 0$ or $d \notin [0, 1]$.
///
/// # See also
/// - [`smirnov`]: survival function of the one-sided Kolmogorov-Smirnov distribution
/// - [`smirnovi`]: inverse of [`smirnov`]
/// - [`smirnovci`]: inverse of [`smirnovc`]
/// - [`smirnovp`]: derivative of [`smirnov`]
#[must_use]
#[inline]
pub fn smirnovc(n: i32, x: f64) -> f64 {
    crate::xsf::cephes::smirnovc(n, x)
}

/// Inverse of [`smirnovc`]
///
/// Does not have a direct counterpart in SciPy.
///
/// # Definition
///
/// The $d$ with $\Pr(D_n^+ < d) = p$, where $n \ge 1$, $0 \le p \le 1$, and $D_n^+$ is the
/// one-sided Kolmogorov-Smirnov statistic of [`smirnov`].
///
/// - Returns `NaN` if $n \le 0$ or $p \notin [0, 1]$.
///
/// # See also
/// - [`smirnov`]: survival function of the one-sided Kolmogorov-Smirnov distribution
/// - [`smirnovi`]: inverse of [`smirnov`]
/// - [`smirnovc`]: cumulative distribution function of the one-sided Kolmogorov-Smirnov
///   distribution
/// - [`smirnovp`]: derivative of [`smirnov`]
#[must_use]
#[inline]
pub fn smirnovci(n: i32, p: f64) -> f64 {
    crate::xsf::cephes::smirnovci(n, p)
}

/// Derivative of [`smirnov`]
///
/// Does not have a direct counterpart in SciPy.
///
/// # Definition
///
/// $$
/// \frac{\partial}{\partial d} \Pr(D_n^+ \ge d),
/// $$
///
/// where $n \ge 1$, $0 \le d \le 1$ is `x`, and $D_n^+$ is the one-sided Kolmogorov-Smirnov
/// statistic of [`smirnov`].
///
/// - Returns the right limit $-1$ at $d = 0$, and `NaN` if $n \le 0$ or $d \notin [0, 1]$.
///
/// # See also
/// - [`smirnov`]: survival function of the one-sided Kolmogorov-Smirnov distribution
/// - [`smirnovi`]: inverse of [`smirnov`]
/// - [`smirnovc`]: cumulative distribution function of the one-sided Kolmogorov-Smirnov
///   distribution
/// - [`smirnovci`]: inverse of [`smirnovc`]
#[must_use]
#[inline]
pub fn smirnovp(n: i32, x: f64) -> f64 {
    crate::xsf::cephes::smirnovp(n, x)
}

// Tukey-Lambda

/// Cumulative distribution function of the Tukey-lambda distribution
///
/// Corresponds to [`scipy.special.tklmbda`][tklmbda].
///
/// [tklmbda]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.tklmbda.html
///
/// # Definition
///
/// The $p$ with
///
/// $$
/// Q_\lambda(p) = \frac{p^\lambda - (1 - p)^\lambda}{\lambda} = x,
/// $$
///
/// where $Q_\lambda$ is the quantile function of the Tukey-lambda distribution, with the limit
/// $Q_0(p) = \ln \frac{p}{1 - p}$ at $\lambda = 0$.
///
/// - For $\lambda > 0$, returns 0 for $x \le -1/\lambda$ and 1 for $x \ge 1/\lambda$.
///
/// # See also
/// - [`expit`](crate::expit): logistic sigmoid, the distribution function at $\lambda = 0$
#[doc(alias = "tklmbda")]
#[must_use]
#[inline]
pub fn tukeylambdacdf(x: f64, lambda: f64) -> f64 {
    tukey::tukeylambdacdf(x, lambda)
}

// Chi-squared

/// Cumulative distribution function of the chi-square distribution
///
/// Corresponds to [`scipy.special.chdtr`][chdtr].
///
/// [chdtr]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.chdtr.html
///
/// # Definition
///
/// $$
/// \frac{1}{2^{\nu/2} \Gamma(\nu/2)} \int_0^x t^{\nu/2-1} e^{-t/2} \dd t
/// = P\left(\frac{\nu}{2}, \frac{x}{2}\right),
/// $$
///
/// where $\nu > 0$ is `df`, $x \ge 0$, and $P$ is the regularized lower incomplete gamma function
/// [^DLMF].
///
/// - Returns `NaN` if $x < 0$.
///
/// # See also
/// - [`chdtrc`]: survival function of the chi-square distribution
/// - [`chdtri`]: inverse of [`chdtrc`] with respect to `x`
/// - [`chdtriv`](crate::chdtriv): inverse of [`chdtr`] with respect to `v`
/// - [`chndtr`](crate::chndtr): cumulative distribution function of the noncentral chi-square
///   distribution
/// - [`gammainc`](crate::gammainc): regularized lower incomplete gamma function $P(a, x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.2.E4>.
#[must_use]
#[inline]
pub fn chdtr(df: f64, x: f64) -> f64 {
    crate::xsf::cephes::chdtr(df, x)
}

/// Survival function of the chi-square distribution
///
/// Corresponds to [`scipy.special.chdtrc`][chdtrc].
///
/// [chdtrc]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.chdtrc.html
///
/// # Definition
///
/// $$
/// \frac{1}{2^{\nu/2} \Gamma(\nu/2)} \int_x^\infty t^{\nu/2-1} e^{-t/2} \dd t
/// = Q\left(\frac{\nu}{2}, \frac{x}{2}\right),
/// $$
///
/// where $\nu > 0$ is `df`, $x \ge 0$, and $Q$ is the regularized upper incomplete gamma function
/// [^DLMF].
///
/// - Returns `NaN` if $x < 0$.
///
/// # See also
/// - [`chdtr`]: cumulative distribution function of the chi-square distribution
/// - [`chdtri`]: inverse of [`chdtrc`] with respect to `x`
/// - [`gammaincc`](crate::gammaincc): regularized upper incomplete gamma function $Q(a, x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.2.E4>.
#[must_use]
#[inline]
pub fn chdtrc(df: f64, x: f64) -> f64 {
    crate::xsf::cephes::chdtrc(df, x)
}

/// Inverse of [`chdtrc`] with respect to `x`
///
/// Corresponds to [`scipy.special.chdtri`][chdtri].
///
/// [chdtri]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.chdtri.html
///
/// # Definition
///
/// The $x \ge 0$ with
///
/// $$
/// Q\left(\frac{\nu}{2}, \frac{x}{2}\right) = y,
/// $$
///
/// where $\nu > 0$ is `df`, $0 \le y \le 1$, and $Q$ is the regularized upper incomplete gamma
/// function [^DLMF].
///
/// - Returns `NaN` if $y \notin [0, 1]$.
///
/// # See also
/// - [`chdtr`]: cumulative distribution function of the chi-square distribution
/// - [`chdtrc`]: survival function of the chi-square distribution
/// - [`chdtriv`](crate::chdtriv): inverse of [`chdtr`] with respect to `v`
/// - [`gammainccinv`](crate::gammainccinv): inverse of the regularized upper incomplete gamma
///   function
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.2.E4>.
#[must_use]
#[inline]
pub fn chdtri(df: f64, y: f64) -> f64 {
    crate::xsf::cephes::chdtri(df, y)
}

// F

/// Cumulative distribution function of the F distribution
///
/// Corresponds to [`scipy.special.fdtr`][fdtr].
///
/// [fdtr]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.fdtr.html
///
/// # Definition
///
/// $$
/// \I_{d_1 x / (d_1 x + d_2)}\left(\frac{d_1}{2}, \frac{d_2}{2}\right),
/// $$
///
/// where $d_1 > 0$ is `dfn`, $d_2 > 0$ is `dfd`, $x \ge 0$, and $\I$ is the regularized incomplete
/// beta function [^DLMF].
///
/// - Returns `NaN` if $d_1 \le 0$, $d_2 \le 0$, or $x < 0$.
///
/// # See also
/// - [`fdtrc`]: survival function of the F distribution
/// - [`fdtri`]: inverse of [`fdtr`] with respect to `x`
/// - [`fdtridfd`](crate::fdtridfd): inverse of [`fdtr`] with respect to `dfd`
/// - [`ncfdtr`](crate::ncfdtr): cumulative distribution function of the noncentral F distribution
/// - [`betainc`](crate::betainc): regularized incomplete beta function $\I_x(a, b)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E2>.
#[must_use]
#[inline]
pub fn fdtr(dfn: f64, dfd: f64, x: f64) -> f64 {
    crate::xsf::cephes::fdtr(dfn, dfd, x)
}

/// Survival function of the F distribution
///
/// Corresponds to [`scipy.special.fdtrc`][fdtrc].
///
/// [fdtrc]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.fdtrc.html
///
/// # Definition
///
/// $$
/// 1 - \I_{d_1 x / (d_1 x + d_2)}\left(\frac{d_1}{2}, \frac{d_2}{2}\right)
/// = \I_{d_2 / (d_1 x + d_2)}\left(\frac{d_2}{2}, \frac{d_1}{2}\right),
/// $$
///
/// where $d_1 > 0$ is `dfn`, $d_2 > 0$ is `dfd`, $x \ge 0$, and $\I$ is the regularized incomplete
/// beta function [^DLMF].
///
/// - Returns `NaN` if $d_1 \le 0$, $d_2 \le 0$, or $x < 0$.
///
/// # See also
/// - [`fdtr`]: cumulative distribution function of the F distribution
/// - [`fdtri`]: inverse of [`fdtr`] with respect to `x`
/// - [`betaincc`](crate::betaincc): complement of the regularized incomplete beta function
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E2> and
///   <https://dlmf.nist.gov/8.17.E4>.
#[must_use]
#[inline]
pub fn fdtrc(dfn: f64, dfd: f64, x: f64) -> f64 {
    crate::xsf::cephes::fdtrc(dfn, dfd, x)
}

/// Inverse of [`fdtr`] with respect to `x`
///
/// Corresponds to [`scipy.special.fdtri`][fdtri].
///
/// [fdtri]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.fdtri.html
///
/// # Definition
///
/// The $x \ge 0$ with
///
/// $$
/// \I_{d_1 x / (d_1 x + d_2)}\left(\frac{d_1}{2}, \frac{d_2}{2}\right) = y,
/// $$
///
/// where $d_1 > 0$ is `dfn`, $d_2 > 0$ is `dfd`, $0 \le y \le 1$, and $\I$ is the regularized
/// incomplete beta function [^DLMF].
///
/// - Returns `NaN` if $d_1 \le 0$, $d_2 \le 0$, or $y \notin [0, 1]$.
///
/// # See also
/// - [`fdtr`]: cumulative distribution function of the F distribution
/// - [`fdtrc`]: survival function of the F distribution
/// - [`fdtridfd`](crate::fdtridfd): inverse of [`fdtr`] with respect to `dfd`
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E2>.
#[must_use]
#[inline]
pub fn fdtri(dfn: f64, dfd: f64, y: f64) -> f64 {
    crate::xsf::cephes::fdtri(dfn, dfd, y)
}

// Gamma

/// Cumulative distribution function of the gamma distribution
///
/// Corresponds to [`scipy.special.gdtr`][gdtr].
///
/// [gdtr]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.gdtr.html
///
/// # Definition
///
/// $$
/// \frac{a^b}{\Gamma(b)} \int_0^x t^{b-1} e^{-a t} \dd t = P(b, a x),
/// $$
///
/// where $a > 0$ is the rate, $b > 0$ the shape, $x \ge 0$, and $P$ is the regularized lower
/// incomplete gamma function [^DLMF].
///
/// - Returns `NaN` if $x < 0$.
///
/// # See also
/// - [`gdtrc`]: survival function of the gamma distribution
/// - [`gdtria`](crate::gdtria): inverse of [`gdtr`] with respect to `a`
/// - [`gdtrib`](crate::gdtrib): inverse of [`gdtr`] with respect to `b`
/// - [`gdtrix`](crate::gdtrix): inverse of [`gdtr`] with respect to `x`
/// - [`gammainc`](crate::gammainc): regularized lower incomplete gamma function $P(a, x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.2.E4>.
#[must_use]
#[inline]
pub fn gdtr(a: f64, b: f64, x: f64) -> f64 {
    crate::xsf::cephes::gdtr(a, b, x)
}

/// Survival function of the gamma distribution
///
/// Corresponds to [`scipy.special.gdtrc`][gdtrc].
///
/// [gdtrc]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.gdtrc.html
///
/// # Definition
///
/// $$
/// \frac{a^b}{\Gamma(b)} \int_x^\infty t^{b-1} e^{-a t} \dd t = Q(b, a x),
/// $$
///
/// where $a > 0$ is the rate, $b > 0$ the shape, $x \ge 0$, and $Q$ is the regularized upper
/// incomplete gamma function [^DLMF].
///
/// - Returns `NaN` if $x < 0$.
///
/// # See also
/// - [`gdtr`]: cumulative distribution function of the gamma distribution
/// - [`gdtrib`](crate::gdtrib): inverse of [`gdtr`] with respect to `b`
/// - [`gammaincc`](crate::gammaincc): regularized upper incomplete gamma function $Q(a, x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.2.E4>.
#[must_use]
#[inline]
pub fn gdtrc(a: f64, b: f64, x: f64) -> f64 {
    crate::xsf::cephes::gdtrc(a, b, x)
}

// Poisson

/// Cumulative distribution function of the Poisson distribution
///
/// Corresponds to [`scipy.special.pdtr`][pdtr].
///
/// [pdtr]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.pdtr.html
///
/// # Definition
///
/// $$
/// \sum_{j=0}^{\lfloor k \rfloor} e^{-m} \frac{m^j}{j!} = Q(\lfloor k \rfloor + 1, m),
/// $$
///
/// where $k \ge 0$, $m \ge 0$, and $Q$ is the regularized upper incomplete gamma function [^DLMF].
///
/// - Returns `NaN` if $k < 0$ or $m < 0$.
///
/// # See also
/// - [`pdtrc`]: survival function of the Poisson distribution
/// - [`pdtri`]: inverse of [`pdtr`] with respect to `m`
/// - [`pdtrik`](crate::pdtrik): inverse of [`pdtr`] with respect to `k`
/// - [`gammaincc`](crate::gammaincc): regularized upper incomplete gamma function $Q(a, x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.4.E10>.
#[must_use]
#[inline]
pub fn pdtr(k: f64, m: f64) -> f64 {
    crate::xsf::cephes::pdtr(k, m)
}

/// Inverse of [`pdtr`] with respect to `m`
///
/// Corresponds to [`scipy.special.pdtri`][pdtri].
///
/// [pdtri]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.pdtri.html
///
/// # Definition
///
/// The $m \ge 0$ with
///
/// $$
/// \sum_{j=0}^k e^{-m} \frac{m^j}{j!} = Q(k + 1, m) = y,
/// $$
///
/// where $k \ge 0$, $0 \le y \le 1$, and $Q$ is the regularized upper incomplete gamma function
/// [^DLMF].
///
/// - Returns `NaN` if $k < 0$ or $y \notin [0, 1]$.
///
/// # See also
/// - [`pdtr`]: cumulative distribution function of the Poisson distribution
/// - [`pdtrc`]: survival function of the Poisson distribution
/// - [`pdtrik`](crate::pdtrik): inverse of [`pdtr`] with respect to `k`
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.4.E10>.
#[must_use]
#[inline]
pub fn pdtri(k: i32, y: f64) -> f64 {
    crate::xsf::cephes::pdtri(k, y)
}

/// Survival function of the Poisson distribution
///
/// Corresponds to [`scipy.special.pdtrc`][pdtrc].
///
/// [pdtrc]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.pdtrc.html
///
/// # Definition
///
/// $$
/// \sum_{j=\lfloor k \rfloor + 1}^\infty e^{-m} \frac{m^j}{j!} = P(\lfloor k \rfloor + 1, m),
/// $$
///
/// where $k \ge 0$, $m \ge 0$, and $P$ is the regularized lower incomplete gamma function, with $P
/// = 1 - Q$ [^DLMF].
///
/// - Returns `NaN` if $k < 0$ or $m < 0$.
///
/// # See also
/// - [`pdtr`]: cumulative distribution function of the Poisson distribution
/// - [`pdtri`]: inverse of [`pdtr`] with respect to `m`
/// - [`gammainc`](crate::gammainc): regularized lower incomplete gamma function $P(a, x)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.4.E10> and
///   <https://dlmf.nist.gov/8.2.E5>.
#[must_use]
#[inline]
pub fn pdtrc(k: f64, m: f64) -> f64 {
    crate::xsf::cephes::pdtrc(k, m)
}

// Binomial

/// Cumulative distribution function of the binomial distribution
///
/// Corresponds to [`scipy.special.bdtr`][bdtr].
///
/// [bdtr]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.bdtr.html
///
/// # Definition
///
/// $$
/// \sum_{j=0}^{\lfloor k \rfloor} \binom{n}{j} p^j (1 - p)^{n-j}
/// = \I_{1-p}(n - \lfloor k \rfloor, \lfloor k \rfloor + 1),
/// $$
///
/// where $0 \le \lfloor k \rfloor \le n$ and $0 \le p \le 1$, with the second form for $\lfloor k
/// \rfloor < n$ and $p > 0$, and $\I$ the regularized incomplete beta function [^DLMF].
///
/// - Returns `NaN` if $k < 0$, $\lfloor k \rfloor > n$, or $p \notin [0, 1]$.
///
/// # See also
/// - [`bdtrc`]: survival function of the binomial distribution
/// - [`bdtri`]: inverse of [`bdtr`] with respect to `p`
/// - [`bdtrik`](crate::bdtrik): inverse of [`bdtr`] with respect to `k`
/// - [`bdtrin`](crate::bdtrin): inverse of [`bdtr`] with respect to `n`
/// - [`betainc`](crate::betainc): regularized incomplete beta function $\I_x(a, b)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E5>.
#[must_use]
#[inline]
pub fn bdtr(k: f64, n: i32, p: f64) -> f64 {
    crate::xsf::cephes::bdtr(k, n, p)
}

/// Survival function of the binomial distribution
///
/// Corresponds to [`scipy.special.bdtrc`][bdtrc].
///
/// [bdtrc]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.bdtrc.html
///
/// # Definition
///
/// $$
/// \sum_{j=\lfloor k \rfloor + 1}^n \binom{n}{j} p^j (1 - p)^{n-j}
/// = \I_p(\lfloor k \rfloor + 1, n - \lfloor k \rfloor),
/// $$
///
/// where $0 \le \lfloor k \rfloor \le n$ and $0 \le p \le 1$, with the second form for $\lfloor k
/// \rfloor < n$ and $p < 1$, and $\I$ the regularized incomplete beta function [^DLMF].
///
/// - Returns 1 if $k < 0$, and `NaN` if $\lfloor k \rfloor > n$ or $p \notin [0, 1]$.
///
/// # See also
/// - [`bdtr`]: cumulative distribution function of the binomial distribution
/// - [`bdtri`]: inverse of [`bdtr`] with respect to `p`
/// - [`betainc`](crate::betainc): regularized incomplete beta function $\I_x(a, b)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E5>.
#[must_use]
#[inline]
pub fn bdtrc(k: f64, n: i32, p: f64) -> f64 {
    crate::xsf::cephes::bdtrc(k, n, p)
}

/// Inverse of [`bdtr`] with respect to `p`
///
/// Corresponds to [`scipy.special.bdtri`][bdtri].
///
/// [bdtri]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.bdtri.html
///
/// # Definition
///
/// The $p$ with
///
/// $$
/// \sum_{j=0}^{\lfloor k \rfloor} \binom{n}{j} p^j (1 - p)^{n-j} = y,
/// $$
///
/// where $0 \le \lfloor k \rfloor < n$ and $0 \le y \le 1$.
///
/// - Returns `NaN` if $k < 0$, $\lfloor k \rfloor \ge n$, or $y \notin [0, 1]$.
///
/// # See also
/// - [`bdtr`]: cumulative distribution function of the binomial distribution
/// - [`bdtrc`]: survival function of the binomial distribution
/// - [`bdtrik`](crate::bdtrik): inverse of [`bdtr`] with respect to `k`
/// - [`bdtrin`](crate::bdtrin): inverse of [`bdtr`] with respect to `n`
#[must_use]
#[inline]
pub fn bdtri(k: f64, n: i32, y: f64) -> f64 {
    crate::xsf::cephes::bdtri(k, n, y)
}

// Poisson binomial

fn poisson_binom_pmf_all_impl(p: &[f64], res: &mut [f64]) {
    let n = p.len();

    // Initialize output array with zeros.
    for i in 0..=n {
        res[i] = 0.0;
    }

    if n == 0 {
        res[0] = 1.0;
        return;
    }

    res[0] = 1.0 - p[0];
    res[1] = p[0];

    for i in 1..n {
        let p_i = p[i];
        let q_i = 1.0 - p_i;
        for j in (1..=i + 1).rev() {
            let tmp = res[j - 1] * p_i;
            res[j - 1] *= q_i;
            res[j] += tmp;
        }
    }
}

/// Full PMF of a Poisson-Binomial distribution
///
/// Used internally by [`scipy.stats.poisson_binom`][poisson_binom].
///
/// [poisson_binom]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.poisson_binom.html
///
/// # Definition
///
/// The probabilities $\Pr(S = k)$ for $k = 0, \ldots, n$, at index `k`, with
///
/// $$
/// \sum_{k=0}^n \Pr(S = k) t^k = \prod_{i=1}^n (1 - p_i + p_i t),
/// $$
///
/// where $S$ is the number of successes in $n$ independent Bernoulli trials with the success
/// probabilities $p_i$ in `p`.
///
/// # See also
/// - [`poisson_binom_cdf_all`]: full CDF of a Poisson-Binomial distribution
#[must_use]
#[inline]
pub fn poisson_binom_pmf_all(p: impl AsRef<[f64]>) -> Vec<f64> {
    let p = p.as_ref();
    let mut res = vec![0.0; p.len() + 1];
    poisson_binom_pmf_all_impl(p, &mut res);
    res
}

/// Full CDF of a Poisson-Binomial distribution
///
/// Used internally by [`scipy.stats.poisson_binom`][poisson_binom].
///
/// [poisson_binom]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.poisson_binom.html
///
/// # Definition
///
/// The probabilities
///
/// $$
/// \Pr(S \le k) = \sum_{j=0}^k \Pr(S = j)
/// $$
///
/// for $k = 0, \ldots, n$, at index `k`, where $S$ is the number of successes in $n$ independent
/// Bernoulli trials with the success probabilities in `p`, as in [`poisson_binom_pmf_all`].
///
/// # See also
/// - [`poisson_binom_pmf_all`]: full PMF of a Poisson-Binomial distribution
/// - [`poisson_binom_cdf`]: CDF at a single `k`
#[must_use]
#[inline]
pub fn poisson_binom_cdf_all(p: impl AsRef<[f64]>) -> Vec<f64> {
    let p = p.as_ref();
    let n = p.len();
    let mut res = vec![0.0; n + 1];

    poisson_binom_pmf_all_impl(p, &mut res);
    for i in 1..n {
        // `std::min(res(i) + res(i - 1), T(1.0))`, which propagates NaN
        let r = res[i] + res[i - 1];
        res[i] = if 1.0 < r { 1.0 } else { r };
    }
    res[n] = 1.0;
    res
}

/// Cumulative distribution function of a Poisson-Binomial distribution
///
/// Corresponds to [`scipy.special.poisson_binom_cdf`][scipy].
///
/// [scipy]: https://scipy.github.io/devdocs/reference/generated/scipy.special.poisson_binom_cdf.html
///
/// # Definition
///
/// $$
/// \Pr(S \le k) = \sum_{j=0}^k \Pr(S = j),
/// $$
///
/// where $S$ is the number of successes in $n$ independent Bernoulli trials with the success
/// probabilities in `p`, as in [`poisson_binom_pmf_all`].
///
/// - Returns 0 if $k < 0$, and 1 if $k \ge n$.
///
/// # See also
/// - [`poisson_binom_cdf_all`]: full CDF, for many `k` with the same `p`
#[must_use]
#[inline]
pub fn poisson_binom_cdf(k: i64, p: impl AsRef<[f64]>) -> f64 {
    take_from_discrete_cdf(&poisson_binom_cdf_all(p), k)
}

fn take_from_pmf(pmf: &[f64], k: i64) -> f64 {
    let size = pmf.len();
    match usize::try_from(k) {
        Ok(k) if k < size => pmf[k],
        _ => 0.0,
    }
}

fn take_from_discrete_cdf(cdf: &[f64], k: i64) -> f64 {
    // Unlike in xsf, this returns 1 instead of reading out of bounds if `cdf` is empty.
    let size = cdf.len();
    if k < 0 {
        return 0.0;
    }
    match usize::try_from(k) {
        Ok(k) if k < size.saturating_sub(1) => cdf[k],
        _ => 1.0,
    }
}

// Wilcoxon signed-rank

/// Shared implementation used by PMF and CDF table generation.
fn wilcoxon_pmf_all_impl(n: usize, res: &mut [f64]) {
    let max_k = n * (n + 1) / 2;

    for i in 0..=max_k {
        res[i] = 0.0;
    }
    res[0] = 1.0;

    for k in 1..=n {
        let curr_max = k * (k + 1) / 2;
        // Reverse chunks of length k: each chunk reads only previous-step values.
        let mut chunks = res[..=curr_max].chunks_mut(k).rev();
        let mut dest = chunks.next().unwrap();
        for src in chunks {
            for (p, &shifted) in dest.iter_mut().zip(src.iter()) {
                *p = 0.5 * (*p + shifted);
            }
            dest = src;
        }
        for p in dest {
            *p *= 0.5;
        }
    }
}

/// Full PMF of the Wilcoxon signed-rank statistic
///
/// Used internally by [`scipy.stats.wilcoxon`][wilcoxon].
///
/// [wilcoxon]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.wilcoxon.html
///
/// Corresponds to `xsf::wilcoxon_pmf_all`.
///
/// # Definition
///
/// The probabilities $\Pr(T = k)$ for $k = 0, \ldots, n (n + 1) / 2$, at index `k`, with
///
/// $$
/// \sum_{k=0}^{n (n + 1) / 2} \Pr(T = k) t^k = \prod_{i=1}^n \frac{1 + t^i}{2},
/// $$
///
/// where $T$ is the signed-rank statistic of a sample of size $n$ under the null hypothesis.
///
/// # See also
/// - [`wilcoxon_cdf_all`]: full CDF of the Wilcoxon signed-rank statistic
/// - [`wilcoxon_pmf`]: look up the PMF in this table
#[must_use]
#[inline]
pub fn wilcoxon_pmf_all(n: usize) -> Vec<f64> {
    let mut res = vec![0.0; n * (n + 1) / 2 + 1];
    wilcoxon_pmf_all_impl(n, &mut res);
    res
}

/// Full CDF of the Wilcoxon signed-rank statistic
///
/// Used internally by [`scipy.stats.wilcoxon`][wilcoxon].
///
/// [wilcoxon]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.wilcoxon.html
///
/// Corresponds to `xsf::wilcoxon_cdf_all`.
///
/// # Definition
///
/// The probabilities
///
/// $$
/// \Pr(T \le k) = \sum_{j=0}^k \Pr(T = j)
/// $$
///
/// for $k = 0, \ldots, n (n + 1) / 2$, at index `k`, where $T$ is the signed-rank statistic of a
/// sample of size $n$ under the null hypothesis, as in [`wilcoxon_pmf_all`].
///
/// # See also
/// - [`wilcoxon_pmf_all`]: full PMF of the Wilcoxon signed-rank statistic
/// - [`wilcoxon_cdf`]: look up the CDF in this table
/// - [`wilcoxon_sf`]: look up the survival function in this table
#[must_use]
#[inline]
pub fn wilcoxon_cdf_all(n: usize) -> Vec<f64> {
    let mut res = wilcoxon_pmf_all(n);
    let max_k = res.len() - 1;
    // Unlike in xsf, compensate the prefix sums to limit accumulated rounding error.
    let (mut sum, mut comp) = (0.0, 0.0);
    for p in &mut res[..max_k] {
        kahan_step(&mut sum, &mut comp, *p);
        *p = sum.min(1.0);
    }
    res[max_k] = 1.0;
    res
}

/// PMF of the Wilcoxon signed-rank statistic, from a precomputed table
///
/// Corresponds to `xsf::wilcoxon_pmf`.
///
/// # Definition
///
/// $$
/// \Pr(T = k),
/// $$
///
/// where $k$ is `k` truncated towards zero, and $T$ is the signed-rank statistic of the table `pmf`
/// returned by [`wilcoxon_pmf_all`].
///
/// - Returns `pmf[k]`, or 0 if `k` is out of bounds.
/// - Returns `NaN` if $k$ is `NaN`.
///
/// # See also
/// - [`wilcoxon_pmf_all`]: full PMF of the Wilcoxon signed-rank statistic
#[must_use]
#[inline]
pub fn wilcoxon_pmf(k: f64, pmf: impl AsRef<[f64]>) -> f64 {
    if k.is_nan() {
        return f64::NAN;
    }
    take_from_pmf(pmf.as_ref(), k as i64)
}

/// CDF of the Wilcoxon signed-rank statistic, from a precomputed table
///
/// Corresponds to `xsf::wilcoxon_cdf`.
///
/// # Definition
///
/// $$
/// \Pr(T \le k),
/// $$
///
/// where $k$ is `k` truncated towards zero, and $T$ is the signed-rank statistic of the table `cdf`
/// returned by [`wilcoxon_cdf_all`].
///
/// - Returns `cdf[k]`, 0 if $k < 0$, or 1 if $k$ is at least the last index.
/// - Returns `NaN` if $k$ is `NaN`.
///
/// # See also
/// - [`wilcoxon_cdf_all`]: full CDF of the Wilcoxon signed-rank statistic
/// - [`wilcoxon_sf`]: survival function of the Wilcoxon signed-rank statistic
#[must_use]
#[inline]
pub fn wilcoxon_cdf(k: f64, cdf: impl AsRef<[f64]>) -> f64 {
    if k.is_nan() {
        return f64::NAN;
    }
    take_from_discrete_cdf(cdf.as_ref(), k as i64)
}

/// Survival function of the Wilcoxon signed-rank statistic, from a precomputed table
///
/// Corresponds to `xsf::wilcoxon_sf`.
///
/// # Definition
///
/// $$
/// \Pr(T \ge k),
/// $$
///
/// where $k$ is `k` truncated towards zero, and $T$ is the signed-rank statistic of the table
/// `cdf`, which must be the one returned by [`wilcoxon_cdf_all`].
///
/// - Returns 1 if $k \le 0$, and 0 if $k$ exceeds the last index.
/// - Returns `NaN` if $k$ is `NaN`.
///
/// # See also
/// - [`wilcoxon_cdf_all`]: full CDF of the Wilcoxon signed-rank statistic
/// - [`wilcoxon_cdf`]: CDF of the Wilcoxon signed-rank statistic
#[must_use]
#[inline]
pub fn wilcoxon_sf(k: f64, cdf: impl AsRef<[f64]>) -> f64 {
    if k.is_nan() {
        return f64::NAN;
    }
    let cdf = cdf.as_ref();
    // Use P(T >= k) = P(T <= N - k), by the symmetry T -> N - T, with N = n(n + 1)/2.
    //
    // Unlike in xsf, at every k, not only where P(T <= k - 1) > 1/2.
    let max_k = cdf.len().saturating_sub(1).cast_signed() as i64;
    take_from_discrete_cdf(cdf, max_k.saturating_sub(k as i64))
}

// Negative Binomial

/// Cumulative distribution function of the negative binomial distribution
///
/// Corresponds to [`scipy.special.nbdtr`][nbdtr].
///
/// [nbdtr]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.nbdtr.html
///
/// # Definition
///
/// $$
/// \sum_{j=0}^k \binom{n + j - 1}{j} p^n (1 - p)^j = \I_p(n, k + 1),
/// $$
///
/// where $k \ge 0$, $n > 0$, $0 \le p \le 1$, and $\I$ is the regularized incomplete beta function
/// [^DLMF].
///
/// - Returns `NaN` if $k < 0$ or $p \notin [0, 1]$.
///
/// # See also
/// - [`nbdtrc`]: survival function of the negative binomial distribution
/// - [`nbdtri`]: inverse of [`nbdtr`] with respect to `p`
/// - [`nbdtrik`](crate::nbdtrik): inverse of [`nbdtr`] with respect to `k`
/// - [`nbdtrin`](crate::nbdtrin): inverse of [`nbdtr`] with respect to `n`
/// - [`betainc`](crate::betainc): regularized incomplete beta function $\I_x(a, b)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E2>.
#[must_use]
#[inline]
pub fn nbdtr(k: i32, n: i32, p: f64) -> f64 {
    crate::xsf::cephes::nbdtr(k, n, p)
}

/// Survival function of the negative binomial distribution
///
/// Corresponds to [`scipy.special.nbdtrc`][nbdtrc].
///
/// [nbdtrc]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.nbdtrc.html
///
/// # Definition
///
/// $$
/// \sum_{j=k+1}^\infty \binom{n + j - 1}{j} p^n (1 - p)^j = \I_{1-p}(k + 1, n),
/// $$
///
/// where $k \ge 0$, $n > 0$, $0 \le p \le 1$, and $\I$ is the regularized incomplete beta function
/// [^DLMF].
///
/// - Returns `NaN` if $k < 0$ or $p \notin [0, 1]$.
///
/// # See also
/// - [`nbdtr`]: cumulative distribution function of the negative binomial distribution
/// - [`nbdtri`]: inverse of [`nbdtr`] with respect to `p`
/// - [`betainc`](crate::betainc): regularized incomplete beta function $\I_x(a, b)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E2>.
#[must_use]
#[inline]
pub fn nbdtrc(k: i32, n: i32, p: f64) -> f64 {
    crate::xsf::cephes::nbdtrc(k, n, p)
}

/// Inverse of [`nbdtr`] with respect to `p`
///
/// Corresponds to [`scipy.special.nbdtri`][nbdtri].
///
/// [nbdtri]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.nbdtri.html
///
/// # Definition
///
/// The $p$ with
///
/// $$
/// \sum_{j=0}^k \binom{n + j - 1}{j} p^n (1 - p)^j = \I_p(n, k + 1) = y,
/// $$
///
/// where $k \ge 0$, $n > 0$, $0 \le y \le 1$, and $\I$ is the regularized incomplete beta function
/// [^DLMF].
///
/// - Returns `NaN` if $k < 0$ or $y \notin [0, 1]$.
///
/// # See also
/// - [`nbdtr`]: cumulative distribution function of the negative binomial distribution
/// - [`nbdtrc`]: survival function of the negative binomial distribution
/// - [`nbdtrik`](crate::nbdtrik): inverse of [`nbdtr`] with respect to `k`
/// - [`nbdtrin`](crate::nbdtrin): inverse of [`nbdtr`] with respect to `n`
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/8.17.E2>.
#[must_use]
#[inline]
pub fn nbdtri(k: i32, n: i32, y: f64) -> f64 {
    crate::xsf::cephes::nbdtri(k, n, y)
}

/// Limiting cumulative distribution function of the Cramér-von Mises statistic
///
/// Corresponds to `scipy.stats._hypotests._cdf_cvm_inf`, which is used in
/// [`scipy.stats.cramervonmises`][f1] and [`scipy.stats.cramervonmises_2samp`][f2]
///
/// [f1]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.cramervonmises.html
/// [f2]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.cramervonmises_2samp.html
///
/// # Definition
///
/// $$
/// \frac{1}{\pi^{3/2} \sqrt{x}} \sum_{k=0}^\infty \frac{\Gamma(k + 1/2)}{k!} \sqrt{4k + 1}
/// \\, e^{-y_k} K_{1/4}(y_k), \qquad y_k = \frac{(4k + 1)^2}{16 x},
/// $$
///
/// where $x > 0$, and $K_{1/4}$ is the modified Bessel function of the second kind.
///
/// - Returns 0 for $x \le 0$.
///
/// # See also
/// - [`cdf_cvm`]: for a finite sample size
#[must_use]
#[inline]
pub fn cdf_cvm_inf(x: f64) -> f64 {
    // CDF of the Cramer-von Mises test statistic (infinite sample limit).
    if x.is_nan() {
        return x;
    }
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 8.0 {
        // 1 - cdf < 1e-18 here, and the series loses accuracy or never ends for huge x
        return 1.0;
    }

    let mut total = 0.0;
    let mut k = 0;

    loop {
        let k_f = f64::from(k);
        let u = (lgam(k_f + 0.5) - lgam(k_f + 1.0)).exp() / (PI.powf(1.5) * x.sqrt());
        let y = 4.0 * k_f + 1.0;
        let q = (y * y) / (16.0 * x);
        let b = cyl_bessel_k_f64(0.25, q);
        let z = u * y.sqrt() * (-q).exp() * b;

        total += z;
        // Unlike in xsf, stop at a relative tolerance instead of `|z| < 1e-7`, which loses digits
        // near 1 (e.g. a relative error of 2e-10 at x = 4).
        if z <= f64::EPSILON * total {
            break;
        }
        k += 1;
    }

    total
}

// G and H from equation 1.10 in Csorgo and Faraway (1996).
// Unlike in xsf, share the Bessel values and exponential between G and H.
fn psi1_gh<const WITH_H: bool>(y: f64) -> (f64, f64) {
    let z = y * y / 4.0;
    let k1 = cyl_bessel_k_f64(0.25, z);
    let k3 = cyl_bessel_k_f64(0.75, z);
    let decay = (-z).exp();
    let g = decay * (y / 2.0).powf(1.5) * (k1 + k3) / SQRT_PI;
    let h = if WITH_H {
        let b = 2.0 * k1 + 3.0 * k3 - cyl_bessel_k_f64(1.25, z);
        decay * (y / 2.0).powf(2.5) * b / SQRT_PI
    } else {
        0.0
    };
    (g, h)
}

fn psi1_mod(x: f64) -> f64 {
    // psi1 is defined in equation 1.10 in Csörgő, S. and Faraway, J. (1996).
    // This implements a modified version by excluding the term V(x) / 12
    // (here: cdf_cvm_inf(x) / 12) to avoid evaluating cdf_cvm_inf(x) twice in cdf_cvm.
    //
    // Implementation based on MAPLE code of Julian Faraway and R code of the
    // function pCvM in the package goftest (v1.1.1), permission granted
    // by Adrian Baddeley. Main difference in the implementation: the code
    // here keeps adding terms of the series until the terms are small enough.
    // Unlike in xsf, hoist the x-dependent factors and carry G and H at (4*k + 1)/sx.
    let sx = 2.0 * x.sqrt();
    let y1 = x.powf(0.75);
    let y2 = x.powf(1.25);
    let (mut g, mut h) = psi1_gh::<true>(1.0 / sx);
    let mut k = 0;
    let mut tot = 0.0;
    loop {
        let k_f = f64::from(k);
        let m = 2.0 * k_f + 1.0;
        let gamma_kp1 = gamma(k_f + 1.0);
        let gamma_kp1_2 = gamma(k_f + 0.5);
        let gamma_kp3_2 = gamma(k_f + 1.5);
        let (g_mid, _) = psi1_gh::<false>((4.0 * k_f + 3.0) / sx);
        let (g_next, h_next) = psi1_gh::<true>((4.0 * k_f + 5.0) / sx);
        let e1 = m * gamma_kp1_2 * g_mid / (9.0 * y1);
        let e2 = gamma_kp1_2 * h / (72.0 * y2);
        let e3 = 2.0 * (m + 2.0) * gamma_kp3_2 * h_next / (12.0 * y2);
        let e4 = 7.0 * m * gamma_kp1_2 * g / (144.0 * y1);
        let e5 = 7.0 * m * gamma_kp1_2 * g_next / (144.0 * y1);
        let z = -(e1 + e2 + e3 + e4 + e5) / (PI * gamma_kp1);
        tot += z;
        // Unlike in xsf, stop at a relative tolerance instead of `|z| < 1e-7`. Also stops on NaN.
        if !(z.abs() > f64::EPSILON * tot.abs()) {
            break;
        }
        (g, h) = (g_next, h_next);
        k += 1;
    }
    tot
}

/// Cumulative distribution function of the Cramér-von Mises statistic for a finite sample size `n`
///
/// Corresponds to `scipy.stats._hypotests._cdf_cvm`, which is used in
/// [`scipy.stats.cramervonmises`][f1] and [`scipy.stats.cramervonmises_2samp`][f2]
///
/// [f1]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.cramervonmises.html
/// [f2]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.cramervonmises_2samp.html
///
/// # Definition
///
/// $$
/// \Pr(T_n \le x), \qquad
/// T_n = \frac{1}{12 n} + \sum_{i=1}^n \left(U_{(i)} - \frac{2i - 1}{2n}\right)^2,
/// $$
///
/// where $U_{(1)} \le \cdots \le U_{(n)}$ are the order statistics of $n$ independent standard
/// uniform random variables.
///
/// - The value is approximated to first order in $1/n$, as in equation 1.8 in Csörgő, S. and
///   Faraway, J. (1996), with equation 1.2 for the limit [`cdf_cvm_inf`]. This approximation is
///   less accurate near the support boundaries $1/(12 n)$ and $n/3$, and for larger $x$ where the
///   CDF is close to 1. The returned value is clipped to $[0, 1]$.
/// - Returns 0 for $x \le 1/(12 n)$, and 1 for $x \ge n/3$.
/// - Returns [`cdf_cvm_inf(x)`](cdf_cvm_inf) if $n = -1$.
///
/// # See also
/// - [`cdf_cvm_inf`]: the infinite sample limit
#[must_use]
#[inline]
pub fn cdf_cvm(x: f64, n: i32) -> f64 {
    // Calculate the CDF of the Cramér-von Mises statistic for a finite sample
    // size n. If n=-1, use the asymptotic CDF (n=inf).
    if n == -1 {
        return cdf_cvm_inf(x);
    }
    let lower = 1.0 / (12.0 * f64::from(n));
    let upper = f64::from(n) / 3.0;
    if x <= lower {
        return 0.0;
    }
    if x >= upper {
        return 1.0;
    }
    let cdf_inf = cdf_cvm_inf(x);
    // Unlike in xsf, 1 where the asymptotic CDF is 1 (x >= 8), as the finite-`n` one then rounds to
    // 1 too, and the terms of `psi1_mod` converge slowly and can overflow for large x
    if cdf_inf == 1.0 {
        return 1.0;
    }
    let cdf = cdf_inf * (1.0 + lower) + psi1_mod(x) / f64::from(n);
    // `clamp` propagates NaN like `std::min(std::max(cdf, 0.0), 1.0)`
    cdf.clamp(0.0, 1.0)
}

/// Logarithm of the generalized inverse Gaussian probability density function
///
/// Corresponds to `xsf::geninvgauss_logpdf`, and to the `logpdf` of
/// [`scipy.stats.geninvgauss`][geninvgauss] with `loc=0` and `scale=1`.
///
/// [geninvgauss]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.geninvgauss.html
///
/// # Definition
///
/// $$
/// \ln f(x; p, b), \qquad
/// f(x; p, b) = \frac{x^{p-1}}{2 K_p(b)}
/// \exp\left(-\frac{b}{2} \left(x + \frac{1}{x}\right)\right),
/// $$
///
/// where $x > 0$, and $K_p$ is the modified Bessel function of the second kind.
///
/// - Returns $-\infty$ for $x \le 0$, and NaN for $x > 0$ if $b \le 0$.
///
/// # See also
/// - [`geninvgauss_pdf`]: the density $f(x; p, b)$
#[must_use]
pub fn geninvgauss_logpdf(x: f64, p: f64, b: f64) -> f64 {
    geninvgauss_density(x, p, b).ln()
}

/// The density `factor * exp(-decay)`
struct Density {
    factor: f64,
    decay: Dd,
}

impl Density {
    const fn exp(exponent: f64) -> Self {
        Self {
            factor: 1.0,
            decay: Dd::new(-exponent),
        }
    }

    /// `None` if a term is out of range
    fn new(factor: f64, decay: Dd) -> Option<Self> {
        (factor.is_normal() && decay.is_finite()).then_some(Self { factor, decay })
    }

    fn ln(&self) -> f64 {
        self.factor.ln() - self.decay.lo - self.decay.hi
    }

    fn value(&self) -> f64 {
        let exp = (-self.decay.hi).exp();
        // exp can underflow before the density does.
        if exp.is_normal() {
            self.factor * exp * (1.0 - self.decay.lo)
        } else {
            self.ln().exp()
        }
    }
}

/// The density as the exponential of a sum, or from `factors` if the terms of the sum cancel
///
/// `sum` returns the sum and the sum of the absolute values.
fn sum_or_factors(
    k_overflows: bool,
    sum: impl Fn() -> (f64, f64),
    factors: impl FnOnce() -> Option<Density>,
) -> Density {
    // The sum rounds by up to about size * EPSILON / 2. Scaled K errs by up to 64 EPSILON for
    // |v| < 32, so that the factors are not more accurate for a smaller size than this.
    const MAX_SIZE: f64 = 128.0;
    match (!k_overflows).then(&sum) {
        Some((sum, size)) if size < MAX_SIZE * sum.abs().max(1.0) => Density::exp(sum),
        _ => factors().unwrap_or_else(|| Density::exp(sum().0)),
    }
}

/// `ln(K_v(z) e^z)` from `ke = K_v(z) e^z`
fn ln_ke(v: f64, z: f64, ke: f64) -> f64 {
    // Unlike in xsf, compute log(K) when scaled K overflows.
    if ke.is_infinite() {
        bessel_k_ln(v, z) + z
    } else {
        ke.ln()
    }
}

/// `(t, y)` with `K_v(z) e^z = t y^-|v|` from `ke = K_v(z) e^z`, where `y` is 1 or `z`
fn ke_factors(v: f64, z: f64, ke: f64) -> (f64, f64) {
    if ke.is_infinite() {
        // DLMF 10.30.2
        (gamma(v.abs()) * (v.abs() - 1.0).exp2() * z.exp(), z)
    } else {
        (ke, 1.0)
    }
}

fn geninvgauss_density(x: f64, p: f64, b: f64) -> Density {
    if x.is_nan() || x > 0.0 && (b <= 0.0 || !(p + b).is_finite()) {
        Density::exp(f64::NAN)
    } else if x <= 0.0 || x.is_infinite() {
        Density::exp(f64::NEG_INFINITY)
    } else {
        geninvgauss_factors_debye(x, p, b).unwrap_or_else(|| {
            let ke = bessel_ke_extended(p, b);
            sum_or_factors(
                ke.is_infinite(),
                || geninvgauss_log_sum(x, p, b, ln_ke(p, b, ke)),
                || geninvgauss_factors(x, p, b, ke_factors(p, b, ke)),
            )
        })
    }
}

/// The logarithm of the density, and the sum of the absolute values of its terms
fn geninvgauss_log_sum(x: f64, p: f64, b: f64, ln_ke: f64) -> (f64, f64) {
    // At and below 2^-1024, the reciprocal overflows before multiplication by b.
    let decay = if x <= 0.25 * f64::MIN_POSITIVE {
        b / (2.0 * x) + 0.5 * (b * x)
    } else {
        b * (x + 1.0 / x) / 2.0
    };
    let power = (p - 1.0) * x.ln();
    (-LN_2 - ln_ke + b + power - decay, ln_ke.abs() + b + power.abs() + decay)
}

fn geninvgauss_factors(x: f64, p: f64, b: f64, (t, y): (f64, f64)) -> Option<Density> {
    let power = if p > 0.0 { x * y } else { x / y }.powf(p);
    // b (x + 1/x) / 2 - b
    let scale = if x < 1.0 { b / (2.0 * x) } else { 0.5 * b * x };
    let gap = (x - 1.0) / x.max(1.0);
    Density::new(power / (2.0 * x * t), Dd::new(scale * gap * gap))
}

/// `geninvgauss_factors` for `|p| >= MIN_DEBYE_ORDER`
///
/// The decay is relative to the peak of `x^p exp(-b (x + 1/x) / 2)`.
fn geninvgauss_factors_debye(x: f64, p: f64, b: f64) -> Option<Density> {
    let (order, b_dd) = (p.abs(), Dd::new(b));
    if order < MIN_DEBYE_ORDER {
        return None;
    }
    let w = hypot_dd(Dd::new(p), b_dd);
    let (product, weight) = if p > 0.0 {
        (b_dd * x, b_dd.div_corrected(Dd::new(2.0 * x)))
    } else {
        (b_dd.div_corrected(Dd::new(x)), b_dd * (0.5 * x))
    };
    Density::new(
        (w.hi / TAU).sqrt() / (x * bessel_k_debye_factor(order, w.hi)),
        decay_from_peak(order, weight, product.div_corrected(w + order)),
    )
}

/// `order (u - 1 - ln u) + weight (u - 1)^2`, or NaN if `u` is out of range
fn decay_from_peak(order: f64, weight: Dd, u: Dd) -> Dd {
    let delta = u - 1.0;
    // The error is relative to the terms, of size 1 or delta^2.
    let gap = if !u.hi.is_normal() {
        Dd::new(f64::NAN)
    } else if delta.hi.abs() < f64::EPSILON.sqrt() {
        Dd::new(-log1pmx(delta.hi))
    } else {
        delta - ln_dd(u)
    };
    gap * order + delta * delta * weight
}

/// Generalized inverse Gaussian probability density function
///
/// Corresponds to `xsf::geninvgauss_pdf`, and to the `pdf` of
/// [`scipy.stats.geninvgauss`][geninvgauss] with `loc=0` and `scale=1`.
///
/// [geninvgauss]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.geninvgauss.html
///
/// # Definition
///
/// $$
/// f(x; p, b) = \frac{x^{p-1}}{2 K_p(b)}
/// \exp\left(-\frac{b}{2} \left(x + \frac{1}{x}\right)\right),
/// $$
///
/// where $x > 0$, and $K_p$ is the modified Bessel function of the second kind.
///
/// - Returns 0 for $x \le 0$, and NaN for $x > 0$ if $b \le 0$.
///
/// # See also
/// - [`geninvgauss_logpdf`]: logarithm of the density, $\ln f(x; p, b)$
#[must_use]
#[inline]
pub fn geninvgauss_pdf(x: f64, p: f64, b: f64) -> f64 {
    geninvgauss_density(x, p, b).value()
}

/// Logarithm of the generalized hyperbolic probability density function
///
/// Corresponds to `xsf::genhyperbolic_logpdf`, and to the `logpdf` of
/// [`scipy.stats.genhyperbolic`][genhyperbolic] with `loc=0` and `scale=1`.
///
/// [genhyperbolic]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.genhyperbolic.html
///
/// # Definition
///
/// $$
/// \ln f(x; p, a, b), \qquad
/// f(x; p, a, b) = \frac{(a^2 - b^2)^{p/2} \left(1 + x^2\right)^{(p - 1/2)/2}}
/// {\sqrt{2\pi} \\, a^{p-1/2} K_p\left(\sqrt{a^2 - b^2}\right)}
/// K_{p-1/2}\left(a \sqrt{1 + x^2}\right) e^{b x},
/// $$
///
/// where $|b| < a$, and $K_p$ is the modified Bessel function of the second kind.
///
/// - Returns NaN if $|b| \ge a$ or any argument is NaN.
///
/// # See also
/// - [`genhyperbolic_pdf`]: the density $f(x; p, a, b)$
#[must_use]
pub fn genhyperbolic_logpdf(x: f64, p: f64, a: f64, b: f64) -> f64 {
    genhyperbolic_density(x, p, a, b).ln()
}

fn genhyperbolic_density(x: f64, p: f64, a: f64, b: f64) -> Density {
    // The density is even in (x, b).
    let (x, b) = (x.abs(), b * x.signum());
    // Unlike in xsf, also NaN for |b| = a, as in `genhyperbolic_cdf`.
    if b.abs() >= a || (x + b).is_nan() || !(p + a).is_finite() {
        Density::exp(f64::NAN)
    } else if a * x > 0.25 * f64::MAX {
        // The sum of the terms of the exponent could overflow.
        Density::exp((b - a) * x)
    } else {
        genhyperbolic_factors_debye(x, p, a, b)
            .unwrap_or_else(|| genhyperbolic_density_ke(x, p, a, b))
    }
}

/// The density for `x >= 0` from scaled K
fn genhyperbolic_density_ke(x: f64, p: f64, a: f64, b: f64) -> Density {
    let square = (a + b) * (a - b);
    let (g, ln_g) = if square.is_normal() {
        (square.sqrt(), 0.5 * square.ln())
    } else {
        // Unlike in xsf, take the root of a product out of range from its factors.
        let g = (a + b).sqrt() * (a - b).sqrt();
        (g, g.ln())
    };
    let r = 1.0_f64.hypot(x);
    let (q, z) = (p - 0.5, a * r);
    let (ke0, ke1) = (bessel_ke_extended(p, g), bessel_ke_extended(q, z));
    sum_or_factors(
        ke0.is_infinite() || ke1.is_infinite(),
        || {
            let ln_k = (ln_ke(p, g, ke0), ln_ke(q, z, ke1));
            genhyperbolic_log_sum((x, p, a, b), (r, g, ln_g), ln_k)
        },
        || {
            let (k0, k1) = (ke_factors(p, g, ke0), ke_factors(q, z, ke1));
            genhyperbolic_factors((x, p, a, b), (q, z, g), k0, k1)
        },
    )
}

/// The logarithm of the density for `x >= 0`, and the sum of the absolute values of its terms
fn genhyperbolic_log_sum(
    (x, p, a, b): (f64, f64, f64, f64),
    (r, g, ln_g): (f64, f64, f64),
    (ln_k0, ln_k1): (f64, f64),
) -> (f64, f64) {
    let (t2, t3, t4) = (p * ln_g, (p - 0.5) * r.ln(), (p - 0.5) * a.ln());
    let t1 = t2 - 0.5 * LN_TAU - t4 - (ln_k0 - g);
    let (z, t5) = (a * r, b * x);
    // Unlike in xsf, avoid cancellation in b*x - a*r for large z, as r - x = 1 / (r + x).
    let (sum, decay) = if z >= f64::from(1 << 19) && t5 > 0.0 {
        let decay = (a - b).mul_add(x, a / (r + x));
        (t1 + t3 + ln_k1 - decay, decay)
    } else {
        (t1 + t3 + (ln_k1 - z) + t5, z + t5.abs())
    };
    let size = t2.abs() + t3.abs() + t4.abs() + ln_k0.abs() + g + ln_k1.abs() + decay;
    (sum, size)
}

fn genhyperbolic_factors(
    (x, p, a, b): (f64, f64, f64, f64),
    (q, z, g): (f64, f64, f64),
    (t0, y0): (f64, f64),
    (t1, y1): (f64, f64),
) -> Option<Density> {
    // The change of ln(t1) by the rounding of q = p - 1/2
    let rounding = match 0.5 - (p - q) {
        0.0 => 0.0,
        error => error * (q * y1 / z).asinh(),
    };
    let r = hypot_dd(Dd::new(x), Dd::ONE);
    let v = r.div_corrected(Dd::new(a));
    let square = (Dd::new(a) - b) * v * ((Dd::new(a) + b) * v);
    let gv = square.sqrt_corrected();
    // y0 is 1 or g, which can be subnormal.
    let base = match (y0 == 1.0, p > 0.0) {
        (true, _) => gv,
        (false, true) => square.div_corrected(v),
        (false, false) => v,
    };
    let (power, root_y1) = if p > 0.0 {
        ((base.hi / y1).powf(p), y1.sqrt())
    } else {
        ((base.hi * y1).powf(p), 1.0 / y1.sqrt())
    };
    // a r - b x - g = (a x - b r)^2 / (a r - b x + g), without cancellation in a r - b x
    let linear = (Dd::new(a) - b) * x;
    let gap = (linear - Dd::new(b).div_corrected(r + x)).hi;
    Density::new(
        power * (1.0 + p * (base.lo / base.hi) - rounding) * (t1 / t0) * root_y1
            / (SQRT_TAU * v.hi.sqrt()),
        Dd::new(gap * (gap / (linear.hi + a / (r.hi + x) + g))),
    )
}

/// `genhyperbolic_factors` for `|p| >= MIN_DEBYE_ORDER`
///
/// The density is an integral over v of `v^(p - 3/2) exp(b x - (a^2 v + r^2 / v) / 2)`.
///
/// The decay is that of the integrand at its peak, relative to the peak of the integrand of
/// `K_p(g)`, `v^p exp(-(g^2 v + 1 / v) / 2)`. Here, `r^2 = 1 + x^2` and `g^2 = a^2 - b^2`.
fn genhyperbolic_factors_debye(x: f64, p: f64, a: f64, b: f64) -> Option<Density> {
    let (order, order1) = (p.abs(), (p - 0.5).abs());
    if order < MIN_DEBYE_ORDER {
        return None;
    }
    let r = hypot_dd(Dd::new(x), Dd::ONE);
    let (a_dd, b_dd) = (Dd::new(a), Dd::new(b));
    let over_a = |v: Dd| v.div_corrected(a_dd);
    let g_a = over_a(a_dd - b) * over_a(a_dd + b);
    let g = g_a.sqrt_corrected() * a_dd;
    let w0 = hypot_dd(Dd::new(p), g);
    let w1 = hypot_dd(Dd::new(order1), r * a_dd);
    let (h0, h1) = (w0 + order, w1 + order1);
    // `ratio` is v / v0 with v = h1 / a^2 and v0 = h0 / g^2 for p > 0, and v0 / v with v = r^2 / h1
    // and v0 = 1 / h0 otherwise. `shift^2 / h1` is (x - b v)^2 / v.
    let ratio = h1.div_corrected(h0);
    let (ratio, shift, root) = if p > 0.0 {
        (g_a * ratio, a_dd * x - over_a(b_dd) * h1, a)
    } else {
        let over_r = |v: Dd| v.div_corrected(r);
        (over_r(over_r(ratio)), over_r(Dd::new(x)) * h1 - r * b_dd, h1.hi / r.hi)
    };
    let weight_root = if p > 0.0 { a_dd } else { g * r };
    let weight = weight_root * weight_root.div_corrected(h1) * 0.5;
    let bessel = bessel_k_debye_factor(order1, w1.hi) / bessel_k_debye_factor(order, w0.hi);
    Density::new(
        (w0.hi / w1.hi / TAU).sqrt() * (root / h1.hi.sqrt()) * bessel,
        decay_from_peak(order, weight, ratio) + shift * shift.div_corrected(h1) * 0.5,
    )
}

/// Generalized hyperbolic probability density function
///
/// Corresponds to `xsf::genhyperbolic_pdf`, and to the `pdf` of
/// [`scipy.stats.genhyperbolic`][genhyperbolic] with `loc=0` and `scale=1`.
///
/// [genhyperbolic]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.genhyperbolic.html
///
/// # Definition
///
/// $$
/// f(x; p, a, b) = \frac{(a^2 - b^2)^{p/2} \left(1 + x^2\right)^{(p - 1/2)/2}}
/// {\sqrt{2\pi} \\, a^{p-1/2} K_p\left(\sqrt{a^2 - b^2}\right)}
/// K_{p-1/2}\left(a \sqrt{1 + x^2}\right) e^{b x},
/// $$
///
/// where $|b| < a$, and $K_p$ is the modified Bessel function of the second kind.
///
/// - Returns NaN if $|b| \ge a$ or any argument is NaN.
///
/// # See also
/// - [`genhyperbolic_logpdf`]: logarithm of the density, $\ln f(x; p, a, b)$
#[must_use]
#[inline]
pub fn genhyperbolic_pdf(x: f64, p: f64, a: f64, b: f64) -> f64 {
    genhyperbolic_density(x, p, a, b).value()
}
