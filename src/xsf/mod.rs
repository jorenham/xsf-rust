//! The translations of [xsf](https://github.com/scipy/xsf), including its Cephes, specfun and
//! AMOS ports.
//!
//! Unlike in xsf, in all of these modules:
//!
//! - `double` -> `int` conversions that are undefined behavior in C++ (NaN or out of range) are
//!   defined: `as i32` saturates (NaN -> 0), and `int_x86` gives INT_MIN like g++ on x86-64 where
//!   a branch depends on it;
//! - calls to `set_error` are omitted, as it is a no-op in our build of xsf;
//! - comments that contradict the code are corrected, e.g. the value returned on a domain error
//!   is documented as NaN instead of 0.0.
//!
//! In comments, "Unlike in xsf" marks an intended change, and `NOTE:` a kept C++ quirk or UB.

mod airy;
mod alg;
mod amos;
pub(crate) mod bessel;
mod beta;
mod binom;
mod bose_einstein;
pub(crate) mod c64;
mod cdflib;
pub(crate) mod cephes;
pub(crate) mod complex;
mod cosine;
mod digamma;
mod digammainv;
mod ellint_carlson;
mod ellip;
mod erf;
mod evalpoly;
mod exp;
mod expint;
mod faddeeva;
mod fermi_dirac;
mod fp_error_metrics;
mod fresnel;
mod gamma;
mod gen_harmonic;
mod hyp2f1;
mod iv_ratio;
mod kelvin;
mod lambertw;
mod legendre;
pub(crate) mod log;
mod log_exp;
mod loggamma;
mod mathieu;
mod multivariate_normal;
mod par_cyl;
pub(crate) mod phase;
mod round;
mod sici;
mod specfun;
mod sph_bessel;
mod sph_harm;
mod sphd_wave;
mod stats;
mod stirling2;
mod struve;
mod tools;
mod trig;
mod trigamma;
mod wright_bessel;
mod zeta;

pub use airy::{airy, airy_ai_zeros, airy_bi_zeros, airy_integrals, airy_scaled};
pub use alg::cbrt;
pub use bessel::{
    bessel_i, bessel_i_ln, bessel_i_seq, bessel_i0, bessel_i0e, bessel_i1, bessel_i1e, bessel_ie,
    bessel_ie_seq, bessel_j, bessel_j_jprime_zeros, bessel_j_seq, bessel_j0, bessel_j1, bessel_je,
    bessel_je_seq, bessel_k, bessel_k_ln, bessel_k_seq, bessel_k0, bessel_k0e, bessel_k1,
    bessel_k1e, bessel_ke, bessel_ke_seq, bessel_y, bessel_y_seq, bessel_y0, bessel_y0_zeros,
    bessel_y1, bessel_y1_prime_zeros, bessel_y1_zeros, bessel_ye, bessel_ye_seq, bessel_zeros,
    besselpoly, hankel_1, hankel_1_seq, hankel_1e, hankel_1e_seq, hankel_2, hankel_2_seq,
    hankel_2e, hankel_2e_seq, it1i0k0, it1j0y0, it2i0k0, it2j0y0, jahnke_emden_lambda, riccati_j,
    riccati_y,
};
pub use beta::{beta, betaln, multibetaln};
pub use binom::{binom, binomln};
pub use bose_einstein::bose_einstein_integral;
pub use cdflib::{gdtria, gdtrib, gdtrix};
// `cephes` is `pub(crate)`, so newer rustdoc versions list these as re-exports otherwise
#[doc(inline)]
pub use cephes::{
    betainc, betaincc, betainccinv, betaincinv, erfcinv, erfinv, lanczos_sum_expg_scaled, lgam1p,
    pow_falling, pow_falling_ln, pow_rising, pow_rising_ln,
};
pub use cosine::{cosine_cdf, cosine_invcdf};
pub(crate) use digamma::digamma_plain;
pub use digamma::{digamma, ln_sub_digamma};
pub use digammainv::digammainv;
pub use ellint_carlson::{elliprc, elliprd, elliprf, elliprg, elliprj};
pub use ellip::{
    ellipcel, ellipe, ellipeinc, ellipj, ellipk, ellipkinc, ellipkm1, ellippi, ellippiinc,
};
pub use erf::{dawsn, erf, erf_zeros, erfc, erfcx, erfdiff, erfdiff_ln, erfi, voigt_profile, wofz};
pub use evalpoly::cevalpoly;
pub use exp::{exp2, exp10, expm1};
pub use expint::{exp1, expi, expn, scaled_exp1, scaled_expn};
pub use fermi_dirac::fermi_dirac_integral;
pub use fp_error_metrics::{extended_absolute_error, extended_relative_error};
pub use fresnel::{
    fresnel, fresnel_c_zeros, fresnel_s_zeros, fresnel_zeros, modified_fresnel_minus,
    modified_fresnel_plus,
};
pub use gamma::{gamma, gammainc, gammaincc, gammainccinv, gammaincinv, gammaln, gammasgn};
pub use gen_harmonic::{gen_harmonic, normalized_gen_harmonic};
pub use hyp2f1::hyp2f1;
pub use iv_ratio::{iv_ratio, iv_ratio_c, iv_ratioinv};
pub use kelvin::{
    bei, bei_zeros, beip, beip_zeros, ber, ber_zeros, berp, berp_zeros, kei, kei_zeros, keip,
    keip_zeros, kelvin, kelvin_zeros, ker, ker_zeros, kerp, kerp_zeros,
};
pub use lambertw::{lambertw, lambertw_bp};
pub(crate) use legendre::nonnegative_degree;
pub use legendre::{
    LegendreTable, assoc_legendre_p, assoc_legendre_p_all, assoc_legendre_p_norm,
    assoc_legendre_p_norm_all, assoc_legendre_q_all, legendre_p, legendre_p_all, legendre_q_all,
    sph_legendre_p, sph_legendre_p_all,
};
pub use log::{log1p, log1pmx, xlog1py, xlogy};
pub use log_exp::{expit, exprel, log_expit, log1mexp, logit};
pub use loggamma::{loggamma, rgamma};
pub use mathieu::{
    mathieu_a, mathieu_b, mathieu_ce, mathieu_cem, mathieu_even_coef, mathieu_modcem1,
    mathieu_modcem2, mathieu_modsem1, mathieu_modsem2, mathieu_odd_coef, mathieu_se, mathieu_sem,
};
pub(crate) use multivariate_normal::bivariate_normal_cdf_impl;
pub use multivariate_normal::{bivariate_normal_cdf, trivariate_normal_cdf};
pub(crate) use par_cyl::hermite_from_pbdv;
pub use par_cyl::{pbdn_seq, pbdv, pbdv_seq, pbvv, pbvv_seq, pbwa};
pub use round::round;
pub use sici::{shichi, sici};
pub use specfun::{bernoulli, euler, hyp1f1, hypu};
pub use sph_bessel::{
    sph_bessel_i, sph_bessel_i_prime, sph_bessel_j, sph_bessel_j_prime, sph_bessel_k,
    sph_bessel_k_prime, sph_bessel_y, sph_bessel_y_prime,
};
pub(crate) use sph_harm::sph_harm_y_next;
pub use sph_harm::{sph_harm_y, sph_harm_y_all};
pub use sphd_wave::{
    oblate_aswfa, oblate_aswfa_nocv, oblate_radial1, oblate_radial1_nocv, oblate_radial2,
    oblate_radial2_nocv, oblate_segv, oblate_segv_seq, prolate_aswfa, prolate_aswfa_nocv,
    prolate_radial1, prolate_radial1_nocv, prolate_radial2, prolate_radial2_nocv, prolate_segv,
    prolate_segv_seq,
};
pub use stats::{
    bdtr, bdtrc, bdtri, cdf_cvm, cdf_cvm_inf, chdtr, chdtrc, chdtri, fdtr, fdtrc, fdtri, gdtr,
    gdtrc, genhyperbolic_logpdf, genhyperbolic_pdf, geninvgauss_logpdf, geninvgauss_pdf, kolmogc,
    kolmogci, kolmogi, kolmogorov, kolmogp, log_ndtr, nbdtr, nbdtrc, nbdtri, ndtr, ndtri, nrdtrimn,
    nrdtrisd, owens_t, pdtr, pdtrc, pdtri, poisson_binom_cdf, poisson_binom_cdf_all,
    poisson_binom_pmf_all, smirnov, smirnovc, smirnovci, smirnovi, smirnovp, stdtr, stdtri,
    tukeylambdacdf, von_mises_cdf, wilcoxon_cdf, wilcoxon_cdf_all, wilcoxon_pmf, wilcoxon_pmf_all,
    wilcoxon_sf,
};
pub use struve::{it2struve0, itmodstruve0, itstruve0, struve_h, struve_l};
pub(crate) use trig::sinpi_sub;
pub use trig::{cosdg, cosm1, cospi, cotdg, radian, sindg, sinpi, tandg};
pub use trigamma::trigamma;
pub use wright_bessel::{log_wright_bessel, wright_bessel};
pub use zeta::{dirichlet_beta, dirichlet_eta, riemann_zeta, zeta, zetac};

pub(crate) use binom::{BINOM_PRODUCT_MAX, xsf_binom};
pub(crate) use cdflib::{find_positive_root, find_positive_root_from};
pub(crate) use exp::cexpm1;
pub(crate) use hyp2f1::{
    Effort, Hyp2F1Arg, ScaledC64, hyp2f1_at_offset, hyp2f1_continued_c64, hyp2f1_cut_limit,
    hyp2f1_fixed_c64, hyp2f1_near_divergence, hyp2f1_real_connection, hyp2f1_taylor_c64,
    offset_terms, scaled_pow,
};
pub(crate) use loggamma::{STIRLING_COEFFS, cloggamma};
pub(crate) use phase::{ReducedPhase, hyp0f1_phase, reduce_radians_dd};
pub(crate) use specfun::{
    ComplexDd, Hyp1F1Arg, MAX_SERIES_ITERATIONS, Term, chgm_neg_x_asymptotic, chgm_sum_dd,
    hyp1f1_fixed, hyp1f1_real_fixed, hypu_cf, hypu_estimate, laguerre_large_n, laguerre_large_x,
    laguerre_poly, laguerre_poly_from, laguerre_step, laguerre_tol, whittaker_m_large_kappa,
    whittaker_w_c64, xsf_hypu_digits,
};
pub(crate) use stirling2::stirling2 as stirling2_float;
pub(crate) use tools::{
    NewtonRootFinderStatus, Real, bracket_root_for_cdf_inversion, find_root_chandrupatla,
    find_root_newton, kahan_step,
};
pub(crate) use zeta::{
    ZETA_BORWEIN_COEFF, hurwitz_power, hurwitz_regular, lift_height, reflection_cos_sin,
    reflection_scale_phase, rs_critical_line, zeta_em_log_abs_coeff, zeta_reflection_scaled,
};
