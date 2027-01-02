//! Code that is not translated from SciPy or xsf: functions that SciPy doesn't have, and
//! algorithms that the translations use.

mod anger_weber;
mod ansari;
mod appell;
mod assoc_jacobi;
mod barnes_g;
mod bernoulli_poly;
mod bessel_k_dv;
mod betainc_da;
mod clausen;
mod coulomb;
mod cvm_2samp;
mod dedekind_eta;
mod dedekind_zeta;
mod dirichlet_l;
mod epstein_zeta;
pub(crate) mod fixed;
mod gammainc_da;
mod genhyperbolic;
mod hahn;
mod hyp2f1_recur;
mod jacobi_theta;
mod kendalltau;
mod kolmogn1;
mod kolmogn2;
mod lauricella;
mod lerch_phi;
mod levy_stable;
mod log_betainc;
mod logint;
mod lommel;
mod mannwhitneyu;
mod mittag_leffler;
mod multivariate_normal_cdf;
mod multivariate_t;
mod multivariate_t_cdf;
mod nchypergeom_fisher;
mod nchypergeom_wallenius;
mod pearson;
mod pearson4;
mod pfq;
mod polylog;
pub(crate) mod quadpack;
mod rank_distribution;
mod riemann_siegel;
mod sequences;
mod spin_sph_harm_y;
mod stirling;
mod studentized_range;
mod tracy_widom;
mod weierstrass;
mod whittaker;

pub use anger_weber::{anger_j, weber_e};
pub use ansari::{ansari, ansaric};
pub use appell::appell_f1;
pub use assoc_jacobi::eval_assoc_jacobi;
pub use barnes_g::{barnes_g, log_barnes_g};
pub use bernoulli_poly::{eval_bernoulli, eval_euler};
pub use bessel_k_dv::bessel_k_dv;
pub use betainc_da::{betainc_da, betainc_db};
pub use clausen::clausen;
pub use coulomb::{coulomb_f, coulomb_f_prime, coulomb_g, coulomb_g_prime};
pub use cvm_2samp::{cdf_cvm_2samp, sf_cvm_2samp};
pub use dedekind_eta::dedekind_eta;
pub use dedekind_zeta::dedekind_zeta;
pub use dirichlet_l::dirichlet_l;
pub use epstein_zeta::epstein_zeta;
pub use gammainc_da::gammainc_da;
pub use genhyperbolic::{genhyperbolic_cdf, genhyperbolic_sf, geninvgauss_cdf, geninvgauss_sf};
pub(crate) use genhyperbolic::{genhyperbolic_peak, geninvgauss_peak};
pub use hahn::eval_hahn;
pub(crate) use jacobi_theta::cispi;
pub use jacobi_theta::{jacobi_theta, jacobi_theta_ln};
pub use kendalltau::{kendalltau, kendalltauc};
pub use kolmogn1::{kolmogn1, kolmogn1c};
pub use kolmogn2::{kolmogn2, kolmogn2c};
pub use lauricella::lauricella_fd;
pub use lerch_phi::lerch_phi;
pub use levy_stable::{levy_stable_cdf, levy_stable_pdf, levy_stable_sf};
pub use log_betainc::{log_betainc, log_betaincc};
pub use logint::{logint, offset_logint, riemann_r};
pub use lommel::{lommel_s1, lommel_s2, lommel_u, lommel_v};
pub use mannwhitneyu::{mannwhitneyu, mannwhitneyuc};
pub(crate) use mittag_leffler::ln_dd_c64;
pub use mittag_leffler::mittag_leffler;
pub use multivariate_normal_cdf::multivariate_normal_cdf;
pub use multivariate_t::{bivariate_t_cdf, trivariate_t_cdf};
pub use multivariate_t_cdf::multivariate_t_cdf;
pub use nchypergeom_fisher::{
    nchypergeom_fisher_cdf, nchypergeom_fisher_pmf, nchypergeom_fisher_sf,
};
pub use nchypergeom_wallenius::{
    nchypergeom_wallenius_cdf, nchypergeom_wallenius_pmf, nchypergeom_wallenius_sf,
};
pub use pearson::{pearson_cdf, pearson_logpdf, pearson_pdf, pearson_sf};
pub use pearson4::{pearson4_cdf, pearson4_logpdf, pearson4_pdf, pearson4_sf};
pub(crate) use pfq::{
    abs_gamma_ratio_dd, cancelling_polynomial, digamma_regular, ln_abs_gamma_ratio_dd,
    scaled_gamma_ratio_dd,
};
pub use pfq::{hyp0f2, hyp1f2, hyp2f0, hyp2f2, hyp3f2, hyppfq};
pub use polylog::polylog;
pub(crate) use polylog::{polylog_exp, polylog_neg_exp};
pub use riemann_siegel::{riemann_siegel_theta, riemann_siegel_z};
#[cfg(feature = "num-rational")]
pub use sequences::bernoulli_exact;
pub use sequences::{bell, busy_beaver, euler_exact, fibonacci, lucas, partition};
pub use spin_sph_harm_y::spin_sph_harm_y;
pub use stirling::stirling1;
pub use studentized_range::{
    studentized_range_cdf, studentized_range_icdf, studentized_range_isf, studentized_range_sf,
};
pub use tracy_widom::{tracy_widom_cdf, tracy_widom_pdf, tracy_widom_sf};
pub use weierstrass::{
    klein_invariant, weierstrass_half_periods, weierstrass_invariants, weierstrass_p,
    weierstrass_p_prime, weierstrass_sigma, weierstrass_zeta,
};
pub use whittaker::{whittaker_m, whittaker_w};

pub(crate) use hyp2f1_recur::*;
pub(crate) use whittaker::hyp1f1_dd;
