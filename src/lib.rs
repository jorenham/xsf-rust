//! This crate provides pure Rust implementations of `scipy.special` functions, translated from the
//! [xsf](https://github.com/scipy/xsf/) C++ library that powers `scipy.special`.
//!
//! All `scipy.special` functions are available, except for the orthogonal polynomial objects
//! (e.g. `legendre`) and the error handling (`errstate`, `geterr`, `seterr`). See the
//! [`scipy.special` documentation](https://docs.scipy.org/doc/scipy/reference/special.html)
//! for additional information.
//!
//! [`docs/accuracy.md`](https://github.com/jorenham/xsf-rust/blob/master/docs/accuracy.md)
//! compares the accuracy of many of these functions with that of xsf and, where available, the Rust
//! standard library.
//!
//! # Airy functions
//!
//! | Function           | Description                                                      |
//! | ------------------ | ---------------------------------------------------------------- |
//! | [`airy`]           | Airy functions and derivatives                                   |
//! | [`airy_scaled`]    | Exponentially scaled Airy functions and derivatives              |
//! | [`airy_ai_zeros`]  | Zeros and values of the Airy function Ai and its derivative      |
//! | [`airy_bi_zeros`]  | Zeros and values of the Airy function Bi and its derivative      |
//! | [`airy_integrals`] | Integrals of Airy functions                                      |
//!
//! # Elliptic functions and integrals
//!
//! | Function         | Description                                                 |
//! | ---------------- | ----------------------------------------------------------- |
//! | [`jacobi_theta`] | Jacobi theta functions of the nome $q$                      |
//! | [`ellipj`]       | Jacobian elliptic functions                                 |
//! | [`ellipk`]       | Complete elliptic integral of the first kind                |
//! | [`ellipkm1`]     | Complete elliptic integral of the first kind around $m = 1$ |
//! | [`ellipkinc`]    | Incomplete elliptic integral of the first kind              |
//! | [`ellipe`]       | Complete elliptic integral of the second kind               |
//! | [`ellipeinc`]    | Incomplete elliptic integral of the second kind             |
//! | [`ellippi`]      | Complete elliptic integral of the third kind                |
//! | [`ellippiinc`]   | Incomplete elliptic integral of the third kind              |
//! | [`ellipcel`]     | Bulirsch's general complete elliptic integral               |
//! | [`elliprc`]      | Degenerate symmetric elliptic integral                      |
//! | [`elliprd`]      | Symmetric elliptic integral of the second kind              |
//! | [`elliprf`]      | Completely-symmetric elliptic integral of the first kind    |
//! | [`elliprg`]      | Completely-symmetric elliptic integral of the second kind   |
//! | [`elliprj`]      | Symmetric elliptic integral of the third kind               |
//!
//! # Ellipsoidal harmonics
//!
//! | Function         | Description                                               |
//! | ---------------- | --------------------------------------------------------- |
//! | [`ellip_harm`]   | Ellipsoidal harmonic functions $E^p_n(s)$                 |
//! | [`ellip_harm_2`] | Ellipsoidal harmonic functions $F^p_n(s)$                 |
//! | [`ellip_normal`] | Ellipsoidal harmonic normalization constants $\gamma^p_n$ |
//!
//! # Bessel functions
//!
//! | Function                | Description                                                       |
//! | ----------------------- | ----------------------------------------------------------------- |
//! | [`bessel_j`]            | Bessel function of the first kind, $J_v(z)$                       |
//! | [`bessel_je`]           | Exponentially scaled Bessel function of the first kind            |
//! | [`bessel_y`]            | Bessel function of the second kind, $Y_v(z)$                      |
//! | [`bessel_ye`]           | Exponentially scaled Bessel function of the second kind           |
//! | [`bessel_i`]            | Modified Bessel function of the first kind, $I_v(z)$              |
//! | [`bessel_i_ln`]         | Natural logarithm of $I_v(x)$                                     |
//! | [`bessel_ie`]           | Exponentially scaled modified Bessel function of the first kind   |
//! | [`bessel_k`]            | Modified Bessel function of the second kind, $K_v(z)$             |
//! | [`bessel_k_ln`]         | Natural logarithm of $K_v(x)$                                     |
//! | [`bessel_ke`]           | Exponentially scaled modified Bessel function of the second kind  |
//! | [`hankel_1`]            | Hankel function of the first kind, $H_v^{(1)}(z)$                 |
//! | [`hankel_1e`]           | Exponentially scaled Hankel function of the first kind            |
//! | [`hankel_2`]            | Hankel function of the second kind, $H_v^{(2)}(z)$                |
//! | [`hankel_2e`]           | Exponentially scaled Hankel function of the second kind           |
//! | [`wright_bessel`]       | Wright's generalized Bessel function                              |
//! | [`log_wright_bessel`]   | Natural logarithm of Wright's generalized Bessel function         |
//! | [`jahnke_emden_lambda`] | Jahnke-Emden Lambda function $\Lambda_{\nu}(x)$ and derivatives   |
//! | [`iv_ratio`]            | Ratio $I_v(x) / I_{v-1}(x)$ of modified Bessel functions          |
//! | [`iv_ratio_c`]          | Complement of [`iv_ratio`], $1 - I_v(x) / I_{v-1}(x)$             |
//! | [`iv_ratioinv`]         | Inverse of [`iv_ratio`] with respect to $x$                       |
//!
//! ## Zeros of Bessel functions
//!
//! | Function                  | Description                                                              |
//! | ------------------------- | ------------------------------------------------------------------------ |
//! | [`bessel_zeros`]          | Zeros of Bessel functions $J_v(x)$, $J_v\'(x)$, $Y_v(x)$, and $Y_v\'(x)$ |
//! | [`bessel_j_jprime_zeros`] | Zeros of all $J_n(x)$ and $J_n\'(x)$, in ascending order                 |
//! | [`bessel_y0_zeros`]       | Real or complex zeros of $Y_0(z)$                                        |
//! | [`bessel_y1_zeros`]       | Real or complex zeros of $Y_1(z)$                                        |
//! | [`bessel_y1_prime_zeros`] | Real or complex zeros of $Y_1\'(z)$                                      |
//!
//! ## Faster versions of common Bessel functions
//!
//! | Function       | Description                                                                 |
//! | -------------- | --------------------------------------------------------------------------- |
//! | [`bessel_j0`]  | Bessel function of the first kind of order 0, $J_0(x)$                      |
//! | [`bessel_j1`]  | Bessel function of the first kind of order 1, $J_1(x)$                      |
//! | [`bessel_y0`]  | Bessel function of the second kind of order 0, $Y_0(x)$                     |
//! | [`bessel_y1`]  | Bessel function of the second kind of order 1, $Y_1(x)$                     |
//! | [`bessel_i0`]  | Modified Bessel function of the first kind of order 0, $I_0(x)$             |
//! | [`bessel_i0e`] | Exponentially scaled modified Bessel function of the first kind of order 0  |
//! | [`bessel_i1`]  | Modified Bessel function of the first kind of order 1, $I_1(x)$             |
//! | [`bessel_i1e`] | Exponentially scaled modified Bessel function of the first kind of order 1  |
//! | [`bessel_k0`]  | Modified Bessel function of the second kind of order 0, $K_0(x)$            |
//! | [`bessel_k0e`] | Exponentially scaled modified Bessel function of the second kind of order 0 |
//! | [`bessel_k1`]  | Modified Bessel function of the second kind of order 1, $K_1(x)$            |
//! | [`bessel_k1e`] | Exponentially scaled modified Bessel function of the second kind of order 1 |
//!
//! ## Integrals of Bessel functions
//!
//! | Function       | Description                                                                 |
//! | -------------- | --------------------------------------------------------------------------- |
//! | [`it1j0y0`]    | Integrals of Bessel functions of order 0                                    |
//! | [`it2j0y0`]    | Integrals related to Bessel functions of order 0                            |
//! | [`it1i0k0`]    | Integrals of modified Bessel functions of order 0                           |
//! | [`it2i0k0`]    | Integrals related to modified Bessel functions of order 0                   |
//! | [`besselpoly`] | Weighted integral of the Bessel function of the first kind                  |
//!
//! ## Derivatives of Bessel functions
//!
//! | Function           | Description                       |
//! | ------------------ | --------------------------------- |
//! | [`bessel_j_prime`] | $n$-th derivative of [`bessel_j`] |
//! | [`bessel_y_prime`] | $n$-th derivative of [`bessel_y`] |
//! | [`bessel_i_prime`] | $n$-th derivative of [`bessel_i`] |
//! | [`bessel_k_prime`] | $n$-th derivative of [`bessel_k`] |
//! | [`hankel_1_prime`] | $n$-th derivative of [`hankel_1`] |
//! | [`hankel_2_prime`] | $n$-th derivative of [`hankel_2`] |
//!
//! ## Spherical Bessel functions
//!
//! | Function               | Description                                                     |
//! | ---------------------- | --------------------------------------------------------------- |
//! | [`sph_bessel_j`]       | Spherical Bessel function of the first kind, $j_n(z)$           |
//! | [`sph_bessel_j_prime`] | Derivative of [`sph_bessel_j`], $j_n\'(z)$                      |
//! | [`sph_bessel_y`]       | Spherical Bessel function of the second kind, $y_n(z)$          |
//! | [`sph_bessel_y_prime`] | Derivative of [`sph_bessel_y`], $y_n\'(z)$                      |
//! | [`sph_bessel_i`]       | Modified Spherical Bessel function of the first kind, $i_n(z)$  |
//! | [`sph_bessel_i_prime`] | Derivative of [`sph_bessel_i`], $i_n\'(z)$                      |
//! | [`sph_bessel_k`]       | Modified Spherical Bessel function of the second kind, $k_n(z)$ |
//! | [`sph_bessel_k_prime`] | Derivative of [`sph_bessel_k`], $k_n\'(z)$                      |
//!
//! ## Riccati-Bessel functions
//!
//! | Function      | Description                                                   |
//! | ------------- | ------------------------------------------------------------- |
//! | [`riccati_j`] | Riccati-Bessel function of the first kind and its derivative  |
//! | [`riccati_y`] | Riccati-Bessel function of the second kind and its derivative |
//!
//! # Struve functions
//!
//! | Function         | Description                                                   |
//! | ---------------- | ------------------------------------------------------------- |
//! | [`struve_h`]     | Struve function $H_{\nu}(x)$                                  |
//! | [`struve_l`]     | Modified Struve function $L_{\nu}(x)$                         |
//! | [`itstruve0`]    | Integral of the Struve function of order 0, $H_0(x)$          |
//! | [`it2struve0`]   | Integral related to the Struve function of order 0            |
//! | [`itmodstruve0`] | Integral of the modified Struve function of order 0, $L_0(x)$ |
//!
//! # Continuous distributions
//!
//! ## Beta
//!
//! | Function    | Description                                                  |
//! | ----------- | ------------------------------------------------------------ |
//! | [`btdtria`] | Inverse of [`betainc(a, b, x)`](betainc) with respect to `a` |
//! | [`btdtrib`] | Inverse of [`betainc(a, b, x)`](betainc) with respect to `b` |
//!
//! ## F
//!
//! | Function     | Description                                            |
//! | ------------ | ------------------------------------------------------ |
//! | [`fdtr`]     | Cumulative distribution function                       |
//! | [`fdtrc`]    | Complement of [`fdtr`]                                 |
//! | [`fdtri`]    | Inverse of [`fdtr`]                                    |
//! | [`fdtridfd`] | Inverse of [`fdtr`] with respect to `dfd`              |
//!
//! ## Noncentral F
//!
//! | Function       | Description                              |
//! | -------------- | ---------------------------------------- |
//! | [`ncfdtr`]     | Cumulative distribution function         |
//! | [`ncfdtri`]    | Inverse of the CDF with respect to `f`   |
//! | [`ncfdtridfd`] | Inverse of the CDF with respect to `dfd` |
//! | [`ncfdtridfn`] | Inverse of the CDF with respect to `dfn` |
//! | [`ncfdtrinc`]  | Inverse of the CDF with respect to `nc`  |
//!
//! ## Gamma
//!
//! | Function   | Description                                            |
//! | ---------- | ------------------------------------------------------ |
//! | [`gdtr`]   | Cumulative distribution function                       |
//! | [`gdtrc`]  | Complement of [`gdtr`]                                 |
//! | [`gdtria`] | Inverse of [`gdtr(a, b, x)`](gdtr) with respect to `a` |
//! | [`gdtrib`] | Inverse of [`gdtr(a, b, x)`](gdtr) with respect to `b` |
//! | [`gdtrix`] | Inverse of [`gdtr(a, b, x)`](gdtr) with respect to `x` |
//!
//! ## Generalized hyperbolic
//!
//! | Function                 | Description                        |
//! | ------------------------ | ---------------------------------- |
//! | [`genhyperbolic_pdf`]    | Probability density function       |
//! | [`genhyperbolic_logpdf`] | Logarithm of [`genhyperbolic_pdf`] |
//!
//! ## Generalized inverse Gaussian
//!
//! | Function               | Description                      |
//! | ---------------------- | -------------------------------- |
//! | [`geninvgauss_pdf`]    | Probability density function     |
//! | [`geninvgauss_logpdf`] | Logarithm of [`geninvgauss_pdf`] |
//!
//! ## Noncentral t
//!
//! | Function      | Description                             |
//! | ------------- | --------------------------------------- |
//! | [`nctdtr`]    | Cumulative distribution function        |
//! | [`nctdtridf`] | Inverse of the CDF with respect to `df` |
//! | [`nctdtrinc`] | Inverse of the CDF with respect to `nc` |
//! | [`nctdtrit`]  | Inverse of the CDF with respect to `t`  |
//!
//! ## Normal
//!
//! | Function      | Description                      |
//! | ------------- | -------------------------------- |
//! | [`ndtr`]      | Cumulative distribution function |
//! | [`ndtri`]     | Inverse of [`ndtr`]              |
//! | [`log_ndtr`]  | Logarithm of [`ndtr`]            |
//! | [`ndtri_exp`] | Inverse of [`log_ndtr`]          |
//! | [`nrdtrimn`]  | Mean, given `p`, `std`, and `x`  |
//! | [`nrdtrisd`]  | Std, given `mean`, `p`, and `x`  |
//! | [`owens_t`]   | Owen's T function                |
//!
//! ## Student's t
//!
//! | Function     | Description                                             |
//! | ------------ | ------------------------------------------------------- |
//! | [`stdtr`]    | Cumulative distribution function                        |
//! | [`stdtri`]   | Inverse of [`stdtr`]                                    |
//! | [`stdtridf`] | Inverse of [`stdtr(nu, x)`](stdtr) with respect to `nu` |
//!
//! ## Chi square
//!
//! | Function    | Description                                           |
//! | ----------- | ----------------------------------------------------- |
//! | [`chdtr`]   | Cumulative distribution function                      |
//! | [`chdtrc`]  | Complement of [`chdtr`]                               |
//! | [`chdtri`]  | Inverse of [`chdtrc`]                                 |
//! | [`chdtriv`] | Inverse of [`chdtr(v, x)`](chdtr) with respect to `v` |
//!
//! ## Noncentral chi square
//!
//! | Function      | Description                                |
//! | ------------- | ------------------------------------------ |
//! | [`chndtr`]    | Cumulative distribution function           |
//! | [`chndtri`]   | Inverse of [`chndtr`] with respect to `x`  |
//! | [`chndtridf`] | Inverse of [`chndtr`] with respect to `df` |
//! | [`chndtrinc`] | Inverse of [`chndtr`] with respect to `nc` |
//!
//! ## Multivariate normal
//!
//! | Function                    | Description                                         |
//! | --------------------------- | --------------------------------------------------- |
//! | [`bivariate_normal_cdf`]    | CDF of the standard bivariate normal distribution   |
//! | [`trivariate_normal_cdf`]   | CDF of the standard trivariate normal distribution  |
//! | [`multivariate_normal_cdf`] | Rectangular probability of a centered normal vector |
//!
//! ## Multivariate t
//!
//! | Function               | Description                                            |
//! | ---------------------- | ------------------------------------------------------ |
//! | [`bivariate_t_cdf`]    | CDF of the standard bivariate Student t distribution   |
//! | [`trivariate_t_cdf`]   | CDF of the standard trivariate Student t distribution  |
//! | [`multivariate_t_cdf`] | Rectangular probability of a centered Student t vector |
//!
//! ## Tukey-Lambda
//!
//! | Function           | Description                                   |
//! | ------------------ | --------------------------------------------- |
//! | [`tukeylambdacdf`] | Tukey-Lambda cumulative distribution function |
//!
//! ## Von Mises
//!
//! | Function          | Description                                |
//! | ----------------- | ------------------------------------------ |
//! | [`von_mises_cdf`] | Von Mises cumulative distribution function |
//!
//! ## Raised cosine
//!
//! | Function          | Description                                    |
//! | ----------------- | ---------------------------------------------- |
//! | [`cosine_cdf`]    | Raised cosine cumulative distribution function |
//! | [`cosine_invcdf`] | Inverse of [`cosine_cdf`]                      |
//!
//! # Discrete distributions
//!
//! ## Binomial
//!
//! | Function   | Description                                            |
//! | ---------- | ------------------------------------------------------ |
//! | [`bdtr`]   | Cumulative distribution function                       |
//! | [`bdtrc`]  | Complement of [`bdtr`]                                 |
//! | [`bdtri`]  | Inverse of [`bdtr`]                                    |
//! | [`bdtrik`] | Inverse of [`bdtr(k, n, p)`](bdtr) with respect to `k` |
//! | [`bdtrin`] | Inverse of [`bdtr(k, n, p)`](bdtr) with respect to `n` |
//!
//! ## Negative binomial
//!
//! | Function    | Description                                              |
//! | ----------- | -------------------------------------------------------- |
//! | [`nbdtr`]   | Cumulative distribution function                         |
//! | [`nbdtrc`]  | Complement of [`nbdtr`]                                  |
//! | [`nbdtri`]  | Inverse of [`nbdtr`]                                     |
//! | [`nbdtrik`] | Inverse of [`nbdtr(k, n, p)`](nbdtr) with respect to `k` |
//! | [`nbdtrin`] | Inverse of [`nbdtr(k, n, p)`](nbdtr) with respect to `n` |
//!
//! ## Poisson
//!
//! | Function   | Description                                         |
//! | ---------- | --------------------------------------------------- |
//! | [`pdtr`]   | Cumulative distribution function                    |
//! | [`pdtrc`]  | Complement of [`pdtr`]                              |
//! | [`pdtri`]  | Inverse of [`pdtr`]                                 |
//! | [`pdtrik`] | Inverse of [`pdtr(k, m)`](pdtr) with respect to `k` |
//!
//! ## Poisson binomial
//!
//! | Function                  | Description                           |
//! | ------------------------- | ------------------------------------- |
//! | [`poisson_binom_cdf`]     | Cumulative distribution function      |
//! | [`poisson_binom_pmf_all`] | Full probability mass function        |
//! | [`poisson_binom_cdf_all`] | Full cumulative distribution function |
//!
//! ## Noncentral hypergeometric
//!
//! | Function                      | Description                                |
//! | ----------------------------- | ------------------------------------------ |
//! | [`nchypergeom_fisher_pmf`]    | Fisher probability mass function           |
//! | [`nchypergeom_fisher_cdf`]    | Fisher cumulative distribution function    |
//! | [`nchypergeom_fisher_sf`]     | Fisher survival function                   |
//! | [`nchypergeom_wallenius_pmf`] | Wallenius probability mass function        |
//! | [`nchypergeom_wallenius_cdf`] | Wallenius cumulative distribution function |
//! | [`nchypergeom_wallenius_sf`]  | Wallenius survival function                |
//!
//! # Null distributions
//!
//! ## Ansari-Bradley
//!
//! | Function    | Description                      |
//! | ----------- | -------------------------------- |
//! | [`ansari`]  | Cumulative distribution function |
//! | [`ansaric`] | Survival function                |
//!
//! ## Mann-Whitney `U`
//!
//! | Function          | Description                      |
//! | ----------------- | -------------------------------- |
//! | [`mannwhitneyu`]  | Cumulative distribution function |
//! | [`mannwhitneyuc`] | Inclusive survival function      |
//!
//! ## Kendall's tau
//!
//! | Function        | Description                      |
//! | --------------- | -------------------------------- |
//! | [`kendalltau`]  | Cumulative distribution function |
//! | [`kendalltauc`] | Inclusive survival function      |
//!
//! ## Kolmogorov
//!
//! | Function       | Description                      |
//! | -------------- | -------------------------------- |
//! | [`kolmogorov`] | Survival function                |
//! | [`kolmogp`]    | Derivative of [`kolmogorov`]     |
//! | [`kolmogi`]    | Inverse of [`kolmogorov`]        |
//! | [`kolmogc`]    | Complement of [`kolmogorov`]     |
//! | [`kolmogci`]   | Inverse of [`kolmogc`]           |
//!
//! ## Kolmogorov-Smirnov
//!
//! | Function      | Description                      |
//! | ------------- | -------------------------------- |
//! | [`smirnov`]   | Survival function                |
//! | [`smirnovp`]  | Derivative of [`smirnov`]        |
//! | [`smirnovi`]  | Inverse of [`smirnov`]           |
//! | [`smirnovc`]  | Complement of [`smirnov`]        |
//! | [`smirnovci`] | Inverse of [`smirnovc`]          |
//!
//! ## One-sample Kolmogorov-Smirnov
//!
//! Distribution of the two-sided statistic.
//!
//! | Function      | Description                      |
//! | ------------- | -------------------------------- |
//! | [`kolmogn1`]  | Cumulative distribution function |
//! | [`kolmogn1c`] | Survival function                |
//!
//! ## Two-sample Kolmogorov-Smirnov
//!
//! | Function      | Description                      |
//! | ------------- | -------------------------------- |
//! | [`kolmogn2`]  | Cumulative distribution function |
//! | [`kolmogn2c`] | Survival function                |
//!
//! ## Cramér-von Mises
//!
//! | Function          | Description                                                         |
//! | ----------------- | ------------------------------------------------------------------- |
//! | [`cdf_cvm_inf`]   | CDF of the Cramér-von Mises test statistic (infinite sample limit)  |
//! | [`cdf_cvm`]       | CDF of the Cramér-von Mises test statistic for a finite sample size |
//! | [`cdf_cvm_2samp`] | CDF of the two-sample rank statistic $U$                            |
//! | [`sf_cvm_2samp`]  | Survival function of the two-sample rank statistic $U$              |
//!
//! ## Wilcoxon signed-rank
//!
//! | Function             | Description                                                 |
//! | -------------------- | ----------------------------------------------------------- |
//! | [`wilcoxon_pmf_all`] | Full probability mass function                              |
//! | [`wilcoxon_cdf_all`] | Full cumulative distribution function                       |
//! | [`wilcoxon_pmf`]     | Probability mass function, from [`wilcoxon_pmf_all`]        |
//! | [`wilcoxon_cdf`]     | Cumulative distribution function, from [`wilcoxon_cdf_all`] |
//! | [`wilcoxon_sf`]      | Survival function, from [`wilcoxon_cdf_all`]                |
//!
//! # Statistical transformations
//!
//! ## Box-Cox transformation
//!
//! | Function         | Description                       |
//! | ---------------- | --------------------------------- |
//! | [`boxcox`]       | Box-Cox transformation of $x$     |
//! | [`boxcox1p`]     | Box-Cox transformation of $1 + x$ |
//! | [`inv_boxcox`]   | Inverse of [`boxcox`]             |
//! | [`inv_boxcox1p`] | Inverse of [`boxcox1p`]           |
//!
//! ## Sigmoidal functions
//!
//! | Function      | Description                               |
//! | ------------- | ----------------------------------------- |
//! | [`logit`]     | Logit function, $\ln \( \frac{x}{1-x} \)$ |
//! | [`expit`]     | Expit function, $\frac{1}{1 + \exp(-x)}$  |
//! | [`log_expit`] | Logarithm of [`expit`]                    |
//!
//! # Information Theory functions
//!
//! | Function         | Description                                                            |
//! | ---------------- | ---------------------------------------------------------------------- |
//! | [`entr`]         | Elementwise function for computing entropy, $H\[X\]$                   |
//! | [`rel_entr`]     | Elementwise function for computing relative entropy, $H\[X \rvert Y\]$ |
//! | [`kl_div`]       | Elementwise function for computing Kullback-Leibler divergence         |
//! | [`huber`]        | Huber loss function, $L_\delta(r)$                                     |
//! | [`pseudo_huber`] | Pseudo-Huber loss function, $\widetilde{L}_\delta(r)$                  |
//!
//! # Gamma and related functions
//!
//! | Function             | Description                                                       |
//! | -------------------- | ----------------------------------------------------------------- |
//! | [`gamma`]            | Gamma function, $\Gamma(z)$                                       |
//! | [`gammaln`]          | Log-gamma function, $\ln\abs{\Gamma(z)}$                          |
//! | [`loggamma`]         | Principal branch of $\ln \Gamma(z)$                               |
//! | [`gammasgn`]         | Sign of [`gamma`], $\sgn(\Gamma(z))$                              |
//! | [`gammainc`]         | Regularized lower incomplete gamma function $P(a,x) = 1 - Q(a,x)$ |
//! | [`gammaincinv`]      | Inverse of [`gammainc`], $P^{-1}(a,y)$                            |
//! | [`gammaincc`]        | Regularized upper incomplete gamma function $Q(a,x) = 1 - P(a,x)$ |
//! | [`gammainccinv`]     | Inverse of [`gammaincc`], $Q^{-1}(a,y)$                           |
//! | [`log_gammainc`]     | Log of [`gammainc`], $\ln P(a,x)$                                 |
//! | [`log_gammaincc`]    | Log of [`gammaincc`], $\ln Q(a,x)$                                |
//! | [`beta`]             | Beta function, $\B(a,b) = {\Gamma(a)\Gamma(b) \over \Gamma(a+b)}$ |
//! | [`betaln`]           | Log-Beta function, $\ln\abs{\B(a,b)}$                             |
//! | [`multibetaln`]      | Log of the multivariate Beta function                             |
//! | [`betainc`]          | Regularized incomplete beta function, $\I_x(a,b)$                 |
//! | [`betaincinv`]       | Inverse of [`betainc`], $\I_y^{-1}(a,b)$                          |
//! | [`betaincc`]         | Complement of [`betainc`], $1 - \I_x(a,b)$                        |
//! | [`betainccinv`]      | Inverse of [`betaincc`]                                           |
//! | [`log_betainc`]      | Log of [`betainc`], $\ln \I_x(a,b)$                               |
//! | [`log_betaincc`]     | Log of [`betaincc`], $\ln(1 - \I_x(a,b))$                         |
//! | [`digamma`]          | The digamma function, $\psi(z)$                                   |
//! | [`digammainv`]       | Inverse of [`digamma`], $\psi^{-1}(y)$                            |
//! | [`ln_sub_digamma`]   | Difference $\ln x - \psi(x)$ for positive real input              |
//! | [`trigamma`]         | The trigamma function, $\psi\'(z)$                                |
//! | [`polygamma`]        | The polygamma function, $\psi^{(n)}(x)$                           |
//! | [`multigammaln`]     | Log of multivariate gamma, sometimes called the generalized gamma |
//! | [`rgamma`]           | Reciprocal of the gamma function, $\frac{1}{\Gamma(z)}$           |
//! | [`pow_rising`]       | Rising factorial $\rpow x m = {\Gamma(x+m) \over \Gamma(x)}$      |
//! | [`pow_rising_ln`]    | Natural logarithm of the absolute rising factorial                |
//! | [`pow_falling`]      | Falling factorial $\fpow x m = {\Gamma(x+1) \over \Gamma(x+1-m)}$ |
//! | [`pow_falling_ln`]   | Natural logarithm of the absolute falling factorial               |
//!
//! # Error function and Fresnel integrals
//!
//! | Function                   | Description                                                     |
//! | -------------------------- | --------------------------------------------------------------- |
//! | [`erf`]                    | Error function, $\erf(z)$                                       |
//! | [`erfdiff`]                | Error function difference, $\erf(b) - \erf(a)$                  |
//! | [`erfdiff_ln`]             | Logarithm of the absolute error function difference             |
//! | [`erfc`]                   | Complementary error function, $\erfc(z) = 1 - \erf(z)$          |
//! | [`erfcx`]                  | Scaled complementary error function, $e^{z^2} \erfc(z)$         |
//! | [`erfi`]                   | Imaginary error function $\erfi(z) = -i \erf(i z)$              |
//! | [`erfinv`]                 | Inverse of [`erf`], $\erf^{-1}(z)$                              |
//! | [`erfcinv`]                | Inverse of [`erfc`], $\erfc^{-1}(z) = \erf^{-1}(1 - z)$         |
//! | [`erf_zeros`]              | Zeros (roots) of [`erf`]                                        |
//! | [`wofz`]                   | Faddeeva function, $w(z) = e^{-z^2} \erfc(-iz)$                 |
//! | [`dawsn`]                  | Dawson function $D(z) = \frac{\sqrt{\pi}}{2} e^{-z^2} \erfi(z)$ |
//! | [`fresnel`]                | Fresnel integrals $S(z)$ and $C(z)$                             |
//! | [`fresnel_zeros`]          | Zeros (roots) of Fresnel integrals $S(z)$ and $C(z)$            |
//! | [`fresnel_s_zeros`]        | Zeros (roots) of the Fresnel integral $S(z)$                    |
//! | [`fresnel_c_zeros`]        | Zeros (roots) of the Fresnel integral $C(z)$                    |
//! | [`modified_fresnel_plus`]  | Modified Fresnel positive integrals                             |
//! | [`modified_fresnel_minus`] | Modified Fresnel negative integrals                             |
//! | [`voigt_profile`]          | Voigt profile                                                   |
//!
//! # Legendre functions
//!
//! | Function                      | Description                                                       |
//! | ----------------------------- | ----------------------------------------------------------------- |
//! | [`legendre_p`]                | Legendre polynomial of the first kind, $P_n(z)$                   |
//! | [`legendre_p_all`]            | All Legendre polynomials of the first kind                        |
//! | [`assoc_legendre_p`]          | Associated Legendre function of the 1st kind, $P_n^m(z)$          |
//! | [`assoc_legendre_p_all`]      | All associated Legendre polynomials of the 1st kind               |
//! | [`assoc_legendre_p_norm`]     | Normalized associated Legendre polynomial                         |
//! | [`assoc_legendre_p_norm_all`] | All normalized associated Legendre polynomials                    |
//! | [`sph_legendre_p`]            | Spherical Legendre polynomial of the first kind                   |
//! | [`sph_legendre_p_all`]        | All spherical Legendre polynomials of the first kind              |
//! | [`sph_harm_y`]                | Spherical harmonics, $Y_n^m(\theta,\phi)$                         |
//! | [`sph_harm_y_all`]            | All spherical harmonics                                           |
//! | [`legendre_q_all`]            | All Legendre functions of the 2nd kind and derivatives            |
//! | [`assoc_legendre_q_all`]      | All associated Legendre functions of the 2nd kind and derivatives |
//!
//! # Orthogonal polynomials
//!
//! The following functions evaluate values of orthogonal polynomials:
//!
//! | Function                | Name                                 | Notation                    |
//! | ----------------------- | ------------------------------------ | --------------------------- |
//! | [`eval_jacobi`]         | Jacobi                               | $P_n^{(\alpha,\beta)}(z)$   |
//! | [`eval_sh_jacobi`]      | Shifted Jacobi                       | $P_n^{*(\alpha,\beta)}(z)$  |
//! | [`eval_assoc_jacobi`]   | Associated Jacobi                    | $P_n^{(\alpha,\beta)}(x;c)$ |
//! | [`eval_gengegenbauer`]  | Generalized Gegenbauer               | $G_n^{(p,q)}(z)$            |
//! | [`eval_legendre`]       | Legendre                             | $P_n(z)$                    |
//! | [`eval_sh_legendre`]    | Shifted Legendre                     | $P_n^*(z)$                  |
//! | [`eval_zernike_radial`] | Radial Zernike                       | $R_n^m(\rho)$               |
//! | [`eval_chebyshev_t`]    | Chebyshev (first kind)               | $T_n(z)$                    |
//! | [`eval_chebyshev_u`]    | Chebyshev (second kind)              | $U_n(z)$                    |
//! | [`eval_chebyshev_c`]    | Chebyshev (first kind) on $[-2, 2]$  | $C_n(z)$                    |
//! | [`eval_chebyshev_s`]    | Chebyshev (second kind) on $[-2, 2]$ | $S_n(z)$                    |
//! | [`eval_sh_chebyshev_t`] | Shifted Chebyshev (first kind)       | $T_n^*(z)$                  |
//! | [`eval_sh_chebyshev_u`] | Shifted Chebyshev (second kind)      | $U_n^*(z)$                  |
//! | [`eval_gegenbauer`]     | Gegenbauer / Ultraspherical          | $C_n^{(\alpha)}(z)$         |
//! | [`eval_genlaguerre`]    | Generalized Laguerre                 | $L_n^{(\alpha)}(z)$         |
//! | [`eval_laguerre`]       | Laguerre                             | $L_n(z)$                    |
//! | [`eval_hermite_h`]      | Hermite (physicist's)                | $H_n(x)$                    |
//! | [`eval_hermite_he`]     | Hermite (probabilist's)              | $He_n(x)$                   |
//! | [`eval_hahn`]           | Hahn                                 | $Q_n(x;\alpha,\beta,N)$     |
//!
//! Note that [`eval_sh_jacobi`] differs from `scipy.special.eval_sh_jacobi`, which is
//! [`eval_gengegenbauer`] here (scipy/scipy#18988).
//!
//! The following functions compute the nodes and weights of Gauss quadrature, i.e. the roots of
//! these polynomials:
//!
//! | Function                   | Roots of                     |
//! | -------------------------- | ---------------------------- |
//! | [`roots_jacobi`]           | $P_n^{(\alpha,\beta)}$       |
//! | [`roots_sh_jacobi`]        | $P_n^{*(\alpha,\beta)}$      |
//! | [`roots_gengegenbauer`]    | $G_n^{(p,q)}$                |
//! | [`roots_legendre`]         | $P_n$                        |
//! | [`roots_legendre_lobatto`] | $(1 - x^2) P\'_{n-1}(x)$     |
//! | [`roots_legendre_radau`]   | $(1 + x) P_{n-1}^{(0,1)}(x)$ |
//! | [`roots_sh_legendre`]      | $P_n^*$                      |
//! | [`roots_chebyshev_t`]      | $T_n$                        |
//! | [`roots_chebyshev_u`]      | $U_n$                        |
//! | [`roots_chebyshev_c`]      | $C_n$                        |
//! | [`roots_chebyshev_s`]      | $S_n$                        |
//! | [`roots_sh_chebyshev_t`]   | $T_n^*$                      |
//! | [`roots_sh_chebyshev_u`]   | $U_n^*$                      |
//! | [`roots_gegenbauer`]       | $C_n^{(\alpha)}$             |
//! | [`roots_genlaguerre`]      | $L_n^{(\alpha)}$             |
//! | [`roots_laguerre`]         | $L_n$                        |
//! | [`roots_hermite_h`]        | $H_n$                        |
//! | [`roots_hermite_he`]       | $He_n$                       |
//!
//! # Hypergeometric functions
//!
//! | Function   | Description                             | Notation                                                     |
//! | ---------- | --------------------------------------- | ------------------------------------------------------------ |
//! | [`hyp0f0`] | Generalized hypergeometric function     | $_0F_0\left[ \middle\| z\right]$                             |
//! | [`hyp1f0`] | Generalized hypergeometric function     | $_1F_0\left[a\middle\| z\right]$                             |
//! | [`hyp0f1`] | Confluent hypergeometric limit function | $_0F_1\left[b\middle\| z\right]$                             |
//! | [`hyp1f1`] | Confluent hypergeometric function       | $\hyp 1 1 a b z$                                             |
//! | [`hyp0f2`] | Generalized hypergeometric function     | $_0F_2\left[b_1\enspace b_2\middle\| z\right]$               |
//! | [`hyp1f2`] | Generalized hypergeometric function     | $\hyp 1 2 a {b_1\enspace b_2} z$                             |
//! | [`hyp2f0`] | Generalized hypergeometric function     | $_2F_0\left[a_1\enspace a_2\middle\| z\right]$               |
//! | [`hyp2f1`] | Gauss' hypergeometric function          | $\hyp 2 1 {a_1\enspace a_2} b z$                             |
//! | [`hyp2f2`] | Generalized hypergeometric function     | $\hyp 2 2 {a_1\enspace a_2} {b_1\enspace b_2} z$             |
//! | [`hyp3f2`] | Generalized hypergeometric function     | $\hyp 3 2 {a_1\enspace a_2\enspace a_3} {b_1\enspace b_2} z$ |
//! | [`hyppfq`] | Generalized hypergeometric function     | $\hyp p q {a_1\enspace \cdots} {b_1\enspace \cdots} z$       |
//! | [`hyp!`]   | Shorthand for [`hyppfq`]                | $\hyp p q {a_1\enspace \cdots} {b_1\enspace \cdots} z$       |
//! | [`hypu`]   | Confluent hypergeometric function       | $U(a_1,a_2,x)$                                               |
//!
//! # Parabolic cylinder functions
//!
//! | Function     | Description                                                        |
//! | ------------ | ------------------------------------------------------------------ |
//! | [`pbdn_seq`] | [`pbdv`] for the integer orders $0, \ldots, n$ and complex $z$     |
//! | [`pbdv`]     | Parabolic cylinder function $D_v(x)$ and its derivative $D_v\'(x)$ |
//! | [`pbdv_seq`] | [`pbdv`] for the orders $v - \lfloor v\rfloor, \ldots, v$          |
//! | [`pbvv`]     | Parabolic cylinder function $V_v(x)$ and its derivative $V_v\'(x)$ |
//! | [`pbvv_seq`] | [`pbvv`] for the orders $v - \lfloor v\rfloor, \ldots, v$          |
//! | [`pbwa`]     | Parabolic cylinder function $W_a(x)$ and its derivative $W_a\'(x)$ |
//!
//! # Mathieu and related functions
//!
//! | Even                  | Odd                  | Description                                   |
//! | --------------------- | -------------------- | --------------------------------------------- |
//! | [`mathieu_a`]         | [`mathieu_b`]        | Characteristic value of the Mathieu functions |
//! | [`mathieu_ce`]        | [`mathieu_se`]       | Mathieu functions                             |
//! | [`mathieu_cem`]       | [`mathieu_sem`]      | Mathieu functions, of an angle in degrees     |
//! | [`mathieu_modcem1`]   | [`mathieu_modsem1`]  | Modified Mathieu functions of the first kind  |
//! | [`mathieu_modcem2`]   | [`mathieu_modsem2`]  | Modified Mathieu functions of the second kind |
//! | [`mathieu_even_coef`] | [`mathieu_odd_coef`] | Fourier coefficients for Mathieu functions    |
//!
//! # Spheroidal wave functions
//!
//! | Function                 | Description                                           |
//! | ------------------------ | ----------------------------------------------------- |
//! | [`prolate_aswfa_nocv`]   | Prolate spheroidal angular function of the first kind |
//! | [`prolate_radial1_nocv`] | Prolate spheroidal radial function of the first kind  |
//! | [`prolate_radial2_nocv`] | Prolate spheroidal radial function of the second kind |
//! | [`oblate_aswfa_nocv`]    | Oblate spheroidal angular function of the first kind  |
//! | [`oblate_radial1_nocv`]  | Oblate spheroidal radial function of the first kind   |
//! | [`oblate_radial2_nocv`]  | Oblate spheroidal radial function of the second kind  |
//! | [`prolate_segv`]         | Characteristic value of prolate spheroidal function   |
//! | [`oblate_segv`]          | Characteristic value of oblate spheroidal function    |
//! | [`prolate_segv_seq`]     | Characteristic values of prolate spheroidal functions |
//! | [`oblate_segv_seq`]      | Characteristic values of oblate spheroidal functions  |
//!
//! The following functions require pre-computed characteristic value:
//!
//! | Function            | Description                                           |
//! | ------------------- | ----------------------------------------------------- |
//! | [`prolate_aswfa`]   | Prolate spheroidal angular function of the first kind |
//! | [`prolate_radial1`] | Prolate spheroidal radial function of the first kind  |
//! | [`prolate_radial2`] | Prolate spheroidal radial function of the second kind |
//! | [`oblate_aswfa`]    | Oblate spheroidal angular function of the first kind  |
//! | [`oblate_radial1`]  | Oblate spheroidal radial function of the first kind   |
//! | [`oblate_radial2`]  | Oblate spheroidal radial function of the second kind  |
//!
//! # Kelvin functions
//!
//! | Function   | Zeros            | Description                         |
//! | ---------- | ---------------- | ----------------------------------- |
//! | [`kelvin`] | [`kelvin_zeros`] | Kelvin functions as complex numbers |
//! | [`ber`]    | [`ber_zeros`]    | Kelvin function $\ber(x)$           |
//! | [`berp`]   | [`berp_zeros`]   | Derivative of [`ber`], $\ber\'(x)$  |
//! | [`bei`]    | [`bei_zeros`]    | Kelvin function $\bei(x)$           |
//! | [`beip`]   | [`beip_zeros`]   | Derivative of [`bei`], $\bei\'(x)$  |
//! | [`ker`]    | [`ker_zeros`]    | Kelvin function $\ker(x)$           |
//! | [`kerp`]   | [`kerp_zeros`]   | Derivative of [`ker`], $\ker\'(x)$  |
//! | [`kei`]    | [`kei_zeros`]    | Kelvin function $\kei(x)$           |
//! | [`keip`]   | [`keip_zeros`]   | Derivative of [`kei`], $\kei\'(x)$  |
//!
//! # Combinatorics
//!
//! | Function       | Description                                                              |
//! | -------------- | ------------------------------------------------------------------------ |
//! | [`comb`]       | $k$-combinations of $n$ things, $_nC_k = {n \choose k}$                  |
//! | [`comb_rep`]   | $k$-combinations with replacement, $\big(\\!\\!{n \choose k}\\!\\!\big)$ |
//! | [`perm`]       | $k$-permutations of $n$ things, $_nP_k = {n! \over (n-k)!}$              |
//! | [`stirling1`]  | Stirling number of the first kind $s(n,k)$                               |
//! | [`stirling2`]  | Stirling number of the second kind $S(n,k)$                              |
//!
//! # Integer sequences
//!
//! | Function      | Description                       |
//! | ------------- | --------------------------------- |
//! | [`partition`] | Integer partition function $p(n)$ |
//! | [`bell`]      | Bell number $B_n$                 |
//! | [`catalan`]   | Catalan number $C_n$              |
//! | [`fibonacci`] | Fibonacci number $F_n$            |
//! | [`lucas`]     | Lucas number $L_n$                |
//!
//! # Factorials
//!
//! | Function                   | Description                               |
//! | -------------------------- | ----------------------------------------- |
//! | [`factorial`]              | Factorial $n!$                            |
//! | [`factorial_checked`]      | [`factorial`] with overflow checking      |
//! | [`hyperfactorial`]         | Hyperfactorial $H(n)$                     |
//! | [`multifactorial`]         | Multifactorial $n!_{(k)}$                 |
//! | [`multifactorial_checked`] | [`multifactorial`] with overflow checking |
//! | [`superfactorial`]         | Superfactorial $\mathrm{sf}(n)$           |
//!
//! # Exponential integrals
//!
//! | Function        | Description                                              |
//! | --------------- | -------------------------------------------------------- |
//! | [`expn`]        | Generalized exponential integral $E_\nu(x)$              |
//! | [`expi`]        | Exponential integral $Ei(x)$                             |
//! | [`exp1`]        | Exponential integral $E_1(x)$                            |
//! | [`scaled_exp1`] | Scaled exponential integral $x e^x E_1(x)$               |
//! | [`scaled_expn`] | Scaled generalized exponential integral $x e^x E_\nu(x)$ |
//!
//! # Fermi-Dirac integrals
//!
//! | Function        | Description                            |
//! | --------------- | -------------------------------------- |
//! | [`fermi_dirac`] | Complete Fermi-Dirac integral $F_j(x)$ |
//!
//! # Zeta functions
//!
//! | Function          | Description                                                |
//! | ----------------- | ---------------------------------------------------------- |
//! | [`zeta`]          | Hurwitz zeta function $\zeta(z,q)$ for real or complex $z$ |
//! | [`riemann_zeta`]  | Riemann zeta function $\zeta(z)$ for real or complex $z$   |
//! | [`zetac`]         | $\zeta(x) - 1$ for real $x$                                |
//! | [`dirichlet_eta`] | Dirichlet eta function $\eta(s)$ for real $s$              |
//! | [`lerch_phi`]     | Lerch transcendent $\Phi(z,s,a)$ for real arguments        |
//!
//! ## Harmonic numbers
//!
//! | Function                    | Description                                                 |
//! | --------------------------- | ----------------------------------------------------------- |
//! | [`gen_harmonic`]            | Generalized harmonic number $H_{n,a} = \sum_{i=1}^n i^{-a}$ |
//! | [`normalized_gen_harmonic`] | Normalized partial sum $\sum_{i=j}^k i^{-a} / H_{n,a}$      |
//!
//! # Lambert W and related functions
//!
//! | Function        | Description                            |
//! | --------------- | -------------------------------------- |
//! | [`lambertw`]    | Lambert W function                     |
//! | [`lambertw_bp`] | Lambert W relative to its branch point |
//! | [`wrightomega`] | Wright Omega function                  |
//!
//! # Other special functions
//!
//! | Function        | Description                                                  |
//! | --------------- | ------------------------------------------------------------ |
//! | [`agm`]         | Arithmetic-geometric mean of two scalars                     |
//! | [`bernoulli`]   | Bernoulli numbers $B_0,\dotsc,B_{N-1}$                       |
//! | [`binom`]       | Binomial coefficient $\binom{n}{k}$ for real input           |
//! | [`binomln`]     | Logarithm of the absolute binomial coefficient               |
//! | [`diric`]       | Periodic sinc function, also called the Dirichlet kernel     |
//! | [`euler`]       | Euler numbers $E_0,\dotsc,E_{N-1}$                           |
//! | [`sici`]        | Sine and cosine integrals $\Si(z)$ and $\Ci(z)$              |
//! | [`shichi`]      | Hyperbolic sine and cosine integrals $\Shi(z)$ and $\Chi(z)$ |
//! | [`softmax`]     | Softmax function                                             |
//! | [`log_softmax`] | Logarithm of the softmax function                            |
//! | [`polylog`]     | Polylogarithm $\mathrm{Li}_s(z)$                             |
//! | [`spence`]      | Spence's function, also known as the dilogarithm             |
//! | [`softplus`]    | $\ln(1 + e^x)$                                               |
//! | [`log1mexp`]    | $\ln(1 - e^x)$                                               |
//!
//! # Convenience functions
//!
//! | Function       | Description                                         |
//! | -------------- | --------------------------------------------------- |
//! | [`cbrt`]       | $\sqrt\[3\]{x}$                                     |
//! | [`exp10`]      | $10^x$                                              |
//! | [`exp2`]       | $2^x$                                               |
//! | [`radian`]     | Convert from degrees to radians                     |
//! | [`cosdg`]      | Cosine of an angle in degrees                       |
//! | [`sindg`]      | Sine of an angle in degrees                         |
//! | [`tandg`]      | Tangent of an angle in degrees                      |
//! | [`cotdg`]      | Cotangent of an angle in degrees                    |
//! | [`cospi`]      | $\cos(\pi z)$                                       |
//! | [`sinpi`]      | $\sin(\pi z)$                                       |
//! | [`log1p`]      | $\ln(1+z)$                                          |
//! | [`log1pmx`]    | $\ln(1+x) - x$                                      |
//! | [`expm1`]      | $e^x - 1$                                           |
//! | [`cosm1`]      | $\cos(x) - 1$                                       |
//! | [`powm1`]      | $x^y - 1$                                           |
//! | [`round`]      | Round to nearest or even integer-valued float       |
//! | [`xlogy`]      | $x \ln(y)$ or $0$ if $x = 0$                        |
//! | [`xlog1py`]    | $x \ln(1+y)$ or $0$ if $x = 0$                      |
//! | [`logaddexp`]  | $\ln(e^x + e^y)$                                    |
//! | [`logaddexp2`] | $\log_2(2^x + 2^y)$                                 |
//! | [`logsumexp`]  | $\ln \sum e^{x_i}$                                  |
//! | [`exprel`]     | Relative error exponential, $e^x - 1 \over x$       |
//! | [`sinc`]       | Normalized sinc function, $\sin(\pi x) \over \pi x$ |
//!

#![forbid(unsafe_code)]
#![warn(
    missing_debug_implementations,
    missing_docs,
    rust_2018_idioms,
    unreachable_pub
)]
#![warn(clippy::pedantic)]
// Allow the common porting idioms, to keep the Rust close to the C++
#![allow(
    clippy::doc_markdown,
    clippy::many_single_char_names,
    clippy::similar_names,
    // exact comparisons such as `x == 0.0` and `x == x.floor()` are intended
    clippy::float_cmp,
    // `as` casts follow the C++ conversions (see the local notes for edge cases)
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::cast_sign_loss,
    // coefficients are copied verbatim, so that they can be diffed against the C++
    clippy::excessive_precision,
    clippy::unreadable_literal,
    // functions keep the size, signature, and branch order of the C++
    clippy::too_many_arguments,
    clippy::too_many_lines,
    clippy::if_not_else,
    // `!(a > b)` also catches NaN, like in the C++
    clippy::neg_cmp_op_on_partial_ord,
    // `f64::midpoint` can change results, and it also flags factors like `0.5 * (k + 0.5)`
    clippy::manual_midpoint
)]

mod ext;
mod numpy;
mod scipy_special;
mod utils;
mod xsf;

pub(crate) mod sealed {
    pub trait Sealed {}
    impl Sealed for f32 {}
    impl Sealed for f64 {}
    impl<const L: usize> Sealed for [f64; L] {}
    impl Sealed for &[f64] {}
    impl Sealed for i8 {}
    impl Sealed for i16 {}
    impl Sealed for i32 {}
    impl Sealed for i64 {}
    impl Sealed for i128 {}
    impl Sealed for isize {}
    impl Sealed for u8 {}
    impl Sealed for u16 {}
    impl Sealed for u32 {}
    impl Sealed for u64 {}
    impl Sealed for u128 {}
    impl Sealed for usize {}
    impl Sealed for num_bigint::BigInt {}
    impl Sealed for num_bigint::BigUint {}
    impl Sealed for num_complex::Complex<f64> {}
}

pub use ext::*;
pub use numpy::*;
pub use scipy_special::*;
pub use xsf::*;
