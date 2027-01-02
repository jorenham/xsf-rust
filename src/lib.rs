//! A more accurate superset of `scipy.special` in pure Rust.
//!
//! It started as a port of [xsf](https://github.com/scipy/xsf/), the C++ library that powers
//! `scipy.special`, and has since gained many other special functions and statistical
//! distributions. Compared with xsf, it is [more accurate] in most of the tested domains, and
//! [faster] on average.
//!
//! [more accurate]: https://github.com/jorenham/xsf-rust/blob/master/docs/accuracy.md
//! [faster]: https://github.com/jorenham/xsf-rust/blob/master/docs/performance.md
//!
//! All `scipy.special` functions are available, except for the orthogonal polynomial objects
//! (e.g. `legendre`) and the error handling (`errstate`, `geterr`, `seterr`). See the
//! [`scipy.special` documentation](https://docs.scipy.org/doc/scipy/reference/special.html)
//! for additional information.
//!
//! # Optional features
//!
//! | Feature        | Adds                                                                 |
//! | -------------- | -------------------------------------------------------------------- |
//! | `ndarray`      | Conversion from [`LegendreTable`] to `ndarray::Array2`               |
//! | `num-rational` | `bernoulli_exact`: exact Bernoulli numbers as `num_rational::Ratio`s |
//!
//! # Airy functions
//!
//! | Function           | Description                                                 |
//! | ------------------ | ----------------------------------------------------------- |
//! | [`airy`]           | Airy functions and derivatives                              |
//! | [`airy_scaled`]    | Exponentially scaled Airy functions and derivatives         |
//! | [`airy_ai_zeros`]  | Zeros and values of the Airy function Ai and its derivative |
//! | [`airy_bi_zeros`]  | Zeros and values of the Airy function Bi and its derivative |
//! | [`airy_integrals`] | Integrals of Airy functions                                 |
//!
//! # Elliptic functions and integrals
//!
//! | Elliptic integral | 1st kind      | 2nd kind      | 3rd kind       |
//! | ----------------- | ------------- | ------------- | -------------- |
//! | Complete          | [`ellipk`]    | [`ellipe`]    | [`ellippi`]    |
//! | Incomplete        | [`ellipkinc`] | [`ellipeinc`] | [`ellippiinc`] |
//! | Carlson symmetric | [`elliprf`]   | [`elliprg`]   | [`elliprj`]    |
//!
//! | Function     | Description                                             | Notation                    |
//! | ------------ | ------------------------------------------------------- | --------------------------- |
//! | [`ellipkm1`] | Complete elliptic integral of the 1st kind near $m = 1$ | $K(1 - p)$                  |
//! | [`elliprc`]  | Carlson's degenerate integral                           | $R_C(x,y) = R_F(x,y,y)$     |
//! | [`elliprd`]  | Carlson's symmetric integral                            | $R_D(x,y,z) = R_J(x,y,z,z)$ |
//! | [`ellipcel`] | Bulirsch's general complete elliptic integral           |                             |
//!
//! ## Jacobian elliptic and theta functions
//!
//! | Function            | Description                   | Notation           |
//! | ------------------- | ----------------------------- | ------------------ |
//! | [`ellipj`]          | Jacobian elliptic functions   |                    |
//! | [`jacobi_theta`]    | Jacobi theta functions        | $\theta_j(z,q)$    |
//! | [`jacobi_theta_ln`] | Logarithm of [`jacobi_theta`] | $\ln\theta_j(z,q)$ |
//!
//! ## Weierstrass elliptic and modular functions
//!
//! | Function                     | Description                     | Notation              |
//! | ---------------------------- | ------------------------------- | --------------------- |
//! | [`weierstrass_p`]            | Weierstrass elliptic function   | $\wp(z; g_2, g_3)$    |
//! | [`weierstrass_p_prime`]      | Derivative of [`weierstrass_p`] | $\wp\'(z; g_2, g_3)$  |
//! | [`weierstrass_zeta`]         | Weierstrass zeta function       | $\zeta(z; g_2, g_3)$  |
//! | [`weierstrass_sigma`]        | Weierstrass sigma function      | $\sigma(z; g_2, g_3)$ |
//! | [`weierstrass_half_periods`] | Weierstrass half-periods        | $\omega_1, \omega_3$  |
//! | [`weierstrass_invariants`]   | Weierstrass lattice invariants  | $g_2, g_3$            |
//! | [`dedekind_eta`]             | Dedekind eta function           | $\eta(\tau)$          |
//! | [`klein_invariant`]          | Klein's absolute invariant      | $J(\tau)$             |
//!
//! # Ellipsoidal harmonics
//!
//! | Function         | Description                                  | Notation     |
//! | ---------------- | -------------------------------------------- | ------------ |
//! | [`ellip_harm`]   | Ellipsoidal harmonic functions               | $E^p_n(s)$   |
//! | [`ellip_harm_2`] | Ellipsoidal harmonic functions               | $F^p_n(s)$   |
//! | [`ellip_normal`] | Ellipsoidal harmonic normalization constants | $\gamma^p_n$ |
//!
//! # Bessel functions
//!
//! The rows are the Bessel functions of the 1st and 2nd kind $J_v(z)$ and $Y_v(z)$, modified Bessel
//! functions $I_v(z)$ and $K_v(z)$, and Hankel functions $H_v^{(1)}(z)$ and $H_v^{(2)}(z)$. The
//! logarithms and the functions of order 0 and 1 take a real $x$, and an `e` suffix marks
//! exponential scaling.
//!
//! |             | Function     | Scaled        | Logarithm       | Derivative         | Order 0                         | Order 1                         | Consecutive orders                    |
//! | ----------- | ------------ | ------------- | --------------- | ------------------ | ------------------------------- | ------------------------------- | ------------------------------------- |
//! | $J_v$       | [`bessel_j`] | [`bessel_je`] |                 | [`bessel_j_prime`] | [`bessel_j0`]                   | [`bessel_j1`]                   | [`bessel_j_seq`]<br>[`bessel_je_seq`] |
//! | $Y_v$       | [`bessel_y`] | [`bessel_ye`] |                 | [`bessel_y_prime`] | [`bessel_y0`]                   | [`bessel_y1`]                   | [`bessel_y_seq`]<br>[`bessel_ye_seq`] |
//! | $I_v$       | [`bessel_i`] | [`bessel_ie`] | [`bessel_i_ln`] | [`bessel_i_prime`] | [`bessel_i0`]<br>[`bessel_i0e`] | [`bessel_i1`]<br>[`bessel_i1e`] | [`bessel_i_seq`]<br>[`bessel_ie_seq`] |
//! | $K_v$       | [`bessel_k`] | [`bessel_ke`] | [`bessel_k_ln`] | [`bessel_k_prime`] | [`bessel_k0`]<br>[`bessel_k0e`] | [`bessel_k1`]<br>[`bessel_k1e`] | [`bessel_k_seq`]<br>[`bessel_ke_seq`] |
//! | $H_v^{(1)}$ | [`hankel_1`] | [`hankel_1e`] |                 | [`hankel_1_prime`] |                                 |                                 | [`hankel_1_seq`]<br>[`hankel_1e_seq`] |
//! | $H_v^{(2)}$ | [`hankel_2`] | [`hankel_2e`] |                 | [`hankel_2_prime`] |                                 |                                 | [`hankel_2_seq`]<br>[`hankel_2e_seq`] |
//!
//! | Function                | Description                                               | Notation                       |
//! | ----------------------- | --------------------------------------------------------- | ------------------------------ |
//! | [`wright_bessel`]       | Wright's generalized Bessel function                      |                                |
//! | [`log_wright_bessel`]   | Natural logarithm of Wright's generalized Bessel function |                                |
//! | [`mittag_leffler`]      | Two-parameter Mittag-Leffler function                     | $E_{\alpha,\beta}(z)$          |
//! | [`jahnke_emden_lambda`] | Jahnke-Emden Lambda function and derivatives              | $\Lambda_{\nu}(x)$             |
//! | [`bessel_k_dv`]         | Order derivative                                          | $\partial K_v(x) / \partial v$ |
//! | [`iv_ratio`]            | Ratio of modified Bessel functions                        | $I_v(x) / I_{v-1}(x)$          |
//! | [`iv_ratio_c`]          | Complement of [`iv_ratio`]                                | $1 - I_v(x) / I_{v-1}(x)$      |
//! | [`iv_ratioinv`]         | Inverse of [`iv_ratio`] with respect to $x$               |                                |
//!
//! ## Zeros of Bessel functions
//!
//! | Function                  | Description                                     | Notation                                   |
//! | ------------------------- | ----------------------------------------------- | ------------------------------------------ |
//! | [`bessel_zeros`]          | Zeros of Bessel functions and their derivatives | $J_v(x)$, $J_v\'(x)$, $Y_v(x)$, $Y_v\'(x)$ |
//! | [`bessel_j_jprime_zeros`] | Zeros of all integer orders, in ascending order | $J_n(x)$, $J_n\'(x)$                       |
//! | [`bessel_y0_zeros`]       | Real or complex zeros                           | $Y_0(z)$                                   |
//! | [`bessel_y1_zeros`]       | Real or complex zeros                           | $Y_1(z)$                                   |
//! | [`bessel_y1_prime_zeros`] | Real or complex zeros                           | $Y_1\'(z)$                                 |
//!
//! ## Integrals of Bessel functions
//!
//! | Function       | Description                                                |
//! | -------------- | ---------------------------------------------------------- |
//! | [`it1j0y0`]    | Integrals of Bessel functions of order 0                   |
//! | [`it2j0y0`]    | Integrals related to Bessel functions of order 0           |
//! | [`it1i0k0`]    | Integrals of modified Bessel functions of order 0          |
//! | [`it2i0k0`]    | Integrals related to modified Bessel functions of order 0  |
//! | [`besselpoly`] | Weighted integral of the Bessel function of the first kind |
//!
//! ## Spherical Bessel functions
//!
//! | Kind                        | Function         | Derivative             |
//! | --------------------------- | ---------------- | ---------------------- |
//! | 1st kind, $j_n(z)$          | [`sph_bessel_j`] | [`sph_bessel_j_prime`] |
//! | 2nd kind, $y_n(z)$          | [`sph_bessel_y`] | [`sph_bessel_y_prime`] |
//! | Modified 1st kind, $i_n(z)$ | [`sph_bessel_i`] | [`sph_bessel_i_prime`] |
//! | Modified 2nd kind, $k_n(z)$ | [`sph_bessel_k`] | [`sph_bessel_k_prime`] |
//!
//! ## Riccati-Bessel functions
//!
//! | Function      | Description                                                   |
//! | ------------- | ------------------------------------------------------------- |
//! | [`riccati_j`] | Riccati-Bessel function of the first kind and its derivative  |
//! | [`riccati_y`] | Riccati-Bessel function of the second kind and its derivative |
//!
//! # Struve and related functions
//!
//! | Function         | Description                                         | Notation              |
//! | ---------------- | --------------------------------------------------- | --------------------- |
//! | [`struve_h`]     | Struve function                                     | $H_{\nu}(x)$          |
//! | [`struve_l`]     | Modified Struve function                            | $L_{\nu}(x)$          |
//! | [`itstruve0`]    | Integral of the Struve function of order 0          | $H_0(x)$              |
//! | [`it2struve0`]   | Integral related to the Struve function of order 0  |                       |
//! | [`itmodstruve0`] | Integral of the modified Struve function of order 0 | $L_0(x)$              |
//! | [`anger_j`]      | Anger function                                      | $\mathbf{J}_{\nu}(x)$ |
//! | [`weber_e`]      | Weber function                                      | $\mathbf{E}_{\nu}(x)$ |
//! | [`lommel_s1`]    | Lommel function                                     | $s_{\mu,\nu}(x)$      |
//! | [`lommel_s2`]    | Lommel function                                     | $S_{\mu,\nu}(x)$      |
//! | [`lommel_u`]     | Lommel function of two variables                    | $U_n(w, z)$           |
//! | [`lommel_v`]     | Lommel function of two variables                    | $V_n(w, z)$           |
//!
//! # Continuous distributions
//!
//! The inverse functions solve for the random variable, or for the parameter in parentheses.
//!
//! | Distribution          | CDF                   | SF         | Inverse               | Inverse w.r.t. a parameter                                               |
//! | --------------------- | --------------------- | ---------- | --------------------- | ------------------------------------------------------------------------ |
//! | Beta                  | see [`betainc`]       |            |                       | [`btdtria`] (`a`)<br>[`btdtrib`] (`b`)                                   |
//! | F                     | [`fdtr`]              | [`fdtrc`]  | [`fdtri`]             | [`fdtridfd`] (`dfd`)                                                     |
//! | Noncentral F          | [`ncfdtr`]            |            | [`ncfdtri`]           | [`ncfdtridfd`] (`dfd`)<br>[`ncfdtridfn`] (`dfn`)<br>[`ncfdtrinc`] (`nc`) |
//! | Gamma                 | [`gdtr`]              | [`gdtrc`]  | [`gdtrix`]            | [`gdtria`] (`a`)<br>[`gdtrib`] (`b`)                                     |
//! | Noncentral t          | [`nctdtr`]            |            | [`nctdtrit`]          | [`nctdtridf`] (`df`)<br>[`nctdtrinc`] (`nc`)                             |
//! | Normal                | [`ndtr`]              |            | [`ndtri`]             | [`nrdtrimn`] (`mean`)<br>[`nrdtrisd`] (`std`)                            |
//! | Normal, logarithm     | [`log_ndtr`], log CDF |            | [`ndtri_exp`]         |                                                                          |
//! | Student's t           | [`stdtr`]             |            | [`stdtri`]            | [`stdtridf`] (`nu`)                                                      |
//! | Chi square            | [`chdtr`]             | [`chdtrc`] | [`chdtri`], of the SF | [`chdtriv`] (`v`)                                                        |
//! | Noncentral chi square | [`chndtr`]            |            | [`chndtri`]           | [`chndtridf`] (`df`)<br>[`chndtrinc`] (`nc`)                             |
//! | Tukey-Lambda          | [`tukeylambdacdf`]    |            |                       |                                                                          |
//! | Von Mises             | [`von_mises_cdf`]     |            |                       |                                                                          |
//! | Raised cosine         | [`cosine_cdf`]        |            | [`cosine_invcdf`]     |                                                                          |
//!
//! | Function    | Description       |
//! | ----------- | ----------------- |
//! | [`owens_t`] | Owen's T function |
//!
//! ## Generalized hyperbolic
//!
//! | Function                 | Description                        |
//! | ------------------------ | ---------------------------------- |
//! | [`genhyperbolic_cdf`]    | Cumulative distribution function   |
//! | [`genhyperbolic_sf`]     | Survival function                  |
//! | [`genhyperbolic_pdf`]    | Probability density function       |
//! | [`genhyperbolic_logpdf`] | Logarithm of [`genhyperbolic_pdf`] |
//!
//! ## Generalized inverse Gaussian
//!
//! | Function               | Description                      |
//! | ---------------------- | -------------------------------- |
//! | [`geninvgauss_cdf`]    | Cumulative distribution function |
//! | [`geninvgauss_sf`]     | Survival function                |
//! | [`geninvgauss_pdf`]    | Probability density function     |
//! | [`geninvgauss_logpdf`] | Logarithm of [`geninvgauss_pdf`] |
//!
//! ## Lévy alpha-stable
//!
//! | Function            | Description                      |
//! | ------------------- | -------------------------------- |
//! | [`levy_stable_cdf`] | Cumulative distribution function |
//! | [`levy_stable_sf`]  | Survival function                |
//! | [`levy_stable_pdf`] | Probability density function     |
//!
//! ## Pearson
//!
//! | Function           | Description                      |
//! | ------------------ | -------------------------------- |
//! | [`pearson_cdf`]    | Cumulative distribution function |
//! | [`pearson_sf`]     | Survival function                |
//! | [`pearson_pdf`]    | Probability density function     |
//! | [`pearson_logpdf`] | Logarithm of [`pearson_pdf`]     |
//!
//! ## Pearson type IV
//!
//! | Function            | Description                      |
//! | ------------------- | -------------------------------- |
//! | [`pearson4_cdf`]    | Cumulative distribution function |
//! | [`pearson4_sf`]     | Survival function                |
//! | [`pearson4_pdf`]    | Probability density function     |
//! | [`pearson4_logpdf`] | Logarithm of [`pearson4_pdf`]    |
//!
//! ## Studentized range
//!
//! | Function                   | Description                      |
//! | -------------------------- | -------------------------------- |
//! | [`studentized_range_cdf`]  | Cumulative distribution function |
//! | [`studentized_range_sf`]   | Survival function                |
//! | [`studentized_range_icdf`] | Inverse of the CDF               |
//! | [`studentized_range_isf`]  | Inverse of the survival function |
//!
//! ## Tracy-Widom
//!
//! | Function            | Description                      |
//! | ------------------- | -------------------------------- |
//! | [`tracy_widom_cdf`] | Cumulative distribution function |
//! | [`tracy_widom_sf`]  | Survival function                |
//! | [`tracy_widom_pdf`] | Probability density function     |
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
//! # Discrete distributions
//!
//! The inverse functions solve for the random variable, or for the parameter in parentheses.
//!
//! | Distribution      | CDF       | SF         | Inverse in real `k` | Inverse w.r.t. a parameter            |
//! | ----------------- | --------- | ---------- | ------------------- | ------------------------------------- |
//! | Binomial          | [`bdtr`]  | [`bdtrc`]  | [`bdtrik`]          | [`bdtri`] (`p`)<br>[`bdtrin`] (`n`)   |
//! | Negative binomial | [`nbdtr`] | [`nbdtrc`] | [`nbdtrik`]         | [`nbdtri`] (`p`)<br>[`nbdtrin`] (`n`) |
//! | Poisson           | [`pdtr`]  | [`pdtrc`]  | [`pdtrik`]          | [`pdtri`] (`m`)                       |
//!
//! | Distribution     | PMF                       | CDF                                                |
//! | ---------------- | ------------------------- | -------------------------------------------------- |
//! | Poisson binomial | [`poisson_binom_pmf_all`] | [`poisson_binom_cdf`]<br>[`poisson_binom_cdf_all`] |
//!
//! | Noncentral hypergeometric | Fisher                     | Wallenius                     |
//! | ------------------------- | -------------------------- | ----------------------------- |
//! | PMF                       | [`nchypergeom_fisher_pmf`] | [`nchypergeom_wallenius_pmf`] |
//! | CDF                       | [`nchypergeom_fisher_cdf`] | [`nchypergeom_wallenius_cdf`] |
//! | SF                        | [`nchypergeom_fisher_sf`]  | [`nchypergeom_wallenius_sf`]  |
//!
//! # Null distributions
//!
//! | Statistic                                | CDF              | SF                           |
//! | ---------------------------------------- | ---------------- | ---------------------------- |
//! | Ansari-Bradley                           | [`ansari`]       | [`ansaric`]                  |
//! | Mann-Whitney `U`                         | [`mannwhitneyu`] | [`mannwhitneyuc`], inclusive |
//! | Kendall's tau                            | [`kendalltau`]   | [`kendalltauc`], inclusive   |
//! | One-sample Kolmogorov-Smirnov, two-sided | [`kolmogn1`]     | [`kolmogn1c`]                |
//! | Two-sample Kolmogorov-Smirnov, two-sided | [`kolmogn2`]     | [`kolmogn2c`]                |
//!
//! ## Kolmogorov and Kolmogorov-Smirnov
//!
//! | Distribution              | CDF          | SF             | Inverse of CDF | Inverse of SF | Derivative of SF |
//! | ------------------------- | ------------ | -------------- | -------------- | ------------- | ---------------- |
//! | Two-sided KS limit        | [`kolmogc`]  | [`kolmogorov`] | [`kolmogci`]   | [`kolmogi`]   | [`kolmogp`]      |
//! | One-sample KS (one-sided) | [`smirnovc`] | [`smirnov`]    | [`smirnovci`]  | [`smirnovi`]  | [`smirnovp`]     |
//!
//! ## Cramér-von Mises
//!
//! | Function          | Description                                        | Notation                              |
//! | ----------------- | -------------------------------------------------- | ------------------------------------- |
//! | [`cdf_cvm_inf`]   | Limiting CDF of the Cramér-von Mises statistic     | $\lim\_{n \to \infty} \Pr(T_n \le x)$ |
//! | [`cdf_cvm`]       | CDF of the Cramér-von Mises statistic              | $\Pr(T_n \le x)$                      |
//! | [`cdf_cvm_2samp`] | CDF of the two-sample rank statistic               | $\Pr(U \le u)$                        |
//! | [`sf_cvm_2samp`]  | Survival function of the two-sample rank statistic | $\Pr(U > u)$                          |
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
//! | Function      | Description            | Notation                  |
//! | ------------- | ---------------------- | ------------------------- |
//! | [`logit`]     | Logit function         | $\ln \( \frac{x}{1-x} \)$ |
//! | [`expit`]     | Expit function         | $\frac{1}{1 + \exp(-x)}$  |
//! | [`log_expit`] | Logarithm of [`expit`] |                           |
//!
//! # Information Theory functions
//!
//! | Function         | Description                                                    | Notation                  |
//! | ---------------- | -------------------------------------------------------------- | ------------------------- |
//! | [`entr`]         | Elementwise function for computing entropy                     | $H\[X\]$                  |
//! | [`rel_entr`]     | Elementwise function for computing relative entropy            | $H\[X \rvert Y\]$         |
//! | [`kl_div`]       | Elementwise function for computing Kullback-Leibler divergence |                           |
//! | [`huber`]        | Huber loss function                                            | $L_\delta(r)$             |
//! | [`pseudo_huber`] | Pseudo-Huber loss function                                     | $\widetilde{L}_\delta(r)$ |
//!
//! # Gamma and related functions
//!
//! | Function           | Description                                                       | Notation                                           |
//! | ------------------ | ----------------------------------------------------------------- | -------------------------------------------------- |
//! | [`gamma`]          | Gamma function                                                    | $\Gamma(z)$                                        |
//! | [`gammaln`]        | Log-gamma function                                                | $\ln\abs{\Gamma(z)}$                               |
//! | [`loggamma`]       | Principal branch of the log-gamma function                        | $\ln \Gamma(z)$                                    |
//! | [`gammasgn`]       | Sign of [`gamma`]                                                 | $\sgn(\Gamma(z))$                                  |
//! | [`barnes_g`]       | Barnes G-function                                                 | $G(x)$                                             |
//! | [`log_barnes_g`]   | Logarithm of the absolute Barnes G-function                       | $\ln\abs{G(x)}$                                    |
//! | [`beta`]           | Beta function                                                     | $\B(a,b) = {\Gamma(a)\Gamma(b) \over \Gamma(a+b)}$ |
//! | [`betaln`]         | Log-Beta function                                                 | $\ln\abs{\B(a,b)}$                                 |
//! | [`multibetaln`]    | Log of the multivariate Beta function                             |                                                    |
//! | [`digamma`]        | The digamma function                                              | $\psi(z)$                                          |
//! | [`digammainv`]     | Inverse of [`digamma`]                                            | $\psi^{-1}(y)$                                     |
//! | [`ln_sub_digamma`] | Logarithm minus digamma, for positive real input                  | $\ln x - \psi(x)$                                  |
//! | [`trigamma`]       | The trigamma function                                             | $\psi\'(z)$                                        |
//! | [`polygamma`]      | The polygamma function                                            | $\psi^{(n)}(x)$                                    |
//! | [`multigammaln`]   | Log of multivariate gamma, sometimes called the generalized gamma |                                                    |
//! | [`rgamma`]         | Reciprocal of the gamma function                                  | $\frac{1}{\Gamma(z)}$                              |
//! | [`pow_rising`]     | Rising factorial                                                  | $\rpow x m = {\Gamma(x+m) \over \Gamma(x)}$        |
//! | [`pow_rising_ln`]  | Natural logarithm of the absolute rising factorial                |                                                    |
//! | [`pow_falling`]    | Falling factorial                                                 | $\fpow x m = {\Gamma(x+1) \over \Gamma(x+1-m)}$    |
//! | [`pow_falling_ln`] | Natural logarithm of the absolute falling factorial               |                                                    |
//!
//! ## Incomplete gamma and beta functions
//!
//! | Regularized             | Gamma, $P(a,x)$   | Beta, $\I_x(a,b)$ |
//! | ----------------------- | ----------------- | ----------------- |
//! | Function                | [`gammainc`]      | [`betainc`]       |
//! | Complement              | [`gammaincc`]     | [`betaincc`]      |
//! | Inverse                 | [`gammaincinv`]   | [`betaincinv`]    |
//! | Inverse of complement   | [`gammainccinv`]  | [`betainccinv`]   |
//! | Logarithm               | [`log_gammainc`]  | [`log_betainc`]   |
//! | Logarithm of complement | [`log_gammaincc`] | [`log_betaincc`]  |
//! | Derivative w.r.t. $a$   | [`gammainc_da`]   | [`betainc_da`]    |
//! | Derivative w.r.t. $b$   |                   | [`betainc_db`]    |
//!
//! # Error function and Fresnel integrals
//!
//! | Function                   | Description                                         | Notation                                        |
//! | -------------------------- | --------------------------------------------------- | ----------------------------------------------- |
//! | [`erf`]                    | Error function                                      | $\erf(z)$                                       |
//! | [`erfdiff`]                | Error function difference                           | $\erf(b) - \erf(a)$                             |
//! | [`erfdiff_ln`]             | Logarithm of the absolute error function difference |                                                 |
//! | [`erfc`]                   | Complementary error function                        | $\erfc(z) = 1 - \erf(z)$                        |
//! | [`erfcx`]                  | Scaled complementary error function                 | $e^{z^2} \erfc(z)$                              |
//! | [`erfi`]                   | Imaginary error function                            | $\erfi(z) = -i \erf(i z)$                       |
//! | [`erfinv`]                 | Inverse of [`erf`]                                  | $\erf^{-1}(z)$                                  |
//! | [`erfcinv`]                | Inverse of [`erfc`]                                 | $\erfc^{-1}(z) = \erf^{-1}(1 - z)$              |
//! | [`erf_zeros`]              | Zeros (roots) of [`erf`]                            |                                                 |
//! | [`wofz`]                   | Faddeeva function                                   | $w(z) = e^{-z^2} \erfc(-iz)$                    |
//! | [`dawsn`]                  | Dawson function                                     | $D(z) = \frac{\sqrt{\pi}}{2} e^{-z^2} \erfi(z)$ |
//! | [`fresnel`]                | Fresnel integrals                                   | $S(z)$, $C(z)$                                  |
//! | [`fresnel_zeros`]          | Zeros of the Fresnel integrals                      | $S(z)$, $C(z)$                                  |
//! | [`fresnel_s_zeros`]        | Zeros (roots) of the Fresnel integral               | $S(z)$                                          |
//! | [`fresnel_c_zeros`]        | Zeros (roots) of the Fresnel integral               | $C(z)$                                          |
//! | [`modified_fresnel_plus`]  | Modified Fresnel positive integrals                 |                                                 |
//! | [`modified_fresnel_minus`] | Modified Fresnel negative integrals                 |                                                 |
//! | [`voigt_profile`]          | Voigt profile                                       |                                                 |
//!
//! # Legendre functions
//!
//! | Function                                  | One degree                | Through degree $n$            |
//! | ----------------------------------------- | ------------------------- | ----------------------------- |
//! | Legendre polynomial $P_n(z)$              | [`legendre_p`]            | [`legendre_p_all`]            |
//! | Associated Legendre function $P_n^m(z)$   | [`assoc_legendre_p`]      | [`assoc_legendre_p_all`]      |
//! | Normalized associated Legendre polynomial | [`assoc_legendre_p_norm`] | [`assoc_legendre_p_norm_all`] |
//! | Spherical Legendre polynomial             | [`sph_legendre_p`]        | [`sph_legendre_p_all`]        |
//! | Spherical harmonic $Y_n^m(\theta,\phi)$   | [`sph_harm_y`]            | [`sph_harm_y_all`]            |
//! | Spin-weighted spherical harmonic          | [`spin_sph_harm_y`]       |                               |
//!
//! | 2nd kind, with derivatives              | Through degree $n$       |
//! | --------------------------------------- | ------------------------ |
//! | Legendre function $Q_n(z)$              | [`legendre_q_all`]       |
//! | Associated Legendre function $Q_n^m(z)$ | [`assoc_legendre_q_all`] |
//!
//! The `_all` functions with an order $m$ return a [`LegendreTable`], or two for
//! [`assoc_legendre_q_all`] (values and derivatives).
//!
//! # Orthogonal polynomials
//!
//! The roots functions compute the nodes and weights of Gauss quadrature, i.e. the roots of these
//! polynomials.
//!
//! | Name                                 | Notation                     | Value                   | Roots                      |
//! | ------------------------------------ | ---------------------------- | ----------------------- | -------------------------- |
//! | Jacobi                               | $P_n^{(\alpha,\beta)}(z)$    | [`eval_jacobi`]         | [`roots_jacobi`]           |
//! | Shifted Jacobi                       | $P_n^{*(\alpha,\beta)}(z)$   | [`eval_sh_jacobi`]      | [`roots_sh_jacobi`]        |
//! | Associated Jacobi                    | $P_n^{(\alpha,\beta)}(x;c)$  | [`eval_assoc_jacobi`]   |                            |
//! | Generalized Gegenbauer               | $G_n^{(p,q)}(z)$             | [`eval_gengegenbauer`]  | [`roots_gengegenbauer`]    |
//! | Legendre                             | $P_n(z)$                     | [`eval_legendre`]       | [`roots_legendre`]         |
//! | Legendre-Lobatto                     | $(1 - x^2) P\'_{n-1}(x)$     |                         | [`roots_legendre_lobatto`] |
//! | Legendre-Radau                       | $(1 + x) P_{n-1}^{(0,1)}(x)$ |                         | [`roots_legendre_radau`]   |
//! | Shifted Legendre                     | $P_n^*(z)$                   | [`eval_sh_legendre`]    | [`roots_sh_legendre`]      |
//! | Radial Zernike                       | $R_n^m(\rho)$                | [`eval_zernike_radial`] |                            |
//! | Chebyshev (first kind)               | $T_n(z)$                     | [`eval_chebyshev_t`]    | [`roots_chebyshev_t`]      |
//! | Chebyshev (second kind)              | $U_n(z)$                     | [`eval_chebyshev_u`]    | [`roots_chebyshev_u`]      |
//! | Chebyshev (first kind) on $[-2, 2]$  | $C_n(z)$                     | [`eval_chebyshev_c`]    | [`roots_chebyshev_c`]      |
//! | Chebyshev (second kind) on $[-2, 2]$ | $S_n(z)$                     | [`eval_chebyshev_s`]    | [`roots_chebyshev_s`]      |
//! | Shifted Chebyshev (first kind)       | $T_n^*(z)$                   | [`eval_sh_chebyshev_t`] | [`roots_sh_chebyshev_t`]   |
//! | Shifted Chebyshev (second kind)      | $U_n^*(z)$                   | [`eval_sh_chebyshev_u`] | [`roots_sh_chebyshev_u`]   |
//! | Gegenbauer / Ultraspherical          | $C_n^{(\alpha)}(z)$          | [`eval_gegenbauer`]     | [`roots_gegenbauer`]       |
//! | Generalized Laguerre                 | $L_n^{(\alpha)}(z)$          | [`eval_genlaguerre`]    | [`roots_genlaguerre`]      |
//! | Laguerre                             | $L_n(z)$                     | [`eval_laguerre`]       | [`roots_laguerre`]         |
//! | Hermite (physicist's)                | $H_n(x)$                     | [`eval_hermite_h`]      | [`roots_hermite_h`]        |
//! | Hermite (probabilist's)              | $He_n(x)$                    | [`eval_hermite_he`]     | [`roots_hermite_he`]       |
//! | Hahn                                 | $Q_n(x;\alpha,\beta,N)$      | [`eval_hahn`]           |                            |
//!
//! Note that [`eval_sh_jacobi`] differs from `scipy.special.eval_sh_jacobi`, which is
//! [`eval_gengegenbauer`] here (scipy/scipy#18988).
//!
//! # Hypergeometric functions
//!
//! | $_pF_q$ | $q = 0$    | $q = 1$                     | $q = 2$    |
//! | ------- | ---------- | --------------------------- | ---------- |
//! | $p = 0$ | [`hyp0f0`] | [`hyp0f1`], confluent limit | [`hyp0f2`] |
//! | $p = 1$ | [`hyp1f0`] | [`hyp1f1`], confluent       | [`hyp1f2`] |
//! | $p = 2$ | [`hyp2f0`] | [`hyp2f1`], Gauss'          | [`hyp2f2`] |
//! | $p = 3$ |            |                             | [`hyp3f2`] |
//!
//! | Function          | Description                         | Notation                                               |
//! | ----------------- | ----------------------------------- | ------------------------------------------------------ |
//! | [`hyppfq`]        | Generalized hypergeometric function | $\hyp p q {a_1\enspace \cdots} {b_1\enspace \cdots} z$ |
//! | [`hyp!`]          | Shorthand for [`hyppfq`]            |                                                        |
//! | [`appell_f1`]     | Appell function                     | $F_1(a;b_1,b_2;c;x,y)$                                 |
//! | [`lauricella_fd`] | Lauricella function                 | $F_D(a;b_1,\ldots,b_n;c;x_1,\ldots,x_n)$               |
//!
//! ## Confluent hypergeometric functions
//!
//! | Equation     | Solutions                                  | Functions                                                                |
//! | ------------ | ------------------------------------------ | ------------------------------------------------------------------------ |
//! | Kummer's     | $M(a,b,z)$<br>$U(a,b,z)$                   | [`hyp1f1`]<br>[`hypu`]                                                   |
//! | Whittaker's  | $M_{\kappa,\mu}(z)$<br>$W_{\kappa,\mu}(z)$ | [`whittaker_m`]<br>[`whittaker_w`]                                       |
//! | Coulomb wave | $F_\ell(\eta,\rho)$<br>$G_\ell(\eta,\rho)$ | [`coulomb_f`], [`coulomb_f_prime`]<br>[`coulomb_g`], [`coulomb_g_prime`] |
//!
//! # Parabolic cylinder functions
//!
//! | Parabolic cylinder function | With derivative | Sequence of orders                                                                              |
//! | --------------------------- | --------------- | ----------------------------------------------------------------------------------------------- |
//! | $D_v(x)$                    | [`pbdv`]        | [`pbdv_seq`], values and derivatives by order<br>[`pbdn_seq`], integer orders, complex argument |
//! | $V_v(x)$                    | [`pbvv`]        | [`pbvv_seq`], values and derivatives by order                                                   |
//! | $W_a(x)$                    | [`pbwa`]        |                                                                                                 |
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
//! The angular and radial functions without `_nocv` take a precomputed characteristic value, and
//! the `_seq` functions return the characteristic values of consecutive degrees.
//!
//! | Spheroid | Angular, 1st kind                           | Radial, 1st kind                                | Radial, 2nd kind                                | Characteristic value                     |
//! | -------- | ------------------------------------------- | ----------------------------------------------- | ----------------------------------------------- | ---------------------------------------- |
//! | Prolate  | [`prolate_aswfa_nocv`]<br>[`prolate_aswfa`] | [`prolate_radial1_nocv`]<br>[`prolate_radial1`] | [`prolate_radial2_nocv`]<br>[`prolate_radial2`] | [`prolate_segv`]<br>[`prolate_segv_seq`] |
//! | Oblate   | [`oblate_aswfa_nocv`]<br>[`oblate_aswfa`]   | [`oblate_radial1_nocv`]<br>[`oblate_radial1`]   | [`oblate_radial2_nocv`]<br>[`oblate_radial2`]   | [`oblate_segv`]<br>[`oblate_segv_seq`]   |
//!
//! # Kelvin functions
//!
//! [`kelvin`] returns all four functions and their derivatives as complex numbers, and
//! [`kelvin_zeros`] the zeros of all of them.
//!
//! |           | Function | Derivative | Zeros         | Derivative zeros |
//! | --------- | -------- | ---------- | ------------- | ---------------- |
//! | $\ber(x)$ | [`ber`]  | [`berp`]   | [`ber_zeros`] | [`berp_zeros`]   |
//! | $\bei(x)$ | [`bei`]  | [`beip`]   | [`bei_zeros`] | [`beip_zeros`]   |
//! | $\ker(x)$ | [`ker`]  | [`kerp`]   | [`ker_zeros`] | [`kerp_zeros`]   |
//! | $\kei(x)$ | [`kei`]  | [`keip`]   | [`kei_zeros`] | [`keip_zeros`]   |
//!
//! # Combinatorics
//!
//! | Function      | Description                        | Notation                              |
//! | ------------- | ---------------------------------- | ------------------------------------- |
//! | [`comb`]      | $k$-combinations of $n$ things     | $_nC_k = {n \choose k}$               |
//! | [`comb_rep`]  | $k$-combinations with replacement  | $\big(\\!\\!{n \choose k}\\!\\!\big)$ |
//! | [`perm`]      | $k$-permutations of $n$ things     | $_nP_k = {n! \over (n-k)!}$           |
//! | [`stirling1`] | Stirling number of the first kind  | $s(n,k)$                              |
//! | [`stirling2`] | Stirling number of the second kind | $S(n,k)$                              |
//!
//! # Integer sequences
//!
//! | Function        | Description                | Notation         |
//! | --------------- | -------------------------- | ---------------- |
//! | [`partition`]   | Integer partition function | $p(n)$           |
//! | [`bell`]        | Bell number                | $B_n$            |
//! | [`catalan`]     | Catalan number             | $C_n$            |
//! | [`fibonacci`]   | Fibonacci number           | $F_n$            |
//! | [`lucas`]       | Lucas number               | $L_n$            |
//! | [`busy_beaver`] | Busy beaver function       | $\mathrm{BB}(n)$ |
//!
//! # Factorials
//!
//! | Function                   | Description                               | Notation         |
//! | -------------------------- | ----------------------------------------- | ---------------- |
//! | [`factorial`]              | Factorial                                 | $n!$             |
//! | [`factorial_checked`]      | [`factorial`] with overflow checking      |                  |
//! | [`multifactorial`]         | Multifactorial                            | $n!_{(k)}$       |
//! | [`multifactorial_checked`] | [`multifactorial`] with overflow checking |                  |
//! | [`superfactorial`]         | Superfactorial                            | $\mathrm{sf}(n)$ |
//! | [`hyperfactorial`]         | Hyperfactorial                            | $H(n)$           |
//!
//! # Exponential integrals
//!
//! | Function        | Description                             | Notation         |
//! | --------------- | --------------------------------------- | ---------------- |
//! | [`expn`]        | Generalized exponential integral        | $E_\nu(x)$       |
//! | [`expi`]        | Exponential integral                    | $Ei(x)$          |
//! | [`exp1`]        | Exponential integral                    | $E_1(x)$         |
//! | [`scaled_exp1`] | Scaled exponential integral             | $x e^x E_1(x)$   |
//! | [`scaled_expn`] | Scaled generalized exponential integral | $x e^x E_\nu(x)$ |
//!
//! # Logarithmic integral and Riemann R function
//!
//! | Function          | Description                     | Notation         |
//! | ----------------- | ------------------------------- | ---------------- |
//! | [`logint`]        | Logarithmic integral            | $\mathrm{li}(x)$ |
//! | [`offset_logint`] | Offset logarithmic integral     | $\mathrm{Li}(x)$ |
//! | [`riemann_r`]     | Riemann prime-counting function | $R(x)$           |
//!
//! # Fermi-Dirac and Bose-Einstein integrals
//!
//! | Function                   | Description                     | Notation |
//! | -------------------------- | ------------------------------- | -------- |
//! | [`fermi_dirac_integral`]   | Complete Fermi-Dirac integral   | $F_j(x)$ |
//! | [`bose_einstein_integral`] | Complete Bose-Einstein integral | $G_j(x)$ |
//!
//! # Bernoulli and Euler numbers and polynomials
//!
//! | Function           | Description          | Notation             |
//! | ------------------ | -------------------- | -------------------- |
//! | [`bernoulli`]      | Bernoulli numbers    | $B_0,\dotsc,B_{N-1}$ |
#![cfg_attr(
    feature = "num-rational",
    doc = "| [`bernoulli_exact`] | Exact Bernoulli number (`num-rational`) | $B_n$ |"
)]
//! | [`eval_bernoulli`] | Bernoulli polynomial | $B_n(x)$             |
//! | [`euler`]          | Euler numbers        | $E_0,\dotsc,E_{N-1}$ |
//! | [`euler_exact`]    | Exact Euler number   | $E_n$                |
//! | [`eval_euler`]     | Euler polynomial     | $E_n(x)$             |
//!
//! # Zeta functions
//!
//! | Function                 | Description                                   | Notation       |
//! | ------------------------ | --------------------------------------------- | -------------- |
//! | [`zeta`]                 | Hurwitz zeta function                         | $\zeta(z,q)$   |
//! | [`riemann_zeta`]         | Riemann zeta function                         | $\zeta(z)$     |
//! | [`zetac`]                | Riemann zeta function minus one, for real $x$ | $\zeta(x) - 1$ |
//! | [`riemann_siegel_theta`] | Riemann-Siegel theta function, for real $t$   | $\vartheta(t)$ |
//! | [`riemann_siegel_z`]     | Riemann-Siegel Z-function, for real $t$       | $Z(t)$         |
//! | [`dedekind_zeta`]        | Dedekind zeta function of a quadratic field   | $\zeta_K(s)$   |
//! | [`epstein_zeta`]         | Epstein zeta function of a quadratic form     | $Z_Q(s)$       |
//! | [`dirichlet_eta`]        | Dirichlet eta function, for real $s$          | $\eta(s)$      |
//! | [`dirichlet_beta`]       | Dirichlet beta function, for real $s$         | $\beta(s)$     |
//! | [`dirichlet_l`]          | Dirichlet $L$-function                        | $L(s,\chi)$    |
//! | [`lerch_phi`]            | Lerch transcendent, for real arguments        | $\Phi(z,s,a)$  |
//!
//! ## Harmonic numbers
//!
//! | Function                    | Description                 | Notation                        |
//! | --------------------------- | --------------------------- | ------------------------------- |
//! | [`gen_harmonic`]            | Generalized harmonic number | $H_{n,a} = \sum_{i=1}^n i^{-a}$ |
//! | [`normalized_gen_harmonic`] | Normalized partial sum      | $\sum_{i=j}^k i^{-a} / H_{n,a}$ |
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
//! | Function        | Description                                              | Notation             |
//! | --------------- | -------------------------------------------------------- | -------------------- |
//! | [`agm`]         | Arithmetic-geometric mean of two scalars                 |                      |
//! | [`binom`]       | Binomial coefficient, for real input                     | ${n \choose k}$      |
//! | [`binomln`]     | Logarithm of the absolute binomial coefficient           |                      |
//! | [`clausen`]     | Clausen function                                         | $\Cl_n(x)$           |
//! | [`diric`]       | Periodic sinc function, also called the Dirichlet kernel |                      |
//! | [`sici`]        | Sine and cosine integrals                                | $\Si(z)$, $\Ci(z)$   |
//! | [`shichi`]      | Hyperbolic sine and cosine integrals                     | $\Shi(z)$, $\Chi(z)$ |
//! | [`softmax`]     | Softmax function                                         |                      |
//! | [`log_softmax`] | Logarithm of the softmax function                        |                      |
//! | [`polylog`]     | Polylogarithm                                            | $\Li_s(z)$           |
//! | [`spence`]      | Spence's function, also known as the dilogarithm         |                      |
//! | [`softplus`]    | Softplus function                                        | $\ln(1 + e^x)$       |
//! | [`log1mexp`]    | Logarithm of one minus the exponential                   | $\ln(1 - e^x)$       |
//!
//! # Convenience functions
//!
//! | Function       | Description                                            | Notation                  |
//! | -------------- | ------------------------------------------------------ | ------------------------- |
//! | [`cbrt`]       | Cube root                                              | $\sqrt\[3\]{x}$           |
//! | [`exp10`]      | Base-10 exponential                                    | $10^x$                    |
//! | [`exp2`]       | Base-2 exponential                                     | $2^x$                     |
//! | [`radian`]     | Convert from degrees to radians                        |                           |
//! | [`cosdg`]      | Cosine of an angle in degrees                          |                           |
//! | [`sindg`]      | Sine of an angle in degrees                            |                           |
//! | [`tandg`]      | Tangent of an angle in degrees                         |                           |
//! | [`cotdg`]      | Cotangent of an angle in degrees                       |                           |
//! | [`cospi`]      | Cosine of $\pi$ times the argument                     | $\cos(\pi z)$             |
//! | [`sinpi`]      | Sine of $\pi$ times the argument                       | $\sin(\pi z)$             |
//! | [`log1p`]      | Logarithm of one plus the argument                     | $\ln(1+z)$                |
//! | [`log1pmx`]    | Logarithm of one plus the argument, minus the argument | $\ln(1+x) - x$            |
//! | [`expm1`]      | Exponential minus one                                  | $e^x - 1$                 |
//! | [`cosm1`]      | Cosine minus one                                       | $\cos(x) - 1$             |
//! | [`powm1`]      | Power minus one                                        | $x^y - 1$                 |
//! | [`round`]      | Round to nearest or even integer-valued float          |                           |
//! | [`xlogy`]      | Product with a logarithm, zero for $x = 0$             | $x \ln(y)$                |
//! | [`xlog1py`]    | Product with a shifted logarithm, zero for $x = 0$     | $x \ln(1+y)$              |
//! | [`logaddexp`]  | Logarithm of a sum of two exponentials                 | $\ln(e^x + e^y)$          |
//! | [`logaddexp2`] | Base-2 logarithm of a sum of two powers of 2           | $\log_2(2^x + 2^y)$       |
//! | [`logsumexp`]  | Logarithm of a sum of exponentials                     | $\ln \sum_i e^{x_i}$      |
//! | [`exprel`]     | Relative error exponential                             | $e^x - 1 \over x$         |
//! | [`sinc`]       | Normalized sinc function                               | $\sin(\pi x) \over \pi x$ |
//!

#![cfg_attr(docsrs, feature(doc_cfg))]
#![forbid(unsafe_code)]
#![warn(
    missing_debug_implementations,
    missing_docs,
    rust_2018_idioms,
    unreachable_pub
)]
#![warn(clippy::pedantic, clippy::absolute_paths)]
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

mod consts;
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
