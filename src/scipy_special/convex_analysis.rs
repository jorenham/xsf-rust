//! Translated into pure Rust from `xsf/convex_analysis.h` (scipy/xsf@abb6966). Original author:
//! argriffing.

use core::hint::select_unpredictable;

/// Entropy function
///
/// Corresponds to [`scipy.special.entr`][entr].
///
/// [entr]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.entr.html
///
/// # Definition
///
/// $$
/// \mathrm{entr}(x_i) = \begin{cases}
///     -x_i \ln(x_i) \& x_i > 0 \\\\
///     0             \& x_i = 0 \\\\
///     -\infty       \& \text{otherwise}
/// \end{cases}
/// $$
///
/// # Notes
///
/// This function is concave.
///
/// The origin of this function is in convex programming [^1]. Given a discrete probability
/// distribution $p_1,\dotsc,p_n$, the definition of entropy in the context of
/// *information theory* is
///
/// $$
/// H\[ \\{ p_i \\} \] = \sum\_{i} \mathrm{entr}(p_i).
/// $$
///
/// [^1]: S. Boyd and L. Vandenberghe. *Convex optimization*. Cambridge University Press, 2004.
///       <https://doi.org/10.1017/CBO9780511804441>
///
/// # See also
/// - [`rel_entr`]: relative entropy, $x \ln(x / y)$
/// - [`kl_div`]: Kullback-Leibler divergence, $x \ln(x / y) - x + y$
#[must_use]
#[inline]
pub fn entr(x_i: f64) -> f64 {
    if x_i.is_nan() {
        x_i
    } else if x_i > 0.0 {
        -x_i * x_i.ln()
    } else if x_i == 0.0 {
        0.0
    } else {
        f64::NEG_INFINITY
    }
}

/// Relative entropy function
///
/// Corresponds to [`scipy.special.rel_entr`][rel_entr].
///
/// [rel_entr]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.rel_entr.html
///
/// # Definition
///
/// $$
/// \mathrm{rel\\_entr}(x_i,\\, y_i) = \begin{cases}
///     x_i \ln(x_i / y_i) \& x_i > 0 \wedge y_i > 0 \\\\
///     0                  \& x_i = 0 \wedge y_i \ge 0 \\\\
///     \infty             \& \text{otherwise}
/// \end{cases}
/// $$
///
/// # Notes
///
/// This function is jointly convex in $x$ and $y$.
///
/// The origin of this function is in convex programming [^1]. Given two discrete probability
/// distributions $p_1,\dotsc,p_n$ and $q_1,\dotsc,q_n$, the definition of relative entropy in the
/// context of *information theory* is [^2]
///
/// $$
/// H\left[ \\{ p_i \\} \\, \rvert \\, \\{ q_i \\} \right]
///     = \sum_i \mathrm{rel\\_entr}(p_i,\\, q_i).
/// $$
///
/// [^1]: S. Boyd and L. Vandenberghe. *Convex optimization*. Cambridge University Press, 2004.
///       <https://doi.org/10.1017/CBO9780511804441>
/// [^2]: Kullback-Leibler divergence, <https://wikipedia.org/wiki/KL-divergence>
///
/// # See also
/// - [`entr`]: entropy, $-x \ln x$
/// - [`kl_div`]: Kullback-Leibler divergence, $x \ln(x / y) - x + y$
#[must_use]
#[inline]
pub fn rel_entr(x_i: f64, y_i: f64) -> f64 {
    if x_i.is_nan() || y_i.is_nan() {
        f64::NAN
    } else if x_i <= 0.0 || y_i <= 0.0 {
        if x_i == 0.0 && 0.0 <= y_i {
            0.0
        } else {
            f64::INFINITY
        }
    } else {
        let ratio = x_i / y_i;
        if 0.5 < ratio && ratio < 2.0 {
            // When x_i and y_i are close, this is more accurate
            x_i * ((x_i - y_i) / y_i).ln_1p()
        } else if f64::MIN_POSITIVE < ratio && ratio < f64::INFINITY {
            // There are no underflow or overflow issues
            x_i * ratio.ln()
        } else {
            // x_i and y_i are so far apart that taking x_i / y_i results in either an underflow,
            // overflow, or subnormal number -- do the logarithm first
            x_i * (x_i.ln() - y_i.ln())
        }
    }
}

/// Kullback-Leibler divergence function
///
/// Corresponds to [`scipy.special.kl_div`][kl_div].
///
/// [kl_div]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.kl_div.html
///
/// # Definition
///
/// $$
/// \mathrm{kl\\_div}(x_i,\\, y_i) = \begin{cases}
///     x_i \ln(x_i / y_i) - x_i + y_i  \& x_i > 0 \wedge y_i > 0 \\\\
///     y_i                             \& x_i = 0 \wedge y_i \ge 0 \\\\
///     \infty                          \& \text{otherwise}
/// \end{cases}
/// $$
///
/// # Notes
///
/// This function is non-negative and is jointly convex in $x$ and $y$.
///
/// The origin of this function is in convex programming [^1]. This is why the function contains
/// the extra $-x_i + y_i$ terms over what might be expected from the Kullback-Leibler divergence.
/// For a version of the function without the extra terms, see [`rel_entr`].
///
/// [^1]: S. Boyd and L. Vandenberghe. *Convex optimization*. Cambridge University Press, 2004.
///       <https://doi.org/10.1017/CBO9780511804441>
///
/// # See also
/// - [`entr`]: entropy, $-x \ln x$
/// - [`rel_entr`]: relative entropy, $x \ln(x / y)$
#[must_use]
#[inline]
pub fn kl_div(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        f64::NAN
    } else if 0.0 < x && 0.0 < y {
        // With x = y (1 + e), this is y ((1 + e) ln(1 + e) - e), which avoids cancellation near
        // x = y
        let e = (x - y) / y;
        if e == 0.0 {
            return 0.0;
        }
        if (-0.5..1.0).contains(&e) {
            return y * (crate::log1pmx(e) + e * e.ln_1p());
        }
        let ratio = x / y;
        if f64::MIN_POSITIVE < ratio && ratio < f64::INFINITY {
            x * ratio.ln() - x + y
        } else {
            // x / y under- or overflows, so take the logarithms first (as in rel_entr)
            x * (x.ln() - y.ln()) - x + y
        }
    } else if x == 0.0 && 0.0 <= y {
        y
    } else {
        f64::INFINITY
    }
}

/// Huber loss function $L_\delta(r)$
///
/// Corresponds to [`scipy.special.huber`][huber].
///
/// [huber]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.huber.html
///
/// # Definition
///
/// $$
/// L_\delta(r) = \begin{cases}
///     \infty                                          & \delta < 0  \\\\
///     \frac{1}{2} r^2                                 & \|r\| \le \delta \\\\
///     \delta \left(\|r\| - \frac{1}{2} \delta \right) & \text{otherwise}
/// \end{cases}
/// $$
///
/// # Notes
///
/// `huber` is useful as a loss function in robust statistics or machine learning to reduce the
/// influence of outliers as compared to the common squared error loss, residuals with a magnitude
/// higher than $\delta$ are not squared [^1].
///
/// Typically, $r$ represents residuals, the difference between a model prediction and data.
/// Then, for $\|r\| \leq \delta$, `huber` resembles the squared error and for $\|r\| > \delta$ the
/// absolute error. This way, the Huber loss often achieves a fast convergence in model fitting for
/// small residuals like the squared error loss function and still reduces the influence of
/// outliers ($\|r\| > \delta$) like the absolute error loss. As $\delta$ is the cutoff between
/// squared and absolute error regimes, it has to be tuned carefully for each problem. `huber` is
/// also convex, making it suitable for gradient based optimization.
///
/// [^1]: Peter Huber, "Robust Estimation of a Location Parameter".
///       1964. Annals of Statistics. 53 (1): 73 - 101
///
/// # See also
/// - [`pseudo_huber`]: pseudo-Huber loss function, $\widetilde{L}\_\delta(r)$
#[must_use]
#[inline]
pub fn huber(delta: f64, r: f64) -> f64 {
    // Unlike in xsf, `NaN` takes precedence over the infinity for δ < 0.
    if r.is_nan() {
        f64::NAN
    } else if delta < 0.0 {
        f64::INFINITY
    } else {
        let r_abs = r.abs();
        // Unlike in xsf, avoid a hard-to-predict branch for mixed residuals.
        select_unpredictable(r_abs <= delta, 0.5 * r * r, delta * (r_abs - 0.5 * delta))
    }
}

/// Pseudo-Huber loss function $\widetilde{L}\_\delta(r)$
///
/// Corresponds to [`scipy.special.pseudo_huber`][phuber].
///
/// [phuber]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.pseudo_huber.html
///
/// # Definition
///
/// $$
/// \widetilde{L}_\delta(r) =
///     \delta^2 \left( \sqrt{ 1 + \left( \frac{r}{\delta} \right)^2 } - 1 \right)
/// $$
///
/// for $\delta > 0$.
///
/// - Returns $0$ if $\delta = 0$, and $\infty$ if $\delta < 0$.
///
/// # Notes
///
/// Like [`huber`], `pseudo_huber` often serves as a robust loss function in statistics or machine
/// learning to reduce the influence of outliers. Unlike [`huber`], `pseudo_huber` is smooth.
///
/// Typically, $r$ represents residuals, the difference between a model prediction and data.
/// Then, for $\|r\| \leq \delta$, `pseudo_huber` resembles the squared error and for
/// $\|r\| > \delta$ the absolute error. This way, the Pseudo-Huber loss often achieves a fast
/// convergence in model fitting for small residuals like the squared error loss function and still
/// reduces the influence of outliers ($\|r\| > \delta$) like the absolute error loss. As $\delta$
/// is the cutoff between squared and absolute error regimes, it has to be tuned carefully for each
/// problem. `pseudo_huber` is also convex, making it suitable for gradient based optimization
/// [^1] [^2].
///
/// [^1]: Hartley, Zisserman, "Multiple View Geometry in Computer Vision".
///       2003. Cambridge University Press. p. 619
/// [^2]: Charbonnier et al. "Deterministic edge-preserving regularization in computed imaging".
///       1997. IEEE Trans. Image Processing. 6 (2): 298 - 311
///
/// # See also
/// - [`huber`]: Huber loss function, $L_\delta(r)$
#[must_use]
#[inline]
pub fn pseudo_huber(delta: f64, r: f64) -> f64 {
    // Unlike in xsf, `NaN` takes precedence over the infinity for δ < 0, and over the zeros.
    if delta.is_nan() || r.is_nan() {
        f64::NAN
    } else if delta < 0.0 {
        f64::INFINITY
    } else if delta == 0.0 || r == 0.0 {
        0.0
    } else {
        // delta^2 (sqrt(1 + v^2) - 1) = r^2 / (sqrt(1 + v^2) + 1) with v = r / delta,
        // scaled by the larger of |r| and delta to avoid over- and underflow
        let r = r.abs();
        if r <= delta {
            let v = r / delta;
            r * (r / ((1.0 + v * v).sqrt() + 1.0))
        } else {
            let w = delta / r;
            r * (delta / ((1.0 + w * w).sqrt() + w))
        }
    }
}
