//! Translated into pure Rust from `xsf/binom.h` (scipy/xsf@a985488).
//!
//! Original authors: Pauli Virtanen, Eric Moore

use crate::betaln;
use crate::consts::{EGAMMA, FRAC_PI_SQ_6, LN_PI};
use crate::utils::{is_neg_int, neg_one_pow, pow2};
use crate::xsf::cephes::{
    LGAM_STIRLING_MIN, ZETA, beta, gamma, gammasgn, lbeta, lbeta_stirling, lgam_ratio,
    lgam_ratio_integrate, lgam1p, poch, psi, rgamma,
};
use crate::xsf::trig::{cephes_cospi, cephes_sinpi, sinpi_sub, sinpi_sub_reduce};

use core::f64::consts::{LN_2, PI};

/// From this `n`, with `0 < k <= n / 1e10` and a finite `binom` (so `k < 30`), the first neglected
/// terms of the ratio expansion in `binom`, `-k^2 (k - 1)^2 / (12 n^3)` and `~k / (120 n^4)`
/// (DLMF 5.11.8), are below `1e-18`
const BINOM_ASYMP_MIN: f64 = 100.0;

/// Above this, the product in `binom` (measured: within ~5 ulp) may have rounded down from an
/// overflow
const BINOM_ASYMP_MAX: f64 = f64::MAX * (1.0 - 16.0 * f64::EPSILON);

/// `xsf_binom` multiplies fewer than this many factors for an integer `k`
pub(crate) const BINOM_PRODUCT_MAX: f64 = 20.0;

/// Binomial coefficient considered as a function of two real variables
///
/// Corresponds to [`scipy.special.binom`][binom], which is NaN for every negative integer $n$.
///
/// [binom]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.binom.html
///
/// # Definition
///
/// $$
/// {n \choose k} = \frac{\Gamma(n+1)}{\Gamma(k+1) \\, \Gamma(n-k+1)} =
/// \frac{1}{(n+1) \\, \B(k+1, n-k+1)}
/// $$
///
/// where $n, k \in \mathbb{R}$, which extends $n! / (k! \\, (n-k)!)$ for integers $0 \le k \le n$
/// [^DLMF] through $m! = \Gamma(m+1)$.
///
/// - For a negative integer $n$ and an integer $k \ge 0$, this is the polynomial $n (n - 1) \cdots
///   (n - k + 1) / k! = (-1)^k {k - n - 1 \choose k}$ [^DLMF].
/// - Returns `NaN` for a negative integer $n$ and any other $k$.
///
/// # See also
/// - [`binomln`]: logarithm of the absolute value of the binomial coefficient
/// - [`comb`](crate::comb): integer version "$n$ choose $k$"
/// - [`gamma`](crate::gamma): gamma function $\Gamma(x)$
/// - [`beta`](crate::beta): beta function $\B(a, b)$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/26.3.E1>,
///   <https://dlmf.nist.gov/5.4.E1> and <https://dlmf.nist.gov/1.2.E6>.
#[must_use]
#[inline]
pub fn binom(n: f64, k: f64) -> f64 {
    if n < 0.0 && n.fract() == 0.0 && k >= 0.0 && k.fract() == 0.0 {
        // Unlike in xsf, the polynomial (-1)^k binom(k - 1 - n, k) (DLMF 1.2.6). By symmetry, the
        // second argument is the smaller of k and -n - 1, since xsf_binom would subtract k from a
        // rounded k - 1 - n >= 2^53.
        return neg_one_pow(k) * xsf_binom(k - 1.0 - n, k.min(-n - 1.0));
    }
    xsf_binom(n, k)
}

/// Logarithm of the absolute value of [`binom`], $\ln\abs{n \choose k}$
///
/// # Definition
///
/// $$ \ln\abs{n \choose k} = \ln\abs{\frac{\Gamma(n+1)}{\Gamma(k+1) \\, \Gamma(n-k+1)}} $$
///
/// where $n, k \in \mathbb{R}$, with the polynomial value of ${n \choose k}$ for a negative integer
/// $n$ and an integer $k \ge 0$ [^DLMF].
///
/// - Returns `NaN` for a negative integer $n$ and any other $k$.
///
/// # See also
/// - [`binom`]: binomial coefficient ${n \choose k}$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/1.2.E6>.
#[must_use]
pub fn binomln(n: f64, k: f64) -> f64 {
    if !n.is_finite() || !k.is_finite() {
        return binom(n, k).abs().ln();
    }
    if k == 1.0 {
        return n.abs().ln();
    }
    if n <= -0.5 {
        if k >= 0.0 && k.fract() == 0.0 {
            // The polynomial reflection, with the two sides kept separate.
            let b = -n - 1.0;
            return binomln_beta(k + b, k, b);
        }
        if is_neg_int(n) {
            return f64::NAN;
        }
    }
    if is_neg_int(k) {
        return f64::NEG_INFINITY;
    }

    let h = n - k;
    let k_first = k <= h;
    let (a, b) = if k_first { (k, h) } else { (h, k) };
    // The small gamma ratio also applies across the reflection boundary.
    if a >= -0.5 || (n > -0.5 && b <= (1.0 + a) / 32.0) {
        return binomln_beta(n, a, b);
    }

    // Reflect Γ(1 + a). Reduce the sine before rounding n - k.
    if n > -0.5 {
        // Use k - n to avoid overflow in two_sum. A pole can leave an integer residual.
        let d = if k_first {
            k - k.round()
        } else {
            sinpi_sub_reduce(k, n).1
        };
        if d.fract() == 0.0 {
            return f64::NEG_INFINITY;
        }
        let log_sine_over_pi = if d.abs() < f64::MIN_POSITIVE {
            // sin(π * d) / π is d to working precision here.
            d.abs().ln()
        } else {
            cephes_sinpi(d).abs().ln() - LN_PI
        };
        return log_sine_over_pi + betaln(-a, 1.0 + n);
    }

    let s = if k_first {
        cephes_sinpi(k)
    } else {
        sinpi_sub(n, k)
    };
    if s == 0.0 {
        return f64::NEG_INFINITY;
    }

    // Reflect Γ(1 + n) as well.
    let sn = cephes_sinpi(n);
    if b < -0.5 {
        // Both denominator Gamma factors are reflected, leaving a beta function.
        let t = if k_first {
            sinpi_sub(n, k)
        } else {
            cephes_sinpi(k)
        }
        .abs();
        return s.abs().ln() + t.ln() - sn.abs().ln() - LN_PI + betaln(-a, -b);
    }

    if b == 0.0 {
        return 0.0;
    }
    if b.abs() <= f64::EPSILON * sn.abs() {
        // For a tiny step relative to the pole distance, combine terms before scaling by b.
        let x = 1.0 + n;
        return b * ((psi(x) + EGAMMA) - b * (crate::trigamma(x) + FRAC_PI_SQ_6) / 2.0);
    }

    let ratio = s / sn;
    let log_sine_ratio = if b.abs() <= 0.25 && (0.5..=1.5).contains(&ratio) {
        // sin(π * (n - b)) / sin(π * n) = cos(π * b) - cot(π * n) sin(π * b).
        let delta = -2.0 * cephes_sinpi(0.5 * b).powi(2) - cephes_cospi(n) / sn * cephes_sinpi(b);
        delta.ln_1p()
    } else {
        ratio.abs().ln()
    };
    let c = -n - 1.0;
    binomln_beta(b + c, b, c) + log_sine_ratio
}

// ln(Gamma(1 + n) / (Gamma(1 + a) Gamma(1 + b))), with a + b = n and a, b > -1.
fn binomln_beta(n: f64, a: f64, b: f64) -> f64 {
    let (a, b) = if a.abs() <= b.abs() { (a, b) } else { (b, a) };
    if a == 0.0 {
        return 0.0;
    }
    if n.abs().max(b.abs()) <= 0.25 {
        // Factor a*b out of the Taylor series of lgam1p(n) - lgam1p(a) - lgam1p(b).
        // The tail sum_{j > 32} (j - 1) r^(j - 2) ζ(j) is below 1e-17 at r = 1/4.
        let (mut d, mut pa, mut pb) = (2.0, -a, -b);
        let mut sum = 0.0;
        for (i, &zeta) in ZETA[..31].iter().enumerate() {
            // For j = i + 2, d = ((-n)^j - (-a)^j - (-b)^j) / (a * b).
            sum += zeta * d / (i + 2) as f64;
            d = -n * d + pa + pb;
            pa *= -a;
            pb *= -b;
        }
        return a * (b * sum);
    }
    if a.abs() <= 0.5 && n >= -0.75 {
        let x = 1.0 + b;
        if a.abs() <= f64::EPSILON / 4.0 {
            // Combine the linear terms before multiplying by a, which can be subnormal.
            return a * (psi(x) + EGAMMA);
        }
        let y = x + a;
        let ratio = if y == x {
            a * psi(x)
        } else if a.abs() <= x.min(y) / 32.0 {
            // Four-point Gauss-Legendre on [x, y] avoids differencing the Lanczos sums.
            lgam_ratio_integrate(x, a)
        } else {
            lgam_ratio(x, a)
        };
        return ratio - lgam1p(a);
    }
    if b >= f64::MAX / f64::from(f64::MAX_EXP) && a >= LGAM_STIRLING_MIN {
        // Combine the large Stirling terms before the individual log gammas can overflow.
        return -lbeta_stirling(1.0 + b, 1.0 + a) - (0.5 * a + 0.5 * b).ln() - LN_2;
    }
    -betaln(1.0 + a, 1.0 + b) - (1.0 + n).ln()
}

/// Largest `n` for `binom_factorials`, where `binom(n, k)` is still finite.
const BINOM_FACTORIAL_MAX: usize = f64::MAX_EXP as usize;
/// Fraction bits of the `SCALED_FACTORIALS` mantissas.
const FACTORIAL_SHIFT: u8 = (i64::BITS - 2) as u8;
/// `n!` as `(m, e)` with `m` in `[2^62, 2^63)` and `n! ~ m 2^(e - FACTORIAL_SHIFT)`, truncated.
static SCALED_FACTORIALS: [(u64, i32); BINOM_FACTORIAL_MAX + 1] = {
    const SHIFT: u8 = (u128::BITS - 1 - BINOM_FACTORIAL_MAX.ilog2()) as u8;
    let mut table = [(1 << FACTORIAL_SHIFT, 0); BINOM_FACTORIAL_MAX + 1];
    let (mut mantissa, mut exponent) = (1_u128 << SHIFT, 0);
    let mut n = 2;
    while n <= BINOM_FACTORIAL_MAX {
        mantissa *= n as u128;
        let shift = mantissa.ilog2() as u8 - SHIFT;
        mantissa >>= shift;
        exponent += shift as i32;
        table[n] = ((mantissa >> (SHIFT - FACTORIAL_SHIFT)) as u64, exponent);
        n += 1;
    }
    table
};

/// `n!` for `n <= 170`, with an error below 0.51 ulp
#[inline]
pub(crate) fn small_factorial(n: usize) -> f64 {
    let (m, e) = SCALED_FACTORIALS[n];
    m as f64 * pow2(e - i32::from(FACTORIAL_SHIFT))
}

/// Approximates `binom(n, k)` for integers `0 <= k <= n <= BINOM_FACTORIAL_MAX`
fn binom_factorials(n: usize, k: usize) -> f64 {
    let (a, ea) = SCALED_FACTORIALS[n];
    let (b, eb) = SCALED_FACTORIALS[k];
    let (c, ec) = SCALED_FACTORIALS[n - k];
    let den = (u128::from(b) * u128::from(c)) >> FACTORIAL_SHIFT;
    let q = (u128::from(a) << FACTORIAL_SHIFT) / den;
    // q < 2^63, and on baseline x86-64 i64 converts to f64 faster than u64.
    q as i64 as f64 * pow2(ea - eb - ec - i32::from(FACTORIAL_SHIFT))
}

/// `binom` without the polynomial of a negative integer `n`, where it is NaN like in xsf, for the
/// ported callers whose fallbacks rely on that NaN
#[must_use]
#[inline]
pub(crate) fn xsf_binom(n: f64, k: f64) -> f64 {
    let mut kx;
    let mut nx;
    let mut num;
    let mut den;

    if n < 0.0 {
        nx = n.floor();
        if n == nx {
            // Undefined
            return f64::NAN;
        }
    }

    kx = k.floor();
    if k == kx && (n.abs() > 1e-8 || n == 0.0) {
        /* Integer case: use multiplication formula for less rounding
         * error for cases where the result is an integer.
         *
         * This cannot be used for small nonzero n due to loss of
         * precision. */
        nx = n.floor();
        if nx == n && kx > nx / 2.0 && nx > 0.0 {
            // Reduce kx by symmetry
            kx = nx - kx;
        }
        if kx < 0.0 && kx.is_finite() {
            // Unlike in xsf, 1 / Γ(1 + kx) = 0 is not lost to the rounding of 1 + k or 1 + n - k
            // for |k| >= 2^53
            return 0.0;
        }

        if (0.0..BINOM_PRODUCT_MAX).contains(&kx) {
            num = 1.0;
            den = 1.0;
            for i in 1..=kx as i32 {
                num *= f64::from(i) + n - kx;
                den *= f64::from(i);
                if num.abs() > 1e50 {
                    num /= den;
                    den = 1.0;
                }
            }
            // Unlike in xsf, a product that overflows for a finite n falls through to the
            // general case, as binom(n, k) itself may not overflow
            if num.is_finite() || n.is_infinite() {
                return num / den;
            }
        } else if nx == n && n <= BINOM_FACTORIAL_MAX as f64 && (0.0..=n).contains(&kx) {
            // Unlike in xsf, use scaled factorials for larger integer coefficients.
            return binom_factorials(n as usize, kx as usize);
        }
    }

    // general case
    if n >= 1e10 * k && k > 0.0 {
        // Unlike in xsf, `n^k / Gamma(1 + k)` times the ratio `Gamma(1 + n) / Gamma(1 + n - k) /
        // n^k` if that is normal, as `exp` below amplifies the rounding error of `ln(binom)` up
        // to ~709 times.
        //
        // `n^k` is split if it overflows, as the result may not, and `rgamma(k) / k` (measured) is
        // more accurate than `Gamma(1 + k)` or `k Gamma(k)`.
        if n >= BINOM_ASYMP_MIN {
            // ln of the ratio by DLMF 5.11.13 (z = n, a = 1, b = 1 - k), to O(k^3 / n^2)
            let corr = k / n * (1.0 - k) * (0.5 + (2.0 * k - 1.0) / (12.0 * n));
            let g = rgamma(k) / k;
            let p = n.powf(k);
            let r = if p.is_finite() {
                p * g
            } else {
                let p = n.powf(0.5 * k);
                p * g * p
            } * corr.exp();
            if r.is_normal() && r < BINOM_ASYMP_MAX {
                return r;
            }
        }
        // avoid under/overflows intermediate results
        return (-lbeta(1.0 + n - k, 1.0 + k) - (n + 1.0).ln()).exp();
    }
    if k > 1e8 * n.abs() {
        // avoid loss of precision (DLMF 5.11.13)
        num = gamma(1.0 + n) / k.abs() * (1.0 + n * (n + 1.0) / (2.0 * k)); // + ...
        // split k^n, which can overflow when the result doesn't
        den = k.abs().powf(n / 2.0);
        num = num / (PI * den) / den;
        // (xsf's unreachable `k <= 0` branch is omitted)
        kx = k.floor();
        let dk = k - kx;
        let sgn = neg_one_pow(kx);
        return num * cephes_sinpi(dk - n) * sgn;
    }
    if k.is_finite() && k.abs() > 2e4 && n.abs() < 170.0 {
        // Unlike in xsf (scipy/xsf#352), the reflection formula is used for large |k|
        return binom_reflection(n, k);
    }
    let a = 1.0 + n - k;
    if a < 0.0 && n.fract() != 0.0 {
        // Unlike in xsf (scipy/xsf#352), Γ(1 + n) and Γ(1 + n - k) are reflected, without
        // the rounding error of `a`, which Γ(a) amplifies ~|a| times, and more near its poles
        // (`a` is exact for integer n):
        //
        // binom(n, k) = sin(pi (n - k)) / (sin(pi n) (k - n) B(1 + k, -n))
        let t = sinpi_sub(n, k) / cephes_sinpi(n) / (k - n);
        let b = beta(1.0 + k, -n);
        return if b.is_normal() {
            t / b
        } else {
            // B(1 + k, -n) under- or overflows
            let sgn = t.signum() * gammasgn(1.0 + k) * gammasgn(-n);
            sgn * (t.abs().ln() - lbeta(1.0 + k, -n)).exp()
        };
    }
    let b = beta(a, 1.0 + k);
    if b.abs() < f64::MIN_POSITIVE && k >= 2.0 && n - k >= 2.0 {
        // Unlike in xsf, B(a, 1 + k) is split if it underflows
        if let Some(r) = binom_split(n, k, a) {
            return r;
        }
    }
    1.0 / (n + 1.0) / b
}

/// `binom(n, k)` by `B(v, 1 + s) = B(v, y) B(v + y, j) / B(y, j)`, splitting `s = min(k, n - k)`
/// (`>= 2`) with `j = floor(s / 2) >= 1` and `y = 1 + (s - j)`
#[cold]
fn binom_split(n: f64, k: f64, a: f64) -> Option<f64> {
    let d = n - k;
    let (s, v) = if k <= d { (k, a) } else { (d, 1.0 + k) };
    let j = (0.5 * s).floor();
    let y = 1.0 + (s - j);
    let (b0, b1, b2) = (beta(y, j), beta(v, y), beta(n - j + 2.0, j));
    let r = b0 / (n + 1.0) / b1 / b2;
    (b0.is_normal() && b1.is_normal() && b2.is_normal() && r.is_finite()).then_some(r)
}

/// `Gamma(1 + n) sin(pi (n - k + 1)) / (pi poch(k - n, n + 1))`, the reflection formula of
/// `binom(n, k)`, for `|k| > 2e4` and `|n| < 170`, so that the `poch` base exceeds 1e4
fn binom_reflection(n: f64, k: f64) -> f64 {
    let (a, s) = if k > 0.0 {
        let (kx, nx) = (k.round(), n.round());
        // sin(π (n - k + 1)) = (-1)^(kx - nx) sin(π ((k - kx) - (n - nx)))
        let sgn = neg_one_pow(kx - nx);
        (k - n, cephes_sinpi((k - kx) - (n - nx)) * sgn)
    } else {
        // the reflection of Γ(1 + k) instead of Γ(1 + n - k)
        (-k, cephes_sinpi(-k))
    };
    if s == 0.0 {
        return 0.0;
    }
    // poch(a, n + 1) = poch(a, n) (a + n), because the rounding error of n + 1 would be
    // amplified by ~ln(a)
    let p = poch(a, n);
    let q = p * (a + n);
    if p.is_normal() && q.is_normal() {
        return gamma(1.0 + n) / q * (s / PI);
    }
    // poch(a, n) is split in two if it over- or underflows
    let m = 0.5 * n;
    gamma(1.0 + n) / poch(a, m) * (s / PI) / (poch(a + m, m) * (a + n))
}
