use crate::utils::neg_if_odd;
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::sinpi_sub;
use crate::{gamma, hyp1f2, hyppfq};

/// Lommel function $s_{\mu,\nu}(x)$ for real orders and nonnegative argument
///
/// # Definition
///
/// A particular solution of $x^2 y'' + x y' + (x^2 - \nu^2)y = x^{\mu+1}$, given by
/// (DLMF 11.9.3)
///
/// $$ s_{\mu,\nu}(x) = \frac{x^{\mu+1}}{4ab}
/// {}_1F_2(1; a+1, b+1; -x^2/4), $$
///
/// where $a = (\mu - \nu + 1)/2$ and $b = (\mu + \nu + 1)/2$.
///
/// - At $x = 0$ the right limit is used if finite, otherwise the result is NaN.
/// - The result is NaN if $\mu - \nu$ or $\mu + \nu$ is a negative odd integer.
/// - The result is NaN if $x < 0$, any argument is nonfinite or evaluation fails.
///
/// # See also
/// - [`lommel_s2`]: Lommel function $S_{\mu,\nu}(x)$
/// - [`hyp1f2`]: Generalized hypergeometric function
#[must_use]
pub fn lommel_s1(mu: f64, nu: f64, x: f64) -> f64 {
    lommel_s(mu, nu.abs(), x, false)
}

/// Lommel function $S_{\mu,\nu}(x)$ for real orders and nonnegative argument
///
/// # Definition
///
/// A particular solution of the same inhomogeneous Bessel equation as [`lommel_s1`]
/// (DLMF 11.9.5)
///
/// $$ S_{\mu,\nu}(x) = s_{\mu,\nu}(x) + 2^{\mu-1} \Gamma(a) \Gamma(b)
/// \left(\sin(\pi t) J_\nu(x) - \cos(\pi t) Y_\nu(x)\right), $$
///
/// where $t = (\mu - \nu)/2$, $a = t + 1/2$ and $b = a + \nu$.
///
/// - At negative odd integer $\mu \pm \nu$ the limiting value is used.
/// - At $x = 0$ the right limit is used if finite, otherwise the result is NaN.
/// - The result is NaN if $x < 0$, any argument is nonfinite or evaluation fails.
///
/// # See also
/// - [`lommel_s1`]: Lommel function $s_{\mu,\nu}(x)$
/// - [`bessel_j`](crate::bessel_j): Bessel function of the first kind
/// - [`bessel_y`](crate::bessel_y): Bessel function of the second kind
#[must_use]
pub fn lommel_s2(mu: f64, nu: f64, x: f64) -> f64 {
    lommel_s(mu, nu.abs(), x, true)
}

/// Both solutions are even in ν (DLMF 11.9.3, 11.9.5).
fn lommel_s(mu: f64, nu: f64, x: f64, second: bool) -> f64 {
    if x < 0.0 || ![mu, nu, x].into_iter().all(f64::is_finite) {
        return f64::NAN;
    }
    let a = (Dd::from(mu) - nu + 1.0) * 0.5;
    let b = (Dd::from(mu) + nu + 1.0) * 0.5;
    let x = x.abs();
    if !second && [a, b].into_iter().any(|v| v.hi <= 0.0 && v.is_integer()) {
        return f64::NAN;
    }
    // DLMF 11.9.3 and 11.9.9. Only termination at a gives S a finite limit at zero.
    if x == 0.0 {
        if !second && mu == -1.0 {
            return -1.0 / nu / nu;
        }
        if !second {
            return if mu > -1.0 { 0.0 } else { f64::NAN };
        }
        if a.hi <= 0.0 || !a.is_integer() {
            return f64::NAN;
        }
        if nu > 0.0 {
            return 0.0;
        }
    }
    let stop = [a, b].into_iter().find(|v| v.hi > 0.0 && v.is_integer());
    if let (true, Some(v)) = (second && x <= mu.abs() + nu, stop) {
        let mut c = 1.0;
        let mut sum = 1.0;
        for k in 1..v.hi as usize {
            let j = k as f64;
            c *= -4.0 * (a - j).hi * (b - j).hi;
            if !c.is_finite() {
                return f64::NAN;
            }
            sum = sum * x * x + c;
        }
        return sum * x.powf(mu - (2.0 * v.hi - 1.0));
    }
    let large = lommel_asymptotic(mu, nu, x);
    if let (true, Some(y)) = (second, large) {
        return y;
    }
    // Near a pole, rounding a parameter can cost half the significand or more.
    // Peel off the terms of 11.9.3 through the last small denominator in double-double.
    let near = [a, b].into_iter().any(|v| {
        let n = v.hi.round();
        n <= 0.0 && (v.hi - n).abs() <= f64::EPSILON.sqrt() * (1.0 - n)
    });
    if !second && near {
        let k = (-a.hi).round();
        // Bound the work for arbitrarily large orders, independently of convergence.
        if k > 1024.0 {
            return f64::NAN;
        }
        let z = -0.25 * x * x;
        let tail = hyp1f2(1.0, (a + k + 1.0).hi, (b + k + 1.0).hi, z);
        let y = (1..=k as i32).rev().fold(tail, |y, i| {
            let j = f64::from(i);
            1.0 + z * y / ((a + j).hi * (b + j).hi)
        });
        return x.powf(mu + 1.0) / (4.0 * a.hi * b.hi) * y;
    }
    if !near {
        let correction = || {
            // cos(πt) = sin(πa). A tiny coefficient can multiply a large Y at small x.
            let j = sinpi_sub(mu / 2.0, nu / 2.0) * crate::bessel_j(nu, x);
            let y = sinpi_sub(a.hi, -a.lo) * crate::bessel_y(nu, x);
            2.0_f64.powf(mu - 1.0) * gamma(a.hi) * gamma(b.hi) * (j - y)
        };
        if let Some(y) = large {
            return y - correction();
        }
        let (a, b) = (a.hi, b.hi);
        let s = x.powf(mu + 1.0) / (4.0 * a * b) * hyp1f2(1.0, a + 1.0, b + 1.0, -0.25 * x * x);
        if !second {
            return s;
        }
        let y = s + correction();
        if y.abs() >= s.abs() / 4.0 {
            return y;
        }
    }
    // Borel sum of 11.9.9 when the connection formula loses more than two bits or is singular.
    x.powf(mu - 1.0)
        * hyppfq([1.0, (1.0 - a).hi, (1.0 - b).hi], [], -4.0 / x / x).unwrap_or(f64::NAN)
}

/// DLMF 11.9.9. After 2k + 1 > μ + ν the remainder is bounded by the first
/// omitted term on the positive axis. Stop at the least term if this is insufficient.
fn lommel_asymptotic(mu: f64, nu: f64, x: f64) -> Option<f64> {
    if x <= mu.abs() + nu {
        return None;
    }
    let mut term = 1.0_f64;
    let mut sum = term;
    for k in 0..f64::MANTISSA_DIGITS * 2 {
        let j = f64::from(2 * k + 1);
        let ratio = ((j - mu + nu) / x) * ((mu + nu - j) / x);
        term *= ratio;
        if term == 0.0 || (j > mu + nu && term.abs() <= f64::EPSILON * sum.abs()) {
            return Some(x.powf(mu - 1.0) * sum);
        }
        if j > mu + nu && ratio.abs() >= 1.0 {
            break;
        }
        sum += term;
    }
    None
}

/// Lommel function of two variables $U_n(w, z)$ for integer order and real arguments
///
/// # Definition
///
/// $$ U_n(w, z) = \sum_{m=0}^\infty (-1)^m \left(\frac{w}{z}\right)^{n+2m} J_{n+2m}(z), $$
///
/// where $n$ is the integer order and $J$ is the Bessel function of the first kind [^BW].
///
/// - At $z = 0$ the limit is used.
/// - At $w = 0$, $U_0(0, z) = J_0(z)$ and $U_n(0, z) = 0$ for $n > 0$.
/// - Returns `Some(NaN)` if $w = 0$ and $n < 0$, or if an argument is not finite.
/// - Returns `None` if the evaluation fails numerically.
///
/// [^BW]: M. Born and E. Wolf, *Principles of Optics*, section 8.8.
///
/// # See also
/// - [`lommel_v`]: Lommel function $V_n(w, z)$
/// - [`bessel_j`](crate::bessel_j): Bessel function of the first kind $J_\nu(z)$
#[must_use]
pub fn lommel_u(n: i32, w: f64, z: f64) -> Option<f64> {
    lommel(n, w, z.abs(), false)
}

/// Lommel function of two variables $V_n(w, z)$ for integer order and real arguments
///
/// # Definition
///
/// $$ V_n(w, z) = \sum_{m=0}^\infty (-1)^m \left(\frac{z}{w}\right)^{n+2m} J_{n+2m}(z), $$
///
/// where $n$ is the integer order and $J$ is the Bessel function of the first kind [^BW].
///
/// - Watson's $V_n$ is $(-1)^n$ times this.
/// - At $z = 0$ the limit is used.
/// - Returns `Some(NaN)` if $w = 0$ or an argument is not finite.
/// - Returns `None` if the evaluation fails numerically.
///
/// [^BW]: M. Born and E. Wolf, *Principles of Optics*, section 8.8.
///
/// # See also
/// - [`lommel_u`]: Lommel function $U_n(w, z)$
/// - [`bessel_j`](crate::bessel_j): Bessel function of the first kind $J_\nu(z)$
#[must_use]
pub fn lommel_v(n: i32, w: f64, z: f64) -> Option<f64> {
    lommel(n, w, z.abs(), true)
}

/// $U_n(w, z)$, or $V_n(w, z)$ if `v`, for $z \ge 0$.
fn lommel(n: i32, w: f64, z: f64, v: bool) -> Option<f64> {
    let x = z.max(f64::from(n).abs());
    // Beyond x, d(x)/d(x+i) <= x/(x+i). After m steps the product is at most exp(-m^2/(2(x+m))).
    // Solve for eps, allowing two more orders for reflection.
    let l = -f64::EPSILON.ln();
    let top = (x + l + (l * (l + 2.0 * x)).sqrt()).ceil() + 2.0;
    if !w.is_finite() || !z.is_finite() || (w == 0.0 && (v || n < 0)) {
        return Some(f64::NAN);
    }
    // Both k and k - n must fit in the signed order index.
    if top + x > f64::from(i32::MAX) {
        return None;
    }
    let b = z * (z / w);
    let (a, b) = if v { (b, w) } else { (w, b) };
    // DLMF 10.6.1: scale J_k by successive factors d(k)/z, the larger characteristic root beyond
    // the turning point. This also absorbs the singular powers at z = 0.
    let d = |k: i32| {
        let x = f64::from(k).max(z);
        x + ((x - z) * (x + z)).sqrt()
    };
    // DLMF 10.12.1 at t = i w/z splits into the two series at orders n and 2-n. For n < 0 the head
    // weights grow by |b|/d(k) and can peak well before -n. Reflect when the complementary tail
    // already decreases at 2-n.
    let reflect = a.abs() > d(n) || (n < 0 && b.abs() <= d(2 - n));
    let (n, a, b) = if reflect { (2 - n, b, a) } else { (n, a, b) };
    // Miller recurrence with Horner sums for positive and negative orders (DLMF 10.4.1).
    let (mut j, mut next) = (1.0, 0.0);
    let (mut pos, mut neg, mut norm) = (0.0, 0.0, 0.0);
    for k in (1..=top as i32).rev() {
        if (k - n) % 2 == 0 {
            let term = neg_if_odd((k - n) / 2, j);
            if k >= n {
                pos += term;
            }
            if k <= -n {
                neg += term;
            }
        }
        if k % 2 == 0 {
            norm += j;
        }
        let scale = d(k);
        pos *= a / scale;
        if k <= -n {
            neg *= b / scale;
        }
        let r = z / scale;
        norm *= r;
        (j, next) = (2.0 * f64::from(k) / scale * j - r * next, r * j);
    }
    if n <= 0 && n % 2 == 0 {
        pos += neg_if_odd(n / 2, j);
    }
    // DLMF 10.12.4 normalizes the sequence.
    let sum = (pos + neg) / (j + 2.0 * norm);
    let y = if reflect {
        let t = 0.5 * a + 0.5 * b;
        let wave = if n % 2 == 0 { -t.cos() } else { t.sin() };
        neg_if_odd(n.div_euclid(2), wave) + neg_if_odd(n, sum)
    } else {
        sum
    };
    // With defined arguments, NaN means that the evaluation failed.
    Some(y).filter(|y| !y.is_nan())
}
