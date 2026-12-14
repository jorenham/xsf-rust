use crate::utils::neg_if_odd;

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
    // Beyond x, d(x)/d(x+i) <= x/(x+i). After m steps the product is at most
    // exp(-m^2/(2(x+m))). Solve for eps, allowing two more orders for reflection.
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
    // DLMF 10.6.1: scale J_k by successive factors d(k)/z, the larger characteristic
    // root beyond the turning point. This also absorbs the singular powers at z = 0.
    let d = |k: i32| {
        let x = f64::from(k).max(z);
        x + ((x - z) * (x + z)).sqrt()
    };
    // DLMF 10.12.1 at t = i w/z splits into the two series at orders n and 2-n.
    // For n < 0 the head weights grow by |b|/d(k) and can peak well before -n.
    // Reflect when the complementary tail already decreases at 2-n.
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
