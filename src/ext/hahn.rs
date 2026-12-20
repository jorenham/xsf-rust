//! Hahn polynomials (DLMF 18.19-18.26)
//!
//! With `a1 = alpha + 1` and `b1 = beta + 1`, which don't cancel for alpha and beta near -1.

use core::array;
use core::ops::RangeInclusive;
use num_bigint::BigInt;

use super::fixed;
use crate::scipy_special::{POINT_BLOCK_LEN, eval_point_blocks};
use crate::utils::{neg_one_pow, pow2};
use crate::xsf::Real;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64, ldexp_f64};

/// The `|q|` above which [`recurrence`] rescales, so that its products stay finite
const BIG: f64 = pow2(BIG_EXP);
/// The magnitude below which [`recurrence`] scales both values up to avoid underflow
const SMALL: f64 = pow2(-BIG_EXP);
/// The range of seed magnitudes for the unscaled lattice recurrence
const SEED_RANGE: RangeInclusive<f64> = SMALL..=BIG;
pub(super) const BIG_EXP: i32 = f64::MAX_EXP / 2;

/// Scale for the shapes and lattice offsets in the coefficients.
///
/// Reserves a u32 factor and three bits for products with recurrence values at most BIG: two
/// for the coefficient sums, one for the recurrence difference.
#[allow(clippy::cast_possible_wrap)]
const SHAPE_EXP: i32 = f64::MAX_EXP - BIG_EXP - u32::BITS as i32 - 3;
const SHAPE_UNIT: f64 = pow2(SHAPE_EXP - f64::MAX_EXP);

// Longest double-double replay of the difference equation in x.
const X_RETRY_MAX_STEPS: u32 = 256;
// A relative error of order 1e-13 can arise from rounding the final products alone.
const X_RETRY_TOL: f64 = 1e-3;

fn hahn_x_tol(n: u32, x: u32, reflect: bool) -> f64 {
    let work = x.saturating_add(if reflect { n } else { 0 });
    if work <= X_RETRY_MAX_STEPS {
        X_RETRY_TOL
    } else {
        0.0
    }
}

/// Rescale the pair before division, bounding the quotient by BIG.
fn rescale_before_division<T: Real>(q: &mut T, numerator: &mut T, w: T) -> i64 {
    let big = T::from_f64(BIG);
    let limit = w.abs() * big;
    let mut scale = 0;
    while numerator.to_f64().is_finite() && numerator.abs() > limit {
        (*q, *numerator) = (*q / big, *numerator / big);
        scale += 1;
    }
    scale
}

/// `q_n` of `q_{k+1} = (u q_k - v q_{k-1}) / w`, where `(u, v, w) = coef(k)`
///
/// The values are rescaled by powers of 2 to reduce intermediate overflow. `SCALED` also rescales
/// before division and on decay, returning the net number of rescalings by BIG.
pub(super) fn recurrence<T: Real, const SCALED: bool>(
    n: u32,
    q0: T,
    q1: T,
    coef: impl Fn(f64) -> (T, T, T),
    cancellation_tol: f64,
) -> (T, i64, bool) {
    if n == 0 {
        return (q0, 0, false);
    }
    let (q1, scale, [p, q, difference]) = recurrence_steps::<_, SCALED>(n, q0, q1, coef)
        .last()
        .unwrap_or((q1, 0, [q0; 3]));
    let cancels = cancellation_tol > 0.0 && nearly_cancels(p, q, difference, cancellation_tol);
    if SCALED {
        (q1, scale, cancels)
    } else {
        ((0..scale).fold(q1, |q, _| q * T::from_f64(BIG)), 0, cancels)
    }
}

fn recurrence_steps<T: Real, const SCALED: bool>(
    n: u32,
    mut q0: T,
    mut q1: T,
    coef: impl Fn(f64) -> (T, T, T),
) -> impl Iterator<Item = (T, i64, [T; 3])> {
    let (big, small) = (T::from_f64(BIG), T::from_f64(SMALL));
    let mut scale = 0;
    (1..n).map(move |k| {
        let (u, v, w) = coef(f64::from(k));
        let (p, q) = (u * q1, v * q0);
        let mut difference = p - q;
        if SCALED {
            scale += rescale_before_division(&mut q1, &mut difference, w);
        }
        (q0, q1) = (q1, difference / w);
        if q1.abs() > big {
            (q0, q1, scale) = (q0 / big, q1 / big, scale + 1);
        } else if SCALED && q0.abs() < small && q1.abs() < small {
            // A large seed exponent can offset decay through many steps.
            (q0, q1, scale) = (q0 * big, q1 * big, scale - 1);
        }
        (q1, scale, [p, q, difference])
    })
}

#[inline]
fn nearly_cancels<T: Real>(p: T, q: T, diff: T, tol: f64) -> bool {
    let mass = p.abs().to_f64() + q.abs().to_f64();
    mass.is_normal() && diff.abs().to_f64() <= tol * mass
}

/// `(A_k, C_k)` of the recurrence in `n` (DLMF 18.22.3), for `k >= 1`
fn hahn_a_c<T: Real, const SCALED: bool>(k: T, a1: T, b1: T, big_n: T) -> (T, T) {
    let (one, two) = (T::from_f64(1.0), T::from_f64(2.0));
    let unit = if SCALED { T::from_f64(SHAPE_UNIT) } else { one };
    let (ab2, j) = (a1 + b1, (k - one) * unit);
    let t = two * j + ab2; // 2k + alpha + beta, multiplied by unit
    let (t1, t2) = (t + unit, t + two * unit);
    let (jab, ka, jb) = (j + ab2, k * unit + a1, j + b1);
    let jabn = jab + big_n * unit;
    // Scaled, divide before multiplying to stay in range.
    if SCALED {
        ((jab / t1) * (ka / t2) * (big_n - k), (jabn / t) * (jb / t1) * k)
    } else {
        (jab * ka * (big_n - k) / (t1 * t2), k * jabn * jb / (t * t1))
    }
}

/// `Q_n(x)` by the recurrence in `n` (DLMF 18.22.2-3)
fn hahn_q_n<T: Real, const SCALED: bool>(
    n: u32,
    a1: T,
    b1: T,
    big_n: T,
    x: T,
    cancellation_tol: f64,
) -> (T, bool) {
    let one = T::from_f64(1.0);
    let q1 = one - (a1 + b1) * x / (a1 * big_n);
    let (q, _, cancels) = recurrence::<_, false>(
        n,
        one,
        q1,
        |k| {
            let (a, c) = hahn_a_c::<_, SCALED>(T::from_f64(k), a1, b1, big_n);
            (a + c - x, c, a)
        },
        cancellation_tol,
    );
    (q, cancels)
}

// Fraction of the summed magnitudes of the two final products.
// Measured: 11 Sobol retries, no losses.
const DEGREE_RETRY_TOL: f64 = 0.005;

/// Degree recurrence with the center written as an offset from `N/2`.
fn hahn_q_n_centered(n: u32, alpha: f64, beta: f64, big_n: f64, x: f64) -> f64 {
    let (a1, b1) = (alpha + 1.0, beta + 1.0);
    let ab2 = a1 + b1;
    let dx = 0.5 * big_n - x;
    // ab2 <= N bounds the cleared coefficients by 2N(3N)^3, below 2^SHAPE_EXP for u32 N.
    // Use the divided coefficients when an endpoint is closer than the midpoint.
    if ab2 > big_n || dx.abs() > x.min(big_n - x) {
        // For A, C ~ N/4 the degree recurrence has cos(theta) ~ 1 - 2x/N. Near x = 0, rounding
        // A + C - x at each step excites sin(k theta)/sin(theta), of size up to about
        // min(n, sqrt(N/x)/2). Use the same amplification threshold as for the last step.
        //
        // Limit growth in the alternating part of the 3F2. For 1 <= k < x,
        // |t_{k+1}/t_k| <= z/(k(k+1)), z = n(n+x+alpha+beta+1)x/N. At z <= 16,
        // sum_{j>=0} z^j/(j!(j+1)!) < 100 in units of |t_1|. The tail has one sign.
        let nf = f64::from(n);
        if nf > 1.0 / DEGREE_RETRY_TOL
            && 4.0 * x <= big_n * DEGREE_RETRY_TOL.powi(2)
            && nf * (nf + x - 1.0 + ab2) * x <= 16.0 * big_n
        {
            return hahn_q_sum::<false>(n, a1, b1, big_n, x, 1.0).0;
        }
        return hahn_q_n::<_, false>(n, a1, b1, big_n, x, 0.0).0;
    }
    let half_diff = 0.5 * (alpha - beta);
    let shape_sum_n = big_n * (alpha + beta);
    let q1 = 1.0 - ab2 * x / (a1 * big_n);
    let (q, _, retry) = recurrence::<_, false>(
        n,
        1.0,
        q1,
        |k| {
            let (u, c, a) = hahn_centered_coef(k, a1, b1, big_n, half_diff, shape_sum_n);
            (u(dx), c, a)
        },
        DEGREE_RETRY_TOL,
    );
    if retry {
        hahn_q_n_retry(n, alpha, beta, big_n, x, q)
    } else {
        q
    }
}

/// `Q_n(x)` replayed in double-double by `replay(tol)`, or `original` if it still cancels.
fn hahn_q_replay(original: f64, replay: impl FnOnce(f64) -> (Dd, bool)) -> f64 {
    // Keep the original zero when the replay still cancels near double-double precision.
    let (q, cancels) = replay(if original == 0.0 { pow2(-96) } else { 0.0 });
    if q.is_finite() && !cancels && (q.hi != 0.0 || original != 0.0) {
        q.hi
    } else {
        original
    }
}

// Near a root, the last subtraction amplifies errors in earlier steps.
#[cold]
fn hahn_q_n_retry(n: u32, alpha: f64, beta: f64, big_n: f64, x: f64, original: f64) -> f64 {
    // Double-double replays lose precision near underflow.
    if !original.is_finite() || original.is_subnormal() {
        return original;
    }
    let (a1, b1) = (Dd::new(alpha) + 1.0, Dd::new(beta) + 1.0);
    let y = hahn_q_replay(original, |tol| {
        hahn_q_n::<_, false>(n, a1, b1, Dd::new(big_n), Dd::new(x), tol)
    });
    if y.is_subnormal() { original } else { y }
}

/// `Q_n(x)` for integer `x` by the difference equation in `x` (DLMF 18.22.10-11), from
/// `Q_n(0) = q0`
fn hahn_q_x<T: Real, const SCALED: bool>(
    n: u32,
    a1: T,
    b1: T,
    big_n: f64,
    x: u32,
    q0: T,
    cancellation_tol: f64,
) -> (T, i64, bool) {
    let (q0, q1, initial_scale, coef) = hahn_x_setup::<T, SCALED>(n, a1, b1, big_n, q0);
    let (q, scale, cancels) = recurrence::<_, SCALED>(x, q0, q1, coef, cancellation_tol);
    (q, initial_scale + scale, cancels)
}

fn hahn_x_setup<T: Real, const SCALED: bool>(
    n: u32,
    a1: T,
    b1: T,
    big_n: f64,
    mut q0: T,
) -> (T, T, i64, impl Fn(f64) -> (T, T, T)) {
    let n = T::from_f64(f64::from(n));
    let big_n = T::from_f64(big_n);
    let one = T::from_f64(1.0);
    // Scale by max(a1, b1, N) to keep the lattice products in range. The normalized seed and the
    // rescaling before the division keep both starting values below BIG.
    let unit = if SCALED {
        let (_, exp) = frexp_f64(a1.to_f64().max(b1.to_f64()).max(big_n.to_f64()));
        T::from_f64(pow2(SHAPE_EXP - exp))
    } else {
        one
    };
    let scaled = move |v: T| if SCALED { v * unit } else { v };
    let (a1, b1, j) = (scaled(a1), scaled(b1), scaled(n - one));
    let (nj, denominator) = (n * j, a1 * big_n);
    // Expanded, so that small terms survive when n is close to big_n.
    let numerator = (big_n - n) * a1 - n * b1 - nj;
    let (q1, initial_scale) = if SCALED {
        let mut numerator = q0 * numerator;
        let scale = rescale_before_division(&mut q0, &mut numerator, denominator);
        (numerator / denominator, scale)
    } else {
        (q0 * (numerator / denominator), 0)
    };
    let coef = move |k| {
        let k = T::from_f64(k);
        let kn = k - big_n;
        let (a, c) = ((scaled(k) + a1) * kn, k * (scaled(kn) - b1));
        // Expanded likewise, as the a1 and b1 terms vanish at k = N - n and k = n.
        let u = a1 * (n + kn) + b1 * (n - k) + (nj + scaled((k + k) * kn));
        (u, c, a)
    };
    (q0, q1, initial_scale, coef)
}

/// Repeat the same difference equation with the original shape parameters.
#[cold]
fn hahn_q_x_retry(
    n: u32,
    big_n: f64,
    x: u32,
    alpha: f64,
    beta: f64,
    reflect: bool,
    original: f64,
) -> f64 {
    let (a1, b1) = (Dd::new(alpha) + Dd::ONE, Dd::new(beta) + Dd::ONE);
    let (a1, b1, q0) = if reflect {
        (b1, a1, hahn_q_big_n(n, a1, b1))
    } else {
        (a1, b1, Dd::ONE)
    };
    if !q0.hi.is_normal() {
        return original;
    }
    hahn_q_replay(original, |tol| {
        let (q, _, cancels) = hahn_q_x::<_, false>(n, a1, b1, big_n, x, q0, tol);
        (q, cancels)
    })
}

/// `t0 Q_n(x)` for `x < 1` by its 3F2 sum (DLMF 18.20.5), whose terms after the first all have the
/// sign of `-t0 x`
///
/// Also used for `x >= 1` when [`hahn_q_n_centered`] limits the growth of the alternating terms.
///
/// `SCALED` keeps the terms at most 1 in magnitude, and returns the sum as `(s, e)` for `s 2^e`;
/// unscaled, `e = 0`.
fn hahn_q_sum<const SCALED: bool>(
    n: u32,
    a1: f64,
    b1: f64,
    big_n: f64,
    x: f64,
    mut t: f64,
) -> (f64, i64) {
    // For subnormal x, the terms after the first (which are proportional to x, since `k - x = k`
    // for `k >= 1`) are scaled by 2^52, so that they stay normal.
    if x != 0.0 && x.abs() < f64::MIN_POSITIVE {
        let scale = pow2(52);
        let (s, _) = hahn_q_sum::<false>(n, a1, b1, big_n, x * scale, t);
        return (t + (s - t) / scale, 0);
    }
    let n = f64::from(n);
    let (mut s, mut exp) = (t, 0);
    let mut k = 0.0;
    while k < n {
        // `k - x` last, so that a tiny x doesn't underflow
        t *= (n - k) / (k + 1.0) * ((n + k - 1.0 + a1 + b1) / (k + a1)) / (big_n - k) * (k - x);
        if SCALED && t.abs() > 1.0 {
            let (m, e) = frexp_f64(t);
            (s, t, exp) = (ldexp_f64(s, -e), m, exp + i64::from(e));
        }
        s += t;
        k += 1.0;
    }
    (s, exp)
}

/// `Q_n(N) = (-1)^n (beta + 1)_n / (alpha + 1)_n`, the factor of the reflection
/// `Q_n(x; alpha, beta, N) = Q_n(N) Q_n(N - x; beta, alpha, N)` (by the symmetry of the weight in
/// DLMF Table 18.19.1)
fn hahn_q_big_n<T: Real>(n: u32, a1: T, b1: T) -> T {
    let sign = T::from_f64(neg_one_pow(n));
    (0..n).fold(sign, |q, j| {
        let j = T::from_f64(f64::from(j));
        q * ((b1 + j) / (a1 + j))
    })
}

/// `Q_n(1) = 1 - n (n + alpha + beta + 1) / ((alpha + 1) N)`, with the exact shape products
/// subtracted before the unit offsets are added, as they can cancel
fn hahn_q_one(n: u32, big_n: f64, alpha: f64, beta: f64) -> f64 {
    let (n, big_n, alpha) = (Dd::new(f64::from(n)), Dd::new(big_n), Dd::new(alpha));
    let numerator = (big_n - n) * alpha - n * beta + (big_n - n * (n + Dd::ONE));
    (numerator / ((alpha + Dd::ONE) * big_n)).hi
}

/// A reflected seed with its own binary exponent, so it can recover from underflow or overflow.
fn hahn_q_scaled_seed(n: u32, a1: Dd, b1: Dd) -> (Dd, i64) {
    let mut q = Dd::new(neg_one_pow(n));
    let mut exp = 0;
    for j in 0..n {
        let j = f64::from(j);
        let ((a, ae), (b, be)) = ((a1 + j).frexp(), (b1 + j).frexp());
        let (m, e) = (q * (b / a)).frexp();
        (q, exp) = (m, exp + i64::from(be - ae + e));
    }
    (q, exp)
}

/// `q 2^exp`, saturating the exponent, as `as i32` would wrap
fn ldexp_i64(q: f64, exp: i64) -> f64 {
    ldexp_f64(q, exp.clamp(i32::MIN.into(), i32::MAX.into()) as i32)
}

/// `Q_n(x)` for `x > N - 1` by the reflected sum, from a seed with its own binary exponent, for
/// when `Q_n(N) = q0` is not normal
#[cold]
fn hahn_q_sum_reflected(n: u32, a1: f64, b1: f64, big_n: f64, x: f64, q0: f64) -> f64 {
    let (seed, exp0) = hahn_q_scaled_seed(n, Dd::new(a1), Dd::new(b1));
    let (q, exp) = hahn_q_sum::<true>(n, b1, a1, big_n, big_n - x, seed.hi);
    // With terms at most 1, only an overflowing term ratio makes the sum nonfinite.
    if q.is_finite() {
        ldexp_i64(q, exp0 + exp)
    } else {
        hahn_q_sum::<false>(n, b1, a1, big_n, big_n - x, q0).0
    }
}

/// Error bound of the scaled `A_k + C_k`, relative to the computed value: 18 roundings (at most 8
/// and 7 in [`hahn_a_c`], plus two products and the sum) of at most `eps / 2` give `u / (1 - u)`.
const CENTER_ERROR: f64 = {
    let u = 9.0 * f64::EPSILON;
    u / (1.0 - u)
};

/// Reflected lattice recurrence from a seed outside `SEED_RANGE`.
#[cold]
fn hahn_q_x_reflected(n: u32, big_n: f64, x: u32, alpha: f64, beta: f64) -> f64 {
    // Bound the quadratic work of clearing denominators in the exact zero check.
    const MAX_TERMS: u32 = 4096;
    let (a1, b1) = (Dd::new(alpha) + Dd::ONE, Dd::new(beta) + Dd::ONE);
    let (seed, exp) = hahn_q_scaled_seed(n, a1, b1);
    if x == 1 {
        return ldexp_i64(seed.hi * hahn_q_one(n, big_n, beta, alpha), exp);
    }
    let (q, scale, cancels) = hahn_q_x::<_, true>(n, b1, a1, big_n, x, seed, f64::EPSILON);
    // Check zeros exactly. By DLMF 18.22.10, the reflected Q_n / Q_N has degree N - n on the
    // lattice, with shapes -alpha - N - 1 and -beta - N - 1.
    let big_n = big_n as u32;
    let m = big_n - n;
    if cancels && m.min(x) <= MAX_TERMS {
        let (a, b, shift) = fixed::pair(alpha, beta);
        let bn = b + (BigInt::from(u64::from(n) + 1) << shift);
        let (mut sum, mut den) = (BigInt::ONE, BigInt::ONE);
        for k in (0..m.min(x)).rev() {
            let ak = &a + (BigInt::from(big_n - k) << shift);
            den *= &ak * (big_n - k) * (k + 1);
            sum = &den - sum * (&bn + ak) * (m - k) * (x - k);
        }
        if sum == BigInt::ZERO {
            return -0.0;
        }
    }
    ldexp_i64(q.hi, exp + scale * i64::from(BIG_EXP))
}

/// Evaluate an interior lattice point with scaled coefficients when `A + C` is nonfinite.
#[cold]
fn hahn_q_large(n: u32, a1: f64, b1: f64, big_n: f64, x: f64) -> f64 {
    if !a1.max(b1).is_finite() {
        return f64::NAN;
    }
    // At the midpoint, odd degrees vanish for equal shapes by reflection.
    if a1 == b1 && x == big_n - x && n % 2 == 1 {
        return -0.0;
    }
    let (a, b) = (a1 * SHAPE_UNIT, b1 * SHAPE_UNIT);
    let (a_k, c_k) = hahn_a_c::<_, true>(f64::from(n - 1), a, b, big_n);
    let center = a_k + c_k;
    // If the center is within its rounding error of x, start at the nearer endpoint.
    let reflect = if (x - center).abs() <= center * CENTER_ERROR {
        x > big_n - x
    } else {
        x > center
    };
    let steps = if reflect { big_n - x } else { x };
    // The lattice recurrence if the stable endpoint is within n steps, else the degree one.
    if steps <= f64::from(n) {
        let (a, b, q0, exp) = if reflect {
            let (q, e) = hahn_q_scaled_seed(n, Dd::new(a1), Dd::new(b1));
            (b1, a1, q, e)
        } else {
            (a1, b1, Dd::ONE, 0)
        };
        // A normalized seed keeps the lattice products away from underflow and overflow.
        let (q, scale, _) =
            hahn_q_x::<_, true>(n, Dd::new(a), Dd::new(b), big_n, steps as u32, q0, 0.0);
        // A nonfinite recurrence from a tiny seed: keep the seed.
        if exp < 0 && !q.is_finite() {
            return ldexp_i64(q0.hi, exp);
        }
        return ldexp_i64(q.hi, exp + scale * i64::from(BIG_EXP));
    }
    hahn_q_n::<_, true>(n, a, b, big_n, x, 0.0).0
}

/// Hahn polynomial $Q_n(x; \alpha, \beta, N)$
///
/// An array returns `[f64; L]` and a slice returns `Vec<f64>`, both with values in input order.
///
/// Not in SciPy.
///
/// # Definition
///
/// $$
/// Q_n(x; \alpha, \beta, N) =
///   \hyp{3}{2}{-n,\enspace n+\alpha+\beta+1,\enspace -x}{\alpha+1,\enspace -N}{1}
/// $$
///
/// where $n = 0, 1, \ldots, N$ [^DLMF]. For $\alpha, \beta > -1$ these are orthogonal on $x \in
/// \\{0, 1, \ldots, N\\}$ [^DLMF-orth].
///
/// As $N \to \infty$, they tend to the Jacobi polynomials [^DLMF-limit]:
///
/// $$
/// \lim_{N \to \infty} Q_n(Nx; \alpha, \beta, N) =
///   \frac{P_n^{(\alpha, \beta)}(1 - 2x)}{P_n^{(\alpha, \beta)}(1)}
/// $$
///
/// so for $\alpha = \beta = 0$ to the Legendre polynomials $P_n(1 - 2x)$.
///
/// - Returns `NaN` if $n > N$, $\alpha \le -1$ or $\beta \le -1$.
///
/// # See also
/// - [`eval_jacobi`](crate::eval_jacobi): Jacobi polynomials $P_n^{(\alpha, \beta)}$
/// - [`legendre_p`](crate::legendre_p): Legendre polynomials of the first kind $P_n$
/// - [`hyp3f2`](crate::hyp3f2): generalized hypergeometric function $_3F_2$
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.20.E5>.
/// [^DLMF-orth]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.19.T1>.
/// [^DLMF-limit]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/18.21.E5>.
#[must_use]
#[inline]
#[allow(non_snake_case)]
pub fn eval_hahn<X: HahnArg>(n: u32, N: u32, alpha: f64, beta: f64, mut x: X) -> X::Output {
    x.eval_hahn(n, N, alpha, beta)
}

/// Point input for [`eval_hahn`].
pub trait HahnArg: crate::sealed::Sealed {
    /// Polynomial value or values at the supplied points.
    type Output;

    /// Evaluate the Hahn polynomial at the supplied points.
    fn eval_hahn(&mut self, n: u32, big_n: u32, alpha: f64, beta: f64) -> Self::Output;
}

impl HahnArg for f64 {
    type Output = Self;

    #[inline]
    fn eval_hahn(&mut self, n: u32, big_n: u32, alpha: f64, beta: f64) -> f64 {
        eval_hahn_scalar(n, big_n, alpha, beta, *self)
    }
}

impl<const L: usize> HahnArg for [f64; L] {
    type Output = Self;

    #[inline]
    fn eval_hahn(&mut self, n: u32, big_n: u32, alpha: f64, beta: f64) -> Self {
        hahn_points(n, big_n, alpha, beta, self);
        *self
    }
}

impl HahnArg for &[f64] {
    type Output = Vec<f64>;

    #[inline]
    fn eval_hahn(&mut self, n: u32, big_n: u32, alpha: f64, beta: f64) -> Vec<f64> {
        let mut points = self.to_vec();
        hahn_points(n, big_n, alpha, beta, &mut points);
        points
    }
}

#[allow(non_snake_case)]
fn eval_hahn_scalar(n: u32, N: u32, alpha: f64, beta: f64, x: f64) -> f64 {
    if !(alpha > -1.0 && beta > -1.0 && n <= N) {
        return f64::NAN;
    }
    let (a1, b1, nf, big_nf) = (alpha + 1.0, beta + 1.0, f64::from(n), f64::from(N));
    // x < 1 and x > N - 1 (reflected): the sum, whose terms after the first have one sign; in
    // between, it can cancel catastrophically
    if x < 1.0 {
        hahn_q_sum::<false>(n, a1, b1, big_nf, x, 1.0).0
    } else if x > big_nf - 1.0 {
        let q0 = hahn_q_big_n(n, a1, b1);
        if q0.is_normal() {
            hahn_q_sum::<false>(n, b1, a1, big_nf, big_nf - x, q0).0
        } else {
            hahn_q_sum_reflected(n, a1, b1, big_nf, x, q0)
        }
    } else if x.fract() == 0.0 && nf > x.min(big_nf - x) {
        // At integer x, Q_n(x) is a minimal solution of the recurrence in n for large n and x near
        // 0 or N. By the duality DLMF 18.21.1, the difference equation in x is stable there, if
        // it starts on the same side of the center A + C of the oscillatory region in x (where
        // the characteristic roots of the recurrence in n at n - 1 are complex).
        let (a, c) = hahn_a_c::<_, false>(nf - 1.0, a1, b1, big_nf);
        let center = a + c;
        if !center.is_finite() {
            return hahn_q_large(n, a1, b1, big_nf, x);
        }
        let (x, a, b, q0, reflect) = if x <= center {
            (x as u32, a1, b1, 1.0, false)
        } else {
            ((big_nf - x) as u32, b1, a1, hahn_q_big_n(n, a1, b1), true)
        };
        // Carry the seed exponent separately through the recurrence.
        if !SEED_RANGE.contains(&q0.abs()) {
            return hahn_q_x_reflected(n, big_nf, x, alpha, beta);
        }
        if x == 1 {
            let (a, b) = if reflect {
                (beta, alpha)
            } else {
                (alpha, beta)
            };
            return q0 * hahn_q_one(n, big_nf, a, b);
        }
        let tol = hahn_x_tol(n, x, reflect);
        let (q, _, retry) = hahn_q_x::<_, false>(n, a, b, big_nf, x, q0, tol);
        if retry {
            hahn_q_x_retry(n, big_nf, x, alpha, beta, reflect, q)
        } else {
            q
        }
    } else {
        hahn_q_n_centered(n, alpha, beta, big_nf, x)
    }
}

#[inline]
fn hahn_centered_coef(
    k: f64,
    a1: f64,
    b1: f64,
    big_n: f64,
    half_diff: f64,
    shape_sum_n: f64,
) -> (impl Fn(f64) -> f64, f64, f64) {
    let ab2 = a1 + b1;
    let j = k - 1.0;
    let t = 2.0 * j + ab2;
    let (t1, t2) = (t + 1.0, t + 2.0);
    let jab = j + ab2;
    // Clear the common denominator t(t+1)(t+2).
    let a = jab * (k + a1) * (big_n - k) * t;
    let c = k * (jab + big_n) * (j + b1) * t2;
    let center_offset = half_diff * (shape_sum_n - 2.0 * k * jab);
    (move |dx| (dx * (t * t2) + center_offset) * t1, c, a)
}

fn hahn_degree_block(
    n: u32,
    big_n: f64,
    alpha: f64,
    beta: f64,
    x: [f64; POINT_BLOCK_LEN],
) -> Option<[f64; POINT_BLOCK_LEN]> {
    let (a1, b1) = (alpha + 1.0, beta + 1.0);
    let half_diff = 0.5 * (alpha - beta);
    let shape_sum_n = big_n * (alpha + beta);
    let dx = x.map(|x| 0.5 * big_n - x);
    let mut q0 = [1.0; POINT_BLOCK_LEN];
    let mut q1 = x.map(|x| 1.0 - (a1 + b1) * x / (a1 * big_n));
    let (mut p, mut q, mut diff) = (q0, q0, q0);
    for k in 1..n {
        let (u, v, w) = hahn_centered_coef(f64::from(k), a1, b1, big_n, half_diff, shape_sum_n);
        p = array::from_fn(|i| u(dx[i]) * q1[i]);
        q = q0.map(|q| v * q);
        diff = array::from_fn(|i| p[i] - q[i]);
        (q0, q1) = (q1, diff.map(|diff| diff / w));
        // The scalar recurrence handles rescaling.
        if q1.iter().any(|q| q.abs() > BIG) {
            return None;
        }
    }
    Some(array::from_fn(|i| {
        if nearly_cancels(p[i], q[i], diff[i], DEGREE_RETRY_TOL) {
            hahn_q_n_retry(n, alpha, beta, big_n, x[i], q1[i])
        } else {
            q1[i]
        }
    }))
}

fn hahn_edge_run<'a, const REFLECT: bool>(
    n: u32,
    big_n: f64,
    alpha: f64,
    beta: f64,
    center: f64,
    points: impl Iterator<Item = &'a mut f64>,
) -> usize {
    let mut run = (0..n).zip(points).take_while(|(x, point)| {
        let distance = f64::from(*x);
        let expected = if REFLECT { big_n - distance } else { distance };
        **point == expected && (*x == 0 || (expected > center) == REFLECT)
    });
    let Some((_, endpoint)) = run.next() else {
        return 0;
    };
    let (a, b, seed) = if REFLECT {
        (beta, alpha, hahn_q_big_n(n, alpha + 1.0, beta + 1.0))
    } else {
        (alpha, beta, 1.0)
    };
    if !SEED_RANGE.contains(&seed.abs()) {
        return 0;
    }
    *endpoint = seed;
    let Some((_, neighbor)) = run.next() else {
        return 1;
    };
    *neighbor = seed * hahn_q_one(n, big_n, a, b);
    let (q0, q1, _, coef) = hahn_x_setup::<_, false>(n, a + 1.0, b + 1.0, big_n, seed);
    let steps = recurrence_steps::<_, false>(n - 1, q0, q1, coef);
    let mut len = 2;
    for ((x, point), (q, scale, [p, prev, diff])) in run.zip(steps) {
        // Leave rescaled points to the scalar path.
        if scale != 0 {
            break;
        }
        let tol = hahn_x_tol(n, x, REFLECT);
        *point = if tol > 0.0 && nearly_cancels(p, prev, diff, tol) {
            hahn_q_x_retry(n, big_n, x, alpha, beta, REFLECT, q)
        } else {
            q
        };
        len += 1;
    }
    len
}

#[inline(never)]
fn hahn_edge_runs(n: u32, big_n: u32, alpha: f64, beta: f64, points: &mut [f64]) -> &mut [f64] {
    let big_nf = f64::from(big_n);
    let (a, c) = hahn_a_c::<_, false>(f64::from(n - 1), alpha + 1.0, beta + 1.0, big_nf);
    let left = hahn_edge_run::<false>(n, big_nf, alpha, beta, a + c, points.iter_mut());
    let points = &mut points[left..];
    let right = hahn_edge_run::<true>(n, big_nf, alpha, beta, a + c, points.iter_mut().rev());
    let end = points.len() - right;
    // The remaining point blocks stay aligned to the input.
    let pad = (left.next_multiple_of(POINT_BLOCK_LEN) - left).min(end);
    let (head, body) = points[..end].split_at_mut(pad);
    for point in head {
        *point = eval_hahn_scalar(n, big_n, alpha, beta, *point);
    }
    body
}

fn hahn_points(n: u32, big_n: u32, alpha: f64, beta: f64, mut points: &mut [f64]) {
    let scalar = |x| eval_hahn_scalar(n, big_n, alpha, beta, x);
    let (nf, big_nf) = (f64::from(n), f64::from(big_n));
    // Intersect the degree region with the centered recurrence's middle half.
    let lo = nf.max(0.25 * big_nf);
    let hi = big_nf - lo;
    let ab2 = (alpha + 1.0) + (beta + 1.0);
    if n < 2 || lo > hi || !(alpha > -1.0 && beta > -1.0 && ab2 <= big_nf) {
        for point in points {
            *point = scalar(*point);
        }
        return;
    }
    if points.first() == Some(&0.0) || points.last() == Some(&big_nf) {
        points = hahn_edge_runs(n, big_n, alpha, beta, points);
    }
    let centered = lo..=hi;
    eval_point_blocks(
        points,
        |x| {
            if x.iter().all(|x| centered.contains(x)) {
                hahn_degree_block(n, big_nf, alpha, beta, x)
            } else {
                None
            }
        },
        scalar,
    );
}
