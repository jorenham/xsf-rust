use core::array;
use core::cmp::Ordering;
use core::f64::consts::LN_2;
use std::sync::LazyLock;

use crate::xsf::cephes::dd_real::DoubleDouble;
use crate::xsf::cephes::polevl::polevl;
use crate::xsf::reduce_radians_dd;
use crate::{bernoulli, dirichlet_eta, gen_harmonic, riemann_zeta};

/// Clausen function $\Cl_n(x)$ of positive integer order
///
/// # Definition
///
/// $$
/// \Cl_n(x) = \begin{cases}
/// \displaystyle\sum\_{k=1}^\infty \frac{\sin(kx)}{k^n} & n \text{ even}, \\\\
/// \displaystyle\sum\_{k=1}^\infty \frac{\cos(kx)}{k^n} & n \text{ odd},
/// \end{cases}
/// $$
///
/// where $n \ge 1$ and $x$ is a real angle in radians. For $n = 2$, this is Clausen's integral
/// [^DLMF].
///
/// - The period is $2\pi$. The function is odd in $x$ for even $n$ and even for odd $n$.
/// - $\Cl_1(x) = -\ln|2\sin(x/2)|$ is $+\infty$ at multiples of $2\pi$.
/// - A NaN or infinite `x` gives NaN.
///
/// # Panics
/// - Panics if `n` is zero.
///
/// # See also
/// - [`polylog`](crate::polylog): Polylogarithm $\Li_n(e^{ix})$, whose imaginary part for even $n$
///   or real part for odd $n$ gives $\Cl_n(x)$.
///
/// [^DLMF]: NIST Digital Library of Mathematical Functions, <https://dlmf.nist.gov/25.12.E9>.
#[must_use]
pub fn clausen(n: u32, x: f64) -> f64 {
    assert!(n != 0, "clausen: n must be a positive integer, got n = 0");

    if !x.is_finite() {
        f64::NAN
    } else if n == 1 {
        // Differentiate DLMF 25.12.9. Avoid underflow in x/2.
        let chord = if x.abs() < 2.0 * f64::MIN_POSITIVE {
            x
        } else {
            2.0 * (0.5 * x).sin()
        };
        -chord.abs().ln()
    } else if n >= FOURIER {
        fourier(n, x)
    } else {
        let (r, q) = reduce_radians_dd(x);
        // Keep the distance to the nearest multiple of pi, including near the sine zeros.
        let (h, at_pi) = match q {
            0 | 2 => (r.hi, q == 2),
            _ if r.hi < 0.0 => ((r + DoubleDouble::FRAC_PI_2).hi, q == 3),
            _ => ((r - DoubleDouble::FRAC_PI_2).hi, q == 1),
        };
        let series = &SERIES[n as usize - 2];
        let z = -h * h;
        let value = if at_pi {
            polevl(z, &series.pi)
        } else if h == 0.0 {
            // The constant term at zero, DLMF 25.12.10.
            series.zero[TERMS - 1]
        } else {
            let i = TERMS - (n as usize).div_ceil(2);
            let p = polevl(z, &series.zero[..=i]) - h.abs().ln() / series.factorial;
            series.zero[i + 1..].iter().fold(p, |p, c| p * z + c)
        };
        if n.is_multiple_of(2) {
            h * value
        } else {
            value
        }
    }
}

// At n >= 20 the Fourier tail bound needs at most 16 harmonics.
const FOURIER: u32 = 20;

/// Sum the Fourier series by Clenshaw recurrence (<https://dlmf.nist.gov/3.11.E15>).
fn fourier(n: u32, x: f64) -> f64 {
    let (sin, cos) = x.sin_cos();
    let (first, a) = fourier_coefficients(f64::from(n), cos, false);
    if n.is_multiple_of(2) {
        sin * first
    } else {
        cos * first - a
    }
}

/// Clenshaw coefficients (u_1, u_2) for weights 1/k^n, optionally on odd harmonics only.
pub(super) fn fourier_coefficients(n: f64, cos: f64, odd: bool) -> (f64, f64) {
    // The tail of k^(1-n) beyond m is at most m^(2-n)/(n-2). Keep it below 2^(-n-53) to resolve
    // the second harmonic near cos(x) = 0 and use |sin(k x)| <= k |sin(x)|.
    let m = (2.0 * (f64::from(f64::MANTISSA_DIGITS) / (n - 2.0)).exp2()).ceil() as u32;
    let (mut a, mut b) = (0.0, 0.0);
    for k in (1..=m).rev() {
        let c = if odd && k.is_multiple_of(2) {
            0.0
        } else {
            f64::from(k).powf(-n)
        };
        (a, b) = (c + (2.0 * cos * a - b), a);
    }
    (a, b)
}

// At |h| <= pi/2 the squared ratios to the convergence radii 2 pi and pi are <= 1/4.
const TERMS: usize = f64::MANTISSA_DIGITS.div_ceil(2) as usize;

struct Series {
    zero: [f64; TERMS],
    pi: [f64; TERMS],
    factorial: f64,
}

// Integer limit of DLMF 25.12.12. At k = n - 1 the poles combine to give H_k - log|h|. At pi the
// coefficients use -eta, DLMF 25.2.3.
static SERIES: LazyLock<[Series; FOURIER as usize - 2]> = LazyLock::new(|| {
    let bern = bernoulli::<{ 2 * TERMS }>();
    array::from_fn(|i| {
        let n = i + 2;
        let mut series = Series {
            zero: [0.0; TERMS],
            pi: [0.0; TERMS],
            factorial: 1.0,
        };
        let mut fact = 1.0;
        for j in 0..TERMS {
            let k = 2 * j + (n - 1) % 2;
            let (zero, pi) = match k.cmp(&(n - 1)) {
                Ordering::Less => {
                    let s = (n - k) as f64;
                    (riemann_zeta(s), -dirichlet_eta(s))
                },
                Ordering::Equal => {
                    series.factorial = fact;
                    (gen_harmonic(k as u64, 1.0), -LN_2)
                },
                Ordering::Greater => {
                    // zeta(1 - m) = -B_m/m, DLMF 25.6.3.
                    let m = k + 1 - n;
                    let zeta = -bern[m] / m as f64;
                    (zeta, ((1_u64 << m) - 1) as f64 * zeta)
                },
            };
            series.zero[TERMS - 1 - j] = zero / fact;
            series.pi[TERMS - 1 - j] = pi / fact;
            fact *= ((k + 1) * (k + 2)) as f64;
        }
        series
    })
});
