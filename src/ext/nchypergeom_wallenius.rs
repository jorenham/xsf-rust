use super::ln_dd;
use super::nchypergeom_fisher::{Probability, SUM_TOL, add_weight, fisher, support, weight_ratio};
use crate::utils::{MIN_SUBNORMAL_EXP, pow2};
use crate::xsf::cephes::dd_real::DoubleDouble as Dd;
use crate::xsf::cephes::lgam_stirling_corr;

/// Reserve 32 exponent bits so a sum of up to 2^31 masses rounds only once at underflow.
const SCALE: f64 = pow2(32);
/// A 2 KiB double-double row holds the distribution after at most 127 draws.
const ROW: usize = 2048 / size_of::<Dd>();
/// Propagate the two possible outcomes of each draw up to the requested count.
fn recursive(
    k: usize,
    n: usize,
    white: usize,
    draws: usize,
    odds: f64,
    mass: bool,
    lower: bool,
) -> f64 {
    /// Keep both words normal near half the smallest subnormal.
    const EXP: i32 = 3 * (f64::MIN_EXP - MIN_SUBNORMAL_EXP);
    /// Halve the binary64 exponent range before multiplying large odds by counts.
    const SHIFT: i32 = f64::MAX_EXP / 2;
    let unit = if odds > pow2(SHIFT) {
        pow2(-SHIFT)
    } else {
        1.0
    };
    let (k, n, white, wr, ww) = if lower {
        (k, n, white, odds * unit, unit)
    } else {
        (draws - k - usize::from(!mass), white, n, unit, odds * unit)
    };
    let mut row = [Dd::ZERO; ROW];
    row[0] = Dd::new(pow2(EXP));
    for i in 0..draws {
        let start = i
            .saturating_sub(white)
            .max(if mass { k.saturating_sub(draws - i) } else { 0 });
        let end = n.min(i).min(k);
        let mut carry = Dd::ZERO;
        for (j, p) in row.iter_mut().enumerate().take(end + 1).skip(start) {
            let red = Dd::new((n - j) as f64) * wr;
            let other = Dd::new((white - (i - j)) as f64) * ww;
            let red_small = red.hi < other.hi;
            let small = if red_small { red } else { other };
            let part = if small.hi == 0.0 {
                Dd::ZERO
            } else {
                weight_ratio(*p * small, red + other)
            };
            let rest = *p - part;
            let (left, right) = if red_small {
                (rest, part)
            } else {
                (part, rest)
            };
            *p = left + carry;
            carry = right;
        }
        if end < k {
            row[end + 1] = carry;
        }
    }
    let p = if mass {
        row[k]
    } else {
        row[..=k].iter().copied().fold(Dd::ZERO, |s, v| s + v)
    };
    p.ldexp_rounded(-EXP)
}

/// Log selection probability at exponential time t, retaining guard digits for the peak height.
fn log_selected(t: Dd) -> Dd {
    if t.hi < 1.0 / 128.0 {
        // log((1-exp(-t))/t) from log(sinh(t/2)/(t/2)); N*t^10/479001600 < 2^-66.
        let z = t * t;
        let correction = z.hi * z.hi * (-1.0 / 2880.0 + z.hi * (1.0 / 181440.0 - z.hi / 9676800.0));
        ln_dd(t) - t * 0.5 + z / 24.0 + correction
    } else {
        ln_dd(Dd::ONE - (-t).exp())
    }
}

/// Binomial likelihood in clock time, relative to its value at the observed fraction.
fn binomial_peak(k: f64, l: f64, t: Dd, log_t: impl FnOnce() -> Dd) -> (Dd, f64) {
    if k == 0.0 {
        return (-t * l, 1.0);
    }
    // A selected clock smaller than the normal range needs only its logarithm.
    let log_p = || {
        if t.hi < f64::MIN_POSITIVE {
            log_t()
        } else {
            log_selected(t)
        }
    };
    if l == 0.0 {
        return (log_p() * k, 1.0);
    }
    let n = k + l;
    let norm = (n / (core::f64::consts::TAU * k * l)).sqrt()
        * (lgam_stirling_corr(n) - lgam_stirling_corr(k) - lgam_stirling_corr(l)).exp();
    let delta = ln_dd(Dd::new(n) / l) - t;
    // The linear terms of the two log likelihoods cancel at p = k/n.
    let b = -delta.hi.exp_m1() * (l / k);
    if b.abs() < 0.5 && delta.hi.abs() < 0.5 {
        let dev = k * log_remainder(b) - l * delta.hi * exprel_minus_one(delta.hi);
        if dev > -1.0 {
            return (Dd::new(dev), norm);
        }
    }
    ((log_p() + ln_dd(Dd::new(n) / k)) * k + delta * l, norm)
}

/// Logarithmic slope and curvature contributed by one color at the peak.
fn slopes(k: f64, t: f64) -> (f64, f64) {
    if t > -f64::MIN_POSITIVE.ln() {
        return (0.0, 0.0);
    }
    let h = if t == 0.0 { 1.0 } else { t / t.exp_m1() };
    (k * h, k * h * (t + h))
}

/// (exp(s) - 1 - s)/s, with degree-12 remainder below 2^-60 for |s| < 1/4.
#[inline]
fn exprel_minus_one(s: f64) -> f64 {
    /// Reciprocal factorials from 1/2! through 1/13!.
    const COEFF: [f64; 12] = {
        let mut a = [0.5; 12];
        let mut i = 1;
        while i < a.len() {
            a[i] = a[i - 1] / (i + 2) as f64;
            i += 1;
        }
        a
    };
    if s.abs() >= 0.25 {
        s.exp_m1() / s - 1.0
    } else {
        s * COEFF.into_iter().rev().fold(0.0, |p, c| p * s + c)
    }
}

/// log(1+b)-b via 2 atanh(b/(2+b)), with series ratio at most 1/49 for |b| < 1/4.
#[inline]
fn log_remainder(b: f64) -> f64 {
    if b.abs() >= 0.25 {
        return b.ln_1p() - b;
    }
    let v = b / (2.0 + b);
    let vv = v * v;
    let tail = (1..=9)
        .rev()
        .fold(0.0, |p, i| p * vv + 1.0 / f64::from(2 * i + 1));
    v * (2.0 * vv * tail - b)
}

/// Selection at a displaced clock time with the tangent subtracted.
#[inline]
fn log_shape(t: f64, h: f64, u: f64, z: f64) -> f64 {
    let dz = -t * z;
    if t < f64::MIN_POSITIVE {
        u - z
    } else if dz.abs() < 0.5 && z >= -0.5 {
        let r = exprel_minus_one(dz);
        let b = h * z;
        log_remainder(b * (1.0 + r)) + b * r
    } else {
        crate::log1mexp(-t * u.exp()) - crate::log1mexp(-t) - h * z
    }
}

/// Integrate around the log-time peak using a composite midpoint Gauss-Legendre rule.
fn integrate_peak(f: impl Fn(f64) -> f64, draws: i32) -> f64 {
    // A contour rotation bounds the relative Fourier amplitude by sec(theta)^(N+1)
    // times exp(-theta |frequency|). Sum the aliases at frequencies 2 pi j / step.
    let count = f64::from(draws) + 1.0;
    let budget = -(0.25 * SUM_TOL).ln();
    let tan_sq = 2.0 * budget / count;
    let step =
        core::f64::consts::TAU * tan_sq.sqrt().atan() / (budget + 0.5 * count * tan_sq.ln_1p());
    // The tangent in linear time bounds the normalized shape by exp(1 + u - exp(u)).
    let limit = 1.0 - (step * SUM_TOL).ln();
    let mut total = 1.0;
    for sign in [-1.0, 1.0] {
        let (mut sum, mut err) = (0.0, 0.0);
        let mut prev = 1.0;
        for i in 1..=(limit / step).ceil() as i32 {
            let term = f(sign * f64::from(i) * step);
            add_weight(&mut sum, &mut err, Dd::new(term));
            // Log concavity bounds all further grid samples by a geometric series.
            if term <= SUM_TOL * (1.0 - term / prev) {
                break;
            }
            prev = term;
        }
        total += sum + err;
    }
    total * step
}

/// Integrate Fog's formula in log waiting time, centered on its unique maximum.
fn integral(k: i32, n: i32, white: i32, draws: i32, odds: f64) -> f64 {
    let red = (f64::from(k), f64::from(n - k));
    let white = (f64::from(draws - k), f64::from(white - (draws - k)));
    // Use the faster remaining color as the unit clock. Its remaining count is positive.
    let red_base = white.1 == 0.0 || (red.1 > 0.0 && odds >= 1.0);
    let ((x, r), (y, w)) = if red_base { (red, white) } else { (white, red) };
    let other_rate = if red_base {
        Dd::new(w) / odds
    } else {
        Dd::new(w) * odds
    };
    let d = other_rate + r;
    let relative_time = |t: f64| if red_base { t / odds } else { t * odds };
    let mut v = 1.0;
    for _ in 0..f64::MANTISSA_DIGITS {
        let a = v / d.hi;
        let b = relative_time(a);
        let (sr, cr) = slopes(x, a);
        let (sw, cw) = slopes(y, b);
        let slope = 1.0 + sr + sw - v;
        let step = slope / (1.0 + ((cr - sr) + (cw - sw)) / v);
        v += step;
        if step.abs() <= 2.0 * f64::EPSILON * v {
            break;
        }
    }
    let a = v / d.hi;
    let b = relative_time(a);
    let hr = slopes(1.0, a).0;
    let hw = slopes(1.0, b).0;
    let time = Dd::new(v) / d;
    let other_time = if !b.is_finite() {
        Dd::INFINITY
    } else if red_base {
        time / odds
    } else {
        time * odds
    };
    let (red_log, red_norm) = binomial_peak(x, r, time, || ln_dd(time));
    let (white_log, white_norm) = binomial_peak(y, w, other_time, || {
        let shift = ln_dd(odds);
        ln_dd(time) + if red_base { -shift } else { shift }
    });
    let log_peak = red_log + white_log;
    // In linear time the tangent at the log-time peak bounds the integral
    // by e*v times the binomial likelihood there. Both normalizers are <= 1.
    if log_peak.hi < crate::xsf::cephes::consts::MINLOG - (v.ln() + 1.0 + SCALE.ln()) {
        return 0.0;
    }
    let slope = (x.mul_add(hr, y * hw) + 1.0) - v;
    let shape = |u: f64| {
        let z = u.exp_m1();
        let mut log = slope * z - u * exprel_minus_one(u);
        for (count, t, h) in [(x, a, hr), (y, b, hw)] {
            if count > 0.0 {
                log += count * log_shape(t, h, u, z);
            }
        }
        log.exp()
    };
    let area = integrate_peak(shape, draws);
    let half = (0.5 * log_peak.hi).exp();
    half * (half * (area * v * red_norm * white_norm) * (1.0 + log_peak.lo) * SCALE)
}

/// Select the side of Fog's approximate mean at a half-integer cut.
fn lower_tail(k: i32, n: i32, white: i32, draws: i32, odds: f64) -> bool {
    let x = f64::from(k) + 0.5;
    let y = f64::from(draws) - x;
    (-x / f64::from(n)).ln_1p() > odds * (-y / f64::from(white)).ln_1p()
}

/// Evaluate a Wallenius probability on the validated support.
fn wallenius(x: f64, m: f64, n: f64, draws: f64, odds: f64, prob: Probability) -> f64 {
    if odds == 1.0 {
        return fisher(x, m, n, draws, odds, prob);
    }
    let (k, lo, hi) = match support(x, m, n, draws, odds, prob) {
        Ok(bounds) => bounds,
        Err(p) => return p,
    };
    let (n, white, draws) = (n as i32, (m - n) as i32, draws as i32);
    let mass = matches!(prob, Probability::Mass);
    let eval = |lower| {
        // Beyond two rows' worth of transitions, quadrature is faster for a single mass.
        if (draws as usize) < ROW && (!mass || (draws * (1 + k.min(draws - k))) as usize <= 2 * ROW)
        {
            return recursive(
                k as usize,
                n as usize,
                white as usize,
                draws as usize,
                odds,
                mass,
                lower,
            );
        }
        let pmf = |j| integral(j, n, white, draws, odds);
        if mass {
            return (pmf(k) / SCALE).min(1.0);
        }
        let (mut j, end, step) = if lower { (k, lo, -1) } else { (k + 1, hi, 1) };
        let mut sum = Dd::ZERO;
        loop {
            let term = pmf(j);
            sum = sum + term;
            if j == end || term * f64::from(j.abs_diff(end)) <= f64::EPSILON * sum.hi * 0.5 {
                return sum.hi / SCALE;
            }
            j += step;
        }
    };
    let lower = if mass {
        k <= draws - k
    } else {
        lower_tail(k, n, white, draws, odds)
    };
    let p = eval(lower);
    if mass {
        p
    } else if p > 0.5 {
        prob.tail(eval(!lower), !lower)
    } else {
        prob.tail(p, lower)
    }
}

/// Probability mass function of Wallenius' noncentral hypergeometric distribution
///
/// # Definition
///
/// $$
/// p_X(x) = \binom{n}{x}\binom{M-n}{N-x}
/// \int\_0^1 (1-t^{\omega/D})^x (1-t^{1/D})^{N-x}\,dt,
/// \qquad D = \omega(n-x) + M-n-N+x, \quad 0 < \omega < \infty, \quad N < M.
/// $$
///
/// where $M$ (`m`) is the population size, $n$ (`n`) counts red items, $N$ (`draws`)
/// is the sample size, and $\omega$ (`odds`) is the weight of a red item relative to a white item.
///
/// - Support: integers from $L = \max(0, N-(M-n))$ to $U = \min(n,N)$.
/// - Zero off the support. Odds $0$ and $+\infty$ give point masses at $L$ and $U$.
/// - If $N = M$, the distribution is a point mass at $n$.
/// - NaN if any argument is NaN or if $M,n,N$ are nonintegral. Valid parameters satisfy
///   $0 \le M \le 2^{31}-1$, $0 \le n,N \le M$, and $\omega \ge 0$.
///
/// # See also
///
/// - [`nchypergeom_wallenius_cdf`]: Cumulative distribution function
/// - [`nchypergeom_wallenius_sf`]: Survival function
/// - [`nchypergeom_fisher_pmf`](super::nchypergeom_fisher_pmf): Fisher's noncentral hypergeometric distribution
#[must_use]
pub fn nchypergeom_wallenius_pmf(x: f64, m: f64, n: f64, draws: f64, odds: f64) -> f64 {
    wallenius(x, m, n, draws, odds, Probability::Mass)
}

/// Cumulative distribution function of Wallenius' noncentral hypergeometric distribution
///
/// # Definition
///
/// $$ P(X \le x) = \sum\_{k=L}^{\min(\lfloor x\rfloor,U)} p_X(k), \quad 0 < \omega < \infty $$
///
/// where $p_X$ is the [probability mass function](nchypergeom_wallenius_pmf) for
/// population size $M$ (`m`), $n$ red items (`n`), $N$ draws (`draws`), and red-to-white
/// weight ratio $\omega$ (`odds`).
///
/// - Support: integers from $L = \max(0, N-(M-n))$ to $U = \min(n,N)$.
/// - Odds $0$ and $+\infty$ give point masses at $L$ and $U$.
/// - NaN if any argument is NaN or if $M,n,N$ are nonintegral. Valid parameters satisfy
///   $0 \le M \le 2^{31}-1$, $0 \le n,N \le M$, and $\omega \ge 0$.
///
/// # See also
///
/// - [`nchypergeom_wallenius_pmf`]: Probability mass function
/// - [`nchypergeom_wallenius_sf`]: Survival function
/// - [`nchypergeom_fisher_cdf`](super::nchypergeom_fisher_cdf): Fisher's noncentral hypergeometric distribution
#[must_use]
pub fn nchypergeom_wallenius_cdf(x: f64, m: f64, n: f64, draws: f64, odds: f64) -> f64 {
    wallenius(x, m, n, draws, odds, Probability::Lower)
}

/// Survival function of Wallenius' noncentral hypergeometric distribution
///
/// # Definition
///
/// $$ P(X > x) = \sum\_{k=\max(L,\lfloor x\rfloor+1)}^U p_X(k), \quad 0 < \omega < \infty $$
///
/// where $p_X$ is the [probability mass function](nchypergeom_wallenius_pmf) for
/// population size $M$ (`m`), $n$ red items (`n`), $N$ draws (`draws`), and red-to-white
/// weight ratio $\omega$ (`odds`).
///
/// - Support: integers from $L = \max(0, N-(M-n))$ to $U = \min(n,N)$.
/// - Odds $0$ and $+\infty$ give point masses at $L$ and $U$.
/// - NaN if any argument is NaN or if $M,n,N$ are nonintegral. Valid parameters satisfy
///   $0 \le M \le 2^{31}-1$, $0 \le n,N \le M$, and $\omega \ge 0$.
///
/// # See also
///
/// - [`nchypergeom_wallenius_pmf`]: Probability mass function
/// - [`nchypergeom_wallenius_cdf`]: Cumulative distribution function
/// - [`nchypergeom_fisher_sf`](super::nchypergeom_fisher_sf): Fisher's noncentral hypergeometric distribution
#[must_use]
pub fn nchypergeom_wallenius_sf(x: f64, m: f64, n: f64, draws: f64, odds: f64) -> f64 {
    wallenius(x, m, n, draws, odds, Probability::Upper)
}
