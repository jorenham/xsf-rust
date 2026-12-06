use crate::utils::{DENORM_MIN, MIN_SUBNORMAL_EXP, pow2};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64, two_prod};

/// Keep odds and the running term within a quarter of the binary64 exponent range.
const SCALE_EXP: i32 = f64::MAX_EXP / 4;
/// Below half the least subnormal even after summing up to 2^31 terms.
const ZERO_EXP: i32 = MIN_SUBNORMAL_EXP - 32;
/// Numerator and normalizer truncation together spend about EPSILON/8 before final rounding.
const SUM_TOL: f64 = f64::EPSILON / 16.0;

/// Fisher urn counts and binary-scaled odds.
struct Fisher {
    /// Number of red items.
    n: i32,
    /// Number of items drawn.
    draws: i32,
    /// Population size minus red items and draws.
    offset: i32,
    /// Odds ratio with the binary shift removed.
    odds: f64,
    /// Binary exponent factored out of the odds.
    shift: i32,
}

impl Fisher {
    /// Return the factors of the upward weight ratio, apart from the binary shift.
    #[inline]
    fn ratio_factors(&self, x: i32) -> (Dd, Dd) {
        let a = i64::from(self.n - x) * i64::from(self.draws - x);
        let b = i64::from(x + 1) * i64::from(x + self.offset + 1);
        let af = a as f64;
        let bf = b as f64;
        let (hi, lo) = two_prod(af, self.odds);
        let lo = lo + (a - af as i64) as f64 * self.odds;
        let a = Dd { hi, lo };
        let (hi, lo) = (bf, (b - bf as i64) as f64);
        (a, Dd { hi, lo })
    }

    /// Find the first index at which the upward ratio is at most one.
    fn mode(&self, mut lo: i32, mut hi: i32) -> i32 {
        // The integer products have at most 62 bits, so extreme odds put the mode at an end.
        if self.shift != 0 {
            return if self.shift < 0 { lo } else { hi };
        }
        while lo < hi {
            let x = lo + (hi - lo) / 2;
            let (a, b) = self.ratio_factors(x);
            if (a - b).hi > 0.0 {
                lo = x + 1;
            } else {
                hi = x;
            }
        }
        lo
    }

    /// Return the next outward ratio, apart from the binary shift.
    #[inline]
    fn outward_ratio(&self, x: i32, step: i32) -> Dd {
        let (a, b) = self.ratio_factors(x - i32::from(step < 0));
        let (a, b) = if step > 0 { (a, b) } else { (b, a) };
        let inv = 1.0 / b.hi;
        let hi = a.hi * inv;
        // One residual correction gives O(eps^2) relative error in the ratio.
        let lo = ((-hi).mul_add(b.hi, a.hi) + a.lo - hi * b.lo) * inv;
        Dd { hi, lo }
    }

    /// Sum to the end or return the exclusive prefix and scaled weight at a cut.
    fn sweep<const SUM: bool>(&self, mut x: i32, end: i32, step: i32) -> (Dd, Dd, i32) {
        // With shifted odds the omitted sum is below 2^(62 - SCALE_EXP).
        if SUM && self.shift != 0 {
            return (Dd::ONE, Dd::ONE, 0);
        }
        let (mut sum, mut err, mut w, mut e) = (0.0, 0.0, Dd::ONE, 0);
        while x != end {
            if e == 0 {
                // Compensation keeps accumulation error O(k^2 eps^2) after k steps.
                let t = sum + w.hi;
                err += ((sum - t) + w.hi) + w.lo;
                sum = t;
            }
            let r = self.outward_ratio(x, step);
            w = w * r;
            // Later ratios decrease, so a geometric series bounds the remainder.
            if SUM && w.hi <= sum * SUM_TOL * ((1.0 - r.hi) - r.lo) {
                break;
            }
            if !SUM {
                e += self.shift * step;
                if self.shift != 0 || w.hi < pow2(-SCALE_EXP) {
                    let (_, s) = frexp_f64(w.hi);
                    w = w.ldexp(-s);
                    e += s;
                    if e <= ZERO_EXP {
                        return (Dd::ZERO, Dd::ZERO, 0);
                    }
                }
            }
            x += step;
        }
        let sum = Dd::new(sum) + err;
        (if SUM { sum + w } else { sum }, w, e)
    }
}

#[derive(Clone, Copy)]
enum Probability {
    Mass,
    Lower,
    Upper,
}

/// Validate the arguments and evaluate a mass or a tail.
fn fisher(x: f64, m: f64, n: f64, draws: f64, odds: f64, prob: Probability) -> f64 {
    if !(0.0..=f64::from(i32::MAX)).contains(&m)
        || !(0.0..=m).contains(&n)
        || !(0.0..=m).contains(&draws)
        || [m, n, draws].into_iter().any(|a| a.fract() != 0.0)
        || odds < 0.0
        || odds.is_nan()
        || x.is_nan()
    {
        return f64::NAN;
    }

    let (m, n, draws) = (m as i32, n as i32, draws as i32);
    let offset = m - n - draws;
    let mut lo = (-offset).max(0);
    let mut hi = n.min(draws);
    if odds == 0.0 {
        hi = lo;
    } else if odds.is_infinite() {
        lo = hi;
    }

    let mass = matches!(prob, Probability::Mass);
    let upper = matches!(prob, Probability::Upper);
    if x < f64::from(lo) {
        return f64::from(upper);
    }
    if x > f64::from(hi) || (!mass && x == f64::from(hi)) {
        return f64::from(matches!(prob, Probability::Lower));
    }
    if lo == hi {
        return 1.0;
    }
    if mass && x.fract() != 0.0 {
        return 0.0;
    }

    let (mant, e) = frexp_f64(odds);
    let shift = if e.abs() > SCALE_EXP { e } else { 0 };
    let urn = Fisher {
        n,
        draws,
        offset,
        odds: if shift == 0 { odds } else { mant },
        shift,
    };
    let mode = urn.mode(lo, hi);
    let k = x as i32;
    let lower = k < mode;
    let (start, end, other, step) = if lower {
        (k, lo, hi, -1)
    } else {
        (k + i32::from(!mass), hi, lo, 1)
    };
    let (prefix, w, e) = urn.sweep::<false>(mode, start, step);
    if w.hi == 0.0 {
        return f64::from(!mass && upper == lower);
    }

    let other = urn.sweep::<true>(mode, other, -step).0;
    let tail = w * urn.sweep::<true>(start, end, step).0;
    let rest = other + prefix - 1.0;
    // Once rescaled, the tail is below the normalization's error budget.
    let total = if e == 0 { rest + tail } else { rest };
    let mut p = (if mass { w } else { tail }) / total;
    if urn.shift != 0 && e <= f64::MIN_EXP && p.lo == 0.0 {
        // The shifted tail starts past the mode, so its omitted ratios are smaller.
        // Keep the sign of the correction for subnormal ties.
        p.lo = -DENORM_MIN;
    }
    let p = p.ldexp_rounded(e);
    if mass {
        return p;
    }

    let (small, lower) = if p > 0.5 {
        ((rest / total).hi, !lower)
    } else {
        (p, lower)
    };
    if upper == lower { 1.0 - small } else { small }
}

/// Probability mass function of Fisher's noncentral hypergeometric distribution
///
/// # Definition
///
/// $$
/// p_X(x) =
/// \frac{\binom{n}{x}\binom{M-n}{N-x}\omega^x}
/// {\sum\_{k=L}^{U}\binom{n}{k}\binom{M-n}{N-k}\omega^k},
/// \qquad 0 < \omega < \infty,
/// $$
///
/// where $M$ is the population size (`m`), $n$ is the number of red items, $N$ is the
/// number drawn (`draws`), and $\omega$ (`odds`) is the odds ratio for drawing a red item
/// versus a non-red item.
///
/// - Support: integers from $L = \max(0, N-(M-n))$ to $U = \min(n,N)$.
/// - Zero off the support. Odds $0$ and $+\infty$ give point masses at $L$ and $U$.
/// - NaN if any argument is NaN or if $M,n,N$ are nonintegral. Valid parameters satisfy
///   $0 \le M \le 2^{31}-1$, $0 \le n,N \le M$, and $\omega \ge 0$.
///
/// # See also
///
/// - [`nchypergeom_fisher_cdf`]: Cumulative distribution function
/// - [`nchypergeom_fisher_sf`]: Survival function
#[must_use]
pub fn nchypergeom_fisher_pmf(x: f64, m: f64, n: f64, draws: f64, odds: f64) -> f64 {
    fisher(x, m, n, draws, odds, Probability::Mass)
}

/// Cumulative distribution function of Fisher's noncentral hypergeometric distribution
///
/// # Definition
///
/// $$ P(X \le x) = \sum\_{k=L}^{\min(\lfloor x\rfloor,U)} p_X(k) $$
///
/// where $p_X$ is the [probability mass function](nchypergeom_fisher_pmf) for
/// population size $M$, $n$ red items, $N$ draws, and odds ratio $\omega$.
///
/// - Support: integers from $L = \max(0, N-(M-n))$ to $U = \min(n,N)$.
/// - Odds $0$ and $+\infty$ give point masses at $L$ and $U$.
/// - NaN if any argument is NaN or if $M,n,N$ are nonintegral. Valid parameters satisfy
///   $0 \le M \le 2^{31}-1$, $0 \le n,N \le M$, and $\omega \ge 0$.
///
/// # See also
///
/// - [`nchypergeom_fisher_pmf`]: Probability mass function
/// - [`nchypergeom_fisher_sf`]: Survival function
#[must_use]
pub fn nchypergeom_fisher_cdf(x: f64, m: f64, n: f64, draws: f64, odds: f64) -> f64 {
    fisher(x, m, n, draws, odds, Probability::Lower)
}

/// Survival function of Fisher's noncentral hypergeometric distribution
///
/// # Definition
///
/// $$ P(X > x) = \sum\_{k=\max(L,\lfloor x\rfloor+1)}^U p_X(k) $$
///
/// where $p_X$ is the [probability mass function](nchypergeom_fisher_pmf) for
/// population size $M$, $n$ red items, $N$ draws, and odds ratio $\omega$.
///
/// - Support: integers from $L = \max(0, N-(M-n))$ to $U = \min(n,N)$.
/// - Odds $0$ and $+\infty$ give point masses at $L$ and $U$.
/// - NaN if any argument is NaN or if $M,n,N$ are nonintegral. Valid parameters satisfy
///   $0 \le M \le 2^{31}-1$, $0 \le n,N \le M$, and $\omega \ge 0$.
///
/// # See also
///
/// - [`nchypergeom_fisher_pmf`]: Probability mass function
/// - [`nchypergeom_fisher_cdf`]: Cumulative distribution function
#[must_use]
pub fn nchypergeom_fisher_sf(x: f64, m: f64, n: f64, draws: f64, odds: f64) -> f64 {
    fisher(x, m, n, draws, odds, Probability::Upper)
}
