use crate::utils::{MIN_SUBNORMAL_EXP, pow2};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64, ldexp_f64, two_prod};

/// Keep odds and the running term within a quarter of the binary64 exponent range.
const SCALE_EXP: i32 = f64::MAX_EXP / 4;
/// Below half the least subnormal even after summing up to 2^31 terms.
const ZERO_EXP: i32 = MIN_SUBNORMAL_EXP - 32;
/// Bound the omitted sum to 1/256 of binary64 epsilon.
const SUM_TOL: f64 = f64::EPSILON / 256.0;

struct Fisher {
    n: i32,
    draws: i32,
    offset: i32,
    odds: f64,
    shift: i32,
}

impl Fisher {
    /// Return the factors of the upward weight ratio, apart from the binary shift.
    #[inline]
    fn ratio_factors(&self, x: i32) -> (Dd, Dd) {
        let (hi, lo) = two_prod(f64::from(self.n - x), f64::from(self.draws - x));
        let a = Dd { hi, lo } * self.odds;
        let (hi, lo) = two_prod(f64::from(x + 1), f64::from(x + self.offset + 1));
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
            if a > b {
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
        if step > 0 { a / b } else { b / a }
    }

    /// Sum an outward interval in units of its first weight.
    fn sum(&self, mut x: i32, end: i32, step: i32) -> Dd {
        let mut sum = Dd::ONE;
        // For extreme odds every outward ratio is below 2^(62 - SCALE_EXP).
        if self.shift != 0 {
            return sum;
        }
        let mut w = Dd::ONE;
        while x != end {
            let r = self.outward_ratio(x, step);
            w = w * r;
            sum = sum + w;
            // Later ratios decrease, so a geometric series bounds the remainder.
            if w.hi <= sum.hi * SUM_TOL * (1.0 - r.hi) {
                break;
            }
            x += step;
        }
        sum
    }

    /// Walk from the mode to an index, keeping the weight and binary exponent separate.
    fn weight(&self, mut x: i32, end: i32, step: i32) -> (Dd, i32) {
        let mut w = Dd::ONE;
        let mut e = 0;
        while x != end {
            w = w * self.outward_ratio(x, step);
            e += self.shift * step;
            if self.shift != 0 || w.hi < pow2(-SCALE_EXP) {
                let (_, s) = frexp_f64(w.hi);
                w = scale(w, -s);
                e += s;
                if e <= ZERO_EXP {
                    return (Dd::ZERO, 0);
                }
            }
            x += step;
        }
        (w, e)
    }
}

#[derive(Clone, Copy)]
enum Probability {
    Mass,
    Lower,
    Upper,
}

/// Scale both words by a power of two.
fn scale(x: Dd, e: i32) -> Dd {
    Dd {
        hi: ldexp_f64(x.hi, e),
        lo: ldexp_f64(x.lo, e),
    }
}

/// Round a scaled probability, retaining the low word for subnormal rounding.
fn round_probability(x: Dd, e: i32) -> f64 {
    let y = ldexp_f64(x.hi, e);
    if y <= f64::MIN_POSITIVE {
        scale(x, e - MIN_SUBNORMAL_EXP).round_subnormal_units()
    } else {
        y
    }
}

/// Validate the arguments and evaluate a mass or a tail.
fn fisher(x: f64, m: f64, n: f64, draws: f64, odds: f64, prob: Probability) -> f64 {
    if !(0.0..=f64::from(i32::MAX)).contains(&m)
        || !(0.0..=m).contains(&n)
        || !(0.0..=m).contains(&draws)
        || m.fract() != 0.0
        || n.fract() != 0.0
        || draws.fract() != 0.0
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
    let k = x.floor();
    if mass && k != x {
        return 0.0;
    }

    let (_, e) = frexp_f64(odds);
    let shift = if e.abs() > SCALE_EXP { e } else { 0 };
    let urn = Fisher {
        n,
        draws,
        offset,
        odds: ldexp_f64(odds, -shift),
        shift,
    };
    let mode = urn.mode(lo, hi);
    let k = k as i32;
    let mut lower = k < mode;
    let (start, end, step) = if lower {
        (k, lo, -1)
    } else {
        (k + i32::from(!mass), hi, 1)
    };
    let (w, e) = urn.weight(mode, start, step);
    if w.hi == 0.0 {
        return f64::from(!mass && upper == lower);
    }

    let left = urn.sum(mode, lo, -1);
    let right = urn.sum(mode, hi, 1);
    let total = left + right - 1.0;
    if mass {
        return round_probability(w / total, e);
    }

    let p = round_probability(w * urn.sum(start, end, step) / total, e);
    let small = if p > 0.5 {
        // The cut is near the mode. Sum the other side of the cut directly.
        let other = if lower { right } else { left };
        lower = !lower;
        ((other + urn.sum(mode, start - step, step) - 1.0) / total).hi
    } else {
        p
    };
    if upper == lower { 1.0 - small } else { small }
}

/// Probability mass function of Fisher's noncentral hypergeometric distribution
///
/// # Definition
/// $$ p_X(x) =
/// \frac{\binom{n}{x}\binom{M-n}{N-x}\omega^x}
/// {\sum_{k=L}^{U}\binom{n}{k}\binom{M-n}{N-k}\omega^k} $$
///
/// where $M$ is the population size, $n$ is the number of red items, $N$ is the
/// number drawn, and $\omega$ is the odds ratio.
///
/// - Support: integers from $L = \max(0, N-(M-n))$ to $U = \min(n,N)$.
/// - Zero off the support. Odds $0$ and $+\infty$ give point masses at $L$ and $U$.
/// - NaN if any argument is NaN or if $M,n,N$ are nonintegral. Valid parameters satisfy
///   $0 \le M \le 2^{31}-1$, $0 \le n,N \le M$, and $\omega \ge 0$.
///
/// # See also
/// - [`nchypergeom_fisher_cdf`]: Cumulative distribution function
/// - [`nchypergeom_fisher_sf`]: Survival function
#[must_use]
pub fn nchypergeom_fisher_pmf(x: f64, m: f64, n: f64, draws: f64, odds: f64) -> f64 {
    fisher(x, m, n, draws, odds, Probability::Mass)
}

/// Cumulative distribution function of Fisher's noncentral hypergeometric distribution
///
/// # Definition
/// $$ P(X \le x) = \sum_{k=L}^{\min(\lfloor x\rfloor,U)} p_X(k) $$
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
/// - [`nchypergeom_fisher_pmf`]: Probability mass function
/// - [`nchypergeom_fisher_sf`]: Survival function
#[must_use]
pub fn nchypergeom_fisher_cdf(x: f64, m: f64, n: f64, draws: f64, odds: f64) -> f64 {
    fisher(x, m, n, draws, odds, Probability::Lower)
}

/// Survival function of Fisher's noncentral hypergeometric distribution
///
/// # Definition
/// $$ P(X > x) = \sum_{k=\max(L,\lfloor x\rfloor+1)}^U p_X(k) $$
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
/// - [`nchypergeom_fisher_pmf`]: Probability mass function
/// - [`nchypergeom_fisher_cdf`]: Cumulative distribution function
#[must_use]
pub fn nchypergeom_fisher_sf(x: f64, m: f64, n: f64, draws: f64, odds: f64) -> f64 {
    fisher(x, m, n, draws, odds, Probability::Upper)
}
