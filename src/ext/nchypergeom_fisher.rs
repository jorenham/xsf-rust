use crate::utils::{MIN_SUBNORMAL_EXP, pow2};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, frexp_f64, quick_two_sum, two_prod};

/// Keep odds and the running term within a quarter of the binary64 exponent range.
const SCALE_EXP: i32 = f64::MAX_EXP / 4;
/// Below half the least subnormal even after summing up to 2^31 terms.
const ZERO_EXP: i32 = MIN_SUBNORMAL_EXP - 31 - 1;
/// Relative truncation budget per sum, half of EPSILON/8 for numerator and normalizer.
pub(super) const SUM_TOL: f64 = f64::EPSILON / 16.0;

/// Divide weights using one residual correction.
#[inline]
pub(super) fn weight_ratio(a: Dd, b: Dd) -> Dd {
    let inv = 1.0 / b.hi;
    let hi = a.hi * inv;
    let lo = ((-hi).mul_add(b.hi, a.hi) + a.lo - hi * b.lo) * inv;
    Dd { hi, lo }
}

/// Add a weight no larger than the running sum (or to an empty sum) to a two-word sum.
#[inline]
pub(super) fn add_weight(sum: &mut f64, err: &mut f64, w: Dd) {
    let (hi, lo) = quick_two_sum(*sum, w.hi);
    *err += lo + w.lo;
    *sum = hi;
}

/// Fisher urn counts and binary-scaled odds.
struct Fisher {
    n: i32,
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

    /// Sum to the end or return the exclusive prefix and scaled weight at a cut.
    fn sweep<const SUM: bool>(&self, mut x: i32, end: i32) -> (Dd, Dd, i32) {
        // With shifted odds the omitted sum is below 2^(62 - SCALE_EXP).
        if SUM && self.shift != 0 {
            return (Dd::ONE, Dd::ONE, 0);
        }
        let step = if x < end { 1 } else { -1 };
        let (mut sum, mut err, mut w, mut e) = (0.0, 0.0, Dd::ONE, 0);
        while x != end {
            if e == 0 {
                add_weight(&mut sum, &mut err, w);
            }
            let next = x + step;
            let (a, b) = self.ratio_factors(x.min(next));
            let (a, b) = if step > 0 { (a, b) } else { (b, a) };
            let r = weight_ratio(a, b);
            w = w * r;
            if SUM {
                // Later ratios decrease, so a geometric series bounds the remainder.
                if w.hi <= sum * SUM_TOL * ((1.0 - r.hi) - r.lo) {
                    break;
                }
            } else if self.shift != 0 || w.hi < pow2(-SCALE_EXP) {
                let (_, s) = frexp_f64(w.hi);
                w = w.ldexp(-s);
                e += s + self.shift * step;
                if e <= ZERO_EXP {
                    return (Dd::ZERO, Dd::ZERO, 0);
                }
            }
            x = next;
        }
        let sum = Dd::new(sum) + err;
        (if SUM { sum + w } else { sum }, w, e)
    }
}

/// Select the requested mass or tail.
#[derive(Clone, Copy)]
pub(super) enum Probability {
    Mass,
    Lower,
    Upper,
}

impl Probability {
    /// Convert a computed side to the requested tail, or pass through a mass.
    pub(super) fn tail(self, p: f64, lower: bool) -> f64 {
        match (self, lower) {
            (Self::Upper, true) | (Self::Lower, false) => 1.0 - p,
            _ => p,
        }
    }
}

/// Return the integer cut and support, or `Err` with the boundary probability (NaN if invalid).
pub(super) fn support(
    x: f64,
    m: f64,
    n: f64,
    draws: f64,
    odds: f64,
    prob: Probability,
) -> Result<(i32, i32, i32), f64> {
    let count = |a: f64| (0.0..=m).contains(&a) && a.fract() == 0.0;
    if m > f64::from(i32::MAX)
        || ![m, n, draws].into_iter().all(count)
        || !(0.0..=f64::INFINITY).contains(&odds)
        || x.is_nan()
    {
        return Err(f64::NAN);
    }

    let (lo, hi) = ((n + draws - m).max(0.0), n.min(draws));
    let (lo, hi) = match odds {
        0.0 => (lo, lo),
        f64::INFINITY => (hi, hi),
        _ => (lo, hi),
    };

    if x < lo {
        return Err(prob.tail(0.0, true));
    }
    let outside = match prob {
        Probability::Mass => x > hi || x.fract() != 0.0,
        _ => x >= hi,
    };
    if outside {
        return Err(prob.tail(0.0, false));
    }
    if lo == hi {
        Err(1.0)
    } else {
        Ok((x as i32, lo as i32, hi as i32))
    }
}

/// Evaluate a Fisher mass or tail.
pub(super) fn fisher(x: f64, m: f64, n: f64, draws: f64, odds: f64, prob: Probability) -> f64 {
    let (k, lo, hi) = match support(x, m, n, draws, odds, prob) {
        Ok(bounds) => bounds,
        Err(p) => return p,
    };
    let (n, draws) = (n as i32, draws as i32);
    let mass = matches!(prob, Probability::Mass);
    let (mant, e) = frexp_f64(odds);
    let (odds, shift) = if e.abs() > SCALE_EXP {
        (mant, e)
    } else {
        (odds, 0)
    };
    let urn = Fisher {
        n,
        draws,
        offset: m as i32 - n - draws,
        odds,
        shift,
    };
    let mode = urn.mode(lo, hi);
    let lower = k < mode;
    let (start, end, other) = if lower {
        (k, lo, hi)
    } else {
        (k + i32::from(!mass), hi, lo)
    };
    let (prefix, w, e) = urn.sweep::<false>(mode, start);
    if w.hi == 0.0 {
        return prob.tail(0.0, lower);
    }

    let other = urn.sweep::<true>(mode, other).0;
    let tail = w * urn.sweep::<true>(start, end).0;
    let rest = other + prefix - 1.0;
    // Once rescaled, the tail is below the normalization's error budget.
    let total = if e == 0 { rest + tail } else { rest };
    let p = ((if mass { w } else { tail }) / total).ldexp_rounded(e);
    if !mass && p > 0.5 {
        prob.tail((rest / total).hi, !lower)
    } else {
        prob.tail(p, lower)
    }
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
/// where $M$ (`m`) is the population size, $n$ (`n`) counts red items, $N$ (`draws`)
/// is the sample size, and $\omega$ (`odds`) is the odds ratio of red to non-red items.
///
/// - Support: integers $L \le x \le U$, where $L = \max(0, N-(M-n))$ and $U = \min(n,N)$
/// - Zero off the support
/// - Odds $0$ and $+\infty$ give point masses at $L$ and $U$
/// - NaN if any argument is NaN, $M,n,N$ are nonintegral, or the parameters fall outside
///   $0 \le n,N \le M \le 2^{31}-1$ and $\omega \ge 0$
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
/// population size $M$ (`m`), $n$ red items (`n`), $N$ draws (`draws`), and odds ratio
/// $\omega$ (`odds`).
///
/// - Support: integers $L \le X \le U$, where $L = \max(0, N-(M-n))$ and $U = \min(n,N)$
/// - Odds $0$ and $+\infty$ give point masses at $L$ and $U$
/// - NaN if any argument is NaN, $M,n,N$ are nonintegral, or the parameters fall outside
///   $0 \le n,N \le M \le 2^{31}-1$ and $\omega \ge 0$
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
/// population size $M$ (`m`), $n$ red items (`n`), $N$ draws (`draws`), and odds ratio
/// $\omega$ (`odds`).
///
/// - Support: integers $L \le X \le U$, where $L = \max(0, N-(M-n))$ and $U = \min(n,N)$
/// - Odds $0$ and $+\infty$ give point masses at $L$ and $U$
/// - NaN if any argument is NaN, $M,n,N$ are nonintegral, or the parameters fall outside
///   $0 \le n,N \le M \le 2^{31}-1$ and $\omega \ge 0$
///
/// # See also
///
/// - [`nchypergeom_fisher_pmf`]: Probability mass function
/// - [`nchypergeom_fisher_cdf`]: Cumulative distribution function
#[must_use]
pub fn nchypergeom_fisher_sf(x: f64, m: f64, n: f64, draws: f64, odds: f64) -> f64 {
    fisher(x, m, n, draws, odds, Probability::Upper)
}
