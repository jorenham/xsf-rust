//! Associated Legendre functions, translated into pure Rust from `xsf/cpu/specfun/specfun.h`
//! (scipy/xsf@3077117).

use core::f64::consts::{E, PI};

use super::{SPECFUN_BIG, SPECFUN_BIG_LOG2, SPECFUN_INF, gamma2, psi_spec, specfun_convinf};
use crate::consts::{EPSILON_SQ, LN_EPSILON, MIN_SUBNORMAL_EXP};
use crate::ext::{
    HYP2F1_RECUR_MAXITER, HYP2F1_RECUR_TOL, exp_rounded, hyp2f1_recur, legendre_pair_dd,
    legendre_seeds_dd, ln_dd, ln_gamma,
};
use crate::utils::{neg_if_odd, neg_one_pow, pow2};
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, two_prod};
use crate::xsf::phase::{Quadrant, reduce_radians_dd};
use crate::xsf::tools::int_x86;

/// The relative tolerance of the series in `lpmv0`
const LPMV0_EPS: f64 = 1e-14;
const LPMV0_MAX_TERMS: u32 = 100;
const LPMV0_SERIES_MAX_TERMS: u32 = 1000;
const LPMV0_SERIES_X: f64 = -0.35;
// Near -1, where the relative roundoff bound EPSILON / (1 + x) of 1 - x*x exceeds LPMV0_EPS
const LPMV0_NEAR_X: f64 = -1.0 + f64::EPSILON / LPMV0_EPS;

pub(crate) fn lpmns(m: i32, n: i32, x: f64, pm: &mut [f64], pd: &mut [f64]) -> i32 {
    // ========================================================
    // Purpose: Compute associated Legendre functions Pmn(x)
    //          and Pmn'(x) for a given order
    // Input :  x --- Argument of Pmn(x)
    //          m --- Order of Pmn(x),  m = 0,1,2,...,n
    //          n --- Degree of Pmn(x), n = 0,1,2,...,N
    // Output:  PM(n) --- Pmn(x)
    //          PD(n) --- Pmn'(x)
    // Unlike in xsf, multiply both by 2^k for the returned k, which is 0 for x > 1.
    // ========================================================

    // NOTE: this indexes out of bounds when m + 1 > n with an `n + 1`-element buffer. ferrers_sum
    // avoids it. For nonnegative c, rmn2sp passes n >= m + 50, in xsf into 252-element buffers,
    // which overflow if n > 251, e.g. for prolate_radial2_nocv(2, 200, 1, 1.5).
    for k in 0..=n {
        pm[k as usize] = 0.0;
        pd[k as usize] = 0.0;
    }

    // Unlike in xsf, omit the endpoints and the Ferrers phase. aswfa needs phase-free values for
    // |x| < 1 and rmn2sp only passes x > 1.
    // Also unlike in xsf, keep the digits of x - 1 next to x = 1.
    let xs = (x - 1.0) * (x + 1.0);
    let root = xs.abs().sqrt();
    let mut exponent = 0;
    let mut pm0 = 1.0;
    let mut pmk = pm0;
    for k in 1..=m {
        pmk = (2.0 * f64::from(k) - 1.0) * root * pm0;
        // Unlike in xsf, keep the product in range for the Ferrers functions.
        if x < 1.0 && !(pow2(-960)..pow2(512)).contains(&pmk) {
            let shift = if pmk < 1.0 { 128 } else { -128 };
            pmk *= pow2(shift);
            exponent -= shift;
        }
        pm0 = pmk;
    }
    pm[m as usize] = pmk;
    // Unlike in xsf, keep the digits next to x = 1 for large n. (1 - x is exact from x = 1/2)
    if x >= 0.5 {
        lpmns_by_differences(m, n, x, pm, pd);
        return exponent;
    }
    let mut pm1 = (2.0 * f64::from(m) + 1.0) * x * pm0;
    pm[(m + 1) as usize] = pm1;
    for k in m + 2..=n {
        let pm2 = ((2.0 * f64::from(k) - 1.0) * x * pm1 - (f64::from(k + m) - 1.0) * pmk)
            / f64::from(k - m);
        pm[k as usize] = pm2;
        pmk = pm1;
        pm1 = pm2;
    }

    pd[0] = ((1.0 - f64::from(m)) * pm[1] - x * pm[0]) / xs;
    for k in 1..=n {
        pd[k as usize] =
            (f64::from(k) * x * pm[k as usize] - f64::from(k + m) * pm[(k - 1) as usize]) / xs;
    }
    exponent
}

/// The rest of `lpmns` from `pm[m]`, for x >= 1/2. The recurrence in degree (DLMF 14.10.3) has the
/// solution (k + m)! / (k - m)! at x = 1. Take it out of `pm[k]`, and sum the differences of what
/// remains, which are proportional to 1 - x.
fn lpmns_by_differences(m: i32, n: i32, x: f64, pm: &mut [f64], pd: &mut [f64]) {
    let u = 1.0 - x;
    let xs = (x - 1.0) * (x + 1.0);
    let mut diff = 0.0;
    for k in m..=n {
        let p = pm[k as usize];
        let lower = f64::from(k - m);
        pd[k as usize] = ((f64::from(m) - f64::from(k) * u) * p + lower * diff) / xs;
        if k < n {
            diff = (lower * diff - f64::from(2 * k + 1) * u * p) / (lower + 1.0);
            pm[(k + 1) as usize] = f64::from(k + m + 1) / (lower + 1.0) * p + diff;
        }
    }
}

pub(crate) fn lpmv(x: f64, m: i32, v: f64) -> f64 {
    // =======================================================
    // Purpose: Compute the associated Legendre function
    //          Pmv(x) with an integer order and an arbitrary
    //          degree v, using recursion for large degrees
    // Input :  x   --- Argument of Pm(x)  ( -1 ≤ x ≤ 1 )
    //          m   --- Order of Pmv(x)
    //          v   --- Degree of Pmv(x)
    // Output:  PMV --- Pmv(x)
    // Routine called:  LPMV0
    // =======================================================

    // The old factorial product fits at 170! and overflows at 171!.
    const MIN_SCALED_ORDER: i32 = 85;
    // At m = 33 the normalization in lpmv0 still fits even for √(1-x²) = 2^-26.
    const MIN_UNDERFLOW_ORDER: i32 = 34;
    // Significand bits budgeted per step in order.
    const ORDER_BITS: i32 = 4;
    const SHORT_ORDER: i32 = f64::MANTISSA_DIGITS.cast_signed() / ORDER_BITS;
    // In the factorial branch (n+3/2) sin θ > 23, so coefficient ratios up to k = m are at most
    // m²/(46k). The absolute sum is bounded by exp(m²/46), below LPMV0_EPS / ε through m = 13.
    const ENDPOINT_MAX_ORDER: i32 = 13;
    const TAIL_TERMS: u32 = LPMV0_MAX_TERMS / 2;

    // Whether `sum` loses more than the tolerance of lpmv0 to a term of size `term`.
    let cancels = |sum: f64, term: f64| sum.abs() * (LPMV0_EPS / f64::EPSILON) < term.abs();

    let mut pmv;
    if (x == -1.0) && (v != f64::from(v as i32)) {
        if m == 0 {
            let vs = (v * PI).sin() / (v * PI);
            pmv = if vs > 0.0 { -SPECFUN_INF } else { SPECFUN_INF };
        } else {
            pmv = SPECFUN_INF;
        }
        return specfun_convinf(pmv);
    }
    let mut vx = v;
    let mut mx = m;
    // DLMF 14.9.5
    if v < 0.0 {
        vx = -vx - 1.0;
    }
    let mut neg_m = 0;
    if m < 0 {
        if ((vx + f64::from(m) + 1.0) > 0.0) || (vx != f64::from(vx as i32)) {
            neg_m = 1;
            // Unlike in xsf, NaN for m = INT_MIN, where `-m` overflows
            if m == i32::MIN {
                return f64::NAN;
            }
            mx = -m;
        } else {
            // Unlike in xsf, expand the terminating Ferrers polynomial about x = -1.
            return lpmv_negative_order(x, -f64::from(m), vx);
        }
    }
    // NOTE: `(int)vx` is UB for vx >= 2^31 (see `int_x86`), so lpmv0 is called directly (instead
    // of up-recursion with ~2^31 steps).
    let nv = int_x86(vx);
    let v0 = vx - f64::from(nv);
    // Near the origin, successive Taylor terms of the polynomial factor
    // shrink by at least half when |x|(v+1) <= 1, excluding other roots.
    let linear_seed = v0 == 0.0 && (vx == f64::from(mx) + 1.0 || x.abs() * (vx + 1.0) <= 1.0);
    // Unlike in xsf, round subnormal odd values once using the integer origin slope.
    if linear_seed
        && x.is_subnormal()
        && nv > mx
        && (nv - mx) % 2 == 1
        && let Some(value) = lpmv_origin_subnormal(x, m, nv)
    {
        return value;
    }
    // Unlike in xsf, return the exact zero for an integer degree below a positive order (DLMF
    // 14.7.10), where the normalization in lpmv0 can overflow. Its sign is (-1)^(m-1). Test v
    // itself, as vx = -v-1 rounds to -1 for tiny v < 0.
    if v.fract() == 0.0 && vx < f64::from(m) && x.abs() <= 1.0 {
        return neg_if_odd(m, -0.0);
    }
    let order = f64::from(mx);
    let excess = vx - order;
    let k = f64::from(TAIL_TERMS);
    let slow_tail = (1.0 - x) * (k + order) > k;
    // Unlike in xsf, step up in order when singular degree seeds can swamp the regular part. At the
    // endpoint series cutoff x = -7/8 their power ratio ((1-x)/(1+x))^m is 15^m. Budget four bits
    // per order and allow for cancellation near integral degree.
    if (1..f64::MAX_EXP - 1).contains(&m) && v.fract() != 0.0 && vx <= HYP2F1_RECUR_MAXITER {
        let distance = (vx - vx.round()).abs();
        let near_integer = distance <= vx * f64::EPSILON.sqrt();
        let amplified = distance <= LPMV0_EPS * pow2(ORDER_BITS * m.min(SHORT_ORDER));
        if (-1.0..0.0).contains(&x) && vx >= f64::EPSILON.sqrt() && (amplified || near_integer) {
            return lpmv_by_order(x, m, vx);
        }
        // Unlike in xsf, scale where the normalization can leave range or lose half the bits in
        // (1-x*x)^(m/2). Bound the sums by (2/(1+x))^(m+1), with base <= 2 or < 4.
        let near_one = 1.0 - x <= order * f64::EPSILON.sqrt()
            || (m >= MIN_UNDERFLOW_ORDER && x > -LPMV0_NEAR_X);
        if (0.0..=1.0).contains(&x) && (m >= MIN_SCALED_ORDER || near_integer || near_one) {
            // Keep v below order to avoid rounding -v-1 near zero.
            return lpmv_series(x, m, if excess < 0.0 { v } else { vx });
        }
        // Unlike in xsf, sum below order to a geometric tail bound if the last 50 terms may not
        // halve each step or x is so close to 1 that 1 - x*x loses precision.
        if m < f64::MAX_EXP / 2
            && excess < 0.0
            && (LPMV0_SERIES_X..1.0).contains(&x)
            && (slow_tail || x > -LPMV0_NEAR_X)
        {
            return lpmv_series(x, m, v);
        }
    }
    // 170! is the largest finite factorial.
    let sum = vx + order;
    let gamma_overflow =
        m < 0 && nv >= 0 && x.abs() <= 1.0 && sum > 170.0 && gamma2(sum + 1.0).is_infinite();
    // Unlike in xsf, recur in degree at order zero on the left. There the upward degree recurrence
    // at order m amplifies the roundoff of its seeds, whose series can also stop at the term cap.
    let left = mx > 0 && (-1.0..0.0).contains(&x);
    // Unlike in xsf, also step directly to negative orders when Γ(v + |m| + 1) overflows.
    if (left || gamma_overflow) && v0 != 0.0 && vx <= HYP2F1_RECUR_MAXITER {
        let s2 = 1.0 - x * x;
        // DLMF 14.10.1 has complex roots for m² < v(v+1)(1-x²). Beyond that, its root ratio stays
        // below 16, so budget four bits per step of the extra significand.
        let short = mx <= SHORT_ORDER && order * order < 4.0 * excess * (sum + 1.0) * s2;
        // Toward negative orders on the left, P_v^μ(x) dominates the other solution (-1)^μ
        // P_v^μ(-x), by about ((1-x)/(1+x))^-μ as μ tends to -∞ at fixed v and x (DLMF 14.3.1).
        let dominant = left && m < 0 && order <= HYP2F1_RECUR_MAXITER;
        if dominant || short || order * order < vx * (vx + 1.0) * s2 {
            return lpmv_by_order(x, m, vx);
        }
    }
    // Unlike in xsf, evaluate the remaining negative orders directly when Γ(v + |m| + 1) overflows.
    if gamma_overflow {
        if v0 == 0.0 {
            return crate::assoc_legendre_p(nv, m, x);
        }
        if x == 1.0 {
            return 0.0;
        }
        // DLMF 14.3.1. Keep the power and factorial in the scale of the hypergeometric sum.
        let ratio = (Dd::ONE - x) / (Dd::ONE + x);
        // Pfaff (DLMF 15.8.1) avoids relative error up to ε/(1+x) in 1 - (1-x)/2 near -1.
        // Use the same rounded ratio in the transformed power and the sum.
        let (b, z, shift) = if x < LPMV0_NEAR_X {
            (Dd::new(order) - vx, -ratio.hi, ln_dd(Dd::ONE + ratio.hi) * vx)
        } else {
            (Dd::ONE + vx, 0.5 * (1.0 - x), Dd::ZERO)
        };
        let power = ln_dd(ratio) * (0.5 * order);
        let factorial = ln_gamma(order + 1.0).expect("positive integer").0;
        return hyp2f1_recur(-vx, b, order + 1.0, z)
            .map(|y| y.mul_exp(power - factorial - shift).to_f64())
            .filter(|&(_, err)| err <= HYP2F1_RECUR_TOL)
            .map_or(f64::NAN, |(value, _)| value);
    }
    // Unlike in xsf, sum to a tail bound for negative orders too when the last 50 terms may not
    // halve. Reflection (DLMF 14.9.3) cancels the gamma ratio in DLMF 14.3.4.
    if m < 0 && excess < 0.0 && x >= 0.0 && slow_tail {
        return lpmv_sum_negative_order(x, mx, v);
    }
    // Unlike in xsf, factor the first quadratic and cubic above the diagonal
    // from the Ferrers Rodrigues formula (DLMF 14.7.10).
    let cubic = excess == 3.0 && !linear_seed;
    if (excess == 2.0 || cubic) && (0..MIN_SCALED_ORDER).contains(&m) && x.abs() < 1.0 {
        let linear = 2.0 * order + 1.0;
        let (coefficient, constant, weight) = if cubic {
            (linear + 4.0, 3.0, linear * (linear + 2.0) / 6.0)
        } else {
            (linear + 2.0, 1.0, 0.5 * linear)
        };
        let square = x * x;
        let factor =
            coefficient.mul_add(x.mul_add(x, -square), coefficient.mul_add(square, -constant));
        // Use the diagonal recurrence from lpmns, with its sign in the initial value.
        let xq = (-x).mul_add(x, 1.0).sqrt();
        let value = (1..=m).fold(neg_one_pow(m) * weight * factor, |value, j| {
            value * ((2.0 * f64::from(j) - 1.0) * xq)
        });
        return specfun_convinf(if cubic { value * x } else { value });
    }
    // Unlike in xsf, use the scaled diagonal when the old factorial product overflows.
    if m >= MIN_SCALED_ORDER && v0 == 0.0 && nv >= m.max(MIN_SCALED_ORDER + 1) && x.abs() < 1.0 {
        return lpmv_scaled_integer(x, m, nv - m);
    }
    // Unlike in xsf, repeat fractional degrees in double-double next to their roots.
    let can_repeat = v0 != 0.0 && excess > 0.0 && vx <= HYP2F1_RECUR_MAXITER && x.abs() < 1.0;
    let series_cancels = |sum| can_repeat && cancels(sum, lpmv_first_term(x, mx, vx));
    if (nv > 2) && (nv > mx) {
        // Reserve half the term budget to lose two significands, plus two small terms.
        const BITS: u32 = (2 * f64::MANTISSA_DIGITS).div_ceil(TAIL_TERMS - 2);
        const RATIO: f64 = 1.0 / (1_u32 << BITS) as f64;
        // Unlike in xsf, expand at the nearer endpoint when the polynomial's log derivative there,
        // (n-m)(n+m+1)/(2m+2), amplifies ε beyond the tolerance (DLMF 14.3.4, 14.7.17).
        if v0 == 0.0
            && (0..=ENDPOINT_MAX_ORDER).contains(&m)
            && (-LPMV0_NEAR_X..1.0).contains(&x.abs())
            && excess * (sum + 1.0) * f64::EPSILON > (2.0 * order + 2.0) * LPMV0_EPS
            && let Some(y) = lpmv_endpoint(x.abs(), m, vx)
        {
            return if x < 0.0 { neg_one_pow(nv - m) * y } else { y };
        }
        // Unlike in xsf, use the integer recurrence where the separate seed normalization
        // (√(1-x²)/2)^m / m! underflows before multiplication by (2m)! (DLMF 14.7.10).
        if v0 == 0.0
            && mx >= MIN_UNDERFLOW_ORDER
            && x.abs() < 1.0
            && (0.5 * ((1.0 - x) * (1.0 + x)).sqrt()).powi(mx)
                < f64::MIN_POSITIVE * gamma2(order + 1.0)
        {
            return crate::assoc_legendre_p(nv, m, x);
        }
        // Unlike in xsf, use the endpoint expansion if its tail has room to decay.
        if x <= -1.0 + RATIO && v0 != 0.0 && excess >= 2.0 && x > -1.0 {
            let distance = 1.0 + x;
            let step = order + 1.0;
            let a = k + order;
            let fits = if x < LPMV0_NEAR_X {
                distance * order <= 1.0
            } else {
                // Bound both signs of the regular coefficient ratios by RATIO from k onward.
                order <= k && distance * (vx * (vx + 1.0) - a * (a - 1.0)) <= 2.0 * RATIO * k * a
            };
            // Bound the regular 2F1 term ratios by 1/2 from k = 2(m + 1), before log/ψ weighting.
            if fits && 0.5 * distance * vx * (vx + 1.0) <= step * (step + order) {
                // Unlike in xsf, try the endpoint series at the requested degree.
                let endpoint = lpmv0::<true>(vx, mx, x, false, false);
                if series_cancels(endpoint) {
                    return lpmv_by_order(x, m, vx);
                }
                if endpoint.is_finite() && (neg_m == 0 || endpoint.abs() < SPECFUN_INF) {
                    return lpmv_finish(endpoint, neg_m, mx, vx);
                }
            }
        }
        let seed = |degree| lpmv0::<false>(degree, mx, x, linear_seed, false);
        // Up-recursion on degree, AMS 8.5.3 / DLMF 14.10.3
        let mut p0 = seed(v0 + f64::from(mx));
        let mut p1 = seed(v0 + f64::from(mx) + 1.0);
        pmv = p1;
        // NOTE: `mx + 2` overflows for mx = INT_MAX - 1 (with nv = INT_MAX), where the loop is
        // empty here. In C++, `j <= nv` with nv = INT_MAX can never be false (UB on `j++`), but
        // g++ -O2 terminates the loop like the Rust range does.
        for j in mx.saturating_add(2)..=nv {
            pmv = ((2.0 * (v0 + f64::from(j)) - 1.0) * x * p1
                - (v0 + f64::from(j) - 1.0 + f64::from(mx)) * p0)
                / (v0 + f64::from(j) - f64::from(mx));
            p0 = p1;
            p1 = pmv;
        }
        // Unlike in xsf, repeat in double-double where the last step cancels, e.g. near a nonzero
        // root.
        let lead = (2.0 * vx - 1.0) * p0;
        if v0 == 0.0 && excess >= 2.0 && x.abs() < 1.0 && cancels(pmv * excess, lead * x) {
            pmv = lpmv_scaled_integer(x, mx, nv - mx);
        }
        if can_repeat && cancels(pmv * excess, lead) {
            return lpmv_by_order(x, m, vx);
        }
    } else {
        pmv = lpmv0::<false>(vx, mx, x, linear_seed, m >= MIN_UNDERFLOW_ORDER);
        if series_cancels(pmv) {
            return lpmv_by_order(x, m, vx);
        }
        // Unlike in xsf, retry below order where the separate normalization in lpmv0 overflows
        // although the value can be finite (DLMF 14.3.1).
        if !pmv.is_finite()
            && excess < 0.0
            && x.abs() <= 1.0
            && let Some(p) = lpmv_below_order(x, m, v, vx)
        {
            return p;
        }
    }
    lpmv_finish(pmv, neg_m, mx, vx)
}

/// Integer degrees near x = 1. Keep short recurrences when expanding would cost more.
fn lpmv_endpoint(x: f64, m: i32, n: f64) -> Option<f64> {
    let order = f64::from(m);
    let t = (2.0 * (1.0 - x) * n * (n + 1.0)).sqrt();
    let z = Dd::new(x);
    // Budget two operations per degree step after the seeds in either expansion.
    let budget = 2.0 * (n - order - 1.0);
    // The absolute Taylor terms sum to at most exp(t). Balance ε² exp(t) against the least term of
    // the factorial expansion, of order exp(-2t).
    if t < -2.0 * LN_EPSILON / 3.0 {
        // Allow up to four error-free products and one corrected division per term and per order.
        // Computing √(1-x²) takes seven products, three scalar divisions and a square root.
        let setup = if m == 0 { 0.0 } else { 7.0 + 3.0 + 1.0 };
        // Bound term k by (et/(2k))^(2k) using k! >= (k/e)^k.
        let k = ((budget - setup) / 5.0).floor() - order;
        if k <= 0.0 || 2.0 * k * (2.0 * k / (E * t)).ln() < -LN_EPSILON {
            return None;
        }
        // Integer shifts and their product are exact in binary64 for n(n+1) <= 2^53.
        let factor = |a: f64, d| {
            if n * (n + 1.0) <= 2.0 / f64::EPSILON {
                Dd::new((a - 1.0 - n) * (n + a)).quick_div(Dd::new(d))
            } else {
                lpmv_factor(Dd::new(n), a, d)
            }
        };
        // After the peak the alternating terms decrease to zero.
        let w = Dd::new(0.5 * (1.0 - x));
        let (mut sum, mut term, mut mass) = (Dd::ONE, Dd::ONE, 1.0);
        for j in (1..=n as i32 - m).map(f64::from) {
            let a = order + j;
            term = term * (w * factor(a, j * a));
            mass += term.hi.abs();
            sum = sum + term;
            if term.hi.abs() <= f64::EPSILON * sum.hi.abs() / 4.0 {
                break;
            }
        }
        if sum.hi.abs() <= f64::EPSILON * t * mass {
            return None;
        }
        if m == 0 {
            return Some(sum.hi);
        }
        let s = (1.0 - z * z).sqrt().mul_pwr2(0.5);
        return Some(
            (1..=m)
                .map(f64::from)
                .fold(sum, |p, j| p * (s * factor(j, j)))
                .hi,
        );
    }

    // Allow six error-free products and one corrected division per factorial term up to the cap,
    // plus one product per order in the prefactor.
    if 7.0 * f64::from(f64::MANTISSA_DIGITS) + order > budget {
        return None;
    }
    // Unlike in xsf, use the factorial expansion for order -m, reflected by DLMF 14.9.3. Nemes and
    // Olde Daalhuis, Theorem 4.2 (arXiv:1905.07204), Eqs. (4.6), (4.8).
    let s = (1.0 - z * z).sqrt();
    let phase = s.atan2(z) * (n + 0.5) + Dd::FRAC_PI_2 * (order - 0.5);
    let (angle, quadrant) = reduce_radians_dd(phase.hi);
    let (cos, sin) = Quadrant::from_index(quadrant as u64).cos_sin_dd(angle + phase.lo);
    // Generate cos(phase + k(θ - π/2)) by the cosine addition formula.
    let (mut prev, mut cur) = (cos, s * cos + z * sin);
    let mut sum = cos;
    let mut term = Dd::ONE;
    for k in (1..=f64::MANTISSA_DIGITS).map(f64::from) {
        let factor = (k - 0.5).powi(2) - order * order;
        term = term * Dd::new(factor).quick_div(s * (2.0 * k * (n + 0.5 + k)));
        if k >= order && term.hi.abs() < f64::EPSILON * x * sum.hi.abs() / 4.0 {
            // Γ(n+1)/Γ(n+3/2) about r = n+3/4 (DLMF 5.11.8). Here r > 110 and the next relative
            // term 180323/(2^27 r^8) is below 7e-20.
            let r = n + 0.75;
            let u = 1.0 / (r * r);
            let corr = u * (-1.0 / 64.0 + u * (21.0 / 8192.0 - u * (671.0 / 524288.0)));
            let scaled = (1..=m).fold(sum * (Dd::ONE + corr), |p, j| p * Dd::new(n + f64::from(j)));
            return Some(scaled.quick_div((Dd::FRAC_PI_2 * s * r).sqrt()).hi);
        }
        sum = sum + term * cur;
        (prev, cur) = (cur, (s * cur).mul_pwr2(2.0) - prev);
    }
    None
}

/// Ratio of the degree factors in DLMF 14.3.4 and 15.2.1.
fn lpmv_factor(v: Dd, a: f64, d: f64) -> Dd {
    ((a - 1.0 - v) * (v + a)).quick_div(Dd::new(d))
}

/// Hypergeometric sum in DLMF 14.3.4 and 15.2.1, positive for `-m-1 < v < m`.
fn lpmv_sum(x: Dd, m: i32, v: Dd) -> Dd {
    let w = (1.0 - x).mul_pwr2(0.5);
    let vv = v.hi * (v.hi + 1.0);
    let (mut term, mut sum, mut k) = (Dd::ONE, Dd::ONE, 0.0);
    loop {
        k += 1.0;
        let a = f64::from(m) + k;
        term = term * (w * lpmv_factor(v, a, k * a));
        sum = sum + term;
        // |(a-1-v)(a+v)| <= max(a², v(v+1)), so all subsequent term ratios are at most rho.
        let rho = w.hi * a.max(vv / a) / k;
        if term.hi.abs() * rho <= EPSILON_SQ * sum.hi.abs() * (1.0 - rho) {
            return sum;
        }
    }
}

/// `P_v^m(x)` for a degree `v` with `vx = max(v, -v-1) < |m|` and `|x| <= 1`, by a scaled method
/// where one applies.
fn lpmv_below_order(x: f64, m: i32, v: f64, vx: f64) -> Option<f64> {
    match (m < 0, x >= 0.0) {
        // Its sum is at most 2^(|m|+1), and `lpmv` returned earlier if v + |m| is far above 170.
        (true, right) => right.then(|| lpmv_sum_negative_order(x, -m, v)),
        // Of the equal degrees v and -v-1, the larger one keeps the digits of a tiny v.
        (false, false) => (vx <= HYP2F1_RECUR_MAXITER).then(|| lpmv_by_order(x, m, v.max(vx))),
        (false, true) => {
            // Here lpmv_series only calls lpmv_sum, whose terms are positive and add up to at most
            // (2/(1+x))^(m+1), as (m-v+j)(m+v+1+j) <= (m+1+j)^2. It needs a finite sum to stop.
            let log2_bound = (f64::from(m) + 1.0) * (2.0 / (1.0 + x)).log2();
            (log2_bound < f64::from(f64::MAX_EXP - 1)).then(|| lpmv_series(x, m, v))
        },
    }
}

/// `P_v^-m(x)` for `-m-1 < v < m` and `x >= 0`, without the gamma ratio of DLMF 14.9.3.
fn lpmv_sum_negative_order(x: f64, m: i32, v: f64) -> f64 {
    let x = Dd::new(x);
    let s = (1.0 - x * x).sqrt().mul_pwr2(0.5);
    let mut p = lpmv_sum(x, m, Dd::new(v));
    let mut exponent = 0;
    for j in 1..=m {
        exponent += ferrers_rescale([&mut p]);
        p = p * s / f64::from(j);
    }
    p.ldexp_rounded(exponent)
}

/// Series near `x = 1` or for `-m-1 < v < m`, else degree recurrence from two series below order
/// (DLMF 14.3.4).
fn lpmv_series(x: f64, m: i32, v: f64) -> f64 {
    // Unlike in xsf, take the zero in DLMF 14.3.4 before the gamma ratio can overflow.
    if x == 1.0 {
        return 0.0;
    }
    let (x, v) = (Dd::new(x), Dd::new(v));
    let order = f64::from(m);
    let mut exponent = 0;
    // Sum directly if the term ratio bound in lpmv_sum is at most 1/2 from the first term.
    let first = 0.5 * (1.0 - x.hi) * (order + 1.0).max(v.hi * (v.hi + 1.0) / (order + 1.0));
    let sum = if v.hi < order || first <= 0.5 {
        lpmv_sum(x, m, v)
    } else {
        // Unlike in xsf, divide out the gamma ratio and power in DLMF 14.10.3 before recurring.
        let seed = v.hi.fract() + order;
        let mut p = lpmv_sum(x, m, Dd::new(seed - 2.0));
        let mut q = lpmv_sum(x, m, Dd::new(seed - 1.0));
        for j in (0..=v.hi as i32 - m).rev() {
            let n = v - f64::from(j);
            (p, q) = (q, ((2.0 * n - 1.0) * x * q - (n - 1.0 - order) * p) / (n + order));
            exponent += ferrers_rescale([&mut p, &mut q]);
        }
        q
    };
    let s = (1.0 - x * x).sqrt().mul_pwr2(0.5);
    // Unlike in xsf, scale the gamma ratio with the power. The first factor can be subnormal.
    let (a, shift) = lpmv_factor(v, 1.0, 1.0).frexp();
    let mut p = sum * s * a;
    for j in (2..=m).map(f64::from) {
        exponent += ferrers_rescale([&mut p]);
        p = p * s * lpmv_factor(v, j, j);
    }
    p.ldexp_rounded(exponent + shift)
}

/// The size of the first term of `P_v^m(x)` in DLMF 14.3.4.
fn lpmv_first_term(x: f64, m: i32, v: f64) -> f64 {
    let s = 0.5 * ((1.0 - x) * (1.0 + x)).sqrt();
    (1..=m)
        .map(f64::from)
        .fold(1.0, |p, j| p * s * (v + j) * (v - j + 1.0) / j)
}

/// Recur from order zero using DLMF 14.10.4-5, 14.9.3 and 14.10.1.
fn lpmv_by_order(x: f64, m: i32, v: f64) -> f64 {
    let x = Dd::new(x);
    let (w, t) = ((1.0 - x) * 0.5, (x + 1.0) * 0.5);
    let s = (1.0 - x * x).sqrt();
    // Unlike in xsf, start below degree one from the next degree.
    let (mut p, mut q) = if v < 1.0 {
        let (p, delta) = legendre_seeds_dd(v, w, t);
        let q = if m > 0 {
            (Dd::ONE + v) * delta / s
        } else {
            -delta / s / v
        };
        (p, q)
    } else {
        let (prev, p) = legendre_pair_dd(v, x, w, t);
        let slope = (x * p - prev) / s;
        let v = Dd::new(v);
        let q = if m > 0 { v * slope } else { -slope / (v + 1.0) };
        (p, q)
    };
    let v = Dd::new(v);
    let t = -2.0 * x / s;
    let mut exponent = 0;
    for j in 1..m.abs() {
        let k = f64::from(j * m.signum());
        let a = t * k * q;
        let b = (v + k) * (v - k + 1.0);
        (p, q) = (q, if m > 0 { a - b * p } else { (a - p) / b });
        // Unlike in xsf, keep the orders scaled through overflow and underflow.
        exponent += ferrers_rescale([&mut p, &mut q]);
    }
    if m == 0 {
        p.hi
    } else {
        q.ldexp_rounded(exponent)
    }
}

#[inline]
fn lpmv_finish(mut pmv: f64, neg_m: i32, mx: i32, vx: f64) -> f64 {
    if (neg_m != 0) && pmv.is_finite() {
        // DLMF 14.9.3
        let g1 = gamma2(vx - f64::from(mx) + 1.0);
        // Unlike in xsf (scipy/xsf#662), an infinite g2 is not divided out factor by factor, as the
        // scaled paths of lpmv cover it.
        let g2 = gamma2(vx + f64::from(mx) + 1.0);
        pmv = pmv * g1 / g2 * neg_one_pow(mx);
    }
    specfun_convinf(pmv)
}

/// The Ferrers function `P_n^-k(x)` for an integer degree `0 <= n < k` (DLMF 14.3.1).
fn lpmv_negative_order(x: f64, k: f64, n: f64) -> f64 {
    if n < 0.0 || !(-1.0..=1.0).contains(&x) {
        return f64::NAN;
    }
    if x.abs() == 1.0 {
        return if x < 0.0 { f64::INFINITY } else { 0.0 };
    }
    // The Euler integral bounds the 2F1 in DLMF 14.3.1 by 1. For k(1+x) >= 1,
    // P ≤ (e √(2/k))^k < 2^-1075 at k ≥ 512. Otherwise the term ratios
    // below are <= k(1+x)/j < 1/j for these orders.
    if k >= 512.0 && k * (1.0 + x) >= 1.0 {
        return 0.0;
    }
    let u = (Dd::new(x) + 1.0) * 0.5;
    // Taylor expansion at z = 1 and Chu-Vandermonde give the positive polynomial
    // F(-n,n+1;1-k;u) times Γ(k) / (Γ(k-n) Γ(k+n+1)).
    let mut term = Dd::ONE;
    let mut sum = term;
    for j in 1..=n as i32 {
        let j = f64::from(j);
        term = term * (u * (n - j + 1.0) / (k - j) * (n + j) / j);
        sum = sum + term;
        if term.hi <= EPSILON_SQ * sum.hi {
            break;
        }
    }
    // Factorials through 22! are exact in binary64.
    let log_gamma = |a| {
        if a <= 23.0 {
            ln_dd(crate::xsf::cephes::gamma(a))
        } else {
            ln_gamma(a).expect("`a` is a finite integer above 23").0
        }
    };
    let power = ln_dd((1.0 - u) / u) * (0.5 * k);
    exp_rounded(power + log_gamma(k) - log_gamma(k - n) - log_gamma(k + n + 1.0) + ln_dd(sum))
}

/// Keep a product or a recurrence pair in range and return the binary exponent removed.
fn ferrers_rescale<const N: usize>(values: [&mut Dd; N]) -> i32 {
    let peak = values.iter().map(|v| v.hi.abs()).fold(0.0, f64::max);
    let shift = if peak > SPECFUN_BIG {
        SPECFUN_BIG_LOG2
    } else if peak < 1.0 / SPECFUN_BIG {
        -SPECFUN_BIG_LOG2
    } else {
        return 0;
    };
    for value in values {
        *value = value.ldexp(-shift);
    }
    shift
}

#[cold]
fn lpmv_scaled_integer(x: f64, m: i32, gap: i32) -> f64 {
    let odd = gap % 2 == 1;
    if x == 0.0 && odd {
        // The odd Ferrers member has this slope sign at zero (DLMF 14.5.2).
        return neg_one_pow(m + (gap - 1) / 2) * x;
    }

    let xx = Dd::new(x);
    let square = xx * xx;
    let xq = (1.0 - square).sqrt();
    // DLMF 14.7.10 gives the diagonal factor (-1)^m (2m - 1)!! (1 - x²)^(m/2).
    let mut diagonal = Dd::new(neg_one_pow(m));
    let mut exponent = 0_i64;
    for j in 1..=m {
        diagonal = diagonal * (xq * (2.0 * f64::from(j) - 1.0));
        exponent += i64::from(ferrers_rescale([&mut diagonal]));
    }

    // In the upward recurrence (DLMF 14.10.3), defer the factor x in odd members
    // (DLMF 14.7.17) until the final rescaling.
    let ([_, mut p1], shift) = ferrers_degree_pair(square, m, gap, diagonal);
    exponent += shift;
    if odd {
        let (mantissa, shift) = xx.frexp();
        p1 = p1 * mantissa;
        exponent += i64::from(shift);
    }
    let scale = i32::try_from(exponent.clamp(-4096, 4096)).unwrap();
    let rounded = p1.ldexp(scale).hi;
    if rounded.abs() <= f64::MIN_POSITIVE {
        p1.ldexp(scale - MIN_SUBNORMAL_EXP).round_subnormal_units()
    } else {
        rounded
    }
}

/// The members of degrees `m + gap - 1` and `m + gap` of the upward recurrence (DLMF 14.10.3)
/// from `diagonal` at degree `m` (returned twice for `gap == 0`), for `square` = x^2, and the
/// binary exponent of their common scale. Odd members relative to degree `m` omit the factor x.
fn ferrers_degree_pair(square: Dd, m: i32, gap: i32, diagonal: Dd) -> ([Dd; 2], i64) {
    let mut p0 = diagonal;
    let mut p1 = if gap == 0 {
        diagonal
    } else {
        diagonal * (2.0 * f64::from(m) + 1.0)
    };
    let mut exponent = 0;
    for k in 2..=gap {
        let j = f64::from(m + k);
        let previous = if k % 2 == 0 { p1 * square } else { p1 };
        let next = (previous * (2.0 * j - 1.0) - p0 * (j - 1.0 + f64::from(m))) / f64::from(k);
        p0 = p1;
        p1 = next;
        if p0.hi.abs().max(p1.hi.abs()) > SPECFUN_BIG {
            p0 = p0.ldexp(-SPECFUN_BIG_LOG2);
            p1 = p1.ldexp(-SPECFUN_BIG_LOG2);
            exponent += i64::from(SPECFUN_BIG_LOG2);
        }
    }
    ([p0, p1], exponent)
}

/// `P_n^m(x)` over `(2n - 1) x P_(n-1)^m(x) / (n - m)`, the leading term of its upward recurrence
/// (DLMF 14.10.3), for `0 <= m <= n - 2`. Each normalization and the order `-m` give this ratio.
#[cold]
pub(crate) fn lpmv_degree_step_ratio(x: Dd, m: i32, n: i32) -> f64 {
    let square = x * x;
    let gap = n - m;
    let ([p0, p1], _) = ferrers_degree_pair(square, m, gap, Dd::ONE);
    // x P_(n-1)^m, over x where P_n^m is the odd member
    let lead = if gap % 2 == 0 { p0 * square } else { p0 };
    (p1 * f64::from(gap) / (lead * (2.0 * f64::from(n) - 1.0))).hi
}

#[cold]
fn lpmv_origin_subnormal(x: f64, m: i32, n: i32) -> Option<f64> {
    // The slope grows with degree and starts at (2m + 1)!! > 2^52 for m >= 14.
    if m >= 14 {
        return None;
    }
    let (n, m) = (i64::from(n), i64::from(m));
    let phase = neg_one_pow(m + (n - m - 1) / 2) * x.signum();
    let (sum, gap) = (u128::try_from(n + m).ok()?, u128::try_from(n - m).ok()?);
    // DLMF 14.5.2 and 14.9.3 give the slope at zero, with magnitude (n + m)!! / (n - m - 1)!!.
    let numerator = (1..=sum)
        .step_by(2)
        .try_fold(u128::from(x.abs().to_bits()), u128::checked_mul)?;
    let denominator = (2..gap).step_by(2).try_fold(1, u128::checked_mul)?;
    // The odd Ferrers expansion (DLMF 14.3.11 and 14.3.14) gives a nonlinear correction
    // that decreases the magnitude if nonzero. Here it can only change rounding at a tie.
    let units = numerator / denominator + u128::from(numerator % denominator > denominator / 2);
    let units = u64::try_from(units).ok()?;
    (units <= f64::MIN_POSITIVE.to_bits()).then(|| f64::from_bits(units).copysign(phase))
}

fn lpmv0<const ENDPOINT: bool>(
    v: f64,
    m: i32,
    x: f64,
    linear_seed: bool,
    recover_diagonal: bool,
) -> f64 {
    // =======================================================
    // Purpose: Compute the associated Legendre function
    //          Pmv(x) with an integer order and an arbitrary
    //          nonnegative degree v
    // Input :  x   --- Argument of Pm(x)  ( -1 ≤ x ≤ 1 )
    //          m   --- Order of Pmv(x)
    //          v   --- Degree of Pmv(x)
    // Output:  PMV --- Pmv(x)
    // Routine called:  PSI_SPEC for computing Psi function
    // =======================================================

    // Unlike in xsf, the `int` products and sums that would overflow for large orders `m` (e.g.
    // `j * j` for m > 46340) are computed in `double`, which is exact where they don't overflow.
    // NOTE: `(int)v` is UB for v >= 2^31 (x86: INT_MIN; Rust saturates), see lpmv.

    let el = 0.5772156649015329;
    let eps = LPMV0_EPS;

    let nv = v as i32;
    let v0 = v - f64::from(nv);

    if x == -1.0 && v != f64::from(nv) {
        if m == 0 {
            return -SPECFUN_INF;
        }
        if m != 0 {
            return SPECFUN_INF;
        }
    }

    // j^2 - v^2. Unlike in xsf, factor it, as it cancels for v next to an integer.
    let sqr_diff = |j: f64| (j - v) * (j + v);
    let mut c0 = 1.0;
    if m != 0 {
        let mut rg = v * (v + f64::from(m));
        for j in 1..m {
            rg *= -sqr_diff(f64::from(j));
        }
        // Unlike in xsf, factor 1 - x*x near either endpoint.
        let xq = if ENDPOINT || (-LPMV0_NEAR_X..1.0).contains(&x.abs()) {
            ((1.0 - x) * (1.0 + x)).sqrt()
        } else {
            (1.0 - x * x).sqrt()
        };
        let mut r0 = 1.0;
        for j in 1..=m {
            r0 = 0.5 * r0 * xq / f64::from(j);
        }
        // Unlike in xsf, retry the integer diagonal when its separate normalization
        // underflows before multiplication by (2m)!.
        if recover_diagonal && r0 < f64::MIN_POSITIVE && v == f64::from(m) && x.abs() < 1.0 {
            return lpmv_scaled_integer(x, m, 0);
        }
        // Unlike in xsf (scipy/xsf#662), r0 and rg are not rescaled here, as lpmv has its own
        // scaled paths for large orders.
        c0 = r0 * rg;
    }

    if v0 == 0.0 {
        // DLMF 14.3.4, 14.7.17, 15.2.4
        // Unlike in xsf, use the exact linear factor directly or as a near-origin seed.
        if linear_seed && nv - m == 1 && c0.is_normal() {
            return -neg_one_pow(nv) * c0 * x;
        }
        let mut pmv = 1.0;
        let mut r = 1.0;
        for k in 1..=(nv - m) {
            r = 0.5
                * r
                * (-f64::from(nv) + f64::from(m) + f64::from(k) - 1.0)
                * (f64::from(nv) + f64::from(m) + f64::from(k))
                / (f64::from(k) * (f64::from(k) + f64::from(m)))
                * (1.0 + x);
            pmv += r;
        }
        neg_one_pow(nv) * c0 * pmv
    } else if x >= LPMV0_SERIES_X {
        // DLMF 14.3.4, 15.2.1
        let mut pmv = 1.0;
        let mut r = 1.0;
        for k in 1..=LPMV0_SERIES_MAX_TERMS {
            r = 0.5
                * r
                * (-v + f64::from(m) + f64::from(k) - 1.0)
                * (v + f64::from(m) + f64::from(k))
                / (f64::from(k) * (f64::from(m) + f64::from(k)))
                * (1.0 - x);
            pmv += r;
            if k > 12 && (r / pmv).abs() < eps {
                break;
            }
        }
        neg_one_pow(m) * c0 * pmv
    } else {
        // DLMF 14.3.5, 15.8.10
        // Unlike in xsf, reduce the endpoint phase before multiplying the degree by pi.
        let (vs, cot) = if ENDPOINT {
            (crate::sinpi(v) / PI, PI / (PI * (v - v.round())).tan())
        } else {
            ((v * PI).sin() / PI, PI / (PI * v).tan())
        };
        let mut pv0 = 0.0;
        if m != 0 {
            let qr = ((1.0 - x) / (1.0 + x)).sqrt();
            let mut r2 = 1.0;
            for j in 1..=m {
                r2 *= qr * f64::from(j);
            }
            let mut s0 = 1.0;
            let mut r1 = 1.0;
            for k in 1..m {
                r1 = 0.5 * r1 * (-v + f64::from(k) - 1.0) * (v + f64::from(k))
                    / (f64::from(k) * (f64::from(k) - f64::from(m)))
                    * (1.0 + x);
                s0 += r1;
            }
            pv0 = -vs * r2 / f64::from(m) * s0;
        }

        let pa = 2.0 * (psi_spec(v) + el) + cot + 1.0 / v;
        let mut s1 = 0.0;
        for j in 1..=m {
            let j = f64::from(j);
            s1 += (j * j + v * v) / (j * sqr_diff(j));
        }
        let mut pmv = pa + s1 - 1.0 / (f64::from(m) - v) + (0.5 * (1.0 + x)).ln();
        let u = 0.5 * (1.0 + x);
        let order = f64::from(m);
        // Unlike in xsf, use double-double for wide or possibly growing endpoint series.
        if ENDPOINT && (x >= LPMV0_NEAR_X || u * v * (v + 1.0) > order + 1.0) {
            let mut term = Dd::from(pmv);
            let mut sum = term;
            let mut coefficient = Dd::ONE;
            let mut previous_small = false;
            let v = Dd::from(v);
            for k in 1..=LPMV0_MAX_TERMS {
                let k = f64::from(k);
                let a = k + order;
                let product = (-v + (a - 1.0)) * (v + a);
                let denominator = k * a;
                let inv = 1.0 / denominator;
                let (hi, lo) = two_prod(denominator, inv);
                let inv = Dd::from(inv) + ((1.0 - hi) - lo) * inv;
                let scale = inv * u;
                let ratio = product * scale;
                // Multiply the psi weight difference by the coefficient ratio.
                let weight_step = scale * (2.0 * a - 1.0) - ratio * inv * (k + a);
                term = term * ratio + coefficient * weight_step;
                coefficient = coefficient * ratio;
                sum = sum + term;
                let small = term.hi.abs() < eps * sum.hi.abs();
                if small && previous_small {
                    return pv0 + sum.hi * vs * c0;
                }
                previous_small = small;
            }
            if x >= LPMV0_NEAR_X {
                return f64::NAN;
            }
        }
        let mut r = 1.0;
        let mut previous_small = false;
        for k in 1..=LPMV0_MAX_TERMS {
            r = 0.5
                * r
                * (-v + f64::from(m) + f64::from(k) - 1.0)
                * (v + f64::from(m) + f64::from(k))
                / (f64::from(k) * (f64::from(k) + f64::from(m)))
                * (1.0 + x);
            let mut s = 0.0;
            for j in 1..=m {
                let kj = f64::from(k) + f64::from(j);
                s += (kj * kj + v * v) / (kj * sqr_diff(kj));
            }

            let mut s2 = 0.0;
            for j in 1..=k {
                let j = f64::from(j);
                s2 += 1.0 / (j * sqr_diff(j));
            }

            let pss = pa + s + 2.0 * v * v * s2 - 1.0 / (f64::from(m) + f64::from(k) - v)
                + (0.5 * (1.0 + x)).ln();
            let r2 = pss * r;
            pmv += r2;
            let small = (r2 / pmv).abs() < eps;
            // Unlike in xsf, require two small terms because the log/ψ weight can vanish.
            if small && (!ENDPOINT || previous_small) {
                break;
            }
            previous_small = small;
            if ENDPOINT && k == LPMV0_MAX_TERMS {
                // Unlike in xsf, discard the series if it has yet to converge at the cap.
                return f64::NAN;
            }
        }
        pv0 + pmv * vs * c0
    }
}

pub(crate) fn lqmns(m: i32, n: i32, x: f64, qm: &mut [f64], qd: &mut [f64]) {
    // ========================================================
    // Purpose: Compute associated Legendre functions Qmn(x)
    //          and Qmn'(x) for a given order
    // Input :  x --- Argument of Qmn(x)
    //          m --- Order of Qmn(x),  m = 0,1,2,...
    //          n --- Degree of Qmn(x), n = 0,1,2,...
    // Output:  QM(n) --- Qmn(x)
    //          QD(n) --- Qmn'(x)
    // ========================================================

    // NOTE: `qm[1]` is always read, so this indexes out of bounds when n == 0 with a 1-element
    // buffer; for 1.0001 <= |x| it is then read without having been written. The only caller,
    // rmn2sp, has the same 252-element overflow in xsf as for lpmns (n > 251).
    let mut val = 0.0;
    if x.abs() == 1.0 {
        val = SPECFUN_INF;
    }
    for k in 0..=n {
        qm[k as usize] = val;
        qd[k as usize] = val;
    }

    if x.abs() == 1.0 {
        return;
    }
    let ls: i32 = if x.abs() > 1.0 { -1 } else { 1 };

    // Unlike in xsf, keep the digits of x - 1 next to x = 1.
    let xs = (x - 1.0) * (x + 1.0);
    let xq = xs.abs().sqrt();
    let q0 = 0.5 * ((x + 1.0) / (x - 1.0)).abs().ln();
    let q00 = q0;
    let q10 = -1.0 / xq;
    let q01 = x * q0 - 1.0;
    let q11 = f64::from(-ls) * xq * (q0 - x / xs);
    let mut qf0 = q00;
    let mut qf1 = q10;
    let mut qm0 = 0.0;
    let mut qm1 = 0.0;

    for k in 2..=m {
        qm0 = -2.0 * (f64::from(k) - 1.0) / xq * x * qf1
            - f64::from(ls) * (f64::from(k) - 1.0) * (2.0 - f64::from(k)) * qf0;
        qf0 = qf1;
        qf1 = qm0;
    }

    if m == 0 {
        qm0 = q00;
    }
    if m == 1 {
        qm0 = q10;
    }

    qm[0] = qm0;

    if x.abs() < 1.0001 {
        if (m == 0) && (n > 0) {
            qf0 = q00;
            qf1 = q01;
            for k in 2..=n {
                let qf2 = ((2.0 * f64::from(k) - 1.0) * x * qf1 - (f64::from(k) - 1.0) * qf0)
                    / f64::from(k);
                qm[k as usize] = qf2;
                qf0 = qf1;
                qf1 = qf2;
            }
        }

        let mut qg0 = q01;
        let mut qg1 = q11;
        for k in 2..=m {
            qm1 = -2.0 * (f64::from(k) - 1.0) / xq * x * qg1
                - f64::from(ls * k) * (3.0 - f64::from(k)) * qg0;
            qg0 = qg1;
            qg1 = qm1;
        }

        if m == 0 {
            qm1 = q01;
        }
        if m == 1 {
            qm1 = q11;
        }

        qm[1] = qm1;

        if (m == 1) && (n > 1) {
            let mut qh0 = q10;
            let mut qh1 = q11;
            for k in 2..=n {
                let qh2 = ((2.0 * f64::from(k) - 1.0) * x * qh1 - f64::from(k) * qh0)
                    / (f64::from(k) - 1.0);
                qm[k as usize] = qh2;
                qh0 = qh1;
                qh1 = qh2;
            }
        } else if m >= 2 {
            qg0 = q00;
            qg1 = q01;
            let mut qh0 = q10;
            let mut qh1 = q11;
            let mut qmk = 0.0;
            for l in 2..=n {
                let q0l = ((2.0 * f64::from(l) - 1.0) * x * qg1 - (f64::from(l) - 1.0) * qg0)
                    / f64::from(l);
                let q1l = ((2.0 * f64::from(l) - 1.0) * x * qh1 - f64::from(l) * qh0)
                    / (f64::from(l) - 1.0);
                qf0 = q0l;
                qf1 = q1l;
                for k in 2..=m {
                    qmk = -2.0 * (f64::from(k) - 1.0) / xq * x * qf1
                        - f64::from(ls)
                            * (f64::from(k + l) - 1.0)
                            * (f64::from(l) + 2.0 - f64::from(k))
                            * qf0;
                    qf0 = qf1;
                    qf1 = qmk;
                }
                qm[l as usize] = qmk;
                qg0 = qg1;
                qg1 = q0l;
                qh0 = qh1;
                qh1 = q1l;
            }
        }
    } else {
        // NOTE: for -1.1 <= x <= -1.0001 (or x NaN), `log(x - 1.0)` is NaN and `(int)NaN` is UB in
        // C++ (g++ on x86-64: INT_MIN, so the loop below runs once or not at all); Rust gives 0, so
        // it runs once. Only a NaN x reaches this from rmn2sp (x > 1).
        let km = if x.abs() > 1.1 {
            40 + m + n
        } else {
            (40 + m + n) * (-1.0 - 1.8 * (x - 1.0).ln()) as i32
        };
        let mut qf2 = 0.0;
        qf1 = 1.0;
        for k in (0..=km).rev() {
            qf0 = ((2.0 * f64::from(k) + 3.0) * x * qf1
                - (f64::from(k) + 2.0 - f64::from(m)) * qf2)
                / (f64::from(k + m) + 1.0);
            if k <= n {
                qm[k as usize] = qf0;
            }
            qf2 = qf1;
            qf1 = qf0;
        }
        for k in 0..=n {
            qm[k as usize] = qm[k as usize] * qm0 / qf0;
        }
    }

    if x.abs() < 1.0 {
        for k in 0..=n {
            qm[k as usize] *= neg_one_pow(m);
        }
    }

    qd[0] = ((1.0 - f64::from(m)) * qm[1] - x * qm[0]) / xs;
    for k in 1..=n {
        qd[k as usize] =
            (f64::from(k) * x * qm[k as usize] - f64::from(k + m) * qm[(k - 1) as usize]) / xs;
    }
}
