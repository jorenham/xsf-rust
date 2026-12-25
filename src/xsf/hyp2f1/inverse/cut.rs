//! Pfaff transforms of the two series at 1 - z for negative upper parameters.

use super::super::SERIES_RETRY_MAXITER;
use super::{
    C64, ComplexDd, Dd, Estimate, SERIES_ROUNDOFF, polar_dd, reflection_cos_sin, resolved_dd,
    scaled, split_exp,
};
use crate::consts::{EPSILON_SQ, SQRT_EPSILON};
use crate::ext::ln_dd_series;
use crate::utils::integer_distance;
use crate::xsf::cephes::LGAM_STIRLING_MIN;
use crate::xsf::cephes::consts::MAXGAM;
use crate::xsf::cephes::polevl::polevl;
use crate::xsf::loggamma::STIRLING_COEFFS;

/// Log modulus and sign of Gamma by recurrence and Stirling (DLMF 5.5.1, 5.11.1). Skip per-factor
/// rescaling and decline on overflow.
//
// Unlike `hyp2f1_recur::ln_gamma`, keep double-double accuracy below 13 by recurrence.
fn log_gamma(x: Dd) -> Option<(Dd, f64)> {
    let n = (LGAM_STIRLING_MIN - x.hi).ceil().max(0.0);
    let g = x + n;
    let r = g.hi.recip();
    // Keep 1/(12g) in double-double. The rest starts below 2^-19.
    let tail = r * r * r * polevl(r * r, &STIRLING_COEFFS[..STIRLING_COEFFS.len() - 1]);
    let corr = Dd::recip_small(12).div_corrected(g) + tail;
    let log = (g - 0.5) * ln_dd_series::<2>(g) - g + Dd::LN_SQRT_TAU + corr;
    if n == 0.0 {
        return Some((log, 1.0));
    }
    let product = (0..n as u32).fold(Dd::ONE, |v, k| v * (x + f64::from(k)));
    product
        .hi
        .is_normal()
        .then(|| (log - ln_dd_series::<2>(product.abs()), product.hi.signum()))
}

/// Sum a Gauss series past its lower pole.
//
// Unlike `scaled::inverse_series_theta`, switch to binary64 terms below `SQRT_EPSILON` of the sum,
// before the tail is bounded. Charge all rounding in the binary64 tail, even when it grows again,
// and retry in double-double if that costs a unit roundoff.
fn pfaff_series<const REAL: bool>(
    params: [Dd; 3],
    w: ComplexDd,
    lean: bool,
) -> Option<Estimate<ComplexDd>> {
    let radius = C64::from(w).norm();
    let mut term = ComplexDd(Dd::ONE, Dd::ZERO);
    let mut sum = term;
    let mut mass = 1.0;
    let mut low = false;
    let mut weighted = 0.0;
    for k in 1..=SERIES_RETRY_MAXITER {
        let n = k as f64;
        let [a, b, c] = params.map(|x| x + (n - 1.0));
        term = if low {
            let step = (a.hi * b.hi) / (c.hi * n);
            let t = C64::from(term) * (C64::from(w) * step);
            weighted += n * t.linf_norm();
            ComplexDd(t.re.into(), t.im.into())
        } else {
            let ratio = (a * b).div_corrected(c * Dd::new(n));
            if REAL {
                ComplexDd(term.0 * (ratio * w.0), Dd::ZERO)
            } else {
                term * w.scale(ratio)
            }
        };
        sum = sum + term;
        let size = C64::from(term).linf_norm();
        mass += size;
        let norm = C64::from(sum).linf_norm();
        low |= lean && size < SQRT_EPSILON * norm;
        let tolerance = SQRT_EPSILON * f64::EPSILON * norm;
        if size < tolerance && c.hi > 0.0 {
            // Decline once the terms underflow or vanish.
            size.is_normal().then_some(())?;
            let tail = scaled::inverse_tail_bound(params.map(f64::from), radius, k, term.into());
            if tail < tolerance {
                let rounding = SERIES_ROUNDOFF * weighted;
                if rounding > 0.5 * norm {
                    return pfaff_series::<REAL>(params, w, false);
                }
                let error =
                    SERIES_ROUNDOFF * n * EPSILON_SQ * mass + f64::EPSILON * rounding + tail;
                return Some(Estimate { value: sum, error });
            }
        }
    }
    None
}

/// DLMF 15.8.4 with both arguments mapped to (z - 1)/z by DLMF 15.8.1. This keeps the upper
/// parameters independent of p and avoids the long tail in 1/z near the branch point.
pub(super) fn evaluate(params: [f64; 3], z: C64) -> Option<C64> {
    let [p, q, c] = params.map(Dd::new);
    let d = c - p - q;
    // d bounds all seven Gamma arguments in magnitude. Keep its rounding in double-double from
    // losing half the extra bits at the pole of Gamma(-d).
    (d.hi < MAXGAM && integer_distance(d.hi) >= SQRT_EPSILON).then_some(())?;
    let (gc, _) = log_gamma(c)?;
    let real = z.is_real();
    let x = Dd::new(z.re);
    let (w, (lz, tz), (lt, tt)) = if real {
        (
            ComplexDd((x - 1.0).div_corrected(x), Dd::ZERO),
            (ln_dd_series::<2>(x), Dd::ZERO),
            (ln_dd_series::<2>(x - 1.0), Dd::new(-2.0 * z.im.signum())),
        )
    } else {
        let (w, e) = scaled::inverse_argument(x, z.im);
        let ComplexDd(u, v) = w.ldexp(e);
        (ComplexDd(1.0 - u, -v), polar_dd(x, z.im), polar_dd(1.0 - x, -z.im))
    };
    let part = |args, l, turns, sign: f64| {
        let sum = if real {
            pfaff_series::<true>(args, w, true)?
        } else {
            pfaff_series::<false>(args, w, true)?
        };
        let (r, e) = split_exp(l, 0);
        let scale = r.exp_reduced().ldexp(e) * sign;
        (scale.hi.abs() >= f64::MIN_POSITIVE / f64::EPSILON).then_some(())?;
        let (cos, sin) = reflection_cos_sin(turns);
        let value = sum.value * ComplexDd(scale * cos, scale * sin);
        // Allow 1/16 epsilon per prefactor. At g >= 13 the omitted Stirling terms contribute less
        // than 1e-19. The binary64 tails of log and exp start below 2^-24 and 2^-18 respectively.
        let error = sum.error * scale.hi.abs() + f64::EPSILON * C64::from(value).norm() / 16.0;
        Some(Estimate { value, error })
    };
    let u = c - q;
    let g = gc + log_gamma(d)?.0 - log_gamma(c - p)?.0 - log_gamma(u)?.0;
    let first = part([q, 1.0 - u, 1.0 - d], g - q * lz, -q * tz, 1.0)?;
    let (gd, sd) = log_gamma(-d)?;
    let (gp, sp) = log_gamma(p)?;
    let (gq, sq) = log_gamma(q)?;
    let h = gc + gd - gp - gq;
    let second = part([u, 1.0 - q, d + 1.0], h + d * lt - u * lz, d * tt - u * tz, sd * sp * sq)?;
    resolved_dd(first + second, f64::EPSILON)
}
