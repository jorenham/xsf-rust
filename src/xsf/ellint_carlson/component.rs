//! Small components of Carlson integrals in the right half-plane.

use core::array;
use core::f64::consts::LN_2;
use std::sync::OnceLock;

use super::ELLINT_CARLSON_RERR;
use super::arithmetic::sum2_acc;
use super::common::{frexp, sort_by};
use super::rf::rf;
use crate::consts::{DENORM_MIN, EPSILON_SQ, SQRT_EPSILON};
use crate::xsf::c64::{C64, c64};
use crate::xsf::cephes::dd_real::{frexp_f64, ldexp_f64};
use crate::xsf::complex::Num;
use crate::xsf::wright_bessel::{WB_W_LEGENDRE, WB_X_LEGENDRE};

/// Scale each argument and 2^k by the same even power of two before adding t. Return the scaled
/// pairs with their exponents and the net exponent of dt divided by the three square roots.
pub(super) fn scaled_args(args: [(C64, i32); 4], k: i32) -> ([(C64, f64, i32); 4], i32) {
    let scaled = args.map(|(v, e)| {
        let h = if v == C64::ZERO { k } else { k.max(e) } & !1;
        (v.ldexp(e - h), ldexp_f64(1.0, k - h), h)
    });
    (scaled, k - (scaled[0].2 + scaled[1].2 + scaled[2].2) / 2)
}

/// Return t/s and dt/ds on the ray toward p, keeping the phase of 1/(t + p) nearly constant. Bend
/// right by 4as²/(a + s)² at an opposing root, clearing the cut by a at s = a.
fn contour(scaled: &[(C64, f64, i32); 4], node: f64, sign: f64) -> (C64, C64) {
    let mut t = c64(0.0, sign);
    let mut dt = t;
    for &(z, s, _) in &scaled[..3] {
        if z.im * sign < -z.re {
            let a = z.im.abs();
            let u = a + s * node;
            let bump = 4.0 * a * (s * node) / (u * u);
            t.re += bump;
            dt.re += 2.0 * bump * (a / u);
        }
    }
    (t, dt)
}

/// Product of principal roots. Multiply first to retain the small part near the imaginary axis.
fn root_product(a: C64, b: C64, c: C64) -> C64 {
    let product = a * b * c;
    let d = product.sqrt();
    // In the right half-plane the phases can sum past ±π only if they agree in sign.
    if product.re <= 0.0 && [a, b, c].into_iter().all(|z| z.im * d.im <= 0.0) {
        -d
    } else {
        d
    }
}

/// R_D for max(|y|, |z|) <= ε |x| by differentiating √x R_F (DLMF 19.18.1). With S = √y + √z and L
/// = log(4 √x / S), keep L + ((y + z)(L - 1) + √y√z)/(4x).
fn rd_large_x(x: C64, y: C64, z: C64, real: bool) -> (f64, f64) {
    // The leading denominator √x √z S has scale 2^(i+k+m), the correction has scale 2^(3i).
    let [(x, i), (y, j), (z, k)] = [x, y, z].map(|v| {
        let e = frexp_f64(v.linf_norm()).1 >> 1;
        (v.ldexp(-2 * e), e)
    });
    let m = if y == C64::ZERO { k } else { j.max(k) };
    let sx = x.sqrt();
    let sy = y.sqrt().ldexp(j - m);
    let s = sy + z.sqrt().ldexp(k - m);
    let d = root_product(x, y, z).ldexp(j - m) + (sx * z).ldexp(k - m);
    let l = (sx / s).ln() + f64::from(i - m + 2) * LN_2;
    let correction = (2.25 - 1.5 * (l + sy / s)) / (x * sx);
    let [a, b] = [C64::from(3.0) / d, correction.ldexp(k + m - 2 * i)]
        .map(|v| if real { v.re } else { v.im });
    [a + b, a.abs() + b.abs()]
        .map(|v| ldexp_f64(v, -i - k - m))
        .into()
}

/// Weighted projection and the corresponding sum of absolute contributions before cancellation.
fn projection<const N: usize>(weight: f64, terms: [f64; N]) -> (f64, f64) {
    (
        weight * terms.iter().sum::<f64>(),
        weight.abs() * terms.map(f64::abs).iter().sum::<f64>(),
    )
}

/// Im R_G for one or two small arguments. Use the scaled integral for subnormal components.
fn rg_im(mut xyz: [C64; 3], value: f64) -> Option<(f64, f64)> {
    sort_by(&mut xyz, |a, b| a.linf_norm() < b.linf_norm());
    let [a, b, c] = xyz;
    if b.linf_norm() < f64::MIN_POSITIVE
        || c.im.abs() > 2.0 * SQRT_EPSILON * c.re
        || xyz.iter().any(|z| z.im.is_subnormal())
    {
        return None;
    }
    if b.linf_norm() <= SQRT_EPSILON * c.re {
        // Expand DLMF 19.21.10 in a/c and b/c to obtain R_G = √c/2 + H/(4√c) + O((b/c)² √c L).
        // Expand Im H for H = (a + b)(L - 1/2) + √a√b to avoid cancellation for tiny a.
        let x = a.sqrt();
        let y = b.sqrt();
        let s = x + y;
        let root = c.re.sqrt();
        let l = (root / s.norm()).ln() + 2.0 * LN_2;
        let v = s.im / s.re;
        let log = c64(l, -v.atan());
        let t = a + b;
        let im = a.im * (l - x.re / s.re)
            + b.im * (l - y.re / s.re)
            + v * (x.im * x.im + y.im * y.im)
            + (v + log.im) * t.re;
        let h = c64((t * (log - 0.5) + x * y).re, im);
        // Keep the quadratic term and the first variation in Im c. Higher relative powers of b/c
        // are at most ε. Divide the real factors by Re c since Im b / Re c can underflow.
        let im_prod = |u: C64, v: C64| u.im * (v.re / c.re) + (u.re / c.re) * v.im;
        let ab = c64(((b / c.re) * a).re, im_prod(a, b));
        let second = im_prod(t, h * 1.5 - t * 0.875) + (ab * (1.5 - 2.0 * log)).im;
        let correction = second * 0.25 + c.im * (0.5 * ((t.re - h.re) / c.re));
        let mass = c.im.abs() + (a.im.abs() + b.im.abs()) * l + correction.abs();
        Some(((c.im + im + correction) / (4.0 * root), mass / (4.0 * root)))
    } else if a.linf_norm() <= EPSILON_SQ * b.re
        && b.im.abs() <= SQRT_EPSILON * b.re
        && b.re <= 0.5 * c.re
    {
        // At a = 0 differentiation under the integral gives G_a = F/4. DLMF 19.18.2 then gives G_b
        // + G_c = F/4. Solve with b G_b + c G_c = G/2 by homogeneity, taking c - b >= c/2.
        let f = rf(0.0, b.re, c.re, ELLINT_CARLSON_RERR).1;
        let g = (2.0 * value - b.re * f) / (c.re - b.re);
        let terms = [a.im * f, b.im * (f - g), c.im * g];
        Some(projection(0.25, terms))
    } else {
        None
    }
}

/// Put a nearly conjugate pair first. Opposite imaginary parts within a factor of two sum exactly
/// by Sterbenz's lemma. Require comparable real offsets to keep the pair well scaled.
fn pair_first([x, y, z]: [C64; 3]) -> Option<[C64; 3]> {
    [[x, y, z], [x, z, y], [y, z, x]]
        .into_iter()
        .find(|[a, b, _]| {
            a.im != 0.0
                && (a.im + b.im).abs() <= a.im.abs().min(b.im.abs())
                && (a.re - b.re).abs() <= a.linf_norm().min(b.linf_norm())
        })
}

/// Recover a projection lost to cancellation in duplication or to dropping small arguments.
#[cold]
pub(super) fn refine(mut value: C64, xyz: [C64; 3], pole: Option<C64>) -> C64 {
    let [x, y, z] = xyz;
    let p = pole.unwrap_or(C64::ZERO);
    let mut args = [x, y, z, p];
    if !value.is_finite()
        || value == C64::ZERO
        || pole == Some(C64::ZERO)
        || args.into_iter().any(|v| v.re < 0.0 || !v.is_finite())
        || args.into_iter().all(C64::is_real)
    {
        return value;
    }
    let real = value.re.abs() < value.im.abs();
    let scale = value.linf_norm();
    let part = if real { &mut value.re } else { &mut value.im };
    let pair = if !real && p.im.abs() <= p.re {
        pair_first(xyz)
    } else {
        None
    };
    let estimate = match (pair, pole) {
        (Some([a, b, c]), _) => {
            if *part == 0.0 && a == b.conj() && c.is_real() && p.is_real() {
                return value;
            }
            args = [a, b, c, p];
            None
        },
        (_, None) => rg_im(xyz, scale),
        // In the sector |arg| <= π/4, opposing phases can cancel inside the projected division
        // before its absolute value enters the error estimate. Keep the duplication result.
        (_, Some(_)) if args.into_iter().all(|v| v.im.abs() <= v.re) => return value,
        (_, Some(p)) if p == z => {
            let mut xy = [x, y];
            sort_by(&mut xy, |a, b| a.linf_norm() > b.linf_norm());
            let [x, y] = xy;
            // With z largest, two larger roots cannot dominate the first denominator.
            if z.linf_norm() >= x.linf_norm() {
                return value;
            }
            (y.linf_norm().max(z.linf_norm()) <= f64::EPSILON * x.linf_norm())
                .then(|| rd_large_x(x, y, z, real))
        },
        _ => None,
    };
    let max_change = (ELLINT_CARLSON_RERR * scale).max(DENORM_MIN);
    let rotate = rotates(args);
    let scale = scale.max(f64::MIN_POSITIVE);
    let contour_limit = scale / 16.0;
    let Some((result, mass)) = estimate.or_else(|| {
        // The rounded gates are √ε * mass <= |result| and |result - part| <= max_change. Undo both
        // outwards. A subnormal difference is exact, and a subnormal product can round down by half
        // a spacing.
        let upper = part.abs() + max_change;
        let mut max_mass = if upper < f64::MIN_POSITIVE {
            upper / SQRT_EPSILON + 0.5 * (DENORM_MIN / SQRT_EPSILON)
        } else {
            // A strict upper bound on the rounded product also bounds the exact product.
            (part.abs() + max_change.next_up()).next_up() / SQRT_EPSILON
        };
        if rotate {
            max_mass = max_mass.min(contour_limit);
        }
        integrate(args, real, pair.is_some(), rotate, max_mass)
    }) else {
        return value;
    };
    let change = (result - *part).abs();
    // Retry only a component below √ε times the ordinary scale. On the contour toward p, the node
    // parts understate their error, measured up to about 8ε times the mass, so also keep that below
    // half a spacing of the ordinary result. Reject a projection losing more than half its bits to
    // cancellation. Accept a change beyond the projection's error estimate and within that of the
    // ordinary result (one spacing for subnormals).
    if result.abs() / scale < SQRT_EPSILON
        && (!rotate || 16.0 * mass <= scale)
        && SQRT_EPSILON * mass <= result.abs()
        && change > ELLINT_CARLSON_RERR * (part.abs() + mass)
        && change <= max_change
    {
        *part = result;
    }
    value
}

/// Imaginary projection on the real ray for nearly conjugate x and y. With A = t + x and B = t + y,
/// Im(AB) = Re(A) Im(x + y) + Im(x) Re(y - x). Combine the exponents of both factors with the
/// weight before scaling, since Im(x) alone can underflow on the scale of A.
fn paired_projection(
    [x, y, z, p]: [C64; 4],
    [a, b, c, q]: [C64; 4],
    [i, j, l, m]: [i32; 4],
    node: f64,
    k: i32,
    power: i32,
) -> (f64, f64) {
    let ab = (a * b).sqrt();
    let rc = c.sqrt();
    let d = ab * rc;
    let (q, factor, exp) = if p == C64::ZERO {
        (C64::ONE, 0.25 * node * node, power + k)
    } else {
        (q, -1.5 * node, power - m)
    };
    let (im, ei) = frexp_f64(x.im);
    let (diff, ed) = frexp_f64(y.re - x.re);
    let u = ldexp_f64(x.im + y.im, exp - j) * a.re;
    let v = ldexp_f64(im * diff, exp + ei + ed - i - j);
    let pair_factor = rc.re * q.re / (2.0 * ab.re);
    let terms = [
        u * pair_factor,
        v * pair_factor,
        ldexp_f64(z.im, exp - l) * (ab.re * q.re / (2.0 * rc.re)),
        ldexp_f64(p.im, exp - m) * d.re,
    ];
    projection(factor / (d * q).norm_sqr(), terms)
}

/// Whether the quadrature follows the contour toward p instead of the real ray.
fn rotates([x, y, z, p]: [C64; 4]) -> bool {
    p.im.abs() > p.re && [x, y, z].into_iter().any(|v| v.linf_norm() >= p.im.abs())
}

// A square-root tail falls by ε in twice the precision in octaves. Accumulate with the same
// headroom above the subnormal range.
#[expect(clippy::cast_possible_wrap, reason = "binary64 precision fits i32")]
const TAIL: i32 = 2 * f64::MANTISSA_DIGITS as i32;

type Rule = [(i32, f64, f64); WB_X_LEGENDRE.len()];

/// Legendre nodes split into integer offset and mantissa, with their mapped weights.
fn rule(width: i32) -> Rule {
    let h = (0.5 * f64::from(width)).asinh() * 0.5;
    array::from_fn(|i| {
        let u = (h * (1.0 + WB_X_LEGENDRE[i])).exp();
        let offset = u - 1.0 / u;
        let integer = offset.floor();
        let weight = WB_W_LEGENDRE[i] * h.abs() * (u + 1.0 / u);
        (integer as i32, (offset - integer).exp2(), weight)
    })
}

/// Integrate the small part of R_J (DLMF 19.16.2) or, for p = 0, R_G (DLMF 19.16.2_5).
#[inline(never)]
fn integrate(
    args: [C64; 4],
    real: bool,
    pair: bool,
    rotate: bool,
    max_mass: f64,
) -> Option<(f64, f64)> {
    // Reuse the two tail rules and gaps up to the same width, allocating only rules we use.
    const WIDTHS: usize = 2 * TAIL as usize + 1;
    static RULES: [OnceLock<Box<Rule>>; WIDTHS] = [const { OnceLock::new() }; WIDTHS];
    let p = args[3];
    let parts = args.map(frexp);
    // Zero arguments have no transition. Repeat a nonzero argument's exponent.
    let anchor = parts.iter().find(|(v, _)| *v != C64::ZERO).unwrap().1;
    let mut breaks = parts.map(|(v, e)| if v == C64::ZERO { anchor } else { e });
    breaks.sort_unstable();
    let [a, b, c, d] = breaks;
    let edges = [a - TAIL, (a + b) >> 1, (b + c) >> 1, (c + d) >> 1, d + TAIL];
    // Undo the final scaling outwards. Every remaining contribution to the mass is nonnegative.
    let limit = (ldexp_f64(max_mass.next_up(), TAIL) / LN_2).next_up();
    let mut mass = 0.0;
    let mut sum = 0.0;
    let mut correction = 0.0;
    // Split each gap between argument exponents at its midpoint. The map log2(s) = e + 2 sinh(u)
    // concentrates nodes near e. Keep the integer exponent separate to retain precision.
    for (e, interval) in breaks.into_iter().zip(edges.windows(2)) {
        for width in [interval[0] - e, interval[1] - e]
            .into_iter()
            .filter(|&w| w != 0)
        {
            let nodes: &Rule = if let Some(slot) = RULES.get((width + TAIL) as usize) {
                slot.get_or_init(|| Box::new(rule(width)))
            } else {
                &rule(width)
            };
            for group in nodes.chunk_by(|a, b| a.0 == b.0) {
                let k = e + group[0].0;
                let (scaled, power) = scaled_args(parts, k);
                for &(_, node, weight) in group {
                    let (t, dt) = if rotate {
                        contour(&scaled, node, p.im.signum())
                    } else {
                        (C64::ONE, C64::ONE)
                    };
                    let [a, b, c, q] = scaled.map(|(v, s, _)| v + t * (s * node));
                    let (term, size) = if pair {
                        paired_projection(
                            args,
                            [a, b, c, q],
                            scaled.map(|v| v.2),
                            node,
                            k,
                            power + TAIL,
                        )
                    } else if p != C64::ZERO {
                        let d = root_product(a, b, c);
                        let f = dt / (d * q);
                        let part = if real { f.re } else { f.im };
                        let scale = |v| ldexp_f64(1.5 * node * v, power - scaled[3].2 + TAIL);
                        let term = scale(part);
                        if real || rotate {
                            (term, term.abs())
                        } else {
                            // On the real ray, Im 1/(dq) = -(Re q Im d + Re d Im q)/|dq|². Add both
                            // terms in absolute value. Bound Im d also by the absolute terms of
                            // Im(abc) over 2|d|, since ∂d/∂(abc) = 1/(2d), so imaginary parts that
                            // cancel in Im d still count toward the size.
                            let im_abc = [
                                a.im * b.re * c.re,
                                a.re * b.im * c.re,
                                a.re * b.re * c.im,
                                a.im * b.im * c.im,
                            ];
                            let spread =
                                im_abc.map(f64::abs).iter().sum::<f64>() / (2.0 * d.norm());
                            let im_d = d.im.abs().max(spread);
                            let size = (q.re * im_d + (d.re * q.im).abs()) / (d * q).norm_sqr();
                            (term, scale(size))
                        }
                    } else {
                        // By parts, Im R_G = -Im ∫ t/(4D) dt for D = √a √b √c. Expand Im D using Im
                        // √a = Im x / (2 Re √a) before scaling, since Im x / t may underflow.
                        let roots = [a, b, c].map(C64::sqrt);
                        let [rx, ry, rz] = roots;
                        let factors = [ry.re * rz.re, rx.re * rz.re, (rx * ry).re];
                        let terms = [0, 1, 2].map(|i| {
                            let coeff = factors[i] / (2.0 * roots[i].re);
                            ldexp_f64(args[i].im, power + k - scaled[i].2 + TAIL) * coeff
                        });
                        projection(0.25 * node * node / (rx * ry * rz).norm_sqr(), terms)
                    };
                    mass += size * weight;
                    if mass > limit {
                        return None;
                    }
                    let term = term * weight;
                    sum2_acc(term, &mut sum, &mut correction);
                }
            }
        }
    }
    Some(
        [sum + correction, mass]
            .map(|v| ldexp_f64(v * LN_2, -TAIL))
            .into(),
    )
}
