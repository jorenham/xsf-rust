//! No jumps between neighbouring inputs, e.g. at a branch switch or an exact-parameter guard

// exact inputs, e.g. x = 1
#![allow(clippy::float_cmp)]

use num_complex::{Complex64, c64};
use proptest::prelude::*;
use proptest::sample::Index;

use super::strategies::{arg, balanced, imag, moderate, near_threshold_z, small, unit};
use super::{NEAR_POLE, almost_int, config, int_distance, is_pole, pole_distance};

/// Relative steps `2^-k` from half the digits, `2^-MIN_K`, down to an ulp, `2^-MAX_K`
const MIN_K: u32 = f64::MANTISSA_DIGITS / 2;
const MAX_K: u32 = f64::MANTISSA_DIGITS - 1;

/// A jump must persist at a `2^-16` times smaller step, where the curvature of a smooth function
/// changes the middle value `2^-32` times less
const CONFIRM_K: u32 = 16;

/// `f` at `x - h`, `x` and `x + h`
type Bracket = [Complex64; 3];

/// `f(x)` with `x[i]` moved by `-h`, `0` and `h`, for `h = 2^-k scale`, but at most half the
/// distance to the nearest integer if `x[i]` is not one, or `None` if these inputs are not finite
/// and distinct, or round to that integer.
///
/// Poles in the parameters are at integers, and a pole closer than `h` with a small residue would
/// look like a jump.
fn bracket<const N: usize, T: Into<Complex64>>(
    x: [f64; N],
    i: usize,
    scale: f64,
    k: u32,
    f: impl Fn([f64; N]) -> T,
) -> Option<Bracket> {
    let offset = int_distance(x[i]);
    let h = scale * (-f64::from(k)).exp2();
    let h = if offset > 0.0 { h.min(offset / 2.0) } else { h };
    let ys = [x[i] - h, x[i], x[i] + h];
    let valid = |y: f64| y.is_finite() && (offset == 0.0 || int_distance(y) > 0.0);
    (ys[0] < ys[1] && ys[1] < ys[2] && ys.into_iter().all(valid)).then(|| {
        ys.map(|t| {
            let mut y = x;
            y[i] = t;
            f(y).into()
        })
    })
}

/// `bracket` at step `k`, and at the `2^CONFIRM_K` times smaller step that confirms a jump
fn neighbours<const N: usize, T: Into<Complex64>>(
    x: [f64; N],
    i: usize,
    scale: f64,
    k: u32,
    f: impl Fn([f64; N]) -> T + Copy,
) -> [Option<Bracket>; 2] {
    [k, k + CONFIRM_K].map(|k| bracket(x, i, scale, k, f))
}

/// The middle value is not within a quarter of the digits of both neighbours, while these are
/// normal and agree to half the digits, relative to the larger neighbour in `wide`.
///
/// A smooth function lies between its neighbours, and steep ones, poles, and zeros make the
/// neighbours disagree.
fn jumps([lo, mid, hi]: Bracket, [wide_lo, _, wide_hi]: Bracket) -> bool {
    let scale = wide_lo.norm().max(wide_hi.norm());
    let normal = |w: Complex64| (f64::MIN_POSITIVE..f64::INFINITY).contains(&w.norm());
    let agree = f64::EPSILON.sqrt();
    let close = (mid - lo).norm().max((mid - hi).norm()) <= agree.sqrt() * scale;
    normal(lo) && normal(hi) && (hi - lo).norm() <= agree * scale && !close
}

/// No jump at both steps of `neighbours`, relative to the first, so that a smooth zero, where the
/// middle value approaches its neighbours with the step, is not one. A NaN or infinite middle
/// value is a jump.
fn continuous([wide, narrow]: [Option<Bracket>; 2]) -> Result<(), TestCaseError> {
    match (wide, narrow) {
        (Some(w @ [lo, mid, hi]), Some(n)) if jumps(w, w) && jumps(n, w) => {
            Err(TestCaseError::fail(format!("{lo:e}, {mid:e}, {hi:e}")))
        },
        _ => Ok(()),
    }
}

/// `property!(continuous, ...)` that perturbs one random argument `x` as in `neighbours`, with
/// `scale = |x|`, and skips (rather than rejects) the inputs where `$skip` holds
macro_rules! continuous {
    ($name:ident($($arg:ident $(in $strategy:expr)?),+) $(unless $skip:expr)? => $call:expr) => {
        property!(
            continuous,
            $name(
                $($arg $(in $strategy)?),+, i in any::<Index>(), k in MIN_K..=MAX_K - CONFIRM_K
            ) => {
                $(if $skip {
                    return Ok(());
                })?
                let x = [$($arg),+];
                let i = i.index(x.len());
                neighbours(x, i, x[i].abs(), k, |[$($arg),+]| $call)
            }
        );
    };
    ($name:ident($($arg:ident $(in $strategy:expr)?),+) $(unless $skip:expr)?) => {
        continuous!($name($($arg $(in $strategy)?),+) $(unless $skip)? => xsf::$name($($arg),+));
    };
}

proptest! {
    #![proptest_config(config())]

    // a nearly integer c - a - b
    #[test]
    fn hyp2f1_balanced(
        [a, b, c] in balanced(), x in arg(), i in any::<Index>(), k in MIN_K..=MAX_K - CONFIRM_K
    ) {
        let p = [a, b, c, x];
        let i = i.index(p.len());
        if known_hyp2f1_balanced_x(a, b, c, x, i) {
            return Ok(());
        }
        continuous(neighbours(p, i, p[i].abs(), k, |[a, b, c, x]| xsf::hyp2f1(a, b, c, x)))?;
    }

    // a nearly integer c - a - b, and z next to the switches between the transformations
    #[test]
    fn hyp2f1_complex_balanced(
        [a, b, c] in balanced(),
        (re, im) in near_threshold_z(),
        i in any::<Index>(),
        k in MIN_K..=MAX_K - CONFIRM_K
    ) {
        if known_hyp2f1_complex_balanced(a, b, c, re, im) {
            return Ok(());
        }
        let p = [a, b, c, re, im];
        let i = i.index(p.len());
        // relative to |z| at Re z = 0 (p[3]), so that it crosses that switch
        let scale = if i == 3 && re == 0.0 { im.abs() } else { p[i].abs() };
        continuous(neighbours(p, i, scale, k, |[a, b, c, re, im]| {
            xsf::hyp2f1(a, b, c, c64(re, im))
        }))?;
    }
}

/// A jump at the first step of `neighbours` that the second does not confirm
fn assert_unconfirmed(brackets: [Option<Bracket>; 2]) {
    assert!(brackets[0].is_some_and(|w| jumps(w, w)));
    continuous(brackets).unwrap();
}

/// A smooth extremum, where the curvature over a step of 0.16 looks like a jump
#[test]
fn bessel_j_extremum() {
    let x = [0.0, 52_707_179.318_687_3];
    assert_unconfirmed(neighbours(x, 1, x[1], MIN_K, |[v, x]| xsf::bessel_j(v, x)));
}

/// A smooth double zero in c, from the two reciprocal gammas `1 / (Gamma(c - a) Gamma(c - b))`
/// of Gauss's sum
#[test]
fn hyp2f1_double_zero() {
    let x = [-1.5, -1.5, -2.5, 1.0];
    assert_unconfirmed(neighbours(x, 2, -x[2], 30, |[a, b, c, x]| xsf::hyp2f1(a, b, c, x)));
}

/// The known failures of `hyp2f1` for real arguments
fn known_hyp2f1(a: f64, b: f64, c: f64, x: f64) -> bool {
    // The private cutoff of the #2241 fix.
    const HYP2F1_EPS: f64 = 1e-13;
    let tiny = a.abs().min(b.abs());
    let ic = c.round();
    let ends = |p: f64| is_pole(p) && ic < p;
    let tiny_upper_before_pole = x < -1.0
        && tiny < HYP2F1_EPS
        && ic < 0.0
        && c != ic
        && (c - ic).abs() <= HYP2F1_EPS
        && (ends(a) || ends(b));
    let tiny_c_negative_x = c != 0.0 && c.abs() <= NEAR_POLE && x < -1.0 && a > 0.0 && b > 0.0;
    pole_distance(c) <= NEAR_POLE && !tiny_c_negative_x && !tiny_upper_before_pole
        || (x == 1.0 && c - a - b <= 0.0)
}

fn known_hyp2f1_balanced_x(a: f64, b: f64, c: f64, x: f64, i: usize) -> bool {
    known_hyp2f1(a, b, c, x)
        // For tiny positive excess, (1 - x)^excess drops sharply to zero at x = 1.
        || (i == 3 && x == 1.0 && c - a - b <= f64::EPSILON.sqrt())
}

// Poles of c (#2854) and the singularity at x = 1.
continuous!(
    hyp2f1(a in moderate(), b in moderate(), c in moderate(), x) unless known_hyp2f1(a, b, c, x)
);

// The annulus between the inner series and the inverse connection.
const INNER_SERIES_RADIUS: f64 = 0.9;
const INVERSE_CONNECTION_RADIUS: f64 = 1.1;
// Include annulus failures beyond the shared near-pole tolerance.
const ANNULUS_NEAR_UPPER_POLE: f64 = 1e-4;
// Covered reach of the paired connection, from a lower pole and from z = 1.
const PAIRED_NEAR_POLE: f64 = 1e-4;

/// Exclusions shared by the complex `hyp2f1` continuity tests.
fn known_hyp2f1_complex(a: f64, b: f64, c: f64, re: f64, im: f64) -> bool {
    let r = re.hypot(im);
    let near_upper_pole = pole_distance(a).min(pole_distance(b));
    pole_distance(c) <= NEAR_POLE // #2246
        || (re == 1.0 && im.abs() < f64::EPSILON.sqrt() && c - a - b <= 0.0)
        // Jumps at terminating polynomials (#2835).
        || is_pole(a)
        || is_pole(b)
        // Jumps at Euler polynomials (#2836, #2841).
        || is_pole(c - a)
        || is_pole(c - b)
        // Integer-difference inverse connection with negative c (#2837).
        || (c < 0.0 && almost_int(a - b) && r >= INVERSE_CONNECTION_RADIUS)
        // Near an upper pole and integer excess (#2838).
        || (c < 0.0 && near_upper_pole <= NEAR_POLE && almost_int(c - a - b))
}

/// Additional exclusions for the nearly integer excess strategy.
fn known_hyp2f1_complex_balanced(a: f64, b: f64, c: f64, re: f64, im: f64) -> bool {
    let gap = c - a - b;
    let r = re.hypot(im);
    let in_annulus = (INNER_SERIES_RADIUS..=INVERSE_CONNECTION_RADIUS).contains(&r);
    let near_negative_lower_pole = c.round() < 0.0 && almost_int(c);
    // The nonintegral unit-balance connection near a negative lower pole (#2791).
    let lower_pole_offset = pole_distance(c);
    let distance_from_one = (1.0 - re).hypot(im);
    let paired = gap.round() == 1.0
        && !super::exact::unit_balance(a, b, c)
        && c.round() < 0.0
        && lower_pole_offset <= PAIRED_NEAR_POLE
        && a.abs().min(b.abs()) <= 1.0
        && 0.0 < distance_from_one
        && distance_from_one <= PAIRED_NEAR_POLE;
    known_hyp2f1_complex(a, b, c, re, im)
        // #2838
        || (re != 0.0
            && almost_int(gap)
            && !paired
            && [a, b].into_iter().any(|p| {
                p.round() < 0.0
                    && ((in_annulus && pole_distance(p) <= ANNULUS_NEAR_UPPER_POLE)
                        || (re < 0.0 && r < INNER_SERIES_RADIUS && near_negative_lower_pole && almost_int(p)))
            }))
        // #2853
        || (re < 0.0
            && r < INVERSE_CONNECTION_RADIUS
            && c < a
            && a < 0.0
            && 0.0 < b
            && b < 1.0
            && gap < 0.0
            && almost_int(gap)
            && (1.0 - re).hypot(im).powf(-a) >= f64::EPSILON.recip())
        // wrong for negative a and b with c = a + b (#2335)
        || (gap == 0.0 && a.max(b) < 0.0 && c < -32.0 && re > 0.0)
}

continuous!(
    hyp2f1_complex(a in small(), b in small(), c in small(), re, im in imag())
        unless known_hyp2f1_complex(a, b, c, re, im)
        => xsf::hyp2f1(a, b, c, c64(re, im))
);

// Poles of b, except for terminating polynomials with b <= a <= 0.
continuous!(
    hyp1f1(a in moderate(), b in moderate(), x)
        unless (is_pole(b) && x != 0.0 && !(is_pole(a) && b <= a))
            || (is_pole(a) && b < a && x.exp() == 0.0) // #2839
);
continuous!(hypu(a in moderate(), b in moderate(), x));

// Large-argument J/Y lose accuracy near integer orders (#2846).
const MAX_BESSEL: f64 = (1 << 30) as f64;

continuous!(hyp0f1(b in moderate(), x) unless is_pole(b));

continuous!(gamma(x));
continuous!(loggamma(x));
continuous!(rgamma(x));

continuous!(bessel_j(v in moderate(), x) unless x.abs() > MAX_BESSEL);
continuous!(bessel_y(v in moderate(), x) unless x.abs() > MAX_BESSEL);
continuous!(bessel_i(v in moderate(), x));
continuous!(bessel_k(v in moderate(), x));

continuous!(betainc(a in moderate(), b in moderate(), x in unit()));
continuous!(betaincinv(a in moderate(), b in moderate(), y in unit()));
continuous!(gammainc(a in moderate(), x));
continuous!(gammaincinv(a in moderate(), p in unit()));
continuous!(gdtrib(a in moderate(), p in unit(), x));
