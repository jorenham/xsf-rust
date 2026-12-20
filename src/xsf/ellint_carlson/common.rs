//! Translated into pure Rust from `xsf/ellint_carlson/ellint_common.hh` (scipy/xsf@d5182c3).

use core::array;

use crate::utils::pow2;
use crate::xsf::cephes::dd_real::frexp_f64;

/* Number of correction terms in polynomial evaluation. */
pub(super) const NPOLY: usize = 4;

/* Configuration constants */
pub(super) mod config {
    pub(crate) const MAX_ITER: u32 = 1000;
    pub(crate) const ASYM_ZERO_UL: f64 = 5.0e-14;
    pub(crate) const ASYM_CLOSE_UL: f64 = 1.0e-9;
}

pub(super) mod constants {
    pub(crate) use core::f64::consts::PI;

    pub(crate) const RC_C: [f64; 8] = [
        80_080.0, //
        0.0,      //
        24_024.0, /* 3 / 10 */
        11_440.0, /* 1 / 7 */
        30_030.0, /* 3 / 8 */
        32_760.0, /* 9 / 22 */
        61_215.0, /* 159 / 208 */
        90_090.0, /* 9 / 8 */
    ];

    pub(crate) const RF_C1: [f64; 4] = [0.0, -24_024.0, 10_010.0, -5775.0];

    pub(crate) const RF_C2: [f64; 3] = [17_160.0, -16_380.0, 15_015.0];

    pub(crate) const RF_C33: f64 = 6930.0; /*  3 / 104 */

    pub(crate) const RF_DENOM: f64 = 240_240.0;

    pub(crate) const RDJ_C1: [f64; 4] = [0.0, -875_160.0, 417_690.0, -255_255.0];

    pub(crate) const RDJ_C2: [f64; 3] = [0.0, 680_680.0, 306_306.0];

    pub(crate) const RDJ_C3: [f64; 3] = [0.0, -706_860.0, 675_675.0];

    pub(crate) const RDJ_C4: [f64; 2] = [-556_920.0, 612_612.0];

    pub(crate) const RDJ_C5: [f64; 2] = [471_240.0, -540_540.0];

    pub(crate) const RDJ_DENOM: f64 = 4_084_080.0;
}

/* Exit statuses for the library functions. */
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[allow(dead_code)] // the statuses are discarded, since `set_error` is a no-op
pub(super) enum ExitStatus {
    Success = 0,
    Singular,
    Underflow,
    Overflow,
    NIter,
    PrecLoss,
    NoResult,
    BadArgs,
    BadRerr,
    Other,
    Memory,
    Unused,
}

pub(super) const fn is_horrible(n: ExitStatus) -> bool {
    matches!(
        n,
        ExitStatus::NoResult | ExitStatus::BadArgs | ExitStatus::BadRerr | ExitStatus::Other
    )
}

pub(super) const fn is_troublesome(n: ExitStatus) -> bool {
    !(matches!(n, ExitStatus::Success) || is_horrible(n))
}

/* Comparison function based on absolute value. */
#[inline]
pub(super) fn abscmp<T: super::typing::Num>(a: &T, b: &T) -> bool {
    a.abs() < b.abs()
}

/// `std::sort(first, last, comp)` of libstdc++ for at most 16 elements, i.e. an insertion sort
///
/// Unlike Rust's `sort_by`, this only requires a "less than" predicate, so that the order of
/// incomparable (e.g. NaN) elements is the same as in C++.
pub(super) fn sort_by<T: Copy>(arr: &mut [T], comp: impl Fn(&T, &T) -> bool) {
    debug_assert!(arr.len() <= 16);
    for i in 1..arr.len() {
        let val = arr[i];
        if comp(&val, &arr[0]) {
            arr.copy_within(0..i, 1);
            arr[0] = val;
        } else {
            let mut j = i;
            while comp(&val, &arr[j - 1]) {
                arr[j] = arr[j - 1];
                j -= 1;
            }
            arr[j] = val;
        }
    }
}

/// The power of 2 `f` by whose square huge or tiny arguments are rescaled (scipy/xsf#376)
///
/// - `None` if the largest part is in [2^-256, 2^256], where the products of up to three
///   arguments in the algorithms (e.g. `delta` in `rj`) can't overflow
/// - otherwise `f^2` aims to scale the largest part to at most 2^254, near the top of that range,
///   so that tiny parts stay away from underflow
/// - but huge arguments are downscaled only so far that the smallest nonzero argument (in the max
///   norm) stays above `min`, and the smallest nonzero part normal, and `None` if that leaves no
///   downscaling, e.g. for `[1e300, 1e-310]` with `min = f64::MIN_POSITIVE`
///
/// So the callers' own handling of tiny or huge arguments is still reachable. `min` must be a
/// normal power of 2.
pub(super) fn scale_factor<T: super::typing::Num>(args: &[T], min: f64) -> Option<f64> {
    scale_factor_of_parts(args, min, |a| [a.real().abs(), a.imag().abs()])
}

/// [`scale_factor`], but if all real parts are positive, an imaginary part below `EPSILON` times
/// its real part may become subnormal or 0, a perturbation of the argument by less than `EPSILON`
/// relative to it (not near a branch cut, where such a part can decide the result), and so may a
/// real part below `EPSILON` times its imaginary part if `flush_re`, and `None` if a real part is
/// negative then
///
/// For a retry where the unscaled arguments gave a non-finite result, since flushing such parts
/// can still lose the relative accuracy of a tiny part of the result.
pub(super) fn relaxed_scale_factor<T: super::typing::Num>(
    args: &[T],
    flush_re: bool,
    min: f64,
) -> Option<f64> {
    if flush_re && args.iter().any(|a| a.real() < 0.0) {
        return None;
    }
    let right = args.iter().all(|a| a.real() > 0.0);
    scale_factor_of_parts(args, min, |a| {
        let [re, im] = [a.real().abs(), a.imag().abs()];
        [
            if flush_re && re < f64::EPSILON * im {
                0.0
            } else {
                re
            },
            if right && im < f64::EPSILON * re {
                0.0
            } else {
                im
            },
        ]
    })
}

/// [`scale_factor`] with the absolute real and imaginary `parts` of each argument
fn scale_factor_of_parts<T: super::typing::Num>(
    args: &[T],
    min: f64,
    parts: impl Fn(&T) -> [f64; 2],
) -> Option<f64> {
    let parts = args.iter().flat_map(&parts);
    let amax = parts.clone().fold(0.0, f64::max);
    if (const { pow2(-256) }..=const { pow2(256) }).contains(&amax) {
        return None;
    }
    // Keep the log2 check just outside the interval, where it can round to +/-256.
    let e = amax.log2();
    if !(e.is_finite() && e.abs() > 256.0) {
        return None;
    }
    let mut f = top_factor(e);
    if f < 1.0 {
        // Downscaling is limited by the exponents of the smallest nonzero part and argument, so
        // that both stay above their lower bounds.
        let amin = parts.filter(|&a| a > 0.0).fold(f64::INFINITY, f64::min);
        let mut shift = downscale_shift(amin, f64::MIN_POSITIVE);
        // At least the largest part of each argument is kept, even for relaxed scaling, so the
        // argument bound only matters when it is stricter.
        if min > f64::MIN_POSITIVE {
            let smin = args
                .iter()
                .map(|a| a.max_norm())
                .filter(|&a| a > 0.0)
                .fold(f64::INFINITY, f64::min);
            shift = shift.min(downscale_shift(smin, min));
        }
        // The initial factor is normal, so a subnormal lower bound cannot constrain it.
        f = f.max(pow2((-shift).max(f64::MIN_EXP - 1)));
    }
    (f != 1.0).then_some(f)
}

/// The largest `k >= 0` such that two multiplications by `2^-k` keep `x` at or above `min`, a
/// normal power of two, or 0 if `x` is already below `min`.
fn downscale_shift(x: f64, min: f64) -> i32 {
    let (m, e) = frexp_f64(x);
    let (_, min_e) = frexp_f64(min);
    // Only at MIN_POSITIVE can a scaled value below min round up to it. The midpoint has the
    // largest mantissa below 1, and the first product is normal.
    let rounds_up = min == f64::MIN_POSITIVE && m == 1.0 - f64::EPSILON * 0.5;
    (e - min_e + i32::from(rounds_up)).max(0) / 2
}

/// The power of 2 whose square scales `2^e` to at most 2^254, and to above 2^252
fn top_factor(e: f64) -> f64 {
    ((254.0 - e) / 2.0).floor().exp2()
}

/// The power of 2 `f > 1` whose square upscales the largest of `args` to at most 2^254, if any
///
/// Unlike [`scale_factor`], also from within [2^-256, 2^256], where a product of three tiny
/// arguments, or of their differences (e.g. `delta` in `rj`), can still underflow.
pub(super) fn upscale_factor<T: super::typing::Num>(args: &[T]) -> Option<f64> {
    let amax = args.iter().map(|a| a.max_norm()).fold(0.0, f64::max);
    let f = top_factor(amax.log2());
    (f > 1.0 && f.is_finite()).then_some(f)
}

/// Whether `scale_factor` with `min` can't downscale a huge argument because of a tiny one, i.e.
/// if the largest argument is above 2^256 and more than `2^254 / min` (2^1276 for
/// `f64::MIN_POSITIVE`) times the smallest one
///
/// Then a `duplicate` step raises the tiny ones to about the geometric mean of them and the
/// largest one, and at least halves the largest one. Unscaled, sums of huge arguments may
/// overflow, and results near the underflow threshold lose precision.
pub(super) fn needs_duplication<T: super::typing::Num>(args: &[T], min: f64) -> bool {
    let sizes = args.iter().map(|a| a.max_norm());
    let amax = sizes.clone().fold(0.0, f64::max);
    let amin = sizes.fold(f64::INFINITY, f64::min);
    amax.is_finite() && amax > const { pow2(256) } && amax.log2() - amin.log2() > 254.0 - min.log2()
}

/// `(a + lam) / 4` for each argument `a`, i.e. the duplication step
/// ([DLMF 19.26.18](https://dlmf.nist.gov/19.26.E18)) with homogeneity, and the halved square
/// roots `sqrt(a) / 2`
///
/// Computed from the quartered arguments, so that it can't overflow.
pub(super) fn duplicate<T: super::typing::Num>(xyz: [T; 3]) -> ([T; 3], [T; 3]) {
    let sq = xyz.map(|a| a.sqrt() * 0.5);
    (add_lambda(xyz.map(|a| a * 0.25), sq, lambda(xyz, sq)), sq)
}

/// `lam / 4` of the duplication step, from the halved square roots `sq` of `xyz`
///
/// Its real part is nonnegative if those of `xyz` are, since each root is within `pi / 4` of the
/// positive real axis, but it may round to below 0 if it cancels, e.g. for nearly imaginary
/// `xyz`. Then that rounded real part is replaced by 0 (the exact one may be positive), so that
/// the duplicated arguments stay in the domain.
pub(super) fn lambda<T: super::typing::Num>(xyz: [T; 3], sq: [T; 3]) -> T {
    let lam = sq[0] * sq[1] + sq[1] * sq[2] + sq[2] * sq[0];
    if lam.real() < 0.0 && xyz.iter().all(|a| a.real() >= 0.0) {
        lam + -lam.real()
    } else {
        lam
    }
}

/// `(m, e)` with `x = m 2^e` and `m` in [1/2, 1) in the max norm, also for a subnormal `x` (with
/// `e = 0` for 0, infinities and NaN)
pub(super) fn frexp<T: super::typing::Num>(x: T) -> (T, i32) {
    let e = frexp_f64(x.max_norm()).1;
    (x.ldexp(-e), e)
}

/// The product of `factors`, in order
///
/// If a factor or a partial product is 0 or subnormal in the max norm, it is that of the
/// `scaled(i)` instead, i.e. of the factors as [`frexp`]: a subnormal partial product is rounded,
/// also if a huge last factor makes the product normal. Otherwise a subnormal part next to a
/// normal one is still rounded, by up to an ulp of the max norm.
pub(super) fn product<T: super::typing::Num, const N: usize>(
    factors: [T; N],
    scaled: impl Fn(usize) -> (T, i32),
) -> T {
    let mut prod = factors[0];
    let mut tiny = prod.too_small();
    for &f in &factors[1..] {
        prod = prod * f;
        tiny |= f.too_small() || prod.too_small();
    }
    if !tiny {
        return prod;
    }
    let (m, e) = (1..N)
        .map(&scaled)
        .fold(scaled(0), |(m, e), (fm, fe)| (m * fm, e + fe));
    m.ldexp(e)
}

/// `sqrt(a) + sqrt(b)`, given the square roots `sa` and `sb`
///
/// If the sum cancels, use `(a - b) / (sa - sb)`.
pub(super) fn sqrt_sum<T: super::typing::Num>(a: T, b: T, sa: T, sb: T) -> T {
    let s = sa + sb;
    if s.abs() < sa.abs() {
        let d = a - b;
        if d.abs().is_finite() {
            d / (sa - sb)
        } else {
            (a * 0.5 - b * 0.5) / ((sa - sb) * 0.5)
        }
    } else {
        s
    }
}

/// [`sqrt_sum`] as [`frexp`]
///
/// A subnormal sum is the quotient of `sqrt_sum`, which lost precision. It is divided at a normal
/// scale instead, from `a - b`, which is the exact difference of the given `a` and `b` if it is
/// subnormal.
pub(super) fn sqrt_sum_frexp<T: super::typing::Num>(a: T, b: T, sa: T, sb: T) -> (T, i32) {
    let s = sqrt_sum(a, b, sa, sb);
    // 0 is exact for `a = b = 0`, and an underflowed quotient otherwise
    if !s.too_small() || a == b {
        return frexp(s);
    }
    let (m, e) = frexp(a - b);
    let (m, k) = frexp(m / (sa - sb));
    (m, e + k)
}

/// `[x + lam, y + lam, z + lam]` of the duplication step, where `lam` is the sum of the pairwise
/// products of the square roots `sq` of `xyz`
///
/// If `x + lam` cancels, use `(sqrt(x) + sqrt(y)) (sqrt(x) + sqrt(z))` (DLMF 19.26.18).
pub(super) fn add_lambda<T: super::typing::Num>(xyz: [T; 3], sq: [T; 3], lam: T) -> [T; 3] {
    array::from_fn(|i| {
        let a = xyz[i] + lam;
        // Unlike in xsf, skip both hypots when the max norms rule out cancellation. The Euclidean
        // norm is at most sqrt(2) times the max norm.
        let grows = T::COMPLEX && a.max_norm() >= 2.0 * xyz[i].max_norm();
        if !grows && a.abs() < xyz[i].abs() {
            let jk = [(i + 1) % 3, (i + 2) % 3];
            let sums = jk.map(|j| sqrt_sum(xyz[i], xyz[j], sq[i], sq[j]));
            product(sums, |n| sqrt_sum_frexp(xyz[i], xyz[jk[n]], sq[i], sq[jk[n]]))
        } else {
            a
        }
    })
}

/// The cancellation-resistant `p + lam` of the duplication step, `(a + lam) + (p - a)` with `a`
/// the closest of `xyz` to `p`, and `xyzl` the `xyz + lam` of [`add_lambda`]
pub(super) fn add_lambda_p<T: super::typing::Num>(p: T, xyz: [T; 3], xyzl: [T; 3]) -> T {
    let dist = |i: usize| (p - xyz[i]).abs();
    let i = (1..3).fold(0, |i, j| if dist(j) < dist(i) { j } else { i });
    xyzl[i] + (p - xyz[i])
}

/// `std::max({a, ...})` (with `std::max(a, b)` = `a < b ? b : a`), i.e. the first of the largest
/// values, ignoring NaN unless it is the first one
pub(super) fn max(vals: &[f64]) -> f64 {
    let mut largest = vals[0];
    for &v in &vals[1..] {
        if largest < v {
            largest = v;
        }
    }
    largest
}
