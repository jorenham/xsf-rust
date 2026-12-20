use core::array;
use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};
use core::ops::Neg;

use crate::utils::pow2;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, INV_FACT};

mod airy;

pub(crate) use airy::hyp0f1_phase;
pub(super) use airy::reduce_airy_phase;

#[derive(Clone, Copy)]
pub(crate) enum Quadrant {
    Zero,
    QuarterTurn,
    HalfTurn,
    ThreeQuarterTurns,
}

impl Quadrant {
    pub(crate) fn from_index(index: u64) -> Self {
        match index & 3 {
            0 => Self::Zero,
            1 => Self::QuarterTurn,
            2 => Self::HalfTurn,
            _ => Self::ThreeQuarterTurns,
        }
    }

    /// Rotate a reduced sine and cosine, returning `(cos, sin)`.
    pub(crate) fn rotate<T: Neg<Output = T>>(self, sin: T, cos: T) -> (T, T) {
        match self {
            Self::Zero => (cos, sin),
            Self::QuarterTurn => (-sin, cos),
            Self::HalfTurn => (-cos, -sin),
            Self::ThreeQuarterTurns => (sin, -cos),
        }
    }

    /// Double-double cosine and sine for a reduced angle with |angle| <= pi/4.
    pub(crate) fn cos_sin_dd(self, angle: Dd) -> (Dd, Dd) {
        let square = -(angle * angle);
        self.rotate(angle * trig_series(square, 1), trig_series(square, 0))
    }
}

// A phase of `quadrant` quarter turns plus `angle`.
// The exact reducers give |angle| ≤ π/4.
pub(crate) struct ReducedPhase {
    pub(super) quadrant: Quadrant,
    pub(super) angle: f64,
}

impl ReducedPhase {
    pub(crate) fn new(index: u64, angle: f64) -> Self {
        Self {
            quadrant: Quadrant::from_index(index),
            angle,
        }
    }

    // Return (cos, sin) of the phase.
    pub(crate) fn cos_sin(&self) -> (f64, f64) {
        let (sin, cos) = self.angle.sin_cos();
        self.quadrant.rotate(sin, cos)
    }
}

// Little-endian limbs of floor(2^2305/π), with three high zero words for the window.
const RECIPROCAL_BITS: i32 = 2304;
const INV_PIO2: [u64; 39] = [
    0xc4ad414d2c5d000c,
    0x15c614b59d19c3c2,
    0xfa6ed5772d30433b,
    0x87f121907c7c246a,
    0x9f3a1f35caf27f1d,
    0xc33d26ef6b1e5ef8,
    0x32c2de4f98327dbb,
    0xa5ff07053f7e33e8,
    0xddaf44d15719053e,
    0x8359c4768b961ca6,
    0x19c367cddce8092a,
    0x60e27bc08c6b47c4,
    0x06061556ca73a8c9,
    0x8dffd8804d732731,
    0x6599855f14a06840,
    0xa9e391615ee61b08,
    0xf0cfbc209af4361d,
    0x56033046fc7b6bab,
    0x6bfb5fb11f8d5d08,
    0x3d0739f78a5292ea,
    0x7527bac7ebe5f17b,
    0x4f463f669e5fea2d,
    0x6d367ecf27cb09b7,
    0xef2f118b5a0a6d1f,
    0x1ff897ffde05980f,
    0x9c845f8bbdf9283b,
    0x3991d639835339f4,
    0xe99c7026b45f7e41,
    0xe88235f52ebb4484,
    0xfe1deb1cb129a73e,
    0x06492eea09d1921c,
    0xb7246e3a424dd2e0,
    0xfe5163abdebbc561,
    0xdb6295993c439041,
    0xfc2757d1f534ddc0,
    0xa2f9836e4e441529,
    0,
    0,
    0,
];

fn decompose(x: f64) -> (u64, i32) {
    let bits = x.to_bits();
    let mantissa = (bits & ((1 << 52) - 1)) | (1 << 52);
    let exponent = ((bits >> 52) & 0x7ff) as i32 - 1075;
    (mantissa, exponent)
}

// In each binade from 2^55 to 2^82, the phase separation exceeds 8/(4*x^2).
pub(super) const MIN_DIAGONAL_TAIL_ARG: f64 = pow2(55);
// For |x| >= 2^13, the amplitude correction 5/(32*x^4) is below EPSILON/4.
pub(super) const MIN_ERF_DIAGONAL_TAIL_ARG: f64 = pow2(13);

// Payne–Hanek reduction of π/4 + 2*x^2 without rounding the doubled square.
#[inline]
pub(super) fn diagonal_tail_phase(x: f64) -> ReducedPhase {
    let mut phase = reduce_diagonal_phase(x, 2.0);
    // Unlike in xsf, absorb the first erfc tail correction into the reduced angle.
    // The leading term alone has a relative remainder below 2^-57 from 2^82.
    if x.abs() < pow2(82) {
        phase.angle -= 0.25 / (x * x);
    }
    phase
}

#[cold]
pub(super) fn sin_diagonal_tail_phase(x: f64) -> f64 {
    let ReducedPhase { quadrant, angle } = diagonal_tail_phase(x);
    match quadrant {
        Quadrant::Zero => angle.sin(),
        Quadrant::QuarterTurn => angle.cos(),
        Quadrant::HalfTurn => -angle.sin(),
        Quadrant::ThreeQuarterTurns => -angle.cos(),
    }
}

// The two low integer bits and the high 192 fractional bits of the product in quadrants.
fn quadrant_window(mantissa: u128, exponent: i32) -> [u64; 4] {
    let shift = (RECIPROCAL_BITS - exponent) as usize;
    let word = shift / 64;
    let offset = shift % 64;
    // Two extra reciprocal words absorb all but 2^-214 quadrants of the omitted product.
    let mut carry = 0_u128;
    let [_, _, lo, mid, hi, top, next] = array::from_fn(|i| {
        let digit = u128::from(INV_PIO2[word - 5 + i]);
        let low = u128::from(mantissa as u64) * digit + u128::from(carry as u64);
        carry = (mantissa >> 64) * digit + (carry >> 64) + (low >> 64);
        low as u64
    });
    read_quadrant_window(&[lo, mid, hi, top, next], offset)
}

/// Reduce a finite angle to a double-double remainder and its quadrant.
#[expect(clippy::cast_possible_wrap, reason = "the word widths fit i32")]
pub(crate) fn reduce_radians_dd(theta: f64) -> (Dd, i32) {
    const HALF: i32 = u32::BITS as i32;
    const WORD: i32 = u64::BITS as i32;

    if theta.abs() <= FRAC_PI_4 {
        return (Dd::new(theta), 0);
    }
    let (mantissa, exponent) = decompose(theta);
    let [q, lo, mid, hi] = quadrant_window(u128::from(mantissa), exponent);
    // Center the fraction as a signed fixed-point number about the nearest quadrant.
    let r = Dd::new(f64::from((hi >> HALF) as i32) * pow2(-HALF))
        + f64::from(hi as u32) * pow2(-WORD)
        + f64::from((mid >> HALF) as u32) * pow2(-WORD - HALF)
        + f64::from(mid as u32) * pow2(-2 * WORD)
        + f64::from((lo >> HALF) as u32) * pow2(-2 * WORD - HALF)
        + f64::from(lo as u32) * pow2(-3 * WORD);
    let quadrant = (q + (hi >> (WORD - 1))) as i32;
    let angle = r * Dd::FRAC_PI_2;
    let (angle, quadrant) = if theta < 0.0 {
        (-angle, -quadrant)
    } else {
        (angle, quadrant)
    };
    (angle, quadrant.rem_euclid(4))
}

/// Double-double cosine of a finite binary64 angle.
#[cold]
pub(super) fn cos_dd(theta: f64) -> Dd {
    let (r, quadrant) = reduce_radians_dd(theta.abs());
    let sum = trig_series(-(r * r), quadrant & 1);
    match Quadrant::from_index(quadrant as u64) {
        Quadrant::Zero => sum,
        Quadrant::QuarterTurn => -r * sum,
        Quadrant::HalfTurn => -sum,
        Quadrant::ThreeQuarterTurns => r * sum,
    }
}

/// Double-double `sin(pi x)` for fractional binary64 `x` (`|x| < 2^52`).
pub(crate) fn sinpi_dd(x: f64) -> Dd {
    sinpi_with(x, |r, odd| trig_series(-(r * r), odd))
}

/// Evaluate sin(πx) with a cosine or sinc series on the reduced argument.
pub(crate) fn sinpi_with(x: f64, series: impl FnOnce(Dd, i32) -> Dd) -> Dd {
    // For the nearest integer q, 2x - q is exact (Sterbenz), so |r| <= pi/4.
    let q = (2.0 * x).round();
    let r = Dd::FRAC_PI_2 * Dd::new(2.0 * x - q);
    let quadrant = (q as i64 & 3) as i32;
    let odd = quadrant & 1;
    let sum = series(r, 1 - odd);
    let sin = if odd == 0 { r * sum } else { sum };
    if quadrant < 2 { sin } else { -sin }
}

/// Cosine (`odd = 0`) or sinc (`odd = 1`) series for `square = -x*x`, with `|x| <= pi/4`.
/// Use `square = x*x` for the corresponding hyperbolic series.
pub(super) fn trig_series(square: Dd, odd: i32) -> Dd {
    // At |x| <= 2^-13, the first omitted cosine term x^8 / 8! is below 2^-119.
    let terms = if square.hi.abs() <= pow2(-26) { 3 } else { 13 };
    let coeff = |k: usize| INV_FACT[2 * k + odd as usize];
    (0..terms)
        .rev()
        .fold(coeff(terms), |sum, k| coeff(k) + sum * square)
}

// The first three words are below the quadrant, with a high word for alignment.
fn read_quadrant_window(words: &[u64; 5], offset: usize) -> [u64; 4] {
    let join =
        |i: usize| (((u128::from(words[i + 1]) << 64) | u128::from(words[i])) >> offset) as u64;
    [join(3) & 3, join(0), join(1), join(2)]
}

// Reduction of pi/4 + k*x^2 for k = 1 or 2.
pub(super) fn reduce_diagonal_phase(x: f64, k: f64) -> ReducedPhase {
    debug_assert!(x.is_finite() && x.abs() >= MIN_ERF_DIAGONAL_TAIL_ARG && (k == 1.0 || k == 2.0));
    let (mantissa, exponent) = decompose(x);
    // The exact distance from an axis is > 2^-117 quadrants (continued-fraction bound).
    center_pi_4(quadrant_window(u128::from(mantissa).pow(2), 2 * exponent + i32::from(k == 2.0)))
}

/// Reduce x^2 for finite |x| >= 5.5 (shift in 362..=2404).
pub(super) fn reduce_square_phase(x: f64) -> ReducedPhase {
    let (mantissa, exponent) = decompose(x);
    center(quadrant_window(u128::from(mantissa).pow(2), 2 * exponent))
}

pub(super) fn reduce_near_diagonal_phase(x: f64, y: f64) -> ReducedPhase {
    center_pi_4(product_window(x, y))
}

fn product_window(x: f64, y: f64) -> [u64; 4] {
    let (mx, ex) = decompose(x);
    let (my, ey) = decompose(y);
    quadrant_window(u128::from(mx) * u128::from(my), ex + ey + 1)
}

fn center_pi_4([quadrant, lo, mid, hi]: [u64; 4]) -> ReducedPhase {
    // Adding π/4 gives remainder f - 1/2 and advances the quadrant by one.
    // In the window, π/4 is half a quadrant: flip the top bit, and carry if it was set.
    center([quadrant + (hi >> 63), lo, mid, hi ^ (1 << 63)])
}

// Reduce the quadrant plus fraction f to the nearest quadrant, with |angle| ≤ π/4.
fn center([quadrant, lo, mid, hi]: [u64; 4]) -> ReducedPhase {
    // From f >= 1/2 on, the remainder is f - 1, in the next quadrant.
    let sign = if hi >> 63 == 0 { 0 } else { u64::MAX };
    // One's complement differs from the negative magnitude by only 2^-192 quadrants.
    let lo = (lo ^ sign) as f64;
    let mid = (mid ^ sign) as f64;
    let hi = (hi ^ sign) as f64;
    let frac = ((lo * pow2(-64) + mid) * pow2(-64) + hi) * pow2(-64);
    let angle = frac * FRAC_PI_2;
    ReducedPhase::new(quadrant + (sign & 1), if sign == 0 { angle } else { -angle })
}

// The erfc sign margin needs only 64 fractional bits. The wide product implies
// normal inputs and a shift in 361..=2356, within the reciprocal window above.
#[cold]
pub(super) fn reduce_product_phase(x: f64, y: f64) -> ReducedPhase {
    debug_assert!(x.is_normal() && y.is_normal() && (2.0 * (x * y)).abs() > pow2(53));
    let [q, _, _, frac] = product_window(x, y);
    let q = q + (frac >> 63);
    let r = (i64::from_ne_bytes(frac.to_ne_bytes()) as f64) * (FRAC_PI_2 * pow2(-64));
    if x.is_sign_negative() ^ y.is_sign_negative() {
        ReducedPhase::new(q.wrapping_neg(), -r)
    } else {
        ReducedPhase::new(q, r)
    }
}
