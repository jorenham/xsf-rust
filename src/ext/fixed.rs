//! Binary fixed-point arithmetic for finite binary64 inputs.

use num_bigint::{BigInt, Sign};
use num_traits::{Float, ToPrimitive};

use crate::consts::MIN_SUBNORMAL_EXP;
use crate::utils::pow2;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, ldexp_f64};

/// x / 2^-bits, exact if both parts of x are on the grid of spacing 2^-bits and fit in i128.
pub(crate) fn grid(x: Dd, bits: i32) -> i128 {
    (x.hi * pow2(bits)) as i128 + (x.lo * pow2(bits)) as i128
}

/// Integer numerators of x and y over a common denominator 2^shift.
pub(crate) fn pair(x: f64, y: f64) -> (BigInt, BigInt, i32) {
    fn parts(x: f64) -> (BigInt, i32) {
        if x == 0.0 {
            return (BigInt::ZERO, 0);
        }
        let (m, e, sign) = x.integer_decode();
        let k = m.trailing_zeros();
        (BigInt::from(m >> k) * sign, i32::from(e + k as i16))
    }
    let ((x, ex), (y, ey)) = (parts(x), parts(y));
    let shift = -ex.min(ey).min(0);
    (x << (ex + shift), y << (ey + shift), shift)
}

/// Sum n terms from one on a grid of spacing 2^-prec. The ratio at step j is (x + i y) / 2^shift
/// times the rational factor `ratio(j)`. Each Horner step loses less than one unit per component.
pub(crate) fn horner(
    n: i32,
    prec: i32,
    (x, y, shift): (BigInt, BigInt, i32),
    ratio: impl Fn(i32) -> (BigInt, BigInt),
) -> (BigInt, BigInt) {
    let one = BigInt::ONE << prec;
    (1..n)
        .rev()
        .fold((one.clone(), BigInt::ZERO), |(re, im), j| {
            let (num, den) = ratio(j);
            let real = ((&re * &x - &im * &y) * &num) >> shift;
            let imag = ((&re * &y + &im * &x) * num) >> shift;
            (real / &den + &one, imag / den)
        })
}

/// Convert n / 2^shift without overflowing the intermediate integer conversion.
pub(crate) fn to_f64(n: &BigInt, shift: i32) -> Option<f64> {
    // Round once, also when the final spacing is one subnormal.
    let excess = n.bits().saturating_sub(u64::from(f64::MANTISSA_DIGITS));
    let drop = i32::try_from(excess)
        .ok()?
        .max(shift.saturating_add(MIN_SUBNORMAL_EXP));
    let mag = n.magnitude();
    let mut m = (mag >> drop).to_u64()?;
    if drop > 0
        && mag.bit(drop as u64 - 1)
        && (m & 1 != 0 || mag.trailing_zeros()? < drop as u64 - 1)
    {
        m += 1;
    }
    let m = m as f64;
    let signed = if n.sign() == Sign::Minus { -m } else { m };
    Some(ldexp_f64(signed, drop.saturating_sub(shift)))
}

/// Convert n / 2^shift to a double-double: the rounded value plus the rounded remainder.
pub(crate) fn to_dd(n: &BigInt, shift: i32) -> Option<Dd> {
    let hi = to_f64(n, shift)?;
    let (m, _, e) = pair(hi, 0.0);
    Some(Dd::new(hi) + to_f64(&(n - (m << (shift - e))), shift)?)
}
