use std::fmt::Debug;
use std::ops::Sub;

use num_bigint::{BigInt, BigUint};
use num_complex::c64;
use num_traits::{One, Zero};

fn check_perm<N>(inputs: &[(N, u32, N)])
where
    N: One + Zero + Sub<Output = N> + Copy + PartialEq + Debug,
{
    for &(n, k, expected) in inputs {
        assert_eq!(xsf::perm(n, k), expected, "perm({n:?}, {k})");
    }
}

#[test]
fn test_perm_overloads() {
    check_perm(&[
        // Empty product and zero factor.
        (5.0_f32, 0, 1.0),
        (2.0, 3, 0.0),
        // Falling factorials with integer and fractional factors.
        (5.0, 3, 5.0 * 4.0 * 3.0),
        (2.5, 4, 2.5 * 1.5 * 0.5 * -0.5),
    ]);
    check_perm(&[
        // Empty product with nonreal n.
        (c64(0.0, 2.0), 0, c64(1.0, 0.0)),
        // (2 + i)(1 + i) and (1 + i)i(-1 + i).
        (c64(2.0, 1.0), 2, c64(1.0, 3.0)),
        (c64(1.0, 1.0), 3, c64(0.0, -2.0)),
    ]);
}

#[test]
fn test_perm_pos() {
    assert_eq!(xsf::perm(10, 0), 1);
    assert_eq!(xsf::perm(10, 1), 10);
    assert_eq!(xsf::perm(10, 2), 90);
    assert_eq!(xsf::perm(10, 3), 720);
    assert_eq!(xsf::perm(10, 4), 5_040);
    assert_eq!(xsf::perm(10, 5), 30_240);
}

#[test]
fn test_perm_neg() {
    assert_eq!(xsf::perm(-10, 0), 1);
    assert_eq!(xsf::perm(-10, 1), -10);
    assert_eq!(xsf::perm(-10, 2), 110);
    assert_eq!(xsf::perm(-10, 3), -1_320);
    assert_eq!(xsf::perm(-10, 4), 17_160);
    assert_eq!(xsf::perm(-10, 5), -240_240);
    // no `n - k` beyond the last factor
    assert_eq!(xsf::perm(i8::MIN, 0), 1);
    assert_eq!(xsf::perm(i8::MIN + 1, 1), -127);
}

#[test]
fn test_perm_k_above_n() {
    assert_eq!(xsf::perm(3_u32, 4), 0);
    assert_eq!(xsf::perm(3_u32, 5), 0);
    assert_eq!(xsf::perm(0_u8, 1), 0);
    assert_eq!(xsf::perm(3, 5), 0);
    assert_eq!(xsf::perm(2.0_f64, 4).to_bits(), 0.0_f64.to_bits());
    assert_eq!(xsf::perm(2.5, 4), -0.9375);
}

#[test]
fn test_perm_bigints() {
    assert_eq!(
        xsf::perm(BigUint::from(100_u32), 30).to_string(),
        "7791097137057804874587232499277321440358327700684800000000"
    );
    assert_eq!(
        xsf::perm(BigInt::from(-100), 31).to_string(),
        "-6929302188520387101229842284582280328759197006078935040000000000"
    );
}
