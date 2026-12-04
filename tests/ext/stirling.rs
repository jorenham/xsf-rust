use num_bigint::BigInt;
use xsf::{comb, stirling1};

#[test]
fn stirling1_small_rows() {
    // OEIS A048994, with n and k starting at zero.
    let rows: &[&[i16]] = &[
        &[1],
        &[0, 1],
        &[0, -1, 1],
        &[0, 2, -3, 1],
        &[0, -6, 11, -6, 1],
        &[0, 24, -50, 35, -10, 1],
        &[0, -120, 274, -225, 85, -15, 1],
        &[0, 720, -1_764, 1_624, -735, 175, -21, 1],
        &[0, -5_040, 13_068, -13_132, 6_769, -1_960, 322, -28, 1],
    ];
    for (n, row) in rows.iter().enumerate() {
        for (k, &expected) in row.iter().enumerate() {
            assert_eq!(stirling1::<i16>(n as u32, k as u32), expected, "s({n}, {k})");
        }
        assert_eq!(stirling1::<i8>(n as u32, n as u32 + 1), 0);
    }
}

#[test]
fn stirling1_recurrence_and_float_agreement() {
    // Rows up to n = 33 are bounded by 33!, and row 34 also fits in i128.
    for n in 1..=34 {
        for k in 1..=n {
            let expected = stirling1::<i128>(n, k);
            let previous =
                stirling1::<i128>(n - 1, k - 1) - i128::from(n - 1) * stirling1::<i128>(n - 1, k);
            assert_eq!(expected, previous, "s({n}, {k})");
            let actual = stirling1::<f64>(n, k);
            xsref::np_assert_allclose!([actual], [expected as f64], rtol = 4e-15);
        }
    }
}

#[test]
fn stirling1_large_inputs() {
    let n = u32::MAX;
    assert_eq!(stirling1::<isize>(n, n), 1);
    assert_eq!(stirling1::<i32>(n, 0), 0);
    assert_eq!(stirling1::<i64>(n, n - 1), -i64::try_from(comb(u64::from(n), 2)).unwrap());
    // Either one 3-cycle or two 2-cycles.
    let m = u128::from(n);
    let expected = 2 * comb(m, 3) + 3 * comb(m, 4);
    assert_eq!(stirling1::<i128>(n, n - 2), i128::try_from(expected).unwrap());
    assert_eq!(stirling1::<i128>(36, 11), -111_957_637_250_298_085_769_609_294_684_252_958_720);

    // Exact reference from enumerating nontrivial cycle lengths and multiplicities.
    xsref::np_assert_allclose!(
        [stirling1::<f64>(n, n - 17)],
        [-7.113_065_657_182_519e307],
        rtol = 4e-15
    );
    assert_eq!(stirling1::<f64>(172, 1), f64::NEG_INFINITY);
    for (n, k) in [(200, 2), (n, n - 18), (n, n / 2), (n, 1)] {
        assert_eq!(stirling1::<f64>(n, k), f64::INFINITY, "s({n}, {k})");
    }
    assert!(stirling1::<f64>(171, 1).is_finite());
}

#[test]
#[should_panic(expected = "stirling1 result does not fit in the output type")]
fn stirling1_narrow_overflow() {
    let _ = stirling1::<i8>(6, 3);
}

#[test]
#[should_panic(expected = "stirling1 result does not fit in the output type")]
fn stirling1_i128_overflow() {
    // 34! fits in u128 but exceeds i128::MAX.
    let _ = stirling1::<i128>(35, 1);
}

#[test]
#[should_panic(expected = "stirling1 result does not fit in the output type")]
fn stirling1_large_overflow() {
    let _ = stirling1::<i128>(u32::MAX, u32::MAX / 2);
}

#[test]
fn stirling1_bigint() {
    assert_eq!(
        stirling1::<BigInt>(61, 30).to_string(),
        "-54443850942343238705057643395736446433576884172493729883550750"
    );
}
