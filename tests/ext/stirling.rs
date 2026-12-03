use xsf::{comb, factorial, stirling1};

#[test]
fn stirling1_small_rows() {
    // OEIS A132393, with n and k starting at zero.
    let rows: &[&[u16]] = &[
        &[1],
        &[0, 1],
        &[0, 1, 1],
        &[0, 2, 3, 1],
        &[0, 6, 11, 6, 1],
        &[0, 24, 50, 35, 10, 1],
        &[0, 120, 274, 225, 85, 15, 1],
        &[0, 720, 1_764, 1_624, 735, 175, 21, 1],
        &[0, 5_040, 13_068, 13_132, 6_769, 1_960, 322, 28, 1],
    ];
    for (n, row) in rows.iter().enumerate() {
        for (k, &expected) in row.iter().enumerate() {
            assert_eq!(stirling1::<u16>(n as u32, k as u32), expected, "c({n}, {k})");
        }
        assert_eq!(stirling1::<u8>(n as u32, n as u32 + 1), 0);
    }
}

#[test]
fn stirling1_identities_and_float_agreement() {
    for n in 1..=34 {
        assert_eq!(stirling1::<u128>(n, 1), factorial(u128::from(n - 1)));
        assert_eq!(stirling1::<u64>(n, n - 1), comb(u64::from(n), 2));
    }
    // Every coefficient is at most 34!, which fits in u128.
    for n in 0..=34 {
        let sum: u128 = (0..=n)
            .map(|k| {
                let expected = stirling1::<u128>(n, k);
                let actual = stirling1::<f64>(n, k);
                xsref::np_assert_allclose!([actual], [expected as f64], rtol = 4e-15);
                if k > 0 {
                    let previous = u128::from(n - 1) * stirling1::<u128>(n - 1, k)
                        + stirling1::<u128>(n - 1, k - 1);
                    assert_eq!(expected, previous, "c({n}, {k})");
                }
                expected
            })
            .sum();
        assert_eq!(sum, factorial(u128::from(n)));
    }
}

#[test]
fn stirling1_large_inputs() {
    let n = u32::MAX;
    assert_eq!(stirling1::<usize>(n, n), 1);
    assert_eq!(stirling1::<u32>(n, 0), 0);
    assert_eq!(stirling1::<u64>(n, n - 1), comb(u64::from(n), 2));
    // Either one 3-cycle or two 2-cycles.
    let m = u128::from(n);
    let expected = 2 * comb(m, 3) + 3 * comb(m, 4);
    assert_eq!(stirling1::<u128>(n, n - 2), expected);

    // Exact reference from enumerating nontrivial cycle lengths and multiplicities.
    xsref::np_assert_allclose!(
        [stirling1::<f64>(n, n - 17)],
        [7.113_065_657_182_519e307],
        rtol = 4e-15
    );
    for (n, k) in [(172, 1), (200, 2), (n, n - 18), (n, n / 2), (n, 1)] {
        assert_eq!(stirling1::<f64>(n, k), f64::INFINITY, "c({n}, {k})");
    }
    assert!(stirling1::<f64>(171, 1).is_finite());
}

#[test]
#[should_panic(expected = "stirling1 result does not fit in the output type")]
fn stirling1_narrow_overflow() {
    let _ = stirling1::<u8>(6, 2);
}

#[test]
#[should_panic(expected = "stirling1 result does not fit in the output type")]
fn stirling1_u128_overflow() {
    let _ = stirling1::<u128>(60, 2);
}

#[test]
#[should_panic(expected = "stirling1 result does not fit in the output type")]
fn stirling1_large_overflow() {
    let _ = stirling1::<u128>(u32::MAX, u32::MAX / 2);
}
