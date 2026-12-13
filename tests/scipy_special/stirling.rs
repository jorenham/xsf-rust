use num_bigint::BigUint;

const STIRLING2_TABLE: [[u64; 11]; 11] = [
    [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 1, 3, 1, 0, 0, 0, 0, 0, 0, 0],
    [0, 1, 7, 6, 1, 0, 0, 0, 0, 0, 0],
    [0, 1, 15, 25, 10, 1, 0, 0, 0, 0, 0],
    [0, 1, 31, 90, 65, 15, 1, 0, 0, 0, 0],
    [0, 1, 63, 301, 350, 140, 21, 1, 0, 0, 0],
    [0, 1, 127, 966, 1_701, 1_050, 266, 28, 1, 0, 0],
    [0, 1, 255, 3_025, 7_770, 6_951, 2_646, 462, 36, 1, 0],
    [0, 1, 511, 9_330, 34_105, 42_525, 22_827, 5_880, 750, 45, 1],
];

fn stirling2_f64((n, k): (u32, u32)) -> f64 {
    xsf::stirling2(n, k)
}

#[test]
fn test_stirling2() {
    for (n_idx, row) in STIRLING2_TABLE.iter().enumerate() {
        let n = n_idx.try_into().unwrap();
        for (k_idx, &s0) in row.iter().enumerate() {
            let k = k_idx.try_into().unwrap();
            let s: u64 = xsf::stirling2(n, k);
            assert_eq!(s, s0, "S({n_idx}, {k_idx})");
        }
    }
}

#[test]
fn test_stirling2_intermediate_overflow() {
    assert_eq!(xsf::stirling2::<u64>(30, 28), 86_275);
    assert_eq!(xsf::stirling2::<u16>(15, 13), 4_550);
}

#[test]
#[should_panic(expected = "stirling2 overflow")]
fn test_stirling2_result_overflow() {
    let _ = xsf::stirling2::<u8>(10, 5);
}

#[test]
fn test_stirling2_near_diagonal() {
    for n in 3..=60 {
        for k in n - 3..=n {
            let expected = u64::try_from(xsf::stirling2::<BigUint>(n, k)).unwrap();
            assert_eq!(xsf::stirling2::<u64>(n, k), expected, "S({n}, {k})");
        }
    }
}

#[test]
fn test_stirling2_k2_large_n() {
    assert_eq!(xsf::stirling2::<u64>(33, 2), (1 << 32) - 1);
    assert_eq!(xsf::stirling2::<u128>(129, 2), u128::MAX);
}

#[test]
fn test_stirling2_f64_small() {
    // `S(n, k)` fits in `u128` for `n <= 43`
    for n in 0..=43 {
        for k in 0..=n + 1 {
            let s0: u128 = xsf::stirling2(n, k);
            xsref::assert_close(stirling2_f64((n, k)), s0 as f64, 4.0 * f64::EPSILON, (n, k));
        }
    }
    // exact values from `mpmath.stirling2`
    xsref::assert_cases(
        stirling2_f64,
        4.0 * f64::EPSILON,
        &[((50, 10), 2.615_471_651_586_288e43), ((50, 25), 7.453_802_153_273_2e42)],
    );
}

#[test]
fn test_stirling2_f64_dp_large_n() {
    // `50 < n <= 219`, exact values
    xsref::assert_cases(
        stirling2_f64,
        2e-15,
        &[
            ((51, 7), 2.491_134_287_812_361_2e39),
            ((52, 7), 1.744_467_199_136_095_8e40),
            ((150, 12), 1.573_398_590_522_490_7e153),
            ((219, 54), 4.190_119_213_575_601e307),
            ((219, 110), 2.071_041_889_974_642e260),
        ],
    );
}

#[test]
fn test_stirling2_f64_temme() {
    xsref::assert_cases(
        stirling2_f64,
        0.0,
        &[((60, 0), 0.0), ((60, 61), 0.0), ((100, 1), 1.0), ((100, 100), 1.0)],
    );
    // exact values from `mpmath.stirling2`
    xsref::assert_cases(
        stirling2_f64,
        2e-5,
        &[
            ((51, 2), 1_125_899_906_842_623.0),
            ((51, 25), 2.297_427_976_320_779e44),
            ((100, 3), 8.589_625_345_533_522e46),
            ((100, 50), 4.309_832_370_093_663_6e101),
            ((100, 99), 4_950.0),
            ((1000, 990), 2.361_810_141_115_116_3e50),
        ],
    );
}

#[test]
fn test_stirling2_biguint() {
    assert_eq!(
        xsf::stirling2::<BigUint>(60, 30).to_string(),
        "956352885509440274475273302536897620138631741164099440"
    );
    assert_eq!(
        xsf::stirling2::<BigUint>(131, 2).to_string(),
        "1361129467683753853853498429727072845823"
    );
}
