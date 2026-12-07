fn gen_harmonic((n, a): (u64, f64)) -> f64 {
    xsf::gen_harmonic(n, a)
}

fn normalized_gen_harmonic((j, k, n, a): (u64, u64, u64, f64)) -> f64 {
    xsf::normalized_gen_harmonic(j, k, n, a)
}

#[test]
fn test_gen_harmonic() {
    // mpmath: sum(mpf(i)**-a for i in range(1, n + 1))
    xsref::assert_cases(
        gen_harmonic,
        1e-15,
        &[
            ((2, 2.0), 1.25),
            ((10, 0.5), 5.020_997_899_292_666_5),
            ((100, -1.5), 40_501.224_515_318_936),
            ((1000, 1.0), 7.485_470_860_550_345),
            ((1000, 2.0), 1.643_934_566_681_56),
            ((10, 1.01), 2.902_261_421_419_068_7),
            ((1_000_000_000_000_000, 3.0), 1.202_056_903_159_594_2),
            ((7, -0.25), 9.606_504_613_320_602),
        ],
    );

    xsref::assert_nan(gen_harmonic, &[(0, 2.0), (2, f64::NAN)]);
    xsref::assert_cases(
        gen_harmonic,
        0.0,
        &[
            ((1, f64::NAN), 1.0),
            ((5, f64::INFINITY), 1.0),
            ((5, f64::NEG_INFINITY), f64::INFINITY),
            ((5, 0.0), 5.0),
        ],
    );
}

#[test]
fn test_normalized_gen_harmonic() {
    // mpmath: H(j..k, a) / H(1..n, a)
    xsref::assert_cases(
        normalized_gen_harmonic,
        1e-15,
        &[
            ((1, 1, 2, 2.0), 0.8),
            ((2, 5, 10, 0.5), 0.444_467_552_195_255_47),
            ((3, 50, 100, -1.5), 0.178_880_381_185_630_27),
            ((10, 100, 1000, 1.0), 0.315_064_918_106_964_85),
            ((1, 10, 1000, 2.0), 0.942_718_623_098_786_7),
            ((5, 8, 10, 1.01), 0.214_675_893_759_013_25),
            ((10, 20, 1_000_000_000_000, 3.0), 0.003_607_030_809_312_731),
        ],
    );

    xsref::assert_nan(
        normalized_gen_harmonic,
        &[(0, 1, 1, 2.0), (2, 1, 3, 2.0), (1, 3, 2, 2.0), (1, 2, 3, f64::NEG_INFINITY)],
    );
    xsref::assert_cases(
        normalized_gen_harmonic,
        0.0,
        &[
            ((1, 1, 1, f64::NAN), 1.0),
            ((1, 2, 3, f64::INFINITY), 1.0),
            ((2, 2, 3, f64::INFINITY), 0.0),
            ((1, 1, 3, f64::NEG_INFINITY), 0.0),
            ((2, 3, 4, 0.0), 0.5),
        ],
    );
}

#[test]
fn test_gen_harmonic_long_ranges() {
    // Arb: digamma difference at a = 1; Hurwitz zeta difference otherwise.
    let n = 1_000_000_000_000_000;
    xsref::assert_cases(
        gen_harmonic,
        1e-15,
        &[
            ((n, 1.0), 35.115_992_059_812_22),
            ((160, 1.0), 5.655_511_224_939_742),
            ((161, 1.0), 5.661_722_405_063_966),
            ((161, -0.5), 1_368.047_009_011_938_4),
            ((n, 1.0 + f64::EPSILON), 35.115_992_059_812_086),
        ],
    );

    xsref::assert_cases(
        normalized_gen_harmonic,
        1e-15,
        &[
            ((1, n / 2, n, 1.0), 0.980_261_210_351_701_8),
            ((1, 80, 160, 1.0), 0.877_989_465_753_102_2),
            ((1, 80, 161, 1.0), 0.877_026_269_338_865_1),
            ((n - 160, n, n, 1.0 + f64::EPSILON), 4.584_805_684_139_148e-15),
            // Exact ratio of integer sums of i^16.
            ((1, 160, 161, -16.0), 0.899_788_239_429_473_4),
        ],
    );
    xsref::assert_cases(normalized_gen_harmonic, 0.0, &[((1, 1, n, -1.25e14), 0.0)]);
}

#[test]
fn test_normalized_gen_harmonic_near_one() {
    let cases = [
        // Arb: Hurwitz zeta differences at the exact binary64 exponent.
        ((1, 100_000_000_000_213, 100_000_000_000_214, 0.99), 0.999_999_999_999_999_7),
        // Arb: 0.9999999999999992798922492629 rounds to this value.
        ((1, 41_243_827_704_392, 41_243_827_704_393, 1.0033), 0.999_999_999_999_999_3),
    ];
    for (input, expected) in cases {
        let ratio = normalized_gen_harmonic(input);
        xsref::assert_close(ratio, expected, 1e-15, input);
        assert!(ratio <= 1.0, "{input:?}");
    }
}
