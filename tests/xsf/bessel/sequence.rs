use num_complex::{Complex64, c64};
use xsf::{
    bessel_i, bessel_i_seq, bessel_ie, bessel_ie_seq, bessel_j, bessel_j_seq, bessel_je,
    bessel_je_seq, bessel_k, bessel_k_seq, bessel_ke, bessel_ke_seq, bessel_y, bessel_y_seq,
    bessel_ye, bessel_ye_seq, hankel_1, hankel_1_seq, hankel_1e, hankel_1e_seq, hankel_2,
    hankel_2_seq, hankel_2e, hankel_2e_seq,
};
use xsref::np_assert_allclose;

fn assert_same_bits(actual: Complex64, expected: Complex64) {
    for (a, b) in [(actual.re, expected.re), (actual.im, expected.im)] {
        assert!(a.to_bits() == b.to_bits() || a.is_nan() && b.is_nan(), "{a:?} != {b:?}");
    }
}

#[test]
fn bessel_sequence_families() {
    let (v, z) = (0.375, c64(3.0, -2.0));
    macro_rules! check {
        ($seq:ident, $scalar:ident, $re:literal, $im:literal) => {{
            let values = $seq::<10, _>(v, z);
            for (i, value) in values.into_iter().enumerate() {
                let expected = $scalar(v + i as f64, z);
                assert!((value - expected).norm() <= 2e-13 * expected.norm());
            }
            np_assert_allclose!([values[1]], [c64($re, $im)], rtol = 2e-13);
            assert!($seq::<0, _>(f64::NAN, z).is_empty());
            let cases = [(-0.5, z), (-0.0, z), (v, z), (v, c64(0.0, 0.0))];
            for (v, z) in cases {
                assert_same_bits($seq::<1, _>(v, z)[0], $scalar(v, z));
            }
            assert_same_bits($seq::<3, _>(-0.5, z)[0], $scalar(-0.5, z));
            for (v, z) in [(f64::NAN, z), (f64::INFINITY, z), (v, c64(f64::NAN, 1.0))] {
                assert_same_bits($seq::<1, _>(v, z)[0], $scalar(v, z));
                for (i, value) in $seq::<2, _>(v, z).into_iter().enumerate() {
                    assert_same_bits(value, $scalar(v + i as f64, z));
                }
            }
        }};
    }

    // Arb at order 1.375, z = 3 - 2i.
    check!(bessel_j_seq, bessel_j, 1.209_135_275_461_916_5, 0.751_382_995_323_611_6);
    check!(bessel_je_seq, bessel_je, 0.163_638_664_976_018_17, 0.101_688_630_491_295_41);
    check!(bessel_y_seq, bessel_y, 0.746_378_365_483_306_4, -1.144_356_172_958_177_3);
    check!(bessel_ye_seq, bessel_ye, 0.101_011_327_494_363_28, -0.154_871_766_790_861_07);
    check!(bessel_i_seq, bessel_i, -1.026_921_270_167_367_8, -3.304_187_855_880_573);
    check!(bessel_ie_seq, bessel_ie, -0.051_127_399_486_236_42, -0.164_505_826_680_991_84);
    check!(bessel_k_seq, bessel_k, -0.028_817_852_413_467_22, 0.026_594_700_903_384_758);
    check!(bessel_ke_seq, bessel_ke, 0.726_593_318_355_395_5, 0.304_028_714_534_983_37);
    check!(hankel_1_seq, hankel_1, 2.353_491_448_420_093_5, 1.497_761_360_806_918);
    check!(hankel_1e_seq, hankel_1e, -0.286_717_917_833_507_7, -0.245_619_632_165_121_45);
    check!(hankel_2_seq, hankel_2, 0.064_779_102_503_739_15, 0.005_004_629_840_305_268);
    check!(hankel_2e_seq, hankel_2e, -0.479_084_812_681_522_8, 0.030_938_579_926_369_038);
}

#[test]
fn bessel_sequence_same_kernel() {
    let z = c64(0.75, 0.25);
    // The top-order J and I use the same series seed as their scalar calls.
    assert_same_bits(bessel_j_seq::<3, _>(0.5, z)[2], bessel_j(2.5, z));
    assert_same_bits(bessel_i_seq::<2, _>(0.5, z)[1], bessel_i(1.5, z));
    // The half-integer K kernel computes these two orders from the same closed-form seed.
    for (i, value) in bessel_k_seq::<2, _>(0.5, z).into_iter().enumerate() {
        assert_same_bits(value, bessel_k(0.5 + i as f64, z));
    }
    for (i, value) in bessel_k_seq::<2, _>(0.5, 0.75).into_iter().enumerate() {
        assert_eq!(value.to_bits(), bessel_k(0.5 + i as f64, 0.75).to_bits());
    }
}

#[test]
fn bessel_sequence_real_arguments() {
    for (seq, one, scalar) in [
        (
            bessel_j_seq::<10, f64> as fn(f64, f64) -> [f64; 10],
            bessel_j_seq::<1, f64> as fn(f64, f64) -> [f64; 1],
            bessel_j::<f64> as fn(f64, f64) -> f64,
        ),
        (bessel_je_seq, bessel_je_seq, bessel_je),
        (bessel_y_seq, bessel_y_seq, bessel_y),
        (bessel_ye_seq, bessel_ye_seq, bessel_ye),
        (bessel_i_seq, bessel_i_seq, bessel_i),
        (bessel_ie_seq, bessel_ie_seq, bessel_ie),
        (bessel_k_seq, bessel_k_seq, bessel_k),
        (bessel_ke_seq, bessel_ke_seq, bessel_ke),
    ] {
        for (v, x) in [
            (0.0, -2.0),
            (-0.25, 3.0),
            (0.25, 0.0),
            (0.25, 3.0),
            (1.0, 1e-160),
            (7.25, 100.0),
            (10.25, 100.0),
        ] {
            assert_eq!(one(v, x)[0].to_bits(), scalar(v, x).to_bits());
            for (i, value) in seq(v, x).into_iter().enumerate() {
                let expected = scalar(v + i as f64, x);
                assert!(
                    value.to_bits() == expected.to_bits()
                        || value.is_nan() && expected.is_nan()
                        || expected.is_normal()
                            && (value - expected).abs() <= 2e-13 * expected.abs(),
                    "v = {v} + {i}, x = {x}, got {value}, expected {expected}",
                );
            }
        }
        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let expected = scalar(v, 0.0);
            assert_eq!(one(v, 0.0)[0].to_bits(), expected.to_bits());
            assert_eq!(seq(v, 0.0).map(f64::to_bits), [expected.to_bits(); 10]);
        }
    }

    let z = c64(2.0, 0.0);
    assert_eq!(hankel_1_seq::<4, _>(0.25, 2.0), hankel_1_seq::<4, _>(0.25, z));
    assert_eq!(hankel_2e_seq::<4, _>(0.25, 2.0), hankel_2e_seq::<4, _>(0.25, z));
}

#[test]
fn bessel_sequence_large_argument_dispatch() {
    let actual = bessel_j_seq::<50, _>(40.0, c64(3600.0, 2.0))[0];
    // Arb at the binary64 inputs and order.
    let want = c64(0.033_830_312_059_936_724, 0.035_525_304_343_833_25);
    assert!((actual - want).norm() <= 2e-15 * want.norm());
}

#[test]
fn bessel_sequence_hankel_uniform_dispatch() {
    let actual = bessel_ye_seq::<50, _>(48.1, c64(57.0, 1e-10))[49];
    // Arb at the binary64 inputs and order.
    let want = c64(-1_949_108_441_475.870_4, 267.884_762_067_169_5);
    assert!((actual - want).norm() <= 2.5e-14 * want.norm());
}

#[test]
fn bessel_sequence_scaled_j_turning_point() {
    let actual = bessel_je_seq::<50, _>(800.1, c64(850.0, 0.001))[37];
    // Arb at the binary64 inputs and order.
    let want = c64(0.050_739_653_033_984_596, -8.073_264_514_222_089e-6);
    assert!((actual - want).norm() <= 1e-13 * want.norm());
}

#[test]
fn bessel_sequence_scaled_j_uniform_seeds() {
    // Arb at the binary64 inputs and orders.
    for (v, x, i, want) in [
        (820.1, 850.0, 7, c64(-0.019_801_464_638_172_894, -0.001_689_455_444_054_624_7)),
        (1634.1, 1650.0, 0, c64(0.015_482_005_792_650_78, -0.001_856_660_486_513_651_6)),
    ] {
        let actual = bessel_je_seq::<10, _>(v, c64(x, 1.0))[i];
        assert!((actual - want).norm() <= 8e-14 * want.norm(), "v = {v} + {i}, x = {x}");
    }
}

#[test]
fn bessel_sequence_scaled_j_uni1_seeds() {
    let actual = bessel_je_seq::<30, _>(100.0, c64(1.0, 700.0))[19];
    // Arb at order 119 and the binary64 argument.
    let want = c64(-5.269_131_684_823_752e-7, -3.282_551_189_499_802e-7);
    assert!((actual - want).norm() <= 1.5e-14 * want.norm());
}

#[test]
fn bessel_sequence_real_scalar_paths() {
    let (v, x) = (7.25, 100.0);
    for (i, value) in bessel_j_seq::<10, _>(v, x).into_iter().enumerate().skip(3) {
        assert_eq!(value.to_bits(), bessel_j(v + i as f64, x).to_bits());
    }
    for (i, value) in bessel_y_seq::<10, _>(v, x).into_iter().enumerate().skip(3) {
        assert_eq!(value.to_bits(), bessel_y(v + i as f64, x).to_bits());
    }
    for (i, value) in bessel_i_seq::<10, _>(v, x).into_iter().enumerate() {
        assert_eq!(value.to_bits(), bessel_i(v + i as f64, x).to_bits());
    }
}

#[test]
fn bessel_sequence_range_errors() {
    let tiny = c64(1e-160, 1e-160);
    let values = bessel_k_seq::<4, _>(0.0, tiny);
    assert!(values[0].re.is_finite() && !values[3].is_finite());
    for (i, value) in values.into_iter().enumerate() {
        assert_same_bits(value, bessel_k(i as f64, tiny));
    }

    let z = c64(1e-155, 1e-155);
    let values = bessel_j_seq::<4, _>(0.0, z);
    assert!(values[2].im.is_subnormal());
    assert_eq!(values[3], c64(0.0, 0.0));
    assert_same_bits(values[2], bessel_j(2.0, z));

    let z = c64(720.0, 0.0);
    let values = bessel_k_seq::<4, _>(0.0, z);
    assert!(values[0].re.is_subnormal());
    assert_same_bits(values[0], bessel_k(0.0, z));

    let z = c64(720.0, 1.0);
    for (i, value) in bessel_i_seq::<4, _>(0.375, z).into_iter().enumerate() {
        let expected = bessel_i(0.375 + i as f64, z);
        assert!(expected.re.is_infinite() || expected.im.is_infinite());
        assert_same_bits(value, expected);
    }

    // At 750 the damping underflows alone, and at 1200 the unscaled J overflows.
    for y in [750.0, 1200.0] {
        let z = c64(850.0, y);
        for (i, value) in bessel_je_seq::<10, _>(800.1, z).into_iter().enumerate() {
            let expected = bessel_je(800.1 + i as f64, z);
            assert!((value - expected).norm() <= 2e-12 * expected.norm());
        }
    }

    let zero = c64(0.0, 0.0);
    assert_eq!(bessel_j_seq::<3, _>(0.0, zero), [c64(1.0, 0.0), zero, zero]);
    assert_same_bits(hankel_2_seq::<2, _>(0.0, zero)[0], c64(f64::NAN, f64::INFINITY));

    // AMOS reports loss of significance at this argument but still returns values.
    let z = c64(60_000.0, 2.0);
    for (i, value) in bessel_ke_seq::<4, _>(0.5, z).into_iter().enumerate() {
        let expected = bessel_ke(0.5 + i as f64, z);
        assert!((value - expected).norm() <= 2e-13 * expected.norm());
    }
}
