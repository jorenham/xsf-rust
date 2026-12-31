use num_complex::{Complex64, c64};
use xsf::{
    bessel_i, bessel_i_seq, bessel_ie, bessel_ie_seq, bessel_j, bessel_j_seq, bessel_je,
    bessel_je_seq, bessel_k, bessel_k_seq, bessel_ke, bessel_ke_seq, bessel_y, bessel_y_seq,
    bessel_ye, bessel_ye_seq, hankel_1, hankel_1_seq, hankel_1e, hankel_1e_seq, hankel_2,
    hankel_2_seq, hankel_2e, hankel_2e_seq,
};
use xsref::{assert_cases, assert_close};

type Seq<const N: usize> = fn(f64, Complex64) -> [Complex64; N];
type Scalar = fn(f64, Complex64) -> Complex64;

#[test]
fn bessel_sequence_families() {
    let (v, z) = (0.375, c64(3.0, -2.0));
    // Arb at order 1.375, z = 3 - 2i.
    let families: [(Seq<10>, Scalar, Complex64); 12] = [
        (bessel_j_seq, bessel_j, c64(1.209_135_275_461_916_5, 0.751_382_995_323_611_6)),
        (bessel_je_seq, bessel_je, c64(0.163_638_664_976_018_17, 0.101_688_630_491_295_41)),
        (bessel_y_seq, bessel_y, c64(0.746_378_365_483_306_4, -1.144_356_172_958_177_3)),
        (bessel_ye_seq, bessel_ye, c64(0.101_011_327_494_363_28, -0.154_871_766_790_861_07)),
        (bessel_i_seq, bessel_i, c64(-1.026_921_270_167_367_8, -3.304_187_855_880_573)),
        (bessel_ie_seq, bessel_ie, c64(-0.051_127_399_486_236_42, -0.164_505_826_680_991_84)),
        (bessel_k_seq, bessel_k, c64(-0.028_817_852_413_467_22, 0.026_594_700_903_384_758)),
        (bessel_ke_seq, bessel_ke, c64(0.726_593_318_355_395_5, 0.304_028_714_534_983_37)),
        (hankel_1_seq, hankel_1, c64(2.353_491_448_420_093_5, 1.497_761_360_806_918)),
        (hankel_1e_seq, hankel_1e, c64(-0.286_717_917_833_507_7, -0.245_619_632_165_121_45)),
        (hankel_2_seq, hankel_2, c64(0.064_779_102_503_739_15, 0.005_004_629_840_305_268)),
        (hankel_2e_seq, hankel_2e, c64(-0.479_084_812_681_522_8, 0.030_938_579_926_369_038)),
    ];
    for (seq, scalar, arb) in families {
        let values = seq(v, z);
        for (i, value) in values.into_iter().enumerate() {
            let expected = scalar(v + i as f64, z);
            assert!(expected.is_finite());
            assert_close(value, expected, 1.8e-13, (v + i as f64, z));
        }
        assert_close(values[1], arb, 2e-13, (v + 1.0, z));
    }

    let families: [(Seq<0>, Seq<1>, Seq<2>, Seq<3>, Scalar); 12] = [
        (bessel_j_seq, bessel_j_seq, bessel_j_seq, bessel_j_seq, bessel_j),
        (bessel_je_seq, bessel_je_seq, bessel_je_seq, bessel_je_seq, bessel_je),
        (bessel_y_seq, bessel_y_seq, bessel_y_seq, bessel_y_seq, bessel_y),
        (bessel_ye_seq, bessel_ye_seq, bessel_ye_seq, bessel_ye_seq, bessel_ye),
        (bessel_i_seq, bessel_i_seq, bessel_i_seq, bessel_i_seq, bessel_i),
        (bessel_ie_seq, bessel_ie_seq, bessel_ie_seq, bessel_ie_seq, bessel_ie),
        (bessel_k_seq, bessel_k_seq, bessel_k_seq, bessel_k_seq, bessel_k),
        (bessel_ke_seq, bessel_ke_seq, bessel_ke_seq, bessel_ke_seq, bessel_ke),
        (hankel_1_seq, hankel_1_seq, hankel_1_seq, hankel_1_seq, hankel_1),
        (hankel_1e_seq, hankel_1e_seq, hankel_1e_seq, hankel_1e_seq, hankel_1e),
        (hankel_2_seq, hankel_2_seq, hankel_2_seq, hankel_2_seq, hankel_2),
        (hankel_2e_seq, hankel_2e_seq, hankel_2e_seq, hankel_2e_seq, hankel_2e),
    ];
    for (seq0, seq1, seq2, seq3, scalar) in families {
        assert_eq!(seq0(f64::NAN, z), []);
        for (v, z) in [(-0.5, z), (-0.0, z), (v, z), (v, c64(0.0, 0.0))] {
            assert_close(seq1(v, z)[0], scalar(v, z), 0.0, (v, z));
        }
        assert_close(seq3(-0.5, z)[0], scalar(-0.5, z), 0.0, (-0.5, z));
        for (v, z) in [(f64::NAN, z), (f64::INFINITY, z), (v, c64(f64::NAN, 1.0))] {
            assert_close(seq1(v, z)[0], scalar(v, z), 0.0, (v, z));
            for (i, value) in seq2(v, z).into_iter().enumerate() {
                assert_close(value, scalar(v + i as f64, z), 0.0, (v + i as f64, z));
            }
        }
    }
}

#[test]
fn bessel_sequence_same_kernel() {
    let z = c64(0.75, 0.25);
    // The top-order J and I use the same series seed as their scalar calls.
    assert_close(bessel_j_seq::<3, _>(0.5, z)[2], bessel_j(2.5, z), 0.0, (2.5, z));
    assert_close(bessel_i_seq::<2, _>(0.5, z)[1], bessel_i(1.5, z), 0.0, (1.5, z));
    // The half-integer K kernel computes these two orders from the same closed-form seed.
    for (i, value) in bessel_k_seq::<2, _>(0.5, z).into_iter().enumerate() {
        assert_close(value, bessel_k(0.5 + i as f64, z), 0.0, (0.5 + i as f64, z));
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
                let rtol = if expected.is_normal() { 1.8e-13 } else { 0.0 };
                assert_close(value, expected, rtol, (v, i, x));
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
fn hankel_sequence_real_large_order() {
    // Arb at the binary64 inputs, on the upper lip of the cut and across the turning point.
    let (v, x) = (63.45, -1493.0);
    assert_close(
        [
            hankel_1_seq::<4, _>(93.0, 1140.0)[3],
            hankel_1e_seq::<4, _>(93.0, 1140.0)[3],
            hankel_2_seq::<4, _>(v, x)[1],
            hankel_2e_seq::<4, _>(v, x)[1],
            // subnormal J_(v - 1) at the seed
            hankel_1e_seq::<2, _>(2380.0, 1428.0)[1],
            // Subnormal J_v with finite Y at both orders.
            hankel_1e_seq::<2, _>(1900.0, 1044.0)[0],
            hankel_2e_seq::<2, _>(2052.0, 1164.0)[0],
        ],
        [
            c64(0.022_746_608_332_916_588, -0.006_559_024_454_630_444),
            c64(-0.023_510_435_191_587_287, -0.002_772_801_750_887_482_5),
            c64(0.004_463_451_406_743_066, -0.014_400_230_352_596_112),
            c64(0.006_461_354_120_176_812, 0.013_621_304_475_044_272),
            c64(-2.434_914_046_758_712_6e307, 3.583_907_408_817_164_7e306),
            c64(-1.080_250_470_710_761_9e304, -7.070_627_483_083_067e303),
            c64(-1.048_157_130_013_802_1e305, -4.186_661_051_288_328e303),
        ],
        2e-15,
        [(93.0, 1140.0), (v, x), (2380.0, 1428.0), (1900.0, 1044.0), (2052.0, 1164.0)],
    );
    // J recurs downward from order 102 across x = 80.
    let h = hankel_1e_seq::<100, _>(3.0, 80.0)[99];
    assert_close([h.re, h.im], [4_605.372_492_876_4, 511.500_332_980_215_2], 2e-15, (3, 80));
    // The unscaled integer orders on the cut keep the scalar path.
    let h = hankel_2_seq::<100, _>(3.0, -80.0)[99];
    assert_close(h, hankel_2(102.0, -80.0), 0.0, (3, -80));
}

#[test]
fn bessel_sequence_hankel_real_small_part() {
    // Arb at the binary64 inputs and orders.
    assert_cases(
        |(v, x, i)| {
            let h = hankel_1_seq::<4, _>(v, x)[i];
            [h.re, h.im]
        },
        1e-14,
        &[
            ((30.5, 0.1, 0), [1.415_666_170_541_475_3e-73, -7.372_109_388_130_082e70]),
            ((4.5, -1.0, 3), [112_065.162_424_278_78, -3.821_974_121_348_042_4e-7]),
            ((30.3, 0.1, 1), [8.176_900_398_455_34e-76, -1.243_710_499_850_807_4e73]),
        ],
    );
    assert_cases(
        |(v, x, i)| {
            let h = hankel_2_seq::<4, _>(v, x)[i];
            [h.re, h.im]
        },
        1e-14,
        &[
            ((15.3, 2.0, 3), [6.164_672_608_986_066e-17, 283_861_419_156_056.56]),
            ((8.5, -0.5, 2), [761_508_842_905.837_8, 3.985_505_157_188_120_6e-14]),
            ((30.3, 1.0, 0), [1.013_275_216_118_536_6e-42, 1.037_330_116_645_748_3e40]),
        ],
    );
}

#[test]
fn bessel_sequence_large_argument_dispatch() {
    assert_cases(
        |(v, z)| bessel_j_seq::<50, _>(v, z)[0],
        1.8e-15,
        // Arb at the binary64 inputs and order.
        &[((40.0, c64(3600.0, 2.0)), c64(0.033_830_312_059_936_724, 0.035_525_304_343_833_25))],
    );
}

#[test]
fn bessel_sequence_hankel_uniform_dispatch() {
    assert_cases(
        |(v, z)| bessel_ye_seq::<50, _>(v, z)[49],
        2.25e-14,
        // Arb at the binary64 inputs and order.
        &[((48.1, c64(57.0, 1e-10)), c64(-1_949_108_441_475.870_4, 267.884_762_067_169_5))],
    );
}

#[test]
fn bessel_sequence_k_large_argument_dispatch() {
    assert_cases(
        |(v, z)| bessel_k_seq::<8, _>(v, z)[7],
        5e-15,
        // Arb at the order plus 7 and the binary64 argument, continued to Re(z) < 0.
        &[
            ((100.0, c64(10.0, 1e6)), c64(5.163_588_135_004_966_5e-8, -2.390_373_789_457_413e-8)),
            ((1e5, c64(-1.0, 1e10)), c64(2.430_982_300_907_083_7e-5, -2.386_844_618_063_308e-5)),
        ],
    );
}

#[test]
fn bessel_sequence_k_large_phase_near_underflow() {
    assert_cases(
        |(v, z)| bessel_k_seq::<8, _>(v, z)[7],
        1e-13,
        // Arb at order 10007 and the binary64 argument.
        &[(
            (1e4, c64(690.0, 6e7)),
            c64(1.944_487_845_238_568_3e-304, 2.926_915_438_731_949_7e-304),
        )],
    );
}

#[test]
fn bessel_sequence_scaled_j_turning_point() {
    assert_cases(
        |(v, z)| bessel_je_seq::<50, _>(v, z)[37],
        9e-14,
        // Arb at the binary64 inputs and order.
        &[((800.1, c64(850.0, 0.001)), c64(0.050_739_653_033_984_596, -8.073_264_514_222_089e-6))],
    );
}

#[test]
fn bessel_sequence_scaled_j_uniform_seeds() {
    assert_cases(
        |(v, x, i)| bessel_je_seq::<10, _>(v, c64(x, 1.0))[i],
        7.2e-14,
        // Arb at the binary64 inputs and orders.
        &[
            ((820.1, 850.0, 7), c64(-0.019_801_464_638_172_894, -0.001_689_455_444_054_624_7)),
            ((1634.1, 1650.0, 0), c64(0.015_482_005_792_650_78, -0.001_856_660_486_513_651_6)),
        ],
    );
}

#[test]
fn bessel_sequence_scaled_j_uni1_seeds() {
    assert_cases(
        |(v, z)| bessel_je_seq::<30, _>(v, z)[19],
        1.35e-14,
        // Arb at order 119 and the binary64 argument.
        &[((100.0, c64(1.0, 700.0)), c64(-5.269_131_684_823_752e-7, -3.282_551_189_499_802e-7))],
    );
}

#[test]
fn bessel_i_seq_below_amos_underflow() {
    // Arb
    assert_cases(
        |i| bessel_i_seq::<8, _>(290.0, c64(20.0, 5.0))[i],
        5e-13,
        &[(6, c64(-2.553_721_470_913_290_4e-305, -1.156_465_008_444_385_5e-305))],
    );
}

#[test]
fn bessel_j_seq_below_amos_underflow() {
    // Arb
    assert_cases(
        |i| bessel_j_seq::<40, _>(526.0, c64(-36.0, 106.0))[i],
        5e-13,
        &[
            (22, c64(1.347_596_996_319_734e-305, 1.024_711_871_787_051_5e-305)),
            (28, c64(1.489_743_819_13e-311, -9.417_791_605_644e-312)),
        ],
    );
}

#[test]
fn bessel_sequence_amos_paths() {
    // Arb at the binary64 inputs and orders.
    assert_cases(
        |(v, z, i)| bessel_k_seq::<4, _>(v, z)[i],
        5e-14,
        &[
            // unk1, continued to Re z < 0
            (
                (160.0, c64(-2.0, 0.02), 3),
                c64(3.590_445_854_016_036e287, -6.050_398_212_318_747e288),
            ),
            ((100.0, c64(-50.0, 10.0), 3), c64(165_029_557_786_445.7, 128_831_483_890_089.11)),
            // kscl, with only the last order on scale
            ((52.0, c64(700.0, 0.0), 3), c64(4.041_413_842_919_201_4e-305, 0.0)),
            // kscl, then the bknu recurrence
            ((54.0, c64(700.0, 0.0), 3), c64(4.741_298_179_554_263e-305, 0.0)),
            // bknu, on scale from the first order
            ((55.0, c64(700.0, 0.0), 0), c64(4.041_413_842_919_201_4e-305, 0.0)),
        ],
    );
    // unk1, scaled and continued to Re z < 0, recurring down to tiny normal values
    assert_cases(
        |i| bessel_ke_seq::<4, _>(1040.0, c64(-675.0, 170.0))[i],
        5e-13,
        &[
            (0, c64(5.724_092_309_812_147e-295, -2.522_441_155_038_303e-295)),
            (1, c64(-2.943_682_653_930_945e-295, -2.664_881_402_607_783e-296)),
        ],
    );
    // bknu, recurring on rescaled values within the requested orders
    assert_cases(
        |(v, x)| bessel_k_seq::<5, _>(v, c64(x, 0.0))[4],
        2e-15,
        &[
            ((67.0, 666.0), c64(1.221_638_027_012_251_8e-289, 0.0)),
            ((75.0, 0.01), c64(3.422_552_879_255_136e296, 0.0)),
        ],
    );
    assert_cases(
        |(v, z, i)| bessel_i_seq::<4, _>(v, z)[i],
        2e-13,
        &[
            // seri, recurring down on scaled values
            (
                (96.0, c64(0.04, -0.06), 0),
                c64(2.956_066_055_516_01e-289, -2.978_804_613_655_468_4e-290),
            ),
            (
                (97.0, c64(0.04, -0.06), 0),
                c64(5.173_703_284_116_283e-293, -9.756_658_715_003_049e-293),
            ),
            // buni, rescaling above and within the requested orders
            ((40.0, c64(672.0, 0.0), 3), c64(2.725_707_934_467_176e289, 0.0)),
            ((55.0, c64(672.0, 0.0), 0), c64(1.136_399_190_539_923_3e289, 0.0)),
            // uni1 and uni2, restarting below an underflowing top order
            (
                (516.0, c64(1.0, -100.0), 1),
                c64(-1.393_185_545_841_552_9e-304, -5.243_974_807_006_156e-305),
            ),
        ],
    );
    // uni1 and uni2, restarting below an underflowing top order (4.1e-13 with glibc's libm)
    let seq = bessel_i_seq::<4, _>(2004.0, c64(900.0, 450.0));
    assert_close(
        seq[0],
        c64(-3.168_221_157_288_662_7e-302, 3.490_491_298_370_535_6e-302),
        5e-13,
        (2004.0, c64(900.0, 450.0)),
    );
    assert_close(
        seq[2],
        c64(-2.745_508_332_952_739_6e-303, -9.863_034_297_188_041e-306),
        5e-13,
        (2006.0, c64(900.0, 450.0)),
    );
    // uni1 and uni2, recurring down on rescaled values
    assert_cases(
        |(v, z)| bessel_i_seq::<5, _>(v, z)[0],
        2e-13,
        &[
            ((459.0, c64(80.0, 0.0)), c64(4.892_745_391_307_481e-288, 0.0)),
            (
                (501.0, c64(1.0, 100.0)),
                c64(-1.685_340_124_974_886_5e-288, 3.360_881_141_455_824e-289),
            ),
        ],
    );
    // uoik, refining the underflow test of the top order
    assert_close(
        bessel_ie_seq::<4, _>(670.0, c64(-33.0, 190.0))[0],
        c64(9.821_083_579_286_633e-296, 5.326_279_874_633_621e-296),
        1e-13,
        (670.0, c64(-33.0, 190.0)),
    );
    // unk2, refining the overflow test of the top order
    assert_close(
        hankel_2_seq::<4, _>(88.5, c64(-0.033, 0.0004))[3],
        c64(-2.511_208_946_988_868e301, -5.046_211_131_336_695e301),
        1e-13,
        (88.5, c64(-0.033, 0.0004), 3),
    );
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
fn bessel_sequence_on_imaginary_axis() {
    // AMOS loses the parts of the size of e^-40.
    let [h1, h2] = hankel_1e_seq::<2, _>(1.0, c64(0.0, -20.0));
    assert_close(
        [h1.re, h1.im, h2.re, h2.im],
        [
            7.719_578_941_027_042e-19,
            -0.175_012_444_366_577_33,
            -0.162_059_379_332_994_3,
            8.305_444_520_282_759e-19,
        ],
        1e-14,
        (1.0, c64(0.0, -20.0)),
    );
}

#[test]
fn bessel_sequence_range_errors() {
    // The real sequence falls back for an underflowing J_199(3) and for Y_1099(400) overflowing.
    let h = hankel_1e_seq::<8, _>(200.0, 3.0);
    assert_close(h[0], hankel_1e(200.0, 3.0), 0.0, (200, 3));
    let h = hankel_1e_seq::<100, _>(1000.0, 400.0);
    assert_close(h[0], hankel_1e(1000.0, 400.0), 0.0, (1000, 400));

    let tiny = c64(1e-160, 1e-160);
    let values = bessel_k_seq::<4, _>(0.0, tiny);
    assert!(values[0].re.is_finite() && !values[3].is_finite());
    for (i, value) in values.into_iter().enumerate() {
        assert_close(value, bessel_k(i as f64, tiny), 0.0, (i as f64, tiny));
    }

    let z = c64(1e-155, 1e-155);
    let values = bessel_j_seq::<4, _>(0.0, z);
    assert!(values[2].im.is_subnormal());
    assert_eq!(values[3], c64(0.0, 0.0));
    assert_close(values[2], bessel_j(2.0, z), 0.0, (2.0, z));

    let z = c64(720.0, 0.0);
    let values = bessel_k_seq::<4, _>(0.0, z);
    assert!(values[0].re.is_subnormal());
    assert_close(values[0], bessel_k(0.0, z), 0.0, (0.0, z));

    let z = c64(720.0, 1.0);
    for (i, value) in bessel_i_seq::<4, _>(0.375, z).into_iter().enumerate() {
        let expected = bessel_i(0.375 + i as f64, z);
        assert!(expected.re.is_infinite() || expected.im.is_infinite());
        assert_close(value, expected, 0.0, (0.375 + i as f64, z));
    }

    // At 750 the damping underflows alone, and at 1200 the unscaled J overflows.
    for y in [750.0, 1200.0] {
        let z = c64(850.0, y);
        for (i, value) in bessel_je_seq::<10, _>(800.1, z).into_iter().enumerate() {
            let expected = bessel_je(800.1 + i as f64, z);
            assert!(expected.is_finite());
            assert_close(value, expected, 1.8e-12, (800.1 + i as f64, z));
        }
    }

    let zero = c64(0.0, 0.0);
    assert_eq!(bessel_j_seq::<3, _>(0.0, zero), [c64(1.0, 0.0), zero, zero]);
    assert_close(
        hankel_2_seq::<2, _>(0.0, zero)[0],
        c64(f64::NAN, f64::INFINITY),
        0.0,
        (0.0, zero),
    );

    // AMOS reports loss of significance at this argument but still returns values.
    let z = c64(60_000.0, 2.0);
    for (i, value) in bessel_ke_seq::<4, _>(0.5, z).into_iter().enumerate() {
        let expected = bessel_ke(0.5 + i as f64, z);
        assert!(expected.is_finite());
        assert_close(value, expected, 1.8e-13, (0.5 + i as f64, z));
    }
}

#[test]
fn bessel_sequences_next_to_real_axis() {
    let check = |seq, scalar, v, z| check_parts::<4>(seq, scalar, v, z, 1e-14);
    // a complex step off the positive real axis, and on the cut
    check(bessel_j_seq, bessel_j, 0.5, c64(3.0, 1e-20));
    check(bessel_je_seq, bessel_je, 0.5, c64(3.0, 1e-20));
    check(bessel_y_seq, bessel_y, 0.5, c64(3.0, 1e-20));
    check(bessel_ye_seq, bessel_ye, 0.5, c64(3.0, 1e-20));
    check(bessel_i_seq, bessel_i, 0.5, c64(-3.0, 1e-20));
    check(bessel_ie_seq, bessel_ie, 0.5, c64(-3.0, 1e-20));
    check(bessel_k_seq, bessel_k, 0.5, c64(-3.0, 1e-20));
    check(bessel_ke_seq, bessel_ke, 0.5, c64(-3.0, 1e-20));
    check(hankel_1_seq, hankel_1, 5.0, c64(0.1, 1e-20));
    check(hankel_2_seq, hankel_2, 5.0, c64(0.1, 1e-20));
}

/// Compares both parts with the scalar function
fn check_parts<const N: usize>(seq: Seq<N>, scalar: Scalar, v: f64, z: Complex64, rtol: f64) {
    let parts = |w: Complex64| [w.re, w.im];
    for (i, value) in seq(v, z).into_iter().enumerate() {
        let v = v + i as f64;
        assert_close(parts(value), parts(scalar(v, z)), rtol, (v, z));
    }
}

#[test]
fn bessel_sequences_next_to_imaginary_axis() {
    check_parts::<12>(bessel_j_seq, bessel_j, 1.0, c64(3e-17, 2.2), 1e-14);
    check_parts::<12>(bessel_je_seq, bessel_je, 1.0, c64(-3e-17, -69.0), 1e-14);
    check_parts::<8>(bessel_y_seq, bessel_y, 0.0, c64(1e-14, -5.0), 1e-14);
    check_parts::<8>(bessel_ye_seq, bessel_ye, 0.0, c64(-1e-17, 18.0), 1e-14);
    check_parts::<8>(bessel_i_seq, bessel_i, 1.0, c64(1e-16, 3.0), 1e-14);
    check_parts::<20>(bessel_i_seq, bessel_i, 0.0, c64(-1e-14, 111.7), 1e-14);
    check_parts::<8>(bessel_ie_seq, bessel_ie, 1.0, c64(-1e-16, -30.0), 1e-14);
    check_parts::<8>(bessel_ke_seq, bessel_ke, 0.0, c64(1e-14, 5.0), 1e-14);
    check_parts::<8>(hankel_1_seq, hankel_1, 0.0, c64(1e-18, -19.0), 1e-14);
    check_parts::<8>(hankel_1e_seq, hankel_1e, 0.0, c64(-1e-14, 5.0), 1e-14);
    check_parts::<8>(hankel_2_seq, hankel_2, 0.0, c64(1e-14, -5.0), 1e-14);
    check_parts::<8>(hankel_2e_seq, hankel_2e, 0.0, c64(1e-14, 7.0), 1e-14);
    // orders below and above |z|
    check_parts::<4>(bessel_k_seq, bessel_k, 0.0, c64(-1e-14, 9.0), 1e-14);
    check_parts::<4>(bessel_k_seq, bessel_k, 8.0, c64(3e-17, -2.8), 1e-14);
    // K underflows in AMOS.
    check_parts::<4>(bessel_y_seq, bessel_y, 0.0, c64(0.0, 703.0), 5e-14);
    // Only the orders up to 5 are next to the axis.
    let i = bessel_i_seq::<12, _>(0.0, c64(4e-5, 3.0))[5];
    assert_close([i.re, i.im], [2.412_805_031_683_08e-6, 0.043_028_434_831_936_954], 1e-14, 5);
    // two batches
    check_parts::<51>(bessel_i_seq, bessel_i, 10.0, c64(1e-17, 2.0), 1e-14);
}
