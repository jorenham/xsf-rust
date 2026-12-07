xsref::tests! {
    test_prolate_segv: "prolate_segv", "d_d_d-d", |x| {
        xsref::with_int(x[0], |m| xsref::with_int(x[1], |n| xsf::prolate_segv(m, n, x[2])))
    };

    // https://github.com/scipy/xsref/issues/9
    // test_oblate_segv: "oblate_segv", "d_d_d-d", |x| {
    //     xsf::oblate_segv(x[0] as u64, x[1] as u64, x[2])
    // };

    test_prolate_aswfa_nocv: "prolate_aswfa_nocv", "d_d_d_d-d_d", |x| {
        xsf::prolate_aswfa_nocv(x[0] as u64, x[1] as u64, x[2], x[3])
    };
    test_oblate_aswfa_nocv: "oblate_aswfa_nocv", "d_d_d_d-d_d", |x| {
        xsf::oblate_aswfa_nocv(x[0] as u64, x[1] as u64, x[2], x[3])
    };
    test_prolate_radial1_nocv: "prolate_radial1_nocv", "d_d_d_d-d_d", |x| {
        xsf::prolate_radial1_nocv(x[0] as u64, x[1] as u64, x[2], x[3])
    };
    test_oblate_radial1_nocv: "oblate_radial1_nocv", "d_d_d_d-d_d", |x| {
        xsf::oblate_radial1_nocv(x[0] as u64, x[1] as u64, x[2], x[3])
    };
    test_prolate_radial2_nocv: "prolate_radial2_nocv", "d_d_d_d-d_d", |x| {
        xsf::prolate_radial2_nocv(x[0] as u64, x[1] as u64, x[2], x[3])
    };
    test_oblate_radial2_nocv: "oblate_radial2_nocv", "d_d_d_d-d_d", |x| {
        xsf::oblate_radial2_nocv(x[0] as u64, x[1] as u64, x[2], x[3])
    };
    test_prolate_aswfa: "prolate_aswfa", "d_d_d_d_d-d_d", |x| {
        xsf::prolate_aswfa(x[0] as u64, x[1] as u64, x[2], x[3], x[4])
    };
    test_oblate_aswfa: "oblate_aswfa", "d_d_d_d_d-d_d", |x| {
        xsf::oblate_aswfa(x[0] as u64, x[1] as u64, x[2], x[3], x[4])
    };
    test_prolate_radial1: "prolate_radial1", "d_d_d_d_d-d_d", |x| {
        xsf::prolate_radial1(x[0] as u64, x[1] as u64, x[2], x[3], x[4])
    };
    test_oblate_radial1: "oblate_radial1", "d_d_d_d_d-d_d", |x| {
        xsf::oblate_radial1(x[0] as u64, x[1] as u64, x[2], x[3], x[4])
    };
    test_prolate_radial2: "prolate_radial2", "d_d_d_d_d-d_d", |x| {
        xsf::prolate_radial2(x[0] as u64, x[1] as u64, x[2], x[3], x[4])
    };
    test_oblate_radial2: "oblate_radial2", "d_d_d_d_d-d_d", |x| {
        xsf::oblate_radial2(x[0] as u64, x[1] as u64, x[2], x[3], x[4])
    };
}

#[test]
fn test_prolate_radial1_near_endpoint() {
    // High-precision spherical Bessel expansions with characteristic values
    // computed from the eigenvalues of the angular recurrence.
    for (m, n, c, x, expected) in [
        (1, 1, 30.0, 1.1, (0.009_657_872_296_166_724, 3.253_369_651_472_87)),
        (0, 1, 35.0, 1.0_f64.next_up(), (0.211_848_755_132_692_67, -118.823_660_936_291_19)),
        (3, 3, 50.0, 1.0001, (0.001_228_111_989_862_462_7, 18.043_563_584_148_306)),
    ] {
        let actual = xsf::prolate_radial1_nocv(m, n, c, x);
        let cv = xsf::prolate_segv(m, n, c);
        assert_eq!(actual, xsf::prolate_radial1(m, n, c, cv, x));
        assert!((actual.0 - expected.0).abs() <= 1e-12 * expected.0.abs(), "{actual:?}");
        assert!((actual.1 - expected.1).abs() <= 1e-12 * expected.1.abs(), "{actual:?}");
    }
}

#[test]
fn test_radial1_matching_coefficient_rescale() {
    // Angular eigenvector and spherical Bessel expansions at 90 decimal digits.
    let (value, derivative) = xsf::prolate_radial1_nocv(2, 130, 5.0, 30.0);
    let expected = [0.008_643_531_359_915_08, 0.008_964_805_883_160_51];
    xsref::np_assert_allclose!([value, derivative], expected, rtol = 1e-13);

    let expected = [0.005_795_475_310_634_448, -1.732_746_487_595_648_8e-11];
    for radial in [xsf::prolate_radial1, xsf::oblate_radial1] {
        let (value, derivative) = radial(2, 42, 5e-9, 1806.0, 3e10);
        xsref::np_assert_allclose!([value, derivative], expected, rtol = 1e-13);
    }
}

#[test]
fn test_prolate_radial1_large_argument() {
    let (c, x) = (7.1, 100_000_000.3);
    for (n, expected) in [
        (0, [-5.654_831_079_956_618e-10, 9.158_620_860_289_698e-9]),
        (1, [-1.289_946_604_438_861_8e-9, -4.014_929_969_738_86e-9]),
    ] {
        let (value, derivative) = xsf::prolate_radial1_nocv(0, n, c, x);
        xsref::np_assert_allclose!([value, derivative], expected, rtol = 1e-13);
    }
}

#[test]
fn test_prolate_radial1_near_stationary_point() {
    let (r, dr) = xsf::prolate_radial1_nocv(3, 3, 50.0, 10.038_989_929_290_016);
    assert!((r - -0.001_997_316_996_806_716_4).abs() <= 2e-15, "{r}");
    assert!((dr - 1.162_831_941_014_855e-15).abs() <= 2e-13, "{dr}");
}

#[test]
fn test_prolate_radial1_nocv_out_of_bounds() {
    // the 252-element buffers of `rmn1` would overflow
    let (r1f, r1d) = xsf::prolate_radial1_nocv(15, 174, 30.2, 1.077);
    assert!(r1f.is_nan() && r1d.is_nan());
}

#[test]
fn test_oblate_radial2_wronskian() {
    // `R1 R2' - R1' R2 = 1 / (c (x^2 + 1))`
    for (m, n, c, x) in [
        (0, 0, 1.0, 0.0),
        (0, 0, 1.0, 0.5),
        (1, 1, 1.0, 0.0),
        (0, 1, 1.0, 0.5),
        (1, 1, 1.0, 0.5),
        (1, 2, 1.0, 0.5),
        (2, 3, 2.0, 0.2),
        (3, 6, 0.7, 0.05),
        (5, 8, 3.0, 0.4),
    ] {
        let (r1f, r1d) = xsf::oblate_radial1_nocv(m, n, c, x);
        let (r2f, r2d) = xsf::oblate_radial2_nocv(m, n, c, x);
        let w = (r1f * r2d - r1d * r2f) * c * (x * x + 1.0);
        assert!((w - 1.0).abs() < 1e-13, "{m} {n} {c} {x}: {w}");

        let cv = xsf::oblate_segv(m, n, c);
        assert_eq!(xsf::oblate_radial2(m, n, c, cv, x), (r2f, r2d));
    }
}

#[test]
fn test_prolate_segv_c0_large_n() {
    // `n (n + 1)`, without `int` overflow
    assert_eq!(xsf::prolate_segv(46341, 46341, 0.0), 46341.0 * 46342.0);
}

/// https://github.com/jorenham/xsf-rust/issues/1728
#[test]
fn test_segv_negative_c() {
    // the characteristic values only depend on c^2 (DLMF 30.3)
    assert_eq!(xsf::prolate_segv(1, 1, -10.0), xsf::prolate_segv(1, 1, 10.0));
    let cv = xsf::prolate_segv(1, 10, -10.0);
    xsref::np_assert_allclose!([cv], [162.366_878_550_363_08], rtol = 1e-14);
    assert_eq!(xsf::oblate_segv(1, 10, -10.0), xsf::oblate_segv(1, 10, 10.0));
    assert_eq!(xsf::prolate_segv_seq(1, 10, -10.0), xsf::prolate_segv_seq(1, 10, 10.0));
}

type Case = (u64, u64, f64, &'static [f64], &'static [f64]);

/// Compares with `scipy.special.{pro,obl}_cv_seq` (SciPy 1.18.1)
#[test]
fn test_segv_seq_scipy() {
    #[rustfmt::skip]
    let cases: [Case; 4] = [
        (0, 5, 1.0,
            &[0.319_000_055_146_892_84, 2.593_084_579_977_15, 6.533_471_800_523_812,
              12.514_462_145_094_072, 20.508_274_362_570_884, 30.505_404_625_322_107],
            &[-0.348_602_399_470_268_2, 1.393_206_310_448_417, 5.486_800_053_818_691,
              11.492_120_902_297_92, 19.495_276_746_591_117, 29.496_855_283_297_478]),
        (2, 6, 3.5,
            &[7.513_152_060_394_042_5, 15.770_798_673_512_214, 24.854_790_768_938_39,
              35.358_649_669_244_656, 47.612_636_237_010_71],
            &[3.877_796_220_360_97, 7.558_328_003_098_823, 15.107_696_662_176_464,
              24.716_458_501_131_573, 36.490_828_227_858_87]),
        (1, 3, 50.0,
            &[50.256_464_865_030_09, 149.262_155_810_652_98, 247.245_314_587_757_38],
            &[-2_302.020_626_337_337_5, -2_302.020_626_337_342, -2_108.169_051_280_062_4]),
        (0, 3, 0.0, &[0.0, 2.0, 6.0, 12.0], &[0.0, 2.0, 6.0, 12.0]),
    ];
    for (m, n, c, pro, obl) in cases {
        for (name, got, want, last) in [
            ("pro", xsf::prolate_segv_seq(m, n, c), pro, xsf::prolate_segv(m, n, c)),
            ("obl", xsf::oblate_segv_seq(m, n, c), obl, xsf::oblate_segv(m, n, c)),
        ] {
            assert_eq!(got.len(), want.len());
            assert_eq!(got.last(), Some(&last));
            for (i, (g, w)) in got.iter().zip(want).enumerate() {
                let tol = 1e-12 * w.abs().max(1e-3);
                assert!((g - w).abs() <= tol, "{name} {m} {n} {c} [{i}]: {g} vs {w}");
            }
        }
    }
}

#[test]
fn test_segv_seq_longest() {
    // `n - m = 199` is the largest difference accepted by SciPy
    for (kd, seq) in
        [(1, xsf::prolate_segv_seq(0, 199, 1.0)), (-1, xsf::oblate_segv_seq(0, 199, 1.0))]
    {
        assert_eq!(seq.len(), 200);
        let want = if kd == 1 {
            [0.319_000_055_146_892_56, 10_100.500_015_471_911, 39_800.500_003_925_874]
        } else {
            [-0.348_602_399_470_269_7, 10_099.499_990_717_593, 39_799.499_997_644_336]
        };
        for (g, w) in [seq[0], seq[100], seq[199]].into_iter().zip(want) {
            assert!((g - w).abs() <= 1e-12 * w.abs(), "{kd}: {g} vs {w}");
        }
    }
}

#[test]
fn test_segv_limits() {
    // m and n round to the same f64
    let seq = xsf::prolate_segv_seq(1 << 53, (1 << 53) + 1, 0.0);
    assert!(seq.len() == 2 && seq.iter().all(|x| x.is_nan()));
    assert!(xsf::oblate_segv_seq(1, 3, 1e20).iter().all(|x| x.is_nan()));

    // Binary128 eigenvalues of the angular tridiagonal matrix.
    for (m, n, c, pro, obl) in [
        (0, 30, 300.0, 17_821.565_864_361_286, -71_894.305_367_035_9),
        (20, 90, 1000.0, 138_899.914_264_678_34, -822_036.119_794_491),
    ] {
        let actual = [xsf::prolate_segv(m, n, c), xsf::oblate_segv(m, n, c)];
        xsref::np_assert_allclose!(actual, [pro, obl], rtol = 1e-13);
    }
}

#[test]
#[should_panic(expected = "n - m must be in 0..=199")]
fn test_segv_seq_too_long() {
    let _ = xsf::prolate_segv_seq(0, 200, 1.0);
}

#[test]
#[should_panic(expected = "n - m must be in 0..=199")]
fn test_segv_seq_n_lt_m() {
    let _ = xsf::oblate_segv_seq(3, 1, 1.0);
}

#[test]
fn test_prolate_radial2_even_m() {
    // (m, n, c, x) and the value, from the 50-digit reference of tools/accuracy
    let args = [
        (2, 2, 6.221_945_950_927_403, 1.030_435_083_556_604_3),
        (4, 4, 7.528_671_585_349_071_5, 1.187_896_200_379_608_5),
    ];
    let want = [-0.496_941_465_039_367_9, -0.136_632_067_090_712_2];
    for ((m, n, c, x), want) in args.into_iter().zip(want) {
        let (got, _) = xsf::prolate_radial2_nocv(m, n, c, x);
        let err = (got - want).abs() / want.abs();
        assert!(err <= 1e-11, "{m} {n}: {err}");
    }
}

#[test]
fn test_prolate_radial2_odd_m() {
    // (m, n, c, x) and the value and derivative, from the 50-digit reference of tools/accuracy
    let args = [
        (3, 3, 2.401_625_034_635_083_4, 1.506_863_321_817_658_6),
        (1, 1, 5.009_278_793_547_867, 1.009_342_526_580_865_8),
    ];
    let want = [
        (-0.543_740_693_117_230_4, 1.385_795_725_321_838_7),
        (-0.692_220_356_888_025_6, 32.306_419_060_327_784),
    ];
    for ((m, n, c, x), (want, want_d)) in args.into_iter().zip(want) {
        let (got, got_d) = xsf::prolate_radial2_nocv(m, n, c, x);
        let err = (got - want).abs() / want.abs();
        let err_d = (got_d - want_d).abs() / want_d.abs();
        assert!(err <= 1e-11 && err_d <= 1e-11, "{m} {n}: {err} {err_d}");
    }
}

#[test]
fn test_prolate_radial2_wronskian() {
    // `R1 R2' - R1' R2 = 1 / (c (x^2 - 1))`
    for (m, n, c, x) in [(1, 1, 1.0, 1.1), (1, 1, 10.0, 1.1), (1, 2, 5.0, 1.5)] {
        let (r1f, r1d) = xsf::prolate_radial1_nocv(m, n, c, x);
        let (r2f, r2d) = xsf::prolate_radial2_nocv(m, n, c, x);
        let w = (r1f * r2d - r1d * r2f) * c * (x * x - 1.0);
        assert!((w - 1.0).abs() < 1e-12, "{m} {n} {c} {x}: {w}");
    }
}

#[test]
fn test_oblate_radial2_odd_n_minus_m() {
    // (m, n, c, x) and the value and derivative, from the 50-digit reference of tools/accuracy
    let args = [
        (8, 17, 1.545_663_700_838_435_5, 2.760_593_070_143_822_4),
        (9, 20, 8.055_171_388_779_955, 2.112_503_147_792_345),
    ];
    let want = [
        (-19_665_978.748_180_08, 114_998_621.855_394_93),
        (-0.187_611_440_287_595_83, 0.645_979_798_679_98),
    ];
    for ((m, n, c, x), (want, want_d)) in args.into_iter().zip(want) {
        let (got, got_d) = xsf::oblate_radial2_nocv(m, n, c, x);
        let err = (got - want).abs() / want.abs();
        let err_d = (got_d - want_d).abs() / want_d.abs();
        assert!(err <= 1e-11 && err_d <= 1e-11, "{m} {n}: {err} {err_d}");
    }
}

#[test]
fn test_prolate_radial1_tiny_c_derivative() {
    let (_, derivative) = xsf::prolate_radial1_nocv(16, 21, 1e-300, 1.302_378_006_364_801_5e303);
    xsref::np_assert_allclose!([derivative], [7.169_240_660_491_026e-304], rtol = 1e-12);
}

/// https://github.com/jorenham/xsf-rust/issues/2433
#[test]
fn test_radial1_tiny_c_large_x() {
    // 80-digit mpmath references at the binary64 inputs.
    for radial in [xsf::oblate_radial1_nocv, xsf::prolate_radial1_nocv] {
        let (value, derivative) =
            radial(0, 1, 9.770_414_260_603_943e-194, 2.839_399_727_332_131_6e79);
        let expected = [9.247_370_529_160_269e-115, 3.256_804_753_534_647_5e-194];
        xsref::np_assert_allclose!([value, derivative], expected, rtol = 1e-15);
    }
}

/// https://github.com/jorenham/xsf-rust/issues/2411
#[test]
fn test_oblate_radial1_small_c_x_lt_1() {
    // 80-digit mpmath references at the binary64 inputs.
    let (value, derivative) = xsf::oblate_radial1_nocv(17, 19, 1.39e-10, 0.00112);
    xsref::np_assert_allclose!([value], [4.407_412_811_475_313e-213], rtol = 1e-14);
    xsref::np_assert_allclose!([derivative], [4.491_864_553_034_694e-214], rtol = 2e-11);
}

/// https://github.com/jorenham/xsf-rust/issues/2079
#[test]
fn test_segv_small_c() {
    // within [n (n + 1), n (n + 1) + c^2] (prolate) or [n (n + 1) - c^2, n (n + 1)] (oblate)
    let c = 2.0_f64.powi(-32);
    assert_eq!(xsf::prolate_segv(16, 33, c), 1122.0);
    assert_eq!(xsf::oblate_segv(16, 33, c), 1122.0);

    let (_, derivative) = xsf::prolate_radial1_nocv(16, 33, c, 16_690_387_510_334.95);
    xsref::np_assert_allclose!([derivative], [-1.687_887_547_722_283_4e-15], rtol = 1e-12);

    let (value, derivative) =
        xsf::prolate_radial1_nocv(2, 42, 5.128_591_692_677_307e-9, 29_523_974_979.971_622);
    let expected = [-0.002_250_805_395_307_858_3, -3.119_934_534_249_762e-11];
    xsref::np_assert_allclose!([value, derivative], expected, rtol = 1e-13);
}

/// https://github.com/jorenham/xsf-rust/issues/2411
#[test]
fn test_oblate_radial2_small_c() {
    // from the 50-digit reference of tools/accuracy
    let (value, derivative) =
        xsf::oblate_radial2_nocv(8, 19, 4.147_344_170_044_534e-7, 5.475_576_946_239_01);
    let expected = [-5.076_313_295_172_717e134, 1.818_669_076_558_074_5e135];
    xsref::np_assert_allclose!([value, derivative], expected, rtol = 1e-10);

    let (value, derivative) =
        xsf::oblate_radial2_nocv(19, 19, 9.555_140_286_702_855e-8, 0.063_032_648_302_037_8);
    let expected = [-1.159_990_116_974_147_6e163, 6.238_767_872_002_473e163];
    xsref::np_assert_allclose!([value, derivative], expected, rtol = 1e-13);
}

/// https://github.com/jorenham/xsf-rust/issues/2411
#[test]
fn test_oblate_radial2_inward() {
    // High-precision radial series and ODE references at the binary64 inputs.
    let cases = [
        (17, 19, 1.39e-10, 0.00112, [-1.674_939_914_168_243_5e221, 1.615_233_210_976_511e222]),
        (
            7,
            18,
            0.001_982_725_087_587_201_7,
            0.947_128_007_689_896_9,
            [-1.769_378_916_422_139_4e70, 2.333_294_544_496_267_6e71],
        ),
        (9, 10, 0.0535, 1.292, [-4.280_015_994_398_62e20, 2.482_117_066_731_609_4e21]),
    ];
    for (m, n, c, x, expected) in cases {
        let (value, derivative) = xsf::oblate_radial2_nocv(m, n, c, x);
        xsref::np_assert_allclose!([value, derivative], expected, rtol = 2e-13);
    }
}

/// https://github.com/jorenham/xsf-rust/issues/2411
#[test]
fn test_oblate_radial2_small_c_x_gt_1() {
    // 50-digit mpmath references at the binary64 inputs.
    let cases = [
        (13, 20, 3.38e-10, 1.989, [-2.525_880_908_660_243_6e215, 2.284_672_817_110_203e216]),
        (
            21,
            25,
            3.141_108_843_687_833_6e-10,
            4.143_798_072_551_242,
            [-3.349_066_787_148_906e262, 2.005_317_396_225_132_4e263],
        ),
        (
            13,
            20,
            5.223_632_163_438_338_5e-9,
            1.667_552_472_646_350_9,
            [-5.943_210_415_804_699e191, 6.069_862_281_731_984e192],
        ),
        (
            10,
            19,
            6.153_972_863_910_705_5e-6,
            1.471_626_283_742_47,
            [-5.088_163_275_381_032e121, 5.468_999_302_315_976e122],
        ),
        (
            4,
            20,
            0.001_391_850_453_762_978_8,
            1.072_646_917_249_842,
            [-1.731_198_293_987_652_8e81, 2.442_789_785_381_132_4e82],
        ),
        (
            20,
            95,
            0.000_231_584_055_667_820_03,
            3_022.660_597_170_244_3,
            [-1.758_291_066_879_188_7e190, 5.584_198_712_175_4e188],
        ),
    ];
    for (m, n, c, x, expected) in cases {
        let (value, derivative) = xsf::oblate_radial2_nocv(m, n, c, x);
        xsref::np_assert_allclose!([value, derivative], expected, rtol = 1e-13);
    }
}
