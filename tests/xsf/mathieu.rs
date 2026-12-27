use core::f64::consts::{FRAC_1_SQRT_2, FRAC_2_PI, FRAC_PI_2};

fn mathieu_a((m, q): (u32, f64)) -> f64 {
    xsf::mathieu_a(m, q)
}

fn mathieu_b((m, q): (u32, f64)) -> f64 {
    xsf::mathieu_b(m, q)
}

fn mathieu_cem((m, q, x): (u32, f64, f64)) -> (f64, f64) {
    xsf::mathieu_cem(m, q, x)
}

fn mathieu_sem((m, q, x): (u32, f64, f64)) -> (f64, f64) {
    xsf::mathieu_sem(m, q, x)
}

fn mathieu_modcem1((m, q, x): (u32, f64, f64)) -> (f64, f64) {
    xsf::mathieu_modcem1(m, q, x)
}

fn mathieu_modsem1((m, q, x): (u32, f64, f64)) -> (f64, f64) {
    xsf::mathieu_modsem1(m, q, x)
}

fn mathieu_modcem2((m, q, x): (u32, f64, f64)) -> (f64, f64) {
    xsf::mathieu_modcem2(m, q, x)
}

fn mathieu_modsem2((m, q, x): (u32, f64, f64)) -> (f64, f64) {
    xsf::mathieu_modsem2(m, q, x)
}

xsref::tests! {
    test_mathieu_a: "cem_cva", "d_d-d", |x| xsref::with_int(x[0], |m| xsf::mathieu_a(m, x[1]));
    test_mathieu_b: "sem_cva", "d_d-d", |x| xsref::with_int(x[0], |m| xsf::mathieu_b(m, x[1]));
    test_mathieu_cem: "cem", "d_d_d-d_d", |x| {
        xsref::with_int(x[0], |m| xsf::mathieu_cem(m, x[1], x[2]))
    };
    test_mathieu_sem: "sem", "d_d_d-d_d", |x| {
        xsref::with_int(x[0], |m| xsf::mathieu_sem(m, x[1], x[2]))
    };
}

#[test]
fn test_mathieu_sem_even_m() {
    xsref::assert_cases(
        mathieu_sem,
        1e-13,
        &[
            // only accurate to ~2e-9 in xsf (scipy/xsf#343); the expected values are from mpmath
            ((50, -1e-5, 143.239_448_782_705_8), (-0.616_040_534_405_098_7, 39.385_722_677_066_29)),
            // zeros in xsf, because of an overflow in `fcoef`
            ((96, 0.01, 10.0), (-0.866_016_937_460_664, -48.001_456_348_112_84)),
        ],
    );
}

#[test]
fn test_mathieu_small_q_low_modes() {
    // References from the normalized Fourier eigenvector.
    let at_zero = xsf::mathieu_cem(2, 1e-3, 0.0).0;
    xsref::assert_close(at_zero, 1.000_166_603_258_439_3, 2e-15, (2, 1e-3, 0.0));
    let derivative = xsf::mathieu_cem(2, 1e-3, 22.5).1;
    xsref::assert_close(derivative, -1.413_880_146_799_069_4, 2e-15, (2, 1e-3, 22.5));
    xsref::assert_cases(mathieu_a, 2e-15, &[((2, 1e-3), 4.000_000_416_666_611)]);
}

#[test]
fn test_mathieu_cem_sem_large_m() {
    // zeros in xsf, because of an overflow in `fcoef` (scipy/xsf#344); the expected values
    // are from mpmath
    xsref::assert_cases(
        mathieu_cem,
        1e-13,
        &[
            ((92, 0.01, 10.0), (-0.939_699_500_563_974_8, 31.464_228_932_692_56)),
            ((93, 0.01, 10.0), (-0.866_035_069_310_786_4, 46.498_493_909_628_46)),
        ],
    );
    xsref::assert_cases(
        mathieu_sem,
        1e-13,
        &[((93, 0.01, 10.0), (-0.499_984_345_080_641_2, -80.541_173_731_920_72))],
    );

    // NaN in xsf, because the coefficients in `fcoef` themselves overflow; the expected values
    // are from mpmath
    xsref::assert_cases(
        mathieu_cem,
        1e-13,
        &[
            ((200, 1.0, 10.0), (-0.939_995_772_283_597_3, 68.242_508_215_617_67)),
            ((161, 1e-3, 10.0), (-0.984_807_586_411_290_2, -27.957_524_503_128_47)),
        ],
    );
    xsref::assert_cases(
        mathieu_sem,
        1e-13,
        &[
            ((100, 1e-6, 10.0), (-0.984_807_753_355_469_1, 17.364_817_597_481_87)),
            ((351, 300.0, 10.0), (-0.990_457_823_187_051_1, -51.090_578_748_552_91)),
        ],
    );
}

#[test]
fn test_mathieu_cem_sem_km_gt_251() {
    // NaN in xsf, which only has room for 251 coefficients; the expected values are from the
    // tridiagonal eigenproblem (DLMF 28.4.5) in mpmath
    xsref::assert_cases(
        mathieu_cem,
        1e-12,
        &[
            ((1000, 1.0, 10.0), (0.173_479_844_385_168_09, 984.836_971_453_448_2)),
            // also needs the backward sum of squares to leave room for the forward one
            ((131, 2100.0, 10.0), (0.400_830_572_645_642_4, -113.482_637_316_450_79)),
        ],
    );
    xsref::assert_cases(
        mathieu_sem,
        1e-11,
        &[((10_000, 100.0, 37.3), (0.639_087_540_712_494, 7_691.339_718_009_938))],
    );
}

#[test]
fn test_mathieu_cem_large_q() {
    // zeros in xsf, because the backward sum of squares in `fcoef` overflows; the expected values
    // are from the tridiagonal eigenproblem (DLMF 28.4.5) in mpmath
    xsref::assert_cases(
        mathieu_cem,
        1e-13,
        &[((170, 1500.0, 10.0), (-1.015_989_436_317_424_7, -21.795_261_688_798_792))],
    );
}

#[test]
fn test_mathieu_cem_sem_below_turning_point() {
    // The Fourier series cancels; the expected values are from the tridiagonal eigenproblem (DLMF
    // 28.4.5-8) in mpmath.
    xsref::assert_cases(
        mathieu_cem,
        1e-13,
        &[
            ((0, 1000.0, 0.0), (2.562_146_643_311_935_2e-27, 0.0)),
            ((5, 2000.0, 5.0), (1.041_114_871_076_111_9e-29, 8.697_262_317_873_279e-28)),
            ((2, -300.0, 80.0), (-1.483_001_315_575_968_4e-10, 4.689_137_125_285_249e-9)),
            ((3, 500.0, 190.0), (-4.419_737_515_768_972e-13, -1.790_334_339_601_44e-11)),
        ],
    );
    xsref::assert_cases(
        mathieu_sem,
        1e-13,
        &[
            ((1, 50.0, 1.0), (8.963_757_720_384_99e-7, 5.232_526_924_062_112e-5)),
            ((2, 1000.0, -10.0), (-1.308_203_488_920_260_5e-21, 7.959_240_303_672_519e-20)),
            ((3, -400.0, 85.0), (-7.676_065_500_215_398e-13, 2.776_433_095_198_201e-11)),
            ((20, 2000.0, 365.0), (3.870_366_327_550_535e-18, 2.642_862_344_216_529e-16)),
        ],
    );
}

#[test]
fn test_mathieu_characteristic_index() {
    // Indexed Fourier eigenvalues with the omitted tail bounded in Arb.
    xsref::assert_cases(
        mathieu_a,
        2e-14,
        &[
            ((5, 21.0), 37.462_613_226_028_195),
            ((6, 25.25), 49.217_730_410_209_98),
            ((13, 82.75), 192.319_383_638_457_1),
            ((26, 279.75), 737.764_264_597_566_3),
        ],
    );
    xsref::assert_cases(
        mathieu_b,
        2e-14,
        &[
            ((3, 91.0), -89.983_058_073_142_89),
            ((6, 31.75), 42.396_659_114_178_3),
            ((30, 143.0), 911.465_825_166_304_3),
        ],
    );
}

#[test]
fn test_mathieu_characteristic_index_large_q() {
    // the expected values are from the tridiagonal eigenproblem (DLMF 28.4.5) in mpmath
    xsref::assert_cases(
        mathieu_a,
        2e-14,
        &[
            ((34, 225.0), 1_178.186_203_209_546_6),
            ((4, 884.06), -1_243.382_537_160_609),
            ((3, 1e4), -18_606.278_776_913_54),
            ((0, 1e8), -199_980_000.250_003_13),
        ],
    );
    xsref::assert_cases(mathieu_b, 2e-14, &[((3, 3e4), -58_271.205_539_853_18)]);

    // from Sturm counts of the same matrix in Arb
    xsref::assert_cases(
        mathieu_b,
        2.0 * f64::EPSILON,
        &[
            ((24, -2_473.693_886_324_030_7), -567.791_841_538_200_6),
            ((26, 325_836.211_506_961_1), -593_775.810_482_487_8),
        ],
    );
    xsref::assert_cases(
        mathieu_a,
        2.0 * f64::EPSILON,
        &[((20, 265_602.325_286_942_8), -489_155.931_666_501_8)],
    );

    // the same characteristic value as in the Fourier coefficients (DLMF 28.4.5)
    let coeffs = xsf::mathieu_even_coef(34, 225.0).unwrap();
    let expected = xsf::mathieu_a(34, 225.0) / 225.0;
    assert!(expected.is_finite(), "{expected}");
    xsref::assert_close(coeffs[1] / coeffs[0], expected, 1e-14, (34, 225.0));
}

#[test]
fn test_mathieu_a_b_huge_m() {
    // 0 resp. NaN in xsf, because `m * m` overflows `int`; the second expected value is from
    // the series DLMF 28.6.14
    let m = 1 << 30;
    assert_eq!(xsf::mathieu_a(m, 0.0), 2f64.powi(60));
    assert_eq!(xsf::mathieu_b(m, 0.0), 2f64.powi(60));
    xsref::assert_cases(mathieu_a, 1e-15, &[((46341, 1e6), 2_147_488_513.830_157_2)]);

    // `m` doesn't fit in `int`
    xsref::assert_nan(mathieu_a, &[(u32::MAX, 0.0)]);
    xsref::assert_nan(mathieu_b, &[(u32::MAX, 0.0)]);
}

xsref::tests! {
    test_mathieu_modcem1: "mcm1", "d_d_d-d_d", |x| {
        xsref::with_int(x[0], |m| xsf::mathieu_modcem1(m, x[1], x[2]))
    };
    test_mathieu_modsem1: "msm1", "d_d_d-d_d", |x| {
        xsref::with_int(x[0], |m| xsf::mathieu_modsem1(m, x[1], x[2]))
    };
    test_mathieu_modcem2: "mcm2", "d_d_d-d_d", |x| {
        xsref::with_int(x[0], |m| xsf::mathieu_modcem2(m, x[1], x[2]))
    };
    test_mathieu_modsem2: "msm2", "d_d_d-d_d", |x| {
        xsref::with_int(x[0], |m| xsf::mathieu_modsem2(m, x[1], x[2]))
    };
}

#[test]
fn test_mathieu_a_nan() {
    xsref::assert_nan(mathieu_a, &[(13, f64::NAN)]);
}

#[test]
fn test_mathieu_a_tiny_q() {
    // DLMF 28.6.1, rounded to a multiple of the smallest subnormal.
    xsref::assert_cases(
        mathieu_a,
        0.0,
        &[
            ((0, 1e-161), -5e-323),
            ((0, 5e-162), -1.5e-323),
            ((0, 2.5e-162), -5e-324),
            ((0, 1e-162), -0.0),
            ((0, -1e-200), -0.0),
        ],
    );
}

#[test]
fn test_mathieu_mod_tiny_bessel_arguments() {
    // DLMF 28.24.2-5 with mpmath at 50 digits.
    let args = (1, 1e-40, 1.0);
    let (a, b) = (1.543_080_634_815_243_7e-20, 1.175_201_193_643_801_4e-20);
    xsref::assert_cases(mathieu_modcem1, 1e-15, &[(args, (a, b))]);
    xsref::assert_cases(mathieu_modsem1, 1e-15, &[(args, (b, a))]);
    let c = 2.341_993_260_972_766_4e19;
    xsref::assert_cases(mathieu_modcem2, 3e-15, &[(args, (-c, c))]);
    xsref::assert_cases(mathieu_modsem2, 3e-15, &[(args, (-c, c))]);
    // Only the reflection coefficient needs the shorter Bessel recurrence.
    xsref::assert_cases(
        mathieu_modcem2,
        3e-15,
        &[((1, 1e-40, -40.0), (-1.498_508_112_090_732_7e37, 1.498_506_036_423_356_3e37))],
    );
}

#[test]
fn test_mathieu_modcem1_small_q_derivative() {
    let expected = 1.499_999_924_999_998e-16;
    xsref::assert_cases(
        |x| xsf::mathieu_modcem1(2, 1.5e-7, x).1,
        2e-15,
        &[(1e-9, expected), (-1e-9, -expected)],
    );
}

#[test]
fn test_mathieu_mod_first_kind_near_origin() {
    for sign in [-1.0, 0.0, 1.0] {
        let x = sign * 1.0e-9;
        let (mc, dmc) = xsf::mathieu_modcem1(9, 1.0, x);
        let (ms, dms) = xsf::mathieu_modsem1(9, 1.0, x);
        xsref::assert_close(
            [mc, dmc, ms, dms],
            [
                1.083_083_254_725_196_7e-8,
                sign * 8.557_034_674_740_288e-16,
                sign * 9.625_470_732_010_198e-17,
                9.625_470_732_010_198e-8,
            ],
            4e-15,
            x,
        );
    }
}

#[test]
fn test_mathieu_mod_first_kind_cancellation() {
    // 50 digits from `_mathieu_radial` in tools/accuracy/specs.py.
    xsref::assert_cases(
        |args| mathieu_modcem1(args).1,
        3e-14,
        &[
            ((24, 349.0, 1e-16), 3.275_779_702_212_333_4e-16),
            ((24, 349.0, -1e-4), -3.275_778_482_804_543e-4),
            ((144, 1.0, 1e-20), 3.350_334_690_190_83e-309),
        ],
    );
    xsref::assert_cases(
        |args| mathieu_modsem1(args).0,
        3e-14,
        &[
            ((24, 349.0, -1e-16), -1.383_271_452_575_788_3e-16),
            ((24, 349.0, 1e-4), 1.383_271_449_153_971_7e-4),
            ((144, 1.0, 1e-20), 2.326_733_516_015e-311),
        ],
    );
}

#[test]
fn test_mathieu_modcem1_near_linearized_coefficients() {
    let (_, dy) = xsf::mathieu_modcem1(1, 1.001_442_352_383_129_1e-7, f64::from_bits(1580));
    assert_eq!(dy.to_bits(), 0);
    let q = 1.0e-7_f64.next_up();
    let (_, dy) = xsf::mathieu_modcem1(1, q, 0.01);
    xsref::assert_close(dy, 3.162_329_930_191_721e-6, 2e-14, (1, q, 0.01));
}

#[test]
fn test_mathieu_modcem1_large_x() {
    // `(f^2 + (f'/u)^2) * u -> 2/pi` with `u = sqrt(q) * exp(x)`, i.e. `|Mc1| ~ sqrt(2 / (pi u))`
    let x = 22.0;
    let u = f64::exp(x);
    let (f, d) = xsf::mathieu_modcem1(0, 1.0, x);
    let env = (f * f + (d / u) * (d / u)) * u;
    assert!((env * FRAC_PI_2 - 1.0).abs() < 1e-6, "{env}");
    // terms with a zero or subnormal coefficient and an overflowing cosh; 50 digits from
    // `_mathieu_radial` in tools/accuracy/specs.py
    xsref::assert_cases(
        mathieu_modcem1,
        1e-13,
        &[
            ((3, 1e-100, 100.0), (4.046_721_656_752_598_4e-22, 1.214_016_497_025_775_8e-21)),
            ((3, 7e-80, 92.0), (0.195_522_371_893_872_6, 0.436_194_814_326_750_1)),
        ],
    );
}

#[test]
fn test_mathieu_modcem1_vanishing_term() {
    // The sixth term of the derivative series nearly vanishes, and in the second case the fifth and
    // sixth terms of the value series, at zeros of J_4(u_1) and J_5(u_2). 50 digits from
    // `_mathieu_radial` in tools/accuracy/specs.py.
    xsref::assert_cases(
        mathieu_modcem1,
        1e-13,
        &[
            ((12, 2.0, 1.949_636_167_397_524), (0.060_461_940_719_541_66, 0.453_266_165_833_248_5)),
            (
                (0, 66.561_022_854_212_28, 0.072_446_402_416_475_68),
                (0.082_659_000_847_776_01, -2.896_580_993_238_883_6),
            ),
        ],
    );
}

#[test]
fn test_mathieu_mod_second_kind_negative_x() {
    // jorenham/xsf-rust#1742; references at 30 digits from
    // `Mc2(-x) = alpha Mc1(x) - Mc2(x)` and `Ms2(-x) = alpha Ms1(x) + Ms2(x)`
    xsref::assert_cases(
        mathieu_modcem2,
        1e-11,
        &[
            ((1, 1.0, -10.0), (-0.005_646_433_527_589_703, -230.472_210_931_004_6)),
            ((0, 1.0, -3.0), (-0.119_858_638_583_023_6, 2.767_474_503_178_423_3)),
        ],
    );
    xsref::assert_cases(
        mathieu_modsem2,
        1e-11,
        &[
            ((1, 1.0, -10.0), (0.005_321_367_628_178_647, -48.410_714_622_616_76)),
            ((2, 2.5, -2.0), (0.243_986_439_849_328_76, -2.467_690_969_727_742_1)),
        ],
    );
    // near and past `u = sqrt(q) e^|x| = 2^26` (#3693)
    xsref::assert_cases(
        mathieu_modcem2,
        1e-8,
        &[((0, 1.0, -18.0), (4.346_370_755_358_008e-5, -6_076.754_062_981_643))],
    );
    xsref::assert_cases(
        mathieu_modcem2,
        1e-6,
        &[((1, 1.0, -20.0), (5.977_901_728_792_128e-5, 25_874.944_095_068_52))],
    );
    // #4073. mpmath at 50 digits via _mathieu_radial in specs.py.
    xsref::assert_cases(
        mathieu_modcem2,
        1e-13,
        &[
            // past the turning point
            ((27, 5.0, -2.6), (-7.197_695_105_541_777e50, -2.569_446_252_435_65e51)),
            // below the turning point
            ((30, 2.57, -2.85), (-2.562_550_814_781_889e67, 3.444_775_652_436_838_5e68)),
            ((2, 0.25, -1.25), (-48.681_906_852_572_47, 70.612_512_001_894_91)),
            // the series converges
            ((12, 2.0, -1.95), (-1.512_251_295_935_060_5e18, 1.133_088_891_276_951e19)),
            // the first kind has terms with an overflowing cosh
            ((8, 1e-36, -40.0), (-3.864_438_325_997_988_4e288, 3.090_360_955_811_707_7e289)),
            // `jynb` returns sentinels for Y
            ((1, 1e-196, -18.0), (-4.180_043_460_586_976_7e105, 4.180_043_460_586_976_7e105)),
            // the series at the origin is unconverged, but meets the Wronskian
            ((1, 1e-200, -20.0), (-3.088_657_562_624_538e108, 3.088_657_562_624_538e108)),
        ],
    );
    // The series lacks the Y orders of its last terms.
    xsref::assert_cases(
        mathieu_modcem2,
        1e-12,
        &[((18, 1e-13, -17.8), (-5.668_482_397_676_055e273, 4.521_845_300_859_16e274))],
    );
    // The derivative's larger tail would favor reflection for the value too.
    xsref::assert_cases(
        |args| mathieu_modcem2(args).0,
        1e-12,
        &[((18, 2.662, -2.27), -6.518_708_879_572_503e31)],
    );
    // the Wronskian at the origin fails, and the value overflows
    assert_eq!(xsf::mathieu_modsem2(4, 1e-200, -3.0), (f64::NEG_INFINITY, f64::INFINITY));
    xsref::assert_cases(
        mathieu_modsem2,
        1e-13,
        &[
            ((15, 0.574, -2.28), (-1.727_616_648_293_968_5e31, 2.278_637_854_879_633e32)),
            ((25, 0.834, -2.96), (-3.656_061_070_455_533e62, 6.644_533_955_590_122e63)),
            // the series fails its stopping test, but its truncation error is the smaller
            ((19, 9.76, -1.69), (-7.011_023_684_854_167e23, 6.956_193_557_337_841e24)),
        ],
    );
    // likewise, as the error of the first kind exceeds the residual of the Wronskian
    xsref::assert_cases(
        mathieu_modsem2,
        4e-13,
        &[((19, 5.47, -1.956), (-3.292_885_368_219_928e28, 3.449_842_890_771_571_6e29))],
    );
    // at the turning point, where the first kind is not continued from the origin (with q = 29 it
    // would be)
    xsref::assert_cases(
        mathieu_modsem2,
        1e-12,
        &[(
            (25, 29.000_000_000_000_03, -1.534_689_450_466_156_6),
            (-1.473_687_791_082_099_7e26, 1.126_649_363_145_791_9e27),
        )],
    );
    // the series converges at its last term, so it is kept
    xsref::assert_cases(
        mathieu_modsem2,
        1e-14,
        &[((17, 8.16, -1.64), (-7.269_189_948_176_482e20, 6.940_821_143_290_984e21))],
    );
    // reflection overflows, so the series is kept
    let (m, q, x) = (1, 1.175_269_074_738_025_8e-300, -364.021_989_263_647);
    let (y, _) = xsf::mathieu_modcem2(m, q, x);
    xsref::assert_close(y, 7.435_397_957_285_476e295, 1e-7, (m, q, x));
    // q = 0 keeps the series and its sentinel
    assert_eq!(xsf::mathieu_modcem2(1, 0.0, -2.0), (-1e300, 0.0));
    for q in [0.0, -0.0] {
        for (y, dy) in [xsf::mathieu_modcem2(2, q, 1.0), xsf::mathieu_modsem2(3, q, 0.0)] {
            assert!(y.is_nan() && dy.is_nan());
        }
    }
}

#[test]
fn test_mathieu_mod2_small_q() {
    // references: `_mathieu_radial` in tools/accuracy/specs.py at 50 digits
    xsref::assert_cases(
        mathieu_modcem2,
        1e-14,
        &[
            ((4, 1e-8, 1.0), (-5.596_847_006_938_253e15, 2.238_738_795_806_986_8e16)),
            ((44, 1.3e-10, 15.0), (-2.469_447_559_151_115_5, 53.629_693_791_919_18)),
            // xsf's Fourier recurrences have small pivots for m = 1, 2.
            ((1, 0.003, -2.7), (-160.360_805_921_214_36, 133.210_539_731_360_7)),
            ((2, 0.003, -3.5), (-350_250.433_819_278_6, 493_648.647_584_575_05)),
            // jorenham/xsf-rust#4687
            ((81, 1.6e-16, 16.0), (-4.251_251_527_660_895_6e219, 3.443_510_380_489_596_7e221)),
            ((250, 90.0, 1.0), (-2.009_947_820_312_756_5e212, 4.997_468_913_478_07e214)),
            // `jynb` returns sentinels for Y
            ((0, 1e-210, -1.3), (-154.817_885_763_866_37, FRAC_2_PI)),
            ((2, 1e-201, 0.5), (-4.683_986_521_945_533e200, 9.367_973_043_891_066e200)),
        ],
    );
    xsref::assert_cases(
        mathieu_modsem2,
        1e-14,
        &[
            ((44, 1.3e-10, 15.0), (-2.469_447_559_151_115_5, 53.629_693_791_919_18)),
            ((5, 1e-8, 1.0), (-1.647_171_956_870_545_4e20, 8.235_859_768_953_152e20)),
            ((2, 0.003, -3.0), (-154_591.531_272_141_8, 277_179.603_649_892_84)),
            // jorenham/xsf-rust#4687
            ((81, 1.6e-16, 16.0), (-4.251_251_527_660_895_6e219, 3.443_510_380_489_596_7e221)),
            ((4, 1e-150, -0.2), (-6.800_752_124_599_73e301, 2.720_300_849_839_892e302)),
            ((2, 4.8e-40, -45.5), (-7.688_583_335_607_988e78, 1.326_517_218_519_128e79)),
        ],
    );
    // jorenham/xsf-rust#4687. The true values overflow.
    let overflow = (f64::NEG_INFINITY, f64::INFINITY);
    assert_eq!(xsf::mathieu_modcem2(18, 1.8e-61, 0.03), overflow);
    assert_eq!(xsf::mathieu_modsem2(39, 3.4e-72, 5e-4), overflow);
    assert_eq!(xsf::mathieu_modcem2(374, 417.8, -0.7073), overflow);
}

#[test]
fn test_mathieu_mod1_below_turning_point() {
    // jorenham/xsf-rust#4072. 50 digits from `_mathieu_radial` in tools/accuracy/specs.py.
    xsref::assert_cases(
        mathieu_modcem1,
        5e-13,
        &[
            ((16, 0.5588, 2.448), (2.281_609_895_541_356_4e-4, 3.114_230_751_335_793e-3)),
            ((147, 725.0, 0.2), (1.173_290_532_758_711_8e-78, 1.661_676_797_575_439_8e-76)),
            ((149, 20.0, 2.8), (4.345_846_588_160_29e-32, 5.638_511_784_681_866e-30)),
            ((147, 571.8, -0.44), (2.573_124_635_430_812_4e-71, -3.639_750_878_547_274e-69)),
            // The Bessel orders that `jynb` zeroes can exceed the rounding error here.
            ((46, 1.01e-7, 1.0), (3.083_104_673_146_801_3e-213, 1.418_228_149_398_069e-211)),
        ],
    );
    xsref::assert_cases(
        mathieu_modsem1,
        5e-13,
        &[((148, 524.3, 0.2594), (3.493_110_020_933_233_6e-86, 5.028_290_167_893_394e-84))],
    );
}

#[test]
fn test_mathieu_mod2_reflection() {
    // jorenham/xsf-rust#4073. 50 digits from `_mathieu_radial` in tools/accuracy/specs.py.
    let overflow = (f64::NEG_INFINITY, f64::INFINITY);
    assert_eq!(xsf::mathieu_modcem2(144, 0.005, -3.0), overflow);
    assert_eq!(xsf::mathieu_modsem2(144, 0.6, -4.0), overflow);
    assert_eq!(xsf::mathieu_modcem2(144, 1.631, -2.86), overflow);
    assert_eq!(xsf::mathieu_modcem2(149, 78.11, -2.836), overflow);
    assert_eq!(xsf::mathieu_modsem2(145, 61.05, -2.957), (f64::NEG_INFINITY, f64::NEG_INFINITY));
    let (y, dy) = xsf::mathieu_modcem2(137, 57.5, -3.0);
    xsref::assert_close(y, 1.155_370_951_685_821_8e307, 1e-13, (137, 57.5, -3.0));
    assert_eq!(dy, f64::INFINITY);
    xsref::assert_cases(
        mathieu_modcem2,
        1e-13,
        &[
            // Only the reflection coefficient overflows.
            ((137, 46.78, -2.455), (-5.642_739_763_254_198e299, 6.303_642_907_052_5e301)),
            ((111, 9.522, -2.768), (-6.817_688_231_362_21e287, 6.793_638_335_935_847e289)),
            // The direct sum may lose half its bits to cancellation.
            ((46, 638.7, -0.9343), (3.193_907_345_911_529_5e11, -4.196_694_658_843_809_6e12)),
        ],
    );
}

#[test]
fn test_mathieu_mod2_overflow_sign() {
    // jorenham/xsf-rust#4095. Signs from Arb.
    let inf = f64::INFINITY;
    // near a zero of the first kind or of its derivative
    assert_eq!(xsf::mathieu_modcem2(145, 65.64, -26.0), (-inf, -inf));
    assert_eq!(xsf::mathieu_modsem2(32, 3.693e-12, -41.0), (inf, inf));
    // The function overflows at the origin too, with a normal first Fourier coefficient.
    assert_eq!(xsf::mathieu_modsem2(46, 2e-11, -37.0), (inf, -inf));
    // The first Fourier coefficient is 0 or subnormal.
    assert_eq!(xsf::mathieu_modcem2(74, 8.7e-13, -22.6), (-inf, -inf));
    assert_eq!(xsf::mathieu_modsem2(270, 185.0, -35.4), (-inf, -inf));
}

#[test]
fn test_mathieu_mod_large_x_phase() {
    // jorenham/xsf-rust#4095. The Bessel argument sqrt(q) exp(|x|) is above 2^26. References from
    // Arb.
    xsref::assert_cases(
        mathieu_modcem1,
        1e-14,
        &[((1, 1.0, 30.0), (1.593_333_080_528_924_6e-7, -1_975_853.002_126_228_5))],
    );
    xsref::assert_cases(
        mathieu_modsem1,
        1e-12,
        &[((3, 3.6e-4, 44.6), (1.186_997_941_921_454_8e-9, 68_640_958.476_459_13))],
    );
    xsref::assert_cases(
        mathieu_modcem2,
        1e-13,
        &[((134, 237.8, -25.4), (-8.057_083_503_404_497e209, -1.190_465_739_907_611_7e222))],
    );
    xsref::assert_cases(
        mathieu_modsem2,
        1e-14,
        &[
            ((31, 0.5, 25.0), (-3.437_356_811_495_215e-6, -42_235.664_612_672)),
            ((2, 10.4, -31.4), (5.354_768_016_562_485e-9, -9_402_730.254_359_666)),
        ],
    );
}

#[test]
fn test_mathieu_mod_largest_coefficient() {
    // Dividing by the first Fourier coefficient cancels three to four digits. References from
    // `_mathieu_radial` in tools/accuracy/specs.py.
    xsref::assert_cases(
        mathieu_modcem1,
        1e-14,
        &[((28, 20.0, 2.0), (0.093_101_808_581_099_33, -3.085_312_138_457_722))],
    );
    xsref::assert_cases(
        mathieu_modsem1,
        1e-14,
        &[((28, 80.0, 1.2), (0.211_000_726_274_676_06, 0.626_968_448_913_264_1))],
    );
    xsref::assert_cases(
        mathieu_modcem2,
        1e-14,
        &[((30, 80.0, 1.5), (-0.122_957_869_078_777_39, -2.357_488_393_191_997))],
    );
    xsref::assert_cases(
        mathieu_modsem2,
        1e-14,
        &[((28, 5.0, 2.6), (-0.077_151_941_665_605_83, 2.817_628_716_039_527))],
    );
}

#[test]
fn test_mathieu_mod2_below_turning_point() {
    // jorenham/xsf-rust#4073. 50 digits from `_mathieu_radial` in tools/accuracy/specs.py.
    xsref::assert_cases(
        mathieu_modcem2,
        1e-13,
        &[
            ((30, 1.943, 2.912), (-1.154_528_690_256_206_9, 15.746_664_662_268_987)),
            ((140, 329.0, 1.966), (-1.833_207_232_492_249_5, 90.291_257_287_868_18)),
            // The first Fourier coefficient underflows.
            ((300, 1.0, 5.0), (-4.440_961_966_117_228e58, 1.157_112_371_185_024_5e61)),
            // The shifted sum cancels more here.
            ((80, 906.1, 0.082_78), (-8.377_598_466_729_263e19, 5.695_925_435_385_403e21)),
        ],
    );
    xsref::assert_cases(
        mathieu_modsem2,
        1e-13,
        &[
            ((30, 2.944, 2.741), (-0.727_637_837_189_447_6, 8.323_540_227_604_779)),
            ((148, 550.0, 1.783), (-0.855_387_055_526_984_9, 37.553_349_400_131_85)),
            // The shifted sum cancels more here.
            ((79, 906.1, 0.082_78), (-1.775_686_412_857_190_6e19, 1.186_553_124_581_109_7e21)),
        ],
    );
}

#[test]
fn test_mathieu_coef() {
    // q = 0: ce_0 = 1 / sqrt(2) and se_1 = sin(z) (DLMF 28.4.13 and 28.4.15)
    for (name, coefs, first) in [
        ("ce_0", xsf::mathieu_even_coef(0, 0.0), FRAC_1_SQRT_2),
        ("se_1", xsf::mathieu_odd_coef(1, 0.0), 1.0),
    ] {
        let coefs = coefs.unwrap();
        xsref::assert_close(coefs[0], first, 1e-15, name);
        assert!(coefs[1..].iter().all(|&c| c == 0.0), "{coefs:?}");
    }

    // q = 1: the normalizations of DLMF 28.4.9 and 28.4.11
    let a = xsf::mathieu_even_coef(2, 1.0).unwrap();
    let b = xsf::mathieu_odd_coef(1, 1.0).unwrap();
    let norm_a = a[0] * a[0] + a.iter().map(|c| c * c).sum::<f64>();
    let norm_b = b.iter().map(|c| c * c).sum::<f64>();
    xsref::assert_close([norm_a, norm_b], [1.0, 1.0], 1e-15, "q = 1");

    // q = 1e-8: the coefficients below the dominant one, about q^2/192 and q^2/384 at the first
    // (references: `_mathieu_coef` in tools/accuracy/specs.py at 50 digits)
    let a = xsf::mathieu_even_coef(4, 1e-8).unwrap();
    let b = xsf::mathieu_odd_coef(5, 1e-8).unwrap();
    xsref::assert_close(
        [a[0], a[1], b[0], b[1]],
        [
            5.208_333_333_333_333e-19,
            8.333_333_333_333_333e-10,
            2.604_166_665_581_597e-19,
            6.25e-10,
        ],
        1e-15,
        "q = 1e-8",
    );

    // small coefficients just above q = 1e-7 (same references)
    let a = xsf::mathieu_even_coef(0, 1.355e-7).unwrap();
    let b = xsf::mathieu_odd_coef(16, 1.513e-5).unwrap();
    let c = xsf::mathieu_odd_coef(6, 5.21e-7).unwrap();
    xsref::assert_close(
        [a[2], b[14], c[9]],
        [4.057_080_399_775_081e-16, -1.778_882_184_780_741_8e-51, -1.459_035_192_582_294_3e-59],
        1e-15,
        "q > 1e-7",
    );
}

#[test]
fn test_mathieu_even_coef_match_underflow() {
    let coefficients = xsf::mathieu_even_coef(310, 892.1875).unwrap();
    let (radial, _) = xsf::mathieu_modcem1(310, 892.1875, 0.0);
    xsref::assert_close(
        [coefficients[0], radial],
        [9.231_601_377_464_515e-276, 9.274_457_443_718_162e-276],
        1e-13,
        (310, 892.1875),
    );
}

#[test]
fn test_mathieu_coef_huge_q() {
    // `km` is NaN, inf, or too large for `usize`
    for q in [f64::NAN, f64::INFINITY, 1e15, 1e300] {
        assert!(xsf::mathieu_even_coef(0, q).is_none(), "q = {q}");
        assert!(xsf::mathieu_odd_coef(1, q).is_none(), "q = {q}");
    }
}

#[test]
#[should_panic(expected = "q must be non-negative")]
fn test_mathieu_coef_negative_q() {
    let _ = xsf::mathieu_even_coef(1, -1.0);
}

#[test]
fn test_mathieu_coef_large_m() {
    // NaN in xsf, because the coefficients in `fcoef` overflow; the expected `A_200` and
    // `B_201` are from mpmath, and `A_0` and `B_1` (~1e-435) underflow to 0
    for (name, fc, expected) in [
        ("A_200", xsf::mathieu_even_coef(200, 1.0), 0.999_998_437_383_417_9),
        ("B_201", xsf::mathieu_odd_coef(201, 1.0), 0.999_998_452_894_309_6),
    ] {
        let fc = fc.unwrap();
        xsref::assert_close(fc[100], expected, 1e-13, name);
        assert_eq!(fc[0], 0.0);
    }
}

#[test]
#[should_panic(expected = "m must be positive")]
fn test_mathieu_odd_coef_m0() {
    let _ = xsf::mathieu_odd_coef(0, 0.0);
}

#[test]
fn test_mathieu_cem_sem_km251() {
    // `|q| > 2102`, for which `mtu0` in xsf would read out of bounds, or `m > 65536`
    for (y, yp) in [
        xsf::mathieu_cem(0, 2103.0, 10.0),
        xsf::mathieu_cem(0, -2103.0, 10.0),
        xsf::mathieu_sem(1, 2103.0, 10.0),
        xsf::mathieu_sem(1, -2103.0, 10.0),
        xsf::mathieu_cem(65_537, 1.0, 10.0),
        xsf::mathieu_sem(65_537, 1.0, 10.0),
    ] {
        assert!(y.is_nan() && yp.is_nan());
    }
    assert_eq!(xsf::mathieu_sem(0, 2103.0, 10.0), (0.0, 0.0));
}

#[test]
fn test_mathieu_huge_q() {
    // `km` would overflow `int`
    for q in [1e10, f64::INFINITY, f64::NAN] {
        for (y, yp) in [
            xsf::mathieu_cem(0, q, 10.0),
            xsf::mathieu_sem(1, q, 10.0),
            xsf::mathieu_modcem1(0, q, 1.0),
            xsf::mathieu_modsem1(1, q, 1.0),
            xsf::mathieu_modcem2(0, q, 1.0),
            xsf::mathieu_modsem2(1, q, 1.0),
        ] {
            assert!(y.is_nan() && yp.is_nan(), "q = {q}");
        }
    }
}

#[test]
fn test_mathieu_ce_se_radians() {
    // the same functions as `mathieu_cem` and `mathieu_sem`, of an angle in radians
    for (m, q, deg) in [(0, 1.0, 30.0), (3, 5.0, 100.0), (4, -2.5, 45.0), (5, -10.0, 200.0)] {
        let rad = f64::to_radians(deg);
        for (actual, desired) in [
            (xsf::mathieu_ce(m, q, rad), xsf::mathieu_cem(m, q, deg)),
            (xsf::mathieu_se(m, q, rad), xsf::mathieu_sem(m, q, deg)),
        ] {
            assert!(desired.0.is_finite() && desired.1.is_finite(), "{desired:?}");
            xsref::assert_close(actual, desired, 1e-13, (m, q, deg));
        }
    }
    // NaN, as in SciPy, unlike `mathieu_sem`
    xsref::assert_nan(
        |(q, x)| xsf::mathieu_se(0, q, x),
        &[(f64::NAN, 1.0), (f64::INFINITY, 1.0), (1.0, f64::NAN)],
    );
}

#[test]
fn test_mathieu_fourier_index() {
    // Indexed 55-digit Fourier eigenvectors, checked at two truncation lengths.
    xsref::assert_cases(
        mathieu_cem,
        3e-13,
        &[((34, 225.0, 17.0), (-0.310_224_323_123_159_56, -29.414_627_465_477_14))],
    );
    xsref::assert_cases(
        mathieu_sem,
        3e-13,
        &[((47, 225.0, 17.0), (0.008_682_560_282_414_987, 44.824_793_044_686_58))],
    );
    let coeffs = xsf::mathieu_even_coef(34, 225.0).unwrap();
    let x = 17.0f64.to_radians();
    let from_coeffs = coeffs
        .iter()
        .enumerate()
        .map(|(j, a)| a * (2.0 * j as f64 * x).cos())
        .sum::<f64>();
    xsref::assert_close(from_coeffs, -0.310_224_323_123_159_56, 3e-13, (34, 225.0, 17.0));

    // Bessel cross products using the indexed Fourier eigenvector.
    xsref::assert_cases(
        mathieu_modsem2,
        3e-13,
        &[((47, 225.0, 0.27), (-185_326_598_601.070_37, 7_633_945_299_425.866))],
    );
}

#[test]
#[expect(
    clippy::excessive_precision,
    reason = "retain 17 digits of the Arb references"
)]
fn test_mathieu_mod_turning_point() {
    // Arb Bessel products with the indexed Fourier eigenpair, at the exact f64 inputs.
    let cases = [
        ((48, 298.0, 1.092), (0.179_079_518_567_062_72, -0.784_808_763_072_281_38)),
        ((46, 246.0, 1.15), (0.179_857_728_452_621_90, -0.892_291_899_447_345_54)),
        // The first Fourier coefficient underflows at this order.
        ((398, 110.0, 3.625), (0.030_369_911_314_608_520, 2.224_737_737_408_204_2)),
    ];
    for f in [mathieu_modcem1, mathieu_modsem1] {
        xsref::assert_cases(f, 5e-14, &cases);
    }
    let cases = [
        ((40, 185.0, 1.13), (-0.078_413_910_132_724_980, 3.108_960_582_460_831_8)),
        ((40, 185.0, -1.13), (-2.889_241_264_228_568_6e26, 7.796_970_037_157_059_4e26)),
    ];
    for f in [mathieu_modcem2, mathieu_modsem2] {
        xsref::assert_cases(f, 5e-14, &cases);
    }
    // Odd orders take the other Bessel index offset.
    xsref::assert_cases(
        mathieu_modcem1,
        5e-14,
        &[((49, 290.0, 1.053), (0.122_419_485_145_372_18, 1.472_561_778_225_545_4))],
    );
    xsref::assert_cases(
        mathieu_modsem2,
        5e-14,
        &[((39, 130.0, 1.228), (-0.228_792_513_984_064_91, 2.455_250_199_897_938_1))],
    );
}

#[test]
#[expect(
    clippy::excessive_precision,
    reason = "retain 17 digits of the Arb references"
)]
fn test_mathieu_mod1_large_order_before_turning_point() {
    xsref::assert_cases(
        mathieu_modcem1,
        5e-14,
        &[((310, 892.1875, 0.25), (9.949_884_460_328_270_1e-243, 3.052_118_647_790_734_7e-240))],
    );
    // An odd order at a negative argument.
    xsref::assert_cases(
        mathieu_modsem1,
        5e-14,
        &[((309, 875.0, -0.25), (-8.062_252_517_602_887_1e-243, 2.465_449_803_700_293_4e-240))],
    );
}

#[test]
fn test_mathieu_mod1_later_pivot() {
    // Around the largest Fourier coefficient, the products of Bessel functions cancel here. The
    // values are to 60 digits, from `_mathieu_radial` in tools/accuracy/specs.py.
    xsref::assert_cases(
        mathieu_modcem1,
        1e-13,
        &[
            ((92, 900.0, 0.1), (4.259_870_891_493_181e-31, 3.481_662_843_843_73e-29)),
            ((150, 1500.0, -0.4), (2.305_358_662_279_500_4e-46, -3.140_462_137_268_951e-44)),
        ],
    );
    xsref::assert_cases(
        mathieu_modsem1,
        1e-13,
        &[
            ((92, 900.0, 0.1), (4.259_870_229_483_157e-31, 3.481_663_384_556_044_7e-29)),
            // The rounding errors of the arguments matter for the value near x = 0.
            ((140, 1600.0, 3e-4), (7.408_715_357_694_965e-61, 2.470_791_543_425_99e-57)),
        ],
    );
}

#[test]
fn test_mathieu_modcem1_truncated_orders() {
    // 50 digits from `_mathieu_radial` in tools/accuracy/specs.py.
    xsref::assert_cases(
        mathieu_modcem1,
        5e-14,
        &[
            ((60, 1.01e-7, 1.0), (1.604_484_541_226_678_8e-284, 9.626_907_246_359_996e-283)),
            ((80, 1.01e-7, -3.0), (2.926_84e-319, -2.341_494_7e-317)),
            ((175, 550.0, 0.0), (2.251_463_304_715_216_6e-131, 0.0)),
        ],
    );
}

#[test]
fn test_mathieu_modsem1_truncated_orders() {
    // 50 digits from `_mathieu_radial` in tools/accuracy/specs.py.
    xsref::assert_cases(
        mathieu_modsem1,
        5e-14,
        &[
            ((60, 1.01e-7, 3.0), (2.092_537_715_187_922_4e-232, 1.255_522_622_123_923_3e-230)),
            ((60, 1.1e-7, 0.001), (2.183_975_474_220_44e-310, 2.186_595_616_019_961e-307)),
            ((65, 1e-8, -2.5), (-1.229_060_707_491_215e-300, 7.988_894_597_310_948e-299)),
            ((120, 1e-8, 10.2), (4.177_895_901_889_843_3e-184, 5.012_225_390_459_797e-182)),
        ],
    );
}

#[test]
fn test_mathieu_mod1_cancellation() {
    // jorenham/xsf-rust#4058. 50 digits from `_mathieu_radial` in tools/accuracy/specs.py.
    //
    // Each pair covers shifted Bessel products and continuation from the origin.
    xsref::assert_cases(
        mathieu_modcem1,
        1e-14,
        &[
            ((30, 3.5, 1.8), (5.040_822_411_078_509_4e-11, 1.404_428_502_798_225e-9)),
            ((4, 1e-8, 1.0), (1.422_303_788_452_803_7e-17, 5.685_399_384_865_433e-17)),
        ],
    );
    xsref::assert_cases(
        mathieu_modsem1,
        1e-14,
        &[
            ((26, 0.6, 2.9), (4.016_400_842_555_596e-6, 8.857_515_080_316_528e-5)),
            ((3, 1e-8, 2.0), (8.404_714_603_814_265e-12, 2.521_445_308_148_825_8e-11)),
        ],
    );
    // Negative arguments, by parity
    xsref::assert_cases(
        mathieu_modcem1,
        1e-13,
        &[((100, 1.0, -4.65), (0.140_677_886_105_766_38, 0.956_270_683_933_354_9))],
    );
    xsref::assert_cases(
        mathieu_modsem1,
        1e-13,
        &[((100, 40.0, -2.8), (-0.144_023_071_881_133_76, -0.260_828_853_107_790_99))],
    );
    // Outside the spec domains (jorenham/xsf-rust#4068): m > 30, and Bessel orders truncated by
    // `jynb`.
    let large_m =
        [((143, 0.669, 3.1), (1.440_211_733_215_494_6e-111, 2.042_952_250_603_844_6e-109))];
    let small_q = [((24, 1e-10, 14.6), (0.064_737_396_106_407_25, 0.741_729_147_065_936_2))];
    for f in [mathieu_modcem1, mathieu_modsem1] {
        xsref::assert_cases(f, 1e-11, &large_m);
        xsref::assert_cases(f, 5e-11, &small_q);
    }
}
