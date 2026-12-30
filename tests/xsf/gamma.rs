use num_complex::{Complex64, c64};

use crate::{DENORM_MIN, ONE_BELOW, assert_inverse_probability};

xsref::tests! {
    test_gamma_f64: "gamma", "d-d", |x| xsf::gamma(x[0]);
}

#[test]
fn test_gamma_long_recurrence() {
    // Arb at the exact f64 inputs.
    xsref::assert_cases(
        xsf::gamma,
        5e-16,
        &[
            (-31.92, 6.342_043_937_509_075e-35),
            (-20.07, -4.790_776_122_641_902e-18),
            (-23.7, 1.630_964_758_569_596_6e-23),
            (30.94, 2.160_859_663_534_480_7e32),
        ],
    );
}

#[test]
fn test_gamma_between_centers() {
    // Arb. Far from the interpolation centers, the terms of the polynomial partly cancel.
    xsref::assert_cases(
        xsf::gamma,
        2.5e-16,
        &[
            (-31.751, 4.026_333_376_939_4e-35),
            (-27.2531, 1.744_568_587_162_671_5e-28),
            (-20.7532, -1.870_549_394_821_417_4e-19),
            (21.258, 5.312_148_689_824_305e18),
            (31.252, 6.282_888_857_171_272e32),
        ],
    );
}

/// `gamma(z)` as `[re, im]`, to check each part on its own
fn gamma_parts(z: Complex64) -> [f64; 2] {
    let w = xsf::gamma(z);
    [w.re, w.im]
}

#[test]
fn test_gamma_c64() {
    xsref::test("gamma", "cd-cd", |x| xsf::gamma(c64(x[0], x[1])));
    // Arb
    xsref::assert_cases(
        gamma_parts,
        2e-14,
        &[
            (c64(90.0, 725.0), [7.342_683_274_258_476e-239, 3.537_860_776_953_751e-239]),
            (c64(-150.3, 1e-3), [-1.509_708_216_788_055_7e-263, -1.101_871_876_271_030_4e-265]),
            (c64(150.3, 1e-3), [1.711_275_522_665_723_3e261, 8.572_369_188_696_343e258]),
            (c64(-400.0, 1.0), [-0.0, -0.0]),
            (c64(0.0, 450.0), [3.626_742_595_238_505e-309, -1.169_102_059_700_406_7e-308]),
            (c64(190.0, 1.0), [f64::INFINITY, f64::NEG_INFINITY]),
            (c64(190.0, 1e-60), [f64::INFINITY, 2.671_967_853_893_124_4e290]),
        ],
    );
    xsref::assert_cases(
        gamma_parts,
        1e-15,
        &[
            (c64(-19.5, 19.5), [-4.619_196_829_393_759e-41, -1.177_077_029_129_094_7e-40]),
            (c64(3.0, 4.0), [0.005_225_538_471_369_214_6, -0.172_547_079_294_300_2]),
            (c64(12.0, 17.0), [-78.688_618_585_254, 1_944.781_612_557_413_4]),
        ],
    );
    let w = xsf::gamma(c64(-0.183_890_728_936_351_3, 472.207_091_710_728_4));
    assert_eq!([w.re, w.im], [-DENORM_MIN, 0.0]);
    let parts = gamma_parts(c64(-70.0, -500.0));
    assert_eq!(parts.map(f64::to_bits), [-0.0, 0.0].map(f64::to_bits));
}

#[test]
fn test_gamma_c64_real_axis() {
    let inf = f64::INFINITY;
    xsref::assert_nan(xsf::gamma, &[c64(-2.0, 0.0)]);
    // overflow: inf + 0i instead of inf + NaN i
    xsref::assert_cases(gamma_parts, 0.0, &[(c64(200.0, 0.0), [inf, 0.0])]);

    for im in [0.0_f64, -0.0] {
        let w = xsf::gamma(c64(-0.5, im));
        assert!((w.re - (-3.544_907_701_811_032)).abs() <= 2.0 * f64::EPSILON);
        assert_eq!(w.im.to_bits(), (-im).to_bits());

        let w = xsf::gamma(c64(-0.9, im));
        assert_eq!(w.im.to_bits(), im.to_bits());

        let w = xsf::gamma(c64(-172.5, im));
        assert!(w.re.is_subnormal() && w.re.is_sign_negative());
        assert_eq!(w.im.to_bits(), (-im).to_bits());

        // The reciprocal of this negative subnormal overflows.
        xsref::assert_cases(gamma_parts, 0.0, &[(c64(-f64::from_bits(1 << 50), im), [-inf, -im])]);

        // Regression test: exp(loggamma(z)) lost accuracy and gave a nonzero imaginary part.
        xsref::assert_cases(
            gamma_parts,
            1e-14,
            &[
                (c64(-150.7, im), [-2.029_162_431_825_101e-264, -im]),
                (c64(-2.5, im), [-0.945_308_720_482_941_9, -im]),
            ],
        );

        xsref::assert_cases(
            gamma_parts,
            1e-14,
            &[(c64(150.7, im), [1.269_878_477_586_582e262, im])],
        );
    }
}

#[test]
fn test_gamma_c64_near_negative_real_axis() {
    // Arb
    xsref::assert_cases(
        gamma_parts,
        4.0 * f64::EPSILON,
        &[
            (c64(-3.3, 1e-300), [0.438_517_392_198_763_07, 1.587_587_958_376_626_3e-300]),
            (c64(-12.5, -1e-200), [-1.836_606_483_859_281e-9, 4.711_254_965_499_134_4e-209]),
            (c64(-19.0, 1e-300), [-2.441_959_423_156_902_7e-17, 8.220_635_246_624_329e282]),
            (c64(-0.5, 0.5), [-1.581_477_828_255_73, -0.054_850_170_827_764_78]),
            (c64(-21.75, 1e-30), [8.597_011_499_748_026e-21, -3.367_149_389_377_138_6e-52]),
            (c64(-30.0, 1e-20), [1.288_495_614_501_109_6e-32, -3.769_987_628_815_906e-13]),
            (c64(-100.3, -1e-100), [-1.043_143_249_578_308_8e-158, 7.193_143_577_199_239e-258]),
            (c64(-170.6, 1e-30), [-2.082_900_836_150_3e-308, -0.0]),
        ],
    );
    // Near a zero of the digamma function, where the imaginary part cancels
    xsref::assert_cases(
        gamma_parts,
        1e-14,
        &[(c64(-21.75, 1e-9), [8.597_011_499_748_026e-21, -3.367_149_389_377_136_7e-31])],
    );
    xsref::assert_cases(
        gamma_parts,
        1e-5,
        &[(
            c64(-27.759_811_695_826_706, 1e-30),
            [3.359_956_108_824_858_5e-29, 7.903_586_155_451_757e-74],
        )],
    );
}

#[test]
fn test_gamma_c64_log_overflow() {
    // Gamma underflows or overflows, and the imaginary part of its logarithm overflows.
    let y = 8.988_465_674_311_05e307;
    xsref::assert_cases(
        gamma_parts,
        0.0,
        &[
            (c64(10.0, y), [0.0, 0.0]),
            (c64(10.0, -y), [0.0, -0.0]),
            (c64(1e-30, y), [0.0, 0.0]),
            (c64(1e-30, -y), [0.0, -0.0]),
            (c64(-6.666_666_666_666_667, y), [0.0, 0.0]),
            (c64(-6.666_666_666_666_667, -y), [0.0, -0.0]),
            (c64(y, y), [f64::INFINITY, f64::NAN]),
        ],
    );
    // The sign of the real part of the logarithm is lost to cancellation.
    xsref::assert_nan(xsf::gamma, &[c64(2.229_373_124_571_598e303, 1e306)]);
}

#[test]
fn test_gamma_c64_underflow_at_large_even_real_part() {
    // the signs of the underflowed components (Arb)
    let x = 8.988_465_674_311_05e307;
    xsref::assert_cases(
        gamma_parts,
        0.0,
        &[
            (c64(-9_007_199_254_740_992.0, DENORM_MIN), [0.0, -0.0]),
            (c64(-9_007_199_254_740_992.0, -DENORM_MIN), [0.0, 0.0]),
            (c64(-1e17, 1.0), [0.0, -0.0]),
            (c64(-1e17, -1.0), [0.0, 0.0]),
            (c64(-2.998_076_996_061_15e154, 8.333_333_333_333_334), [-0.0, -0.0]),
            (c64(-2.998_076_996_061_15e154, -8.333_333_333_333_334), [-0.0, 0.0]),
            (c64(-x, 10.0), [-0.0, 0.0]),
            (c64(-x, -10.0), [-0.0, -0.0]),
            (c64(-x, 1e6), [0.0, 0.0]),
            (c64(-x, -1e6), [0.0, -0.0]),
        ],
    );
}

xsref::tests! {
    test_gammainc: "gammainc", "d_d-d", |x| xsf::gammainc(x[0], x[1]);
    test_gammaincc: "gammaincc", "d_d-d", |x| xsf::gammaincc(x[0], x[1]);
}

fn gammainc((a, x): (f64, f64)) -> f64 {
    xsf::gammainc(a, x)
}

fn gammaincc((a, x): (f64, f64)) -> f64 {
    xsf::gammaincc(a, x)
}

#[test]
fn test_gammainc_large_a() {
    // unlike in xsf (scipy/xsf#339): accurate near x ~ a for large `a`, where the power series
    // needs more terms than its iteration limit (mpmath, Arb)
    xsref::assert_cases(
        gammainc,
        1e-15,
        &[
            ((300_000.0, 297_500.0), 2.364_252_205_564_727e-6),
            ((1e6, 995_000.0), 2.749_580_359_270_071e-7),
            ((1e8, 99_950_000.0), 2.854_642_139_958_626e-7),
            ((1e10, 9_999_500_000.0), 2.865_326_545_108_891e-7),
            ((1e12, 999_970_000_000.0), 4.862_750_805_536_816e-198),
            ((2.67e7, 2.6515e7), 2.553_956_096_395_208e-282),
            ((1e10, 9.9963e9), 4.835_828_116_214_582e-300),
        ],
    );
    xsref::assert_cases(gammaincc, 9e-16, &[((1e8, 99_950_000.0), 0.999_999_714_535_786)]);
    xsref::assert_cases(
        |(a, p)| xsf::gammaincinv(a, p),
        1e-15,
        &[((1e10, 2.865_326_545_108_891e-7), 9_999_500_000.0)],
    );
}

#[test]
fn test_gammainc_large_a_tails() {
    // unlike in xsf (scipy/scipy#26535): accurate for |x - a| > 0.4 a, where these were ~2e-11 off
    // (mpmath, Arb)
    xsref::assert_cases(
        gammainc,
        3e-13,
        &[
            ((4_539.614_661_308_867, 2_638.637_810_126_278_5), 1.053_583_186_114_541_3e-246),
            ((5_965.501_074_765_158, 3_523.337_672_155_038_5), 2.834_471_063_272_162_8e-306),
            ((4_532.911_009_098_821, 2_712.174_570_596_431_7), 6.239_827_729_196_435e-223),
            ((4_600.020_859_664_592_5, 2_684.110_636_552_072_3), 1.001_757_841_288_208e-246),
        ],
    );
    // was 4.5e-12 off
    xsref::assert_cases(gammaincc, 3e-13, &[((4_757.0, 7_144.0), 3.356_618_642_771_360_5e-199)]);
    // monotone across |x - a| = 0.4 a, where these were ~1e-14 off
    let x = 77.1_f64;
    xsref::assert_cases(
        gammainc,
        1e-15,
        &[
            ((128.5, x.next_down()), 5.592_709_869_096_576_3e-8),
            ((128.5, x), 5.592_709_869_096_630_6e-8),
        ],
    );
    assert!(gammainc((128.5, x.next_down())) < gammainc((128.5, x)));
}

#[test]
fn test_gammainc_subnormal_lower_tail() {
    // Arb, rounded to f64.
    xsref::assert_cases(|(k, m)| xsf::pdtrc(k, m), 0.0, &[((1.0, 1e-155), 5e-311)]);
    xsref::assert_cases(
        gammainc,
        0.0,
        &[
            ((39.0, 1.8e-7), 4.426_317_329_860_23e-310),
            ((1e12, 999_961_540_000.0), DENORM_MIN),
            ((1e12, 999_962_019_091.0), 5.854_363_9e-316),
            ((22_999_986.0, 22_818_986.220_356_528), 1.228_469_596_15e-313),
            ((22_999_986.0, 22_818_986.220_356_53), 1.228_469_596_2e-313),
        ],
    );

    xsref::assert_cases(
        gammainc,
        2e-14,
        &[((6_480_108.0, 6_385_042.0), 1.538_149_086_145_571e-308)],
    );
    xsref::assert_cases(
        |(a, b, x)| xsf::gdtr(a, b, x),
        2e-14,
        &[((1.1, 6_480_415.0, 5_804_880.0), 2.111_378_544_604_395_6e-308)],
    );
}

#[test]
fn test_gammainc_huge_a() {
    // Arb: min(P, Q) < 10^(-6e306)
    assert_eq!(xsf::gammainc(f64::MAX, 3.0), 0.0);
    assert_eq!(xsf::gammaincc(4.4e306, 3.7e180), 1.0);
    assert_eq!(xsf::gammaincc(2.532_737_276_080_075_8e305, f64::MAX), 0.0); // MAX / ln(MAX)
    assert_eq!(xsf::chdtr(1e308, 3.0), 0.0);
    assert_eq!(xsf::pdtr(1e307, 1e306), 1.0);
}

#[test]
fn test_gammainc_tiny_a() {
    // unlike in xsf, these are accurate for tiny `a` (Arb)
    xsref::assert_cases(
        gammainc,
        0.0,
        &[
            ((1e-310, 0.5), 1.0), // was 0
            ((1e-300, 1.0), 1.0), // was 1.0000000000000238
        ],
    );
    xsref::assert_cases(
        gammaincc,
        1e-14,
        &[
            ((3e-309, 1e-4), 2.589_967_411_372_412e-308),
            ((1e-300, 1.0), 2.193_839_343_955_203e-301),
            ((1e-200, 2.0), 4.890_051_070_806_111_5e-202),
        ],
    );
    xsref::assert_cases(
        |(a, p)| xsf::gammainccinv(a, p),
        1e-15,
        &[((1e-200, 1e-210), 19.984_172_765_540_563)],
    );
}

#[test]
fn test_gdtr_rate_product_underflow() {
    // Arb
    let cases = [
        ((1e-100, 0.02, 1e-240), 1.602_773_406_801_394_7e-7),
        ((1.1, 1e32, 9.090_909_090_909_08e31), 2.832_080_613_554_918_3e-37),
    ];
    xsref::assert_cases(|(a, b, x)| xsf::gdtr(a, b, x), 1e-15, &cases);
    let cases = [((1e-100, 0.02, 1e-240), 0.999_999_839_722_659_3)];
    xsref::assert_cases(|(a, b, x)| xsf::gdtrc(a, b, x), 1e-15, &cases);
    let u = f64::from_bits(1);
    let cases = [
        ((0.5, u, u), 745.0 * u),
        ((1e-160, u, 1e-165), 748.0 * u),
        ((1.0, 4_398_046_511_100.0 * u, f64::MIN_POSITIVE / 2.0), 3_116_070_269_199_528.0 * u),
        ((1.0, u, 4.143_654_261_032_524e-309), 709.0 * u),
        ((1.0, 4_398_089_494_006.0 * u, f64::MIN_POSITIVE / 2.0), 3_116_100_723_119_270.0 * u),
        ((0.999_999_999_999_975_2, 2.0 * u, 3.227_081_183_269_37e-309), 1420.0 * u),
    ];
    xsref::assert_cases(|(a, b, x)| xsf::gdtrc(a, b, x), 0.0, &cases);
}

#[test]
fn test_gdtrc_rate_product() {
    // 256-bit Arb
    xsref::assert_cases(
        |(a, b, x)| xsf::gdtrc(a, b, x),
        1e-15,
        &[((3.08, 88.2, 49.4), 7.326_099_689_830_78e-9)],
    );
}

#[test]
fn test_gdtrc_asymptotic_rate_product() {
    // 256-bit Arb
    xsref::assert_cases(
        |(a, b, x)| xsf::gdtrc(a, b, x),
        1e-15,
        &[((1.1, 1e8, 90_900_000.0), 0.841_344_746_471_660_8)],
    );
}

#[test]
fn test_gammainc_tiny_a_near_1() {
    // unlike in xsf, these are not above 1 (mpmath: 1 - 5.2e-17)
    assert_eq!(xsf::gammainc(2e-16, 0.9), 1.0); // was 1 + 4.4e-16
    assert_eq!(xsf::chdtr(4e-16, 1.8), 1.0);
    assert_eq!(xsf::gdtr(2.0, 2e-16, 0.45), 1.0);
    // P = 1 - O(a) (mpmath)
    xsref::assert_cases(
        gammainc,
        1e-16,
        &[
            ((3e-14, 0.5), 0.999_999_999_999_983_2),   // was 1.9e-16 off
            ((1e-9, 1e-100), 0.999_999_770_318_732_8), // was 1.9e-16 off
            ((1e-6, 0.3), 0.999_999_094_323_186_3),    // was 4.1e-16 off
        ],
    );
}

#[test]
fn test_gammainc_small_a() {
    // unlike in xsf, these are accurate for a < 1 (mpmath)
    xsref::assert_cases(
        gammainc,
        3e-16,
        &[
            ((1e-10, 1e-50), 0.999_999_988_544_796_2), // was 4e-15 off
            ((1e-12, 0.3), 0.999_999_999_999_094_3),   // was 1.9e-15 off
        ],
    );
    xsref::assert_cases(
        gammaincc,
        2.1e-15,
        &[
            ((1e-10, 1.1), 1.859_909_045_564_036_6e-11), // was 1.7e-14 off
            ((1e-6, 1.0), 2.193_841_588_705_092_2e-7),   // was 4.7e-15 off
        ],
    );
}

#[test]
fn test_gammainc_far_from_a() {
    // unlike in xsf, `x^a e^-x / Gamma(a)` isn't `exp(a ln(x) - x - lgam(a))` for |x - a| > 0.4 a,
    // which loses ~eps times its largest term (Arb)
    xsref::assert_cases(
        gammainc,
        1e-15,
        &[
            ((120.0, 10.0), 7.397_669_455_489_574e-84),
            ((30.0, 1e-5), 3.769_951_145_241_386e-183),
            ((180.0, 20.0), 1.767_478_499_543_426_7e-104), // Gamma(a) overflows
            ((1000.0, 300.0), 2.414_920_148_296_785_6e-221),
        ],
    );
    xsref::assert_cases(
        gammaincc,
        1e-15,
        &[
            ((100.0, 700.0), 5.684_208_283_879_768e-179),
            ((160.0, 300.0), 2.686_206_949_999_588e-19),
            ((0.5, 600.0), 6.099_568_814_808_433_4e-263),
            ((0.99, 709.0), 1.132_809_914_017_541_5e-308), // e^-x is subnormal
            ((175.0, 350.0), 1.422_473_910_638_657_7e-25), // Gamma(a) overflows
            ((1000.0, 2000.0), 6.847_349_459_614_753e-136),
        ],
    );
}

#[test]
fn test_gammainc_near_a() {
    // Gamma(a) overflows (Arb)
    xsref::assert_cases(
        gammainc,
        1e-15,
        &[
            ((8500.0, 5700.0), 1.042_548_211_016_812_4e-261),
            ((10_617_984.0, 10_498_297.0), 7.189_623_434_722_247e-298),
        ],
    );
    xsref::assert_cases(
        gammaincc,
        1e-15,
        &[
            ((14_500.0, 18_900.0), 1.004_901_706_803_761_2e-244),
            ((1e17, 1.000_000_1e17), 8.979_463_233_539_416e-220), // a > 2^53
        ],
    );
}

#[test]
fn test_gammaincc_continued_fraction() {
    // where the continued fraction converges slowly (Arb)
    xsref::assert_cases(
        gammaincc,
        1e-15,
        &[
            ((0.8152, 1.145), 0.245_234_450_295_688_4),
            ((0.4907, 1.523), 0.078_856_959_512_796_04),
            ((0.06597, 1.336), 0.009_146_010_528_532_237),
            // where `1 - a` rounds, but `x - a` is exact
            ((1e18, 1.000_000_005e18), 2.866_515_837_729_502_4e-7),
        ],
    );

    xsref::assert_cases(gammaincc, 1e-15, &[((1e16, 1.000_000_06e16), 9.865_883_538_909_2e-10)]);
}

xsref::tests! {
    test_gammaincinv: "gammaincinv", "d_d-d", |x| xsf::gammaincinv(x[0], x[1]);
    test_gammainccinv: "gammainccinv", "d_d-d", |x| xsf::gammainccinv(x[0], x[1]);
    test_gammaln: "gammaln", "d-d", |x| xsf::gammaln(x[0]);
    test_gammasgn: "gammasgn", "d-d", |x| xsf::gammasgn(x[0]);
}

#[test]
fn test_gammasgn_large_negative() {
    // unlike in xsf, also for `x < -2^31`: Gamma(x) < 0 if floor(x) is odd, else Gamma(x) > 0
    xsref::assert_cases(
        |x| [xsf::gammasgn(x), xsf::gamma(x).signum()],
        0.0,
        &[(-2_147_483_648.5, [-1.0; 2]), (-2_147_483_649.5, [1.0; 2])],
    );
}

#[test]
fn test_gammaln_near_zeros() {
    // Arb, mpmath
    let cases = [
        (0.999_999_999_999_999_9, 6.408_381_213_480_008e-17),
        (0.998_046_875, 0.001_130_514_797_538_261_8),
        (2.0 - 3e-14, -1.267_339_238_848_292e-14),
        (1.15, -0.069_306_208_671_046_85),
        (1.85, -0.055_923_813_019_657_244),
        (1.999_999_999_9, -4.227_843_700_475_531_7e-11),
        (1.000_000_001, -5.772_157_118_381_039e-10),
        (0.999_999_999, 5.772_156_493_992_26e-10),
    ];
    xsref::assert_cases(xsf::gammaln, 1e-15, &cases);
    let x = cases.map(|(x, _)| x);
    assert_eq!(x.map(xsf::loggamma), x.map(xsf::gammaln));
    // the zeros are +0
    xsref::assert_cases(
        |x| [xsf::gammaln(x), xsf::loggamma(x)],
        0.0,
        &[(1.0, [0.0; 2]), (2.0, [0.0; 2])],
    );
}

#[test]
fn test_gammaln_near_negative_zeros() {
    // Arb
    xsref::assert_cases(
        xsf::gammaln,
        f64::EPSILON,
        &[
            (-2.457, 3.749_630_595_809_978_6e-5),
            (-2.7477, 3.322_312_413_865_517e-5),
            (-3.1436, -1.487_152_218_369_267_6e-4),
            (-3.955, -0.006_077_366_819_974_693),
            (-5.0082, 0.002_243_731_795_360_634_2),
            (-7.0002, -0.008_371_234_812_232_313),
        ],
    );
}

#[test]
fn test_gammaln_overflow_boundary() {
    // Arb on both sides of the overflow threshold.
    xsref::assert_cases(
        xsf::gammaln,
        f64::EPSILON,
        &[
            (2.5599e305, 1.797_634_536_347_38e308),
            (2.56e305, f64::INFINITY),
            (-2.56e305, f64::INFINITY),
        ],
    );
}

#[test]
fn test_gammaln_subnormal() {
    xsref::assert_cases(
        |x: f64| [xsf::gammaln(x), xsf::gammaln(-x)],
        0.0,
        &[
            (5e-309, [709.889_355_822_726; 2]),
            (2e-308, [708.503_061_461_606_1; 2]),
            (DENORM_MIN, [744.440_071_921_381_2; 2]),
            (f64::MIN_POSITIVE.next_down(), [708.396_418_532_264_1; 2]),
            (f64::MIN_POSITIVE, [708.396_418_532_264_1; 2]),
            (f64::MIN_POSITIVE.next_up(), [708.396_418_532_264_1; 2]),
        ],
    );
}

#[test]
fn test_gamma_special_values() {
    xsref::assert_cases(
        xsf::gamma,
        0.0,
        &[
            // Signed pole from Gamma(x) ~ 1/x.
            (-0.0, f64::NEG_INFINITY),
        ],
    );
}

#[test]
fn test_gamma_range_edges() {
    // Arb; MAXGAM is the largest input with a finite Gamma
    xsref::assert_cases(
        xsf::gamma,
        4e-16,
        &[
            (171.624_376_956_302_7, 1.797_693_134_862_229_9e308),
            (-172.0001, -4.682_413_637_825_398e-308),
        ],
    );
    // subnormal and underflowing results are correctly rounded
    xsref::assert_cases(
        xsf::gamma,
        0.0,
        &[
            (-171.7, 8.527_254_572_777_3e-311),
            (-172.5, -1.119_783_503_29e-312),
            (-177.5, DENORM_MIN),
            (-1000.5, -0.0),
            (171.624_376_956_302_74, f64::INFINITY),
        ],
    );
}

#[test]
fn test_gammaln_special_values() {
    xsref::assert_cases(
        xsf::gammaln,
        0.0,
        &[
            // NaN and infinite inputs.
            (f64::NAN, f64::NAN),
            (f64::INFINITY, f64::INFINITY),
            (f64::NEG_INFINITY, f64::INFINITY),
            // Log of the absolute value at the pole.
            (-0.0, f64::INFINITY),
        ],
    );
}

#[test]
fn test_gammaincinv_special_values() {
    assert_inverse_probability(
        |p| xsf::gammaincinv(1.0, p),
        4.0 * f64::EPSILON,
        &[
            // Lower-tail support endpoints.
            (0.0, 0.0),
            (-0.0, 0.0),
            (1.0, f64::INFINITY),
            // Interior neighbours from -log1p(-p), rounded to f64.
            (DENORM_MIN, DENORM_MIN),
            (ONE_BELOW, -(-ONE_BELOW).ln_1p()),
        ],
    );
}

#[test]
fn test_gammainccinv_special_values() {
    assert_inverse_probability(
        |p| xsf::gammainccinv(1.0, p),
        4.0 * f64::EPSILON,
        &[
            // Upper-tail support endpoints.
            (0.0, f64::INFINITY),
            (-0.0, f64::INFINITY),
            (1.0, 0.0),
            // Interior neighbours from -log(p).
            (DENORM_MIN, -DENORM_MIN.ln()),
            (ONE_BELOW, -ONE_BELOW.ln()),
        ],
    );
}
