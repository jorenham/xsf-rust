#![allow(clippy::needless_range_loop)]

use core::f64::consts::PI;

use num_complex::{Complex64, c64};

use crate::DENORM_MIN;

mod sequence;

xsref::tests! {
    test_bessel_j0: "cyl_bessel_j0", "d-d", |x| xsf::bessel_j0(x[0]);
    test_bessel_j1: "cyl_bessel_j1", "d-d", |x| xsf::bessel_j1(x[0]);
    test_bessel_j_f64: "cyl_bessel_j", "d_d-d", |x| xsf::bessel_j(x[0], x[1]);
    test_bessel_j_c64: "cyl_bessel_j", "d_cd-cd", |x| xsf::bessel_j(x[0], c64(x[1], x[2]));
    test_bessel_je_f64: "cyl_bessel_je", "d_d-d", |x| xsf::bessel_je(x[0], x[1]);
    test_bessel_je_c64: "cyl_bessel_je", "d_cd-cd", |x| xsf::bessel_je(x[0], c64(x[1], x[2]));

    test_bessel_y0: "cyl_bessel_y0", "d-d", |x| xsf::bessel_y0(x[0]);
    test_bessel_y1: "cyl_bessel_y1", "d-d", |x| xsf::bessel_y1(x[0]);
    test_bessel_y_f64: "cyl_bessel_y", "d_d-d", |x| xsf::bessel_y(x[0], x[1]);
    test_bessel_y_c64: "cyl_bessel_y", "d_cd-cd", |x| xsf::bessel_y(x[0], c64(x[1], x[2]));
    test_bessel_ye_f64: "cyl_bessel_ye", "d_d-d", |x| xsf::bessel_ye(x[0], x[1]);
    test_bessel_ye_c64: "cyl_bessel_ye", "d_cd-cd", |x| xsf::bessel_ye(x[0], c64(x[1], x[2]));
}

const HANKEL_CUT: [(f64, f64); 3] = [
    // Integer, half-integer and negative fractional orders on the upper lip.
    (0.0, -0.5),
    (0.5, -2.0),
    (-1.25, -5.0),
];

fn check_hankel_cut(
    real: impl Fn(f64, f64) -> Complex64,
    complex: impl Fn(f64, Complex64) -> Complex64,
) {
    for (v, x) in HANKEL_CUT {
        assert_eq!(real(v, x), complex(v, c64(x, 0.0)), "v={v}, x={x}");
    }
}

/// `J_v(x)`, asserting that `bessel_je` gives the same bits
fn bessel_j_je((v, x): (f64, f64)) -> f64 {
    let j = xsf::bessel_j(v, x);
    xsref::assert_close(xsf::bessel_je(v, x), j, 0.0, (v, x));
    j
}

/// `Y_v(x)`, asserting that `bessel_ye` gives the same bits
fn bessel_y_ye((v, x): (f64, f64)) -> f64 {
    let y = xsf::bessel_y(v, x);
    xsref::assert_close(xsf::bessel_ye(v, x), y, 0.0, (v, x));
    y
}

/// `[J_v(x), Y_v(x)]`, asserting that the scaled functions give the same bits
fn bessel_jy_jye(vx: (f64, f64)) -> [f64; 2] {
    [bessel_j_je(vx), bessel_y_ye(vx)]
}

fn re_im(z: Complex64) -> [f64; 2] {
    [z.re, z.im]
}

#[test]
fn test_hankel_1_real_cut() {
    check_hankel_cut(xsf::hankel_1, xsf::hankel_1);

    // Arb
    xsref::assert_cases(
        |(v, x)| {
            let h = xsf::hankel_1(v, x);
            assert_eq!(h, xsf::hankel_1(v, c64(x, 0.0)));
            assert_eq!(h, xsf::hankel_1(v, c64(x, -0.0)));
            [h.re, h.im]
        },
        1e-13,
        &[
            ((-3.7, -8e-84), [-1.734_667_782_839_35e-310, f64::NEG_INFINITY]),
            ((3.7, -9.7e-84), [f64::INFINITY, -1.428_987_108_988_625e308]),
            ((-150.5, -0.98), [-3.371_315_465_681e-311, -6.273_695_593_566_714e307]),
            ((-151.5, 0.5), [f64::NEG_INFINITY, -0.0]),
            ((-1.5, 1e-218), [f64::NEG_INFINITY, -0.0]),
            ((30.5, 0.1), [1.415_666_170_541_475_3e-73, -7.372_109_388_130_082e70]),
            ((-5.3, -0.5), [-3.160_973_872_728_537e-6, -19_088.349_722_574_31]),
            ((1000.0, 9e4), [-7.567_629_866_817_295e-4, -2.549_764_594_564_594e-3]),
            ((700.5, -9e4), [1.924_498_464_724_656_3e-3, 1.835_775_845_278_689e-3]),
        ],
    );
}

#[test]
fn test_hankel_2_real_cut() {
    check_hankel_cut(xsf::hankel_2, xsf::hankel_2);

    // Arb at the exact binary64 inputs, using Debye for the large-order row.
    xsref::assert_cases(
        |(v, x)| {
            let h = xsf::hankel_2(v, x);
            assert_eq!(h, xsf::hankel_2(v, c64(x, 0.0)));
            [h.re, h.im]
        },
        1e-13,
        &[
            ((-49.7, -676.0), [0.000_720_414_960_908_410_7, -0.005_685_544_463_104_944]),
            ((1000.0, 9e4), [-7.567_629_866_817_295e-4, 2.549_764_594_564_594e-3]),
            ((1000.0, -2000.0), [0.040_093_653_852_661_316, 0.013_745_592_437_841_708]),
            ((1e14, -3e14), [5.649_980_105_863_917e-8, 4.354_421_711_046_406_5e-8]),
            ((1.5, -3e-206), [-1.535_529_553_205_935_3e308, -1.381_976_597_885_34e-309]),
            ((-1.25, -2.5e-247), [1.227_534_465_793_119_3e308, -2.074_466_469_521_92e-309]),
            ((-1.25, -2e-247), [1.622_449_586_265_635_3e308, -1.569_527_405_367_037e-309]),
            ((-1.25, 2e-247), [-1.147_245_104_581_739_2e308, -1.147_245_104_581_739_2e308]),
            ((-1.25, -1.4e-247), [f64::INFINITY, -1.004_943_055_219_62e-309]),
            ((1.25, -1.4e-247), [-1.791_775_785_664_499_8e308, -1.791_775_785_664_499_8e308]),
            ((2.5, 4.7e-124), [2.547_378_313_743_84e-310, f64::INFINITY]),
            ((3.7, -9.7e-84), [f64::NEG_INFINITY, 1.428_987_108_988_625e308]),
            ((-3.7, -4.7e-84), [f64::NEG_INFINITY, f64::NEG_INFINITY]),
            ((140.0, -0.513), [f64::from_bits(1), f64::INFINITY]),
            ((3.0, -1.69e-107), [-f64::from_bits(61), f64::NEG_INFINITY]),
            ((15.3, 2.0), [3.150_900_157_212_655_5e-13, 66_601_416_196.933_85]),
            ((-1.25, -0.01), [217.022_359_294_996_2, -0.001_173_482_407_566_308_2]),
        ],
    );
    // Here 3 J_v(|x|) is too close to a rounding midpoint to resolve.
    xsref::assert_nan(
        |(v, x)| re_im(xsf::hankel_2(v, x)),
        &[(140.0, -0.511_085_883_140_232_6), (3.0, -1.703_183_936_003_260_3e-107)],
    );
    xsref::assert_cases(
        |(v, x)| {
            let h = xsf::hankel_2_prime(v, x, 2);
            assert_eq!(h, xsf::hankel_2_prime(v, c64(x, 0.0), 2));
            [h.re, h.im]
        },
        1e-13,
        &[((40.8, -675.0), [-0.006_376_775_840_180_609, -0.017_829_822_164_995_994])],
    );
}

#[test]
fn test_hankel_real_large_order() {
    // Arb
    let (v, x) = (141.5, 0.8);
    xsref::assert_close(
        re_im(xsf::hankel_1(v, x)),
        [2.172_251_817_446_039e-301, -1.035_596_227_342_694e298],
        2e-15,
        (v, x),
    );
    xsref::assert_close(
        re_im(xsf::hankel_2e(v, -x)),
        [-7.215_068_397_642_673e297, 7.428_912_613_968_485e297],
        2e-15,
        (v, -x),
    );
    xsref::assert_close(
        re_im(xsf::hankel_1_prime(v, x, 1)),
        [3.842_109_426_140_962_3e-299, 1.831_681_343_705_089_4e300],
        2e-15,
        (v, x),
    );
    xsref::assert_close(
        re_im(xsf::hankel_1(25.5, 20.0)),
        [0.006_699_419_168_668_342, -3.039_784_710_880_148],
        2e-15,
        (25.5, 20.0),
    );
    xsref::assert_close(
        re_im(xsf::hankel_1(-39.8, 35.1)),
        [-0.563_236_899_531_048_8, -0.805_458_212_443_306_1],
        2e-15,
        (-39.8, 35.1),
    );
    xsref::assert_close(
        re_im(xsf::hankel_2e(33.7, -23.2)),
        [-29.150_352_693_958_63, -106.833_286_025_999_66],
        2e-15,
        (33.7, -23.2),
    );
}

#[test]
fn test_hankel_1e_real_cut() {
    check_hankel_cut(xsf::hankel_1e, xsf::hankel_1e);
}

#[test]
fn test_hankel_2e_real_cut() {
    check_hankel_cut(xsf::hankel_2e, xsf::hankel_2e);
}

#[test]
fn test_hankel_1_prime_real_cut() {
    check_hankel_cut(|v, x| xsf::hankel_1_prime(v, x, 1), |v, z| xsf::hankel_1_prime(v, z, 1));

    // Arb
    xsref::assert_cases(
        |(v, x, n)| {
            let h = xsf::hankel_1_prime(v, x, n);
            assert_eq!(h, xsf::hankel_1_prime(v, c64(x, 0.0), n));
            [h.re, h.im]
        },
        1e-13,
        &[
            ((86.0, 172.0, 1), [-0.056_616_864_276_709_57, 2.441_495_774_820_768e-4]),
            ((40.0, 0.00587, 40), [9.093_301_780_011_6e-13, -1.010_740_370_984_857_2e307]),
            ((-33.5, -5.073e-8, 2), [-2.920_370_441_917_166e-275, -6.181_587_157_586_284e307]),
        ],
    );
}

#[test]
fn test_hankel_2_prime_real_cut() {
    check_hankel_cut(|v, x| xsf::hankel_2_prime(v, x, 2), |v, z| xsf::hankel_2_prime(v, z, 2));

    // Arb
    xsref::assert_cases(
        |(v, x)| {
            let h = xsf::hankel_2_prime(v, x, 1);
            assert_eq!(h, xsf::hankel_2_prime(v, c64(x, 0.0), 1));
            [h.re, h.im]
        },
        1e-13,
        &[
            ((-46.0, -9e-6), [-3.110_588_183_237_966_6e-297, 1.743_418_607_899_117_6e308]),
            ((0.75, -6e-177), [8.505_267_886_261_661e307, -8.505_267_886_261_661e307]),
            ((0.92, -2.3e-161), [3.865_102_509_316_239_4e307, -1.505_358_038_173_090_2e308]),
        ],
    );
    xsref::assert_cases(
        |(v, z)| {
            let h = xsf::hankel_2_prime(v, z, 1);
            [h.re, h.im]
        },
        1e-13,
        &[(
            (0.92, c64(1.4e-161, 1.9e-161)),
            [-1.441_532_596_385_681_6e308, 3.312_685_320_124_485_5e307],
        )],
    );
    xsref::assert_cases(
        |(v, x, n)| {
            let h = xsf::hankel_2_prime(v, x, n);
            assert_eq!(h, xsf::hankel_2_prime(v, c64(x, 0.0), n));
            [h.re, h.im]
        },
        1e-13,
        &[
            ((33.5, 5.073e-8, 2), [2.920_370_441_917_166e-275, 6.181_587_157_586_284e307]),
            (
                (1.0_f64.next_up(), 2e-103, 2),
                [5.551_115_123_125_491e86, 1.591_549_430_919_037_7e308],
            ),
            ((1.0, 7.496e-78, 3), [-0.375, f64::NEG_INFINITY]),
        ],
    );
}

#[test]
fn test_bessel_signed_zero() {
    // Integer orders at -0: J_v and I_v have parity (-1)^v, and J_-v = (-1)^v J_v.
    for (v, j, i) in
        [(-2.0, 0.0, 0.0), (-1.0, 0.0, -0.0), (0.0, 1.0, 1.0), (1.0, -0.0, -0.0), (2.0, 0.0, 0.0)]
    {
        let x = -0.0;
        xsref::assert_close([xsf::bessel_j(v, x), xsf::bessel_je(v, x)], [j; 2], 0.0, (v, x));
        xsref::assert_close([xsf::bessel_i(v, x), xsf::bessel_ie(v, x)], [i; 2], 0.0, (v, x));
    }
    // Noninteger orders at ±0: the sign of (x/2)^v / Γ(v + 1) (DLMF 10.2.2, 10.25.2)
    let inf = f64::INFINITY;
    xsref::assert_cases(
        |(v, x)| {
            [xsf::bessel_j(v, x), xsf::bessel_je(v, x), xsf::bessel_i(v, x), xsf::bessel_ie(v, x)]
        },
        0.0,
        &[((1.25, 0.0), [0.0; 4]), ((-1.25, -0.0), [-inf; 4]), ((-0.5, 0.0), [inf; 4])],
    );
}

#[test]
fn test_bessel_j_small_x() {
    xsref::assert_cases(
        bessel_j_je,
        5e-16,
        &[
            // Arb
            ((11.0, -7.75), -0.019_793_445_467_583_23),
            ((4.668, 9.898e-65), 9.647_052_204_945_535e-303),
            ((-9.0, 4.894e-3), -8.668_469_615_406_986e-30),
            ((-0.4936, 2.189e-255), 4.031_643_590_402_642e125),
        ],
    );
}

#[test]
fn test_bessel_y_small_order_tiny_x() {
    xsref::assert_cases(
        bessel_y_ye,
        5e-16,
        &[
            // Arb
            ((0.4819, 1.495e-194), -2.073_599_731_555_755_8e93),
            ((-1.6, 8.387e-184), -2.227_470_048_678_354e292),
        ],
    );
}

#[test]
fn test_bessel_j_c64_real_axis() {
    // Arb
    let cases = [
        ((1000.0, 9e4), [c64(-7.567_629_866_817_295e-4, 0.0); 2]),
        ((700.5, 9e4), [c64(1.835_775_845_278_689e-3, 0.0); 2]),
        ((3000.0, 9e4), [c64(4.715_843_518_325_123e-4, 0.0); 2]),
        ((1000.0, -9e4), [c64(-7.567_629_866_817_295e-4, 0.0); 2]),
        ((700.5, -9e4), [c64(0.0, 1.835_775_845_278_689e-3); 2]),
        ((700.5, -700.5), [c64(0.0, 0.050_365_796_213_475_214); 2]),
        ((50.0, -100.0), [c64(-0.038_698_339_728_525_384, 0.0); 2]),
        ((1000.0, -990.0), [c64(0.012_361_942_456_230_18, 0.0); 2]),
        ((1e8, -2e15), [c64(1.676_454_183_628_147e-8, 0.0); 2]),
    ];
    for im in [0.0, -0.0] {
        xsref::assert_cases(
            |(v, x)| [xsf::bessel_j(v, c64(x, im)), xsf::bessel_je(v, c64(x, im))],
            1e-15,
            &cases,
        );
    }
    assert_eq!(xsf::bessel_j(1000.0, c64(-9e4, -0.0)).im, 0.0);
    assert_eq!(xsf::bessel_je(700.5, c64(-700.5, -0.0)).re, 0.0);
    let j = c64(1.587_900_466_974_014_5e-306, 0.0); // Arb
    xsref::assert_close(xsf::bessel_j(0.945, c64(5e-324, 0.0)), j, 1e-12, (0.945, 5e-324));
}

#[test]
fn test_bessel_j0_rounds_to_one() {
    let x = 2.0_f64.powi(-26);
    let above = x.next_up();
    for sign in [1.0, -1.0] {
        xsref::assert_close(xsf::bessel_j0(sign * x), 1.0, 0.0, sign * x);
        xsref::assert_close(xsf::bessel_j0(sign * above), 1.0_f64.next_down(), 0.0, sign * above);
    }
}

#[test]
fn test_bessel_y0_tiny() {
    let x = 2.0_f64.powi(-28);
    let above = x.next_up();
    // Arb
    xsref::assert_cases(
        xsf::bessel_y0,
        2e-16,
        &[(x, -12.429_397_903_657_176), (above, -12.429_397_903_657_176)],
    );
}

#[test]
fn test_bessel_y01_cancellation() {
    // Arb: the terms cancelled below x = 5, and 1/x overflowed
    xsref::assert_cases(
        xsf::bessel_y0,
        5e-16,
        &[
            (3.957_678_419_314_858, -4.333_106_464_293_519_4e-17),
            (4.7, -0.249_387_647_244_972_06),
            (4.9, -0.292_054_594_244_014_2),
        ],
    );
    xsref::assert_close(xsf::bessel_y1(4.7), 0.244_501_296_847_137_23, 5e-16, 4.7);
    let y1 = -1.688_646_611_054_592_5e308;
    xsref::assert_close(xsf::bessel_y1(3.77e-309), y1, 5e-16, 3.77e-309);
}

#[test]
fn test_bessel_j1_subnormal_midpoints() {
    let min_normal = f64::MIN_POSITIVE.to_bits();
    for (input, expected) in [
        (0, 0),
        (1, 0),
        (2, 1),
        (3, 1),
        (4, 2),
        (min_normal - 1, min_normal / 2 - 1),
        (min_normal + 3, min_normal / 2 + 1),
        (2 * min_normal - 2, min_normal - 1),
        (2 * min_normal - 1, min_normal - 1),
        (2 * min_normal, min_normal),
        (2 * min_normal + 1, min_normal + 1),
    ] {
        for sign in [0, (-0.0_f64).to_bits()] {
            let (x, expected) = (f64::from_bits(input | sign), f64::from_bits(expected | sign));
            xsref::assert_close([xsf::bessel_j1(x), xsf::bessel_j(1.0, x)], [expected; 2], 0.0, x);
        }
    }
}

#[test]
fn test_bessel_y_and_k_signed_half_order_overflow() {
    // Arb signs on both sides of the positive and negative real axes.
    let inf = f64::INFINITY;
    for x in [1e-100, DENORM_MIN] {
        for re in [-x, x] {
            for im in [-x, x] {
                let z = c64(re, im);
                let k = c64(-inf, -inf.copysign(im));
                xsref::assert_close(xsf::bessel_k(3.5, z), k, 0.0, (3.5, z));
                xsref::assert_close(xsf::bessel_k(-3.5, z), k, 0.0, (-3.5, z));
                xsref::assert_close(xsf::bessel_y(3.5, z), -k, 0.0, (3.5, z));
            }
        }
    }
    // A nonreal point close to the cut can still have a finite component.
    let near_cut = c64(-1e-208, DENORM_MIN);
    for value in [xsf::bessel_y(1.5, near_cut), xsf::bessel_k(1.5, near_cut)] {
        assert!(!(value.re.is_infinite() && value.im.is_infinite()));
    }
}

#[test]
fn test_bessel_y_and_k_signed_small_argument_overflow() {
    let inf = f64::INFINITY;
    for (z, y, k) in [
        (c64(1e-110, 1e-110), c64(inf, inf), c64(-inf, -inf)),
        (c64(1e-110, -1e-110), c64(inf, -inf), c64(-inf, inf)),
    ] {
        xsref::assert_close(xsf::bessel_y(3.01, z), y, 0.0, (3.01, z));
        xsref::assert_close(xsf::bessel_k(3.01, z), k, 0.0, (3.01, z));
    }
    for re_sign in [-1.0, 1.0] {
        for im_sign in [-1.0, 1.0] {
            let z = c64(re_sign * 1e-100, im_sign * 3e-101);
            let k = c64(inf, -re_sign * im_sign * inf);
            for v in [4.0, 4.25] {
                xsref::assert_close(xsf::bessel_k(v, z), k, 0.0, (v, z));
                xsref::assert_close(xsf::bessel_k(-v, z), k, 0.0, (-v, z));
                xsref::assert_close(xsf::bessel_y(v, z), -k, 0.0, (v, z));
            }
        }
    }
    // At this diagonal a leading projection is zero. Its first correction is finite.
    let z = c64(1e-100, 1e-100);
    for value in [xsf::bessel_y(4.0, z), xsf::bessel_k(4.0, z)] {
        assert!(!value.im.is_infinite());
    }
}

#[test]
fn test_bessel_y_c64_positive_axis_overflow_recovery() {
    let large = 1.182_804_904_943_348_4e308;
    xsref::assert_cases(
        |(v, z)| {
            let y = xsf::bessel_y(v, z);
            [y.re, y.im]
        },
        1.6e-15,
        &[
            ((10.0, c64(1e-30, 0.0)), [-large, 0.0]),
            ((10.0, c64(1e-30, -0.0)), [-large, -0.0]),
            ((-10.0, c64(1e-30, 0.0)), [-large, 0.0]),
            ((-10.0, c64(1e-30, -0.0)), [-large, -0.0]),
            ((-9.0, c64(3.4e-34, 0.0)), [1.082_256_887_469_868_4e308, 0.0]),
            ((-9.0, c64(3.4e-34, -0.0)), [1.082_256_887_469_868_4e308, -0.0]),
        ],
    );
    let overflow = xsf::bessel_y(10.0, c64(9e-31, 0.0));
    assert_eq!(overflow, c64(f64::NEG_INFINITY, 0.0));

    let x = 8.41e-155_f64;
    let v = 2.0_f64.next_up();
    for im in [0.0, -0.0] {
        for x in [x, x.next_up()] {
            let y = xsf::bessel_y(v, c64(x, im));
            assert_eq!(y, c64(f64::NEG_INFINITY, 0.0));
        }
    }
}

#[test]
fn test_bessel_y_c64_real_axis() {
    // Arb
    let cases = [
        ((1000.0, 9e4), [c64(-2.549_764_594_564_594e-3, 0.0); 2]),
        ((700.5, 9e4), [c64(1.924_498_464_724_656_3e-3, 0.0); 2]),
        ((3000.0, 9e4), [c64(-2.618_223_492_143_597e-3, 0.0); 2]),
        ((700.5, -9e4), [c64(0.0, -1.924_498_464_724_656_3e-3); 2]),
        ((-100.0, -200.0), [c64(-0.059_902_943_572_273_55, 0.018_666_428_373_115_173); 2]),
    ];
    for im in [0.0, -0.0] {
        xsref::assert_cases(
            |(v, x)| [xsf::bessel_y(v, c64(x, im)), xsf::bessel_ye(v, c64(x, im))],
            1e-15,
            &cases,
        );
    }
}

#[test]
fn test_bessel_y_c64_axis_continuation() {
    let large = 1.182_804_904_943_348_4e308;
    let small = 2.691_144_455_467_36e-310;
    xsref::assert_cases(
        |(v, z)| {
            let y = xsf::bessel_y(v, z);
            [y.re, y.im]
        },
        2e-14,
        &[
            ((10.0, c64(-1e-30, 0.0)), [-large, 2.0 * small]),
            ((10.0, c64(0.0, 1e-30)), [large, -small]),
            ((10.0, c64(0.0, -1e-30)), [large, small]),
            ((10.0, c64(-1e-30, -0.0)), [-large, 2.0 * small]),
            ((10.0, c64(-0.0, 1e-30)), [large, -small]),
            ((10.0, c64(-0.0, -1e-30)), [large, small]),
            ((-10.0, c64(-1e-30, 0.0)), [-large, 2.0 * small]),
            ((-10.0, c64(0.0, 1e-30)), [large, -small]),
            ((-10.0, c64(0.0, -1e-30)), [large, small]),
            ((-10.0, c64(-1e-30, -0.0)), [-large, 2.0 * small]),
            ((-10.0, c64(-0.0, 1e-30)), [large, -small]),
            ((-10.0, c64(-0.0, -1e-30)), [large, small]),
            ((-9.0, c64(0.0, -3.4e-34)), [3.267_963_968_722_4e-310, 1.082_256_887_469_868_4e308]),
        ],
    );
}

#[test]
fn test_bessel_y_tiny_x() {
    // Arb: AMOS overflowed, returned NaN, or lost ~260 eps
    let min = f64::MIN_POSITIVE;
    xsref::assert_cases(
        |(v, x)| {
            let y = bessel_y_ye((v, x));
            for z in [c64(x, 0.0), c64(x, -0.0)] {
                assert_eq!([xsf::bessel_y(v, z), xsf::bessel_ye(v, z)], [c64(y, 0.0); 2]);
            }
            y
        },
        1e-15,
        &[
            ((1.0, 3.77e-309), -1.688_646_611_054_592_5e308),
            ((-1.0, 3.77e-309), 1.688_646_611_054_592_5e308),
            ((0.7, 5e-324), -1.384_251_714_624_215_7e226),
            ((1.002, min.next_down()), -1.180_166_076_736_686e308),
            ((1.002, min), -1.180_166_076_736_685_7e308),
            ((1.002, min.next_up()), -1.180_166_076_736_685_5e308),
            ((-1.002, min.next_down()), 1.180_142_781_268_715_2e308),
            ((-1.002, min), 1.180_142_781_268_715e308),
            ((-1.002, min.next_up()), 1.180_142_781_268_714_6e308),
            ((-1.001, 7.200_406_942_796_983e-309), 1.797_687_862_580_716_8e308),
            ((2.0, 1.129e-154), -9.989_005_098_181_863e307),
            ((2.0_f64.next_up(), 8.42e-155), -1.795_915_652_607_697_5e308),
            ((2.0_f64.next_up(), 8.415_836_302_186_886e-155), f64::NEG_INFINITY),
            ((36.44, 9e-8), -8.266_179_719_735_385e307),
            ((-36.44, 9e-8), -1.548_927_622_485_931_2e307),
        ],
    );
}

#[test]
fn test_bessel_y_negative_half_integer_tiny_x() {
    // mpmath: bessely(-2.5, 1e-200) = 5.3e-502 and bessely(-50.5, 1e-10) = 2.9e-586
    for (v, x) in [(-2.5, 1e-200), (-50.5, 1e-10)] {
        assert_eq!(xsf::bessel_y(v, x), 0.0);
        assert_eq!(xsf::bessel_ye(v, x), 0.0);
        assert_eq!(xsf::bessel_y(v, c64(x, 0.0)), c64(0.0, 0.0));
        assert_eq!(xsf::bessel_ye(v, c64(x, 0.0)), c64(0.0, 0.0));
    }
}

#[test]
fn test_bessel_y_integer_order_nan() {
    xsref::assert_nan(|(v, x)| xsf::bessel_y(v, x), &[(-2.0, f64::NAN)]);
}

xsref::tests! {
    test_bessel_i0: "cyl_bessel_i0", "d-d", |x| xsf::bessel_i0(x[0]);
    test_bessel_i0e: "cyl_bessel_i0e", "d-d", |x| xsf::bessel_i0e(x[0]);
    test_bessel_i1: "cyl_bessel_i1", "d-d", |x| xsf::bessel_i1(x[0]);
    test_bessel_i1e: "cyl_bessel_i1e", "d-d", |x| xsf::bessel_i1e(x[0]);
    test_bessel_i_f64: "cyl_bessel_i", "d_d-d", |x| xsf::bessel_i(x[0], x[1]);
    test_bessel_i_c64: "cyl_bessel_i", "d_cd-cd", |x| xsf::bessel_i(x[0], c64(x[1], x[2]));
    test_bessel_ie_f64: "cyl_bessel_ie", "d_d-d", |x| xsf::bessel_ie(x[0], x[1]);
    test_bessel_ie_c64: "cyl_bessel_ie", "d_cd-cd", |x| xsf::bessel_ie(x[0], c64(x[1], x[2]));
}

#[test]
fn test_bessel_i0_small() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        xsf::bessel_i0,
        2e-16,
        &[
            (1e-9, 1.0),
            (5.62e-8, 1.000_000_000_000_000_9),
            (1e-4, 1.000_000_002_5),
            (0.75, 1.145_646_778_044_001_4),
        ],
    );
}

#[test]
fn test_bessel_i1_i1e() {
    // Arb
    xsref::assert_cases(
        |x| [xsf::bessel_i1(x), xsf::bessel_i1e(x)],
        5e-16,
        &[
            (-7.4, [-227.174_982_483_076_95, -0.138_861_335_302_343_01]),
            (7.9, [363.853_944_084_508_4, 0.134_896_499_439_893_76]),
        ],
    );
    xsref::assert_close(xsf::bessel_i(1.0, 712.0), 2.466_677_013_524_615_3e307, 1e-15, (1, 712));
}

#[test]
fn test_bessel_integer_orders() {
    // Arb
    xsref::assert_cases(
        |(v, x)| xsf::bessel_j(v, x),
        2e-15,
        &[
            ((6.0, 20.5), 0.030_726_393_229_958_106),
            ((9.0, -30.5), 0.053_237_758_969_372_39),
            ((-13.0, 7.0), -0.000_770_221_572_522_133_1),
            ((22.0, 21.98), 0.158_582_908_993_967),
        ],
    );
    xsref::assert_close(xsf::bessel_y(13.0, 9.0), -3.177_880_119_081_578_4, 1e-15, (13, 9));
    assert_eq!(xsf::bessel_y(22.0, 1e-15), f64::NEG_INFINITY);
    xsref::assert_cases(
        |(v, x)| [xsf::bessel_i(v, x), xsf::bessel_ie(v, x)],
        1e-15,
        &[
            ((13.0, 7.0), [0.004_449_031_198_069_076, 4.056_991_313_708_593e-6]),
            ((-15.0, 2.6), [4.348_922_051_899_248e-11, 3.230_100_021_697_802e-12]),
            ((-6.0, -89.0), [1.551_448_446_600_348e37, 0.034_556_397_379_622_246]),
        ],
    );
    xsref::assert_cases(
        |(v, x)| [xsf::bessel_k(v, x), xsf::bessel_ke(v, x)],
        2e-15,
        &[
            ((21.0, 9.8), [1_215.565_469_281_508, 21_921_197.616_098_896]),
            ((-22.0, 0.7), [2.724_481_887_673_065_6e29, 5.486_432_777_755_911e29]),
        ],
    );
}

#[test]
fn test_bessel_k_low_orders() {
    // Arb; AMOS lost up to 97 eps to cancellation just below x = 2. The other cases check the
    // upward recurrence, the end of the integral's range, and a half-integer order.
    xsref::assert_cases(
        |(v, x)| [xsf::bessel_k(v, x), xsf::bessel_ke(v, x)],
        9e-16,
        &[
            ((0.466, 1.625), [0.192_044_753_407_835_3, 0.975_283_731_696_905_2]),
            ((0.1354, 1.833), [0.140_611_484_629_335_84, 0.879_189_674_690_092_2]),
            ((-0.45, 1.9), [0.134_609_771_191_316_45, 0.899_986_721_084_506_7]),
            ((1.124, 1.904), [0.167_907_745_906_881_9, 1.127_112_911_929_408_3]),
            ((12.3, 1.8), [141_857_850.042_176_93, 858_189_982.814_727_8]),
            ((1.49, 1.5), [0.377_732_468_879_240_2, 1.692_879_477_287_904]),
            ((45.5, 20.0), [313_774_766.243_774, 1.522_325_957_793_219e17]),
            ((0.2, 45.0), [5.335_801_333_630_141e-21, 0.186_402_330_097_925_84]),
        ],
    );
}

#[test]
fn test_bessel_moderate_and_large_orders() {
    // Arb; the recurrence, the uniform expansion, and the power series
    xsref::assert_cases(
        |(v, x)| [xsf::bessel_k(v, x), xsf::bessel_ke(v, x)],
        2e-15,
        &[
            ((20.5, 22.0), [5.120_025_925_087_375e-7, 1_835.484_671_137_252]),
            ((28.5, 0.7), [2.816_562_633_873_963_2e41, 5.671_860_629_723_869_5e41]),
            ((45.5, 9.0), [1.074_461_191_679_790_7e25, 8.706_449_213_104_005e28]),
            ((50.0, 9e-4), [6.644_299_214_362_247e229, 6.650_281_775_403_819e229]),
            ((150.0, 4.0), [1.299_017_349_492_936e215, 7.092_394_414_327_269e216]),
            ((3.5, 60.5), [9.442_243_843_170_746e-28, 0.177_783_465_232_434_27]),
        ],
    );
    xsref::assert_cases(
        |(v, x)| xsf::bessel_ie(v, x),
        2e-15,
        &[
            ((28.5, 2.4), 1.052_139_513_308_537_3e-29),
            ((30.0, -3.0), 3.869_723_916_532_098e-29),
            ((31.0, -3.0), -1.868_218_656_657_720_5e-30),
            ((31.7, 1.8), 6.475_995_574_198_156e-38),
            ((50.5, 0.5), 1.105_489_741_851_436_8e-96),
            ((24.5, 115.0), 0.002_735_187_400_369_383_5),
            ((600.0, 800.0), 2.197_003_500_501_278_3e-96),
        ],
    );
    xsref::assert_nan(|v| xsf::bessel_k(v, 2.0), &[f64::NAN]);
}

#[test]
fn test_bessel_i_ln() {
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        |(v, x)| xsf::bessel_i_ln(v, x),
        8.8e-16,
        &[
            ((0.0, 1e-8), 2.5e-17),
            ((0.0, 50.0), 47.127_575_501_871_8),
            ((1e-10, 1e-4), 1.567_372_809_415_816e-9),
            ((19.8, 14.19), -0.634_740_256_423_614_5),
            ((49.75, 35.0), 0.623_801_149_557_286_8),
            ((50.25, 35.0), 0.043_194_691_742_91),
            ((35.3, 89.65), 79.584_212_859_608_07),
            ((0.75, 720.0), 715.791_218_695_998_5),
            ((200.0, 1.0), -1_001.860_179_527_129_2),
            ((200.0, DENORM_MIN), -149_889.875_807_580_65),
            ((1e4, 5_000.0), -3_261.594_762_623_256_4),
            ((1.2e5, 9e4), 18_159.647_225_951_536),
            ((49.5, 1e300), 1e300),
            ((50.0, 1e300), 1e300),
            ((-0.5, 0.1), 0.930_492_882_673_941_9),
            ((-1.5, 1.2), -7.766_480_375_523_915),
            ((-50.5, 1e-310), 36_227.348_089_044_935),
            ((-50.5, 1e308), 1e308),
            ((-125.7, 83.44), -11.242_555_273_174_945),
            ((-201.5, 138.0), 4.309_023_257_962_876),
            ((-8.0, -3.125), -6.766_602_027_353_311),
        ],
    );
}

#[test]
fn test_bessel_i_ln_reflection_sign() {
    let v = -65.72;
    // Adjacent binary64 arguments on opposite sides of the zero, certified by Arb.
    let x = f64::from_bits(0x4045_d66c_e250_6abc);
    assert!(xsf::bessel_i_ln(v, x).is_nan());
    let log_i = xsf::bessel_i_ln(v, x.next_up());
    assert!((log_i - (-34.181_800_191_128_14)).abs() < 1e-10);
}

#[test]
fn test_bessel_i_ln_reflection_sign_large_order() {
    // Issue #2654. Arb certifies the signs for these root-neighbor inputs.
    assert!(xsf::bessel_i_ln(-141.83, f64::from_bits(0x4057_801f_59f8_e8d2)).is_nan());
    let log_i = xsf::bessel_i_ln(-159.99, f64::from_bits(0x405a_5145_a094_7ef2));
    assert!((log_i - (-42.015_382_310_197_785)).abs() < 1e-8, "{log_i}");
    // I is about 7.64e-23 here, so the log magnifies Debye truncation error.
    let log_i = xsf::bessel_i_ln(-125.707_449_838_393_29, 83.440_030_600_880_49);
    assert!((log_i - (-50.926_177_866_574_07)).abs() < 1e-3, "{log_i}");
}

#[test]
fn test_bessel_i_ln_special_values() {
    let f = xsf::bessel_i_ln;
    let inf = f64::INFINITY;
    for x in [0.0, -0.0] {
        assert_eq!(f(0.0, x), 0.0);
        xsref::assert_close(f(2.0, x), -inf, 0.0, (2.0, x));
        xsref::assert_close(f(-1.0, x), -inf, 0.0, (-1.0, x));
        xsref::assert_close(f(-0.5, x), inf, 0.0, (-0.5, x));
        assert!(f(-1.5, x).is_nan());
    }
    xsref::assert_close(f(-2.0, -inf), inf, 0.0, (-2.0, -inf));
    xsref::assert_close(f(-3.5, inf), inf, 0.0, (-3.5, inf));
    xsref::assert_close(f(f64::MAX, 1.0), -inf, 0.0, (f64::MAX, 1.0));
    xsref::assert_nan(
        |(v, x)| f(v, x),
        &[
            (3.0, -1.0),
            (0.5, -1.0),
            (3.0, -inf),
            (-1.5, 1.0),
            (-51.5, 34.0),
            (f64::NAN, 1.0),
            (1.0, f64::NAN),
            (inf, 1.0),
            (-inf, 1.0),
        ],
    );
}

#[test]
fn test_bessel_i_near_negative_integer() {
    // mpmath: besseli(-2.0000000000000004, 1e-150) = 1.7763568394005238e285
    xsref::assert_cases(
        |(v, x)| [xsf::bessel_ie(v, x), xsf::bessel_i(v, c64(x, 0.0)).re],
        1e-14,
        &[((-2.000_000_000_000_000_4, 1e-150), [1.776_356_839_400_523_8e285; 2])],
    );
}

#[test]
fn test_bessel_i_next_to_integer_order() {
    // Issue #3573. Arb at the exact binary64 inputs.
    let eps = f64::EPSILON;
    xsref::assert_cases(
        |(v, x)| xsf::bessel_i(v, x),
        1e-14,
        &[
            ((eps, 2.0), 2.279_585_302_336_067_3),
            ((-eps, 2.0_f64.next_down()), 2.279_585_302_336_067),
            ((1.0_f64.next_up(), 2.0), 1.590_636_854_637_328_8),
            ((-2.0_f64.next_down(), 2.0), 0.688_948_447_698_738_2),
        ],
    );
}

#[test]
fn test_bessel_i_complex_reflection_near_integer() {
    let i_ie = |(v, z): (f64, Complex64)| {
        let (i, ie) = (xsf::bessel_i(v, z), xsf::bessel_ie(v, z));
        [i.re, i.im, ie.re, ie.im]
    };
    // Arb at the exact binary64 orders and arguments.
    let cases = [
        (
            (-151.000_000_000_000_03, c64(1.0, 0.1)),
            [
                1.727_830_506_845_413e294,
                1.334_520_436_229_721_4e294,
                6.356_333_212_972_604e293,
                4.909_426_323_120_593e293,
            ],
        ),
        (
            (-151.000_000_000_1, c64(1.0, 0.1)),
            [
                6.078_507_726_593_574e297,
                4.694_842_897_271_577e297,
                2.236_158_025_615_538_3e297,
                1.727_136_181_435_983e297,
            ],
        ),
        (
            (-151.000_000_000_000_03, c64(0.95, 0.095)),
            [
                3.992_966_841_556_426e297,
                3.084_245_714_642_056e297,
                1.544_244_082_923_419_6e297,
                1.192_804_344_265_828_3e297,
            ],
        ),
        (
            (-151.000_000_000_000_03, c64(0.85, 0.085)),
            [
                7.859_794_215_088_667e304,
                6.071_811_809_421_362e304,
                3.359_393_409_573_118_6e304,
                2.595_183_031_329_306e304,
            ],
        ),
    ];
    xsref::assert_cases(i_ie, 1e-12, &cases);
    // and at the conjugate arguments
    let conj = |(v, z): (f64, Complex64)| {
        let [i_re, i_im, ie_re, ie_im] = i_ie((v, z.conj()));
        [i_re, -i_im, ie_re, -ie_im]
    };
    xsref::assert_cases(conj, 1e-12, &cases);
}

#[test]
fn test_bessel_i_complex_reflection_mixed_overflow() {
    let (v, z) = (-151.5, c64(1.0, 0.093));
    let i = xsf::bessel_i(v, z);
    let ie = xsf::bessel_ie(v, z);
    xsref::assert_close(i.im, f64::INFINITY, 0.0, (v, z));
    xsref::assert_close(
        [i.re, ie.re, ie.im],
        [-4.108_401_784_055_813e307, -1.511_396_552_426_209_1e307, 1.717_602_088_105_484_9e308],
        1e-12,
        (v, z),
    );
}

#[test]
fn test_bessel_i_c64_imaginary_axis() {
    // Arb
    xsref::assert_cases(
        |(v, z)| [xsf::bessel_i(v, z), xsf::bessel_ie(v, z)],
        1e-15,
        &[
            ((1000.0, c64(0.0, -9e4)), [c64(-7.567_629_866_817_295e-4, 0.0); 2]),
            ((1001.0, c64(-0.0, -9e4)), [c64(0.0, 2.558_019_879_257_379e-3); 2]),
            (
                (700.5, c64(0.0, 9e4)),
                [c64(1.298_089_548_935_027_3e-3, 1.298_089_548_935_027_3e-3); 2],
            ),
        ],
    );
    assert_eq!(xsf::bessel_i(1000.0, c64(0.0, -9e4)).im, 0.0);
}

#[test]
fn test_bessel_ie_complex_reflection_real_axis() {
    let (v, z) = (-151.000_000_000_000_03, c64(0.85, 0.0));
    let ie = xsf::bessel_ie(v, z);
    assert_eq!(ie.im, 0.0);
    xsref::assert_close(ie.re, -8.997_915_244_028_918e304, 1e-12, (v, z));
}

#[test]
fn test_bessel_ie_complex_reflection_k_overflow() {
    // Arb: a subnormal value, and a real part just below `f64::MAX`
    xsref::assert_cases(
        |(v, z)| xsf::bessel_ie(v, z),
        1e-12,
        &[
            ((-1071.5, c64(710.5, 0.01)), c64(2.814_911_046_526e-311, 1.627_677_005_455e-312)),
            (
                (-151.5, c64(0.997_050_776_894_704_2, 0.008)),
                c64(-1.797_693_134_862_308_3e308, f64::INFINITY),
            ),
        ],
    );
}

#[test]
fn test_bessel_i_complex_reflection_finite_part() {
    // K_-v(z) overflows, and one part of its product with the phase is much smaller (Arb).
    let inf = f64::INFINITY;
    xsref::assert_cases(
        |(v, z)| xsf::bessel_i(v, z),
        1e-12,
        &[
            ((-1.299, c64(-3.873e-239, 3.42e-239)), c64(inf, 6.081_267_644_488_048e305)),
            ((-6.957, c64(7.144e-45, -1.641e-45)), c64(-2.124_599_198_934_024e304, inf)),
            ((-78.24, c64(0.005_395, -0.002_961)), c64(-8.861_492_684_565_339e306, inf)),
            ((-110.1, c64(-0.1194, 0.033_55)), c64(-2.828_328_178_462_387e304, -inf)),
        ],
    );
}

#[test]
fn test_bessel_i_complex_reflection_both_overflow() {
    // I_-v(z) and K_-v(z) both overflow; the parts of I_v(z) need not (Arb).
    let inf = f64::INFINITY;
    xsref::assert_cases(
        |(v, z)| xsf::bessel_i(v, z),
        1e-12,
        &[
            (
                (-0.125, c64(-714.0, 0.3)),
                c64(1.401_815_601_688_466_8e308, -1.162_846_783_056_726_6e308),
            ),
            ((-0.3, c64(-714.5, 1.0)), c64(-1.088_200_940_421_901_4e308, -inf)),
            ((-2.5, c64(-720.0, 0.0)), c64(0.0, -inf)),
            ((-7.5, c64(-900.0, -2.0)), c64(inf, inf)),
            ((-110.1, c64(-900.0, 3.0)), c64(-inf, inf)),
        ],
    );
}

#[test]
fn test_bessel_i_complex_reflection_overflow_signs() {
    let inf = f64::INFINITY;
    // Arb at exact inputs with both signs of the reflection weight.
    for (v, z, expected) in [
        (-3.5, c64(1e-100, 1e-100), c64(inf, inf)),
        (-4.5, c64(1e-100, 3e-101), c64(inf, -inf)),
        (-4.25, c64(1e-100, 3e-101), c64(inf, -inf)),
        (-2.000_000_000_000_000_4, c64(1e-170, 2e-171), c64(inf, -inf)),
    ] {
        xsref::assert_close(xsf::bessel_i(v, z), expected, 0.0, (v, z));
        xsref::assert_close(xsf::bessel_i(v, z.conj()), expected.conj(), 0.0, (v, z.conj()));
    }
    // I_v(x) is 1.797_693_134_862_326_5e308 at the first input, just above `f64::MAX`.
    for (v, x) in [(-90.5, 0.025_431_109_100_191_637), (-2_100_000.25, 10.0)] {
        xsref::assert_close(xsf::bessel_i(v, c64(x, 0.0)), c64(inf, 0.0), 0.0, (v, x));
    }
    // The near-axis imaginary component is finite.
    let z = c64(1e-100, DENORM_MIN);
    assert!(!xsf::bessel_i(-3.5, z).im.is_infinite());
}

#[test]
fn test_bessel_miller_normalization() {
    // 2 < |z| < 21.8, where AMOS uses the Miller algorithm; Arb references
    xsref::assert_cases(
        |(v, z)| xsf::bessel_j(v, z),
        1e-15,
        &[((-0.3, c64(14.0, 3.0)), c64(0.732_258_715_423_858, -1.985_838_727_686_285_7))],
    );
    xsref::assert_cases(
        |(v, z)| xsf::bessel_i(v, z),
        1e-15,
        &[((0.3, c64(18.2, 0.5)), c64(6_659_440.736_169_231, 3_519_109.449_188_194_2))],
    );
}

#[test]
fn test_bessel_i_small_x_k_overflow() {
    // mpmath: besseli(46.408, 9.696e-6) = 8.8291863067264228e-306,
    // besseli(-40.00000109418565, 4.4076818963921526e-7) = 4.1828779773220576e306, and
    // besseli(-48.000001, 9.813429518583089e-6) = 1.7976931348622338e308
    xsref::assert_cases(
        |(v, x)| xsf::bessel_i(v, x),
        1e-14,
        &[
            ((46.408, 9.696e-6), 8.829_186_306_726_423e-306),
            ((-40.000_001_094_185_65, 4.407_681_896_392_152_6e-7), 4.182_877_977_322_057_6e306),
            ((-48.000_001, 9.813_429_518_583_089e-6), 1.797_693_134_862_233_8e308),
        ],
    );

    // mpmath: besseli(-3.000053769783958, 0.5818348207903663) = 1.8e-19 (cancellation, not overflow)
    let i = xsf::bessel_i(-3.000_053_769_783_958, 0.581_834_820_790_366_3);
    assert!(i.abs() < 3e-19, "{i}");
}

#[test]
fn test_bessel_i_large_v_vanishing_term() {
    // Arb: I_v(x) where u_1(t) = 0 (x = |v| sqrt(2/3)) or u_2(t) = 0 (x = 1.921 |v| or
    // x = 0.1157 |v|, where K_v dominates I_{-v}) in the uniform asymptotic expansion
    xsref::assert_cases(
        |(v, x)| xsf::bessel_i(v, x),
        1e-15,
        &[
            ((100.0, 81.649_658_092_772_6), 6_392_289_838.263_86),
            ((-100.5, 82.057_906_383_236_47), 7_258_961_449.952_213),
            ((1000.0, 816.496_580_927_726_1), 4.441_674_522_431_231e110),
            ((100.0, 192.102_108_828_307_14), 6.238_986_295_989_078e70),
            ((-70.5, 8.155_385_051_326_476), 3.311_216_933_797_801_6e55),
        ],
    );
}

#[test]
fn test_bessel_i_moderate_v() {
    // Arb
    xsref::assert_cases(
        |(v, x)| xsf::bessel_i(v, x),
        1e-15,
        &[
            ((2.6, 2.5), 0.728_096_941_242_561_9),
            ((12.4, 2.5), 1.349_664_240_154_576_7e-8),
            ((40.0, 7.0), 9.558_243_824_885_556e-27),
            ((50.0, 2.5), 2.375_349_132_957_245_4e-60),
        ],
    );
}

#[test]
fn test_bessel_i_deep_underflow() {
    // DLMF 10.41.1
    for (v, x) in [(23.0, 1e-300), (170.0, 0.001), (1e300, 0.5)] {
        assert_eq!(xsf::bessel_i(v, x), 0.0, "{v}, {x}");
        assert_eq!(xsf::bessel_ie(v, x), 0.0, "{v}, {x}");
    }
}

#[test]
fn test_bessel_i_large_v_cancellation() {
    // Arb: the terms of v eta in the uniform asymptotic expansion are large and cancel
    xsref::assert_cases(
        |(v, x)| xsf::bessel_i(v, x),
        1e-15,
        &[((2277.875, 1606.5), 2.522_847_039_973_749_8e72)],
    );
}

#[test]
fn test_bessel_i_huge_v_laplace_limit() {
    // x / v near the Laplace limit, where eta = 0, but v eta still over- or underflows
    assert_eq!(xsf::bessel_i(1e100, 6.627_434_193_491_815e99), 0.0);
    assert_eq!(xsf::bessel_i(1e154, 6.627_434_193_491_816e153), f64::INFINITY);
    assert_eq!(xsf::bessel_i(1e155, 6.627_434_193_491_815e154), 0.0);
    // 2 pi v overflows
    assert_eq!(xsf::bessel_i(1e308, 6.627_434_193_491_816e307), f64::INFINITY);
}

#[test]
fn test_bessel_i_large_v_near_overflow() {
    // mpmath: besseli(v, x), where e^(v eta) or e^(-v eta) of the uniform expansion overflows
    xsref::assert_cases(
        |(v, x)| xsf::bessel_i(v, x),
        1e-15,
        &[
            ((151.25, 725.75), 3.426_801_707_970_078_3e306),
            ((-110.325, 0.128), 9.211_668_616_148_808e307),
            ((60.0, 716.0), 1.087_560_322_184_507_3e308),
            ((-60.5, 716.0), 1.042_772_683_333_504_7e308),
            ((4000.0, 3_066.106_224), 1.797_692_243_068_206_4e308),
            ((2081.0, -1_810.018_939_996_028_6), -8.596_940_648_747_34e306),
            ((-1_770.246_227_066_590_8, 1_611.000_032_729_132), 2.391_964_268_782_783e307),
        ],
    );
    // mpmath: 1.1e310
    xsref::assert_close(xsf::bessel_i(100.0, 725.0), f64::INFINITY, 0.0, (100.0, 725.0));
}

#[test]
fn test_bessel_i_huge_x() {
    // I_v(x) ~ e^x / sqrt(2 pi x) overflows, also where 2 pi x or (x / v)^2 does
    let inf = f64::INFINITY;
    let x = 2f64.powi(1023);
    for v in [-49.5, -1e-30, 0.0, 0.5, 3.0, 50.0] {
        xsref::assert_close(xsf::bessel_i(v, x), inf, 0.0, (v, x));
    }
    for (v, x) in [(100.0, 1e200), (-100.5, 1e200), (1e5, 1e300)] {
        xsref::assert_close(xsf::bessel_i(v, x), inf, 0.0, (v, x));
    }
    // odd orders
    xsref::assert_close(xsf::bessel_i(3.0, -x), -inf, 0.0, (3.0, -x));
    xsref::assert_close(xsf::bessel_i(51.0, -1e200), -inf, 0.0, (51.0, -1e200));
}

#[test]
fn test_bessel_amos_underflow() {
    // mpmath: besselj(7.3156, 1.19e-41) = 2.6872935555094642e-306,
    // besselj(-43, 4.4e-6) = -8.770585860904835e-297,
    // besselj(5, -2.9e-60) = -5.341445052083332e-302,
    // besseli(46.408, 9.696e-6) exp(-9.696e-6) = 8.829100699351018e-306, and
    // besseli(155.25, 1.25) exp(-1.25) = 3.4698644197170413e-307
    xsref::assert_cases(
        |(v, x)| [xsf::bessel_j(v, x), xsf::bessel_je(v, x)],
        1e-12,
        &[((7.3156, 1.19e-41), [2.687_293_555_509_464_2e-306; 2])],
    );
    xsref::assert_cases(
        |(v, x)| xsf::bessel_j(v, x),
        1e-12,
        &[
            ((-43.0, 4.4e-6), -8.770_585_860_904_835e-297),
            ((5.0, -2.9e-60), -5.341_445_052_083_332e-302),
        ],
    );
    xsref::assert_cases(
        |(v, x)| xsf::bessel_ie(v, x),
        1e-12,
        &[
            ((46.408, 9.696e-6), 8.829_100_699_351_018e-306),
            ((155.25, 1.25), 3.469_864_419_717_041_3e-307),
        ],
    );

    // an AMOS 0 from cancellation (not underflow), where cephes is NaN
    assert!(xsf::bessel_j(-782.299_556_217_053_6, 794.671_828_363_666_9).is_finite());
    assert!(xsf::bessel_je(-1_744.559_130_346_428, 1_754.183_596_660_477_4).is_finite());

    // Complex values whose modulus is above the AMOS underflow limit while one component is small
    // (Arb at the exact binary64 inputs; covers uni1, uni2, seri, bknu, unk1, unk2, and uoik).
    let (bi_re, bi_im) = (-2.745_508_332_952_739_6e-303, -9.863_034_297_188_041e-306);
    let bj_358 = c64(1.699_038_079_037_379_6e-304, 1.593_950_282_797_200_8e-306);
    xsref::assert_cases(
        |(v, z)| xsf::bessel_i(v, z),
        5e-13,
        &[
            ((2006.0, c64(900.0, 450.0)), c64(bi_re, bi_im)),
            ((2006.0, c64(900.0, -450.0)), c64(bi_re, -bi_im)),
            (
                (358.5, c64(0.001, 38.0)),
                c64(-1.212_672_277_719_897_6e-304, -1.190_130_416_643_095_2e-304),
            ),
            (
                (200.0, c64(3.83, 2.38)),
                c64(-1.566_671_172_175_482_2e-305, -5.043_864_705_692_873e-305),
            ),
        ],
    );
    xsref::assert_cases(
        |(v, z)| xsf::bessel_j(v, z),
        5e-13,
        &[((2006.0, c64(450.0, 900.0)), c64(-bi_re, bi_im)), ((358.5, c64(38.0, 0.001)), bj_358)],
    );
    xsref::assert_close(
        xsf::bessel_y(-358.5, c64(38.0, 0.001)),
        bj_358,
        5e-13,
        (-358.5, c64(38.0, 0.001)),
    );
    xsref::assert_cases(
        |(v, z)| [xsf::hankel_1(v, z), xsf::hankel_2(v, z.conj()).conj()],
        5e-13,
        &[
            (
                (5.5, c64(1.55, 695.4)),
                [c64(-2.185_984_727_875_592_6e-304, -2.101_788_400_040_154_5e-304); 2],
            ),
            (
                (120.0, c64(100.6, 705.3)),
                [c64(3.164_458_763_205_980_5e-304, -4.923_011_588_057_677e-306); 2],
            ),
            (
                (120.0, c64(1291.0, 698.0)),
                [c64(1.567_893_064_238_278_5e-304, -8.647_718_583_175_921e-306); 2],
            ),
        ],
    );
}

#[test]
fn test_bessel_scaled_overflow() {
    // the signs of mpmath's besselj, bessely, and besseli, e.g. besselj(-11.25, 1e-100) = -3.6e1134
    let x = 1e-100;
    let z = c64(x, 0.0);
    let inf = f64::INFINITY;
    assert_eq!(xsf::bessel_ye(10.0, x), -inf);
    assert_eq!(xsf::bessel_ye(10.0, z), c64(-inf, 0.0));
    // Arb: besselj(-1000.25, 300) = 9.2e397
    assert_eq!(xsf::bessel_j(-1000.25, c64(300.0, 0.0)), c64(inf, 0.0));
    for (v, s) in [(-10.25, 1.0), (-11.25, -1.0)] {
        assert_eq!(xsf::bessel_j(v, z), c64(s * inf, 0.0));
        assert_eq!(xsf::bessel_je(v, x), s * inf);
        assert_eq!(xsf::bessel_ye(v, x), -s * inf);
        assert_eq!(xsf::bessel_ie(v, x), s * inf);
        assert_eq!(xsf::bessel_je(v, z), c64(s * inf, 0.0));
        assert_eq!(xsf::bessel_ye(v, z), c64(-s * inf, 0.0));
        assert_eq!(xsf::bessel_ie(v, z), c64(s * inf, 0.0));
    }
}

#[test]
fn test_bessel_jy_negative_order_overflow() {
    // mpmath: bessely(10.25, 1e-100) = -2.5e1033, besselj(-10.25, 1e-100) = 1.8e1033,
    // bessely(-200.5, 1) = 3.9e-437, besselj(-1611.5, 200) = -3.9e1246, and
    // besselj(-10.001, 1e-30) = 3.993385638016181e305
    let inf = f64::INFINITY;
    xsref::assert_close(xsf::bessel_ye(10.25, 1e-100), -inf, 0.0, (10.25, 1e-100));
    xsref::assert_close(xsf::bessel_je(-10.25, 1e-100), inf, 0.0, (-10.25, 1e-100));
    assert_eq!(xsf::bessel_y(-200.5, 1.0), 0.0);
    xsref::assert_close(xsf::bessel_j(-1611.5, 200.0), -inf, 0.0, (-1611.5, 200.0));
    xsref::assert_cases(
        |(v, x)| xsf::bessel_j(v, x),
        1e-13,
        &[((-10.001, 1e-30), 3.993_385_638_016_181e305)],
    );
}

// Both parts of Arb next to the real axis, where the small one is `y f'(x)`: at a complex step, in
// Miller's algorithm and the expansion for large arguments (I), and next to the cut

#[test]
fn test_bessel_j_next_to_real_axis() {
    let cases = [
        ((1.0, c64(2.0, 1e-20)), [0.576_724_807_756_873_4, -6.447_162_473_720_102e-22]),
        ((0.3, c64(5.0, -1e-200)), [-0.296_829_110_125_760_74, -2.271_664_848_462_000_5e-201]),
        ((3.0, c64(-4.0, 1e-5)), [-0.430_171_473_885_550_66, 4.149_954_044_680_476e-7]),
        ((2.5, c64(-3.0, 1e-20)), [1.337_931_882_456_617_6e-21, 0.412_710_032_209_715_97]),
    ];
    xsref::assert_cases(|(v, z)| re_im(xsf::bessel_j(v, z)), 1e-14, &cases);
    let unscaled = |v, z: Complex64| xsf::bessel_je(v, z) * z.im.abs().exp();
    xsref::assert_cases(|(v, z)| re_im(unscaled(v, z)), 1e-14, &cases);
}

#[test]
fn test_bessel_y_next_to_real_axis() {
    let cases = [
        ((1.0, c64(2.0, 1e-20)), [-0.107_032_431_540_937_54, 5.638_918_884_202_139e-21]),
        ((0.3, c64(5.0, -1e-200)), [-0.197_056_879_116_144_95, 2.781_372_618_573_707e-201]),
        ((3.0, c64(-0.1, 1e-20)), [5_099.332_378_612_904, -4.164_063_150_798_401e-5]),
        ((2.5, c64(-3.0, -1e-20)), [-3.945_420_324_490_001_4e-21, -0.369_040_730_073_797_9]),
    ];
    xsref::assert_cases(|(v, z)| re_im(xsf::bessel_y(v, z)), 1e-14, &cases);
    xsref::assert_cases(|(v, z)| re_im(xsf::bessel_ye(v, z)), 1e-14, &cases);
}

#[test]
fn test_bessel_i_next_to_real_axis() {
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_i(v, z)),
        1e-14,
        &[
            ((1.5, c64(5.0, 1e-100)), [21.184_442_264_794_14, 2.012_221_481_812_082_6e-99]),
            ((0.3, c64(30.0, 1e-20)), [780_480_421_399.833_5, 7.674_005_982_044_534e-9]),
            ((2.5, c64(-3.0, 1e-20)), [1.836_700_584_490_665e-20, 1.515_339_446_681_965_2]),
            (
                (1.0_f64.next_down(), c64(-3.0, 1e-20)),
                [-3.953_370_217_402_609_7, 1.378_919_174_249_543_9e-15],
            ),
        ],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_ie(v, z)),
        1e-14,
        &[
            ((1.0, c64(-30.0, 1e-40)), [-0.071_916_330_598_647_55, 7.074_873_546_228_237e-42]),
            ((2.5, c64(-3.0, 1e-20)), [9.144_393_757_133_24e-22, 0.075_444_308_632_476_11]),
        ],
    );
}

#[test]
fn test_bessel_k_next_to_real_axis() {
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_k(v, z)),
        1e-14,
        &[
            ((2.5, c64(-3.0, 1e-20)), [-5.652_079_889_592_501e-20, -4.844_639_905_365_001_6]),
            ((1.0, c64(-30.0, -1e-40)), [-2.167_732_001_891_573e-14, 2_414_414_607_579.012]),
        ],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_ke(v, z)),
        1e-14,
        &[
            ((2.5, c64(-3.0, 1e-20)), [-4.020_006_969_768_153_5e-22, -0.241_200_418_186_089_23]),
            ((1.0, c64(-30.0, -1e-40)), [-2.028_481_877_119_025_3e-27, 0.225_931_815_881_846_02]),
        ],
    );
    // `exp(-800)` underflows, but both parts are normal.
    let expected = [4.142_506_762_983_972e-172, -7.277_758_776_350_008e-167];
    let z = c64(-400.0, 2e-6);
    xsref::assert_cases(
        |v| re_im(xsf::bessel_ke(v, z)),
        1e-12,
        &[(-620.5, expected), (620.5, expected)],
    );
    // The small part of `exp(-500) I_v` underflows.
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_k(v, z)),
        1e-12,
        &[((620.5, c64(-500.0, 1e-200)), [-1.394_085_214_712_54e-136, -8.749_288_991_474_324e63])],
    );
    // `I_v'(x) - I_v(x)` is almost 0 at `x = v^2`.
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_ke(v, z)),
        1e-11,
        &[((14.0, c64(-196.0, 1e-20)), [-3.550_150_702_389_215_5e-27, -0.054_274_886_535_800_47])],
    );
}

#[test]
fn test_hankel_next_to_real_axis() {
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_1(v, z)),
        1e-14,
        &[
            ((3.0, c64(0.1, 1e-20)), [2.082_031_575_322_774e-5, -5_099.332_378_612_904]),
            ((2.5, c64(-0.1, 1e-20)), [-758.204_471_528_374_3, 0.000_168_088_719_003_152]),
            ((-2.3, c64(-0.1, 1e-20)), [-0.000_378_974_950_181_373_5, -365.611_854_288_351_4]),
        ],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_2(v, z)),
        1e-14,
        &[
            ((3.0, c64(0.1, 1e-20)), [2.082_031_575_628_478_7e-5, 5_099.332_378_612_904]),
            ((-2.3, c64(-0.1, -1e-20)), [-0.000_378_974_950_181_373_5, 365.611_854_288_351_4]),
        ],
    );
    // J and Y cancel in the small part.
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_1(v, z)),
        1e-11,
        &[((-0.94, c64(0.497, 1e-20)), [0.000_109_329_467_120_580_51, 1.431_070_274_387_659_5])],
    );
}

#[test]
fn test_bessel_next_to_imaginary_axis() {
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_j(v, z)),
        1e-14,
        &[
            ((1.0, c64(-8.7e-16, 0.51)), [-4.782_010_211_709_714e-16, 0.263_381_026_288_627_53]),
            ((1.0, c64(0.0, 2.0)), [0.0, 1.590_636_854_637_329]),
            // e^-576 I_1000(576) underflows
            ((-1000.0, c64(1e-6, 576.0)), [2.681_980_633_425_738e-74, -5.372_815_104_519_896e-80]),
        ],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_je(v, z)),
        1e-14,
        &[((3.0, c64(1e-12, 20.0)), [-7.033_464_702_899_877e-14, -0.071_300_284_249_989_23])],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_y(v, z)),
        1e-14,
        &[
            ((1.0, c64(-1e-14, 9.0)), [-1_030.914_722_516_956_5, 3.414_637_536_754_019e-5]),
            ((3.0, c64(2e-16, -20.0)), [34_592_416.340_919_62, 7.279_901_908_793_994e-9]),
        ],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_ye(v, z)),
        1e-14,
        &[((-1.0, c64(-1e-17, 18.0)), [0.092_036_796_872_020_57, -4.361_947_625_869_667_6e-17])],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_i(v, z)),
        1e-14,
        &[
            ((1.0, c64(1e-16, 3.0)), [-3.730_716_077_439_122_6e-17, 0.339_058_958_525_936_5]),
            ((-4.0, c64(1e-10, -8.0)), [-0.105_357_434_875_388_94, -2.384_534_896_282_578e-11]),
        ],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_ie(v, z)),
        1e-14,
        &[
            ((0.0, c64(-1e-16, 3.0)), [-0.260_051_954_901_933_4, -3.390_589_585_259_364e-17]),
            ((0.0, c64(1e-5, 3.0)), [-0.260_049_354_414_040_37, 3.390_555_679_562_546_5e-6]),
        ],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_k(v, z)),
        1e-14,
        &[
            ((4.0, c64(2e-14, 0.65)), [278.625_122_629_975_6, -0.000_714_909_999_521_941_1]),
            ((10.0, c64(3e-17, -2.8)), [-7_823.066_394_536_194, -1.046_329_603_958_828_8e-5]),
        ],
    );
}

#[test]
fn test_hankel_next_to_imaginary_axis() {
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_1(v, z)),
        1e-14,
        &[
            ((3.0, c64(-1e-15, 0.4)), [78.016_076_887_995_38, -5.927_831_240_271_006e-13]),
            ((3.0, c64(1e-18, -19.0)), [-1.308_647_706_933_001_4e-9, 25_799_503.897_436_906]),
        ],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_2(v, z)),
        1e-14,
        &[
            ((3.0, c64(2e-17, 19.0)), [-1.792_174_936_840_588e-9, -25_799_503.897_436_906]),
            ((3.0, c64(1e-15, -0.4)), [78.016_076_887_995_38, -5.927_831_240_271_006e-13]),
        ],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_1e(v, z)),
        1e-14,
        &[
            ((1.0, c64(-7.7e-13, 0.99)), [-1.048_961_935_513_411_2, 5.715_975_919_341_303e-13]),
            ((3.0, c64(-1e-18, -20.0)), [-9.399_980_589_503_404e-19, 0.142_600_568_499_978_46]),
        ],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_2e(v, z)),
        1e-14,
        &[((1.0, c64(1e-14, 7.0)), [2.636_629_660_493_147e-7, 0.284_578_469_419_197_34])],
    );
    assert!(xsf::hankel_1(2.0, c64(-0.0, 1.0)).re.is_sign_positive());
}

#[test]
fn test_bessel_prime_next_to_imaginary_axis() {
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_j_prime(v, z, 1)),
        1e-14,
        &[((2.0, c64(1e-14, 3.0)), [2.424_230_662_415_715_6e-14, 2.456_561_923_449_309])],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_i_prime(v, z, 1)),
        1e-14,
        &[
            ((2.0, c64(1e-16, 3.0)), [-2.750_500_730_372_758_4e-17, 0.014_998_118_135_342_407]),
            // next to the edges, where the orders v - 1 and v + 1 would differ
            ((1.0, c64(6.1e-5, 1.0)), [0.325_147_101_240_588_9, 1.983_397_315_976_882e-5]),
            ((77.0, c64(6.14e-5, 79.0)), [0.015_179_254_326_553_093, 4.573_305_145_252_567e-7]),
        ],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_k_prime(v, z, 1)),
        1e-14,
        &[((10.0, c64(3e-17, -2.8)), [3.601_689_418_210_343e-5, 26_687.205_926_901_603])],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_1_prime(v, z, 1)),
        1e-14,
        &[((2.0, c64(1e-15, 0.5)), [-20.280_907_703_654_48, -1.222_739_496_806_241e-13])],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_2_prime(v, z, 1)),
        1e-14,
        &[((-2.0, c64(2e-17, 19.0)), [1.730_911_222_515_323_7e-9, 28_907_125.734_555_45])],
    );
}

#[test]
fn test_bessel_j_i_tiny_z_small_part() {
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_j(v, z)),
        1e-15,
        &[((0.0, c64(3e-10, -2e-10)), [1.0, 3.0e-20]), ((0.0, c64(3e-11, -1e-9)), [1.0, 1.5e-20])],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_i(v, z)),
        1e-15,
        &[((0.0, c64(-3e-10, 2e-10)), [1.0, -3.0e-20])],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_j_prime(v, z, 1)),
        1e-15,
        &[((1.0, c64(3e-10, -2e-10)), [0.5, 2.25e-20])],
    );
}

#[test]
fn test_hankel_scaled_small_part() {
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_1e(v, z)),
        1e-14,
        &[
            ((0.5, c64(2.0, 1e-12)), [-1.410_473_958_869_390_7e-13, -0.564_189_583_547_756_3]),
            ((-0.5, c64(-3.0, 1e-12)), [7.677_647_766_029_677e-14, -0.460_658_865_961_780_63]),
            ((1.0, c64(1e-9, 1e-20)), [-0.642_985_969_591_257_2, -636_619_772.367_581_4]),
            ((2.5, c64(-1e-9, 0.0)), [-7.569_397_566_060_478e22, -75_693_975_660_604.8]),
        ],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_2e(v, z)),
        1e-14,
        &[
            ((0.5, c64(2.0, 1e-12)), [1.410_473_958_869_390_7e-13, 0.564_189_583_547_756_3]),
            ((1.3, c64(1e-9, 0.0)), [-352.540_810_653_541_6, 352_540_810_653.542_3]),
        ],
    );
}

#[test]
fn test_bessel_i_c64_below_amos_underflow() {
    // Arb, in the power series and both sectors of the uniform expansion.
    xsref::assert_cases(
        |(v, z)| xsf::bessel_i(v, z),
        5e-13,
        &[
            (
                (296.0, c64(20.0, 5.0)),
                c64(-2.553_721_470_913_290_4e-305, -1.156_465_008_444_385_5e-305),
            ),
            (
                (548.0, c64(106.0, -36.0)),
                c64(1.347_596_996_319_734e-305, -1.024_711_871_787_051_5e-305),
            ),
            (
                (521.0, c64(1.0, 100.0)),
                c64(-1.221_363_707_832_732e-308, 5.174_766_037_386_014e-309),
            ),
            ((175.0, c64(0.0, 2.25)), c64(0.0, -7.900_023_420_279_07e-310)),
        ],
    );
    assert_eq!(xsf::bessel_i(175.0, c64(0.0, 2.25)).re, 0.0);
    // Arb at a zero of J_v(y), within 4 eps absolute
    xsref::assert_close_atol(
        xsf::bessel_i(1.552, c64(0.0, 29.890_714_607_840_19)),
        c64(-1.698_148_198_905_535_8e-16, 1.441_153_791_743_051_6e-16),
        0.0,
        4.0 * f64::EPSILON,
        (1.552, 29.890_714_607_840_19),
    );
}

#[test]
fn test_bessel_ie_c64_below_amos_underflow() {
    // Arb
    xsref::assert_cases(
        |(v, z)| xsf::bessel_ie(v, z),
        5e-13,
        &[(
            (290.0, c64(20.0, 5.0)),
            c64(-1.565_642_992_410_321_6e-305, 2.674_516_724_316_621e-305),
        )],
    );
}

#[test]
fn test_bessel_je_c64_below_amos_underflow() {
    // Arb
    xsref::assert_cases(
        |(v, z)| xsf::bessel_je(v, z),
        5e-13,
        &[
            (
                (290.0, c64(-5.0, 20.0)),
                c64(1.565_642_992_410_321_6e-305, -2.674_516_724_316_621e-305),
            ),
            (
                (520.0, c64(100.0, 1.0)),
                c64(1.917_785_573_230_342_6e-308, -4.657_972_800_510_526e-308),
            ),
        ],
    );
}

#[test]
fn test_bessel_j_c64_below_amos_underflow() {
    // Arb, where AMOS underflows to 0 below about 4e-305
    xsref::assert_cases(
        |(v, z)| xsf::bessel_j(v, z),
        1e-12,
        &[
            (
                (63.886_764_526_367_19, c64(0.000_550_286_553_334_444_8, 0.0)),
                c64(4.328_973e-317, 0.0),
            ),
            (
                (84.0, c64(0.011_950_606_943_212_828, -0.008_524_519_721_266_655)),
                c64(-3.286_018_720_031_373e-307, -1.537_688_140_498_833_6e-306),
            ),
            ((10.5, c64(-1e-29, -0.0)), c64(0.0, 1.835_097_48e-315)),
            ((171.0, c64(-2.0, 0.0)), c64(-8.011_187_278_898_1e-310, 0.0)),
            (
                (548.0, c64(-36.0, 106.0)),
                c64(1.347_596_996_319_734e-305, 1.024_711_871_787_051_5e-305),
            ),
            ((554.0, c64(-36.0, 106.0)), c64(1.489_743_819_13e-311, -9.417_791_605_644e-312)),
        ],
    );
    // exactly 0 on the real axis, also past the overflow of `Gamma(v + 1)`
    assert_eq!(xsf::bessel_j(171.0, c64(-2.0, 0.0)).im, 0.0);
}

#[test]
fn test_bessel_j_power_series_overflow_sign() {
    // unlike in xsf, the sign is kept if the power series of cephes `jv` overflows
    let inf = f64::INFINITY;
    for (v, x, expected) in [
        (-123.573_889_191_806_12, 0.028_605_192_190_944_706, -inf),
        (-124.683_117_666_899_78, 0.032_989_216_721_374_115, inf),
        (-111.294_155_042_714_54, 0.060_942_186_932_616_55, -inf),
    ] {
        assert_eq!(xsf::bessel_j(v, x), expected);
    }
}

#[test]
fn test_bessel_ie_negative_order_large_imag() {
    // mpmath (dps = 50): besseli(-7.25, 1e9j), besseli(-0.5, 1e9j), and besseli(-7.25, 1e8j)
    xsref::assert_cases(
        |(v, z)| xsf::bessel_ie(v, z),
        1e-12,
        &[
            ((-7.25, c64(0.0, 1e9)), c64(1.773_234_206_304_038_3e-6, 4.280_966_070_123_1e-6)),
            ((-0.5, c64(0.0, 1e9)), c64(1.494_894_726_886_609e-5, -1.494_894_726_886_609e-5)),
            ((-7.25, c64(0.0, 1e8)), c64(3.052_711_541_179_276e-5, 7.369_897_604_727_882e-5)),
        ],
    );
}

#[test]
fn test_scaled_bessel_retry_from_unscaled() {
    let v = 612.644_056_708_250_6;
    let z = c64(24.827_927_967_836_224, -184.775_114_068_472_28);
    // Arb, with the Hankel phase and magnitude scaled before rounding.
    let y = c64(1.748_036_759_138_502_4e147, 6.090_825_784_957_291e146);
    let h1 = c64(-1.105_617_844_823_717_1e147, 1.484_662_682_205_558_9e147);
    let h2 = c64(1.757_334_517_403_096e306, -5.765_750_391_151_182e307);
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_ye(v, z)),
        2e-12,
        &[((v, z), re_im(y)), ((v, z.conj()), re_im(y.conj()))],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_1e(v, z)),
        2e-12,
        &[((v, z), re_im(h1)), ((v, z.conj()), re_im(h2.conj()))],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_2e(v, z)),
        2e-12,
        &[((v, z), re_im(h2)), ((v, z.conj()), re_im(h1.conj()))],
    );
}

#[test]
fn test_scaled_bessel_with_overflowing_unscaled_value() {
    let v = 750.25;
    let z = c64(24.827_927_967_836_224, -184.775_114_068_472_28);
    // Arb, scaled before rounding.
    let y = c64(-7.847_517_493_957_175e266, -8.731_035_145_116_869e266);
    let h1 = c64(1.068_371_882_711_163_2e267, -4.865_455_533_292_881e266);
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_ye(v, z)),
        2e-12,
        &[((v, z), re_im(y)), ((v, z.conj()), re_im(y.conj()))],
    );
    xsref::assert_cases(|(v, z)| re_im(xsf::hankel_1e(v, z)), 2e-12, &[((v, z), re_im(h1))]);
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_2e(v, z)),
        2e-12,
        &[((v, z.conj()), re_im(h1.conj()))],
    );
}

#[test]
fn test_scaled_bessel_negative_order_with_overflowing_unscaled_value() {
    let z = c64(24.827_927_967_836_224, -184.775_114_068_472_28);
    let z_half = c64(25.0, z.im);
    // Arb, scaled before rounding.
    let y = c64(-5.549_032_835_457_18e266, -6.173_774_157_890_21e266);
    let h1 = c64(1.099_492_663_209_403e267, 4.114_133_429_788_017e266);
    let h1_half = c64(1.471_675_240_340_433e267, 1.060_288_766_333_677_5e267);
    let h1_half_unbalanced = c64(1.329_635_513_092_406e266, 1.979_841_787_818_416_7e267);
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_ye(v, z)),
        2e-12,
        &[((-750.25, z), re_im(y)), ((-750.25, z.conj()), re_im(y.conj()))],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_1e(v, z)),
        2e-12,
        &[
            ((-750.25, z), re_im(h1)),
            ((-750.5, z_half), re_im(h1_half)),
            ((-750.5, z), re_im(h1_half_unbalanced)),
        ],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_2e(v, z)),
        2e-12,
        &[
            ((-750.25, z.conj()), re_im(h1.conj())),
            ((-750.5, z_half.conj()), re_im(h1_half.conj())),
            ((-750.5, z.conj()), re_im(h1_half_unbalanced.conj())),
        ],
    );
    assert_eq!(xsf::bessel_ye(-750.5, z), c64(0.0, 0.0));
}

#[test]
fn test_scaled_bessel_near_large_order_overflow() {
    // Arb, with the exponential scale applied before rounding either part.
    let z = c64(27.3, -184.8);
    let h = c64(2.410_034_295_804_514_5e266, 2.319_707_555_712_394_8e265);
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_ye(v, z)),
        1e-13,
        &[((-750.2, z), [1.954_746_834_373_763_2e266, 1.254_718_910_375_089_4e265])],
    );
    xsref::assert_cases(|(v, z)| re_im(xsf::hankel_1e(v, z)), 1e-13, &[((-750.2, z), re_im(h))]);
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_2e(v, z)),
        1e-13,
        &[
            ((-750.2, z.conj()), re_im(h.conj())),
            ((613.0, c64(25.0, -184.8)), [1.394_387_453_988_466e307, -9.855_605_079_632_953e307]),
        ],
    );
}

#[test]
fn test_scaled_bessel_y_subnormal() {
    // Arb, rounded after scaling both components.
    let y = xsf::bessel_ye(1202.0, c64(2.0, -775.9));
    assert_eq!(y, c64(-11.0 * DENORM_MIN, 6.0 * DENORM_MIN));
}

#[test]
fn test_scaled_hankel_recovers_both_overflow_signs() {
    let z = c64(24.827_927_967_836_224, -184.775_114_068_472_28);
    // Arb, with the Hankel phase and magnitude scaled before rounding.
    for (order, real) in [(750.25, f64::NEG_INFINITY), (-750.25, f64::INFINITY)] {
        assert_eq!(xsf::hankel_2e(order, z), c64(real, f64::INFINITY));
        assert_eq!(xsf::hankel_1e(order, z.conj()), c64(real, f64::NEG_INFINITY));
    }
}

#[test]
fn test_scaled_hankel_large_order_overflow() {
    let inf = f64::INFINITY;
    let z = c64(1.0, -1.0);
    // Arb, scaled before rounding.
    for (v, z, h2e) in [(1000.0, c64(400.0, -185.0), c64(inf, -inf)), (5000.0, z, c64(-inf, inf))] {
        xsref::assert_close(xsf::hankel_2e(v, z), h2e, 0.0, (v, z));
        xsref::assert_close(xsf::hankel_1e(v, z.conj()), h2e.conj(), 0.0, (v, z.conj()));
    }
    xsref::assert_close(xsf::hankel_1e(5000.0, z), c64(-inf, -inf), 0.0, (5000.0, z));
    xsref::assert_close(xsf::hankel_2e(5000.0, z.conj()), c64(-inf, inf), 0.0, (5000.0, z.conj()));

    // Arb, near the overflow threshold
    let cases = [
        ((-500.125, c64(89.02, -0.07)), [-inf, 1.782_138_572_191_881_5e308]),
        ((-500.125, c64(-89.02, 0.07)), [inf, 3.631_786_701_141_869_6e307]),
        (
            (-499.125, c64(89.02, -0.07)),
            [2.789_647_511_887_102_8e307, -1.604_341_318_669_555_7e307],
        ),
        ((500.0, c64(89.02, -0.07)), [-inf, 3.394_488_430_250_250_5e307]),
        // Arb: -3.12e308 + 1.79769313486246e308i, just past the overflow threshold
        ((-500.125, c64(89.018_803_020_545_08, -0.07)), [-inf, inf]),
    ];
    let parts = |h: Complex64| [h.re, h.im];
    xsref::assert_cases(|(v, z)| parts(xsf::hankel_2e(v, z)), 1e-12, &cases);
    xsref::assert_cases(|(v, z)| parts(xsf::hankel_1e(v, z.conj()).conj()), 1e-12, &cases);
    // Arb: 5.38e297 + 7.46e309i
    xsref::assert_cases(
        |(v, z)| parts(xsf::hankel_1e(v, z)),
        1e-12,
        &[((189.0, c64(PI, 1.2e-14)), [5.381_793_731_516_882e297, inf])],
    );
    // Arb: 0 - 1.03e309i
    assert_eq!(xsf::hankel_1e(244.0, c64(0.0, 10.0)), c64(0.0, -inf));
    // Arb: inf + 1.27e154i, with a finite part below the cutoff
    xsref::assert_nan(|(v, z)| xsf::hankel_2e(v, z), &[(2.0, c64(5e-155, 5e-155))]);
}

#[test]
fn test_scaled_hankel_large_order_underflow() {
    // Arb, scaled before rounding
    let cases = [
        ((1100.0, c64(1.0, 750.0)), c64(6.412_441_387_2e-312, -6.279_506_926_073e-312)),
        ((1500.0, c64(825.0, 825.0)), c64(3.547_006e-318, 1.913_374_4e-317)),
        ((-1500.25, c64(825.0, 825.0)), c64(1.024_928e-317, 1.129_153_4e-317)),
        ((1900.0, c64(1303.0, 752.0)), c64(0.0, 0.0)),
        ((2000.0, c64(1414.0, 1414.0)), c64(0.0, 0.0)),
        ((2200.0, c64(1695.0, 790.3)), c64(5.706_458_788_19e-312, 1.289_377_647_478e-311)),
    ];
    xsref::assert_cases(|(v, z)| xsf::hankel_2e(v, z), 1e-14, &cases);
    xsref::assert_cases(
        |(v, z): (f64, Complex64)| xsf::hankel_1e(v, z.conj()).conj(),
        1e-14,
        &cases,
    );
}

#[test]
fn test_bessel_ye_large_order() {
    // Arb: |z| < v, where e^-2|Im z| underflows (was half the value)
    let cases = [
        (
            c64(-56.628_806_048_134_02, 642.064_090_486_218_4),
            c64(2.074_005_539_824_065e-266, -2.802_308_574_285_694_5e-266),
        ),
        (
            c64(0.874_908_836_744_878, 654.491_289_262_904_2),
            c64(1.171_146_111_371_311_2e-281, -4.330_334_894_877_472e-280),
        ),
        (
            c64(-76.629_816_771_216_21, 610.825_715_575_559_7),
            c64(4.744_524_902_874_874e-229, 1.499_209_524_082_626e-228),
        ),
    ];
    xsref::assert_cases(|z| xsf::bessel_ye(1000.0, z), 3e-13, &cases);
    // and at the conjugate arguments
    xsref::assert_cases(|z: Complex64| xsf::bessel_ye(1000.0, z.conj()).conj(), 3e-13, &cases);

    // Arb, scaled before rounding (the last from the leading small-argument term)
    let inf = f64::INFINITY;
    let cases = [
        (
            (4200.0, c64(1500.0, 1500.0)),
            c64(1.432_808_010_113_440_2e29, 2.459_467_454_269_711_7e28),
        ),
        (
            (1e4, c64(2025.0, 4050.0)),
            c64(-2.246_974_554_901_927_4e211, -2.627_012_889_384_890_3e212),
        ),
        ((4500.0, c64(1945.0, 1125.0)), c64(inf, -inf)),
        ((1e4, c64(4000.0, 4000.0)), c64(0.0, 0.0)),
        ((1500.0, c64(825.0, 825.0)), c64(4.794_225e-318, 8.466_75e-318)),
        ((-1500.25, c64(825.0, 825.0)), c64(6.684_683e-318, 3.667_647e-318)),
        ((1900.0, c64(1303.0, 752.0)), c64(0.0, 0.0)),
        ((2000.0, c64(1414.0, 1414.0)), c64(0.0, 0.0)),
        ((2200.0, c64(1695.0, 790.3)), c64(-3.548_364_782_123e-312, -6.091_994_196_79e-312)),
        (
            (47_000_020.047_178_21, c64(f64::MIN_POSITIVE, 6.675_221_575_521_604e-308)),
            c64(-inf, -inf),
        ),
    ];
    xsref::assert_cases(|(v, z)| xsf::bessel_ye(v, z), 1e-14, &cases);
    xsref::assert_cases(
        |(v, z): (f64, Complex64)| xsf::bessel_ye(v, z.conj()).conj(),
        1e-14,
        &cases,
    );
}

#[test]
fn test_scaled_hankel_order_above_4096() {
    // Arb, scaled before rounding
    let cases = [
        (
            (4200.0, c64(1500.0, 1500.0)),
            c64(-1.451_190_593_898_213_8e29, -8.645_493_399_861_516e27),
        ),
        (
            (-6000.5, c64(1200.0, 2400.0)),
            c64(-2.832_396_503_839_306_4e173, -2.798_478_277_298_137_8e174),
        ),
        (
            (-10000.5, c64(2125.0, 4250.0)),
            c64(-5.923_987_208_952_637e-98, -1.818_794_867_239_327_6e-98),
        ),
    ];
    xsref::assert_cases(|(v, z)| xsf::hankel_2e(v, z), 1e-14, &cases);
    xsref::assert_cases(
        |(v, z): (f64, Complex64)| xsf::hankel_1e(v, z.conj()).conj(),
        1e-14,
        &cases,
    );
}

#[test]
fn test_bessel_ye_large_order_small_arg() {
    let inf = f64::INFINITY;
    let parts = |y: Complex64| [y.re, y.im];
    // Arb, scaled before rounding; the last two overflow as 9.28e396 - 1.73e396i and
    // 1.17e1194 - 8.40e1193i
    let cases = [
        ((1424.0, c64(534.0, 227.0)), [-6.965_396_266_140_244e282, 6.142_073_053_349_07e282]),
        ((-1424.25, c64(534.0, 227.0)), [-6.539_489_405_105_784e282, 7.169_516_180_159_76e282]),
        ((2000.0, c64(750.0, 320.0)), [inf, -inf]),
        ((6000.0, c64(2250.0, 960.0)), [inf, -inf]),
    ];
    xsref::assert_cases(|(v, z)| parts(xsf::bessel_ye(v, z)), 1e-14, &cases);
    xsref::assert_cases(|(v, z)| parts(xsf::bessel_ye(v, z.conj()).conj()), 1e-14, &cases);
}

#[test]
fn test_hankel_2e_large_order_small_arg() {
    let inf = f64::INFINITY;
    let parts = |h: Complex64| [h.re, h.im];
    // Arb, scaled before rounding; 8.07e396 + 4.90e396i and, for both signs of Im z,
    // 1.40e436 + 1.97e437i overflow
    let cases = [
        ((1424.0, c64(534.0, 227.0)), [6.619_105_194_949_516e282, 6.513_774_094_580_618e282]),
        ((2000.0, c64(750.0, 320.0)), [inf, inf]),
        ((500.0, c64(89.02, 1e-200)), [-inf, 1.217_364_050_138_788e308]),
        ((1424.0, c64(534.0, 1e-307)), [inf, inf]),
        ((1424.0, c64(534.0, -1e-307)), [inf, inf]),
    ];
    xsref::assert_cases(|(v, z)| parts(xsf::hankel_2e(v, z)), 1e-14, &cases);
    xsref::assert_cases(|(v, z)| parts(xsf::hankel_1e(v, z.conj()).conj()), 1e-14, &cases);
}

#[test]
fn test_bessel_k_huge_order_overflow() {
    // K_v(x) and e^x K_v(x) overflow (DLMF 10.41.2, 10.41.4); for the last, ln(e^x K_v(x)) = 3.5e8
    let inf = f64::INFINITY;
    let v30 = 2.0_f64.powi(30);
    for (v, x) in [(v30, 1.0), (-1e12, 1.0), (1e300, 1e200)] {
        assert_eq!(xsf::bessel_k(v, x), inf);
        assert_eq!(xsf::bessel_ke(v, x), inf);
        assert_eq!(xsf::bessel_k(v, c64(x, 0.0)), c64(inf, 0.0));
    }
    assert_eq!(xsf::bessel_ke(v30, 1.5 * v30), inf);
}

#[test]
fn test_bessel_k_fractional_order() {
    // Arb
    xsref::assert_cases(
        |(v, x)| xsf::bessel_k(v, x),
        4e-15,
        &[
            ((0.25, 1.9), 0.130_600_563_447_080_04),
            ((0.75, 1.9), 0.145_437_696_392_766_9),
            ((1.25, 1.9), 0.179_806_265_720_945_88),
        ],
    );
}

#[test]
fn test_bessel_ie_fractional_order() {
    // Arb
    xsref::assert_cases(
        |(v, x)| xsf::bessel_ie(v, x),
        1e-15,
        &[((2.6, 0.3), 0.001_445_659_718_664_873_2), ((2.6, 1.1), 0.020_567_888_819_588_05)],
    );
}

#[test]
fn test_bessel_k_complex_near_overflow() {
    // Arb gives -1.05e385 + 1.24e385i and -5.83e408 - 1.85e411i after scaling.
    let inf = f64::INFINITY;
    let z = c64(60.0, 15.0);
    assert_eq!(xsf::bessel_k(500.0, z), c64(-inf, inf));
    assert_eq!(xsf::bessel_ke(500.0, z), c64(-inf, -inf));

    // Arb
    xsref::assert_cases(
        |(v, z)| xsf::bessel_ke(v, z),
        1e-12,
        &[
            ((397.6, c64(55.92, -5.355)), c64(1.023_431_152_336_467e305, 1.482_633_659_115_43e307)),
            (
                (327.6, c64(-26.74, 9.199)),
                c64(7.802_371_304_823_132e291, -2.908_318_685_710_128_7e289),
            ),
        ],
    );
    xsref::assert_cases(
        |(v, z)| xsf::bessel_k(v, z),
        1e-12,
        &[
            (
                (103.9, c64(0.07248, 0.03656)),
                c64(-1.857_027_075_780_093_3e307, 1.185_677_867_570_854_4e308),
            ),
            (
                (740.1, c64(-39.42, 208.9)),
                c64(1.403_881_126_450_104_6e307, -8.870_495_269_929_01e306),
            ),
        ],
    );
}

#[test]
fn test_bessel_k_overflows_by_part() {
    // Arb. K_v(-z) overflows in each of these, but not always both parts of the result.
    xsref::assert_cases(
        |(v, z)| xsf::bessel_ke(v, z),
        1e-13,
        &[
            (
                (900.5, c64(-200.0, 300.0)),
                c64(-2.684_751_962_446_936e154, -3.257_581_234_482_433_4e155),
            ),
            (
                (2023.5, c64(-900.0, -480.0)),
                c64(1.030_809_727_213_425_8e-92, 1.514_802_026_937_264_8e-92),
            ),
        ],
    );
    let inf = f64::INFINITY;
    assert_eq!(xsf::bessel_k(2.5, c64(-715.0, 2.5)), c64(-inf, inf));
    assert_eq!(xsf::bessel_ke(30.0, c64(-2e-10, 0.0)), c64(inf, 0.0));
    assert_eq!(xsf::bessel_k(30.5, c64(0.0, 1.5e-9)), c64(-inf, inf));
    assert_eq!(xsf::bessel_k(300.5, c64(0.0, -8.5)), c64(inf, inf));
    assert_eq!(xsf::bessel_ke(516.0, c64(2.8, 1.7e-16)), c64(inf, -inf));
    assert_eq!(xsf::bessel_k(147.5, c64(-5.2e3, 1e-320)), c64(-inf, -inf));
    // Both I_v(-z) and K_v(-z) are normal, but e^z is below 1e-385.
    assert_eq!(xsf::bessel_ke(1641.0, c64(-888.8, 804.0)), c64(0.0, 0.0));
    // K_4(z) ~ 48 / z^4 (DLMF 10.30.2), where J_4(5.5e-81) rounds to zero.
    let x: f64 = 5.5e-81;
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_ke(v, z)),
        1e-13,
        &[((4.0, c64(0.0, x)), [inf, 48.0 / x / x / x])],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_k(v, z)),
        1e-12,
        &[((100.5, c64(-716.0, 900.0)), [inf, 4.720_455_090_924_166e307])],
    );
    // Near an axis, the smaller part can be far below the rounding error of the larger one.
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_k(v, z)),
        1e-10,
        &[
            ((0.86, c64(-716.0, 0.0)), [-4.704_011_152_75e-313, -inf]),
            ((377.0, c64(41.0, -3.5e-11)), [inf, 7.177_116_669_558_121e301]),
            ((300.0, c64(1e-100, 19.0)), [inf, 5.238_607_601_030_1e219]),
            ((1014.0, c64(5e-270, -358.5)), [-inf, 2.866_675_764_318_659e66]),
        ],
    );
    // The smaller part is proportional to the subnormal one of z.
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_ke(v, z)),
        1e-13,
        &[
            ((-37.5, c64(-7e-8, -1.3e-322)), [-3.070_989_905_439_713e8, -inf]),
            ((300.0, c64(-19.0, -3e-322)), [inf, -5.163_283_439_503_566e-11]),
        ],
    );
}

#[test]
fn test_bessel_jyh_overflow_by_part() {
    // Arb. AMOS overflows in each of these, but not always both parts of the result.
    let inf = f64::INFINITY;
    let z = c64(24.827_927_967_836_224, -184.775_114_068_472_28);
    assert_eq!(xsf::bessel_y(750.25, z), c64(-inf, -inf));
    assert_eq!(xsf::bessel_k(750.25, z), c64(inf, inf));
    assert_eq!(xsf::bessel_y(200.5, c64(-3.0, 2.0)), c64(inf, inf));
    assert_eq!(xsf::hankel_1e(40.0, c64(1.3e-142, 0.0)), c64(-inf, -inf));
    assert_eq!(xsf::bessel_ye(120.0, c64(-0.05, 0.0)), c64(-inf, 0.0));

    let near = |f: fn(f64, Complex64) -> Complex64, cases: &[((f64, Complex64), [f64; 2])]| {
        xsref::assert_cases(|(v, z)| re_im(f(v, z)), 1e-9, cases);
    };
    near(xsf::bessel_j, &[((-204.5, c64(-2.6, 3.8)), [-1.390_363_346_045_428_7e308, inf])]);
    near(
        xsf::hankel_1,
        &[
            ((2383.0, c64(1428.0, 0.0)), [7.521_799_615e-313, -inf]),
            ((377.0, c64(-3.5e-11, -41.0)), [inf, 4.569_094_380_429_664e301]),
            (
                (244.0, c64(5.9e-16, 9.69)),
                [1.521_568_971_906_254_6e294, -1.023_363_626_106_194_6e308],
            ),
        ],
    );
    near(xsf::hankel_2e, &[((11.5, c64(-2.6e-27, 0.0)), [-inf, 1.524_055_666_088_047_4e289])]);
}

#[test]
fn test_bessel_jyh_overflow_near_axes() {
    // Arb. The finite part is far below the rounding error of the other one.
    let inf = f64::INFINITY;
    let near = |f: fn(f64, Complex64) -> Complex64, cases: &[((f64, Complex64), [f64; 2])]| {
        xsref::assert_cases(|(v, z)| re_im(f(v, z)), 1e-10, cases);
    };
    near(
        xsf::bessel_y,
        &[
            ((448.0, c64(61.0, -1e-80)), [-inf, -3.859_063_909_260_691e248]),
            ((-549.0, c64(90.0, 4.2e-93)), [inf, -3.381_022_498_205_29e266]),
        ],
    );
    near(xsf::bessel_ye, &[((56.5, c64(8e-7, -3e-234)), [-inf, -1.946_909_045_997_171_7e209])]);
    assert_eq!(xsf::hankel_1(-34.5, c64(-8.9e-9, 5.5e-25)), c64(inf, -inf));
    let z = c64(2e-49, 1.4e-164);
    near(xsf::hankel_2e, &[((6.3, z), [-6.439_169_443_786_71e261, inf])]);
    // The smaller part is proportional to the subnormal one of z.
    let z = c64(114.8, 6.2e-317);
    near(xsf::bessel_j, &[((-559.5, z), [-inf, 7.412_532_961_063_34e-5])]);
    let z = c64(-2e-321, 104.4);
    near(xsf::hankel_1, &[((-549.0, z), [inf, -0.102_032_608_291_158_92])]);
}

#[test]
fn test_bessel_jyi_near_overflow() {
    // mpmath: bessely(v, x), besselj(v, x), and besseli(v, x) * exp(-x)
    xsref::assert_cases(
        |(v, x)| xsf::bessel_y(v, x),
        1e-12,
        &[((79.762_372_861_572_26, 8.365_870_974_604_77e-3), -5.240_453_974_629_458_6e305)],
    );
    xsref::assert_cases(
        |(v, x)| xsf::bessel_ye(v, x),
        1e-12,
        &[((-61.5625, 4.6e-4), -4.986_124_250_198_734e305)],
    );
    // Arb: -2.66254e308 - 1.08505e308i
    xsref::assert_cases(
        |(v, z)| {
            let y = xsf::bessel_ye(v, z);
            [y.re, y.im]
        },
        1e-12,
        &[
            ((-500.125, c64(89.02, -0.07)), [f64::NEG_INFINITY, -1.085_048_905_430_394_3e308]),
            // Arb: -2.47e308 + 1.365077095166594e293i
            ((500.0, c64(89.02, 1e-16)), [f64::NEG_INFINITY, 1.365_077_095_166_594e293]),
        ],
    );
    // Arb, where the smaller part is subnormal, and where e^-2|Im z| is past the AMOS cutoff
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_ye(v, z)),
        1e-12,
        &[
            ((1076.0, c64(0.0, 705.0)), [-3.734_537_014_233_952e-302, 2.924_293_53e-315]),
            (
                (1058.0, c64(0.01, 690.0)),
                [3.375_914_076_514_957e-293, 6.181_382_935_186_546_5e-295],
            ),
        ],
    );
    xsref::assert_cases(
        |(v, x)| xsf::bessel_je(v, x),
        1e-12,
        &[((-4.02, 6e-77), 5.149_951_225_514_283e306)],
    );
    xsref::assert_cases(
        |(v, x)| xsf::bessel_ie(v, x),
        1e-12,
        &[
            ((-3.82, 6e-81), -3.245_335_795_067_041e307),
            ((-2.000_000_000_000_000_4, 4.214_684_851_089_752e-162), 1e308),
        ],
    );
    // mpmath: 1.9e308
    let ie = xsf::bessel_ie(-2.000_000_000_000_000_4, 3.057_653_761_164_066_6e-162);
    assert_eq!(ie, f64::INFINITY);
    // Arb
    xsref::assert_cases(
        |(v, x)| xsf::bessel_ie(v, x),
        1e-10,
        &[
            ((-804.25, 373.0), 1.450_113_209_023_862_1e-21),
            ((-840.25, 400.0), 1.987_017_776_811_691e-37),
        ],
    );
}

#[test]
fn test_bessel_ie_overflow_below_retry_orders() {
    let x = 1e-50;
    let inf = f64::INFINITY;
    assert_eq!(xsf::bessel_ie(-40.000_000_000_000_01, x), inf);
    assert_eq!(xsf::bessel_ie(-39.999_999_999_999_99, x), -inf);
}

#[test]
fn test_bessel_huge_order() {
    // Debye expansions (DLMF 10.19.6) at 60 digits, and J(-x) = e^(i pi v) J(x) (DLMF 10.11.1)
    xsref::assert_cases(
        |(v, z)| xsf::bessel_j(v, z),
        1e-6,
        &[
            ((2_147_483_647.0, c64(2_149_631_130.647, 0.0)), c64(-1.632_029_240_809_612_2e-5, 0.0)),
            ((8_804_682_956.5, c64(-8_813_487_639.456_5, 0.0)), c64(0.0, 3.866_168_657_892_145e-5)),
        ],
    );
    xsref::assert_cases(
        |(v, z)| xsf::hankel_1(v, z),
        1e-6,
        &[(
            (8_804_682_957.25, c64(-8_813_487_640.207_249, 0.0)),
            c64(1.953_806_271_557_623_4e-5, -3.513_747_043_055_447_5e-5),
        )],
    );
    xsref::assert_cases(
        |(v, z)| xsf::bessel_y(v, z),
        1e-6,
        &[(
            (36_099_200_123.25, c64(36_135_299_323.373_245, 0.0)),
            c64(-8.323_868_312_936_047e-6, 0.0),
        )],
    );
    // also for x < 0, as (-1)^v J_v(-x)
    xsref::assert_cases(
        |(v, x)| xsf::bessel_j(v, x),
        1e-6,
        &[
            ((2_147_483_648.0, 2_149_631_131.648), -1.632_266_889_229_664_4e-5),
            ((2_147_483_648.0, -2_149_631_131.648), -1.632_266_889_229_664_4e-5),
        ],
    );
}

#[test]
fn test_bessel_jy_huge_order_limits() {
    // |J_v(x)| <= e^-t and Y_v(x) ~ -e^t / sqrt(pi v w / 2) for x < v, with t >= v w^3 / 3 and
    // w^2 = 1 - (x / v)^2 (DLMF 10.14.5, 10.19.3); Arb: besselj(1e100, 5) = 1.8e-9.9e101
    let inf = f64::INFINITY;
    // even integers
    for (v, x) in [
        (2_251_799_813_685_250.0, 5.0),
        (1e18, 9.9e17),
        (3.162_277_660_168_379e50, 1e8),
        (1e100, 5.0),
    ] {
        for (v, x) in [(v, x), (v, -x), (-v, x), (-v, -x)] {
            assert_eq!(xsf::bessel_j(v, x), 0.0);
            assert_eq!(xsf::bessel_je(v, x), 0.0);
            assert_eq!(xsf::bessel_j(v, c64(x, 0.0)), c64(0.0, 0.0));
        }
        for v in [v, -v] {
            assert_eq!(xsf::bessel_y(v, x), -inf);
            assert_eq!(xsf::bessel_ye(v, x), -inf);
            assert_eq!(xsf::bessel_y(v, c64(x, 0.0)), c64(-inf, 0.0));
        }
    }
    // the odd integer 2^52 + 1: (-1)^v for -v and -x, also as the sign of the 0
    let odd = 4_503_599_627_370_497.0;
    assert_eq!(xsf::bessel_y(-odd, 5.0), inf);
    for (j, negative) in [
        (xsf::bessel_j(odd, 5.0), false),
        (xsf::bessel_j(odd, -5.0), true),
        (xsf::bessel_j(-odd, 5.0), true),
        (xsf::bessel_j(-odd, -5.0), false),
        (xsf::bessel_j(odd, -0.0), true),
        (xsf::bessel_j(-odd, -0.0), false),
        (xsf::bessel_je(odd, -0.0), true),
        (xsf::bessel_je(-odd, -0.0), false),
        (xsf::bessel_j(odd, c64(-5.0, 0.0)).re, true),
        (xsf::bessel_je(odd, c64(-5.0, 0.0)).re, true),
        (xsf::bessel_j(-odd, c64(-5.0, 0.0)).re, false),
    ] {
        assert!(j == 0.0 && j.is_sign_negative() == negative, "{j}");
    }
    // the half-integer 2^51 + 1/2: J_-v = -Y_v and Y_-v = J_v (DLMF 10.2.3)
    let half = 2_251_799_813_685_248.5;
    assert_eq!(xsf::bessel_j(-half, 5.0), inf);
    assert_eq!(xsf::bessel_y(-half, 5.0), 0.0);
    // Arb: besselj(3e9, -5) = 2.7e-25934660298
    assert_eq!(xsf::bessel_j(3e9, -5.0), 0.0);
}

#[test]
fn test_bessel_jy_huge_order_above_turning_point() {
    // Arb Debye references at the exact binary64 inputs.
    xsref::assert_cases(
        |(v, x)| [xsf::bessel_j(v, x), xsf::bessel_y(v, x)],
        2e-15,
        &[((1e22, 1e22 + 6.3e8), [-1.262_382_096_409_987_2e-8, -4.484_152_401_810_118e-9])],
    );
}

#[test]
fn test_bessel_y_large_integer_order_huge_x() {
    // Arb: bessely(n, x) for x above the AMOS limit 2^51
    xsref::assert_cases(
        |(v, x)| xsf::bessel_y(v, x),
        1e-13,
        &[
            ((2_147_483_647.0, 1e16), 7.247_404_648_227_662e-9),
            ((-2_147_483_648.0, 1e16), -3.337_228_298_107_891_7e-9),
            ((2e8, 1e20), -7.950_547_863_231_89e-11),
            ((1_000_000_007.0, 2_251_799_813_685_250.0), -5.381_323_928_723_016_5e-9),
            ((3.0, 1e300), -7.860_673_062_724_093e-151),
        ],
    );
}

#[test]
fn test_bessel_jy_huge_x() {
    let x = 5.319_372_648_326_541e255;
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        |(v, x)| [xsf::bessel_j(v, x), xsf::bessel_y(v, x)],
        4e-16,
        &[
            ((-7.0 - 1e-7, 2.71e79), [5.116_020_278_438_986e-41, 1.444_788_502_392_963_3e-40]),
            ((-7.0, 2.71e79), [5.116_022_547_907_401e-41, 1.444_788_422_030_686_7e-40]),
            ((-7.0 + 1e-7, 2.71e79), [5.116_024_817_375_691e-41, 1.444_788_341_668_374_3e-40]),
            ((9.0, 3e15), [-9.817_065_580_417_312e-9, -1.076_251_895_138_770_5e-8]),
            ((7.5, x), [-5.127_671_341_227_14e-147, 1.093_981_186_945_619_7e-128]),
            ((8.5, x), [1.093_981_186_945_619_7e-128, 5.127_671_341_227_14e-147]),
        ],
    );
}

#[test]
fn test_bessel_jy_large_x() {
    // Arb: besselj(v, x) and bessely(-v, x) for |v| <= 85.9 < x, where AMOS besj lost up to 1.2e-11
    xsref::assert_cases(
        |(v, x)| xsf::bessel_j(v, x),
        2e-14,
        &[
            ((49.75, 676.5), -0.024_514_334_729_217_442),
            ((85.375, 3305.5), 0.003_737_638_601_131_790_8),
            ((-80.375, 3112.25), -0.013_938_274_494_678_701),
        ],
    );
    // next to zeros
    xsref::assert_cases(
        bessel_j_je,
        8e-15,
        &[
            ((0.0, 14.93), 1.895_552_135_875_611_8e-4),
            ((0.0, -18.07), -1.997_432_648_942_350_8e-4),
            ((1.0, 16.47), 1.237_855_391_578_243e-4),
            ((-1.0, 19.62), -7.456_497_461_763_677e-4),
        ],
    );
    xsref::assert_cases(
        |(v, x)| xsf::bessel_y(v, x),
        2e-14,
        &[
            ((-49.75, 676.5), 0.030_423_395_818_865_59),
            ((-80.375, 3112.25), 0.003_216_465_737_266_603_6),
        ],
    );
    xsref::assert_cases(
        bessel_y_ye,
        8e-15,
        &[
            ((0.0, 10.22), 5.856_269_014_423_205e-4),
            ((0.0, 7.09), 1.184_734_219_057_389e-3),
            ((1.0, 8.6), 1.083_991_830_190_368_6e-3),
            ((-1.0, 11.75), 1.964_624_261_987_308e-4),
        ],
    );
}

#[test]
fn test_bessel_j_oscillatory() {
    // Arb: besselj(v, x) for |x| > |v| >= 10, where AMOS lost ~eps |x| through its phase (up to
    // 5e-7 near a zero), and J_v(x) = 0 or the wrong sign for x >= 1e17
    xsref::assert_cases(
        bessel_j_je,
        2e-15,
        &[
            ((2611.25, 2_502_847.0), 3.642_473_563_404_470_3e-6),
            ((-2_652.249_251_597_461_4, 598_667.409_649_828), -8.122_052_923_768_204e-7),
            ((-2213.75, 2_202_672.5), -0.000_146_941_885_726_263_02),
            ((861.625, 1036.375), -0.003_007_408_152_349_567_5),
            ((101.0, -1000.0), 0.021_152_705_375_840_766),
            ((-101.0, -1000.0), -0.021_152_705_375_840_766),
            ((-102.0, 1000.0), -0.015_948_981_493_722_39),
            ((10.0, 80.0), 0.024_043_850_978_184_764),
            ((1e7, 1e9), 4.785_055_993_128_89e-6),
            ((100.0, 1e20), 6.698_009_040_703_428e-12),
            ((100.5, 1e308), 3.617_580_596_934_688_3e-155),
            // next to a zero
            ((47.0, 99.41), -2.375_808_450_505_598_5e-5),
        ],
    );
}

#[test]
fn test_bessel_j_turning_point() {
    // Arb: besselj(v, x) for v >= 10 below and around x = v, where AMOS loses ~eps of its exponent
    // or phase
    xsref::assert_cases(
        bessel_j_je,
        1e-15,
        &[
            ((1000.0, 950.0), 4.639_221_366_465_356e-7),
            ((300.0, 270.0), 2.933_415_684_728_316_7e-6),
            ((60.5, 3.25), 8.433_834_271_887_743e-71),
            ((50.0, 20.0), 4.451_039_284_700_681e-16),
            ((1000.0, 1005.0), 0.062_916_645_435_363_97),
            ((5000.0, 5030.0), 0.006_749_289_286_719_537),
            ((3000.5, 3010.0), 0.045_959_772_400_047_88),
            ((301.0, -270.0), -1.816_491_558_189_553_6e-6),
        ],
    );
    let j = |(v, x)| xsf::bessel_j(v, x);
    // subnormal, rounded
    xsref::assert_cases(j, 5e-3, &[((903.75, 303.25), 5.79e-322)]);
    xsref::assert_cases(
        j,
        1e-15,
        &[
            // DLMF 10.19.8: Ai(0) (2 / v)^(1/3)
            ((1e300, 1e300), 4.473_073_183_964_723e-101),
            // Arb, by DLMF 10.20.4 up to A_1 and B_1: an ulp below x = v, where eta ~ v w^3 / 3
            // cancels in its closed form
            ((1e22, 9.999_999_999_999_998e21), 1.891_197_090_318_688e-8),
        ],
    );
}

#[test]
fn test_bessel_y_oscillatory() {
    // Arb: bessely(v, x) for x > |v| >= 10, where AMOS lost ~eps x through its phase, and
    // Y_v(x) = 0 for v = 1e7 or x = 1e308
    xsref::assert_cases(
        bessel_y_ye,
        2e-15,
        &[
            ((2611.25, 2_502_847.0), -0.000_504_326_398_870_437_1),
            ((-2652.25, 598_667.5), -0.001_026_972_783_890_225_6),
            ((861.625, 1036.375), -0.033_111_163_526_816_485),
            ((-101.0, 1000.0), 0.013_872_810_696_637_188),
            ((1e7, 1e9), -2.477_407_606_524_094_2e-5),
            ((-100.5, 1e308), 3.617_580_596_934_688_3e-155),
            // next to a zero
            ((53.0, 112.1), 2.957_625_633_081_208e-5),
        ],
    );
}

#[test]
fn test_bessel_y_turning_point() {
    // Arb: bessely(v, x) for |v| >= 10 below and around x = |v|, where AMOS loses ~eps of its
    // exponent or phase
    xsref::assert_cases(
        bessel_y_ye,
        1e-15,
        &[
            ((1000.0, 950.0), -2_198.697_783_894_989),
            ((300.0, 270.0), -830.477_035_670_576_9),
            ((60.5, 3.25), -6.247_372_440_247_314e67),
            ((50.0, 20.0), -15_606_426_801_663.736),
            ((1000.0, 1010.0), 0.006_232_063_932_500_365),
            ((3000.5, 3010.0), -0.017_754_079_052_189_897),
            ((-100.5, 95.0), 0.019_243_195_235_249_747),
            ((-2000.5, 2020.0), 0.026_065_963_491_770_55),
        ],
    );
    xsref::assert_cases(
        |(v, x)| xsf::bessel_y(v, x),
        1e-15,
        &[
            // DLMF 10.19.8: -Bi(0) (2 / v)^(1/3)
            ((1e300, 1e300), -7.747_590_020_600_788e-101),
            // Arb, by DLMF 10.20.5 up to A_1 and B_1: an ulp below x = v
            ((1e22, 9.999_999_999_999_998e21), -3.918_787_372_858_491e-8),
        ],
    );
}

#[test]
fn test_bessel_j_turning_point_negative_order() {
    // Arb: besselj(v, x) for v <= -10 below and around x = |v|
    xsref::assert_cases(
        bessel_j_je,
        1e-15,
        &[
            ((-100.5, 95.0), 0.523_152_470_400_604_5),
            ((-50.5, 20.0), 34_050_157_434_984.086),
            ((-2000.5, 2020.0), -0.039_467_973_608_718_98),
            ((-301.0, 270.0), -1.816_491_558_189_553_6e-6),
        ],
    );
}

#[test]
fn test_bessel_jy_below_turning_point() {
    // Arb: besselj(v, x) and bessely(v, x) for x / |v| in [0.80, 0.87] with eta in [4, 6), where
    // AMOS loses up to ~430 eps
    xsref::assert_cases(
        bessel_jy_jye,
        2e-15,
        &[
            (
                (77.264_841_492_886_82, 63.616_263_749_279_72),
                [0.000_163_471_623_958_521_48, -44.498_833_410_646_4],
            ),
            (
                (83.689_103_548_745_25, 71.430_835_724_982_23),
                [0.000_516_894_790_852_201_5, -14.169_708_874_182_264],
            ),
            ((60.0, 48.0), [0.000_245_751_851_522_892_3, -36.063_813_253_052_786]),
            ((110.0, 95.0), [0.000_200_535_695_968_452_25, -28.692_287_874_628_192]),
            ((-70.5, 58.5), [20.631_660_341_613_38, 0.000_393_271_029_089_817_3]),
        ],
    );
}

#[test]
fn test_bessel_jy_below_turning_point_recurrence() {
    // Arb: besselj(v, x) and bessely(v, x) for x / |v| in [0.82, 0.87] with eta < 4, where AMOS
    // loses up to ~280 eps
    xsref::assert_cases(
        bessel_jy_jye,
        3e-15,
        &[
            ((83.375, 72.5), [0.001_187_826_402_904_425_9, -6.542_065_712_945_027]),
            ((70.0, 60.0), [0.001_436_386_052_336_167_7, -6.180_085_145_468_044]),
            ((50.5, 43.0), [0.004_062_204_729_530_515, -2.988_764_285_772_928]),
            ((40.0, 33.0), [0.004_058_987_686_471_918, -3.501_917_079_225_303]),
            ((-62.5, 54.0), [3.430_481_146_054_990_7, 0.002_973_733_550_822_862_3]),
        ],
    );
}

#[test]
fn test_bessel_jy_below_turning_point_recurrence_edges() {
    // Arb: besselj(v, x) and bessely(v, x); the lowest order of the recurrence is 10.01 (the
    // expansion needs 10), 9.01 (so AMOS), and 17.01, and at 70 it is one lower, as order 69 rounds
    // to just outside the power series
    xsref::assert_cases(
        |(v, x)| [xsf::bessel_j(v, x), xsf::bessel_y(v, x)],
        3e-15,
        &[
            ((13.01, 10.0), [0.028_730_711_989_082_596, -1.372_099_725_354_807]),
            ((13.01, 9.5), [0.017_992_194_725_476_54, -2.033_183_297_824_32]),
            ((20.01, 16.0), [0.017_198_672_620_354_23, -1.576_628_031_879_601]),
            ((70.0, 60.148_847_869_265_126), [0.001_575_026_341_020_990_7, -5.676_985_765_349_779]),
        ],
    );
}

#[test]
fn test_bessel_jy_above_turning_point() {
    // Arb: besselj(v, x) and bessely(v, x) for x / |v| in [1.11, 1.36] with eta in [3, 6), where
    // AMOS loses up to ~200 eps of their amplitude
    xsref::assert_cases(
        bessel_jy_jye,
        2e-15,
        &[
            (
                (81.046_006_211_873_38, 95.862_273_724_479_32),
                [0.002_786_135_086_496_126_6, -0.111_355_875_330_217_51],
            ),
            ((100.0, 115.0), [-0.038_196_043_224_737_4, -0.098_607_469_724_625_39]),
            ((150.0, 168.5), [0.027_066_073_979_626_733, -0.086_859_880_177_404_84]),
            ((-70.5, 82.0), [0.017_885_916_555_457_456, -0.121_752_801_011_926]),
            ((60.0, 70.0), [-0.124_230_136_973_084_74, 0.046_233_208_026_780_416]),
        ],
    );
}

#[test]
fn test_bessel_jy_above_turning_point_recurrence() {
    // Arb: besselj(v, x) and bessely(v, x) for x / |v| in [1.11, 1.36] with eta < 3, where AMOS
    // loses up to ~80 eps of their amplitude
    xsref::assert_cases(
        bessel_j_je,
        2e-15,
        &[
            ((20.0, 24.0), 0.161_912_651_664_495_28),
            ((30.5, 35.0), 0.145_025_859_216_876_58),
            ((33.0, 38.0), 0.113_311_343_523_371_29),
            ((58.0, 65.0), 0.030_263_581_939_060_775),
            ((-41.5, 47.5), 0.154_045_968_240_138_16),
        ],
    );
    xsref::assert_cases(
        bessel_y_ye,
        2e-15,
        &[
            ((20.0, 24.0), 0.144_201_886_060_214_56),
            ((30.5, 35.0), 0.123_597_316_078_740_12),
            ((33.0, 38.0), 0.142_700_612_314_663_6),
            ((58.0, 65.0), 0.143_263_581_238_127_85),
            // 11 ulp in the last one with the Windows libm (2 ulp on Linux)
            ((-41.5, 47.5), -0.058_755_646_317_514_87),
        ],
    );
}

#[test]
fn test_bessel_jy_above_turning_point_recurrence_edges() {
    // Arb: besselj(v, x) and bessely(v, x); the lowest order of the recurrence is 11.01 (the
    // expansion needs 10), 9.01 (so AMOS), and both reflection terms of a negative order are
    // nonzero
    let vx = [(15.01, 18.0), (16.01, 18.4), (16.01, 17.92), (-30.3, 36.0)];
    let j = [
        0.236_225_873_516_287_46,
        0.258_043_306_647_151_14,
        0.260_490_142_509_845,
        -0.117_522_568_584_565_39,
    ];
    xsref::assert_close_atol(vx.map(|(v, x)| xsf::bessel_j(v, x)), j, 0.0, 1e-15, vx);
    let y = [
        0.079_107_009_668_684_03,
        -0.008_326_921_165_682_736,
        -0.073_063_254_348_486_9,
        0.136_178_378_274_856_35,
    ];
    xsref::assert_close_atol(vx.map(|(v, x)| xsf::bessel_y(v, x)), y, 0.0, 1e-15, vx);
}

xsref::tests! {
    // Bessel K
    test_bessel_k0: "cyl_bessel_k0", "d-d", |x| xsf::bessel_k0(x[0]);
    test_bessel_k0e: "cyl_bessel_k0e", "d-d", |x| xsf::bessel_k0e(x[0]);
    test_bessel_k1: "cyl_bessel_k1", "d-d", |x| xsf::bessel_k1(x[0]);
    test_bessel_k1e: "cyl_bessel_k1e", "d-d", |x| xsf::bessel_k1e(x[0]);
    test_bessel_k_f64: "cyl_bessel_k", "d_d-d", |x| xsf::bessel_k(x[0], x[1]);
}

#[test]
fn test_bessel_k_ln() {
    let k_ln = |(v, x): (f64, f64)| {
        let k = xsf::bessel_k_ln(v, x);
        assert_eq!(k, xsf::bessel_k_ln(-v, x), "{v}, {x}");
        k
    };
    // Arb at the exact binary64 inputs.
    xsref::assert_cases(
        k_ln,
        8.8e-16,
        &[
            ((0.0, DENORM_MIN), 6.612_788_072_178_832),
            ((1e-5, DENORM_MIN), 6.612_797_311_637_99),
            ((0.75, DENORM_MIN), 558.360_048_097_327_3),
            ((0.99, 1e-320), 729.457_891_817_023_3),
            ((4.25, 1e-100), 982.965_849_786_739_6),
            ((0.1073, 1.955e-4), 2.306_911_809_675_116),
            ((0.2877, 1.965), -2.112_036_103_292_288),
            ((28.11, 13.89), 8.027_784_832_635_968),
            ((28.85, 14.36), 8.029_876_492_226_26),
            ((30.55, 15.06), 8.893_558_251_260_504),
            ((0.25, 10.0), -10.934_449_541_935_013),
            ((1.0, 5.0), -5.510_369_296_585_223),
            ((0.75, 720.0), -723.063_617_389_977_5),
            ((200.0, 1.0), 995.868_702_479_865),
            ((200.0, DENORM_MIN), 149_883.884_343_033_54),
            ((1e4, 5e3), 3_251.579_703_294_463),
            ((1e4, 6_622.0), 5.369_342_117_457_931),
            ((1.2e5, 9e4), -18_172.258_763_705_177),
            ((1e8, 1e8), -53_284_006.693_191_014),
            ((0.75, 1e300), -1e300),
            ((49.5, 1e300), -1e300),
        ],
    );
    // Arb at the exact binary64 inputs, within 4 eps absolute below 1
    for (vx, expected) in [
        ((0.5, 0.5364), 8.289_164_320_342_524e-4),
        ((0.8968, 0.6802), -4.078_651_825_440_086e-5),
        ((21.3, 13.3), 0.124_013_223_842_904_99),
        ((31.99, 20.33), 0.009_053_226_447_636_564),
        ((32.0, 20.34), 0.002_575_652_833_993_500_5),
    ] {
        xsref::assert_close_atol(k_ln(vx), expected, 0.0, 4.0 * f64::EPSILON, vx);
    }
}

#[test]
fn test_bessel_k_ln_overflow_boundary() {
    // Arb bounds at x = 1.
    xsref::assert_cases(
        |(v, x)| xsf::bessel_k_ln(v, x),
        8.8e-16,
        &[((2.557e305, 1.0), 1.797_367_552_908_815_4e308), ((2.558e305, 1.0), f64::INFINITY)],
    );
}

#[test]
fn test_bessel_k_ln_special_values() {
    let f = |(v, x)| xsf::bessel_k_ln(v, x);
    let inf = f64::INFINITY;
    for v in [0.0, 0.5, -0.5, 200.0, f64::MAX] {
        xsref::assert_cases(f, 0.0, &[((v, 0.0), inf), ((v, -0.0), inf), ((v, inf), -inf)]);
        xsref::assert_nan(f, &[(v, -1.0), (v, -inf), (v, f64::NAN)]);
    }
    for v in [f64::NAN, inf, -inf] {
        xsref::assert_nan(f, &[(v, 1.0), (v, 0.0), (v, inf)]);
    }
    xsref::assert_cases(f, 0.0, &[((f64::MAX, 1.0), inf), ((32.0, f64::MAX), -f64::MAX)]);
}

#[test]
fn test_bessel_k_near_overflow() {
    // mpmath: besselk(v, x) and besselk(v, x) * exp(x)
    xsref::assert_cases(
        |(v, x)| xsf::bessel_k(v, x),
        1e-14,
        &[
            ((1.5, 1e-205), 3.963_327_297_606_011e307),
            ((27.375, 1.44e-10), 3.125_975_622_874_344_7e304),
        ],
    );
    xsref::assert_cases(
        |(v, x)| xsf::bessel_ke(v, x),
        1e-14,
        &[
            ((1.280_346_742_634_130_8, 2.382_283_514_915_581_2e-239), 3.623_615_504_892_954e305),
            ((46.4, 8.625e-6), 2.450_893_202_543_499_5e305),
        ],
    );
    let k_ke = |(v, x)| [xsf::bessel_k(v, x), xsf::bessel_ke(v, x)];
    xsref::assert_cases(
        k_ke,
        1e-12,
        &[((115.0, 0.178), [8.404_870_096_416_689e306, 1.004_235_161_288_784_1e307])],
    );
    let inf = f64::INFINITY;
    xsref::assert_cases(
        k_ke,
        0.0,
        &[
            ((1.5, 1e-210), [inf; 2]),
            ((1.0, 1e-310), [inf; 2]),
            ((-1.0, 1e-310), [inf; 2]),
            ((0.99, 5e-324), [inf; 2]),
        ],
    );
}

#[test]
fn test_bessel_k_at_amos_overflow() {
    let k_ke = |(v, x)| [xsf::bessel_k(v, x), xsf::bessel_ke(v, x)];
    xsref::assert_cases(
        k_ke,
        5e-14,
        &[
            ((1.5, 1e-205), [3.963_327_297_606_011e307, 3.963_327_297_606_011e307]),
            ((-70.0, 0.002), [8.556_122_497_405_277e307, 8.573_251_866_058_952e307]),
        ],
    );
    xsref::assert_cases(k_ke, 0.0, &[((1.5, 1e-206), [f64::INFINITY; 2])]);
}

#[test]
fn test_bessel_k_near_underflow() {
    // mpmath: besselk(v, x)
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_k(v, z)),
        1e-14,
        &[((0.0, c64(700.6, 1.0)), [1.382_569_916_659_872e-306, -2.156_607_594_040_158_8e-306])],
    );
    // Arb
    xsref::assert_close(xsf::bessel_k(1.0, 672.0), 6.898_038_830_101_02e-294, 2e-15, (1, 672));
    // subnormal, rounded
    xsref::assert_cases(
        |(v, x)| xsf::bessel_k(v, x),
        1e-9,
        &[((1.0, 708.0), 1.558_762_642_090_316e-309), ((0.0, 720.0), 9.490_549_83e-315)],
    );
    // mpmath: 9.6e-325, 2.4e-325, and below e^-800
    for (v, x) in [(0.0, 743.0), (30.25, 745.0), (100.0, 800.0), (1e9, 1.1e9)] {
        assert_eq!(xsf::bessel_k(v, x), 0.0);
    }
}

#[test]
fn test_bessel_k_normal_near_underflow() {
    // Regression cases from xsf where AMOS returned zero although K is normal, with mpmath references.
    xsref::assert_cases(
        |(v, z)| xsf::bessel_k(v, z),
        5e-14,
        &[
            ((0.0, c64(699.0, 0.0)), c64(1.270_284_188_032_741_8e-305, 0.0)),
            ((50.0, c64(700.0, 0.0)), c64(2.779_335_877_012_058_7e-305, 0.0)),
            (
                (0.5, c64(702.0, -50.0)),
                c64(6.138_086_236_570_686e-307, -1.436_738_677_334_688_3e-307),
            ),
            ((0.0, c64(700.0, 1e5)), c64(-2.869_453_464_726_56e-307, 2.652_560_945_968_814_4e-307)),
        ],
    );
    xsref::assert_cases(
        |(v, x)| xsf::bessel_k(v, x),
        5e-14,
        &[
            ((0.0, 699.0), 1.270_284_188_032_741_8e-305),
            ((50.0, 700.0), 2.779_335_877_012_058_7e-305),
        ],
    );
}

#[test]
fn test_bessel_k_large_order_near_underflow() {
    // Arb: K_v(x) and exp(x) K_v(x).
    xsref::assert_cases(
        |(v, x)| [xsf::bessel_k(v, x), xsf::bessel_ke(v, x)],
        1e-15,
        &[
            ((978.0, 797.5), [1.357_546_992_558_191_4e-111, 3.038_114_866_214_813_6e235]),
            ((1046.0, 706.6), [1.275_845_611_759_836_7e-12, 9.512_157_597_236_185e294]),
            ((-200.5, 734.0), [5.078_280_078_792_37e-309, 3.005_151_467_864_270_4e10]),
            ((2044.0, 1380.0), [3.972_272_846_562_972e-22, f64::INFINITY]),
        ],
    );
    // Arb: besselk(v, x), where e^x K_v(x) overflows
    xsref::assert_cases(
        |(v, x)| xsf::bessel_k(v, x),
        1e-11,
        &[
            ((2000.0, 1749.66), 4.932_831_061_297_247e-306),
            ((-1e4, 7022.24), 6.630_171_739_413_170_6e-307),
            ((1e5, 66659.8), 1.383_450_601_290_715_8e-305),
        ],
    );
    let (v, z) = (3000.0, c64(2400.63, 0.0));
    let k = xsf::bessel_k(v, z);
    xsref::assert_close(k.re, 1.796_796_534_493_318e-306, 1e-11, (v, z));
    assert_eq!(k.im, 0.0);
    // subnormal, rounded
    xsref::assert_close(xsf::bessel_k(5000.0, 3731.38), 9.233_667e-318, 1e-9, (5000.0, 3731.38));
}

#[test]
fn test_bessel_amos_tiny_z() {
    // Arb: besselk(0, 1e-306), besselj(-0.25, 5e-324), bessely(0.75, -1e-310 + 1e-310j), and
    // besselj(1e-20, 5e-324) = 1 - 7.4e-18
    xsref::assert_cases(
        |(v, z)| xsf::bessel_k(v, z),
        1e-13,
        &[((0.0, c64(1e-306, 0.0)), c64(704.706_969_971_836_4, 0.0))],
    );
    xsref::assert_cases(
        |(v, z)| xsf::bessel_j(v, z),
        1e-13,
        &[
            ((-0.25, c64(5e-324, 0.0)), c64(6.509_198_852_597_573e80, 0.0)),
            ((1e-20, c64(5e-324, 0.0)), c64(1.0, 0.0)),
        ],
    );
    xsref::assert_cases(
        |(v, z)| xsf::bessel_y(v, z),
        1e-13,
        &[(
            (0.75, c64(-1e-310, 1e-310)),
            c64(3.120_727_850_251_321e231, 1.568_895_836_574_547e232),
        )],
    );
}

#[test]
fn test_bessel_amos_k_near_overflow() {
    // Arb: besselk(1.001, 1e-305), bessely(2.5, 2.7e-122), and besselk(0.9535, 5e-324 + 5e-324j)
    xsref::assert_cases(
        |(v, z)| xsf::bessel_k(v, z),
        1e-13,
        &[
            ((1.001, c64(1e-305, 0.0)), c64(2.018_602_028_941_825e305, 0.0)),
            (
                (0.9535, c64(5e-324, 5e-324)),
                c64(9.821_768_931_473_591e307, -9.129_347_072_678_403e307),
            ),
        ],
    );
    xsref::assert_cases(
        |(v, z)| xsf::bessel_y(v, z),
        1e-13,
        &[((2.5, c64(2.7e-122, 0.0)), c64(-1.998_259_589_560_272_5e304, 0.0))],
    );
}

#[test]
fn test_bessel_amos_i_near_overflow() {
    // Arb: besseli(0, 705), besseli(50.5, 711), besselj(2.5, 100 + 704j), bessely(0, -700j), and
    // besselk(0.5, -702 + 10j)
    xsref::assert_cases(
        |(v, z)| xsf::bessel_i(v, z),
        1e-13,
        &[
            ((0.0, c64(705.0, 0.0)), c64(2.262_050_552_655_472_5e304, 0.0)),
            ((50.5, c64(711.0, 0.0)), c64(1.511_240_519_293_431e306, 0.0)),
        ],
    );
    xsref::assert_cases(
        |(v, z)| xsf::bessel_j(v, z),
        1e-13,
        &[(
            (2.5, c64(100.0, 704.0)),
            c64(-1.513_317_749_321_898_5e303, -8.110_033_101_279_623e303),
        )],
    );
    xsref::assert_cases(
        |(v, z)| xsf::bessel_y(v, z),
        1e-13,
        &[(
            (0.0, c64(0.0, -700.0)),
            c64(-2.972_872_008_947_041e-306, -1.529_593_347_671_873_7e302),
        )],
    );
    xsref::assert_cases(
        |(v, z)| xsf::bessel_k(v, z),
        1e-13,
        &[((0.5, c64(-702.0, 10.0)), c64(1.907_231_153_635_185e303, 2.988_026_562_775_276_6e303))],
    );
    // Arb: besseli(0, 720) = 7.3e310
    assert_eq!(xsf::bessel_i(0.0, c64(720.0, 0.0)), c64(f64::INFINITY, 0.0));
}

#[test]
fn test_bessel_amos_i_leading_exponential_overflow() {
    // the leading exponentials exceed `f64::MAX`, unlike the values (Arb)
    // AMOS loses some accuracy at these large orders, also below the overflow threshold
    xsref::assert_cases(
        |(v, z)| xsf::bessel_i(v, z),
        1e-12,
        &[
            (
                (54.099_467_124_448_5, c64(711.854_673_618_246_2, 0.0)),
                c64(2.731_246_300_865_973e306, 0.0),
            ),
            (
                (1_490.491_370_199_187_7, c64(-1_431.443_889_835_916_7, 0.0)),
                c64(4.494_375_122_683_454e304, 1.657_342_432_873_988e306),
            ),
            (
                (-3_924.611_809_854_627_6, c64(-3_014.674_352_211_202, 0.0)),
                c64(-2.999_368_964_669_362e306, -8.184_750_647_701_384e306),
            ),
        ],
    );

    // Arb: besselk(100.25, -712.2989872200264 + 1500j), whose pi I term exceeds `f64::MAX`
    // by its leading exponential only
    xsref::assert_cases(
        |(v, z)| xsf::bessel_k(v, z),
        1e-12,
        &[(
            (100.25, c64(-712.298_987_220_026_4, 1500.0)),
            c64(-8.786_131_234_745_587e306, -1.649_448_687_188_380_2e307),
        )],
    );
}

#[test]
fn test_bessel_amos_i_overflow_by_series() {
    // the real part overflows, unlike the estimates without the series (Arb, halved; a half-ulp
    // change of Im z changes the imaginary part by 1.67e-9)
    let i = xsf::bessel_i(100.25, c64(715.712_422_528_251_9, 1_499.513_771_509_891_7));
    assert!(i.re == f64::INFINITY, "{i}");
    assert!(near_part(i.im, -6.116_621_289_670_503e303, 1.67e-9), "{i}");
    // the exponent has a rounding error of about 1 (DLMF 10.41.3: -2.28e308 (1 + i))
    let i = xsf::bessel_i(2_060_697_274_498_541.2, c64(-1_365_713_557_945_105.0, 0.0));
    assert!(i.re.is_nan() && i.im.is_nan(), "{i}");
}

#[test]
fn test_bessel_amos_i_overflow_by_part() {
    // per part, within the change from a half-ulp change of Re z or Im z (Arb, halved)
    let i = xsf::bessel_i(385.75, c64(716.044_300_663_178_2, 32_760.175_578_041_82));
    assert!(near_part(i.re, 4.098_878_142_449_450_5e307, 4.0e-12), "{i}");
    assert!(i.im == f64::INFINITY, "{i}");
    // the reflection to v < 0 keeps the finite part (the K term is about 1e-312)
    let i = xsf::bessel_i(-100.25, c64(715.712_422_528_251_9, 1_499.513_771_509_891_7));
    assert!(i.re == f64::INFINITY, "{i}");
    assert!(near_part(i.im, -6.116_621_289_670_503e303, 1.67e-9), "{i}");
    // above `f64::MAX` by 6.8e-14, but a half-ulp change of Im z changes the real part by 1.75e-11
    let i = xsf::bessel_i(385.75, c64(718.220_743_426_067_4, 32_760.5));
    assert!(near_part(i.re, 8.988_465_674_312_192e307, 1.75e-11), "{i}");
    assert!(i.im == f64::INFINITY, "{i}");
}

#[test]
fn test_bessel_amos_i_overflow_by_part_lost() {
    // as in xsf, where a part of `e^-|Re z| I_v(z)` underflows to 0 or a subnormal, or cancels in
    // the rotation for `Re z < 0`, so that it lost its digits
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    for (v, z, re, im) in [
        (0.0, c64(720.0, 5e-324), inf, nan),
        (0.0, c64(720.0, 1e-320), inf, inf),
        (0.0, c64(1500.0, 1e-310), inf, inf),
        (0.0, c64(1500.0, 3.16e-322), inf, inf),
        (0.5, c64(-1500.0, 1e-322), inf, inf),
        (1500.25, c64(-1_440.844_949_792_818_9, 0.0), nan, nan),
        (1500.5, c64(-1_441.2, -1e-25), nan, nan),
        (171.5, c64(-734.340_839_421_059_9, -1e-25), -inf, inf),
        (56.670_551_070_453_26, c64(-720.438_283_905_823_6, 0.534_519_658_542_622_3), nan, inf),
        (56.670_551_070_453_31, c64(-720.438_283_905_823_5, 0.534_519_658_542_622_4), -inf, inf),
    ] {
        let i = xsf::bessel_i(v, z);
        xsref::assert_close(i, c64(re, im), 0.0, (v, z));
    }
}

/// Whether `x` is within `rtol` of the exact `2 h` (halved to stay finite), or overflows where
/// `rtol` can reach `f64::MAX`.
fn near_part(x: f64, h: f64, rtol: f64) -> bool {
    if x.is_infinite() {
        x.is_sign_negative() == h.is_sign_negative() && h.abs() * (1.0 + rtol) >= f64::MAX / 2.0
    } else {
        (x / 2.0 - h).abs() <= rtol * h.abs()
    }
}

/// Whether each part of `y` is within AMOS's error of that of the exact value `2 half` (halved to
/// stay finite), or overflows where that error can reach `f64::MAX`. The error is at most
/// `4 max(v, |z|) eps |2 half|`, an empirical margin (Arb: at most 1.96 times
/// `max(v, |z|) eps` in the larger part, at 684 values of orders up to 19520.5).
fn is_near(y: Complex64, half: Complex64, v: f64, z: Complex64) -> bool {
    let tol = 4.0 * v.max(z.norm()) * f64::EPSILON * half.norm();
    let near = |x: f64, h: f64| {
        if x.is_infinite() {
            x.is_sign_negative() == h.is_sign_negative() && h.abs() + tol >= f64::MAX / 2.0
        } else {
            (x / 2.0 - h).abs() <= tol
        }
    };
    near(y.re, half.re) && near(y.im, half.im)
}

#[test]
fn test_bessel_amos_i_overflow_by_rounding() {
    // within the error of `f64::MAX` (Arb, halved: above it by 8.9e-12, 2.4e-12, 3.4e-12, and
    // 1.8e-12)
    let cases = [
        (32_767.75, c64(22_114.649_592_571_113, 0.0), c64(8.988_465_674_391_864e307, 0.0)),
        (32_767.75, c64(22_114.649_592_571_11, 0.0), c64(8.988_465_674_333_41e307, 0.0)),
        (
            32_766.999_999_9,
            c64(-22_114.152_585_700_04, 0.0),
            c64(-8.988_465_674_341_9e307, 2.823_831_274_836_541e301),
        ),
        (
            385.75,
            c64(716.044_300_663_177_6, 32_760.175_578_041_82),
            c64(4.098_878_142_447_121e307, 8.988_465_674_327_425e307),
        ),
    ];
    for (v, z, half) in cases {
        let i = xsf::bessel_i(v, z);
        assert!(is_near(i, half, v, z), "I({v}, {z}) = {i}");
    }
    // further below `f64::MAX`, the parts are finite (Arb)
    xsref::assert_cases(
        |(v, z)| xsf::bessel_i(v, z),
        1e-10,
        &[
            ((32_767.75, c64(22_114.649_592_571_088, 0.0)), c64(1.797_693_134_796_537_6e308, 0.0)),
            (
                (32_766.999_999_9, c64(-22_114.152_585_700_012, 0.0)),
                c64(-1.797_693_134_774_854e308, 5.647_662_549_379_259e301),
            ),
        ],
    );
}

#[test]
fn test_bessel_amos_overflow_by_rotation() {
    // one part overflows once rotated to z (Arb)
    let inf = f64::INFINITY;
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_i(v, z)),
        1e-12,
        &[
            ((4.25, c64(-714.1, -49.5)), [-2.744_727_787_941_251e306, -inf]),
            ((69.25, c64(-717.43, -0.75)), [-inf, 6.434_107_269_133_3e306]),
        ],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_j(v, z)),
        1e-12,
        &[
            ((4.25, c64(-49.5, 714.1)), [inf, -7.849_902_985_860_507e307]),
            ((69.25, c64(-1.17, 717.39)), [-inf, 6.608_834_223_121_121e305]),
        ],
    );
    // within the error of `f64::MAX` once rotated to z (Arb, halved: above it by 4.9e-12, with
    // parts below 0.913 f64::MAX before)
    let (v, z) = (32_767.75, c64(-22_114.530_640_552_63, 95.5));
    let i3 = xsf::bessel_i(v, z);
    let half = c64(-2.614_861_393_023_947e307, -8.988_465_674_355_52e307);
    assert!(is_near(i3, half, v, z), "{i3}");
}

#[test]
fn test_bessel_amos_k_overflow_by_continuation() {
    // within the error of `f64::MAX` by the continuation to Re z < 0 (Arb, halved: below it by
    // 2.2e-12), where the real part has the error of AMOS's phase, as further below `f64::MAX`
    let (v, z) = (673.851_921_288_337_3, c64(-716.234_998_021_642, 8_699.109_351_368_823));
    let k = xsf::bessel_k(v, z);
    let half = c64(8.863_697_362_548_706e306, 8.988_465_674_291_945e307);
    assert!(is_near(k, half, v, z), "{k}");
}

#[test]
fn test_bessel_amos_subnormal_order() {
    // Arb: besselj(-5e-324, 1e-200) = 1 + 4.6e-321, bessely(5e-324, 0.5 + 0.5j),
    // hankel1(1e-320, -1 + 1j), and besseli(-5e-324, 2)
    xsref::assert_cases(
        |(v, z)| xsf::bessel_j(v, z),
        1e-15,
        &[((-5e-324, c64(1e-200, 0.0)), c64(1.0, 0.0))],
    );
    xsref::assert_cases(
        |(v, z)| xsf::bessel_y(v, z),
        1e-15,
        &[((5e-324, c64(0.5, 0.5)), c64(-0.227_087_358_059_979_5, 0.614_350_253_501_374_8))],
    );
    xsref::assert_cases(
        |(v, z)| xsf::hankel_1(v, z),
        1e-15,
        &[((1e-320, c64(-1.0, 1.0)), c64(-0.227_449_894_802_294_76, -0.051_055_458_673_089_62))],
    );
    xsref::assert_cases(
        |(v, z)| xsf::bessel_i(v, z),
        1e-15,
        &[((-5e-324, c64(2.0, 0.0)), c64(2.279_585_302_336_067_3, 0.0))],
    );
    // Arb: besselk(-1e-310, 1)
    xsref::assert_cases(
        |(v, x)| xsf::bessel_k(v, x),
        1e-15,
        &[((-1e-310, 1.0), 0.421_024_438_240_708_33)],
    );
}

#[test]
fn test_bessel_amos_i_near_max() {
    // Arb: besseli(0, 713.9), besseli(1.5, 712 - 30j), besselj(0, 712j), bessely(0, -712j), and
    // besselk(0, -712 + 0.5j)
    xsref::assert_cases(
        |(v, z)| xsf::bessel_i(v, z),
        1e-13,
        &[
            ((0.0, c64(713.9, 0.0)), c64(1.648_155_186_695_137_8e308, 0.0)),
            ((1.5, c64(712.0, -30.0)), c64(3.288_042_717_302_672_6e306, 2.441_382_590_454_382e307)),
        ],
    );
    xsref::assert_cases(
        |(v, z)| xsf::bessel_j(v, z),
        1e-13,
        &[((0.0, c64(0.0, 712.0)), c64(2.468_411_057_762_752_4e307, 0.0))],
    );
    xsref::assert_cases(
        |(v, z)| xsf::bessel_y(v, z),
        1e-13,
        &[((0.0, c64(0.0, -712.0)), c64(-1.811_143_065_969_3e-311, -2.468_411_057_762_752_4e307))],
    );
    xsref::assert_cases(
        |(v, z)| xsf::bessel_k(v, z),
        1e-13,
        &[((0.0, c64(-712.0, 0.5)), c64(-3.715_430_308_432_895e307, -6.806_731_004_735_646e307))],
    );
    // Arb: besseli(0, 714.5) = 3.0e308
    assert_eq!(xsf::bessel_i(0.0, c64(714.5, 0.0)), c64(f64::INFINITY, 0.0));
}

#[test]
fn test_bessel_amos_large_order_near_overflow() {
    // Arb: besselk(100, 0.0627), besselk(86.25, -706), hankel1(86.25, -706j), bessely(100.25,
    // -706j), and besselj(-300.75, -760j)
    xsref::assert_cases(
        |(v, z)| xsf::bessel_k(v, z),
        1e-12,
        &[
            ((100.0, c64(0.0627, 0.0)), c64(1.109_723_622_584_384_7e306, 0.0)),
            ((86.25, c64(-706.0, 0.0)), c64(0.0, -9.972_378_534_887_147e302)),
        ],
    );
    xsref::assert_cases(
        |(v, z)| xsf::hankel_1(v, z),
        1e-12,
        &[(
            (86.25, c64(0.0, -706.0)),
            c64(-5.865_353_936_519_697e302, 2.429_509_148_624_880_3e302),
        )],
    );
    xsref::assert_cases(
        |(v, z)| xsf::bessel_y(v, z),
        1e-12,
        &[(
            (100.25, c64(0.0, -706.0)),
            c64(-1.919_476_381_292_648_6e301, -4.634_025_912_371_543e301),
        )],
    );
    xsref::assert_cases(
        |(v, z)| xsf::bessel_j(v, z),
        1e-12,
        &[((-300.75, c64(0.0, -760.0)), c64(1.863_353_773_515_49e302, 4.498_533_951_520_18e302))],
    );
}

#[test]
fn test_bessel_amos_huge_z() {
    // up to `|z| = 0.5 / eps`, but the phase is only accurate to about `eps |z|` (Arb)
    let y = |(v, z)| xsf::bessel_y(v, z);
    xsref::assert_cases(
        y,
        1e-5,
        &[((86.5, c64(1e10, 10.0)), c64(0.076_723_556_342_248_09, 0.042_838_532_018_034_78))],
    );
    xsref::assert_cases(
        |(v, z)| xsf::hankel_2(v, z).norm(),
        1e-12,
        &[((86.5, c64(1e15, 700.0)), 2.559_041_882_177_221e296)],
    );
    // Arb: bessely(-86.5, 1e15 + 10j) = sin(86.5 pi) besselj(86.5, 1e15 + 10j)
    xsref::assert_cases(
        y,
        1e-13,
        &[((-86.5, c64(1e15, 10.0)), c64(-2.384_955_233_412_051_6e-4, 1.426_054_857_376_210_6e-4))],
    );
}

#[test]
fn test_bessel_amos_continuation_phase_near_axes() {
    // scipy/xsf#516; Arb: besselk(0, -1 + 1e9j) exp(-1 + 1e9j), hankel1(0, 1e15 - 1j)
    // exp(-1j (1e15 - 1j)), hankel2(0.25, -1e15) exp(-1e15j), and bessely(0.25, -1e15)
    xsref::assert_cases(
        |(v, z)| xsf::bessel_ke(v, z),
        1e-13,
        &[((0.0, c64(-1.0, 1e9)), c64(2.802_495_607_148_028_4e-5, -2.802_495_609_249_900_3e-5))],
    );
    xsref::assert_cases(
        |(v, z)| xsf::hankel_1e(v, z),
        1e-13,
        &[((0.0, c64(1e15, -1.0)), c64(1.784_124_116_152_772e-8, -1.784_124_116_152_770_6e-8))],
    );
    xsref::assert_cases(
        |(v, z)| xsf::hankel_2e(v, z),
        1e-13,
        &[((0.25, c64(-1e15, 0.0)), c64(-1.219_246_593_649_027_8e-8, -1.322_834_043_959_198_8e-8))],
    );
    xsref::assert_cases(
        |(v, z)| xsf::bessel_ye(v, z),
        1e-13,
        &[((0.25, c64(-1e15, 0.0)), c64(1.431_895_141_248_916e-8, 6.967_430_772_425_719e-9))],
    );
}

xsref::tests! {
    test_bessel_k_c64: "cyl_bessel_k", "d_cd-cd", |x| xsf::bessel_k(x[0], c64(x[1], x[2]));
    test_bessel_ke_f64: "cyl_bessel_ke", "d_d-d", |x| xsf::bessel_ke(x[0], x[1]);
    test_bessel_ke_c64: "cyl_bessel_ke", "d_cd-cd", |x| xsf::bessel_ke(x[0], c64(x[1], x[2]));

    // Hankel
    test_hankel_1_c64: "cyl_hankel_1", "d_cd-cd", |x| xsf::hankel_1(x[0], c64(x[1], x[2]));
    test_hankel_1e_c64: "cyl_hankel_1e", "d_cd-cd", |x| xsf::hankel_1e(x[0], c64(x[1], x[2]));
    test_hankel_2_c64: "cyl_hankel_2", "d_cd-cd", |x| xsf::hankel_2(x[0], c64(x[1], x[2]));
    test_hankel_2e_c64: "cyl_hankel_2e", "d_cd-cd", |x| xsf::hankel_2e(x[0], c64(x[1], x[2]));
}

#[test]
fn test_hankel_scaled_normal_imaginary_axis_components() {
    // Arb from the real I and K projections at the exact inputs.
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_2e(v, z)),
        5e-13,
        &[
            ((5.0, c64(0.0, 0.1)), [22_106_016.678_818_2, 4.714_658_859_156_428e-9]),
            ((1000.0, c64(0.0, 620.0)), [5.119_524_193_643_601e-306, 3.154_003_271_594_677_5e-237]),
        ],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_1e(v, z)),
        5e-13,
        &[
            ((-5.0, c64(-0.0, -0.1)), [-22_106_016.678_818_2, 4.714_658_859_156_428e-9]),
            (
                (-1000.0, c64(-0.0, -620.0)),
                [5.119_524_193_643_601e-306, -3.154_003_271_594_677_5e-237],
            ),
        ],
    );
}

#[test]
fn test_hankel_scaled_integer_imaginary_axis() {
    // Arb from the real I and K projections at the exact inputs.
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_2e(v, z)),
        5e-13,
        &[
            ((999.0, c64(0.0, 446.75)), [-0.158_218_832_840_111_5, -0.0]),
            ((1000.0, c64(0.0, 446.75)), [0.0, 0.741_397_822_053_917_6]),
            ((-1001.0, c64(0.0, 446.75)), [-3.477_291_343_434_034_7, -0.0]),
        ],
    );
    xsref::assert_cases(
        |(v, z)| re_im(xsf::hankel_1e(v, z)),
        5e-13,
        &[
            ((999.0, c64(-0.0, -446.75)), [-0.158_218_832_840_111_5, 0.0]),
            ((1000.0, c64(-0.0, -446.75)), [0.0, -0.741_397_822_053_917_6]),
            ((-1001.0, c64(-0.0, -446.75)), [-3.477_291_343_434_034_7, 0.0]),
        ],
    );

    // Arb rounds the real projection to 41 multiples of the least subnormal.
    let re = xsf::hankel_2e(1000.0, c64(0.0, 580.0)).re;
    assert!(re.is_nan() || re.to_bits() == 41);
}

#[test]
fn test_hankel_positive_axis_overflow_recovery() {
    for (v, x, j, y) in [
        (10.0, 1e-30, 2.691_144_455_467_36e-310, -1.182_804_904_943_348_4e308),
        (-10.0, 1e-30, 2.691_144_455_467_36e-310, -1.182_804_904_943_348_4e308),
        (-9.0, 3e-34, -1.059_395_926_339_3e-310, f64::INFINITY),
    ] {
        for im in [0.0, -0.0] {
            let z = c64(x, im);
            for (h, expected_im) in [(xsf::hankel_1(v, z), y), (xsf::hankel_2(v, z), -y)] {
                xsref::assert_close(h.re, j, 5e-13, (v, z));
                xsref::assert_close(h.im, expected_im, 7.2 * f64::EPSILON, (v, z));
            }
        }
    }

    let h = |(v, z)| [xsf::hankel_1(v, z), xsf::hankel_2(v, z)];
    for im in [0.0, -0.0] {
        // The next order above 2 and adjacent arguments near the overflow boundary.
        let v = 2.000_000_000_000_000_4;
        xsref::assert_nan(
            h,
            &[(v, c64(8.415_836_302_186_89e-155, im)), (v, c64(8.415_836_302_186_891e-155, im))],
        );
        // At these inputs the scalar J rounds to the wrong zero or subnormal value.
        xsref::assert_nan(
            h,
            &[
                (-4.0, c64(5.561_119_111_738_597e-81, im)),
                (121.985_541_617_449_4, c64(0.205_105_923_264_596_23, im)),
                (27.664_275_283_543_983, c64(4.663_746_669_313_24e-11, im)),
            ],
        );
    }
}

#[test]
fn test_hankel_finite_real_axis_small_components() {
    type Hankel = fn(f64, Complex64) -> Complex64;
    let (h1, h2): (Hankel, Hankel) = (xsf::hankel_1, xsf::hankel_2);
    // Arb J_v(x) and Y_v(x), with the integer-order signs on the upper lip.
    for (v, x, j, triple_j, y, parity) in [
        (
            2.0,
            2.435_883_882_567_585e-154,
            7.416_912_861_690_665e-309,
            2.225_073_858_507_199_4e-308,
            -2.145_838_114_317_773e307,
            1.0,
        ),
        (
            3.0,
            2.0_f64.powi(-340),
            1.854_228_215_422_666e-309,
            5.562_684_646_268_003e-309,
            -5.722_234_971_514_057e307,
            -1.0,
        ),
    ] {
        for im in [0.0, -0.0] {
            let z = c64(x, im);
            let cut = c64(-x, im);
            for (h, v, z, re, im) in [
                (h1, v, z, j, y),
                (h2, v, z, j, -y),
                (h1, v, cut, -parity * j, parity * y),
                (h1, -v, z, parity * j, parity * y),
                (h2, -v, z, parity * j, -parity * y),
                (h1, -v, cut, -j, y),
            ] {
                let h = h(v, z);
                xsref::assert_close(h.re, re, 0.0, (v, z));
                xsref::assert_close(h.im, im, 7.2 * f64::EPSILON, (v, z));
            }
            for (h, v, z, re, im) in
                [(h2, v, cut, parity * triple_j, -parity * y), (h2, -v, cut, triple_j, -y)]
            {
                let h = h(v, z);
                xsref::assert_close_atol(h.re, re, 0.0, DENORM_MIN, (v, z));
                xsref::assert_close(h.im, im, 7.2 * f64::EPSILON, (v, z));
            }
        }
    }
}

#[test]
fn test_hankel_integer_real_axis_below_turning_point() {
    // Arb Re H1, Im H1 = -Im H2, and Re H2
    xsref::assert_cases(
        |(v, x)| re_im(xsf::hankel_1(v, c64(x, 0.0))),
        5.4 * f64::EPSILON,
        &[
            ((5.0, 1.0), [2.497_577_302_112_344_4e-4, -260.405_866_625_812_2]),
            ((7.0, -3.5), [6.743_000_315_638_399e-3, 7.848_865_619_868_793]),
            ((60.0, 30.0), [9.807_557_643_128_625e-14, -6.246_625_104_472_867_6e10]),
            ((100.0, 80.0), [4.606_553_064_823_477e-6, -1_152.590_518_569_850_5]),
            // subnormal J
            (
                (40.0, 5.771_930_888_991_642e-7),
                [3.162_277_660_168_2e-310, -2.516_460_605_224_502e307],
            ),
            (
                (10.0, 1.076_480_826_656_933e-30),
                [5.623_413_251_903_1e-310, -5.660_439_166_125_061e307],
            ),
            // subnormal J at a small order
            (
                (9.0, -5.041_445_768_569_864e-34),
                [1.132_303_642_210_289_4e-308, 3.123_523_038_616_515e306],
            ),
        ],
    );
    xsref::assert_cases(
        |(v, x)| re_im(xsf::hankel_2(v, c64(x, 0.0))),
        5.4 * f64::EPSILON,
        &[
            ((5.0, 1.0), [2.497_577_302_112_344_4e-4, 260.405_866_625_812_2]),
            ((7.0, -3.5), [-2.022_900_094_691_519_6e-2, -7.848_865_619_868_793]),
            ((60.0, 30.0), [9.807_557_643_128_625e-14, 6.246_625_104_472_867_6e10]),
            ((100.0, 80.0), [4.606_553_064_823_477e-6, 1_152.590_518_569_850_5]),
            // subnormal J
            (
                (40.0, 5.771_930_888_991_642e-7),
                [3.162_277_660_168_2e-310, 2.516_460_605_224_502e307],
            ),
            (
                (10.0, 1.076_480_826_656_933e-30),
                [5.623_413_251_903_1e-310, 5.660_439_166_125_061e307],
            ),
            // subnormal J at a small order
            (
                (9.0, -5.041_445_768_569_864e-34),
                [-3.396_910_926_630_868e-308, -3.123_523_038_616_515e306],
            ),
        ],
    );
}

#[test]
fn test_unscaled_hankel_upper_cut_overflow() {
    let large = 1.182_804_904_943_348_4e308;
    let small_h1: f64 = -2.691_144_455_467_36e-310;
    let small_h2: f64 = 8.073_433_366_402_14e-310;

    for zero in [0.0, -0.0] {
        for v in [10.0, -10.0] {
            let z = c64(-1e-30, zero);
            let h1 = xsf::hankel_1(v, z);
            let h2 = xsf::hankel_2(v, z);
            xsref::assert_close(h1.re, small_h1, 0.0, (v, z));
            xsref::assert_close(h2.re, small_h2, 0.0, (v, z));
            xsref::assert_close(h1.im, -large, 7.2 * f64::EPSILON, (v, z));
            xsref::assert_close(h2.im, large, 7.2 * f64::EPSILON, (v, z));
        }
    }
}

#[test]
fn test_unscaled_hankel_large_order_overflow() {
    let v = 31_622_776_601.683_792;
    let inf = f64::INFINITY;
    for zero in [0.0, -0.0] {
        let (z, cut) = (c64(10.0, zero), c64(-10.0, zero));
        xsref::assert_cases(
            |(v, z)| xsf::hankel_1(v, z),
            0.0,
            &[
                ((v, z), c64(0.0, -inf)),
                ((-v, z), c64(-inf, -inf)),
                ((v, cut), c64(inf, -inf)),
                ((-v, cut), c64(-0.0, -inf)),
            ],
        );
        xsref::assert_cases(
            |(v, z)| xsf::hankel_2(v, z),
            0.0,
            &[
                ((v, z), c64(0.0, inf)),
                ((-v, z), c64(-inf, inf)),
                ((v, cut), c64(-inf, inf)),
                ((-v, cut), c64(-inf, -inf)),
            ],
        );
    }
}

#[test]
fn test_hankel_damped_normal_near_underflow() {
    // Arb: H = ±(2 / (πi)) e^(∓iπv/2) K_v(∓iz) (DLMF 10.27.8)
    let tol = 5e-14;
    xsref::assert_cases(
        |(v, z)| xsf::hankel_1(v, z),
        tol,
        &[
            ((1.0, c64(0.0, 698.0)), c64(-2.201_390_759_570_312_2e-305, -0.0)),
            ((-2.5, c64(-20.0, 705.0)), c64(7.422_731_304_965_41e-309, 1.861_940_351_509_424e-308)),
            // H underflows and e^(-iz) H overflows
            ((2000.0, c64(0.0, 2000.0)), c64(0.0, 0.0)),
        ],
    );
    xsref::assert_cases(
        |(v, z)| xsf::hankel_2(v, z),
        tol,
        &[(
            (2.7, c64(3.0, -702.0)),
            c64(-3.818_217_515_998_863e-307, 1.315_537_038_144_139_5e-307),
        )],
    );
    xsref::assert_cases(
        |(v, z)| xsf::hankel_1_prime(v, z, 1),
        tol,
        &[(
            (30.0, c64(100.0, 698.5)),
            c64(-2.329_099_188_814_785_6e-305, 9.015_644_599_962_815e-306),
        )],
    );
    xsref::assert_cases(
        |(v, z)| xsf::hankel_2_prime(v, z, 2),
        tol,
        &[(
            (80.0, c64(-0.5, -702.5)),
            c64(1.125_128_533_832_247_8e-305, -2.042_016_924_709_441_5e-305),
        )],
    );
}

// Bessel zeros

/// Based on `scipy.special.tests.test_basic.TestBessel.test_jnyn_zeros`
#[test]
fn test_bessel_zeros() {
    let zeros = xsf::bessel_zeros::<5>(1);
    let expected = [
        [3.83171, 7.01559, 10.17347, 13.32369, 16.47063],
        [1.84118, 5.33144, 8.53632, 11.70600, 14.86359],
        [2.19714, 5.42968, 8.59601, 11.74915, 14.89744],
        [3.68302, 6.94150, 10.12340, 13.28576, 16.44006],
    ];
    for (i, (actual, expected)) in zeros.into_iter().zip(expected).enumerate() {
        xsref::assert_close_atol(actual, expected, 0.0, 1.5e-5, (5, 1, i));
    }
}

#[test]
fn test_bessel_zeros_above_300() {
    // The 100th zeros of J0, J0', Y0 and Y0', by Newton's method in Arb
    let expected = [
        313.374_266_077_527_84,
        314.943_472_837_767_16,
        311.803_471_760_187_15,
        313.372_670_542_635_93,
    ];
    for (zeros, expected) in xsf::bessel_zeros::<100>(0).into_iter().zip(expected) {
        xsref::assert_close(zeros[99], expected, f64::EPSILON, 100);
    }
}

#[test]
fn test_bessel_zeros_real_order() {
    // Arb Newton roots, indexed by sign changes and interlacing.
    for (v, expected) in [
        (
            7.25,
            [
                [11.372_042_254_162_074, 15.126_739_868_269_928, 18.605_794_513_173_464],
                [8.845_823_544_510_43, 13.229_405_322_521_001, 16.841_970_033_806_476],
                [9.188_945_499_051_786, 13.304_586_527_702_567, 16.886_333_684_475_22],
                [11.250_791_489_404_782, 15.071_340_594_947_99, 18.568_513_114_898_27],
            ],
        ),
        (
            9_999.75,
            [
                [10_039.778_695_719_738, 10_069.798_955_068_627, 10_094.416_779_714_004],
                [10_017.174_329_214_024, 10_055.383_677_933_769, 10_082.374_422_579_342],
                [10_019.832_132_239_585, 10_055.778_301_100_044, 10_082.558_458_319_945],
                [10_039.027_665_551_4, 10_069.543_477_045_885, 10_094.275_320_410_157],
            ],
        ),
        (
            1e8,
            [
                [100_000_861.368_360_6, 100_001_506.020_255_94, 100_002_033.804_038_6],
                [100_000_375.326_695_98, 100_001_196.650_432_97, 100_001_775.749_135_5],
                [100_000_432.400_209_19, 100_001_205.085_432_93, 100_001_779.668_538_6],
                [100_000_845.280_831_43, 100_001_500.569_853_13, 100_002_030.796_273_11],
            ],
        ),
    ] {
        for (zeros, expected) in xsf::bessel_zeros::<3>(v).into_iter().zip(expected) {
            xsref::assert_close(zeros, expected, 4e-15, v);
        }
    }
}

#[test]
fn test_bessel_zeros_first_j_prime() {
    // Arb roots for v = 0 and v = 1e-16 at the exact f64 inputs.
    xsref::assert_cases(
        |v| xsf::bessel_zeros::<1>(v)[1],
        4e-15,
        &[(0.0, [3.831_705_970_207_512_5]), (1e-16, [1.414_213_562_373_095e-8])],
    );
}

#[test]
fn test_bessel_zeros_invalid_real_order() {
    for v in [-0.5, f64::NAN, f64::NEG_INFINITY, f64::INFINITY, f64::MAX] {
        assert!(
            xsf::bessel_zeros::<3>(v)
                .into_iter()
                .flatten()
                .all(f64::is_nan)
        );
    }
}

#[test]
#[should_panic(expected = "N must be at most 1200")]
fn test_bessel_zeros_n1201() {
    let _ = xsf::bessel_zeros::<1201>(0.0);
}

xsref::tests! {
    // Bessel integrals
    test_it1j0y0: "it1j0y0", "d-d_d", |x| xsf::it1j0y0(x[0]);
}

#[test]
fn test_it2j0y0_zero() {
    for x in [0.0, -0.0] {
        assert_eq!(xsf::it2j0y0(x), (0.0, f64::NEG_INFINITY));
    }
}

#[test]
fn test_it2j0y0() {
    // This xsref table contains incorrect values for the 4th integral,
    // see https://github.com/scipy/xsref/issues/10.
    // So we instead use values that were verified using a Wolfram notebook.
    xsref::assert_cases(
        xsf::it2j0y0,
        1e-7,
        &[
            (-1.0, (0.121_165_246_995_068_71, f64::NAN)),
            (10.0, (2.177_866_420_093_336, -0.022_987_933_564_659_65)),
            (-10.0, (2.177_866_420_093_336, f64::NAN)),
            (1.0, (0.121_165_246_995_068_71, 0.395_272_901_699_293_2)),
            (0.2, (0.004_993_754_627_460_185, -0.434_230_670_112_316_34)),
        ],
    );
}

#[test]
fn test_itj0y0_mid_x() {
    // the Neumann series for 0.5 <= x < 40, unlike in xsf (scipy/xsf#446) (mpmath)
    xsref::assert_close(xsf::it1j0y0(18.1).1, -0.000_306_924_251_694_864_96, 9e-12, 18.1);
    xsref::assert_close(xsf::it1j0y0(19.63).1, -0.179_595_167_019_751_2, 1e-14, 19.63);
    xsref::assert_close(xsf::it1j0y0(19.92).0, 1.044_817_073_262_731_5, 1e-15, 19.92);
    xsref::assert_close(xsf::it2j0y0(20.0).0, 2.877_310_607_840_809_7, 1e-15, 20.0);
    xsref::assert_close(xsf::it2j0y0(21.28).1, 9.723_256_856_027_431e-6, 1e-10, 21.28);
}

#[test]
fn test_itj0y0_large_x() {
    // the asymptotic expansions (Arb `hypgeom` for the J0 integrals, mpmath for the Y0 integrals)
    xsref::assert_cases(
        xsf::it1j0y0,
        1e-14,
        &[(50.0, (0.901_412_122_581_834_6, -0.054_814_071_000_063_49))],
    );
    xsref::assert_cases(
        xsf::it2j0y0,
        2e-15,
        &[(50.0, (3.798_083_133_972_358, 0.001_055_904_063_053_412_8))],
    );
}

xsref::tests! {
    test_it1i0k0: "it1i0k0", "d-d_d", |x| xsf::it1i0k0(x[0]);
    test_it2i0k0: "it2i0k0", "d-d_d", |x| xsf::it2i0k0(x[0]);
}

#[test]
fn test_it2i0k0_zero() {
    for x in [0.0, -0.0] {
        assert_eq!(xsf::it2i0k0(x), (0.0, f64::INFINITY));
    }
}

#[test]
fn test_it2i0k0_series() {
    // Arb, x^2 / 8 * 2F3(1, 1; 2, 2, 2; x^2 / 4)
    xsref::assert_cases(
        |x| xsf::it2i0k0(x).0,
        1e-15,
        &[
            (1e-150, 1.25e-301),
            (22.125, 16_874_127.227_452_878),
            (-27.125, 1_815_584_041.749_440_2),
            (36.6875, 16_126_827_739_203.926),
        ],
    );
}

#[test]
fn test_iti0k0_series_near_40() {
    // the power series up to x = 40 (mpmath: `x * hyp1f2(1/2, 1, 3/2, x^2 / 4)` and
    // `x^2 / 8 * hyp2f3(1, 1, 2, 2, 2, x^2 / 4)`)
    xsref::assert_cases(
        |x| xsf::it1i0k0(x).0,
        1e-14,
        &[
            (35.5, 178_319_243_668_161.0),
            (39.25, 7_197_960_272_196_551.0),
            (39.75, 11_790_021_865_325_739.0),
        ],
    );
    xsref::assert_cases(
        |x| xsf::it2i0k0(x).0,
        1e-14,
        &[
            (35.5, 5_175_762_522_389.534),
            (39.25, 188_389_991_318_682.9),
            (39.75, 304_585_988_297_001.7),
        ],
    );
}

#[test]
fn test_iti0k0_large_x() {
    // unlike in xsf: quadrature and more asymptotic terms (mpmath)
    let it1i0k0 = |x| xsf::it1i0k0(x).0;
    xsref::assert_cases(
        it1i0k0,
        9e-13,
        &[(20.0, 44_758_598.913_855_75), (30.0, 795_538_858_184.723_6)],
    );
    xsref::assert_cases(
        it1i0k0,
        1e-14,
        &[
            (40.0, 1.508_971_508_271_920_2e16),
            // unlike in xsf: no premature overflow (Arb)
            (710.0, 3.347_696_257_061_246e306),
        ],
    );
    xsref::assert_cases(
        |x| xsf::it2i0k0(x).0,
        1e-14,
        &[
            (40.0, 387_326_525_512_364.4),
            // unlike in xsf: no premature overflow (Arb)
            (709.781, 3.794_826_262_948_049e303),
            (720.0, 1.018_405_736_758_790_1e308),
        ],
    );
    xsref::assert_cases(
        |x| xsf::it2i0k0(x).1,
        1e-14,
        &[
            (12.014_948_790_755_168, 1.616_101_465_331_337_3e-7),
            (13.5, 3.110_087_578_320_996e-8),
            (1.0625, 0.184_084_183_639_630_33),
            (30.0, 6.780_268_362_546_424e-16),
            (39.5, 3.399_304_068_768_309e-20),
            (40.0, 2.024_204_614_539_913_3e-20),
            (100.0, 4.588_521_432_774_676e-47),
        ],
    );
}

#[test]
fn test_iti0k0_small_x() {
    // the power series (Arb `hypgeom` for the I0 integral, mpmath for the K0 integral)
    xsref::assert_cases(
        xsf::it1i0k0,
        1e-15,
        &[(0.25, (0.251_305_138_878_443_63, 0.629_258_389_175_005_4))],
    );
}

#[test]
fn test_itk0_mid_x() {
    // unlike in xsf: pi/2 minus the trapezoidal rule on int_x^inf K0 (mpmath)
    xsref::assert_cases(
        |x| xsf::it1i0k0(x).1,
        1e-15,
        &[
            (1.0, 1.242_509_848_623_778_2),
            (4.0, 1.560_649_570_605_174_2),
            (11.4, 1.570_792_372_273_874_1),
            (12.0, 1.570_794_206_646_576_8),
            (13.0, 1.570_795_574_915_093_5),
        ],
    );
}

#[test]
fn test_bessel_j_negative_order_near_overflow() {
    // AMOS overflows here, and unlike in xsf, cephes `jv` doesn't compute `(x/2)^v / Gamma(v + 1)`
    // as `exp(v ln(x/2) - lgam(v + 1))`, which loses ~|v ln(x/2)| eps (Arb)
    xsref::assert_cases(
        |(v, x)| xsf::bessel_j(v, x),
        1e-15,
        &[
            ((-106.25, 0.097), 3.405_745_826_291_524e307),
            ((-148.25, 0.9), 3.498_014_073_972_006e307),
            ((-150.25, 0.97), 4.953_096_151_443_244e307),
            ((-144.75, 0.78), 5.631_648_726_887_811e307),
        ],
    );
}

xsref::tests! {
    test_besselpoly: "besselpoly", "d_d_d-d", |x| xsf::besselpoly(x[0], x[1], x[2]);
}

fn besselpoly((a, lambda, v): (f64, f64, f64)) -> f64 {
    xsf::besselpoly(a, lambda, v)
}

#[test]
fn test_besselpoly_large_a() {
    // mpmath: `r_besselpoly` in tools/accuracy/specs.py
    xsref::assert_cases(
        besselpoly,
        1e-14,
        &[
            ((7.0, 0.0, 0.0), 0.080_048_416_665_887_81),
            ((9.5, 6.5, 1.5), -0.004_626_673_452_494_62),
            ((10.0, 2.0, -3.0), -0.008_181_711_690_050_824),
            ((30.0, 1.0, 0.5), 0.001_769_720_528_262_000_3),
            ((200.0, 0.5, 5.0), 0.000_376_502_079_621_611_3),
            ((10.25, 0.0, 19.5), 0.025_066_068_951_650_52),
        ],
    );
}

#[test]
fn test_besselpoly_a_from_500() {
    // Regression test: the Neumann series was limited to a < 500 (its recurrence overflowed from
    // about a = 800), so the cancelling power series returned about -1e307 from a = 500 on.
    xsref::assert_cases(
        besselpoly,
        5e-14,
        &[
            ((500.0, 0.0, 0.0), 0.001_004_703_520_567_026_8),
            ((1000.0, 1.5, 200.5), 8.256_808_475_841_833e-6),
        ],
    );
}

#[test]
fn test_besselpoly_large_order() {
    // mpmath: `a**v / gamma(v + 1) / (l + v + 1) * hyp1f2((l + v + 1) / 2, (l + v + 3) / 2, v + 1,
    // -a**2)`
    xsref::assert_cases(
        besselpoly,
        9e-13,
        &[
            ((92.0, 4.0, 390.5), 3.275_700_191_214_943e-90),
            ((64.0, 0.0, 262.5), 1.460_944_853_450_890_9e-58),
            ((41.0, -1.0, 398.5), 2.303_483_041_345_722_4e-227),
            ((42.23, 0.0, 484.0), 3.238_013_225_871_64e-309),
            ((43.75, 0.0, 490.0), 3.625_046_885_527_423_5e-308),
        ],
    );
}

#[test]
fn test_besselpoly_large_order_neumann() {
    // Arb: `a**v / ((l + v + 1) * gamma(v + 1)) * 1F2((l + v + 1) / 2; v + 1, (l + v + 3) / 2;
    // -a**2)`
    xsref::assert_cases(
        besselpoly,
        1e-14,
        &[
            ((300.0, 1.5, 550.5), 0.001_480_916_724_602_064_6),
            ((300.0, 1.5, 550.0), 0.001_522_072_348_009_400_8),
            ((250.0, 0.5, 500.5), 0.000_606_413_041_921_068_5),
            ((300.0, 1.5, 498.0), 0.001_390_267_012_648_715_1),
            ((400.0, 1.5, 1100.5), 1.615_097_268_034_605_3e-79),
            ((150.0, 7.5, 430.5), 2.127_987_695_255_734_8e-39),
            ((500.0, 1.5, 550.5), 0.000_439_523_580_746_310_73),
            ((500.0, 1.5, 1375.5), 3.899_470_768_808_163_5e-98),
        ],
    );
}

#[test]
fn test_besselpoly_small_a() {
    // unlike in xsf, `a^v` isn't `exp(v ln(a))`, which loses ~|v ln(a)| eps (Arb)
    xsref::assert_cases(
        besselpoly,
        1e-15,
        &[
            ((0.001, 0.0, 60.5), 7.928_208_231_877_119e-267),
            ((1e-5, 2.0, 25.5), 1.409_647_783_394_057_2e-155),
            ((0.001, 0.0, -40.5), -3.277_260_630_252_027e166),
            ((0.001, 3.0, -50.25), -4.418_299_195_223_619e211),
        ],
    );
}

#[test]
fn test_besselpoly_gamma_overflow() {
    // `gamma(v + 1)` overflows for v > 171, outside the Neumann series (v >= a^2 - 1); mpmath:
    // `a**v / gamma(v + 1) / (l + v + 1) * hyp1f2((l + v + 1) / 2, (l + v + 3) / 2, v + 1, -a**2)`
    xsref::assert_cases(
        besselpoly,
        1e-12,
        &[
            ((12.3149, 8.9376, 192.1873), 8.809_530_109_564_947e-151),
            ((8.0, 1.0, 175.5), 8.200_286_437_680_841e-164),
            ((15.0, 0.0, 300.0), 3.468_324_551_656_663_7e-265),
            ((5.0, -0.5, 210.25), 9.512_379_993_975_827e-255),
        ],
    );
    // `a^v` overflows, but `lambda` is infinite
    assert_eq!(xsf::besselpoly(1e-29, f64::INFINITY, -10.5), 0.0);
}

#[test]
fn test_besselpoly_odd_nu_large() {
    // `static_cast<int>(nu)` is UB in xsf for `|nu| >= 2^31`; this `nu` is odd
    let r = xsf::besselpoly(0.5, 0.0, -2_147_483_649.0);
    assert!(r == 0.0 && r.is_sign_negative(), "{r}");
}

#[test]
fn test_besselpoly_negative_a_upstream() {
    xsref::assert_cases(
        besselpoly,
        1e-14,
        &[
            ((-2.0, 0.0, 1.0), -0.349_287_452_465_961_8),
            ((-7.0, 0.0, 0.0), 0.080_048_416_665_887_81),
        ],
    );
}

#[test]
fn test_besselpoly_negative_a_and_poles() {
    // mpmath: `quad(lambda t: t**l * besselj(v, 2 * a * t), [0, 0.5, 1])`
    xsref::assert_cases(
        besselpoly,
        1e-14,
        &[
            ((-1.0, -1.0, -1.0), 0.849_045_485_440_153_2),
            ((-2.5, 0.5, 2.0), 0.205_682_344_823_084_3),
            ((-3.0, 1.0, 3.0), -0.145_444_613_310_487_95),
            ((-1.5, 0.0, -2.0), 0.236_483_111_652_664_03),
            ((-0.5, 2.0, -1.0), 0.114_903_484_931_900_48),
        ],
    );
    xsref::assert_nan(besselpoly, &[(-1.0, 0.0, 0.5)]);

    // lambda + |v| + 1 is a non-positive even integer: the integral diverges
    xsref::assert_cases(
        besselpoly,
        0.0,
        &[
            ((10.0, -10.0, 1.0), f64::INFINITY),
            ((1.0, -10.0, 1.0), f64::INFINITY),
            ((1.0, -10.0, -1.0), f64::NEG_INFINITY),
            ((10.0, -10.0, -1.0), f64::NEG_INFINITY),
            ((-1.0, -10.0, 1.0), f64::NEG_INFINITY),
            ((2.0, -1.0, 0.0), f64::INFINITY),
        ],
    );
    // lambda + 1 rounds to an even integer, but is not a pole; reference value from mpmath
    xsref::assert_cases(
        besselpoly,
        1e-15,
        &[((1.0, -18_014_398_509_481_984.0, 0.0), -1.242_843_490_019_327_6e-17)],
    );
    assert_eq!(xsf::besselpoly(1.0, -4_503_599_627_370_499.0, 0.0), f64::INFINITY);
}

// Riccati-Bessel

/// Based on `scipy.special.tests.test_basic.TestRiccati.test_riccati_jn`
#[test]
fn test_riccati_j() {
    // N, x = 2, 0.2
    const N: usize = 2;
    let x: f64 = 0.2;
    // S = np.empty((N, N))
    let mut s = [[0.0; N], [0.0; N]];
    // for n in range(N):
    for n in 0..N {
        // j = special.spherical_jn(n, x)
        let j = xsf::sph_bessel_j(n.try_into().unwrap(), x);
        // jp = special.spherical_jn(n, x, derivative=True)
        let jp = xsf::sph_bessel_j_prime(n.try_into().unwrap(), x);
        // S[0,n] = x*j
        s[0][n] = x * j;
        // S[1,n] = x*jp + j
        s[1][n] = x * jp + j;
    }

    // assert_allclose(S, special.riccati_jn(n, x), atol=1.5e-8, rtol=0)
    let (jn, jnp) = xsf::riccati_j::<N>(x);
    xsref::assert_close_atol(s[0], jn, 0.0, 1.5e-8, (N, x));
    xsref::assert_close_atol(s[1], jnp, 0.0, 1.5e-8, (N, x));
}

/// Based on `scipy.special.tests.test_basic.TestRiccati.test_riccati_yn`
#[test]
fn test_riccati_y() {
    // N, x = 2, 0.2
    const N: usize = 2;
    let x: f64 = 0.2;
    // S = np.empty((N, N))
    let mut c = [[0.0; N], [0.0; N]];
    // for n in range(N):
    for n in 0..N {
        // j = special.spherical_jn(n, x)
        let j = xsf::sph_bessel_y(n.try_into().unwrap(), x);
        // jp = special.spherical_jn(n, x, derivative=True)
        let jp = xsf::sph_bessel_y_prime(n.try_into().unwrap(), x);
        // S[0,n] = x*j
        c[0][n] = x * j;
        // S[1,n] = x*jp + j
        c[1][n] = x * jp + j;
    }

    // assert_allclose(S, special.riccati_jn(n, x), atol=1.5e-8, rtol=0)
    let (yn, ynp) = xsf::riccati_y::<N>(x);
    xsref::assert_close_atol(c[0], yn, 0.0, 1.5e-8, (N, x));
    xsref::assert_close_atol(c[1], ynp, 0.0, 1.5e-8, (N, x));
}

#[test]
fn test_riccati_n1() {
    // computed with N = 2, since `rctj` writes at least 2 terms
    let (j, jp) = xsf::riccati_j::<2>(0.2);
    assert_eq!(xsf::riccati_j::<1>(0.2), ([j[0]], [jp[0]]));
    let (y, yp) = xsf::riccati_y::<2>(0.2);
    assert_eq!(xsf::riccati_y::<1>(0.2), ([y[0]], [yp[0]]));
}

#[test]
fn test_riccati_j_all_orders() {
    fn check<const N: usize>(x: f64, k: usize, expected: [f64; 2]) {
        let (rj, dj) = xsf::riccati_j::<N>(x);
        xsref::assert_close([rj[k], dj[k]], expected, 1e-12, (N, x, k));
    }

    // Arb; 0 in xsf for `|x| < 1e-100`, and `rj[1]`
    // cancels for `N = 2`
    let (rj, dj) = xsf::riccati_j::<201>(10.0);
    xsref::assert_close(
        [rj[200], dj[200]],
        [4.359_433_049_621_081e-236, 8.751_636_342_177_128e-235],
        1e-14,
        10.0,
    );
    let (rj, dj) = xsf::riccati_j::<5>(1e-150);
    xsref::assert_close(
        [rj[0], rj[1], rj[2], dj[0], dj[1], dj[2]],
        [1e-150, 3.333_333_333_333_333e-301, 0.0, 1.0, 6.666_666_666_666_667e-151, 2e-301],
        1e-15,
        1e-150,
    );
    assert_eq!(rj[3..], [0.0; 2]);
    assert_eq!(dj[3..], [0.0; 2]);
    let (rj, dj) = xsf::riccati_j::<5>(-1e-150);
    assert_eq!(rj[4].to_bits(), (-0.0_f64).to_bits());
    assert_eq!(dj[3].to_bits(), (-0.0_f64).to_bits());
    let (rj, dj) = xsf::riccati_j::<2>(1e-5);
    xsref::assert_close(
        [rj[1], dj[1]],
        [3.333_333_333_300_000_5e-11, 6.666_666_666_533_334e-6],
        1e-15,
        1e-5,
    );

    // High orders and underflow cases from xsf's `test_rctj.cpp`.
    check::<301>(1.0, 105, [1.959_972_852_810_204_7e-201, 2.077_479_204_464_568_3e-199]);
    check::<121>(1e-3, 45, [3.113_038_425_054_582_7e-209, 1.431_997_675_190_372_7e-204]);
    check::<301>(10.0, 176, [3.054_504_440_501_071_4e-198, 5.397_861_821_994_432e-197]);
    check::<301>(1.0, 300, [0.0, 0.0]); // underflows
    check::<9>(1e-40, 7, [0.0, 3.946_670_613_337_28e-286]); // underflows, but the derivative does not
    check::<5>(1e-90, 3, [0.0, 3.809_523_809_523_81e-272]);
}

/// Ported from xsf's `test_rctj.cpp` (rtol 1e-13 instead of 1e-12)
#[test]
fn test_riccati_j_large_x() {
    fn check<const N: usize>(x: f64, rj_n: f64, dj_n: f64) {
        let (rj, dj) = xsf::riccati_j::<N>(x);
        xsref::assert_close([rj[N - 1], dj[N - 1]], [rj_n, dj_n], 1e-13, (N, x));
    }
    check::<3>(5000.0, 0.987_873_519_167_095_8, -0.155_261_148_876_167_32);
    check::<6>(10000.0, 0.951_695_947_040_993_8, -0.307_042_254_603_583_53);
    check::<31>(20000.0, -0.600_733_011_725_298, -0.799_449_513_798_901_8);
    check::<5501>(5000.0, 2.236_532_392_121_206_7e-65, 1.026_728_990_451_556e-65);
}

#[test]
fn test_riccati_y_near_max() {
    fn check<const N: usize>(x: f64, k: usize, expected: [f64; 2]) {
        let (ry, dy) = xsf::riccati_y::<N>(x);
        xsref::assert_close([ry[k], dy[k]], expected, 1e-12, (N, x, k));
    }
    check::<5>(1e-70, 2, [-3e140, 6e210]);
    check::<151>(1.0, 149, [-1.257_390_673_139_500_4e304, 1.873_469_766_108_334e306]);
    check::<1849>(1000.0, 1848, [-8.119_236_242_111_399e307, 1.261_687_052_821_619_4e308]);
    check::<11768>(9976.0, 11767, [-1.742_111_939_068_904_2e308, 1.089_604_757_174_725_4e308]);

    let (ry, dy) = xsf::riccati_y::<201>(0.5);
    xsref::assert_close([ry[200], dy[200]], [f64::NEG_INFINITY, f64::INFINITY], 0.0, (201, 0.5));
}

#[test]
fn test_riccati_y_order_zero() {
    for x in [1e-70_f64, 1.0] {
        let (ry, dy) = xsf::riccati_y::<1>(x);
        assert_eq!((ry[0], dy[0]), (-x.cos(), x.sin()));
    }
}

#[test]
fn test_riccati_y_overflow() {
    // Arb
    let (ry, dy) = xsf::riccati_y::<3>(1e-61);
    xsref::assert_close(
        [ry[0], ry[1], ry[2], dy[0], dy[1], dy[2]],
        [-1.0, -1e61, -3e122, 1e-61, 1e122, 6e183],
        1e-15,
        1e-61,
    );
    let (ry, dy) = xsf::riccati_y::<152>(1.0);
    xsref::assert_close(
        [ry[148], dy[148]],
        [-4.233_686_952_143_891_5e301, 6.265_713_172_700_605e303],
        1e-14,
        1.0,
    );
    assert_eq!((ry[151], dy[151]), (f64::NEG_INFINITY, f64::INFINITY));
    // `k ry[k - 1]` or `k ry[k]` overflows before the division by `x`
    let (ry, _) = xsf::riccati_y::<522>(100.0);
    xsref::assert_close(ry[521], -1.940_212_970_375_218_5e306, 1e-14, 100.0);
    let (_, dy) = xsf::riccati_y::<245>(10.0);
    xsref::assert_close(dy[244], 3.878_341_575_822_852_3e307, 1e-14, 10.0);
    // the reordered products overflow too, but `ry[k - 1]` cancels them
    let x = 9.937_577_591_883_544;
    xsref::assert_close(xsf::riccati_y::<245>(x).1[244], 1.796_242_455_728_229_5e308, 1e-14, x);
    let x = 99.439_790_658_471_24;
    xsref::assert_close(xsf::riccati_y::<522>(x).1[521], 1.764_702_935_338_309_7e308, 1e-14, x);
    let (ry, dy) = xsf::riccati_y::<3>(0.0);
    assert_eq!(ry, [-1.0, f64::NEG_INFINITY, f64::NEG_INFINITY]);
    assert_eq!(dy, [0.0, f64::INFINITY, f64::INFINITY]);

    for x in [-1e-160, -0.0] {
        let (ry, dy) = xsf::riccati_y::<5>(x);
        let tail = [f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
        assert_eq!(ry[2..], tail);
        assert_eq!(dy[2..], tail);
    }
}

// Based on `scipy.special.tests.test_basic.TestLambda.test_lmbda`
#[test]
fn test_jahnke_emden_lambda() {
    // lam = special.lmbda(1,.1)
    let lam = xsf::jahnke_emden_lambda(1, 0.1);
    // lamr = (
    //     array([special.jn(0,.1), 2*special.jn(1,.1)/.1]),
    //     array([special.jvp(0,.1), -2*special.jv(1,.1)/.01 + 2*special.jvp(1,.1)/.1])
    // )
    let lamr = (
        [xsf::bessel_j(0.0, 0.1), 2e1 * xsf::bessel_j(1.0, 0.1)],
        [
            xsf::bessel_j_prime(0.0, 0.1, 1),
            -2e2 * xsf::bessel_j(1.0, 0.1) + 2e1 * xsf::bessel_j_prime(1.0, 0.1, 1),
        ],
    );
    // assert_allclose(lam, lamr, atol=1.5e-8, rtol=0)
    xsref::assert_close_atol(lam.0.try_into().unwrap(), lamr.0, 0.0, 1.5e-8, (1, 0.1));
    xsref::assert_close_atol(lam.1.try_into().unwrap(), lamr.1, 0.0, 1.5e-8, (1, 0.1));
}

#[test]
fn test_bessel_zeros_n0() {
    assert_eq!(xsf::bessel_zeros::<0>(0), [[]; 4]);
    assert_eq!(xsf::bessel_zeros::<0>(0.5), [[]; 4]);
}

#[test]
fn test_bessel_zeros_large_v() {
    // Arb Newton roots, indexed by DLMF 10.21.41 and 10.21.43.
    let expected = [
        [4_530.700_452_039_575],
        [4_513.354_344_026_543],
        [4_515.395_766_409_452],
        [4_530.122_589_207_77],
    ];
    for (zeros, expected) in xsf::bessel_zeros::<1>(4500).into_iter().zip(expected) {
        xsref::assert_close(zeros, expected, 4e-15, 4500);
    }
    // no `int` overflow of `k * k` in `jynbh`, or in `msta1` and `msta2`
    let _ = xsf::bessel_zeros::<1>(40_000);
    let _ = xsf::bessel_zeros::<1>(u32::MAX);
}

/// Based on `scipy.special.tests.test_basic.TestBessel.test_jnjnp_zeros`
#[test]
fn test_bessel_j_jprime_zeros() {
    // as in SciPy 1.18.1
    let (_, n, m, t) = xsf::bessel_j_jprime_zeros::<8>();
    assert_eq!(n, [0, 1, 0, 2, 1, 0, 3, 2]);
    assert_eq!(m, [0, 1, 1, 1, 1, 1, 1, 1]);
    assert_eq!(t, [true, true, false, true, false, true, true, false]);

    let (z, n, _, t) = xsf::bessel_j_jprime_zeros::<1200>();
    for l in 0..1200 {
        let y = xsf::bessel_j_prime(f64::from(n[l]), z[l], u32::from(t[l]));
        assert!(y.abs() < 1e-13, "l = {l}: {y:e}");
    }
    // mpmath.besseljzero(32, 9, derivative=1)
    xsref::assert_close(z[1199], 68.563_138_567_071_27, 1e-15, (1200, 1199));

    // the 210th zero, which SciPy 1.18.1 misses: mpmath.besseljzero(26, 1, derivative=1)
    let (z, n, m, t) = xsf::bessel_j_jprime_zeros::<210>();
    assert_eq!((n[209], m[209], t[209]), (26, 1, true));
    xsref::assert_close(z[209], 28.418_074_834_560_365, 1e-15, (210, 209));

    // in SciPy 1.18.1, `jdzo` writes past the end of `zo` for these
    let _ = xsf::bessel_j_jprime_zeros::<569>();
    let _ = xsf::bessel_j_jprime_zeros::<572>();
    assert_eq!(xsf::bessel_j_jprime_zeros::<0>(), ([], [], [], []));
}

#[test]
#[should_panic(expected = "N must be at most 1200")]
fn test_bessel_j_jprime_zeros_n1201() {
    let _ = xsf::bessel_j_jprime_zeros::<1201>();
}

/// Checks `f(z_k) = 0` and `g(z_k) = v_k` for the real and complex zeros `z_k` and values `v_k`
fn check_y_zeros(
    zeros: impl Fn(bool) -> [[Complex64; 20]; 2],
    f: impl Fn(Complex64) -> Complex64,
    g: impl Fn(Complex64) -> Complex64,
) {
    for complex in [false, true] {
        let [z, v] = zeros(complex);
        xsref::assert_close_atol(z.map(&f), [c64(0.0, 0.0); 20], 0.0, 5e-12, (complex, z));
        xsref::assert_close(z.map(&g), v, 1e-11, (complex, z));
    }
}

/// Based on `scipy.special.tests.test_basic.TestBessel.test_y0_zeros`
#[test]
fn test_bessel_y_zeros() {
    let y0 = |z| xsf::bessel_y(0.0, z);
    let y1 = |z| xsf::bessel_y(1.0, z);
    let y1p = |z| xsf::bessel_y_prime(1.0, z, 1);
    check_y_zeros(xsf::bessel_y0_zeros, y0, y1);
    check_y_zeros(xsf::bessel_y1_zeros, y1, y0);
    check_y_zeros(xsf::bessel_y1_prime_zeros, y1p, y1);

    assert_eq!(xsf::bessel_y0_zeros::<0>(false), [[]; 2]);
}

#[test]
fn test_bessel_y_zeros_mpmath() {
    // mpmath.findroot(lambda z: mpmath.bessely(0, z), z0), and bessely(1, z) there
    let [z, v] = xsf::bessel_y0_zeros::<5>(false);
    xsref::assert_close(
        [z[4].re, v[4].re],
        // in SciPy 1.18.1: 13.361097493, with relative error 1.4e-9
        [13.361_097_473_872_763, -0.218_358_296_597_671_34],
        2e-15,
        5,
    );

    // complex zeros near |z| = 12, as above
    let [z, v] = xsf::bessel_y0_zeros::<4>(true);
    xsref::assert_close(
        [z[3], v[3]],
        [
            c64(-11.791_512_030_381_03, 0.548_819_118_378_619_2),
            c64(-0.009_373_681_680_503_708, 0.402_304_542_938_848_1),
        ],
        2e-15,
        4,
    );
    // mpmath.findroot(lambda z: mpmath.bessely(1, z, 1), z0), and bessely(1, z) there
    let [z, v] = xsf::bessel_y1_prime_zeros::<5>(true);
    xsref::assert_close(
        [z[4], v[4]],
        [
            c64(-11.706_175_218_894_689, 0.552_859_060_733_942_4),
            c64(-0.009_544_376_760_384_838, 0.403_753_339_564_625_7),
        ],
        2e-15,
        5,
    );

    // the 200th zero, which is NaN in SciPy 1.18.1
    let [z, v] = xsf::bessel_y1_zeros::<200>(true);
    xsref::assert_close(
        [z[199], v[199]],
        [
            c64(-625.961_737_150_745_7, 0.549_306_670_047_127_9),
            c64(2.423_609_448_416_835e-5, -0.055_236_539_410_424_08),
        ],
        1e-14,
        200,
    );
}

/// `[Lambda_v(x), Lambda_v'(x)]`
fn jahnke_emden_lambda_last((v, x): (f64, f64)) -> [f64; 2] {
    let (vl, dl) = xsf::jahnke_emden_lambda(v, x);
    [vl[vl.len() - 1], dl[dl.len() - 1]]
}

#[test]
#[should_panic(expected = "v is too large")]
fn test_jahnke_emden_lambda_huge_v() {
    let _ = xsf::jahnke_emden_lambda(2_147_483_648.5, 1.0);
}

#[test]
fn test_jahnke_emden_lambda_tiny_x() {
    // Lambda_v(x) = 1 - x^2 / (4 (v + 1)) + O(x^4), so Lambda_v'(x) = -x / (2 (v + 1)) + O(x^3)
    for v in [3.0, 3.25] {
        for x in [0.0, 1e-101, 1e-50] {
            let (vl, dl) = xsf::jahnke_emden_lambda(v, x);
            let v0 = v - 3.0;
            let dlr = [0.0, 1.0, 2.0, 3.0].map(|k| -x / (2.0 * (v0 + k + 1.0)));
            assert_eq!(vl, [1.0; 4], "v = {v}, x = {x}");
            xsref::assert_close(<[f64; 4]>::try_from(dl).unwrap(), dlr, 1e-15, (v, x));
        }
    }
}

#[test]
fn test_jahnke_emden_lambda_high_orders() {
    // mpmath (v = 500) and Arb (v = 500.5); xsf stops at order `msta1(60, 200) = 328`
    let lambda = |v| {
        let (vl, dl) = xsf::jahnke_emden_lambda(v, 60.0);
        [vl[329], vl[400], vl[500], dl[329], dl[400], dl[500]]
    };
    xsref::assert_cases(
        lambda,
        1e-13,
        &[
            (
                500.0,
                [
                    0.064_658_649_612_803_2,
                    0.105_325_332_091_226_67,
                    0.165_358_932_985_256_56,
                    -0.005_927_303_686_869_632,
                    -0.007_924_190_401_755_885,
                    -0.009_937_421_238_798_044,
                ],
            ),
            (
                500.5,
                [
                    0.064_929_345_091_574_51,
                    0.105_622_626_797_108_82,
                    0.165_656_964_513_909_68,
                    -0.005_942_962_254_042_083,
                    -0.007_936_549_366_129_714,
                    -0.009_945_334_579_170_939,
                ],
            ),
        ],
    );
}

#[test]
fn test_jahnke_emden_lambda_near_zero() {
    // Arb; the highest orders are close to a zero of `J_v(x)`, which the recurrence rounds to 0
    xsref::assert_cases(
        |vx| jahnke_emden_lambda_last(vx)[1],
        1e-14,
        &[
            ((370.5, 383.972_410_969_705_27), -7.648_634_385_955_928e-56),
            ((10.0, 18.433_463_666_966_58), 1.398_808_575_581_345_8e-4),
            ((4.0, 7.588_342_434_503_804), -0.031_079_002_653_488_355),
        ],
    );
}

#[test]
fn test_jahnke_emden_lambda_subnormal() {
    // Arb; the derivatives are larger than the subnormal `Lambda_{v+1}(x)` they are formed from
    xsref::assert_cases(
        |vx| jahnke_emden_lambda_last(vx)[1],
        0.0,
        &[((42.5, 1e9), -4e-323), ((169.0, 1e4), -1.5e-323)],
    );
}

#[test]
fn test_jahnke_emden_lambda_negative_x() {
    // mpmath: Lambda_v(-60) and Lambda_v'(-60) for v = 2 and 1.5
    xsref::assert_cases(
        jahnke_emden_lambda_last,
        1e-13,
        &[
            ((2.0, -60.0), [2.067_224_078_837_053_6e-4, -8.977_047_004_812_257e-5]),
            ((1.5, -60.0), [7.894_440_028_306_55e-4, 2.934_810_510_600_466_6e-4]),
        ],
    );
    // Lambda_v is even, so Lambda_v' is odd
    for v in [2.0, 1.5, 500.0] {
        for x in [2.0, 20.0, 60.0] {
            let ((vl, dl), (vln, dln)) =
                (xsf::jahnke_emden_lambda(v, x), xsf::jahnke_emden_lambda(v, -x));
            assert_eq!(vln, vl, "v = {v}, x = {x}");
            assert_eq!(dln, dl.iter().map(|d| -d).collect::<Vec<_>>(), "v = {v}, x = {x}");
        }
    }
}

#[test]
fn test_jahnke_emden_lambda_large_x() {
    let lambda = |(v, x, k): (f64, f64, usize)| {
        let (vl, dl) = xsf::jahnke_emden_lambda(v, x);
        [vl[k], dl[k]]
    };
    xsref::assert_cases(
        lambda,
        1e-13,
        &[
            ((2.0, 5000.0, 2), [2.126_507_932_532_124_8e-9, -2.919_271_034_712_797e-9]),
            ((2.0, 9215.6, 2), [6.780_524_556_275_264e-10, -3.916_157_000_109_374e-10]),
            ((4600.5, 5000.0, 2), [1.185_448_223_000_514_9e-10, -1.870_246_475_852_011e-11]),
            ((1480.0, 800.0, 856), [1.798_396_960_028_322_8e-95, -1.232_184_002_870_922_6e-95]),
            ((1480.5, 800.0, 856), [2.179_471_070_998_197_6e-95, -1.490_900_613_839_570_3e-95]),
        ],
    );
}

#[test]
fn test_jahnke_emden_lambda_large_v_and_x() {
    // Arb; in xsf, the scale of `J_v(x)` underflows around order `x / 2`, and `J_v(x)` itself
    // for `v > x`, which made these orders of magnitude off or 0
    xsref::assert_cases(
        jahnke_emden_lambda_last,
        1e-13,
        &[
            ((2542.59, 1764.81), [2.365_382_472_695_595_7e-143, -9.539_856_558_966_074e-144]),
            ((4485.0, 3156.13), [5.456_508_530_235_721e-260, -2.244_000_327_982_604_5e-260]),
            ((4421.5, 3132.18), [4.873_607_538_273_819e-260, -2.023_149_554_161_378_5e-260]),
            // above `msta1(x, 200)`, where the power series cancels
            ((5016.0, 3363.0), [7.165_465_027_825_305e-262, -2.757_026_551_415_938_5e-262]),
        ],
    );
}

#[test]
fn test_jahnke_emden_lambda_series_cancellation() {
    // Arb; xsf sums the power series up to `x = 12`, which loses up to about 1e-12 there
    xsref::assert_cases(
        jahnke_emden_lambda_last,
        1e-14,
        &[
            ((1.0, 11.9), [-0.038_484_579_775_113_284, 0.010_677_986_802_471_08]),
            ((1.5, 11.9), [-0.017_753_292_661_966_142, -0.008_619_580_458_152_027]),
        ],
    );
}

#[test]
fn test_jahnke_emden_lambda_large_x_seeds() {
    // Arb; for x > 12, xsf starts the recurrences from the asymptotic expansions of `J_v0(x)`
    // and `J_{v0+1}(x)`, which lose up to about 4e-8 here
    xsref::assert_cases(
        jahnke_emden_lambda_last,
        1e-14,
        &[
            // The first Miller seed can round to zero near this root of `J_{1/4}`
            (
                (2.25, 5.906_142_698_842_492),
                [-0.031_029_979_884_547_105, -0.049_664_676_701_023_23],
            ),
            ((2.25, 12.3), [-0.003_104_530_913_754_87, -0.008_465_513_461_267_032]),
            ((13.25, 674_667.78), [-1.015_759_064_595_633_6e-67, -6.505_120_550_041_504e-67]),
            // `Lambda_41(x)` is subnormal
            ((40.25, 1e9), [3.152_575_638_733_010_5e-307, 2.160_038_828_520_150_6e-307]),
        ],
    );
}

#[test]
fn test_jahnke_emden_lambda_nan() {
    // instead of out-of-bounds indexing in `lamn` and `lamv`
    for v in [2.0, 2.25] {
        for x in [f64::NAN, f64::INFINITY, -1e10] {
            let (vl, dl) = xsf::jahnke_emden_lambda(v, x);
            assert_eq!((vl.len(), dl.len()), (3, 3));
            assert!(vl.iter().chain(&dl).all(|y| y.is_nan()), "v = {v}, x = {x}");
        }
    }
}

#[test]
fn test_amos_large_z() {
    // based on scipy/xsf#509: hankel_1 returned 0, the others NaN (mpmath)
    let h1 = re_im(xsf::hankel_1(86.0, c64(1e9, 0.0)));
    let expected = [-2.468_749_115_424_341e-5, 5.210_331_359_590_961e-6];
    xsref::assert_close(h1, expected, 1e-6, (86.0, 1e9));
    xsref::assert_close(xsf::bessel_ie(0.0, 2e9), 8.920_620_581_321_394e-6, 5e-15, (0.0, 2e9));
    xsref::assert_close(xsf::bessel_ke(10.0, 2e9), 2.802_495_678_086_199_5e-5, 5e-15, (10.0, 2e9));
    let [ai, _, bi, _] = xsf::airy_scaled(2e6);
    xsref::assert_close(
        [ai, bi],
        [0.007_501_317_867_926_573, 0.015_002_635_736_958_194],
        5e-15,
        2e6,
    );
}

#[test]
fn test_amos_uniform_expansions_large_z() {
    // Regression test for scipy/xsf#502: these returned 0.
    xsref::assert_close(xsf::bessel_y(86.0, 2e15), 5.142_851_446_965_517e-9, 5e-15, (86.0, 2e15));
    // Unlike in xsf, H and K are finite here (Arb).
    let actual = [xsf::hankel_1(86.0, c64(2e15, 0.0)), xsf::bessel_ke(86.0, c64(0.0, 2e15))];
    let expected = [
        c64(1.708_393_880_749_505e-8, 5.142_851_446_965_517e-9),
        c64(1.981_663_648_799_341_7e-8, -1.981_663_648_806_669_5e-8),
    ];
    xsref::assert_close(actual, expected, 5e-15, (86.0, 2e15));
    let j = c64(1.676_454_183_628_147e-8, 0.0); // Arb
    xsref::assert_close(xsf::bessel_j(1e8, c64(2e15, 0.0)), j, 5e-15, (1e8, 2e15));

    // Only the airy argument of the analytic continuation in unk2 is past the cutoff (up to
    // rounding). Unlike in xsf, order 86 does not reach unk2 here.
    let ke = xsf::bessel_ke(6e7, c64(-400.0, 1_501_199_970_037_942.2));
    assert_ne!(ke, c64(0.0, 0.0));
}

#[test]
fn test_amos_large_order_large_z() {
    // Arb at the binary64 inputs.
    let actual = [
        xsf::hankel_1(90.0, c64(1e8, 0.0)),
        xsf::bessel_y(95.5, c64(2e7, 1.0)),
        xsf::bessel_k(100.0, c64(10.0, 1e6)),
        xsf::bessel_k(100.0, c64(-50.0, 1e4)),
        c64(xsf::bessel_ke(90.0, 1e6), 0.0),
    ];
    let expected = [
        c64(-3.205_733_622_570_389e-5, -7.306_521_003_727_126e-5),
        c64(-2.100_447_772_827_025e-4, 1.355_421_317_276_01e-4),
        c64(5.165_318_566_188_659_5e-8, -2.386_632_124_665_023_7e-8),
        c64(1.792_996_508_072_692_7e18, 6.479_481_490_428_262e19),
        c64(1.258_400_192_352_907e-3, 0.0),
    ];
    xsref::assert_close(actual, expected, 5e-15, "large order and argument");
}

#[test]
fn test_bessel_k_large_order_large_argument_expansion() {
    // Arb at the binary64 inputs.
    let actual = [
        xsf::bessel_ke(1e5, c64(1.0, 1e10)),
        xsf::hankel_1(1e5, c64(1e10, 1.0)),
        c64(xsf::bessel_ke(1e5, 5e9), 0.0),
    ];
    let expected = [
        c64(3.528_574_746_909_413_6e-6, -1.202_617_116_785_408e-5),
        c64(2.056_289_892_470_505_5e-6, -2.094_608_221_161_047e-6),
        c64(4.818_029_093_935_867_4e-5, 0.0),
    ];
    xsref::assert_close(actual, expected, 5e-15, "large order and argument");
    // near the underflow threshold, with a large phase
    let z = c64(690.0, 6e7);
    let expected = c64(1.941_070_565_833_937_3e-304, 2.929_182_768_713_914_4e-304);
    xsref::assert_close(xsf::bessel_k(1e4, z), expected, 1e-13, (1e4, z));
}

#[test]
fn test_bessel_k_near_underflow_large_phase() {
    // Arb at the binary64 inputs.
    let actual = [xsf::bessel_k(2.0, c64(690.0, 6e7)), xsf::hankel_1(2.5, c64(-6e7, 690.0))];
    let expected = [
        c64(-8.629_052_861_957_72e-305, 3.406_321_221_562_936_2e-304),
        c64(-1.921_827_119_685_593_6e-304, 1.144_939_468_727_028_5e-304),
    ];
    xsref::assert_close(actual, expected, 1e-13, "near underflow with a large phase");
}

#[test]
fn test_amos_orders_above_2_30() {
    // based on scipy/xsf#513: the first was NaN (J_v(v) and Y_v(v) from DLMF 10.19.8)
    let v30 = 2.0_f64.powi(30);
    assert_eq!(xsf::bessel_ie(v30, 1.0), 0.0);
    assert_eq!(xsf::bessel_k(v30, v30 - 1.0), 0.0);
    assert_eq!(xsf::bessel_j(2.0 * v30, -1.0), 0.0);
    let (v, j, y) = (1e15 + 1.0, 4.473_073_183_964_722e-6, -7.747_590_020_600_784e-6);
    let actual = [xsf::bessel_j(v, c64(-v, 0.0)), xsf::hankel_1(v, c64(-v, 0.0))];
    xsref::assert_close(actual, [c64(-j, 0.0), c64(j, -y)], 1e-13, v);

    // NaN before; I_v(ix) = e^(i pi v / 2) J_v(x) and K_v(-ix) = i pi / 2 e^(i pi v / 2) H1_v(x)
    // (DLMF 10.27.6, 10.27.8), with J and Y from DLMF 10.19.6 (60 digits). The phase is only
    // accurate to about `eps v`.
    let (v, x) = (2.0 * v30 + 0.5, 4.0 * v30 + 2.0);
    let actual = [xsf::bessel_i(v, c64(0.0, x)), xsf::bessel_k(v, c64(0.0, -x))];
    let i = -9.107_019_807_551_605e-6;
    let desired = [c64(i, i), c64(1.685_736_916_683_522e-5, -1.175_317_735_666_563_8e-5)];
    xsref::assert_close(actual, desired, 1e-5, (v, x));
}

#[test]
fn bessel_ye_integer_order_on_imaginary_axis() {
    let (z, conj) = (c64(0.0, 446.75), c64(-0.0, -446.75));
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_ye(v, z)),
        1.9e-13,
        &[
            ((1000.0, z), [-0.741_397_822_053_917_6, 0.0]),
            ((1000.0, conj), [-0.741_397_822_053_917_6, -0.0]),
            ((1001.0, z), [-0.0, 3.477_291_343_434_034_7]),
            ((1001.0, conj), [-0.0, -3.477_291_343_434_034_7]),
            ((-1001.0, z), [0.0, -3.477_291_343_434_034_7]),
            ((-1001.0, conj), [0.0, 3.477_291_343_434_034_7]),
        ],
    );
}

#[test]
fn bessel_ye_tiny_normal() {
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_ye(v, z)),
        5e-13,
        &[
            (
                (1500.0, c64(900.0, 900.0)),
                [-4.896_314_882_332_405e-291, -4.999_630_878_323_388e-291],
            ),
            (
                (1500.0, c64(900.0, -900.0)),
                [-4.896_314_882_332_405e-291, 4.999_630_878_323_388e-291],
            ),
            (
                (-1500.0, c64(900.0, 900.0)),
                [-4.896_314_882_332_405e-291, -4.999_630_878_323_388e-291],
            ),
            (
                (1500.0, c64(860.0, 860.0)),
                [5.237_527_415_138_357e-305, 1.020_045_309_204_407_8e-304],
            ),
        ],
    );
    // Arb, with the K term below `f64::MIN_POSITIVE` on the imaginary axis
    xsref::assert_cases(
        |(v, z)| xsf::bessel_ye(v, z),
        5e-13,
        &[
            ((1080.0, c64(0.0, 740.0)), c64(0.0, 3.161_913_005_430_266_7e-305)),
            ((1080.0, c64(0.0, -740.0)), c64(0.0, -3.161_913_005_430_266_7e-305)),
            ((1084.0, c64(0.0, 740.0)), c64(0.0, 2.888_480_571_011_086_8e-307)),
            ((-1084.0, c64(0.0, 740.0)), c64(0.0, 2.888_480_571_011_086_8e-307)),
            (
                (1239.0, c64(-34.83, 997.4)),
                c64(3.146_878_438_955_015_4e-306, -5.214_095_434_189_165_6e-306),
            ),
            (
                (2453.0, c64(-2108.0, 1063.0)),
                c64(-1.274_077_583_645_393_6e-306, -1.315_674_215_725_114_4e-306),
            ),
        ],
    );
}

#[test]
fn hankel_2e_tiny_normal() {
    xsref::assert_close(
        re_im(xsf::hankel_2e(1500.0, c64(900.0, 900.0))),
        [-1.043_353_616_022_860_4e-290, -9.328_566_694_779_005e-291],
        5e-13,
        (1500.0, c64(900.0, 900.0)),
    );
    xsref::assert_cases(
        |(v, z)| xsf::hankel_2e(v, z),
        5e-13,
        &[
            ((1080.0, c64(0.0, 740.0)), c64(6.323_826_010_860_533e-305, 0.0)),
            (
                (2259.0, c64(1915.0, 1311.0)),
                c64(-7.170_547_234_426_225e-306, 3.942_239_464_908_829_6e-306),
            ),
        ],
    );
}

#[test]
fn hankel_1e_tiny_normal() {
    xsref::assert_close(
        re_im(xsf::hankel_1e(1500.0, c64(900.0, -900.0))),
        [-1.043_353_616_022_860_4e-290, 9.328_566_694_779_005e-291],
        5e-13,
        (1500.0, c64(900.0, -900.0)),
    );
    xsref::assert_cases(
        |(v, z)| xsf::hankel_1e(v, z),
        5e-13,
        &[
            ((1080.0, c64(0.0, -740.0)), c64(6.323_826_010_860_533e-305, 0.0)),
            (
                (2414.0, c64(-2000.0, -900.0)),
                c64(2.403_657_358_253_050_3e-306, -9.307_071_854_683_344e-306),
            ),
        ],
    );
}

#[test]
fn bessel_ke_tiny_normal() {
    xsref::assert_cases(
        |(v, z)| re_im(xsf::bessel_ke(v, z)),
        5e-13,
        &[
            (
                (1500.0, c64(-900.0, 900.0)),
                [-1.465_327_829_842_007e-290, 1.638_896_027_596_882e-290],
            ),
            ((10.0, c64(-340.0, 0.0)), [3.764_280_706_992_614e-297, -0.058_684_575_617_216_454]),
            (
                (1664.0, c64(-1110.0, -1031.0)),
                [4.053_577_974_962_825e-306, 1.947_685_341_590_334e-306],
            ),
            (
                (2969.0, c64(-1748.0, -3066.0)),
                [-7.748_738_173_907_58e-305, 7.915_352_188_436_626e-305],
            ),
        ],
    );
}

#[test]
fn test_bessel_c64_large_order_near_overflow() {
    // Arb. The overflow screen of AMOS rejects these finite values.
    type F = fn(f64, Complex64) -> Complex64;
    xsref::assert_cases(
        |(f, v, z): (F, f64, Complex64)| re_im(f(v, z)),
        1e-12,
        &[
            (
                (xsf::bessel_y as F, 135.0, c64(0.51, -0.0128)),
                [7.725_129_411_294_717e307, 1.938_904_863_811_913e307],
            ),
            (
                (xsf::bessel_y as F, -233.0, c64(8.142, 0.1485)),
                [-5.345_353_822_239_823e306, 1.063_249_606_364_933e307],
            ),
            (
                (xsf::bessel_j as F, -151.9, c64(1.03, 0.0617)),
                [2.211_505_886_253_413e307, 7.738_327_206_971_2e306],
            ),
            (
                (xsf::hankel_1 as F, 162.0, c64(1.482, 0.011)),
                [-2.766_663_021_035_926e307, -1.068_124_019_849_334e307],
            ),
            (
                (xsf::hankel_2 as F, 162.0, c64(1.482, -0.011)),
                [-2.766_663_021_035_926e307, 1.068_124_019_849_334e307],
            ),
        ],
    );
}

#[test]
fn test_bessel_y_huge_real_part_overflow_signs() {
    // Arb. The square root in the Debye exponent cancelled for |Im w| >> Re w.
    let inf = f64::INFINITY;
    let z = c64(1.7e14, 969.0);
    assert_eq!(xsf::bessel_y(100.5, z), c64(-inf, inf));
}
