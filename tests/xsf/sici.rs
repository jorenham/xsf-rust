use core::f64::consts::{FRAC_PI_2, PI};

use num_complex::{Complex, c64};

xsref::tests! {
    test_sici_f64: "sici", "d-d_d", |x| xsf::sici(x[0]);
    test_sici_c64: "sici", "cd-cd_cd", |x| xsf::sici(c64(x[0], x[1]));
    test_shichi_f64: "shichi", "d-d_d", |x| xsf::shichi(x[0]);
    test_shichi_c64: "shichi", "cd-cd_cd", |x| xsf::shichi(c64(x[0], x[1]));
}

/// `sici(z)` as `[Si.re, Si.im, Ci.re, Ci.im]`, to check each part on its own
fn sici_parts(z: Complex<f64>) -> [f64; 4] {
    let (si, ci) = xsf::sici(z);
    [si.re, si.im, ci.re, ci.im]
}

/// `shichi(z)` as `[Shi.re, Shi.im, Chi.re, Chi.im]`, to check each part on its own
fn shichi_parts(z: Complex<f64>) -> [f64; 4] {
    let (shi, chi) = xsf::shichi(z);
    [shi.re, shi.im, chi.re, chi.im]
}

#[test]
fn test_sici_c64_negative_real_cut() {
    // the sign of `Im z` picks the side of the cut, also for `Im z = +-0` (DLMF 6.4.4)
    let inf = f64::INFINITY;
    xsref::assert_cases(
        |z| xsf::sici(z).1.im,
        0.0,
        &[
            (c64(-1.0, 0.0), PI),
            (c64(-1.0, -0.0), -PI),
            (c64(-inf, 0.0), PI),
            (c64(-inf, -0.0), -PI),
        ],
    );
}

#[test]
fn test_shichi_c64_negative_real_cut() {
    xsref::assert_cases(
        |z| xsf::shichi(z).1.im,
        0.0,
        &[
            (c64(-1.0, 0.0), PI),
            (c64(-1.0, -0.0), -PI),
            (c64(-10.0, 0.0), PI),
            (c64(-10.0, -0.0), -PI),
        ],
    );
}

#[test]
fn test_shichi_c64_beyond_expi_overflow() {
    let inf = f64::INFINITY;
    // Arb at the exact binary64 inputs.
    let (re, im) = (1.252_999_571_039_782_9e308, 1.164_840_763_997_151e308);
    let (re_1, im_1, re_2) =
        (1.472_027_305_516_963_8e308, 1.360_233_275_528_933e308, 1.560_223_251_349_315e308);
    xsref::assert_cases(
        shichi_parts,
        1e-15,
        &[
            (c64(-717.0, -0.75), [-re, -im, re, im]),
            (c64(-717.0, 0.75), [-re, im, re, -im]),
            (c64(717.0, -0.75), [re, -im, re, -im]),
            (c64(717.0, 0.75), [re, im, re, im]),
            (c64(718.0, 1.25), [re_1, inf, re_1, inf]),
            // A part much smaller than the overflowing other part.
            (c64(721.519_149_195_927_9, -6.283_185_307_183_285_5), [inf, im_1, inf, im_1]),
            (c64(-722.975_452_114_241_2, 1.570_635_707_205_021_7), [-re_2, inf, re_2, -inf]),
        ],
    );
    // A part whose two product magnitudes sum to more than `|1/w|`.
    let re = -1.193_437_846_459_754e308;
    xsref::assert_cases(
        shichi_parts,
        2e-15,
        &[(c64(719.0, 618.159_024_192_202_4), [re, inf, re, inf])],
    );

    // Near a phase zero, the bound cannot certify a formerly overflowing part.
    let z = c64(755.999_999_999_540_4, 9.437_277_058_566_693);
    let (shi, chi) = xsf::shichi(z);
    xsref::assert_close([shi.im, chi.im], [-inf; 2], 0.0, z);
}

#[test]
fn test_shichi_f64_beyond_exp_overflow() {
    // Arb. Here, Shi(x) = Chi(x) to double precision.
    for (x, expected) in [
        (100.0, 1.357_776_372_426_94e41),
        (711.0, 4.276_506_660_812_648e305),
        (712.5, 1.912_556_687_297_319_4e306),
        (717.0, 1.710_808_329_990_549e308),
        (718.0, f64::INFINITY),
    ] {
        let ((shi, chi), (neg_shi, neg_chi)) = (xsf::shichi(x), xsf::shichi(-x));
        xsref::assert_close(shi, expected, 1e-15, x);
        assert_eq!((chi, neg_shi, neg_chi), (shi, -shi, chi));
    }
}

#[test]
fn test_sici_c64_subnormal_parts() {
    // Arb at the exact binary64 input.
    let (si, ci) = xsf::sici(c64(1e200, 1e-120));
    assert_eq!([si.im, ci.im], [-6.44e-321, 7.65e-321]);
}

#[test]
fn test_shichi_c64_subnormal_parts() {
    // Arb at the exact binary64 input.
    let (shi, _) = xsf::shichi(c64(1e-120, 1e200));
    assert_eq!(shi.re, -6.44e-321);
}

#[test]
fn test_sici_c64_huge_re() {
    // `Ci` keeps the imaginary part of the small `E1(+-iz)`
    let z = c64(2.981_344_618_416_097e61, 55.611_119_890_015_31);
    let expected = (
        c64(FRAC_PI_2, -7.448_138_578_702_911e-39),
        c64(-7.448_138_578_702_911e-39, -2.258_051_079_572_012_8e-38),
    );
    xsref::assert_close(xsf::sici(z), expected, 1e-15, z);
    xsref::assert_close(xsf::sici(-z).1, c64(-7.448_138_578_702_911e-39, -PI), 1e-15, -z);
}

#[test]
fn test_sici_c64_negative_imag_axis() {
    // `Si(-iy) = -i Shi(y)`, `Ci(-iy) = Chi(y) - pi i / 2` (DLMF 6.5.3/6.5.4), also for `y >= 40`
    xsref::assert_cases(
        |z| {
            let (si, ci) = xsf::sici(z);
            [si.re, ci.im]
        },
        0.0,
        &[
            (c64(0.0, -39.0), [0.0, -FRAC_PI_2]),
            (c64(0.0, -40.0), [0.0, -FRAC_PI_2]),
            (c64(0.0, -100.0), [0.0, -FRAC_PI_2]),
        ],
    );
}

#[test]
fn test_sici_c64_beyond_exp_overflow() {
    // `exp(710)` overflows, but Si and Ci do not (Arb)
    let axis = 1.575_457_844_103_100_7e305;
    let (a, b) = (1.324_498_826_579_209_2e305, 8.530_916_358_913_208e304);
    xsref::assert_cases(
        sici_parts,
        1e-15,
        &[(c64(0.0, 710.0), [-0.0, axis, axis, FRAC_PI_2]), (c64(1.0, 710.0), [a, b, b, -a])],
    );
}

#[test]
fn test_sici_c64_beyond_exp1_overflow() {
    // E1 overflows at these inputs, but its half can still be finite (Arb).
    let axis = 1.710_808_329_990_549_1e308;
    let (a, b) = (1.438_301_762_813_376_4e308, 9.263_624_948_034_014e307);
    xsref::assert_cases(
        sici_parts,
        1e-15,
        &[
            (c64(-0.0, -717.0), [0.0, -axis, axis, -FRAC_PI_2]),
            (c64(0.0, -717.0), [0.0, -axis, axis, -FRAC_PI_2]),
            (c64(-0.0, 717.0), [-0.0, axis, axis, FRAC_PI_2]),
            (c64(0.0, 717.0), [-0.0, axis, axis, FRAC_PI_2]),
            (c64(-1.0, -717.0), [-a, -b, b, -a]),
            (c64(1.0, -717.0), [a, -b, b, a]),
            (c64(-1.0, 717.0), [-a, b, b, a]),
            (c64(1.0, 717.0), [a, b, b, -a]),
        ],
    );
    xsref::assert_cases(
        |z| xsf::sici(z).1.im,
        0.0,
        &[
            (c64(-0.0, -717.0), -FRAC_PI_2),
            (c64(0.0, -717.0), -FRAC_PI_2),
            (c64(-0.0, 717.0), FRAC_PI_2),
            (c64(0.0, 717.0), FRAC_PI_2),
        ],
    );
}

#[test]
fn test_sici_c64_partial_overflow() {
    let inf = f64::INFINITY;
    // Each output component overflows independently (Arb).
    let a = 1.000_240_791_103_672_7e308;
    xsref::assert_cases(sici_parts, 1e-15, &[(c64(0.5, 717.2), [a, inf, inf, -a])]);
    xsref::assert_cases(sici_parts, 0.0, &[(c64(0.0, -718.0), [0.0, -inf, inf, -FRAC_PI_2])]);
}
