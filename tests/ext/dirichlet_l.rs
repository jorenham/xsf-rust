use core::f64::consts::PI;

use num_complex::c64;
use xsf::{dirichlet_beta, dirichlet_l};

#[test]
fn test_dirichlet_l() {
    for s in [-12.5, 0.0, 1.0, 3.0, 100.0] {
        xsref::assert_close(dirichlet_l(s, &[0.0, 1.0, 0.0, -1.0]), dirichlet_beta(s), 2e-15, s);
    }

    // Arb at the exact binary64 inputs.
    let chi3 = [0.0, 1.0, -1.0];
    let principal = [0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    xsref::assert_cases::<(f64, &[f64]), _>(
        |(s, chi)| dirichlet_l(s, chi),
        2e-15,
        &[
            ((-18.0, &chi3.repeat(9)), -5_870_781_284.666_667),
            ((-0.5, &[0.5, -1.0, 2.0]), -0.356_033_170_877_492_8),
            ((1.0, &[0.0, 1.0, 0.1, 1e-17, -1.0, -0.1, -1e-17]), 0.852_249_023_042_556_8),
            ((-2.0, &chi3), -2.0 / 9.0),
            ((1.0, &chi3), PI / (3.0 * 3.0_f64.sqrt())),
            ((-2.0, &principal), 0.0),
            ((0.0, &principal), 0.0),
            ((0.5, &principal), -0.180_779_095_613_187_75),
            ((1.0, &principal), f64::INFINITY),
            ((3.0, &[0.5, -1.0, 2.0]), -0.725_007_266_045_322_6),
            ((1.0, &[0.0, 0.1, 0.2, -0.2, -0.1]), 0.127_311_239_825_398_02),
        ],
    );
    xsref::assert_nan(|s| dirichlet_l(s, &[0.0]), &[f64::NAN]);
    xsref::assert_nan(|x| dirichlet_l(0.0, &[0.0, x]), &[f64::NAN]);

    let i = c64(0.0, 1.0);
    let chi5 = [c64(0.0, 0.0), c64(1.0, 0.0), i, -i, c64(-1.0, 0.0)];
    xsref::assert_cases(
        |s| dirichlet_l(s, &chi5),
        2e-15,
        &[
            (-1.0, c64(0.0, 0.0)),
            (1.0, c64(0.864_806_265_977_21, 0.204_153_066_138_385_16)),
            (2.0, c64(0.958_716_122_716_883_1, 0.145_565_876_785_089_6)),
        ],
    );
    xsref::assert_close(dirichlet_l(800.0, &chi5).im, 2.0_f64.powi(-800), 2e-15, 800.0);

    // The real part repeats every 2 terms, the imaginary part every 10 (Arb for the real part).
    let tiny = c64(0.0, 2.0_f64.powi(-65));
    let mut chi: Vec<_> = (0..20)
        .map(|a| c64(if a % 2 == 0 { 1.0 } else { -1.0 }, 0.0))
        .collect();
    (chi[1], chi[11]) = (chi[1] + tiny, chi[11] + tiny);
    xsref::assert_close(dirichlet_l(-19.0, &chi).re, 27_741_322.625, 2e-15, -19.0);
}

#[test]
#[should_panic(expected = "chi must not be empty")]
fn empty_period() {
    let _ = dirichlet_l::<f64>(1.0, &[]);
}
