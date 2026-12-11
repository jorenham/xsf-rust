use core::f64::consts::FRAC_PI_2;

use num_complex::{Complex, c64};

use crate::DENORM_MIN;

xsref::tests! {
    test_expm1_f64: "expm1", "d-d", |x| xsf::expm1(x[0]);
    test_expm1_c64: "expm1", "cd-cd", |x| xsf::expm1(c64(x[0], x[1]));
    test_exp2_f64: "exp2", "d-d", |x| xsf::exp2(x[0]);
    test_exp10_f64: "exp10", "d-d", |x| xsf::exp10(x[0]);
}

/// `expm1(z)` as `[re, im]`, to check each part on its own
fn expm1_parts(z: Complex<f64>) -> [f64; 2] {
    let w = xsf::expm1(z);
    [w.re, w.im]
}

#[test]
fn test_expm1_c64_edges() {
    // small |z|, where exp(z) - 1 would lose precision
    xsref::assert_cases(expm1_parts, 1e-15, &[(c64(1e-10, 1e-10), [1e-10, 1e-10 + 1e-20])]);

    // each branch: re <= -40, -40 < re <= -1, and re > -1
    for re in [-41.0_f64, -40.0, -1.5, -1.0, -0.25, 2.0] {
        let expected = [re.exp() * 2.0_f64.cos() - 1.0, re.exp() * 2.0_f64.sin()];
        xsref::assert_close(expm1_parts(c64(re, 2.0)), expected, 1e-14, re);
    }
    let z = c64(-40.0, 1.0);
    xsref::assert_close(expm1_parts(z)[0], -1.0, 0.0, z);
}

#[test]
fn test_expm1_c64_overflow() {
    let inf = f64::INFINITY;
    xsref::assert_cases(
        expm1_parts,
        1e-14,
        &[
            // e^x overflows, but not e^x cos(y) or e^x sin(y); references from Arb
            (c64(710.0, 3.0), [-inf, 3.152_613_594_064_418e307]),
            (c64(709.9, 2.0), [-8.412_000_710_440_457e307, inf]),
            (c64(710.0, 1e-300), [inf, 223_399_476.616_171_1]),
            // near pi / 2, the real part is finite but the imaginary part is not
            (c64(710.0, FRAC_PI_2), [1.367_927_269_845_94e292, inf]),
            // e^(x / 2) overflows too (MPFR)
            (c64(1420.0, DENORM_MIN), [inf, 2.465_749_532_768_495e293]),
            (c64(1e300, 1.0), [inf, inf]),
            // from the xsf tests (scipy/xsf#585)
            (c64(709.9, 1e-300), [inf, 202_140_205.611_956_4]),
            (c64(800.0, 1e-200), [inf, 2.726_374_572_112_566_6e147]),
            (c64(709.9, FRAC_PI_2), [1.237_751_778_908_351_2e292, inf]),
            (c64(1420.0, -DENORM_MIN), [inf, -2.465_749_532_768_495_2e293]),
        ],
    );
    xsref::assert_cases(
        expm1_parts,
        0.0,
        &[
            // zero imaginary part, with its sign
            (c64(710.0, 0.0), [inf, 0.0]),
            (c64(710.0, -0.0), [inf, -0.0]),
            (c64(1e300, 0.0), [inf, 0.0]),
        ],
    );
}
