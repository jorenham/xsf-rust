use core::f64::consts::PI;

use num_complex::{Complex64, c64};
use xsf::dedekind_eta;

#[test]
fn test_dedekind_eta() {
    // Arb acb_modular_eta at the exact binary64 inputs.
    xsref::assert_cases(
        dedekind_eta,
        2e-15,
        &[
            (c64(0.0, 1.0), c64(0.768_225_422_326_056_6, 0.0)),
            (c64(2.5, 1.2), c64(0.579_775_233_319_556_8, 0.444_877_183_487_894_5)),
            (c64(-0.37, 0.021), c64(1.969_953_887_099_886, 0.316_881_379_538_187_85)),
            (c64(0.4142, 1e-6), c64(-0.673_919_177_821_007_2, -1.178_017_963_733_809_3)),
            (c64(1e20, 1.0), c64(-0.384_112_711_163_028_3, -0.665_302_731_567_394_2)),
        ],
    );
    assert_eq!(dedekind_eta(c64(0.0, 0.00035)), c64(1e-323, 0.0));

    for tau in [c64(0.1, 0.2), c64(-0.5, 1.5)] {
        let eta = dedekind_eta(tau);
        let phase = Complex64::from_polar(1.0, PI / 12.0);
        xsref::assert_close(dedekind_eta(tau + 1.0), phase * eta, 2e-15, tau);
        let root = c64(tau.im, -tau.re).sqrt();
        xsref::assert_close(dedekind_eta(-1.0 / tau), root * eta, 2e-15, tau);
    }

    xsref::assert_nan(
        dedekind_eta,
        &[c64(0.0, 0.0), c64(1.0, -1.0), c64(f64::NAN, 1.0), c64(0.0, f64::INFINITY)],
    );
}
