use num_complex::c64;
use xsf::{sph_harm_y, spin_sph_harm_y};

#[test]
fn test_spin_sph_harm_y() {
    // Arb at the exact binary64 angles, using the Jacobi form of arXiv:0709.0093, II.7-8.
    xsref::assert_cases(
        |(n, m, theta)| spin_sph_harm_y(-2, n, m, theta, 0.7),
        2e-15,
        &[
            ((2, 2, 1.2), c64(0.049_747_056_517_013_65, 0.288_427_648_873_200_27)),
            ((2, -2, 1.2), c64(0.010_897_809_652_296_532, -0.063_184_233_117_482_28)),
            ((3, 3, 1.2), c64(0.199_574_567_702_995_1, -0.341_241_884_638_627_9)),
            ((4, 4, 1.2), c64(-0.425_186_375_653_460_96, 0.151_166_440_556_448_68)),
            ((3, 2, 0.8411), c64(-6.171_319_186_575_442e-6, -3.578_059_101_489_285e-5)),
            ((3, 2, 2.8), c64(-0.000_510_994_584_636_989_6, -0.002_962_687_180_966_743_6)),
            ((8, 2, 0.4), c64(-0.069_252_054_016_947_92, -0.401_515_356_248_603_5)),
            ((1000, 2, 9e-9), c64(2.144_784_124_630_156, 12.435_208_949_419_4)),
        ],
    );
    xsref::assert_close(
        spin_sph_harm_y(1, 8, 1, 2.681, 0.7),
        c64(-0.364_161_652_582_281_9, -0.306_729_128_580_288_8),
        2e-15,
        (1, 8, 1),
    );
    xsref::assert_close(
        spin_sph_harm_y(-2, 2, 2, 1.2, 1e300),
        c64(-0.098_887_479_243_075_68, 0.275_475_125_402_602_05),
        2e-15,
        (-2, 2, 2),
    );
    assert_eq!(spin_sph_harm_y(-2, 2, -2, 0.0, 0.7), c64(0.0, 0.0));
    let tiny = f64::from_bits(1);
    assert_eq!(spin_sph_harm_y(-2, 2, 1, tiny, 0.0), c64(tiny, 0.0));
    assert_eq!(spin_sph_harm_y(-2, 2, 1, 2.0 * tiny, 1.1), c64(tiny, tiny));
    assert_eq!(spin_sph_harm_y(-1, 2, 1, 0.0, tiny), c64(-0.630_783_130_505_040_1, -tiny));
    let y = |s, m| spin_sph_harm_y(s, 4, m, 1.2, 0.7);
    assert_eq!(y(0, -3), sph_harm_y(4, -3, 1.2, 0.7));
    xsref::assert_close(y(-2, 3).conj(), -y(2, -3), 2e-15, (-2, 3));
    xsref::assert_close(y(1, -3).conj(), y(-1, 3), 2e-15, (1, -3));
    assert_eq!(y(-5, 1), c64(0.0, 0.0));
    assert_eq!(y(-2, 5), c64(0.0, 0.0));
    xsref::assert_nan(
        |(theta, phi)| spin_sph_harm_y(-2, 2, 2, theta, phi),
        &[(f64::NAN, 0.0), (1.0, f64::INFINITY)],
    );
}
