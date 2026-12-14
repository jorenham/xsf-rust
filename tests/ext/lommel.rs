use xsf::{lommel_u, lommel_v};

#[test]
fn test_lommel_u() {
    // Arb at 1024 bits, defining series and its limits.
    xsref::assert_cases(
        |(n, w, z)| lommel_u(n, w, z).unwrap(),
        2e-14,
        &[
            ((0, 0.0, 0.0), 1.0),
            ((0, -0.0, 2.0), 0.223_890_779_141_235_67),
            ((2, 0.0, 2.0), 0.0),
            ((3, 2.0, -0.0), 0.158_529_015_192_103_5),
            ((-3, -1.0, -2.0), -0.394_366_743_948_578),
            ((-128, 1.0, 10.0), 9.165_837_875_004_595),
            ((-2, 2.0, 1.0), -0.315_167_899_253_739_56),
            ((2, 100.0, 100.0), -0.421_166_510_991_730_4),
            ((50, 100.0, 0.001), 1.475_202_190_164_914_7e20),
        ],
    );
    xsref::assert_close(
        lommel_u(1, 2.0, 1.0).unwrap() + lommel_v(1, 2.0, 1.0).unwrap(),
        1.25_f64.sin(),
        1e-15,
        (),
    );
    xsref::assert_nan(
        |(n, w, z)| lommel_u(n, w, z).unwrap(),
        &[(-1, 0.0, 1.0), (0, f64::NAN, 1.0), (1, 1.0, f64::INFINITY)],
    );
    assert_eq!(lommel_u(i32::MIN, 1.0, 2.0), None);
}

#[test]
fn test_lommel_v() {
    // Arb at 1024 bits, defining series and its limits.
    xsref::assert_cases(
        |(n, w, z)| lommel_v(n, w, z).unwrap(),
        2e-14,
        &[
            ((0, 1.0, 0.0), 1.0),
            ((-1, 4.0, 0.0), -2.0),
            ((3, 2.0, 0.0), 0.0),
            ((-2, 2.0, 1.0), -0.277_012_338_738_918_6),
            ((-128, 90.0, 1.0), 0.520_598_089_781_328_4),
            ((3, -1.0, -2.0), -0.827_440_595_639_838),
            ((1, 1000.0, 1000.0), 0.413_439_770_266_001_26),
            ((50, 0.01, 1.0), 1.467_845_807_092_262_5e20),
        ],
    );
    xsref::assert_close(
        lommel_v(0, 1.0, 2.0).unwrap() - lommel_u(2, 1.0, 2.0).unwrap(),
        2.5_f64.cos(),
        1e-15,
        (),
    );
    xsref::assert_nan(
        |(n, w, z)| lommel_v(n, w, z).unwrap(),
        &[(0, 0.0, 0.0), (1, -0.0, 1.0), (2, f64::INFINITY, 0.0), (0, 1.0, f64::NAN)],
    );
    assert_eq!(lommel_v(0, f64::MIN_POSITIVE, 4.0), None);
}
