use xsf::{rgamma, whittaker_m, whittaker_w};

#[test]
fn test_whittaker_m() {
    // Arb at 256 bits, DLMF 13.14.2.
    xsref::assert_cases(
        |(kappa, mu, z)| whittaker_m(kappa, mu, z).unwrap(),
        2e-14,
        &[
            ((2.0, 0.5, 0.0), 0.0),
            ((0.3, 1.2, 2.5), 4.544_280_411_483_155),
            ((-2.5, 0.75, 10.0), 19_058.509_784_425_57),
            ((1.5, -1.25, 0.5), 2.851_477_396_577_269_8),
            ((4.0, 3.0, 0.001), 3.160_471_145_436_143e-11),
            ((-5.0, -7.75, 100.0), 1.904_081_167_025_408_3e20),
            ((0.3, 1.2, 800.0), 2.359_228_687_362_920_7e173),
            ((0.3, 1.2, 1400.0), 3.876_053_830_464_739e303),
            // M_{0,1/2}(z) = 2 sinh(z/2), with 1/2 + μ - κ = 1 exact
            ((0.0, 0.5, 800.0), 5.221_469_689_764_144e173),
            ((10.0, 9.5, 1490.0), 1.522_206_829_830_249e-292),
            // 1/2 + μ - κ = -2^-53 at these binary64 inputs
            ((1.1, 0.6, 100.0), -4_092.618_677_575_549),
            ((1.1, 0.6, 800.0), -4.103_034_939_429_108_3e154),
        ],
    );
    // M_{κ,-κ-1/2}(z) = e^{z/2} z^{-κ} (DLMF 13.18.3).
    xsref::assert_close(
        whittaker_m(0.25, -0.75, 3.0).unwrap(),
        1.5_f64.exp() / 3.0_f64.powf(0.25),
        2e-15,
        (),
    );
    xsref::assert_nan(
        |(kappa, mu, z)| whittaker_m(kappa, mu, z).unwrap(),
        &[
            (0.0, -0.5, 3.0),
            (1.0, -1.5, 2.0),
            (0.3, 1.2, -1.0),
            (f64::NAN, 1.2, 1.0),
            (f64::INFINITY, 1.2, 1.0),
        ],
    );
    // Limits at z = 0 (DLMF 13.14.14) and z = ∞ (DLMF 13.14.20)
    assert_eq!(whittaker_m(0.3, -0.7, 0.0), Some(f64::INFINITY));
    assert_eq!(whittaker_m(0.3, 1.2, f64::INFINITY), Some(f64::INFINITY));
    assert_eq!(whittaker_m(0.3, -1.1, f64::INFINITY), Some(f64::NEG_INFINITY));
    assert_eq!(whittaker_m(2.0, 0.5, f64::INFINITY), Some(0.0));
    // 1/2 + μ - κ = -2 - 2^-52, just below a pole of Γ
    assert_eq!(whittaker_m(3.25, 0.75 - f64::EPSILON, f64::INFINITY), Some(f64::NEG_INFINITY));
    // 1/2 + μ - κ = -10^20 + 1.75 and -10^20 + 3, where |a.lo| > 1
    assert_eq!(whittaker_m(1e20, 1.25, f64::INFINITY), Some(f64::NEG_INFINITY));
    assert_eq!(whittaker_m(1e20, 2.5, f64::INFINITY), Some(0.0));
    assert_eq!(whittaker_m(318.0, -11.8, 1410.0), None);
}

#[test]
fn test_whittaker_w() {
    // Arb at 256 bits, DLMF 13.14.3 and its limits at z = 0 (DLMF 13.14.15 - 13.14.19).
    xsref::assert_cases(
        |(kappa, mu, z)| whittaker_w(kappa, mu, z).unwrap(),
        2e-14,
        &[
            ((0.3, 0.25, 0.0), 0.0),
            ((2.0, 0.5, 0.0), 0.0),
            ((3.0, 1.5, 0.0), 0.0),
            ((0.3, 1.2, 2.5), 0.588_353_713_027_313_9),
            ((0.3, -1.2, 2.5), 0.588_353_713_027_313_9),
            ((-2.5, 0.25, 0.01), 0.160_088_764_637_377_74),
            ((5.0, 2.5, 30.0), 4.311_387_305_152_733),
            ((3.0, 1.5, 6.0), 3.584_668_922_486_204),
            ((-1.5, 4.0, 0.1), 129_977.907_855_464_17),
            ((7.5, -0.75, 300.0), 2.304_315_274_331_063e-47),
            ((10.0, 0.0, 1500.0), 1.032_197_442_646_035_6e-294),
            ((10.0, -9.5, 1488.0), 4.082_580_680_506_289e-292),
        ],
    );
    // W_{κ,1/2}(0) = 1/Γ(1 - κ) (DLMF 13.14.17).
    assert_eq!(whittaker_w(0.25, -0.5, 0.0), Some(rgamma(0.75)));
    xsref::assert_nan(
        |(kappa, mu, z)| whittaker_w(kappa, mu, z).unwrap(),
        &[(0.3, 1.2, -1.0), (0.3, f64::NAN, 1.0), (f64::INFINITY, 1.2, 1.0)],
    );
    // Limits at z = 0 (DLMF 13.14.15, 1/2 + μ - κ = -2^-53 in the second) and z = ∞ (13.14.21)
    assert_eq!(whittaker_w(0.3, 1.2, 0.0), Some(f64::INFINITY));
    assert_eq!(whittaker_w(1.1, 0.6, 0.0), Some(f64::NEG_INFINITY));
    assert_eq!(whittaker_w(0.3, 1.2, f64::INFINITY), Some(0.0));
    // 1/2 + μ - κ = -2 - 2^-52 and -2 + 2^-53, on either side of a pole of Γ
    assert_eq!(whittaker_w(3.25, 0.75 - f64::EPSILON, 0.0), Some(f64::NEG_INFINITY));
    assert_eq!(whittaker_w(3.25, 0.75 + 0.5 * f64::EPSILON, 0.0), Some(f64::INFINITY));
    assert_eq!(whittaker_w(-82.2, 88.9, 2.88), None);
}
