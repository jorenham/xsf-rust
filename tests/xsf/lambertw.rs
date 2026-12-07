use core::f64::consts::E;
use num_complex::c64;
use num_traits::ToPrimitive;

xsref::tests! {
    test_lambertw_c64: "lambertw", "cd_p_d-cd", |x| {
        xsf::lambertw(c64(x[0], x[1]), x[2].to_isize().unwrap(), x[3])
    };
}

#[test]
fn test_lambertw_values() {
    // mpmath: lambertw(z, k)
    for (z, k, expected) in [
        (10.0, 0, 1.745_528_002_740_699_4),
        (1e100, 0, 224.843_106_445_118_5),
        (-0.2, 0, -0.259_171_101_819_073_77),
        (0.01, 0, 0.009_901_473_843_595_012),
        (-0.2, -1, -2.542_641_357_773_526_5),
        (-1e-300, -1, -697.322_776_295_460_1),
        (-1e-320, -1, -743.438_526_972_854_4),
    ] {
        let w = xsf::lambertw(c64(z, 0.0), k, 1e-8);
        assert_eq!(w.im, 0.0);
        xsref::np_assert_allclose!([w.re], [expected], rtol = 1e-15);
    }

    // Arb references evaluated at the exact f64 inputs.
    for (delta, im, k, re_w, im_w) in [
        (1e-15, 1e-14, 0, -0.999_999_826_803_107_7, 1.569_474_746_734_585_7e-7),
        (1e-14, 1e-14, -1, -1.000_000_255_989_050_2, -1.061_874_514_334_981_1e-7),
        (1e-14, -1e-14, 1, -1.000_000_255_989_050_2, 1.061_874_514_334_981_1e-7),
        (0.0, -0.0, -1, -1.0, -8.220_079_714_836_618e-9),
        (-1e-16, -0.0, 1, -0.999_999_999_999_999_8, 2.590_655_371_123_972_4e-8),
        (1e-16, 0.0, 0, -0.999_999_976_848_108_2, 0.0),
        (1e-16, 0.0, -1, -1.000_000_023_151_892_2, 0.0),
        (1e-16, -0.0, -1, -1.000_000_023_151_892_2, 0.0),
    ] {
        let w = xsf::lambertw(c64(-1.0 / E + delta, im), k, 1e-14);
        xsref::np_assert_allclose!([w.re, w.im], [re_w, im_w], rtol = 1e-13);
    }
}

#[test]
fn test_lambertw_bp() {
    // Arb references evaluated at the exact f64 deltas.
    let below_inv_e = (1.0 / core::f64::consts::E).next_down();
    for (delta, k, expected) in [
        (f64::from_bits(1), 0, 5.182_682_060_779_231e-162),
        (1e-300, -1, -2.331_643_981_597_124_3e-150),
        (1e-20, 0, 2.331_643_981_415_905_4e-10),
        (1e-20, -1, -2.331_643_981_778_343e-10),
        (0.01199, 0, 0.235_830_497_040_633_27),
        (0.01199, -1, -0.279_978_206_432_679_8),
        (0.012, 0, 0.235_921_524_213_949_07),
        (0.012, -1, -0.280_106_643_841_053_3),
        (0.35, -1, -4.778_195_138_215_537),
        (below_inv_e, -1, -40.406_863_829_595_71),
        (0.37, 0, 1.002_116_076_308_609_4),
        (1e300, 0, 685.247_208_629_760_8),
    ] {
        let actual = xsf::lambertw_bp(delta, k);
        assert!(
            (actual - expected).abs() <= 4e-15 * expected.abs(),
            "lambertw_bp({delta}, {k}) = {actual:e}, expected {expected:e}"
        );
    }
}

#[test]
fn test_lambertw_bp_domain() {
    for k in [0, -1] {
        assert_eq!(xsf::lambertw_bp(0.0, k).to_bits(), 0);
        assert_eq!(xsf::lambertw_bp(-0.0, k).to_bits(), 0);
        assert!(xsf::lambertw_bp(-0.001, k).is_nan());
        assert!(xsf::lambertw_bp(f64::NAN, k).is_nan());
    }
    assert_eq!(xsf::lambertw_bp(f64::INFINITY, 0), f64::INFINITY);
    assert!(xsf::lambertw_bp(1.0 / core::f64::consts::E, -1).is_nan());
    assert!(xsf::lambertw_bp(f64::INFINITY, -1).is_nan());
    assert!(xsf::lambertw_bp(0.001, 1).is_nan());
    assert!(xsf::lambertw_bp(0.0, -2).is_nan());
}
