use xsf::{kolmogn1, kolmogn1c};

#[test]
fn endpoints() {
    for (n, x, cdf) in [
        (1, 0.75, 0.5),
        (3, f64::NEG_INFINITY, 0.0),
        (3, 1.0 / 6.0, 0.0),
        (2, 0.25, 0.0),
        (2, 1.0, 1.0),
        (2, f64::INFINITY, 1.0),
    ] {
        assert_eq!(kolmogn1(n, x), cdf);
        assert_eq!(kolmogn1c(n, x), 1.0 - cdf);
    }
    let above = f64::from_bits(0.25_f64.to_bits() + 1);
    assert_eq!(kolmogn1(2, above), 2.0_f64.powi(-105));
    for (n, x) in [(0, 0.5), (-1, 2.0), (1, f64::NAN)] {
        assert!(kolmogn1(n, x).is_nan());
        assert!(kolmogn1c(n, x).is_nan());
    }
}

#[test]
fn exact_durbin_rationals() {
    for (n, x, cdf, sf) in [
        (2, 0.375, 1.0 / 8.0, 7.0 / 8.0),
        (3, 0.375, 43.0 / 128.0, 85.0 / 128.0),
        (3, 0.5, 2.0 / 3.0, 1.0 / 3.0),
        (3, 0.75, 31.0 / 32.0, 1.0 / 32.0),
        (5, 0.25, 777.0 / 5000.0, 4223.0 / 5000.0),
        (8, 0.3125, 0.658_196_285_367_012, 0.341_803_714_632_988),
        (10, 0.4375, 0.970_645_815_696_634_3, 0.029_354_184_303_365_668),
    ] {
        xsref::np_assert_allclose!([kolmogn1(n, x), kolmogn1c(n, x)], [cdf, sf], rtol = 1e-13);
    }
}

#[test]
fn upper_tail() {
    assert_eq!(kolmogn1(64, 0.75), 1.0);
    assert!(kolmogn1c(64, 0.75) > 0.0);
    assert_eq!(kolmogn1c(256, 0.96875), 0.0);
    assert_eq!(kolmogn1c(32, 0.984_375), 2.0_f64.powi(-191));
    assert_eq!(kolmogn1c(600, 0.727), f64::from_bits(3));
}

#[test]
fn miller_switch() {
    for (n, x, sf) in
        [(256, 0.125_f64, 6.042_239_542_027_796e-4), (1024, 0.0625, 6.401_643_809_063_172e-4)]
    {
        let below = f64::from_bits(x.to_bits() - 1);
        assert!(kolmogn1(n, below) <= kolmogn1(n, x));
        assert!(kolmogn1c(n, below) >= kolmogn1c(n, x));
        xsref::np_assert_allclose!([kolmogn1c(n, x)], [sf], rtol = 2e-12, atol = 0.0);
    }
}

#[test]
fn adaptive_tail() {
    // Exact Smirnov sum in the disjoint tail. The sum starts at stride two.
    let sf = 3.012_834_944_263_720_7e-237;
    xsref::np_assert_allclose!([kolmogn1c(1024, 0.5)], [sf], rtol = 1e-13, atol = 0.0);
}

#[test]
fn spectral_arb() {
    for (n, x, cdf, sf) in [
        (141, 0.125, 0.977_745_295_636_568_7, 0.022_254_704_363_431_31),
        (100_000, 0.005, 0.986_569_179_088_361_2, 0.013_430_820_911_638_805),
        (2_000_000, 3.750_000_000_375e-5, 1.023_252_632_812_392_8e-188, 1.0),
    ] {
        xsref::np_assert_allclose!([kolmogn1(n, x), kolmogn1c(n, x)], [cdf, sf], rtol = 2e-12);
    }
}
