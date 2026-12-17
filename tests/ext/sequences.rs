use num_bigint::{BigInt, BigUint};

#[cfg(feature = "num-rational")]
#[test]
fn test_bernoulli_exact() {
    use num_rational::Ratio;

    // OEIS A027641 and A027642
    let numer = [1, -1, 1, 0, -1, 0, 1, 0, -1, 0, 5, 0, -691];
    let denom = [1, 2, 6, 1, 30, 1, 42, 1, 30, 1, 66, 1, 2730];
    for (n, value) in xsf::bernoulli::<13>().into_iter().enumerate() {
        assert_eq!(xsf::bernoulli_exact(n), Ratio::new(BigInt::from(numer[n]), denom[n].into()));
        assert_eq!(value, f64::from(numer[n]) / f64::from(denom[n]));
    }

    let b = xsf::bernoulli_exact(200);
    assert_eq!(b.numer().magnitude().to_string().len(), 222);
    assert_eq!(b.denom(), &BigInt::from(1_366_530));
}

#[test]
fn test_euler_exact() {
    // OEIS A122045
    let expected = [1, 0, -1, 0, 5, 0, -61, 0, 1385, 0, -50_521, 0, 2_702_765];
    for (n, value) in xsf::euler::<13>().into_iter().enumerate() {
        assert_eq!(xsf::euler_exact(n), BigInt::from(expected[n]));
        assert_eq!(value, f64::from(expected[n]));
    }
}

#[test]
fn test_bell() {
    assert_eq!([0_u8, 1, 2, 3, 4, 5, 6].map(xsf::bell), [1, 1, 2, 5, 15, 52, 203]);
    assert_eq!(xsf::bell(9_u16), 21_147);
    assert_eq!(xsf::bell(15_u32), 1_382_958_545);
    assert_eq!(xsf::bell(25_u64), 4_638_590_332_229_999_353);
    assert_eq!(xsf::bell(42_u128), 35_742_549_198_872_617_291_353_508_656_626_642_567);
    assert_eq!(
        xsf::bell(BigUint::from(45_u16)).to_string(),
        "139258505266263669602347053993654079693415"
    );
}

#[test]
fn test_partition() {
    assert_eq!([0_u8, 1, 2, 3, 4, 5, 6].map(xsf::partition), [1, 1, 2, 3, 5, 7, 11]);
    assert_eq!(xsf::partition(16_u8), 231);
    assert_eq!(xsf::partition(43_u16), 63_261);
    assert_eq!(xsf::partition(127_u32), 3_913_864_295);
    assert_eq!(xsf::partition(416_u64), 17_873_792_969_689_876_004);
    assert_eq!(xsf::partition(1458_u128), 336_988_065_393_447_621_514_574_974_879_775_699_372);
    assert_eq!(
        xsf::partition(BigUint::from(1500_u16)).to_string(),
        "1329461690763193888825263136701886891117"
    );
}

#[test]
fn test_fibonacci() {
    assert_eq!([0_u8, 1, 2, 3, 4, 5, 6].map(xsf::fibonacci), [0, 1, 1, 2, 3, 5, 8]);
    assert_eq!(xsf::fibonacci(13_u8), 233);
    assert_eq!(xsf::fibonacci(24_u16), 46_368);
    assert_eq!(xsf::fibonacci(47_u32), 2_971_215_073);
    assert_eq!(xsf::fibonacci(93_u64), 12_200_160_415_121_876_738);
    assert_eq!(xsf::fibonacci(186_u128), 332_825_110_087_067_562_321_196_029_789_634_457_848);
    assert_eq!(
        xsf::fibonacci(BigUint::from(200_u16)).to_string(),
        "280571172992510140037611932413038677189525"
    );
}

#[test]
fn test_lucas() {
    assert_eq!([0_u8, 1, 2, 3, 4, 5, 6].map(xsf::lucas), [2, 1, 3, 4, 7, 11, 18]);
    assert_eq!(xsf::lucas(11_u8), 199);
    assert_eq!(xsf::lucas(23_u16), 64_079);
    assert_eq!(xsf::lucas(46_u32), 4_106_118_243);
    assert_eq!(xsf::lucas(92_u64), 16_860_207_025_497_407_047);
    assert_eq!(xsf::lucas(184_u128), 284_266_580_942_632_122_201_475_224_120_405_260_207);
    assert_eq!(
        xsf::lucas(BigUint::from(200_u16)).to_string(),
        "627376215338105766356982006981782561278127"
    );
}

#[test]
fn test_busy_beaver() {
    assert_eq!(
        [0, 1, 2, 3, 4, 5, 6, 7, u32::MAX].map(xsf::busy_beaver),
        [0, 1, 6, 21, 107, 47_176_870, u64::MAX, u64::MAX, u64::MAX]
    );
}
