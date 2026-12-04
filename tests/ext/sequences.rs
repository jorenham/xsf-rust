use num_bigint::BigUint;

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
