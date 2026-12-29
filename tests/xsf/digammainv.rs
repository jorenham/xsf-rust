#[test]
fn test_digammainv() {
    // mpmath: x such that digamma(x) == y
    xsref::assert_cases(
        xsf::digammainv,
        1e-14,
        &[
            (0.0, 1.461_632_144_968_362_2),
            (1.0, 3.203_171_468_376_931_2),
            (-1.0, 0.785_003_325_374_520_7),
            (-10.0, 0.104_357_198_770_116_51),
            (5.0, 148.912_878_356_218_87),
            (700.0, 1.014_232_054_735_004_5e304),
            // scipy/xsf#361: Newton cycles here, which used to return NaN
            (9.220_027_678_716_601, 10_097.843_801_671_605),
            // Rounding keeps the iterates moving around the root
            (16.0, 8_886_111.020_507_868),
        ],
    );
    xsref::assert_cases(
        xsf::digammainv,
        0.0,
        &[(f64::NAN, f64::NAN), (f64::NEG_INFINITY, 0.0), (710.0, f64::INFINITY)],
    );
}
