//! Translated from `scipy.special.tests.TestPolygamma` at
//! <https://github.com/scipy/scipy/blob/38ecfef/scipy/special/tests/test_basic.py#L4104-L4127>

fn polygamma((n, x): (u32, f64)) -> f64 {
    xsf::polygamma(n, x)
}

#[test]
fn test_polygamma() {
    let inputs = [(2, 1.0), (3, 1.0)];
    let expected = [-2.404_113_806_3, 6.493_939_402_3];
    xsref::assert_close_atol(inputs.map(polygamma), expected, 0.0, 1.5e-10, inputs);

    // Test polygamma(0, x) == psi(x)
    let x = [2.0, 3.0, 1.1e14];
    xsref::assert_close_atol(
        x.map(|x| xsf::polygamma(0, x)),
        x.map(xsf::digamma),
        0.0,
        1.5e-7,
        (0, x),
    );

    // Test broadcasting
    let inputs = [(0, 0.5), (1, 1.5), (2, 2.5)];
    let expected = [-1.963_510_026_021_423_8, 0.934_802_200_544_679_3, -0.236_204_051_641_727_4];
    xsref::assert_close_atol(inputs.map(polygamma), expected, 0.0, 1.5e-7, inputs);

    // Arb references for factors that leave the binary64 range (#3084, #3159).
    xsref::assert_cases(
        polygamma,
        1e-14,
        &[
            ((170, 100.0), -8.884_119_378_185_605e-36),
            ((200, 100.0), -9.125_424_691_096_223e-28),
            ((200, -99.5), -3.353_932_707_986_727e-28),
            ((172, -0.5), -7.337_003_656_221_51e280),
            ((170, -1024.5), -6.408_780_393_654_047e-208),
            ((170, -76.5), -6.947_109_342_848_36e-17),
            ((54, -765_186.5), -8.081_179_934_258_315e-249),
            ((134, 185.6), -2.140_038_666_696_463_3e-78),
            ((145, 126.2), 2.073_698_639_644_586_6e-55),
            ((139, 150.8), 1.687_337_338_739_792_3e-66),
            ((134, -184.5), -2.300_699_481_207_999e-78),
        ],
    );
}
