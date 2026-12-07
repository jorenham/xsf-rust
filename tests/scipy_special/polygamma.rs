//! Translated from `scipy.special.tests.TestPolygamma` at
//! <https://github.com/scipy/scipy/blob/38ecfef/scipy/special/tests/test_basic.py#L4104-L4127>

use xsref::np_assert_allclose;

fn polygamma((n, x): (u32, f64)) -> f64 {
    xsf::polygamma(n, x)
}

#[test]
fn test_polygamma() {
    let actual = [polygamma((2, 1.0)), polygamma((3, 1.0))];
    np_assert_allclose!(actual, [-2.404_113_806_3, 6.493_939_402_3], atol = 1.5e-10, rtol = 0.0);

    // Test polygamma(0, x) == psi(x)
    let x = [2.0, 3.0, 1.1e14];
    np_assert_allclose!(
        x.map(|x| xsf::polygamma(0, x)),
        x.map(xsf::digamma),
        atol = 1.5e-7,
        rtol = 0.0
    );

    // Test broadcasting
    let actual = [(0, 0.5), (1, 1.5), (2, 2.5)].map(polygamma);
    let expected = [-1.963_510_026_021_423_8, 0.934_802_200_544_679_3, -0.236_204_051_641_727_4];
    np_assert_allclose!(actual, expected, atol = 1.5e-7, rtol = 0.0);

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
        ],
    );
}
