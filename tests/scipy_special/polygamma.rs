//! Translated from `scipy.special.tests.TestPolygamma` at
//! <https://github.com/scipy/scipy/blob/38ecfef/scipy/special/tests/test_basic.py#L4104-L4127>

use xsref::np_assert_allclose;

#[test]
fn test_polygamma() {
    // poly2 = special.polygamma(2, 1)
    let poly2 = xsf::polygamma(2, 1.0);
    // poly3 = special.polygamma(3, 1)
    let poly3 = xsf::polygamma(3, 1.0);
    // assert_allclose(poly2, -2.4041138063, atol=1.5e-10, rtol=0)
    np_assert_allclose!([poly2], [-2.404_113_806_3], atol = 1.5e-10, rtol = 0.0);
    // assert_allclose(poly3, 6.4939394023, atol=1.5e-10, rtol=0)
    np_assert_allclose!([poly3], [6.493_939_402_3], atol = 1.5e-10, rtol = 0.0);

    // # Test polygamma(0, x) == psi(x)
    // x = [2, 3, 1.1e14]
    let x = [2.0, 3.0, 1.1e14];
    // assert_allclose(special.polygamma(0, x), special.psi(x),
    //                 atol=1.5e-7, rtol=0)
    np_assert_allclose!(
        x.map(|xi| xsf::polygamma(0, xi)),
        x.map(xsf::digamma),
        atol = 1.5e-7,
        rtol = 0.0
    );

    // # Test broadcasting
    // n = [0, 1, 2]
    let n: [u32; 3] = [0, 1, 2];
    // x = [0.5, 1.5, 2.5]
    let x = [0.5, 1.5, 2.5];
    // expected = [-1.9635100260214238, 0.93480220054467933,
    //             -0.23620405164172739]
    let expected = [-1.963_510_026_021_423_8, 0.934_802_200_544_679_3, -0.236_204_051_641_727_4];
    // assert_allclose(special.polygamma(n, x), expected, atol=1.5e-7, rtol=0)
    np_assert_allclose!(
        n.iter()
            .zip(x.iter())
            .map(|(&ni, &xi)| xsf::polygamma(ni, xi))
            .collect::<Vec<f64>>(),
        expected,
        atol = 1.5e-7,
        rtol = 0.0
    );

    // Arb references for factors that leave the binary64 range (#3084, #3159).
    np_assert_allclose!(
        [
            xsf::polygamma(170, 100.0),
            xsf::polygamma(200, 100.0),
            xsf::polygamma(200, -99.5),
            xsf::polygamma(172, -0.5),
            xsf::polygamma(170, -1024.5),
            xsf::polygamma(170, -76.5),
            xsf::polygamma(54, -765_186.5),
        ],
        [
            -8.884_119_378_185_605e-36,
            -9.125_424_691_096_223e-28,
            -3.353_932_707_986_727e-28,
            -7.337_003_656_221_51e280,
            -6.408_780_393_654_047e-208,
            -6.947_109_342_848_36e-17,
            -8.081_179_934_258_315e-249,
        ],
        rtol = 1e-14
    );
}
