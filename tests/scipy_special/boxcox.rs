fn map2<X1, X2, Y, const N: usize>(f: fn(X1, X2) -> Y, x1: &[X1; N], x2: &[X2; N]) -> [Y; N]
where
    X1: Copy,
    X2: Copy,
{
    core::array::from_fn(|i| f(x1[i], x2[i]))
}

// Ported from `scipy.special.tests.test_boxcox`

#[test]
fn test_boxcox_basic() {
    let x = [0.5, 1.0, 2.0, 4.0];

    // lambda = 0  =>  y = x.ln()
    let y = map2(xsf::boxcox, &x, &[0.0; 4]);
    let expected = x.map(f64::ln);
    xsref::np_assert_allclose!(&y, &expected, atol = 1.5e-7);

    // lambda = 1  =>  y = x - 1
    let y = map2(xsf::boxcox, &x, &[1.0; 4]);
    let expected = x.map(|xi| xi - 1.0);
    xsref::np_assert_allclose!(&y, &expected, atol = 1.5e-7);

    // lambda = 2  =>  y = 0.5*(x**2 - 1)
    let y = map2(xsf::boxcox, &x, &[2.0; 4]);
    let expected = x.map(|xi| 0.5 * (xi * xi - 1.0));
    xsref::np_assert_allclose!(&y, &expected, atol = 1.5e-7);

    // x = 0 and lambda > 0  =>  y = -1 / lambda
    let lam = [0.5, 1.0, 2.0];
    let y = map2(xsf::boxcox, &[0.0; 3], &lam);
    let expected = lam.map(|l| -1.0 / l);
    xsref::np_assert_allclose!(&y, &expected, atol = 1.5e-7);

    assert_eq!(xsf::boxcox(0.0, 1e-20), -1e20);
    assert_eq!(xsf::boxcox(-0.0, 1e-300), -9.999_999_999_999_999e299);
}

#[test]
fn test_boxcox_underflow() {
    let x = 1.0 + 1e-15;
    let lmbda = 1e-306;
    let y = xsf::boxcox(x, lmbda);
    xsref::np_assert_allclose!(&[y], &[x.ln()], rtol = 1e-14);
}

#[test]
fn test_boxcox_nonfinite() {
    let boxcox = |(x, lmbda)| xsf::boxcox(x, lmbda);
    // x < 0  =>  y = nan
    xsref::assert_nan(boxcox, &[(-1.0, 0.5), (-1.0, 2.0), (-0.5, -1.5)]);

    // x = 0 and lambda <= 0  =>  y = -inf
    xsref::assert_cases(
        boxcox,
        0.0,
        &[((0.0, -2.5), f64::NEG_INFINITY), ((0.0, 0.0), f64::NEG_INFINITY)],
    );
}

#[test]
fn test_boxcox1p_basic() {
    let x = [-0.25, -1e-20, 0.0, 1e-20, 0.25, 1.0, 3.0];

    // lambda = 0  =>  y = log(1+x)
    let y = map2(xsf::boxcox1p, &x, &[0.0; 7]);
    let expected = x.map(|xi| (1.0 + xi).ln());
    xsref::np_assert_allclose!(&y, &expected, atol = 1.5e-7);

    // lambda = 1  =>  y = x
    let y = map2(xsf::boxcox1p, &x, &[1.0; 7]);
    xsref::np_assert_allclose!(&y, &x, atol = 1.5e-7);

    // lambda = 2  =>  y = 0.5*((1+x)**2 - 1) = 0.5*x*(2 + x)
    let y = map2(xsf::boxcox1p, &x, &[2.0; 7]);
    let expected = x.map(|xi| f64::midpoint(xi * xi, 2.0 * xi));
    xsref::np_assert_allclose!(&y, &expected, atol = 1.5e-7);

    // x = -1 and lambda > 0  =>  y = -1 / lambda
    let lam = [0.5, 1.0, 2.0];
    let y = map2(xsf::boxcox1p, &[-1.0; 3], &lam);
    let expected = lam.map(|l| -1.0 / l);
    xsref::np_assert_allclose!(&y, &expected, atol = 1.5e-7);

    assert_eq!(xsf::boxcox1p(-1.0, 1e-20), -1e20);
    assert_eq!(xsf::boxcox1p(-1.0, 1e-300), -9.999_999_999_999_999e299);
}

#[test]
fn test_boxcox1p_underflow() {
    let x = [1e-15, 1e-306];
    let lmbda = [1e-306, 1e-18];
    let y = map2(xsf::boxcox1p, &x, &lmbda);
    xsref::np_assert_allclose!(&y, &x, rtol = 1e-14);
}

#[test]
fn test_boxcox1p_nonfinite() {
    let boxcox1p = |(x, lmbda)| xsf::boxcox1p(x, lmbda);
    // x < -1  =>  y = nan
    xsref::assert_nan(boxcox1p, &[(-2.0, 0.5), (-2.0, 2.0), (-1.5, -1.5)]);

    // x = -1 and lambda <= 0  =>  y = -inf
    xsref::assert_cases(
        boxcox1p,
        0.0,
        &[((-1.0, -2.5), f64::NEG_INFINITY), ((-1.0, 0.0), f64::NEG_INFINITY)],
    );
}

#[test]
fn test_inv_boxcox() {
    let x = [0.0, 1.0, 2.0];
    let lam = [0.0, 1.0, 2.0];
    let y = map2(xsf::boxcox, &x, &lam);
    let x2 = map2(xsf::inv_boxcox, &y, &lam);
    xsref::np_assert_allclose!(&x, &x2, atol = 1.5e-7);

    let x = [0.0, 1.0, 2.0];
    let lam = [0.0, 1.0, 2.0];
    let y = map2(xsf::boxcox1p, &x, &lam);
    let x2 = map2(xsf::inv_boxcox1p, &y, &lam);
    xsref::np_assert_allclose!(&x, &x2, atol = 1.5e-7);

    // Arb references at the exact binary64 inputs.
    for (y, lambda, expected) in [
        (-9.999_999_999_989, 0.1, 2.590_552_598_555_103_3e-120),
        (-1.0 / 3.0, 3.0, 3.814_697_265_625e-6),
        ((-12.5_f64).next_up(), 0.08, 1.116_595_679_662_220_2e-199),
    ] {
        xsref::np_assert_allclose!(&[xsf::inv_boxcox(y, lambda)], &[expected], rtol = 5e-16);
    }
    for (y, lambda, expected) in [
        (-1e-6, 1e6, -3.763_357_911_610_705e-5),
        (12.5_f64.next_down(), -0.08, 8.955_793_204_416_737e198),
    ] {
        xsref::np_assert_allclose!(&[xsf::inv_boxcox1p(y, lambda)], &[expected], rtol = 5e-16);
    }
    assert_eq!(xsf::inv_boxcox((-20.0_f64).next_up().next_up(), 0.05), 3.431_467_416_159e-311);
    for (y, lambda, expected) in [
        (176.319_165_710_688_7, -0.005_562_097_848_991_246, f64::MAX),
        (186.398_309_418_169_62, -0.005_234_212_128_619_436_5, f64::INFINITY),
    ] {
        assert_eq!(xsf::inv_boxcox(y, lambda), expected);
        assert_eq!(xsf::inv_boxcox1p(y, lambda), expected);
    }
    assert_eq!(xsf::inv_boxcox(-235.978_283_971_844_9, 0.004_026_802_950_232_187_5), 5e-324);
    assert!(xsf::inv_boxcox(-0.1, 10.0).is_nan());
    assert!(xsf::inv_boxcox1p(-0.1, 10.0).is_nan());
}

#[test]
fn test_inv_boxcox1p_underflow() {
    let x = 1e-15;
    let lam = 1e-306;
    let y = xsf::inv_boxcox1p(x, lam);
    xsref::np_assert_allclose!(&[y], &[x], rtol = 1e-14);

    // the limit for lambda * x -> 0 is expm1(x), not x (scipy/xsf#332)
    let y = xsf::inv_boxcox1p(1.0, 1e-160);
    xsref::np_assert_allclose!(&[y], &[1.0_f64.exp_m1()], rtol = 1e-15);
}

#[test]
fn test_boxcox_premature_overflow() {
    let x = [100.0, 0.01];
    let lmb = [155.0, -155.0];

    // test boxcox & inv_boxcox
    let y = map2(xsf::boxcox, &x, &lmb);
    assert!(y.iter().all(|&v| v.is_finite()));
    let x_inv = map2(xsf::inv_boxcox, &y, &lmb);
    xsref::np_assert_allclose!(&x_inv, &x, rtol = 1e-7, atol = f64::EPSILON);

    // test boxcox1p & inv_boxcox1p
    let x1m = x.map(|v| v - 1.0);
    let y1p = map2(xsf::boxcox1p, &x1m, &lmb);
    assert!(y1p.iter().all(|&v| v.is_finite()));
    let x1p_inv = map2(xsf::inv_boxcox1p, &y1p, &lmb);
    xsref::np_assert_allclose!(&x1p_inv, &x1m, rtol = 1e-7, atol = f64::EPSILON);
}
