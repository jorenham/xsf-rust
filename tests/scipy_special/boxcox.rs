// Ported from `scipy.special.tests.test_boxcox`

use xsref::assert_close_atol;

fn boxcox((x, lmbda): (f64, f64)) -> f64 {
    xsf::boxcox(x, lmbda)
}

fn boxcox1p((x, lmbda): (f64, f64)) -> f64 {
    xsf::boxcox1p(x, lmbda)
}

fn inv_boxcox((y, lmbda): (f64, f64)) -> f64 {
    xsf::inv_boxcox(y, lmbda)
}

fn inv_boxcox1p((y, lmbda): (f64, f64)) -> f64 {
    xsf::inv_boxcox1p(y, lmbda)
}

#[test]
fn test_boxcox_basic() {
    let x = [0.5, 1.0, 2.0, 4.0];

    // lambda = 0  =>  y = x.ln()
    assert_close_atol(x.map(|x| xsf::boxcox(x, 0.0)), x.map(f64::ln), 0.0, 1.5e-7, (x, 0.0));

    // lambda = 1  =>  y = x - 1
    assert_close_atol(x.map(|x| xsf::boxcox(x, 1.0)), x.map(|x| x - 1.0), 0.0, 1.5e-7, (x, 1.0));

    // lambda = 2  =>  y = 0.5*(x**2 - 1)
    let expected = x.map(|x| 0.5 * (x * x - 1.0));
    assert_close_atol(x.map(|x| xsf::boxcox(x, 2.0)), expected, 0.0, 1.5e-7, (x, 2.0));

    // x = 0 and lambda > 0  =>  y = -1 / lambda
    let lam = [0.5, 1.0, 2.0];
    let expected = lam.map(|l| -1.0 / l);
    assert_close_atol(lam.map(|l| xsf::boxcox(0.0, l)), expected, 0.0, 1.5e-7, (0.0, lam));

    xsref::assert_cases(
        boxcox,
        0.0,
        &[((0.0, 1e-20), -1e20), ((-0.0, 1e-300), -9.999_999_999_999_999e299)],
    );
}

#[test]
fn test_boxcox_underflow() {
    let x = 1.0 + 1e-15;
    xsref::assert_cases(boxcox, 1e-14, &[((x, 1e-306), x.ln())]);
}

#[test]
fn test_boxcox_nonfinite() {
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
    let expected = x.map(|x| f64::ln(1.0 + x));
    assert_close_atol(x.map(|x| xsf::boxcox1p(x, 0.0)), expected, 0.0, 1.5e-7, (x, 0.0));

    // lambda = 1  =>  y = x
    assert_close_atol(x.map(|x| xsf::boxcox1p(x, 1.0)), x, 0.0, 1.5e-7, (x, 1.0));

    // lambda = 2  =>  y = 0.5*((1+x)**2 - 1) = 0.5*x*(2 + x)
    let expected = x.map(|x| f64::midpoint(x * x, 2.0 * x));
    assert_close_atol(x.map(|x| xsf::boxcox1p(x, 2.0)), expected, 0.0, 1.5e-7, (x, 2.0));

    // x = -1 and lambda > 0  =>  y = -1 / lambda
    let lam = [0.5, 1.0, 2.0];
    let expected = lam.map(|l| -1.0 / l);
    assert_close_atol(lam.map(|l| xsf::boxcox1p(-1.0, l)), expected, 0.0, 1.5e-7, (-1.0, lam));

    xsref::assert_cases(
        boxcox1p,
        0.0,
        &[((-1.0, 1e-20), -1e20), ((-1.0, 1e-300), -9.999_999_999_999_999e299)],
    );
}

#[test]
fn test_boxcox1p_underflow() {
    xsref::assert_cases(boxcox1p, 1e-14, &[((1e-15, 1e-306), 1e-15), ((1e-306, 1e-18), 1e-306)]);
}

#[test]
fn test_boxcox1p_nonfinite() {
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
    // x = lambda
    let x = [0.0, 1.0, 2.0];
    assert_close_atol(x.map(|x| xsf::inv_boxcox(xsf::boxcox(x, x), x)), x, 0.0, 1.5e-7, x);
    assert_close_atol(x.map(|x| xsf::inv_boxcox1p(xsf::boxcox1p(x, x), x)), x, 0.0, 1.5e-7, x);

    // Arb references at the exact binary64 inputs.
    xsref::assert_cases(
        inv_boxcox,
        5e-16,
        &[
            ((-9.999_999_999_989, 0.1), 2.590_552_598_555_103_3e-120),
            ((-1.0 / 3.0, 3.0), 3.814_697_265_625e-6),
            (((-12.5_f64).next_up(), 0.08), 1.116_595_679_662_220_2e-199),
            ((-0.5, 5e-324), 0.606_530_659_712_633_4),
        ],
    );
    xsref::assert_cases(
        inv_boxcox1p,
        5e-16,
        &[
            ((-1e-6, 1e6), -3.763_357_911_610_705e-5),
            ((12.5_f64.next_down(), -0.08), 8.955_793_204_416_737e198),
        ],
    );
    let overflow = [
        ((176.319_165_710_688_7, -0.005_562_097_848_991_246), f64::MAX),
        ((186.398_309_418_169_62, -0.005_234_212_128_619_436_5), f64::INFINITY),
    ];
    xsref::assert_cases(inv_boxcox, 0.0, &overflow);
    xsref::assert_cases(inv_boxcox1p, 0.0, &overflow);
    xsref::assert_cases(
        inv_boxcox,
        0.0,
        &[
            (((-20.0_f64).next_up().next_up(), 0.05), 3.431_467_416_159e-311),
            ((-235.978_283_971_844_9, 0.004_026_802_950_232_187_5), 5e-324),
        ],
    );
    xsref::assert_nan(inv_boxcox, &[(-0.1, 10.0)]);
    xsref::assert_nan(inv_boxcox1p, &[(-0.1, 10.0)]);
}

#[test]
fn test_inv_boxcox1p_underflow() {
    xsref::assert_cases(inv_boxcox1p, 1e-14, &[((1e-15, 1e-306), 1e-15)]);
    // the limit for lambda * x -> 0 is expm1(x), not x (scipy/xsf#332)
    xsref::assert_cases(inv_boxcox1p, 1e-15, &[((1.0, 1e-160), 1.0_f64.exp_m1())]);
}

#[test]
fn test_boxcox_premature_overflow() {
    for (x, lmb) in [(100.0, 155.0), (0.01, -155.0)] {
        // test boxcox & inv_boxcox
        // (scipy's atol = eps is below rtol * |x| for these x)
        let y = xsf::boxcox(x, lmb);
        assert!(y.is_finite(), "{:?}", (x, lmb));
        xsref::assert_close(xsf::inv_boxcox(y, lmb), x, 1e-7, (x, lmb));

        // test boxcox1p & inv_boxcox1p
        let y = xsf::boxcox1p(x - 1.0, lmb);
        assert!(y.is_finite(), "{:?}", (x - 1.0, lmb));
        xsref::assert_close(xsf::inv_boxcox1p(y, lmb), x - 1.0, 1e-7, (x - 1.0, lmb));
    }
}
