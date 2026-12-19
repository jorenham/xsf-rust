use num_complex::c64;

use crate::DENORM_MIN;

xsref::tests! {
    test_log1p_f64: "log1p", "d-d", |x| xsf::log1p(x[0]);
    test_log1p_c64: "log1p", "cd-cd", |x| xsf::log1p(c64(x[0], x[1]));
    test_log1pmx_f64: "log1pmx", "d-d", |x| xsf::log1pmx(x[0]);
    test_xlogy_f64: "xlogy", "d_d-d", |x| xsf::xlogy(x[0], x[1]);
    test_xlogy_c64: "xlogy", "cd_cd-cd", |x| xsf::xlogy(c64(x[0], x[1]), c64(x[2], x[3]));
    test_xlog1py_f64: "xlog1py", "d_d-d", |x| xsf::xlog1py(x[0], x[1]);
    test_xlog1py_c64: "xlog1py", "cd_cd-cd", |x| xsf::xlog1py(c64(x[0], x[1]), c64(x[2], x[3]));
}

#[test]
fn test_log1pmx_subnormal() {
    // -x^2/2 = -3.1e-324 rounds to the smallest subnormal.
    assert_eq!(xsf::log1pmx(2.5e-162), -DENORM_MIN);
}

#[test]
fn test_log1p_c64_double_double() {
    // |1 + z|^2 = 1 + 2^-50 exactly
    let z = c64(-2f64.powi(-25), 2f64.powi(-12));
    xsref::assert_close(xsf::log1p(z).re, 0.5 * 2f64.powi(-50).ln_1p(), 1e-15, z);
}

#[test]
fn test_xlogy_xlog1py_zero() {
    let xlogy = |(x, y)| xsf::xlogy(x, y);
    xsref::assert_cases(xlogy, 0.0, &[((0.0, f64::INFINITY), 0.0), ((0.0, f64::NAN), f64::NAN)]);
    xsref::assert_close(xsf::xlog1py(0.0, -1.0), 0.0, 0.0, (0.0, -1.0));
    let zero = c64(0.0, 0.0);
    xsref::assert_close(xsf::xlogy(zero, zero), zero, 0.0, (zero, zero));
}
