xsref::tests! {
    test_iv_ratio: "iv_ratio", "d_d-d", |x| xsf::iv_ratio(x[0], x[1]);
    test_iv_ratio_c: "iv_ratio_c", "d_d-d", |x| xsf::iv_ratio_c(x[0], x[1]);
}

#[test]
fn test_iv_ratio_half() {
    // I_{1/2}(x) / I_{-1/2}(x) = tanh(x)
    xsref::assert_close(xsf::iv_ratio(0.5, 3.0), 3.0_f64.tanh(), 0.0, (0.5, 3.0));
}

#[test]
fn test_iv_ratioinv() {
    let iv_ratioinv = |(v, r)| xsf::iv_ratioinv(v, r);
    // x such that besseli(v, x) / besseli(v - 1, x) == r (mpmath, then Arb for the last two).
    xsref::assert_cases(
        iv_ratioinv,
        1e-15,
        &[
            ((0.5, 0.5), 0.549_306_144_334_054_9),
            ((0.75, 1e-10), 1.5e-10),
            ((1.0, 0.5), 1.159_319_920_750_138_3),
            ((2.5, 0.1), 0.503_608_676_589_03),
            ((10.0, 0.9), 90.499_984_217_183_92),
            ((100.0, 0.999), 99_450.725_114_819_78),
            ((20.0, 1e-162), 4e-161),
            ((0.6, 1e-308), 1.2e-308),
        ],
    );
    xsref::assert_cases(iv_ratioinv, 0.0, &[((3.0, 0.0), 0.0), ((3.0, 1.0), f64::INFINITY)]);
    xsref::assert_nan(
        iv_ratioinv,
        &[(0.25, 0.5), (f64::INFINITY, 0.5), (3.0, 1.5), (3.0, f64::NAN)],
    );
}
