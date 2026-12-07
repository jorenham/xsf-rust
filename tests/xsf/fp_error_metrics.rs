use num_complex::c64;

#[test]
fn test_extended_absolute_error_f64() {
    xsref::assert_cases(
        |(actual, expected)| xsf::extended_absolute_error(actual, expected),
        0.0,
        &[
            ((0.0, 0.0), 0.0),
            ((1.0, 0.0), 1.0),
            ((1.0, 2.0), 1.0),
            ((2.0, 1.0), 1.0),
            ((3.0, 1.0), 2.0),
        ],
    );
}

#[test]
fn test_extended_absolute_error_c64() {
    xsref::assert_cases(
        |(actual, expected)| xsf::extended_absolute_error(actual, expected),
        0.0,
        &[((c64(1.0, 1.0), c64(1.0, 1.0)), 0.0), ((c64(0.0, 0.0), c64(3.0, 4.0)), 5.0)],
    );
}

#[test]
fn test_extended_relative_error_f64() {
    xsref::assert_cases(
        |(actual, expected)| xsf::extended_relative_error(actual, expected),
        0.0,
        &[
            ((0.0, 0.0), 0.0),
            ((1.0, 0.0), f64::INFINITY),
            ((1.0, 2.0), 0.5),
            ((2.0, 1.0), 1.0),
            ((3.0, 1.0), 2.0),
        ],
    );
}

#[test]
fn test_extended_relative_error_c64() {
    xsref::assert_cases(
        |(actual, expected)| xsf::extended_relative_error(actual, expected),
        0.0,
        &[((c64(1.0, 1.0), c64(1.0, 1.0)), 0.0), ((c64(0.0, 0.0), c64(3.0, 4.0)), 1.0)],
    );
}
