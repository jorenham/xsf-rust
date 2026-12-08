xsref::tests! {
    test_gdtrib: "gdtrib", "d_d_d-d", |x| xsf::gdtrib(x[0], x[1], x[2]);
}

#[test]
fn test_gdtrib_adjacent_p() {
    // in decreasing order, as in Arb, although other adjacent `p` can still reverse by a few ulp
    let (p, x) = (0.721_501_767_635_344_3, 1.126_986_861_228_942_9);
    let ps = [p, f64::next_up(p)];
    let actual = ps.map(|p| xsf::gdtrib(1.0, p, x));
    xsref::assert_close(actual, [0.886_729_400_369_774, 0.886_729_400_369_773_7], 5e-16, (ps, x));
    assert!(actual[0] >= actual[1], "{actual:?} at {ps:?}, {x}");
}

#[test]
fn test_gdtria_gdtrix() {
    let gdtria = |(p, b, x)| xsf::gdtria(p, b, x);
    let gdtrix = |(a, b, p)| xsf::gdtrix(a, b, p);
    // reference values from scipy.special
    xsref::assert_cases(gdtria, 1e-7, &[((0.5, 2.0, 3.0), 0.559_448_996_672_220_4)]);
    xsref::assert_cases(gdtrix, 1e-7, &[((1.5, 2.5, 0.25), 0.891_534_269_810_721_3)]);
    xsref::assert_cases(gdtria, 0.0, &[((0.0, 0.0, 1.0), 0.0)]);
    // Arb, where the root of `gammaincinv` underflows
    xsref::assert_cases(gdtria, 1e-15, &[((1e-7, 0.02, 1e-100), 5.706_812_442_247_334_6e-251)]);
    xsref::assert_cases(gdtrix, 1e-15, &[((1e-100, 0.02, 1e-7), 5.706_812_442_247_334_6e-251)]);
    xsref::assert_cases(gdtrix, 1e-15, &[((1e-160, 0.02, 4e-7), 7.234_244_217_804_752e-161)]);
    let u = f64::from_bits(1);
    let cases = [((3.0 * u, 1.0, 2.0), 2.0 * u), ((0.5, 1e-309, 1.0), 0.0)];
    xsref::assert_cases(gdtria, 0.0, &cases);
    let cases = [((2.0, 1.0, 3.0 * u), 2.0 * u), ((1e-100, 1e-310, 0.5), 0.0)];
    xsref::assert_cases(gdtrix, 0.0, &cases);
    xsref::assert_nan(gdtria, &[(0.0, 0.0, f64::INFINITY), (0.5, 1.0, 0.0)]);
    xsref::assert_nan(gdtrix, &[(0.0, 0.0, 0.5), (f64::INFINITY, 1.0, 0.5)]);
}
