use xsf::{logint, offset_logint, riemann_r};

// Arb at the exact binary64 inputs, using Gram's series for R.
#[test]
fn test_logint() {
    let mu = 1.451_369_234_883_381_f64;
    xsref::assert_nan(logint, &[f64::NAN, -1.0, 0.0]);
    xsref::assert_cases(
        logint,
        8e-16,
        &[
            (1e-300, -1.445_558_628_919_650_9e-303),
            (0.393_180_731_051_171_13, -0.245_575_937_514_823_43),
            (1.0_f64.next_down(), -36.159_584_904_775_57),
            (1.0, f64::NEG_INFINITY),
            (1.0_f64.next_up(), -35.466_437_724_215_62),
            (mu.next_down(), -4.664_960_632_351_544e-16),
            (mu, 1.295_849_770_299_869_3e-16),
            (2.0, 1.045_163_780_117_493),
            (10.0, 6.165_599_504_787_298),
            (1e18, 2.473_995_430_969_041_6e16),
            (1e24, 1.843_559_976_736_634_6e22),
            (f64::MAX, 2.536_315_701_167_842e305),
            (f64::INFINITY, f64::INFINITY),
        ],
    );
}

#[test]
fn test_offset_logint() {
    xsref::assert_nan(offset_logint, &[f64::NAN, 2.0_f64.next_down()]);
    xsref::assert_cases(
        offset_logint,
        8e-16,
        &[
            (2.0, 0.0),
            (2.0_f64.next_up(), 6.406_853_007_629_834e-16),
            (3.0, 1.118_424_814_549_699),
            (4.0, 1.922_421_314_921_558),
            (100.0, 29.080_977_803_962_14),
            (f64::INFINITY, f64::INFINITY),
        ],
    );
}

#[test]
fn test_riemann_r() {
    xsref::assert_nan(riemann_r, &[f64::NAN, -1.0, 0.0]);
    xsref::assert_cases(
        riemann_r,
        8e-16,
        &[
            (f64::from_bits(1), 5.307_080_937_705_042e-8),
            (0.5, 0.663_526_238_112_457_4),
            (1.0, 1.0),
            (100.0, 25.661_633_266_924_184),
            (1e10, 455_050_683.306_846_9),
            (1e50, 8.762_680_317_507_843e47),
            (f64::MAX, 2.536_315_701_167_842e305),
            (f64::INFINITY, f64::INFINITY),
        ],
    );
}
