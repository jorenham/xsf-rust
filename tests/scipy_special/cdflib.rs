use crate::DENORM_MIN;

fn stdtridf((p, t): (f64, f64)) -> f64 {
    xsf::stdtridf(p, t)
}

fn chdtriv((p, x): (f64, f64)) -> f64 {
    xsf::chdtriv(p, x)
}

fn fdtridfd((dfn, p, x): (f64, f64, f64)) -> f64 {
    xsf::fdtridfd(dfn, p, x)
}

fn chndtr((x, df, nc): (f64, f64, f64)) -> f64 {
    xsf::chndtr(x, df, nc)
}

fn chndtri((p, df, nc): (f64, f64, f64)) -> f64 {
    xsf::chndtri(p, df, nc)
}

fn chndtrinc((x, df, p): (f64, f64, f64)) -> f64 {
    xsf::chndtrinc(x, df, p)
}

fn ncfdtr((dfn, dfd, nc, f): (f64, f64, f64, f64)) -> f64 {
    xsf::ncfdtr(dfn, dfd, nc, f)
}

fn ncfdtri((dfn, dfd, nc, p): (f64, f64, f64, f64)) -> f64 {
    xsf::ncfdtri(dfn, dfd, nc, p)
}

fn ncfdtrinc((dfn, dfd, p, f): (f64, f64, f64, f64)) -> f64 {
    xsf::ncfdtrinc(dfn, dfd, p, f)
}

fn ncfdtridfd((dfn, p, nc, f): (f64, f64, f64, f64)) -> f64 {
    xsf::ncfdtridfd(dfn, p, nc, f)
}

fn nctdtr((df, nc, t): (f64, f64, f64)) -> f64 {
    xsf::nctdtr(df, nc, t)
}

fn nctdtrit((df, nc, p): (f64, f64, f64)) -> f64 {
    xsf::nctdtrit(df, nc, p)
}

fn nctdtridf((p, nc, t): (f64, f64, f64)) -> f64 {
    xsf::nctdtridf(p, nc, t)
}

fn nctdtrinc((df, p, t): (f64, f64, f64)) -> f64 {
    xsf::nctdtrinc(df, p, t)
}

#[test]
fn test_pdtrik() {
    // `TestPdtrik` in scipy/special/tests/test_cdflib.py
    xsref::assert_cases(
        |(p, m)| xsf::pdtrik(p, m),
        1e-15,
        &[
            ((1.897_610_755_368_228_5e-40, 100.0), 2.0),
            ((0.486_701_201_720_851_35, 100.0), 99.0),
            ((8.303_834_066_990_52e-69, 1000.0), 500.0),
            ((2.252_837_804_125_894e-227, 100_000.0), 90_000.0),
        ],
    );
    for m in [10.0, 50.0, 500.0] {
        let p = xsf::pdtr(5.0, m);
        xsref::assert_close(xsf::pdtrik(p, m), 5.0, 1e-15, (p, m));
    }
    assert_eq!(xsf::pdtrik(0.0, 0.5), 0.0);
    assert_eq!(xsf::pdtrik(0.0, f64::INFINITY), 0.0);
    assert_eq!(xsf::pdtrik(0.5, 0.0), 0.0);
    // p lies below pdtr(0, m) = exp(-m)
    assert_eq!(xsf::pdtrik(0.95, 1e-6), 0.0);
    xsref::assert_nan(|(p, m)| xsf::pdtrik(p, m), &[(0.5, f64::INFINITY), (1.0, 1.0)]);
}

#[test]
fn test_stdtridf() {
    // `test_students_t_functions_spot_checks` in scipy/special/tests/test_cdflib.py
    xsref::assert_cases(
        stdtridf,
        1e-9,
        &[
            ((0.999_999_205_223_412_2, 10.0), 10.0),
            ((7.947_765_877_982_061e-7, -10.0), 10.0),
            ((0.000_159_154_929_828_985_4, -2000.0), 1.0),
            ((0.022_885_173_246_625_867, -2.0), 1000.0),
            ((0.999_999_661_637_181_8, 5.0), 1000.0),
            ((7.687_343_722_021_527e-142, -30.0), 1000.0),
        ],
    );
    xsref::assert_nan(stdtridf, &[(0.5, 0.0), (1.5, 1.0)]);
    // p is below stdtr(0+, 1) = 1/2, or above stdtr(inf, 1) = ndtr(1)
    assert_eq!(xsf::stdtridf(0.1, 1.0), 0.0);
    xsref::assert_close(xsf::stdtridf(0.9, 1.0), f64::INFINITY, 0.0, (0.9, 1.0));
    // the limits where stdtr is smallest or largest
    assert_eq!(xsf::stdtridf(0.0, 1.0), 0.0);
    assert_eq!(xsf::stdtridf(1.0, -1.0), 0.0);
    xsref::assert_close(xsf::stdtridf(0.0, -40.0), f64::INFINITY, 0.0, (0.0, -40.0));
}

#[test]
fn test_stdtridf_subnormal_p() {
    let p = f64::from_bits(4_212_343_074_059_340);
    let t = -37.52116;
    let lower_p = xsf::stdtridf(p, t);
    let higher_p = xsf::stdtridf(p.next_up(), t);
    assert!(lower_p > higher_p);

    // Arb roots at the exact binary64 inputs, with room for rounding in the log residual.
    xsref::assert_cases(
        stdtridf,
        2e-14,
        &[
            ((DENORM_MIN, -38.95), 29_815.166_207_337_083),
            ((DENORM_MIN, -1e155), 2.084_061_468_230_575),
            ((f64::from_bits(217_544_218_796_592), -37.6), 8.518_900_047_243_995e17),
        ],
    );
    xsref::assert_close(lower_p, 33_299_770_086_340.285, 2e-14, (p, t));
    xsref::assert_close(higher_p, 33_299_769_555_825.633, 2e-14, (p.next_up(), t));
    xsref::assert_cases(stdtridf, 0.0, &[((DENORM_MIN, -38.46), f64::INFINITY)]);
}

#[test]
fn test_stdtridf_huge_df() {
    // exact roots for these p (mpmath), where one ulp of p moves df by ~4 df eps / t^4
    xsref::assert_cases(
        stdtridf,
        5e-3,
        &[
            ((5.725_571_223_867_866e-300, -37.0), 1_999_999_827_619_752.5),
            ((2.753_624_118_617_303_3e-89, -20.0), 9_999_917_217_535_914.0),
            ((3.923_648_331_462_996e-258, -34.3), 4.998_482_408_078_162e18),
        ],
    );
    // exact root (Arb), where one ulp of p moves it by 3.1e-10
    xsref::assert_cases(
        stdtridf,
        1e-9,
        &[((1.870_608_314_750_038e-12, -6.946_627_657_074_334), 860_485_112.711_988_2)],
    );
    // well-conditioned: one ulp of p moves the exact root (mpmath) by 2.2e-7
    xsref::assert_cases(
        stdtridf,
        2e-6,
        &[((5.481_156_308_467_968e-101, -21.301_636_747_720_302), 98_646_633_323_521.9)],
    );
    // p is 0.33 ulp above (t = -26.8) or rounds down (t = -26) the limit stdtr(inf, t) = ndtr(t),
    // so stdtr(df, t) rounds to p for all df above ~1e21
    for (p, t) in [(1.615_616_783_902_316_5e-158, -26.8), (2.476_063_315_503_389e-149, -26.0)] {
        let df_huge = xsf::stdtridf(p, t);
        assert!(df_huge > 1e21);
        xsref::assert_close(xsf::stdtr(df_huge, t), p, 0.0, (df_huge, t));
    }
}

#[test]
fn test_bdtrik() {
    // `test_bdtrik` in scipy/special/tests/test_cdflib.py
    xsref::assert_cases(
        |(y, n, p)| xsf::bdtrik(y, n, p),
        1e-11,
        &[
            ((6.110_236_824_190_975e-78, 100.0, 0.9), 10.0),
            ((4.018_825_542_119_935_7e-224, 1000.0, 0.9), 500.0),
            ((0.999_999_831_905_892_8, 1000.0, 0.5), 580.0),
            ((0.999_973_438_601_112_4, 100.0, 0.9), 99.0),
        ],
    );
    // n - k still changes where k + 1 rounds to 1
    let k = xsf::bdtrik(0.25, 0.4, 0.968_75);
    assert!(0.0 < k && k < f64::EPSILON / 4.0, "{k}");
    // y lies below bdtr(0, 10, 0.5) = 2^-10
    assert_eq!(xsf::bdtrik(1e-4, 10.0, 0.5), 0.0);
    assert_eq!(xsf::bdtrik(0.5, 10.0, 0.0), 0.0);
    xsref::assert_close(xsf::bdtrik(1.0, 10.0, 0.5), 10.0, 0.0, (1.0, 10.0, 0.5));
    xsref::assert_close(xsf::bdtrik(0.5, 10.0, 1.0), 10.0, 0.0, (0.5, 10.0, 1.0));
    xsref::assert_nan(|(y, n, p)| xsf::bdtrik(y, n, p), &[(0.5, f64::INFINITY, 0.5)]);
}

#[test]
fn test_bdtrin() {
    for (k, n, p) in [(0.0, 1.0, 0.5), (3.0, 10.0, 0.25), (10.0, 3000.0, 0.01)] {
        let y = xsf::bdtr(k, n as i32, p);
        xsref::assert_close(xsf::bdtrin(k, y, p), n, 1e-12, (k, y, p));
    }
    xsref::assert_close(xsf::bdtrin(3.0, 0.0, 0.5), f64::INFINITY, 0.0, (3.0, 0.0, 0.5));
    xsref::assert_close(xsf::bdtrin(3.0, 1.0, 0.5), 3.0, 0.0, (3.0, 1.0, 0.5));
    xsref::assert_close(xsf::bdtrin(3.0, 0.0, 0.0), f64::INFINITY, 0.0, (3.0, 0.0, 0.0));
    xsref::assert_close(xsf::bdtrin(3.0, 1.0, 1.0), 3.0, 0.0, (3.0, 1.0, 1.0));
    xsref::assert_nan(|(k, y, p)| xsf::bdtrin(k, y, p), &[(3.0, 0.5, 0.0), (3.0, 0.5, 1.0)]);
}

#[test]
fn test_btdtria_btdtrib() {
    // `test_betainc_and_inverses` in scipy/special/tests/test_basic.py
    xsref::assert_cases(
        |(p, b, x)| xsf::btdtria(p, b, x),
        1e-13,
        &[
            ((0.5, 4.0, 0.313_810_170_455_697_4), 2.0),
            ((0.552_699_169_018_070_9, 171.0, 1e-10), 0.0342),
            ((0.25, 171.0, 8.423_131_693_547_97e-21), 0.0342),
            (
                (0.968_870_878_219_604_5, 289_206.031_25, 1.639_984_034_231_756e-56),
                0.000_274_279_474_979_266_5,
            ),
            ((0.999_995, 99997.0, 0.000_194_784_157_889_212_1), 4.0),
        ],
    );
    xsref::assert_cases(
        |(a, p, x)| xsf::btdtrib(a, p, x),
        1e-13,
        &[
            ((2.0, 0.5, 0.313_810_170_455_697_4), 4.0),
            ((0.0342, 0.552_699_169_018_070_9, 1e-10), 171.0),
            ((0.0342, 0.25, 8.423_131_693_547_97e-21), 171.0),
            (
                (0.000_274_279_474_979_266_5, 0.968_870_878_219_604_5, 1.639_984_034_231_756e-56),
                289_206.031_25,
            ),
            ((4.0, 0.999_995, 0.000_194_784_157_889_212_1), 99997.0),
        ],
    );
    xsref::assert_close(xsf::btdtria(0.0, 2.0, 0.5), f64::INFINITY, 0.0, (0.0, 2.0, 0.5));
    assert_eq!(xsf::btdtria(1.0, 2.0, 0.5), 0.0);
    assert_eq!(xsf::btdtrib(2.0, 0.0, 0.5), 0.0);
    xsref::assert_close(xsf::btdtrib(2.0, 1.0, 0.5), f64::INFINITY, 0.0, (2.0, 1.0, 0.5));
    // the limits where the CDF is 1 (or 0 for `btdtrib` with `a = inf`) for all `a` or `b`
    xsref::assert_close(xsf::btdtria(0.0, 2.0, 1.0), f64::INFINITY, 0.0, (0.0, 2.0, 1.0));
    assert_eq!(xsf::btdtria(1.0, f64::INFINITY, 0.5), 0.0);
    xsref::assert_close(xsf::btdtrib(2.0, 1.0, 1.0), f64::INFINITY, 0.0, (2.0, 1.0, 1.0));
    assert_eq!(xsf::btdtrib(f64::INFINITY, 0.0, 0.5), 0.0);
    xsref::assert_nan(
        |(p, b, x)| xsf::btdtria(p, b, x),
        &[(0.5, 2.0, 1.0), (0.5, f64::INFINITY, 0.5), (0.0, 2.0, 1.5)],
    );
    xsref::assert_nan(|(a, p, x)| xsf::btdtrib(a, p, x), &[(2.0, 0.5, 1.0), (0.0, 0.5, 0.5)]);
    // a tiny root, by the symmetry `betainc(a, a, 1/2) = 1/2`
    xsref::assert_close(xsf::btdtria(0.5, 1e-200, 0.5), 1e-200, 1e-13, (0.5, 1e-200, 0.5));
    xsref::assert_close(xsf::btdtrib(1e-200, 0.5, 0.5), 1e-200, 1e-13, (1e-200, 0.5, 0.5));
    // a tiny root at a tiny probability (mpmath)
    let expected = 8.295_621_437_086_558e-302;
    xsref::assert_close(xsf::btdtrib(0.1, 1e-300, 0.9), expected, 1e-13, (0.1, 1e-300, 0.9));
}

#[test]
fn test_chdtriv() {
    for (v, x) in [(0.5, 0.1), (1.0, 1.0), (3.0, 10.0), (100.0, 80.0)] {
        let p = xsf::chdtr(v, x);
        xsref::assert_close(xsf::chdtriv(p, x), v, 1e-13, (p, x));
    }
    // `test_chdtriv_p_equals_1_returns_0` in scipy/special/tests/test_cdflib.py
    assert_eq!(xsf::chdtriv(1.0, 0.1), 0.0);
    assert_eq!(xsf::chdtriv(1.0, 100.0), 0.0);
    xsref::assert_close(xsf::chdtriv(0.0, 1.0), f64::INFINITY, 0.0, (0.0, 1.0));
    xsref::assert_nan(chdtriv, &[(0.5, f64::INFINITY), (0.5, 0.0)]);
    // the smallest subnormal, which `x/2` loses, and the next one, with a root from mpmath
    xsref::assert_nan(chdtriv, &[(0.5, DENORM_MIN)]);
    xsref::assert_cases(chdtriv, 1e-13, &[((0.5, f64::from_bits(2)), 0.001_863_640_484_035_382_4)]);
}

#[test]
fn test_fdtridfd() {
    for dfd in [0.5, 1.0, 2.0, 3.0, 100.0] {
        let p = xsf::fdtr(2.0, dfd, 15.0);
        xsref::assert_close(xsf::fdtridfd(2.0, p, 15.0), dfd, 1e-10, (2.0, p, 15.0));
    }
    // fdtr(30, dfd, 0.3) peaks at dfd ~ 0.3, and has two roots for this p
    for dfd in [0.01, 1.0] {
        let p = xsf::fdtr(30.0, dfd, 0.3);
        let root = xsf::fdtridfd(30.0, p, 0.3);
        xsref::assert_close(xsf::fdtr(30.0, root, 0.3), p, 1e-12, (30.0, root, 0.3));
    }
    // both roots, ~0.307 and 0.5, lie between the search points 1/8 and 1
    xsref::assert_cases(
        fdtridfd,
        1e-13,
        &[((30.0, 0.093_702_302_794_215_2, 0.3), 0.306_842_477_303_175_2)],
    );
    // the root lies far below `1e-84`, where an absolute tolerance of `1e-100` would limit its
    // precision; the root is from mpmath
    xsref::assert_cases(fdtridfd, 1e-13, &[((2.0, 1.102_686_716_518_312e-93, 3.0), 1e-95)]);
    // not where fdtr underflows to 0
    assert_eq!(xsf::fdtridfd(1.0, 0.0, 1e-300), 0.0);
    xsref::assert_nan(fdtridfd, &[(1.0, 0.5, 0.0), (0.0, 0.5, 1.0)]);
}

#[test]
fn test_nbdtrik_nbdtrin() {
    // `test_inverses` in scipy/special/tests/test_cdflib.py
    xsref::assert_cases(
        |(k, y, p)| xsf::nbdtrin(k, y, p),
        1e-8,
        &[
            ((5.0, 0.321_456_909_179_687_5, 0.25), 3.0),
            ((10.0, 3.820_379_007_878_081e-70, 0.15), 100.0),
            ((100.0, 0.975_574_722_927_043, 0.15), 10.0),
            ((2.0, 3.503_253_250_000_002e-73, 0.001), 25.0),
            ((2.0, 0.999_999_327_102_995_4, 0.999), 15.0),
            ((500.0, 0.999_999_999_860_317_8, 0.1), 15.0),
            ((0.0, 1.000_000_000_000_000_6e-10, 0.1), 10.0),
        ],
    );
    for ((y, n, p), expected) in [
        ((0.321_456_909_179_687_5, 3.0, 0.25), 5.0),
        ((3.820_379_007_878_081e-70, 100.0, 0.15), 10.0),
        ((0.975_574_722_927_043, 10.0, 0.15), 100.0),
        ((3.503_253_250_000_002e-73, 25.0, 0.001), 2.0),
        ((0.999_999_327_102_995_4, 15.0, 0.999), 2.0),
        ((0.999_999_999_860_317_8, 15.0, 0.1), 500.0),
        ((1.000_000_000_000_000_6e-10, 10.0, 0.1), 0.0),
    ] {
        xsref::assert_close_atol(xsf::nbdtrik(y, n, p), expected, 1e-8, 1e-15, (y, n, p));
    }
    // y lies below nbdtr(0, 10, 0.5) = 2^-10
    assert_eq!(xsf::nbdtrik(1e-4, 10.0, 0.5), 0.0);
    xsref::assert_close(xsf::nbdtrik(1.0, 10.0, 0.5), f64::INFINITY, 0.0, (1.0, 10.0, 0.5));
    xsref::assert_close(xsf::nbdtrik(0.5, 10.0, 0.0), f64::INFINITY, 0.0, (0.5, 10.0, 0.0));
    xsref::assert_nan(|(y, n, p)| xsf::nbdtrik(y, n, p), &[(0.5, 0.0, 0.5)]);
    xsref::assert_close(xsf::nbdtrin(3.0, 0.0, 0.5), f64::INFINITY, 0.0, (3.0, 0.0, 0.5));
    assert_eq!(xsf::nbdtrin(3.0, 1.0, 0.5), 0.0);
    xsref::assert_nan(|(k, y, p)| xsf::nbdtrin(k, y, p), &[(3.0, 0.5, 1.0)]);
}

#[test]
fn test_chndtr() {
    // `test_chndtr_and_inverses_against_wolfram_alpha` and `test_tails` in
    // scipy/special/tests/test_cdflib.py
    xsref::assert_cases(
        chndtr,
        1e-13,
        &[
            ((25.0, 20.0, 400.0), 4.121_065_511_239_62e-57),
            ((0.001, 8.0, 40.0), 5.376_180_620_136_604e-24),
            ((20.0, 2.0, 107.0), 1.393_907_435_558_196e-9),
            ((3.0, 2.0, 1.0), 0.620_643_653_219_543_6),
            ((700.0, 20.0, 400.0), 0.999_999_999_256_806_5),
            ((150.0, 13.5, 10.0), 0.999_999_999_999_999_8),
            ((0.1, 200.0, 50.0), 1.131_122_486_720_548_1e-299),
            ((1e-12, 20.0, 50.0), 3.737_446_313_006_551e-141),
            ((9e4, 1e5, 1e3), 1.689_553_370_421_756_6e-141),
        ],
    );
    // Arb at tiny x, where the leading term dominates.
    xsref::assert_cases(chndtr, 1e-15, &[((1e-200, 0.01, 0.1), 0.095_065_869_705_146_91)]);
    // The central term of the series underflows, where SciPy returns 0; from Arb
    xsref::assert_cases(
        chndtr,
        2e-14,
        &[
            ((20.0, 63.5, 774.0), 1.858_113_891_312_929e-147),
            ((1e-10, 1.0, 1200.0), 2.114_710_531_906_237_5e-266),
            ((2.411e-10, 6.86, 732.3), 8.665_449_332_009_982e-195),
            ((1e-18, 1e-18, 40.0), 2.061_153_622_438_558e-9),
            ((1e-10, 5e-324, 1200.0), 2.650_396_632_516_208e-261),
        ],
    );
    // `test_chndtr_with_nc_zero_equals_chdtr` and `test_chndtr_edge_cases`
    assert_eq!(xsf::chndtr(1.0, 3.0, 0.0), xsf::chdtr(3.0, 1.0));
    xsref::assert_close(xsf::chndtr(1.0, 0.0, 0.0), 1.0, 0.0, (1.0, 0.0, 0.0));
    assert_eq!(xsf::chndtr(1.0, f64::INFINITY, f64::INFINITY), 0.0);
    xsref::assert_close(xsf::chndtr(f64::INFINITY, 1.0, 1.0), 1.0, 0.0, (f64::INFINITY, 1.0, 1.0));
    xsref::assert_close(xsf::chndtr(1e3, 10.0, 10.0), 1.0, 1e-15, (1e3, 10.0, 10.0));
    // subnormal `x`, whose half can round; from mpmath
    xsref::assert_cases(
        chndtr,
        1e-15,
        &[
            ((1e-310, 1.0, 1.0), 4.839_414_490_382_86e-156),
            ((DENORM_MIN, 1.0, 1.0), 1.075_685_090_088_338_5e-162),
            ((f64::from_bits(3), 1.0, 1.0), 1.863_141_228_977_307_2e-162),
            ((f64::from_bits(3), 0.5, 1.0), 1.104_080_283_333_011_4e-81),
            ((f64::from_bits(5), 1e-3, 800.0), 1.320_925_586_328_177_9e-174),
        ],
    );
    // the power series of the central term converges too slowly
    xsref::assert_cases(chndtr, 1e-12, &[((99_448_458.0, 1.0, 1e8), 3.651_789_655_849_327e-168)]);
    xsref::assert_nan(
        chndtr,
        &[
            (1.0, 0.0, 1.0),
            (1.0, f64::INFINITY, 1.0),
            (f64::INFINITY, 1.0, f64::INFINITY),
            (1.0, 1.0, -1.0),
        ],
    );
}

#[test]
fn test_chndtri_chndtridf_chndtrinc() {
    // `test_chndtr_and_inverses_against_wolfram_alpha` and `test_tails` in
    // scipy/special/tests/test_cdflib.py
    xsref::assert_cases(
        chndtri,
        1e-13,
        &[
            ((4.121_065_511_239_62e-57, 20.0, 400.0), 25.0),
            ((5.376_180_620_136_604e-24, 8.0, 40.0), 0.001),
            ((1.393_907_435_558_196e-9, 2.0, 107.0), 20.0),
            ((0.620_643_653_219_543_6, 2.0, 1.0), 3.0),
            ((0.938_801_280_062_764_1, 300.0, 10.0), 350.0),
            ((3.737_446_313_006_551e-141, 20.0, 50.0), 1e-12),
            ((1.689_553_370_421_756_6e-141, 1e5, 1e3), 9e4),
        ],
    );
    xsref::assert_cases(
        |(x, p, nc)| xsf::chndtridf(x, p, nc),
        1e-13,
        &[
            ((25.0, 4.121_065_511_239_62e-57, 400.0), 20.0),
            ((0.001, 5.376_180_620_136_604e-24, 40.0), 8.0),
            ((20.0, 1.393_907_435_558_196e-9, 107.0), 2.0),
            ((3.0, 0.620_643_653_219_543_6, 1.0), 2.0),
            ((350.0, 0.938_801_280_062_764_1, 10.0), 300.0),
            ((1e-12, 3.737_446_313_006_551e-141, 50.0), 20.0),
            ((9e4, 1.689_553_370_421_756_6e-141, 1e3), 1e5),
        ],
    );
    xsref::assert_cases(
        chndtrinc,
        1e-13,
        &[
            ((25.0, 20.0, 4.121_065_511_239_62e-57), 400.0),
            ((0.001, 8.0, 5.376_180_620_136_604e-24), 40.0),
            ((20.0, 2.0, 1.393_907_435_558_196e-9), 107.0),
            ((3.0, 2.0, 0.620_643_653_219_543_6), 1.0),
            ((350.0, 300.0, 0.938_801_280_062_764_1), 10.0),
            ((1e-12, 20.0, 3.737_446_313_006_551e-141), 50.0),
            ((9e4, 1e5, 1.689_553_370_421_756_6e-141), 1e3),
        ],
    );
    // Arb inverse at the largest probability below one.
    // At x = 250 the Poisson sum extends beyond the cached conditional tails.
    xsref::assert_cases(
        chndtrinc,
        1e-13,
        &[
            ((75.0, 2.0, 1.0_f64.next_down()), 0.049_267_522_833_252_3),
            ((250.0, 2.0, 1.0_f64.next_down()), 57.109_419_346_673_58),
        ],
    );
    let df = 2.0_f64.powi(89);
    assert!(xsf::chndtrinc(df + 2.0_f64.powi(47), df, 0.999_968_328_758_166_7).is_finite());
    // Arb, by Newton steps on the Poisson mixture of gamma CDFs. These reach the nonpositive
    // seed, the rounded CDF tie, the missing bracket and the bracketed fallback of the Newton
    // refinement, and the downward part of the upper-tail Poisson sum.
    xsref::assert_cases(
        chndtri,
        1e-13,
        &[
            ((0.15, 1.5, 1.5), 0.388_596_396_184_094_6),
            ((0.7, 0.7, 0.03), 0.682_129_707_398_527_6),
            ((0.35, 1.5, 0.1), 0.542_501_667_760_357_1),
            ((0.65, 0.7, 0.001), 0.503_314_371_706_498_6),
            ((0.9999, 500.0, 10.0), 638.737_343_747_103_1),
            ((0.4, 3.0, 2000.0), 1_979.398_623_052_831_2),
            ((0.5, 3.0, 1800.0), 1_802.000_185_144_048_6),
            ((0.99999, 5600.0, 10.0), 6_073.688_031_142_768),
        ],
    );
    // `test_chndtrix_gh2158`, from R
    xsref::assert_cases(chndtri, 1e-10, &[((0.999_999, 2.0, 1.0 + 1e-6), 35.257_285_899_505_4)]);
    // a root far below 1e-100, with `d ln(x) / d ln(p) = 2 / df ~ 500`; from Arb
    xsref::assert_cases(chndtri, 1e-9, &[((0.193, 0.004, 0.5), 1.307_756_387_649_324e-303)]);
    // a subnormal root, with `d ln(x) / d ln(p) ~ 1000`; from mpmath
    xsref::assert_cases(chndtri, 1e-12, &[((0.3, 0.001_98, 1.0), 1.702_160_569_678_88e-309)]);
    // At 8^-340, d ln(x) / d ln(p) ~ 2e12. Invert the rounded probability (Arb).
    let p = xsf::chndtr(0.125_f64.powi(340), 1e-12, 12.0);
    xsref::assert_cases(chndtri, 1e-15, &[((p, 1e-12, 12.0), 8.899_447_343_345_035e-308)]);
    // The upper-tail quantile is about 1.6e-9643.
    assert_eq!(xsf::chndtri(1.0_f64.next_down(), 1e-20, 1e-20), 0.0);
    // The search starts at the largest grid point below the mean.
    xsref::assert_close(xsf::chndtri(0.5, f64::MAX, 0.0), f64::MAX, 0.0, (0.5, f64::MAX, 0.0));
    // the limits where the CDF is smallest or largest
    assert_eq!(xsf::chndtri(0.0, 1.0, 1.0), 0.0);
    xsref::assert_close(xsf::chndtri(1.0, 1.0, 1.0), f64::INFINITY, 0.0, (1.0, 1.0, 1.0));
    xsref::assert_close(xsf::chndtridf(1.0, 0.0, 1.0), f64::INFINITY, 0.0, (1.0, 0.0, 1.0));
    assert_eq!(xsf::chndtrinc(1.0, 1.0, 1.0), 0.0);
    // p lies above the CDF at df = 0, or at nc = 0
    assert_eq!(xsf::chndtridf(1.0, 0.99, 1.0), 0.0);
    assert_eq!(xsf::chndtrinc(1.0, 1.0, 0.9), 0.0);
    xsref::assert_nan(chndtri, &[(0.5, 0.0, 1.0)]);
    xsref::assert_nan(|(x, p, nc)| xsf::chndtridf(x, p, nc), &[(0.0, 0.5, 1.0)]);
    xsref::assert_nan(chndtrinc, &[(1.0, 1.0, f64::NAN)]);
}

#[test]
fn test_chndtri_ill_conditioned() {
    // Arb at the exact f64 inputs, inverting the Poisson mixture by Newton iteration.
    xsref::assert_cases(
        chndtri,
        1e-15,
        &[
            ((0.5, 0.002, 0.1), 5.437_933_191_610_127e-280),
            ((0.9, 0.01, 0.2), 0.124_075_268_884_752_68),
            // Keep the bracketed root when x is too large for the refinement series.
            ((0.99, 100.0, 2.0), 138.514_082_779_598_7),
            // Retain the survival probability when the CDF is one rounding below 1.
            ((1.0_f64.next_down(), 1e-16, 5e-16), 1.859_476_100_742_974_8),
            // The CDF rounds to p at an inaccurate Newton iterate.
            ((0.2909, 1e-4, 2.47), 9.375_974_332_148_137e-4),
        ],
    );
    // Near x = 2, rounding ln Γ(1 + df/2) before the Newton step costs several ulps.
    xsref::assert_cases(
        chndtri,
        f64::EPSILON,
        &[
            ((0.938_834_010_740_913_1, 0.44, 0.002), 1.949_999_999_999_999),
            ((0.929_226_363_062_092_4, 0.51, 0.001), 1.979_999_999_999_999_8),
        ],
    );
}

#[test]
fn test_chndtrinc_ill_conditioned() {
    // Arb at the exact f64 inputs, inverting the Poisson mixture by Newton iteration.
    xsref::assert_cases(
        chndtrinc,
        1e-15,
        &[
            ((1.0, 100.0, 1e-80), 1.174_576_371_579_343_3),
            ((0.01, 0.01, 0.97), 0.013_684_598_194_186_246),
        ],
    );
}

#[test]
fn test_ncfdtr_ncfdtri() {
    // `test_ncfdtr_ncfdtri` in scipy/special/tests/test_cdflib.py
    xsref::assert_cases(
        ncfdtr,
        1e-13,
        &[
            ((100.0, 0.1, 0.1, 100.0), 0.297_873_964_100_926_76),
            ((100.0, 100.0, 0.01, 0.1), 4.434_473_759_869_042_4e-26),
            ((100.0, 0.01, 0.1, 0.01), 0.002_848_616_633_080_384),
            ((10.0, 0.01, 1.0, 0.1), 0.012_339_557_729_057_956),
            ((100.0, 100.0, 0.01, 0.01), 1.892_647_742_096_493_6e-72),
            ((1.0, 100.0, 100.0, 0.1), 1.792_594_052_682_130_4e-22),
            ((1.0, 0.01, 100.0, 10.0), 0.012_334_711_965_024_968),
            ((1.0, 0.01, 10.0, 0.01), 0.000_219_445_252_902_99),
            ((10.0, 1.0, 0.1, 100.0), 0.921_934_555_507_070_5),
            ((0.1, 0.1, 1.0, 1.0), 0.313_633_581_342_323_9),
            ((1.0, 0.1, 100.0, 10.0), 0.029_260_642_796_808_97),
            ((1e-100, 3.0, 1.5, 1e100), 0.611_815_287_345_399),
            // Large noncentrality, from Arb.
            ((2.0, 2.0, 1e9, 1e9), 0.606_530_659_409_368_1),
            ((2.0, 1.5, 1e9, 2e9), 0.713_461_072_392_155_1),
        ],
    );
    xsref::assert_cases(
        ncfdtri,
        5e-11,
        &[
            ((100.0, 0.1, 0.1, 0.297_873_964_100_926_76), 100.0),
            ((100.0, 100.0, 0.01, 4.434_473_759_869_042_4e-26), 0.1),
            ((100.0, 0.01, 0.1, 0.002_848_616_633_080_384), 0.01),
            ((10.0, 0.01, 1.0, 0.012_339_557_729_057_956), 0.1),
            ((100.0, 100.0, 0.01, 1.892_647_742_096_493_6e-72), 0.01),
            ((1.0, 100.0, 100.0, 1.792_594_052_682_130_4e-22), 0.1),
            ((1.0, 0.01, 100.0, 0.012_334_711_965_024_968), 10.0),
            ((1.0, 0.01, 10.0, 0.000_219_445_252_902_99), 0.01),
            ((10.0, 1.0, 0.1, 0.921_934_555_507_070_5), 100.0),
            ((0.1, 0.1, 1.0, 0.313_633_581_342_323_9), 1.0),
            ((1.0, 0.1, 100.0, 0.029_260_642_796_808_97), 10.0),
            ((1e-100, 3.0, 1.5, 0.611_815_287_345_399), 1e100),
            // Large noncentrality, from Arb.
            ((2.0, 2.0, 1e9, 0.606_530_659_409_368_1), 1e9),
            ((2.0, 1.5, 1e9, 0.713_461_072_392_155_1), 2e9),
        ],
    );
    xsref::assert_close(xsf::ncfdtr(100.0, 100.0, 0.1, 10.0), 1.0, 0.0, (100.0, 100.0, 0.1, 10.0));
    xsref::assert_close(xsf::ncfdtr(1e60, 2e25, 1e4, 2.0), 1.0, 3e-15, (1e60, 2e25, 1e4, 2.0));
    // the term j = 1 of the series, where it starts, underflows, while the term j = 0, i.e.
    // `(2 / pi) atan(sqrt(f))`, does not; SciPy returns NaN
    xsref::assert_cases(ncfdtr, 1e-13, &[((1.0, 1.0, 1e-200, 1e-100), 6.366_197_723_675_814e-51)]);
    // the central term underflows, while the first terms dominate; from Arb
    xsref::assert_cases(
        ncfdtr,
        2e-14,
        &[
            ((5.0, 100.0, 1200.0, 1e-12), 8.178_196_700_000_085e-291),
            ((7.133, 61.59, 663.9, 7.148e-11), 3.775_501_926_897_926e-180),
        ],
    );
    // e^(-nc / 2) (2 / pi) atan(sqrt(f)) + O(f^(3 / 2)), from Wolfram
    xsref::assert_cases(ncfdtr, 2e-12, &[((1.0, 1.0, 1.0, 1e-310), 3.861_294_105_202_156e-156)]);
    // `dfn f` and `x` underflow, where the series is its first term; from mpmath
    xsref::assert_cases(
        ncfdtr,
        1e-15,
        &[((1.0, 2.0, 1.0, DENORM_MIN), 9.533_010_901_443_612e-163)],
    );
    xsref::assert_cases(ncfdtr, 1e-15, &[((1e-300, 2.0, 1.0, 1e-100), 0.606_530_659_712_633_4)]);
    // `dfn / 2` is subnormal, or `dfn f` is but `x` is not; from mpmath
    xsref::assert_cases(
        ncfdtr,
        1e-14,
        &[
            ((1e-308, 2.0, 1.0, 1.0), 0.606_530_659_712_633_4),
            ((1e-308, 2.0, 1.0, 1e308), 0.716_531_310_573_789_3),
            ((0.3, 1e-13, 1.0, 1e-320), 1.504_177_081_709_522e-59),
        ],
    );
    // `x` underflows, also if `dfn f` or `dfn / (dfd + dfn f)` does not; from mpmath
    xsref::assert_cases(
        ncfdtr,
        1e-14,
        &[
            ((1.0, 1e100, 1.0, 1e-300), 4.839_414_490_382_867e-151),
            ((1e-200, 1e124, 1.0, 1e-120), 0.606_530_659_712_633_4),
        ],
    );
    // `x` is subnormal and the noncentral chi-square limit is exact; from mpmath
    xsref::assert_cases(
        ncfdtr,
        1e-14,
        &[
            ((1.0, 1e308, 1.0, 1e-6), 4.839_414_490_382_786e-4),
            ((1.0, 1.7e308, 1.0, 3e-16), 8.382_111_776_228_172e-9),
        ],
    );
    // a subnormal root, the exact `tan(pi p / 2)^2`
    xsref::assert_cases(ncfdtri, 1e-12, &[((1.0, 1.0, 0.0, 1e-155), 2.467_401_100_272_34e-310)]);
    assert_eq!(xsf::ncfdtr(1.0, 1.0, 1.0, 0.0), 0.0);
    xsref::assert_cases(ncfdtr, 0.0, &[((1.0, 1.0, 1.0, f64::INFINITY), 1.0)]);
    assert_eq!(xsf::ncfdtri(1.0, 1.0, 1.0, 0.0), 0.0);
    xsref::assert_close(xsf::ncfdtri(1.0, 1.0, 1.0, 1.0), f64::INFINITY, 0.0, (1.0, 1.0, 1.0, 1.0));
    // `test_ncfdtri_domain_error`
    xsref::assert_nan(
        ncfdtri,
        &[
            (-1.0, 0.1, 0.1, 0.5),
            (1.0, -1.0, 0.1, 0.5),
            (1.0, 1.0, -1.0, 0.5),
            (1.0, 1.0, 1.0, 100.0),
            (1.0, 1.0, 1.0, -1.0),
        ],
    );
    xsref::assert_nan(ncfdtr, &[(0.0, 1.0, 1.0, 1.0), (1.0, 1.0, -1.0, 1.0)]);
}

#[test]
fn test_ncfdtr_tiny_dfn() {
    // `dfn / 2` rounds to 0, or is lost in `dfn / 2 + icent`, while `I_x(dfn / 2, dfd / 2)` depends
    // on it relatively, e.g. `~dfd / dfn` if both are tiny; from Arb
    xsref::assert_cases(
        ncfdtr,
        1e-13,
        &[
            ((5e-324, 1e-300, 1.0, 1.0), 0.606_530_659_712_633_4),
            ((5e-324, 2.0, 1.0, f64::MAX), 0.606_530_659_712_633_5),
            ((1e-310, 1e-300, 3.0, 1.0), 0.223_130_160_126_116_8),
            ((1e-80, 1e-290, 2.0, 1e-20), 3.678_794_411_714_423e-211),
            ((1e-180, 1e-184, 0.75, 1e12), 6.872_205_567_352_987e-5),
            ((0.003, 0.002, 300.0, 0.008), 2.872_768_058_013_942_6e-66),
        ],
    );
    // the first term `exp(-nc / 2) I_x(dfn / 2, dfd / 2)` is `~1 / (dfn + dfd)` times the next, or
    // `dfd / 2` rounds, so that all terms are `O(dfd)`; from Arb
    xsref::assert_cases(
        ncfdtr,
        1e-14,
        &[
            ((1e-308, 1e-308, 2000.0, 1e308), 3.508_561_193_501_441_6e-306),
            ((1e-308, 1e-308, 1400.0, 1e308), 5.280_872_943_510_046e-305),
            ((1e-308, 1e-308, 1000.0, 1e308), 3.562_288_203_370_643e-218),
            ((1e-10, 1e-10, 100.0, 1e5), 3.522_301_887_002_290_3e-10),
            ((1.5e-323, 1e-323, 1.0, 1.0), 0.242_612_263_885_053_36),
            ((1e-307, 5e-324, 1.0, 1.0), 2.996_659_621_134_396e-17),
        ],
    );
    xsref::assert_cases(ncfdtr, 0.0, &[((1.0, 5e-324, 1.0, 1.0), 1.84e-321)]);
    // `dfn f` is subnormal, but `x = dfn f / (dfd + dfn f)` is not; from Arb
    xsref::assert_cases(ncfdtr, 1e-12, &[((0.1, 1e-307, 1.0, 3e-323), 9.045_853_592_884_047e-308)]);
}

#[test]
fn test_ncfdtr_tiny_y() {
    // `y = dfd / (dfd + dfn f)` is subnormal or underflows, where the CDF is `O(dfd)`; from Arb
    xsref::assert_cases(
        ncfdtr,
        1e-14,
        &[
            ((1.0, 1e-300, 1.0, 1e30), 3.801_930_019_202_814_4e-298),
            ((3.0, 1e-300, 10.0, 1e30), 3.793_291_507_335_005e-298),
            ((3.0, 1e-307, 10.0, 2e10), 3.647_089_212_193_191_6e-305),
            ((2.0, 1e-10, 5.0, 1e305), 3.622_445_085_184_745_5e-8),
            ((1e3, 1e-5, 3000.0, 1e306), 0.003_567_790_470_883_453_7),
        ],
    );
    // also with a subnormal `dfd`; Arb gives 1.8377721e-321
    xsref::assert_cases(ncfdtr, 0.0, &[((3.0, 5e-324, 10.0, 2.0), 1.84e-321)]);
    // also where `dfn y` is not small; from mpmath, as Arb certifies too few bits here (the first
    // two are `exp(-1 / f)`, the limit as `dfn -> inf`)
    xsref::assert_cases(
        ncfdtr,
        1e-14,
        &[
            ((1e308, 2.0, 1.0, 2.0), 0.606_530_659_712_633_4),
            ((1e308, 2.0, 1.0, 0.95), 0.349_018_070_931_319_9),
            ((f64::MAX, 1e-15, 0.5, 2.0), 1.767_392_754_556_436_8e-14),
            ((1e302, 1e-16, 100.0, 1.5), 1.868_137_905_583_563_4e-15),
        ],
    );
    // also where `dfn / (dfd + dfn f)` overflows; from mpmath, rounded to the nearest subnormal
    xsref::assert_cases(ncfdtr, 0.0, &[((1e308, 1e-310, 1.0, 1e-310), 2.798_867_973_880_6e-311)]);
}

#[test]
fn test_ncfdtr_huge_dfn() {
    // where `-ln(B(dfn / 2 + i, dfd / 2))` cancels `dfd / 2 ln(y)`; from Arb
    xsref::assert_cases(
        ncfdtr,
        1e-15,
        &[((5.623_413_251_903_491e303, 5.0, 1.0, 0.5), 0.075_235_246_146_512_18)],
    );
}

#[test]
fn test_ncfdtr_huge_dfd() {
    // where `-ln(B(dfn / 2 + i, dfd / 2))` cancels `(dfn / 2 + i) ln(x)` in the terms of the
    // recurrences; from Arb
    xsref::assert_cases(
        ncfdtr,
        4e-15,
        &[
            ((0.05, 1e300, 16.0, 400.0), 0.720_886_832_696_006_1),
            ((1.0, 1e250, 24.0, 32.0), 0.775_737_020_386_241),
            ((0.1, 1e200, 2000.0, 20001.0), 0.504_460_496_202_887),
            ((2.5e-14, 4e241, 0.00125, 1.1e11), 0.999_376_053_519_803_3),
            ((10.0, 1e7, 9000.0, 844.1), 0.001_179_068_054_399_629_2),
        ],
    );
    // d ln(p) / d ln(f) ~ dfn / 2 here, so the inverse has 2 / dfn times the error of `ncfdtr`
    xsref::assert_cases(ncfdtri, 7e-11, &[((0.001, 1e200, 0.01, 0.9), 7.559_458_169_039_486e-85)]);
}

#[test]
fn test_ncfdtr_small_dfn() {
    // tiny `x`, where the inverse has 2 / dfn times the error of `ncfdtr`; from Arb
    xsref::assert_cases(ncfdtr, 1e-14, &[((0.01, 3.0, 0.02, 1e-200), 0.096_516_208_488_123_17)]);
    xsref::assert_cases(
        ncfdtri,
        1e-13,
        &[
            ((0.01, 2.0, 0.004, 0.04), 7.704_528_287_222_554e-278),
            ((0.01, 10.0, 10.0, 0.004), 6.356_841_995_503_829e-44),
        ],
    );
}

#[test]
fn test_ncfdtrinc() {
    // `test_ncfdtr_ncfdtri` in scipy/special/tests/test_cdflib.py
    xsref::assert_cases(
        ncfdtrinc,
        1e-10,
        &[
            ((100.0, 0.1, 0.297_873_964_100_926_76, 100.0), 0.1),
            ((100.0, 100.0, 4.434_473_759_869_042_4e-26, 0.1), 0.01),
            ((10.0, 0.01, 0.012_339_557_729_057_956, 0.1), 1.0),
            ((1.0, 100.0, 1.792_594_052_682_130_4e-22, 0.1), 100.0),
            ((1.0, 0.01, 0.000_219_445_252_902_99, 0.01), 10.0),
            ((0.1, 0.1, 0.313_633_581_342_323_9, 1.0), 1.0),
        ],
    );
    // Small nc in the lower tail, from Arb.
    xsref::assert_cases(
        ncfdtrinc,
        2e-12,
        &[((237.8, 659.9, 2.984_314_426_971_076_3e-178, 0.0105), 0.004_200_000_000_000_137)],
    );
    xsref::assert_cases(
        ncfdtrinc,
        2e-13,
        &[((114.3, 229.0, 3.279_372_546_987_973e-10, 0.3382), 0.029_999_999_999_999_86)],
    );
    // Arb inverse of p = f / (1 + f) * exp(-nc / (2 + 2 f)).
    xsref::assert_cases(
        ncfdtrinc,
        1e-13,
        &[((2.0, 2.0, 1.0 - 64.0 * f64::EPSILON, 1e14), 0.842_170_943_040_439_4)],
    );
    // `test_ncfdtrinc_zero_nc`
    //
    // an ulp of p moves nc by 1.7e-14 in the last case
    for (dfn, dfd, f, atol) in
        [(1.0, 10.0, 2.0, 1e-15), (3.0, 5.0, 1.0, 1e-15), (10.0, 10.0, 4.0, 5e-14)]
    {
        let p = xsf::fdtr(dfn, dfd, f);
        xsref::assert_close_atol(xsf::ncfdtrinc(dfn, dfd, p, f), 0.0, 0.0, atol, (dfn, dfd, p, f));
    }
    // ncfdtr(2, 2, nc, 1) = exp(-nc / 4) / 2, so that d ln(p) / d ln(nc) ~ 1e-11 here
    xsref::assert_cases(
        ncfdtrinc,
        1e-5,
        &[((2.0, 2.0, 0.499_999_999_993_75, 1.0), 5.000_000_413_733_105e-11)],
    );
    // the central incomplete beta function of the series underflows; the root is from mpmath
    xsref::assert_cases(ncfdtrinc, 1e-12, &[((0.001, 0.001, 0.03, 1e-300), 4.936_046_727_488_337)]);
    xsref::assert_cases(ncfdtrinc, 0.0, &[((1.0, 1.0, 0.0, 1.0), f64::INFINITY)]);
    assert_eq!(xsf::ncfdtrinc(1.0, 1.0, 1.0, 1.0), 0.0);
    xsref::assert_nan(ncfdtrinc, &[(1.0, 1.0, 0.5, 0.0)]);
}

#[test]
fn test_ncfdtridfd_ncfdtridfn() {
    // `test_ncfdtridfd` and `test_ncfdtridfn` in scipy/special/tests/test_basic.py, with
    // `ncfdtr(2, dfd, 0.25, 15)` and `ncfdtr(dfn, 2, 0.25, 15)` from SciPy
    xsref::assert_cases(
        ncfdtridfd,
        1e-12,
        &[
            ((2.0, 0.809_713_927_482_644_6, 0.25, 15.0), 1.0),
            ((2.0, 0.930_204_317_118_978_3, 0.25, 15.0), 2.0),
            ((2.0, 0.967_878_689_542_765_6, 0.25, 15.0), 3.0),
        ],
    );
    xsref::assert_cases(
        |(p, dfd, nc, f)| xsf::ncfdtridfn(p, dfd, nc, f),
        1e-12,
        &[
            ((0.892_442_257_903_718_6, 2.0, 0.25, 15.0), 0.1),
            ((0.925_623_741_271_307_1, 2.0, 0.25, 15.0), 1.0),
            ((0.930_204_317_118_978_3, 2.0, 0.25, 15.0), 2.0),
            ((0.931_884_110_629_833_7, 2.0, 0.25, 15.0), 3.0),
        ],
    );
    // Arb inverse of Q(dfd / 2, dfd / 4) at infinite dfn.
    xsref::assert_cases(
        ncfdtridfd,
        1e-13,
        &[((f64::INFINITY, 0.99999, 0.0, 2.0), 96.413_666_194_245_58)],
    );
    // a small `p` and tiny `x`, from Arb
    xsref::assert_cases(
        ncfdtridfd,
        1e-14,
        &[((1.4, 1e-45, 0.01, 1e-64), 0.462_786_275_455_311_87)],
    );
    // the upper tail, from Arb
    xsref::assert_cases(
        ncfdtridfd,
        1e-13,
        &[((240.0, 0.999_999_99, 0.0028, 1.6), 360_689.633_743_665_4)],
    );
    // `dfn f` overflows, and the subnormal `1 - x` limits the accuracy; the root is from mpmath
    xsref::assert_cases(ncfdtridfd, 1e-9, &[((1e6, 0.5, 1.0, 1e308), 0.001_937_357_577_091_185_3)]);
    xsref::assert_nan(ncfdtridfd, &[(2.0, 0.5, f64::NAN, 15.0)]);
    xsref::assert_nan(|(p, dfd, nc, f)| xsf::ncfdtridfn(p, dfd, nc, f), &[(0.5, 2.0, -1.0, 15.0)]);
}

#[test]
fn test_noncentral_inverses_upper_tail() {
    // from Arb
    xsref::assert_cases(
        chndtri,
        1e-14,
        &[
            ((0.99999, 3.0, 0.0), 25.901_749_745_671_49),
            ((0.99999, 2.0, 200.0), 339.956_852_208_134_6),
        ],
    );
    xsref::assert_cases(
        |(dfn, dfd, nc, p)| xsf::ncfdtri(dfn, dfd, nc, p),
        1e-14,
        &[
            ((0.5, 10.0, 2.0, 0.99999), 255.039_911_291_914_86),
            ((2.0, 10.0, 200.0, 0.99999), 1_919.403_949_427_226_2),
        ],
    );
    xsref::assert_cases(
        ncfdtrinc,
        1e-14,
        &[((3.0, f64::INFINITY, 0.99999, 12.0), 2.005_858_677_061_999)],
    );
    // from the leading term of the CDF
    xsref::assert_cases(
        |(p, dfd, nc, f)| xsf::ncfdtridfn(p, dfd, nc, f),
        1e-13,
        &[((0.99995, 10.0, 1e-5, 1e-310), 1.233_030_460_367_364e-7)],
    );
}

#[test]
fn test_nctdtr() {
    // `test_gh19896` in scipy/special/tests/test_cdflib.py
    for ((df, nc, t), expected) in [
        ((0.98, -3.8, 0.0015), 0.999_927_998_751_481_5),
        ((0.98, -3.8, 0.15), 0.999_952_836_170_050_5),
        ((0.98, -3.8, 1.5), 0.999_990_882_301_694_2),
        ((0.98, -3.8, 15.0), 0.999_999_026_459_194_5),
        ((0.98, 0.38, 0.0015), 0.352_415_331_226_93),
        ((0.98, 0.38, 0.15), 0.397_496_972_671_469_83),
        ((0.98, 0.38, 1.5), 0.716_862_963_488_558),
        ((0.98, 0.38, 15.0), 0.965_624_644_925_749_4),
        ((0.98, 3.8, 0.0015), 7.269_733_549_422_93e-05),
        ((0.98, 3.8, 0.15), 0.000_124_164_811_475_891_05),
        ((0.98, 3.8, 1.5), 0.035_388_035_775_454_095),
        ((0.98, 3.8, 15.0), 0.795_482_697_543_058_3),
        ((0.98, 38.0, 0.0015), 3.021_069_43e-316),
        ((0.98, 38.0, 0.15), 6.069_970_616_996_603e-309),
        ((0.98, 38.0, 1.5), 2.591_995_360_483_094e-97),
        ((0.98, 38.0, 15.0), 0.011_927_265_886_910_935),
        ((9.8, -3.8, 0.0015), 0.999_928_077_619_278_6),
        ((9.8, -3.8, 0.15), 0.999_959_941_068_544_2),
        ((9.8, -3.8, 1.5), 0.999_999_743_239_478_8),
        ((9.8, -3.8, 15.0), 0.999_999_999_999_998_4),
        ((9.8, 0.38, 0.0015), 0.352_515_597_910_749_1),
        ((9.8, 0.38, 0.15), 0.407_631_201_403_791_94),
        ((9.8, 0.38, 1.5), 0.847_679_401_702_465_1),
        ((9.8, 0.38, 15.0), 0.999_999_929_711_626_8),
        ((9.8, 3.8, 0.0015), 7.277_620_328_149_153e-05),
        ((9.8, 3.8, 0.15), 0.000_130_248_022_209_006_52),
        ((9.8, 3.8, 1.5), 0.013_477_432_800_072_933),
        ((9.8, 3.8, 15.0), 0.999_850_151_230_648),
        ((9.8, 38.0, 0.0015), 3.050_660_95e-316),
        ((9.8, 38.0, 0.15), 1.790_655_146_76e-313),
        ((9.8, 38.0, 1.5), 2.093_594_016_590_074_6e-249),
        ((9.8, 38.0, 15.0), 2.252_076_291_604_796e-09),
        ((98.0, -3.8, 0.0015), 0.999_928_087_514_910_9),
        ((98.0, -3.8, 0.15), 0.999_960_825_017_045_2),
        ((98.0, -3.8, 1.5), 0.999_999_930_475_768_2),
        ((98.0, -3.8, 15.0), 1.0),
        ((98.0, 0.38, 0.0015), 0.352_528_178_485_963_13),
        ((98.0, 0.38, 0.15), 0.408_902_530_017_948_46),
        ((98.0, 0.38, 1.5), 0.866_467_283_000_655_2),
        ((98.0, 0.38, 15.0), 1.0),
        ((98.0, 3.8, 0.0015), 7.278_609_891_281_275e-05),
        ((98.0, 3.8, 0.15), 0.000_131_031_867_482_700_4),
        ((98.0, 3.8, 1.5), 0.010_990_879_189_991_727),
        ((98.0, 3.8, 15.0), 0.999_999_999_999_998_9),
        ((98.0, 38.0, 0.0015), 3.054_373_85e-316),
        ((98.0, 38.0, 0.15), 9.166_833_616_6e-314),
        ((98.0, 38.0, 1.5), 1.808_588_423_656_392_6e-288),
        ((98.0, 38.0, 15.0), 2.774_053_279_203_590_7e-50),
        ((980.0, -3.8, 0.0015), 0.999_928_088_518_896_5),
        ((980.0, -3.8, 0.15), 0.999_960_914_455_927_3),
        ((980.0, -3.8, 1.5), 0.999_999_941_005_097_9),
        ((980.0, -3.8, 15.0), 1.0),
        ((980.0, 0.38, 0.0015), 0.352_529_454_879_281_2),
        ((980.0, 0.38, 0.15), 0.409_031_532_465_738_2),
        ((980.0, 0.38, 1.5), 0.868_424_706_851_729_3),
        ((980.0, 0.38, 15.0), 1.0),
        ((980.0, 3.8, 0.0015), 7.278_710_289_828_983e-05),
        ((980.0, 3.8, 0.15), 0.000_131_111_316_679_065_73),
        ((980.0, 3.8, 1.5), 0.010_750_678_886_113_882),
        ((980.0, 3.8, 15.0), 1.0),
        ((980.0, 38.0, 0.0015), 3.054_750_6e-316),
        ((980.0, 38.0, 0.15), 8.619_164_631_3e-314),
        ((980.0, 38.0, 15.0), 5.407_535_300_713_606e-105),
    ] {
        xsref::assert_close_atol(
            xsf::nctdtr(df, nc, t),
            expected,
            1e-13,
            2.0 * DENORM_MIN,
            (df, nc, t),
        );
    }
}

#[test]
fn test_nctdtr_mixed_signs() {
    // Arb at the exact f64 inputs where the beta mixtures cancel.
    xsref::assert_cases(
        nctdtr,
        2.0 * f64::EPSILON,
        &[
            ((0.04764, 1.738, -12.28), 0.031_660_322_087_502_86),
            ((1.166, 0.2803, -14.98), 0.009_530_678_401_331_118),
        ],
    );
    xsref::assert_cases(nctdtr, 2e-15, &[((5.431, 8.169, -1.006), 4.723_853_863_765_419e-19)]);
}

#[test]
fn test_nctdtr_accuracy() {
    // `test_gh19896_loose_tolerance`, `test_nctdtr_gh8344` and `test_nctdtr_accuracy`, with one
    // tolerance for the quadrature
    xsref::assert_cases(
        nctdtr,
        1e-13,
        &[
            ((980.0, 38.0, 1.5), 1.182_445_411_141_349_3e-291),
            ((3000.0, 3.0, 0.1), 0.001_865_778_082_632_332_8),
            ((3.0, 5.0, -2.0), 1.564_537_399_914_962_2e-9),
            ((1000.0, 10.0, 1.0), 1.149_355_213_382_662_3e-19),
            ((1e-5, -6.0, 2.0), 0.999_999_999_013_500_3),
            ((10.0, 20.0, 0.15), 6.426_530_505_957_303e-88),
            // Arb at binary64 inputs where under-resolved trapezoidal sums agreed.
            ((200.0, 0.5, -11.301_505_127_433_881), 1.681_823_912_553_53e-25),
            ((1000.0, 0.5, -9.125_902_706_413_13), 2.012_297_436_447_712_5e-21),
            ((1e5, 0.0625, -0.000_192_724_290_784_625_35), 0.475_005_595_778_321_2),
            ((10.0, 3.148_722_922_9, -1.600_970_726_746e-4), 8.194_900_119_393_281e-4),
            ((1e5, 21.177_525_655_205_2, -0.004_850_322_912_873), 6.942_480_177_559_09e-100),
            // Arb, for a tiny `df` and for `(t nc)^2` far below `df^2`
            ((0.01, 2.0, -0.5), 0.022_039_749_146_719_58),
            ((1e5, 0.5, -0.001), 0.308_185_562_339_704_83),
        ],
    );
    // from Wolfram Alpha, where `t < 0 < nc` cancels in the series
    xsref::assert_cases(
        nctdtr,
        1e-14,
        &[
            ((10.0, 10.0, -1.0), 2.635_102_038_752_395e-27),
            ((1.0, 1.0, -1.0), 0.057_480_091_794_325_825),
        ],
    );
    // from mpmath, with extreme `t` or `df`
    xsref::assert_cases(
        nctdtr,
        1e-13,
        &[
            ((0.01, 0.0, -3.44e198), 0.005_018_938_223_303_685),
            ((0.01, 1.0, -1e100), 0.015_322_457_680_105_562),
            ((0.1, 0.0, -1e30), 4.173_803_137_173_216e-4),
            ((1e-300, 2.0, -1e300), 0.022_750_131_948_179_22),
            ((1e300, 1.0, -1.0), 0.022_750_131_948_179_21),
            ((1e300, -3.0, 2.0), 0.999_999_713_348_428_1),
            // The normal limit at this df agrees to f64 precision.
            ((1e300, -3.0, -37.5), 4.010_728_966_577_262e-261),
            ((1e300, 0.0, 1e300), 1.0),
            ((1.0, 0.0, -1e300), 3.183_098_861_837_907e-301),
        ],
    );
    // Arb references for both mixed-sign tails and the quadrature cutoff.
    xsref::assert_cases(nctdtr, 4e-15, &[((380.0, 9.4, -18.0), 2.750_134_200_089_513e-122)]);
    xsref::assert_cases(nctdtr, 4e-15, &[((370.0, -0.39, 0.65), 0.850_659_136_258_328)]);
    let x = (1000.0, 4.0, -49.0);
    xsref::assert_close_atol(nctdtr(x), 8.253_423_4e-317, 0.0, DENORM_MIN, x);
    for t in [100.0, 100.0_f64.next_up()] {
        xsref::assert_close(
            xsf::nctdtr(0.01, -8.0, t),
            0.999_999_999_999_999_4,
            0.0,
            (0.01, -8.0, t),
        );
    }
    // Arb references where the upper beta mixture is close to one.
    xsref::assert_cases(
        nctdtr,
        2e-16,
        &[
            ((0.01, 10.0, 0.75), 0.001_390_412_777_260_794_3),
            ((0.125, 6.0, 0.75), 0.000_729_514_191_299_826),
            ((1e-5, 6.0, 100.0), 8.642_097_487_247_057e-5),
            // The CDF differs from Φ(-nc) by at most |t| / sqrt(2π).
            (
                (4.450_147_717_014_403e-308, 5.5, 5.966_672_584_960_166e-154),
                1.898_956_246_588_771_8e-8,
            ),
        ],
    );
    // Arb references for reflected tails dominated by the central beta seed.
    xsref::assert_cases(
        nctdtr,
        1e-13,
        &[
            (
                (7_962.983_232_179_539, -6.183_410_283_876_145e-8, -34.720_412_674_711_575),
                2.165_571_288_421_771_2e-246,
            ),
            (
                (1.073_269_317_359_021_5e19, -0.0001, -35.299_637_602_191_12),
                2.984_533_931_126_774e-273,
            ),
        ],
    );
    // from Wolfram, with extreme `df` or large `nc`
    xsref::assert_cases(
        nctdtr,
        1e-13,
        &[
            ((1e-20, 40.0, 1.0), 1.939_525_002_723_684e-19),
            ((1e-20, 1000.0, 1.0), 1.617_606_190_878_827_6e-19),
            ((1e-300, 2e6, 1.0), 3.309_370_719_684_12e-298),
            ((0.01, 1e4, 1e4), 0.023_373_375_328_696_513),
            ((1.0, 1e4, 1e4), 0.317_310_510_282_621_3),
            // `erfc(1 / sqrt(2))`, the limit for `nc = t -> inf`
            ((1.0, 1e20, 1e20), 0.317_310_507_862_914_1),
            ((1e30, 1e20, 1e20), 0.499_999_999_999_999_8),
            ((1.0, -1e308, 1e308), 1.0),
            ((f64::MAX, 0.0, 1.0), 0.841_344_746_068_542_9),
        ],
    );
}

#[test]
fn test_nctdtr_zero_noncentrality() {
    xsref::assert_cases(nctdtr, 5e-16, &[((250.9, 0.0, 1.387e-6), 0.500_000_552_781_870_8)]);
}

#[test]
fn test_nctdtr_edge_cases() {
    // `test_nctdtr` in scipy/special/tests/test_basic.py
    xsref::assert_close(xsf::nctdtr(1.0, 0.0, 0.0), 0.5, 0.0, (1.0, 0.0, 0.0));
    xsref::assert_close(xsf::nctdtr(1.0, 38.3, -10.0), f64::from_bits(1), 0.0, (1.0, 38.3, -10.0));
    xsref::assert_close(xsf::nctdtr(1.0, 38.4, -0.2), f64::from_bits(1), 0.0, (1.0, 38.4, -0.2));
    xsref::assert_close(xsf::nctdtr(1.0, 35.9, -6e39), f64::from_bits(1), 0.0, (1.0, 35.9, -6e39));
    xsref::assert_close(xsf::nctdtr(1.0, 35.0, -4e53), f64::from_bits(1), 0.0, (1.0, 35.0, -4e53));
    assert_eq!(xsf::nctdtr(9.0, 65536.0, 45.0), 0.0);
    xsref::assert_close_atol(
        xsf::nctdtr(f64::INFINITY, 1.0, 1.0),
        0.5,
        0.0,
        1e-4,
        (f64::INFINITY, 1.0, 1.0),
    );
    xsref::assert_nan(nctdtr, &[(2.0, f64::INFINITY, 10.0)]);
    xsref::assert_close(xsf::nctdtr(2.0, 1.0, f64::INFINITY), 1.0, 0.0, (2.0, 1.0, f64::INFINITY));
    assert_eq!(xsf::nctdtr(1.0, 1.0, f64::NEG_INFINITY), 0.0);
    xsref::assert_nan(nctdtr, &[(f64::NAN, 1.0, 1.0), (2.0, f64::NAN, 1.0), (2.0, 1.0, f64::NAN)]);
    // Unlike in SciPy, not NaN for `t != 0` if `df` is tiny, but close to `Phi(-nc)`
    xsref::assert_cases(
        nctdtr,
        1e-15,
        &[
            ((1e-300, 1.0, -1.0), 0.158_655_253_931_457_07),
            ((1e-300, 1.0, 1.0), 0.158_655_253_931_457_07),
            ((5e-324, 1.0, 1.0), 0.158_655_253_931_457_07),
        ],
    );
}

#[test]
fn test_nctdtrit() {
    // Arb roots where an ulp in asinh(t) spans several ulps of t.
    xsref::assert_cases(
        nctdtrit,
        f64::EPSILON,
        &[
            ((0.8396, 5.529, 0.5742), 10.954_803_814_874_825),
            ((0.01921, 7.956, 0.154), 6_208.023_500_253_647),
            (
                (581.058_436_516_352_9, 7.636_950_965_970_755, 0.760_447_927_750_647_1),
                8.369_337_756_279_467,
            ),
        ],
    );
    // `test_nctdtrit` in scipy/special/tests/test_cdflib.py
    xsref::assert_cases(
        nctdtrit,
        1e-10,
        &[
            ((0.98, 38.0, 2.591_995_360_483_094e-97), 1.5),
            ((3000.0, 3.0, 0.001_865_778_082_632_332_8), 0.1),
            ((0.98, -3.8, 0.999_999_026_459_194_5), 15.0),
            ((9.8, 38.0, 2.252_076_291_604_796e-9), 15.0),
        ],
    );
    // Heavy-tail quantiles rounded from Arb enclosures of the roots.
    xsref::assert_cases(nctdtrit, 0.0, &[((0.0625, -4.0, 0.375), -5_893_917.397_223_783)]);
    xsref::assert_cases(nctdtrit, 0.0, &[((0.01563, 4.0, 0.3), 3_691_210_256.474_251_3)]);
    // Arb roots on the coarse search path: a positive trial, a reflected upper tail, and the
    // inclusive boundary p = 2^-13 for negative nc.
    xsref::assert_cases(
        nctdtrit,
        1e-15,
        &[
            ((1.0, 4.0, 0.25), 3.330_320_996_040_128),
            ((8.0, 5.0, 0.875), 7.673_923_141_562_145),
            ((12.0, -3.0, 1.0 / 8192.0), -11.503_154_662_530_32),
        ],
    );
    // from mpmath
    xsref::assert_cases(
        nctdtrit,
        1e-13,
        &[
            ((1.0, 2.0, 0.5), 2.809_050_333_659_89),
            ((0.01, 0.0, 0.01), -3.960_440_137_152_441_5e168),
        ],
    );
}

#[test]
fn test_nctdtrit_edge_cases() {
    let nan = f64::NAN;
    xsref::assert_nan(nctdtrit, &[(nan, 1.0, 0.5), (1.0, nan, 0.5), (1.0, 1.0, nan)]);
    xsref::assert_nan(nctdtrit, &[(0.0, 1.0, 0.5), (1.0, f64::INFINITY, 0.5), (1.0, 1.0, 1.5)]);
    // `nc + ndtri(p)` if `df = inf` or `p = 1`
    assert_eq!(xsf::nctdtrit(f64::INFINITY, 2.0, 0.3), 2.0 + xsf::ndtri(0.3));
    xsref::assert_close(xsf::nctdtrit(1.0, 1.0, 1.0), f64::INFINITY, 0.0, (1.0, 1.0, 1.0));
    // Unlike in SciPy, -inf if `p = 0`, instead of inf
    xsref::assert_close(xsf::nctdtrit(1.0, 1.0, 0.0), f64::NEG_INFINITY, 0.0, (1.0, 1.0, 0.0));
    // near `t = 0`, where the rounding of `nctdtr` can jump
    for (df, nc, p) in [(100.0, 1.0, 0.158_655_253_931_457_1), (1.0, 30.0, xsf::ndtr(-30.0))] {
        assert!(xsf::nctdtrit(df, nc, p).abs() <= 1e-15);
    }
    // `stdtri` if `nc = 0`, also in the tails
    for p in [1e-300, 0.3, 1.0 - f64::EPSILON / 2.0] {
        xsref::assert_close(xsf::nctdtrit(5.0, 0.0, p), xsf::stdtri(5.0, p), 1e-13, (5.0, 0.0, p));
    }
}

#[test]
fn test_nctdtridf() {
    // Arb root in the reflected tail, with a large negative noncentrality.
    xsref::assert_cases(
        nctdtridf,
        1e-15,
        &[((0.999_999_9, -342.496_172_654_468, -3.0), 0.000_999_999_999_827_508_2)],
    );
    // Arb root on a long tail where only the shifted CDF rounds to p.
    xsref::assert_cases(
        nctdtridf,
        f64::EPSILON.sqrt(),
        &[((0.500_000_01, -15.0, -15.0), 149_603_335.523_803_65)],
    );
    // Arb roots on rounded CDF plateaus, including both sides of the beta reflection.
    xsref::assert_cases(
        nctdtridf,
        f64::EPSILON,
        &[
            ((0.9969, -2.711, 10.2), 0.012_522_975_806_404_173),
            ((0.9005, -1.538, -0.2565), 14.715_186_204_237_16),
            ((0.9936, 2.033, 4.7), 79.823_145_050_574_84),
        ],
    );
    // `test_nctdtridf_accuracy` in scipy/special/tests/test_cdflib.py
    // the CDF barely depends on df here, e.g. d ln(p) / d ln(df) ~ 2e-5 for df = 3000
    xsref::assert_cases(
        nctdtridf,
        1e-8,
        &[
            ((0.001_865_778_082_632_332_8, 3.0, 0.1), 3000.0),
            ((0.999_999_026_459_194_5, -3.8, 15.0), 0.98),
            ((0.352_528_178_485_963_13, 0.38, 0.0015), 98.0),
            ((0.868_424_706_851_729_3, 0.38, 1.5), 980.0),
        ],
    );
    // The CDF peaks near df = 1e-4, and is lost to the same `~17 eps` at df = 1/8, 1 and 8, which
    // also limits the accuracy. The root is from mpmath.
    xsref::assert_cases(nctdtridf, 1e-8, &[((1e-7, 100.0, 1.0), 0.001_359_433_745_890_397_4)]);
    // the central beta terms of the series underflow; the root is from mpmath
    xsref::assert_cases(
        nctdtridf,
        1e-12,
        &[((3.389_564_203_107_224_7e-262, -20.0, -60.0), 5000.0)],
    );
    // the roots are from Arb
    xsref::assert_cases(
        nctdtridf,
        1e-12,
        &[
            // Choose p at df = 1 to select this root of the nonmonotone CDF.
            ((xsf::nctdtr(1.0, 10.0, 1.0), 10.0, 1.0), 1.0),
            ((1e-10, 6.0, -5.0), 0.557_081_392_262_103_4),
            ((1e-30, 7.5, -6.5), 30.295_461_303_955_605),
        ],
    );
    // Tiny Arb root sensitive to rounding of the central beta terms.
    xsref::assert_cases(nctdtridf, 4e-16, &[((0.05, 3.0, 4.0), 0.021_315_049_945_265_36)]);
    // t^2 overflows and df / t^2 underflows, but its power is near 0.6 (Arb).
    xsref::assert_cases(nctdtridf, 4e-16, &[((0.5, 1.0, 1e200), 0.001_121_521_856_200_077_5)]);
    // the CDF is above p for all df, but within its rounding
    let (p, nc, t) = (0.158_655_253_931_457_02, 1.0, -1e-20);
    xsref::assert_close(xsf::nctdtridf(p, nc, t), f64::INFINITY, 0.0, (p, nc, t));
    xsref::assert_nan(nctdtridf, &[(0.5, 1.0, 0.0)]);
}

#[test]
fn test_nctdtridf_small_lower_tail() {
    // Roots checked with the Arb CDF in tools/accuracy/specs.py. Starting at df = 1
    // selects the rising crossing below F(1) and the falling crossing above it.
    xsref::assert_cases(
        nctdtridf,
        1e-12,
        &[
            ((1e-17, 9.0, 0.4), 5.501_162_557_462_191e-19),
            ((1e-16, 9.0, 0.4), 0.878_970_788_935_126_7),
            ((1e-16, 8.6, 0.38), 5.716_101_704_805_781e-18),
        ],
    );
}

#[test]
fn test_nctdtrinc() {
    // Arb roots near zero, including a normal approximation outside the series range.
    xsref::assert_cases(
        nctdtrinc,
        1e-10,
        &[
            ((3.0, 0.674_276_017_575_953_7, 0.5), -8.246_335_867_567_755e-14),
            ((1.0, 0.996_817_009_169_139_8, 100.0), -4.848_182_980_646_967e-7),
            ((0.001, 0.750_443_346_728_247_6, 1e300), -7.472_948_057_122_222e-17),
        ],
    );
    // Both residuals have the same sign, but the shifted point is closer to the Arb root.
    xsref::assert_cases(
        nctdtrinc,
        f64::EPSILON.sqrt(),
        &[((1.0, 0.750_000_002_52, 1.0), -8.933_167_383_081_338e-9)],
    );
    xsref::assert_cases(
        nctdtrinc,
        f64::EPSILON,
        &[
            // Reflected beta starts and opposite signs of t and nc (Arb).
            ((1e10, 0.999_999_9, 5.0), -0.199_337_585_665_247_1),
            ((1e12, 0.999_999_98, 4.0), -1.490_851_752_220_267_3),
            (
                (23.528_205_576_011_782, 0.287_467_225_912_322_1, -2.119_632_377_121_931),
                -1.510_098_714_976_654_3,
            ),
            (
                (0.178_976_202_704_883_26, 0.857_128_770_684_848_3, 12.906_496_332_515_417),
                -0.500_564_063_185_106_6,
            ),
            // Long Poisson series and small noncentralities (Arb).
            ((2.0, 0.5, -50.0), -41.632_365_364_792_896),
            ((0.1104, 0.9169, -17.65), -27.968_681_599_212_32),
            ((0.1214, 0.312, -14.05), -0.066_227_295_780_614_98),
            ((0.8862, 0.9641, -18.87), -40.628_545_443_572_77),
            ((0.8862, 1.0 - 0.9641, 18.87), 40.628_545_443_572_77),
            ((1.0, 1e-10, 0.0), 6.361_340_902_404_056),
        ],
    );
    // `test_nctdtrinc_gh19896` in scipy/special/tests/test_cdflib.py
    xsref::assert_cases(
        nctdtrinc,
        5e-12,
        &[
            ((0.001, 0.001_000_212_411_985_872_6, 0.0015), 3.090_232_306_168_629),
            ((0.98, 0.099_999_999_527_969_73, 0.15), 1.406_141_304_556_198),
            ((9.8, 0.299_999_996_819_771_9, 1.5), 2.014_225_177_124_157),
            ((98.0, 0.799_999_958_571_485_6, 15.0), 13.727_067_118_283_456),
            ((10000.0, 0.001_005_062_230_783_708_5, 0.0015), 3.090_232_306_168_629),
            ((98.0, 0.099_999_999_324_025_53, 0.15), 1.431_242_787_793_622_2),
            ((0.98, 0.799_999_998_436_441_5, 15.0), 3.712_743_137_978_295),
            ((0.001, 0.998_999_999_551_634_8, 300.0), -3.086_951_096_691_082),
        ],
    );
    xsref::assert_cases(
        nctdtrinc,
        1e-14,
        &[
            // The shifted CDF rounds to p (Arb).
            ((1.0, 0.749_999_997_2, 1.0), 9.925_741_571_410_723e-9),
            // Small lower tails for t > 0, where `1 - F` loses its digits (Arb).
            ((100.0, 1e-6, 3.0), 7.853_773_961_857_769),
            ((928.0, 1e-4, 6.65), 10.411_437_056_455_14),
        ],
    );
    // Arb roots sensitive to rounding of the Poisson weights and central beta terms.
    xsref::assert_cases(
        nctdtrinc,
        4e-16,
        &[
            ((10.0, 0.001, 2.0), 5.352_587_973_122_074),
            ((3.5, 0.001, 0.5), 3.610_269_033_572_894_4),
            ((0.15, 0.001, 0.5), 4.210_150_760_986_743_5),
            ((10.0, 0.3, -1.5), -0.909_707_487_065_860_6),
        ],
    );
    // `test_nctdtrinc_zero_nc`
    for (df, t) in [(10.0, 2.0), (100.0, -3.0)] {
        let p = xsf::stdtr(df, t);
        xsref::assert_close_atol(xsf::nctdtrinc(df, p, t), 0.0, 0.0, 1e-15, (df, p, t));
    }
    // Arb inverse at the rounded stdtr(1000, 4).
    xsref::assert_close_atol(
        xsf::nctdtrinc(1000.0, xsf::stdtr(1000.0, 4.0), 4.0),
        -1.294_548_927_695_131e-13,
        0.0,
        1e-15,
        (1000.0, xsf::stdtr(1000.0, 4.0), 4.0),
    );
    xsref::assert_close(xsf::nctdtrinc(1.0, 0.0, 1.0), f64::INFINITY, 0.0, (1.0, 0.0, 1.0));
    xsref::assert_close(xsf::nctdtrinc(1.0, 1.0, 1.0), f64::NEG_INFINITY, 0.0, (1.0, 1.0, 1.0));
    xsref::assert_nan(nctdtrinc, &[(0.0, 0.5, 1.0)]);
}
