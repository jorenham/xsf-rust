use xsf::{gammainc, gammaincc, ndtr, pearson_cdf, pearson_logpdf, pearson_pdf, pearson_sf, stdtr};

const INF: f64 = f64::INFINITY;
const NAN: f64 = f64::NAN;

/// The PDF, CDF and SF
fn pearson((x, skew, kurt): (f64, f64, f64)) -> [f64; 3] {
    [pearson_pdf, pearson_cdf, pearson_sf].map(|f| f(x, skew, kurt).unwrap())
}

fn logpdf((x, skew, kurt): (f64, f64, f64)) -> f64 {
    pearson_logpdf(x, skew, kurt).unwrap()
}

// The expected values are from Arb, by rigorous quadrature of the differential equation or by the
// incomplete beta function.

#[test]
fn test_pearson() {
    xsref::assert_cases(
        pearson,
        1e-14,
        &[
            // 0
            (
                (1.2, 0.0, 0.0),
                [0.194_186_054_983_212_95, 0.884_930_329_778_291_7, 0.115_069_670_221_708_28],
            ),
            // I
            (
                (1.5, 0.5, -0.3),
                [0.133_489_071_702_951_46, 0.913_456_071_322_547_7, 0.086_543_928_677_452_3],
            ),
            // II
            (
                (0.7, 0.0, -1.9999),
                [0.000_147_011_250_297_676_36, 0.500_065_035_168_095_2, 0.499_934_964_831_904_8],
            ),
            // III
            (
                (-0.5, 2.0, 6.0),
                [0.606_530_659_712_633_4, 0.393_469_340_287_366_6, 0.606_530_659_712_633_4],
            ),
            // III, skewed to the left
            (
                (-9.0, -0.5, 0.375),
                [4.388_311_780_818_441e-09, 1.526_241_339_650_480_5e-09, 0.999_999_998_473_758_6],
            ),
            // VI
            (
                (3.0, 40.0, 2399.0),
                [0.000_700_703_697_611_374_2, 0.996_379_032_653_613_6, 0.003_620_967_346_386_416],
            ),
            // VI, near V
            (
                (2.5, 0.5, 0.44),
                [0.025_917_393_691_675_016, 0.985_719_732_994_347_5, 0.014_280_267_005_652_509],
            ),
            // IV
            (
                (-3.0, 0.5, 0.7),
                [
                    0.000_906_260_284_367_219_4,
                    0.000_189_711_244_740_732_28,
                    0.999_810_288_755_259_2,
                ],
            ),
            // IV
            (
                (12.0, 1.0, 1e8),
                [2.092_277_637_155_070_8e-05, 0.999_934_436_968_069_8, 6.556_303_193_014_575e-05],
            ),
            // nearly normal
            (
                (-6.0, 0.0, 1e-20),
                [6.075_882_849_823_285e-09, 9.865_876_450_376_98e-10, 0.999_999_999_013_412_3],
            ),
            // nearly normal
            (
                (5.0, 0.01, 1.875e-4),
                [1.780_855_426_150_798_2e-06, 0.999_999_648_309_949, 3.516_900_509_678_794e-07],
            ),
            // nearly normal, where x rounds to the mean of the beta distribution
            (
                (-7.95, 1e-19, 0.0),
                [7.527_687_289_030_978e-15, 9.325_575_771_681_228e-16, 0.999_999_999_999_999_1],
            ),
            // a far tail
            ((1000.0, 0.5, 0.7), [3.747_546_620_672_996e-52, 1.0, 1.594_786_789_866_818_9e-50]),
        ],
    );
}

#[test]
fn test_pearson_logpdf() {
    xsref::assert_cases(
        logpdf,
        1e-15,
        &[
            ((1.2, 0.0, 0.0), -1.638_938_533_204_672_6),
            ((-60.0, 0.0, 0.0), -1_800.918_938_533_204_7),
            ((-1e12, 0.5, 0.7), -675.715_117_937_820_5),
            ((1e200, 0.5, 0.7), -11_284.058_143_416_02),
            ((1e12, 0.5, 0.375), -3_999_999_999_607.253_4),
            ((1e9, 0.5, 0.4), -4_275.667_427_475_292),
            ((39.7438, 0.0, -3.792_5e-3), -6_354.854_309_504_378),
            ((-39.7438, 0.0, -3.792_5e-3), -6_354.854_309_504_378),
            ((-3.999, 0.5, 0.375), -109.338_890_790_656_35),
            ((-1.5, 2.0, 1e6), -2.587_142_545_164_339),
            ((1e15, 0.0, 0.0), -5e29),
        ],
    );
}

#[test]
fn test_pearson_special_cases() {
    for x in [-3.0, -0.4, 0.0, 1.1, 6.0] {
        let [_, cdf, sf] = pearson((x, 0.0, 0.0));
        xsref::assert_close([cdf, sf], [ndtr(x), ndtr(-x)], 1e-14, x);

        let (a, y) = (16.0, 16.0 + 4.0 * x);
        let [_, cdf, sf] = pearson((x, 0.5, 0.375));
        xsref::assert_close([cdf, sf], [gammainc(a, y), gammaincc(a, y)], 1e-14, x);

        let (df, t) = (7.0, x * 1.4_f64.sqrt());
        let [_, cdf, sf] = pearson((x, 0.0, 2.0));
        xsref::assert_close([cdf, sf], [stdtr(df, t), stdtr(df, -t)], 1e-14, x);
    }
}

#[test]
fn test_pearson_continuity() {
    // Types III and V
    let borders = |skew: f64| {
        let r = skew.hypot(2.0);
        [1.5 * skew * skew, 6.0 * (skew * skew - 2.0 + r) / (6.0 - r)]
    };
    for skew in [1e-3, 0.1, 1.0, 3.0] {
        for kurt in borders(skew) {
            for x in [-0.5, 0.3, 4.0] {
                let [below, above] = [1.0 - 1e-14, 1.0 + 1e-14].map(|t| (x, skew, kurt * t));
                xsref::assert_close(pearson(below), pearson(above), 1e-12, above);
            }
        }
    }
}

#[test]
fn test_pearson_limits() {
    for (skew, kurt) in [(0.0, 0.0), (1.0, 0.0), (1.0, 1.5), (3.0, 20.0), (-0.2, 9.0)] {
        assert_eq!(pearson((-INF, skew, kurt)), [0.0, 0.0, 1.0]);
        assert_eq!(pearson((INF, skew, kurt)), [0.0, 1.0, 0.0]);
        assert_eq!([-INF, INF].map(|x| logpdf((x, skew, kurt))), [-INF; 2]);
    }
    // Outside the support
    for (x, skew, kurt) in [(-1.5, 2.0, 6.0), (-4.5, 0.5, 0.3), (-2.0, 2.0, 8.0)] {
        assert_eq!(pearson((x, skew, kurt)), [0.0, 0.0, 1.0]);
        assert_eq!(pearson((-x, -skew, kurt)), [0.0, 1.0, 0.0]);
        assert_eq!(logpdf((x, skew, kurt)), -INF);
    }

    // At an end of the support, where the shape of the beta distribution is 1, 1/2, 3/2 and 1.6
    let ends = [
        (-1.0, 2.0, 6.0, 1.0),
        (-1.0, 1.0, 0.0, INF),
        (3.0, 1.0, 0.0, 0.0),
        (12.0, 6.5, 48.375, 0.0),
    ];
    for (x, skew, kurt, pdf) in ends {
        let cdf = f64::from(x > 0.0);
        assert_eq!(pearson((x, skew, kurt)), [pdf, cdf, 1.0 - cdf]);
        assert_eq!(pearson((-x, -skew, kurt)), [pdf, 1.0 - cdf, cdf]);
        assert_eq!(logpdf((x, skew, kurt)), pdf.ln());
    }

    // Inside the support, close to its end
    let near_ends = [
        (
            (-1.0 - 2.0 * f64::EPSILON, 2.0, 6.0 + 12.0 * f64::EPSILON),
            [0.999_999_999_999_906_7, 9.860_761_315_261_721e-32, 1.0],
        ),
        (
            (-2_f64.powi(-60), 2_f64.powi(60), 2_f64.powi(120)),
            [2.081_668_171_172_168_4e-18, 1.0, 7.523_163_845_262_64e-37],
        ),
        (
            (-6.103_515_670_474_734e-5, 16_384.0, 268_435_455.0),
            [263_882_790_469.630_34, 0.999_999_996_274_703_7, 3.725_296_337_573_825e-9],
        ),
    ];
    xsref::assert_cases(pearson, 1e-13, &near_ends);

    // Far tails, at and next to where the beta distribution ends
    assert_eq!(pearson((2_f64.powi(250), 0.0, 0.0)), [0.0, 1.0, 0.0]);
    let args = (-8.686_677_075_752_03e18, -0.024_633_835_233_242_658, 0.000_910_238_757_447_821);
    assert_eq!(pearson(args), [0.0, 0.0, 1.0]);

    let all = |x, skew, kurt| {
        [pearson_pdf, pearson_logpdf, pearson_cdf, pearson_sf].map(|f| f(x, skew, kurt))
    };
    let undefined = [
        (NAN, 0.0, 0.0),
        (0.0, NAN, 0.0),
        (0.0, 0.0, NAN),
        (0.0, 0.0, -2.0),
        (0.0, 1.0, -1.5),
        (0.0, INF, 1.0),
        (0.0, 0.0, -INF),
    ];
    for (x, skew, kurt) in undefined {
        assert!(
            all(x, skew, kurt)
                .iter()
                .all(|y| y.is_some_and(f64::is_nan)),
            "{skew} {kurt}"
        );
    }
    // Close to the largest excess kurtosis, at skewness^2
    let (skew, kurt) = (2_f64.powi(165), 2_f64.powi(330));
    let actual = [pearson_logpdf, pearson_sf].map(|f| f(0.0, skew, kurt).unwrap());
    let expected = [-340.622_947_727_384_94, 4.571_949_565_129_1e-100];
    xsref::assert_close(actual, expected, 1e-14, skew);
    assert_eq!(all(0.0, 1.0, 1.1e100), [None; 4]);
    assert_eq!(all(0.0, 1.0, INF), [None; 4]);
}
