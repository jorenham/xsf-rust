use xsf::{expit, exprel, log_expit, log1mexp, logaddexp, logaddexp2, logit, softplus};
use xsref::np_assert_allclose;

xsref::tests! {
    test_expit_f32: "expit", "f-f", |x| xsf::expit(x[0] as f32);
    test_expit_f64: "expit", "d-d", |x| xsf::expit(x[0]);
    test_logit_f32: "logit", "f-f", |x| xsf::logit(x[0] as f32);
    test_logit_f64: "logit", "d-d", |x| xsf::logit(x[0]);
    test_log_expit_f32: "log_expit", "f-f", |x| xsf::log_expit(x[0] as f32);
    test_log_expit_f64: "log_expit", "d-d", |x| xsf::log_expit(x[0]);
    test_exprel: "exprel", "d-d", |x| xsf::exprel(x[0]);
}

#[test]
fn test_expit_subnormal() {
    // mpmath
    let x = [-709.0, -710.0, -730.0, -745.0, -746.0];
    let desired =
        [1.216_780_750_623_423e-308, 4.476_286_225_675_13e-309, 9.226_315e-318, 5e-324, 0.0];
    let actual = x.map(xsf::expit);
    assert!(actual[..4].iter().all(|&y| y > 0.0), "{actual:?}");
    np_assert_allclose!(actual, desired, rtol = 1e-15, atol = 5e-324);
    assert_eq!(xsf::expit(f64::NEG_INFINITY), 0.0);
    assert!((xsf::expit(-89.0_f32) / 2.227_364e-39 - 1.0).abs() < 1e-6);
}

#[test]
fn test_exprel_below_zero() {
    // exprel(x) = 1 + x / 2 + O(x^2) rounds to the float below 1 for -eps < x < -eps / 2
    for (x, expected) in [
        (-1.998_401_444_325_281_8e-16, 0.999_999_999_999_999_9),
        (-1.7e-16, 0.999_999_999_999_999_9),
        (-1.110_223_024_625_156_8e-16, 0.999_999_999_999_999_9),
        (-1.110_223_024_625_156_5e-16, 1.0),
    ] {
        assert_eq!(xsf::exprel(x), expected, "x = {x}");
    }
    assert_eq!(xsf::exprel(-9e-8_f32), 1.0 - f32::EPSILON / 2.0);
}

#[test]
fn test_exprel_near_overflow() {
    // mpmath
    let x = [709.0, 710.0, 715.0, 716.0];
    let desired = [
        1.159_154_790_064_171e305,
        3.146_471_501_636_212_5e305,
        4.637_121_967_338_202e307,
        1.258_739_962_544_279_3e308,
    ];
    np_assert_allclose!(x.map(xsf::exprel), desired, rtol = 1e-15);
    assert_eq!([716.4, 717.0, f64::INFINITY].map(xsf::exprel), [f64::INFINITY; 3]);
    assert!((xsf::exprel(90.0_f32) / 1.356_003_7e37 - 1.0).abs() < 1e-6);
    assert_eq!([94.0, f32::INFINITY].map(xsf::exprel), [f32::INFINITY; 2]);
}

#[test]
fn test_log1mexp() {
    let xs: [f64; 5] = [-20.0, -5.0, -1.5, -1.0, -0.75];
    let expected = xs.map(|x| (-x.exp_m1()).ln());
    np_assert_allclose!(xs.map(xsf::log1mexp), expected, atol = 1e-15);

    assert!(xsf::log1mexp(0.5_f64).is_nan());

    let zero_limit = xsf::log1mexp(0.0_f64);
    assert!(zero_limit.is_infinite() && zero_limit.is_sign_negative());
}

#[track_caller]
fn assert_f32_edge(actual: f32, expected: f32, input: impl core::fmt::Debug) {
    let matches = if expected.is_nan() {
        actual.is_nan()
    } else if expected == 0.0 || expected.is_infinite() {
        actual.to_bits() == expected.to_bits()
    } else {
        actual.is_finite() && actual != 0.0 && actual.to_bits().abs_diff(expected.to_bits()) <= 1
    };
    assert!(matches, "{input:?}: got {actual:?}, expected {expected:?}");
}

const MIN_SUBNORMAL: f32 = f32::from_bits(1);
const SPECIAL_VALUES: [f32; 9] = [
    0.0,
    -0.0,
    f32::INFINITY,
    f32::NEG_INFINITY,
    f32::NAN,
    MIN_SUBNORMAL,
    -MIN_SUBNORMAL,
    f32::MAX,
    f32::MIN,
];
const SPECIAL_PAIRS: [(f32, f32); 13] = [
    (0.0, -0.0),
    (-0.0, -0.0),
    (0.0, 0.0),
    (f32::INFINITY, f32::INFINITY),
    (f32::NEG_INFINITY, f32::NEG_INFINITY),
    (f32::INFINITY, f32::NEG_INFINITY),
    (f32::NEG_INFINITY, -0.0),
    (f32::NAN, f32::INFINITY),
    (MIN_SUBNORMAL, -MIN_SUBNORMAL),
    (f32::NEG_INFINITY, -MIN_SUBNORMAL),
    (f32::MIN, f32::MIN),
    (f32::MAX, f32::MIN),
    (f32::MAX, f32::MAX),
];

// ln of half the smallest subnormal (2^-150).
const EXP_UNDERFLOW: f32 = (-150.0 * core::f64::consts::LN_2) as f32;

#[track_caller]
fn check_unary(f32_fn: fn(f32) -> f32, f64_fn: fn(f64) -> f64, xs: &[f32]) {
    for &x in SPECIAL_VALUES.iter().chain(xs) {
        assert_f32_edge(f32_fn(x), f64_fn(f64::from(x)) as f32, x);
    }
}

#[track_caller]
fn check_binary(f32_fn: fn(f32, f32) -> f32, f64_fn: fn(f64, f64) -> f64, pairs: &[(f32, f32)]) {
    for &(x, y) in SPECIAL_PAIRS.iter().chain(pairs) {
        for (x, y) in [(x, y), (y, x)] {
            assert_f32_edge(f32_fn(x, y), f64_fn(f64::from(x), f64::from(y)) as f32, (x, y));
        }
    }
}

#[test]
fn test_expit_f32_edges() {
    let saturation = 17.328_68_f32; // The reference first rounds to 1 (1 ulp lets f32 be early).
    let exp_overflow = f64::from(f32::MAX).ln() as f32;
    check_unary(
        expit,
        expit,
        &[
            // No premature saturation, then the reference's rounding to 1.
            16.0,
            16.125,
            16.5,
            saturation.next_down(),
            saturation,
            // Straddle the overflow of exp(-x), where expit falls back to exp(x).
            -exp_overflow.next_down(),
            -exp_overflow,
            // Normal to subnormal, then smallest subnormal to zero.
            -87.33,
            -87.34,
            EXP_UNDERFLOW,
            EXP_UNDERFLOW.next_down(),
        ],
    );
    assert!(expit(16.5_f32) < 1.0, "expit(16.5) saturated to 1");
}

#[test]
fn test_logit_f32_edges() {
    check_unary(
        logit,
        logit,
        &[
            // Formula switches at 0.3 and 0.65.
            0.3_f32.next_down(),
            0.3,
            0.300_000_94, // Catches a lower switch moved to 0.31.
            0.65,
            0.65_f32.next_up(),
            // Zero crossing.
            0.5_f32.next_down(),
            0.5,
            0.5_f32.next_up(),
            // Upper domain endpoint.
            1.0_f32.next_down(),
            1.0,
            1.0_f32.next_up(),
        ],
    );
}

#[test]
fn test_log_expit_f32_edges() {
    check_unary(
        log_expit,
        log_expit,
        &[
            // Normal to subnormal, then smallest subnormal to negative zero.
            87.33,
            87.34,
            -EXP_UNDERFLOW,
            -EXP_UNDERFLOW.next_down(),
            // The correction to x first survives, then rounds away.
            -13.0,
            -15.0,
        ],
    );
}

#[test]
fn test_exprel_f32_edges() {
    let exp_overflow = f64::from(f32::MAX).ln() as f32;
    let overflow = 93.258_21_f32; // Last finite result before exprel overflows.
    let subnormal_boundary = -1.0 / f32::MIN_POSITIVE;
    check_unary(
        exprel,
        exprel,
        &[
            // Series cutoffs and rounding just below 1.
            (-f32::EPSILON).next_up(),
            -f32::EPSILON,
            f32::EPSILON.next_down(),
            f32::EPSILON,
            -0.75 * f32::EPSILON,
            // expm1 overflows before exprel does.
            exp_overflow.next_down(),
            exp_overflow,
            overflow,
            overflow.next_up(),
            // The exponential term still matters at -16.
            -16.0,
            // Normal to subnormal in the -1/x tail, and deeper, where clamping shows.
            subnormal_boundary.next_up(),
            subnormal_boundary.next_down(),
            subnormal_boundary * 1.01,
        ],
    );
    assert!(exprel(subnormal_boundary.next_down()).is_subnormal());
}

#[test]
fn test_softplus_f32_edges() {
    check_unary(
        softplus,
        softplus,
        &[
            // Normal to subnormal, then smallest subnormal to zero.
            -87.33,
            -87.34,
            EXP_UNDERFLOW,
            EXP_UNDERFLOW.next_down(),
            // The correction to x first survives, then rounds away.
            13.0,
            15.0,
        ],
    );
}

#[test]
fn test_log1mexp_f32_edges() {
    check_unary(
        log1mexp,
        log1mexp,
        &[
            // Normal to subnormal, then smallest subnormal to negative zero.
            -87.33,
            -87.34,
            EXP_UNDERFLOW,
            EXP_UNDERFLOW.next_down(),
            // Formula switch at -1. The other formula misses by 7 ulp at -3 and by 2 ulp
            // two floats below -1.
            -3.0,
            (-1.0_f32).next_down().next_down(),
            (-1.0_f32).next_down(),
            -1.0,
            (-1.0_f32).next_up(),
        ],
    );
}

#[test]
fn test_logaddexp_f32_edges() {
    check_binary(
        logaddexp,
        logaddexp,
        &[
            // Normal to subnormal, then smallest subnormal to zero.
            (0.0, -87.33),
            (0.0, -87.34),
            (0.0, EXP_UNDERFLOW),
            (0.0, EXP_UNDERFLOW.next_down()),
            // The correction to 1 first survives, then rounds away.
            (1.0, -14.0),
            (1.0, -16.0),
            // Near cancellation between the maximum and the correction.
            (-0.25, -1.5),
        ],
    );
}

#[test]
fn test_logaddexp2_f32_edges() {
    check_binary(
        logaddexp2,
        logaddexp2,
        &[
            // Normal to subnormal; the correction 2^y / ln 2 still rounds up at -150, not at -151.
            (0.0, -126.0),
            (0.0, -127.0),
            (0.0, -150.0),
            (0.0, -151.0),
            // Exact and near cancellation.
            (-1.0, -1.0),
            (-1.0, (-1.0_f32).next_up()),
            (-1.0, (-1.0_f32).next_down()),
            // The correction to 1 first survives, then rounds away.
            (1.0, -21.0),
            (1.0, -24.0),
        ],
    );
}
