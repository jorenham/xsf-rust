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
    np_assert_allclose!(x.map(xsf::expit), desired, rtol = 1e-15, atol = 5e-324);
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

#[test]
fn test_log_exp_f32_edges() {
    use xsf::{expit, exprel, log_expit, log1mexp, logaddexp, logaddexp2, logit, softplus};

    let (inf, nan, tiny) = (f32::INFINITY, f32::NAN, f32::from_bits(1));
    let edges = [0.0, -0.0, inf, -inf, nan, tiny, -tiny, f32::MAX, f32::MIN];
    let underflow = (f64::from(tiny) / 2.0).ln() as f32;
    let tail = [-87.33, -87.34, underflow, underflow.next_down()];
    let max_log = f64::from(f32::MAX).ln() as f32;
    let exp_overflow = [max_log.next_down(), max_log];

    macro_rules! unary {
        ($f:ident, $($inputs:expr),+) => {
            for x in edges.into_iter()$(.chain($inputs))+ {
                assert_f32_edge($f(x), $f(f64::from(x)) as f32, (stringify!($f), x));
            }
        };
    }
    let saturation = 17.328_68_f32;
    let saturation_cases = [16.0, 16.125, 16.5, saturation.next_down(), saturation];
    unary!(expit, saturation_cases, exp_overflow.map(|x| -x), tail);
    assert!(expit(16.5_f32) < 1.0, "expit(16.5) saturated to 1");
    let (low, mid, high, one) = (0.3_f32, 0.5_f32, 0.65_f32, 1.0_f32);
    let switches = [low.next_down(), low, 0.300_000_94, high, high.next_up()];
    let zero_crossing = [mid.next_down(), mid, mid.next_up()];
    unary!(logit, switches, zero_crossing, [one.next_down(), one, one.next_up()]);
    unary!(log_expit, tail.map(|x| -x), [-13.0, -15.0]);
    let eps = f32::EPSILON;
    let series = [(-eps).next_up(), -eps, eps.next_down(), eps, -0.75 * eps];
    let overflow = 93.258_21_f32;
    let subnormal_boundary = -1.0 / f32::MIN_POSITIVE;
    let negative_tail = [
        -16.0,
        subnormal_boundary.next_up(),
        subnormal_boundary.next_down(),
        subnormal_boundary * 1.01,
    ];
    unary!(exprel, series, exp_overflow, [overflow, overflow.next_up()], negative_tail);
    assert!(exprel(subnormal_boundary.next_down()).is_subnormal());
    unary!(softplus, tail, [13.0, 15.0]);
    let switch = -1.0_f32;
    let switches =
        [-3.0, switch.next_down().next_down(), switch.next_down(), switch, switch.next_up()];
    unary!(log1mexp, tail, switches);

    let (min, max) = (f32::MIN, f32::MAX);
    let pairs = [(0.0, -0.0), (-0.0, -0.0), (0.0, 0.0), (inf, inf), (-inf, -inf), (inf, -inf)]
        .into_iter()
        .chain([(-inf, -0.0), (nan, inf), (tiny, -tiny), (-inf, -tiny)])
        .chain([(min, min), (max, min), (max, max)]);
    let logaddexp_tail = tail.map(|x| (0.0, x));
    let logaddexp2_tail = [-126.0, -127.0, -150.0, -151.0].map(|x| (0.0, x));
    macro_rules! binary {
        ($f:ident, $($inputs:expr),+) => {
            for (x, y) in pairs.clone()$(.chain($inputs))+ {
                for (x, y) in [(x, y), (y, x)] {
                    let expected = $f(f64::from(x), f64::from(y)) as f32;
                    assert_f32_edge($f(x, y), expected, (stringify!($f), x, y));
                }
            }
        };
    }
    binary!(logaddexp, logaddexp_tail, [(1.0, -14.0), (1.0, -16.0), (-0.25, -1.5)]);
    let cancellation = [(-1.0, -1.0), (-1.0, (-1.0_f32).next_up()), (-1.0, (-1.0_f32).next_down())];
    binary!(logaddexp2, logaddexp2_tail, cancellation, [(1.0, -21.0), (1.0, -24.0)]);
}
