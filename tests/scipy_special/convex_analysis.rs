use crate::DENORM_MIN;

fn get_test_xy() -> [(f64, f64); 25] {
    let z1 = [-1.0, -0.5, 0.0, 0.5, 1.0];
    let z2 = z1.map(|x| z1.map(|y| (x, y)));
    z2.as_flattened().try_into().unwrap()
}

fn kl_div((x, y): (f64, f64)) -> f64 {
    xsf::kl_div(x, y)
}

fn rel_entr((x, y): (f64, f64)) -> f64 {
    xsf::rel_entr(x, y)
}

/// translated from `scipy.special.tests.test_basic.test_entr`
#[test]
fn test_entr() {
    fn xfunc(x: f64) -> f64 {
        if x < 0.0 {
            f64::NEG_INFINITY
        } else {
            -xsf::xlogy(x, x)
        }
    }

    let z = [f64::NEG_INFINITY, -1.0, -0.5, 0.0, 0.5, 1.0, f64::INFINITY];
    xsref::assert_close_atol(z.map(xsf::entr), z.map(xfunc), 1e-13, 1e-13, z);
}

/// translated from `scipy.special.tests.test_basic.test_kl_div`
#[test]
fn test_kl_div() {
    fn xfunc((x, y): (f64, f64)) -> f64 {
        if x < 0.0 || y < 0.0 || (y == 0.0 && x != 0.0) {
            // extension of natural domain to preserve convexity
            f64::INFINITY
        } else if (x.is_infinite() && x > 0.0) || (y.is_infinite() && y > 0.0) {
            // limits within the natural domain
            f64::INFINITY
        } else if x == 0.0 {
            y
        } else {
            xsf::xlogy(x, x / y) - x + y
        }
    }

    let z = get_test_xy();
    xsref::assert_close_atol(z.map(kl_div), z.map(xfunc), 1e-13, 1e-13, z);
}

#[test]
fn test_kl_div_ratio_overflow() {
    // x / y underflows or overflows; mpmath, x * (log(x) - log(y)) - x + y
    xsref::assert_cases(
        kl_div,
        1e-15,
        &[
            (
                (1.126_513_958_653_338_2e-184, 1.521_698_452_194_790_4e258),
                1.521_698_452_194_790_4e258,
            ),
            ((1e300, 1e-10), 7.128_013_788_281_542e302),
        ],
    );
}

/// translated from `scipy.special.tests.test_basic.test_rel_entr`
#[test]
fn test_rel_entr() {
    fn xfunc((x, y): (f64, f64)) -> f64 {
        if x > 0.0 && y > 0.0 {
            xsf::xlogy(x, x / y)
        } else if x == 0.0 && y >= 0.0 {
            0.0
        } else {
            f64::INFINITY
        }
    }

    let z = get_test_xy();
    xsref::assert_close_atol(z.map(rel_entr), z.map(xfunc), 1e-13, 1e-13, z);
}

/// translated from `scipy.special.tests.test_basic.test_rel_entr_gh_20710_near_zero`
#[test]
fn test_rel_entr_gh_20710_near_zero() {
    // Check accuracy of inputs which are very close
    // Known values produced using `x * mpmath.log(x / y)` with dps=30
    xsref::assert_cases(
        rel_entr,
        1e-13,
        &[
            ((0.945_665_771_343_000_1, 0.945_665_771_343_009_4), -9.325_873_406_851_269e-15),
            ((0.480_660_985_647_915_15, 0.480_660_985_647_947_74), -3.258_504_577_274_724e-14),
            ((0.786_048_657_854_401, 0.786_048_657_854_236_7), 1.643_130_076_445_403_3e-13),
        ],
    );
}

/// translated from `scipy.special.tests.test_basic.test_rel_entr_gh_20710_overflow`
#[test]
fn test_rel_entr_gh_20710_overflow() {
    // Known values produced using `x * mpmath.log(x / y)` with dps=30
    xsref::assert_cases(
        rel_entr,
        1e-13,
        &[
            // Overflow
            ((4.0, 2.22e-308), 2_839.139_983_229_607),
            // Underflow
            ((1e-200, 1e+200), -9.210_340_371_976_183e-198),
            // Subnormal
            ((2.22e-308, 1e15), -1.649_321_200_807_447_5e-305),
        ],
    );
}

/// translated from `scipy.special.tests.test_basic.test_huber`
#[test]
fn test_huber() {
    // the default rtol of `assert_allclose`
    xsref::assert_cases(
        |(delta, r)| xsf::huber(delta, r),
        1e-7,
        &[
            ((-1.0, 1.5), f64::INFINITY),
            ((2.0, 1.5), 0.5 * 1.5_f64.powi(2)),
            ((2.0, 2.5), 2.0 * (2.5 - 0.5 * 2.0)),
        ],
    );
}

#[test]
fn test_huber_nan() {
    let args = [(f64::NAN, 0.0), (0.0, f64::NAN), (-1.0, f64::NAN)];
    xsref::assert_nan(|(delta, r)| xsf::huber(delta, r), &args);
    xsref::assert_nan(pseudo_huber, &args);
}

fn pseudo_huber((delta, r): (f64, f64)) -> f64 {
    xsf::pseudo_huber(delta, r)
}

#[test]
fn test_pseudo_huber() {
    // the default rtol of `assert_allclose`
    xsref::assert_cases(
        pseudo_huber,
        1e-7,
        &[
            ((-1.0, 1.5), f64::INFINITY),
            ((2.0, 1.5), 1.0),
            ((2.0, 2.5), 41.0_f64.sqrt() - 4.0),
            // delta^2 underflows to 0, but r / delta doesn't
            ((1e-170, 1e-160), 0.0),
        ],
    );
}

#[test]
fn test_pseudo_huber_extreme() {
    // delta^2 or (r / delta)^2 over- or underflows, or |r / delta| is large
    // mpmath, r^2 / (sqrt(1 + (r / delta)^2) + 1)
    xsref::assert_cases(
        pseudo_huber,
        1e-15,
        &[
            ((5.632_860_139_466_413e-99, 1.158_620_610_502_460_7e211), 6.526_347_853_663_551e112),
            ((1e200, 1.0), 0.5),
            ((1e160, -1e150), 5e299),
            ((1e-170, 1e-100), 1e-270),
            ((1.0, 1e100), 1e100),
            ((DENORM_MIN, 1e300), 4.940_656_458_412_466e-24),
            ((f64::INFINITY, 1.0), 0.5),
        ],
    );
}
