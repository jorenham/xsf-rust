//! Translated into pure Rust from `xsf/cephes/owens_t.h` (scipy/xsf@ed43abd). Original header
//! comment appears below.
//!
//! Copyright Benjamin Sobotta 2012
//!
//! Use, modification and distribution are subject to the
//! Boost Software License, Version 1.0. (See accompanying file
//! LICENSE_1_0.txt or copy at <https://www.boost.org/LICENSE_1_0.txt>)
//!
//! Reference:
//! Mike Patefield, David Tandy
//! FAST AND ACCURATE CALCULATION OF OWEN'S T-FUNCTION
//! Journal of Statistical Software, 5 (5), 1-25
//!
//! The Cephes `expm1` from `cephes/unity.h` is replaced by `f64::exp_m1` from the Rust standard
//! library, like in `xsf/exp.rs`.

use core::f64::consts::{SQRT_2, TAU};

use crate::consts::SQRT_TAU_DOWN;
use crate::xsf::cephes::dd_real::{DoubleDouble as Dd, dd, two_prod_split, two_sum};
use crate::xsf::cephes::{erf, ndtr, scaled_sq};
use crate::xsf::multivariate_normal::{legendre_20, legendre_24, mills};
use crate::xsf::stats::{INV_SQRT_TAU, scale_normal};
use crate::xsf::tools::kahan_step;

/// `ln(2 pi)`, folded into the exponent of the Gaussian factor
const LN_TAU: Dd = Dd::LN_SQRT_TAU.mul_pwr2(2.0);

const OWENS_T_SELECT_METHOD: [usize; 120] = [
    0, 0, 1, 12, 12, 12, 12, 12, 12, 12, 12, 15, 15, 15, 8, 0, 1, 1, 2, 2, 4, 4, 13, 13, 14, 14,
    15, 15, 15, 8, 1, 1, 2, 2, 2, 4, 4, 14, 14, 14, 14, 15, 15, 15, 9, 1, 1, 2, 4, 4, 4, 4, 6, 6,
    15, 15, 15, 15, 15, 9, 1, 2, 2, 4, 4, 5, 5, 7, 7, 16, 16, 16, 11, 11, 10, 1, 2, 4, 4, 4, 5, 5,
    7, 7, 16, 16, 16, 11, 11, 11, 1, 2, 3, 3, 5, 5, 7, 7, 16, 16, 16, 16, 16, 11, 11, 1, 2, 3, 3,
    5, 5, 17, 17, 17, 17, 16, 16, 16, 11, 11,
];

const OWENS_T_METHODS: [i32; 18] = [1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 3, 4, 4, 4, 4, 5, 6];

const OWENS_T_HRANGE: [f64; 14] =
    [0.02, 0.06, 0.09, 0.125, 0.26, 0.4, 0.6, 1.6, 1.7, 2.33, 2.4, 3.36, 3.4, 4.8];

const OWENS_T_ARANGE: [f64; 7] = [0.025, 0.09, 0.15, 0.36, 0.5, 0.9, 0.999_99];

const OWENS_T_ORD: [f64; 18] = [
    2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 12.0, 18.0, 10.0, 20.0, 30.0, 0.0, 4.0, 7.0, 8.0, 20.0, 0.0, 0.0,
];

const OWENS_T_C: [f64; 31] = [
    1.0,
    -1.0,
    1.0,
    -0.999_999_999_999_999_8,
    0.999_999_999_999_983_9,
    -0.999_999_999_999_306_3,
    0.999_999_999_979_733_7,
    -0.999_999_999_574_958_4,
    0.999_999_993_322_623_5,
    -0.999_999_918_892_324_2,
    0.999_999_219_514_348_3,
    -0.999_993_935_137_206_7,
    0.999_961_355_976_905_5,
    -0.999_795_563_665_139_4,
    0.999_092_789_629_617_1,
    -0.996_593_837_411_918_2,
    0.989_100_171_383_861_3,
    -0.970_078_558_040_693_3,
    0.929_114_386_832_631_9,
    -0.854_205_869_595_615_6,
    0.737_965_260_330_301,
    -0.585_234_698_828_374,
    0.415_997_776_145_676_3,
    -0.258_821_087_524_194_36,
    0.137_553_582_516_389_27,
    -0.060_795_276_632_595_575,
    0.021_633_768_329_987_153,
    -0.005_934_056_934_551_867,
    0.001_174_341_481_833_294_6,
    -0.000_148_915_561_335_036_9,
    9.072_354_320_794_358e-6,
];

const OWENS_T_PTS: [f64; 13] = [
    0.003_508_203_967_645_171_6,
    0.031_279_042_338_030_756,
    0.085_266_826_283_219_45,
    0.162_450_717_308_122_77,
    0.258_511_960_491_254_36,
    0.368_075_538_406_975_3,
    0.485_010_929_056_047,
    0.602_775_141_526_185_7,
    0.714_778_842_177_532_3,
    0.814_755_109_887_601,
    0.897_110_297_559_489_7,
    0.957_238_080_859_442_6,
    0.991_788_329_746_297,
];

const OWENS_T_WTS: [f64; 13] = [
    0.018_831_438_115_323_503,
    0.018_567_086_243_977_65,
    0.018_042_093_461_223_385,
    0.017_263_829_606_398_752,
    0.016_243_219_975_989_858,
    0.014_994_592_034_116_705,
    0.013_535_474_469_662_09,
    0.011_886_351_605_820_165,
    0.010_070_377_242_777_432,
    0.008_113_054_574_229_958,
    0.006_041_900_952_847_024,
    0.003_886_221_701_074_205_7,
    0.001_679_303_108_454_609,
];

fn get_method(h: f64, a: f64) -> usize {
    let mut ihint = 14;
    let mut iaint = 7;

    for (i, &hr) in OWENS_T_HRANGE.iter().enumerate() {
        if h <= hr {
            ihint = i;
            break;
        }
    }

    for (i, &ar) in OWENS_T_ARANGE.iter().enumerate() {
        if a <= ar {
            iaint = i;
            break;
        }
    }
    OWENS_T_SELECT_METHOD[iaint * 15 + ihint]
}

fn owens_t_norm1(x: f64) -> f64 {
    erf(x / SQRT_2) / 2.0
}

fn owens_t_norm2(x: f64) -> f64 {
    // Unlike in xsf, erfc(x / √2) / 2 is ndtr(-x), which avoids the rounding error of
    // x / sqrt(2) in the tail
    ndtr(-x)
}

/// `m a` with an unnormalized low part, splitting the product without FMA
fn mul_split(m: Dd, a: f64) -> Dd {
    let (p, p_lo) = two_prod_split(m.hi, a);
    dd(p, p_lo + m.lo * a)
}

fn owens_t1(h: f64, a: f64, m: f64) -> f64 {
    let mut j = 1;
    let mut jj = 1;

    let hs = -0.5 * h * h;
    let dhs = hs.exp();
    let as_ = a * a;
    let mut aj = a / TAU;
    let mut dj = hs.exp_m1();
    let mut gj = hs * dhs;

    let mut val = a.atan() / TAU;

    loop {
        val += dj * aj / f64::from(jj);

        if m <= f64::from(j) {
            break;
        }
        j += 1;
        jj += 2;
        aj *= as_;
        dj = gj - dj;
        gj *= hs / f64::from(j);
    }

    val
}

fn owens_t2(h: f64, a: f64, ah: f64, m: f64) -> f64 {
    let mut i = 1;
    let maxi = (2.0 * m + 1.0) as i32;
    let hs = h * h;
    let as_ = -a * a;
    let y = 1.0 / hs;
    let mut val = 0.0;
    let mut comp = 0.0;
    let mut vi = a * (-0.5 * ah * ah).exp() / SQRT_TAU_DOWN;
    let mut z = owens_t_norm1(ah) / h;

    loop {
        // Unlike in xsf, compensate the sum of the decreasing moments.
        kahan_step(&mut val, &mut comp, z);
        if maxi <= i {
            break;
        }
        z = y * (vi - f64::from(i) * z);
        vi *= as_;
        i += 2;
    }
    // Unlike in xsf, retain the low bits of h^2 in the Gaussian factor.
    scale_normal(dd(val, -comp), scaled_sq(-0.5, h) - Dd::LN_SQRT_TAU)
}

fn owens_t3(h: f64, a: f64, ah: f64) -> f64 {
    let aa = a * a;
    let hh = h * h;
    let y = 1.0 / hh;

    let mut vi = a * (-ah * ah / 2.0).exp() / SQRT_TAU_DOWN;
    let mut zi = owens_t_norm1(ah) / h;
    let mut result = 0.0;
    let mut comp = 0.0;

    for (i, &c) in (0..=30).zip(&OWENS_T_C) {
        // Unlike in xsf, compensate the sum of the decreasing moments.
        kahan_step(&mut result, &mut comp, zi * c);
        zi = y * (f64::from(2 * i + 1) * zi - vi);
        vi *= aa;
    }

    // Unlike in xsf, retain the low bits of h^2 in the Gaussian factor.
    scale_normal(dd(result, -comp), scaled_sq(-0.5, h) - Dd::LN_SQRT_TAU)
}

fn owens_t4(h: f64, a: f64, m: f64) -> f64 {
    let maxi = 2.0 * m + 1.0;
    let hh = h * h;
    let naa = -a * a;
    // Unlike in xsf, compensate the sum and scale it once to avoid rounding h^2 (1 + a^2). The
    // exponent is -h^2/2 - (h^2/2) a^2 - ln(2 pi), with the products split without FMA.
    let hs = scaled_sq(-0.5, h);
    let as_ = scaled_sq(1.0, a);
    let (p, p_lo) = two_prod_split(hs.hi, as_.hi);
    let (e, e_lo) = two_sum(hs.hi, p);
    let (e, e_lo2) = two_sum(e, -LN_TAU.hi);
    let e_lo = (e_lo + e_lo2) + (hs.lo - LN_TAU.lo + p_lo + hs.hi * as_.lo + hs.lo * as_.hi);

    let mut i = 1;
    let mut ai = a;
    let mut comp = 0.0;
    let mut yi = 1.0;
    let mut result = 0.0;

    loop {
        kahan_step(&mut result, &mut comp, ai * yi);

        if maxi <= f64::from(i) {
            break;
        }

        i += 2;
        yi = (1.0 - hh * yi) / f64::from(i);
        ai *= naa;
    }

    scale_normal(dd(result, -comp), dd(e, e_lo))
}

// Positive half of the 16-point Gauss-Legendre rule on [-1, 1], nodes squared and weights divided
// by 2 pi as in T5. Generated by `tools/coeffs/bvn_tables.py`.
const T5_8: [(f64, f64); 8] = [
    (0.00902737702564715, 0.03015200112570126),
    (0.07930055981148665, 0.029062236129860558),
    (0.20977936861551008, 0.02692209621793472),
    (0.38177105339711553, 0.02380894108687808),
    (0.5706358201621722, 0.019835316827775954),
    (0.7493173785474033, 0.015144947511536597),
    (0.8922219742137979, 0.00990795605972545),
    (0.9789142101623511, 0.004321448132482721),
];

fn owens_t5(h: f64, a: f64) -> f64 {
    scale_normal(owens_t5_mass(h, a), scaled_sq(-0.5, h))
}

/// T5 without the leading Gaussian factor.
fn owens_t5_mass(h: f64, a: f64) -> Dd {
    let mut result = 0.0;
    let mut comp = 0.0;
    let aa = a * a;
    let nhh = -0.5 * h * h;

    let mut add = |pt: f64, wt: f64| {
        // Unlike in xsf, factor out the Gaussian and compensate the quadrature sum.
        let x = aa * pt;
        kahan_step(&mut result, &mut comp, wt * (nhh * x).exp() / (1.0 + x));
    };
    // Unlike in xsf, use the shorter rule when the poles at +/-i/a are at least 2 away and the
    // Gaussian exponent varies by at most 1/2.
    if a <= 0.5 && a * h <= 1.0 {
        for (pt, wt) in T5_8 {
            add(pt, wt);
        }
    } else {
        for (&pt, &wt) in OWENS_T_PTS.iter().zip(&OWENS_T_WTS) {
            add(pt, wt);
        }
    }

    mul_split(dd(result, -comp), a)
}

fn owens_t6(h: f64, a: f64) -> f64 {
    let normh = owens_t_norm2(h);
    let y = 1.0 - a;
    let r = y.atan2(1.0 + a);
    let mut result = normh * (1.0 - normh) / 2.0;

    if r != 0.0 {
        result -= r * (-y * h * h / (2.0 * r)).exp() / TAU;
    }

    result
}

fn owens_t_dispatch(h: f64, a: f64, ah: f64) -> f64 {
    if h == 0.0 {
        return a.atan() / TAU;
    }
    // Unlike in xsf, stop before h^2 can overflow once even T(h, infinity) underflows.
    if a == 0.0 || h > 40.0 {
        return 0.0;
    }
    if a == 1.0 {
        return owens_t_norm2(-h) * owens_t_norm2(h) / 2.0;
    }

    let index = get_method(h, a);
    let m = OWENS_T_ORD[index];
    let meth_code = OWENS_T_METHODS[index];

    match meth_code {
        1 => owens_t1(h, a, m),
        // Unlike in xsf, use T5 while the Gaussian varies by at most exp(8) across the interval.
        // This avoids amplifying errors in the first moment in the T2 and T3 recurrences.
        2 | 3 if ah <= 4.0 => owens_t5(h, a),
        2 => owens_t2(h, a, ah, m),
        3 => owens_t3(h, a, ah),
        4 => owens_t4(h, a, m),
        5 => owens_t5(h, a),
        6 => owens_t6(h, a),
        _ => f64::NAN,
    }
}

pub(crate) fn owens_t(mut h: f64, a: f64) -> f64 {
    if h.is_nan() || a.is_nan() {
        return f64::NAN;
    }

    /* exploit that T(-h,a) == T(h,a) */
    h = h.abs();

    /*
     * Use equation (2) in the paper to remap the arguments such that
     * h >= 0 and 0 <= a <= 1 for the call of the actual computation
     * routine.
     */
    let fabs_a = a.abs();
    let fabs_ah = fabs_a * h;

    let result = if fabs_a == f64::INFINITY {
        /* See page 13 in the paper */
        0.5 * owens_t_norm2(h)
    } else if h == f64::INFINITY {
        0.0
    } else if fabs_a <= 1.0 {
        owens_t_dispatch(h, fabs_a, fabs_ah)
    } else if fabs_a <= 2.0 && (1.0..=8.5).contains(&fabs_ah) {
        // Unlike in xsf, integrate directly when the remapping subtracts comparable tails. Bound
        // both the proximity of the poles at +/-i/a and the width of the Gaussian peak.
        let f = |x: f64| {
            let t = fabs_a * x;
            let u = h * t;
            (-0.5 * u * u).exp() / (1.0 + t * t)
        };
        // Use the shorter rule when the poles are at least 1/sqrt(2) away and the exponent varies
        // by at most 2.
        let sum = if fabs_a <= SQRT_2 && fabs_ah <= 2.0 {
            legendre_20(f)
        } else {
            legendre_24(f)
        };
        scale_normal(mul_split(sum, fabs_a), scaled_sq(-0.5, h) - LN_TAU)
    } else if fabs_a <= 4.0 && (1.0..=8.5).contains(&fabs_ah) {
        // Unlike in xsf, combine the two smaller terms of the remapping before scaling by
        // exp(-(ah)^2/2). T5 on the reciprocal interval has its poles at least 2 away.
        let normh = scale_normal(mills(h) * INV_SQRT_TAU, scaled_sq(-0.5, h));
        let corr = mills(fabs_ah).hi * (INV_SQRT_TAU.hi * (0.5 - normh))
            - owens_t5_mass(fabs_ah, 1.0 / fabs_a).hi;
        0.5 * normh + (-0.5 * fabs_ah * fabs_ah).exp() * corr
    } else if fabs_ah <= 0.67 {
        let normh = owens_t_norm1(h);
        let normah = owens_t_norm1(fabs_ah);
        0.25 - normh * normah - owens_t_dispatch(fabs_ah, 1.0 / fabs_a, h)
    } else {
        let normh = owens_t_norm2(h);
        let normah = owens_t_norm2(fabs_ah);
        f64::midpoint(normh, normah) - normh * normah - owens_t_dispatch(fabs_ah, 1.0 / fabs_a, h)
    };

    if a < 0.0 {
        /* exploit that T(h,-a) == -T(h,a) */
        return -result;
    }

    result
}
