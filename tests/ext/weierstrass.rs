use num_complex::{Complex64, c64};
use xsf::{
    klein_invariant, weierstrass_half_periods, weierstrass_invariants, weierstrass_p,
    weierstrass_p_prime, weierstrass_sigma, weierstrass_zeta,
};

const ZERO: Complex64 = Complex64::ZERO;
const ONE: Complex64 = Complex64::ONE;
const POLE: Complex64 = Complex64::new(f64::INFINITY, 0.0);
const CASES: [(Complex64, Complex64, Complex64); 4] = [
    (Complex64::new(0.5, 0.0), Complex64::new(4.0, 0.0), ZERO),
    (Complex64::new(0.5, 0.25), ONE, ONE),
    (Complex64::new(3.0, -2.0), Complex64::new(1.0, 2.0), Complex64::new(0.25, -1.0)),
    (Complex64::new(0.7, 1.1), Complex64::new(12.0, 0.0), Complex64::new(7.99, 0.0)),
];

/// Exactly singular cubics: g2 = 12c², g3 = 8c³ with exact products.
fn singular() -> [(Complex64, Complex64); 5] {
    let cubic = |c: Complex64| (12.0 * c * c, 8.0 * c * c * c);
    [
        (ZERO, ZERO),
        cubic(ONE),
        cubic((200_001.0 / 131_072.0).into()),
        cubic((1.0 - 2.0_f64.powi(-17)).into()),
        cubic(c64(1.0, 2.0_f64.powi(-25))),
    ]
}

fn assert_nan(y: Complex64) {
    assert!(y.re.is_nan() && y.im.is_nan(), "{y:?}");
}

// Arb at the exact binary64 inputs. For the derivative, take the linear coefficient of
// acb_series.elliptic_p.
fn check(
    f: fn(Complex64, Complex64, Complex64) -> Option<Complex64>,
    expected: [Complex64; 4],
    at_zero: Complex64,
    laurent: fn(f64) -> f64,
) {
    for ((z, g2, g3), y) in CASES.into_iter().zip(expected) {
        xsref::assert_close(f(z, g2, g3).unwrap(), y, 1e-14, (z, g2, g3));
    }
    let (g2, g3) = (c64(1.0, 2.0), c64(0.25, -1.0));
    let (a, b) = weierstrass_half_periods(g2, g3);
    for z in [ZERO, 2.0 * a, 2.0 * b, 2.0 * (a + b)] {
        assert_eq!(f(z, g2, g3), Some(at_zero));
    }
    for (g2, g3) in singular() {
        assert_nan(f(ONE, g2, g3).unwrap());
    }
    for (z, g2, g3) in [(POLE, ONE, ONE), (ONE, POLE, ONE), (ONE, ONE, c64(0.0, f64::NAN))] {
        assert_nan(f(z, g2, g3).unwrap());
    }
    // Rounding in the periods hides the residual.
    assert_eq!(f(1e30.into(), ONE, ONE), None);
    assert_eq!(f(5e15.into(), 64.0.into(), ZERO), None);
    // The Laurent series' leading terms, as the scaled argument underflows. These overflow for p
    // and p'.
    let y = f(1e-260.into(), 1e-300.into(), ZERO).unwrap();
    xsref::assert_close(y, laurent(1e-260).into(), 1e-15, y);
}

#[test]
fn test_weierstrass_p() {
    check(
        weierstrass_p,
        [
            c64(4.050_208_734_712_060_6, 0.0),
            c64(1.928_370_698_167_569_5, -2.544_145_644_603_811),
            c64(1.057_032_354_792_618_8, -3.585_443_378_446_205),
            c64(-0.800_730_536_630_012_6, -0.162_726_466_882_908_68),
        ],
        POLE,
        |x| x.powi(-2),
    );
    for (z, a, b) in CASES {
        let (w1, w3) = weierstrass_half_periods(a, b);
        for w in [w1, w3] {
            let shifted = weierstrass_p(z + 2.0 * w, a, b).unwrap();
            xsref::assert_close(shifted, weierstrass_p(z, a, b).unwrap(), 1e-14, z);
        }
    }
    // Arb. Near this double zero, symmetry makes the real part vanish and half an ulp of z moves
    // the value by 5e-12 relative.
    let y = weierstrass_p(c64(1.311, 1.311), 4.0.into(), ZERO).unwrap();
    xsref::assert_close(y, c64(0.0, -1.656_248_270_712_781_7e-9), 1e-10, y);
    // Overflow of 1/z² keeps its direction.
    for (z, g2, g3, y) in [
        (1e-200.into(), -ONE, ONE, POLE),
        (c64(0.0, 1e-155), -ONE, ONE, c64(f64::NEG_INFINITY, 0.0)),
        (c64(1e-160, 1e-160), c64(4.0, 3.0), c64(1.0, -2.0), c64(0.0, f64::NEG_INFINITY)),
        (1e-257.into(), 1e-290.into(), 1e-300.into(), POLE),
    ] {
        assert_eq!(weierstrass_p(z, g2, g3), Some(y));
    }
}

#[test]
fn test_weierstrass_p_prime() {
    check(
        weierstrass_p_prime,
        [
            c64(-15.797_491_966_513_983, 0.0),
            c64(-1.993_790_179_492_086, 11.313_741_986_962_228),
            c64(5.008_615_655_605_862, 13.852_903_149_374_729),
            c64(0.529_075_394_826_023_4, 0.678_476_806_228_956_6),
        ],
        POLE,
        |x| -2.0 * x.powi(-3),
    );
    for (z, a, b) in CASES {
        let p = weierstrass_p(z, a, b).unwrap();
        let d = weierstrass_p_prime(z, a, b).unwrap();
        xsref::assert_close(d * d, 4.0 * p * p * p - a * p - b, 2e-14, z);
    }
    // Overflow of -2/z³ keeps its direction.
    let inf = f64::INFINITY;
    for (z, g2, g3, y) in [
        (1e-160.into(), -ONE, ONE, c64(-inf, 0.0)),
        (1e-200.into(), c64(1.7e308, 1.7e308), 1e308.into(), c64(-inf, 0.0)),
        (c64(0.0, 1e-155), -ONE, ONE, c64(0.0, -inf)),
        (c64(1e-160, 1e-160), c64(4.0, 3.0), c64(1.0, -2.0), c64(inf, inf)),
        ((-1e-257).into(), 1e-290.into(), 1e-300.into(), POLE),
    ] {
        assert_eq!(weierstrass_p_prime(z, g2, g3), Some(y));
    }
    // Just below overflow, the theta form overflows but -2/z³ does not.
    for z in [c64(2.25e-103, 0.0), c64(0.0, 2.25e-103)] {
        let y = -2.0 * z.powi(-3);
        xsref::assert_close(weierstrass_p_prime(z, c64(4.0, 0.0), ONE).unwrap(), y, 1e-15, z);
    }
}

#[test]
fn test_weierstrass_zeta() {
    check(
        weierstrass_zeta,
        [
            c64(1.991_651_767_478_748_6, 0.0),
            c64(1.599_746_395_606_729_3, -0.803_150_103_720_082_6),
            c64(2.208_071_156_487_299_5, -0.251_559_536_300_185_3),
            c64(0.748_751_193_437_849_8, -0.574_731_251_890_560_5),
        ],
        POLE,
        |x| 1.0 / x,
    );
    for (z, a, b) in CASES {
        let h = 1e-5;
        let zeta = |z| weierstrass_zeta(z, a, b).unwrap();
        let d = (zeta(z + h) - zeta(z - h)) / (2.0 * h);
        xsref::assert_close(d, -weierstrass_p(z, a, b).unwrap(), 1e-9, z);
    }
}

#[test]
fn test_weierstrass_sigma() {
    check(
        weierstrass_sigma,
        [
            c64(0.499_478_972_915_087, 0.0),
            c64(0.500_174_838_807_913_5, 0.249_835_306_798_439_46),
            c64(0.245_301_720_234_535_06, -3.344_776_219_239_545_6),
            c64(0.607_071_522_152_431, 1.235_346_974_509_161_9),
        ],
        ZERO,
        |x| x,
    );
    // Arb gives -2.04e770, real by conjugation symmetry.
    let y = weierstrass_sigma(100.0.into(), ONE, (-1.0).into());
    assert_eq!(y, Some(c64(f64::NEG_INFINITY, 0.0)));
}

#[test]
fn test_weierstrass_half_periods() {
    // Arb elliptic_k on the roots of the cubic.
    let (w1, w3) = weierstrass_half_periods(12.0.into(), 7.99.into());
    xsref::assert_close(w1, c64(0.906_978_432_368_716_7, 0.0), 1e-15, "ω₁");
    xsref::assert_close(w3, c64(0.0, 1.940_892_911_451_963_5), 1e-15, "ω₃");
    for (a, b) in [
        (ONE, ONE),
        (c64(1.0, 2.0), c64(0.25, -1.0)),
        (12.0.into(), 8.001.into()),
        (c64(-1.0, 0.0), c64(-2.0, 0.0)),
    ] {
        let (x, y) = weierstrass_half_periods(a, b);
        assert!((y / x).im > 0.0);
        let (g2, g3) = weierstrass_invariants(x, y);
        xsref::assert_close(g2, a, 2e-14, (a, b));
        xsref::assert_close(g3, b, 2e-14, (a, b));
    }
    // DLMF 23.5 bases for real invariants: rectangular, then rhombic.
    let (w1, w3) = weierstrass_half_periods(12.0.into(), (-7.99).into());
    xsref::assert_close(w1, c64(1.940_892_911_451_963_5, 0.0), 1e-15, "ω₁");
    xsref::assert_close(w3, c64(0.0, 0.906_978_432_368_716_7), 1e-15, "ω₃");
    for (a, b) in [(ONE, ONE), (c64(-1.0, 0.0), ZERO), (12.0.into(), 8.001.into())] {
        let (x, y) = weierstrass_half_periods(a, b);
        assert!(x.re > 0.0 && y.im > 0.0, "{x} {y}");
        assert_eq!((x.im, y.re), (0.0, x.re / 2.0));
    }
    // Near a double root, Δ = 9t²α²/4 + α³ needs more than double-double precision. Arb.
    let (t, alpha) = (c64(2.75, 0.5), c64(1.0, -3.0) * 2.0_f64.powi(-44));
    let (x, y) = weierstrass_half_periods(3.0 * t * t + alpha, t * t * t + t * alpha / 2.0);
    xsref::assert_close(x, c64(0.764_043_943_188_815_3, -0.068_893_799_379_460_48), 1e-15, "ω₁");
    xsref::assert_close(y, c64(1.170_429_277_577_831_3, 8.812_331_072_592_269), 1e-15, "ω₃");
    // Δ underflows, but its square root does not.
    let tiny = c64(0.0, 1e-180);
    let (x, y) = weierstrass_half_periods(12.0 + tiny, 8.0 + tiny);
    let (g2, g3) = weierstrass_invariants(x, y);
    xsref::assert_close(g2, 12.0 + tiny, 1e-14, x);
    xsref::assert_close(g3, 8.0 + tiny, 1e-14, y);
    for (a, b) in singular() {
        let (x, y) = weierstrass_half_periods(a, b);
        assert_nan(x);
        assert_nan(y);
    }
}

#[test]
fn test_weierstrass_invariants() {
    // Arb elliptic_invariants, rescaled from periods 1 and tau.
    let (x, y) = weierstrass_invariants(c64(0.5, 0.25), c64(-0.25, 0.75));
    xsref::assert_close(x, c64(-20.776_935_618_937_944, -81.493_830_013_187_97), 3e-15, 2);
    xsref::assert_close(y, c64(-137.071_964_517_861_4, -40.215_586_429_833_614), 3e-15, 3);
    let (x, y) = weierstrass_invariants(c64(0.5, 0.0), c64(0.0, 0.5));
    xsref::assert_close(x, c64(189.072_720_129_233_86, 0.0), 3e-15, 2);
    // g3 = 0 by symmetry, up to rounding of terms of size about 400.
    xsref::assert_close_atol(y, ZERO, 0.0, 1e-12, 3);
    for (a, b) in [(ZERO, ONE), (ONE, ONE), (ONE, -Complex64::I), (POLE, ONE)] {
        let (x, y) = weierstrass_invariants(a, b);
        assert_nan(x);
        assert_nan(y);
    }
}

#[test]
fn test_klein_invariant() {
    // Arb modular_j / 1728.
    xsref::assert_cases(
        klein_invariant,
        1e-14,
        &[
            (Complex64::I, ONE),
            (c64(0.2, 1.4), c64(1.617_853_803_241_605_2, -3.621_891_933_351_213)),
            (c64(0.0, 0.01), c64(4.342_372_046_054_691_3e269, 0.0)),
            (c64(0.34, 0.01), c64(-5.496_103_615_315_028e17, 1.354_667_874_104_914_6e17)),
        ],
    );
    assert_eq!(klein_invariant(c64(0.0, 1e3)), POLE);
    xsref::assert_nan(klein_invariant, &[ZERO, -Complex64::I, POLE]);
}
