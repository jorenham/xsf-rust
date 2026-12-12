use xsf::{comb, kolmogn2, kolmogn2c};

fn two_sample_cdf((m, n, x): (i32, i32, f64)) -> f64 {
    kolmogn2(m, n, x)
}

fn two_sample_sf((m, n, x): (i32, i32, f64)) -> f64 {
    kolmogn2c(m, n, x)
}

#[test]
fn lattice_probabilities() {
    // Counts at each successive support point from enumerating the rank assignments.
    for (m, n, lcm, distribution) in [
        (2, 2, 2, &[(1, 4), (2, 2)][..]),
        (2, 3, 6, &[(2, 1), (3, 3), (4, 4), (6, 2)][..]),
        (2, 4, 4, &[(1, 1), (2, 8), (3, 4), (4, 2)][..]),
    ] {
        let total: i32 = distribution.iter().map(|&(_, count)| count).sum();
        let mut inside = 0;
        for &(k, count) in distribution {
            let x = f64::from(k) / f64::from(lcm);
            let below = x.next_down();
            assert!((kolmogn2(m, n, below) - f64::from(inside) / f64::from(total)).abs() < 1e-15);
            inside += count;
            let cdf = f64::from(inside) / f64::from(total);
            let sf = f64::from(total - inside) / f64::from(total);
            assert!((kolmogn2(m, n, x) - cdf).abs() < 1e-15);
            assert!((kolmogn2c(m, n, x) - sf).abs() < 1e-15);
        }
    }
}

#[test]
fn small_tails() {
    // At x = 1/100, 2^100 out of choose(200, 100) paths stay within the band.
    xsref::assert_cases(two_sample_cdf, 1e-14, &[((100, 100, 0.01), 1.399_968_409_247_435e-29)]);

    // At the last threshold below one, two paths leave the band.
    xsref::assert_cases(
        two_sample_sf,
        1e-14,
        &[((100, 101, 100.0 / 101.0), 1.109_874_776_184_824_7e-59)],
    );

    assert_eq!(kolmogn2(1050, 1050, 1.0 / 1050.0), 4.761_303_223e-315);
    assert_eq!(kolmogn2c(540, 540, 539.0 / 540.0), f64::from_bits(1));
}

#[test]
fn unequal_sample_lower_support() {
    // An odd reduced period forces one path, and an even period gives two choices per repeat.
    for (m, n, x, paths) in [(60, 59, 1.0 / 60.0, 1_u128), (99, 33, 2.0 / 99.0, 1 << 33)] {
        let cdf = paths as f64 / comb((m + n) as u128, n as u128) as f64;
        xsref::assert_close(kolmogn2(m, n, x), cdf, 5e-14, (m, n, x));
        assert_eq!(kolmogn2(m, n, x.next_down()), 0.0);
        assert_eq!(kolmogn2c(m, n, x), 1.0);
    }

    let m = i32::MAX;
    assert_eq!(kolmogn2(m, 39, 0.012_820_513_053_343_464), 4.627_537e-318);
    assert_eq!(kolmogn2(m, 4_000_000, 1.252_328_305_855_546_3e-7), 0.0);

    // The first support mass stays positive at the handoff to the strip estimate.
    let m = 400_001;
    let lcm = f64::from(m * 64);
    let x = 200_032.0 / lcm;
    let cdf = kolmogn2(m, 64, x);
    assert!(cdf > 0.0 && cdf <= kolmogn2(m, 64, 200_033.0 / lcm));
}

#[test]
fn limits_and_invalid_inputs() {
    assert_eq!(kolmogn2(1, i32::MAX, 0.5), 0.0);
    assert_eq!(kolmogn2c(1, i32::MAX, 0.75), 0.5);
    assert_eq!(kolmogn2(i32::MAX, i32::MAX - 1, 0.5), 1.0);
    assert_eq!(kolmogn2c(i32::MAX, i32::MAX - 1, 0.5), 0.0);
    assert_eq!(kolmogn2(1, 1, f64::NEG_INFINITY), 0.0);
    assert_eq!(kolmogn2c(1, 1, f64::INFINITY), 0.0);
    assert!(kolmogn2(0, 1, 1.0).is_nan());
    assert!(kolmogn2c(1, 1, f64::NAN).is_nan());
}

#[test]
fn exact_large_samples() {
    // Integer path counts for a 10,000 by 9,999 grid whose band fits the work limit.
    let cdf = 0.306_538_357_014_654_2;
    assert!((kolmogn2(10_000, 9_999, 0.01) - cdf).abs() < 5e-14);
    assert!((kolmogn2c(9_999, 10_000, 0.01) - (1.0 - cdf)).abs() < 5e-14);

    xsref::assert_cases(
        two_sample_cdf,
        5e-14,
        &[((10_000, 10_000, 0.005), 0.000_526_643_512_425_704_9)],
    );
    let sf = 0.035_188_769_577_956_86;
    assert!((kolmogn2c(10_000, 10_000, 0.02) - sf).abs() < 5e-14);
}

#[test]
fn cdf_boundary_shift() {
    // Integer path counts with both walls active and with a single dominant crossing.
    xsref::assert_cases(
        two_sample_cdf,
        2e-5,
        &[((106_426, 234_151, 0.001_847), 0.036_298_679_635_983_9)],
    );
    xsref::assert_cases(
        two_sample_cdf,
        3e-3,
        &[((16_385, 16_384, 0.005_630_321), 0.044_384_116_484_515_075)],
    );
    xsref::assert_cases(
        two_sample_cdf,
        2e-8,
        &[((10_387, 9314, 0.020_175_7), 0.963_948_335_199_133_3)],
    );
}

#[test]
fn sf_boundary_shift() {
    // Integer path counts in the upper blend and the first-crossing tail.
    xsref::assert_cases(
        two_sample_sf,
        5e-4,
        &[
            ((10_419, 5788, 0.039_121_71), 2.183_050_895_517_791e-5),
            ((10_386, 8766, 0.051_393_7), 2.349_809_997_445_873_6e-11),
            ((10_352, 6901, 0.051_223_44), 6.936_864_294_187_023e-10),
        ],
    );
    xsref::assert_cases(two_sample_sf, 2e-6, &[((80_001, 103, 0.35), 9.057_959_175_976_795e-12)]);
    xsref::assert_cases(two_sample_sf, 8e-6, &[((95_601, 100, 0.35), 1.916_472_789_735_692_6e-11)]);

    // On the last plateau below one, just two paths cross the boundary.
    xsref::assert_cases(
        two_sample_sf,
        1e-12,
        &[((40_001, 100, 40_000.0 / 40_001.0), 1.021_330_607_807_888e-302)],
    );
}

#[test]
fn monotone_at_work_and_tail_switches() {
    for (m, n, k, lcm) in [
        (600_000_000, 600, 15_000_013, 600_000_000),
        (2_457_600, 600, 59_404, 2_457_600),
        (20_011, 595, 350_246, 11_906_545),
        (i32::MAX, 8, 4_294_967_301_i64, 17_179_869_176_i64),
    ] {
        let x = k as f64 / lcm as f64;
        let y = (k + 1) as f64 / lcm as f64;
        assert!(kolmogn2(m, n, x) <= kolmogn2(m, n, y));
        assert!(kolmogn2c(m, n, x) >= kolmogn2c(m, n, y));
    }
}

#[test]
fn unbalanced_rank_counts() {
    // At either end, both smaller-sample observations must fall in the excluded rank triangle.
    let total = comb(1_000_002_u64, 2) as f64;
    for (x, ranks) in [(0.8, 200_001_u64), (0.95, 50_001)] {
        let sf = (2 * comb(ranks, 2)) as f64 / total;
        assert_eq!(kolmogn2c(1_000_000, 2, x), sf);
    }
    assert_eq!(kolmogn2(400_001, 2, 0.250_001), 1.0 / comb(400_003_u64, 2) as f64);

    // Independent integer path counts for three and eight small-sample observations.
    let cdf = kolmogn2(1_000_003, 3, 0.2);
    let sf = kolmogn2c(1_000_000, 8, 0.95);
    xsref::assert_close(cdf, 0.001_777_751_111_246_221_6, 2e-14, (1_000_003, 3, 0.2));
    xsref::assert_close(sf, 7.816_594_604_698_843e-11, 2e-14, (1_000_000, 8, 0.95));
    assert_eq!(cdf, kolmogn2(3, 1_000_003, 0.2));
    assert_eq!(sf, kolmogn2c(8, 1_000_000, 0.95));

    // Integer path count for a narrow rank band.
    xsref::assert_cases(
        two_sample_cdf,
        1e-4,
        &[((400_001, 64, 1.0 / 64.0), 3.204_127_830_404_388e-27)],
    );
}

#[test]
fn rank_band_work_limit() {
    // Independent integer path count at a threshold with short rank kernels.
    xsref::assert_cases(
        two_sample_cdf,
        1e-12,
        &[((400_001, 240, 0.0084), 3.220_628_051_550_791_6e-27)],
    );
}

#[test]
fn narrow_diagonal_lower_tail() {
    // Integer path count at z = 0.135.
    let (m, n) = (400_001, 256);
    let x = 0.135 / (f64::from(m * n) / f64::from(m + n)).sqrt();
    let cdf = 1.951_133_200_762_590_3e-25;
    xsref::assert_close(kolmogn2(m, n, x), cdf, 1e-12, (m, n, x));
}

#[test]
fn flat_lattice_steps() {
    let m = i32::MAX;
    let lcm = 2.0 * f64::from(m);
    let x = 2_147_487_370.0 / lcm;
    let next = 2_147_487_371.0 / lcm;
    assert_eq!(kolmogn2(m, 2, x), 0.500_001_733_888_299_7);
    assert_eq!(kolmogn2(m, 2, x), kolmogn2(m, 2, next));
    assert_eq!(kolmogn2c(m, 2, x), kolmogn2c(m, 2, next));
    assert!(kolmogn2(m, 2, 0.5) < kolmogn2(m, 2, 0.5 + 1.0 / lcm));

    let x: f64 = 21.0 / 52.0;
    let below = x.next_down();
    assert_eq!(kolmogn2(13, 4, below), kolmogn2(13, 4, x));
    assert_eq!(kolmogn2c(13, 4, below), kolmogn2c(13, 4, x));
}

#[test]
fn large_tail_and_size_transitions() {
    assert_eq!(kolmogn2(43_538, 43_538, 11.0 / 43_538.0), f64::from_bits(2));
    assert_eq!(kolmogn2c(10_313, 10_313, 2755.0 / 10_313.0), f64::from_bits(1));

    // The integer-count CDF increases across the former size cutoff.
    let x = 0.029_531_679_360_962_917;
    let a = kolmogn2(10_312, 430, x);
    let b = kolmogn2(10_313, 430, x);
    assert!((a - 0.146_883_680_230_002_62).abs() < 5e-14);
    assert!((b - 0.146_883_998_527_607_3).abs() < 5e-14);
    assert!(a < b);

    xsref::assert_cases(
        two_sample_cdf,
        4.5e-13,
        &[((20_011, 1024, 0.005), 3.843_716_214_717_694e-20)],
    );
    xsref::assert_cases(two_sample_sf, 5e-4, &[((20_011, 1024, 0.25), 4.259_693_018_894_027e-54)]);

    // Path counts where the approximate tails are blended with the central estimate, which
    // alone is off by 4.7e-7 (SF) and 3.2e-5 (CDF).
    xsref::assert_cases(
        two_sample_sf,
        1e-4,
        &[((151_202, 270_658, 0.007_594), 2.747_834_352_910_163_3e-5)],
    );
    xsref::assert_cases(
        two_sample_cdf,
        2e-7,
        &[((106_426, 234_151, 0.0016), 0.008_161_988_957_341_194)],
    );
    // Path count past the blend, where the central estimate is returned alone.
    xsref::assert_cases(
        two_sample_sf,
        1e-7,
        &[((106_426, 234_151, 0.0055), 0.023_796_975_135_851_595)],
    );
}
