//! No panics, e.g. from the overflow checks of debug builds, over the full input range

use core::hint;

use num_complex::c64;
use proptest::num::f32::ANY as ANY_F32;
use proptest::prelude::*;

use super::strategies::{balanced, imag, near_threshold_z};

#[allow(clippy::unnecessary_wraps)] // a `property!` check
fn no_panic<T>(value: T) -> Result<(), TestCaseError> {
    hint::black_box(value);
    Ok(())
}

property!(no_panic, hyp2f1(a, b, c, x));
property!(no_panic, hyp2f1_complex(a, b, c, re, im in imag()) => xsf::hyp2f1(a, b, c, c64(re, im)));
// a nearly integer c - a - b, and z next to the switches between the transformations
property!(no_panic, hyp2f1_balanced([a, b, c] in balanced(), x) => xsf::hyp2f1(a, b, c, x));
property!(
    no_panic,
    hyp2f1_complex_balanced([a, b, c] in balanced(), (re, im) in near_threshold_z())
        => xsf::hyp2f1(a, b, c, c64(re, im))
);
property!(no_panic, hyp1f1(a, b, x));
property!(no_panic, hypu(a, b, x));
property!(no_panic, hyp0f1(b, x));

property!(no_panic, elliprc(x, y));
property!(no_panic, elliprd(x, y, z));
property!(no_panic, elliprf(x, y, z));
property!(no_panic, elliprg(x, y, z));
property!(no_panic, elliprj(x, y, z, p));
property!(no_panic, ellip_harm(h2, k2, n in 0..100_u32, p in 0..202_u32, s) => {
    xsf::ellip_harm(h2, k2, n, p, s, 1.0, -1.0)
});
property!(no_panic, ellip_harm_2(h2, k2, n in 0..30_u32, p in 0..62_u32, s));
property!(no_panic, ellip_normal(h2, k2, n in 0..30_u32, p in 0..62_u32));

property!(no_panic, betainc(a, b, x));
property!(no_panic, betaincinv(a, b, y));
property!(no_panic, betaincc(a, b, x));
property!(no_panic, betainccinv(a, b, y));
property!(no_panic, gammainc(a, x));
property!(no_panic, gammaincc(a, x));
property!(no_panic, gammaincinv(a, p));
property!(no_panic, gammainccinv(a, p));

property!(no_panic, fdtr(a, b, x));
property!(no_panic, stdtr(nu, x));
property!(no_panic, stdtri(nu, p));
property!(no_panic, bdtr(k, n in any::<i32>(), p));
property!(no_panic, nbdtr(k in any::<i32>(), n in any::<i32>(), p));
property!(no_panic, pdtr(k, m));
property!(no_panic, smirnov(n in any::<i32>(), x));
property!(no_panic, owens_t(h, a));

property!(no_panic, bessel_j(v, x));
property!(no_panic, bessel_y(v, x));
property!(no_panic, bessel_i(v, x));
property!(no_panic, bessel_k(v, x));
property!(no_panic, bessel_j_complex(v, re, im in imag()) => xsf::bessel_j(v, c64(re, im)));
property!(no_panic, bessel_k_complex(v, re, im in imag()) => xsf::bessel_k(v, c64(re, im)));
property!(no_panic, struve_h(v, x));
property!(no_panic, struve_l(v, x));

property!(no_panic, riemann_siegel_theta(t));
property!(no_panic, riemann_siegel_z(t));

property!(no_panic, pbdv(v, x));
property!(no_panic, pbvv(v, x));
property!(no_panic, pbwa(a, x));
property!(no_panic, wright_bessel(a, b, x));

property!(no_panic, mathieu_a(m in 0..10_000_u32, q));
property!(no_panic, mathieu_b(m in 0..10_000_u32, q));
property!(no_panic, mathieu_cem(m in 0..10_000_u32, q, x));
property!(no_panic, mathieu_sem(m in 0..10_000_u32, q, x));

property!(no_panic, eval_hahn(n in 0..1000_u32, big_n in any::<u32>(), alpha, beta, x));

property!(no_panic, expit(x));
property!(no_panic, expit_f32(x in ANY_F32) => xsf::expit(x));

property!(no_panic, logit(x));
property!(no_panic, logit_f32(x in ANY_F32) => xsf::logit(x));

property!(no_panic, log_expit(x));
property!(no_panic, log_expit_f32(x in ANY_F32) => xsf::log_expit(x));

property!(no_panic, exprel(x));
property!(no_panic, exprel_f32(x in ANY_F32) => xsf::exprel(x));

property!(no_panic, logaddexp(x, y));
property!(no_panic, logaddexp_f32(x in ANY_F32, y in ANY_F32) => xsf::logaddexp(x, y));

property!(no_panic, logaddexp2(x, y));
property!(no_panic, logaddexp2_f32(x in ANY_F32, y in ANY_F32) => xsf::logaddexp2(x, y));

property!(no_panic, softplus(x));
property!(no_panic, softplus_f32(x in ANY_F32) => xsf::softplus(x));

property!(no_panic, log1mexp(x));
property!(no_panic, log1mexp_f32(x in ANY_F32) => xsf::log1mexp(x));
