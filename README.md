# xsf-rust

[![GitHub License](https://img.shields.io/github/license/jorenham/xsf-rust?style=flat-square&color=333)](https://github.com/jorenham/xsf-rust/blob/master/LICENSE)
[![Crates.io Version](https://img.shields.io/crates/v/xsf?style=flat-square&color=333333)](https://crates.io/crates/xsf)
[![docs.rs](https://img.shields.io/docsrs/xsf?style=flat-square&color=333333)](https://docs.rs/xsf/)

- docs (release): [docs.rs/xsf](https://docs.rs/xsf/)
- docs (dev): [jorenham.github.io/xsf-rust](https://jorenham.github.io/xsf-rust/xsf/)
- crate: [crates.io/crates/xsf](https://crates.io/crates/xsf)
- xsf (C++): [scipy/xsf](https://github.com/scipy/xsf/)

This crate provides pure Rust implementations of `scipy.special` functions, translated from the
[xsf](https://github.com/scipy/xsf/) C++ library that powers `scipy.special`.

All `scipy.special` functions are available, except for the orthogonal polynomial objects
(e.g. `legendre`) and the error handling (`errstate`, `geterr`, `seterr`). See
<https://docs.rs/xsf/> and the
[`scipy.special` docs](https://docs.scipy.org/doc/scipy/reference/special.html) for additional
information.

## Docs

- [`functions.md`](https://github.com/jorenham/xsf-rust/blob/master/docs/functions.md) — public `xsf` functions and their SciPy counterparts
- [`accuracy.md`](https://github.com/jorenham/xsf-rust/blob/master/docs/accuracy.md) — relative errors versus mpmath, next to xsf (or SciPy or NumPy) and the Rust std
- [`hyppfq.md`](https://github.com/jorenham/xsf-rust/blob/master/docs/hyppfq.md) — where `hyppfq` returns `None`, and its errors elsewhere, for $`p \le 4`$, $`q \le 3`$, and $`p = q + 1 \le 8`$
- [`performance.md`](https://github.com/jorenham/xsf-rust/blob/master/docs/performance.md) — time per call of xsf-rust and xsf over the accuracy domains
- [`scipy.md`](https://github.com/jorenham/xsf-rust/blob/master/docs/scipy.md) — the `scipy.special` functions that SciPy computes partly or entirely without xsf
