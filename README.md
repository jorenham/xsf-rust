# xsf-rust

[![GitHub License](https://img.shields.io/github/license/jorenham/xsf-rust?style=flat-square&color=333)](https://github.com/jorenham/xsf-rust/blob/master/LICENSE)
[![Crates.io Version](https://img.shields.io/crates/v/xsf?style=flat-square&color=333333)](https://crates.io/crates/xsf)
[![docs.rs](https://img.shields.io/docsrs/xsf?style=flat-square&color=333333)](https://docs.rs/xsf/)

- docs (release): [docs.rs/xsf](https://docs.rs/xsf/)
- docs (dev): [jorenham.github.io/xsf-rust](https://jorenham.github.io/xsf-rust/xsf/)
- function overview (dev): [jorenham.github.io/xsf-rust/overview](https://jorenham.github.io/xsf-rust/overview/)
- crate: [crates.io/crates/xsf](https://crates.io/crates/xsf)
- xsf (C++): [scipy/xsf](https://github.com/scipy/xsf/)

A more accurate superset of `scipy.special` in pure Rust.

It started as a port of [xsf](https://github.com/scipy/xsf/), the C++ library that powers
`scipy.special`, and has since gained many other special functions and statistical distributions.
Compared with xsf, it is [more accurate] in most of the tested domains, and [faster] on average.

[more accurate]: https://github.com/jorenham/xsf-rust/blob/master/docs/accuracy.md
[faster]: https://github.com/jorenham/xsf-rust/blob/master/docs/performance.md

All `scipy.special` functions are available, except for the orthogonal polynomial objects
(e.g. `legendre`) and the error handling (`errstate`, `geterr`, `seterr`). See
<https://docs.rs/xsf/> and the
[`scipy.special` docs](https://docs.scipy.org/doc/scipy/reference/special.html) for additional
information.

## Optional features

| Feature        | Adds                                                                 |
| -------------- | -------------------------------------------------------------------- |
| `ndarray`      | Conversion from `LegendreTable` to `ndarray::Array2`                 |
| `num-rational` | `bernoulli_exact`: exact Bernoulli numbers as `num_rational::Ratio`s |

## Docs

| Page                                                                                | Contents                                |
| ----------------------------------------------------------------------------------- | --------------------------------------- |
| [functions](https://github.com/jorenham/xsf-rust/blob/master/docs/functions.md)     | Functions and their SciPy counterparts  |
| [accuracy](https://github.com/jorenham/xsf-rust/blob/master/docs/accuracy.md)       | Relative errors versus mpmath and Arb   |
| [performance](https://github.com/jorenham/xsf-rust/blob/master/docs/performance.md) | Time per call versus xsf                |
| [hyppfq](https://github.com/jorenham/xsf-rust/blob/master/docs/hyppfq.md)           | Where `hyppfq` works and how accurately |
