# Docs

| file                               | contents                                                                                                       |
| ---------------------------------- | -------------------------------------------------------------------------------------------------------------- |
| [`accuracy.md`](accuracy.md)       | relative errors versus mpmath, next to xsf (or SciPy or NumPy) and the Rust std                                |
| [`functions.md`](functions.md)     | public `xsf` functions and their SciPy counterparts                                                            |
| [`hyppfq.md`](hyppfq.md)           | where `hyppfq` returns `None`, and its errors elsewhere, for $`p \le 4`$, $`q \le 3`$, and $`p = q + 1 \le 8`$ |
| [`performance.md`](performance.md) | time per call of xsf-rust and xsf over the accuracy domains                                                    |
| [`scipy.md`](scipy.md)             | the `scipy.special` functions that SciPy computes partly or entirely without xsf                               |

## Tools

| `just` recipe | does                                                                                                 |
| ------------- | ---------------------------------------------------------------------------------------------------- |
| `accuracy`    | regenerates [`accuracy.md`](accuracy.md)                                                             |
| `bench`       | regenerates [`performance.md`](performance.md)                                                       |
| `pfq-map`     | regenerates the maps of [`hyppfq.md`](hyppfq.md)                                                     |
| `fuzz-diff`   | finds random inputs where the working tree (or `--head`) is less accurate than `--base` (Arb checks) |
| `domain-diff` | counts per domain the better and worse inputs, and the time ratio, of the working tree vs `--base`   |
| `stale-rows`  | lists the rows of [`accuracy.md`](accuracy.md) that the working tree (or `--head`) leaves stale      |

Usage: `just fuzz-diff [--base REV] [--head REV] [--only NAME ...] [--cases N]` and
`just domain-diff [--base REV] [--head REV] [--only NAME ...] [--points N] [--phase PHASE]`; see
[`fuzz_diff.py`](../tools/accuracy/fuzz_diff.py) and [`domain_diff.py`](../tools/accuracy/domain_diff.py).

`just bench [NAME ...] [--section TITLE] [--points N]` prints to stdout when given names or
`--section`, and otherwise rewrites [`performance.md`](performance.md). Quote
titles that contain spaces, as in `just bench --section "Airy functions"`.

| `domain-diff` exit | meaning (checked in this order)                                                     |
| ------------------ | ----------------------------------------------------------------------------------- |
| 1 `FAIL`           | a regression                                                                        |
| 3 `SLOW`           | a time ratio above 1.25 (`-`: base too fast, a panic, too few runs, or an old base) |
| 2 `INCONCLUSIVE`   | a comparison or reference is missing                                                |

`--phase accuracy` or `--phase timing` runs only that phase (without it, both run); the timing runs
the calls but discards their values, and looks up or computes no references. CI runs the two
phases in separate jobs, and fails on `SLOW` unless the PR has the label `allow-slowdown`; re-run
the timing job after adding or removing it.

`just stale-rows [--base REV] [--head REV] [--only NAME ...] [--budget SECONDS]` checks the rows
that the changes since `--base` leave unchanged; see
[`stale_rows.py`](../tools/accuracy/stale_rows.py). CI fails on a stale row, and warns about a row
whose references are not computed within the budget.

CI runs [`check_loosened_tests.py`](../tools/check_loosened_tests.py), which warns about loosened
tolerances, new property-test exclusions, and removed or ignored tests. It fails the PR unless it has
the label `allow-loosened-tests`, which re-runs the check when added or removed.
