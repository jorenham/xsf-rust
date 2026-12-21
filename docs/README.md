# Docs

| Page                               | Contents                                |
| ---------------------------------- | --------------------------------------- |
| [`functions.md`](functions.md)     | Functions and their SciPy counterparts  |
| [`accuracy.md`](accuracy.md)       | Relative errors versus mpmath           |
| [`performance.md`](performance.md) | Time per call versus xsf                |
| [`hyppfq.md`](hyppfq.md)           | Where `hyppfq` works and how accurately |

The [function overview](https://jorenham.github.io/xsf-rust/overview/) combines the first three per
function.

## Tools

| `just` recipe   | does                                                                                                 |
| --------------- | ---------------------------------------------------------------------------------------------------- |
| `accuracy`      | regenerates [`accuracy.md`](accuracy.md), or prints to stdout with `--only`, `--section` or `--n`    |
| `bench`         | regenerates [`performance.md`](performance.md)                                                       |
| `pfq-map`       | regenerates the maps of [`hyppfq.md`](hyppfq.md)                                                     |
| `fuzz-diff`     | finds random inputs where the working tree (or `--head`) is less accurate than `--base` (Arb checks) |
| `domain-diff`   | counts per domain the better and worse inputs, and the time ratio, of the working tree vs `--base`   |
| `stale-rows`    | lists the rows of [`accuracy.md`](accuracy.md) that the working tree (or `--head`) leaves stale      |
| `fails-on-base` | lists the tests that fail with `src/` of the base, as a regression test of a fix should              |
| `libm-wobble`   | lists the tests that fail when libm rounds an ulp up or down, unless they also fail on the base      |
| `diff-coverage` | lists the lines that the branch adds or changes in `src/` and no test runs                           |

Usage: `just fuzz-diff [--base REV] [--head REV] [--only NAME ...] [--cases N]` and
`just domain-diff [--base REV] [--head REV] [--only NAME ...] [--points N] [--phase PHASE]`; see
[`fuzz_diff.py`](../tools/accuracy/fuzz_diff.py) and [`domain_diff.py`](../tools/accuracy/domain_diff.py).

`just bench [NAME ...] [--section TITLE] [--points N]` prints to stdout when given names or
`--section`, and otherwise rewrites [`performance.md`](performance.md). Quote
titles that contain spaces, as in `just bench --section "Airy functions"`.

| `domain-diff` exit | meaning (checked in this order)                                                                                |
| ------------------ | -------------------------------------------------------------------------------------------------------------- |
| 1 `FAIL`           | a regression                                                                                                   |
| 3 `SLOW`           | a time ratio above 1.25 that a rerun confirms                                                                  |
| 4 `UNCONFIRMED`    | a time ratio above 1.25 whose reruns give no ratio (`-`: base too fast, a panic, too few runs, or an old base) |
| 2 `INCONCLUSIVE`   | a comparison or reference is missing                                                                           |

`--phase accuracy` or `--phase timing` runs only that phase (without it, both run); the timing runs
the calls but discards their values, and looks up or computes no references. CI runs the two
phases in separate jobs. It fails on `FAIL` and `UNCONFIRMED`, and on `SLOW` unless the PR has the
label `allow:slowdown` (re-run the timing job after adding or removing it); `INCONCLUSIVE` only
warns.

`just stale-rows [--base REV] [--head REV] [--only NAME ...] [--budget SECONDS]` checks the rows
that the changes since `--base` leave unchanged; see
[`stale_rows.py`](../tools/accuracy/stale_rows.py). CI fails on a stale row, and warns about a row
whose references are not computed within the budget.

CI runs [`check_loosened_tests.py`](../tools/lints/check_loosened_tests.py), which warns about
loosened tolerances, new property-test exclusions, and removed or ignored tests. It fails the PR
unless it has the label `allow:loosened-tests`, which re-runs the check when added or removed.

CI also checks added lines in `src/` for zero hits. Add tests or use `allow:uncovered` if the gap is
intentional, for example when only property tests or doctests cover those lines. Adding or removing
the label re-runs the check. If measurement fails or times out, the check passes and the summary
says “Coverage unavailable”. Toolchain setup failures fail the job.
