"""Find the stale rows of docs/accuracy.md: rows that the working tree (or `--head`) leaves as in
a base revision, although its xsf-rust results render them differently.

Usage (from the repository root; or `just stale-rows`):

    uv run --project tools tools/accuracy/stale_rows.py [--base REV] [--head REV]
        [--only NAME ...] [--budget SECONDS] [--jobs N]

Check the head page against the checked-out specs for missing or obsolete domain keys.
Ignore footnote marks and text. For affected functions (see `affected.py`), compare the
unchanged rows using both dump programs on the same inputs from `accuracy.py`. A row is
stale if the renderings differ on this machine with the same references and comparisons,
except for a single rounding step in `same` or the xsf-rust gmean alone, which can depend on
the C++ build or the platform libm.

The references that are not cached in `.cache/refs/` are computed for at most `--budget` seconds;
the domains left without them are reported as unchecked. (Those of some sections, e.g. the
spheroidal wave functions, take far longer than the default.) `--jobs` worker processes sample
and evaluate the inputs, a domain at a time, and compute the references.

Prints `docs/accuracy.md:<line>: ...` per stale row, `docs/accuracy.md:<line>: warning: ...`
per single-step change and `unchecked: ...` per unchecked domain. Exits with 1 for stale rows,
else 3 for unchecked domains, else 0 (including warnings alone).
"""

import argparse
import functools
import multiprocessing
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from pathlib import Path
from typing import Final

import domain_diff
import fuzz_diff
import specs

import accuracy

PAGE: Final = "docs/accuracy.md"
SPECS: Final = "tools/accuracy/specs.py"
# seconds for the references, so that the CI job stays within 5 min
BUDGET: Final = 45.0
UNCHECKED: Final = 3
ROW: Final = re.compile(r"<tr><td>(.*?)</td><td>(.*?)</td>")
FOOTNOTE: Final = re.compile(r"<sup>.*?</sup>")

type Key = tuple[str, str]  # the function and domain cells, without footnote marks


def rows(page: str, unique: bool = True) -> dict[Key, tuple[int, str]]:
    """The line number and text of each row of a page, without footnote marks. A repeated
    row raises if `unique`, else the last one is kept."""
    out: dict[Key, tuple[int, str]] = {}
    for no, line in enumerate(page.splitlines(), 1):
        if m := ROW.match(line):
            k = FOOTNOTE.sub("", m[1]), m[2]
            if unique and k in out:
                raise ValueError(
                    f"{PAGE}: duplicate row {k} on lines {out[k][0]} and {no}"
                )
            out[k] = (no, FOOTNOTE.sub("", line))
    return out


# the index of the xsf-rust gmean cell, after the function, domain, N and xsf-rust peak cells
GMEAN_CELL: Final = 4


def displayed(cell: str) -> tuple[str, str, bool]:
    """The cell without its displayed number, that number, and whether it is the error of a
    `<samp>` rather than the final percentage."""
    left, samp, right = cell.partition("<samp>")
    if samp:
        number, _, after = right.partition("</samp>")
        return left + after, number, True
    left, _, number = cell.rpartition(">")
    return left, number, False


def one_step(a: str, b: str) -> bool:
    """Whether the displayed numbers `a` and `b` differ by one unit in the last digit of the
    smaller, e.g. 9.9e-16 and 1.0e-15."""
    try:
        x, y = Decimal(a.removesuffix("%")), Decimal(b.removesuffix("%"))
        if not x or not y:
            return False
        exponent = int(min(x, y).as_tuple().exponent)  # of the last displayed digit
        return abs(x - y) == Decimal(1).scaleb(exponent)
    except ArithmeticError:  # e.g. infinite errors and dashes
        return False


def step_warning(base: str, head: str) -> str | None:
    """Warn only if the final `same` percentage or the xsf-rust gmean alone moves by one
    displayed unit."""
    old, new = base.split("</td>"), head.split("</td>")
    diff = [i for i, (a, b) in enumerate(zip(old, new)) if a != b]
    if len(old) != len(new) or len(diff) != 1:
        return None
    [i] = diff
    (left, a, samp), (right, b, samp_new) = displayed(old[i]), displayed(new[i])
    if left != right or not one_step(a, b):
        return None
    if i == GMEAN_CELL and samp and samp_new:
        return f"warning: gmean changed from {a} to {b}"
    if i == len(old) - 2 and a.endswith("%") and b.endswith("%"):  # before "</tr>"
        return f"warning: same changed from {a} to {b}"
    return None


def read_file(rev: str | None, path: str) -> str:
    """Read a file from the working tree (`rev` None) or a commit."""
    if rev is None:
        return (accuracy.ROOT / path).read_text(encoding="utf-8")
    git = ["git", "-C", str(accuracy.ROOT), "show", f"{rev}:{path}"]
    return subprocess.check_output(git, text=True, encoding="utf-8")


def key(spec: specs.Spec, di: int) -> Key:
    """The key of the row of domain `di` of `spec`."""
    return accuracy.label(spec), spec.domains[di].pretty(spec.args)


def changed(name: str, di: int, exes: list[Path]) -> bool:
    """Return whether the base and head Rust dumps differ on this domain's report inputs.
    Raise if a dump fails or returns the wrong number of results."""
    spec = specs.BY_NAME[name]
    lines = accuracy.calls([accuracy.make_job(spec, di)])
    inp = accuracy.dump_input(lines)
    timeout = fuzz_diff.RUN_TIMEOUT + fuzz_diff.LINE_TIMEOUT * len(lines)

    def dump(revision: str, exe: Path) -> str:
        out = accuracy.feed([str(exe), "xsf"], inp, timeout)
        actual = out.count("\n")
        if actual != len(lines):
            domain = spec.domains[di].desc(spec.args)
            raise ValueError(
                f"{revision} ({exe.name}) {name} [{domain}]: expected {len(lines)} results, got {actual}"
            )
        return out

    base, head = exes
    return dump("base", base) != dump("head", head)


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__.splitlines()[0] if __doc__ else None
    )
    fuzz_diff.add_comparison_args(ap)
    ap.add_argument(
        "--budget",
        type=float,
        default=BUDGET,
        help="seconds for the references (default: %(default)s)",
    )
    ap.add_argument(
        "--jobs",
        type=domain_diff.positive,
        default=2,
        help="worker processes and runs (default: %(default)s)",
    )
    opts = ap.parse_args()
    if opts.head and read_file(opts.head, SPECS) != read_file(None, SPECS):
        sys.exit(
            f"{SPECS} at --head {opts.head} differs from the checkout. Run from that revision."
        )
    # (a PR may remove a duplicate row of the base)
    old = rows(read_file(opts.base, PAGE), unique=False)
    new = rows(read_file(opts.head, PAGE))
    expected = {key(s, di) for s in specs.SPECS for di in range(len(s.domains))}
    for func, domain in sorted(expected - new.keys()):
        print(f"{PAGE}:1: missing row for {func} [{domain}]")
    for k in sorted(new.keys() - expected):
        print(f"{PAGE}:{new[k][0]}: row has no matching spec domain")
    if expected != new.keys():
        sys.exit(1)
    names = domain_diff.affected_names(opts.base, opts.head)
    untouched = {k for k, (_, line) in old.items() if k in new and new[k][1] == line}
    tasks = [
        (s.name, di)
        for s in fuzz_diff.select(ap, opts.only)
        if s.func in names
        for di in range(len(s.domains))
        if key(s, di) in untouched
    ]
    if not tasks:
        return
    fuzz_diff.CACHE.mkdir(parents=True, exist_ok=True)
    exes = [fuzz_diff.program(rev) for rev in (opts.base, opts.head)]
    # (a domain per task, which samples and evaluates its inputs; the inputs of all would take
    # gigabytes)
    with multiprocessing.Pool(opts.jobs) as pool:
        results = pool.starmap(
            functools.partial(changed, exes=exes), tasks, chunksize=1
        )
    todo = [
        accuracy.make_job(specs.BY_NAME[name], di)
        for (name, di), different in zip(tasks, results, strict=True)
        if different
    ]
    accuracy.log(f"{len(todo)} rows left unchanged have changed results")

    if not todo:
        return
    checked: list[accuracy.Job] = []
    refs: list[list[accuracy.Ref | str]] = []
    compiler = accuracy.cpp_compiler()
    with ThreadPoolExecutor(1) as thread:
        cpp = thread.submit(accuracy.build_cpp, compiler)
        deadline = time.monotonic() + opts.budget
        for job in todo:
            try:
                [r] = accuracy.compute_refs([job], True, opts.jobs, deadline)
            except TimeoutError:
                desc = job.spec.domains[job.di].desc(job.spec.args)
                print(
                    f"unchecked: {job.spec.name} [{desc}], its references took too long"
                )
                continue
            checked.append(job)
            refs.append(r)
        harness = cpp.result()
        if not checked:
            sys.exit(UNCHECKED)
        shared = accuracy.outputs(
            checked, {"cpp": harness, "std": [str(exes[1]), "std"]}
        )
    ver = accuracy.versions(compiler)
    pair = []
    for exe in exes:
        outs = shared | accuracy.outputs(checked, {"rust": [str(exe), "xsf"]})
        pair.append(rows(accuracy.render(accuracy.results(checked, outs, refs), ver)))
    stale = []
    for job in checked:
        k = key(job.spec, job.di)
        base, head = pair[0][k][1], pair[1][k][1]
        no, name = new[k][0], job.spec.name
        if warning := step_warning(base, head):
            print(
                f"{PAGE}:{no}: {warning}, check locally with `just accuracy --only {name}`"
            )
        elif base != head:
            stale.append((no, name))

    for no, name in sorted(stale):
        print(
            f"{PAGE}:{no}: stale row, paste the row that `just accuracy --only {name}` prints"
        )
    if stale:
        sys.exit(1)
    if len(checked) < len(todo):
        sys.exit(UNCHECKED)


if __name__ == "__main__":
    main()
