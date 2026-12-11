"""Find the stale rows of docs/accuracy.md: rows that the working tree (or `--head`) leaves as in
a base revision, although its xsf-rust results render them differently.

Usage (from the repository root; or `just stale-rows`):

    uv run --project tools tools/accuracy/stale_rows.py [--base REV] [--head REV]
        [--only NAME ...] [--budget SECONDS] [--jobs N]

Check the head page against the checked-out specs for missing or obsolete domain keys.
Ignore footnote marks and text. For affected functions (see `affected.py`), compare the
unchanged rows using both dump programs on the same inputs from `accuracy.py`. A row is
stale if the renderings differ on this machine with the same references and comparisons.

The references that are not cached in `.cache/refs/` are computed for at most `--budget` seconds;
the domains left without them are reported as unchecked. (Those of some sections, e.g. the
spheroidal wave functions, take far longer than the default.) `--jobs` worker processes sample
and evaluate the inputs, a domain at a time, and compute the references.

Prints a line `docs/accuracy.md:<line>: ...` per stale row and a line per unchecked domain.
Exits with 1 if a row is stale, else with 3 if a domain is unchecked.
"""

import argparse
import functools
import multiprocessing
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Final

import domain_diff
import fuzz_diff
import specs

import accuracy

PAGE: Final = "docs/accuracy.md"
# seconds for the references, so that the CI job stays within 5 min
BUDGET: Final = 45.0
UNCHECKED: Final = 3
ROW: Final = re.compile(r"<tr><td>(.*?)</td><td>(.*?)</td>")
FOOTNOTE: Final = re.compile(r"<sup>.*?</sup>")

type Key = tuple[str, str]  # the function and domain cells, without footnote marks


def rows(page: str) -> dict[Key, tuple[int, str]]:
    """The line number and text of each row of a page, without footnote marks."""
    out: dict[Key, tuple[int, str]] = {}
    for no, line in enumerate(page.splitlines(), 1):
        if m := ROW.match(line):
            out[FOOTNOTE.sub("", m[1]), m[2]] = (no, FOOTNOTE.sub("", line))
    return out


def page(rev: str | None) -> str:
    """The page of the working tree (`rev` None), or of a commit."""
    if rev is None:
        return (accuracy.ROOT / PAGE).read_text(encoding="utf-8")
    git = ["git", "-C", str(accuracy.ROOT), "show", f"{rev}:{PAGE}"]
    return subprocess.check_output(git, text=True, encoding="utf-8")


def key(spec: specs.Spec, di: int) -> Key:
    """The key of the row of domain `di` of `spec`."""
    return accuracy.label(spec), spec.domains[di].pretty(spec.args)


def changed(name: str, di: int, exes: list[Path]) -> bool:
    """Compare dump text first. Only differing outputs need parsing and scoring."""
    lines = accuracy.calls([accuracy.make_job(specs.BY_NAME[name], di)])
    inp = accuracy.dump_input(lines)
    timeout = fuzz_diff.RUN_TIMEOUT + fuzz_diff.LINE_TIMEOUT * len(lines)
    base, head = (accuracy.feed([str(exe), "xsf"], inp, timeout) for exe in exes)
    if base.count("\n") != len(lines) or head.count("\n") != len(lines):
        raise ValueError(f"{name}: wrong number of dump results")
    return base != head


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
    names = domain_diff.affected_names(opts.base, opts.head)
    old, new = rows(page(opts.base)), rows(page(opts.head))
    expected = {key(s, di) for s in specs.SPECS for di in range(len(s.domains))}
    for func, domain in sorted(expected - new.keys()):
        print(f"{PAGE}:1: missing row for {func} [{domain}]")
    for k in sorted(new.keys() - expected):
        print(f"{PAGE}:{new[k][0]}: row has no matching spec domain")
    if expected != new.keys():
        sys.exit(1)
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
    stale = [
        (new[k][0], job.spec.name)
        for job in checked
        if pair[0][k := key(job.spec, job.di)][1] != pair[1][k][1]
    ]

    for no, name in sorted(stale):
        print(
            f"{PAGE}:{no}: stale row, regenerate it with `just accuracy --only {name}`"
        )
    if stale:
        sys.exit(1)
    if len(checked) < len(todo):
        sys.exit(UNCHECKED)


if __name__ == "__main__":
    main()
