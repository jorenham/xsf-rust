"""Find the stale rows of docs/accuracy.md: rows that the working tree (or `--head`) leaves as in
a base revision, although its xsf-rust results render them differently.

Usage (from the repository root; or `just stale-rows`):

    uv run --project tools tools/accuracy/stale_rows.py [--base REV] [--head REV]
        [--only NAME ...] [--budget SECONDS] [--jobs N]

Of the specs affected by the changes since `--base` (see `affected.py`), it takes the domains
whose rows are in the page of both revisions and equal apart from footnote marks. It evaluates
their inputs of `accuracy.py` with the dump programs of both revisions (see `fuzz_diff.program`),
and renders the domains with different results as `accuracy.py` does, for both revisions, with
the same references and C++ results. A row is stale if the two renderings differ. As both
renderings are made on the same machine, this does not depend on the machine that generated the
page.

The references that are not cached in `.cache/refs/` are computed for at most `--budget` seconds;
the domains left without them are reported as unchecked. (Those of some sections, e.g. the
spheroidal wave functions, take far longer than the default.) `--jobs` worker processes sample
and evaluate the inputs, a domain at a time, and compute the references.

Prints a line `docs/accuracy.md:<line>: ...` per stale row, then a line per unchecked domain.
Exits with 1 if a row is stale, else with 2 if a domain is unchecked.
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


def changed(name: str, di: int, exes: list[Path]) -> bool | str:
    """Whether the xsf-rust results of domain `di` of the spec `name` differ between the dump
    programs `exes` on the inputs of `accuracy.py`, or how a program failed."""
    lines = accuracy.calls([accuracy.make_job(specs.BY_NAME[name], di)])
    base, head = (fuzz_diff.evaluate(exe, lines) for exe in exes)
    if isinstance(base, str) or isinstance(head, str):
        return f"base {base}" if isinstance(base, str) else f"head {head}"
    return any(fuzz_diff.differ(x, y, 0.0) for x, y in zip(base, head, strict=True))


def rendered(
    jobs: list[accuracy.Job],
    refs: list[list[accuracy.Ref | str]],
    exe: Path,
    cpp: list[str],
    ver: dict[str, str],
) -> dict[Key, tuple[int, str]]:
    """The rows of the jobs, rendered with the dump program `exe` and the C++ harness `cpp`."""
    outs = accuracy.outputs(
        jobs, {"rust": [str(exe), "xsf"], "cpp": cpp, "std": [str(exe), "std"]}
    )
    return rows(accuracy.render(accuracy.results(jobs, outs, refs)[0], ver))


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
    untouched = {k for k, (_, line) in old.items() if k in new and new[k][1] == line}
    tasks = [
        (s.name, di)
        for s in fuzz_diff.select(ap, opts.only)
        if s.func in names
        for di in range(len(s.domains))
        if key(s, di) in untouched
    ]
    fuzz_diff.CACHE.mkdir(parents=True, exist_ok=True)
    exes = [fuzz_diff.program(rev) for rev in (opts.base, opts.head)]
    todo: list[accuracy.Job] = []
    failed: list[str] = []
    # (a domain per task, which samples and evaluates its inputs; the inputs of all would take
    # gigabytes)
    with multiprocessing.Pool(opts.jobs) as pool:
        results = pool.starmap(
            functools.partial(changed, exes=exes), tasks, chunksize=1
        )
        for (name, di), res in zip(tasks, results, strict=True):
            if isinstance(res, str):
                failed.append(f"{name}: {res}")
            elif res:
                todo.append(accuracy.make_job(specs.BY_NAME[name], di))
    accuracy.log(f"{len(todo)} rows left unchanged have changed results")

    checked: list[accuracy.Job] = []
    refs: list[list[accuracy.Ref | str]] = []
    stale: list[tuple[int, str]] = []
    if todo:
        compiler = accuracy.cpp_compiler()
        # (the C++ build overlaps the references)
        with ThreadPoolExecutor(1) as thread:
            cpp = thread.submit(accuracy.build_cpp, compiler)
            deadline = time.monotonic() + opts.budget
            for job in todo:
                try:
                    [r] = accuracy.compute_refs([job], True, opts.jobs, deadline)
                except TimeoutError:
                    continue
                checked.append(job)
                refs.append(r)
            ver = accuracy.versions(compiler)
            pair = [rendered(checked, refs, exe, cpp.result(), ver) for exe in exes]
        stale = [
            (new[k][0], job.spec.name)
            for job in checked
            if pair[0][k := key(job.spec, job.di)][1] != pair[1][k][1]
        ]

    for no, name in sorted(stale):
        print(
            f"{PAGE}:{no}: stale row, regenerate it with `just accuracy --only {name}`"
        )
    for job in todo:
        if job not in checked:
            desc = job.spec.domains[job.di].desc(job.spec.args)
            print(f"unchecked: {job.spec.name} [{desc}], its references took too long")
    for failure in failed:
        print(f"unchecked: {failure}")
    sys.exit(1 if stale else 2 if failed or len(checked) < len(todo) else 0)


if __name__ == "__main__":
    main()
