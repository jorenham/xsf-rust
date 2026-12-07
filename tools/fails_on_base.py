"""Run the new and changed tests of a PR against the library code of its base.

Usage (from the repository root):

    python3 tools/fails_on_base.py [BASE [HEAD]]

A regression test of a fix fails on the base. This builds the tests of `HEAD` (default: `HEAD`)
with `src/` of its merge base with `BASE` (default: `origin/master`), and runs the tests in
`tests/` whose lines `HEAD` adds, changes or removes: a `#[test]` function, an `xsref::tests!`
entry, or a call of a test macro like `property!`, and the tests that read a changed xsref table.
It reports for each whether it fails or passes on the base, or whether the tests do not compile
against it (a new API). A test that the harness does not list by its full path, or that does not
run, is inconclusive, and so are all if the tests cannot be listed.

Without changed tests, or without changed code in `src/`, nothing is built. If `src/` changes but
every test passes on the base, the exit status is 1. On GitHub Actions, that is a warning annotation
instead (exit status 0), and the results are a table in the job summary.
"""

import os
import re
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

import check_loosened_tests as loose

XSREF_TABLE = re.compile(r"tests/data/xsref/(?P<func>[^/]+)/(?P<sig>[^/]+)\.bin")
# the test of a call of a test macro, possibly over several lines, e.g. `name` in
# `property!(check, name(args) ...)` or `continuous!(name(args) ...)`
TEST_MACRO = re.compile(r"\w+!\(\s*(?:[\w:]+,\s*)?(\w+)\(")
MOD = re.compile(r"\s*(?:pub(?:\([^)]*\))?\s+)?mod\s+(\w+)\s*\{$")
RESULT = re.compile(r"^test (\S+) \.\.\. (ok|FAILED|ignored)", re.MULTILINE)
PASSES = "passes on base"
VERDICT = {"ok": PASSES, "FAILED": "fails on base", "ignored": "ignored"}
NO_BUILD = "does not compile"
INCONCLUSIVE = "inconclusive"


@dataclass(frozen=True)
class Test:
    path: str
    line: int
    name: str  # its full path, e.g. `xsf::gamma::test_gamma`


def module(path: str) -> list[str]:
    """The module path of a file of `tests/`, e.g. `[xsf, gamma]` for `tests/xsf/gamma.rs`"""
    parts = Path(path).with_suffix("").parts[1:]
    return list(parts[:-1] if parts[-1] in {"main", "mod"} else parts)


def end(lines: list[str], start: int, closing: str) -> int:
    """The index of the first line from `start` on that is `closing` at the indent of `start`,
    possibly followed by a comment"""
    indent = lines[start][: len(lines[start]) - len(lines[start].lstrip())]
    return next(
        (
            i
            for i in range(start, len(lines))
            if lines[i].split("//", 1)[0].rstrip() == indent + closing
        ),
        start,
    )


def spans(path: str, text: str) -> list[tuple[int, int, Test]]:
    """The first and last line of each test of a file"""
    lines = text.split("\n")
    mods = [
        (i, end(lines, i, "}"), m[1])
        for i, ln in enumerate(lines)
        if (m := MOD.match(ln))
    ]
    prefix = module(path)
    out: list[tuple[int, int, Test]] = []
    in_entries = False

    def add(first: int, last: int, name: str) -> None:
        scope = [m for start, stop, m in mods if start < first <= stop]
        name = "::".join([*prefix, *scope, name])
        out.append((first + 1, last + 1, Test(path, first + 1, name)))

    for i, line in enumerate(lines):
        if line.startswith("xsref::tests! {"):
            in_entries = True
        elif line == "}":
            in_entries = False
        elif in_entries and (m := loose.TEST_ENTRY.match(line)):
            last = next(
                j for j in range(i, len(lines)) if lines[j].rstrip().endswith(";")
            )
            add(i, last, m[1])
        elif line.strip() == "#[test]":
            # the function follows, possibly after other attributes and comments (but not in a
            # `macro_rules!` body, where it is `fn $name`)
            indent = line[: len(line) - len(line.lstrip())]
            for j in range(i + 1, len(lines)):
                if m := loose.FN.match(lines[j]):
                    last = j if lines[j].endswith("}") else end(lines, j, "}")
                    add(i, last, m[1])
                    break
                if not lines[j].startswith(
                    (indent + " ", indent + "#[", indent + "//", indent + ")]")
                ):
                    break
        elif re.match(r"\w+!\(", line):
            last = i if line.endswith(");") else end(lines, i, ");")
            if m := TEST_MACRO.match("\n".join(lines[i : last + 1])):
                add(i, last, m[1])
    return out


def within(first: int, last: int, line_nos: list[int]) -> bool:
    return any(first <= no <= last for no in line_nos)


def changed_tests(merge_base: str, head: str) -> list[Test]:
    """The tests of `tests/` with added, changed or removed lines, or that read a changed xsref
    table"""
    diff = loose.git(
        "diff", "--text", "--no-renames", "-U0", merge_base, head, "--", "tests/*.rs"
    )
    added: dict[str, list[int]] = {}
    removed: dict[str, list[int]] = {}
    for h in loose.hunks(diff.decode(errors="replace")):
        added.setdefault(h.path, []).extend(ln.no for ln in h.added)
        removed.setdefault(h.path, []).extend(ln.no for ln in h.removed)

    tables = loose.git(
        "diff",
        "--name-only",
        "--no-renames",
        "--diff-filter=AM",
        merge_base,
        head,
        "--",
        "tests/data/xsref/*.bin",
    )
    # the arguments of `xsref::test` and of an `xsref::tests!` entry that read a table
    keys = [
        f'"{m["func"]}", "{m["sig"]}"'
        for t in tables.decode().split()
        if (m := XSREF_TABLE.fullmatch(t))
    ]
    if keys:
        paths = loose.git("ls-tree", "-r", "--name-only", head, "--", "tests/")
        for path in filter(lambda p: p.endswith(".rs"), paths.decode().split()):
            lines = loose.blob(head, path).split("\n")
            found = [
                i for i, text in enumerate(lines, 1) if any(k in text for k in keys)
            ]
            added.setdefault(path, []).extend(found)

    tests: list[Test] = []
    for path in sorted(added):
        # the names of the tests of the base with removed lines
        gone_lines = removed.get(path, [])
        base = spans(path, loose.blob(merge_base, path)) if gone_lines else []
        gone = {t.name for first, last, t in base if within(first, last, gone_lines)}
        tests += [
            t
            for first, last, t in spans(path, loose.blob(head, path))
            if t.name in gone or within(first, last, added[path])
        ]
    return tests


def src_changed(merge_base: str, head: str) -> bool:
    """Whether a line of `src/` changes, other than a comment or a blank line"""
    diff = loose.git(
        "diff", "--text", "--no-renames", "-U0", merge_base, head, "--", "src/"
    )
    return any(
        (text := ln.text.strip()) and not text.startswith("//")
        for h in loose.hunks(diff.decode(errors="replace"))
        for ln in h.removed + h.added
    )


def target_dir() -> str:
    """The absolute target directory of Cargo, which is `target` of the checkout by default"""
    top = loose.git("rev-parse", "--show-toplevel").decode().strip()
    return os.path.abspath(os.environ.get("CARGO_TARGET_DIR", f"{top}/target"))


def cargo(work: str, *args: str) -> subprocess.CompletedProcess[str]:
    """Run `cargo test` of the test harness in a worktree, and print its stderr"""
    cmd = ["cargo", "test", "--all-features", "--test", "main", *args]
    env = {**os.environ, "CARGO_TARGET_DIR": target_dir()}
    proc = subprocess.run(
        cmd, check=False, cwd=work, env=env, capture_output=True, text=True
    )
    print(proc.stderr)
    return proc


def run_on_base(merge_base: str, head: str, tests: list[Test]) -> dict[Test, str]:
    """The verdict of each test with `src/` of the base"""
    with tempfile.TemporaryDirectory() as tmp:
        work = f"{tmp}/head"
        loose.git("worktree", "add", "--quiet", "--detach", work, head)
        try:
            subprocess.run(
                ["git", "restore", f"--source={merge_base}", "--worktree", "--", "src"],
                cwd=work,
                check=True,
            )
            if cargo(work, "--no-run").returncode:
                return dict.fromkeys(tests, NO_BUILD)
            listing = cargo(work, "--", "--list", "--format=terse")
            listed = {ln.removesuffix(": test") for ln in listing.stdout.split("\n")}
            names = [t.name for t in tests if t.name in listed]
            # without names, the harness would run every test
            if listing.returncode or not names:
                return dict.fromkeys(tests, INCONCLUSIVE)
            run = cargo(work, "--no-fail-fast", "--", "--exact", *names)
        finally:
            loose.git("worktree", "remove", "--force", work)
    print(run.stdout)
    results = {name: VERDICT[r] for name, r in RESULT.findall(run.stdout)}
    return {t: results.get(t.name, INCONCLUSIVE) for t in tests}


def report(base: str, verdicts: dict[Test, str]) -> str:
    rows = [f"| Test | On `{base}` |", "| --- | --- |"]
    rows += [f"| `{t.name}` ({t.path}:{t.line}) | {v} |" for t, v in verdicts.items()]
    return "\n".join(rows) + "\n"


def summarize(summary: str) -> None:
    print(summary)
    if output := os.environ.get("GITHUB_STEP_SUMMARY"):
        with Path(output).open("a", encoding="utf-8") as fh:
            fh.write(f"## Tests on the base\n\n{summary}")


def main(argv: list[str]) -> int:
    base = argv[1] if len(argv) > 1 else "origin/master"
    head = argv[2] if len(argv) > 2 else "HEAD"
    merge_base = loose.git("merge-base", base, head).decode().strip()
    tests = changed_tests(merge_base, head)
    if not tests or not src_changed(merge_base, head):
        summarize("No changed tests, or no changed code in `src/`: nothing to run.\n")
        return 0
    verdicts = run_on_base(merge_base, head, tests)
    summarize(report(base, verdicts))
    # a new API, or an inconclusive run, is neutral
    if any(v != PASSES for v in verdicts.values()):
        return 0
    t = tests[0]
    message = f"src/ changes, but all {len(tests)} new or changed tests pass on {base}"
    if os.environ.get("GITHUB_ACTIONS"):
        print(f"::warning file={t.path},line={t.line}::{message}")
        return 0
    print(f"warning: {message}")
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
