"""List the lines that a branch adds or changes in `src/`, which have zero hits in a test run.

Usage (from the repository root, with `cargo-llvm-cov` and the `llvm-tools-preview` component):

    python3 tools/diff_coverage.py [BASE]

Runs the tests (without the property tests and doctests) with `cargo llvm-cov`, and reports the
lines with zero hits in the diff of the working tree against its merge base with `BASE` (default:
`origin/master`), where renamed files only count their changed lines. Only lines with coverage
records count, so comments, braces and blank lines never do. The tests are skipped if `src/` is
unchanged. The exit status is 1 if there are lines with zero hits. On GitHub Actions, each run of
them is a warning annotation, the code is in the job summary, and the exit status is 0.
"""

import os
import subprocess
import sys
import tempfile
from pathlib import Path

import check_loosened_tests as loose

TEST = ["cargo", "llvm-cov", "--all-features", "--lcov", "--output-path"]
# the property tests have their own job
TEST_ARGS = ["--", "--skip", "properties"]
ZERO_HITS = "zero hits in this run of the tests (without property tests and doctests)"
# https://github.com/actions/toolkit/blob/main/packages/core/src/command.ts
PROPERTY_ESCAPES = {"%": "%25", "\r": "%0D", "\n": "%0A", ":": "%3A", ",": "%2C"}


def git(*args: str) -> str:
    cmd = ["git", "-c", "core.quotePath=false", *args]
    return subprocess.run(cmd, check=True, capture_output=True, text=True).stdout


def src_diff(base: str) -> str:
    """The `git diff -U0` of `src/` in the working tree against `base`, with renames"""
    return git("diff", "--find-renames", "--no-ext-diff", "-U0", base, "--", "src")


def escape(value: str) -> str:
    """`value` escaped as a property of a workflow command"""
    return "".join(PROPERTY_ESCAPES.get(char, char) for char in value)


def warn(message: str, on_github: bool) -> None:
    if on_github:
        print(f"::warning::{message}")
    else:
        print(f"warning: {message}", file=sys.stderr)


def added_lines(diff: str) -> dict[str, dict[int, str]]:
    """The added lines of the `.rs` files of a `git diff -U0`, by path and line number"""
    out: dict[str, dict[int, str]] = {}
    for hunk in loose.hunks(diff):
        if hunk.path.endswith(".rs") and hunk.added:
            out.setdefault(hunk.path, {}).update((ln.no, ln.text) for ln in hunk.added)
    return out


def line_hits(lcov: str, root: Path) -> dict[str, dict[int, int]]:
    """The execution counts of the lines of an lcov report, by path relative to `root`"""
    out: dict[str, dict[int, int]] = {}
    hits: dict[int, int] = {}
    for text in lcov.split("\n"):
        if text.startswith("SF:"):
            path = Path(text[3:])
            key = path.relative_to(root).as_posix() if path.is_relative_to(root) else ""
            hits = out.setdefault(key, {})
        elif text.startswith("DA:"):
            no, count = map(int, text[3:].split(",")[:2])
            hits[no] = max(hits.get(no, 0), count)
    return out


def src_hits(lcov: str, root: Path, on_github: bool) -> dict[str, dict[int, int]]:
    """`line_hits`, with a warning if no file is in `src/`"""
    hits = line_hits(lcov, root)
    if not any(path.startswith("src/") for path in hits):
        warn("the lcov report has no files in src/", on_github)
    return hits


def uncovered(
    added: dict[str, dict[int, str]], hits: dict[str, dict[int, int]]
) -> dict[str, list[list[int]]]:
    """The runs of uncovered added lines by path, where added lines without records (comments,
    braces) do not break a run"""
    out: dict[str, list[list[int]]] = {}
    for path, lines in sorted(added.items()):
        records = hits.get(path, {})
        runs: list[list[int]] = []
        for no in sorted(lines):
            if records.get(no, 1) == 0:
                if runs and all(
                    n in lines and n not in records for n in range(runs[-1][-1] + 1, no)
                ):
                    runs[-1].append(no)
                else:
                    runs.append([no])
        if runs:
            out[path] = runs
    return out


def report(
    found: dict[str, list[list[int]]], added: dict[str, dict[int, str]]
) -> list[str]:
    """The uncovered lines as Markdown, with their code"""
    count = sum(len(run) for runs in found.values() for run in runs)
    md = [f"## Diff coverage\n\n{count} added lines in `src/` have {ZERO_HITS}.\n"]
    for path, runs in found.items():
        md += [f"### `{path}`\n", "```rust"]
        for i, run in enumerate(runs):
            if i:
                md.append("...")
            # with the comments in the run
            lines = range(run[0], run[-1] + 1)
            md += [f"{no:>5} | {added[path][no]}" for no in lines]
        md += ["```\n"]
    return md


def main(argv: list[str]) -> int:
    base = argv[1] if len(argv) > 1 else "origin/master"
    root = Path(git("rev-parse", "--show-toplevel").strip())
    os.chdir(root)
    merge_base = git("merge-base", base, "HEAD").strip()
    # the working tree, which is what the tests run
    added = added_lines(src_diff(merge_base))
    if not any(added.values()):
        print("no added lines in src/")
        return 0

    on_github = bool(os.environ.get("GITHUB_ACTIONS"))
    message = ZERO_HITS.capitalize()
    with tempfile.TemporaryDirectory() as tmp:
        lcov = Path(tmp) / "lcov.info"
        subprocess.run([*TEST, str(lcov), *TEST_ARGS], check=True)
        hits = src_hits(lcov.read_text(encoding="utf-8"), root, on_github)

    found = uncovered(added, hits)
    for path, runs in found.items():
        for run in runs:
            if on_github:
                lines = f"line={run[0]},endLine={run[-1]}"
                print(f"::warning file={escape(path)},{lines}::{message}")
            else:
                print(f"{path}:{run[0]}-{run[-1]}: {ZERO_HITS}")
    if not on_github:
        return 1 if found else 0
    if summary := os.environ.get("GITHUB_STEP_SUMMARY"):
        with Path(summary).open("a", encoding="utf-8") as fh:
            fh.write("\n".join(report(found, added)) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
