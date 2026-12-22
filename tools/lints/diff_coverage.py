"""List the lines that a branch adds or changes in `src/`, which have zero hits in a test run.

Usage (from the repository root, with the `llvm-tools-preview` component):

    uv run --project tools tools/lints/diff_coverage.py [BASE]

Runs the tests (without the property tests and doctests) with `-C instrument-coverage` in a
temporary target directory, and reports the lines with zero hits in the diff of the working tree
against its merge base with `BASE` (default: `origin/master`), where renamed files only count their
changed lines. This measures line coverage only. It skips lines without coverage records and
lone closing braces. It does not check branch coverage, so an untested fallthrough can go
undetected.

The tests are skipped if there are no added lines in `src/`. Lines with zero hits give exit
status 1 locally. On GitHub Actions, the script annotates them with warnings, includes their code
in the job summary and sets the `found` output instead of failing. The workflow fails on findings
unless the PR has the `allow:uncovered` label.
"""

import asyncio
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

from git_helpers import DIFF, git_text, hunks

TEST = ["cargo", "test", "--all-features", "--tests"]
# the property tests have their own job
TEST_ARGS = ["--", "--skip", "properties"]
# per test executable; more of them balance better, but each one writes a few MB of profile
BATCHES = 128
# the sources of the dependencies and of the standard library
IGNORE = r"/\.cargo/(registry|git)/|^/rustc/"
ZERO_HITS = "zero hits in this run of the tests (without property tests and doctests)"
# https://github.com/actions/toolkit/blob/main/packages/core/src/command.ts
PROPERTY_ESCAPES = {"%": "%25", "\r": "%0D", "\n": "%0A", ":": "%3A", ",": "%2C"}


def src_diff(base: str) -> str:
    """The `git diff -U0` of `src/` in the working tree against `base`, with renames"""
    diff = git_text(*DIFF, "--find-renames", base, "--", "src")
    return diff.replace("\r\n", "\n")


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
    for hunk in hunks(diff):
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
            # LLVM can count the fallthrough of an early return on the closing brace.
            if records.get(no, 1) == 0 and lines[no].strip() != "}":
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


def stdout(*cmd: str, env: dict[str, str] | None = None) -> str:
    return subprocess.run(
        cmd, check=True, stdout=subprocess.PIPE, text=True, env=env
    ).stdout


def llvm_tools() -> Path:
    """The directory of the `llvm-tools-preview` component of the Rust toolchain"""
    host = stdout("rustc", "-vV").split("host: ")[1].split()[0]
    sysroot = stdout("rustc", "--print", "sysroot").strip()
    tools = Path(sysroot, "lib", "rustlib", host, "bin")
    if not (tools / "llvm-cov").is_file():
        sys.exit(f"no llvm-cov in {tools}: rustup component add llvm-tools-preview")
    return tools


async def run_batch(
    exe: str, names: list[str], env: dict[str, str], cpus: asyncio.Semaphore
) -> bool:
    """Run the named tests of the executable in one process, and return whether all of them passed"""
    async with cpus:
        process = await asyncio.create_subprocess_exec(
            exe,
            "--test-threads=1",
            "--exact",
            *names,
            env=env,
            stdout=asyncio.subprocess.PIPE,
            stderr=asyncio.subprocess.STDOUT,
        )
        output, _ = await process.communicate()
    log = output.decode()
    # Keep test logs separate from the annotations on stdout.
    sys.stderr.write(log)
    ran = re.search(r"result: ok\. (\d+) passed; 0 failed; (\d+) ignored", log)
    ok = process.returncode == 0 and ran is not None
    return ok and sum(map(int, ran.groups())) == len(names)


async def run_tests(executables: list[str], env: dict[str, str]) -> None:
    """Run the tests of the executables in one process per CPU, because threads that share the
    coverage counters slow each other down"""
    env = env | {"CARGO_MANIFEST_DIR": os.getcwd()}
    batches: list[tuple[str, list[str]]] = []
    for exe in executables:
        listed = stdout(exe, "--list", "--format=terse", *TEST_ARGS[1:], env=env)
        names = [line.removesuffix(": test") for line in listed.splitlines()]
        # Small batches of names from all over, as slow tests tend to be neighbors.
        count = min(len(names), BATCHES)
        batches += [(exe, names[i::count]) for i in range(count)]

    cpus = asyncio.Semaphore(len(os.sched_getaffinity(0)))
    async with asyncio.TaskGroup() as group:
        runs = [group.create_task(run_batch(*batch, env, cpus)) for batch in batches]
    if not all(run.result() for run in runs):
        sys.exit("tests failed, or not every listed test ran")


def coverage_lcov(tmp: Path) -> str:
    """The lcov report of the tests, built and run with coverage in `tmp`"""
    tools = llvm_tools()
    rustflags = os.environ.get("RUSTFLAGS", "")
    env = os.environ | {
        "RUSTFLAGS": f"{rustflags} -C instrument-coverage".lstrip(),
        "CARGO_TARGET_DIR": str(tmp / "target"),
        "LLVM_PROFILE_FILE": str(tmp / "%p-%m.profraw"),
    }
    build = stdout(*TEST, "--no-run", "--message-format=json", env=env)
    objects = [
        msg["executable"]
        for msg in map(json.loads, build.splitlines())
        if msg["reason"] == "compiler-artifact"
        and msg["profile"]["test"]
        and msg["executable"]
    ]
    asyncio.run(run_tests(objects, env))

    profdata = str(tmp / "tests.profdata")
    profraws = map(str, tmp.glob("*.profraw"))
    stdout(str(tools / "llvm-profdata"), "merge", "-sparse", "-o", profdata, *profraws)
    return stdout(
        str(tools / "llvm-cov"),
        "export",
        "-format=lcov",
        f"-instr-profile={profdata}",
        f"-ignore-filename-regex={IGNORE}",
        objects[0],
        *(arg for obj in objects[1:] for arg in ("-object", obj)),
    )


def main(argv: list[str]) -> int:
    base = argv[1] if len(argv) > 1 else "origin/master"
    root = Path(git_text("rev-parse", "--show-toplevel").strip())
    os.chdir(root)
    merge_base = git_text("merge-base", base, "HEAD").strip()
    # the working tree, which is what the tests run
    added = added_lines(src_diff(merge_base))
    if not any(added.values()):
        print("no added lines in src/")
        return 0

    on_github = bool(os.environ.get("GITHUB_ACTIONS"))
    message = ZERO_HITS.capitalize()
    with tempfile.TemporaryDirectory() as tmp:
        hits = src_hits(coverage_lcov(Path(tmp)), root, on_github)

    found = uncovered(added, hits)
    for path, runs in found.items():
        for run in runs:
            if on_github:
                lines = f"line={run[0]},endLine={run[-1]}"
                print(f"::warning file={escape(path)},{lines}::{message}")
            else:
                print(f"{path}:{run[0]}-{run[-1]}: {ZERO_HITS}")
    if on_github and (summary := os.environ.get("GITHUB_STEP_SUMMARY")):
        with Path(summary).open("a", encoding="utf-8") as fh:
            fh.write("\n".join(report(found, added)) + "\n")
    if output := os.environ.get("GITHUB_OUTPUT"):
        with Path(output).open("a", encoding="utf-8") as fh:
            fh.write(f"found={str(bool(found)).lower()}\n")
        return 0
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
