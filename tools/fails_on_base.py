"""Run the tests of a PR against the library code of its base.

Usage (from the repository root):

    python3 tools/fails_on_base.py [BASE [HEAD]]

A regression test of a fix fails on the base. If `HEAD` (default: `HEAD`) changes both `tests/` and
code in `src/`, this runs the tests of `HEAD` with `src/` of its merge base with `BASE` (default:
`origin/master`). As the tests of the base pass there, the tests that fail are new or changed ones,
or depend on other changes of the PR outside `src/` (e.g. `testing/` or `Cargo.lock`). It lists
them, or reports that the tests do not compile against the base (a new API).

If every test passes on the base, the exit status is 1. On GitHub Actions, that is a warning
annotation instead (exit status 0), and the results are in the job summary.
"""

import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import check_loosened_tests as loose

FAILED = re.compile(r"^test (\S+) \.\.\. FAILED$", re.MULTILINE)


def src_changed(merge_base: str, head: str) -> bool:
    """Whether a line of `src/` changes, other than a blank line or one that starts with `//`"""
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
    # (not in the target or build directory of the checkout, whose tests cargo could then run with
    # `src/` of the base)
    target = f"{target_dir()}/fails-on-base"
    env = {**os.environ, "CARGO_TARGET_DIR": target, "CARGO_BUILD_BUILD_DIR": target}
    proc = subprocess.run(
        cmd, check=False, cwd=work, env=env, capture_output=True, text=True
    )
    print(proc.stderr)
    return proc


def run_on_base(merge_base: str, head: str) -> subprocess.CompletedProcess[str] | None:
    """The run of the tests of `head` with `src/` of the base, or `None` if they do not compile"""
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
                return None
            return cargo(work)
        finally:
            loose.git("worktree", "remove", "--force", work)


def summarize(summary: str, title: str = "Tests on the base") -> None:
    print(summary)
    if output := os.environ.get("GITHUB_STEP_SUMMARY"):
        with Path(output).open("a", encoding="utf-8") as fh:
            fh.write(f"## {title}\n\n{summary}")


def main(argv: list[str]) -> int:
    base = argv[1] if len(argv) > 1 else "origin/master"
    head = argv[2] if len(argv) > 2 else "HEAD"
    merge_base = loose.git("merge-base", base, head).decode().strip()
    tests = loose.git("diff", "--name-only", merge_base, head, "--", "tests/")
    if not (tests and src_changed(merge_base, head)):
        summarize("No changed tests, or no changed code in `src/`: nothing to run.\n")
        return 0
    run = run_on_base(merge_base, head)
    if run is None:
        summarize(f"The tests do not compile against `{base}`.\n")
        return 0
    if failed := FAILED.findall(run.stdout):
        summarize(f"Fail on `{base}`:\n\n" + "".join(f"- `{t}`\n" for t in failed))
        return 0
    if run.returncode:
        print(run.stdout)
        summarize(f"The tests did not complete on `{base}` (see the log).\n")
        return 0
    message = f"src/ changes, but all tests pass on {base}"
    summarize(message + "\n")
    if os.environ.get("GITHUB_ACTIONS"):
        print(f"::warning::{message}")
        return 0
    print(f"warning: {message}")
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
