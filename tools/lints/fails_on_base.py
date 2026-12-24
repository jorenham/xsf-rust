"""Run the tests of a PR against the library code of its base.

Usage (from the repository root):

    uv run --project tools tools/lints/fails_on_base.py [BASE [HEAD]]

A regression test of a fix fails on the base. If `HEAD` (default: `HEAD`) changes both `tests/` and
code in `src/`, this runs the tests of `HEAD` with `src/` of its merge base with `BASE` (default:
`origin/master`). As the tests of the base pass there, the tests that fail are new or changed ones,
or depend on other changes of the PR outside `src/` (e.g. `testing/` or `Cargo.lock`). It lists
them, or reports that the tests do not compile against the base (a new API).

If every test passes on the base, the exit status is 1. On GitHub Actions, that is a warning
annotation instead (exit status 0), and the results are in the job summary.
"""

import json
import os
import re
import subprocess
import sys
from pathlib import Path

from git_helpers import DIFF, git, hunks, worktree

FAILED = re.compile(r"^test (\S+) \.\.\. FAILED$", re.MULTILINE)


def src_changed(merge_base: str, head: str) -> bool:
    """Whether a line of `src/` changes, other than a blank line or one that starts with `//`"""
    diff = git(*DIFF, "--text", "--no-renames", merge_base, head, "--", "src/")
    return any(
        (text := ln.text.strip()) and not text.startswith("//")
        for h in hunks(diff.decode(errors="replace"))
        for ln in h.removed + h.added
    )


def target_dir() -> str:
    """The absolute target directory of Cargo, which is `target` of the checkout by default"""
    top = git("rev-parse", "--show-toplevel").decode().strip()
    return os.path.abspath(os.environ.get("CARGO_TARGET_DIR", f"{top}/target"))


def build_tests(work: str, target: list[str], env: dict[str, str]) -> str | None:
    """The executable of the tests of a target of the checkout `work`, with the checks of the dev
    profile, or `None` if it does not compile

    Only the library is optimized: some of its functions take seconds otherwise, but optimizing the
    tests takes longer than it saves.
    """
    env = env | {
        "CARGO_INCREMENTAL": "0",
        "CARGO_PROFILE_DEV_DEBUG": "0",
        "CARGO_PROFILE_DEV_OPT_LEVEL": "1",
    }
    cmd = ["cargo", "rustc", "--all-features", "--profile=test", *target]
    cmd += ["--message-format=json-render-diagnostics", "--", "-Copt-level=0"]
    proc = subprocess.run(
        cmd, check=False, cwd=work, env=env, stdout=subprocess.PIPE, text=True
    )
    executables = [
        json.loads(line).get("executable") for line in proc.stdout.splitlines()
    ]
    return None if proc.returncode else next(filter(None, executables))


def run_on_base(merge_base: str, head: str) -> subprocess.CompletedProcess[str] | None:
    """The run of the tests of `head` with `src/` of the base, or `None` if they do not compile"""
    # (not in the target or build directory of the checkout, whose tests cargo could then run with
    # `src/` of the base)
    target = f"{target_dir()}/fails-on-base"
    env = {**os.environ, "CARGO_TARGET_DIR": target, "CARGO_BUILD_BUILD_DIR": target}
    with worktree(head) as work:
        subprocess.run(
            ["git", "restore", f"--source={merge_base}", "--worktree", "--", "src"],
            cwd=work,
            check=True,
        )
        if not (exe := build_tests(work, ["--test=main"], env)):
            return None
        env["CARGO_MANIFEST_DIR"] = work
        return subprocess.run(
            [exe], check=False, cwd=work, env=env, stdout=subprocess.PIPE, text=True
        )


def summarize(summary: str, title: str = "Tests on the base") -> None:
    print(summary)
    if output := os.environ.get("GITHUB_STEP_SUMMARY"):
        with Path(output).open("a", encoding="utf-8") as fh:
            fh.write(f"## {title}\n\n{summary}")


def main(argv: list[str]) -> int:
    base = argv[1] if len(argv) > 1 else "origin/master"
    head = argv[2] if len(argv) > 2 else "HEAD"
    merge_base = git("merge-base", base, head).decode().strip()
    tests = git("diff", "--name-only", merge_base, head, "--", "tests/")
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
