"""Flag the tests that fail when libm rounds differently, but pass on the base.

Usage (from the repository root, on Linux with glibc):

    python3 tools/libm_wobble.py [BASE]

Runs the tests (`cargo test --release --all-features --tests`, but not the property tests) of the
working tree with `tools/libm_wobble.c` preloaded, once with each of `MODES` as `LIBM_WOBBLE`:
every inexact result of libm an ulp up, every one an ulp down, or each one down, up or unchanged by
a seeded hash of the call. Another libm (macOS, Windows, musl) may round so, and a result that this
changes by much depends on the platform. The tolerance helpers of `xsref` then accept relative
errors up to `sqrt(EPSILON)` (`xsref::wobble_rtol`), so that a check fails only if it loses half
of the digits; exact comparisons stay exact.

The tests that fail are run again under the same modes at the merge base of `HEAD` and `BASE`
(default: `origin/master`), in a worktree with its own target directory. A test that fails under a
mode at the working tree, but not at the base (or that the base lacks), is listed with its panic
message, and the exit status is 1. On GitHub Actions, they are warning annotations instead (exit
status 0), as an exact comparison (`assert_eq!`) can also fail by an ulp, and the results are in
the job summary.
"""

import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import check_loosened_tests as loose
from fails_on_base import FAILED, target_dir

MODES = ("up", "down", "1", "3")
TEST = ["cargo", "test", "--release", "--all-features", "--tests"]
PANIC = re.compile(
    r"^thread '([^']+)'(?: \(\d+\))? panicked at ([^:\n]+):(\d+):\d+:\n(.*)$",
    re.MULTILINE,
)


def run_tests(
    work: str, target: str, shim: str, mode: str, names: list[str]
) -> tuple[set[str], str]:
    """The tests that fail under `mode` (all but the property tests, or only `names`), and the log"""
    env = {**os.environ, "CARGO_TARGET_DIR": target}
    # (built first without the shim, as rustc folds calls of libm with the host's libm)
    subprocess.run([*TEST, "--no-run", "--quiet"], cwd=work, env=env, check=True)
    env |= {"LD_PRELOAD": shim, "LIBM_WOBBLE": mode}
    filters = ["--exact", *names] if names else ["--skip", "properties::"]
    cmd = [*TEST, "--no-fail-fast", "--", *filters]
    proc = subprocess.run(
        cmd, check=False, cwd=work, env=env, capture_output=True, text=True
    )
    log = proc.stdout + proc.stderr
    failed = set(FAILED.findall(proc.stdout))
    if proc.returncode and not failed:
        sys.exit(f"`{' '.join(cmd)}` failed under LIBM_WOBBLE={mode}:\n{log}")
    return failed, log


def panics(log: str) -> dict[str, tuple[str, str, str]]:
    """The path, line and first line of the message of the panic of each test in `log`"""
    return {
        name: (path, line, message) for name, path, line, message in PANIC.findall(log)
    }


def main(argv: list[str]) -> int:
    base = argv[1] if len(argv) > 1 else "origin/master"
    merge_base = loose.git("merge-base", base, "HEAD").decode().strip()
    target = target_dir()
    shim = f"{target}/libm_wobble.so"
    Path(target).mkdir(parents=True, exist_ok=True)
    cc = ["cc", "-O2", "-shared", "-fPIC", "-o", shim, "tools/libm_wobble.c", "-lm"]
    subprocess.run(cc, check=True)

    head = {mode: run_tests(".", target, shim, mode, []) for mode in MODES}
    new: dict[str, list[str]] = {}
    with tempfile.TemporaryDirectory() as work:
        loose.git("worktree", "add", "--quiet", "--detach", work, merge_base)
        try:
            for mode, (failed, _) in head.items():
                if failed:
                    names = sorted(failed)
                    run = run_tests(
                        work, f"{target}/libm-wobble-base", shim, mode, names
                    )
                    for name in sorted(failed - run[0]):
                        new.setdefault(name, []).append(mode)
        finally:
            loose.git("worktree", "remove", "--force", work)

    summary = f"{len(new)} tests fail with libm an ulp off, but pass on `{base}`.\n"
    for name, modes in new.items():
        path, line, message = panics(head[modes[0]][1]).get(name, ("", "", ""))
        text = f"`{name}` fails under LIBM_WOBBLE={','.join(modes)}: {message}"
        summary += f"\n- {path}:{line}: {text}"
        if os.environ.get("GITHUB_ACTIONS"):
            print(f"::warning file={path},line={line}::{text}")
    print(summary)
    if output := os.environ.get("GITHUB_STEP_SUMMARY"):
        with Path(output).open("a", encoding="utf-8") as fh:
            fh.write(f"## Tests with libm an ulp off\n\n{summary}\n")
    return 1 if new and not os.environ.get("GITHUB_ACTIONS") else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
