"""Flag the tests that fail when libm rounds differently, but pass on the base.

Usage (from the repository root, on Linux with glibc):

    uv run --project tools tools/lints/libm_wobble.py [BASE]

Runs the tests (`cargo test --release --all-features --tests`, but not the property tests) of the
working tree, with `tools/lints/libm_wobble.c` preloaded into the test executables, once with each
of `MODES` as `LIBM_WOBBLE`: every inexact result of libm an ulp up, every one an ulp down, or each
one down, up or unchanged by a seeded hash of the call. Another libm (macOS, Windows, musl) may
round so, and a result that this changes by much depends on the platform. The tolerance helpers of
`xsref` then accept relative errors up to `sqrt(EPSILON)` (`xsref::wobble_rtol`), so that a check
fails only if it loses half of the digits; exact comparisons stay exact.

The tests that fail are run again under the same modes at the merge base of `HEAD` and `BASE`
(default: `origin/master`), with `testing/` of `HEAD` for the same tolerances, in a worktree with
its own target directory. A test that fails under a mode at the working tree, but not at the base
(or that the base lacks), is listed with its panic message, and the exit status is 1. On GitHub
Actions, they are warning annotations instead (exit status 0), as an exact comparison
(`assert_eq!`) can also fail by an ulp, and the results are in the job summary. The same holds if
the tests of the base do not compile with `testing/` of `HEAD`.

With a directory as `LIBM_WOBBLE_CACHE`, all tests are run at the base, and those that fail twice
are kept there for the next run with the same base. Some always fail, so this saves a build of the
base.
"""

import contextlib
import functools
import hashlib
import json
import os
import re
import subprocess
import sys
from collections.abc import Callable, Iterable
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from fails_on_base import FAILED, summarize, target_dir
from git_helpers import git, worktree

MODES = ("up", "down", "1")
# (followed by the target)
TEST = ["cargo", "test", "--release", "--all-features", "--tests", "--target"]
TITLE = "Tests with libm an ulp off"
# the environment variables that change the compiled tests
CODEGEN = re.compile(r"^CARGO_PROFILE_|RUSTFLAGS$|^RUSTC")
PANIC = re.compile(
    r"^thread '([^']+)'(?: \(\d+\))? panicked at ([^:\n]+):(\d+):\d+:\n(.*)$",
    re.MULTILINE,
)
# a line of Cargo for each test executable, and one of libtest for each that completes
RUNNING = re.compile(r"^ +Running ", re.MULTILINE)
RESULT = re.compile(r"^test result: ", re.MULTILINE)

type Panic = tuple[str, str, str]


def build_shim(shim: str) -> None:
    source = Path(__file__).with_suffix(".c")
    cc = ["cc", "-O2", "-shared", "-fPIC", "-o", shim, source, "-lm"]
    subprocess.run(cc, check=True)


def runner(shim: str, mode: str) -> list[str]:
    return ["env", f"LD_PRELOAD={shim}", f"LIBM_WOBBLE={mode}"]


@functools.cache
def host() -> str:
    """The target triple of the host"""
    rustc = subprocess.check_output(["rustc", "-vV"], text=True)
    return re.findall(r"^host: (\S+)$", rustc, re.MULTILINE)[0]


def failures(proc: subprocess.CompletedProcess[str]) -> set[str] | None:
    """The tests that fail in `proc`, or `None` if it fails otherwise"""
    failed = set(FAILED.findall(proc.stdout))
    results = len(RESULT.findall(proc.stdout))
    complete = results and results == len(RUNNING.findall(proc.stderr))
    return failed if complete and (failed or not proc.returncode) else None


def run_tests(
    work: str, target: str, shim: str, mode: str, names: list[str]
) -> tuple[set[str], dict[str, Panic]]:
    """The tests that fail under `mode` (all but the property tests, or only `names`), and panics"""
    env = {**os.environ, "CARGO_TARGET_DIR": target, "CARGO_TERM_COLOR": "never"}
    # (only in the test executables, as rustc folds calls of libm with the host's libm, and for
    # the host, as `--config` then beats any other runner, and the tests are built for it)
    config = f"target.{host()}.runner = {json.dumps(runner(shim, mode))}"
    filters = ["--exact", *names] if names else ["--skip", "properties::"]
    cmd = [*TEST, host(), "--no-fail-fast", "--config", config, "--", *filters]
    proc = subprocess.run(
        cmd, check=False, cwd=work, env=env, capture_output=True, text=True
    )
    log = proc.stdout + proc.stderr
    if (failed := failures(proc)) is None:
        sys.exit(f"`{' '.join(cmd)}` failed under LIBM_WOBBLE={mode}:\n{log}")
    return failed, panics(log)


def each_mode[T](run: Callable[[str], T], modes: Iterable[str]) -> dict[str, T]:
    """`run` of each mode, all at once (the first Cargo builds the tests, and the others wait)"""
    modes = list(modes)
    with ThreadPoolExecutor(len(modes)) as pool:
        return dict(zip(modes, pool.map(run, modes), strict=True))


def panics(log: str) -> dict[str, Panic]:
    """The path, line and first line of the message of the panic of each test in `log`"""
    return {
        name: (path, line, message) for name, path, line, message in PANIC.findall(log)
    }


def base_key(merge_base: str, head: str) -> str:
    """A hash of all that the results of the tests at the base depend on"""
    config = Path(os.environ.get("CARGO_HOME", Path.home() / ".cargo"), "config.toml")
    cpu = re.search(r"^flags.*$", Path("/proc/cpuinfo").read_text(), re.MULTILINE)
    parts = [
        git("rev-parse", f"{merge_base}^{{tree}}", f"{head}:testing").decode(),
        *(
            f.read_bytes()
            for f in sorted(Path(__file__).parent.iterdir())
            if f.is_file()
        ),
        subprocess.check_output(["rustc", "-vV"], text=True),
        os.confstr("CS_GNU_LIBC_VERSION"),
        cpu and cpu[0],  # (libm has variants for some of them)
        config.read_text() if config.exists() else None,
        *(f"{k}={v}" for k, v in sorted(os.environ.items()) if CODEGEN.search(k)),
    ]
    return hashlib.sha256(repr(parts).encode()).hexdigest()


def fail_on_base(
    merge_base: str, shim: str, failing: dict[str, set[str]]
) -> dict[str, set[str]] | None:
    """The `failing` tests of each mode that fail at the base too, with `testing/` of `HEAD`, or
    `None` if the tests do not compile there"""
    head = git("rev-parse", "HEAD").decode().strip()
    cache = None
    if directory := os.environ.get("LIBM_WOBBLE_CACHE"):
        cache = Path(directory, f"{base_key(merge_base, head)}.json")
        # (computed again if missing or damaged)
        with contextlib.suppress(OSError, ValueError):
            failed = {k: set(v) for k, v in json.loads(cache.read_text()).items()}
            print(f"The failing tests of the base are from {cache}.")
            return failed
    target = f"{target_dir()}/libm-wobble-base"
    with worktree(merge_base) as work:
        restore = ["git", "restore", f"--source={head}", "--", "testing"]
        subprocess.run(restore, cwd=work, check=True)
        env = {**os.environ, "CARGO_TARGET_DIR": target}
        build = [*TEST, host(), "--no-run", "--quiet"]
        if subprocess.run(build, check=False, cwd=work, env=env).returncode:
            return None

        def fail(tests: dict[str, set[str]]) -> dict[str, set[str]]:
            run = functools.partial(run_tests, work, target, shim)
            return each_mode(lambda mode: run(mode, sorted(tests[mode]))[0], tests)

        if not cache:
            return fail(failing)
        failed = fail({mode: set() for mode in MODES})
        # a test that fails by chance must not hide a failure of every later run
        failed |= fail({mode: tests for mode, tests in failed.items() if tests})
    cache.parent.mkdir(parents=True, exist_ok=True)
    part = cache.with_suffix(f".{os.getpid()}")
    part.write_text(json.dumps({mode: sorted(tests) for mode, tests in failed.items()}))
    part.replace(cache)
    return failed


def report(name: str, modes: list[str], panic: Panic | None) -> tuple[str, str]:
    """The line of the summary and the warning annotation for `name`, which fails under `modes`"""
    text = f"`{name}` fails under LIBM_WOBBLE={','.join(modes)}"
    if panic is None:
        return f"- {text}", f"::warning::{text}"
    path, line, message = panic
    text += f": {message}"
    return f"- {path}:{line}: {text}", f"::warning file={path},line={line}::{text}"


def main(argv: list[str]) -> int:
    base = argv[1] if len(argv) > 1 else "origin/master"
    merge_base = git("merge-base", base, "HEAD").decode().strip()
    ci = bool(os.environ.get("GITHUB_ACTIONS"))
    target = target_dir()
    shim = f"{target}/libm_wobble.so"
    os.makedirs(target, exist_ok=True)
    build_shim(shim)

    head = each_mode(lambda mode: run_tests(".", target, shim, mode, []), MODES)
    failing = {mode: failed for mode, (failed, _) in head.items() if failed}
    on_base = fail_on_base(merge_base, shim, failing) if failing else {}
    if on_base is None:
        message = f"The tests of `{base}` do not compile with `testing/` of `HEAD`."
        summarize(message + "\n", TITLE)
        print(f"::warning::{message}" if ci else f"warning: {message}")
        return 0 if ci else 1

    new: dict[str, list[str]] = {}
    for mode, failed in failing.items():
        for name in sorted(failed - on_base[mode]):
            new.setdefault(name, []).append(mode)
    summary = f"{len(new)} tests fail with libm an ulp off, but pass on `{base}`.\n"
    for name, modes in new.items():
        line, annotation = report(name, modes, head[modes[0]][1].get(name))
        summary += f"\n{line}"
        if ci:
            print(annotation)
    summarize(summary, TITLE)
    return 1 if new and not ci else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
