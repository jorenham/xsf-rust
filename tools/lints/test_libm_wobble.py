from pathlib import Path
from subprocess import CompletedProcess

import pytest

import libm_wobble
from libm_wobble import fail_on_base, failures, panics, report

LOG = """\
thread 'xsf::a::test_tight' (1234) panicked at tests/xsf/a.rs:12:9:
[1]: actual: -191.25, desired: -1.3e-20, error: 1.435e22, tol: 1.490e-8
note: run with `RUST_BACKTRACE=1` environment variable to display a backtrace
thread 'xsf::b::test_exact' panicked at tests/xsf/b.rs:7:5:
assertion `left == right` failed
  left: 1.0
 right: 1.0000000000000002
"""
RUNNING = "     Running unittests src/lib.rs (target/release/deps/xsf-1)\n"
OK = "test result: ok. 1 passed\n"
FAILED = "test t ... FAILED\ntest result: FAILED. 0 passed; 1 failed\n"


def test_panics() -> None:
    assert panics(LOG) == {
        "xsf::a::test_tight": (
            "tests/xsf/a.rs",
            "12",
            "[1]: actual: -191.25, desired: -1.3e-20, error: 1.435e22, tol: 1.490e-8",
        ),
        "xsf::b::test_exact": (
            "tests/xsf/b.rs",
            "7",
            "assertion `left == right` failed",
        ),
    }


def test_failures() -> None:
    # two test executables: both complete, one fails, or one aborts after the other failed
    assert failures(CompletedProcess([], 0, OK + OK, 2 * RUNNING)) == set()
    assert failures(CompletedProcess([], 101, OK + FAILED, 2 * RUNNING)) == {"t"}
    assert failures(CompletedProcess([], 101, FAILED, 2 * RUNNING)) is None
    assert failures(CompletedProcess([], 101, "", "error: could not compile")) is None
    # (e.g. another runner that runs no tests)
    assert failures(CompletedProcess([], 0, "", 2 * RUNNING)) is None


def test_report() -> None:
    assert report("t", ["up", "1"], ("a.rs", "12", "message")) == (
        "- a.rs:12: `t` fails under LIBM_WOBBLE=up,1: message",
        "::warning file=a.rs,line=12::`t` fails under LIBM_WOBBLE=up,1: message",
    )
    assert report("t", ["down"], None) == (
        "- `t` fails under LIBM_WOBBLE=down",
        "::warning::`t` fails under LIBM_WOBBLE=down",
    )


def test_fail_on_base_cache(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    runs: list[tuple[object, ...]] = []

    def run_tests(*args: object) -> tuple[set[str], dict[str, object]]:
        runs.append(args[-2:])
        # `b` fails only the first time
        return {"up": {"a", "b"} if args[-1] == [] else {"a"}}.get(
            str(args[-2]), set()
        ), {}

    monkeypatch.setattr(libm_wobble, "run_tests", run_tests)
    monkeypatch.setattr(libm_wobble, "TEST", ["true"])
    head = libm_wobble.git("rev-parse", "HEAD").decode().strip()

    monkeypatch.delenv("LIBM_WOBBLE_CACHE", raising=False)
    assert fail_on_base(head, "", {"up": {"a", "c"}}) == {"up": {"a"}}
    assert runs == [("up", ["a", "c"])]

    # all modes and tests, and those that fail once more
    monkeypatch.setenv("LIBM_WOBBLE_CACHE", str(tmp_path))
    runs.clear()
    failed = {"up": {"a"}, "down": set(), "1": set()}
    assert fail_on_base(head, "", {"up": {"a"}}) == failed
    assert sorted(runs[:3]) == [("1", []), ("down", []), ("up", [])]
    assert runs[3:] == [("up", ["a", "b"])]
    assert fail_on_base(head, "", {"down": {"c"}}) == failed
    assert len(runs) == 4

    # a damaged file, or other flags of the compiler
    (path,) = tmp_path.iterdir()
    path.write_text('{"up": ["a"')
    assert fail_on_base(head, "", {"up": {"a"}}) == failed
    assert len(runs) == 8
    monkeypatch.setenv("RUSTFLAGS", "-Ctarget-cpu=native")
    fail_on_base(head, "", {"up": {"a"}})
    assert len(runs) == 12
