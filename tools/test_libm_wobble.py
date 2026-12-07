from subprocess import CompletedProcess

from libm_wobble import failures, panics, report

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
