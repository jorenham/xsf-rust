from libm_wobble import panics

LOG = """\
thread 'xsf::a::test_tight' (1234) panicked at tests/xsf/a.rs:12:9:
[1]: actual: -191.25, desired: -1.3e-20, error: 1.435e22, tol: 1.490e-8
note: run with `RUST_BACKTRACE=1` environment variable to display a backtrace
thread 'xsf::b::test_exact' panicked at tests/xsf/b.rs:7:5:
assertion `left == right` failed
  left: 1.0
 right: 1.0000000000000002
"""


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
