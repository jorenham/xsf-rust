"""Checks of accuracy references and verdicts, including panics, unknown functions, and slow
programs.

Usage (from tools/):

    uv run pytest accuracy/test_fuzz_diff.py
"""

import argparse
import cmath
import contextlib
import io
import json
import math
import tempfile
from dataclasses import replace
from decimal import Decimal
from multiprocessing.pool import ThreadPool
from pathlib import Path
from typing import Final
from unittest import mock

import domain_diff as dd
import flint
import fuzz_diff as fd
import mpmath as mp
import specs
from binary32 import F32_EPS, F32_MAX, F32_MIN, F32_TINY, nearest_f32
from fuzz_diff import Line, Value

import accuracy
from accuracy import Job, Ref, compute_refs, error, ref_task

# a dump program that echoes the argument of each line, writes them as it ends or panics on
# `panic` (as a buffer that is flushed as it unwinds), fails on `unknown`, dies by a signal on
# `abort`, sleeps for `slow`, and counts its runs in `<path>.runs`
FAKE = """\
#!/bin/sh
echo >> "$0.runs"
out=
while read -r f x; do
  case $f in
    unknown) echo "unknown function: $f $x" >&2; exit 101 ;;
    panic) printf %s "$out"; echo "panicked" >&2; exit 101 ;;
    abort) kill -KILL $$ ;;
    slow) sleep 0.2 ;;
  esac
  out="$out$x
"
done
printf %s "$out"
"""
PFQ_ARGS: Final = (0.5, 0.5, -1.0)


def pfq_dump(path: Path, result: str, *, other: str = "1") -> Path:
    path.write_text(
        FAKE.replace(
            '  out="$out$x',
            f"""\
  case $x in
    "0.5 0.5 -1.0") x={result} ;;
    *) x={other} ;;
  esac
  out="$out$x""",
        )
    )
    path.chmod(0o755)
    return path


def kind(line: Line, base: Value, head: Value) -> str:
    return fd.judge(base, head, fd.ref(line))[0]


def test_subnormal_error() -> None:
    step = math.ulp(0.0)
    assert error(step, ["4e-324", None]) == 0.0
    assert error(0.0, ["4e-324", None]) == 1.0
    assert error(-step, ["4e-324", None]) == 2.0
    assert error(10 * step, ["4e-324", None]) == 9.0
    assert error(2 * step, ["4e-324", None]) == math.ulp(1.0)
    assert error(4 * step, ["1e-323", None]) == 1.0
    assert error(0.0, ["2e-324", None]) == 0.0
    assert error(step, ["2e-324", None]) == 1.0
    assert error(complex(step, -step), [["4e-324", "-4e-324"], None]) == 0.0


def test_bdtrc_subnormal_tie() -> None:
    # 5**5 / 2 = 1562.5 steps, which rounds to 1562 in binary64.
    ref = ref_task(("bdtrc", (4.0, 5.0, 5 * 2.0**-215)))
    assert isinstance(ref, list)
    step = math.ulp(0.0)
    assert error(1562 * step, ref) == error(1563 * step, ref) == 0.0
    assert error(0.0, ref) == 1.0


def test_componentwise_error() -> None:
    ref: Ref = [["1", "1e-20"], None]
    assert error(complex(1, 0), ref) < 1e-19
    assert error(complex(1, 0), ref, componentwise=True) == 1.0

    # the real part, J_v(x), is about 1e-170 of the imaginary part
    line: Line = ("hankel_1#parts", (48.2, 0.0117))
    r = fd.ref(line)
    assert isinstance(r, list) and isinstance(r[0], list)
    re, im = map(float, r[0])
    assert 0 < re < abs(im) * 1e-160
    y = complex(re, im)
    assert fd.judge(y, complex(2 * re, im), r)[0] == "both right"
    assert fd.judge(y, complex(2 * re, im), r, componentwise=True)[0] == "regressed"
    spec = specs.BY_NAME[line[0]]
    assert dd.error(y, r, spec) < 1e-15
    assert dd.error(complex(2 * re, im), r, spec) > 0.5


def test_zero_subnormal_rounding() -> None:
    step = math.ulp(0.0)
    # The true result is below -2^-1075, but the cached decimal rounds to -0.0.
    ref = ref_task(("log1pmx", (-(2.0**-537),)))
    assert isinstance(ref, list) and isinstance(ref[0], str)
    assert repr(float(ref[0])) == "-0.0"
    assert error(-step, ref) == error(-0.0, ref) == 0.0
    assert error(0.0, ref) == 1.0

    # The cached decimal is 1.89 units in its last digit past the midpoint.
    ref = ref_task(("xlog1py", (2.0**-979, -(2.0**-96))))
    assert isinstance(ref, list)
    assert error(-step, ref) == 0.0
    assert error(-0.0, ref) == 1.0

    ref = ref_task(("expit", (-1e20,)))
    assert isinstance(ref, list)
    assert error(0.0, ref) == 0.0


def domain_row(line: Line, base: complex, head: complex, ref: Ref | str) -> list[str]:
    name, args = line
    spec = specs.BY_NAME[name]
    opts = argparse.Namespace(seed=0, points=1, phase="accuracy", max_refs=1, jobs=1)
    outputs = {"base": base, "head": head}

    def evaluate(side: str, *_: object) -> list[complex]:
        return [outputs[side]]

    with (
        ThreadPool(1) as pool,
        mock.patch.object(dd, "evaluate", evaluate),
        mock.patch.object(dd, "references", return_value=[ref]),
    ):
        cmp = dd.compare(
            replace(spec, domains=spec.domains[:1]),
            [[args]],
            [Path("base"), Path("head")],
            pool,
            opts,
        )
    return cmp.rows[0]


def test_domain_diff_signed_zero() -> None:
    cases = [
        (("sinpi", (-0.0,)), -0.0, 0.0, "0.0e+00 -> 0.0e+00"),
        (("log1pmx", (-(2.0**-537),)), -math.ulp(0.0), 0.0, "0.0e+00 -> 1.0e+00"),
        (
            ("lambertw#c", (1.0, -0.0)),
            complex(0.56714329041, -0.0),
            complex(0.56714329041, 0.0),
            "3.8e-13 -> 3.8e-13",
        ),
        (("expit#f32", (-103.0,)), F32_TINY, 0.0, "0.0e+00 -> 1.0e+00"),
        (("log1mexp#f32", (-104.0,)), -0.0, 0.0, "0.0e+00 -> 0.0e+00"),
        (("log_expit#f32", (104.0,)), -0.0, 0.0, "0.0e+00 -> 0.0e+00"),
    ]
    for line, base, head, peak in cases:
        row = domain_row(line, base, head, fd.ref(line))
        assert row[3:6] == ["0", "1", peak], row


def conj(z: complex) -> complex:
    return z.conjugate()


c = complex
NAN, INF, PI = math.nan, math.inf, math.pi
EI = c(-743.8628562564797, -PI)
W = c(0.33408142401229419, -1.7585360826226356)
W1 = 0.5671432904097838
EXP = cmath.exp(c(709.9, PI / 4))
M = 0.5043435602314388
J = c(0.008577626689470264, 0.0)
# Q_1^1(2i), and Q_1(i) of the Ferrers function and of type 3
Q11 = c(0.14232038033112995)
FQ1, Q1 = c(-1 - PI / 4), c(PI / 4 - 1)
DBL_MAX, DBL_MIN = fd.DBL_MAX, fd.DBL_MIN
SUB = math.nextafter(DBL_MIN, 0)

# the line, the results of the base and the head, and the kind
CASES: Final[list[tuple[Line, Value, Value, str]]] = [
    # the real functions return the Cauchy principal value
    (("elliprc", (1.0, -1.0)), 0.6232252401402306, NAN, "regressed"),
    (("elliprj", (1.0, 2.0, 3.0, -1.0)), -0.09324045243867635, NAN, "regressed"),
    # the real U rejects x < 0, also where it is a polynomial (and a panic is a NaN)
    (("hypu", (-1.0, 1.0, -2.0)), NAN, None, "both right"),
    (("hypu", (-1.0, 1.0, -2.0)), -3.0, NAN, "improved"),
    # and any NaN argument
    (("elliprj", (1.0, NAN, 2.0, 3.0)), NAN, 1.0, "regressed"),
    # 0 log 0 = 0, where mpmath is NaN
    (("entr", (0.0,)), 0.0, NAN, "regressed"),
    (("xlogy", (0.0, 0.0)), 0.0, NAN, "regressed"),
    (("xlogy#c", (-0.0, 0.0, 1.0, 1.0)), c(0.0, 0.0), c(-0.0, -0.0), "both right"),
    (("xlog1py", (0.0, -1.0)), 0.0, NAN, "regressed"),
    (("rel_entr", (0.0, 0.0)), 0.0, 1.0, "regressed"),
    (("kl_div", (0.0, 0.0)), 0.0, 1.0, "regressed"),
    # and no reference where it is NaN otherwise
    (("rel_entr", (0.0, -1.0)), INF, NAN, "no ref"),
    # a NaN is better than a large error
    (("sinpi", (0.5,)), NAN, 0.5, "regressed"),
    (("sinpi", (0.5,)), NAN, INF, "both wrong"),
    # over- and underflow as for the reference rounded to f64
    (("hyp0f0#c", (709.9, PI / 4)), EXP, c(INF, INF), "regressed"),
    (("hypu", (-1.0, -(2.0**969), DBL_MAX)), DBL_MAX, INF, "regressed"),
    (
        ("hyp1f1#c", (1.0, 1.0, 710.0, 1e-300)),
        c(INF, 223399476.6161711),
        c(INF, 0.0),
        "regressed",
    ),
    (("xlogy", (3.2101030212800104e-308, 2.0)), DBL_MIN, SUB, "regressed"),
    (("xlogy", (3.2101030212800104e-308, 2.0)), 2 * DBL_MIN, 0.0, "both wrong"),
    (("ndtr", (-37.550032826206795,)), 7.03565196443558e-309, 0.0, "regressed"),
    (("erfcinv", (0.0,)), INF, -INF, "regressed"),
    # and per part, with its sign
    (("log1p#c", (-1.0, -0.0)), c(-INF, 0), c(INF, 0), "regressed"),
    (("log1p#c", (-1.0, -0.0)), c(-INF, 0), c(-INF, INF), "regressed"),
    (("log1p#c", (-1.0, -0.0)), c(INF, 0), c(0, INF), "both wrong"),
    # and the finite part
    (("expm1#c", (710.0, 0.1)), c(INF, 2.2302733027705553e307), c(INF, 1), "regressed"),
    # an argument precondition, where the reference fails
    (("roots_gengegenbauer.1", (41.0, 33.0, -1.0, 1.0)), NAN, None, "no ref"),
    (("log1p#c", (-2.0, -0.0)), c(0, -PI), c(0, PI), "regressed"),
    # near a tiny real part, which `TINY` is not small next to
    (("expi#c", (-fd.TINY, -0.0)), EI, conj(EI), "regressed"),
    # a signed zero real part, at the cut along the imaginary axis of the sqrt(z^2 - 1) of `lqmn`
    (("assoc_legendre_q_all.0#c", (1.0, 1.0, -0.0, 2.0)), -Q11, Q11, "regressed"),
    # the Ferrers value of Q_1(i), at |z| = 1
    (("legendre_q_all.0#c", (1.0, 0.0, 1.0)), FQ1, Q1, "regressed"),
    # the value at the point, which the sides approach slowly, as J_v(z) ~ (z / 2)^v
    (("bessel_j#c", (0.01, 0.0, 0.0)), 0j, c(5.84e-4, 9.2e-6), "regressed"),
    # I_v(z) ~ (z / 2)^v, still 1 at the offsets of 0 for a tiny v
    (("bessel_i#c", (fd.TINY, 0.0, 0.0)), 0j, c(1, 0), "regressed"),
    # no side of the pole at z = 1
    (("hyp2f1#c", (1.0, 1.0, 1.0, 1.0, 0.0)), c(INF, 0), c(0, INF), "no ref"),
    (("legendre_q_all.1#c", (1.0, 1.0, 0.0)), c(1e300, 0), 0j, "no ref"),
    (("sinpi", (-0.0,)), -0.0, 0.0, "regressed"),
    (("sinpi", (0.0,)), -0.0, 0.0, "improved"),
    # even in x, so of an unknown sign
    (("cosm1", (0.0,)), -0.0, 0.0, "both right"),
    (("hyp1f1#c", (1.0, 1.0, 0.0, 1e-100)), c(1, 1e-100), c(1, 0), "regressed"),
    # the sign of a zero imaginary part, also where Arb cannot tell it at the smaller offsets
    (("hyp1f1#c", (0.5, 1.5, -3.0, -0.0)), c(M, -0.0), c(M, 0.0), "regressed"),
    # but not their magnitudes, which are larger there
    (("hyp1f1#c", (2.0, 2.0**-52, 0.0, 0.0)), c(1, 0), c(1, 2 * DBL_MIN), "regressed"),
    # and where mpmath cannot
    (("lambertw#c", (1.0, -0.0)), c(W1, -0.0), c(W1, 0.0), "regressed"),
    # a zero of the function on the real axis, with that of its imaginary part
    (("cospi#c", (-2.5, -0.0)), c(0, -0.0), c(0, 0.0), "regressed"),
    (("cospi#c", (-2.5, -0.0)), c(0, -0.0), c(DBL_MAX, DBL_MAX), "regressed"),
    # a part below the accuracy of mpmath, of an unknown sign
    (("sph_bessel_j#c", (38.0, 35.38766539036541, 0.0)), J, J + 1e-80j, "both right"),
]


def test_verdicts() -> None:
    assert fd.differ(-0.0, 0.0, fd.RTOL)
    wrong = [(ln, b, h) for ln, b, h, want in CASES if kind(ln, b, h) != want]
    assert not wrong, wrong


def test_lambertw_cut() -> None:
    # W_0 below -1/e, also where a reference is the same on both sides of 2^-2148 (as mpmath),
    # or fails there
    value = fd._value

    def fails(name: str, args: tuple[float, ...]) -> object:
        # (an error string of `accuracy.ref_task`)
        return (
            "ValueError: no convergence"
            if 0 < abs(args[-1]) < fd.TINY
            else value(name, args)
        )

    for ctx in [
        contextlib.nullcontext(),
        mock.patch.dict(fd.ARB, clear=True),
        mock.patch.object(fd, "_value", fails),
    ]:
        with ctx:
            assert kind(("lambertw#c", (-2.5, -0.0)), W, conj(W)) == "regressed"


def test_jacobi_theta_cut() -> None:
    # the sign of a zero imaginary part of a negative nome selects the side of the cut
    zeros = [
        fd.ref(("jacobi_theta#c", (1.0, 0.5, 0.25, -0.5, qi))) for qi in [0.0, -0.0]
    ]
    sides = [
        fd.ref(("jacobi_theta#c", (1.0, 0.5, 0.25, -0.5, qi)))
        for qi in [1e-300, -1e-300]
    ]
    assert all(isinstance(r, list) for r in zeros)
    assert zeros == sides and zeros[0] != zeros[1]


def test_truncated_reference_cache(tmp_path: Path) -> None:
    job = Job(specs.BY_NAME["cbrt"], 0, [(8.0,)])
    with mock.patch.object(accuracy, "CACHE", tmp_path):
        [refs] = compute_refs([job], use_cache=True, nproc=1)
        [path] = (tmp_path / "refs").iterdir()
        entry = json.loads(path.read_text())
        path.write_text("{")
        assert compute_refs([job], use_cache=True, nproc=1) == [refs]
        assert json.loads(path.read_text()) == entry
        path.write_text(json.dumps(entry | {"refs": ["cached"]}))
        assert compute_refs([job], use_cache=True, nproc=1) == [["cached"]]


def test_references() -> None:
    # 1 - 2^-54, halfway between 1 and its predecessor, rounds to 1 (ties to even)
    r = fd.ref(("hyp1f1", (-1.0, 1.0, 2.0**-54)))
    assert isinstance(r, list) and isinstance(r[0], str)
    assert float(r[0]) == 1.0
    # U(a, a + 1, x) = x^-a, exactly 2^-6444, of more digits than Python writes an int with
    # (as 30 digits)
    line = ("hypu", (-6.0, -5.0, fd.TINY))
    r = fd.ref(line)
    assert isinstance(r, list) and isinstance(r[0], str)
    assert mp.almosteq(mp.mpf(r[0]), mp.ldexp(1, -6444), 1e-29, 0)
    with (
        mock.patch.object(fd, "_value", side_effect=ValueError),
        contextlib.redirect_stderr(io.StringIO()),
    ):
        assert fd.ref(line) == "failed"
    # k_0(z) = pi e^-z / (2z) and k_0'(z) = -k_1(z) are real on the negative real axis
    for im in (0.0, -0.0):
        for name, sign in (("sph_bessel_k#c", -1), ("sph_bessel_k_prime#c", 1)):
            r = fd.ref((name, (0.0, -2.0, im)))
            assert isinstance(r, list) and isinstance(r[0], list)
            assert math.copysign(1, float(r[0][0])) == sign


def test_precisions() -> None:
    # the last accurate precision, if a higher one is less accurate
    def f(*_: flint.arb) -> flint.acb:
        return flint.acb(1, flint.arb(0, 1e-30 if flint.ctx.prec < 512 else 1))

    with mock.patch.dict(fd.ARB, {"hyp1f1#c": f}):
        assert fd.ref(("hyp1f1#c", (1.0, 1.0, 1.0, 1.0))) == [["1", "0"], None]


def test_worker_precision() -> None:
    # (as in a worker process, which does not inherit it)
    with mp.workdps(15):
        fd.ref(("hyp1f1#c", (1.0, 1.0, 1.0, 1.0)))
        assert mp.mp.dps == specs.DPS


def test_f32_references_and_scoring() -> None:
    # Distinguish an exact midpoint from a value on its upper side that rounds to it in f64.
    midpoint = "1.000000059604644775390625"
    assert nearest_f32(midpoint) == 1.0
    assert nearest_f32(midpoint + "000000000001") == 1 + F32_EPS
    overflow = 2**128 - 2**103
    assert nearest_f32(str(overflow - 1)) == F32_MAX
    assert nearest_f32(str(overflow)) == INF

    r = fd.ref(("logit#f32", (1.0 - 2**-30,)))
    assert isinstance(r, list)
    assert error(INF, r, f32=True) == 0.0
    assert error(-INF, r, f32=True) == INF

    subnormal: Ref = ["1e-45", None]
    assert error(F32_TINY, subnormal, f32=True) == 0.0
    assert error(-F32_TINY, subnormal, f32=True) == 2.0
    assert error(2 * F32_TINY, subnormal, f32=True) == F32_EPS

    # A cached decimal for -2^-150 can round to either neighbor.
    subnormal_midpoint: Ref = ["-7.00649232162408535461864791645e-46", None]
    assert error(-0.0, subnormal_midpoint, f32=True) == 0.0
    assert error(-F32_TINY, subnormal_midpoint, f32=True) == 0.0


def test_f32_underflow_verdicts() -> None:
    r = fd.ref(("expit#f32", (-103.0,)))
    assert fd.judge(F32_TINY, 0.0, r, f32=True) == ("regressed", 0.0, 1.0)
    r = fd.ref(("log1mexp#f32", (-104.0,)))
    assert fd.judge(-0.0, 0.0, r, f32=True) == ("regressed", 0.0, 0.0)


def test_f32_normal_boundary_verdicts() -> None:
    line = ("exprel#f32", (-1 / F32_MIN,))
    midpoint: Ref = [str(Decimal(F32_MIN - F32_TINY / 2)), None]
    largest_subnormal = F32_MIN - F32_TINY
    for ref, head_error in ((midpoint, 0.0), (fd.ref(line), F32_EPS)):
        assert fd.judge(F32_MIN, largest_subnormal, ref, f32=True) == (
            "both right",
            0.0,
            head_error,
        )
        row = domain_row(line, F32_MIN, largest_subnormal, ref)
        assert row[2:6] == ["1 / 1", "0", "0", f"0.0e+00 -> {head_error:.1e}"], row
    # Zero and the smallest subnormal are both right at the midpoint 2^-150.
    for sign in (1.0, -1.0):
        tie: Ref = [str(Decimal(sign * F32_TINY / 2)), None]
        assert fd.judge(sign * 0.0, sign * F32_TINY, tie, f32=True)[0] == "both right"


def test_panics_and_unknown() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "fake"
        exe.write_text(FAKE)
        exe.chmod(0o755)
        lines: list[Line] = [
            (f, (float(i),)) for i, f in enumerate(["a", "panic", "b", "panic"])
        ]
        runs = Path(f"{exe}.runs")
        assert fd.evaluate(exe, lines) == [0.0, None, 2.0, None]
        # one run per panic
        assert len(runs.read_text().splitlines()) == 2
        # a death without unwinding
        died: list[Line] = [("a", (0.25,)), ("abort", (1.0,)), ("b", (2.0,))]
        assert fd.evaluate(exe, died) == "exit -9"
        # a variant of the function that the program lacks, after others
        assert fd.evaluate(exe, [*lines, ("unknown", (4.0,))]) == "unsupported"
        # the time of one run for all lines, also after panics
        slow: list[Line] = [(f, (0.0,)) for f in ["slow", "panic"] * 3]
        with (
            mock.patch.object(fd, "RUN_TIMEOUT", 0),
            mock.patch.object(fd, "LINE_TIMEOUT", 0.05),
        ):
            assert fd.evaluate(exe, slow) == "timeout"


def test_report() -> None:
    with contextlib.redirect_stdout(io.StringIO()):
        assert fd.report([]) is None
        paths = [fd.report(["x"]) for _ in range(2)]
    assert None not in paths and paths[0] != paths[1]
    for p in paths:
        if p is not None:
            p.unlink()


def test_side_timeout() -> None:
    # at any probe, as the limit at a cut can differ from the value at the point (-pi*i for log1p)
    # or approach it slowly (I_v(z) ~ (z / 2)^v)
    value = fd._value
    for line in [("log1p#c", (-2.0, -0.0)), ("bessel_i#c", (fd.TINY, 0.0, 0.0))]:
        with mock.patch.object(fd, "_value", wraps=value) as spy:
            fd._ref(line)
        for p in [c.args[1] for c in spy.call_args_list]:

            def times_out(
                name: str, args: tuple[float, ...], p: tuple[float, ...] = p
            ) -> object:
                return "timeout" if args == p else value(name, args)

            with mock.patch.object(fd, "_value", times_out):
                assert fd._ref(line) == "timeout", (line, p)


def test_none_nan_change() -> None:
    spec = specs.BY_NAME["hyppfq#2f0"]
    lines: list[Line] = [("hyppfq2", PFQ_ARGS)]
    with tempfile.TemporaryDirectory() as tmp:
        exes = [pfq_dump(Path(tmp) / s, s) for s in ("None", "NaN")]
        b, h = [fd.evaluate(exe, lines) for exe in exes]
        assert isinstance(b, list) and isinstance(h, list)
        assert fd.differ(b[0], h[0], fd.RTOL)
        assert fd.judge(b[0], h[0], fd.REJECTED)[0] == "regressed"
        assert fd.judge(h[0], b[0], fd.REJECTED)[0] == "improved"

        pool = mock.Mock()
        opts = argparse.Namespace(
            seed=0, points=1, phase="accuracy", max_refs=0, jobs=1
        )
        forward = dd.compare(spec, [[PFQ_ARGS]], exes, pool, opts)
        reverse = dd.compare(spec, [[PFQ_ARGS]], exes[::-1], pool, opts)
        assert forward.failed and forward.rows[0][-1] == "f"
        assert forward.rows[0][3:5] == ["0", "0"]
        assert [line.split("\t")[-1] for _, line in forward.flagged] == ["None -> NaN"]
        assert not reverse.failed and reverse.rows[0][-1] == ""
        assert reverse.rows[0][3:5] == ["1", "0"]
        assert [line.split("\t")[-1] for _, line in reverse.flagged] == ["NaN -> None"]


def test_reference_budget() -> None:
    spec = specs.BY_NAME["hyppfq#2f0"]
    numeric = (0.5, 0.5, -2.0)
    pool = mock.Mock(**{"map.return_value": [["1", None]]})
    # This seed puts the None/NaN pair first in the unfiltered reference order.
    opts = argparse.Namespace(seed=1, cases=2, max_refs=1)
    with (
        tempfile.TemporaryDirectory() as tmp,
        mock.patch.object(fd, "NEAR_ROUNDS", 0),
        mock.patch.object(fd.Mutator, "__call__", side_effect=[PFQ_ARGS, numeric]),
    ):
        base = pfq_dump(Path(tmp) / "base", "None")
        head = pfq_dump(Path(tmp) / "head", "NaN", other="0")
        row, worse = fd.fuzz(spec, [base, head], pool, opts)
        pool.map.assert_called_once_with(fd.ref, [(spec.name, numeric)], chunksize=1)
        assert row[:3] == [2, 2, 2] and len(worse) == 2


def setup_module() -> None:
    mp.mp.dps = specs.DPS
    fd.CACHE.mkdir(parents=True, exist_ok=True)
