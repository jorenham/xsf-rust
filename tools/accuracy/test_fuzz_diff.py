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
from accuracy import (
    SUBNORMAL_STEP,
    Job,
    Ref,
    compute_refs,
    error,
    ref_key,
    ref_task,
    subnormal_miss,
)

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
HALF_STEP_ERROR: Final = SUBNORMAL_STEP / accuracy.DBL_MIN / 2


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
    step = SUBNORMAL_STEP
    for y, value in [
        (step, "4e-324"),
        (0.0, "4e-324"),
        (-step, "4e-324"),
        (10 * step, "4e-324"),
        (2 * step, "4e-324"),
        (4 * step, "1e-323"),
        (0.0, "2e-324"),
        (step, "2e-324"),
    ]:
        expected = abs(Decimal(y) - Decimal(value)) / Decimal(DBL_MIN)
        with mp.workdps(accuracy.REPORT_DPS):
            assert error(y, [value, None]) == float(expected)


def test_complex_subnormal_error() -> None:
    y = complex(SUBNORMAL_STEP, -SUBNORMAL_STEP)
    ref: Ref = [["4e-324", "-4e-324"], None]
    part = error(y.real, ["4e-324", None])
    assert error(y, ref, componentwise=True) == part
    assert math.isclose(error(y, ref), math.sqrt(2) * part, rel_tol=math.ulp(1.0))


def test_normalization_boundary() -> None:
    with mp.workdps(accuracy.REPORT_DPS):
        for f in (SUB, DBL_MIN, math.nextafter(DBL_MIN, math.inf)):
            assert error(0.0, [str(Decimal(f)), None]) == min(f / DBL_MIN, 1)


def test_subnormal_miss_ratio() -> None:
    y = DBL_MIN / 4
    for f in (y / 2, 2 * y):
        assert not subnormal_miss(y, [str(Decimal(f)), None])
    assert subnormal_miss(y, [str(Decimal(math.nextafter(y / 2, 0))), None])
    assert subnormal_miss(-y, [str(Decimal(math.nextafter(2 * y, DBL_MIN))), None])
    # A rounded reference of two steps would hide which side of the ratio we are on.
    assert subnormal_miss(SUBNORMAL_STEP, ["1e-323", None])
    assert not subnormal_miss(SUBNORMAL_STEP, ["9e-324", None])


def test_subnormal_miss_boundary() -> None:
    assert not subnormal_miss(DBL_MIN, ["0", None])
    assert not subnormal_miss(0.0, [str(Decimal(DBL_MIN)), None])
    assert subnormal_miss(SUB, ["0", None])
    assert subnormal_miss(0.0, [str(Decimal(SUB)), None])


def test_subnormal_miss_rounding() -> None:
    assert not subnormal_miss(-0.0, ["-2e-324", None])
    assert subnormal_miss(-0.0, ["-4e-324", None])
    assert subnormal_miss(SUBNORMAL_STEP, ["2e-324", None])
    assert not subnormal_miss(SUBNORMAL_STEP, ["4e-324", None])
    assert subnormal_miss(SUBNORMAL_STEP, ["1e-100000000000000000000", None])


def test_f32_subnormal_miss() -> None:
    half = F32_TINY / 2
    assert not subnormal_miss(0.0, [str(Decimal(half)), None], f32=True)
    assert not subnormal_miss(F32_TINY, [str(Decimal(half)), None], f32=True)
    assert subnormal_miss(F32_TINY, [str(Decimal(half / 2)), None], f32=True)
    assert subnormal_miss(0.0, [str(Decimal(F32_MIN - half)), None], f32=True)
    assert not subnormal_miss(0.0, [str(Decimal(F32_MIN)), None], f32=True)


def test_complex_underflow_verdict() -> None:
    for sign in (-1.0, 1.0):
        y = complex(1, sign * SUBNORMAL_STEP)
        zero = complex(1, sign * 0.0)
        ref: Ref = [["1", str(Decimal(y.imag))], None]
        assert fd.judge(y, zero, ref)[0] == "regressed"
        assert fd.judge(zero, y, ref)[0] == "improved"
        assert fd.judge(y, complex(1, 3 * y.imag), ref)[0] == "regressed"


def test_spurious_subnormal_verdict() -> None:
    assert fd.judge(0.0, SUBNORMAL_STEP, ["2e-324", None])[0] == "regressed"
    assert fd.judge(0.0, F32_TINY, ["1e-46", None], f32=True)[0] == "regressed"


def test_complex_miss_count() -> None:
    job = accuracy.make_job(specs.BY_NAME["bessel_j#c"], 0, 3)
    refs: list[Ref | str] = [
        [["1", "4e-324"], None],
        [["4e-324", "-4e-324"], None],
        [["0", "0"], None],
    ]
    outputs = {"rust": [1 + 0j, 0j, 0j], "cpp": [complex(1, SUBNORMAL_STEP), 0j, 0j]}
    [result] = accuracy.results([job], outputs, [refs])
    page = accuracy.render(
        [result], dict.fromkeys(["crate", "rustc", "gxx", "mpmath", "platform"], "test")
    )
    assert "</samp><br>↓2" in page
    assert "</samp><br>↓1" in page
    assert "❗" not in page.partition("<tbody>")[2].partition("</tbody>")[0]


def test_bdtrc_subnormal_tie() -> None:
    # 5**5 / 2 = 1562.5 steps, which rounds to 1562 in binary64.
    ref = ref_task(("bdtrc", (4.0, 5.0, 5 * 2.0**-215)))
    assert isinstance(ref, list)
    step = math.ulp(0.0)
    assert error(1562 * step, ref) == error(1563 * step, ref) == HALF_STEP_ERROR
    assert error(0.0, ref) == 1562.5 * math.ulp(1.0)
    assert fd.judge(1562 * step, 1563 * step, ref)[0] == "both right"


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
    assert error(-step, ref) == error(-0.0, ref) == HALF_STEP_ERROR
    assert error(0.0, ref) == error(-0.0, ref)
    assert fd.judge(-step, -0.0, ref)[0] == "both right"
    assert fd.judge(-step, 0.0, ref)[0] == "regressed"

    # The cached decimal is 1.89 units in its last digit past the midpoint.
    ref = ref_task(("xlog1py", (2.0**-979, -(2.0**-96))))
    assert isinstance(ref, list)
    assert error(-step, ref) == error(-0.0, ref) == HALF_STEP_ERROR
    assert fd.judge(-step, -0.0, ref)[0] == "regressed"

    ref = ref_task(("expit", (-1e20,)))
    assert isinstance(ref, list)
    assert error(0.0, ref) == 0.0


def test_log1pmx_zero() -> None:
    # the terms of the series of the reference are all zero
    for x in (0.0, -0.0):
        assert ref_task(("log1pmx", (x,))) == ["0.0", None]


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


def test_lost_subnormal_after_severe_miss() -> None:
    ref: Ref = ["1e-323", None]
    assert fd.judge(SUBNORMAL_STEP, 0.0, ref)[0] == "regressed"
    assert fd.judge(0.0, SUBNORMAL_STEP, ref)[0] == "improved"
    row = domain_row(("sinpi", (SUBNORMAL_STEP,)), SUBNORMAL_STEP, 0.0, ref)
    assert row[3:5] == ["0", "1"]


def test_sign_of_lost_subnormal() -> None:
    assert fd.judge(0.0, -0.0, ["4e-324", None])[0] == "regressed"


def test_domain_diff_lost_subnormal() -> None:
    y = 3 * SUBNORMAL_STEP
    row = domain_row(("sinpi", (SUBNORMAL_STEP,)), y, 0.0, [str(Decimal(y)), None])
    assert row[3:5] == ["0", "1"]
    # Three steps cost three epsilons, below the large-error threshold (e).
    assert row[9] == ""


def test_domain_diff_signed_zero() -> None:
    cases = [
        (("sinpi", (-0.0,)), -0.0, 0.0, "4.5e-17 -> 4.5e-17"),
        (("log1pmx", (-(2.0**-537),)), -math.ulp(0.0), 0.0, "1.1e-16 -> 1.1e-16"),
        (
            ("lambertw#c", (1.0, -0.0)),
            complex(0.56714329041, -0.0),
            complex(0.56714329041, 0.0),
            "3.8e-13 -> 3.8e-13",
        ),
        (("expit#f32", (-103.0,)), F32_TINY, 0.0, f"0.0e+00 -> {F32_EPS:.1e}"),
        (("log1mexp#f32", (-104.0,)), -0.0, 0.0, "0.0e+00 -> 0.0e+00"),
        (("log_expit#f32", (104.0,)), -0.0, 0.0, "0.0e+00 -> 0.0e+00"),
    ]
    for line, base, head, peak in cases:
        row = domain_row(line, base, head, fd.ref(line))
        assert row[3:6] == ["0", "1", peak], row


def conj(z: complex) -> complex:
    return z.conjugate()


c = complex
NAN: Final = math.nan
INF: Final = math.inf
PI: Final = math.pi
EI = c(-743.8628562564797, -PI)
W = c(0.33408142401229419, -1.7585360826226356)
W1 = 0.5671432904097838
EXP: Final = cmath.exp(c(709.9, PI / 4))
M = 0.5043435602314388
J = c(0.008577626689470264, 0.0)
# Q_1^1(2i), and Q_1(i) of the Ferrers function and of type 3
Q11 = c(0.14232038033112995)
FQ1: Final = c(-1 - PI / 4)
Q1: Final = c(PI / 4 - 1)
DBL_MAX: Final = fd.DBL_MAX
DBL_MIN: Final = fd.DBL_MIN
SUB: Final = math.nextafter(DBL_MIN, 0)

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


def test_reference_key_dependencies() -> None:
    # the key changes with the Arb functions, the python-flint version, and the constants
    arb, pfq = specs.BY_NAME["hyp0f2"], specs.BY_NAME["hyp3f2"]
    keys = [ref_key(arb, [(1.0,)]), ref_key(pfq, [(1.0,)])]
    for other in ["kolmogn1", "hyppfq#2f3"]:
        with mock.patch.dict(specs.ARB, {"hyppfq#1f3": specs.ARB[other]}):
            assert ref_key(arb, [(1.0,)]) != keys[0]
    with mock.patch.object(flint, "__version__", "0"):
        assert ref_key(arb, [(1.0,)]) != keys[0]
    with mock.patch.object(specs, "PFQ_MAX_TERMS", specs.PFQ_MAX_TERMS + 1):
        assert ref_key(pfq, [(1.0,)]) != keys[1]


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
    assert error(-F32_TINY, subnormal, f32=True) == 2 * F32_EPS
    assert error(2 * F32_TINY, subnormal, f32=True) == F32_EPS

    # A cached decimal for -2^-150 can round to either neighbor.
    subnormal_midpoint: Ref = ["-7.00649232162408535461864791645e-46", None]
    assert error(-0.0, subnormal_midpoint, f32=True) == F32_EPS
    assert error(-F32_TINY, subnormal_midpoint, f32=True) == 0.0
    assert fd.judge(-0.0, -F32_TINY, subnormal_midpoint, f32=True)[0] == "both right"


def test_f32_underflow_verdicts() -> None:
    r = fd.ref(("expit#f32", (-103.0,)))
    assert fd.judge(F32_TINY, 0.0, r, f32=True) == ("regressed", 0.0, F32_EPS)
    r = fd.ref(("log1mexp#f32", (-104.0,)))
    assert fd.judge(-0.0, 0.0, r, f32=True) == ("regressed", 0.0, 0.0)


def test_f32_normal_boundary_verdicts() -> None:
    line = ("exprel#f32", (-1 / F32_MIN,))
    midpoint: Ref = [str(Decimal(F32_MIN - F32_TINY / 2)), None]
    largest_subnormal = F32_MIN - F32_TINY
    for ref in (midpoint, fd.ref(line)):
        assert fd.judge(F32_MIN, largest_subnormal, ref, f32=True) == (
            "both right",
            0.0,
            F32_EPS,
        )
        row = domain_row(line, F32_MIN, largest_subnormal, ref)
        assert row[2:6] == ["1 / 1", "0", "0", f"0.0e+00 -> {F32_EPS:.1e}"], row
    # Zero and the smallest subnormal are both right at the midpoint 2^-150.
    for sign in (1.0, -1.0):
        tie: Ref = [str(Decimal(sign * F32_TINY / 2)), None]
        assert fd.judge(sign * 0.0, sign * F32_TINY, tie, f32=True)[0] == "both right"


def test_panics_and_unknown(tmp_path: Path) -> None:
    exe = tmp_path / "fake"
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


def test_report(tmp_path: Path) -> None:
    with (
        contextlib.redirect_stdout(io.StringIO()),
        mock.patch.object(accuracy, "OUT", tmp_path),
    ):
        assert fd.report([]) is None
        paths = [fd.report(["x"]) for _ in range(2)]
    assert None not in paths and paths[0] != paths[1]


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


def test_none_nan_change(tmp_path: Path) -> None:
    spec = specs.BY_NAME["hyppfq#2f0"]
    lines: list[Line] = [("hyppfq2", PFQ_ARGS)]
    exes = [pfq_dump(tmp_path / s, s) for s in ("None", "NaN")]
    b, h = [fd.evaluate(exe, lines) for exe in exes]
    assert isinstance(b, list) and isinstance(h, list)
    assert fd.differ(b[0], h[0], fd.RTOL)
    assert fd.judge(b[0], h[0], fd.REJECTED)[0] == "regressed"
    assert fd.judge(h[0], b[0], fd.REJECTED)[0] == "improved"

    pool = mock.Mock()
    opts = argparse.Namespace(seed=0, points=1, phase="accuracy", max_refs=0, jobs=1)
    forward = dd.compare(spec, [[PFQ_ARGS]], exes, pool, opts)
    reverse = dd.compare(spec, [[PFQ_ARGS]], exes[::-1], pool, opts)
    assert forward.failed and forward.rows[0][-1] == "f"
    assert forward.rows[0][3:5] == ["0", "0"]
    assert [line.split("\t")[-1] for _, line in forward.flagged] == ["None -> NaN"]
    assert not reverse.failed and reverse.rows[0][-1] == ""
    assert reverse.rows[0][3:5] == ["1", "0"]
    assert [line.split("\t")[-1] for _, line in reverse.flagged] == ["NaN -> None"]


def test_reference_budget(tmp_path: Path) -> None:
    spec = specs.BY_NAME["hyppfq#2f0"]
    numeric = (0.5, 0.5, -2.0)
    pool = mock.Mock(**{"map.return_value": [["1", None]]})
    # This seed puts the None/NaN pair first in the unfiltered reference order.
    opts = argparse.Namespace(seed=1, cases=2, max_refs=1)
    base = pfq_dump(tmp_path / "base", "None")
    head = pfq_dump(tmp_path / "head", "NaN", other="0")
    with (
        mock.patch.object(fd, "NEAR_ROUNDS", 0),
        mock.patch.object(fd.Mutator, "__call__", side_effect=[PFQ_ARGS, numeric]),
    ):
        row, worse = fd.fuzz(spec, [base, head], pool, opts)
        pool.map.assert_called_once_with(fd.ref, [(spec.name, numeric)], chunksize=1)
        assert row[:3] == [2, 2, 2] and len(worse) == 2


def setup_module() -> None:
    mp.mp.dps = specs.DPS
