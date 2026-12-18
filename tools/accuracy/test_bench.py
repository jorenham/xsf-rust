"""Checks of the benchmark runner.

Usage (from tools/):

    uv run pytest accuracy/test_bench.py
"""

import signal
import sys
from collections.abc import Generator
from pathlib import Path
from unittest.mock import Mock

import bench
import domain_diff
import numpy as np
import pytest
import scipy.special as sp
import scipy_funcs
import specs

import accuracy

SIGNALS = signal.SIGTERM, signal.SIGINT


def test_tuple_timings(monkeypatch: pytest.MonkeyPatch) -> None:
    # Kelvin's even and odd outputs cover different domains.
    chosen = [s for s in specs.SPECS if s.func.startswith("kelvin.")]
    monkeypatch.setattr(bench, "sample", Mock(return_value=[(1.0,)]))
    monkeypatch.setattr(bench, "repetitions", Mock(return_value=1))
    rounds = Mock(return_value=[[1.0], [1.0]])
    monkeypatch.setattr(bench, "round_seconds", rounds)
    rows = list(bench.measure(chosen, [], [], 1, "0"))
    domains = {d.pretty(s.args) for s in chosen for d in s.domains}
    assert rounds.call_count == len(rows) == len(domains)
    assert {r.domain for r in rows} == domains
    table = bench.table(rows)
    assert table.count("`kelvin`") == len(rows)
    calls = domain_diff.call_seconds(table)
    for s in chosen:
        assert len(calls[s.name]) == len(s.domains)


def test_tuple_names() -> None:
    assert bench.timing_name("ellipj.0#c") == "ellipj#c"
    assert bench.timing_name("fresnel_zeros.1") == "fresnel_zeros.1"


def test_roots() -> None:
    n = np.array([3, 3, 2, 3])
    k = np.array([1, 2, 2, 3])
    alpha = np.array([0.5, -0.5, 0.5, 0.5])
    expected = [
        sp.roots_genlaguerre(3, 0.5)[0][0],
        sp.roots_genlaguerre(3, -0.5)[0][1],
        sp.roots_genlaguerre(2, 0.5)[0][1],
        sp.roots_genlaguerre(3, 0.5)[0][2],
    ]
    np.testing.assert_array_equal(
        scipy_funcs.roots(sp.roots_genlaguerre, 0, n, k, alpha), expected
    )


def test_roots_weights() -> None:
    spec = specs.BY_NAME["roots_gengegenbauer.1"]
    adapter, note = scipy_funcs.FUNCS[spec.name]
    assert note == scipy_funcs.OWN
    assert bench.scipy_call(spec, spec.domains[0]) is adapter
    assert scipy_funcs.evaluate(spec.name, [(3, 2, 1.5, 0.5)]) == [
        sp.roots_sh_jacobi(3, 1.5, 0.5)[1][1]
    ]


def test_roots_without_scipy() -> None:
    for name in ("sh_jacobi", "legendre_lobatto", "legendre_radau"):
        spec = specs.BY_NAME[f"roots_{name}.0"]
        assert spec.name not in scipy_funcs.FUNCS
        assert bench.scipy_call(spec, spec.domains[0]) is None


def test_scipy_comparators() -> None:
    for spec in specs.SPECS:
        for i, dom in enumerate(spec.domains):
            job = accuracy.Job(spec, i, [])
            timed = bench.scipy_call(spec, dom) is not None
            assert timed == accuracy.has(job, "scipy"), (spec.name, i)


def test_kendalltau_normal() -> None:
    # Only the last domain (n >= 1000) is compared with SciPy's normal approximation.
    for name in ("kendalltau", "kendalltauc"):
        spec = specs.BY_NAME[name]
        normal = scipy_funcs.FUNCS[f"{name}#normal"][0]
        calls = [bench.scipy_call(spec, dom) for dom in spec.domains]
        assert [call is normal for call in calls] == [False] * (len(calls) - 1) + [True]


def test_zeta_complex() -> None:
    values = scipy_funcs.evaluate("zeta#c", [(2, 1, 1), (2, 0, 3)])
    assert values == [sp.zeta(2 + 1j), sp.zeta(2, 3)]


def test_kolmogn2_lattice() -> None:
    # At d = 1/5 the exact kernel can report a failed probability above one.
    args: list[accuracy.Args] = [(5, 5, 0.1), (5, 5, 0.2), (5, 5, 1.0)]
    assert scipy_funcs.evaluate("kolmogn2", args) == pytest.approx([0, 32 / 252, 1])
    assert scipy_funcs.evaluate("kolmogn2c", args) == pytest.approx([1, 220 / 252, 0])


def test_scipy_variable_length(monkeypatch: pytest.MonkeyPatch) -> None:
    spec = specs.BY_NAME["logsumexp"]
    xs: list[accuracy.Args] = [(1.0,), (1.0, 2.0)]
    timer = Mock()
    monkeypatch.setattr(bench, "time_scipy", timer)
    bench.scipy_timing(spec, spec.domains[0], xs, "")
    f, cols, *_ = timer.call_args.args
    assert f(*cols) == scipy_funcs.evaluate(spec.name, xs)


@pytest.mark.parametrize(
    ("cheap", "points"),
    [
        ((0.25, 0.5), bench.DEFAULT_POINTS),
        ((0.25, 0.5), 3),  # The slow batch comes last.
        ((0.001,), 3),  # Tiling would bring back the slow batch.
    ],
)
def test_scipy_subsample(
    monkeypatch: pytest.MonkeyPatch, cheap: tuple[float, ...], points: int
) -> None:
    clock = Mock(return_value=0.0)
    monkeypatch.setattr(bench, "time", Mock(perf_counter=clock))

    def f(seconds: np.ndarray) -> None:
        clock.return_value += seconds.sum()

    costs = np.full(points, 0.1)
    costs[: len(cheap)] = cheap
    costs[len(cheap)] = 2 * bench.SCIPY_PASS_SECONDS
    timing = bench.time_scipy(f, (costs,), False, bench.SCIPY_MULTIVARIATE_BATCH_POINTS)
    assert timing.ns == pytest.approx(np.mean(cheap) * bench.NS_PER_SECOND)


@pytest.fixture
def no_turbo(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    path = tmp_path / "no_turbo"
    path.write_text("0\n")
    monkeypatch.setattr(bench, "NO_TURBO", path)
    return path


def current_handlers() -> tuple[object, ...]:
    return tuple(signal.getsignal(s) for s in SIGNALS)


@pytest.fixture
def handlers() -> Generator[tuple[object, ...]]:
    """The signal handlers `turbo_off` must restore, reset to the originals afterwards."""
    originals = [signal.getsignal(s) for s in SIGNALS]
    signal.signal(signal.SIGTERM, lambda *_: sys.exit("not restored"))
    try:
        yield current_handlers()
    finally:
        for s, handler in zip(SIGNALS, originals, strict=True):
            signal.signal(s, handler)


def test_turbo_off_sigterm(
    no_turbo: Path, handlers: tuple[object, ...], monkeypatch: pytest.MonkeyPatch
) -> None:
    # a SIGTERM right after turning turbo off
    write_text = Path.write_text

    def terminate(path: Path, text: str) -> int:
        n = write_text(path, text)
        signal.raise_signal(signal.SIGTERM)
        return n

    monkeypatch.setattr(Path, "write_text", terminate)
    with pytest.raises(SystemExit, match="by SIGTERM"), bench.turbo_off():
        pass
    assert no_turbo.read_text() == "0\n"
    assert current_handlers() == handlers


def test_turbo_off_restore_fails(
    no_turbo: Path, handlers: tuple[object, ...], monkeypatch: pytest.MonkeyPatch
) -> None:
    # a failure to turn turbo back on
    write_text = Path.write_text

    def fail(path: Path, text: str) -> int:
        if text == "0\n":
            raise OSError("read-only")
        return write_text(path, text)

    monkeypatch.setattr(Path, "write_text", fail)
    with pytest.raises(OSError, match="read-only"), bench.turbo_off():
        pass
    assert current_handlers() == handlers


def test_section_group(monkeypatch: pytest.MonkeyPatch) -> None:
    # a group without specs of its own selects those of its subsections
    group = next(
        t
        for t, level in specs.SECTIONS.items()
        if level == accuracy.GROUP_LEVEL and all(s.section != t for s in specs.SPECS)
    )
    logs: list[str] = []
    monkeypatch.setattr(accuracy, "log", logs.append)
    monkeypatch.setattr(accuracy, "build_rust", Mock(side_effect=StopIteration))
    monkeypatch.setattr(sys, "argv", ["accuracy.py", "--section", group, "--n", "1"])
    with pytest.raises(StopIteration):
        accuracy.main()
    assert not logs[-1].startswith("0 inputs")
    for title in ("", "no such section"):
        monkeypatch.setattr(sys, "argv", ["accuracy.py", "--section", title])
        with pytest.raises(SystemExit):
            accuracy.main()


def test_domain_pretty_indexed_runs() -> None:
    names = ["a1", "a2", "a3", "a4", "b1", "b2", "b3", "z"]
    domain = specs.Domain(*[specs.U(-10, 10)] * 7, specs.U(-1, 1))
    assert domain.pretty(names) == (
        "a\u2081,\u00a0\u2026,\u00a0a\u2084,\u00a0b\u2081,\u00a0b\u2082,\u00a0b\u2083"
        "\u00a0\u2208\u00a0[\u221210, 10]<br>z\u00a0\u2208\u00a0[\u22121, 1]"
    )
