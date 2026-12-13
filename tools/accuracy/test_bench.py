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
import numpy as np
import pytest
import scipy.special as sp
import scipy_funcs
import specs

import accuracy

SIGNALS = signal.SIGTERM, signal.SIGINT


def test_roots_batch() -> None:
    rule = Mock(wraps=sp.roots_genlaguerre)
    n = np.array([3, 3, 2, 3])
    k = np.array([1, 2, 2, 3])
    alpha = np.array([0.5, -0.5, 0.5, 0.5])
    expected = [
        sp.roots_genlaguerre(3, 0.5)[0][0],
        sp.roots_genlaguerre(3, -0.5)[0][1],
        sp.roots_genlaguerre(2, 0.5)[0][1],
        sp.roots_genlaguerre(3, 0.5)[0][2],
    ]
    for batch in (1, 2):
        np.testing.assert_array_equal(scipy_funcs.roots(rule, 0, n, k, alpha), expected)
        assert rule.call_count == 3 * batch


def test_roots_weights() -> None:
    spec = specs.BY_NAME["roots_gengegenbauer.1"]
    adapter, note = scipy_funcs.FUNCS[spec.name]
    assert note == scipy_funcs.OWN
    assert bench.scipy_call(spec, spec.domains[0], len(spec.args)) is adapter
    assert scipy_funcs.evaluate(spec.name, [(3, 2, 1.5, 0.5)]) == [
        sp.roots_sh_jacobi(3, 1.5, 0.5)[1][1]
    ]


def test_roots_without_scipy() -> None:
    for name in ("sh_jacobi", "legendre_lobatto", "legendre_radau"):
        spec = specs.BY_NAME[f"roots_{name}.0"]
        assert spec.name not in scipy_funcs.FUNCS
        assert bench.scipy_call(spec, spec.domains[0], len(spec.args)) is None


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
