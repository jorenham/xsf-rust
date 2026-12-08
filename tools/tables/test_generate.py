"""Checks of the reference table generator.

Usage (from tools/):

    uv run pytest tables/test_generate.py
"""

import hashlib
import math
import signal
import struct
import sys
from multiprocessing.pool import ThreadPool
from pathlib import Path

import generate
import mapping
import mpmath as mp
import pytest
from generate import Args, Baseline, Ref, Task


def test_signed_zero_references(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # a stub reference with the sign of its input, which only a cache key of the input bytes
    # keeps apart for the two zeros
    def evaluate(task: Task) -> Ref:
        return [str(math.copysign(1, task[4][0])), None]

    monkeypatch.setattr(generate, "CACHE", tmp_path)
    monkeypatch.setattr(generate, "evaluate", evaluate)
    tasks: list[Task] = [
        ("log1pmx", "d-d", 0, 0, (0.0,), 50),
        ("log1pmx", "d-d", 0, 0, (-0.0,), 50),
    ]
    with ThreadPool(1) as pool:
        refs = generate.references(tasks, False, pool)
        assert [refs[generate.task_key(t)][0] for t in tasks] == ["1.0", "-1.0"]
        # and from the cache
        monkeypatch.setattr(generate, "evaluate", None)
        assert generate.references(tasks, True, pool) == refs


def test_timeout_alarms(monkeypatch: pytest.MonkeyPatch) -> None:
    # an alarm right after arming or while disarming the timer gives a timeout or the result,
    # and keeps the previous handler
    for arming in (True, False):
        # (`signal.alarm(seconds)` or `signal.setitimer(which, seconds)`)
        def alarm(*args: float, arming: bool = arming) -> None:
            if (args[-1] > 0) == arming:
                signal.raise_signal(signal.SIGALRM)

        monkeypatch.setattr(signal, "alarm", alarm)
        monkeypatch.setattr(signal, "setitimer", alarm)
        previous = signal.signal(signal.SIGALRM, signal.SIG_IGN)
        try:
            assert generate.with_timeout(lambda: 1) == (None if arming else 1)
            assert signal.getsignal(signal.SIGALRM) == signal.SIG_IGN
        finally:
            signal.signal(signal.SIGALRM, previous)


def test_rejected_table(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    # a table with problems still gets its report and the verdict
    def rejected(*_: object) -> generate.Result:
        return generate.Result("t", "d-d", b"", ["t d-d", "1 row"], ["a problem"])

    (tmp_path / "MANIFEST.tsv").write_text("t\td-d\t1\t5\t1\t1\t1\tdigest\n")
    monkeypatch.setattr(sys, "argv", ["generate.py", "baseline", "--only", "t"])
    monkeypatch.setitem(mapping.ENTRIES, ("t", "d-d"), mapping.ENTRIES["erf", "d-d"])
    monkeypatch.setattr(generate, "TABLES", tmp_path)
    monkeypatch.setattr(generate, "CACHE", tmp_path)
    monkeypatch.setattr(generate, "check_metric", lambda: None)
    monkeypatch.setattr(generate, "read_baseline", str)
    monkeypatch.setattr(generate, "generate", rejected)
    monkeypatch.setattr(generate.accuracy, "build_rust", list)
    monkeypatch.setattr(generate.accuracy, "build_cpp", list)
    with pytest.raises(SystemExit, match="no table written:\nt d-d a problem"):
        generate.main()
    assert (tmp_path / "reports/t-d-d.txt").read_text() == "t d-d\n1 row\n\na problem\n"


def test_update_manifest() -> None:
    # a manifest line of 1 row, for a regenerated table of 2 rows (like an uncapped table)
    data = generate.HEADER.pack(generate.MAGIC, generate.VERSION, 2, 3, 4, 2, 0)
    line = ["t", "d-d", "1", "5", "1", "1", "1", "digest"]
    generate.update_manifest(line, data)
    digest = hashlib.sha256(data).hexdigest()
    assert line == ["t", "d-d", "2", "5", "3", "4", "2", digest]


def test_convention_value(monkeypatch: pytest.MonkeyPatch) -> None:
    # a convention of 1 where xsf-rust returns 2, which the reader fails, so the table must
    # not be written
    def run(_: list[str], lines: list[tuple[str, Args]]) -> list[complex]:
        return [2.0] * len(lines)

    rule = mapping.Rule(lambda _: True, 1.0, "a stub convention")
    identity = mapping.Identity(lambda _: False, mp.mpf)
    entry = mapping.Entry((mapping.Out("f", (), rules=(rule,)),), identity)
    monkeypatch.setitem(mapping.ENTRIES, ("t", "d-d"), entry)
    monkeypatch.setattr(generate.accuracy, "run", run)
    old = Baseline(1, 1, 1, [struct.pack("<3d", 0.5, 1.0, 0.0)], b"\0")
    with ThreadPool(1) as pool:
        res = generate.generate("t", "d-d", old, ([], []), False, pool)
    assert res.problems and not res.data
