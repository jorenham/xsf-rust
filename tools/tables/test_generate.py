"""Checks of the reference table generator.

Usage (from tools/):

    uv run pytest tables/test_generate.py
"""

import hashlib
import math
import struct
import sys
from multiprocessing.pool import ThreadPool
from pathlib import Path

import generate
import mapping
import mathieu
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


def test_unknown_table(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def started() -> None:
        raise AssertionError

    monkeypatch.setattr(generate, "check_metric", started)
    for only, unknown in [
        ("nosuch", "'nosuch'"),
        ("erf,nosuch", "'nosuch'"),
        ("", "''"),
    ]:
        monkeypatch.setattr(sys, "argv", ["generate.py", "baseline", "--only", only])
        with pytest.raises(SystemExit):
            generate.main()
        assert f"unknown table: {unknown}\n" in capsys.readouterr().err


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


def test_mathieu_negative_q() -> None:
    # for q < 0, the first kind of an even m is real (DLMF 28.20.17-18)
    m, q, x = mp.mpf(2), mp.mpf(-1), mp.mpf(0.5)
    for odd in (0, 1):
        for derivative in (False, True):
            assert isinstance(mathieu.radial(odd, 1, derivative)(m, q, x), mp.mpf)
        assert mathieu.radial1_residual(odd)(m, q, x) < 1e-12


def test_bknu_floor() -> None:
    # (v, x) and (v, Re z, Im z)
    inside = [
        (0.25, 1.0),
        (-5.71, 8.96e-13),
        (9.51, 2.0),
        (2.6, 1.2, 1.6),
        (0.75, 0.0, -2.0),
    ]
    outside = [
        (0.25, 0.0),
        (0.25, 0.0, 0.0),
        (0.25, 2.01),
        (0.25, 1.5, 1.5),
        (2.0, 1.0),
        (1.5, 1.0),
        (-0.5, 0.5, 0.5),
        (200.00000000000003, 1.6666666666666667),
    ]
    assert all(mapping.BKNU_FLOOR.when(a) for a in inside)
    assert not any(mapping.BKNU_FLOOR.when(a) for a in outside)


def test_y_rotated_seri() -> None:
    # (v, Re z, Im z)
    inside = [
        (0.8333333333333334, 2.5, 1.414213562373095e-15),
        (0.8333333333333334, 2.5, -1.414213562373095e-15),
    ]
    outside = [
        (2.0, 2.5, 1.0),
        (6.5, 2.5, 1.0),
        (0.8333333333333334, 2.5, 30.0),
        (-0.5, 0.0, 0.0),
    ]
    assert all(mapping._y_rotated_seri(a) for a in inside)
    assert not any(mapping._y_rotated_seri(a) for a in outside)
