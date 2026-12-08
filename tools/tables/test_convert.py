"""Checks of the xsref table converter.

Usage (from tools/):

    uv run pytest tables/test_convert.py
"""

import contextlib
import io
from pathlib import Path

import convert
import pytest


def test_stale_generated_table(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    # a generated table (with header flags) that no test uses any more
    xsref, out = tmp_path / "xsref", tmp_path / "out"
    xsref.mkdir()
    (xsref / "LICENSE").write_text("")
    (out / "gone").mkdir(parents=True)
    header = convert.HEADER.pack(convert.MAGIC, convert.VERSION, 0, 1, 1, 1, 1)
    (out / "gone" / "d-d.bin").write_bytes(header)
    (out / "MANIFEST.tsv").write_text(
        f"{convert.COLUMNS}\ngone\td-d\t0\t0\t1\t1\t1\t-\n"
    )
    monkeypatch.setattr(convert, "consumers", list)
    monkeypatch.setattr("sys.argv", ["convert.py", str(xsref), str(out)])
    stdout = io.StringIO()
    with contextlib.redirect_stdout(stdout):
        convert.main()
    assert "converted 0 (0 of 0 rows), kept 0 generated ones" in stdout.getvalue()
    assert (out / "MANIFEST.tsv").read_text() == convert.COLUMNS + "\n"
