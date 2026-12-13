"""Fixtures for the checked-in report formats and the rustdoc index."""

import math
from pathlib import Path

import pytest

import overview as o

ACCURACY = """\
# Accuracy
## Example
<table>
<thead>
<tr><th rowspan="2">Function</th><th rowspan="2">Domain</th><th rowspan="2">N</th><th colspan="2">xsf-rust</th><th colspan="2">xsf / SciPy</th><th rowspan="2">same</th></tr>
<tr><th>peak</th><th>gmean</th><th>peak</th><th>gmean</th></tr>
</thead>
<tbody>
<tr><td><code>f[0]</code><sup>*†</sup></td><td>x &lt; 1<br>y</td><td align="right" nowrap>1,000</td><td align="right" nowrap>❗<samp>∞ (3)</samp></td><td align="right" nowrap><b><samp>1e-16</samp></b></td><td align="right" nowrap><samp>2.0e-12</samp></td><td align="right" nowrap><samp>1.0e-13</samp></td><td align="right" nowrap>85.0%</td></tr>
</tbody>
</table>
<sup>*</sup> Some other note.
<sup>†</sup> The second column is SciPy.
## Method
"""

ERRORS = {
    "f": [
        o.Row(
            "f.0",
            "|z|",
            [],
            [0, 0, math.nextafter(o.BAD, 0)],
            infinite=(3, 0),
        ),
        o.Row("f.1", "x", [], [0, 0, 0]),
    ]
}

PERFORMANCE = r"""# Performance
## Example
| function | domain | inputs | xsf-rust (ns) | xsf (ns) | ratio | ± |
| --- | --- | ---: | ---: | ---: | ---: | :--- |
| `f.0#c` | \|z\| | 128 | **23.0** | 2,300‡ | ⚡0.0100x | 0.0001 |
| `f.1` | x | 128 | 20.0 | **5.00** | ❗4.00x | 0.01 |
| `f.1` | y | 128 | 20.0 | — | — | — |
## Other
| function | domain | inputs | xsf-rust (ns) |
| --- | --- | ---: | ---: |
| `g` | x | 128 | 11.0 |
## Method
"""


def fixture(tmp_path: Path, text: str) -> Path:
    path = tmp_path / "fixture"
    path.write_text(text)
    return path


@pytest.mark.parametrize("backend", [False, True])
def test_functions(tmp_path: Path, backend: bool) -> None:
    table = """\
| SciPy | `crate` |
| ----- | ----- |
| [`x`](https://example.org/x) | `a`, `b` |
| [`y`](https://example.org/y) | `b` |
| [`z`](https://example.org/z) | |
| | `c` |
| | `m!` |
"""
    if backend:
        columns = ["SciPy backend", "---", "Cephes", "", "", "", ""]
        table = "\n".join(
            f"{line} {cell} |"
            for line, cell in zip(table.splitlines(), columns, strict=True)
        )
    x, y = ("https://example.org/x", "x"), ("https://example.org/y", "y")
    assert o.functions(fixture(tmp_path, table)) == {"a": [x], "b": [x, y], "c": []}


def test_rustdoc(tmp_path: Path) -> None:
    path = fixture(
        tmp_path,
        '<a href="fn.other.html">other</a><h2 id="functions">Functions</h2>'
        '<dl class="item-table"><dt><a class="fn" href="fn.a_b.html">'
        "a_<wbr>b</a></dt><dd>A <code>value</code> &lt; 1</dd></dl>",
    )
    assert o.rustdoc(path) == {"a_b": "A value < 1"}


def test_accuracy(tmp_path: Path) -> None:
    (row,) = o.accuracy(o.Source(fixture(tmp_path, ACCURACY)))["f"]
    assert row.values == [1e-16, 1e-13, 2e-12]
    mean, failures, _, clean, _ = o.metrics([row], [])
    assert mean[1] == "1e-16"
    assert failures[1] == "❗\N{NO-BREAK SPACE}∞ (3)"
    assert clean == ("0.0", "")
    assert row.label == "f[0]"
    assert row.domain == "x < 1<br>y"
    assert list(row.formatted())[1:3] == [
        ("❗\N{NO-BREAK SPACE}∞ (3)", False),
        ("1e-16", True),
    ]
    assert row.cells[3] == "SciPy"
    assert row.cells[-1] == "85.0%"


def test_failure_counts(tmp_path: Path) -> None:
    text = ACCURACY.replace("(3)</samp>", "(3)</samp> ↓2").replace(
        "<samp>2.0e-12</samp>", "<b><samp>2.0e-12</samp> ↓7</b>"
    )
    (row,) = o.accuracy(o.Source(fixture(tmp_path, text)))["f"]
    assert row.values == [1e-16, 1e-13, 2e-12]
    assert list(row.formatted())[4] == ("2.0e-12 ↓7", True)
    other = row._replace(domain="x ≥ 1", infinite=(5, 0), misses=(4, 3))
    _, rust, _, ref, _ = o.metrics([row, other], [])
    assert rust[1] == "❗\N{NO-BREAK SPACE}∞ (8) ↓6"
    assert ref[1] == "↓10"


def test_failure_sort() -> None:
    def key(k: int, n: int) -> float:
        row = o.Row("", "", [], [0, 0, 0], misses=(n, 0), infinite=(k, 0))
        _, failures, *_ = o.metrics([row], [])
        return float(failures[0])

    assert key(0, 0) < key(0, 10**6) < key(1, 0) < key(1, 1) < key(2, 0)


def test_f32_without_std_cells(tmp_path: Path) -> None:
    text = (
        ACCURACY.replace("SciPy", "NumPy")
        .replace('<th rowspan="2">same', '<th colspan="2">std</th><th rowspan="2">same')
        .replace("<tr><th>peak", "<tr><th>peak</th><th>gmean</th><th>peak")
        .replace("</code>", "</code> (f32)")
    )
    (row,) = o.accuracy(o.Source(fixture(tmp_path, text)))["f"]
    assert row.label == "f[0] (f32)"
    assert row.cells[3] == "NumPy"
    assert row.cells[-1] == "85.0%"


def test_performance(tmp_path: Path) -> None:
    timing = o.performance(o.Source(fixture(tmp_path, PERFORMANCE)), ERRORS)
    row, _, _ = timing["f"]
    assert row.label == "f.0#c"
    assert row.domain == "|z|"
    assert list(row.formatted())[1] == ("23.0", True)
    assert row.cells[2:4] == ["SciPy/NumPy", "2,300"]
    assert row.cells[-1] == "0.0001"
    assert o.aggregate(timing["f"], 0) == pytest.approx(0.2)
    assert o.aggregate(timing["g"], 0) is None


@pytest.mark.parametrize(
    "peak", [o.BAD, math.nextafter(o.BAD, math.inf), math.inf, None]
)
def test_excluded_ratio(tmp_path: Path, peak: float | None) -> None:
    text = PERFORMANCE.replace("f.1` | x", "f.1#f32` | x<br>SciPy normal approximation")
    errors = [
        ERRORS["f"][0],
        o.Row("f.1 (f32)", "x", [], [0, 0, peak]),
    ]
    times = o.performance(o.Source(fixture(tmp_path, text)), {"f": errors})["f"]
    assert list(o.metrics(errors, times))[-1][1] == "⚡\N{NO-BREAK SPACE}0.01x"
    assert [row.cells[4] for row in times] == [
        "⚡0.0100x",
        "∅❗4.00x",
        "—",
    ]


def test_unmatched_ratio(tmp_path: Path) -> None:
    text = PERFORMANCE.replace("0.0001 |", "0.0001 |\n")
    with pytest.raises(ValueError, match="fixture:5: no accuracy row"):
        o.performance(o.Source(fixture(tmp_path, text)), {})


def test_metrics() -> None:
    rows = [o.Row("", "", [], [4, 0, None]), o.Row("", "", [], [1, 3, None])]
    assert [text for _, text in o.metrics(rows, [])] == [
        "❗\N{NO-BREAK SPACE}2",
        "",
        "0",
        "",
        "",
    ]


@pytest.mark.parametrize(("ratio", "mark"), [(o.FAST, "⚡"), (o.SLOW, "❗")])
def test_marks(ratio: float, mark: str) -> None:
    row = o.Row("", "", [], [o.BAD, None, math.inf], infinite=(0, 5))
    time = o.Row("", "", [], [ratio])
    mean, _, _, infinite, speed = o.metrics([row], [time])
    assert mean[1].startswith("❗")
    assert infinite[1] == "❗\N{NO-BREAK SPACE}∞ (5)"
    assert speed[1].startswith(mark)


def test_aliases(tmp_path: Path) -> None:
    (tmp_path / "lib.rs").write_text(
        '#[doc(alias = "p", alias = "q")]\n#[doc(alias = "r")]\n#[inline]\npub fn f() {}\n'
        '#[doc(alias = "q")]\npub fn g() {}\n'
    )
    assert o.aliases(tmp_path) == {"p": "f", "r": "f"}


def test_versions(tmp_path: Path) -> None:
    path = fixture(
        tmp_path,
        "xsf-rust 1.0.0-dev (commit [`abc`](https://example.org/abc))\n"
        "## Method\nSciPy `2.0.0`",
    )
    url, commit, tools = o.versions(o.Source(path), "xsf-rust", "SciPy")
    assert (url, commit) == ("https://example.org/abc", "abc")
    assert tools == "xsf-rust 1.0.0-dev · SciPy 2.0.0"


@pytest.mark.parametrize(
    ("old", "new", "line"), [("85.0%", "bad", 9), ("*†", "§", 9), ("peak", "max", 6)]
)
def test_bad_accuracy(tmp_path: Path, old: str, new: str, line: int) -> None:
    with pytest.raises(ValueError, match=f"fixture:{line}:"):
        o.accuracy(o.Source(fixture(tmp_path, ACCURACY.replace(old, new))))


@pytest.mark.parametrize(("old", "line"), [("❗4.00x", 6), ("ratio", 3)])
def test_bad_performance(tmp_path: Path, old: str, line: int) -> None:
    with pytest.raises(ValueError, match=f"fixture:{line}:"):
        o.performance(
            o.Source(fixture(tmp_path, PERFORMANCE.replace(old, "?"))),
            ERRORS,
        )


def test_render() -> None:
    row = o.Row("f[0]", "x < 1<br>y", ["**1**", "<b>2</b>"], [None] * 3)
    page = o.TEMPLATE.render(
        docs="docs",
        katex="",
        reports="reports",
        versions={},
        bad="1e-06",
        fast=o.FAST,
        slow=o.SLOW,
        public=[("f", "<i>")],
        scipy={"f": []},
        errors={"f": [row]},
        times={"f": []},
        metrics=o.metrics,
    )
    assert "<small>&lt;i&gt;</small>" in page
    assert "<td>x &lt; 1<br>y</td>" in page
    assert "<td><b>1</b></td><td><b>2</b></td>" in page
    assert '<td data-sort="0.0" data-label="Rust failures"></td>' in page
    assert '<td data-sort="" data-label="Time ratio"></td>' in page
    assert '<tbody id="f">' in page
