"""Fixtures for the checked-in report formats and the rustdoc index."""

import ast
import math
import re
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
            [0, 0, math.nextafter(o.bad(False), 0)],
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


def shown(cell: o.Cell) -> tuple[str, bool, str]:
    return cell.text, cell.bold, cell.mark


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
        "a_<wbr>b</a></dt><dd>A <code>value</code> &lt; 1</dd>"
        '<dt><a class="fn" href="fn.c.html">c</a><wbr><span class="stab portability" '
        'title="Available on crate feature `f` only"><code>f</code></span></dt>'
        "<dd>C</dd></dl>",
    )
    assert o.rustdoc(path) == {"a_b": "A value < 1", "c": "C"}


def test_accuracy(tmp_path: Path) -> None:
    (row,) = o.accuracy(o.Source(fixture(tmp_path, ACCURACY)))["f"]
    assert row.values == [1e-16, 1e-13, 2e-12]
    summary = o.metrics([row], [])
    assert shown(summary["Rust gmean"]) == ("1.0e-16", True, "")
    assert summary["Rust failures"].text == "0.30%∞"
    assert summary["Ref failures"] == (
        "0.0 0.0",
        "",
        True,
        "",
        "0 infinite and 0 missed of 1,000 points",
    )
    assert row.label == "f[0]"
    assert row.domain == "x < 1<br>y"
    assert list(row.formatted())[1:3] == [
        ("3∞", False, "bad"),
        ("1e-16", True, ""),
    ]
    assert row.cells[3] == "SciPy"
    assert row.cells[-1] == "85.0%"


def test_failure_counts(tmp_path: Path) -> None:
    text = ACCURACY.replace("(3)</samp>", "(3)</samp><br>↓2").replace(
        "<samp>2.0e-12</samp>", "<b><samp>2.0e-12</samp><br>↓700</b>"
    )
    (row,) = o.accuracy(o.Source(fixture(tmp_path, text)))["f"]
    assert row.values == [1e-16, 1e-13, 2e-12]
    assert list(row.formatted())[4] == ("2.0e-12\n700↓", True, "")
    other = row._replace(domain="x ≥ 1", infinite=(500, 0), misses=(4, 3))
    summary = o.metrics([row, other], [])
    assert shown(summary["Rust failures"]) == ("25%∞\n0.30%↓", False, "")
    assert shown(summary["Ref failures"]) == ("\n35%↓", True, "")
    assert summary["Ref failures"].tip == "0 infinite and 703 missed of 2,000 points"


def test_failure_sort() -> None:
    def key(k: int, n: int) -> tuple[float, ...]:
        row = o.Row("", "", [], [0, 0, 0], (n, 0), (k, 0), points=100)
        return tuple(map(float, o.metrics([row], [])["Rust failures"].key.split()))

    assert key(0, 0) < key(1, 0) < key(0, 2) < key(1, 1) < key(2, 0) < key(0, 99)


def test_percent() -> None:
    shares = [1, 0.0996, 0.003, 1e-4, 1e-6]
    texts = ["100%", "10%", "0.30%", "0.010%", "<0.01%"]
    assert [o.percent(share) for share in shares] == texts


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
    assert list(row.formatted())[1] == ("23.0", True, "")
    assert list(row.formatted())[4] == ("0.0100×", False, "fast")
    assert row.cells[2:4] == ["SciPy/NumPy", "2,300"]
    assert row.cells[-1] == "0.0001"
    assert o.aggregate(timing["f"], 0) == pytest.approx(0.2)
    assert o.aggregate(timing["f"], 1) == pytest.approx((23 * 20 * 20) ** (1 / 3))
    assert o.aggregate(timing["g"], 0) is None
    summary = o.metrics([], timing["g"])
    assert summary["Rust time"].text == "11.0 ns"
    assert summary["Rust failures"] == summary["Time ratio"] == o.MISSING


@pytest.mark.parametrize(
    "peak", [o.bad(True), math.nextafter(o.bad(True), math.inf), math.inf, None]
)
def test_excluded_ratio(tmp_path: Path, peak: float | None) -> None:
    text = PERFORMANCE.replace("f.1` | x", "f.1#f32` | x<br>SciPy normal approximation")
    errors = [
        ERRORS["f"][0],
        o.Row("f.1 (f32)", "x", [], [0, 0, peak]),
    ]
    times = o.performance(o.Source(fixture(tmp_path, text)), {"f": errors})["f"]
    assert shown(o.metrics(errors, times)["Time ratio"]) == ("0.0100×", False, "fast")
    assert [row.cells[4] for row in times] == [
        "⚡0.0100x",
        "∅❗4.00x",
        "—",
    ]
    assert list(times[1].formatted())[4] == ("∅\N{NO-BREAK SPACE}4.00×", False, "bad")


def test_all_ratios_excluded(tmp_path: Path) -> None:
    errors = [o.Row("f.0", "|z|", [], [0, 0, o.bad(False)])]
    errors.append(errors[0]._replace(label="f.1", domain="x"))
    times = o.performance(o.Source(fixture(tmp_path, PERFORMANCE)), {"f": errors})["f"]
    summary = o.metrics(errors, times)
    # the geometric mean of 0.01 and 4
    assert shown(summary["Time ratio"]) == ("∅\N{NO-BREAK SPACE}0.200×", False, "fast")
    assert not summary["Rust time"].bold


@pytest.mark.parametrize("peak", [o.bad(False), None])
def test_tuple_peak(tmp_path: Path, peak: float | None) -> None:
    text = PERFORMANCE.replace("f.0#c", "f#c")
    errors = [
        *ERRORS["f"],
        o.Row("f.1", "|z|", [], [0, 0, peak]),
        o.Row("f.2", "|z|", [], [0, 0, 0]),
    ]
    times = o.performance(o.Source(fixture(tmp_path, text)), {"f": errors})["f"]
    assert times[0].cells[4] == "∅⚡0.0100x"
    assert times[1].cells[4] == "❗4.00x"


@pytest.mark.parametrize(
    ("peak", "ratio"), [(o.bad(True), "∅⚡0.0100x"), (o.bad(False), "⚡0.0100x")]
)
def test_tuple_peak_f32(tmp_path: Path, peak: float, ratio: str) -> None:
    text = PERFORMANCE.replace("f.0#c", "f#f32")
    errors = [*ERRORS["f"], o.Row("f.0 (f32)", "|z|", [], [0, 0, peak])]
    times = o.performance(o.Source(fixture(tmp_path, text)), {"f": errors})["f"]
    assert times[0].cells[4] == ratio


def test_unmatched_ratio(tmp_path: Path) -> None:
    text = PERFORMANCE.replace("0.0001 |", "0.0001 |\n")
    with pytest.raises(ValueError, match="fixture:5: no accuracy row"):
        o.performance(o.Source(fixture(tmp_path, text)), {})


def test_metrics() -> None:
    rows = [
        o.Row("", "", [], [4, 0, None], ref="xsf"),
        o.Row("", "", [], [1, 3, None], ref="xsf"),
    ]
    summary = o.metrics(rows, [])
    # The exact domain counts as the floor; only exact domains make the gmean 0.
    texts = ["2.0e+00", "", "", "1.8e-08", "", ""]
    assert [cell.text for cell in summary.values()] == texts
    assert [column for column, cell in summary.items() if cell.bold] == ["Ref gmean"]
    exact = [o.Row("", "", [], [0, 0, None], ref="xsf")]
    assert o.metrics(exact, [])["Ref gmean"].text == "0"
    # Below the floor, the gmean is at most the largest domain gmean.
    tiny = [*exact, o.Row("", "", [], [0, 5e-17, None], ref="xsf")]
    assert o.metrics(tiny, [])["Ref gmean"].text == "5.0e-17"
    tie = [o.Row("", "", [], [1.001e-16, 1.002e-16, None], ref="xsf")]
    assert not any(cell.bold for cell in o.metrics(tie, []).values())
    # The domain without a reference raises the Rust gmean and failures, but the bold
    # compares only the first domain.
    partial = [
        o.Row("", "", [], [1e-16, 2e-16, None], infinite=(0, 1), ref="xsf", points=9),
        o.Row("", "", [], [1e-10, None, None], infinite=(2, 0), points=9),
    ]
    summary = o.metrics(partial, [])
    assert [column for column, cell in summary.items() if cell.bold] == [
        "Rust gmean",
        "Rust failures",
    ]
    shared = "1 shared: Rust 1.0e-16, reference 2.0e-16"
    assert summary["Rust gmean"].tip == f"2 domains, {shared}"
    assert summary["Ref gmean"].tip == f"1 domain, {shared}"
    assert summary["Rust failures"].tip == "2 infinite and 0 missed of 18 points"
    assert summary["Ref failures"].tip == "1 infinite and 0 missed of 9 points"
    # The f32 rows stay out of the summary.
    f32 = [o.Row("f (f32)", "", [], [1e-7, 1e-7, None], (1, 0), ref="xsf")]
    f32_time = [o.Row("f#f32", "", [], [9, 9], ref="xsf")]
    assert o.metrics(rows + f32, f32_time) == o.metrics(rows, [])
    uncompared = o.metrics([o.Row("", "", [], [4, None, None])], [])
    for column in ("Ref gmean", "Ref failures", "Time ratio"):
        assert uncompared[column] == o.MISSING


@pytest.mark.parametrize(
    ("ratio", "mark"), [(o.FAST, "fast"), (1, ""), (o.SLOW, "bad")]
)
def test_marks(ratio: float, mark: str) -> None:
    row = o.Row(
        "",
        "",
        [],
        [o.bad(False), None, math.inf],
        infinite=(0, 5),
        ref="xsf",
        points=100,
    )
    time = o.Row("", "", [], [ratio, 1, None])
    summary = o.metrics([row], [time])
    assert shown(summary["Rust gmean"])[1:] == (False, "bad")
    assert shown(summary["Ref failures"]) == ("5.0%∞", False, "")
    assert summary["Rust time"].bold == (ratio < 1)
    assert summary["Time ratio"].mark == mark


def test_ratio_tip() -> None:
    times = [
        o.Row("", "a", [], [None, 1, 0.268], ref="xsf"),
        o.Row("", "b<br>c", [], [4.48, 1, None]),
        o.Row("", "d", [], [None, 1, None]),
        o.Row("g.0", "e", [], [2, 1, None]),
        o.Row("g.1", "e", [], [3, 1, None]),
    ]
    assert o.metrics([], times)["Time ratio"].tip == (
        "Geometric mean of 3 of 4 domains; ∅ = unreliable reference\n"
        "∅ 0.268×: a\n"
        "4.48×: b, c\n"
        "2.00×: e (g.0)\n"
        "3.00×: e (g.1)"
    )
    excluded = [r._replace(values=[None, 1, 4.48]) for r in times[:2]]
    assert o.metrics([], excluded)["Time ratio"].tip.startswith(
        "Geometric mean of 2 of 2 domains;"
    )


def test_rust_time_bold_at_displayed_ratio() -> None:
    # 0.999 and 1.001 average to just below 1 but display as 1×.
    times = [o.Row("", "", [], [ratio, 1, None], ref="xsf") for ratio in (0.999, 1.001)]
    summary = o.metrics([], times)
    assert summary["Time ratio"].text == "1.00×"
    assert not summary["Rust time"].bold


@pytest.mark.parametrize(
    ("ns", "text"),
    [
        (0.5, "0.500 ns"),
        (23.04, "23.0 ns"),
        (99.96, "0.100 µs"),
        (174, "0.174 µs"),
        (999.6, "1.00 µs"),
        (1234, "1.23 µs"),
        (98_765_432, "98.8 ms"),
        (2e12, "2.00e+03 s"),
    ],
)
def test_duration(ns: float, text: str) -> None:
    assert o.duration(ns) == text


def test_styled() -> None:
    assert o.styled("2.2e-16 <") == '2.2<span class="exp">e−16</span> &lt;'
    assert o.styled("2e+03 s") == (
        '2<span class="exp">e+03</span>&nbsp;<span class="unit">s</span>'
    )
    assert o.styled("3∞") == '3<span class="sym">∞</span>'
    assert o.styled("1.26×") == '1.26<span class="sym">×</span>'
    assert o.styled("SciPy") == "SciPy"
    assert o.styled("0").startswith('0<span class="pad">')
    assert o.styled("10") == "10"
    assert o.styled("\n2↓") == '<br>2<span class="sym">↓</span>'


def test_references(tmp_path: Path) -> None:
    path = fixture(
        tmp_path,
        '    F1("f", xsf::cephes::f(x))\n    C("f", 2, xsf::f(cd(a[0], a[1])))\n'
        '    F2("g.0", lam<0>(x, y))\n    A("h", 1, h_all<0>(xs))\n    xsf::h(p, r);\n',
    )
    cpp = o.cpp_names(path)
    assert cpp == {"f": "xsf::cephes::f", "h": "xsf::h"}
    link = ("https://example.org/f", "f")
    rows = [
        o.Row("f.0 (f32)", "", [], [], ref="xsf"),
        o.Row("g[1]", "", [], [], ref="xsf"),
        o.Row("h", "", [], [], ref="NumPy"),
        o.Row("k", "", [], []),
    ]
    assert o.references([link], rows, cpp) == [link]
    assert o.references([], rows, cpp) == [
        ("", "NumPy"),
        ("", "xsf"),
        ("", "xsf::cephes::f"),
    ]
    assert o.references([], rows[3:], cpp) == []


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
    cells = ["**1**", "<b>2</b>"]
    row = o.Row("f[0]", "x < 1<br>y", cells, [None] * 3, ref="xsf", points=10)
    page = o.TEMPLATE.render(
        docs="docs",
        katex="",
        repo="r",
        versions={},
        bad="2¹²ε",
        fast=o.FAST,
        slow=o.SLOW,
        public=[("f", "<i>"), ("g", ""), ("h", "")],
        references={"f": [("u", "a"), ("", "xsf::f")], "g": [], "h": [("v", "h")]},
        errors={"f": [row], "g": [], "h": []},
        times={"f": [], "g": [], "h": []},
        metrics=o.metrics,
        styled=o.styled,
    )
    # dprint lays out the template, so compare without the whitespace around tags.
    page = re.sub(r"\s*([<>])\s*", r"\1", " ".join(page.split()))
    assert "<small>&lt;i&gt;</small>" in page
    assert "<td>x &lt; 1<br>y</td>" in page
    assert "<td><b>1</b></td><td><b>2</b></td>" in page
    assert (
        '<td data-sort="0.0 0.0" title="0 infinite and 0 missed of 10 points"></td>'
        in page
    )
    assert '<td data-sort=""></td>' in page
    assert '<dt class="bad">2¹²ε</dt>' in page
    assert page.count('<th title="Share of inputs with an infinite error (∞)') == 2
    assert '<tbody id="f">' in page
    assert '<strong><a href="r">xsf-rust</a></strong>' in page
    assert '<a href="r/blob/HEAD/docs/accuracy.md">Accuracy</a>' in page
    assert '<a href="u">a</a>,<span class="none">xsf::f</span>' in page
    g = page[page.index('<tbody id="g">') : page.index('<tbody id="h">')]
    assert '<td class="text" data-label="Reference"></td>' in g
    assert g.count("<td") == 8


@pytest.mark.parametrize(
    ("module", "name"), [("accuracy", "BAD_EPS"), ("binary32", "F32_EPS")]
)
def test_shared_constant(module: str, name: str) -> None:
    path = Path(__file__).parent / "accuracy" / f"{module}.py"
    tree = ast.parse(path.read_text())
    (value,) = (
        node.value
        for node in tree.body
        if isinstance(node, ast.AnnAssign)
        and isinstance(node.target, ast.Name)
        and node.target.id == name
    )
    assert value is not None
    assert eval(compile(ast.Expression(value), path, "eval"), {}) == getattr(o, name)
