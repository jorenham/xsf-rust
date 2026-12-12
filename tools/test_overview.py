"""Fixtures for the checked-in report formats and the rustdoc index."""

import math
import tempfile
import unittest
from pathlib import Path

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
<tr><td><code>f[0]</code><sup>*†</sup></td><td>x &lt; 1<br>y</td><td align="right" nowrap>1,000</td><td align="right" nowrap>❗<samp>∞ (3)</samp></td><td align="right" nowrap><b><samp>0</samp></b></td><td align="right" nowrap><samp>2.0e-12</samp></td><td align="right" nowrap><samp>1.0e-13</samp></td><td align="right" nowrap>85.0%</td></tr>
</tbody>
</table>
<sup>*</sup> Some other note.
<sup>†</sup> The second column is SciPy.
## Method
"""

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


class TestOverview(unittest.TestCase):
    def fixture(self, text: str) -> Path:
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        path = Path(folder.name) / "fixture"
        path.write_text(text)
        return path

    def test_functions(self) -> None:
        path = self.fixture("""\
| SciPy | `crate` |
| ----- | ----- |
| [`x`](https://example.org/x) | `a`, `b` |
| [`y`](https://example.org/y) | `b` |
| [`z`](https://example.org/z) | |
| | `c` |
| | `m!` |
""")
        links = o.functions(path)
        self.assertEqual(set(links), {"a", "b", "c"})
        self.assertEqual(links["a"], ['<a href="https://example.org/x">x</a>'])
        self.assertEqual(len(links["b"]), 2)
        self.assertEqual(links["c"], [])

    def test_functions_backend_column(self) -> None:
        path = self.fixture("""\
| SciPy | `crate` | SciPy backend |
| ----- | ----- | ----- |
| [`x`](https://example.org/x) | `a` | Cephes |
| | `c` | |
""")
        links = o.functions(path)
        self.assertEqual(
            links, {"a": ['<a href="https://example.org/x">x</a>'], "c": []}
        )

    def test_rustdoc(self) -> None:
        path = self.fixture(
            '<a href="fn.other.html">other</a><h2 id="functions">Functions</h2>'
            '<dl class="item-table"><dt><a class="fn" href="fn.a_b.html">'
            "a_<wbr>b</a></dt><dd>A <code>value</code> &lt; 1</dd></dl>"
        )
        self.assertEqual(o.rustdoc(path), {"a_b": "A value &lt; 1"})

    def test_accuracy(self) -> None:
        (row,) = o.accuracy(o.Source(self.fixture(ACCURACY)))["f"]
        self.assertEqual(row.values, [math.inf, 0, 2e-12, 1e-13])
        for cell in ("f[0]", "x &lt; 1<br>y", "1,000", "∞ (3)", "SciPy", "85.0%"):
            self.assertIn(cell, row.html)

    def test_f32_without_std_cells(self) -> None:
        text = (
            ACCURACY.replace("SciPy", "NumPy")
            .replace(
                '<th rowspan="2">same', '<th colspan="2">std</th><th rowspan="2">same'
            )
            .replace("<tr><th>peak", "<tr><th>peak</th><th>gmean</th><th>peak")
            .replace("</code>", "</code> (f32)")
        )
        (row,) = o.accuracy(o.Source(self.fixture(text)))["f"]
        self.assertIn("f[0] (f32)", row.html)
        self.assertIn("NumPy", row.html)
        self.assertIn("85.0%", row.html)

    def test_performance(self) -> None:
        timing = o.performance(o.Source(self.fixture(PERFORMANCE)))
        self.assertEqual(len(timing["f"]), 3)
        html = timing["f"][0].html
        for cell in ("f.0#c", "|z|", "23.0", "2,300", "SciPy/NumPy", "0.0001"):
            self.assertIn(cell, html)
        ratio = o.aggregate(timing["f"], 0)
        assert ratio is not None
        self.assertAlmostEqual(ratio, 0.2)
        self.assertIsNone(o.aggregate(timing["g"], 0))

    def test_aggregate(self) -> None:
        rows = [o.Row("", [7, 4, None, 0]), o.Row("", [5, 1, None, 3])]
        self.assertEqual(o.aggregate(rows, 0, peak=True), 7)
        self.assertEqual(o.aggregate(rows, 1), 2)
        self.assertIsNone(o.aggregate(rows, 2, peak=True))
        self.assertEqual(o.aggregate(rows, 3), 0)
        self.assertIsNone(o.aggregate([], 0))

    def test_blank_cells(self) -> None:
        self.assertIn("<td></td>" * 6, o.function("f", ".", "summary", [], [], []))

    def test_aliases(self) -> None:
        root = self.fixture(
            '#[doc(alias = "p", alias = "q")]\n#[doc(alias = "r")]\n#[inline]\npub fn f() {}\n'
            '#[doc(alias = "q")]\npub fn g() {}\n'
        ).parent
        (root / "fixture").rename(root / "lib.rs")
        self.assertEqual(o.aliases(root), {"p": "f", "r": "f"})

    def test_marks(self) -> None:
        self.assertIn("❗", o.cell(o.BAD))
        self.assertIn("❗∞", o.cell(math.inf))
        self.assertIn("⚡", o.cell(o.FAST, ratio=True))
        self.assertIn("❗", o.cell(o.SLOW, ratio=True))

    def test_versions(self) -> None:
        path = self.fixture(
            "xsf-rust 1.0.0-dev (commit [`abc`](https://example.org/abc))\n"
            "## Method\nSciPy `2.0.0`"
        )
        text = o.versions(o.Source(path), "xsf-rust", "SciPy")
        self.assertIn('<a href="https://example.org/abc">abc</a>', text)
        self.assertIn("xsf-rust 1.0.0-dev · SciPy 2.0.0", text)

    def test_bad_rows(self) -> None:
        with self.assertRaisesRegex(ValueError, "fixture:9:"):
            o.accuracy(o.Source(self.fixture(ACCURACY.replace("85.0%", "bad"))))
        with self.assertRaisesRegex(ValueError, "fixture:9:"):
            o.accuracy(o.Source(self.fixture(ACCURACY.replace("*†", "§"))))
        with self.assertRaisesRegex(ValueError, "fixture:6:"):
            o.performance(o.Source(self.fixture(PERFORMANCE.replace("❗4.00x", "?"))))
