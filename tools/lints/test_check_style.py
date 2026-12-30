"""Tests of `check_style.py`, from the repository root:

uv run --project tools -m unittest discover -s tools/lints -p 'test_check*.py'
"""

import contextlib
import unittest

import check_style as c
from test_check_loosened_tests import Files, make_repo

GUARDED = (
    "fn f(x: f64) -> f64 {\n    if x < 0.0 {\n        return 0.0;\n    }\n    x\n}\n"
)
GUARD = "`f`: use an if/else expression instead of its guard `return`s"
WRAP = "wraps early: 'b' from the next line fits"
LONG = f"{c.MAX_COLUMNS + 1} columns (at most {c.MAX_COLUMNS})"
TEST = "tests/a.rs"


def findings(content: str) -> list[str]:
    """The findings of a new test file of the lines of `content`"""
    lines = (content + "\n").split("\n")
    found = c.findings(TEST, lines, set(range(len(lines))))
    return [f"{TEST}:{i + 1}: {message}" for i, message in found]


class Style(unittest.TestCase):
    def staged(self, before: Files, after: Files, merging: bool = False) -> list[str]:
        """The findings of `after`, staged on a commit of `before`."""
        repo = make_repo(
            self,
            before,
            ("diff.interHunkContext", "1"),
            ("diff.suppressBlankEmpty", "true"),
        )
        repo.stage(after)
        if merging:
            # as `git merge` leaves it on a conflict (`update-ref` refuses pseudorefs since Git 2.56)
            (repo.root / ".git" / "MERGE_HEAD").write_text(
                repo.git("rev-parse", "HEAD")
            )
        with contextlib.chdir(repo.root):
            return [
                f"{path}:{i + 1}: {message}"
                for path, lines, added in c.changed_files([])
                for i, message in c.findings(path, lines, added)
            ]

    def test_files(self) -> None:
        before: Files = {"a.rs": "// a\n", "b.rs": "", "c d.rs": "", "old.rs": GUARDED}
        after: Files = {
            "a.rs": None,
            "b.rs": "fn empty() {}\n",
            "c d.rs": GUARDED,
            # a rename, and a new file under the old path
            "old.rs": None,
            "new.rs": GUARDED + "// “x”\n",
            "old.rs/a.rs": "\n" * 9 + "// eps = ε\n",
            "binary.rs": b"\xff\x00\n// \xcf\x80 pi\n",
        }
        self.assertEqual(
            self.staged(before, after),
            [
                f"c d.rs:1: {GUARD}",
                "new.rs:7: not ASCII, Greek or math: '“' (U+201C) '”' (U+201D)",
                "old.rs/a.rs:10: both ε and 'eps'",
            ],
        )

    def test_unchanged_context(self) -> None:
        before: Files = {"a.rs": "// - a\n// - π pi\n// - b\n"}
        after: Files = {"a.rs": "// - c\n// - π pi\n// - d\n"}
        self.assertEqual(self.staged(before, after), [])

    def test_wrap_before_added_line(self) -> None:
        self.assertEqual(
            self.staged({"a.rs": "// a\n"}, {"a.rs": "// a\n// b\n"}),
            [f"a.rs:1: {WRAP}"],
        )

    def test_line_numbers(self) -> None:
        # a blank context line between hunks, and a bare CR in a block comment
        for start in ["// a\n\n", "/* \r */\n// - a\n"]:
            with self.subTest(start):
                before: Files = {"a.rs": start + "// b\n"}
                after: Files = {"a.rs": start.replace("a", "c") + "// - π pi\n"}
                self.assertEqual(
                    self.staged(before, after), ["a.rs:3: both π and 'pi'"]
                )

    def test_merge(self) -> None:
        self.assertEqual(self.staged({}, {"a.rs": GUARDED}, merging=True), [])

    def test_findings(self) -> None:
        cases = [
            ("// " + "x" * (c.MAX_COLUMNS - 2), LONG),
            ("// “x”", "not ASCII, Greek or math: '“' (U+201C) '”' (U+201D)"),
            ("// eps = ε", "both ε and 'eps'"),
            ("/// $a \\, b$", "Markdown drops the backslash of `\\,`: double it"),
            ("//! $\\sin\\!x$", "Markdown drops the backslash of `\\!`: double it"),
            # a brace in a char literal
            (GUARDED.replace("    x\n", "    g(x, '{')\n"), GUARD),
            ("assert!(f::<1>(x).is_nan());", "use `xsref::assert_nan`"),
            ("// a\n// b", WRAP),
            ("// a\n// >= b", "wraps early: '>=' from the next line fits"),
            ("// a\n// `b + c`, d", "wraps early: '`b + c`,' from the next line fits"),
        ]
        for content, message in cases:
            with self.subTest(content):
                self.assertEqual(findings(content), [f"{TEST}:1: {message}"])
        # display math that opens and closes on one line
        wrap = "wraps early: 'c' from the next line fits"
        self.assertEqual(findings("/// $$a$$.\n/// b\n/// c"), [f"{TEST}:2: {wrap}"])

    def test_no_findings(self) -> None:
        cases = [
            "// ἀ ḗ ≤ x² − 1",
            "/// $a \\\\, b \\\\; c$ `\\,`",
            "// $a \\, b$",
            "assert!(f(x).is_nan() || x < 0.0);",
            'assert!(f(x) > 0.0, "{} is NaN: {}", x, y.is_nan());',
            "assert!(!f(x).is_nan());",
            "assert!(x.is_nan() == e);",
            "// " + "x" * (c.MAX_COLUMNS - 3) + "\n// b",
            # units of 7 characters that don't fit
            *(
                "// " + "x" * (c.MAX_COLUMNS - 10) + f"\n// {unit} b"
                for unit in ["`b + c`", "$b + c$", "b <= cd", "f(b, c)", "DLMF 10"]
            ),
            # the next line does not continue the paragraph
            "// a\n/// b",
            "// a\n//\n// b",
            "// a:\n// - b",
            "// a\n//     b",
            "/// a\n/// [b]: https://b.org",
            "/// $$\n/// a\n/// b\n/// $$",
            "/// ```\n/// a\n/// b\n/// ```",
            "/// ## a\n/// b",
            "/// a\n/// ===",
            "/// |a|b|\n/// |-|-|",
            "/// > a\n/// > b",
            "// >>> a\n// b",
            "/// a  \n/// b",
            # a brace in a string literal, before a `return`
            GUARDED.replace(
                "    x\n", '    let y = 2.0 * x;\n    let s = "}";\n    return y;\n'
            ),
        ]
        for content in cases:
            with self.subTest(content):
                self.assertEqual(findings(content), [])

    def test_changed_call_line(self) -> None:
        before = 'assert!(\n    f(1.0).is_finite(),\n    "1.0"\n);\n'
        after = before.replace("is_finite", "is_nan")
        self.assertEqual(
            self.staged({TEST: before}, {TEST: after}),
            [f"{TEST}:1: use `xsref::assert_nan`"],
        )


if __name__ == "__main__":
    unittest.main()
