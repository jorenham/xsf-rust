"""Tests of `check_style.py`, from the repository root:

python3 -m unittest discover -s tools -p 'test_check*.py'
"""

import os
import subprocess
import tempfile
import unittest
from pathlib import Path

import check_style as c

GUARDED = (
    "fn f(x: f64) -> f64 {\n    if x < 0.0 {\n        return 0.0;\n    }\n    x\n}\n"
)
GUARD = "`f`: use an if/else expression instead of its guard `return`s"
HELPERS = "use `xsref::assert_close` or `assert_cases` (or an `atol` mirror)"
LONG = f"{c.MAX_COLUMNS + 1} columns (at most {c.MAX_COLUMNS})"
ALLCLOSE = "np_assert_allclose!(\n    &[f(1.0)],\n    &[1.0],\n    atol = 1e-15\n);\n"

# file contents by path, where `None` deletes the file
type Files = dict[str, str | bytes | None]


class Style(unittest.TestCase):
    def staged(self, before: Files, after: Files, merging: bool = False) -> list[str]:
        """The findings of `after`, staged on a commit of `before`."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)

        def git(*args: str) -> None:
            subprocess.run(["git", "-C", root, *args], check=True)

        git("init", "-q")
        git("config", "diff.interHunkContext", "1")
        git("config", "diff.suppressBlankEmpty", "true")
        for files in [before, after]:
            for name, content in files.items():
                path = root / name
                path.parent.mkdir(parents=True, exist_ok=True)
                if content is None:
                    path.unlink()
                elif isinstance(content, bytes):
                    path.write_bytes(content)
                else:
                    path.write_text(content)
            git("add", "-A")
            if files is before:
                git(
                    "-c",
                    "user.name=t",
                    "-c",
                    "user.email=t",
                    "commit",
                    "-qm",
                    "c",
                    "--allow-empty",
                )
        if merging:
            # as `git merge` leaves it on a conflict (`update-ref` refuses pseudorefs since Git 2.56)
            head = subprocess.run(
                ["git", "-C", root, "rev-parse", "HEAD"],
                capture_output=True,
                check=True,
            ).stdout
            (root / ".git" / "MERGE_HEAD").write_bytes(head)
        cwd = Path.cwd()
        os.chdir(root)
        try:
            return [
                f"{path}:{i + 1}: {message}"
                for path, lines, added in c.changed_files([])
                for i, message in c.findings(path, lines, added)
            ]
        finally:
            os.chdir(cwd)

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
        before: Files = {"a.rs": "// a\n// π pi\n// b\n"}
        after: Files = {"a.rs": "// c\n// π pi\n// d\n"}
        self.assertEqual(self.staged(before, after), [])

    def test_line_numbers(self) -> None:
        # a blank context line between hunks, and a bare CR in a block comment
        for start in ["// a\n\n", "/* \r */\n// a\n"]:
            with self.subTest(start):
                before: Files = {"a.rs": start + "// b\n"}
                after: Files = {"a.rs": start.replace("a", "c") + "// π pi\n"}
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
            # a brace in a char literal
            (GUARDED.replace("    x\n", "    g(x, '{')\n"), GUARD),
            (ALLCLOSE.replace("atol", "rtol"), HELPERS),
            ("assert!(f::<1>(x).is_nan());", "use `xsref::assert_nan`"),
        ]
        for content, message in cases:
            with self.subTest(content):
                found = self.staged({}, {"tests/a.rs": content + "\n"})
                self.assertEqual(found, [f"tests/a.rs:1: {message}"])

    def test_no_findings(self) -> None:
        cases = [
            "// ἀ ḗ ≤ x² − 1",
            ALLCLOSE,
            "assert!(f(x).is_nan() || x < 0.0);",
            'assert!(f(x) > 0.0, "{} is NaN: {}", x, y.is_nan());',
            "assert!(!f(x).is_nan());",
            "assert!(x.is_nan() == e);",
            # a brace in a string literal, before a `return`
            GUARDED.replace(
                "    x\n", '    let y = 2.0 * x;\n    let s = "}";\n    return y;\n'
            ),
        ]
        for content in cases:
            with self.subTest(content):
                self.assertEqual(self.staged({}, {"tests/a.rs": content + "\n"}), [])

    def test_changed_call_line(self) -> None:
        after: Files = {"tests/a.rs": ALLCLOSE.replace("atol", "rtol")}
        self.assertEqual(
            self.staged({"tests/a.rs": ALLCLOSE}, after), [f"tests/a.rs:1: {HELPERS}"]
        )


if __name__ == "__main__":
    unittest.main()
