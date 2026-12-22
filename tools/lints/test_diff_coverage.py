"""Tests of `diff_coverage.py`, from the repository root:

uv run --project tools -m unittest discover -s tools/lints -p 'test_diff*.py'
"""

import asyncio
import contextlib
import io
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import diff_coverage as d
from test_check_loosened_tests import DIFF_CONFIG, Files, make_repo

DIFF = """\
diff --git a/src/a.rs b/src/a.rs
index 1111111..2222222 100644
--- a/src/a.rs
+++ b/src/a.rs
@@ -2,0 +3,6 @@ fn f() {
+    if x < 0.0 {
+        // a comment
+        return g(x);
+    }
+    let y = 1.0;
+    let z = 2.0;
@@ -10 +16 @@ fn f() {
-    old()
+    new()
diff --git a/src/b.rs b/src/b.rs
deleted file mode 100644
--- a/src/b.rs
+++ /dev/null
@@ -1 +0,0 @@
-fn b() {}
"""

LCOV = """\
SF:/repo/src/a.rs
DA:3,0
DA:5,0
DA:7,1
DA:8,0
DA:16,0
DA:16,2
end_of_record
SF:/elsewhere/src/a.rs
DA:7,0
end_of_record
"""


# a test executable with the tests `a`, `b` and `c`, where `b` fails or `c` does not run
EXECUTABLE = """
import os, sys
if "--list" in sys.argv:
    print("a: test\\nb: test\\nc: test")
    sys.exit()
names = sys.argv[sys.argv.index("--exact") + 1 :]
failed = "b" in names and os.environ.get("MODE") == "fail"
passed = len(names) - failed - ("c" in names and os.environ.get("MODE") == "skip")
for name in names:
    print("ran", name)
print(f"test result: {'FAILED' if failed else 'ok'}. {passed} passed; {failed:d} failed; 0 ignored")
sys.exit(101 * failed)
"""


class TestDiffCoverage(unittest.TestCase):
    def test_exit_status(self) -> None:
        repo = make_repo(self, {"src/a.rs": "// comment\n"})
        repo.stage({"src/a.rs": "fn f() {}\n"})
        argv = ["diff_coverage.py", "HEAD"]
        for hits, status, expected in [(0, 1, "found=true"), (1, 0, "found=false")]:
            output = repo.root / f"output-{hits}"
            lcov = f"SF:{repo.root}/src/a.rs\nDA:1,{hits}\n"
            with (
                self.subTest(hits=hits),
                contextlib.chdir(repo.root),
                mock.patch.object(d, "coverage_lcov", return_value=lcov),
                mock.patch.dict(os.environ, GITHUB_ACTIONS="", GITHUB_OUTPUT=""),
                contextlib.redirect_stdout(io.StringIO()) as stdout,
            ):
                self.assertEqual(d.main(argv), status)
                summary = repo.root / f"summary-{hits}"
                os.environ.update(
                    GITHUB_ACTIONS="true",
                    GITHUB_OUTPUT=str(output),
                    GITHUB_STEP_SUMMARY=str(summary),
                )
                self.assertEqual(d.main(argv), 0)
                self.assertEqual(
                    "::warning file=src/a.rs" in stdout.getvalue(), not hits
                )
                self.assertEqual(output.read_text(), expected + "\n")
                self.assertEqual("fn f()" in summary.read_text(), not hits)

    @mock.patch.object(d, "BATCHES", 2)
    def test_run_tests(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp, "tests")
            exe.write_text(f"#!{sys.executable}{EXECUTABLE}")
            exe.chmod(0o755)
            for mode in ["", "fail", "skip"]:
                env = dict(os.environ, MODE=mode)
                stderr = io.StringIO()
                with self.subTest(mode), contextlib.redirect_stderr(stderr):
                    if mode:
                        with self.assertRaises(SystemExit):
                            asyncio.run(d.run_tests([str(exe)], env))
                    else:
                        asyncio.run(d.run_tests([str(exe)], env))
                    ran = sorted(stderr.getvalue().split("\n"))
                    self.assertEqual(
                        [line for line in ran if line.startswith("ran")],
                        ["ran a", "ran b", "ran c"],
                    )

    def test_added_lines(self) -> None:
        added = d.added_lines(DIFF)
        self.assertEqual(list(added["src/a.rs"]), [3, 4, 5, 6, 7, 8, 16])
        self.assertEqual(added["src/a.rs"][5], "        return g(x);")
        self.assertEqual(list(added), ["src/a.rs"])

    def test_line_hits(self) -> None:
        hits = d.line_hits(LCOV, Path("/repo"))
        # the largest count of a line, and no file outside the root
        self.assertEqual(hits["src/a.rs"], {3: 0, 5: 0, 7: 1, 8: 0, 16: 2})
        self.assertEqual(hits[""], {7: 0})

    def test_early_return(self) -> None:
        added = {"src/a.rs": {269: "    return y;", 270: "}", 271: "res"}}
        # A hit in one instantiation, a zero in another, and no fallthrough.
        lcov = (
            "SF:/repo/src/a.rs\nDA:269,4\nDA:270,0\nDA:271,0\nend_of_record\n"
            "SF:/repo/src/a.rs\nDA:269,0\nend_of_record\n"
        )
        hits = d.line_hits(lcov, Path("/repo"))
        self.assertEqual(d.uncovered(added, hits), {"src/a.rs": [[271]]})

    def test_src_hits(self) -> None:
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            d.src_hits(LCOV, Path("/repo"), on_github=False)
            self.assertEqual(stderr.getvalue(), "")
            d.src_hits(LCOV, Path("/other"), on_github=False)
        self.assertIn("no files in src/", stderr.getvalue())

    def added(
        self, before: Files, after: Files, *config: tuple[str, str], staged: bool = True
    ) -> dict[str, dict[int, str]]:
        repo = make_repo(self, before, *config)
        repo.stage(after)
        if not staged:
            repo.git("reset", "-q")
        with contextlib.chdir(repo.root):
            return d.added_lines(d.src_diff("HEAD"))

    def test_src_diff_renames(self) -> None:
        code = "".join(f"fn f{i}() {{}}\n" for i in range(9))
        after: Files = {"src/a.rs": None, "src/b.rs": code + "fn g() {}\n"}
        # only the line added to the moved file
        self.assertEqual(
            self.added({"src/a.rs": code}, after), {"src/b.rs": {10: "fn g() {}"}}
        )

    def test_src_diff_paths(self) -> None:
        # a space before `b/`, a quoted path, and a context line between merged hunks
        paths = ["src/a b/c.rs", 'src/"d".rs']
        before: Files = dict.fromkeys(paths, "a\nb\nc\n")
        after: Files = dict.fromkeys(paths, "A\nb\nC\n")
        config = ("diff.interHunkContext", "1")
        added = self.added(before, after, config, staged=False)
        self.assertEqual(added, {path: {1: "A", 3: "C"} for path in paths})

    def test_src_diff_config(self) -> None:
        # a bare CR, which is not a line break in a diff, and a CRLF
        after = "// a\r+b\nfn f() {}\nfn g() {}\r\n"
        for config in DIFF_CONFIG:
            with self.subTest(config[0]):
                added = self.added(
                    {"src/a.rs": "fn f() {}\n"}, {"src/a.rs": after}, config
                )
                self.assertEqual(added, {"src/a.rs": {1: "// a\r+b", 3: "fn g() {}"}})

    def test_escape(self) -> None:
        self.assertEqual(d.escape("src/a%b,c:d\r\n.rs"), "src/a%25b%2Cc%3Ad%0D%0A.rs")

    def test_uncovered(self) -> None:
        added = d.added_lines(DIFF)
        found = d.uncovered(added, d.line_hits(LCOV, Path("/repo")))
        # the comment does not break a run, the covered line 7 does, line 16 is covered
        self.assertEqual(found, {"src/a.rs": [[3, 5], [8]]})

    def test_unchanged_line_breaks_run(self) -> None:
        added = {"src/a.rs": {1: "a();", 3: "b();"}}
        hits = {"src/a.rs": {1: 0, 3: 0}}
        self.assertEqual(d.uncovered(added, hits), {"src/a.rs": [[1], [3]]})

    def test_no_records(self) -> None:
        added = {"src/c.rs": {1: "// only comments"}}
        self.assertEqual(d.uncovered(added, {}), {})

    def test_report(self) -> None:
        added = d.added_lines(DIFF)
        md = d.report({"src/a.rs": [[3, 5], [8]]}, added)
        self.assertIn("3 added lines in `src/` have zero hits in this run", md[0])
        self.assertIn("    3 |     if x < 0.0 {", md)
        self.assertIn("...", md)
        self.assertIn("    4 |         // a comment", md)


if __name__ == "__main__":
    unittest.main()
