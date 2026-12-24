"""Tests of `fails_on_base.py` that build nothing, from the repository root:

uv run --project tools -m unittest discover -s tools/lints -p 'test_fails*.py'
"""

import contextlib
import io
import os
import unittest
from pathlib import Path
from unittest import mock

import fails_on_base as f
from test_check_loosened_tests import DIFF_CONFIG, Files, make_repo

TEST = "tests/xsf/f.rs"
SRC = "src/f.rs"
CODE = "fn f() {}\n"
BEFORE: Files = {TEST: "#[test]\nfn t() {}\n", SRC: CODE}
AFTER: Files = {TEST: "#[test]\nfn t() { f(); }\n", SRC: "fn f() { g() }\n"}


class FailsOnBase(unittest.TestCase):
    def repo(self, before: Files, after: Files, *config: tuple[str, str]) -> Path:
        repo = make_repo(self, before, *config)
        repo.commit(after)
        return repo.root

    def run_main(
        self, after: Files, tests: str | None = None, ci: str = ""
    ) -> tuple[int, str]:
        """The status and output of `main`, with a shell script as the test executable"""

        def build_tests(work: str, *_: object) -> str | None:
            # the tests of the PR, with `src/` of the base
            self.assertEqual((Path(work) / SRC).read_text(), CODE)
            self.assertEqual((Path(work) / TEST).read_text(), AFTER[TEST])
            if tests is None:
                return None
            exe = Path(work) / "tests.sh"
            exe.write_text(f"#!/bin/sh\n{tests}\n")
            exe.chmod(0o755)
            return str(exe)

        out = io.StringIO()
        with (
            contextlib.chdir(self.repo(BEFORE, after)),
            contextlib.redirect_stdout(out),
            mock.patch.dict(
                os.environ, {"GITHUB_ACTIONS": ci, "GITHUB_STEP_SUMMARY": ""}
            ),
            mock.patch.object(f, "build_tests", build_tests),
        ):
            status = f.main(["", "HEAD~", "HEAD"])
        return status, out.getvalue()

    def test_src_changed(self) -> None:
        for after, expected in [
            (f"// c\n{CODE}\n", False),
            (AFTER[SRC], True),
        ]:
            with (
                self.subTest(after),
                contextlib.chdir(self.repo(BEFORE, {SRC: after})),
            ):
                self.assertEqual(f.src_changed("HEAD~", "HEAD"), expected)

    def test_src_changed_diff_config(self) -> None:
        for config in DIFF_CONFIG:
            with (
                self.subTest(config[0]),
                contextlib.chdir(self.repo(BEFORE, AFTER, config)),
            ):
                self.assertTrue(f.src_changed("HEAD~", "HEAD"))

    def test_runs(self) -> None:
        for tests, status, expected in [
            (None, 0, "do not compile"),
            ("echo test xsf::f::t ... FAILED; exit 101", 0, "- `xsf::f::t`"),
            ("exit 101", 0, "did not complete"),
            ("echo test xsf::f::t ... ok", 1, "all tests pass"),
        ]:
            with self.subTest(expected):
                result, out = self.run_main(AFTER, tests)
                self.assertEqual(result, status)
                self.assertIn(expected, out)

    def test_ci_warning(self) -> None:
        status, out = self.run_main(AFTER, "true", ci="true")
        self.assertEqual(status, 0)
        self.assertIn("::warning::", out)

    def test_target_dir(self) -> None:
        with (
            contextlib.chdir(self.repo(BEFORE, AFTER)),
            mock.patch.dict(os.environ, {"CARGO_TARGET_DIR": "t"}),
        ):
            self.assertEqual(f.target_dir(), str(Path.cwd() / "t"))
            with mock.patch.object(f, "build_tests", return_value=None) as build:
                f.run_on_base("HEAD~", "HEAD")
            *_, env = build.call_args.args
            target = str(Path.cwd() / "t" / "fails-on-base")
            self.assertEqual(env["CARGO_TARGET_DIR"], target)
            self.assertEqual(env["CARGO_BUILD_BUILD_DIR"], target)

    def test_skip(self) -> None:
        skips: list[Files] = [{TEST: AFTER[TEST]}, {SRC: AFTER[SRC]}]
        for after in skips:
            with self.subTest(after):
                status, out = self.run_main(after)
                self.assertEqual(status, 0)
                self.assertIn("nothing to run", out)


if __name__ == "__main__":
    unittest.main()
