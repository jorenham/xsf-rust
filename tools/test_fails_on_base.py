"""Tests of `fails_on_base.py` that build nothing, from the repository root:

python3 -m unittest discover -s tools -p 'test_fails*.py'
"""

import contextlib
import io
import os
import subprocess
import unittest
from pathlib import Path
from unittest import mock

import fails_on_base as f
from test_check_loosened_tests import DIFF_CONFIG, Files, Repo

TEST = "tests/xsf/f.rs"
SRC = "src/f.rs"
CODE = "fn f() {}\n"
BEFORE: Files = {TEST: "#[test]\nfn t() {}\n", SRC: CODE}
AFTER: Files = {TEST: "#[test]\nfn t() { f(); }\n", SRC: "fn f() { g() }\n"}


def run(code: int, out: str = "") -> subprocess.CompletedProcess[str]:
    return subprocess.CompletedProcess([], code, out, "")


class FailsOnBase(unittest.TestCase):
    def repo(self, before: Files, after: Files) -> Path:
        repo = Repo(before)
        self.addCleanup(repo.cleanup)
        repo.commit(after)
        return repo.root

    def run_main(
        self, after: Files, *runs: subprocess.CompletedProcess[str], ci: str = ""
    ) -> tuple[int, str]:
        results = iter(runs)

        def cargo(work: str, *_: str) -> subprocess.CompletedProcess[str]:
            # the tests of the PR, with `src/` of the base
            self.assertEqual((Path(work) / SRC).read_text(), CODE)
            self.assertEqual((Path(work) / TEST).read_text(), AFTER[TEST])
            return next(results)

        out = io.StringIO()
        with (
            contextlib.chdir(self.repo(BEFORE, after)),
            contextlib.redirect_stdout(out),
            mock.patch.dict(
                os.environ, {"GITHUB_ACTIONS": ci, "GITHUB_STEP_SUMMARY": ""}
            ),
            mock.patch.object(f, "cargo", cargo),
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
        for key, value in DIFF_CONFIG:
            with self.subTest(key):
                repo = Repo(BEFORE)
                self.addCleanup(repo.cleanup)
                repo.git("config", key, value)
                repo.commit(AFTER)
                with contextlib.chdir(repo.root):
                    self.assertTrue(f.src_changed("HEAD~", "HEAD"))

    def test_runs(self) -> None:
        for runs, status, expected in [
            ([run(101)], 0, "do not compile"),
            ([run(0), run(101, "test xsf::f::t ... FAILED\n")], 0, "- `xsf::f::t`"),
            ([run(0), run(101)], 0, "did not complete"),
            ([run(0), run(0, "test xsf::f::t ... ok\n")], 1, "all tests pass"),
        ]:
            with self.subTest(expected):
                result, out = self.run_main(AFTER, *runs)
                self.assertEqual(result, status)
                self.assertIn(expected, out)

    def test_ci_warning(self) -> None:
        status, out = self.run_main(AFTER, run(0), run(0), ci="true")
        self.assertEqual(status, 0)
        self.assertIn("::warning::", out)

    def test_target_dir(self) -> None:
        with (
            contextlib.chdir(self.repo(BEFORE, AFTER)),
            mock.patch.dict(os.environ, {"CARGO_TARGET_DIR": "t"}),
        ):
            self.assertEqual(f.target_dir(), str(Path.cwd() / "t"))
            with mock.patch.object(f.subprocess, "run") as run:
                f.cargo("w")
            env = run.call_args.kwargs["env"]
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
