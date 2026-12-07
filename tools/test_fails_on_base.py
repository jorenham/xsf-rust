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
from test_check_loosened_tests import Files, Repo, table

TESTS = """\
xsref::tests! {
    test_f: "f", "d-d", |x| xsf::f(x[0]);
    test_g: "g", "d_d-d",
        |x| xsf::g(x[0], x[1]);
}

fn helper() {
    let s = S { name: "x" };
}

#[test]
#[expect(
    clippy::excessive_precision,
    reason = "r"
)]
fn test_h() {
    helper();
}

proptest! {
    #[test]
    fn symmetric(a in arg()) {
        check(a)?;
    }
}

property!(no_panic, beta(a, b in positive()));
continuous!(
    hyp2f1(a, b, c, x) unless known(a, b, c, x)
);

macro_rules! no_test_of_its_own {
    ($name:ident) => {
        #[test]
        fn $name() {}
    };
}

fn after_macro() {}
"""
PATH = "tests/xsf/f.rs"
SRC = "src/f.rs"


def names(path: str = PATH, text: str = TESTS) -> list[tuple[int, int, str]]:
    return [(first, last, t.name) for first, last, t in f.spans(path, text)]


class Spans(unittest.TestCase):
    def test_full_paths(self) -> None:
        text = "pub(crate) mod inner {\n    #[test]\n    fn t() {}\n} // inner\n\n#[test]\nfn t() {}\n"
        self.assertEqual(
            names("tests/xsf/mod.rs", text), [(2, 3, "xsf::inner::t"), (6, 7, "xsf::t")]
        )

    def test_spans(self) -> None:
        self.assertEqual(
            names(),
            [
                (2, 2, "xsf::f::test_f"),
                (3, 4, "xsf::f::test_g"),
                (11, 18, "xsf::f::test_h"),
                (21, 24, "xsf::f::symmetric"),
                (27, 27, "xsf::f::beta"),
                (28, 30, "xsf::f::hyp2f1"),
            ],
        )

    def test_top_level_test(self) -> None:
        self.assertEqual(names("tests/main.rs", "#[test]\nfn t() {}\n"), [(1, 2, "t")])


class Changes(unittest.TestCase):
    def repo(self, before: Files, after: Files) -> Path:
        repo = Repo(before)
        self.addCleanup(repo.cleanup)
        repo.commit(after)
        return repo.root

    def run_main(self, before: Files, after: Files) -> tuple[int, str]:
        out = io.StringIO()
        with (
            contextlib.chdir(self.repo(before, after)),
            contextlib.redirect_stdout(out),
        ):
            status = f.main(["", "HEAD~", "HEAD"])
        return status, out.getvalue()

    def changed(self, before: Files, after: Files) -> list[str]:
        with contextlib.chdir(self.repo(before, after)):
            return [t.name.rsplit("::")[-1] for t in f.changed_tests("HEAD~", "HEAD")]

    def test_changed_lines(self) -> None:
        after = TESTS.replace("check(a)?;", "check(a)?;\n        check(-a)?;")
        after = after.replace("x[0]);\n    test_g", "-x[0]);\n    test_g")
        self.assertEqual(
            self.changed({PATH: TESTS}, {PATH: after}),
            ["test_f", "symmetric"],
        )

    def test_removed_lines(self) -> None:
        after = TESTS.replace("\n        check(a)?;", "")
        self.assertEqual(self.changed({PATH: TESTS}, {PATH: after}), ["symmetric"])

    def test_helper_change_selects_nothing(self) -> None:
        after = TESTS.replace('name: "x"', 'name: "y"')
        self.assertEqual(self.changed({PATH: TESTS}, {PATH: after}), [])

    def test_changed_table(self) -> None:
        old = table([(1.0, 2.0, 1e-15, 0.0)])
        new = table([(1.0, 2.0, 1e-15, 0.0), (2.0, 3.0, 1e-15, 0.0)])
        bin_g = "tests/data/xsref/g/d_d-d.bin"
        self.assertEqual(
            self.changed({PATH: TESTS, bin_g: old}, {bin_g: new}), ["test_g"]
        )

    def test_src_changed(self) -> None:
        code = "#[cfg(test)]\nfn t() {}\n\nfn f() {}\n"
        for after, expected in [
            ("// c\n" + code + "\n", False),
            (code.replace("f() {}", "f() { g() }"), True),
        ]:
            with (
                self.subTest(after),
                contextlib.chdir(self.repo({SRC: code}, {SRC: after})),
            ):
                self.assertEqual(f.src_changed("HEAD~", "HEAD"), expected)

    def test_build_and_launch_failures(self) -> None:
        ok = subprocess.CompletedProcess([], 0, "", "")
        failed = subprocess.CompletedProcess([], 1, "", "")
        name = "xsf::f::symmetric"
        listed = subprocess.CompletedProcess([], 0, f"{name}: test\n", "")
        listing_failed = subprocess.CompletedProcess([], 7, f"{name}: test\n", "")
        nested = subprocess.CompletedProcess(
            [], 0, "xsf::f::inner::symmetric: test\n", ""
        )
        passed = subprocess.CompletedProcess([], 0, f"test {name} ... ok\n", "")
        test = f.Test(PATH, 21, name)
        for results, verdict in [
            ([failed], "does not compile"),
            ([ok, failed], "inconclusive"),
            ([ok, listing_failed, passed], "inconclusive"),
            ([ok, nested, passed], "inconclusive"),
            ([ok, listed, failed], "inconclusive"),
            ([ok, listed, passed], "passes on base"),
        ]:
            with (
                self.subTest(results),
                contextlib.chdir(self.repo({SRC: "fn f() {}\n"}, {PATH: TESTS})),
                contextlib.redirect_stdout(io.StringIO()),
                mock.patch.object(f, "cargo", side_effect=results),
            ):
                self.assertEqual(
                    f.run_on_base("HEAD~", "HEAD", [test]), {test: verdict}
                )

    def test_target_dir(self) -> None:
        with (
            contextlib.chdir(self.repo({SRC: ""}, {SRC: "x"})),
            mock.patch.dict(os.environ, {"CARGO_TARGET_DIR": "t"}),
        ):
            self.assertEqual(f.target_dir(), str(Path.cwd() / "t"))

    def test_skip_without_src_change(self) -> None:
        after = TESTS.replace("check(a)?;", "check(-a)?;")
        status, out = self.run_main({PATH: TESTS, SRC: "fn f() {}\n"}, {PATH: after})
        self.assertEqual(status, 0)
        self.assertIn("nothing to run", out)

    def test_skip_without_test_change(self) -> None:
        status, out = self.run_main(
            {PATH: TESTS, SRC: "fn f() {}\n"}, {SRC: "fn f() { g() }\n"}
        )
        self.assertEqual(status, 0)
        self.assertIn("nothing to run", out)


if __name__ == "__main__":
    unittest.main()
