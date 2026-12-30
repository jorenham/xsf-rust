import math
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path
from typing import override
from unittest import mock

import specs
import stale_rows

import accuracy

BASE = Path("base")
HEAD = Path("head")
PAGE = """\
<table>
<tr><td><code>logit</code></td><td>p ∈ [0, 1]</td><td>10,000</td></tr>
<tr><td><code>logit</code> (f32)<sup>*†</sup></td><td>p ∈ [0, 1]</td><td>2,000</td></tr>
</table>
"""


def dump(peak: float, mean: float) -> list[complex]:
    """Outputs for cbrt(1), cbrt(8), cbrt(27) with the requested peak and geometric mean."""
    return [1 + peak, 2 * (1 + mean), 3 * (1 + mean**2 / peak)]


class TestWobble(unittest.TestCase):
    job: accuracy.Job
    refs: list[accuracy.Ref | str]
    shim: Path
    build: mock.Mock
    run_dump: mock.Mock

    @override
    def setUp(self) -> None:
        self.job = accuracy.Job(specs.BY_NAME["cbrt"], 0, [(1.0,), (8.0,), (27.0,)])
        self.refs = [["1", None], ["2", None], ["3", None]]
        self.shim = Path(self.enterContext(tempfile.TemporaryDirectory())) / "shim.so"
        self.enterContext(
            mock.patch.object(
                stale_rows.platform, "libc_ver", return_value=("glibc", "")
            )
        )
        self.build = self.enterContext(
            mock.patch.object(stale_rows.libm_wobble, "build_shim")
        )
        self.run_dump = self.enterContext(mock.patch.object(accuracy, "run"))

    def render(self, ys: list[complex]) -> str:
        outputs = {"rust": ys, "cpp": dump(0.01, 0.01)}
        results = accuracy.results([self.job], outputs, [self.refs])
        versions = dict.fromkeys(
            ["crate", "rustc", "gxx", "mpmath", "platform"], "test"
        )
        [(_, row)] = stale_rows.rows(accuracy.render(results, versions)).values()
        return row

    def check(
        self, base: str, head: str, page: str, budget: float = stale_rows.REPLAY_BUDGET
    ) -> str | None:
        return stale_rows.wobble_warning(
            base,
            head,
            page,
            self.job,
            self.refs,
            [BASE, HEAD],
            self.shim,
            time.monotonic() + budget,
        )

    def test_skip_replay(self) -> None:
        base = self.render(dump(0.10, 0.10))
        head = self.render(dump(0.19, 0.11))
        for other in (
            self.render([math.inf, 2.0, 3.0]),
            self.render([1.0, 2.0, 3.0]),
            head.replace("0.0%", "0.1%"),
            head.replace(">3</td>", ">2</td>"),
            head.replace("</samp>", "</samp><br>↓1", 1),
            head.replace("1.0e-02", "1.1e-02"),
        ):
            self.assertNotEqual(other, head)
            self.assertIsNone(self.check(base, other, head))
        self.assertIsNone(self.check(base, head, self.render([math.nan, 2.0, 3.0])))
        self.assertIsNone(self.check(base, head, head, budget=0))
        self.build.assert_not_called()
        self.run_dump.assert_not_called()

    def test_wobble_warning(self) -> None:
        base = self.render(dump(0.10, 0.10))
        head = self.render(dump(0.19, 0.11))
        page = self.render(dump(0.15, 0.12))
        # Only the last base replay rounds to 0.19. The saved peak of 0.15
        # needs the native head, and the new mean of 0.11 needs the native base.
        runs = [dump(x, x) for x in (0.13, 0.14, 0.186, 0.14, 0.13, 0.12)]
        self.run_dump.side_effect = runs
        self.assertEqual(
            self.check(base, head, page),
            "warning: peak/gmean changed from 1.0e-1/1.0e-1 to 1.9e-1/1.1e-1 "
            "within libm rounding ranges",
        )
        self.build.assert_called_once_with(str(self.shim))
        env = ["env", f"LD_PRELOAD={self.shim}"]
        lines = accuracy.calls([self.job])
        self.assertEqual(
            self.run_dump.call_args_list,
            [
                mock.call([*env, f"LIBM_WOBBLE={mode}", exe, "xsf"], lines)
                for exe in ("base", "head")
                for mode in ("up", "down", "1")
            ],
        )
        for new, saved in (
            (self.render(dump(0.20, 0.11)), page),  # new peak outside base
            (self.render(dump(0.19, 0.09)), page),  # new mean outside base
            (head, self.render(dump(0.15, 0.10))),  # saved mean outside head
        ):
            self.run_dump.side_effect = runs
            self.assertIsNone(self.check(base, new, saved))
        for bad in ([math.nan, 2.0, 3.0], [1.0, 2.0, 3.0], accuracy.Timeout()):
            self.run_dump.side_effect = [*runs[:-1], bad]
            self.assertIsNone(self.check(base, head, page))

    def test_regressions(self) -> None:
        base = self.render(dump(0.10, 0.10))
        page = self.render(dump(0.12, 0.12))
        base_runs = [dump(x, x) for x in (0.12, 0.14, 0.16)]
        for reason, heads in (
            ("worse in every mode", [dump(x, x) for x in (0.12, 0.14, 0.16, 0.18)]),
            ("catastrophic peak", [dump(x, 0.12) for x in (0.12, 0.13, 0.12, 1e10)]),
        ):
            with self.subTest(reason):
                self.run_dump.side_effect = [*base_runs, *heads[1:]]
                self.assertIsNone(self.check(base, self.render(heads[0]), page))

    def test_paired_losses_within_range(self) -> None:
        # The replays tie. Only the native peak or mean worsens, within both ranges.
        runs = [dump(x, x) for x in (0.12, 0.14, 0.16)]
        head = self.render(dump(0.14, 0.12))
        for native in (dump(0.12, 0.12), dump(0.14, 0.10)):
            self.run_dump.side_effect = runs * 2
            self.assertIsNone(self.check(self.render(native), head, head))
            # Swapping two modes gives a paired improvement with the same ranges.
            self.run_dump.side_effect = [*runs, runs[1], runs[0], runs[2]]
            self.assertIsNotNone(self.check(self.render(native), head, head))


class TestStaleRows(unittest.TestCase):
    def test_rows(self) -> None:
        f32 = specs.BY_NAME["logit#f32"]
        self.assertEqual(
            stale_rows.rows(PAGE),
            {
                ("<code>logit</code>", "p ∈ [0, 1]"): (
                    2,
                    "<tr><td><code>logit</code></td><td>p ∈ [0, 1]</td><td>10,000</td></tr>",
                ),
                (accuracy.label(f32), "p ∈ [0, 1]"): (
                    3,
                    "<tr><td><code>logit</code> (f32)</td><td>p ∈ [0, 1]</td><td>2,000</td></tr>",
                ),
            },
        )

    def test_peak_count(self) -> None:
        page = PAGE.replace("2,000", "2,000</td><td><samp>0</samp><br>↓1")
        self.assertIn(
            "<br>↓1",
            stale_rows.rows(page)[("<code>logit</code> (f32)", "p ∈ [0, 1]")][1],
        )

    def test_same_warning(self) -> None:
        unit = 10**-accuracy.SAME_DIGITS
        base = "<tr><td>1e-16</td><td>100%</td></tr>"
        one = base.replace("100%", f"{100 - unit}%")
        two = base.replace("100%", f"{100 - 2 * unit}%")
        self.assertEqual(
            stale_rows.step_warning(base, one, base),
            f"warning: same changed from 100% to {100 - unit}%",
        )
        self.assertIsNone(stale_rows.step_warning(base, two, base))
        # a change up to the distance to the checked-in share
        self.assertIsNotNone(stale_rows.step_warning(base, two, two))
        self.assertIsNone(stale_rows.step_warning(base, two, one))
        self.assertIsNone(stale_rows.step_warning(base, base.replace("1e", "2e"), base))
        self.assertIsNone(stale_rows.step_warning(base, one.replace("1e", "2e"), base))
        self.assertEqual(
            stale_rows.step_warning(
                base.replace("100%", "0.1%"), base.replace("100%", "0.0%"), base
            ),
            "warning: same changed from 0.1% to 0.0%",
        )
        self.assertEqual(stale_rows.changes(base, one), f"100% to {100 - unit}%")

    def test_gmean_warning(self) -> None:
        def row(peak: float, gmean: float, same: str = "100%") -> str:
            errs = [
                accuracy.fmt(x) for x in [peak, gmean, 1.0e-13, 1.0e-13]
            ]  # xsf-rust, xsf
            page = accuracy.table(
                ["xsf-rust", "xsf"], [["f", "x", "1,000", *errs, same]]
            )
            return next(
                line for line in page.splitlines() if line.startswith("<tr><td>f")
            )

        base = row(1.0e-14, 9.4e-16)
        self.assertEqual(
            stale_rows.step_warning(base, row(1.0e-14, 9.3e-16), base),
            "warning: gmean changed from 9.4e-16 to 9.3e-16",
        )
        self.assertEqual(
            stale_rows.step_warning(row(1.0e-14, 9.9e-16), row(1.0e-14, 1.0e-15), base),
            "warning: gmean changed from 9.9e-16 to 1.0e-15",
        )
        self.assertIsNone(stale_rows.step_warning(base, row(1.0e-14, 9.2e-16), base))
        self.assertIsNone(stale_rows.step_warning(base, row(1.1e-14, 9.4e-16), base))
        self.assertIsNone(
            stale_rows.step_warning(row(1.0e-14, 0), row(1.0e-14, 1.0), base)
        )
        self.assertIsNone(
            stale_rows.step_warning(base, row(1.0e-14, 9.3e-16, same="99.9%"), base)
        )

    def test_duplicate_key(self) -> None:
        with self.assertRaisesRegex(ValueError, "duplicate row .*lines 2 and 3"):
            stale_rows.rows(PAGE.replace(" (f32)", ""))
        self.assertEqual(
            len(stale_rows.rows(PAGE.replace(" (f32)", ""), unique=False)), 1
        )

    def test_specs_mismatch(self) -> None:
        with (
            mock.patch.object(sys, "argv", ["stale_rows", "--head", "old"]),
            mock.patch.object(subprocess, "check_output", return_value="old specs"),
            self.assertRaisesRegex(SystemExit, "specs.py at --head old differs"),
        ):
            stale_rows.main()

    def test_changed(self) -> None:
        out = "0.0\n" * specs.BY_NAME["erf"].domains[0].n
        with mock.patch.object(
            accuracy, "feed", side_effect=[out, "-" + out, out, out]
        ):
            self.assertTrue(stale_rows.changed("erf", 0, [BASE, HEAD]))
            self.assertFalse(stale_rows.changed("erf", 0, [BASE, BASE]))
        error = subprocess.CalledProcessError(2, "dump")
        with (
            mock.patch.object(accuracy, "feed", side_effect=error),
            self.assertRaises(subprocess.CalledProcessError),
        ):
            stale_rows.changed("erf", 0, [BASE, HEAD])

    def test_wrong_count(self) -> None:
        n = specs.BY_NAME["erf"].domains[0].n
        with (
            mock.patch.object(accuracy, "feed", side_effect=["0\n" * n, ""]),
            self.assertRaisesRegex(
                ValueError, rf"head .*erf .*expected {n} results, got 0"
            ),
        ):
            stale_rows.changed("erf", 0, [BASE, HEAD])

    def test_page_only(self) -> None:
        page = stale_rows.read_file(None, stale_rows.PAGE)
        renamed = page.replace("<code>logit</code>", "<code>removed</code>")
        # (removing a duplicate row of the base passes)
        row = next(line for line in page.splitlines() if stale_rows.ROW.match(line))
        duplicated = page.replace(row, f"{row}\n{row}", 1)
        with (
            mock.patch.object(sys, "argv", ["stale_rows"]),
            mock.patch.object(
                stale_rows.domain_diff, "affected_names", return_value=set()
            ),
            mock.patch.object(
                stale_rows, "read_file", side_effect=[duplicated, page, page, renamed]
            ),
            mock.patch.object(stale_rows.fuzz_diff, "program") as build,
        ):
            stale_rows.main()
            with self.assertRaises(SystemExit) as failure:
                stale_rows.main()
            self.assertEqual(failure.exception.code, 1)
            build.assert_not_called()

    def test_precision(self) -> None:
        job = accuracy.make_job(specs.BY_NAME["cbrt"], 0, 1)
        with accuracy.mp.workdps(15):
            [result] = accuracy.results(
                [job], {"rust": [1.0]}, [[["1.0000000000000001", None]]]
            )
        stats = result.stats["rust"]
        assert stats is not None
        self.assertEqual(accuracy.fmt(stats[0]), accuracy.fmt(1e-16))

    def test_deadline(self) -> None:
        # a computation past the deadline stops, but cached references still count
        job = accuracy.Job(specs.BY_NAME["cbrt"], 0, [(8.0,)])
        with (
            tempfile.TemporaryDirectory() as tmp,
            mock.patch.object(accuracy, "CACHE", Path(tmp)),
        ):
            with mock.patch.object(accuracy.multiprocessing, "Pool") as pool:
                with self.assertRaises(TimeoutError):
                    accuracy.compute_refs([job], True, 1, time.monotonic())
                pool.assert_not_called()
            refs = accuracy.compute_refs(
                [job], True, 1, time.monotonic() + stale_rows.BUDGET
            )
            self.assertEqual(
                accuracy.compute_refs([job], True, 1, time.monotonic()), refs
            )


if __name__ == "__main__":
    unittest.main()
