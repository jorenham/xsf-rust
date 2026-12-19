import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path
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
            stale_rows.step_warning(base, one),
            f"warning: same changed from 100% to {100 - unit}%",
        )
        self.assertIsNone(stale_rows.step_warning(base, two))
        self.assertIsNone(stale_rows.step_warning(base, base.replace("1e", "2e")))
        self.assertIsNone(stale_rows.step_warning(base, one.replace("1e", "2e")))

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
            stale_rows.step_warning(base, row(1.0e-14, 9.3e-16)),
            "warning: gmean changed from 9.4e-16 to 9.3e-16",
        )
        self.assertEqual(
            stale_rows.step_warning(row(1.0e-14, 9.9e-16), row(1.0e-14, 1.0e-15)),
            "warning: gmean changed from 9.9e-16 to 1.0e-15",
        )
        self.assertIsNone(stale_rows.step_warning(base, row(1.0e-14, 9.2e-16)))
        self.assertIsNone(stale_rows.step_warning(base, row(1.1e-14, 9.4e-16)))
        self.assertIsNone(stale_rows.step_warning(row(1.0e-14, 0), row(1.0e-14, 1.0)))
        self.assertIsNone(
            stale_rows.step_warning(base, row(1.0e-14, 9.3e-16, same="99.9%"))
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
