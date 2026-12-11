import math
import tempfile
import time
import unittest
from pathlib import Path
from unittest import mock

import fuzz_diff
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

    def test_changed(self) -> None:
        # the last result differs in the sign of a zero
        def evaluate(exe: Path, lines: list[fuzz_diff.Line]) -> list[fuzz_diff.Value]:
            values: list[fuzz_diff.Value] = [0.0] * len(lines)
            values[-1] = -0.0 if exe == HEAD else 0.0
            return values

        with mock.patch.object(fuzz_diff, "evaluate", evaluate):
            self.assertIs(stale_rows.changed("erf", 0, [BASE, HEAD]), True)
            self.assertIs(stale_rows.changed("erf", 0, [BASE, BASE]), False)
        with mock.patch.object(fuzz_diff, "evaluate", return_value="timeout"):
            self.assertEqual(stale_rows.changed("erf", 0, [BASE, HEAD]), "base timeout")

    def test_deadline(self) -> None:
        # a computation past the deadline stops, but cached references still count
        job = accuracy.Job(specs.BY_NAME["cbrt"], 0, [(8.0,)])
        with (
            tempfile.TemporaryDirectory() as tmp,
            mock.patch.object(accuracy, "CACHE", Path(tmp)),
        ):
            with self.assertRaises(TimeoutError):
                accuracy.compute_refs([job], True, 1, time.monotonic())
            refs = accuracy.compute_refs([job], True, 1, math.inf)
            self.assertEqual(
                accuracy.compute_refs([job], True, 1, time.monotonic()), refs
            )


if __name__ == "__main__":
    unittest.main()
