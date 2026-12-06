import math
import unittest
from argparse import Namespace
from multiprocessing.pool import ThreadPool
from pathlib import Path
from typing import Final
from unittest import mock

import domain_diff
import fuzz_diff
import specs

import accuracy

REF: Final[accuracy.Ref] = ["1", None]
STEP: Final = 2.0**-42


class TestDomainDiff(unittest.TestCase):
    def test_isolated_large_regression(self) -> None:
        for eb, eh, ref, fails in (
            (STEP, 10 * STEP, REF, True),
            (0.0, 10 * STEP, REF, True),
            (STEP, 9 * STEP, REF, False),
            (0.0, STEP, REF, False),
            (STEP, 10 * STEP, "timeout", False),
            (STEP, math.inf, REF, False),
            (10 * STEP, 10 * STEP, REF, False),
        ):
            base, head = Path("base"), Path("head")
            outputs: dict[Path, list[fuzz_diff.Value]] = {
                base: [1 + eb, 2.0],
                head: [1 + eh, 1.0],
            }

            def evaluate(
                exe: Path,
                _: list[fuzz_diff.Line],
                values: dict[Path, list[fuzz_diff.Value]] = outputs,
            ) -> list[fuzz_diff.Value]:
                return values[exe]

            with (
                self.subTest(eb=eb, eh=eh, ref=ref),
                ThreadPool(1) as pool,
                mock.patch.object(domain_diff, "sample", return_value=[(1.0,), (2.0,)]),
                mock.patch.object(fuzz_diff, "evaluate", side_effect=evaluate),
                mock.patch.object(
                    domain_diff, "references", return_value=[ref] * (1 + (eb != eh))
                ),
            ):
                result = domain_diff.compare(
                    specs.BY_NAME["cbrt"],
                    [base, head],
                    pool,
                    Namespace(phase="accuracy", points=2, seed="0", max_refs=2),
                )
                self.assertEqual(result.failed, fails)
                self.assertEqual(result.rows[0][-1], "e" if fails else "")
                self.assertEqual(
                    any(
                        line.endswith("worse, large regression")
                        for _, line in result.flagged
                    ),
                    fails,
                )


if __name__ == "__main__":
    unittest.main()
