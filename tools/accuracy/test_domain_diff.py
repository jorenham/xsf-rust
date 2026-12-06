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
STEP: Final = 2.0**-44


class TestDomainDiff(unittest.TestCase):
    def test_isolated_large_regression(self) -> None:
        base, head = Path("base"), Path("head")
        opts = Namespace(phase="accuracy", points=1, seed="0", max_refs=1)
        outputs: dict[Path, list[fuzz_diff.Value]] = {}

        def evaluate(exe: Path, _: list[fuzz_diff.Line]) -> list[fuzz_diff.Value]:
            return outputs[exe]

        with (
            ThreadPool(1) as pool,
            mock.patch.object(domain_diff, "sample", return_value=[(1.0,)]),
            mock.patch.object(fuzz_diff, "evaluate", side_effect=evaluate),
            mock.patch.object(domain_diff, "references") as references,
        ):
            for b, h, ref, flags in (
                (1 + STEP, 1 + 10 * STEP, REF, "e"),
                (1 + 2.0**-52, 1 + 9 * STEP, REF, "e"),
                (1 + STEP, 1 + 9 * STEP, REF, ""),
                (1.0, 1 + STEP, REF, ""),
                (1.0, 1 + 10 * STEP, "timeout", ""),
                (1.0, math.inf, REF, "e"),
                (0.875, 0.0, REF, "e"),
                (1.5, 0.0, REF, "e"),
                (2.0, math.inf, REF, ""),
                (1.0, math.nan, REF, "a"),
                (1.0, None, REF, "ad"),
                (1.0, 1.0, REF, ""),
            ):
                with self.subTest(base=b, head=h, ref=ref):
                    outputs.update({base: [b], head: [h]})
                    references.return_value = [ref] if b != h else []
                    result = domain_diff.compare(
                        specs.BY_NAME["cbrt"], [base, head], pool, opts
                    )
                    self.assertEqual(result.failed, bool(flags))
                    self.assertEqual(result.rows[0][-1], flags)
                    self.assertEqual(
                        any(
                            line.endswith("large regression")
                            for _, line in result.flagged
                        ),
                        "e" in flags,
                    )


if __name__ == "__main__":
    unittest.main()
