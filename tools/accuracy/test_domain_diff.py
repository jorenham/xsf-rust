import math
import subprocess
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
# base 0.04 and head 0.06 s, in the alternating order of the runs
SLOWER: Final = [0.04, 0.06, 0.06, 0.04, 0.04, 0.06]


class TestDomainDiff(unittest.TestCase):
    def test_paired_timing(self) -> None:
        for times, expected in (
            # One unusually fast base would make the ratio of minima 1.75.
            ([0.04, 0.07, 0.07, 0.07, 0.07, 0.07], 1.0),
            # A complete confirmation can clear a spike, but a timed-out one cannot.
            (SLOWER + [0.04] * 6, 1.0),
            ([*SLOWER, subprocess.TimeoutExpired("base", 0)], 1.5),
            ([0.04, 0.06, 0.09, 0.06, 0.08, 0.12] * 2, 1.5),
        ):
            with (
                self.subTest(times=times),
                mock.patch.object(domain_diff, "has_time", return_value=True),
                mock.patch.object(
                    domain_diff, "timed_seconds", side_effect=times
                ) as measure,
            ):
                self.assertEqual(
                    domain_diff.timing_ratio([Path("base"), Path("head")], []),
                    expected,
                )
                self.assertEqual(
                    [call.args[0][0] for call in measure.call_args_list],
                    (["base", "head", "head", "base", "base", "head"] * 2)[
                        : len(times)
                    ],
                )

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
                (1.0, 1 + 10 * STEP, "ValueError: no convergence", ""),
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
                    self.assertEqual(result.inconclusive, ref == "timeout")
                    self.assertEqual(
                        result.rows[0][-1], flags + " (1 no ref)" * (ref == "timeout")
                    )
                    self.assertEqual(
                        any(
                            line.endswith("large regression")
                            for _, line in result.flagged
                        ),
                        "e" in flags,
                    )

    def test_reference_sample_is_stable(self) -> None:
        base, head = Path("base"), Path("head")
        opts = Namespace(phase="accuracy", points=16, seed="0", max_refs=4)
        inputs = [(float(i),) for i in range(16)]
        outputs: dict[Path, list[fuzz_diff.Value]] = {base: [1.0] * len(inputs)}

        def evaluate(exe: Path, _: list[fuzz_diff.Line]) -> list[fuzz_diff.Value]:
            return outputs[exe]

        def references(
            _spec: specs.Spec, args: list[accuracy.Args], _pool: ThreadPool
        ) -> list[accuracy.Ref]:
            return [REF] * len(args)

        with (
            ThreadPool(1) as pool,
            mock.patch.object(domain_diff, "sample", return_value=inputs),
            mock.patch.object(fuzz_diff, "evaluate", side_effect=evaluate),
            mock.patch.object(
                domain_diff, "references", side_effect=references
            ) as get_refs,
        ):
            for n, sampled in ((5, [0, 4, 1, 3]), (8, [0, 4, 5, 1])):
                with self.subTest(differing=n):
                    # Index 0 has the smallest hash of all 16 and is the only large regression.
                    outputs[head] = [
                        1 + STEP if i < n else 1.0 for i in range(len(inputs))
                    ]
                    outputs[head][0] = 1 + 10 * STEP
                    result = domain_diff.compare(
                        specs.BY_NAME["cbrt"], [base, head], pool, opts
                    )
                    self.assertEqual(
                        get_refs.call_args.args[1], [inputs[i] for i in sampled]
                    )
                    self.assertEqual(result.rows[0][-1], "e")


if __name__ == "__main__":
    unittest.main()
