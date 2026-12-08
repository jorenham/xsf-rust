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
    def test_timing_affinity(self) -> None:
        calls = mock.Mock()
        calls.measure.side_effect = [0.04, KeyboardInterrupt]
        with (
            mock.patch.object(
                domain_diff.os, "sched_getaffinity", return_value={2, 3}, create=True
            ),
            mock.patch.object(
                domain_diff.os, "sched_setaffinity", calls.set_affinity, create=True
            ),
            mock.patch.object(domain_diff, "has_time", return_value=True),
            mock.patch.object(domain_diff, "timed_seconds", calls.measure),
            self.assertRaises(KeyboardInterrupt),
        ):
            domain_diff.seconds([Path("base"), Path("head")], [])
        self.assertEqual(
            calls.mock_calls,
            [
                mock.call.set_affinity(0, {2}),
                mock.call.measure(["base", "xsf", "time"], "", mock.ANY),
                mock.call.measure(["head", "xsf", "time"], "", mock.ANY),
                mock.call.set_affinity(0, {2, 3}),
            ],
        )

    def test_build_inputs_affect_all_specs(self) -> None:
        expected = {s.func for s in specs.SPECS}
        paths = (
            # Crate inputs
            "Cargo.toml",
            "Cargo.lock",
            "build.rs",
            # Dump build inputs
            "tools/accuracy/Cargo.toml",
            "tools/accuracy/Cargo.lock",
            "tools/accuracy/src/main.rs",
            "tools/accuracy/build.rs",
        )
        with (
            mock.patch.object(domain_diff.subprocess, "check_output") as git,
            mock.patch.object(domain_diff.affected, "sources", return_value={}),
        ):
            for path in paths:
                with self.subTest(path=path):
                    git.return_value = f"{path}\0"
                    self.assertEqual(
                        domain_diff.affected_names("base", "head"), expected
                    )
            command = git.call_args.args[0]
        pathspecs = command[command.index("--") + 1 :]
        self.assertCountEqual(
            pathspecs, ["src", *(p.removesuffix("/main.rs") for p in paths)]
        )
        workflow = (accuracy.ROOT / ".github/workflows/domain-diff.yml").read_text()
        gate = workflow.split("- id: inputs", 1)[1].split("||", 1)[0]
        gate_paths = gate.split(" -- ", 1)[1].replace("\\\n", "").split()
        self.assertCountEqual(pathspecs, gate_paths)

    def test_failed_chunk_reruns_serially(self) -> None:
        lines: list[fuzz_diff.Line] = [("cbrt", (float(i),)) for i in range(4)]

        def evaluate(
            _: Path, part: list[fuzz_diff.Line]
        ) -> list[fuzz_diff.Value] | str:
            return [x[0] for _, x in part] if part == lines else "timeout"

        with mock.patch.object(fuzz_diff, "evaluate", side_effect=evaluate):
            result = domain_diff.evaluate("base", Path("base"), lines, 2)
        self.assertEqual(result, [0.0, 1.0, 2.0, 3.0])

    def test_shards_ignore_order(self) -> None:
        chosen = list(specs.BY_NAME.values())
        self.assertEqual(
            domain_diff.shards(chosen, 6), domain_diff.shards(chosen[::-1], 6)
        )

    def test_isolated_large_regression(self) -> None:
        base, head = Path("base"), Path("head")
        opts = Namespace(phase="accuracy", points=1, seed="0", max_refs=1, jobs=1)
        outputs: dict[Path, list[fuzz_diff.Value]] = {}

        def evaluate(exe: Path, _: list[fuzz_diff.Line]) -> list[fuzz_diff.Value]:
            return outputs[exe]

        with (
            ThreadPool(1) as pool,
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
                (-0.0, 0.0, "timeout", ""),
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
                    references.return_value = [ref] if repr(b) != repr(h) else []
                    result = domain_diff.compare(
                        specs.BY_NAME["cbrt"], [[(1.0,)]], [base, head], pool, opts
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
            # one f32 ulp is not large, but 2^13 of them are
            spec = specs.BY_NAME["expit#f32"]
            for h, flags in ((1 + 2.0**-23, ""), (1 + 2.0**-10, "e")):
                with self.subTest(f32=h):
                    n = len(spec.domains)
                    outputs.update({base: [1.0] * n, head: [h] * n})
                    references.return_value = [REF]
                    result = domain_diff.compare(
                        spec, [[(1.0,)] for _ in range(n)], [base, head], pool, opts
                    )
                    self.assertEqual(result.rows[0][-1], flags)

    def test_conditioned_root(self) -> None:
        base, head = Path("base"), Path("head")
        opts = Namespace(phase="accuracy", points=1, seed="0", max_refs=1, jobs=1)
        # an ill-conditioned input of the second domain, with a head 10x worse
        x = (2.0, 2.0, 0.9994684220363321, 3583.4614311213218)
        root = 1.8115756217198578
        outputs: dict[Path, list[fuzz_diff.Value]] = {base: [1.8115756217188062]}

        def evaluate(exe: Path, _: list[fuzz_diff.Line]) -> list[fuzz_diff.Value]:
            return outputs[exe]

        def references(
            _spec: specs.Spec, args: list[accuracy.Args], _pool: ThreadPool
        ) -> list[accuracy.Ref]:
            return [["1.81157562171889655080802085418", None]] * len(args)

        with (
            ThreadPool(1) as pool,
            mock.patch.object(fuzz_diff, "evaluate", side_effect=evaluate),
            mock.patch.object(domain_diff, "references", side_effect=references),
            # (no alarm outside the main thread)
            mock.patch.object(domain_diff, "signal"),
        ):
            for h, flags, note in (
                (root, "", "worse, conditioned"),
                (root * (1 + 1e-9), "e", "worse, large regression"),
            ):
                with self.subTest(head=h):
                    outputs[head] = [h]
                    result = domain_diff.compare(
                        specs.BY_NAME["ncfdtrinc"], [[], [x]], [base, head], pool, opts
                    )
                    self.assertEqual(result.rows[1][-1], flags)
                    self.assertTrue(result.flagged[0][1].endswith(f"\t{note}"))

    def test_unsupported_call_skips_only_its_domain(self) -> None:
        base, head = Path("base"), Path("head")
        opts = Namespace(phase="accuracy", points=1, seed="0", max_refs=1, jobs=1)
        spec = specs.BY_NAME["bessel_j_seq#real"]

        def evaluate(
            exe: Path, lines: list[fuzz_diff.Line]
        ) -> list[fuzz_diff.Value] | str:
            if exe == base and any(name != spec.func for name, _ in lines):
                return "unsupported"
            return [1.0 if exe == base else 1 + 10 * STEP] * len(lines)

        with (
            ThreadPool(1) as pool,
            mock.patch.object(fuzz_diff, "evaluate", side_effect=evaluate),
            mock.patch.object(domain_diff, "references", return_value=[REF]),
        ):
            result = domain_diff.compare(
                spec, [[(1.0, 1.0, 0.0)]] * 3, [base, head], pool, opts
            )
        self.assertTrue(result.failed)
        self.assertTrue(result.inconclusive)
        self.assertEqual(result.rows[0][-1], "e")
        self.assertEqual(
            [row[2] for row in result.rows[1:]],
            ["skipped: base unsupported, head ok"] * 2,
        )

    def test_reference_sample_is_stable(self) -> None:
        base, head = Path("base"), Path("head")
        opts = Namespace(phase="accuracy", points=16, seed="0", max_refs=4, jobs=1)
        inputs: list[accuracy.Args] = [(float(i),) for i in range(16)]
        outputs: dict[Path, list[fuzz_diff.Value]] = {base: [1.0] * len(inputs)}

        def evaluate(exe: Path, _: list[fuzz_diff.Line]) -> list[fuzz_diff.Value]:
            return outputs[exe]

        def references(
            _spec: specs.Spec, args: list[accuracy.Args], _pool: ThreadPool
        ) -> list[accuracy.Ref]:
            return [REF] * len(args)

        with (
            ThreadPool(1) as pool,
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
                        specs.BY_NAME["cbrt"], [inputs], [base, head], pool, opts
                    )
                    self.assertEqual(
                        get_refs.call_args.args[1], [inputs[i] for i in sampled]
                    )
                    self.assertEqual(result.rows[0][-1], "e")


if __name__ == "__main__":
    unittest.main()
