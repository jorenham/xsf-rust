import contextlib
import io
import math
import signal
import subprocess
import sys
import tempfile
import time
import unittest
from argparse import Namespace
from collections.abc import Callable
from itertools import chain, repeat
from multiprocessing.pool import ThreadPool
from pathlib import Path
from types import FrameType
from typing import Final
from unittest import mock

import domain_diff
import fuzz_diff
import specs

import accuracy

REF: Final[accuracy.Ref] = ["1", None]
STEP: Final = 2.0**-44
BASE: Final = Path("base")
HEAD: Final = Path("head")
OPTS: Final = Namespace(phase="accuracy", points=1, seed="0", max_refs=1, jobs=1)


def lookup(
    outputs: dict[Path, list[fuzz_diff.Value]],
) -> Callable[[Path, list[fuzz_diff.Line]], list[fuzz_diff.Value]]:
    """A `fuzz_diff.evaluate` stub that returns the outputs of each executable."""
    return lambda exe, _: outputs[exe]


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
            domain_diff.seconds([BASE, HEAD], [])
        self.assertEqual(
            calls.mock_calls,
            [
                mock.call.set_affinity(0, {2}),
                mock.call.measure(["base", "xsf", "time"], "", mock.ANY),
                mock.call.measure(["head", "xsf", "time"], "", mock.ANY),
                mock.call.set_affinity(0, {2, 3}),
            ],
        )

    def test_round_seconds_timeout(self) -> None:
        # a faster time in an incomplete round after `REPEATS` complete ones is dropped
        complete = [1.0] * domain_diff.REPEATS
        times = [*complete, *complete, 0.5, subprocess.TimeoutExpired("", 0)]
        with mock.patch.object(domain_diff, "timed_seconds", side_effect=times):
            runs = domain_diff.round_seconds(
                [["base"], ["head"]], "", enough=lambda _: False
            )
        self.assertEqual(runs, [complete, complete])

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
        report = domain_diff.PERFORMANCE.read_text(encoding="utf-8")
        self.assertEqual(
            domain_diff.shards(chosen, 6, domain_diff.MIN_POINTS, report),
            domain_diff.shards(chosen[::-1], 6, domain_diff.MIN_POINTS, report),
        )

    def test_shards_weigh_call_times(self) -> None:
        # one domain at the budget outweighs the other specs, which take the minimum runs
        slow, *rest = [s for s in specs.SPECS if len(s.domains) == 1][:4]
        ns = domain_diff.BUDGET / domain_diff.MIN_POINTS * 1e9
        report = "\n".join(
            [
                "| function | domain | inputs | xsf-rust (ns) | xsf (ns) |",
                "| --- | --- | ---: | ---: | ---: |",
                rf"| `{slow.name}` | \|q\| < 1 | 1 | **{ns:,.0f}** | 1 |",
                *(f"| `{s.name}` | x | 1 | — | 1 |" for s in rest),
            ]
        )
        self.assertEqual(domain_diff.call_seconds(report)[slow.name], [ns * 1e-9])
        owner = domain_diff.shards([slow, *rest], 2, domain_diff.MIN_POINTS, report)
        self.assertEqual([owner[s.name] for s in [slow, *rest]], [0, 1, 1, 1])

    def test_slowdown_needs_rerun(self) -> None:
        # (slower, unconfirmed) for a rerun below the threshold, above it, and without a ratio
        for rerun, cell, expected in [
            ([1.0, 1.02], "1.02x", (False, False)),
            ([1.0, 1.4], "1.40x SLOW", (True, False)),
            (None, "-", (False, True)),
        ]:
            out = io.StringIO()
            with (
                mock.patch.object(
                    domain_diff, "seconds", return_value=rerun
                ) as seconds,
                contextlib.redirect_stdout(out),
            ):
                result = domain_diff.rerun_slow([("f", "x", [])], [], 4)
            self.assertEqual(result, expected)
            self.assertEqual(out.getvalue(), f"| f | x (rerun) | - | {cell} |\n")
            # the timing ends with the budget of the reruns
            until = seconds.call_args.args[2]
            self.assertLessEqual(until, time.monotonic() + domain_diff.RERUN_BUDGET)
        # no rerun starts after the budget
        with (
            mock.patch.object(domain_diff, "RERUN_BUDGET", 0),
            mock.patch.object(domain_diff, "seconds") as seconds,
            contextlib.redirect_stdout(io.StringIO()),
        ):
            result = domain_diff.rerun_slow([("f", "x", [])], [], 4)
        self.assertEqual(result, (False, True))
        seconds.assert_not_called()

    def test_slow_precedes_unconfirmed_slowdown(self) -> None:
        # in the first spec, one rerun has no ratio, the next is slower and ends the reruns
        spec = specs.SPECS[0]
        domains = [("a", []), ("b", []), ("c", [])]
        slow = domain_diff.Comparison([], [], False, False, domains)
        fast = domain_diff.Comparison([], [], False, False, [])

        def pool(n: int, **_: object) -> ThreadPool:
            return ThreadPool(n)

        out = io.StringIO()
        with (
            tempfile.TemporaryDirectory() as tmp,
            mock.patch.object(
                sys,
                "argv",
                ["domain_diff.py", "--only", spec.name, "--phase", "timing"],
            ),
            mock.patch.object(domain_diff.multiprocessing, "Pool", pool),
            mock.patch.object(domain_diff, "sample", return_value=[]),
            mock.patch.object(domain_diff.fuzz_diff, "program", return_value=BASE),
            mock.patch.object(domain_diff.fuzz_diff, "CACHE", Path(tmp)),
            mock.patch.object(domain_diff, "CACHE", Path(tmp)),
            mock.patch.object(domain_diff, "TSV", Path(tmp, "tsv")),
            mock.patch.object(
                domain_diff, "compare", side_effect=chain([slow], repeat(fast))
            ),
            mock.patch.object(domain_diff, "seconds", side_effect=[None, [1.0, 1.4]]),
            contextlib.redirect_stdout(out),
            self.assertRaises(SystemExit) as exit,
        ):
            domain_diff.main()
        self.assertEqual(exit.exception.code, 3)
        self.assertEqual(out.getvalue().splitlines()[-1], "SLOW")

    def test_round_seconds_until(self) -> None:
        # a deadline before the budget ends the timing
        with mock.patch.object(
            domain_diff, "timed_seconds", side_effect=subprocess.TimeoutExpired("", 0)
        ) as timed:
            domain_diff.round_seconds([["a"]], "", until=time.monotonic() + 1)
        self.assertLess(timed.call_args.args[2], time.monotonic() + 1)

    def test_isolated_large_regression(self) -> None:
        outputs: dict[Path, list[fuzz_diff.Value]] = {}

        with (
            ThreadPool(1) as pool,
            mock.patch.object(fuzz_diff, "evaluate", side_effect=lookup(outputs)),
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
                    outputs.update({BASE: [b], HEAD: [h]})
                    references.return_value = [ref] if repr(b) != repr(h) else []
                    result = domain_diff.compare(
                        specs.BY_NAME["cbrt"], [[(1.0,)]], [BASE, HEAD], pool, OPTS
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
                    outputs.update({BASE: [1.0] * n, HEAD: [h] * n})
                    references.return_value = [REF]
                    result = domain_diff.compare(
                        spec, [[(1.0,)] for _ in range(n)], [BASE, HEAD], pool, OPTS
                    )
                    self.assertEqual(result.rows[0][-1], flags)

    def test_conditioned_root(self) -> None:
        # ill-conditioned inputs of the ncfdtrinc a = b = 2 domain, and of ncfdtridfn, which
        # is not `unique`, with their references and f64 roots
        x1 = (2.0, 2.0, 0.9994684220363321, 3583.4614311213218)
        x2 = (2.0, 2.0, 0.9999999999999898, 9.92e13)
        x3 = (0.9999999999999996, 218.9, 0.413, 9.226)
        refs: dict[accuracy.Args, str] = {
            x1: "1.81157562171889655080802085418",
            x2: "0.0264678823878264267869259993973",
            x3: "14.907539205162868839675159294",
        }
        root1, root2, root3 = (
            1.8115756217188062,
            0.026467882387826425,
            14.90753920516287,
        )
        waived, large = ("", "worse, conditioned"), ("e", "worse, large regression")
        cases = [
            ("ncfdtrinc", x1, root1, 1.8115756217198578, waived),
            # a backward error of 2e3 ulps
            ("ncfdtrinc", x1, root1, root1 * (1 + 1e-9), large),
            # backward errors of at most 1.2 ulps, but a zero root, a forward error above
            # `CONDITIONED_ERROR`, and a domain that is not `unique`
            ("ncfdtrinc", x2, root2, 0.0, large),
            ("ncfdtrinc", x2, root2, root2 * (1 + 1e-6), large),
            ("ncfdtridfn", x3, root3, root3 * (1 + 1e-9), large),
        ]
        outputs: dict[Path, list[fuzz_diff.Value]] = {}

        def references(
            _spec: specs.Spec, args: list[accuracy.Args], _pool: ThreadPool
        ) -> list[accuracy.Ref]:
            return [[refs[a], None] for a in args]

        with (
            ThreadPool(1) as pool,
            mock.patch.object(fuzz_diff, "evaluate", side_effect=lookup(outputs)),
            mock.patch.object(domain_diff, "references", side_effect=references),
            # (no alarm outside the main thread)
            mock.patch.object(accuracy, "signal"),
        ):
            for name, x, b, h, (flags, note) in cases:
                with self.subTest(name=name, x=x, head=h):
                    spec = specs.BY_NAME[name]
                    outputs.update({BASE: [b], HEAD: [h]})
                    domains: list[list[accuracy.Args]] = [
                        [] for _ in spec.domains[1:]
                    ] + [[x]]
                    result = domain_diff.compare(
                        spec, domains, [BASE, HEAD], pool, OPTS
                    )
                    self.assertEqual(result.rows[-1][-1], flags)
                    self.assertTrue(result.flagged[0][1].endswith(f"\t{note}"))

        # a zero chndtrinc root makes its series loop on NaN, until the deadline
        for deadline in (0.0, time.monotonic() + 0.1):
            with self.subTest(deadline=deadline):
                task = ("chndtrinc", 1, (69.62, 2.0, 0.9999), 0.0, deadline)
                self.assertTrue(math.isnan(domain_diff.backward(task)))

        # an alarm right after arming or while disarming the timer, for the waived root and a
        # reference, which then times out or not, and keeps the previous handler
        task = ("ncfdtrinc", 1, x1, 1.8115756217198578, time.monotonic() + 10)
        root = domain_diff.backward(task)
        cbrt = ("cbrt", (8.0,))
        for arming in (True, False):
            # (`signal.setitimer(which, seconds)`)
            def alarm(_: int, seconds: float, arming: bool = arming) -> None:
                if (seconds > 0) == arming:
                    signal.raise_signal(signal.SIGALRM)

            with (
                self.subTest(arming=arming),
                mock.patch.object(signal, "setitimer", side_effect=alarm),
            ):
                previous = signal.signal(signal.SIGALRM, signal.SIG_IGN)
                try:
                    r = domain_diff.backward(task)
                    self.assertTrue(math.isnan(r) if arming else r == root)
                    ref = "timeout" if arming else ["2.0", None]
                    self.assertEqual(accuracy.ref_task(cbrt), ref)
                    self.assertEqual(signal.getsignal(signal.SIGALRM), signal.SIG_IGN)
                finally:
                    signal.signal(signal.SIGALRM, previous)

        # an alarm just before a previous handler that raises is restored
        install = signal.signal

        def timeout(*_: object) -> None:
            raise accuracy.Timeout

        def restore(
            signum: int, handler: Callable[[int, FrameType | None], object]
        ) -> object:
            if handler is timeout:
                signal.raise_signal(signal.SIGALRM)
            return install(signum, handler)

        previous = install(signal.SIGALRM, timeout)
        try:
            with (
                self.subTest(restoring=True),
                mock.patch.object(signal, "signal", side_effect=restore),
            ):
                r = domain_diff.backward(task)
                self.assertTrue(math.isnan(r) or math.isfinite(r))
            self.assertIs(signal.getsignal(signal.SIGALRM), timeout)
        finally:
            install(signal.SIGALRM, previous)

    def test_unsupported_call_skips_only_its_domain(self) -> None:
        spec = specs.BY_NAME["bessel_j_seq#real"]

        def evaluate(
            exe: Path, lines: list[fuzz_diff.Line]
        ) -> list[fuzz_diff.Value] | str:
            if exe == BASE and any(name != spec.func for name, _ in lines):
                return "unsupported"
            return [1.0 if exe == BASE else 1 + 10 * STEP] * len(lines)

        with (
            ThreadPool(1) as pool,
            mock.patch.object(fuzz_diff, "evaluate", side_effect=evaluate),
            mock.patch.object(domain_diff, "references", return_value=[REF]),
        ):
            result = domain_diff.compare(
                spec, [[(1.0, 1.0, 0.0)]] * 3, [BASE, HEAD], pool, OPTS
            )
        self.assertTrue(result.failed)
        self.assertTrue(result.inconclusive)
        self.assertEqual(result.rows[0][-1], "e")
        self.assertEqual(
            [row[2] for row in result.rows[1:]],
            ["skipped: base unsupported, head ok"] * 2,
        )

    def test_reference_sample_is_stable(self) -> None:
        opts = Namespace(phase="accuracy", points=16, seed="0", max_refs=4, jobs=1)
        inputs: list[accuracy.Args] = [(float(i),) for i in range(16)]
        outputs: dict[Path, list[fuzz_diff.Value]] = {BASE: [1.0] * len(inputs)}

        def references(
            _spec: specs.Spec, args: list[accuracy.Args], _pool: ThreadPool
        ) -> list[accuracy.Ref]:
            return [REF] * len(args)

        with (
            ThreadPool(1) as pool,
            mock.patch.object(fuzz_diff, "evaluate", side_effect=lookup(outputs)),
            mock.patch.object(
                domain_diff, "references", side_effect=references
            ) as get_refs,
        ):
            for n, sampled in ((5, [0, 4, 1, 3]), (8, [0, 4, 5, 1])):
                with self.subTest(differing=n):
                    # Index 0 has the smallest hash of all 16 and is the only large regression.
                    outputs[HEAD] = [
                        1 + STEP if i < n else 1.0 for i in range(len(inputs))
                    ]
                    outputs[HEAD][0] = 1 + 10 * STEP
                    result = domain_diff.compare(
                        specs.BY_NAME["cbrt"], [inputs], [BASE, HEAD], pool, opts
                    )
                    self.assertEqual(
                        get_refs.call_args.args[1], [inputs[i] for i in sampled]
                    )
                    self.assertEqual(result.rows[0][-1], "e")


if __name__ == "__main__":
    unittest.main()
