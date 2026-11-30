"""Benchmark xsf-rust against xsf (C++) over the domains of specs.py.

Both programs time the same distinct inputs from a scrambled Sobol net, repeated to target
`MIN_SECONDS` of time per run for each program. The table uses the least time per program over
`REPEATS` interleaved runs within `BUDGET`, divided by the total number of calls.
"""

import argparse
import math
import os
import platform
import subprocess
import zlib
from pathlib import Path
from typing import Final

import fuzz_diff
import specs
from domain_diff import (
    BUDGET,
    CACHE,
    MIN_SECONDS,
    REPEATS,
    best_seconds,
    parse_seconds,
    positive,
    sample,
)

import accuracy

# This Sobol net lets the Bessel-zero domains fit repeated runs in the timing budget.
DEFAULT_POINTS: Final = 2**7
# Use a fraction of the target to reduce probe noise without timing a full run.
PROBE_SECONDS: Final = MIN_SECONDS / REPEATS
NS_PER_SECOND: Final = 10**9  # nanoseconds in one second
COLUMNS: Final = ("function", "domain", "inputs", "xsf-rust ns", "xsf ns", "ratio")


def cpu_model() -> str:
    if platform.system() == "Darwin":
        return subprocess.check_output(
            ["sysctl", "-n", "machdep.cpu.brand_string"], text=True
        ).strip()
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.is_file():
        for line in cpuinfo.read_text().splitlines():
            key, _, value = line.partition(":")
            if key.strip() == "model name":
                return value.strip()
    return platform.processor() or platform.machine()


def row(cells: list[str]) -> None:
    print("|", " | ".join(cell.replace("|", r"\|") for cell in cells), "|", flush=True)


def repetitions(command: list[str], inp: str) -> int:
    # Use the probe only to choose the repeat count for the measured rounds.
    count = 1
    try:
        while True:
            cmd = [*command, str(count)]
            elapsed = parse_seconds(accuracy.feed(cmd, inp, BUDGET))
            if elapsed is None:
                return 0
            if elapsed >= PROBE_SECONDS:
                # Confirm the batch to reduce the effect of a slow probe.
                confirmed = parse_seconds(accuracy.feed(cmd, inp, BUDGET))
                if confirmed is None:
                    return 0
                if confirmed >= PROBE_SECONDS:
                    return math.ceil(count * MIN_SECONDS / min(elapsed, confirmed))
            count *= 2
    except subprocess.SubprocessError:
        return 0


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__.splitlines()[0] if __doc__ else None
    )
    ap.add_argument("functions", nargs="*", help="spec or function names")
    ap.add_argument(
        "--points",
        type=positive,
        default=DEFAULT_POINTS,
        help="Sobol points per domain, rounded up to a power of 2 (default: %(default)s)",
    )
    # Match domain-diff's default seed so it can reuse the same samples
    # when the rounded point counts also match.
    ap.add_argument("--seed", default="0", help="the seed of the inputs")
    opts = ap.parse_intermixed_args()
    only = set(opts.functions)
    if unknown := only - {n for s in specs.SPECS for n in (s.name, s.func)}:
        ap.error(f"unknown spec or function: {', '.join(sorted(unknown))}")
    chosen = [s for s in specs.SPECS if not only or only & {s.name, s.func}]

    CACHE.mkdir(parents=True, exist_ok=True)
    target = Path(os.environ.get("CARGO_TARGET_DIR", accuracy.HERE / "target"))
    rust = [str(fuzz_diff.build(accuracy.ROOT, target.resolve())), "xsf", "time"]
    compiler = (
        accuracy.cpp_compiler()
        if any(s.cpp and d.cpp for s in chosen for d in s.domains)
        else None
    )
    cpp = [*accuracy.build_cpp(compiler), "time"] if compiler is not None else []

    row(list(COLUMNS))
    row(["---"] * len(COLUMNS))
    for spec in chosen:
        for i, dom in enumerate(spec.domains):
            desc = dom.desc(spec.args)
            seed = zlib.crc32(f"{opts.seed}:{spec.name}: {desc}".encode())
            xs = sample(spec.name, i, opts.points, seed)
            inp = accuracy.dump_input([(dom.call or spec.func, x) for x in xs])
            cmds = [rust, cpp] if spec.cpp and dom.cpp else [rust]
            # Each program gets its own repeat count, so neither exceeds the budget.
            counts = [repetitions(cmd, inp) for cmd in cmds]
            times = (
                best_seconds(
                    [[*cmd, str(n)] for cmd, n in zip(cmds, counts, strict=True)], inp
                )
                if all(counts)
                else None
            )
            rust_ns, cpp_ns, ratio = "-", "-", "-"
            if times is None:
                accuracy.log(f"{spec.name} [{desc}]: timing unavailable")
            else:
                ns = [t * NS_PER_SECOND / (len(xs) * n) for t, n in zip(times, counts)]
                rust_ns = f"{ns[0]:.1f}"
                if len(ns) > 1:
                    cpp_ns = f"{ns[1]:.1f}"
                    if ns[1]:
                        ratio = f"{ns[0] / ns[1]:.2f}x"
            row([spec.name, desc, str(len(xs)), rust_ns, cpp_ns, ratio])

    rustc = os.environ.get("RUSTC", "rustc")
    rustc_version = subprocess.check_output([rustc, "--version"], text=True).strip()
    footer = [cpu_model(), rustc_version]
    if compiler is not None:
        footer.append(compiler.version.splitlines()[0])
    print("\n" + " \u00b7 ".join(footer))


if __name__ == "__main__":
    main()
