"""Benchmark xsf-rust against xsf (C++) over the domains of specs.py.

Both programs time the same distinct inputs from a scrambled Sobol net. The table uses the
least time per program over interleaved runs, divided by the number of calls. Short runs
get extra attempts within the timing budget and can give noisier ratios.
"""

import argparse
import os
import platform
import subprocess
import zlib
from pathlib import Path
from typing import Final

import fuzz_diff
import specs
from domain_diff import CACHE, MIN_SECONDS, best_seconds, positive, sample

import accuracy

# This Sobol net lets the Bessel-zero domains fit repeated runs in the timing budget.
DEFAULT_POINTS: Final = 2**7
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
    # Match domain-diff's default seed so it can reuse the same samples.
    ap.add_argument("--seed", default="0", help="the seed of the inputs")
    opts = ap.parse_intermixed_args()
    only = set(opts.functions)
    if unknown := only - {n for s in specs.SPECS for n in (s.name, s.func)}:
        ap.error(f"unknown spec or function: {', '.join(sorted(unknown))}")
    chosen = [s for s in specs.SPECS if not only or only & {s.name, s.func}]

    CACHE.mkdir(parents=True, exist_ok=True)
    target = Path(os.environ.get("CARGO_TARGET_DIR", accuracy.HERE / "target"))
    rust = [str(fuzz_diff.build(accuracy.ROOT, target.resolve())), "xsf", "time"]
    cpp = (
        [*accuracy.build_cpp(), "time"]
        if any(s.cpp and d.cpp for s in chosen for d in s.domains)
        else []
    )

    row(list(COLUMNS))
    row(["---"] * len(COLUMNS))
    for spec in chosen:
        for i, dom in enumerate(spec.domains):
            desc = dom.desc(spec.args)
            seed = zlib.crc32(f"{opts.seed}:{spec.name}: {desc}".encode())
            xs = sample(spec.name, i, opts.points, seed)
            inp = accuracy.dump_input([(dom.call or spec.func, x) for x in xs])
            cmds = [rust, cpp] if spec.cpp and dom.cpp else [rust]
            times = best_seconds(
                cmds, inp, enough=lambda best: min(best) >= MIN_SECONDS
            )
            rust_ns, cpp_ns, ratio = "-", "-", "-"
            if times is None:
                accuracy.log(f"{spec.name} [{desc}]: timing unavailable")
            else:
                rust_ns = f"{times[0] * NS_PER_SECOND / len(xs):.1f}"
                if len(times) > 1:
                    cpp_ns = f"{times[1] * NS_PER_SECOND / len(xs):.1f}"
                    if times[1]:
                        ratio = f"{times[0] / times[1]:.2f}x"
            row([spec.name, desc, str(len(xs)), rust_ns, cpp_ns, ratio])

    rustc_version = subprocess.check_output(["rustc", "--version"], text=True).strip()
    cpp_version = subprocess.check_output(["g++", "--version"], text=True).splitlines()[
        0
    ]
    print(f"\n{cpu_model()} · {rustc_version} · {cpp_version}")


if __name__ == "__main__":
    main()
