"""Benchmark xsf-rust against xsf (C++) over the domains of specs.py.

Both programs time the same distinct inputs from a scrambled Sobol net, repeated to target
`MIN_SECONDS` of time per run for each program. The table uses the least time per program over
`REPEATS` interleaved runs within `BUDGET`, divided by the total number of calls.

SciPy times array calls on the same inputs where a matching ufunc is available.

Run `just bench` to write docs/performance.md, or pass function names or `--section TITLE`
to print a filtered report.
"""

import argparse
import math
import os
import platform
import subprocess
import time
import warnings
import zlib
from collections.abc import Callable, Iterator
from dataclasses import dataclass
from itertools import pairwise
from pathlib import Path
from typing import Final

import fuzz_diff
import numpy as np
import scipy_funcs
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
from scipy import special as sp

import accuracy

# This Sobol net lets the Bessel-zero domains fit repeated runs in the timing budget.
DEFAULT_POINTS: Final = 2**7
# Use a fraction of the target to reduce probe noise without timing a full run.
PROBE_SECONDS: Final = MIN_SECONDS / REPEATS
# A batch this size amortizes ufunc dispatch for cheap functions such as erf.
SCIPY_BATCH_POINTS: Final = 2**10
SCIPY_CALLS: Final[dict[str, Callable[..., object] | None]] = {
    # SciPy's shifted Jacobi uses different parameters and normalization.
    "eval_sh_jacobi": None,
    "eval_sh_jacobi#c": None,
}
SCIPY_INT_ARGS: Final = {
    # The custom binomial samplers leave dom.dists empty.
    "bdtr": (1,),
    "bdtrc": (1,),
    "bdtri": (1,),
}
NS_PER_SECOND: Final = 10**9  # nanoseconds in one second
SLOW_RATIO: Final = 2.0
FAST_MARK: Final = "\u26a1"  # high voltage, a yellow emoji
COLUMNS: Final = (
    "function",
    "domain",
    "inputs",
    "xsf-rust (ns)",
    "xsf (ns)",
    "ratio",
    "scipy (ns)",
)
REPORT: Final = accuracy.ROOT / "docs" / "performance.md"

HEADER: Final = """\
# Performance

Nanoseconds per call of xsf-rust and the C++ [xsf](https://github.com/scipy/xsf)
(commit [`{short}`](https://github.com/scipy/xsf/tree/{commit})) over the
[accuracy domains](accuracy.md), with {points:,} scrambled Sobol points per domain.

- **inputs** counts distinct inputs from the Sobol points.
- **ratio** is xsf-rust time divided by xsf time. A ratio below 1 means xsf-rust is faster.
- **{bad}** marks a ratio of {slow:g}x or more, and **{good}** a ratio of {fast:g}x or less,
  before rounding. The faster of the xsf-rust and xsf times is bold.
- **scipy (ns)** is the time per input of a SciPy array call, including output allocation.
- **{na}** indicates an unavailable timing or ratio.

{compared:,} domains compared, {slower:,} at or above {slow:g}x and {faster:,} at or below {fast:g}x.
SciPy timings for {scipy_count:,} of {total:,} domains.
"""

METHOD: Final = """\
## Method

- CPU `{cpu}`
- Rust compiler `{rustc}` (release profile)
{cpp_compiler}- xsf-rust and xsf repeat calls on the same inputs to target {seconds:g} s per run. The table
  uses the least time from {repeats} interleaved runs for each, divided by its number of calls.
- SciPy `{scipy}` / NumPy `{numpy}` targets the same run duration, with the same inputs repeated
  to fill batches of up to {batch:,}, and uses the best of {repeats} separate runs.
- Run `just bench` to regenerate this report. It needs `cargo`, `g++`, `uv`, and internet
  access for the first download of xsf.
"""


@dataclass(frozen=True)
class Result:
    spec: specs.Spec
    domain: str
    inputs: int
    rust_ns: float | None
    cpp_ns: float | None
    scipy_ns: float | None

    @property
    def ratio(self) -> float | None:
        if self.rust_ns is not None and self.cpp_ns:
            return self.rust_ns / self.cpp_ns
        return None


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


def row(*cells: str) -> str:
    return "| " + " | ".join(cell.replace("|", r"\|") for cell in cells) + " |"


def table(results: list[Result]) -> str:
    lines = [row(*COLUMNS), row("---", "---", "---:", "---:", "---:", "---:", "---:")]
    for r in results:
        rust, cpp, scipy = (
            accuracy.NA if ns is None else f"{ns:,.1f}"
            for ns in (r.rust_ns, r.cpp_ns, r.scipy_ns)
        )
        # bold the faster time, unless both are equal at the displayed precision
        if r.rust_ns is not None and r.cpp_ns is not None and rust != cpp:
            if r.rust_ns < r.cpp_ns:
                rust = f"**{rust}**"
            else:
                cpp = f"**{cpp}**"
        ratio = accuracy.NA
        if (value := r.ratio) is not None:
            ratio = f"{value:.2f}x"
            if value >= SLOW_RATIO:
                ratio = accuracy.BAD_MARK + ratio
            elif value <= 1 / SLOW_RATIO:
                ratio = FAST_MARK + ratio
        lines.append(
            row(f"`{r.spec.name}`", r.domain, f"{r.inputs:,}", rust, cpp, ratio, scipy)
        )
    return "\n".join(lines)


def render(
    results: list[Result], points: int, cpu: str, rustc: str, gxx: str | None
) -> str:
    ratios = [ratio for r in results if (ratio := r.ratio) is not None]
    fast = 1 / SLOW_RATIO
    out = [
        HEADER.format(
            short=accuracy.XSF_COMMIT[:7],
            commit=accuracy.XSF_COMMIT,
            points=points,
            bad=accuracy.BAD_MARK,
            good=FAST_MARK,
            na=accuracy.NA,
            compared=len(ratios),
            slow=SLOW_RATIO,
            fast=fast,
            slower=sum(ratio >= SLOW_RATIO for ratio in ratios),
            faster=sum(ratio <= fast for ratio in ratios),
            scipy_count=sum(r.scipy_ns is not None for r in results),
            total=len(results),
        ).rstrip("\n")
    ]
    for headings, sec in accuracy.sections(results, lambda r: r.spec):
        out += [*headings, table(sec)]
    cpp_compiler = ""
    if gxx is not None:
        flags = " ".join(accuracy.CPP_FLAGS)
        cpp_compiler = f"- C++ compiler `{gxx}` (`{flags}`, as in SciPy's wheels)\n"
    out.append(
        METHOD.format(
            cpu=cpu,
            rustc=rustc,
            cpp_compiler=cpp_compiler,
            seconds=MIN_SECONDS,
            repeats=REPEATS,
            batch=SCIPY_BATCH_POINTS,
            **scipy_funcs.VERSIONS,
        ).rstrip("\n")
    )
    return "\n\n".join(out) + "\n"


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


def scipy_call(spec: specs.Spec, arity: int) -> Callable[..., object] | None:
    if spec.name in SCIPY_CALLS:
        return SCIPY_CALLS[spec.name]
    name = spec.func
    if (
        spec.name in scipy_funcs.FUNCS
        or name.startswith("_")
        or spec.name not in (name, f"{name}#c")
    ):
        return None
    f = getattr(sp, name, None)
    if isinstance(f, np.ufunc) and f.nin == arity and f.nout == 1:
        return f
    return None


class ScipyCallError(RuntimeError):
    """An error raised by the SciPy call itself."""


def time_scipy(f: Callable[..., object], cols: tuple[np.ndarray, ...]) -> float:
    deadline = time.perf_counter() + BUDGET
    size = len(cols[0])
    batches = [
        tuple(col[i : i + SCIPY_BATCH_POINTS] for col in cols)
        for i in range(0, size, SCIPY_BATCH_POINTS)
    ]

    def elapsed(count: int) -> float:
        end = start = time.perf_counter()
        if start >= deadline:
            raise TimeoutError(f"exceeded {BUDGET:g} s timing budget")
        for _ in range(count):
            for batch in batches:
                try:
                    f(*batch)
                except (
                    ArithmeticError,
                    RuntimeError,
                    TypeError,
                    ValueError,
                    sp.SpecialFunctionError,
                ) as error:
                    raise ScipyCallError(str(error)) from error
                end = time.perf_counter()
                if end > deadline:
                    raise TimeoutError(f"exceeded {BUDGET:g} s timing budget")
        return end - start

    probe = elapsed(1)
    tiles = SCIPY_BATCH_POINTS // size
    if tiles > 1 and probe * tiles > PROBE_SECONDS:
        tiles = int(PROBE_SECONDS / probe)
    if tiles > 1:
        batches = [tuple(np.tile(col, tiles) for col in cols)]
        probe = elapsed(1)

    count = 1
    while probe < PROBE_SECONDS:
        count *= 2
        probe = elapsed(count)
    count = math.ceil(count * MIN_SECONDS / probe)
    best = min(elapsed(count) for _ in range(REPEATS))
    return best * NS_PER_SECOND / (sum(len(batch[0]) for batch in batches) * count)


def scipy_ns(
    spec: specs.Spec, dom: specs.Domain, xs: list[accuracy.Args], desc: str
) -> float | None:
    pairs = {
        i
        for i, pair in enumerate(pairwise(spec.args))
        if pair in specs.COMPLEX_ARG_PAIRS
    }
    if (f := scipy_call(spec, len(spec.args) - len(pairs))) is None:
        return None
    ints = {
        i
        for i, dist in enumerate(dom.dists)
        if isinstance(dist, (specs.Int, specs.ILU))
    }
    ints.update(SCIPY_INT_ARGS.get(spec.name, ()))
    if dom.call.endswith("_l"):
        ints.add(0)
    cols: list[np.ndarray] = []
    raw = iter(enumerate(zip(*xs, strict=True)))
    for i, values in raw:
        if i in pairs:
            # Assign the parts separately to keep the signs of zeros on branch cuts.
            z = np.empty(len(xs), dtype=np.complex128)
            z.real, z.imag = values, next(raw)[1]
            cols.append(z)
        else:
            cols.append(np.array(values, dtype=np.int64 if i in ints else np.float64))
    with np.errstate(all="ignore"), warnings.catch_warnings(action="ignore"):
        try:
            return time_scipy(f, tuple(cols))
        except (ScipyCallError, TimeoutError) as error:
            accuracy.log(f"{spec.name} [{desc}]: SciPy timing unavailable ({error})")
            return None


def measure(
    chosen: list[specs.Spec], rust: list[str], cpp: list[str], points: int, seed: str
) -> Iterator[Result]:
    started: set[str] = set()
    for spec in chosen:
        if spec.section not in started:
            accuracy.log(f"measuring {spec.section}")
            started.add(spec.section)
        for i, dom in enumerate(spec.domains):
            desc = dom.desc(spec.args)
            domain_seed = zlib.crc32(f"{seed}:{spec.name}: {desc}".encode())
            xs = sample(spec.name, i, points, domain_seed)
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
            rust_ns, cpp_ns = None, None
            if times is None:
                accuracy.log(f"{spec.name} [{desc}]: timing unavailable")
            else:
                rust_ns, *other_ns = (
                    t * NS_PER_SECOND / (len(xs) * n)
                    for t, n in zip(times, counts, strict=True)
                )
                cpp_ns = other_ns[0] if other_ns else None
            scipy = scipy_ns(spec, dom, xs, desc)
            yield Result(spec, dom.pretty(spec.args), len(xs), rust_ns, cpp_ns, scipy)


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__.splitlines()[0] if __doc__ else None
    )
    ap.add_argument(
        "functions", nargs="*", help="spec or function names; print to stdout"
    )
    ap.add_argument(
        "--section", help="only this section and its subgroups; print to stdout"
    )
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
    titles: set[str] = set()
    if opts.section is not None:
        if opts.section not in specs.SECTIONS:
            ap.error(f"unknown section: {opts.section}")
        group = None
        for title, level in specs.SECTIONS.items():
            if level == accuracy.GROUP_LEVEL:
                group = title
            if opts.section in (title, group):
                titles.add(title)
    chosen = [
        s
        for s in specs.SPECS
        if s.domains
        and (not only or only & {s.name, s.func})
        and (opts.section is None or s.section in titles)
    ]
    if not chosen:
        ap.error("no domains match the selection")

    CACHE.mkdir(parents=True, exist_ok=True)
    target = Path(os.environ.get("CARGO_TARGET_DIR", accuracy.HERE / "target"))
    rust = [str(fuzz_diff.build(accuracy.ROOT, target.resolve())), "xsf", "time"]
    compiler = (
        accuracy.cpp_compiler()
        if any(s.cpp and d.cpp for s in chosen for d in s.domains)
        else None
    )
    cpp = [*accuracy.build_cpp(compiler), "time"] if compiler is not None else []

    points = 1 << (opts.points - 1).bit_length()
    results = list(measure(chosen, rust, cpp, points, opts.seed))
    rustc = os.environ.get("RUSTC", "rustc")
    rustc_version = subprocess.check_output([rustc, "--version"], text=True).strip()
    gxx = compiler.version.splitlines()[0] if compiler is not None else None
    md = render(results, points, cpu_model(), rustc_version, gxx)
    if only or opts.section is not None:
        print(md, end="")
    else:
        REPORT.write_text(md, encoding="utf-8")
        accuracy.log(f"wrote {REPORT}")


if __name__ == "__main__":
    main()
