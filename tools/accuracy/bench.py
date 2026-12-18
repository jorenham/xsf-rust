"""Benchmark xsf-rust against xsf (C++) over the domains of specs.py.

Both programs time the same distinct inputs from a scrambled Sobol net, repeated to target
`MIN_SECONDS` of time per run for each program. The table uses the least time per program over
`REPEATS` interleaved runs within `BUDGET`, divided by the total number of calls.

SciPy and NumPy time array calls on the same inputs where a matching API is available
and xsf has no timing command.

Run `just bench` to write docs/performance.md, or pass function names or `--section TITLE`
to print a filtered report.
"""

import argparse
import bisect
import fcntl
import math
import os
import platform
import signal
import subprocess
import sys
import time
import warnings
from collections.abc import Callable, Generator, Iterator
from contextlib import contextmanager
from dataclasses import dataclass
from decimal import ROUND_CEILING, Decimal
from pathlib import Path
from statistics import median
from typing import Final

import fuzz_diff
import numpy as np
import scipy_funcs
import specs
from domain_diff import (
    BUDGET,
    CACHE,
    MIN_SECONDS,
    PERFORMANCE,
    REPEATS,
    domain_seed,
    parse_seconds,
    positive,
    round_seconds,
    sample,
    timing_name,
)
from scipy import special as sp

import accuracy

# This Sobol net lets the Bessel-zero domains fit repeated runs in the timing budget.
DEFAULT_POINTS: Final = 2**7
# Use a fraction of the target to reduce probe noise without timing a full run.
PROBE_SECONDS: Final = MIN_SECONDS / REPEATS
# A batch this size amortizes ufunc dispatch for cheap functions such as erf.
SCIPY_BATCH_POINTS: Final = 2**10
# Each multivariate CDF input runs its own integration.
SCIPY_MULTIVARIATE_BATCH_POINTS: Final = 1
# The probe and the REPEATS runs take a pass each, leaving one pass of the budget spare.
SCIPY_PASS_SECONDS: Final = BUDGET / (REPEATS + 2)
NS_PER_SECOND: Final = 10**9  # nanoseconds in one second
SLOW_RATIO: Final = 2.0
FAST_MARK: Final = "\u26a1"  # high voltage, a yellow emoji
SCIPY_MARK: Final = "\u2021"
CPU_CORE_LIST: Final = Path("/sys/devices/cpu_core/cpus")
# Fixed rather than in the temp directory, which can differ between sessions.
BENCH_LOCK: Final = Path("/tmp/xsf-rust-bench.lock")
NO_TURBO: Final = Path("/sys/devices/system/cpu/intel_pstate/no_turbo")

HEADER: Final = """\
# Performance

Nanoseconds per call of xsf-rust and the C++ [xsf](https://github.com/scipy/xsf)
(commit [`{short}`](https://github.com/scipy/xsf/tree/{commit})) over the
[accuracy domains](accuracy.md), with up to {points:,} scrambled Sobol points per domain.

Typical spread across repeats was {spread}. Absolute times vary by run and machine,
so compare ratios.

- **inputs** counts distinct inputs from the Sobol points.
- **scipy (ns)** and **{scipy_mark}** cells in **xsf (ns)** show SciPy or NumPy array time
  per input where xsf has no timing command, including adapter work (e.g. negating a pdf)
  and output allocation. Each multi-output SciPy timing includes computing and allocating all outputs.
- **ratio** is xsf-rust time divided by reference time, and **±** its estimated uncertainty.
- **{bad}** marks intervals entirely at or above {slow:g}x and **{good}** intervals entirely
  at or below {fast:g}x, before rounding. The faster time is bold when the times differ
  at the displayed precision.
- **{na}** indicates an unavailable timing or ratio.

Of {total:,} domains, {cpp_count:,} compared against xsf and {scipy_count:,} against SciPy/NumPy.
Intervals at or above {slow:g}x: {slower:,}, at or below {fast:g}x: {faster:,}.
"""

METHOD: Final = """\
## Method

- CPU `{cpu}`
- Timing affinity is {affinity}
- Rust compiler `{rustc}` (release profile)
{cpp_compiler}- xsf-rust and xsf repeat calls on the same inputs to target {seconds:g} s per run. The table
  uses the least time from {repeats} interleaved runs for each, divided by its number of calls.
- Where xsf has no timing command, SciPy `{scipy}` / NumPy `{numpy}` targets the same run
  duration and uses the best of {repeats} separate runs. Every call, including grouped and
  non-ufunc calls, repeats inputs where the probe allows, in batches of up to {batch:,}.
  Where a pass over the inputs takes over {pass_seconds:g} s, SciPy is timed per call on the
  leading inputs whose runs fit in the time left. Input arrays are prepared before timing.
- Each timing's relative spread across repeats is the median run time divided by the
  minimum, minus one.
  The typical spread is the median across all timings. The ratio's ± radius covers the range
  from Rust minimum / reference median to Rust median / reference minimum.
  Marks and counts use the symmetric interval ratio ± radius before rounding; the displayed
  radius also covers the rounding of the ratio.
- Run `just bench` to regenerate this report. It needs `cargo`, `g++`, `uv`, and internet
  access for the first download of xsf.
"""


@dataclass(frozen=True)
class Timing:
    ns: float
    spread: float

    @classmethod
    def from_runs(cls, seconds: list[float], calls: int) -> Timing:
        best = min(seconds)
        return cls(best * NS_PER_SECOND / calls, median(seconds) / best - 1)


@dataclass(frozen=True)
class Ratio:
    value: float
    uncertainty: float

    @property
    def mark(self) -> str:
        if self.value - self.uncertainty >= SLOW_RATIO:
            return accuracy.BAD_MARK
        if self.value + self.uncertainty <= 1 / SLOW_RATIO:
            return FAST_MARK
        return ""


@dataclass(frozen=True)
class Result:
    spec: specs.Spec
    domain: str
    inputs: int
    rust: Timing | None
    cpp: Timing | None
    scipy: Timing | None

    @property
    def reference(self) -> Timing | None:
        return self.cpp or self.scipy

    @property
    def ratio(self) -> Ratio | None:
        if self.rust is None or (reference := self.reference) is None:
            return None
        value = self.rust.ns / reference.ns
        uncertainty = value * max(
            self.rust.spread, reference.spread / (1 + reference.spread)
        )
        return Ratio(value, uncertainty)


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


@contextmanager
def measurement_lock() -> Generator[None]:
    """Hold the host-wide benchmark lock, so that concurrent runs measure one at a time."""
    # (read-only, so that any user can lock it)
    with open(os.open(BENCH_LOCK, os.O_RDONLY | os.O_CREAT, 0o666)) as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            accuracy.log("waiting for another benchmark to finish measuring")
            fcntl.flock(lock, fcntl.LOCK_EX)
        yield


def pin_cpu() -> str:
    if not hasattr(os, "sched_setaffinity"):
        return "unavailable on this platform"
    try:
        allowed = os.sched_getaffinity(0)
        performance: set[int] = set()
        kind = "core type unknown"
        if CPU_CORE_LIST.is_file():
            if spans := CPU_CORE_LIST.read_text().strip():
                for span in spans.split(","):
                    first, _, last = span.partition("-")
                    performance.update(range(int(first), int(last or first) + 1))
                kind = "outside the performance-core list"
            else:
                kind = "performance-core list is empty"
        preferred = allowed & performance
        cpu = max(preferred or allowed)
        os.sched_setaffinity(0, {cpu})
    except OSError as error:
        return f"unavailable ({error})"
    return f"CPU {cpu} ({'performance core' if preferred else kind})"


@contextmanager
def turbo_off() -> Generator[str]:
    """Turn turbo off while measuring, if the user may, and restore it afterwards."""
    try:
        original = NO_TURBO.read_text()
    except OSError:
        yield "left unchanged (unknown)"
        return
    if original.strip() == "1":
        yield "already off"
        return
    # The kernel can clamp min_perf_pct when turbo turns off.
    min_perf = NO_TURBO.with_name("min_perf_pct")
    try:
        original_min = min_perf.read_text()
    except FileNotFoundError:
        original_min = None
    # SIGTERM exits through the finally below, like SIGINT.
    previous = signal.signal(
        signal.SIGTERM, lambda *_: sys.exit("terminated by SIGTERM")
    )
    try:
        try:
            NO_TURBO.write_text("1\n")
        except OSError as error:
            denied = error
        else:
            denied = None
            yield "off for this run"
    finally:
        # Ignore SIGTERM and SIGINT until both settings are restored.
        previous_int = signal.signal(signal.SIGINT, signal.SIG_IGN)
        signal.signal(signal.SIGTERM, signal.SIG_IGN)
        try:
            if NO_TURBO.read_text() != original:
                NO_TURBO.write_text(original)
            if original_min is not None:
                try:
                    if min_perf.read_text() != original_min:
                        min_perf.write_text(original_min)
                except OSError as error:
                    accuracy.log(
                        f"warning: could not restore min_perf_pct to {original_min.strip()} ({error})"
                    )
        finally:
            signal.signal(signal.SIGTERM, previous)
            signal.signal(signal.SIGINT, previous_int)
    if denied:
        yield f"left unchanged ({denied})"


def significant(ns: float) -> str:
    """Format nanoseconds to three significant digits in decimal notation."""
    return f"{Decimal(f'{ns:.2e}'):,f}"


def ratio_cells(estimate: Ratio) -> tuple[str, str]:
    center = f"{estimate.value:#.3g}"
    rounded = Decimal(center)
    unit = Decimal(1).scaleb(int(rounded.as_tuple().exponent))
    radius = Decimal(str(estimate.uncertainty)) + abs(
        Decimal(str(estimate.value)) - rounded
    )
    outward = max(unit, radius.quantize(unit, rounding=ROUND_CEILING))
    return f"{estimate.mark}{center}x", f"{outward:f}"


def row(*cells: str) -> str:
    return "| " + " | ".join(cell.replace("|", r"\|") for cell in cells) + " |"


def table(results: list[Result]) -> str:
    has_cpp = any(r.cpp is not None for r in results)
    columns = (
        "function",
        "domain",
        "inputs",
        "xsf-rust (ns)",
        "xsf (ns)" if has_cpp else "scipy (ns)",
        "ratio",
        "\u00b1",
    )
    rows = []
    for r in results:
        ref = r.reference
        rust, reference = (
            accuracy.NA if t is None else significant(t.ns) for t in (r.rust, ref)
        )
        # bold the faster time, unless both are equal at the displayed precision
        if r.rust is not None and ref is not None and rust != reference:
            if r.rust.ns < ref.ns:
                rust = f"**{rust}**"
            else:
                reference = f"**{reference}**"
        if has_cpp and r.scipy is not None:
            reference += SCIPY_MARK
        ratio = radius = accuracy.NA
        if (estimate := r.ratio) is not None:
            ratio, radius = ratio_cells(estimate)
        rows.append(
            (
                f"`{timing_name(r.spec.name)}`",
                r.domain,
                f"{r.inputs:,}",
                rust,
                reference,
                ratio,
                radius,
            )
        )
    kept = [
        i
        for i, column in enumerate(zip(*rows, strict=True))
        if any(cell != accuracy.NA for cell in column)
    ]
    alignment = ("---", "---", "---:", "---:", "---:", "---:", ":---")
    return "\n".join(
        row(*(cells[i] for i in kept)) for cells in (columns, alignment, *rows)
    )


def render(
    results: list[Result],
    points: int,
    cpu: str,
    affinity: str,
    rustc: str,
    gxx: str | None,
) -> str:
    compared = [(r, ratio) for r in results if (ratio := r.ratio) is not None]
    scipy_count = sum(r.scipy is not None for r, _ in compared)
    spreads = [
        timing.spread
        for r in results
        for timing in (r.rust, r.reference)
        if timing is not None
    ]
    out = [
        HEADER.format(
            short=accuracy.XSF_COMMIT[:7],
            commit=accuracy.XSF_COMMIT,
            points=points,
            bad=accuracy.BAD_MARK,
            good=FAST_MARK,
            na=accuracy.NA,
            scipy_mark=SCIPY_MARK,
            cpp_count=len(compared) - scipy_count,
            scipy_count=scipy_count,
            slow=SLOW_RATIO,
            fast=1 / SLOW_RATIO,
            spread=f"{median(spreads):.2%}" if spreads else accuracy.NA,
            slower=sum(ratio.mark == accuracy.BAD_MARK for _, ratio in compared),
            faster=sum(ratio.mark == FAST_MARK for _, ratio in compared),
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
            affinity=affinity,
            rustc=rustc,
            cpp_compiler=cpp_compiler,
            seconds=MIN_SECONDS,
            repeats=REPEATS,
            batch=SCIPY_BATCH_POINTS,
            pass_seconds=SCIPY_PASS_SECONDS,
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


def scipy_call(
    spec: specs.Spec, dom: specs.Domain
) -> Callable[[list[accuracy.Args]], scipy_funcs.Values] | None:
    if spec.name not in scipy_funcs.FUNCS:
        return None
    return scipy_funcs.adapter(spec.name, dom.note)


class ScipyCallError(RuntimeError):
    """An error raised by the SciPy call itself."""


SCIPY_ERRORS: Final = (
    ArithmeticError,
    RuntimeError,
    TypeError,
    ValueError,
    sp.SpecialFunctionError,
)


def time_scipy(
    f: Callable[..., object],
    cols: tuple[np.ndarray, ...],
    grouped: bool,
    batch_points: int,
) -> Timing:
    deadline = time.perf_counter() + BUDGET
    groups: list[tuple[tuple[np.ndarray, ...], tuple[int, ...]]] = []
    if grouped:
        *group_cols, scalars = cols
        for value in np.unique(scalars):
            mask = scalars == value
            groups.append((tuple(col[mask] for col in group_cols), (int(value),)))
    else:
        groups.append((cols, ()))

    def prepare_batches(
        max_tiles: int,
    ) -> list[tuple[tuple[np.ndarray | int, ...], int]]:
        """The batches of calls and their numbers of points."""
        prepared: list[tuple[tuple[np.ndarray | int, ...], int]] = []
        for arrays, scalar in groups:
            size = len(arrays[0])
            if size > batch_points:
                for i in range(0, size, batch_points):
                    chunk = tuple(col[i : i + batch_points] for col in arrays)
                    prepared.append(((*chunk, *scalar), len(chunk[0])))
            else:
                tiles = min(max_tiles, batch_points // size)
                if tiles > 1:
                    arrays = tuple(np.tile(col, tiles) for col in arrays)
                prepared.append(((*arrays, *scalar), size * tiles))
        return prepared

    def elapsed(count: int) -> float:
        end = start = time.perf_counter()
        if start >= deadline:
            raise TimeoutError(f"exceeded {BUDGET:g} s timing budget")
        for _ in range(count):
            for batch, _ in batches:
                try:
                    f(*batch)
                except SCIPY_ERRORS as error:
                    raise ScipyCallError(str(error)) from error
                end = time.perf_counter()
                if end > deadline:
                    raise TimeoutError(f"exceeded {BUDGET:g} s timing budget")
        return end - start

    batches = prepare_batches(1)
    # The seconds to the end of each batch of the first pass, up to the first past
    # SCIPY_PASS_SECONDS.
    start = time.perf_counter()
    ends: list[float] = []
    for batch, _ in batches:
        try:
            f(*batch)
        except SCIPY_ERRORS as error:
            raise ScipyCallError(str(error)) from error
        ends.append(time.perf_counter() - start)
        if ends[-1] > SCIPY_PASS_SECONDS:
            break
    if len(ends) < len(batches):
        # Time a slow reference on the leading batches whose REPEATS passes fit the budget,
        # leaving one pass spare.
        fit = (deadline - time.perf_counter() - SCIPY_PASS_SECONDS) / REPEATS
        if not (kept := bisect.bisect_right(ends, fit)):
            raise TimeoutError(f"exceeded {BUDGET:g} s timing budget")
        batches = batches[:kept]
    probe = ends[len(batches) - 1]
    size = sum(n for _, n in batches)
    # Cap repetition using the time for one pass over all of the distinct inputs.
    max_tiles = int(PROBE_SECONDS / probe) if probe else batch_points
    if max_tiles > 1:
        batches = prepare_batches(max_tiles)
        tiled_size = sum(n for _, n in batches)
        if tiled_size > size:
            probe = elapsed(1)
        size = tiled_size

    count = 1
    while probe < PROBE_SECONDS:
        count *= 2
        probe = elapsed(count)
    count = math.ceil(count * MIN_SECONDS / probe)
    return Timing.from_runs([elapsed(count) for _ in range(REPEATS)], size * count)


def scipy_timing(
    spec: specs.Spec, dom: specs.Domain, xs: list[accuracy.Args], desc: str
) -> Timing | None:
    if (adapter := scipy_call(spec, dom)) is None:
        return None
    # grouped by the scalar last argument
    grouped = isinstance(adapter, scipy_funcs.ScalarLastCall)
    if isinstance(adapter, (scipy_funcs.ColumnCall, scipy_funcs.ScalarLastCall)):
        f = adapter.f
        ints = () if grouped else adapter.ints
        cols = scipy_funcs.columns(xs, ints, adapter.pairs, f32=spec.f32)
    else:
        # The remaining accuracy adapters call SciPy separately for each input.
        # Keep variable-length arguments together when batching and tiling.
        f = adapter
        cols = (np.fromiter(xs, dtype=object),)
    batch_points = (
        SCIPY_MULTIVARIATE_BATCH_POINTS
        if spec.func in {"multivariate_normal_cdf", "multivariate_t_cdf"}
        else SCIPY_BATCH_POINTS
    )
    with np.errstate(all="ignore"), warnings.catch_warnings(action="ignore"):
        try:
            # Time the full call regardless of the requested output.
            return time_scipy(f, cols, grouped, batch_points)
        except (ScipyCallError, TimeoutError) as error:
            accuracy.log(f"{spec.name} [{desc}]: SciPy timing unavailable ({error})")
            return None


def measure(
    chosen: list[specs.Spec], rust: list[str], cpp: list[str], points: int, seed: str
) -> Iterator[Result]:
    started: set[str] = set()
    seen: set[tuple[str, str]] = set()
    for spec in chosen:
        if spec.section not in started:
            accuracy.log(f"measuring {spec.section}")
            started.add(spec.section)
        label = timing_name(spec.name)
        for i, dom in enumerate(spec.domains):
            # Use the first output available on this domain (not always .0).
            domain = dom.pretty(spec.args)
            key = label, domain
            if key in seen:
                continue
            seen.add(key)
            desc = dom.desc(spec.args)
            seed_i = domain_seed(seed, spec.name, desc)
            xs = sample(spec.name, i, min(points, dom.bench_n or points), seed_i)
            inp = accuracy.dump_input([(dom.call or spec.func, x) for x in xs])
            has_cpp = spec.cpp and dom.cpp
            cmds = [rust, cpp] if has_cpp else [rust]
            # Each program gets its own repeat count, so neither exceeds the budget.
            counts = [repetitions(cmd, inp) for cmd in cmds]
            runs = (
                round_seconds(
                    [[*cmd, str(n)] for cmd, n in zip(cmds, counts, strict=True)], inp
                )
                if all(counts)
                else None
            )
            rust_timing, cpp_timing = None, None
            if runs is None or not all(map(min, runs)):
                accuracy.log(f"{spec.name} [{desc}]: timing unavailable")
            else:
                rust_timing, *other = (
                    Timing.from_runs(seconds, len(xs) * n)
                    for seconds, n in zip(runs, counts, strict=True)
                )
                cpp_timing = other[0] if other else None
            scipy = None if has_cpp else scipy_timing(spec, dom, xs, desc)
            if scipy is not None and dom.note == "kt_arb":
                domain += "<br>SciPy normal approximation"
            yield Result(spec, domain, len(xs), rust_timing, cpp_timing, scipy)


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
    outputs: dict[str, list[str]] = {}
    for s in specs.SPECS:
        if "." in s.func:
            for name in {s.func.partition(".")[0], timing_name(s.name)}:
                outputs.setdefault(name, []).append(s.name)
    selected = fuzz_diff.select(
        ap, [name for f in opts.functions for name in outputs.get(f, [f])]
    )
    titles: set[str] = set()
    if opts.section is not None and not (
        titles := accuracy.section_titles(opts.section)
    ):
        ap.error(f"unknown section: {opts.section}")
    chosen = [
        s
        for s in selected
        if s.domains and (opts.section is None or s.section in titles)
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
    with measurement_lock():
        affinity = pin_cpu()
        with turbo_off() as turbo:
            results = list(measure(chosen, rust, cpp, points, opts.seed))
    rustc = os.environ.get("RUSTC", os.environ.get("CARGO_BUILD_RUSTC", "rustc"))
    rustc_version = subprocess.check_output([rustc, "--version"], text=True).strip()
    gxx = compiler.version.splitlines()[0] if compiler is not None else None
    md = render(
        results, points, cpu_model(), f"{affinity}. Turbo {turbo}", rustc_version, gxx
    )
    if opts.functions or opts.section is not None:
        print(md, end="")
    else:
        PERFORMANCE.write_text(md, encoding="utf-8")
        accuracy.log(f"wrote {PERFORMANCE}")


if __name__ == "__main__":
    main()
