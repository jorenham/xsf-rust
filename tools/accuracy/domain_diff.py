"""Compare the accuracy of the working tree (or `--head`) with a base revision over whole domains.

Each domain of the specs of `specs.py` is sampled at `--points` scrambled Sobol points (rounded
up to a power of 2, and lowered so that all domains have at most `--max-inputs`), which its
distributions map into the domain; repeated inputs count once. A sampler that runs out of
coordinates of its point (e.g. when it rejects draws) draws pseudo-randomly instead. The inputs
of each domain are cached in `.cache/domain-diff/`, keyed by the sources and versions that
the sampling depends on, as some samplers are slow (e.g. those that compute by mpmath). With
`--affected`, changes to the root manifest, lockfile or build script, or to the dump's manifest,
Rust sources or build script (or its own lockfile, in older revisions), select all specs. Changes
under `src/` select the specs that depend on the changed files (see `affected.py`). `--shard K/N`
takes the K-th of N parts of the selected specs with about as much timing each, as estimated from
the times per call in `docs/performance.md`, with the same inputs per domain as the full selection.

Both revisions are evaluated with the dump programs of `fuzz_diff.py`. The references (as
`fuzz_diff.ref`) of all inputs whose results differ and are of (a) or (b), and of a sample of at
most `--max-refs` of the other inputs that need a reference, are cached by input in
`.cache/domain-diff/`. Above that limit, the sample keeps the inputs with the smallest hashes of the
domain seed and the input's index within that domain. An input in the sample got better or worse if
`fuzz_diff.verdict` says so and one of its errors is at least `ACCURATE`, or if only one
otherwise accurate result matches the reference's zeros and underflow behavior. The
"better" column also counts NaN to `None` changes. The peak errors are those of the sample. The
table has a row per domain, and `.cache/domain-diff.tsv` has the inputs that got worse, fail, panic,
change between `None` and NaN, or whose reference failed.
A dump of a revision before the `None` marker prints NaN for `None` (see `fuzz_diff.py`).

Exit with 1 if a domain has

- (a) a base value (including infinity) with a base error of at most `NAN_BASE`, and a head
  result that is NaN, `None` or a panic,
- (b) a base NaN or `None` and a head value (including infinity) with a head error above
  `NAN_HEAD`,
- (c) a net loss in the reference sample, where `worse - better > SIGMAS * sqrt(worse + better)`.
  This approximates a sign test with more than `SIGMAS` standard deviations. A loss in one
  domain fails whatever the gains in the others, but a few losses among many gains do not
  (the inputs of one Sobol net are not independent),
- (d) a new panic,
- (e) a sampled pair with a finite head error above `LARGE_ERROR` (for f32, as many f32
  epsilons) and at least `LARGE_FACTOR` times the base error, or with base error below 1 and
  head error at least 1. A head error of at most `CONDITIONED_ERROR` is waived (marked
  "conditioned") in a domain of `specs.root_domain` with `unique=True` if the head is positive,
  finite, and solves the equation for a p within `BACKWARD_ULPS` ulps of the input p, as checked
  within `BACKWARD_BUDGET` seconds for the domain. Only such domains qualify, as elsewhere the
  head could solve it on a branch other than the reference's,
- (f) a base `None` and a head NaN.

Otherwise exit with 2 if a comparison could not be made: a spec was skipped (a revision that
failed, e.g. unsupported or timed out; a timeout is retried once if the other revision
succeeded), the reference of an input of (a) or (b) failed or is NaN (marked "?" in "fails"),
a sampled reference timed out and could hide (e), or the sampled inputs without a reference
would make (c) a net loss if they all got worse. The last two cases are marked with the count
of missing sampled references. (c) fails only if it holds when they all got better. Each bound
counts only the inputs that can vote that way.

The "time" column is the head/base ratio of the time of the calls (not of the startup or the
parsing), as the dump programs measure with the option `time`: the least of interleaved runs per
revision, of at least `REPEATS` pairs, and of up to `ROUNDS` while the ratio exceeds `SLOWDOWN`,
within `BUDGET` seconds of wall-clock; a ratio above `SLOWDOWN` is measured again from scratch
and cleared only by a complete second measurement. Before pairing, calibrate a shared loop count
for both revisions using `MIN_SECONDS` as the base timing floor. Later runs use the same count
regardless of duration. It is "-" if calibration fails, a run panics, the least base time
is zero, fewer than `REPEATS` pairs fit in the budget, or a revision lacks `time N`.
Both revisions run on the same CPU when affinity can be set.

A domain with a ratio above `SLOWDOWN` (marked "SLOW") is timed again after the other specs, in a
row whose domain ends with "(rerun)", within `RERUN_BUDGET`, until one confirms a slowdown. Exit
with 3 if there is no failure, but a rerun ratio is above `SLOWDOWN`, and else with 4 if a rerun has
no ratio ("UNCONFIRMED"), even if a comparison is inconclusive. The precedence is FAIL (1) over SLOW
(3) over UNCONFIRMED (4) over INCONCLUSIVE (2). CI fails on SLOW unless the PR has the label
`allow:slowdown` (re-run the job after adding or removing it), and on UNCONFIRMED.

With `--phase accuracy` or `--phase timing`, only the accuracy (exit codes 1 and 2) or the timing
(exit codes 3 and 4) is compared, and without it both are; the timing samples the same inputs and
runs the calls, but discards their values (and looks up or computes no references), and its table
has only the counts of the inputs and the "time" column.
"""

import argparse
import cmath
import contextlib
import fcntl
import functools
import hashlib
import inspect
import json
import math
import multiprocessing
import os
import random
import re
import subprocess
import sys
import time
import zlib
from collections import Counter, defaultdict
from collections.abc import Callable, Generator, Iterator
from concurrent.futures import ThreadPoolExecutor
from multiprocessing.pool import Pool
from pathlib import Path
from typing import Final, NamedTuple, override

import affected
import flint
import fuzz_diff
import mpmath as mp
import numpy as np
import scipy
import specs
from binary32 import F32_EPS
from fuzz_diff import Value
from scipy.stats import qmc

import accuracy

NAN_BASE: Final = 1e-3
NAN_HEAD: Final = 1e-2
SIGMAS: Final = 3
ACCURATE: Final = 1e-13
LARGE_ERROR: Final = 4e-13
LARGE_FACTOR: Final = 10
# (e) for the backward error: a correctly rounded root may shift p by an ulp or so, and the CDFs
# that the roots invert are only accurate to a few ulps themselves
BACKWARD_ULPS: Final = 8
# (e) waives no larger head error: however ill-conditioned, a root keeps half its digits
CONDITIONED_ERROR: Final = math.sqrt(sys.float_info.epsilon)
# (e) a backward error takes milliseconds; this bounds those that hang
BACKWARD_BUDGET: Final = 10
MIN_POINTS: Final = 2**10
# In a master/self run with 16384 inputs per domain, ratios for runs of at least 30 ms
# stayed in 0.9 to 1.15. Shorter runs reached 1.6, so batch their calls before comparing.
REPEATS: Final = 3
BUDGET: Final = 10  # seconds of wall-clock per domain; REPEATS pairs of runs of 1 s fit
ROUNDS: Final = 8
# seconds of wall-clock for all reruns (the slowest CI shards take about 4 of their 5 min)
RERUN_BUDGET: Final = 60
MIN_SECONDS: Final = 0.03
SLOWDOWN: Final = 1.25
# seconds between the logged running totals, so that a cancelled run keeps them
PROGRESS_SECONDS: Final = 60.0
CACHE: Final = accuracy.CACHE / "domain-diff"
TSV: Final = accuracy.OUT / "domain-diff.tsv"
# the times per call that weigh the shards
PERFORMANCE: Final = accuracy.ROOT / "docs" / "performance.md"
COLUMNS: Final = (
    "function",
    "domain",
    "differ / inputs",
    "better",
    "worse",
    "peak",
    "value -> NaN/None/panic",
    "NaN/None -> value",
    "panics",
    "fails",
    "time",
)
SIDES: Final = ("base", "head")
# the wall-clock seconds of each phase and the coverage, logged at the end
TIMES: Final = defaultdict[str, float](float)
COUNTS: Final = Counter[str]()


@contextlib.contextmanager
def timed(phase: str) -> Generator[None]:
    start = time.monotonic()
    try:
        yield
    finally:
        TIMES[phase] += time.monotonic() - start


def columns(phase: str | None) -> tuple[str, ...]:
    """The columns of the table with `--phase`."""
    match phase:
        case "accuracy":
            return COLUMNS[:-1]
        case "timing":
            return (*COLUMNS[:2], "inputs", COLUMNS[-1])
    return COLUMNS


def times() -> str:
    return ", ".join(f"{phase} {t:.1f} s" for phase, t in TIMES.items())


class Quasi(random.Random):
    """A `Random` whose `random()` returns the coordinates in `coords` in turn, then
    pseudo-random numbers, so that `Domain.sample` maps a Sobol point into the domain."""

    # (`Domain.sample` must draw only through `random()` and `_randbelow`, as `uniform`,
    # `choice` and `randint` do)

    coords: Iterator[float] = iter(())

    @override
    def random(self) -> float:
        u = next(self.coords, None)
        return super().random() if u is None else u

    def _randbelow(self, n: int) -> int:
        # (monotone in `random()`, unlike the default of a subclass without `getrandbits`)
        return min(int(self.random() * n), n - 1)


def key(args: accuracy.Args) -> str:
    """The inputs as the dump programs read them, which keeps the signs of zeros."""
    return " ".join(map(repr, args))


def sample(name: str, i: int, n: int, seed: int) -> list[accuracy.Args]:
    """The distinct inputs of domain `i` of the spec `name`, including its edge inputs and
    `n` Sobol points (rounded up to a power of 2), cached by arguments, sources and versions."""
    m = (n - 1).bit_length()
    src = [
        name,
        i,
        m,
        seed,
        inspect.getsource(sample),
        inspect.getsource(Quasi),
        inspect.getsource(key),
        np.__version__,
        scipy.__version__,
        mp.__version__,
        flint.__version__,
        # (the contents of specs.py, for the domains and their samplers)
        hashlib.sha1(Path(specs.__file__).read_bytes()).hexdigest(),
    ]
    digest = hashlib.sha1(json.dumps(src).encode()).hexdigest()
    path = CACHE / f"sample-{name}-{digest}.json"
    # (JSON keeps the signs of zeros and ints apart from floats)
    with contextlib.suppress(OSError, json.JSONDecodeError):
        return [tuple(x) for x in json.loads(path.read_text())]
    # (set per task, for the worker processes)
    mp.mp.dps = specs.DPS
    spec = specs.BY_NAME[name]
    dom = spec.domains[i]
    # (a value and a sign per argument, as for `LU(..., sign=0)`)
    points = qmc.Sobol(2 * len(spec.args), rng=seed).random_base2(m)
    rng = Quasi(seed)
    xs = {key(x): x for x in dom.edges}
    for p in points:
        rng.coords = iter(p.tolist())
        x = dom.sample(rng)
        xs[key(x)] = x
    inputs = list(xs.values())
    accuracy.write(path, inputs)
    return inputs


def missing(y: Value) -> bool:
    return y == accuracy.UNSUPPORTED or (y is not None and cmath.isnan(y))


def bad(y: Value) -> bool:
    """NaN, an unsupported result or a panic."""
    return y is None or missing(y)


def error(y: Value, r: accuracy.Ref, spec: specs.Spec) -> float:
    return (
        math.inf
        if y is None or y == accuracy.UNSUPPORTED
        else accuracy.error(y, r, f32=spec.f32, componentwise=spec.componentwise)
    )


def load(path: Path) -> dict[str, accuracy.Ref]:
    try:
        return json.loads(path.read_text())
    except OSError, json.JSONDecodeError:
        return {}


def references(
    spec: specs.Spec, args: list[accuracy.Args], pool: Pool
) -> list[accuracy.Ref | str]:
    """The references of `args`, cached by input, in a file of the spec keyed by the sources
    of the references and the versions."""
    if not args:
        return []
    arb = fuzz_diff.ARB.get(spec.name)
    # (the name of a method of flint, whose repr has its address)
    arb_src = (
        inspect.getsource(arb)
        if inspect.isfunction(arb)
        else getattr(arb, "__qualname__", None)
    )
    src = [
        accuracy.ref_key(spec, []),
        inspect.getsource(accuracy.ref_task),
        inspect.getsource(fuzz_diff),
        arb_src,
        flint.__version__,
        spec.complex,
        # (the contents of specs.py, for globals that the reference key misses)
        hashlib.sha1(Path(specs.__file__).read_bytes()).hexdigest(),
    ]
    digest = hashlib.sha1(json.dumps(src).encode()).hexdigest()
    path = CACHE / f"{spec.name}-{digest}.json"
    cache = load(path)
    keys = [key(a) for a in args]
    todo = {k: a for k, a in zip(keys, args, strict=True) if k not in cache}
    new: dict[str, accuracy.Ref | str] = {}
    COUNTS["cached references"] += len(keys) - len(todo)
    COUNTS["reference cache misses"] += len(todo)
    if todo:
        accuracy.log(f"{spec.name}: computing {len(todo)} references")
        tasks = [(spec.name, a) for a in todo.values()]
        new = dict(zip(todo, pool.map(fuzz_diff.ref, tasks, chunksize=1), strict=True))
        # (merged with what concurrent runs wrote, and renamed into place, under a lock)
        with path.with_suffix(".lock").open("w") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            merged = load(path) | {k: r for k, r in new.items() if isinstance(r, list)}
            accuracy.write(path, merged)
    return [cache[k] if k in cache else new[k] for k in keys]


def backward(task: tuple[str, int, accuracy.Args, float, float]) -> float:
    """The `Domain.backward` of a root of domain `d` of a spec, or NaN if it failed or did not
    finish by the `time.monotonic()` deadline."""
    name, d, args, root, deadline = task
    f = specs.BY_NAME[name].domains[d].backward
    assert f is not None
    if (left := deadline - time.monotonic()) <= 0:
        return math.nan
    try:
        with accuracy.time_limit(left):
            mp.mp.dps = specs.DPS
            return f(args, root)
    except Exception:  # noqa: BLE001
        return math.nan


def net_loss(worse: int, better: int) -> bool:
    return worse - better > SIGMAS * math.sqrt(worse + better)


def fmt(x: float | None) -> str:
    return "-" if x is None else f"{x:.1e}"


def parse_seconds(out: str) -> float | None:
    """The duration printed by a dump program in the mode `time`, if it is one."""
    try:
        t = float(out)
    except ValueError:
        return None
    return t if math.isfinite(t) and t >= 0 else None


@functools.cache
def has_time(exe: Path) -> bool:
    """Whether `exe` validates the count in `time N`. Older runners ignore it."""
    try:
        accuracy.feed([str(exe), "xsf", "time", "0"], "", fuzz_diff.RUN_TIMEOUT)
    except subprocess.CalledProcessError as e:
        return "N must be a positive integer" in (e.stderr or "")
    except subprocess.SubprocessError:
        pass
    return False


@contextlib.contextmanager
def same_cpu() -> Generator[None]:
    """Keep timing subprocesses on one CPU where affinity is supported."""
    cpus = None
    try:
        if hasattr(os, "sched_getaffinity"):
            with contextlib.suppress(OSError):
                cpus = os.sched_getaffinity(0)
                os.sched_setaffinity(0, {min(cpus)})
        yield
    finally:
        if cpus is not None:
            with contextlib.suppress(OSError):
                os.sched_setaffinity(0, cpus)


def seconds(
    exes: list[Path], lines: list[fuzz_diff.Line], until: float = math.inf
) -> list[float] | None:
    """The least measured time for each revision, or None (see the module docstring), measured
    before the `time.monotonic()` value `until`."""
    if not all(has_time(exe) for exe in exes):
        return None
    best = None
    # Only a second, complete measurement can clear a slowdown.
    for _ in range(2):
        with same_cpu():
            times = round_seconds(
                [[str(exe), "xsf", "time"] for exe in exes],
                accuracy.dump_input(lines),
                enough=lambda best: best[1] <= SLOWDOWN * best[0],
                min_first=MIN_SECONDS,
                until=until,
            )
        if times is None or min(times[0]) == 0:
            break
        best = list(map(min, times))
        if best[1] <= SLOWDOWN * best[0]:
            break
    return best


def timed_seconds(cmd: list[str], inp: str, deadline: float) -> float | None:
    if (left := deadline - time.monotonic()) <= 0:
        raise subprocess.TimeoutExpired(cmd, 0)
    t = parse_seconds(accuracy.feed(cmd, inp, left))
    if t is not None and time.monotonic() > deadline:
        raise subprocess.TimeoutExpired(cmd, left)
    return t


def calibrate(
    cmd: list[str], inp: str, minimum: float, deadline: float
) -> tuple[int, float] | None:
    """Choose a shared loop count and return its first base measurement."""
    loops = 1
    t = timed_seconds(cmd, inp, deadline)
    # A single pass can be slower per call than a batch, so allow one correction.
    for _ in range(2):
        if t is None or t == 0:
            return None
        if t >= minimum:
            break
        loops = math.ceil(1.5 * minimum * loops / t)
        t = timed_seconds([*cmd, str(loops)], inp, deadline)
    return (loops, t) if t is not None and t >= minimum else None


def round_seconds(
    cmds: list[list[str]],
    inp: str,
    *,
    enough: Callable[[list[float]], bool] | None = None,
    min_first: float | None = None,
    until: float = math.inf,
) -> list[list[float]] | None:
    """Time the commands in alternating order, returning the times of each over the complete
    rounds.

    `min_first` requires commands that honor a trailing `time N` count. Use the floor to
    calibrate a shared count on the first command and reuse its measurement in round one.
    After `REPEATS` rounds, stop if `enough` holds for the least times or is absent. A timeout
    keeps the complete rounds if there are at least `REPEATS`. The timing ends after `BUDGET`
    seconds, or at the `time.monotonic()` value `until`.
    """
    times: list[list[float]] = [[] for _ in cmds]
    order = range(len(cmds))
    deadline = min(time.monotonic() + BUDGET, until)
    first_order = order
    if min_first is not None and cmds:
        try:
            batch = calibrate(cmds[0], inp, min_first, deadline)
        except subprocess.SubprocessError:
            return None
        if batch is None:
            return None
        loops, t = batch
        times[0].append(t)
        if loops > 1:
            cmds = [[*cmd, str(loops)] for cmd in cmds]
        first_order = order[1:]

    for i in range(ROUNDS):
        # Alternate the order, as the first of two runs may be slower.
        indices = first_order if i == 0 else (reversed(order) if i % 2 else order)
        for j in indices:
            try:
                t = timed_seconds(cmds[j], inp, deadline)
            except subprocess.TimeoutExpired:
                return [ts[:i] for ts in times] if i >= REPEATS else None
            except subprocess.SubprocessError:
                return None
            if t is None:
                return None
            times[j].append(t)
        if i + 1 >= REPEATS and (enough is None or enough(list(map(min, times)))):
            break
    return times


class Comparison(NamedTuple):
    rows: list[list[str]]
    flagged: list[tuple[float, str]]
    failed: bool
    inconclusive: bool
    # the domain and inputs of each domain that got slower
    slow: list[tuple[str, list[fuzz_diff.Line]]]


def print_rows(rows: list[list[str]]) -> None:
    for row in rows:
        cells = (cell.replace("|", r"\|") for cell in row)
        print("|", " | ".join(cells), "|", flush=True)


def ratio_cell(ratio: float | None) -> str:
    return "-" if ratio is None else f"{ratio:.2f}x" + " SLOW" * (ratio > SLOWDOWN)


def rerun_slow(
    slow: list[tuple[str, str, list[fuzz_diff.Line]]], exes: list[Path], width: int
) -> tuple[bool, bool]:
    """Whether a rerun of a domain that got slower is slower too, and whether one has no ratio,
    with the rows of the reruns, of `width` cells, up to the first that is slower."""
    deadline = time.monotonic() + RERUN_BUDGET
    slower = unconfirmed = False
    for name, desc, lines in slow:
        times = seconds(exes, lines, deadline) if time.monotonic() < deadline else None
        ratio = None if times is None else times[1] / times[0]
        slower |= ratio is not None and ratio > SLOWDOWN
        unconfirmed |= ratio is None
        print_rows([[name, f"{desc} (rerun)", *["-"] * (width - 3), ratio_cell(ratio)]])
        if slower:
            break
    return slower, unconfirmed


def evaluate(
    side: str, exe: Path, lines: list[fuzz_diff.Line], chunks: int = 1
) -> list[Value] | str:
    """The results of `fuzz_diff.evaluate`, in up to `chunks` concurrent runs of every
    `chunks`-th line (which spreads a slow domain), or the failure of a single run."""
    n = max(1, min(chunks, len(lines)))
    with timed(f"{side} values (overlapping)"):
        with ThreadPoolExecutor(n) as threads:
            parts = [lines[j::n] for j in range(n)]
            res = list(threads.map(fuzz_diff.evaluate, [exe] * n, parts))
        values: list[Value] = [None] * len(lines)
        for j, ys in enumerate(res):
            if isinstance(ys, str):
                # (with the time budget and the failure of a single run)
                return fuzz_diff.evaluate(exe, lines) if n > 1 else ys
            values[j::n] = ys
        return values


# the functions whose outputs the dump programs compute by separate calls (S(z) and C(z))
SEPARATE_OUTPUTS: Final = frozenset({"fresnel_zeros"})


def domain_seed(seed: str, name: str, desc: str) -> int:
    """The seed of the domain `desc` of the spec `name`."""
    return zlib.crc32(f"{seed}:{name}: {desc}".encode())


def timing_name(name: str) -> str:
    """The name of a spec without its output index, as one call times all its outputs, unless
    its outputs are separate calls (`SEPARATE_OUTPUTS`)."""
    if name.split(".")[0] in SEPARATE_OUTPUTS:
        return name
    return re.sub(r"\.\d+(?=#|$)", "", name)


def call_seconds(report: str) -> dict[str, list[float]]:
    """The seconds per call of xsf-rust in each domain of each spec of a `performance.md`, with 0
    where it has no time."""
    outputs: dict[tuple[str, str], list[str]] = defaultdict(list)
    for s in specs.SPECS:
        if (label := timing_name(s.name)) != s.name:
            for dom in s.domains:
                outputs[label, dom.pretty(s.args)].append(s.name)
    out: dict[str, list[float]] = {}
    col = 0
    for line in report.splitlines():
        cells = [c.strip() for c in re.split(r"(?<!\\)\|", line.strip("|"))]
        if "xsf-rust (ns)" in cells:
            col = cells.index("xsf-rust (ns)")
        elif line.startswith("| `"):
            ns = cells[col].strip("*").replace(",", "")
            secs = float(ns) * 1e-9 if ns.replace(".", "").isdigit() else 0.0
            label = cells[0].strip("`")
            domain = cells[1].replace(r"\|", "|")
            for name in outputs.get((label, domain), [label]):
                out.setdefault(name, []).append(secs)
    return out


def shards(
    chosen: list[specs.Spec], n: int, points: int, report: str
) -> dict[str, int]:
    """The shard of each spec, the one with the least estimated timing so far, the slowest first.

    A domain takes about a calibration run and `REPEATS` pairs of runs of its `points` calls, each
    of at least `MIN_SECONDS`, within `BUDGET`.
    """
    calls = call_seconds(report)
    cost = {
        s.name: sum(
            min(BUDGET, (1 + 2 * REPEATS) * max(MIN_SECONDS, points * t))
            # (with the minimum runs for a domain without a time)
            for t in (calls.get(s.name, []) + [0.0] * len(s.domains))[: len(s.domains)]
        )
        for s in chosen
    }
    loads = [0.0] * n
    owner: dict[str, int] = {}
    for s in sorted(chosen, key=lambda s: (-cost[s.name], s.name)):
        owner[s.name] = loads.index(min(loads))
        loads[owner[s.name]] += cost[s.name]
    return owner


def compare(
    spec: specs.Spec,
    samples: list[list[accuracy.Args]],
    exes: list[Path],
    pool: Pool,
    opts: argparse.Namespace,
) -> Comparison:
    """The rows of the domains of `spec` with the inputs `samples`, its flagged inputs (as TSV
    lines, with their head errors), whether it fails, whether it is inconclusive, and the domains
    that got slower."""
    lines: list[fuzz_diff.Line] = []
    spans: list[range] = []
    descs = [d.desc(spec.args) for d in spec.domains]
    for dom, xs in zip(spec.domains, samples, strict=True):
        spans.append(range(len(lines), len(lines) + len(xs)))
        lines += [(dom.call or spec.func, x) for x in xs]
    # (no values for the timing)
    res: list[list[Value] | str] = [[], []]
    if opts.phase != "timing":
        # (both revisions at once, so also timed together)
        # (each in chunks, so that both together use about `--jobs` processes)
        chunks = max(1, opts.jobs // len(exes))
        with timed("values (both sides, elapsed)"):
            with ThreadPoolExecutor() as threads:
                res = list(
                    threads.map(
                        evaluate, SIDES, exes, [lines] * len(exes), [chunks] * len(exes)
                    )
                )
            # a timeout of one revision only is probably the load of the machine, so it gets a
            # retry
            timed_out = [y == "timeout" for y in res]
            if sum(timed_out) == 1 and not any(
                isinstance(y, str) and y != "timeout" for y in res
            ):
                i = timed_out.index(True)
                res[i] = evaluate(SIDES[i], exes[i], lines, chunks)
    skipped: dict[range, list[str]] = {}
    terminal = any(isinstance(y, str) and y != "unsupported" for y in res)
    for i in (i for i, y in enumerate(res) if y == "unsupported" and not terminal):
        values: list[Value] = []
        for span in spans:
            out = evaluate(SIDES[i], exes[i], lines[span.start : span.stop])
            if isinstance(out, str):
                skipped.setdefault(span, ["ok", "ok"])[i] = out
                out = [None] * len(span)
            values.extend(out)
        res[i] = values

    def skipped_row(desc: str, status: list[str]) -> list[str]:
        # The reason takes the place of the counts.
        note = f"skipped: base {status[0]}, head {status[1]}"
        return [spec.name, desc, note, *["-"] * (len(columns(opts.phase)) - 3)]

    b, h = res
    if isinstance(b, str) or isinstance(h, str):
        status = [y if isinstance(y, str) else "ok" for y in (b, h)]
        accuracy.log(f"{spec.name}: skipped, base {status[0]}, head {status[1]}")
        return Comparison([skipped_row("-", status)], [], False, True, [])

    rows: list[list[str]] = []
    flagged: list[tuple[float, str]] = []
    failed = inconclusive = False
    slow: list[tuple[str, list[fuzz_diff.Line]]] = []
    for d, (dom, desc, span) in enumerate(zip(spec.domains, descs, spans, strict=True)):
        seed = domain_seed(opts.seed, spec.name, desc)
        if status := skipped.get(span):
            inconclusive = True
            rows.append(skipped_row(desc, status))
            continue
        time_cell: list[str] = []
        if opts.phase != "accuracy":
            with timed("timing"):
                times = seconds(exes, lines[span.start : span.stop])
            ratio = None if times is None else times[1] / times[0]
            COUNTS["timed"] += ratio is not None
            if ratio is not None and ratio > SLOWDOWN:
                slow.append((desc, lines[span.start : span.stop]))
            time_cell.append(ratio_cell(ratio))
        if opts.phase == "timing":
            rows.append([spec.name, desc, str(len(span)), *time_cell])
            continue
        COUNTS["evaluated"] += 1
        # the differing inputs, the candidates of (a) and (b), and a sample of the others
        diff = [i for i in span if fuzz_diff.differ(b[i], h[i], 0.0)]
        COUNTS["with differences"] += bool(diff)
        none_nan = {
            i: kind for i in diff if (kind := fuzz_diff.none_nan_verdict(b[i], h[i]))
        }
        none_to_nan = [i for i, kind in none_nan.items() if kind == "regressed"]
        nan_to_none = [i for i, kind in none_nan.items() if kind == "improved"]
        cand_a = [i for i in diff if not bad(b[i]) and bad(h[i])]
        cand_b = [i for i in diff if missing(b[i]) and not bad(h[i])]
        candidates = {*cand_a, *cand_b, *none_nan}
        rest = [i for i in diff if i not in candidates]
        rest = sorted(
            rest, key=lambda i: zlib.crc32(f"{seed}:{i - span.start}".encode())
        )[: opts.max_refs]
        ids = [*cand_a, *cand_b, *rest]
        if need := len(cand_a) + len(cand_b):
            accuracy.log(f"{spec.name}: {need} inputs of (a) or (b) need references")
        with timed("references (lookup and computation)"):
            refs = references(spec, [lines[i][1] for i in ids], pool)
        known = {i: r for i, r in zip(ids, refs, strict=True) if isinstance(r, list)}
        errs = {
            i: (error(b[i], r, spec), error(h[i], r, spec)) for i, r in known.items()
        }
        noref = set(ids) - known.keys()

        # (c), from the sample, also checking signs when only signed zeros differ
        sampled = {i: errs[i] for i in rest if i in errs}
        kinds: dict[int, str] = {}
        for i, e in sampled.items():
            x, y = b[i], h[i]
            kind = fuzz_diff.verdict(*e, f32=spec.f32)
            if (
                isinstance(x, complex | float)
                and isinstance(y, complex | float)
                and (x == y or kind == "both right" or max(e) < ACCURATE)
            ):
                kinds[i] = fuzz_diff.zero_verdict(x, y, known[i], f32=spec.f32)
            elif max(e) >= ACCURATE:
                kinds[i] = kind
        better = sum(k == "improved" for k in kinds.values())
        worse_ids = [i for i, k in kinds.items() if k == "regressed"]
        worse = len(worse_ids)
        # (as a multiple of the format's epsilon)
        large_error = LARGE_ERROR * (
            F32_EPS / sys.float_info.epsilon if spec.f32 else 1
        )
        large = [
            i
            for i, (eb, eh) in sampled.items()
            if large_error < eh < math.inf and eh >= LARGE_FACTOR * eb or eh >= 1 > eb
        ]
        roots = {
            i: y
            for i in large
            if dom.backward
            and sampled[i][1] <= CONDITIONED_ERROR
            and isinstance(y := h[i], float)
            and 0 < y < math.inf
        }
        deadline = time.monotonic() + BACKWARD_BUDGET
        tasks = [(spec.name, d, lines[i][1], y, deadline) for i, y in roots.items()]
        ulps = pool.map(backward, tasks, chunksize=1) if tasks else []
        conditioned = [
            i for i, u in zip(roots, ulps, strict=True) if u <= BACKWARD_ULPS
        ]
        large = [i for i in large if i not in conditioned]
        # inputs without a reference could vote for either side, except a side that is NaN or a
        # panic, whose error is infinite: a loss must hold if they all got better, and the domain
        # is inconclusive if they could still make one
        noref_rest = [i for i in rest if i in noref]
        maybe_worse = sum(not bad(b[i]) for i in noref_rest)
        maybe_better = sum(not bad(h[i]) for i in noref_rest)
        loss = net_loss(worse, better + maybe_better)
        # A single timed-out reference that could vote worse could also hide (e).
        timeouts = {i for i, r in zip(ids, refs, strict=True) if r == "timeout"}
        hidden = (not loss and net_loss(worse + maybe_worse, better)) or any(
            i in timeouts and not bad(b[i]) for i in noref_rest
        )
        peak = " -> ".join(
            fmt(max((e[j] for e in sampled.values()), default=None)) for j in (0, 1)
        )
        fail_a = [i for i in cand_a if i in errs and errs[i][0] <= NAN_BASE]
        fail_b = [i for i in cand_b if i in errs and errs[i][1] > NAN_HEAD]
        panics = [i for i in diff if h[i] is None and b[i] is not None]
        # (a NaN error comes from a NaN reference)
        unknown = any(
            i in noref or math.isnan(sum(errs[i])) for i in [*cand_a, *cand_b]
        )
        fails = "".join(
            c
            for c, bad in zip(
                "abcdef",
                (fail_a, fail_b, loss, panics, large, none_to_nan),
                strict=True,
            )
            if bad
        )
        failed |= bool(fails)
        inconclusive |= unknown or hidden
        rows.append(
            [
                spec.name,
                desc,
                f"{len(diff)} / {len(span)}",
                str(better + len(nan_to_none)),
                str(worse),
                peak,
                str(len(cand_a)),
                str(len(cand_b)),
                str(len(panics)),
                fails + "?" * unknown + f" ({len(noref_rest)} no ref)" * hidden,
                *time_cell,
            ]
        )

        labels = {
            "worse": worse_ids,
            "large regression": large,
            "conditioned": conditioned,
            "a": fail_a,
            "b": fail_b,
            "panic": panics,
            "None -> NaN": none_to_nan,
            "NaN -> None": nan_to_none,
            "no ref": noref,
        }
        notes: dict[int, list[str]] = {}
        for label, ids in labels.items():
            for i in ids:
                notes.setdefault(i, []).append(label)
        for i, note in sorted(notes.items()):
            show = [fuzz_diff.show_value(y) for y in (b[i], h[i])]
            eb, eh = errs.get(i, (math.nan, math.inf))
            ref = json.dumps(known[i][0]) if i in known else "-"
            cols = [
                spec.name,
                desc,
                key(lines[i][1]),
                *show,
                ref,
                fmt(eb),
                fmt(eh),
                ", ".join(note),
            ]
            flagged.append((eh, "\t".join(cols)))
    return Comparison(rows, flagged, failed, inconclusive, slow)


def positive(s: str) -> int:
    if (n := int(s)) < 1:
        raise argparse.ArgumentTypeError(f"must be at least 1: {s}")
    return n


def shard(s: str) -> tuple[int, int]:
    try:
        k, n = map(int, s.split("/"))
        if 1 <= k <= n:
            return k, n
    except ValueError:
        pass
    raise argparse.ArgumentTypeError("expected K/N with 1 <= K <= N")


def affected_names(base: str, head: str | None) -> set[str]:
    # Also read by .github/workflows/domain-diff.yml
    paths = (accuracy.HERE / "build-inputs.txt").read_text().splitlines()
    # Include both sides of renames and untracked files in the working tree.
    git = ["git", "-C", str(accuracy.ROOT)]
    revs = [base, head] if head else [base]
    diff = [*git, "diff", "--name-only", "--no-renames", "-z", *revs, "--", *paths]
    out = subprocess.check_output(diff, text=True)
    if not head:
        new = [*git, "ls-files", "-oz", "--exclude-standard", "--", *paths]
        out += subprocess.check_output(new, text=True)
    files = [accuracy.ROOT / f for f in out.split("\0") if f]
    return set(affected.affected(files, base, head))


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__.splitlines()[0] if __doc__ else None
    )
    fuzz_diff.add_comparison_args(ap)
    ap.add_argument(
        "--affected",
        action="store_true",
        help="select specs affected by src/ changes since --base; select all if a build input"
        " changed",
    )
    ap.add_argument(
        "--points",
        type=positive,
        default=2**14,
        help="inputs per domain (default: %(default)s)",
    )
    ap.add_argument(
        "--max-inputs",
        type=positive,
        help="lower --points to a power of 2 so that all domains have at most this many"
        " inputs (at least MIN_POINTS per domain)",
    )
    ap.add_argument(
        "--max-refs",
        type=positive,
        default=500,
        help="maximum references per domain for the sample (default: %(default)s)",
    )
    ap.add_argument(
        "--phase",
        choices=("accuracy", "timing"),
        help="compare only this (default: both)",
    )
    ap.add_argument(
        "--shard",
        type=shard,
        default=(1, 1),
        metavar="K/N",
        help="take the K-th of N parts with about as much timing each",
    )
    ap.add_argument("--seed", default="0", help="the seed of the inputs")
    ap.add_argument(
        "--jobs",
        type=positive,
        default=2,
        help="worker processes for sampling and references, and runs for the values",
    )
    opts = ap.parse_args()
    chosen = fuzz_diff.select(ap, opts.only)
    if opts.affected:
        names = affected_names(opts.base, opts.head)
        chosen = [s for s in chosen if s.func in names]
        if not chosen:
            print("no function is affected")
            sys.exit(0)
    if opts.max_inputs:
        each = opts.max_inputs // sum(len(s.domains) for s in chosen)
        if each < MIN_POINTS:
            ap.error(f"--max-inputs is below {MIN_POINTS} inputs per domain")
        opts.points = min(opts.points, 1 << (each.bit_length() - 1))
    k, n = opts.shard
    if n > 1:
        owner = shards(chosen, n, opts.points, PERFORMANCE.read_text(encoding="utf-8"))
        chosen = [s for s in chosen if owner[s.name] == k - 1]
        if not chosen:
            print("no spec is in this shard")
            sys.exit(0)
    fuzz_diff.CACHE.mkdir(parents=True, exist_ok=True)
    CACHE.mkdir(parents=True, exist_ok=True)
    mp.mp.dps = specs.DPS
    flagged: list[tuple[float, str]] = []
    failed = inconclusive = False
    slow: list[tuple[str, str, list[fuzz_diff.Line]]] = []
    with multiprocessing.Pool(opts.jobs, maxtasksperchild=500) as pool:
        # (in the worker processes, as some samplers compute their inputs, e.g. by mpmath; all
        # domains at once, during the builds)
        tasks = [
            (s.name, i, opts.points, domain_seed(opts.seed, s.name, d.desc(s.args)))
            for s in chosen
            for i, d in enumerate(s.domains)
        ]
        # (without a chunksize, `Pool` divides by its size, which is briefly 0 while recycling
        # workers)
        sampled = pool.starmap_async(sample, tasks, chunksize=1)
        exes: list[Path] = []
        for side, rev in zip(SIDES, (opts.base, opts.head), strict=True):
            with timed(f"{side} build"):
                exes.append(fuzz_diff.program(rev))
            accuracy.log(f"{side} build: {TIMES[f'{side} build']:.1f} s")
        with timed("sampling (after the builds)"):
            samples = sampled.get()
        # (popped as compared, which releases them)
        samples.reverse()

        cols = columns(opts.phase)
        print("|", " | ".join(cols), "|")
        print("|", " | ".join("---" for _ in cols), "|")
        last = time.monotonic()
        for i, spec in enumerate(chosen, 1):
            domains = [samples.pop() for _ in spec.domains]
            res = compare(spec, domains, exes, pool, opts)
            if time.monotonic() - last >= PROGRESS_SECONDS:
                last = time.monotonic()
                accuracy.log(f"{i}/{len(chosen)} specs: {times()}")
            print_rows(res.rows)
            flagged += res.flagged
            failed |= res.failed
            inconclusive |= res.inconclusive
            slow += [(spec.name, desc, lines) for desc, lines in res.slow]
        # (after the other specs, so that a short slowdown of the machine can pass)
        with timed("reruns"):
            slower, unconfirmed = rerun_slow(slow, exes, len(cols))

    accuracy.log(times())
    flagged_line = ""
    if opts.phase != "timing":
        head = (
            "function\tdomain\tinput\tbase\thead\treference\tbase error\thead error"
            "\tnote"
        )
        lines = [line for _, line in sorted(flagged, reverse=True)]
        TSV.parent.mkdir(exist_ok=True)
        TSV.write_text("".join(f"{line}\n" for line in [head, *lines]))
        flagged_line = f"{len(lines)} inputs flagged, in {TSV}; "
        accuracy.log(
            f"{COUNTS['cached references']} references cached, "
            f"{COUNTS['reference cache misses']} cache misses"
        )
    domains = sum(len(s.domains) for s in chosen)
    # (only the counts of the phases that ran)
    keys = [
        *(("evaluated", "with differences") if opts.phase != "timing" else ()),
        *(("timed",) if opts.phase != "accuracy" else ()),
    ]
    counts = [f"{COUNTS[k]} {k}" for k in keys]
    accuracy.log(
        ", ".join([f"{len(chosen)} specs with {domains} domains selected", *counts])
    )
    code = (
        1 if failed else 3 if slower else 4 if unconfirmed else 2 if inconclusive else 0
    )
    status = ("ok", "FAIL", "INCONCLUSIVE", "SLOW", "UNCONFIRMED")[code]
    print(f"\n{flagged_line}{status}")
    sys.exit(code)


if __name__ == "__main__":
    main()
