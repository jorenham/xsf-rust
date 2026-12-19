"""Generate docs/accuracy.md: compare xsf-rust, xsf (C++), and Rust std against mpmath.

Usage (from the repository root; or `just accuracy`):

    uv run --project tools tools/accuracy/accuracy.py [--only NAME,... | --section TITLE]
        [--no-cache] [--jobs N] [--n N] [--arb-check]

Steps:

1. Generate the inputs of every domain in `specs.py` (seeded, so reproducible).
2. Evaluate them with xsf-rust and Rust std (`cargo run` of the dump program in this
   directory), and with xsf (C++), using `harness.cpp` compiled with `g++ -O3` against
   the xsf commit `XSF_COMMIT`, which is downloaded into `.cache/`; where xsf lacks the
   function, with SciPy or NumPy instead (see `scipy_funcs.py`).
3. Compute the mpmath references in parallel (with `--jobs` worker processes, 8 by default);
   these are cached in `.cache/refs/` of the main checkout (shared with its worktrees), keyed
   by the inputs, the source of the reference function and of what it uses (normalized, see
   `_source`), and the mpmath version.
4. Write the table to `docs/accuracy.md` (or to stdout with `--only`, `--section`, or `--n`), and
   the inputs with the largest errors to `.cache/worst.txt`.
5. With `--arb-check`, compare the references with Arb (see `specs.ARB`), and write those that
   Arb refutes or cannot confirm to `.cache/arb_check.txt`.
"""

import argparse
import ast
import cmath
import contextlib
import functools
import hashlib
import inspect
import io
import json
import math
import multiprocessing
import os
import platform
import random
import shutil
import signal
import struct
import subprocess
import sys
import tarfile
import tempfile
import time
import tomllib
import urllib.request
import zlib
from collections import Counter, defaultdict
from collections.abc import Callable, Generator, Iterator
from dataclasses import dataclass
from fractions import Fraction
from multiprocessing.connection import Connection, wait
from operator import itemgetter
from pathlib import Path
from types import CodeType
from typing import Final, Literal, NamedTuple, override

import flint
import mpmath as mp
import scipy_funcs
import specs
from binary32 import F32_EPS, F32_MIN, as_f32, nearest_f32
from mp_utils import REF_DIGITS, require_mpf

XSF_COMMIT: Final = "913b32043095292049b8a79618fb6c3bd4d78507"
XSF_URL: Final = f"https://codeload.github.com/scipy/xsf/tar.gz/{XSF_COMMIT}"

HERE: Final = Path(__file__).resolve().parent
ROOT: Final = HERE.parent.parent


def _main_checkout() -> Path:
    """The main checkout of this repository, also from a linked worktree; else `ROOT`."""
    git = ["git", "rev-parse", "--path-format=absolute", "--git-common-dir"]
    try:
        res = subprocess.run(git, cwd=HERE, capture_output=True, text=True, check=True)
    except OSError, subprocess.CalledProcessError:
        return ROOT
    main = Path(res.stdout.strip()).parent
    return main if (main / HERE.relative_to(ROOT)).is_dir() else ROOT


# the caches, keyed by what they depend on, so that worktrees share those of the main checkout
CACHE: Final = _main_checkout() / HERE.relative_to(ROOT) / ".cache"
# the reports of the last run in this checkout
OUT: Final = HERE / ".cache"

REPORT_DPS: Final = 30
SAME_DIGITS: Final = 1  # decimal places in the percentage
DBL_MIN: Final = sys.float_info.min
DBL_MAX: Final = sys.float_info.max
SUBNORMAL_STEP: Final = math.ulp(0.0)
# how far (relative to |f|, or to the scale) a reference may be from the Arb ball: well below
# the f64 errors in the table, but above the rounding to the 30 digits that the cache keeps
ARB_TOL: Final = 1e-20

UNSUPPORTED: Final = "None"
type Args = tuple[float, ...]
type DumpValue = complex | Literal["None"]
# [value, scale or None], where the value is [real, imaginary] for a complex function
type Ref = list[str | list[str] | None]
type Stats = tuple[float, float | None, int, int]


class Job(NamedTuple):
    spec: specs.Spec
    di: int  # domain index
    args: list[Args]


@dataclass(frozen=True)
class Result:
    spec: specs.Spec
    domain: specs.Domain
    n: int  # number of valid references
    stats: dict[str, Stats | None]  # by implementation
    same: float | None  # share of bit-identical xsf-rust and xsf (or SciPy) results

    @property
    def notes(self) -> list[str]:
        """The spec and domain footnotes, followed by SciPy's if it supplies the comparison."""
        scipy = [scipy_funcs.FUNCS[self.spec.name][1]] if "scipy" in self.stats else []
        return self.spec.notes + self.domain.note.split() + scipy

    @property
    def second(self) -> str | None:
        """The name of what is in the second column, if anything."""
        if "cpp" in self.stats:
            return IMPLS["cpp"]
        if "scipy" in self.stats:
            numpy = scipy_funcs.FUNCS[self.spec.name][1] == scipy_funcs.NUMPY
            return "NumPy" if numpy else "SciPy"
        return None


def log(*a: object) -> None:
    print(*a, file=sys.stderr, flush=True)


def fetch_xsf() -> Path:
    # Published xsf-<commit> trees come from completed extractions.
    root = CACHE / "xsf"
    source = root / f"xsf-{XSF_COMMIT}"
    inc = source / "include"
    if not inc.is_dir():
        log(f"downloading {XSF_URL}")
        with urllib.request.urlopen(XSF_URL) as r:
            data = r.read()
        root.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=root) as directory:
            with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tf:
                tf.extractall(directory, filter="data")
            # Publish the tree only after extraction succeeds.
            try:
                (Path(directory) / source.name).rename(source)
            except OSError:
                # Another process may have already published the tree.
                if not inc.is_dir():
                    raise
    return inc


class CppCompiler(NamedTuple):
    path: Path
    version: str


def cpp_compiler() -> CppCompiler:
    if (found := shutil.which("g++")) is None:
        raise FileNotFoundError("g++ not found on PATH")
    # Keep the invocation name for compiler wrappers such as ccache.
    path = Path(found).absolute()
    return CppCompiler(path, subprocess.check_output([path, "--version"], text=True))


# The flags of SciPy's wheels: meson-python's buildtype=release and b_ndebug=if-release.
CPP_FLAGS: Final = ("-O3", "-DNDEBUG", "-std=c++17")


def build_cpp(compiler: CppCompiler | None = None) -> list[str]:
    compiler = compiler or cpp_compiler()
    inc = fetch_xsf()
    src = HERE / "harness.cpp"
    cmd = [str(compiler.path), *CPP_FLAGS, "-I", str(inc), str(src), "-o"]
    # (reuse the build of the same source, xsf commit and command)
    # Include the compiler version and executable, which can change at the same path.
    identity = [*cmd, str(compiler.path.resolve()), compiler.version]
    key = hashlib.sha256(src.read_bytes() + "\0".join(identity).encode()).hexdigest()
    exe = CACHE / f"harness-{XSF_COMMIT[:12]}-{key[:12]}"
    if not exe.exists():
        log(f"compiling {src.name}")
        with tempfile.TemporaryDirectory(dir=CACHE) as directory:
            tmp = Path(directory) / exe.name
            subprocess.run([*cmd, str(tmp)], check=True)
            tmp.replace(exe)
    return [str(exe)]


def build_rust() -> list[str]:
    opts = ["--release", "--quiet", "--manifest-path", str(HERE / "Cargo.toml")]
    subprocess.run(["cargo", "build", *opts], check=True)
    return ["cargo", "run", *opts, "--"]


def dump_input(lines: list[tuple[str, Args]]) -> str:
    """The input of a dump program: a line `<name> <args>...` per call."""
    return "".join(f"{name} {' '.join(map(repr, args))}\n" for name, args in lines)


def feed(cmd: list[str], inp: str, timeout: float | None = None) -> str:
    """Run a dump program on the input `inp`; return its output."""
    return subprocess.run(
        cmd, input=inp, capture_output=True, text=True, check=True, timeout=timeout
    ).stdout


def run(
    cmd: list[str], lines: list[tuple[str, Args]], timeout: float | None = None
) -> list[complex]:
    """Return numeric results for the accuracy and test tables, with NaN for `None`."""
    return [math.nan if y == UNSUPPORTED else y for y in run_dump(cmd, lines, timeout)]


def run_dump(
    cmd: list[str], lines: list[tuple[str, Args]], timeout: float | None = None
) -> list[DumpValue]:
    """Feed lines to a dump program; return its per-input results."""
    res = parse(feed(cmd, dump_input(lines), timeout))
    assert len(res) == len(lines), (cmd, len(res), len(lines))
    return res


def parse(out: str) -> list[DumpValue]:
    """The real, complex or unsupported results of a dump program, one per line."""
    res: list[DumpValue] = []
    for line in out.splitlines():
        if line == UNSUPPORTED:
            res.append(UNSUPPORTED)
            continue
        re_im = [float(s) for s in line.split()]
        res.append(re_im[0] if len(re_im) == 1 else complex(*re_im))
    return res


class Timeout(Exception):
    pass


@contextlib.contextmanager
def time_limit(seconds: float) -> Generator[None]:
    """Raise `Timeout` in the body after `seconds`, also while arming the timer; then restore
    the previous `SIGALRM` handler."""
    armed = False

    def alarm(*_: object) -> None:
        if armed:
            raise Timeout

    # (`armed` ignores an expiry still pending while disarming or restoring the handler)
    previous = signal.signal(signal.SIGALRM, alarm)
    try:
        armed = True
        signal.setitimer(signal.ITIMER_REAL, seconds)
        yield
    finally:
        armed = False
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)


def ref_task(task: tuple[str, Args]) -> Ref | str:
    """Evaluate one reference; returns [value, scale or None], or an error string. The value
    is a string, or a [real, imaginary] pair of strings for a complex function."""
    name, args = task
    spec = specs.BY_NAME[name]
    try:
        with time_limit(spec.timeout):
            mp.mp.dps = specs.DPS
            v = spec.ref(*map(mp.mpf, map(as_f32, args) if spec.f32 else args))
            scale = None
            if isinstance(v, tuple):
                v, scale = v
            sc = None if scale is None else mp.nstr(scale, 10)
            if spec.complex:
                v = mp.mpc(v)
                return [[mp.nstr(v.real, 30), mp.nstr(v.imag, 30)], sc]
            if isinstance(v, mp.mpc):
                v = require_mpf(v)
            # Keep enough decimal digits to represent even the smallest f32 rounding midpoint.
            return [mp.nstr(v, 120 if spec.f32 else 30), sc]
    except Timeout:
        return "timeout"
    except Exception as e:  # noqa: BLE001
        return f"{type(e).__name__}: {e}"


def timed_ref_task(task: tuple[str, Args]) -> tuple[Ref | str, float]:
    t = time.perf_counter()
    return ref_task(task), time.perf_counter() - t


class _StripAnnAssign(ast.NodeTransformer):
    """Turns `x: T = v` into `x = v`, and drops `x: T` (but not `x.a: T`, which evaluates `x`)."""

    @override
    def visit_AnnAssign(self, node: ast.AnnAssign) -> ast.AnnAssign | ast.Assign | None:
        if node.value is not None:
            return ast.copy_location(ast.Assign([node.target], node.value), node)
        return None if isinstance(node.target, ast.Name) else node


@functools.cache
def _defs(path: str) -> dict[int, list[ast.FunctionDef | ast.Lambda]]:
    """The functions and lambdas defined in a file, by their first line, without annotations and
    type parameters."""
    defs: defaultdict[int, list[ast.FunctionDef | ast.Lambda]] = defaultdict(list)
    tree = ast.parse(Path(path).read_text())
    _StripAnnAssign().visit(tree)
    for node in ast.walk(tree):
        if isinstance(node, ast.arg):
            node.annotation = None
        elif isinstance(node, ast.Lambda):
            defs[node.lineno].append(node)
        elif isinstance(node, ast.FunctionDef):
            node.returns = None
            node.type_params.clear()
            # the code of a decorated function starts at its first decorator
            defs[min(d.lineno for d in [node, *node.decorator_list])].append(node)
    return defs


def _source(code: CodeType) -> str:
    """The source of a function or lambda, normalized by `ast.unparse` and without annotations
    (see `_defs`), so that it depends on neither the formatting nor the types."""
    defs = _defs(code.co_filename)[code.co_firstlineno]
    nodes = [d for d in defs if getattr(d, "name", "<lambda>") == code.co_name]
    if len(nodes) > 1:
        # lambdas on the same line: the one whose body is where `code` returns from
        pos = set(code.co_positions())
        nodes = [
            d
            for d in nodes
            if isinstance(d, ast.Lambda)
            and (
                d.body.lineno,
                d.body.end_lineno,
                d.body.col_offset,
                d.body.end_col_offset,
            )
            in pos
        ]
    (node,) = nodes
    return ast.unparse(node)


def _sources(code: CodeType, seen: dict[str, str]) -> dict[str, str]:
    """Sources (see `_source`) of the `specs` functions that `code` uses, recursively, with the
    values of the constants, the functions of the tables of functions (such as `ARB`), and the
    python-flint version if it uses Arb."""
    for name in code.co_names:
        f = getattr(specs, name, None)
        f = getattr(f, "__wrapped__", f)  # @functools.cache keeps the reference here
        if name in seen:
            continue
        if name == "flint":
            seen[name] = flint.__version__
        elif inspect.isfunction(f):
            seen[name] = _source(f.__code__)
            _sources(f.__code__, seen)
        elif isinstance(f, dict) and f and all(map(callable, f.values())):
            seen[name] = ""
            for k, g in f.items():
                if inspect.isfunction(g):
                    # with the bound defaults, as generated lambdas share their source
                    defaults = (g.__defaults__, g.__kwdefaults__)
                    seen[f"{name}[{k!r}]"] = f"{_source(g.__code__)} {defaults!r}"
                    _sources(g.__code__, seen)
                else:  # e.g. a method of `flint.acb`
                    seen[f"{name}[{k!r}]"] = g.__qualname__
        elif isinstance(f, bool | int | float | str):
            seen[name] = repr(f)
    for c in code.co_consts:
        if inspect.iscode(c):
            _sources(c, seen)
    return seen


def ref_key(spec: specs.Spec, args: list[Args]) -> str:
    """Cache key: the inputs, and the sources of the reference and of what it calls. For a
    lambda or closure, which can share its source with other references, the key also has its
    default arguments and captured variables (by name, for functions)."""
    ref = spec.ref
    src = _sources(ref.__code__, {"": _source(ref.__code__)})
    bound = [
        *(ref.__defaults__ or ()),
        *(c.cell_contents for c in ref.__closure__ or ()),
    ]
    for f in bound:
        if inspect.isfunction(f) and getattr(specs, f.__name__, None) is f:
            _sources(f.__code__, src)
            src[f.__name__] = _source(f.__code__)
    key: list[object] = [
        args,
        sorted(src.items()),
        specs.DPS,
        REF_DIGITS,
        mp.__version__,
    ]
    if bound:
        key.append([getattr(f, "__name__", repr(f)) for f in bound])
    return hashlib.sha256(json.dumps(key).encode()).hexdigest()


def write(path: Path, data: object) -> None:
    """Write `data` as JSON to a file of the process and rename it into place, so that a
    concurrent reader sees the old or new contents in full."""
    part = path.with_suffix(f".{os.getpid()}")
    part.write_text(json.dumps(data))
    part.replace(path)


# Recycle workers since mpmath caches grow at high precision.
REFS_PER_WORKER: Final = 2000
PROGRESS_INTERVAL: Final = 60


def _ref_worker(pipe: Connection) -> None:
    pipe.send(None)  # ready, so imports do not count against the first timeout
    while True:
        pipe.send(timed_ref_task(pipe.recv()))


@dataclass
class _Worker:
    process: multiprocessing.Process
    task: tuple[int, int]
    expires: float = math.inf
    count: int = 0


def _references(
    jobs: list[Job], tasks: Iterator[tuple[int, int]], nproc: int, deadline: float
) -> Generator[tuple[int, int, Ref | str, float]]:
    """One outstanding task per private pipe. A stuck C call cannot run the Python
    alarm handler, so the parent can kill just that worker without losing other work."""
    if nproc < 1:
        raise ValueError("expected at least one worker")
    workers: dict[Connection, _Worker] = {}

    def stop(pipe: Connection) -> None:
        process = workers.pop(pipe).process
        process.kill()
        process.join()
        pipe.close()

    try:
        while True:
            while len(workers) < nproc and (task := next(tasks, None)) is not None:
                parent, child = multiprocessing.Pipe()
                process = multiprocessing.Process(target=_ref_worker, args=(child,))
                process.start()
                child.close()
                workers[parent] = _Worker(process, task)
            if not workers:
                return
            until = min(deadline, *(w.expires for w in workers.values()))
            ready = wait(
                workers, None if math.isinf(until) else until - time.monotonic()
            )
            now = time.monotonic()
            if now >= deadline:
                raise TimeoutError
            for pipe, worker in list(workers.items()):
                j, k = worker.task
                if pipe not in ready:
                    if now >= worker.expires:
                        stop(pipe)
                        yield j, k, "timeout", jobs[j].spec.timeout
                    continue
                try:
                    result: tuple[Ref | str, float] | None = pipe.recv()
                except EOFError, OSError:
                    # The worker died, e.g. in a C extension. Before its first task that would
                    # repeat for every replacement.
                    process = worker.process
                    stop(pipe)
                    if math.isinf(worker.expires):
                        raise RuntimeError(
                            "a reference worker failed to start"
                        ) from None
                    yield j, k, f"worker exit code {process.exitcode}", 0.0
                    continue
                if result is not None:
                    r, dt = result
                    yield j, k, "timeout" if dt >= jobs[j].spec.timeout else r, dt
                    worker.count += 1
                    if (
                        worker.count == REFS_PER_WORKER
                        or (task := next(tasks, None)) is None
                    ):
                        stop(pipe)
                        continue
                    worker.task = task
                    j, k = task
                worker.expires = time.monotonic() + jobs[j].spec.timeout
                # If the worker died meanwhile, its pipe reads EOF in the next round.
                with contextlib.suppress(OSError):
                    pipe.send((jobs[j].spec.name, jobs[j].args[k]))
    finally:
        for pipe in list(workers):
            stop(pipe)


def ref_path(job: Job, key: str) -> Path:
    """The cache file of the references of a job with the cache key `key`."""
    return CACHE / "refs" / f"{job.spec.name}-{job.di}-{key[:16]}.json"


def cached_refs(job: Job, key: str | None = None) -> list[Ref | str] | None:
    """The cached references of a job, if any (`key` defaults to its `ref_key`)."""
    key = key or ref_key(job.spec, job.args)
    try:
        data = json.loads(ref_path(job, key).read_text())
    except OSError, ValueError:
        return None
    return data["refs"] if data["key"] == key else None


def compute_refs(
    jobs: list[Job], use_cache: bool, nproc: int, deadline: float = math.inf
) -> list[list[Ref | str]]:
    """The references of each job: cached, or computed with `nproc` worker processes; raises
    `TimeoutError` once computing passes the `time.monotonic()` `deadline`."""
    (CACHE / "refs").mkdir(parents=True, exist_ok=True)
    keys = [ref_key(job.spec, job.args) for job in jobs]
    paths = [ref_path(job, key) for job, key in zip(jobs, keys, strict=True)]
    out: dict[int, list[Ref | str]] = {}
    if use_cache:
        for j, job in enumerate(jobs):
            if (refs := cached_refs(job, keys[j])) is not None:
                out[j] = refs
    todo = [j for j in range(len(jobs)) if j not in out]
    if todo and time.monotonic() >= deadline:
        raise TimeoutError
    remaining = {j: len(jobs[j].args) for j in todo}
    for j, count in remaining.items():
        out[j] = [""] * count
        if not count:
            write(paths[j], {"key": keys[j], "refs": out[j]})
    total = sum(remaining.values())
    if total:
        log(f"computing {total} references ({len(todo)} domains)")
        t0 = last = time.monotonic()
        cost: defaultdict[str, float] = defaultdict(float)
        tasks = ((j, k) for j in todo for k in range(len(jobs[j].args)))
        with contextlib.closing(_references(jobs, tasks, nproc, deadline)) as results:
            for i, (j, k, r, dt) in enumerate(results, 1):
                out[j][k] = r
                cost[jobs[j].spec.name] += dt
                remaining[j] -= 1
                if not remaining[j]:
                    write(paths[j], {"key": keys[j], "refs": out[j]})
                now = time.monotonic()
                if now - last >= PROGRESS_INTERVAL:
                    log(f"  {i}/{total} ({now - t0:.0f} s)")
                    last = now
        top = sorted(cost.items(), key=itemgetter(1), reverse=True)[:10]
        log("most expensive: " + ", ".join(f"{name} {dt:.0f} s" for name, dt in top))
    return [out[j] for j in range(len(jobs))]


def make_job(spec: specs.Spec, di: int, n: int | None = None) -> Job:
    """The job of domain `di` of `spec`, with at most `n` inputs."""
    mp.mp.dps = REPORT_DPS
    dom = spec.domains[di]
    rng = random.Random(zlib.crc32(f"{spec.name}: {dom.desc(spec.args)}".encode()))
    n = min(dom.n, n) if n else dom.n
    args = list(dom.edges[:n])
    args.extend(dom.samples(rng, n - len(args)))
    return Job(spec, di, args)


def has(job: Job, impl: str) -> bool:
    if impl == "scipy":
        return not has(job, "cpp") and job.spec.name in scipy_funcs.FUNCS
    return getattr(job.spec, impl) and (impl != "cpp" or job.spec.domains[job.di].cpp)


def calls(jobs: list[Job]) -> list[tuple[str, Args]]:
    """The lines of a dump program for the inputs of the jobs."""
    return [
        (job.spec.domains[job.di].call or job.spec.func, a)
        for job in jobs
        for a in job.args
    ]


def outputs(jobs: list[Job], cmds: dict[str, list[str]]) -> dict[str, list[complex]]:
    """The results of the dump programs `cmds` (by implementation) on the inputs of the jobs
    that have the implementation, in order."""
    out = {
        impl: run(cmd, calls([job for job in jobs if has(job, impl)]))
        for impl, cmd in cmds.items()
    }
    if "cpp" in cmds:
        out["scipy"] = [
            y
            for job in jobs
            if has(job, "scipy")
            for y in scipy_funcs.evaluate(
                job.spec.name, job.args, job.spec.domains[job.di].note
            )
        ]
    return out


def arb_task(task: tuple[str, Args, Ref]) -> str:
    """Compare a reference with the Arb ball at 2, 4, and 8 times its digits; returns "", or a
    line that says whether Arb refutes it or cannot confirm it."""
    name, args, (value, scale) = task
    assert isinstance(value, str) and not isinstance(scale, list)
    for k in (2, 4, 8):
        flint.ctx.dps = k * specs.DPS
        ref = flint.arb(value)
        tol = abs(ref) if scale is None else abs(ref).max(flint.arb(scale))
        y = specs.ARB[name](*map(flint.arb, args))
        if ref.is_exact() and y == ref:
            # In particular, subtracting two equal infinities would give NaN.
            return ""
        diff = abs(y - ref) - ARB_TOL * tol
        if diff <= 0:
            return ""
        if diff > 0:
            return f"refuted {name}{args}: mpmath {value}, Arb {y.str(30)}"
    return f"unconfirmed {name}{args}: mpmath {value}, Arb {y.str(30)}"


def arb_check(jobs: list[Job], refs: list[list[Ref | str]], nproc: int) -> None:
    """Check the references that have an Arb version (`specs.ARB`)."""
    lines: list[str] = []
    with multiprocessing.Pool(nproc) as pool:
        for job, rr in zip(jobs, refs, strict=True):
            if job.spec.name not in specs.ARB:
                continue
            tasks = [
                (job.spec.name, a, r)
                for a, r in zip(job.args, rr, strict=True)
                if isinstance(r, list)
            ]
            res = pool.map(arb_task, tasks, chunksize=4)
            n = Counter(line.partition(" ")[0] for line in res)
            log(
                f"{job.spec.name} [{job.spec.domains[job.di].desc(job.spec.args)}]: Arb"
                f" refutes {n['refuted']} and cannot confirm {n['unconfirmed']} of"
                f" {len(res)} references"
            )
            lines += filter(None, res)
    OUT.mkdir(exist_ok=True)
    (OUT / "arb_check.txt").write_text("".join(f"{line}\n" for line in lines))


def error(
    y: complex, ref: Ref, *, f32: bool = False, componentwise: bool = False
) -> float:
    """Normalized relative error, of each part if `componentwise`."""
    value, scale = ref
    assert not isinstance(scale, list)
    normal = F32_MIN if f32 else DBL_MIN
    if isinstance(value, list):
        assert not f32
        y, r, f = complex(y), mp.mpc(*value), complex(*map(float, value))
        if cmath.isnan(y) or cmath.isnan(f):
            return math.inf
        if componentwise or cmath.isinf(f):
            re, im = value
            return max(error(y.real, [re, scale]), error(y.imag, [im, scale]))
        if cmath.isinf(y):
            return math.inf
    else:
        assert isinstance(y, float) and isinstance(value, str)
        f = nearest_f32(value) if f32 else float(value)
        if math.isnan(y) or (f32 and math.isnan(f)):
            return math.inf
        if math.isinf(f):
            return 0.0 if y == f else math.inf
        r = f if f32 else mp.mpf(value)
    d = abs(y - r)
    e = d / max(abs(r), normal)
    if scale is not None:
        e = min(e, d / mp.mpf(scale))
    return float(e)


def subnormal_miss(y: complex, ref: Ref, *, f32: bool = False) -> bool:
    """Count an input once if either part misses by more than a factor of two."""
    value = ref[0]
    if isinstance(value, list):
        re, im = value
        return subnormal_miss(y.real, [re, None]) or subnormal_miss(y.imag, [im, None])
    assert isinstance(y, float) and isinstance(value, str)
    normal = F32_MIN if f32 else DBL_MIN
    if not abs(y) < normal:
        return False
    rounded = nearest_f32(value) if f32 else float(value)
    if y == rounded or not abs(rounded) <= normal:
        return False
    # Far below the first midpoint, any nonzero y qualifies. Avoid a Fraction with
    # an enormous denominator there, but compare exactly at both strict boundaries.
    if abs(mp.mpf(value)) < mp.mpf(SUBNORMAL_STEP) / 4:
        return True
    f = abs(Fraction(value))
    return f < normal and (abs(y) > 2 * f or f > 2 * abs(y))


# the unit roundoff, the smallest error the geometric mean counts, so that a few exact results do
# not make it 0 (it is only 0 if all are exact)
GMEAN_FLOOR: Final = sys.float_info.epsilon / 2


def stats(
    errs: list[float], floor: float = GMEAN_FLOOR, misses: int = 0
) -> Stats | None:
    """Peak, geometric mean of finite errors, number of infinite errors and subnormal misses."""
    if not errs:
        return None
    fin = [e for e in errs if math.isfinite(e)]
    peak = max(fin, default=0.0)
    gmean = (
        min(math.exp(math.fsum(math.log(max(e, floor)) for e in fin) / len(fin)), peak)
        if peak
        else 0.0
    )
    nbad = len(errs) - len(fin)
    return (math.inf if nbad else peak), (gmean if fin else None), nbad, misses


def bits(x: complex) -> tuple[bytes | str, ...]:
    """The f64 bits (of both parts, if complex), except that all NaNs are equal (the dumps do
    not keep NaN payloads)."""
    parts = (x.real, x.imag) if isinstance(x, complex) else (x,)
    return tuple("nan" if math.isnan(p) else struct.pack("<d", p) for p in parts)


IMPLS: Final = {"rust": "xsf-rust", "cpp": "xsf", "std": "std"}
NA: Final = "\u2014"  # for functions that xsf does not have
# Footnote marks in order of use.
FOOTNOTES: Final = (
    "*",
    "\u2020",
    "\u2021",
    "\u00a7",
    "\u2016",
    "\u00b6",
    "**",
    "\u2020\u2020",
    "\u2021\u2021",
)
# the smallest error marked with `BAD_MARK`, in units of the machine epsilon of the row's type
BAD_EPS: Final = 2**12
BAD_MARK: Final = "\u2757"  # heavy exclamation mark, a red emoji


def fmt(x: float | str | None, ninf: int = 0) -> str:
    """Error in a fixed-width format, e.g. 1.1e-15, in monospace so that the digits align."""
    if x is None:
        return ""
    if isinstance(x, str):  # NA
        return x
    if x == 0:
        s = "0"
    elif not math.isfinite(x):
        # the number of infinite errors, after a no-break space to stay on one line
        s = f"\u221e\u00a0({ninf})"
    else:
        s = f"{x:.1e}"
    return f"<samp>{s}</samp>"


def _err_key(cell: str) -> tuple[float, int] | None:
    """Sort key of a formatted error, or None for "\u2014" and empty cells."""
    if not cell.startswith("<samp>"):
        return None
    s = cell.removeprefix("<samp>").partition("</samp>")[0]
    if s.startswith("\u221e"):
        return (math.inf, int(s.partition("(")[2].rstrip(")")))
    return (float(s), 0)


def mark(errs: list[str], f32: bool = False) -> list[str]:
    """Make the smallest peaks and the smallest gmean bold, unless all are equal at the displayed
    precision, and mark errors of at least `BAD_EPS` machine epsilons of f32 or f64, or infinite
    errors, with a red `BAD_MARK` (GitHub drops CSS colors, and its math can be neither bold nor
    monospace); `errs` alternates peak and gmean per implementation."""
    bad = BAD_EPS * (F32_EPS if f32 else sys.float_info.epsilon)
    keys = [_err_key(c) for c in errs]
    out = list(errs)
    for j in range(2):
        shown = [k for k in keys[j::2] if k is not None]
        best = min(shown, default=None)
        if any(k != best for k in shown):
            for c in range(j, len(errs), 2):
                if keys[c] == best:
                    out[c] = f"<b>{out[c]}</b>"
    return [
        c if k is None or k[0] < bad else BAD_MARK + c
        for c, k in zip(out, keys, strict=True)
    ]


def table(names: list[str], rows: list[list[str]]) -> str:
    """HTML table with a two-level head, with the implementation `names`; markdown tables
    cannot span columns."""
    head = [
        '<th rowspan="2">Function</th>',
        '<th rowspan="2">Domain</th>',
        '<th rowspan="2">N</th>',
    ]
    head += [f'<th colspan="2">{name}</th>' for name in names]
    head.append('<th rowspan="2">same</th>')
    lines = ["<table>", "<thead>", f"<tr>{''.join(head)}</tr>"]
    lines.append("<tr>" + "<th>peak</th><th>gmean</th>" * len(names) + "</tr>")
    lines += ["</thead>", "<tbody>"]
    for name, domain, n, *errs, same in rows:
        cells = [f"<td>{name}</td>", f"<td>{domain}</td>"]
        cells += [
            f'<td align="right" nowrap>{x}</td>'
            for x in [n, *mark(errs, " (f32)" in name), same]
        ]
        lines.append(f"<tr>{''.join(cells)}</tr>")
    lines += ["</tbody>", "</table>"]
    return "\n".join(lines)


def versions(compiler: CppCompiler) -> dict[str, str]:
    def first_line(cmd: list[str]) -> str:
        return subprocess.check_output(cmd, text=True).splitlines()[0]

    return {
        "crate": tomllib.loads((ROOT / "Cargo.toml").read_text())["package"]["version"],
        "rustc": first_line(["rustc", "--version"]),
        "gxx": compiler.version.splitlines()[0],
        "mpmath": mp.__version__,
        "platform": f"{platform.machine()} {platform.system()}",
    }


HEADER: Final = """\
# Accuracy

Relative error versus mpmath of xsf-rust {crate}, the C++ [xsf](https://github.com/scipy/xsf)
it is translated from (commit [`{short}`](https://github.com/scipy/xsf/tree/{commit})), and
the Rust standard library where it has the function. Where xsf lacks a function, SciPy {scipy}
or NumPy {numpy} takes its place.

- **peak**: the largest error; **gmean**: the geometric mean of the finite errors, each at least
  $`2^{{-53}}`$ for f64 or $`2^{{-24}}`$ for f32, and at most the largest of them (0 if all are 0)
- **\u221e (k)**: $`k`$ infinite errors, e.g. NaN, or a spurious overflow
- **↓n**: $`n`$ inputs where a severe subnormal miss occurs (see [Method](#method))
- **bold**: the smallest peak or gmean of a row (unless all are equal at the displayed precision)
- **\u2757**: an error of {bad} or more ($`\\varepsilon`$ of the row's type), or infinite
  errors
- **\u2014**: in neither xsf nor SciPy (with the same definition); footnotes mark the rows with
  SciPy or NumPy instead of xsf
- **same**: the share of inputs where xsf-rust and the comparison return bit-identical values
- **(log)**: sampled log-uniformly; **$`\\pm`$**: with a random sign

For reference, $`\\varepsilon`$ = 2.2e-16 for f64 and 1.2e-7 for f32. See [Method](#method) for
the details.
"""

METHOD: Final = """\
## Method

- Each domain has $`N`$ seeded pseudo-random f64 inputs, typically uniform or log-uniform
  (marked "(log)"). The f32 rows round them to f32. Selected f32 domains include fixed inputs at
  range transitions. C++ `exprel(float)` computes in double internally.
- The critical-value tail domains give extra weight to the smallest and large counts.
  Degrees of freedom and the gamma shape also include fractional draws.
- The reference $`f`$ is computed with mpmath {mpmath} at 50 or more digits, for the exact
  input, or with an alternative formula where mpmath is inaccurate (see
  `tools/accuracy/specs.py`).
- The normalized relative error is $`\\lvert y-f\\rvert / \\max(\\lvert f\\rvert, N_{{\\min}})`$,
  using the modulus for complex values. The smallest normal $`N_{{\\min}}`$ is
  $`2^{{-1022}}`$ for f64 or $`2^{{-126}}`$ for f32.
  For f32, round the reference to f32 before scoring. Where a function oscillates, take the
  smaller of this error and $`\\lvert y-f\\rvert / A`$ for the local amplitude $`A`$ below the table.
  Matching infinities score zero.
  If either component of the rounded complex reference is infinite, the error is the larger
  of the two component errors, each scored by the real-valued rules above.
- A severe subnormal miss occurs when both magnitudes are below $`N_{{\\min}}`$, the larger
  exceeds twice the smaller (using unrounded $`f`$), and $`y`$ differs from correctly rounded
  $`f`$. Either complex component can trigger the count, once per input.
- **same** is rounded down, and counts any two NaNs as equal.
- Built on {platform}: xsf-rust with `{rustc}` (release profile), xsf with `{gxx}`
  (`{cxxflags}`, as in SciPy's wheels).
- To regenerate, run `just accuracy` (needs `cargo`, `g++`, `uv`, and internet access to
  download xsf). The references are cached in `tools/accuracy/.cache/`.
"""


GROUP_LEVEL: Final = 2  # the heading level of a group of sections


def sections[T](
    results: list[T], spec: Callable[[T], specs.Spec]
) -> Iterator[tuple[list[str], list[T]]]:
    group = None  # the heading of a group without a table, until one of its subgroups has one
    for title, level in specs.SECTIONS.items():
        heading = f"{'#' * level} {title}"
        if level == GROUP_LEVEL:
            group = heading
        sec = [r for r in results if spec(r).section == title]
        if not sec:
            continue
        # the rows of a function together, in the order of their first row
        rank = {f: i for i, f in enumerate(dict.fromkeys(spec(r).func for r in sec))}
        sec.sort(key=lambda r: rank[spec(r).func])
        yield ([group, heading] if level == 3 and group else [heading]), sec
        group = None


def section_titles(title: str) -> set[str]:
    """`title` and, for a group, the titles of its subsections; empty for an unknown title"""
    titles: set[str] = set()
    group = None
    for t, level in specs.SECTIONS.items():
        if level == GROUP_LEVEL:
            group = t
        if title in (t, group):
            titles.add(t)
    return titles


def label(spec: specs.Spec) -> str:
    """The function cell of a row, without footnote marks."""
    return f"<code>{spec.func}</code>" + (" (f32)" if spec.f32 else "")


def render(results: list[Result], ver: dict[str, str]) -> str:
    out = [
        HEADER.format(
            short=XSF_COMMIT[:7],
            commit=XSF_COMMIT,
            bad=f"$`2^{{{BAD_EPS.bit_length() - 1}}}\\varepsilon`$",
            **scipy_funcs.VERSIONS,
            **ver,
        ).rstrip("\n")
    ]
    for headings, sec in sections(results, lambda r: r.spec):
        impls = ["rust", "cpp"] + (["std"] if any(r.spec.std for r in sec) else [])
        # the notes of this section, as footnote marks in order of first use, SciPy's last
        notes = dict.fromkeys(note for r in sec for note in r.spec.notes)
        notes |= dict.fromkeys(note for r in sec for note in r.notes)
        marks = dict(zip(notes, FOOTNOTES[: len(notes)], strict=True))
        rows: list[list[str]] = []
        for r in sec:
            sup = "".join(marks[note] for note in r.notes)
            name = label(r.spec)
            if sup:
                name += f"<sup>{sup}</sup>"
            row = [name, r.domain.pretty(r.spec.args), f"{r.n:,}"]
            for impl in impls:
                # SciPy in the xsf column, where xsf lacks the function
                s = r.stats.get(
                    "scipy" if impl == "cpp" and "scipy" in r.stats else impl
                )
                if s is None:
                    row += [NA, NA] if impl == "cpp" else ["", ""]
                else:
                    peak, mean, ninf, misses = s
                    count = f"<br>↓{misses}" if misses else ""
                    row += [fmt(peak, ninf) + count, fmt(mean)]
            if r.same is None:
                row.append(NA)
            elif r.same == 1:
                row.append("100%")
            else:
                scale = 10**SAME_DIGITS
                pct = math.floor(100 * scale * r.same) / scale
                row.append(f"{pct:.{SAME_DIGITS}f}%")
            rows.append(row)
        # the second column: xsf, or SciPy or NumPy where xsf lacks the function
        used = {r.second for r in sec}
        second = " / ".join(s for s in (IMPLS["cpp"], "SciPy", "NumPy") if s in used)
        names = [(second or IMPLS[i]) if i == "cpp" else IMPLS[i] for i in impls]
        out += [*headings, table(names, rows)]
        texts = specs.NOTES | scipy_funcs.NOTES
        out += [f"<sup>{m}</sup> {texts[note]}" for note, m in marks.items()]
    out.append(specs.NOT_COVERED.rstrip("\n"))
    out.append(METHOD.format(**ver, cxxflags=" ".join(CPP_FLAGS)).rstrip("\n"))
    return "\n\n".join(out) + "\n"


def results(
    jobs: list[Job],
    outputs: dict[str, list[complex]],
    refs: list[list[Ref | str]],
    worst: list[str] | None = None,
) -> list[Result]:
    """Score the jobs, optionally recording the inputs with the largest errors."""
    mp.mp.dps = REPORT_DPS
    outs = {impl: iter(values) for impl, values in outputs.items()}
    results: list[Result] = []
    for job, rr in zip(jobs, refs, strict=True):
        spec, args = job.spec, job.args
        dom = spec.domains[job.di]
        ys = {
            impl: [next(it) for _ in args]
            for impl, it in outs.items()
            if has(job, impl)
        }
        ok = {i: r for i, r in enumerate(rr) if isinstance(r, list)}
        bad = [r for r in rr if isinstance(r, str)]
        if bad:
            log(
                f"{spec.name} [{dom.desc(spec.args)}]: {len(bad)} references failed, e.g. {bad[0]}"
            )
        st: dict[str, Stats | None] = {}
        for impl, y in ys.items():
            errs = [
                (error(y[i], r, f32=spec.f32, componentwise=spec.componentwise), i)
                for i, r in ok.items()
            ]
            st[impl] = stats(
                [e for e, _ in errs],
                F32_EPS / 2 if spec.f32 else GMEAN_FLOOR,
                sum(subnormal_miss(y[i], r, f32=spec.f32) for i, r in ok.items()),
            )
            if worst is not None:
                for e, i in sorted(errs, reverse=True)[:3]:
                    worst.append(
                        f"{spec.name}{args[i]} {impl}: {y[i]!r} ref={ok[i][0]} err={e:.2e}"
                    )
        same = None
        if (other := ys.get("cpp", ys.get("scipy"))) is not None:
            pairs = zip(ys["rust"], other, strict=True)
            same = sum(bits(y) == bits(z) for y, z in pairs) / len(args)
        results.append(Result(spec, dom, len(ok), st, same))
    return results


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__.splitlines()[0] if __doc__ else None
    )
    ap.add_argument("--only", help="comma-separated function names; print to stdout")
    ap.add_argument(
        "--section", help="only the functions of this section; print to stdout"
    )
    ap.add_argument("--no-cache", action="store_true", help="recompute all references")
    ap.add_argument("--jobs", type=int, default=8, help="reference worker processes")
    ap.add_argument(
        "--n", type=int, help="at most N inputs per domain, for quick checks"
    )
    ap.add_argument(
        "--arb-check", action="store_true", help="check the references with Arb"
    )
    opts = ap.parse_args()
    t0 = time.time()

    chosen = specs.SPECS
    if opts.only:
        chosen = [specs.BY_NAME[n] for n in opts.only.split(",")]
    elif opts.section is not None:
        if not (titles := section_titles(opts.section)):
            ap.error(f"unknown section: {opts.section}")
        chosen = [s for s in chosen if s.section in titles]

    jobs = [
        make_job(spec, di, opts.n) for spec in chosen for di in range(len(spec.domains))
    ]
    log(
        f"{sum(len(job.args) for job in jobs)} inputs, {len(jobs)} domains, {len(chosen)} functions"
    )
    rust = build_rust()
    compiler = cpp_compiler()
    cmds = {"rust": [*rust, "xsf"], "cpp": build_cpp(compiler), "std": [*rust, "std"]}
    outs = outputs(jobs, cmds)

    refs = compute_refs(jobs, not opts.no_cache, opts.jobs)
    if opts.arb_check:
        arb_check(jobs, refs, opts.jobs)

    worst: list[str] = []
    res = results(jobs, outs, refs, worst)
    OUT.mkdir(exist_ok=True)
    (OUT / "worst.txt").write_text("\n".join(worst) + "\n")
    md = render(res, versions(compiler))
    if opts.only or opts.section or opts.n:
        print(md)
    else:
        (ROOT / "docs" / "accuracy.md").write_text(md)
        log(f"wrote {ROOT / 'docs' / 'accuracy.md'}")
    log(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
