"""Find inputs where the working tree (or `--head`) is less accurate than a base revision.

Usage (from the repository root; or `just fuzz-diff`):

    uv run --project tools tools/accuracy/fuzz_diff.py [--base REV] [--head REV]
        [--only NAME ...] [--cases N] [--seed S] [--max-refs N] [--jobs N]

Steps:

1. Build the dump program of `accuracy.py` for both revisions; that of a commit is built from
   `git archive` and cached in `.cache/fuzz-diff/`.
2. Evaluate both on the same `--cases` seeded inputs per spec of `specs.py` (or of `--only`, by
   spec or function name): samples of its domains, with arguments moved to (near) integers,
   half-integers, domain bounds or special values, one set to (near) an integer plus a signed
   sum of others, and imaginary parts set to signed zeros or tiny values. Skip a spec if a
   revision lacks its function, or times out or crashes (other than by a panic) on it.
3. Flag the inputs whose results differ by more than `RTOL` or in the sign of a zero, or where
   only one revision panics or returns `None`. Repeat 2 and 3 for `NEAR_ROUNDS` rounds of
   `--cases` mutants of the flagged inputs (else of those whose results differ at all, else of
   new samples).
4. Compute the references of at most `--max-refs` flagged inputs that need one per spec (those
   with a panic first), with Arb where `ARB` has the function, else as `accuracy.py` does, and
   compare the errors of both revisions (see `judge`).
5. Print the counts, write the regressions to a new `.cache/fuzz-diff-*.tsv`, and exit with 1 if
   there are any (including a timeout or crash of the head alone).

A dump of a revision before the `None` marker prints NaN for `None`, so a comparison with one
can show changes between `None` and NaN that did not happen, or miss real ones.
`test_fuzz_diff.py` checks the references and verdicts of known hard cases.
"""

import argparse
import cmath
import hashlib
import math
import multiprocessing
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
from collections import Counter
from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal, localcontext
from functools import partial
from multiprocessing.pool import Pool
from pathlib import Path
from typing import Final, TypeGuard

import flint
import mpmath as mp
import specs
from binary32 import F32_EPS, F32_MIN, F32_TINY, nearest_f32
from mp_utils import REF_DIGITS

import accuracy
from accuracy import DBL_MAX, DBL_MIN

RTOL: Final = 1e-12
WORSE: Final = 2
# a NaN is better than a result with a larger error
NAN_ERR: Final = 1e-2
ARB_PRECS: Final = (128, 512, 2048)
# the relative accuracy of an Arb reference
BITS: Final = 64
# the exponents of 2 of the numbers that round to a nonzero finite f64, or to 0 from a midpoint
F64_EXPS: Final = range(
    sys.float_info.min_exp - sys.float_info.mant_dig, sys.float_info.max_exp + 1
)
# replaces a zero argument, for the side of a branch cut or the sign of a zero result
TINY: Final = accuracy.SUBNORMAL_STEP
# the offsets of a zero part of a complex argument: each the square of the last, so that one is
# also small next to a tiny other part
SIDES: Final = tuple(mp.mpf(TINY) ** 2**k for k in range(3))
# the reference where the function rejects the input (and is NaN)
REJECTED: Final = "rejected"
# the exit code of a panic
PANIC: Final = 101
# seconds per run of a dump program, and per line in it
RUN_TIMEOUT: Final = 10
LINE_TIMEOUT: Final = 0.02
# rounds of mutants of the flagged inputs
NEAR_ROUNDS: Final = 3
CACHE: Final = accuracy.CACHE / "fuzz-diff"
# Every function starts at a multiple of 64 bytes, so that code added elsewhere does not move
# unchanged code across 64-byte boundaries, which changed its time by up to 1.33x.
ALIGN: Final = "-C llvm-args=-align-all-functions=6"
IMAG: Final = {imag for _, imag in specs.COMPLEX_ARG_PAIRS}
# (of a random sign)
SPECIAL: Final = (0.0, TINY, DBL_MIN, DBL_MAX, math.inf, math.nan)
KINDS: Final = (
    "regressed",
    "improved",
    "both wrong",
    "both right",
    "no ref",
    "unchecked",
)

type Line = tuple[str, accuracy.Args]
type Value = accuracy.DumpValue | None  # Python None for a panic


def _hyp1f1_c(a: flint.arb, b: flint.arb, re: flint.arb, im: flint.arb) -> flint.acb:
    return specs.arb_hyp1f1(a, b, flint.acb(re, im))


def _sph_k(n: flint.arb, z: flint.acb) -> flint.acb:
    return (flint.arb.pi() / 2).sqrt() / z.sqrt() * z.bessel_k(n + 0.5)


def _sph_k_c(n: flint.arb, re: flint.arb, im: flint.arb) -> flint.acb:
    return _sph_k(n, flint.acb(re, im))


def _sph_k_prime_c(n: flint.arb, re: flint.arb, im: flint.arb) -> flint.acb:
    z = flint.acb(re, im)
    if n.is_zero():
        return -_sph_k(n + 1, z)
    return -_sph_k(n - 1, z) - (n + 1) / z * _sph_k(n, z)


def _hyp2f1_c(
    a: flint.arb, b: flint.arb, c: flint.arb, re: flint.arb, im: flint.arb
) -> flint.acb:
    return flint.acb(re, im).hypgeom_2f1(a, b, c)


def _nan(*xs: flint.arb) -> bool:
    return any(x.is_nan() for x in xs)


def _elliprc(x: flint.arb, y: flint.arb) -> flint.arb | None:
    return None if _nan(x, y) or x < 0 else flint.acb.elliptic_rc(x, y).real


def _elliprj(
    x: flint.arb, y: flint.arb, z: flint.arb, p: flint.arb
) -> flint.arb | None:
    if _nan(x, y, z, p) or min(x, y, z) < 0:
        return None
    return flint.acb.elliptic_rj(x, y, z, p).real


def _hypu(a: flint.arb, b: flint.arb, x: flint.arb) -> flint.arb | None:
    return None if _nan(a, b, x) or x < 0 else x.hypgeom_u(a, b)


def _lambertw_c(re: flint.arb, im: flint.arb) -> flint.acb:
    return flint.acb(re, im).lambertw()


def _hankel_prime(v: flint.arb, x: flint.arb, n: flint.arb, sign: int) -> flint.acb:
    """The n-th derivative of J_v(x) + sign i Y_v(x) (DLMF 10.6.7)."""
    z, k = flint.acb(x), specs._arb_int(n)

    def h(u: flint.arb) -> flint.acb:
        return z.bessel_j(u) + sign * flint.acb(0, 1) * z.bessel_y(u)

    terms = ((-1) ** i * math.comb(k, i) * h(v - k + 2 * i) for i in range(k + 1))
    return sum(terms, flint.acb(0)) / 2**k


# with the complex functions that `specs.ARB` lacks, since their specs use mpmath (whose
# `lambertw` ignores an imaginary part of e.g. 2^-1100, and so the side of its cut), and the
# real functions outside the domains of their specs: None where they reject the input (and are
# NaN, e.g. U for x < 0, or a NaN argument), and the Cauchy principal value (the real part, the
# mean of both sides of the cut) for Carlson's integrals with a negative last argument
ARB: Final[dict[str, Callable[..., flint.arb | flint.acb | None]]] = {
    **specs.ARB,
    "hyp1f1#c": _hyp1f1_c,
    "sph_bessel_k#c": _sph_k_c,
    "sph_bessel_k_prime#c": _sph_k_prime_c,
    "hyp2f1#c": _hyp2f1_c,
    "lambertw#c": _lambertw_c,
    # (by parts, as a part next to an overflowing one is below the 10^-REF_DIGITS that `_value`
    # rounds to 0 in mpmath references, but scored by itself)
    "hankel_1_prime#real": partial(_hankel_prime, sign=1),
    "hankel_2_prime#real": partial(_hankel_prime, sign=-1),
    "elliprc": _elliprc,
    "elliprj": _elliprj,
    "hypu": _hypu,
}


def _rustflags() -> str:
    return f"{os.environ.get('RUSTFLAGS', '')} {ALIGN}".lstrip()


def build(root: Path, target: Path) -> Path:
    """Build the dump program of the source tree `root` into `target`; returns its path."""
    manifest = root / accuracy.HERE.relative_to(accuracy.ROOT) / "Cargo.toml"
    cmd = ["cargo", "build", "--release", "--quiet", "--manifest-path", str(manifest)]
    env = {**os.environ, "RUSTFLAGS": _rustflags()}
    subprocess.run([*cmd, "--target-dir", str(target)], check=True, env=env)
    return target / "release" / "xsf-accuracy"


def _install(exe: Path, dst: Path) -> Path:
    """Copy `exe` to `dst`, unless it exists (renamed into place, for concurrent runs)."""
    if not dst.exists():
        part = dst.with_suffix(f".{os.getpid()}")
        shutil.copy2(exe, part)
        part.replace(dst)
    return dst


def program(rev: str | None) -> Path:
    """The dump program of the working tree (`rev` None), or of a commit."""
    if rev is None:
        # built in this checkout (not in `CACHE`, which worktrees can share), and run from a
        # copy named by its hash, which no later build replaces
        exe = build(accuracy.ROOT, accuracy.HERE / "target")
        digest = hashlib.sha256(exe.read_bytes()).hexdigest()
        return _install(exe, CACHE / f"xsf-accuracy-{digest[:16]}")
    git = ["git", "-C", str(accuracy.ROOT)]
    sha = subprocess.check_output(
        [*git, "rev-parse", "--verify", f"{rev}^{{commit}}"], text=True
    ).strip()
    flags = hashlib.sha256(_rustflags().encode()).hexdigest()
    exe = CACHE / f"xsf-accuracy-{sha}-{flags[:8]}"
    if not exe.exists():
        accuracy.log(f"building {rev} ({sha[:12]})")
        with tempfile.TemporaryDirectory() as tmp:
            tar = subprocess.check_output([*git, "archive", sha])
            subprocess.run(["tar", "-x", "-C", tmp], input=tar, check=True)
            _install(build(Path(tmp), Path(tmp) / "target"), exe)
    return exe


def run(exe: Path, lines: list[Line]) -> list[Value]:
    """The results of the lines (None where it panics), within the time of one run."""
    deadline = time.monotonic() + RUN_TIMEOUT + LINE_TIMEOUT * len(lines)
    out: list[Value] = []
    while len(out) < len(lines):
        try:
            todo = lines[len(out) :]
            out += accuracy.run_dump(
                [str(exe), "xsf"], todo, deadline - time.monotonic()
            )
        except subprocess.CalledProcessError as e:
            # (also if it dies without unwinding, e.g. by a signal)
            if "unknown function" in e.stderr or e.returncode != PANIC:
                raise
            # a panic writes the results before it as it unwinds
            out = [*out, *accuracy.parse(e.stdout), None][: len(lines)]
    return out


def evaluate(exe: Path, lines: list[Line]) -> list[Value] | str:
    """The results of the lines, or "unsupported", "exit <code>" or "timeout"."""
    try:
        return run(exe, lines)
    except subprocess.CalledProcessError as e:
        missing = "unknown function" in e.stderr
        return "unsupported" if missing else f"exit {e.returncode}"
    except subprocess.TimeoutExpired:
        return "timeout"


def _marks(doms: list[specs.Domain], i: int) -> tuple[float, ...]:
    """0, 1, -1, and the bounds of the distributions of argument `i`."""
    marks = [0.0, 1.0, -1.0]
    for d in doms:
        match d.dists[i] if d.dists else None:
            case specs.U(lo, hi):
                marks += [lo, hi]
            case specs.Offset(c):
                marks.append(c)
    return tuple(marks)


def _small(rng: random.Random) -> float:
    """0, or a power of 2 in [2^-52, 1/2] of a random sign."""
    return rng.choice((0.0, rng.choice((-1, 1)) * 2.0 ** -rng.randint(1, 52)))


class Mutator:
    """Mutations of the arguments of a function, from samples of its domains."""

    imag: Final[list[int]]
    real: Final[list[int]]
    params: Final[list[int]]
    marks: Final[dict[int, tuple[float, ...]]]

    def __init__(
        self, spec: specs.Spec, doms: list[specs.Domain], rng: random.Random
    ) -> None:
        samples = [d.sample(rng) for d in doms for _ in range(20)]
        # the arguments that are not integers (by their samples), their imaginary parts, the
        # others, and of those the parameters (not real parts)
        free = [i for i in range(len(spec.args)) if any(s[i] % 1 for s in samples)]
        self.imag = [i for i in free if spec.args[i] in IMAG]
        self.real = [i for i in free if i not in self.imag]
        self.params = [i for i in self.real if i + 1 not in self.imag]
        self.marks = {i: _marks(doms, i) for i in self.real}

    def __call__(self, rng: random.Random, args: accuracy.Args) -> accuracy.Args:
        a = list(args)
        if rng.random() < 0.2:
            k = rng.choice((1, 2))
            for i in self.params:
                a[i] = round(k * a[i], 0) / k
        # (the arguments more often, e.g. to a singular point)
        for i in self.real:
            if rng.random() < (0.25 if i in self.params else 0.5):
                t = rng.choice((a[i], round(a[i], 0), *self.marks[i]))
                a[i] = t + _small(rng) * max(1.0, abs(t))
        if self.real and rng.random() < 0.1:
            a[rng.choice(self.real)] = rng.choice((-1, 1)) * rng.choice(SPECIAL)
        if len(self.params) > 1 and rng.random() < 0.5:
            # e.g. a balanced c = a + b + m for hyp2f1, a2 = a1 + m, or x = v + m for Bessel
            k = min(len(self.params), rng.choice((2, 3, 3)))
            i, *js = rng.sample(self.params, k)
            a[i] = sum(rng.choice((-1, 1)) * a[j] for j in js)
            a[i] += rng.randint(-2, 2) + _small(rng)
        for i in self.imag:
            if rng.random() < 0.5:
                tiny = rng.choice((0.0, 2.0 ** -rng.randint(1, 1074)))
                a[i] = rng.choice((-1, 1)) * tiny
        return tuple(a)


def differ(x: Value, y: Value, rtol: float) -> bool:
    """Whether a part of two results differs by more than `rtol` (relative to the larger) or in
    the sign of a zero, or only one is a panic or an unsupported result."""
    if x is None or y is None or x == accuracy.UNSUPPORTED or y == accuracy.UNSUPPORTED:
        return x != y
    x, y = complex(x), complex(y)
    return not all(
        (
            math.isclose(u, v, rel_tol=rtol)
            and math.copysign(1, u) == math.copysign(1, v)
        )
        or (math.isnan(u) and math.isnan(v))
        for u, v in ((x.real, y.real), (x.imag, y.imag))
    )


def _arb_str(x: flint.arb) -> str:
    """A part of an Arb reference: exact if the ball is, within `F64_EXPS` (so that it rounds
    correctly to f64, e.g. at a midpoint), "0" (of an unknown sign) if it contains 0, else 30
    digits."""
    if x.is_exact():
        if not x.is_finite():
            return repr(float(x))
        man, exp = map(int, x.man_exp())
        if exp + man.bit_length() in F64_EXPS:
            return str(man << exp) if exp >= 0 else f"{man * 5**-exp}e{exp}"
    return "0" if x.contains(0) else x.str(30, radius=False)


def _x_log(name: str, args: accuracy.Args) -> complex | None:
    """The value at x = 0 (the first argument) of a function with a term x log(...), as SciPy:
    that of its other terms (0 log 0 = 0, where mpmath is NaN), for a y that is not NaN of
    `xlogy` and `xlog1py` (also complex), and y >= 0 of `rel_entr` and `kl_div`; else None."""
    match name, args:
        case "entr", (0,):
            return 0.0
        case "xlogy" | "xlog1py", (0, y) if not math.isnan(y):
            return 0.0
        case "xlogy#c" | "xlog1py#c", (0, 0, yr, yi) if not cmath.isnan(
            complex(yr, yi)
        ):
            return 0j
        case "rel_entr", (0, y) if y >= 0:
            return 0.0
        case "kl_div", (0, y) if y >= 0:
            return y
    return None


def _value(name: str, args: accuracy.Args) -> accuracy.Ref | str:
    """The reference at `args`, with Arb where `ARB` has the function, else as
    `accuracy.ref_task`, or `REJECTED` (where `ARB` rejects it), or an error string (e.g. for
    a NaN of mpmath where the function has a limit); the parts of a complex reference are 0
    where their sign is unknown."""
    spec = specs.BY_NAME[name]
    if (f := ARB.get(name)) is not None:
        best: flint.acb | None = None
        for prec in ARB_PRECS:
            with flint.ctx.workprec(prec):
                v = f(*map(flint.arb, args))
            if v is None:
                return REJECTED
            if (y := flint.acb(v)).rel_accuracy_bits() >= BITS:
                best = y
                # The parts are scored separately if either overflows.
                if all(
                    p.is_exact() or p.rel_accuracy_bits() >= BITS
                    for p in (y.real, y.imag)
                ):
                    break
        if best is not None:
            re, im = map(_arb_str, (best.real, best.imag))
            if spec.complex:
                return [[re, im], None]
            return [re, None] if best.imag.contains(0) else f"complex result {best}"
    r = accuracy.ref_task((name, args))
    if isinstance(r, list) and any(mp.isnan(p) for p in _mpfs(r)):
        return "NaN reference"
    if (
        spec.complex
        and not spec.componentwise
        and isinstance(r, list)
        and isinstance(r[0], list)
    ):
        tol = abs(mp.mpc(*r[0])) * mp.mpf(10) ** -REF_DIGITS
        r[0] = ["0" if abs(mp.mpf(p)) < tol else p for p in r[0]]
    return r


def _sided(args: accuracy.Args, at: set[int], tiny: float) -> accuracy.Args:
    """The arguments, with the zeros at `at` replaced by `tiny` (or an mpf of `SIDES`) times
    their sign."""
    return tuple(
        math.copysign(1, x) * tiny if i in at else x for i, x in enumerate(args)
    )


def _values(r: accuracy.Ref) -> list[str]:
    """The value of a reference, as a list of its parts."""
    v = r[0]
    return [v] if isinstance(v, str) else v or []


def _mpfs(r: accuracy.Ref) -> list[mp.mpf]:
    return [mp.mpf(p) for p in _values(r)]


def ref(line: Line) -> accuracy.Ref | str:
    """The reference (see `_x_log` and `_value`), or an error string. Use the side of a branch
    cut selected by signed zero parts of complex arguments (see `_side`). For zero result
    parts whose sign depends on real zero arguments, use the sign of the limit from their side.
    """
    # (also in a worker process, which does not inherit it)
    mp.mp.dps = specs.DPS
    try:
        return _ref(line)
    except Exception as e:  # noqa: BLE001
        # (a bug, which would otherwise only show as "no ref")
        accuracy.log(f"{line[0]}: reference failed: {e!r}")
        return "failed"


def _finite(r: accuracy.Ref | str) -> TypeGuard[accuracy.Ref]:
    return isinstance(r, list) and all(map(mp.isfinite, _mpfs(r)))


def _agree(x: accuracy.Ref, y: accuracy.Ref) -> bool:
    """Whether two finite references agree to `BITS` bits of the larger of the absolute value of
    the first and `DBL_MIN`."""
    u, v = (mp.mpc(*_mpfs(p)) for p in (x, y))
    return abs(u - v) <= mp.ldexp(max(abs(u), DBL_MIN), -BITS)


def _signs(r: accuracy.Ref, signs: Sequence[mp.mpf | int]) -> accuracy.Ref:
    """Encode known zero signs with nonzero decimals that round to zero."""
    parts = [
        f"{'-' if q < 0 else ''}1e-324" if x == 0 and q else p
        for p, x, q in zip(_values(r), _mpfs(r), signs, strict=True)
    ]
    return [parts if isinstance(r[0], list) else parts[0], r[1]]


def _side(
    name: str, args: accuracy.Args, at: set[int], r: accuracy.Ref
) -> accuracy.Ref | str:
    """The limit from the side of the signed zeros at `at`: the value at the smaller of two
    offsets of `SIDES` that agree (with the zero parts signed as at the larger), unless the other
    side agrees but `r`, the value at the point, does not (as at a branch point of z^TINY); else
    `r` (as near one of (1 - z)^0.01). Where the reference fails, or is the same non-real value on
    both sides, that at the last offset. A timeout is passed on."""
    last = r
    for i, d in enumerate(SIDES):
        s = _value(name, _sided(args, at, d))
        if not _finite(s):
            return s if s == "timeout" else last
        if i and _agree(last, s):
            t = _value(name, _sided(args, at, -SIDES[i - 1]))
            if t == "timeout":
                return t
            if _finite(t) and _agree(last, t) and not _agree(last, r):
                return r
            # (the signs of a tiny part, which Arb can tell at the larger offset)
            return _signs(s, list(map(mp.sign, _mpfs(last))))
        if i and mp.mpc(*_mpfs(s)).imag:
            t = _value(name, _sided(args, at, -d))
            if t == "timeout":
                return t
            if s == t:
                return last
        last = s
    return r


def _ref(line: Line) -> accuracy.Ref | str:
    name, args = line
    spec = specs.BY_NAME[name]
    if (v := _x_log(name, args)) is not None:
        # (exact, of an unknown sign)
        return [[repr(v.real), repr(v.imag)] if spec.complex else repr(v), None]
    zeros = {i for i, x in enumerate(args) if x == 0}
    imag = {i for i in zeros if spec.args[i] in IMAG}
    real = zeros - imag
    # the zero parts of complex arguments (a real one, e.g. at a cut along the imaginary axis)
    sides = imag | (real & {i - 1 for i, a in enumerate(spec.args) if a in IMAG})
    r = _value(name, args)
    if sides and _finite(r):
        r = _side(name, args, sides, r)
    if not real or not isinstance(r, list) or all(_mpfs(r)):
        return r
    near = _sided(args, imag, TINY)
    s, t = (_value(name, _sided(near, real, d)) for d in (TINY, -TINY))
    if "timeout" in (s, t):
        return "timeout"
    if not isinstance(s, list) or not isinstance(t, list):
        return r
    q, u = ([mp.sign(p) for p in _mpfs(v)] for v in (s, t))
    # (where the sign changes with those of the real zeros)
    return _signs(r, [a if a == -b else 0 for a, b in zip(q, u, strict=True)])


def verdict(eb: float, eh: float, *, f32: bool = False) -> str:
    # A regression exceeds both WORSE times the base error and four units of roundoff.
    floor = 2 * (F32_EPS if f32 else sys.float_info.epsilon)
    if eh > max(WORSE * eb, floor):
        return "regressed"
    if eb > max(WORSE * eh, floor):
        return "improved"
    return "both wrong" if min(eb, eh) > floor else "both right"


def _zero_midpoint(value: str, step: float) -> bool:
    """Whether the first rounding midpoint could have produced the cached decimal."""
    # Far below the first midpoint, Decimal can fail on the exponent.
    if abs(mp.mpf(value)) < mp.mpf(step) / 4:
        return False
    decimal = Decimal(value).copy_abs()
    # The cache keeps 30 significant digits but omits trailing zeros.
    with localcontext() as ctx:
        ctx.prec = max(accuracy.REPORT_DPS, len(decimal.as_tuple().digits))
        return decimal == Decimal(step) / 2


def _zero_errors(z: complex, r: accuracy.Ref, *, f32: bool) -> tuple[bool, bool, bool]:
    """Compare zeros and signs before severe misses. An exact zero has unknown sign."""
    normal, step = (F32_MIN, F32_TINY) if f32 else (DBL_MIN, TINY)
    parts = _mpfs(r)
    if not any(parts):
        return z != 0, False, False
    wrong_zero = wrong_sign = miss = False
    for u, value, p in zip((z.real, z.imag), _values(r), parts):
        f = nearest_f32(value) if f32 else float(value)
        if not p or (abs(u) >= normal and abs(f) >= normal):
            continue
        wrong_sign |= math.copysign(1, u) != mp.sign(p)
        if (u == 0) != (f == 0):
            wrong_zero |= abs(u or f) != step or not _zero_midpoint(value, step)
        else:
            miss |= (
                not f32 and (abs(u) < normal) != (abs(f) < normal)
            ) or accuracy.subnormal_miss(u, [value, None], f32=f32)
    return wrong_zero, wrong_sign, miss


def none_nan_verdict(x: Value, y: Value) -> str | None:
    if x == accuracy.UNSUPPORTED and y is not None and y != x and cmath.isnan(y):
        return "regressed"
    if y == accuracy.UNSUPPORTED and x is not None and x != y and cmath.isnan(x):
        return "improved"
    return None


def show_value(y: Value) -> str:
    return "panic" if y is None else str(y) if y == accuracy.UNSUPPORTED else repr(y)


def zero_verdict(x: complex, y: complex, r: accuracy.Ref, *, f32: bool = False) -> str:
    """Break a tie in favor of the result with the reference's zeros and signs."""
    base = _zero_errors(x, r, f32=f32)
    head = _zero_errors(y, r, f32=f32)
    if base != head:
        return "regressed" if base < head else "improved"
    return "both right"


def judge(
    x: Value,
    y: Value,
    r: accuracy.Ref | str | None,
    *,
    f32: bool = False,
    componentwise: bool = False,
) -> tuple[str, float, float]:
    """The kind (see `KINDS`) of the results of the base and the head, with their errors; a
    panic counts as a NaN, which is right only for `REJECTED`. If both are right, but only one
    has the zeros of the reference (see `_zero_errors`), the other is wrong. A change between
    `None` and a returned NaN has a verdict without a reference."""
    if kind := none_nan_verdict(x, y):
        return kind, math.inf, math.inf
    x, y = (math.nan if v is None or v == accuracy.UNSUPPORTED else v for v in (x, y))
    nan = [cmath.isnan(v) for v in (x, y)]
    if r == REJECTED:
        eb, eh = (0.0 if n else math.inf for n in nan)
        return verdict(eb, eh, f32=f32), eb, eh
    if not isinstance(r, list):
        return "unchecked" if r is None else "no ref", math.nan, math.nan
    eb, eh = (
        accuracy.error(v, r, f32=f32, componentwise=componentwise) for v in (x, y)
    )
    kind = verdict(eb, eh, f32=f32)
    if nan == [True, False] and eh > NAN_ERR and cmath.isfinite(y):
        kind = "regressed"
    if kind == "both right":
        kind = zero_verdict(x, y, r, f32=f32)
    return kind, eb, eh


def fuzz(
    spec: specs.Spec, exes: list[Path], pool: Pool, opts: argparse.Namespace
) -> tuple[list[int], list[tuple[float, str]]]:
    """The counts of `spec` (none if skipped) and its regressions with their head errors."""
    rng = random.Random(f"{opts.seed}:{spec.name}")
    calls = [d.call or spec.func for d in spec.domains]
    mutate = {
        c: Mutator(spec, [d for d, e in zip(spec.domains, calls) if e == c], rng)
        for c in dict.fromkeys(calls)
    }
    n = -(-opts.cases // len(spec.domains))

    def samples() -> list[Line]:
        return [
            (c, d.sample(rng)) for c, d in zip(calls, spec.domains) for _ in range(n)
        ]

    new = samples()
    seen: set[str] = set()
    # the inputs with their base and head results that differ by more than `RTOL`
    flagged: list[tuple[Line, Value, Value]] = []
    # the inputs that differ at all, to mutate while none are flagged
    fallback_seeds: list[Line] = []
    for _ in range(NEAR_ROUNDS + 1):
        fresh = {repr(c): c for c in ((c, mutate[c](rng, a)) for c, a in new)}
        fresh = [c for k, c in fresh.items() if k not in seen]
        seen.update(map(repr, fresh))
        with ThreadPoolExecutor() as threads:
            b, h = threads.map(evaluate, exes, [fresh] * len(exes))
        if isinstance(b, str) or isinstance(h, str):
            status = [y if isinstance(y, str) else "ok" for y in (b, h)]
            accuracy.log(f"{spec.name}: skipped, base {status[0]}, head {status[1]}")
            hung = [(math.inf, f"{spec.name}\t\t\t{status[1]}")]
            return [], hung if status[0] == "ok" and status[1] != "unsupported" else []
        batch = list(zip(fresh, b, h, strict=True))
        flagged += [c for c in batch if differ(c[1], c[2], RTOL)]
        if not flagged:
            fallback_seeds += [c[0] for c in batch if differ(c[1], c[2], 0.0)]
        # then mutants of the flagged inputs, else of those with any difference, if any
        seeds = [c[0] for c in flagged] or fallback_seeds
        new = rng.choices(seeds, k=opts.cases) if seeds else samples()
    # those with a panic first: it is a regression only where the function has a value (not
    # where it rejects the input)
    todo = sorted(
        (i for i, (_, x, y) in enumerate(flagged) if not none_nan_verdict(x, y)),
        key=lambda i: (None not in flagged[i][1:], rng.random()),
    )
    todo = todo[: opts.max_refs]
    tasks = [(spec.name, flagged[i][0][1]) for i in todo]
    refs = dict(zip(todo, pool.map(ref, tasks, chunksize=1), strict=True))
    count = Counter[str]()
    worse: list[tuple[float, str]] = []
    for i, ((_, args), x, y) in enumerate(flagged):
        r = refs.get(i)
        kind, eb, eh = judge(x, y, r, f32=spec.f32, componentwise=spec.componentwise)
        count[kind] += 1
        if kind == "regressed":
            v = r[0] if isinstance(r, list) else r
            v = " ".join(v) if isinstance(v, list) else v or ""
            show = [show_value(u) for u in (x, y)]
            cols = [spec.name, " ".join(map(repr, args)), *show, v]
            worse.append((eh, "\t".join([*cols, f"{eb:.1e}", f"{eh:.1e}"])))
    return [len(seen), len(flagged), *(count[k] for k in KINDS)], worse


def report(regressions: list[str]) -> Path | None:
    """Print the regressions, and write them to a new TSV file (for concurrent runs) in
    `accuracy.OUT`, if there are any; returns its path."""
    if not regressions:
        print("\nno regressions")
        return None
    head = "function\tinput\tbase\thead\treference\tbase error\thead error"
    accuracy.OUT.mkdir(exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", prefix="fuzz-diff-", suffix=".tsv", dir=accuracy.OUT, delete=False
    ) as f:
        f.writelines(f"{line}\n" for line in [head, *regressions])
    print(f"\n{len(regressions)} regressions, in {f.name}")
    for line in [head, *regressions[:10]]:
        print(line.replace("\t", "  "))
    return Path(f.name)


def add_comparison_args(ap: argparse.ArgumentParser) -> None:
    """Add the `--base`, `--head`, and `--only` options of a comparison."""
    ap.add_argument("--base", default="origin/master", help="(default: %(default)s)")
    ap.add_argument("--head", help="the revision to check (default: the working tree)")
    ap.add_argument("--only", nargs="+", default=[], help="spec or function names")


def select(ap: argparse.ArgumentParser, names: list[str]) -> list[specs.Spec]:
    """The specs, in order, with a spec or function name in `names` (all if empty)."""
    only = set(names)
    if unknown := only - {n for s in specs.SPECS for n in (s.name, s.func)}:
        ap.error(f"unknown spec or function: {', '.join(sorted(unknown))}")
    return [s for s in specs.SPECS if not only or only & {s.name, s.func}]


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__.splitlines()[0] if __doc__ else None
    )
    add_comparison_args(ap)
    ap.add_argument(
        "--cases", type=int, default=20000, help="inputs per spec and round"
    )
    ap.add_argument("--seed", default="0", help="the seed of the inputs")
    ap.add_argument("--max-refs", type=int, default=2000, help="references per spec")
    ap.add_argument("--jobs", type=int, default=8, help="reference worker processes")
    opts = ap.parse_args()
    chosen = select(ap, opts.only)
    CACHE.mkdir(parents=True, exist_ok=True)
    exes = [program(opts.base), program(opts.head)]
    mp.mp.dps = specs.DPS

    w = max(len(s.name) for s in chosen)
    print(f"{'function':<{w}}", *(f"{c:>10}" for c in ["cases", "flagged", *KINDS]))
    regressions: list[str] = []
    with multiprocessing.Pool(opts.jobs, maxtasksperchild=500) as pool:
        for spec in chosen:
            row, worse = fuzz(spec, exes, pool, opts)
            if row:
                print(f"{spec.name:<{w}}", *(f"{c:>10}" for c in row), flush=True)
            regressions += [line for _, line in sorted(worse, reverse=True)]

    sys.exit(1 if report(regressions) else 0)


if __name__ == "__main__":
    main()
