"""Replace xsref's references and tolerances in tables of `tests/data/xsref` by our own.

Usage (from the repository root; BASELINE holds xsref's tables as `convert.py` writes them):

    uv run --project tools tools/tables/generate.py BASELINE [--only TABLE,...] [--no-cache]
        [--jobs N]

For each entry of `mapping.ENTRIES`, every logical output of every row gets a status:

- convention (2): the inputs match a `mapping.Rule`, which xsf-rust must follow, and which must
  pass xsref's test (so xsref may differ where its tolerance allows it).
- gap (3): the inputs match a `mapping.Rule` with `gap`, which xsf-rust must follow. The
  reference is computed as for computed (1), but xsf-rust and xsf need not be near it. The
  tolerance is `XSF_WRONG` (or the floor, if larger). The table also keeps the rule's value,
  and the test must return that (as for a convention), and fail on the reference.
- computed (1): the mpmath reference at both `DPS`, which must agree to `AGREE`, round to the
  same f64 (or f32, for an f32 output), and be confirmed by Arb where its Arb version applies
  (or by an identity, without one). xsf-rust must be NaN or an infinity exactly where the
  reference is. The tolerance is the error of xsf (C++) in the table metric (see `tolerance`).
- legacy (0): the reference timed out, so xsref's value and tolerance stay. An output
  previously marked computed for the same input cannot fall back to legacy.

Anything else is an error, and then no table is written. The inputs, their order, and the row
flags stay as they are. The references are cached in `.cache/refs/` (see `stamp`), which does
not change the output, and a report per table goes to `.cache/reports/`.
"""

import argparse
import ast
import functools
import hashlib
import json
import math
import multiprocessing
import signal
import struct
import sys
from collections import Counter
from collections.abc import Callable
from fractions import Fraction
from multiprocessing.pool import Pool
from pathlib import Path
from typing import Final, NamedTuple

HERE: Final = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "accuracy"))

import flint
import mapping
import mpmath as mp
import specs

import accuracy

ROOT: Final = HERE.parent.parent
TABLES: Final = ROOT / "tests/data/xsref"
CACHE: Final = HERE / ".cache"

MAGIC: Final = b"XSFT"
VERSION: Final = 1
HEADER: Final = struct.Struct("<4sIIHHHH")
STATUS: Final = 1  # header flag: a status byte per logical output
SCALES: Final = 2  # header flag: an error scale per logical output
RULES: Final = 4  # header flag: the rule value of each output f64 (needs STATUS)
LEGACY, COMPUTED, CONVENTION, GAP = range(4)

DPS: Final = (50, 100)  # the digits of the two evaluations of a reference
AGREE: Final = 1e-30  # their largest difference, relative to max(|f|, scale)
ARB_DPS: Final = (75, 150, 300)
TIMEOUT: Final = 60  # seconds per evaluation
IDENTITY_ROWS: Final = 32  # the inputs that the identity of a table is checked on
CHANGES: Final = 12  # the changed references of an output that a report lists
# xsf counts as wrong from this error (half of the digits lost), for an f64 and an f32 output
XSF_WRONG: Final = 2.0**-26
XSF_WRONG_F32: Final = 2.0**-12

EPS: Final = sys.float_info.epsilon
DBL_MIN: Final = sys.float_info.min
DBL_MAX: Final = sys.float_info.max
DENORM_MIN: Final = 5e-324
ULP_AT_MAX: Final = EPS * DBL_MAX / 2
F32_EPS: Final = 2.0**-23
F32_MIN: Final = 2.0**-126
F32_MAX: Final = (2 - 2.0**-23) * 2.0**127

type Args = tuple[float, ...]
type Ref = list[str | None]  # [value, scale or None]
# table, sig, output, part, inputs, digits
type Task = tuple[str, str, int, int, Args, int]


def log(*a: object) -> None:
    print(*a, file=sys.stderr, flush=True)


def parts(z: complex) -> tuple[float, ...]:
    return (z.real, z.imag) if isinstance(z, complex) else (z,)


def abs_error(y: float, f: float) -> float:
    """xsf's `extended_absolute_error`: an infinity is one ulp past the largest f64."""
    if y == f or (math.isnan(y) and math.isnan(f)):
        return 0.0
    if math.isnan(y) or math.isnan(f):
        return math.inf
    for a, b in ((y, f), (f, y)):
        if math.isinf(a):
            return abs((math.copysign(DBL_MAX, a) - b) + math.copysign(ULP_AT_MAX, a))
    return abs(y - f)


def magnitude(f: float) -> float:
    """What xsf's `extended_relative_error` is relative to, with the sign of `f`."""
    if f == 0:
        return math.copysign(DENORM_MIN, f)
    if math.isinf(f):
        return math.copysign(DBL_MAX, f)
    return 1.0 if math.isnan(f) else f


def table_error(
    y: complex, f: complex, scale: float = 0.0, *, f32: bool = False
) -> float:
    """The table metric of `y` for the reference `f`, like in `testing/src/xsref.rs`."""
    f_parts = parts(f)
    y_parts = parts(y)
    tiny = F32_MIN if f32 else DBL_MIN
    for a, e in zip(y_parts, f_parts, strict=True):
        if 0 < abs(e) < tiny and (a == 0 or math.copysign(1, a) != math.copysign(1, e)):
            return math.inf
    errors = tuple(map(abs_error, y_parts, f_parts))
    d = math.hypot(*errors)
    m = [magnitude(x) for x in f_parts]
    e = d / math.hypot(*m)
    if math.isinf(math.hypot(*m)):  # the modulus of a complex reference overflows
        e = d / 2 / math.hypot(*(x / 2 for x in m))
    if not all(map(math.isfinite, f_parts)):
        for ref, error, mag in zip(f_parts, errors, m, strict=True):
            if math.isfinite(ref):
                e = max(e, error / abs(mag))
    return min(e, d / scale) if scale else e


def rtol_ill_conditioned(name: str, x: Args) -> float:
    """The smallest relative tolerance of the reader where the function is ill-conditioned, like
    `rtol_ill_conditioned` in `testing/src/xsref.rs`."""
    if name == "cyl_bessel_i" and x[0] < -100 and x[0] % 1 != 0:
        return 5e-15 * abs(x[0])
    return 0.0


def same_class(y: complex, f: complex, zeros: bool = True) -> bool:
    """Whether each part of `y` is NaN, the same infinity, or finite, like that of `f`; with
    `zeros`, also the same zero or nonzero (like in `testing/src/xsref.rs`)."""

    def same(a: float, e: float) -> bool:
        if math.isnan(e):
            return math.isnan(a)
        if math.isinf(e) or zeros and e == 0:
            return a == e and math.copysign(1, a) == math.copysign(1, e)
        return math.isfinite(a) and not (zeros and a == 0)

    return all(map(same, parts(y), parts(f), strict=True))


def number(s: str) -> complex:
    """A value of `testing/metric_vectors.tsv`: an f64, or `re,im`."""
    return complex(*map(float, s.split(","))) if "," in s else float(s)


def check_metric() -> None:
    """Check `table_error` on the test vectors that the reader checks too."""
    for line in (ROOT / "testing/metric_vectors.tsv").read_text().splitlines():
        if line and not line.startswith("#"):
            y, f, scale, e = line.split("\t")
            assert table_error(number(y), number(f), float(scale)) == float(e), line


class Baseline(NamedTuple):
    """A table of xsref, as `convert.py` writes it."""

    n_in: int
    n_out: int
    n_tol: int
    rows: list[bytes]  # the f64s of each row: inputs, outputs, tolerances
    flags: bytes  # the row flags


def read_baseline(path: Path) -> Baseline:
    data = path.read_bytes()
    magic, version, n_rows, n_in, n_out, n_tol, flags = HEADER.unpack_from(data)
    assert (magic, version, flags) == (MAGIC, VERSION, 0), (
        f"{path} is not xsref's table"
    )
    width = 8 * (n_in + n_out + n_tol)
    body = data[HEADER.size :]
    rows = [body[r * width : (r + 1) * width] for r in range(n_rows)]
    return Baseline(n_in, n_out, n_tol, rows, body[n_rows * width :])


def computed_inputs(
    path: Path, inputs: set[bytes], baseline: Baseline
) -> set[tuple[bytes, int]]:
    """Inputs and logical output indices already marked computed in the destination table."""
    if not path.exists():
        return set()
    data = path.read_bytes()
    invalid = f"{path}: invalid existing table"
    require(len(data) >= HEADER.size, invalid)
    magic, version, n_rows, n_in, n_out, n_tol, flags = HEADER.unpack_from(data)
    require(
        (magic, version) == (MAGIC, VERSION)
        and flags & ~(STATUS | SCALES | RULES) == 0
        and (not flags & RULES or flags & STATUS)
        and n_rows > 0
        and (n_in, n_out, n_tol) == (baseline.n_in, baseline.n_out, baseline.n_tol),
        invalid,
    )
    width = 8 * (
        n_in
        + n_out
        + n_tol
        + (n_tol if flags & SCALES else 0)
        + (n_out if flags & RULES else 0)
    )
    statuses = data[HEADER.size + n_rows * (width + 1) :]
    require(
        len(data)
        == HEADER.size + n_rows * (width + 1 + (n_tol if flags & STATUS else 0))
        and set(statuses) <= {LEGACY, COMPUTED, CONVENTION, GAP},
        invalid,
    )
    if not flags & STATUS:
        return set()
    computed = set()
    for r, start in enumerate(range(HEADER.size, HEADER.size + n_rows * width, width)):
        args = data[start : start + 8 * n_in]
        if args in inputs:
            computed.update(
                (args, i) for i in range(n_tol) if statuses[r * n_tol + i] == COMPUTED
            )
    return computed


def f64s(data: bytes) -> tuple[float, ...]:
    return struct.unpack(f"<{len(data) // 8}d", data)


def to_f32(x: float) -> float:
    """`x` rounded to an f32 (ties to even, infinite past the f32 range), as an f64."""
    try:
        return struct.unpack("<f", struct.pack("<f", x))[0]
    except OverflowError:
        return math.copysign(math.inf, x)


def value(x: tuple[float, ...]) -> complex:
    """The output with the f64s `x`."""
    return complex(*x) if len(x) == 2 else x[0]


def with_timeout[T](f: Callable[[], T]) -> T | None:
    """`f()`, or None if it takes longer than `TIMEOUT`."""
    signal.signal(signal.SIGALRM, accuracy._alarm)
    signal.alarm(TIMEOUT)
    try:
        return f()
    except accuracy.Timeout:
        return None
    finally:
        signal.alarm(0)


def digits(v: mp.mpf, dps: int) -> str:
    """`v` with `dps` digits, or exactly if it is a short binary fraction in the range of the
    f64s, such as the midpoint of two f64s, which `dps` digits could round to either side."""
    man, exp = v.man_exp
    if abs(man).bit_length() > 64 or not -1200 < exp < 1100:
        return mp.nstr(v, dps)
    return mp.nstr(v, max(dps, len(str(abs(man) * (5**-exp if exp < 0 else 2**exp)))))


def evaluate(task: Task) -> Ref | None:
    """A part of a reference as decimal strings with all digits, or None if it timed out."""
    table, sig, i, part, args, dps = task
    ref = mapping.ENTRIES[table, sig].outs[i].refs[part]

    def f() -> Ref:
        mp.mp.dps = dps
        v = ref(*map(mp.mpf, args))
        v, scale = v if isinstance(v, tuple) else (v, None)
        return [digits(mp.mpf(v), dps), None if scale is None else mp.nstr(scale, dps)]

    try:
        return with_timeout(f)
    except Exception as e:
        e.add_note(f"{table} {sig} [{i}] at {args}")
        raise


def residual(task: tuple[str, str, Args]) -> float | None:
    """The residual of the identity of a table, or None if it timed out."""
    table, sig, args = task

    def f() -> float:
        mp.mp.dps = DPS[1]
        identity = mapping.ENTRIES[table, sig].identity
        assert identity
        return float(abs(identity.residual(*map(mp.mpf, args))))

    return with_timeout(f)


def code_hash(path: str) -> str:
    """The hash of the code in `path`, without comments and formatting, so that only code
    changes recompute the references."""
    return hashlib.sha256(
        ast.dump(ast.parse(Path(path).read_text())).encode()
    ).hexdigest()


@functools.cache
def stamp() -> dict[str, str]:
    """What a cached reference depends on, other than its key."""
    return {
        **{p.name: code_hash(str(p)) for p in sorted(HERE.glob("*.py"))},
        "specs.py": code_hash(specs.__file__),
        "mpmath": mp.__version__,
        "python-flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__,
        "dtype": "f64",
    }


def references(tasks: list[Task], use_cache: bool, pool: Pool) -> dict[Task, Ref]:
    """The references of the tasks of one table, without those that timed out."""
    table, sig = tasks[0][:2]
    path = CACHE / "refs" / f"{table}-{sig}.json"

    def key(task: Task) -> str:
        _, _, i, part, args, dps = task
        return f"{i}.{part}/{dps}/{struct.pack(f'<{len(args)}d', *args).hex()}"

    cached: dict[str, Ref] = {}
    if use_cache and path.exists():
        data = json.loads(path.read_text())
        cached = data["refs"] if data["stamp"] == stamp() else {}

    todo = [t for t in tasks if key(t) not in cached]
    if todo:
        log(f"{table} {sig}: computing {len(todo)} references")
    new = zip(todo, pool.imap(evaluate, todo, chunksize=4), strict=True)
    cached |= {key(t): ref for t, ref in new if ref is not None}
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"stamp": stamp(), "refs": cached}))
    return {t: cached[key(t)] for t in tasks if key(t) in cached}


class Problem(Exception):
    """Something that needs a decision in the mapping."""


def require(ok: bool, why: str) -> None:
    if not ok:
        raise Problem(why)


def arb_confirms(arb: mapping.Arb, args: Args, ref: Ref) -> bool | None:
    """Whether the Arb ball of a reference is within `AGREE` of it; None without a ball."""
    v, scale = ref
    for dps in ARB_DPS:
        flint.ctx.dps = dps
        y = arb(*map(flint.arb, args))
        if y is None:
            return None
        x = flint.arb(v)
        diff = abs(y - x) - AGREE * abs(x).max(flint.arb(scale or "0"))
        if diff <= 0:
            return True
        if diff > 0:
            return False
    return False


def nearest_f32(s: str) -> float:
    """The f32 nearest to the decimal `s` (ties to even), as an f64, with the sign of `s`."""
    sign = -1.0 if s.startswith("-") else 1.0
    exp10 = int(s.partition("e")[2] or 0)
    if abs(exp10) > 400:  # far outside of the f32s, and too large for a `Fraction`
        return math.copysign(math.inf if exp10 > 0 else 0.0, sign)
    v = abs(Fraction(s))  # exact, so that it rounds once
    e = v.numerator.bit_length() - v.denominator.bit_length()
    e += v >= Fraction(2) ** e  # 2^(e - 1) <= v < 2^e
    q = max(e, -125) - 24  # the exponent of its ulp
    m = round(v / Fraction(2) ** q)
    # from the midpoint of F32_MAX and 2^128 on, it rounds to 2^128
    x = math.inf if m * Fraction(2) ** q > F32_MAX else math.ldexp(m, q)
    return math.copysign(x, sign)


def validated(
    lo: Ref, hi: Ref, arb: mapping.Arb | None, args: Args, f32: bool
) -> tuple[float, float, bool]:
    """The f64 (or with `f32`, f32) value and the scale (0 for none) of a part of a reference,
    and whether Arb confirms it. Its evaluations `lo` and `hi` must agree to `AGREE` and round
    to the same values."""
    mp.mp.dps = DPS[1]
    (v_lo, s_lo), (v_hi, s_hi) = ([mp.mpf(x or "0") for x in r] for r in (lo, hi))
    require(mp.isfinite(v_hi), f"{v_hi} is not finite, which needs a rule")
    bound = AGREE * max(abs(v_hi), s_hi)
    close = abs(v_lo - v_hi) <= bound and abs(s_lo - s_hi) <= bound
    # the nearest f64s (or f32s) of the decimal strings
    near = nearest_f32 if f32 else float
    (f_lo, scale_lo), (f, scale) = (
        (near(v or "0"), float(s or "0")) for v, s in (lo, hi)
    )
    require(close and (f_lo, scale_lo) == (f, scale), f"{lo} and {hi} differ")

    confirmed = None if arb is None else arb_confirms(arb, args, hi)
    require(confirmed is not False, f"Arb does not confirm {hi}")
    # a scale must be a normal f64, and a subnormal f has the absolute precision of the
    # smallest normal number
    tiny = F32_MIN if f32 else DBL_MIN
    if not DBL_MIN <= scale <= DBL_MAX:
        scale = tiny if 0 < abs(f) < tiny else 0.0
    return f, scale, bool(confirmed)


class Computed(NamedTuple):
    """A computed output of a row."""

    ref: complex  # the serialized reference
    scale: float
    e_rust: float  # the errors of xsf-rust and xsf in the table metric
    e_xsf: float
    by_arb: bool  # confirmed by Arb
    xsref: complex  # what it replaces


class Cell(NamedTuple):
    """A logical output of a row, as it is written."""

    status: int
    ref: bytes  # its f64s
    tol: bytes
    scale: float = 0.0
    rule: bytes = b""  # the f64s of a gap's rule value


class Result(NamedTuple):
    table: str
    sig: str
    data: bytes  # the table, unless there are problems
    report: list[str]
    problems: list[str]


def tolerance(
    c: Computed,
    override: mapping.Override | None,
    budget: float,
    floor: float,
    f32: bool,
) -> float:
    """The tolerance of a computed output: the error of xsf, so that the test (which accepts
    4 max(eps, tol)) means "at most 4 times less accurate than xsf". Under an override it is
    at most `budget`, the largest error of xsf-rust there, and an error of xsf above
    `XSF_WRONG` needs one. For a mixed finite/infinite reference with no usable xsf error,
    use an explicit floor if the stricter test already passes it. The tolerance is at least
    the mapped floor and, for an f32 output, the f32 eps (the test uses f64 eps)."""
    tol = min(c.e_xsf, budget) if override else c.e_xsf
    errors = f"xsf-rust: {c.e_rust:.2e}, xsf: {c.e_xsf:.2e}"
    wrong = XSF_WRONG_F32 if f32 else XSF_WRONG
    require(tol <= wrong, f"xsf is wrong, which needs an override ({errors})")
    if override and floor and math.isinf(c.e_xsf) and c.e_rust <= 4 * max(EPS, floor):
        ref_parts = parts(c.ref)
        if any(map(math.isinf, ref_parts)) and any(map(math.isfinite, ref_parts)):
            tol = floor
    tol = max(tol, floor, F32_EPS if f32 else 0)
    require(c.e_rust <= 4 * max(EPS, tol), f"xsf-rust fails the test ({errors})")
    return tol


def change(old: complex, new: complex) -> str:
    """How a reference changed: "same", "rounding" (at most an ulp), "value", or "class"."""

    def kind(a: float, b: float) -> int:
        if math.isnan(a) and math.isnan(b) or a.hex() == b.hex():
            return 0
        if not same_class(a, b):
            return 3
        return 1 if abs(a - b) <= math.ulp(max(abs(a), abs(b))) else 2

    kinds = map(kind, parts(old), parts(new), strict=True)
    return ("same", "rounding", "value", "class")[max(kinds)]


def describe(cells: dict[Args, tuple[Computed, float]], f32: bool) -> list[str]:
    """The report of the computed outputs of a logical output."""
    kinds = {args: change(c.xsref, c.ref) for args, (c, _) in cells.items()}
    changes = sorted(
        (
            (table_error(c.xsref, c.ref, f32=f32), args, c)
            for args, (c, _) in cells.items()
            if kinds[args] in ("value", "class")
        ),
        key=lambda x: x[0],
        reverse=True,
    )
    columns = zip(*((c.e_rust, c.e_xsf, tol) for c, tol in cells.values()), strict=True)
    return [
        "references: "
        + ", ".join(
            f"{n} {kind}" for kind, n in sorted(Counter(kinds.values()).items())
        ),
        f"confirmed by Arb: {sum(c.by_arb for c, _ in cells.values())}",
        "largest e_rust, e_xsf, tol: " + ", ".join(f"{max(x):.1e}" for x in columns),
        *(
            f"  {args}: {c.xsref!r} -> {c.ref!r} ({size:.1e}), xsf: {c.e_xsf:.1e}"
            for size, args, c in changes[:CHANGES]
        ),
    ]


def generate(
    table: str,
    sig: str,
    old: Baseline,
    cmds: tuple[list[str], list[str]],
    use_cache: bool,
    pool: Pool,
) -> Result:
    entry = mapping.ENTRIES[table, sig]
    types = sig.split("-")[1].split("_")
    widths = [{"f": 1, "d": 1, "cd": 2}[t] for t in types]
    f32 = [t == "f" for t in types]
    assert len(entry.outs) == len(widths) == old.n_tol and sum(widths) == old.n_out
    n = len(widths)
    starts = [old.n_in + sum(widths[:i]) for i in range(n)]
    rows = [f64s(row) for row in old.rows]
    inputs = [row[: old.n_in] for row in rows]
    cells = [(r, i) for r in range(len(rows)) for i in range(n)]

    # a rule sees the f64 inputs, so signed zeros and NaN
    rules = {
        (r, i): rule
        for r, i in cells
        if (rule := next((x for x in entry.outs[i].rules if x.when(inputs[r])), None))
    }
    # each part of each other output (and each gap) at both `DPS`
    tasks = {
        (r, i): [
            [(table, sig, i, part, inputs[r], dps) for dps in DPS]
            for part in range(widths[i])
        ]
        for r, i in cells
        if (r, i) not in rules or rules[r, i].gap
    }
    todo = [t for ts in tasks.values() for lo_hi in ts for t in lo_hi]
    refs = references(todo, use_cache, pool) if todo else {}
    timed_out = {
        cell
        for cell, ts in tasks.items()
        if any(t not in refs for lo_hi in ts for t in lo_hi)
    }
    previous = (
        computed_inputs(
            TABLES / table / f"{sig}.bin",
            {old.rows[r][: 8 * old.n_in] for r, _ in timed_out},
            old,
        )
        if timed_out
        else set()
    )
    lines = [(entry.outs[i].func, inputs[r]) for r, i in cells]
    rust, xsf = (
        dict(zip(cells, accuracy.run(cmd, lines), strict=True)) for cmd in cmds
    )

    new: dict[tuple[int, int], Cell] = {}
    computed: dict[tuple[int, int], Computed] = {}
    problems: list[str] = []
    notes = [Counter[str]() for _ in range(n)]
    for r, i in cells:
        out, a, tol = entry.outs[i], starts[i], old.n_in + old.n_out + i
        old_ref = value(rows[r][a : a + widths[i]])
        try:
            rule = rules.get((r, i))
            if rule and not rule.gap:
                # a convention must pass xsref's test, unless an override marks xsf (and so
                # xsref) wrong there, and xsf-rust must follow it already
                over = next((o for o in out.overrides if o.when(inputs[r])), None)
                ok = table_error(rule.value, old_ref, f32=f32[i]) <= 4 * max(
                    EPS, rows[r][tol]
                )
                require(
                    ok or over is not None,
                    f"xsref has {old_ref}, the rule {rule.value} ({rule.why})",
                )
                if over:
                    notes[i][f"override: {over.why}"] += 1
                ok = same_class(rust[r, i], rule.value)
                require(
                    ok, f"xsf-rust has {rust[r, i]}, the rule {rule.value} ({rule.why})"
                )
                notes[i][f"convention: {rule.why}"] += 1
                for name, x in (("xsref", old_ref), ("xsf", xsf[r, i])):
                    differs = not same_class(x, rule.value)
                    notes[i][f"conventions that {name} does not follow"] += differs
                ref = struct.pack(f"<{widths[i]}d", *parts(rule.value))
                new[r, i] = Cell(CONVENTION, ref, struct.pack("<d", 0.0))
            elif (r, i) in timed_out:
                require(
                    rule is None,
                    "the reference of a gap timed out, so it is a convention",
                )
                require(
                    (old.rows[r][: 8 * old.n_in], i) not in previous,
                    "reference timed out for an existing computed output",
                )
                notes[i]["legacy: the reference timed out"] += 1
                # the bytes of xsref's reference and tolerance
                ref = old.rows[r][8 * a :][: 8 * widths[i]]
                new[r, i] = Cell(LEGACY, ref, old.rows[r][8 * tol :][:8])
            else:
                arbs = out.arbs or (None,) * widths[i]
                checked = [
                    validated(refs[lo], refs[hi], arb, inputs[r], f32[i])
                    for (lo, hi), arb in zip(tasks[r, i], arbs, strict=True)
                ]
                f = value(tuple(f for f, _, _ in checked))
                if rule:
                    # xsf-rust must still follow the rule, like the reader's check of a gap,
                    # which reads the rule of an f32 output as an f32
                    want = (
                        value(tuple(map(to_f32, parts(rule.value))))
                        if f32[i]
                        else rule.value
                    )
                    require(
                        same_class(rust[r, i], want)
                        and table_error(rust[r, i], want, f32=f32[i]) <= 4 * EPS,
                        f"xsf-rust has {rust[r, i]}, the gap rule {rule.value} "
                        f"({rule.why}): replace the rule by a computed reference",
                    )
                    notes[i][f"gap: {rule.why}"] += 1
                else:
                    # no tolerance covers NaN or an infinity
                    ok = same_class(rust[r, i], f, zeros=False)
                    require(ok, f"xsf-rust has {rust[r, i]}, the reference {f}")
                scale = checked[0][1] if widths[i] == 1 else 0.0
                if out.scale_at is not None:
                    scale = out.scale_at(inputs[r], f)
                    require(
                        scale == 0 or DBL_MIN <= scale <= DBL_MAX,
                        f"invalid scale {scale}",
                    )
                e_rust, e_xsf = (
                    table_error(y[r, i], f, scale, f32=f32[i]) for y in (rust, xsf)
                )
                if not same_class(xsf[r, i], f, zeros=False):
                    e_xsf = math.inf
                by_arb = all(confirmed for _, _, confirmed in checked)
                computed[r, i] = Computed(f, scale, e_rust, e_xsf, by_arb, old_ref)
        except Problem as e:
            problems.append(f"[{i}] at {inputs[r]}: {e}")

    # the largest error of xsf-rust under each override
    overrides = {
        (r, i): next((o for o in entry.outs[i].overrides if o.when(inputs[r])), None)
        for r, i in computed
        if (r, i) not in rules  # xsf is not compared on a gap
    }
    floors = {
        (r, i): next((f for f in entry.outs[i].floors if f.when(inputs[r])), None)
        for r, i in computed
    }
    budgets: dict[tuple[int, mapping.Override | None], float] = {}
    for (r, i), c in computed.items():
        if (r, i) in rules:
            continue
        key = (i, overrides[r, i])
        budgets[key] = max(budgets.get(key, 0.0), c.e_rust)
    described: list[dict[Args, tuple[Computed, float]]] = [{} for _ in range(n)]
    for (r, i), c in computed.items():
        override, floor = overrides.get((r, i)), floors[r, i]
        low = floor.at(inputs[r]) if floor else 0.0
        ref = struct.pack(f"<{widths[i]}d", *parts(c.ref))
        if (r, i) in rules:
            # xsf-rust is wrong here, so only the test of a fix matters, which needs half the
            # digits, as for xsf
            tol = max(XSF_WRONG_F32 if f32[i] else XSF_WRONG, low)
            # the test must fail on what xsf-rust returns, like the reader of the table
            out_rust = rust[r, i]
            rtol = max(4 * max(EPS, tol), rtol_ill_conditioned(table, inputs[r]))
            if same_class(out_rust, c.ref) and (
                table_error(out_rust, c.ref, c.scale, f32=f32[i]) <= rtol
            ):
                problems.append(
                    f"[{i}] at {inputs[r]}: the gap rule {rules[r, i].value} "
                    f"({rules[r, i].why}) passes the test for the reference {c.ref} "
                    f"with the xsf-rust output {out_rust}: the gap is closed"
                )
                continue
            rule = struct.pack(f"<{widths[i]}d", *parts(rules[r, i].value))
            new[r, i] = Cell(GAP, ref, struct.pack("<d", tol), c.scale, rule)
            continue
        try:
            tol = tolerance(c, override, budgets[i, override], low, f32[i])
        except Problem as e:
            problems.append(f"[{i}] at {inputs[r]}: {e}")
            continue
        new[r, i] = Cell(COMPUTED, ref, struct.pack("<d", tol), c.scale)
        if override:
            notes[i][f"override: {override.why}"] += c.e_xsf > budgets[i, override]
        if floor:
            name = "floor" if callable(floor.tol) else f"floor {floor.tol:g}"
            notes[i][f"{name}: {floor.why}"] += tol == low
        described[i][inputs[r]] = (c, tol)

    # the identity, on an even spread of the computed inputs
    identity = entry.identity
    assert identity or all(out.arbs for out in entry.outs), "an identity is needed"
    picks = sorted(
        {inputs[r] for r, _ in computed if identity and identity.when(inputs[r])}
    )
    if len(picks) > IDENTITY_ROWS:
        step = (len(picks) - 1) / (IDENTITY_ROWS - 1)
        picks = [picks[round(j * step)] for j in range(IDENTITY_ROWS)]
    # (see `domain_diff.compare` for the chunksize)
    residuals = pool.map(residual, [(table, sig, args) for args in picks], chunksize=1)
    for args, res in zip(picks, residuals, strict=True):
        if res is None or not res <= AGREE:
            problems.append(f"the identity fails at {args}: {res}")

    status = Counter(cell.status for cell in new.values())
    counts = [status[code] for code in (COMPUTED, CONVENTION, GAP, LEGACY)]
    largest = max(filter(None, residuals), default=0.0)
    report = [
        f"# {table} {sig}",
        "{} computed, {} convention, {} gap, {} legacy".format(*counts),
        *(
            [f"identity: {len(picks)} inputs, residuals up to {largest:.1e}"]
            * bool(picks)
        ),
    ]
    for i, out in enumerate(entry.outs):
        report += ["", f"## [{i}] {out.func}"]
        report += [f"{k:6} {name}" for name, k in sorted(notes[i].items()) if k]
        report += describe(described[i], f32[i])

    data = b""
    if not problems:
        scaled = any(cell.scale for cell in new.values())
        ruled = any(cell.rule for cell in new.values())
        flags = STATUS | (SCALES if scaled else 0) | (RULES if ruled else 0)
        chunks = [HEADER.pack(MAGIC, VERSION, len(rows), old.n_in, old.n_out, n, flags)]
        for r, row in enumerate(old.rows):
            outs = [new[r, i] for i in range(n)]
            chunks.append(row[: 8 * old.n_in])
            chunks += [c.ref for c in outs] + [c.tol for c in outs]
            if scaled:
                chunks.append(struct.pack(f"<{n}d", *(c.scale for c in outs)))
            if ruled:
                # elsewhere than on a gap, the rule value is the reference
                chunks += [c.rule or c.ref for c in outs]
        data = b"".join([*chunks, old.flags, bytes(new[c].status for c in cells)])
    return Result(table, sig, data, report, problems)


def main() -> None:
    ap = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    ap.add_argument("baseline", type=Path, help="the tables that `convert.py` writes")
    ap.add_argument("--only", help="comma-separated tables")
    ap.add_argument("--no-cache", action="store_true", help="recompute all references")
    ap.add_argument("--jobs", type=int, default=2, help="reference worker processes")
    opts = ap.parse_args()
    baseline: Path = opts.baseline
    only = (
        opts.only.split(",") if opts.only else [table for table, _ in mapping.ENTRIES]
    )

    check_metric()
    lines = (TABLES / "MANIFEST.tsv").read_text().splitlines()
    manifest = [line.split("\t") for line in lines]
    index = {(line[0], line[1]): line for line in manifest}
    cmds = ([*accuracy.build_rust(), "xsf"], accuracy.build_cpp())

    results: list[Result] = []
    # recycle the workers, since mpmath caches grow at high precision
    with multiprocessing.Pool(opts.jobs, maxtasksperchild=500) as pool:
        for table, sig in mapping.ENTRIES:
            if table not in only:
                continue
            old = read_baseline(baseline / table / f"{sig}.bin")
            try:
                res = generate(table, sig, old, cmds, not opts.no_cache, pool)
            except Problem as e:
                sys.exit(f"no table written: {e}")
            results.append(res)
            index[table, sig][-1] = hashlib.sha256(res.data).hexdigest()
            (CACHE / "reports").mkdir(parents=True, exist_ok=True)
            text = "\n".join([*res.report, "", *res.problems])
            (CACHE / "reports" / f"{table}-{sig}.txt").write_text(text + "\n")
            log(f"{table} {sig}: {res.report[1]}, {len(res.problems)} problems")

    problems = [f"{res.table} {res.sig} {p}" for res in results for p in res.problems]
    if problems:
        sys.exit("\n".join(["no table written:", *problems[:40]]))
    for res in results:
        (TABLES / res.table / f"{res.sig}.bin").write_bytes(res.data)
    text = "".join("\t".join(line) + "\n" for line in manifest)
    (TABLES / "MANIFEST.tsv").write_text(text)
    log(f"wrote {len(results)} tables; the reports are in {CACHE / 'reports'}")


if __name__ == "__main__":
    main()
