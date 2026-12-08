"""Flag the changes of a PR that make the tests weaker.

Usage (from the repository root):

    python3 tools/check_loosened_tests.py [BASE [HEAD]]

Diffs `HEAD` (default: `HEAD`) against its merge base with `BASE` (default: `origin/master`), and
reports with file and line:

- a larger number below 0.1 (a tolerance, e.g. `rtol = 1e-14`, `const RTOL: f64 = 1e-5`,
  `close(a, b, 1e-10)`, `<= 1e-13 * x.abs()`) in a line that replaces a line of the same shape,
  or a tolerance that is not a literal anymore; this can also be another literal below 0.1 (the
  label allows it), but not one in a table row
- a new property-test exclusion (`prop_assume!`, `prop_filter`, `if` or `unless` clause of a
  property, `// known:` comment) in `tests/properties`
- a new `#[ignore]`
- a removed test (`#[test]` fn or `xsref::tests!` entry), unless a changed file gains a test of that
  name (a move), or a new test replaces it in the same file (a rename)
- removed rows of a test table, whose inputs no added row has
- a removed xsref table, or a removed row of one, or an output of a row that may accept a value
  that it rejected before, as `testing/src/xsref.rs` checks it (a computed or legacy output may get
  another reference, and a gap may close at its reference) (`tests/data/xsref`)

Test code is everything in `tests/` and `testing/`, and the `#[cfg(test)]` part of `src/`. The exit
status is 1 if there are findings. On GitHub Actions, they are also printed as annotations, and
`found=true|false` is written to `GITHUB_OUTPUT` (exit status 0).
"""

import math
import os
import re
import struct
import subprocess
import sys
from collections import Counter
from collections.abc import Iterator
from dataclasses import dataclass, field
from functools import cache
from pathlib import Path
from typing import NamedTuple

EPSILON = 2.0**-52
MAX = sys.float_info.max
DENORM_MIN = math.ulp(0.0)
# more than the relative rounding error of a bound here, and of the error in Rust
ROUNDING = 16 * EPSILON
# numbers below this are tolerances
SMALL = 0.1
XSREF = "tests/data/xsref/"
PROPERTIES = "tests/properties/"

NUM = r"(?>\d[\d_]*(?:\.[\d_]*)?(?:[eE][+-]?\d+)?)"
# `NUM * EPSILON` and `EPSILON * NUM`
EPSILON_MULTIPLE = re.compile(
    rf"(?:(?P<before>{NUM})\s*\*\s*(?:f64::)?EPSILON\b|\bEPSILON\s*\*\s*(?P<after>{NUM}))"
)
# a tolerance that is a named literal, or a name that is no literal
TOLERANCE_NAME = r"\b\w*tol\w*\b(?:\s*:\s*\w+)?\s*=\s*"
TOLERANCE_LITERAL = re.compile(TOLERANCE_NAME + NUM, re.IGNORECASE)
TOLERANCE_VARIABLE = re.compile(TOLERANCE_NAME + "[a-z_]", re.IGNORECASE)
# the `if` guard of `property!(check, name(args) if guard)` or `name(args) if guard`
PROPERTY_GUARD = r"^\s*(?:property!\([\w:]+,\s*)?[a-z_]\w*\(.*\)\s+if\b"
EXCLUSION = re.compile(
    rf"prop_assume!|prop_filter|\bunless\b|{PROPERTY_GUARD}|//\s*known:"
)
# an entry of `xsref::tests!`
TEST_ENTRY = re.compile(r"^\s*(\w+):\s*\"")
# the words of a table row that are numbers
ROW_WORD = re.compile(r"f64::[A-Z_]+|_f64|inf|nan|NAN|INFINITY")
FN = re.compile(r"\s*(?:(?:pub(?:\([^)]*\))?|async|unsafe|const)\s+)*fn\s+(\w+)")
ROW = re.compile(r"\s*[(\[][\d\s.,_+\-eE()\[\]]*\d[\d\s.,_+\-eE()\[\]]*[)\]],?\s*")
TOKEN = re.compile(NUM)


@dataclass(frozen=True)
class Finding:
    path: str
    line: int
    message: str


@dataclass(frozen=True)
class Line:
    no: int  # in the old file for a removed line, else in the new file
    text: str


@dataclass
class Hunk:
    """A run of changed lines"""

    path: str
    is_new: bool
    removed: list[Line] = field(default_factory=list)
    added: list[Line] = field(default_factory=list)


def git(*args: str) -> bytes:
    cmd = ["git", "rev-parse", "--show-toplevel"]
    top = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout.strip()
    # from the repository root, with unquoted paths
    cmd = ["git", "-C", top, "-c", "core.quotePath=false", *args]
    return subprocess.run(cmd, check=True, capture_output=True).stdout


def diff_path(name: str) -> str:
    """The path of a `---` or `+++` line of a diff, without its `a/` or `b/` prefix"""
    # Git ends a path with a space with a tab, and quotes one with special characters C-style
    name = name.removesuffix("\t")
    if name.startswith('"'):
        name = name[1:-1].encode().decode("unicode_escape").encode("latin-1").decode()
    return name[2:]


def hunks(diff: str) -> list[Hunk]:
    """The hunks of a `git diff -U0`"""
    out: list[Hunk] = []
    path, is_new, hunk = "", False, None
    old = new = 0
    # not `splitlines`, which also splits at U+2028 and others
    for text in diff.split("\n"):
        if text.startswith("diff --git "):
            is_new, hunk = False, None
        elif not hunk and text.startswith(("--- ", "+++ ")):
            if text == "--- /dev/null":
                is_new = True
            elif text != "+++ /dev/null":
                path = diff_path(text[4:])
        elif m := re.match(r"@@ -(\d+)(?:,\d+)? \+(\d+)", text):
            old, new = int(m[1]), int(m[2])
            hunk = Hunk(path, is_new)
            out.append(hunk)
        elif hunk and text.startswith("-"):
            hunk.removed.append(Line(old, text[1:]))
            old += 1
        elif hunk and text.startswith("+"):
            hunk.added.append(Line(new, text[1:]))
            new += 1
        elif hunk and text[:1] in " ":
            # a context line between merged hunks (`diff.interHunkContext`), which is empty with
            # `diff.suppressBlankEmpty`
            old += 1
            new += 1
    return out


def blob(rev: str, path: str) -> str:
    """The text of a file at a revision, which is empty if there is none"""
    try:
        return git("show", f"{rev}:{path}").decode(errors="replace")
    except subprocess.CalledProcessError:
        return ""


@cache
def test_start(rev: str, path: str) -> int:
    """The first line of the test code of a file, which is the whole file in a test directory"""
    if path.startswith(("tests/", "testing/")):
        return 0
    for i, line in enumerate(blob(rev, path).split("\n"), 1):
        if line.strip() == "#[cfg(test)]":
            return i
    return sys.maxsize


def test_names(rev: str, path: str) -> list[tuple[str, int]]:
    """The names and lines of the tests of a file: `#[test]` functions and `xsref::tests!` entries

    Tests of a `macro_rules` body (`#[test] fn $name` in `tests/properties/macros.rs`) are not
    keyed by name, so removing a `property!(...)` call is not flagged.
    """
    lines = blob(rev, path).split("\n")
    start = test_start(rev, path)
    names: list[tuple[str, int]] = []
    for i, text in enumerate(lines, 1):
        if i < start:
            continue
        if text.strip() == "#[test]":
            # the function follows, possibly after other attributes and doc comments
            for after in lines[i:]:
                if m := FN.match(after):
                    names.append((m[1], i))
                    break
                if not after.strip().startswith(("#[", "//")):
                    break
        elif m := TEST_ENTRY.match(text):
            names.append((m[1], i))
    return names


def test_lines(rev: str, path: str, lines: list[Line]) -> list[Line]:
    """The lines that are test code"""
    return [ln for ln in lines if ln.no >= test_start(rev, path)] if lines else []


def is_row(text: str) -> bool:
    return ROW.fullmatch(ROW_WORD.sub("", text.split("//")[0])) is not None


def numbers(text: str) -> tuple[float, ...]:
    """The number literals of a line, where a multiple of `EPSILON` is its value"""

    def multiple(m: re.Match[str]) -> str:
        return repr(float((m["before"] or m["after"]).replace("_", "")) * EPSILON)

    text = EPSILON_MULTIPLE.sub(multiple, text.split("//")[0])
    return tuple(float(t.replace("_", "")) for t in TOKEN.findall(text))


def inputs(text: str) -> tuple[float, ...]:
    """The inputs of a table row: all its numbers but the last"""
    return numbers(text)[:-1]


def plural(n: int, noun: str) -> str:
    return f"{n} {noun}" + "s" * (n != 1)


def shape(text: str) -> str:
    """A line without its numbers, to find the line that replaces it"""
    return re.sub(NUM, "#", "".join(text.split()))


def loosened(path: str, removed: list[Line], added: list[Line]) -> Iterator[Finding]:
    """The larger small numbers (tolerances) of the lines that replace a line of the same shape"""
    old = list(removed)
    for ln in added:
        match = next((o for o in old if shape(o.text) == shape(ln.text)), None)
        if match:
            old.remove(match)
            if not is_row(ln.text):
                for x, y in zip(numbers(match.text), numbers(ln.text), strict=False):
                    if 0 < x < SMALL and y > x * (1 + 1e-9):
                        yield Finding(path, ln.no, f"tolerance {y:.3g} > {x:.3g}")
        elif TOLERANCE_VARIABLE.search(ln.text) and any(
            TOLERANCE_LITERAL.search(o.text) for o in old
        ):
            # a tolerance that became a variable, whose value is unknown
            yield Finding(path, ln.no, "tolerance is not a literal anymore")


def check_code(diff: str, base: str, head: str) -> list[Finding]:
    out: list[Finding] = []
    gone_rows: list[tuple[str, Line]] = []
    # a row with the same inputs as a removed one only gets other outputs
    added_rows: set[tuple[float, ...]] = set()
    all_hunks = hunks(diff)
    paths = dict.fromkeys(h.path for h in all_hunks)
    for h in all_hunks:
        removed = test_lines(base, h.path, h.removed)
        added = test_lines(head, h.path, h.added)
        out.extend(loosened(h.path, removed, added))
        for ln in added:
            if "#[ignore" in ln.text:
                out.append(Finding(h.path, ln.no, "ignored test"))
            # a new file is a new test, which is not weakened
            if (
                not h.is_new
                and h.path.startswith(PROPERTIES)
                and EXCLUSION.search(ln.text)
            ):
                out.append(Finding(h.path, ln.no, "property-test exclusion"))
        gone_rows += [(h.path, ln) for ln in removed if is_row(ln.text)]
        added_rows |= {inputs(ln.text) for ln in added if is_row(ln.text)}

    gone: list[tuple[str, str, int]] = []
    new: dict[str, Counter[str]] = {}
    for path in paths:
        old, cur = test_names(base, path), test_names(head, path)
        before, after = Counter(n for n, _ in old), Counter(n for n, _ in cur)
        new[path] = after - before
        # of equal names, the last ones are the removed ones
        keep = after.copy()
        for name, line in old:
            if keep[name] > 0:
                keep[name] -= 1
            else:
                gone.append((path, name, line))
    for path, name, line in gone:
        # a move gives the name to another changed file
        if mover := next((p for p in paths if p != path and new[p][name] > 0), None):
            new[mover][name] -= 1
        # a rename gives a new name to the file, unless the function remains
        elif not re.search(rf"\bfn\s+{name}\b", blob(head, path)) and (
            fresh := next(iter(+new[path]), None)
        ):
            new[path][fresh] -= 1
        else:
            out.append(Finding(path, line, f"removed test `{name}`"))
    if missing := [(p, ln) for p, ln in gone_rows if inputs(ln.text) not in added_rows]:
        path, ln = missing[0]
        out.append(
            Finding(
                path, ln.no, f"removed {plural(len(missing), 'row')} of a test table"
            )
        )
    return out


LEGACY, COMPUTED, CONVENTION, GAP = range(4)


class Output(NamedTuple):
    """A logical output of a row of an xsref table"""

    status: int  # LEGACY, COMPUTED, CONVENTION, or GAP
    tol: float
    scale: float
    # the parts of the reference
    ref: tuple[float, ...]
    # the parts of the rule value of a gap (None without one: any wrong output)
    rule: tuple[float, ...] | None


def parse_table(data: bytes) -> dict[bytes, list[Output]]:
    """The outputs of each row of an xsref table, by the bytes of its inputs

    The format is described in `tests/data/xsref/README.md`.
    """
    if data[:4] != b"XSFT":
        msg = "not an xsref table"
        raise ValueError(msg)
    n_rows, n_in, n_out, n_tol, flags = struct.unpack_from("<IHHHH", data, 8)
    has_status, scaled, ruled = (bool(flags & bit) for bit in (1, 2, 4))
    width = n_in + n_out + n_tol * (1 + scaled) + n_out * ruled
    # like the reader of the tables, which rejects other lengths and rules without statuses
    if (ruled and not has_status) or len(data) != 20 + n_rows * (
        8 * width + 1 + n_tol * has_status
    ):
        msg = "invalid xsref table"
        raise ValueError(msg)
    values = struct.unpack_from(f"<{n_rows * width}d", data, 20)
    # without statuses, the outputs are legacy ones
    statuses = data[20 + 8 * n_rows * width + n_rows :] or bytes(n_rows * n_tol)
    size = n_out // n_tol

    rows: dict[bytes, list[Output]] = {}
    for r in range(n_rows):
        row = values[r * width : (r + 1) * width]
        refs = row[n_in : n_in + n_out]
        tols = row[n_in + n_out : n_in + n_out + n_tol]
        rest = row[n_in + n_out + n_tol :]
        # without scales there are none (0)
        scales = rest[: n_tol * scaled] or (0.0,) * n_tol
        rules = rest[n_tol * scaled :]
        status = statuses[r * n_tol : (r + 1) * n_tol]
        rows[struct.pack(f"<{n_in}d", *row[:n_in])] = [
            Output(
                status[i],
                tols[i],
                scales[i],
                refs[i * size : (i + 1) * size],
                rules[i * size : (i + 1) * size]
                if status[i] == GAP and rules
                else None,
            )
            for i in range(n_tol)
        ]
    return rows


def same(a: tuple[float, ...], b: tuple[float, ...]) -> bool:
    """Whether values are equal, per part with zero signs kept (`float.hex` of any NaN is `nan`)"""
    return len(a) == len(b) and all(
        x.hex() == y.hex() for x, y in zip(a, b, strict=True)
    )


class Check(NamedTuple):
    """What `Check::failure` of `testing/src/xsref.rs` accepts: the values in the classes of the
    parts of `ref`, by the strictness of a status, whose error is at most `rtol`"""

    # LEGACY: no classes, COMPUTED: NaN and the infinities, CONVENTION: also the zeros
    strict: int
    ref: tuple[float, ...]
    rtol: float
    scale: float


class Gap(NamedTuple):
    """What a gap accepts: what `rule` accepts (anything if None), and `ref` rejects"""

    rule: Check | None
    ref: Check


def exact(strict: int, rtol: float, x: float) -> bool:
    """Whether a part is a class of its own, which only that value passes (a legacy NaN only below
    an infinite tolerance, which any error passes)"""
    return (
        (math.isnan(x) and (strict > LEGACY or rtol < math.inf))
        or (strict >= COMPUTED and math.isinf(x))
        or (strict == CONVENTION and x == 0)
    )


def check(strict: int, ref: tuple[float, ...], tol: float, scale: float) -> Check:
    """What an output of the strictness of a status accepts"""
    # like `max` in Rust, which ignores a NaN tolerance
    rtol = 4 * max(EPSILON, tol)
    if all(exact(strict, rtol, x) for x in ref):
        # the tolerance and the scale don't matter (the error is 0)
        return Check(strict, ref, 0.0, 0.0)
    return Check(strict, ref, rtol, scale)


def accepts(out: Output) -> Check | Gap:
    if out.status != GAP:
        return check(out.status, out.ref, out.tol, out.scale)
    # the rule value with a tolerance of 0, and the reference as a convention (with the zeros)
    rule = None if out.rule is None else check(CONVENTION, out.rule, 0.0, 0.0)
    return Gap(rule, check(CONVENTION, out.ref, out.tol, out.scale))


def radii(c: Check) -> tuple[float, ...]:
    """Bounds of `|actual - ref|` per part of what a check accepts, rounded up

    Like `table_error` of `testing/src/xsref.rs`, the error is relative to the magnitude of `ref`,
    where a zero counts as the smallest subnormal, an infinity as `f64::MAX`, and NaN as 1 (or to
    the part itself, if it is finite and another one is not), or else to `scale`.
    """
    parts = [1.0 if math.isnan(x) else min(max(abs(x), DENORM_MIN), MAX) for x in c.ref]
    mixed = not all(map(math.isfinite, c.ref))
    return tuple(
        0.0
        if exact(c.strict, c.rtol, x)
        else c.rtol
        * max(p if mixed and math.isfinite(x) else math.hypot(*parts), c.scale)
        * (1 + ROUNDING)
        for x, p in zip(c.ref, parts, strict=True)
    )


def subset(n: Check | None, o: Check | None) -> bool:
    """Whether `o` accepts all that `n` accepts, where None accepts anything"""
    if o is None or n is None:
        return o is None

    def wider(x: float, r: float) -> bool:
        # with fewer classes, `n` can accept another value of a part that is a class in `o`, or a
        # zero or an infinity next to a small or a large one, which `o` rejects
        return (exact(o.strict, o.rtol, x) and not exact(n.strict, n.rtol, x)) or (
            (n.strict < COMPUTED <= o.strict and MAX - abs(x) <= r)
            or (n.strict < CONVENTION == o.strict and abs(x) <= r)
        )

    return (
        same(n.ref, o.ref)
        and n.rtol <= o.rtol
        and n.scale <= o.scale
        and not any(map(wider, n.ref, radii(n)))
    )


def disjoint(n: Check | None, o: Check) -> bool:
    """Whether `n` accepts nothing that the convention check `o` accepts: a part of the values of
    one is in no class of the other, or too far from it"""
    if n is None:
        return False

    def apart(x: float, y: float, r: float) -> bool:
        if exact(n.strict, n.rtol, x):
            # `o` takes a part that is no zero, NaN, or infinity as finite and nonzero
            return not same((x,), (y,))
        if math.isfinite(x) and math.isfinite(y):
            return abs(x - y) > r
        # NaN or an infinity that is no class of `n`: only an infinite tolerance passes NaN, and
        # an infinity only passes without classes
        return (math.isnan(y) and n.rtol < math.inf) or (
            math.isinf(y) and n.strict >= COMPUTED
        )

    return any(
        apart(x, y, a + b)
        for x, y, a, b in zip(n.ref, o.ref, radii(n), radii(o), strict=True)
    )


def output_loosened(old: Output, new: Output) -> bool:
    """Whether `new` may accept a value that `old` rejects, unless it closes a gap: a computed
    output at its reference"""
    if max(old.status, new.status) < CONVENTION:
        # a reference that is no rule value is the true value, which only gets more accurate
        old = old._replace(ref=new.ref)
    o, n = accepts(old), accepts(new)
    if isinstance(o, Check):
        return not subset(n.rule if isinstance(n, Gap) else n, o)
    if isinstance(n, Gap):
        # a smaller exclusion of the reference only matters where the rule value is near it
        return not (
            subset(n.rule, o.rule) and (subset(o.ref, n.ref) or disjoint(n.rule, o.ref))
        )
    closes = new.status == COMPUTED and subset(
        n, check(COMPUTED, old.ref, old.tol, old.scale)
    )
    return not (closes or (subset(n, o.rule) and disjoint(n, o.ref)))


def check_tables(base: str, head: str, changed: list[tuple[str, str]]) -> list[Finding]:
    """The findings of the changed xsref tables, as `(git status, path)`"""
    out: list[Finding] = []
    # a table whose bytes reappear in an added `.bin` was moved, not removed
    added = {
        git("show", f"{head}:{name}")
        for status, name in changed
        if status == "A" and name.endswith(".bin")
    }
    for status, name in changed:
        if status == "A" or not name.endswith(".bin"):
            continue
        old_data = git("show", f"{base}:{name}")
        if status == "D":
            if old_data not in added:
                out.append(Finding(name, 1, "removed xsref table"))
            continue
        old, new = parse_table(old_data), parse_table(git("show", f"{head}:{name}"))
        if missing := sum(k not in new for k in old):
            out.append(
                Finding(name, 1, f"removed {plural(missing, 'row')} of an xsref table")
            )
        # a larger tolerance or scale, or a weaker status
        if looser := sum(
            k in new
            and any(output_loosened(o, n) for o, n in zip(v, new[k], strict=True))
            for k, v in old.items()
        ):
            out.append(
                Finding(
                    name,
                    1,
                    f"larger tolerance or scale, or weaker status in {plural(looser, 'xsref row')}",
                )
            )
    return out


def find(base: str, head: str) -> list[Finding]:
    merge_base = git("merge-base", base, head).decode().strip()
    diff = git("diff", "--text", "--no-renames", "-U0", merge_base, head, "--", "*.rs")
    changed = [
        (status, path)
        for line in git(
            "diff", "--name-status", "--no-renames", merge_base, head, "--", XSREF
        )
        .decode()
        .splitlines()
        for status, path in [line.split("\t")]
    ]
    return check_code(diff.decode(errors="replace"), merge_base, head) + check_tables(
        merge_base, head, changed
    )


def main(argv: list[str]) -> int:
    base = argv[1] if len(argv) > 1 else "origin/master"
    head = argv[2] if len(argv) > 2 else "HEAD"
    findings = sorted(find(base, head), key=lambda f: (f.path, f.line))
    for f in findings:
        print(f"{f.path}:{f.line}: {f.message}")
        if os.environ.get("GITHUB_ACTIONS"):
            print(f"::warning file={f.path},line={f.line}::{f.message}")
    # in CI, the findings are an output (so that only they, not a crash, can be allowed)
    if output := os.environ.get("GITHUB_OUTPUT"):
        with Path(output).open("a", encoding="utf-8") as fh:
            fh.write(f"found={str(bool(findings)).lower()}\n")
        return 0
    return 1 if findings else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
