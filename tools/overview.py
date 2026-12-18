"""Build the function overview after cargo doc --no-deps --all-features."""

import argparse
import math
import os
import re
import statistics
import sys
import tomllib
from collections import Counter, defaultdict
from collections.abc import Iterator
from html import unescape
from pathlib import Path
from typing import Final, NamedTuple, Never

from jinja2 import StrictUndefined, Template
from markupsafe import Markup, escape

from check_functions import INDEX, TABLE

ACCURACY = Path("docs/accuracy.md")
PERFORMANCE = Path("docs/performance.md")
HARNESS = Path("tools/accuracy/harness.cpp")
TEMPLATE: Final = Template(
    Path(__file__).with_suffix(".jinja").read_text(),
    autoescape=True,
    trim_blocks=True,
    lstrip_blocks=True,
    undefined=StrictUndefined,
)
OUTPUT = INDEX.parents[1] / "overview/index.html"
# The smallest bad error in machine epsilons of the row's type, and the f32 epsilon (as `BAD_EPS`
# in accuracy.py and `F32_EPS` in binary32.py, which this cannot import)
BAD_EPS = 2**12
F32_EPS = 2.0**-23
# The unit roundoff, the least error the domain gmeans count, so an exact domain counts as this
# instead of making the gmean of a function 0 (it is only 0 if all are exact).
GMEAN_FLOOR = 2.0**-53
SLOW = 2
# The least failure share, in percent, printed as a number: two significant digits of a smaller
# share would widen the column.
SHARE_FLOOR = 0.01
FAST = 1 / SLOW
MARKS = {"❗": "bad", "⚡": "fast"}
UNITS = ("ns", "µs", "ms", "s")
NAME = r"(\w+)((?:\[\d+\]|\.\d+)?)"
COUNT = r"\d{1,3}(?:,\d{3})*"
MARK = r"[*†‡§‖¶]+"
NUMBER = r"\d+(?:\.\d*)?(?:e[+-]\d+)?"
MISSES = r"<br>↓[1-9]\d*"
ITEM = r"((?:#\[[^\]]*\]\s*)+)pub fn (\w+)"
ZERO_FAMILIES = {
    "fresnel_zeros.0": "fresnel_s_zeros",
    "fresnel_zeros.1": "fresnel_c_zeros",
    **{
        f"{f}_zeros": "kelvin_zeros"
        for f in ("ber", "bei", "ker", "kei", "berp", "beip", "kerp", "keip")
    },
}


class Source:
    """Consume every nonblank table line, retaining its location for diagnostics."""

    path: Final[Path]
    lines: Final[list[str]]
    rows: Final[Iterator[tuple[int, str]]]

    def __init__(self, path: Path) -> None:
        self.path = path
        self.lines = path.read_text().splitlines()
        self.rows = ((i, s) for i, s in enumerate(self.lines, 1) if s)
        self.advance()

    def advance(self) -> None:
        self.number, self.line = next(self.rows, (len(self.lines) + 1, ""))

    def fail(self, reason: str) -> Never:
        raise ValueError(f"{self.path}:{self.number}: {reason}: {self.line[:100]}")

    def take(self, pattern: str) -> tuple[str, ...]:
        if not (match := re.fullmatch(pattern, self.line)):
            self.fail("unexpected format")
        self.advance()
        return match.groups("")

    def tables(self) -> Iterator[int]:
        self.take("# .+")
        while self.line and not self.line.startswith(("#", "|", "<")):
            self.advance()
        end = ("## Not covered", "## Method")
        if self.line in end:
            self.fail("no tables")
        while self.line not in end:
            self.take("###? .+")
            if not self.line.startswith("### "):
                yield self.number


def functions(path: Path) -> dict[str, list[tuple[str, str]]]:
    src = Source(path)
    while src.line and "|" not in src.line:
        src.advance()
    # The optional third column names the SciPy backend.
    src.take(r"\| +SciPy +\| +`\w+` +\|(?: +SciPy backend +\|)?")
    src.take(r"\| +-+ +\| +-+ +\|(?: +-+ +\|)?")
    result: dict[str, list[tuple[str, str]]] = defaultdict(list)
    while src.line:
        scipy, url, names = src.take(
            r"\| +(?:\[`([\w.]+)`\]\((https://[^ )]+)\))? *\| +"
            r"(`\w+!?`(?:, `\w+!?`)*)? *\|(?:[^|]*\|)?"
        )
        for name in re.findall(r"`(\w+)`", names):  # omit macros
            links = result[name]
            if scipy:
                links.append((url, scipy))
    return result


def rustdoc(path: Path) -> dict[str, str]:
    text = path.read_text()
    items = re.search(r'<h2 id="functions"[^>]*>.*?</h2><dl class="item-table">', text)
    if not items:
        raise ValueError(f"{path}:1: missing rustdoc functions")
    pos = items.end()
    result: dict[str, str] = {}
    entry = re.compile(
        r'<dt><a class="fn" href="fn\.(\w+)\.html"[^>]*>[^<]*(?:<wbr>[^<]*)*</a>'
        # The crate feature badge of `doc(cfg)`
        r'(?:<wbr><span class="stab portability"[^>]*>(?:(?!</?dt>).)*?</span>)?'
        r"</dt><dd>((?:(?!</?dt>).)+?)</dd>",
        re.DOTALL,
    )
    while not text.startswith("</dl>", pos):
        if not (item := entry.match(text, pos)):
            line = text.count("\n", 0, pos) + 1
            raise ValueError(f"{path}:{line}: unexpected rustdoc entry")
        name, summary = item.groups()
        plain = unescape(re.sub("<[^>]+>", "", summary))
        result[name] = " ".join(plain.split())
        pos = item.end()
    return result


def aliases(root: Path) -> dict[str, str]:
    """Map each `#[doc(alias)]` name under root that names one function to it."""
    targets: dict[str, set[str]] = defaultdict(set)
    for path in root.rglob("*.rs"):
        for attributes, name in re.findall(ITEM, path.read_text()):
            for alias in re.findall(r'alias = "(\w+)"', attributes):
                targets[alias].add(name)
    return {alias: names.pop() for alias, names in targets.items() if len(names) == 1}


class Row(NamedTuple):
    label: str
    domain: str
    cells: list[str]
    values: list[float | None]
    misses: tuple[int, int] = (0, 0)
    infinite: tuple[int, int] = (0, 0)
    ref: str = "—"
    points: int = 0

    def formatted(self) -> Iterator[tuple[str, bool, str]]:
        for cell in self.cells:
            bold = cell.startswith("**") or "<b>" in cell
            text = re.sub(r"<[^>]+>", "", cell.replace("<br>", " ")).strip("*")
            text = re.sub(r"∞\s\((\d+)\)|↓(\d+)", symbol_last, text)
            text = re.sub(r"(\d)x$", r"\1×", text)
            text = re.sub(r" (?=[\d,]+[∞↓])", "\n", text)
            mark = next((m for m in MARKS if m in text), "")
            text = text.replace(mark, "").replace("∅", "∅\N{NO-BREAK SPACE}")
            yield text, bold, MARKS.get(mark, "")


class Cell(NamedTuple):
    """A summary cell: sort key, text, boldness, mark class and tooltip."""

    key: str = ""
    text: str = ""
    bold: bool = False
    mark: str = ""
    tip: str = ""


MISSING = Cell()


def symbol_last(match: re.Match[str]) -> str:
    """Move the symbol of an `∞ (k)` or `↓n` count after the number."""
    k, n = match.groups()
    return f"{int(k):,}∞" if k else f"{int(n):,}↓"


def counts(errors: list[str], pattern: str) -> tuple[int, int]:
    """Counts for the Rust and comparison peaks."""

    def count(cell: str) -> int:
        return int(m[1]) if (m := re.search(pattern, cell)) else 0

    return count(errors[0]), count(errors[2])


def styled(text: str) -> Markup:
    """Escape and break `text`, set exponents, symbols and units apart, pad zeros."""
    html = str(escape(text)).replace("\n", "<br>")
    html = re.sub(r"(\d)e([-+]?)(\d+)", exponent, html)
    html = re.sub("([∞↓×])", r'<span class="sym">\1</span>', html)
    # Align an exact zero with the leading digit of e-notation values.
    html = re.sub(
        "^0$", '0<span class="pad">.0<span class="exp">e−16</span></span>', html
    )
    return Markup(
        re.sub(rf" ({'|'.join(UNITS)})$", r'&nbsp;<span class="unit">\1</span>', html)
    )


def exponent(match: re.Match[str]) -> str:
    digit, sign, power = match.groups()
    return f'{digit}<span class="exp">e{sign.replace("-", "−")}{power}</span>'


def fixed(value: float) -> str:
    """Format `value` with three significant digits, trailing zeros included."""
    return f"{value:#.3g}".removesuffix(".")


def scientific(value: float) -> str:
    """Format a nonzero `value` in e notation with two significant digits."""
    return f"{value:.1e}" if value else "0"


def duration(ns: float) -> str:
    """Format a time in nanoseconds with three significant digits, below 100 units."""
    value, unit = float(f"{ns:.3g}"), 0
    while value >= 100 and unit + 1 < len(UNITS):
        value, unit = value / 1000, unit + 1
    return f"{fixed(value)} {UNITS[unit]}"


def error_value(cell: str) -> float | None:
    text = re.sub(rf"{MISSES}|<[^>]+>|❗|—", "", cell)
    return math.inf if "∞" in text else float(text) if text else None


def accuracy(src: Source) -> dict[str, list[Row]]:
    result: dict[str, list[Row]] = defaultdict(list)
    for start in src.tables():
        src.take("<table>")
        src.take("<thead>")
        refs, std = src.take(
            '<tr><th rowspan="2">Function</th><th rowspan="2">Domain</th>'
            '<th rowspan="2">N</th><th colspan="2">xsf-rust</th>'
            '<th colspan="2">((?:xsf|SciPy|NumPy)(?: / (?:SciPy|NumPy))*)</th>'
            '(<th colspan="2">std</th>)?<th rowspan="2">same</th></tr>'
        )
        src.take("<tr>" + "<th>peak</th><th>gmean</th>" * (3 if std else 2) + "</tr>")
        src.take("</thead>")
        src.take("<tbody>")
        td = '</td><td align="right" nowrap>'
        samp = rf"<samp>(?:{NUMBER}|∞\s\(\d+\))</samp>"
        measured = rf"{samp}(?:{MISSES})?"
        peak = rf"❗?(?:{measured}|<b>{measured}</b>)"
        err = rf"❗?(?:{samp}|<b>{samp}</b>)"
        # Some f32 rows omit the empty std pair.
        pair = f"{td}(?:{peak})?{td}(?:{err})?" if std else ""
        pattern = (
            rf"<tr><td><code>{NAME}</code>( \(f32\))?(?:<sup>({MARK})</sup>)?"
            rf"</td><td>((?:[^<]|<br>|<\s)+){td}({COUNT})"
            rf"{td}({peak}){td}({err})?{td}({peak}|—){td}({err}|—)?"
        )
        end = td + r"(—|100%|\d{1,2}\.\d+%)</td></tr>"
        rows: list[tuple[int, tuple[str, ...]]] = []
        while not rows or src.line != "</tbody>":
            extra = f"(?:{pair})?" if std and " (f32)" in src.line else pair
            rows.append((src.number, src.take(pattern + extra + end)))
        src.take("</tbody>")
        src.take("</table>")
        notes: dict[str, str] = {}
        symbols: set[str] = set()
        while src.line.startswith("<sup>"):
            mark, note = src.take(rf"<sup>({MARK})</sup> (.+)")
            symbols.update(mark)
            if m := re.match(r"The second column is (SciPy|NumPy)[.,]", note):
                notes[mark] = m[1]
        if set(refs.split(" / ")) - {"xsf"} != set(notes.values()):
            raise ValueError(
                f"{src.path}:{start}: comparison footnotes disagree with header"
            )
        for line, fields in rows:
            name, suffix, precision, marks, domain, n, *errors, same = fields
            ref = next((v for k, v in notes.items() if marks.endswith(k)), "xsf")
            if errors[2] == "—":
                ref = "—"
            if set(marks) - symbols or (ref != "—" and ref not in refs):
                raise ValueError(f"{src.path}:{line}: inconsistent footnotes")
            label = name + suffix + precision
            values = [error_value(errors[i]) for i in (1, 3, 2)]  # gmeans, ref peak
            cells = [n, *errors[:2], ref, *errors[2:], same]
            misses = counts(errors, r"↓(\d+)")
            infinite = counts(errors, r"∞\s\((\d+)\)")
            points = int(n.replace(",", ""))
            row = Row(
                label, unescape(domain), cells, values, misses, infinite, ref, points
            )
            result[name].append(row)
    return result


def performance(src: Source, errors: dict[str, list[Row]]) -> dict[str, list[Row]]:
    peaks: dict[tuple[str, str], float] = {}
    for rows in errors.values():
        for r in rows:
            peak = r.values[2]
            # (as `domain_diff.timing_name`, which this cannot import; the exact label is for
            # outputs timed separately)
            for label in {r.label, re.sub(r"\.\d+(?=[ #]|$)", "", r.label)}:
                key = label, r.domain
                peaks[key] = max(peaks.get(key, 0), math.inf if peak is None else peak)
    result: dict[str, list[Row]] = defaultdict(list)
    for _ in src.tables():
        (column,) = src.take(
            r"\| function \| domain \| inputs \| xsf-rust \(ns\) \|"
            r"(?: (xsf|scipy) \(ns\) \| ratio \| ± \|)?"
        )
        src.take(
            r"\| --- \| --- \| ---: \| ---: \|"
            + (r" ---: \| ---: \| :--- \|" if column else "")
        )
        decimal = rf"{COUNT}(?:\.\d+)?"
        ns = rf"(—|{decimal}|\*\*{decimal}\*\*)"
        pattern = rf"\| `{NAME}(#\w+)?` \| ((?:[^|\\]|\\\|)+) \| ({COUNT}) \| {ns} \|"
        if column:
            pattern += rf" {ns}(‡?) \| (?:— \| —|([⚡❗]?{NUMBER}x) \| ({NUMBER})) \|"
        while True:
            line = src.number
            name, suffix, spec, domain, inputs, rust, *rest = src.take(pattern)
            time, mark, ratio, radius = rest or ["—", "", "", ""]
            ref = "SciPy/NumPy" if column == "scipy" or mark else "xsf"
            value = excluded = None
            domain = unescape(domain.replace(r"\|", "|"))
            if ratio:
                label = name + suffix + (" (f32)" if spec == "#f32" else "")
                # bench.py appends the comparison method to the measured domain.
                key = label, domain.removesuffix("<br>SciPy normal approximation")
                if key not in peaks:
                    raise ValueError(f"{src.path}:{line}: no accuracy row for {key}")
                number = float(ratio.lstrip("⚡❗")[:-1])
                if peaks[key] >= bad(spec == "#f32"):
                    ratio, excluded = "∅" + ratio, number
                else:
                    value = number
            if time == "—":
                ref = "—"
            cells = [inputs, rust, ref, time, ratio or "—", radius or "—"]
            ns = None if rust == "—" else float(rust.strip("*").replace(",", ""))
            label = name + suffix + spec
            result[name].append(
                Row(label, domain, cells, [value, ns, excluded], ref=ref)
            )
            if src.line.startswith("#"):
                break
    return result


def bad(f32: bool) -> float:
    """The smallest bad error of an f32 or f64 row."""
    return BAD_EPS * (F32_EPS if f32 else sys.float_info.epsilon)


def aggregate(rows: list[Row], index: int, floor: float = 0) -> float | None:
    values = [v for r in rows if (v := r.values[index]) is not None]
    if not values:
        return None
    if not any(values):
        return 0
    return min(statistics.geometric_mean([v or floor for v in values]), max(values))


def metrics(errors: list[Row], times: list[Row]) -> dict[str, Cell]:
    """The summary cells of a function by column, over its f64 rows."""
    errors = [r for r in errors if not r.label.endswith(" (f32)")]
    times = [r for r in times if not r.label.endswith("#f32")]
    # Bold compares the sides on the domains both cover.
    shared = [r for r in errors if None not in r.values[:2]]
    paired = [aggregate(shared, side, GMEAN_FLOOR) for side in range(2)]

    def gmean(side: int) -> Cell:
        if (value := aggregate(errors, side, GMEAN_FLOOR)) is None:
            return MISSING
        # Bold the smaller, unless both are equal at the displayed precision.
        ours, theirs = paired[side], paired[1 - side]
        better = (
            ours is not None
            and theirs is not None
            and scientific(ours) != scientific(theirs)
            and ours < theirs
        )
        tip = domains(sum(r.values[side] is not None for r in errors))
        rust, ref = paired
        if rust is not None and ref is not None:
            tip += f", {len(shared)} shared: Rust {scientific(rust)}"
            tip += f", reference {scientific(ref)}"
        mark = "bad" if value >= bad(False) else ""
        return Cell(str(value), scientific(value), better, mark, tip)

    def tally(rows: list[Row], side: int) -> tuple[int, int]:
        return sum(r.infinite[side] for r in rows), sum(r.misses[side] for r in rows)

    counts = [tally(errors, side) for side in range(2)]
    referenced = [r for r in errors if r.ref != "—"]
    covered = [tally(referenced, side) for side in range(2)]
    # Each side's share is of the inputs it was compared on.
    points = [sum(r.points for r in rows) for rows in (errors, referenced)]

    def failures(side: int) -> Cell:
        if not points[side]:
            return MISSING
        k, n = counts[side]
        infinite, misses = k / points[side], n / points[side]
        lines = [
            f"{percent(infinite)}∞" if k else "",
            f"{percent(misses)}↓" if n else "",
        ]
        # Keep ↓ on the second line wherever a side shows ∞.
        text = "\n".join(lines).rstrip() if any(k for k, _ in counts) else lines[1]
        # Sort by the ∞ share, then the ↓ share: sides without ∞ come first, at the ↓ share
        # minus 1 (equal nonzero ∞ shares are rare and ignore ↓).
        key = infinite or misses - 1
        tip = f"{k:,} infinite and {n:,} missed of {points[side]:,} points"
        better = covered[side] < covered[1 - side]
        return Cell(str(key), text, better, tip=tip)

    ns, ratio = aggregate(times, 1), aggregate(times, 0)
    # Bold the faster time, like the bold ns in the performance report.
    faster = ratio is not None and float(fixed(ratio)) < 1
    # Without a reliable ratio, show the mean of the excluded ones, marked as such.
    if excluded := ratio is None:
        ratio = aggregate(times, 2)
    time = MISSING if ns is None else Cell(str(ns), duration(ns), faster)
    rust = {"Rust gmean": gmean(0), "Rust time": time, "Rust failures": failures(0)}
    if all(r.ref == "—" for r in errors + times):
        return rust | dict.fromkeys(
            ["Ref gmean", "Ref failures", "Time ratio"], MISSING
        )
    speed = MISSING
    if ratio is not None:
        mark = "bad" if ratio >= SLOW else "fast" if ratio <= FAST else ""
        text = ("∅\N{NO-BREAK SPACE}" if excluded else "") + fixed(ratio)
        speed = Cell(str(ratio), f"{text}×", mark=mark, tip=ratio_tip(times))
    return rust | {
        "Ref gmean": gmean(1),
        "Ref failures": failures(1),
        "Time ratio": speed,
    }


def percent(share: float) -> str:
    """Format a share in percent with two significant digits, or as below 0.01%."""
    value = 100 * share
    if value < SHARE_FLOOR:
        return f"<{SHARE_FLOOR}%"
    # Whole percents from 10% avoid the e notation of 100%.
    text = f"{value:.0f}" if value >= 10 else f"{value:#.2g}".removesuffix(".")
    return f"{text}%"


def domains(n: int) -> str:
    return f"{n} domain{'s' * (n != 1)}"


def ratio_tip(times: list[Row]) -> str:
    """List the time ratio of each domain, and how many of them the summary averages."""
    repeated = Counter(r.domain for r in times)
    lines: list[str] = []
    for r in times:
        value, skipped = r.values[0], r.values[2]
        if (ratio := skipped if value is None else value) is not None:
            mark = "∅ " if value is None else ""
            domain = r.domain.replace("<br>", ", ")
            # Name the output where outputs share a domain.
            label = f" ({r.label})" if repeated[r.domain] > 1 else ""
            lines.append(f"{mark}{fixed(ratio)}×: {domain}{label}")
    reliable = sum(r.values[0] is not None for r in times)
    head = f"Geometric mean of {reliable or len(lines)} of {domains(len(lines))}"
    if reliable < len(lines):
        head += "; ∅ = unreliable reference"
    return "\n".join([head, *lines])


def versions(src: Source, *names: str) -> tuple[str, str, str]:
    intro, _, method = "\n".join(src.lines).partition("## Method")
    intro = intro.partition("\n## ")[0]
    commit = re.search(r"commit \[`([a-f0-9]+)`\]\((https://[^)]+)\)", intro)
    if not commit:
        raise ValueError(f"{src.path}:1: missing xsf commit in introduction")
    parts: list[str] = []
    for name in names:
        pattern = rf"{name} `?(\d+\.\d+\.\d+[\w-]*)"
        if not (version := re.search(pattern, intro) or re.search(pattern, method)):
            raise ValueError(f"{src.path}:1: missing {name} version")
        parts.append(f"{name} {version[1]}")
    return commit[2], commit[1], " · ".join(parts)


def link_zeros(data: dict[str, list[Row]]) -> None:
    """Share measured rows with wrappers, retaining each family's label."""
    for label, wrapper in ZERO_FAMILIES.items():
        for row in data.get(label.partition(".")[0], ()):
            if row.label == label:
                data.setdefault(wrapper, []).append(row)


def cpp_names(path: Path) -> dict[str, str]:
    """Map each function of the xsf harness to the xsf function its entry calls."""
    text = path.read_text()
    result: dict[str, str] = {}
    for name, rest in re.findall(r'(?m)^\s*[A-Z]+\d?\("(\w+)[^"]*"(.*)', text):
        # Helpers that wrap an xsf function of the same name have no call in the entry.
        call = re.search(r"xsf::[\w:]+", rest) or re.search(rf"xsf::{name}\b", text)
        if call:
            result.setdefault(name, call[0])
    return result


def references(
    links: list[tuple[str, str]], rows: list[Row], cpp: dict[str, str]
) -> list[tuple[str, str]]:
    """The SciPy links, else the (unlinked) names of what `rows` were compared with."""
    if links:
        return links
    names = {
        cpp.get(re.sub(r"\W.*", "", r.label), r.ref) if r.ref == "xsf" else r.ref
        for r in rows
        if r.ref != "—"
    }
    return [("", name) for name in sorted(names)]


def build(output: Path) -> None:
    public = rustdoc(INDEX)
    scipy = functions(TABLE)
    if not public or public.keys() != scipy.keys():
        raise ValueError(f"{TABLE}:1: rustdoc mismatch: {public.keys() ^ scipy.keys()}")
    acc, perf = Source(ACCURACY), Source(PERFORMANCE)
    errors = accuracy(acc)
    times = performance(perf, errors)
    alias = aliases(Path("src"))
    for src, data in ((acc, errors), (perf, times)):
        link_zeros(data)
        for key in data.keys() - public.keys():
            if alias.get(key) in public:
                data[alias[key]] += data.pop(key)
        matched = data.keys() & public.keys()
        missing = sorted(data.keys() - public.keys())
        print(f"{src.path}: {len(matched)} functions, unmatched {missing}")
    doc = os.path.relpath(INDEX.parent, output.parent)
    cpp = cpp_names(HARNESS)
    repo = tomllib.loads(Path("Cargo.toml").read_text())["package"]["repository"]
    power = str(BAD_EPS.bit_length() - 1).translate(
        str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
    )
    page = TEMPLATE.render(
        docs=doc,
        katex=Path("katex.html").read_text(),
        repo=repo,
        versions={
            "Accuracy": versions(acc, "xsf-rust", "SciPy", "NumPy", "mpmath"),
            "Timing": versions(perf, "SciPy", "NumPy"),
        },
        bad=f"2{power}ε",
        fast=FAST,
        slow=SLOW,
        public=sorted(public.items()),
        references={
            name: references(scipy[name], errors[name], cpp) for name in public
        },
        errors=errors,
        times=times,
        metrics=metrics,
        styled=styled,
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(page)
    print(f"{output}: {len(public)} functions, {output.stat().st_size:,} bytes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?", type=Path, default=OUTPUT)
    try:
        build(parser.parse_args().output)
    except ValueError as error:
        raise SystemExit(str(error)) from error
