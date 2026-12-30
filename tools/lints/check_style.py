"""Flag house-style slips in the added lines of a Rust diff.

Usage (from the repository root; lefthook runs it before each commit):

    uv run --project tools tools/lints/check_style.py [BASE | --all]

Checks the staged diff (skipped during a merge), with `BASE` the diff of `HEAD` against its merge
base with `BASE`, or with `--all` every line. Of comments, it checks only full-line `//` comments.
Reports with file and line:

- a `//` comment line over `MAX_COLUMNS` columns (stable rustfmt does not wrap comments), except
  table rows and URLs
- a `//` comment line that wraps early: the first word of the next line of the same paragraph
  fits within `MAX_COLUMNS`, where a code span, math, formula or DLMF number counts as one word
- a `//` comment with a character other than ASCII, Greek letters, the math symbols in `MATH`,
  super- and subscripts, and accented Latin letters (in names), e.g. typographic quotes and
  dashes, or a Cyrillic `Г` (skip this job with `LEFTHOOK_EXCLUDE=style` for upstream copies)
- a `//` comment that spells out `eps` or `pi` and also writes `ε` or `π`, outside code spans
- a doc comment with a single backslash before `,`, `;` or `!` (a TeX space), outside code spans:
  Markdown drops it, so the backslash must be doubled
- a function whose body starts with guards `if c { return x; }` (or `if let`), followed by at most
  `MAX_REST` lines without a `return`, if a guard `return` is added: an if/else expression nests
  no long computation there
- in `tests/`, a changed `assert!` of `x.is_nan()` alone (`xsref::assert_nan`)

The exit status is 1 if there are findings.
"""

import re
import sys
from collections.abc import Iterator
from pathlib import Path

from git_helpers import DIFF, RAW, git_text, hunks, raw_changes

MAX_COLUMNS = 100
MAX_REST = 20
MATH = frozenset("≤≥±∓−√∞≈≠×·∑∏∫∂∇∈∉⊂⊆∪∩∘→↦⌊⌋⌈⌉′″²³¹")
SPELLED = [("ε", re.compile(r"\beps\b")), ("π", re.compile(r"\bpi\b"))]
CODE_SPAN = re.compile(r"`[^`]*`")
DOC = re.compile(r"\s*//[/!]")
# a single backslash before a punctuation mark that Markdown unescapes
TEX_SPACE = re.compile(r"(?<!\\)\\[,;!]")
TABLE_ROW = re.compile(r"\s*//[/!]? \|")
# a full-line comment: indentation and marker, and its text
COMMENT = re.compile(r"(\s*//[/!]?)(?: (.*))?$")
# text that starts a new block rather than continuing a paragraph: a quote, heading, list item,
# table row, link or footnote definition, heading underline, display math or code fence
BLOCK_START = re.compile(
    r">+(?:\s|$)|#{1,6}\s|[-*+]\s|\||\d+[.)]\s|\[[^\]]*\]:|(?:-+|=+)\s*$|\$\$|```"
)
# text that should stay on one line: `a + b`, $x y$, f(x, 2) = 1, or (DLMF 5.2.1)
WORD = r"(?:`[^`]*`|\$[^$]*\$|\w\((?:[^()]|\([^()]*\))*\)|\S)+"
UNIT = re.compile(rf"\(?DLMF \S+|{WORD}(?: [-+*/=<>~≤≥≈]+ {WORD})*")
FN = re.compile(r"^(\s*)(?:pub(?:\([^)]*\))? )?(?:const )?(?:unsafe )?fn (\w+)")
RETURN = re.compile(r"\breturn\b")
ASSERT = re.compile(r"\bassert!\(")
# a negation, conjunction, disjunction or comparison, besides the `is_nan()`
NOT_ONLY_NAN = re.compile(r"!|&&|\|\||==|\s[<>]")
# string and char literals (single-line), and a `//` comment
LITERAL_OR_COMMENT = re.compile(
    r'b?r(#*)".*?"\1|b?"(?:\\.|[^"\\])*"|b?\'(?:\\[^\']+|[^\'\\])\'|(//.*)'
)


def code(line: str) -> str:
    """The line without its `//` comment, and with empty string and char literals."""
    return LITERAL_OR_COMMENT.sub(lambda m: "" if m[2] else '""', line).rstrip()


def is_allowed(char: str) -> bool:
    return (
        char.isascii()
        or "Α" <= char <= "ω"
        or char in MATH
        or "⁰" <= char <= "₟"
        or "\u1e00" <= char <= "\u1fff"  # Latin Extended Additional, Greek Extended
        or ("À" <= char <= "ɏ" and char.isalpha())
    )


def comment_findings(text: str) -> Iterator[str]:
    if not text.lstrip().startswith("//"):
        return
    if len(text) > MAX_COLUMNS and not (TABLE_ROW.match(text) or "://" in text):
        yield f"{len(text)} columns (at most {MAX_COLUMNS})"
    if bad := sorted({char for char in text if not is_allowed(char)}):
        chars = " ".join(f"{char!r} (U+{ord(char):04X})" for char in bad)
        yield f"not ASCII, Greek or math: {chars}"
    prose = CODE_SPAN.sub("", text)
    for symbol, word in SPELLED:
        if symbol in prose and word.search(prose):
            yield f"both {symbol} and {word.pattern[2:-2]!r}"
    if DOC.match(text) and (tex := TEX_SPACE.search(prose)):
        yield f"Markdown drops the backslash of `{tex[0]}`: double it"


def is_fence(text: str) -> bool:
    """Whether comment text opens or closes a code block or display math."""
    text = text.strip()
    return text.startswith("```") or text.count("$$") % 2 == 1


def wrap_finding(lines: list[str], i: int) -> str | None:
    """A finding if the first word on line `i + 1` fits on line `i` of the same paragraph."""
    if i + 1 >= len(lines):
        return None
    this, after = COMMENT.match(lines[i]), COMMENT.match(lines[i + 1])
    if not (this and after and this[1] == after[1] and this[2] and after[2]):
        return None
    # a list item, table row, quote, heading, link definition or indented layout
    if any(
        text[0].isspace() or BLOCK_START.match(text) for text in (this[2], after[2])
    ):
        return None
    # display math or a hard line break
    if this[2].endswith("  ") or this[2].rstrip().endswith(("$$", "\\")):
        return None
    # inside a code block or display math of this comment
    fences, k = 0, i
    while k >= 0 and (line := COMMENT.match(lines[k])) and line[1] == this[1]:
        fences += is_fence(line[2] or "")
        k -= 1
    if fences % 2:
        return None
    unit = UNIT.match(after[2])
    if not unit or len(lines[i].rstrip()) + 1 + len(unit[0]) > MAX_COLUMNS:
        return None
    return f"wraps early: {unit[0]!r} from the next line fits"


def arguments(masked: list[str], i: int, start: int) -> tuple[list[str], int]:
    """The top-level arguments of the macro call whose `(` is at column `start` of `masked[i]`,
    and the index of its last line."""
    args, depth = [""], 0
    for k in range(i, len(masked)):
        for char in masked[k][start:]:
            depth += (char in "([{") - (char in ")]}")
            if depth == 0:
                return args, k
            if depth == 1 and char == ",":
                args.append("")
            elif depth > 1 or char not in "(,":
                args[-1] += char
        args[-1] += " "
        start = 0
    return args, len(masked) - 1


def assert_finding(masked: list[str], i: int, added: set[int]) -> str | None:
    if not (match := ASSERT.search(masked[i])):
        return None
    args, last = arguments(masked, i, match.end() - 1)
    if added.isdisjoint(range(i, last + 1)):
        return None
    if args[0].strip().endswith(".is_nan()") and not NOT_ONLY_NAN.search(args[0]):
        return "use `xsref::assert_nan`"
    return None


def guard(masked: list[str], i: int, indent: str) -> tuple[int, int] | None:
    """`(return line, closing line)` if `masked[i]` opens a guard `if c { return x; }`."""
    text = masked[i]
    if not (text.startswith(f"{indent}if ") and text.endswith("{")):
        return None
    inner = f"{indent}    "
    first = next((j for j in range(i + 1, len(masked)) if masked[j].strip()), None)
    if first is None or not masked[first].startswith(f"{inner}return"):
        return None
    for k in range(first + 1, len(masked)):
        text = masked[k]
        if text == f"{indent}}}":
            return first, k
        if text.strip() and not text.startswith(
            (f"{inner} ", *(inner + c for c in ")]}."))
        ):
            return None  # another statement in the guard, `} else`, or a dedent
    return None


def body_end(masked: list[str], start: int) -> int | None:
    """The index of the closing brace of the item whose `{` opens at or after `start`."""
    depth, opened = 0, False
    for i in range(start, len(masked)):
        text = masked[i]
        if not opened and text.endswith(";"):
            return None  # a declaration without a body
        depth += text.count("{") - text.count("}")
        opened = opened or "{" in text
        if opened and depth == 0:
            return i
    return None


def guarded_functions(
    lines: list[str], masked: list[str]
) -> Iterator[tuple[int, str, list[int]]]:
    """`(fn line, name, guard return lines)` for the functions that open with a guard chain."""
    for start, line in enumerate(lines):
        if not (match := FN.match(line)) or (end := body_end(masked, start)) is None:
            continue
        i = next((i for i in range(start, end) if masked[i].endswith("{")), end)
        i, indent, returns = i + 1, f"{match[1]}    ", list[int]()
        while i < end:
            if not masked[i].strip():
                i += 1
            elif found := guard(masked, i, indent):
                returns.append(found[0])
                i = found[1] + 1
            else:
                break
        rest = [text for text in masked[i:end] if text.strip()]
        if returns and 0 < len(rest) <= MAX_REST and not any(map(RETURN.search, rest)):
            yield start, match[2], returns


def findings(path: str, lines: list[str], added: set[int]) -> Iterator[tuple[int, str]]:
    """`(line index, message)` for the findings of the `added` line indices of a file."""
    for i in sorted(added):
        for message in comment_findings(lines[i]):
            yield i, message
    for i in sorted(added | {i - 1 for i in added if i > 0}):
        if message := wrap_finding(lines, i):
            yield i, message
    # the lines as `code`
    masked = list(map(code, lines))
    if path.startswith("tests/"):
        for i in range(len(lines)):
            if message := assert_finding(masked, i, added):
                yield i, message
    for start, name, returns in guarded_functions(lines, masked):
        if added.intersection(returns):
            yield (
                start,
                f"`{name}`: use an if/else expression instead of its guard `return`s",
            )


def changed_files(args: list[str]) -> Iterator[tuple[str, list[str], set[int]]]:
    """`(path, lines, added line indices)` of the `.rs` files to check."""
    if args == ["--all"]:
        for path in git_text("ls-files", "-z", "*.rs").split("\0")[:-1]:
            lines = Path(path).read_text(newline="").split("\n")
            yield path, lines, set(range(len(lines)))
        return
    if not args and git_text("rev-parse", "-q", "--verify", "MERGE_HEAD", check=False):
        return  # we rebase instead of merging
    revision = f"{args[0]}...HEAD" if args else "--cached"
    raw = git_text(*RAW, "-M", "--diff-filter=AMR", revision)
    for old, new, status, path in raw_changes(raw):
        if not path.endswith(".rs"):
            continue
        text = git_text("cat-file", "blob", new)
        if "\0" in text:
            continue  # binary
        lines = text.split("\n")
        if status == "A":
            added = set(range(len(lines)))
        else:
            diff = hunks(git_text(*DIFF, old, new))
            added = {line.no - 1 for hunk in diff for line in hunk.added}
        if added:
            yield path, lines, added


def main(args: list[str]) -> int:
    found = False
    for path, lines, added in changed_files(args):
        for i, message in findings(path, lines, added):
            print(f"{path}:{i + 1}: {message}")
            found = True
    return int(found)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
