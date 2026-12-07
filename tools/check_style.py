"""Flag house-style slips in the added lines of a Rust diff.

Usage (from the repository root; lefthook runs it before each commit):

    python3 tools/check_style.py [BASE | --all]

Checks the staged diff (skipped during a merge), with `BASE` the diff of `HEAD` against its merge
base with `BASE`, or with `--all` every line. Of comments, it checks only full-line `//` comments.
Reports with file and line:

- a `//` comment line over `MAX_COLUMNS` columns (stable rustfmt does not wrap comments), except
  table rows and URLs
- a `//` comment with a character other than ASCII, Greek letters, the math symbols in `MATH`,
  super- and subscripts, and accented Latin letters (in names), e.g. typographic quotes and
  dashes, or a Cyrillic `Г` (skip this job with `LEFTHOOK_EXCLUDE=style` for upstream copies)
- a `//` comment that spells out `eps` or `pi` and also writes `ε` or `π`, outside code spans
- a function whose body starts with guards `if c { return x; }` (or `if let`), followed by at most
  `MAX_REST` lines without a `return`, if a guard `return` is added: an if/else expression nests
  no long computation there
- in `tests/`, a changed check that the `xsref` helpers express with its input in the failure
  message: `np_assert_allclose!` without `atol` (`assert_close`, `assert_cases`), and an `assert!`
  of `x.is_nan()` alone (`assert_nan`)

The exit status is 1 if there are findings.
"""

import re
import subprocess
import sys
from collections.abc import Iterator
from pathlib import Path

MAX_COLUMNS = 100
MAX_REST = 20
MATH = frozenset("≤≥±∓−√∞≈≠×·∑∏∫∂∇∈∉⊂⊆∪∩∘→↦⌊⌋⌈⌉′″²³¹")
SPELLED = [("ε", re.compile(r"\beps\b")), ("π", re.compile(r"\bpi\b"))]
CODE_SPAN = re.compile(r"`[^`]*`")
TABLE_ROW = re.compile(r"\s*//[/!]? \|")
FN = re.compile(r"^(\s*)(?:pub(?:\([^)]*\))? )?(?:const )?(?:unsafe )?fn (\w+)")
RETURN = re.compile(r"\breturn\b")
ASSERT = re.compile(r"\b(?:np_assert_allclose|assert)!\(")
# a negation, conjunction, disjunction or comparison, besides the `is_nan()`
NOT_ONLY_NAN = re.compile(r"!|&&|\|\||==|\s[<>]")
# string and char literals (single-line), and a `//` comment
LITERAL_OR_COMMENT = re.compile(
    r'b?r(#*)".*?"\1|b?"(?:\\.|[^"\\])*"|b?\'(?:\\[^\']+|[^\'\\])\'|(//.*)'
)
HUNK = re.compile(r"@@ -\S+ \+(\d+)")
# a diff of `+` lines alone, whatever the diff config
DIFF = ("diff", "-U0", "--inter-hunk-context=0", "--no-color", "--no-ext-diff")


def git(*args: str, check: bool = True) -> str:
    # decoded without universal newlines: git numbers lines by `\n` alone
    return subprocess.run(
        ["git", *args], capture_output=True, check=check
    ).stdout.decode(errors="replace")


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


def arguments(lines: list[str], i: int, start: int) -> tuple[list[str], int]:
    """The top-level arguments of the macro call whose `(` is at column `start` of `lines[i]`,
    and the index of its last line."""
    args, depth = [""], 0
    for k in range(i, len(lines)):
        for char in code(lines[k])[start:]:
            depth += (char in "([{") - (char in ")]}")
            if depth == 0:
                return args, k
            if depth == 1 and char == ",":
                args.append("")
            elif depth > 1 or char not in "(,":
                args[-1] += char
        args[-1] += " "
        start = 0
    return args, len(lines) - 1


def assert_finding(lines: list[str], i: int, added: set[int]) -> str | None:
    if not (match := ASSERT.search(code(lines[i]))):
        return None
    args, last = arguments(lines, i, match.end() - 1)
    if added.isdisjoint(range(i, last + 1)):
        return None
    if match[0].startswith("np_"):
        if not any(arg.split("=")[0].strip() == "atol" for arg in args):
            return "use `xsref::assert_close` or `assert_cases` (or an `atol` mirror)"
    elif args[0].strip().endswith(".is_nan()") and not NOT_ONLY_NAN.search(args[0]):
        return "use `xsref::assert_nan`"
    return None


def guard(lines: list[str], i: int, indent: str) -> tuple[int, int] | None:
    """`(return line, closing line)` if `lines[i]` opens a guard `if c { return x; }`."""
    text = code(lines[i])
    if not (text.startswith(f"{indent}if ") and text.endswith("{")):
        return None
    inner = f"{indent}    "
    first = next((j for j in range(i + 1, len(lines)) if code(lines[j]).strip()), None)
    if first is None or not code(lines[first]).startswith(f"{inner}return"):
        return None
    for k in range(first + 1, len(lines)):
        text = code(lines[k])
        if text == f"{indent}}}":
            return first, k
        if text.strip() and not text.startswith(
            (f"{inner} ", *(inner + c for c in ")]}."))
        ):
            return None  # another statement in the guard, `} else`, or a dedent
    return None


def body_end(lines: list[str], start: int) -> int | None:
    """The index of the closing brace of the item whose `{` opens at or after `start`."""
    depth, opened = 0, False
    for i in range(start, len(lines)):
        text = code(lines[i])
        if not opened and text.endswith(";"):
            return None  # a declaration without a body
        depth += text.count("{") - text.count("}")
        opened = opened or "{" in text
        if opened and depth == 0:
            return i
    return None


def guarded_functions(lines: list[str]) -> Iterator[tuple[int, str, list[int]]]:
    """`(fn line, name, guard return lines)` for the functions that open with a guard chain."""
    for start, line in enumerate(lines):
        if not (match := FN.match(line)) or (end := body_end(lines, start)) is None:
            continue
        i = next((i for i in range(start, end) if code(lines[i]).endswith("{")), end)
        i, indent, returns = i + 1, f"{match[1]}    ", list[int]()
        while i < end:
            if not code(lines[i]).strip():
                i += 1
            elif found := guard(lines, i, indent):
                returns.append(found[0])
                i = found[1] + 1
            else:
                break
        rest = [text for k in range(i, end) if (text := code(lines[k])).strip()]
        if returns and 0 < len(rest) <= MAX_REST and not any(map(RETURN.search, rest)):
            yield start, match[2], returns


def findings(path: str, lines: list[str], added: set[int]) -> Iterator[tuple[int, str]]:
    """`(line index, message)` for the findings of the `added` line indices of a file."""
    for i in sorted(added):
        for message in comment_findings(lines[i]):
            yield i, message
    if path.startswith("tests/"):
        for i in range(len(lines)):
            if message := assert_finding(lines, i, added):
                yield i, message
    for start, name, returns in guarded_functions(lines):
        if added.intersection(returns):
            yield (
                start,
                f"`{name}`: use an if/else expression instead of its guard `return`s",
            )


def added_lines(patch: str) -> set[int]:
    """The indices of the `+` lines of a `git diff` patch, in the new file."""
    added, line = set[int](), None
    for text in patch.split("\n"):
        if match := HUNK.match(text):
            line = int(match[1]) - 1
        elif line is not None and text[:1] in ("+", " "):
            if text[0] == "+":
                added.add(line)
            line += 1
    return added


def changed_files(args: list[str]) -> Iterator[tuple[str, list[str], set[int]]]:
    """`(path, lines, added line indices)` of the `.rs` files to check."""
    if args == ["--all"]:
        for path in git("ls-files", "-z", "*.rs").split("\0")[:-1]:
            lines = Path(path).read_text(newline="").split("\n")
            yield path, lines, set(range(len(lines)))
        return
    if not args and git("rev-parse", "-q", "--verify", "MERGE_HEAD", check=False):
        return  # we rebase instead of merging
    revision = f"{args[0]}...HEAD" if args else "--cached"
    # `:mode mode old new status`, then the path, or the old and the new path of a rename
    raw = git("diff", "--raw", "-z", "--no-abbrev", "-M", "--diff-filter=AMR", revision)
    fields = iter(raw.split("\0")[:-1])
    for info in fields:
        *_, old, new, status = info.split()
        path = next(fields)
        if status[0] == "R":
            path = next(fields)
        if not path.endswith(".rs"):
            continue
        text = git("cat-file", "blob", new)
        if "\0" in text:
            continue  # binary
        lines = text.split("\n")
        if status == "A":
            added = set(range(len(lines)))
        else:
            added = added_lines(git(*DIFF, old, new))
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
