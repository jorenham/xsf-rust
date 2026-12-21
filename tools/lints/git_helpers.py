"""The Git helpers of the tools: commands, the hunks of a diff, and temporary worktrees"""

import re
import subprocess
import tempfile
from collections.abc import Generator, Iterator
from contextlib import contextmanager
from dataclasses import dataclass, field

# a diff that `hunks` parses, whatever the diff config
DIFF = (
    "diff",
    "-U0",
    "--no-color",
    "--no-ext-diff",
    "--src-prefix=a/",
    "--dst-prefix=b/",
)

# the changes that `raw_changes` parses, with full blob IDs
RAW = ("diff", "--raw", "-z", "--no-abbrev")


def run_git(*args: str, check: bool = True) -> bytes:
    """The output of a Git command in the working directory"""
    return subprocess.run(["git", *args], capture_output=True, check=check).stdout


def git_text(*args: str, check: bool = True) -> str:
    """The decoded output of a Git command in the working directory, with unquoted paths"""
    # decoded without universal newlines: git numbers lines by `\n` alone
    return run_git("-c", "core.quotePath=false", *args, check=check).decode(
        errors="replace"
    )


def git(*args: str) -> bytes:
    """The output of a Git command from the repository root, with unquoted paths"""
    top = run_git("rev-parse", "--show-toplevel").decode().strip()
    return run_git("-C", top, "-c", "core.quotePath=false", *args)


@contextmanager
def worktree(rev: str) -> Generator[str]:
    """A temporary detached worktree of `rev`"""
    with tempfile.TemporaryDirectory() as work:
        git("worktree", "add", "--quiet", "--detach", work, rev)
        try:
            yield work
        finally:
            git("worktree", "remove", "--force", work)


def raw_changes(raw: str) -> Iterator[tuple[str, str, str, str]]:
    """`(old blob, new blob, status, path)` of the changes of a `git diff` with `RAW`"""
    # `:mode mode old new status`, then the path, or the old and the new path of a rename
    fields = iter(raw.split("\0")[:-1])
    for info in fields:
        *_, old, new, status = info.split()
        path = next(fields)
        if status[0] == "R":
            path = next(fields)
        yield old, new, status, path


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
