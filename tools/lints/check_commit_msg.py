"""Check a commit message (lefthook runs it as the `commit-msg` hook).

Usage:

    uv run --project tools tools/lints/check_commit_msg.py PATH

With `PATH` `-`, it reads the title and body of a PR from stdin instead (CI checks them, as squash
merges turn them into commit messages) and keeps `#` lines, which are Markdown headings there.

Reports, without the `#` comment lines of a commit message:

- an AI co-author trailer or "Generated with" footer
- a closing keyword with an `owner/repo#N` or issue URL reference, which merging would close in
  that repository (write `#N` for an issue here)
- a subject over `MAX_SUBJECT` characters, without a trailing ` (#N)`, except for merges and
  `fixup!`, `squash!` and `amend!` commits

The exit status is 1 if there are findings.
"""

import re
import subprocess
import sys
from collections.abc import Iterator
from pathlib import Path

MAX_SUBJECT = 60
# names in the co-author trailers of AI agents
AI = re.compile(r"claude|anthropic|codex|openai|copilot", re.IGNORECASE)
# a whole line such as "Generated with Codex" or "🤖 Generated with [Claude Code](URL)"
FOOTER = re.compile(
    rf"\W*Generated with \[?(?:{AI.pattern})(?: Code)?\]?(?:\(\S*\))?", re.IGNORECASE
)
# GitHub's closing keywords (close, closes, closed, fix, ..., resolved), then a reference to an
# issue of any repository
CLOSING = re.compile(
    r"\b(?:close[sd]?|fix(?:e[sd])?|resolve[sd]?):?\s+"
    r"(?:https://github\.com/)?[\w.-]+/[\w.-]+(?:#|/issues/)\d+",
    re.IGNORECASE,
)
PR_NUMBER = re.compile(r" \(#\d+\)$")


def git(*args: str, stdin: str = "", check: bool = True) -> str:
    return subprocess.run(
        ["git", *args], input=stdin, capture_output=True, text=True, check=check
    ).stdout


def findings(message: str, merging: bool, pr: bool = False) -> Iterator[str]:
    if not pr:
        message = git("stripspace", "--strip-comments", stdin=message)
    for trailer in git("interpret-trailers", "--parse", stdin=message).splitlines():
        key, _, value = trailer.partition(":")
        if key.lower() == "co-authored-by" and AI.search(value):
            yield f"AI co-author trailer: {trailer}"
    for line in message.splitlines():
        if FOOTER.fullmatch(line.strip()):
            yield f"AI footer: {line.strip()}"
    for match in CLOSING.finditer(message):
        yield f"closing keyword for an issue by repository (write #N for this one): {match[0]}"
    subject = PR_NUMBER.sub("", message.partition("\n")[0])
    if (
        not merging
        and len(subject) > MAX_SUBJECT
        and not subject.startswith(("fixup!", "squash!", "amend!"))
    ):
        yield f"subject of {len(subject)} characters (at most {MAX_SUBJECT})"


def main(path: str) -> int:
    merging = bool(git("rev-parse", "-q", "--verify", "MERGE_HEAD", check=False))
    pr = path == "-"
    message = sys.stdin.read() if pr else Path(path).read_text()
    found = list(findings(message, merging, pr))
    for message in found:
        print(message)
    return int(bool(found))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
