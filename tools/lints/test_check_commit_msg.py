"""Tests of `check_commit_msg.py`, from the repository root:

uv run --project tools python -m unittest discover -s tools/lints -p 'test_check*.py'
"""

import unittest
from typing import Final

import check_commit_msg as c

TRAILER = "AI co-author trailer"
FOOTER = "AI footer"
OK: Final = "x" * c.MAX_SUBJECT
LONG: Final = "x" * (c.MAX_SUBJECT + 1)
SUBJECT = f"subject of {len(LONG)} characters (at most {c.MAX_SUBJECT})"
CLOSING = "closing keyword for an issue by repository (write #N for this one)"


class CommitMsg(unittest.TestCase):
    def test_messages(self) -> None:
        cases: list[tuple[str, bool, list[str]]] = [
            ("S\n\nCo-authored-by:\tCodex <c@x>\n", False, [TRAILER]),
            # PR bodies: CRLF line ends, empty
            (OK + "\r\n\r\nCo-authored-by: Claude <c@x>\r\n", False, [TRAILER]),
            (OK + "\n\n\n", False, []),
            ("S\n\n\U0001f916 Generated with [Claude Code](u)\n", False, [FOOTER]),
            ("S\n\nGenerated with numpy\n", False, []),
            ("S\n\nData generated with OpenAI-compatible tools\n", False, []),
            ("S\n\nGenerated with Copilot disabled\n", False, []),
            ("S\n\nFixes: scipy/scipy#1\n", False, [CLOSING]),
            ("S\n\ncloses https://github.com/scipy/xsf/issues/2\n", False, [CLOSING]),
            ("S\n\nResolved jorenham/xsf-rust#3\n", False, [CLOSING]),
            ("S\n\nFixes #3, closes #4, see scipy/scipy#5\n", False, []),
            (OK + " (#5)\n# fixes scipy/scipy#6\n", False, []),
            (LONG + "\n", False, [SUBJECT]),
            ("fixup! " + LONG + "\n", False, []),
            # a merge
            (LONG + "\n", True, []),
        ]
        for message, merging, expected in cases:
            with self.subTest(message):
                found = [f.split(": ")[0] for f in c.findings(message, merging)]
                self.assertEqual(found, expected)
        # PR text keeps Markdown headings, a commit message strips them as comments
        heading = "S\n\n## Fixes: scipy/scipy#1\n"
        for pr in (False, True):
            with self.subTest(heading, pr=pr):
                found = [f.split(": ")[0] for f in c.findings(heading, False, pr)]
                self.assertEqual(found, [CLOSING] * pr)


if __name__ == "__main__":
    unittest.main()
