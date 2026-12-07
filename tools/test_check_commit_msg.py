"""Tests of `check_commit_msg.py`, from the repository root:

python3 -m unittest discover -s tools -p 'test_check*.py'
"""

import unittest

import check_commit_msg as c

TRAILER = "AI co-author trailer"
OK, LONG = "x" * c.MAX_SUBJECT, "x" * (c.MAX_SUBJECT + 1)
SUBJECT = f"subject of {len(LONG)} characters (at most {c.MAX_SUBJECT})"
CLOSING = "closing keyword for an issue by repository (write #N for this one)"


class CommitMsg(unittest.TestCase):
    def test_messages(self) -> None:
        cases: list[tuple[str, bool, list[str]]] = [
            ("S\n\nCo-authored-by:\tCodex <c@x>\n", False, [TRAILER]),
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


if __name__ == "__main__":
    unittest.main()
