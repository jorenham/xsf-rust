"""Tests of `check_commit_msg.py`, from the repository root:

python3 -m unittest discover -s tools -p 'test_check*.py'
"""

import unittest

import check_commit_msg as c

TRAILER = "AI co-author trailer"
CLOSING = "closing keyword for an issue in another repository"


class CommitMsg(unittest.TestCase):
    def test_messages(self) -> None:
        cases: list[tuple[str, bool, list[str]]] = [
            ("S\n\nCo-authored-by:\tCodex <c@x>\n", False, [TRAILER]),
            ("S\n\nFixes: scipy/scipy#1\n", False, [CLOSING]),
            ("S\n\ncloses https://github.com/scipy/xsf/issues/2\n", False, [CLOSING]),
            ("S\n\nFixes jorenham/xsf-rust#3, closes #4\n", False, []),
            ("x" * 55 + " (#5)\n# fixes scipy/scipy#6\n", False, []),
            ("x" * 61 + "\n", False, ["subject of 61 characters (at most 60)"]),
            ("fixup! " + "x" * 60 + "\n", False, []),
            # a merge
            ("x" * 61 + "\n", True, []),
        ]
        for message, merging, expected in cases:
            with self.subTest(message):
                found = [f.split(":")[0] for f in c.findings(message, merging)]
                self.assertEqual(found, expected)


if __name__ == "__main__":
    unittest.main()
