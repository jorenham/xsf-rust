import unittest

from check_functions import differences


class TestDifferences(unittest.TestCase):
    def test_differences(self) -> None:
        index = '<a href="fn.a.html"><a href="fn.b.html"><a href="macro.m.html">'
        table = """\
| SciPy | `crate` |
| ----- | ------- |
| [`b`](url) | `a`, `c` |
| | `m!` |
"""
        self.assertEqual(differences(index, table), ["missing b", "unknown c"])
        self.assertEqual(differences(index, table.replace("`c`", "`b`")), [])
        self.assertEqual(differences("", table), ["no public functions in the index"])
