import math
import sys
import unittest
from fractions import Fraction
from typing import Final

import bias
import specs

import accuracy

EPS: Final = sys.float_info.epsilon


class TestBias(unittest.TestCase):
    def test_signed_error(self) -> None:
        self.assertEqual(bias.signed_error(2.0, ["1", None]), 1.0)
        self.assertEqual(bias.signed_error(0.5, ["1", None]), -0.5)
        # a scaled row: |f - ref| / scale where that is smaller
        self.assertEqual(bias.signed_error(0.5, ["1", "4"]), -0.125)
        self.assertEqual(bias.signed_error(1j, [["0", "2"], None]), -0.5)
        undefined: list[tuple[complex, accuracy.Ref]] = [
            (math.inf, ["1", None]),
            (1.0, ["0", None]),
            (1.0, ["inf", None]),
        ]
        for y, ref in undefined:
            self.assertIsNone(bias.signed_error(y, ref))

    def test_sign_test(self) -> None:
        self.assertEqual(bias.sign_test(0, 0), 1)
        self.assertEqual(bias.sign_test(5, 10), 1)
        self.assertEqual(bias.sign_test(0, 10), Fraction(2, 2**10))
        self.assertEqual(bias.sign_test(9, 10), bias.sign_test(1, 10))
        self.assertEqual(bias.sign_test(1, 10), Fraction(22, 2**10))
        self.assertEqual(bias.sign_test(0, 10_000), Fraction(2, 2**10_000))

    def test_parts(self) -> None:
        # 2 positive and 1 negative core errors; 0, 1/2 ulp and a bad error are not core
        ys: list[complex] = [
            1 + 2 * EPS,
            1 + 4 * EPS,
            1 - 2 * EPS,
            1.0,
            1 - EPS / 2,
            1.5,
        ]
        job = accuracy.Job(specs.BY_NAME["erf"], 0, [(0.0,)] * len(ys))
        [part] = bias.parts(job, ys, [["1", None]] * len(ys))
        self.assertEqual((part.row, part.n), ("erf", 3))
        self.assertAlmostEqual(part.balance, 1 / 3)
        self.assertAlmostEqual(part.mean, 4 * EPS / 3)
        # purely real errors of a complex row have no core imaginary part
        job = accuracy.Job(specs.BY_NAME["erf#c"], 0, job.args)
        re, im = bias.parts(job, ys, [[["1", "0"], None]] * len(ys))
        self.assertEqual((re.row, re.n, im.row, im.n), ("erf#c Re", 3, "erf#c Im", 0))

    def test_flagged(self) -> None:
        n, k = bias.N_MIN, math.ceil(bias.N_MIN * (1 + bias.BALANCE_MIN) / 2)
        lean = bias.summarize("a", "x", [1.0] * k + [-1.0] * (n - k))
        self.assertGreaterEqual(lean.balance, bias.BALANCE_MIN)
        self.assertLess(lean.p, bias.P_MAX)
        weak = bias.summarize("b", "x", [1.0] * (k - 1) + [-1.0] * (n - k + 1))
        few = bias.summarize("c", "x", [1.0] * (n - 1))
        strong = bias.summarize("d", "x", [-1.0] * n)
        # both p-values underflow f64
        huge = bias.summarize("e", "x", [-1.0] * 10_000)
        large = bias.summarize("f", "x", [-1.0] * 2000)
        self.assertEqual(
            bias.flagged([lean, weak, few, strong, large, huge]),
            [huge, large, strong, lean],
        )
        self.assertIn(f"| d | x | {n} | -1.00 | -1.0e+00 |", bias.table([strong]))


if __name__ == "__main__":
    unittest.main()
