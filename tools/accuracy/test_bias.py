import math
import unittest
from typing import Final

import bias
import specs

import accuracy

EPS: Final = 2.0**-52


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
        self.assertEqual(bias.sign_test(0, 0), 1.0)
        self.assertEqual(bias.sign_test(5, 10), 1.0)
        self.assertEqual(bias.sign_test(0, 10), 2 / 2**10)
        self.assertEqual(bias.sign_test(9, 10), bias.sign_test(1, 10))
        self.assertAlmostEqual(bias.sign_test(1, 10), 22 / 2**10)
        self.assertLess(bias.sign_test(0, 10_000), 1e-300)

    def test_parts(self) -> None:
        # 2 positive and 1 negative core errors; 0, 1/2 ulp and a bad error are not core
        ys: list[complex] = [
            1 + 2 * EPS,
            1 + 4 * EPS,
            1 - 2 * EPS,
            1.0,
            1 + EPS / 2,
            1.5,
        ]
        job = accuracy.Job(specs.BY_NAME["erf"], 0, [(0.0,)] * len(ys))
        [part] = bias.parts(job, ys, [["1", None]] * len(ys))
        self.assertEqual((part.row, part.n), ("erf", 3))
        self.assertAlmostEqual(part.balance, 1 / 3)
        self.assertAlmostEqual(part.mean, 4 * EPS / 3)

    def test_flagged(self) -> None:
        n, k = bias.N_MIN, math.ceil(bias.N_MIN * (1 + bias.BALANCE_MIN) / 2)
        lean = bias.summarize("a", "x", [1.0] * k + [-1.0] * (n - k))
        self.assertGreaterEqual(lean.balance, bias.BALANCE_MIN)
        self.assertLess(lean.p, bias.P_MAX)
        weak = bias.summarize("b", "x", [1.0] * (k - 1) + [-1.0] * (n - k + 1))
        few = bias.summarize("c", "x", [1.0] * (n - 1))
        strong = bias.summarize("d", "x", [-1.0] * n)
        self.assertEqual(bias.flagged([lean, weak, few, strong]), [strong, lean])
        self.assertIn("| d | x | 100 | -1.00 | -1.0e+00 |", bias.table([strong]))


if __name__ == "__main__":
    unittest.main()
