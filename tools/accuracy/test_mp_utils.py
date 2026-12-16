import unittest

import mpmath as mp
from mp_utils import REF_DIGITS, require_mpf


class TestRequireMpf(unittest.TestCase):
    def test_real(self) -> None:
        for x in [mp.mpf(2), mp.mpf(0), mp.inf, mp.nan]:
            self.assertIs(require_mpf(x), x)

    def test_negligibly_complex(self) -> None:
        for z, x in [
            (mp.mpc(2, 1e-45), 2),
            (mp.mpc(2, 2 * mp.mpf(10) ** -REF_DIGITS), 2),
            (mp.mpc(0, 0), 0),
            (mp.mpc(-mp.inf, 0), -mp.inf),
        ]:
            self.assertEqual(require_mpf(z), x)
        self.assertTrue(mp.isnan(require_mpf(mp.mpc(mp.nan, 0))))

    def test_complex(self) -> None:
        for z in [
            mp.mpc(2, 1e-30),
            mp.mpc(1, mp.nan),
            mp.mpc(mp.nan, 1),
            mp.mpc(mp.inf, mp.inf),
        ]:
            with self.subTest(z=z), self.assertRaises(ValueError):
                require_mpf(z)
