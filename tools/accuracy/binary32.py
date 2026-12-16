"""Binary32 limits and rounding shared by the accuracy and reference tables."""

import math
from ctypes import c_float
from fractions import Fraction
from typing import Final

F32_EPS: Final = 2.0**-23
F32_MIN: Final = 2.0**-126
F32_MAX: Final = (2 - F32_EPS) * 2.0**127
F32_TINY: Final = F32_MIN * F32_EPS


def as_f32(x: float) -> float:
    """Round a binary64 input to binary32."""
    return c_float(x).value


def nearest_f32(s: str) -> float:
    """The f32 nearest to the decimal `s` (ties to even), as an f64, with the sign of `s`."""
    if s.endswith(("inf", "nan")):
        return float(s)
    sign = -1.0 if s.startswith("-") else 1.0
    exp10 = int(s.partition("e")[2] or 0)
    if abs(exp10) > 400:  # far outside of the f32s, and too large for a `Fraction`
        return math.copysign(math.inf if exp10 > 0 else 0.0, sign)
    v = abs(Fraction(s))  # exact, so that it rounds once
    e = v.numerator.bit_length() - v.denominator.bit_length()
    e += v >= Fraction(2) ** e  # 2^(e - 1) <= v < 2^e
    q = max(e, -125) - 24  # the exponent of its ulp
    m = round(v / Fraction(2) ** q)
    # from the midpoint of F32_MAX and 2^128 on, it rounds to 2^128
    x = math.inf if m * Fraction(2) ** q > F32_MAX else math.ldexp(m, q)
    return math.copysign(x, sign)
