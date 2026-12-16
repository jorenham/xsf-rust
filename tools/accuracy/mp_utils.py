from typing import Final

import mpmath as mp

DPS: Final = 50  # the working digits of every reference

# The accurate digits of a reference: `DPS`, less headroom for a reference that loses up to 10 of
# them. A part below `10 ** -REF_DIGITS` of its absolute value is rounding.
REF_DIGITS: Final = DPS - 10


def require_mpf(x: mp.mpf | mp.mpc) -> mp.mpf:
    """Return a real `x`, or the real part of a complex `x` whose imaginary part is zero, or finite
    and at most `10 ** -REF_DIGITS` of it; raise `ValueError` for any other complex `x`."""
    if isinstance(x, mp.mpf):
        return x
    if not x.imag or (
        mp.isfinite(x.imag) and abs(x.imag) <= abs(x.real) * mp.mpf(10) ** -REF_DIGITS
    ):
        return x.real
    raise ValueError(f"complex result {x}")
