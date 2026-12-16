from typing import Final

import mpmath as mp

DPS: Final = 50  # the working digits of every reference

# The smallest part of a reference, relative to its absolute value, that is accurate: the roundoff at
# `DPS` digits, with headroom for a reference that loses up to 10 of them.
REF_TOL: Final = mp.mpf(10) ** (10 - DPS)


def require_mpf(x: mp.mpf | mp.mpc) -> mp.mpf:
    """Return a real `x`, or the real part of a complex `x` whose imaginary part is zero, or finite
    and at most `REF_TOL` of it; raise `ValueError` for any other complex `x`."""
    if isinstance(x, mp.mpf):
        return x
    if not x.imag or (mp.isfinite(x.imag) and abs(x.imag) <= abs(x.real) * REF_TOL):
        return x.real
    raise ValueError(f"complex result {x}")
