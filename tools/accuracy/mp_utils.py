import mpmath as mp


def require_mpf(x: mp.mpf | mp.mpc) -> mp.mpf:
    """Return a real `x`, or the real part of a complex `x` whose imaginary part is zero, or finite
    and at most 1e-40 of it; raise `ValueError` for any other complex `x`."""
    if isinstance(x, mp.mpf):
        return x
    if not x.imag or (
        mp.isfinite(x.imag) and abs(x.imag) <= abs(x.real) * mp.mpf(10) ** -40
    ):
        return x.real
    raise ValueError(f"complex result {x}")
