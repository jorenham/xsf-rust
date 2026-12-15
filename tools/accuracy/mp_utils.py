import mpmath as mp


def require_mpf(x: mp.mpf | mp.mpc) -> mp.mpf:
    """Return the original mpf or reject an unexpected complex result."""
    if isinstance(x, mp.mpf):
        return x
    raise TypeError(f"expected an mpf, got {x!r}")
