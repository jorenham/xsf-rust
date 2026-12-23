"""Print the tables of src/ext/tracy_widom.rs in a few minutes.

Usage (from the repository root):

    uv run --project tools tools/coeffs/tracy_widom_tables.py

- `CENTRAL`: the Hastings-McLeod solution q, q', the integral v of q^2 over (s, inf), and those of q
  and v, at s = -EDGE, ..., EDGE.
- `LEFT`, `RIGHT`: polynomials in w - 1/2, the highest degree first, with w = (EDGE / -s)^3 and
  w = (EDGE / s)^(3/2). They interpolate at Chebyshev nodes, up to where the probability underflows.
"""

import sys
from collections.abc import Callable, Iterable
from pathlib import Path

from flint import arb, arb_poly, ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "accuracy"))

from specs import arb_airy_fredholm

EDGE = 6


def hastings_mcleod(s: arb) -> list[arb]:
    f, g, p, r = arb_airy_fredholm(s)
    q, v = (p + r) / 2, (p - r) / 2
    dq = -((v + s * q**2 + q**4).sqrt())
    return [q, dq, v, (g / f).log(), -(f * g).log()]


def left(s: arb) -> list[arb]:
    """The integrals of q and v without their leading terms."""
    t = -s
    *_, int_q, int_v = hastings_mcleod(s)
    return [
        (int_q - arb(2).log() / 2) / (t * t.sqrt()),
        int_v - t**3 / 12 - t.log() / 8,
    ]


def right(s: arb) -> list[arb]:
    """The survival functions for beta = 1, 2, 4 without their leading factors."""
    f, g, *_ = arb_airy_fredholm(s)
    w = (EDGE / s) ** 1.5
    e = (2 * s * s.sqrt() / 3).exp()
    return [
        (1 - f) * e / w.sqrt(),
        (1 - f * g) * e**2 / w,
        (1 - (f + g) / 2) * e**2 / w**2,
    ]


def polynomials(
    f: Callable[[arb], list[arb]], end: int, power: float, n: int
) -> list[list[arb]]:
    low = (arb(EDGE) / abs(end)) ** power
    cosines = [(arb(2 * k + 1) / (2 * n)).cos_pi() for k in range(n)]
    nodes = [(1 + low + (1 - low) * x) / 2 for x in cosines]
    edge = EDGE if end > 0 else -EDGE
    values = [f(edge / w ** (1 / arb(power))) for w in nodes]
    return [
        arb_poly.interpolate([w - 0.5 for w in nodes], list(ys)).coeffs()[::-1]
        for ys in zip(*values, strict=True)
    ]


def rounded(x: arb) -> str:
    assert float(x.lower()) == float(x.upper()), x
    return str(float(x))


def emit(name: str, rows: Iterable[Iterable[arb]]) -> None:
    table = [", ".join(map(rounded, row)) for row in rows]
    print(f"const {name}: [[f64; {table[0].count(',') + 1}]; {len(table)}] = [")
    print("".join(f"    [{row}],\n" for row in table) + "];")


if __name__ == "__main__":
    ctx.prec = 2500  # 1 - f is about exp(-1500) at the last node
    centers = [hastings_mcleod(arb(s)) for s in range(-EDGE, EDGE + 1)]
    emit("CENTRAL", zip(*centers, strict=True))
    emit("LEFT", polynomials(left, -27, 3, 16))
    emit("RIGHT", polynomials(right, 108, 1.5, 18))
